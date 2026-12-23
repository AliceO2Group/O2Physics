// Copyright 2019-2020 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

/// \file lumiProducer.cxx
/// \brief Produces linked time-frame, ITS readout-frame and sparse bunch-crossing
///        tables for luminosity and veto-efficiency analysis. Records run-condition
///        flags per time frame, UPC mode, ITS quality, pileup flags and primary-vertex
///        contributor counts per readout frame, and trigger flags, FIT amplitudes
///        and occupancy proxies per stored bunch crossing.
/// \author Evgeny Kryshen (JINR)

#include "PWGUD/DataModel/UDLumi.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/DataModel/EventSelection.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/LHCConstants.h>
#include <CommonDataFormat/TimeStamp.h>
#include <DataFormatsFIT/Triggers.h>
#include <DataFormatsITSMFT/DPLAlpideParam.h>
#include <DataFormatsParameters/AggregatedRunInfo.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/DataTypes.h>
#include <Framework/Expressions.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/runDataProcessing.h>
#include <ReconstructionDataFormats/Vertex.h>

#include <Rtypes.h>

#include <algorithm>
#include <cstdint>
#include <limits>
#include <map>
#include <numeric>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;

struct LumiProducer {
  static constexpr float MissingAmplitude = -1.f; // A negative amplitude marks missing or out-of-time activity.
  static constexpr float MaxFITTime = 30.f;
  static constexpr int MinITSClustersForOccupancy = 5;
  static constexpr double FT0CAmplitudePerTrack = 10.;
  using BCsWithSels = soa::Join<aod::BCs, aod::BcSels>;
  using CollisionsWithSels = soa::Join<aod::Collisions, aod::EvSels>;
  using TracksWithExtra = soa::Join<aod::TracksIU, aod::TracksExtra>;
  using OccupancyTracks = soa::Filtered<TracksWithExtra>;

  struct BcInfo {
    uint8_t flags = 0;
    bool noCollInRofStrict = true;
    bool noCollInRofStandard = true;
    bool hasNonUPCCollision = false;
    float ft0A = MissingAmplitude;
    float ft0C = MissingAmplitude;
    float fv0A = MissingAmplitude;
    uint32_t nContrib = 0;
    uint32_t nProxyTracks = 0;
    [[nodiscard]] uint16_t reducedProxyTracks() const { return static_cast<uint16_t>(std::min<uint32_t>(nProxyTracks, std::numeric_limits<uint16_t>::max())); }
  };

  struct RofInfo {
    uint8_t flags = aod::udrof::UPCMode |
                    aod::udrof::IsGoodITSLayer0123 | aod::udrof::IsGoodITSLayersAll |
                    aod::udrof::NoCollInRofStrict | aod::udrof::NoCollInRofStandard |
                    aod::udrof::IsGoodITSLayer3;
    uint32_t nContribInROF = 0;
    [[nodiscard]] uint16_t reducedContribInROF() const { return static_cast<uint16_t>(std::min<uint32_t>(nContribInROF, std::numeric_limits<uint16_t>::max())); }
    std::vector<std::pair<int64_t, uint16_t>> storedBCs;
  };

  struct TfInfo {
    explicit TfInfo(int64_t nRofs) : rofs(nRofs) {}
    int64_t tfIndex = -1;
    std::vector<RofInfo> rofs;
  };

  static constexpr int BCsPerOrbit = constants::lhc::LHCMaxBunches;
  int32_t cachedRun = -1;
  int64_t bcSOR = 0;
  int32_t bcsPerTF = 0;
  int16_t rofLength = 0;
  int32_t rofOffset = 0;

  void updateRunInfo(int run)
  {
    if (run == cachedRun) {
      return;
    }
    const auto info = parameters::AggregatedRunInfo::buildAggregatedRunInfo(ccdb->instance(), run);
    bcSOR = info.orbitSOR * BCsPerOrbit;
    bcsPerTF = info.orbitsPerTF * BCsPerOrbit;
    const auto* alpide = ccdb->getForRun<itsmft::DPLAlpideParam<0>>("ITS/Config/AlpideParam", run);
    rofLength = alpide->roFrameLengthInBC;
    rofOffset = alpide->roFrameBiasInBC;
    cachedRun = run;
  }

  static constexpr auto PVContributorMask = static_cast<uint32_t>(aod::track::PVContributor);
  expressions::Filter occupancyTrackFilter = [] {
    const auto hasCluster = [](unsigned int layer) {
      return expressions::ifnode((aod::track::itsClusterSizes & (0xfu << (4 * layer))) != 0u, 1, 0);
    };
    return ((aod::track::flags & PVContributorMask) == PVContributorMask) &&
           (hasCluster(0) + hasCluster(1) + hasCluster(2) + hasCluster(3) +
              hasCluster(4) + hasCluster(5) + hasCluster(6) >=
            MinITSClustersForOccupancy);
  }();
  Preslice<TracksWithExtra> tracksPerCollision = aod::track::collisionId;

  Configurable<bool> recordZNAZNC{"recordZNAZNC", false, "Record ZNA and ZNC flags and retain BCs with either flag"};
  Configurable<float> minAmpFT0A{"minAmpFT0A", 60.f, "Minimum in-time FT0A amplitude for storing a BC"};
  Configurable<float> minAmpFT0C{"minAmpFT0C", 20.f, "Minimum in-time FT0C amplitude for storing a BC"};
  Configurable<float> minAmpFV0A{"minAmpFV0A", 60.f, "Minimum in-time FV0A amplitude for storing a BC"};
  Produces<aod::UDBCs> udbcs;
  Produces<aod::UDTFs> udtfs;
  Produces<aod::UDROFs> udrofs;
  Service<ccdb::BasicCCDBManager> ccdb{};
  void init(InitContext const&)
  {
    ccdb->setLocalObjectValidityChecking();
  }

  void process(BCsWithSels const& bcs, aod::FT0s const& ft0s, aod::FV0As const& fv0s,
               CollisionsWithSels const& collisions, OccupancyTracks const& tracks)
  {
    using namespace aod::udbc;
    if (bcs.size() == 0) {
      return;
    }
    const auto run = bcs.begin().runNumber();
    updateRunInfo(run);

    std::vector<BcInfo> bcinfos(bcs.size());

    LOGP(debug, "Collect FT0 info");
    for (const auto& ft0 : ft0s) {
      auto& bcinfo = bcinfos[ft0.bcId()];
      bcinfo.flags |= TESTBIT(ft0.triggerMask(), o2::fit::Triggers::bitVertex) ? TVX : 0u;
      bcinfo.flags |= TESTBIT(ft0.triggerMask(), o2::fit::Triggers::bitCen) ? TCE : 0u;
      bcinfo.ft0A = ft0.timeA() < MaxFITTime ? ft0.sumAmpA() : MissingAmplitude;
      bcinfo.ft0C = ft0.timeC() < MaxFITTime ? ft0.sumAmpC() : MissingAmplitude;
    }

    LOGP(debug, "Collect FV0 info");
    for (const auto& fv0 : fv0s) {
      auto& bcinfo = bcinfos[fv0.bcId()];
      bcinfo.flags |= TESTBIT(fv0.triggerMask(), o2::fit::Triggers::bitTrgCharge) ? VCH : 0u;
      bcinfo.fv0A = fv0.time() < MaxFITTime ? std::accumulate(fv0.amplitude().begin(), fv0.amplitude().end(), 0.f) : MissingAmplitude;
    }

    LOGP(debug, "Collect collision info");
    for (const auto& collision : collisions) {
      auto& collisionBC = bcinfos[collision.bcId()];
      collisionBC.nContrib += collision.numContrib();
      collisionBC.hasNonUPCCollision |= (collision.flags() & dataformats::Vertex<dataformats::TimeStamp<int>>::Flags::UPCMode) == 0;

      const auto occupancyBCId = collision.has_foundBC() ? collision.foundBCId() : collision.bcId();
      uint32_t nProxyTracks = tracks.sliceBy(tracksPerCollision, collision.globalIndex()).size();
      const auto occupancyBC = bcs.iteratorAt(occupancyBCId);
      if (!occupancyBC.selection_bit(aod::evsel::kNoITSROFrameBorder)) {
        const float ampFT0C = occupancyBC.has_foundFT0() ? ft0s.rawIteratorAt(occupancyBC.foundFT0Id()).sumAmpC() : 0.f;
        nProxyTracks = static_cast<uint32_t>(ampFT0C / FT0CAmplitudePerTrack);
      }
      // In the current evsel logic, proxy tracks for occupancy and in-rof-pileup checks
      // are calculated relative to foundBC
      auto& matchedBC = bcinfos[occupancyBCId];
      matchedBC.nProxyTracks += nProxyTracks;
      matchedBC.noCollInRofStrict &= collision.selection_bit(aod::evsel::kNoCollInRofStrict);
      matchedBC.noCollInRofStandard &= collision.selection_bit(aod::evsel::kNoCollInRofStandard);
    }

    LOGP(debug, "Loop over bcs, store udtfs and fill rofinfo and missing bcinfo");
    const auto nRofsPerTF = bcsPerTF / rofLength + 1; // allow for a partial ROF at either TF boundary
    std::map<uint32_t, TfInfo> tfinfos;
    for (const auto& bc : bcs) {
      const auto globalBC = bc.globalBC();
      const auto bcInRun = globalBC - bcSOR;
      const auto tfId = bcInRun / bcsPerTF;
      auto [tfIt, inserted] = tfinfos.try_emplace(static_cast<uint32_t>(tfId), nRofsPerTF);
      auto& tfinfo = tfIt->second;
      if (inserted) {
        const auto firstBC = bcSOR + tfId * bcsPerTF;
        udtfs(run, static_cast<uint32_t>(tfId), firstBC, rofLength, bc.rct_raw());
        tfinfo.tfIndex = udtfs.lastIndex();
      }

      auto& bcinfo = bcinfos[bc.globalIndex()];
      const auto bcFromFirstROF = static_cast<int64_t>(bcInRun % bcsPerTF) + rofLength - rofOffset;
      const auto bcInROF = static_cast<uint16_t>(bcFromFirstROF % rofLength);
      auto& rofinfo = tfinfo.rofs[bcFromFirstROF / rofLength];
      rofinfo.nContribInROF += bcinfo.nContrib;
      rofinfo.flags &= ~(bcinfo.noCollInRofStrict ? 0u : aod::udrof::NoCollInRofStrict);
      rofinfo.flags &= ~(bcinfo.noCollInRofStandard ? 0u : aod::udrof::NoCollInRofStandard);
      rofinfo.flags &= ~(bcinfo.hasNonUPCCollision ? aod::udrof::UPCMode : 0u);
      rofinfo.flags &= ~(bc.selection_bit(aod::evsel::kIsGoodITSLayer3) ? 0u : aod::udrof::IsGoodITSLayer3);
      rofinfo.flags &= ~(bc.selection_bit(aod::evsel::kIsGoodITSLayer0123) ? 0u : aod::udrof::IsGoodITSLayer0123);
      rofinfo.flags &= ~(bc.selection_bit(aod::evsel::kIsGoodITSLayersAll) ? 0u : aod::udrof::IsGoodITSLayersAll);

      if (recordZNAZNC) {
        bcinfo.flags |= bc.selection_bit(aod::evsel::kIsBBZNA) ? ZNA : 0u;
        bcinfo.flags |= bc.selection_bit(aod::evsel::kIsBBZNC) ? ZNC : 0u;
      }
      if ((bcinfo.flags & (TVX | ZNA | ZNC | VCH)) == 0u && bcinfo.nProxyTracks == 0 &&
          bcinfo.ft0A < minAmpFT0A && bcinfo.ft0C < minAmpFT0C && bcinfo.fv0A < minAmpFV0A) {
        continue;
      }
      rofinfo.storedBCs.emplace_back(bc.globalIndex(), bcInROF);
    }

    LOGP(debug, "Loop over tfs and linked rofinfo and bcinfo entries. Store udrofs and udbcs");
    for (const auto& [key, tfinfo] : tfinfos) {
      for (int64_t iRof = 0; iRof < nRofsPerTF; ++iRof) {
        const auto& rofinfo = tfinfo.rofs[iRof];
        const auto firstBcInTF = static_cast<int32_t>(iRof * rofLength - rofLength + rofOffset); // negative for iRof=0
        udrofs(tfinfo.tfIndex, firstBcInTF, rofinfo.flags, rofinfo.reducedContribInROF());
        for (const auto& [bcIndex, bcInROF] : rofinfo.storedBCs) {
          const auto& bcinfo = bcinfos[bcIndex];
          udbcs(udrofs.lastIndex(), bcInROF, bcinfo.flags, bcinfo.ft0A, bcinfo.ft0C, bcinfo.fv0A, bcinfo.reducedProxyTracks());
        }
      }
    }
  }
};

WorkflowSpec defineDataProcessing(ConfigContext const& context) { return WorkflowSpec{adaptAnalysisTask<LumiProducer>(context)}; }
