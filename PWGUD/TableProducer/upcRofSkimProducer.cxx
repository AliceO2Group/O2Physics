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

/// \file upcRofSkimProducer.cxx
/// \brief ITS-ROF-based skim for UPC analyses (see PWGUD/DataModel/UPCRofTables.h).
///
/// Per data frame:
///   - one UPCRofs row for every ITS ROF of the TFs present (ROF index >= 1, i.e. full ROFs), with its vertex content, FIT / ZDC
///     maxima in [ROF start - W, ROF end + W] and the colliding BCs with FT0 activity above the veto thresholds
///   - one UPCLumiBunches row per (TF, colliding bunch): colliding crossings outside the TF border margins and ZN / TVX / TCE counts
///   - for the stored ROFs (RCT TF, fully inside the TF border margins, not tagged hadronic by storeMode): the FIT / ZDC BCs of the ROF
///     window, the vertices, the tracks associated to them and the tracks without a vertex (orphans) whose time falls in the ROF
///   - MC: generated collisions, particles and labels
/// Requires: event selection and the TPC PID service (electron, muon, pion, kaon, proton). Track parameters are stored at the innermost
/// update point; no TOF PID is stored (TOF matching: UPCTracksExtra::detectorMap bit 3).
/// \author Minjung Kim (CERN)

#include "PWGUD/Core/UPCRofHelpers.h"
#include "PWGUD/DataModel/UPCRofTables.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/CCDB/RCTSelectionFlags.h"
#include "Common/Core/MetadataHelper.h"
#include "Common/Core/TableHelper.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/PIDResponseTPC.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/LHCConstants.h>
#include <CommonDataFormat/TimeStamp.h>
#include <DataFormatsFIT/Triggers.h>
#include <DataFormatsITSMFT/DPLAlpideParam.h>
#include <DataFormatsParameters/AggregatedRunInfo.h>
#include <DataFormatsParameters/GRPLHCIFData.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/DataTypes.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/runDataProcessing.h>
#include <ReconstructionDataFormats/Vertex.h>

#include <TH1.h>

#include <Rtypes.h>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <numeric>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::aod::rctsel;
using o2::upc::rof::NBCsPerOrbit;

namespace
{
constexpr float MaxFITTime = 30.f;
// storeMode values (hadronic ROF tag)
constexpr int StoreModeDropAOrC = 1;  // drop ROFs with large FT0A or FT0C
constexpr int StoreModeDropAAndC = 2; // drop ROFs with large FT0A and FT0C
// rofBCMode values (UPCRofBCs rows; 0: every BC with a FIT / ZDC entry)
constexpr int RofBCModeCollOrActive = 1;
constexpr int RofBCModeColl = 2;
constexpr int RofBCModeActive = 3;
// storeTPCOnlyNoVtxRof values (TPC-only tracks in ROFs without vertices)
constexpr int TPCOnlyNoVtxRofTimed = 1; // with a TOF or TRD match
constexpr int TPCOnlyNoVtxRofAll = 2;

// FIT / ZDC information of one BC
struct BCInfo {
  float ft0A = -1.f, ft0C = -1.f, ft0TA = -999.f, ft0TC = -999.f;
  uint8_t ft0Trg = 0;
  float fv0A = -1.f, fv0TA = -999.f;
  float znaE = -999.f, zncE = -999.f, znaT = -999.f, zncT = -999.f;
  uint8_t flags = 0; // bit 0 colliding, 1 kIsBBZNA, 2 kIsBBZNC, 3 kIsTriggerTVX
};

// per-ROF bookkeeping of the current data frame
struct RofInfo {
  uint8_t nStd = 0, nUpc = 0;
  uint16_t maxContrib = 0;
  float ft0A = 0.f, ft0C = 0.f, fv0A = 0.f, fddA = 0.f, fddC = 0.f; // maxima in the ROF window
  uint16_t nZNA = 0, nZNC = 0, nOrphans = 0, nTPCOnly = 0;
  std::vector<int16_t> vetoBCs;
  bool stored = false;
  int64_t row = -1;
};
} // namespace

o2::common::core::MetadataHelper metadataInfo; // NOLINT(cppcoreguidelines-avoid-non-const-global-variables): filled in the workflow customisation (initMetadata)

struct UpcRofSkimProducer {
  Produces<aod::UPCRofs> outRofs;
  Produces<aod::UPCLumiBunches> outLumi;
  Produces<aod::UPCRofBCs> outRofBCs;
  Produces<aod::UPCVtxs> outVertices;
  Produces<aod::UPCTracks> outTracks;
  Produces<aod::UPCTracksCov> outTracksCov;
  Produces<aod::UPCTracksExtra> outTracksExtra;
  Produces<aod::UPCTracksPID> outTracksPID;
  Produces<aod::UPCMcColls> outMcCollisions;
  Produces<aod::UPCMcParts> outMcParticles;
  Produces<aod::UPCMcTrackLabels> outMcTrackLabels;
  Produces<aod::UPCMcVtxLabels> outMcVtxLabels;

  HistogramRegistry registry{"registry", {}};
  Service<o2::ccdb::BasicCCDBManager> ccdb{};

  // stored-ROF selection: 0 = every RCT ROF inside the TF border margins; 1 = not hadronic, hadronic = large FT0A OR large FT0C in the
  // ROF window; 2 = not hadronic, hadronic = large FT0A AND large FT0C
  Configurable<int> storeMode{"storeMode", 1, "Stored ROFs: 0 all, 1 drop FT0A OR FT0C large, 2 drop FT0A AND FT0C large (in the ROF window)"};
  Configurable<int> rofWindow{"rofWindow", 10, "ROF window extension W (BC): FIT maxima, hadronic tag and stored FIT/ZDC BCs use [start - W, end + W]"};
  Configurable<float> hadAmpA{"hadAmpA", 3000.f, "FT0A sum amplitude of the hadronic-ROF tag (the FT0A amplitude scale is ~3x FT0C)"};
  Configurable<float> hadAmpC{"hadAmpC", 1000.f, "FT0C sum amplitude of the hadronic-ROF tag"};
  Configurable<float> vetoAmpA{"vetoAmpA", 150.f, "FT0A sum amplitude for the veto BC list (UPCRofs::vetoBCs)"};
  Configurable<float> vetoAmpC{"vetoAmpC", 50.f, "FT0C sum amplitude for the veto BC list (UPCRofs::vetoBCs)"};
  Configurable<bool> storeTPCOnlyTracks{"storeTPCOnlyTracks", false, "Store TPC-only tracks (never PV contributors; time range ~30 us > ITS ROF). If false they are only counted (UPCRofs::nTPCOnly)"};
  Configurable<int> storeTPCOnlyNoVtxRof{"storeTPCOnlyNoVtxRof", 0, "Store TPC-only tracks whose own time falls in a ROF without vertices: 0 none, 1 those with a TOF or TRD match (measured time), 2 all. Not counted in UPCRofs::nOrphans"};
  Configurable<float> minPtTPCOnlyNoVtxRof{"minPtTPCOnlyNoVtxRof", 0.8f, "Min pT (GeV/c) of the tracks of storeTPCOnlyNoVtxRof"};
  Configurable<int> rofBCMode{"rofBCMode", 0, "UPCRofBCs rows: 0 every BC with a FIT/ZDC entry, 1 colliding or active BCs, 2 colliding BCs, 3 active BCs (ZN in the BB window, FT0 above vetoAmpA/C, FV0A above fv0ActiveAmp)"};
  Configurable<float> fv0ActiveAmp{"fv0ActiveAmp", 150.f, "FV0A sum amplitude of an active BC (rofBCMode 1, 3)"};
  Configurable<bool> storeOnlyRCT{"storeOnlyRCT", true, "Store ROF content only for TFs passing the RCT selection"};
  Configurable<float> maxTofTimeRes{"maxTofTimeRes", 1.f, "Max trackTimeRes (ns) of a TOF-matched PV contributor used for the vertex TOF BC"};
  Configurable<int> signalSourceId{"signalSourceId", 1, "MC source ID of the signal generator (all its particles are stored)"};
  Configurable<int> mcMaxMultAll{"mcMaxMultAll", 100, "MC collisions with at most this many physical primaries have all of them stored; above, only labelled ones"};

  int configuredOrbitsPerTF = -1, configuredTFStartBorder = -1, configuredTFEndBorder = -1, configuredITSROFStartBorder = -1,
      configuredITSROFEndBorder = -1;
  o2::upc::rof::RunTiming rt;

  using BCsWithSels = soa::Join<aod::BCsWithTimestamps, aod::BcSels>;
  using CollisionsWithSels = soa::Join<aod::Collisions, aod::EvSels>;
  using CollisionsWithSelsMC = soa::Join<aod::Collisions, aod::EvSels, aod::McCollisionLabels>;
  using TracksFull = soa::Join<aod::TracksIU, aod::TracksCovIU, aod::TracksExtra,
                               aod::pidTPCEl, aod::pidTPCMu, aod::pidTPCPi, aod::pidTPCKa, aod::pidTPCPr>;
  using TracksFullMC = soa::Join<TracksFull, aod::McTrackLabels>;
  Preslice<TracksFull> tracksPerCollision = aod::track::collisionId;
  Preslice<TracksFullMC> tracksPerCollisionMC = aod::track::collisionId;

  RCTFlagsChecker rctChecker{kFDDBad, kFT0Bad, kFV0Bad, kITSBad, kITSLimAccMCRepr, kTPCBadTracking, kTPCLimAccMCRepr, kTPCBadPID, kTOFBad, kTOFLimAccMCRepr, kCcdbObjectLoaded};

  std::shared_ptr<TH1> hCounters;

  void init(InitContext& initContext)
  {
    ccdb->setLocalObjectValidityChecking();
    auto inherit = [&](char const* name, int& value) {
      if (!o2::common::core::getTaskOptionValue(initContext, "eventselection-run3", name, value, false)) {
        LOGF(fatal, "Could not inherit option %s from eventselection-run3", name);
      }
    };
    inherit("bcselOpts.NumberOfOrbitsPerTF", configuredOrbitsPerTF);
    inherit("bcselOpts.TimeFrameStartBorderMargin", configuredTFStartBorder);
    inherit("bcselOpts.TimeFrameEndBorderMargin", configuredTFEndBorder);
    inherit("bcselOpts.ITSROFrameStartBorderMargin", configuredITSROFStartBorder);
    inherit("bcselOpts.ITSROFrameEndBorderMargin", configuredITSROFEndBorder);
    hCounters = registry.add<TH1>("hCounters", "skim counters", HistType::kTH1D, {{14, 0.5, 14.5}});
    const std::array<const char*, 14> labels = {"ROFs", "ROFs RCT+inside TF", "ROFs stored", "vertices", "vertices stored", "tracks", "tracks stored",
                                                "orphans", "orphans stored", "orphans not placed", "  no BC slice", "  time outside the DF TFs", "  partial ROF (index 0)",
                                                "TPC-only orphans dropped"};
    for (size_t i = 0; i < labels.size(); ++i) {
      hCounters->GetXaxis()->SetBinLabel(static_cast<int>(i) + 1, labels[i]);
    }
  }

  void updateRunInfo(int runNumber)
  {
    if (runNumber == rt.runNumber) {
      return;
    }
    const bool isMC = metadataInfo.isMC();
    const auto runInfo = isMC ? o2::parameters::AggregatedRunInfo::buildAggregatedRunInfo(ccdb->instance(), runNumber, metadataInfo.get("LPMProductionTag"))
                              : o2::parameters::AggregatedRunInfo::buildAggregatedRunInfo(ccdb->instance(), runNumber);
    const int64_t orbitsPerTF = configuredOrbitsPerTF < 0 ? runInfo.orbitsPerTF : configuredOrbitsPerTF;
    const auto ts = (runInfo.sor + runInfo.eor) / 2;
    const bool needParams = configuredTFStartBorder < 0 || configuredTFEndBorder < 0 || configuredITSROFStartBorder < 0 || configuredITSROFEndBorder < 0;
    const auto* par = needParams ? ccdb->getForTimeStamp<EventSelectionParams>("EventSelection/EventSelectionParams", ts) : nullptr;
    if (orbitsPerTF <= 0 || !runInfo.grpLHC || (needParams && !par)) {
      LOGF(fatal, "Incomplete run information for run %d", runNumber);
    }
    rt.runNumber = runNumber;
    rt.bcSOR = runInfo.orbitSOR * NBCsPerOrbit;
    rt.nBCsPerTF = orbitsPerTF * NBCsPerOrbit;
    rt.tfStartBorder = configuredTFStartBorder < 0 ? par->fTimeFrameStartBorderMargin : configuredTFStartBorder;
    rt.tfEndBorder = configuredTFEndBorder < 0 ? par->fTimeFrameEndBorderMargin : configuredTFEndBorder;
    rt.rofStartBorder = configuredITSROFStartBorder < 0 ? par->fITSROFrameStartBorderMargin : configuredITSROFStartBorder;
    rt.rofEndBorder = configuredITSROFEndBorder < 0 ? par->fITSROFrameEndBorderMargin : configuredITSROFEndBorder;
    rt.collidingBCs = runInfo.grpLHC->getBunchFilling().getBCPattern();
    const auto* alppar = ccdb->getForTimeStamp<o2::itsmft::DPLAlpideParam<0>>("ITS/Config/AlpideParam", ts);
    rt.rofOffset = alppar->roFrameBiasInBC;
    rt.rofLength = alppar->roFrameLengthInBC;
    rt.nRofPerTF = rt.nBCsPerTF / rt.rofLength;
    LOGF(info, "Run %d: %ld BCs per TF, TF margins %d/%d, ITS ROF %d BC (bias %d), ROF margins %d/%d", runNumber, rt.nBCsPerTF, rt.tfStartBorder,
         rt.tfEndBorder, rt.rofLength, rt.rofOffset, rt.rofStartBorder, rt.rofEndBorder);
  }

  /// TPC track without ITS (time from the TPC drift only)
  template <typename T>
  static bool isTPCOnly(T const& trk)
  {
    return trk.hasTPC() && !trk.hasITS();
  }

  /// TPC-only track to be stored as an orphan if its own time falls in a ROF without vertices (storeTPCOnlyNoVtxRof). Use: pairs of TPC tracks
  /// without any ITS track (events lost by the ITS). The collision index is ignored: the time range of a track without a TOF or TRD match is
  /// ~ +-30 us, so that it is often associated to an unrelated collision
  template <typename T>
  bool isNoVtxRofCandidate(T const& trk)
  {
    if (storeTPCOnlyTracks || storeTPCOnlyNoVtxRof <= 0 || !isTPCOnly(trk) || trk.pt() < minPtTPCOnlyNoVtxRof) {
      return false;
    }
    return storeTPCOnlyNoVtxRof == TPCOnlyNoVtxRofAll || (storeTPCOnlyNoVtxRof == TPCOnlyNoVtxRofTimed && (trk.hasTOF() || trk.hasTRD()));
  }

  /// centre and error of the track time (ns, w.r.t. the reference BC of the AO2D) and the range flags (bit 2 range, bit 3 TPC-only):
  /// TPC-only tracks store time0 and the encoded backward / forward deltas (TrackTimeAsym)
  template <typename T>
  static std::tuple<float, float, uint8_t> trackTimeCentre(T const& trk)
  {
    if (trk.flags() & o2::aod::track::TrackTimeAsym) {
      const auto enc = std::bit_cast<o2::aod::track::extensions::TPCTimeErrEncoding>(trk.trackTimeRes());
      const float fwd = enc.getDeltaTFwd(), bwd = enc.getDeltaTBwd();
      return {trk.trackTime() + 0.5f * (fwd - bwd), 0.5f * (fwd + bwd), static_cast<uint8_t>(4 | 8)};
    }
    return {trk.trackTime(), trk.trackTimeRes(), static_cast<uint8_t>((trk.flags() & o2::aod::track::TrackTimeResIsRange) ? 4 : 0)};
  }

  /// track time written to UPCTracks: trackTimeCentre, but the tracks of storeTPCOnlyNoVtxRof without a TOF or TRD match keep the TPC time0 (the
  /// time, and the z of the track parameters, of a track from z ~ 0: a few us from the true time; the centre of the range is not), bit 4
  template <typename T>
  std::tuple<float, float, uint8_t> trackTimeStored(T const& trk)
  {
    auto t = trackTimeCentre(trk);
    if (!storeTPCOnlyTracks && isTPCOnly(trk) && (trk.flags() & o2::aod::track::TrackTimeAsym)) {
      std::get<0>(t) = trk.trackTime();
      std::get<2>(t) |= o2::aod::upctrk::kTrkTpcTime0;
    }
    return t;
  }

  template <bool isMC, typename CollisionsT, typename TracksT, typename PresliceT>
  void processImpl(BCsWithSels const& bcs, CollisionsT const& collisions, TracksT const& tracks, PresliceT const& tracksPerColl,
                   aod::AmbiguousTracks const& ambTracks, aod::FT0s const& ft0s, aod::FV0As const& fv0s, aod::FDDs const& fdds,
                   aod::Zdcs const& zdcs, aod::McCollisions const* mcCollisions = nullptr, aod::McParticles const* mcParticles = nullptr)
  {
    if (bcs.size() == 0) {
      return;
    }
    updateRunInfo(bcs.begin().runNumber());
    const int rofWin = rofWindow;

    // ---- TFs of the data frame and their RCT status (from the first BC of the TF, as in the luminosity counters)
    std::vector<uint32_t> tfIDs;
    std::vector<uint8_t> tfRCT;
    std::unordered_map<uint32_t, size_t> tfIndex;
    for (const auto& bc : bcs) {
      const uint32_t tf = rt.tfId(bc.globalBC());
      if (!tfIndex.contains(tf)) {
        tfIndex[tf] = tfIDs.size();
        tfIDs.push_back(tf);
        tfRCT.push_back(rctChecker(bc) ? 1 : 0);
      }
    }
    const size_t nTF = tfIDs.size();
    std::vector<std::vector<RofInfo>> rofs(nTF, std::vector<RofInfo>(rt.nRofPerTF));
    auto locate = [&](int64_t globalBC, size_t& iTF, int64_t& bcInTF) {
      const auto it = tfIndex.find(rt.tfId(globalBC));
      if (it == tfIndex.end() || globalBC < rt.bcSOR) {
        return false;
      }
      iTF = it->second;
      bcInTF = rt.bcInTF(globalBC);
      return true;
    };
    // calls f(k) for the full ROFs k >= 1 whose window [start - W, end + W] contains bcInTF
    auto forWindowRofs = [&](int64_t bcInTF, auto&& f) {
      const int kLo = rt.rofInTF(std::max<int64_t>(0, bcInTF - rofWin));
      int kHi = rt.rofInTF(std::min<int64_t>(rt.nBCsPerTF - 1, bcInTF + rofWin));
      if (kHi < kLo) { // the window reaches the partial ROF at the TF end, whose index wraps to 0
        kHi = rt.nRofPerTF - 1;
      }
      for (int k = std::max(kLo, 1); k <= kHi; ++k) {
        f(k);
      }
    };
    auto rofOfBC = [&](int64_t bcInTF) { return rt.rofInTF(bcInTF); };

    // ---- vertex content per ROF
    std::vector<std::pair<int32_t, int32_t>> collRof(collisions.size(), {-1, -1}); // (iTF, ROF index) of every collision
    for (const auto& col : collisions) {
      size_t iTF = 0;
      int64_t b = 0;
      if (!locate(col.template bc_as<BCsWithSels>().globalBC(), iTF, b)) {
        continue;
      }
      collRof[col.globalIndex()] = {static_cast<int32_t>(iTF), rofOfBC(b)};
      auto& r = rofs[iTF][rofOfBC(b)];
      if (col.flags() & dataformats::Vertex<o2::dataformats::TimeStamp<int>>::Flags::UPCMode) {
        r.nUpc = std::min(255, r.nUpc + 1);
      } else {
        r.nStd = std::min(255, r.nStd + 1);
      }
      r.maxContrib = std::max<uint16_t>(r.maxContrib, col.numContrib());
    }

    // ---- FIT / ZDC per BC and ROF-window maxima
    std::unordered_map<int64_t, BCInfo> info;
    for (const auto& ft0 : ft0s) {
      const int64_t g = ft0.bc_as<BCsWithSels>().globalBC();
      auto& x = info[g];
      x.ft0A = ft0.sumAmpA();
      x.ft0C = ft0.sumAmpC();
      x.ft0TA = ft0.timeA();
      x.ft0TC = ft0.timeC();
      x.ft0Trg = ft0.triggerMask();
      size_t iTF = 0;
      int64_t b = 0;
      if (!locate(g, iTF, b)) {
        continue;
      }
      const float a = ft0.timeA() < MaxFITTime ? ft0.sumAmpA() : 0.f, c = ft0.timeC() < MaxFITTime ? ft0.sumAmpC() : 0.f;
      forWindowRofs(b, [&](int k) {
        rofs[iTF][k].ft0A = std::max(rofs[iTF][k].ft0A, a);
        rofs[iTF][k].ft0C = std::max(rofs[iTF][k].ft0C, c);
      });
      if (rt.isColliding(g) && (a >= vetoAmpA || c >= vetoAmpC)) {
        const int k = rofOfBC(b);
        if (k >= 1) {
          rofs[iTF][k].vetoBCs.push_back(static_cast<int16_t>(b - rt.rofStartInTF(k)));
        }
      }
    }
    for (const auto& fv0 : fv0s) {
      const int64_t g = fv0.bc_as<BCsWithSels>().globalBC();
      auto& x = info[g];
      x.fv0A = std::accumulate(fv0.amplitude().begin(), fv0.amplitude().end(), 0.f);
      x.fv0TA = fv0.time();
      size_t iTF = 0;
      int64_t b = 0;
      if (locate(g, iTF, b) && fv0.time() < MaxFITTime) {
        forWindowRofs(b, [&](int k) { rofs[iTF][k].fv0A = std::max(rofs[iTF][k].fv0A, x.fv0A); });
      }
    }
    // FDD: ROF maxima only (no UPCRofBCs rows)
    for (const auto& fdd : fdds) {
      const int64_t g = fdd.bc_as<BCsWithSels>().globalBC();
      const float sumA = std::accumulate(std::begin(fdd.chargeA()), std::end(fdd.chargeA()), 0.f);
      const float sumC = std::accumulate(std::begin(fdd.chargeC()), std::end(fdd.chargeC()), 0.f);
      size_t iTF = 0;
      int64_t b = 0;
      if (locate(g, iTF, b)) {
        const float a = fdd.timeA() < MaxFITTime ? sumA : 0.f, c = fdd.timeC() < MaxFITTime ? sumC : 0.f;
        forWindowRofs(b, [&](int k) {
          rofs[iTF][k].fddA = std::max(rofs[iTF][k].fddA, a);
          rofs[iTF][k].fddC = std::max(rofs[iTF][k].fddC, c);
        });
      }
    }
    for (const auto& zdc : zdcs) {
      auto& x = info[zdc.bc_as<BCsWithSels>().globalBC()];
      auto clean = [](float v) { return std::isfinite(v) ? v : -999.f; };
      x.znaE = clean(zdc.energyCommonZNA());
      x.zncE = clean(zdc.energyCommonZNC());
      x.znaT = clean(zdc.timeZNA());
      x.zncT = clean(zdc.timeZNC());
    }

    // ---- BC loop: event-selection flags of the info BCs, ZN counts per ROF, luminosity counters per (TF, bunch)
    // counters [iTF][bcInOrbit]: 0 NZNAorC, 1 NZNA, 2 NZNC, 3 NTVX, 4 NTCE
    std::vector<std::vector<std::array<uint8_t, 5>>> lumi(nTF, std::vector<std::array<uint8_t, 5>>(NBCsPerOrbit, {0, 0, 0, 0, 0}));
    for (const auto& bc : bcs) {
      const int64_t g = bc.globalBC();
      const bool zna = bc.selection_bit(aod::evsel::kIsBBZNA), znc = bc.selection_bit(aod::evsel::kIsBBZNC);
      const bool tvx = bc.selection_bit(aod::evsel::kIsTriggerTVX);
      const bool tce = tvx && bc.has_foundFT0() && TESTBIT(bc.foundFT0().triggerMask(), o2::fit::Triggers::bitCen);
      const bool coll = rt.isColliding(g);
      if (auto it = info.find(g); it != info.end()) {
        it->second.flags = (coll ? 1 : 0) | (zna ? 2 : 0) | (znc ? 4 : 0) | (tvx ? 8 : 0);
      }
      size_t iTF = 0;
      int64_t b = 0;
      if (!coll || !locate(g, iTF, b)) {
        continue;
      }
      const int k = rofOfBC(b);
      if (k >= 1) {
        rofs[iTF][k].nZNA += zna;
        rofs[iTF][k].nZNC += znc;
      }
      if (!rt.noTFBorder(b)) {
        continue;
      }
      auto& l = lumi[iTF][g % NBCsPerOrbit];
      const std::array<bool, 5> fired = {zna || znc, zna, znc, tvx, tce};
      for (size_t i = 0; i < fired.size(); ++i) {
        l[i] += fired[i];
      }
    }

    // ---- orphan tracks: absolute time from the BC-slice start of their ambiguous-track entry
    std::vector<int64_t> sliceStartBC(tracks.size(), -1);
    for (const auto& amb : ambTracks) {
      const auto ids = amb.bcIds();
      if (amb.trackId() >= 0 && amb.trackId() < static_cast<int64_t>(sliceStartBC.size()) && ids[0] >= 0 && ids[0] < static_cast<int>(bcs.size())) {
        sliceStartBC[amb.trackId()] = bcs.iteratorAt(ids[0]).globalBC();
      }
    }
    // orphan (or TPC-only track of storeTPCOnlyNoVtxRof) -> (iTF, ROF, time in ROF in ns), -1 if not placed
    struct Placement {
      int32_t iTF = -1, k = -1;
      float tInRof = 0.f;
    };
    std::vector<Placement> orphanAt(tracks.size());
    auto placeOrphan = [&](int64_t idx, float trackTime) {
      Placement p;
      if (sliceStartBC[idx] < 0) {
        hCounters->Fill(11);
        return p;
      }
      const double tAbsBC = sliceStartBC[idx] + trackTime / o2::constants::lhc::LHCBunchSpacingNS;
      const auto g = static_cast<int64_t>(std::llround(tAbsBC));
      size_t iTF = 0;
      int64_t b = 0;
      if (!locate(g, iTF, b)) {
        hCounters->Fill(12);
        return p;
      }
      const int k = rofOfBC(b);
      if (k < 1) {
        hCounters->Fill(13);
        return p;
      }
      p.iTF = static_cast<int32_t>(iTF);
      p.k = k;
      p.tInRof = static_cast<float>((tAbsBC - (rt.tfStartBC(tfIDs[iTF]) + rt.rofStartInTF(k))) * o2::constants::lhc::LHCBunchSpacingNS);
      return p;
    };
    for (const auto& trk : tracks) {
      hCounters->Fill(6);
      if (isNoVtxRofCandidate(trk)) {
        if (trk.collisionId() >= 0) { // its time refers to the BC of the collision
          sliceStartBC[trk.globalIndex()] = trk.template collision_as<CollisionsT>().template bc_as<BCsWithSels>().globalBC();
        }
        const auto p = placeOrphan(trk.globalIndex(), std::get<0>(trackTimeStored(trk)));
        if (p.k >= 1 && rofs[p.iTF][p.k].nStd + rofs[p.iTF][p.k].nUpc == 0) {
          orphanAt[trk.globalIndex()] = p;
        }
      }
      if (trk.collisionId() >= 0) {
        if (isTPCOnly(trk)) {
          const auto [iTF, k] = collRof[trk.collisionId()];
          if (iTF >= 0) {
            auto& r = rofs[iTF][k];
            r.nTPCOnly = std::min(65535, r.nTPCOnly + 1);
          }
        }
        continue;
      }
      hCounters->Fill(8);
      if (!storeTPCOnlyTracks && isTPCOnly(trk)) {
        if (orphanAt[trk.globalIndex()].k < 0) {
          hCounters->Fill(14);
        }
        continue; // not stored, except the tracks of storeTPCOnlyNoVtxRof; not counted in nOrphans
      }
      const auto p = placeOrphan(trk.globalIndex(), std::get<0>(trackTimeStored(trk)));
      orphanAt[trk.globalIndex()] = p;
      if (p.k < 0) {
        hCounters->Fill(10);
        continue;
      }
      auto& r = rofs[p.iTF][p.k];
      r.nOrphans = std::min(65535, r.nOrphans + 1);
    }

    // ---- ROF rows and the stored-ROF decision
    for (size_t iTF = 0; iTF < nTF; ++iTF) {
      for (int k = 1; k < rt.nRofPerTF; ++k) {
        auto& r = rofs[iTF][k];
        const bool inside = rt.rofInsideTF(k);
        const bool largeA = r.ft0A >= hadAmpA, largeC = r.ft0C >= hadAmpC;
        const bool hadronic = storeMode == StoreModeDropAOrC ? (largeA || largeC) : (storeMode == StoreModeDropAAndC ? (largeA && largeC) : false);
        r.stored = inside && (tfRCT[iTF] || !storeOnlyRCT) && !hadronic;
        const uint8_t flags = (tfRCT[iTF] ? 1 : 0) | (inside ? 2 : 0) | (r.stored ? 4 : 0);
        outRofs(rt.runNumber, tfIDs[iTF], static_cast<uint64_t>(rt.tfStartBC(tfIDs[iTF]) + rt.rofStartInTF(k)), flags, r.nStd, r.nUpc, r.maxContrib,
                r.ft0A, r.ft0C, r.fv0A, r.fddA, r.fddC, r.nZNA, r.nZNC, r.vetoBCs, r.nOrphans, r.nTPCOnly);
        r.row = outRofs.lastIndex();
        hCounters->Fill(1);
        if (inside && tfRCT[iTF]) {
          hCounters->Fill(2);
        }
        if (r.stored) {
          hCounters->Fill(3);
        }
      }
    }

    // ---- luminosity rows: colliding crossings outside the TF border margins, per (TF, bunch)
    for (size_t iTF = 0; iTF < nTF; ++iTF) {
      std::array<uint8_t, NBCsPerOrbit> nCross{};
      const int64_t t0 = rt.tfStartBC(tfIDs[iTF]);
      for (int64_t b = rt.tfStartBorder + 1; b < rt.nBCsPerTF - rt.tfEndBorder; ++b) {
        const int bo = (t0 + b) % NBCsPerOrbit;
        if (rt.collidingBCs[bo]) {
          nCross[bo]++;
        }
      }
      for (int bo = 0; bo < NBCsPerOrbit; ++bo) {
        if (!rt.collidingBCs[bo]) {
          continue;
        }
        const auto& l = lumi[iTF][bo];
        outLumi(rt.runNumber, tfIDs[iTF], static_cast<int16_t>(bo), static_cast<uint8_t>(tfRCT[iTF]), nCross[bo], l[0], l[1], l[2], l[3], l[4]);
      }
    }

    // ---- FIT / ZDC BCs in the window of the stored ROFs
    for (const auto& [g, x] : info) {
      size_t iTF = 0;
      int64_t b = 0;
      if (!locate(g, iTF, b)) {
        continue;
      }
      const bool coll = x.flags & 1, znBB = x.flags & 6;
      const bool fitActive = (x.ft0TA < MaxFITTime && x.ft0A >= vetoAmpA) || (x.ft0TC < MaxFITTime && x.ft0C >= vetoAmpC) ||
                             (x.fv0TA < MaxFITTime && x.fv0A >= fv0ActiveAmp);
      const bool active = znBB || fitActive;
      if ((rofBCMode == RofBCModeCollOrActive && !(coll || active)) || (rofBCMode == RofBCModeColl && !coll) || (rofBCMode == RofBCModeActive && !active)) {
        continue;
      }
      forWindowRofs(b, [&](int k) {
        const auto& r = rofs[iTF][k];
        if (!r.stored) {
          return;
        }
        outRofBCs(r.row, static_cast<int16_t>(b - rt.rofStartInTF(k)), x.ft0A, x.ft0C, x.ft0TA, x.ft0TC, x.ft0Trg, x.fv0A, x.fv0TA, x.znaE, x.zncE, x.znaT, x.zncT, x.flags);
      });
    }

    // ---- vertices of the stored ROFs
    std::vector<int64_t> vtxRow(collisions.size(), -1);
    std::vector<std::pair<int32_t, int32_t>> vtxRof(collisions.size(), {-1, -1}); // (iTF, k)
    std::vector<int64_t> vtxBcInTF(collisions.size(), 0);
    std::vector<std::pair<int64_t, uint16_t>> vtxMcLabel; // (MC collision index, mask) of the stored vertices, in their order
    for (const auto& col : collisions) {
      hCounters->Fill(4);
      const int64_t g = col.template bc_as<BCsWithSels>().globalBC();
      size_t iTF = 0;
      int64_t b = 0;
      if (!locate(g, iTF, b)) {
        continue;
      }
      const int k = rofOfBC(b);
      if (k < 1 || !rofs[iTF][k].stored) {
        continue;
      }
      const auto tof = o2::upc::rof::tofBcOffset(tracks.sliceBy(tracksPerColl, col.globalIndex()), maxTofTimeRes);
      outVertices(rofs[iTF][k].row, col.posX(), col.posY(), col.posZ(), col.covXX(), col.covXY(), col.covYY(), col.covXZ(), col.covYZ(), col.covZZ(),
                  col.flags(), col.numContrib(), col.chi2(), static_cast<int16_t>(b - rt.rofStartInTF(k)), col.collisionTime(), col.collisionTimeRes(),
                  tof.first, tof.second);
      vtxRow[col.globalIndex()] = outVertices.lastIndex();
      vtxRof[col.globalIndex()] = {static_cast<int32_t>(iTF), k};
      vtxBcInTF[col.globalIndex()] = b;
      if constexpr (isMC) {
        vtxMcLabel.emplace_back(col.mcCollisionId(), col.mcMask());
      }
      hCounters->Fill(5);
    }

    // ---- MC truth: collisions, particles (all physical primaries of the signal and of low-multiplicity collisions, and every particle
    // with a stored track; ancestors included), then the labels
    std::vector<int64_t> mcCollRow, mcPartRow;
    if constexpr (isMC) {
      mcCollRow.assign(mcCollisions->size(), -1);
      mcPartRow.assign(mcParticles->size(), -1);
      std::vector<int> mult(mcCollisions->size(), 0);
      for (const auto& p : *mcParticles) {
        if (p.isPhysicalPrimary() && p.mcCollisionId() >= 0) {
          mult[p.mcCollisionId()]++;
        }
      }
      for (const auto& mc : *mcCollisions) {
        const int64_t g = mc.template bc_as<BCsWithSels>().globalBC();
        size_t iTF = 0;
        int64_t b = 0;
        int64_t rofRow = -1;
        if (locate(g, iTF, b)) {
          const int k = rofOfBC(b);
          if (k >= 1) {
            rofRow = rofs[iTF][k].row;
          }
        }
        outMcCollisions(rofRow, static_cast<uint64_t>(g), mc.generatorsID(), mc.posZ(), mc.impactParameter(), mult[mc.globalIndex()]);
        mcCollRow[mc.globalIndex()] = outMcCollisions.lastIndex();
      }
      // particles to keep
      std::vector<uint8_t> keep(mcParticles->size(), 0);
      for (const auto& p : *mcParticles) {
        if (!p.isPhysicalPrimary() || p.mcCollisionId() < 0) {
          continue;
        }
        const auto mc = p.mcCollision();
        const bool signal = ((mc.generatorsID() >> 7) & 0xf) == signalSourceId;
        if (signal || mult[p.mcCollisionId()] <= mcMaxMultAll) {
          keep[p.globalIndex()] = 1;
        }
      }
      for (const auto& trk : tracks) {
        const int64_t row = trk.collisionId() >= 0 ? vtxRow[trk.collisionId()] : -1;
        const auto& oa = orphanAt[trk.globalIndex()];
        const bool storedOrphan = oa.k >= 1 && rofs[oa.iTF][oa.k].stored;
        const bool stored = storedOrphan || (row >= 0 && (storeTPCOnlyTracks || !isTPCOnly(trk)));
        if (stored && trk.has_mcParticle()) {
          keep[trk.mcParticleId()] = 1;
        }
      }
      // ancestors (iterate until stable: mothers have lower or higher indices depending on the generator)
      for (bool changed = true; changed;) {
        changed = false;
        for (const auto& p : *mcParticles) {
          if (!keep[p.globalIndex()] || !p.has_mothers()) {
            continue;
          }
          for (const auto& m : p.mothersIds()) {
            if (m >= 0 && m < static_cast<int>(keep.size()) && !keep[m]) {
              keep[m] = 1;
              changed = true;
            }
          }
        }
      }
      int64_t next = 0;
      for (size_t i = 0; i < keep.size(); ++i) {
        if (keep[i]) {
          mcPartRow[i] = next++;
        }
      }
      for (const auto& p : *mcParticles) {
        if (!keep[p.globalIndex()]) {
          continue;
        }
        std::vector<int32_t> mothers;
        if (p.has_mothers()) {
          for (const auto& m : p.mothersIds()) {
            mothers.push_back(m >= 0 && m < static_cast<int>(mcPartRow.size()) ? static_cast<int32_t>(mcPartRow[m]) : -1);
          }
        }
        outMcParticles(p.mcCollisionId() >= 0 ? mcCollRow[p.mcCollisionId()] : -1, p.pdgCode(), p.statusCode(), p.flags(), mothers, p.px(), p.py(), p.pz(), p.e());
      }
      for (const auto& [mcId, mask] : vtxMcLabel) {
        outMcVtxLabels(mcId >= 0 && mcId < static_cast<int64_t>(mcCollRow.size()) ? mcCollRow[mcId] : -1, mask);
      }
    }

    // ---- tracks of the stored ROFs: associated to a stored vertex, or orphans placed in a stored ROF
    for (const auto& trk : tracks) {
      int64_t rofRow = -1, vRow = -1;
      float tInRof = 0.f;
      uint8_t flags = 0;
      if (trk.collisionId() >= 0 && orphanAt[trk.globalIndex()].k < 1) {
        vRow = vtxRow[trk.collisionId()];
        if (vRow < 0 || (!storeTPCOnlyTracks && isTPCOnly(trk))) {
          continue;
        }
        const auto [iTF, k] = vtxRof[trk.collisionId()];
        rofRow = rofs[iTF][k].row;
        tInRof = static_cast<float>((vtxBcInTF[trk.collisionId()] - rt.rofStartInTF(k)) * o2::constants::lhc::LHCBunchSpacingNS + std::get<0>(trackTimeStored(trk)));
        flags |= trk.isPVContributor() ? 1 : 0;
      } else {
        const auto& p = orphanAt[trk.globalIndex()];
        if (p.k < 1 || !rofs[p.iTF][p.k].stored) {
          continue;
        }
        rofRow = rofs[p.iTF][p.k].row;
        tInRof = p.tInRof;
        flags |= 2;
        hCounters->Fill(9);
      }
      [[maybe_unused]] const auto [tCentre, tErr, tFlags] = trackTimeStored(trk);
      flags |= tFlags;
      outTracks(rofRow, vRow, flags, tInRof, tErr, trk.x(), trk.alpha(), trk.y(), trk.z(), trk.snp(), trk.tgl(), trk.signed1Pt());
      outTracksCov(trk.sigmaY(), trk.sigmaZ(), trk.sigmaSnp(), trk.sigmaTgl(), trk.sigma1Pt(), trk.rhoZY(), trk.rhoSnpY(), trk.rhoSnpZ(), trk.rhoTglY(),
                   trk.rhoTglZ(), trk.rhoTglSnp(), trk.rho1PtY(), trk.rho1PtZ(), trk.rho1PtSnp(), trk.rho1PtTgl());
      outTracksExtra(trk.detectorMap(), trk.itsClusterSizes(), trk.tpcNClsFindable(), static_cast<int16_t>(trk.tpcNClsFound()),
                     static_cast<int16_t>(trk.tpcNClsCrossedRows()), trk.tpcNClsShared(), trk.itsChi2NCl(), trk.tpcChi2NCl(), trk.tpcInnerParam(),
                     trk.length(), trk.tofExpMom());
      outTracksPID(trk.tpcSignal(), trk.tpcNSigmaEl(), trk.tpcNSigmaMu(), trk.tpcNSigmaPi(), trk.tpcNSigmaKa(), trk.tpcNSigmaPr());
      if constexpr (isMC) {
        const int64_t lab = trk.has_mcParticle() ? mcPartRow[trk.mcParticleId()] : -1;
        outMcTrackLabels(lab, trk.mcMask());
      }
      hCounters->Fill(7);
    }
  }

  void processData(BCsWithSels const& bcs, CollisionsWithSels const& collisions, TracksFull const& tracks, aod::AmbiguousTracks const& ambTracks,
                   aod::FT0s const& ft0s, aod::FV0As const& fv0s, aod::FDDs const& fdds, aod::Zdcs const& zdcs)
  {
    processImpl<false>(bcs, collisions, tracks, tracksPerCollision, ambTracks, ft0s, fv0s, fdds, zdcs);
  }
  PROCESS_SWITCH(UpcRofSkimProducer, processData, "Process reconstructed data", true);

  void processMC(BCsWithSels const& bcs, CollisionsWithSelsMC const& collisions, TracksFullMC const& tracks, aod::AmbiguousTracks const& ambTracks,
                 aod::FT0s const& ft0s, aod::FV0As const& fv0s, aod::FDDs const& fdds, aod::Zdcs const& zdcs, aod::McCollisions const& mcCollisions,
                 aod::McParticles const& mcParticles)
  {
    processImpl<true>(bcs, collisions, tracks, tracksPerCollisionMC, ambTracks, ft0s, fv0s, fdds, zdcs, &mcCollisions, &mcParticles);
  }
  PROCESS_SWITCH(UpcRofSkimProducer, processMC, "Process reconstructed MC with MC truth", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& context)
{
  metadataInfo.initMetadata(context);
  return WorkflowSpec{adaptAnalysisTask<UpcRofSkimProducer>(context)};
}
