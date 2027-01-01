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

/// \file highPtTrackProducer.cxx
/// \brief Produces packed tables of events and their high-pT tracks
/// \author Bong-Hwi Lim <bong-hwi.lim@cern.ch>

#include "PWGLF/DataModel/LFHighPtTrackTables.h"
#include "PWGLF/Utils/collisionCuts.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/CCDB/RCTSelectionFlags.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/runDataProcessing.h>

#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <string>

using namespace o2;
using namespace o2::framework;
using namespace o2::aod::rctsel;
namespace highpt = o2::aod::lfhighpt;

struct HighPtTrackProducer {
  Produces<aod::LfHighPtColls> highPtColls;
  Produces<aod::LfHighPtTracks> highPtTracks;
  Produces<aod::LfHighPtMcTracks> highPtMcTracks;
  Produces<aod::LfHighPtMcParts> highPtMcParts;
  Service<o2::framework::O2DatabasePDG> pdg{};

  static constexpr int ChargeThreshold = 3; // PDG charge units: 3 = |e|
  static constexpr float MaxEtaPacked = 1.27f;
  static constexpr double TightDcaXYOffset = 0.004;
  static constexpr double TightDcaXYSlope = 0.013;

  Configurable<int> cfgAcceptSplitCollisions{"cfgAcceptSplitCollisions", 0, "0: only look at mcCollisions that are not split; 1: accept split mcCollisions"};

  struct : ConfigurableGroup {
    Configurable<float> cfgEvtZvtx{"cfgEvtZvtx", 12.f, "Evt sel: Max. z-Vertex (cm)"};
    Configurable<float> cfgCentMin{"cfgCentMin", 0.0f, "Min centrality"};
    Configurable<float> cfgCentMax{"cfgCentMax", 80.0f, "Max centrality"};
    Configurable<int> cfgEvtOccupancyInTimeRangeMax{"cfgEvtOccupancyInTimeRangeMax", -1, "Evt sel: maximum track occupancy"};
    Configurable<int> cfgEvtOccupancyInTimeRangeMin{"cfgEvtOccupancyInTimeRangeMin", -1, "Evt sel: minimum track occupancy"};
    Configurable<bool> cfgEvtTriggerCheck{"cfgEvtTriggerCheck", false, "Evt sel: check for trigger"};
    Configurable<bool> cfgEvtOfflineCheck{"cfgEvtOfflineCheck", true, "Evt sel: check for offline selection"};
    Configurable<bool> cfgEvtTriggerTVXSel{"cfgEvtTriggerTVXSel", false, "Evt sel: triggerTVX selection (MB)"};
    Configurable<bool> cfgEvtTFBorderCut{"cfgEvtTFBorderCut", false, "Evt sel: apply TF border cut"};
    Configurable<bool> cfgEvtUseITSTPCvertex{"cfgEvtUseITSTPCvertex", false, "Evt sel: use at lease on ITS-TPC track for vertexing"};
    Configurable<bool> cfgEvtZvertexTimedifference{"cfgEvtZvertexTimedifference", false, "Evt sel: apply Z-vertex time difference"};
    Configurable<bool> cfgEvtPileupRejection{"cfgEvtPileupRejection", true, "Evt sel: apply pileup rejection"};
    Configurable<bool> cfgEvtNoITSROBorderCut{"cfgEvtNoITSROBorderCut", false, "Evt sel: apply NoITSRO border cut"};
    Configurable<bool> cfgEvtCollInTimeRangeStandard{"cfgEvtCollInTimeRangeStandard", false, "Evt sel: apply NoCollInTimeRangeStandard (off: stored as event bit)"};
    Configurable<bool> cfgEvtUseRCTFlagChecker{"cfgEvtUseRCTFlagChecker", false, "Evt sel: apply RCT flag checker (off: stored as event bit)"};
    Configurable<std::string> cfgEvtRCTFlagCheckerLabel{"cfgEvtRCTFlagCheckerLabel", "CBT_hadronPID", "Evt sel: RCT flag checker label"};
    Configurable<bool> cfgEvtRCTFlagCheckerZDCCheck{"cfgEvtRCTFlagCheckerZDCCheck", false, "Evt sel: RCT flag checker ZDC check"};
    Configurable<bool> cfgEvtRCTFlagCheckerLimitAcceptAsBad{"cfgEvtRCTFlagCheckerLimitAcceptAsBad", false, "Evt sel: RCT flag checker treat Limited Acceptance As Bad"};
    Configurable<bool> cfgEvtGoodITSLayersAll{"cfgEvtGoodITSLayersAll", false, "Evt sel: cut time intervals with dead ITS staves (off: stored as event bit)"};
  } EventCuts;

  struct : ConfigurableGroup {
    Configurable<float> cfgMinPt{"cfgMinPt", 5.f, "Minimum pT of stored tracks (GeV/c)"};
    Configurable<float> cfgMaxEta{"cfgMaxEta", 1.0f, "Maximum |eta|"};
    Configurable<bool> cfgGlobalWoDCATrack{"cfgGlobalWoDCATrack", true, "Require global track without DCA cuts"};
    Configurable<float> cfgMaxDCAxy{"cfgMaxDCAxy", 0.05f, "Maximum |DCAxy| (cm)"};
    Configurable<float> cfgMaxDCAz{"cfgMaxDCAz", 1.f, "Maximum |DCAz| (cm)"};
  } TrackCuts;

  Configurable<int> cfgPrescale{"cfgPrescale", 1, "Keep 1 in N tracks below cfgPrescaleMaxPt (1: keep all, at most 255)"};
  Configurable<float> cfgPrescaleMaxPt{"cfgPrescaleMaxPt", 8.f, "Tracks below this pT are prescaled (GeV/c)"};

  o2::analysis::CollisonCuts colCuts;
  RCTFlagsChecker rctChecker;

  using CollisionCandidates = soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Ms, aod::CentFT0Cs, aod::CentFT0As>;
  using TrackCandidates = soa::Join<aod::FullTracks, aod::TracksCov, aod::TracksDCA, aod::TrackSelection>;
  using MCCollisionCandidates = soa::Join<CollisionCandidates, aod::McCollisionLabel>;
  using MCTrackCandidates = soa::Join<TrackCandidates, aod::McTrackLabel>;

  Preslice<MCTrackCandidates> perCollision = aod::track::collisionId;

  HistogramRegistry registry{"registry"};

  void init(InitContext const&)
  {
    if (doprocessData && doprocessMC) {
      LOGF(fatal, "processData and processMC fill the same table, enable only one");
    }
    if (TrackCuts.cfgMinPt < 1.f / highpt::QPtMax || TrackCuts.cfgMaxEta > MaxEtaPacked) {
      LOGF(fatal, "cfgMinPt below %f or cfgMaxEta above %f is outside the packed range", 1.f / highpt::QPtMax, MaxEtaPacked);
    }
    if (cfgPrescale < 1 || cfgPrescale > std::numeric_limits<uint8_t>::max()) {
      LOGF(fatal, "cfgPrescale has to be between 1 and 255");
    }

    colCuts.setCuts(EventCuts.cfgEvtZvtx, EventCuts.cfgEvtTriggerCheck, EventCuts.cfgEvtOfflineCheck, /*checkRun3*/ true, /*triggerTVXsel*/ false, EventCuts.cfgEvtOccupancyInTimeRangeMax, EventCuts.cfgEvtOccupancyInTimeRangeMin);
    colCuts.init(&registry);
    colCuts.setTriggerTVX(EventCuts.cfgEvtTriggerTVXSel);
    colCuts.setApplyTFBorderCut(EventCuts.cfgEvtTFBorderCut);
    colCuts.setApplyITSTPCvertex(EventCuts.cfgEvtUseITSTPCvertex);
    colCuts.setApplyZvertexTimedifference(EventCuts.cfgEvtZvertexTimedifference);
    colCuts.setApplyPileupRejection(EventCuts.cfgEvtPileupRejection);
    colCuts.setApplyNoITSROBorderCut(EventCuts.cfgEvtNoITSROBorderCut);
    colCuts.setApplyCollInTimeRangeStandard(EventCuts.cfgEvtCollInTimeRangeStandard);
    colCuts.setApplyGoodITSLayersAll(EventCuts.cfgEvtGoodITSLayersAll);
    colCuts.printCuts();
    rctChecker.init(EventCuts.cfgEvtRCTFlagCheckerLabel, EventCuts.cfgEvtRCTFlagCheckerZDCCheck, EventCuts.cfgEvtRCTFlagCheckerLimitAcceptAsBad);

    const AxisSpec ptAxis{{0.5, 1, 2, 3, 4, 5, 6, 8, 10, 15, 20, 30, 50, 100, 200, 300}, "p_{T} (GeV/c)"};
    registry.add("hTracksSelected", "Tracks before prescale", HistType::kTH2D, {ptAxis, {2, -2, 2, "charge"}});
  }

  template <typename TCollision>
  bool selectEvent(TCollision const& collision)
  {
    if (!colCuts.isSelected(collision)) {
      return false;
    }
    if (EventCuts.cfgEvtUseRCTFlagChecker && !rctChecker(collision)) {
      return false;
    }
    colCuts.fillQA(collision);
    return !(collision.centFT0C() < EventCuts.cfgCentMin || collision.centFT0C() > EventCuts.cfgCentMax);
  }

  template <typename TCollision>
  uint8_t eventBits(TCollision const& collision)
  {
    uint8_t bits = highpt::bitIf(collision.selection_bit(aod::evsel::kIsGoodITSLayersAll), highpt::kGoodITSLayersAll);
    bits |= highpt::bitIf(collision.selection_bit(aod::evsel::kNoCollInTimeRangeStandard), highpt::kNoCollInTimeRangeStandard);
    bits |= highpt::bitIf(rctChecker(collision), highpt::kRCT);
    bits |= highpt::bitIf(collision.selection_bit(aod::evsel::kIsGoodZvtxFT0vsPV), highpt::kGoodZvtxFT0vsPV);
    return bits;
  }

  template <typename TCollision>
  void fillCollision(TCollision const& collision)
  {
    highPtColls(highpt::binNumber(collision.centFT0C(), std::numeric_limits<uint8_t>::max()),
                highpt::packUniform(collision.posZ(), highpt::ZVtxInvStep, std::numeric_limits<int8_t>::max()),
                highpt::packOccupancy(collision.trackOccupancyInTimeRange()),
                eventBits(collision),
                collision.template bc_as<aod::BCs>().runNumber());
  }

  template <typename TTrack>
  bool selectTrack(TTrack const& track)
  {
    return (!TrackCuts.cfgGlobalWoDCATrack || track.isGlobalTrackWoDCA()) &&
           std::abs(track.eta()) <= TrackCuts.cfgMaxEta &&
           std::abs(track.dcaXY()) <= TrackCuts.cfgMaxDCAxy &&
           std::abs(track.dcaZ()) <= TrackCuts.cfgMaxDCAz;
  }

  static uint64_t mix(uint64_t x)
  {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30U)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27U)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31U);
  }

  static uint16_t packPhi(float phi) { return highpt::binNumber(phi * highpt::PhiBinsPerRadian, highpt::PhiBins - 1); }

  template <typename TParticle>
  int getCharge(TParticle const& particle)
  {
    auto pdgParticle = pdg->GetParticle(particle.pdgCode());
    return pdgParticle ? static_cast<int>(pdgParticle->Charge()) : 0;
  }

  // The index of a track in the unfiltered group of its collision and the event identity fix the prescale
  template <bool IsMC, typename TCollision, typename TTracks>
  void fillTracks(TCollision const& collision, TTracks const& tracks)
  {
    const auto bc = collision.template bc_as<aod::BCs>();
    const uint64_t eventHash = mix(mix(bc.runNumber()) ^ bc.globalBC());
    uint64_t index = 0;
    for (const auto& track : tracks) {
      const uint64_t trackIndex = index++;
      if (!selectTrack(track)) {
        continue;
      }
      const bool recoAbove = track.pt() >= TrackCuts.cfgMinPt;
      float genQPt = 0.f;
      uint8_t mcFlags = highpt::bitIf(recoAbove, highpt::kRecoAboveThreshold);
      if constexpr (IsMC) {
        if (track.has_mcParticle()) {
          const auto particle = track.mcParticle();
          const int charge = getCharge(particle);
          if (std::abs(charge) >= ChargeThreshold) {
            genQPt = charge / (ChargeThreshold * particle.pt());
            mcFlags |= highpt::kHasChargedParticle;
            if (particle.pt() >= TrackCuts.cfgMinPt) {
              mcFlags |= highpt::kGenAboveThreshold;
            }
            if (particle.isPhysicalPrimary()) {
              mcFlags |= highpt::kPhysicalPrimary;
            }
          }
        }
      }
      if (!recoAbove && !(mcFlags & highpt::kGenAboveThreshold)) {
        continue;
      }

      registry.fill(HIST("hTracksSelected"), track.pt(), track.sign());
      uint8_t weight = 1;
      if (cfgPrescale > 1 && track.pt() < cfgPrescaleMaxPt) {
        if (mix(eventHash ^ trackIndex) % cfgPrescale != 0) {
          continue;
        }
        weight = cfgPrescale;
      }

      uint8_t trackBits = highpt::bitIf(track.isGlobalTrack(), highpt::kGlobalTrack);
      trackBits |= highpt::bitIf(std::abs(track.dcaXY()) <= TightDcaXYOffset + TightDcaXYSlope / track.pt(), highpt::kTightDCAxy);
      trackBits |= highpt::bitIf(track.isPVContributor(), highpt::kPVContributor);
      trackBits |= highpt::bitIf(track.hasTOF(), highpt::kTOF);
      trackBits |= highpt::bitIf(track.hasTRD(), highpt::kTRD);

      int8_t tpcDelta = highpt::TpcDeltaMissing;
      if (track.tpcInnerParam() > 0.f) {
        const float tpcPt = track.tpcInnerParam() * track.pt() / track.p();
        tpcDelta = highpt::packUniform(1.f / tpcPt - 1.f / track.pt(), highpt::TpcDeltaInvStep, highpt::TpcDeltaMaxBin);
      }

      highPtTracks(highPtColls.lastIndex(),
                   highpt::packQPt(track.signed1Pt(), track.sign() < 0),
                   highpt::packUniform(track.eta(), highpt::EtaInvStep, std::numeric_limits<int8_t>::max()),
                   packPhi(track.phi()),
                   highpt::binNumber(std::log(track.sigma1Pt() / highpt::SigmaMin) / highpt::SigmaLogStep, highpt::SigmaCodes - 1),
                   tpcDelta,
                   highpt::packDca(track.dcaXY(), highpt::DcaXYBins),
                   highpt::packDca(track.dcaZ(), highpt::DcaZBins),
                   track.itsClusterMap(),
                   highpt::binNumber(track.tpcNClsFound(), std::numeric_limits<uint8_t>::max()),
                   highpt::binNumber(track.tpcNClsCrossedRows(), std::numeric_limits<uint8_t>::max()),
                   highpt::packChi2(track.tpcChi2NCl(), track.itsChi2NCl()),
                   trackBits,
                   weight);
      if constexpr (IsMC) {
        highPtMcTracks((mcFlags & highpt::kHasChargedParticle) ? highpt::packQPt(genQPt, genQPt < 0) : 0, mcFlags);
      }
    }
  }

  void processData(CollisionCandidates::iterator const& collision, TrackCandidates const& tracks, aod::BCs const&)
  {
    if (!selectEvent(collision)) {
      return;
    }
    fillCollision(collision);
    fillTracks<false>(collision, tracks);
  }
  PROCESS_SWITCH(HighPtTrackProducer, processData, "Fill the table from data", true);

  void processMC(aod::McCollisions::iterator const& mcCollision,
                 soa::SmallGroups<MCCollisionCandidates> const& collisions,
                 MCTrackCandidates const& tracks,
                 aod::McParticles const& mcParticles,
                 aod::BCs const&)
  {
    if (!(std::abs(mcCollision.posZ()) < EventCuts.cfgEvtZvtx)) {
      return;
    }
    if (collisions.size() < 1 || (cfgAcceptSplitCollisions == 0 && collisions.size() > 1)) {
      return;
    }
    for (const auto& collision : collisions) {
      if (!selectEvent(collision)) {
        return;
      }
    }

    // The generated particles are stored once, with the first reconstructed collision
    const auto firstRow = highPtColls.lastIndex() + 1;
    for (const auto& collision : collisions) {
      fillCollision(collision);
      fillTracks<true>(collision, tracks.sliceBy(perCollision, collision.globalIndex()));
    }

    for (const auto& particle : mcParticles) {
      const int charge = getCharge(particle);
      if (!particle.isPhysicalPrimary() || std::abs(charge) < ChargeThreshold ||
          std::abs(particle.eta()) > TrackCuts.cfgMaxEta || particle.pt() < TrackCuts.cfgMinPt) {
        continue;
      }
      highPtMcParts(firstRow,
                    highpt::packQPt(charge / (ChargeThreshold * particle.pt()), charge < 0),
                    highpt::packUniform(particle.eta(), highpt::EtaInvStep, std::numeric_limits<int8_t>::max()),
                    packPhi(particle.phi()));
    }
  }
  PROCESS_SWITCH(HighPtTrackProducer, processMC, "Fill the table and the MC tables from simulation", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<HighPtTrackProducer>(cfgc)};
}
