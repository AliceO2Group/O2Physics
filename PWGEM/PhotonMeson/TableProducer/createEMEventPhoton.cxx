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

/// \file createEMEventPhoton.cxx
/// \brief This code produces reduced events for photon analyses.
/// \author Daiki Sekihata, daiki.sekihata@cern.ch

#include "PWGEM/PhotonMeson/DataModel/EventTables.h"
#include "PWGEM/PhotonMeson/DataModel/gammaTables.h"
#include "PWGEM/PhotonMeson/Utils/EventUtilities.h"
//
#include "PWGJE/DataModel/Jet.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/CCDB/TriggerAliases.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/Qvectors.h"

#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Concepts.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/runDataProcessing.h>

#include <TH1.h>
#include <TH2.h>

#include <concepts>
#include <cstddef>
#include <cstdint>
#include <ranges>
#include <string>
#include <unordered_map>
#include <utility>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::soa;

using MyBCs = soa::Join<aod::BCsWithTimestamps, aod::BcSels>;
using MyQvectors = soa::Join<aod::QvectorFT0CVecs, aod::QvectorFT0AVecs, aod::QvectorFT0MVecs, aod::QvectorFV0AVecs, aod::QvectorBPosVecs, aod::QvectorBNegVecs, aod::QvectorBTotVecs>;

using MyCollisions = soa::Join<aod::Collisions, aod::EvSels, aod::PMEvSels, aod::EMEoIs, aod::Mults>;
using MyCollisionsCent = soa::Join<MyCollisions, aod::CentFT0Ms, aod::CentFT0As, aod::CentFT0Cs>; // centrality table has dependency on multiplicity table.
using MyCollisionsCentQvec = soa::Join<MyCollisionsCent, MyQvectors>;

using MyCollisionsMC = soa::Join<MyCollisions, aod::McCollisionLabels>;
using MyCollisionsMCCent = soa::Join<MyCollisionsMC, aod::CentFT0Ms, aod::CentFT0As, aod::CentFT0Cs>; // centrality table has dependency on multiplicity table.
using MyCollisionsMCCentQvec = soa::Join<MyCollisionsMCCent, MyQvectors>;

struct CreateEMEventPhoton {
  Produces<o2::aod::PMEvents> event;
  Produces<o2::aod::EMEventsAlias> eventalias;
  Produces<o2::aod::EMEventsMult_000> eventMult;
  Produces<o2::aod::EMEventsCent_000> eventCent;
  Produces<o2::aod::EMEventsQvec_001> eventQvec;
  Produces<o2::aod::EMSWTriggerBits> emswtbit;
  Produces<o2::aod::EMEventNormInfos_001> event_norm_info;
  Produces<o2::aod::EMEventsWeight> eventWeights;
  Produces<o2::aod::EMEventsXY> eventXY;   // filled only with fillVertex
  Produces<o2::aod::EMEventsCov> eventCov; // filled only with fillVertex

  enum class EMEventType : int {
    kEvent = 0,
    kEvent_Cent = 1,
    kEvent_Cent_Qvec = 2,
    kEvent_JJ = 3,
  };

  Configurable<bool> fillVertex{"fillVertex", false, "fill EMEventsXY and EMEventsCov (primary vertex x, y, covariance, chi2; the tables are written in any case, empty if false), joinable to PMEvents: needed by the co-reconstructed mixed event on derived data (photon-mixed-event-producer processDerived)"};
  Configurable<bool> needEMCTrigger{"needEMCTrigger", false, "flag to only save events which have kTVXinEMC trigger bit. To reduce PbPb derived data size"};
  Configurable<bool> needPHSTrigger{"needPHSTrigger", false, "flag to only save events which have kTVXinPHOS trigger bit. To reduce PbPb derived data size"};
  Configurable<bool> enableJJHistograms{"enableJJHistograms", false, "flag to fill JJ QA histograms for outlier rejection"};
  Configurable<float> maxpTJetOverpTHard{"maxpTJetOverpTHard", 2., "set weight to 0 for JJ events with larger pTJet/pTHard"};

  HistogramRegistry registry{"registry"};

  /// \brief Get the Q vector of one harmonic, or the default value if it is not available
  /// \param reVec real parts of the Q vector for all harmonics
  /// \param imVec imaginary parts of the Q vector for all harmonics
  /// \param harmonicIdx index of the harmonic in reVec/imVec
  /// \param amplitude amplitude (or number of tracks) of the detector. The Q vector is invalid if it is <= MinQvecAmplitude,
  ///        same as in Common/TableProducer/qVectorsTable.cxx. There the default value is overwritten by the corrections.
  template <std::ranges::random_access_range TVec>
    requires std::ranges::sized_range<TVec> && std::convertible_to<std::ranges::range_value_t<TVec>, float>
  std::pair<float, float> qvecOrDefault(TVec const& reVec, TVec const& imVec, std::size_t harmonicIdx, float amplitude)
  {
    using o2::aod::pwgem::pm::utils::event::InvalidQvec;
    if (amplitude <= o2::aod::pwgem::pm::utils::event::MinQvecAmplitude || harmonicIdx >= reVec.size() || harmonicIdx >= imVec.size()) {
      return {InvalidQvec, InvalidQvec};
    }
    return {reVec[harmonicIdx], imVec[harmonicIdx]};
  }

  void init(o2::framework::InitContext&)
  {
    auto hEventCounter = registry.add<TH1>("hEventCounter", "hEventCounter", kTH1I, {{7, 0.5f, 7.5f}});
    hEventCounter->GetXaxis()->SetBinLabel(1, "all");
    hEventCounter->GetXaxis()->SetBinLabel(2, "sel8");

    if (enableJJHistograms) {
      auto hJJ_pTHardVsJetpT = registry.add<TH2>("hJJ_pTHardVsJetpT", "hJJ_pTHardVsJetpT;#bf{#it{p}_{T}^{hard}};#bf{#it{p}_{T}^{leading jet}}", kTH2F, {{500, 0, 1000}, {500, 0, 1000}});
    }
  }

  template <bool isMC, bool isTriggerAnalysis, EMEventType eventtype, o2::soa::is_table TCollisions, o2::soa::is_table TBCs>
  void skimEvent(TCollisions const& collisions, TBCs const&)
  {

    for (const auto& collision : collisions) {
      if constexpr (isMC) {
        if (!collision.has_mcCollision()) {
          continue;
        }
      }

      auto bc = collision.template bc_as<TBCs>(); // use this for Zorro

      if (needEMCTrigger && !collision.alias_bit(kTVXinEMC)) {
        continue;
      }
      if (needPHSTrigger && !collision.alias_bit(kTVXinPHOS)) {
        continue;
      }

      if (collision.selection_bit(o2::aod::evsel::kIsTriggerTVX)) {
        auto posZint16 = static_cast<int16_t>(collision.posZ() * 100.f);
        if (posZint16 == 0.f) {
          if (collision.posZ() < 0) {
            posZint16 = -1;
          } else {
            posZint16 = +1;
          }
        }
        if constexpr (eventtype == EMEventType::kEvent_Cent || eventtype == EMEventType::kEvent_Cent_Qvec) {
          event_norm_info(collision.selection_raw(), collision.rct_raw(), posZint16, static_cast<uint16_t>(collision.centFT0C() * 500.f));
        } else {
          event_norm_info(collision.selection_raw(), collision.rct_raw(), posZint16, static_cast<uint16_t>(105.f * 500.f));
        }
      }

      if (!collision.isSelected()) {
        continue;
      }

      if (!collision.isEoI()) { // events with at least 1 photon for data reduction.
        continue;
      }

      const float qDefault = o2::aod::pwgem::pm::utils::event::InvalidQvec; // default value for q vectors if not obtained

      registry.fill(HIST("hEventCounter"), 1);

      if (collision.sel8()) {
        registry.fill(HIST("hEventCounter"), 2);
      }

      event(collision.globalIndex(), bc.runNumber(), bc.globalBC(), collision.selection_raw(), collision.rct_raw(), bc.timestamp(),
            collision.posZ(),
            collision.numContrib(), collision.trackOccupancyInTimeRange(), collision.ft0cOccupancyInTimeRange());
      eventalias(collision.alias_raw());

      if (fillVertex) {
        eventXY(collision.posX(), collision.posY());
        eventCov(collision.covXX(), collision.covXY(), collision.covXZ(), collision.covYY(), collision.covYZ(), collision.covZZ(), collision.chi2());
      }

      eventMult(collision.multFT0A(), collision.multFT0C(), collision.multNTracksPV(), collision.multNTracksPVeta1(), collision.multNTracksPVetaHalf());

      if constexpr (eventtype != EMEventType::kEvent_JJ) {
        eventWeights(1.f);
      }

      if constexpr (eventtype == EMEventType::kEvent_Cent) {
        eventCent(collision.centFT0M(), collision.centFT0A(), collision.centFT0C());
        eventQvec(qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault,
                  qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault);
      } else if constexpr (eventtype == EMEventType::kEvent_Cent_Qvec) {
        eventCent(collision.centFT0M(), collision.centFT0A(), collision.centFT0C());
        // harmonic index 0: q2, index 1: q3
        const auto [q2xft0m, q2yft0m] = qvecOrDefault(collision.qvecFT0MReVec(), collision.qvecFT0MImVec(), 0, collision.sumAmplFT0M());
        const auto [q2xft0a, q2yft0a] = qvecOrDefault(collision.qvecFT0AReVec(), collision.qvecFT0AImVec(), 0, collision.sumAmplFT0A());
        const auto [q2xft0c, q2yft0c] = qvecOrDefault(collision.qvecFT0CReVec(), collision.qvecFT0CImVec(), 0, collision.sumAmplFT0C());
        const auto [q2xfv0a, q2yfv0a] = qvecOrDefault(collision.qvecFV0AReVec(), collision.qvecFV0AImVec(), 0, collision.sumAmplFV0A());
        const auto [q2xbpos, q2ybpos] = qvecOrDefault(collision.qvecBPosReVec(), collision.qvecBPosImVec(), 0, static_cast<float>(collision.nTrkBPos()));
        const auto [q2xbneg, q2ybneg] = qvecOrDefault(collision.qvecBNegReVec(), collision.qvecBNegImVec(), 0, static_cast<float>(collision.nTrkBNeg()));
        const auto [q2xbtot, q2ybtot] = qvecOrDefault(collision.qvecBTotReVec(), collision.qvecBTotImVec(), 0, static_cast<float>(collision.nTrkBTot()));

        const auto [q3xft0m, q3yft0m] = qvecOrDefault(collision.qvecFT0MReVec(), collision.qvecFT0MImVec(), 1, collision.sumAmplFT0M());
        const auto [q3xft0a, q3yft0a] = qvecOrDefault(collision.qvecFT0AReVec(), collision.qvecFT0AImVec(), 1, collision.sumAmplFT0A());
        const auto [q3xft0c, q3yft0c] = qvecOrDefault(collision.qvecFT0CReVec(), collision.qvecFT0CImVec(), 1, collision.sumAmplFT0C());
        const auto [q3xfv0a, q3yfv0a] = qvecOrDefault(collision.qvecFV0AReVec(), collision.qvecFV0AImVec(), 1, collision.sumAmplFV0A());
        const auto [q3xbpos, q3ybpos] = qvecOrDefault(collision.qvecBPosReVec(), collision.qvecBPosImVec(), 1, static_cast<float>(collision.nTrkBPos()));
        const auto [q3xbneg, q3ybneg] = qvecOrDefault(collision.qvecBNegReVec(), collision.qvecBNegImVec(), 1, static_cast<float>(collision.nTrkBNeg()));
        const auto [q3xbtot, q3ybtot] = qvecOrDefault(collision.qvecBTotReVec(), collision.qvecBTotImVec(), 1, static_cast<float>(collision.nTrkBTot()));

        eventQvec(q2xft0m, q2yft0m, q2xft0a, q2yft0a, q2xft0c, q2yft0c, q2xfv0a, q2yfv0a, q2xbpos, q2ybpos, q2xbneg, q2ybneg, q2xbtot, q2ybtot,
                  q3xft0m, q3yft0m, q3xft0a, q3yft0a, q3xft0c, q3yft0c, q3xfv0a, q3yfv0a, q3xbpos, q3ybpos, q3xbneg, q3ybneg, q3xbtot, q3ybtot);
      } else {
        eventCent(105.f, 105.f, 105.f);
        eventQvec(qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault,
                  qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault, qDefault);
      }
    } // end of collision loop

  } // end of skimEvent

  Preslice<aod::FullMCParticleLevelJets> perCollision_jet = aod::jet::mcCollisionId;

  using MyJJCollisions = soa::Join<aod::McCollisions, aod::HepMCXSections>;

  void fillEventWeights(MyCollisionsMC const& collisions, MyJJCollisions const&, aod::FullMCParticleLevelJets const& jets)
  {
    for (const auto& collision : collisions) {
      if (!collision.has_mcCollision()) {
        continue;
      }
      if (!collision.isSelected()) {
        continue;
      }

      auto mcCollision = collision.mcCollision_as<MyJJCollisions>();

      // Outlier rejection: Set weight to 0 for events with large pTJet/pTHard
      // ----------------------------------------------------------------------
      auto jetsInThisCollision = jets.sliceBy(perCollision_jet, mcCollision.globalIndex());
      float collisionWeight = mcCollision.weight();
      for (const auto& jet : jetsInThisCollision) {
        if (jet.pt() > maxpTJetOverpTHard * mcCollision.ptHard()) {
          collisionWeight = 0.f;
        }
        registry.fill(HIST("hJJ_pTHardVsJetpT"), mcCollision.ptHard(), jet.pt());
      }

      eventWeights(collisionWeight);
    }
  }

  // for data
  void processEvent(MyCollisions const& collisions, MyBCs const& bcs)
  {
    skimEvent<false, false, EMEventType::kEvent>(collisions, bcs);
  }
  PROCESS_SWITCH(CreateEMEventPhoton, processEvent, "process event info", false);

  void processEvent_Cent(MyCollisionsCent const& collisions, MyBCs const& bcs)
  {
    skimEvent<false, false, EMEventType::kEvent_Cent>(collisions, bcs);
  }
  PROCESS_SWITCH(CreateEMEventPhoton, processEvent_Cent, "process event info", false);

  void processEvent_Cent_Qvec(MyCollisionsCentQvec const& collisions, MyBCs const& bcs)
  {
    skimEvent<false, false, EMEventType::kEvent_Cent_Qvec>(collisions, bcs);
  }
  PROCESS_SWITCH(CreateEMEventPhoton, processEvent_Cent_Qvec, "process event info", false);

  // void processEvent_SWT(MyCollisionsWithSWT const& collisions, MyBCs const& bcs)
  // {
  //   skimEvent<false, true, EMEventType::kEvent>(collisions, bcs);
  // }
  // PROCESS_SWITCH(CreateEMEventPhoton, processEvent_SWT, "process event info", false);

  // void processEvent_SWT_Cent(MyCollisionsWithSWT_Cent const& collisions, MyBCs const& bcs)
  // {
  //   skimEvent<false, true, EMEventType::kEvent_Cent>(collisions, bcs);
  // }
  // PROCESS_SWITCH(CreateEMEventPhoton, processEvent_SWT_Cent, "process event info", false);

  // void processEvent_SWT_Cent_Qvec(MyCollisionsWithSWT_Cent_Qvec const& collisions, MyBCs const& bcs)
  // {
  //   skimEvent<false, true, EMEventType::kEvent_Cent_Qvec>(collisions, bcs);
  // }
  // PROCESS_SWITCH(CreateEMEventPhoton, processEvent_SWT_Cent_Qvec, "process event info", false);

  // for MC
  void processEventMC(MyCollisionsMC const& collisions, MyBCs const& bcs)
  {
    skimEvent<true, false, EMEventType::kEvent>(collisions, bcs);
  }
  PROCESS_SWITCH(CreateEMEventPhoton, processEventMC, "process event info", false);

  void processEventJJMC(MyCollisionsMC const& collisions, MyJJCollisions const& mcCollisions, MyBCs const& bcs, aod::FullMCParticleLevelJets const& jets)
  {
    skimEvent<true, false, EMEventType::kEvent_JJ>(collisions, bcs);
    fillEventWeights(collisions, mcCollisions, jets);
  }
  PROCESS_SWITCH(CreateEMEventPhoton, processEventJJMC, "process event info", false);

  void processEventMC_Cent(MyCollisionsMCCent const& collisions, MyBCs const& bcs)
  {
    skimEvent<true, false, EMEventType::kEvent_Cent>(collisions, bcs);
  }
  PROCESS_SWITCH(CreateEMEventPhoton, processEventMC_Cent, "process event info", false);

  void processEventMC_Cent_Qvec(MyCollisionsMCCentQvec const& collisions, MyBCs const& bcs)
  {
    skimEvent<true, false, EMEventType::kEvent_Cent_Qvec>(collisions, bcs);
  }
  PROCESS_SWITCH(CreateEMEventPhoton, processEventMC_Cent_Qvec, "process event info", false);

  void processDummy(aod::Collisions const&) {}
  PROCESS_SWITCH(CreateEMEventPhoton, processDummy, "processDummy", true);
};
struct AssociatePhotonToEMEvent {
  Produces<o2::aod::V0KFEMEventIds> v0kfeventid;
  Produces<o2::aod::PCMFreeLegEMEventIds> freelegeventid;
  Produces<o2::aod::EMPrimaryElectronDaEMEventIds> prmeleventid;
  Produces<o2::aod::PHOSEMEventIds> phoseventid;
  Produces<o2::aod::EMCEMEventIds> emceventid;
  // Produces<o2::aod::EMPrimaryTrackEMEventIds> prmtrackeventid;

  Preslice<aod::V0PhotonsKF> perCollisionPCM = aod::v0photonkf::collisionId;
  PresliceUnsorted<aod::EMPrimaryElectronsFromDalitz> perCollisionEl = aod::emprimaryelectron::collisionId;
  Preslice<aod::PHOSClusters> perCollisionPHOS = aod::skimmedcluster::collisionId;
  Preslice<aod::SkimEMCClusters> perCollisionEMC = aod::skimmedcluster::collisionId;
  // Preslice<aod::EMPrimaryTracks> perCollision_track = aod::emprimarytrack::collisionId;

  void init(o2::framework::InitContext&) {}

  template <o2::soa::is_table TCollisions, o2::soa::is_table TPhotons, o2::framework::is_produces TEventIds, o2::framework::is_preslice TPreslice>
  void fillEventId(TCollisions const& collisions, TPhotons const& photons, TEventIds& eventIds, TPreslice const& perCollision)
  {
    for (const auto& collision : collisions) {
      auto photonsColl = photons.sliceBy(perCollision, collision.collisionId());
      int ng = photonsColl.size();
      for (int ig = 0; ig < ng; ig++) {
        eventIds(collision.globalIndex());
      } // end of photon loop
    } // end of collision loop
  }

  // This struct is for both data and MC.
  // Note that reconstructed collisions without mc collisions are already rejected in CreateEMEventPhoton in MC.

  void processPCM(aod::PMEvents const& collisions, aod::V0PhotonsKF const& photons)
  {
    fillEventId(collisions, photons, v0kfeventid, perCollisionPCM);
  }

  // free legs of run 1 (PCMFreeLegIds, linked derived data): one row per free leg, in its order; -1 when the collision has no PMEvent
  void processPCMFreeLegs(aod::PMEvents const& collisions, aod::PCMFreeLegIds const& freeLegs)
  {
    std::unordered_map<int, int> eventOf;
    for (const auto& collision : collisions) {
      eventOf[collision.collisionId()] = collision.globalIndex();
    }
    for (const auto& leg : freeLegs) {
      const auto it = eventOf.find(leg.collisionId());
      freelegeventid(it == eventOf.end() ? -1 : it->second);
    }
  }

  // free legs of run 1 with their parameters (PCMFreeLegs, self-contained derived data, donor events only)
  void processPCMFreeLegsFull(aod::PMEvents const& collisions, aod::PCMFreeLegs const& freeLegs)
  {
    std::unordered_map<int, int> eventOf;
    for (const auto& collision : collisions) {
      eventOf[collision.collisionId()] = collision.globalIndex();
    }
    for (const auto& leg : freeLegs) {
      const auto it = eventOf.find(leg.collisionId());
      freelegeventid(it == eventOf.end() ? -1 : it->second);
    }
  }

  void processElectronFromDalitz(aod::PMEvents const& collisions, aod::EMPrimaryElectronsFromDalitz const& tracks)
  {
    fillEventId(collisions, tracks, prmeleventid, perCollisionEl);
  }

  void processPHOS(aod::PMEvents const& collisions, aod::PHOSClusters const& photons)
  {
    fillEventId(collisions, photons, phoseventid, perCollisionPHOS);
  }

  void processEMC(aod::PMEvents const& collisions, aod::SkimEMCClusters const& photons)
  {
    fillEventId(collisions, photons, emceventid, perCollisionEMC);
  }

  // void processChargedTrack(aod::PMEvents const& collisions, aod::EMPrimaryTracks const& tracks)
  // {
  //   fillEventId(collisions, tracks, prmtrackeventid, perCollision_track);
  // }

  void processDummy(aod::PMEvents const&) {}

  PROCESS_SWITCH(AssociatePhotonToEMEvent, processPCM, "process pcm-event indexing", false);
  PROCESS_SWITCH(AssociatePhotonToEMEvent, processPCMFreeLegs, "free legs of run 1 (PCMFreeLegIds) -> derived event index, for the mixer on linked derived data", false);
  PROCESS_SWITCH(AssociatePhotonToEMEvent, processPCMFreeLegsFull, "free legs of run 1 with parameters (PCMFreeLegs) -> derived event index, for the mixer on self-contained derived data", false);
  PROCESS_SWITCH(AssociatePhotonToEMEvent, processElectronFromDalitz, "process dalitzee-event indexing", false);
  PROCESS_SWITCH(AssociatePhotonToEMEvent, processPHOS, "process phos-event indexing", false);
  PROCESS_SWITCH(AssociatePhotonToEMEvent, processEMC, "process emc-event indexing", false);
  // PROCESS_SWITCH(AssociatePhotonToEMEvent, processChargedTrack, "process indexing for charged tracks", false);
  PROCESS_SWITCH(AssociatePhotonToEMEvent, processDummy, "process dummy", true);
};
WorkflowSpec defineDataProcessing(ConfigContext const& context)
{
  return WorkflowSpec{
    adaptAnalysisTask<CreateEMEventPhoton>(context, TaskName{"create-emevent-photon"}),
    adaptAnalysisTask<AssociatePhotonToEMEvent>(context, TaskName{"associate-photon-to-emevent"}),
  };
}
