// Copyright 2019-2026 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

/// \file mlBasedTrackSelector.cxx
/// \brief D± → π± K∓ π±, D_s± → K± K∓ π±, Λc± → p± K∓ π± and Ξc± → p± K∓ π± skimming with a
///        track-level ML model: one multi-class model, a cut on the background score and on the score of
///        each prong role (prompt and non-prompt classes summed), then 3-prong combinatorics of the tracks
///        whose roles match
/// TEST ONLY, PLEASE DO NOT USE FOR ANALYSIS
/// \author Fabrizio Chinu <fabrizio.chinu@cern.ch>, Universita and INFN Torino

#include "PWGHF/Core/CentralityEstimation.h"
#include "PWGHF/Core/DecayChannels.h"
#include "PWGHF/Core/HfMlResponseHfTracks.h"
#include "PWGHF/Core/SelectorCuts.h"
#include "PWGHF/DataModel/AliasTables.h"
#include "PWGHF/DataModel/TrackIndexSkimmingTables.h"
#include "PWGHF/Utils/utilsAnalysis.h"
#include "PWGHF/Utils/utilsBfieldCCDB.h"
#include "PWGHF/Utils/utilsEvSelHf.h"
#include "PWGHF/Utils/utilsMcMatching.h"

#include "Common/CCDB/TriggerAliases.h"
#include "Common/Core/RecoDecay.h"
#include "Common/Core/ZorroSummary.h"
#include "Common/Core/trackUtilities.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/CollisionAssociationTables.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"
#include "Tools/ML/MlResponse.h"

#include <CCDB/BasicCCDBManager.h>
#include <CCDB/CcdbApi.h>
#include <CommonConstants/PhysicsConstants.h>
#include <DCAFitter/DCAFitterN.h>
#include <DetectorsBase/MatLayerCylSet.h>
#include <DetectorsBase/Propagator.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Array2D.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/runDataProcessing.h>
#include <ReconstructionDataFormats/DCA.h>
#include <ReconstructionDataFormats/Track.h>
#include <ReconstructionDataFormats/Vertex.h>

#include <TH1.h>

#include <Rtypes.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <string>
#include <string_view>
#include <vector>

using namespace o2;
using namespace o2::analysis;
using namespace o2::hf_evsel;
using namespace o2::aod;
using namespace o2::hf_centrality;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::constants::physics;

/// Bit positions of aod::HfSelTrack::isSelProng (only Cand3Prong is ever set here).
enum CandidateType {
  Cand2Prong = 0,
  Cand3Prong,
  CandV0bachelor,
  CandDstar,
  CandCascadeBachelor,
  NCandidateTypes
};

/// The 3-prong channels handled by this task.
enum Channel3Prong {
  ChannelDplusToPiKPi = 0,
  ChannelDsToKKPi,
  ChannelLcToPKPi,
  ChannelXicToPKPi,
  NChannels3Prong
};

constexpr std::array<int, NChannels3Prong> DecayTypeOfChannel{
  hf_cand_3prong::DecayType::DplusToPiKPi,
  hf_cand_3prong::DecayType::DsToKKPi,
  hf_cand_3prong::DecayType::LcToPKPi,
  hf_cand_3prong::DecayType::XicToPKPi};

/// Bit positions of aod::HfSelTrack::isIdentifiedPid filled by this task: the decision of the
/// track-level model, one bit per (channel, role). A track can be pion-like for one channel and
/// kaon-like for another, so the bits are independent. The D+, Ds and Lc bits keep the positions they
/// had before the Xic+ was added.
enum TrackMlRole {
  RolePionDplus = 0,
  RoleKaonDplus,
  RolePionDs,
  RoleKaonDs,
  RolePionLc,
  RoleKaonLc,
  RoleProtonLc,
  RolePionXic,
  RoleKaonXic,
  RoleProtonXic,
  NTrackMlRoles
};

/// Name of each role in the class names of the model (models.json of the training), in TrackMlRole
/// order. A class is named after its role, optionally followed by an origin suffix (ClassOriginSuffixes).
constexpr std::array<std::string_view, NTrackMlRoles> RoleNames{
  "pion_dplus", "kaon_dplus", "pion_ds", "kaon_ds", "pion_lc", "kaon_lc", "proton_lc", "pion_xic", "kaon_xic", "proton_xic"};
constexpr std::string_view ClassNameBkg{"background"};
constexpr std::array<std::string_view, 2> ClassOriginSuffixes{"_prompt", "_nonprompt"};

/// Species a prong can be identified as by the track-level model.
enum ProngSpecies {
  SpeciesPion = 0,
  SpeciesKaon,
  SpeciesProton,
  NProngSpecies
};

constexpr int NoRole = -1;
/// isIdentifiedPid bit of each (channel, species), NoRole if the channel has no prong of that species.
constexpr std::array<std::array<int, NProngSpecies>, NChannels3Prong> RoleOfChannel{{
  {{RolePionDplus, RoleKaonDplus, NoRole}},
  {{RolePionDs, RoleKaonDs, NoRole}},
  {{RolePionLc, RoleKaonLc, RoleProtonLc}},
  {{RolePionXic, RoleKaonXic, RoleProtonXic}},
}};

constexpr int NProngs = 3;    // prongs of the candidates built here
constexpr int NMassHypos = 2; // mass hypotheses per channel, i.e. the two orderings of the same-sign pair

/// Species of each prong, per channel and mass hypothesis, in the (same-sign, opposite-sign,
/// same-sign) prong ordering used by the combinatorics. The opposite-sign prong is the kaon in
/// every channel; the same-sign pair is (π, π) for the D+, (K, π) for the Ds, (p, π) for the Lc and Xic+.
constexpr std::array<std::array<std::array<int, NProngs>, NMassHypos>, NChannels3Prong> SpeciesOfProng{{
  {{{{SpeciesPion, SpeciesKaon, SpeciesPion}}, {{SpeciesPion, SpeciesKaon, SpeciesPion}}}},
  {{{{SpeciesKaon, SpeciesKaon, SpeciesPion}}, {{SpeciesPion, SpeciesKaon, SpeciesKaon}}}},
  {{{{SpeciesProton, SpeciesKaon, SpeciesPion}}, {{SpeciesPion, SpeciesKaon, SpeciesProton}}}},
  {{{{SpeciesProton, SpeciesKaon, SpeciesPion}}, {{SpeciesPion, SpeciesKaon, SpeciesProton}}}},
}};

/// \return the isIdentifiedPid bit required on prong iProng by mass hypothesis iHypo of channel iChannel
constexpr int roleOfProng(const int iChannel, const int iHypo, const int iProng)
{
  return RoleOfChannel[iChannel][SpeciesOfProng[iChannel][iHypo][iProng]];
}

/// \return the roles allowed on prong iProng by any mass hypothesis of channel iChannel
constexpr uint32_t maskOfProng(const int iChannel, const int iProng)
{
  uint32_t mask{0u};
  for (int iHypo = 0; iHypo < NMassHypos; iHypo++) {
    mask |= (1u << static_cast<uint32_t>(roleOfProng(iChannel, iHypo, iProng))); // a species without a role does not compile here
  }
  return mask;
}

/// Roles allowed in the opposite-sign slot and in the first same-sign slot, per channel. The two
/// same-sign slots are symmetric, since the second mass hypothesis swaps them.
constexpr auto MaskOppOfChannel = [] {
  std::array<uint32_t, NChannels3Prong> masks{};
  for (int iChannel = 0; iChannel < NChannels3Prong; iChannel++) {
    masks[iChannel] = maskOfProng(iChannel, 1);
  }
  return masks;
}();
constexpr auto MaskSameOfChannel = [] {
  std::array<uint32_t, NChannels3Prong> masks{};
  for (int iChannel = 0; iChannel < NChannels3Prong; iChannel++) {
    masks[iChannel] = maskOfProng(iChannel, 0) | maskOfProng(iChannel, 2);
  }
  return masks;
}();

constexpr double PtMaxModel = 1.e10;

/// Where the combinatorics spends its time, accumulated in seconds into hTiming.
enum TimingStep {
  TimeLoopTotal = 0,  ///< everything inside the triple loop
  TimeFit2Prong,      ///< the 2-track vertex used to skip pairs early
  TimeFit3Prong,      ///< the 3-track vertex of the surviving triplets
  TimeCacheFill,      ///< building the per-collision prong cache, propagation included
  TimeCachePropagate, ///< only the re-propagation inside that build
  NTimingSteps
};

/// How often each stage of the triple loop runs, accumulated into hLoopCounters.
enum LoopCounter {
  CountPairsSeen = 0,      ///< (same-sign, opposite-sign) pairs reached
  CountPairsCandidateOk,   ///< ... of those, surviving the ML pair test
  CountFit2Prong,          ///< ... of those, handed to the 2-prong fitter
  CountPairsRejected2P,    ///< ... of those, dropped by the 2-track vertex
  CountTripletsEnumerated, ///< triplets built from the surviving pairs
  CountTripletsWritten,    ///< ... of those, written to the skim
  CountTracksCached,       ///< associations put into the prong cache
  CountTracksPropagated,   ///< ... of those, needing a re-propagation to this collision
  NLoopCounters
};

/// Where the ML track selection spends its time, accumulated in seconds into its own hTiming.
enum TrackTimingStep {
  TrackTimeTotal = 0, ///< the whole per-collision loop: slicing, features, model, table filling
  TrackTimeFeatures,  ///< building the input features, re-propagation included
  TrackTimeModel,     ///< evaluating the model: input vector, ONNX call
  NTrackTimingSteps
};

inline std::chrono::steady_clock::time_point tickIf(const bool enabled)
{
  return enabled ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};
}
inline double elapsedSeconds(std::chrono::steady_clock::time_point const& start)
{
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}

/// Track quality required before a track association is scored by the track-level models.
/// Shared by the selector and the training-sample producer, so that the models are trained on
/// exactly the population they are applied to.
/// \param track is the track
/// \param ptMin is the min. track pT
/// \param etaMax is the max. track |eta|
/// \return true if the track can be scored
template <typename TTrack>
bool passesTrackMlQuality(TTrack const& track, const float ptMin, const float etaMax)
{
  return track.pt() >= ptMin && std::abs(track.eta()) <= etaMax && track.isGlobalTrackWoDCA();
}

/// Fill the container of ML input features for one (track, collision) association.
/// The DCA and its resolution are recomputed by propagating to the collision under study
/// whenever that is not the track's own collision.
/// Shared by the selector and the training-sample producer, for the same reason as above.
/// \param collision is the collision the track is associated to
/// \param track is the track
/// \param centrality is the centrality percentile of the collision
/// \param features is the container to be filled
/// \param vtx, dcaInfoCov are working variables of the re-propagation, kept by the caller
template <typename TCollision, typename TTrack>
void fillTrackMlFeatures(TCollision const& collision, TTrack const& track, float centrality, HfTrackMlFeatures& features,
                         o2::dataformats::VertexBase& vtx, o2::dataformats::DCA& dcaInfoCov)
{
  constexpr auto NoMatCorr = o2::base::Propagator::MatCorrType::USEMatCorrNONE;

  float trackPt = track.pt();
  float trackEta = track.eta();
  float dcaXY = track.dcaXY();
  float dcaZ = track.dcaZ();
  float sigmaDcaXY = std::sqrt(std::abs(track.sigmaDcaXY2()));
  float sigmaDcaZ = std::sqrt(std::abs(track.sigmaDcaZ2()));

  if (track.collisionId() != collision.globalIndex()) {
    // not the default collision of this track: re-propagate to get DCA and its covariance
    auto trackParCov = getTrackParCov(track);
    dcaInfoCov.set(999.f, 999.f, 999.f, 999.f, 999.f);
    vtx.setPos({collision.posX(), collision.posY(), collision.posZ()});
    vtx.setCov(collision.covXX(), collision.covXY(), collision.covYY(), collision.covXZ(), collision.covYZ(), collision.covZZ());
    if (o2::base::Propagator::Instance()->propagateToDCABxByBz(vtx, trackParCov, 2.f, NoMatCorr, &dcaInfoCov)) {
      trackPt = trackParCov.getPt();
      trackEta = trackParCov.getEta();
      dcaXY = dcaInfoCov.getY();
      dcaZ = dcaInfoCov.getZ();
      sigmaDcaXY = std::sqrt(std::abs(dcaInfoCov.getSigmaY2()));
      sigmaDcaZ = std::sqrt(std::abs(dcaInfoCov.getSigmaZ2()));
    }
  }

  constexpr float MinSigmaDca = 1.e-6f; // guard against a null resolution before dividing

  features.pt = trackPt;
  features.eta = trackEta;
  features.dcaXY = dcaXY;
  features.dcaZ = dcaZ;
  features.sigmaDcaXY = sigmaDcaXY;
  features.sigmaDcaZ = sigmaDcaZ;
  features.normDcaXY = dcaXY / std::max(sigmaDcaXY, MinSigmaDca);
  features.normDcaZ = dcaZ / std::max(sigmaDcaZ, MinSigmaDca);
  features.signed1Pt = track.signed1Pt();
  features.tgl = track.tgl();
  features.sign = static_cast<float>(track.sign());
  features.isPvContributor = static_cast<float>(track.isPVContributor());
  features.itsNCls = static_cast<float>(track.itsNCls());
  features.itsNClsInnerBarrel = static_cast<float>(track.itsNClsInnerBarrel());
  features.itsChi2NCl = track.itsChi2NCl();
  features.tpcNClsFound = static_cast<float>(track.tpcNClsFound());
  features.tpcNClsCrossedRows = static_cast<float>(track.tpcNClsCrossedRows());
  features.tpcCrossedRowsOverFindableCls = track.tpcCrossedRowsOverFindableCls();
  features.tpcChi2NCl = track.tpcChi2NCl();
  features.tpcFractionSharedCls = track.tpcFractionSharedCls();
  features.tpcNSigmaPi = track.tpcNSigmaPi();
  features.tpcNSigmaKa = track.tpcNSigmaKa();
  features.tpcNSigmaPr = track.tpcNSigmaPr();
  features.centrality = centrality;
}

/// Event selection
struct HfTrackSelectorTagSelCollisions {
  Produces<aod::HfSelCollision> rowSelectedCollision;

  Configurable<bool> fillHistograms{"fillHistograms", true, "fill histograms"};
  Configurable<std::string> triggerClassName{"triggerClassName", "kINT7", "Run 2 trigger class, only for Run 2 converted data"};
  HfEventSelection hfEvSel;                   // event selection and monitoring
  Service<o2::ccdb::BasicCCDBManager> ccdb{}; // needed for evSelection

  // QA histos
  HistogramRegistry registry{"registry"};
  OutputObj<ZorroSummary> zorroSummary{"zorroSummary"};

  void init(InitContext const&)
  {
    const std::array<bool, 7> doProcess = {doprocessTrigAndCentFT0ASel, doprocessTrigAndCentFT0CSel, doprocessTrigAndCentFT0MSel, doprocessTrigAndCentFV0ASel, doprocessTrigSel, doprocessNoTrigSel, doprocessUpcSel};
    if (std::count(doProcess.begin(), doProcess.end(), true) != 1) {
      LOGP(fatal, "One and only one process function for collision selection can be enabled at a time!");
    }

    // set numerical value of the Run 2 trigger class
    auto* const triggerAlias = std::find(aliasLabels.begin(), aliasLabels.end(), triggerClassName.value.data());
    if (triggerAlias != aliasLabels.end()) {
      hfEvSel.triggerClass.value = std::distance(aliasLabels.begin(), triggerAlias);
    }

    hfEvSel.init(registry, &zorroSummary); // collision monitoring
    if (fillHistograms) {
      if (doprocessTrigAndCentFT0ASel || doprocessTrigAndCentFT0CSel || doprocessTrigAndCentFT0MSel || doprocessTrigAndCentFV0ASel) {
        const AxisSpec axisCentrality{200, 0., 100., "centrality percentile"};
        registry.add("hCentralitySelected", "Centrality percentile of selected events in the centrality interval; centrality percentile;entries", {HistType::kTH1D, {axisCentrality}});
        registry.add("hCentralityRejected", "Centrality percentile of selected events outside the centrality interval; centrality percentile;entries", {HistType::kTH1D, {axisCentrality}});
      }
    }
  }

  /// Collision selection
  /// \param collision  collision table with
  template <bool ApplyTrigSel, bool ApplyUpcSel, o2::hf_centrality::CentralityEstimator CentEstimator, typename Col, typename BCsType>
  void selectCollision(const Col& collision,
                       const BCsType& bcs)
  {
    float centrality{-1.f};
    o2::hf_evsel::HfCollisionRejectionMask rejectionMask{};

    if constexpr (ApplyUpcSel) {
      rejectionMask = hfEvSel.getHfCollisionRejectionMaskWithUpc<ApplyTrigSel, CentEstimator>(
        collision, centrality, ccdb, registry, bcs);
    } else {
      rejectionMask = hfEvSel.getHfCollisionRejectionMask<ApplyTrigSel, CentEstimator, BCsType>(
        collision, centrality, ccdb, registry);
    }

    if (fillHistograms) {
      hfEvSel.fillHistograms(collision, rejectionMask, centrality);
      // additional centrality histos
      if constexpr (CentEstimator != o2::hf_centrality::None) {
        if (rejectionMask == 0) {
          registry.fill(HIST("hCentralitySelected"), centrality);
        } else if (rejectionMask == BIT(EventRejection::Centrality)) { // rejected by centrality only
          registry.fill(HIST("hCentralityRejected"), centrality);
        }
      }
    }

    // fill table row
    rowSelectedCollision(rejectionMask);
  }

  /// Event selection with trigger and FT0A centrality selection
  void processTrigAndCentFT0ASel(soa::Join<aod::Collisions,
                                           aod::EvSels, aod::PVMults, aod::CentFT0As>::iterator const& collision,
                                 aod::BcFullInfos const& bcs)
  {
    selectCollision<true, false, CentralityEstimator::FT0A>(collision, bcs);
  }
  PROCESS_SWITCH(HfTrackSelectorTagSelCollisions, processTrigAndCentFT0ASel, "Use trigger and centrality selection with FT0A", false);

  /// Event selection with trigger and FT0C centrality selection
  void processTrigAndCentFT0CSel(soa::Join<aod::Collisions,
                                           aod::EvSels, aod::PVMults, aod::CentFT0Cs>::iterator const& collision,
                                 aod::BcFullInfos const& bcs)
  {
    selectCollision<true, false, CentralityEstimator::FT0C>(collision, bcs);
  }
  PROCESS_SWITCH(HfTrackSelectorTagSelCollisions, processTrigAndCentFT0CSel, "Use trigger and centrality selection with FT0C", false);

  /// Event selection with trigger and FT0M centrality selection
  void processTrigAndCentFT0MSel(soa::Join<aod::Collisions,
                                           aod::EvSels, aod::PVMults, aod::CentFT0Ms>::iterator const& collision,
                                 aod::BcFullInfos const& bcs)
  {
    selectCollision<true, false, CentralityEstimator::FT0M>(collision, bcs);
  }
  PROCESS_SWITCH(HfTrackSelectorTagSelCollisions, processTrigAndCentFT0MSel, "Use trigger and centrality selection with FT0M", false);

  /// Event selection with trigger and FV0A centrality selection
  void processTrigAndCentFV0ASel(soa::Join<aod::Collisions,
                                           aod::EvSels, aod::PVMults, aod::CentFV0As>::iterator const& collision,
                                 aod::BcFullInfos const& bcs)
  {
    selectCollision<true, false, CentralityEstimator::FV0A>(collision, bcs);
  }
  PROCESS_SWITCH(HfTrackSelectorTagSelCollisions, processTrigAndCentFV0ASel, "Use trigger and centrality selection with FV0A", false);

  /// Event selection with trigger selection
  void processTrigSel(soa::Join<aod::Collisions,
                                aod::EvSels, aod::PVMults>::iterator const& collision,
                      aod::BcFullInfos const& bcs)
  {
    selectCollision<true, false, CentralityEstimator::None>(collision, bcs);
  }
  PROCESS_SWITCH(HfTrackSelectorTagSelCollisions, processTrigSel, "Use trigger selection", false);

  /// Event selection without trigger selection
  void processNoTrigSel(soa::Join<aod::Collisions, aod::PVMults>::iterator const& collision,
                        aod::BcFullInfos const& bcs)
  {
    selectCollision<false, false, CentralityEstimator::None>(collision, bcs);
  }
  PROCESS_SWITCH(HfTrackSelectorTagSelCollisions, processNoTrigSel, "Do not use trigger selection", true);

  /// Event selection with UPC
  void processUpcSel(soa::Join<aod::Collisions, aod::EvSels, aod::PVMults>::iterator const& collision,
                     aod::BcFullInfos const& bcs,
                     aod::FT0s const& /*ft0s*/,
                     aod::FV0As const& /*fv0as*/,
                     aod::FDDs const& /*fdds*/,
                     aod::Zdcs const& /*zdcs*/)
  {
    selectCollision<true, true, CentralityEstimator::None>(collision, bcs);
  }
  PROCESS_SWITCH(HfTrackSelectorTagSelCollisions, processUpcSel, "Use UPC event selection", false);
};

/// Track selection, ML based
struct HfTrackSelectorTagSelTracks {
  Produces<aod::HfSelTrack> rowSelectedTrack;

  struct : ConfigurableGroup {
    Configurable<bool> testAcknowledgement{"testAcknowledgement", false, "test acknowledgement"};
    Configurable<bool> fillHistograms{"fillHistograms", true, "fill histograms"};
    Configurable<float> ptMinTrack{"ptMinTrack", 0.3f, "min. track pT entering the charm combinatorics"};
    Configurable<float> etaMaxTrack{"etaMaxTrack", 0.8f, "max. track eta entering the charm combinatorics"};
    Configurable<bool> enableTiming{"enableTiming", false, "fill hTiming with the CPU of the feature building and of the model evaluation (adds two clock reads per call)"};
    // track model: one multi-class model; a track gets a role if its background score is below thresholdScoreBkgMax
    // and the sum of the scores of that role's classes is above the role threshold
    Configurable<std::string> onnxFileName{"onnxFileName", "ModelHandler_Tracks.onnx", "ONNX file name of the track model"};
    Configurable<std::vector<std::string>> inputFeatures{"inputFeatures", std::vector<std::string>{"dcaXY", "dcaZ", "sigmaDcaXY", "sigmaDcaZ", "normDcaXY", "normDcaZ", "signed1Pt", "isPvContributor", "itsChi2NCl", "tpcNClsCrossedRows", "tpcChi2NCl", "tpcFractionSharedCls", "tpcNSigmaPi", "tpcNSigmaKa", "tpcNSigmaPr"}, "input features of the model, in the order it expects"};
    Configurable<std::vector<std::string>> classNames{"classNames", std::vector<std::string>{"background", "pion_dplus_prompt", "pion_dplus_nonprompt", "kaon_dplus_prompt", "kaon_dplus_nonprompt", "pion_ds_prompt", "pion_ds_nonprompt", "kaon_ds_prompt", "kaon_ds_nonprompt", "pion_lc_prompt", "pion_lc_nonprompt", "kaon_lc_prompt", "kaon_lc_nonprompt", "proton_lc_prompt", "proton_lc_nonprompt", "pion_xic_prompt", "pion_xic_nonprompt", "kaon_xic_prompt", "kaon_xic_nonprompt", "proton_xic_prompt", "proton_xic_nonprompt"}, "output classes of the model in output order"};
    // background cut: a track with a background score at or above it gets no role
    Configurable<double> thresholdScoreBkgMax{"thresholdScoreBkgMax", 0.70, "max. background score (>= 1: no background cut)"};
    // role thresholds, applied on top of the background cut; defaults: 85% of each role's own tracks kept with
    // P(bkg) < 0.70 (study-16 NN test set, studies/18_nn_role_selector/wp_bkg_scan.py)
    Configurable<double> thresholdScorePionDplus{"thresholdScorePionDplus", 0.1995, "min. score of the pion-from-D+ role"};
    Configurable<double> thresholdScoreKaonDplus{"thresholdScoreKaonDplus", 0.1343, "min. score of the kaon-from-D+ role"};
    Configurable<double> thresholdScorePionDs{"thresholdScorePionDs", 0.0609, "min. score of the pion-from-Ds role"};
    Configurable<double> thresholdScoreKaonDs{"thresholdScoreKaonDs", 0.1121, "min. score of the kaon-from-Ds role"};
    Configurable<double> thresholdScorePionLc{"thresholdScorePionLc", 0.0207, "min. score of the pion-from-Lc role"};
    Configurable<double> thresholdScoreKaonLc{"thresholdScoreKaonLc", 0.0576, "min. score of the kaon-from-Lc role"};
    Configurable<double> thresholdScoreProtonLc{"thresholdScoreProtonLc", 0.0989, "min. score of the proton-from-Lc role"};
    Configurable<double> thresholdScorePionXic{"thresholdScorePionXic", 0.0021, "min. score of the pion-from-Xic+ role"};
    Configurable<double> thresholdScoreKaonXic{"thresholdScoreKaonXic", 0.0052, "min. score of the kaon-from-Xic+ role"};
    Configurable<double> thresholdScoreProtonXic{"thresholdScoreProtonXic", 0.0087, "min. score of the proton-from-Xic+ role"};
    // Above this track pT the role thresholds are not applied.
    Configurable<float> ptMinBkgCutOnly{"ptMinBkgCutOnly", 1.e10f, "min. track pT above which the roles need only the background cut"};
    // ONNX runtime
    Configurable<bool> loadModelsFromCcdb{"loadModelsFromCcdb", false, "load the ONNX model from CCDB instead of a local path"};
    Configurable<std::string> mlModelPathCcdb{"mlModelPathCcdb", "path/to/ml/models/Tracks", "CCDB path of the track model"};
    Configurable<int64_t> timestampCcdbForMlModels{"timestampCcdbForMlModels", -1, "timestamp of the ONNX file to be queried in CCDB"};
    Configurable<bool> enableOnnxOptimizations{"enableOnnxOptimizations", true, "enable the ONNX graph optimisations"};
    Configurable<int> onnxThreads{"onnxThreads", 1, "number of threads used by the ONNX runtime (0 = let onnxruntime decide)"};
    // CCDB
    Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "url of the ccdb repository"};
    Configurable<std::string> ccdbPathLut{"ccdbPathLut", "GLO/Param/MatLUT", "Path for LUT parametrization"};
    Configurable<std::string> ccdbPathGrp{"ccdbPathGrp", "GLO/GRP/GRP", "Path of the grp file (Run 2)"};
    Configurable<std::string> ccdbPathGrpMag{"ccdbPathGrpMag", "GLO/Config/GRPMagField", "CCDB path of the GRPMagField object (Run 3)"};
  } config;

  // ---- LEGACY, to be removed: per-species BDT models, used by processTracksBdtWithCentFT0C only ----
  // One model per channel (bkg/pi/K, plus p for the Lc).
  struct : ConfigurableGroup {
    std::string prefix = "bdt"; // JSON group name
    // D+ model
    Configurable<bool> applyMlDplus{"applyMlDplus", true, "evaluate the D+ track model"};
    Configurable<std::string> onnxFileNameDplus{"onnxFileNameDplus", "ModelHandler_DplusTracks.onnx", "ONNX file name of the D+ track model"};
    Configurable<std::vector<std::string>> inputFeaturesDplus{"inputFeaturesDplus", std::vector<std::string>{"pt", "eta", "dcaXY", "dcaZ", "sigmaDcaXY", "sigmaDcaZ", "normDcaXY", "normDcaZ", "signed1Pt", "tgl", "sign", "isPvContributor", "itsNCls", "itsNClsInnerBarrel", "itsChi2NCl", "tpcNClsFound", "tpcCrossedRowsOverFindableCls", "tpcChi2NCl", "tpcFractionSharedCls", "tpcNSigmaPi", "tpcNSigmaKa"}, "input features of the D+ model, in the order it expects"};
    Configurable<double> thresholdScorePionDplus{"thresholdScorePionDplus", 0., "min. D+ pion-class score"};
    Configurable<double> thresholdScoreKaonDplus{"thresholdScoreKaonDplus", 0., "min. D+ kaon-class score"};
    Configurable<std::string> mlModelPathCcdbDplus{"mlModelPathCcdbDplus", "path/to/ml/models/Dplus", "CCDB path of the D+ track model"};
    // Ds model
    Configurable<bool> applyMlDs{"applyMlDs", true, "evaluate the Ds track model"};
    Configurable<std::string> onnxFileNameDs{"onnxFileNameDs", "ModelHandler_DsTracks.onnx", "ONNX file name of the Ds track model"};
    Configurable<std::vector<std::string>> inputFeaturesDs{"inputFeaturesDs", std::vector<std::string>{"pt", "eta", "dcaXY", "dcaZ", "sigmaDcaXY", "sigmaDcaZ", "normDcaXY", "normDcaZ", "signed1Pt", "tgl", "sign", "isPvContributor", "itsNCls", "itsNClsInnerBarrel", "itsChi2NCl", "tpcNClsFound", "tpcCrossedRowsOverFindableCls", "tpcChi2NCl", "tpcFractionSharedCls", "tpcNSigmaPi", "tpcNSigmaKa"}, "input features of the Ds model, in the order it expects"};
    Configurable<double> thresholdScorePionDs{"thresholdScorePionDs", 0., "min. Ds pion-class score"};
    Configurable<double> thresholdScoreKaonDs{"thresholdScoreKaonDs", 0., "min. Ds kaon-class score"};
    Configurable<std::string> mlModelPathCcdbDs{"mlModelPathCcdbDs", "path/to/ml/models/Ds", "CCDB path of the Ds track model"};
    // Lc model: 4 classes (bkg, pion, kaon, proton)
    Configurable<bool> applyMlLc{"applyMlLc", false, "evaluate the Lc track model"};
    Configurable<std::string> onnxFileNameLc{"onnxFileNameLc", "ModelHandler_LcTracks.onnx", "ONNX file name of the Lc track model (4 classes: bkg, pion, kaon, proton)"};
    Configurable<std::vector<std::string>> inputFeaturesLc{"inputFeaturesLc", std::vector<std::string>{"pt", "eta", "dcaXY", "dcaZ", "sigmaDcaXY", "sigmaDcaZ", "normDcaXY", "normDcaZ", "signed1Pt", "tgl", "sign", "isPvContributor", "itsNCls", "itsNClsInnerBarrel", "itsChi2NCl", "tpcNClsFound", "tpcCrossedRowsOverFindableCls", "tpcChi2NCl", "tpcFractionSharedCls", "tpcNSigmaPi", "tpcNSigmaKa", "tpcNSigmaPr"}, "input features of the Lc model, in the order it expects"};
    Configurable<double> thresholdScorePionLc{"thresholdScorePionLc", 0., "min. Lc pion-class score"};
    Configurable<double> thresholdScoreKaonLc{"thresholdScoreKaonLc", 0., "min. Lc kaon-class score"};
    Configurable<double> thresholdScoreProtonLc{"thresholdScoreProtonLc", 0., "min. Lc proton-class score"};
    Configurable<std::string> mlModelPathCcdbLc{"mlModelPathCcdbLc", "path/to/ml/models/Lc", "CCDB path of the Lc track model"};
  } configBdt;

  /// Output classes of the BDT of each channel: bkg/pi/K, plus the proton for the Lc (no Xic+ BDT, never enabled).
  static constexpr std::array<std::size_t, NChannels3Prong> NClassesOfChannelBdt{
    static_cast<std::size_t>(HfTrackMlClass::NClasses),
    static_cast<std::size_t>(HfTrackMlClass::NClasses),
    static_cast<std::size_t>(HfTrackMlClass::NClasses) + 1,
    static_cast<std::size_t>(HfTrackMlClass::NClasses) + 1};
  /// Position of the score of each species in the BDT output; the proton exists in 4-class models only.
  static constexpr std::array<std::size_t, NProngSpecies> ScoreIndexOfSpeciesBdt{
    static_cast<std::size_t>(HfTrackMlClass::Pion),
    static_cast<std::size_t>(HfTrackMlClass::Kaon),
    static_cast<std::size_t>(HfTrackMlClass::NClasses)};

  /// One BDT: the response, its score threshold per species and whether it runs.
  struct HfTrackModelBdt {
    HfMlResponseHfTracks<float> response;
    std::array<double, NProngSpecies> thresholds{}; ///< min. score per ProngSpecies, used only for the species of the channel
    std::size_t nClasses{0};                        ///< number of model outputs
    bool enabled{false};
  };
  std::array<HfTrackModelBdt, NChannels3Prong> modelsBdt;
  std::array<std::vector<float>, NChannels3Prong> inputsBatchBdt;
  std::array<std::vector<float>, NChannels3Prong> scoresBatchBdt;
  // ---- end of LEGACY members ----

  HfMlResponseHfTracks<float> mlResponse;                            ///< the track model
  std::size_t nClassesModel{0};                                      ///< number of model outputs per track, from config.classNames
  std::size_t classBkg{0};                                           ///< output column of the background
  std::array<std::vector<std::size_t>, NTrackMlRoles> classesOfRole; ///< output columns summed into each role score
  std::array<double, NTrackMlRoles> thresholdOfRole{};               ///< min. role score, per TrackMlRole

  Service<o2::ccdb::BasicCCDBManager> ccdb{};
  o2::ccdb::CcdbApi ccdbApi;
  o2::base::MatLayerCylSet* lut{};
  int runNumber{};

  // running variables for the re-propagation of tracks to a non-default collision
  o2::dataformats::DCA dcaInfoCov;
  o2::dataformats::VertexBase vtx;

  using TracksWithSelAndPid = soa::Join<aod::TracksWCovDcaExtra, aod::TracksDCACov, aod::TrackSelection, aod::pidTPCFullPi, aod::pidTPCFullKa, aod::pidTPCFullPr>;
  using CollisionsWithSel = soa::Join<aod::Collisions, aod::HfSelCollision>;
  using CollisionsWithCentFT0CAndSel = soa::Join<aod::Collisions, aod::CentFT0Cs, aod::HfSelCollision>;

  Preslice<aod::TrackAssoc> trackIndicesPerCollision = aod::track_association::collisionId;

  // per-data-frame accumulators for hTiming, filled into it at the end of each process call
  std::array<double, NTrackTimingSteps> timing{};
  bool doTiming{false}; ///< cached config.enableTiming: read once, used on the hot path

  struct HfTrackRow {
    float pt{};
    float eta{};
    bool isScored{false};
    bool isPositive{false};
  };

  // One HfTrackRow per track association, aod::HfSelTrack has to be joinable with aod::TrackAssoc
  std::vector<HfTrackRow> trackRows;
  std::vector<float> inputsBatch;
  std::vector<float> scoresBatch;

  HistogramRegistry registry{"registry"};

  /// Add this data frame's accumulated seconds to hTiming and reset the accumulators.
  void flushTiming()
  {
    if (doTiming) {
      // Fill(bin, weight) so the bins accumulate seconds over the whole run
      for (int iStep = 0; iStep < NTrackTimingSteps; iStep++) {
        registry.fill(HIST("hTiming"), iStep, timing[iStep]);
      }
    }
    timing.fill(0.);
  }

  /// \return the role a model class belongs to, from its name: <role>, <role>_prompt or <role>_nonprompt; NoRole if none
  static int roleOfClassName(std::string_view name)
  {
    for (const auto suffix : ClassOriginSuffixes) {
      if (name.size() > suffix.size() && name.substr(name.size() - suffix.size()) == suffix) {
        name.remove_suffix(suffix.size());
        break;
      }
    }
    for (int iRole = 0; iRole < NTrackMlRoles; iRole++) {
      if (name == RoleNames[iRole]) {
        return iRole;
      }
    }
    return NoRole;
  }

  /// Map every output column of the model to the background or to a role, from config.classNames.
  void mapClassesToRoles()
  {
    const auto& names = config.classNames.value;
    nClassesModel = names.size();
    for (auto& classes : classesOfRole) {
      classes.clear();
    }
    for (std::size_t iClass = 0; iClass < nClassesModel; iClass++) {
      if (names[iClass] == ClassNameBkg) {
        classBkg = iClass;
        LOGP(info, "track model: output {} = {} -> background", iClass, names[iClass]);
        continue;
      }
      const int role = roleOfClassName(names[iClass]);
      if (role == NoRole) {
        LOGP(fatal, "classNames[{}] = \"{}\" is neither \"{}\" nor <role>[_prompt|_nonprompt] with a known role (pion_dplus, kaon_dplus, pion_ds, kaon_ds, pion_lc, kaon_lc, proton_lc, pion_xic, kaon_xic, proton_xic)",
             iClass, names[iClass], ClassNameBkg);
      }
      classesOfRole[role].push_back(iClass);
      LOGP(info, "track model: output {} = {} -> role {}", iClass, names[iClass], RoleNames[role]);
    }
    for (int iRole = 0; iRole < NTrackMlRoles; iRole++) {
      if (classesOfRole[iRole].empty()) {
        LOGP(warning, "track model: no output class for role {}, the role is never set", RoleNames[iRole]);
      } else {
        LOGP(info, "track model: role {} = sum of {} output(s), score > {}", RoleNames[iRole], classesOfRole[iRole].size(), thresholdOfRole[iRole]);
      }
    }
    LOGP(info, "track model: background score < {} required for every role", config.thresholdScoreBkgMax.value);
  }

  /// Configure the track model from its configurables.
  void configureModel()
  {
    thresholdOfRole = {config.thresholdScorePionDplus, config.thresholdScoreKaonDplus,
                       config.thresholdScorePionDs, config.thresholdScoreKaonDs,
                       config.thresholdScorePionLc, config.thresholdScoreKaonLc, config.thresholdScoreProtonLc,
                       config.thresholdScorePionXic, config.thresholdScoreKaonXic, config.thresholdScoreProtonXic};
    mapClassesToRoles();

    const std::vector<double> binsPtSingle{0., PtMaxModel};
    const std::vector<std::string> onnxFiles{config.onnxFileName};
    const std::vector<int> cutDir(nClassesModel, o2::cuts_ml::CutDirection::CutNot);
    const std::vector<double> dummyCutValues(nClassesModel, 0.);
    const o2::framework::LabeledArray<double> dummyCuts{dummyCutValues.data(), 1u, static_cast<uint32_t>(nClassesModel), {}, {}};

    mlResponse.configure(binsPtSingle, dummyCuts, cutDir, static_cast<uint8_t>(nClassesModel));
    if (config.loadModelsFromCcdb) {
      ccdbApi.init(config.ccdbUrl);
      mlResponse.setModelPathsCCDB(onnxFiles, ccdbApi, std::vector<std::string>{config.mlModelPathCcdb}, config.timestampCcdbForMlModels);
    } else {
      mlResponse.setModelPathsLocal(onnxFiles);
    }
    mlResponse.cacheInputFeaturesIndices(config.inputFeatures);
    mlResponse.init(config.enableOnnxOptimizations, config.onnxThreads);
    LOGP(info, "track model: configured from {} with {} input features and {} output classes",
         config.loadModelsFromCcdb ? "CCDB " + config.mlModelPathCcdb.value : config.onnxFileName.value, config.inputFeatures.value.size(), nClassesModel);
  }

  // ---- LEGACY, to be removed: functions of the per-species BDTs (processTracksBdtWithCentFT0C) ----

  /// Configure the BDT of one channel.
  /// \param iChannel is the channel of the model, which fixes its number of output classes
  /// \param onnxFile is the ONNX file name
  /// \param ccdbPath is the CCDB path of the model, used if the models are loaded from CCDB
  /// \param features are the input feature names, in the order the model expects
  /// \param thresholds are the score thresholds per ProngSpecies (ignored for the species the channel does not have)
  /// \param name is used in the log message
  void configureModelBdt(const int iChannel,
                         std::string const& onnxFile,
                         std::string const& ccdbPath,
                         std::vector<std::string> const& features,
                         std::array<double, NProngSpecies> const& thresholds,
                         const char* name)
  {
    auto& model = modelsBdt[iChannel];
    model.thresholds = thresholds;
    model.nClasses = NClassesOfChannelBdt[iChannel];

    const std::vector<double> binsPtSingle{0., PtMaxModel};
    const std::vector<std::string> onnxFiles{onnxFile};
    const auto nOut = model.nClasses;
    const std::vector<int> cutDir(nOut, o2::cuts_ml::CutDirection::CutNot);
    const std::vector<double> dummyCutValues(nOut, 0.);
    const o2::framework::LabeledArray<double> dummyCuts{dummyCutValues.data(), 1u, static_cast<uint32_t>(nOut), {}, {}};

    model.response.configure(binsPtSingle, dummyCuts, cutDir, static_cast<uint8_t>(nOut));
    if (config.loadModelsFromCcdb) {
      ccdbApi.init(config.ccdbUrl);
      model.response.setModelPathsCCDB(onnxFiles, ccdbApi, std::vector<std::string>{ccdbPath}, config.timestampCcdbForMlModels);
    } else {
      model.response.setModelPathsLocal(onnxFiles);
    }
    model.response.cacheInputFeaturesIndices(features);
    model.response.init(config.enableOnnxOptimizations, config.onnxThreads);
    model.enabled = true;
    LOGP(info, "{}: configured from {} with {} input features and {} output classes (pion score > {}, kaon score > {})",
         name, config.loadModelsFromCcdb ? "CCDB " + ccdbPath : onnxFile, features.size(), nOut, thresholds[SpeciesPion], thresholds[SpeciesKaon]);
    if (RoleOfChannel[iChannel][SpeciesProton] != NoRole) {
      LOGP(info, "{}: proton score > {}", name, thresholds[SpeciesProton]);
    }
  }

  /// Configure the enabled BDTs from configBdt.
  void configureModelsBdt()
  {
    if (configBdt.applyMlDplus) {
      configureModelBdt(ChannelDplusToPiKPi, configBdt.onnxFileNameDplus, configBdt.mlModelPathCcdbDplus, configBdt.inputFeaturesDplus,
                        {configBdt.thresholdScorePionDplus, configBdt.thresholdScoreKaonDplus, 0.}, "D+ track BDT");
    }
    if (configBdt.applyMlDs) {
      configureModelBdt(ChannelDsToKKPi, configBdt.onnxFileNameDs, configBdt.mlModelPathCcdbDs, configBdt.inputFeaturesDs,
                        {configBdt.thresholdScorePionDs, configBdt.thresholdScoreKaonDs, 0.}, "Ds track BDT");
    }
    if (configBdt.applyMlLc) {
      configureModelBdt(ChannelLcToPKPi, configBdt.onnxFileNameLc, configBdt.mlModelPathCcdbLc, configBdt.inputFeaturesLc,
                        {configBdt.thresholdScorePionLc, configBdt.thresholdScoreKaonLc, configBdt.thresholdScoreProtonLc}, "Lc track BDT");
    }
    if (std::none_of(modelsBdt.begin(), modelsBdt.end(), [](HfTrackModelBdt const& model) { return model.enabled; })) {
      LOGP(fatal, "processTracksBdtWithCentFT0C: at least one of bdt.applyMlDplus, bdt.applyMlDs and bdt.applyMlLc must be true!");
    }
  }

  /// Add the score histograms of the BDTs.
  void addHistogramsBdt(AxisSpec const& axisPtProng, AxisSpec const& axisScore)
  {
    registry.add("hScorePionDplus", "D^{#plus} pion-class score;#it{p}_{T}^{track} (GeV/#it{c});score;entries", {HistType::kTH2D, {axisPtProng, axisScore}});
    registry.add("hScoreKaonDplus", "D^{#plus} kaon-class score;#it{p}_{T}^{track} (GeV/#it{c});score;entries", {HistType::kTH2D, {axisPtProng, axisScore}});
    registry.add("hScorePionDs", "D_{s}^{#plus} pion-class score;#it{p}_{T}^{track} (GeV/#it{c});score;entries", {HistType::kTH2D, {axisPtProng, axisScore}});
    registry.add("hScoreKaonDs", "D_{s}^{#plus} kaon-class score;#it{p}_{T}^{track} (GeV/#it{c});score;entries", {HistType::kTH2D, {axisPtProng, axisScore}});
    registry.add("hScorePionLc", "#Lambda_{c}^{#plus} pion-class score;#it{p}_{T}^{track} (GeV/#it{c});score;entries", {HistType::kTH2D, {axisPtProng, axisScore}});
    registry.add("hScoreKaonLc", "#Lambda_{c}^{#plus} kaon-class score;#it{p}_{T}^{track} (GeV/#it{c});score;entries", {HistType::kTH2D, {axisPtProng, axisScore}});
    registry.add("hScoreProtonLc", "#Lambda_{c}^{#plus} proton-class score;#it{p}_{T}^{track} (GeV/#it{c});score;entries", {HistType::kTH2D, {axisPtProng, axisScore}});
  }

  /// Append the inputs of every enabled BDT for one track association.
  void appendInputsBdt(HfTrackMlFeatures const& features)
  {
    for (int iChannel = 0; iChannel < NChannels3Prong; iChannel++) {
      if (!modelsBdt[iChannel].enabled) {
        continue;
      }
      const auto inputFeatures = modelsBdt[iChannel].response.getInputFeatures(features);
      inputsBatchBdt[iChannel].insert(inputsBatchBdt[iChannel].end(), inputFeatures.begin(), inputFeatures.end());
    }
  }

  /// Evaluate every enabled BDT on all the scored track associations of the data frame.
  /// \param nTracks is the number of input tracks
  void evaluateModelsBdt(const std::size_t nTracks)
  {
    for (int iChannel = 0; iChannel < NChannels3Prong; iChannel++) {
      scoresBatchBdt[iChannel].clear();
      if (!modelsBdt[iChannel].enabled || nTracks == 0) {
        continue;
      }
      const auto tStart = tickIf(doTiming);
      // one model for the whole pT range, so the bin index is always 0
      scoresBatchBdt[iChannel] = modelsBdt[iChannel].response.getModelOutputBatched(inputsBatchBdt[iChannel], 0, nTracks);
      if (doTiming) {
        timing[TrackTimeModel] += elapsedSeconds(tStart);
      }
      const auto nClasses = modelsBdt[iChannel].nClasses;
      if (scoresBatchBdt[iChannel].size() != nTracks * nClasses) {
        LOGP(fatal, "the batched BDT of channel {} emitted {} scores for {} rows, expected {} per row ({})",
             iChannel, scoresBatchBdt[iChannel].size(), nTracks, nClasses, nClasses > static_cast<std::size_t>(HfTrackMlClass::NClasses) ? "bkg/pi/K/p" : "bkg/pi/K");
      }
    }
  }

  /// Fill the BDT score histogram of one (channel, species).
  void fillScoreHistogramBdt(const int iChannel, const int iSpecies, const float pt, const float score)
  {
    if (iChannel == ChannelDplusToPiKPi) {
      if (iSpecies == SpeciesPion) {
        registry.fill(HIST("hScorePionDplus"), pt, score);
      } else {
        registry.fill(HIST("hScoreKaonDplus"), pt, score);
      }
    } else if (iChannel == ChannelDsToKKPi) {
      if (iSpecies == SpeciesPion) {
        registry.fill(HIST("hScorePionDs"), pt, score);
      } else {
        registry.fill(HIST("hScoreKaonDs"), pt, score);
      }
    } else {
      if (iSpecies == SpeciesPion) {
        registry.fill(HIST("hScorePionLc"), pt, score);
      } else if (iSpecies == SpeciesKaon) {
        registry.fill(HIST("hScoreKaonLc"), pt, score);
      } else {
        registry.fill(HIST("hScoreProtonLc"), pt, score);
      }
    }
  }

  /// Apply the BDT score thresholds of one channel to one track association and update the role bitmap.
  /// \param iChannel is the channel of the model
  /// \param iScored is the position of the track association among the scored ones
  /// \param pt is the track's pT
  /// \param isIdentifiedPid is the role bitmap to be updated
  void applyMlSelectionsBdt(const int iChannel, const std::size_t iScored, const float pt, uint32_t& isIdentifiedPid)
  {
    const auto& model = modelsBdt[iChannel];
    // the models of different channels can have a different number of outputs
    const std::size_t offset = iScored * model.nClasses;
    for (int iSpecies = 0; iSpecies < NProngSpecies; iSpecies++) {
      const int role = RoleOfChannel[iChannel][iSpecies];
      if (role == NoRole) {
        continue;
      }
      const float score = scoresBatchBdt[iChannel][offset + ScoreIndexOfSpeciesBdt[iSpecies]];
      if (score > model.thresholds[iSpecies]) {
        SETBIT(isIdentifiedPid, role);
      }
      if (config.fillHistograms) {
        fillScoreHistogramBdt(iChannel, iSpecies, pt, score);
      }
    }
  }

  /// Turn the batched BDT scores into the role bits and write one row per association,
  /// in the order the associations were collected.
  void writeTagSelTracksBdt()
  {
    std::size_t iScored{0};
    for (const auto& row : trackRows) {
      uint32_t statusProng{0};
      uint32_t isIdentifiedPid{0};

      if (row.isScored) {
        for (int iChannel = 0; iChannel < NChannels3Prong; iChannel++) {
          if (modelsBdt[iChannel].enabled) {
            applyMlSelectionsBdt(iChannel, iScored, row.pt, isIdentifiedPid);
          }
        }
        ++iScored;

        // the track enters the combinatorics if it can play any role in any of the channels
        if (isIdentifiedPid != 0u) {
          SETBIT(statusProng, CandidateType::Cand3Prong);
          if (config.fillHistograms) {
            registry.fill(HIST("hPtSelected"), row.pt);
            registry.fill(HIST("hEtaSelected"), row.eta);
          }
        }
      }

      rowSelectedTrack(statusProng, isIdentifiedPid, row.isPositive);
    }
  }
  // ---- end of LEGACY functions ----

  void init(InitContext const&)
  {
    if (!config.testAcknowledgement) {
      LOGF(fatal, "ml-based-track-selector is for test only, please do not use for analysis. If you are aware of what you are doing, set testAcknowledgement to true in the configuration.");
    }

    const std::array<bool, 4> doProcess = {doprocessTracks, doprocessTracksWithCentFT0C, doprocessTracksBdtWithCentFT0C, doprocessNoTracks};
    if (std::count(doProcess.begin(), doProcess.end(), true) != 1) {
      LOGP(fatal, "One and only one process function of HfTrackSelectorTagSelTracks can be enabled at a time!");
    }
    if (doprocessNoTracks) {
      LOGP(info, "processNoTracks enabled: the track models are not applied, enable processNo3Prongs in hf-ml-based-track-selector too");
      return;
    }

    if (doprocessTracksBdtWithCentFT0C) {
      configureModelsBdt(); // LEGACY
    } else {
      configureModel();
    }

    ccdb->setURL(config.ccdbUrl);
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    lut = o2::base::MatLayerCylSet::rectifyPtrFromFile(ccdb->get<o2::base::MatLayerCylSet>(config.ccdbPathLut));
    runNumber = 0;

    if (config.fillHistograms) {
      const AxisSpec axisPtProng{360, 0., 36., "#it{p}_{T}^{track} (GeV/#it{c})"};
      const AxisSpec axisScore{100, 0., 1., "ML score"};
      const AxisSpec axisEta{100, -1., 1., "#it{#eta}"};

      registry.add("hPtNoCuts", "all track associations;#it{p}_{T}^{track} (GeV/#it{c});entries", {HistType::kTH1D, {axisPtProng}});
      registry.add("hPtQuality", "track associations passing the pT floor and the quality cut, scored;#it{p}_{T}^{track} (GeV/#it{c});entries", {HistType::kTH1D, {axisPtProng}});
      registry.add("hPtQualityRejColl", "track associations passing the pT floor and the quality cut, not scored: collision fails the HF event selection;#it{p}_{T}^{track} (GeV/#it{c});entries", {HistType::kTH1D, {axisPtProng}});
      registry.add("hPtSelected", "track associations selected for at least one role;#it{p}_{T}^{track} (GeV/#it{c});entries", {HistType::kTH1D, {axisPtProng}});
      registry.add("hEtaSelected", "track associations selected for at least one role;#it{#eta};entries", {HistType::kTH1D, {axisEta}});
      registry.add("hScoreBkg", "background score of the scored track associations;#it{p}_{T}^{track} (GeV/#it{c});background score;entries", {HistType::kTH2D, {axisPtProng, axisScore}});
      if (doprocessTracksBdtWithCentFT0C) {
        addHistogramsBdt(axisPtProng, axisScore); // LEGACY
      }

      // seconds, accumulated over the run via Fill(bin, weight); per-call cost = bin / hPtQuality entries
      auto hTiming = registry.add<TH1>("hTiming", "CPU of the ML track selection;;seconds", {HistType::kTH1D, {{NTrackTimingSteps, -0.5f, static_cast<float>(NTrackTimingSteps) - 0.5f}}});
      hTiming->GetXaxis()->SetBinLabel(TrackTimeTotal + 1, "track loop total");
      hTiming->GetXaxis()->SetBinLabel(TrackTimeFeatures + 1, "features");
      hTiming->GetXaxis()->SetBinLabel(TrackTimeModel + 1, "model");
    }
    doTiming = config.enableTiming && config.fillHistograms;
  }

  /// Evaluate the model on all the scored track associations of the data frame.
  /// \param nTracks is the number of input tracks
  void evaluateModel(const std::size_t nTracks)
  {
    scoresBatch.clear();
    if (nTracks == 0) {
      return;
    }
    const auto tStart = tickIf(doTiming);
    // one model for the whole pT range, so the bin index is always 0; MlResponse checks that the
    // output holds nTracks x (size of classNames) scores and is fatal otherwise
    scoresBatch = mlResponse.getModelOutputBatched(inputsBatch, 0, nTracks);
    if (doTiming) {
      timing[TrackTimeModel] += elapsedSeconds(tStart);
    }
  }

  void writeTagSelTracks()
  {
    std::size_t iScored{0};
    for (const auto& row : trackRows) {
      uint32_t statusProng{0};
      uint32_t isIdentifiedPid{0};

      if (row.isScored) {
        const std::size_t offset = iScored * nClassesModel;
        ++iScored;
        const float scoreBkg = scoresBatch[offset + classBkg];
        if (config.fillHistograms) {
          registry.fill(HIST("hScoreBkg"), row.pt, scoreBkg);
        }
        const bool bkgCutOnly = row.pt > config.ptMinBkgCutOnly;
        for (int iRole = 0; iRole < NTrackMlRoles && scoreBkg < config.thresholdScoreBkgMax; iRole++) {
          if (classesOfRole[iRole].empty()) {
            continue;
          }
          if (bkgCutOnly) { // background cut only, passed already
            SETBIT(isIdentifiedPid, iRole);
            continue;
          }
          float scoreRole{0.f};
          for (const auto iClass : classesOfRole[iRole]) {
            scoreRole += scoresBatch[offset + iClass];
          }
          if (scoreRole > thresholdOfRole[iRole]) {
            SETBIT(isIdentifiedPid, iRole);
          }
        }

        // the track enters the combinatorics if it can play any role in any of the channels
        if (isIdentifiedPid != 0u) {
          SETBIT(statusProng, CandidateType::Cand3Prong);
          if (config.fillHistograms) {
            registry.fill(HIST("hPtSelected"), row.pt);
            registry.fill(HIST("hEtaSelected"), row.eta);
          }
        }
      }

      rowSelectedTrack(statusProng, isIdentifiedPid, row.isPositive);
    }
  }

  /// Reset the per-data-frame buffers, keeping their capacity.
  void clearBatches(const std::size_t nAssociations)
  {
    trackRows.clear();
    trackRows.reserve(nAssociations);
    inputsBatch.clear();
    for (auto& input : inputsBatchBdt) { // LEGACY
      input.clear();
    }
  }

  /// First pass over the track associations of one collision: collect every track
  /// association in table order and append the model features to the batches.
  /// \param collision is the collision iterator
  /// \param trackIndicesCollision are the track indices associated to this collision
  /// \param centrality is the centrality percentile of the collision
  /// \param isCollisionSelected is whether the collision passes the HF event selection
  /// \tparam UseBdt fills the inputs of the legacy per-species BDTs instead of those of the multi-class model
  template <typename TTracks, bool UseBdt = false, typename TCollision, typename GroupedTrackIndices>
  void collectTagSelTracks(TCollision const& collision,
                           TTracks const& /*tracks*/,
                           GroupedTrackIndices const& trackIndicesCollision,
                           float centrality,
                           const bool isCollisionSelected)
  {
    const bool scoreCollision = isCollisionSelected;

    for (const auto& trackId : trackIndicesCollision) {
      const auto track = trackId.template track_as<TTracks>();

      HfTrackRow row{};
      row.isPositive = track.sign() > 0;

      if (config.fillHistograms) {
        registry.fill(HIST("hPtNoCuts"), track.pt());
      }

      const bool passesQuality = passesTrackMlQuality(track, config.ptMinTrack, config.etaMaxTrack);
      if (passesQuality && !scoreCollision && config.fillHistograms) {
        registry.fill(HIST("hPtQualityRejColl"), track.pt());
      }

      if (passesQuality && scoreCollision) {
        if (config.fillHistograms) {
          registry.fill(HIST("hPtQuality"), track.pt());
        }

        HfTrackMlFeatures features{};
        auto tStart = tickIf(doTiming);
        fillTrackMlFeatures(collision, track, centrality, features, vtx, dcaInfoCov);
        if (doTiming) {
          timing[TrackTimeFeatures] += elapsedSeconds(tStart);
        }

        tStart = tickIf(doTiming);
        if constexpr (UseBdt) {
          appendInputsBdt(features); // LEGACY
        } else {
          const auto inputFeatures = mlResponse.getInputFeatures(features);
          inputsBatch.insert(inputsBatch.end(), inputFeatures.begin(), inputFeatures.end());
        }
        if (doTiming) {
          timing[TrackTimeModel] += elapsedSeconds(tStart);
        }
        row.pt = features.pt;
        row.eta = features.eta;
        row.isScored = true;
      }
      trackRows.push_back(row);
    }
  }

  /// Set the magnetic field and the material LUT for the current collision, needed by the
  /// re-propagation of tracks associated to a collision that is not their own.
  template <typename TCollision>
  void initMagneticField(TCollision const& collision)
  {
    const auto bc = collision.template bc_as<o2::aod::BCsWithTimestamps>();
    initCCDB(bc, runNumber, ccdb, config.ccdbPathGrpMag, lut, false);
  }

  void processTracks(CollisionsWithSel const& collisions,
                     aod::TrackAssoc const& trackIndices,
                     TracksWithSelAndPid const& tracks,
                     aod::BCsWithTimestamps const&)
  {
    rowSelectedTrack.reserve(trackIndices.size());
    clearBatches(trackIndices.size());
    const auto tStart = tickIf(doTiming);
    for (const auto& collision : collisions) {
      initMagneticField(collision);
      const auto groupedTrackIndices = trackIndices.sliceBy(trackIndicesPerCollision, collision.globalIndex());
      collectTagSelTracks<TracksWithSelAndPid>(collision, tracks, groupedTrackIndices, -1.f, collision.whyRejectColl() == 0);
    }
    const auto nScored = static_cast<std::size_t>(std::count_if(trackRows.begin(), trackRows.end(), [](HfTrackRow const& row) { return row.isScored; }));
    evaluateModel(nScored);
    writeTagSelTracks();
    if (doTiming) {
      timing[TrackTimeTotal] += elapsedSeconds(tStart);
    }
    flushTiming();
  }
  PROCESS_SWITCH(HfTrackSelectorTagSelTracks, processTracks, "Process tracks without centrality", true);

  void processTracksWithCentFT0C(CollisionsWithCentFT0CAndSel const& collisions,
                                 aod::TrackAssoc const& trackIndices,
                                 TracksWithSelAndPid const& tracks,
                                 aod::BCsWithTimestamps const&)
  {
    rowSelectedTrack.reserve(trackIndices.size());
    clearBatches(trackIndices.size());
    const auto tStart = tickIf(doTiming);
    for (const auto& collision : collisions) {
      initMagneticField(collision);
      const auto groupedTrackIndices = trackIndices.sliceBy(trackIndicesPerCollision, collision.globalIndex());
      collectTagSelTracks<TracksWithSelAndPid>(collision, tracks, groupedTrackIndices, collision.centFT0C(), collision.whyRejectColl() == 0);
    }
    const auto nScored = static_cast<std::size_t>(std::count_if(trackRows.begin(), trackRows.end(), [](HfTrackRow const& row) { return row.isScored; }));
    evaluateModel(nScored);
    writeTagSelTracks();
    if (doTiming) {
      timing[TrackTimeTotal] += elapsedSeconds(tStart);
    }
    flushTiming();
  }
  PROCESS_SWITCH(HfTrackSelectorTagSelTracks, processTracksWithCentFT0C, "Process tracks with FT0C centrality as ML input feature", false);

  /// LEGACY, to be removed: as processTracksWithCentFT0C, with the per-species BDTs (bdt.* configurables)
  /// instead of the multi-class model. Only the D+, Ds and Lc roles are set, so no Xic+ candidate is built.
  void processTracksBdtWithCentFT0C(CollisionsWithCentFT0CAndSel const& collisions,
                                    aod::TrackAssoc const& trackIndices,
                                    TracksWithSelAndPid const& tracks,
                                    aod::BCsWithTimestamps const&)
  {
    rowSelectedTrack.reserve(trackIndices.size());
    clearBatches(trackIndices.size());
    const auto tStart = tickIf(doTiming);
    for (const auto& collision : collisions) {
      initMagneticField(collision);
      const auto groupedTrackIndices = trackIndices.sliceBy(trackIndicesPerCollision, collision.globalIndex());
      collectTagSelTracks<TracksWithSelAndPid, true>(collision, tracks, groupedTrackIndices, collision.centFT0C(), collision.whyRejectColl() == 0);
    }
    const auto nScored = static_cast<std::size_t>(std::count_if(trackRows.begin(), trackRows.end(), [](HfTrackRow const& row) { return row.isScored; }));
    evaluateModelsBdt(nScored);
    writeTagSelTracksBdt();
    if (doTiming) {
      timing[TrackTimeTotal] += elapsedSeconds(tStart);
    }
    flushTiming();
  }
  PROCESS_SWITCH(HfTrackSelectorTagSelTracks, processTracksBdtWithCentFT0C, "LEGACY: process tracks with FT0C centrality as ML input feature, with the per-species BDTs (bdt.* configurables)", false);

  void processNoTracks(CollisionsWithSel const&)
  {
    // dummy: the track models are not applied, e.g. to only produce the training sample
  }
  PROCESS_SWITCH(HfTrackSelectorTagSelTracks, processNoTracks, "Do not apply the track models (training sample only, needs processNo3Prongs in hf-ml-based-track-selector)", false);
};

/// Default preselection of the Lc, in the hf_cuts_presel_3prong layout (massMin, massMax, cosp, decL,
/// ptProngMin). The mass window is the Lc one: the track-index skim creator defaults the Lc to the D+
/// window, which would silently reject every Lc candidate.
constexpr double CutsPreselLcToPKPi[hf_cuts_presel_3prong::NBinsPt][hf_cuts_presel_3prong::NCutVars] = {{2.10, 2.50, 0.96, 0.01, 0.3},  /* 1 < pt < 5 */
                                                                                                        {2.00, 2.60, 0.94, 0.02, 0.3}}; /* 5 < pt < 1000 */

/// Default preselection of the Xic+, as for the Lc with the mass window of the Xic+ (the track-index
/// skim creator defaults it to the D+ window too).
constexpr double CutsPreselXicToPKPi[hf_cuts_presel_3prong::NBinsPt][hf_cuts_presel_3prong::NCutVars] = {{2.10, 2.65, 0.96, 0.02, 0.3},  /* 1 < pt < 5 */
                                                                                                         {2.00, 2.70, 0.94, 0.02, 0.3}}; /* 5 < pt < 1000 */

/// Pre-selection of 3-prong secondary vertices
struct HfMlBasedTrackSelector {
  Produces<aod::Hf3Prongs> rowTrackIndexProng3;

  struct : ConfigurableGroup {
    Configurable<bool> fillHistograms{"fillHistograms", true, "fill histograms"};
    // channels built from the tracks whose ML roles match them
    Configurable<bool> doDplusToPiKPi{"doDplusToPiKPi", true, "build D+ -> pi K pi candidates"};
    Configurable<bool> doDsToKKPi{"doDsToKKPi", true, "build Ds+ -> K K pi candidates"};
    Configurable<bool> doLcToPKPi{"doLcToPKPi", true, "build Lc+ -> p K pi candidates"};
    Configurable<bool> doXicToPKPi{"doXicToPKPi", true, "build Xic+ -> p K pi candidates"};
    // preselection
    Configurable<float> ptMinPionLc{"ptMinPionLc", 0.f, "min. pT of the pion from Lc+ -> p K pi"};
    Configurable<float> ptMinPionXic{"ptMinPionXic", 0.f, "min. pT of the pion from Xic+ -> p K pi"};
    Configurable<double> ptTolerance{"ptTolerance", 0.1, "pT tolerance in GeV/c for applying preselections before vertex reconstruction"};
    // preselection of 3-prongs using the decay length computed only with the first two tracks
    Configurable<double> minTwoTrackDecayLengthFor3Prongs{"minTwoTrackDecayLengthFor3Prongs", 0., "Minimum decay length computed with 2 tracks for 3-prongs to speedup combinatorial"};
    Configurable<double> maxTwoTrackChi2PcaFor3Prongs{"maxTwoTrackChi2PcaFor3Prongs", 1.e10, "Maximum chi2 pca computed with 2 tracks for 3-prongs to speedup combinatorial"};
    Configurable<bool> enableTiming{"enableTiming", false, "fill hTiming/hLoopCounters with the CPU and rates of the triple loop (adds two clock reads per fit)"};
    // vertexing
    Configurable<bool> propagateToPCA{"propagateToPCA", true, "create tracks version propagated to PCA"};
    Configurable<bool> useAbsDCA{"useAbsDCA", false, "Minimise abs. distance rather than chi2"};
    Configurable<bool> useWeightedFinalPCA{"useWeightedFinalPCA", false, "Recalculate vertex position using track covariances, effective only if useAbsDCA is true"};
    Configurable<double> maxR{"maxR", 200., "reject PCA's above this radius"};
    Configurable<double> maxDZIni{"maxDZIni", 4., "reject (if>0) PCA candidate if tracks DZ exceeds threshold"};
    Configurable<double> minParamChange{"minParamChange", 1.e-3, "stop iterations if largest change of any X is smaller than this"};
    Configurable<double> minRelChi2Change{"minRelChi2Change", 0.9, "stop iterations if chi2/chi2old > this"};
    // CCDB
    Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "url of the ccdb repository"};
    Configurable<std::string> ccdbPathLut{"ccdbPathLut", "GLO/Param/MatLUT", "Path for LUT parametrization"};
    Configurable<std::string> ccdbPathGrp{"ccdbPathGrp", "GLO/GRP/GRP", "Path of the grp file (Run 2)"};
    Configurable<std::string> ccdbPathGrpMag{"ccdbPathGrpMag", "GLO/Config/GRPMagField", "CCDB path of the GRPMagField object (Run 3)"};

    // D+ cuts
    Configurable<std::vector<double>> binsPtDplusToPiKPi{"binsPtDplusToPiKPi", std::vector<double>{hf_cuts_presel_3prong::vecBinsPt}, "pT bin limits for D+->piKpi pT-dependent cuts"};
    Configurable<LabeledArray<double>> cutsDplusToPiKPi{"cutsDplusToPiKPi", {&hf_cuts_presel_3prong::Cuts[0][0], hf_cuts_presel_3prong::NBinsPt, hf_cuts_presel_3prong::NCutVars, hf_cuts_presel_3prong::labelsPt, hf_cuts_presel_3prong::labelsCutVar}, "D+->piKpi selections per pT bin"};
    // Ds+ cuts
    Configurable<std::vector<double>> binsPtDsToKKPi{"binsPtDsToKKPi", std::vector<double>{hf_cuts_presel_ds::vecBinsPt}, "pT bin limits for Ds+->KKPi pT-dependent cuts"};
    Configurable<LabeledArray<double>> cutsDsToKKPi{"cutsDsToKKPi", {&hf_cuts_presel_ds::Cuts[0][0], hf_cuts_presel_ds::NBinsPt, hf_cuts_presel_ds::NCutVars, hf_cuts_presel_ds::labelsPt, hf_cuts_presel_ds::labelsCutVar}, "Ds+->KKPi selections per pT bin"};
    // Lc+ cuts
    Configurable<std::vector<double>> binsPtLcToPKPi{"binsPtLcToPKPi", std::vector<double>{hf_cuts_presel_3prong::vecBinsPt}, "pT bin limits for Lc+->pKpi pT-dependent cuts"};
    Configurable<LabeledArray<double>> cutsLcToPKPi{"cutsLcToPKPi", {&CutsPreselLcToPKPi[0][0], hf_cuts_presel_3prong::NBinsPt, hf_cuts_presel_3prong::NCutVars, hf_cuts_presel_3prong::labelsPt, hf_cuts_presel_3prong::labelsCutVar}, "Lc+->pKpi selections per pT bin"};
    // Xic+ cuts
    Configurable<std::vector<double>> binsPtXicToPKPi{"binsPtXicToPKPi", std::vector<double>{hf_cuts_presel_3prong::vecBinsPt}, "pT bin limits for Xic+->pKpi pT-dependent cuts"};
    Configurable<LabeledArray<double>> cutsXicToPKPi{"cutsXicToPKPi", {&CutsPreselXicToPKPi[0][0], hf_cuts_presel_3prong::NBinsPt, hf_cuts_presel_3prong::NCutVars, hf_cuts_presel_3prong::labelsPt, hf_cuts_presel_3prong::labelsCutVar}, "Xic+->pKpi selections per pT bin"};
  } config;

  SliceCache cache;
  o2::vertexing::DCAFitterN<2> df2; // 2-prong vertex fitter, only used for the 3-prong speed-up
  o2::vertexing::DCAFitterN<3> df3; // 3-prong vertex fitter
  Service<o2::ccdb::BasicCCDBManager> ccdb{};
  o2::base::MatLayerCylSet* lut{};
  o2::base::Propagator::MatCorrType noMatCorr = o2::base::Propagator::MatCorrType::USEMatCorrNONE;
  int runNumber{};

  // masses of the two mass hypotheses of each channel, in the (same-sign, opposite-sign,
  // same-sign) prong ordering used by the combinatorics
  std::array<std::array<std::array<double, NProngs>, NMassHypos>, NChannels3Prong> arrMass3Prong{};
  // cuts and pT binning, one entry per channel
  std::array<LabeledArray<double>, NChannels3Prong> cut3Prong{};
  std::array<std::vector<double>, NChannels3Prong> binsPt3Prong{};
  uint32_t enabledChannels{0u}; ///< bitmap of the enabled Channel3Prong
  uint32_t maskSameEnabled{0u}; ///< roles that let a track sit in a same-sign slot of an enabled channel
  uint32_t maskOppEnabled{0u};  ///< roles that let a track sit in the opposite-sign slot of an enabled channel

  /// One track of the collision under study, already propagated to that collision's PV.
  struct HfProngCandidate {
    o2::track::TrackParCov parCov;
    std::array<float, 3> pVec{};
    uint32_t mask{};       ///< aod::HfSelTrack::isIdentifiedPid
    int64_t globalIndex{}; ///< index in the track table, written to the skim
  };

  /// Cache of propagated tracks for one collision and one charge.
  struct HfProngCache {
    std::vector<HfProngCandidate> prongs;
    std::vector<int> sameSign; ///< can sit in a same-sign slot of an enabled channel
    std::vector<int> oppSign;  ///< can sit in the opposite-sign (kaon) slot of an enabled channel

    void clear()
    {
      prongs.clear();
      sameSign.clear();
      oppSign.clear();
    }
  };
  HfProngCache cachePos;
  HfProngCache cacheNeg;

  // per-collision accumulators for hTiming / hLoopCounters, reset at each collision
  std::array<double, NTimingSteps> timing{};
  std::array<int64_t, NLoopCounters> counters{};
  bool doTiming{false}; ///< cached config.enableTiming: read once, used on the hot path

  using SelectedCollisions = soa::Filtered<soa::Join<aod::Collisions, aod::HfSelCollision>>;
  using FilteredTrackAssocSel = soa::Filtered<soa::Join<aod::TrackAssoc, aod::HfSelTrack>>;

  // filter collisions
  Filter filterSelectCollisions = (aod::hf_sel_collision::whyRejectColl == static_cast<o2::hf_evsel::HfCollisionRejectionMask>(0));
  // filter track indices
  Filter filterSelectTrackIds = ((aod::hf_sel_track::isSelProng & static_cast<uint32_t>(BIT(CandidateType::Cand3Prong))) != 0u);

  Preslice<FilteredTrackAssocSel> trackIndicesPerCollision = aod::track_association::collisionId;

  Partition<FilteredTrackAssocSel> positiveFor3Prongs = aod::hf_sel_track::isPositive == true && ((aod::hf_sel_track::isSelProng & static_cast<uint32_t>(BIT(CandidateType::Cand3Prong))) != 0u);
  Partition<FilteredTrackAssocSel> negativeFor3Prongs = aod::hf_sel_track::isPositive == false && ((aod::hf_sel_track::isSelProng & static_cast<uint32_t>(BIT(CandidateType::Cand3Prong))) != 0u);

  HistogramRegistry registry{"registry"};

  void init(InitContext const&)
  {
    if (!doprocess3Prongs) {
      return;
    }
    doTiming = config.enableTiming && config.fillHistograms;

    arrMass3Prong[ChannelDplusToPiKPi] = std::array{std::array{MassPiPlus, MassKPlus, MassPiPlus},
                                                    std::array{MassPiPlus, MassKPlus, MassPiPlus}};

    arrMass3Prong[ChannelDsToKKPi] = std::array{std::array{MassKPlus, MassKPlus, MassPiPlus},
                                                std::array{MassPiPlus, MassKPlus, MassKPlus}};

    arrMass3Prong[ChannelLcToPKPi] = std::array{std::array{MassProton, MassKPlus, MassPiPlus},
                                                std::array{MassPiPlus, MassKPlus, MassProton}};

    arrMass3Prong[ChannelXicToPKPi] = std::array{std::array{MassProton, MassKPlus, MassPiPlus},
                                                 std::array{MassPiPlus, MassKPlus, MassProton}};

    // the masses must follow the species of each prong in SpeciesOfProng
    constexpr std::array<double, NProngSpecies> MassOfSpecies{MassPiPlus, MassKPlus, MassProton};
    for (int iChannel = 0; iChannel < NChannels3Prong; iChannel++) {
      for (int iHypo = 0; iHypo < NMassHypos; iHypo++) {
        for (int iProng = 0; iProng < NProngs; iProng++) {
          if (arrMass3Prong[iChannel][iHypo][iProng] != MassOfSpecies[SpeciesOfProng[iChannel][iHypo][iProng]]) {
            LOGP(fatal, "inconsistent mass of prong {} of mass hypothesis {} of channel {}", iProng, iHypo, iChannel);
          }
        }
      }
    }

    // cuts retrieved by json, in the order of Channel3Prong
    cut3Prong = {config.cutsDplusToPiKPi, config.cutsDsToKKPi, config.cutsLcToPKPi, config.cutsXicToPKPi};
    binsPt3Prong = {config.binsPtDplusToPiKPi, config.binsPtDsToKKPi, config.binsPtLcToPKPi, config.binsPtXicToPKPi};

    // channels built from the selected tracks, in the order of Channel3Prong
    const std::array<bool, NChannels3Prong> doChannel{config.doDplusToPiKPi, config.doDsToKKPi, config.doLcToPKPi, config.doXicToPKPi};
    enabledChannels = 0u;
    maskSameEnabled = 0u;
    maskOppEnabled = 0u;
    for (int iChannel = 0; iChannel < NChannels3Prong; iChannel++) {
      if (doChannel[iChannel]) {
        SETBIT(enabledChannels, iChannel);
        maskSameEnabled |= MaskSameOfChannel[iChannel];
        maskOppEnabled |= MaskOppOfChannel[iChannel];
      }
    }
    if (enabledChannels == 0u) {
      LOGP(fatal, "At least one of the D+, Ds, Lc and Xic+ channels must be enabled!");
    }

    df2.setPropagateToPCA(config.propagateToPCA);
    df2.setMaxR(config.maxR);
    df2.setMaxDZIni(config.maxDZIni);
    df2.setMinParamChange(config.minParamChange);
    df2.setMinRelChi2Change(config.minRelChi2Change);
    df2.setUseAbsDCA(config.useAbsDCA);
    df2.setWeightedFinalPCA(config.useWeightedFinalPCA);

    df3.setPropagateToPCA(config.propagateToPCA);
    df3.setMaxR(config.maxR);
    df3.setMaxDZIni(config.maxDZIni);
    df3.setMinParamChange(config.minParamChange);
    df3.setMinRelChi2Change(config.minRelChi2Change);
    df3.setUseAbsDCA(config.useAbsDCA);
    df3.setWeightedFinalPCA(config.useWeightedFinalPCA);

    ccdb->setURL(config.ccdbUrl);
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    lut = o2::base::MatLayerCylSet::rectifyPtrFromFile(ccdb->get<o2::base::MatLayerCylSet>(config.ccdbPathLut));
    runNumber = 0;

    if (config.fillHistograms) {
      const AxisSpec axisNumTracks{500, -0.5f, 499.5f, "Number of tracks"};
      const AxisSpec axisNumCands{1000, -0.5f, 999.5f, "Number of candidates"};
      registry.add("hNTracks", "Number of selected tracks;# of selected tracks;entries", {HistType::kTH1D, {axisNumTracks}});
      // seconds and raw counts, accumulated over the run via Fill(bin, weight)
      auto hTiming = registry.add<TH1>("hTiming", "CPU inside the triple loop;;seconds", {HistType::kTH1D, {{NTimingSteps, -0.5f, static_cast<float>(NTimingSteps) - 0.5f}}});
      hTiming->GetXaxis()->SetBinLabel(TimeLoopTotal + 1, "triple loop total");
      hTiming->GetXaxis()->SetBinLabel(TimeFit2Prong + 1, "2-prong vertex fit");
      hTiming->GetXaxis()->SetBinLabel(TimeFit3Prong + 1, "3-prong vertex fit");
      hTiming->GetXaxis()->SetBinLabel(TimeCacheFill + 1, "prong cache fill");
      hTiming->GetXaxis()->SetBinLabel(TimeCachePropagate + 1, "cache re-propagation");
      auto hLoopCounters = registry.add<TH1>("hLoopCounters", "Triple loop stages;;entries", {HistType::kTH1D, {{NLoopCounters, -0.5f, static_cast<float>(NLoopCounters) - 0.5f}}});
      hLoopCounters->GetXaxis()->SetBinLabel(CountPairsSeen + 1, "pairs seen");
      hLoopCounters->GetXaxis()->SetBinLabel(CountPairsCandidateOk + 1, "pairs passing ML roles");
      hLoopCounters->GetXaxis()->SetBinLabel(CountFit2Prong + 1, "2-prong fits");
      hLoopCounters->GetXaxis()->SetBinLabel(CountPairsRejected2P + 1, "pairs rejected by 2-prong");
      hLoopCounters->GetXaxis()->SetBinLabel(CountTripletsEnumerated + 1, "triplets enumerated");
      hLoopCounters->GetXaxis()->SetBinLabel(CountTripletsWritten + 1, "triplets written");
      hLoopCounters->GetXaxis()->SetBinLabel(CountTracksCached + 1, "tracks cached");
      hLoopCounters->GetXaxis()->SetBinLabel(CountTracksPropagated + 1, "tracks re-propagated");
      registry.add("hVtx3ProngX", "3-prong candidates;#it{x}_{sec. vtx.} (cm);entries", {HistType::kTH1D, {{1000, -2., 2.}}});
      registry.add("hVtx3ProngY", "3-prong candidates;#it{y}_{sec. vtx.} (cm);entries", {HistType::kTH1D, {{1000, -2., 2.}}});
      registry.add("hVtx3ProngZ", "3-prong candidates;#it{z}_{sec. vtx.} (cm);entries", {HistType::kTH1D, {{1000, -20., 20.}}});
      registry.add("hNCand3Prong", "3-prong candidates preselected;# of candidates;entries", {HistType::kTH1D, {axisNumCands}});
      registry.add("hNCand3ProngVsNTracks", "3-prong candidates preselected;# of selected tracks;# of candidates;entries", {HistType::kTH2D, {axisNumTracks, axisNumCands}});
      registry.add("hMassDPlusToPiKPi", "D^{#plus} candidates;inv. mass (#pi K #pi) (GeV/#it{c}^{2});entries", {HistType::kTH1D, {{500, 0., 5.}}});
      registry.add("hMassDsToKKPi", "D_{s}^{#plus} candidates;inv. mass (K K #pi) (GeV/#it{c}^{2});entries", {HistType::kTH1D, {{500, 0., 5.}}});
      registry.add("hMassLcToPKPi", "#Lambda_{c}^{#plus} candidates;inv. mass (p K #pi) (GeV/#it{c}^{2});entries", {HistType::kTH1D, {{500, 0., 5.}}});
      registry.add("hMassXicToPKPi", "#Xi_{c}^{#plus} candidates;inv. mass (p K #pi) (GeV/#it{c}^{2});entries", {HistType::kTH1D, {{500, 0., 5.}}});
    }
  }

  /// Check whether the two prongs can satisfy any mass hypothesis of any enabled channel, based on their ML role masks.
  /// \param maskOpp is the isIdentifiedPid mask of the opposite-sign prong
  /// \param maskSame is the isIdentifiedPid mask of the first same-sign prong
  bool isCandidateAllowed(const uint32_t maskOpp, const uint32_t maskSame) const
  {
    for (int iChannel = 0; iChannel < NChannels3Prong; iChannel++) {
      if (TESTBIT(enabledChannels, iChannel) && (maskOpp & MaskOppOfChannel[iChannel]) != 0u && (maskSame & MaskSameOfChannel[iChannel]) != 0u) {
        return true;
      }
    }
    return false;
  }

  /// Check whether the three ML masks satisfy a mass hypothesis of a channel
  /// \param masks are the masks of the prongs, in the (same-sign, opposite-sign, same-sign) ordering
  static bool isHypoRoleOk(std::array<uint32_t, NProngs> const& masks, const int iChannel, const int iHypo)
  {
    for (int iProng = 0; iProng < NProngs; iProng++) {
      if (!TESTBIT(masks[iProng], roleOfProng(iChannel, iHypo, iProng))) {
        return false;
      }
    }
    return true;
  }

  /// Check whether the three ML masks can satisfy any mass hypothesis of any enabled channel
  /// \param maskOpp is the mask of the opposite-sign prong (prong 1)
  /// \param mask1, mask2 are the masks of the same-sign prongs (prongs 0 and 2)
  bool tripletRoleOk(const uint32_t maskOpp, const uint32_t mask1, const uint32_t mask2) const
  {
    const std::array<uint32_t, NProngs> masks{mask1, maskOpp, mask2};
    for (int iChannel = 0; iChannel < NChannels3Prong; iChannel++) {
      if (!TESTBIT(enabledChannels, iChannel)) {
        continue;
      }
      for (int iHypo = 0; iHypo < NMassHypos; iHypo++) {
        if (isHypoRoleOk(masks, iChannel, iHypo)) {
          return true;
        }
      }
    }
    return false;
  }

  /// Require the ML role of each prong to match the mass hypothesis under test, as encoded in
  /// SpeciesOfProng: the opposite-sign prong is the kaon in every channel, the same-sign pair is
  /// (pi, pi) for the D+, (K, pi) or (pi, K) for the Ds and (p, pi) or (pi, p) for the Lc and Xic+,
  /// each with the roles of its own channel.
  /// \param isIdentifiedPid0,1,2 are the aod::HfSelTrack::isIdentifiedPid masks of the prongs, in
  ///        the (same-sign, opposite-sign, same-sign) ordering
  /// \param whichHypo information of the mass hypotheses that are still alive
  /// \param isSelected is a bitmap with selection outcome
  void applyMlRoleSelection(const uint32_t isIdentifiedPid0, const uint32_t isIdentifiedPid1, const uint32_t isIdentifiedPid2,
                            std::array<int, NChannels3Prong>& whichHypo, auto& isSelected)
  {
    const std::array<uint32_t, NProngs> isIdentifiedPid{isIdentifiedPid0, isIdentifiedPid1, isIdentifiedPid2};

    for (int iChannel = 0; iChannel < NChannels3Prong; iChannel++) {
      for (int iHypo = 0; iHypo < NMassHypos; iHypo++) {
        if (!isHypoRoleOk(isIdentifiedPid, iChannel, iHypo)) {
          CLRBIT(whichHypo[iChannel], iHypo);
        }
      }
      if (whichHypo[iChannel] == 0) {
        CLRBIT(isSelected, iChannel);
      }
    }
  }

  /// Drop the mass hypotheses of a channel whose pion prong (from SpeciesOfProng) is below ptMinPion.
  /// \param iChannel is the channel (ChannelLcToPKPi or ChannelXicToPKPi)
  /// \param ptMinPion is the min. pT of the pion prong
  /// \param pVecTrack0,1,2 are the prong momenta, in the (same-sign, opposite-sign, same-sign) ordering
  /// \param whichHypo information of the mass hypotheses that are still alive
  /// \param isSelected is a bitmap with selection outcome
  void applyPtMinPion(const int iChannel, const float ptMinPion,
                      std::array<float, 3> const& pVecTrack0, std::array<float, 3> const& pVecTrack1, std::array<float, 3> const& pVecTrack2,
                      std::array<int, NChannels3Prong>& whichHypo, auto& isSelected)
  {
    const std::array<float, NProngs> ptProngs{static_cast<float>(RecoDecay::pt(pVecTrack0)), static_cast<float>(RecoDecay::pt(pVecTrack1)), static_cast<float>(RecoDecay::pt(pVecTrack2))};
    for (int iHypo = 0; iHypo < NMassHypos; iHypo++) {
      for (int iProng = 0; iProng < NProngs; iProng++) {
        if (SpeciesOfProng[iChannel][iHypo][iProng] == SpeciesPion && ptProngs[iProng] < ptMinPion) {
          CLRBIT(whichHypo[iChannel], iHypo);
        }
      }
    }
    if (whichHypo[iChannel] == 0) {
      CLRBIT(isSelected, iChannel);
    }
  }

  /// Method to perform selections on difference from nominal mass for phi decay
  /// \param binPt pt bin for the cuts
  /// \param pVecTrack0 is the momentum array of the first daughter track
  /// \param pVecTrack1 is the momentum array of the second daughter track
  /// \param pVecTrack2 is the momentum array of the third daughter track
  /// \param whichHypo information of the mass hypoteses that were selected
  /// \param isSelected is a bitmap with selection outcome
  template <typename T1>
  void applyPreselectionPhiDecay(const int binPt, T1 const& pVecTrack0, T1 const& pVecTrack1, T1 const& pVecTrack2,
                                 std::array<int, NChannels3Prong>& whichHypo, auto& isSelected)
  {
    const double deltaMassMax = cut3Prong[ChannelDsToKKPi].get(binPt, 5u); // 5u == "deltaMassKK"
    if (TESTBIT(whichHypo[ChannelDsToKKPi], 0)) {
      const double mass2PhiKKPi = RecoDecay::m2(std::array{pVecTrack0, pVecTrack1}, std::array{arrMass3Prong[ChannelDsToKKPi][0][0], arrMass3Prong[ChannelDsToKKPi][0][1]});
      if (mass2PhiKKPi > (MassPhi + deltaMassMax) * (MassPhi + deltaMassMax) || (deltaMassMax < MassPhi && mass2PhiKKPi < (MassPhi - deltaMassMax) * (MassPhi - deltaMassMax))) {
        CLRBIT(whichHypo[ChannelDsToKKPi], 0);
      }
    }
    if (TESTBIT(whichHypo[ChannelDsToKKPi], 1)) {
      const double mass2PhiPiKK = RecoDecay::m2(std::array{pVecTrack1, pVecTrack2}, std::array{arrMass3Prong[ChannelDsToKKPi][1][1], arrMass3Prong[ChannelDsToKKPi][1][2]});
      if (mass2PhiPiKK > (MassPhi + deltaMassMax) * (MassPhi + deltaMassMax) || (deltaMassMax < MassPhi && mass2PhiPiKK < (MassPhi - deltaMassMax) * (MassPhi - deltaMassMax))) {
        CLRBIT(whichHypo[ChannelDsToKKPi], 1);
      }
    }
    if (whichHypo[ChannelDsToKKPi] == 0) {
      CLRBIT(isSelected, ChannelDsToKKPi);
    }
  }

  /// Method to perform selections for 3-prong candidates before vertex reconstruction
  /// \param pVecTrack0 is the momentum array of the first daughter track
  /// \param pVecTrack1 is the momentum array of the second daughter track
  /// \param pVecTrack2 is the momentum array of the third daughter track
  /// \param whichHypo information of the mass hypotheses that were selected
  /// \param isSelected is a bitmap with selection outcome
  template <typename T2>
  void applyPreselection3Prong(T2 const& pVecTrack0, T2 const& pVecTrack1, T2 const& pVecTrack2,
                               std::array<int, NChannels3Prong>& whichHypo, auto& isSelected)
  {
    const auto pt = RecoDecay::pt(pVecTrack0, pVecTrack1, pVecTrack2) + config.ptTolerance; // add tolerance because of no reco decay vertex

    for (int iChannel = 0; iChannel < NChannels3Prong; iChannel++) {
      if (!TESTBIT(isSelected, iChannel)) {
        whichHypo[iChannel] = 0;
        continue;
      }

      // pT
      const auto binPt = findBin(&binsPt3Prong[iChannel], pt);
      // return immediately if it is outside the defined pT bins
      if (binPt == -1) {
        CLRBIT(isSelected, iChannel);
        whichHypo[iChannel] = 0;
        continue;
      }

      // invariant mass
      const double minMass = cut3Prong[iChannel].get(binPt, 0u);
      const double maxMass = cut3Prong[iChannel].get(binPt, 1u);
      if (minMass >= 0. && maxMass > 0.) {
        std::array<double, 2> massHypos = {0., 0.};
        const std::array arrMom{pVecTrack0, pVecTrack1, pVecTrack2};
        const double min2 = minMass * minMass;
        const double max2 = maxMass * maxMass;
        massHypos[0] = RecoDecay::m2(arrMom, arrMass3Prong[iChannel][0]);
        massHypos[1] = (iChannel != ChannelDplusToPiKPi) ? RecoDecay::m2(arrMom, arrMass3Prong[iChannel][1]) : massHypos[0];
        if (massHypos[0] < min2 || massHypos[0] >= max2) {
          CLRBIT(whichHypo[iChannel], 0);
        }
        if (massHypos[1] < min2 || massHypos[1] >= max2) {
          CLRBIT(whichHypo[iChannel], 1);
        }
        if (whichHypo[iChannel] == 0) {
          CLRBIT(isSelected, iChannel);
          continue;
        }
      }

      // prong pT
      const auto ptProngMin = cut3Prong[iChannel].get(binPt, 4u); // 4u == "ptProngMin"
      const auto pt2ProngMin = ptProngMin * ptProngMin;
      if (RecoDecay::pt2(pVecTrack0) < pt2ProngMin || RecoDecay::pt2(pVecTrack1) < pt2ProngMin || RecoDecay::pt2(pVecTrack2) < pt2ProngMin) {
        CLRBIT(isSelected, iChannel);
        continue;
      }

      if (iChannel == ChannelDsToKKPi) {
        applyPreselectionPhiDecay(binPt, pVecTrack0, pVecTrack1, pVecTrack2, whichHypo, isSelected);
      }
    }
  }

  /// Method to perform selections for a 2-track vertex used to speed up the 3-prong combinatorics
  /// \param secVtx is the secondary vertex
  /// \param primVtx is the primary vertex
  /// \param dcaFitter is the DCAFitter used for the 2-track vertex
  /// \returns true if the candidate is selected
  template <typename T1, typename T2, typename T3>
  bool isTwoTrackVertexSelectedFor3Prongs(const T1& secVtx, const T2& primVtx, const T3& dcaFitter)
  {
    if (dcaFitter.getChi2AtPCACandidate() > config.maxTwoTrackChi2PcaFor3Prongs) {
      return false;
    }
    const auto decLen = RecoDecay::distance(primVtx, secVtx);
    return static_cast<bool>(decLen >= config.minTwoTrackDecayLengthFor3Prongs);
  }

  /// Method to perform selections for 3-prong candidates after vertex reconstruction
  /// \param pVecCand is the array for the candidate momentum after reconstruction of secondary vertex
  /// \param secVtx is the secondary vertex
  /// \param primVtx is the primary vertex
  /// \param isSelected is a bitmap with selection outcome
  template <typename T1, typename T2, typename T3>
  void applySelection3Prong(const T1& pVecCand, const T2& secVtx, const T3& primVtx, auto& isSelected)
  {
    if (isSelected == 0) {
      return;
    }

    const auto pt = RecoDecay::pt(pVecCand);
    for (int iChannel = 0; iChannel < NChannels3Prong; iChannel++) {
      if (!TESTBIT(isSelected, iChannel)) {
        continue;
      }

      // pT
      const auto binPt = findBin(&binsPt3Prong[iChannel], pt);
      if (binPt == -1) { // cut if it is outside the defined pT bins
        CLRBIT(isSelected, iChannel);
        continue;
      }

      // cos of pointing angle
      const auto cpa = RecoDecay::cpa(primVtx, secVtx, pVecCand);
      if (cpa < cut3Prong[iChannel].get(binPt, 2u)) { // 2u == "cosp"
        CLRBIT(isSelected, iChannel);
        continue;
      }

      // decay length
      const auto decayLength = RecoDecay::distance(primVtx, secVtx);
      if (decayLength < cut3Prong[iChannel].get(binPt, 3u)) { // 3u == "decL"
        CLRBIT(isSelected, iChannel);
      }
    }
  }

  /// Translate the compact per-channel selection bitmap into the hfflag written to aod::Hf3Prongs,
  /// which uses the hf_cand_3prong::DecayType bit positions.
  uint8_t hfFlagOfSelection(const uint32_t isSelected) const
  {
    uint8_t hfFlag{0};
    for (int iChannel = 0; iChannel < NChannels3Prong; iChannel++) {
      if (TESTBIT(isSelected, iChannel)) {
        SETBIT(hfFlag, DecayTypeOfChannel[iChannel]);
      }
    }
    return hfFlag;
  }

  /// Fill the invariant-mass histogram of one channel.
  void fillMassHistogram(const int iChannel, const double mass)
  {
    if (iChannel == ChannelDplusToPiKPi) {
      registry.fill(HIST("hMassDPlusToPiKPi"), mass);
    } else if (iChannel == ChannelDsToKKPi) {
      registry.fill(HIST("hMassDsToKKPi"), mass);
    } else if (iChannel == ChannelLcToPKPi) {
      registry.fill(HIST("hMassLcToPKPi"), mass);
    } else {
      registry.fill(HIST("hMassXicToPKPi"), mass);
    }
  }

  /// Reconstruct and preselect one 3-prong candidate, and fill its table row if it survives.
  /// \param collision is the collision the candidate belongs to
  /// \param trackParVar0,1,2 are the track parametrisations, in the (same-sign, opposite-sign,
  ///        same-sign) prong ordering
  /// \param pVecTrack0,1,2 are the corresponding momenta at the primary vertex
  /// \param isIdentifiedPid0,1,2 are the corresponding ML role masks
  /// \param globalIndex0,1,2 are the corresponding track global indices
  template <typename TTrackParVar>
  void processTriplet(SelectedCollisions::iterator const& collision,
                      TTrackParVar const& trackParVar0, TTrackParVar const& trackParVar1, TTrackParVar const& trackParVar2,
                      std::array<float, 3> const& pVecTrack0, std::array<float, 3> const& pVecTrack1, std::array<float, 3> const& pVecTrack2,
                      const uint32_t isIdentifiedPid0, const uint32_t isIdentifiedPid1, const uint32_t isIdentifiedPid2,
                      const int64_t globalIndex0, const int64_t globalIndex1, const int64_t globalIndex2)
  {
    uint32_t isSelected3ProngCand = enabledChannels;
    std::array<int, NChannels3Prong> whichHypo3Prong{};
    whichHypo3Prong.fill(BIT(NMassHypos) - 1); // all mass hypotheses alive

    applyMlRoleSelection(isIdentifiedPid0, isIdentifiedPid1, isIdentifiedPid2, whichHypo3Prong, isSelected3ProngCand);
    if (config.ptMinPionLc > 0.f && TESTBIT(isSelected3ProngCand, ChannelLcToPKPi)) {
      applyPtMinPion(ChannelLcToPKPi, config.ptMinPionLc, pVecTrack0, pVecTrack1, pVecTrack2, whichHypo3Prong, isSelected3ProngCand);
    }
    if (config.ptMinPionXic > 0.f && TESTBIT(isSelected3ProngCand, ChannelXicToPKPi)) {
      applyPtMinPion(ChannelXicToPKPi, config.ptMinPionXic, pVecTrack0, pVecTrack1, pVecTrack2, whichHypo3Prong, isSelected3ProngCand);
    }
    if (isSelected3ProngCand == 0) {
      return;
    }

    applyPreselection3Prong(pVecTrack0, pVecTrack1, pVecTrack2, whichHypo3Prong, isSelected3ProngCand);
    if (isSelected3ProngCand == 0) {
      return;
    }

    // reconstruct the 3-prong secondary vertex
    const auto tStart3Prong = tickIf(doTiming);
    int nVtxFrom3ProngFitter = 0;
    try {
      nVtxFrom3ProngFitter = df3.process(trackParVar0, trackParVar1, trackParVar2);
    } catch (...) {
      nVtxFrom3ProngFitter = 0;
    }
    if (doTiming) {
      timing[TimeFit3Prong] += elapsedSeconds(tStart3Prong);
    }
    if (nVtxFrom3ProngFitter == 0) {
      return;
    }

    // get secondary vertex
    const auto& secondaryVertex3 = df3.getPCACandidate();
    // get track momenta
    std::array<float, 3> pvec0{};
    std::array<float, 3> pvec1{};
    std::array<float, 3> pvec2{};
    df3.getTrack(0).getPxPyPzGlo(pvec0);
    df3.getTrack(1).getPxPyPzGlo(pvec1);
    df3.getTrack(2).getPxPyPzGlo(pvec2);
    const auto pVecCandProng3 = RecoDecay::pVec(pvec0, pvec1, pvec2);

    // 3-prong selections after secondary vertex
    const std::array pvCoord{collision.posX(), collision.posY(), collision.posZ()};
    applySelection3Prong(pVecCandProng3, secondaryVertex3, pvCoord, isSelected3ProngCand);
    if (isSelected3ProngCand == 0) {
      return;
    }

    // fill table row
    rowTrackIndexProng3(collision.globalIndex(), globalIndex0, globalIndex1, globalIndex2, hfFlagOfSelection(isSelected3ProngCand));

    // fill histograms
    if (config.fillHistograms) {
      registry.fill(HIST("hVtx3ProngX"), secondaryVertex3[0]);
      registry.fill(HIST("hVtx3ProngY"), secondaryVertex3[1]);
      registry.fill(HIST("hVtx3ProngZ"), secondaryVertex3[2]);
      const std::array arr3Mom{pvec0, pvec1, pvec2};
      for (int iChannel = 0; iChannel < NChannels3Prong; iChannel++) {
        if (!TESTBIT(isSelected3ProngCand, iChannel)) {
          continue;
        }
        if (TESTBIT(whichHypo3Prong[iChannel], 0)) {
          fillMassHistogram(iChannel, RecoDecay::m(arr3Mom, arrMass3Prong[iChannel][0]));
        }
        // the two D+ hypotheses are identical, only the Ds, the Lc and the Xic+ have a second one worth filling
        if (iChannel != ChannelDplusToPiKPi && TESTBIT(whichHypo3Prong[iChannel], 1)) {
          fillMassHistogram(iChannel, RecoDecay::m(arr3Mom, arrMass3Prong[iChannel][1]));
        }
      }
    }
  }

  /// Build the per-collision cache of prongs propagated to the collision's primary vertex.
  /// \param collision is the collision under study
  /// \param trackIndices are the track associations of this collision
  /// \param cacheThis is the prong cache to be filled
  template <typename TTrackIndices>
  void fillProngCache(SelectedCollisions::iterator const& collision,
                      TTrackIndices const& trackIndices, HfProngCache& cacheThis)
  {
    const auto tStartCache = tickIf(doTiming);
    const auto thisCollId = collision.globalIndex();
    for (const auto& trackIndex : trackIndices) {
      const auto track = trackIndex.template track_as<aod::TracksWCovDca>();
      HfProngCandidate prong{getTrackParCov(track), track.pVector(), trackIndex.isIdentifiedPid(), track.globalIndex()};
      const bool canBeSameSign = (prong.mask & maskSameEnabled) != 0u;
      const bool canBeOppSign = (prong.mask & maskOppEnabled) != 0u;
      if (!canBeSameSign && !canBeOppSign) { // selected only for roles of disabled channels
        continue;
      }
      ++counters[CountTracksCached];
      if (thisCollId != track.collisionId()) { // this is not the "default" collision for this track, we have to re-propagate it
        const auto tStartPropagate = tickIf(doTiming);
        ++counters[CountTracksPropagated];
        std::array dcaInfo{track.dcaXY(), track.dcaZ()};
        o2::base::Propagator::Instance()->propagateToDCABxByBz({collision.posX(), collision.posY(), collision.posZ()}, prong.parCov, 2.f, noMatCorr, &dcaInfo);
        getPxPyPz(prong.parCov, prong.pVec);
        if (doTiming) {
          timing[TimeCachePropagate] += elapsedSeconds(tStartPropagate);
        }
      }
      const int index = static_cast<int>(cacheThis.prongs.size());
      cacheThis.prongs.push_back(prong);
      if (canBeSameSign) {
        cacheThis.sameSign.push_back(index);
      }
      if (canBeOppSign) {
        cacheThis.oppSign.push_back(index);
      }
    }
    if (doTiming) {
      timing[TimeCacheFill] += elapsedSeconds(tStartCache);
    }
  }

  /// Run the combinatorial loop over the two same-sign prongs and the opposite-sign prong.
  /// \param collision is the collision under study
  /// \param sameSignCache holds the prongs of the charge the candidate carries; its sameSign
  ///        list supplies the two same-sign slots
  /// \param oppSignCache holds the opposite charge; its oppSign list supplies the kaon slot
  void runCombinatorics(SelectedCollisions::iterator const& collision,
                        HfProngCache const& sameSignCache, HfProngCache const& oppSignCache)
  {
    const std::vector<int>& sameSignList = sameSignCache.sameSign;
    const std::vector<int>& oppSignList = oppSignCache.oppSign;
    constexpr std::size_t NSameSignProngs = NProngs - 1; // two of the three prongs carry the candidate charge
    if (sameSignList.size() < NSameSignProngs || oppSignList.empty()) {
      return;
    }
    const auto tStartLoop = tickIf(doTiming);
    const std::array pvCoord2Prong{collision.posX(), collision.posY(), collision.posZ()};
    const bool useTwoTrackVertex = config.minTwoTrackDecayLengthFor3Prongs > 0.f || config.maxTwoTrackChi2PcaFor3Prongs < 1.e9f; // o2-linter: disable="magic-number" (default maxTwoTrackChi2PcaFor3Prongs is 1.e10)

    for (const int iOpp : oppSignList) { // o2-linter: disable=const-ref-in-for-loop (int elements)
      const auto& prongOpp = oppSignCache.prongs[iOpp];

      for (std::size_t i1 = 0; i1 + 1 < sameSignList.size(); ++i1) {
        const auto& prong1 = sameSignCache.prongs[sameSignList[i1]];
        ++counters[CountPairsSeen];
        if (!isCandidateAllowed(prongOpp.mask, prong1.mask)) {
          continue;
        }
        ++counters[CountPairsCandidateOk];

        // optional 2-track vertex to skip the pair early
        if (useTwoTrackVertex) {
          const auto tStart2Prong = tickIf(doTiming);
          ++counters[CountFit2Prong];
          int nVtxFrom2ProngFitter = 0;
          try {
            nVtxFrom2ProngFitter = df2.process(prong1.parCov, prongOpp.parCov);
          } catch (...) {
            nVtxFrom2ProngFitter = 0;
          }
          const bool pairOk = (nVtxFrom2ProngFitter != 0) &&
                              isTwoTrackVertexSelectedFor3Prongs(df2.getPCACandidate(), pvCoord2Prong, df2);
          if (doTiming) {
            timing[TimeFit2Prong] += elapsedSeconds(tStart2Prong);
          }
          if (!pairOk) {
            ++counters[CountPairsRejected2P];
            continue;
          }
        }

        for (std::size_t i2 = i1 + 1; i2 < sameSignList.size(); ++i2) {
          const auto& prong2 = sameSignCache.prongs[sameSignList[i2]];
          if (!tripletRoleOk(prongOpp.mask, prong1.mask, prong2.mask)) {
            continue;
          }
          ++counters[CountTripletsEnumerated];

          processTriplet(collision, prong1.parCov, prongOpp.parCov, prong2.parCov,
                         prong1.pVec, prongOpp.pVec, prong2.pVec,
                         prong1.mask, prongOpp.mask, prong2.mask,
                         prong1.globalIndex, prongOpp.globalIndex, prong2.globalIndex);
        }
      }
    }
    if (doTiming) {
      timing[TimeLoopTotal] += elapsedSeconds(tStartLoop);
    }
  }

  void process3Prongs(SelectedCollisions const& collisions,
                      aod::BCsWithTimestamps const&,
                      FilteredTrackAssocSel const&,
                      aod::TracksWCovDca const& /*tracks*/)
  {
    for (const auto& collision : collisions) {
      // set the magnetic field from CCDB
      const auto bc = collision.bc_as<o2::aod::BCsWithTimestamps>();
      initCCDB(bc, runNumber, ccdb, config.ccdbPathGrpMag, lut, false);
      df2.setBz(o2::base::Propagator::Instance()->getNominalBz());
      df3.setBz(o2::base::Propagator::Instance()->getNominalBz());

      // used to calculate number of candidates per event
      auto nCand3 = rowTrackIndexProng3.lastIndex();

      timing.fill(0.);
      counters.fill(0);

      const auto thisCollId = collision.globalIndex();

      const auto allPos = positiveFor3Prongs->sliceByCached(aod::track::collisionId, thisCollId, cache);
      const auto allNeg = negativeFor3Prongs->sliceByCached(aod::track::collisionId, thisCollId, cache);
      const int nTracks = allPos.size() + allNeg.size();

      // We fill the prong cache for each collision, so that the prongs are propagated to the PV only once.
      cachePos.clear();
      cacheNeg.clear();
      fillProngCache(collision, allPos, cachePos);
      fillProngCache(collision, allNeg, cacheNeg);

      // D+ -> pi+ K- pi+ / Ds -> K+ K- pi+ / Lc -> p K- pi+ and their charge conjugates: the same-sign
      // pair carries the charge of the candidate, the opposite-sign prong is the kaon in every channel
      runCombinatorics(collision, cachePos, cacheNeg);
      runCombinatorics(collision, cacheNeg, cachePos);

      nCand3 = rowTrackIndexProng3.lastIndex() - nCand3; // number of 3-prong candidates in this collision
      counters[CountTripletsWritten] = nCand3;

      if (config.fillHistograms) {
        // Fill(bin, weight) so the bins accumulate seconds and counts over the whole run
        for (int iStep = 0; iStep < NTimingSteps; iStep++) {
          registry.fill(HIST("hTiming"), iStep, timing[iStep]);
        }
        for (int iStep = 0; iStep < NLoopCounters; iStep++) {
          registry.fill(HIST("hLoopCounters"), iStep, static_cast<double>(counters[iStep]));
        }
        registry.fill(HIST("hNTracks"), nTracks);
        registry.fill(HIST("hNCand3Prong"), nCand3);
        registry.fill(HIST("hNCand3ProngVsNTracks"), nTracks, nCand3);
      }
    }
  }
  PROCESS_SWITCH(HfMlBasedTrackSelector, process3Prongs, "Process 3-prong skim", true);

  void processNo3Prongs(SelectedCollisions const&)
  {
    // dummy
  }
  PROCESS_SWITCH(HfMlBasedTrackSelector, processNo3Prongs, "Do not process 3-prongs", false);
};

namespace o2::aod
{

namespace hf_track_training
{
// features
DECLARE_SOA_COLUMN(Pt, pt, float);                                                       //!
DECLARE_SOA_COLUMN(Eta, eta, float);                                                     //!
DECLARE_SOA_COLUMN(DcaXY, dcaXY, float);                                                 //!
DECLARE_SOA_COLUMN(DcaZ, dcaZ, float);                                                   //!
DECLARE_SOA_COLUMN(SigmaDcaXY, sigmaDcaXY, float);                                       //!
DECLARE_SOA_COLUMN(SigmaDcaZ, sigmaDcaZ, float);                                         //!
DECLARE_SOA_COLUMN(NormDcaXY, normDcaXY, float);                                         //!
DECLARE_SOA_COLUMN(NormDcaZ, normDcaZ, float);                                           //!
DECLARE_SOA_COLUMN(Signed1Pt, signed1Pt, float);                                         //!
DECLARE_SOA_COLUMN(Tgl, tgl, float);                                                     //!
DECLARE_SOA_COLUMN(Sign, sign, float);                                                   //!
DECLARE_SOA_COLUMN(IsPvContributor, isPvContributor, float);                             //!
DECLARE_SOA_COLUMN(ItsNCls, itsNCls, float);                                             //!
DECLARE_SOA_COLUMN(ItsNClsInnerBarrel, itsNClsInnerBarrel, float);                       //!
DECLARE_SOA_COLUMN(ItsChi2NCl, itsChi2NCl, float);                                       //!
DECLARE_SOA_COLUMN(TpcNClsFound, tpcNClsFound, float);                                   //!
DECLARE_SOA_COLUMN(TpcNClsCrossedRows, tpcNClsCrossedRows, float);                       //!
DECLARE_SOA_COLUMN(TpcCrossedRowsOverFindableCls, tpcCrossedRowsOverFindableCls, float); //!
DECLARE_SOA_COLUMN(TpcChi2NCl, tpcChi2NCl, float);                                       //!
DECLARE_SOA_COLUMN(TpcFractionSharedCls, tpcFractionSharedCls, float);                   //!
DECLARE_SOA_COLUMN(TpcNSigmaPi, tpcNSigmaPi, float);                                     //!
DECLARE_SOA_COLUMN(TpcNSigmaKa, tpcNSigmaKa, float);                                     //!
DECLARE_SOA_COLUMN(TpcNSigmaPr, tpcNSigmaPr, float);                                     //!
DECLARE_SOA_COLUMN(Centrality, centrality, float);                                       //!
// labels and auxiliary information, not meant to be used as features
DECLARE_SOA_COLUMN(TrackIndex, trackIndex, int64_t);      //! global index of the track: the same track can be associated to several collisions, and therefore appear more than once, so the train/test split has to group by it
DECLARE_SOA_COLUMN(Pdg, pdg, int64_t);                    //! PDG code of the MC particle of the track (0 if none, and in data)
DECLARE_SOA_COLUMN(PdgCharm, pdgCharm, int64_t);          //! PDG code of the charm hadron the track is a prong of (0 if none)
DECLARE_SOA_COLUMN(PtCharm, ptCharm, float);              //! pT of that charm hadron (-1 if none)
DECLARE_SOA_COLUMN(IsCharmPrompt, isCharmPrompt, int8_t); //! 1 prompt, 0 non-prompt (-1 if none, or origin not identified)
DECLARE_SOA_COLUMN(McMask, mcMask, uint16_t);             //! MC label quality mask (bit 15 = fake track)
DECLARE_SOA_COLUMN(HasHfAncestor, hasHfAncestor, bool);   //! any charm or beauty hadron in the ancestry (RecoDecay::getParticleOrigin, hadron level), for the offline background veto
} // namespace hf_track_training

DECLARE_SOA_TABLE(HfTrackTrainings, "AOD", "HFTRKTRAIN", //! Track-level training sample, one row per usable association
                  hf_track_training::Pt,
                  hf_track_training::Eta,
                  hf_track_training::DcaXY,
                  hf_track_training::DcaZ,
                  hf_track_training::SigmaDcaXY,
                  hf_track_training::SigmaDcaZ,
                  hf_track_training::NormDcaXY,
                  hf_track_training::NormDcaZ,
                  hf_track_training::Signed1Pt,
                  hf_track_training::Tgl,
                  hf_track_training::Sign,
                  hf_track_training::IsPvContributor,
                  hf_track_training::ItsNCls,
                  hf_track_training::ItsNClsInnerBarrel,
                  hf_track_training::ItsChi2NCl,
                  hf_track_training::TpcNClsFound,
                  hf_track_training::TpcNClsCrossedRows,
                  hf_track_training::TpcCrossedRowsOverFindableCls,
                  hf_track_training::TpcChi2NCl,
                  hf_track_training::TpcFractionSharedCls,
                  hf_track_training::TpcNSigmaPi,
                  hf_track_training::TpcNSigmaKa,
                  hf_track_training::TpcNSigmaPr,
                  hf_track_training::Centrality,
                  hf_track_training::TrackIndex,
                  hf_track_training::Pdg,
                  hf_track_training::PdgCharm,
                  hf_track_training::PtCharm,
                  hf_track_training::IsCharmPrompt,
                  hf_track_training::McMask,
                  hf_track_training::HasHfAncestor);
} // namespace o2::aod

struct HfTrackSelectorForTraining {
  Produces<aod::HfTrackTrainings> rowTrackTrain;

  // sub-channel of a signal decay (channelsResonant): the positive values are the
  // o2::hf_decay::hf_cand_3prong::DecayChannelResonant flags
  static constexpr int ChannelAny{-1};          ///< configuration only: any sub-channel is signal
  static constexpr int ChannelNonResonant{0};   ///< direct three-body decay
  static constexpr int ChannelUnidentified{-2}; ///< two-body decay through a resonance missing from PWGHF's list
  static constexpr std::size_t NProngs{3u};
  static constexpr std::size_t NDaughtersResonant{2u};

  /// Fate of one (track, collision) association with an MC particle that passes the track quality
  enum TrackOutcome : int {
    OutcomeWrongCollision = 0, ///< signal-event track associated to a collision it was not generated in
    OutcomeSigDownsampled,     ///< signal-event track discarded by sigSamplingFraction
    OutcomeNotSignal,          ///< signal-event track that is not a prong of a signal decay
    OutcomeSignal,             ///< written as signal
    OutcomeBkgDownsampled,     ///< background-event track discarded by bkgSamplingFraction
    OutcomeBkgVetoed,          ///< background-event track with a charmPdg hadron among its ancestors
    OutcomeBackground          ///< written as background
  };
  struct : ConfigurableGroup {
    Configurable<bool> testAcknowledgement{"testAcknowledgement", false, "test acknowledgement"};
    // track preselection: keep equal to hf-track-selector-tag-sel-tracks, or the models are trained on another population
    Configurable<float> ptMinTrack{"ptMinTrack", 0.3f, "min. track pT (keep equal to the selector's)"};
    Configurable<float> etaMaxTrack{"etaMaxTrack", 0.8f, "max. track |eta| (keep equal to the selector's)"};
    // collision selection on top of hf-track-selector-tag-sel-collisions, applied to the training sample only
    Configurable<float> centralityMin{"centralityMin", -10.f, "min. FT0C centrality, interval [centralityMin, centralityMax); only with processMcWithCentFT0C"};
    Configurable<float> centralityMax{"centralityMax", 110.f, "max. FT0C centrality (excluded); only with processMcWithCentFT0C"};
    // signal definition: one decay per charmPdg entry, see SignalDecay (e.g. D+ -> K- pi+ pi+ non-resonant: 411 / 1 / 0; Ds+ -> phi pi+: 431 / 5 / 6; Lc+ -> p K- pi+, any sub-channel: 4122 / 17 / -1)
    Configurable<std::vector<int>> charmPdg{"charmPdg", std::vector<int>{Pdg::kDPlus}, "PDG codes of the charm hadrons whose prongs are signal; if a track matches several, the first in the list wins"};
    Configurable<std::vector<int>> channelsMain{"channelsMain", std::vector<int>{o2::hf_decay::hf_cand_3prong::DecayChannelMain::DplusToPiKPi}, "main decay channel of each charmPdg entry (o2::hf_decay::hf_cand_3prong::DecayChannelMain), whose final state defines the prongs; three-body final states only"};
    Configurable<std::vector<int>> channelsResonant{"channelsResonant", std::vector<int>{ChannelNonResonant}, "sub-channel of each charmPdg entry: 0 = non-resonant, -1 = any, otherwise o2::hf_decay::hf_cand_3prong::DecayChannelResonant of that species"};
    // downsampling
    Configurable<float> sigSamplingFraction{"sigSamplingFraction", 1.f, "fraction of signal tracks written to the training sample"};
    Configurable<float> bkgSamplingFraction{"bkgSamplingFraction", 0.05f, "fraction of background tracks written to the training sample"};
    // CCDB
    Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "url of the ccdb repository"};
    Configurable<std::string> ccdbPathLut{"ccdbPathLut", "GLO/Param/MatLUT", "Path for LUT parametrization"};
    Configurable<std::string> ccdbPathGrpMag{"ccdbPathGrpMag", "GLO/Config/GRPMagField", "CCDB path of the GRPMagField object (Run 3)"};
  } config;

  Service<o2::ccdb::BasicCCDBManager> ccdb{};
  o2::base::MatLayerCylSet* lut{};
  int runNumber{};

  struct SignalDecay {
    int pdg{0};                        ///< PDG code of the charm hadron (the antiparticle is matched too)
    std::array<int, NProngs> prongs{}; ///< final state of the main channel, for the particle
    int channelResonant{ChannelAny};   ///< required sub-channel
  };
  std::vector<SignalDecay> signalDecays;

  /// Whether getDecayChannelResonant has a list of resonant channels for a species, i.e. whether
  /// a sub-channel other than ChannelAny can be required for it.
  /// \param pdg is the PDG code of the charm hadron
  static bool hasResonantChannels(const int pdg)
  {
    return pdg == Pdg::kDPlus || pdg == Pdg::kDS || pdg == Pdg::kLambdaCPlus || pdg == Pdg::kXiCPlus;
  }

  /// Whether a resonant channel flag belongs to a species, i.e. whether getDecayChannelResonant
  /// can return it for that species.
  /// \param pdg is the PDG code of the charm hadron
  /// \param channel is the o2::hf_decay::hf_cand_3prong::DecayChannelResonant flag
  static bool isResonantChannelOf(const int pdg, const int channel)
  {
    namespace hf3Prong = o2::hf_decay::hf_cand_3prong;
    const auto key = static_cast<hf3Prong::DecayChannelResonant>(channel);
    switch (pdg) {
      case Pdg::kDPlus:
        return hf3Prong::daughtersDplusResonant.contains(key);
      case Pdg::kDS:
        return hf3Prong::daughtersDsResonant.contains(key);
      case Pdg::kLambdaCPlus:
        return hf3Prong::daughtersLcResonant.contains(key);
      case Pdg::kXiCPlus:
        return hf3Prong::daughtersXicResonant.contains(key);
      default:
        return false;
    }
  }

  // running variables for the re-propagation of tracks to a non-default collision
  o2::dataformats::DCA dcaInfoCov;
  o2::dataformats::VertexBase vtx;

  using TracksWithSelAndPidMc = soa::Join<aod::TracksWCovDcaExtra, aod::TracksDCACov, aod::TrackSelection, aod::pidTPCFullPi, aod::pidTPCFullKa, aod::pidTPCFullPr, aod::McTrackLabels>;
  using CollisionsWithSelLabels = soa::Join<aod::Collisions, aod::HfSelCollision, aod::McCollisionLabels>;
  using CollisionsWithCentFT0CAndSelLabels = soa::Join<aod::Collisions, aod::CentFT0Cs, aod::HfSelCollision, aod::McCollisionLabels>;

  Preslice<aod::TrackAssoc> trackIndicesPerCollision = aod::track_association::collisionId;

  void init(InitContext const&)
  {
    const std::array<bool, 2> doProcess = {doprocessMc, doprocessMcWithCentFT0C};
    const auto nProcesses = std::count(doProcess.begin(), doProcess.end(), true);
    if (nProcesses > 1 || (nProcesses == 1 && doprocessNoMc)) {
      LOGP(fatal, "At most one process function of HfTrackSelectorForTraining can be enabled at a time!");
    }
    if (nProcesses == 0) {
      return;
    }
    if (!config.testAcknowledgement) {
      LOGF(fatal, "hf-track-selector-for-training is for test only, please do not use for analysis. If you are aware of what you are doing, set testAcknowledgement to true in the configuration.");
    }
    const auto& pdgs = config.charmPdg.value;
    if (config.channelsMain.value.size() != pdgs.size() || config.channelsResonant.value.size() != pdgs.size()) {
      LOGP(fatal, "charmPdg ({}), channelsMain ({}) and channelsResonant ({}) must have one entry per species", pdgs.size(), config.channelsMain.value.size(), config.channelsResonant.value.size());
    }
    signalDecays.clear();
    for (std::size_t iSpecies = 0; iSpecies < pdgs.size(); ++iSpecies) {
      const int pdg = pdgs[iSpecies];
      const int channelMain = config.channelsMain.value[iSpecies];
      const int channelResonant = config.channelsResonant.value[iSpecies];
      if (pdg == Pdg::kDStar) { // the sub-channel is read from the direct daughters, which for the D*+ are D0 pi+
        LOGP(fatal, "charmPdg: the D*+ is not supported, it decays through another charm hadron");
      }
      const auto channelsMainSpecies = o2::hf_decay::hf_cand_3prong::getDecayChannelsMain(pdg); // fatal for a species without a list
      const auto itChannel = channelsMainSpecies.find(static_cast<o2::hf_decay::hf_cand_3prong::DecayChannelMain>(channelMain));
      if (itChannel == channelsMainSpecies.end()) {
        LOGP(fatal, "channelsMain: {} is not a main decay channel of the species {}", channelMain, pdg);
      }
      if (channelResonant != ChannelAny) {
        if (!hasResonantChannels(pdg)) {
          LOGP(fatal, "channelsResonant: the sub-channel of the species {} cannot be identified, use {} (any)", pdg, ChannelAny);
        }
        if (channelResonant != ChannelNonResonant && !isResonantChannelOf(pdg, channelResonant)) {
          LOGP(fatal, "channelsResonant: {} is not a resonant decay channel of the species {}", channelResonant, pdg);
        }
      }
      SignalDecay decay{.pdg = pdg, .prongs = {}, .channelResonant = channelResonant};
      std::copy_n(itChannel->second.begin(), NProngs, decay.prongs.begin());
      signalDecays.push_back(decay);
    }

    ccdb->setURL(config.ccdbUrl);
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    lut = o2::base::MatLayerCylSet::rectifyPtrFromFile(ccdb->get<o2::base::MatLayerCylSet>(config.ccdbPathLut));
    runNumber = 0;
  }

  /// Sub-channel of a charm hadron whose final state is already matched, read from its direct
  /// daughters as in candidateCreator3Prong: three direct daughters is the non-resonant decay, two
  /// a resonant one, flagged by getDecayChannelResonant.
  /// \param mother is the charm hadron
  /// \param pdgMother is its PDG code, as in charmPdg
  /// \param mcParticles is the MC particle table
  /// \return ChannelNonResonant, the DecayChannelResonant flag, or ChannelUnidentified
  template <typename TMcParticle, typename TMcParticles>
  int getChannelResonant(TMcParticle const& mother, const int pdgMother, TMcParticles const& mcParticles)
  {
    std::vector<int> arrDaughIndex{};
    RecoDecay::getDaughters(mother, &arrDaughIndex, std::array{0}, 1);
    if (arrDaughIndex.size() == NProngs) {
      return ChannelNonResonant;
    }
    if (arrDaughIndex.size() != NDaughtersResonant) {
      return ChannelUnidentified;
    }
    std::array<int, NDaughtersResonant> arrPdgDaugResonant{};
    for (auto iProng = 0u; iProng < NDaughtersResonant; ++iProng) {
      arrPdgDaugResonant[iProng] = mcParticles.rawIteratorAt(arrDaughIndex[iProng] - mcParticles.offset()).pdgCode();
    }
    const int channel = o2::hf_decay::getDecayChannelResonant(pdgMother, arrPdgDaugResonant);
    return channel == ChannelNonResonant ? ChannelUnidentified : channel; // 0 here: resonance missing from the list
  }

  /// \param particle is the MC particle of the track
  /// \param mcParticles is the MC particle table
  /// \return the global index of the charm hadron, or -1 if the particle is not a prong of one of
  ///         the signal decays
  template <typename TMcParticle, typename TMcParticles>
  int64_t findSignalMother(TMcParticle const& particle, TMcParticles const& mcParticles)
  {
    std::vector<int> daughters{};
    for (const auto& decay : signalDecays) {
      const int indexMother = RecoDecay::getMother(mcParticles, particle, decay.pdg, true, nullptr, 2, false);
      if (indexMother < 0) {
        continue;
      }
      const auto mother = mcParticles.rawIteratorAt(indexMother - mcParticles.offset());
      daughters.clear();
      if (!RecoDecay::isMatchedMCGen(mcParticles, mother, decay.pdg, decay.prongs, true, nullptr, 2, &daughters)) {
        continue;
      }
      if (decay.channelResonant != ChannelAny && getChannelResonant(mother, decay.pdg, mcParticles) != decay.channelResonant) {
        continue;
      }
      // the particle must be one of the prongs, not e.g. the decay product of a kaon prong
      if (std::find(daughters.begin(), daughters.end(), particle.globalIndex()) == daughters.end()) {
        continue;
      }
      return indexMother;
    }
    return -1;
  }

  /// Training class of a (track, collision) association: signal is a prong of a signal decay
  /// (signalDecays) from the signal event, associated to the collision it was generated in;
  /// background is a track from the background event with no charmPdg hadron among its ancestors;
  /// anything else is not written.
  /// \param collision is the collision the track is associated to, joined with the MC labels
  /// \param mcParticle is the MC particle of the track
  /// \param mcParticles is the MC particle table
  /// \param keepIfSignal is the outcome of the signal downsampling, decided beforehand so that the
  ///        decay matching is not paid for the signal candidates that are discarded anyway
  /// \param keepIfBackground is the outcome of the background downsampling, decided beforehand so
  ///        that the ancestry veto is not paid for the background tracks that are discarded anyway
  /// \param indexCharm is set to the global index of the charm hadron, for signal (-1 otherwise)
  /// \return the TrackOutcome: the association is written if OutcomeSignal or OutcomeBackground
  template <typename TCollision, typename TMcParticle, typename TMcParticles>
  TrackOutcome classifyTrack(TCollision const& collision, TMcParticle const& mcParticle, TMcParticles const& mcParticles,
                             bool keepIfSignal, bool keepIfBackground, int64_t& indexCharm)
  {
    indexCharm = -1;
    if (!mcParticle.fromBackgroundEvent()) {
      // signal only from the association to the collision the particle was generated in: on a
      // wrong collision the DCA features are those of a track not coming from that vertex
      if (!collision.has_mcCollision() || mcParticle.mcCollisionId() != collision.mcCollisionId()) {
        return OutcomeWrongCollision;
      }
      if (!keepIfSignal) { // downsampled away: skip the decay matching entirely
        return OutcomeSigDownsampled;
      }
      indexCharm = findSignalMother(mcParticle, mcParticles);
      return indexCharm >= 0 ? OutcomeSignal : OutcomeNotSignal;
    }
    if (!keepIfBackground) { // downsampled away: skip the ancestry walk entirely
      return OutcomeBkgDownsampled;
    }
    // veto: the background track has a charm hadron of charmPdg among its ancestors. getMother with
    // searchUpToQuark = false follows the first mother and stops at the partons, so the unbounded
    // depth only walks the decay chain
    for (const int pdgCharm : config.charmPdg.value) { // o2-linter: disable=const-ref-in-for-loop (int elements)
      if (RecoDecay::getMother(mcParticles, mcParticle, pdgCharm, true, nullptr, -1, false) >= 0) {
        return OutcomeBkgVetoed;
      }
    }
    return OutcomeBackground;
  }

  /// Set the magnetic field and the material LUT for the current collision, needed by the
  /// re-propagation of tracks associated to a collision that is not their own.
  template <typename TCollision>
  void initMagneticField(TCollision const& collision)
  {
    const auto bc = collision.template bc_as<o2::aod::BCsWithTimestamps>();
    initCCDB(bc, runNumber, ccdb, config.ccdbPathGrpMag, lut, false);
  }

  /// Write the training rows of one data frame.
  /// \tparam WithCent uses the FT0C centrality as a feature, as processTracksWithCentFT0C does in the selector
  template <bool WithCent, typename TCollisions, typename TTracks, typename TMcParticles>
  void fillTrainingSample(TCollisions const& collisions,
                          aod::TrackAssoc const& trackIndices,
                          TTracks const& /*tracks*/,
                          TMcParticles const& mcParticles)
  {
    for (const auto& collision : collisions) {
      if (collision.whyRejectColl() != 0) { // the selector scores only the selected collisions
        continue;
      }
      float centrality{-1.f};
      if constexpr (WithCent) {
        centrality = collision.centFT0C();
        if (centrality < config.centralityMin || centrality >= config.centralityMax) {
          continue;
        }
      }
      initMagneticField(collision);

      const auto groupedTrackIndices = trackIndices.sliceBy(trackIndicesPerCollision, collision.globalIndex());
      for (const auto& trackId : groupedTrackIndices) {
        const auto track = trackId.template track_as<TTracks>();
        if (!passesTrackMlQuality(track, config.ptMinTrack, config.etaMaxTrack)) {
          continue;
        }

        // deterministic per track, so that all the associations of a track share the verdict
        const double samplingValue = track.pt() * 1000. - static_cast<int64_t>(track.pt() * 1000);
        const bool keepIfSignal = samplingValue < config.sigSamplingFraction;
        const bool keepIfBackground = samplingValue < config.bkgSamplingFraction;

        if (!track.has_mcParticle()) { // cannot be labelled
          continue;
        }
        const auto mcParticle = track.template mcParticle_as<TMcParticles>();
        int64_t indexCharm{-1};
        const auto outcome = classifyTrack(collision, mcParticle, mcParticles, keepIfSignal, keepIfBackground, indexCharm);
        if (outcome != OutcomeSignal && outcome != OutcomeBackground) {
          continue;
        }

        int64_t pdgCharm{0};
        float ptCharm{-1.f};
        int8_t isPrompt{-1};
        if (outcome == OutcomeSignal) { // properties of the charm hadron
          const auto charmHadron = mcParticles.rawIteratorAt(indexCharm - mcParticles.offset());
          pdgCharm = charmHadron.pdgCode();
          ptCharm = charmHadron.pt();
          const auto origin = RecoDecay::getCharmHadronOrigin(mcParticles, charmHadron);
          if (origin == RecoDecay::OriginType::Prompt) {
            isPrompt = 1;
          } else if (origin == RecoDecay::OriginType::NonPrompt) {
            isPrompt = 0;
          } // otherwise the origin is not identified and isPrompt stays -1
        }
        const int64_t pdg = mcParticle.pdgCode();
        const uint16_t mcMask = track.mcMask();
        const bool hasHfAncestor = RecoDecay::getParticleOrigin(mcParticles, mcParticle, false) != RecoDecay::OriginType::None;

        HfTrackMlFeatures features{};
        fillTrackMlFeatures(collision, track, centrality, features, vtx, dcaInfoCov);

        rowTrackTrain(features.pt, features.eta, features.dcaXY, features.dcaZ,
                      features.sigmaDcaXY, features.sigmaDcaZ, features.normDcaXY, features.normDcaZ,
                      features.signed1Pt, features.tgl, features.sign, features.isPvContributor,
                      features.itsNCls, features.itsNClsInnerBarrel, features.itsChi2NCl,
                      features.tpcNClsFound, features.tpcNClsCrossedRows, features.tpcCrossedRowsOverFindableCls,
                      features.tpcChi2NCl, features.tpcFractionSharedCls,
                      features.tpcNSigmaPi, features.tpcNSigmaKa, features.tpcNSigmaPr, features.centrality,
                      track.globalIndex(),
                      pdg, pdgCharm, ptCharm, isPrompt,
                      mcMask, hasHfAncestor);
      }
    }
  }

  void processMc(CollisionsWithSelLabels const& collisions,
                 aod::TrackAssoc const& trackIndices,
                 TracksWithSelAndPidMc const& tracks,
                 aod::McParticles const& mcParticles,
                 aod::BCsWithTimestamps const&)
  {
    fillTrainingSample<false>(collisions, trackIndices, tracks, mcParticles);
  }
  PROCESS_SWITCH(HfTrackSelectorForTraining, processMc, "Produce the training sample from MC, without centrality", false);

  void processMcWithCentFT0C(CollisionsWithCentFT0CAndSelLabels const& collisions,
                             aod::TrackAssoc const& trackIndices,
                             TracksWithSelAndPidMc const& tracks,
                             aod::McParticles const& mcParticles,
                             aod::BCsWithTimestamps const&)
  {
    fillTrainingSample<true>(collisions, trackIndices, tracks, mcParticles);
  }
  PROCESS_SWITCH(HfTrackSelectorForTraining, processMcWithCentFT0C, "Produce the training sample from MC, with FT0C centrality as feature", false);

  void processNoMc(soa::Join<aod::Collisions, aod::HfSelCollision> const&)
  {
  }
  PROCESS_SWITCH(HfTrackSelectorForTraining, processNoMc, "Do not produce the training sample", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  WorkflowSpec workflow{};
  workflow.push_back(adaptAnalysisTask<HfTrackSelectorTagSelCollisions>(cfgc));
  workflow.push_back(adaptAnalysisTask<HfTrackSelectorTagSelTracks>(cfgc));
  workflow.push_back(adaptAnalysisTask<HfMlBasedTrackSelector>(cfgc));
  workflow.push_back(adaptAnalysisTask<HfTrackSelectorForTraining>(cfgc));
  return workflow;
}
