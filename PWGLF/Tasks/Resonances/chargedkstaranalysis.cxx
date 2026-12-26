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

/// \file chargedkstaranalysis.cxx
/// \brief Reconstruction of track-track decay resonance candidates
///
///
///
/// \author Navneet Kumar <navneet.kumar@cern.ch>, Protay

#include "PWGLF/DataModel/LFStrangenessTables.h"
#include "PWGLF/DataModel/mcCentrality.h"
#include "PWGLF/Utils/collisionCuts.h"
#include "PWGLF/Utils/inelGt.h"

#include "Common/CCDB/RCTSelectionFlags.h"
#include "Common/Core/RecoDecay.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CCDB/CcdbApi.h>
#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/ASoAHelpers.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/BinningPolicy.h>
#include <Framework/Configurable.h>
#include <Framework/GroupedCombinations.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <Math/GenVector/Boost.h>
#include <Math/Vector3Dfwd.h>
#include <Math/Vector4D.h> // IWYU pragma: keep (do not replace with Math/Vector4Dfwd.h)
#include <Math/Vector4Dfwd.h>
#include <TF1.h>
#include <THn.h>
#include <TPDGCode.h> // FIXME
#include <TRandom3.h>

#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::soa;
using namespace o2::constants::physics;
using namespace o2::aod::rctsel;

struct Chargedkstaranalysis {

  enum CentralityEstimator : int {
    FT0C = 1,
    FT0M = 2
  };
  enum EvtStep {
    kAll = 0,
    kZvtx,
    kINELgt0,
    kAssocReco,
    kNSteps
  };
  enum CollisionSystem : int {
    OO = 1,
    pp = 2
  };

  const int nSteps = static_cast<int>(EvtStep::kNSteps);

  SliceCache cache;
  Preslice<aod::Tracks> perCollision = aod::track::collisionId;
  Preslice<aod::McParticles> perMCCollision = o2::aod::mcparticle::mcCollisionId;
  bool currentIsGen = false;
  bool mcClosure = false;
  bool sigLossDen = false;
  struct : ConfigurableGroup {
    ConfigurableAxis cfgvtxbins{"cfgvtxbins", {VARIABLE_WIDTH, -10.0f, -8.f, -6.f, -4.f, -2.f, 0.f, 2.f, 4.f, 6.f, 8.f, 10.f}, "Mixing bins - z-vertex"};
    ConfigurableAxis cfgmultbins{"cfgmultbins", {VARIABLE_WIDTH, 0., 1., 5., 10., 30., 50., 70., 100., 110.}, "Mixing bins - multiplicity"};
    ConfigurableAxis cfgBinsPt{"cfgBinsPt", {VARIABLE_WIDTH, 0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 2.1, 2.2, 2.3, 2.4, 2.5, 2.6, 2.7, 2.8, 2.9, 3.0, 3.1, 3.2, 3.3, 3.4, 3.5, 3.6, 3.7, 3.8, 3.9, 4.0, 4.1, 4.2, 4.3, 4.4, 4.5, 4.6, 4.7, 4.8, 4.9, 5.0, 5.1, 5.2, 5.3, 5.4, 5.5, 5.6, 5.7, 5.8, 5.9, 6.0, 6.1, 6.2, 6.3, 6.4, 6.5, 6.6, 6.7, 6.8, 6.9, 7.0, 7.1, 7.2, 7.3, 7.4, 7.5, 7.6, 7.7, 7.8, 7.9, 8.0, 8.1, 8.2, 8.3, 8.4, 8.5, 8.6, 8.7, 8.8, 8.9, 9.0, 9.1, 9.2, 9.3, 9.4, 9.5, 9.6, 9.7, 9.8, 9.9, 10.0, 10.1, 10.2, 10.3, 10.4, 10.5, 10.6, 10.7, 10.8, 10.9, 11.0, 11.1, 11.2, 11.3, 11.4, 11.5, 11.6, 11.7, 11.8, 11.9, 12.0, 12.1, 12.2, 12.3, 12.4, 12.5, 12.6, 12.7, 12.8, 12.9, 13.0, 13.1, 13.2, 13.3, 13.4, 13.5, 13.6, 13.7, 13.8, 13.9, 14.0, 14.1, 14.2, 14.3, 14.4, 14.5, 14.6, 14.7, 14.8, 14.9, 15.0}, "Binning of the pT axis"};
    ConfigurableAxis cfgBinsPtQA{"cfgBinsPtQA", {VARIABLE_WIDTH, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.2, 3.4, 3.6, 3.8, 4.0, 4.2, 4.4, 4.6, 4.8, 5.0, 5.2, 5.4, 5.6, 5.8, 6.0, 6.2, 6.4, 6.6, 6.8, 7.0, 7.2, 7.4, 7.6, 7.8, 8.0, 8.2, 8.4, 8.6, 8.8, 9.0, 9.2, 9.4, 9.6, 9.8, 10.0}, "Binning of the pT axis"};
    ConfigurableAxis cfgBinsCent{"cfgBinsCent", {VARIABLE_WIDTH, 0.0, 1.0, 5.0, 10.0, 20.0, 30.0, 40.0, 50.0, 60.0, 70.0, 80.0, 90.0, 100.0, 110.0}, "Binning of the centrality axis"};
    ConfigurableAxis cfgBinsVtxZ{"cfgBinsVtxZ", {VARIABLE_WIDTH, -10.0, -9.0, -8.0, -7.0, -6.0, -5.0, -4.0, -3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0}, "Binning of the z-vertex axis"};

    ConfigurableAxis configThnAxisPOL{"configThnAxisPOL", {20, -1.0, 1.0}, "Costheta axis"};
    ConfigurableAxis configThnAxisPhi{"configThnAxisPhi", {70, 0.0f, 7.0f}, "Phi axis"}; // 0 to 2pi

  } axisCfgs;

  struct : ConfigurableGroup {

    Configurable<bool> qAOptimisation{"qAOptimisation", false, "QA for optimisation with multiple THnSparse Axes"};
    // output THnSparses
    Configurable<bool> activateHelicityFrame{"activateHelicityFrame", true, "Activate the THnSparse with cosThStar w.r.t. helicity axis"};
    Configurable<bool> activateCollinsSoperFrame{"activateCollinsSoperFrame", false, "Activate the THnSparse with cosThStar w.r.t. Collins soper axis"};
    Configurable<bool> activateProductionFrame{"activateProductionFrame", false, "Activate the THnSparse with cosThStar w.r.t. production axis"};
    Configurable<bool> activateBeamAxisFrame{"activateBeamAxisFrame", false, "Activate the THnSparse with cosThStar w.r.t. beam axis (Gottified jackson frame)"};
    Configurable<bool> activateRandomFrame{"activateRandomFrame", false, "Activate the THnSparse with cosThStar w.r.t. random axis"};
    Configurable<int> cRotations{"cRotations", 4, "Number of random rotations in the rotational background"};
    Configurable<bool> cCosWithKShot{"cCosWithKShot", true, "Measure the angle with Kshort in Charged Kstar frame of reference"};
    // Other cuts on Ks
    Configurable<int> rotationalCut{"rotationalCut", 6, "Cut value (Rotation angle pi - pi/cut and pi + pi/cut)"};

    // for Kinematics checks
    Configurable<bool> genKinematicsChecks{"genKinematicsChecks", false, "Activate the Kinematics cuts on the gen MC"};

    // fixed variables
    float rapidityMotherData = 0.5; // Rapidity Cut
    float beamEnergy = 13600.0;
    float beamEnergyOo = 5360.0;
    int noOfDaughters = 2;
  } helicityCfgs;

  Configurable<bool> cfgTruthUseInelGt0{"cfgTruthUseInelGt0", true, "Truth denominator: require INEL>0"};
  Configurable<bool> cfgTruthIncludeZvtx{"cfgTruthIncludeZvtx", true, "Truth denominator: also require |vtxz|<cfgEvtZvtx"};
  Configurable<int> cfgRndSeed{"cfgRndSeed", 0, "Seed for the random axis and rotations (0 = unique seed per job)"};

  using EventCandidates = soa::Join<aod::Collisions, aod::EvSels, aod::FT0Mults, aod::FV0Mults, aod::TPCMults, aod::CentFV0As, aod::CentFT0Ms, aod::CentFT0Cs, aod::CentFT0As, aod::Mults>;
  //  using EventCandidates = soa::Join<aod::Collisions, aod::EvSels, aod::FT0Mults, aod::FV0Mults, aod::TPCMults, aod::Mults>;
  //  using TrackCandidates = soa::Join<aod::FullTracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection, aod::TrackSelectionExtension, aod::pidTPCPi, aod::pidTP     CKa, aod::pidTPCPr, aod::pidTOFPi, aod::pidTOFKa, aod::pidTOFPr>;
  //    using TrackCandidates = soa::Join<aod::FullTracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection, aod::TrackSelectionExtension, aod::pidTPCFullPi, aod::pidTOFFullPi>;
  using TrackCandidates = soa::Join<aod::FullTracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection, aod::TrackSelectionExtension, aod::pidTPCPi, aod::pidTPCKa, aod::pidTPCPr, aod::pidTOFPi, aod::pidTOFKa, aod::pidTOFPr>;
  using V0Candidates = aod::V0Datas;

  // for MC reco
  using MCEventCandidates = soa::Join<EventCandidates, aod::McCollisionLabels>;
  using MCTrackCandidates = soa::Join<TrackCandidates, aod::McTrackLabels>;
  using MCV0Candidates = soa::Join<V0Candidates, aod::McV0Labels>;
  // for MC truth
  using MCTrueEventCandidates = aod::McCollisions;
  using MCTrueTrackCandidates = aod::McParticles;

  using LorentzVectorSetXYZM = ROOT::Math::LorentzVector<ROOT::Math::PxPyPzM4D<float>>;

  HistogramRegistry histosMc{"histosMc", {}, OutputObjHandlingPolicy::AnalysisObject, true, true};
  HistogramRegistry histos{"histos", {}, OutputObjHandlingPolicy::AnalysisObject};
  HistogramRegistry hChaKstar{"hChaKstar", {}, OutputObjHandlingPolicy::AnalysisObject, true, true};

  // Event Mixing
  Configurable<int> nEvtMixing{"nEvtMixing", 5, "Number of events to mix"};

  Service<o2::ccdb::BasicCCDBManager> ccdb{};
  Service<o2::framework::O2DatabasePDG> pdg{};
  o2::ccdb::CcdbApi ccdbApi;

  Configurable<std::string> cfgURL{"cfgURL", "http://alice-ccdb.cern.ch", "Address of the CCDB to browse"};
  // Configurable<int64_t> nolaterthan{"ccdb-no-later-than", std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count(), "Latest acceptable timestamp of creation for the object"};

  Configurable<float> cfgCutEta{"cfgCutEta", 0.8f, "Eta range for tracks"};

  Configurable<int> trackSelection{"trackSelection", 0, "Track selection: 0 -> No Cut, 1 -> kGlobalTrack, 2 -> kGlobalTrackWoPtEta, 3 -> kGlobalTrackWoDCA, 4 -> kQ     ualityTracks, 5 -> kInAcceptanceTracks"};
  //
  //  Filter trackFilter = (trackSelection.node() == 0) || // from tpcSkimsTableCreator
  //                       ((trackSelection.node() == 1) && requireGlobalTrackInFilter()) ||
  //                       ((trackSelection.node() == 2) && requireGlobalTrackWoPtEtaInFilter()) ||
  //                       ((trackSelection.node() == 3) && requireGlobalTrackWoDCAInFilter()) ||
  //                       ((trackSelection.node() == 4) && requireQualityTracksInFilter()) ||
  //                       ((trackSelection.node() == 5) && requireTrackCutInFilter(TrackSelectionFlags::kInAcceptanceTracks));
  // Filter trackEtaFilter = nabs(aod::track::eta) < cfgCutEta; // Eta cut
  //
  // Configurables
  Configurable<int> cNbinsDiv{"cNbinsDiv", 1, "Integer to divide the number of bins"};

  struct RCTCut : ConfigurableGroup {
    Configurable<bool> requireRCTFlagChecker{"requireRCTFlagChecker", false, "Check event quality in run condition table"};
    Configurable<std::string> cfgEvtRCTFlagCheckerLabel{"cfgEvtRCTFlagCheckerLabel", "CBT_hadronPID", "Evt sel: RCT flag checker label"};
    Configurable<bool> cfgEvtRCTFlagCheckerZDCCheck{"cfgEvtRCTFlagCheckerZDCCheck", false, "Evt sel: RCT flag checker ZDC check"};
    Configurable<bool> cfgEvtRCTFlagCheckerLimitAcceptAsBad{"cfgEvtRCTFlagCheckerLimitAcceptAsBad", true, "Evt sel: RCT flag checker treat Limited Acceptance As Bad"};

    RCTFlagsChecker rctChecker;
  };

  RCTCut rctCut;

  /// Event cuts
  o2::analysis::CollisonCuts colCuts;
  struct : ConfigurableGroup {
    Configurable<bool> confIsMix{"confIsMix", false, "Evt Mixing Bkg otherwise Rot Bkg"};
    Configurable<float> confEvtZvtx{"confEvtZvtx", 10.f, "Evt sel: Max. z-Vertex (cm)"};
    Configurable<int> confEvtOccupancyInTimeRangeMax{"confEvtOccupancyInTimeRangeMax", -1, "Evt sel: maximum track occupancy"};
    Configurable<int> confEvtOccupancyInTimeRangeMin{"confEvtOccupancyInTimeRangeMin", -1, "Evt sel: minimum track occupancy"};
    Configurable<bool> confEvtTriggerCheck{"confEvtTriggerCheck", false, "Evt sel: check for trigger"};
    Configurable<bool> confEvtOfflineCheck{"confEvtOfflineCheck", true, "Evt sel: check for offline selection"};
    Configurable<bool> confEvtTriggerTVXSel{"confEvtTriggerTVXSel", false, "Evt sel: triggerTVX selection (MB)"};
    Configurable<bool> confEvtTFBorderCut{"confEvtTFBorderCut", false, "Evt sel: apply TF border cut"};
    Configurable<bool> confEvtUseITSTPCvertex{"confEvtUseITSTPCvertex", false, "Evt sel: use at lease on ITS-TPC track for vertexing"};
    Configurable<bool> confEvtZvertexTimedifference{"confEvtZvertexTimedifference", true, "Evt sel: apply Z-vertex time difference"};
    Configurable<bool> confEvtPileupRejection{"confEvtPileupRejection", true, "Evt sel: apply pileup rejection"};
    Configurable<bool> confEvtNoITSROBorderCut{"confEvtNoITSROBorderCut", false, "Evt sel: apply NoITSRO border cut"};
    Configurable<bool> confincludeCentralityMC{"confincludeCentralityMC", false, "Include centrality in MC"};
    Configurable<bool> confEvtCollInTimeRangeStandard{"confEvtCollInTimeRangeStandard", true, "Evt sel: apply NoCollInTimeRangeStandard"};
    Configurable<bool> confEvtCollInTimeRangeNarrow{"confEvtCollInTimeRangeNarrow", false, "Evt sel: apply NoCollInTimeRangeNarrow"};

    Configurable<bool> confEvtCollInTimeRangeStrict{"confEvtCollInTimeRangeStrict", false, "Evt sel: apply NoCollInTimeRangeStrict"};
    Configurable<bool> confEvtNoCollInRofStandard{"confEvtNoCollInRofStandard", false, "Evt sel: apply NoCollInRofStandard"};
    Configurable<bool> confEvtNoCollInRofStrict{"confEvtNoCollInRofStrict", false, "Evt sel: apply NoCollInRofStrict"};
    Configurable<bool> confEvtNoHighMultCollInPrevRof{"confEvtNoHighMultCollInPrevRof", false, "Evt sel: apply NoHighMultCollInPrevRof"};
    Configurable<bool> confEvtGoodITSLayersAll{"confEvtGoodITSLayersAll", false, "Evt sel: require all good ITS layers"};
    Configurable<bool> confEvtGoodITSLayer3{"confEvtGoodITSLayer3", false, "Evt sel: require good ITS layer 3"};
    Configurable<bool> confEvtGoodITSLayer0123{"confEvtGoodITSLayer0123", false, "Evt sel: require good ITS layers 0–3"};
    Configurable<bool> confEvtVertexTRDmatched{"confEvtVertexTRDmatched", false, "Evt sel: require TRD-matched vertex"};
    Configurable<bool> confEvtBBT0A{"confEvtBBT0A", false, "Evt sel: apply BBT0A cut"};
    Configurable<bool> confEvtBBT0C{"confEvtBBT0C", false, "Evt sel: apply BBT0C cut"};

    Configurable<float> cfgEventCentralityMin{"cfgEventCentralityMin", 0.0f, "Event sel: minimum centrality"};
    Configurable<float> cfgEventCentralityMax{"cfgEventCentralityMax", 100.0f, "Event sel: maximum centrality"};
    Configurable<int> cfgCentEst{"cfgCentEst", static_cast<int>(CentralityEstimator::FT0C), "Centrality estimator: 1=FT0C, 2=FT0M"};
    Configurable<int> cfgColSyst{"cfgColSyst", static_cast<int>(CollisionSystem::pp), "Collision system: 1=OO, 2=pp"};

  } eventCutCfgs;

  // MC configurables
  struct : ConfigurableGroup {
    Configurable<bool> doBkgMc{"doBkgMc", false, "Apply rotation in MC"};
    Configurable<bool> doMcClosure{"doMcClosure", true, "Do MC Closure Study in MC"};
  } mcCfgs;

  /// Track selections
  //
  struct : ConfigurableGroup {
    Configurable<float> cMinPtcut{"cMinPtcut", 0.15, "Track minium pt cut"};
    Configurable<float> cMaxEtacut{"cMaxEtacut", 0.8, "Track maximum eta cut"};
    // DCAr to PV
    Configurable<float> cMaxbDCArToPVcut{"cMaxbDCArToPVcut", 0.1, "Track DCAr cut to PV Maximum"};
    // DCAz to PV
    Configurable<float> cMaxbDCAzToPVcut{"cMaxbDCAzToPVcut", 0.1, "Track DCAz cut to PV Maximum"};

    // Track selections
    Configurable<bool> cfgPrimaryTrack{"cfgPrimaryTrack", true, "Primary track selection"};                    // kGoldenChi2 | kDCAxy | kDCAz
    Configurable<bool> cfgGlobalWoDCATrack{"cfgGlobalWoDCATrack", true, "Global track selection without DCA"}; // kQualityTracks (kTrackType | kTPCNCls | kTPCCrossedRows | kTPCCrossedRowsOverNCls | kTPCChi2NDF | kTPCRefit | kITSNCls | kITSChi2NDF | kITSRefit | kITSHits) | kInAcceptanceTracks (kPtRange | kEtaRange)
    Configurable<bool> cfgGlobalTrack{"cfgGlobalTrack", false, "Global track selection"};                      // kGoldenChi2 | kDCAxy | kDCAz
    Configurable<bool> cfgPVContributor{"cfgPVContributor", false, "PV contributor track selection"};          // PV Contriuibutor

    Configurable<int> cfgITScluster{"cfgITScluster", 0, "Number of ITS cluster"};
    Configurable<int> cfgTPCcluster{"cfgTPCcluster", 0, "Number of TPC cluster"};
    Configurable<float> cfgRatioTPCRowsOverFindableCls{"cfgRatioTPCRowsOverFindableCls", 0.0f, "TPC Crossed Rows to Findable Clusters"};
    Configurable<float> cfgITSChi2NCl{"cfgITSChi2NCl", 999.0, "ITS Chi2/NCl"};
    Configurable<float> cfgTPCChi2NCl{"cfgTPCChi2NCl", 999.0, "TPC Chi2/NCl"};
    Configurable<bool> cfgUseTPCRefit{"cfgUseTPCRefit", false, "Require TPC Refit"};
    Configurable<bool> cfgUseITSRefit{"cfgUseITSRefit", false, "Require ITS Refit"};
    Configurable<bool> cfgHasITS{"cfgHasITS", false, "Require ITS"};
    Configurable<bool> cfgHasTPC{"cfgHasTPC", false, "Require TPC"};
    Configurable<bool> cfgHasTOF{"cfgHasTOF", false, "Require TOF"};
    Configurable<bool> cfgpTdepDCAxyCut{"cfgpTdepDCAxyCut", true, "pT-dependent DCAxy cut"};
    Configurable<bool> cfgpTdepDCAzCut{"cfgpTdepDCAzCut", false, "pT-dependent DCAz cut"};
    Configurable<float> cfgMaxbDCArToPVcut{"cfgMaxbDCArToPVcut", 0.1, "Track DCAr cut to PV Maximum"};
    Configurable<float> cfgMaxbDCAzToPVcut{"cfgMaxbDCAzToPVcut", 0.1, "Track DCAz cut to PV Maximum"};
  } trackCutCfgs;

  struct : ConfigurableGroup {

    /// PID Selections, pion
    Configurable<bool> cfgTPConly{"cfgTPConly", false, "Use only TPC for PID"};                                     // bool
    Configurable<float> cfgMaxTPCnSigmaPion{"cfgMaxTPCnSigmaPion", 3.0, "TPC nSigma cut for Pion"};                 // TPC
    Configurable<float> cfgMaxTOFnSigmaPion{"cfgMaxTOFnSigmaPion", 3.0, "TOF nSigma cut for Pion"};                 // TOF
    Configurable<float> cfgNsigmaCutCombinedPion{"cfgNsigmaCutCombinedPion", -999, "Combined nSigma cut for Pion"}; // Combined
    Configurable<bool> cfgTOFVeto{"cfgTOFVeto", false, "TOF Veto, if false, TOF is nessessary for PID selection"};  // TOF Veto
    Configurable<float> cfgTOFMinPt{"cfgTOFMinPt", 0.6, "Minimum TOF pT cut for Pion"};                             // TOF pT cut
    Configurable<float> shiftInNsigmaTOFKa{"shiftInNsigmaTOFKa", 0.0, "Shift in Nsigma for kaons in TOF"};
    Configurable<float> shiftInNsigmaTOFPi{"shiftInNsigmaTOFPi", 0.0, "Shift in Nsigma for pions in TOF"};
    Configurable<bool> cfgApplyTOFShiftMC{"cfgApplyTOFShiftMC", false, "Apply shiftInNsigmaTOFPi to TOF nSigma(pi) in MC (run-period specific)"};
    Configurable<float> cfgMaxTPCnSigmaK0sDau{"cfgMaxTPCnSigmaK0sDau", 5.0, "TPC nSigma cut for K0s daughter pions (loose, TPC only)"};
  } pidCutCfgs;

  struct : ConfigurableGroup {

    // Secondary Selection
    Configurable<bool> cfgByPassDauPIDSelection{"cfgByPassDauPIDSelection", true, "Bypass Daughters PID selection"};
    Configurable<float> cSecondaryDauDCAMax{"cSecondaryDauDCAMax", 1., "Maximum DCA Secondary daughters to PV"};
    Configurable<float> cSecondaryDauPosDCAtoPVMin{"cSecondaryDauPosDCAtoPVMin", 0.0, "Minimum DCA Secondary positive daughters to PV"};
    Configurable<float> cSecondaryDauNegDCAtoPVMin{"cSecondaryDauNegDCAtoPVMin", 0.0, "Minimum DCA Secondary negative daughters to PV"};

    Configurable<float> cSecondaryPtMin{"cSecondaryPtMin", 0.f, "Minimum transverse momentum of Secondary"};
    Configurable<float> cSecondaryRapidityMax{"cSecondaryRapidityMax", 0.5, "Maximum rapidity of Secondary"};
    Configurable<float> cSecondaryRadiusMin{"cSecondaryRadiusMin", 0, "Minimum transverse radius of Secondary"};
    Configurable<float> cSecondaryRadiusMax{"cSecondaryRadiusMax", 999.9, "Maximum transverse radius of Secondary"};
    Configurable<float> cSecondaryCosPAMin{"cSecondaryCosPAMin", 0.995, "Mininum cosine pointing angle of Secondary"};
    Configurable<float> cSecondaryDCAtoPVMax{"cSecondaryDCAtoPVMax", 0.3, "Maximum DCA Secondary to PV"};
    Configurable<float> cSecondaryProperLifetimeMax{"cSecondaryProperLifetimeMax", 20, "Maximum Secondary Lifetime"};
    Configurable<float> cSecondaryMassWindow{"cSecondaryMassWindow", 0.075, "Secondary inv mass selciton window"};
    Configurable<float> cfgSecondaryparamArmenterosCut{"cfgSecondaryparamArmenterosCut", 0.2, "parameter for Armenteros Cut"};
    Configurable<bool> cfgSecondaryCrossMassHypothesisCut{"cfgSecondaryCrossMassHypothesisCut", false, "Apply cut based on the lambda mass hypothesis"};
    Configurable<float> cfgSecondaryCrossMassCutWindow{"cfgSecondaryCrossMassCutWindow", 0.05, "Secondary inv mass selection window with (anti)lambda hypothesis"};

  } secondaryCutsCfgs;

  // K* selection
  struct : ConfigurableGroup {
    Configurable<float> cKstarMaxRap{"cKstarMaxRap", 0.5, "Kstar maximum rapidity"};
    Configurable<float> cKstarMinRap{"cKstarMinRap", -0.5, "Kstar minimum rapidity"};
    Configurable<bool> cGenPrim{"cGenPrim", true, "Kstar generated primary"};
    Configurable<bool> cRecoPrim{"cRecoPrim", false, "Kstar reconstructed primary"};
  } kstarCutCfgs;

  Configurable<bool> isQaRequired{"isQaRequired", false, "Fill QA plots"};
  float centrality = 0.f;

  // PDG code
  int kPDGK0s = kK0Short;
  int kKstarPlus = static_cast<int>(o2::constants::physics::Pdg::kKPlusStar892);
  // int kPiPlus = kPiPlus;
  int kPDGK0 = kK0;
  // Variable declaration

  ROOT::Math::PxPyPzEVector beam1{0.0, 0.0, 0.0, 0.0};
  ROOT::Math::PxPyPzEVector beam2{0.0, 0.0, 0.0, 0.0};
  double fMaxPosPV = 1e-2;
  TRandom3 rndGen; // random axis and rotation angles
  void init(o2::framework::InitContext&)
  {
    centrality = -999;

    colCuts.setCuts(eventCutCfgs.confEvtZvtx, eventCutCfgs.confEvtTriggerCheck, eventCutCfgs.confEvtOfflineCheck, /*checkRun3*/ true, eventCutCfgs.confEvtTriggerTVXSel, eventCutCfgs.confEvtOccupancyInTimeRangeMax, eventCutCfgs.confEvtOccupancyInTimeRangeMin);
    colCuts.init(&histos);
    colCuts.setTriggerTVX(eventCutCfgs.confEvtTriggerTVXSel);
    colCuts.setApplyTFBorderCut(eventCutCfgs.confEvtTFBorderCut);
    colCuts.setApplyNoITSROBorderCut(eventCutCfgs.confEvtNoITSROBorderCut);
    colCuts.setApplyITSTPCvertex(eventCutCfgs.confEvtUseITSTPCvertex);
    colCuts.setApplyZvertexTimedifference(eventCutCfgs.confEvtZvertexTimedifference);
    colCuts.setApplyPileupRejection(eventCutCfgs.confEvtPileupRejection);
    colCuts.setApplyCollInTimeRangeStandard(eventCutCfgs.confEvtCollInTimeRangeStandard);
    colCuts.setApplyCollInTimeRangeNarrow(eventCutCfgs.confEvtCollInTimeRangeNarrow);
    colCuts.setApplyCollInTimeRangeStrict(eventCutCfgs.confEvtCollInTimeRangeStrict);
    colCuts.setApplyCollInRofStandard(eventCutCfgs.confEvtNoCollInRofStandard);
    colCuts.setApplyCollInRofStrict(eventCutCfgs.confEvtNoCollInRofStrict);
    colCuts.setApplyHighMultCollInPrevRof(eventCutCfgs.confEvtNoHighMultCollInPrevRof);
    colCuts.setApplyGoodITSLayersAll(eventCutCfgs.confEvtGoodITSLayersAll);
    colCuts.setApplyGoodITSLayer3(eventCutCfgs.confEvtGoodITSLayer3);
    colCuts.setApplyGoodITSLayer0123(eventCutCfgs.confEvtGoodITSLayer0123);
    colCuts.setApplyVertexTRDmatched(eventCutCfgs.confEvtVertexTRDmatched);
    colCuts.setApplyBBT0A(eventCutCfgs.confEvtBBT0A);
    colCuts.setApplyBBT0C(eventCutCfgs.confEvtBBT0C);

    rctCut.rctChecker.init(rctCut.cfgEvtRCTFlagCheckerLabel, rctCut.cfgEvtRCTFlagCheckerZDCCheck, rctCut.cfgEvtRCTFlagCheckerLimitAcceptAsBad);
    rndGen.SetSeed(cfgRndSeed);

    AxisSpec centAxis = {axisCfgs.cfgBinsCent, "T0M (%)"};
    AxisSpec vtxzAxis = {axisCfgs.cfgBinsVtxZ, "Z Vertex (cm)"};
    AxisSpec ptAxis = {axisCfgs.cfgBinsPt, "#it{p}_{T} (GeV/#it{c})"};
    AxisSpec ptAxisQA = {axisCfgs.cfgBinsPtQA, "#it{p}_{T} (GeV/#it{c})"};
    AxisSpec radiusAxis = {50, 0, 5, "Radius (cm)"};
    AxisSpec cpaAxis = {50, 0.95, 1.0, "CPA"};
    AxisSpec tauAxis = {250, 0, 25, "Lifetime (cm)"};
    AxisSpec dcaAxis = {200, 0, 2, "DCA (cm)"};
    AxisSpec dcaxyAxis = {200, 0, 2, "DCA_{#it{xy}} (cm)"};
    AxisSpec dcazAxis = {200, 0, 2, "DCA_{#it{z}} (cm)"};
    AxisSpec yAxis = {100, -1, 1, "Rapidity"};
    AxisSpec invMassAxisK0s = {800 / cNbinsDiv, 0.46, 0.54, "Invariant Mass (GeV/#it{c}^2)"};  // K0s ~497.611
    AxisSpec invMassAxisReso = {900 / cNbinsDiv, 0.5f, 1.4f, "Invariant Mass (GeV/#it{c}^2)"}; // chK(892) ~892
    AxisSpec invMassAxisScan = {150, 0, 1.5, "Invariant Mass (GeV/#it{c}^2)"};                 // For selection
    AxisSpec pidQAAxis = {130, -6.5, 6.5};
    AxisSpec dataTypeAxis = {9, 0, 9, "Histogram types"};
    AxisSpec mcTypeAxis = {4, 0, 4, "Histogram types"};
    AxisSpec thnAxisPOL{axisCfgs.configThnAxisPOL, "Configurabel theta axis"};
    AxisSpec thnAxisPhi = {axisCfgs.configThnAxisPhi, "Configurabel phi axis"}; // 0 to 2pi
    // THnSparse
    AxisSpec mcLabelAxis = {5, -0.5, 4.5, "MC Label"};
    if (!doprocessMC) {
      histos.add("hEvtSelInfo", "hEvtSelInfo", kTH1F, {{5, 0, 5.0}});
      auto hCutFlow = histos.get<TH1>(HIST("hEvtSelInfo"));
      hCutFlow->GetXaxis()->SetBinLabel(1, "All Events");
      hCutFlow->GetXaxis()->SetBinLabel(2, "coll cuts");
      hCutFlow->GetXaxis()->SetBinLabel(3, "rctChecker");
      hCutFlow->GetXaxis()->SetBinLabel(4, "Multiplicity");
      hCutFlow->GetXaxis()->SetBinLabel(5, "IsINELgt0");
      if (isQaRequired) {
        constexpr int KNTrackCuts = 22;

        histos.add("QA/hTrackCutFlow", "Track cut flow", kTH1D, {{KNTrackCuts, 0.5, KNTrackCuts + 0.5}});

        auto hTrackCutFlow = histos.get<TH1>(HIST("QA/hTrackCutFlow"));

        int bin = 1;
        hTrackCutFlow->GetXaxis()->SetBinLabel(bin++, "All tracks");
        hTrackCutFlow->GetXaxis()->SetBinLabel(bin++, "pT min");
        hTrackCutFlow->GetXaxis()->SetBinLabel(bin++, "|eta| max");
        hTrackCutFlow->GetXaxis()->SetBinLabel(bin++, "ITS clusters");
        hTrackCutFlow->GetXaxis()->SetBinLabel(bin++, "TPC clusters");
        hTrackCutFlow->GetXaxis()->SetBinLabel(bin++, "TPC crossed rows ratio");
        hTrackCutFlow->GetXaxis()->SetBinLabel(bin++, "ITS chi2/Ncl");
        hTrackCutFlow->GetXaxis()->SetBinLabel(bin++, "TPC chi2/Ncl");
        hTrackCutFlow->GetXaxis()->SetBinLabel(bin++, "Has ITS");
        hTrackCutFlow->GetXaxis()->SetBinLabel(bin++, "Has TPC");
        hTrackCutFlow->GetXaxis()->SetBinLabel(bin++, "Has TOF");
        hTrackCutFlow->GetXaxis()->SetBinLabel(bin++, "ITS refit");
        hTrackCutFlow->GetXaxis()->SetBinLabel(bin++, "TPC refit");
        hTrackCutFlow->GetXaxis()->SetBinLabel(bin++, "PV contributor");
        hTrackCutFlow->GetXaxis()->SetBinLabel(bin++, "Global w/o DCA");
        hTrackCutFlow->GetXaxis()->SetBinLabel(bin++, "Global track");
        hTrackCutFlow->GetXaxis()->SetBinLabel(bin++, "Primary track");
        hTrackCutFlow->GetXaxis()->SetBinLabel(bin++, "DCAxy max");
        hTrackCutFlow->GetXaxis()->SetBinLabel(bin++, "DCAz max");
        hTrackCutFlow->GetXaxis()->SetBinLabel(bin++, "pT-dep DCAxy");
        hTrackCutFlow->GetXaxis()->SetBinLabel(bin++, "pT-dep DCAz");

        constexpr int KnK0sCuts = 14;
        int iK0sbin = 1;
        histos.add("QA/K0sCutCheck", "K0s cut flow", kTH1D, {{KnK0sCuts, 0.5, KnK0sCuts + 0.5}});
        auto hK0sCut = histos.get<TH1>(HIST("QA/K0sCutCheck"));
        hK0sCut->GetXaxis()->SetBinLabel(iK0sbin++, "All PASS");
        hK0sCut->GetXaxis()->SetBinLabel(iK0sbin++, "DauDCA>max");
        hK0sCut->GetXaxis()->SetBinLabel(iK0sbin++, "PosDCAtoPV<min");
        hK0sCut->GetXaxis()->SetBinLabel(iK0sbin++, "NegDCAtoPV<min");
        hK0sCut->GetXaxis()->SetBinLabel(iK0sbin++, "pT<min");
        hK0sCut->GetXaxis()->SetBinLabel(iK0sbin++, "|y|>max");
        hK0sCut->GetXaxis()->SetBinLabel(iK0sbin++, "R<min or R>max");
        hK0sCut->GetXaxis()->SetBinLabel(iK0sbin++, "DCAtoPV>max");
        hK0sCut->GetXaxis()->SetBinLabel(iK0sbin++, "cosPA<min");
        hK0sCut->GetXaxis()->SetBinLabel(iK0sbin++, "ctau>max");
        hK0sCut->GetXaxis()->SetBinLabel(iK0sbin++, "qtarm<a|alpha|");
        hK0sCut->GetXaxis()->SetBinLabel(iK0sbin++, "|M(K0s)-m0|>win");
        hK0sCut->GetXaxis()->SetBinLabel(iK0sbin++, "cross-mass veto");

        histos.add("QA/before/CentDist", "Centrality distribution", {HistType::kTH1D, {centAxis}});
        histos.add("QA/before/CentDist1", "Centrality distribution", HistType::kTH1F, {{110, 0, 110}});
        histos.add("QA/trkbpionTPCPIDME", "TPC PID of bachelor pion candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});

        // Bachelor pion
        histos.add("QA/before/trkbpionDCAxy", "DCAxy distribution of bachelor pion candidates", HistType::kTH1D, {dcaxyAxis});
        histos.add("QA/before/trkbpionDCAz", "DCAz distribution of bachelor pion candidates", HistType::kTH1D, {dcazAxis});
        histos.add("QA/before/trkbpionpT", "pT distribution of bachelor pion candidates", HistType::kTH1D, {ptAxisQA});
        histos.add("QA/before/trkbpionTPCPID", "TPC PID of bachelor pion candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});
        histos.add("QA/before/trkbpionTOFPID", "TOF PID of bachelor pion candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});
        histos.add("QA/before/trkbpionTPCTOFPID", "TPC-TOF PID map of bachelor pion candidates", HistType::kTH2D, {pidQAAxis, pidQAAxis});
        histos.add("QA/after/trkbpionTPCPIDCent", "TPC PID of bachelor pion candidates vs centrality", HistType::kTH3F, {centAxis, ptAxisQA, pidQAAxis});
        histos.add("QA/after/trkbpionTOFPIDCent", "TOF PID of bachelor pion candidates vs centrality", HistType::kTH3F, {centAxis, ptAxisQA, pidQAAxis});
        histos.add("QA/after/trkbpionDCAxy", "DCAxy distribution of bachelor pion candidates", HistType::kTH1D, {dcaxyAxis});
        histos.add("QA/after/trkbpionDCAz", "DCAz distribution of bachelor pion candidates", HistType::kTH1D, {dcazAxis});
        histos.add("QA/after/trkbpionpT", "pT distribution of bachelor pion candidates", HistType::kTH1D, {ptAxisQA});
        histos.add("QA/after/trkbpionTPCPID", "TPC PID of bachelor pion candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});
        histos.add("QA/after/trkbpionTOFPID", "TOF PID of bachelor pion candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});
        histos.add("QA/after/trkbpionTPCTOFPID", "TPC-TOF PID map of bachelor pion candidates", HistType::kTH2D, {pidQAAxis, pidQAAxis});

        // Secondary pion 1
        histos.add("QA/before/trkppionTPCPID", "TPC PID of secondary pion 1 (positive) candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});
        histos.add("QA/before/trkppionTOFPID", "TOF PID of secondary pion 1 (positive) candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});
        histos.add("QA/before/trkppionTPCTOFPID", "TPC-TOF PID map of secondary pion 1 (positive) candidates", HistType::kTH2D, {pidQAAxis, pidQAAxis});
        histos.add("QA/before/trkppionpT", "pT distribution of secondary pion 1 (positive) candidates", HistType::kTH1D, {ptAxisQA});
        histos.add("QA/before/trkppionDCAxy", "DCAxy distribution of secondary pion 1 (positive) candidates", HistType::kTH1D, {dcaxyAxis});
        histos.add("QA/before/trkppionDCAz", "DCAz distribution of secondary pion 1 (positive) candidates", HistType::kTH1D, {dcazAxis});

        histos.add("QA/after/trkppionTPCPID", "TPC PID of secondary pion 1 (positive) candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});
        histos.add("QA/after/trkppionTOFPID", "TOF PID of secondary pion 1 (positive) candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});
        histos.add("QA/after/trkppionTPCTOFPID", "TPC-TOF PID map of secondary pion 1 (positive) candidates", HistType::kTH2D, {pidQAAxis, pidQAAxis});
        histos.add("QA/after/trkppionpT", "pT distribution of secondary pion 1 (positive) candidates", HistType::kTH1D, {ptAxisQA});
        histos.add("QA/after/trkppionDCAxy", "DCAxy distribution of secondary pion 1 (positive) candidates", HistType::kTH1D, {dcaxyAxis});
        histos.add("QA/after/trkppionDCAz", "DCAz distribution of secondary pion 1 (positive) candidates", HistType::kTH1D, {dcazAxis});

        // Secondary pion 2
        histos.add("QA/before/trknpionTPCPID", "TPC PID of secondary pion 2 (negative) candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});
        histos.add("QA/before/trknpionTOFPID", "TOF PID of secondary pion 2 (negative) candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});
        histos.add("QA/before/trknpionTPCTOFPID", "TPC-TOF PID map of secondary pion 2 (negative) candidates", HistType::kTH2D, {pidQAAxis, pidQAAxis});
        histos.add("QA/before/trknpionpT", "pT distribution of secondary pion 2 (negative) candidates", HistType::kTH1D, {ptAxisQA});
        histos.add("QA/before/trknpionDCAxy", "DCAxy distribution of secondary pion 2 (negative) candidates", HistType::kTH1D, {dcaxyAxis});
        histos.add("QA/before/trknpionDCAz", "DCAz distribution of secondary pion 2 (negative) candidates", HistType::kTH1D, {dcazAxis});

        histos.add("QA/after/trknpionTPCPID", "TPC PID of secondary pion 2 (negative) candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});
        histos.add("QA/after/trknpionTOFPID", "TOF PID of secondary pion 2 (negative) candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});
        histos.add("QA/after/trknpionTPCTOFPID", "TPC-TOF PID map of secondary pion 2 (negative) candidates", HistType::kTH2D, {pidQAAxis, pidQAAxis});
        histos.add("QA/after/trknpionpT", "pT distribution of secondary pion 2 (negative) candidates", HistType::kTH1D, {ptAxisQA});
        histos.add("QA/after/trknpionDCAxy", "DCAxy distribution of secondary pion 2 (negative) candidates", HistType::kTH1D, {dcaxyAxis});
        histos.add("QA/after/trknpionDCAz", "DCAz distribution of secondary pion 2 (negative) candidates", HistType::kTH1D, {dcazAxis});

        // K0s
        histos.add("QA/before/hDauDCASecondary", "DCA of daughters of secondary resonance", HistType::kTH1D, {dcaAxis});
        histos.add("QA/before/hDauPosDCAtoPVSecondary", "Pos DCA to PV of daughters secondary resonance", HistType::kTH1D, {dcaAxis});
        histos.add("QA/before/hDauNegDCAtoPVSecondary", "Neg DCA to PV of daughters secondary resonance", HistType::kTH1D, {dcaAxis});
        histos.add("QA/before/hpT_Secondary", "pT distribution of secondary resonance", HistType::kTH1D, {ptAxisQA});
        histos.add("QA/before/hy_Secondary", "Rapidity distribution of secondary resonance", HistType::kTH1D, {yAxis});
        histos.add("QA/before/hRadiusSecondary", "Radius distribution of secondary resonance", HistType::kTH1D, {radiusAxis});
        histos.add("QA/before/hCPASecondary", "Cosine pointing angle distribution of secondary resonance", HistType::kTH1D, {cpaAxis});
        histos.add("QA/before/hDCAtoPVSecondary", "DCA to PV distribution of secondary resonance", HistType::kTH1D, {dcaAxis});
        histos.add("QA/before/hPropTauSecondary", "Proper Lifetime distribution of secondary resonance", HistType::kTH1D, {tauAxis});
        histos.add("QA/before/hInvmassSecondary", "Invariant mass of unlike-sign secondary resonance", HistType::kTH1D, {invMassAxisK0s});
        histos.add("QA/before/hArmSecondary", "Armenteros distribution of secondary resonance", HistType::kTH2D, {AxisSpec{100, -1, 1, "alpha"}, {200, 0, 0.5, "qtArm"}});
        histos.add("QA/after/hDauDCASecondary", "DCA of daughters of secondary resonance", HistType::kTH1D, {dcaAxis});
        histos.add("QA/after/hDauPosDCAtoPVSecondary", "Pos DCA to PV of daughters secondary resonance", HistType::kTH1D, {dcaAxis});
        histos.add("QA/after/hDauNegDCAtoPVSecondary", "Neg DCA to PV of daughters secondary resonance", HistType::kTH1D, {dcaAxis});
        histos.add("QA/after/hpT_Secondary", "pT distribution of secondary resonance", HistType::kTH1D, {ptAxisQA});
        histos.add("QA/after/hy_Secondary", "Rapidity distribution of secondary resonance", HistType::kTH1D, {yAxis});
        histos.add("QA/after/hRadiusSecondary", "Radius distribution of secondary resonance", HistType::kTH1D, {radiusAxis});
        histos.add("QA/after/hCPASecondary", "Cosine pointing angle distribution of secondary resonance", HistType::kTH1D, {cpaAxis});
        histos.add("QA/after/hDCAtoPVSecondary", "DCA to PV distribution of secondary resonance", HistType::kTH1D, {dcaAxis});
        histos.add("QA/after/hPropTauSecondary", "Proper Lifetime distribution of secondary resonance", HistType::kTH1D, {tauAxis});
        histos.add("QA/after/hInvmassSecondary", "Invariant mass of unlike-sign secondary resonance", HistType::kTH1D, {invMassAxisK0s});
        histos.add("QA/after/hArmSecondary", "Armenteros distribution of secondary resonance", HistType::kTH2D, {AxisSpec{100, -1, 1, "alpha"}, {200, 0, 0.5, "qtArm"}});

        // Kstar
        // Invariant mass nSparse
        histos.add("QA/before/KstarRapidity", "Rapidity distribution of chK(892)", HistType::kTH1D, {yAxis});

        // Mass QA (quick check)
        histos.add("QA/before/kstarinvmass", "Invariant mass of unlike-sign chK(892)", HistType::kTH1D, {invMassAxisReso});
        histos.add("QA/before/kstarinvmass_Mix", "Invariant mass of unlike-sign chK(892) from mixed event", HistType::kTH1D, {invMassAxisReso});

        histos.add("QA/after/KstarRapidity", "Rapidity distribution of chK(892)", HistType::kTH1D, {yAxis});
        histos.add("QA/after/kstarinvmass", "Invariant mass of unlike-sign chK(892)", HistType::kTH1D, {invMassAxisReso});
        histos.add("QA/after/kstarinvmass_Mix", "Invariant mass of unlike-sign chK(892) from mixed event", HistType::kTH1D, {invMassAxisReso});
      }
      if (!helicityCfgs.qAOptimisation) {
        hChaKstar.add("h3ChaKstarInvMassDS", "h3ChaKstarInvMassDS", kTHnSparseF, {centAxis, ptAxis, invMassAxisReso, thnAxisPOL}, true);
        hChaKstar.add("h3ChaKstarInvMassRot", "h3ChaKstarInvMassRot", kTHnSparseF, {centAxis, ptAxis, invMassAxisReso, thnAxisPOL}, true);
      }
    }
    // MC
    if (doprocessMC) {
      histos.add("hEvtSelInfoMc", "hEvtSelInfoMc", kTH1F, {{5, 0, 5.0}});
      auto hCutFlowMc = histos.get<TH1>(HIST("hEvtSelInfoMc"));
      if (hCutFlowMc) {
        hCutFlowMc->GetXaxis()->SetBinLabel(1, "All Events");
        hCutFlowMc->GetXaxis()->SetBinLabel(2, "coll cuts");
        hCutFlowMc->GetXaxis()->SetBinLabel(3, "rctChecker");
        hCutFlowMc->GetXaxis()->SetBinLabel(4, "Multiplicity");
        hCutFlowMc->GetXaxis()->SetBinLabel(5, "IsINELgt0");
      }
      if (isQaRequired) {
        histos.add("QA/MC/QACent_woCut", "Centrality without cut", HistType::kTH1F, {centAxis});
        histos.add("QA/MC/QACent_woCentCut", "Centrality without cent cut", HistType::kTH1F, {centAxis});
        histos.add("QA/MC/QACent_wCentCut", "Centrality with cent cut", HistType::kTH1F, {centAxis});
        histos.add("QA/MC/QAvtxz_woCut", "z-vertex without cut", HistType::kTH1F, {vtxzAxis});
        histos.add("QA/MC/QAvtxz_wVtxzCut", "z-vertex with vtxz cut", HistType::kTH1F, {vtxzAxis});

        // MC QA with the same before/after structure as in data
        histos.add("QAMC/before/trkbpionDCAxy", "DCAxy distribution of bachelor pion candidates", HistType::kTH1D, {dcaxyAxis});
        histos.add("QAMC/before/trkbpionDCAz", "DCAz distribution of bachelor pion candidates", HistType::kTH1D, {dcazAxis});
        histos.add("QAMC/before/trkbpionpT", "pT distribution of bachelor pion candidates", HistType::kTH1D, {ptAxisQA});
        histos.add("QAMC/before/trkbpionTPCPID", "TPC PID of bachelor pion candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});
        histos.add("QAMC/before/trkbpionTOFPID", "TOF PID of bachelor pion candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});
        histos.add("QAMC/before/trkbpionTPCTOFPID", "TPC-TOF PID map of bachelor pion candidates", HistType::kTH2D, {pidQAAxis, pidQAAxis});
        histos.add("QAMC/after/trkbpionDCAxy", "DCAxy distribution of bachelor pion candidates", HistType::kTH1D, {dcaxyAxis});
        histos.add("QAMC/after/trkbpionDCAz", "DCAz distribution of bachelor pion candidates", HistType::kTH1D, {dcazAxis});
        histos.add("QAMC/after/trkbpionpT", "pT distribution of bachelor pion candidates", HistType::kTH1D, {ptAxisQA});
        histos.add("QAMC/after/trkbpionTPCPID", "TPC PID of bachelor pion candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});
        histos.add("QAMC/after/trkbpionTOFPID", "TOF PID of bachelor pion candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});
        histos.add("QAMC/after/trkbpionTPCTOFPID", "TPC-TOF PID map of bachelor pion candidates", HistType::kTH2D, {pidQAAxis, pidQAAxis});
        histos.add("QAMC/after/trkbpionTPCPIDCent", "TPC PID of bachelor pion candidates vs centrality", HistType::kTH3F, {centAxis, ptAxisQA, pidQAAxis});
        histos.add("QAMC/after/trkbpionTOFPIDCent", "TOF PID of bachelor pion candidates vs centrality", HistType::kTH3F, {centAxis, ptAxisQA, pidQAAxis});
        histos.add("QAMC/before/trkppionTPCPID", "TPC PID of secondary pion 1 (positive) candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});
        histos.add("QAMC/before/trkppionTOFPID", "TOF PID of secondary pion 1 (positive) candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});
        histos.add("QAMC/before/trkppionTPCTOFPID", "TPC-TOF PID map of secondary pion 1 (positive) candidates", HistType::kTH2D, {pidQAAxis, pidQAAxis});
        histos.add("QAMC/after/trkppionTPCPID", "TPC PID of secondary pion 1 (positive) candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});
        histos.add("QAMC/after/trkppionTOFPID", "TOF PID of secondary pion 1 (positive) candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});
        histos.add("QAMC/after/trkppionTPCTOFPID", "TPC-TOF PID map of secondary pion 1 (positive) candidates", HistType::kTH2D, {pidQAAxis, pidQAAxis});
        histos.add("QAMC/before/trknpionTPCPID", "TPC PID of secondary pion 2 (negative) candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});
        histos.add("QAMC/before/trknpionTOFPID", "TOF PID of secondary pion 2 (negative) candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});
        histos.add("QAMC/before/trknpionTPCTOFPID", "TPC-TOF PID map of secondary pion 2 (negative) candidates", HistType::kTH2D, {pidQAAxis, pidQAAxis});
        histos.add("QAMC/after/trknpionTPCPID", "TPC PID of secondary pion 2 (negative) candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});
        histos.add("QAMC/after/trknpionTOFPID", "TOF PID of secondary pion 2 (negative) candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});
        histos.add("QAMC/after/trknpionTPCTOFPID", "TPC-TOF PID map of secondary pion 2 (negative) candidates", HistType::kTH2D, {pidQAAxis, pidQAAxis});
        histos.add("QAMC/before/hDauDCASecondary", "DCA of daughters of secondary resonance", HistType::kTH1D, {dcaAxis});
        histos.add("QAMC/before/hDauPosDCAtoPVSecondary", "Pos DCA to PV of daughters secondary resonance", HistType::kTH1D, {dcaAxis});
        histos.add("QAMC/before/hDauNegDCAtoPVSecondary", "Neg DCA to PV of daughters secondary resonance", HistType::kTH1D, {dcaAxis});
        histos.add("QAMC/before/hpT_Secondary", "pT distribution of secondary resonance", HistType::kTH1D, {ptAxisQA});
        histos.add("QAMC/before/hy_Secondary", "Rapidity distribution of secondary resonance", HistType::kTH1D, {yAxis});
        histos.add("QAMC/before/hRadiusSecondary", "Radius distribution of secondary resonance", HistType::kTH1D, {radiusAxis});
        histos.add("QAMC/before/hCPASecondary", "Cosine pointing angle distribution of secondary resonance", HistType::kTH1D, {cpaAxis});
        histos.add("QAMC/before/hDCAtoPVSecondary", "DCA to PV distribution of secondary resonance", HistType::kTH1D, {dcaAxis});
        histos.add("QAMC/before/hPropTauSecondary", "Proper Lifetime distribution of secondary resonance", HistType::kTH1D, {tauAxis});
        histos.add("QAMC/before/hInvmassSecondary", "Invariant mass of unlike-sign secondary resonance", HistType::kTH1D, {invMassAxisK0s});
        histos.add("QAMC/before/hArmSecondary", "Armenteros distribution of secondary resonance", HistType::kTH2D, {AxisSpec{100, -1, 1, "alpha"}, {200, 0, 0.5, "qtArm"}});
        histos.add("QAMC/after/hDauDCASecondary", "DCA of daughters of secondary resonance", HistType::kTH1D, {dcaAxis});
        histos.add("QAMC/after/hDauPosDCAtoPVSecondary", "Pos DCA to PV of daughters secondary resonance", HistType::kTH1D, {dcaAxis});
        histos.add("QAMC/after/hDauNegDCAtoPVSecondary", "Neg DCA to PV of daughters secondary resonance", HistType::kTH1D, {dcaAxis});
        histos.add("QAMC/after/hpT_Secondary", "pT distribution of secondary resonance", HistType::kTH1D, {ptAxisQA});
        histos.add("QAMC/after/hy_Secondary", "Rapidity distribution of secondary resonance", HistType::kTH1D, {yAxis});
        histos.add("QAMC/after/hRadiusSecondary", "Radius distribution of secondary resonance", HistType::kTH1D, {radiusAxis});
        histos.add("QAMC/after/hCPASecondary", "Cosine pointing angle distribution of secondary resonance", HistType::kTH1D, {cpaAxis});
        histos.add("QAMC/after/hDCAtoPVSecondary", "DCA to PV distribution of secondary resonance", HistType::kTH1D, {dcaAxis});
        histos.add("QAMC/after/hPropTauSecondary", "Proper Lifetime distribution of secondary resonance", HistType::kTH1D, {tauAxis});
        histos.add("QAMC/after/hInvmassSecondary", "Invariant mass of unlike-sign secondary resonance", HistType::kTH1D, {invMassAxisK0s});
        histos.add("QAMC/after/hArmSecondary", "Armenteros distribution of secondary resonance", HistType::kTH2D, {AxisSpec{100, -1, 1, "alpha"}, {200, 0, 0.5, "qtArm"}});
        histos.add("QAMC/before/KstarRapidity", "Rapidity distribution of chK(892)", HistType::kTH1D, {yAxis});
        histos.add("QAMC/before/kstarinvmass", "Invariant mass of unlike-sign chK(892)", HistType::kTH1D, {invMassAxisReso});
        histos.add("QAMC/after/KstarRapidity", "Rapidity distribution of chK(892)", HistType::kTH1D, {yAxis});
        histos.add("QAMC/after/kstarinvmass", "Invariant mass of unlike-sign chK(892)", HistType::kTH1D, {invMassAxisReso});

        // QAMC/afterPDG: after selection + PDG check (true pi / true K0s / true K*)
        histos.add("QAMC/afterPDG/trkbpionDCAxy", "[after PID + PDG check] DCAxy distribution of bachelor pion candidates", HistType::kTH1D, {dcaxyAxis});
        histos.add("QAMC/afterPDG/trkbpionDCAz", "[after PID + PDG check] DCAz distribution of bachelor pion candidates", HistType::kTH1D, {dcazAxis});
        histos.add("QAMC/afterPDG/trkbpionpT", "[after PID + PDG check] pT distribution of bachelor pion candidates", HistType::kTH1D, {ptAxisQA});
        histos.add("QAMC/afterPDG/trkbpionTPCPID", "[after PID + PDG check] TPC PID of bachelor pion candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});
        histos.add("QAMC/afterPDG/trkbpionTOFPID", "[after PID + PDG check] TOF PID of bachelor pion candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});
        histos.add("QAMC/afterPDG/trkbpionTPCTOFPID", "[after PID + PDG check] TPC-TOF PID map of bachelor pion candidates", HistType::kTH2D, {pidQAAxis, pidQAAxis});
        histos.add("QAMC/afterPDG/trkbpionTPCPIDCent", "[after PID + PDG check] TPC PID of bachelor pion candidates vs centrality", HistType::kTH3F, {centAxis, ptAxisQA, pidQAAxis});
        histos.add("QAMC/afterPDG/trkbpionTOFPIDCent", "[after PID + PDG check] TOF PID of bachelor pion candidates vs centrality", HistType::kTH3F, {centAxis, ptAxisQA, pidQAAxis});
        histos.add("QAMC/afterPDG/trkppionTPCPID", "[after PID + PDG check] TPC PID of secondary pion 1 (positive) candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});
        histos.add("QAMC/afterPDG/trkppionTOFPID", "[after PID + PDG check] TOF PID of secondary pion 1 (positive) candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});
        histos.add("QAMC/afterPDG/trkppionTPCTOFPID", "[after PID + PDG check] TPC-TOF PID map of secondary pion 1 (positive) candidates", HistType::kTH2D, {pidQAAxis, pidQAAxis});
        histos.add("QAMC/afterPDG/trknpionTPCPID", "[after PID + PDG check] TPC PID of secondary pion 2 (negative) candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});
        histos.add("QAMC/afterPDG/trknpionTOFPID", "[after PID + PDG check] TOF PID of secondary pion 2 (negative) candidates", HistType::kTH2D, {ptAxisQA, pidQAAxis});
        histos.add("QAMC/afterPDG/trknpionTPCTOFPID", "[after PID + PDG check] TPC-TOF PID map of secondary pion 2 (negative) candidates", HistType::kTH2D, {pidQAAxis, pidQAAxis});
        histos.add("QAMC/afterPDG/hDauDCASecondary", "[after PID + PDG check] DCA of daughters of secondary resonance", HistType::kTH1D, {dcaAxis});
        histos.add("QAMC/afterPDG/hDauPosDCAtoPVSecondary", "[after PID + PDG check] Pos DCA to PV of daughters secondary resonance", HistType::kTH1D, {dcaAxis});
        histos.add("QAMC/afterPDG/hDauNegDCAtoPVSecondary", "[after PID + PDG check] Neg DCA to PV of daughters secondary resonance", HistType::kTH1D, {dcaAxis});
        histos.add("QAMC/afterPDG/hpT_Secondary", "[after PID + PDG check] pT distribution of secondary resonance", HistType::kTH1D, {ptAxisQA});
        histos.add("QAMC/afterPDG/hy_Secondary", "[after PID + PDG check] Rapidity distribution of secondary resonance", HistType::kTH1D, {yAxis});
        histos.add("QAMC/afterPDG/hRadiusSecondary", "[after PID + PDG check] Radius distribution of secondary resonance", HistType::kTH1D, {radiusAxis});
        histos.add("QAMC/afterPDG/hCPASecondary", "[after PID + PDG check] Cosine pointing angle distribution of secondary resonance", HistType::kTH1D, {cpaAxis});
        histos.add("QAMC/afterPDG/hDCAtoPVSecondary", "[after PID + PDG check] DCA to PV distribution of secondary resonance", HistType::kTH1D, {dcaAxis});
        histos.add("QAMC/afterPDG/hPropTauSecondary", "[after PID + PDG check] Proper Lifetime distribution of secondary resonance", HistType::kTH1D, {tauAxis});
        histos.add("QAMC/afterPDG/hInvmassSecondary", "[after PID + PDG check] Invariant mass of unlike-sign secondary resonance", HistType::kTH1D, {invMassAxisK0s});
        histos.add("QAMC/afterPDG/hArmSecondary", "[after PID + PDG check] Armenteros distribution of secondary resonance", HistType::kTH2D, {AxisSpec{100, -1, 1, "alpha"}, {200, 0, 0.5, "qtArm"}});
        histos.add("QAMC/afterPDG/KstarRapidity", "[after PID + PDG check] Rapidity distribution of chK(892)", HistType::kTH1D, {yAxis});
        histos.add("QAMC/afterPDG/kstarinvmass", "[after PID + PDG check] Invariant mass of unlike-sign chK(892)", HistType::kTH1D, {invMassAxisReso});
      }
      if (!helicityCfgs.qAOptimisation) {
        histosMc.add("h3ChaKstarInvMassDSMcGen", "h3ChaKstarInvMassDSMcGen", kTHnSparseF, {centAxis, ptAxis, invMassAxisReso, thnAxisPOL}, true);
        histosMc.add("h3ChaKstarInvMassDSMcRec", "h3ChaKstarInvMassDSMcRec", kTHnSparseF, {centAxis, ptAxis, invMassAxisReso, thnAxisPOL}, true);
        histosMc.add("h3ChaKstarInvMassDSMcRecClosure", "h3ChaKstarInvMassDSMcRecClosure", kTHnSparseF, {centAxis, ptAxis, invMassAxisReso, thnAxisPOL}, true);
        histosMc.add("sigLoss_den_pri_threeD", "sigLoss_den_pri_threeD", kTHnSparseF, {centAxis, ptAxis, thnAxisPOL}, true);

        if (mcCfgs.doBkgMc) {
          histosMc.add("h3ChaKstarInvMassRotMcRec", "h3ChaKstarInvMassRotMcRec", kTHnSparseF, {centAxis, ptAxis, invMassAxisReso, thnAxisPOL}, true);
          histosMc.add("h3ChaKstarInvMassRotMcRecClosure", "h3ChaKstarInvMassRotMcRecClosure", kTHnSparseF, {centAxis, ptAxis, invMassAxisReso, thnAxisPOL}, true);
        }
      }

      histos.add("EffKstar/genKstar", "Gen Kstar (|y|<0.5)", HistType::kTH2F, {ptAxis, centAxis});
      histos.add("EffKstar/genKstar_pri", "Gen primary Kstar (|y|<0.5)", HistType::kTH2F, {ptAxis, centAxis});

      histos.add("EffKstar/recoKstar", "Kstar Reco matched (final all)", HistType::kTH2F, {ptAxis, centAxis});
      histos.add("MCReco/hInvmass_Kstar_true", "MC-reco truth-tagged chK(892)", HistType::kTHnSparseD, {centAxis, ptAxis, invMassAxisReso});
      histos.add("Correction/sigLoss_den", "Gen Kstar (|y|<0.5) in truth class", HistType::kTH2F, {ptAxis, centAxis});
      histos.add("Correction/sigLoss_den_pri", "Gen primary Kstar (|y|<0.5) in truth class", HistType::kTH2F, {ptAxis, centAxis});
      histos.add("Correction/sigLoss_num", "Gen Kstar (|y|<0.5, selected events) in reco class", HistType::kTH2F, {ptAxis, centAxis});
      histos.add("Correction/sigLoss_num_pri", "Gen primary Kstar (|y|<0.5, selected events) in reco class", HistType::kTH2F, {ptAxis, centAxis});
      histos.add("Correction/EF_den", "Gen events (truth class)", HistType::kTH1F, {centAxis});
      histos.add("Correction/EF_num", "Reco events (selected events)", HistType::kTH1F, {centAxis});
      histos.add("Correction/hNEventsMCTruth", "hNEventsMCTruth", HistType::kTH1F, {AxisSpec{nSteps, 0.5, nSteps + 0.5, ""}});
      auto hstep = histos.get<TH1>(HIST("Correction/hNEventsMCTruth"));
      hstep->GetXaxis()->SetBinLabel(1, "All");
      hstep->GetXaxis()->SetBinLabel(2, "zvtx");
      hstep->GetXaxis()->SetBinLabel(3, "INEL>0");
      hstep->GetXaxis()->SetBinLabel(4, "Assoc with reco coll");
    }
    if (eventCutCfgs.cfgColSyst == static_cast<int>(CollisionSystem::OO)) {
      double selectedBeamMomentum = std::sqrt((helicityCfgs.beamEnergyOo * helicityCfgs.beamEnergyOo / 4.0) - (o2::constants::physics::MassProton * o2::constants::physics::MassProton));
      beam1.SetPxPyPzE(0., 0., -selectedBeamMomentum, helicityCfgs.beamEnergyOo / 2.);
      beam2.SetPxPyPzE(0., 0., selectedBeamMomentum, helicityCfgs.beamEnergyOo / 2.);
    } else {
      double selectedBeamMomentum = std::sqrt((helicityCfgs.beamEnergy * helicityCfgs.beamEnergy / 4.0) - (o2::constants::physics::MassProton * o2::constants::physics::MassProton));
      beam1.SetPxPyPzE(0., 0., -selectedBeamMomentum, helicityCfgs.beamEnergy / 2.);
      beam2.SetPxPyPzE(0., 0., selectedBeamMomentum, helicityCfgs.beamEnergy / 2.);
    }
    ccdb->setURL(cfgURL);
    ccdbApi.init("http://alice-ccdb.cern.ch");
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    ccdb->setCreatedNotAfter(std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count());

    // Print output histograms statistics
    LOG(info) << "Size of the histograms in chK(892) Analysis Task";
    histos.print();
  }

  std::unordered_set<int64_t> allowedMcIds;
  std::unordered_map<int64_t, float> centTruthByAllowed;
  std::unordered_set<int64_t> refClassIds;
  std::unordered_map<int64_t, float> refCentByMcId;
  float lMultiplicity = 0.f;
  template <typename CollisionType>
  float getCentrality(CollisionType const& collision)
  {
    auto centEst = static_cast<CentralityEstimator>(eventCutCfgs.cfgCentEst.value);

    switch (centEst) {
      case CentralityEstimator::FT0C:
        return collision.centFT0C();
      case CentralityEstimator::FT0M:
        return collision.centFT0M();
      default:
        return -999.f;
    }
  }

  template <typename TrackType>
  bool trackCut(TrackType const& track)
  {
    int ibin = 1;

    auto applyCut = [&](bool condition) -> bool {
      if (!condition) {
        return false;
      }
      if (!doprocessMC && isQaRequired) {
        histos.fill(HIST("QA/hTrackCutFlow"), ibin);
      }
      ibin++;
      return true;
    };

    // First bin (before any cuts)
    if (!doprocessMC && isQaRequired) {
      histos.fill(HIST("QA/hTrackCutFlow"), ibin++);
    }

    // Cuts
    if (!applyCut(std::abs(track.pt()) >= trackCutCfgs.cMinPtcut)) {
      return false;
    }
    if (!applyCut(std::abs(track.eta()) <= trackCutCfgs.cMaxEtacut)) {
      return false;
    }
    if (!applyCut(track.itsNCls() >= trackCutCfgs.cfgITScluster)) {
      return false;
    }
    if (!applyCut(track.tpcNClsFound() >= trackCutCfgs.cfgTPCcluster)) {
      return false;
    }
    if (!applyCut(track.tpcCrossedRowsOverFindableCls() >= trackCutCfgs.cfgRatioTPCRowsOverFindableCls)) {
      return false;
    }
    if (!applyCut(track.itsChi2NCl() < trackCutCfgs.cfgITSChi2NCl)) {
      return false;
    }
    if (!applyCut(track.tpcChi2NCl() < trackCutCfgs.cfgTPCChi2NCl)) {
      return false;
    }
    if (!applyCut(!trackCutCfgs.cfgHasITS || track.hasITS())) {
      return false;
    }
    if (!applyCut(!trackCutCfgs.cfgHasTPC || track.hasTPC())) {
      return false;
    }
    if (!applyCut(!trackCutCfgs.cfgHasTOF || track.hasTOF())) {
      return false;
    }

    if (!applyCut(!trackCutCfgs.cfgUseITSRefit || track.passedITSRefit())) {
      return false;
    }
    if (!applyCut(!trackCutCfgs.cfgUseTPCRefit || track.passedTPCRefit())) {
      return false;
    }

    if (!applyCut(!trackCutCfgs.cfgPVContributor || track.isPVContributor())) {
      return false;
    }
    if (!applyCut(!trackCutCfgs.cfgGlobalWoDCATrack || track.isGlobalTrackWoDCA())) {
      return false;
    }
    if (!applyCut(!trackCutCfgs.cfgGlobalTrack || track.isGlobalTrack())) {
      return false;
    }
    if (!applyCut(!trackCutCfgs.cfgPrimaryTrack || track.isPrimaryTrack())) {
      return false;
    }

    if (!applyCut(std::abs(track.dcaXY()) <= trackCutCfgs.cMaxbDCArToPVcut)) {
      return false;
    }
    if (!applyCut(std::abs(track.dcaZ()) <= trackCutCfgs.cMaxbDCAzToPVcut)) {
      return false;
    }

    // pT dependent DCA XY
    if (trackCutCfgs.cfgpTdepDCAxyCut) {
      if (!applyCut(std::abs(track.dcaXY()) <= (0.004 + (0.013 / track.pt())))) {
        return false;
      }
    } else {
      if (!applyCut(std::abs(track.dcaXY()) <= trackCutCfgs.cfgMaxbDCArToPVcut)) {
        return false;
      }
    }

    // pT dependent DCA Z
    if (trackCutCfgs.cfgpTdepDCAzCut) {
      if (!applyCut(std::abs(track.dcaZ()) <= (0.004 + (0.013 / track.pt())))) {
        return false;
      }
    } else {
      if (!applyCut(std::abs(track.dcaZ()) <= trackCutCfgs.cfgMaxbDCAzToPVcut)) {
        return false;
      }
    }

    return true;
  }
  // PID selection tools
  // TOF nSigma(pi), shifted in MC only when enabled for the run period
  template <bool IsMC, typename TrackType>
  float tofNSigmaPiCorr(TrackType const& track)
  {
    float nSigma = track.tofNSigmaPi();
    if constexpr (IsMC) {
      if (pidCutCfgs.cfgApplyTOFShiftMC) {
        nSigma -= pidCutCfgs.shiftInNsigmaTOFPi;
      }
    }
    return nSigma;
  }

  template <bool IsMC, typename TrackType>
  bool selectionPIDPion(TrackType const& candidate)
  {
    const float tpcNSigma = candidate.tpcNSigmaPi();
    if (std::abs(tpcNSigma) >= pidCutCfgs.cfgMaxTPCnSigmaPion) {
      return false;
    }
    if (pidCutCfgs.cfgTPConly) {
      return true;
    }
    if (candidate.pt() <= pidCutCfgs.cfgTOFMinPt) {
      return true;
    }
    if (candidate.hasTOF()) {
      const float tofNSigma = tofNSigmaPiCorr<IsMC>(candidate);
      const float cutComb = pidCutCfgs.cfgNsigmaCutCombinedPion;
      const bool tofPIDPassed = std::abs(tofNSigma) < pidCutCfgs.cfgMaxTOFnSigmaPion;
      const bool combo = (cutComb > 0) &&
                         (tpcNSigma * tpcNSigma + tofNSigma * tofNSigma < cutComb * cutComb);
      return tofPIDPassed || combo;
    }
    return pidCutCfgs.cfgTOFVeto;
  }

  // K0s daughter pions: loose TPC-only cut (K0s already cleaned by topological cuts)
  template <typename TrackType>
  bool selectionPIDK0sDau(TrackType const& candidate)
  {
    return std::abs(candidate.tpcNSigmaPi()) < pidCutCfgs.cfgMaxTPCnSigmaK0sDau;
  }

  template <typename CollisionType, typename K0sType>
  bool selectionK0s(CollisionType const& collision, K0sType const& candidate)
  {
    int ibin = 1;
    bool returnFlag = true;

    auto applyCut = [&](bool condition) {
      if (!condition) {
        returnFlag = false;
      }
      if (returnFlag && (!doprocessMC && isQaRequired)) {
        histos.fill(HIST("QA/K0sCutCheck"), ibin);
      }
      ibin++;
    };

    // Precompute variables
    auto dauDCA = std::fabs(candidate.dcaV0daughters());
    auto dauPosDCAtoPV = std::fabs(candidate.dcapostopv());
    auto dauNegDCAtoPV = std::fabs(candidate.dcanegtopv());
    auto pT = candidate.pt();
    auto rapidity = candidate.yK0Short();
    auto v0Radius = candidate.v0radius();
    auto dcaToPV = std::fabs(candidate.dcav0topv());
    auto cosPA = candidate.v0cosPA();
    auto propTauK0s = candidate.distovertotmom(collision.posX(), collision.posY(), collision.posZ()) * MassK0Short;
    auto mK0s = candidate.mK0Short();
    auto mLambda = candidate.mLambda();
    auto mALambda = candidate.mAntiLambda();

    if (!doprocessMC && isQaRequired) {
      histos.fill(HIST("QA/K0sCutCheck"), ibin);
    }

    applyCut(dauDCA <= secondaryCutsCfgs.cSecondaryDauDCAMax);
    applyCut(dauPosDCAtoPV >= secondaryCutsCfgs.cSecondaryDauPosDCAtoPVMin);
    applyCut(dauNegDCAtoPV >= secondaryCutsCfgs.cSecondaryDauNegDCAtoPVMin);
    applyCut(pT >= secondaryCutsCfgs.cSecondaryPtMin);
    applyCut(std::fabs(rapidity) <= secondaryCutsCfgs.cSecondaryRapidityMax);
    applyCut(v0Radius >= secondaryCutsCfgs.cSecondaryRadiusMin && v0Radius <= secondaryCutsCfgs.cSecondaryRadiusMax);
    applyCut(dcaToPV <= secondaryCutsCfgs.cSecondaryDCAtoPVMax);
    applyCut(cosPA >= secondaryCutsCfgs.cSecondaryCosPAMin);
    applyCut(propTauK0s <= secondaryCutsCfgs.cSecondaryProperLifetimeMax);
    applyCut(candidate.qtarm() >= secondaryCutsCfgs.cfgSecondaryparamArmenterosCut * std::fabs(candidate.alpha()));
    applyCut(std::fabs(mK0s - MassK0Short) <= secondaryCutsCfgs.cSecondaryMassWindow);

    applyCut(!secondaryCutsCfgs.cfgSecondaryCrossMassHypothesisCut || ((std::fabs(mLambda - MassLambda0) >= secondaryCutsCfgs.cfgSecondaryCrossMassCutWindow) && (std::fabs(mALambda - MassLambda0Bar) >= secondaryCutsCfgs.cfgSecondaryCrossMassCutWindow)));

    return returnFlag;
  }
  int count = 0;
  template <typename T>
  void fillKstarHist(bool isRot, float multiplicity, const T& mother, double cosTheta)
  {
    // 1. Data Path
    if (!doprocessMC) {
      if (isRot) {
        hChaKstar.fill(HIST("h3ChaKstarInvMassRot"), multiplicity, mother.Pt(), mother.M(), cosTheta);
      } else {
        hChaKstar.fill(HIST("h3ChaKstarInvMassDS"), multiplicity, mother.Pt(), mother.M(), cosTheta);
      }
      return;
    }

    // 2. MC Generated Path
    if (currentIsGen) {
      if (sigLossDen) {
        // Fill ONLY the Signal Loss Denominator 3D Histograms
        histosMc.fill(HIST("sigLoss_den_pri_threeD"), multiplicity, mother.Pt(), cosTheta);
      } else {
        // Fill standard 4D MC Gen Histograms
        histosMc.fill(HIST("h3ChaKstarInvMassDSMcGen"), multiplicity, mother.Pt(), mother.M(), cosTheta);
      }
      return;
    }

    // 3. MC Reconstructed Path
    if (isRot) {
      if (!mcClosure) {
        histosMc.fill(HIST("h3ChaKstarInvMassRotMcRec"), multiplicity, mother.Pt(), mother.M(), cosTheta);
      } else {
        histosMc.fill(HIST("h3ChaKstarInvMassRotMcRecClosure"), multiplicity, mother.Pt(), mother.M(), cosTheta);
      }
    } else {
      if (!mcClosure) {
        histosMc.fill(HIST("h3ChaKstarInvMassDSMcRec"), multiplicity, mother.Pt(), mother.M(), cosTheta);
      } else {
        histosMc.fill(HIST("h3ChaKstarInvMassDSMcRecClosure"), multiplicity, mother.Pt(), mother.M(), cosTheta);
      }
    }
  }
  // isotropic random axis: cos(theta) uniform in [-1, 1]
  ROOT::Math::XYZVector getRandom3DAxis()
  {
    const double cosTheta = rndGen.Uniform(-1., 1.);
    const double sinTheta = std::sqrt(1. - cosTheta * cosTheta);
    const double phi = rndGen.Uniform(0., o2::constants::math::TwoPI);
    return {sinTheta * std::cos(phi), sinTheta * std::sin(phi), cosTheta};
  }

  template <typename T>
  void fillInvMass(const T& mother, float multiplicity, const T& daughter1, const T& daughter2, bool isMix)
  {
    // Variable declarations
    ROOT::Math::PxPyPzMVector fourVecDauCM, daughterRot, motherRot, daughterRotCM;
    ROOT::Math::XYZVectorF beam1CM, beam2CM, zAxisCS, yAxisCS, xAxisCS;
    ROOT::Math::XYZVectorF v1CM, zaxisHE, yaxisHE, xaxisHE;
    ROOT::Math::XYZVector randomVec, beamVec, normalVec, normalVecRot, randomVecRot;
    float theta2 = 0.0f;
    // //polarization calculations
    // zBeam = ROOT::Math::XYZVector(0.f, 0.f, 1.f); // ẑ: beam direction in lab frame

    ROOT::Math::Boost boost{mother.BoostToCM()}; // define the boost to the center of mass frame
    fourVecDauCM = boost(daughter1);             // boost the frame of daughter to the center of mass frame
    // threeVecDauCM = fourVecDauCM.Vect();         // get the 3 vector of daughter in the frame of mother

    beam1CM = ROOT::Math::XYZVectorF((boost(beam1).Vect()).Unit());
    beam2CM = ROOT::Math::XYZVectorF((boost(beam2).Vect()).Unit());

    v1CM = ROOT::Math::XYZVectorF(boost(daughter1).Vect()).Unit();
    // ROOT::Math::XYZVectorF v2_CM{(boost(daughter1).Vect()).Unit()};
    // using positive sign convention for the first track
    // ROOT::Math::XYZVectorF v_CM = (t1.sign() > 0 ? v1CM : v2_CM); // here selected decay daughter momentum is intested. here you can choose one decay daughter
    // Helicity Frame
    zaxisHE = ROOT::Math::XYZVectorF(mother.Vect()).Unit();
    yaxisHE = ROOT::Math::XYZVectorF(beam1CM.Cross(beam2CM)).Unit();
    xaxisHE = ROOT::Math::XYZVectorF(yaxisHE.Cross(zaxisHE)).Unit();

    // CosThetaHE = zaxisHE.Dot(v_CM);

    auto anglePhi = std::atan2(yaxisHE.Dot(v1CM), xaxisHE.Dot(v1CM));
    anglePhi = RecoDecay::constrainAngle(anglePhi, 0.0);
    // if (anglePhi < 0) {
    //   anglePhi += o2::constants::math::TwoPI; // ensure phi is in [0, 2pi]
    // }

    // CS Frame
    zAxisCS = ROOT::Math::XYZVectorF((beam1CM.Unit() - beam2CM.Unit())).Unit();
    yAxisCS = ROOT::Math::XYZVectorF(beam1CM.Cross(beam2CM)).Unit();
    xAxisCS = ROOT::Math::XYZVectorF(yAxisCS.Cross(zAxisCS)).Unit();
    double cosThetaStarCS = zAxisCS.Dot(v1CM);
    auto phiCS = std::atan2(yAxisCS.Dot(v1CM), xAxisCS.Dot(v1CM));
    phiCS = RecoDecay::constrainAngle(phiCS, 0.0);

    bool doRotation = !doprocessMC || (!currentIsGen && mcCfgs.doBkgMc);
    // if (std::abs(mother.Rapidity()) < config.rapidityMotherData) {
    if (helicityCfgs.activateHelicityFrame) {
      // helicityVec = mother.Vect(); // 3 vector of mother in COM frame
      // auto cosThetaStarHelicity = helicityVec.Dot(threeVecDauCM) / (std::sqrt(threeVecDauCM.Mag2()) * std::sqrt(helicityVec.Mag2()));
      auto cosThetaStarHelicity = mother.Vect().Dot(fourVecDauCM.Vect()) / (std::sqrt(fourVecDauCM.Vect().Mag2()) * std::sqrt(mother.Vect().Mag2()));
      if (!isMix) {
        if (std::abs(mother.Rapidity()) < helicityCfgs.rapidityMotherData) {
          fillKstarHist(false, multiplicity, mother, cosThetaStarHelicity);
        }
        if (doRotation) {
          for (int i = 0; i < helicityCfgs.cRotations; i++) {
            theta2 = rndGen.Uniform(o2::constants::math::PI - o2::constants::math::PI / helicityCfgs.rotationalCut, o2::constants::math::PI + o2::constants::math::PI / helicityCfgs.rotationalCut);
            if (helicityCfgs.cCosWithKShot) {
              daughterRot = ROOT::Math::PxPyPzMVector(daughter2.Px() * std::cos(theta2) - daughter2.Py() * std::sin(theta2), daughter2.Px() * std::sin(theta2) + daughter2.Py() * std::cos(theta2), daughter2.Pz(), daughter2.M());

              motherRot = daughterRot + daughter1;
            } else {
              daughterRot = ROOT::Math::PxPyPzMVector(daughter1.Px() * std::cos(theta2) - daughter1.Py() * std::sin(theta2), daughter1.Px() * std::sin(theta2) + daughter1.Py() * std::cos(theta2), daughter1.Pz(), daughter1.M());

              motherRot = daughterRot + daughter2;
            }
            ROOT::Math::Boost boost2{motherRot.BoostToCM()};
            if (helicityCfgs.cCosWithKShot) {
              daughterRotCM = boost2(daughter1);
            } else {
              daughterRotCM = boost2(daughterRot);
            }

            auto cosThetaStarHelicityRot = motherRot.Vect().Dot(daughterRotCM.Vect()) / (std::sqrt(daughterRotCM.Vect().Mag2()) * std::sqrt(motherRot.Vect().Mag2()));
            auto phiHelicityRot = std::atan2(yaxisHE.Dot(daughterRotCM.Vect().Unit()), xaxisHE.Dot(daughterRotCM.Vect().Unit()));
            phiHelicityRot = RecoDecay::constrainAngle(phiHelicityRot, 0.0);
            if (std::abs(motherRot.Rapidity()) < helicityCfgs.rapidityMotherData) {
              fillKstarHist(true, multiplicity, motherRot, cosThetaStarHelicityRot);
            }
          }
        }
      }
    } else if (helicityCfgs.activateCollinsSoperFrame) {
      if (!isMix) {
        if (std::abs(mother.Rapidity()) < helicityCfgs.rapidityMotherData) {
          fillKstarHist(false, multiplicity, mother, cosThetaStarCS);
        }
        if (doRotation) {
          for (int i = 0; i < helicityCfgs.cRotations; i++) {
            theta2 = rndGen.Uniform(o2::constants::math::PI - o2::constants::math::PI / helicityCfgs.rotationalCut, o2::constants::math::PI + o2::constants::math::PI / helicityCfgs.rotationalCut);

            if (helicityCfgs.cCosWithKShot) {
              daughterRot = ROOT::Math::PxPyPzMVector(daughter2.Px() * std::cos(theta2) - daughter2.Py() * std::sin(theta2), daughter2.Px() * std::sin(theta2) + daughter2.Py() * std::cos(theta2), daughter2.Pz(), daughter2.M());

              motherRot = daughterRot + daughter1;
            } else {
              daughterRot = ROOT::Math::PxPyPzMVector(daughter1.Px() * std::cos(theta2) - daughter1.Py() * std::sin(theta2), daughter1.Px() * std::sin(theta2) + daughter1.Py() * std::cos(theta2), daughter1.Pz(), daughter1.M());

              motherRot = daughterRot + daughter2;
            }

            ROOT::Math::Boost boost2{motherRot.BoostToCM()};
            daughterRotCM = boost2(daughterRot);

            auto cosThetaStarCSrot = zAxisCS.Dot(daughterRotCM.Vect()) / std::sqrt(daughterRotCM.Vect().Mag2());
            auto phiCSrot = std::atan2(yAxisCS.Dot(daughterRotCM.Vect().Unit()), xAxisCS.Dot(daughterRotCM.Vect().Unit()));
            phiCSrot = RecoDecay::constrainAngle(phiCSrot, 0.0);

            if (std::abs(motherRot.Rapidity()) < helicityCfgs.rapidityMotherData) {
              fillKstarHist(true, multiplicity, mother, cosThetaStarCSrot);
            }
          }
        }
      }
    } else if (helicityCfgs.activateProductionFrame) {
      normalVec = ROOT::Math::XYZVector(mother.Py(), -mother.Px(), 0.f);
      auto cosThetaProduction = normalVec.Dot(fourVecDauCM.Vect()) / (std::sqrt(fourVecDauCM.Vect().Mag2()) * std::sqrt(normalVec.Mag2()));
      if (!isMix) {
        if (std::abs(mother.Rapidity()) < helicityCfgs.rapidityMotherData) {
          fillKstarHist(false, multiplicity, mother, cosThetaProduction);
        }
        if (doRotation) {
          for (int i = 0; i < helicityCfgs.cRotations; i++) {
            theta2 = rndGen.Uniform(o2::constants::math::PI - o2::constants::math::PI / helicityCfgs.rotationalCut, o2::constants::math::PI + o2::constants::math::PI / helicityCfgs.rotationalCut);

            if (helicityCfgs.cCosWithKShot) {
              daughterRot = ROOT::Math::PxPyPzMVector(daughter2.Px() * std::cos(theta2) - daughter2.Py() * std::sin(theta2), daughter2.Px() * std::sin(theta2) + daughter2.Py() * std::cos(theta2), daughter2.Pz(), daughter2.M());

              motherRot = daughterRot + daughter1;
            } else {
              daughterRot = ROOT::Math::PxPyPzMVector(daughter1.Px() * std::cos(theta2) - daughter1.Py() * std::sin(theta2), daughter1.Px() * std::sin(theta2) + daughter1.Py() * std::cos(theta2), daughter1.Pz(), daughter1.M());

              motherRot = daughterRot + daughter2;
            }
            ROOT::Math::Boost boost2{motherRot.BoostToCM()};
            if (helicityCfgs.cCosWithKShot) {
              daughterRotCM = boost2(daughter1);
            } else {
              daughterRotCM = boost2(daughterRot);
            }

            normalVecRot = ROOT::Math::XYZVector(motherRot.Py(), -motherRot.Px(), 0.f);
            auto cosThetaProductionRot = normalVecRot.Dot(daughterRotCM.Vect()) / (std::sqrt(daughterRotCM.Vect().Mag2()) * std::sqrt(normalVecRot.Mag2()));
            if (std::abs(motherRot.Rapidity()) < helicityCfgs.rapidityMotherData) {
              fillKstarHist(true, multiplicity, motherRot, cosThetaProductionRot);
            }
          }
        }
      }
    } else if (helicityCfgs.activateBeamAxisFrame) {
      beamVec = ROOT::Math::XYZVector(0.f, 0.f, 1.f);
      auto cosThetaStarBeam = beamVec.Dot(fourVecDauCM.Vect()) / std::sqrt(fourVecDauCM.Vect().Mag2());
      if (!isMix) {
        if (std::abs(mother.Rapidity()) < helicityCfgs.rapidityMotherData) {
          fillKstarHist(false, multiplicity, mother, cosThetaStarBeam);
        }
        if (doRotation) {
          for (int i = 0; i < helicityCfgs.cRotations; i++) {
            theta2 = rndGen.Uniform(o2::constants::math::PI - o2::constants::math::PI / helicityCfgs.rotationalCut, o2::constants::math::PI + o2::constants::math::PI / helicityCfgs.rotationalCut);

            if (helicityCfgs.cCosWithKShot) {
              daughterRot = ROOT::Math::PxPyPzMVector(daughter2.Px() * std::cos(theta2) - daughter2.Py() * std::sin(theta2), daughter2.Px() * std::sin(theta2) + daughter2.Py() * std::cos(theta2), daughter2.Pz(), daughter2.M());

              motherRot = daughterRot + daughter1;
            } else {
              daughterRot = ROOT::Math::PxPyPzMVector(daughter1.Px() * std::cos(theta2) - daughter1.Py() * std::sin(theta2), daughter1.Px() * std::sin(theta2) + daughter1.Py() * std::cos(theta2), daughter1.Pz(), daughter1.M());

              motherRot = daughterRot + daughter2;
            }

            if (std::abs(motherRot.Rapidity()) < helicityCfgs.rapidityMotherData) {
              fillKstarHist(true, multiplicity, motherRot, cosThetaStarBeam);
            }
          }
        }
      }
    } else if (helicityCfgs.activateRandomFrame) {
      randomVec = getRandom3DAxis();
      auto cosThetaStarRandom = randomVec.Dot(fourVecDauCM.Vect()) / std::sqrt(fourVecDauCM.Vect().Mag2());
      if (!isMix) {
        if (std::abs(mother.Rapidity()) < helicityCfgs.rapidityMotherData) {
          fillKstarHist(false, multiplicity, mother, cosThetaStarRandom);
        }
        if (doRotation) {
          for (int i = 0; i < helicityCfgs.cRotations; i++) {
            randomVecRot = getRandom3DAxis();
            theta2 = rndGen.Uniform(o2::constants::math::PI - o2::constants::math::PI / helicityCfgs.rotationalCut, o2::constants::math::PI + o2::constants::math::PI / helicityCfgs.rotationalCut);

            if (helicityCfgs.cCosWithKShot) {
              daughterRot = ROOT::Math::PxPyPzMVector(daughter2.Px() * std::cos(theta2) - daughter2.Py() * std::sin(theta2), daughter2.Px() * std::sin(theta2) + daughter2.Py() * std::cos(theta2), daughter2.Pz(), daughter2.M());

              motherRot = daughterRot + daughter1;
            } else {
              daughterRot = ROOT::Math::PxPyPzMVector(daughter1.Px() * std::cos(theta2) - daughter1.Py() * std::sin(theta2), daughter1.Px() * std::sin(theta2) + daughter1.Py() * std::cos(theta2), daughter1.Pz(), daughter1.M());

              motherRot = daughterRot + daughter2;
            }

            ROOT::Math::Boost boost2{motherRot.BoostToCM()};
            if (helicityCfgs.cCosWithKShot) {
              daughterRotCM = boost2(daughter1);
            } else {
              daughterRotCM = boost2(daughterRot);
            }
            auto cosThetaStarRandomRot = randomVecRot.Dot(daughterRotCM.Vect()) / std::sqrt(daughterRotCM.Vect().Mag2());

            if (std::abs(motherRot.Rapidity()) < helicityCfgs.rapidityMotherData) {
              fillKstarHist(true, multiplicity, motherRot, cosThetaStarRandomRot);
            }
          }
        }
      }
    }
  }

  template <bool IsMC, bool IsMix, typename CollisionType, typename TracksType, typename TracksTypeK0s>
  void fillHistograms(const CollisionType& collision, const TracksType& dTracks1, const TracksTypeK0s& dTracks2)
  {
    if (!doprocessMC && isQaRequired) {
      histos.fill(HIST("QA/before/CentDist"), getCentrality(collision));
      histos.fill(HIST("QA/before/CentDist1"), getCentrality(collision));
    }

    ROOT::Math::PxPyPzMVector lResoSecondary, lDecayDaughter_bach, lResoKstar, chargeKstarrot;

    std::vector<int> trackIndicies;
    std::vector<int> k0sIndicies;

    // =========================
    // Bachelor tracks
    // =========================
    for (const auto& bTrack : dTracks1) {

      auto trkbpt = bTrack.pt();
      auto istrkbhasTOF = bTrack.hasTOF();
      auto trkbNSigmaPiTPC = bTrack.tpcNSigmaPi();
      auto trkbNSigmaPiTOF = istrkbhasTOF ? bTrack.tofNSigmaPi() : -999.;

      if constexpr (!IsMix) {
        if (!doprocessMC && isQaRequired) {
          histos.fill(HIST("QA/before/trkbpionTPCPID"), trkbpt, trkbNSigmaPiTPC);
          histos.fill(HIST("QA/after/trkbpionTPCPIDCent"), getCentrality(collision), trkbpt, trkbNSigmaPiTPC);
          if (istrkbhasTOF) {
            histos.fill(HIST("QA/before/trkbpionTOFPID"), trkbpt, trkbNSigmaPiTOF);
            histos.fill(HIST("QA/after/trkbpionTOFPIDCent"), getCentrality(collision), trkbpt, trkbNSigmaPiTOF);
            histos.fill(HIST("QA/before/trkbpionTPCTOFPID"), trkbNSigmaPiTPC, trkbNSigmaPiTOF);
          }
          histos.fill(HIST("QA/before/trkbpionpT"), trkbpt);
          histos.fill(HIST("QA/before/trkbpionDCAxy"), bTrack.dcaXY());
          histos.fill(HIST("QA/before/trkbpionDCAz"), bTrack.dcaZ());
        }
      } else {
        if (!doprocessMC && isQaRequired) {
          histos.fill(HIST("QA/trkbpionTPCPIDME"), trkbpt, trkbNSigmaPiTPC);
        }
      }

      if (!trackCut(bTrack) || !selectionPIDPion<IsMC>(bTrack)) {
        continue;
      }

      if constexpr (!IsMix) {
        if (!doprocessMC && isQaRequired) {
          histos.fill(HIST("QA/after/trkbpionTPCPID"), trkbpt, trkbNSigmaPiTPC);
          if (istrkbhasTOF) {
            histos.fill(HIST("QA/after/trkbpionTOFPID"), trkbpt, trkbNSigmaPiTOF);
            histos.fill(HIST("QA/after/trkbpionTPCTOFPID"), trkbNSigmaPiTPC, trkbNSigmaPiTOF);
          }
          histos.fill(HIST("QA/after/trkbpionpT"), trkbpt);
          histos.fill(HIST("QA/after/trkbpionDCAxy"), bTrack.dcaXY());
          histos.fill(HIST("QA/after/trkbpionDCAz"), bTrack.dcaZ());
        }
      }

      trackIndicies.push_back(bTrack.index());
    }

    // =========================
    // K0s loop
    // =========================
    for (const auto& K0scand : dTracks2) {

      auto pos = K0scand.template posTrack_as<TrackCandidates>();
      auto neg = K0scand.template negTrack_as<TrackCandidates>();

      auto trkppt = pos.pt();
      auto trknpt = neg.pt();

      auto istrkphasTOF = pos.hasTOF();
      auto istrknhasTOF = neg.hasTOF();

      auto trkpNSigmaPiTPC = pos.tpcNSigmaPi();
      auto trknNSigmaPiTPC = neg.tpcNSigmaPi();

      auto trkpNSigmaPiTOF = istrkphasTOF ? pos.tofNSigmaPi() : -999.;
      auto trknNSigmaPiTOF = istrknhasTOF ? neg.tofNSigmaPi() : -999.;

      auto trkkDauDCA = K0scand.dcaV0daughters();
      auto trkkDauDCAPostoPV = K0scand.dcapostopv();
      auto trkkDauDCANegtoPV = K0scand.dcanegtopv();
      auto trkkpt = K0scand.pt();
      auto trkky = K0scand.yK0Short();
      auto trkkRadius = K0scand.v0radius();
      auto trkkDCAtoPV = K0scand.dcav0topv();
      auto trkkCPA = K0scand.v0cosPA();
      auto trkkMass = K0scand.mK0Short();
      auto trkkPropTau = K0scand.distovertotmom(collision.posX(), collision.posY(), collision.posZ()) * MassK0Short;

      if constexpr (!IsMix) {
        if (!doprocessMC && isQaRequired) {
          // positive pion
          histos.fill(HIST("QA/before/trkppionTPCPID"), trkppt, trkpNSigmaPiTPC);
          if (istrkphasTOF) {
            histos.fill(HIST("QA/before/trkppionTOFPID"), trkppt, trkpNSigmaPiTOF);
            histos.fill(HIST("QA/before/trkppionTPCTOFPID"), trkpNSigmaPiTPC, trkpNSigmaPiTOF);
          }

          // negative pion
          histos.fill(HIST("QA/before/trknpionTPCPID"), trknpt, trknNSigmaPiTPC);
          if (istrknhasTOF) {
            histos.fill(HIST("QA/before/trknpionTOFPID"), trknpt, trknNSigmaPiTOF);
            histos.fill(HIST("QA/before/trknpionTPCTOFPID"), trknNSigmaPiTPC, trknNSigmaPiTOF);
          }

          // K0s
          histos.fill(HIST("QA/before/hDauDCASecondary"), trkkDauDCA);
          histos.fill(HIST("QA/before/hDauPosDCAtoPVSecondary"), trkkDauDCAPostoPV);
          histos.fill(HIST("QA/before/hDauNegDCAtoPVSecondary"), trkkDauDCANegtoPV);
          histos.fill(HIST("QA/before/hpT_Secondary"), trkkpt);
          histos.fill(HIST("QA/before/hy_Secondary"), trkky);
          histos.fill(HIST("QA/before/hRadiusSecondary"), trkkRadius);
          histos.fill(HIST("QA/before/hDCAtoPVSecondary"), trkkDCAtoPV);
          histos.fill(HIST("QA/before/hCPASecondary"), trkkCPA);
          histos.fill(HIST("QA/before/hInvmassSecondary"), trkkMass);
          histos.fill(HIST("QA/before/hArmSecondary"), K0scand.alpha(), K0scand.qtarm());
          histos.fill(HIST("QA/before/hPropTauSecondary"), trkkPropTau);
        }
      }

      if ((!secondaryCutsCfgs.cfgByPassDauPIDSelection &&
           (!selectionPIDK0sDau(pos) || !selectionPIDK0sDau(neg))) ||
          !selectionK0s(collision, K0scand)) {
        continue;
      }

      if constexpr (!IsMix) {
        if (!doprocessMC && isQaRequired) {
          // positive pion
          histos.fill(HIST("QA/after/trkppionTPCPID"), trkppt, trkpNSigmaPiTPC);
          if (istrkphasTOF) {
            histos.fill(HIST("QA/after/trkppionTOFPID"), trkppt, trkpNSigmaPiTOF);
            histos.fill(HIST("QA/after/trkppionTPCTOFPID"), trkpNSigmaPiTPC, trkpNSigmaPiTOF);
          }

          // negative pion
          histos.fill(HIST("QA/after/trknpionTPCPID"), trknpt, trknNSigmaPiTPC);
          if (istrknhasTOF) {
            histos.fill(HIST("QA/after/trknpionTOFPID"), trknpt, trknNSigmaPiTOF);
            histos.fill(HIST("QA/after/trknpionTPCTOFPID"), trknNSigmaPiTPC, trknNSigmaPiTOF);
          }

          histos.fill(HIST("QA/after/hDauDCASecondary"), trkkDauDCA);
          histos.fill(HIST("QA/after/hDauPosDCAtoPVSecondary"), trkkDauDCAPostoPV);
          histos.fill(HIST("QA/after/hDauNegDCAtoPVSecondary"), trkkDauDCANegtoPV);
          histos.fill(HIST("QA/after/hpT_Secondary"), trkkpt);
          histos.fill(HIST("QA/after/hy_Secondary"), trkky);
          histos.fill(HIST("QA/after/hRadiusSecondary"), trkkRadius);
          histos.fill(HIST("QA/after/hDCAtoPVSecondary"), trkkDCAtoPV);
          histos.fill(HIST("QA/after/hCPASecondary"), trkkCPA);
          histos.fill(HIST("QA/after/hInvmassSecondary"), trkkMass);
          histos.fill(HIST("QA/after/hArmSecondary"), K0scand.alpha(), K0scand.qtarm());
          histos.fill(HIST("QA/after/hPropTauSecondary"), trkkPropTau);
        }
      }

      k0sIndicies.push_back(K0scand.index());
    }
    // =========================
    // Pairing
    // =========================
    for (auto const& tIdx : trackIndicies) {
      for (auto const& kIdx : k0sIndicies) {

        auto bTrack = dTracks1.rawIteratorAt(tIdx);
        auto k0s = dTracks2.rawIteratorAt(kIdx);

        lDecayDaughter_bach = {bTrack.px(), bTrack.py(), bTrack.pz(), MassPionCharged};
        lResoSecondary = {k0s.px(), k0s.py(), k0s.pz(), MassK0Short};
        lResoKstar = lResoSecondary + lDecayDaughter_bach;

        if constexpr (!IsMix) {
          if (!doprocessMC && isQaRequired) {
            histos.fill(HIST("QA/before/KstarRapidity"), lResoKstar.Rapidity());
            histos.fill(HIST("QA/before/kstarinvmass"), lResoKstar.M());
          }
        }

        if (lResoKstar.Rapidity() > kstarCutCfgs.cKstarMaxRap ||
            lResoKstar.Rapidity() < kstarCutCfgs.cKstarMinRap) {
          continue;
        }

        if constexpr (!IsMix) {
          if (!doprocessMC && isQaRequired) {
            histos.fill(HIST("QA/after/KstarRapidity"), lResoKstar.Rapidity());
            histos.fill(HIST("QA/after/kstarinvmass"), lResoKstar.M());
          }

          if (helicityCfgs.cCosWithKShot) {
            fillInvMass(lResoKstar, collision.centFT0M(), lResoSecondary, lDecayDaughter_bach, IsMix);
          } else {
            fillInvMass(lResoKstar, collision.centFT0M(), lDecayDaughter_bach, lResoSecondary, IsMix);
          }
        } else {
          fillInvMass(lResoKstar, collision.centFT0M(), lResoSecondary, lDecayDaughter_bach, IsMix);
        }
      }
    }

    count++;
  }

  // process data
  void processDataSE(EventCandidates::iterator const& collision,
                     TrackCandidates const& tracks,
                     V0Candidates const& v0s,
                     aod::BCsWithTimestamps const&)
  {
    histos.fill(HIST("hEvtSelInfo"), 0.5);
    if (!colCuts.isSelected(collision)) { // Default event selection
      return;
    }
    histos.fill(HIST("hEvtSelInfo"), 1.5);
    if (rctCut.requireRCTFlagChecker && !rctCut.rctChecker(collision)) {
      return;
    }
    histos.fill(HIST("hEvtSelInfo"), 2.5);

    lMultiplicity = getCentrality(collision);
    if (lMultiplicity < eventCutCfgs.cfgEventCentralityMin || lMultiplicity > eventCutCfgs.cfgEventCentralityMax) {
      return;
    }
    histos.fill(HIST("hEvtSelInfo"), 3.5);
    if (!collision.isInelGt0()) {
      return;
    }
    histos.fill(HIST("hEvtSelInfo"), 4.5);
    colCuts.fillQA(collision);
    fillHistograms<false, false>(collision, tracks, v0s);
  }
  PROCESS_SWITCH(Chargedkstaranalysis, processDataSE, "Process Event for data without Partitioning", true);

  using BinningTypeVertexContributor = ColumnBinningPolicy<aod::collision::PosZ, aod::cent::CentFT0M>;
  BinningTypeVertexContributor binningOnPositions{{axisCfgs.cfgvtxbins, axisCfgs.cfgmultbins}};
  Pair<EventCandidates, TrackCandidates, V0Candidates, BinningTypeVertexContributor> pair{binningOnPositions, nEvtMixing, -1, &cache};

  void processDataME(EventCandidates const& /*collisions*/, TrackCandidates const& /*tracks*/, V0Candidates const& /*V0s*/)
  {
    for (const auto& [c1, tracks1, c2, tracks2] : pair) {

      if (!colCuts.isSelected(c1)) {
        continue;
      }
      if (!colCuts.isSelected(c2)) {
        continue;
      }

      for (const auto& [t1, t2] : o2::soa::combinations(
             o2::soa::CombinationsFullIndexPolicy(tracks1, tracks2))) {
        // Here t1 corressponds to bachelor track and t2 corressponds to v0s.
        if (!trackCut(t1)) {
          continue;
        }
        if (!selectionPIDPion<false>(t1)) {
          continue;
        }

        auto posDauTrack = t2.template posTrack_as<TrackCandidates>();
        auto negDauTrack = t2.template negTrack_as<TrackCandidates>();
        if (!secondaryCutsCfgs.cfgByPassDauPIDSelection && !selectionPIDK0sDau(posDauTrack)) {
          continue;
        }
        if (!secondaryCutsCfgs.cfgByPassDauPIDSelection && !selectionPIDK0sDau(negDauTrack)) {
          continue;
        }
        if (!selectionK0s(c2, t2)) {
          continue;
        }

        ROOT::Math::PxPyPzMVector lResoSecondary, lDecayDaughter_bach, lResoKstar;
        lDecayDaughter_bach = ROOT::Math::PxPyPzMVector(t1.px(), t1.py(), t1.pz(), MassPionCharged);
        lResoSecondary = ROOT::Math::PxPyPzMVector(t2.px(), t2.py(), t2.pz(), MassK0Short);
        lResoKstar = lResoSecondary + lDecayDaughter_bach;

        if (lResoKstar.Rapidity() > kstarCutCfgs.cKstarMaxRap || lResoKstar.Rapidity() < kstarCutCfgs.cKstarMinRap) {
          continue;
        }
        histos.fill(HIST("hInvmass_KstarME"), c1.centFT0M(), lResoKstar.Pt(), lResoKstar.M());
      }
    }
  }
  PROCESS_SWITCH(Chargedkstaranalysis, processDataME, "Process Event for data without Partitioning", true);

  void processMC(soa::Join<aod::McCollisions, aod::McCentFT0Ms, aod::McCentFT0Cs> const& mccolls, aod::McParticles const& mcParticles, soa::Join<EventCandidates, aod::McCollisionLabels> const& events, MCV0Candidates const& v0s, MCTrackCandidates const& tracks)
  {
    allowedMcIds.clear();
    centTruthByAllowed.clear();
    refClassIds.clear();
    refCentByMcId.clear();
    // To apply event selection and store the collision IDs of reconstructed events that pass the selection criteria
    for (const auto& coll : events) {

      if (!coll.has_mcCollision()) {
        continue;
      }
      histos.fill(HIST("hEvtSelInfoMc"), 0.5);
      const auto mcid = coll.mcCollisionId();

      const auto mccoll = coll.template mcCollision_as<soa::Join<aod::McCollisions, aod::McCentFT0Ms, aod::McCentFT0Cs>>();
      const float lCentrality = getCentrality(mccoll);

      if (doprocessMC && isQaRequired) {
        histos.fill(HIST("QA/MC/QACent_woCut"), lCentrality);
        histos.fill(HIST("QA/MC/QAvtxz_woCut"), coll.posZ());
      }
      if (!colCuts.isSelected(coll)) {
        continue;
      }
      histos.fill(HIST("hEvtSelInfoMc"), 1.5);
      if (rctCut.requireRCTFlagChecker && !rctCut.rctChecker(coll)) {
        continue;
      }
      histos.fill(HIST("hEvtSelInfoMc"), 2.5);
      if (lCentrality < eventCutCfgs.cfgEventCentralityMin || lCentrality > eventCutCfgs.cfgEventCentralityMax) {
        continue;
      }
      histos.fill(HIST("hEvtSelInfoMc"), 3.5);
      if (!coll.isInelGt0()) {
        continue;
      }
      histos.fill(HIST("hEvtSelInfoMc"), 4.5);
      colCuts.fillQA(coll);

      if (doprocessMC && isQaRequired) {
        histos.fill(HIST("QA/MC/QACent_woCentCut"), lCentrality);
        histos.fill(HIST("QA/MC/QAvtxz_wVtxzCut"), coll.posZ());
      }

      if (doprocessMC && isQaRequired) {
        histos.fill(HIST("QA/MC/QACent_wCentCut"), lCentrality);
      }
      allowedMcIds.insert(mcid);
      centTruthByAllowed.emplace(mcid, lCentrality);
      // Bachelor pion QA (MC): each track of a selected event filled once, as in data
      if (isQaRequired) {
        auto trksQA = tracks.sliceBy(perCollision, coll.globalIndex());
        for (const auto& bTrack : trksQA) {
          auto trkbpt = bTrack.pt();
          auto istrkbhasTOF = bTrack.hasTOF();
          auto trkbNSigmaPiTPC = bTrack.tpcNSigmaPi();
          auto trkbNSigmaPiTOF = istrkbhasTOF ? tofNSigmaPiCorr<true>(bTrack) : -999.f;

          histos.fill(HIST("QAMC/before/trkbpionTPCPID"), trkbpt, trkbNSigmaPiTPC);
          if (istrkbhasTOF) {
            histos.fill(HIST("QAMC/before/trkbpionTOFPID"), trkbpt, trkbNSigmaPiTOF);
            histos.fill(HIST("QAMC/before/trkbpionTPCTOFPID"), trkbNSigmaPiTPC, trkbNSigmaPiTOF);
          }
          histos.fill(HIST("QAMC/before/trkbpionpT"), trkbpt);
          histos.fill(HIST("QAMC/before/trkbpionDCAxy"), bTrack.dcaXY());
          histos.fill(HIST("QAMC/before/trkbpionDCAz"), bTrack.dcaZ());

          if (!trackCut(bTrack) || !selectionPIDPion<true>(bTrack)) {
            continue;
          }

          histos.fill(HIST("QAMC/after/trkbpionTPCPID"), trkbpt, trkbNSigmaPiTPC);
          histos.fill(HIST("QAMC/after/trkbpionTPCPIDCent"), lCentrality, trkbpt, trkbNSigmaPiTPC);
          if (istrkbhasTOF) {
            histos.fill(HIST("QAMC/after/trkbpionTOFPID"), trkbpt, trkbNSigmaPiTOF);
            histos.fill(HIST("QAMC/after/trkbpionTOFPIDCent"), lCentrality, trkbpt, trkbNSigmaPiTOF);
            histos.fill(HIST("QAMC/after/trkbpionTPCTOFPID"), trkbNSigmaPiTPC, trkbNSigmaPiTOF);
          }
          histos.fill(HIST("QAMC/after/trkbpionpT"), trkbpt);
          histos.fill(HIST("QAMC/after/trkbpionDCAxy"), bTrack.dcaXY());
          histos.fill(HIST("QAMC/after/trkbpionDCAz"), bTrack.dcaZ());
        }
      }
    }

    // To builds a list of accepted MC collisions ID's for the truth candidates: i.e. the total number of generated events
    for (const auto& coll : mccolls) {
      bool pass = true;

      if (cfgTruthIncludeZvtx && std::abs(coll.posZ()) >= eventCutCfgs.confEvtZvtx) {
        pass = false;
      }

      if (pass && cfgTruthUseInelGt0) {
        auto partsThisMc = mcParticles.sliceBy(perMCCollision, coll.globalIndex()); // This is to slice all MC particles belonging to the current MC collision.
        // To check the INEL > 0
        if (!pwglf::isINELgtNmc(partsThisMc, 0, pdg)) {
          pass = false;
        }
      }

      if (!pass) {
        continue;
      }

      const auto mcid = coll.globalIndex();
      refClassIds.insert(mcid);
      const float lCentrality = getCentrality(coll);
      refCentByMcId.emplace(mcid, lCentrality);
    }
    currentIsGen = true;
    sigLossDen = false;
    // Calculating the generated Kstar
    for (const auto& part : mcParticles) {
      if (!part.has_mcCollision()) {
        continue;
      }
      if (std::abs(part.pdgCode()) != kKstarPlus) {
        continue;
      }
      if (std::abs(part.y()) > kstarCutCfgs.cKstarMaxRap) {
        continue;
      }
      LorentzVectorSetXYZM lResoSecondary, lDecayDaughter_bach, lResoKstar, lDaughterRot;

      const int pionWanted = (part.pdgCode() > 0) ? +kPiPlus : -kPiPlus;
      bool hasRightPion = false;
      bool hasK0sToPipi = false;
      for (const auto& d1 : part.template daughters_as<aod::McParticles>()) {
        const int pdg1 = d1.pdgCode();
        if (pdg1 == pionWanted) {
          lDecayDaughter_bach = LorentzVectorSetXYZM(d1.px(), d1.py(), d1.pz(), MassPionCharged);
          if (helicityCfgs.genKinematicsChecks) {
            if (lDecayDaughter_bach.pt() <= trackCutCfgs.cMinPtcut || std::abs(lDecayDaughter_bach.eta()) >= trackCutCfgs.cMaxEtacut) {
              continue;
            }
          }
          hasRightPion = true;
        } else if (std::abs(pdg1) == kPDGK0) {
          for (const auto& d2 : d1.template daughters_as<aod::McParticles>()) {
            if (std::abs(d2.pdgCode()) == kPDGK0s) {
              if (helicityCfgs.genKinematicsChecks) {
                if (d2.pt() <= secondaryCutsCfgs.cSecondaryPtMin || std::abs(d2.y()) >= secondaryCutsCfgs.cSecondaryRapidityMax) {
                  continue;
                }
              }
              bool seenPip = false, seenPim = false;
              for (const auto& d3 : d2.template daughters_as<aod::McParticles>()) {
                if (d3.pdgCode() == +kPiPlus) {
                  if (helicityCfgs.genKinematicsChecks) {
                    if (d3.pt() <= trackCutCfgs.cMinPtcut || std::abs(d3.eta()) >= trackCutCfgs.cMaxEtacut) {
                      continue;
                    }
                  }
                  seenPip = true;
                } else if (d3.pdgCode() == -kPiPlus) {
                  if (helicityCfgs.genKinematicsChecks) {
                    if (d3.pt() <= trackCutCfgs.cMinPtcut || std::abs(d3.eta()) >= trackCutCfgs.cMaxEtacut) {
                      continue;
                    }
                  }
                  seenPim = true;
                }
              }
              if (seenPip && seenPim) {
                lResoSecondary = LorentzVectorSetXYZM(d2.px(), d2.py(), d2.pz(), MassK0Short);
                hasK0sToPipi = true;
                break;
              }
            }
          }
        }
        if (hasRightPion && hasK0sToPipi) {
          break;
        }
      }

      if (!(hasRightPion && hasK0sToPipi)) {
        continue;
      }
      // true K*± four-momentum and rapidity from the daughters
      lResoKstar = lResoSecondary + lDecayDaughter_bach;
      if (std::abs(lResoKstar.Rapidity()) > kstarCutCfgs.cKstarMaxRap) {
        continue;
      }

      const auto mcid = part.mcCollisionId();
      if (!allowedMcIds.contains(mcid)) {
        continue;
      }

      auto iter = centTruthByAllowed.find(mcid);
      if (iter == centTruthByAllowed.end()) {
        continue;
      }

      const float lCentrality = iter->second;

      histos.fill(HIST("EffKstar/genKstar"), part.pt(), lCentrality);
      if (kstarCutCfgs.cGenPrim && part.vt() != 0) {
        continue;
      }
      histos.fill(HIST("EffKstar/genKstar_pri"), part.pt(), lCentrality); // To check the primary particle
      if (helicityCfgs.cCosWithKShot) {
        fillInvMass(lResoKstar, lCentrality, lResoSecondary, lDecayDaughter_bach, eventCutCfgs.confIsMix);
      } else {
        fillInvMass(lResoKstar, lCentrality, lDecayDaughter_bach, lResoSecondary, eventCutCfgs.confIsMix);
      }
    }
    sigLossDen = true;
    // To calculate the denominator -> To check the all the events have chk892
    for (auto const& part : mcParticles) {
      if (!part.has_mcCollision()) {
        continue;
      }
      if (std::abs(part.pdgCode()) != kKstarPlus) {
        continue;
      }
      if (std::abs(part.y()) > kstarCutCfgs.cKstarMaxRap) {
        continue;
      }

      const auto mcid = part.mcCollisionId();
      if (!refClassIds.contains(mcid)) {
        continue;
      }

      auto iter = refCentByMcId.find(mcid);
      if (iter == refCentByMcId.end()) {
        continue;
      }

      const float lCentrality = iter->second;

      histos.fill(HIST("Correction/sigLoss_den"), part.pt(), lCentrality);
      if (kstarCutCfgs.cGenPrim && part.vt() != 0) {
        continue;
      }
      histos.fill(HIST("Correction/sigLoss_den_pri"), part.pt(), lCentrality);
      LorentzVectorSetXYZM lResoSecondary, lDecayDaughter_bach, lResoKstar, lDaughterRot;
      const int pionWanted = (part.pdgCode() > 0) ? +kPiPlus : -kPiPlus;
      bool hasRightPion = false;
      bool hasK0sToPipi = false;
      for (const auto& d1 : part.template daughters_as<aod::McParticles>()) {
        const int pdg1 = d1.pdgCode();
        if (pdg1 == pionWanted) {
          lDecayDaughter_bach = LorentzVectorSetXYZM(d1.px(), d1.py(), d1.pz(), MassPionCharged);
          if (helicityCfgs.genKinematicsChecks) {
            if (lDecayDaughter_bach.pt() <= trackCutCfgs.cMinPtcut || std::abs(lDecayDaughter_bach.eta()) >= trackCutCfgs.cMaxEtacut) {
              continue;
            }
          }
          hasRightPion = true;
        } else if (std::abs(pdg1) == kPDGK0) {
          for (const auto& d2 : d1.template daughters_as<aod::McParticles>()) {
            if (std::abs(d2.pdgCode()) == kPDGK0s) {
              if (helicityCfgs.genKinematicsChecks) {
                if (d2.pt() <= secondaryCutsCfgs.cSecondaryPtMin || std::abs(d2.eta()) >= secondaryCutsCfgs.cSecondaryRapidityMax) {
                  continue;
                }
              }
              bool seenPip = false, seenPim = false;
              for (const auto& d3 : d2.template daughters_as<aod::McParticles>()) {
                if (d3.pdgCode() == +kPiPlus) {
                  if (helicityCfgs.genKinematicsChecks) {
                    if (d3.pt() <= trackCutCfgs.cMinPtcut || std::abs(d3.eta()) >= trackCutCfgs.cMaxEtacut) {
                      continue;
                    }
                  }
                  seenPip = true;
                } else if (d3.pdgCode() == -kPiPlus) {
                  if (helicityCfgs.genKinematicsChecks) {
                    if (d3.pt() <= trackCutCfgs.cMinPtcut || std::abs(d3.eta()) >= trackCutCfgs.cMaxEtacut) {
                      continue;
                    }
                  }
                  seenPim = true;
                }
              }
              if (seenPip && seenPim) {
                lResoSecondary = LorentzVectorSetXYZM(d2.px(), d2.py(), d2.pz(), MassK0Short);
                hasK0sToPipi = true;
                break;
              }
            }
          }
        }
        if (hasRightPion && hasK0sToPipi) {
          break;
        }
      }

      if (!(hasRightPion && hasK0sToPipi)) {
        continue;
      }
      // true K*± four-momentum and rapidity from the daughters
      lResoKstar = lResoSecondary + lDecayDaughter_bach;
      if (std::abs(lResoKstar.Rapidity()) > kstarCutCfgs.cKstarMaxRap) {
        continue;
      }
      if (helicityCfgs.cCosWithKShot) {
        fillInvMass(lResoKstar, lCentrality, lResoSecondary, lDecayDaughter_bach, eventCutCfgs.confIsMix);
      } else {
        fillInvMass(lResoKstar, lCentrality, lDecayDaughter_bach, lResoSecondary, eventCutCfgs.confIsMix);
      }
    }

    currentIsGen = false;
    // To store the recoKstar
    for (const auto& v0 : v0s) {
      auto coll = v0.template collision_as<MCEventCandidates>();

      if (!coll.has_mcCollision()) {
        continue;
      }
      const auto mcid = coll.mcCollisionId();
      if (!allowedMcIds.contains(mcid)) {
        continue; // To check the event is allowed or not
      }

      const auto mccoll = coll.template mcCollision_as<soa::Join<aod::McCollisions, aod::McCentFT0Ms, aod::McCentFT0Cs>>();
      const float lCentrality = getCentrality(mccoll);
      auto posDauTrack = v0.template posTrack_as<MCTrackCandidates>();
      auto negDauTrack = v0.template negTrack_as<MCTrackCandidates>();

      auto trkppt = posDauTrack.pt();
      auto trknpt = negDauTrack.pt();
      auto istrkphasTOF = posDauTrack.hasTOF();
      auto istrknhasTOF = negDauTrack.hasTOF();
      auto trkpNSigmaPiTPC = posDauTrack.tpcNSigmaPi();
      auto trknNSigmaPiTPC = negDauTrack.tpcNSigmaPi();
      auto trkpNSigmaPiTOF = istrkphasTOF ? posDauTrack.tofNSigmaPi() : -999.;
      auto trknNSigmaPiTOF = istrknhasTOF ? negDauTrack.tofNSigmaPi() : -999.;

      if (isQaRequired) {
        // positive pion
        histos.fill(HIST("QAMC/before/trkppionTPCPID"), trkppt, trkpNSigmaPiTPC);
        if (istrkphasTOF) {
          histos.fill(HIST("QAMC/before/trkppionTOFPID"), trkppt, trkpNSigmaPiTOF);
          histos.fill(HIST("QAMC/before/trkppionTPCTOFPID"), trkpNSigmaPiTPC, trkpNSigmaPiTOF);
        }
        // negative pion
        histos.fill(HIST("QAMC/before/trknpionTPCPID"), trknpt, trknNSigmaPiTPC);
        if (istrknhasTOF) {
          histos.fill(HIST("QAMC/before/trknpionTOFPID"), trknpt, trknNSigmaPiTOF);
          histos.fill(HIST("QAMC/before/trknpionTPCTOFPID"), trknNSigmaPiTPC, trknNSigmaPiTOF);
        }
        // K0s
        histos.fill(HIST("QAMC/before/hDauDCASecondary"), v0.dcaV0daughters());
        histos.fill(HIST("QAMC/before/hDauPosDCAtoPVSecondary"), v0.dcapostopv());
        histos.fill(HIST("QAMC/before/hDauNegDCAtoPVSecondary"), v0.dcanegtopv());
        histos.fill(HIST("QAMC/before/hpT_Secondary"), v0.pt());
        histos.fill(HIST("QAMC/before/hy_Secondary"), v0.yK0Short());
        histos.fill(HIST("QAMC/before/hRadiusSecondary"), v0.v0radius());
        histos.fill(HIST("QAMC/before/hDCAtoPVSecondary"), v0.dcav0topv());
        histos.fill(HIST("QAMC/before/hCPASecondary"), v0.v0cosPA());
        histos.fill(HIST("QAMC/before/hInvmassSecondary"), v0.mK0Short());
        histos.fill(HIST("QAMC/before/hArmSecondary"), v0.alpha(), v0.qtarm());
        histos.fill(HIST("QAMC/before/hPropTauSecondary"), v0.distovertotmom(coll.posX(), coll.posY(), coll.posZ()) * MassK0Short);
      }

      if (!secondaryCutsCfgs.cfgByPassDauPIDSelection) {
        if (!selectionPIDK0sDau(posDauTrack)) {
          continue;
        }
        if (!selectionPIDK0sDau(negDauTrack)) {
          continue;
        }
      }
      if (!selectionK0s(coll, v0)) {
        continue;
      }

      if (isQaRequired) {
        // positive pion
        histos.fill(HIST("QAMC/after/trkppionTPCPID"), trkppt, trkpNSigmaPiTPC);
        if (istrkphasTOF) {
          histos.fill(HIST("QAMC/after/trkppionTOFPID"), trkppt, trkpNSigmaPiTOF);
          histos.fill(HIST("QAMC/after/trkppionTPCTOFPID"), trkpNSigmaPiTPC, trkpNSigmaPiTOF);
        }
        // negative pion
        histos.fill(HIST("QAMC/after/trknpionTPCPID"), trknpt, trknNSigmaPiTPC);
        if (istrknhasTOF) {
          histos.fill(HIST("QAMC/after/trknpionTOFPID"), trknpt, trknNSigmaPiTOF);
          histos.fill(HIST("QAMC/after/trknpionTPCTOFPID"), trknNSigmaPiTPC, trknNSigmaPiTOF);
        }
        // K0s
        histos.fill(HIST("QAMC/after/hDauDCASecondary"), v0.dcaV0daughters());
        histos.fill(HIST("QAMC/after/hDauPosDCAtoPVSecondary"), v0.dcapostopv());
        histos.fill(HIST("QAMC/after/hDauNegDCAtoPVSecondary"), v0.dcanegtopv());
        histos.fill(HIST("QAMC/after/hpT_Secondary"), v0.pt());
        histos.fill(HIST("QAMC/after/hy_Secondary"), v0.yK0Short());
        histos.fill(HIST("QAMC/after/hRadiusSecondary"), v0.v0radius());
        histos.fill(HIST("QAMC/after/hDCAtoPVSecondary"), v0.dcav0topv());
        histos.fill(HIST("QAMC/after/hCPASecondary"), v0.v0cosPA());
        histos.fill(HIST("QAMC/after/hInvmassSecondary"), v0.mK0Short());
        histos.fill(HIST("QAMC/after/hArmSecondary"), v0.alpha(), v0.qtarm());
        histos.fill(HIST("QAMC/after/hPropTauSecondary"), v0.distovertotmom(coll.posX(), coll.posY(), coll.posZ()) * MassK0Short);
      }

      auto trks = tracks.sliceBy(perCollision, v0.collisionId()); // Grouping the tracks with the v0s, means only those tracks that belong to the same collision as v0
      for (const auto& bTrack : trks) {
        if (bTrack.collisionId() != v0.collisionId()) {
          continue;
        }
        if (!trackCut(bTrack)) {
          continue;
        }
        if (!selectionPIDPion<true>(bTrack)) {
          continue;
        }
        LorentzVectorSetXYZM lResoSecondary, lDecayDaughter_bach, lResoKstar, lDaughterRot;

        lResoSecondary = LorentzVectorSetXYZM(v0.px(), v0.py(), v0.pz(), MassK0Short);
        lDecayDaughter_bach = LorentzVectorSetXYZM(bTrack.px(), bTrack.py(), bTrack.pz(), MassPionCharged);
        lResoKstar = lResoSecondary + lDecayDaughter_bach;

        const double ptreco = lResoKstar.Pt();
        const double yreco = lResoKstar.Rapidity();
        if (isQaRequired) {
          histos.fill(HIST("QAMC/before/KstarRapidity"), yreco);
          histos.fill(HIST("QAMC/before/kstarinvmass"), lResoKstar.M());
        }

        if (std::abs(yreco) > kstarCutCfgs.cKstarMaxRap) {
          continue;
        }
        if (isQaRequired) {
          histos.fill(HIST("QAMC/after/KstarRapidity"), yreco);
          histos.fill(HIST("QAMC/after/kstarinvmass"), lResoKstar.M());
        }
        if (mcCfgs.doMcClosure) {
          // For MC clousre test
          mcClosure = true;
          if (helicityCfgs.cCosWithKShot) {
            fillInvMass(lResoKstar, lCentrality, lResoSecondary, lDecayDaughter_bach, eventCutCfgs.confIsMix);
          } else {
            fillInvMass(lResoKstar, lCentrality, lDecayDaughter_bach, lResoSecondary, eventCutCfgs.confIsMix);
          }
        }
        mcClosure = false;
        // Since we are doing the MC study and we know about the PDG code of each particle let's try to check the things which we have
        if (!v0.has_mcParticle() || !bTrack.has_mcParticle()) {
          continue;
        }
        auto mcK0s = v0.template mcParticle_as<MCTrueTrackCandidates>(); // To get the MC truth particle corressponds to the V0 candidate
        auto mcPi = bTrack.template mcParticle_as<MCTrueTrackCandidates>();
        if (std::abs(mcK0s.pdgCode()) != kPDGK0s) {
          continue;
        }
        if (std::abs(mcPi.pdgCode()) != kPiPlus) {
          continue;
        }
        MCTrueTrackCandidates::iterator kstarFromPi;
        bool havePiKstar = false;
        // Loops over all the mother's of pions and check if this pion comming from a kstar
        for (const auto& m1 : mcPi.template mothers_as<MCTrueTrackCandidates>()) {
          if (std::abs(m1.pdgCode()) == kKstarPlus) {
            kstarFromPi = m1;
            havePiKstar = true;
            break;
          }
        }
        if (!havePiKstar) {
          continue;
        }
        // Loops over all the mother's of K0s and check if this K0s comming from a kstar and also share the smae mother as of the pion
        bool shareSameKstar = false;
        for (const auto& m1 : mcK0s.template mothers_as<MCTrueTrackCandidates>()) {
          if (std::abs(m1.pdgCode()) == kPDGK0) {
            for (const auto& m2 : m1.template mothers_as<MCTrueTrackCandidates>()) {
              if (m2.globalIndex() == kstarFromPi.globalIndex()) {
                shareSameKstar = true;
                break;
              }
            }
            if (shareSameKstar) {
              break;
            }
          }
        }
        if (!shareSameKstar) {
          continue;
        }
        // primary (vt == 0) reconstructed K* only, same definition as genKstar_pri
        if (kstarCutCfgs.cRecoPrim && kstarFromPi.vt() != 0) {
          continue;
        }
        // QA after selection + PDG check: bachelor pi and K0s from the same chK*(892)
        if (isQaRequired) {
          // bachelor pion
          auto trkbpt = bTrack.pt();
          auto istrkbhasTOF = bTrack.hasTOF();
          auto trkbNSigmaPiTPC = bTrack.tpcNSigmaPi();
          auto trkbNSigmaPiTOF = istrkbhasTOF ? tofNSigmaPiCorr<true>(bTrack) : -999.f;
          histos.fill(HIST("QAMC/afterPDG/trkbpionTPCPID"), trkbpt, trkbNSigmaPiTPC);
          histos.fill(HIST("QAMC/afterPDG/trkbpionTPCPIDCent"), lCentrality, trkbpt, trkbNSigmaPiTPC);
          if (istrkbhasTOF) {
            histos.fill(HIST("QAMC/afterPDG/trkbpionTOFPID"), trkbpt, trkbNSigmaPiTOF);
            histos.fill(HIST("QAMC/afterPDG/trkbpionTOFPIDCent"), lCentrality, trkbpt, trkbNSigmaPiTOF);
            histos.fill(HIST("QAMC/afterPDG/trkbpionTPCTOFPID"), trkbNSigmaPiTPC, trkbNSigmaPiTOF);
          }
          histos.fill(HIST("QAMC/afterPDG/trkbpionpT"), trkbpt);
          histos.fill(HIST("QAMC/afterPDG/trkbpionDCAxy"), bTrack.dcaXY());
          histos.fill(HIST("QAMC/afterPDG/trkbpionDCAz"), bTrack.dcaZ());

          // K0s daughters
          histos.fill(HIST("QAMC/afterPDG/trkppionTPCPID"), trkppt, trkpNSigmaPiTPC);
          if (istrkphasTOF) {
            histos.fill(HIST("QAMC/afterPDG/trkppionTOFPID"), trkppt, trkpNSigmaPiTOF);
            histos.fill(HIST("QAMC/afterPDG/trkppionTPCTOFPID"), trkpNSigmaPiTPC, trkpNSigmaPiTOF);
          }
          histos.fill(HIST("QAMC/afterPDG/trknpionTPCPID"), trknpt, trknNSigmaPiTPC);
          if (istrknhasTOF) {
            histos.fill(HIST("QAMC/afterPDG/trknpionTOFPID"), trknpt, trknNSigmaPiTOF);
            histos.fill(HIST("QAMC/afterPDG/trknpionTPCTOFPID"), trknNSigmaPiTPC, trknNSigmaPiTOF);
          }

          // K0s
          histos.fill(HIST("QAMC/afterPDG/hDauDCASecondary"), v0.dcaV0daughters());
          histos.fill(HIST("QAMC/afterPDG/hDauPosDCAtoPVSecondary"), v0.dcapostopv());
          histos.fill(HIST("QAMC/afterPDG/hDauNegDCAtoPVSecondary"), v0.dcanegtopv());
          histos.fill(HIST("QAMC/afterPDG/hpT_Secondary"), v0.pt());
          histos.fill(HIST("QAMC/afterPDG/hy_Secondary"), v0.yK0Short());
          histos.fill(HIST("QAMC/afterPDG/hRadiusSecondary"), v0.v0radius());
          histos.fill(HIST("QAMC/afterPDG/hDCAtoPVSecondary"), v0.dcav0topv());
          histos.fill(HIST("QAMC/afterPDG/hCPASecondary"), v0.v0cosPA());
          histos.fill(HIST("QAMC/afterPDG/hInvmassSecondary"), v0.mK0Short());
          histos.fill(HIST("QAMC/afterPDG/hArmSecondary"), v0.alpha(), v0.qtarm());
          histos.fill(HIST("QAMC/afterPDG/hPropTauSecondary"), v0.distovertotmom(coll.posX(), coll.posY(), coll.posZ()) * MassK0Short);

          // chK*(892)
          histos.fill(HIST("QAMC/afterPDG/KstarRapidity"), yreco);
          histos.fill(HIST("QAMC/afterPDG/kstarinvmass"), lResoKstar.M());
        }

        histos.fill(HIST("EffKstar/recoKstar"), ptreco, lCentrality);
        if (helicityCfgs.cCosWithKShot) {
          fillInvMass(lResoKstar, lCentrality, lResoSecondary, lDecayDaughter_bach, eventCutCfgs.confIsMix);
        } else {
          fillInvMass(lResoKstar, lCentrality, lDecayDaughter_bach, lResoSecondary, eventCutCfgs.confIsMix);
        }
        histos.fill(HIST("MCReco/hInvmass_Kstar_true"), lCentrality, ptreco, lResoKstar.M());
      }
    }
    // To calculate the event losses to store the generated KstartPlus --> To check the number of events remains after passing all the event selection criteria for chk892
    for (auto const& part : mcParticles) {
      if (!part.has_mcCollision()) {
        continue;
      }
      if (std::abs(part.pdgCode()) != kKstarPlus) {
        continue;
      }
      if (std::abs(part.y()) > kstarCutCfgs.cKstarMaxRap) {
        continue;
      }

      const auto mcid = part.mcCollisionId();
      if (!allowedMcIds.contains(mcid)) {
        continue;
      }

      auto iter = centTruthByAllowed.find(mcid);
      if (iter == centTruthByAllowed.end()) {
        continue;
      }

      const float lCentrality = iter->second;

      histos.fill(HIST("Correction/sigLoss_num"), part.pt(), lCentrality);
      if (kstarCutCfgs.cGenPrim && part.vt() != 0) {
        continue;
      }
      histos.fill(HIST("Correction/sigLoss_num_pri"), part.pt(), lCentrality);
    }
    // To calculate the event fraction correction
    for (const auto& mcid : refClassIds) {
      histos.fill(HIST("Correction/EF_den"), refCentByMcId[mcid]);
    }
    for (const auto& mcid : allowedMcIds) {
      auto iter = centTruthByAllowed.find(mcid);
      if (iter == centTruthByAllowed.end()) {
        continue;
      }

      const float lCentrality = iter->second;
      histos.fill(HIST("Correction/EF_num"), lCentrality);
    }

    for (auto const& mcc : mccolls) {
      const auto mcid = mcc.globalIndex();

      histos.fill(HIST("Correction/hNEventsMCTruth"), 1.0);

      bool passZvtx = true;
      if (cfgTruthIncludeZvtx && std::abs(mcc.posZ()) > eventCutCfgs.confEvtZvtx) {
        passZvtx = false;
      }
      if (passZvtx) {
        histos.fill(HIST("Correction/hNEventsMCTruth"), 2.0);

        auto partsThisMc = mcParticles.sliceBy(perMCCollision, mcid);
        if (pwglf::isINELgtNmc(partsThisMc, 0, pdg)) {
          histos.fill(HIST("Correction/hNEventsMCTruth"), 3.0);
        }
      }
      if (allowedMcIds.contains(mcid)) {
        histos.fill(HIST("Correction/hNEventsMCTruth"), 4.0);
      }
    }
  }
  PROCESS_SWITCH(Chargedkstaranalysis, processMC, "Process Event for MC", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<Chargedkstaranalysis>(cfgc)};
}
