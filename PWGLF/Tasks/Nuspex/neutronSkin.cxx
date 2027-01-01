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
///
/// \file neutronSkin.cxx
/// \brief Task to study neutron skin effects with comprehensive efficiency analysis
/// \author DongJo Kim, Jasper Parkkila, Bong-Hwi Lim (djkim@cern.ch, jparkkil@cern.ch, bong-hwi.lim@cern.ch)
/// \since March 2024

// ============================================================================
// INCLUDES
// ============================================================================
#include "PWGLF/DataModel/LFHighPtTrackTables.h"
#include "PWGLF/Utils/collisionCuts.h"

#include "Common/CCDB/RCTSelectionFlags.h"
#include "Common/Core/TrackSelection.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CommonConstants/MathConstants.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/CompactTHnSparse.h>
#include <Framework/Configurable.h>
#include <Framework/DataTypes.h>
#include <Framework/Expressions.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/runDataProcessing.h>

#include <TPDGCode.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>

// ============================================================================
// USING STATEMENTS
// ============================================================================
using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::soa;
using namespace o2::aod::rctsel;
using namespace o2::constants::physics;
namespace highpt = o2::aod::lfhighpt;

// ============================================================================
// TASK STRUCT
// ============================================================================
struct NeutronSkinTask {
  // ==========================================================================
  // SERVICES & CONSTANTS
  // ==========================================================================
  Service<o2::framework::O2DatabasePDG> pdg{};

  static constexpr std::array<double, 94> PttJacek = {
    0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45,
    0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95,
    1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9,
    2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.2, 3.4, 3.6, 3.8,
    4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 8.0, 9.0, 10.0,
    11.0, 12.0, 13.0, 14.0, 15.0, 16.0, 18.0, 20.0, 22.0, 24.0,
    26.0, 28.0, 30.0, 32.0, 34.0, 36.0, 40.0, 45.0, 50.0, 60.0,
    70.0, 80.0, 90.0, 100.0, 110.0, 120.0, 130.0, 140.0, 150.0, 160.0,
    170.0, 180.0, 190.0, 200.0, 210.0, 220.0, 230.0, 240.0, 250.0, 260.0,
    270.0, 280.0, 290.0, 300.0};

  static constexpr double ChargeThreshold = 3.0; // PDG charge units: 3 = |e|
  static constexpr float NoChi2Cut = 999.f;
  static constexpr double EdgeTolerance = 1e-4;

  // ==========================================================================
  // THNSPARSE AXIS ENUMERATION
  // ==========================================================================
  enum class PtSparseAxis : int {
    kPt = 0,
    kCentrality = 1,
    kCharge = 2,
    kEtaSign = 3,
    kMcType = 4,
    kPhi = 5,
    kNAxes = 6
  };

  // ==========================================================================
  // HELPER FUNCTIONS: INDEX CONVERSION
  // ==========================================================================
  inline int getChargeIndex(int sign) const
  {
    return (sign > 0) ? 1 : 0; // 0=negative, 1=positive
  }

  inline int getEtaSignIndex(double eta) const
  {
    return (eta > 0) ? 1 : 0; // 0=negative eta, 1=positive eta
  }

  inline int getMcTypeIndex(bool isGenerated) const
  {
    return isGenerated ? 1 : 0; // 0=Reconstructed, 1=Generated
  }

  // ==========================================================================
  // CONFIGURABLES
  // ==========================================================================
  ConfigurableAxis axisPt{"axisPt", std::vector<double>(PttJacek.begin(), PttJacek.end()), "pT axis"};
  ConfigurableAxis axisMultiplicity{"axisMultiplicity", {VARIABLE_WIDTH, 0, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100}, "multiplicity / centrality axis"};
  ConfigurableAxis axisPhi{"axisPhi", {40, 0, o2::constants::math::TwoPI}, "phi axis (rad)"};

  // Track momentum resolution histograms
  Configurable<bool> cfgFillSigma1Pt{"cfgFillSigma1Pt", false, "Fill hSigma1Pt: q/pT vs sigma(1/pT) (requires TracksCov)"};
  Configurable<bool> cfgFillInvPtResidual{"cfgFillInvPtResidual", false, "Fill hInvPtResidual and hInvPtPull: q/pT minus generated q/pT (processMC only)"};
  Configurable<bool> cfgFillInvPtTpcDelta{"cfgFillInvPtTpcDelta", false, "Fill hInvPtTpcDelta: 1/pT at the TPC inner wall minus 1/pT of the full track"};
  Configurable<float> cfgResolutionMinPt{"cfgResolutionMinPt", 5.0f, "Min track pT for hSigma1Pt and hInvPtTpcDelta"};
  ConfigurableAxis axisQoverPt{"axisQoverPt",
                               {VARIABLE_WIDTH,
                                -0.2, -0.19, -0.18, -0.17, -0.16, -0.15, -0.14, -0.13, -0.12, -0.11, -0.1, -0.095,
                                -0.09, -0.085, -0.08, -0.075, -0.07, -0.065, -0.06, -0.055, -0.05, -0.045, -0.04, -0.039,
                                -0.038, -0.037, -0.036, -0.035, -0.034, -0.033, -0.032, -0.031, -0.03, -0.029, -0.028, -0.027,
                                -0.026, -0.025, -0.024, -0.023, -0.022, -0.021, -0.02, -0.019, -0.018, -0.017, -0.016, -0.015,
                                -0.014, -0.013, -0.012, -0.011, -0.01, -0.009, -0.008, -0.007, -0.006, -0.005, -0.004, -0.003,
                                -0.002, -0.001, 0, 0.001, 0.002, 0.003, 0.004, 0.005, 0.006, 0.007, 0.008, 0.009,
                                0.01, 0.011, 0.012, 0.013, 0.014, 0.015, 0.016, 0.017, 0.018, 0.019, 0.02, 0.021,
                                0.022, 0.023, 0.024, 0.025, 0.026, 0.027, 0.028, 0.029, 0.03, 0.031, 0.032, 0.033,
                                0.034, 0.035, 0.036, 0.037, 0.038, 0.039, 0.04, 0.045, 0.05, 0.055, 0.06, 0.065,
                                0.07, 0.075, 0.08, 0.085, 0.09, 0.095, 0.1, 0.11, 0.12, 0.13, 0.14, 0.15,
                                0.16, 0.17, 0.18, 0.19, 0.2},
                               "q/pT axis (c/GeV)"};
  ConfigurableAxis axisSigma1Pt{"axisSigma1Pt",
                                {VARIABLE_WIDTH,
                                 0, 0.0001, 0.000125, 0.00015, 0.0002, 0.00025, 0.0003, 0.0004, 0.0005, 0.0006, 0.0008, 0.001,
                                 0.00125, 0.0015, 0.002, 0.0025, 0.003, 0.004, 0.005, 0.006, 0.008, 0.01, 0.015, 0.02,
                                 0.03, 0.05, 0.1},
                                "sigma(1/pT) axis (c/GeV)"};
  ConfigurableAxis axisInvPtResidual{"axisInvPtResidual",
                                     {VARIABLE_WIDTH,
                                      -0.5, -0.4, -0.3, -0.2, -0.1, -0.09, -0.08, -0.07, -0.06, -0.05, -0.045, -0.04,
                                      -0.035, -0.03, -0.025, -0.02, -0.018, -0.016, -0.014, -0.012, -0.01, -0.009, -0.008, -0.007,
                                      -0.006, -0.005, -0.0045, -0.004, -0.0035, -0.003, -0.0025, -0.002, -0.0018, -0.0016, -0.0014, -0.0012,
                                      -0.001, -0.0008, -0.0006, -0.0004, -0.0002, 0, 0.0002, 0.0004, 0.0006, 0.0008, 0.001, 0.0012,
                                      0.0014, 0.0016, 0.0018, 0.002, 0.0025, 0.003, 0.0035, 0.004, 0.0045, 0.005, 0.006, 0.007,
                                      0.008, 0.009, 0.01, 0.012, 0.014, 0.016, 0.018, 0.02, 0.025, 0.03, 0.035, 0.04,
                                      0.045, 0.05, 0.06, 0.07, 0.08, 0.09, 0.1, 0.2, 0.3, 0.4, 0.5},
                                     "q/pT residual axis (c/GeV)"};
  ConfigurableAxis axisPull{"axisPull", {100, -10, 10}, "q/pT pull axis"};
  ConfigurableAxis axisInvPtTpcDelta{"axisInvPtTpcDelta", {100, -0.1, 0.1}, "TPC inner wall minus full track q/pT axis (c/GeV)"};
  ConfigurableAxis axisPtResolution{"axisPtResolution", {VARIABLE_WIDTH, 5, 7, 10, 15, 20, 30, 45, 60, 80, 100, 150, 200, 300}, "coarse pT axis of the resolution histograms"};

  // Event cuts
  Configurable<int> cfgAcceptSplitCollisions{"cfgAcceptSplitCollisions", 0, "0: only look at mcCollisions that are not split; 1: accept split mcCollisions, 2: accept split mcCollisions but only look at the first reco collision associated with it"};

  struct : ConfigurableGroup {
    Configurable<float> cfgEvtZvtx{"cfgEvtZvtx", 10.f, "Evt sel: Max. z-Vertex (cm)"};
    Configurable<float> cfgCentMin{"cfgCentMin", 0.0f, "Min centrality"};
    Configurable<float> cfgCentMax{"cfgCentMax", 100.0f, "Max centrality"};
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
    Configurable<bool> cfgEvtCollInTimeRangeStandard{"cfgEvtCollInTimeRangeStandard", false, "Evt sel: apply NoCollInTimeRangeStandard"};
    Configurable<bool> cfgEvtRun2AliEventCuts{"cfgEvtRun2AliEventCuts", true, "Evt sel: apply Run2 Ali event cuts"};
    Configurable<bool> cfgEvtRun2INELgtZERO{"cfgEvtRun2INELgtZERO", false, "Evt sel: apply Run2 INEL>0 event cuts"};
    Configurable<bool> cfgEvtUseRCTFlagChecker{"cfgEvtUseRCTFlagChecker", false, "Evt sel: use RCT flag checker"};
    Configurable<std::string> cfgEvtRCTFlagCheckerLabel{"cfgEvtRCTFlagCheckerLabel", "CBT_hadronPID", "Evt sel: RCT flag checker label"};
    Configurable<bool> cfgEvtRCTFlagCheckerZDCCheck{"cfgEvtRCTFlagCheckerZDCCheck", false, "Evt sel: RCT flag checker ZDC check"};
    Configurable<bool> cfgEvtRCTFlagCheckerLimitAcceptAsBad{"cfgEvtRCTFlagCheckerLimitAcceptAsBad", false, "Evt sel: RCT flag checker treat Limited Acceptance As Bad"};
    Configurable<bool> cfgEvtGoodITSLayersAll{"cfgEvtGoodITSLayersAll", true, "Evt sel: cut time intervals with dead ITS staves"};
  } EventCuts;

  // Track selections
  struct : ConfigurableGroup {
    Configurable<float> cfgMinPt{"cfgMinPt", 0.6, "Track minimum pt cut"};
    Configurable<float> cfgMaxPt{"cfgMaxPt", 300.0f, "Maximum transverse momentum"};
    Configurable<float> cfgEtaMin{"cfgEtaMin", -1.0f, "Minimum pseudorapidity"};
    Configurable<float> cfgEtaMax{"cfgEtaMax", 1.0f, "Maximum pseudorapidity"};
    Configurable<bool> cfgPrimaryTrack{"cfgPrimaryTrack", false, "Primary track selection"};
    Configurable<bool> cfgGlobalWoDCATrack{"cfgGlobalWoDCATrack", false, "Global track selection without DCA"};
    Configurable<bool> cfgGlobalTrack{"cfgGlobalTrack", true, "Global track selection"};
    Configurable<bool> cfgPVContributor{"cfgPVContributor", false, "PV contributor track selection"};
    Configurable<bool> cfgpTdepDCAxyCut{"cfgpTdepDCAxyCut", false, "pT-dependent DCAxy cut"};
    Configurable<int> cfgITScluster{"cfgITScluster", 0, "Number of ITS cluster"};
    Configurable<int> cfgTPCcluster{"cfgTPCcluster", 0, "Number of TPC cluster"};
    Configurable<int> cfgTPCCrossedRows{"cfgTPCCrossedRows", 0, "Number of TPC crossed rows"};
    Configurable<float> cfgRatioTPCRowsOverFindableCls{"cfgRatioTPCRowsOverFindableCls", 0.0f, "TPC Crossed Rows to Findable Clusters"};
    Configurable<float> cfgITSChi2NCl{"cfgITSChi2NCl", 999.0, "ITS Chi2/NCl"};
    Configurable<float> cfgTPCChi2NCl{"cfgTPCChi2NCl", 999.0, "TPC Chi2/NCl"};
    Configurable<bool> cfgUseTPCRefit{"cfgUseTPCRefit", false, "Require TPC Refit"};
    Configurable<bool> cfgUseITSRefit{"cfgUseITSRefit", false, "Require ITS Refit"};
    Configurable<bool> cfgHasITS{"cfgHasITS", false, "Require ITS"};
    Configurable<bool> cfgHasTPC{"cfgHasTPC", false, "Require TPC"};
    Configurable<bool> cfgHasTOF{"cfgHasTOF", false, "Require TOF"};
    Configurable<float> cfgMaxbDCArToPVcut{"cfgMaxbDCArToPVcut", 0.5, "Track DCAr cut to PV Maximum"};
    Configurable<float> cfgMaxbDCAzToPVcut{"cfgMaxbDCAzToPVcut", 1.0, "Track DCAz cut to PV Maximum"};
    Configurable<float> cfgPIDnSigmaCut{"cfgPIDnSigmaCut", 3.0, "PID nSigma cut"};
  } TrackCuts;

  // What the producer of the stored table was run with; the table itself does not carry it
  struct : ConfigurableGroup {
    Configurable<float> cfgTableMinPt{"cfgTableMinPt", 5.f, "processDerived: minimum pT of the stored tracks"};
    Configurable<float> cfgTableMaxEta{"cfgTableMaxEta", 1.f, "processDerived: maximum |eta| of the stored tracks"};
    Configurable<float> cfgTableMaxDCAxy{"cfgTableMaxDCAxy", 0.05f, "processDerived: maximum |DCAxy| of the stored tracks (cm)"};
    Configurable<float> cfgTableMaxDCAz{"cfgTableMaxDCAz", 1.f, "processDerived: maximum |DCAz| of the stored tracks (cm)"};
    Configurable<float> cfgTableMaxZvtx{"cfgTableMaxZvtx", 12.f, "processDerived: maximum |z-vertex| of the stored events (cm)"};
    Configurable<float> cfgTableCentMin{"cfgTableCentMin", 0.f, "processDerived: minimum centrality of the stored events"};
    Configurable<float> cfgTableCentMax{"cfgTableCentMax", 80.f, "processDerived: maximum centrality of the stored events"};
    Configurable<int> cfgTableAcceptSplitCollisions{"cfgTableAcceptSplitCollisions", 0, "processDerivedMC: cfgAcceptSplitCollisions of the producer"};
  } TableLimits;

  Configurable<bool> applyMCStudy{"applyMCStudy", false, "Apply MC study"};
  Configurable<bool> debugMode{"debugMode", false, "Debug mode"};

  // ==========================================================================
  // HELPER OBJECTS
  // ==========================================================================
  o2::analysis::CollisonCuts colCuts;
  RCTFlagsChecker rctChecker;
  uint8_t requiredEventBits = 0; // stored event bits that processDerived requires

  // ==========================================================================
  // DATA TYPE DEFINITIONS
  // ==========================================================================
  // Run3 types
  using CollisionCandidates = soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Ms, aod::CentFT0Cs, aod::CentFT0As>;
  using TrackCandidates = soa::Join<aod::FullTracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection>;
  using TrackCandidatesCov = soa::Join<TrackCandidates, aod::TracksCov>;
  using TrackCandidatesPID = soa::Join<TrackCandidatesCov, aod::pidTPCPi>;

  // Run2 types
  using CollisionRun2Candidates = soa::Join<aod::Collisions, aod::EvSels, aod::CentRun2V0Ms>;
  using BCsWithRun2Info = soa::Join<aod::BCs, aod::Run2BCInfos, aod::Timestamps>;

  // MC types
  using MCCollisionCandidates = soa::Join<CollisionCandidates, aod::McCollisionLabel>;
  using MCTrackCandidates = soa::Join<TrackCandidatesCov, aod::McTrackLabel>;
  using MCTrackCandidatesPID = soa::Join<MCTrackCandidates, aod::pidTPCPi>;
  using MCRun2CollisionCandidates = soa::Join<CollisionRun2Candidates, aod::McCollisionLabel>;

  // Filter declarations
  Filter cfCollisionFilter = (nabs(aod::collision::posZ) < EventCuts.cfgEvtZvtx);
  Filter cfTrackFilter = (aod::track::pt >= TrackCuts.cfgMinPt) &&
                         (aod::track::pt <= TrackCuts.cfgMaxPt) &&
                         (aod::track::eta >= TrackCuts.cfgEtaMin) &&
                         (aod::track::eta <= TrackCuts.cfgEtaMax);

  // Preslices
  Preslice<TrackCandidates> perCollision = aod::track::collisionId;
  Preslice<TrackCandidatesPID> perCollisionPID = aod::track::collisionId;

  // Histogram Registry
  HistogramRegistry registry{
    "registry",
    {{"hZVertexMC", "MC Z vertex distribution;Z vertex (cm);Centrality (%)", {HistType::kTH2F, {{200, -20, 20}, {axisMultiplicity}}}},
     {"hZVertexReco", "Reconstructed Z vertex distribution;Z vertex (cm);Centrality (%)", {HistType::kTH2F, {{200, -20, 20}, {axisMultiplicity}}}},
     {"hZVertexCorrelation", "Z vertex correlation;MC Z vertex (cm);Reco Z vertex (cm)", {HistType::kTH2F, {{200, -20, 20}, {200, -20, 20}}}}}};

  // THnSparse for pT analysis
  std::shared_ptr<CompactTHnSparse> hPtSparse; // 5D: pT × centrality × charge × eta_sign × mc_type

  // ==========================================================================
  // INITIALIZATION
  // ==========================================================================
  void init(InitContext const&)
  {
    if (debugMode) {
      LOGF(info, "Initializing NeutronSkinTask");
    }
    const bool isDerived = doprocessDerived || doprocessDerivedMC;
    if (isDerived) {
      if ((doprocessDerived && doprocessDerivedMC) || doprocessData || doprocessDataPtUncertainty || doprocessDataPID || doprocessDataRun2 || doprocessMC || doprocessMCPID || doprocessMCRun2) {
        LOGF(fatal, "processDerived and processDerivedMC read only the stored tables and cannot run together with another process function");
      }
      checkStoredTableSettings();
    }
    if (doprocessDataPtUncertainty && !doprocessData) {
      LOGF(fatal, "processDataPtUncertainty can only be used together with processData");
    }
    const bool isMc = doprocessMC || doprocessMCRun2 || doprocessMCPID || doprocessDerivedMC;
    if (cfgFillSigma1Pt && !(isMc || doprocessDataPtUncertainty || doprocessDataPID || doprocessDataRun2 || doprocessDerived)) {
      LOGF(fatal, "cfgFillSigma1Pt is on but nothing fills it: for data enable processDataPtUncertainty together with processData");
    }
    if (cfgFillInvPtResidual && !(doprocessMC || doprocessDerivedMC)) {
      LOGF(fatal, "cfgFillInvPtResidual is on but nothing fills it: only processMC and processDerivedMC do (not data, processMCPID or processMCRun2)");
    }
    if (cfgFillInvPtTpcDelta && !(isMc || doprocessData || doprocessDataPID || doprocessDataRun2 || doprocessDerived)) {
      LOGF(fatal, "cfgFillInvPtTpcDelta is on but nothing fills it: enable a data or MC process function");
    }

    // Initialize collision cuts
    if (!doprocessMCRun2 && !doprocessDataRun2) {
      colCuts.setCuts(EventCuts.cfgEvtZvtx, EventCuts.cfgEvtTriggerCheck, EventCuts.cfgEvtOfflineCheck, /*checkRun3*/ true, /*triggerTVXsel*/ false, EventCuts.cfgEvtOccupancyInTimeRangeMax, EventCuts.cfgEvtOccupancyInTimeRangeMin);
    } else {
      colCuts.setCuts(EventCuts.cfgEvtZvtx, EventCuts.cfgEvtTriggerCheck, EventCuts.cfgEvtOfflineCheck, false);
    }
    colCuts.init(&registry);
    colCuts.setTriggerTVX(EventCuts.cfgEvtTriggerTVXSel);
    colCuts.setApplyTFBorderCut(EventCuts.cfgEvtTFBorderCut);
    colCuts.setApplyITSTPCvertex(EventCuts.cfgEvtUseITSTPCvertex);
    colCuts.setApplyZvertexTimedifference(EventCuts.cfgEvtZvertexTimedifference);
    colCuts.setApplyPileupRejection(EventCuts.cfgEvtPileupRejection);
    colCuts.setApplyNoITSROBorderCut(EventCuts.cfgEvtNoITSROBorderCut);
    colCuts.setApplyCollInTimeRangeStandard(EventCuts.cfgEvtCollInTimeRangeStandard);
    colCuts.setApplyGoodITSLayersAll(EventCuts.cfgEvtGoodITSLayersAll);
    colCuts.setApplyRun2AliEventCuts(EventCuts.cfgEvtRun2AliEventCuts);
    colCuts.setApplyRun2INELgtZERO(EventCuts.cfgEvtRun2INELgtZERO);
    colCuts.printCuts();

    // Initialize RCT checker
    rctChecker.init(EventCuts.cfgEvtRCTFlagCheckerLabel, EventCuts.cfgEvtRCTFlagCheckerZDCCheck, EventCuts.cfgEvtRCTFlagCheckerLimitAcceptAsBad);

    // ==========================================================================
    // Initialize 6D THnSparse for pT analysis (with phi dimension)
    // ==========================================================================

    AxisSpec axisPtSparse{axisPt, "p_{T} (GeV/c)"};
    AxisSpec axisCentSparse{axisMultiplicity, "Centrality (%)"};
    AxisSpec axisChargeSparse{2, -0.5, 1.5, "Charge (0=neg, 1=pos)"};
    AxisSpec axisEtaSignSparse{2, -0.5, 1.5, "#eta sign (0=neg, 1=pos)"};
    AxisSpec axisMcTypeSparse{2, -0.5, 1.5, "Type (0=Rec, 1=Gen)"};
    AxisSpec axisPhiSparse{axisPhi, "#phi (rad)"};

    if (isMc) {
      // 6D THnSparse for MC (includes mc_type and phi dimensions)
      hPtSparse = registry.add<CompactTHnSparse>(
        "hPtSparse",
        "6D p_{T} analysis;p_{T} (GeV/c);Centrality (%);Charge;#eta sign;MC Type;#phi (rad)",
        HistType::kCompactTHnSparseD,
        {axisPtSparse, axisCentSparse, axisChargeSparse, axisEtaSignSparse, axisMcTypeSparse, axisPhiSparse});

      if (debugMode) {
        LOGF(info, "Created 6D THnSparse:");
        LOGF(info, "  pT: %d bins", hPtSparse->GetAxis(0)->GetNbins());
        LOGF(info, "  centrality: %d bins", hPtSparse->GetAxis(1)->GetNbins());
        LOGF(info, "  charge: %d bins", hPtSparse->GetAxis(2)->GetNbins());
        LOGF(info, "  eta_sign: %d bins", hPtSparse->GetAxis(3)->GetNbins());
        LOGF(info, "  mc_type: %d bins", hPtSparse->GetAxis(4)->GetNbins());
        LOGF(info, "  phi: %d bins", hPtSparse->GetAxis(5)->GetNbins());
      }
    } else {
      // 5D THnSparse for data (no mc_type dimension, but has phi)
      hPtSparse = registry.add<CompactTHnSparse>(
        "hPtSparse",
        "5D p_{T} analysis;p_{T} (GeV/c);Centrality (%);Charge;#eta sign;#phi (rad)",
        HistType::kCompactTHnSparseD,
        {axisPtSparse, axisCentSparse, axisChargeSparse, axisEtaSignSparse, axisPhiSparse});
    }
    if (isDerived) {
      hPtSparse->Sumw2(); // the stored tracks can carry a prescale weight
    }

    // Add basic eta histograms separately
    if (isMc) {
      registry.add("hEtaGen", "Generated #eta (all);#eta;Centrality (%);Counts",
                   {HistType::kTH2F, {AxisSpec(100, -1, 1), AxisSpec(axisMultiplicity)}});
    }
    registry.add("hEtaRec", "Reconstructed #eta (all);#eta;Centrality (%);Counts",
                 {HistType::kTH2F, {AxisSpec(100, -1, 1), AxisSpec(axisMultiplicity)}});

    // Add pT uncertainty histograms
    registry.add("hPtUncertainty", "Track p_{T} uncertainty;p_{T} (GeV/c);Centrality (%);#sigma(p_{T})/p_{T}",
                 {HistType::kTH3F, {AxisSpec(axisPt), AxisSpec(axisMultiplicity), AxisSpec(100, 0, 10)}});
    registry.add("hPtUncertaintyPos", "Track p_{T} uncertainty (positive);p_{T} (GeV/c);Centrality (%);#sigma(p_{T})/p_{T}",
                 {HistType::kTH3F, {AxisSpec(axisPt), AxisSpec(axisMultiplicity), AxisSpec(100, 0, 10)}});
    registry.add("hPtUncertaintyNeg", "Track p_{T} uncertainty (negative);p_{T} (GeV/c);Centrality (%);#sigma(p_{T})/p_{T}",
                 {HistType::kTH3F, {AxisSpec(axisPt), AxisSpec(axisMultiplicity), AxisSpec(100, 0, 10)}});

    // Add track momentum resolution histograms
    AxisSpec axisPtReso{axisPtResolution, "p_{T} (GeV/c)"};
    if (cfgFillSigma1Pt) {
      auto hSigma1Pt = registry.add<CompactTHnSparse>("hSigma1Pt", "q/p_{T} vs #sigma(1/p_{T});q/p_{T} (c/GeV);#sigma(1/p_{T}) (c/GeV);Centrality (%);#eta sign;#phi (rad)",
                                                      {HistType::kCompactTHnSparseD, {{axisQoverPt, "q/p_{T} (c/GeV)"}, {axisSigma1Pt, "#sigma(1/p_{T}) (c/GeV)"}, axisCentSparse, axisEtaSignSparse, axisPhiSparse}});
      if (isDerived) {
        hSigma1Pt->Sumw2();
      }
    }
    if (cfgFillInvPtResidual) {
      AxisSpec axisResidual{axisInvPtResidual, "q/p_{T} - q/p_{T}^{gen} (c/GeV)"};
      auto hInvPtResidual = registry.add<CompactTHnSparse>("hInvPtResidual", "q/p_{T} residual;q/p_{T} - q/p_{T}^{gen} (c/GeV);p_{T}^{gen} (GeV/c);Centrality (%);Generated charge;#eta sign;#phi (rad)",
                                                           {HistType::kCompactTHnSparseD, {axisResidual, axisPtReso, axisCentSparse, axisChargeSparse, axisEtaSignSparse, axisPhiSparse}});
      auto hInvPtPull = registry.add<CompactTHnSparse>("hInvPtPull", "q/p_{T} pull;(q/p_{T} - q/p_{T}^{gen}) / #sigma(1/p_{T});p_{T}^{gen} (GeV/c);Centrality (%);Generated charge",
                                                       {HistType::kCompactTHnSparseD, {{axisPull, "pull"}, axisPtReso, axisCentSparse, axisChargeSparse}});
      if (isDerived) {
        hInvPtResidual->Sumw2();
        hInvPtPull->Sumw2();
      }
    }
    if (cfgFillInvPtTpcDelta) {
      auto hInvPtTpcDelta = registry.add<CompactTHnSparse>("hInvPtTpcDelta", "TPC inner wall - full track;q (1/p_{T}^{TPC} - 1/p_{T}) (c/GeV);p_{T} (GeV/c);Centrality (%);Charge;#eta sign;#phi (rad)",
                                                           {HistType::kCompactTHnSparseD, {{axisInvPtTpcDelta, "q (1/p_{T}^{TPC} - 1/p_{T}) (c/GeV)"}, axisPtReso, axisCentSparse, axisChargeSparse, axisEtaSignSparse, axisPhiSparse}});
      if (isDerived) {
        hInvPtTpcDelta->Sumw2();
      }
    }

    // Add MC study histograms if enabled
    if (applyMCStudy && isMc) {
      registry.add("hChargeSignMismatch", "Charge-Sign mismatch cases", {HistType::kTH2D, {AxisSpec(axisPt), AxisSpec(axisMultiplicity)}});
      registry.add("hChargeSignMismatchPos", "MC charge + but track sign -", {HistType::kTH2D, {AxisSpec(axisPt), AxisSpec(axisMultiplicity)}});
      registry.add("hChargeSignMismatchNeg", "MC charge - but track sign +", {HistType::kTH2D, {AxisSpec(axisPt), AxisSpec(axisMultiplicity)}});
      registry.add("hChargeSignMatch", "Charge-Sign match cases", {HistType::kTH2D, {AxisSpec(axisPt), AxisSpec(axisMultiplicity)}});
      registry.add("hChargeSignMatchPos", "MC charge + and track sign +", {HistType::kTH2D, {AxisSpec(axisPt), AxisSpec(axisMultiplicity)}});
      registry.add("hChargeSignMatchNeg", "MC charge - and track sign -", {HistType::kTH2D, {AxisSpec(axisPt), AxisSpec(axisMultiplicity)}});
    }
  }

  // ==========================================================================
  // HELPER FUNCTIONS: STORED TABLE
  // ==========================================================================

  static bool isWhole(double value) { return std::abs(value - std::round(value)) < EdgeTolerance; }

  template <std::size_t N>
  static bool isStoredDcaEdge(float cut, std::array<highpt::Segment, N> const& segments)
  {
    const double value = cut * highpt::MicrometerPerCm;
    int lower = 0;
    for (const auto& segment : segments) {
      if (value < segment.upper + 0.5) {
        return isWhole((value - lower) / segment.width);
      }
      lower = segment.upper;
    }
    return false;
  }

  /// Stop on a setting the stored table cannot reproduce, warn where it does so only approximately
  void checkStoredTableSettings()
  {
    // Cuts wider than what was stored
    if (TrackCuts.cfgMinPt < TableLimits.cfgTableMinPt) {
      LOGF(fatal, "cfgMinPt %f is below the threshold of the stored table, %f", TrackCuts.cfgMinPt.value, TableLimits.cfgTableMinPt.value);
    }
    if (TrackCuts.cfgEtaMin < -TableLimits.cfgTableMaxEta || TrackCuts.cfgEtaMax > TableLimits.cfgTableMaxEta) {
      LOGF(fatal, "cfgEtaMin, cfgEtaMax are wider than the stored |eta| < %f", TableLimits.cfgTableMaxEta.value);
    }
    if (!TrackCuts.cfgpTdepDCAxyCut && TrackCuts.cfgMaxbDCArToPVcut > TableLimits.cfgTableMaxDCAxy) {
      LOGF(fatal, "cfgMaxbDCArToPVcut %f is wider than the stored |DCAxy| < %f", TrackCuts.cfgMaxbDCArToPVcut.value, TableLimits.cfgTableMaxDCAxy.value);
    }
    if (TrackCuts.cfgpTdepDCAxyCut && 0.004 + 0.013 / TrackCuts.cfgMinPt > TableLimits.cfgTableMaxDCAxy) {
      LOGF(fatal, "cfgpTdepDCAxyCut at cfgMinPt is wider than the stored |DCAxy| < %f", TableLimits.cfgTableMaxDCAxy.value);
    }
    if (TrackCuts.cfgMaxbDCAzToPVcut > TableLimits.cfgTableMaxDCAz) {
      LOGF(fatal, "cfgMaxbDCAzToPVcut %f is wider than the stored |DCAz| < %f", TrackCuts.cfgMaxbDCAzToPVcut.value, TableLimits.cfgTableMaxDCAz.value);
    }
    if (EventCuts.cfgEvtZvtx > TableLimits.cfgTableMaxZvtx) {
      LOGF(fatal, "cfgEvtZvtx %f is wider than the stored |z-vertex| < %f", EventCuts.cfgEvtZvtx.value, TableLimits.cfgTableMaxZvtx.value);
    }
    if (EventCuts.cfgCentMin < TableLimits.cfgTableCentMin || EventCuts.cfgCentMax > TableLimits.cfgTableCentMax) {
      LOGF(fatal, "cfgCentMin, cfgCentMax are wider than the stored centrality %f to %f", TableLimits.cfgTableCentMin.value, TableLimits.cfgTableCentMax.value);
    }
    if (!EventCuts.cfgEvtOfflineCheck || !EventCuts.cfgEvtPileupRejection) {
      LOGF(fatal, "the stored events passed sel8 and the pileup rejection: cfgEvtOfflineCheck and cfgEvtPileupRejection cannot be switched off");
    }

    // Quantities that are not stored
    if (EventCuts.cfgEvtTriggerCheck || EventCuts.cfgEvtUseITSTPCvertex) {
      LOGF(fatal, "cfgEvtTriggerCheck and cfgEvtUseITSTPCvertex cannot be applied to the stored table");
    }
    if (TrackCuts.cfgRatioTPCRowsOverFindableCls > 0.f || TrackCuts.cfgPrimaryTrack) {
      LOGF(fatal, "cfgRatioTPCRowsOverFindableCls and cfgPrimaryTrack cannot be applied to the stored table");
    }

    // Quantities that are stored in classes
    for (const auto& edge : {EventCuts.cfgEvtOccupancyInTimeRangeMin.value, EventCuts.cfgEvtOccupancyInTimeRangeMax.value}) {
      if (edge > 0 && std::find(highpt::OccupancyEdges.begin(), highpt::OccupancyEdges.end(), edge) == highpt::OccupancyEdges.end()) {
        LOGF(fatal, "occupancy cut %d is not one of the stored class edges", edge);
      }
    }
    if (TrackCuts.cfgTPCChi2NCl < NoChi2Cut && std::find(highpt::TpcChi2Edges.begin(), highpt::TpcChi2Edges.end(), TrackCuts.cfgTPCChi2NCl.value) == highpt::TpcChi2Edges.end()) {
      LOGF(fatal, "cfgTPCChi2NCl %f is not one of the stored bin edges", TrackCuts.cfgTPCChi2NCl.value);
    }
    if (TrackCuts.cfgITSChi2NCl < NoChi2Cut && std::find(highpt::ItsChi2Edges.begin(), highpt::ItsChi2Edges.end(), TrackCuts.cfgITSChi2NCl.value) == highpt::ItsChi2Edges.end()) {
      LOGF(fatal, "cfgITSChi2NCl %f is not one of the stored bin edges", TrackCuts.cfgITSChi2NCl.value);
    }
    if (EventCuts.cfgEvtUseRCTFlagChecker && (EventCuts.cfgEvtRCTFlagCheckerLabel.value != "CBT_hadronPID" || EventCuts.cfgEvtRCTFlagCheckerZDCCheck || EventCuts.cfgEvtRCTFlagCheckerLimitAcceptAsBad)) {
      LOGF(fatal, "the table stores the RCT decision of CBT_hadronPID without ZDC check and limited acceptance as bad only");
    }

    // Applied, but not exactly or on the word of the producer
    if (!isWhole(TrackCuts.cfgEtaMin * highpt::EtaInvStep) || !isWhole(TrackCuts.cfgEtaMax * highpt::EtaInvStep) ||
        !isWhole(EventCuts.cfgEvtZvtx * highpt::ZVtxInvStep) || !isWhole(EventCuts.cfgCentMin) || !isWhole(EventCuts.cfgCentMax) ||
        (!TrackCuts.cfgpTdepDCAxyCut && !isStoredDcaEdge(TrackCuts.cfgMaxbDCArToPVcut, highpt::DcaXYBins)) ||
        !isStoredDcaEdge(TrackCuts.cfgMaxbDCAzToPVcut, highpt::DcaZBins)) {
      LOGF(warning, "an eta, DCA, z-vertex or centrality cut is not a stored bin edge: it is applied to the centre of the stored bin");
    }
    if (TrackCuts.cfgHasITS || TrackCuts.cfgHasTPC || TrackCuts.cfgUseITSRefit || TrackCuts.cfgUseTPCRefit || TrackCuts.cfgGlobalWoDCATrack) {
      LOGF(warning, "ITS, TPC, refit and global-without-DCA requirements are not stored: they hold only if the producer required global tracks without DCA cuts (its default)");
    }
    if (EventCuts.cfgEvtNoITSROBorderCut) {
      LOGF(warning, "cfgEvtNoITSROBorderCut is not stored: sel8 of the stored events includes it in Pb-Pb, not in pp runs 568873 to 572102");
    }
    if (cfgFillSigma1Pt) {
      LOGF(warning, "sigma(1/pT) is stored in logarithmic steps of 11 %%");
    }
    if (cfgFillInvPtTpcDelta) {
      LOGF(warning, "the TPC minus full track difference is stored up to 0.0397 (c/GeV); larger values are put at that limit");
    }
    if (doprocessDerivedMC) {
      if ((cfgAcceptSplitCollisions != 0) != (TableLimits.cfgTableAcceptSplitCollisions != 0)) {
        LOGF(fatal, "cfgAcceptSplitCollisions is fixed by the producer of the stored tables, which had %d", TableLimits.cfgTableAcceptSplitCollisions.value);
      }
      LOGF(warning, "the generated z-vertex is not stored: cfgEvtZvtx is applied to the reconstructed vertex only");
      if (cfgAcceptSplitCollisions != 0) {
        LOGF(warning, "split collisions: each reconstructed collision is selected by itself, the generated particles belong to the first one");
      }
      if (cfgFillInvPtResidual) {
        LOGF(warning, "the pull uses sigma(1/pT) as stored, in logarithmic steps of 11 %%");
      }
    }

    requiredEventBits = highpt::bitIf(EventCuts.cfgEvtGoodITSLayersAll, highpt::kGoodITSLayersAll) |
                        highpt::bitIf(EventCuts.cfgEvtCollInTimeRangeStandard, highpt::kNoCollInTimeRangeStandard) |
                        highpt::bitIf(EventCuts.cfgEvtUseRCTFlagChecker, highpt::kRCT) |
                        highpt::bitIf(EventCuts.cfgEvtZvertexTimedifference, highpt::kGoodZvtxFT0vsPV);
  }

  /// The event selection of the collision cuts, on the stored values
  bool selectStoredEvent(aod::LfHighPtColl const& collision)
  {
    if (std::abs(collision.posZ()) > EventCuts.cfgEvtZvtx || (collision.eventBits() & requiredEventBits) != requiredEventBits) {
      return false;
    }
    const float occupancy = collision.trackOccupancyInTimeRange();
    if ((EventCuts.cfgEvtOccupancyInTimeRangeMax > 0 && occupancy > EventCuts.cfgEvtOccupancyInTimeRangeMax) ||
        (EventCuts.cfgEvtOccupancyInTimeRangeMin > 0 && occupancy < EventCuts.cfgEvtOccupancyInTimeRangeMin)) {
      return false;
    }
    return collision.centFT0C() >= EventCuts.cfgCentMin && collision.centFT0C() <= EventCuts.cfgCentMax;
  }

  // ==========================================================================
  // HELPER FUNCTIONS: PARTICLE PHYSICS
  // ==========================================================================

  /// Get the charge of a particle from PDG database
  /// \param particle MC particle
  /// \return Charge in PDG units (10.f if particle not found)
  template <typename ParticleType>
  double getCharge(ParticleType const& particle)
  {
    auto pdgParticle = pdg->GetParticle(particle.pdgCode());
    if (!pdgParticle) {
      return 10.f;
    }
    return pdgParticle->Charge();
  }

  /// Check if PDG code corresponds to a charged particle
  bool isChargedParticle(int code)
  {
    auto p = pdg->GetParticle(code);
    auto charge = 0.;
    if (p != nullptr) {
      charge = p->Charge();
    }
    return std::abs(charge) >= ChargeThreshold;
  }

  // ==========================================================================
  // HELPER FUNCTIONS: TRACK SELECTION
  // ==========================================================================

  /// Apply comprehensive track selection cuts
  /// \param track Reconstructed track
  /// \return true if track passes all cuts
  template <typename TrackType>
  bool trackCut(TrackType const& track)
  {
    // basic track cuts
    if (std::abs(track.pt()) < TrackCuts.cfgMinPt)
      return false;
    if (std::abs(track.pt()) > TrackCuts.cfgMaxPt)
      return false;
    if (track.eta() < TrackCuts.cfgEtaMin)
      return false;
    if (track.eta() > TrackCuts.cfgEtaMax)
      return false;
    if (track.itsNCls() < TrackCuts.cfgITScluster)
      return false;
    if (track.tpcNClsFound() < TrackCuts.cfgTPCcluster)
      return false;
    if (track.tpcNClsCrossedRows() < TrackCuts.cfgTPCCrossedRows)
      return false;
    if constexpr (requires { track.tpcCrossedRowsOverFindableCls(); }) {
      if (track.tpcCrossedRowsOverFindableCls() < TrackCuts.cfgRatioTPCRowsOverFindableCls)
        return false;
    }
    if (track.itsChi2NCl() >= TrackCuts.cfgITSChi2NCl)
      return false;
    if (track.tpcChi2NCl() >= TrackCuts.cfgTPCChi2NCl)
      return false;
    if (TrackCuts.cfgHasTOF && !track.hasTOF())
      return false;
    if (TrackCuts.cfgPVContributor && !track.isPVContributor())
      return false;
    if (TrackCuts.cfgGlobalTrack && !track.isGlobalTrack())
      return false;
    if constexpr (requires { track.isGlobalTrackWoDCA(); }) {
      if (TrackCuts.cfgHasITS && !track.hasITS())
        return false;
      if (TrackCuts.cfgHasTPC && !track.hasTPC())
        return false;
      // the refit requirements of the global track selection
      const bool isRun2 = TrackSelection::IsRun2Track(track);
      if (TrackCuts.cfgUseITSRefit && !(isRun2 ? (track.flags() & o2::aod::track::ITSrefit) != 0 : track.hasITS()))
        return false;
      if (TrackCuts.cfgUseTPCRefit && !(isRun2 ? (track.flags() & o2::aod::track::TPCrefit) != 0 : track.hasTPC()))
        return false;
      if (TrackCuts.cfgGlobalWoDCATrack && !track.isGlobalTrackWoDCA())
        return false;
      if (TrackCuts.cfgPrimaryTrack && !track.isPrimaryTrack())
        return false;
    }
    if (TrackCuts.cfgpTdepDCAxyCut) {
      // Tuned on the LHC22f anchored MC LHC23d1d on primary pions. 7 Sigmas of the resolution
      if constexpr (requires { track.passedTightDCAxy(); }) {
        if (!track.passedTightDCAxy()) // the same cut, taken before the DCA was packed
          return false;
      } else {
        if (std::abs(track.dcaXY()) > (0.004 + (0.013 / track.pt())))
          return false;
      }
    } else {
      if (std::abs(track.dcaXY()) > TrackCuts.cfgMaxbDCArToPVcut)
        return false;
    }
    if (std::abs(track.dcaZ()) > TrackCuts.cfgMaxbDCAzToPVcut)
      return false;
    return true;
  }

  // ==========================================================================
  // HELPER FUNCTIONS: EVENT SELECTION
  // ==========================================================================

  /// Common event selection function for Run3
  template <typename CollisionType>
  bool selectEvent(const CollisionType& collision, float& centrality, const bool fillQA = true)
  {
    if (!colCuts.isSelected(collision, fillQA)) {
      return false;
    }

    if (EventCuts.cfgEvtUseRCTFlagChecker && !rctChecker(collision)) {
      return false;
    }

    if (fillQA) {
      colCuts.fillQA(collision);
    }
    centrality = collision.centFT0C();

    if (centrality < EventCuts.cfgCentMin || centrality > EventCuts.cfgCentMax) {
      return false;
    }

    return true;
  }

  /// Common event selection function for Run2 data
  template <typename CollisionType>
  bool selectEventRun2(const CollisionType& collision, float& centrality)
  {
    if (!colCuts.isSelected(collision)) {
      return false;
    }

    colCuts.fillQARun2(collision);
    centrality = collision.centRun2V0M();

    if (centrality < EventCuts.cfgCentMin || centrality > EventCuts.cfgCentMax) {
      return false;
    }

    return true;
  }

  // ==========================================================================
  // HELPER FUNCTIONS: HISTOGRAM FILLING
  // ==========================================================================

  /// Prescale weight of a stored track, 1 otherwise
  template <typename TrackType>
  static double trackWeight(TrackType const& track)
  {
    if constexpr (requires { track.weight(); }) {
      return track.weight();
    } else {
      return 1.;
    }
  }

  /// Common histogram filling function for tracks
  template <typename TrackType>
  void fillTrackHistograms(const TrackType& track, float centrality)
  {
    // Fill THnSparse (6D for MC, 5D for data)
    fillPtSparse(track.pt(), centrality, track.sign(), track.eta(), track.phi(), false, trackWeight(track));

    // Fill eta histogram separately (continuous eta values)
    registry.fill(HIST("hEtaRec"), track.eta(), centrality, trackWeight(track));

    if constexpr (requires { track.c1Pt21Pt2(); } || requires { track.sigma1Pt(); }) {
      fillPtUncertaintyHistograms(track, centrality);
    }

    if (cfgFillInvPtTpcDelta) {
      fillInvPtTpcDeltaHistogram(track, centrality);
    }
  }

  /// Fill TPC inner wall minus full track q/pT; tpcInnerParam is p/|z| of the TPC-only fit
  template <typename TrackType>
  void fillInvPtTpcDeltaHistogram(const TrackType& track, float centrality)
  {
    if (track.pt() < cfgResolutionMinPt) {
      return;
    }
    double delta = 0.;
    if constexpr (requires { track.tpcDelta(); }) {
      if (std::isnan(track.tpcDelta())) {
        return;
      }
      delta = track.sign() * track.tpcDelta();
    } else {
      if (!track.hasTPC() || track.tpcInnerParam() <= 0.f) {
        return;
      }
      const double ptTpc = track.tpcInnerParam() * track.pt() / track.p();
      delta = track.sign() * (1. / ptTpc - 1. / track.pt());
    }
    registry.fill(HIST("hInvPtTpcDelta"), delta, track.pt(), centrality, getChargeIndex(track.sign()), getEtaSignIndex(track.eta()), track.phi(), trackWeight(track));
  }

  /// Fill q/pT residual and pull of a track matched to its particle
  /// \param charge charge of the particle in units of e
  /// \param ptGen generated pT of the particle
  template <typename TrackType>
  void fillInvPtResidualHistograms(const TrackType& track, double charge, float ptGen, float centrality)
  {
    const double residual = track.signed1Pt() - charge / ptGen;
    const int chargeIdx = getChargeIndex(charge > 0 ? 1 : -1);
    registry.fill(HIST("hInvPtResidual"), residual, ptGen, centrality, chargeIdx, getEtaSignIndex(track.eta()), track.phi(), trackWeight(track));

    double sigma = 0.;
    if constexpr (requires { track.c1Pt21Pt2(); }) {
      sigma = std::sqrt(track.c1Pt21Pt2());
    } else {
      sigma = track.sigma1Pt();
    }
    if (sigma > 0.) {
      registry.fill(HIST("hInvPtPull"), residual / sigma, ptGen, centrality, chargeIdx, trackWeight(track));
    }
  }

  /// Fill the charge-sign consistency histograms of a matched track
  template <typename TrackType>
  void fillChargeSignHistograms(const TrackType& track, double mcCharge, float centrality)
  {
    auto trackSign = track.sign();

    if (mcCharge > 0 && trackSign > 0) {
      // MC charge + and track sign +
      registry.fill(HIST("hChargeSignMatchPos"), track.pt(), centrality, trackWeight(track));
      registry.fill(HIST("hChargeSignMatch"), track.pt(), centrality, trackWeight(track));
    } else if (mcCharge < 0 && trackSign < 0) {
      // MC charge - and track sign -
      registry.fill(HIST("hChargeSignMatchNeg"), track.pt(), centrality, trackWeight(track));
      registry.fill(HIST("hChargeSignMatch"), track.pt(), centrality, trackWeight(track));
    } else if (mcCharge > 0 && trackSign < 0) {
      // MC charge + but track sign -
      registry.fill(HIST("hChargeSignMismatchPos"), track.pt(), centrality, trackWeight(track));
      registry.fill(HIST("hChargeSignMismatch"), track.pt(), centrality, trackWeight(track));
    } else if (mcCharge < 0 && trackSign > 0) {
      // MC charge - but track sign +
      registry.fill(HIST("hChargeSignMismatchNeg"), track.pt(), centrality, trackWeight(track));
      registry.fill(HIST("hChargeSignMismatch"), track.pt(), centrality, trackWeight(track));
    }
  }

  /// Fill pT uncertainty histograms (requires TracksCov)
  template <typename TrackType>
  void fillPtUncertaintyHistograms(const TrackType& track, float centrality)
  {
    float sigma = 0.f;
    float ptUncertainty = 0.f;
    if constexpr (requires { track.c1Pt21Pt2(); }) {
      auto ptUncertaintySigma = track.c1Pt21Pt2() * track.pt() * track.pt();
      ptUncertainty = std::sqrt(ptUncertaintySigma);
      sigma = std::sqrt(track.c1Pt21Pt2());
    } else {
      sigma = track.sigma1Pt();
      ptUncertainty = sigma * track.pt();
    }
    registry.fill(HIST("hPtUncertainty"), track.pt(), centrality, ptUncertainty, trackWeight(track));

    if (track.sign() > 0) {
      registry.fill(HIST("hPtUncertaintyPos"), track.pt(), centrality, ptUncertainty, trackWeight(track));
    } else if (track.sign() < 0) {
      registry.fill(HIST("hPtUncertaintyNeg"), track.pt(), centrality, ptUncertainty, trackWeight(track));
    }

    if (cfgFillSigma1Pt && track.pt() >= cfgResolutionMinPt) {
      registry.fill(HIST("hSigma1Pt"), track.signed1Pt(), sigma, centrality, getEtaSignIndex(track.eta()), track.phi(), trackWeight(track));
    }
  }

  /// Common histogram filling function for MC particles
  template <typename ParticleType>
  void fillMCParticleHistograms(const ParticleType& particle, float centrality)
  {
    // Get particle charge
    auto charge = getCharge(particle);
    int chargeSign = (charge > 0) ? 1 : -1;

    // Fill THnSparse (6D for MC)
    fillPtSparse(particle.pt(), centrality, chargeSign, particle.eta(), particle.phi(), true);

    // Fill eta histogram separately (continuous eta values)
    registry.fill(HIST("hEtaGen"), particle.eta(), centrality);
  }

  // ==========================================================================
  // HELPER FUNCTIONS: THNSPARSE FILLING
  // ==========================================================================

  /// Fill the THnSparse for pT analysis (6D for MC, 5D for data)
  /// \param pt Transverse momentum (GeV/c)
  /// \param centrality Event centrality (%)
  /// \param charge Track charge sign (>0 for positive, <0 for negative)
  /// \param eta Pseudorapidity
  /// \param phi Azimuthal angle (rad)
  /// \param isGenerated true for MC generated, false for reconstructed
  /// \param weight prescale weight of a stored track
  void fillPtSparse(double pt, float centrality, int charge, double eta, double phi, bool isGenerated = false, double weight = 1.)
  {
    if (!hPtSparse) {
      LOGF(error, "hPtSparse not initialized!");
      return;
    }

    int chargeIdx = getChargeIndex(charge);
    int etaSignIdx = getEtaSignIndex(eta);

    if (doprocessMC || doprocessMCRun2 || doprocessMCPID || doprocessDerivedMC) {
      // 6D filling for MC processing (includes mc_type and phi)
      int mcTypeIdx = getMcTypeIndex(isGenerated);
      double fillArray[6] = {
        pt,
        centrality,
        static_cast<double>(chargeIdx),
        static_cast<double>(etaSignIdx),
        static_cast<double>(mcTypeIdx),
        phi};
      hPtSparse->Fill(fillArray, weight);
    } else {
      // 5D filling for data processing (no mc_type, but has phi)
      double fillArray[5] = {
        pt,
        centrality,
        static_cast<double>(chargeIdx),
        static_cast<double>(etaSignIdx),
        phi};
      hPtSparse->Fill(fillArray, weight);
    }
  }

  // ==========================================================================
  // PROCESS METHODS
  // ==========================================================================

  void processData(CollisionCandidates::iterator const& collision, soa::Filtered<TrackCandidates> const& tracks)
  {
    float centrality = NAN;
    if (!selectEvent(collision, centrality)) {
      return;
    }

    registry.fill(HIST("hZVertexReco"), collision.posZ(), centrality);

    for (const auto& track : tracks) {
      if (!trackCut(track)) {
        continue;
      }
      fillTrackHistograms(track, centrality);
    }
  }

  void processDataPtUncertainty(CollisionCandidates::iterator const& collision, soa::Filtered<TrackCandidatesCov> const& tracks)
  {
    float centrality = NAN;
    if (!selectEvent(collision, centrality, false)) {
      return;
    }

    for (const auto& track : tracks) {
      if (!trackCut(track)) {
        continue;
      }
      fillPtUncertaintyHistograms(track, centrality);
    }
  }

  void processDataPID(CollisionCandidates::iterator const& collision, soa::Filtered<TrackCandidatesPID> const& tracks)
  {
    float centrality = NAN;
    if (!selectEvent(collision, centrality)) {
      return;
    }

    registry.fill(HIST("hZVertexReco"), collision.posZ(), centrality);

    for (const auto& track : tracks) {
      if (!trackCut(track)) {
        continue;
      }
      if (std::abs(track.tpcNSigmaPi()) > TrackCuts.cfgPIDnSigmaCut) {
        continue;
      }
      fillTrackHistograms(track, centrality);
    }
  }

  void processDataRun2(CollisionRun2Candidates::iterator const& collision, soa::Filtered<TrackCandidatesCov> const& tracks, BCsWithRun2Info const&)
  {
    float centrality = NAN;
    if (!selectEventRun2(collision, centrality)) {
      return;
    }

    registry.fill(HIST("hZVertexReco"), collision.posZ(), centrality);

    for (const auto& track : tracks) {
      if (!trackCut(track)) {
        continue;
      }
      fillTrackHistograms(track, centrality);
    }
  }

  void processMC(aod::McCollisions::iterator const& mcCollision,
                 soa::SmallGroups<MCCollisionCandidates> const& collisions,
                 soa::Filtered<MCTrackCandidates> const& mcTracks,
                 aod::McParticles const& mcParticles)
  {
    if (!(std::abs(mcCollision.posZ()) < EventCuts.cfgEvtZvtx)) {
      return;
    }
    if (collisions.size() < 1) {
      return;
    }
    if (cfgAcceptSplitCollisions == 0 && collisions.size() > 1) {
      return;
    }

    float centrality = -999;
    for (const auto& collision : collisions) { // Anyway only 1 collision per mcCollision will be selected
      if (!colCuts.isSelected(collision))      // Default event selection
        return;
      if (EventCuts.cfgEvtUseRCTFlagChecker && !rctChecker(collision)) {
        return;
      }
      colCuts.fillQA(collision);
      centrality = collision.centFT0C();
    }

    registry.fill(HIST("hZVertexMC"), mcCollision.posZ(), centrality);

    if (centrality < EventCuts.cfgCentMin || centrality > EventCuts.cfgCentMax) {
      return;
    }

    // Fill MC particle histograms
    for (const auto& particle : mcParticles) {
      if ((!particle.isPhysicalPrimary()) || !isChargedParticle(particle.pdgCode())) {
        continue;
      }
      // pT and eta selections
      if (particle.pt() < TrackCuts.cfgMinPt || particle.pt() > TrackCuts.cfgMaxPt ||
          particle.eta() < TrackCuts.cfgEtaMin || particle.eta() > TrackCuts.cfgEtaMax) {
        continue;
      }
      fillMCParticleHistograms(particle, centrality);
    }

    // Process reconstructed tracks
    for (const auto& collision : collisions) {
      registry.fill(HIST("hZVertexReco"), collision.posZ(), centrality);
      registry.fill(HIST("hZVertexCorrelation"), mcCollision.posZ(), collision.posZ());

      auto tracks = mcTracks.sliceBy(perCollision, collision.globalIndex());
      for (const auto& track : tracks) {
        if (!track.has_mcParticle()) {
          continue;
        }
        if (!trackCut(track)) {
          continue;
        }
        auto mcPart = track.mcParticle();
        if (!mcPart.isPhysicalPrimary() || !isChargedParticle(mcPart.pdgCode())) {
          continue;
        }

        if (applyMCStudy) {
          // Check charge-sign consistency
          fillChargeSignHistograms(track, getCharge(mcPart), centrality);
        }

        fillTrackHistograms(track, centrality);
        if (cfgFillInvPtResidual) {
          fillInvPtResidualHistograms(track, getCharge(mcPart) / ChargeThreshold, mcPart.pt(), centrality);
        }
      }
    }
  }

  void processMCPID(aod::McCollisions::iterator const& mcCollision,
                    soa::SmallGroups<MCCollisionCandidates> const& collisions,
                    soa::Filtered<MCTrackCandidatesPID> const& mcTracks,
                    aod::McParticles const& mcParticles)
  {
    if (!(std::abs(mcCollision.posZ()) < EventCuts.cfgEvtZvtx)) {
      return;
    }
    if (collisions.size() < 1) {
      return;
    }
    if (cfgAcceptSplitCollisions == 0 && collisions.size() > 1) {
      return;
    }

    float centrality = -999;
    for (const auto& collision : collisions) { // Anyway only 1 collision per mcCollision will be selected
      if (!colCuts.isSelected(collision))      // Default event selection
        return;
      if (EventCuts.cfgEvtUseRCTFlagChecker && !rctChecker(collision)) {
        return;
      }
      colCuts.fillQA(collision);
      centrality = collision.centFT0C();
    }

    registry.fill(HIST("hZVertexMC"), mcCollision.posZ(), centrality);

    if (centrality < EventCuts.cfgCentMin || centrality > EventCuts.cfgCentMax) {
      return;
    }

    // Fill MC particle histograms
    for (const auto& particle : mcParticles) {
      if (!isChargedParticle(particle.pdgCode())) {
        continue;
      }
      // pT and eta selections
      if (particle.pt() < TrackCuts.cfgMinPt || particle.pt() > TrackCuts.cfgMaxPt ||
          particle.eta() < TrackCuts.cfgEtaMin || particle.eta() > TrackCuts.cfgEtaMax) {
        continue;
      }
      // Check if the particle is a pion
      if (std::abs(particle.pdgCode()) != std::abs(kPiPlus)) {
        continue;
      }
      fillMCParticleHistograms(particle, centrality);
    }

    // Process reconstructed tracks
    for (const auto& collision : collisions) {
      registry.fill(HIST("hZVertexReco"), collision.posZ(), centrality);
      registry.fill(HIST("hZVertexCorrelation"), mcCollision.posZ(), collision.posZ());

      auto tracks = mcTracks.sliceBy(perCollisionPID, collision.globalIndex());
      for (const auto& track : tracks) {
        if (!track.has_mcParticle()) {
          continue;
        }
        if (std::abs(track.tpcNSigmaPi()) > TrackCuts.cfgPIDnSigmaCut) {
          continue;
        }
        if (!trackCut(track)) {
          continue;
        }
        auto mcPart = track.mcParticle();
        if (!isChargedParticle(mcPart.pdgCode())) {
          continue;
        }
        if (std::abs(mcPart.pdgCode()) != kPiPlus) {
          continue;
        }

        if (applyMCStudy) {
          // Check charge-sign consistency
          auto mcCharge = getCharge(mcPart);
          auto trackSign = track.sign();

          if (mcCharge > 0 && trackSign > 0) {
            // MC charge + and track sign +
            registry.fill(HIST("hChargeSignMatchPos"), track.pt(), centrality);
            registry.fill(HIST("hChargeSignMatch"), track.pt(), centrality);
          } else if (mcCharge < 0 && trackSign < 0) {
            // MC charge - and track sign -
            registry.fill(HIST("hChargeSignMatchNeg"), track.pt(), centrality);
            registry.fill(HIST("hChargeSignMatch"), track.pt(), centrality);
          } else if (mcCharge > 0 && trackSign < 0) {
            // MC charge + but track sign -
            registry.fill(HIST("hChargeSignMismatchPos"), track.pt(), centrality);
            registry.fill(HIST("hChargeSignMismatch"), track.pt(), centrality);
          } else if (mcCharge < 0 && trackSign > 0) {
            // MC charge - but track sign +
            registry.fill(HIST("hChargeSignMismatchNeg"), track.pt(), centrality);
            registry.fill(HIST("hChargeSignMismatch"), track.pt(), centrality);
          }
        }

        fillTrackHistograms(track, centrality);
      }
    }
  }

  void processMCRun2(aod::McCollisions::iterator const& mcCollision,
                     soa::SmallGroups<MCRun2CollisionCandidates> const& collisions,
                     soa::Filtered<MCTrackCandidates> const& mcTracks,
                     aod::McParticles const& mcParticles,
                     BCsWithRun2Info const&)
  {
    if (!(std::abs(mcCollision.posZ()) < EventCuts.cfgEvtZvtx)) {
      return;
    }
    if (collisions.size() < 1) {
      return;
    }
    if (cfgAcceptSplitCollisions == 0 && collisions.size() > 1) {
      return;
    }

    float centrality = -999;
    for (const auto& collision : collisions) { // Anyway only 1 collision per mcCollision will be selected
      if (!colCuts.isSelected(collision))      // Default event selection
        return;
      colCuts.fillQARun2(collision);
      centrality = collision.centRun2V0M();
    }

    registry.fill(HIST("hZVertexMC"), mcCollision.posZ(), centrality);

    if (centrality < EventCuts.cfgCentMin || centrality > EventCuts.cfgCentMax) {
      return;
    }

    // Fill MC particle histograms
    for (const auto& particle : mcParticles) {
      if ((!particle.isPhysicalPrimary()) || !isChargedParticle(particle.pdgCode())) {
        continue;
      }
      // pT and eta selections
      if (particle.pt() < TrackCuts.cfgMinPt || particle.pt() > TrackCuts.cfgMaxPt ||
          particle.eta() < TrackCuts.cfgEtaMin || particle.eta() > TrackCuts.cfgEtaMax) {
        continue;
      }
      fillMCParticleHistograms(particle, centrality);
    }

    // Process reconstructed tracks
    for (const auto& collision : collisions) {
      registry.fill(HIST("hZVertexReco"), collision.posZ(), centrality);
      registry.fill(HIST("hZVertexCorrelation"), mcCollision.posZ(), collision.posZ());

      auto tracks = mcTracks.sliceBy(perCollision, collision.globalIndex());
      for (const auto& track : tracks) {
        if (!track.has_mcParticle()) {
          continue;
        }
        auto mcPart = track.mcParticle();
        if (!mcPart.isPhysicalPrimary() || !isChargedParticle(mcPart.pdgCode())) {
          continue;
        }
        if (!trackCut(track)) {
          continue;
        }

        fillTrackHistograms(track, centrality);
      }
    }
  }

  /// Data from the tables of highPtTrackProducer; no other table is read
  void processDerived(aod::LfHighPtColl const& collision, aod::LfHighPtTracks const& tracks)
  {
    if (!selectStoredEvent(collision)) {
      return;
    }
    const float centrality = collision.centFT0C();
    registry.fill(HIST("hZVertexReco"), collision.posZ(), centrality);

    for (const auto& track : tracks) {
      if (trackCut(track)) {
        fillTrackHistograms(track, centrality);
      }
    }
  }

  /// MC from the stored tables
  void processDerivedMC(aod::LfHighPtColl const& collision, soa::Join<aod::LfHighPtTracks, aod::LfHighPtMcTracks> const& tracks, aod::LfHighPtMcParts const& parts)
  {
    if (!selectStoredEvent(collision)) {
      return;
    }
    const float centrality = collision.centFT0C();
    registry.fill(HIST("hZVertexReco"), collision.posZ(), centrality);

    for (const auto& particle : parts) {
      if (particle.genPt() < TrackCuts.cfgMinPt || particle.genPt() > TrackCuts.cfgMaxPt ||
          particle.eta() < TrackCuts.cfgEtaMin || particle.eta() > TrackCuts.cfgEtaMax) {
        continue;
      }
      fillPtSparse(particle.genPt(), centrality, particle.genQOverPt() > 0 ? 1 : -1, particle.eta(), particle.phi(), true);
      registry.fill(HIST("hEtaGen"), particle.eta(), centrality);
    }

    for (const auto& track : tracks) {
      // the flag implies a charged particle; without it the stored generated q/pT has no meaning
      if ((track.mcFlags() & highpt::kPhysicalPrimary) == 0 || !trackCut(track)) {
        continue;
      }
      const double charge = track.genQOverPt() > 0 ? 1. : -1.;
      if (applyMCStudy) {
        fillChargeSignHistograms(track, charge, centrality);
      }
      fillTrackHistograms(track, centrality);
      if (cfgFillInvPtResidual) {
        fillInvPtResidualHistograms(track, charge, track.genPt(), centrality);
      }
    }
  }

  PROCESS_SWITCH(NeutronSkinTask, processDerived, "Process the stored high-pT track table (data)", false);
  PROCESS_SWITCH(NeutronSkinTask, processDerivedMC, "Process the stored high-pT track tables (MC)", false);
  PROCESS_SWITCH(NeutronSkinTask, processMC, "Process MC only", false);
  PROCESS_SWITCH(NeutronSkinTask, processMCPID, "Process MC with PID only", false);
  PROCESS_SWITCH(NeutronSkinTask, processMCRun2, "Process Run2 MC only", false);
  PROCESS_SWITCH(NeutronSkinTask, processData, "Process data only", false);
  PROCESS_SWITCH(NeutronSkinTask, processDataPtUncertainty, "Fill pT uncertainty histograms in addition to processData (requests TracksCov)", false);
  PROCESS_SWITCH(NeutronSkinTask, processDataPID, "Process data with PID only", false);
  PROCESS_SWITCH(NeutronSkinTask, processDataRun2, "Process Run2 data only", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{
    adaptAnalysisTask<NeutronSkinTask>(cfgc)};
}
