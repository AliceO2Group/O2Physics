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
//

/// \file sigma0builder.cxx
/// \brief This is a task that employs the standard V0 tables and attempts to combine two V0s into a Sigma0 -> Lambda + gamma candidate.
/// \author Gianni Shigeru Setoue Liveraro
/// \author Oussama Benchikhi

#include "PWGEM/PhotonMeson/Utils/MCUtilities.h"
#include "PWGJE/DataModel/EMCALClusters.h"
#include "PWGLF/DataModel/LFSigmaTables.h"
#include "PWGLF/DataModel/LFStrangenessMLTables.h"
#include "PWGLF/DataModel/LFStrangenessPIDTables.h"
#include "PWGLF/DataModel/LFStrangenessTables.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/CCDB/ctpRateFetcher.h"
#include "Common/Core/RecoDecay.h"
#include "Common/Tools/StandardCCDBLoader.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <DCAFitter/DCAFitterN.h>
#include <DetectorsBase/Propagator.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Concepts.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>
#include <ReconstructionDataFormats/Track.h>
#include <ReconstructionDataFormats/TrackParametrizationWithError.h>

#include <Math/Vector3D.h> // IWYU pragma: keep (do not replace with Math/Vector3Dfwd.h)
#include <Math/Vector3Dfwd.h>
#include <TH1.h>
#include <TH2.h>
#include <TMath.h>
#include <TPDGCode.h>

#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <string>
#include <string_view>
#include <unordered_set>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using std::array;
using dauTracks = soa::Join<aod::DauTrackExtras, aod::DauTrackTPCPIDs>;
using V0StandardDerivedDatas = soa::Join<aod::V0Cores, aod::V0CollRefs, aod::V0Extras, aod::V0LambdaMLScores, aod::V0AntiLambdaMLScores, aod::V0GammaMLScores>;
using V0DerivedMCDatas = soa::Join<aod::V0Cores, aod::V0CollRefs, aod::V0Extras, aod::V0MCMothers, aod::V0CoreMCLabels, aod::V0LambdaMLScores, aod::V0AntiLambdaMLScores, aod::V0GammaMLScores>;
using V0TOFStandardDerivedDatas = soa::Join<aod::V0Cores, aod::V0CollRefs, aod::V0Extras, aod::V0TOFPIDs, aod::V0TOFNSigmas, aod::V0LambdaMLScores, aod::V0AntiLambdaMLScores, aod::V0GammaMLScores>;
using V0TOFDerivedMCDatas = soa::Join<aod::V0Cores, aod::V0CollRefs, aod::V0Extras, aod::V0TOFPIDs, aod::V0TOFNSigmas, aod::V0MCMothers, aod::V0CoreMCLabels, aod::V0LambdaMLScores, aod::V0AntiLambdaMLScores, aod::V0GammaMLScores>;

using EMCalMCClusters = soa::Join<aod::EMCALMCClusters, aod::EMCALClusters>;

static const std::vector<std::string> DirList = {"V0BeforeSel", "PhotonSel", "LambdaSel", "KShortSel"};
static const std::vector<std::string> DirList2 = {"EMCalPhotonBeforeSel", "EMCalPhotonSel"};

struct sigma0builder {
  o2::common::StandardCCDBLoaderConfigurables standardCCDBLoaderConfigurables;
  o2::common::StandardCCDBLoader ccdbLoader;
  Service<o2::ccdb::BasicCCDBManager> ccdb{};
  int mRunNumber = 0;
  ctpRateFetcher rateFetcher;

  //___________________________________________________
  // KStar Specific
  Produces<aod::KStarCores> kstarcores;               // kstar candidates info for analysis
  Produces<aod::KShortExtras> kshortExtras;           // lambdas from sigma0 candidates info
  Produces<aod::KStarPhotonExtras> kstarPhotonExtras; // photons from kstar candidates info
  Produces<aod::KStarCollRef> kstarCollRefs;          // references collisions from kstarcores
  Produces<aod::KStarMCCores> kstarmccores;           // Reco sigma0 MC properties
  Produces<aod::KStarGens> kstarGens;                 // Generated sigma0s
  Produces<aod::KStarGenCollRef> kstarGenCollRefs;    // references collisions from sigma0Gens

  //__________________________________________________
  // Sigma0 specific
  Produces<aod::Sigma0Cores> sigma0cores;                // sigma0 candidates info for analysis
  Produces<aod::Sigma0PhotonExtras> sigmaPhotonExtras;   // photons from sigma0 candidates info
  Produces<aod::Sigma0EMPhotons> sigmaEmCalPhotonExtras; // EMCAL photons from sigma0 candidates info
  Produces<aod::Sigma0LambdaExtras> sigmaLambdaExtras;   // lambdas from sigma0 candidates info
  Produces<aod::SigmaCollRef> sigma0CollRefs;            // references collisions from Sigma0Cores
  Produces<aod::Sigma0MCCores> sigma0mccores;            // Reco sigma0 MC properties
  Produces<aod::Sigma0Gens> sigma0Gens;                  // Generated sigma0s
  Produces<aod::SigmaGenCollRef> sigma0GenCollRefs;      // references collisions from sigma0Gens

  //__________________________________________________
  // Pi0 specific
  Produces<aod::Pi0Cores> pi0cores;            // pi0 candidates info for analysis
  Produces<aod::Pi0CollRef> pi0coresRefs;      // references collisions from photonpair
  Produces<aod::Pi0CoresMC> pi0coresmc;        // Reco pi0 MC properties
  Produces<aod::Pi0Gens> pi0Gens;              // Generated pi0s
  Produces<aod::Pi0GenCollRef> pi0GenCollRefs; // references collisions from pi0Gens

  //__________________________________________________
  // Xi0 specific
  Produces<aod::Xi0Cores> xi0cores;             // xi0 candidates info for analysis
  Produces<aod::Xi0CollRefs> xi0collRefs;       // references to straCollision
  Produces<aod::Xi0Indices> xi0Indices;         // references to V0Cores
  Produces<aod::Xi0MCCores> xi0mccores;         // Reco xi0 MC properties
  Produces<aod::Xi0MCCollRefs> xi0mccollRefs;   // references to straMCCollision
  Produces<aod::Xi0MCIndices> xi0mcIndices;     // references to V0MCCores
  Produces<aod::Xi0Gens> xi0Gens;               // Generated xi0s
  Produces<aod::Xi0GenCollRefs> xi0GenCollRefs; // references to straMCCollision from xi0Gens

  //__________________________________________________
  // pack track quality but separte also afterburner
  // dynamic range: 0-31
  enum selection : int { hasTPC = 0,
                         hasITSTracker,
                         hasITSAfterburner,
                         hasTRD,
                         hasTOF };

  // Histogram registry
  HistogramRegistry histos{"Histos", {}, OutputObjHandlingPolicy::AnalysisObject};

  // Species selection
  Configurable<bool> doLambdaStar{"doLambdaStar", false, "Build Lambda(1520) instead of Sigma0"};

  Configurable<bool> fFillV03DPositionHistos{"fFillV03DPositionHistos", false, "Fill XYZ histo for Photons and Lambdas."};
  Configurable<bool> fFillNoSelV0Histos{"fFillNoSelV0Histos", false, "Fill QA histos for input V0s."};
  Configurable<bool> fFillSelPhotonHistos{"fFillSelPhotonHistos", true, "Fill QA histos for sel photons."};
  Configurable<bool> fFillSelLambdaHistos{"fFillSelLambdaHistos", true, "Fill QA histos for sel lambdas."};
  Configurable<bool> fFillSelKShortHistos{"fFillSelKShortHistos", true, "Fill QA histos for sel kshorts."};

  Configurable<bool> doAssocStudy{"doAssocStudy", false, "Do v0 to collision association study."};
  Configurable<bool> doPPAnalysis{"doPPAnalysis", true, "if in pp, set to true"};

  Configurable<bool> fGetIR{"fGetIR", false, "Flag to retrieve the IR info."};
  Configurable<bool> fIRCrashOnNull{"fIRCrashOnNull", false, "Flag to avoid CTP RateFetcher crash."};
  Configurable<std::string> irSource{"irSource", "T0VTX", "Estimator of the interaction rate (Recommended: pp --> T0VTX, Pb-Pb --> ZNC hadronic)"};

  struct : ConfigurableGroup {
    std::string prefix = "eventSelections"; // JSON group name
    Configurable<bool> fUseEventSelection{"fUseEventSelection", false, "Apply event selection cuts"};
    Configurable<bool> requireSel8{"requireSel8", true, "require sel8 event selection"};
    Configurable<bool> requireTriggerTVX{"requireTriggerTVX", true, "require FT0 vertex (acceptable FT0C-FT0A time difference) at trigger level"};
    Configurable<bool> rejectITSROFBorder{"rejectITSROFBorder", true, "reject events at ITS ROF border"};
    Configurable<bool> rejectTFBorder{"rejectTFBorder", true, "reject events at TF border"};
    Configurable<bool> requireIsVertexITSTPC{"requireIsVertexITSTPC", true, "require events with at least one ITS-TPC track"};
    Configurable<bool> requireIsGoodZvtxFT0VsPV{"requireIsGoodZvtxFT0VsPV", true, "require events with PV position along z consistent (within 1 cm) between PV reconstructed using tracks and PV using FT0 A-C time difference"};
    Configurable<bool> requireIsVertexTOFmatched{"requireIsVertexTOFmatched", false, "require events with at least one of vertex contributors matched to TOF"};
    Configurable<bool> requireIsVertexTRDmatched{"requireIsVertexTRDmatched", false, "require events with at least one of vertex contributors matched to TRD"};
    Configurable<bool> rejectSameBunchPileup{"rejectSameBunchPileup", false, "reject collisions in case of pileup with another collision in the same foundBC"};
    Configurable<bool> requireNoCollInTimeRangeStd{"requireNoCollInTimeRangeStd", false, "reject collisions corrupted by the cannibalism, with other collisions within +/- 2 microseconds or mult above a certain threshold in -4 - -2 microseconds"};
    Configurable<bool> requireNoCollInTimeRangeStrict{"requireNoCollInTimeRangeStrict", false, "reject collisions corrupted by the cannibalism, with other collisions within +/- 10 microseconds"};
    Configurable<bool> requireNoCollInTimeRangeNarrow{"requireNoCollInTimeRangeNarrow", false, "reject collisions corrupted by the cannibalism, with other collisions within +/- 2 microseconds"};
    Configurable<bool> requireNoCollInTimeRangeVzDep{"requireNoCollInTimeRangeVzDep", false, "reject collisions corrupted by the cannibalism, with other collisions with pvZ of drifting TPC tracks from past/future collisions within 2.5 cm the current pvZ"};
    Configurable<bool> requireNoCollInROFStd{"requireNoCollInROFStd", false, "reject collisions corrupted by the cannibalism, with other collisions within the same ITS ROF with mult. above a certain threshold"};
    Configurable<bool> requireNoCollInROFStrict{"requireNoCollInROFStrict", false, "reject collisions corrupted by the cannibalism, with other collisions within the same ITS ROF"};
    Configurable<bool> requireINEL0{"requireINEL0", true, "require INEL>0 event selection"};
    Configurable<bool> requireINEL1{"requireINEL1", false, "require INEL>1 event selection"};
    Configurable<float> maxZVtxPosition{"maxZVtxPosition", 10., "max Z vtx position"};
    Configurable<bool> useEvtSelInDenomEff{"useEvtSelInDenomEff", false, "Consider event selections in the recoed <-> gen collision association for the denominator (or numerator) of the acc. x eff. (or signal loss)?"};
    Configurable<bool> applyZVtxSelOnMCPV{"applyZVtxSelOnMCPV", false, "Apply Z-vtx cut on the PV of the generated collision?"};
    Configurable<bool> useFT0CbasedOccupancy{"useFT0CbasedOccupancy", false, "Use sum of FT0-C amplitudes for estimating occupancy? (if not, use track-based definition)"};
    // fast check on occupancy
    Configurable<float> minOccupancy{"minOccupancy", -1, "minimum occupancy from neighbouring collisions"};
    Configurable<float> maxOccupancy{"maxOccupancy", -1, "maximum occupancy from neighbouring collisions"};

    // fast check on interaction rate
    Configurable<float> minIR{"minIR", -1, "minimum IR collisions"};
    Configurable<float> maxIR{"maxIR", -1, "maximum IR collisions"};

    Configurable<bool> fSkipEmptyEMCal{"fSkipEmptyEMCal", true, "Flag to skip events without EMCal clusters"};

  } eventSelections;

  // Photon Source
  // Configurable<bool> fUsePCMPhotons{"fUsePCMPhotons", true, "Use PCM Photons for sigma0/kstar reconstruction. If False, EMCal photons are used instead."};

  // Tables to fill
  Configurable<bool> fillPi0Tables{"fillPi0Tables", false, "fill pi0 tables for QA"};
  Configurable<bool> fillSigma0Tables{"fillSigma0Tables", true, "fill sigma0 tables for analysis"};
  Configurable<bool> fillKStarTables{"fillKStarTables", true, "fill kstar tables for analysis"};
  Configurable<bool> fillXi0Tables{"fillXi0Tables", false, "fill xi0 tables for analysis"};

  // For ML Selection
  Configurable<bool> useMLScores{"useMLScores", false, "use ML scores to select candidates"};

  // For standard approach:

  // Lambda criteria:
  struct : ConfigurableGroup {
    std::string prefix = "lambdaSelections"; // JSON group name
    Configurable<float> Lambda_MLThreshold{"Lambda_MLThreshold", 0.1, "Decision Threshold value to select lambdas"};
    Configurable<float> AntiLambda_MLThreshold{"AntiLambda_MLThreshold", 0.1, "Decision Threshold value to select antilambdas"};
    Configurable<bool> doMCAssociation{"doMCAssociation", false, "if MC, select true lambda/alambdas only"};
    Configurable<float> LambdaMinDCANegToPv{"LambdaMinDCANegToPv", .05, "min DCA Neg To PV (cm)"};
    Configurable<float> LambdaMinDCAPosToPv{"LambdaMinDCAPosToPv", .05, "min DCA Pos To PV (cm)"};
    Configurable<float> LambdaMaxDCAV0Dau{"LambdaMaxDCAV0Dau", 2.5, "Max DCA V0 Daughters (cm)"};
    Configurable<float> LambdaMinv0radius{"LambdaMinv0radius", 0.0, "Min V0 radius (cm)"};
    Configurable<float> LambdaMaxv0radius{"LambdaMaxv0radius", 40, "Max V0 radius (cm)"};
    Configurable<float> LambdaMinQt{"LambdaMinQt", 0.01, "Min lambda qt value (AP plot) (GeV/c)"};
    Configurable<float> LambdaMaxQt{"LambdaMaxQt", 0.17, "Max lambda qt value (AP plot) (GeV/c)"};
    Configurable<float> LambdaMinAlpha{"LambdaMinAlpha", 0.25, "Min lambda alpha absolute value (AP plot)"};
    Configurable<float> LambdaMaxAlpha{"LambdaMaxAlpha", 1.0, "Max lambda alpha absolute value (AP plot)"};
    Configurable<float> LambdaMinv0cospa{"LambdaMinv0cospa", 0.95, "Min V0 CosPA"};
    Configurable<float> LambdaMaxLifeTime{"LambdaMaxLifeTime", 30, "Max lifetime"};
    Configurable<float> LambdaWindow{"LambdaWindow", 0.015, "Mass window around expected (in GeV/c2). Leave negative to disable"};
    Configurable<float> LambdaMinRapidity{"LambdaMinRapidity", -0.5, "v0 min rapidity"};
    Configurable<float> LambdaMaxRapidity{"LambdaMaxRapidity", 0.5, "v0 max rapidity"};
    Configurable<float> LambdaDauEtaMin{"LambdaDauEtaMin", -0.8, "Min pseudorapidity of daughter tracks"};
    Configurable<float> LambdaDauEtaMax{"LambdaDauEtaMax", 0.8, "Max pseudorapidity of daughter tracks"};
    Configurable<float> LambdaMinZ{"LambdaMinZ", -240, "Min lambda decay point z value (cm)"};
    Configurable<float> LambdaMaxZ{"LambdaMaxZ", 240, "Max lambda decay point z value (cm)"};
    Configurable<int> LambdaMinTPCCrossedRows{"LambdaMinTPCCrossedRows", 50, "Min daughter TPC Crossed Rows"};
    Configurable<int> LambdaMinITSclusters{"LambdaMinITSclusters", 1, "minimum ITS clusters"};
    Configurable<bool> LambdaRejectPosITSafterburner{"LambdaRejectPosITSafterburner", false, "reject positive track formed out of afterburner ITS tracks"};
    Configurable<bool> LambdaRejectNegITSafterburner{"LambdaRejectNegITSafterburner", false, "reject negative track formed out of afterburner ITS tracks"};
  } lambdaSelections;

  //// Photon criteria:
  struct : ConfigurableGroup {
    std::string prefix = "photonSelections"; // JSON group name
    Configurable<float> Gamma_MLThreshold{"Gamma_MLThreshold", 0.1, "Decision Threshold value to select gammas"};
    Configurable<bool> doMCAssociation{"doMCAssociation", false, "if MC, select true photons only"};
    Configurable<int> Photonv0TypeSel{"Photonv0TypeSel", 7, "select on a certain V0 type (leave negative if no selection desired)"};
    Configurable<float> PhotonMinDCADauToPv{"PhotonMinDCADauToPv", 0.0, "Min DCA daughter To PV (cm)"};
    Configurable<float> PhotonMaxDCAV0Dau{"PhotonMaxDCAV0Dau", 3.5, "Max DCA V0 Daughters (cm)"};
    Configurable<int> PhotonMinTPCCrossedRows{"PhotonMinTPCCrossedRows", 30, "Min daughter TPC Crossed Rows"};
    Configurable<float> PhotonMinTPCNSigmas{"PhotonMinTPCNSigmas", -7, "Min TPC NSigmas for daughters"};
    Configurable<float> PhotonMaxTPCNSigmas{"PhotonMaxTPCNSigmas", 7, "Max TPC NSigmas for daughters"};
    Configurable<float> PhotonMinRapidity{"PhotonMinRapidity", -0.5, "v0 min rapidity"};
    Configurable<float> PhotonMaxRapidity{"PhotonMaxRapidity", 0.5, "v0 max rapidity"};
    Configurable<float> PhotonDauEtaMin{"PhotonDauEtaMin", -0.8, "Min pseudorapidity of daughter tracks"};
    Configurable<float> PhotonDauEtaMax{"PhotonDauEtaMax", 0.8, "Max pseudorapidity of daughter tracks"};
    Configurable<float> PhotonMinRadius{"PhotonMinRadius", 3.0, "Min photon conversion radius (cm)"};
    Configurable<float> PhotonMaxRadius{"PhotonMaxRadius", 115, "Max photon conversion radius (cm)"};
    Configurable<float> PhotonMinZ{"PhotonMinZ", -240, "Min photon conversion point z value (cm)"};
    Configurable<float> PhotonMaxZ{"PhotonMaxZ", 240, "Max photon conversion point z value (cm)"};
    Configurable<float> PhotonMaxQt{"PhotonMaxQt", 0.08, "Max photon qt value (AP plot) (GeV/c)"};
    Configurable<float> PhotonMaxAlpha{"PhotonMaxAlpha", 1.0, "Max photon alpha absolute value (AP plot)"};
    Configurable<float> PhotonMinV0cospa{"PhotonMinV0cospa", 0.80, "Min V0 CosPA"};
    Configurable<float> PhotonMaxMass{"PhotonMaxMass", 0.10, "Max photon mass (GeV/c^{2})"};
    Configurable<float> PhotonPhiMin1{"PhotonPhiMin1", -1, "Phi min value to reject photons, region 1 (leave negative if no selection desired)"};
    Configurable<float> PhotonPhiMax1{"PhotonPhiMax1", -1, "Phi max value to reject photons, region 1 (leave negative if no selection desired)"};
    Configurable<float> PhotonPhiMin2{"PhotonPhiMin2", -1, "Phi max value to reject photons, region 2 (leave negative if no selection desired)"};
    Configurable<float> PhotonPhiMax2{"PhotonPhiMax2", -1, "Phi min value to reject photons, region 2 (leave negative if no selection desired)"};
  } photonSelections;

  //// Photon criteria:
  struct : ConfigurableGroup {
    std::string prefix = "EMCalPhotonSelections"; // JSON group name
    Configurable<int> definition{"definition", 13, "Cluster definitions to be accepted (e.g. 13 for kV3MostSplitLowSeed)"};
    Configurable<int> MinCells{"MinCells", 1, "Min number of cells in cluster"};
    Configurable<float> MinEnergy{"MinEnergy", 0.0, "Minimum energy of selected clusters (GeV)"};
    Configurable<float> MaxEnergy{"MaxEnergy", 5, "Max energy of selected clusters (GeV)"};
    Configurable<float> MaxEta{"MaxEta", 1.0, "Max absolute cluster Eta"};
    Configurable<float> MinTime{"MinTime", -50, "Minimum time of selected clusters (ns)"};
    Configurable<float> MaxTime{"MaxTime", 50, "Max time of selected clusters (ns)"};
    Configurable<bool> RemoveExotic{"RemoveExotic", false, "Flag to enable the removal of exotic clusters"};
    Configurable<float> MinM02{"MinM02", -1., "Minimum shower shape long axis"};
    Configurable<float> MaxM02{"MaxM02", 5., "Max shower shape long axis"};

  } EMCalPhotonSelections;

  // KShort criteria:
  struct : ConfigurableGroup {
    std::string prefix = "kshortSelections"; // JSON group name
    Configurable<float> KShort_MLThreshold{"KShort_MLThreshold", 0.1, "Decision Threshold value to select kshorts"};
    Configurable<bool> doMCAssociation{"doMCAssociation", false, "if MC, select true kshorts only"};
    Configurable<float> KShortMinDCANegToPv{"KShortMinDCANegToPv", .05, "min DCA Neg To PV (cm)"};
    Configurable<float> KShortMinDCAPosToPv{"KShortMinDCAPosToPv", .05, "min DCA Pos To PV (cm)"};
    Configurable<float> KShortMaxDCAV0Dau{"KShortMaxDCAV0Dau", 2.5, "Max DCA V0 Daughters (cm)"};
    Configurable<float> KShortMinv0radius{"KShortMinv0radius", 0.0, "Min V0 radius (cm)"};
    Configurable<float> KShortMaxv0radius{"KShortMaxv0radius", 40, "Max V0 radius (cm)"};
    Configurable<float> KShortMinv0cospa{"KShortMinv0cospa", 0.95, "Min V0 CosPA"};
    Configurable<float> KShortMaxLifeTime{"KShortMaxLifeTime", 20, "Max lifetime"};
    Configurable<float> KShortWindow{"KShortWindow", 0.015, "Mass window around expected (in GeV/c2). Leave negative to disable"};
    Configurable<float> KShortMinRapidity{"KShortMinRapidity", -0.5, "v0 min rapidity"};
    Configurable<float> KShortMaxRapidity{"KShortMaxRapidity", 0.5, "v0 max rapidity"};
    Configurable<float> KShortDauEtaMin{"KShortDauEtaMin", -0.8, "Min pseudorapidity of daughter tracks"};
    Configurable<float> KShortDauEtaMax{"KShortDauEtaMax", 0.8, "Max pseudorapidity of daughter tracks"};
    Configurable<float> KShortMinZ{"KShortMinZ", -240, "Min kshort decay point z value (cm)"};
    Configurable<float> KShortMaxZ{"KShortMaxZ", 240, "Max kshort decay point z value (cm)"};
    Configurable<int> KShortMinTPCCrossedRows{"KShortMinTPCCrossedRows", 50, "Min daughter TPC Crossed Rows"};
    Configurable<int> KShortMinITSclusters{"KShortMinITSclusters", 1, "minimum ITS clusters"};
    Configurable<bool> KShortRejectPosITSafterburner{"KShortRejectPosITSafterburner", false, "reject positive track formed out of afterburner ITS tracks"};
    Configurable<bool> KShortRejectNegITSafterburner{"KShortRejectNegITSafterburner", false, "reject negative track formed out of afterburner ITS tracks"};
    Configurable<float> KShortArmenterosCoefficient{"KShortArmenterosCoefficient", 0.2, "Armenteros-Podolanski coefficient to reject lambdas"};
    Configurable<float> KShortMaxTPCNSigmas{"KShortMaxTPCNSigmas", 1e+9, "Max |TPC NSigma| (pion hypothesis) for K0S daughters"};
  } kshortSelections;

  // Xi0 criteria:
  struct : ConfigurableGroup {
    std::string prefix = "cascadeSelections"; // JSON group name
    Configurable<float> maxPi0Rapidity{"maxPi0Rapidity", 1.0, "Maximum rapidity of pi0"};
    Configurable<float> massPi0Window{"massPi0Window", 0.115, "Maximum pi0 mass (GeV/c)"};
    Configurable<float> dcaPi0daughters{"dcaPi0daughters", 1., "Maximum DCA between pi0 daughters"};
    Configurable<float> radiusPi0{"radiusPi0", 2.5, "Max DCA V0 Daughters (cm)"};
    Configurable<float> dcaPi0ToPV{"dcaPi0ToPV", 0.0, "Minimum Pi0 DCA to PV(cm)"};
    Configurable<float> dcaCascadeDaughters{"dcaCascadeDaughters", 1., "Maximum DCA between cascade daughters"};
    Configurable<float> radiusCascade{"radiusCascade", 2.5, "Minimum cascade decay radius (cm)"};
    Configurable<float> cosPACascade{"cosPACascade", 0.95, "Min cascade CosPA"};
  } cascadeSelections;

  // KStar criteria:
  Configurable<float> KStarWindow{"KStarWindow", 0.1, "Mass window around expected (in GeV/c2)"};
  Configurable<float> KStarMaxRap{"KStarMaxRap", 0.8, "Max kstar rapidity"};

  //// Sigma0 criteria:
  Configurable<float> Sigma0Window{"Sigma0Window", 0.1, "Mass window around expected (in GeV/c2)"};
  Configurable<float> SigmaMaxRap{"SigmaMaxRap", 0.8, "Max sigma0 rapidity"};

  //// Pi0 criteria::
  Configurable<float> Pi0MaxRap{"Pi0MaxRap", 0.8, "Max Pi0 Rapidity"};
  Configurable<float> Pi0MassWindow{"Pi0MassWindow", 0.115, "Mass window around expected (in GeV/c2)"};

  //// Generated particles criteria:
  struct : ConfigurableGroup {
    std::string prefix = "genSelections"; // JSON group name
    Configurable<bool> doQA{"doQA", true, "If True, fill QA histos"};
    Configurable<bool> mc_keepOnlyFromGenerator{"mc_keepOnlyFromGenerator", false, "Keep only mcparticles from the generator"};
    Configurable<bool> mc_keepOnlyFromTransport{"mc_keepOnlyFromTransport", false, "Keep only mcparticles from the transport code"};
    Configurable<int> mc_selectMCProcess{"mc_selectMCProcess", -1, "Keep only mcparticles produced in the selected MC process"};
    Configurable<float> mc_rapidityMin{"mc_rapidityMin", -0.5, "Min generated particle rapidity"};
    Configurable<float> mc_rapidityMax{"mc_rapidityMax", 0.5, "Max generated particle rapidity"};
  } genSelections;

  struct : ConfigurableGroup {
    // base properties
    std::string prefix = "axisConfig"; // JSON group name
    ConfigurableAxis axisPt{"axisPt", {VARIABLE_WIDTH, 0.0f, 0.1f, 0.2f, 0.3f, 0.4f, 0.5f, 0.6f, 0.7f, 0.8f, 0.9f, 1.0f, 1.1f, 1.2f, 1.3f, 1.4f, 1.5f, 1.6f, 1.7f, 1.8f, 1.9f, 2.0f, 2.2f, 2.4f, 2.6f, 2.8f, 3.0f, 3.2f, 3.4f, 3.6f, 3.8f, 4.0f, 4.4f, 4.8f, 5.2f, 5.6f, 6.0f, 6.5f, 7.0f, 7.5f, 8.0f, 9.0f, 10.0f, 11.0f, 12.0f, 13.0f, 14.0f, 15.0f, 17.0f, 19.0f, 21.0f, 23.0f, 25.0f, 30.0f, 35.0f, 40.0f, 50.0f}, "pt axis for analysis"};
    ConfigurableAxis axisCentrality{"axisCentrality", {VARIABLE_WIDTH, 0.0f, 5.0f, 10.0f, 20.0f, 30.0f, 40.0f, 50.0f, 60.0f, 70.0f, 80.0f, 90.0f, 100.0f, 110.0f}, "Centrality"};
    ConfigurableAxis axisNch{"axisNch", {300, 0.0f, 3000.0f}, "N_{ch}"};

    // Invariant Mass
    ConfigurableAxis axisSigmaMass{"axisSigmaMass", {500, 1.10f, 1.30f}, "#it{M}_{#Sigma^{0}} (GeV/#it{c}^{2})"};
    ConfigurableAxis axisLambdaMass{"axisLambdaMass", {200, 1.101f, 1.131f}, "#it{M}_{#Lambda} (GeV/#it{c}^{2})"};
    ConfigurableAxis axisPhotonMass{"axisPhotonMass", {200, 0.0f, 0.3f}, "#it{M}_{#Gamma} (GeV/#it{c}^{2})"};
    ConfigurableAxis axisK0SMass{"axisK0SMass", {200, 0.4f, 0.6f}, "#it{M}_{K^{0}_{S}} (GeV/#it{c}^{2})"};
    ConfigurableAxis axisKStarMass{"axisKStarMass", {500, 0.6f, 1.6f}, "#it{M}_{K^{*}} (GeV/#it{c}}^{2})"};
    ConfigurableAxis axisPi0Mass{"axisPi0Mass", {100, 0.08f, 0.18f}, "#it{M}_{#pi^{0}} (GeV/#it{c}^{2})"};
    ConfigurableAxis axisXi0Mass{"axisXi0Mass", {100, 1.27f, 1.37f}, "#it{M}_{#Xi^{0}} (GeV/#it{c}^{2})"};

    // AP plot axes
    ConfigurableAxis axisAPAlpha{"axisAPAlpha", {220, -1.1f, 1.1f}, "V0 AP alpha"};
    ConfigurableAxis axisAPQt{"axisAPQt", {220, 0.0f, 0.5f}, "V0 AP alpha"};

    // topological variable QA axes
    ConfigurableAxis axisTPCrows{"axisTPCrows", {160, 0.0f, 160.0f}, "N TPC rows"};
    ConfigurableAxis axisNCls{"axisNCls", {8, -0.5, 7.5}, "NCls"};
    ConfigurableAxis axisTPCNSigma{"axisTPCNSigma", {40, -10, 10}, "TPC NSigma"};
    ConfigurableAxis axisDCAtoPV{"axisDCAtoPV", {500, 0.0f, 50.0f}, "DCA (cm)"};
    ConfigurableAxis axisXY{"axisXY", {120, -120.0f, 120.0f}, "XY axis"};
    ConfigurableAxis axisZ{"axisZ", {120, -120.0f, 120.0f}, "V0 Z position (cm)"};
    ConfigurableAxis axisDCAdau{"axisDCAdau", {50, 0.0f, 5.0f}, "DCA (cm)"};
    ConfigurableAxis axisCosPA{"axisCosPA", {200, 0.5f, 1.0f}, "Cosine of pointing angle"};
    ConfigurableAxis axisRadius{"axisRadius", {240, 0.0f, 120.0f}, "V0 radius (cm)"};
    ConfigurableAxis axisPhi{"axisPhi", {200, 0, 2 * o2::constants::math::PI}, "Phi for photons"};
    ConfigurableAxis axisPA{"axisPA", {100, 0.0f, 1}, "Pointing angle"};
    ConfigurableAxis axisRapidity{"axisRapidity", {100, -2.0f, 2.0f}, "Rapidity"};
    ConfigurableAxis axisCandSel{"axisCandSel", {15, 0.5f, +15.5f}, "Candidate Selection"};
    ConfigurableAxis axisIRBinning{"axisIRBinning", {151, -10, 1500}, "Binning for the interaction rate (kHz)"};
    ConfigurableAxis axisLifetime{"axisLifetime", {200, 0, 50}, "Lifetime"};

    // EMCal-specifc
    ConfigurableAxis axisClrDefinition{"axisClrDefinition", {51, -0.5, 50.5}, "Cluster Definition"};
    ConfigurableAxis axisClrNCells{"axisClrNCells", {25, 0.0, 25}, "N cells per cluster"};
    ConfigurableAxis axisClrEnergy{"axisClrEnergy", {400, 0.0, 10}, "Energy per cluster"};
    ConfigurableAxis axisClrTime{"axisClrTime", {300, -30.0, 30.0}, "cluster time (ns)"};
    ConfigurableAxis axisClrShape{"axisClrShape", {100, 0.0, 1.0}, "cluster shape"};
  } axisConfig;

  struct : ConfigurableGroup {
    std::string prefix = "fitterConfiguration"; // JSON group name
    Configurable<bool> propagateToPCA{"propagateToPCA", true, "Propagate to PCA?"};
    Configurable<float> minParamChange{"minParamChange", 4., "Stop minimization iterations if largest change of any X is smaller than this."};
    Configurable<float> minRelChi2Change{"minRelChi2Change", 0.9, "Stop iterations is chi2/chi2old > this"};
    Configurable<float> maxR{"maxR", 200., "Don't consider as a seed (circles intersection) if its R exceeds this"};
    Configurable<float> maxDXYIni{"maxDXYIni", 4.0f, "Don't consider as a seed (circles intersection) if XY distance exceeds this"};
    Configurable<float> maxDZIni{"maxDZIni", 1e9, "Don't consider as a seed (circles intersection) if Z distance exceeds this"};
    Configurable<float> maxChi2{"maxChi2", 1e9, "Max dca from prongs to vertex"};
    Configurable<bool> useAbsDCA{"useAbsDCA", true, "Use abs dca minimization"};
    Configurable<bool> useWeightedFinalPCA{"useWeightedFinalPCA", false, "Max generated particle rapidity"};
  } fitterConfiguration;

  // CCDB options
  struct : ConfigurableGroup {
    // manual
    Configurable<bool> useCustomRunNumber{"ccdbConfigurations.useCustomRunNumber", false, "Use custom run number"};
    Configurable<int> customRunNumber{"ccdbConfigurations.customRunNumber", 544122, "Manually set the run number "};
    Configurable<std::string> ccdburl{"ccdburl", "http://alice-ccdb.cern.ch", "url of the ccdb repository"};
  } ccdbConfigurations;

  o2::vertexing::DCAFitterN<2> fitter2Prongs; // 2-prong o2 dca fitter
  o2::vertexing::DCAFitterN<3> fitter3Prongs; // 3-prong o2 dca fitter

  void init(InitContext const&)
  {
    LOGF(info, "Initializing now: cross-checking correctness...");
    if (doprocessRealData +
          doprocessRealDataWithTOF +
          doprocessRealDataWithEMCal +
          doprocessMonteCarlo +
          doprocessMonteCarloWithTOF +
          doprocessMonteCarloWithEMCal +
          doprocessV0QA +
          doprocessV0MCQA >
        1) {
      LOGF(fatal, "You have enabled more than one process function. Please check your configuration! Aborting now.");
    }

    // setting CCDB service
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    ccdb->setURL(ccdbConfigurations.ccdburl.value);

    histos.add("hEventCentrality", "hEventCentrality", kTH1D, {axisConfig.axisCentrality});

    if (eventSelections.fUseEventSelection) {
      histos.add("hEventSelection", "hEventSelection", kTH1D, {{21, -0.5f, +20.5f}});
      histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(1, "All collisions");
      histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(2, "sel8 cut");
      histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(3, "kIsTriggerTVX");
      histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(4, "kNoITSROFrameBorder");
      histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(5, "kNoTimeFrameBorder");
      histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(6, "posZ cut");
      histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(7, "kIsVertexITSTPC");
      histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(8, "kIsGoodZvtxFT0vsPV");
      histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(9, "kIsVertexTOFmatched");
      histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(10, "kIsVertexTRDmatched");
      histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(11, "kNoSameBunchPileup");
      histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(12, "kNoCollInTimeRangeStd");
      histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(13, "kNoCollInTimeRangeStrict");
      histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(14, "kNoCollInTimeRangeNarrow");
      histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(15, "kNoCollInRofStd");
      histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(16, "kNoCollInRofStrict");
      if (doPPAnalysis) {
        histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(17, "INEL>0");
        histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(18, "INEL>1");
      } else {
        histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(17, "Below min occup.");
        histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(18, "Above max occup.");
      }
      histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(19, "Below min IR");
      histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(20, "Above max IR");

      if (fGetIR) {
        histos.add("GeneralQA/hRunNumberNegativeIR", "", kTH1D, {{1, 0., 1.}});
        histos.add("GeneralQA/hInteractionRate", "hInteractionRate", kTH1D, {axisConfig.axisIRBinning});
        histos.add("GeneralQA/hCentralityVsInteractionRate", "hCentralityVsInteractionRate", kTH2D, {axisConfig.axisCentrality, axisConfig.axisIRBinning});
      }
    }

    bool fUsePCMPhoton = !doprocessRealDataWithEMCal && !doprocessMonteCarloWithEMCal && !doprocessPCMVsEMCalQA;

    for (const auto& histodir : DirList) {
      if ((histodir == "V0BeforeSel" && !fFillNoSelV0Histos) ||
          (histodir == "PhotonSel" && !fFillSelPhotonHistos && !fUsePCMPhoton) ||
          (histodir == "LambdaSel" && !fFillSelLambdaHistos) ||
          (histodir == "KShortSel" && !fFillSelKShortHistos)) {
        continue;
      }

      histos.add(histodir + "/hpT", "hpT", kTH1D, {axisConfig.axisPt});
      histos.add(histodir + "/hV0Type", "hV0Type", kTH1D, {{8, 0.5f, 8.5f}});
      histos.add(histodir + "/hNegEta", "hNegEta", kTH1D, {axisConfig.axisRapidity});
      histos.add(histodir + "/hPosEta", "hPosEta", kTH1D, {axisConfig.axisRapidity});
      histos.add(histodir + "/hDCANegToPV", "hDCANegToPV", kTH1D, {axisConfig.axisDCAtoPV});
      histos.add(histodir + "/hDCAPosToPV", "hDCAPosToPV", kTH1D, {axisConfig.axisDCAtoPV});
      histos.add(histodir + "/hDCADau", "hnDCADau", kTH1D, {axisConfig.axisDCAdau});
      histos.add(histodir + "/hRadius", "hnRadius", kTH1D, {axisConfig.axisRadius});
      histos.add(histodir + "/hZ", "hZ", kTH1D, {axisConfig.axisZ});
      histos.add(histodir + "/hCosPA", "hCosPA", kTH1D, {axisConfig.axisCosPA});
      histos.add(histodir + "/hPhi", "hPhi", kTH1D, {axisConfig.axisPhi});
      histos.add(histodir + "/hPosTPCCR", "hPosTPCCR", kTH1D, {axisConfig.axisTPCrows});
      histos.add(histodir + "/hNegTPCCR", "hNegTPCCR", kTH1D, {axisConfig.axisTPCrows});
      histos.add(histodir + "/hPosITSNCls", "hPosITSNCls", kTH1D, {axisConfig.axisNCls});
      histos.add(histodir + "/hNegITSNCls", "hNegITSNCls", kTH1D, {axisConfig.axisNCls});
      histos.add(histodir + "/hPosTPCNSigmaEl", "hPosTPCNSigmaEl", kTH1D, {axisConfig.axisTPCNSigma});
      histos.add(histodir + "/hNegTPCNSigmaEl", "hNegTPCNSigmaEl", kTH1D, {axisConfig.axisTPCNSigma});
      histos.add(histodir + "/hPosTPCNSigmaPi", "hPosTPCNSigmaPi", kTH1D, {axisConfig.axisTPCNSigma});
      histos.add(histodir + "/hNegTPCNSigmaPi", "hNegTPCNSigmaPi", kTH1D, {axisConfig.axisTPCNSigma});
      histos.add(histodir + "/hPosTPCNSigmaPr", "hPosTPCNSigmaPr", kTH1D, {axisConfig.axisTPCNSigma});
      histos.add(histodir + "/hNegTPCNSigmaPr", "hNegTPCNSigmaPr", kTH1D, {axisConfig.axisTPCNSigma});
      histos.add(histodir + "/h2dArmenteros", "h2dArmenteros", kTH2D, {axisConfig.axisAPAlpha, axisConfig.axisAPQt});

      histos.add(histodir + "/hPhotonY", "hPhotonY", kTH1D, {axisConfig.axisRapidity});
      histos.add(histodir + "/hPhotonMass", "hPhotonMass", kTH1D, {axisConfig.axisPhotonMass});
      histos.add(histodir + "/h2dMassPhotonVsK0S", "h2dMassPhotonVsK0S", kTH2D, {axisConfig.axisPhotonMass, axisConfig.axisK0SMass});
      histos.add(histodir + "/h2dMassPhotonVsLambda", "h2dMassPhotonVsLambda", kTH2D, {axisConfig.axisPhotonMass, axisConfig.axisLambdaMass});
      histos.add(histodir + "/hLambdaLifeTime", "hLambdaLifeTime", kTH1D, {axisConfig.axisLifetime});
      histos.add(histodir + "/hLambdaY", "hLambdaY", kTH1D, {axisConfig.axisRapidity});
      histos.add(histodir + "/hLambdaMass", "hLambdaMass", kTH1D, {axisConfig.axisLambdaMass});
      histos.add(histodir + "/hALambdaMass", "hALambdaMass", kTH1D, {axisConfig.axisLambdaMass});
      histos.add(histodir + "/h2dMassLambdaVsK0S", "h2dMassLambdaVsK0S", kTH2D, {axisConfig.axisLambdaMass, axisConfig.axisK0SMass});
      histos.add(histodir + "/h2dMassLambdaVsGamma", "h2dMassLambdaVsGamma", kTH2D, {axisConfig.axisLambdaMass, axisConfig.axisPhotonMass});
      histos.add(histodir + "/hKShortLifeTime", "hKShortLifeTime", kTH1D, {axisConfig.axisLifetime});
      histos.add(histodir + "/hKShortY", "hKShortY", kTH1D, {axisConfig.axisRapidity});
      histos.add(histodir + "/hKShortMass", "hKShortMass", kTH1D, {axisConfig.axisK0SMass});
      histos.add(histodir + "/h2dMassK0SvsLambda", "h2dMassK0SvsLambda", kTH2D, {axisConfig.axisK0SMass, axisConfig.axisLambdaMass});
      histos.add(histodir + "/h2dMassK0SVsGamma", "h2dMassK0SVsGamma", kTH2D, {axisConfig.axisK0SMass, axisConfig.axisPhotonMass});

      if (histodir != "V0BeforeSel" && fFillV03DPositionHistos) // We dont want this for all reco v0s!
        histos.add(histodir + "/h3dV0XYZ", "h3dV0XYZ", kTH3D, {axisConfig.axisXY, axisConfig.axisXY, axisConfig.axisZ});
    }

    if (fUsePCMPhoton || doprocessPCMVsEMCalQA) {
      histos.add("PhotonSel/hSelectionStatistics", "hSelectionStatistics", kTH1D, {axisConfig.axisCandSel});
      histos.get<TH1>(HIST("PhotonSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(1, "No Sel");
      histos.get<TH1>(HIST("PhotonSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(2, "Mass");
      histos.get<TH1>(HIST("PhotonSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(3, "Y");
      histos.get<TH1>(HIST("PhotonSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(4, "Neg Eta");
      histos.get<TH1>(HIST("PhotonSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(5, "Pos Eta");
      histos.get<TH1>(HIST("PhotonSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(6, "DCAToPV");
      histos.get<TH1>(HIST("PhotonSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(7, "DCADau");
      histos.get<TH1>(HIST("PhotonSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(8, "Radius");
      histos.get<TH1>(HIST("PhotonSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(9, "Z");
      histos.get<TH1>(HIST("PhotonSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(10, "CosPA");
      histos.get<TH1>(HIST("PhotonSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(11, "Phi");
      histos.get<TH1>(HIST("PhotonSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(12, "Armenteros");
      histos.get<TH1>(HIST("PhotonSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(13, "TPCCR");
      histos.get<TH1>(HIST("PhotonSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(14, "TPC NSigma");

      if (doprocessPCMVsEMCalQA) {
        histos.add("EMCalPhotonSel/hSelectionStatistics", "hSelectionStatistics", kTH1D, {axisConfig.axisCandSel});
        histos.get<TH1>(HIST("EMCalPhotonSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(1, "No Sel");
        histos.get<TH1>(HIST("EMCalPhotonSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(2, "Definition");
        histos.get<TH1>(HIST("EMCalPhotonSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(3, "MinCell");
        histos.get<TH1>(HIST("EMCalPhotonSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(4, "Energy");
        histos.get<TH1>(HIST("EMCalPhotonSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(5, "Eta");
        histos.get<TH1>(HIST("EMCalPhotonSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(6, "Time");
        histos.get<TH1>(HIST("EMCalPhotonSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(7, "Exotic");
        histos.get<TH1>(HIST("EMCalPhotonSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(8, "Shape");
      }

    } else {
      for (const auto& histodir : DirList2) {
        histos.add(histodir + "/hDefinition", "hDefinition", kTH1D, {axisConfig.axisClrDefinition});
        histos.add(histodir + "/h2dNCells", "h2dNCells", kTH2D, {axisConfig.axisPt, axisConfig.axisClrNCells});
        histos.add(histodir + "/h2dEnergy", "h2dEnergy", kTH2D, {axisConfig.axisPt, axisConfig.axisClrEnergy});
        histos.add(histodir + "/h2dEtaVsPhi", "h2dEtaVsPhi", kTH2D, {axisConfig.axisRapidity, axisConfig.axisPhi});
        histos.add(histodir + "/h2dTime", "h2dTime", kTH2D, {axisConfig.axisPt, axisConfig.axisClrTime});
        histos.add(histodir + "/hExotic", "hExotic", kTH1D, {{2, -0.5f, 1.5f}});
        histos.add(histodir + "/h2dShape", "h2dShape", kTH2D, {axisConfig.axisPt, axisConfig.axisClrShape});
      }

      histos.add("EMCalPhotonSel/hSelectionStatistics", "hSelectionStatistics", kTH1D, {axisConfig.axisCandSel});
      histos.get<TH1>(HIST("EMCalPhotonSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(1, "No Sel");
      histos.get<TH1>(HIST("EMCalPhotonSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(2, "Definition");
      histos.get<TH1>(HIST("EMCalPhotonSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(3, "MinCell");
      histos.get<TH1>(HIST("EMCalPhotonSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(4, "Energy");
      histos.get<TH1>(HIST("EMCalPhotonSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(5, "Eta");
      histos.get<TH1>(HIST("EMCalPhotonSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(6, "Time");
      histos.get<TH1>(HIST("EMCalPhotonSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(7, "Exotic");
      histos.get<TH1>(HIST("EMCalPhotonSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(8, "Shape");
    }

    histos.add("LambdaSel/hSelectionStatistics", "hSelectionStatistics", kTH1D, {axisConfig.axisCandSel});
    histos.get<TH1>(HIST("LambdaSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(1, "No Sel");
    histos.get<TH1>(HIST("LambdaSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(2, "Mass");
    histos.get<TH1>(HIST("LambdaSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(3, "Y");
    histos.get<TH1>(HIST("LambdaSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(4, "Neg Eta");
    histos.get<TH1>(HIST("LambdaSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(5, "Pos Eta");
    histos.get<TH1>(HIST("LambdaSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(6, "DCAToPV");
    histos.get<TH1>(HIST("LambdaSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(7, "Radius");
    histos.get<TH1>(HIST("LambdaSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(8, "Z");
    histos.get<TH1>(HIST("LambdaSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(9, "DCADau");
    histos.get<TH1>(HIST("LambdaSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(10, "Armenteros");
    histos.get<TH1>(HIST("LambdaSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(11, "CosPA");
    histos.get<TH1>(HIST("LambdaSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(12, "TPCCR");
    histos.get<TH1>(HIST("LambdaSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(13, "ITSNCls");
    histos.get<TH1>(HIST("LambdaSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(14, "Lifetime");

    histos.add("KShortSel/hSelectionStatistics", "hSelectionStatistics", kTH1D, {axisConfig.axisCandSel});
    histos.get<TH1>(HIST("KShortSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(1, "No Sel");
    histos.get<TH1>(HIST("KShortSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(2, "Mass");
    histos.get<TH1>(HIST("KShortSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(3, "Y");
    histos.get<TH1>(HIST("KShortSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(4, "Neg Eta");
    histos.get<TH1>(HIST("KShortSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(5, "Pos Eta");
    histos.get<TH1>(HIST("KShortSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(6, "DCAToPV");
    histos.get<TH1>(HIST("KShortSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(7, "Radius");
    histos.get<TH1>(HIST("KShortSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(8, "Z");
    histos.get<TH1>(HIST("KShortSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(9, "DCADau");
    histos.get<TH1>(HIST("KShortSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(10, "Armenteros");
    histos.get<TH1>(HIST("KShortSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(11, "CosPA");
    histos.get<TH1>(HIST("KShortSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(12, "TPCCR");
    histos.get<TH1>(HIST("KShortSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(13, "ITSNCls");
    histos.get<TH1>(HIST("KShortSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(14, "Lifetime");
    histos.get<TH1>(HIST("KShortSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(15, "TPC NSigma");

    if (doprocessRealData || doprocessRealDataWithTOF || doprocessRealDataWithEMCal || doprocessMonteCarlo || doprocessMonteCarloWithTOF || doprocessMonteCarloWithEMCal) {
      histos.add("SigmaSel/hSigma0DauDeltaIndex", "hSigma0DauDeltaIndex", kTH1F, {{100, -49.5f, 50.5f}});
      histos.add("SigmaSel/hSelectionStatistics", "hSelectionStatistics", kTH1D, {axisConfig.axisCandSel});
      histos.get<TH1>(HIST("SigmaSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(1, "No Sel");
      histos.get<TH1>(HIST("SigmaSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(2, "Sigma Mass Window");
      histos.get<TH1>(HIST("SigmaSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(3, "Sigma Y Window");

      histos.add("SigmaSel/hSigmaMassBeforeSel", "hSigmaMassBeforeSel", kTH1F, {axisConfig.axisSigmaMass});
      histos.add("SigmaSel/hSigmaMassSelected", "hSigmaMassSelected", kTH1F, {axisConfig.axisSigmaMass});

      histos.add("KStarSel/hSelectionStatistics", "hSelectionStatistics", kTH1D, {axisConfig.axisCandSel});
      histos.get<TH1>(HIST("KStarSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(1, "No Sel");
      histos.get<TH1>(HIST("KStarSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(2, "KStar Mass Window");
      histos.get<TH1>(HIST("KStarSel/hSelectionStatistics"))->GetXaxis()->SetBinLabel(3, "KStar Y Window");

      histos.add("KStarSel/hKStarMassSelected", "hKStarMassSelected", kTH1F, {axisConfig.axisKStarMass});
    }

    if (fillXi0Tables) {
      histos.add("Xi0Sel/hPi0Mass", "hPi0Mass", kTH1F, {axisConfig.axisPi0Mass});
      histos.add("Xi0Sel/hXi0Mass", "hXi0Mass", kTH1F, {axisConfig.axisXi0Mass});
    }

    if (doAssocStudy && (doprocessMonteCarlo || doprocessMonteCarloWithTOF)) {
      histos.add("V0AssoQA/h2dIRVsPt_TrueGamma", "h2dIRVsPt_TrueGamma", kTH2F, {axisConfig.axisIRBinning, axisConfig.axisPt});
      histos.add("V0AssoQA/h3dPAVsIRVsPt_TrueGamma", "h3dPAVsIRVsPt_TrueGamma", kTH3F, {axisConfig.axisPA, axisConfig.axisIRBinning, axisConfig.axisPt});
      histos.add("V0AssoQA/h2dIRVsPt_TrueGamma_BadCollAssig", "h2dIRVsPt_TrueGamma_BadCollAssig", kTH2F, {axisConfig.axisIRBinning, axisConfig.axisPt});
      histos.add("V0AssoQA/h3dPAVsIRVsPt_TrueGamma_BadCollAssig", "h3dPAVsIRVsPt_TrueGamma_BadCollAssig", kTH3F, {axisConfig.axisPA, axisConfig.axisIRBinning, axisConfig.axisPt});

      histos.add("V0AssoQA/h2dIRVsPt_TrueLambda", "h2dIRVsPt_TrueLambda", kTH2F, {axisConfig.axisIRBinning, axisConfig.axisPt});
      histos.add("V0AssoQA/h3dPAVsIRVsPt_TrueLambda", "h3dPAVsIRVsPt_TrueLambda", kTH3F, {axisConfig.axisPA, axisConfig.axisIRBinning, axisConfig.axisPt});
      histos.add("V0AssoQA/h2dIRVsPt_TrueLambda_BadCollAssig", "h2dIRVsPt_TrueLambda_BadCollAssig", kTH2F, {axisConfig.axisIRBinning, axisConfig.axisPt});
      histos.add("V0AssoQA/h3dPAVsIRVsPt_TrueLambda_BadCollAssig", "h3dPAVsIRVsPt_TrueLambda_BadCollAssig", kTH3F, {axisConfig.axisPA, axisConfig.axisIRBinning, axisConfig.axisPt});
    }

    // MC
    if (doprocessMonteCarlo || doprocessMonteCarloWithTOF || doprocessMonteCarloWithEMCal) {
      histos.add("MCQA/h2dPhotonNMothersVsPDG", "h2dPhotonNMothersVsPDG", kTHnSparseD, {{10, -0.5f, +9.5f}, {10001, -5000.5f, +5000.5f}});
      histos.add("MCQA/h2dTrueDaughtersMatrix", "h2dTrueDaughtersMatrix", kTHnSparseD, {{10001, -5000.5f, +5000.5f}, {10001, -5000.5f, +5000.5f}});
      histos.add("MCQA/h2dPhotonNMothersVsMCProcess", "h2dPhotonNMothersVsMCProcess", kTH2D, {{10, -0.5f, +9.5f}, {50, -0.5f, 49.5f}});
      histos.add("MCQA/hPhotonMotherSize", "hPhotonMotherSize", kTH1D, {{10, -0.5f, +9.5f}});
      histos.add("MCQA/hPhotonMCProcess", "hPhotonMCProcess", kTH1D, {{50, -0.5f, 49.5f}});
      histos.add("MCQA/hPhotonMotherMCProcess", "hPhotonMotherMCProcess", kTH1D, {{50, -0.5f, 49.5f}});

      // photons for kstar analysis
      histos.add("MCQA/h2dPhoton_KShortNMothersVsPDG", "h2dPhoton_KShortNMothersVsPDG", kTHnSparseD, {{10, -0.5f, +9.5f}, {10001, -5000.5f, +5000.5f}});
      histos.add("MCQA/h2dPhoton_KShortNMothersVsMCProcess", "h2dPhoton_KShortNMothersVsMCProcess", kTH2D, {{10, -0.5f, +9.5f}, {50, -0.5f, 49.5f}});
      histos.add("MCQA/hPhoton_KShortMotherSize", "hPhoton_KShortMotherSize", kTH1D, {{10, -0.5f, +9.5f}});
      histos.add("MCQA/hPhoton_KShortMCProcess", "hPhoton_KShortMCProcess", kTH1D, {{50, -0.5f, 49.5f}});
      histos.add("MCQA/hPhoton_KShortMotherMCProcess", "hPhoton_KShortMotherMCProcess", kTH1D, {{50, -0.5f, 49.5f}});

      histos.add("MCQA/hLambdaMotherSize", "hLambdaMotherSize", kTH1D, {{10, -0.5f, +9.5f}});
      histos.add("MCQA/hLambdaMCProcess", "hLambdaMCProcess", kTH1D, {{50, -0.5f, 49.5f}});
      histos.add("MCQA/hLambdaMotherMCProcess", "hLambdaMotherMCProcess", kTH1D, {{50, -0.5f, 49.5f}});

      histos.add("MCQA/hKShortMotherSize", "hKShortMotherSize", kTH1D, {{10, -0.5f, +9.5f}});
      histos.add("MCQA/hKShortMCProcess", "hKShortMCProcess", kTH1D, {{50, -0.5f, 49.5f}});
      histos.add("MCQA/hKShortMotherMCProcess", "hKShortMotherMCProcess", kTH1D, {{50, -0.5f, 49.5f}});

      histos.add("MCQA/hSigma0MCCheck", "hSigma0MCCheck", kTH1D, {{4, -0.5f, +3.5f}});
      histos.add("MCQA/hKStarMCCheck", "hKStarMCCheck", kTH1D, {{4, -0.5f, +3.5f}});

      histos.add("MCQA/hNoV0MCCores", "hNoV0MCCores", kTH1D, {{4, -0.5f, +3.5f}});
    }

    if (doprocessPCMVsEMCalQA) {
      histos.add("PhotonMCQA/hPCMPhotonMCpT", "hPCMPhotonMCpT", kTH1D, {axisConfig.axisPt});
      histos.add("PhotonMCQA/h2dPCMPhotonMCpTResolution", "h2dPCMPhotonMCpTResolution", kTH2D, {axisConfig.axisPt, {100, -2.0f, 2.0f}});
      histos.add("PhotonMCQA/hPCMSigma0PhotonMCpT", "hPCMSigma0PhotonMCpT", kTH1D, {axisConfig.axisPt});
      histos.add("PhotonMCQA/h2dPCMSigma0PhotonMCpTResolution", "h2dPCMSigma0PhotonMCpTResolution", kTH2D, {axisConfig.axisPt, {100, -2.0f, 2.0f}});

      histos.add("PhotonMCQA/hEMCalPhotonMCpT", "hEMCalPhotonMCpT", kTH1D, {axisConfig.axisPt});
      histos.add("PhotonMCQA/h2dEMCalPhotonMCpTResolution", "h2dEMCalPhotonMCpTResolution", kTH2D, {axisConfig.axisPt, {100, -2.0f, 2.0f}});
      histos.add("PhotonMCQA/h2dEMCalPhotonMCEnergyResolution", "h2dEMCalPhotonMCEnergyResolution", kTH2D, {axisConfig.axisClrEnergy, {100, -2.0f, 2.0f}});
      histos.add("PhotonMCQA/h2dEMCalPhotonMCEtaResolution", "h2dEMCalPhotonMCEtaResolution", kTH2D, {axisConfig.axisRapidity, {100, -2.0f, 2.0f}});
      histos.add("PhotonMCQA/h2dEMCalPhotonMCPhiResolution", "h2dEMCalPhotonMCPhiResolution", kTH2D, {axisConfig.axisPhi, {100, -2.0f, 2.0f}});
      histos.add("PhotonMCQA/h2dEMCalPhotonMCFractionEnergy", "h2dEMCalPhotonMCFractionEnergy", kTH2D, {axisConfig.axisPt, {100, -1.0f, 1.0f}});

      histos.add("PhotonMCQA/hEMCalSigma0PhotonMCpT", "hEMCalSigma0PhotonMCpT", kTH1D, {axisConfig.axisPt});
      histos.add("PhotonMCQA/h2dEMCalSigma0PhotonMCpTResolution", "h2dEMCalSigma0PhotonMCpTResolution", kTH2D, {axisConfig.axisPt, {100, -2.0f, 2.0f}});
      histos.add("PhotonMCQA/h2dEMCalSigma0PhotonMCEnergyResolution", "h2dEMCalSigma0PhotonMCEnergyResolution", kTH2D, {axisConfig.axisClrEnergy, {100, -2.0f, 2.0f}});
      histos.add("PhotonMCQA/h2dEMCalSigma0PhotonMCEtaResolution", "h2dEMCalSigma0PhotonMCEtaResolution", kTH2D, {axisConfig.axisRapidity, {100, -2.0f, 2.0f}});
      histos.add("PhotonMCQA/h2dEMCalSigma0PhotonMCPhiResolution", "h2dEMCalSigma0PhotonMCPhiResolution", kTH2D, {axisConfig.axisPhi, {100, -2.0f, 2.0f}});
      histos.add("PhotonMCQA/h2dEMCalSigma0PhotonMCFractionEnergy", "h2dEMCalSigma0PhotonMCFractionEnergy", kTH2D, {axisConfig.axisPt, {100, -1.0f, 1.0f}});

      histos.add("PhotonMCQA/hGenPhoton", "hGenPhoton", kTH1D, {axisConfig.axisPt});
      histos.add("PhotonMCQA/hGenSigma0Photon", "hGenSigma0Photon", kTH1D, {axisConfig.axisPt});
    }

    if (doprocessGeneratedRun3 && genSelections.doQA) {

      // Pi0s
      histos.add("GenQA/hGenPi0", "hGenPi0", kTH1D, {axisConfig.axisPt});

      auto hPrimaryPi0s = histos.add<TH1>("GenQA/hPrimaryPi0s", "hPrimaryPi0s", kTH1D, {{2, -0.5f, 1.5f}});
      hPrimaryPi0s->GetXaxis()->SetBinLabel(1, "All Pi0s");
      hPrimaryPi0s->GetXaxis()->SetBinLabel(2, "Primary Pi0s");

      histos.add("GenQA/h2dPi0MCSourceVsPDGMother", "h2dPi0MCSourceVsPDGMother", kTHnSparseD, {{2, -0.5f, 1.5f}, {10001, -5000.5f, +5000.5f}});
      histos.add("GenQA/h2dPi0NDaughtersVsPDG", "h2dPi0NDaughtersVsPDG", kTHnSparseD, {{10, -0.5f, +9.5f}, {10001, -5000.5f, +5000.5f}});

      auto h2DGenPi0TypeVsProducedByGen = histos.add<TH2>("GenQA/h2DGenPi0TypeVsProducedByGen", "h2DGenPi0TypeVsProducedByGen", kTH2D, {{2, -0.5f, 1.5f}, {2, -0.5f, 1.5f}});
      h2DGenPi0TypeVsProducedByGen->GetXaxis()->SetBinLabel(1, "Sterile");
      h2DGenPi0TypeVsProducedByGen->GetXaxis()->SetBinLabel(2, "Non-Sterile");
      h2DGenPi0TypeVsProducedByGen->GetYaxis()->SetBinLabel(1, "Generator");
      h2DGenPi0TypeVsProducedByGen->GetYaxis()->SetBinLabel(2, "Transport");

      // ______________________________________________________
      // Sigma0s
      histos.add("GenQA/hGenSigma0", "hGenSigma0", kTH1D, {axisConfig.axisPt});
      histos.add("GenQA/hGenAntiSigma0", "hGenAntiSigma0", kTH1D, {axisConfig.axisPt});

      histos.add("GenQA/h3dGenSigma0_pTMap", "h3dGenSigma0_pTMap", kTH3D, {axisConfig.axisPt, axisConfig.axisPt, axisConfig.axisPt});
      histos.add("GenQA/h3dGenASigma0_pTMap", "h3dGenASigma0_pTMap", kTH3D, {axisConfig.axisPt, axisConfig.axisPt, axisConfig.axisPt});

      histos.add("GenQA/h2dGenSigma0xy_Generator", "hGenSigma0xy_Generator", kTH2D, {axisConfig.axisXY, axisConfig.axisXY});
      histos.add("GenQA/h2dGenSigma0xy_Transport", "hGenSigma0xy_Transport", kTH2D, {axisConfig.axisXY, axisConfig.axisXY});
      histos.add("GenQA/hGenSigma0Radius_Generator", "hGenSigma0Radius_Generator", kTH1D, {axisConfig.axisRadius});
      histos.add("GenQA/hGenSigma0Radius_Transport", "hGenSigma0Radius_Transport", kTH1D, {axisConfig.axisRadius});

      histos.add("GenQA/h2dSigma0MCSourceVsPDGMother", "h2dSigma0MCSourceVsPDGMother", kTHnSparseD, {{2, -0.5f, 1.5f}, {10001, -5000.5f, +5000.5f}});
      histos.add("GenQA/h2dSigma0NDaughtersVsPDG", "h2dSigma0NDaughtersVsPDG", kTHnSparseD, {{10, -0.5f, +9.5f}, {10001, -5000.5f, +5000.5f}});

      auto hPrimarySigma0s = histos.add<TH1>("GenQA/hPrimarySigma0s", "hPrimarySigma0s", kTH1D, {{2, -0.5f, 1.5f}});
      hPrimarySigma0s->GetXaxis()->SetBinLabel(1, "All Sigma0s");
      hPrimarySigma0s->GetXaxis()->SetBinLabel(2, "Primary Sigma0s");

      auto hGenSpecies = histos.add<TH1>("GenQA/hGenSpecies", "hGenSpecies", kTH1D, {{4, -0.5f, 3.5f}});
      hGenSpecies->GetXaxis()->SetBinLabel(1, "All Prim. Lambda");
      hGenSpecies->GetXaxis()->SetBinLabel(2, "All Prim. ALambda");
      hGenSpecies->GetXaxis()->SetBinLabel(5, "All Sigma0s");
      hGenSpecies->GetXaxis()->SetBinLabel(6, "All ASigma0s");

      histos.add("GenQA/hSigma0NDau", "hSigma0NDau", kTH1D, {{10, -0.5f, +9.5f}});
      histos.add("GenQA/h2dSigma0NDauVsProcess", "h2dSigma0NDauVsProcess", kTH2D, {{10, -0.5f, +9.5f}, {50, -0.5f, 49.5f}});

      auto h2DGenSigma0TypeVsProducedByGen = histos.add<TH2>("GenQA/h2DGenSigma0TypeVsProducedByGen", "h2DGenSigma0TypeVsProducedByGen", kTH2D, {{2, -0.5f, 1.5f}, {2, -0.5f, 1.5f}});
      h2DGenSigma0TypeVsProducedByGen->GetXaxis()->SetBinLabel(1, "Sterile");
      h2DGenSigma0TypeVsProducedByGen->GetXaxis()->SetBinLabel(2, "Non-Sterile");
      h2DGenSigma0TypeVsProducedByGen->GetYaxis()->SetBinLabel(1, "Generator");
      h2DGenSigma0TypeVsProducedByGen->GetYaxis()->SetBinLabel(2, "Transport");

      // ______________________________________________________
      // KStar
      histos.add("GenQA/hGenKStar", "hGenKStar", kTH1D, {axisConfig.axisPt});

      histos.add("GenQA/h2dGenKStarxy_Generator", "hGenKStarxy_Generator", kTH2D, {axisConfig.axisXY, axisConfig.axisXY});
      histos.add("GenQA/h2dGenKStarxy_Transport", "hGenKStarxy_Transport", kTH2D, {axisConfig.axisXY, axisConfig.axisXY});
      histos.add("GenQA/hGenKStarRadius_Generator", "hGenKStarRadius_Generator", kTH1D, {axisConfig.axisRadius});
      histos.add("GenQA/hGenKStarRadius_Transport", "hGenKStarRadius_Transport", kTH1D, {axisConfig.axisRadius});

      histos.add("GenQA/h2dKStarMCSourceVsPDGMother", "h2dKStarMCSourceVsPDGMother", kTHnSparseD, {{2, -0.5f, 1.5f}, {10001, -5000.5f, +5000.5f}});
      histos.add("GenQA/h2dKStarNDaughtersVsPDG", "h2dKStarNDaughtersVsPDG", kTHnSparseD, {{10, -0.5f, +9.5f}, {10001, -5000.5f, +5000.5f}});

      auto hPrimaryKStars = histos.add<TH1>("GenQA/hPrimaryKStars", "hPrimaryKStars", kTH1D, {{2, -0.5f, 1.5f}});
      hPrimaryKStars->GetXaxis()->SetBinLabel(1, "All KStars");
      hPrimaryKStars->GetXaxis()->SetBinLabel(2, "Primary KStars");

      auto hGenSpeciesKStar = histos.add<TH1>("GenQA/hGenSpeciesKStar", "hGenSpeciesKStar", kTH1D, {{4, -0.5f, 3.5f}});
      hGenSpeciesKStar->GetXaxis()->SetBinLabel(1, "All Prim. KShort");
      hGenSpeciesKStar->GetXaxis()->SetBinLabel(5, "All KStars");

      histos.add("GenQA/hKStarNDau", "hKStarNDau", kTH1D, {{10, -0.5f, +9.5f}});
      histos.add("GenQA/h2dKStarNDauVsProcess", "h2dKStarNDauVsProcess", kTH2D, {{10, -0.5f, +9.5f}, {50, -0.5f, 49.5f}});

      auto h2DGenKStarTypeVsProducedByGen = histos.add<TH2>("GenQA/h2DGenKStarTypeVsProducedByGen", "h2DGenKStarTypeVsProducedByGen", kTH2D, {{2, -0.5f, 1.5f}, {2, -0.5f, 1.5f}});
      h2DGenKStarTypeVsProducedByGen->GetXaxis()->SetBinLabel(1, "Sterile");
      h2DGenKStarTypeVsProducedByGen->GetXaxis()->SetBinLabel(2, "Non-Sterile");
      h2DGenKStarTypeVsProducedByGen->GetYaxis()->SetBinLabel(1, "Generator");
      h2DGenKStarTypeVsProducedByGen->GetYaxis()->SetBinLabel(2, "Transport");
    }

    if (doprocessV0QA || doprocessV0MCQA) {

      // Event selection:
      histos.add("V0QA/hEventCentrality", "hEventCentrality", kTH1D, {axisConfig.axisCentrality});

      // Photon part:
      histos.add("V0QA/h3dPhotonMass", "h3dPhotonMass", kTH3D, {axisConfig.axisCentrality, axisConfig.axisPt, axisConfig.axisPhotonMass});
      histos.add("V0QA/h3dYPhotonMass", "h3dYPhotonMass", kTH3D, {axisConfig.axisRapidity, axisConfig.axisPt, axisConfig.axisPhotonMass});
      histos.add("V0QA/h3dYPhotonRadius", "h3dYPhotonRadius", kTH3D, {axisConfig.axisRapidity, axisConfig.axisPt, axisConfig.axisRadius});

      histos.add("V0QA/h3dTruePhotonMass", "h3dTruePhotonMass", kTH3D, {axisConfig.axisCentrality, axisConfig.axisPt, axisConfig.axisPhotonMass});
      histos.add("V0QA/h2dTrueSigma0PhotonMass", "h2dTrueSigma0PhotonMass", kTH2D, {axisConfig.axisPt, axisConfig.axisPhotonMass});
      histos.add("V0QA/h2dTrueKStarPhotonMass", "h2dTrueKStarPhotonMass", kTH2D, {axisConfig.axisPt, axisConfig.axisPhotonMass});

      // Lambda part:
      histos.add("V0QA/h3dLambdaMass", "h3dLambdaMass", kTH3D, {axisConfig.axisCentrality, axisConfig.axisPt, axisConfig.axisLambdaMass});
      histos.add("V0QA/h3dTrueLambdaMass", "h3dTrueLambdaMass", kTH3D, {axisConfig.axisCentrality, axisConfig.axisPt, axisConfig.axisLambdaMass});
      histos.add("V0QA/h3dYLambdaMass", "h3dYLambdaMass", kTH3D, {axisConfig.axisRapidity, axisConfig.axisPt, axisConfig.axisLambdaMass});
      histos.add("V0QA/h3dYRLambdaMass", "h3dYRLambdaMass", kTH3D, {axisConfig.axisRapidity, axisConfig.axisRadius, axisConfig.axisLambdaMass});

      histos.add("V0QA/h2dTrueSigma0LambdaMass", "h2dTrueSigma0LambdaMass", kTH2D, {axisConfig.axisPt, axisConfig.axisLambdaMass});

      // AntiLambda part:
      histos.add("V0QA/h3dALambdaMass", "h3dALambdaMass", kTH3D, {axisConfig.axisCentrality, axisConfig.axisPt, axisConfig.axisLambdaMass});
      histos.add("V0QA/h3dTrueALambdaMass", "h3dTrueALambdaMass", kTH3D, {axisConfig.axisCentrality, axisConfig.axisPt, axisConfig.axisLambdaMass});
      histos.add("V0QA/h3dYALambdaMass", "h3dYALambdaMass", kTH3D, {axisConfig.axisRapidity, axisConfig.axisPt, axisConfig.axisLambdaMass});
      histos.add("V0QA/h3dYRALambdaMass", "h3dYRALambdaMass", kTH3D, {axisConfig.axisRapidity, axisConfig.axisRadius, axisConfig.axisLambdaMass});

      histos.add("V0QA/h2dTrueASigma0ALambdaMass", "h2dTrueASigma0ALambdaMass", kTH2D, {axisConfig.axisPt, axisConfig.axisLambdaMass});

      // KShort part:
      histos.add("V0QA/h3dKShortMass", "h3dKShortMass", kTH3D, {axisConfig.axisCentrality, axisConfig.axisPt, axisConfig.axisK0SMass});
      histos.add("V0QA/h3dTrueKShortMass", "h3dTrueKShortMass", kTH3D, {axisConfig.axisCentrality, axisConfig.axisPt, axisConfig.axisK0SMass});
      histos.add("V0QA/h3dYKShortMass", "h3dYKShortMass", kTH3D, {axisConfig.axisRapidity, axisConfig.axisPt, axisConfig.axisK0SMass});
      histos.add("V0QA/h3dYRKShortMass", "h3dYRKShortMass", kTH3D, {axisConfig.axisRapidity, axisConfig.axisRadius, axisConfig.axisK0SMass});
      histos.add("V0QA/h2dTrueKStarKShortMass", "h2dTrueKStarKShortMass", kTH2D, {axisConfig.axisPt, axisConfig.axisK0SMass});
    }

    if (doprocessV0Generated) {

      histos.add("V0QA/hGenEvents", "hGenEvents", kTH2D, {{axisConfig.axisNch}, {2, -0.5f, +1.5f}});
      histos.get<TH2>(HIST("V0QA/hGenEvents"))->GetYaxis()->SetBinLabel(1, "All gen. events");
      histos.get<TH2>(HIST("V0QA/hGenEvents"))->GetYaxis()->SetBinLabel(2, "Gen. with at least 1 rec. events");
      histos.add("V0QA/hGenEventCentrality", "hGenEventCentrality", kTH1D, {{101, 0.0f, 101.0f}});

      histos.add("V0QA/hCentralityVsNcoll_beforeEvSel", "hCentralityVsNcoll_beforeEvSel", kTH2D, {axisConfig.axisCentrality, {50, -0.5f, 49.5f}});
      histos.add("V0QA/hCentralityVsNcoll_afterEvSel", "hCentralityVsNcoll_afterEvSel", kTH2D, {axisConfig.axisCentrality, {50, -0.5f, 49.5f}});

      histos.add("V0QA/hCentralityVsMultMC", "hCentralityVsMultMC", kTH2D, {{101, 0.0f, 101.0f}, axisConfig.axisNch});
      histos.add("V0QA/hEventPVzMC", "hEventPVzMC", kTH1D, {{100, -20.0f, +20.0f}});
      histos.add("V0QA/hCentralityVsPVzMC", "hCentralityVsPVzMC", kTH2D, {{101, 0.0f, 101.0f}, {100, -20.0f, +20.0f}});

      histos.add("V0QA/h2dGenPhoton", "h2dGenPhoton", kTH2D, {axisConfig.axisCentrality, axisConfig.axisPt});
      histos.add("V0QA/h2dGenLambda", "h2dGenLambda", kTH2D, {axisConfig.axisCentrality, axisConfig.axisPt});
      histos.add("V0QA/h2dGenAntiLambda", "h2dGenAntiLambda", kTH2D, {axisConfig.axisCentrality, axisConfig.axisPt});

      histos.add("V0QA/h2dGenPhotonVsMultMC_RecoedEvt", "h2dGenPhotonVsMultMC_RecoedEvt", kTH2D, {axisConfig.axisNch, axisConfig.axisPt});
      histos.add("V0QA/h2dGenLambdaVsMultMC_RecoedEvt", "h2dGenLambdaVsMultMC_RecoedEvt", kTH2D, {axisConfig.axisNch, axisConfig.axisPt});
      histos.add("V0QA/h2dGenAntiLambdaVsMultMC_RecoedEvt", "h2dGenAntiLambdaVsMultMC_RecoedEvt", kTH2D, {axisConfig.axisNch, axisConfig.axisPt});

      histos.add("V0QA/h2dGenPhotonVsMultMC", "h2dGenPhotonVsMultMC", kTH2D, {axisConfig.axisNch, axisConfig.axisPt});
      histos.add("V0QA/h2dGenLambdaVsMultMC", "h2dGenLambdaVsMultMC", kTH2D, {axisConfig.axisNch, axisConfig.axisPt});
      histos.add("V0QA/h2dGenAntiLambdaVsMultMC", "h2dGenAntiLambdaVsMultMC", kTH2D, {axisConfig.axisNch, axisConfig.axisPt});

      histos.add("V0QA/h2dGenKShort", "h2dGenKShort", kTH2D, {axisConfig.axisCentrality, axisConfig.axisPt});

      histos.add("V0QA/h2dGenKShortVsMultMC_RecoedEvt", "h2dGenKShortVsMultMC_RecoedEvt", kTH2D, {axisConfig.axisNch, axisConfig.axisPt});

      histos.add("V0QA/h2dGenKShortVsMultMC", "h2dGenKShortVsMultMC", kTH2D, {axisConfig.axisNch, axisConfig.axisPt});
    }

    fitter2Prongs.setPropagateToPCA(fitterConfiguration.propagateToPCA);
    fitter2Prongs.setMaxR(fitterConfiguration.maxR);
    fitter2Prongs.setMinParamChange(fitterConfiguration.minParamChange);
    fitter2Prongs.setMinRelChi2Change(fitterConfiguration.minRelChi2Change);
    fitter2Prongs.setMaxDZIni(fitterConfiguration.maxDZIni);
    fitter2Prongs.setMaxDXYIni(fitterConfiguration.maxDXYIni);
    fitter2Prongs.setMaxChi2(fitterConfiguration.maxChi2);
    fitter2Prongs.setUseAbsDCA(fitterConfiguration.useAbsDCA);
    fitter2Prongs.setWeightedFinalPCA(fitterConfiguration.useWeightedFinalPCA);

    fitter3Prongs.setPropagateToPCA(fitterConfiguration.propagateToPCA);
    fitter3Prongs.setMaxR(fitterConfiguration.maxR);
    fitter3Prongs.setMinParamChange(fitterConfiguration.minParamChange);
    fitter3Prongs.setMinRelChi2Change(fitterConfiguration.minRelChi2Change);
    fitter3Prongs.setMaxDZIni(fitterConfiguration.maxDZIni);
    fitter3Prongs.setMaxDXYIni(fitterConfiguration.maxDXYIni);
    fitter3Prongs.setMaxChi2(fitterConfiguration.maxChi2);
    fitter3Prongs.setUseAbsDCA(fitterConfiguration.useAbsDCA);
    fitter3Prongs.setWeightedFinalPCA(fitterConfiguration.useWeightedFinalPCA);

    fitter2Prongs.setMatCorrType(o2::base::Propagator::MatCorrType::USEMatCorrLUT);
    fitter3Prongs.setMatCorrType(o2::base::Propagator::MatCorrType::USEMatCorrLUT);

    // mag field has to be set later
    fitter2Prongs.setBz(-999.9f); // will NOT make sense if not changed
    fitter3Prongs.setBz(-999.9f); // will NOT make sense if not changed

    // inspect histogram sizes, please
    histos.print();
  }

  template <typename TCollision> // TCollision should be of the type: soa::Join<aod::StraCollisions, aod::StraCents, aod::StraEvSels, aod::StraStamps>::iterator or so
  void initCCDB(TCollision const& collision)
  {
    if (mRunNumber == collision.runNumber() || (ccdbConfigurations.useCustomRunNumber && mRunNumber == ccdbConfigurations.customRunNumber)) {
      return;
    }

    mRunNumber = ccdbConfigurations.useCustomRunNumber ? ccdbConfigurations.customRunNumber : collision.runNumber();

    ccdbLoader.initCCDB(standardCCDBLoaderConfigurables, ccdb, mRunNumber);

    auto magneticField = o2::base::Propagator::Instance()->getNominalBz();
    // Set magnetic field value once known
    fitter2Prongs.setBz(magneticField);
    fitter3Prongs.setBz(magneticField);
  }

  // ______________________________________________________
  // Struct to store V0Pair properties
  struct V0PairTopoInfo {
    std::array<float, 3> position{-999.f, -999.f, -999.f};
    float dcaPi0ToPV = 999.f;
    float daughterDCA = 999.f;
    float cosPA = -1.f;
    float pi0Mass = 999.f;
    float pi0Y = 999.f;

    int v01Index = 0; // index to de-reference V0Cores table
    int v02Index = 0; // index to de-reference V0Cores table
  };

  // ______________________________________________________
  // Struct to store V0Pair MC properties
  struct V0PairMCInfo {
    bool fIsV01CorrectlyAssign = false;
    bool fIsV02CorrectlyAssign = false;
    bool fIsV01Primary = false;
    bool fIsV02Primary = false;
    bool fV0PairProducedByGenerator = false;
    int V01PDGCodePos = 0;
    int V02PDGCodePos = 0;
    int V01PDGCodeNeg = 0;
    int V02PDGCodeNeg = 0;
    int V01PDGCode = 0;
    int V02PDGCode = 0;
    int V01PDGCodeMother = 0;
    int V02PDGCodeMother = 0;
    int V01PDGCodeGrandMother = 0;
    int V02PDGCodeGrandMother = 0;
    int V01GlobalIndexGrandMother = 0;
    int V02GlobalIndexGrandMother = 0;
    int V0PairPDGCode = 0;
    int V0PairPDGCodeMother = 0;
    int V0PairMCProcess = -1;
    int V0PairMCParticleID = -1;
    float V01MCpx = -999.f;
    float V01MCpy = -999.f;
    float V01MCpz = -999.f;
    float V02MCpx = -999.f;
    float V02MCpy = -999.f;
    float V02MCpz = -999.f;
    float V0PairMCRadius = -999.f;
    float EMCalClusterAmplitude = -999.f;
  };

  // ______________________________________________________
  // Struct to store V0Pair Generated properties
  struct V0PairGenInfo {
    bool IsPrimary = false;
    bool IsV0Lambda = false;
    bool IsV0AntiLambda = false;
    bool IsV0KShort = false;
    bool IsPi0 = false;
    bool IsSigma0 = false;
    bool IsAntiSigma0 = false;
    bool IsKStar = false;
    bool IsLambdaStar = false;
    bool IsAntiLambdaStar = false;
    bool IsXi0 = false;
    bool IsAntiXi0 = false;
    bool IsProducedByGenerator = false;
    bool IsSterile = false;
    int MCProcess = -1;
    int MCCollId = -1;
    int PDGCodeMother = 0;
    int NDaughters = -1;
    float MCPt = -999.f;
    float MCDau1Pt = -999.f;
    float MCDau2Pt = -999.f;
    float MCvx = 999.f;
    float MCvy = 999.f;
  };

  // ______________________________________________________
  // Struct to store V0Pair properties
  struct Xi0Info {
    std::array<float, 3> gamma1Momentum{999.f, 999.f, 999.f};
    std::array<float, 3> gamma2Momentum{999.f, 999.f, 999.f};
    std::array<float, 3> lambdaMomentum{999.f, 999.f, 999.f};
    std::array<float, 3> pi0Position{0., 0., 0.};
    std::array<float, 3> cascadePosition{0., 0., 0.};
    float xi0Mass = 999.f;
    float dcaPi0ToPV = 999.f;
    float pi0DaughterDCA = 999.f;
    float cascadeDaughterDCA = 999.f;
    float cascadeDCAxy = 999.f;
    float cascadeDCAz = 999.f;

    int collisionId = 0;
    int gamma1Index = 0; // index to de-reference V0Cores table
    int gamma2Index = 0; // index to de-reference V0Cores table
    int lambdaIndex = 0; // index to de-reference V0Cores table

    std::array<float, 21> covariance{0.};
  };

  struct Xi0MCInfo {
    int gamma1Index = 0; // index to de-reference V0MCCores table
    int gamma2Index = 0; // index to de-reference V0MCCores table
    int lambdaIndex = 0; // index to de-reference V0MCCores table

    // Basic kinematic info
    float gamma1MCpx = -999.f;
    float gamma1MCpy = -999.f;
    float gamma1MCpz = -999.f;
    float gamma2MCpx = -999.f;
    float gamma2MCpy = -999.f;
    float gamma2MCpz = -999.f;
    float lambdaMCpx = -999.f;
    float lambdaMCpy = -999.f;
    float lambdaMCpz = -999.f;

    // MC association info
    bool gamma1IsPhysicalPrimary = false;
    bool gamma2IsPhysicalPrimary = false;
    bool lambdaIsPhysicalPrimary = false;
    int gamma1PDGCodePos = 0;
    int gamma1PDGCodeNeg = 0;
    int gamma2PDGCodePos = 0;
    int gamma2PDGCodeNeg = 0;
    int lambdaPDGCodePos = 0;
    int lambdaPDGCodeNeg = 0;
    int gamma1PDGCode = 0;
    int gamma2PDGCode = 0;
    int lambdaPDGCode = 0;
    int gamma1PDGCodeMother = 0;
    int gamma2PDGCodeMother = 0;
    int lambdaPDGCodeMother = 0;

    int pi0PDGCode = 0;
    int pi0MCProcess = 0;
    bool pi0IsPhysicalPrimary = false;
    float pi0X = -999.f;
    float pi0Y = -999.f;
    float pi0Z = -999.f;

    int xi0PDGCode = 0;
    int xi0MCProcess = 0;
    bool xi0IsPhysicalPrimary = false;
    float xi0X = -999.f;
    float xi0Y = -999.f;
    float xi0Z = -999.f;

    int xi0PDGCodeMother = 0;
  };

  template <typename TV01, typename TV02>
  V0PairTopoInfo propagateV0PairToDCA(TV01 const& v01, TV02 const& v02)
  {
    V0PairTopoInfo info;

    // Positions
    ROOT::Math::XYZVector v01position(v01.x(), v01.y(), v01.z());
    ROOT::Math::XYZVector v02position(v02.x(), v02.y(), v02.z());

    // Momenta
    ROOT::Math::XYZVector v01momentum(v01.px(), v01.py(), v01.pz());
    ROOT::Math::XYZVector v02momentum(v02.px(), v02.py(), v02.pz());

    // Momenta (normalized)
    ROOT::Math::XYZVector v01momentumNorm(v01.px() / v01.p(), v01.py() / v01.p(), v01.pz() / v01.p());
    ROOT::Math::XYZVector v02momentumNorm(v02.px() / v02.p(), v02.py() / v02.p(), v02.pz() / v02.p());

    // DCADau calculation (using full momenta for precision)
    ROOT::Math::XYZVector posdiff = v02position - v01position;
    ROOT::Math::XYZVector cross = v01momentum.Cross(v02momentum);

    float d = 1.0f - TMath::Power(v01momentumNorm.Dot(v02momentumNorm), 2);
    float t = posdiff.Dot(v01momentumNorm - v01momentumNorm.Dot(v02momentumNorm) * v02momentumNorm) / d;
    float s = -posdiff.Dot(v02momentumNorm - v01momentumNorm.Dot(v02momentumNorm) * v01momentumNorm) / d;

    ROOT::Math::XYZVector pointOn1 = v01position + t * v01momentumNorm;
    ROOT::Math::XYZVector pointOn2 = v02position + s * v02momentumNorm;
    ROOT::Math::XYZVector PCA = 0.5 * (pointOn1 + pointOn2);

    // Calculate properties and fill struct
    info.daughterDCA = (cross.Mag2() > 0) ? std::abs(posdiff.Dot(cross)) / cross.R() : 999.f;
    info.cosPA = v01momentumNorm.Dot(v02momentumNorm);

    float Min_threshold = 1e-5f;                                    // Threshold to consider lines as parallel, can be tuned
    if (d < Min_threshold) {                                        // Parallel or nearly parallel lines
      info.position[0] = info.position[1] = info.position[2] = 0.f; // should we use another dummy value? Perhaps 999.f?
      return info;
    }

    info.position[0] = PCA.X();
    info.position[1] = PCA.Y();
    info.position[2] = PCA.Z();

    return info;
  }

  template <typename TV01, typename TV02, typename TCollision, typename TMCParticles>
  V0PairMCInfo getV0PairMCInfo(TV01 const& v01, TV02 const& v02, TCollision const& collision, TMCParticles const& mcparticles)
  {
    V0PairMCInfo MCinfo;

    if (!v01.has_v0MCCore() || !v02.has_v0MCCore()) {
      histos.fill(HIST("MCQA/hNoV0MCCores"), 1);
      return MCinfo;
    }

    auto v01MC = v01.template v0MCCore_as<soa::Join<aod::V0MCCores, aod::V0MCCollRefs>>();
    auto v02MC = v02.template v0MCCore_as<soa::Join<aod::V0MCCores, aod::V0MCCollRefs>>();

    // Sanity check: Is V0Pair <-> Mother assignment correct?
    int expectedPairPDG = doLambdaStar ? 3124 : PDG_t::kSigma0;
    bool fIsSigma0 = false;
    if ((v01MC.pdgCode() == PDG_t::kGamma) && (v01MC.pdgCodeMother() == expectedPairPDG) && (v02MC.pdgCode() == PDG_t::kLambda0) && (v02MC.pdgCodeMother() == expectedPairPDG) && (v01.motherMCPartId() == v02.motherMCPartId()))
      fIsSigma0 = true;

    bool fIsKStar = false;
    if ((v01MC.pdgCode() == PDG_t::kGamma) && (v01MC.pdgCodeMother() == o2::constants::physics::Pdg::kK0Star892) && (v02MC.pdgCode() == PDG_t::kK0Short) && (v02MC.pdgCodeMother() == o2::constants::physics::Pdg::kK0Star892) && (v01.motherMCPartId() == v02.motherMCPartId()))
      fIsKStar = true;

    // Check collision assignment
    if (collision.has_straMCCollision()) {
      auto MCCollision = collision.template straMCCollision_as<soa::Join<aod::StraMCCollisions, aod::StraMCCollMults>>();
      MCinfo.fIsV01CorrectlyAssign = (v01MC.straMCCollisionId() == MCCollision.globalIndex());
      MCinfo.fIsV02CorrectlyAssign = (v02MC.straMCCollisionId() == MCCollision.globalIndex());
    }

    // Basic kinematic info
    MCinfo.V01MCpx = v01MC.pxMC();
    MCinfo.V01MCpy = v01MC.pyMC();
    MCinfo.V01MCpz = v01MC.pzMC();
    MCinfo.V02MCpx = v02MC.pxMC();
    MCinfo.V02MCpy = v02MC.pyMC();
    MCinfo.V02MCpz = v02MC.pzMC();

    // MC association info
    MCinfo.fIsV01Primary = v01MC.isPhysicalPrimary();
    MCinfo.fIsV02Primary = v02MC.isPhysicalPrimary();
    MCinfo.V01PDGCodePos = v01MC.pdgCodePositive();
    MCinfo.V01PDGCodeNeg = v01MC.pdgCodeNegative();
    MCinfo.V02PDGCodePos = v02MC.pdgCodePositive();
    MCinfo.V02PDGCodeNeg = v02MC.pdgCodeNegative();
    MCinfo.V01PDGCode = v01MC.pdgCode();
    MCinfo.V02PDGCode = v02MC.pdgCode();
    MCinfo.V01PDGCodeMother = v01MC.pdgCodeMother();
    MCinfo.V02PDGCodeMother = v02MC.pdgCodeMother();

    // Get corresponding entries in MCParticles table
    auto MCParticle_v01 = mcparticles.rawIteratorAt(v01MC.particleIdMC());
    auto MCParticle_v02 = mcparticles.rawIteratorAt(v02MC.particleIdMC());

    // Get MC Mothers
    auto const& MCMothersList_v01 = MCParticle_v01.template mothers_as<aod::McParticles>();
    auto const& MCMothersList_v02 = MCParticle_v02.template mothers_as<aod::McParticles>();

    if (!MCMothersList_v01.empty() && !MCMothersList_v02.empty()) { // Are there mothers?
      auto const& MCMother_v01 = MCMothersList_v01.front();         // First mother
      auto const& MCMother_v02 = MCMothersList_v02.front();         // First mother

      // Add the grandmothers
      auto const& GrandMothersList_v01 = MCMother_v01.template mothers_as<aod::McParticles>();
      if (!GrandMothersList_v01.empty()) {
        MCinfo.V01PDGCodeGrandMother = GrandMothersList_v01.front().pdgCode();
        MCinfo.V01GlobalIndexGrandMother = GrandMothersList_v01.front().globalIndex();
      }

      auto const& GrandMothersList_v02 = MCMother_v02.template mothers_as<aod::McParticles>();
      if (!GrandMothersList_v02.empty()) {
        MCinfo.V02PDGCodeGrandMother = GrandMothersList_v02.front().pdgCode();
        MCinfo.V02GlobalIndexGrandMother = GrandMothersList_v02.front().globalIndex();
      }

      // check grandmothers and fill histograms
      int kShortMotherCode = 0;
      int photonMotherCode = 0;
      if ((std::abs(MCParticle_v01.pdgCode()) == PDG_t::kGamma) && (std::abs(MCParticle_v02.pdgCode()) == PDG_t::kK0Short) && (!fIsKStar)) {

        kShortMotherCode = MCMother_v02.pdgCode();

        // If the KShort mother is a (anti)Kaon, use the grandmother instead
        if (std::abs(kShortMotherCode) == PDG_t::kK0) {
          auto const& kShortGrandMothers = MCMother_v02.template mothers_as<aod::McParticles>();
          if (!kShortGrandMothers.empty()) {
            kShortMotherCode = kShortGrandMothers.front().pdgCode();
          }
        }

        photonMotherCode = MCMother_v01.pdgCode();
        // If the photon mother is a pi0, climb to grandmother
        if (std::abs(photonMotherCode) == PDG_t::kPi0) {
          auto const& photonGrandMothers = MCMother_v01.template mothers_as<aod::McParticles>();
          if (!photonGrandMothers.empty()) {
            photonMotherCode = photonGrandMothers.front().pdgCode();
          }
        }

        histos.fill(HIST("MCQA/h2dTrueDaughtersMatrix"), kShortMotherCode, photonMotherCode);
      }

      if (MCMother_v01.globalIndex() == MCMother_v02.globalIndex()) { // Is it the same mother?

        MCinfo.fV0PairProducedByGenerator = MCMother_v01.producedByGenerator();
        MCinfo.V0PairPDGCode = MCMother_v01.pdgCode();
        MCinfo.V0PairMCProcess = MCMother_v01.getProcess();
        MCinfo.V0PairMCParticleID = MCMother_v01.globalIndex();
        MCinfo.V0PairMCRadius = std::hypot(MCMother_v01.vx(), MCMother_v01.vy()); // production position radius

        auto const& v0pairmothers = MCMother_v01.template mothers_as<aod::McParticles>(); // Get mothers
        if (!v0pairmothers.empty()) {
          auto& v0PairMother = v0pairmothers.front(); // V0Pair mother, V0s grandmother
          MCinfo.V0PairPDGCodeMother = v0PairMother.pdgCode();
        }

        // MC QA histograms
        // Parenthood check for sigma0-like candidate
        if (MCParticle_v01.pdgCode() == PDG_t::kGamma && TMath::Abs(MCParticle_v02.pdgCode()) == PDG_t::kLambda0) {
          for (const auto& mother1 : MCMothersList_v01) { // Photon mothers
            histos.fill(HIST("MCQA/h2dPhotonNMothersVsPDG"), MCMothersList_v01.size(), mother1.pdgCode());
            histos.fill(HIST("MCQA/h2dPhotonNMothersVsMCProcess"), MCMothersList_v01.size(), mother1.getProcess());

            for (const auto& mother2 : MCMothersList_v02) {         // Lambda mothers
              if (mother1.globalIndex() == mother2.globalIndex()) { // Match found: same physical mother

                if (mother1.globalIndex() == MCMother_v01.globalIndex()) {
                  histos.fill(HIST("MCQA/hPhotonMotherSize"), MCMothersList_v01.size());
                  histos.fill(HIST("MCQA/hPhotonMCProcess"), MCParticle_v01.getProcess());
                  histos.fill(HIST("MCQA/hPhotonMotherMCProcess"), mother1.getProcess());
                }

                if (mother2.globalIndex() == MCMother_v02.globalIndex()) {
                  histos.fill(HIST("MCQA/hLambdaMotherSize"), MCMothersList_v02.size());
                  histos.fill(HIST("MCQA/hLambdaMCProcess"), MCParticle_v02.getProcess());
                  histos.fill(HIST("MCQA/hLambdaMotherMCProcess"), mother2.getProcess());
                }
              }
            }
          }
        }

        // Parenthood check for kstar-like candidate
        if (MCParticle_v01.pdgCode() == PDG_t::kGamma && TMath::Abs(MCParticle_v02.pdgCode()) == PDG_t::kK0Short) {
          for (const auto& mother1 : MCMothersList_v01) { // Photon mothers
            histos.fill(HIST("MCQA/h2dPhoton_KShortNMothersVsPDG"), MCMothersList_v01.size(), mother1.pdgCode());
            histos.fill(HIST("MCQA/h2dPhoton_KShortNMothersVsMCProcess"), MCMothersList_v01.size(), mother1.getProcess());

            for (const auto& mother2 : MCMothersList_v02) {         // Lambda mothers
              if (mother1.globalIndex() == mother2.globalIndex()) { // Match found: same physical mother

                if (mother1.globalIndex() == MCMother_v01.globalIndex()) {
                  histos.fill(HIST("MCQA/hPhoton_KShortMotherSize"), MCMothersList_v01.size());
                  histos.fill(HIST("MCQA/hPhoton_KShortMCProcess"), MCParticle_v01.getProcess());
                  histos.fill(HIST("MCQA/hPhoton_KShortMotherMCProcess"), mother1.getProcess());
                }

                if (mother2.globalIndex() == MCMother_v02.globalIndex()) {
                  histos.fill(HIST("MCQA/hKShortMotherSize"), MCMothersList_v02.size());
                  histos.fill(HIST("MCQA/hKShortMCProcess"), MCParticle_v02.getProcess());
                  histos.fill(HIST("MCQA/hKShortMotherMCProcess"), mother2.getProcess());
                }
              }
            }
          }
        }
        // Check association correctness
        if (fIsSigma0 && (MCinfo.V0PairPDGCode == expectedPairPDG))
          histos.fill(HIST("MCQA/hSigma0MCCheck"), 1); // match
        if (fIsSigma0 && !(MCinfo.V0PairPDGCode == expectedPairPDG))
          histos.fill(HIST("MCQA/hSigma0MCCheck"), 2); // mismatch
        if (!fIsSigma0 && (MCinfo.V0PairPDGCode == expectedPairPDG))
          histos.fill(HIST("MCQA/hSigma0MCCheck"), 3); // mismatch

        // Check association correctness
        if (fIsKStar && (MCinfo.V0PairPDGCode == o2::constants::physics::Pdg::kK0Star892))
          histos.fill(HIST("MCQA/hKStarMCCheck"), 1); // match
        if (fIsKStar && !(MCinfo.V0PairPDGCode == o2::constants::physics::Pdg::kK0Star892))
          histos.fill(HIST("MCQA/hKStarMCCheck"), 2); // mismatch
        if (!fIsKStar && (MCinfo.V0PairPDGCode == o2::constants::physics::Pdg::kK0Star892))
          histos.fill(HIST("MCQA/hKStarMCCheck"), 3); // mismatch
      }
    }

    return MCinfo;
  }

  template <typename TEMCalCls, typename TV0, typename TCollision, typename TMCParticles>
  V0PairMCInfo getClusterV0PairMCInfo(TEMCalCls const& cluster,
                                      TV0 const& v0,
                                      TCollision const& collision,
                                      TMCParticles const& mcparticles)
  {
    // Output container
    V0PairMCInfo MCinfo;

    // ============================================================
    // 1) --- V0 (Lambda/AntiLambda) MC information ---
    // ============================================================

    // Check if V0 has MC information
    if (!v0.has_v0MCCore()) {
      return MCinfo;
    }

    auto v0MC = v0.template v0MCCore_as<soa::Join<aod::V0MCCores, aod::V0MCCollRefs>>();
    auto mcLambda = mcparticles.rawIteratorAt(v0MC.particleIdMC());

    // Save basic Lambda MC info (always saved, independent of matching)
    MCinfo.V02MCpx = v0MC.pxMC();
    MCinfo.V02MCpy = v0MC.pyMC();
    MCinfo.V02MCpz = v0MC.pzMC();
    MCinfo.fIsV02Primary = v0MC.isPhysicalPrimary();
    MCinfo.V02PDGCode = v0MC.pdgCode();
    MCinfo.V02PDGCodeMother = v0MC.pdgCodeMother();
    MCinfo.V02PDGCodePos = v0MC.pdgCodePositive();
    MCinfo.V02PDGCodeNeg = v0MC.pdgCodeNegative();

    // Check correct MC collision assignment (if available)
    if (collision.has_straMCCollision()) {
      auto MCCollision = collision.template straMCCollision_as<
        soa::Join<aod::StraMCCollisions, aod::StraMCCollMults>>();
      MCinfo.fIsV02CorrectlyAssign = (v0MC.straMCCollisionId() == MCCollision.globalIndex());
    }

    // Retrieve Lambda mothers
    auto const& lambdaMothers = mcLambda.template mothers_as<aod::McParticles>();
    if (lambdaMothers.empty()) {
      // No ancestry -> cannot match to any parent
      return MCinfo;
    }

    // Assumption: first mother is the physical one
    auto const& lambdaMother = lambdaMothers.front();
    int lambdaMotherIndex = lambdaMother.globalIndex();

    // ============================================================
    // 2) --- EMCal cluster: loop over MC contributors ---
    // ============================================================

    int matchedPhotonId = -1;    // MC photon candidate
    int matchedMotherIndex = -1; // Common Sigma0 candidate

    // Fallback: sum of all contributor momenta (useful for resolution studies, perhaps?)
    float sumPx = 0.f, sumPy = 0.f, sumPz = 0.f;

    // Loop over all MC contributors to the cluster
    for (size_t i = 0; i < cluster.mcParticleIds().size(); i++) {

      int mcId = cluster.mcParticleIds()[i];
      auto mcPart = mcparticles.rawIteratorAt(mcId);

      // Accumulate total momentum (fallback strategy)
      sumPx += mcPart.px();
      sumPy += mcPart.py();
      sumPz += mcPart.pz();

      // ------------------------------------------------------------
      // Check 1:
      // Does this contributor come from a Sigma0/AntiSigma0 somewhere in its ancestry?
      // ------------------------------------------------------------
      int daughterId = aod::pwgem::photonmeson::utils::mcutil::FindMotherInChain(mcPart, mcparticles, std::vector<int>{PDG_t::kSigma0, PDG_t::kSigma0Bar});

      if (daughterId < 0)
        continue; // Not from Sigma0 -> try next contributor

      auto mcPhoton = mcparticles.rawIteratorAt(daughterId);

      // Require true photon, please
      if (mcPhoton.pdgCode() != PDG_t::kGamma)
        continue;

      // Get Sigma0 index from photon mother
      auto const& photonMothers = mcPhoton.template mothers_as<aod::McParticles>();
      if (photonMothers.empty()) // No mothers? Weird
        continue;

      // Assumption: first mother is the physical one
      auto const& photonMother = photonMothers.front();
      int photonMotherIndex = photonMother.globalIndex();

      // ------------------------------------------------------------
      // Check 2:
      // Does this photon share the same mother as the Lambda?
      // ------------------------------------------------------------
      if (photonMotherIndex == lambdaMotherIndex) {
        matchedPhotonId = daughterId;
        matchedMotherIndex = photonMotherIndex;
        MCinfo.EMCalClusterAmplitude = cluster.amplitudeA()[i];
        break; // SUCCESS -> stop loop
      }
    }

    // ============================================================
    // 3) --- SUCCESS: true Lambda–photon pair from same Sigma0 ---
    // ============================================================

    if (matchedPhotonId >= 0 && matchedMotherIndex >= 0) {

      auto mcPhoton = mcparticles.rawIteratorAt(matchedPhotonId);
      auto mcSigma = mcparticles.rawIteratorAt(matchedMotherIndex);

      // --- Pair (Sigma0) information
      MCinfo.fV0PairProducedByGenerator = mcSigma.producedByGenerator();
      MCinfo.V0PairPDGCode = mcSigma.pdgCode();
      MCinfo.V0PairMCProcess = mcSigma.getProcess();
      MCinfo.V0PairMCParticleID = mcSigma.globalIndex();
      MCinfo.V0PairMCRadius = std::hypot(mcSigma.vx(), mcSigma.vy());

      // Sigma0 mother (optional)
      auto const& sigmaMothers = mcSigma.template mothers_as<aod::McParticles>();
      if (!sigmaMothers.empty()) {
        MCinfo.V0PairPDGCodeMother = sigmaMothers.front().pdgCode();
      }

      // --- Photon MC info
      MCinfo.V01MCpx = mcPhoton.px();
      MCinfo.V01MCpy = mcPhoton.py();
      MCinfo.V01MCpz = mcPhoton.pz();
      MCinfo.fIsV01Primary = mcPhoton.isPhysicalPrimary();
      MCinfo.V01PDGCode = mcPhoton.pdgCode();

      if (!mcPhoton.mothersIds().empty()) {
        auto mcMother = mcparticles.rawIteratorAt(mcPhoton.mothersIds()[0]);
        MCinfo.V01PDGCodeMother = mcMother.pdgCode();
      }

      return MCinfo;
    }

    // ============================================================
    // 4) --- FAILURE: no true matching photon found ---
    // ============================================================

    // Strategy:
    // - Keep Lambda MC info (already filled)
    // - For cluster:
    //   use summed momentum of contributors (proxy for cluster truth)
    // - Leave PDG / primary flags as default (dummy)

    MCinfo.V01MCpx = sumPx;
    MCinfo.V01MCpy = sumPy;
    MCinfo.V01MCpz = sumPz;

    return MCinfo;
  }

  template <typename TV0, typename TMCParticles>
  Xi0MCInfo getXi0MCInfo(TV0 const& gamma1, TV0 const& gamma2, TV0 const& lambda, TMCParticles const& mcparticles)
  {
    Xi0MCInfo MCinfo;

    if (!gamma1.has_v0MCCore() || !gamma2.has_v0MCCore() || !lambda.has_v0MCCore()) {
      return MCinfo;
    }

    auto gamma1MC = gamma1.template v0MCCore_as<soa::Join<aod::V0MCCores, aod::V0MCCollRefs>>();
    auto gamma2MC = gamma2.template v0MCCore_as<soa::Join<aod::V0MCCores, aod::V0MCCollRefs>>();
    auto lambdaMC = lambda.template v0MCCore_as<soa::Join<aod::V0MCCores, aod::V0MCCollRefs>>();

    // Basic kinematic info
    MCinfo.gamma1MCpx = gamma1MC.pxMC();
    MCinfo.gamma1MCpy = gamma1MC.pyMC();
    MCinfo.gamma1MCpz = gamma1MC.pzMC();
    MCinfo.gamma2MCpx = gamma2MC.pxMC();
    MCinfo.gamma2MCpy = gamma2MC.pyMC();
    MCinfo.gamma2MCpz = gamma2MC.pzMC();
    MCinfo.lambdaMCpx = lambdaMC.pxMC();
    MCinfo.lambdaMCpy = lambdaMC.pyMC();
    MCinfo.lambdaMCpz = lambdaMC.pzMC();

    // MC association info
    MCinfo.gamma1Index = gamma1MC.globalIndex();
    MCinfo.gamma2Index = gamma2MC.globalIndex();
    MCinfo.lambdaIndex = lambdaMC.globalIndex();
    MCinfo.gamma1IsPhysicalPrimary = gamma1MC.isPhysicalPrimary();
    MCinfo.gamma2IsPhysicalPrimary = gamma2MC.isPhysicalPrimary();
    MCinfo.lambdaIsPhysicalPrimary = lambdaMC.isPhysicalPrimary();
    MCinfo.gamma1PDGCodePos = gamma1MC.pdgCodePositive();
    MCinfo.gamma1PDGCodeNeg = gamma1MC.pdgCodeNegative();
    MCinfo.gamma2PDGCodePos = gamma2MC.pdgCodePositive();
    MCinfo.gamma2PDGCodeNeg = gamma2MC.pdgCodeNegative();
    MCinfo.lambdaPDGCodePos = lambdaMC.pdgCodePositive();
    MCinfo.lambdaPDGCodeNeg = lambdaMC.pdgCodeNegative();
    MCinfo.gamma1PDGCode = gamma1MC.pdgCode();
    MCinfo.gamma2PDGCode = gamma2MC.pdgCode();
    MCinfo.lambdaPDGCode = lambdaMC.pdgCode();

    // Get corresponding entries in MCParticles table
    auto MCParticle_gamma1 = mcparticles.rawIteratorAt(gamma1MC.particleIdMC());
    auto MCParticle_gamma2 = mcparticles.rawIteratorAt(gamma2MC.particleIdMC());
    auto MCParticle_lambda = mcparticles.rawIteratorAt(lambdaMC.particleIdMC());

    if ((std::abs(MCParticle_gamma1.pdgCode()) == PDG_t::kGamma) &&
        (std::abs(MCParticle_gamma2.pdgCode()) == PDG_t::kGamma) &&
        (std::abs(MCParticle_lambda.pdgCode()) == PDG_t::kLambda0)) {

      // Get MC Mothers
      auto const& MCMothersList_gamma1 = MCParticle_gamma1.template mothers_as<aod::McParticles>();
      auto const& MCMothersList_gamma2 = MCParticle_gamma2.template mothers_as<aod::McParticles>();
      auto const& MCMothersList_lambda = MCParticle_lambda.template mothers_as<aod::McParticles>();

      if (!MCMothersList_gamma1.empty() && !MCMothersList_gamma2.empty() && !MCMothersList_lambda.empty()) { // Are there mothers?
        auto const& MCMother_gamma1 = MCMothersList_gamma1.front();                                          // First mother
        auto const& MCMother_gamma2 = MCMothersList_gamma2.front();                                          // First mother
        auto const& MCMother_lambda = MCMothersList_lambda.front();                                          // First mother

        MCinfo.gamma1PDGCodeMother = MCMother_gamma1.pdgCode();
        MCinfo.gamma2PDGCodeMother = MCMother_gamma2.pdgCode();
        MCinfo.lambdaPDGCodeMother = MCMother_lambda.pdgCode();

        if (MCMother_gamma1.globalIndex() == MCMother_gamma2.globalIndex() && std::abs(MCinfo.gamma2PDGCodeMother) == PDG_t::kPi0) { // check that gamma1 and gamma2 have the same pi0 mother

          MCinfo.pi0PDGCode = MCMother_gamma1.pdgCode();
          MCinfo.pi0MCProcess = MCMother_gamma1.getProcess();
          MCinfo.pi0IsPhysicalPrimary = MCMother_gamma1.isPhysicalPrimary();
          MCinfo.pi0X = MCMother_gamma1.vx();
          MCinfo.pi0Y = MCMother_gamma1.vy();
          MCinfo.pi0Z = MCMother_gamma1.vz();

          auto const& MCMothersList_pi0 = MCMother_gamma1.template mothers_as<aod::McParticles>(); // get pi0 mother list
          if (!MCMothersList_pi0.empty()) {                                                        // Are there mothers?
            auto const& MCMother_pi0 = MCMothersList_pi0.front();                                  // get pi0 mother

            if (MCMother_pi0.globalIndex() == MCMother_lambda.globalIndex()) { // check that lambda and pi0 have the same mother.
              MCinfo.xi0PDGCode = MCMother_pi0.pdgCode();
              MCinfo.xi0MCProcess = MCMother_pi0.getProcess();
              MCinfo.xi0IsPhysicalPrimary = MCMother_pi0.isPhysicalPrimary();
              MCinfo.xi0X = MCMother_pi0.vx();
              MCinfo.xi0Y = MCMother_pi0.vy();
              MCinfo.xi0Z = MCMother_pi0.vz();

              auto const& v0pairmothers = MCMother_pi0.template mothers_as<aod::McParticles>(); // Get mothers
              if (!v0pairmothers.empty()) {
                auto& v0PairMother = v0pairmothers.front(); // V0Pair mother, V0s grandmother
                MCinfo.xi0PDGCodeMother = v0PairMother.pdgCode();
              }
            }
          }
        }
      }
    }

    return MCinfo;
  }

  // ______________________________________________________
  // Check whether the collision passes our collision selections
  // Should work with collisions, mccollisions, stracollisions and stramccollisions tables!
  template <typename TCollision>
  bool IsEventAccepted(TCollision const& collision, bool fillHists)
  {
    if (fillHists)
      histos.fill(HIST("hEventSelection"), 0. /* all collisions */);
    if (eventSelections.requireSel8 && !collision.sel8()) {
      return false;
    }
    if (fillHists)
      histos.fill(HIST("hEventSelection"), 1 /* sel8 collisions */);
    if (eventSelections.requireTriggerTVX && !collision.selection_bit(aod::evsel::kIsTriggerTVX)) {
      return false;
    }
    if (fillHists)
      histos.fill(HIST("hEventSelection"), 2 /* FT0 vertex (acceptable FT0C-FT0A time difference) collisions */);
    if (eventSelections.rejectITSROFBorder && !collision.selection_bit(o2::aod::evsel::kNoITSROFrameBorder)) {
      return false;
    }
    if (fillHists)
      histos.fill(HIST("hEventSelection"), 3 /* Not at ITS ROF border */);
    if (eventSelections.rejectTFBorder && !collision.selection_bit(o2::aod::evsel::kNoTimeFrameBorder)) {
      return false;
    }
    if (fillHists)
      histos.fill(HIST("hEventSelection"), 4 /* Not at TF border */);
    if (std::abs(collision.posZ()) > eventSelections.maxZVtxPosition) {
      return false;
    }
    if (fillHists)
      histos.fill(HIST("hEventSelection"), 5 /* vertex-Z selected */);
    if (eventSelections.requireIsVertexITSTPC && !collision.selection_bit(o2::aod::evsel::kIsVertexITSTPC)) {
      return false;
    }
    if (fillHists)
      histos.fill(HIST("hEventSelection"), 6 /* Contains at least one ITS-TPC track */);
    if (eventSelections.requireIsGoodZvtxFT0VsPV && !collision.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV)) {
      return false;
    }
    if (fillHists)
      histos.fill(HIST("hEventSelection"), 7 /* PV position consistency check */);
    if (eventSelections.requireIsVertexTOFmatched && !collision.selection_bit(o2::aod::evsel::kIsVertexTOFmatched)) {
      return false;
    }
    if (fillHists)
      histos.fill(HIST("hEventSelection"), 8 /* PV with at least one contributor matched with TOF */);
    if (eventSelections.requireIsVertexTRDmatched && !collision.selection_bit(o2::aod::evsel::kIsVertexTRDmatched)) {
      return false;
    }
    if (fillHists)
      histos.fill(HIST("hEventSelection"), 9 /* PV with at least one contributor matched with TRD */);
    if (eventSelections.rejectSameBunchPileup && !collision.selection_bit(o2::aod::evsel::kNoSameBunchPileup)) {
      return false;
    }
    if (fillHists)
      histos.fill(HIST("hEventSelection"), 10 /* Not at same bunch pile-up */);
    if (eventSelections.requireNoCollInTimeRangeStd && !collision.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStandard)) {
      return false;
    }
    if (fillHists)
      histos.fill(HIST("hEventSelection"), 11 /* No other collision within +/- 2 microseconds or mult above a certain threshold in -4 - -2 microseconds*/);
    if (eventSelections.requireNoCollInTimeRangeStrict && !collision.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStrict)) {
      return false;
    }
    if (fillHists)
      histos.fill(HIST("hEventSelection"), 12 /* No other collision within +/- 10 microseconds */);
    if (eventSelections.requireNoCollInTimeRangeNarrow && !collision.selection_bit(o2::aod::evsel::kNoCollInTimeRangeNarrow)) {
      return false;
    }
    if (fillHists)
      histos.fill(HIST("hEventSelection"), 13 /* No other collision within +/- 2 microseconds */);
    if (eventSelections.requireNoCollInROFStd && !collision.selection_bit(o2::aod::evsel::kNoCollInRofStandard)) {
      return false;
    }
    if (fillHists)
      histos.fill(HIST("hEventSelection"), 14 /* No other collision within the same ITS ROF with mult. above a certain threshold */);
    if (eventSelections.requireNoCollInROFStrict && !collision.selection_bit(o2::aod::evsel::kNoCollInRofStrict)) {
      return false;
    }
    if (fillHists)
      histos.fill(HIST("hEventSelection"), 15 /* No other collision within the same ITS ROF */);
    if (doPPAnalysis) { // we are in pp
      if (eventSelections.requireINEL0 && collision.multNTracksPVeta1() < 1) {
        return false;
      }
      if (fillHists)
        histos.fill(HIST("hEventSelection"), 16 /* INEL > 0 */);
      if (eventSelections.requireINEL1 && collision.multNTracksPVeta1() < 2) {
        return false;
      }
      if (fillHists)
        histos.fill(HIST("hEventSelection"), 17 /* INEL > 1 */);
    } else { // we are in Pb-Pb
      float collisionOccupancy = eventSelections.useFT0CbasedOccupancy ? collision.ft0cOccupancyInTimeRange() : collision.trackOccupancyInTimeRange();
      if (eventSelections.minOccupancy >= 0 && collisionOccupancy < eventSelections.minOccupancy) {
        return false;
      }
      if (fillHists)
        histos.fill(HIST("hEventSelection"), 16 /* Below min occupancy */);
      if (eventSelections.maxOccupancy >= 0 && collisionOccupancy > eventSelections.maxOccupancy) {
        return false;
      }
      if (fillHists)
        histos.fill(HIST("hEventSelection"), 17 /* Above max occupancy */);
    }

    // Fetch interaction rate only if required (in order to limit ccdb calls)
    float interactionRate = (fGetIR) ? rateFetcher.fetch(ccdb.service, collision.timestamp(), collision.runNumber(), irSource, fIRCrashOnNull) * 1.e-3 : -1;
    float centrality = doPPAnalysis ? collision.centFT0M() : collision.centFT0C();

    if (fGetIR) {
      if (interactionRate < 0)
        histos.get<TH1>(HIST("GeneralQA/hRunNumberNegativeIR"))->Fill(Form("%d", collision.runNumber()), 1); // This lists all run numbers without IR info!

      histos.fill(HIST("GeneralQA/hInteractionRate"), interactionRate);
      histos.fill(HIST("GeneralQA/hCentralityVsInteractionRate"), centrality, interactionRate);
    }

    if (eventSelections.minIR >= 0 && interactionRate < eventSelections.minIR) {
      return false;
    }
    if (fillHists)
      histos.fill(HIST("hEventSelection"), 18 /* Below min IR */);

    if (eventSelections.maxIR >= 0 && interactionRate > eventSelections.maxIR) {
      return false;
    }
    if (fillHists) {
      histos.fill(HIST("hEventSelection"), 19 /* Above max IR */);
      // Fill centrality histogram after event selection
      histos.fill(HIST("hEventCentrality"), centrality);
    }
    return true;
  }

  // ______________________________________________________
  // Simulated processing
  // Return the list of indices to the recoed collision associated to a given MC collision.
  template <typename TMCollisions, typename TCollisions>
  std::vector<int> getListOfRecoCollIndices(TMCollisions const& mcCollisions, TCollisions const& collisions)
  {
    std::vector<int> listBestCollisionIdx(mcCollisions.size());

    // Custom grouping
    std::vector<std::vector<int>> groupedCollisions(mcCollisions.size());

    for (const auto& coll : collisions) {
      groupedCollisions[coll.straMCCollisionId()].push_back(coll.globalIndex());
    }

    for (auto const& mcCollision : mcCollisions) {
      int biggestNContribs = -1;
      int bestCollisionIndex = -1;
      for (size_t i = 0; i < groupedCollisions[mcCollision.globalIndex()].size(); i++) {
        // consider event selections in the recoed <-> gen collision association, for the denominator (or numerator) of the efficiency (or signal loss)?
        auto collision = collisions.rawIteratorAt(groupedCollisions[mcCollision.globalIndex()][i]);

        if (eventSelections.useEvtSelInDenomEff && eventSelections.fUseEventSelection) {
          if (!IsEventAccepted(collision, false))
            continue;
        }
        // Find the collision with the biggest nbr of PV contributors
        // Follows what was done here: https://github.com/AliceO2Group/O2Physics/blob/master/Common/TableProducer/mcCollsExtra.cxx#L93
        if (biggestNContribs < collision.multPVTotalContributors()) {
          biggestNContribs = collision.multPVTotalContributors();
          bestCollisionIndex = collision.globalIndex();
        }
      }
      listBestCollisionIdx[mcCollision.globalIndex()] = bestCollisionIndex;
    }
    return listBestCollisionIdx;
  }

  // ______________________________________________________
  // Simulated processing
  // Fill generated event information (for event loss/splitting estimation)
  template <typename TMCCollisions, typename TCollisions>
  void fillGeneratedEventProperties(TMCCollisions const& mcCollisions, TCollisions const& collisions)
  {
    std::vector<int> listBestCollisionIdx(mcCollisions.size());

    // Custom grouping
    std::vector<std::vector<int>> groupedCollisions(mcCollisions.size());

    for (const auto& coll : collisions) {
      groupedCollisions[coll.straMCCollisionId()].push_back(coll.globalIndex());
    }

    for (auto const& mcCollision : mcCollisions) {
      // Apply selections on MC collisions
      if (eventSelections.applyZVtxSelOnMCPV && std::abs(mcCollision.posZ()) > eventSelections.maxZVtxPosition) {
        continue;
      }
      if (doPPAnalysis) { // we are in pp
        if (eventSelections.requireINEL0 && mcCollision.multMCNParticlesEta10() < 1) {
          continue;
        }

        if (eventSelections.requireINEL1 && mcCollision.multMCNParticlesEta10() < 2) {
          continue;
        }
      }

      histos.fill(HIST("V0QA/hGenEvents"), mcCollision.multMCNParticlesEta05(), 0 /* all gen. events*/);

      // Check if there is at least one of the reconstructed collisions associated to this MC collision
      // If so, we consider it
      bool atLeastOne = false;
      int biggestNContribs = -1;
      float centrality = 100.5f;
      int nCollisions = 0;
      for (size_t i = 0; i < groupedCollisions[mcCollision.globalIndex()].size(); i++) {
        auto collision = collisions.rawIteratorAt(groupedCollisions[mcCollision.globalIndex()][i]);

        if (eventSelections.fUseEventSelection) {
          if (!IsEventAccepted(collision, false))
            continue;
        }
        if (biggestNContribs < collision.multPVTotalContributors()) {
          biggestNContribs = collision.multPVTotalContributors();
          centrality = doPPAnalysis ? collision.centFT0M() : collision.centFT0C();
        }

        nCollisions++;
        atLeastOne = true;
      }

      histos.fill(HIST("V0QA/hCentralityVsNcoll_beforeEvSel"), centrality, groupedCollisions.size());
      histos.fill(HIST("V0QA/hCentralityVsNcoll_afterEvSel"), centrality, nCollisions);
      histos.fill(HIST("V0QA/hCentralityVsMultMC"), centrality, mcCollision.multMCNParticlesEta05());
      histos.fill(HIST("V0QA/hCentralityVsPVzMC"), centrality, mcCollision.posZ());
      histos.fill(HIST("V0QA/hEventPVzMC"), mcCollision.posZ());

      if (atLeastOne) {
        histos.fill(HIST("V0QA/hGenEvents"), mcCollision.multMCNParticlesEta05(), 1 /* at least 1 rec. event*/);
        histos.fill(HIST("V0QA/hGenEventCentrality"), centrality);
      }
    }
    return;
  }

  // ______________________________________________________
  // Auxiliary function to get generated photon and lambda info
  template <typename TMCCollisions, typename TV0MCs, typename TCollisions>
  void runGenV0QA(TMCCollisions const& mcCollisions, TV0MCs const& V0MCCores, TCollisions const& collisions)
  {
    fillGeneratedEventProperties(mcCollisions, collisions);
    std::vector<int> listBestCollisionIdx = getListOfRecoCollIndices(mcCollisions, collisions);
    for (auto const& v0MC : V0MCCores) {
      if (!v0MC.has_straMCCollision())
        continue;

      if (!v0MC.isPhysicalPrimary())
        continue;

      float ptmc = v0MC.ptMC();
      float ymc = 1e3;
      if (v0MC.pdgCode() == PDG_t::kGamma)
        ymc = RecoDecay::y(std::array{v0MC.pxMC(), v0MC.pyMC(), v0MC.pzMC()}, o2::constants::physics::MassGamma);
      else if (std::abs(v0MC.pdgCode()) == PDG_t::kLambda0)
        ymc = v0MC.rapidityMC(1);
      else if (v0MC.pdgCode() == PDG_t::kK0Short)
        ymc = v0MC.rapidityMC(0); // 0 = K0 mass hypothesis (1/2 = Lambda); see LFStrangenessTables.h:829
      if ((ymc < genSelections.mc_rapidityMin) || (ymc > genSelections.mc_rapidityMax))
        continue;

      auto mcCollision = v0MC.template straMCCollision_as<soa::Join<aod::StraMCCollisions, aod::StraMCCollMults>>();
      if (eventSelections.applyZVtxSelOnMCPV && std::abs(mcCollision.posZ()) > eventSelections.maxZVtxPosition) {
        continue;
      }
      if (doPPAnalysis) { // we are in pp
        if (eventSelections.requireINEL0 && mcCollision.multMCNParticlesEta10() < 1) {
          continue;
        }

        if (eventSelections.requireINEL1 && mcCollision.multMCNParticlesEta10() < 2) {
          continue;
        }
      }

      float centrality = 100.5f;
      if (listBestCollisionIdx[mcCollision.globalIndex()] > -1) {
        auto collision = collisions.iteratorAt(listBestCollisionIdx[mcCollision.globalIndex()]);

        centrality = doPPAnalysis ? collision.centFT0M() : collision.centFT0C();

        if (v0MC.pdgCode() == PDG_t::kGamma) {
          histos.fill(HIST("V0QA/h2dGenPhotonVsMultMC_RecoedEvt"), mcCollision.multMCNParticlesEta05(), ptmc);
        }
        if (v0MC.pdgCode() == PDG_t::kLambda0) {
          histos.fill(HIST("V0QA/h2dGenLambdaVsMultMC_RecoedEvt"), mcCollision.multMCNParticlesEta05(), ptmc);
        }
        if (v0MC.pdgCode() == PDG_t::kLambda0Bar) {
          histos.fill(HIST("V0QA/h2dGenAntiLambdaVsMultMC_RecoedEvt"), mcCollision.multMCNParticlesEta05(), ptmc);
        }
        if (v0MC.pdgCode() == PDG_t::kK0Short) {
          histos.fill(HIST("V0QA/h2dGenKShortVsMultMC_RecoedEvt"), mcCollision.multMCNParticlesEta05(), ptmc);
        }
      }

      if (v0MC.pdgCode() == PDG_t::kGamma) {
        histos.fill(HIST("V0QA/h2dGenPhoton"), centrality, ptmc);
        histos.fill(HIST("V0QA/h2dGenPhotonVsMultMC"), mcCollision.multMCNParticlesEta05(), ptmc);
      }
      if (v0MC.pdgCode() == PDG_t::kLambda0) {
        histos.fill(HIST("V0QA/h2dGenLambda"), centrality, ptmc);
        histos.fill(HIST("V0QA/h2dGenLambdaVsMultMC"), mcCollision.multMCNParticlesEta05(), ptmc);
      }
      if (v0MC.pdgCode() == PDG_t::kLambda0Bar) {
        histos.fill(HIST("V0QA/h2dGenAntiLambda"), centrality, ptmc);
        histos.fill(HIST("V0QA/h2dGenAntiLambdaVsMultMC"), mcCollision.multMCNParticlesEta05(), ptmc);
      }
      if (v0MC.pdgCode() == PDG_t::kK0Short) {
        histos.fill(HIST("V0QA/h2dGenKShort"), centrality, ptmc);
        histos.fill(HIST("V0QA/h2dGenKShortVsMultMC"), mcCollision.multMCNParticlesEta05(), ptmc);
      }
    }
  }

  // ______________________________________________________
  // MC-specific
  // Analyze v0-to-collision association
  template <typename TCollision, typename TV0Object>
  void analyzeV0CollAssoc(TCollision const& collision, TV0Object const& fullv0s, std::vector<int> selV0Indices, bool isPhotonAnalysis)
  {
    if (!collision.has_straMCCollision())
      return;

    auto v0MCCollision = collision.template straMCCollision_as<soa::Join<aod::StraMCCollisions, aod::StraMCCollMults>>();
    float IR = (fGetIR) ? rateFetcher.fetch(ccdb.service, collision.timestamp(), collision.runNumber(), irSource, fIRCrashOnNull) * 1.e-3 : -1;

    for (size_t i = 0; i < selV0Indices.size(); ++i) {
      auto v0 = fullv0s.rawIteratorAt(selV0Indices[i]);

      if (!v0.has_v0MCCore())
        continue;

      auto v0MC = v0.template v0MCCore_as<soa::Join<aod::V0MCCores, aod::V0MCCollRefs>>();

      float V0MCpT = RecoDecay::pt(std::array<float, 2>{v0MC.pxMC(), v0MC.pyMC()});
      float V0PA = TMath::ACos(v0.v0cosPA());
      bool fIsV0CorrectlyAssigned = (v0MC.straMCCollisionId() == v0MCCollision.globalIndex());
      bool isPrimary = v0MC.isPhysicalPrimary();

      if ((v0MC.pdgCode() == PDG_t::kGamma) && isPhotonAnalysis && isPrimary) { // True Gamma
        histos.fill(HIST("V0AssoQA/h2dIRVsPt_TrueGamma"), IR, V0MCpT);
        histos.fill(HIST("V0AssoQA/h3dPAVsIRVsPt_TrueGamma"), V0PA, IR, V0MCpT);

        if (!fIsV0CorrectlyAssigned) {
          histos.fill(HIST("V0AssoQA/h2dIRVsPt_TrueGamma_BadCollAssig"), IR, V0MCpT);
          histos.fill(HIST("V0AssoQA/h3dPAVsIRVsPt_TrueGamma_BadCollAssig"), V0PA, IR, V0MCpT);
        }
      }
      if ((v0MC.pdgCode() == PDG_t::kLambda0) && !isPhotonAnalysis && isPrimary) { // True Lambda
        histos.fill(HIST("V0AssoQA/h2dIRVsPt_TrueLambda"), IR, V0MCpT);
        histos.fill(HIST("V0AssoQA/h3dPAVsIRVsPt_TrueLambda"), V0PA, IR, V0MCpT);

        if (!fIsV0CorrectlyAssigned) {
          histos.fill(HIST("V0AssoQA/h2dIRVsPt_TrueLambda_BadCollAssig"), IR, V0MCpT);
          histos.fill(HIST("V0AssoQA/h3dPAVsIRVsPt_TrueLambda_BadCollAssig"), V0PA, IR, V0MCpT);
        }
      }
    }
  }

  template <typename TMCParticle>
  V0PairGenInfo getV0PairGenInfo(TMCParticle const& mcParticle)
  {
    V0PairGenInfo GenInfo; // auxiliary struct to store info

    // Fill with properties
    GenInfo.IsPrimary = mcParticle.isPhysicalPrimary();
    GenInfo.IsV0Lambda = mcParticle.pdgCode() == PDG_t::kLambda0;                                // 3122
    GenInfo.IsV0AntiLambda = mcParticle.pdgCode() == PDG_t::kLambda0Bar;                         //-3122
    GenInfo.IsV0KShort = std::abs(mcParticle.pdgCode()) == PDG_t::kK0Short;                      // 310
    GenInfo.IsPi0 = mcParticle.pdgCode() == PDG_t::kPi0;                                         // 111;
    GenInfo.IsSigma0 = mcParticle.pdgCode() == PDG_t::kSigma0;                                   // PDG_t::kSigma0
    GenInfo.IsAntiSigma0 = mcParticle.pdgCode() == PDG_t::kSigma0Bar;                            //-3212
    GenInfo.IsLambdaStar = mcParticle.pdgCode() == 3124;                                         // 102134 (PYTHIA8)
    GenInfo.IsAntiLambdaStar = mcParticle.pdgCode() == -3124;                                    // -102134
    GenInfo.IsKStar = std::abs(mcParticle.pdgCode()) == o2::constants::physics::Pdg::kK0Star892; // 313;
    GenInfo.IsXi0 = mcParticle.pdgCode() == o2::constants::physics::Pdg::kXi0;                   // 3322
    GenInfo.IsAntiXi0 = mcParticle.pdgCode() == -o2::constants::physics::Pdg::kXi0;              // -3322
    GenInfo.IsProducedByGenerator = mcParticle.producedByGenerator();
    GenInfo.MCProcess = mcParticle.getProcess();
    GenInfo.MCPt = mcParticle.pt();
    GenInfo.MCvx = mcParticle.vx(); // production position X
    GenInfo.MCvy = mcParticle.vy(); // production position Y

    if (mcParticle.has_mcCollision())
      GenInfo.MCCollId = mcParticle.mcCollisionId(); // save this reference, please

    // Checking decay mode if sigma0 or pi0 (it is easier here)
    if (GenInfo.IsSigma0 || GenInfo.IsAntiSigma0 || GenInfo.IsPi0 || GenInfo.IsKStar || GenInfo.IsLambdaStar || GenInfo.IsAntiLambdaStar) {

      // This is a costly operation, so we do it only for pi0s and sigma0s
      auto const& daughters = mcParticle.template daughters_as<aod::McParticles>();
      GenInfo.NDaughters = daughters.size();
      GenInfo.IsSterile = daughters.size() == 0;

      auto const& GenMothersList = mcParticle.template mothers_as<aod::McParticles>();
      GenInfo.PDGCodeMother = (!GenMothersList.empty()) ? GenMothersList.front().pdgCode() : 0;

      if ((doLambdaStar ? (GenInfo.IsLambdaStar || GenInfo.IsAntiLambdaStar) : (GenInfo.IsSigma0 || GenInfo.IsAntiSigma0)) && genSelections.doQA) {
        histos.fill(HIST("GenQA/h2dSigma0MCSourceVsPDGMother"), GenInfo.IsProducedByGenerator, GenInfo.PDGCodeMother);

        // Checking decay modes and getting daughter pTs
        for (auto const& daughter : daughters) {
          histos.fill(HIST("GenQA/h2dSigma0NDaughtersVsPDG"), daughters.size(), daughter.pdgCode());

          if (GenInfo.NDaughters == 2) {
            if (daughter.pdgCode() == PDG_t::kGamma)
              GenInfo.MCDau1Pt = daughter.pt();

            if (TMath::Abs(daughter.pdgCode()) == PDG_t::kLambda0)
              GenInfo.MCDau2Pt = daughter.pt();
          }
        }
      }

      if ((GenInfo.IsKStar) && genSelections.doQA) {
        histos.fill(HIST("GenQA/h2dKStarMCSourceVsPDGMother"), GenInfo.IsProducedByGenerator, GenInfo.PDGCodeMother);
        for (auto const& daughter : daughters) // checking decay modes
          histos.fill(HIST("GenQA/h2dKStarNDaughtersVsPDG"), daughters.size(), daughter.pdgCode());
      }

      if (GenInfo.IsPi0 && genSelections.doQA) {
        histos.fill(HIST("GenQA/h2dPi0MCSourceVsPDGMother"), GenInfo.IsProducedByGenerator, GenInfo.PDGCodeMother);
        for (auto const& daughter : daughters) // checking decay modes
          histos.fill(HIST("GenQA/h2dPi0NDaughtersVsPDG"), daughters.size(), daughter.pdgCode());
      }
    }
    return GenInfo;
  }

  // ______________________________________________________
  // Simulated processing (subscribes to MC information too)
  void fillGenQAHistos(V0PairGenInfo const& GenInfo)
  {
    if (GenInfo.IsPi0) {
      histos.fill(HIST("GenQA/hGenPi0"), GenInfo.MCPt);
      histos.fill(HIST("GenQA/hPrimaryPi0s"), 0);
      if (GenInfo.IsPrimary)
        histos.fill(HIST("GenQA/hPrimaryPi0s"), 1);

      if (GenInfo.IsSterile) {
        if (GenInfo.IsProducedByGenerator)
          histos.fill(HIST("GenQA/h2DGenPi0TypeVsProducedByGen"), 0, 0);
        else
          histos.fill(HIST("GenQA/h2DGenPi0TypeVsProducedByGen"), 0, 1);
      } else {
        if (GenInfo.IsProducedByGenerator)
          histos.fill(HIST("GenQA/h2DGenPi0TypeVsProducedByGen"), 1, 0);
        else
          histos.fill(HIST("GenQA/h2DGenPi0TypeVsProducedByGen"), 1, 1);
      }
    }

    if (GenInfo.IsV0Lambda && GenInfo.IsPrimary)
      histos.fill(HIST("GenQA/hGenSpecies"), 0);
    if (GenInfo.IsV0AntiLambda && GenInfo.IsPrimary)
      histos.fill(HIST("GenQA/hGenSpecies"), 1);
    if (GenInfo.IsV0KShort && GenInfo.IsPrimary)
      histos.fill(HIST("GenQA/hGenSpeciesKStar"), 0);

    // Checking decay mode
    if (doLambdaStar ? (GenInfo.IsLambdaStar || GenInfo.IsAntiLambdaStar) : (GenInfo.IsSigma0 || GenInfo.IsAntiSigma0)) {
      histos.fill(HIST("GenQA/hSigma0NDau"), GenInfo.NDaughters);
      histos.fill(HIST("GenQA/h2dSigma0NDauVsProcess"), GenInfo.NDaughters, GenInfo.MCProcess);

      const auto radius = std::hypot(GenInfo.MCvx, GenInfo.MCvy);
      // Sigma0 XY and radius (separate histos for Gen/Transport)
      if (GenInfo.IsProducedByGenerator) {
        histos.fill(HIST("GenQA/h2dGenSigma0xy_Generator"), GenInfo.MCvx, GenInfo.MCvy);
        histos.fill(HIST("GenQA/hGenSigma0Radius_Generator"), radius);
      } else {
        histos.fill(HIST("GenQA/h2dGenSigma0xy_Transport"), GenInfo.MCvx, GenInfo.MCvy);
        histos.fill(HIST("GenQA/hGenSigma0Radius_Transport"), radius);
      }

      // Sigma0 type vs origin (single 2D histo)
      const int genIndex = GenInfo.IsProducedByGenerator ? 0 : 1; // 0 = Generator, 1 = Transport
      const int typeIndex = GenInfo.IsSterile ? 0 : 1;            // 0 = Sterile,   1 = Normal
      histos.fill(HIST("GenQA/h2DGenSigma0TypeVsProducedByGen"), typeIndex, genIndex);

      // Fill histograms
      if (doLambdaStar ? GenInfo.IsLambdaStar : GenInfo.IsSigma0) {
        histos.fill(HIST("GenQA/hGenSpecies"), 2);
        histos.fill(HIST("GenQA/hGenSigma0"), GenInfo.MCPt);
        histos.fill(HIST("GenQA/h3dGenSigma0_pTMap"), GenInfo.MCPt, GenInfo.MCDau1Pt, GenInfo.MCDau2Pt);

        histos.fill(HIST("GenQA/hPrimarySigma0s"), 0);
        if (GenInfo.IsPrimary)
          histos.fill(HIST("GenQA/hPrimarySigma0s"), 1);
      }
      if (doLambdaStar ? GenInfo.IsAntiLambdaStar : GenInfo.IsAntiSigma0) {
        histos.fill(HIST("GenQA/hGenSpecies"), 3);
        histos.fill(HIST("GenQA/hGenAntiSigma0"), GenInfo.MCPt);
        histos.fill(HIST("GenQA/h3dGenASigma0_pTMap"), GenInfo.MCPt, GenInfo.MCDau1Pt, GenInfo.MCDau2Pt);
      }
    }

    // Checking decay mode
    if (GenInfo.IsKStar) {
      histos.fill(HIST("GenQA/hKStarNDau"), GenInfo.NDaughters);
      histos.fill(HIST("GenQA/h2dKStarNDauVsProcess"), GenInfo.NDaughters, GenInfo.MCProcess);

      const auto radius = std::hypot(GenInfo.MCvx, GenInfo.MCvy);
      // KStar XY and radius (separate histos for Gen/Transport)
      if (GenInfo.IsProducedByGenerator) {
        histos.fill(HIST("GenQA/h2dGenKStarxy_Generator"), GenInfo.MCvx, GenInfo.MCvy);
        histos.fill(HIST("GenQA/hGenKStarRadius_Generator"), radius);
      } else {
        histos.fill(HIST("GenQA/h2dGenKStarxy_Transport"), GenInfo.MCvx, GenInfo.MCvy);
        histos.fill(HIST("GenQA/hGenKStarRadius_Transport"), radius);
      }

      // kstar type vs origin (single 2D histo)
      const int genIndex = GenInfo.IsProducedByGenerator ? 0 : 1; // 0 = Generator, 1 = Transport
      const int typeIndex = GenInfo.IsSterile ? 0 : 1;            // 0 = Sterile,   1 = Normal
      histos.fill(HIST("GenQA/h2DGenKStarTypeVsProducedByGen"), typeIndex, genIndex);

      // Fill histograms
      if (GenInfo.IsKStar) {
        histos.fill(HIST("GenQA/hGenSpeciesKStar"), 2);
        histos.fill(HIST("GenQA/hGenKStar"), GenInfo.MCPt);
        histos.fill(HIST("GenQA/hPrimaryKStars"), 0);
        if (GenInfo.IsPrimary)
          histos.fill(HIST("GenQA/hPrimaryKStars"), 1);
      }
    }
  }

  // ______________________________________________________
  // Simulated processing (subscribes to MC information too)
  template <typename TMCParticles>
  void genProcess(TMCParticles const& mcParticles)
  {
    for (auto const& mcParticle : mcParticles) {
      // Rapidity selection
      if ((mcParticle.y() < genSelections.mc_rapidityMin) || (mcParticle.y() > genSelections.mc_rapidityMax))
        continue;

      // Selection on the source (generator/transport)
      if (genSelections.mc_keepOnlyFromGenerator && !genSelections.mc_keepOnlyFromTransport) {
        if (!mcParticle.producedByGenerator())
          continue;
      }

      if (genSelections.mc_keepOnlyFromTransport && !genSelections.mc_keepOnlyFromGenerator) {
        if (mcParticle.producedByGenerator())
          continue;
      }

      // MC Process selection
      if ((genSelections.mc_selectMCProcess >= 0) && (genSelections.mc_selectMCProcess != mcParticle.getProcess()))
        continue;

      // Get generated particle info
      auto MCGenInfo = getV0PairGenInfo(mcParticle);

      // Fill QA histos
      if (genSelections.doQA)
        fillGenQAHistos(MCGenInfo);

      // Fill tables
      // Pi0
      if (fillPi0Tables && MCGenInfo.IsPi0) {
        pi0Gens(MCGenInfo.IsProducedByGenerator, MCGenInfo.MCPt, mcParticle.y()); // optional table to store generated pi0 candidates. Be careful, this is a large table!
        pi0GenCollRefs(MCGenInfo.MCCollId);                                       // link to stramccollision table
      }

      // Xi0/AntiXi0
      if (fillXi0Tables && (MCGenInfo.IsXi0 || MCGenInfo.IsAntiXi0)) {
        xi0Gens(MCGenInfo.IsXi0, MCGenInfo.IsPrimary, MCGenInfo.IsProducedByGenerator, MCGenInfo.MCPt, mcParticle.y());
        xi0GenCollRefs(MCGenInfo.MCCollId); // link to stramccollision table
      }

      // Sigma0/ASigma0 (Lambda(1520)/ALambda(1520))
      bool fIsGenSigma0Like = doLambdaStar ? (MCGenInfo.IsLambdaStar || MCGenInfo.IsAntiLambdaStar) : (MCGenInfo.IsSigma0 || MCGenInfo.IsAntiSigma0);
      if (fillSigma0Tables && fIsGenSigma0Like) {
        sigma0Gens(doLambdaStar ? MCGenInfo.IsLambdaStar : MCGenInfo.IsSigma0, MCGenInfo.IsProducedByGenerator, MCGenInfo.MCPt, mcParticle.y());
        sigma0GenCollRefs(MCGenInfo.MCCollId); // link to stramccollision table
      }

      // KStar
      if (fillKStarTables && MCGenInfo.IsKStar) {
        kstarGens(MCGenInfo.IsKStar, MCGenInfo.IsProducedByGenerator, MCGenInfo.MCPt);
        kstarGenCollRefs(MCGenInfo.MCCollId); // link to stramccollision table
      }
    }
  }

  // Function to fill QA histograms. mode = 0 (before selections, all clusters), 1 after all selections
  template <int mode, typename TEMCalClusterObject>
  void fillEMCalHistos(TEMCalClusterObject const& cluster)
  {
    // Check whether it is before or after selections
    static constexpr std::string_view MainDir2[] = {"EMCalPhotonBeforeSel", "EMCalPhotonSel"};

    // calculate pT for cluster assuming they are photons (so no mass)
    float gammapT = std::sqrt(cluster.energy() * cluster.energy()) / std::cosh(cluster.eta());

    histos.fill(HIST(MainDir2[mode]) + HIST("/hDefinition"), cluster.definition());
    histos.fill(HIST(MainDir2[mode]) + HIST("/h2dNCells"), gammapT, cluster.nCells());
    histos.fill(HIST(MainDir2[mode]) + HIST("/h2dEnergy"), gammapT, cluster.energy());
    histos.fill(HIST(MainDir2[mode]) + HIST("/h2dShape"), gammapT, cluster.m02());
    histos.fill(HIST(MainDir2[mode]) + HIST("/h2dEtaVsPhi"), cluster.eta(), cluster.phi());
    histos.fill(HIST(MainDir2[mode]) + HIST("/h2dTime"), gammapT, cluster.time());
    histos.fill(HIST(MainDir2[mode]) + HIST("/hExotic"), cluster.isExotic());
  }

  // Function to fill QA histograms. mode = 0 (before selections, all v0s), 1 (photon candidates), 2 (lambda/alambda candidates)
  template <int mode, typename TV0Object, typename TCollision>
  void fillV0Histos(TV0Object const& v0, TCollision const& collision)
  {
    // Check whether it is before or after selections
    static constexpr std::string_view MainDir[] = {"V0BeforeSel", "PhotonSel", "LambdaSel", "KShortSel"};

    auto posTrack = v0.template posTrackExtra_as<dauTracks>();
    auto negTrack = v0.template negTrackExtra_as<dauTracks>();

    float Phi = RecoDecay::phi(v0.px(), v0.py());
    float PhotonY = RecoDecay::y(std::array{v0.px(), v0.py(), v0.pz()}, o2::constants::physics::MassGamma);
    float fLambdaLifeTime = v0.distovertotmom(collision.posX(), collision.posY(), collision.posZ()) * o2::constants::physics::MassLambda0;
    float fKShortLifeTime = v0.distovertotmom(collision.posX(), collision.posY(), collision.posZ()) * o2::constants::physics::MassK0Short;

    // Fill histos
    histos.fill(HIST(MainDir[mode]) + HIST("/hpT"), v0.pt());
    histos.fill(HIST(MainDir[mode]) + HIST("/hV0Type"), v0.v0Type());
    histos.fill(HIST(MainDir[mode]) + HIST("/hNegEta"), v0.negativeeta());
    histos.fill(HIST(MainDir[mode]) + HIST("/hPosEta"), v0.positiveeta());
    histos.fill(HIST(MainDir[mode]) + HIST("/hDCANegToPV"), v0.dcanegtopv());
    histos.fill(HIST(MainDir[mode]) + HIST("/hDCAPosToPV"), v0.dcapostopv());
    histos.fill(HIST(MainDir[mode]) + HIST("/hDCADau"), v0.dcaV0daughters());
    histos.fill(HIST(MainDir[mode]) + HIST("/hRadius"), v0.v0radius());
    histos.fill(HIST(MainDir[mode]) + HIST("/hZ"), v0.z());
    histos.fill(HIST(MainDir[mode]) + HIST("/hCosPA"), v0.v0cosPA());
    histos.fill(HIST(MainDir[mode]) + HIST("/hPhi"), Phi);
    histos.fill(HIST(MainDir[mode]) + HIST("/hPosTPCCR"), posTrack.tpcCrossedRows());
    histos.fill(HIST(MainDir[mode]) + HIST("/hNegTPCCR"), negTrack.tpcCrossedRows());
    histos.fill(HIST(MainDir[mode]) + HIST("/hPosITSNCls"), posTrack.itsNCls());
    histos.fill(HIST(MainDir[mode]) + HIST("/hNegITSNCls"), negTrack.itsNCls());
    histos.fill(HIST(MainDir[mode]) + HIST("/hPosTPCNSigmaEl"), posTrack.tpcNSigmaEl());
    histos.fill(HIST(MainDir[mode]) + HIST("/hNegTPCNSigmaEl"), negTrack.tpcNSigmaEl());
    histos.fill(HIST(MainDir[mode]) + HIST("/hPosTPCNSigmaPi"), posTrack.tpcNSigmaPi());
    histos.fill(HIST(MainDir[mode]) + HIST("/hNegTPCNSigmaPi"), negTrack.tpcNSigmaPi());
    histos.fill(HIST(MainDir[mode]) + HIST("/hPosTPCNSigmaPr"), posTrack.tpcNSigmaPr());
    histos.fill(HIST(MainDir[mode]) + HIST("/hNegTPCNSigmaPr"), negTrack.tpcNSigmaPr());

    histos.fill(HIST(MainDir[mode]) + HIST("/h2dArmenteros"), v0.alpha(), v0.qtarm());

    if (fFillV03DPositionHistos && (MainDir[mode] != "V0BeforeSel")) // don't fill for all v0s before selection
      histos.fill(HIST(MainDir[mode]) + HIST("/h3dV0XYZ"), v0.x(), v0.y(), v0.z());

    // Photon-specific
    histos.fill(HIST(MainDir[mode]) + HIST("/hPhotonY"), PhotonY);
    histos.fill(HIST(MainDir[mode]) + HIST("/hPhotonMass"), v0.mGamma());
    histos.fill(HIST(MainDir[mode]) + HIST("/h2dMassPhotonVsK0S"), v0.mGamma(), v0.mK0Short());
    histos.fill(HIST(MainDir[mode]) + HIST("/h2dMassPhotonVsLambda"), v0.mGamma(), v0.mLambda());

    // Lambda/ALambda-specific
    histos.fill(HIST(MainDir[mode]) + HIST("/hLambdaLifeTime"), fLambdaLifeTime);
    histos.fill(HIST(MainDir[mode]) + HIST("/hLambdaY"), v0.yLambda());
    histos.fill(HIST(MainDir[mode]) + HIST("/hLambdaMass"), v0.mLambda());
    histos.fill(HIST(MainDir[mode]) + HIST("/hALambdaMass"), v0.mAntiLambda());
    histos.fill(HIST(MainDir[mode]) + HIST("/h2dMassLambdaVsK0S"), v0.mLambda(), v0.mK0Short());
    histos.fill(HIST(MainDir[mode]) + HIST("/h2dMassLambdaVsGamma"), v0.mLambda(), v0.mGamma());

    // KShort-specific
    histos.fill(HIST(MainDir[mode]) + HIST("/hKShortLifeTime"), fKShortLifeTime);
    histos.fill(HIST(MainDir[mode]) + HIST("/hKShortY"), v0.yK0Short());
    histos.fill(HIST(MainDir[mode]) + HIST("/hKShortMass"), v0.mK0Short());
    histos.fill(HIST(MainDir[mode]) + HIST("/h2dMassK0SvsLambda"), v0.mK0Short(), v0.mLambda());
    histos.fill(HIST(MainDir[mode]) + HIST("/h2dMassK0SVsGamma"), v0.mK0Short(), v0.mGamma());
  }

  //_______________________________________________
  // Process v0 photon candidate
  template <typename TEMCalClusterObject>
  bool processEMCalPhotonCandidate(TEMCalClusterObject const& cluster)
  {
    // Clusterizer
    histos.fill(HIST("EMCalPhotonSel/hSelectionStatistics"), 1.);
    if (cluster.definition() != EMCalPhotonSelections.definition && EMCalPhotonSelections.definition > -1)
      return false;

    // Number of Cells
    histos.fill(HIST("EMCalPhotonSel/hSelectionStatistics"), 2.);
    if (cluster.nCells() < EMCalPhotonSelections.MinCells)
      return false;

    // Energy
    histos.fill(HIST("EMCalPhotonSel/hSelectionStatistics"), 3.);
    if (cluster.energy() < EMCalPhotonSelections.MinEnergy || cluster.energy() > EMCalPhotonSelections.MaxEnergy)
      return false;

    // Eta
    histos.fill(HIST("EMCalPhotonSel/hSelectionStatistics"), 4.);
    if (TMath::Abs(cluster.eta()) > EMCalPhotonSelections.MaxEta)
      return false;

    // Timing
    histos.fill(HIST("EMCalPhotonSel/hSelectionStatistics"), 5.);
    if (cluster.time() < EMCalPhotonSelections.MinTime || cluster.time() > EMCalPhotonSelections.MaxTime)
      return false;

    // Exotic Clusters
    histos.fill(HIST("EMCalPhotonSel/hSelectionStatistics"), 6.);
    if (cluster.isExotic() && EMCalPhotonSelections.RemoveExotic) {
      return false;
    }

    // Shower shape long axis
    histos.fill(HIST("EMCalPhotonSel/hSelectionStatistics"), 7.);
    if (cluster.nCells() > 1) { // Only if we have more than one
      if (cluster.m02() < EMCalPhotonSelections.MinM02 || cluster.m02() > EMCalPhotonSelections.MaxM02) {
        return false;
      }
    }

    histos.fill(HIST("EMCalPhotonSel/hSelectionStatistics"), 8.);

    return true;
  }

  //_______________________________________________
  // Process v0 photon candidate
  template <typename TV0Object>
  bool processPhotonCandidate(TV0Object const& gamma)
  {
    // Optional MC selection
    if (photonSelections.doMCAssociation) {
      if constexpr (requires { gamma.motherMCPartId(); }) {
        if (!gamma.has_v0MCCore())
          return false;
        auto gammaMC = gamma.template v0MCCore_as<soa::Join<aod::V0MCCores, aod::V0MCCollRefs>>();
        if (gammaMC.pdgCode() != PDG_t::kGamma)
          return false;
      }
    }

    // V0 type selection
    if (gamma.v0Type() != photonSelections.Photonv0TypeSel && photonSelections.Photonv0TypeSel > -1)
      return false;

    float PhotonY = RecoDecay::y(std::array{gamma.px(), gamma.py(), gamma.pz()}, o2::constants::physics::MassGamma);

    if (useMLScores) {
      if (gamma.gammaBDTScore() <= photonSelections.Gamma_MLThreshold)
        return false;

    } else {
      // Standard selection
      // Gamma basic selection criteria:
      histos.fill(HIST("PhotonSel/hSelectionStatistics"), 1.);
      if ((gamma.mGamma() < 0) || (gamma.mGamma() > photonSelections.PhotonMaxMass))
        return false;

      histos.fill(HIST("PhotonSel/hSelectionStatistics"), 2.);
      if ((PhotonY < photonSelections.PhotonMinRapidity) || (PhotonY > photonSelections.PhotonMaxRapidity))
        return false;

      histos.fill(HIST("PhotonSel/hSelectionStatistics"), 3.);
      if (gamma.negativeeta() < photonSelections.PhotonDauEtaMin || gamma.negativeeta() > photonSelections.PhotonDauEtaMax)
        return false;

      histos.fill(HIST("PhotonSel/hSelectionStatistics"), 4.);
      if (gamma.positiveeta() < photonSelections.PhotonDauEtaMin || gamma.positiveeta() > photonSelections.PhotonDauEtaMax)
        return false;

      histos.fill(HIST("PhotonSel/hSelectionStatistics"), 5.);
      if ((TMath::Abs(gamma.dcapostopv()) < photonSelections.PhotonMinDCADauToPv) || (TMath::Abs(gamma.dcanegtopv()) < photonSelections.PhotonMinDCADauToPv))
        return false;

      histos.fill(HIST("PhotonSel/hSelectionStatistics"), 6.);
      if (TMath::Abs(gamma.dcaV0daughters()) > photonSelections.PhotonMaxDCAV0Dau)
        return false;

      histos.fill(HIST("PhotonSel/hSelectionStatistics"), 7.);
      if ((gamma.v0radius() < photonSelections.PhotonMinRadius) || (gamma.v0radius() > photonSelections.PhotonMaxRadius))
        return false;

      histos.fill(HIST("PhotonSel/hSelectionStatistics"), 8.);
      if ((gamma.z() < photonSelections.PhotonMinZ) || (gamma.z() > photonSelections.PhotonMaxZ))
        return false;

      histos.fill(HIST("PhotonSel/hSelectionStatistics"), 9.);
      if (gamma.v0cosPA() < photonSelections.PhotonMinV0cospa)
        return false;

      histos.fill(HIST("PhotonSel/hSelectionStatistics"), 10.);
      float PhotonPhi = RecoDecay::phi(gamma.px(), gamma.py());
      if ((((PhotonPhi > photonSelections.PhotonPhiMin1) && (PhotonPhi < photonSelections.PhotonPhiMax1)) || ((PhotonPhi > photonSelections.PhotonPhiMin2) && (PhotonPhi < photonSelections.PhotonPhiMax2))) && ((photonSelections.PhotonPhiMin1 != -1) && (photonSelections.PhotonPhiMax1 != -1) && (photonSelections.PhotonPhiMin2 != -1) && (photonSelections.PhotonPhiMax2 != -1)))
        return false;

      histos.fill(HIST("PhotonSel/hSelectionStatistics"), 11.);
      if (gamma.qtarm() > photonSelections.PhotonMaxQt)
        return false;

      if (TMath::Abs(gamma.alpha()) > photonSelections.PhotonMaxAlpha)
        return false;

      auto posTrackGamma = gamma.template posTrackExtra_as<dauTracks>();
      auto negTrackGamma = gamma.template negTrackExtra_as<dauTracks>();

      histos.fill(HIST("PhotonSel/hSelectionStatistics"), 12.);
      if ((posTrackGamma.tpcCrossedRows() < photonSelections.PhotonMinTPCCrossedRows) || (negTrackGamma.tpcCrossedRows() < photonSelections.PhotonMinTPCCrossedRows))
        return false;

      histos.fill(HIST("PhotonSel/hSelectionStatistics"), 13.);
      if (((posTrackGamma.tpcNSigmaEl() < photonSelections.PhotonMinTPCNSigmas) || (posTrackGamma.tpcNSigmaEl() > photonSelections.PhotonMaxTPCNSigmas)))
        return false;

      if (((negTrackGamma.tpcNSigmaEl() < photonSelections.PhotonMinTPCNSigmas) || (negTrackGamma.tpcNSigmaEl() > photonSelections.PhotonMaxTPCNSigmas)))
        return false;

      histos.fill(HIST("PhotonSel/hSelectionStatistics"), 14.);
    }

    return true;
  }

  //_______________________________________________
  // Process lambda candidate
  template <typename TV0Object, typename TCollision>
  bool processLambdaCandidate(TV0Object const& lambda, TCollision const& collision)
  {
    // Optional MC selection
    if (lambdaSelections.doMCAssociation) {
      if constexpr (requires { lambda.motherMCPartId(); }) {
        if (!lambda.has_v0MCCore())
          return false;

        auto lambdaMC = lambda.template v0MCCore_as<soa::Join<aod::V0MCCores, aod::V0MCCollRefs>>();
        if (TMath::Abs(lambdaMC.pdgCode()) != PDG_t::kLambda0)
          return false;
      }
    }

    // V0 type selection
    if (lambda.v0Type() != 1)
      return false;

    if (useMLScores) {
      if ((lambda.lambdaBDTScore() <= lambdaSelections.Lambda_MLThreshold) && (lambda.antiLambdaBDTScore() <= lambdaSelections.AntiLambda_MLThreshold))
        return false;

    } else {
      // Lambda basic selection criteria:
      histos.fill(HIST("LambdaSel/hSelectionStatistics"), 1.);
      if ((TMath::Abs(lambda.mLambda() - o2::constants::physics::MassLambda0) > lambdaSelections.LambdaWindow) && (TMath::Abs(lambda.mAntiLambda() - o2::constants::physics::MassLambda0) > lambdaSelections.LambdaWindow) && lambdaSelections.LambdaWindow > 0)
        return false;

      histos.fill(HIST("LambdaSel/hSelectionStatistics"), 2.);
      if ((lambda.yLambda() < lambdaSelections.LambdaMinRapidity) || (lambda.yLambda() > lambdaSelections.LambdaMaxRapidity))
        return false;

      histos.fill(HIST("LambdaSel/hSelectionStatistics"), 3.);
      if ((lambda.negativeeta() < lambdaSelections.LambdaDauEtaMin) || (lambda.negativeeta() > lambdaSelections.LambdaDauEtaMax))
        return false;

      histos.fill(HIST("LambdaSel/hSelectionStatistics"), 4.);
      if ((lambda.positiveeta() < lambdaSelections.LambdaDauEtaMin) || (lambda.positiveeta() > lambdaSelections.LambdaDauEtaMax))
        return false;

      histos.fill(HIST("LambdaSel/hSelectionStatistics"), 5.);
      if ((TMath::Abs(lambda.dcapostopv()) < lambdaSelections.LambdaMinDCAPosToPv) || (TMath::Abs(lambda.dcanegtopv()) < lambdaSelections.LambdaMinDCANegToPv))
        return false;

      histos.fill(HIST("LambdaSel/hSelectionStatistics"), 6.);
      if ((lambda.v0radius() < lambdaSelections.LambdaMinv0radius) || (lambda.v0radius() > lambdaSelections.LambdaMaxv0radius))
        return false;

      histos.fill(HIST("LambdaSel/hSelectionStatistics"), 7.);
      if ((lambda.z() < lambdaSelections.LambdaMinZ) || (lambda.z() > lambdaSelections.LambdaMaxZ))
        return false;

      histos.fill(HIST("LambdaSel/hSelectionStatistics"), 8.);
      if (TMath::Abs(lambda.dcaV0daughters()) > lambdaSelections.LambdaMaxDCAV0Dau)
        return false;

      histos.fill(HIST("LambdaSel/hSelectionStatistics"), 9.);
      if ((lambda.qtarm() < lambdaSelections.LambdaMinQt) || (lambda.qtarm() > lambdaSelections.LambdaMaxQt))
        return false;

      if ((TMath::Abs(lambda.alpha()) < lambdaSelections.LambdaMinAlpha) || (TMath::Abs(lambda.alpha()) > lambdaSelections.LambdaMaxAlpha))
        return false;

      histos.fill(HIST("LambdaSel/hSelectionStatistics"), 10.);
      if (lambda.v0cosPA() < lambdaSelections.LambdaMinv0cospa)
        return false;

      auto posTrackLambda = lambda.template posTrackExtra_as<dauTracks>();
      auto negTrackLambda = lambda.template negTrackExtra_as<dauTracks>();

      histos.fill(HIST("LambdaSel/hSelectionStatistics"), 11.);
      if ((posTrackLambda.tpcCrossedRows() < lambdaSelections.LambdaMinTPCCrossedRows) || (negTrackLambda.tpcCrossedRows() < lambdaSelections.LambdaMinTPCCrossedRows))
        return false;

      // MinITSCls
      bool posIsFromAfterburner = posTrackLambda.itsChi2PerNcl() < 0;
      bool negIsFromAfterburner = negTrackLambda.itsChi2PerNcl() < 0;
      histos.fill(HIST("LambdaSel/hSelectionStatistics"), 12.);
      if (posTrackLambda.itsNCls() < lambdaSelections.LambdaMinITSclusters && (!lambdaSelections.LambdaRejectPosITSafterburner || posIsFromAfterburner))
        return false;
      if (negTrackLambda.itsNCls() < lambdaSelections.LambdaMinITSclusters && (!lambdaSelections.LambdaRejectNegITSafterburner || negIsFromAfterburner))
        return false;

      histos.fill(HIST("LambdaSel/hSelectionStatistics"), 13.);
      float fLambdaLifeTime = lambda.distovertotmom(collision.posX(), collision.posY(), collision.posZ()) * o2::constants::physics::MassLambda0;
      if (fLambdaLifeTime > lambdaSelections.LambdaMaxLifeTime)
        return false;

      histos.fill(HIST("LambdaSel/hSelectionStatistics"), 14.);
    }

    return true;
  }

  template <typename TV0Object, typename TCollision>
  bool processKShortCandidate(TV0Object const& kshort, TCollision const& collision)
  {
    // Optional MC selection
    if (kshortSelections.doMCAssociation) {
      if constexpr (requires { kshort.motherMCPartId(); }) {
        if (!kshort.has_v0MCCore())
          return false;

        auto kshortMC = kshort.template v0MCCore_as<soa::Join<aod::V0MCCores, aod::V0MCCollRefs>>();
        if (TMath::Abs(kshortMC.pdgCode()) != PDG_t::kK0Short)
          return false;
      }
    }

    // V0 type selection
    if (kshort.v0Type() != 1)
      return false;

    if (useMLScores) {
      // if (kshort.k0ShortBDTScore() <= kshortSelections.KShort_MLThreshold)
      return false;

    } else {
      // KShort basic selection criteria:
      histos.fill(HIST("KShortSel/hSelectionStatistics"), 1.);
      if ((TMath::Abs(kshort.mK0Short() - o2::constants::physics::MassK0Short) > kshortSelections.KShortWindow) && kshortSelections.KShortWindow > 0)
        return false;

      histos.fill(HIST("KShortSel/hSelectionStatistics"), 2.);
      if ((kshort.yK0Short() < kshortSelections.KShortMinRapidity) || (kshort.yK0Short() > kshortSelections.KShortMaxRapidity))
        return false;

      histos.fill(HIST("KShortSel/hSelectionStatistics"), 3.);
      if ((kshort.negativeeta() < kshortSelections.KShortDauEtaMin) || (kshort.negativeeta() > kshortSelections.KShortDauEtaMax))
        return false;

      histos.fill(HIST("KShortSel/hSelectionStatistics"), 4.);
      if ((kshort.positiveeta() < kshortSelections.KShortDauEtaMin) || (kshort.positiveeta() > kshortSelections.KShortDauEtaMax))
        return false;

      histos.fill(HIST("KShortSel/hSelectionStatistics"), 5.);
      if ((TMath::Abs(kshort.dcapostopv()) < kshortSelections.KShortMinDCAPosToPv) || (TMath::Abs(kshort.dcanegtopv()) < kshortSelections.KShortMinDCANegToPv))
        return false;

      histos.fill(HIST("KShortSel/hSelectionStatistics"), 6.);
      if ((kshort.v0radius() < kshortSelections.KShortMinv0radius) || (kshort.v0radius() > kshortSelections.KShortMaxv0radius))
        return false;

      histos.fill(HIST("KShortSel/hSelectionStatistics"), 7.);
      if ((kshort.z() < kshortSelections.KShortMinZ) || (kshort.z() > kshortSelections.KShortMaxZ))
        return false;

      histos.fill(HIST("KShortSel/hSelectionStatistics"), 8.);
      if (TMath::Abs(kshort.dcaV0daughters()) > kshortSelections.KShortMaxDCAV0Dau)
        return false;

      histos.fill(HIST("KShortSel/hSelectionStatistics"), 9.);

      if (kshort.qtarm() < kshortSelections.KShortArmenterosCoefficient * TMath::Abs(kshort.alpha()))
        return false;

      histos.fill(HIST("KShortSel/hSelectionStatistics"), 10.);
      if (kshort.v0cosPA() < kshortSelections.KShortMinv0cospa)
        return false;

      auto posTrackKShort = kshort.template posTrackExtra_as<dauTracks>();
      auto negTrackKShort = kshort.template negTrackExtra_as<dauTracks>();

      histos.fill(HIST("KShortSel/hSelectionStatistics"), 11.);
      if ((posTrackKShort.tpcCrossedRows() < kshortSelections.KShortMinTPCCrossedRows) || (negTrackKShort.tpcCrossedRows() < kshortSelections.KShortMinTPCCrossedRows))
        return false;

      // MinITSCls
      bool posIsFromAfterburner = posTrackKShort.itsChi2PerNcl() < 0;
      bool negIsFromAfterburner = negTrackKShort.itsChi2PerNcl() < 0;

      histos.fill(HIST("KShortSel/hSelectionStatistics"), 12.);
      if (posTrackKShort.itsNCls() < kshortSelections.KShortMinITSclusters && (!kshortSelections.KShortRejectPosITSafterburner || posIsFromAfterburner))
        return false;
      if (negTrackKShort.itsNCls() < kshortSelections.KShortMinITSclusters && (!kshortSelections.KShortRejectNegITSafterburner || negIsFromAfterburner))
        return false;

      histos.fill(HIST("KShortSel/hSelectionStatistics"), 13.);
      float fKShortLifeTime = kshort.distovertotmom(collision.posX(), collision.posY(), collision.posZ()) * o2::constants::physics::MassK0Short;
      if (fKShortLifeTime > kshortSelections.KShortMaxLifeTime)
        return false;

      histos.fill(HIST("KShortSel/hSelectionStatistics"), 14.);
      if (((TMath::Abs(posTrackKShort.tpcNSigmaPi()) > kshortSelections.KShortMaxTPCNSigmas) ||
           (TMath::Abs(negTrackKShort.tpcNSigmaPi()) > kshortSelections.KShortMaxTPCNSigmas)))
        return false;

      histos.fill(HIST("KShortSel/hSelectionStatistics"), 15.);
    }
    return true;
  }

  //_______________________________________________
  // Build pi0 candidate for QA
  template <typename TV0Object, typename TCollision, typename TMCParticles>
  bool buildPi0(TV0Object const& gamma1, TV0Object const& gamma2, TCollision const& collision, TMCParticles const& mcparticles)
  {
    //_______________________________________________
    // Check if both V0s are made of the same tracks
    if (gamma1.posTrackExtraId() == gamma2.posTrackExtraId() ||
        gamma1.negTrackExtraId() == gamma2.negTrackExtraId()) {
      return false;
    }

    //_______________________________________________
    // Calculate pi0 properties
    std::array<float, 3> pVecGamma1{gamma1.px(), gamma1.py(), gamma1.pz()};
    std::array<float, 3> pVecGamma2{gamma2.px(), gamma2.py(), gamma2.pz()};
    std::array arrpi0{pVecGamma1, pVecGamma2};
    float pi0Mass = RecoDecay::m(arrpi0, std::array{o2::constants::physics::MassPhoton, o2::constants::physics::MassPhoton});
    float pi0Y = RecoDecay::y(std::array{gamma1.px() + gamma2.px(), gamma1.py() + gamma2.py(), gamma1.pz() + gamma2.pz()}, o2::constants::physics::MassPi0);

    //_______________________________________________
    // Pi0-specific selections:
    if (TMath::Abs(pi0Y) > Pi0MaxRap)
      return false;

    if (TMath::Abs(pi0Mass - o2::constants::physics::MassPi0) > Pi0MassWindow)
      return false;

    // Fill optional tables for QA
    // Define the table!
    auto posTrackGamma1 = gamma1.template posTrackExtra_as<dauTracks>();
    auto negTrackGamma1 = gamma1.template negTrackExtra_as<dauTracks>();
    auto posTrackGamma2 = gamma2.template posTrackExtra_as<dauTracks>();
    auto negTrackGamma2 = gamma2.template negTrackExtra_as<dauTracks>();

    // Calculate Pi0 topological info
    auto pi0TopoInfo = propagateV0PairToDCA(gamma1, gamma2);

    // Check if MC data and populate corresponding table
    if constexpr (requires { gamma1.motherMCPartId(); gamma2.motherMCPartId(); }) {
      auto pi0MCInfo = getV0PairMCInfo(gamma1, gamma2, collision, mcparticles);

      pi0coresmc(pi0MCInfo.V0PairMCRadius, pi0MCInfo.V0PairPDGCode, pi0MCInfo.V0PairPDGCodeMother, pi0MCInfo.V0PairMCProcess, pi0MCInfo.fV0PairProducedByGenerator,
                 pi0MCInfo.V01MCpx, pi0MCInfo.V01MCpy, pi0MCInfo.V01MCpz,
                 pi0MCInfo.fIsV01Primary, pi0MCInfo.V01PDGCode, pi0MCInfo.V01PDGCodeMother, pi0MCInfo.fIsV01CorrectlyAssign,
                 pi0MCInfo.V02MCpx, pi0MCInfo.V02MCpy, pi0MCInfo.V02MCpz,
                 pi0MCInfo.fIsV02Primary, pi0MCInfo.V02PDGCode, pi0MCInfo.V02PDGCodeMother, pi0MCInfo.fIsV02CorrectlyAssign);
    }

    pi0cores(pi0TopoInfo.position[0], pi0TopoInfo.position[1], pi0TopoInfo.position[2], pi0TopoInfo.daughterDCA, pi0TopoInfo.cosPA,
             gamma1.px(), gamma1.py(), gamma1.pz(),
             gamma1.mGamma(), gamma1.qtarm(), gamma1.alpha(), gamma1.dcapostopv(), gamma1.dcanegtopv(), gamma1.dcaV0daughters(),
             gamma1.negativeeta(), gamma1.positiveeta(), gamma1.v0cosPA(), gamma1.v0radius(), gamma1.z(),
             posTrackGamma1.tpcCrossedRows(), negTrackGamma1.tpcCrossedRows(), posTrackGamma1.tpcNSigmaEl(), negTrackGamma1.tpcNSigmaEl(), gamma1.v0Type(),
             gamma2.px(), gamma2.py(), gamma2.pz(),
             gamma2.mGamma(), gamma2.qtarm(), gamma2.alpha(), gamma2.dcapostopv(), gamma2.dcanegtopv(), gamma2.dcaV0daughters(),
             gamma2.negativeeta(), gamma2.positiveeta(), gamma2.v0cosPA(), gamma2.v0radius(), gamma2.z(),
             posTrackGamma2.tpcCrossedRows(), negTrackGamma2.tpcCrossedRows(), posTrackGamma2.tpcNSigmaEl(), negTrackGamma2.tpcNSigmaEl(), gamma2.v0Type());

    pi0coresRefs(collision.globalIndex());

    return true;
  }

  //_______________________________________________
  // Build pi0 candidate for QA
  template <typename TV0Object, typename TCollision>
  bool buildPi0ForXi0(TV0Object const& gamma1, TV0Object const& gamma2, TCollision const& collision, V0PairTopoInfo& info)
  {
    //_______________________________________________
    // Check if both V0s are made of the same tracks
    if (gamma1.posTrackExtraId() == gamma2.posTrackExtraId() ||
        gamma1.negTrackExtraId() == gamma2.negTrackExtraId()) {
      return false;
    }

    //_______________________________________________
    // Calculate pi0 properties
    const std::array<float, 3> vtxGamma1 = {gamma1.x(), gamma1.y(), gamma1.z()};
    const std::array<float, 3> vtxGamma2 = {gamma2.x(), gamma2.y(), gamma2.z()};

    const std::array<float, 3> momGamma1 = {gamma1.px(), gamma1.py(), gamma1.pz()};
    const std::array<float, 3> momGamma2 = {gamma2.px(), gamma2.py(), gamma2.pz()};

    const std::array<float, 21> covGamma1 = {999.};
    const std::array<float, 21> covGamma2 = {999.};

    std::array<float, 3> pVecGamma1{gamma1.px(), gamma1.py(), gamma1.pz()};
    std::array<float, 3> pVecGamma2{gamma2.px(), gamma2.py(), gamma2.pz()};
    std::array arrpi0{pVecGamma1, pVecGamma2};
    info.pi0Mass = RecoDecay::m(arrpi0, std::array{o2::constants::physics::MassPhoton, o2::constants::physics::MassPhoton});
    info.pi0Y = RecoDecay::y(std::array{gamma1.px() + gamma2.px(), gamma1.py() + gamma2.py(), gamma1.pz() + gamma2.pz()}, o2::constants::physics::MassPi0);

    info.v01Index = gamma1.globalIndex();
    info.v02Index = gamma2.globalIndex();

    //_______________________________________________
    // Pi0-specific selections:
    if (std::abs(info.pi0Y) > cascadeSelections.maxPi0Rapidity)
      return false;

    if (std::abs(info.pi0Mass - o2::constants::physics::MassPi0) > cascadeSelections.massPi0Window)
      return false;

    o2::track::TrackParCov gammaTrack1(vtxGamma1, momGamma1, covGamma1, 0, true);
    gammaTrack1.setAbsCharge(0);
    gammaTrack1.setPID(o2::track::PID::Photon);
    o2::track::TrackParCov gammaTrack2(vtxGamma2, momGamma2, covGamma2, 0, true);
    gammaTrack2.setAbsCharge(0);
    gammaTrack2.setPID(o2::track::PID::Photon);

    // First build Pi0 to select secondary pi0s
    int nCandPi0 = 0;
    try {
      nCandPi0 = fitter2Prongs.process(gammaTrack1, gammaTrack2);
    } catch (...) {
      return false;
    }
    if (nCandPi0 == 0) {
      return false;
    }

    fitter2Prongs.propagateTracksToVertex(); // propagate e and K to D vertex
    if (!fitter2Prongs.isPropagateTracksToVertexDone()) {
      return false;
    }

    info.daughterDCA = TMath::Sqrt(fitter2Prongs.getChi2AtPCACandidate());

    if (info.daughterDCA > cascadeSelections.dcaPi0daughters) {
      return false;
    }

    // get decay vertex coordinates
    const auto& vtxPi0 = fitter2Prongs.getPCACandidate();
    for (int i = 0; i < 3; i++) {
      info.position[i] = vtxPi0[i];
    }
    if (std::hypot(info.position[0], info.position[1]) < cascadeSelections.radiusPi0) {
      return false;
    }

    float x = vtxPi0[0];
    float y = vtxPi0[1];
    float z = vtxPi0[2];
    float px = pVecGamma1[0] + pVecGamma2[0];
    float py = pVecGamma1[1] + pVecGamma2[1];
    float pz = pVecGamma1[2] + pVecGamma2[2];
    info.dcaPi0ToPV = std::sqrt((std::pow((collision.posY() - y) * pz - (collision.posZ() - z) * py, 2) + std::pow((collision.posX() - x) * pz - (collision.posZ() - z) * px, 2) + std::pow((collision.posX() - x) * py - (collision.posY() - y) * px, 2)) / (px * px + py * py + pz * pz));
    if (info.dcaPi0ToPV < cascadeSelections.dcaPi0ToPV) {
      return false;
    }

    histos.fill(HIST("Xi0Sel/hPi0Mass"), info.pi0Mass);

    return true;
  }

  //_______________________________________________
  // Build Xi0 candidate for analysis
  template <typename TV0Object, typename TCollision, typename TMCParticles>
  bool buildXi0(TV0Object const& gamma1, TV0Object const& gamma2, TV0Object const& lambda, V0PairTopoInfo& pi0Info, TCollision const& collision, TMCParticles const& mcparticles)
  {
    Xi0Info cascade;
    //_______________________________________________
    // Check if the 3 V0s are made of the same tracks
    if (gamma1.posTrackExtraId() == gamma2.posTrackExtraId() ||
        gamma1.negTrackExtraId() == gamma2.negTrackExtraId() ||
        gamma1.posTrackExtraId() == lambda.posTrackExtraId() ||
        gamma1.negTrackExtraId() == lambda.negTrackExtraId() ||
        gamma2.posTrackExtraId() == lambda.posTrackExtraId() ||
        gamma2.negTrackExtraId() == lambda.negTrackExtraId()) {
      return false;
    }

    const std::array<float, 3> vtxGamma1 = {gamma1.x(), gamma1.y(), gamma1.z()};
    const std::array<float, 3> vtxGamma2 = {gamma2.x(), gamma2.y(), gamma2.z()};
    const std::array<float, 3> vtxLambda = {lambda.x(), lambda.y(), lambda.z()};

    const std::array<float, 3> momGamma1 = {gamma1.px(), gamma1.py(), gamma1.pz()};
    const std::array<float, 3> momGamma2 = {gamma2.px(), gamma2.py(), gamma2.pz()};
    const std::array<float, 3> momLambda = {lambda.px(), lambda.py(), lambda.pz()};

    const std::array<float, 21> covGamma1 = {999.};
    const std::array<float, 21> covGamma2 = {999.};
    const std::array<float, 21> covLambda = {999.};

    o2::track::TrackParCov gammaTrack1(vtxGamma1, momGamma1, covGamma1, 0, true);
    gammaTrack1.setAbsCharge(0);
    gammaTrack1.setPID(o2::track::PID::Photon);
    o2::track::TrackParCov gammaTrack2(vtxGamma2, momGamma2, covGamma2, 0, true);
    gammaTrack2.setAbsCharge(0);
    gammaTrack2.setPID(o2::track::PID::Photon);
    o2::track::TrackParCov lambdaTrack(vtxLambda, momLambda, covLambda, 0, true);
    lambdaTrack.setAbsCharge(0);
    lambdaTrack.setPID(o2::track::PID::Lambda);

    // build Xi0 --> pi0 Lambda --> gamma gamma Lambda
    int nCandXi0 = 0;
    try {
      nCandXi0 = fitter3Prongs.process(gammaTrack1, gammaTrack2, lambdaTrack);
    } catch (...) {
      return false;
    }
    if (nCandXi0 == 0) {
      return false;
    }

    fitter3Prongs.propagateTracksToVertex(); // propagate e and K to D vertex
    if (!fitter3Prongs.isPropagateTracksToVertexDone()) {
      return false;
    }

    auto lGamma1Track = fitter3Prongs.getTrack(0);
    auto lGamma2Track = fitter3Prongs.getTrack(1);
    auto lLambdaTrack = fitter3Prongs.getTrack(2);

    cascade.cascadeDaughterDCA = TMath::Sqrt(fitter3Prongs.getChi2AtPCACandidate());
    if (cascade.cascadeDaughterDCA > cascadeSelections.dcaCascadeDaughters) {
      return false;
    }

    cascade.pi0DaughterDCA = pi0Info.daughterDCA;

    lGamma1Track.getPxPyPzGlo(cascade.gamma1Momentum);
    lGamma2Track.getPxPyPzGlo(cascade.gamma2Momentum);
    lLambdaTrack.getPxPyPzGlo(cascade.lambdaMomentum);
    // get decay vertex coordinates
    const auto& vtx = fitter3Prongs.getPCACandidate();
    for (int i = 0; i < 3; i++) {
      cascade.cascadePosition[i] = vtx[i];
    }
    if (std::hypot(cascade.cascadePosition[0], cascade.cascadePosition[1]) < cascadeSelections.radiusCascade) {
      return false;
    }

    cascade.pi0Position[0] = pi0Info.position[0];
    cascade.pi0Position[1] = pi0Info.position[1];
    cascade.pi0Position[2] = pi0Info.position[2];

    double cosPA = RecoDecay::cpa(
      std::array{collision.posX(), collision.posY(), collision.posZ()},
      std::array{cascade.cascadePosition[0], cascade.cascadePosition[1], cascade.cascadePosition[2]},
      std::array{cascade.gamma1Momentum[0] + cascade.gamma2Momentum[0] + cascade.lambdaMomentum[0],
                 cascade.gamma1Momentum[1] + cascade.gamma2Momentum[1] + cascade.lambdaMomentum[1],
                 cascade.gamma1Momentum[2] + cascade.gamma2Momentum[2] + cascade.lambdaMomentum[2]});
    if (cosPA < cascadeSelections.cosPACascade) {
      return false;
    }

    // Calculate DCAxy of the cascade (with bending)
    auto lCascadeTrack = fitter3Prongs.createParentTrackParCov();
    lCascadeTrack.setAbsCharge(0);                 // to be sure
    lCascadeTrack.setPID(o2::track::PID::XiMinus); // FIXME: not OK for omegas
    std::array<float, 2> dcaInfo{999.f, 999.f};

    o2::base::Propagator::Instance()->propagateToDCABxByBz({collision.posX(), collision.posY(), collision.posZ()}, lCascadeTrack, 2.f, fitter3Prongs.getMatCorrType(), &dcaInfo);
    cascade.cascadeDCAxy = dcaInfo[0];
    cascade.cascadeDCAz = dcaInfo[1];

    // Populate information
    // cascadecandidate.v0Id = v0index.globalIndex();
    cascade.collisionId = collision.globalIndex();
    cascade.gamma1Index = gamma1.globalIndex();
    cascade.gamma2Index = gamma2.globalIndex();
    cascade.lambdaIndex = lambda.globalIndex();

    std::array<float, 3> momPi0{gamma1.px() + gamma2.px(), gamma1.py() + gamma2.py(), gamma1.pz() + gamma2.pz()};
    auto arrMom = std::array{momPi0, momLambda};
    cascade.xi0Mass = RecoDecay::m(arrMom, std::array{o2::constants::physics::MassPi0, o2::constants::physics::MassLambda0});

    // Calculate position covariance matrix
    auto covVtxV = fitter3Prongs.calcPCACovMatrix(0);
    // std::array<float, 6> positionCovariance;
    float positionCovariance[6];
    positionCovariance[0] = covVtxV(0, 0);
    positionCovariance[1] = covVtxV(1, 0);
    positionCovariance[2] = covVtxV(1, 1);
    positionCovariance[3] = covVtxV(2, 0);
    positionCovariance[4] = covVtxV(2, 1);
    positionCovariance[5] = covVtxV(2, 2);
    // store momentum covariance matrix
    std::array<float, 21> covTgamma1 = {0.};
    std::array<float, 21> covTgamma2 = {0.};
    std::array<float, 21> covTlambda = {0.};
    // std::array<float, 6> momentumCovariance;
    lGamma1Track.getCovXYZPxPyPzGlo(covTgamma1);
    lGamma2Track.getCovXYZPxPyPzGlo(covTgamma2);
    lLambdaTrack.getCovXYZPxPyPzGlo(covTlambda);
    constexpr int MomInd[6] = {9, 13, 14, 18, 19, 20}; // cov matrix elements for momentum component
    for (int i = 0; i < 21; i++) {
      cascade.covariance[i] = 0.0f;
    }
    for (int i = 0; i < 6; i++) {
      cascade.covariance[i] = positionCovariance[i];
      cascade.covariance[MomInd[i]] = covTgamma1[MomInd[i]] + covTgamma2[MomInd[i]] + covTlambda[MomInd[i]];
    }

    // Check if MC data and populate corresponding table
    if constexpr (requires { collision.straMCCollisionId(); gamma1.motherMCPartId(); gamma2.motherMCPartId(); lambda.motherMCPartId(); }) {
      auto xi0MCInfo = getXi0MCInfo(gamma1, gamma2, lambda, mcparticles);

      xi0mccores(xi0MCInfo.gamma1MCpx, xi0MCInfo.gamma1MCpy, xi0MCInfo.gamma1MCpz,
                 xi0MCInfo.gamma1IsPhysicalPrimary, xi0MCInfo.gamma1PDGCodePos, xi0MCInfo.gamma1PDGCodeNeg, xi0MCInfo.gamma1PDGCode, xi0MCInfo.gamma1PDGCodeMother,
                 xi0MCInfo.gamma2MCpx, xi0MCInfo.gamma2MCpy, xi0MCInfo.gamma2MCpz,
                 xi0MCInfo.gamma2IsPhysicalPrimary, xi0MCInfo.gamma2PDGCodePos, xi0MCInfo.gamma2PDGCodeNeg, xi0MCInfo.gamma2PDGCode, xi0MCInfo.gamma2PDGCodeMother,
                 xi0MCInfo.lambdaMCpx, xi0MCInfo.lambdaMCpy, xi0MCInfo.lambdaMCpz,
                 xi0MCInfo.lambdaIsPhysicalPrimary, xi0MCInfo.lambdaPDGCodePos, xi0MCInfo.lambdaPDGCodeNeg, xi0MCInfo.lambdaPDGCode, xi0MCInfo.lambdaPDGCodeMother,
                 xi0MCInfo.pi0X, xi0MCInfo.pi0Y, xi0MCInfo.pi0Z, xi0MCInfo.pi0IsPhysicalPrimary, xi0MCInfo.pi0MCProcess, xi0MCInfo.pi0PDGCode,
                 xi0MCInfo.xi0X, xi0MCInfo.xi0Y, xi0MCInfo.xi0Z, xi0MCInfo.xi0IsPhysicalPrimary, xi0MCInfo.xi0MCProcess, xi0MCInfo.xi0PDGCode, xi0MCInfo.xi0PDGCodeMother);

      xi0mcIndices(xi0MCInfo.gamma1Index, xi0MCInfo.gamma2Index, xi0MCInfo.lambdaIndex);

      int mcCollisionIndex = -1;
      if (collision.has_straMCCollision()) {
        auto mcCollision = collision.template straMCCollision_as<soa::Join<aod::StraMCCollisions, aod::StraMCCollMults>>();
        mcCollisionIndex = mcCollision.globalIndex();
      }
      xi0mccollRefs(mcCollisionIndex);
    }

    xi0cores(cascade.cascadePosition[0], cascade.cascadePosition[1], cascade.cascadePosition[2],
             cascade.pi0Position[0], cascade.pi0Position[1], cascade.pi0Position[2],
             vtxLambda[0], vtxLambda[1], vtxLambda[2],
             cascade.cascadeDaughterDCA, cascade.pi0DaughterDCA, cascade.cascadeDCAxy, cascade.cascadeDCAz,
             cascade.gamma1Momentum[0], cascade.gamma1Momentum[1], cascade.gamma1Momentum[2],
             cascade.gamma2Momentum[0], cascade.gamma2Momentum[1], cascade.gamma2Momentum[2],
             cascade.lambdaMomentum[0], cascade.lambdaMomentum[1], cascade.lambdaMomentum[2]);

    xi0Indices(cascade.gamma1Index, cascade.gamma2Index, cascade.lambdaIndex);

    xi0collRefs(collision.globalIndex());

    histos.fill(HIST("Xi0Sel/hXi0Mass"), cascade.xi0Mass);

    return true;
  }

  //_______________________________________________
  // Build sigma0 candidate with PCM photons
  template <typename TV0Object, typename TCollision, typename TMCParticles>
  bool buildPCMSigma0(TV0Object const& lambda, TV0Object const& gamma, TCollision const& collision, TMCParticles const& mcparticles)
  {
    //_______________________________________________
    // Same index rejection
    if (gamma.globalIndex() == lambda.globalIndex())
      return false;

    // Checking if both V0s are made of the very same tracks
    if (gamma.posTrackExtraId() == lambda.posTrackExtraId() ||
        gamma.negTrackExtraId() == lambda.negTrackExtraId() ||
        gamma.posTrackExtraId() == lambda.negTrackExtraId() ||
        gamma.negTrackExtraId() == lambda.posTrackExtraId()) {
      return false;
    }

    //_______________________________________________
    // Sigma0 pre-selections
    std::array<float, 3> pVecPhotons{gamma.px(), gamma.py(), gamma.pz()};
    std::array<float, 3> pVecLambda{lambda.px(), lambda.py(), lambda.pz()};

    auto arrMom = std::array{pVecPhotons, pVecLambda};
    float sigmaMass = RecoDecay::m(arrMom, std::array{o2::constants::physics::MassPhoton, o2::constants::physics::MassLambda0});
    float sigmaY = -999.f;
    float TheoreticalMass = doLambdaStar ? o2::constants::physics::MassLambda1520 : o2::constants::physics::MassSigma0;

    if constexpr (requires { gamma.pxMC(); lambda.pxMC(); }) // If MC
      sigmaY = RecoDecay::y(std::array{gamma.pxMC() + lambda.pxMC(), gamma.pyMC() + lambda.pyMC(), gamma.pzMC() + lambda.pzMC()}, TheoreticalMass);
    else // If DATA
      sigmaY = RecoDecay::y(std::array{gamma.px() + lambda.px(), gamma.py() + lambda.py(), gamma.pz() + lambda.pz()}, TheoreticalMass);

    histos.fill(HIST("SigmaSel/hSelectionStatistics"), 1.);
    if (TMath::Abs(sigmaMass - TheoreticalMass) > Sigma0Window)
      return false;

    histos.fill(HIST("SigmaSel/hSelectionStatistics"), 2.);
    if (TMath::Abs(sigmaY) > SigmaMaxRap)
      return false;

    histos.fill(HIST("SigmaSel/hSigmaMassSelected"), sigmaMass);
    histos.fill(HIST("SigmaSel/hSelectionStatistics"), 3.);
    //_______________________________________________
    // Calculate properties & Fill tables

    // Sigma0 topological info
    auto sigma0TopoInfo = propagateV0PairToDCA(gamma, lambda);

    sigma0cores(gamma.globalIndex(), lambda.globalIndex(), sigma0TopoInfo.position[0], sigma0TopoInfo.position[1], sigma0TopoInfo.position[2], sigma0TopoInfo.daughterDCA,
                gamma.px(), gamma.py(), gamma.pz(), gamma.mGamma(), lambda.px(), lambda.py(), lambda.pz(), lambda.mLambda(), lambda.mAntiLambda());

    // MC properties
    if constexpr (requires { gamma.motherMCPartId(); lambda.motherMCPartId(); }) {
      auto sigma0MCInfo = getV0PairMCInfo(gamma, lambda, collision, mcparticles);

      sigma0mccores(sigma0MCInfo.V0PairMCParticleID, sigma0MCInfo.V0PairMCRadius, sigma0MCInfo.V0PairPDGCode, sigma0MCInfo.V0PairPDGCodeMother, sigma0MCInfo.V0PairMCProcess, sigma0MCInfo.fV0PairProducedByGenerator,
                    sigma0MCInfo.V01MCpx, sigma0MCInfo.V01MCpy, sigma0MCInfo.V01MCpz, sigma0MCInfo.EMCalClusterAmplitude,
                    sigma0MCInfo.V01PDGCodePos, sigma0MCInfo.V01PDGCodeNeg, sigma0MCInfo.fIsV01Primary, sigma0MCInfo.V01PDGCode, sigma0MCInfo.V01PDGCodeMother, sigma0MCInfo.fIsV01CorrectlyAssign,
                    sigma0MCInfo.V02MCpx, sigma0MCInfo.V02MCpy, sigma0MCInfo.V02MCpz,
                    sigma0MCInfo.V02PDGCodePos, sigma0MCInfo.V02PDGCodeNeg, sigma0MCInfo.fIsV02Primary, sigma0MCInfo.V02PDGCode, sigma0MCInfo.V02PDGCodeMother, sigma0MCInfo.fIsV02CorrectlyAssign);
    }

    // Sigma0s -> stracollisions link
    histos.fill(HIST("SigmaSel/hSigma0DauDeltaIndex"), gamma.globalIndex() - lambda.globalIndex());
    sigma0CollRefs(collision.globalIndex());

    //_______________________________________________
    // Photon extra properties
    auto posTrackGamma = gamma.template posTrackExtra_as<dauTracks>();
    auto negTrackGamma = gamma.template negTrackExtra_as<dauTracks>();

    uint8_t fPhotonPosTrackCode = ((uint8_t(posTrackGamma.hasTPC()) << hasTPC) |
                                   (uint8_t(posTrackGamma.hasITSTracker()) << hasITSTracker) |
                                   (uint8_t(posTrackGamma.hasITSAfterburner()) << hasITSAfterburner) |
                                   (uint8_t(posTrackGamma.hasTRD()) << hasTRD) |
                                   (uint8_t(posTrackGamma.hasTOF()) << hasTOF));

    uint8_t fPhotonNegTrackCode = ((uint8_t(negTrackGamma.hasTPC()) << hasTPC) |
                                   (uint8_t(negTrackGamma.hasITSTracker()) << hasITSTracker) |
                                   (uint8_t(negTrackGamma.hasITSAfterburner()) << hasITSAfterburner) |
                                   (uint8_t(negTrackGamma.hasTRD()) << hasTRD) |
                                   (uint8_t(negTrackGamma.hasTOF()) << hasTOF));

    sigmaPhotonExtras(gamma.qtarm(), gamma.alpha(), gamma.v0cosPA(), gamma.dcaV0daughters(), gamma.dcanegtopv(), gamma.dcapostopv(), gamma.v0radius(), gamma.z(),
                      posTrackGamma.tpcNSigmaEl(), negTrackGamma.tpcNSigmaEl(), posTrackGamma.tpcCrossedRows(), negTrackGamma.tpcCrossedRows(),
                      gamma.positiveeta(), gamma.negativeeta(), gamma.psipair(), posTrackGamma.itsNCls(), negTrackGamma.itsNCls(), posTrackGamma.itsChi2PerNcl(), negTrackGamma.itsChi2PerNcl(),
                      fPhotonPosTrackCode, fPhotonNegTrackCode, gamma.v0Type());

    //_______________________________________________
    // Lambda extra properties
    auto posTrackLambda = lambda.template posTrackExtra_as<dauTracks>();
    auto negTrackLambda = lambda.template negTrackExtra_as<dauTracks>();

    uint8_t fLambdaPosTrackCode = ((uint8_t(posTrackLambda.hasTPC()) << hasTPC) |
                                   (uint8_t(posTrackLambda.hasITSTracker()) << hasITSTracker) |
                                   (uint8_t(posTrackLambda.hasITSAfterburner()) << hasITSAfterburner) |
                                   (uint8_t(posTrackLambda.hasTRD()) << hasTRD) |
                                   (uint8_t(posTrackLambda.hasTOF()) << hasTOF));

    uint8_t fLambdaNegTrackCode = ((uint8_t(negTrackLambda.hasTPC()) << hasTPC) |
                                   (uint8_t(negTrackLambda.hasITSTracker()) << hasITSTracker) |
                                   (uint8_t(negTrackLambda.hasITSAfterburner()) << hasITSAfterburner) |
                                   (uint8_t(negTrackLambda.hasTRD()) << hasTRD) |
                                   (uint8_t(negTrackLambda.hasTOF()) << hasTOF));

    float fLambdaLifeTime = lambda.distovertotmom(collision.posX(), collision.posY(), collision.posZ()) * o2::constants::physics::MassLambda0;
    float fLambdaPrTOFNSigma = -999.f;
    float fLambdaPiTOFNSigma = -999.f;
    float fALambdaPrTOFNSigma = -999.f;
    float fALambdaPiTOFNSigma = -999.f;

    if constexpr (requires { lambda.tofNSigmaLaPr(); }) { // If TOF info avaiable
      fLambdaPrTOFNSigma = lambda.tofNSigmaLaPr();
      fLambdaPiTOFNSigma = lambda.tofNSigmaLaPi();
      fALambdaPrTOFNSigma = lambda.tofNSigmaALaPr();
      fALambdaPiTOFNSigma = lambda.tofNSigmaALaPi();
    }

    sigmaLambdaExtras(lambda.qtarm(), lambda.alpha(), fLambdaLifeTime, lambda.v0radius(), lambda.v0cosPA(), lambda.dcaV0daughters(), lambda.dcanegtopv(), lambda.dcapostopv(),
                      posTrackLambda.tpcNSigmaPr(), posTrackLambda.tpcNSigmaPi(), negTrackLambda.tpcNSigmaPr(), negTrackLambda.tpcNSigmaPi(),
                      fLambdaPrTOFNSigma, fLambdaPiTOFNSigma, fALambdaPrTOFNSigma, fALambdaPiTOFNSigma,
                      posTrackLambda.tpcCrossedRows(), negTrackLambda.tpcCrossedRows(),
                      lambda.positiveeta(), lambda.negativeeta(),
                      posTrackLambda.itsNCls(), negTrackLambda.itsNCls(), posTrackLambda.itsChi2PerNcl(), negTrackLambda.itsChi2PerNcl(),
                      fLambdaPosTrackCode, fLambdaNegTrackCode, lambda.v0Type());

    return true;
  }

  // Build sigma0 candidate
  template <typename TV0Object, typename TEMCalClsObject, typename TCollision, typename TMCParticles>
  bool buildEMCalSigma0(TV0Object const& lambda, TEMCalClsObject const& gamma, TCollision const& collision, TMCParticles const& mcparticles, std::vector<bool> const& emcaltracksmatched)
  {
    // calculate pT for cluster assuming they are photons (so no mass)
    float gammapT = std::sqrt(gamma.energy() * gamma.energy()) / std::cosh(gamma.eta());

    // Momentum components
    float gammapx = gammapT * std::cos(gamma.phi());
    float gammapy = gammapT * std::sin(gamma.phi());
    float gammapz = gammapT * std::sinh(gamma.eta());

    //_______________________________________________
    // Sigma0 pre-selections
    std::array<float, 3> pVecPhotons{gammapx, gammapy, gammapz};
    std::array<float, 3> pVecLambda{lambda.px(), lambda.py(), lambda.pz()};

    auto arrMom = std::array{pVecPhotons, pVecLambda};
    float sigmaMass = RecoDecay::m(arrMom, std::array{o2::constants::physics::MassPhoton, o2::constants::physics::MassLambda0});
    float TheoreticalMass = doLambdaStar ? o2::constants::physics::MassLambda1520 : o2::constants::physics::MassSigma0;

    // N.B. At this stage, we are only using the reconstructed rapidity (ideally with a very loose cut)
    // A proper selection should be done in the sigmaanalysis
    float sigmaY = RecoDecay::y(std::array{gammapx + lambda.px(), gammapy + lambda.py(), gammapz + lambda.pz()}, TheoreticalMass);

    histos.fill(HIST("SigmaSel/hSelectionStatistics"), 1.);
    histos.fill(HIST("SigmaSel/hSigmaMassBeforeSel"), sigmaMass);
    if (TMath::Abs(sigmaMass - TheoreticalMass) > Sigma0Window)
      return false;

    histos.fill(HIST("SigmaSel/hSelectionStatistics"), 2.);
    if (TMath::Abs(sigmaY) > SigmaMaxRap)
      return false;

    histos.fill(HIST("SigmaSel/hSigmaMassSelected"), sigmaMass);
    histos.fill(HIST("SigmaSel/hSelectionStatistics"), 3.);

    //_______________________________________________
    // Calculate properties & Fill tables
    sigma0cores(gamma.globalIndex(), lambda.globalIndex(),
                0.0f, 0.0f, 0.0f, 0.0f, // N.B: Filling with dummy values for now
                gammapx, gammapy, gammapz, 0.0f,
                lambda.px(), lambda.py(), lambda.pz(), lambda.mLambda(), lambda.mAntiLambda());

    // MC properties
    if constexpr (requires { gamma.mcParticleIds(); lambda.motherMCPartId(); }) {

      auto sigma0MCInfo = getClusterV0PairMCInfo(gamma, lambda, collision, mcparticles);

      sigma0mccores(sigma0MCInfo.V0PairMCParticleID, sigma0MCInfo.V0PairMCRadius, sigma0MCInfo.V0PairPDGCode, sigma0MCInfo.V0PairPDGCodeMother, sigma0MCInfo.V0PairMCProcess, sigma0MCInfo.fV0PairProducedByGenerator,
                    sigma0MCInfo.V01MCpx, sigma0MCInfo.V01MCpy, sigma0MCInfo.V01MCpz, sigma0MCInfo.EMCalClusterAmplitude,
                    sigma0MCInfo.V01PDGCodePos, sigma0MCInfo.V01PDGCodeNeg, sigma0MCInfo.fIsV01Primary, sigma0MCInfo.V01PDGCode, sigma0MCInfo.V01PDGCodeMother, sigma0MCInfo.fIsV01CorrectlyAssign,
                    sigma0MCInfo.V02MCpx, sigma0MCInfo.V02MCpy, sigma0MCInfo.V02MCpz,
                    sigma0MCInfo.V02PDGCodePos, sigma0MCInfo.V02PDGCodeNeg, sigma0MCInfo.fIsV02Primary, sigma0MCInfo.V02PDGCode, sigma0MCInfo.V02PDGCodeMother, sigma0MCInfo.fIsV02CorrectlyAssign);
    }

    sigma0CollRefs(collision.globalIndex());

    //_______________________________________________
    // Photon extra properties
    bool hasAssociatedTrack = emcaltracksmatched[gamma.globalIndex()];
    sigmaEmCalPhotonExtras(gamma.id(), gamma.energy(), gamma.eta(), gamma.phi(),
                           gamma.m02(), gamma.m20(), gamma.nCells(), gamma.time(),
                           gamma.isExotic(), gamma.distanceToBadChannel(), gamma.nlm(), gamma.definition(), hasAssociatedTrack);

    //_______________________________________________
    // Lambda extra properties
    auto posTrackLambda = lambda.template posTrackExtra_as<dauTracks>();
    auto negTrackLambda = lambda.template negTrackExtra_as<dauTracks>();

    uint8_t fLambdaPosTrackCode = ((uint8_t(posTrackLambda.hasTPC()) << hasTPC) |
                                   (uint8_t(posTrackLambda.hasITSTracker()) << hasITSTracker) |
                                   (uint8_t(posTrackLambda.hasITSAfterburner()) << hasITSAfterburner) |
                                   (uint8_t(posTrackLambda.hasTRD()) << hasTRD) |
                                   (uint8_t(posTrackLambda.hasTOF()) << hasTOF));

    uint8_t fLambdaNegTrackCode = ((uint8_t(negTrackLambda.hasTPC()) << hasTPC) |
                                   (uint8_t(negTrackLambda.hasITSTracker()) << hasITSTracker) |
                                   (uint8_t(negTrackLambda.hasITSAfterburner()) << hasITSAfterburner) |
                                   (uint8_t(negTrackLambda.hasTRD()) << hasTRD) |
                                   (uint8_t(negTrackLambda.hasTOF()) << hasTOF));

    float fLambdaLifeTime = lambda.distovertotmom(collision.posX(), collision.posY(), collision.posZ()) * o2::constants::physics::MassLambda0;
    float fLambdaPrTOFNSigma = -999.f;
    float fLambdaPiTOFNSigma = -999.f;
    float fALambdaPrTOFNSigma = -999.f;
    float fALambdaPiTOFNSigma = -999.f;

    if constexpr (requires { lambda.tofNSigmaLaPr(); }) { // If TOF info avaiable
      fLambdaPrTOFNSigma = lambda.tofNSigmaLaPr();
      fLambdaPiTOFNSigma = lambda.tofNSigmaLaPi();
      fALambdaPrTOFNSigma = lambda.tofNSigmaALaPr();
      fALambdaPiTOFNSigma = lambda.tofNSigmaALaPi();
    }

    sigmaLambdaExtras(lambda.qtarm(), lambda.alpha(), fLambdaLifeTime, lambda.v0radius(), lambda.v0cosPA(), lambda.dcaV0daughters(), lambda.dcanegtopv(), lambda.dcapostopv(),
                      posTrackLambda.tpcNSigmaPr(), posTrackLambda.tpcNSigmaPi(), negTrackLambda.tpcNSigmaPr(), negTrackLambda.tpcNSigmaPi(),
                      fLambdaPrTOFNSigma, fLambdaPiTOFNSigma, fALambdaPrTOFNSigma, fALambdaPiTOFNSigma,
                      posTrackLambda.tpcCrossedRows(), negTrackLambda.tpcCrossedRows(),
                      lambda.positiveeta(), lambda.negativeeta(),
                      posTrackLambda.itsNCls(), negTrackLambda.itsNCls(), posTrackLambda.itsChi2PerNcl(), negTrackLambda.itsChi2PerNcl(),
                      fLambdaPosTrackCode, fLambdaNegTrackCode, lambda.v0Type());

    return true;
  }

  //_______________________________________________
  // Build kstar candidate
  template <typename TV0Object, typename TCollision, typename TMCParticles>
  bool buildKStar(TV0Object const& kshort, TV0Object const& gamma, TCollision const& collision, TMCParticles const& mcparticles)
  {

    //_______________________________________________
    // Checking if both V0s are made of the very same tracks
    if (gamma.posTrackExtraId() == kshort.posTrackExtraId() ||
        gamma.negTrackExtraId() == kshort.negTrackExtraId()) {
      return false;
    }

    //_______________________________________________
    // Kstar pre-selections
    std::array<float, 3> pVecPhotons{gamma.px(), gamma.py(), gamma.pz()};
    std::array<float, 3> pVecKShort{kshort.px(), kshort.py(), kshort.pz()};

    auto arrMom = std::array{pVecPhotons, pVecKShort};
    float kstarMass = RecoDecay::m(arrMom, std::array{o2::constants::physics::MassPhoton, o2::constants::physics::MassK0Short});
    float kstarY = -999.f;

    if constexpr (requires { gamma.pxMC(); kshort.pxMC(); }) // If MC
      kstarY = RecoDecay::y(std::array{gamma.pxMC() + kshort.pxMC(), gamma.pyMC() + kshort.pyMC(), gamma.pzMC() + kshort.pzMC()}, o2::constants::physics::MassK0Star892);
    else // If DATA
      kstarY = RecoDecay::y(std::array{gamma.px() + kshort.px(), gamma.py() + kshort.py(), gamma.pz() + kshort.pz()}, o2::constants::physics::MassK0Star892);

    histos.fill(HIST("KStarSel/hSelectionStatistics"), 1.);
    if (TMath::Abs(kstarMass - o2::constants::physics::MassK0Star892) > KStarWindow)
      return false;

    histos.fill(HIST("KStarSel/hSelectionStatistics"), 2.);
    if (TMath::Abs(kstarY) > KStarMaxRap)
      return false;

    histos.fill(HIST("KStarSel/hKStarMassSelected"), kstarMass);
    histos.fill(HIST("KStarSel/hSelectionStatistics"), 3.);

    auto kstarTopoInfo = propagateV0PairToDCA(gamma, kshort);

    kstarcores(gamma.globalIndex(), kshort.globalIndex(), kstarTopoInfo.position[0], kstarTopoInfo.position[1], kstarTopoInfo.position[2], kstarTopoInfo.daughterDCA,
               gamma.px(), gamma.py(), gamma.pz(), gamma.mGamma(), kshort.px(), kshort.py(), kshort.pz(), kshort.mK0Short());

    // MC properties
    if constexpr (requires { gamma.motherMCPartId(); kshort.motherMCPartId(); }) {
      auto kstarMCInfo = getV0PairMCInfo(gamma, kshort, collision, mcparticles);

      kstarmccores(kstarMCInfo.V0PairMCRadius, kstarMCInfo.V0PairPDGCode, kstarMCInfo.V0PairPDGCodeMother, kstarMCInfo.V0PairMCProcess, kstarMCInfo.fV0PairProducedByGenerator,
                   kstarMCInfo.V01MCpx, kstarMCInfo.V01MCpy, kstarMCInfo.V01MCpz,
                   kstarMCInfo.fIsV01Primary, kstarMCInfo.V01PDGCode, kstarMCInfo.V01PDGCodeMother, kstarMCInfo.V01PDGCodeGrandMother, kstarMCInfo.V01GlobalIndexGrandMother, kstarMCInfo.fIsV01CorrectlyAssign,
                   kstarMCInfo.V02MCpx, kstarMCInfo.V02MCpy, kstarMCInfo.V02MCpz,
                   kstarMCInfo.fIsV02Primary, kstarMCInfo.V02PDGCode, kstarMCInfo.V02PDGCodeMother, kstarMCInfo.V02PDGCodeGrandMother, kstarMCInfo.V02GlobalIndexGrandMother, kstarMCInfo.fIsV02CorrectlyAssign);
    }

    // KStar -> stracollisions link
    kstarCollRefs(collision.globalIndex());

    //_______________________________________________
    // Photon extra properties

    auto posTrackGamma = gamma.template posTrackExtra_as<dauTracks>();
    auto negTrackGamma = gamma.template negTrackExtra_as<dauTracks>();

    uint8_t fPhotonPosTrackCode = ((uint8_t(posTrackGamma.hasTPC()) << hasTPC) |
                                   (uint8_t(posTrackGamma.hasITSTracker()) << hasITSTracker) |
                                   (uint8_t(posTrackGamma.hasITSAfterburner()) << hasITSAfterburner) |
                                   (uint8_t(posTrackGamma.hasTRD()) << hasTRD) |
                                   (uint8_t(posTrackGamma.hasTOF()) << hasTOF));

    uint8_t fPhotonNegTrackCode = ((uint8_t(negTrackGamma.hasTPC()) << hasTPC) |
                                   (uint8_t(negTrackGamma.hasITSTracker()) << hasITSTracker) |
                                   (uint8_t(negTrackGamma.hasITSAfterburner()) << hasITSAfterburner) |
                                   (uint8_t(negTrackGamma.hasTRD()) << hasTRD) |
                                   (uint8_t(negTrackGamma.hasTOF()) << hasTOF));

    kstarPhotonExtras(gamma.qtarm(), gamma.alpha(), gamma.v0cosPA(), gamma.dcaV0daughters(), gamma.dcanegtopv(), gamma.dcapostopv(), gamma.v0radius(), gamma.z(),
                      posTrackGamma.tpcNSigmaEl(), negTrackGamma.tpcNSigmaEl(), posTrackGamma.tpcCrossedRows(), negTrackGamma.tpcCrossedRows(),
                      gamma.positiveeta(), gamma.negativeeta(), gamma.psipair(), posTrackGamma.itsNCls(), negTrackGamma.itsNCls(), posTrackGamma.itsChi2PerNcl(), negTrackGamma.itsChi2PerNcl(),
                      fPhotonPosTrackCode, fPhotonNegTrackCode, gamma.v0Type());

    //_______________________________________________
    // KShort extra properties

    auto posTrackKShort = kshort.template posTrackExtra_as<dauTracks>();
    auto negTrackKShort = kshort.template negTrackExtra_as<dauTracks>();

    uint8_t fKShortPosTrackCode = ((uint8_t(posTrackKShort.hasTPC()) << hasTPC) |
                                   (uint8_t(posTrackKShort.hasITSTracker()) << hasITSTracker) |
                                   (uint8_t(posTrackKShort.hasITSAfterburner()) << hasITSAfterburner) |
                                   (uint8_t(posTrackKShort.hasTRD()) << hasTRD) |
                                   (uint8_t(posTrackKShort.hasTOF()) << hasTOF));

    uint8_t fKShortNegTrackCode = ((uint8_t(negTrackKShort.hasTPC()) << hasTPC) |
                                   (uint8_t(negTrackKShort.hasITSTracker()) << hasITSTracker) |
                                   (uint8_t(negTrackKShort.hasITSAfterburner()) << hasITSAfterburner) |
                                   (uint8_t(negTrackKShort.hasTRD()) << hasTRD) |
                                   (uint8_t(negTrackKShort.hasTOF()) << hasTOF));

    float fKShortLifeTime = kshort.distovertotmom(collision.posX(), collision.posY(), collision.posZ()) * o2::constants::physics::MassK0Short;
    float fKShortPiTOFNSigma = -999.f;

    // float postrackTofNSigmaPi = -999.f;
    // float negtrackTofNSigmaPi = -999.f;

    if constexpr (requires { kshort.tofNSigmaK0Pi(); }) { // If TOF info avaiable

      // postrackTofNSigmaPi = posTrackKShort.tofNSigmaPi();
      // negtrackTofNSigmaPi = negTrackKShort.tofNSigmaPi();
      fKShortPiTOFNSigma = kshort.tofNSigmaLaPi();
    }

    kshortExtras(kshort.qtarm(), kshort.alpha(), fKShortLifeTime, kshort.v0radius(), kshort.v0cosPA(), kshort.dcaV0daughters(), kshort.dcanegtopv(), kshort.dcapostopv(),
                 posTrackKShort.tpcNSigmaPi(), negTrackKShort.tpcNSigmaPi(), fKShortPiTOFNSigma,
                 posTrackKShort.tpcCrossedRows(), negTrackKShort.tpcCrossedRows(),
                 kshort.positiveeta(), kshort.negativeeta(),
                 posTrackKShort.itsNCls(), negTrackKShort.itsNCls(), posTrackKShort.itsChi2PerNcl(), negTrackKShort.itsChi2PerNcl(),
                 fKShortPosTrackCode, fKShortNegTrackCode, kshort.v0Type());

    return true;
  }

  // Process photon and lambda candidates to build sigma0 candidates
  template <typename TCollision, typename TV0s, typename TEMCal, typename TEMCalTracks, typename TMCParticles>
  void dataProcess(TCollision const& collisions, TV0s const& fullV0s, TEMCal const& fullEMCalClusters, TEMCalTracks const& emcaltracks, TMCParticles const& mcparticles)
  {
    //_______________________________________________
    // Initial setup
    bool fUsePCMPhoton = !doprocessRealDataWithEMCal && !doprocessMonteCarloWithEMCal;

    // Auxiliary vectors to store best candidates
    std::vector<int> bestGammasArray;
    std::vector<int> bestLambdasArray;
    std::vector<int> bestKShortsArray;

    // Custom grouping
    std::vector<std::vector<int>> v0grouped(collisions.size());
    std::vector<std::vector<int>> emclustersgrouped(collisions.size());
    std::vector<bool> emcaltracksgrouped;

    // Grouping step:
    for (const auto& v0 : fullV0s) {
      v0grouped[v0.straCollisionId()].push_back(v0.globalIndex());
    }

    if constexpr (soa::is_table<TEMCal>) {
      emcaltracksgrouped.resize(fullEMCalClusters.size(), false);
      for (const auto& cluster : fullEMCalClusters) {
        emclustersgrouped[cluster.collisionId()].push_back(cluster.globalIndex());
      }

      // Mapping emccluster to matched tracks
      for (const auto& calotrack : emcaltracks) {
        emcaltracksgrouped[calotrack.emcalclusterId()] = true;
      }
    }

    //_______________________________________________
    // Collisions loop
    for (const auto& coll : collisions) {
      initCCDB(coll);

      // Event selection
      if (eventSelections.fUseEventSelection) {
        if (!IsEventAccepted(coll, true))
          continue;
      }

      if constexpr (soa::is_table<TEMCal>) {
        if (emclustersgrouped[coll.globalIndex()].size() == 0 && eventSelections.fSkipEmptyEMCal)
          continue;
      }

      // Clear vectors
      bestGammasArray.clear();
      bestLambdasArray.clear();
      bestKShortsArray.clear();

      float centrality = doPPAnalysis ? coll.centFT0M() : coll.centFT0C();
      histos.fill(HIST("hEventCentrality"), centrality);

      //_______________________________________________
      // V0s loop
      for (size_t i = 0; i < v0grouped[coll.globalIndex()].size(); i++) {
        auto v0 = fullV0s.rawIteratorAt(v0grouped[coll.globalIndex()][i]);

        if (fFillNoSelV0Histos)
          fillV0Histos<0>(v0, coll); // Filling "all V0s" histograms

        if (fUsePCMPhoton) {
          if (processPhotonCandidate(v0)) { // selecting photons
            if (fFillSelPhotonHistos)
              fillV0Histos<1>(v0, coll);                 // QA histos
            bestGammasArray.push_back(v0.globalIndex()); // Save indices of best gamma candidates
          }
        }

        if (processLambdaCandidate(v0, coll)) { // selecting lambdas
          if (fFillSelLambdaHistos)
            fillV0Histos<2>(v0, coll);                  // QA histos
          bestLambdasArray.push_back(v0.globalIndex()); // Save indices of best lambda candidates
        }

        if (processKShortCandidate(v0, coll)) { // selecting kshorts
          if (fFillSelKShortHistos)
            fillV0Histos<3>(v0, coll);                  // QA histos
          bestKShortsArray.push_back(v0.globalIndex()); // Save indices of best kshort candidates
        }
      }

      // If EMCalClusters is available, we don't use PCM
      if constexpr (soa::is_table<TEMCal>) {
        for (size_t i = 0; i < emclustersgrouped[coll.globalIndex()].size(); i++) {
          auto cluster = fullEMCalClusters.rawIteratorAt(emclustersgrouped[coll.globalIndex()][i]);
          fillEMCalHistos<0>(cluster);

          if (processEMCalPhotonCandidate(cluster)) {         // selecting photons
            fillEMCalHistos<1>(cluster);                      // QA histos
            bestGammasArray.push_back(cluster.globalIndex()); // Save indices of best gamma candidates
          }
        }
      }

      //_______________________________________________
      // Wrongly collision association study (MC-specific)
      if constexpr (requires { coll.straMCCollisionId(); }) {
        if (doAssocStudy) {
          if constexpr (!soa::is_table<TEMCal>)
            analyzeV0CollAssoc(coll, fullV0s, bestGammasArray, true); // Photon-analysis
          analyzeV0CollAssoc(coll, fullV0s, bestLambdasArray, false); // Lambda-analysis
        }
      }

      //_______________________________________________
      // Photon-V0 nested loop
      for (size_t i = 0; i < bestGammasArray.size(); ++i) {

        //_______________________________________________
        // Sigma0 loop
        if (fillSigma0Tables) {
          for (size_t j = 0; j < bestLambdasArray.size(); ++j) {
            auto lambda = fullV0s.rawIteratorAt(bestLambdasArray[j]);

            // Building sigma0 candidate & filling tables
            if constexpr (soa::is_table<TEMCal>) { // using EMCal photons
              auto gamma1 = fullEMCalClusters.rawIteratorAt(bestGammasArray[i]);
              if (!buildEMCalSigma0(lambda, gamma1, coll, mcparticles, emcaltracksgrouped))
                continue;
            } else { // using PCM photons
              auto gamma1 = fullV0s.rawIteratorAt(bestGammasArray[i]);
              if (!buildPCMSigma0(lambda, gamma1, coll, mcparticles))
                continue;
            }
          }
        }

        if constexpr (!soa::is_table<TEMCal>) { // Don't use EMCal clusters here
          //_______________________________________________
          // KStar loop
          if (fillKStarTables) {
            auto gamma1 = fullV0s.rawIteratorAt(bestGammasArray[i]);
            for (size_t j = 0; j < bestKShortsArray.size(); ++j) {
              auto kshort = fullV0s.rawIteratorAt(bestKShortsArray[j]);

              // Building kstar candidate & filling tables
              if (!buildKStar(kshort, gamma1, coll, mcparticles))
                continue;
            }
          }

          //_______________________________________________
          // pi0 loop
          if (fillPi0Tables) {
            auto gamma1 = fullV0s.rawIteratorAt(bestGammasArray[i]);
            for (size_t j = i + 1; j < bestGammasArray.size(); ++j) {
              auto gamma2 = fullV0s.rawIteratorAt(bestGammasArray[j]);

              // Building pi0 candidate & filling tables
              if (!buildPi0(gamma1, gamma2, coll, mcparticles))
                continue;
            }
          }
        }
      }

      //_______________________________________________
      // Xi0 loop
      if (fillXi0Tables) {
        // First find pi0 candidates
        std::vector<V0PairTopoInfo> pi0Candidates;
        for (size_t i = 0; i < bestGammasArray.size(); ++i) { // loop over photons
          auto gamma1 = fullV0s.rawIteratorAt(bestGammasArray[i]);
          for (size_t j = i + 1; j < bestGammasArray.size(); ++j) { // loop over photons
            auto gamma2 = fullV0s.rawIteratorAt(bestGammasArray[j]);
            V0PairTopoInfo pi0Info;
            if (!buildPi0ForXi0(gamma1, gamma2, coll, pi0Info)) {
              continue;
            }
            pi0Candidates.push_back(pi0Info);
          }
        }

        // second build Xi0 candidates
        for (size_t i = 0; i < bestLambdasArray.size(); ++i) { // loop over Lambda
          auto lambda = fullV0s.rawIteratorAt(bestLambdasArray[i]);
          for (size_t j = 0; j < pi0Candidates.size(); ++j) { // loop over pi0
            auto gamma1 = fullV0s.rawIteratorAt(pi0Candidates[j].v01Index);
            auto gamma2 = fullV0s.rawIteratorAt(pi0Candidates[j].v02Index);
            // Building pi0 candidate & filling tables
            if (!buildXi0(gamma1, gamma2, lambda, pi0Candidates[j], coll, mcparticles))
              continue;
          }
        }
      }
    }
  }

  // Process photon and lambda candidates
  template <typename TCollision, typename TV0s>
  void runV0QA(TCollision const& collisions, TV0s const& fullV0s)
  {
    // Custom grouping
    std::vector<std::vector<int>> v0grouped(collisions.size());

    for (const auto& v0 : fullV0s) {
      v0grouped[v0.straCollisionId()].push_back(v0.globalIndex());
    }

    //_______________________________________________
    // Collisions loop
    for (const auto& coll : collisions) {
      // Event selection
      if (eventSelections.fUseEventSelection) {
        if (!IsEventAccepted(coll, true))
          continue;
      }

      float centrality = doPPAnalysis ? coll.centFT0M() : coll.centFT0C();
      histos.fill(HIST("V0QA/hEventCentrality"), centrality);

      //_______________________________________________
      // V0s loop
      for (size_t i = 0; i < v0grouped[coll.globalIndex()].size(); i++) {
        bool fPassPhotonSel = false;
        bool fPassLambdaSel = false;
        bool fPassKShortSel = false;

        // Get V0 object
        auto v0 = fullV0s.rawIteratorAt(v0grouped[coll.globalIndex()][i]);

        if (fFillNoSelV0Histos)
          fillV0Histos<0>(v0, coll); // Filling "all V0s" histograms

        // Selection process
        fPassPhotonSel = processPhotonCandidate(v0);
        fPassLambdaSel = processLambdaCandidate(v0, coll);
        fPassKShortSel = processKShortCandidate(v0, coll);

        // Reco part:
        if (fPassPhotonSel) {
          if (fFillSelPhotonHistos)
            fillV0Histos<1>(v0, coll);

          // Fill analysis Histos:
          float PhotonY = RecoDecay::y(std::array{v0.px(), v0.py(), v0.pz()}, o2::constants::physics::MassGamma);
          histos.fill(HIST("V0QA/h3dPhotonMass"), centrality, v0.pt(), v0.mGamma());
          histos.fill(HIST("V0QA/h3dYPhotonMass"), PhotonY, v0.pt(), v0.mGamma());
          histos.fill(HIST("V0QA/h3dYPhotonRadius"), PhotonY, v0.pt(), v0.v0radius());
        }
        if (fPassLambdaSel) {
          if (fFillSelLambdaHistos)
            fillV0Histos<2>(v0, coll);

          // Fill analysis Histos:
          histos.fill(HIST("V0QA/h3dLambdaMass"), centrality, v0.pt(), v0.mLambda());
          histos.fill(HIST("V0QA/h3dALambdaMass"), centrality, v0.pt(), v0.mAntiLambda());

          histos.fill(HIST("V0QA/h3dYLambdaMass"), v0.yLambda(), v0.pt(), v0.mLambda());
          histos.fill(HIST("V0QA/h3dYALambdaMass"), v0.yLambda(), v0.pt(), v0.mAntiLambda());

          histos.fill(HIST("V0QA/h3dYRLambdaMass"), v0.yLambda(), v0.v0radius(), v0.mLambda());
          histos.fill(HIST("V0QA/h3dYRALambdaMass"), v0.yLambda(), v0.v0radius(), v0.mAntiLambda());
        }

        if (fPassKShortSel) {
          if (fFillSelKShortHistos)
            fillV0Histos<3>(v0, coll);

          // Fill analysis Histos:
          histos.fill(HIST("V0QA/h3dKShortMass"), centrality, v0.pt(), v0.mK0Short());
          histos.fill(HIST("V0QA/h3dYKShortMass"), v0.yK0Short(), v0.pt(), v0.mK0Short());
          histos.fill(HIST("V0QA/h3dYRKShortMass"), v0.yK0Short(), v0.v0radius(), v0.mK0Short());
        }

        // MC part:
        if constexpr (requires { v0.motherMCPartId(); }) {
          if (v0.has_v0MCCore()) {
            auto v0MC = v0.template v0MCCore_as<soa::Join<aod::V0MCCores, aod::V0MCCollRefs>>();

            // True Photon
            if (v0MC.pdgCode() == PDG_t::kGamma && fPassPhotonSel) {
              histos.fill(HIST("V0QA/h3dTruePhotonMass"), centrality, v0MC.ptMC(), v0.mGamma());
              if (TMath::Abs(v0MC.pdgCodeMother()) == PDG_t::kSigma0) { // If from sigma0 or ASigma0
                histos.fill(HIST("V0QA/h2dTrueSigma0PhotonMass"), v0MC.ptMC(), v0.mGamma());
              }
              if (v0MC.pdgCodeMother() == o2::constants::physics::kK0Star892) { // If from kstar
                histos.fill(HIST("V0QA/h2dTrueKStarPhotonMass"), v0MC.ptMC(), v0.mGamma());
              }
            }

            // True Lambda
            if (v0MC.pdgCode() == PDG_t::kLambda0 && fPassLambdaSel) {
              histos.fill(HIST("V0QA/h3dTrueLambdaMass"), centrality, v0MC.ptMC(), v0.mLambda());
              if (v0MC.pdgCodeMother() == PDG_t::kSigma0) { // If from sigma0
                histos.fill(HIST("V0QA/h2dTrueSigma0LambdaMass"), v0MC.ptMC(), v0.mLambda());
              }
            }

            // True ALambda
            if (v0MC.pdgCode() == PDG_t::kLambda0Bar && fPassLambdaSel) {
              histos.fill(HIST("V0QA/h3dTrueALambdaMass"), centrality, v0MC.ptMC(), v0.mAntiLambda());
              if (v0MC.pdgCodeMother() == PDG_t::kSigma0Bar) { // If from asigma0
                histos.fill(HIST("V0QA/h2dTrueASigma0ALambdaMass"), v0MC.ptMC(), v0.mAntiLambda());
              }
            }
            // True KShort
            if (v0MC.pdgCode() == PDG_t::kK0Short && fPassKShortSel) {
              histos.fill(HIST("V0QA/h3dTrueKShortMass"), centrality, v0MC.ptMC(), v0.mK0Short());
              if (v0MC.pdgCodeMother() == o2::constants::physics::Pdg::kK0Star892) { // If from kstar
                histos.fill(HIST("V0QA/h2dTrueKStarKShortMass"), v0MC.ptMC(), v0.mK0Short());
              }
            }
          }
        }
      }
    }
  }

  template <typename TCollision, typename TV0s, typename TEMCal, typename TEMCalTracks, typename TMCParticles>
  void runPCMVsEMCalQA(TCollision const& collisions, TV0s const& fullV0s, TEMCal const& fullEMCalClusters, TEMCalTracks const& emcaltracks, TMCParticles const& mcparticles)
  {

    // Custom grouping
    std::vector<std::vector<int>> v0grouped(collisions.size());
    std::vector<std::vector<int>> emclustersgrouped(collisions.size());
    std::vector<bool> emcaltracksgrouped(collisions.size(), false);

    // Grouping step:
    for (const auto& v0 : fullV0s) {
      v0grouped[v0.straCollisionId()].push_back(v0.globalIndex());
    }

    for (const auto& cluster : fullEMCalClusters) {
      emclustersgrouped[cluster.collisionId()].push_back(cluster.globalIndex());
    }

    // Mapping emccluster to matched tracks
    for (const auto& calotrack : emcaltracks) {
      emcaltracksgrouped[calotrack.emcalclusterId()] = true;
    }

    //_______________________________________________
    // Collisions loop
    for (const auto& coll : collisions) {
      // Event selection
      if (eventSelections.fUseEventSelection) {
        if (!IsEventAccepted(coll, true))
          continue;
      }

      float centrality = doPPAnalysis ? coll.centFT0M() : coll.centFT0C();
      histos.fill(HIST("hEventCentrality"), centrality);

      //_______________________________________________
      // V0s loop
      for (size_t i = 0; i < v0grouped[coll.globalIndex()].size(); i++) {
        auto v0 = fullV0s.rawIteratorAt(v0grouped[coll.globalIndex()][i]);

        if (processPhotonCandidate(v0)) { // selecting PCM photons

          // Check if V0 has MC information
          if (!v0.has_v0MCCore()) {
            continue;
          }

          auto v0MC = v0.template v0MCCore_as<soa::Join<aod::V0MCCores, aod::V0MCCollRefs>>();
          auto mcv0Photon = mcparticles.rawIteratorAt(v0MC.particleIdMC());

          if (mcv0Photon.pdgCode() != PDG_t::kGamma || !mcv0Photon.isPhysicalPrimary() || TMath::Abs(mcv0Photon.y()) > 0.5)
            continue;

          // MC pT histo
          histos.fill(HIST("PhotonMCQA/hPCMPhotonMCpT"), mcv0Photon.pt());

          // pT resolution
          histos.fill(HIST("PhotonMCQA/h2dPCMPhotonMCpTResolution"), mcv0Photon.pt(), 1 - v0.pt() / mcv0Photon.pt());

          // photon from sigma0/asigma0
          auto const& v0photonMothers = mcv0Photon.template mothers_as<aod::McParticles>();
          if (!v0photonMothers.empty()) {
            // Assumption: first mother is the physical one
            auto const& v0photonMother = v0photonMothers.front();
            if (TMath::Abs(v0photonMother.pdgCode()) == PDG_t::kSigma0) { // Sigma0 or ASigma0
              // For efficiency
              histos.fill(HIST("PhotonMCQA/hPCMSigma0PhotonMCpT"), mcv0Photon.pt());

              // pT resolution
              histos.fill(HIST("PhotonMCQA/h2dPCMSigma0PhotonMCpTResolution"), mcv0Photon.pt(), 1 - v0.pt() / mcv0Photon.pt());
            }
          }
        }
      }

      // EMCal clusters loop
      for (size_t icl = 0; icl < emclustersgrouped[coll.globalIndex()].size(); icl++) {
        auto cluster = fullEMCalClusters.rawIteratorAt(emclustersgrouped[coll.globalIndex()][icl]);

        if (!processEMCalPhotonCandidate(cluster))
          continue;

        // ============================================================
        // --- Reco kinematics (assume photon mass = 0)
        // ============================================================

        float E = cluster.energy();
        float eta = cluster.eta();

        float pt = E / std::cosh(eta);

        // ============================================================
        // --- MC matching
        // ============================================================
        // Map to avoid double counting of photons in case of conversions (one cluster can be matched to both e+ and e-)
        std::unordered_set<int> uniquePhotonIds;

        // Loop over cluster contributors
        for (size_t i = 0; i < cluster.mcParticleIds().size(); i++) {

          int mcId = cluster.mcParticleIds()[i];
          auto mcPart = mcparticles.iteratorAt(mcId);

          // ============================================================
          // Find photon ancestor (including conversions)
          // ============================================================

          int photonId = -1;

          // Case 1: particle itself is photon
          if (mcPart.pdgCode() == PDG_t::kGamma) {
            photonId = mcPart.globalIndex();
          } else {
            // Case 2: climb ancestry to find photon
            int candidateId =
              aod::pwgem::photonmeson::utils::mcutil::FindMotherInChain(
                mcPart, mcparticles, std::vector<int>{22});

            if (candidateId >= 0)
              photonId = candidateId;
          }

          if (photonId < 0)
            continue;

          // ============================================================
          // Avoid double counting (conversion case!)
          // ============================================================

          if (uniquePhotonIds.find(photonId) != uniquePhotonIds.end())
            continue;

          uniquePhotonIds.insert(photonId);

          auto mcPhoton = mcparticles.iteratorAt(photonId);

          // ============================================================
          // Select TRUE + PRIMARY photons
          // ============================================================

          if (mcPhoton.pdgCode() != PDG_t::kGamma || !mcPhoton.isPhysicalPrimary() || TMath::Abs(mcPhoton.y()) > 0.5)
            continue;

          // ============================================================
          // Fill QA histos
          // ============================================================

          // MC pT histo
          histos.fill(HIST("PhotonMCQA/hEMCalPhotonMCpT"), mcPhoton.pt());

          // pT resolution
          histos.fill(HIST("PhotonMCQA/h2dEMCalPhotonMCpTResolution"), mcPhoton.pt(), 1 - pt / mcPhoton.pt());

          // Energy resolution
          histos.fill(HIST("PhotonMCQA/h2dEMCalPhotonMCEnergyResolution"), mcPhoton.e(), 1 - cluster.energy() / mcPhoton.e());

          // Eta resolution
          histos.fill(HIST("PhotonMCQA/h2dEMCalPhotonMCEtaResolution"), mcPhoton.eta(), cluster.eta() - mcPhoton.eta());

          // Phi resolution
          histos.fill(HIST("PhotonMCQA/h2dEMCalPhotonMCPhiResolution"), mcPhoton.phi(), cluster.phi() - mcPhoton.phi());

          // Fraction of energy Vs MC pT
          histos.fill(HIST("PhotonMCQA/h2dEMCalPhotonMCFractionEnergy"), mcPhoton.pt(), cluster.amplitudeA()[i]);

          // photon from sigma0/asigma0
          auto const& photonMothers = mcPhoton.template mothers_as<aod::McParticles>();
          if (!photonMothers.empty()) {
            // Assumption: first mother is the physical one
            auto const& photonMother = photonMothers.front();
            if (TMath::Abs(photonMother.pdgCode()) == PDG_t::kSigma0) { // Sigma0 or ASigma0
              // For efficiency
              histos.fill(HIST("PhotonMCQA/hEMCalSigma0PhotonMCpT"), mcPhoton.pt());

              // pT resolution
              histos.fill(HIST("PhotonMCQA/h2dEMCalSigma0PhotonMCpTResolution"), mcPhoton.pt(), 1 - pt / mcPhoton.pt());

              // Energy resolution
              histos.fill(HIST("PhotonMCQA/h2dEMCalSigma0PhotonMCEnergyResolution"), mcPhoton.e(), 1 - cluster.energy() / mcPhoton.e());

              // Eta resolution
              histos.fill(HIST("PhotonMCQA/h2dEMCalSigma0PhotonMCEtaResolution"), mcPhoton.eta(), cluster.eta() - mcPhoton.eta());

              // Phi resolution
              histos.fill(HIST("PhotonMCQA/h2dEMCalSigma0PhotonMCPhiResolution"), mcPhoton.phi(), cluster.phi() - mcPhoton.phi());

              // Fraction of energy Vs MC pT
              histos.fill(HIST("PhotonMCQA/h2dEMCalSigma0PhotonMCFractionEnergy"), mcPhoton.pt(), cluster.amplitudeA()[i]);
            }
          }
        }
      }

    } // end of collisions loop

    // Process MC generated photons
    for (const auto& mcpart : mcparticles) {
      if (mcpart.pdgCode() != PDG_t::kGamma || !mcpart.isPhysicalPrimary() || TMath::Abs(mcpart.y()) > 0.5)
        continue;

      histos.fill(HIST("PhotonMCQA/hGenPhoton"), mcpart.pt());

      // photon from sigma0/asigma0
      auto const& photonMothers = mcpart.template mothers_as<aod::McParticles>();
      if (!photonMothers.empty()) {
        // Assumption: first mother is the physical one
        auto const& photonMother = photonMothers.front();
        if (TMath::Abs(photonMother.pdgCode()) == PDG_t::kSigma0) { // Sigma0 or ASigma0
          histos.fill(HIST("PhotonMCQA/hGenSigma0Photon"), mcpart.pt());
        }
      }
    }
  }

  // Sigma0 processing part
  void processRealData(soa::Join<aod::StraCollisions, aod::StraCents, aod::StraEvSels, aod::StraEvSelExtras, aod::StraStamps> const& collisions, V0StandardDerivedDatas const& fullV0s, dauTracks const&)
  {
    dataProcess(collisions, fullV0s, nullptr, nullptr, nullptr);
  }

  void processRealDataWithTOF(soa::Join<aod::StraCollisions, aod::StraCents, aod::StraEvSels, aod::StraEvSelExtras, aod::StraStamps> const& collisions, V0TOFStandardDerivedDatas const& fullV0s, dauTracks const&)
  {
    dataProcess(collisions, fullV0s, nullptr, nullptr, nullptr);
  }

  void processRealDataWithEMCal(soa::Join<aod::StraCollisions, aod::StraCents, aod::StraEvSels, aod::StraEvSelExtras, aod::StraStamps> const& collisions, V0StandardDerivedDatas const& fullV0s, dauTracks const&, aod::EMCALClusters const& fullEMCalClusters, aod::EMCALMatchedTracks const& emcmatchedtracks)
  {
    dataProcess(collisions, fullV0s, fullEMCalClusters, emcmatchedtracks, nullptr);
  }

  void processMonteCarlo(soa::Join<aod::StraCollisions, aod::StraCents, aod::StraEvSels, aod::StraEvSelExtras, aod::StraStamps, aod::StraCollLabels> const& collisions, V0DerivedMCDatas const& fullV0s, aod::McParticles const& mcParticles, dauTracks const&, aod::MotherMCParts const&, soa::Join<aod::StraMCCollisions, aod::StraMCCollMults> const&, soa::Join<aod::V0MCCores, aod::V0MCCollRefs> const&)
  {
    dataProcess(collisions, fullV0s, nullptr, nullptr, mcParticles);
  }

  void processMonteCarloWithTOF(soa::Join<aod::StraCollisions, aod::StraCents, aod::StraEvSels, aod::StraEvSelExtras, aod::StraStamps, aod::StraCollLabels> const& collisions, V0TOFDerivedMCDatas const& fullV0s, aod::McParticles const& mcParticles, dauTracks const&, aod::MotherMCParts const&, soa::Join<aod::StraMCCollisions, aod::StraMCCollMults> const&, soa::Join<aod::V0MCCores, aod::V0MCCollRefs> const&)
  {
    dataProcess(collisions, fullV0s, nullptr, nullptr, mcParticles);
  }

  void processMonteCarloWithEMCal(soa::Join<aod::StraCollisions, aod::StraCents, aod::StraEvSels, aod::StraEvSelExtras, aod::StraStamps, aod::StraCollLabels> const& collisions, V0DerivedMCDatas const& fullV0s, aod::McParticles const& mcParticles, dauTracks const&, aod::MotherMCParts const&, soa::Join<aod::StraMCCollisions, aod::StraMCCollMults> const&, soa::Join<aod::V0MCCores, aod::V0MCCollRefs> const&, EMCalMCClusters const& fullEMCalMCClusters, aod::EMCALMatchedTracks const& emcmatchedtracks)
  {
    dataProcess(collisions, fullV0s, fullEMCalMCClusters, emcmatchedtracks, mcParticles);
  }

  void processGeneratedRun3(aod::McParticles const& mcParticles)
  {
    genProcess(mcParticles);
  }

  // Photon and lambda-specific part (QA)
  void processV0QA(soa::Join<aod::StraCollisions, aod::StraCents, aod::StraEvSels, aod::StraEvSelExtras, aod::StraStamps> const& collisions, V0StandardDerivedDatas const& fullV0s, dauTracks const&)
  {
    runV0QA(collisions, fullV0s);
  }

  void processV0MCQA(soa::Join<aod::StraCollisions, aod::StraCents, aod::StraEvSels, aod::StraEvSelExtras, aod::StraStamps, aod::StraCollLabels> const& collisions, V0DerivedMCDatas const& fullV0s, dauTracks const&, aod::MotherMCParts const&, soa::Join<aod::StraMCCollisions, aod::StraMCCollMults> const&, soa::Join<aod::V0MCCores, aod::V0MCCollRefs> const&)
  {
    runV0QA(collisions, fullV0s);
  }

  void processV0Generated(soa::Join<aod::StraMCCollisions, aod::StraMCCollMults> const& mcCollisions, soa::Join<aod::V0MCCores, aod::V0MCCollRefs> const& V0MCCores, soa::Join<aod::StraCollisions, aod::StraCents, aod::StraEvSels, aod::StraEvSelExtras, aod::StraStamps, aod::StraCollLabels> const& collisions)
  {
    runGenV0QA(mcCollisions, V0MCCores, collisions);
  }

  void processPCMVsEMCalQA(soa::Join<aod::StraCollisions, aod::StraCents, aod::StraEvSels, aod::StraEvSelExtras, aod::StraStamps, aod::StraCollLabels> const& collisions, V0DerivedMCDatas const& fullV0s, aod::McParticles const& mcParticles, dauTracks const&, aod::MotherMCParts const&, soa::Join<aod::StraMCCollisions, aod::StraMCCollMults> const&, soa::Join<aod::V0MCCores, aod::V0MCCollRefs> const&, EMCalMCClusters const& fullEMCalMCClusters, aod::EMCALMatchedTracks const& emcmatchedtracks)
  {
    runPCMVsEMCalQA(collisions, fullV0s, fullEMCalMCClusters, emcmatchedtracks, mcParticles);
  }

  PROCESS_SWITCH(sigma0builder, processRealData, "process as if real data", true);
  PROCESS_SWITCH(sigma0builder, processRealDataWithTOF, "process as if real data, uses TOF PID info", false);
  PROCESS_SWITCH(sigma0builder, processRealDataWithEMCal, "process as if real data, uses EMCal clusters", false);
  PROCESS_SWITCH(sigma0builder, processMonteCarlo, "process as if MC data", false);
  PROCESS_SWITCH(sigma0builder, processMonteCarloWithTOF, "process as if MC data, uses TOF PID info", false);
  PROCESS_SWITCH(sigma0builder, processMonteCarloWithEMCal, "process as if MC data, uses EMCal clusters", false);
  PROCESS_SWITCH(sigma0builder, processGeneratedRun3, "process generated MC info", false);
  PROCESS_SWITCH(sigma0builder, processV0QA, "process QA of lambdas and photons", false);
  PROCESS_SWITCH(sigma0builder, processV0MCQA, "process QA of lambdas and photons", false);
  PROCESS_SWITCH(sigma0builder, processV0Generated, "process QA of gen lambdas and photons", false);
  PROCESS_SWITCH(sigma0builder, processPCMVsEMCalQA, "process QA of PCM and EMCal photons", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<sigma0builder>(cfgc)};
}
