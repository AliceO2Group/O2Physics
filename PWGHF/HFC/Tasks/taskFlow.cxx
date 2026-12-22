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

/// \file taskFlow.cxx
/// \brief HF-h correlations in TPC-TPC and TPC-MFT
/// \author Alexian Lejeune <alexian.lejeune@cern.ch >, Czech Technical University in Prague
/// \author Katarina Krizkova Gajdosova <katarina.gajdosova@cern.ch>, CERN
/// \author Maja Kabus <maja.kabus@cern.ch>, CERN

#include "PWGCF/Core/CorrelationContainer.h"
#include "PWGCF/Core/PairCuts.h"
#include "PWGHF/Core/HfHelper.h"
#include "PWGHF/DataModel/AliasTables.h"
#include "PWGHF/DataModel/CandidateReconstructionTables.h"
#include "PWGHF/DataModel/CandidateSelectionTables.h"
#include "PWGHF/DataModel/TrackIndexSkimmingTables.h"
#include "PWGLF/DataModel/mcCentrality.h"
#include "PWGMM/Mult/DataModel/bestCollisionTable.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/CCDB/RCTSelectionFlags.h"
#include "Common/Core/RecoDecay.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/CollisionAssociationTables.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/McCollisionExtra.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CCDB/CcdbApi.h>
#include <CommonConstants/MathConstants.h>
#include <DataFormatsParameters/GRPMagField.h>
#include <DetectorsCommonDataFormats/AlignParam.h>
#include <FT0Base/Geometry.h>
#include <Framework/ASoAHelpers.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Array2D.h>
#include <Framework/BinningPolicy.h>
#include <Framework/Configurable.h>
#include <Framework/GroupedCombinations.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/runDataProcessing.h>
#include <MathUtils/Utils.h>

#include <THn.h>
#include <TRandom.h>
#include <TString.h>

#include <sys/types.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

using namespace o2;
using namespace o2::analysis;
using namespace o2::aod::pid_tpc_tof_utils;
using namespace o2::aod::rctsel;
using namespace o2::aod::track;
using namespace o2::constants::math;
using namespace o2::framework;
using namespace o2::framework::expressions;

enum CorrelationCase {
  TpcTpc = 0,
  TpcMft,
  TpcFv0a,
  MftFv0a,
  TpcFt0a,
  MftFt0a,
  TpcFt0c,
  Ft0aFt0c,
  MftMft
};

enum CorrelatedParticles {
  ChPartChPart,
  D0ChPart,
  LcChPart
};

enum DataType {
  Data,
  Mc
};

enum FT0DetectorChannels {
  FT0AInnerRingMin = 0,
  FT0AInnerRingMax = 31,
  FT0AOuterRingMin = 32,
  FT0AOuterRingMax = 95,
  FT0CInnerRingMin = 96,
  FT0CInnerRingMax = 143,
  FT0COuterRingMin = 144,
  FT0COuterRingMax = 207
};

enum FT0InnerOrOuter {
  FT0Error,
  FT0InnerRing,
  FT0OuterRing,
  NFT0InnerOrOuterSteps
};

enum ReassociationMftTracks {
  NotReassociatedMftTracks = 0,
  ReassociatedMftTracks,
  NReassociationMftTracksSteps
};

enum EventSelectionStep {
  AllEvents = 0,
  AfterEventSelection,
  NEventSelectionSteps
};

enum FITIndex {
  isFT0A = 0,
  isFT0C = 1,
  isFV0A = 2
};

enum MftTrackAmbiguityStep {
  AllMftTracks = 0,
  AfterTrackSelection,
  NumberOfAmbiguousTracks,
  NumberOfNonAmbiguousTracks,
  NMftAmbiguitySteps
};

enum MftTrackTemplate {
  FilteredMftTracks = 0,
  FilteredMftTracksWCollsMcLabels
};

enum MftTrackSelectionStep {
  NoSelection = 0,
  Eta,
  Cluster,
  Pt,
  DCAxy,
  DCAz,
  Chi2OverNdf,
  Phi,
  IsLTF,
  IsCA,
  NMftTrackSelectionSteps
};

enum CentralityEstimators {
  CentFT0C = 0,
  CentFT0CVariant1,
  CentFT0M
};

enum MultiplicityEstimators {
  MultNTracksPV = 0,
  MultNumContrib,
  MultFT0C,
  MultFT0M
};

enum McReconstructedMftSelectionStep {
  AllMcRecMftTracks = 0,
  SelectedMcRecMftTracks,
  McRecMftTracksHasMcParticle,
  McRecMftTracksIsPrimary,
  McRecMftTracksIsSecondary,
  McRecMftTracksIsMcMatched,
  McRecMftTracksIsNotMcMatched,
  McReconstructedMftSelectionStep
};

enum SpecificEventSelectionStep {
  AllEventsPrecise = 0,
  IsSel8,
  IsNoSameBunchPileup,
  IsGoodItsLayersAll,
  IsGoodZvtxFT0vsPV,
  IsNoCollInRofStandard,
  IsNoCollInRofStrict,
  IsNoCollInTimeRangeStandard,
  IsNoCollInTimeRangeStrict,
  IsNoHighMultCollInPrevRof,
  IsRctFlagChecked,
  IsFoundFT0,
  NSpecificEventSelectionSteps
};

enum TrackSelection {
  TrackSelectionNoCut = 0,
  TrackSelectionGlobalTrack
};

static constexpr std::array<std::string_view, 2> WhatDataType = {"Data/", "MC/"};
static constexpr std::array<std::string_view, 9> WhatCorrelationCase = {"TpcTpc/", "TpcMft/", "TpcFv0a/", "MftFv0a/", "TpcFt0a/", "MftFt0a/", "TpcFt0c/", "Ft0aFt0c/", "MftMft/"};
static constexpr std::array<std::string_view, 3> WhatParticles = {"ChPartChPart/", "D0ChPart/", "LcChPart/"};
static constexpr std::array<std::string_view, 3> WhatCentralityEstimator = {"centFT0C", "CentFT0CVariant1", "centFT0M"};
static constexpr std::array<std::string_view, 4> WhatMultiplicityEstimator = {"multNTracksPV", "multNumContrib", "multFT0C", "multFT0M"};
auto static constexpr MinFt0cCell = 96;
std::unordered_map<int, float> recoVtxX;
std::unordered_map<int, float> recoVtxY;
std::unordered_map<int, float> recoVtxZ;
std::unordered_map<int, float> recoMultiplicity;
std::unordered_map<int, float> recoNumContrib;
std::unordered_map<int, float> recoMcCollisionId;
std::unordered_map<int, float> recoMcCollBestCollisionIndex;

static constexpr std::array<std::array<float, 5>, 1> PairCutDefaults{{{{-1, -1, -1, -1, -1}}}};

struct HfTaskFlow {

  struct : ConfigurableGroup {
    std::string prefix = "ConfigCcdb_group";
    Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "Address of the CCDB to browse"};
    Configurable<int64_t> noLaterThan{"noLaterThan", std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count(), "Latest acceptable timestamp of creation for the object"};
  } configCcdb;

  //  configurables for processing options

  struct : ConfigurableGroup {
    std::string prefix = "ConfigTask_group";
    Configurable<bool> centralityBinsForMc{"centralityBinsForMc", false, "falsce = OFF, true = ON for data like multiplicity/centrality bins for MC steps"};
    Configurable<int> chooseCorrelationCase{"chooseCorrelationCase", 0, "0: Tpc-Tpc, 1: Tpc-Mft, 2: Tpc-Fv0a, 3: Mft-Fv0a, 4: Tpc-Ft0a, 5: Mft-Ft0a, 6: Tpc-Ft0c, 7: Ft0a-Ft0c, 8: Mft-Mft"};
    Configurable<bool> doEtaDependentFlow{"doEtaDependentFlow", false, "Flag to know if eta dependent flow should be done"};
    Configurable<bool> doHeavyFlavor{"doHeavyFlavor", false, "Flag to know we in the heavy flavor case or not"};
    Configurable<bool> doMonteCarlo{"doMonteCarlo", false, "Flag to know if Monte Carlo should be done"};
    Configurable<bool> doReferenceFlow{"doReferenceFlow", false, "Flag to know if reference flow should be done"};
    Configurable<bool> doVariationContainers{"doVariationContainers", false, "Flag to know if variation containers should be filled"};
    Configurable<float> etaMcParticlesTriggerMax{"etaMcParticlesTriggerMax", 0.8f, "Maximum value for the eta of MC particles when used in cut function"};
    Configurable<float> etaMcParticlesTriggerMin{"etaMcParticlesTriggerMin", -0.8f, "Minimum value for the eta of MC particles when used in cut function"};
    Configurable<float> etaMcParticlesAssocMax{"etaMcParticlesAssocMax", -2.4f, "Maximum value for the eta of MC particles when used in cut function"};
    Configurable<float> etaMcParticlesAssocMin{"etaMcParticlesAssocMin", -3.6f, "Minimum value for the eta of MC particles when used in cut function"};
    Configurable<bool> fillOnlyStepAll{"fillOnlyStepAll", true, "Fill Mc Gen QA plots only for StepAll, or only for Primaries"};
    Configurable<std::string> loadCentralityWeight{"loadCentralityWeight", "", "Ccdb path to centrality weight correction"};
    Configurable<std::string> loadEfficienciesForTpc{"loadEfficienciesForTpc", "", "Ccdb path to Tpc tracks efficiency correction"};
    Configurable<std::string> loadEfficienciesForMft{"loadEfficienciesForMft", "", "Ccdb path to Mft tracks efficiency correction"};
    Configurable<std::string> loadEfficienciesForNch{"loadEfficienciesForNch", "", "Ccdb path to Nch estimation efficiency correction"};
    Configurable<float> ptMcParticlesTriggerMax{"ptMcParticlesTriggerMax", 3.0f, "Maximum value for the pT of MC particles when used in cut function"};
    Configurable<float> ptMcParticlesTriggerMin{"ptMcParticlesTriggerMin", 0.2f, "Minimum value for the pT of MC particles when used in cut function"};
    Configurable<float> ptMcParticlesAssocMax{"ptMcParticlesAssocMax", 100.0f, "Maximum value for the pT of MC particles when used in cut function"};
    Configurable<float> ptMcParticlesAssocMin{"ptMcParticlesAssocMin", 0.f, "Minimum value for the pT of MC particles when used in cut function"};
    Configurable<bool> isReadoutCenter{"isReadoutCenter", false, "Enable Readout Center"};
    Configurable<int> nMixedEvents{"nMixedEvents", 5, "Number of mixed events per event"};
    Configurable<int> nSamples{"nSamples", 10, "number of different samples for correlations"};
    Configurable<std::string> nameCorrelationContainer{"nameCorrelationContainer", "", "Add the possibility to the rename the correlation container as configurable"};
    Configurable<bool> removeQAForSystematics{"removeQAForSystematics", false, "Remove QA plots for systematics, deactivate all plots except trigger hist"};
    Configurable<bool> useCutNeutralParticles{"useCutNeutralParticles", false, "Choose to use or not use neutral particles in the correlation analysis"};
    Configurable<bool> useEfficiencyCorrection{"useEfficiencyCorrection", false, "Choose to use or not use efficiency correction, if not used, weight is set to 1"};
    Configurable<bool> useOnlyMcMatchedMftTracks{"useOnlyMcMatchedMftTracks", false, "Choose to use or not use only MC matched MFT tracks for correlation analysis"};
    Configurable<bool> useOnlyPrimaryInMc{"useOnlyPrimaryInMc", false, "Choose to use or not use only primaries for McGen"};
  } configTask;

  //   configurables for collisions
  struct : ConfigurableGroup {
    std::string prefix = "ConfigCollision_group";
    Configurable<int> centralityEstimator{"centralityEstimator", 0, "0: centFT0C, 1: CentFT0CVariant1, 2: centFT0M"};
    Configurable<bool> isApplyGoodItsLayersAll{"isApplyGoodItsLayersAll", false, "Enable GoodITSLayersAll"};
    Configurable<bool> isApplyGoodZvtxFT0vsPV{"isApplyGoodZvtxFT0vsPV", false, "Enable GoodZvtxFT0vsPV cut"};
    Configurable<bool> isApplyNoCollInRofStandard{"isApplyNoCollInRofStandard", false, ""};
    Configurable<bool> isApplyNoCollInRofStrict{"isApplyNoCollInRofStrict", false, ""};
    Configurable<bool> isApplyNoCollInTimeRangeStandard{"isApplyNoCollInTimeRangeStandard", false, ""};
    Configurable<bool> isApplyNoCollInTimeRangeStrict{"isApplyNoCollInTimeRangeStrict", false, ""};
    Configurable<bool> isApplyNoHighMultCollInPrevRof{"isApplyNoHighMultCollInPrevRof", false, ""};
    Configurable<bool> isApplySameBunchPileup{"isApplySameBunchPileup", false, "Enable SameBunchPileup cut"};
    Configurable<int> maxCentrality{"maxCentrality", 20, "maximum centrality"};
    Configurable<int> minCentrality{"minCentrality", 0, "minimum centrality"};
    Configurable<int> maxMultiplicity{"maxMultiplicity", 300, "maximum multiplicity selection for collision"};
    Configurable<int> minMultiplicity{"minMultiplicity", 0, "minimum multiplicity selection for collision"};
    Configurable<int> multiplicityEstimator{"multiplicityEstimator", 0, "0: multNTracksPV, 1: numContrib, 2: multFT0C, 3: multFT0M"};
    Configurable<bool> useCentrality{"useCentrality", false, "use centrality instead of multiplicity"};
    Configurable<bool> useMultiplicityFromTracks{"useMultiplicityFromTracks", false, "Use multiplicity from counting tracks"};
    Configurable<bool> useMultiplicityFromTracksCorrected{"useMultiplicityFromTracksCorrected", false, "Use multiplicity from counting tracks, corrected but takes a lot of computation time"};
    Configurable<bool> useNoFoundFT0Cut{"useNoFoundFT0Cut", false, "Use cut on no FT0 signal"};
    Configurable<bool> requireRCTFlagChecker{"requireRCTFlagChecker", false, "Check event quality in run condition table"};
    Configurable<bool> requireCorrelationAnalysisRCTFlagChecker{"requireCorrelationAnalysisRCTFlagChecker", false, "Check event quality in run condition table for correlation analysis"};
    Configurable<std::string> setRCTFlagCheckerLabel{"setRCTFlagCheckerLabel", "CBT_muon_global", "Evt sel: RCT flag checker label"};
    Configurable<bool> requireRCTFlagCheckerLimitAcceptanceAsBad{"requireRCTFlagCheckerLimitAcceptanceAsBad", true, "Evt sel: RCT flag checker treat Limited Acceptance As Bad"};
    Configurable<bool> requireZDCCheck{"requireZDCCheck", false, "Evt sel: RCT flag checker ZDC check"};
    Configurable<std::string> rctFlagCheckerLabel{"rctFlagCheckerLabel", "CBT_fw", "Evt sel: RCT flag checker label"};
    Configurable<float> zVertexMax{"zVertexMax", 10.0f, "Accepted z-vertex range"};
  } configCollision;

  //  configurables for central barrel tracks
  struct : ConfigurableGroup {
    std::string prefix = "ConfigCentral_group";
    Configurable<float> dcaXYCentralTrackMax{"dcaXYCentralTrackMax", 2.f, "max dcaXY of central tracks"};
    Configurable<float> dcaZCentralTrackMax{"dcaZCentralTrackMax", 0.2f, "max dcaZ of central tracks"};
    Configurable<float> etaCentralTrackMax{"etaCentralTrackMax", 0.8f, "max. eta of central tracks"};
    Configurable<bool> isApplyConversionCut{"isApplyConversionCut", false, "apply pair conversion cuts"};
    Configurable<bool> isApplyTwoTrackCut{"isApplyTwoTrackCut", false, "apply two track cut"};
    Configurable<bool> isApplyIndexOrdering{"isApplyIndexOrdering", false, "apply track1.index() <= track2.index() cut"};
    Configurable<bool> isApplyPtOrderingSameEvent{"isApplyPtOrderingSameEvent", false, "apply track1.pt() <= track2.pt() cut"};
    Configurable<bool> isApplyPtOrderingMixedEvent{"isApplyPtOrderingMixedEvent", false, "apply track1.pt() <= track2.pt() cut"};
    Configurable<bool> isApplySameTrackCut{"isApplySameTrackCut", false, "apply track1 == track2 cut"};
    Configurable<float> maxChi2ItsClusters{"maxChi2ItsClusters", 36.f, "max chi2 per ITS clusters"};
    Configurable<float> maxChi2TpcClusters{"maxChi2TpcClusters", 2.5f, "max chi2 per TPC clusters"};
    Configurable<float> maxMergingRadius{"maxMergingRadius", 2.5, "max radius for merging cut"};
    Configurable<float> mergingCut{"mergingCut", 0.02, "merging cut on track merge"};
    Configurable<float> minItsClusters{"minItsClusters", 5.0f, "cut for minimum ITS clusters"};
    Configurable<float> minMergingRadius{"minMergingRadius", 0.8, "max radius for merging cut"};
    Configurable<float> minTpcClusters{"minTpcClusters", 50.0f, "cut for minimum TPC clusters"};
    Configurable<float> minTpcCrossedRows{"minTpcCrossedRows", 70.0f, "cut for minimum TOC crossed rows"};
    Configurable<LabeledArray<float>> pairCut{"pairCut", {PairCutDefaults[0].data(), 5, {"Photon", "K0", "Lambda", "Phi", "Rho"}}, "Pair cuts on various particles"};
    Configurable<float> ptCentralTrackMin{"ptCentralTrackMin", 0.2f, "min. pT of central tracks"};
    Configurable<float> ptCentralTrackMax{"ptCentralTrackMax", 10.0f, "max. pT of central tracks"};
    Configurable<int> trackSelectionType{"trackSelectionType", 1, "Track selection: 0 -> kGlobalTrack or isGlobalTrackSDD , 1 -> kGlobalTrack, 2 -> kGlobalTrackWoPtEta, 3 -> kGlobalTrackWoDCA, 4 -> No globalTrack selection"};
  } configCentral;

  //  configurables for HF candidates
  struct : ConfigurableGroup {
    std::string prefix = "ConfigCandidates_group";
    Configurable<float> etaCandidateMax{"etaCandidateMax", 0.8f, "max. eta of HF candidate"};
    Configurable<std::vector<int>> mcTriggerPdgs{"mcTriggerPdgs", {421, -421}, "MC PDG codes to use exclusively as trigger particles. D0= +-421, Lc = +-4122"};
    Configurable<int> selectionFlagHf{"selectionFlagHf", 1, "Selection Flag for Hf candidates"};
    Configurable<double> yCandGenMax{"yCandGenMax", 0.5, "max. gen particle rapidity"};
    Configurable<double> yCandRecoMax{"yCandRecoMax", 0.8, "max. cand. rapidity"};
  } configCandidates;

  //   configurables for MFT tracks
  struct : ConfigurableGroup {
    std::string prefix = "ConfigMft_group";
    Configurable<int> cutBestCollisionId{"cutBestCollisionId", 0, "cut on the best collision Id used in a filter"};
    Configurable<bool> cutOnDcaXY{"cutOnDcaXY", false, "if true, cut on DCA XY"};
    Configurable<bool> cutOnDcaZ{"cutOnDcaZ", false, "if true, cut on DCA Z"};
    Configurable<float> etaMftTrackMax{"etaMftTrackMax", -2.4f, "Maximum value for the eta of MFT tracks when used in cut function"};
    Configurable<float> etaMftTrackMin{"etaMftTrackMin", -3.36f, "Minimum value for the eta of MFT tracks when used in cut function"};
    Configurable<float> etaMftTrackMaxFilter{"etaMftTrackMaxFilter", -2.0f, "Maximum value for the eta of MFT tracks when used in filter"};
    Configurable<float> etaMftTrackMinFilter{"etaMftTrackMinFilter", -3.9f, "Minimum value for the eta of MFT tracks when used in filter"};
    Configurable<float> maxChi2OverNdf{"maxChi2OverNdf", 1000.f, "maximum chi2/ndf for MFT tracks"};
    Configurable<float> mftMaxDCAxy{"mftMaxDCAxy", 2.0f, "Cut on dcaXY for MFT tracks"};
    Configurable<float> mftMaxDCAz{"mftMaxDCAz", 2.0f, "Cut on dcaZ for MFT tracks"};
    Configurable<int> nClustersMftTrack{"nClustersMftTrack", 5, "Minimum number of clusters for the reconstruction of MFT tracks"};
    Configurable<float> phiMftTrackMin{"phiMftTrackMin", 0.1, "Minimum value for the phi of MFT tracks when used in cut function"};
    Configurable<float> phiMftTrackMiddleMin{"phiMftTrackMiddleMin", PI - 0.1, "cut to remove before phi = pi for MFT tracks when used in cut function"};
    Configurable<float> phiMftTrackMiddleMax{"phiMftTrackMiddleMax", PI + 0.1, "cut to remove after phi = pi for MFT tracks when used in cut function"};
    Configurable<float> phiMftTrackMax{"phiMftTrackMax", TwoPI - 0.1, "Maximum value for the phi of MFT tracks when used in cut function"};
    Configurable<float> ptMftTrackMax{"ptMftTrackMax", 10.0f, "max value of MFT tracks pT when used in cut function"};
    Configurable<float> ptMftTrackMin{"ptMftTrackMin", 0.f, "min value of MFT tracks pT when used in cut function"};
    Configurable<bool> useMftChi2OverNdfCut{"useMftChi2OverNdfCut", false, "use mft track chi2/ndf cut"};
    Configurable<bool> useMftPhiCut{"useMftPhiCut", false, "if true, use the Mft phi function cut"};
    Configurable<bool> useMftPtCut{"useMftPtCut", false, "if true, use the Mft pt function cut"};
    Configurable<bool> useOnlyCATracks{"useOnlyCATracks", false, "if true, use strictly MFT tracks reconstructed with CA algo."};
    Configurable<bool> useOnlyLTFTracks{"useOnlyLTFTracks", false, "if true, use strictly MFT tracks reconstructed with LTF algo."};
  } configMft;

  //   configurables for MFT tracks
  struct : ConfigurableGroup {
    std::string prefix = "ConfigFit_group";
    Configurable<std::string> cfgGainEqPath{"cfgGainEqPath", "Analysis/EventPlane/GainEq", "CCDB path for gain equalization constants"};
    Configurable<int> cfgCorrLevel{"cfgCorrLevel", 1, "calibration step: 0 = no corr, 1 = gain corr"};
    Configurable<bool> discriminateInnerOrOuter{"discriminateInnerOrOuter", false, "if true, fill correlationContainer with either Inner ou Outer for FIT, if false, fill with real eta information"};
  } configFit;

  SliceCache cache;
  Service<o2::framework::O2DatabasePDG> pdg{};
  Service<o2::ccdb::BasicCCDBManager> ccdb{};
  std::vector<o2::detectors::AlignParam>* offsetFT0{};
  // std::vector<o2::detectors::AlignParam>* offsetFV0{};
  o2::ccdb::CcdbApi ccdbApi;
  o2::ft0::Geometry ft0Det;
  // o2::fv0::Geometry* fv0Det{};
  std::vector<float> cstFT0RelGain;
  RCTFlagsChecker rctChecker;
  RCTFlagsChecker correlationAnalysisRctChecker{kFT0Bad, kITSBad, kTPCBadTracking, kTPCBadPID, kMFTBad, kITSLimAccMCRepr, kMFTLimAccMCRepr, kTPCLimAccMCRepr};

  TH3D* mEfficiencyTpc = nullptr;
  TH3D* mEfficiencyMft = nullptr;
  TH1D* mEfficiencyNch = nullptr;
  TH1D* mCentralityWeight = nullptr;
  bool areCorrectionsLoaded = false;

  // o2::aod::rctsel::RCTFlagsChecker rctChecker{"CBT_muon_glo", false, false, true};

  // =========================
  //      using declarations : DATA
  // =========================

  using FilteredCollisionsWSelMult = soa::Filtered<soa::Join<aod::Collisions, aod::EvSels, aod::Mults, aod::CentFT0Cs, aod::CentFT0CVariant1s, aod::CentFT0Ms>>;
  using HfCandidatesSelD0 = soa::Filtered<soa::Join<aod::HfCand2Prong, aod::HfSelD0>>;
  using HfCandidatesSelLc = soa::Filtered<soa::Join<aod::HfCand3Prong, aod::HfSelLc>>;
  using FilteredTracksWDcaSel = soa::Filtered<soa::Join<aod::TracksWDca, aod::TrackSelection, aod::TracksExtra>>;
  using FilteredTracksWDcaSelWLabels = soa::Filtered<soa::Join<aod::TracksWDca, aod::TrackSelection, aod::TracksExtra, aod::McTrackLabels>>;

  using FilteredMftTracks = soa::Filtered<aod::MFTTracks>;
  using FilteredMftTracksWCollsMcLabels = soa::Filtered<soa::Join<aod::MFTTracks, aod::McMFTTrackLabels>>;

  // =========================
  //      using declarations : MC
  // =========================

  using FilteredCollisionsWSelMultMcLabels = soa::Filtered<soa::Join<aod::Collisions, aod::EvSels, aod::Mults, aod::CentFT0Cs, aod::CentFT0CVariant1s, aod::CentFT0Ms, aod::McCollisionLabels>>;
  using SmallGroupMcCollisions = soa::SmallGroups<soa::Join<aod::McCollisionLabels, aod::Collisions, aod::EvSel, aod::CentFT0Cs, aod::CentFT0CVariant1s, aod::CentFT0Ms, aod::CentFV0As, aod::Mults>>;
  // using FilteredMcCollisionsWMult = soa::Filtered<soa::Join<aod::McCollisions, aod::MultMCExtras>>;
  using FilteredMcCollisionsWMult = soa::Filtered<soa::Join<aod::McCollisions, aod::MultMCExtras, aod::McCentFT0Cs, aod::McCentFT0CVariant1s, aod::McCentFT0Ms>>;
  using FilteredMcCollisionsWMultWCollsExtra = soa::Filtered<soa::Join<aod::McCollisions, aod::McCollsExtra, aod::MultMCExtras, aod::McCentFT0Cs, aod::McCentFT0CVariant1s, aod::McCentFT0Ms>>;
  // using FilteredMcParticles = soa::Filtered<aod::McParticles>;
  using FilteredMcParticles = aod::McParticles;

  // MC reconstructed

  // using FilteredMftTracksWCollsMcLabels = soa::Filtered<soa::Join<aod::MFTTracks, aod::MFTTrkCompColls, aod::McMFTTrackLabels>>;

  // =========================
  //      Filters & partitions : DATA
  // =========================

  //  HF candidate filter
  //  TODO: use Partition instead of filter
  Filter candidateFilterD0 = (aod::hf_sel_candidate_d0::isSelD0 >= configCandidates.selectionFlagHf) ||
                             (aod::hf_sel_candidate_d0::isSelD0bar >= configCandidates.selectionFlagHf);

  Filter candidateFilterLc = (aod::hf_sel_candidate_lc::isSelLcToPKPi >= configCandidates.selectionFlagHf) ||
                             (aod::hf_sel_candidate_lc::isSelLcToPiKP >= configCandidates.selectionFlagHf);

  //  Collision filters
  Filter collisionVtxZFilter = nabs(aod::collision::posZ) < configCollision.zVertexMax;

  // Central tracks filter
  Filter trackFilter = (nabs(aod::track::eta) < configCentral.etaCentralTrackMax) &&
                       (aod::track::pt > configCentral.ptCentralTrackMin) &&
                       (aod::track::pt < configCentral.ptCentralTrackMax) &&
                       requireGlobalTrackInFilter();

  Filter centralTrackDcaFilter = (nabs(aod::track::dcaZ) <= configCentral.dcaZCentralTrackMax);

  Filter centralTrackChi2TpcClusterFilter = (aod::track::tpcChi2NCl < configCentral.maxChi2TpcClusters);

  Filter centralTrackChi2ItsClusterFilter = (aod::track::itsChi2NCl < configCentral.maxChi2ItsClusters);

  Filter mftTrackEtaFilter = ((aod::fwdtrack::eta < configMft.etaMftTrackMaxFilter) && (aod::fwdtrack::eta > configMft.etaMftTrackMinFilter));

  Filter mftTrackCollisionIdFilter = (aod::fwdtrack::bestCollisionId >= 0);
  // Filter mftTrackDcaXYFilter = (nabs(aod::fwdtrack::bestDCAXY) < configMft.mftMaxDCAxy);
  // Filter mftTrackDcaZFilter = (nabs(aod::fwdtrack::bestDCAZ) < configMft.mftMaxDCAz);

  // =========================
  //      Filters & partitions : MC
  // =========================

  // // Filter for McParticles
  // Filter mcParticleFilter = (((aod::mcparticle::eta > configTask.etaMcParticlesTriggerMin) && (aod::mcparticle::eta < configTask.etaMcParticlesTriggerMax)) || ((aod::mcparticle::eta > configTask.etaMcParticlesAssocMin) && (aod::mcparticle::eta < configTask.etaMcParticlesAssocMax)) || (nabs(aod::mcparticle::eta) < configCentral.etaCentralTrackMax)) && (aod::mcparticle::pt < configTask.ptMcParticlesTriggerMax);

  // Filter for MCcollisions
  Filter mcCollisionFilter = nabs(aod::mccollision::posZ) < configCollision.zVertexMax;

  // =========================
  //      Preslice : DATA
  // =========================

  Preslice<HfCandidatesSelD0> perColD0s = aod::track::collisionId;
  Preslice<HfCandidatesSelLc> perColLcs = aod::track::collisionId;
  Preslice<FilteredMftTracks> perColMftTracks = o2::aod::fwdtrack::collisionId;
  Preslice<FilteredTracksWDcaSel> perColTracks = aod::track::collisionId;
  // Preslice<aod::McParticles> perMcColMcParticles = aod::mcparticle::mcCollisionId;

  PresliceUnsorted<soa::SmallGroups<aod::BestCollisionsFwd>> perColReassociated2dTracks = o2::aod::fwdtrack::collisionId;
  PresliceUnsorted<soa::SmallGroups<aod::BestCollisionsFwd3d>> perColReassociated3dTracks = o2::aod::fwdtrack::collisionId;

  // =========================
  //      Preslice : MC
  // =========================

  PresliceUnsorted<aod::McCollisionLabels> collisionPerMcCollision = aod::mccollisionlabel::mcCollisionId;

  //  configurables for containers
  //  TODO: flow of HF will need to be done vs. invariant mass, in the signal and side-band regions
  //        either 1) add invariant mass axis or 2) define several containers for different inv. mass regions
  //        Note: don't forget to check inv. mass separately for D0 and D0bar candidate

  struct : ConfigurableGroup {
    std::string prefix = "ConfigAxis_group";
    ConfigurableAxis axisMass{"axisMass", {1, 1.5848, 2.1848}, "axis of invariant mass of candidates"};
    ConfigurableAxis binsMixingMultiplicity{"binsMixingMultiplicity", {VARIABLE_WIDTH, 0, 5, 10, 20, 30, 40, 50, 100.1}, "multiplicity bins for event mixing"};
    ConfigurableAxis binsMixingVertex{"binsMixingVertex", {20, -10, 10}, "vertex bins for event mixing"};
    ConfigurableAxis axisCentrality{"axisCentrality", {VARIABLE_WIDTH, 0, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100}, "centrality axis for histograms"};
    ConfigurableAxis axisChi2Ndf{"axisChi2Ndf", {100, 0, 100}, "chi2/ndf axis for MFT histograms"};
    ConfigurableAxis axisNClusters{"axisNClusters", {9, 1, 10}, "axis for number of clusters of MFT tracks"};
    ConfigurableAxis axisEtaEfficiency{"axisEtaEfficiency", {1, -1.0, 1.0}, "eta axis for efficiency histograms"};
    ConfigurableAxis axisEtaAssociated{"axisEtaAssociated", {48, -4, -2}, "eta axis for MFT histograms"};
    ConfigurableAxis axisEtaTrigger{"axisEtaTrigger", {48, -1, 1}, "eta axis for TPC histograms"};
    ConfigurableAxis axisDcaXY{"axisDcaXY", {100, 0, 2}, "dcaXY axis for MFT histograms"};
    ConfigurableAxis axisDcaZ{"axisDcaZ", {100, -2, 2}, "dcaZ axis for MFT histograms"};
    ConfigurableAxis axisDeltaPhi{"axisDeltaPhi", {72, -PIHalf, PIHalf * 3}, "delta phi axis for histograms"};
    ConfigurableAxis axisDeltaEta{"axisDeltaEta", {48, -2.4, 2.4}, "delta eta axis for histograms"};
    ConfigurableAxis axisMultiplicity{"axisMultiplicity", {VARIABLE_WIDTH, 0, 5, 10, 20, 30, 40, 50, 100.1}, "multiplicity axis for histograms"};
    ConfigurableAxis axisPhi{"axisPhi", {72, 0, TwoPI}, "phi axis for histograms"};
    ConfigurableAxis axisPt{"axisPt", {72, 0, 36}, "pt axis for histograms"};
    ConfigurableAxis axisPtAssoc{"axisPtAssoc", {VARIABLE_WIDTH, 0.2, 0.5, 1, 1.5, 2, 3, 4, 6, 10}, "pt associated axis for histograms"};
    ConfigurableAxis axisPtEfficiency{"axisPtEfficiency", {VARIABLE_WIDTH, 0.2, 10}, "pt axis for efficiency histograms"};
    ConfigurableAxis axisPtTrigger{"axisPtTrigger", {VARIABLE_WIDTH, 0.2, 0.5, 1, 1.5, 2, 3, 4, 6, 10}, "pt trigger axis for histograms"};
    ConfigurableAxis axisVertex{"axisVertex", {20, -10, 10}, "vertex axis for histograms"};
    ConfigurableAxis axisVertexEfficiency{"axisVertexEfficiency", {1, -10, 10}, "vertex axis for efficiency histograms"};
    ConfigurableAxis axisAmplitudeFit{"axisAmplitudeFit", {5000, 0, 1000}, "FT0A amplitude axis"};
    ConfigurableAxis axisChannelFt0a{"axisChannelFt0a", {96, 0.0, 96.0}, "FT0A channel axis"};
    ConfigurableAxis axisSamples{"axisSamples", {10, 0, 10}, "sample axis for correlation containers"};
    ConfigurableAxis axisChID{"axisChID", {220, 0, 220}, "FIT channel ID"};
  } configAxis;

  HistogramRegistry registry{"registry"};
  PairCuts mPairCuts;

  // Correlation containers used for data
  OutputObj<CorrelationContainer> sameEvent{"sameEvent"};
  OutputObj<CorrelationContainer> mixedEvent{"mixedEvent"};
  OutputObj<CorrelationContainer> sameEventTpcMft{"sameEvent_TPC_MFT"};
  OutputObj<CorrelationContainer> mixedEventTpcMft{"mixedEvent_TPC_MFT"};
  OutputObj<CorrelationContainer> sameEventTpcFt0a{"sameEvent_TPC_FT0A"};
  OutputObj<CorrelationContainer> mixedEventTpcFt0a{"mixedEvent_TPC_FT0A"};
  OutputObj<CorrelationContainer> sameEventMftFt0a{"sameEvent_MFT_FT0A"};
  OutputObj<CorrelationContainer> mixedEventMftFt0a{"mixedEvent_MFT_FT0A"};
  OutputObj<CorrelationContainer> sameEventMftMft{"sameEvent_MFT_MFT"};
  OutputObj<CorrelationContainer> mixedEventMftMft{"mixedEvent_MFT_MFT"};
  OutputObj<CorrelationContainer> sameEventHf{"sameEventHf"};
  OutputObj<CorrelationContainer> mixedEventHf{"mixedEventHf"};

  template <DataType DataType, CorrelationCase CorrelationCase, CorrelatedParticles CorrelatedParticles>
  void addHistograms()
  {
    registry.add(Form("%s%s%shEtaTrigger", WhatDataType[DataType].data(), WhatCorrelationCase[CorrelationCase].data(), WhatParticles[CorrelatedParticles].data()), "", {HistType::kTH1D, {configAxis.axisEtaTrigger}});
    registry.add(Form("%s%s%shPhiTrigger", WhatDataType[DataType].data(), WhatCorrelationCase[CorrelationCase].data(), WhatParticles[CorrelatedParticles].data()), "", {HistType::kTH1D, {configAxis.axisPhi}});
    registry.add(Form("%s%s%shPtTrigger", WhatDataType[DataType].data(), WhatCorrelationCase[CorrelationCase].data(), WhatParticles[CorrelatedParticles].data()), "", {HistType::kTH1D, {configAxis.axisPt}});
    registry.add(Form("%s%s%shYieldsTrigger", WhatDataType[DataType].data(), WhatCorrelationCase[CorrelationCase].data(), WhatParticles[CorrelatedParticles].data()), "", {HistType::kTH3F, {configAxis.axisMultiplicity, configAxis.axisPt, configAxis.axisEtaTrigger}});
    registry.add(Form("%s%s%shEtaPhiTrigger", WhatDataType[DataType].data(), WhatCorrelationCase[CorrelationCase].data(), WhatParticles[CorrelatedParticles].data()), "", {HistType::kTH3F, {configAxis.axisMultiplicity, configAxis.axisEtaTrigger, configAxis.axisPhi}});
    registry.add(Form("%s%s%shEtaAssociated", WhatDataType[DataType].data(), WhatCorrelationCase[CorrelationCase].data(), WhatParticles[CorrelatedParticles].data()), "", {HistType::kTH1D, {configAxis.axisEtaAssociated}});
    registry.add(Form("%s%s%shPhiAssociated", WhatDataType[DataType].data(), WhatCorrelationCase[CorrelationCase].data(), WhatParticles[CorrelatedParticles].data()), "", {HistType::kTH1D, {configAxis.axisPhi}});
    registry.add(Form("%s%s%shEtaPhiAssociated", WhatDataType[DataType].data(), WhatCorrelationCase[CorrelationCase].data(), WhatParticles[CorrelatedParticles].data()), "", {HistType::kTH3F, {configAxis.axisMultiplicity, configAxis.axisEtaAssociated, configAxis.axisPhi}});
  }

  void addMftHistograms()
  {
    registry.add("Data/Mft/hAmbiguityOfMftTracks", "hAmbiguityOfMftTracks", {HistType::kTH1D, {{MftTrackAmbiguityStep::NMftAmbiguitySteps, -0.5, +MftTrackAmbiguityStep::NMftAmbiguitySteps - 0.5}}});
    std::array<std::string, MftTrackAmbiguityStep::NMftAmbiguitySteps> labelsAmbiguityOfMftTracks{};
    labelsAmbiguityOfMftTracks[MftTrackAmbiguityStep::AllMftTracks] = "all MFT tracks";
    labelsAmbiguityOfMftTracks[MftTrackAmbiguityStep::AfterTrackSelection] = "MFT tracks after selection";
    labelsAmbiguityOfMftTracks[MftTrackAmbiguityStep::NumberOfAmbiguousTracks] = "how much tracks are ambigous";
    labelsAmbiguityOfMftTracks[MftTrackAmbiguityStep::NumberOfNonAmbiguousTracks] = "how much tracks are non-ambiguous";
    registry.get<TH1>(HIST("Data/Mft/hAmbiguityOfMftTracks"))->SetMinimum(0);

    for (int iBin = 0; iBin < MftTrackAmbiguityStep::NMftAmbiguitySteps; iBin++) {
      registry.get<TH1>(HIST("Data/Mft/hAmbiguityOfMftTracks"))->GetXaxis()->SetBinLabel(iBin + 1, labelsAmbiguityOfMftTracks[iBin].data());
    }

    registry.add("Data/Mft/hMftTracksSelection", "hMftTracksSelection", {HistType::kTH1D, {{MftTrackSelectionStep::NMftTrackSelectionSteps, -0.5, +MftTrackSelectionStep::NMftTrackSelectionSteps - 0.5}}});
    std::array<std::string, MftTrackSelectionStep::NMftTrackSelectionSteps> labelsMftTracksSelection{};
    labelsMftTracksSelection[MftTrackSelectionStep::NoSelection] = "all MFT tracks";
    labelsMftTracksSelection[MftTrackSelectionStep::Eta] = "MFT tracks after eta selection";
    labelsMftTracksSelection[MftTrackSelectionStep::Cluster] = "MFT tracks after clusters selection";
    labelsMftTracksSelection[MftTrackSelectionStep::Pt] = "MFT tracks after pT selection";
    labelsMftTracksSelection[MftTrackSelectionStep::DCAxy] = "MFT tracks after DCAxy selection";
    labelsMftTracksSelection[MftTrackSelectionStep::DCAz] = "MFT tracks after DCAz selection";
    labelsMftTracksSelection[MftTrackSelectionStep::Chi2OverNdf] = "MFT tracks after Chi2OverNdf selection";
    labelsMftTracksSelection[MftTrackSelectionStep::Phi] = "MFT tracks after phi selection";
    labelsMftTracksSelection[MftTrackSelectionStep::IsLTF] = "Linear Track Finder MFT tracks";
    labelsMftTracksSelection[MftTrackSelectionStep::IsCA] = "Cellular Automaton MFT tracks";
    registry.get<TH1>(HIST("Data/Mft/hMftTracksSelection"))->SetMinimum(0);

    for (int iBin = 0; iBin < MftTrackSelectionStep::NMftTrackSelectionSteps; iBin++) {
      registry.get<TH1>(HIST("Data/Mft/hMftTracksSelection"))->GetXaxis()->SetBinLabel(iBin + 1, labelsMftTracksSelection[iBin].data());
    }

    registry.add("Data/Mft/hReassociationMftTracks", "hReassociationMftTracks", {HistType::kTH1D, {{ReassociationMftTracks::NReassociationMftTracksSteps, -0.5, +ReassociationMftTracks::NReassociationMftTracksSteps - 0.5}}});
    std::array<std::string, ReassociationMftTracks::NReassociationMftTracksSteps> labelsReassociationMftTracks{};
    labelsReassociationMftTracks[ReassociationMftTracks::NotReassociatedMftTracks] = "Ambiguous MFT tracks after track selection";
    labelsReassociationMftTracks[ReassociationMftTracks::ReassociatedMftTracks] = "Reassociated MFT tracks by DCAxy method";
    registry.get<TH1>(HIST("Data/Mft/hReassociationMftTracks"))->SetMinimum(0);

    for (int iBin = 0; iBin < ReassociationMftTracks::NReassociationMftTracksSteps; iBin++) {
      registry.get<TH1>(HIST("Data/Mft/hReassociationMftTracks"))->GetXaxis()->SetBinLabel(iBin + 1, labelsReassociationMftTracks[iBin].data());
    }

    registry.add("Data/Mft/hChi2OverNdfMft", "", {HistType::kTH1D, {configAxis.axisChi2Ndf}});
    registry.add("Data/Mft/hPtMft", "", {HistType::kTH1D, {configAxis.axisPt}});
    registry.add("Data/Mft/hEtaVsZVertex", "", {HistType::kTH2D, {configAxis.axisEtaAssociated, configAxis.axisVertex}});
    registry.add("Data/Mft/hPtVsClustersLTF", "", {HistType::kTH2D, {configAxis.axisPt, configAxis.axisNClusters}});
    registry.add("Data/Mft/hPtVsClustersCA", "", {HistType::kTH2D, {configAxis.axisPt, configAxis.axisNClusters}});
    registry.add("Data/Mft/hDcaXYMft", "", {HistType::kTH1D, {configAxis.axisDcaXY}});
    registry.add("Data/Mft/hDcaZMft", "", {HistType::kTH1D, {configAxis.axisDcaZ}});
    registry.add("Data/Mft/hNMftTracks", "", {HistType::kTH1F, {configAxis.axisMultiplicity}});
    registry.add("Data/Mft/hNBestCollisionFwd", "", {HistType::kTH1F, {configAxis.axisMultiplicity}});
  }

  void addFt0Histograms()
  {
    registry.add("Data/FT0Amp", "", {HistType::kTH2F, {configAxis.axisChID, configAxis.axisAmplitudeFit}});
    registry.add("Data/FT0AmpCorr", "", {HistType::kTH2F, {configAxis.axisChID, configAxis.axisAmplitudeFit}});
    registry.add("Data/hFT0EtaVsZVertex", "", {HistType::kTH2D, {configAxis.axisEtaAssociated, configAxis.axisVertex}});

    registry.add("Data/FT0IsInnerOrOuter", "FT0IsInnerOrOuter", {HistType::kTH1D, {{FT0InnerOrOuter::NFT0InnerOrOuterSteps, -0.5, +FT0InnerOrOuter::NFT0InnerOrOuterSteps - 0.5}}});
    std::array<std::string, FT0InnerOrOuter::NFT0InnerOrOuterSteps> labels{};
    labels[FT0InnerOrOuter::FT0InnerRing] = "FT0InnerRing";
    labels[FT0InnerOrOuter::FT0OuterRing] = "FT0OuterRing";
    registry.get<TH1>(HIST("Data/FT0IsInnerOrOuter"))->SetMinimum(0);

    for (int iBin = 0; iBin < FT0InnerOrOuter::NFT0InnerOrOuterSteps; iBin++) {
      registry.get<TH1>(HIST("Data/FT0IsInnerOrOuter"))->GetXaxis()->SetBinLabel(iBin + 1, labels[iBin].data());
    }
  }

  //  =========================
  //      init()
  //  =========================
  void init(InitContext&)
  {
    ccdb->setURL(configCcdb.ccdbUrl);
    ccdbApi.init("http://alice-ccdb.cern.ch");
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    ccdb->setCreatedNotAfter(std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count());
    LOGF(info, "Getting alignment offsets from the CCDB...");
    offsetFT0 = ccdb->getForTimeStamp<std::vector<o2::detectors::AlignParam>>("FT0/Calib/Align", configCcdb.noLaterThan.value);
    // offsetFV0 = ccdb->getForTimeStamp<std::vector<o2::detectors::AlignParam>>("FV0/Calib/Align", configCcdb.noLaterThan.value);
    LOGF(info, "Offset for FT0A: x = %.3f y = %.3f z = %.3f\n", (*offsetFT0)[0].getX(), (*offsetFT0)[0].getY(), (*offsetFT0)[0].getZ());
    LOGF(info, "Offset for FT0C: x = %.3f y = %.3f z = %.3f\n", (*offsetFT0)[1].getX(), (*offsetFT0)[1].getY(), (*offsetFT0)[1].getZ());
    // LOGF(info, "Offset for FV0-left: x = %.3f y = %.3f z = %.3f\n", (*offsetFV0)[0].getX(), (*offsetFV0)[0].getY(), (*offsetFV0)[0].getZ());
    // LOGF(info, "Offset for FV0-right: x = %.3f y = %.3f z = %.3f\n", (*offsetFV0)[1].getX(), (*offsetFV0)[1].getY(), (*offsetFV0)[1].getZ());
    // fv0Det = o2::fv0::Geometry::instance(o2::fv0::Geometry::eUninitialized);

    //  =========================
    //      Event histograms
    //  =========================

    rctChecker.init(configCollision.setRCTFlagCheckerLabel, configCollision.requireZDCCheck, configCollision.requireRCTFlagCheckerLimitAcceptanceAsBad, true);
    correlationAnalysisRctChecker.init({kFT0Bad, kITSBad, kTPCBadTracking, kTPCBadPID, kMFTBad, kITSLimAccMCRepr, kMFTLimAccMCRepr, kTPCLimAccMCRepr});

    if (!configTask.removeQAForSystematics) {
      registry.add("Data/hVtxZ", "v_{z} (cm)", {HistType::kTH1D, {configAxis.axisVertex}});
      registry.add("Data/hNTracks", "", {HistType::kTH1F, {configAxis.axisMultiplicity}});
      registry.add(Form("Data/hMultiplicity_%s", WhatMultiplicityEstimator[configCollision.multiplicityEstimator].data()), "", {HistType::kTH1D, {configAxis.axisMultiplicity}});
      registry.add("Data/hMultiplicityTracksSize", "", {HistType::kTH1D, {configAxis.axisMultiplicity}});
      registry.add("Data/hMultiplicityUsed", "", {HistType::kTH1D, {configAxis.axisMultiplicity}});
      registry.add(Form("Data/hCentrality_%s", WhatCentralityEstimator[configCollision.centralityEstimator].data()), "", {HistType::kTH1D, {configAxis.axisCentrality}});
      registry.add("Data/hCentralityWeighted", "", {HistType::kTH1D, {configAxis.axisCentrality}});
      registry.add("Data/hCentralityUsed", "", {HistType::kTH1D, {configAxis.axisCentrality}});

      registry.add("Data/hEventCounter", "hEventCounter", {HistType::kTH1D, {{EventSelectionStep::NEventSelectionSteps, -0.5, +EventSelectionStep::NEventSelectionSteps - 0.5}}});
      std::array<std::string, EventSelectionStep::NEventSelectionSteps> labels{};
      labels[EventSelectionStep::AllEvents] = "all";
      labels[EventSelectionStep::AfterEventSelection] = "after Physics selection";
      registry.get<TH1>(HIST("Data/hEventCounter"))->SetMinimum(0);

      for (int iBin = 0; iBin < EventSelectionStep::NEventSelectionSteps; iBin++) {
        registry.get<TH1>(HIST("Data/hEventCounter"))->GetXaxis()->SetBinLabel(iBin + 1, labels[iBin].data());
      }

      registry.add("Data/hPreciseEventCounter", "hPreciseEventCounter", {HistType::kTH1D, {{SpecificEventSelectionStep::NSpecificEventSelectionSteps, -0.5, +SpecificEventSelectionStep::NSpecificEventSelectionSteps - 0.5}}});
      std::array<std::string, SpecificEventSelectionStep::NSpecificEventSelectionSteps> labelsPreciseEventSelection{};
      labelsPreciseEventSelection[SpecificEventSelectionStep::AllEventsPrecise] = "all";
      labelsPreciseEventSelection[SpecificEventSelectionStep::IsSel8] = "sel8";
      labelsPreciseEventSelection[SpecificEventSelectionStep::IsNoSameBunchPileup] = "IsNoSameBunchPileup";
      labelsPreciseEventSelection[SpecificEventSelectionStep::IsGoodItsLayersAll] = "IsGoodItsLayersAll";
      labelsPreciseEventSelection[SpecificEventSelectionStep::IsGoodZvtxFT0vsPV] = "IsGoodZvtxFT0vsPV";
      labelsPreciseEventSelection[SpecificEventSelectionStep::IsNoCollInRofStandard] = "IsNoCollInRofStandard";
      labelsPreciseEventSelection[SpecificEventSelectionStep::IsNoCollInRofStrict] = "IsNoCollInRofStrict";
      labelsPreciseEventSelection[SpecificEventSelectionStep::IsNoCollInTimeRangeStandard] = "IsNoCollInTimeRangeStandard";
      labelsPreciseEventSelection[SpecificEventSelectionStep::IsNoCollInTimeRangeStrict] = "IsNoCollInTimeRangeStrict";
      labelsPreciseEventSelection[SpecificEventSelectionStep::IsNoHighMultCollInPrevRof] = "IsNoHighMultCollInPrevRof";
      labelsPreciseEventSelection[SpecificEventSelectionStep::IsRctFlagChecked] = "IsRctFlagChecked";
      labelsPreciseEventSelection[SpecificEventSelectionStep::IsFoundFT0] = "IsFoundFT0";
      registry.get<TH1>(HIST("Data/hPreciseEventCounter"))->SetMinimum(0);

      for (int iBin = 0; iBin < SpecificEventSelectionStep::NSpecificEventSelectionSteps; iBin++) {
        registry.get<TH1>(HIST("Data/hPreciseEventCounter"))->GetXaxis()->SetBinLabel(iBin + 1, labelsPreciseEventSelection[iBin].data());
      }

      mPairCuts.SetHistogramRegistry(&registry);
      if (configCentral.pairCut->get("Photon") > 0 || configCentral.pairCut->get("K0") > 0 || configCentral.pairCut->get("Lambda") > 0 || configCentral.pairCut->get("Phi") > 0 || configCentral.pairCut->get("Rho") > 0) {
        mPairCuts.SetPairCut(PairCuts::Photon, configCentral.pairCut->get("Photon"));
        mPairCuts.SetPairCut(PairCuts::K0, configCentral.pairCut->get("K0"));
        mPairCuts.SetPairCut(PairCuts::Lambda, configCentral.pairCut->get("Lambda"));
        mPairCuts.SetPairCut(PairCuts::Phi, configCentral.pairCut->get("Phi"));
        mPairCuts.SetPairCut(PairCuts::Rho, configCentral.pairCut->get("Rho"));
      }
    }

    //  =========================
    //      Declaration of correlation containers and their respective axis
    //  =========================

    std::vector<AxisSpec> const corrAxis = {{configAxis.axisDeltaEta, "#Delta#eta"},
                                            {configAxis.axisPtAssoc, "p_{T} (GeV/c)"},
                                            {configAxis.axisPtTrigger, "p_{T} (GeV/c)"},
                                            {configAxis.axisMultiplicity, "multiplicity"},
                                            {configAxis.axisDeltaPhi, "#Delta#varphi (rad)"},
                                            {configAxis.axisVertex, "z-vtx (cm)"}};
    std::vector<AxisSpec> const corrAxisEta = {{configAxis.axisSamples, "sampling"},
                                               {configAxis.axisVertex, "z-vtx (cm)"},
                                               {configAxis.axisEtaAssociated, "#eta_{associated}"},
                                               {configAxis.axisEtaTrigger, "#eta_{trigger}"},
                                               {configAxis.axisDeltaPhi, "#Delta#varphi (rad)"},
                                               {configAxis.axisDeltaEta, "#Delta#eta"}};
    std::vector<AxisSpec> const corrAxisVariations = {{configAxis.axisSamples, "sampling"},
                                                      {configAxis.axisVertex, "z-vtx (cm)"},
                                                      {configAxis.axisPtTrigger, "p_{T} (GeV/c)"},
                                                      {configAxis.axisMultiplicity, "multiplicity"},
                                                      {configAxis.axisDeltaPhi, "#Delta#varphi (rad)"},
                                                      {configAxis.axisDeltaEta, "#Delta#eta"}};
    std::vector<AxisSpec> const effAxis = {{configAxis.axisEtaEfficiency, "#eta"},
                                           {configAxis.axisPtEfficiency, "p_{T} (GeV/c)"},
                                           {configAxis.axisVertexEfficiency, "z-vtx (cm)"}};
    std::vector<AxisSpec> const hfUserAxis = {{configAxis.axisMass, "m_{inv} (GeV/c^{2})"}};
    // std::vector<AxisSpec> const userAxis = {{configAxis.axisSamples, "sampling"}};
    // std::vector<AxisSpec> const hfUserAxis = {{configAxis.axisMass, "m_{inv} (GeV/c^{2})"},
    //                                           {configAxis.axisSamples, "sampling"}};

    //  =========================
    //  Initialization of histograms and CorrelationContainers for TpcTpc cases
    //  =========================

    if (doprocessSameTpcTpcChCh) {
      if (!configTask.removeQAForSystematics) {
        addHistograms<Data, TpcTpc, ChPartChPart>();
      }

      if (!configTask.doEtaDependentFlow) {
        sameEvent.setObject(new CorrelationContainer("sameEvent", "sameEvent", corrAxis, effAxis, {}));
        mixedEvent.setObject(new CorrelationContainer("mixedEvent", "mixedEvent", corrAxis, effAxis, {}));
      } else {
        sameEvent.setObject(new CorrelationContainer("sameEvent", "sameEvent", corrAxisEta, effAxis, {}));
        mixedEvent.setObject(new CorrelationContainer("mixedEvent", "mixedEvent", corrAxisEta, effAxis, {}));
      }
    }

    // if (doprocessSameTpcTpcD0Ch) {
    //   if (!configTask.removeQAForSystematics) {
    //     addHistograms<Data, TpcTpc, D0ChPart>();
    //   }

    //   sameEventHf.setObject(new CorrelationContainer("sameEventHf", "sameEventHf", corrAxis, effAxis, hfUserAxis));
    //   mixedEventHf.setObject(new CorrelationContainer("mixedEventHf", "mixedEventHf", corrAxis, effAxis, hfUserAxis));
    // }

    // if (doprocessSameTpcTpcLcCh) {
    //   if (!configTask.removeQAForSystematics) {
    //     addHistograms<Data, TpcTpc, LcChPart>();
    //   }

    //   sameEventHf.setObject(new CorrelationContainer("sameEventHf", "sameEventHf", corrAxis, effAxis, hfUserAxis));
    //   mixedEventHf.setObject(new CorrelationContainer("mixedEventHf", "mixedEventHf", corrAxis, effAxis, hfUserAxis));
    // }

    //  =========================
    //  Initialization of histograms and CorrelationContainers for MftMft cases
    //  =========================

    if (doprocessSameMftMftChChReassociated3d) {

      if (!configTask.removeQAForSystematics) {
        addHistograms<Data, MftMft, ChPartChPart>();
        addMftHistograms();
        registry.add("Data/hMultiplicity_uncorrected_vs_corrected", "", {HistType::kTH2D, {{configAxis.axisMultiplicity}, {configAxis.axisMultiplicity}}});
      }

      if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
        registry.add("Trig_hist_MFT_MFT", "", {HistType::kTHnSparseF, {{configAxis.axisSamples, configAxis.axisVertex, configAxis.axisPtTrigger}}});
        sameEvent.setObject(new CorrelationContainer("sameEvent", "sameEvent", corrAxis, effAxis, {}));
        mixedEvent.setObject(new CorrelationContainer("mixedEvent", "mixedEvent", corrAxis, effAxis, {}));
      } else {
        registry.add("Trig_hist_MFT_MFT", "", {HistType::kTHnSparseF, {{configAxis.axisSamples, configAxis.axisVertex, configAxis.axisPtTrigger}}});
        sameEventMftMft.setObject(new CorrelationContainer("sameEvent_MFT_MFT", "sameEvent_MFT_MFT", corrAxisVariations, effAxis, {}));
        mixedEventMftMft.setObject(new CorrelationContainer("mixedEvent_MFT_MFT", "mixedEvent_MFT_MFT", corrAxisVariations, effAxis, {}));
      }
    }

    //  =========================
    //  Initialization of histograms and CorrelationContainers for TpcMft cases
    //  =========================

    // if (doprocessSameTpcMftChCh || doprocessSameTpcMftChChReassociated || doprocessSameTpcMftChChReassociated3d || doprocessSameTpcMftChChNonAmbiguous || doprocessSameTpcMftChChReassociated3dMcReconstructed) {
    if (doprocessSameTpcMftChCh || doprocessSameTpcMftChChReassociated3d || doprocessSameTpcMftChChNonAmbiguous || doprocessSameTpcMftChChReassociated3dMcReconstructed) {

      if (!configTask.removeQAForSystematics) {
        addHistograms<Data, TpcMft, ChPartChPart>();
        addMftHistograms();
        registry.add("Data/hMultiplicity_uncorrected_vs_corrected", "", {HistType::kTH2D, {{configAxis.axisMultiplicity}, {configAxis.axisMultiplicity}}});
      }

      if (!configTask.removeQAForSystematics && doprocessSameTpcMftChChReassociated3dMcReconstructed) {

        registry.add("McRec/hMcReconstructedMftSelection", "hPreciseEventCounter", {HistType::kTH1D, {{McReconstructedMftSelectionStep::McReconstructedMftSelectionStep, -0.5, +McReconstructedMftSelectionStep::McReconstructedMftSelectionStep - 0.5}}});
        std::array<std::string, McReconstructedMftSelectionStep::McReconstructedMftSelectionStep> labelsMcReconstructedMftSelectionStep{};
        labelsMcReconstructedMftSelectionStep[McReconstructedMftSelectionStep::AllMcRecMftTracks] = "all MFT tracks";
        labelsMcReconstructedMftSelectionStep[McReconstructedMftSelectionStep::SelectedMcRecMftTracks] = "selected MFT tracks";
        labelsMcReconstructedMftSelectionStep[McReconstructedMftSelectionStep::McRecMftTracksHasMcParticle] = "has MC particle";
        labelsMcReconstructedMftSelectionStep[McReconstructedMftSelectionStep::McRecMftTracksIsPrimary] = "is primary";
        labelsMcReconstructedMftSelectionStep[McReconstructedMftSelectionStep::McRecMftTracksIsSecondary] = "is secondary";
        labelsMcReconstructedMftSelectionStep[McReconstructedMftSelectionStep::McRecMftTracksIsMcMatched] = "is mc matched";
        labelsMcReconstructedMftSelectionStep[McReconstructedMftSelectionStep::McRecMftTracksIsNotMcMatched] = "is not mc matched";
        registry.get<TH1>(HIST("McRec/hMcReconstructedMftSelection"))->SetMinimum(0);

        for (int iBin = 0; iBin < McReconstructedMftSelectionStep::McReconstructedMftSelectionStep; iBin++) {
          registry.get<TH1>(HIST("McRec/hMcReconstructedMftSelection"))->GetXaxis()->SetBinLabel(iBin + 1, labelsMcReconstructedMftSelectionStep[iBin].data());
        }
      }

      if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
        registry.add("Trig_hist_TPC_MFT", "", {HistType::kTHnSparseF, {{configAxis.axisSamples, configAxis.axisVertex, configAxis.axisPtTrigger}}});
        sameEvent.setObject(new CorrelationContainer("sameEvent", "sameEvent", corrAxis, effAxis, {}));
        mixedEvent.setObject(new CorrelationContainer("mixedEvent", "mixedEvent", corrAxis, effAxis, {}));
      } else if (configTask.doEtaDependentFlow) {
        registry.add("Trig_hist_TPC_MFT", "", {HistType::kTHnSparseF, {{configAxis.axisSamples, configAxis.axisVertex, configAxis.axisEtaTrigger}}});
        sameEventTpcMft.setObject(new CorrelationContainer("sameEvent_TPC_MFT", "sameEvent_TPC_MFT", corrAxisEta, effAxis, {}));
        mixedEventTpcMft.setObject(new CorrelationContainer("mixedEvent_TPC_MFT", "mixedEvent_TPC_MFT", corrAxisEta, effAxis, {}));
      } else {
        registry.add("Trig_hist_TPC_MFT", "", {HistType::kTHnSparseF, {{configAxis.axisSamples, configAxis.axisVertex, configAxis.axisPtTrigger}}});
        sameEventTpcMft.setObject(new CorrelationContainer("sameEvent_TPC_MFT", "sameEvent_TPC_MFT", corrAxisVariations, effAxis, {}));
        mixedEventTpcMft.setObject(new CorrelationContainer("mixedEvent_TPC_MFT", "mixedEvent_TPC_MFT", corrAxisVariations, effAxis, {}));
      }
    }

    // if (doprocessSameTpcMftD0Ch || doprocessSameTpcMftD0ChReassociated) {
    if (doprocessSameTpcMftD0Ch) {
      if (!configTask.removeQAForSystematics) {
        addHistograms<Data, TpcMft, D0ChPart>();
        addMftHistograms();
      }

      sameEventHf.setObject(new CorrelationContainer("sameEventHf", "sameEventHf", corrAxis, effAxis, hfUserAxis));
      mixedEventHf.setObject(new CorrelationContainer("mixedEventHf", "mixedEventHf", corrAxis, effAxis, hfUserAxis));
    }

    // if (doprocessSameTpcMftLcCh || doprocessSameTpcMftLcChReassociated) {
    if (doprocessSameTpcMftLcCh) {

      if (!configTask.removeQAForSystematics) {
        addHistograms<Data, TpcMft, LcChPart>();
        addMftHistograms();
      }

      sameEventHf.setObject(new CorrelationContainer("sameEventHf", "sameEventHf", corrAxis, effAxis, hfUserAxis));
      mixedEventHf.setObject(new CorrelationContainer("mixedEventHf", "mixedEventHf", corrAxis, effAxis, hfUserAxis));
    }

    //  =========================
    //  Initialization of histograms and CorrelationContainers for TpcFv0a cases
    //  =========================

    // if (doprocessSameTpcFv0aChCh) {
    //   addHistograms<Data, TpcFv0a, ChPartChPart>();

    //   if (!configTask.doEtaDependentFlow) {
    //     sameEvent.setObject(new CorrelationContainer("sameEvent", "sameEvent", corrAxis, effAxis, {}));
    //     mixedEvent.setObject(new CorrelationContainer("mixedEvent", "mixedEvent", corrAxis, effAxis, {}));
    //   } else {
    //     sameEvent.setObject(new CorrelationContainer("sameEvent", "sameEvent", corrAxisEta, effAxis, {}));
    //     mixedEvent.setObject(new CorrelationContainer("mixedEvent", "mixedEvent", corrAxisEta, effAxis, {}));
    //   }
    // }

    // if (doprocessSameTpcFv0aD0Ch) {
    //   addHistograms<Data, TpcFv0a, D0ChPart>();

    //   sameEventHf.setObject(new CorrelationContainer("sameEventHf", "sameEventHf", corrAxis, effAxis, hfUserAxis));
    //   mixedEventHf.setObject(new CorrelationContainer("mixedEventHf", "mixedEventHf", corrAxis, effAxis, hfUserAxis));
    // }

    // if (doprocessSameTpcFv0aLcCh) {
    //   addHistograms<Data, TpcFv0a, LcChPart>();

    //   sameEventHf.setObject(new CorrelationContainer("sameEventHf", "sameEventHf", corrAxis, effAxis, hfUserAxis));
    //   mixedEventHf.setObject(new CorrelationContainer("mixedEventHf", "mixedEventHf", corrAxis, effAxis, hfUserAxis));
    // }

    //  =========================
    //  Initialization of histograms and CorrelationContainers for MftFv0a cases
    //  =========================

    // // if (doprocessSameMftFv0aChCh || doprocessSameMftFv0aChChReassociated || doprocessSameMftFv0aReassociated3d || doprocessSameMftFv0aChChNonAmbiguous) {
    // if (doprocessSameMftFv0aChCh || doprocessSameMftFv0aChChReassociated || doprocessSameMftFv0aChChNonAmbiguous) {
    //   addHistograms<Data, MftFv0a, ChPartChPart>();
    //   addMftHistograms();

    //   if (!configTask.doEtaDependentFlow) {
    //     sameEvent.setObject(new CorrelationContainer("sameEvent", "sameEvent", corrAxis, effAxis, {}));
    //     mixedEvent.setObject(new CorrelationContainer("mixedEvent", "mixedEvent", corrAxis, effAxis, {}));
    //   } else {
    //     sameEvent.setObject(new CorrelationContainer("sameEvent", "sameEvent", corrAxisEta, effAxis, {}));
    //     mixedEvent.setObject(new CorrelationContainer("mixedEvent", "mixedEvent", corrAxisEta, effAxis, {}));
    //   }
    // }

    //  =========================
    //  Initialization of histograms and CorrelationContainers for TpcFt0a cases
    //  =========================

    if (doprocessSameTpcFt0aChCh) {
      if (!configTask.removeQAForSystematics) {
        addHistograms<Data, TpcFt0a, ChPartChPart>();
        addFt0Histograms();
      }

      if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
        registry.add("Trig_hist_TPC_FT0A", "", {HistType::kTHnSparseF, {{configAxis.axisSamples, configAxis.axisVertex, configAxis.axisPtTrigger}}});
        sameEvent.setObject(new CorrelationContainer("sameEvent", "sameEvent", corrAxis, effAxis, {}));
        mixedEvent.setObject(new CorrelationContainer("mixedEvent", "mixedEvent", corrAxis, effAxis, {}));
      } else if (configTask.doEtaDependentFlow) {
        registry.add("Trig_hist_TPC_FT0A", "", {HistType::kTHnSparseF, {{configAxis.axisSamples, configAxis.axisVertex, configAxis.axisEtaTrigger}}});
        sameEventTpcFt0a.setObject(new CorrelationContainer("sameEvent_TPC_FT0A", "sameEvent_TPC_FT0A", corrAxisEta, effAxis, {}));
        mixedEventTpcFt0a.setObject(new CorrelationContainer("mixedEvent_TPC_FT0A", "mixedEvent_TPC_FT0A", corrAxisEta, effAxis, {}));
      } else {
        registry.add("Trig_hist_TPC_FT0A", "", {HistType::kTHnSparseF, {{configAxis.axisSamples, configAxis.axisVertex, configAxis.axisPtTrigger}}});
        sameEventTpcFt0a.setObject(new CorrelationContainer("sameEvent_TPC_FT0A", "sameEvent_TPC_FT0A", corrAxisVariations, effAxis, {}));
        mixedEventTpcFt0a.setObject(new CorrelationContainer("mixedEvent_TPC_FT0A", "mixedEvent_TPC_FT0A", corrAxisVariations, effAxis, {}));
      }
    }

    if (doprocessSameTpcFt0aD0Ch) {

      if (!configTask.removeQAForSystematics) {
        addHistograms<Data, TpcFt0a, D0ChPart>();
        registry.add("Data/FT0Amp", "", {HistType::kTH2F, {configAxis.axisChID, configAxis.axisAmplitudeFit}});
        registry.add("Data/FT0AmpCorr", "", {HistType::kTH2F, {configAxis.axisChID, configAxis.axisAmplitudeFit}});
      }

      sameEventHf.setObject(new CorrelationContainer("sameEventHf", "sameEventHf", corrAxis, effAxis, hfUserAxis));
      mixedEventHf.setObject(new CorrelationContainer("mixedEventHf", "mixedEventHf", corrAxis, effAxis, hfUserAxis));
    }

    if (doprocessSameTpcFt0aLcCh) {

      if (!configTask.removeQAForSystematics) {
        addHistograms<Data, TpcFt0a, LcChPart>();
        registry.add("Data/FT0Amp", "", {HistType::kTH2F, {configAxis.axisChID, configAxis.axisAmplitudeFit}});
        registry.add("Data/FT0AmpCorr", "", {HistType::kTH2F, {configAxis.axisChID, configAxis.axisAmplitudeFit}});
      }

      sameEventHf.setObject(new CorrelationContainer("sameEventHf", "sameEventHf", corrAxis, effAxis, hfUserAxis));
      mixedEventHf.setObject(new CorrelationContainer("mixedEventHf", "mixedEventHf", corrAxis, effAxis, hfUserAxis));
    }

    //  =========================
    //  Initialization of histograms and CorrelationContainers for MftFt0a cases
    //  =========================

    // if (doprocessSameMftFt0aChCh || doprocessSameMftFt0aChChReassociated || doprocessSameMftFt0aChChReassociated3d || doprocessSameMftFt0aChChNonAmbiguous) {
    if (doprocessSameMftFt0aChCh || doprocessSameMftFt0aChChReassociated3d || doprocessSameMftFt0aChChNonAmbiguous || doprocessSameMftFt0aChChReassociated3dMcReconstructed) {

      if (!configTask.removeQAForSystematics) {
        addHistograms<Data, MftFt0a, ChPartChPart>();
        addMftHistograms();
        addFt0Histograms();
      }

      if (!configTask.removeQAForSystematics && doprocessSameMftFt0aChChReassociated3dMcReconstructed) {

        registry.add("McRec/hMcReconstructedMftSelection", "hPreciseEventCounter", {HistType::kTH1D, {{McReconstructedMftSelectionStep::McReconstructedMftSelectionStep, -0.5, +McReconstructedMftSelectionStep::McReconstructedMftSelectionStep - 0.5}}});
        std::array<std::string, McReconstructedMftSelectionStep::McReconstructedMftSelectionStep> labelsMcReconstructedMftSelectionStep{};
        labelsMcReconstructedMftSelectionStep[McReconstructedMftSelectionStep::AllMcRecMftTracks] = "all MFT tracks";
        labelsMcReconstructedMftSelectionStep[McReconstructedMftSelectionStep::SelectedMcRecMftTracks] = "selected MFT tracks";
        labelsMcReconstructedMftSelectionStep[McReconstructedMftSelectionStep::McRecMftTracksHasMcParticle] = "has MC particle";
        labelsMcReconstructedMftSelectionStep[McReconstructedMftSelectionStep::McRecMftTracksIsPrimary] = "is primary";
        labelsMcReconstructedMftSelectionStep[McReconstructedMftSelectionStep::McRecMftTracksIsSecondary] = "is secondary";
        labelsMcReconstructedMftSelectionStep[McReconstructedMftSelectionStep::McRecMftTracksIsMcMatched] = "is mc matched";
        labelsMcReconstructedMftSelectionStep[McReconstructedMftSelectionStep::McRecMftTracksIsNotMcMatched] = "is not mc matched";
        registry.get<TH1>(HIST("McRec/hMcReconstructedMftSelection"))->SetMinimum(0);

        for (int iBin = 0; iBin < McReconstructedMftSelectionStep::McReconstructedMftSelectionStep; iBin++) {
          registry.get<TH1>(HIST("McRec/hMcReconstructedMftSelection"))->GetXaxis()->SetBinLabel(iBin + 1, labelsMcReconstructedMftSelectionStep[iBin].data());
        }
      }

      if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
        registry.add("Trig_hist_MFT_FT0A", "", {HistType::kTHnSparseF, {{configAxis.axisSamples, configAxis.axisVertex, configAxis.axisPtTrigger}}});
        sameEvent.setObject(new CorrelationContainer("sameEvent", "sameEvent", corrAxis, effAxis, {}));
        mixedEvent.setObject(new CorrelationContainer("mixedEvent", "mixedEvent", corrAxis, effAxis, {}));
      } else if (configTask.doEtaDependentFlow) {
        registry.add("Trig_hist_MFT_FT0A", "", {HistType::kTHnSparseF, {{configAxis.axisSamples, configAxis.axisVertex, configAxis.axisEtaTrigger}}});
        sameEventMftFt0a.setObject(new CorrelationContainer("sameEvent_MFT_FT0A", "sameEvent_MFT_FT0A", corrAxisEta, effAxis, {}));
        mixedEventMftFt0a.setObject(new CorrelationContainer("mixedEvent_MFT_FT0A", "mixedEvent_MFT_FT0A", corrAxisEta, effAxis, {}));
      } else {
        registry.add("Trig_hist_MFT_FT0A", "", {HistType::kTHnSparseF, {{configAxis.axisSamples, configAxis.axisVertex, configAxis.axisPtTrigger}}});
        sameEventMftFt0a.setObject(new CorrelationContainer("sameEvent_MFT_FT0A", "sameEvent_MFT_FT0A", corrAxisVariations, effAxis, {}));
        mixedEventMftFt0a.setObject(new CorrelationContainer("mixedEvent_MFT_FT0A", "mixedEvent_MFT_FT0A", corrAxisVariations, effAxis, {}));
      }
    }

    //  =========================
    //  Initialization of histograms and CorrelationContainers for TpcFt0c cases
    //  =========================

    if (doprocessSameTpcFt0cChCh) {

      if (!configTask.removeQAForSystematics) {
        addHistograms<Data, TpcFt0c, ChPartChPart>();
        addFt0Histograms();
      }

      if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
        registry.add("Trig_hist_TPC_FT0C", "", {HistType::kTHnSparseF, {{configAxis.axisSamples, configAxis.axisVertex, configAxis.axisPtTrigger}}});
        sameEvent.setObject(new CorrelationContainer("sameEvent", "sameEvent", corrAxis, effAxis, {}));
        mixedEvent.setObject(new CorrelationContainer("mixedEvent", "mixedEvent", corrAxis, effAxis, {}));
      } else if (configTask.doEtaDependentFlow) {
        registry.add("Trig_hist_TPC_FT0C", "", {HistType::kTHnSparseF, {{configAxis.axisSamples, configAxis.axisVertex, configAxis.axisEtaTrigger}}});
        sameEvent.setObject(new CorrelationContainer("sameEvent", "sameEvent", corrAxisEta, effAxis, {}));
        mixedEvent.setObject(new CorrelationContainer("mixedEvent", "mixedEvent", corrAxisEta, effAxis, {}));
      } else {
        registry.add("Trig_hist_TPC_FT0C", "", {HistType::kTHnSparseF, {{configAxis.axisSamples, configAxis.axisVertex, configAxis.axisPtTrigger}}});
        sameEvent.setObject(new CorrelationContainer("sameEvent", "sameEvent", corrAxisVariations, effAxis, {}));
        mixedEvent.setObject(new CorrelationContainer("mixedEvent", "mixedEvent", corrAxisVariations, effAxis, {}));
      }
    }

    if (doprocessSameTpcFt0cD0Ch) {

      if (!configTask.removeQAForSystematics) {
        addHistograms<Data, TpcFt0c, D0ChPart>();
        registry.add("Data/FT0Amp", "", {HistType::kTH2F, {configAxis.axisChID, configAxis.axisAmplitudeFit}});
        registry.add("Data/FT0AmpCorr", "", {HistType::kTH2F, {configAxis.axisChID, configAxis.axisAmplitudeFit}});
      }

      sameEventHf.setObject(new CorrelationContainer("sameEventHf", "sameEventHf", corrAxis, effAxis, hfUserAxis));
      mixedEventHf.setObject(new CorrelationContainer("mixedEventHf", "mixedEventHf", corrAxis, effAxis, hfUserAxis));
    }

    if (doprocessSameTpcFt0cLcCh) {

      if (!configTask.removeQAForSystematics) {
        addHistograms<Data, TpcFt0c, LcChPart>();
        registry.add("Data/FT0Amp", "", {HistType::kTH2F, {configAxis.axisChID, configAxis.axisAmplitudeFit}});
        registry.add("Data/FT0AmpCorr", "", {HistType::kTH2F, {configAxis.axisChID, configAxis.axisAmplitudeFit}});
      }

      sameEventHf.setObject(new CorrelationContainer("sameEventHf", "sameEventHf", corrAxis, effAxis, hfUserAxis));
      mixedEventHf.setObject(new CorrelationContainer("mixedEventHf", "mixedEventHf", corrAxis, effAxis, hfUserAxis));
    }

    //  =========================
    //  Initialization of histograms and CorrelationContainers for Ft0aFt0c cases
    //  =========================

    if (doprocessSameFt0aFt0cChCh) {

      if (!configTask.removeQAForSystematics) {
        addHistograms<Data, Ft0aFt0c, ChPartChPart>();
        addFt0Histograms();
        registry.add("Data/FT0Amp", "", {HistType::kTH2F, {configAxis.axisChID, configAxis.axisAmplitudeFit}});
        registry.add("Data/FT0AmpCorr", "", {HistType::kTH2F, {configAxis.axisChID, configAxis.axisAmplitudeFit}});
      }

      if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
        registry.add("Trig_hist_FT0A_FT0C", "", {HistType::kTHnSparseF, {{configAxis.axisSamples, configAxis.axisVertex, configAxis.axisPtTrigger}}});
        sameEvent.setObject(new CorrelationContainer("sameEvent", "sameEvent", corrAxis, effAxis, {}));
        mixedEvent.setObject(new CorrelationContainer("mixedEvent", "mixedEvent", corrAxis, effAxis, {}));
      } else if (configTask.doEtaDependentFlow) {
        registry.add("Trig_hist_FT0A_FT0C", "", {HistType::kTHnSparseF, {{configAxis.axisSamples, configAxis.axisVertex, configAxis.axisEtaTrigger}}});
        sameEvent.setObject(new CorrelationContainer("sameEvent", "sameEvent", corrAxisEta, effAxis, {}));
        mixedEvent.setObject(new CorrelationContainer("mixedEvent", "mixedEvent", corrAxisEta, effAxis, {}));
      } else {
        registry.add("Trig_hist_FT0A_FT0C", "", {HistType::kTHnSparseF, {{configAxis.axisSamples, configAxis.axisVertex, configAxis.axisPtTrigger}}});
        sameEvent.setObject(new CorrelationContainer("sameEvent", "sameEvent", corrAxisVariations, effAxis, {}));
        mixedEvent.setObject(new CorrelationContainer("mixedEvent", "mixedEvent", corrAxisVariations, effAxis, {}));
      }
    }

    //  =========================
    //  Initialization of histograms and CorrelationContainers for McGen cases
    //  =========================

    if (doprocessSameMcGen) {

      registry.add(Form("MC/hCentrality_%s", WhatCentralityEstimator[configCollision.centralityEstimator].data()), "", {HistType::kTH1D, {configAxis.axisCentrality}});
      registry.add("MC/hCentralityUsed", "", {HistType::kTH1D, {configAxis.axisCentrality}});
      registry.add("MC/hMultiplicity_multMCFT0C", "", {HistType::kTH1D, {configAxis.axisMultiplicity}});
      registry.add("MC/hMultiplicityTracksSize", "", {HistType::kTH1D, {configAxis.axisMultiplicity}});
      registry.add("MC/hMultiplicityUsed", "", {HistType::kTH1D, {configAxis.axisMultiplicity}});

      registry.add("MC/hMixedMultiplicity_multMCFT0C_coll1", "", {HistType::kTH1D, {configAxis.axisMultiplicity}});
      registry.add("MC/hMixedMultiplicityTracksSize_coll1", "", {HistType::kTH1D, {configAxis.axisMultiplicity}});
      registry.add("MC/hMixedMultiplicityUsed_coll1", "", {HistType::kTH1D, {configAxis.axisMultiplicity}});
      registry.add("MC/hMixedCentrality_coll1", "", {HistType::kTH1D, {configAxis.axisCentrality}});
      registry.add("MC/hMixedCentralityUsed_coll1", "", {HistType::kTH1D, {configAxis.axisCentrality}});
      registry.add("MC/hMixedMultiplicity_multMCFT0C_coll2", "", {HistType::kTH1D, {configAxis.axisMultiplicity}});
      registry.add("MC/hMixedMultiplicityTracksSize_coll2", "", {HistType::kTH1D, {configAxis.axisMultiplicity}});
      registry.add("MC/hMixedMultiplicityUsed_coll2", "", {HistType::kTH1D, {configAxis.axisMultiplicity}});
      registry.add("MC/hMixedCentrality_coll2", "", {HistType::kTH1D, {configAxis.axisCentrality}});
      registry.add("MC/hMixedCentralityUsed_coll2", "", {HistType::kTH1D, {configAxis.axisCentrality}});

      if (configTask.chooseCorrelationCase.value == static_cast<int>(CorrelationCase::TpcTpc)) {
        addHistograms<Mc, TpcTpc, ChPartChPart>();
      } else if (configTask.chooseCorrelationCase.value == static_cast<int>(CorrelationCase::TpcMft)) {
        addHistograms<Mc, TpcMft, ChPartChPart>();
      } else if (configTask.chooseCorrelationCase.value == static_cast<int>(CorrelationCase::TpcFv0a)) {
        addHistograms<Mc, TpcFv0a, ChPartChPart>();
      } else if (configTask.chooseCorrelationCase.value == static_cast<int>(CorrelationCase::MftFv0a)) {
        addHistograms<Mc, MftFv0a, ChPartChPart>();
      } else if (configTask.chooseCorrelationCase.value == static_cast<int>(CorrelationCase::TpcFt0a)) {
        addHistograms<Mc, TpcFt0a, ChPartChPart>();
      } else if (configTask.chooseCorrelationCase.value == static_cast<int>(CorrelationCase::MftFt0a)) {
        addHistograms<Mc, MftFt0a, ChPartChPart>();
      } else if (configTask.chooseCorrelationCase.value == static_cast<int>(CorrelationCase::TpcFt0c)) {
        addHistograms<Mc, TpcFt0c, ChPartChPart>();
      } else if (configTask.chooseCorrelationCase.value == static_cast<int>(CorrelationCase::Ft0aFt0c)) {
        addHistograms<Mc, Ft0aFt0c, ChPartChPart>();
      }

      if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
        registry.add("Trig_hist", "", {HistType::kTHnSparseF, {{configAxis.axisSamples, configAxis.axisVertex, configAxis.axisPtTrigger}}});
        sameEvent.setObject(new CorrelationContainer("sameEvent", "sameEvent", corrAxis, effAxis, {}));
        mixedEvent.setObject(new CorrelationContainer("mixedEvent", "mixedEvent", corrAxis, effAxis, {}));
      } else if (configTask.doEtaDependentFlow) {
        registry.add("Trig_hist", "", {HistType::kTHnSparseF, {{configAxis.axisSamples, configAxis.axisVertex, configAxis.axisEtaTrigger}}});
        sameEvent.setObject(new CorrelationContainer("sameEvent", "sameEvent", corrAxisEta, effAxis, {}));
        mixedEvent.setObject(new CorrelationContainer("mixedEvent", "mixedEvent", corrAxisEta, effAxis, {}));
      } else {
        registry.add("Trig_hist", "", {HistType::kTHnSparseF, {{configAxis.axisSamples, configAxis.axisVertex, configAxis.axisPtTrigger}}});
        sameEvent.setObject(new CorrelationContainer("sameEvent", "sameEvent", corrAxisVariations, effAxis, {}));
        mixedEvent.setObject(new CorrelationContainer("mixedEvent", "mixedEvent", corrAxisVariations, effAxis, {}));
      }
    }

    if (doprocessTrackEfficiencies) {
      if (!configTask.removeQAForSystematics) {
        registry.add("MC/hEfficiencyTrigger", "", {HistType::kTH3D, {{configAxis.axisPtTrigger}, {configAxis.axisEtaTrigger}, {configAxis.axisVertex}}});
        registry.add("MC/hEfficiencyAssociated", "", {HistType::kTH3D, {{configAxis.axisPtTrigger}, {configAxis.axisEtaAssociated}, {configAxis.axisVertex}}});
        registry.add("Data/hEfficiencyTrigger", "", {HistType::kTH3D, {{configAxis.axisPtTrigger}, {configAxis.axisEtaTrigger}, {configAxis.axisVertex}}});
        registry.add("Data/hEfficiencyAssociated", "", {HistType::kTH3D, {{configAxis.axisPtAssoc}, {configAxis.axisEtaAssociated}, {configAxis.axisVertex}}});
      }
    }

    registry.print();
  } // End of init() function

  // =========================
  //      Quality assessment functions
  // =========================

  template <DataType DataType, CorrelationCase CorrelationCase, CorrelatedParticles CorrelatedParticles>
  void fillTriggerQa(float multiplicity, float const& eta, float const& phi, float const& pt)
  {
    registry.fill(HIST(WhatDataType[DataType]) + HIST(WhatCorrelationCase[CorrelationCase]) + HIST(WhatParticles[CorrelatedParticles]) + HIST("hPtTrigger"), pt);
    registry.fill(HIST(WhatDataType[DataType]) + HIST(WhatCorrelationCase[CorrelationCase]) + HIST(WhatParticles[CorrelatedParticles]) + HIST("hEtaTrigger"), eta);
    registry.fill(HIST(WhatDataType[DataType]) + HIST(WhatCorrelationCase[CorrelationCase]) + HIST(WhatParticles[CorrelatedParticles]) + HIST("hPhiTrigger"), phi);
    registry.fill(HIST(WhatDataType[DataType]) + HIST(WhatCorrelationCase[CorrelationCase]) + HIST(WhatParticles[CorrelatedParticles]) + HIST("hYieldsTrigger"), multiplicity, pt, eta);
    registry.fill(HIST(WhatDataType[DataType]) + HIST(WhatCorrelationCase[CorrelationCase]) + HIST(WhatParticles[CorrelatedParticles]) + HIST("hEtaPhiTrigger"), multiplicity, eta, phi);
  }

  template <DataType DataType, CorrelationCase CorrelationCase, CorrelatedParticles CorrelatedParticles>
  void fillAssociatedQa(float multiplicity, float const& eta, float const& phi)
  {
    registry.fill(HIST(WhatDataType[DataType]) + HIST(WhatCorrelationCase[CorrelationCase]) + HIST(WhatParticles[CorrelatedParticles]) + HIST("hEtaAssociated"), eta);
    registry.fill(HIST(WhatDataType[DataType]) + HIST(WhatCorrelationCase[CorrelationCase]) + HIST(WhatParticles[CorrelatedParticles]) + HIST("hPhiAssociated"), phi);
    registry.fill(HIST(WhatDataType[DataType]) + HIST(WhatCorrelationCase[CorrelationCase]) + HIST(WhatParticles[CorrelatedParticles]) + HIST("hEtaPhiAssociated"), multiplicity, eta, phi);
  }

  // =========================
  //      Helper functions
  // =========================

  // HfProngSpecies getSpecies(int pdgCode)
  // {
  //   switch (std::abs(pdgCode)) {
  //     case PDG_t::kPiPlus: // positive or negative pion
  //       return HfProngSpecies::Pion;
  //     case PDG_t::kKPlus: // positive or negative kaon
  //       return HfProngSpecies::Kaon;
  //     case PDG_t::kProton: // proton or proton bar
  //       return HfProngSpecies::Proton;
  //     default: // NOTE. The efficiency histogram is hardcoded to contain 4 species. Anything special will have the last slot.
  //       return HfProngSpecies::NHfProngSpecies;
  //   }
  // }

  template <typename TCollision>
  int64_t getMultiplicityEstimator(const TCollision& collision, bool isSameEvent)
  {
    switch (configCollision.multiplicityEstimator) {
      case MultiplicityEstimators::MultNTracksPV:
        if (isSameEvent && !configTask.removeQAForSystematics) {
          registry.fill(HIST("Data/hMultiplicity_multNTracksPV"), collision.multNTracksPV());
        }
        return collision.multNTracksPV();
      case MultiplicityEstimators::MultNumContrib:
        if (isSameEvent && !configTask.removeQAForSystematics) {
          registry.fill(HIST("Data/hMultiplicity_multNumContrib"), collision.numContrib());
        }
        return collision.numContrib();
      case MultiplicityEstimators::MultFT0C:
        if (isSameEvent && !configTask.removeQAForSystematics) {
          registry.fill(HIST("Data/hMultiplicity_multFT0C"), collision.multFT0C());
        }
        return collision.multFT0C();
      case MultiplicityEstimators::MultFT0M:
        if (isSameEvent && !configTask.removeQAForSystematics) {
          registry.fill(HIST("Data/hMultiplicity_multFT0M"), collision.multFT0M());
        }
        return collision.multFT0M();
      default:
        return collision.multNTracksPV();
    }
  }

  template <DataType DataType, typename TCollision>
  float getCentralityEstimator(TCollision const& collision, bool isSameEvent)
  {
    switch (configCollision.centralityEstimator) {
      case CentralityEstimators::CentFT0C:
        if (isSameEvent && !configTask.removeQAForSystematics) {
          registry.fill(HIST(WhatDataType[DataType]) + HIST("hCentrality_centFT0C"), collision.centFT0C());
        }
        return collision.centFT0C();
      case CentralityEstimators::CentFT0CVariant1:
        if (isSameEvent && !configTask.removeQAForSystematics) {
          registry.fill(HIST(WhatDataType[DataType]) + HIST("hCentrality_centFT0CVariant1"), collision.centFT0CVariant1());
        }
        return collision.centFT0CVariant1();
      case CentralityEstimators::CentFT0M:
        if (isSameEvent && !configTask.removeQAForSystematics) {
          registry.fill(HIST(WhatDataType[DataType]) + HIST("hCentrality_centFT0M"), collision.centFT0M());
        }
        return collision.centFT0M();
      default:
        return collision.centFT0C();
    }
  }

  template <typename TTrack, typename TTrackAssoc>
  float getDPhiStar(TTrack const& track1, TTrackAssoc const& track2, float radius, int magField)
  {
    float charge1 = track1.sign();
    float charge2 = track2.sign();

    float phi1 = track1.phi();
    float phi2 = track2.phi();

    float pt1 = track1.pt();
    float pt2 = track2.pt();

    int fbSign = (magField > 0) ? 1 : -1;

    float dPhiStar = phi1 - phi2 - charge1 * fbSign * std::asin(0.075 * radius / pt1) + charge2 * fbSign * std::asin(0.075 * radius / pt2);

    if (dPhiStar > constants::math::PI) {
      dPhiStar = constants::math::TwoPI - dPhiStar;
    }
    if (dPhiStar < -constants::math::PI) {
      dPhiStar = -constants::math::TwoPI - dPhiStar;
    }

    return dPhiStar;
  }

  int getMagneticField(uint64_t timestamp)
  {
    // Get the magnetic field
    static o2::parameters::GRPMagField* grpo = nullptr;
    if (grpo == nullptr) {
      grpo = ccdb->getForTimeStamp<o2::parameters::GRPMagField>("/GLO/Config/GRPMagField", timestamp);
      if (grpo == nullptr) {
        LOGF(fatal, "GRP object not found for timestamp %llu", timestamp);
        return 0;
      }
      LOGF(info, "Retrieved GRP for timestamp %llu with magnetic field of %d kG", timestamp, grpo->getNominalL3Field());
    }
    return grpo->getNominalL3Field();
  }

  double getPhiFT0(uint chno, int i)
  {
    ft0Det.calculateChannelCenter();
    auto chPos = ft0Det.getChannelCenter(chno);
    return RecoDecay::phi(chPos.X() + (*offsetFT0)[i].getX(), chPos.Y() + (*offsetFT0)[i].getY());
  }

  // double getPhiFV0(unsigned int chno) const
  // {
  //   int const cellsInLeft[] = {0, 1, 2, 3, 8, 9, 10, 11, 16, 17, 18, 19, 24, 25, 26, 27, 32, 40, 33, 41, 34, 42, 35, 43};
  //   bool const isChnoInLeft = std::find(std::begin(cellsInLeft), std::end(cellsInLeft), chno) != std::end(cellsInLeft);
  //   float offsetX{}, offsetY{};
  //   if (isChnoInLeft) {
  //     offsetX = (*offsetFV0)[0].getX();
  //     offsetY = (*offsetFV0)[0].getY();
  //   } else {
  //     offsetX = (*offsetFV0)[1].getX();
  //     offsetY = (*offsetFV0)[1].getY();
  //   }

  //   o2::fv0::Point3Dsimple chPos{};
  //   chPos = fv0Det->getReadoutCenter(chno);

  //   // if (configTask.isReadoutCenter)
  //   //   chPos = fv0Det->getReadoutCenter(chno);
  //   // else
  //   //   chPos = fv0Det->getCellCenter(chno);

  //   return RecoDecay::phi(chPos.x + offsetX, chPos.y + offsetY);
  // }

  double getEtaFT0(uint chno, int i)
  {
    ft0Det.calculateChannelCenter();
    auto chPos = ft0Det.getChannelCenter(chno);
    auto x = chPos.X() + (*offsetFT0)[i].getX();
    auto y = chPos.Y() + (*offsetFT0)[i].getY();
    auto z = chPos.Z() + (*offsetFT0)[i].getZ();
    if (chno >= MinFt0cCell) {
      z = -z;
    }
    auto r = std::sqrt(x * x + y * y);
    auto theta = std::atan2(r, z);
    return -std::log(std::tan(0.5 * theta));
  }

  // double getEtaFV0(unsigned int chno) const
  // {
  //   int const cellsInLeft[] = {0, 1, 2, 3, 8, 9, 10, 11, 16, 17, 18, 19, 24, 25, 26, 27, 32, 40, 33, 41, 34, 42, 35, 43};
  //   bool const isChnoInLeft = std::find(std::begin(cellsInLeft), std::end(cellsInLeft), chno) != std::end(cellsInLeft);
  //   float offsetX{}, offsetY{}, offsetZ{};
  //   if (isChnoInLeft) {
  //     offsetX = (*offsetFV0)[0].getX();
  //     offsetY = (*offsetFV0)[0].getY();
  //     offsetZ = (*offsetFV0)[0].getZ();
  //   } else {
  //     offsetX = (*offsetFV0)[1].getX();
  //     offsetY = (*offsetFV0)[1].getY();
  //     offsetZ = (*offsetFV0)[1].getZ();
  //   }

  //   o2::fv0::Point3Dsimple chPos{};
  //   chPos = fv0Det->getReadoutCenter(chno);
  //   // if (configTask.isReadoutCenter)
  //   //   chPos = fv0Det->getReadoutCenter(chno);
  //   // else
  //   //   chPos = fv0Det->getCellCenter(chno);

  //   auto x = chPos.x + offsetX;
  //   auto y = chPos.y + offsetY;
  //   auto z = chPos.z + offsetZ;
  //   auto r = std::sqrt(x * x + y * y);
  //   auto theta = std::atan2(r, z);
  //   return -std::log(std::tan(0.5 * theta));
  // }

  template <typename TFT0s>
  void getChannel(TFT0s const& ft0, std::size_t const& iCh, int& id, int fitType, float& amplitude)
  {
    int rID{0};
    if (fitType == isFT0C) {
      id = ft0.channelC()[iCh] + MinFt0cCell;
      rID = id + MinFt0cCell;
      amplitude = ft0.amplitudeC()[iCh];
    } else if (fitType == isFT0A) {
      id = ft0.channelA()[iCh];
      rID = id;
      amplitude = ft0.amplitudeA()[iCh];
    } else {
      LOGF(fatal, "Cor Index %d out of range", fitType);
    }
    if (!configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/FT0Amp"), rID, amplitude);
    }
    amplitude = amplitude / cstFT0RelGain[id];
    if (!configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/FT0AmpCorr"), rID, amplitude);
    }
  }

  void loadGain(aod::BCsWithTimestamps::iterator const& bc)
  {
    cstFT0RelGain.clear();
    // cstFT0RelGain = {};
    std::string fullPath;

    auto timestamp = bc.timestamp();
    constexpr int ChannelsFT0 = 208;
    if (configFit.cfgCorrLevel == 0) {
      for (auto i{0u}; i < ChannelsFT0; i++) {
        cstFT0RelGain.push_back(1.);
      }
    } else {
      fullPath = configFit.cfgGainEqPath;
      fullPath += "/FT0";
      const auto objft0Gain = ccdb->getForTimeStamp<std::vector<float>>(fullPath, timestamp);
      if (!objft0Gain) {
        for (auto i{0u}; i < ChannelsFT0; i++) {
          cstFT0RelGain.push_back(1.);
        }
      } else {
        cstFT0RelGain = *(objft0Gain);
      }
    }
  }

  int isInnerOrOuter(int channelId, int fitType)
  {
    if (fitType == isFT0C) {
      if (channelId >= FT0DetectorChannels::FT0CInnerRingMin && channelId <= FT0DetectorChannels::FT0CInnerRingMax) {
        if (!configTask.removeQAForSystematics) {
          registry.fill(HIST("Data/FT0IsInnerOrOuter"), FT0InnerOrOuter::FT0InnerRing);
        }
        return FT0InnerOrOuter::FT0InnerRing;
      } else if (channelId >= FT0DetectorChannels::FT0COuterRingMin && channelId <= FT0DetectorChannels::FT0COuterRingMax) {
        if (!configTask.removeQAForSystematics) {
          registry.fill(HIST("Data/FT0IsInnerOrOuter"), FT0InnerOrOuter::FT0OuterRing);
        }
        return FT0InnerOrOuter::FT0OuterRing;
      }
      LOGF(fatal, "Channel ID %d out of range for FT0C", channelId);
      return FT0InnerOrOuter::FT0Error;
    } else if (fitType == isFT0A) {
      if (channelId >= FT0DetectorChannels::FT0AInnerRingMin && channelId <= FT0DetectorChannels::FT0AInnerRingMax) {
        if (!configTask.removeQAForSystematics) {
          registry.fill(HIST("Data/FT0IsInnerOrOuter"), FT0InnerOrOuter::FT0InnerRing);
        }
        return FT0InnerOrOuter::FT0InnerRing;
      } else if (channelId >= FT0DetectorChannels::FT0AOuterRingMin && channelId <= FT0DetectorChannels::FT0AOuterRingMax) {
        if (!configTask.removeQAForSystematics) {
          registry.fill(HIST("Data/FT0IsInnerOrOuter"), FT0InnerOrOuter::FT0OuterRing);
        }
        return FT0InnerOrOuter::FT0OuterRing;
      }
      LOGF(fatal, "Channel ID %d out of range for FT0A", channelId);
      return FT0InnerOrOuter::FT0Error;
    } else {
      LOGF(fatal, "Fit type %d is not valid for FT0", fitType);
      return FT0InnerOrOuter::FT0Error;
    }
  }

  void loadEfficiencyCorrection(uint64_t timestamp)
  {
    if (areCorrectionsLoaded) {
      return;
    }
    if (!configTask.loadEfficienciesForTpc.value.empty()) {
      mEfficiencyTpc = ccdb->getForTimeStamp<TH3D>(configTask.loadEfficienciesForTpc, timestamp);
      if (mEfficiencyTpc == nullptr) {
        LOGF(fatal, "Could not load efficiency histogram for TPC tracks from %s", configTask.loadEfficienciesForTpc.value.c_str());
      }
      LOGF(info, "Loaded efficiency histogram from %s (%p)", configTask.loadEfficienciesForTpc.value.c_str(), static_cast<void*>(mEfficiencyTpc));
    }
    if (!configTask.loadEfficienciesForMft.value.empty()) {
      mEfficiencyMft = ccdb->getForTimeStamp<TH3D>(configTask.loadEfficienciesForMft, timestamp);
      if (mEfficiencyMft == nullptr) {
        LOGF(fatal, "Could not load efficiency histogram for MFT tracks from %s", configTask.loadEfficienciesForMft.value.c_str());
      }
      LOGF(info, "Loaded efficiency histogram from %s (%p)", configTask.loadEfficienciesForMft.value.c_str(), static_cast<void*>(mEfficiencyMft));
    }
    if (!configTask.loadEfficienciesForNch.value.empty()) {
      mEfficiencyNch = ccdb->getForTimeStamp<TH1D>(configTask.loadEfficienciesForNch, timestamp);
      if (!mEfficiencyNch) {
        LOGF(fatal, "Could not load efficiency histogram for Nch estimator from %s", configTask.loadEfficienciesForNch.value.c_str());
      }
      LOGF(info, "Loaded efficiency histogram from %s (%p)", configTask.loadEfficienciesForNch.value.c_str(), static_cast<void*>(mEfficiencyNch));
    }
    if (!configTask.loadCentralityWeight.value.empty()) {
      mCentralityWeight = ccdb->getForTimeStamp<TH1D>(configTask.loadCentralityWeight, timestamp);
      if (mCentralityWeight == nullptr) {
        LOGF(fatal, "Could not load centrality weight correction from %s", configTask.loadCentralityWeight.value.c_str());
      }
      LOGF(info, "Loaded centrality weight from %s (%p)", configTask.loadCentralityWeight.value.c_str(), static_cast<void*>(mCentralityWeight));
    }
    areCorrectionsLoaded = true;
  }

  bool getEfficiencyCorrectionTpc(float& weightTpc, float pt, float eta, float vertex)
  {
    float efficiencyTpc = 1.;

    if (mEfficiencyTpc) {
      int ptBin = mEfficiencyTpc->GetXaxis()->FindBin(pt);
      int etaBin = mEfficiencyTpc->GetYaxis()->FindBin(eta);
      int vertexBin = mEfficiencyTpc->GetZaxis()->FindBin(vertex);
      efficiencyTpc = mEfficiencyTpc->GetBinContent(ptBin, etaBin, vertexBin);
    }

    if (efficiencyTpc == 0) {
      return false;
    }

    weightTpc = 1. / efficiencyTpc;

    return true;
  }

  bool getEfficiencyCorrectionMft(float& weightMft, float pt, float eta, float vertex)
  {
    float efficiencyMft = 1.;

    if (mEfficiencyMft) {
      int ptBin = mEfficiencyMft->GetXaxis()->FindBin(pt);
      int etaBin = mEfficiencyMft->GetYaxis()->FindBin(eta);
      int vertexBin = mEfficiencyMft->GetZaxis()->FindBin(vertex);
      efficiencyMft = mEfficiencyMft->GetBinContent(ptBin, etaBin, vertexBin);
    }

    if (efficiencyMft == 0) {
      return false;
    }

    weightMft = 1. / efficiencyMft;

    return true;
  }

  template <typename TTracks>
  float getCorrectedMultiplicity(const TTracks& tracks) // function to count the number of tracks in the event and fill the histogram
  {
    float trackCounter = 0.f;
    auto weightMultiplicity = 1.0f;
    for (auto const& track : tracks) {

      if (std::abs(track.eta()) > configCentral.etaCentralTrackMax || track.pt() <= configCentral.ptCentralTrackMin || track.pt() >= configCentral.ptCentralTrackMax) {
        continue;
      }

      auto efficiencyNch = 1.0f;
      if (configTask.useEfficiencyCorrection) {

        if (mEfficiencyNch) {
          int ptBin = mEfficiencyNch->FindBin(track.pt());
          efficiencyNch = mEfficiencyNch->GetBinContent(ptBin);
        }

        if (efficiencyNch == 0) {
          // return false;
          efficiencyNch = 1.0f;
        }

        weightMultiplicity = 1. / efficiencyNch;
      } else {
        weightMultiplicity = 1.0f;
      }

      trackCounter += weightMultiplicity;
    }
    return trackCounter;
  }

  bool getCentralityWeight(float& weightCent, const float centrality)
  {
    float weight = 1.;
    if (mCentralityWeight) {
      weight = mCentralityWeight->GetBinContent(mCentralityWeight->FindBin(centrality));
    } else {
      weight = 1.0;
    }
    if (weight == 0) {
      return false;
    }

    if (!configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/hCentralityWeighted"), centrality, weight);
    }

    weightCent = weight;
    return true;
  }

  // =========================
  //      Cuts with functions
  // =========================

  template <typename TCollision, typename TTracks>
  bool isAcceptedEventActivity(TCollision const& collision, TTracks const& tracks, auto& multiplicity, float& centrality, float& centralityWeight)
  {
    if (configCollision.useMultiplicityFromTracks) {
      if (!configTask.removeQAForSystematics) {
        registry.fill(HIST("Data/hMultiplicityTracksSize"), tracks.size());
      }
      multiplicity = tracks.size();
    } else {
      multiplicity = getMultiplicityEstimator(collision, true);
    }

    centrality = getCentralityEstimator<Data>(collision, true);
    if (configCollision.useCentrality) {
      getCentralityWeight(centralityWeight, centrality);
      if (centrality < configCollision.minCentrality || centrality >= configCollision.maxCentrality) {
        return false;
      }
      if (!configTask.removeQAForSystematics) {
        registry.fill(HIST("Data/hCentralityUsed"), centrality);
      }
    } else {
      if (multiplicity < configCollision.minMultiplicity || multiplicity >= configCollision.maxMultiplicity) {
        return false;
      }
      if (!configTask.removeQAForSystematics) {
        registry.fill(HIST("Data/hMultiplicityUsed"), multiplicity);
      }
    }

    return true;
  }

  //  FIXME: Some collisions are rejected here, what causes (part of) differences with the D0 task
  template <typename TCollision>
  bool isAcceptedCollision(TCollision const& collision, bool fillHistograms = false)
  {
    if (fillHistograms && !configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/hEventCounter"), EventSelectionStep::AllEvents);
      registry.fill(HIST("Data/hPreciseEventCounter"), SpecificEventSelectionStep::AllEventsPrecise);
    }

    if (!collision.sel8()) {
      return false;
    }
    if (fillHistograms && !configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/hPreciseEventCounter"), SpecificEventSelectionStep::IsSel8);
    }
    if (configCollision.isApplySameBunchPileup && !collision.selection_bit(o2::aod::evsel::kNoSameBunchPileup)) {
      return false;
    }
    if (fillHistograms && !configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/hPreciseEventCounter"), SpecificEventSelectionStep::IsNoSameBunchPileup);
    }
    if (configCollision.isApplyGoodItsLayersAll && !collision.selection_bit(o2::aod::evsel::kIsGoodITSLayersAll)) {
      return false;
    }
    if (fillHistograms && !configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/hPreciseEventCounter"), SpecificEventSelectionStep::IsGoodItsLayersAll);
    }
    if (configCollision.isApplyGoodZvtxFT0vsPV && !collision.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV)) {
      return false;
    }
    if (fillHistograms && !configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/hPreciseEventCounter"), SpecificEventSelectionStep::IsGoodZvtxFT0vsPV);
    }
    if (configCollision.isApplyNoCollInRofStandard && !collision.selection_bit(o2::aod::evsel::kNoCollInRofStandard)) {
      return false;
    }
    if (fillHistograms && !configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/hPreciseEventCounter"), SpecificEventSelectionStep::IsNoCollInRofStandard);
    }
    if (configCollision.isApplyNoCollInRofStrict && !collision.selection_bit(o2::aod::evsel::kNoCollInRofStrict)) {
      return false;
    }
    if (fillHistograms && !configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/hPreciseEventCounter"), SpecificEventSelectionStep::IsNoCollInRofStrict);
    }
    if (configCollision.isApplyNoCollInTimeRangeStandard && !collision.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStandard)) {
      return false;
    }
    if (fillHistograms && !configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/hPreciseEventCounter"), SpecificEventSelectionStep::IsNoCollInTimeRangeStandard);
    }
    if (configCollision.isApplyNoCollInTimeRangeStrict && !collision.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStrict)) {
      return false;
    }
    if (fillHistograms && !configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/hPreciseEventCounter"), SpecificEventSelectionStep::IsNoCollInTimeRangeStrict);
    }
    if (configCollision.isApplyNoHighMultCollInPrevRof && !collision.selection_bit(o2::aod::evsel::kNoHighMultCollInPrevRof)) {
      return false;
    }
    if (fillHistograms && !configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/hPreciseEventCounter"), SpecificEventSelectionStep::IsNoHighMultCollInPrevRof);
    }
    if (configCollision.requireRCTFlagChecker && !rctChecker(collision)) {
      return false;
    }
    if (configCollision.requireCorrelationAnalysisRCTFlagChecker && !correlationAnalysisRctChecker(collision)) {
      return false;
    }
    if (fillHistograms && !configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/hPreciseEventCounter"), SpecificEventSelectionStep::IsRctFlagChecked);
    }
    if (configCollision.useNoFoundFT0Cut && !collision.has_foundFT0()) {
      return false;
    }
    if (fillHistograms && !configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/hPreciseEventCounter"), SpecificEventSelectionStep::IsFoundFT0);
    }

    if (!configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/hEventCounter"), EventSelectionStep::AfterEventSelection);
      registry.fill(HIST("Data/hVtxZ"), collision.posZ());
    }

    return true;
  }

  template <typename TTrack>
  bool isAcceptedCentralTrack(TTrack const& track)
  {
    if (std::abs(track.dcaXY()) > configCentral.dcaXYCentralTrackMax) {
      return false;
    }
    if (track.tpcNClsFound() < configCentral.minTpcClusters) {
      return false;
    }
    if (track.tpcNClsCrossedRows() < configCentral.minTpcCrossedRows) {
      return false;
    }
    if (track.itsNCls() < configCentral.minItsClusters) {
      return false;
    }
    return true;
  }

  template <typename TTrack>
  bool isAcceptedCandidate(TTrack const& candidate)
  {
    auto etaCandidate = candidate.eta();

    if constexpr (std::is_same_v<HfCandidatesSelLc, TTrack>) { // For now, that means we do LambdaC
      if (!(candidate.hfflag() & 1 << aod::hf_cand_3prong::DecayType::LcToPKPi)) {
        return false;
      }
      if (configCandidates.etaCandidateMax >= 0. && std::abs(etaCandidate) > configCandidates.etaCandidateMax) {
        return false;
      }
      if (configCandidates.yCandRecoMax >= 0. && std::abs(HfHelper::yLc(candidate)) > configCandidates.yCandRecoMax) {
        return false;
      }
      return true;
    } else { // For now, that means we do D0
      // Doesn't this exclude D0bar ?
      if (!(candidate.hfflag() & 1 << aod::hf_cand_2prong::DecayType::D0ToPiK)) {
        return false;
      }
      if (configCandidates.etaCandidateMax >= 0. && std::abs(etaCandidate) > configCandidates.etaCandidateMax) {
        return false;
      }
      if (configCandidates.yCandRecoMax >= 0. && std::abs(HfHelper::yD0(candidate)) > configCandidates.yCandRecoMax) {
        return false;
      }
      return true;
    }
  }

  //  TODO: Check how to put this into a Filter
  // I tried to put it as a filter, but filters for normal TPC tracks also apply to MFT tracks I think
  // and it seems that they are not compatible
  template <typename TTrack>
  bool isAcceptedMftTrack(TTrack const& mftTrack, float dcaXY, float dcaZ, bool fillHistograms)
  {
    // cut on the eta of MFT tracks
    if (mftTrack.eta() > configMft.etaMftTrackMax || mftTrack.eta() < configMft.etaMftTrackMin) {
      return false;
    }

    if (fillHistograms && !configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/Mft/hMftTracksSelection"), MftTrackSelectionStep::Eta);
    }

    // cut on the number of clusters of the reconstructed MFT track
    if (mftTrack.nClusters() < configMft.nClustersMftTrack) {
      return false;
    }

    if (fillHistograms && !configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/Mft/hMftTracksSelection"), MftTrackSelectionStep::Cluster);
    }

    // cut on the pT of MFT tracks (for test purposes)
    if (configMft.useMftPtCut && (mftTrack.pt() > configMft.ptMftTrackMax || mftTrack.pt() < configMft.ptMftTrackMin)) {
      return false;
    }

    if (fillHistograms && !configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/Mft/hPtMft"), mftTrack.pt());
      registry.fill(HIST("Data/Mft/hMftTracksSelection"), MftTrackSelectionStep::Pt);
    }

    if (configMft.cutOnDcaXY && std::abs(dcaXY) > configMft.mftMaxDCAxy) {
      return false;
    }

    if (fillHistograms && !configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/Mft/hMftTracksSelection"), MftTrackSelectionStep::DCAxy);
    }
    if (configMft.cutOnDcaZ && std::abs(dcaZ) > configMft.mftMaxDCAz) {
      return false;
    }

    if (fillHistograms && !configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/Mft/hDcaXYMft"), dcaXY);
      registry.fill(HIST("Data/Mft/hDcaZMft"), dcaZ);
      registry.fill(HIST("Data/Mft/hMftTracksSelection"), MftTrackSelectionStep::DCAz);
    }

    if (configMft.useMftChi2OverNdfCut) {
      float ndfMftTrack = std::max(2.0f * mftTrack.nClusters() - 5.0f, 1.0f);
      float mftChi2OverNdf = mftTrack.chi2() / ndfMftTrack;
      if (mftChi2OverNdf > configMft.maxChi2OverNdf) {
        return false;
      }
    }
    if (fillHistograms && !configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/Mft/hChi2OverNdfMft"), mftTrack.chi2() / std::max(2.0f * mftTrack.nClusters() - 5.0f, 1.0f));
      registry.fill(HIST("Data/Mft/hMftTracksSelection"), MftTrackSelectionStep::Chi2OverNdf);
    }

    if (configMft.useMftPhiCut) {
      auto phiMftTrack = mftTrack.phi();
      o2::math_utils::bringTo02Pi(phiMftTrack);
      if (phiMftTrack > configMft.phiMftTrackMax || phiMftTrack < configMft.phiMftTrackMin ||
          (phiMftTrack > configMft.phiMftTrackMiddleMin && phiMftTrack < configMft.phiMftTrackMiddleMax)) {
        return false;
      }
    }
    if (fillHistograms && !configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/Mft/hMftTracksSelection"), MftTrackSelectionStep::Phi);
    }

    // cut on the track algorithm of MFT tracks
    if (mftTrack.isCA()) {
      if (fillHistograms && !configTask.removeQAForSystematics) {
        registry.fill(HIST("Data/Mft/hMftTracksSelection"), MftTrackSelectionStep::IsCA);
        registry.fill(HIST("Data/Mft/hPtVsClustersCA"), mftTrack.pt(), mftTrack.nClusters());
      }

      if (configMft.useOnlyLTFTracks) {
        return false;
      }

    } else {
      if (fillHistograms && !configTask.removeQAForSystematics) {
        registry.fill(HIST("Data/Mft/hMftTracksSelection"), MftTrackSelectionStep::IsLTF);
        registry.fill(HIST("Data/Mft/hPtVsClustersLTF"), mftTrack.pt(), mftTrack.nClusters());
      }

      if (configMft.useOnlyCATracks) {
        return false;
      }
    }

    return true;
  }

  // Cut on ambiguous MFT tracks
  template <typename TTrack>
  bool isAmbiguousMftTrack(TTrack const& mftTrack, bool fillHistograms)
  {
    if (mftTrack.ambDegree() > 1) {
      if (fillHistograms && !configTask.removeQAForSystematics) {
        registry.fill(HIST("Data/Mft/hAmbiguityOfMftTracks"), MftTrackAmbiguityStep::NumberOfAmbiguousTracks);
      }
      return true;
    }

    if (fillHistograms && !configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/Mft/hAmbiguityOfMftTracks"), MftTrackAmbiguityStep::NumberOfNonAmbiguousTracks);
    }
    return false;
  }

  // ===============================================================================================================================================================================
  // ===============================================================================================================================================================================
  //      Correlation functions
  // ===============================================================================================================================================================================
  // ===============================================================================================================================================================================

  // ===============================================================================================================================================================================
  //      fillCorrelations
  // ===============================================================================================================================================================================

  template <typename TTarget, typename TTracksTrig, typename TTracksAssoc>
  void fillCorrelations(TTarget target, CorrelationContainer::CFStep step,
                        TTracksTrig const& tracksTrigger, TTracksAssoc const& tracksAssoc,
                        float multiplicity, float posZ, bool isSameEvent, int magneticField, float centralityWeight)
  {
    auto triggerWeight = 1.0f;
    auto associatedWeight = 1.0f;
    auto loopCounter = 0; // To avoid filling associated tracks QA many times, I fill it only for the first trigger track of the collision
    int sampleIndex = static_cast<int>(gRandom->Uniform(0, configTask.nSamples));

    // TRIGGER PARTICLE
    for (const auto& track1 : tracksTrigger) {
      loopCounter++;

      if constexpr (std::is_same_v<FilteredTracksWDcaSel, TTracksTrig>) {
        if (!isAcceptedCentralTrack(track1)) {
          continue;
        }
      }

      float const eta1 = track1.eta();
      float const pt1 = track1.pt();
      float const phi1 = track1.phi();

      if (configTask.useEfficiencyCorrection && !getEfficiencyCorrectionTpc(triggerWeight, pt1, eta1, posZ)) {
        continue;
      }

      //  TODO: add getter for NUE trigger efficiency here

      //  calculating inv. mass to be filled into the container below
      bool fillingHFcontainer = false;
      double invmass = 0;
      if constexpr (std::is_same_v<HfCandidatesSelD0, TTracksTrig> || std::is_same_v<HfCandidatesSelLc, TTracksTrig>) {
        //  TODO: Check how to put this into a Filter -> Pretty sure it cannot be a filter
        if (!isAcceptedCandidate(track1)) {
          continue;
        }
        fillingHFcontainer = true;
        if constexpr (std::is_same_v<HfCandidatesSelD0, TTracksTrig>) { // If D0
          invmass = HfHelper::invMassD0ToPiK(track1);
        } else { // If Lc
          invmass = HfHelper::invMassLcToPKPi(track1);
        }
      }

      //  fill single-track distributions
      if (!fillingHFcontainer) { // if not HF-h case
        target->getTriggerHist()->Fill(step, pt1, multiplicity, posZ, centralityWeight * triggerWeight);

        if (configTask.doEtaDependentFlow) {
          registry.fill(HIST("Trig_hist_TPC_MFT"), sampleIndex, posZ, track1.eta(), centralityWeight * triggerWeight);
        }
        if (configTask.doVariationContainers) {
          registry.fill(HIST("Trig_hist_TPC_MFT"), sampleIndex, posZ, track1.pt(), centralityWeight * triggerWeight);
        }

      } else {
        target->getTriggerHist()->Fill(step, pt1, multiplicity, posZ, invmass, centralityWeight * triggerWeight);
      }

      // FILL QA PLOTS for trigger particle
      if (isSameEvent && (step == CorrelationContainer::kCFStepReconstructed) && !configTask.removeQAForSystematics) {
        if constexpr (!std::is_same_v<FilteredMftTracks, TTracksAssoc>) { // IF TPC-TPC case
          if constexpr (std::is_same_v<HfCandidatesSelD0, TTracksTrig>) { // IF D0 CASE -> TPC-TPC D0-h
            fillTriggerQa<Data, TpcTpc, D0ChPart>(multiplicity, eta1, phi1, pt1);
          } else if constexpr (std::is_same_v<HfCandidatesSelLc, TTracksTrig>) { // IF LC CASE -> TPC-TPC Lc-h
            fillTriggerQa<Data, TpcTpc, LcChPart>(multiplicity, eta1, phi1, pt1);
          } else { // IF NEITHER D0 NOR LC -> TPC-TPC h-h
            fillTriggerQa<Data, TpcTpc, ChPartChPart>(multiplicity, eta1, phi1, pt1);
          }
        } else {                                                          // IF TPC-MFT case
          if constexpr (std::is_same_v<HfCandidatesSelD0, TTracksTrig>) { // IF D0 CASE -> TPC-MFT D0-h
            fillTriggerQa<Data, TpcMft, D0ChPart>(multiplicity, eta1, phi1, pt1);
          } else if constexpr (std::is_same_v<HfCandidatesSelLc, TTracksTrig>) { // IF LC CASE -> TPC-MFT Lc-h
            fillTriggerQa<Data, TpcMft, LcChPart>(multiplicity, eta1, phi1, pt1);
          } else { // IF NEITHER D0 NOR LC -> TPC-MFT h-h
            fillTriggerQa<Data, TpcMft, ChPartChPart>(multiplicity, eta1, phi1, pt1);
          } // end of if condition for TPC-TPC or TPC-MFT case
        }
      }

      // ASSOCIATED PARTICLE
      for (const auto& track2 : tracksAssoc) {

        if constexpr (std::is_same_v<FilteredTracksWDcaSel, TTracksAssoc>) {
          if (!isAcceptedCentralTrack(track2)) {
            continue;
          }
        }

        // apply cuts for MFT tracks
        if constexpr (std::is_same_v<FilteredMftTracks, TTracksAssoc>) {

          if (isSameEvent && loopCounter == 1) { // To avoid double counting, we fill the plots only the first time
            if (!configTask.removeQAForSystematics) {
              registry.fill(HIST("Data/Mft/hMftTracksSelection"), MftTrackSelectionStep::NoSelection);
            }

            if (!isAcceptedMftTrack(track2, 0.f, 0.f, true)) {
              continue;
            }
          } else { // After the first loop, we don't fill the plots anymore but still do the selection
            if (!isAcceptedMftTrack(track2, 0.f, 0.f, false)) {
              continue;
            }
          }
        }

        if (configCentral.isApplySameTrackCut && (track1 == track2)) {
          continue;
        }

        if (configCentral.isApplyPtOrderingSameEvent && isSameEvent && (track1.pt() <= track2.pt())) {
          continue;
        }
        if (configCentral.isApplyPtOrderingMixedEvent && !isSameEvent && (track1.pt() <= track2.pt())) {
          continue;
        }

        if (configCentral.isApplyIndexOrdering && (track1.index() <= track2.index())) {
          continue;
        }

        // I have to add this condition, because ConversionCut is template to get the same type of tracks for both tracks
        if constexpr (std::is_same_v<TTracksAssoc, TTracksTrig>) {
          if (configCentral.isApplyConversionCut && mPairCuts.conversionCuts(track1, track2)) {
            continue;
          }
        }

        // I have to add this condition, because PhiStar need track1.sign()
        if constexpr (std::is_same_v<TTracksTrig, FilteredTracksWDcaSel>) {
          if (configCentral.isApplyTwoTrackCut && std::abs(eta1 - track2.eta()) < configCentral.mergingCut) {

            double dPhiStarHigh = getDPhiStar(track1, track2, configCentral.maxMergingRadius, magneticField);
            double dPhiStarLow = getDPhiStar(track1, track2, configCentral.minMergingRadius, magneticField);

            const double kLimit = 3.0 * configCentral.mergingCut;

            [[maybe_unused]] bool bIsBelow = false;

            if (std::abs(dPhiStarLow) < kLimit || std::abs(dPhiStarHigh) < kLimit || dPhiStarLow * dPhiStarHigh < 0) {
              constexpr double StepRad = 0.01;
              const int nSteps = static_cast<int>((configCentral.maxMergingRadius - configCentral.minMergingRadius) / StepRad);
              for (int iStep = 1; iStep < nSteps; ++iStep) {
                double rad = configCentral.minMergingRadius + iStep * StepRad;
                double dPhiStar = getDPhiStar(track1, track2, rad, magneticField);
                if (std::abs(dPhiStar) < kLimit) {
                  bIsBelow = true;
                  break;
                }
              }
            }
          }
        }

        //  in case of HF-h correlations, remove candidate daughters from the pool of associated hadrons
        //  with which the candidate is being correlated (will not have to do it for TPC-MFT case)
        if constexpr (!std::is_same_v<FilteredMftTracks, TTracksAssoc>) { // if NOT TPC-MFT case -> TPC-TPC case
          if constexpr (std::is_same_v<HfCandidatesSelD0, TTracksTrig>) { // Remove the 2 prong daughters
            if ((track1.prong0Id() == track2.globalIndex()) || (track1.prong1Id() == track2.globalIndex())) {
              continue;
            }
          }
          if constexpr (std::is_same_v<HfCandidatesSelLc, TTracksTrig>) { // Remove the 3 prong daughters
            if ((track1.prong0Id() == track2.globalIndex()) || (track1.prong1Id() == track2.globalIndex()) || (track1.prong2Id() == track2.globalIndex())) {
              continue;
            }
          }
        }

        float const eta2 = track2.eta();
        float const pt2 = track2.pt();
        float phi2 = track2.phi();
        o2::math_utils::bringTo02Pi(phi2);

        if constexpr (std::is_same_v<TTracksAssoc, TTracksTrig>) {
          if (configTask.useEfficiencyCorrection && !getEfficiencyCorrectionTpc(associatedWeight, pt2, eta2, posZ)) {
            continue;
          }
        }
        if constexpr (std::is_same_v<FilteredMftTracks, TTracksAssoc>) {
          if (configTask.useEfficiencyCorrection && !getEfficiencyCorrectionMft(associatedWeight, pt2, eta2, posZ)) {
            continue;
          }
        }

        //  TODO: add getter for NUE associated efficiency here

        float deltaPhi = phi1 - phi2;
        //  set range of delta phi in (-pi/2 , 3/2*pi)
        deltaPhi = RecoDecay::constrainAngle(deltaPhi, -PIHalf);

        if (!fillingHFcontainer) {
          //  fill pair correlations
          if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
            target->getPairHist()->Fill(step, eta1 - eta2, pt2, pt1, multiplicity, deltaPhi, posZ,
                                        centralityWeight * triggerWeight * associatedWeight);
          } else if (configTask.doEtaDependentFlow) {
            target->getPairHist()->Fill(step, sampleIndex, posZ, eta2, eta1, deltaPhi, eta1 - eta2,
                                        centralityWeight * triggerWeight * associatedWeight);
          } else {
            target->getPairHist()->Fill(step, sampleIndex, posZ, pt1, multiplicity, deltaPhi, eta1 - eta2,
                                        centralityWeight * triggerWeight * associatedWeight);
          }
        } else {
          target->getPairHist()->Fill(step, eta1 - eta2, pt2, pt1, multiplicity, deltaPhi, posZ, invmass,
                                      centralityWeight * triggerWeight * associatedWeight);
        }

        // FILL QA PLOTS for associated particle
        if (isSameEvent && (loopCounter == 1) && (step == CorrelationContainer::kCFStepReconstructed) && !configTask.removeQAForSystematics) {
          if constexpr (!std::is_same_v<FilteredMftTracks, TTracksAssoc>) { // IF TPC-TPC case
            if constexpr (std::is_same_v<HfCandidatesSelD0, TTracksTrig>) { // IF D0 CASE -> TPC-TPC D0-h
              fillAssociatedQa<Data, TpcTpc, D0ChPart>(multiplicity, eta2, phi2);
            } else if constexpr (std::is_same_v<HfCandidatesSelLc, TTracksTrig>) { // IF LC CASE -> TPC-TPC Lc-h
              fillAssociatedQa<Data, TpcTpc, LcChPart>(multiplicity, eta2, phi2);
            } else {
              fillAssociatedQa<Data, TpcTpc, ChPartChPart>(multiplicity, eta2, phi2);
            }
          } else {                                                          // IF TPC-MFT case
            if constexpr (std::is_same_v<HfCandidatesSelD0, TTracksTrig>) { // IF D0 CASE -> TPC-MFT D0-h
              fillAssociatedQa<Data, TpcMft, D0ChPart>(multiplicity, eta2, phi2);
            } else if constexpr (std::is_same_v<HfCandidatesSelLc, TTracksTrig>) { // IF LC CASE -> TPC-MFT Lc-h
              fillAssociatedQa<Data, TpcMft, LcChPart>(multiplicity, eta2, phi2);
            } else { // IF NEITHER D0 NOR LC -> TPC-MFT h-h
              fillAssociatedQa<Data, TpcMft, ChPartChPart>(multiplicity, eta2, phi2);
            } // end of if condition for TPC-TPC or TPC-MFT case
          }
        }

      } // end of loop over tracks2
    } // end of loop over tracks 1
  }

  template <typename TMftTemplate, typename TTarget, typename TTracksTrig, typename TTracksAssoc>
  void fillCorrelationsReassociatedMftTracks(TTarget target, CorrelationContainer::CFStep step,
                                             TTracksTrig const& tracksTrigger, TTracksAssoc const& tracksAssoc,
                                             float multiplicity, float posZ, bool isSameEvent, bool cutAmbiguousTracks, float centralityWeight)
  {
    auto triggerWeight = 1.0f;
    auto associatedWeight = 1.0f;
    auto loopCounter = 0; // To avoid filling associated tracks QA many times, I fill it only for the first trigger track of the collision
    int sampleIndex = static_cast<int>(gRandom->Uniform(0, configTask.nSamples));

    // TRIGGER PARTICLE
    for (const auto& track1 : tracksTrigger) {
      loopCounter++;

      if constexpr (std::is_same_v<FilteredTracksWDcaSel, TTracksTrig>) {
        if (!isAcceptedCentralTrack(track1)) {
          continue;
        }
      }

      float const eta1 = track1.eta();
      float const pt1 = track1.pt();
      float const phi1 = track1.phi();

      if (configTask.useEfficiencyCorrection && !getEfficiencyCorrectionTpc(triggerWeight, pt1, eta1, posZ)) {
        continue;
      }

      bool fillingHFcontainer = false;
      double invmass = 0;
      if constexpr (std::is_same_v<HfCandidatesSelD0, TTracksTrig> || std::is_same_v<HfCandidatesSelLc, TTracksTrig>) {
        if (!isAcceptedCandidate(track1)) {
          continue;
        }
        fillingHFcontainer = true;
        if constexpr (std::is_same_v<HfCandidatesSelD0, TTracksTrig>) { // If D0
          invmass = HfHelper::invMassD0ToPiK(track1);
        } else { // If Lc
          invmass = HfHelper::invMassLcToPKPi(track1);
        }
      }

      //  fill single-track distributions
      if (!fillingHFcontainer) { // if not HF-h case
        target->getTriggerHist()->Fill(step, pt1, multiplicity, posZ, centralityWeight * triggerWeight);

        if (configTask.doEtaDependentFlow) {
          registry.fill(HIST("Trig_hist_TPC_MFT"), sampleIndex, posZ, track1.eta(), centralityWeight * triggerWeight);
        }
        if (configTask.doVariationContainers) {
          registry.fill(HIST("Trig_hist_TPC_MFT"), sampleIndex, posZ, track1.pt(), centralityWeight * triggerWeight);
        }

      } else {
        target->getTriggerHist()->Fill(step, pt1, multiplicity, posZ, invmass, centralityWeight * triggerWeight);
      }

      // FILL QA PLOTS for trigger particle
      if (isSameEvent && !configTask.removeQAForSystematics) {
        if constexpr (std::is_same_v<HfCandidatesSelD0, TTracksTrig>) {
          fillTriggerQa<Data, TpcMft, D0ChPart>(multiplicity, eta1, phi1, pt1);
        } else if constexpr (std::is_same_v<HfCandidatesSelLc, TTracksTrig>) {
          fillTriggerQa<Data, TpcMft, LcChPart>(multiplicity, eta1, phi1, pt1);
        } else {
          fillTriggerQa<Data, TpcMft, ChPartChPart>(multiplicity, eta1, phi1, pt1);
        }
      }

      // ASSOCIATED PARTICLE
      for (const auto& track2 : tracksAssoc) {

        // Fill QA plot for all MFT tracks () (only if cutAmbiguousTracks is false to avoid double counting)
        if (!cutAmbiguousTracks && isSameEvent && (loopCounter == 1) && !configTask.removeQAForSystematics) {
          registry.fill(HIST("Data/Mft/hAmbiguityOfMftTracks"), MftTrackAmbiguityStep::AllMftTracks);

          // QA for MC rec
          if constexpr (std::is_same_v<soa::SmallGroups<soa::Join<aod::BestCollisionsFwd3d, aod::McMFTTrackLabels, aod::MFTTrkCompColls>>, TTracksAssoc>) {
            registry.fill(HIST("McRec/hMcReconstructedMftSelection"), McReconstructedMftSelectionStep::AllMcRecMftTracks);
          }
        }

        auto reassociatedMftTrack = track2.template mfttrack_as<TMftTemplate>();

        auto reassociatedMftTrackDcaXY = 0.f;
        auto reassociatedMftTrackDcaZ = 0.f;

        if constexpr (std::is_same_v<soa::SmallGroups<aod::BestCollisionsFwd>, TTracksAssoc>) {
          reassociatedMftTrackDcaXY = track2.bestDCAXY();
        }
        if constexpr (std::is_same_v<soa::SmallGroups<aod::BestCollisionsFwd3d>, TTracksAssoc>) {
          reassociatedMftTrackDcaXY = track2.bestDCAXY();
          reassociatedMftTrackDcaZ = track2.bestDCAZ();
        }

        if (isSameEvent && loopCounter == 1) { // To avoid double counting, we fill the plots only the first time

          if (!configTask.removeQAForSystematics) {
            registry.fill(HIST("Data/Mft/hMftTracksSelection"), MftTrackSelectionStep::NoSelection);
          }

          if (!isAcceptedMftTrack(reassociatedMftTrack, reassociatedMftTrackDcaXY, reassociatedMftTrackDcaZ, true)) {
            continue;
          }
        } else { // After the first loop, we don't fill the plots anymore but still do the selection
          if (!isAcceptedMftTrack(reassociatedMftTrack, reassociatedMftTrackDcaXY, reassociatedMftTrackDcaZ, false)) {
            continue;
          }
        }

        if constexpr (std::is_same_v<soa::SmallGroups<soa::Join<aod::BestCollisionsFwd3d, aod::McMFTTrackLabels, aod::MFTTrkCompColls>>, TTracksAssoc>) {

          if (!configTask.removeQAForSystematics && isSameEvent && (loopCounter == 1)) {
            registry.fill(HIST("McRec/hMcReconstructedMftSelection"), McReconstructedMftSelectionStep::SelectedMcRecMftTracks);
          }

          if (!reassociatedMftTrack.has_mcParticle()) {
            continue;
          }

          if (!configTask.removeQAForSystematics && isSameEvent && (loopCounter == 1)) {
            registry.fill(HIST("McRec/hMcReconstructedMftSelection"), McReconstructedMftSelectionStep::McRecMftTracksHasMcParticle);
          }
          if (configTask.useOnlyPrimaryInMc && !reassociatedMftTrack.mcParticle().isPhysicalPrimary()) {
            if (!configTask.removeQAForSystematics && isSameEvent && (loopCounter == 1)) {
              registry.fill(HIST("McRec/hMcReconstructedMftSelection"), McReconstructedMftSelectionStep::McRecMftTracksIsSecondary);
            }
            continue;
          }

          if (!configTask.removeQAForSystematics && isSameEvent && (loopCounter == 1)) {
            registry.fill(HIST("McRec/hMcReconstructedMftSelection"), McReconstructedMftSelectionStep::McRecMftTracksIsPrimary);
          }

          const int bestRecoColl = track2.bestCollisionId();
          auto iteratorRecoMcCollisionId = recoMcCollisionId.find(bestRecoColl);
          if (iteratorRecoMcCollisionId == recoMcCollisionId.end()) {
            continue;
          }
          const int mcCollisionIdReco = iteratorRecoMcCollisionId->second;

          if (configTask.useOnlyMcMatchedMftTracks && mcCollisionIdReco != reassociatedMftTrack.mcParticle().mcCollisionId()) {
            if (!configTask.removeQAForSystematics && isSameEvent && (loopCounter == 1)) {
              registry.fill(HIST("McRec/hMcReconstructedMftSelection"), McReconstructedMftSelectionStep::McRecMftTracksIsNotMcMatched);
            }
            continue;
          }

          if (!configTask.removeQAForSystematics && isSameEvent && (loopCounter == 1)) {
            registry.fill(HIST("McRec/hMcReconstructedMftSelection"), McReconstructedMftSelectionStep::McRecMftTracksIsMcMatched);
          }
        }

        // Fill QA plot for MFT tracks after physical selection (eta + clusters)
        if (!cutAmbiguousTracks && isSameEvent && (loopCounter == 1) && !configTask.removeQAForSystematics) {
          registry.fill(HIST("Data/Mft/hAmbiguityOfMftTracks"), MftTrackAmbiguityStep::AfterTrackSelection);
        }

        // We check if the track is ambiguous or non-ambiguous (QA plots are filled in isAmbiguousMftTrack)
        // Fill plots only if cutAmbiguousTracks is false (to avoid double counting)
        if (isAmbiguousMftTrack(track2, (!cutAmbiguousTracks && isSameEvent && (loopCounter == 1)))) {
          // If the MFT track is ambiguous we may cut or not on the ambiguous track
          if (isSameEvent && (loopCounter == 1) && !configTask.removeQAForSystematics) {
            registry.fill(HIST("Data/Mft/hReassociationMftTracks"), ReassociationMftTracks::NotReassociatedMftTracks);
          }
          if (cutAmbiguousTracks) {
            continue;
          }
        }

        if (reassociatedMftTrack.collisionId() != track2.bestCollisionId()) {
          if (isSameEvent && (loopCounter == 1) && !configTask.removeQAForSystematics) {
            registry.fill(HIST("Data/Mft/hReassociationMftTracks"), ReassociationMftTracks::ReassociatedMftTracks);
          }
        }

        //  in case of HF-h correlations, remove candidate daughters from the pool of associated hadrons
        //  with which the candidate is being correlated (will not have to do it for TPC-MFT case)
        if constexpr (std::is_same_v<HfCandidatesSelD0, TTracksTrig>) { // Remove the 2 prong daughters
          if ((track1.prong0Id() == reassociatedMftTrack.globalIndex()) || (track1.prong1Id() == reassociatedMftTrack.globalIndex())) {
            continue;
          }
        }
        if constexpr (std::is_same_v<HfCandidatesSelLc, TTracksTrig>) { // Remove the 3 prong daughters
          if ((track1.prong0Id() == reassociatedMftTrack.globalIndex()) || (track1.prong1Id() == reassociatedMftTrack.globalIndex()) || (track1.prong2Id() == reassociatedMftTrack.globalIndex())) {
            continue;
          }
        }

        if (configCentral.isApplySameTrackCut && (track1 == reassociatedMftTrack)) {
          continue;
        }

        if (configCentral.isApplyPtOrderingSameEvent && isSameEvent && (track1.pt() <= reassociatedMftTrack.pt())) {
          continue;
        }
        if (configCentral.isApplyPtOrderingMixedEvent && !isSameEvent && (track1.pt() <= reassociatedMftTrack.pt())) {
          continue;
        }

        if (configCentral.isApplyIndexOrdering && (track1.index() <= reassociatedMftTrack.index())) {
          continue;
        }

        float eta2 = reassociatedMftTrack.eta();
        float pt2 = reassociatedMftTrack.pt();
        float phi2 = reassociatedMftTrack.phi();
        o2::math_utils::bringTo02Pi(phi2);

        if (configTask.useEfficiencyCorrection && !getEfficiencyCorrectionMft(associatedWeight, pt2, eta2, posZ)) {
          continue;
        }

        float deltaPhi = phi1 - phi2;
        //  set range of delta phi in (-pi/2 , 3/2*pi)
        deltaPhi = RecoDecay::constrainAngle(deltaPhi, -PIHalf);

        if (!fillingHFcontainer) {
          if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
            target->getPairHist()->Fill(step, eta1 - eta2, pt2, pt1, multiplicity, deltaPhi, posZ,
                                        centralityWeight * triggerWeight * associatedWeight);
          } else if (configTask.doEtaDependentFlow) {
            target->getPairHist()->Fill(step, sampleIndex, posZ, eta2, eta1, deltaPhi, eta1 - eta2,
                                        centralityWeight * triggerWeight * associatedWeight);
          } else {
            target->getPairHist()->Fill(step, sampleIndex, posZ, pt1, multiplicity, deltaPhi, eta1 - eta2,
                                        centralityWeight * triggerWeight * associatedWeight);
          }
        } else {
          target->getPairHist()->Fill(step, eta1 - eta2, pt2, pt1, multiplicity, deltaPhi, posZ, invmass,
                                      centralityWeight * triggerWeight * associatedWeight);
        }

        // FILL QA PLOTS for associated particle
        if (isSameEvent && (loopCounter == 1) && !configTask.removeQAForSystematics) {
          if constexpr (std::is_same_v<HfCandidatesSelD0, TTracksTrig>) {
            fillAssociatedQa<Data, TpcMft, D0ChPart>(multiplicity, eta2, phi2);
          } else if constexpr (std::is_same_v<HfCandidatesSelLc, TTracksTrig>) {
            fillAssociatedQa<Data, TpcMft, LcChPart>(multiplicity, eta2, phi2);
          } else {
            fillAssociatedQa<Data, TpcMft, ChPartChPart>(multiplicity, eta2, phi2);
            registry.fill(HIST("Data/Mft/hEtaVsZVertex"), eta2, posZ);
          }
        } // end of fill QA
      } // end of loop over tracks2
    } // end of loop over tracks 1
  }

  template <typename TTarget, typename TTracksTrig, typename TTracksAssoc, typename TFits>
  void fillCorrelationsFIT(TTarget target, CorrelationContainer::CFStep step,
                           TTracksTrig const& tracksTrigger, TTracksAssoc const& tracksAssoc, TFits const&,
                           float multiplicity, float posZ, bool isSameEvent, int fitType, float centralityWeight)
  {
    auto triggerWeight = 1.0f;
    auto associatedWeight = 1.0f;
    auto loopCounter = 0; // To avoid filling associated tracks QA many times, I fill it only for the first trigger track of the collision
    int sampleIndex = static_cast<int>(gRandom->Uniform(0, configTask.nSamples));

    // TRIGGER PARTICLE
    for (auto const& track1 : tracksTrigger) {
      loopCounter++;

      if constexpr (std::is_same_v<FilteredTracksWDcaSel, TTracksTrig>) {
        if (!isAcceptedCentralTrack(track1)) {
          continue;
        }
      } else if constexpr (std::is_same_v<FilteredMftTracks, TTracksTrig>) {
        if (isSameEvent && loopCounter == 1) { // To avoid double counting, we fill the plots only the first time

          if (!configTask.removeQAForSystematics) {
            registry.fill(HIST("Data/Mft/hMftTracksSelection"), MftTrackSelectionStep::NoSelection);
          }

          if (!isAcceptedMftTrack(track1, 0.f, 0.f, true)) {
            continue;
          }
        } else { // After the first loop, we don't fill the plots anymore but still do the selection
          if (!isAcceptedMftTrack(track1, 0.f, 0.f, false)) {
            continue;
          }
        }
      }

      float const eta1 = track1.eta();
      float const pt1 = track1.pt();
      float phi1 = track1.phi();
      if constexpr (std::is_same_v<FilteredMftTracks, TTracksTrig>) {
        o2::math_utils::bringTo02Pi(phi1);
        if (configTask.useEfficiencyCorrection && !getEfficiencyCorrectionMft(triggerWeight, pt1, eta1, posZ)) {
          continue;
        }
      } else {
        if (configTask.useEfficiencyCorrection && !getEfficiencyCorrectionTpc(triggerWeight, pt1, eta1, posZ)) {
          continue;
        }
      }

      bool fillingHFcontainer = false;
      double invmass = 0;
      if constexpr (std::is_same_v<HfCandidatesSelD0, TTracksTrig> || std::is_same_v<HfCandidatesSelLc, TTracksTrig>) {
        if (!isAcceptedCandidate(track1)) {
          continue;
        }
        fillingHFcontainer = true;
        if constexpr (std::is_same_v<HfCandidatesSelD0, TTracksTrig>) { // If D0
          invmass = HfHelper::invMassD0ToPiK(track1);
        } else { // If Lc
          invmass = HfHelper::invMassLcToPKPi(track1);
        }
      }

      //  fill single-track distributions
      if (!fillingHFcontainer) { // if not HF-h case
        target->getTriggerHist()->Fill(step, pt1, multiplicity, posZ, centralityWeight * triggerWeight);

        if (configTask.doEtaDependentFlow) {
          if (fitType == isFT0A) {
            if constexpr (std::is_same_v<FilteredMftTracks, TTracksTrig>) {
              registry.fill(HIST("Trig_hist_MFT_FT0A"), sampleIndex, posZ, track1.eta(), centralityWeight * triggerWeight);
            } else {
              registry.fill(HIST("Trig_hist_TPC_FT0A"), sampleIndex, posZ, track1.eta(), centralityWeight * triggerWeight);
            }
          } else {
            if constexpr (std::is_same_v<FilteredMftTracks, TTracksTrig>) {
              registry.fill(HIST("Trig_hist_MFT_FT0C"), sampleIndex, posZ, track1.eta(), centralityWeight * triggerWeight);
            } else {
              registry.fill(HIST("Trig_hist_TPC_FT0C"), sampleIndex, posZ, track1.eta(), centralityWeight * triggerWeight);
            }
          }
        }
        if (configTask.doVariationContainers) {
          if (fitType == isFT0A) {

            if constexpr (std::is_same_v<FilteredMftTracks, TTracksTrig>) {
              registry.fill(HIST("Trig_hist_MFT_FT0A"), sampleIndex, posZ, track1.pt(), centralityWeight * triggerWeight);
            } else {
              registry.fill(HIST("Trig_hist_TPC_FT0A"), sampleIndex, posZ, track1.pt(), centralityWeight * triggerWeight);
            }
          } else {
            if constexpr (std::is_same_v<FilteredMftTracks, TTracksTrig>) {
              registry.fill(HIST("Trig_hist_MFT_FT0C"), sampleIndex, posZ, track1.pt(), centralityWeight * triggerWeight);
            } else {
              registry.fill(HIST("Trig_hist_TPC_FT0C"), sampleIndex, posZ, track1.pt(), centralityWeight * triggerWeight);
            }
          }
        }

      } else {
        target->getTriggerHist()->Fill(step, pt1, multiplicity, posZ, invmass, centralityWeight * triggerWeight);
      }

      // FILL QA PLOTS for trigger particle
      if (isSameEvent && (step == CorrelationContainer::kCFStepReconstructed) && !configTask.removeQAForSystematics) {
        if constexpr (!std::is_same_v<FilteredMftTracks, TTracksTrig>) {  // If not FilteredMftTracks as trigger -> TPC-FV0a correlations
          if constexpr (std::is_same_v<HfCandidatesSelD0, TTracksTrig>) { // IF D0 CASE -> TPC-FV0a D0-h
            if constexpr (std::is_same_v<aod::FV0As, TFits>) {            // IF NEITHER D0 NOR LC ->
              fillTriggerQa<Data, TpcFv0a, D0ChPart>(multiplicity, eta1, phi1, pt1);
            } else if constexpr (std::is_same_v<aod::FT0s, TFits>) {
              if (fitType == isFT0A) {
                fillTriggerQa<Data, TpcFt0a, D0ChPart>(multiplicity, eta1, phi1, pt1);
              }
              if (fitType == isFT0C) {
                fillTriggerQa<Data, TpcFt0c, D0ChPart>(multiplicity, eta1, phi1, pt1);
              }
            }
          } else if constexpr (std::is_same_v<HfCandidatesSelLc, TTracksTrig>) { // IF LC CASE -> TPC-FV0a Lc-h
            if constexpr (std::is_same_v<aod::FV0As, TFits>) {                   // IF NEITHER D0 NOR LC ->
              fillTriggerQa<Data, TpcFv0a, LcChPart>(multiplicity, eta1, phi1, pt1);
            } else if constexpr (std::is_same_v<aod::FT0s, TFits>) {
              if (fitType == isFT0A) {
                fillTriggerQa<Data, TpcFt0a, LcChPart>(multiplicity, eta1, phi1, pt1);
              }
              if (fitType == isFT0C) {
                fillTriggerQa<Data, TpcFt0c, LcChPart>(multiplicity, eta1, phi1, pt1);
              }
            }
          } else if constexpr (std::is_same_v<aod::FV0As, TFits>) { // IF NEITHER D0 NOR LC -
            fillTriggerQa<Data, TpcFv0a, ChPartChPart>(multiplicity, eta1, phi1, pt1);
          } else if constexpr (std::is_same_v<aod::FT0s, TFits>) {
            if (fitType == isFT0A) {
              fillTriggerQa<Data, TpcFt0a, ChPartChPart>(multiplicity, eta1, phi1, pt1);
            }
            if (fitType == isFT0C) {
              fillTriggerQa<Data, TpcFt0c, ChPartChPart>(multiplicity, eta1, phi1, pt1);
            }
          }
        } else { // If FilteredMftTracks as trigger
          if constexpr (std::is_same_v<aod::FV0As, TFits>) {
            fillTriggerQa<Data, MftFv0a, ChPartChPart>(multiplicity, eta1, phi1, pt1);
          } else if constexpr (std::is_same_v<aod::FT0s, TFits>) {
            if (fitType == isFT0A) {
              fillTriggerQa<Data, MftFt0a, ChPartChPart>(multiplicity, eta1, phi1, pt1);
            }
          }
        }
      } // end of if condition to fill QA plots for trigger particle

      // // ASSOCIATED PARTICLE IF USING FV0
      // if constexpr (std::is_same_v<aod::FV0As, TFits>) {
      //   for (std::size_t indexChannel = 0; indexChannel < tracks2.channel().size(); indexChannel++) {

      //     auto channelId = tracks2.channel()[indexChannel];
      //     auto phi2 = getPhiFV0(channelId);
      //     auto eta2 = getEtaFV0(channelId);
      //     float deltaPhi = phi1 - phi2;
      //     deltaPhi = RecoDecay::constrainAngle(deltaPhi, -PIHalf); // set range of delta phi in (-pi/2 , 3/2*pi)

      //     if (!fillingHFcontainer) {
      //       if (!configTask.doEtaDependentFlow) {
      //         target->getPairHist()->Fill(step, eta1 - eta2, pt1, pt1, multiplicity, deltaPhi, posZ,
      //                                     centralityWeight * triggerWeight * associatedWeight);
      //       } else {
      //         target->getPairHist()->Fill(step, eta1 - eta2, eta2, eta1, multiplicity, deltaPhi, posZ,
      //                                     centralityWeight * triggerWeight * associatedWeight);
      //       }
      //     } else {
      //       target->getPairHist()->Fill(step, eta1 - eta2, pt1, pt1, multiplicity, deltaPhi, posZ, invmass,
      //                                   centralityWeight * triggerWeight * associatedWeight);
      //     }

      //     // FILL QA PLOTS for associated particle
      //     if (isSameEvent && (loopCounter == 1) && (step == CorrelationContainer::kCFStepReconstructed)) {
      //       if constexpr (!std::is_same_v<FilteredMftTracks, TTracksTrig>) {  // If not FilteredMftTracks as trigger -> TPC-FV0a correlations
      //         if constexpr (std::is_same_v<HfCandidatesSelD0, TTracksTrig>) { // IF D0 CASE -> TPC-FV0a D0-h
      //           fillAssociatedQa<Data, TpcFv0a, D0ChPart>(multiplicity, eta2, phi2);
      //         } else if constexpr (std::is_same_v<HfCandidatesSelLc, TTracksTrig>) { // IF LC CASE -> TPC-FV0a Lc-h
      //           fillAssociatedQa<Data, TpcFv0a, LcChPart>(multiplicity, eta2, phi2);
      //         } else if constexpr (std::is_same_v<aod::FV0As, TFits>) { // IF NEITHER D0 NOR LC -> ch. part. - ch. part
      //           fillAssociatedQa<Data, TpcFv0a, ChPartChPart>(multiplicity, eta2, phi2);
      //         }
      //       } else { // If FilteredMftTracks as trigger -> MFT-FV0a (non reassoc/ambiguous) correlations
      //         fillAssociatedQa<Data, MftFv0a, ChPartChPart>(multiplicity, eta2, phi2);
      //       }
      //     } // end of if condition to fill QA plots for associated particle
      //   } // end of loop over FV0 channel indices
      // } // end of if condition for FV0s

      // ASSOCIATED PARTICLE IF USING FT0
      if constexpr (std::is_same_v<aod::FT0s, TFits>) {

        // select the right channel size if it is FT0a or FT0c
        std::size_t channelSize = 0;
        if (fitType == isFT0C) {
          channelSize = tracksAssoc.channelC().size();
        } else if (fitType == isFT0A) {
          channelSize = tracksAssoc.channelA().size();
        } else {
          LOGF(fatal, "Cor Index %d out of range", fitType);
        }

        for (std::size_t indexChannel = 0; indexChannel < channelSize; indexChannel++) {

          int channelId = 0;
          float amplitude = 0.;
          getChannel(tracksAssoc, indexChannel, channelId, fitType, amplitude);
          auto phi2 = getPhiFT0(channelId, fitType);
          auto eta2 = getEtaFT0(channelId, fitType);
          float deltaPhi = phi1 - phi2;
          deltaPhi = RecoDecay::constrainAngle(deltaPhi, -PIHalf); // set range of delta phi in (-pi/2 , 3/2*pi)

          if (!fillingHFcontainer) {
            if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
              target->getPairHist()->Fill(step, eta1 - eta2, 0.5, pt1, multiplicity, deltaPhi, posZ,
                                          amplitude * centralityWeight * triggerWeight * associatedWeight);
            } else if (configTask.doEtaDependentFlow) {
              if (!configFit.discriminateInnerOrOuter) {
                target->getPairHist()->Fill(step, sampleIndex, posZ, eta2, eta1, deltaPhi, eta1 - eta2,
                                            amplitude * centralityWeight * triggerWeight * associatedWeight);
              } else {
                target->getPairHist()->Fill(step, sampleIndex, posZ, isInnerOrOuter(channelId, fitType), eta1, deltaPhi, eta1 - eta2,
                                            amplitude * centralityWeight * triggerWeight * associatedWeight);
              }
            } else {
              target->getPairHist()->Fill(step, sampleIndex, posZ, pt1, multiplicity, deltaPhi, eta1 - eta2,
                                          amplitude * centralityWeight * triggerWeight * associatedWeight);
            }
          } else {
            target->getPairHist()->Fill(step, eta1 - eta2, pt1, pt1, multiplicity, deltaPhi, posZ, invmass,
                                        amplitude * centralityWeight * triggerWeight * associatedWeight);
          }

          // FILL QA PLOTS for associated particle
          if (isSameEvent && (loopCounter == 1) && (step == CorrelationContainer::kCFStepReconstructed) && !configTask.removeQAForSystematics) {
            if constexpr (!std::is_same_v<FilteredMftTracks, TTracksTrig>) {  // If not FilteredMftTracks as trigger -> TPC-Ft0a correlations
              if constexpr (std::is_same_v<HfCandidatesSelD0, TTracksTrig>) { // IF D0 CASE -> TPC-FV0a D0-h
                if (fitType == isFT0A) {
                  fillAssociatedQa<Data, TpcFt0a, D0ChPart>(multiplicity, eta2, phi2);
                }
                if (fitType == isFT0C) {
                  fillAssociatedQa<Data, TpcFt0c, D0ChPart>(multiplicity, eta2, phi2);
                }
              } else if constexpr (std::is_same_v<HfCandidatesSelLc, TTracksTrig>) { // IF LC CASE -> TPC-FV0a Lc-h
                if (fitType == isFT0A) {
                  fillAssociatedQa<Data, TpcFt0a, LcChPart>(multiplicity, eta2, phi2);
                }
                if (fitType == isFT0C) {
                  fillAssociatedQa<Data, TpcFt0c, LcChPart>(multiplicity, eta2, phi2);
                }
              } else if constexpr (std::is_same_v<aod::FT0s, TFits>) { // IF NEITHER D0 NOR LC -> ch. part. - ch. part
                if (fitType == isFT0A) {
                  fillAssociatedQa<Data, TpcFt0a, ChPartChPart>(multiplicity, eta2, phi2);
                  registry.fill(HIST("Data/hFT0EtaVsZVertex"), eta2, posZ);
                }
                if (fitType == isFT0C) {
                  fillAssociatedQa<Data, TpcFt0c, ChPartChPart>(multiplicity, eta2, phi2);
                  registry.fill(HIST("Data/hFT0EtaVsZVertex"), eta2, posZ);
                }
              }
            } else if constexpr (std::is_same_v<aod::FT0s, TFits>) { // If FilteredMftTracks as trigger -> MFT-Ft0a (non reassoc/ambiguous) correlations
              if (fitType == isFT0A) {
                fillAssociatedQa<Data, MftFt0a, ChPartChPart>(multiplicity, eta2, phi2);
              }
            }
          } // end of if condition to fill QA plots for associated particle
        } // end of loop over FT0 channel indices
      } // end of if condition for FT0s
    } // end of loop over tracks 1
  }

  template <typename TMftTemplate, typename TTarget, typename TTracksTrig, typename TTracksAssoc, typename TFits>
  void fillCorrelationsFITReassociatedMftTracks(TTarget target, CorrelationContainer::CFStep step,
                                                TTracksTrig const& tracksTrigger, TTracksAssoc const& tracksAssoc, TFits const&,
                                                float multiplicity, float posZ, bool isSameEvent, bool cutAmbiguousTracks, int fitType, float centralityWeight)
  {
    auto triggerWeight = 1.0f;
    auto associatedWeight = 1.0f;
    auto loopCounter = 0; // To avoid filling associated tracks QA many times, I fill it only for the first trigger track of the collision
    int sampleIndex = static_cast<int>(gRandom->Uniform(0, configTask.nSamples));

    // TRIGGER PARTICLE
    for (auto const& track1 : tracksTrigger) {
      loopCounter++;

      // Fill QA plot for all MFT tracks () (only if cutAmbiguousTracks is false to avoid double counting)
      if (!cutAmbiguousTracks && isSameEvent && (loopCounter == 1) && !configTask.removeQAForSystematics) {
        // QA for MC rec
        if constexpr (std::is_same_v<soa::SmallGroups<soa::Join<aod::BestCollisionsFwd3d, aod::McMFTTrackLabels, aod::MFTTrkCompColls>>, TTracksTrig>) {
          registry.fill(HIST("McRec/hMcReconstructedMftSelection"), McReconstructedMftSelectionStep::AllMcRecMftTracks);
        }
      }

      auto reassociatedMftTrack = track1.template mfttrack_as<TMftTemplate>();
      auto reassociatedMftTrackDcaXY = 0.f;
      auto reassociatedMftTrackDcaZ = 0.f;

      if constexpr (std::is_same_v<soa::SmallGroups<aod::BestCollisionsFwd>, TTracksTrig>) {
        reassociatedMftTrackDcaXY = track1.bestDCAXY();
      }
      if constexpr (std::is_same_v<soa::SmallGroups<aod::BestCollisionsFwd3d>, TTracksTrig>) {
        reassociatedMftTrackDcaXY = track1.bestDCAXY();
        reassociatedMftTrackDcaZ = track1.bestDCAZ();
      }

      if (isSameEvent && loopCounter == 1) { // To avoid double counting, we fill the plots only the first time
        if (!configTask.removeQAForSystematics) {
          registry.fill(HIST("Data/Mft/hMftTracksSelection"), MftTrackSelectionStep::NoSelection);
        }

        if (!isAcceptedMftTrack(reassociatedMftTrack, reassociatedMftTrackDcaXY, reassociatedMftTrackDcaZ, true)) {
          continue;
        }
      } else { // After the first loop, we don't fill the plots anymore but still do the selection
        if (!isAcceptedMftTrack(reassociatedMftTrack, reassociatedMftTrackDcaXY, reassociatedMftTrackDcaZ, false)) {
          continue;
        }
      }

      if constexpr (std::is_same_v<soa::SmallGroups<soa::Join<aod::BestCollisionsFwd3d, aod::McMFTTrackLabels, aod::MFTTrkCompColls>>, TTracksTrig>) {

        if (!configTask.removeQAForSystematics && isSameEvent && (loopCounter == 1)) {
          registry.fill(HIST("McRec/hMcReconstructedMftSelection"), McReconstructedMftSelectionStep::SelectedMcRecMftTracks);
        }

        if (!reassociatedMftTrack.has_mcParticle()) {
          continue;
        }

        if (!configTask.removeQAForSystematics && isSameEvent && (loopCounter == 1)) {
          registry.fill(HIST("McRec/hMcReconstructedMftSelection"), McReconstructedMftSelectionStep::McRecMftTracksHasMcParticle);
        }
        if (configTask.useOnlyPrimaryInMc && !reassociatedMftTrack.mcParticle().isPhysicalPrimary()) {
          if (!configTask.removeQAForSystematics && isSameEvent && (loopCounter == 1)) {
            registry.fill(HIST("McRec/hMcReconstructedMftSelection"), McReconstructedMftSelectionStep::McRecMftTracksIsSecondary);
          }
          continue;
        }

        if (!configTask.removeQAForSystematics) {
          registry.fill(HIST("McRec/hMcReconstructedMftSelection"), McReconstructedMftSelectionStep::McRecMftTracksIsPrimary);
        }

        const int bestRecoColl = track1.bestCollisionId();
        auto iteratorRecoMcCollisionId = recoMcCollisionId.find(bestRecoColl);
        if (iteratorRecoMcCollisionId == recoMcCollisionId.end()) {
          continue;
        }
        const int mcCollisionIdReco = iteratorRecoMcCollisionId->second;

        if (configTask.useOnlyMcMatchedMftTracks && mcCollisionIdReco != reassociatedMftTrack.mcParticle().mcCollisionId()) {
          if (!configTask.removeQAForSystematics && isSameEvent && (loopCounter == 1)) {
            registry.fill(HIST("McRec/hMcReconstructedMftSelection"), McReconstructedMftSelectionStep::McRecMftTracksIsNotMcMatched);
          }
          continue;
        }

        if (!configTask.removeQAForSystematics && isSameEvent && (loopCounter == 1)) {
          registry.fill(HIST("McRec/hMcReconstructedMftSelection"), McReconstructedMftSelectionStep::McRecMftTracksIsMcMatched);
        }
      }

      if (isAmbiguousMftTrack(track1, false)) {
        if (cutAmbiguousTracks) {
          continue;
        }
      }

      float const eta1 = reassociatedMftTrack.eta();
      float const pt1 = reassociatedMftTrack.pt();
      float phi1 = reassociatedMftTrack.phi();
      o2::math_utils::bringTo02Pi(phi1);

      if (configTask.useEfficiencyCorrection && !getEfficiencyCorrectionMft(triggerWeight, pt1, eta1, posZ)) {
        continue;
      }

      target->getTriggerHist()->Fill(step, pt1, multiplicity, posZ, centralityWeight * triggerWeight);

      if (configTask.doEtaDependentFlow) {
        registry.fill(HIST("Trig_hist_MFT_FT0A"), sampleIndex, posZ, eta1, centralityWeight * triggerWeight);
      }
      if (configTask.doVariationContainers) {
        registry.fill(HIST("Trig_hist_MFT_FT0A"), sampleIndex, posZ, pt1, centralityWeight * triggerWeight);
      }

      // FILL QA PLOTS for trigger particle
      if (isSameEvent && (step == CorrelationContainer::kCFStepReconstructed) && !configTask.removeQAForSystematics) {
        if constexpr (std::is_same_v<aod::FV0As, TFits>) {
          fillTriggerQa<Data, MftFv0a, ChPartChPart>(multiplicity, eta1, phi1, pt1);
        } else if constexpr (std::is_same_v<aod::FT0s, TFits>) {
          if (fitType == isFT0A) {
            fillTriggerQa<Data, MftFt0a, ChPartChPart>(multiplicity, eta1, phi1, pt1);
          }
        }
      } // end of if condition to fill QA plots for trigger particle

      // // ASSOCIATED PARTICLE FOR FV0s
      // if constexpr (std::is_same_v<aod::FV0As, TFits>) {
      //   for (std::size_t indexChannel = 0; indexChannel < tracks2.channel().size(); indexChannel++) {

      //     auto channelId = tracks2.channel()[indexChannel];
      //     auto phi2 = getPhiFV0(channelId);
      //     auto eta2 = getEtaFV0(channelId);

      //     float deltaPhi = phi1 - phi2;
      //     deltaPhi = RecoDecay::constrainAngle(deltaPhi, -PIHalf); // set range of delta phi in (-pi/2 , 3/2*pi)

      //     if (!configTask.doEtaDependentFlow) {
      //       target->getPairHist()->Fill(step, eta1 - eta2, pt1, pt1, multiplicity, deltaPhi, posZ,
      //                                   centralityWeight * triggerWeight * associatedWeight);
      //     } else {
      //       target->getPairHist()->Fill(step, eta1 - eta2, eta2, eta1, multiplicity, deltaPhi, posZ,
      //                                   centralityWeight * triggerWeight * associatedWeight);
      //     }

      //     // FILL QA PLOTS for associated particle
      //     if (isSameEvent && (loopCounter == 1) && (step == CorrelationContainer::kCFStepReconstructed)) {
      //       fillAssociatedQa<Data, MftFv0a, ChPartChPart>(multiplicity, eta2, phi2);
      //     } // end of if condition to fill QA plots for associated particle
      //   } // end of loop over FV0 channel indices
      // } // end of if condition for FV0s

      // ASSOCIATED PARTICLE FOR FT0s
      if constexpr (std::is_same_v<aod::FT0s, TFits>) {

        // select the right channel size if it is FT0a or FT0c
        std::size_t channelSize = 0;
        if (fitType == isFT0C) {
          channelSize = tracksAssoc.channelC().size();
        } else if (fitType == isFT0A) {
          channelSize = tracksAssoc.channelA().size();
        } else {
          LOGF(fatal, "Cor Index %d out of range", fitType);
        }

        for (std::size_t indexChannel = 0; indexChannel < channelSize; indexChannel++) {

          int channelId = 0;
          float amplitude = 0.;
          getChannel(tracksAssoc, indexChannel, channelId, fitType, amplitude);
          auto phi2 = getPhiFT0(channelId, fitType);
          auto eta2 = getEtaFT0(channelId, fitType);
          float deltaPhi = phi1 - phi2;
          deltaPhi = RecoDecay::constrainAngle(deltaPhi, -PIHalf); // set range of delta phi in (-pi/2 , 3/2*pi)

          if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
            target->getPairHist()->Fill(step, eta1 - eta2, 0.5, pt1, multiplicity, deltaPhi, posZ,
                                        amplitude * centralityWeight * triggerWeight * associatedWeight);
          } else if (configTask.doEtaDependentFlow) {
            if (!configFit.discriminateInnerOrOuter) {
              target->getPairHist()->Fill(step, sampleIndex, posZ, eta2, eta1, deltaPhi, eta1 - eta2,
                                          amplitude * centralityWeight * triggerWeight * associatedWeight);
            } else {
              target->getPairHist()->Fill(step, sampleIndex, posZ, isInnerOrOuter(channelId, fitType), eta1, deltaPhi, eta1 - eta2,
                                          amplitude * centralityWeight * triggerWeight * associatedWeight);
            }
          } else {
            target->getPairHist()->Fill(step, sampleIndex, posZ, pt1, multiplicity, deltaPhi, eta1 - eta2,
                                        amplitude * centralityWeight * triggerWeight * associatedWeight);
          }

          // FILL QA PLOTS for associated particle
          if (isSameEvent && (loopCounter == 1) && (step == CorrelationContainer::kCFStepReconstructed) && !configTask.removeQAForSystematics) {
            if (fitType == isFT0A) {
              fillAssociatedQa<Data, MftFt0a, ChPartChPart>(multiplicity, eta2, phi2);
              registry.fill(HIST("Data/hFT0EtaVsZVertex"), eta2, posZ);
            }
          } // end of if condition to fill QA plots for associated particle
        } // end of loop over FT0 channel indices
      } // end of if condition for FT0s

      // For MFT-MFT correlations
      if constexpr (std::is_same_v<soa::SmallGroups<aod::BestCollisionsFwd3d>, TTracksAssoc>) {
        for (const auto& track2 : tracksAssoc) {

          // Fill QA plot for all MFT tracks () (only if cutAmbiguousTracks is false to avoid double counting)
          if (!cutAmbiguousTracks && isSameEvent && (loopCounter == 1) && !configTask.removeQAForSystematics) {
            registry.fill(HIST("Data/Mft/hAmbiguityOfMftTracks"), MftTrackAmbiguityStep::AllMftTracks);

            // QA for MC rec
            if constexpr (std::is_same_v<soa::SmallGroups<soa::Join<aod::BestCollisionsFwd3d, aod::McMFTTrackLabels, aod::MFTTrkCompColls>>, TTracksAssoc>) {
              registry.fill(HIST("McRec/hMcReconstructedMftSelection"), McReconstructedMftSelectionStep::AllMcRecMftTracks);
            }
          }

          auto reassociatedMftTrack = track2.template mfttrack_as<TMftTemplate>();

          auto reassociatedMftTrackDcaXY = 0.f;
          auto reassociatedMftTrackDcaZ = 0.f;

          if constexpr (std::is_same_v<soa::SmallGroups<aod::BestCollisionsFwd>, TTracksAssoc>) {
            reassociatedMftTrackDcaXY = track2.bestDCAXY();
          }
          if constexpr (std::is_same_v<soa::SmallGroups<aod::BestCollisionsFwd3d>, TTracksAssoc>) {
            reassociatedMftTrackDcaXY = track2.bestDCAXY();
            reassociatedMftTrackDcaZ = track2.bestDCAZ();
          }

          if (isSameEvent && loopCounter == 1) { // To avoid double counting, we fill the plots only the first time

            if (!configTask.removeQAForSystematics) {
              registry.fill(HIST("Data/Mft/hMftTracksSelection"), MftTrackSelectionStep::NoSelection);
            }

            if (!isAcceptedMftTrack(reassociatedMftTrack, reassociatedMftTrackDcaXY, reassociatedMftTrackDcaZ, true)) {
              continue;
            }
          } else { // After the first loop, we don't fill the plots anymore but still do the selection
            if (!isAcceptedMftTrack(reassociatedMftTrack, reassociatedMftTrackDcaXY, reassociatedMftTrackDcaZ, false)) {
              continue;
            }
          }

          if constexpr (std::is_same_v<soa::SmallGroups<soa::Join<aod::BestCollisionsFwd3d, aod::McMFTTrackLabels, aod::MFTTrkCompColls>>, TTracksAssoc>) {

            if (!configTask.removeQAForSystematics && isSameEvent && (loopCounter == 1)) {
              registry.fill(HIST("McRec/hMcReconstructedMftSelection"), McReconstructedMftSelectionStep::SelectedMcRecMftTracks);
            }

            if (!reassociatedMftTrack.has_mcParticle()) {
              continue;
            }

            if (!configTask.removeQAForSystematics && isSameEvent && (loopCounter == 1)) {
              registry.fill(HIST("McRec/hMcReconstructedMftSelection"), McReconstructedMftSelectionStep::McRecMftTracksHasMcParticle);
            }
            if (configTask.useOnlyPrimaryInMc && !reassociatedMftTrack.mcParticle().isPhysicalPrimary()) {
              if (!configTask.removeQAForSystematics && isSameEvent && (loopCounter == 1)) {
                registry.fill(HIST("McRec/hMcReconstructedMftSelection"), McReconstructedMftSelectionStep::McRecMftTracksIsSecondary);
              }
              continue;
            }

            if (!configTask.removeQAForSystematics && isSameEvent && (loopCounter == 1)) {
              registry.fill(HIST("McRec/hMcReconstructedMftSelection"), McReconstructedMftSelectionStep::McRecMftTracksIsPrimary);
            }

            const int bestRecoColl = track2.bestCollisionId();
            auto iteratorRecoMcCollisionId = recoMcCollisionId.find(bestRecoColl);
            if (iteratorRecoMcCollisionId == recoMcCollisionId.end()) {
              continue;
            }
            const int mcCollisionIdReco = iteratorRecoMcCollisionId->second;

            if (configTask.useOnlyMcMatchedMftTracks && mcCollisionIdReco != reassociatedMftTrack.mcParticle().mcCollisionId()) {
              if (!configTask.removeQAForSystematics && isSameEvent && (loopCounter == 1)) {
                registry.fill(HIST("McRec/hMcReconstructedMftSelection"), McReconstructedMftSelectionStep::McRecMftTracksIsNotMcMatched);
              }
              continue;
            }

            if (!configTask.removeQAForSystematics && isSameEvent && (loopCounter == 1)) {
              registry.fill(HIST("McRec/hMcReconstructedMftSelection"), McReconstructedMftSelectionStep::McRecMftTracksIsMcMatched);
            }
          }

          // Fill QA plot for MFT tracks after physical selection (eta + clusters)
          if (!cutAmbiguousTracks && isSameEvent && (loopCounter == 1) && !configTask.removeQAForSystematics) {
            registry.fill(HIST("Data/Mft/hAmbiguityOfMftTracks"), MftTrackAmbiguityStep::AfterTrackSelection);
          }

          // We check if the track is ambiguous or non-ambiguous (QA plots are filled in isAmbiguousMftTrack)
          // Fill plots only if cutAmbiguousTracks is false (to avoid double counting)
          if (isAmbiguousMftTrack(track2, (!cutAmbiguousTracks && isSameEvent && (loopCounter == 1)))) {
            // If the MFT track is ambiguous we may cut or not on the ambiguous track
            if (isSameEvent && (loopCounter == 1) && !configTask.removeQAForSystematics) {
              registry.fill(HIST("Data/Mft/hReassociationMftTracks"), ReassociationMftTracks::NotReassociatedMftTracks);
            }
            if (cutAmbiguousTracks) {
              continue;
            }
          }

          if (reassociatedMftTrack.collisionId() != track2.bestCollisionId()) {
            if (isSameEvent && (loopCounter == 1) && !configTask.removeQAForSystematics) {
              registry.fill(HIST("Data/Mft/hReassociationMftTracks"), ReassociationMftTracks::ReassociatedMftTracks);
            }
          }

          float eta2 = reassociatedMftTrack.eta();
          float pt2 = reassociatedMftTrack.pt();
          float phi2 = reassociatedMftTrack.phi();
          o2::math_utils::bringTo02Pi(phi2);

          if (configTask.useEfficiencyCorrection && !getEfficiencyCorrectionMft(associatedWeight, pt2, eta2, posZ)) {
            continue;
          }

          float deltaPhi = phi1 - phi2;
          //  set range of delta phi in (-pi/2 , 3/2*pi)
          deltaPhi = RecoDecay::constrainAngle(deltaPhi, -PIHalf);

          target->getPairHist()->Fill(step, sampleIndex, posZ, pt1, multiplicity, deltaPhi, eta1 - eta2,
                                      centralityWeight * triggerWeight * associatedWeight);

          // // FILL QA PLOTS for associated particle
          // if (isSameEvent && (loopCounter == 1) && !configTask.removeQAForSystematics) {
          //   if constexpr (std::is_same_v<HfCandidatesSelD0, TTracksTrig>) {
          //     fillAssociatedQa<Data, TpcMft, D0ChPart>(multiplicity, eta2, phi2);
          //   } else if constexpr (std::is_same_v<HfCandidatesSelLc, TTracksTrig>) {
          //     fillAssociatedQa<Data, TpcMft, LcChPart>(multiplicity, eta2, phi2);
          //   } else {
          //     fillAssociatedQa<Data, TpcMft, ChPartChPart>(multiplicity, eta2, phi2);
          //     registry.fill(HIST("Data/Mft/hEtaVsZVertex"), eta2, posZ);
          //   }
          // } // end of fill QA
        } // end of loop over tracks2
      }
    } // end of loop over tracks 1
  }

  template <typename TTarget, typename TFT0As, typename TFT0Cs>
  void fillCorrelationsFt0aFt0c(TTarget target, CorrelationContainer::CFStep step,
                                TFT0As const& ft0as, TFT0Cs const& ft0cs,
                                float multiplicity, float posZ, bool isSameEvent, float centralityWeight)
  {
    auto triggerWeight = 1.0f;
    auto associatedWeight = 1.0f;
    auto loopCounter = 0; // To avoid filling associated tracks QA many times, I fill it only for the first trigger track of the collision
    int sampleIndex = static_cast<int>(gRandom->Uniform(0, configTask.nSamples));

    // TRIGGER PARTICLE FROM FT0A
    for (std::size_t indexChannelA = 0; indexChannelA < ft0as.channelA().size(); indexChannelA++) {
      loopCounter++;
      int channelIdA = 0;
      float amplitudeA = 0.;
      getChannel(ft0as, indexChannelA, channelIdA, isFT0A, amplitudeA);
      auto phiA = getPhiFT0(channelIdA, isFT0A);
      auto etaA = getEtaFT0(channelIdA, isFT0A);

      target->getTriggerHist()->Fill(step, 0.5, multiplicity, posZ, amplitudeA * centralityWeight * triggerWeight);

      if (configTask.doEtaDependentFlow) {
        registry.fill(HIST("Trig_hist_FT0A_FT0C"), sampleIndex, posZ, etaA, amplitudeA * centralityWeight * triggerWeight);
      }
      if (configTask.doVariationContainers) {
        registry.fill(HIST("Trig_hist_FT0A_FT0C"), sampleIndex, posZ, 0.5, amplitudeA * centralityWeight * triggerWeight);
      }

      if (isSameEvent && (step == CorrelationContainer::kCFStepReconstructed) && !configTask.removeQAForSystematics) {
        fillTriggerQa<Data, Ft0aFt0c, ChPartChPart>(multiplicity, etaA, phiA, 0.5);
      } // end of fill trigger QA

      // ASSOCIATED PARTICLE FROM FT0C
      for (std::size_t indexChannelC = 0; indexChannelC < ft0cs.channelC().size(); indexChannelC++) {

        int channelIdC = 0;
        float amplitudeC = 0.;
        getChannel(ft0cs, indexChannelC, channelIdC, isFT0C, amplitudeC);
        auto phiC = getPhiFT0(channelIdC, isFT0C);
        auto etaC = getEtaFT0(channelIdC, isFT0C);
        float deltaPhi = RecoDecay::constrainAngle(phiA - phiC, -PIHalf);

        if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
          target->getPairHist()->Fill(step, etaA - etaC, 0.5, 0.5, multiplicity, deltaPhi, posZ,
                                      amplitudeA * amplitudeC * centralityWeight * triggerWeight * associatedWeight);
        } else if (configTask.doEtaDependentFlow) {
          // target->getPairHist()->Fill(step, sampleIndex, posZ, etaC, etaA, deltaPhi, etaA - etaC,
          //                             amplitudeA * amplitudeC * centralityWeight * triggerWeight * associatedWeight);

          if (!configFit.discriminateInnerOrOuter) {
            target->getPairHist()->Fill(step, sampleIndex, posZ, etaC, etaA, deltaPhi, etaA - etaC,
                                        amplitudeA * amplitudeC * centralityWeight * triggerWeight * associatedWeight);
          } else {
            target->getPairHist()->Fill(step, sampleIndex, posZ, isInnerOrOuter(channelIdA, isFT0A), isInnerOrOuter(channelIdC, isFT0C), deltaPhi, etaA - etaC,
                                        amplitudeA * amplitudeC * centralityWeight * triggerWeight * associatedWeight);
          }
        } else {
          target->getPairHist()->Fill(step, sampleIndex, posZ, 0.5, multiplicity, deltaPhi, etaA - etaC,
                                      amplitudeA * amplitudeC * centralityWeight * triggerWeight * associatedWeight);
        }

        if (isSameEvent && (loopCounter == 1) && (step == CorrelationContainer::kCFStepReconstructed) && !configTask.removeQAForSystematics) {
          fillAssociatedQa<Data, Ft0aFt0c, ChPartChPart>(multiplicity, etaC, phiC);
        } // end of fill associated QA
      } // end of associated loop
    } // end of trigger loop
  } // end of fillCorrelationsFt0aFt0c

  template <typename TTarget, typename TTracksTrig, typename TTracksAssoc>
  void fillCorrelationsMonteCarlo(TTarget target, CorrelationContainer::CFStep step,
                                  TTracksTrig const& tracksTrigger, TTracksAssoc const& tracksAssoc,
                                  float multiplicity, float posZ, bool isSameEvent)
  {
    auto triggerWeight = 1.0f;
    auto associatedWeight = 1.0f;
    auto loopCounter = 0; // To avoid filling associated tracks QA many times, I fill it only for the first trigger track of the collision
    int sampleIndex = static_cast<int>(gRandom->Uniform(0, configTask.nSamples));

    for (auto const& track1 : tracksTrigger) {

      if (configTask.useCutNeutralParticles) {
        auto pdgTriggerParticle = pdg->GetParticle(track1.pdgCode());
        if (!pdgTriggerParticle || std::abs(pdgTriggerParticle->Charge()) < o2::constants::math::Almost0) {
          continue;
        }
      }

      if (track1.eta() < configTask.etaMcParticlesTriggerMin || track1.eta() > configTask.etaMcParticlesTriggerMax) {
        continue;
      }
      if (track1.pt() < configTask.ptMcParticlesTriggerMin || track1.pt() > configTask.ptMcParticlesTriggerMax) {
        continue;
      }
      if (configTask.useOnlyPrimaryInMc && !track1.isPhysicalPrimary()) {
        continue;
      }

      target->getTriggerHist()->Fill(step, track1.pt(), multiplicity, posZ, triggerWeight);

      if (configTask.doEtaDependentFlow) {
        registry.fill(HIST("Trig_hist"), sampleIndex, posZ, track1.eta(), triggerWeight);
      }
      if (configTask.doVariationContainers) {
        registry.fill(HIST("Trig_hist"), sampleIndex, posZ, track1.pt(), triggerWeight);
      }

      // FILL QA FOR TRIGGER PARTICLE
      if (isSameEvent && !configTask.removeQAForSystematics) {
        if (configTask.chooseCorrelationCase.value == static_cast<int>(CorrelationCase::TpcTpc)) {
          fillTriggerQa<Mc, TpcTpc, ChPartChPart>(multiplicity, track1.eta(), track1.phi(), track1.pt());
        } else if (configTask.chooseCorrelationCase.value == static_cast<int>(CorrelationCase::TpcMft)) {
          fillTriggerQa<Mc, TpcMft, ChPartChPart>(multiplicity, track1.eta(), track1.phi(), track1.pt());
        } else if (configTask.chooseCorrelationCase.value == static_cast<int>(CorrelationCase::TpcFv0a)) {
          fillTriggerQa<Mc, TpcFv0a, ChPartChPart>(multiplicity, track1.eta(), track1.phi(), track1.pt());
        } else if (configTask.chooseCorrelationCase.value == static_cast<int>(CorrelationCase::MftFv0a)) {
          fillTriggerQa<Mc, MftFv0a, ChPartChPart>(multiplicity, track1.eta(), track1.phi(), track1.pt());
        } else if (configTask.chooseCorrelationCase.value == static_cast<int>(CorrelationCase::TpcFt0a)) {
          fillTriggerQa<Mc, TpcFt0a, ChPartChPart>(multiplicity, track1.eta(), track1.phi(), track1.pt());
        } else if (configTask.chooseCorrelationCase.value == static_cast<int>(CorrelationCase::MftFt0a)) {
          fillTriggerQa<Mc, MftFt0a, ChPartChPart>(multiplicity, track1.eta(), track1.phi(), track1.pt());
        } else if (configTask.chooseCorrelationCase.value == static_cast<int>(CorrelationCase::TpcFt0c)) {
          fillTriggerQa<Mc, TpcFt0c, ChPartChPart>(multiplicity, track1.eta(), track1.phi(), track1.pt());
        } else if (configTask.chooseCorrelationCase.value == static_cast<int>(CorrelationCase::Ft0aFt0c)) {
          fillTriggerQa<Mc, Ft0aFt0c, ChPartChPart>(multiplicity, track1.eta(), track1.phi(), track1.pt());
        }
      }

      loopCounter++;

      for (auto const& track2 : tracksAssoc) {

        if (configTask.useCutNeutralParticles) {
          auto pdgAssociatedParticle = pdg->GetParticle(track2.pdgCode());
          if (!pdgAssociatedParticle || std::abs(pdgAssociatedParticle->Charge()) < o2::constants::math::Almost0) {
            continue;
          }
        }

        if (track1.globalIndex() == track2.globalIndex()) {
          continue;
        }
        if (track2.eta() < configTask.etaMcParticlesAssocMin || track2.eta() > configTask.etaMcParticlesAssocMax) {
          continue;
        }
        if (track2.pt() < configTask.ptMcParticlesAssocMin || track2.pt() > configTask.ptMcParticlesAssocMax) {
          continue;
        }
        if (configTask.useOnlyPrimaryInMc && !track2.isPhysicalPrimary()) {
          continue;
        }

        float deltaPhi = RecoDecay::constrainAngle(track1.phi() - track2.phi(), -PIHalf);
        float deltaEta = track1.eta() - track2.eta();

        if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
          target->getPairHist()->Fill(step, deltaEta, track2.pt(), track1.pt(), multiplicity, deltaPhi, posZ,
                                      triggerWeight * associatedWeight);
        } else if (configTask.doEtaDependentFlow) {
          target->getPairHist()->Fill(step, sampleIndex, posZ, track2.eta(), track1.eta(), deltaPhi, deltaEta,
                                      triggerWeight * associatedWeight);
        } else {
          target->getPairHist()->Fill(step, sampleIndex, posZ, track1.pt(), multiplicity, deltaPhi, deltaEta,
                                      triggerWeight * associatedWeight);
        }

        // FILL QA PLOTS for associated particle
        if (isSameEvent && (loopCounter == 1) && !configTask.removeQAForSystematics) {
          if (configTask.chooseCorrelationCase.value == static_cast<int>(CorrelationCase::TpcTpc)) {
            fillAssociatedQa<Mc, TpcTpc, ChPartChPart>(multiplicity, track2.eta(), track2.phi());
          } else if (configTask.chooseCorrelationCase.value == static_cast<int>(CorrelationCase::TpcMft)) {
            fillAssociatedQa<Mc, TpcMft, ChPartChPart>(multiplicity, track2.eta(), track2.phi());
          } else if (configTask.chooseCorrelationCase.value == static_cast<int>(CorrelationCase::TpcFv0a)) {
            fillAssociatedQa<Mc, TpcFv0a, ChPartChPart>(multiplicity, track2.eta(), track2.phi());
          } else if (configTask.chooseCorrelationCase.value == static_cast<int>(CorrelationCase::MftFv0a)) {
            fillAssociatedQa<Mc, MftFv0a, ChPartChPart>(multiplicity, track2.eta(), track2.phi());
          } else if (configTask.chooseCorrelationCase.value == static_cast<int>(CorrelationCase::TpcFt0a)) {
            fillAssociatedQa<Mc, TpcFt0a, ChPartChPart>(multiplicity, track2.eta(), track2.phi());
          } else if (configTask.chooseCorrelationCase.value == static_cast<int>(CorrelationCase::MftFt0a)) {
            fillAssociatedQa<Mc, MftFt0a, ChPartChPart>(multiplicity, track2.eta(), track2.phi());
          } else if (configTask.chooseCorrelationCase.value == static_cast<int>(CorrelationCase::TpcFt0c)) {
            fillAssociatedQa<Mc, TpcFt0c, ChPartChPart>(multiplicity, track2.eta(), track2.phi());
          } else if (configTask.chooseCorrelationCase.value == static_cast<int>(CorrelationCase::Ft0aFt0c)) {
            fillAssociatedQa<Mc, Ft0aFt0c, ChPartChPart>(multiplicity, track2.eta(), track2.phi());
          }
        } // end of fill QA
      } // end of loop over track2
    } // end of loop over track1
  }

  // ===============================================================================================================================================================================
  //      mixCollisions for RECONSTRUCTED events
  // ===============================================================================================================================================================================

  template <typename TCollisions, typename TTracksTrig, typename TTracksAssoc>
  void mixCollisions(TCollisions const& collisions, CorrelationContainer::CFStep step,
                     TTracksTrig const& tracksTrigger, TTracksAssoc const& tracksAssoc,
                     OutputObj<CorrelationContainer>& corrContainer, aod::BCsWithTimestamps const&)
  {
    // auto getMultiplicity = [this](FilteredCollisionsWSelMult::iterator const& collision) {
    //   auto multiplicity = getMultiplicityEstimator(collision, false);
    //   return multiplicity;
    // };

    auto getMultiplicity = [&tracksTrigger, this](FilteredCollisionsWSelMult::iterator const& collision) {
      auto associatedTracks = tracksTrigger.sliceByCached(o2::aod::track::collisionId, collision.globalIndex(), this->cache);
      // auto mult = 0.f;
      if (configCollision.useMultiplicityFromTracks) {
        return associatedTracks.size();
      }
      return getMultiplicityEstimator(collision, false);
    };

    // The first one that I call "Data" should work for data and mc rec
    using BinningTypeData = FlexibleBinningPolicy<std::tuple<decltype(getMultiplicity)>, aod::collision::PosZ, decltype(getMultiplicity)>;

    BinningTypeData binningWithTracksSize{{getMultiplicity}, {configAxis.binsMixingVertex, configAxis.binsMixingMultiplicity}};
    auto tracksTuple = std::make_tuple(tracksTrigger, tracksAssoc);
    Pair<TCollisions, TTracksTrig, TTracksAssoc, BinningTypeData> pair{binningWithTracksSize, configTask.nMixedEvents, -1, collisions, tracksTuple, &cache};

    for (const auto& [collision1, tracks1, collision2, tracks2] : pair) {

      if (!(isAcceptedCollision(collision1, false))) {
        continue;
      }
      if (!(isAcceptedCollision(collision2, false))) {
        continue;
      }

      auto bc = collision1.template bc_as<aod::BCsWithTimestamps>();
      loadEfficiencyCorrection(bc.timestamp());
      float multiplicity = 0.f;
      if (configCollision.useMultiplicityFromTracks) {
        multiplicity = tracks1.size();
      } else {
        multiplicity = getMultiplicityEstimator(collision1, false);
      }

      float centralityWeight = 1.0f;
      if (configCollision.useCentrality) {
        getCentralityWeight(centralityWeight, getCentralityEstimator<Data>(collision1, false));
        if (getCentralityEstimator<Data>(collision1, false) < configCollision.minCentrality || getCentralityEstimator<Data>(collision1, false) >= configCollision.maxCentrality) {
          continue;
        }
      }

      if (!configCollision.useCentrality && (multiplicity < configCollision.minMultiplicity || multiplicity >= configCollision.maxMultiplicity)) {
        continue;
      }

      corrContainer->fillEvent(multiplicity, step);
      fillCorrelations(corrContainer, step, tracks1, tracks2, multiplicity, collision1.posZ(), false, getMagneticField(bc.timestamp()), centralityWeight);
    }
  }

  template <typename TCollisions, typename TTracksTrig, typename TTracksAssoc, typename TPresliceTrigger, typename TPresliceAssociated>
  void mixCollisionsBis(TCollisions const& collisions, CorrelationContainer::CFStep step,
                        TTracksTrig const& tracksTrigger, TTracksAssoc const& tracksAssoc, TPresliceTrigger const& presliceTrigger, TPresliceAssociated const& presliceAssociated,
                        OutputObj<CorrelationContainer>& corrContainer, aod::BCsWithTimestamps const&)
  {
    // auto getMultiplicity = [this](FilteredCollisionsWSelMult::iterator const& collision) {
    //   auto multiplicity = getMultiplicityEstimator(collision, false);
    //   return multiplicity;
    // };

    auto getMultiplicity = [&tracksTrigger, this](FilteredCollisionsWSelMult::iterator const& collision) {
      auto associatedTracks = tracksTrigger.sliceByCached(o2::aod::track::collisionId, collision.globalIndex(), this->cache);
      auto mult = associatedTracks.size();
      if (configCollision.useMultiplicityFromTracks) {
        return mult;
      }
      return getMultiplicityEstimator(collision, false);
    };

    using MixedBinning = FlexibleBinningPolicy<std::tuple<decltype(getMultiplicity)>, aod::collision::PosZ, decltype(getMultiplicity)>;
    MixedBinning const binningOnVtxAndMult{{getMultiplicity}, {configAxis.binsMixingVertex, configAxis.binsMixingMultiplicity}};

    for (auto const& [collision1, collision2] : soa::selfCombinations(binningOnVtxAndMult, configTask.nMixedEvents, -1, collisions, collisions)) {

      if (!(isAcceptedCollision(collision1, false))) {
        continue;
      }
      if (!(isAcceptedCollision(collision2, false))) {
        continue;
      }
      if (collision1.globalIndex() == collision2.globalIndex()) {
        continue;
      }

      auto bc = collision1.template bc_as<aod::BCsWithTimestamps>();
      loadEfficiencyCorrection(bc.timestamp());
      float multiplicity = 0.f;
      if (configCollision.useMultiplicityFromTracks) {
        multiplicity = tracksTrigger.size();
      } else {
        multiplicity = getMultiplicityEstimator(collision1, false);
      }

      float centralityWeight = 1.0f;
      if (configCollision.useCentrality) {
        getCentralityWeight(centralityWeight, getCentralityEstimator<Data>(collision1, false));
        if (getCentralityEstimator<Data>(collision1, false) < configCollision.minCentrality || getCentralityEstimator<Data>(collision1, false) >= configCollision.maxCentrality) {
          continue;
        }
      }

      if (!configCollision.useCentrality && (multiplicity < configCollision.minMultiplicity || multiplicity >= configCollision.maxMultiplicity)) {
        continue;
      }

      auto slicedTriggerTracks = tracksTrigger.sliceBy(presliceTrigger, collision1.globalIndex());
      auto slicedAssociatedTracks = tracksAssoc.sliceBy(presliceAssociated, collision2.globalIndex());

      corrContainer->fillEvent(multiplicity, step);
      fillCorrelations(corrContainer, step, slicedTriggerTracks, slicedAssociatedTracks, multiplicity, collision1.posZ(), false, getMagneticField(bc.timestamp()), centralityWeight);
    }
  }

  template <typename TMftTemplate, typename TCollisions, typename TTracksTpc, typename TTracksTrig, typename TTracksAssoc, typename TPresliceTrigger, typename TPresliceAssociated>
  void mixCollisionsReassociatedMftTracks(TCollisions const& collisions, CorrelationContainer::CFStep step, TTracksTpc const& tracksTpc,
                                          TTracksTrig const& tracksTrigger, TTracksAssoc const& tracksAssoc, TPresliceTrigger const& presliceTrigger, TPresliceAssociated const& presliceAssociated,
                                          OutputObj<CorrelationContainer>& corrContainer, bool cutAmbiguousTracks, aod::BCsWithTimestamps const&)
  {
    // auto getMultiplicity = [this](FilteredCollisionsWSelMult::iterator const& collision) {
    //   auto multiplicity = getMultiplicityEstimator(collision, false);
    //   return multiplicity;
    // };

    auto getMultiplicity = [&tracksTpc, this](TCollisions::iterator const& collision) {
      auto associatedTracks = tracksTpc.sliceByCached(o2::aod::track::collisionId, collision.globalIndex(), this->cache);
      auto mult = associatedTracks.size();
      if (configCollision.useMultiplicityFromTracks) {
        return mult;
      }
      return getMultiplicityEstimator(collision, false);
    };

    using MixedBinning = FlexibleBinningPolicy<std::tuple<decltype(getMultiplicity)>, aod::collision::PosZ, decltype(getMultiplicity)>;
    MixedBinning const binningOnVtxAndMult{{getMultiplicity}, {configAxis.binsMixingVertex, configAxis.binsMixingMultiplicity}};

    for (auto const& [collision1, collision2] : soa::selfCombinations(binningOnVtxAndMult, configTask.nMixedEvents, -1, collisions, collisions)) {

      if (!isAcceptedCollision(collision1) || !isAcceptedCollision(collision2)) {
        continue;
      }
      if (collision1.globalIndex() == collision2.globalIndex()) {
        continue;
      }

      auto bc = collision1.template bc_as<aod::BCsWithTimestamps>();
      loadEfficiencyCorrection(bc.timestamp());
      auto tracksForMultiplicity = tracksTpc.sliceByCached(o2::aod::track::collisionId, collision1.globalIndex(), cache);
      float multiplicity = 0.f;
      if (configCollision.useMultiplicityFromTracks) {
        multiplicity = tracksForMultiplicity.size();
      } else {
        multiplicity = getMultiplicityEstimator(collision1, false);
      }

      float centralityWeight = 1.0f;
      if (configCollision.useCentrality) {
        getCentralityWeight(centralityWeight, getCentralityEstimator<Data>(collision1, false));
        if (getCentralityEstimator<Data>(collision1, false) < configCollision.minCentrality || getCentralityEstimator<Data>(collision1, false) >= configCollision.maxCentrality) {
          continue;
        }
      }

      if (!configCollision.useCentrality && (multiplicity < configCollision.minMultiplicity || multiplicity >= configCollision.maxMultiplicity)) {
        continue;
      }

      // if TPC-MFT cases
      if constexpr (std::is_same_v<FilteredTracksWDcaSel, TTracksTrig>) {
        auto slicedTriggerTracks = tracksTrigger.sliceBy(presliceTrigger, collision1.globalIndex());
        auto slicedAssociatedTracks = tracksAssoc.sliceBy(presliceAssociated, collision2.globalIndex());

        corrContainer->fillEvent(multiplicity, step);
        fillCorrelationsReassociatedMftTracks<TMftTemplate>(corrContainer, step, slicedTriggerTracks, slicedAssociatedTracks, multiplicity, collision1.posZ(), false, cutAmbiguousTracks, centralityWeight);
      } else if ((collision1.has_foundFT0() && collision2.has_foundFT0())) { // if MFT-FT0A cases
        auto slicedTriggerTracks = tracksTrigger.sliceBy(presliceTrigger, collision1.globalIndex());
        const auto& ft0 = collision2.foundFT0();

        corrContainer->fillEvent(multiplicity, step);
        fillCorrelationsFITReassociatedMftTracks<TMftTemplate>(corrContainer, step, slicedTriggerTracks, ft0, tracksAssoc, multiplicity, collision1.posZ(), false, cutAmbiguousTracks, isFT0A, centralityWeight);
      }
    } // end of for loop
  }

  template <typename TCollisions, typename TTracksTpc, typename TTracksTrig, typename TTracksAssoc, typename TPreslice>
  void mixCollisionsFIT(TCollisions const& collisions, CorrelationContainer::CFStep step, TTracksTpc const& tracksTpc,
                        TTracksTrig const& tracksTrigger, TTracksAssoc const& tracksAssoc, TPreslice const& preslice,
                        OutputObj<CorrelationContainer>& corrContainer, int fitType, aod::BCsWithTimestamps const&)
  {
    // auto getMultiplicity = [this](FilteredCollisionsWSelMult::iterator const& collision) {
    //   auto multiplicity = getMultiplicityEstimator(collision, false);
    //   return multiplicity;
    // };

    auto getMultiplicity = [&tracksTpc, this](FilteredCollisionsWSelMult::iterator const& collision) {
      auto associatedTracks = tracksTpc.sliceByCached(o2::aod::track::collisionId, collision.globalIndex(), this->cache);
      auto mult = associatedTracks.size();
      if (configCollision.useMultiplicityFromTracks) {
        return mult;
      }
      return getMultiplicityEstimator(collision, false);
    };

    using MixedBinning = FlexibleBinningPolicy<std::tuple<decltype(getMultiplicity)>, aod::collision::PosZ, decltype(getMultiplicity)>;
    MixedBinning const binningOnVtxAndMult{{getMultiplicity}, {configAxis.binsMixingVertex, configAxis.binsMixingMultiplicity}};

    for (auto const& [collision1, collision2] : soa::selfCombinations(binningOnVtxAndMult, configTask.nMixedEvents, -1, collisions, collisions)) {

      if (!isAcceptedCollision(collision1) || !isAcceptedCollision(collision2)) {
        continue;
      }

      if (collision1.globalIndex() == collision2.globalIndex()) {
        continue;
      }

      auto bc = collision1.template bc_as<aod::BCsWithTimestamps>();
      loadEfficiencyCorrection(bc.timestamp());

      // if constexpr (std::is_same_v<aod::FV0As, TTracksAssoc>) { // IF ASSOCIATED PARTICLE FROM FV0A
      //   if (collision1.has_foundFV0() && collision2.has_foundFV0()) {

      //     auto slicedTriggerTracks = tracksTrigger.sliceBy(preslice, collision1.globalIndex());
      //     auto tracksForMultiplicity = tracksTpc.sliceByCached(o2::aod::track::collisionId, collision1.globalIndex(), cache);
      //     const auto& fv0 = collision2.foundFV0();

      //     float multiplicity = 0.f;
      //     if (configCollision.useMultiplicityFromTracks) {
      //       multiplicity = tracksForMultiplicity.size();
      //     } else {
      //       multiplicity = getMultiplicityEstimator(collision1, false);
      //     }

      //     if (multiplicity < configCollision.minMultiplicity || multiplicity >= configCollision.maxMultiplicity) {
      //       continue;
      //     }

      //     corrContainer->fillEvent(multiplicity, step);
      //     fillCorrelationsFIT(corrContainer, step, slicedTriggerTracks, fv0, tracks2, multiplicity, collision1.posZ(), false, fitType);
      //   }
      // } // end of if condition for FV0s

      if constexpr (std::is_same_v<aod::FT0s, TTracksAssoc>) {
        if (collision1.has_foundFT0() && collision2.has_foundFT0()) {

          auto slicedTriggerTracks = tracksTrigger.sliceBy(preslice, collision1.globalIndex());
          auto tracksForMultiplicity = tracksTpc.sliceByCached(o2::aod::track::collisionId, collision1.globalIndex(), cache);
          const auto& ft0 = collision2.foundFT0();

          float multiplicity = 0.f;
          if (configCollision.useMultiplicityFromTracks) {
            multiplicity = tracksForMultiplicity.size();
          } else {
            multiplicity = getMultiplicityEstimator(collision1, false);
          }

          float centralityWeight = 1.0f;
          if (configCollision.useCentrality) {
            getCentralityWeight(centralityWeight, getCentralityEstimator<Data>(collision1, false));
            if (getCentralityEstimator<Data>(collision1, false) < configCollision.minCentrality || getCentralityEstimator<Data>(collision1, false) >= configCollision.maxCentrality) {
              continue;
            }
          }

          if (!configCollision.useCentrality && (multiplicity < configCollision.minMultiplicity || multiplicity >= configCollision.maxMultiplicity)) {
            continue;
          }

          corrContainer->fillEvent(multiplicity, step);
          fillCorrelationsFIT(corrContainer, step, slicedTriggerTracks, ft0, tracksAssoc, multiplicity, collision1.posZ(), false, fitType, centralityWeight);
        }
      } // end of if condition for TPC-FT0 or MFT-FT0s
    } // end of for loop
  }

  template <typename TCollisions, typename TTracksTpc, typename TFT0as, typename TFT0cs>
  void mixCollisionsFt0aFt0c(TCollisions const& collisions, CorrelationContainer::CFStep step,
                             TTracksTpc const& tracksTpc, TFT0as const&, TFT0cs const&,
                             OutputObj<CorrelationContainer>& corrContainer, aod::BCsWithTimestamps const&)
  {
    // auto getMultiplicity = [this](FilteredCollisionsWSelMult::iterator const& collision) {
    //   auto multiplicity = getMultiplicityEstimator(collision, false);
    //   return multiplicity;
    // };

    auto getMultiplicity = [&tracksTpc, this](FilteredCollisionsWSelMult::iterator const& collision) {
      auto associatedTracks = tracksTpc.sliceByCached(o2::aod::track::collisionId, collision.globalIndex(), this->cache);
      auto mult = associatedTracks.size();
      if (configCollision.useMultiplicityFromTracks) {
        return mult;
      }
      return getMultiplicityEstimator(collision, false);
    };

    using MixedBinning = FlexibleBinningPolicy<std::tuple<decltype(getMultiplicity)>, aod::collision::PosZ, decltype(getMultiplicity)>;
    MixedBinning const binningOnVtxAndMult{{getMultiplicity}, {configAxis.binsMixingVertex, configAxis.binsMixingMultiplicity}};

    for (auto const& [collision1, collision2] : soa::selfCombinations(binningOnVtxAndMult, configTask.nMixedEvents, -1, collisions, collisions)) {

      if (!isAcceptedCollision(collision1) || !isAcceptedCollision(collision2)) {
        continue;
      }

      if (collision1.globalIndex() == collision2.globalIndex()) {
        continue;
      }

      if (collision1.has_foundFT0() && collision2.has_foundFT0()) {

        const auto& ft0as = collision1.foundFT0();
        const auto& ft0cs = collision2.foundFT0();

        auto bc = collision1.template bc_as<aod::BCsWithTimestamps>();
        loadEfficiencyCorrection(bc.timestamp());
        auto tracksForMultiplicity = tracksTpc.sliceByCached(o2::aod::track::collisionId, collision1.globalIndex(), cache);
        float multiplicity = 0.f;
        if (configCollision.useMultiplicityFromTracks) {
          multiplicity = tracksForMultiplicity.size();
        } else {
          multiplicity = getMultiplicityEstimator(collision1, false);
        }

        float centralityWeight = 1.0f;
        if (configCollision.useCentrality) {
          getCentralityWeight(centralityWeight, getCentralityEstimator<Data>(collision1, false));
          if (getCentralityEstimator<Data>(collision1, false) < configCollision.minCentrality || getCentralityEstimator<Data>(collision1, false) >= configCollision.maxCentrality) {
            continue;
          }
        }

        if (!configCollision.useCentrality && (multiplicity < configCollision.minMultiplicity || multiplicity >= configCollision.maxMultiplicity)) {
          continue;
        }

        corrContainer->fillEvent(multiplicity, step);
        fillCorrelationsFt0aFt0c(corrContainer, step, ft0as, ft0cs, multiplicity, collision1.posZ(), true, centralityWeight);
      }
    } // end of for loop
  }

  void processCreateLookupTable(FilteredCollisionsWSelMultMcLabels const& collisions, soa::Join<aod::McCollisions, aod::McCollsExtra> const& mcCollisions)
  {
    recoVtxX.clear();
    recoVtxY.clear();
    recoVtxZ.clear();
    recoMultiplicity.clear();
    recoNumContrib.clear();
    recoMcCollisionId.clear();
    recoMcCollBestCollisionIndex.clear();

    recoVtxX.reserve(collisions.size());
    recoVtxY.reserve(collisions.size());
    recoVtxZ.reserve(collisions.size());
    recoMultiplicity.reserve(collisions.size());
    recoNumContrib.reserve(collisions.size());
    recoMcCollisionId.reserve(collisions.size());
    recoMcCollBestCollisionIndex.reserve(mcCollisions.size());

    for (auto const& col : collisions) {
      recoVtxX.emplace(col.globalIndex(), col.posX());
      recoVtxY.emplace(col.globalIndex(), col.posY());
      recoVtxZ.emplace(col.globalIndex(), col.posZ());
      recoMultiplicity.emplace(col.globalIndex(), getMultiplicityEstimator(col, false));
      recoNumContrib.emplace(col.globalIndex(), col.numContrib());
      recoMcCollisionId.emplace(col.globalIndex(), col.mcCollisionId());
    }

    for (auto const& mcCol : mcCollisions) {
      recoMcCollBestCollisionIndex.emplace(mcCol.globalIndex(), mcCol.bestCollisionIndex());
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processCreateLookupTable, "Process look uptable creation", false);

  // ===================================================================================================================================================================================================================================================================
  // ===================================================================================================================================================================================================================================================================
  //    SAME EVENT PROCESS FUNCTIONS
  // ===================================================================================================================================================================================================================================================================
  // ===================================================================================================================================================================================================================================================================

  // ===================================================================================================================================================================================================================================================================
  //    DATA
  // ===================================================================================================================================================================================================================================================================

  // =====================================
  //    DATA : process same event correlations: TPC-TPC h-h case
  // =====================================

  void processSameTpcTpcChCh(FilteredCollisionsWSelMult::iterator const& collision,
                             FilteredTracksWDcaSel const& tracks,
                             aod::BCsWithTimestamps const&)
  {
    if (!(isAcceptedCollision(collision, true))) {
      return;
    }

    if (!configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/hNTracks"), tracks.size());
    }

    auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
    loadEfficiencyCorrection(bc.timestamp());
    float multiplicity = 0.f;
    float centrality = -1.f;
    float centralityWeight = 1.f;

    if (!isAcceptedEventActivity(collision, tracks, multiplicity, centrality, centralityWeight)) {
      return;
    }

    sameEvent->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
    fillCorrelations(sameEvent, CorrelationContainer::CFStep::kCFStepReconstructed, tracks, tracks, multiplicity, collision.posZ(), true, getMagneticField(bc.timestamp()), centralityWeight);
  }
  PROCESS_SWITCH(HfTaskFlow, processSameTpcTpcChCh, "DATA : Process same-event correlations for TPC-TPC h-h case", false);

  // =====================================
  //    DATA : process same event correlations: MFT-MFT ch-ch case
  // =====================================

  void processSameMftMftChChReassociated3d(FilteredCollisionsWSelMult::iterator const& collision,
                                           soa::SmallGroups<aod::BestCollisionsFwd3d> const& reassociatedMftTracks,
                                           FilteredTracksWDcaSel const& tracks,
                                           FilteredMftTracks const&,
                                           aod::BCsWithTimestamps const&)
  {
    if (!(isAcceptedCollision(collision, true))) {
      return;
    }

    auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
    loadEfficiencyCorrection(bc.timestamp());
    float multiplicity = 0.f;
    float centrality = -1.f;
    float centralityWeight = 1.f;

    if (!isAcceptedEventActivity(collision, tracks, multiplicity, centrality, centralityWeight)) {
      return;
    }

    auto uncorrectedMultiplicity = multiplicity;

    if (configCollision.useMultiplicityFromTracksCorrected) {
      multiplicity = getCorrectedMultiplicity(tracks);
    }

    if (!configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/hMultiplicity_uncorrected_vs_corrected"), uncorrectedMultiplicity, multiplicity);
    }

    if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
      sameEvent->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
      fillCorrelationsFITReassociatedMftTracks<FilteredMftTracks>(sameEvent, CorrelationContainer::CFStep::kCFStepReconstructed, reassociatedMftTracks, reassociatedMftTracks, tracks, multiplicity, collision.posZ(), true, false, isFT0A, centralityWeight);
    } else {
      sameEventMftMft->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
      fillCorrelationsFITReassociatedMftTracks<FilteredMftTracks>(sameEventMftMft, CorrelationContainer::CFStep::kCFStepReconstructed, reassociatedMftTracks, reassociatedMftTracks, tracks, multiplicity, collision.posZ(), true, false, isFT0A, centralityWeight);
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processSameMftMftChChReassociated3d, "DATA : Process same-event correlations for MFT-MFT h-h case 3d reassociated", false);

  // =====================================
  //    DATA : process same event correlations: TPC-TPC HF-h case for D0
  // =====================================

  // void processSameTpcTpcD0Ch(FilteredCollisionsWSelMult::iterator const& collision,
  //                            FilteredTracksWDcaSel const& tracks,
  //                            HfCandidatesSelD0 const& candidates,
  //                            aod::BCsWithTimestamps const&)
  // {
  //   auto fillEventSelectionPlots = true;

  //   // When doing reference flow, two cases are used (HF-h, h-h) and thus eventSelectionPlots was filled twice
  //   if (configTask.doReferenceFlow) {
  //     fillEventSelectionPlots = false;
  //   }

  //   if (!(isAcceptedCollision(collision, fillEventSelectionPlots))) {
  //     return;
  //   }

  //   if (!configTask.removeQAForSystematics) {
  //     registry.fill(HIST("Data/hNTracks"), tracks.size());
  //   }

  //   auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
  //   loadEfficiencyCorrection(bc.timestamp());
  //   float multiplicity = 0.f;
  //   float centrality = -1.f;
  //   float centralityWeight = 1.f;

  //   if (!isAcceptedEventActivity(collision, tracks, multiplicity, centrality, centralityWeight)) {
  //     return;
  //   }

  //   sameEventHf->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
  //   fillCorrelations(sameEventHf, CorrelationContainer::CFStep::kCFStepReconstructed, candidates, tracks, multiplicity, collision.posZ(), true, getMagneticField(bc.timestamp()), centralityWeight);
  // }
  // PROCESS_SWITCH(HfTaskFlow, processSameTpcTpcD0Ch, "DATA : Process same-event correlations for TPC-TPC D0-h case", false);

  // =====================================
  //    DATA : process same event correlations: TPC-TPC HF-h case for Lc
  // =====================================

  // void processSameTpcTpcLcCh(FilteredCollisionsWSelMult::iterator const& collision,
  //                            FilteredTracksWDcaSel const& tracks,
  //                            HfCandidatesSelLc const& candidates,
  //                            aod::BCsWithTimestamps const&)
  // {
  //   auto fillEventSelectionPlots = true;

  //   // When doing reference flow, two cases are used (HF-h, h-h) and thus eventSelectionPlots was filled twice
  //   if (configTask.doReferenceFlow) {
  //     fillEventSelectionPlots = false;
  //   }

  //   if (!(isAcceptedCollision(collision, fillEventSelectionPlots))) {
  //     return;
  //   }

  //   if (!configTask.removeQAForSystematics) {
  //     registry.fill(HIST("Data/hNTracks"), tracks.size());
  //   }

  //   auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
  //   loadEfficiencyCorrection(bc.timestamp());
  //   float multiplicity = 0.f;
  //   float centrality = -1.f;
  //   float centralityWeight = 1.f;

  //   if (!isAcceptedEventActivity(collision, tracks, multiplicity, centrality, centralityWeight)) {
  //     return;
  //   }

  //   sameEventHf->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
  //   fillCorrelations(sameEventHf, CorrelationContainer::CFStep::kCFStepReconstructed, candidates, tracks, multiplicity, collision.posZ(), true, getMagneticField(bc.timestamp()), centralityWeight);
  // }
  // PROCESS_SWITCH(HfTaskFlow, processSameTpcTpcLcCh, "DATA : Process same-event correlations for TPC-TPC Lc-h case", false);

  // =====================================
  //    DATA : process same event correlations: TPC-MFT h-h case
  // =====================================

  void processSameTpcMftChCh(FilteredCollisionsWSelMult::iterator const& collision,
                             FilteredTracksWDcaSel const& tracks,
                             FilteredMftTracks const& mftTracks,
                             aod::BCsWithTimestamps const&)
  {
    if (!(isAcceptedCollision(collision, true))) {
      return;
    }

    if (!configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/hNTracks"), tracks.size());
    }

    auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
    loadEfficiencyCorrection(bc.timestamp());
    float multiplicity = 0.f;
    float centrality = -1.f;
    float centralityWeight = 1.f;

    if (!isAcceptedEventActivity(collision, tracks, multiplicity, centrality, centralityWeight)) {
      return;
    }

    if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
      sameEvent->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
      fillCorrelations(sameEvent, CorrelationContainer::CFStep::kCFStepReconstructed, tracks, mftTracks, multiplicity, collision.posZ(), true, getMagneticField(bc.timestamp()), centralityWeight);
    } else {
      sameEventTpcMft->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
      fillCorrelations(sameEventTpcMft, CorrelationContainer::CFStep::kCFStepReconstructed, tracks, mftTracks, multiplicity, collision.posZ(), true, getMagneticField(bc.timestamp()), centralityWeight);
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processSameTpcMftChCh, "DATA : Process same-event correlations for TPC-MFT h-h case", false);

  // void processSameTpcMftChChReassociated(FilteredCollisionsWSelMult::iterator const& collision,
  //                                        soa::SmallGroups<aod::BestCollisionsFwd> const& reassociatedMftTracks,
  //                                        FilteredTracksWDcaSel const& tracks,
  //                                        FilteredMftTracks const& mftTracks,
  //                                        aod::BCsWithTimestamps const&)
  // {
  //   if (!(isAcceptedCollision(collision, true))) {
  //     return;
  //   }

  //   if (!configTask.removeQAForSystematics) {
  //     registry.fill(HIST("Data/hNTracks"), tracks.size());
  //     registry.fill(HIST("Data/Mft/hNMftTracks"), mftTracks.size());
  //     registry.fill(HIST("Data/Mft/hNBestCollisionFwd"), reassociatedMftTracks.size());
  //   }

  //   auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
  //   loadEfficiencyCorrection(bc.timestamp());
  //   float multiplicity = 0.f;
  //   float centrality = -1.f;
  //   float centralityWeight = 1.f;

  //   if (!isAcceptedEventActivity(collision, tracks, multiplicity, centrality, centralityWeight)) {
  //     return;
  //   }

  //   if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
  //     sameEvent->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
  //     fillCorrelationsReassociatedMftTracks<FilteredMftTracks>(sameEvent, CorrelationContainer::CFStep::kCFStepReconstructed, tracks, reassociatedMftTracks, multiplicity, collision.posZ(), true, false, centralityWeight);
  //   } else {
  //     sameEventTpcMft->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
  //     fillCorrelationsReassociatedMftTracks<FilteredMftTracks>(sameEventTpcMft, CorrelationContainer::CFStep::kCFStepReconstructed, tracks, reassociatedMftTracks, multiplicity, collision.posZ(), true, false, centralityWeight);
  //   }
  // }
  // PROCESS_SWITCH(HfTaskFlow, processSameTpcMftChChReassociated, "DATA : Process same-event correlations for TPC-MFT h-h case reassociated", false);

  void processSameTpcMftChChReassociated3d(FilteredCollisionsWSelMult::iterator const& collision,
                                           soa::SmallGroups<aod::BestCollisionsFwd3d> const& reassociatedMftTracks,
                                           FilteredTracksWDcaSel const& tracks,
                                           FilteredMftTracks const& mftTracks,
                                           aod::BCsWithTimestamps const&)
  {
    if (!(isAcceptedCollision(collision, true))) {
      return;
    }

    if (!configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/hNTracks"), tracks.size());
      registry.fill(HIST("Data/Mft/hNMftTracks"), mftTracks.size());
      registry.fill(HIST("Data/Mft/hNBestCollisionFwd"), reassociatedMftTracks.size());
    }

    auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
    loadEfficiencyCorrection(bc.timestamp());
    float multiplicity = 0.f;
    float centrality = -1.f;
    float centralityWeight = 1.f;

    if (!isAcceptedEventActivity(collision, tracks, multiplicity, centrality, centralityWeight)) {
      return;
    }

    auto uncorrectedMultiplicity = multiplicity;

    if (configCollision.useMultiplicityFromTracksCorrected) {
      multiplicity = getCorrectedMultiplicity(tracks);
    }

    if (!configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/hMultiplicity_uncorrected_vs_corrected"), uncorrectedMultiplicity, multiplicity);
    }

    if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
      sameEvent->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
      fillCorrelationsReassociatedMftTracks<FilteredMftTracks>(sameEvent, CorrelationContainer::CFStep::kCFStepReconstructed, tracks, reassociatedMftTracks, multiplicity, collision.posZ(), true, false, centralityWeight);
    } else {
      sameEventTpcMft->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
      fillCorrelationsReassociatedMftTracks<FilteredMftTracks>(sameEventTpcMft, CorrelationContainer::CFStep::kCFStepReconstructed, tracks, reassociatedMftTracks, multiplicity, collision.posZ(), true, false, centralityWeight);
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processSameTpcMftChChReassociated3d, "DATA : Process same-event correlations for TPC-MFT h-h case 3d reassociated", false);

  void processSameTpcMftChChNonAmbiguous(FilteredCollisionsWSelMult::iterator const& collision,
                                         soa::SmallGroups<aod::BestCollisionsFwd> const& reassociatedMftTracks,
                                         FilteredTracksWDcaSel const& tracks,
                                         FilteredMftTracks const& mftTracks,
                                         aod::BCsWithTimestamps const&)
  {
    if (!(isAcceptedCollision(collision, true))) {
      return; // when process function has iterator
    }

    if (!configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/hNTracks"), tracks.size());
      registry.fill(HIST("Data/Mft/hNMftTracks"), mftTracks.size());
      registry.fill(HIST("Data/Mft/hNBestCollisionFwd"), reassociatedMftTracks.size());
    }

    auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
    loadEfficiencyCorrection(bc.timestamp());
    float multiplicity = 0.f;
    float centrality = -1.f;
    float centralityWeight = 1.f;

    if (!isAcceptedEventActivity(collision, tracks, multiplicity, centrality, centralityWeight)) {
      return;
    }

    if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
      sameEvent->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
      fillCorrelationsReassociatedMftTracks<FilteredMftTracks>(sameEvent, CorrelationContainer::CFStep::kCFStepReconstructed, tracks, reassociatedMftTracks, multiplicity, collision.posZ(), true, true, centralityWeight);
    } else {
      sameEventTpcMft->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
      fillCorrelationsReassociatedMftTracks<FilteredMftTracks>(sameEventTpcMft, CorrelationContainer::CFStep::kCFStepReconstructed, tracks, reassociatedMftTracks, multiplicity, collision.posZ(), true, true, centralityWeight);
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processSameTpcMftChChNonAmbiguous, "DATA : Process same-event correlations for TPC-MFT h-h case with non-ambiguous tracks", false);

  // =====================================
  //    DATA : process same event correlations: TPC-MFT HF-h case for D0
  // =====================================

  void processSameTpcMftD0Ch(FilteredCollisionsWSelMult::iterator const& collision,
                             HfCandidatesSelD0 const& candidates,
                             FilteredTracksWDcaSel const& tracks,
                             FilteredMftTracks const& mftTracks,
                             aod::BCsWithTimestamps const&)
  {
    auto fillEventSelectionPlots = true;

    // When doing reference flow, two cases are used (HF-h, h-h) and thus eventSelectionPlots was filled twice
    if (configTask.doReferenceFlow) {
      fillEventSelectionPlots = false;
    }

    if (!(isAcceptedCollision(collision, fillEventSelectionPlots))) {
      return;
    }

    auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
    loadEfficiencyCorrection(bc.timestamp());
    float multiplicity = 0.f;
    float centrality = -1.f;
    float centralityWeight = 1.f;

    if (!isAcceptedEventActivity(collision, tracks, multiplicity, centrality, centralityWeight)) {
      return;
    }

    sameEventHf->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
    fillCorrelations(sameEventHf, CorrelationContainer::CFStep::kCFStepReconstructed, candidates, mftTracks, multiplicity, collision.posZ(), true, getMagneticField(bc.timestamp()), centralityWeight);
  }
  PROCESS_SWITCH(HfTaskFlow, processSameTpcMftD0Ch, "DATA : Process same-event correlations for TPC-MFT D0-h case", false);

  // void processSameTpcMftD0ChReassociated(FilteredCollisionsWSelMult::iterator const& collision,
  //                                        HfCandidatesSelD0 const& candidates,
  //                                        soa::SmallGroups<aod::BestCollisionsFwd> const& reassociatedMftTracks,
  //                                        FilteredTracksWDcaSel const& tracks,
  //                                        FilteredMftTracks const&,
  //                                        aod::BCsWithTimestamps const&)
  // {
  //   if (!(isAcceptedCollision(collision, true))) {
  //     return; // when process function has iterator
  //   }

  //   auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
  //   loadEfficiencyCorrection(bc.timestamp());
  //   float multiplicity = 0.f;
  //   float centrality = -1.f;
  //   float centralityWeight = 1.f;

  //   if (!isAcceptedEventActivity(collision, tracks, multiplicity, centrality, centralityWeight)) {
  //     return;
  //   }

  //   sameEventHf->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
  //   fillCorrelationsReassociatedMftTracks<FilteredMftTracks>(sameEventHf, CorrelationContainer::CFStep::kCFStepReconstructed, candidates, reassociatedMftTracks, multiplicity, collision.posZ(), true, false, centralityWeight);
  // }
  // PROCESS_SWITCH(HfTaskFlow, processSameTpcMftD0ChReassociated, "DATA : Process same-event correlations for TPC-MFT D0-h case reassociated", false);

  // =====================================
  //    DATA : process same event correlations: TPC-MFT HF-h case for Lc
  // =====================================

  void processSameTpcMftLcCh(FilteredCollisionsWSelMult::iterator const& collision,
                             HfCandidatesSelLc const& candidates,
                             FilteredTracksWDcaSel const& tracks,
                             FilteredMftTracks const& mftTracks,
                             aod::BCsWithTimestamps const&)
  {
    auto fillEventSelectionPlots = true;

    // When doing reference flow, two cases are used (HF-h, h-h) and thus eventSelectionPlots was filled twice
    if (configTask.doReferenceFlow) {
      fillEventSelectionPlots = false;
    }

    if (!(isAcceptedCollision(collision, fillEventSelectionPlots))) {
      return;
    }

    auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
    loadEfficiencyCorrection(bc.timestamp());
    float multiplicity = 0.f;
    float centrality = -1.f;
    float centralityWeight = 1.f;

    if (!isAcceptedEventActivity(collision, tracks, multiplicity, centrality, centralityWeight)) {
      return;
    }

    sameEventHf->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
    fillCorrelations(sameEventHf, CorrelationContainer::CFStep::kCFStepReconstructed, candidates, mftTracks, multiplicity, collision.posZ(), true, getMagneticField(bc.timestamp()), centralityWeight);
  }
  PROCESS_SWITCH(HfTaskFlow, processSameTpcMftLcCh, "DATA : Process same-event correlations for TPC-MFT Lc-h case", false);

  // void processSameTpcMftLcChReassociated(FilteredCollisionsWSelMult::iterator const& collision,
  //                                        HfCandidatesSelLc const& candidates,
  //                                        soa::SmallGroups<aod::BestCollisionsFwd> const& reassociatedMftTracks,
  //                                        FilteredTracksWDcaSel const& tracks,
  //                                        FilteredMftTracks const&,
  //                                        aod::BCsWithTimestamps const&)
  // {
  //   if (!(isAcceptedCollision(collision, true))) {
  //     return; // when process function has iterator
  //   }

  //   auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
  //   loadEfficiencyCorrection(bc.timestamp());
  //   float multiplicity = 0.f;
  //   float centrality = -1.f;
  //   float centralityWeight = 1.f;

  //   if (!isAcceptedEventActivity(collision, tracks, multiplicity, centrality, centralityWeight)) {
  //     return;
  //   }

  //   sameEventHf->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
  //   fillCorrelationsReassociatedMftTracks<FilteredMftTracks>(sameEventHf, CorrelationContainer::CFStep::kCFStepReconstructed, candidates, reassociatedMftTracks, multiplicity, collision.posZ(), true, false, centralityWeight);
  // }
  // PROCESS_SWITCH(HfTaskFlow, processSameTpcMftLcChReassociated, "DATA : Process same-event correlations for TPC-MFT Lc-h case reassociated", false);

  // =====================================
  //    DATA : process same event correlations: TPC-FV0A Ch. Part. - Ch. Part
  // =====================================

  // void processSameTpcFv0aChCh(FilteredCollisionsWSelMult::iterator const& collision,
  //                             FilteredTracksWDcaSel const& tracks,
  //                             aod::FV0As const& fv0as)
  // {
  //   if (!(isAcceptedCollision(collision, true))) {
  //     return;
  //   }

  //   if (collision.has_foundFV0()) {
  //     const auto& fv0 = collision.foundFV0();

  //     registry.fill(HIST("Data/hNTracks"), tracks.size());
  //     auto multiplicity = getMultiplicityEstimator(collision, true);

  //     if (multiplicity < configCollision.minMultiplicity || multiplicity >= configCollision.maxMultiplicity) {
  //       return;
  //     }

  //     sameEvent->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
  //     fillCorrelationsFIT(sameEvent, CorrelationContainer::CFStep::kCFStepReconstructed, tracks, fv0, fv0as, multiplicity, collision.posZ(), true, isFV0A);
  //   }
  // }
  // PROCESS_SWITCH(HfTaskFlow, processSameTpcFv0aChCh, "DATA : Process same-event correlations for TPC-FV0-A h-h case", false);

  // // =====================================
  // //    DATA : process same event correlations: TPC-FV0A D0 - Ch. Part
  // // =====================================

  // void processSameTpcFv0aD0Ch(FilteredCollisionsWSelMult::iterator const& collision,
  //                             HfCandidatesSelD0 const& candidates,
  //                             aod::FV0As const& fv0as)
  // {
  //   if (!(isAcceptedCollision(collision, true))) {
  //     return;
  //   }

  //   if (collision.has_foundFV0()) {
  //     const auto& fv0 = collision.foundFV0();
  //     auto multiplicity = getMultiplicityEstimator(collision, true);

  //     if (multiplicity < configCollision.minMultiplicity || multiplicity >= configCollision.maxMultiplicity) {
  //       return;
  //     }

  //     sameEventHf->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
  //     fillCorrelationsFIT(sameEventHf, CorrelationContainer::CFStep::kCFStepReconstructed, candidates, fv0, fv0as, multiplicity, collision.posZ(), true, isFV0A);
  //   }
  // }
  // PROCESS_SWITCH(HfTaskFlow, processSameTpcFv0aD0Ch, "DATA : Process same-event correlations for TPC-FV0-A D0-h case", false);

  // // =====================================
  // //    DATA : process same event correlations: TPC-FV0A Lc - Ch. Part
  // // =====================================

  // void processSameTpcFv0aLcCh(FilteredCollisionsWSelMult::iterator const& collision,
  //                             HfCandidatesSelLc const& candidates,
  //                             aod::FV0As const& fv0as)
  // {
  //   if (!(isAcceptedCollision(collision, true))) {
  //     return;
  //   }

  //   if (collision.has_foundFV0()) {
  //     const auto& fv0 = collision.foundFV0();
  //     auto multiplicity = getMultiplicityEstimator(collision, true);

  //     if (multiplicity < configCollision.minMultiplicity || multiplicity >= configCollision.maxMultiplicity) {
  //       return;
  //     }

  //     sameEventHf->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
  //     fillCorrelationsFIT(sameEventHf, CorrelationContainer::CFStep::kCFStepReconstructed, candidates, fv0, fv0as, multiplicity, collision.posZ(), true, isFV0A);
  //   }
  // }
  // PROCESS_SWITCH(HfTaskFlow, processSameTpcFv0aLcCh, "DATA : Process same-event correlations for TPC-FV0-A Lc-h case", false);

  // // =====================================
  // //    DATA : process same event correlations: MFT-FV0A Ch. Part. - Ch. Part
  // // =====================================

  // void processSameMftFv0aChCh(FilteredCollisionsWSelMult::iterator const& collision,
  //                             FilteredMftTracks const& mftTracks,
  //                             aod::FV0As const& fv0as)
  // {
  //   if (!(isAcceptedCollision(collision, true))) {
  //     return;
  //   }

  //   if (collision.has_foundFV0()) {
  //     const auto& fv0 = collision.foundFV0();
  //     auto multiplicity = getMultiplicityEstimator(collision, true);

  //     if (multiplicity < configCollision.minMultiplicity || multiplicity >= configCollision.maxMultiplicity) {
  //       return;
  //     }

  //     sameEvent->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
  //     fillCorrelationsFIT(sameEvent, CorrelationContainer::CFStep::kCFStepReconstructed, mftTracks, fv0, fv0as, multiplicity, collision.posZ(), true, isFV0A);
  //   }
  // }
  // PROCESS_SWITCH(HfTaskFlow, processSameMftFv0aChCh, "DATA : Process same-event correlations for MFT-FV0-A h-h case", false);

  // void processSameMftFv0aChChReassociated(FilteredCollisionsWSelMult::iterator const& collision,
  //                                         soa::SmallGroups<aod::BestCollisionsFwd> const& reassociatedMftTracks,
  //                                         FilteredMftTracks const&,
  //                                         aod::FV0As const& fv0as)
  // {
  //   if (!(isAcceptedCollision(collision, true))) {
  //     return;
  //   }

  //   if (collision.has_foundFV0()) {
  //     const auto& fv0 = collision.foundFV0();
  //     auto multiplicity = getMultiplicityEstimator(collision, true);

  //     if (multiplicity < configCollision.minMultiplicity || multiplicity >= configCollision.maxMultiplicity) {
  //       return;
  //     }

  //     sameEvent->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
  //     fillCorrelationsFITReassociatedMftTracks<FilteredMftTracks>(sameEvent, CorrelationContainer::CFStep::kCFStepReconstructed, reassociatedMftTracks, fv0, fv0as, multiplicity, collision.posZ(), true, false, isFV0A);
  //   }
  // }
  // PROCESS_SWITCH(HfTaskFlow, processSameMftFv0aChChReassociated, "DATA : Process same-event correlations for MFT-FV0a h-h case reassociated", false);

  /*
  void processSameMftFv0aChChReassociated3d(FilteredCollisionsWSelMult::iterator const& collision,
                                            soa::SmallGroups<aod::BestCollisionsFwd> const& reassociatedMftTracks,
                                            FilteredMftTracks const&,
                                            aod::FV0As const& fv0as)
  {
    if (!(isAcceptedCollision(collision, true))) {
      return;
    }

    if (collision.has_foundFV0()) {
      const auto& fv0 = collision.foundFV0();
      auto multiplicity = getMultiplicityEstimator(collision, true);

      if (multiplicity < configCollision.minMultiplicity || multiplicity >= configCollision.maxMultiplicity) {
        return;
      }

      sameEvent->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
      fillCorrelationsFITReassociatedMftTracks<FilteredMftTracks>(sameEvent, CorrelationContainer::CFStep::kCFStepReconstructed, reassociatedMftTracks, fv0, fv0as, multiplicity, collision.posZ(), true, false, isFV0A);
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processSameMftFv0aChChReassociated3d, "DATA : Process same-event correlations for MFT-FV0a h-h case 3d reassociated", false);
  */

  // void processSameMftFv0aChChNonAmbiguous(FilteredCollisionsWSelMult::iterator const& collision,
  //                                         soa::SmallGroups<aod::BestCollisionsFwd> const& reassociatedMftTracks,
  //                                         FilteredMftTracks const&,
  //                                         aod::FV0As const& fv0as)
  // {
  //   if (!(isAcceptedCollision(collision, true))) {
  //     return;
  //   }

  //   if (collision.has_foundFV0()) {
  //     const auto& fv0 = collision.foundFV0();
  //     auto multiplicity = getMultiplicityEstimator(collision, true);

  //     if (multiplicity < configCollision.minMultiplicity || multiplicity >= configCollision.maxMultiplicity) {
  //       return;
  //     }

  //     sameEvent->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
  //     fillCorrelationsFITReassociatedMftTracks<FilteredMftTracks>(sameEvent, CorrelationContainer::CFStep::kCFStepReconstructed, reassociatedMftTracks, fv0, fv0as, multiplicity, collision.posZ(), true, true, isFV0A);
  //   }
  // }
  // PROCESS_SWITCH(HfTaskFlow, processSameMftFv0aChChNonAmbiguous, "DATA : Process same-event correlations for MFT-FV0a h-h non-ambiguous case", false);

  // =====================================
  //    DATA : process same event correlations: TPC-FT0A Ch. Part. - Ch. Part
  // =====================================

  void processSameTpcFt0aChCh(FilteredCollisionsWSelMult::iterator const& collision,
                              FilteredTracksWDcaSel const& tracks,
                              aod::FT0s const& ft0as,
                              aod::BCsWithTimestamps const&)
  {
    if (!(isAcceptedCollision(collision, true))) {
      return;
    }

    auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
    loadEfficiencyCorrection(bc.timestamp());

    if (collision.has_foundFT0()) {
      loadGain(bc);
      const auto& ft0 = collision.foundFT0();
      if (!configTask.removeQAForSystematics) {
        registry.fill(HIST("Data/hNTracks"), tracks.size());
      }
      float multiplicity = 0.f;
      float centrality = -1.f;
      float centralityWeight = 1.f;

      if (!isAcceptedEventActivity(collision, tracks, multiplicity, centrality, centralityWeight)) {
        return;
      }

      if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
        sameEvent->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
        fillCorrelationsFIT(sameEvent, CorrelationContainer::CFStep::kCFStepReconstructed, tracks, ft0, ft0as, multiplicity, collision.posZ(), true, isFT0A, centralityWeight);
      } else {
        sameEventTpcFt0a->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
        fillCorrelationsFIT(sameEventTpcFt0a, CorrelationContainer::CFStep::kCFStepReconstructed, tracks, ft0, ft0as, multiplicity, collision.posZ(), true, isFT0A, centralityWeight);
      }
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processSameTpcFt0aChCh, "DATA : Process same-event correlations for TPC-FT0-A h-h case", false);

  // =====================================
  //    DATA : process same event correlations: TPC-FT0A D0 - Ch. Part
  // =====================================

  void processSameTpcFt0aD0Ch(FilteredCollisionsWSelMult::iterator const& collision,
                              HfCandidatesSelD0 const& candidates,
                              aod::FT0s const& ft0as,
                              FilteredTracksWDcaSel const& tracks,
                              aod::BCsWithTimestamps const&)
  {
    if (!(isAcceptedCollision(collision, true))) {
      return;
    }

    auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
    loadEfficiencyCorrection(bc.timestamp());

    if (collision.has_foundFT0()) {
      loadGain(bc);
      const auto& ft0 = collision.foundFT0();
      float multiplicity = 0.f;
      float centrality = -1.f;
      float centralityWeight = 1.f;

      if (!isAcceptedEventActivity(collision, tracks, multiplicity, centrality, centralityWeight)) {
        return;
      }

      sameEventHf->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
      fillCorrelationsFIT(sameEventHf, CorrelationContainer::CFStep::kCFStepReconstructed, candidates, ft0, ft0as, multiplicity, collision.posZ(), true, isFT0A, centralityWeight);
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processSameTpcFt0aD0Ch, "DATA : Process same-event correlations for TPC-FT0-A D0-h case", false);

  // =====================================
  //    DATA : process same event correlations: TPC-FT0A Lc - Ch. Part
  // =====================================

  void processSameTpcFt0aLcCh(FilteredCollisionsWSelMult::iterator const& collision,
                              HfCandidatesSelLc const& candidates,
                              aod::FT0s const& ft0as,
                              FilteredTracksWDcaSel const& tracks,
                              aod::BCsWithTimestamps const&)
  {
    if (!(isAcceptedCollision(collision, true))) {
      return;
    }

    auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
    loadEfficiencyCorrection(bc.timestamp());

    if (collision.has_foundFT0()) {
      loadGain(bc);
      const auto& ft0 = collision.foundFT0();
      float multiplicity = 0.f;
      float centrality = -1.f;
      float centralityWeight = 1.f;

      if (!isAcceptedEventActivity(collision, tracks, multiplicity, centrality, centralityWeight)) {
        return;
      }

      sameEventHf->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
      fillCorrelationsFIT(sameEventHf, CorrelationContainer::CFStep::kCFStepReconstructed, candidates, ft0, ft0as, multiplicity, collision.posZ(), true, isFT0A, centralityWeight);
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processSameTpcFt0aLcCh, "DATA : Process same-event correlations for TPC-FT0-A Lc-h case", false);

  // =====================================
  //    DATA : process same event correlations: TPC-FT0A Ch. Part. - Ch. Part
  // =====================================

  void processSameMftFt0aChCh(FilteredCollisionsWSelMult::iterator const& collision,
                              FilteredMftTracks const& mftTracks,
                              aod::FT0s const& ft0as,
                              FilteredTracksWDcaSel const& tracks,
                              aod::BCsWithTimestamps const&)
  {
    if (!(isAcceptedCollision(collision, true))) {
      return;
    }

    auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
    loadEfficiencyCorrection(bc.timestamp());

    if (collision.has_foundFT0()) {
      loadGain(bc);
      const auto& ft0 = collision.foundFT0();
      float multiplicity = 0.f;
      float centrality = -1.f;
      float centralityWeight = 1.f;

      if (!isAcceptedEventActivity(collision, tracks, multiplicity, centrality, centralityWeight)) {
        return;
      }

      if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
        sameEvent->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
        fillCorrelationsFIT(sameEvent, CorrelationContainer::CFStep::kCFStepReconstructed, mftTracks, ft0, ft0as, multiplicity, collision.posZ(), true, isFT0A, centralityWeight);
      } else {
        sameEventMftFt0a->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
        fillCorrelationsFIT(sameEventMftFt0a, CorrelationContainer::CFStep::kCFStepReconstructed, mftTracks, ft0, ft0as, multiplicity, collision.posZ(), true, isFT0A, centralityWeight);
      }
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processSameMftFt0aChCh, "DATA : Process same-event correlations for MFT-FT0-A h-h case", false);

  // void processSameMftFt0aChChReassociated(FilteredCollisionsWSelMult::iterator const& collision,
  //                                         soa::SmallGroups<aod::BestCollisionsFwd> const& reassociatedMftTracks,
  //                                         FilteredMftTracks const&,
  //                                         aod::FT0s const& ft0as,
  //                                         FilteredTracksWDcaSel const& tracks,
  //                                         aod::BCsWithTimestamps const&)
  // {
  //   if (!(isAcceptedCollision(collision, true))) {
  //     return;
  //   }

  //   auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
  //   loadEfficiencyCorrection(bc.timestamp());

  //   if (collision.has_foundFT0()) {

  //     loadGain(bc);
  //     const auto& ft0 = collision.foundFT0();
  //     float multiplicity = 0.f;
  //     float centrality = -1.f;
  //     float centralityWeight = 1.f;

  //     if (!isAcceptedEventActivity(collision, tracks, multiplicity, centrality, centralityWeight)) {
  //       return;
  //     }

  //     if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
  //       sameEvent->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
  //       fillCorrelationsFITReassociatedMftTracks<FilteredMftTracks>(sameEvent, CorrelationContainer::CFStep::kCFStepReconstructed, reassociatedMftTracks, ft0, ft0as, multiplicity, collision.posZ(), true, false, isFT0A, centralityWeight);
  //     } else {
  //       sameEventMftFt0a->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
  //       fillCorrelationsFITReassociatedMftTracks<FilteredMftTracks>(sameEventMftFt0a, CorrelationContainer::CFStep::kCFStepReconstructed, reassociatedMftTracks, ft0, ft0as, multiplicity, collision.posZ(), true, false, isFT0A, centralityWeight);
  //     }
  //   }
  // }
  // PROCESS_SWITCH(HfTaskFlow, processSameMftFt0aChChReassociated, "DATA : Process same-event correlations for MFT-FT0-A h-h case reassociated", false);

  void processSameMftFt0aChChReassociated3d(FilteredCollisionsWSelMult::iterator const& collision,
                                            soa::SmallGroups<aod::BestCollisionsFwd3d> const& reassociatedMftTracks,
                                            FilteredMftTracks const&,
                                            aod::FT0s const& ft0as,
                                            FilteredTracksWDcaSel const& tracks,
                                            aod::BCsWithTimestamps const&)
  {
    if (!(isAcceptedCollision(collision, true))) {
      return;
    }

    auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
    loadEfficiencyCorrection(bc.timestamp());

    if (collision.has_foundFT0()) {

      loadGain(bc);
      const auto& ft0 = collision.foundFT0();
      float multiplicity = 0.f;
      float centrality = -1.f;
      float centralityWeight = 1.f;

      if (!isAcceptedEventActivity(collision, tracks, multiplicity, centrality, centralityWeight)) {
        return;
      }

      if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
        sameEvent->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
        fillCorrelationsFITReassociatedMftTracks<FilteredMftTracks>(sameEvent, CorrelationContainer::CFStep::kCFStepReconstructed, reassociatedMftTracks, ft0, ft0as, multiplicity, collision.posZ(), true, false, isFT0A, centralityWeight);
      } else {
        sameEventMftFt0a->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
        fillCorrelationsFITReassociatedMftTracks<FilteredMftTracks>(sameEventMftFt0a, CorrelationContainer::CFStep::kCFStepReconstructed, reassociatedMftTracks, ft0, ft0as, multiplicity, collision.posZ(), true, false, isFT0A, centralityWeight);
      }
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processSameMftFt0aChChReassociated3d, "DATA : Process same-event correlations for MFT-FT0-A h-h case reassociated 3d", false);

  void processSameMftFt0aChChNonAmbiguous(FilteredCollisionsWSelMult::iterator const& collision,
                                          soa::SmallGroups<aod::BestCollisionsFwd> const& reassociatedMftTracks,
                                          FilteredMftTracks const&,
                                          aod::FT0s const& ft0as,
                                          FilteredTracksWDcaSel const& tracks,
                                          aod::BCsWithTimestamps const&)
  {
    if (!(isAcceptedCollision(collision, true))) {
      return;
    }

    auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
    loadEfficiencyCorrection(bc.timestamp());

    if (collision.has_foundFT0()) {
      loadGain(bc);
      const auto& ft0 = collision.foundFT0();
      float multiplicity = 0.f;
      float centrality = -1.f;
      float centralityWeight = 1.f;

      if (!isAcceptedEventActivity(collision, tracks, multiplicity, centrality, centralityWeight)) {
        return;
      }

      if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
        sameEvent->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
        fillCorrelationsFITReassociatedMftTracks<FilteredMftTracks>(sameEvent, CorrelationContainer::CFStep::kCFStepReconstructed, reassociatedMftTracks, ft0, ft0as, multiplicity, collision.posZ(), true, true, isFT0A, centralityWeight);
      } else {
        sameEventMftFt0a->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
        fillCorrelationsFITReassociatedMftTracks<FilteredMftTracks>(sameEventMftFt0a, CorrelationContainer::CFStep::kCFStepReconstructed, reassociatedMftTracks, ft0, ft0as, multiplicity, collision.posZ(), true, true, isFT0A, centralityWeight);
      }
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processSameMftFt0aChChNonAmbiguous, "DATA : Process same-event correlations for MFT-FT0-A h-h case non ambiguous", false);

  // =====================================
  //    DATA : process same event correlations: TPC-FT0C Ch. Part. - Ch. Part
  // =====================================

  void processSameTpcFt0cChCh(FilteredCollisionsWSelMult::iterator const& collision,
                              FilteredTracksWDcaSel const& tracks,
                              aod::FT0s const& ft0cs,
                              aod::BCsWithTimestamps const&)
  {
    if (!(isAcceptedCollision(collision, true))) {
      return;
    }

    auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
    loadEfficiencyCorrection(bc.timestamp());

    if (collision.has_foundFT0()) {
      loadGain(bc);
      const auto& ft0 = collision.foundFT0();
      if (!configTask.removeQAForSystematics) {
        registry.fill(HIST("Data/hNTracks"), tracks.size());
      }
      float multiplicity = 0.f;
      float centrality = -1.f;
      float centralityWeight = 1.f;

      if (!isAcceptedEventActivity(collision, tracks, multiplicity, centrality, centralityWeight)) {
        return;
      }

      sameEvent->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
      fillCorrelationsFIT(sameEvent, CorrelationContainer::CFStep::kCFStepReconstructed, tracks, ft0, ft0cs, multiplicity, collision.posZ(), true, isFT0C, centralityWeight);
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processSameTpcFt0cChCh, "DATA : Process same-event correlations for TPC-FT0C h-h case", false);

  // =====================================
  //    DATA : process same event correlations: TPC-FT0C D0 - Ch. Part
  // =====================================

  void processSameTpcFt0cD0Ch(FilteredCollisionsWSelMult::iterator const& collision,
                              HfCandidatesSelD0 const& candidates,
                              aod::FT0s const& ft0cs,
                              FilteredTracksWDcaSel const& tracks,
                              aod::BCsWithTimestamps const&)
  {
    if (!(isAcceptedCollision(collision, true))) {
      return;
    }

    auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
    loadEfficiencyCorrection(bc.timestamp());

    if (collision.has_foundFT0()) {
      loadGain(bc);
      const auto& ft0 = collision.foundFT0();
      float multiplicity = 0.f;
      float centrality = -1.f;
      float centralityWeight = 1.f;

      if (!isAcceptedEventActivity(collision, tracks, multiplicity, centrality, centralityWeight)) {
        return;
      }

      sameEventHf->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
      fillCorrelationsFIT(sameEventHf, CorrelationContainer::CFStep::kCFStepReconstructed, candidates, ft0, ft0cs, multiplicity, collision.posZ(), true, isFT0C, centralityWeight);
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processSameTpcFt0cD0Ch, "DATA : Process same-event correlations for TPC-FT0C D0-h case", false);

  // =====================================
  //    DATA : process same event correlations: TPC-FT0C D0 - Ch. Part
  // =====================================

  void processSameTpcFt0cLcCh(FilteredCollisionsWSelMult::iterator const& collision,
                              HfCandidatesSelLc const& candidates,
                              aod::FT0s const& ft0cs,
                              FilteredTracksWDcaSel const& tracks,
                              aod::BCsWithTimestamps const&)
  {
    if (!(isAcceptedCollision(collision, true))) {
      return;
    }

    auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
    loadEfficiencyCorrection(bc.timestamp());

    if (collision.has_foundFT0()) {
      loadGain(bc);
      const auto& ft0 = collision.foundFT0();
      float multiplicity = 0.f;
      float centrality = -1.f;
      float centralityWeight = 1.f;

      if (!isAcceptedEventActivity(collision, tracks, multiplicity, centrality, centralityWeight)) {
        return;
      }

      sameEventHf->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
      fillCorrelationsFIT(sameEventHf, CorrelationContainer::CFStep::kCFStepReconstructed, candidates, ft0, ft0cs, multiplicity, collision.posZ(), true, isFT0C, centralityWeight);
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processSameTpcFt0cLcCh, "DATA : Process same-event correlations for TPC-FT0C Lc-h case", false);

  // =====================================
  //    DATA : process same event correlations: FT0A-FT0C Ch. Part. - Ch. Part
  // =====================================

  void processSameFt0aFt0cChCh(FilteredCollisionsWSelMult::iterator const& collision,
                               aod::FT0s const&,
                               FilteredTracksWDcaSel const& tracks,
                               aod::BCsWithTimestamps const&)
  {
    if (!(isAcceptedCollision(collision, true))) {
      return;
    }

    auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
    loadEfficiencyCorrection(bc.timestamp());

    if (collision.has_foundFT0()) {
      loadGain(bc);
      const auto& ft0 = collision.foundFT0();
      float multiplicity = 0.f;
      float centrality = -1.f;
      float centralityWeight = 1.f;

      if (!isAcceptedEventActivity(collision, tracks, multiplicity, centrality, centralityWeight)) {
        return;
      }

      sameEvent->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
      fillCorrelationsFt0aFt0c(sameEvent, CorrelationContainer::CFStep::kCFStepReconstructed, ft0, ft0, multiplicity, collision.posZ(), true, centralityWeight);
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processSameFt0aFt0cChCh, "DATA : Process same-event correlations for FT0A-FT0C h-h case", false);

  // ===================================================================================================================================================================================================================================================================
  // MONTE-CARLO
  // ===================================================================================================================================================================================================================================================================

  void processSameTpcMftChChReassociated3dMcReconstructed(FilteredCollisionsWSelMultMcLabels::iterator const& collision,
                                                          soa::SmallGroups<soa::Join<aod::BestCollisionsFwd3d, aod::McMFTTrackLabels, aod::MFTTrkCompColls>> const& reassociatedMftTracks,
                                                          FilteredTracksWDcaSel const& tracks,
                                                          FilteredMftTracksWCollsMcLabels const& mftTracks,
                                                          aod::McCollisions const& /*mcCollisions*/,
                                                          aod::McParticles const& /*particles*/,
                                                          aod::BCsWithTimestamps const&)
  {
    if (!(isAcceptedCollision(collision, true))) {
      return;
    }

    if (!configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/hNTracks"), tracks.size());
      registry.fill(HIST("Data/Mft/hNMftTracks"), mftTracks.size());
      registry.fill(HIST("Data/Mft/hNBestCollisionFwd"), reassociatedMftTracks.size());
    }

    auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
    loadEfficiencyCorrection(bc.timestamp());
    float multiplicity = 0.f;
    float centrality = -1.f;
    float centralityWeight = 1.f;

    if (!isAcceptedEventActivity(collision, tracks, multiplicity, centrality, centralityWeight)) {
      return;
    }

    auto uncorrectedMultiplicity = multiplicity;

    if (configCollision.useMultiplicityFromTracksCorrected) {
      multiplicity = getCorrectedMultiplicity(tracks);
    }

    if (!configTask.removeQAForSystematics) {
      registry.fill(HIST("Data/hMultiplicity_uncorrected_vs_corrected"), uncorrectedMultiplicity, multiplicity);
    }

    if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
      sameEvent->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
      fillCorrelationsReassociatedMftTracks<FilteredMftTracksWCollsMcLabels>(sameEvent, CorrelationContainer::CFStep::kCFStepReconstructed, tracks, reassociatedMftTracks, multiplicity, collision.posZ(), true, false, centralityWeight);
    } else {
      sameEventTpcMft->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
      fillCorrelationsReassociatedMftTracks<FilteredMftTracksWCollsMcLabels>(sameEventTpcMft, CorrelationContainer::CFStep::kCFStepReconstructed, tracks, reassociatedMftTracks, multiplicity, collision.posZ(), true, false, centralityWeight);
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processSameTpcMftChChReassociated3dMcReconstructed, "Mc Rec : Process same-event correlations for TPC-MFT h-h case 3d reassociated", false);

  void processSameMftFt0aChChReassociated3dMcReconstructed(FilteredCollisionsWSelMultMcLabels::iterator const& collision,
                                                           soa::SmallGroups<soa::Join<aod::BestCollisionsFwd3d, aod::McMFTTrackLabels, aod::MFTTrkCompColls>> const& reassociatedMftTracks,
                                                           FilteredTracksWDcaSel const& tracks,
                                                           FilteredMftTracksWCollsMcLabels const& /*mftTracks*/,
                                                           aod::McCollisions const& /*mcCollisions*/,
                                                           aod::McParticles const& /*particles*/,
                                                           aod::FT0s const& ft0as,
                                                           aod::BCsWithTimestamps const&)
  {
    if (!(isAcceptedCollision(collision, true))) {
      return;
    }

    auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
    loadEfficiencyCorrection(bc.timestamp());

    if (collision.has_foundFT0()) {

      loadGain(bc);
      const auto& ft0 = collision.foundFT0();
      float multiplicity = 0.f;
      float centrality = -1.f;
      float centralityWeight = 1.f;

      if (!isAcceptedEventActivity(collision, tracks, multiplicity, centrality, centralityWeight)) {
        return;
      }

      if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
        sameEvent->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
        fillCorrelationsFITReassociatedMftTracks<FilteredMftTracksWCollsMcLabels>(sameEvent, CorrelationContainer::CFStep::kCFStepReconstructed, reassociatedMftTracks, ft0, ft0as, multiplicity, collision.posZ(), true, false, isFT0A, centralityWeight);
      } else {
        sameEventMftFt0a->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
        fillCorrelationsFITReassociatedMftTracks<FilteredMftTracksWCollsMcLabels>(sameEventMftFt0a, CorrelationContainer::CFStep::kCFStepReconstructed, reassociatedMftTracks, ft0, ft0as, multiplicity, collision.posZ(), true, false, isFT0A, centralityWeight);
      }
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processSameMftFt0aChChReassociated3dMcReconstructed, "MC Rec : Process same-event correlations for MFT-FT0-A h-h case reassociated 3d", false);

  void processSameMcGen(FilteredMcCollisionsWMultWCollsExtra::iterator const& mcCollision,
                        FilteredMcParticles const& mcParticles,
                        SmallGroupMcCollisions const& collisions)
  {

    if (mcParticles.size() == 0) { // guard against empty filtered batch
      return;
    }
    if (collisions.size() == 0) {
      return;
    }

    float multiplicity = 0.f;
    if (configCollision.useMultiplicityFromTracks) {
      for (const auto& track : mcParticles) {
        if (std::abs(track.eta()) < configCentral.etaCentralTrackMax && track.pt() >= configCentral.ptCentralTrackMin && track.pt() <= configCentral.ptCentralTrackMax) {
          multiplicity += 1;
        }
      }
      registry.fill(HIST("MC/hMultiplicityTracksSize"), multiplicity);
    } else {
      multiplicity = mcCollision.multMCFT0C();
      registry.fill(HIST("MC/hMultiplicity_multMCFT0C"), multiplicity);
    }

    float centrality = 999.f;
    centrality = getCentralityEstimator<Mc>(mcCollision, true);

    if (configCollision.useCentrality) {
      if (centrality < configCollision.minCentrality || centrality >= configCollision.maxCentrality) {
        return;
      }
    }
    if (!configCollision.useCentrality) {
      if ((multiplicity < configCollision.minMultiplicity) || (multiplicity >= configCollision.maxMultiplicity)) {
        return;
      }
    }

    registry.fill(HIST("MC/hCentralityUsed"), centrality);
    registry.fill(HIST("MC/hMultiplicityUsed"), multiplicity);

    sameEvent->fillEvent(multiplicity, CorrelationContainer::kCFStepAll);
    fillCorrelationsMonteCarlo(sameEvent, CorrelationContainer::CFStep::kCFStepAll, mcParticles, mcParticles, multiplicity, mcCollision.posZ(), true);
  }
  PROCESS_SWITCH(HfTaskFlow, processSameMcGen, "MC Gen : Process same-event correlations", false);

  // ===================================================================================================================================================================================================================================================================
  // ===================================================================================================================================================================================================================================================================
  //    MIXED EVENT PROCESS FUNCTIONS
  // ===================================================================================================================================================================================================================================================================
  // ===================================================================================================================================================================================================================================================================

  // ===================================================================================================================================================================================================================================================================
  //    DATA
  // ===================================================================================================================================================================================================================================================================

  // =====================================
  //    DATA : process mixed event correlations:TPC-TPC h-h case
  // =====================================

  void processMixedTpcTpcChCh(FilteredCollisionsWSelMult const& collisions,
                              FilteredTracksWDcaSel const& tracks,
                              aod::BCsWithTimestamps const& bcs)
  {
    mixCollisions(collisions, CorrelationContainer::CFStep::kCFStepReconstructed, tracks, tracks, mixedEvent, bcs);
  }
  PROCESS_SWITCH(HfTaskFlow, processMixedTpcTpcChCh, "DATA : Process mixed-event correlations for TPC-TPC h-h case", false);

  // =====================================
  //    DATA : process mixed event correlations: MFT-MFT ch-ch case
  // =====================================

  void processMixedMftMftChChReassociated3d(FilteredCollisionsWSelMult const& collisions,
                                            FilteredTracksWDcaSel const& tracks,
                                            FilteredMftTracks const& /*mftTracks*/,
                                            soa::SmallGroups<aod::BestCollisionsFwd3d> const& reassociated3dMftTracks,
                                            aod::BCsWithTimestamps const& bcs)
  {
    if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
      mixCollisionsFIT(collisions, CorrelationContainer::kCFStepReconstructed, tracks, reassociated3dMftTracks, reassociated3dMftTracks, perColMftTracks, mixedEvent, isFT0A, bcs);
    } else {
      mixCollisionsFIT(collisions, CorrelationContainer::kCFStepReconstructed, tracks, reassociated3dMftTracks, reassociated3dMftTracks, perColMftTracks, mixedEventMftMft, isFT0A, bcs);
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processMixedMftMftChChReassociated3d, "DATA : Process mixed-event correlations for MFT-MFT h-h case", false);

  // =====================================
  //    DATA : process mixed event correlations: TPC-TPC HF-h case for D0
  // =====================================

  // void processMixedTpcTpcD0Ch(FilteredCollisionsWSelMult const& collisions,
  //                             FilteredTracksWDcaSel const& tracks,
  //                             HfCandidatesSelD0 const& candidates,
  //                             aod::BCsWithTimestamps const& bcs)
  // {
  //   mixCollisions(collisions, CorrelationContainer::kCFStepReconstructed, candidates, tracks, mixedEventHf, bcs);
  // }
  // PROCESS_SWITCH(HfTaskFlow, processMixedTpcTpcD0Ch, "DATA : Process mixed-event correlations for TPC-TPC D0-h case", false);

  // =====================================
  //    DATA : process mixed event correlations: TPC-TPC HF-h case for Lc
  // =====================================

  // void processMixedTpcTpcLcCh(FilteredCollisionsWSelMult const& collisions,
  //                             FilteredTracksWDcaSel const& tracks,
  //                             HfCandidatesSelLc const& candidates,
  //                             aod::BCsWithTimestamps const& bcs)
  // {
  //   mixCollisions(collisions, CorrelationContainer::kCFStepReconstructed, candidates, tracks, mixedEventHf, bcs);
  // }
  // PROCESS_SWITCH(HfTaskFlow, processMixedTpcTpcLcCh, "DATA : Process mixed-event correlations for TPC-TPC Lc-h case", false);

  // =====================================
  //    DATA : process mixed event correlations: TPC-MFT h-h case
  // =====================================

  void processMixedTpcMftChCh(FilteredCollisionsWSelMult const& collisions,
                              FilteredTracksWDcaSel const& tracks,
                              FilteredMftTracks const& mftTracks,
                              aod::BCsWithTimestamps const& bcs)
  {
    if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
      mixCollisions(collisions, CorrelationContainer::kCFStepReconstructed, tracks, mftTracks, mixedEvent, bcs);
    } else {
      mixCollisions(collisions, CorrelationContainer::kCFStepReconstructed, tracks, mftTracks, mixedEventTpcMft, bcs);
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processMixedTpcMftChCh, "DATA : Process mixed-event correlations for TPC-MFT h-h case", false);

  void processMixedTpcMftChChBis(FilteredCollisionsWSelMult const& collisions,
                                 FilteredTracksWDcaSel const& tracks,
                                 FilteredMftTracks const& mftTracks,
                                 aod::BCsWithTimestamps const& bcs)
  {
    if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
      mixCollisionsBis(collisions, CorrelationContainer::kCFStepReconstructed, tracks, mftTracks, perColTracks, perColMftTracks, mixedEvent, bcs);
    } else {
      mixCollisionsBis(collisions, CorrelationContainer::kCFStepReconstructed, tracks, mftTracks, perColTracks, perColMftTracks, mixedEventTpcMft, bcs);
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processMixedTpcMftChChBis, "DATA : Process mixed-event correlations for TPC-MFT h-h case", false);

  // void processMixedTpcMftChChReassociated2d(FilteredCollisionsWSelMult const& collisions,
  //                                           FilteredTracksWDcaSel const& tracks,
  //                                           FilteredMftTracks const& /*mftTracks*/,
  //                                           soa::SmallGroups<aod::BestCollisionsFwd> const& reassociated2dMftTracks,
  //                                           aod::BCsWithTimestamps const& bcs)
  // {
  //   if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
  //     mixCollisionsReassociatedMftTracks<FilteredMftTracks>(collisions, CorrelationContainer::kCFStepReconstructed, tracks, tracks, reassociated2dMftTracks, perColTracks, perColReassociated2dTracks, mixedEvent, false, bcs);
  //   } else {
  //     mixCollisionsReassociatedMftTracks<FilteredMftTracks>(collisions, CorrelationContainer::kCFStepReconstructed, tracks, tracks, reassociated2dMftTracks, perColTracks, perColReassociated2dTracks, mixedEventTpcMft, false, bcs);
  //   }
  // }
  // PROCESS_SWITCH(HfTaskFlow, processMixedTpcMftChChReassociated2d, "DATA : Process mixed-event correlations for TPC-MFT h-h case", false);

  void processMixedTpcMftChChReassociated3d(FilteredCollisionsWSelMult const& collisions,
                                            FilteredTracksWDcaSel const& tracks,
                                            FilteredMftTracks const& /*mftTracks*/,
                                            soa::SmallGroups<aod::BestCollisionsFwd3d> const& reassociated3dMftTracks,
                                            aod::BCsWithTimestamps const& bcs)
  {
    if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
      mixCollisionsReassociatedMftTracks<FilteredMftTracks>(collisions, CorrelationContainer::kCFStepReconstructed, tracks, tracks, reassociated3dMftTracks, perColTracks, perColReassociated3dTracks, mixedEvent, false, bcs);
    } else {
      mixCollisionsReassociatedMftTracks<FilteredMftTracks>(collisions, CorrelationContainer::kCFStepReconstructed, tracks, tracks, reassociated3dMftTracks, perColTracks, perColReassociated3dTracks, mixedEventTpcMft, false, bcs);
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processMixedTpcMftChChReassociated3d, "DATA : Process mixed-event correlations for TPC-MFT h-h case", false);

  void processMixedTpcMftChChNonAmbiguous(FilteredCollisionsWSelMult const& collisions,
                                          FilteredTracksWDcaSel const& tracks,
                                          FilteredMftTracks const& /*mftTracks*/,
                                          soa::SmallGroups<aod::BestCollisionsFwd> const& reassociated2dMftTracks,
                                          aod::BCsWithTimestamps const& bcs)
  {
    if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
      mixCollisionsReassociatedMftTracks<FilteredMftTracks>(collisions, CorrelationContainer::kCFStepReconstructed, tracks, tracks, reassociated2dMftTracks, perColTracks, perColReassociated2dTracks, mixedEvent, true, bcs);
    } else {
      mixCollisionsReassociatedMftTracks<FilteredMftTracks>(collisions, CorrelationContainer::kCFStepReconstructed, tracks, tracks, reassociated2dMftTracks, perColTracks, perColReassociated2dTracks, mixedEventTpcMft, true, bcs);
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processMixedTpcMftChChNonAmbiguous, "DATA : Process mixed-event correlations for TPC-MFT h-h case", false);

  // =====================================
  //    DATA : process mixed event correlations: TPC-MFT HF-h case for D0
  // =====================================

  void processMixedTpcMftD0Ch(FilteredCollisionsWSelMult const& collisions,
                              HfCandidatesSelD0 const& candidates,
                              FilteredMftTracks const& mftTracks,
                              FilteredTracksWDcaSel const& /*tracks*/,
                              aod::BCsWithTimestamps const& bcs)
  {
    mixCollisions(collisions, CorrelationContainer::kCFStepReconstructed, candidates, mftTracks, mixedEventHf, bcs);
  }
  PROCESS_SWITCH(HfTaskFlow, processMixedTpcMftD0Ch, "DATA : Process mixed-event correlations for TPC-MFT D0-h case", false);

  // =====================================
  //    DATA : process mixed event correlations: TPC-MFT HF-h case
  // =====================================

  void processMixedTpcMftLcCh(FilteredCollisionsWSelMult const& collisions,
                              HfCandidatesSelLc const& candidates,
                              FilteredMftTracks const& mftTracks,
                              aod::BCsWithTimestamps const& bcs)
  {
    mixCollisions(collisions, CorrelationContainer::kCFStepReconstructed, candidates, mftTracks, mixedEventHf, bcs);
  }
  PROCESS_SWITCH(HfTaskFlow, processMixedTpcMftLcCh, "DATA : Process mixed-event correlations for TPC-MFT Lc-h case", false);

  // =====================================
  //    DATA : process mixed event correlations: TPC-FV0-A ch part. - ch. part. case
  // =====================================

  // void processMixedTpcFv0aChCh(FilteredCollisionsWSelMult const& collisions,
  //                              FilteredTracksWDcaSel const& tracks,
  //                              aod::FV0As const& fv0as)
  // {
  //   mixCollisionsFIT(collisions, CorrelationContainer::kCFStepReconstructed, tracks, fv0as, perColTracks, mixedEvent, isFV0A);
  // }
  // PROCESS_SWITCH(HfTaskFlow, processMixedTpcFv0aChCh, "DATA : Process mixed-event correlations for TPC-FV0-A h-h case", false);

  // =====================================
  //    DATA : process mixed event correlations: TPC-FV0-A D0 - ch. part. case
  // =====================================

  // void processMixedTpcFv0aD0Ch(FilteredCollisionsWSelMult const& collisions,
  //                              HfCandidatesSelD0 const& candidates,
  //                              aod::FV0As const& fv0as)
  // {
  //   mixCollisionsFIT(collisions, CorrelationContainer::kCFStepReconstructed, candidates, fv0as, perColD0s, mixedEventHf, isFV0A);
  // }
  // PROCESS_SWITCH(HfTaskFlow, processMixedTpcFv0aD0Ch, "DATA : Process mixed-event correlations for TPC-FV0-A D0-h case", false);

  // =====================================
  //    DATA : process mixed event correlations: TPC-FV0-A Lc - ch. part. case
  // =====================================

  // void processMixedTpcFv0aLcCh(FilteredCollisionsWSelMult const& collisions,
  //                              HfCandidatesSelLc const& candidates,
  //                              aod::FV0As const& fv0as)
  // {
  //   mixCollisionsFIT(collisions, CorrelationContainer::kCFStepReconstructed, candidates, fv0as, perColLcs, mixedEventHf, isFV0A);
  // }
  // PROCESS_SWITCH(HfTaskFlow, processMixedTpcFv0aLcCh, "DATA : Process mixed-event correlations for TPC-FV0-A Lc-h case", false);

  // =====================================
  //    DATA : process mixed event correlations: TPC-FV0-A ch part. - ch. part. case
  // =====================================

  // void processMixedMftFv0aChCh(FilteredCollisionsWSelMult const& collisions,
  //                              FilteredMftTracks const& mftTracks,
  //                              aod::FV0As const& fv0as)
  // {
  //   mixCollisionsFIT(collisions, CorrelationContainer::kCFStepReconstructed, mftTracks, fv0as, perColMftTracks, mixedEvent, isFV0A);
  // }
  // PROCESS_SWITCH(HfTaskFlow, processMixedMftFv0aChCh, "DATA : Process mixed-event correlations for Mft-FV0-A h-h case", false);

  // =====================================
  //    DATA : process mixed event correlations: TPC-FT0-A ch part. - ch. part. case
  // =====================================

  void processMixedTpcFt0aChCh(FilteredCollisionsWSelMult const& collisions,
                               FilteredTracksWDcaSel const& tracks,
                               aod::FT0s const& ft0s,
                               aod::BCsWithTimestamps const& bcs)
  {
    if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
      mixCollisionsFIT(collisions, CorrelationContainer::kCFStepReconstructed, tracks, tracks, ft0s, perColTracks, mixedEvent, isFT0A, bcs);
    } else {
      mixCollisionsFIT(collisions, CorrelationContainer::kCFStepReconstructed, tracks, tracks, ft0s, perColTracks, mixedEventTpcFt0a, isFT0A, bcs);
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processMixedTpcFt0aChCh, "DATA : Process mixed-event correlations for TPC-FT0-A h-h case", false);

  // =====================================
  //    DATA : process mixed event correlations: TPC-FT0-A D0 - ch. part. case
  // =====================================

  void processMixedTpcFt0aD0Ch(FilteredCollisionsWSelMult const& collisions,
                               HfCandidatesSelD0 const& candidates,
                               FilteredTracksWDcaSel const& tracks,
                               aod::FT0s const& ft0s,
                               aod::BCsWithTimestamps const& bcs)
  {
    mixCollisionsFIT(collisions, CorrelationContainer::kCFStepReconstructed, tracks, candidates, ft0s, perColD0s, mixedEventHf, isFT0A, bcs);
  }
  PROCESS_SWITCH(HfTaskFlow, processMixedTpcFt0aD0Ch, "DATA : Process mixed-event correlations for TPC-FT0-A D0-h case", false);

  // =====================================
  //    DATA : process mixed event correlations: TPC-FT0-A Lc - ch. part. case
  // =====================================

  void processMixedTpcFt0aLcCh(FilteredCollisionsWSelMult const& collisions,
                               HfCandidatesSelLc const& candidates,
                               FilteredTracksWDcaSel const& tracks,
                               aod::FT0s const& ft0s,
                               aod::BCsWithTimestamps const& bcs)
  {
    mixCollisionsFIT(collisions, CorrelationContainer::kCFStepReconstructed, tracks, candidates, ft0s, perColLcs, mixedEventHf, isFT0A, bcs);
  }
  PROCESS_SWITCH(HfTaskFlow, processMixedTpcFt0aLcCh, "DATA : Process mixed-event correlations for TPC-FT0-A Lc-h case", false);

  // =====================================
  //    DATA : process mixed event correlations: TPC-FT0-A ch part. - ch. part. case
  // =====================================

  void processMixedMftFt0aChCh(FilteredCollisionsWSelMult const& collisions,
                               FilteredMftTracks const& mftTracks,
                               FilteredTracksWDcaSel const& tracks,
                               aod::FT0s const& ft0s,
                               aod::BCsWithTimestamps const& bcs)
  {
    if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
      mixCollisionsFIT(collisions, CorrelationContainer::kCFStepReconstructed, tracks, mftTracks, ft0s, perColMftTracks, mixedEvent, isFT0A, bcs);
    } else {
      mixCollisionsFIT(collisions, CorrelationContainer::kCFStepReconstructed, tracks, mftTracks, ft0s, perColMftTracks, mixedEventMftFt0a, isFT0A, bcs);
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processMixedMftFt0aChCh, "DATA : Process mixed-event correlations for MFT-FT0-A h-h case", false);

  // void processMixedMftFt0aChChReassociated2d(FilteredCollisionsWSelMult const& collisions,
  //                                            FilteredMftTracks const& /*mftTracks*/,
  //                                            FilteredTracksWDcaSel const& tracksTpc,
  //                                            soa::SmallGroups<aod::BestCollisionsFwd> const& reassociated2dMftTracks,
  //                                            aod::FT0s const& ft0s,
  //                                            aod::BCsWithTimestamps const& bcs)
  // {
  //   if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
  //     mixCollisionsReassociatedMftTracks<FilteredMftTracks>(collisions, CorrelationContainer::kCFStepReconstructed, tracksTpc, reassociated2dMftTracks, ft0s, perColReassociated2dTracks, perColReassociated2dTracks, mixedEvent, false, bcs);
  //   } else {
  //     mixCollisionsReassociatedMftTracks<FilteredMftTracks>(collisions, CorrelationContainer::kCFStepReconstructed, tracksTpc, reassociated2dMftTracks, ft0s, perColReassociated2dTracks, perColReassociated2dTracks, mixedEventMftFt0a, false, bcs);
  //   }
  // }
  // PROCESS_SWITCH(HfTaskFlow, processMixedMftFt0aChChReassociated2d, "DATA : Process mixed-event correlations for MFT-FT0-A h-h case", false);

  void processMixedMftFt0aChChReassociated3d(FilteredCollisionsWSelMult const& collisions,
                                             FilteredMftTracks const& /*mftTracks*/,
                                             FilteredTracksWDcaSel const& tracksTpc,
                                             soa::SmallGroups<aod::BestCollisionsFwd3d> const& reassociated3dMftTracks,
                                             aod::FT0s const& ft0s,
                                             aod::BCsWithTimestamps const& bcs)
  {
    if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
      mixCollisionsReassociatedMftTracks<FilteredMftTracks>(collisions, CorrelationContainer::kCFStepReconstructed, tracksTpc, reassociated3dMftTracks, ft0s, perColReassociated3dTracks, perColReassociated3dTracks, mixedEvent, false, bcs);
    } else {
      mixCollisionsReassociatedMftTracks<FilteredMftTracks>(collisions, CorrelationContainer::kCFStepReconstructed, tracksTpc, reassociated3dMftTracks, ft0s, perColReassociated3dTracks, perColReassociated3dTracks, mixedEventMftFt0a, false, bcs);
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processMixedMftFt0aChChReassociated3d, "DATA : Process mixed-event correlations for MFT-FT0-A h-h case", false);

  void processMixedMftFt0aChChNonAmbiguous(FilteredCollisionsWSelMult const& collisions,
                                           FilteredMftTracks const& /*mftTracks*/,
                                           FilteredTracksWDcaSel const& tracksTpc,
                                           soa::SmallGroups<aod::BestCollisionsFwd> const& reassociated2dMftTracks,
                                           aod::FT0s const& ft0s,
                                           aod::BCsWithTimestamps const& bcs)
  {
    if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
      mixCollisionsReassociatedMftTracks<FilteredMftTracks>(collisions, CorrelationContainer::kCFStepReconstructed, tracksTpc, reassociated2dMftTracks, ft0s, perColReassociated2dTracks, perColReassociated2dTracks, mixedEvent, true, bcs);
    } else {
      mixCollisionsReassociatedMftTracks<FilteredMftTracks>(collisions, CorrelationContainer::kCFStepReconstructed, tracksTpc, reassociated2dMftTracks, ft0s, perColReassociated2dTracks, perColReassociated2dTracks, mixedEventMftFt0a, true, bcs);
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processMixedMftFt0aChChNonAmbiguous, "DATA : Process mixed-event correlations for MFT-FT0-A h-h case", false);

  // =====================================
  //    DATA : process mixed event correlations: TPC-FT0C ch part. - ch. part. case
  // =====================================

  void processMixedTpcFt0cChCh(FilteredCollisionsWSelMult const& collisions,
                               FilteredTracksWDcaSel const& tracks,
                               aod::FT0s const& ft0s,
                               aod::BCsWithTimestamps const& bcs)
  {
    mixCollisionsFIT(collisions, CorrelationContainer::kCFStepReconstructed, tracks, tracks, ft0s, perColTracks, mixedEvent, isFT0C, bcs);
  }
  PROCESS_SWITCH(HfTaskFlow, processMixedTpcFt0cChCh, "DATA : Process mixed-event correlations for TPC-FT0C h-h case", false);

  // =====================================
  //    DATA : process mixed event correlations: TPC-FT0C D0 - ch. part. case
  // =====================================

  void processMixedTpcFt0cD0Ch(FilteredCollisionsWSelMult const& collisions,
                               HfCandidatesSelD0 const& candidates,
                               FilteredTracksWDcaSel const& tracks,
                               aod::FT0s const& ft0s,
                               aod::BCsWithTimestamps const& bcs)
  {
    mixCollisionsFIT(collisions, CorrelationContainer::kCFStepReconstructed, tracks, candidates, ft0s, perColD0s, mixedEventHf, isFT0C, bcs);
  }
  PROCESS_SWITCH(HfTaskFlow, processMixedTpcFt0cD0Ch, "DATA : Process mixed-event correlations for TPC-FT0C D0-h case", false);

  // =====================================
  //    DATA : process mixed event correlations: TPC-FT0C Lc - ch. part. case
  // =====================================

  void processMixedTpcFt0cLcCh(FilteredCollisionsWSelMult const& collisions,
                               HfCandidatesSelLc const& candidates,
                               FilteredTracksWDcaSel const& tracks,
                               aod::FT0s const& ft0s,
                               aod::BCsWithTimestamps const& bcs)
  {
    mixCollisionsFIT(collisions, CorrelationContainer::kCFStepReconstructed, tracks, candidates, ft0s, perColLcs, mixedEventHf, isFT0C, bcs);
  }
  PROCESS_SWITCH(HfTaskFlow, processMixedTpcFt0cLcCh, "DATA : Process mixed-event correlations for TPC-FT0C Lc-h case", false);

  // =====================================
  //    DATA : process mixed event correlations: FT0A-FT0C ch part. - ch. part. case
  // =====================================

  void processMixedFt0aFt0cChCh(FilteredCollisionsWSelMult const& collisions,
                                FilteredTracksWDcaSel const& tracksTpc,
                                aod::FT0s const& ft0s,
                                aod::BCsWithTimestamps const& bcs)
  {
    mixCollisionsFt0aFt0c(collisions, CorrelationContainer::kCFStepReconstructed, tracksTpc, ft0s, ft0s, mixedEvent, bcs);
  }
  PROCESS_SWITCH(HfTaskFlow, processMixedFt0aFt0cChCh, "DATA : Process mixed-event correlations for FT0A-FT0C h-h case", false);

  // ===================================================================================================================================================================================================================================================================
  // MONTE-CARLO
  // ===================================================================================================================================================================================================================================================================

  void processMixedTpcMftChChReassociated3dMcReconstructed(FilteredCollisionsWSelMultMcLabels const& collisions,
                                                           FilteredTracksWDcaSel const& tracks,
                                                           FilteredMftTracksWCollsMcLabels const& /*mftTracks*/,
                                                           soa::SmallGroups<soa::Join<aod::BestCollisionsFwd3d, aod::McMFTTrackLabels, aod::MFTTrkCompColls>> const& reassociated3dMftTracks,
                                                           aod::BCsWithTimestamps const& bcs)
  {
    if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
      mixCollisionsReassociatedMftTracks<FilteredMftTracksWCollsMcLabels>(collisions, CorrelationContainer::kCFStepReconstructed, tracks, tracks, reassociated3dMftTracks, perColTracks, perColReassociated3dTracks, mixedEvent, false, bcs);
    } else {
      mixCollisionsReassociatedMftTracks<FilteredMftTracksWCollsMcLabels>(collisions, CorrelationContainer::kCFStepReconstructed, tracks, tracks, reassociated3dMftTracks, perColTracks, perColReassociated3dTracks, mixedEventTpcMft, false, bcs);
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processMixedTpcMftChChReassociated3dMcReconstructed, "MC Rec : Process mixed-event correlations for TPC-MFT h-h case", false);

  void processMixedMftFt0aChChReassociated3dMcReconstructed(FilteredCollisionsWSelMultMcLabels const& collisions,
                                                            FilteredMftTracksWCollsMcLabels const& /*mftTracks*/,
                                                            FilteredTracksWDcaSel const& tracksTpc,
                                                            soa::SmallGroups<soa::Join<aod::BestCollisionsFwd3d, aod::McMFTTrackLabels, aod::MFTTrkCompColls>> const& reassociated3dMftTracks,
                                                            aod::FT0s const& ft0s,
                                                            aod::BCsWithTimestamps const& bcs)
  {
    if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
      mixCollisionsReassociatedMftTracks<FilteredMftTracksWCollsMcLabels>(collisions, CorrelationContainer::kCFStepReconstructed, tracksTpc, reassociated3dMftTracks, ft0s, perColReassociated3dTracks, perColReassociated3dTracks, mixedEvent, false, bcs);
    } else {
      mixCollisionsReassociatedMftTracks<FilteredMftTracksWCollsMcLabels>(collisions, CorrelationContainer::kCFStepReconstructed, tracksTpc, reassociated3dMftTracks, ft0s, perColReassociated3dTracks, perColReassociated3dTracks, mixedEventMftFt0a, false, bcs);
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processMixedMftFt0aChChReassociated3dMcReconstructed, "MC Rec : Process mixed-event correlations for MFT-FT0-A h-h case", false);

  void processMixedMcGen(FilteredMcCollisionsWMultWCollsExtra const& mcCollisions,
                         FilteredMcParticles const& mcParticles,
                         SmallGroupMcCollisions const& collisions)
  {

    auto getTracksSize = [&mcParticles, this](FilteredMcCollisionsWMultWCollsExtra::iterator const& mcCollision) {
      auto associatedTracks = mcParticles.sliceByCached(o2::aod::mcparticle::mcCollisionId, mcCollision.globalIndex(), this->cache);
      auto multiplicity = 0;
      if (configCollision.useMultiplicityFromTracks) {
        for (const auto& track : associatedTracks) {
          if (std::abs(track.eta()) < configCentral.etaCentralTrackMax && track.pt() >= configCentral.ptCentralTrackMin && track.pt() <= configCentral.ptCentralTrackMax) {
            multiplicity += 1;
          }
        }
      } else {
        multiplicity = mcCollision.multMCFT0C();
      }
      return multiplicity;
    };

    using MixedBinning = FlexibleBinningPolicy<std::tuple<decltype(getTracksSize)>, aod::mccollision::PosZ, decltype(getTracksSize)>;
    MixedBinning const binningOnVtxAndMult{{getTracksSize}, {configAxis.binsMixingVertex, configAxis.binsMixingMultiplicity}};

    auto tracksTuple = std::make_tuple(mcParticles, mcParticles);

    Pair<FilteredMcCollisionsWMultWCollsExtra, FilteredMcParticles, FilteredMcParticles, MixedBinning> pairs{binningOnVtxAndMult, configTask.nMixedEvents, -1, mcCollisions, tracksTuple, &cache}; // -1 is the number of the bin to skip

    for (auto it = pairs.begin(); it != pairs.end(); it++) {
      auto& [collision1, tracks1, collision2, tracks2] = *it;

      auto groupedCollisions1 = collisions.sliceBy(collisionPerMcCollision, collision1.globalIndex());
      auto groupedCollisions2 = collisions.sliceBy(collisionPerMcCollision, collision2.globalIndex());
      if (groupedCollisions1.size() == 0) {
        continue;
      }
      if (groupedCollisions2.size() == 0) {
        continue;
      }

      float multiplicityCollision1 = 0.f;
      float multiplicityCollision2 = 0.f;

      if (configCollision.useMultiplicityFromTracks) {
        // for (const auto& track : tracks1) {
        //   if (std::abs(track.eta()) < configCentral.etaCentralTrackMax && track.pt() >= configCentral.ptCentralTrackMin && track.pt() <= configCentral.ptCentralTrackMax) {
        //     multiplicityCollision1 += 1;
        //   }
        // }
        // for (const auto& track : tracks2) {
        //   if (std::abs(track.eta()) < configCentral.etaCentralTrackMax && track.pt() >= configCentral.ptCentralTrackMin && track.pt() <= configCentral.ptCentralTrackMax) {
        //     multiplicityCollision2 += 1;
        //   }
        // }
        multiplicityCollision1 = getTracksSize(collision1);
        multiplicityCollision2 = getTracksSize(collision2);
        registry.fill(HIST("MC/hMixedMultiplicityTracksSize_coll1"), multiplicityCollision1);
        registry.fill(HIST("MC/hMixedMultiplicityTracksSize_coll2"), multiplicityCollision2);
      } else {
        multiplicityCollision1 = collision1.multMCFT0C();
        multiplicityCollision2 = collision2.multMCFT0C();
        registry.fill(HIST("MC/hMixedMultiplicity_multMCFT0C_coll1"), multiplicityCollision1);
        registry.fill(HIST("MC/hMixedMultiplicity_multMCFT0C_coll2"), multiplicityCollision2);
      }

      float centralityCollision1 = 999.f;
      float centralityCollision2 = 999.f;
      centralityCollision1 = getCentralityEstimator<Mc>(collision1, false);
      centralityCollision2 = getCentralityEstimator<Mc>(collision2, false);
      registry.fill(HIST("MC/hMixedCentrality_coll1"), centralityCollision1);
      registry.fill(HIST("MC/hMixedCentrality_coll2"), centralityCollision2);

      if (configCollision.useCentrality) {
        if (centralityCollision1 < configCollision.minCentrality || centralityCollision1 >= configCollision.maxCentrality) {
          continue;
        }
        if (centralityCollision2 < configCollision.minCentrality || centralityCollision2 >= configCollision.maxCentrality) {
          continue;
        }
      }

      registry.fill(HIST("MC/hMixedCentralityUsed_coll1"), centralityCollision1);
      registry.fill(HIST("MC/hMixedCentralityUsed_coll2"), centralityCollision2);

      if (!configCollision.useCentrality) {
        if ((multiplicityCollision1 < configCollision.minMultiplicity || multiplicityCollision1 >= configCollision.maxMultiplicity)) {
          continue;
        }
        if ((multiplicityCollision2 < configCollision.minMultiplicity || multiplicityCollision2 >= configCollision.maxMultiplicity)) {
          continue;
        }
      }

      registry.fill(HIST("MC/hMixedMultiplicityUsed_coll1"), multiplicityCollision1);
      registry.fill(HIST("MC/hMixedMultiplicityUsed_coll2"), multiplicityCollision2);

      mixedEvent->fillEvent(multiplicityCollision1, CorrelationContainer::kCFStepAll);
      fillCorrelationsMonteCarlo(mixedEvent, CorrelationContainer::CFStep::kCFStepAll, tracks1, tracks2, multiplicityCollision1, collision1.posZ(), false);
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processMixedMcGen, "MC Gen : Process mixed-event correlations", false);

  void processTrackEfficiencies(FilteredMcCollisionsWMultWCollsExtra::iterator const& mcCollision,
                                SmallGroupMcCollisions const& reconstructedCollisions,
                                FilteredTracksWDcaSelWLabels const& tpcTracks, FilteredMftTracksWCollsMcLabels const& /*mftTracks*/,
                                soa::Filtered<soa::Join<aod::BestCollisionsFwd3d, aod::McMFTTrackLabels>> const& reassociated3dMftTracks,
                                FilteredMcParticles const& mcParticles)
  {
    if (std::abs(mcCollision.posZ()) >= configCollision.zVertexMax) {
      return;
    }

    // check whether we have a selected reconstructed collision corresponding to the MC collision
    bool hasReconstructedCollision = false;
    for (const auto& reconstructedCollision : reconstructedCollisions) {
      if (!isAcceptedCollision(reconstructedCollision)) {
        continue;
      }
      if (reconstructedCollision.globalIndex() != mcCollision.bestCollisionIndex()) {
        continue;
      }
      hasReconstructedCollision = true;
    }

    // fill histogram for MC Gen TPC particles
    for (const auto& particle : mcParticles) {
      auto pdgParticle = pdg->GetParticle(particle.pdgCode());
      // check MC related properties of the particle
      if (!particle.isPhysicalPrimary() || !particle.producedByGenerator()) {
        continue;
      }
      // check charge of the particle
      if (pdgParticle == nullptr || std::abs(pdgParticle->Charge()) == 0) {
        continue;
      }
      // check kinematics of the particle for TPC
      if (std::abs(particle.eta()) <= configTask.etaMcParticlesTriggerMax &&
          particle.pt() >= configTask.ptMcParticlesTriggerMin &&
          particle.pt() <= configTask.ptMcParticlesTriggerMax) {
        if (hasReconstructedCollision) {
          registry.fill(HIST("MC/hEfficiencyTrigger"), particle.pt(), particle.eta(), mcCollision.posZ());
        }
      }
      // check kinematics of the particle for MFT
      if (particle.eta() <= configTask.etaMcParticlesAssocMax &&
          particle.eta() >= configTask.etaMcParticlesAssocMin &&
          particle.pt() >= configTask.ptMcParticlesAssocMin &&
          particle.pt() <= configTask.ptMcParticlesAssocMax) {

        if (configMft.useMftPhiCut) {
          if (particle.phi() < configMft.phiMftTrackMax && particle.phi() > configMft.phiMftTrackMin &&
              (particle.phi() <= configMft.phiMftTrackMiddleMin || particle.phi() >= configMft.phiMftTrackMiddleMax)) {
            if (hasReconstructedCollision) {
              registry.fill(HIST("MC/hEfficiencyAssociated"), particle.pt(), particle.eta(), mcCollision.posZ());
            }
          }
        } else {
          if (hasReconstructedCollision) {
            registry.fill(HIST("MC/hEfficiencyAssociated"), particle.pt(), particle.eta(), mcCollision.posZ());
          }
        }
      }
    }

    // fill histogram for reconstructed TPC tracks
    for (const auto& reconstructedCollision : reconstructedCollisions) {
      if (!isAcceptedCollision(reconstructedCollision)) {
        continue;
      }
      if (reconstructedCollision.globalIndex() != mcCollision.bestCollisionIndex()) {
        continue;
      }

      auto groupedTpcTracks = tpcTracks.sliceBy(perColTracks, reconstructedCollision.globalIndex());
      for (const auto& tpcTrack : groupedTpcTracks) {
        if (!isAcceptedCentralTrack(tpcTrack)) {
          continue;
        }
        if (!tpcTrack.has_mcParticle()) {
          continue;
        }
        auto tpcParticle = tpcTrack.template mcParticle_as<FilteredMcParticles>();
        if (reconstructedCollision.mcCollisionId() != tpcParticle.mcCollisionId()) {
          continue;
        }
        if (tpcParticle.isPhysicalPrimary()) {
          registry.fill(HIST("Data/hEfficiencyTrigger"), tpcParticle.pt(), tpcParticle.eta(), mcCollision.posZ());
        }
      }

      auto groupedreassociated3dMftTracks = reassociated3dMftTracks.sliceBy(perColReassociated3dTracks, reconstructedCollision.globalIndex());
      for (const auto& reassociated3dMftTrack : groupedreassociated3dMftTracks) {
        if (!reassociated3dMftTrack.has_mcParticle()) {
          continue;
        }
        auto templatedMftTrack = reassociated3dMftTrack.template mfttrack_as<FilteredMftTracksWCollsMcLabels>();
        if (!isAcceptedMftTrack(templatedMftTrack, reassociated3dMftTrack.bestDCAXY(), reassociated3dMftTrack.bestDCAZ(), false)) {
          continue;
        }
        auto mftParticle = templatedMftTrack.template mcParticle_as<FilteredMcParticles>();
        if (reconstructedCollision.mcCollisionId() != mftParticle.mcCollisionId()) {
          continue;
        }
        if (mftParticle.isPhysicalPrimary()) {
          registry.fill(HIST("Data/hEfficiencyAssociated"), mftParticle.pt(), mftParticle.eta(), mcCollision.posZ());
        }
      }
    }
  }
  PROCESS_SWITCH(HfTaskFlow, processTrackEfficiencies, "process track efficiencies for TPC and MFT", false);

}; // End of struct

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<HfTaskFlow>(cfgc)};
}
