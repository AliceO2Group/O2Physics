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

/// \file doubleOmegaTrackIndexSkimCreator.cxx
/// \brief Table producer for V0s and Cascade tables from tracks selected by a track-level BDT.
///        Designed to improve the efficiency in the double Omega search, the BDT is supposed to
///        discriminate between primary tracks and daughters of Lambda and Omega decays,
///        regardless of the fact that those particles are from a double Omega or not.
///        A table producer for the AO2Ds required for the training of the BDT is also provided, as well as
///        one for the training of the V0 and cascade selection (second-level BDT) on the candidates of the pairing.
///        The second-level BDTs (candMlOpts) can be applied to the candidates of processCandidates.
///
/// \author Giorgio Alberto Lucia (giorgio.alberto.lucia@cern.ch)

#include "PWGLF/DataModel/LFDoubleOmegaTrackTables.h"
#include "PWGLF/Utils/doubleOmegaBuilderHelper.h"

#include "Common/Core/RecoDecay.h"
#include "Common/Core/trackUtilities.h"
#include "Common/DataModel/CollisionAssociationTables.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Tools/ML/MlResponse.h"

#include <CCDB/BasicCCDBManager.h>
#include <CCDB/CcdbApi.h>
#include <CommonConstants/PhysicsConstants.h>
#include <DataFormatsParameters/GRPMagField.h>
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
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>
#include <ReconstructionDataFormats/DCA.h>
#include <ReconstructionDataFormats/Vertex.h>

#include <TH1.h>
#include <TH2.h>
#include <TH3.h>
#include <TPDGCode.h>
#include <TString.h>

#include <GPUROOTCartesianFwd.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <random>
#include <ratio>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::pwglf::doubleomega;

using Collisions = soa::Join<aod::Collisions, aod::EvSels>;
using CollisionsMC = soa::Join<aod::Collisions, aod::EvSels, aod::McCollisionLabels>;
// IU tracks only: the DCA to the primary vertex and its uncertainty are computed in the task (explicit propagation,
// as in computeTrackFeatures), no TracksDCA/TracksDCACov from the propagation service
using TracksData = soa::Join<aod::TracksIU, aod::TracksExtra, aod::TracksCovIU,
                             aod::pidTPCPi, aod::pidTPCPr, aod::pidTPCKa, aod::pidTOFPi, aod::pidTOFPr, aod::pidTOFKa>;
using TracksMC = soa::Join<TracksData, aod::McTrackLabels>;

struct doubleOmegaTrackIndexSkimCreator {
  Produces<aod::DOmegaTrackTrain> trackTable;
  Produces<aod::DOmegaV0s> v0Table;
  Produces<aod::DOmegaCascades> cascadeTable;
  Produces<aod::DOmegaV0Mls> v0MlTable;           // joinable with DOmegaV0s
  Produces<aod::DOmegaCascadeMls> cascadeMlTable; // joinable with DOmegaCascades
  Produces<aod::DOmegaV0CascTrain> v0CascTrainTable;
  Service<o2::ccdb::BasicCCDBManager> ccdb{};
  o2::ccdb::CcdbApi ccdbApi;

  static constexpr int kDoubleOmegaPdg = 1060020020;

  enum Role : int8_t {
    kBackground = 0,
    kOmegaProton,
    kOmegaPion,
    kOmegaKaon,
    kDirectLambdaProton,
    kDirectLambdaPion,
    kDirectKaon,
    kOtherLambdaProton,
    kOtherLambdaPion,
    kOtherOmegaKaon,
    kOtherOmegaLambdaProton,
    kOtherOmegaLambdaPion,
    kNRoles
  };
  static constexpr std::array<const char*, kNRoles> RoleLabels{
    "Background", "p #leftarrow #Lambda #leftarrow #Omega #leftarrow #Omega#Omega", "#pi #leftarrow #Lambda #leftarrow #Omega #leftarrow #Omega#Omega",
    "K #leftarrow #Omega #leftarrow #Omega#Omega", "p #leftarrow #Lambda #leftarrow #Omega#Omega", "#pi #leftarrow #Lambda #leftarrow #Omega#Omega",
    "K #leftarrow #Omega#Omega", "p #leftarrow other #Lambda", "#pi #leftarrow other #Lambda", "K #leftarrow other #Omega",
    "p #leftarrow #Lambda #leftarrow other #Omega", "#pi #leftarrow #Lambda #leftarrow other #Omega"};

  // Species of the chain starts in hGeneratedAncestors (charge conjugates included)
  enum Species : int8_t {
    kSpeciesDoubleOmega = 0,
    kSpeciesOmega,
    kSpeciesXi,
    kSpeciesLambda,
    kSpeciesPion,
    kSpeciesKaon,
    kSpeciesProton,
    kNSpecies
  };
  static constexpr std::array<const char*, kNSpecies> SpeciesLabels{
    "#Omega#Omega", "#Omega", "#Xi^{-}, #Xi^{0}", "#Lambda", "#pi^{#pm}", "K^{#pm}", "p"};
  static constexpr int kMaxChainDepth = 10;

  // Species of the pools of the candidates. Every output (class) of the track BDT belongs to one species, or to none
  // (background): candOpts.classSpecies. A track enters the pool of a species if any of its classes passes its own
  // threshold (candOpts.classThresholds), e.g. pi <- Lambda or pi <- Lambda <- Omega for the pions
  enum TrackClass : uint8_t {
    kClassProton = 0,
    kClassPion,
    kClassKaon,
    kNTrackClasses
  };

  Preslice<TracksData> tracksDataPerCollision = aod::track::collisionId;
  Preslice<TracksMC> tracksMCPerCollision = aod::track::collisionId;
  Preslice<aod::TrackAssoc> trackIndicesPerCollision = aod::track_association::collisionId;

  Configurable<std::string> ccdburl{"ccdb-url", "http://alice-ccdb.cern.ch", "url of the ccdb repository"};
  Configurable<int> cfgMaterialCorrection{"cfgMaterialCorrection", static_cast<int>(o2::base::Propagator::MatCorrType::USEMatCorrLUT), "Material correction for the propagation to the primary vertex"};
  Configurable<bool> cfgApplyEventSelection{"cfgApplyEventSelection", true, "Apply the standard collision event selection"};
  Configurable<float> zVtxMax{"zVtxMax", 10.f, "Maximum |z| of the primary vertex (cm)"};

  // Track preselection, the baseline of the selection: it should be looser than any selection studied with it.
  // No track-quality cut (e.g. TPC crossed rows): the quality variables are stored and left to the selections.
  Configurable<int> trackTypes{"trackTypes", DefaultTrackTypes, "Bitmask of the accepted track types: 1 ITS-TPC, 2 TPC-TOF without ITS, 4 TPC only (no ITS, no TOF), 8 ITS only (see doubleOmegaBuilderHelper.h)"};
  Configurable<float> etaMax{"etaMax", 1.f, "Maximum |eta|"};
  Configurable<float> genEtaMax{"genEtaMax", 1.f, "Maximum |eta| of the generated daughters (efficiency denominator)"};
  ConfigurableAxis ptAxis{"ptAxis", {100, 0.f, 10.f}, "pT binning of the efficiency and purity histograms (GeV/c)"};
  ConfigurableAxis doubleOmegaCtAxis{"doubleOmegaCtAxis", {400, 0.f, 100.f}, "Proper decay length of the generated double Omegas (cm, processCandidatesTrainingMC)"};
  Configurable<float> ancestorRapidityMax{"ancestorRapidityMax", 0.5f, "Maximum |y| of the generated chain starts (hGeneratedAncestors)"};
  Configurable<float> ptMin{"ptMin", 0.f, "Minimum pT (GeV/c)"};

  // Downsampling (roles 1-6 are always stored)
  Configurable<float> fractionBackground{"fractionBackground", 0.01f, "Fraction of the background tracks (role 0) stored"};
  Configurable<float> fractionOtherDaughters{"fractionOtherDaughters", 0.1f, "Fraction of the daughters of other Lambdas and Omegas (roles 7-11) stored"};
  Configurable<int> randomSeed{"randomSeed", 0, "Seed of the downsampling (0: random)"};

  // V0 and cascade candidates (processCandidates), from the preselected tracks above selected by the track BDT
  struct : ConfigurableGroup {
    std::string prefix = "candOpts";
    Configurable<std::string> onnxFileName{"onnxFileName", "model.onnx", "ONNX file of the track BDT (local path, or file name on CCDB)"};
    Configurable<bool> loadModelFromCCDB{"loadModelFromCCDB", false, "Load the ONNX model from CCDB"};
    Configurable<std::string> modelPathCCDB{"modelPathCCDB", "Users/g/galucia/DoubleOmega/TrackBDT", "CCDB path of the model"};
    Configurable<int64_t> timestampCCDB{"timestampCCDB", -1, "Timestamp of the model on CCDB"};
    Configurable<std::vector<std::string>> inputFeatures{"inputFeatures", std::vector<std::string>{"fPt", "fTpcInnerParam", "fTpcNSigmaPr", "fTpcNSigmaPi", "fTpcNSigmaKa", "fDcaXY", "fDcaZ", "fSigmaDcaXY", "fSigmaDcaZ", "fDcaXYSig", "fDcaZSig", "fTpcNClsCrossedRows", "fTpcNClsShared", "fTpcChi2NCl", "fIsPVContributor"}, "Model inputs, in order (model_inputs of config.json of the training; names of PWGLF/Utils/doubleOmegaBuilderHelper.h)"};
    Configurable<int> nClasses{"nClasses", 6, "Number of model outputs (classes, class_names of config.json)"};
    Configurable<int> backgroundIndex{"backgroundIndex", 0, "Output index of the background class (reference of the scores)"};
    Configurable<std::vector<int>> classSpecies{"classSpecies", std::vector<int>{-1, 0, 0, 1, 1, 2}, "Species of every output, in the order of class_names: 0 proton, 1 pion, 2 kaon, -1 none (background). Default: background, proton_lambda, proton_omega, pion_lambda, pion_omega, kaon_omega"};
    Configurable<std::vector<float>> classThresholds{"classThresholds", std::vector<float>{0.f, 2.f, 2.f, 0.f, 0.f, 1.f}, "Minimum score log(p_class / p_background) of every output (= raw margin of the class minus the one of the background, the score of the evaluation; the entries of the outputs of no species are not used)"};
    Configurable<float> lambdaMassWindow{"lambdaMassWindow", 0.05f, "Lambda mass window of the V0s, from the momenta at the innermost update (GeV/c^2; negative: no selection)"};
    Configurable<float> omegaMassWindow{"omegaMassWindow", 0.1f, "Omega mass window of the cascades, from the momenta at the innermost update and the Lambda mass (GeV/c^2; negative: no selection)"};
  } candOpts;

  // V0 and cascade selection of processCandidates (second-level BDTs, trained on DOmegaV0CascTrain): the V0s and
  // cascades are fitted at the decay vertex as in processCandidatesTrainingMC and selected on the raw score (logit
  // of the probability). The input names are the columns of DOmegaV0CascTrain and the derived features of the
  // training (see CandidateFeature).
  struct : ConfigurableGroup {
    std::string prefix = "candMlOpts";
    Configurable<bool> applyLambdaMl{"applyLambdaMl", false, "Select the V0s with the Lambda BDT"};
    Configurable<bool> applyOmegaMl{"applyOmegaMl", false, "Select the cascades with the Omega BDT"};
    Configurable<bool> cascadesFromSelectedV0s{"cascadesFromSelectedV0s", false, "Build the cascades only from the V0s selected by the Lambda BDT (false: from all the V0s, as in the training sample of the Omega BDT; a V0 not selected is stored if a selected cascade uses it)"};
    Configurable<bool> loadModelsFromCCDB{"loadModelsFromCCDB", false, "Load the ONNX models from CCDB"};
    Configurable<int64_t> timestampCCDB{"timestampCCDB", -1, "Timestamp of the models on CCDB"};
    Configurable<std::string> lambdaOnnxFileName{"lambdaOnnxFileName", "model_onnxLambda.onnx", "ONNX file of the Lambda BDT (local path, or file name on CCDB)"};
    Configurable<std::string> lambdaModelPathCCDB{"lambdaModelPathCCDB", "Users/g/galucia/DoubleOmega/LambdaBDT", "CCDB path of the Lambda BDT"};
    Configurable<std::vector<std::string>> lambdaInputFeatures{"lambdaInputFeatures", std::vector<std::string>{"fPt", "fV0DcaDaughters", "fSign", "fProtonDcaXY", "fProtonDcaZ", "fProtonDcaXYSig", "fProtonDcaZSig", "fProtonRadiusIUFromV0", "fProtonItsClusterMap", "fProtonTpcNClsCrossedRows", "fProtonTpcNSigmaPr", "fProtonTofNSigmaPr", "fProtonBdtScore", "fPionDcaXY", "fPionDcaZ", "fPionDcaXYSig", "fPionDcaZSig", "fPionRadiusIUFromV0", "fPionItsClusterMap", "fPionTpcNClsCrossedRows", "fPionTpcNSigmaPi", "fPionTofNSigmaPi", "fPionBdtScore", "fProtonTpcNSigmaPi", "fProtonTpcNSigmaKa", "fPionTpcNSigmaPr", "fPionTpcNSigmaKa"}, "Inputs of the Lambda BDT, in order (features of summary.json of the training)"};
    Configurable<float> lambdaThreshold{"lambdaThreshold", 0.f, "Minimum raw score of the Lambda BDT (threshold of summary.json)"};
    Configurable<std::string> omegaOnnxFileName{"omegaOnnxFileName", "model_onnxOmega.onnx", "ONNX file of the Omega BDT (local path, or file name on CCDB)"};
    Configurable<std::string> omegaModelPathCCDB{"omegaModelPathCCDB", "Users/g/galucia/DoubleOmega/OmegaBDT", "CCDB path of the Omega BDT"};
    Configurable<std::vector<std::string>> omegaInputFeatures{"omegaInputFeatures", std::vector<std::string>{"fPt", "fCascDcaDaughters", "fV0CosPAToCasc", "fV0DcaToCasc", "fV0CtFromCasc", "fV0RadiusFromCasc", "fV0DcaDaughters", "fSign", "fKaonDcaXY", "fKaonDcaZ", "fKaonDcaXYSig", "fKaonDcaZSig", "fKaonRadiusIUFromCasc", "fKaonItsClusterMap", "fKaonTpcNClsCrossedRows", "fKaonTpcNSigmaKa", "fKaonTofNSigmaKa", "fKaonBdtScore", "fKaonTpcNSigmaPi", "fProtonDcaXY", "fProtonDcaZ", "fProtonDcaXYSig", "fProtonDcaZSig", "fProtonRadiusIUFromV0", "fProtonItsClusterMap", "fProtonTpcNClsCrossedRows", "fProtonTpcNSigmaPr", "fProtonTofNSigmaPr", "fProtonBdtScore", "fPionDcaXY", "fPionDcaZ", "fPionDcaXYSig", "fPionDcaZSig", "fPionRadiusIUFromV0", "fPionItsClusterMap", "fPionTpcNClsCrossedRows", "fPionTpcNSigmaPi", "fPionTofNSigmaPi", "fPionBdtScore"}, "Inputs of the Omega BDT, in order (features of summary.json of the training)"};
    Configurable<float> omegaThreshold{"omegaThreshold", 0.f, "Minimum raw score of the Omega BDT (threshold of summary.json)"};
  } candMlOpts;

  // Training sample of the V0 and cascade selection (processCandidatesTrainingMC): the candidates of the pairing
  // of processCandidates, fitted at the decay vertex. The true candidates from the double Omega are always stored.
  struct : ConfigurableGroup {
    std::string prefix = "trainOpts";
    Configurable<float> fractionBackground{"fractionBackground", 0.01f, "Fraction of the background V0s and cascades (not a true Lambda or Omega) stored"};
    Configurable<float> fractionNotFromDoubleOmega{"fractionNotFromDoubleOmega", 1.f, "Fraction of the true Lambdas and Omegas not from a double Omega stored"};
  } trainOpts;

  HistogramRegistry histos{"histos", {}, OutputObjHandlingPolicy::AnalysisObject};

  DoubleOmegaBuilderHelper helper;            // DCA fitters of processCandidatesTrainingMC and of the candidate BDTs
  o2::analysis::MlResponse<float> mlResponse; // track BDT
  o2::analysis::MlResponse<float> lambdaMl;   // V0 selection (candMlOpts)
  o2::analysis::MlResponse<float> omegaMl;    // cascade selection (candMlOpts)
  std::vector<int> lambdaMlFeatureIndices;    // model inputs in the CandidateFeatures array
  std::vector<int> omegaMlFeatureIndices;
  std::vector<int> mlFeatureIndices;                             // model inputs in the feature array of computeTrackFeatures
  std::array<std::vector<int>, kNTrackClasses> mlSpeciesOutputs; // outputs of the classes of every species
  std::vector<float> mlThreshold;                                // minimum score of every output

  int mRunNumber = 0;
  std::mt19937 mRandom{std::random_device{}()}; // reseeded in init (randomSeed)
  std::uniform_real_distribution<float> mUniform{0.f, 1.f};
  std::unordered_map<int64_t, Role> mRoles; // MC particle index -> role, per dataframe
  std::unordered_set<int64_t> mAcceptedMcCollisions;
  int64_t mDataframe = 0;

  // Candidates/hCounts (processCandidates)
  enum CandidateCount : uint8_t {
    kCountTracks = 0, // preselected tracks evaluated by the BDT
    kCountProtons,
    kCountPions,
    kCountKaons,
    kCountV0s,      // V0s of the pairing used for the cascades (processCandidates without candidate BDTs: stored)
    kCountCascades, // cascades stored
    kCountV0sStored,
    kNCandidateCounts
  };
  // Candidates/Timing/hStages: CPU cost per stage (wall-clock time per dataframe)
  enum TimingStage : uint8_t {
    kStageBdt = 0, // features and BDT inference
    kStagePairing, // V0s and cascades
    kStageTotal,
    kNTimingStages
  };
  std::array<double, kNTimingStages> mStageTime{}; // ms, current dataframe
  int64_t mNCandidates = 0;                        // V0s + cascades written, current dataframe

  enum Stage : uint8_t {
    kPreselected = 0,
    kStored,
    kNStages
  };

  void init(InitContext const&)
  {
    ccdb->setURL(ccdburl);
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    ccdb->setFatalWhenNull(false);
    mRandom.seed(randomSeed.value != 0 ? static_cast<unsigned>(randomSeed.value) : std::random_device{}());

    histos.add("hEvents", ";;Collisions", HistType::kTH1F, {{2, -0.5f, 1.5f}});
    histos.get<TH1>(HIST("hEvents"))->GetXaxis()->SetBinLabel(1, "All");
    histos.get<TH1>(HIST("hEvents"))->GetXaxis()->SetBinLabel(2, "Selected");
    const AxisSpec roleAxis{kNRoles, -0.5f, static_cast<float>(kNRoles) - 0.5f, "Role"};
    auto hTracks = histos.add<TH3>("hTracks", ";Role;Stage;#it{p}_{T} (GeV/#it{c})", HistType::kTH3F, {roleAxis, {kNStages, -0.5f, static_cast<float>(kNStages) - 0.5f}, ptAxis});
    hTracks->GetYaxis()->SetBinLabel(kPreselected + 1, "Preselected");
    hTracks->GetYaxis()->SetBinLabel(kStored + 1, "Stored");
    const AxisSpec trackTypeAxis{kNTrackTypes, -0.5f, static_cast<float>(kNTrackTypes) - 0.5f, "Track type"};
    auto hTrackTypes = histos.add<TH3>("hTrackTypes", ";Role;Track type;#it{p}_{T} (GeV/#it{c})", HistType::kTH3F, {roleAxis, trackTypeAxis, ptAxis});
    for (int type = 0; type < kNTrackTypes; ++type) {
      hTrackTypes->GetYaxis()->SetBinLabel(type + 1, TrackTypeLabels[type]);
    }
    auto hGenerated = histos.add<TH2>("hGenerated", ";Role;#it{p}_{T}^{gen} (GeV/#it{c})", HistType::kTH2F, {roleAxis, ptAxis});
    auto hGeneratedAncestorPt = histos.add<TH3>("hGeneratedAncestorPt", ";Role;#it{p}_{T}^{gen} (GeV/#it{c});#it{p}_{T}^{gen} of the first particle of the decay chain (GeV/#it{c})",
                                                HistType::kTH3F, {roleAxis, ptAxis, ptAxis});
    auto hGeneratedAncestors = histos.add<TH2>("hGeneratedAncestors", ";Species;#it{p}_{T}^{gen} (GeV/#it{c})", HistType::kTH2F,
                                               {{kNSpecies, -0.5f, static_cast<float>(kNSpecies) - 0.5f, "Species"}, ptAxis});
    for (int species = 0; species < kNSpecies; ++species) {
      hGeneratedAncestors->GetXaxis()->SetBinLabel(species + 1, SpeciesLabels[species]);
    }
    for (auto* axis : {hTracks->GetXaxis(), hTrackTypes->GetXaxis(), hGenerated->GetXaxis(), hGeneratedAncestorPt->GetXaxis()}) {
      for (int role = 0; role < kNRoles; ++role) {
        axis->SetBinLabel(role + 1, RoleLabels[role]);
      }
    }

    if (doprocessCandidates || doprocessCandidatesTrainingMC) {
      initTrackMl();
      histos.add("Candidates/hEvents", ";;Collisions", HistType::kTH1F, {{2, -0.5f, 1.5f}});
      histos.get<TH1>(HIST("Candidates/hEvents"))->GetXaxis()->SetBinLabel(1, "All");
      histos.get<TH1>(HIST("Candidates/hEvents"))->GetXaxis()->SetBinLabel(2, "Selected");
      auto hPools = histos.add<TH2>("Candidates/hPools", ";Class;#it{p}_{T} (GeV/#it{c})", HistType::kTH2F, {{2 * kNTrackClasses, -0.5f, static_cast<float>(2 * kNTrackClasses) - 0.5f}, ptAxis});
      // Track types of the BDT-evaluated tracks (first bin) and of the pools
      auto hPoolTrackTypes = histos.add<TH3>("Candidates/hPoolTrackTypes", ";Class;Track type;#it{p}_{T} (GeV/#it{c})", HistType::kTH3F,
                                             {{2 * kNTrackClasses + 1, -1.5f, static_cast<float>(2 * kNTrackClasses) - 0.5f}, trackTypeAxis, ptAxis});
      hPoolTrackTypes->GetXaxis()->SetBinLabel(1, "BDT evaluated");
      for (int type = 0; type < kNTrackTypes; ++type) {
        hPoolTrackTypes->GetYaxis()->SetBinLabel(type + 1, TrackTypeLabels[type]);
      }
      for (const auto& [bin, label] : {std::pair{1, "p"}, std::pair{2, "#bar{p}"}, std::pair{3, "#pi^{+}"}, std::pair{4, "#pi^{-}"}, std::pair{5, "K^{+}"}, std::pair{6, "K^{-}"}}) {
        hPools->GetXaxis()->SetBinLabel(bin, label);
        hPoolTrackTypes->GetXaxis()->SetBinLabel(bin + 1, label);
      }
      // Every output of the track BDT: score log(p / p_background) of the evaluated tracks, and tracks passing its threshold
      histos.add("Candidates/hClassScores", ";Model output;log(#it{p} / #it{p}_{background})", HistType::kTH2F, {{candOpts.nClasses, -0.5f, static_cast<float>(candOpts.nClasses) - 0.5f}, {280, -16.f, 12.f}});
      histos.add("Candidates/hClassesSelected", ";Model output;#it{p}_{T} (GeV/#it{c})", HistType::kTH2F, {{candOpts.nClasses, -0.5f, static_cast<float>(candOpts.nClasses) - 0.5f}, ptAxis});
      histos.add("Candidates/hMassLambda", ";#it{p}_{T} (GeV/#it{c});Sign;#it{M}(p#pi) (GeV/#it{c}^{2})", HistType::kTH3F, {ptAxis, {2, -2.f, 2.f}, {200, 1.05f, 1.25f}});
      auto hCounts = histos.add<TH1>("Candidates/hCounts", ";;Entries", HistType::kTH1D, {{kNCandidateCounts, -0.5f, static_cast<float>(kNCandidateCounts) - 0.5f}});
      for (const auto& [bin, label] : {std::pair{kCountTracks, "Tracks (BDT evaluated)"}, std::pair{kCountProtons, "p selected"}, std::pair{kCountPions, "#pi selected"},
                                       std::pair{kCountKaons, "K selected"}, std::pair{kCountV0s, "V0s (for the cascades)"}, std::pair{kCountCascades, "Cascades stored"},
                                       std::pair{kCountV0sStored, "V0s stored"}}) {
        hCounts->GetXaxis()->SetBinLabel(bin + 1, label);
      }
      // CPU cost, one entry per dataframe
      const auto timeAxis = logAxis(160, 1., 1.e8, "Processing time per dataframe (ms)");
      auto hStages = histos.add<TH2>("Candidates/Timing/hStages", ";;", HistType::kTH2D, {{kNTimingStages, -0.5f, static_cast<float>(kNTimingStages) - 0.5f}, timeAxis});
      hStages->GetXaxis()->SetBinLabel(kStageBdt + 1, "BDT (features + inference)");
      hStages->GetXaxis()->SetBinLabel(kStagePairing + 1, "V0s and cascades");
      hStages->GetXaxis()->SetBinLabel(kStageTotal + 1, "Total");
      histos.add("Candidates/Timing/hTotalVsTracks", ";;", HistType::kTH2D, {logAxis(100, 1., 1.e8, "Tracks per dataframe"), timeAxis});
      histos.add("Candidates/Timing/hTotalVsCandidates", ";;", HistType::kTH2D, {logAxis(160, 1., 1.e10, "V0s + cascades per dataframe"), timeAxis});
      // Totals, which cannot overflow and add up over the jobs
      auto hTotals = histos.add<TH1>("Candidates/Timing/hTotals", ";;Entries", HistType::kTH1D, {{kNTimingStages + 1, -0.5f, static_cast<float>(kNTimingStages) + 0.5f}});
      hTotals->GetXaxis()->SetBinLabel(1, "Dataframes");
      hTotals->GetXaxis()->SetBinLabel(kStageBdt + 2, "BDT (s)");
      hTotals->GetXaxis()->SetBinLabel(kStagePairing + 2, "V0s and cascades (s)");
      hTotals->GetXaxis()->SetBinLabel(kStageTotal + 2, "Total (s)");
      histos.add("Candidates/hMassOmega", ";#it{p}_{T} (GeV/#it{c});Sign;#it{M}(#LambdaK) (GeV/#it{c}^{2})", HistType::kTH3F, {ptAxis, {2, -2.f, 2.f}, {200, 1.57f, 1.77f}});
    }
    const bool applyCandidateMl = doprocessCandidates && (candMlOpts.applyLambdaMl || candMlOpts.applyOmegaMl);
    if (doprocessCandidatesTrainingMC || applyCandidateMl) {
      initCandidateFitters();
    }
    if (applyCandidateMl) {
      initCandidateMl();
    }
    if (doprocessCandidatesTrainingMC) {
      auto hTraining = histos.add<TH3>("Candidates/hTraining", ";Origin;Stage;#it{p}_{T} (GeV/#it{c})", HistType::kTH3F,
                                       {{kNCandidateOrigins, -0.5f, static_cast<float>(kNCandidateOrigins) - 0.5f}, {kNTrainingStages, -0.5f, static_cast<float>(kNTrainingStages) - 0.5f}, ptAxis});
      for (int origin = 0; origin < kNCandidateOrigins; ++origin) {
        hTraining->GetXaxis()->SetBinLabel(origin + 1, CandidateOriginLabels[origin]);
      }
      for (int stage = 0; stage < kNTrainingStages; ++stage) {
        hTraining->GetYaxis()->SetBinLabel(stage + 1, TrainingStageLabels[stage]);
      }
      // Generated double Omegas of the selected collisions: expected yield, MC lifetime
      histos.add("Candidates/hGeneratedDoubleOmega", ";#it{p}_{T}^{gen} (GeV/#it{c});#it{y}^{gen};#it{ct}^{gen} (cm)", HistType::kTH3F,
                 {ptAxis, {40, -2.f, 2.f}, doubleOmegaCtAxis});
    }
  }

  // Logarithmic axis (timing, track and candidate counts per dataframe: they span several orders of magnitude)
  static AxisSpec logAxis(int nBins, double min, double max, std::string const& title)
  {
    std::vector<double> edges(nBins + 1);
    for (int i = 0; i <= nBins; ++i) {
      edges[i] = min * std::pow(max / min, static_cast<double>(i) / nBins);
    }
    return {edges, title};
  }

  void initTrackMl()
  {
    mlFeatureIndices = trackFeatureIndices(candOpts.inputFeatures.value);
    const auto& species = candOpts.classSpecies.value;
    const auto& thresholds = candOpts.classThresholds.value;
    const int nOutputs = candOpts.nClasses;
    if (static_cast<int>(species.size()) != nOutputs || static_cast<int>(thresholds.size()) != nOutputs) {
      LOG(fatal) << "candOpts.classSpecies and candOpts.classThresholds need one entry per model output (" << nOutputs << ")";
    }
    if (candOpts.backgroundIndex < 0 || candOpts.backgroundIndex >= nOutputs || species[candOpts.backgroundIndex] >= 0) {
      LOG(fatal) << "candOpts.backgroundIndex " << candOpts.backgroundIndex << ": not an output of no species";
    }
    mlThreshold = thresholds;
    for (auto& outputs : mlSpeciesOutputs) {
      outputs.clear();
    }
    for (int iOutput = 0; iOutput < nOutputs; ++iOutput) {
      if (species[iOutput] >= kNTrackClasses) {
        LOG(fatal) << "candOpts.classSpecies: species " << species[iOutput] << " of output " << iOutput << " (0 proton, 1 pion, 2 kaon, -1 none)";
      }
      if (species[iOutput] >= 0) {
        mlSpeciesOutputs[species[iOutput]].push_back(iOutput);
      }
    }
    static constexpr std::array<const char*, kNTrackClasses> SpeciesNames{"proton", "pion", "kaon"};
    for (int iSpecies = 0; iSpecies < kNTrackClasses; ++iSpecies) {
      if (mlSpeciesOutputs[iSpecies].empty()) {
        LOG(fatal) << "candOpts.classSpecies: no output of the " << SpeciesNames[iSpecies] << " species";
      }
      std::string text;
      for (const int iOutput : mlSpeciesOutputs[iSpecies]) {
        text += Form(" %d (score > %g)", iOutput, mlThreshold[iOutput]);
      }
      LOG(info) << "Track BDT, " << SpeciesNames[iSpecies] << " pool: outputs" << text << ", score log(p / p_background)";
    }

    configureModel(mlResponse, candOpts.nClasses, candOpts.onnxFileName, candOpts.loadModelFromCCDB, candOpts.modelPathCCDB, candOpts.timestampCCDB);
  }

  // One model for all pT; the thresholds are applied by the task, not by MlResponse
  void configureModel(o2::analysis::MlResponse<float>& response, int nClasses, std::string const& fileName, bool fromCCDB, std::string const& pathCCDB, int64_t timestamp)
  {
    std::vector<double> noCuts(nClasses, 0.);
    std::vector<std::string> labelsClasses;
    labelsClasses.reserve(nClasses);
    for (int iClass = 0; iClass < nClasses; ++iClass) {
      labelsClasses.push_back(Form("class %d", iClass));
    }
    response.configure(std::vector<double>{0., 1.e6}, LabeledArray<double>{noCuts.data(), 1, static_cast<uint32_t>(nClasses), {"all pT"}, labelsClasses},
                       std::vector<int>(nClasses, o2::cuts_ml::CutNot), static_cast<uint8_t>(nClasses));
    if (fromCCDB) {
      ccdbApi.init(ccdburl);
      response.setModelPathsCCDB(std::vector<std::string>{fileName}, ccdbApi, std::vector<std::string>{pathCCDB}, timestamp);
    } else {
      response.setModelPathsLocal(std::vector<std::string>{fileName});
    }
    response.init();
  }

  // Second-level BDTs (binary: output 1 is the probability of the signal)
  void initCandidateMl()
  {
    if (candMlOpts.applyLambdaMl) {
      lambdaMlFeatureIndices = candidateFeatureIndices(candMlOpts.lambdaInputFeatures.value);
      configureModel(lambdaMl, 2, candMlOpts.lambdaOnnxFileName, candMlOpts.loadModelsFromCCDB, candMlOpts.lambdaModelPathCCDB, candMlOpts.timestampCCDB);
    }
    if (candMlOpts.applyOmegaMl) {
      omegaMlFeatureIndices = candidateFeatureIndices(candMlOpts.omegaInputFeatures.value);
      configureModel(omegaMl, 2, candMlOpts.omegaOnnxFileName, candMlOpts.loadModelsFromCCDB, candMlOpts.omegaModelPathCCDB, candMlOpts.timestampCCDB);
    }
  }

  // Fitters of the training sample and of the candidate BDTs: the candidates are not selected, apart from the
  // preselection of the tracks
  void initCandidateFitters()
  {
    helper.initFitters();
    helper.setMatCorrType(static_cast<o2::base::Propagator::MatCorrType>(cfgMaterialCorrection.value));
    auto& selections = helper.selections;
    selections.etaMax = 1.e3f; // the tracks are preselected (etaMax); no selection of the candidates
    selections.trackTypes = static_cast<uint8_t>(trackTypes.value);
    selections.minNITSClus = 0.f;
    selections.minNTPCClus = 0.f;
    selections.minNCrossedRows = 0.f;
    selections.maxNSharedTPCClus = 1.e3f;
    selections.minCrossedRowsOverFindable = 0.f;
  }

  template <class Bc>
  void initCCDB(Bc const& bc)
  {
    if (mRunNumber == bc.runNumber()) {
      return;
    }
    auto* grpmag = ccdb->getForTimeStamp<o2::parameters::GRPMagField>("GLO/Config/GRPMagField", bc.timestamp());
    if (!grpmag) {
      LOG(fatal) << "Could not retrieve GRPMagField for timestamp " << bc.timestamp();
    }
    o2::base::Propagator::initFieldFromGRP(grpmag);
    if (static_cast<o2::base::Propagator::MatCorrType>(cfgMaterialCorrection.value) == o2::base::Propagator::MatCorrType::USEMatCorrLUT) {
      auto* lut = o2::base::MatLayerCylSet::rectifyPtrFromFile(ccdb->getForTimeStamp<o2::base::MatLayerCylSet>("GLO/Param/MatLUT", bc.timestamp()));
      if (!lut) {
        LOG(fatal) << "Could not retrieve material LUT for timestamp " << bc.timestamp();
      }
      o2::base::Propagator::Instance()->setMatLUT(lut);
    }
    helper.setBz(o2::base::Propagator::Instance()->getNominalBz());
    mRunNumber = bc.runNumber();
  }

  // isCandidates: counted in Candidates/hEvents (processCandidates) instead of hEvents (processMC)
  template <bool isCandidates = false, class C>
  bool acceptCollision(C const& collision)
  {
    initCCDB(collision.template bc_as<aod::BCsWithTimestamps>());
    const auto fillEvents = [&](int bin) {
      if constexpr (isCandidates) {
        histos.fill(HIST("Candidates/hEvents"), bin);
      } else {
        histos.fill(HIST("hEvents"), bin);
      }
    };
    fillEvents(0);
    if (cfgApplyEventSelection &&
        (!collision.sel8() || std::abs(collision.posZ()) > zVtxMax)) {
      return false;
    }
    fillEvents(1);
    return true;
  }

  template <class T>
  bool preselectTrack(T const& track) const
  {
    return track.sign() != 0 &&
           isAcceptedTrackType(static_cast<uint8_t>(trackTypes.value), DoubleOmegaBuilderHelper::detectorMap(track)) &&
           std::abs(track.eta()) <= etaMax.value &&
           track.pt() >= ptMin.value;
  }

  bool keep(Role role)
  {
    switch (role) {
      case kBackground:
        return mUniform(mRandom) < fractionBackground;
      case kOtherLambdaProton:
      case kOtherLambdaPion:
      case kOtherOmegaKaon:
      case kOtherOmegaLambdaProton:
      case kOtherOmegaLambdaPion:
        return mUniform(mRandom) < fractionOtherDaughters;
      default:
        return true;
    }
  }

  // ---------------------------------------------------------------------------------------------
  // MC roles

  // Daughter of a given PDG code, -1 if none
  template <class McParticle>
  static int64_t findDaughter(McParticle const& particle, int pdgCode)
  {
    for (const auto& daughter : particle.template daughters_as<aod::McParticles>()) {
      if (daughter.pdgCode() == pdgCode) {
        return daughter.globalIndex();
      }
    }
    return -1;
  }

  // First mother of an MC particle, -1 if none
  static int64_t firstMother(aod::McParticles const& mcParticles, int64_t id)
  {
    const auto particle = mcParticles.rawIteratorAt(id);
    if (!particle.has_mothers()) {
      return -1;
    }
    const int64_t motherId = particle.mothersIds()[0];
    return motherId >= 0 && motherId < mcParticles.size() ? motherId : -1;
  }

  // First particle of the decay chain of an MC particle: the double Omega if it is an ancestor, otherwise the
  // first physical primary going up the mothers (the particle itself if it is a physical primary)
  static int64_t chainStart(aod::McParticles const& mcParticles, int64_t id)
  {
    for (int depth = 0; depth < kMaxChainDepth; ++depth) {
      const int64_t motherId = firstMother(mcParticles, id);
      if (motherId < 0) {
        break;
      }
      if (std::abs(mcParticles.rawIteratorAt(motherId).pdgCode()) == kDoubleOmegaPdg) {
        return motherId;
      }
      if (mcParticles.rawIteratorAt(id).isPhysicalPrimary()) {
        break;
      }
      id = motherId;
    }
    return id;
  }

  // Species of a chain start in hGeneratedAncestors, -1 if none
  static int species(int pdgCode)
  {
    switch (std::abs(pdgCode)) {
      case kDoubleOmegaPdg:
        return kSpeciesDoubleOmega;
      case PDG_t::kOmegaMinus:
        return kSpeciesOmega;
      case PDG_t::kXiMinus:
      case o2::constants::physics::Pdg::kXi0: // Xi0
        return kSpeciesXi;
      case PDG_t::kLambda0:
        return kSpeciesLambda;
      case PDG_t::kPiPlus:
        return kSpeciesPion;
      case PDG_t::kKPlus:
        return kSpeciesKaon;
      case PDG_t::kProton:
        return kSpeciesProton;
      default:
        return -1;
    }
  }

  // Proton and pion of a Lambda (sign: of the Lambda PDG code)
  void assignLambdaDaughters(aod::McParticles const& mcParticles, int64_t lambdaId, int sign, Role protonRole, Role pionRole)
  {
    if (lambdaId < 0) {
      return;
    }
    const auto lambda = mcParticles.rawIteratorAt(lambdaId);
    if (const auto id = findDaughter(lambda, sign * PDG_t::kProton); id >= 0) {
      mRoles.emplace(id, protonRole);
    }
    if (const auto id = findDaughter(lambda, -sign * PDG_t::kPiPlus); id >= 0) {
      mRoles.emplace(id, pionRole);
    }
  }

  // Roles of the MC particles of the dataframe. The double-Omega chains are assigned first, so that their
  // Lambdas and Omega are not counted again as "other" ones, then the Lambdas of the other Omegas, so that
  // they are not counted as generic "other" Lambdas (emplace does not overwrite).
  void assignRoles(aod::McParticles const& mcParticles)
  {
    mRoles.clear();
    for (const auto& particle : mcParticles) {
      if (std::abs(particle.pdgCode()) != kDoubleOmegaPdg) {
        continue;
      }
      const int sign = particle.pdgCode() > 0 ? 1 : -1;
      const int64_t omegaId = findDaughter(particle, sign * PDG_t::kOmegaMinus);
      const int64_t directLambdaId = findDaughter(particle, sign * PDG_t::kLambda0);
      if (const auto id = findDaughter(particle, -sign * PDG_t::kKPlus); id >= 0) {
        mRoles.emplace(id, kDirectKaon);
      }
      assignLambdaDaughters(mcParticles, directLambdaId, sign, kDirectLambdaProton, kDirectLambdaPion);
      if (omegaId >= 0) {
        const auto omega = mcParticles.rawIteratorAt(omegaId);
        if (const auto id = findDaughter(omega, -sign * PDG_t::kKPlus); id >= 0) {
          mRoles.emplace(id, kOmegaKaon);
        }
        assignLambdaDaughters(mcParticles, findDaughter(omega, sign * PDG_t::kLambda0), sign, kOmegaProton, kOmegaPion);
      }
    }
    for (const auto& particle : mcParticles) {
      if (std::abs(particle.pdgCode()) != PDG_t::kOmegaMinus) {
        continue;
      }
      const int sign = particle.pdgCode() > 0 ? 1 : -1;
      assignLambdaDaughters(mcParticles, findDaughter(particle, sign * PDG_t::kLambda0), sign, kOtherOmegaLambdaProton, kOtherOmegaLambdaPion);
    }
    for (const auto& particle : mcParticles) {
      const int pdgCode = particle.pdgCode();
      const int sign = pdgCode > 0 ? 1 : -1;
      if (std::abs(pdgCode) == PDG_t::kLambda0) {
        assignLambdaDaughters(mcParticles, particle.globalIndex(), sign, kOtherLambdaProton, kOtherLambdaPion);
      } else if (std::abs(pdgCode) == PDG_t::kOmegaMinus) {
        if (const auto id = findDaughter(particle, -sign * PDG_t::kKPlus); id >= 0) {
          mRoles.emplace(id, kOtherOmegaKaon);
        }
      }
    }
  }

  // ---------------------------------------------------------------------------------------------
  // Filling

  template <class C, class T>
  void fillTrack(C const& collision, T const& track, Role role, int pdgCode, int motherPdgCode, bool isPhysicalPrimary, float ptMC, float productionRadius, int64_t mcKey,
                 int ancestorPdgCode, float ancestorPtMC)
  {
    // DCA to the primary vertex with the uncertainties of the track and of the vertex
    auto trackParCov = getTrackParCov(track);
    o2::dataformats::DCA dca;
    float dcaXY = -999.f;
    float dcaZ = -999.f;
    float sigmaDcaXY = -999.f;
    float sigmaDcaZ = -999.f;
    const o2::dataformats::VertexBase primaryVertex{o2::math_utils::Point3D<float>{collision.posX(), collision.posY(), collision.posZ()},
                                                    std::array<float, 6>{collision.covXX(), collision.covXY(), collision.covYY(),
                                                                         collision.covXZ(), collision.covYZ(), collision.covZZ()}};
    if (o2::base::Propagator::Instance()->propagateToDCABxByBz(primaryVertex, trackParCov, 2.f, static_cast<o2::base::Propagator::MatCorrType>(cfgMaterialCorrection.value), &dca)) {
      dcaXY = dca.getY();
      dcaZ = dca.getZ();
      sigmaDcaXY = std::sqrt(std::max(0.f, static_cast<float>(dca.getSigmaY2())));
      sigmaDcaZ = std::sqrt(std::max(0.f, static_cast<float>(dca.getSigmaZ2())));
    }

    const auto detectorMap = static_cast<uint8_t>(static_cast<uint32_t>(track.hasITS()) | (static_cast<uint32_t>(track.hasTPC()) << 1u) |
                                                  (static_cast<uint32_t>(track.hasTRD()) << 2u) | (static_cast<uint32_t>(track.hasTOF()) << 3u));
    trackTable(track.pt(), track.eta(), track.phi(), static_cast<int8_t>(track.sign()),
               track.tpcInnerParam(), track.tpcSignal(),
               track.hasTPC() ? track.tpcNSigmaPr() : -999.f, track.hasTPC() ? track.tpcNSigmaPi() : -999.f, track.hasTPC() ? track.tpcNSigmaKa() : -999.f,
               track.hasTOF() ? track.tofNSigmaPr() : -999.f, track.hasTOF() ? track.tofNSigmaPi() : -999.f, track.hasTOF() ? track.tofNSigmaKa() : -999.f,
               dcaXY, dcaZ, sigmaDcaXY, sigmaDcaZ,
               track.itsClusterMap(), track.itsClusterSizes(), track.itsChi2NCl(),
               static_cast<int16_t>(track.tpcNClsFound()), static_cast<int16_t>(track.tpcNClsCrossedRows()),
               track.tpcNClsShared(), track.tpcChi2NCl(),
               detectorMap, track.isPVContributor(),
               static_cast<uint16_t>(collision.numContrib()), collision.posZ(),
               role, pdgCode, motherPdgCode, isPhysicalPrimary, ptMC, productionRadius, mcKey,
               ancestorPdgCode, ancestorPtMC);
  }

  void processMC(CollisionsMC const& collisions, TracksMC const& /*tracks*/,
                 aod::TrackAssoc const& trackIndices,
                 aod::McParticles const& mcParticles,
                 aod::McCollisions const&, aod::BCsWithTimestamps const&)
  {
    ++mDataframe;
    assignRoles(mcParticles);
    mAcceptedMcCollisions.clear();
    for (const auto& collision : collisions) {
      if (!acceptCollision(collision)) {
        continue;
      }
      if (collision.has_mcCollision()) {
        mAcceptedMcCollisions.insert(collision.mcCollisionId());
      }

      const auto trackIndicesThisCollision = trackIndices.sliceBy(trackIndicesPerCollision, collision.globalIndex());
      for (const auto& trackIndex : trackIndicesThisCollision) {
        const auto track = trackIndex.track_as<TracksMC>();

        Role role = kBackground;
        int pdgCode = 0, motherPdgCode = 0;
        bool isPhysicalPrimary = false;
        float ptMC = -999.f, productionRadius = -999.f, ancestorPtMC = -999.f;
        int64_t mcKey = -1;
        int ancestorPdgCode = 0;
        if (track.has_mcParticle()) {
          const auto mcParticle = track.template mcParticle_as<aod::McParticles>();
          if (const auto found = mRoles.find(mcParticle.globalIndex()); found != mRoles.end()) {
            role = found->second;
          }
          pdgCode = mcParticle.pdgCode();
          for (const auto& mother : mcParticle.template mothers_as<aod::McParticles>()) {
            motherPdgCode = mother.pdgCode();
            break;
          }
          isPhysicalPrimary = mcParticle.isPhysicalPrimary();
          ptMC = mcParticle.pt();
          productionRadius = std::hypot(mcParticle.vx(), mcParticle.vy());
          mcKey = dataframeKey(mDataframe, mcParticle.globalIndex());
          const auto ancestor = mcParticles.rawIteratorAt(chainStart(mcParticles, mcParticle.globalIndex()));
          ancestorPdgCode = ancestor.pdgCode();
          ancestorPtMC = ancestor.pt();
        }
        if (!preselectTrack(track)) {
          continue;
        }
        histos.fill(HIST("hTracks"), role, kPreselected, track.pt());
        histos.fill(HIST("hTrackTypes"), role, trackType(DoubleOmegaBuilderHelper::detectorMap(track)), track.pt());
        if (keep(role)) {
          histos.fill(HIST("hTracks"), role, kStored, track.pt());
          fillTrack(collision, track, role, pdgCode, motherPdgCode, isPhysicalPrimary, ptMC, productionRadius, mcKey,
                    ancestorPdgCode, ancestorPtMC);
        }
      }
    }

    // Generated daughters (efficiency denominator)
    for (const auto& [id, role] : mRoles) {
      const auto particle = mcParticles.rawIteratorAt(id);
      if (!mAcceptedMcCollisions.contains(particle.mcCollisionId()) || std::abs(particle.eta()) > genEtaMax) {
        continue;
      }
      histos.fill(HIST("hGenerated"), role, particle.pt());
      histos.fill(HIST("hGeneratedAncestorPt"), role, particle.pt(), mcParticles.rawIteratorAt(chainStart(mcParticles, id)).pt());
    }

    // Generated chain starts: the MC pT shape of the double Omegas and of the primary hadrons
    for (const auto& particle : mcParticles) {
      const int index = species(particle.pdgCode());
      if (index < 0 || (index != kSpeciesDoubleOmega && !particle.isPhysicalPrimary()) ||
          !mAcceptedMcCollisions.contains(particle.mcCollisionId()) || std::abs(particle.y()) > ancestorRapidityMax) {
        continue;
      }
      histos.fill(HIST("hGeneratedAncestors"), index, particle.pt());
    }
  }
  PROCESS_SWITCH(doubleOmegaTrackIndexSkimCreator, processMC, "Store the tracks of MC with their role (signal: double-Omega daughters, background downsampled)", true);

  // ---------------------------------------------------------------------------------------------
  // V0 and cascade candidates

  // nSigma of a prong: kFeatTpcNSigmaPr ... kFeatTofNSigmaKa of the track features
  static constexpr int kNProngNSigmas = kFeatTofNSigmaKa - kFeatTpcNSigmaPr + 1;

  // Track information used by the training sample of the V0 and cascade selection (from the track-BDT features)
  struct ProngInfo {
    float dcaXY = -999.f;
    float dcaZ = -999.f;
    float dcaXYSig = -999.f;
    float dcaZSig = -999.f;
    float radiusIU = -999.f; // transverse radius of the innermost update (cm)
    uint8_t itsClusterMap = 0;
    int16_t tpcNClsCrossedRows = -999;
    std::array<float, kNProngNSigmas> nSigma{-999.f, -999.f, -999.f, -999.f, -999.f, -999.f}; // TPC p, pi, K; TOF p, pi, K
    float bdtScore = -999.f;                                                                  // of the species of the pool: log(sum of p of its classes / p_background)
  };
  struct PoolTrack {
    int64_t id = -1;
    std::array<float, 3> momentum{};
    ProngInfo prong;
  };
  // Tracks of a collision selected by the BDT, per class and charge ([0] negative, [1] positive)
  using Pools = std::array<std::array<std::vector<PoolTrack>, 2>, kNTrackClasses>;

  struct StoredV0 {
    int64_t index = -1; // handle of the V0 returned by the V0 callback of pairPools (processCandidates: row of DOmegaV0s)
    int64_t pionId = -1;
    int8_t sign = 0;
    std::array<float, 3> momentum{};
  };

  static constexpr float MinProbability = 1.e-12f;

  // Score of the selection from the probabilities of the model outputs: log(p / p_background), the raw margin of
  // the class minus the one of the background. Species score (stored as BdtScore of the prongs): the same with the
  // sum of the probabilities of its classes.
  static float mlScore(float probability, float background)
  {
    return std::log(std::max(probability, MinProbability)) - std::log(std::max(background, MinProbability));
  }

  template <class TCollision, class TTracks>
  Pools fillPools(TCollision const& collision, TTracks const& /*tracks*/, aod::TrackAssoc const& trackIndices)
  {
    Pools pools;
    std::array<float, kNTrackFeatures> features{};
    std::vector<float> inputs(mlFeatureIndices.size());

    const auto trackIndicesThisCollision = trackIndices.sliceBy(trackIndicesPerCollision, collision.globalIndex());
    for (const auto& trackIndex : trackIndicesThisCollision) {
      const auto track = trackIndex.template track_as<TTracks>();
      if (!preselectTrack(track)) {
        continue;
      }
      computeTrackFeatures(collision, track, static_cast<o2::base::Propagator::MatCorrType>(cfgMaterialCorrection.value), features);
      for (std::size_t iInput = 0; iInput < mlFeatureIndices.size(); ++iInput) {
        inputs[iInput] = features[mlFeatureIndices[iInput]];
      }
      const auto scores = mlResponse.getModelOutput(inputs, 0);
      histos.fill(HIST("Candidates/hCounts"), kCountTracks);
      const int type = trackType(DoubleOmegaBuilderHelper::detectorMap(track));
      histos.fill(HIST("Candidates/hPoolTrackTypes"), -1, type, track.pt());
      const int iCharge = track.sign() > 0 ? 1 : 0;
      std::array<float, kNProngNSigmas> nSigma{};
      std::copy_n(features.begin() + kFeatTpcNSigmaPr, kNProngNSigmas, nSigma.begin());
      const float background = scores[candOpts.backgroundIndex];
      for (int iOutput = 0; iOutput < candOpts.nClasses; ++iOutput) {
        if (iOutput != candOpts.backgroundIndex) {
          histos.fill(HIST("Candidates/hClassScores"), iOutput, mlScore(scores[iOutput], background));
        }
      }
      for (int iClass = 0; iClass < kNTrackClasses; ++iClass) {
        // The track joins the pool of the species if any of its classes passes its own threshold
        bool selected = false;
        float probability = 0.f;
        for (const int iOutput : mlSpeciesOutputs[iClass]) {
          probability += scores[iOutput];
          if (mlScore(scores[iOutput], background) > mlThreshold[iOutput]) {
            selected = true;
            histos.fill(HIST("Candidates/hClassesSelected"), iOutput, track.pt());
          }
        }
        if (!selected) {
          continue;
        }
        const ProngInfo prong{features[kFeatDcaXY], features[kFeatDcaZ], features[kFeatDcaXYSig], features[kFeatDcaZSig],
                              static_cast<float>(std::hypot(track.x(), track.y())), track.itsClusterMap(), static_cast<int16_t>(track.tpcNClsCrossedRows()),
                              nSigma, mlScore(probability, background)};
        pools[iClass][iCharge].push_back({track.globalIndex(), {track.px(), track.py(), track.pz()}, prong});
        histos.fill(HIST("Candidates/hCounts"), kCountProtons + iClass);
        histos.fill(HIST("Candidates/hPools"), 2 * iClass + 1 - iCharge, track.pt());
        histos.fill(HIST("Candidates/hPoolTrackTypes"), 2 * iClass + 1 - iCharge, type, track.pt());
      }
    }
    return pools;
  }

  // Pairing of the pools, with the mass windows from the momenta at the innermost update.
  // onV0(sign, proton, pion, massIU) -> std::optional<int64_t>: handle of the V0 (StoredV0::index), nullopt if it
  //   is dropped (then not used for the cascades);
  // onCascade(v0, kaon, omegaSign, massIU) -> bool: the cascade is kept.
  template <class OnV0, class OnCascade>
  void pairPools(Pools const& pools, OnV0 const& onV0, OnCascade const& onCascade)
  {
    constexpr auto MassLambda = o2::constants::physics::MassLambda0;
    constexpr auto MassOmega = o2::constants::physics::MassOmegaMinus;
    std::vector<StoredV0> v0s;

    // Lambda: p pi-, anti-Lambda: pbar pi+
    for (const int8_t sign : {int8_t{1}, int8_t{-1}}) {
      const auto& protons = pools[kClassProton][sign > 0 ? 1 : 0];
      const auto& pions = pools[kClassPion][sign > 0 ? 0 : 1];
      for (const auto& proton : protons) {
        for (const auto& pion : pions) {
          const auto momentum = RecoDecay::pVec(proton.momentum, pion.momentum);
          const float mass = RecoDecay::m(std::array{proton.momentum, pion.momentum}, std::array{o2::constants::physics::MassProton, o2::constants::physics::MassPionCharged});
          if (candOpts.lambdaMassWindow >= 0.f && std::abs(mass - MassLambda) > candOpts.lambdaMassWindow) {
            continue;
          }
          histos.fill(HIST("Candidates/hMassLambda"), RecoDecay::pt(momentum), sign, mass);
          const auto index = onV0(sign, proton, pion, mass);
          if (!index) {
            continue;
          }
          histos.fill(HIST("Candidates/hCounts"), kCountV0s);
          ++mNCandidates;
          v0s.push_back({*index, pion.id, sign, momentum});
        }
      }
    }

    // Omega-: Lambda K-, Omega+: anti-Lambda K+; the bachelor has the charge of the pion of the V0
    for (const auto& v0 : v0s) {
      const int8_t omegaSign = -v0.sign;
      for (const auto& kaon : pools[kClassKaon][omegaSign > 0 ? 1 : 0]) {
        if (kaon.id == v0.pionId) {
          continue;
        }
        const float mass = RecoDecay::m(std::array{v0.momentum, kaon.momentum}, std::array{MassLambda, o2::constants::physics::MassKaonCharged});
        if (candOpts.omegaMassWindow >= 0.f && std::abs(mass - MassOmega) > candOpts.omegaMassWindow) {
          continue;
        }
        histos.fill(HIST("Candidates/hMassOmega"), RecoDecay::pt(RecoDecay::pVec(v0.momentum, kaon.momentum)), omegaSign, mass);
        if (onCascade(v0, kaon, omegaSign, mass)) {
          histos.fill(HIST("Candidates/hCounts"), kCountCascades);
          ++mNCandidates;
        }
      }
    }
  }

  // ---------------------------------------------------------------------------------------------
  // Features of the V0s and cascades: the columns of DOmegaV0CascTrain and the derived features of the training
  // (skim_v0_casc_ml/common.py), the same for the training sample and for the candidate BDTs

  enum ProngFeature : uint8_t {
    kProngDcaXY = 0,
    kProngDcaZ,
    kProngDcaXYSig,
    kProngDcaZSig,
    kProngRadiusIU,
    kProngItsClusterMap,
    kProngTpcNClsCrossedRows,
    kProngTpcNSigmaPr, // the nSigma, in the order of ProngInfo::nSigma
    kProngTpcNSigmaPi,
    kProngTpcNSigmaKa,
    kProngTofNSigmaPr,
    kProngTofNSigmaPi,
    kProngTofNSigmaKa,
    kProngBdtScore,
    kNProngFeatures
  };
  static_assert(kProngBdtScore - kProngTpcNSigmaPr == kNProngNSigmas, "nSigma of ProngInfo and ProngFeature");
  static constexpr std::array<const char*, kNProngFeatures> ProngFeatureNames{
    "DcaXY", "DcaZ", "DcaXYSig", "DcaZSig", "RadiusIU", "ItsClusterMap", "TpcNClsCrossedRows",
    "TpcNSigmaPr", "TpcNSigmaPi", "TpcNSigmaKa", "TofNSigmaPr", "TofNSigmaPi", "TofNSigmaKa", "BdtScore"};
  enum Prong : uint8_t {
    kProngProton = 0,
    kProngPion,
    kProngKaon,
    kNProngs
  };
  static constexpr std::array<const char*, kNProngs> ProngNames{"Proton", "Pion", "Kaon"};

  enum CandidateFeature : uint8_t {
    kCandPt = 0,
    kCandEta,
    kCandSign,
    kCandMass,
    kCandMassXi,
    kCandV0Radius,
    kCandV0DcaDaughters,
    kCandV0Pt,
    kCandV0MassFit,
    kCandV0MassK0s,
    kCandV0CosPA,
    kCandV0DcaToPV,
    kCandCascRadius,
    kCandCascDcaDaughters,
    kCandV0CosPAToCasc,
    kCandV0DcaToCasc,
    kCandV0DecayLengthFromCasc,
    kCandV0CtFromCasc,
    kCandCascCosPA,
    kCandCascDcaToPV,
    kCandProtonRadiusIUFromV0, // derived: radius of the innermost update - decay radius
    kCandPionRadiusIUFromV0,
    kCandKaonRadiusIUFromCasc,
    kCandV0RadiusFromCasc,
    kCandProngs // then kNProngs x kNProngFeatures, see prongFeature
  };
  static constexpr int kNCandidateFeatures = kCandProngs + static_cast<int>(kNProngs) * static_cast<int>(kNProngFeatures);
  static constexpr std::array<const char*, kCandProngs> CandidateFeatureNames{
    "fPt", "fEta", "fSign", "fMass", "fMassXi",
    "fV0Radius", "fV0DcaDaughters", "fV0Pt", "fV0MassFit", "fV0MassK0s", "fV0CosPA", "fV0DcaToPV",
    "fCascRadius", "fCascDcaDaughters", "fV0CosPAToCasc", "fV0DcaToCasc", "fV0DecayLengthFromCasc", "fV0CtFromCasc", "fCascCosPA", "fCascDcaToPV",
    "fProtonRadiusIUFromV0", "fPionRadiusIUFromV0", "fKaonRadiusIUFromCasc", "fV0RadiusFromCasc"};
  using CandidateFeatures = std::array<float, kNCandidateFeatures>;

  static constexpr int prongFeature(int prong, int feature) { return kCandProngs + prong * kNProngFeatures + feature; }

  // Indices of the model inputs in CandidateFeatures; fatal for unknown names
  static std::vector<int> candidateFeatureIndices(std::vector<std::string> const& names)
  {
    std::vector<int> indices;
    for (const auto& name : names) {
      int index = -1;
      for (int feature = 0; feature < kCandProngs && index < 0; ++feature) {
        if (name == CandidateFeatureNames[feature]) {
          index = feature;
        }
      }
      for (int prong = 0; prong < kNProngs && index < 0; ++prong) {
        for (int feature = 0; feature < kNProngFeatures && index < 0; ++feature) {
          if (name == std::string("f") + ProngNames[prong] + ProngFeatureNames[feature]) {
            index = prongFeature(prong, feature);
          }
        }
      }
      if (index < 0) {
        LOG(fatal) << "Unknown V0/cascade feature " << name << " (columns of DOmegaV0CascTrain and derived features, see CandidateFeature)";
      }
      indices.push_back(index);
    }
    return indices;
  }

  // Lambda of the pairing, fitted at the decay vertex
  struct FittedV0 {
    int8_t sign = 0; // +1 Lambda, -1 anti-Lambda
    BuiltLambdaCandidate lambda;
    PoolTrack const* proton = nullptr;
    PoolTrack const* pion = nullptr;
  };

  // Features of a V0 (omega, kaon: nullptr) or of a cascade (sign: of the Omega); -999 if not defined
  template <class C>
  static CandidateFeatures candidateFeatures(C const& collision, int8_t sign, FittedV0 const& v0, BuiltOmegaCandidate const* omega = nullptr, PoolTrack const* kaon = nullptr)
  {
    constexpr float Undefined = -999.f;
    CandidateFeatures f;
    f.fill(Undefined);
    const auto& lambda = v0.lambda;
    const std::array<float, 3> primaryVertex{collision.posX(), collision.posY(), collision.posZ()};
    const std::array<float, 3> lambdaMomentum{lambda.candidate.px, lambda.candidate.py, lambda.candidate.pz};
    f[kCandSign] = sign;
    f[kCandV0Radius] = std::hypot(lambda.decayVertex[0], lambda.decayVertex[1]);
    f[kCandV0DcaDaughters] = lambda.dcaDaughters;
    f[kCandV0Pt] = RecoDecay::pt(lambdaMomentum);
    f[kCandV0MassFit] = lambda.candidate.mass;
    f[kCandV0MassK0s] = lambda.massK0s;
    f[kCandV0CosPA] = RecoDecay::cpa(primaryVertex, lambda.decayVertex, lambdaMomentum);
    f[kCandV0DcaToPV] = RecoDecay::impParXY(primaryVertex, lambda.decayVertex, lambdaMomentum);
    f[kCandPt] = f[kCandV0Pt];
    f[kCandEta] = RecoDecay::eta(lambdaMomentum);
    f[kCandMass] = lambda.candidate.mass;
    if (omega != nullptr) {
      const std::array<float, 3> cascadeVertex{omega->x, omega->y, omega->z};
      const std::array<float, 3> omegaMomentum{omega->px, omega->py, omega->pz};
      f[kCandCascRadius] = std::hypot(omega->x, omega->y);
      f[kCandCascDcaDaughters] = omega->dcaDaughters;
      f[kCandV0CosPAToCasc] = RecoDecay::cpa(cascadeVertex, lambda.decayVertex, lambdaMomentum);
      const auto lineToCasc = RecoDecay::crossProd(std::array{lambda.decayVertex[0] - cascadeVertex[0], lambda.decayVertex[1] - cascadeVertex[1], lambda.decayVertex[2] - cascadeVertex[2]}, lambdaMomentum);
      f[kCandV0DcaToCasc] = RecoDecay::sqrtSumOfSquares(lineToCasc[0], lineToCasc[1], lineToCasc[2]) / RecoDecay::p(lambdaMomentum);
      f[kCandV0DecayLengthFromCasc] = RecoDecay::distance(cascadeVertex, lambda.decayVertex);
      f[kCandV0CtFromCasc] = f[kCandV0DecayLengthFromCasc] * o2::constants::physics::MassLambda0 / RecoDecay::p(lambdaMomentum);
      f[kCandCascCosPA] = RecoDecay::cpa(primaryVertex, cascadeVertex, omegaMomentum);
      f[kCandCascDcaToPV] = RecoDecay::impParXY(primaryVertex, cascadeVertex, omegaMomentum);
      f[kCandPt] = RecoDecay::pt(omegaMomentum);
      f[kCandEta] = RecoDecay::eta(omegaMomentum);
      f[kCandMass] = omega->massOmega;
      f[kCandMassXi] = omega->massXi;
    }
    for (const auto& [prong, info] : {std::pair{kProngProton, v0.proton->prong}, std::pair{kProngPion, v0.pion->prong},
                                      std::pair{kProngKaon, kaon != nullptr ? kaon->prong : ProngInfo{}}}) { // -999 for the V0s
      float* out = f.data() + prongFeature(prong, 0);
      out[kProngDcaXY] = info.dcaXY;
      out[kProngDcaZ] = info.dcaZ;
      out[kProngDcaXYSig] = info.dcaXYSig;
      out[kProngDcaZSig] = info.dcaZSig;
      out[kProngRadiusIU] = info.radiusIU;
      out[kProngItsClusterMap] = info.itsClusterMap;
      out[kProngTpcNClsCrossedRows] = info.tpcNClsCrossedRows;
      std::copy(info.nSigma.begin(), info.nSigma.end(), out + kProngTpcNSigmaPr);
      out[kProngBdtScore] = info.bdtScore;
    }
    // Derived features, -999 if a term is not defined (as add_derived_features of the training)
    const auto difference = [&](int first, int second) { return f[first] > Undefined + 1.f && f[second] > Undefined + 1.f ? f[first] - f[second] : Undefined; };
    f[kCandProtonRadiusIUFromV0] = difference(prongFeature(kProngProton, kProngRadiusIU), kCandV0Radius);
    f[kCandPionRadiusIUFromV0] = difference(prongFeature(kProngPion, kProngRadiusIU), kCandV0Radius);
    f[kCandKaonRadiusIUFromCasc] = difference(prongFeature(kProngKaon, kProngRadiusIU), kCandCascRadius);
    f[kCandV0RadiusFromCasc] = difference(kCandV0Radius, kCandCascRadius);
    return f;
  }

  // Raw score (logit of the probability of the signal, output 1) of a candidate BDT
  float candidateScore(o2::analysis::MlResponse<float>& response, std::vector<int> const& indices, CandidateFeatures const& features)
  {
    mCandidateInputs.resize(indices.size());
    for (std::size_t iInput = 0; iInput < indices.size(); ++iInput) {
      mCandidateInputs[iInput] = features[indices[iInput]];
    }
    constexpr float Epsilon = 1.e-7f;
    const float probability = std::clamp(response.getModelOutput(mCandidateInputs, 0)[1], Epsilon, 1.f - Epsilon);
    return std::log(probability / (1.f - probability));
  }
  std::vector<float> mCandidateInputs;

  // V0 of processCandidates
  struct CandidateV0 {
    FittedV0 fitted;
    float score = -999.f; // Lambda BDT, -999 if not applied
    int64_t row = -1;     // row of DOmegaV0s, -1 if not stored (yet)
  };

  // DOmegaV0s and DOmegaCascades of a collision (and their scores, DOmegaV0Mls and DOmegaCascadeMls). With the
  // candidate BDTs, the V0s and cascades are fitted (as in processCandidatesTrainingMC) and selected; a V0 not
  // selected is stored if a selected cascade uses it.
  template <class C, class T>
  void buildCandidates(C const& collision, T const& tracks, Pools const& pools)
  {
    const bool applyLambdaMl = candMlOpts.applyLambdaMl;
    const bool applyOmegaMl = candMlOpts.applyOmegaMl;
    std::vector<CandidateV0> v0s;
    const auto storeV0 = [&](CandidateV0& v0) {
      if (v0.row < 0) {
        const auto& fitted = v0.fitted;
        v0Table(collision.globalIndex(), fitted.sign > 0 ? fitted.proton->id : fitted.pion->id, fitted.sign > 0 ? fitted.pion->id : fitted.proton->id, fitted.sign);
        v0MlTable(v0.score);
        v0.row = v0Table.lastIndex();
        histos.fill(HIST("Candidates/hCounts"), kCountV0sStored);
      }
      return v0.row;
    };
    pairPools(
      pools,
      [&](int8_t sign, PoolTrack const& proton, PoolTrack const& pion, float) -> std::optional<int64_t> {
        CandidateV0 v0{.fitted = {.sign = sign, .lambda = {}, .proton = &proton, .pion = &pion}, .score = -999.f, .row = -1};
        if ((applyLambdaMl || applyOmegaMl) &&
            !helper.buildLambda<true>(collision, tracks.rawIteratorAt(sign > 0 ? proton.id : pion.id), tracks.rawIteratorAt(sign > 0 ? pion.id : proton.id), static_cast<int8_t>(-sign), v0.fitted.lambda)) {
          return std::nullopt;
        }
        bool selected = true;
        if (applyLambdaMl) {
          v0.score = candidateScore(lambdaMl, lambdaMlFeatureIndices, candidateFeatures(collision, sign, v0.fitted));
          selected = v0.score > candMlOpts.lambdaThreshold;
        }
        if (!selected && candMlOpts.cascadesFromSelectedV0s) {
          return std::nullopt;
        }
        v0s.push_back(v0);
        if (selected) {
          storeV0(v0s.back());
        }
        return static_cast<int64_t>(v0s.size() - 1);
      },
      [&](StoredV0 const& stored, PoolTrack const& kaon, int8_t omegaSign, float) {
        auto& v0 = v0s[stored.index];
        float score = -999.f;
        if (applyOmegaMl) {
          BuiltOmegaCandidate omega;
          if (!helper.buildOmegaFromLambda<true>(v0.fitted.lambda, tracks.rawIteratorAt(kaon.id), kaon.prong.dcaXY, omega)) {
            return false;
          }
          score = candidateScore(omegaMl, omegaMlFeatureIndices, candidateFeatures(collision, omegaSign, v0.fitted, &omega, &kaon));
          if (score <= candMlOpts.omegaThreshold) {
            return false;
          }
        }
        cascadeTable(collision.globalIndex(), storeV0(v0), kaon.id, omegaSign);
        cascadeMlTable(score);
        return true;
      });
  }

  static double elapsedMs(std::chrono::steady_clock::time_point const& start)
  {
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
  }

  void processCandidates(Collisions const& collisions, TracksData const& tracks, aod::TrackAssoc const& trackIndices, aod::BCsWithTimestamps const&)
  {
    const auto start = std::chrono::steady_clock::now();
    mStageTime.fill(0.);
    mNCandidates = 0;
    for (const auto& collision : collisions) {
      if (!acceptCollision<true>(collision)) {
        continue;
      }
      const auto startBdt = std::chrono::steady_clock::now();
      const auto pools = fillPools(collision, tracks, trackIndices);
      mStageTime[kStageBdt] += elapsedMs(startBdt);
      const auto startPairing = std::chrono::steady_clock::now();
      buildCandidates(collision, tracks, pools);
      mStageTime[kStagePairing] += elapsedMs(startPairing);
    }
    mStageTime[kStageTotal] = elapsedMs(start);
    for (int stage = 0; stage < kNTimingStages; ++stage) {
      histos.fill(HIST("Candidates/Timing/hStages"), stage, mStageTime[stage]);
      histos.fill(HIST("Candidates/Timing/hTotals"), stage + 1, mStageTime[stage] / 1000.);
    }
    histos.fill(HIST("Candidates/Timing/hTotals"), 0);
    histos.fill(HIST("Candidates/Timing/hTotalVsTracks"), tracks.size(), mStageTime[kStageTotal]);
    histos.fill(HIST("Candidates/Timing/hTotalVsCandidates"), mNCandidates, mStageTime[kStageTotal]);
  }
  PROCESS_SWITCH(doubleOmegaTrackIndexSkimCreator, processCandidates, "V0 and cascade candidates (DOmegaV0s, DOmegaCascades) from the tracks selected by the track BDT, data or MC", false);

  // ---------------------------------------------------------------------------------------------
  // Training sample of the V0 and cascade selection

  // Origin of a true Lambda or Omega (Origin, OriginV0 columns)
  enum CandidateOrigin : uint8_t {
    kOriginBackground = 0,    // not a true Lambda (Omega) of the sign of the candidate
    kOriginDoubleOmega,       // Omega from a double Omega, Lambda from its Omega
    kOriginDoubleOmegaDirect, // Lambda directly from a double Omega
    kOriginPrimary,           // physical primary
    kOriginWeakDecay,         // weak-decay secondary (e.g. Lambda from a Xi or an Omega)
    kOriginOtherSecondary,    // other secondary (material)
    kNCandidateOrigins
  };
  static constexpr std::array<const char*, kNCandidateOrigins> CandidateOriginLabels{
    "Background", "From #Omega#Omega", "Direct from #Omega#Omega", "Primary", "Weak decay", "Other secondary"};

  // Candidates/hTraining
  enum TrainingStage : uint8_t {
    kStageV0Paired = 0,
    kStageV0Fitted,
    kStageV0Stored,
    kStageCascadePaired,
    kStageCascadeSampled, // downsampled before the fit
    kStageCascadeStored,  // fitted
    kNTrainingStages
  };
  static constexpr std::array<const char*, kNTrainingStages> TrainingStageLabels{
    "V0 paired", "V0 fitted", "V0 stored", "Cascade paired", "Cascade sampled", "Cascade fitted (stored)"};

  struct McMatch {
    int64_t id = -1; // true Lambda or Omega, -1 if not true
    uint8_t origin = kOriginBackground;
    int motherPdgCode = 0;
    float ptMC = -999.f;
    float decayRadiusMC = -999.f;
    float doubleOmegaDecayLength = -999.f;
    float doubleOmegaCt = -999.f;
    float doubleOmegaPt = -999.f;
  };

  // Proper decay length (L m / p) of an MC particle, from the production vertex of a daughter
  template <class McParticle>
  static float properDecayLength(McParticle const& particle, McParticle const& daughter)
  {
    const double length = RecoDecay::sqrtSumOfSquares(daughter.vx() - particle.vx(), daughter.vy() - particle.vy(), daughter.vz() - particle.vz());
    const double mass = std::sqrt(std::max(0., static_cast<double>(particle.e()) * particle.e() - static_cast<double>(particle.p()) * particle.p()));
    return particle.p() > 0.f ? static_cast<float>(length * mass / particle.p()) : -999.f;
  }

  // Double-Omega ancestor of an MC particle (-1: none or no MC particle)
  static int64_t doubleOmegaAncestor(aod::McParticles const& mcParticles, int64_t id)
  {
    for (int depth = 0; depth < kMaxChainDepth && id >= 0; ++depth) {
      id = firstMother(mcParticles, id);
      if (id >= 0 && std::abs(mcParticles.rawIteratorAt(id).pdgCode()) == kDoubleOmegaPdg) {
        return id;
      }
    }
    return -1;
  }

  // NDaughtersFromDoubleOmega and NDoubleOmegas of a candidate, from the double-Omega ancestors of its prongs
  struct DoubleOmegaContent {
    uint8_t nDaughters = 0;
    uint8_t nDoubleOmegas = 0;
  };
  template <std::size_t N>
  static DoubleOmegaContent doubleOmegaContent(std::array<int64_t, N> const& ancestors)
  {
    DoubleOmegaContent content;
    for (std::size_t i = 0; i < N; ++i) {
      if (ancestors[i] < 0) {
        continue;
      }
      ++content.nDaughters;
      if (std::find(ancestors.begin(), ancestors.begin() + i, ancestors[i]) == ancestors.begin() + i) {
        ++content.nDoubleOmegas;
      }
    }
    return content;
  }

  // Common mother of the MC particles a and b (-1: no MC particle) if they and the mother have the given PDG codes.
  // The decay radius is the production radius of a.
  static McMatch matchMother(aod::McParticles const& mcParticles, int64_t idA, int pdgA, int64_t idB, int pdgB, int pdgMother)
  {
    McMatch match;
    if (idA < 0 || idB < 0 || mcParticles.rawIteratorAt(idA).pdgCode() != pdgA || mcParticles.rawIteratorAt(idB).pdgCode() != pdgB) {
      return match;
    }
    const int64_t motherId = firstMother(mcParticles, idA);
    if (motherId < 0 || motherId != firstMother(mcParticles, idB) || mcParticles.rawIteratorAt(motherId).pdgCode() != pdgMother) {
      return match;
    }
    const auto particle = mcParticles.rawIteratorAt(motherId);
    const auto daughter = mcParticles.rawIteratorAt(idA);
    match.id = motherId;
    match.ptMC = particle.pt();
    match.decayRadiusMC = std::hypot(daughter.vx(), daughter.vy());

    // Double-Omega ancestor: the mother, or the mother of the Omega of a Lambda
    const bool isLambda = std::abs(pdgMother) == PDG_t::kLambda0;
    int64_t childId = motherId;
    int64_t parentId = firstMother(mcParticles, motherId);
    if (parentId >= 0) {
      match.motherPdgCode = mcParticles.rawIteratorAt(parentId).pdgCode();
    }
    const bool viaOmega = isLambda && parentId >= 0 && std::abs(match.motherPdgCode) == PDG_t::kOmegaMinus;
    if (viaOmega) {
      childId = parentId;
      parentId = firstMother(mcParticles, parentId);
    }
    if (parentId >= 0 && std::abs(mcParticles.rawIteratorAt(parentId).pdgCode()) == kDoubleOmegaPdg) {
      const auto doubleOmega = mcParticles.rawIteratorAt(parentId);
      const auto child = mcParticles.rawIteratorAt(childId);
      match.origin = (isLambda && !viaOmega) ? kOriginDoubleOmegaDirect : kOriginDoubleOmega;
      match.doubleOmegaDecayLength = RecoDecay::sqrtSumOfSquares(child.vx() - doubleOmega.vx(), child.vy() - doubleOmega.vy(), child.vz() - doubleOmega.vz());
      match.doubleOmegaCt = properDecayLength(doubleOmega, child);
      match.doubleOmegaPt = doubleOmega.pt();
    } else if (particle.isPhysicalPrimary()) {
      match.origin = kOriginPrimary;
    } else {
      match.origin = particle.getProcess() == 4 ? kOriginWeakDecay : kOriginOtherSecondary; // 4: TMCProcess::kPDecay
    }
    return match;
  }

  static int64_t mcParticleId(TracksMC const& tracks, int64_t trackId)
  {
    const auto track = tracks.rawIteratorAt(trackId);
    return track.has_mcParticle() ? track.mcParticleId() : -1;
  }

  // Origin-dependent downsampling of the training sample
  bool keepCandidate(uint8_t origin)
  {
    switch (origin) {
      case kOriginBackground:
        return mUniform(mRandom) < trainOpts.fractionBackground;
      case kOriginDoubleOmega:
      case kOriginDoubleOmegaDirect:
        return true;
      default:
        return mUniform(mRandom) < trainOpts.fractionNotFromDoubleOmega;
    }
  }

  // Lambda of the pairing with its MC truth (for the cascades)
  struct TrainingV0 {
    FittedV0 fitted;
    McMatch match;
  };

  // Prong columns of DOmegaV0CascTrain, in order
  static auto prongColumns(CandidateFeatures const& f, int prong)
  {
    const float* in = f.data() + prongFeature(prong, 0);
    return std::make_tuple(in[kProngDcaXY], in[kProngDcaZ], in[kProngDcaXYSig], in[kProngDcaZSig], in[kProngRadiusIU],
                           static_cast<uint8_t>(in[kProngItsClusterMap]), static_cast<int16_t>(in[kProngTpcNClsCrossedRows]),
                           in[kProngTpcNSigmaPr], in[kProngTpcNSigmaPi], in[kProngTpcNSigmaKa], in[kProngTofNSigmaPr], in[kProngTofNSigmaPi], in[kProngTofNSigmaKa],
                           in[kProngBdtScore]);
  }

  template <class C>
  void writeTrainingRow(C const& collision, int8_t sign, TrainingV0 const& v0, float massIU, McMatch const& match, DoubleOmegaContent const& content,
                        BuiltOmegaCandidate const* omega = nullptr, PoolTrack const* kaon = nullptr)
  {
    const auto f = candidateFeatures(collision, sign, v0.fitted, omega, kaon);
    const uint32_t detectorMap = omega != nullptr ? omega->daughterDetectorMap : v0.fitted.lambda.daughterDetectorMap;
    const auto columns = std::tuple_cat(
      std::make_tuple(omega != nullptr, sign, f[kCandPt], f[kCandEta], massIU, f[kCandMass], f[kCandMassXi], static_cast<uint16_t>(collision.numContrib()),
                      f[kCandV0Radius], f[kCandV0DcaDaughters], f[kCandV0Pt], f[kCandV0MassFit], f[kCandV0MassK0s], f[kCandV0CosPA], f[kCandV0DcaToPV],
                      f[kCandCascRadius], f[kCandCascDcaDaughters], f[kCandV0CosPAToCasc], f[kCandV0DcaToCasc], f[kCandV0DecayLengthFromCasc], f[kCandV0CtFromCasc],
                      f[kCandCascCosPA], f[kCandCascDcaToPV]),
      prongColumns(f, kProngProton), prongColumns(f, kProngPion), prongColumns(f, kProngKaon),
      std::make_tuple(static_cast<uint16_t>(detectorMap), v0.match.id >= 0, match.id >= 0, v0.match.origin, match.origin,
                      match.motherPdgCode, match.ptMC, match.decayRadiusMC, match.doubleOmegaDecayLength, match.doubleOmegaCt, match.doubleOmegaPt,
                      content.nDaughters, content.nDoubleOmegas,
                      match.id >= 0 ? dataframeKey(mDataframe, match.id) : int64_t{-1}));
    std::apply([&](auto const&... values) { v0CascTrainTable(values...); }, columns);
  }

  // Same pairing as processCandidates; the V0s and cascades are fitted (no selection) and stored with the MC truth
  void processCandidatesTrainingMC(CollisionsMC const& collisions, TracksMC const& tracks, aod::TrackAssoc const& trackIndices, aod::McParticles const& mcParticles, aod::BCsWithTimestamps const&)
  {
    ++mDataframe;
    mNCandidates = 0;
    mAcceptedMcCollisions.clear();
    std::vector<TrainingV0> v0s;
    std::unordered_map<int64_t, int64_t> ancestors; // track -> double-Omega ancestor of its MC particle
    const auto ancestorOf = [&](int64_t trackId) {
      const auto [entry, isNew] = ancestors.try_emplace(trackId, -1);
      if (isNew) {
        entry->second = doubleOmegaAncestor(mcParticles, mcParticleId(tracks, trackId));
      }
      return entry->second;
    };
    for (const auto& collision : collisions) {
      if (!acceptCollision<true>(collision)) {
        continue;
      }
      if (collision.has_mcCollision()) {
        mAcceptedMcCollisions.insert(collision.mcCollisionId());
      }
      const auto pools = fillPools(collision, tracks, trackIndices);
      v0s.clear();
      pairPools(
        pools,
        [&](int8_t sign, PoolTrack const& proton, PoolTrack const& pion, float massIU) -> std::optional<int64_t> {
          TrainingV0 v0{.fitted = {.sign = sign, .lambda = {}, .proton = &proton, .pion = &pion}, .match = matchMother(mcParticles, mcParticleId(tracks, proton.id), sign * PDG_t::kProton, mcParticleId(tracks, pion.id), -sign * PDG_t::kPiPlus, sign * PDG_t::kLambda0)};
          const float ptIU = RecoDecay::pt(RecoDecay::pVec(proton.momentum, pion.momentum));
          histos.fill(HIST("Candidates/hTraining"), v0.match.origin, kStageV0Paired, ptIU);
          const auto posTrack = tracks.rawIteratorAt(sign > 0 ? proton.id : pion.id);
          const auto negTrack = tracks.rawIteratorAt(sign > 0 ? pion.id : proton.id);
          if (!helper.buildLambda<true>(collision, posTrack, negTrack, static_cast<int8_t>(-sign), v0.fitted.lambda)) {
            return std::nullopt;
          }
          histos.fill(HIST("Candidates/hTraining"), v0.match.origin, kStageV0Fitted, ptIU);
          if (keepCandidate(v0.match.origin)) {
            histos.fill(HIST("Candidates/hTraining"), v0.match.origin, kStageV0Stored, ptIU);
            writeTrainingRow(collision, sign, v0, massIU, v0.match, doubleOmegaContent(std::array{ancestorOf(proton.id), ancestorOf(pion.id)}));
          }
          v0s.push_back(v0);
          return static_cast<int64_t>(v0s.size() - 1);
        },
        [&](StoredV0 const& stored, PoolTrack const& kaon, int8_t omegaSign, float massIU) {
          const auto& v0 = v0s[stored.index];
          const auto match = v0.match.id < 0 ? McMatch{} : matchMother(mcParticles, v0.match.id, -omegaSign * PDG_t::kLambda0, mcParticleId(tracks, kaon.id), omegaSign * PDG_t::kKPlus, -omegaSign * PDG_t::kOmegaMinus);
          const float ptIU = RecoDecay::pt(RecoDecay::pVec(stored.momentum, kaon.momentum));
          histos.fill(HIST("Candidates/hTraining"), match.origin, kStageCascadePaired, ptIU);
          if (!keepCandidate(match.origin)) { // before the fit, which is the expensive step
            return false;
          }
          histos.fill(HIST("Candidates/hTraining"), match.origin, kStageCascadeSampled, ptIU);
          BuiltOmegaCandidate omega;
          if (!helper.buildOmegaFromLambda<true>(v0.fitted.lambda, tracks.rawIteratorAt(kaon.id), kaon.prong.dcaXY, omega)) {
            return false;
          }
          histos.fill(HIST("Candidates/hTraining"), match.origin, kStageCascadeStored, ptIU);
          writeTrainingRow(collision, omegaSign, v0, massIU, match, doubleOmegaContent(std::array{ancestorOf(v0.fitted.proton->id), ancestorOf(v0.fitted.pion->id), ancestorOf(kaon.id)}), &omega, &kaon);
          return true;
        });
    }

    // Generated double Omegas of the selected collisions
    for (const auto& particle : mcParticles) {
      if (std::abs(particle.pdgCode()) != kDoubleOmegaPdg || !mAcceptedMcCollisions.contains(particle.mcCollisionId())) {
        continue;
      }
      float ct = -999.f;
      for (const auto& daughter : particle.template daughters_as<aod::McParticles>()) {
        ct = properDecayLength(particle, daughter);
        break;
      }
      histos.fill(HIST("Candidates/hGeneratedDoubleOmega"), particle.pt(), particle.y(), ct);
    }
  }
  PROCESS_SWITCH(doubleOmegaTrackIndexSkimCreator, processCandidatesTrainingMC, "Training sample of the V0 and cascade selection (DOmegaV0CascTrain), MC", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<doubleOmegaTrackIndexSkimCreator>(cfgc)};
}
