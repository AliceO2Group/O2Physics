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
/// \author Paola Vargas Torres  (paola.vargas.torres@cern.ch)
/// \since January 8, 2025
/// \file dedxPidAnalysis.cxx
/// \brief  Analysis to do PID

#include "PWGLF/DataModel/LFStrangenessTables.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/Core/RecoDecay.h"
#include "Common/Core/TrackSelection.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <DataFormatsParameters/GRPMagField.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <TF1.h>
#include <TH2.h>
#include <TH3.h>
#include <TString.h>

#include <cmath>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace constants::physics;

using PIDTracks = soa::Join<
  aod::Tracks, aod::TracksExtra, aod::TrackSelectionExtension, aod::TracksDCA, aod::TrackSelection,
  aod::pidTOFFullPi, aod::pidTOFFullPr, aod::pidTOFFullEl, aod::pidTOFbeta, aod::pidTPCPi, aod::pidTPCPr, aod::pidTPCEl, aod::pidTOFFlags>;

using SelectedCollisions = soa::Join<aod::Collisions, aod::EvSels, aod::TPCMults, aod::PVMults, aod::MultZeqs,
                                     aod::CentFV0As, aod::CentFT0Ms, aod::CentFT0As, aod::CentFT0Cs, o2::aod::BarrelMults>;
using BCsRun3 = soa::Join<aod::BCsWithTimestamps, aod::BcSels, aod::Run3MatchedToBCSparse>;

struct DedxPidAnalysis {

  // dE/dx for all charged particles
  HistogramRegistry registryDeDx{"registryDeDx", {}, OutputObjHandlingPolicy::AnalysisObject, true, true};
  // Constant values
  static constexpr int EtaIntervals = 8;
  static constexpr int ParticlesType = 4;
  static constexpr int CentralityClasses = 10;
  std::array<std::shared_ptr<TH3>, CentralityClasses> hDedxVsMomentumVsCentPos{};
  std::array<std::shared_ptr<TH3>, CentralityClasses> hDedxVsMomentumVsCentNeg{};
  std::array<std::shared_ptr<TH3>, CentralityClasses> hDedxVsMomentumVsCent{};
  std::array<std::shared_ptr<TH3>, ParticlesType> hDedxvsMomentumPos{};
  std::array<std::shared_ptr<TH3>, ParticlesType> hDedxvsMomentumNeg{};
  std::array<std::shared_ptr<TH3>, ParticlesType> hDedxvsMomentum{};
  std::array<std::shared_ptr<TH3>, CentralityClasses + 1> hDedxVspTVsCent{};
  std::array<std::shared_ptr<TH3>, CentralityClasses + 1> hDedxVspTVsCentCh{};
  std::array<std::shared_ptr<TH2>, CentralityClasses + 1> hMomentumVsEtaPos{};
  std::array<std::shared_ptr<TH2>, CentralityClasses + 1> hMomentumVsEtaNeg{};
  std::array<std::shared_ptr<TH2>, CentralityClasses + 1> hMomentumVsEta{};
  std::array<std::shared_ptr<TH2>, CentralityClasses + 1> hpTVsEtaPos{};
  std::array<std::shared_ptr<TH2>, CentralityClasses + 1> hpTVsEtaNeg{};
  std::array<std::shared_ptr<TH2>, CentralityClasses + 1> hpTVsEta{};
  std::array<std::shared_ptr<TH3>, EtaIntervals> hNclFoundTPCPosBefore;
  std::array<std::shared_ptr<TH3>, EtaIntervals> hNclFoundTPCNegBefore;
  std::array<std::shared_ptr<TH3>, EtaIntervals> hNclFoundTPCPosAfter;
  std::array<std::shared_ptr<TH3>, EtaIntervals> hNclFoundTPCNegAfter;
  std::array<std::shared_ptr<TH3>, EtaIntervals> hNclPIDTPCPosBefore;
  std::array<std::shared_ptr<TH3>, EtaIntervals> hNclPIDTPCNegBefore;
  std::array<std::shared_ptr<TH3>, EtaIntervals> hNclPIDTPCPosAfter;
  std::array<std::shared_ptr<TH3>, EtaIntervals> hNclPIDTPCNegAfter;

  bool fillHist = false;

  enum MultSelectionMode : int {
    NoMultiplicity = 0,
    MultFV0A = 1,
    MultFT0M = 2,
    MultFDDM = 3,
    MultTracklets = 4,
    MultTPC = 5,
    MultNTracksPV = 6,
    MultNTracksPVeta1 = 7,
    CentralityFT0C = 8,
    CentralityFT0M = 9,
    CentralityFV0A = 10
  };

  enum V0SelectionMode : int {
    V0TPC = 1,
    V0TOF = 2,
    V0TPCTOF = 3

  };

  enum V0SigmaMode {
    V0NoSigmaCut = 0,
    V0SigmaOnly = 1,
    V0TOFAndSigma = 2
  };

  enum NINELSelectionMode : int {
    NoSelINEL = 1,
    SelINELgt0 = 2,
    SelINELgt1 = 3

  };

  enum NDCAzSelectionMode : int {
    DCAz1 = 1,
    DCAzpT = 2,
  };

  enum MomentumMode : int {
    TpcInnerParam = 1,
    TotalMomentum = 2
  };

  // Event cut labels
  enum EvCutLabel {
    AllEv = 1,
    SelEigth,
    ZVtxCut,
    NoSameBunchPileup,
    GoodZvtxFT0vsPV,
    GoodITS,
    INELgt
  };

  // Track primary label
  enum TrkPriCutLabel {
    AllPri = 1,
    SelectionPrim,
    PhiVarCutPri,
    NClTPCPIDCutPri,
    NClTPCFoundCutPri
  };

  // Track secondary lebel
  enum TrkSecCutLabel {
    AllSec = 1,
    V0CosPA,
    V0DecayRadius,
    V0Daughters,
    PhiVarCutSec,
    NClTPCFoundCutSec,
    NClTPCPIDCutSec,
    AllK0s,
    SingleTrackSelectionK0s,
    V0TypeK0s,
    DCAtoVtxK0s,
    Armenteros,
    V0RapidityK0s,
    V0ProperLifetimeK0s,
    MassCutK0s,
    MassVetoK0s,
    AllLambda,
    SingleTrackSelectionLambda,
    V0TypeLambda,
    DCAtoVtxLambda,
    V0RapidityLambda,
    V0ProperLifetimeLambda,
    MassCutLambda,
    MassVetoLambda,
    AllAntiLambda,
    SingleTrackSelectionAntiLambda,
    V0TypeAntiLambda,
    DCAtoVtxAntiLambda,
    V0RapidityAntiLambda,
    V0ProperLifetimeAntiLambda,
    MassCutAntiLambda,
    MassVetoAntiLambda,
    AllGamma,
    SingleTrackSelectionGamma,
    V0TypeGamma,
    V0RapidityGamma,
    MassCutGamma,
    MassVetoGamma
  };
  // Configurable Parameters
  // Tracks cuts
  Configurable<float> minTPCnClsFound{"minTPCnClsFound", 70.0f,
                                      "min number of found TPC clusters"};
  Configurable<float> minTPCnClsPID{"minTPCnClsPID", 70.0f,
                                    "min number of PID TPC clusters"};
  Configurable<float> minNCrossedRowsTPC{"minNCrossedRowsTPC", 70.0f, "min number of found TPC crossed rows"};
  Configurable<float> maxChi2TPC{"maxChi2TPC", 4.0f,
                                 "max chi2 per cluster TPC"};
  Configurable<float> maxChi2ITS{"maxChi2ITS", 36.0f,
                                 "max chi2 per cluster ITS"};
  Configurable<float> maxZDistanceToIP{"maxZDistanceToIP", 10.0f,
                                       "max z distance to IP"};
  Configurable<float> etaMin{"etaMin", -0.8f, "etaMin"};
  Configurable<float> etaMax{"etaMax", +0.8f, "etaMax"};
  // Configurables para activar/desactivar cortes
  Configurable<bool> requireITSRefit{"requireITSRefit", true, "Require ITS refit"};
  Configurable<bool> requireTPCRefit{"requireTPCRefit", true, "Require TPC refit"};
  Configurable<bool> requireMinNCrossedRowsOverFindableClustersTPC{"requireMinNCrossedRowsOverFindableClustersTPC", true, "Require min N crossed rows / findable clusters TPC"};
  Configurable<float> minNCrossedRowsOverFindableClustersTPC{"minNCrossedRowsOverFindableClustersTPC", 0.8f, "Additional cut on the minimum value of the ratio between crossed rows and findable clusters in the TPC"};
  Configurable<float> nSigmaDCAxy{"nSigmaDCAxy", 3.0, "nSigma DCAxy selection"};
  Configurable<float> dcaXYp0{"dcaXYp0", 0.0105f, "DCAxy formula: p0 + p1/pt^p2"};
  Configurable<float> dcaXYp1{"dcaXYp1", 0.0350f, "DCAxy p1 parameter"};
  Configurable<float> dcaXYp2{"dcaXYp2", 1.1f, "DCAxy p2 parameter"};
  Configurable<float> dcaZp0{"dcaZp0", 0.0105f, "DCAz formula: p0 + p1/pt^p2"};
  Configurable<float> dcaZp1{"dcaZp1", 0.0350f, "DCAz p1 parameter"};
  Configurable<float> dcaZp2{"dcaZp2", 1.1f, "DCAz p2 parameter"};
  Configurable<float> nSigmaDCAz{"nSigmaDCAz", 3.0, "nSigma DCAz selection"};
  Configurable<float> maxDCAz{"maxDCAz", 0.1f, "maxDCAz"};
  Configurable<float> pionMin{"pionMin", 0.35f, "pionMin"};
  Configurable<float> pionMax{"pionMax", 0.45f, "pionMax"};
  Configurable<float> elTofCut{"elTofCut", 0.1f, "elTofCut"};
  Configurable<float> pionTofCut{"pionTofCut", 1.0f, "pionTofCut"};
  Configurable<float> pTcut{"pTcut", 2.f, "pTcut"};
  // v0 cuts
  Configurable<float> v0cospaMin{"v0cospaMin", 0.999f, "Minimum V0 CosPA"};
  Configurable<float> minimumV0Radius{"minimumV0Radius", 1.2f,
                                      "Minimum V0 Radius"};
  Configurable<float> maximumV0Radius{"maximumV0Radius", 100.0f,
                                      "Maximum V0 Radius"};
  Configurable<float> dcaV0DaughtersMax{"dcaV0DaughtersMax", 0.5f,
                                        "Maximum DCA Daughters"};
  Configurable<float> dcaProtonsFromLambda{"dcaProtonsFromLambda", 0.05f,
                                           "Minimum DCA of protons to vtx for Lambda"};
  Configurable<float> dcaPionsFromLambda{"dcaPionsFromLambda", 0.2f,
                                         "Minimum DCA of pions to vtx for Lambda"};
  Configurable<float> dcaPionsFromK0s{"dcaPionsFromK0s", 0.1f,
                                      "Minimum DCA of pions to vtx for K0s"};
  Configurable<float> v0rapidityCut{"v0rapidityCut", 0.5f, "V0 rapidity cut"};
  Configurable<float> v0ProperLifetimeCutK0s{"v0ProperLifetimeCutK0s", 20.f, "V0 proper lifetime cut for K0s"};
  Configurable<float> v0ProperLifetimeCutLambda{"v0ProperLifetimeCutLambda", 30.f, "V0 proper lifetime cut for Lambda"};
  Configurable<float> nsigmaMax{"nsigmaMax", 3.0f, "Maximum nsigma cut"};
  Configurable<float> nsigmaMaxTOF{"nsigmaMaxTOF", 3.0f, "Maximum nsigma cut for TOF"};
  Configurable<float> tpcMomentumCut{"tpcMomentumCut", 0.6f, "Momentum threshold above which TOF is required"};
  Configurable<int> v0SigmaMode{"v0SigmaMode", 0, "0: no cut, 1: sigma only, 2: TOF + sigma above tpcMomentumCut"};
  // Invariant mass cut configuration
  struct : ConfigurableGroup {
    std::string prefix = "massCutCfg";

    Configurable<float> invMassCutK0s{"invMassCutK0s", 0.015f, "Invariant mass cut for K0s"};
    Configurable<float> invMassCutLambda{"invMassCutLambda", 0.015f, "Invariant mass cut for Lambda"};
    Configurable<float> invMassCutGamma{"invMassCutGamma", 0.015f, "Invariant mass cut for Gamma"};
  } massCutCfg;

  struct : ConfigurableGroup {
    std::string prefix = "massVetoCfg";
    Configurable<float> massVeto{"massVeto", 0.010f, "veto window for K0s/Lambda/AntiLambda hypotheses (GeV/c2)"};
    Configurable<float> massVetoGamma{"massVetoGamma", 0.100f, "veto window for gamma hypothesis (GeV/c2)"};
  } vetoCfg;
  Configurable<bool> calibrationMode{"calibrationMode", false, "calibration mode"};
  Configurable<bool> separateCharges{"separateCharges", true, "true: fill Pos and Neg separately; false: fill both charges in one histogram"};
  // Phi cut configuration
  struct : ConfigurableGroup {
    std::string prefix = "phiCutCfg";

    Configurable<bool> phiVarCut{"phiVarCut", true, "phi var cut"};

    Configurable<double> lowParam1{"lowParam1", 0.119297, "First parameter for low phi cut"};
    Configurable<double> lowParam2{"lowParam2", 0.000379693, "Second parameter for low phi cut"};

    Configurable<double> highParam1{"highParam1", 0.16685, "First parameter for high phi cut"};
    Configurable<double> highParam2{"highParam2", 0.00981942, "Second parameter for high phi cut"};
  } phiCutCfg;
  Configurable<bool> nClTPCFoundCut{"nClTPCFoundCut", false, "number of found clusters in TPC cut"};
  Configurable<bool> nClTPCPIDCut{"nClTPCPIDCut", true, "number of PID clusters in TPC cut"};
  Configurable<bool> nGoodZvtx{"nGoodZvtx", true, "Rejects events with no vertex match between FT0 and PV"}; //
  Configurable<bool> nPileUp{"nPileUp", true, "Rejects events with pileup in the same bunch crossing"};
  Configurable<int> nINELSelectionMode{"nINELSelectionMode", 2, "INEL event selection: 1 no sel, 2 INEL>0, 3 INEL>1"};
  Configurable<bool> nGoodITS{"nGoodITS", true, "Numbers of inactive chips on all ITS layers are below maximum allowed values"};
  Configurable<int> nDCAzOption{"nDCAzOption", 1, "DCA selection: 1: from -0.1 to 0.1, 2: pT dependent cut"};
  Configurable<int> v0SelectionMode{"v0SelectionMode", 3, "V0 Selection base on TPC: 1, TOF:2 ,Both:3"};
  Configurable<int> momentumMode{"momentumMode", 2, "1: TPC inner param, 2: Total momentum p"};
  Configurable<uint8_t> v0TypeSelection{"v0TypeSelection", 1, "select on a certain V0 type (leave negative if no selection desired)"};
  Configurable<uint8_t> v0TypeSelectionGamma{"v0TypeSelectionGamma", 7, "select on a certain V0 type (leave negative if no selection desired)"};
  Configurable<int> multiplicityEstimator{"multiplicityEstimator", 9, "Flag to use a multiplicity estimator; No multiplicity: 0, MultFV0A: 1, MultFT0M: 2, MultFDDM: 3 ,MultTracklets: 4,MultTPC: 5,MultNTracksPV: 6 ,MultNTracksPVeta1: 7,CentralityFT0C: 8 ,CentralityFT0M: 9, CentralityFV0A: 10"};

  Configurable<float> armPodCut{"armPodCut", 5.0f, "pT * (cut) > |alpha|"};

  static constexpr std::array<double, EtaIntervals + 1> EtaCut = {-0.8, -0.6, -0.4, -0.2, 0.0, 0.2, 0.4, 0.6, 0.8};
  static constexpr std::array<double, CentralityClasses + 1> CentClasses = {0.0, 1.0, 5.0, 10.0, 15.0, 20.0, 30.0, 40.0, 50.0, 70.0, 100.0};
  Configurable<std::vector<float>> calibrationFactorNeg{"calibrationFactorNeg", {50.4011, 50.4764, 50.186, 49.2955, 48.8222, 49.4273, 49.9292, 50.0556}, "negative calibration factors"};
  Configurable<std::vector<float>> calibrationFactorPos{"calibrationFactorPos", {50.5157, 50.6359, 50.3198, 49.3345, 48.9197, 49.4931, 50.0188, 50.1406}, "positive calibration factors"};
  ConfigurableAxis binP{"binP", {VARIABLE_WIDTH, 0.1, 0.12, 0.14, 0.16, 0.18, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 2.1, 2.2, 2.3, 2.4, 2.5, 2.6, 2.7, 2.8, 2.9, 3.0, 3.2, 3.4, 3.6, 3.8, 4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 8.0, 9.0, 10.0, 11.0, 12.0, 13.0, 14.0, 15.0, 16.0, 18.0, 20.0}, ""};
  ConfigurableAxis centBins{"centBins", {100, 0, 100}, "Binning for centralidad plots"};
  ConfigurableAxis dedxBins{"dedxBins", {100, 0, 100}, "Binning for dedx plots"};
  ConfigurableAxis pFineBins{"pFineBins", {1995, 0.1, 40}, "Binning for momentum plots"};
  ConfigurableAxis dcaBins{"dcaBins", {500, -0.5, 0.5}, "Binning for DCA plots"};

  // phi cut fits
  TF1* fphiCutHigh = nullptr;
  TF1* fphiCutLow = nullptr;
  Service<ccdb::BasicCCDBManager> ccdb{};

  TrackSelection myTrackSelection()
  {
    TrackSelection selectedTracks;
    selectedTracks.SetPtRange(0.1f, 1e10f);
    selectedTracks.SetEtaRange(etaMin, etaMax);
    if (requireITSRefit.value) {
      selectedTracks.SetRequireITSRefit(true);
    }
    if (requireTPCRefit.value) {
      selectedTracks.SetRequireTPCRefit(true);
    }
    selectedTracks.SetMinNCrossedRowsTPC(static_cast<int>(minNCrossedRowsTPC.value));
    if (requireMinNCrossedRowsOverFindableClustersTPC.value) {
      selectedTracks.SetMinNCrossedRowsOverFindableClustersTPC(minNCrossedRowsOverFindableClustersTPC.value);
    }
    selectedTracks.SetMaxChi2PerClusterTPC(maxChi2TPC);
    selectedTracks.SetRequireHitsInITSLayers(1, {0, 1, 2});
    selectedTracks.SetMaxChi2PerClusterITS(maxChi2ITS);
    // selectedTracks.SetMaxDcaXYPtDep([](float pt) { return 0.0105f + 0.0350f / std::pow(pt, 1.1f); });
    // selectedTracks.SetMaxDcaZ(maxDCAz);
    selectedTracks.SetRequireGoldenChi2(true);

    return selectedTracks;
  }

  TrackSelection mySelectionPrim;

  void init(InitContext const&)
  {
    const char* label = "No INEL selection";
    if (nPileUp) {
      LOGF(info, "Applying NoSameBunchPileup cut");
    } else {
      LOGF(info, "NoSameBunchPileup cut disabled");
    }
    if (nGoodZvtx) {
      LOGF(info, "Applying GoodZvtxFT0vsPV cut");
    } else {
      LOGF(info, "GoodZvtxFT0vsPV cut disabled");
    }
    if (requireITSRefit) {
      LOGF(info, "Applying ITSRefit cut");
    } else {
      LOGF(info, "ITSRefit cut disabled");
    }

    if (requireTPCRefit) {
      LOGF(info, "Applying TPCRefit cut");
    } else {
      LOGF(info, "TPCRefit cut disabled");
    }
    if (requireMinNCrossedRowsOverFindableClustersTPC) {
      LOGF(info, "Applying MinNCrossedRowsOverFindableClustersTPC cut");
    } else {
      LOGF(info, "MinNCrossedRowsOverFindableClustersTPC cut disabled");
    }

    if (nGoodITS) {
      LOGF(info, "Applying GoodITSLayersAll cut");
    } else {
      LOGF(info, "GoodITSLayersAll cut disabled");
    }
    if (nDCAzOption == DCAz1) {
      LOGF(info, "Applying -0.1 to 0.1 cut");
    } else if (nDCAzOption == DCAzpT) {
      LOGF(info, "Applying pT-dependet cut");
    }
    if (nINELSelectionMode == NoSelINEL) {
      LOGF(info, "Applying just INEL");
      label = "INEL";
    } else if (nINELSelectionMode == SelINELgt0) {
      LOGF(info, "Applying INEL > 0 cut");
      label = "INEL > 0";
    } else if (nINELSelectionMode == SelINELgt1) {
      LOGF(info, "Applying INEL > 1 cut");
      label = "INEL > 1";
    }
    if (v0SelectionMode == V0TPC) {
      LOGF(info, "V0 seleccion using TPC only");
    } else if (v0SelectionMode == V0TOF) {
      LOGF(info, "V0 seleccion using TOF only");
    } else if (v0SelectionMode == V0TPCTOF) {
      LOGF(info, "V0 seleccion using TOF + TPC");
    }
    if (v0SigmaMode == V0NoSigmaCut) {
      LOGF(info, "V0 sigma mode: no cut");
    } else if (v0SigmaMode == V0SigmaOnly) {
      LOGF(info, "V0 sigma mode: sigma only");
    } else if (v0SigmaMode == V0TOFAndSigma) {
      LOGF(info, "V0 sigma mode: TOF + sigma above tpcMomentumCut");
    }
    if (calibrationMode) {
      LOGF(info, "Calibration mode activated");
    } else {
      LOGF(info, "Running data applying calibration values");
    }

    if (separateCharges) {
      LOGF(info, "Charge mode: Pos and Neg histograms filled separately");
    } else {
      LOGF(info, "Charge mode: Pos and Neg combined in a single histogram");
    }

    if (phiCutCfg.phiVarCut.value) {
      LOGF(info, "Applying phi prime cut");
    } else {
      LOGF(info, "Phi prime cut disabled");
    }

    if (nClTPCFoundCut) {
      LOGF(info, "Applying TPC found clusters cut");
    } else {
      LOGF(info, "TPC found clusters cut disabled");
    }

    if (nClTPCPIDCut) {
      LOGF(info, "Applying TPC clusters for PID cut");
    } else {
      LOGF(info, "TPC clusters for PID cut disabled");
    }
    if (momentumMode == TpcInnerParam) {
      LOGF(info, "Using TPC inner parameter for momentum calculation");
    } else {
      LOGF(info, "Using total momentum (p) for calculation");
    }
    LOGF(info, "Centrality clases between %.1f - %.1f", CentClasses[0], CentClasses[10]);

    AxisSpec dedxAxis = {dedxBins, "dE/dx (a. u.)"};
    AxisSpec ptAxis = {binP, "#it{p}_{T}  (GeV/c)"};
    AxisSpec etaAxis{8, -0.8, 0.8, "#eta"};
    AxisSpec pAxis = {binP, "#it{p}/Z (GeV/c)"};
    AxisSpec pAxisTrack = {binP, "#it{p} (GeV/c)"};
    AxisSpec centAxis{centBins, "Undefined multiplicity estimator"};
    AxisSpec pFineAxis{pFineBins, "#it{p} (GeV/c)"};
    AxisSpec pTFineAxis{pFineBins, "#it{p}_{T} (GeV/c)"};
    AxisSpec dcaAxis{dcaBins, ""};
    switch (multiplicityEstimator) {
      case MultSelectionMode::NoMultiplicity: // No multiplicity
        LOGF(info, "No multiplicity estimator applied");
        break;
      case MultSelectionMode::MultFV0A: // MultFV0A
        centAxis.title = "MultFV0A";
        LOGF(info, "MultFV0A estimator applied");
        break;
      case MultSelectionMode::MultFT0M: // MultFT0M
        centAxis.title = "MultFT0M";
        LOGF(info, "MultFT0M estimator applied");
        break;
      case MultSelectionMode::MultFDDM: // MultFDDM
        centAxis.title = "MultFDDM";
        LOGF(info, " MultFDDM estimator applied");
        break;
      case MultSelectionMode::MultTracklets: // MultTracklets
        centAxis.title = "MultTracklets";
        LOGF(info, "MultTracklets estimator applied");
        break;
      case MultSelectionMode::MultTPC: // MultTPC
        centAxis.title = "MultTPC";
        LOGF(info, "MultTPC estimator applied");
        break;
      case MultSelectionMode::MultNTracksPV: // MultNTracksPV
        centAxis.title = "MultNTracksPV";
        LOGF(info, "MultNTracksPV estimator applied");
        break;
      case MultSelectionMode::MultNTracksPVeta1: // MultNTracksPVeta1
        centAxis.title = "MultNTracksPVeta1";
        LOGF(info, "MultNTracksPVeta1 estimator applied");
        break;
      case MultSelectionMode::CentralityFT0C: // Centrality FT0C
        centAxis.title = "Centrality FT0C";
        LOGF(info, "Centrality FT0C estimator applied");
        break;
      case MultSelectionMode::CentralityFT0M: // Centrality FT0M
        centAxis.title = "Centrality FT0M";
        LOGF(info, "Centrality FT0M estimator applied");
        break;
      case MultSelectionMode::CentralityFV0A: // Centrality FV0A
        centAxis.title = "Centrality FV0A";
        LOGF(info, "Centrality FV0A estimator applied");
        break;
      default:
        LOG(fatal) << "Unrecognized option for multiplicity " << multiplicityEstimator;
    }

    fphiCutLow = new TF1("StandardPhiCutLow",
                         Form("%f/x/x+pi/18.0-%f", phiCutCfg.lowParam1.value, phiCutCfg.lowParam2.value),
                         0, 50);
    fphiCutHigh = new TF1("StandardPhiCutHigh",
                          Form("%f/x+pi/18.0+%f", phiCutCfg.highParam1.value, phiCutCfg.highParam2.value),
                          0, 50);
    LOGF(info, "=== Phi Cut Parameters ===");
    LOGF(info, "Low cut: %.6f/x² + pi/18 - %.6f", phiCutCfg.lowParam1.value, phiCutCfg.lowParam2.value);
    LOGF(info, "High cut: %.6f/x + pi/18 + %.6f", phiCutCfg.highParam1.value, phiCutCfg.highParam2.value);
    const std::array<std::string, CentralityClasses + 1> centNames = {
      "Cent0_1", "Cent1_5", "Cent5_10", "Cent10_15", "Cent15_20",
      "Cent20_30", "Cent30_40", "Cent40_50", "Cent50_70", "Cent70_100", "MB"};
    const std::array<std::string, ParticlesType> v0Names = {
      "all", "Pi_v0", "Pr_v0", "El_v0"};

    if (calibrationMode) {
      if (separateCharges) {
        // MIP for pions
        registryDeDx.add(
          "hdEdx_vs_eta_Neg_Pi", "dE/dx", HistType::kTH2F,
          {{etaAxis}, {dedxAxis}});
        registryDeDx.add(
          "hdEdx_vs_eta_Pos_Pi", "dE/dx", HistType::kTH2F,
          {{etaAxis}, {dedxAxis}});

        // MIP for electrons
        registryDeDx.add(
          "hdEdx_vs_eta_vs_p_Neg_El", "dE/dx", HistType::kTH3F,
          {{etaAxis}, {dedxAxis}, {pAxis}});
        registryDeDx.add(
          "hdEdx_vs_eta_vs_p_Pos_El", "dE/dx", HistType::kTH3F,
          {{etaAxis}, {dedxAxis}, {pAxis}});

        // Pions from TOF
        registryDeDx.add(
          "hdEdx_vs_eta_vs_p_Neg_TOF", "dE/dx", HistType::kTH3F,
          {{etaAxis}, {dedxAxis}, {pAxis}});
        registryDeDx.add(
          "hdEdx_vs_eta_vs_p_Pos_TOF", "dE/dx", HistType::kTH3F,
          {{etaAxis}, {dedxAxis}, {pAxis}});

      } else {
        // MIP for pions
        registryDeDx.add(
          "hdEdx_vs_eta_Pi", "dE/dx", HistType::kTH2F,
          {{etaAxis}, {dedxAxis}});
        // MIP for electrons
        registryDeDx.add(
          "hdEdx_vs_eta_vs_p_El", "dE/dx", HistType::kTH3F,
          {{etaAxis}, {dedxAxis}, {pAxis}});
        // Pions from TOF
        registryDeDx.add(
          "hdEdx_vs_eta_vs_p_TOF", "dE/dx", HistType::kTH3F,
          {{etaAxis}, {dedxAxis}, {pAxis}});
      }

    } else {
      if (separateCharges) {

        // MIP for pions
        registryDeDx.add(
          "hdEdx_vs_eta_Neg_calibrated_Pi", "dE/dx", HistType::kTH2F,
          {{etaAxis}, {dedxAxis}});

        registryDeDx.add(
          "hdEdx_vs_eta_Pos_calibrated_Pi", "dE/dx", HistType::kTH2F,
          {{etaAxis}, {dedxAxis}});

        // MIP for electrons
        registryDeDx.add(
          "hdEdx_vs_eta_vs_p_Neg_calibrated_El", "dE/dx", HistType::kTH3F,
          {{etaAxis}, {dedxAxis}, {pAxis}});

        registryDeDx.add(
          "hdEdx_vs_eta_vs_p_Pos_calibrated_El", "dE/dx", HistType::kTH3F,
          {{etaAxis}, {dedxAxis}, {pAxis}});

        // Pions from TOF
        registryDeDx.add(
          "hdEdx_vs_eta_vs_p_Neg_calibrated_TOF", "dE/dx", HistType::kTH3F,
          {{etaAxis}, {dedxAxis}, {pAxis}});

        registryDeDx.add(
          "hdEdx_vs_eta_vs_p_Pos_calibrated_TOF", "dE/dx", HistType::kTH3F,
          {{etaAxis}, {dedxAxis}, {pAxis}});

        registryDeDx.add(
          "hdEdx_vs_eta_vs_p_Neg_calibrated_TOF2", "dE/dx", HistType::kTH3F,
          {{etaAxis}, {dedxAxis}, {pAxis}});

        registryDeDx.add(
          "hdEdx_vs_eta_vs_p_Pos_calibrated_TOF2", "dE/dx", HistType::kTH3F,
          {{etaAxis}, {dedxAxis}, {pAxis}});

        // pt vs p
        registryDeDx.add(
          "heta_vs_pt_vs_p_all_Neg", "eta_vs_pT_vs_p", HistType::kTH3F,
          {{etaAxis}, {ptAxis}, {pAxisTrack}});
        registryDeDx.add(
          "heta_vs_pt_vs_p_all_Pos", "eta_vs_pT_vs_p", HistType::kTH3F,
          {{etaAxis}, {ptAxis}, {pAxisTrack}});

        // De/Dx for ch and v0 particles
        for (int i = 0; i < ParticlesType; ++i) {
          const auto& part = v0Names[i];
          hDedxvsMomentumPos[i] = registryDeDx.add<TH3>(Form("dEdx_vs_Momentum_%s_Pos", part.c_str()),
                                                        "dE/dx vs Momentum Positive", kTH3F, {{pAxisTrack}, {dedxAxis}, {etaAxis}});
          hDedxvsMomentumNeg[i] = registryDeDx.add<TH3>(Form("dEdx_vs_Momentum_%s_Neg", part.c_str()),
                                                        "dE/dx vs Momentum Negative", kTH3F, {{pAxisTrack}, {dedxAxis}, {etaAxis}});
        }

        for (int i = 0; i < CentralityClasses; ++i) {
          const auto& cent = centNames[i];
          hDedxVsMomentumVsCentPos[i] = registryDeDx.add<TH3>(Form("dEdx_vs_Momentum_%s_Pos", cent.c_str()), "dE/dx vs Momentum Positive", HistType::kTH3F, {{pAxisTrack}, {dedxAxis}, {etaAxis}});
          hDedxVsMomentumVsCentNeg[i] = registryDeDx.add<TH3>(Form("dEdx_vs_Momentum_%s_Neg", cent.c_str()), "dE/dx vs Momentum Negative", HistType::kTH3F, {{pAxisTrack}, {dedxAxis}, {etaAxis}});
        }

        for (int i = 0; i < CentralityClasses + 1; ++i) {
          const auto& cent = centNames[i];
          hDedxVspTVsCent[i] = registryDeDx.add<TH3>(Form("dEdx_vs_pT_%s", cent.c_str()), "dE/dx vs pT", HistType::kTH3F, {{ptAxis}, {dedxAxis}, {etaAxis}});
          hMomentumVsEtaPos[i] = registryDeDx.add<TH2>(Form("p_vs_eta_%s_Pos", cent.c_str()), "p vs eta", HistType::kTH2F, {{etaAxis}, {pFineAxis}});
          hMomentumVsEtaNeg[i] = registryDeDx.add<TH2>(Form("p_vs_eta_%s_Neg", cent.c_str()), "p vs eta", HistType::kTH2F, {{etaAxis}, {pFineAxis}});
          hpTVsEtaPos[i] = registryDeDx.add<TH2>(Form("pT_vs_eta_%s_Pos", cent.c_str()), "pT vs eta", HistType::kTH2F, {{etaAxis}, {pTFineAxis}});
          hpTVsEtaNeg[i] = registryDeDx.add<TH2>(Form("pT_vs_eta_%s_Neg", cent.c_str()), "pT vs eta", HistType::kTH2F, {{etaAxis}, {pTFineAxis}});
        }

      } else {
        // MIP for pions
        registryDeDx.add(
          "hdEdx_vs_eta_calibrated_Pi", "dE/dx", HistType::kTH2F,
          {{etaAxis}, {dedxAxis}});

        // MIP for electrons
        registryDeDx.add(
          "hdEdx_vs_eta_vs_p_calibrated_El", "dE/dx", HistType::kTH3F,
          {{etaAxis}, {dedxAxis}, {pAxis}});

        // Pions from TOF
        registryDeDx.add(
          "hdEdx_vs_eta_vs_p_calibrated_TOF", "dE/dx", HistType::kTH3F,
          {{etaAxis}, {dedxAxis}, {pAxis}});

        registryDeDx.add(
          "hdEdx_vs_eta_vs_p_calibrated_TOF2", "dE/dx", HistType::kTH3F,
          {{etaAxis}, {dedxAxis}, {pAxis}});

        // pt vs p

        registryDeDx.add(
          "heta_vs_pt_vs_p_all", "eta_vs_pT_vs_p", HistType::kTH3F,
          {{etaAxis}, {ptAxis}, {pAxisTrack}});

        // De/Dx for ch and v0 particles
        for (int i = 0; i < ParticlesType; ++i) {
          const auto& part = v0Names[i];
          hDedxvsMomentum[i] = registryDeDx.add<TH3>(Form("dEdx_vs_Momentum_%s", part.c_str()),
                                                     "dE/dx vs Momentum", kTH3F, {{pAxisTrack}, {dedxAxis}, {etaAxis}});
        }

        for (int i = 0; i < CentralityClasses; ++i) {
          const auto& cent = centNames[i];
          hDedxVsMomentumVsCent[i] = registryDeDx.add<TH3>(Form("dEdx_vs_Momentum_%s", cent.c_str()), "dE/dx vs Momentum", HistType::kTH3F, {{pAxisTrack}, {dedxAxis}, {etaAxis}});
        }

        for (int i = 0; i < CentralityClasses + 1; ++i) {
          const auto& cent = centNames[i];
          hDedxVspTVsCentCh[i] = registryDeDx.add<TH3>(Form("dEdx_vs_pT_%s", cent.c_str()), "dE/dx vs pT", HistType::kTH3F, {{ptAxis}, {dedxAxis}, {etaAxis}});
          hMomentumVsEta[i] = registryDeDx.add<TH2>(Form("p_vs_eta_%s", cent.c_str()), "p vs eta", HistType::kTH2F, {{etaAxis}, {pFineAxis}});
          hpTVsEta[i] = registryDeDx.add<TH2>(Form("pT_vs_eta_%s", cent.c_str()), "pT vs eta", HistType::kTH2F, {{etaAxis}, {pTFineAxis}});
        }
      }
      // Invariant Mass
      registryDeDx.add("hMassK0s", "Invariant mass K0s;m_{#pi#pi} (GeV/c^{2});Counts",
                       HistType::kTH1F, {{200, 0.4, 0.6}});
      registryDeDx.add("hMassLambda", "Invariant mass #Lambda;m_{p#pi} (GeV/c^{2});Counts",
                       HistType::kTH1F, {{200, 1.08, 1.16}});
      registryDeDx.add("hMassAntiLambda", "Invariant mass #bar{#Lambda};m_{#bar{p}#pi} (GeV/c^{2});Counts",
                       HistType::kTH1F, {{200, 1.08, 1.16}});
      registryDeDx.add("hMassGamma", "Invariant mass #gamma;m_{ee} (GeV/c^{2});Counts",
                       HistType::kTH1F, {{200, 0.0, 0.1}});

      // Invariant mass vs pT before the mass cut (for window optimization)
      registryDeDx.add("hMassVsPtK0s", "K0s mass vs pT before mass cut;m_{#pi#pi} (GeV/c^{2});#it{p}_{T} (GeV/c)",
                       HistType::kTH2F, {{200, 0.4, 0.6}, {ptAxis}});
      registryDeDx.add("hMassVsPtLambda", "#Lambda mass vs pT before mass cut;m_{p#pi} (GeV/c^{2});#it{p}_{T} (GeV/c)",
                       HistType::kTH2F, {{100, 1.07, 1.17}, {ptAxis}});
      registryDeDx.add("hMassVsPtAntiLambda", "#bar{#Lambda} mass vs pT before mass cut;m_{#bar{p}#pi} (GeV/c^{2});#it{p}_{T} (GeV/c)",
                       HistType::kTH2F, {{100, 1.07, 1.17}, {ptAxis}});
      registryDeDx.add("hMassVsPtGamma", "#gamma mass vs pT before mass cut;m_{ee} (GeV/c^{2});#it{p}_{T} (GeV/c)",
                       HistType::kTH2F, {{100, 0.0, 0.1}, {ptAxis}});

      // Armenteros-Podolanski plot
      registryDeDx.add("hArmenterosAll", "Armenteros-Podolanski (all V0s);#alpha;q_{T} (GeV/c)",
                       HistType::kTH2F, {{200, -1, 1}, {200, 0, 0.3}});

      // Armenteros-Podolanski plot by particle
      registryDeDx.add("hArmenterosK0s", "Armenteros-Podolanski K0s;#alpha;q_{T} (GeV/c)",
                       HistType::kTH2F, {{200, -1, 1}, {200, 0, 0.3}});
      registryDeDx.add("hArmenterosLambda", "Armenteros-Podolanski #Lambda;#alpha;q_{T} (GeV/c)",
                       HistType::kTH2F, {{200, -1, 1}, {200, 0, 0.3}});
      registryDeDx.add("hArmenterosAntiLambda", "Armenteros-Podolanski #bar{#Lambda};#alpha;q_{T} (GeV/c)",
                       HistType::kTH2F, {{200, -1, 1}, {200, 0, 0.3}});
      registryDeDx.add("hArmenterosGamma", "Armenteros-Podolanski #gamma;#alpha;q_{T} (GeV/c)",
                       HistType::kTH2F, {{200, -1, 1}, {200, 0, 0.3}});
    }

    registryDeDx.add(
      "hdEdx_vs_phi", "dE/dx", HistType::kTH2F,
      {{100, 0.0, 6.4, "#phi"}, {dedxAxis}});
    // phi cut
    if (phiCutCfg.phiVarCut.value) {
      // pt for found
      registryDeDx.add(
        "hpt_vs_phi_NclFound_TPC_After", "phi cut vs pt", HistType::kTH3F,
        {{ptAxis}, {100, 0.0, 0.4, "#varphi^{'}"}, {100, 0, 160, "N_{cl, found}"}});

      registryDeDx.add(
        "hpt_vs_phi_NclFound_TPC_Before", "phi cut vs pt", HistType::kTH3F,
        {{ptAxis}, {100, 0.0, 0.4, "#varphi^{'}"}, {100, 0, 160, "N_{cl, found}"}});
      // p
      registryDeDx.add(
        "hp_vs_phi_NclFound_TPC_After", "phi cut vs p", HistType::kTH3F,
        {{pAxis}, {100, 0.0, 0.4, "#varphi^{'}"}, {100, 0, 160, "N_{cl, found}"}});

      registryDeDx.add(
        "hp_vs_phi_NclFound_TPC_Before", "phi cut vs p", HistType::kTH3F,
        {{pAxis}, {100, 0.0, 0.4, "#varphi^{'}"}, {100, 0, 160, "N_{cl, found}"}});

      // pt for PID
      registryDeDx.add(
        "hpt_vs_phi_NclPID_TPC_After", "phi cut vs pt", HistType::kTH3F,
        {{ptAxis}, {100, 0.0, 0.4, "#varphi^{'}"}, {100, 0, 160, "N_{cl, PID}"}});

      registryDeDx.add(
        "hpt_vs_phi_NclPID_TPC_Before", "phi cut vs pt", HistType::kTH3F,
        {{ptAxis}, {100, 0.0, 0.4, "#varphi^{'}"}, {100, 0, 160, "N_{cl, PID}"}});
      // p
      registryDeDx.add(
        "hp_vs_phi_NclPID_TPC_After", "phi cut vs p", HistType::kTH3F,
        {{pAxis}, {100, 0.0, 0.4, "#varphi^{'}"}, {100, 0, 160, "N_{cl, PID}"}});

      registryDeDx.add(
        "hp_vs_phi_NclPID_TPC_Before", "phi cut vs p", HistType::kTH3F,
        {{pAxis}, {100, 0.0, 0.4, "#varphi^{'}"}, {100, 0, 160, "N_{cl, PID}"}});
    }
    // Ncl vs de/dx TPC (found)
    if (nClTPCFoundCut) {
      for (int i = 0; i < EtaIntervals; ++i) {
        hNclFoundTPCPosBefore[i] = registryDeDx.add<TH3>(Form("Ncl_FoundTPC_vs_dEdx_vs_Momentum_Pos_%d_Before", i + 1),
                                                         "Ncl found TPC vs dE/dx vs Momentum Positive before", HistType::kTH3F,
                                                         {{100, 0, 160, "N_{cl, found}^{TPC}"}, {dedxAxis}, {pAxis}});
        hNclFoundTPCNegBefore[i] = registryDeDx.add<TH3>(Form("Ncl_FoundTPC_vs_dEdx_vs_Momentum_Neg_%d_Before", i + 1),
                                                         "Ncl found TPC vs dE/dx vs Momentum Negative before", HistType::kTH3F,
                                                         {{100, 0, 160, "N_{cl, found}^{TPC}"}, {dedxAxis}, {pAxis}});

        hNclFoundTPCPosAfter[i] = registryDeDx.add<TH3>(Form("Ncl_FoundTPC_vs_dEdx_vs_Momentum_Pos_%d_After", i + 1),
                                                        "Ncl found TPC vs dE/dx vs Momentum Positive after", HistType::kTH3F,
                                                        {{100, 0, 160, "N_{cl, found}^{TPC}"}, {dedxAxis}, {pAxis}});
        hNclFoundTPCNegAfter[i] = registryDeDx.add<TH3>(Form("Ncl_FoundTPC_vs_dEdx_vs_Momentum_Neg_%d_After", i + 1),
                                                        "Ncl found TPC vs dE/dx vs Momentum Negative after", HistType::kTH3F,
                                                        {{100, 0, 160, "N_{cl, found}^{TPC}"}, {dedxAxis}, {pAxis}});
      }
    }

    // Ncl vs de/dx PID TPC
    if (nClTPCPIDCut) {
      for (int i = 0; i < EtaIntervals; ++i) {
        hNclPIDTPCPosBefore[i] = registryDeDx.add<TH3>(Form("Ncl_PIDTPC_vs_dEdx_vs_Momentum_Pos_%d_Before", i + 1),
                                                       "Ncl PID TPC vs dE/dx vs Momentum Positive before", HistType::kTH3F,
                                                       {{100, 0, 160, "N_{cl, PID}^{TPC}"}, {dedxAxis}, {pAxis}});
        hNclPIDTPCNegBefore[i] = registryDeDx.add<TH3>(Form("Ncl_PIDTPC_vs_dEdx_vs_Momentum_Neg_%d_Before", i + 1),
                                                       "Ncl PID TPC vs dE/dx vs Momentum Negative before", HistType::kTH3F,
                                                       {{100, 0, 160, "N_{cl, PID}^{TPC}"}, {dedxAxis}, {pAxis}});

        hNclPIDTPCPosAfter[i] = registryDeDx.add<TH3>(Form("Ncl_PIDTPC_vs_dEdx_vs_Momentum_Pos_%d_After", i + 1),
                                                      "Ncl PID TPC vs dE/dx vs Momentum Positive after", HistType::kTH3F,
                                                      {{100, 0, 160, "N_{cl, PID}^{TPC}"}, {dedxAxis}, {pAxis}});
        hNclPIDTPCNegAfter[i] = registryDeDx.add<TH3>(Form("Ncl_PIDTPC_vs_dEdx_vs_Momentum_Neg_%d_After", i + 1),
                                                      "Ncl PID TPC vs dE/dx vs Momentum Negative after", HistType::kTH3F,
                                                      {{100, 0, 160, "N_{cl, PID}^{TPC}"}, {dedxAxis}, {pAxis}});
      }
    }
    // eta
    registryDeDx.add(
      "heta_vs_NclFound_TPC_Before_Primary", "eta and N_{cl}", HistType::kTH2F,
      {{100, -0.8, 0.8, "#eta"}, {100, 0, 160, "N_{cl, found}"}});

    registryDeDx.add(
      "heta_vs_NclFound_TPC_After_Primary", "eta and N_{cl} ", HistType::kTH2F,
      {{100, -0.8, 0.8, "#eta"}, {100, 0, 160, "N_{cl, found}"}});

    registryDeDx.add(
      "heta_vs_NclPID_TPC_Before_Primary", "eta and N_{cl, PID}", HistType::kTH2F,
      {{100, -0.8, 0.8, "#eta"}, {100, 0, 160, "N_{cl, PID}"}});

    registryDeDx.add(
      "heta_vs_NclPID_TPC_After_Primary", "eta and N_{cl, PID} ", HistType::kTH2F,
      {{100, -0.8, 0.8, "#eta"}, {100, 0, 160, "N_{cl, PID}"}});
    // momentum for primaries
    registryDeDx.add(
      "hp_vs_NclPID_TPC_Before_Primary", "p and N_{cl, PID}", HistType::kTH2F,
      {{pAxisTrack}, {100, 0, 160, "N_{cl, PID}"}});

    registryDeDx.add(
      "hp_vs_NclPID_TPC_After_Primary", "p and N_{cl, PID} ", HistType::kTH2F,
      {{pAxisTrack}, {100, 0, 160, "N_{cl, PID}"}});

    // eta for secondaries
    registryDeDx.add(
      "heta_vs_NclPID_TPC_Before_PionsK0s", "eta and N_{cl, PID}", HistType::kTH2F,
      {{100, -0.8, 0.8, "#eta"}, {100, 0, 160, "N_{cl, PID}"}});

    registryDeDx.add(
      "heta_vs_NclPID_TPC_After_PionsK0s", "eta and N_{cl, PID} ", HistType::kTH2F,
      {{100, -0.8, 0.8, "#eta"}, {100, 0, 160, "N_{cl, PID}"}});

    registryDeDx.add(
      "heta_vs_NclPID_TPC_Before_PionsLambda", "eta and N_{cl, PID}", HistType::kTH2F,
      {{100, -0.8, 0.8, "#eta"}, {100, 0, 160, "N_{cl, PID}"}});

    registryDeDx.add(
      "heta_vs_NclPID_TPC_After_PionsLambda", "eta and N_{cl, PID} ", HistType::kTH2F,
      {{100, -0.8, 0.8, "#eta"}, {100, 0, 160, "N_{cl, PID}"}});

    registryDeDx.add(
      "heta_vs_NclPID_TPC_Before_ProtonsLambda", "eta and N_{cl, PID}", HistType::kTH2F,
      {{100, -0.8, 0.8, "#eta"}, {100, 0, 160, "N_{cl, PID}"}});

    registryDeDx.add(
      "heta_vs_NclPID_TPC_After_ProtonsLambda", "eta and N_{cl, PID} ", HistType::kTH2F,
      {{100, -0.8, 0.8, "#eta"}, {100, 0, 160, "N_{cl, PID}"}});

    registryDeDx.add(
      "heta_vs_NclPID_TPC_Before_ElectronsGamma", "eta and N_{cl, PID}", HistType::kTH2F,
      {{100, -0.8, 0.8, "#eta"}, {100, 0, 160, "N_{cl, PID}"}});

    registryDeDx.add(
      "heta_vs_NclPID_TPC_After_ElectronsGamma", "eta and N_{cl, PID} ", HistType::kTH2F,
      {{100, -0.8, 0.8, "#eta"}, {100, 0, 160, "N_{cl, PID}"}});

    // momentum for secondaries
    registryDeDx.add(
      "hp_vs_NclPID_TPC_Before_PionsK0s", "p and N_{cl, PID}", HistType::kTH2F,
      {{pAxisTrack}, {100, 0, 160, "N_{cl, PID}"}});

    registryDeDx.add(
      "hp_vs_NclPID_TPC_After_PionsK0s", "p and N_{cl, PID} ", HistType::kTH2F,
      {{pAxisTrack}, {100, 0, 160, "N_{cl, PID}"}});

    registryDeDx.add(
      "hp_vs_NclPID_TPC_Before_PionsLambda", "p and N_{cl, PID}", HistType::kTH2F,
      {{pAxisTrack}, {100, 0, 160, "N_{cl, PID}"}});

    registryDeDx.add(
      "hp_vs_NclPID_TPC_After_PionsLambda", "p and N_{cl, PID} ", HistType::kTH2F,
      {{pAxisTrack}, {100, 0, 160, "N_{cl, PID}"}});

    registryDeDx.add(
      "hp_vs_NclPID_TPC_Before_ProtonsLambda", "p and N_{cl, PID}", HistType::kTH2F,
      {{pAxisTrack}, {100, 0, 160, "N_{cl, PID}"}});

    registryDeDx.add(
      "hp_vs_NclPID_TPC_After_ProtonsLambda", "p and N_{cl, PID} ", HistType::kTH2F,
      {{pAxisTrack}, {100, 0, 160, "N_{cl, PID}"}});

    registryDeDx.add(
      "hp_vs_NclPID_TPC_Before_ElectronsGamma", "p and N_{cl, PID}", HistType::kTH2F,
      {{pAxisTrack}, {100, 0, 160, "N_{cl, PID}"}});

    registryDeDx.add(
      "hp_vs_NclPID_TPC_After_ElectronsGamma", "p and N_{cl, PID} ", HistType::kTH2F,
      {{pAxisTrack}, {100, 0, 160, "N_{cl, PID}"}});

    // beta plot
    if (separateCharges) {
      registryDeDx.add(
        "hbeta_vs_p_Neg", "beta", HistType::kTH2F,
        {{pAxis}, {100, 0.0, 1.1, "#beta"}});

      registryDeDx.add(
        "hbeta_vs_p_Pos", "beta", HistType::kTH2F,
        {{pAxis}, {100, 0.0, 1.1, "#beta"}});
    } else {

      registryDeDx.add(
        "hbeta_vs_p", "beta", HistType::kTH2F,
        {{pAxis}, {100, 0.0, 1.1, "#beta"}});
    }

    // Event Counter
    registryDeDx.add("histRecVtxZData", "collision z position", HistType::kTH1F, {{100, -20.0, +20.0, "z_{vtx} (cm)"}});

    // Event Counter by centrality
    registryDeDx.add("histCentrality", "Centrality", HistType::kTH1F, {centAxis});

    // Tracks vs p
    registryDeDx.add("Tracks_vs_pT_all", "pT All", HistType::kTH1F, {{ptAxis}});
    registryDeDx.add("Tracks_vs_pT_all_cuts", "pT All + cuts", HistType::kTH1F, {{ptAxis}});

    // NCluster distributions
    registryDeDx.add("hTPCClustersBefore", "N clusters TPC found Before", HistType::kTH1F, {{200, 0, 200, "N_{cl,found, Before}"}});
    registryDeDx.add("hTPCClustersAfter", "N clusters TPC found After", HistType::kTH1F, {{200, 0, 200, "N_{cl,found, After}"}});

    registryDeDx.add("hTPCPIDBefore", "N clusters TPC PID Before", HistType::kTH1F, {{200, 0, 200, "N_{cl,PID, Before}"}});
    registryDeDx.add("hTPCPIDAfter", "N clusters TPC PID After", HistType::kTH1F, {{200, 0, 200, "N_{cl,PID, After}"}});

    // DCA cut
    registryDeDx.add("hDCAxyVsPt_beforeAnyCut", "DCAxy vs pT before any tkr cut;#it{p}_{T} (GeV/c);DCA_{xy} (cm)",
                     HistType::kTH2F, {{ptAxis}, {dcaAxis}});
    registryDeDx.add("hDCAzVsPt_beforeAnyCut", "DCAz vs pT before any tkr cut;#it{p}_{T} (GeV/c);DCA_{z} (cm)",
                     HistType::kTH2F, {{ptAxis}, {dcaAxis}});
    registryDeDx.add("hDCAxyVsPt_before", "DCAxy vs pT before cut;#it{p}_{T} (GeV/c);DCA_{xy} (cm)",
                     HistType::kTH2F, {{ptAxis}, {dcaAxis}});
    registryDeDx.add("hDCAzVsPt_before", "DCAz vs pT before cut;#it{p}_{T} (GeV/c);DCA_{z} (cm)",
                     HistType::kTH2F, {{ptAxis}, {dcaAxis}});
    registryDeDx.add("hDCAxyVsPt_after", "DCAxy vs pT after cut;#it{p}_{T} (GeV/c);DCA_{xy} (cm)",
                     HistType::kTH2F, {{ptAxis}, {dcaAxis}});
    registryDeDx.add("hDCAzVsPt_after", "DCAz vs pT after cut;#it{p}_{T} (GeV/c);DCA_{z} (cm)",
                     HistType::kTH2F, {{ptAxis}, {dcaAxis}});

    // Event Counter
    registryDeDx.add("evsel", "events selected", HistType::kTH1F, {{7, 0.5, 7.5, ""}});
    auto hstat = registryDeDx.get<TH1>(HIST("evsel"));
    auto* x = hstat->GetXaxis();
    x->SetBinLabel(AllEv, "AllEv");
    x->SetBinLabel(SelEigth, "SelEigth");
    x->SetBinLabel(ZVtxCut, "ZVtxCut");
    x->SetBinLabel(NoSameBunchPileup, "NoSameBunchPileup");
    x->SetBinLabel(GoodZvtxFT0vsPV, "GoodZvtxFT0vsPV");
    x->SetBinLabel(INELgt, label);
    x->SetBinLabel(GoodITS, "GoodITSLayersAll");

    // Track Prim Counter
    registryDeDx.add("trackselAll", "track selected all particles", HistType::kTH1F, {{5, 0.5, 5.5, ""}});
    auto htrackAll = registryDeDx.get<TH1>(HIST("trackselAll"));
    auto* xAll = htrackAll->GetXaxis();
    xAll->SetBinLabel(AllPri, "AllPri");
    xAll->SetBinLabel(SelectionPrim, "SelectionPrim");
    xAll->SetBinLabel(PhiVarCutPri, "PhiVarCutPri");
    xAll->SetBinLabel(NClTPCPIDCutPri, "NClTPCPIDCutPri");
    xAll->SetBinLabel(NClTPCFoundCutPri, "NClTPCFoundCutPri");

    registryDeDx.add("trackselSec", "track selected sec particles", HistType::kTH1F, {{38, 0.5, 38.5, ""}});
    auto htrackSec = registryDeDx.get<TH1>(HIST("trackselSec"));
    auto* xSec = htrackSec->GetXaxis();
    xSec->SetBinLabel(AllSec, "AllSec");
    xSec->SetBinLabel(V0CosPA, "V0CosPA");
    xSec->SetBinLabel(V0DecayRadius, "V0DecayRadius");
    xSec->SetBinLabel(V0Daughters, "V0Daughters");
    xSec->SetBinLabel(PhiVarCutSec, "PhiVarCutSec");
    xSec->SetBinLabel(NClTPCFoundCutSec, "NClTPCFoundCutSec");
    xSec->SetBinLabel(NClTPCPIDCutSec, "NClTPCPIDCutSec");
    xSec->SetBinLabel(AllK0s, "AllK0s");
    xSec->SetBinLabel(SingleTrackSelectionK0s, "SingleTrackSelectionK0s");
    xSec->SetBinLabel(V0TypeK0s, "V0TypeK0s");
    xSec->SetBinLabel(DCAtoVtxK0s, "DCAtoVtxK0s");
    xSec->SetBinLabel(Armenteros, "Armenteros");
    xSec->SetBinLabel(V0RapidityK0s, "V0RapidityK0s");
    xSec->SetBinLabel(V0ProperLifetimeK0s, "V0ProperLifetimeK0s");
    xSec->SetBinLabel(MassCutK0s, "MassCutK0s");
    xSec->SetBinLabel(MassVetoK0s, "MassVetoK0s");
    xSec->SetBinLabel(AllLambda, "AllLambda");
    xSec->SetBinLabel(SingleTrackSelectionLambda, "SingleTrackSelectionLambda");
    xSec->SetBinLabel(V0TypeLambda, "V0TypeLambda");
    xSec->SetBinLabel(DCAtoVtxLambda, "DCAtoVtxLambda");
    xSec->SetBinLabel(V0RapidityLambda, "V0RapidityLambda");
    xSec->SetBinLabel(V0ProperLifetimeLambda, "V0ProperLifetimeLambda");
    xSec->SetBinLabel(MassCutLambda, "MassCutLambda");
    xSec->SetBinLabel(MassVetoLambda, "MassVetoLambda");
    xSec->SetBinLabel(AllAntiLambda, "AllAntiLambda");
    xSec->SetBinLabel(SingleTrackSelectionAntiLambda, "SingleTrackSelectionAntiLambda");
    xSec->SetBinLabel(V0TypeAntiLambda, "V0TypeAntiLambda");
    xSec->SetBinLabel(DCAtoVtxAntiLambda, "DCAtoVtxAntiLambda");
    xSec->SetBinLabel(V0RapidityAntiLambda, "V0RapidityAntiLambda");
    xSec->SetBinLabel(V0ProperLifetimeAntiLambda, "V0ProperLifetimeAntiLambda");
    xSec->SetBinLabel(MassCutAntiLambda, "MassCutAntiLambda");
    xSec->SetBinLabel(MassVetoAntiLambda, "MassVetoAntiLambda");
    xSec->SetBinLabel(AllGamma, "AllGamma");
    xSec->SetBinLabel(SingleTrackSelectionGamma, "SingleTrackSelectionGamma");
    xSec->SetBinLabel(V0TypeGamma, "V0TypeGamma");
    xSec->SetBinLabel(V0RapidityGamma, "V0RapidityGamma");
    xSec->SetBinLabel(MassCutGamma, "MassCutGamma");
    xSec->SetBinLabel(MassVetoGamma, "MassVetoGamma");

    mySelectionPrim = myTrackSelection();
  }

  // Single-Track Selection
  template <typename T1, typename C>
  bool passedSingleTrackSelection(const T1& track, const C& /*collision*/)
  {
    // Single-Track Selections
    // if (!track.hasTPC())
    // return false;
    if (track.tpcNClsCrossedRows() < minNCrossedRowsTPC)
      return false;
    // if (track.tpcChi2NCl() > maxChi2TPC)
    // return false;
    if (track.eta() < etaMin || track.eta() > etaMax)
      return false;

    return true;
  }
  // DCA xy cut
  template <typename T1>
  bool passesDCAxyCut(const T1& track) const
  {
    const float maxDcaXY = nSigmaDCAxy.value * (dcaXYp0.value + dcaXYp1.value / std::pow(track.pt(), dcaXYp2.value)) / 3.0;
    return std::abs(track.dcaXY()) < maxDcaXY;
  }
  // DCA z cut
  template <typename T1>
  bool passesDCAzCut(const T1& track) const
  {
    if (nDCAzOption.value == DCAz1) {
      return std::abs(track.dcaZ()) < maxDCAz.value;
    } else if (nDCAzOption.value == DCAzpT) {
      const float maxiDcaZ = nSigmaDCAz.value * (dcaZp0.value + dcaZp1.value / std::pow(track.pt(), dcaZp2.value)) / 3.0;
      return std::abs(track.dcaZ()) < maxiDcaZ;
    }
    return true;
  }
  // Momentum
  template <typename T1>
  float getMomentum(const T1& track)
  {
    return (momentumMode == TpcInnerParam) ? track.tpcInnerParam() : track.p();
  };

  // General V0 Selections
  template <typename T1, typename C>
  bool passedV0Selection(const T1& v0, const C& /*collision*/)
  {
    if (v0.v0cosPA() < v0cospaMin)
      return false;
    registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::V0CosPA);

    if (v0.v0radius() < minimumV0Radius || v0.v0radius() > maximumV0Radius)
      return false;
    registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::V0DecayRadius);

    if (v0.dcaV0daughters() > dcaV0DaughtersMax)
      return false;
    registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::V0Daughters);

    return true;
  }

  // V0 Mass Veto
  template <typename T1>
  bool passedMassVeto(const T1& v0, bool vK0s, bool vLambda, bool vAntiLambda, bool vGamma)
  {
    if (vK0s && std::abs(v0.mK0Short() - MassK0Short) < vetoCfg.massVeto.value)
      return false;
    if (vLambda && std::abs(v0.mLambda() - MassLambda) < vetoCfg.massVeto.value)
      return false;
    if (vAntiLambda && std::abs(v0.mAntiLambda() - MassLambda) < vetoCfg.massVeto.value)
      return false;
    if (vGamma && std::abs(v0.mGamma() - MassGamma) < vetoCfg.massVetoGamma.value)
      return false;
    return true;
  }

  // K0s Selections
  template <typename T1, typename T2, typename C>
  bool passedK0Selection(const T1& v0, const T2& ntrack, const T2& ptrack,
                         const C& collision)
  {

    if (fillHist)
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::AllK0s);
    // Single-Track Selections
    if (!passedSingleTrackSelection(ptrack, collision))
      return false;
    if (!passedSingleTrackSelection(ntrack, collision))
      return false;
    double sigmap = 0.0;
    double sigman = 0.0;

    if (v0SelectionMode == V0TPC) {
      sigmap = ptrack.tpcNSigmaPi();
      sigman = ntrack.tpcNSigmaPi();
    } else if (v0SelectionMode == V0TOF) {
      sigmap = ptrack.tofNSigmaPi();
      sigman = ntrack.tofNSigmaPi();
    } else if (v0SelectionMode == V0TPCTOF) {
      sigmap = std::hypot(ptrack.tpcNSigmaPi(), ptrack.tofNSigmaPi());
      sigman = std::hypot(ntrack.tpcNSigmaPi(), ntrack.tofNSigmaPi());
    }

    if (v0SigmaMode == V0TOFAndSigma) {
      // TOF + sigma
      if (ptrack.tpcInnerParam() > tpcMomentumCut) {
        if (!ptrack.hasTOF())
          return false;
        if (std::abs(sigmap) > nsigmaMax)
          return false;
      }
      if (ntrack.tpcInnerParam() > tpcMomentumCut) {
        if (!ntrack.hasTOF())
          return false;
        if (std::abs(sigman) > nsigmaMax)
          return false;
      }
    } else if (v0SigmaMode == V0SigmaOnly) {
      // sigma only
      if (std::abs(sigmap) > nsigmaMax)
        return false;
      if (std::abs(sigman) > nsigmaMax)
        return false;
    }

    if (fillHist)
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::SingleTrackSelectionK0s);

    if (v0.v0Type() != v0TypeSelection) // V0 type selection
      return false;
    if (fillHist)
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::V0TypeK0s);

    if (std::fabs(v0.dcapostopv()) < dcaPionsFromK0s) // DCA selection
      return false;
    if (std::fabs(v0.dcanegtopv()) < dcaPionsFromK0s) // DCA selection
      return false;
    if (fillHist)
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::DCAtoVtxK0s);

    if (armPodCut * v0.qtarm() < std::abs(v0.alpha())) // Armenteros-Podolanski cut
      return false;
    if (fillHist)
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::Armenteros);

    if (std::abs(v0.yK0Short()) > v0rapidityCut) // Rapidity selection
      return false;
    if (fillHist)
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::V0RapidityK0s);

    float properLifetime = v0.distovertotmom(collision.posX(), collision.posY(), collision.posZ()) * MassK0Short;
    if (properLifetime > v0ProperLifetimeCutK0s) // Proper lifetime
      return false;
    if (fillHist) {
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::V0ProperLifetimeK0s);
      registryDeDx.fill(HIST("hMassVsPtK0s"), v0.mK0Short(), v0.pt());
    }

    if (std::abs(v0.mK0Short() - MassK0Short) > massCutCfg.invMassCutK0s.value) // Invarian mass
      return false;
    if (fillHist)
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::MassCutK0s);

    // Veto Lambda, AntiLambda and gamma hypotheses
    if (!passedMassVeto(v0, false, true, true, true))
      return false;
    if (fillHist)
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::MassVetoK0s);

    return true;
  }

  // Lambda Selections
  template <typename T1, typename T2, typename C>
  bool passedLambdaSelection(const T1& v0, const T2& ntrack, const T2& ptrack,
                             const C& collision)
  {

    if (fillHist)
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::AllLambda);
    // Single-Track Selections
    if (!passedSingleTrackSelection(ptrack, collision))
      return false;
    if (!passedSingleTrackSelection(ntrack, collision))
      return false;

    double sigmap = 0.0;
    double sigman = 0.0;

    if (v0SelectionMode == V0TPC) {
      sigmap = ptrack.tpcNSigmaPr();
      sigman = ntrack.tpcNSigmaPi();
    } else if (v0SelectionMode == V0TOF) {
      sigmap = ptrack.tofNSigmaPr();
      sigman = ntrack.tofNSigmaPi();
    } else if (v0SelectionMode == V0TPCTOF) {
      sigmap = std::hypot(ptrack.tpcNSigmaPr(), ptrack.tofNSigmaPr());
      sigman = std::hypot(ntrack.tpcNSigmaPi(), ntrack.tofNSigmaPi());
    }

    if (v0SigmaMode == V0TOFAndSigma) {
      // TOF + sigma
      if (ptrack.tpcInnerParam() > tpcMomentumCut) {
        if (!ptrack.hasTOF())
          return false;
        if (std::abs(sigmap) > nsigmaMax)
          return false;
      }
      if (ntrack.tpcInnerParam() > tpcMomentumCut) {
        if (!ntrack.hasTOF())
          return false;
        if (std::abs(sigman) > nsigmaMax)
          return false;
      }
    } else if (v0SigmaMode == V0SigmaOnly) {
      // sigma only
      if (std::abs(sigmap) > nsigmaMax)
        return false;
      if (std::abs(sigman) > nsigmaMax)
        return false;
    }

    if (fillHist)
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::SingleTrackSelectionLambda);

    if (v0.v0Type() != v0TypeSelection) // V0 type selection
      return false;
    if (fillHist)
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::V0TypeLambda);

    if (std::fabs(v0.dcapostopv()) < dcaProtonsFromLambda) // DCA selection
      return false;
    if (std::fabs(v0.dcanegtopv()) < dcaPionsFromLambda) // DCA selection
      return false;
    if (fillHist)
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::DCAtoVtxLambda);

    if (std::abs(v0.yLambda()) > v0rapidityCut) // Rapidity selection
      return false;
    if (fillHist)
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::V0RapidityLambda);

    float properLifetime = v0.distovertotmom(collision.posX(), collision.posY(), collision.posZ()) * MassLambda;
    if (properLifetime > v0ProperLifetimeCutLambda) // Proper lifetime
      return false;
    if (fillHist) {
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::V0ProperLifetimeLambda);
      registryDeDx.fill(HIST("hMassVsPtLambda"), v0.mLambda(), v0.pt());
    }

    if (std::abs(v0.mLambda() - MassLambda) > massCutCfg.invMassCutLambda.value) // Invarian mass
      return false;
    if (fillHist)
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::MassCutLambda);

    // Veto K0s, AntiLambda and gamma hypotheses
    if (!passedMassVeto(v0, true, false, true, true))
      return false;
    if (fillHist)
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::MassVetoLambda);

    return true;
  }

  // AntiLambda Selections
  template <typename T1, typename T2, typename C>
  bool passedAntiLambdaSelection(const T1& v0, const T2& ntrack,
                                 const T2& ptrack, const C& collision)
  {
    if (fillHist)
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::AllAntiLambda);

    // Single-Track Selections
    if (!passedSingleTrackSelection(ptrack, collision))
      return false;
    if (!passedSingleTrackSelection(ntrack, collision))
      return false;
    double sigmap = 0.0;
    double sigman = 0.0;

    if (v0SelectionMode == V0TPC) {
      sigmap = ptrack.tpcNSigmaPi();
      sigman = ntrack.tpcNSigmaPr();
    } else if (v0SelectionMode == V0TOF) {
      sigmap = ptrack.tofNSigmaPi();
      sigman = ntrack.tofNSigmaPr();
    } else if (v0SelectionMode == V0TPCTOF) {
      sigmap = std::hypot(ptrack.tpcNSigmaPi(), ptrack.tofNSigmaPi());
      sigman = std::hypot(ntrack.tpcNSigmaPr(), ntrack.tofNSigmaPr());
    }

    if (v0SigmaMode == V0TOFAndSigma) {
      // TOF + sigma
      if (ptrack.tpcInnerParam() > tpcMomentumCut) {
        if (!ptrack.hasTOF())
          return false;
        if (std::abs(sigmap) > nsigmaMax)
          return false;
      }
      if (ntrack.tpcInnerParam() > tpcMomentumCut) {
        if (!ntrack.hasTOF())
          return false;
        if (std::abs(sigman) > nsigmaMax)
          return false;
      }
    } else if (v0SigmaMode == V0SigmaOnly) {
      // sigma only
      if (std::abs(sigmap) > nsigmaMax)
        return false;
      if (std::abs(sigman) > nsigmaMax)
        return false;
    }

    if (fillHist)
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::SingleTrackSelectionAntiLambda);

    // Select V0 type
    if (v0.v0Type() != v0TypeSelection) // V0 type selection
      return false;
    if (fillHist)
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::V0TypeAntiLambda);

    if (std::fabs(v0.dcapostopv()) < dcaPionsFromLambda) // DCA selection
      return false;
    if (std::fabs(v0.dcanegtopv()) < dcaProtonsFromLambda) // DCA selection
      return false;
    if (fillHist)
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::DCAtoVtxAntiLambda);

    if (std::abs(v0.yLambda()) > v0rapidityCut) // Rapidity selection
      return false;
    if (fillHist)
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::V0RapidityAntiLambda);

    float properLifetime = v0.distovertotmom(collision.posX(), collision.posY(), collision.posZ()) * MassLambda;
    if (properLifetime > v0ProperLifetimeCutLambda) // Proper lifetime
      return false;
    if (fillHist) {
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::V0ProperLifetimeAntiLambda);
      registryDeDx.fill(HIST("hMassVsPtAntiLambda"), v0.mAntiLambda(), v0.pt());
    }

    if (std::abs(v0.mAntiLambda() - MassLambda) > massCutCfg.invMassCutLambda.value) // Invarian mass
      return false;
    if (fillHist)
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::MassCutAntiLambda);

    // Veto K0s, Lambda and gamma hypotheses
    if (!passedMassVeto(v0, true, true, false, true))
      return false;
    if (fillHist)
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::MassVetoAntiLambda);

    return true;
  }

  // Gamma Selections
  template <typename T1, typename T2, typename C>
  bool passedGammaSelection(const T1& v0, const T2& ntrack, const T2& ptrack,
                            const C& collision)
  {
    if (fillHist)
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::AllGamma);

    // Single-Track Selections
    if (!passedSingleTrackSelection(ptrack, collision))
      return false;
    if (!passedSingleTrackSelection(ntrack, collision))
      return false;

    double sigmap = 0.0;
    double sigman = 0.0;

    if (v0SelectionMode == V0TPC) {
      sigmap = ptrack.tpcNSigmaEl();
      sigman = ntrack.tpcNSigmaEl();
    } else if (v0SelectionMode == V0TOF) {
      sigmap = ptrack.tofNSigmaEl();
      sigman = ntrack.tofNSigmaEl();
    } else if (v0SelectionMode == V0TPCTOF) {
      sigmap = std::hypot(ptrack.tpcNSigmaEl(), ptrack.tofNSigmaEl());
      sigman = std::hypot(ntrack.tpcNSigmaEl(), ntrack.tofNSigmaEl());
    }

    if (v0SigmaMode == V0TOFAndSigma) {
      // TOF + sigma
      if (ptrack.tpcInnerParam() > tpcMomentumCut) {
        if (!ptrack.hasTOF())
          return false;
        if (std::abs(sigmap) > nsigmaMax)
          return false;
      }
      if (ntrack.tpcInnerParam() > tpcMomentumCut) {
        if (!ntrack.hasTOF())
          return false;
        if (std::abs(sigman) > nsigmaMax)
          return false;
      }
    } else if (v0SigmaMode == V0SigmaOnly) {
      // sigma only
      if (std::abs(sigmap) > nsigmaMax)
        return false;
      if (std::abs(sigman) > nsigmaMax)
        return false;
    }

    if (fillHist)
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::SingleTrackSelectionGamma);

    if (v0.v0Type() != v0TypeSelectionGamma) // V0 type selection
      return false;
    if (fillHist)
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::V0TypeGamma);

    const float yGamma = RecoDecay::y(std::array{v0.px(), v0.py(), v0.pz()}, MassGamma);
    if (std::abs(yGamma) > v0rapidityCut) // Rapidity selection
      return false;
    if (fillHist) {
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::V0RapidityGamma);
      registryDeDx.fill(HIST("hMassVsPtGamma"), v0.mGamma(), v0.pt());
    }

    if (std::abs(v0.mGamma() - MassGamma) > massCutCfg.invMassCutGamma.value) // Invarian mass
      return false;
    if (fillHist)
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::MassCutGamma);

    // Veto K0s, Lambda and AntiLambda hypotheses
    if (!passedMassVeto(v0, true, true, true, false))
      return false;
    if (fillHist)
      registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::MassVetoGamma);

    return true;
  }
  // Magnetic field
  int getMagneticField(uint64_t timestamp)
  {
    static o2::parameters::GRPMagField* grpo = nullptr;
    if (grpo == nullptr) {
      grpo = ccdb->getForTimeStamp<o2::parameters::GRPMagField>("GLO/Config/GRPMagField", timestamp);
      if (grpo == nullptr) {
        LOGF(fatal, "GRP object not found for timestamp %llu", timestamp);
        return 0;
      }
      LOGF(info, "Retrieved GRP for timestamp %llu with magnetic field of %d kG", timestamp, grpo->getNominalL3Field());
    }
    return grpo->getNominalL3Field();
  }
  // Phi cut
  template <typename T>
  bool passedPhiCutPri(const T& trk, float magField)
  {
    float p = trk.p();
    float pt = trk.pt();
    float phi = trk.phi();
    int charge = trk.sign();
    auto nTPCCl = trk.tpcNClsFound();
    auto nTPCPIDCl = trk.tpcNClsPID();

    if (pt < pTcut)
      return true;

    if (magField < 0) // for negatve polarity field
      phi = o2::constants::math::TwoPI - phi;
    if (charge < 0) // for negatve charge
      phi = o2::constants::math::TwoPI - phi;

    // to center gap in the middle
    phi += o2::constants::math::PI / 18.0f;
    phi = std::fmod(phi, o2::constants::math::PI / 9.0f);

    registryDeDx.fill(HIST("hpt_vs_phi_NclFound_TPC_Before"), pt, phi, nTPCCl);
    registryDeDx.fill(HIST("hp_vs_phi_NclFound_TPC_Before"), p, phi, nTPCCl);
    registryDeDx.fill(HIST("hpt_vs_phi_NclPID_TPC_Before"), pt, phi, nTPCPIDCl);
    registryDeDx.fill(HIST("hp_vs_phi_NclPID_TPC_Before"), p, phi, nTPCPIDCl);

    // cut phi
    if (phi < fphiCutHigh->Eval(pt) && phi > fphiCutLow->Eval(pt))
      return false; // reject track

    registryDeDx.fill(HIST("hpt_vs_phi_NclFound_TPC_After"), pt, phi, nTPCCl);
    registryDeDx.fill(HIST("hp_vs_phi_NclFound_TPC_After"), p, phi, nTPCCl);
    registryDeDx.fill(HIST("hpt_vs_phi_NclPID_TPC_After"), pt, phi, nTPCPIDCl);
    registryDeDx.fill(HIST("hp_vs_phi_NclPID_TPC_After"), p, phi, nTPCPIDCl);

    return true;
  }

  // NclCutTPC
  template <typename T>
  bool passedNClTPCFoundCutPri(const T& trk)
  {
    float eta = trk.eta();
    float sigP = trk.sign() * getMomentum(trk);
    auto nTPCCl = trk.tpcNClsFound();

    int etaIndex = -1;
    for (int i = 0; i < EtaIntervals; ++i) {
      if (eta >= EtaCut[i] && eta < EtaCut[i + 1]) {
        etaIndex = i;
        break;
      }
    }
    if (etaIndex == -1)
      return false;

    if (sigP < 0) {
      hNclFoundTPCNegBefore[etaIndex]->Fill(nTPCCl, trk.tpcSignal(), std::abs(sigP));
    } else {
      hNclFoundTPCPosBefore[etaIndex]->Fill(nTPCCl, trk.tpcSignal(), sigP);
    }

    if (nTPCCl < minTPCnClsFound)
      return false;

    if (sigP < 0) {
      hNclFoundTPCNegAfter[etaIndex]->Fill(nTPCCl, trk.tpcSignal(), std::abs(sigP));
    } else {
      hNclFoundTPCPosAfter[etaIndex]->Fill(nTPCCl, trk.tpcSignal(), sigP);
    }

    return true;
  }

  // NclPIDCutTPC
  template <typename T>
  bool passedNClTPCPIDCutPri(const T& trk)
  {
    float eta = trk.eta();
    float sigP = trk.sign() * getMomentum(trk);
    auto nTPCCl = trk.tpcNClsPID();

    int etaIndex = -1;
    for (int i = 0; i < EtaIntervals; ++i) {
      if (eta >= EtaCut[i] && eta < EtaCut[i + 1]) {
        etaIndex = i;
        break;
      }
    }
    if (etaIndex == -1)
      return false;

    if (sigP < 0) {
      hNclPIDTPCNegBefore[etaIndex]->Fill(nTPCCl, trk.tpcSignal(), std::abs(sigP));
    } else {
      hNclPIDTPCPosBefore[etaIndex]->Fill(nTPCCl, trk.tpcSignal(), sigP);
    }

    if (nTPCCl < minTPCnClsPID)
      return false;

    if (sigP < 0) {
      hNclPIDTPCNegAfter[etaIndex]->Fill(nTPCCl, trk.tpcSignal(), std::abs(sigP));
    } else {
      hNclPIDTPCPosAfter[etaIndex]->Fill(nTPCCl, trk.tpcSignal(), sigP);
    }

    return true;
  }

  // Phi cut Secondaries
  template <typename T>
  bool passedPhiCutSecondaries(const T& trk, float magField)
  {
    float pt = trk.pt();
    float phi = trk.phi();
    int charge = trk.sign();

    if (pt < pTcut)
      return true;

    if (magField < 0) // for negatve polarity field
      phi = o2::constants::math::TwoPI - phi;
    if (charge < 0) // for negatve charge
      phi = o2::constants::math::TwoPI - phi;

    // to center gap in the middle
    phi += o2::constants::math::PI / 18.0f;
    phi = std::fmod(phi, o2::constants::math::PI / 9.0f);

    // cut phi, reject track if inside the gap
    return (phi >= fphiCutHigh->Eval(pt)) || (phi <= fphiCutLow->Eval(pt));
  }

  // NclCutTPC
  template <typename T>
  bool passedNClTPCFoundCutSecondaries(const T& trk)
  {
    return trk.tpcNClsFound() >= minTPCnClsFound;
  }

  // NclCutPIDTPC secondary
  template <typename T>
  bool passedNClTPCPIDCutSecondaries(const T& trk)
  {
    return trk.tpcNClsPID() >= minTPCnClsPID;
  }

  // Get Multiplicity
  template <typename T>
  float getMultiplicity(const T& collision)
  {
    switch (multiplicityEstimator) {
      case MultSelectionMode::NoMultiplicity: // No multiplicity
        return 50.f;                          // to check if its filled
        break;
      case MultSelectionMode::MultFV0A: // MultFV0M
        return collision.multZeqFV0A();
        break;
      case MultSelectionMode::MultFT0M:
        return collision.multZeqFT0A() + collision.multZeqFT0C();
        break;
      case MultSelectionMode::MultFDDM: // MultFDDM
        return collision.multZeqFDDA() + collision.multZeqFDDC();
        break;
      case MultSelectionMode::MultTracklets: // MultTracklets
        return 0.f;                          // Undefined in Run3
        break;
      case MultSelectionMode::MultTPC: // MultTPC
        return collision.multTPC();
        break;
      case MultSelectionMode::MultNTracksPV: // MultNTracksPV
        return collision.multZeqNTracksPV();
        break;
      case MultSelectionMode::MultNTracksPVeta1: // MultNTracksPVeta1
        return collision.multNTracksPVeta1();
        break;
      case MultSelectionMode::CentralityFT0C: // Centrality FT0C
        return collision.centFT0C();
        break;
      case MultSelectionMode::CentralityFT0M: // Centrality FT0M
        return collision.centFT0M();
        break;
      default:
        LOG(fatal) << "Unknown multiplicity estimator: " << multiplicityEstimator;
        return 0.f;
    }
  }
  // Process Data
  void process(SelectedCollisions::iterator const& collision, BCsRun3 const& /**/,
               aod::V0Datas const& fullV0s, PIDTracks const& tracks)
  {
    registryDeDx.fill(HIST("evsel"), EvCutLabel::AllEv);
    // Event Selection
    if (!collision.sel8())
      return;

    registryDeDx.fill(HIST("evsel"), EvCutLabel::SelEigth);

    if (std::abs(collision.posZ()) > maxZDistanceToIP)
      return;

    registryDeDx.fill(HIST("evsel"), EvCutLabel::ZVtxCut);

    if (nPileUp) {
      if (!collision.selection_bit(o2::aod::evsel::kNoSameBunchPileup))
        return;
      registryDeDx.fill(HIST("evsel"), EvCutLabel::NoSameBunchPileup);
    }

    if (nGoodZvtx) {
      if (!collision.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV))
        return;
      registryDeDx.fill(HIST("evsel"), EvCutLabel::GoodZvtxFT0vsPV);
    }

    if (nGoodITS) {
      if (!collision.selection_bit(o2::aod::evsel::kIsGoodITSLayersAll))
        return;
      registryDeDx.fill(HIST("evsel"), EvCutLabel::GoodITS);
    }

    if (nINELSelectionMode == NoSelINEL) {
      registryDeDx.fill(HIST("evsel"), EvCutLabel::INELgt);
    } else if (nINELSelectionMode == SelINELgt0) {
      if (!collision.isInelGt0())
        return;
      registryDeDx.fill(HIST("evsel"), EvCutLabel::INELgt);
    } else if (nINELSelectionMode == SelINELgt1) {
      if (!collision.isInelGt1())
        return;
      registryDeDx.fill(HIST("evsel"), EvCutLabel::INELgt);
    }

    // Event Counter
    registryDeDx.fill(HIST("histRecVtxZData"), collision.posZ());

    // For magnetic field
    const auto& foundBC = collision.foundBC_as<BCsRun3>();
    const uint64_t timeStamp{foundBC.timestamp()};
    const int magField{getMagneticField(timeStamp)};

    float centrality = getMultiplicity(collision);
    if (centrality < CentClasses[0] || centrality > CentClasses[10])
      return;

    // Event Counter by cent
    registryDeDx.fill(HIST("histCentrality"), centrality);

    for (const auto& trk : tracks) {
      registryDeDx.fill(HIST("trackselAll"), TrkPriCutLabel::AllPri);

      // Ncl distribution before cuts
      registryDeDx.fill(HIST("hTPCClustersBefore"), trk.tpcNClsFound());
      registryDeDx.fill(HIST("hTPCPIDBefore"), trk.tpcNClsPID());

      // Before DCA any tkr cuts
      registryDeDx.fill(HIST("hDCAxyVsPt_beforeAnyCut"), trk.pt(), trk.dcaXY());
      registryDeDx.fill(HIST("hDCAzVsPt_beforeAnyCut"), trk.pt(), trk.dcaZ());

      // track Selection wo DCA
      if (!mySelectionPrim.IsSelected(trk))
        continue;

      // Before DCA cuts
      registryDeDx.fill(HIST("hDCAxyVsPt_before"), trk.pt(), trk.dcaXY());
      registryDeDx.fill(HIST("hDCAzVsPt_before"), trk.pt(), trk.dcaZ());

      // DCA cuts
      if (!passesDCAxyCut(trk))
        continue;
      if (!passesDCAzCut(trk))
        continue;

      // After DCA cuts
      registryDeDx.fill(HIST("hDCAxyVsPt_after"), trk.pt(), trk.dcaXY());
      registryDeDx.fill(HIST("hDCAzVsPt_after"), trk.pt(), trk.dcaZ());

      registryDeDx.fill(HIST("trackselAll"), TrkPriCutLabel::SelectionPrim);
      // For pt
      registryDeDx.fill(HIST("Tracks_vs_pT_all"), trk.pt());

      // phi and Ncl cut
      if (phiCutCfg.phiVarCut.value) {
        if (!passedPhiCutPri(trk, magField))
          continue;
        registryDeDx.fill(HIST("trackselAll"), TrkPriCutLabel::PhiVarCutPri);
      }

      // NCl cut PID TPC
      registryDeDx.fill(HIST("heta_vs_NclPID_TPC_Before_Primary"), trk.eta(), trk.tpcNClsPID());
      if (nClTPCPIDCut) {
        if (!passedNClTPCPIDCutPri(trk))
          continue;
        registryDeDx.fill(HIST("trackselAll"), TrkPriCutLabel::NClTPCPIDCutPri);
      }

      registryDeDx.fill(HIST("heta_vs_NclPID_TPC_After_Primary"), trk.eta(), trk.tpcNClsPID());

      // NCl cut TPC
      registryDeDx.fill(HIST("heta_vs_NclFound_TPC_Before_Primary"), trk.eta(), trk.tpcNClsFound());
      if (nClTPCFoundCut) {
        if (!passedNClTPCFoundCutPri(trk))
          continue;
        registryDeDx.fill(HIST("trackselAll"), TrkPriCutLabel::NClTPCFoundCutPri);
      }

      registryDeDx.fill(HIST("heta_vs_NclFound_TPC_After_Primary"), trk.eta(), trk.tpcNClsFound());
      // For pt + cuts
      registryDeDx.fill(HIST("Tracks_vs_pT_all_cuts"), trk.pt());

      // Ncl distribution After all cuts
      registryDeDx.fill(HIST("hTPCClustersAfter"), trk.tpcNClsFound());
      registryDeDx.fill(HIST("hTPCPIDAfter"), trk.tpcNClsPID());

      float p = getMomentum(trk);
      float pT = trk.pt();

      // MIP calibration for pions
      if (getMomentum(trk) >= pionMin && getMomentum(trk) <= pionMax) {
        if (calibrationMode) {
          if (separateCharges) {
            if (trk.sign() < 0) {
              registryDeDx.fill(HIST("hdEdx_vs_eta_Neg_Pi"), trk.eta(), trk.tpcSignal());
            } else {
              registryDeDx.fill(HIST("hdEdx_vs_eta_Pos_Pi"), trk.eta(), trk.tpcSignal());
            }
          } else {
            registryDeDx.fill(HIST("hdEdx_vs_eta_Pi"), trk.eta(), trk.tpcSignal());
          }

        } else {
          for (int i = 0; i < EtaIntervals; ++i) {
            if (trk.eta() >= EtaCut[i] && trk.eta() < EtaCut[i + 1]) {
              if (separateCharges) {
                if (trk.sign() < 0) {
                  registryDeDx.fill(HIST("hdEdx_vs_eta_Neg_calibrated_Pi"), trk.eta(), trk.tpcSignal() * 50 / calibrationFactorNeg->at(i));
                } else {
                  registryDeDx.fill(HIST("hdEdx_vs_eta_Pos_calibrated_Pi"), trk.eta(), trk.tpcSignal() * 50 / calibrationFactorPos->at(i));
                }
              } else {
                if (trk.sign() < 0) {
                  registryDeDx.fill(HIST("hdEdx_vs_eta_calibrated_Pi"), trk.eta(), trk.tpcSignal() * 50 / calibrationFactorNeg->at(i));
                } else {
                  registryDeDx.fill(HIST("hdEdx_vs_eta_calibrated_Pi"), trk.eta(), trk.tpcSignal() * 50 / calibrationFactorPos->at(i));
                }
              }
            }
          }
        }
      }
      // Beta from TOF
      if (separateCharges) {
        if (trk.sign() < 0) {
          registryDeDx.fill(HIST("hbeta_vs_p_Neg"), p, trk.beta());
        } else {
          registryDeDx.fill(HIST("hbeta_vs_p_Pos"), p, trk.beta());
        }
      } else {
        registryDeDx.fill(HIST("hbeta_vs_p"), p, trk.beta());
      }

      // Electrons from TOF
      if (std::abs(trk.beta() - 1) < elTofCut) { // beta cut
        if (calibrationMode) {
          if (separateCharges) {
            if (trk.sign() < 0) {
              registryDeDx.fill(HIST("hdEdx_vs_eta_vs_p_Neg_El"), trk.eta(), trk.tpcSignal(), p);
            } else {
              registryDeDx.fill(HIST("hdEdx_vs_eta_vs_p_Pos_El"), trk.eta(), trk.tpcSignal(), p);
            }
          } else {
            registryDeDx.fill(HIST("hdEdx_vs_eta_vs_p_El"), trk.eta(), trk.tpcSignal(), p);
          }
        } else {
          for (int i = 0; i < EtaIntervals; ++i) {
            if (trk.eta() >= EtaCut[i] && trk.eta() < EtaCut[i + 1]) {
              if (separateCharges) {
                if (trk.sign() < 0) {
                  registryDeDx.fill(HIST("hdEdx_vs_eta_vs_p_Neg_calibrated_El"), trk.eta(), trk.tpcSignal() * 50 / calibrationFactorNeg->at(i), p);
                } else {
                  registryDeDx.fill(HIST("hdEdx_vs_eta_vs_p_Pos_calibrated_El"), trk.eta(), trk.tpcSignal() * 50 / calibrationFactorPos->at(i), p);
                }
              } else {
                if (trk.sign() < 0) {
                  registryDeDx.fill(HIST("hdEdx_vs_eta_vs_p_calibrated_El"), trk.eta(), trk.tpcSignal() * 50 / calibrationFactorNeg->at(i), p);
                } else {
                  registryDeDx.fill(HIST("hdEdx_vs_eta_vs_p_calibrated_El"), trk.eta(), trk.tpcSignal() * 50 / calibrationFactorPos->at(i), p);
                }
              }
            }
          }
        }
      }
      // pions from TOF
      if (trk.beta() > pionTofCut && trk.beta() < pionTofCut + 0.05) { // beta cut
        if (calibrationMode) {
          if (separateCharges) {
            if (trk.sign() < 0) {
              registryDeDx.fill(HIST("hdEdx_vs_eta_vs_p_Neg_TOF"), trk.eta(), trk.tpcSignal(), p);
            } else {
              registryDeDx.fill(HIST("hdEdx_vs_eta_vs_p_Pos_TOF"), trk.eta(), trk.tpcSignal(), p);
            }
          } else {
            registryDeDx.fill(HIST("hdEdx_vs_eta_vs_p_TOF"), trk.eta(), trk.tpcSignal(), p);
          }
        } else {
          for (int i = 0; i < EtaIntervals; ++i) {
            if (trk.eta() >= EtaCut[i] && trk.eta() < EtaCut[i + 1]) {
              if (separateCharges) {
                if (trk.sign() < 0) {
                  registryDeDx.fill(HIST("hdEdx_vs_eta_vs_p_Neg_calibrated_TOF"), trk.eta(), trk.tpcSignal() * 50 / calibrationFactorNeg->at(i), p);
                } else {
                  registryDeDx.fill(HIST("hdEdx_vs_eta_vs_p_Pos_calibrated_TOF"), trk.eta(), trk.tpcSignal() * 50 / calibrationFactorPos->at(i), p);
                }
              } else {
                if (trk.sign() < 0) {
                  registryDeDx.fill(HIST("hdEdx_vs_eta_vs_p_calibrated_TOF"), trk.eta(), trk.tpcSignal() * 50 / calibrationFactorNeg->at(i), p);
                } else {
                  registryDeDx.fill(HIST("hdEdx_vs_eta_vs_p_calibrated_TOF"), trk.eta(), trk.tpcSignal() * 50 / calibrationFactorPos->at(i), p);
                }
              }
            }
          }
        }
      }

      // pions from TOF w nsigma
      if (!calibrationMode) {
        if (trk.hasTOF() && trk.goodTOFMatch()) {
          const double sigmaPi = std::hypot(trk.tpcNSigmaPi(), trk.tofNSigmaPi());
          if (std::abs(sigmaPi) < nsigmaMaxTOF) {
            for (int i = 0; i < EtaIntervals; ++i) {
              if (trk.eta() >= EtaCut[i] && trk.eta() < EtaCut[i + 1]) {
                if (separateCharges) {
                  if (trk.sign() < 0) {
                    registryDeDx.fill(HIST("hdEdx_vs_eta_vs_p_Neg_calibrated_TOF2"), trk.eta(), trk.tpcSignal() * 50 / calibrationFactorNeg->at(i), p);
                  } else {
                    registryDeDx.fill(HIST("hdEdx_vs_eta_vs_p_Pos_calibrated_TOF2"), trk.eta(), trk.tpcSignal() * 50 / calibrationFactorPos->at(i), p);
                  }
                } else {
                  if (trk.sign() < 0) {
                    registryDeDx.fill(HIST("hdEdx_vs_eta_vs_p_calibrated_TOF2"), trk.eta(), trk.tpcSignal() * 50 / calibrationFactorNeg->at(i), p);
                  } else {
                    registryDeDx.fill(HIST("hdEdx_vs_eta_vs_p_calibrated_TOF2"), trk.eta(), trk.tpcSignal() * 50 / calibrationFactorPos->at(i), p);
                  }
                }
              }
            }
          }
        }
      }

      registryDeDx.fill(HIST("hdEdx_vs_phi"), trk.phi(), trk.tpcSignal());

      if (!calibrationMode) {
        int centIndex = -1;
        for (int j = 0; j < CentralityClasses; ++j) {
          if (centrality >= CentClasses[j] && centrality < CentClasses[j + 1]) {
            centIndex = j;
            break;
          }
        }
        if (centIndex == -1)
          continue;

        for (int i = 0; i < EtaIntervals; ++i) {
          if (trk.eta() >= EtaCut[i] && trk.eta() < EtaCut[i + 1]) {
            if (separateCharges) {
              if (trk.sign() > 0) {
                hDedxvsMomentumPos[0]->Fill(p, trk.tpcSignal() * 50 / calibrationFactorPos->at(i), trk.eta());
                registryDeDx.fill(HIST("heta_vs_pt_vs_p_all_Pos"), trk.eta(), trk.pt(), trk.p());
                hDedxVsMomentumVsCentPos[centIndex]->Fill(p, trk.tpcSignal() * 50 / calibrationFactorPos->at(i), trk.eta());
                hDedxVspTVsCent[centIndex]->Fill(pT, trk.tpcSignal() * 50 / calibrationFactorPos->at(i), trk.eta());
                hDedxVspTVsCent[10]->Fill(pT, trk.tpcSignal() * 50 / calibrationFactorPos->at(i), trk.eta());
                hMomentumVsEtaPos[centIndex]->Fill(trk.eta(), p);
                hMomentumVsEtaPos[10]->Fill(trk.eta(), p);
                hpTVsEtaPos[centIndex]->Fill(trk.eta(), pT);
                hpTVsEtaPos[10]->Fill(trk.eta(), pT);
              } else {
                hDedxvsMomentumNeg[0]->Fill(p, trk.tpcSignal() * 50 / calibrationFactorNeg->at(i), trk.eta());
                registryDeDx.fill(HIST("heta_vs_pt_vs_p_all_Neg"), trk.eta(), trk.pt(), trk.p());
                hDedxVsMomentumVsCentNeg[centIndex]->Fill(p, trk.tpcSignal() * 50 / calibrationFactorNeg->at(i), trk.eta());
                hDedxVspTVsCent[centIndex]->Fill(pT, trk.tpcSignal() * 50 / calibrationFactorNeg->at(i), trk.eta());
                hDedxVspTVsCent[10]->Fill(pT, trk.tpcSignal() * 50 / calibrationFactorNeg->at(i), trk.eta());
                hMomentumVsEtaNeg[centIndex]->Fill(trk.eta(), p);
                hMomentumVsEtaNeg[10]->Fill(trk.eta(), p);
                hpTVsEtaNeg[centIndex]->Fill(trk.eta(), pT);
                hpTVsEtaNeg[10]->Fill(trk.eta(), pT);
              }
            } else {
              registryDeDx.fill(HIST("heta_vs_pt_vs_p_all"), trk.eta(), trk.pt(), trk.p());
              hMomentumVsEta[centIndex]->Fill(trk.eta(), p);
              hMomentumVsEta[10]->Fill(trk.eta(), p);
              hpTVsEta[centIndex]->Fill(trk.eta(), pT);
              hpTVsEta[10]->Fill(trk.eta(), pT);
              if (trk.sign() > 0) {
                hDedxvsMomentum[0]->Fill(p, trk.tpcSignal() * 50 / calibrationFactorPos->at(i), trk.eta());
                hDedxVsMomentumVsCent[centIndex]->Fill(p, trk.tpcSignal() * 50 / calibrationFactorPos->at(i), trk.eta());
                hDedxVspTVsCentCh[centIndex]->Fill(pT, trk.tpcSignal() * 50 / calibrationFactorPos->at(i), trk.eta());
                hDedxVspTVsCentCh[10]->Fill(pT, trk.tpcSignal() * 50 / calibrationFactorPos->at(i), trk.eta());
              } else {
                hDedxvsMomentum[0]->Fill(p, trk.tpcSignal() * 50 / calibrationFactorNeg->at(i), trk.eta());
                hDedxVsMomentumVsCent[centIndex]->Fill(p, trk.tpcSignal() * 50 / calibrationFactorNeg->at(i), trk.eta());
                hDedxVspTVsCentCh[centIndex]->Fill(pT, trk.tpcSignal() * 50 / calibrationFactorNeg->at(i), trk.eta());
                hDedxVspTVsCentCh[10]->Fill(pT, trk.tpcSignal() * 50 / calibrationFactorNeg->at(i), trk.eta());
              }
            }
          }
        }
      }
    }

    // Loop over Reconstructed V0s
    if (!calibrationMode) {
      for (const auto& v0 : fullV0s) {

        // Standard V0 Selections
        registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::AllSec);

        if (!passedV0Selection(v0, collision)) {
          continue;
        }

        // Positive and Negative Tracks
        const auto& posTrack = v0.posTrack_as<PIDTracks>();
        const auto& negTrack = v0.negTrack_as<PIDTracks>();

        /*if (!posTrack.passedTPCRefit())
          continue;
        if (!negTrack.passedTPCRefit())
          continue;*/

        // registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::TPCRefit);
        //  phi and Ncl cut
        if (phiCutCfg.phiVarCut.value) {
          if (!passedPhiCutSecondaries(posTrack, magField))
            continue;

          if (!passedPhiCutSecondaries(negTrack, magField))
            continue;

          registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::PhiVarCutSec);
        }

        fillHist = false;
        // K0s Selection
        if (passedK0Selection(v0, negTrack, posTrack, collision)) {
          registryDeDx.fill(HIST("heta_vs_NclPID_TPC_Before_PionsK0s"), posTrack.eta(), posTrack.tpcNClsPID());
          registryDeDx.fill(HIST("heta_vs_NclPID_TPC_Before_PionsK0s"), negTrack.eta(), negTrack.tpcNClsPID());
          registryDeDx.fill(HIST("hp_vs_NclPID_TPC_Before_PionsK0s"), posTrack.p(), posTrack.tpcNClsPID());
          registryDeDx.fill(HIST("hp_vs_NclPID_TPC_Before_PionsK0s"), negTrack.p(), negTrack.tpcNClsPID());
        }
        // Lambda Selection
        if (passedLambdaSelection(v0, negTrack, posTrack, collision)) {
          registryDeDx.fill(HIST("heta_vs_NclPID_TPC_Before_ProtonsLambda"), posTrack.eta(), posTrack.tpcNClsPID());
          registryDeDx.fill(HIST("heta_vs_NclPID_TPC_Before_PionsLambda"), negTrack.eta(), negTrack.tpcNClsPID());
          registryDeDx.fill(HIST("hp_vs_NclPID_TPC_Before_ProtonsLambda"), posTrack.p(), posTrack.tpcNClsPID());
          registryDeDx.fill(HIST("hp_vs_NclPID_TPC_Before_PionsLambda"), negTrack.p(), negTrack.tpcNClsPID());
        }
        // AntiLambda Selection
        if (passedAntiLambdaSelection(v0, negTrack, posTrack, collision)) {
          registryDeDx.fill(HIST("heta_vs_NclPID_TPC_Before_PionsLambda"), posTrack.eta(), posTrack.tpcNClsPID());
          registryDeDx.fill(HIST("heta_vs_NclPID_TPC_Before_ProtonsLambda"), negTrack.eta(), negTrack.tpcNClsPID());
          registryDeDx.fill(HIST("hp_vs_NclPID_TPC_Before_PionsLambda"), posTrack.p(), posTrack.tpcNClsPID());
          registryDeDx.fill(HIST("hp_vs_NclPID_TPC_Before_ProtonsLambda"), negTrack.p(), negTrack.tpcNClsPID());
        }
        // Gamma Selection
        if (passedGammaSelection(v0, negTrack, posTrack, collision)) {
          registryDeDx.fill(HIST("heta_vs_NclPID_TPC_Before_ElectronsGamma"), posTrack.eta(), posTrack.tpcNClsPID());
          registryDeDx.fill(HIST("heta_vs_NclPID_TPC_Before_ElectronsGamma"), negTrack.eta(), negTrack.tpcNClsPID());
          registryDeDx.fill(HIST("hp_vs_NclPID_TPC_Before_ElectronsGamma"), posTrack.p(), posTrack.tpcNClsPID());
          registryDeDx.fill(HIST("hp_vs_NclPID_TPC_Before_ElectronsGamma"), negTrack.p(), negTrack.tpcNClsPID());
        }

        if (nClTPCFoundCut) {
          if (!passedNClTPCFoundCutSecondaries(posTrack))
            continue;

          if (!passedNClTPCFoundCutSecondaries(negTrack))
            continue;

          registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::NClTPCFoundCutSec);
        }

        if (nClTPCPIDCut) {
          if (!passedNClTPCPIDCutSecondaries(posTrack))
            continue;

          if (!passedNClTPCPIDCutSecondaries(negTrack))
            continue;

          registryDeDx.fill(HIST("trackselSec"), TrkSecCutLabel::NClTPCPIDCutSec);
        }

        float signedPpos = posTrack.sign() * getMomentum(posTrack);
        float signedPneg = negTrack.sign() * getMomentum(negTrack);

        fillHist = true;

        // Armenteros for all V0
        registryDeDx.fill(HIST("hArmenterosAll"), v0.alpha(), v0.qtarm());

        // K0s Selection
        if (passedK0Selection(v0, negTrack, posTrack, collision)) {
          registryDeDx.fill(HIST("heta_vs_NclPID_TPC_After_PionsK0s"), posTrack.eta(), posTrack.tpcNClsPID());
          registryDeDx.fill(HIST("heta_vs_NclPID_TPC_After_PionsK0s"), negTrack.eta(), negTrack.tpcNClsPID());
          registryDeDx.fill(HIST("hp_vs_NclPID_TPC_After_PionsK0s"), posTrack.p(), posTrack.tpcNClsPID());
          registryDeDx.fill(HIST("hp_vs_NclPID_TPC_After_PionsK0s"), negTrack.p(), negTrack.tpcNClsPID());
          registryDeDx.fill(HIST("hMassK0s"), v0.mK0Short());
          registryDeDx.fill(HIST("hArmenterosK0s"), v0.alpha(), v0.qtarm());
          for (int i = 0; i < EtaIntervals; ++i) {
            if (negTrack.eta() > EtaCut[i] && negTrack.eta() < EtaCut[i + 1]) {
              if (separateCharges) {
                hDedxvsMomentumNeg[1]->Fill(std::abs(signedPneg), negTrack.tpcSignal() * 50 / calibrationFactorNeg->at(i), negTrack.eta());
              } else {
                hDedxvsMomentum[1]->Fill(std::abs(signedPneg), negTrack.tpcSignal() * 50 / calibrationFactorNeg->at(i), negTrack.eta());
              }
            }
            if (posTrack.eta() > EtaCut[i] && posTrack.eta() < EtaCut[i + 1]) {
              if (separateCharges) {
                hDedxvsMomentumPos[1]->Fill(signedPpos, posTrack.tpcSignal() * 50 / calibrationFactorPos->at(i), posTrack.eta());
              } else {
                hDedxvsMomentum[1]->Fill(signedPpos, posTrack.tpcSignal() * 50 / calibrationFactorPos->at(i), posTrack.eta());
              }
            }
          }
        }

        // Lambda Selection
        if (passedLambdaSelection(v0, negTrack, posTrack, collision)) {
          registryDeDx.fill(HIST("heta_vs_NclPID_TPC_After_ProtonsLambda"), posTrack.eta(), posTrack.tpcNClsPID());
          registryDeDx.fill(HIST("heta_vs_NclPID_TPC_After_PionsLambda"), negTrack.eta(), negTrack.tpcNClsPID());
          registryDeDx.fill(HIST("hp_vs_NclPID_TPC_After_ProtonsLambda"), posTrack.p(), posTrack.tpcNClsPID());
          registryDeDx.fill(HIST("hp_vs_NclPID_TPC_After_PionsLambda"), negTrack.p(), negTrack.tpcNClsPID());
          registryDeDx.fill(HIST("hMassLambda"), v0.mLambda());
          registryDeDx.fill(HIST("hArmenterosLambda"), v0.alpha(), v0.qtarm());
          for (int i = 0; i < EtaIntervals; ++i) {
            if (negTrack.eta() > EtaCut[i] && negTrack.eta() < EtaCut[i + 1]) {
              if (separateCharges) {
                hDedxvsMomentumNeg[1]->Fill(std::abs(signedPneg), negTrack.tpcSignal() * 50 / calibrationFactorNeg->at(i), negTrack.eta());
              } else {
                hDedxvsMomentum[1]->Fill(std::abs(signedPneg), negTrack.tpcSignal() * 50 / calibrationFactorNeg->at(i), negTrack.eta());
              }
            }
            if (posTrack.eta() > EtaCut[i] && posTrack.eta() < EtaCut[i + 1]) {
              if (separateCharges) {
                hDedxvsMomentumPos[2]->Fill(signedPpos, posTrack.tpcSignal() * 50 / calibrationFactorPos->at(i), posTrack.eta());
              } else {
                hDedxvsMomentum[2]->Fill(signedPpos, posTrack.tpcSignal() * 50 / calibrationFactorPos->at(i), posTrack.eta());
              }
            }
          }
        }

        // AntiLambda Selection
        if (passedAntiLambdaSelection(v0, negTrack, posTrack, collision)) {
          registryDeDx.fill(HIST("heta_vs_NclPID_TPC_After_PionsLambda"), posTrack.eta(), posTrack.tpcNClsPID());
          registryDeDx.fill(HIST("heta_vs_NclPID_TPC_After_ProtonsLambda"), negTrack.eta(), negTrack.tpcNClsPID());
          registryDeDx.fill(HIST("hp_vs_NclPID_TPC_After_PionsLambda"), posTrack.p(), posTrack.tpcNClsPID());
          registryDeDx.fill(HIST("hp_vs_NclPID_TPC_After_ProtonsLambda"), negTrack.p(), negTrack.tpcNClsPID());
          registryDeDx.fill(HIST("hMassAntiLambda"), v0.mAntiLambda());
          registryDeDx.fill(HIST("hArmenterosAntiLambda"), v0.alpha(), v0.qtarm());
          for (int i = 0; i < EtaIntervals; ++i) {
            if (negTrack.eta() > EtaCut[i] && negTrack.eta() < EtaCut[i + 1]) {
              if (separateCharges) {
                hDedxvsMomentumNeg[2]->Fill(std::abs(signedPneg), negTrack.tpcSignal() * 50 / calibrationFactorNeg->at(i), negTrack.eta());
              } else {
                hDedxvsMomentum[2]->Fill(std::abs(signedPneg), negTrack.tpcSignal() * 50 / calibrationFactorNeg->at(i), negTrack.eta());
              }
            }
            if (posTrack.eta() > EtaCut[i] && posTrack.eta() < EtaCut[i + 1]) {
              if (separateCharges) {
                hDedxvsMomentumPos[1]->Fill(signedPpos, posTrack.tpcSignal() * 50 / calibrationFactorPos->at(i), posTrack.eta());
              } else {
                hDedxvsMomentum[1]->Fill(signedPpos, posTrack.tpcSignal() * 50 / calibrationFactorPos->at(i), posTrack.eta());
              }
            }
          }
        }

        // Gamma Selection
        if (passedGammaSelection(v0, negTrack, posTrack, collision)) {
          registryDeDx.fill(HIST("heta_vs_NclPID_TPC_After_ElectronsGamma"), posTrack.eta(), posTrack.tpcNClsPID());
          registryDeDx.fill(HIST("heta_vs_NclPID_TPC_After_ElectronsGamma"), negTrack.eta(), negTrack.tpcNClsPID());
          registryDeDx.fill(HIST("hp_vs_NclPID_TPC_After_ElectronsGamma"), posTrack.p(), posTrack.tpcNClsPID());
          registryDeDx.fill(HIST("hp_vs_NclPID_TPC_After_ElectronsGamma"), negTrack.p(), negTrack.tpcNClsPID());
          registryDeDx.fill(HIST("hMassGamma"), v0.mGamma());
          registryDeDx.fill(HIST("hArmenterosGamma"), v0.alpha(), v0.qtarm());
          for (int i = 0; i < EtaIntervals; ++i) {
            if (negTrack.eta() > EtaCut[i] && negTrack.eta() < EtaCut[i + 1]) {
              if (separateCharges) {
                hDedxvsMomentumNeg[3]->Fill(std::abs(signedPneg), negTrack.tpcSignal() * 50 / calibrationFactorNeg->at(i), negTrack.eta());
              } else {
                hDedxvsMomentum[3]->Fill(std::abs(signedPneg), negTrack.tpcSignal() * 50 / calibrationFactorNeg->at(i), negTrack.eta());
              }
            }
            if (posTrack.eta() > EtaCut[i] && posTrack.eta() < EtaCut[i + 1]) {
              if (separateCharges) {
                hDedxvsMomentumPos[3]->Fill(signedPpos, posTrack.tpcSignal() * 50 / calibrationFactorPos->at(i), posTrack.eta());
              } else {
                hDedxvsMomentum[3]->Fill(signedPpos, posTrack.tpcSignal() * 50 / calibrationFactorPos->at(i), posTrack.eta());
              }
            }
          }
        }
      }
    }
  }
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<DedxPidAnalysis>(cfgc)};
}
