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

/// \file candidateSelectorToXiPiQa.cxx
/// \brief Selection of Xic0 and Xicp candidates
///
/// \author Jinhyun Park <jinhyun.park@cern.ch>, Pusan National University
/// \author Krista Smith <krista.lizbeth.smith@cern.ch>, Pusan National University

#include "PWGHF/Core/HfHelper.h"
#include "PWGHF/Core/HfMlResponseXic0ToXiPiQa.h"
#include "PWGHF/Core/SelectorCuts.h"
#include "PWGHF/DataModel/AliasTables.h"
#include "PWGHF/DataModel/CandidateReconstructionTables.h"
#include "PWGHF/DataModel/CandidateSelectionTables.h"
#include "PWGHF/DataModel/TrackIndexSkimmingTables.h"
#include "PWGHF/Utils/utilsAnalysis.h"

#include "Common/Core/RecoDecay.h"
#include "Common/Core/TrackSelectorPID.h"

#include <CCDB/CcdbApi.h>
#include <CommonConstants/PhysicsConstants.h>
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

#include <TH1.h>

#include <Rtypes.h>

#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <numeric>
#include <string>
#include <vector>

using namespace o2;
using namespace o2::aod;
using namespace o2::framework;
using namespace o2::analysis;

enum PidInfoStored {
  PiFromLam = 0,
  PrFromLam,
  PiFromCasc,
  PiFromCharm
};

enum {
  doDcaFitter = 0,
  doKfParticle
};

/// Struct for applying Omegac0/Xic0 selection cuts
struct HfCandidateSelectorToXiPiQa {

  Produces<aod::HfSelToXiPiQa> hfSelToXiPi;
  Produces<aod::HfMlToXiPiQa> hfMlToXiPi;

  // cuts from SelectorCuts.h - pT dependent cuts
  Configurable<std::vector<double>> binsPt{"binsPt", std::vector<double>{hf_cuts_xic_to_xi_pi::vecBinsPt}, "pT bin limits"};
  Configurable<LabeledArray<double>> cuts{"cuts", {&hf_cuts_xic_to_xi_pi::Cuts[0][0], hf_cuts_xic_to_xi_pi::NBinsPt, hf_cuts_xic_to_xi_pi::NCutVars, hf_cuts_xic_to_xi_pi::labelsPt, hf_cuts_xic_to_xi_pi::labelsCutVar}, "Xic0 candidate selection per Pt Bin"};
  // ML inference
  Configurable<bool> applyMl{"applyMl", false, "Flag to apply ML selections"};
  Configurable<std::vector<double>> binsPtMl{"binsPtMl", std::vector<double>{hf_cuts_ml::vecBinsPt}, "pT bin limits for ML application"};
  Configurable<std::vector<int>> cutDirMl{"cutDirMl", std::vector<int>{hf_cuts_ml::vecCutDir}, "Whether to reject score values greater or smaller than the threshold"};
  Configurable<LabeledArray<double>> cutsMl{"cutsMl", {&hf_cuts_ml::Cuts[0][0], hf_cuts_ml::NBinsPt, hf_cuts_ml::NCutScores, hf_cuts_ml::labelsPt, hf_cuts_ml::labelsCutScore}, "ML selections per pT bin"};
  Configurable<int> nClassesMl{"nClassesMl", static_cast<int>(hf_cuts_ml::NCutScores), "Number of classes in ML model"};
  Configurable<std::vector<std::string>> namesInputFeatures{"namesInputFeatures", std::vector<std::string>{"feature1", "feature2"}, "Names of ML model input features"};
  // CCDB configuration
  Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "url of the ccdb repository"};
  Configurable<std::vector<std::string>> modelPathsCCDB{"modelPathsCCDB", std::vector<std::string>{"EventFiltering/PWGHF/BDTXic0ToXipiKf"}, "Paths of models on CCDB"};
  Configurable<std::vector<std::string>> onnxFileNames{"onnxFileNames", std::vector<std::string>{"ModelHandler_onnx_Xic0ToXipiKf.onnx"}, "ONNX file names for each pT bin (if not from CCDB full path)"};
  Configurable<int64_t> timestampCCDB{"timestampCCDB", -1, "timestamp of the ONNX file for ML model used to query in CCDB"};
  Configurable<bool> loadModelsFromCCDB{"loadModelsFromCCDB", false, "Flag to enable or disable the loading of models from CCDB"};
  // Topological selections
  Configurable<double> etaTrackCharmBachMax{"etaTrackCharmBachMax", 0.8, "Max absolute value of eta for charm baryon bachelor"};
  Configurable<double> ptPiFromCascMin{"ptPiFromCascMin", 0.15, "Min pT pi <--Casc"};
  Configurable<double> impactParXYPiFromCharmBaryonMin{"impactParXYPiFromCharmBaryonMin", 0., "Min dcaxy pi from charm baryon track to pV"};
  Configurable<double> impactParXYPiFromCharmBaryonMax{"impactParXYPiFromCharmBaryonMax", 10., "Max dcaxy pi from charm baryon track to pV"};
  Configurable<double> impactParXYCascMin{"impactParXYCascMin", 0., "Min dcaxy casc track to pV"};
  Configurable<double> impactParXYCascMax{"impactParXYCascMax", 10., "Max dcaxy casc track to pV"};
  Configurable<double> impactParZPiFromCharmBaryonMin{"impactParZPiFromCharmBaryonMin", 0., "Min dcaz pi from charm baryon track to pV"};
  Configurable<double> impactParZPiFromCharmBaryonMax{"impactParZPiFromCharmBaryonMax", 10., "Max dcaz pi from charm baryon track to pV"};
  Configurable<double> impactParZCascMin{"impactParZCascMin", 0., "Min dcaz casc track to pV"};
  Configurable<double> impactParZCascMax{"impactParZCascMax", 10., "Max dcaz casc track to pV"};
  Configurable<bool> applyTrkSelLf{"applyTrkSelLf", true, "Apply track selection for LF daughters"};
  // Mass window
  Configurable<double> v0MassWindow{"v0MassWindow", 0.01, "v0 mass window"};
  Configurable<double> cascMassWindow{"cascMassWindow", 0.01, "cascade mass window"};
  Configurable<double> invMassCharmBaryonMin{"invMassCharmBaryonMin", 2.0, "Lower limit of invariant mass spectrum charm baryon"};
  Configurable<double> invMassCharmBaryonMax{"invMassCharmBaryonMax", 3.1, "Upper limit of invariant mass spectrum charm baryon"};
  // PID options
  Configurable<bool> usePidTpcOnly{"usePidTpcOnly", true, "Perform PID using only TPC"};
  Configurable<bool> usePidTpcOrTof{"usePidTpcOrTof", false, "Perform PID using TPC or TOF"};
  Configurable<bool> usePidTpcAndTof{"usePidTpcAndTof", false, "Perform PID using TPC and TOF"};
  // PID - TPC selections
  Configurable<double> ptPiPidTpcMin{"ptPiPidTpcMin", -1, "Lower bound of track pT for TPC PID for pion selection"};
  Configurable<double> ptPiPidTpcMax{"ptPiPidTpcMax", 9999.9, "Upper bound of track pT for TPC PID for pion selection"};
  Configurable<double> nSigmaTpcPiMax{"nSigmaTpcPiMax", 5., "Nsigma cut on TPC only for pion selection"};
  Configurable<double> nSigmaTpcCombinedPiMax{"nSigmaTpcCombinedPiMax", 0., "Nsigma cut on TPC combined with TOF for pion selection"};
  Configurable<double> ptPrPidTpcMin{"ptPrPidTpcMin", -1, "Lower bound of track pT for TPC PID for proton selection"};
  Configurable<double> ptPrPidTpcMax{"ptPrPidTpcMax", 9999.9, "Upper bound of track pT for TPC PID for proton selection"};
  Configurable<double> nSigmaTpcPrMax{"nSigmaTpcPrMax", 5., "Nsigma cut on TPC only for proton selection"};
  Configurable<double> nSigmaTpcCombinedPrMax{"nSigmaTpcCombinedPrMax", 0., "Nsigma cut on TPC combined with TOF for proton selection"};
  // PID - TOF selections
  Configurable<double> ptPiPidTofMin{"ptPiPidTofMin", -1, "Lower bound of track pT for TOF PID for pion selection"};
  Configurable<double> ptPiPidTofMax{"ptPiPidTofMax", 9999.9, "Upper bound of track pT for TOF PID for pion selection"};
  Configurable<double> nSigmaTofPiMax{"nSigmaTofPiMax", 5., "Nsigma cut on TOF only for pion selection"};
  Configurable<double> nSigmaTofCombinedPiMax{"nSigmaTofCombinedPiMax", 0., "Nsigma cut on TOF combined with TPC for pion selection"};
  Configurable<double> ptPrPidTofMin{"ptPrPidTofMin", -1, "Lower bound of track pT for TOF PID for proton selection"};
  Configurable<double> ptPrPidTofMax{"ptPrPidTofMax", 9999.9, "Upper bound of track pT for TOF PID for proton selection"};
  Configurable<double> nSigmaTofPrMax{"nSigmaTofPrMax", 5., "Nsigma cut on TOF only for proton selection"};
  Configurable<double> nSigmaTofCombinedPrMax{"nSigmaTofCombinedPrMax", 0., "Nsigma cut on TOF combined with TPC for proton selection"};
  // detector track quality selections
  Configurable<int> nClustersTpcMin{"nClustersTpcMin", 70, "Minimum number of TPC clusters requirement"};
  Configurable<int> nTpcCrossedRowsMin{"nTpcCrossedRowsMin", 70, "Minimum number of TPC crossed rows requirement"};
  Configurable<double> tpcCrossedRowsOverFindableClustersRatioMin{"tpcCrossedRowsOverFindableClustersRatioMin", 0.8, "Minimum ratio TPC crossed rows over findable clusters requirement"};
  Configurable<float> tpcChi2PerClusterMax{"tpcChi2PerClusterMax", 4, "Maximum value of chi2 fit over TPC clusters"};
  Configurable<int> nClustersItsMin{"nClustersItsMin", 3, "Minimum number of ITS clusters requirement for pi <- charm baryon"};
  Configurable<int> nClustersItsInnBarrMin{"nClustersItsInnBarrMin", 1, "Minimum number of ITS clusters in inner barrel requirement for pi <- charm baryon"};
  Configurable<float> itsChi2PerClusterMax{"itsChi2PerClusterMax", 36, "Maximum value of chi2 fit over ITS clusters for pi <- charm baryon"};
  // Histograms
  Configurable<bool> fillHistoBeforeSel{"fillHistoBeforeSel", true, "Fill QA histogram before selection"};
  Configurable<bool> fillHistoAfterSel{"fillHistoAfterSel", true, "Fill QA histogram before selection"};
  Configurable<bool> fillHistoCharmInvMass{"fillHistoCharmInvMass", true, "Fill charm hadron's Inv.mass vs pt by each selection step"};

  // Binning of QA histograms
  struct : ConfigurableGroup {
    std::string prefix = "histConfigs";
    // Pt - daughter tracks
    Configurable<int> nBinV0PosDauPt{"nBinV0PosDauPt", 400, "Number of bins of v0 pos dau's pt distribution"};
    Configurable<float> minBinV0PosDauPt{"minBinV0PosDauPt", 0.f, "Min bin v0 pos dau pt"};
    Configurable<float> maxBinV0PosDauPt{"maxBinV0PosDauPt", 10.f, "Max bin v0 pos dau pt"};
    Configurable<int> nBinV0NegDauPt{"nBinV0NegDauPt", 400, "Number of bins of v0 neg dau's pt distribution"};
    Configurable<float> minBinV0NegDauPt{"minBinV0NegDauPt", 0.f, "Min bin v0 neg dau pt"};
    Configurable<float> maxBinV0NegDauPt{"maxBinV0NegDauPt", 10.f, "Max bin v0 neg dau pt"};
    Configurable<int> nBinBachPt{"nBinBachPt", 400, "Number of bins of bachelor from casc's pt distribution"};
    Configurable<float> minBinBachPt{"minBinBachPt", 0.f, "Min bin bach pt"};
    Configurable<float> maxBinBachPt{"maxBinBachPt", 10.f, "Max bin bach pt"};
    Configurable<int> nBinCharmBachPt{"nBinCharmBachPt", 400, "Number of bins of charm bachelor's pt distribution"};
    Configurable<float> minBinCharmBachPt{"minBinCharmBachPt", 0.f, "Min bin charm bach pt"};
    Configurable<float> maxBinCharmBachPt{"maxBinCharmBachPt", 10.f, "Max bin charm bach pt"};
    // Pt - V0, cascade, charm hadron
    Configurable<int> nBinV0Pt{"nBinV0Pt", 800, "Number of bins of v0's pt distribution"};
    Configurable<float> minBinV0Pt{"minBinV0Pt", 0.f, "Min bin v0 pt"};
    Configurable<float> maxBinV0Pt{"maxBinV0Pt", 20.f, "Max bin v0 pt"};
    Configurable<int> nBinCascPt{"nBinCascPt", 800, "Number of bins of casc's pt distribution"};
    Configurable<float> minBinCascPt{"minBinCascPt", 0.f, "Min bin casc pt"};
    Configurable<float> maxBinCascPt{"maxBinCascPt", 20.f, "Max bin casc pt"};
    Configurable<int> nBinCharmHadPt{"nBinCharmHadPt", 2000, "Number of bins of charm hadron's pt distribution"};
    Configurable<float> minBinCharmHadPt{"minBinCharmHadPt", 0.f, "Min bin charm hadron pt"};
    Configurable<float> maxBinCharmHadPt{"maxBinCharmHadPt", 20.f, "Max bin charm hadron pt"};
    // Eta
    Configurable<int> nBinEta{"nBinEta", 200, "Number of bins for eta distribution"};
    Configurable<float> minBinEta{"minBinEta", -5.f, "Min bin eta"};
    Configurable<float> maxBinEta{"maxBinEta", 5.f, "Max bin eta"};
    // DcaXY of LF daughters to PV
    Configurable<int> nBinDcaXY{"nBinDcaXY", 2000, "Number of bins for DCAXY of LF daughters"};
    Configurable<float> minBinDcaXY{"minBinDcaXY", -10.f, "Min bin DCAXY of LF daughters"};
    Configurable<float> maxBinDcaXY{"maxBinDcaXY", 10.f, "Max bin DCAXY of LF daughters"};
    // Impact parameter (XY, Z) of charm bachelor & cascade to PV
    Configurable<int> nBinImpactPar{"nBinImpactPar", 3000, "Number of bins for impact parameter of charm bach & casc"};
    Configurable<float> minBinImpactPar{"minBinImpactPar", -15.f, "Min bin impact parameter of charm bach & casc"};
    Configurable<float> maxBinImpactPar{"maxBinImpactPar", 15.f, "Max bin impact parameter of charm bach & casc"};
    // TPC clusters (found clusters & crossed rows)
    Configurable<int> nBinTpcNCls{"nBinTpcNCls", 161, "Number of bins for TPC found clusters / crossed rows"};
    Configurable<float> minBinTpcNCls{"minBinTpcNCls", -0.5f, "Min bin TPC found clusters / crossed rows"};
    Configurable<float> maxBinTpcNCls{"maxBinTpcNCls", 160.5f, "Max bin TPC found clusters / crossed rows"};
    // TPC crossed rows over findable clusters
    Configurable<int> nBinTpcCrossedRowsOverFindableCls{"nBinTpcCrossedRowsOverFindableCls", 120, "Number of bins for TPC crossed rows over findable clusters"};
    Configurable<float> minBinTpcCrossedRowsOverFindableCls{"minBinTpcCrossedRowsOverFindableCls", 0.f, "Min bin TPC crossed rows over findable clusters"};
    Configurable<float> maxBinTpcCrossedRowsOverFindableCls{"maxBinTpcCrossedRowsOverFindableCls", 1.2f, "Max bin TPC crossed rows over findable clusters"};
    // TPC chi2 per cluster
    Configurable<int> nBinTpcChi2NCl{"nBinTpcChi2NCl", 100, "Number of bins for TPC chi2 per cluster"};
    Configurable<float> minBinTpcChi2NCl{"minBinTpcChi2NCl", 0.f, "Min bin TPC chi2 per cluster"};
    Configurable<float> maxBinTpcChi2NCl{"maxBinTpcChi2NCl", 10.f, "Max bin TPC chi2 per cluster"};
    // ITS number of clusters
    Configurable<int> nBinItsNCls{"nBinItsNCls", 100, "Number of bins for ITS number of clusters"};
    Configurable<float> minBinItsNCls{"minBinItsNCls", 0.f, "Min bin ITS number of clusters"};
    Configurable<float> maxBinItsNCls{"maxBinItsNCls", 10.f, "Max bin ITS number of clusters"};
    // ITS chi2 per cluster
    Configurable<int> nBinItsChi2NCl{"nBinItsChi2NCl", 100, "Number of bins for ITS chi2 per cluster"};
    Configurable<float> minBinItsChi2NCl{"minBinItsChi2NCl", 0.f, "Min bin ITS chi2 per cluster"};
    Configurable<float> maxBinItsChi2NCl{"maxBinItsChi2NCl", 10.f, "Max bin ITS chi2 per cluster"};
    // TPC N-sigma
    Configurable<int> nBinNSigma{"nBinNSigma", 400, "Number of bins for TPC n-sigma"};
    Configurable<float> minBinNSigma{"minBinNSigma", -10.f, "Min bin TPC n-sigma"};
    Configurable<float> maxBinNSigma{"maxBinNSigma", 10.f, "Max bin TPC n-sigma"};
    // Radius
    Configurable<int> nBinRadius{"nBinRadius", 1000, "Number of bins for radius"};
    Configurable<float> minBinRadius{"minBinRadius", 0.f, "Min bin radius"};
    Configurable<float> maxBinRadius{"maxBinRadius", 100.f, "Max bin radius"};
    // Daughter DCA
    Configurable<int> nBinDaughterDca{"nBinDaughterDca", 200, "Number of bins for DCA between daughters"};
    Configurable<float> minBinDaughterDca{"minBinDaughterDca", -10.f, "Min bin DCA between daughters"};
    Configurable<float> maxBinDaughterDca{"maxBinDaughterDca", 10.f, "Max bin DCA between daughters"};
    // CosPA
    Configurable<int> nBinCosPa{"nBinCosPa", 100, "Number of bins for CosPA"};
    Configurable<float> minBinCosPa{"minBinCosPa", 0.9f, "Min bin CosPA"};
    Configurable<float> maxBinCosPa{"maxBinCosPa", 1.f, "Max bin CosPA"};
    // Invariant mass
    Configurable<int> nBinInvMassV0{"nBinInvMassV0", 1000, "Number of bins for V0 invariant mass"};
    Configurable<float> minBinInvMassV0{"minBinInvMassV0", 1.f, "Min bin V0 invariant mass"};
    Configurable<float> maxBinInvMassV0{"maxBinInvMassV0", 2.f, "Max bin V0 invariant mass"};
    Configurable<int> nBinInvMassCasc{"nBinInvMassCasc", 1000, "Number of bins for cascade invariant mass"};
    Configurable<float> minBinInvMassCasc{"minBinInvMassCasc", 1.f, "Min bin cascade invariant mass"};
    Configurable<float> maxBinInvMassCasc{"maxBinInvMassCasc", 2.f, "Max bin cascade invariant mass"};
    Configurable<int> nBinInvMassCharmHad{"nBinInvMassCharmHad", 1500, "Number of bins for charm hadron invariant mass"};
    Configurable<float> minBinInvMassCharmHad{"minBinInvMassCharmHad", 1.5f, "Min bin charm hadron invariant mass"};
    Configurable<float> maxBinInvMassCharmHad{"maxBinInvMassCharmHad", 4.5f, "Max bin charm hadron invariant mass"};
  } histConfigs;

  o2::analysis::HfMlResponseXic0ToXiPiQa<float, aod::hf_cand_casc_lf::ConstructMethod::DcaFitter> hfMlResponseDca;
  o2::analysis::HfMlResponseXic0ToXiPiQa<float, aod::hf_cand_casc_lf::ConstructMethod::KfParticle> hfMlResponseKf;
  std::vector<float> outputMlXic0ToXiPi;
  o2::ccdb::CcdbApi ccdbApi;

  TrackSelectorPi selectorPion;
  TrackSelectorPr selectorProton;

  using TracksSel = soa::Join<aod::TracksWExtra, aod::TracksPidPi, aod::TracksPidPr>;
  using TracksSelLf = soa::Join<aod::TracksIU, aod::TracksExtra, aod::TracksPidPi, aod::TracksPidPr>;

  HistogramRegistry registry{"registry"}; // for QA of selections

  enum Xic0Selections { fromCreator = 0,
                        // Topologiccal selections
                        passPtPiFromCasc,
                        passImpactParXYCascadeToPv,
                        passImpactParZCascadeToPv,
                        passCpaV0ToCascade,             // -> Only Applied with KF
                        passChi2GeoV0,                  // -> Only Applied with KF
                        passChi2GeoCascade,             // -> Only Applied with KF
                        passChi2TopoOverNdfV0ToPv,      // -> Only Applied with KF
                        passChi2TopoOverNdfCascadeToPv, // -> Only Applied with KF
                        passChi2TopoOverNdfV0ToCascade, // -> Only Applied with KF
                        passDecayLengthNormKfV0,        // -> Only Applied with KF
                        passDecayLengthNormKfCascade,   // -> Only Applied with KF
                        passEtaCharmBach,
                        passPtCharmBach,
                        passImpactParXYCharmBachToPv,
                        passImpactParZCharmBachToPv,
                        passYCharmHadronMax,
                        passCpaCascadeToCharmHadron, // -> Only Applied with KF
                        passChi2GeoXic,              // -> Only Applied with KF
                        passChi2TopoXicToPv,         // -> Only Applied with KF
                        passChi2TopoCascToXic,       // -> Only Applied with KF
                        passDecayLengthXYXic,        // -> Only Appled with KF
                        passCTauXic,                 // -> Only Applied with KF
                        // Tpc & ITS Clueter/Track quality selections
                        passTrackTpcQualityPiFromLam,
                        passTrackTpcQualityPrFromLam,
                        passTrackTpcQualityPiFromCasc,
                        passTrackTpcQualityPiFromCharm,
                        passTrackItsQualityPiFromCharm,
                        // PID selections
                        passStatusPidLambda,
                        passStatusPidCascade,
                        passStatusPidCharmBaryon,
                        // ML Selections
                        passMlSelection,
                        // Number of applied selections
                        NSelections };

  void init(InitContext const&)
  {
    // Exit if workflow is not configured correctly
    if (doprocessSelectionDCAFitter && doprocessSelectionKFParticle) {
      LOGF(fatal, "Enable only one XiPi selector mode");
    }

    std::vector<bool> pidSelectionOptions{usePidTpcOnly, usePidTpcOrTof, usePidTpcAndTof};
    if (std::accumulate(pidSelectionOptions.begin(), pidSelectionOptions.end(), 0) > 1) {
      LOGF(fatal, "More than one option for PID selection applied. Only apply one PID selection");
    }

    // Set TrackSelector
    selectorPion.setRangePtTpc(ptPiPidTpcMin, ptPiPidTpcMax);
    selectorPion.setRangeNSigmaTpc(-nSigmaTpcPiMax, nSigmaTpcPiMax);
    selectorPion.setRangeNSigmaTpcCondTof(-nSigmaTpcCombinedPiMax, nSigmaTpcCombinedPiMax);
    selectorPion.setRangePtTof(ptPiPidTofMin, ptPiPidTofMax);
    selectorPion.setRangeNSigmaTof(-nSigmaTofPiMax, nSigmaTofPiMax);
    selectorPion.setRangeNSigmaTofCondTpc(-nSigmaTofCombinedPiMax, nSigmaTofCombinedPiMax);

    selectorProton.setRangePtTpc(ptPrPidTpcMin, ptPrPidTpcMax);
    selectorProton.setRangeNSigmaTpc(-nSigmaTpcPrMax, nSigmaTpcPrMax);
    selectorProton.setRangeNSigmaTpcCondTof(-nSigmaTpcCombinedPrMax, nSigmaTpcCombinedPrMax);
    selectorProton.setRangePtTof(ptPrPidTofMin, ptPrPidTofMax);
    selectorProton.setRangeNSigmaTof(-nSigmaTofPrMax, nSigmaTofPrMax);
    selectorProton.setRangeNSigmaTofCondTpc(-nSigmaTofCombinedPrMax, nSigmaTofCombinedPrMax);

    // Axes for QA histograms
    AxisSpec axisPtV0PosDau{histConfigs.nBinV0PosDauPt, histConfigs.minBinV0PosDauPt, histConfigs.maxBinV0PosDauPt, "#it{p}_{T} V0 pos. daughter (GeV/#it{c})"};
    AxisSpec axisPtV0NegDau{histConfigs.nBinV0NegDauPt, histConfigs.minBinV0NegDauPt, histConfigs.maxBinV0NegDauPt, "#it{p}_{T} V0 neg. daughter (GeV/#it{c})"};
    AxisSpec axisPtBach{histConfigs.nBinBachPt, histConfigs.minBinBachPt, histConfigs.maxBinBachPt, "#it{p}_{T} cascade bachelor (GeV/#it{c})"};
    AxisSpec axisPtCharmBach{histConfigs.nBinCharmBachPt, histConfigs.minBinCharmBachPt, histConfigs.maxBinCharmBachPt, "#it{p}_{T} charm bachelor (GeV/#it{c})"};
    AxisSpec axisPtV0{histConfigs.nBinV0Pt, histConfigs.minBinV0Pt, histConfigs.maxBinV0Pt, "#it{p}_{T} V0 (GeV/#it{c})"};
    AxisSpec axisPtCasc{histConfigs.nBinCascPt, histConfigs.minBinCascPt, histConfigs.maxBinCascPt, "#it{p}_{T} cascade (GeV/#it{c})"};
    AxisSpec axisPtCharmHad{histConfigs.nBinCharmHadPt, histConfigs.minBinCharmHadPt, histConfigs.maxBinCharmHadPt, "#it{p}_{T} charm hadron (GeV/#it{c})"};
    AxisSpec axisEta{histConfigs.nBinEta, histConfigs.minBinEta, histConfigs.maxBinEta, "#eta"};
    AxisSpec axisDcaXY{histConfigs.nBinDcaXY, histConfigs.minBinDcaXY, histConfigs.maxBinDcaXY, "DCA_{xy} to PV (cm)"};
    AxisSpec axisImpactParXY{histConfigs.nBinImpactPar, histConfigs.minBinImpactPar, histConfigs.maxBinImpactPar, "DCA_{xy} to PV (cm)"};
    AxisSpec axisImpactParZ{histConfigs.nBinImpactPar, histConfigs.minBinImpactPar, histConfigs.maxBinImpactPar, "DCA_{z} to PV (cm)"};
    AxisSpec axisTpcClsFound{histConfigs.nBinTpcNCls, histConfigs.minBinTpcNCls, histConfigs.maxBinTpcNCls, "TPC found clusters"};
    AxisSpec axisTpcNClsCrossedRows{histConfigs.nBinTpcNCls, histConfigs.minBinTpcNCls, histConfigs.maxBinTpcNCls, "TPC crossed rows"};
    AxisSpec axisTpcCrossedRowsOverFindableCls{histConfigs.nBinTpcCrossedRowsOverFindableCls, histConfigs.minBinTpcCrossedRowsOverFindableCls, histConfigs.maxBinTpcCrossedRowsOverFindableCls, "TPC crossed rows / findable clusters"};
    AxisSpec axisTpcChi2NCl{histConfigs.nBinTpcChi2NCl, histConfigs.minBinTpcChi2NCl, histConfigs.maxBinTpcChi2NCl, "TPC #chi^{2}/N_{cls}"};
    AxisSpec axisItsNCls{histConfigs.nBinItsNCls, histConfigs.minBinItsNCls, histConfigs.maxBinItsNCls, "ITS N_{cls}"};
    AxisSpec axisItsChi2NCl{histConfigs.nBinItsChi2NCl, histConfigs.minBinItsChi2NCl, histConfigs.maxBinItsChi2NCl, "ITS #chi^{2}/N_{cls}"};
    AxisSpec axisNSigmaTpc{histConfigs.nBinNSigma, histConfigs.minBinNSigma, histConfigs.maxBinNSigma, "n#sigma_{TPC}"};
    AxisSpec axisRadius{histConfigs.nBinRadius, histConfigs.minBinRadius, histConfigs.maxBinRadius, "decay radius (cm)"};
    AxisSpec axisDaughterDca{histConfigs.nBinDaughterDca, histConfigs.minBinDaughterDca, histConfigs.maxBinDaughterDca, "DCA between daughters (cm)"};
    AxisSpec axisCosPa{histConfigs.nBinCosPa, histConfigs.minBinCosPa, histConfigs.maxBinCosPa, "cos(PA)"};
    AxisSpec axisInvMassV0{histConfigs.nBinInvMassV0, histConfigs.minBinInvMassV0, histConfigs.maxBinInvMassV0, "#it{M}_{V0} (GeV/#it{c}^{2})"};
    AxisSpec axisInvMassCasc{histConfigs.nBinInvMassCasc, histConfigs.minBinInvMassCasc, histConfigs.maxBinInvMassCasc, "#it{M}_{cascade} (GeV/#it{c}^{2})"};
    AxisSpec axisInvMassCharmHad{histConfigs.nBinInvMassCharmHad, histConfigs.minBinInvMassCharmHad, histConfigs.maxBinInvMassCharmHad, "#it{M}_{charm hadron} (GeV/#it{c}^{2})"};

    // Histograms for QA - Distributions before applying selection
    if (fillHistoBeforeSel) {
      registry.add("QaBeforeSelector/h2V0PosDauPtEta", "V0 pos daughter, pT vs Eta;pT(GeV);eta", {kTH2F, {axisPtV0PosDau, axisEta}});
      registry.add("QaBeforeSelector/h2V0NegDauPtEta", "V0 neg daughter, pT vs Eta;pT(GeV);eta", {kTH2F, {axisPtV0NegDau, axisEta}});
      registry.add("QaBeforeSelector/h2BachPtEta", "Casc bachelor, pT vs Eta;pT(GeV);eta", {kTH2F, {axisPtBach, axisEta}});
      registry.add("QaBeforeSelector/h2CharmBachPtEta", "Charm bachelor, pT vs Eta;pT(GeV);eta", {kTH2F, {axisPtCharmBach, axisEta}});
      registry.add("QaBeforeSelector/h1CharmBachPt", "Charm bachelor, pT;pT(GeV);", {kTH1F, {axisPtCharmBach}});

      registry.add("QaBeforeSelector/h2V0PosDauPtDcaXY", "V0 pos daughter, pT vs DcaXY to PV;pT;DcaXY To PV", {kTH2F, {axisPtV0PosDau, axisDcaXY}});
      registry.add("QaBeforeSelector/h2V0NegDauPtDcaXY", "V0 neg daughter, pT vs DcaXY to PV;pT;DcaXY To PV", {kTH2F, {axisPtV0NegDau, axisDcaXY}});
      registry.add("QaBeforeSelector/h2BachPtDcaXY", "Casc bachelor, pT vs DcaXY to PV;pT;DcaXY To PV", {kTH2F, {axisPtBach, axisDcaXY}});
      registry.add("QaBeforeSelector/h2CharmBachPtDcaXY", "Charm bach, pT vs DcaXY to PV;pT;DcaXY To PV", {kTH2F, {axisPtCharmBach, axisImpactParXY}});
      registry.add("QaBeforeSelector/h2CharmBachPtDcaZ", "Charm bach, pT vs DcaZ to PV;pT;DcaZ To PV", {kTH2F, {axisPtCharmBach, axisImpactParZ}});
      registry.add("QaBeforeSelector/h2CascadePtDcaXY", "Cascade, pT vs DcaXY to PV;pT;DcaXY To PV", {kTH2F, {axisPtCasc, axisImpactParXY}});
      registry.add("QaBeforeSelector/h2CascadePtDcaZ", "Cascade, pT vs DcaZ to PV;pT;DcaZ To PV", {kTH2F, {axisPtCasc, axisImpactParZ}});

      registry.add("QaBeforeSelector/h2V0PosDauPtTpcClsFound", "V0 pos daughter, pT vs TpcClsFound;pT(GeV);TpcClsFound", {kTH2F, {axisPtV0PosDau, axisTpcClsFound}});
      registry.add("QaBeforeSelector/h2V0NegDauPtTpcClsFound", "V0 neg daughter, pT vs TpcClsFound;pT(GeV);TpcClsFound", {kTH2F, {axisPtV0NegDau, axisTpcClsFound}});
      registry.add("QaBeforeSelector/h2BachPtTpcClsFound", "Bach, pT vs TpcClsFound;pT(GeV);TpcClsFound", {kTH2F, {axisPtBach, axisTpcClsFound}});
      registry.add("QaBeforeSelector/h2CharmBachPtTpcClsFound", "Charm Bach, pT vs TpcClsFound;pT(GeV);TpcClsFound", {kTH2F, {axisPtCharmBach, axisTpcClsFound}});
      registry.add("QaBeforeSelector/h2V0PosDauPtTpcNClsCrossedRows", "V0 pos daughter, pT vs TpcNClsCrossedRows;pT(GeV);TpcNClsCrossedRows", {kTH2F, {axisPtV0PosDau, axisTpcNClsCrossedRows}});
      registry.add("QaBeforeSelector/h2V0NegDauPtTpcNClsCrossedRows", "V0 neg daughter, pT vs TpcNClsCrossedRows;pT(GeV);TpcNClsCrossedRows", {kTH2F, {axisPtV0NegDau, axisTpcNClsCrossedRows}});
      registry.add("QaBeforeSelector/h2BachPtTpcNClsCrossedRows", "Bach, pT vs TpcNClsCrossedRows;pT(GeV);TpcNClsCrossedRows", {kTH2F, {axisPtBach, axisTpcNClsCrossedRows}});
      registry.add("QaBeforeSelector/h2CharmBachPtTpcNClsCrossedRows", "Charm Bach, pT vs TpcNClsCrossedRows;pT(GeV);TpcNClsCrossedRows", {kTH2F, {axisPtCharmBach, axisTpcNClsCrossedRows}});
      registry.add("QaBeforeSelector/h2V0PosDauPtTpcCrossedRowsOverFindableCls", "V0 pos daughter, pT vs TpcCrossedRowsOverFindableCls;pT(GeV);TpcCrossedRowsOverFindableCls", {kTH2F, {axisPtV0PosDau, axisTpcCrossedRowsOverFindableCls}});
      registry.add("QaBeforeSelector/h2V0NegDauPtTpcCrossedRowsOverFindableCls", "V0 neg daughter, pT vs TpcCrossedRowsOverFindableCls;pT(GeV);TpcCrossedRowsOverFindableCls", {kTH2F, {axisPtV0NegDau, axisTpcCrossedRowsOverFindableCls}});
      registry.add("QaBeforeSelector/h2BachPtTpcCrossedRowsOverFindableCls", "Bach, pT vs TpcCrossedRowsOverFindableCls;pT(GeV);TpcCrossedRowsOverFindableCls", {kTH2F, {axisPtBach, axisTpcCrossedRowsOverFindableCls}});
      registry.add("QaBeforeSelector/h2CharmBachPtTpcCrossedRowsOverFindableCls", "Charm Bach, pT vs TpcCrossedRowsOverFindableCls;pT(GeV);TpcCrossedRowsOverFindableCls", {kTH2F, {axisPtCharmBach, axisTpcCrossedRowsOverFindableCls}});
      registry.add("QaBeforeSelector/h2V0PosDauPtTpcChi2NCls", "V0 pos daughter, pT vs TpcChi2NCls;pT(GeV);TpcChi2NCls", {kTH2F, {axisPtV0PosDau, axisTpcChi2NCl}});
      registry.add("QaBeforeSelector/h2V0NegDauPtTpcChi2NCls", "V0 neg daughter, pT vs TpcChi2NCls;pT(GeV);TpcChi2NCls", {kTH2F, {axisPtV0NegDau, axisTpcChi2NCl}});
      registry.add("QaBeforeSelector/h2BachPtTpcChi2NCls", "Bach, pT vs TpcChi2NCls;pT(GeV);TpcChi2NCls", {kTH2F, {axisPtBach, axisTpcChi2NCl}});
      registry.add("QaBeforeSelector/h2CharmBachPtTpcChi2NCls", "Charm Bach, pT vs TpcChi2NCls;pT(GeV);TpcChi2NCls", {kTH2F, {axisPtCharmBach, axisTpcChi2NCl}});
      registry.add("QaBeforeSelector/h2CharmBachPtItsNCls", "Charm Bach, pT vs ItsNCls;pT(GeV);ItsNCls", {kTH2F, {axisPtCharmBach, axisItsNCls}});
      registry.add("QaBeforeSelector/h2CharmBachPtItsChi2NCls", "Charm Bach, pT vs ItsChi2NCls;pT(GeV);ItsChi2NCls", {kTH2F, {axisPtCharmBach, axisItsChi2NCl}});

      registry.add("QaBeforeSelector/h2PiFromLamPtTpcNSigma", "Pi from Lambda, pT vs Tpc N-Sigma;pT(GeV);Tpc N-Sigma", {kTH2F, {axisPtV0NegDau, axisNSigmaTpc}});
      registry.add("QaBeforeSelector/h2PrFromLamPtTpcNSigma", "Pr from Lambda, pT vs Tpc N-Sigma;pT(GeV);Tpc N-Sigma", {kTH2F, {axisPtV0PosDau, axisNSigmaTpc}});
      registry.add("QaBeforeSelector/h2PiFromCascPtTpcNSigma", "Bach, pT vs Tpc N-Sigma;pT(GeV);Tpc N-Sigma", {kTH2F, {axisPtBach, axisNSigmaTpc}});
      registry.add("QaBeforeSelector/h2PiFromCharmPtTpcNSigma", "Charm Bach, pT vs Tpc N-Sigma;pT(GeV);Tpc N-Sigma", {kTH2F, {axisPtCharmBach, axisNSigmaTpc}});

      registry.add("QaBeforeSelector/h2V0PtRadius", "V0, pT vs radius;pT;V0Radius", {kTH2F, {axisPtV0, axisRadius}});
      registry.add("QaBeforeSelector/h2V0PtDaughterDca", "V0, pT vs Dca between daughters;pT;Dca between Daughters", {kTH2F, {axisPtV0, axisDaughterDca}});
      registry.add("QaBeforeSelector/h2V0PtCosPA", "V0, pT vs cosPA;pT;CosPA", {kTH2F, {axisPtV0, axisCosPa}});

      registry.add("QaBeforeSelector/h2CascPtRadius", "Casc, pT vs radius;pT;CascRadius", {kTH2F, {axisPtCasc, axisRadius}});
      registry.add("QaBeforeSelector/h2CascPtDaughterDca", "Casc, pT vs Dca between daughters;pT;Dca between Daughters", {kTH2F, {axisPtCasc, axisDaughterDca}});
      registry.add("QaBeforeSelector/h2CascPtCosPA", "Casc, pT vs cosPA;pT;CosPA", {kTH2F, {axisPtCasc, axisCosPa}});

      registry.add("QaBeforeSelector/h2V0PtInvMass", "V0, pT vs Inv.Mass;pT;Inv.Mass", {kTH2F, {axisPtV0, axisInvMassV0}});
      registry.add("QaBeforeSelector/h2CascPtInvMass", "Casc, pT vs Inv.Mass;pT;Inv.Mass", {kTH2F, {axisPtCasc, axisInvMassCasc}});
    }
    // Histograms for QA - Distributions after applying selection
    if (fillHistoAfterSel) {
      registry.add("QaAfterSelector/h2V0PosDauPtEta", "V0 pos daughter, pT vs Eta;pT(GeV);eta", {kTH2F, {axisPtV0PosDau, axisEta}});
      registry.add("QaAfterSelector/h2V0NegDauPtEta", "V0 neg daughter, pT vs Eta;pT(GeV);eta", {kTH2F, {axisPtV0NegDau, axisEta}});
      registry.add("QaAfterSelector/h2BachPtEta", "Casc bachelor, pT vs Eta;pT(GeV);eta", {kTH2F, {axisPtBach, axisEta}});
      registry.add("QaAfterSelector/h2CharmBachPtEta", "Charm bachelor, pT vs Eta;pT(GeV);eta", {kTH2F, {axisPtCharmBach, axisEta}});
      registry.add("QaAfterSelector/h1CharmBachPt", "Charm bachelor, pT;pT(GeV);", {kTH1F, {axisPtCharmBach}});

      registry.add("QaAfterSelector/h2V0PosDauPtDcaXY", "V0 pos daughter, pT vs DcaXY to PV;pT;DcaXY To PV", {kTH2F, {axisPtV0PosDau, axisDcaXY}});
      registry.add("QaAfterSelector/h2V0NegDauPtDcaXY", "V0 neg daughter, pT vs DcaXY to PV;pT;DcaXY To PV", {kTH2F, {axisPtV0NegDau, axisDcaXY}});
      registry.add("QaAfterSelector/h2BachPtDcaXY", "Casc bachelor, pT vs DcaXY to PV;pT;DcaXY To PV", {kTH2F, {axisPtBach, axisDcaXY}});
      registry.add("QaAfterSelector/h2CharmBachPtDcaXY", "Charm bach, pT vs DcaXY to PV;pT;DcaXY To PV", {kTH2F, {axisPtCharmBach, axisImpactParXY}});
      registry.add("QaAfterSelector/h2CharmBachPtDcaZ", "Charm bach, pT vs DcaZ to PV;pT;DcaZ To PV", {kTH2F, {axisPtCharmBach, axisImpactParZ}});
      registry.add("QaAfterSelector/h2CascadePtDcaXY", "Cascade, pT vs DcaXY to PV;pT;DcaXY To PV", {kTH2F, {axisPtCasc, axisImpactParXY}});
      registry.add("QaAfterSelector/h2CascadePtDcaZ", "Cascade, pT vs DcaZ to PV;pT;DcaZ To PV", {kTH2F, {axisPtCasc, axisImpactParZ}});

      registry.add("QaAfterSelector/h2V0PosDauPtTpcClsFound", "V0 pos daughter, pT vs TpcClsFound;pT(GeV);TpcClsFound", {kTH2F, {axisPtV0PosDau, axisTpcClsFound}});
      registry.add("QaAfterSelector/h2V0NegDauPtTpcClsFound", "V0 neg daughter, pT vs TpcClsFound;pT(GeV);TpcClsFound", {kTH2F, {axisPtV0NegDau, axisTpcClsFound}});
      registry.add("QaAfterSelector/h2BachPtTpcClsFound", "Bach, pT vs TpcClsFound;pT(GeV);TpcClsFound", {kTH2F, {axisPtBach, axisTpcClsFound}});
      registry.add("QaAfterSelector/h2CharmBachPtTpcClsFound", "Charm Bach, pT vs TpcClsFound;pT(GeV);TpcClsFound", {kTH2F, {axisPtCharmBach, axisTpcClsFound}});
      registry.add("QaAfterSelector/h2V0PosDauPtTpcNClsCrossedRows", "V0 pos daughter, pT vs TpcNClsCrossedRows;pT(GeV);TpcNClsCrossedRows", {kTH2F, {axisPtV0PosDau, axisTpcNClsCrossedRows}});
      registry.add("QaAfterSelector/h2V0NegDauPtTpcNClsCrossedRows", "V0 neg daughter, pT vs TpcNClsCrossedRows;pT(GeV);TpcNClsCrossedRows", {kTH2F, {axisPtV0NegDau, axisTpcNClsCrossedRows}});
      registry.add("QaAfterSelector/h2BachPtTpcNClsCrossedRows", "Bach, pT vs TpcNClsCrossedRows;pT(GeV);TpcNClsCrossedRows", {kTH2F, {axisPtBach, axisTpcNClsCrossedRows}});
      registry.add("QaAfterSelector/h2CharmBachPtTpcNClsCrossedRows", "Charm Bach, pT vs TpcNClsCrossedRows;pT(GeV);TpcNClsCrossedRows", {kTH2F, {axisPtCharmBach, axisTpcNClsCrossedRows}});
      registry.add("QaAfterSelector/h2V0PosDauPtTpcCrossedRowsOverFindableCls", "V0 pos daughter, pT vs TpcCrossedRowsOverFindableCls;pT(GeV);TpcCrossedRowsOverFindableCls", {kTH2F, {axisPtV0PosDau, axisTpcCrossedRowsOverFindableCls}});
      registry.add("QaAfterSelector/h2V0NegDauPtTpcCrossedRowsOverFindableCls", "V0 neg daughter, pT vs TpcCrossedRowsOverFindableCls;pT(GeV);TpcCrossedRowsOverFindableCls", {kTH2F, {axisPtV0NegDau, axisTpcCrossedRowsOverFindableCls}});
      registry.add("QaAfterSelector/h2BachPtTpcCrossedRowsOverFindableCls", "Bach, pT vs TpcCrossedRowsOverFindableCls;pT(GeV);TpcCrossedRowsOverFindableCls", {kTH2F, {axisPtBach, axisTpcCrossedRowsOverFindableCls}});
      registry.add("QaAfterSelector/h2CharmBachPtTpcCrossedRowsOverFindableCls", "Charm Bach, pT vs TpcCrossedRowsOverFindableCls;pT(GeV);TpcCrossedRowsOverFindableCls", {kTH2F, {axisPtCharmBach, axisTpcCrossedRowsOverFindableCls}});
      registry.add("QaAfterSelector/h2V0PosDauPtTpcChi2NCls", "V0 pos daughter, pT vs TpcChi2NCls;pT(GeV);TpcChi2NCls", {kTH2F, {axisPtV0PosDau, axisTpcChi2NCl}});
      registry.add("QaAfterSelector/h2V0NegDauPtTpcChi2NCls", "V0 neg daughter, pT vs TpcChi2NCls;pT(GeV);TpcChi2NCls", {kTH2F, {axisPtV0NegDau, axisTpcChi2NCl}});
      registry.add("QaAfterSelector/h2BachPtTpcChi2NCls", "Bach, pT vs TpcChi2NCls;pT(GeV);TpcChi2NCls", {kTH2F, {axisPtBach, axisTpcChi2NCl}});
      registry.add("QaAfterSelector/h2CharmBachPtTpcChi2NCls", "Charm Bach, pT vs TpcChi2NCls;pT(GeV);TpcChi2NCls", {kTH2F, {axisPtCharmBach, axisTpcChi2NCl}});
      registry.add("QaAfterSelector/h2CharmBachPtItsNCls", "Charm Bach, pT vs ItsNCls;pT(GeV);ItsNCls", {kTH2F, {axisPtCharmBach, axisItsNCls}});
      registry.add("QaAfterSelector/h2CharmBachPtItsChi2NCls", "Charm Bach, pT vs ItsChi2NCls;pT(GeV);ItsChi2NCls", {kTH2F, {axisPtCharmBach, axisItsChi2NCl}});

      registry.add("QaAfterSelector/h2PiFromLamPtTpcNSigma", "Pi from Lambda, pT vs Tpc N-Sigma;pT(GeV);Tpc N-Sigma", {kTH2F, {axisPtV0NegDau, axisNSigmaTpc}});
      registry.add("QaAfterSelector/h2PrFromLamPtTpcNSigma", "Pr from Lambda, pT vs Tpc N-Sigma;pT(GeV);Tpc N-Sigma", {kTH2F, {axisPtV0PosDau, axisNSigmaTpc}});
      registry.add("QaAfterSelector/h2PiFromCascPtTpcNSigma", "Bach, pT vs Tpc N-Sigma;pT(GeV);Tpc N-Sigma", {kTH2F, {axisPtBach, axisNSigmaTpc}});
      registry.add("QaAfterSelector/h2PiFromCharmPtTpcNSigma", "Charm Bach, pT vs Tpc N-Sigma;pT(GeV);Tpc N-Sigma", {kTH2F, {axisPtCharmBach, axisNSigmaTpc}});

      registry.add("QaAfterSelector/h2V0PtRadius", "V0, pT vs radius;pT;V0Radius", {kTH2F, {axisPtV0, axisRadius}});
      registry.add("QaAfterSelector/h2V0PtDaughterDca", "V0, pT vs Dca between daughters;pT;Dca between Daughters", {kTH2F, {axisPtV0, axisDaughterDca}});
      registry.add("QaAfterSelector/h2V0PtCosPA", "V0, pT vs cosPA;pT;CosPA", {kTH2F, {axisPtV0, axisCosPa}});

      registry.add("QaAfterSelector/h2CascPtRadius", "Casc, pT vs radius;pT;CascRadius", {kTH2F, {axisPtCasc, axisRadius}});
      registry.add("QaAfterSelector/h2CascPtDaughterDca", "Casc, pT vs Dca between daughters;pT;Dca between Daughters", {kTH2F, {axisPtCasc, axisDaughterDca}});
      registry.add("QaAfterSelector/h2CascPtCosPA", "Casc, pT vs cosPA;pT;CosPA", {kTH2F, {axisPtCasc, axisCosPa}});

      registry.add("QaAfterSelector/h2V0PtInvMass", "V0, pT vs Inv.Mass;pT;Inv.Mass", {kTH2F, {axisPtV0, axisInvMassV0}});
      registry.add("QaAfterSelector/h2CascPtInvMass", "Casc, pT vs Inv.Mass;pT;Inv.Mass", {kTH2F, {axisPtCasc, axisInvMassCasc}});
    }
    
    // Histograms for QA - Summarize selection status
    const AxisSpec axisSel{NSelections, -0.5f, +NSelections - 0.5, "status"};
    registry.add("hSelSignDec", "hSelSignDec;status;entries", {HistType::kTH1F, {axisSel}});

    registry.add("hSelStatus", "hSelStatus;# of candidate passed given cut;", {HistType::kTH1F, {axisSel}});
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + fromCreator, "FromCreator");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passPtPiFromCasc, "PassPtPiFromCasc");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passImpactParXYCascadeToPv, "PassImpactParXYCascadeToPv");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passImpactParZCascadeToPv, "PassImpactParZCascadeT0Pv");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passCpaV0ToCascade, "PassCpaV0ToCascade");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passChi2GeoV0, "PassChi2GeoV0");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passChi2GeoCascade, "PassChi2GeoCascade");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passChi2TopoOverNdfV0ToPv, "PassChi2TopoOverNdfV0ToPv");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passChi2TopoOverNdfCascadeToPv, "PassChi2TopoOverNdfCascadeToPv");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passChi2TopoOverNdfV0ToCascade, "PassChi2TopoOverNdfV0ToCascade");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passDecayLengthNormKfV0, "PassDecayLengthNormKfV0");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passDecayLengthNormKfCascade, "PassDecayLengthNormKfCascade");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passEtaCharmBach, "PassEtaTrackCharmBach");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passPtCharmBach, "PassPtPiFromCharmBach");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passImpactParXYCharmBachToPv, "PassImpactParXYCharmBachToPv");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passImpactParZCharmBachToPv, "PassImpactParZCharmBachToPv");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passYCharmHadronMax, "PassYCharmHadronMax");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passCpaCascadeToCharmHadron, "PassCpaCascadeToCharmHadron");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passChi2GeoXic, "PassChi2GeoXic");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passChi2TopoXicToPv, "PassChi2TopoXicToPv");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passChi2TopoCascToXic, "PassChi2TopoCascToXic");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passDecayLengthXYXic, "PassDecayLengthXYXic");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passCTauXic, "PassCTauXic");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passTrackTpcQualityPiFromLam, "PassTrackTpcQualityPiFromLam");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passTrackTpcQualityPrFromLam, "PassTrackTpcQualityPrFromLam");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passTrackTpcQualityPiFromCasc, "PassTrackTpcQualityPiFromCasc");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passTrackTpcQualityPiFromCharm, "PassTrackTpcQualityPiFromCharm");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passTrackItsQualityPiFromCharm, "PassTrackItsQualityPiFromCharm");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passStatusPidLambda, "PassStatusPidLambda");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passStatusPidCascade, "PassStatusPidCascade");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passStatusPidCharmBaryon, "PassStatusPidCharmBaryon");
    registry.get<TH1>(HIST("hSelStatus"))->GetXaxis()->SetBinLabel(1 + passMlSelection, "PassMlSelection");

    // invarinat mass histograms
    registry.add("h2CharmHadPtInvMassSelStatus01", "Charm hadron, Pt vs Inv.Mass;pT;Inv.Mass ", {HistType::kTH2F, {axisPtCharmHad, axisInvMassCharmHad}});
    registry.add("h2CharmHadPtInvMassSelStatus03", "Charm hadron, Pt vs Inv.Mass;pT;Inv.Mass ", {HistType::kTH2F, {axisPtCharmHad, axisInvMassCharmHad}});
    registry.add("h2CharmHadPtInvMassSelStatus07", "Charm hadron, Pt vs Inv.Mass;pT;Inv.Mass ", {HistType::kTH2F, {axisPtCharmHad, axisInvMassCharmHad}});
    registry.add("h2CharmHadPtInvMassSelStatus15", "Charm hadron, Pt vs Inv.Mass;pT;Inv.Mass ", {HistType::kTH2F, {axisPtCharmHad, axisInvMassCharmHad}});

    // HfMlResponse initialization
    if (applyMl) {
      if (doprocessSelectionDCAFitter) {
        hfMlResponseDca.configure(binsPtMl, cutsMl, cutDirMl, nClassesMl);
        if (loadModelsFromCCDB) {
          ccdbApi.init(ccdbUrl);
          hfMlResponseDca.setModelPathsCCDB(onnxFileNames, ccdbApi, modelPathsCCDB, timestampCCDB);
        } else {
          hfMlResponseDca.setModelPathsLocal(onnxFileNames);
        }
        hfMlResponseDca.cacheInputFeaturesIndices(namesInputFeatures);
        hfMlResponseDca.init();
      } else {
        hfMlResponseKf.configure(binsPtMl, cutsMl, cutDirMl, nClassesMl);
        if (loadModelsFromCCDB) {
          ccdbApi.init(ccdbUrl);
          hfMlResponseKf.setModelPathsCCDB(onnxFileNames, ccdbApi, modelPathsCCDB, timestampCCDB);
        } else {
          hfMlResponseKf.setModelPathsLocal(onnxFileNames);
        }
        hfMlResponseKf.cacheInputFeaturesIndices(namesInputFeatures);
        hfMlResponseKf.init();
      }
    }
  }

  // Fill histograms for QA
  template <typename TCand>
  void fillQaHistograms(bool isBeforeSel,
                        TCand const& candidate,
                        TracksSel const& tracks,
                        TracksSelLf const& lfTracks)
  {
    // Getting tracks
    auto trackV0PosDau = lfTracks.rawIteratorAt(candidate.posTrackId());
    auto trackV0NegDau = lfTracks.rawIteratorAt(candidate.negTrackId());
    auto trackPiFromCasc = lfTracks.rawIteratorAt(candidate.bachelorId());
    auto trackPiFromCharm = tracks.rawIteratorAt(candidate.prong1Id());

    auto trackPiFromLam = (trackPiFromCharm.sign() < 0) ? trackV0PosDau : trackV0NegDau;
    auto trackPrFromLam = (trackPiFromCharm.sign() < 0) ? trackV0NegDau : trackV0PosDau;

    // pT of daughter tracks
    const auto ptV0PosDau = trackV0PosDau.pt();
    const auto ptV0NegDau = trackV0NegDau.pt();
    const auto ptPiFromCasc = trackPiFromCasc.pt();
    const auto ptPiFromCharm = trackPiFromCharm.pt();

    // pT of V0 and cascade
    const auto ptV0 = RecoDecay::sqrtSumOfSquares(
      trackV0PosDau.px() + trackV0NegDau.px(),
      trackV0PosDau.py() + trackV0NegDau.py());

    const auto ptCasc = RecoDecay::sqrtSumOfSquares(
      candidate.pxProng0(), candidate.pyProng0());

    // Radius of V0 and cascade
    const auto radiusV0 = RecoDecay::sqrtSumOfSquares(
      candidate.xV0Vertex(), candidate.yV0Vertex());

    const auto radiusCasc = RecoDecay::sqrtSumOfSquares(
      candidate.xCascadeVertex(), candidate.yCascadeVertex());

    if (isBeforeSel) {
      // Pseudorapidity
      registry.fill(HIST("QaBeforeSelector/h2V0PosDauPtEta"), ptV0PosDau, trackV0PosDau.eta());
      registry.fill(HIST("QaBeforeSelector/h2V0NegDauPtEta"), ptV0NegDau, trackV0NegDau.eta());
      registry.fill(HIST("QaBeforeSelector/h2BachPtEta"), ptPiFromCasc, trackPiFromCasc.eta());
      registry.fill(HIST("QaBeforeSelector/h2CharmBachPtEta"), ptPiFromCharm, trackPiFromCharm.eta());
      registry.fill(HIST("QaBeforeSelector/h1CharmBachPt"), ptPiFromCharm);

      // DCA XY of LF daughter tracks to PV
      registry.fill(HIST("QaBeforeSelector/h2V0PosDauPtDcaXY"), ptV0PosDau, candidate.impactParameterXYV0PosDau());
      registry.fill(HIST("QaBeforeSelector/h2V0NegDauPtDcaXY"), ptV0NegDau, candidate.impactParameterXYV0NegDau());
      registry.fill(HIST("QaBeforeSelector/h2BachPtDcaXY"), ptPiFromCasc, candidate.impactParameterXYCascadeBach());

      // Dca XY of Charm bach & Cascade to PV
      registry.fill(HIST("QaBeforeSelector/h2CharmBachPtDcaXY"), ptPiFromCharm, candidate.impactParameter1());
      registry.fill(HIST("QaBeforeSelector/h2CharmBachPtDcaZ"), ptPiFromCharm, candidate.impactParameterZ1());
      registry.fill(HIST("QaBeforeSelector/h2CascadePtDcaXY"), ptCasc, candidate.impactParameter0());
      registry.fill(HIST("QaBeforeSelector/h2CascadePtDcaZ"), ptCasc, candidate.impactParameterZ0());

      // V0 topological variables
      registry.fill(HIST("QaBeforeSelector/h2V0PtRadius"), ptV0, radiusV0);
      registry.fill(HIST("QaBeforeSelector/h2V0PtDaughterDca"), ptV0, candidate.dcaV0Daughters());
      registry.fill(HIST("QaBeforeSelector/h2V0PtCosPA"), ptV0, candidate.cpaV0());

      // Cascade topological variables
      registry.fill(HIST("QaBeforeSelector/h2CascPtRadius"), ptCasc, radiusCasc);
      registry.fill(HIST("QaBeforeSelector/h2CascPtDaughterDca"), ptCasc, candidate.dcaCascadeDaughters());
      registry.fill(HIST("QaBeforeSelector/h2CascPtCosPA"), ptCasc, candidate.cpaCascade());

      // TPC number of found clusters
      registry.fill(HIST("QaBeforeSelector/h2V0PosDauPtTpcClsFound"), ptV0PosDau, trackV0PosDau.tpcNClsFound());
      registry.fill(HIST("QaBeforeSelector/h2V0NegDauPtTpcClsFound"), ptV0NegDau, trackV0NegDau.tpcNClsFound());
      registry.fill(HIST("QaBeforeSelector/h2BachPtTpcClsFound"), ptPiFromCasc, trackPiFromCasc.tpcNClsFound());
      registry.fill(HIST("QaBeforeSelector/h2CharmBachPtTpcClsFound"), ptPiFromCharm, trackPiFromCharm.tpcNClsFound());

      // TPC number of crossed rows
      registry.fill(HIST("QaBeforeSelector/h2V0PosDauPtTpcNClsCrossedRows"), ptV0PosDau, trackV0PosDau.tpcNClsCrossedRows());
      registry.fill(HIST("QaBeforeSelector/h2V0NegDauPtTpcNClsCrossedRows"), ptV0NegDau, trackV0NegDau.tpcNClsCrossedRows());
      registry.fill(HIST("QaBeforeSelector/h2BachPtTpcNClsCrossedRows"), ptPiFromCasc, trackPiFromCasc.tpcNClsCrossedRows());
      registry.fill(HIST("QaBeforeSelector/h2CharmBachPtTpcNClsCrossedRows"), ptPiFromCharm, trackPiFromCharm.tpcNClsCrossedRows());

      // TPC crossed rows over findable clusters
      registry.fill(HIST("QaBeforeSelector/h2V0PosDauPtTpcCrossedRowsOverFindableCls"), ptV0PosDau, trackV0PosDau.tpcCrossedRowsOverFindableCls());
      registry.fill(HIST("QaBeforeSelector/h2V0NegDauPtTpcCrossedRowsOverFindableCls"), ptV0NegDau, trackV0NegDau.tpcCrossedRowsOverFindableCls());
      registry.fill(HIST("QaBeforeSelector/h2BachPtTpcCrossedRowsOverFindableCls"), ptPiFromCasc, trackPiFromCasc.tpcCrossedRowsOverFindableCls());
      registry.fill(HIST("QaBeforeSelector/h2CharmBachPtTpcCrossedRowsOverFindableCls"), ptPiFromCharm, trackPiFromCharm.tpcCrossedRowsOverFindableCls());

      // TPC chi2 per cluster
      registry.fill(HIST("QaBeforeSelector/h2V0PosDauPtTpcChi2NCls"), ptV0PosDau, trackV0PosDau.tpcChi2NCl());
      registry.fill(HIST("QaBeforeSelector/h2V0NegDauPtTpcChi2NCls"), ptV0NegDau, trackV0NegDau.tpcChi2NCl());
      registry.fill(HIST("QaBeforeSelector/h2BachPtTpcChi2NCls"), ptPiFromCasc, trackPiFromCasc.tpcChi2NCl());
      registry.fill(HIST("QaBeforeSelector/h2CharmBachPtTpcChi2NCls"), ptPiFromCharm, trackPiFromCharm.tpcChi2NCl());

      // TPC N-sigma
      registry.fill(HIST("QaBeforeSelector/h2PiFromLamPtTpcNSigma"), trackPiFromLam.pt(), trackPiFromLam.tpcNSigmaPi());
      registry.fill(HIST("QaBeforeSelector/h2PrFromLamPtTpcNSigma"), trackPrFromLam.pt(), trackPrFromLam.tpcNSigmaPr());
      registry.fill(HIST("QaBeforeSelector/h2PiFromCascPtTpcNSigma"), ptPiFromCasc, trackPiFromCasc.tpcNSigmaPi());
      registry.fill(HIST("QaBeforeSelector/h2PiFromCharmPtTpcNSigma"), ptPiFromCharm, trackPiFromCharm.tpcNSigmaPi());

      // ITS track quality
      registry.fill(HIST("QaBeforeSelector/h2CharmBachPtItsNCls"), ptPiFromCharm, trackPiFromCharm.itsNCls());
      registry.fill(HIST("QaBeforeSelector/h2CharmBachPtItsChi2NCls"), ptPiFromCharm, trackPiFromCharm.itsChi2NCl());

      // Inv.Mass V0 & Casc
      registry.fill(HIST("QaBeforeSelector/h2V0PtInvMass"), ptV0, candidate.massLambda());
      registry.fill(HIST("QaBeforeSelector/h2CascPtInvMass"), ptCasc, candidate.massCascade());
    } else {
      // Pseudorapidity
      registry.fill(HIST("QaAfterSelector/h2V0PosDauPtEta"), ptV0PosDau, trackV0PosDau.eta());
      registry.fill(HIST("QaAfterSelector/h2V0NegDauPtEta"), ptV0NegDau, trackV0NegDau.eta());
      registry.fill(HIST("QaAfterSelector/h2BachPtEta"), ptPiFromCasc, trackPiFromCasc.eta());
      registry.fill(HIST("QaAfterSelector/h2CharmBachPtEta"), ptPiFromCharm, trackPiFromCharm.eta());
      registry.fill(HIST("QaAfterSelector/h1CharmBachPt"), ptPiFromCharm);

      // DCA XY of LF daughter tracks to PV
      registry.fill(HIST("QaAfterSelector/h2V0PosDauPtDcaXY"), ptV0PosDau, candidate.impactParameterXYV0PosDau());
      registry.fill(HIST("QaAfterSelector/h2V0NegDauPtDcaXY"), ptV0NegDau, candidate.impactParameterXYV0NegDau());
      registry.fill(HIST("QaAfterSelector/h2BachPtDcaXY"), ptPiFromCasc, candidate.impactParameterXYCascadeBach());

      // Dca XY of Charm bach & Cascade to PV
      registry.fill(HIST("QaAfterSelector/h2CharmBachPtDcaXY"), ptPiFromCharm, candidate.impactParameter1());
      registry.fill(HIST("QaAfterSelector/h2CharmBachPtDcaZ"), ptPiFromCharm, candidate.impactParameterZ1());
      registry.fill(HIST("QaAfterSelector/h2CascadePtDcaXY"), ptCasc, candidate.impactParameter0());
      registry.fill(HIST("QaAfterSelector/h2CascadePtDcaZ"), ptCasc, candidate.impactParameterZ0());

      // V0 topological variables
      registry.fill(HIST("QaAfterSelector/h2V0PtRadius"), ptV0, radiusV0);
      registry.fill(HIST("QaAfterSelector/h2V0PtDaughterDca"), ptV0, candidate.dcaV0Daughters());
      registry.fill(HIST("QaAfterSelector/h2V0PtCosPA"), ptV0, candidate.cpaV0());

      // Cascade topological variables
      registry.fill(HIST("QaAfterSelector/h2CascPtRadius"), ptCasc, radiusCasc);
      registry.fill(HIST("QaAfterSelector/h2CascPtDaughterDca"), ptCasc, candidate.dcaCascadeDaughters());
      registry.fill(HIST("QaAfterSelector/h2CascPtCosPA"), ptCasc, candidate.cpaCascade());

      // TPC number of found clusters
      registry.fill(HIST("QaAfterSelector/h2V0PosDauPtTpcClsFound"), ptV0PosDau, trackV0PosDau.tpcNClsFound());
      registry.fill(HIST("QaAfterSelector/h2V0NegDauPtTpcClsFound"), ptV0NegDau, trackV0NegDau.tpcNClsFound());
      registry.fill(HIST("QaAfterSelector/h2BachPtTpcClsFound"), ptPiFromCasc, trackPiFromCasc.tpcNClsFound());
      registry.fill(HIST("QaAfterSelector/h2CharmBachPtTpcClsFound"), ptPiFromCharm, trackPiFromCharm.tpcNClsFound());

      // TPC number of crossed rows
      registry.fill(HIST("QaAfterSelector/h2V0PosDauPtTpcNClsCrossedRows"), ptV0PosDau, trackV0PosDau.tpcNClsCrossedRows());
      registry.fill(HIST("QaAfterSelector/h2V0NegDauPtTpcNClsCrossedRows"), ptV0NegDau, trackV0NegDau.tpcNClsCrossedRows());
      registry.fill(HIST("QaAfterSelector/h2BachPtTpcNClsCrossedRows"), ptPiFromCasc, trackPiFromCasc.tpcNClsCrossedRows());
      registry.fill(HIST("QaAfterSelector/h2CharmBachPtTpcNClsCrossedRows"), ptPiFromCharm, trackPiFromCharm.tpcNClsCrossedRows());

      // TPC crossed rows over findable clusters
      registry.fill(HIST("QaAfterSelector/h2V0PosDauPtTpcCrossedRowsOverFindableCls"), ptV0PosDau, trackV0PosDau.tpcCrossedRowsOverFindableCls());
      registry.fill(HIST("QaAfterSelector/h2V0NegDauPtTpcCrossedRowsOverFindableCls"), ptV0NegDau, trackV0NegDau.tpcCrossedRowsOverFindableCls());
      registry.fill(HIST("QaAfterSelector/h2BachPtTpcCrossedRowsOverFindableCls"), ptPiFromCasc, trackPiFromCasc.tpcCrossedRowsOverFindableCls());
      registry.fill(HIST("QaAfterSelector/h2CharmBachPtTpcCrossedRowsOverFindableCls"), ptPiFromCharm, trackPiFromCharm.tpcCrossedRowsOverFindableCls());

      // TPC N-sigma
      registry.fill(HIST("QaAfterSelector/h2PiFromLamPtTpcNSigma"), trackPiFromLam.pt(), trackPiFromLam.tpcNSigmaPi());
      registry.fill(HIST("QaAfterSelector/h2PrFromLamPtTpcNSigma"), trackPrFromLam.pt(), trackPrFromLam.tpcNSigmaPr());
      registry.fill(HIST("QaAfterSelector/h2PiFromCascPtTpcNSigma"), ptPiFromCasc, trackPiFromCasc.tpcNSigmaPi());
      registry.fill(HIST("QaAfterSelector/h2PiFromCharmPtTpcNSigma"), ptPiFromCharm, trackPiFromCharm.tpcNSigmaPi());

      // TPC chi2 per cluster
      registry.fill(HIST("QaAfterSelector/h2V0PosDauPtTpcChi2NCls"), ptV0PosDau, trackV0PosDau.tpcChi2NCl());
      registry.fill(HIST("QaAfterSelector/h2V0NegDauPtTpcChi2NCls"), ptV0NegDau, trackV0NegDau.tpcChi2NCl());
      registry.fill(HIST("QaAfterSelector/h2BachPtTpcChi2NCls"), ptPiFromCasc, trackPiFromCasc.tpcChi2NCl());
      registry.fill(HIST("QaAfterSelector/h2CharmBachPtTpcChi2NCls"), ptPiFromCharm, trackPiFromCharm.tpcChi2NCl());

      // ITS track quality
      registry.fill(HIST("QaAfterSelector/h2CharmBachPtItsNCls"), ptPiFromCharm, trackPiFromCharm.itsNCls());
      registry.fill(HIST("QaAfterSelector/h2CharmBachPtItsChi2NCls"), ptPiFromCharm, trackPiFromCharm.itsChi2NCl());

      // Inv.Mass V0 & Casc
      registry.fill(HIST("QaAfterSelector/h2V0PtInvMass"), ptV0, candidate.massLambda());
      registry.fill(HIST("QaAfterSelector/h2CascPtInvMass"), ptCasc, candidate.massCascade());
    }
  }

  // TODO: check if all these cuts are needed and remove those that are already applied in the candidate creator
  // Selection on LF related informations
  // returns true if all cuts are passed
  template <int svReco, typename T>
  bool selectOnLf(const T& candidate, const int& inputPtBin, TracksSelLf const& lfTracks)
  {
    bool resSelection = true;

    auto trackPiFromCasc = lfTracks.rawIteratorAt(candidate.bachelorId());

    // pT: Bachelor
    if (std::abs(trackPiFromCasc.pt()) < ptPiFromCascMin) {
      resSelection = false;
    } else {
      registry.fill(HIST("hSelStatus"), passPtPiFromCasc);
    }

    // Impact parameter of Cascade to PV
    if (std::abs(candidate.impactParameter0()) < impactParXYCascMin || std::abs(candidate.impactParameter0()) > impactParXYCascMax) {
      resSelection = false;
    } else {
      registry.fill(HIST("hSelStatus"), passImpactParXYCascadeToPv);
    }

    // Impact parameter of Cascade to PV
    if (std::abs(candidate.impactParameterZ0()) < impactParZCascMin || std::abs(candidate.impactParameterZ0()) > impactParZCascMax) {
      resSelection = false;
    } else {
      registry.fill(HIST("hSelStatus"), passImpactParZCascadeToPv);
    }

    // Extra cuts for KFParticle
    if constexpr (svReco == doKfParticle) {

      // Cosine of Pointing angle of v0 to Cascade
      if (candidate.cpaV0ToCascade() < cuts->get(inputPtBin, "cosPaV0ToCasc")) {
        resSelection = false;
      } else {
        registry.fill(HIST("hSelStatus"), passCpaV0ToCascade);
      }

      // Chi2
      if (candidate.chi2GeoV0() < 0 || candidate.chi2GeoV0() > cuts->get(inputPtBin, "chi2GeoV0")) {
        resSelection = false;
      } else {
        registry.fill(HIST("hSelStatus"), passChi2GeoV0);
      }

      if (candidate.chi2GeoCascade() < 0 || candidate.chi2GeoCascade() > cuts->get(inputPtBin, "chi2GeoCasc")) {
        resSelection = false;
      } else {
        registry.fill(HIST("hSelStatus"), passChi2GeoCascade);
      }

      if (candidate.chi2TopoOverNdfV0ToPv() > 0 && candidate.chi2TopoOverNdfV0ToPv() < cuts->get(inputPtBin, "chi2TopoV0ToPv")) {
        resSelection = false;
      } else {
        registry.fill(HIST("hSelStatus"), passChi2TopoOverNdfV0ToPv);
      }

      if (candidate.chi2TopoOverNdfCascadeToPv() < 0 || candidate.chi2TopoOverNdfCascadeToPv() > cuts->get(inputPtBin, "chi2TopoCascToPv")) {
        resSelection = false;
      } else {
        registry.fill(HIST("hSelStatus"), passChi2TopoOverNdfCascadeToPv);
      }

      if (candidate.chi2TopoOverNdfV0ToCascade() < 0 || candidate.chi2TopoOverNdfV0ToCascade() > cuts->get(inputPtBin, "chi2TopoV0ToCasc")) {
        resSelection = false;
      } else {
        registry.fill(HIST("hSelStatus"), passChi2TopoOverNdfV0ToCascade);
      }

      // ldl
      if (candidate.decayLengthNormKfV0() < cuts->get(inputPtBin, "v0ldl")) {
        resSelection = false;
      } else {
        registry.fill(HIST("hSelStatus"), passDecayLengthNormKfV0);
      }

      if (candidate.decayLengthNormKfCascade() < cuts->get(inputPtBin, "cascldl")) {
        resSelection = false;
      } else {
        registry.fill(HIST("hSelStatus"), passDecayLengthNormKfCascade);
      }
    }

    return resSelection;
  }

  // TODO: check if all these cuts are needed and remove those that are already applied in the candidate creator
  // Apply cuts with charm baryon & charm bachelor related informations
  // returns true if all cuts are passed
  template <int svReco, typename T>
  bool selectOnHf(const T& candidate, const int& inputPtBin, TracksSel const& tracks)
  {
    bool resSelection = true;

    auto trackPiFromCharm = tracks.rawIteratorAt(candidate.prong1Id());

    // eta selection on charm bayron bachelor
    if (std::abs(trackPiFromCharm.eta()) > etaTrackCharmBachMax) {
      resSelection = false;
    } else {
      registry.fill(HIST("hSelStatus"), passEtaCharmBach);
    }

    // pT: Charm Bachelor
    double ptPiFromCharmBaryon = RecoDecay::sqrtSumOfSquares(candidate.pxProng1(), candidate.pyProng1());
    if (ptPiFromCharmBaryon < cuts->get(inputPtBin, "ptPiFromCharmBaryon")) {
      resSelection = false;
    } else {
      registry.fill(HIST("hSelStatus"), passPtCharmBach);
    }

    // Impact parameter of charm bachelor to PV
    if ((std::abs(candidate.impactParameter1()) < impactParXYPiFromCharmBaryonMin) || (std::abs(candidate.impactParameter1()) > impactParXYPiFromCharmBaryonMax)) {
      resSelection = false;
    } else {
      registry.fill(HIST("hSelStatus"), passImpactParXYCharmBachToPv);
    }

    if ((std::abs(candidate.impactParameterZ1()) < impactParZPiFromCharmBaryonMin) || (std::abs(candidate.impactParameterZ1()) > impactParZPiFromCharmBaryonMax)) {
      resSelection = false;
    } else {
      registry.fill(HIST("hSelStatus"), passImpactParZCharmBachToPv);
    }

    // specific selections with KFParticle output
    if constexpr (svReco == doKfParticle) {
      // Cosine of pointing angle
      if (candidate.cpaCascadeToCharmHadron() < cuts->get(inputPtBin, "cosPaCascToXic")) {
        resSelection = false;
      } else {
        registry.fill(HIST("hSelStatus"), passCpaCascadeToCharmHadron);
      }

      // Chi2
      if (candidate.chi2Geo() < 0 || candidate.chi2Geo() > cuts->get(inputPtBin, "chi2GeoXic")) {
        resSelection = false;
      } else {
        registry.fill(HIST("hSelStatus"), passChi2GeoXic);
      }

      if (candidate.chi2TopoOverNdfToPv() < 0 || candidate.chi2TopoOverNdfToPv() > cuts->get(inputPtBin, "chi2TopoXicToPv")) {
        resSelection = false;
      } else {
        registry.fill(HIST("hSelStatus"), passChi2TopoXicToPv);
      }

      // TODO: check if this cut is needed,the QA KF table has no dedicated charm-bachelor-to-PV topological chi2 column
      // if (candidate.chi2TopoPiFromXicToPv() < 0 || candidate.chi2TopoPiFromXicToPv() > cuts->get(inputPtBin, "chi2TopoPiFromXicToPv")) {
      //   return false;
      // }
      // registry.fill(HIST("hSelStatusHf"), 8.0);

      if (candidate.chi2TopoOverNdfCascadeToCharmHadron() < 0 || candidate.chi2TopoOverNdfCascadeToCharmHadron() > cuts->get(inputPtBin, "chi2TopoCascToXic")) {
        resSelection = false;
      } else {
        registry.fill(HIST("hSelStatus"), passChi2TopoCascToXic);
      }

      // Decay Length
      if (std::abs(candidate.decayLengthXY()) > cuts->get(inputPtBin, "decayLenXYXic")) {
        resSelection = false;
      } else {
        registry.fill(HIST("hSelStatus"), passDecayLengthXYXic);
      }

      // TODO: this is not correct for the OmegaC0->XiPi decay, need to differentiate between the two decays
      // ctau
      if (std::abs(HfHelper::ctXiczero(candidate)) > cuts->get(inputPtBin, "cTauXic")) {
        resSelection = false;
      } else {
        registry.fill(HIST("hSelStatus"), passCTauXic);
      }
    }

    return resSelection;
  }

  template <int svReco, typename TCandTable>
  void runSelection(TCandTable const& candidates,
                    TracksSel const& tracks,
                    TracksSelLf const& lfTracks)
  {
    // looping over charm baryon candidates
    for (const auto& candidate : candidates) {
      int selectionStatus = 0;
      outputMlXic0ToXiPi.clear();

      if (!TESTBIT(candidate.hfflag(), hf_cand_casc_lf::DecayType2Prong::XiczeroOmegaczeroToXiPi)) {
        hfSelToXiPi(selectionStatus);
        if (applyMl) {
          hfMlToXiPi(outputMlXic0ToXiPi);
        }
        continue;
      }
      SETBIT(selectionStatus, aod::SelectionStep::RecoSkims);
      registry.fill(HIST("hSelStatus"), fromCreator);

      auto trackV0PosDau = lfTracks.rawIteratorAt(candidate.posTrackId());
      auto trackV0NegDau = lfTracks.rawIteratorAt(candidate.negTrackId());
      auto trackPiFromCasc = lfTracks.rawIteratorAt(candidate.bachelorId());
      auto trackPiFromCharm = tracks.rawIteratorAt(candidate.prong1Id());

      auto trackPiFromLam = trackV0NegDau;
      auto trackPrFromLam = trackV0PosDau;

      if (trackPiFromCharm.sign() < 0) {
        trackPiFromLam = trackV0PosDau;
        trackPrFromLam = trackV0NegDau;
        registry.fill(HIST("hSelSignDec"), 1); // anti-particle decay
      } else {
        registry.fill(HIST("hSelSignDec"), 0); // particle decay
      }

      // Fill QA histogram - Before selection
      if (fillHistoBeforeSel) {
        fillQaHistograms(true, candidate, tracks, lfTracks);
      }

      auto ptCandXic0 = candidate.pt();
      const double invMassCharmBaryon = HfHelper::invMassXiczeroToXiPi(candidate);

      // pT selection
      int pTBin = findBin(binsPt, ptCandXic0);
      if (pTBin == -1) {
        hfSelToXiPi(selectionStatus);
        if (applyMl) {
          hfMlToXiPi(outputMlXic0ToXiPi);
        }
        continue;
      } else {
        if (fillHistoCharmInvMass) {
          registry.fill(HIST("h2CharmHadPtInvMassSelStatus01"), ptCandXic0, invMassCharmBaryon);
        }
      }

      // Topological selection
      const bool selectionResOnLF = selectOnLf<svReco>(candidate, pTBin, lfTracks);
      const bool selectionResOnHF = selectOnHf<svReco>(candidate, pTBin, tracks);

      //  TPC clusters selections
      bool selectedTrackQuality = true;

      if (applyTrkSelLf) {
        if (!isSelectedTrackTpcQuality(trackPiFromLam, nClustersTpcMin, nTpcCrossedRowsMin, tpcCrossedRowsOverFindableClustersRatioMin, tpcChi2PerClusterMax)) {
          selectedTrackQuality = false;
        } else {
          registry.fill(HIST("hSelStatus"), passTrackTpcQualityPiFromLam);
        }

        if (!isSelectedTrackTpcQuality(trackPrFromLam, nClustersTpcMin, nTpcCrossedRowsMin, tpcCrossedRowsOverFindableClustersRatioMin, tpcChi2PerClusterMax)) {
          selectedTrackQuality = false;
        } else {
          registry.fill(HIST("hSelStatus"), passTrackTpcQualityPrFromLam);
        }

        if (!isSelectedTrackTpcQuality(trackPiFromCasc, nClustersTpcMin, nTpcCrossedRowsMin, tpcCrossedRowsOverFindableClustersRatioMin, tpcChi2PerClusterMax)) {
          selectedTrackQuality = false;
        } else {
          registry.fill(HIST("hSelStatus"), passTrackTpcQualityPiFromCasc);
        }
      }

      if (!isSelectedTrackTpcQuality(trackPiFromCharm, nClustersTpcMin, nTpcCrossedRowsMin, tpcCrossedRowsOverFindableClustersRatioMin, tpcChi2PerClusterMax)) {
        selectedTrackQuality = false;
      } else {
        registry.fill(HIST("hSelStatus"), passTrackTpcQualityPiFromCharm);
      }

      //  ITS clusters selection
      if (!isSelectedTrackItsQuality(trackPiFromCharm, nClustersItsMin, itsChi2PerClusterMax) || trackPiFromCharm.itsNClsInnerBarrel() < nClustersItsInnBarrMin) {
        selectedTrackQuality = false;
      } else {
        registry.fill(HIST("hSelStatus"), passTrackItsQualityPiFromCharm);
      }

      // Inv mass cut
      const bool statusInvMassLambda = std::abs(candidate.massLambda() - o2::constants::physics::MassLambda0) < v0MassWindow;
      const bool statusInvMassCascade = std::abs(candidate.massCascade() - o2::constants::physics::MassXiMinus) < cascMassWindow;

      bool statusInvMassCharmBaryon = (invMassCharmBaryon >= invMassCharmBaryonMin) && (invMassCharmBaryon <= invMassCharmBaryonMax);

      if (!selectionResOnLF || !selectionResOnHF || !selectedTrackQuality || !statusInvMassLambda || !statusInvMassCascade || !statusInvMassCharmBaryon) {
        hfSelToXiPi(selectionStatus);
        if (applyMl) {
          hfMlToXiPi(outputMlXic0ToXiPi);
        }

        continue;
      }
      SETBIT(selectionStatus, aod::SelectionStep::RecoTopol);
      if (fillHistoCharmInvMass) {
        registry.fill(HIST("h2CharmHadPtInvMassSelStatus03"), ptCandXic0, invMassCharmBaryon);
      }

      // Track level PID selection
      TrackSelectorPID::Status statusPidPrFromLam{};
      TrackSelectorPID::Status statusPidPiFromLam{};
      TrackSelectorPID::Status statusPidPiFromCasc{};
      TrackSelectorPID::Status statusPidPiFromCharmBaryon{};

      // TODO: add TPC and TOF option for PID selection
      if (usePidTpcOnly) {
        statusPidPrFromLam = selectorProton.statusTpc(trackPrFromLam);
        statusPidPiFromLam = selectorPion.statusTpc(trackPiFromLam);
        statusPidPiFromCasc = selectorPion.statusTpc(trackPiFromCasc);
        statusPidPiFromCharmBaryon = selectorPion.statusTpc(trackPiFromCharm);
      } else if (usePidTpcOrTof) {
        statusPidPrFromLam = selectorProton.statusTpcOrTof(trackPrFromLam);
        statusPidPiFromLam = selectorPion.statusTpcOrTof(trackPiFromLam);
        statusPidPiFromCasc = selectorPion.statusTpcOrTof(trackPiFromCasc);
        statusPidPiFromCharmBaryon = selectorPion.statusTpcOrTof(trackPiFromCharm);
      } else if (usePidTpcAndTof) {
        statusPidPrFromLam = selectorProton.statusTpcAndTof(trackPrFromLam);
        statusPidPiFromLam = selectorPion.statusTpcAndTof(trackPiFromLam);
        statusPidPiFromCasc = selectorPion.statusTpcAndTof(trackPiFromCasc);
        statusPidPiFromCharmBaryon = selectorPion.statusTpcAndTof(trackPiFromCharm);
      }

      // TODO: check PID logic, usually we require particles to not be TrackSelectorPID::Rejected
      const bool statusPidLambda = (statusPidPrFromLam != TrackSelectorPID::Rejected) && (statusPidPiFromLam != TrackSelectorPID::Rejected);
      if (statusPidLambda) {
        registry.fill(HIST("hSelStatus"), passStatusPidLambda);
      }
      const bool statusPidCascade = statusPidLambda && (statusPidPiFromCasc != TrackSelectorPID::Rejected);
      if (statusPidCascade) {
        registry.fill(HIST("hSelStatus"), passStatusPidCascade);
      }
      const bool statusPidCharmBaryon = statusPidCascade && (statusPidPiFromCharmBaryon != TrackSelectorPID::Rejected);
      if (statusPidCharmBaryon) {
        registry.fill(HIST("hSelStatus"), passStatusPidCharmBaryon);
      }

      if (!statusPidCharmBaryon) {
        hfSelToXiPi(selectionStatus);
        if (applyMl) {
          hfMlToXiPi(outputMlXic0ToXiPi);
        }
        continue;
      }
      SETBIT(selectionStatus, aod::SelectionStep::RecoPID);

      if (fillHistoCharmInvMass) {
        registry.fill(HIST("h2CharmHadPtInvMassSelStatus07"), ptCandXic0, invMassCharmBaryon);
      }

      // ML BDT selection if required
      if (applyMl && findBin(binsPtMl, ptCandXic0) != -1) {
        bool isSelectedMlXic0 = false;
        if constexpr (svReco == doDcaFitter) {
          auto inputFeaturesXic0 = hfMlResponseDca.getInputFeatures(candidate, trackPiFromLam, trackPrFromLam, trackPiFromCasc, trackPiFromCharm);
          isSelectedMlXic0 = hfMlResponseDca.isSelectedMl(inputFeaturesXic0, ptCandXic0, outputMlXic0ToXiPi);
        } else {
          auto inputFeaturesXic0 = hfMlResponseKf.getInputFeatures(candidate, trackPiFromLam, trackPrFromLam, trackPiFromCasc, trackPiFromCharm);
          isSelectedMlXic0 = hfMlResponseKf.isSelectedMl(inputFeaturesXic0, ptCandXic0, outputMlXic0ToXiPi);
        }

        if (isSelectedMlXic0) {
          SETBIT(selectionStatus, aod::SelectionStep::RecoMl);
          if (fillHistoCharmInvMass) {
            registry.fill(HIST("h2CharmHadPtInvMassSelStatus15"), ptCandXic0, invMassCharmBaryon);
          }
        }
      }

      hfSelToXiPi(selectionStatus);
      if (applyMl) {
        hfMlToXiPi(outputMlXic0ToXiPi);
      }

      // Fill QA histogram - After full selection
      if (fillHistoAfterSel) {
        fillQaHistograms(false, candidate, tracks, lfTracks);
      }

    } // end of candidate loop
  } // end run fuction

  ///////////////////////////////////
  ///    Process with DCAFitter    //
  ///////////////////////////////////
  void processSelectionDCAFitter(aod::HfCandCascBachQa const& candidates, TracksSel const& tracks, TracksSelLf const& lfTracks)
  {
    runSelection<doDcaFitter>(candidates, tracks, lfTracks);
  }
  PROCESS_SWITCH(HfCandidateSelectorToXiPiQa, processSelectionDCAFitter, "Xic0 candidate selection with DCAFitter output", true);

  ////////////////////////////////////
  ///    Process with KFParticle    //
  ////////////////////////////////////
  void processSelectionKFParticle(soa::Join<aod::HfCandCascBachQa, aod::HfCandCascBachKfQa> const& candidates, TracksSel const& tracks, TracksSelLf const& lfTracks)
  {
    runSelection<doKfParticle>(candidates, tracks, lfTracks);
  }
  PROCESS_SWITCH(HfCandidateSelectorToXiPiQa, processSelectionKFParticle, "Xic0 candidate selection with KFParticle output", false);

}; // end struct

WorkflowSpec defineDataProcessing(ConfigContext const& context)
{
  return WorkflowSpec{
    adaptAnalysisTask<HfCandidateSelectorToXiPiQa>(context)};
}
