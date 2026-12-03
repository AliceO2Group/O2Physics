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

/// \file phimassshiftstudy.cxx
/// \brief estimate kaon momentum shift from phi mass peak shift
///
///
///
/// \author Sourav Kundu <sourav.kundu@cern.ch>

#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/PIDResponseITS.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CommonConstants/PhysicsConstants.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>
#include <ReconstructionDataFormats/PID.h>

#include <Math/Vector4D.h> // IWYU pragma: keep
#include <Math/Vector4Dfwd.h>

#include <TAxis.h>
#include <TH1.h>
#include <TH2.h>
#include <TPDGCode.h>
#include <TProfile.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <numbers>
#include <set>
#include <stdexcept>
#include <vector>

using namespace o2;
using namespace o2::framework;

struct PhiMassShiftStudy {
  using CollisionsMC = soa::Join<aod::Collisions, aod::EvSels, aod::McCollisionLabels>;
  using TracksMC = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection, aod::pidTPCFullKa, aod::pidTOFFullKa, aod::McTrackLabels, aod::pidTOFbeta, aod::TrackSelectionExtension>;
  using Momentum = std::array<double, 3>;
  using KaonVector = ROOT::Math::PxPyPzMVector;

  struct MatchedKaon {
    Momentum rec;
    Momentum gen;
    int nTPCClusters;
  };

  struct MatchedPhiTracks {
    std::map<std::int64_t, MatchedKaon> positive;
    std::map<std::int64_t, MatchedKaon> negative;
  };

  using ParticleId = std::int64_t;
  using PhiDaughterIds = std::array<ParticleId, 2>;

  enum PhiDecayChannel : int {
    kPhiToKaons,
    kPhiWrongDaughterCount,
    kPhiWrongDaughters,
    kNPhiDecayChannels
  };

  enum DoublePhiDecayChannel : int {
    kDoublePhiToFourKaons,
    kDoublePhiWrongDaughterCount,
    kDoublePhiWrongDaughters,
    kDoublePhiWrongPhiDecay,
    kDoublePhiRepeatedKaon,
    kNDoublePhiDecayChannels
  };

  struct PhiDecay {
    PhiDecayChannel channel;
    PhiDaughterIds kaons;
    KaonVector p4;
  };

  struct GeneratedDoublePhi {
    std::array<PhiDaughterIds, 2> kaons;
    KaonVector p4;
  };

  struct ReconstructedKaon {
    KaonVector p4;
    int nTPCClusters;
  };

  enum Trial : int {
    kNominal = 0,
    kPxUp,
    kPxDown,
    kPyUp,
    kPyDown,
    kPzUp,
    kPzDown,
    kMatchedGen,
    kFirstFineTrial
  };

  static constexpr int kTrialsPerLevel = 6;
  Configurable<std::vector<double>> trialShifts{"trialShifts", {0.001, 0.0025, 0.005}, "Positive fractional momentum shifts in increasing order"};
  static constexpr double kTwoPi = 2. * std::numbers::pi;
  static constexpr int kInjectedDoublePhiPdg = 999999;

  struct : ConfigurableGroup {
    Configurable<bool> isSel8{"isSel8", true, "Require sel8"};
    Configurable<float> vertexZCut{"vertexZCut", 10.f, "Maximum absolute vertex z"};
    Configurable<bool> isGlobalTrack{"isGlobalTrack", true, "Require global tracks"};
    Configurable<bool> isPVContributor{"isPVContributor", true, "Require PV contributors"};
    Configurable<float> minKaonPt{"minKaonPt", 0.15f, "Minimum reconstructed kaon pT"};
    Configurable<float> maxKaonPt{"maxKaonPt", 100.f, "Maximum reconstructed kaon pT"};
    Configurable<float> trackEtaCut{"trackEtaCut", 0.8f, "Maximum absolute reconstructed kaon eta"};
    Configurable<float> cutDCAxy{"cutDCAxy", 0.1f, "Maximum absolute DCAxy"};
    Configurable<float> cutDCAz{"cutDCAz", 0.1f, "Maximum absolute DCAz"};
    Configurable<int> cfgITSclusters{"cfgITSclusters", 0, "Minimum number of ITS clusters"};
    Configurable<int> cfgTPCclusters{"cfgTPCclusters", 70, "Minimum number of TPC clusters"};
    Configurable<bool> isApplyITSPIDselection{"isApplyITSPIDselection", false, "Apply ITS kaon PID"};
    Configurable<int> PIDStrategy{"PIDStrategy", 2003, "Kaon PID strategy from phiphimcinjected"};
    Configurable<float> cutNsigmaTPC{"cutNsigmaTPC", 2.5f, "TPC kaon n-sigma cut"};
    Configurable<float> minPhiPt{"minPhiPt", 0.f, "Minimum nominal reconstructed phi pT"};
    Configurable<float> maxPhiPt{"maxPhiPt", 100.f, "Maximum nominal reconstructed phi pT"};
    Configurable<float> minPhiMass{"minPhiMass", 0.9f, "Lower nominal reconstructed phi mass cut"};
    Configurable<float> maxPhiMass{"maxPhiMass", 1.1f, "Upper nominal reconstructed phi mass cut"};
    Configurable<double> minPhiMassForDoublePhi{"minPhiMassForDoublePhi", 1.00, "Lower reconstructed KK mass in double-phi selection"};
    Configurable<double> maxPhiMassForDoublePhi{"maxPhiMassForDoublePhi", 1.04, "Upper reconstructed KK mass in double-phi selection"};
    Configurable<float> minDoublePhiMass{"minDoublePhiMass", 2.2f, "Minimum generated and reconstructed 4K mass"};
    Configurable<float> maxDoublePhiMass{"maxDoublePhiMass", 3.4f, "Maximum generated and reconstructed 4K mass"};
    Configurable<float> minDoublePhiPtRec{"minDoublePhiPtRec", 0.f, "Minimum reconstructed 4K pT (GeV/c)"};
    Configurable<float> maxDoublePhiPtRec{"maxDoublePhiPtRec", 50.f, "Maximum reconstructed 4K pT (GeV/c)"};
  } config;

  ConfigurableAxis phiMassAxis{"phiMassAxis", {500, 0.98, 1.105}, "KK mass (GeV/c^2)"};
  ConfigurableAxis phiPtAxis{"phiPtAxis", {VARIABLE_WIDTH, 0., 0.6, 1., 1.5, 2., 3., 4., 6., 9., 13., 20., 30., 50., 100.}, "Nominal reconstructed phi pT (GeV/c)"};
  ConfigurableAxis phiEtaAxis{"phiEtaAxis", {8, -0.8, 0.8}, "Nominal reconstructed phi eta"};
  ConfigurableAxis phiAzimuthAxis{"phiAzimuthAxis", {8, 0., kTwoPi}, "Nominal reconstructed phi azimuth (rad)"};
  ConfigurableAxis phiAsymmetryAxis{"phiAsymmetryAxis", {6, -1., 1.}, "Signed daughter pT asymmetry"};
  Configurable<float> chargeEvenStep{"chargeEvenStep", 0.0025f, "Even fractional scale trial"};
  Configurable<float> chargeOddStep{"chargeOddStep", 0.0005f, "Odd scale trial in inverse GeV"};
  Configurable<bool> fillLegacyChargeTrials{"fillLegacyChargeTrials", false, "Fill previous charge variation trials"};
  ConfigurableAxis phiOpeningAxis{"phiOpeningAxis", {VARIABLE_WIDTH, 0., 0.01, 0.02, 0.035, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.45, 0.65, 0.9, 1.3, 2., 3.141593}, "Reconstructed KK opening angle (rad)"};
  ConfigurableAxis phiMomentumAsymmetryAxis{"phiMomentumAsymmetryAxis", {20, -1., 1.}, "Signed total momentum asymmetry"};
  ConfigurableAxis toyDaughterPtAxis{"toyDaughterPtAxis", {VARIABLE_WIDTH, 0., 0.15, 0.25, 0.4, 0.6, 0.8, 1., 1.25, 1.5, 2., 2.5, 3., 4., 5., 6., 8., 10., 13., 16., 20., 30., 50., 100., 200.}, "Daughter pT"};
  ConfigurableAxis toyDaughterEtaAxis{"toyDaughterEtaAxis", {80, -0.8, 0.8}, "Daughter eta"};
  ConfigurableAxis toyDeltaPhiAxis{"toyDeltaPhiAxis", {VARIABLE_WIDTH, -3.141593, -1., -0.5, -0.25, -0.15, -0.1, -0.06, -0.04, -0.02, -0.01, -0.005, 0., 0.005, 0.01, 0.02, 0.04, 0.06, 0.1, 0.15, 0.25, 0.5, 1., 3.141593}, "Signed daughter delta phi"};
  ConfigurableAxis toyPairPhiAxis{"toyPairPhiAxis", {18, 0., kTwoPi}, "Positive daughter azimuth"};
  ConfigurableAxis residualAxis{"residualAxis", {2000, -2., 2.}, "Generated minus reconstructed kaon momentum (GeV/c)"};
  ConfigurableAxis kaonMomentumAxis{"kaonMomentumAxis", {500, -50., 50.}, "Reconstructed kaon momentum (GeV/c)"};
  ConfigurableAxis doublePhiPtAxis{"doublePhiPtAxis", {VARIABLE_WIDTH, 0., 1., 2., 3., 4., 5., 6., 7., 8., 9., 10., 12., 15., 20., 25., 30., 40., 50.}, "Double-phi pT (GeV/c)"};
  ConfigurableAxis massResidualAxis{"massResidualAxis", {400, -0.2, 0.2}, "Reconstructed minus generated 4K mass (GeV/c^2)"};
  ConfigurableAxis ptResidualAxis{"ptResidualAxis", {400, -1., 1.}, "Relative reconstructed minus generated 4K pT"};

  HistogramRegistry registry{"registry", {}, OutputObjHandlingPolicy::AnalysisObject};
  Preslice<TracksMC> tracksPerCollision = aod::track::collisionId;
  aod::ITSResponse itsResponse;

  void init(InitContext const&)
  {
    if (doprocessPhiMassShift) {
      initPhiMassShiftHistograms();
    }
    if (doprocessDoublePhiEfficiency) {
      initDoublePhiHistograms();
      initDecayQaHistograms();
    }
  }

  ConfigurableAxis closurePtAxis{"closurePtAxis", {VARIABLE_WIDTH, 0., 0.15, 0.3, 0.5, 0.75, 1., 1.5, 2., 3., 4., 5., 7., 10., 15., 20., 30., 50., 100., 200.}, "Reconstructed daughter pT"};

  void initPhiMassShiftHistograms()
  {
    const AxisSpec calibMass{480, 0.98, 1.10};
    const AxisSpec calibPt{100, 0., 100.};
    const AxisSpec calibY{40, -1., 1.};
    const AxisSpec calibP{2000, -100., 100.};
    const AxisSpec calibFineP{200000, -100., 100.};
    const AxisSpec calibEta{16, -0.8, 0.8};
    const AxisSpec calibResidual{2000, -2., 2.};
    const AxisSpec calibCharge{2, -1.5, 1.5};
    registry.add("Calibration/hPhiPx", "Phi calibration", HistType::kTHnSparseF, {calibMass, calibPt, calibY, calibP, calibP});
    registry.add("Calibration/hPhiPy", "Phi calibration", HistType::kTHnSparseF, {calibMass, calibPt, calibY, calibP, calibP});
    registry.add("Calibration/hPhiPz", "Phi calibration", HistType::kTHnSparseF, {calibMass, calibPt, calibY, calibP, calibP});
    registry.add("Calibration/hPhiRapidity", "Phi calibration", HistType::kTHnSparseF, {calibMass, calibPt, calibY, calibY, calibY});
    registry.add("Calibration/hKaonPairMomentum", "Pair momentum", HistType::kTHnSparseF, {calibFineP, calibFineP, calibFineP, calibFineP, calibFineP, calibFineP});
    registry.add("Calibration/hKaonPairMomentumGen", "Generated pair momentum", kTHnSparseF, {calibFineP, calibFineP, calibFineP, calibFineP, calibFineP, calibFineP});
    registry.add("Calibration/hPhiGen", "Generated phi", kTHnSparseF, {calibMass, calibPt, calibY});
    registry.add("Calibration/hKaonPxResponse", "Kaon response", kTHnSparseF, {calibP, calibResidual, calibPt, calibEta, calibCharge});
    registry.add("Calibration/hKaonPyResponse", "Kaon response", kTHnSparseF, {calibP, calibResidual, calibPt, calibEta, calibCharge});
    registry.add("Calibration/hKaonPzResponse", "Kaon response", kTHnSparseF, {calibP, calibResidual, calibPt, calibEta, calibCharge});
    registry.add("Calibration/hPhiMassResponse", "Phi response", kTHnSparseF, {calibMass, calibMass, calibPt, calibPt, calibY, calibY});
    const AxisSpec quantity{12, -0.5, 11.5};
    const AxisSpec split{2, -0.5, 1.5};
    registry.add("Closure/Mass3D", "Mass in reconstructed daughter bins", kTHnSparseF, {phiMassAxis, closurePtAxis, closurePtAxis, phiOpeningAxis, split, {2, -0.5, 1.5}});
    registry.add("Closure/Response", "Exact pair response sums", kTHnSparseD, {closurePtAxis, closurePtAxis, phiOpeningAxis, split, quantity});
    registry.add("Closure/Kaon", "Validation sums", kTHnSparseD, {{4, -0.5, 3.5}, {100, -10., 10.}, quantity});
    const AxisSpec referenceAxis{2, -0.5, 1.5, "0 reconstructed, 1 matched generated"};
    registry.add("PhiSensitivity/hMassVsPt", "Mass vs reconstructed parent pT", kTHnSparseF, {phiMassAxis, phiPtAxis, referenceAxis});
    registry.add("PhiSensitivity/hMassVsEta", "Mass vs reconstructed parent eta", kTHnSparseF, {phiMassAxis, phiEtaAxis, referenceAxis});
    registry.add("PhiSensitivity/hMassVsOpening", "Mass vs reconstructed opening angle", kTHnSparseF, {phiMassAxis, phiOpeningAxis, referenceAxis});
    registry.add("PhiSensitivity/hMassVsAsymmetry", "Mass vs reconstructed momentum asymmetry", kTHnSparseF, {phiMassAxis, phiMomentumAsymmetryAxis, referenceAxis});
    registry.add("PhiSensitivity/hMassJoint", "Mass and reconstructed pair observables", kTHnSparseF, {phiMassAxis, phiPtAxis, phiEtaAxis, phiOpeningAxis, phiMomentumAsymmetryAxis, referenceAxis});
    registry.add("PhiSensitivity/hToyKinematics", "Reconstructed pair kinematics; mass, pT+, eta+, pT-, eta-, delta phi, phi+", kTHnSparseF, {phiMassAxis, toyDaughterPtAxis, toyDaughterEtaAxis, toyDaughterPtAxis, toyDaughterEtaAxis, toyDeltaPhiAxis, toyPairPhiAxis});
    if (fillLegacyChargeTrials.value) {
      if (!(chargeEvenStep.value > 0 && chargeOddStep.value > 0)) {
        throw std::runtime_error("Charge trial steps must be positive");
      }
      const AxisSpec trialAxis{10, -0.5, 9.5, "Trial ID"};
      registry.add("hSparsePhiChargeTrials", "Charge trials", kTHnSparseF, {phiMassAxis, phiPtAxis, phiEtaAxis, phiAzimuthAxis, phiAsymmetryAxis, trialAxis});
      registry.add("hChargeTrialSteps", "Trial steps", kTProfile, {{2, -0.5, 1.5}});
    }
    registry.add("hShift/h2D_dpx_vs_px_KaonFromPhi", "Matched daughters;p_{x}^{gen}-p_{x}^{rec} (GeV/#it{c});p_{x}^{rec} (GeV/#it{c})", kTH2F, {residualAxis, kaonMomentumAxis});
    registry.add("hShift/h2D_dpy_vs_py_KaonFromPhi", "Matched daughters;p_{y}^{gen}-p_{y}^{rec} (GeV/#it{c});p_{y}^{rec} (GeV/#it{c})", kTH2F, {residualAxis, kaonMomentumAxis});
    registry.add("hShift/h2D_dpz_vs_pz_KaonFromPhi", "Matched daughters;p_{z}^{gen}-p_{z}^{rec} (GeV/#it{c});p_{z}^{rec} (GeV/#it{c})", kTH2F, {residualAxis, kaonMomentumAxis});
    registry.add("hShift/Plus_x", "Residual vs reconstructed momentum", kTH2F, {residualAxis, kaonMomentumAxis});
    registry.add("hShift/Plus_x_basis", "Mean p_i pT vs p_i", kTProfile, {kaonMomentumAxis});
    registry.add("hShift/Plus_y", "Residual vs reconstructed momentum", kTH2F, {residualAxis, kaonMomentumAxis});
    registry.add("hShift/Plus_y_basis", "Mean p_i pT vs p_i", kTProfile, {kaonMomentumAxis});
    registry.add("hShift/Plus_z", "Residual vs reconstructed momentum", kTH2F, {residualAxis, kaonMomentumAxis});
    registry.add("hShift/Plus_z_basis", "Mean p_i pT vs p_i", kTProfile, {kaonMomentumAxis});
    registry.add("hShift/Minus_x", "Residual vs reconstructed momentum", kTH2F, {residualAxis, kaonMomentumAxis});
    registry.add("hShift/Minus_x_basis", "Mean p_i pT vs p_i", kTProfile, {kaonMomentumAxis});
    registry.add("hShift/Minus_y", "Residual vs reconstructed momentum", kTH2F, {residualAxis, kaonMomentumAxis});
    registry.add("hShift/Minus_y_basis", "Mean p_i pT vs p_i", kTProfile, {kaonMomentumAxis});
    registry.add("hShift/Minus_z", "Residual vs reconstructed momentum", kTH2F, {residualAxis, kaonMomentumAxis});
    registry.add("hShift/Minus_z_basis", "Mean p_i pT vs p_i", kTProfile, {kaonMomentumAxis});
  }

  void initDoublePhiHistograms()
  {
    const auto events = registry.add<TH1>("DoublePhi/hEventCounts", "Double-phi efficiency event counts;Selection;Events", kTH1D, {{3, 0.5, 3.5}});
    events->GetXaxis()->SetBinLabel(1, "One selected linked vertex");
    events->GetXaxis()->SetBinLabel(2, "At least one generated X in denominator");
    events->GetXaxis()->SetBinLabel(3, "At least one reconstructed X in numerator");
    registry.add("DoublePhi/hGenPt", "Generated injected #phi#phi #rightarrow 4K with one linked vertex passing event selection;#it{p}_{T}^{gen} (GeV/#it{c});Candidates", kTH1D, {doublePhiPtAxis});
    registry.add("DoublePhi/hRecMatchedPtGen", "Selected matched injected #phi#phi;#it{p}_{T}^{gen} (GeV/#it{c});Candidates", kTH1D, {doublePhiPtAxis});
    registry.add("DoublePhi/hPtResponse", "Selected matched injected #phi#phi;#it{p}_{T}^{gen} (GeV/#it{c});#it{p}_{T}^{rec} (GeV/#it{c})", kTH2F, {doublePhiPtAxis, doublePhiPtAxis});
    registry.add("DoublePhi/hMassResidualVsPtGen", "4K mass residual;#it{p}_{T}^{gen} (GeV/#it{c});#it{m}_{4K}^{rec} - #it{m}_{4K}^{gen} (GeV/#it{c}^{2})", kTH2F, {doublePhiPtAxis, massResidualAxis});
    registry.add("DoublePhi/hPtRelResidualVsPtGen", "4K relative pT residual;#it{p}_{T}^{gen} (GeV/#it{c});(#it{p}_{T}^{rec} - #it{p}_{T}^{gen})/#it{p}_{T}^{gen}", kTH2F, {doublePhiPtAxis, ptResidualAxis});
    registry.add<TProfile>("DoublePhi/pMassResidualVsPtGen", "4K mass bias and spread;#it{p}_{T}^{gen} (GeV/#it{c});#it{m}_{4K}^{rec} - #it{m}_{4K}^{gen} (GeV/#it{c}^{2})", kTProfile, {doublePhiPtAxis})->SetErrorOption("s");
    registry.add<TProfile>("DoublePhi/pPtRelResidualVsPtGen", "4K relative pT bias and spread;#it{p}_{T}^{gen} (GeV/#it{c});(#it{p}_{T}^{rec} - #it{p}_{T}^{gen})/#it{p}_{T}^{gen}", kTProfile, {doublePhiPtAxis})->SetErrorOption("s");
  }

  void initDecayQaHistograms()
  {
    constexpr int nPhiChannels = kNPhiDecayChannels;
    constexpr int nDoublePhiChannels = kNDoublePhiDecayChannels;
    const AxisSpec phiChannel{nPhiChannels, -0.5, nPhiChannels - 0.5, "Truth decay channel"};
    const AxisSpec doublePhiChannel{nDoublePhiChannels, -0.5, nDoublePhiChannels - 0.5, "Truth decay channel"};
    const AxisSpec phiOrigin{2, -0.5, 1.5, "Origin"};
    const AxisSpec matchedPerPhi{3, -0.5, 2.5, "Matched kaons"};
    const AxisSpec matchedPerDoublePhi{5, -0.5, 4.5, "Matched kaons"};

    const auto genPhi = registry.add<TH2>("DecayQA/Gen/hPhiDecayChannel", "Generated #phi decays", kTH2D, {phiChannel, phiOrigin});
    const auto recPhi = registry.add<TH2>("DecayQA/Rec/hPhiDecayChannel", "#phi truth decays with at least one reconstructed daughter", kTH2D, {phiChannel, phiOrigin});
    const auto recPhiKaons = registry.add<TH2>("DecayQA/Rec/hMatchedKaonsPerPhi", "Selected matched kaons per true #phi #rightarrow K^{+}K^{-}", kTH2D, {matchedPerPhi, phiOrigin});
    const auto genDoublePhi = registry.add<TH1>("DecayQA/Gen/hDoublePhiDecayChannel", "Generated injected X decays", kTH1D, {doublePhiChannel});
    const auto recDoublePhi = registry.add<TH1>("DecayQA/Rec/hDoublePhiDecayChannel", "Injected X truth decays with at least one reconstructed daughter or granddaughter", kTH1D, {doublePhiChannel});
    registry.add("DecayQA/Rec/hMatchedPhisVsKaons", "Selected matched daughters per true X #rightarrow #phi#phi #rightarrow 4K;#phi with both kaons matched;Matched kaons", kTH2D, {matchedPerPhi, matchedPerDoublePhi});

    for (const auto& hist : {genPhi, recPhi, recPhiKaons}) {
      hist->GetYaxis()->SetBinLabel(1, "Other #phi");
      hist->GetYaxis()->SetBinLabel(2, "Direct daughter of injected X");
    }
    for (const auto& hist : {genPhi, recPhi}) {
      hist->GetXaxis()->SetBinLabel(kPhiToKaons + 1, "K^{+}K^{-}");
      hist->GetXaxis()->SetBinLabel(kPhiWrongDaughterCount + 1, "Daughter count #neq 2");
      hist->GetXaxis()->SetBinLabel(kPhiWrongDaughters + 1, "Two daughters, different channel");
    }
    for (const auto& hist : {genDoublePhi, recDoublePhi}) {
      hist->GetXaxis()->SetBinLabel(kDoublePhiToFourKaons + 1, "#phi#phi #rightarrow 4K");
      hist->GetXaxis()->SetBinLabel(kDoublePhiWrongDaughterCount + 1, "Daughter count #neq 2");
      hist->GetXaxis()->SetBinLabel(kDoublePhiWrongDaughters + 1, "Two daughters, different channel");
      hist->GetXaxis()->SetBinLabel(kDoublePhiWrongPhiDecay + 1, "#phi#phi with other #phi decay");
      hist->GetXaxis()->SetBinLabel(kDoublePhiRepeatedKaon + 1, "Repeated kaon label");
    }
  }

  template <typename T>
  bool selectionEvent(const T& collision)
  {
    if (config.isSel8 && !collision.sel8()) {
      return false;
    }
    if (std::abs(collision.posZ()) > config.vertexZCut) {
      return false;
    }
    return true;
  }

  bool selectionPID(float nsigmaTPC, float nsigmaTOF, bool hasTOF, int pidStrategy, float ptcand) const
  {

    if (pidStrategy == 2003) {
      constexpr float radius2Max = 2.5f * 2.5f;

      if (!hasTOF) {
        // TPC-only branch
        if (ptcand < 0.5f) {
          return std::abs(nsigmaTPC) < config.cutNsigmaTPC.value;
        } else {
          return nsigmaTPC > -2.0f && nsigmaTPC < config.cutNsigmaTPC.value;
        }

      } else {
        // TPC+TOF branch
        const float radius2 =
          nsigmaTPC * nsigmaTPC +
          nsigmaTOF * nsigmaTOF;

        if (radius2 >= radius2Max) {
          return false;
        }

        // Circle only below 2 GeV/c
        if (ptcand < 2.0f) {
          return true;
        }

        float slope = 0.0f;
        float intercept = 0.0f;

        if (ptcand < 2.5f) {
          slope = 1.29f;
          intercept = 3.34f;
        } else if (ptcand < 3.0f) {
          slope = 0.94f;
          intercept = 2.45f;
        } else if (ptcand < 4.0f) {
          slope = 0.62f;
          intercept = 1.55f;
        } else if (ptcand < 5.0f) {
          slope = 0.32f;
          intercept = 1.45f;
        } else if (ptcand < 7.0f) {
          slope = 0.22f;
          intercept = 1.35f;
        } else {
          slope = 0.10f;
          intercept = 1.25f;
        }

        return nsigmaTPC <
               slope * nsigmaTOF + intercept;
      }
    }

    return false;
  }

  template <typename T>
  bool selectionTrack(const T& candidate)
  {
    if (config.isGlobalTrack && !candidate.isGlobalTrack()) {
      return false;
    }
    if (config.isPVContributor && !candidate.isPVContributor()) {
      return false;
    }
    if (candidate.pt() < config.minKaonPt || candidate.pt() > config.maxKaonPt) {
      return false;
    }
    if (std::abs(candidate.eta()) > config.trackEtaCut) {
      return false;
    }
    if (std::abs(candidate.dcaXY()) > config.cutDCAxy || std::abs(candidate.dcaZ()) > config.cutDCAz) {
      return false;
    }
    if (candidate.tpcNClsFound() < config.cfgTPCclusters) {
      return false;
    }
    if (candidate.itsNCls() < config.cfgITSclusters) {
      return false;
    }
    if (config.isApplyITSPIDselection) {
      const auto nSigmaITS = itsResponse.nSigmaITS<o2::track::PID::Kaon>(candidate);
      return nSigmaITS > -3.0 && nSigmaITS < 3.0;
    }

    return true;
  }

  static KaonVector kaonVector(const Momentum& momentum)
  {
    return KaonVector{momentum[0], momentum[1], momentum[2], o2::constants::physics::MassKPlus};
  }

  bool passesPhiKinematics(const KaonVector& phi) const
  {
    return phi.M() >= config.minPhiMass.value && phi.M() <= config.maxPhiMass.value && phi.Pt() >= config.minPhiPt.value && phi.Pt() <= config.maxPhiPt.value;
  }

  bool passesDoublePhiFiducialCuts(const KaonVector& candidate) const
  {
    return std::abs(candidate.Rapidity()) < 0.5 && candidate.M() >= config.minDoublePhiMass.value && candidate.M() <= config.maxDoublePhiMass.value;
  }

  template <typename Track>
  bool selectionKaon(const Track& track, ParticleId mcCollisionId)
  {
    if (!track.has_mcParticle() || track.sign() == 0) {
      return false;
    }
    const auto mcKaon = track.mcParticle();
    return mcKaon.mcCollisionId() == mcCollisionId && mcKaon.pdgCode() == track.sign() * PDG_t::kKPlus && selectionTrack(track) && selectionPID(track.tpcNSigmaKa(), track.tofNSigmaKa(), track.hasTOF(), config.PIDStrategy, track.pt());
  }

  static double variedMass(Momentum positive, Momentum negative, std::size_t axis, double scale)
  {
    positive[axis] *= scale;
    negative[axis] *= scale;
    // The kaon mass stays fixed; both energies follow from the varied three-momenta.
    return (kaonVector(positive) + kaonVector(negative)).M();
  }

  void fillKaonResiduals(const MatchedKaon& kaon)
  {
    registry.fill(HIST("hShift/h2D_dpx_vs_px_KaonFromPhi"), kaon.gen[0] - kaon.rec[0], kaon.rec[0]);
    registry.fill(HIST("hShift/h2D_dpy_vs_py_KaonFromPhi"), kaon.gen[1] - kaon.rec[1], kaon.rec[1]);
    registry.fill(HIST("hShift/h2D_dpz_vs_pz_KaonFromPhi"), kaon.gen[2] - kaon.rec[2], kaon.rec[2]);
  }

  void fillMatchedPhi(const MatchedKaon& positive, const MatchedKaon& negative, int split)
  {
    const auto phiRec = kaonVector(positive.rec) + kaonVector(negative.rec);
    const double mass = phiRec.M();
    const double pt = phiRec.Pt();
    if (pt <= 0. || !passesPhiKinematics(phiRec)) {
      return;
    }

    const auto kpCalib = kaonVector(positive.rec);
    const auto kmCalib = kaonVector(negative.rec);
    const auto genCalib = kaonVector(positive.gen) + kaonVector(negative.gen);
    if (mass >= 0.98 && mass < 1.10 && std::abs(phiRec.Rapidity()) < 1.) {
      registry.fill(HIST("Calibration/hPhiPx"), phiRec.M(), phiRec.Pt(), phiRec.Rapidity(), kpCalib.Px(), kmCalib.Px());
      registry.fill(HIST("Calibration/hPhiPy"), phiRec.M(), phiRec.Pt(), phiRec.Rapidity(), kpCalib.Py(), kmCalib.Py());
      registry.fill(HIST("Calibration/hPhiPz"), phiRec.M(), phiRec.Pt(), phiRec.Rapidity(), kpCalib.Pz(), kmCalib.Pz());
      registry.fill(HIST("Calibration/hPhiRapidity"), phiRec.M(), phiRec.Pt(), phiRec.Rapidity(), kpCalib.Rapidity(), kmCalib.Rapidity());
      registry.fill(HIST("Calibration/hKaonPairMomentum"), kpCalib.Px(), kpCalib.Py(), kpCalib.Pz(), kmCalib.Px(), kmCalib.Py(), kmCalib.Pz());
      registry.fill(HIST("Calibration/hPhiMassResponse"), genCalib.M(), mass, genCalib.Pt(), pt, genCalib.Rapidity(), phiRec.Rapidity());
      registry.fill(HIST("Calibration/hKaonPxResponse"), positive.rec[0], positive.gen[0] - positive.rec[0], kpCalib.Pt(), kpCalib.Eta(), 1.);
      registry.fill(HIST("Calibration/hKaonPxResponse"), negative.rec[0], negative.gen[0] - negative.rec[0], kmCalib.Pt(), kmCalib.Eta(), -1.);
      registry.fill(HIST("Calibration/hKaonPyResponse"), positive.rec[1], positive.gen[1] - positive.rec[1], kpCalib.Pt(), kpCalib.Eta(), 1.);
      registry.fill(HIST("Calibration/hKaonPyResponse"), negative.rec[1], negative.gen[1] - negative.rec[1], kmCalib.Pt(), kmCalib.Eta(), -1.);
      registry.fill(HIST("Calibration/hKaonPzResponse"), positive.rec[2], positive.gen[2] - positive.rec[2], kpCalib.Pt(), kpCalib.Eta(), 1.);
      registry.fill(HIST("Calibration/hKaonPzResponse"), negative.rec[2], negative.gen[2] - negative.rec[2], kmCalib.Pt(), kmCalib.Eta(), -1.);
    }

    const double eta = phiRec.Eta();
    const double phi = phiRec.Phi();
    const double wrappedPhi = phi < 0. ? phi + kTwoPi : phi;
    const double azimuth = wrappedPhi < kTwoPi ? wrappedPhi : 0.;
    const double pp = std::hypot(positive.rec[0], positive.rec[1]);
    const double pm = std::hypot(negative.rec[0], negative.rec[1]);
    if (pp + pm <= 0.) {
      return;
    }
    const double asym = (pp - pm) / (pp + pm);
    const double pPlus = std::hypot(pp, positive.rec[2]);
    const double pMinus = std::hypot(pm, negative.rec[2]);
    if (pPlus <= 0. || pMinus <= 0. || pp <= 0. || pm <= 0.) {
      return;
    }
    const double dot = positive.rec[0] * negative.rec[0] + positive.rec[1] * negative.rec[1] + positive.rec[2] * negative.rec[2];
    const double opening = std::acos(std::clamp(dot / (pPlus * pMinus), -1., 1.));
    const double momentumAsym = (pPlus - pMinus) / (pPlus + pMinus);
    const double genMass = (kaonVector(positive.gen) + kaonVector(negative.gen)).M();
    // Use exact reconstructed vectors for the response; no bin-centre toy.
    // Paired mass differences and response sums use the same stored mass range.
    if (mass >= 0.98 && mass < 1.105 && genMass >= 0.98 && genMass < 1.105) {
      registry.fill(HIST("Closure/Mass3D"), mass, pp, pm, opening, split, 0.);
      registry.fill(HIST("Closure/Mass3D"), genMass, pp, pm, opening, split, 1.);
      auto add = [&](int q, double w) {
        registry.fill(HIST("Closure/Response"), pp, pm, opening, split, q, w);
      };
      const double dm = genMass - mass;
      add(0, 1.);
      add(1, dm);
      add(2, dm * dm);
      // T/L each: constant, pT/10, charge-odd pT/10, eta squared.
      auto basis = [](const Momentum& p, int charge, int j) {
        const double pt = std::hypot(p[0], p[1]);
        const double eta = std::asinh(p[2] / pt);
        switch (j % 4) {
          case 0:
            return 1.;
          case 1:
            return pt / 10.;
          case 2:
            return charge * pt / 10.;
          default:
            return eta * eta;
        }
      };
      constexpr double step = 1.e-4;
      for (int j = 0; j < 8; ++j) {
        auto a = positive.rec, b = negative.rec, c = a, d = b;
        for (int k = 0; k < 3; ++k) {
          if ((j < 4) != (k < 2)) {
            continue;
          }
          a[k] *= 1. + step * basis(positive.rec, 1, j);
          b[k] *= 1. + step * basis(negative.rec, -1, j);
          c[k] *= 1. - step * basis(positive.rec, 1, j);
          d[k] *= 1. - step * basis(negative.rec, -1, j);
        }
        add(3 + j, ((kaonVector(a) + kaonVector(b)).M() - (kaonVector(c) + kaonVector(d)).M()) / (2. * step));
      }
      if (split == 1) {
        auto validate = [&](const MatchedKaon& k, int charge) {
          for (int i = 0; i < 4; ++i) {
            const double r = i < 3 ? k.rec[i] : std::hypot(k.rec[0], k.rec[1]);
            const double g = i < 3 ? k.gen[i] : std::hypot(k.gen[0], k.gen[1]);
            if (r < -10. || r >= 10.) {
              continue;
            }
            auto fill = [&](int q, double w) { registry.fill(HIST("Closure/Kaon"), i, r, q, w); };
            fill(0, 1.);
            fill(1, g - r);
            fill(2, (g - r) * (g - r));
            for (int j = 0; j < 8; ++j) {
              if ((j < 4) == (i != 2)) {
                fill(3 + j, r * basis(k.rec, charge, j));
              }
            }
          }
        };
        validate(positive, 1);
        validate(negative, -1);
      }
    }
    // Both reference spectra use identical reconstructed bin coordinates and candidate selection.
    for (int ref = 0; ref < 2; ++ref) {
      const double m = ref == 0 ? mass : genMass;
      registry.fill(HIST("PhiSensitivity/hMassVsPt"), m, pt, ref);
      registry.fill(HIST("PhiSensitivity/hMassVsEta"), m, eta, ref);
      registry.fill(HIST("PhiSensitivity/hMassVsOpening"), m, opening, ref);
      registry.fill(HIST("PhiSensitivity/hMassVsAsymmetry"), m, momentumAsym, ref);
      registry.fill(HIST("PhiSensitivity/hMassJoint"), m, pt, eta, opening, momentumAsym, ref);
    }
    const double phiPlus = std::atan2(positive.rec[1], positive.rec[0]);
    const double phiMinus = std::atan2(negative.rec[1], negative.rec[0]);
    const double deltaPhi = std::remainder(phiMinus - phiPlus, kTwoPi);
    registry.fill(HIST("PhiSensitivity/hToyKinematics"), mass, pp, std::asinh(positive.rec[2] / pp), pm, std::asinh(negative.rec[2] / pm), deltaPhi, phiPlus < 0. ? phiPlus + kTwoPi : phiPlus);
    if (fillLegacyChargeTrials.value) {
      const auto fillTrial = [&](double trialMass, int trial) {
        registry.fill(HIST("hSparsePhiChargeTrials"), trialMass, pt, eta, azimuth, asym, trial);
      };
      registry.fill(HIST("hChargeTrialSteps"), 0., chargeEvenStep.value);
      registry.fill(HIST("hChargeTrialSteps"), 1., chargeOddStep.value);
      fillTrial(mass, 0);
      for (int mode = 0; mode < 4; ++mode) {
        for (int sign : {1, -1}) {
          auto kp = positive.rec;
          auto km = negative.rec;
          const bool odd = mode >= 2;
          const double step = sign * (odd ? chargeOddStep.value : chargeEvenStep.value);
          for (int i = 0; i < 3; ++i) {
            if ((mode % 2 == 0 && i == 2) || (mode % 2 == 1 && i != 2)) {
              continue;
            }
            kp[i] *= 1. + step * (odd ? pp : 1.);
            km[i] *= 1. + step * (odd ? -pm : 1.);
          }
          fillTrial((kaonVector(kp) + kaonVector(km)).M(), 1 + 2 * mode + (sign < 0));
        }
      }
      fillTrial((kaonVector(positive.gen) + kaonVector(negative.gen)).M(), 9);
    }
    registry.fill(HIST("hShift/Plus_x"), positive.gen[0] - positive.rec[0], positive.rec[0]);
    registry.fill(HIST("hShift/Plus_x_basis"), positive.rec[0], positive.rec[0] * pp);
    registry.fill(HIST("hShift/Plus_y"), positive.gen[1] - positive.rec[1], positive.rec[1]);
    registry.fill(HIST("hShift/Plus_y_basis"), positive.rec[1], positive.rec[1] * pp);
    registry.fill(HIST("hShift/Plus_z"), positive.gen[2] - positive.rec[2], positive.rec[2]);
    registry.fill(HIST("hShift/Plus_z_basis"), positive.rec[2], positive.rec[2] * pp);
    registry.fill(HIST("hShift/Minus_x"), negative.gen[0] - negative.rec[0], negative.rec[0]);
    registry.fill(HIST("hShift/Minus_x_basis"), negative.rec[0], negative.rec[0] * pm);
    registry.fill(HIST("hShift/Minus_y"), negative.gen[1] - negative.rec[1], negative.rec[1]);
    registry.fill(HIST("hShift/Minus_y_basis"), negative.rec[1], negative.rec[1] * pm);
    registry.fill(HIST("hShift/Minus_z"), negative.gen[2] - negative.rec[2], negative.rec[2]);
    registry.fill(HIST("hShift/Minus_z_basis"), negative.rec[2], negative.rec[2] * pm);
    fillKaonResiduals(positive);
    fillKaonResiduals(negative);
  }

  void processPhiMassShift(aod::McCollisions::iterator const& mcCollision, aod::McParticles const& mcParticles, soa::SmallGroups<CollisionsMC> const& collisions, TracksMC const& tracks)
  {
    if (collisions.size() != 1) {
      return;
    }
    const auto collision = collisions.begin();
    if (!collision.has_mcCollision() || collision.mcCollisionId() != mcCollision.globalIndex() || !selectionEvent(collision)) {
      return;
    }

    // Generated reference before reconstructed-track selection.
    for (const auto& particle : mcParticles) {
      if (particle.pdgCode() != o2::constants::physics::kPhi || inspectPhiDecay(particle).channel != kPhiToKaons) {
        continue;
      }
      Momentum kp{}, km{};
      for (const auto& daughter : particle.daughters_as<aod::McParticles>()) {
        auto& momentum = daughter.pdgCode() > 0 ? kp : km;
        momentum = {daughter.px(), daughter.py(), daughter.pz()};
      }
      const auto parent = kaonVector(kp) + kaonVector(km);
      registry.fill(HIST("Calibration/hKaonPairMomentumGen"), kp[0], kp[1], kp[2], km[0], km[1], km[2]);
      registry.fill(HIST("Calibration/hPhiGen"), parent.M(), parent.Pt(), parent.Rapidity());
    }

    // Keep one reconstruction per true daughter, selected by track quality.
    std::map<ParticleId, MatchedPhiTracks> tracksByMother;
    const auto selectedTracks = tracks.sliceBy(tracksPerCollision, collision.globalIndex());
    for (const auto& track : selectedTracks) {
      if (!selectionKaon(track, mcCollision.globalIndex())) {
        continue;
      }
      const auto mcKaon = track.mcParticle();
      const MatchedKaon kaon{{track.px(), track.py(), track.pz()}, {mcKaon.px(), mcKaon.py(), mcKaon.pz()}, static_cast<int>(track.tpcNClsFound())};
      for (const auto& mother : mcKaon.mothers_as<aod::McParticles>()) {
        if (mother.pdgCode() != o2::constants::physics::kPhi) {
          continue;
        }
        const auto decay = inspectPhiDecay(mother);
        if (decay.channel != kPhiToKaons) {
          continue;
        }
        auto& daughters = tracksByMother[mother.globalIndex()];
        auto& selected = track.sign() > 0 ? daughters.positive : daughters.negative;
        const auto [match, inserted] = selected.try_emplace(mcKaon.globalIndex(), kaon);
        if (!inserted && kaon.nTPCClusters > match->second.nTPCClusters) {
          match->second = kaon;
        }
      }
    }

    for (const auto& entry : tracksByMother) {
      const auto& daughters = entry.second;
      if (daughters.positive.size() != 1 || daughters.negative.size() != 1) {
        continue;
      }
      fillMatchedPhi(daughters.positive.begin()->second, daughters.negative.begin()->second, mcCollision.globalIndex() % 2);
    }
  }
  PROCESS_SWITCH(PhiMassShiftStudy, processPhiMassShift, "Fill inclusive single-phi mass trials", true);

  static PhiDecay inspectPhiDecay(const aod::McParticle& phi)
  {
    const auto daughters = phi.daughters_as<aod::McParticles>();
    if (daughters.size() != 2) {
      return {kPhiWrongDaughterCount, {-1, -1}, {}};
    }

    PhiDecay decay{kPhiToKaons, {-1, -1}, {}};
    std::array<KaonVector, 2> kaonVectors;
    for (const auto& daughter : daughters) {
      const auto pdg = daughter.pdgCode();
      if (std::abs(pdg) != PDG_t::kKPlus) {
        return {kPhiWrongDaughters, {-1, -1}, {}};
      }
      const std::size_t index = pdg > 0 ? 0 : 1;
      decay.kaons[index] = daughter.globalIndex();
      kaonVectors[index] = kaonVector({daughter.px(), daughter.py(), daughter.pz()});
    }
    if (decay.kaons[0] < 0 || decay.kaons[1] < 0) {
      return {kPhiWrongDaughters, {-1, -1}, {}};
    }
    decay.p4 = kaonVectors[0] + kaonVectors[1];
    return decay;
  }

  static DoublePhiDecayChannel inspectDoublePhiDecay(const aod::McParticle& parent, GeneratedDoublePhi& candidate)
  {
    const auto phis = parent.daughters_as<aod::McParticles>();
    if (phis.size() != 2) {
      return kDoublePhiWrongDaughterCount;
    }

    std::array<PhiDecay, 2> phiDecays;
    std::size_t iPhi = 0;
    for (const auto& phi : phis) {
      if (phi.pdgCode() != o2::constants::physics::kPhi) {
        return kDoublePhiWrongDaughters;
      }
      phiDecays[iPhi++] = inspectPhiDecay(phi);
    }
    if (phiDecays[0].channel != kPhiToKaons || phiDecays[1].channel != kPhiToKaons) {
      return kDoublePhiWrongPhiDecay;
    }
    candidate.kaons = {phiDecays[0].kaons, phiDecays[1].kaons};
    if (candidate.kaons[0][0] == candidate.kaons[1][0] || candidate.kaons[0][1] == candidate.kaons[1][1]) {
      return kDoublePhiRepeatedKaon;
    }
    candidate.p4 = phiDecays[0].p4 + phiDecays[1].p4;
    return kDoublePhiToFourKaons;
  }

  static bool isDaughterOfInjectedParent(const aod::McParticle& phi)
  {
    for (const auto& mother : phi.mothers_as<aod::McParticles>()) {
      if (mother.pdgCode() == kInjectedDoublePhiPdg) {
        return true;
      }
    }
    return false;
  }

  static bool hasReconstructedDaughter(const aod::McParticle& parent, const std::set<ParticleId>& recoLabels, bool checkGranddaughters = false)
  {
    if (recoLabels.empty()) {
      return false;
    }
    for (const auto& daughter : parent.daughters_as<aod::McParticles>()) {
      if (recoLabels.contains(daughter.globalIndex()) || (checkGranddaughters && hasReconstructedDaughter(daughter, recoLabels))) {
        return true;
      }
    }
    return false;
  }

  static int countMatchedKaons(const PhiDaughterIds& kaons, const std::map<ParticleId, ReconstructedKaon>& recoKaons)
  {
    return static_cast<int>(recoKaons.contains(kaons[0])) +
           static_cast<int>(recoKaons.contains(kaons[1]));
  }

  bool fillDoublePhiResponse(const GeneratedDoublePhi& gen, const std::map<ParticleId, ReconstructedKaon>& recoKaons)
  {
    std::array<KaonVector, 2> phiVectors;
    for (std::size_t iPhi = 0; iPhi < gen.kaons.size(); ++iPhi) {
      const auto positive = recoKaons.find(gen.kaons[iPhi][0]);
      const auto negative = recoKaons.find(gen.kaons[iPhi][1]);
      if (positive == recoKaons.end() || negative == recoKaons.end()) {
        return false;
      }
      phiVectors[iPhi] = positive->second.p4 + negative->second.p4;
      const double phiMass = phiVectors[iPhi].M();
      if (!passesPhiKinematics(phiVectors[iPhi]) || phiMass < config.minPhiMassForDoublePhi.value || phiMass > config.maxPhiMassForDoublePhi.value) {
        return false;
      }
    }

    const auto rec = phiVectors[0] + phiVectors[1];
    const double ptRec = rec.Pt();
    if (!passesDoublePhiFiducialCuts(rec) || ptRec < config.minDoublePhiPtRec || ptRec > config.maxDoublePhiPtRec) {
      return false;
    }

    const double ptGen = gen.p4.Pt();
    const double deltaMass = rec.M() - gen.p4.M();
    registry.fill(HIST("DoublePhi/hRecMatchedPtGen"), ptGen);
    registry.fill(HIST("DoublePhi/hPtResponse"), ptGen, ptRec);
    registry.fill(HIST("DoublePhi/hMassResidualVsPtGen"), ptGen, deltaMass);
    registry.fill(HIST("DoublePhi/pMassResidualVsPtGen"), ptGen, deltaMass);
    if (ptGen > 0.) {
      const double relativePtResidual = (ptRec - ptGen) / ptGen;
      registry.fill(HIST("DoublePhi/hPtRelResidualVsPtGen"), ptGen, relativePtResidual);
      registry.fill(HIST("DoublePhi/pPtRelResidualVsPtGen"), ptGen, relativePtResidual);
    }
    return true;
  }

  void processDoublePhiEfficiency(aod::McCollisions::iterator const& mcCollision, aod::McParticles const& mcParticles, soa::SmallGroups<CollisionsMC> const& collisions, TracksMC const& tracks)
  {
    if (collisions.size() != 1) {
      return;
    }
    const auto collision = collisions.begin();
    if (!collision.has_mcCollision() || collision.mcCollisionId() != mcCollision.globalIndex() || !selectionEvent(collision)) {
      return;
    }
    registry.fill(HIST("DoublePhi/hEventCounts"), 1);
    std::set<ParticleId> recoLabels;
    std::map<ParticleId, ReconstructedKaon> recoKaons;
    const auto selectedTracks = tracks.sliceBy(tracksPerCollision, collision.globalIndex());
    for (const auto& track : selectedTracks) {
      if (!track.has_mcParticle()) {
        continue;
      }
      const auto mcParticle = track.mcParticle();
      if (mcParticle.mcCollisionId() != mcCollision.globalIndex()) {
        continue;
      }

      const auto particleId = mcParticle.globalIndex();
      recoLabels.insert(particleId);
      if (!selectionKaon(track, mcCollision.globalIndex())) {
        continue;
      }

      const ReconstructedKaon candidate{kaonVector({track.px(), track.py(), track.pz()}), track.tpcNClsFound()};
      const auto [match, inserted] = recoKaons.try_emplace(particleId, candidate);
      // Resolve duplicate reconstructions by track quality, independently of the 4K mass.
      if (!inserted && candidate.nTPCClusters > match->second.nTPCClusters) {
        match->second = candidate;
      }
    }

    bool hasGeneratedCandidate = false;
    bool hasReconstructedCandidate = false;
    for (const auto& particle : mcParticles) {
      if (particle.pdgCode() == o2::constants::physics::kPhi) {
        const auto decay = inspectPhiDecay(particle);
        const int origin = isDaughterOfInjectedParent(particle) ? 1 : 0;
        registry.fill(HIST("DecayQA/Gen/hPhiDecayChannel"), static_cast<int>(decay.channel), origin);
        if (hasReconstructedDaughter(particle, recoLabels)) {
          registry.fill(HIST("DecayQA/Rec/hPhiDecayChannel"), static_cast<int>(decay.channel), origin);
        }
        if (decay.channel == kPhiToKaons) {
          registry.fill(HIST("DecayQA/Rec/hMatchedKaonsPerPhi"), countMatchedKaons(decay.kaons, recoKaons), origin);
        }
        continue;
      }

      if (particle.pdgCode() != kInjectedDoublePhiPdg) {
        continue;
      }
      GeneratedDoublePhi candidate{};
      const auto channel = inspectDoublePhiDecay(particle, candidate);
      registry.fill(HIST("DecayQA/Gen/hDoublePhiDecayChannel"), static_cast<int>(channel));
      if (hasReconstructedDaughter(particle, recoLabels, true)) {
        registry.fill(HIST("DecayQA/Rec/hDoublePhiDecayChannel"), static_cast<int>(channel));
      }
      if (channel != kDoublePhiToFourKaons) {
        continue;
      }

      const int nKaonsFirstPhi = countMatchedKaons(candidate.kaons[0], recoKaons);
      const int nKaonsSecondPhi = countMatchedKaons(candidate.kaons[1], recoKaons);
      const int nMatchedPhis = (nKaonsFirstPhi == 2) + (nKaonsSecondPhi == 2);
      registry.fill(HIST("DecayQA/Rec/hMatchedPhisVsKaons"), nMatchedPhis, nKaonsFirstPhi + nKaonsSecondPhi);
      if (passesDoublePhiFiducialCuts(candidate.p4)) {
        registry.fill(HIST("DoublePhi/hGenPt"), candidate.p4.Pt());
        hasGeneratedCandidate = true;
        if (fillDoublePhiResponse(candidate, recoKaons)) {
          hasReconstructedCandidate = true;
        }
      }
    }
    if (hasGeneratedCandidate) {
      registry.fill(HIST("DoublePhi/hEventCounts"), 2);
    }
    if (hasReconstructedCandidate) {
      registry.fill(HIST("DoublePhi/hEventCounts"), 3);
    }
  }
  PROCESS_SWITCH(PhiMassShiftStudy, processDoublePhiEfficiency, "Measure injected double-phi acceptance times efficiency and resolution", true);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<PhiMassShiftStudy>(cfgc, TaskName{"phimassshiftstudy"})};
}
