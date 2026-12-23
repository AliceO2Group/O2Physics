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
    PhiDecayChannel channel{kPhiWrongDaughters};
    PhiDaughterIds kaons{};
    KaonVector p4;
  };

  struct GeneratedDoublePhi {
    std::array<PhiDaughterIds, 2> kaons{};
    KaonVector p4;
  };

  struct ReconstructedKaon {
    KaonVector p4;
    int nTPCClusters;
    Momentum gen;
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
    Configurable<float> minDoublePhiMass{"minDoublePhiMass", 2.2f, "Lower edge of generated and reconstructed double-phi mass axes (not a selection)"};
    Configurable<float> maxDoublePhiMass{"maxDoublePhiMass", 3.4f, "Upper edge of generated and reconstructed double-phi mass axes (not a selection)"};
    Configurable<float> minDoublePhiPtRec{"minDoublePhiPtRec", 0.f, "Legacy minimum reconstructed 4K pT (unused for inclusive efficiency)"};
    Configurable<float> maxDoublePhiPtRec{"maxDoublePhiPtRec", 50.f, "Legacy maximum reconstructed 4K pT (unused for inclusive efficiency)"};
  } config;

  // Legacy calibration configurables retained for compatibility with existing JSON.
  // Compact response axes are defined in initPhiMassShiftHistograms().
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
  ConfigurableAxis doublePhiPtAxis{"doublePhiPtAxis", {VARIABLE_WIDTH, 0., 1., 2., 3., 4., 5., 6., 7., 8., 9., 10., 12., 15., 20., 25., 30., 40., 50., 75., 100., 200.}, "Double-phi pT (GeV/c)"};
  ConfigurableAxis massResidualAxis{"massResidualAxis", {400, -0.2, 0.2}, "Reconstructed minus generated 4K mass (GeV/c^2)"};
  ConfigurableAxis ptResidualAxis{"ptResidualAxis", {400, -1., 1.}, "Relative reconstructed minus generated 4K pT"};

  HistogramRegistry registry{"registry", {}, OutputObjHandlingPolicy::AnalysisObject};
  Preslice<TracksMC> tracksPerCollision = aod::track::collisionId;
  aod::ITSResponse itsResponse;

  void init(InitContext const&)
  {
    if (!(cfgTrialMassLow.value < cfgTrialMassHigh.value) ||
        !(config.minDoublePhiMass.value < config.maxDoublePhiMass.value) ||
        !(cfgResponsePtMin.value < cfgResponsePtMax.value) ||
        !(cfgResponseDeltaMass.value > 0.) ||
        !(cfgResponseSkimMassLow.value < cfgResponseSkimMassHigh.value)) {
      throw std::invalid_argument("Invalid calibration selection");
    }
    initTrialGrid();
    if (cfgUseCenteredResponse.value) {
      if (cfgNativeMeanBias.value.size() != kNativeMeanValues) {
        throw std::invalid_argument("Centered response requires the complete native mean bias map");
      }
      for (const double mean : cfgNativeMeanBias.value) {
        if (!std::isfinite(mean)) {
          throw std::invalid_argument("Nonfinite native mean bias");
        }
      }
    }
    if (doprocessPhiMassShift) {
      initPhiMassShiftHistograms();
    }
    if (doprocessDoublePhiEfficiency) {
      initDoublePhiHistograms();
      initDecayQaHistograms();
      if (cfgFillDoublePhiResponse.value) {
        initSelectedDoublePhiResponse();
      }
    }
  }

  ConfigurableAxis closurePtAxis{"closurePtAxis", {VARIABLE_WIDTH, 0., 0.15, 0.3, 0.5, 0.75, 1., 1.5, 2., 3., 4., 5., 7., 10., 15., 20., 30., 50., 100., 200.}, "Reconstructed daughter pT"};

  // Cartesian grid; the final two IDs are independent raw and injected validation.
  Configurable<std::vector<double>> cfgTrialScaleValues{"cfgTrialScaleValues", {-0.02, -0.01, 0., 0.01, 0.02}, "Relative curvature bias grid"};
  Configurable<std::vector<double>> cfgTrialCurvatureValues{"cfgTrialCurvatureValues", {-0.002, 0., 0.002}, "Curvature offset grid (c/GeV)"};
  Configurable<std::vector<double>> cfgTrialResolutionValues{"cfgTrialResolutionValues", {0.75, 1., 1.2, 1.45}, "Residual resolution scale grid"};
  Configurable<std::vector<double>> cfgTrialLowPtValues{"cfgTrialLowPtValues", {-0.02, 0., 0.02}, "Low momentum relative curvature bias grid"};
  Configurable<std::vector<double>> cfgTrialTurnoverValues{"cfgTrialTurnoverValues", {0., 0.01, 0.1}, "Curvature turnover grid (c/GeV)^2"};
  Configurable<double> cfgLowPtScale{"cfgLowPtScale", 0.6, "Low momentum transition scale (GeV/c)"};
  // A fixed map obtained from the training fold in a separate MC pass.
  Configurable<bool> cfgFillNativeMeanBiasProfiles{"cfgFillNativeMeanBiasProfiles", false, "Fill native track residual means before phi selection"};
  Configurable<bool> cfgUseCenteredResponse{"cfgUseCenteredResponse", false, "Use absolute curvature bias and scale centered track residuals"};
  Configurable<std::vector<double>> cfgNativeMeanBias{"cfgNativeMeanBias", std::vector<double>{}, "Cell-major mean residuals (k, phi, pz/pT) from the training fold"};
  static constexpr std::array<double, 19> kNativeMeanPtEdges{0., 0.15, 0.3, 0.5, 0.75, 1., 1.5, 2., 3., 4., 5., 7., 10., 15., 20., 30., 50., 100., 200.};
  static constexpr int kNativeMeanPtBins = static_cast<int>(kNativeMeanPtEdges.size()) - 1;
  static constexpr int kNativeMeanEtaBins = 4;
  static constexpr int kNativeMeanPhiBins = 8;
  static constexpr int kNativeMeanCells = 2 * kNativeMeanPtBins * kNativeMeanEtaBins * kNativeMeanPhiBins;
  static constexpr std::size_t kNativeMeanValues = static_cast<std::size_t>(kNativeMeanCells) * 3;
  Configurable<bool> cfgFillCalibrationTrials{"cfgFillCalibrationTrials", true, "Fill single-phi response and independent validation trials"};
  Configurable<bool> cfgFillDoublePhiResponse{"cfgFillDoublePhiResponse", true, "Fill selected four-kaon response for each trial"};
  Configurable<bool> cfgFillCorrectedPhiTrials{"cfgFillCorrectedPhiTrials", true, "Store matched generated and corrected single-phi spectra for each trial"};
  Configurable<float> cfgTrialMassLow{"cfgTrialMassLow", 1.00f, "Reconstructed mass lower edge for phi calibration"};
  Configurable<float> cfgTrialMassHigh{"cfgTrialMassHigh", 1.04f, "Reconstructed mass upper edge for phi calibration"};
  Configurable<float> cfgResponseCrossPhiLow{"cfgResponseCrossPhiLow", 1.01f, "Cross-pair mass lower edge (GeV/c^2)"};
  Configurable<float> cfgResponseCrossPhiHigh{"cfgResponseCrossPhiHigh", 1.03f, "Cross-pair mass upper edge (GeV/c^2)"};
  Configurable<bool> cfgResponseCrossPairRejection{"cfgResponseCrossPairRejection", true, "Match opti5 alternative pairing veto"};
  Configurable<float> cfgResponsePtMin{"cfgResponsePtMin", 9.f, "Minimum reconstructed parent pT for analysis response (GeV/c)"};
  Configurable<float> cfgResponsePtMax{"cfgResponsePtMax", 50.f, "Maximum reconstructed parent pT for analysis response (GeV/c)"};
  Configurable<float> cfgResponseYMax{"cfgResponseYMax", 0.5f, "Maximum absolute parent rapidity at generated and reconstructed levels"};
  Configurable<double> cfgResponseDeltaMass{"cfgResponseDeltaMass", 0.005, "Radius of circular two-phi mass selection (GeV/c^2)"};
  Configurable<double> cfgResponsePhiMassCenter{"cfgResponsePhiMassCenter", static_cast<double>(o2::constants::physics::MassPhi), "Centre of circular two-phi mass selection (GeV/c^2)"};
  Configurable<float> cfgResponseSkimMassLow{"cfgResponseSkimMassLow", 1.00f, "Raw upstream phi mass lower edge (GeV/c^2)"};
  Configurable<float> cfgResponseSkimMassHigh{"cfgResponseSkimMassHigh", 1.04f, "Raw upstream phi mass upper edge (GeV/c^2)"};
  struct ResponseTrial {
    double a;
    double b;
    double scale;
    double c;
    double d;
  };
  std::vector<ResponseTrial> responseTrials;
  int nTrainingTrials = 0;

  void initTrialGrid()
  {
    const auto valid = [](const auto& values, double nominal, bool nonnegative = false, bool allowSingleton = false) {
      bool found = false;
      if (values.empty() || values.size() > 10 || (!nonnegative && values.size() < 3 && !(allowSingleton && values.size() == 1))) {
        return false;
      }
      for (std::size_t i = 0; i < values.size(); ++i) {
        if (!std::isfinite(values[i]) || (i > 0 && values[i] <= values[i - 1])) {
          return false;
        }
        found = found || values[i] == nominal;
      }
      return found && (values.size() == 1 || (nonnegative ? values.front() == nominal : values.front() < nominal && values.back() > nominal));
    };
    responseTrials.clear();
    const auto& a = cfgTrialScaleValues.value;
    const auto& b = cfgTrialCurvatureValues.value;
    const auto& scales = cfgTrialResolutionValues.value;
    const auto& c = cfgTrialLowPtValues.value;
    const auto& d = cfgTrialTurnoverValues.value;
    if (!valid(a, 0.) || !valid(b, 0.) || !valid(scales, 1.) || !valid(c, 0., false, true) || !valid(d, 0., true) ||
        a.front() <= -1. || scales.front() <= 0. || 1. + a.front() + c.front() <= 0. ||
        !std::isfinite(cfgLowPtScale.value) || !(cfgLowPtScale.value > 0.) || a.size() * b.size() * scales.size() * c.size() * d.size() > 600) {
      throw std::invalid_argument("Invalid trial grid: require ordered axes with nominal point and at most 600 trials");
    }
    for (std::size_t ic = 0; ic < c.size(); ++ic) {
      const double cv = c[ic];
      for (const double dv : d) {
        for (const double av : a) {
          for (const double bv : b) {
            for (const double sv : scales) {
              responseTrials.push_back({.a = av, .b = bv, .scale = sv, .c = cv, .d = dv});
            }
          }
        }
      }
    }
    nTrainingTrials = static_cast<int>(responseTrials.size());
    responseTrials.push_back({.a = 0., .b = 0., .scale = 1., .c = 0., .d = 0.}); // untouched independent MC
    responseTrials.push_back({.a = 0.37 * a.back(), .b = 0.37 * b.front(), .scale = 1. + 0.37 * (scales.back() - 1.), .c = 0.37 * c.back(), .d = 0.37 * d.back()});
  }

  // Mixed collision index for independent training and validation folds.
  static std::uint64_t responseHash(std::uint64_t id)
  {
    id += 0x9e3779b97f4a7c15ULL;
    id = (id ^ (id >> 30U)) * 0xbf58476d1ce4e5b9ULL;
    id = (id ^ (id >> 27U)) * 0x94d049bb133111ebULL;
    return id ^ (id >> 31U);
  }

  AxisSpec responseTrialAxis() const
  {
    const int n = static_cast<int>(responseTrials.size());
    return {n, -0.5, static_cast<double>(n) - 0.5, "Response trial ID"};
  }

  Configurable<float> cfgCalibrationYMax{"cfgCalibrationYMax", 0.8f, "Maximum absolute phi rapidity for compact calibration"};

  void initPhiMassShiftHistograms()
  {
    const AxisSpec calibMass{480, 0.98, 1.10, "m_{KK} (GeV/c^{2})"};
    const AxisSpec calibPt{std::vector<double>{0., 0.5, 1., 1.5, 2., 3., 4., 5., 7., 9., 12., 16., 24., 50., 100.}, "p_{T,#phi} (GeV/c)"};
    const auto trialAxis = responseTrialAxis();
    const AxisSpec trackMomentum{std::vector<double>{-100., -50., -30., -20., -15., -12., -10., -8., -6., -5., -4., -3., -2., -1., -0.5, 0., 0.5, 1., 2., 3., 4., 5., 6., 8., 10., 12., 15., 20., 30., 50., 100.}, "Reconstructed kaon momentum (GeV/c)"};
    const AxisSpec momentAxis{5, -0.5, 4.5, "0 count; 1-4 powers of residual"};
    const AxisSpec massResidual{1000, -0.05, 0.05, "m_rec - m_gen (GeV/c^{2})"};

    if (cfgFillNativeMeanBiasProfiles.value) {
      const AxisSpec cellAxis{kNativeMeanCells, -0.5, static_cast<double>(kNativeMeanCells) - 0.5, "Native mean bias cell"};
      registry.add("Calibration/pNativeMeanK", "Training mean curvature residual", kTProfile, {cellAxis});
      registry.add("Calibration/pNativeMeanPhi", "Training mean azimuth residual", kTProfile, {cellAxis});
      registry.add("Calibration/pNativeMeanLambda", "Training mean slope residual", kTProfile, {cellAxis});
      registry.add("Calibration/pNativeMeanKValidation", "Validation mean curvature residual", kTProfile, {cellAxis});
      registry.add("Calibration/pNativeMeanPhiValidation", "Validation mean azimuth residual", kTProfile, {cellAxis});
      registry.add("Calibration/pNativeMeanLambdaValidation", "Validation mean slope residual", kTProfile, {cellAxis});
    }
    registry.add("Calibration/hPhiMassVsPt", "Nominal matched phi;M_rec;pT_rec", kTH2D, {calibMass, calibPt});
    registry.add("Calibration/hPhiMassResidualVsPt", "Exact matched mass residual", kTH2D, {calibPt, massResidual});
    registry.add("Calibration/hGenPt", "All generated phi in selected MC events", kTH1D, {calibPt});
    registry.add("Calibration/hGenPtTrain", "Generated phi, template fold", kTH1D, {calibPt});
    registry.add("Calibration/hMatchedGenPt", "Nominal selected phi vs gen pT", kTH1D, {calibPt});
    registry.add("Calibration/hMassTemplates", "Mass, rec pT, gen pT, trial", kTHnSparseF, {calibMass, calibPt, calibPt, trialAxis});
    registry.add("Calibration/hKaonMomentsPx", "Rec kaon momentum, gen phi pT, trial, residual moment", kTHnSparseD, {trackMomentum, calibPt, trialAxis, momentAxis});
    registry.add("Calibration/hKaonMomentsPy", "Rec kaon momentum, gen phi pT, trial, residual moment", kTHnSparseD, {trackMomentum, calibPt, trialAxis, momentAxis});
    registry.add("Calibration/hKaonMomentsPz", "Rec kaon momentum, gen phi pT, trial, residual moment", kTHnSparseD, {trackMomentum, calibPt, trialAxis, momentAxis});
    registry.add("Calibration/hKaonMomentsPt", "Rec kaon momentum, gen phi pT, trial, residual moment", kTHnSparseD, {trackMomentum, calibPt, trialAxis, momentAxis});
    registry.add("Calibration/hMassMoments", "Rec phi pT, trial, residual moment", kTH3D, {calibPt, trialAxis, momentAxis});
    if (cfgFillCalibrationTrials.value) {
      registry.add("Calibration/hGenMassTemplates", "Matched generated mass, rec phi pT, gen phi pT, trial", kTHnSparseF, {calibMass, calibPt, calibPt, trialAxis});
      const auto pa = registry.add<TProfile>("Calibration/pTrialA", "Trial relative curvature bias", kTProfile, {trialAxis});
      const auto pb = registry.add<TProfile>("Calibration/pTrialB", "Trial curvature offset", kTProfile, {trialAxis});
      const auto ps = registry.add<TProfile>("Calibration/pTrialS", "Trial resolution scale", kTProfile, {trialAxis});
      const auto pc = registry.add<TProfile>("Calibration/pTrialC", "Trial low momentum curvature bias", kTProfile, {trialAxis});
      const auto pd = registry.add<TProfile>("Calibration/pTrialD", "Trial curvature turnover", kTProfile, {trialAxis});
      const auto pl = registry.add<TProfile>("Calibration/pTrialPL", "Low momentum transition scale", kTProfile, {trialAxis});
      const auto mode = registry.add<TProfile>("Calibration/pCenteredResponse", "0 legacy additional bias; 1 centered absolute curvature bias", kTProfile, {{1, -0.5, 0.5}});
      mode->Fill(0., static_cast<double>(cfgUseCenteredResponse.value));
      for (std::size_t i = 0; i < responseTrials.size(); ++i) {
        pa->Fill(static_cast<double>(i), responseTrials[i].a);
        pb->Fill(static_cast<double>(i), responseTrials[i].b);
        ps->Fill(static_cast<double>(i), responseTrials[i].scale);
        pc->Fill(static_cast<double>(i), responseTrials[i].c);
        pd->Fill(static_cast<double>(i), responseTrials[i].d);
        pl->Fill(static_cast<double>(i), cfgLowPtScale.value);
      }
      if (cfgFillCorrectedPhiTrials.value) {
        registry.add("Calibration/hCorrectedMassTemplates", "Corrected mass, corrected pT, gen pT, trial", kTHnSparseF, {calibMass, calibPt, calibPt, trialAxis});
        registry.add("Calibration/hCorrectedGenMassTemplates", "Matched gen mass, corrected pT, gen pT, trial", kTHnSparseF, {calibMass, calibPt, calibPt, trialAxis});
      }
    }
  }

  void initDoublePhiHistograms()
  {
    const auto events = registry.add<TH1>("DoublePhi/hEventCounts", "Double-phi efficiency event counts;Selection;Events", kTH1D, {{3, 0.5, 3.5}});
    events->GetXaxis()->SetBinLabel(1, "Injected X event with one selected vertex");
    events->GetXaxis()->SetBinLabel(2, "At least one generated X in denominator");
    events->GetXaxis()->SetBinLabel(3, "At least one reconstructed X in numerator");
    registry.add("DoublePhi/hGenPt", "Generated injected X with one linked vertex passing event selection;#it{p}_{T}^{gen} (GeV/#it{c});Candidates", kTH1D, {doublePhiPtAxis});
    registry.add("DoublePhi/hRecMatchedPtGen", "Selected matched injected #phi#phi;#it{p}_{T}^{gen} (GeV/#it{c});Candidates", kTH1D, {doublePhiPtAxis});
    registry.add("DoublePhi/hRecPt", "Selected matched injected X;#it{p}_{T}^{rec} (GeV/#it{c});Candidates", kTH1D, {doublePhiPtAxis});
    registry.add("DoublePhi/hPtResponse", "Selected matched injected #phi#phi;#it{p}_{T}^{gen} (GeV/#it{c});#it{p}_{T}^{rec} (GeV/#it{c})", kTH2F, {doublePhiPtAxis, doublePhiPtAxis});
    registry.add("DoublePhi/hMassResidualVsPtGen", "4K mass residual;#it{p}_{T}^{gen} (GeV/#it{c});#it{m}_{4K}^{rec} - #it{m}_{4K}^{gen} (GeV/#it{c}^{2})", kTH2F, {doublePhiPtAxis, massResidualAxis});
    registry.add("DoublePhi/hPtRelResidualVsPtGen", "4K relative pT residual;#it{p}_{T}^{gen} (GeV/#it{c});(#it{p}_{T}^{rec} - #it{p}_{T}^{gen})/#it{p}_{T}^{gen}", kTH2F, {doublePhiPtAxis, ptResidualAxis});
    registry.add<TProfile>("DoublePhi/pMassResidualVsPtGen", "4K mass bias and spread;#it{p}_{T}^{gen} (GeV/#it{c});#it{m}_{4K}^{rec} - #it{m}_{4K}^{gen} (GeV/#it{c}^{2})", kTProfile, {doublePhiPtAxis})->SetErrorOption("s");
    registry.add<TProfile>("DoublePhi/pPtRelResidualVsPtGen", "4K relative pT bias and spread;#it{p}_{T}^{gen} (GeV/#it{c});(#it{p}_{T}^{rec} - #it{p}_{T}^{gen})/#it{p}_{T}^{gen}", kTProfile, {doublePhiPtAxis})->SetErrorOption("s");
  }

  void initSelectedDoublePhiResponse()
  {
    const AxisSpec genMass{120, config.minDoublePhiMass.value, config.maxDoublePhiMass.value, "Generated 4K mass (GeV/c^2)"};
    const AxisSpec motherMass{400, 0., 4., "Stored injected mother mass (GeV/c^2)"};
    const AxisSpec recMass{150, config.minDoublePhiMass.value, config.maxDoublePhiMass.value, "Reconstructed double-phi mass (GeV/c^2)"};
    const AxisSpec genPt{std::vector<double>{0., 1., 2., 3., 4., 5., 6., 7., 8., 9., 10., 12., 15., 20., 25., 30., 40., 50., 75., 100., 200.}, "Parent pT (GeV/c)"};
    const AxisSpec phiMass{80, 1.00, 1.04, "KK mass (GeV/c^2)"};
    registry.add("DoublePhi/Response/hGen", "All generated mothers in selected events (include mass flow bins)", kTH2D, {motherMass, genPt});
    registry.add("DoublePhi/Response/Raw/hRec", "Selected parents in stored injected mass and generated pT bins", kTH2D, {motherMass, genPt});
    registry.add("DoublePhi/Response/hGen4KForResponse", "Generated 4K reference for valid decays before reconstructed selection", kTH2D, {genMass, genPt});
    registry.add("DoublePhi/Response/hMotherMassVs4KMass", "Stored mother mass versus generated 4K mass", kTH2F, {{400, 0., 4., "Stored mother mass (GeV/c^2)"}, {400, 0., 4., "Generated 4K mass (GeV/c^2)"}});
    registry.add("DoublePhi/Response/hMotherYVs4KY", "Stored mother rapidity versus generated 4K rapidity", kTH2F, {{200, -2., 2., "Stored mother rapidity"}, {200, -2., 2., "Generated 4K rapidity"}});
    registry.add("DoublePhi/Response/Raw/hMassResponse", "Generated mass, generated pT, reconstructed mass, reconstructed pT", kTHnSparseF, {genMass, genPt, recMass, genPt});
    registry.add("DoublePhi/Response/Raw/hMassResidual", "Generated mass, generated pT, rec minus gen mass", kTHnSparseF, {genMass, genPt, massResidualAxis});
    registry.add("DoublePhi/Response/Raw/hPhiMassCorrelation", "Two KK masses before circular cut, parent pT", kTHnSparseF, {phiMass, phiMass, genPt});
    const auto trialAxis = responseTrialAxis();
    // Inclusive efficiency is stored separately from the analysis mass-response banks.
    registry.add("DoublePhi/Response/hTunedPtTrials", "Gen mass, gen pT, rec pT, trial (inclusive)", kTHnSparseF, {genMass, genPt, genPt, trialAxis});
    registry.add("DoublePhi/Response/hCorrectedPtTrials", "Gen mass, gen pT, corrected pT, trial (inclusive)", kTHnSparseF, {genMass, genPt, genPt, trialAxis});
    // The configurable reconstructed analysis pT selection applies only below.
    registry.add("DoublePhi/Response/hTunedMassTrials", "Gen mass, gen pT, rec mass, trial", kTHnSparseF, {genMass, genPt, recMass, trialAxis});
    registry.add("DoublePhi/Response/hCorrectedMassTrials", "Gen mass, gen pT, corrected mass, trial", kTHnSparseF, {genMass, genPt, recMass, trialAxis});
    registry.add("DoublePhi/Response/hTunedResidualTrials", "Gen mass, gen pT, rec minus gen mass, trial", kTHnSparseF, {genMass, genPt, massResidualAxis, trialAxis});
    registry.add("DoublePhi/Response/hCorrectedResidualTrials", "Gen mass, gen pT, corrected minus gen mass, trial", kTHnSparseF, {genMass, genPt, massResidualAxis, trialAxis});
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
        }
        return nsigmaTPC > -2.0f && nsigmaTPC < config.cutNsigmaTPC.value;
      }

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

  bool passesMotherRapidity(double rapidity) const
  {
    return std::isfinite(rapidity) && (cfgResponseYMax.value < 0.f || std::abs(rapidity) < cfgResponseYMax.value);
  }

  bool passesAnalysisResponse(const KaonVector& parent) const
  {
    return parent.Pt() > cfgResponsePtMin.value && parent.Pt() <= cfgResponsePtMax.value;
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

  // Cell order: charge (negative, positive), generated pT, eta, azimuth.
  // Extreme momenta and eta outside [-1, 1] enter the nearest edge cell.
  static int nativeMeanCell(const Momentum& gen, bool positive)
  {
    const double pt = std::hypot(gen[0], gen[1]);
    if (!(pt > 0.) || !std::isfinite(pt) || !std::isfinite(gen[2])) {
      return -1;
    }
    const double eta = std::asinh(gen[2] / pt);
    const double phi = std::atan2(gen[1], gen[0]);
    if (!std::isfinite(eta) || !std::isfinite(phi)) {
      return -1;
    }
    const int ptBin = std::clamp(static_cast<int>(std::upper_bound(kNativeMeanPtEdges.begin(), kNativeMeanPtEdges.end(), pt) - kNativeMeanPtEdges.begin()) - 1, 0, kNativeMeanPtBins - 1);
    const int etaBin = std::clamp(static_cast<int>((std::clamp(eta, -1., 1.) + 1.) * kNativeMeanEtaBins / 2.), 0, kNativeMeanEtaBins - 1);
    const double wrappedPhi = phi < std::numbers::pi ? phi : phi - kTwoPi;
    const int phiBin = std::clamp(static_cast<int>((wrappedPhi + std::numbers::pi) * kNativeMeanPhiBins / kTwoPi), 0, kNativeMeanPhiBins - 1);
    return (((positive ? 1 : 0) * kNativeMeanPtBins + ptBin) * kNativeMeanEtaBins + etaBin) * kNativeMeanPhiBins + phiBin;
  }

  Momentum nativeMeanResidual(const MatchedKaon& kaon, bool positive) const
  {
    if (!cfgUseCenteredResponse.value) {
      return {};
    }
    const int cell = nativeMeanCell(kaon.gen, positive);
    if (cell < 0) {
      return {};
    }
    const auto offset = static_cast<std::size_t>(cell) * 3;
    const auto& means = cfgNativeMeanBias.value;
    return {means[offset], means[offset + 1], means[offset + 2]};
  }

  void fillNativeMeanBias(const MatchedKaon& kaon, bool positive, bool validation)
  {
    const int cell = nativeMeanCell(kaon.gen, positive);
    const double pg = std::hypot(kaon.gen[0], kaon.gen[1]);
    const double pr = std::hypot(kaon.rec[0], kaon.rec[1]);
    if (cell < 0 || !(pr > 0.) || !std::isfinite(pr) || !std::isfinite(kaon.rec[2])) {
      return;
    }
    const double k = 1. / pr - 1. / pg;
    const double phi = std::remainder(std::atan2(kaon.rec[1], kaon.rec[0]) - std::atan2(kaon.gen[1], kaon.gen[0]), kTwoPi);
    const double lambda = kaon.rec[2] / pr - kaon.gen[2] / pg;
    if (!std::isfinite(k) || !std::isfinite(phi) || !std::isfinite(lambda)) {
      return;
    }
    if (validation) {
      registry.fill(HIST("Calibration/pNativeMeanKValidation"), cell, k);
      registry.fill(HIST("Calibration/pNativeMeanPhiValidation"), cell, phi);
      registry.fill(HIST("Calibration/pNativeMeanLambdaValidation"), cell, lambda);
    } else {
      registry.fill(HIST("Calibration/pNativeMeanK"), cell, k);
      registry.fill(HIST("Calibration/pNativeMeanPhi"), cell, phi);
      registry.fill(HIST("Calibration/pNativeMeanLambda"), cell, lambda);
    }
  }

  // The legacy mode supplies zero means. The centered mode replaces the
  // native mean curvature bias by the trial model and retains the MC angular
  // means; only the centered fluctuations of all three parameters are scaled.
  Momentum trialMomentum(const MatchedKaon& kaon, const ResponseTrial& trial, double sign, const Momentum& mean) const
  {
    const double pg = std::hypot(kaon.gen[0], kaon.gen[1]);
    const double pr = std::hypot(kaon.rec[0], kaon.rec[1]);
    const bool validMomenta = pg > 0. && pr > 0. && std::isfinite(pg) && std::isfinite(pr);
    if (!validMomenta) {
      return {};
    }
    const double kg = 1. / pg;
    const double kr = 1. / pr;
    const double u = pg / cfgLowPtScale.value;
    const double k = (1. + trial.a + trial.c / (1. + u * u)) * kg + trial.b / (1. + trial.d * pg * pg) + sign * trial.scale * (kr - kg - mean[0]);
    if (!(k > 0.) || !std::isfinite(k)) {
      return {};
    }
    const double phig = std::atan2(kaon.gen[1], kaon.gen[0]);
    const double phir = std::atan2(kaon.rec[1], kaon.rec[0]);
    const double phi = phig + mean[1] + sign * trial.scale * (std::remainder(phir - phig - mean[1], kTwoPi));
    const double lg = kaon.gen[2] / pg;
    const double lr = kaon.rec[2] / pr;
    const double slope = lg + mean[2] + sign * trial.scale * (lr - lg - mean[2]);
    const double pt = 1. / k;
    return {pt * std::cos(phi), pt * std::sin(phi), pt * slope};
  }

  static double inverseCurvatureFactor(double pt, double a, double b, double c, double d, double lowPtScale)
  {
    if (!(pt > 0.) || !std::isfinite(pt)) {
      return 0.;
    }
    if (c == 0. && d == 0.) {
      const double denom = 1. - b * pt;
      return denom > 0. ? (1. + a) / denom : 0.;
    }
    // Solve the deterministic response in generated pT, without smearing.
    const double k = 1. / pt;
    const auto residual = [=](double p) {
      const double u = p / lowPtScale;
      return k * p - (1. + a + c / (1. + u * u)) - b * p / (1. + d * p * p);
    };
    double lo = 0.;
    double hi = pt;
    for (int i = 0; i < 32 && residual(hi) < 0.; ++i) {
      hi *= 2.;
    }
    if (!(residual(hi) >= 0.)) {
      return 0.;
    }
    for (int i = 0; i < 40; ++i) {
      const double mid = 0.5 * (lo + hi);
      if (residual(mid) < 0.) {
        lo = mid;
      } else {
        hi = mid;
      }
    }
    return 0.5 * (lo + hi) / pt;
  }

  // Inverse of the deterministic mean response only. No smearing.
  Momentum correctedMomentum(const Momentum& p, const ResponseTrial& trial) const
  {
    const double pt = std::hypot(p[0], p[1]);
    const double factor = inverseCurvatureFactor(pt, trial.a, trial.b, trial.c, trial.d, cfgLowPtScale.value);
    if (!std::isfinite(factor) || !(factor > 0.)) {
      return {};
    }
    return {factor * p[0], factor * p[1], factor * p[2]};
  }

  bool passesCalibrationTrack(const Momentum& p) const
  {
    const double pt = std::hypot(p[0], p[1]);
    const bool validPt = pt >= config.minKaonPt.value && pt <= config.maxKaonPt.value && pt > 0.;
    if (!validPt || !std::isfinite(p[2])) {
      return false;
    }
    return std::abs(std::asinh(p[2] / pt)) < config.trackEtaCut.value;
  }

  bool passesCalibrationPair(const KaonVector& phi) const
  {
    return phi.M() >= cfgTrialMassLow.value && phi.M() < cfgTrialMassHigh.value &&
           phi.Pt() >= config.minPhiPt.value && phi.Pt() <= config.maxPhiPt.value &&
           std::abs(phi.Rapidity()) < cfgCalibrationYMax.value;
  }

  void fillCalibrationKaonMoments(const Momentum& gen, const Momentum& rec, double genPhiPt, int trial)
  {
    for (int i = 0; i < 4; ++i) {
      const double g = i < 3 ? gen[i] : std::hypot(gen[0], gen[1]);
      const double r = i < 3 ? rec[i] : std::hypot(rec[0], rec[1]);
      const double d = g - r; // gen - rec, GeV/c
      double w = 1.;
      for (int q = 0; q < 5; ++q) {
        switch (i) {
          case 0:
            registry.fill(HIST("Calibration/hKaonMomentsPx"), r, genPhiPt, trial, q, w);
            break;
          case 1:
            registry.fill(HIST("Calibration/hKaonMomentsPy"), r, genPhiPt, trial, q, w);
            break;
          case 2:
            registry.fill(HIST("Calibration/hKaonMomentsPz"), r, genPhiPt, trial, q, w);
            break;
          default:
            registry.fill(HIST("Calibration/hKaonMomentsPt"), r, genPhiPt, trial, q, w);
            break;
        }
        w *= d;
      }
    }
  }

  void fillCalibrationTrial(const MatchedKaon& positive, const MatchedKaon& negative,
                            const KaonVector& generated, int trial, double sign, const std::array<Momentum, 2>& means)
  {
    const auto& params = responseTrials[trial];
    const bool raw = trial == nTrainingTrials;
    const auto kp = raw ? positive.rec : trialMomentum(positive, params, sign, means[0]);
    const auto km = raw ? negative.rec : trialMomentum(negative, params, sign, means[1]);
    if (!passesCalibrationTrack(kp) || !passesCalibrationTrack(km)) {
      return;
    }
    const auto phi = kaonVector(kp) + kaonVector(km);
    if (!passesCalibrationPair(phi)) {
      return;
    }
    registry.fill(HIST("Calibration/hMassTemplates"), phi.M(), phi.Pt(), generated.Pt(), trial);
    registry.fill(HIST("Calibration/hGenMassTemplates"), generated.M(), phi.Pt(), generated.Pt(), trial);
    const double d = phi.M() - generated.M(); // rec - gen, GeV/c^2
    double w = 1.;
    for (int q = 0; q < 5; ++q) {
      registry.fill(HIST("Calibration/hMassMoments"), phi.Pt(), trial, q, w);
      w *= d;
    }
    fillCalibrationKaonMoments(positive.gen, kp, generated.Pt(), trial);
    fillCalibrationKaonMoments(negative.gen, km, generated.Pt(), trial);
    if (cfgFillCorrectedPhiTrials.value && !raw) {
      const auto cp = correctedMomentum(kp, params);
      const auto cm = correctedMomentum(km, params);
      if (passesCalibrationTrack(cp) && passesCalibrationTrack(cm)) {
        const auto corr = kaonVector(cp) + kaonVector(cm);
        if (corr.M() >= 0.98 && corr.M() < 1.10 && corr.Pt() >= config.minPhiPt.value && corr.Pt() <= config.maxPhiPt.value &&
            std::abs(corr.Rapidity()) < cfgCalibrationYMax.value) {
          registry.fill(HIST("Calibration/hCorrectedMassTemplates"), corr.M(), corr.Pt(), generated.Pt(), trial);
          registry.fill(HIST("Calibration/hCorrectedGenMassTemplates"), generated.M(), corr.Pt(), generated.Pt(), trial);
        }
      }
    }
  }

  void fillMatchedPhi(const MatchedKaon& positive, const MatchedKaon& negative, std::uint64_t eventHash)
  {
    const auto rec = kaonVector(positive.rec) + kaonVector(negative.rec);
    const auto gen = kaonVector(positive.gen) + kaonVector(negative.gen);
    // Keep the legacy nominal histogram independent of the trial mass window.
    if (passesCalibrationTrack(positive.rec) && passesCalibrationTrack(negative.rec) &&
        rec.M() >= 0.98 && rec.M() < 1.10 && rec.Pt() >= config.minPhiPt.value && rec.Pt() <= config.maxPhiPt.value &&
        std::abs(rec.Rapidity()) < cfgCalibrationYMax.value) {
      registry.fill(HIST("Calibration/hPhiMassVsPt"), rec.M(), rec.Pt());
      registry.fill(HIST("Calibration/hPhiMassResidualVsPt"), rec.Pt(), rec.M() - gen.M());
      registry.fill(HIST("Calibration/hMatchedGenPt"), gen.Pt());
    }

    const bool validation = (eventHash & 1ULL) != 0;
    if (cfgFillNativeMeanBiasProfiles.value) {
      fillNativeMeanBias(positive, true, validation);
      fillNativeMeanBias(negative, false, validation);
    }
    if (!cfgFillCalibrationTrials.value) {
      return;
    }
    const std::array<Momentum, 2> means{nativeMeanResidual(positive, true), nativeMeanResidual(negative, false)};
    const double sign = 1.;
    if (!validation) {
      for (int trial = 0; trial < nTrainingTrials; ++trial) {
        fillCalibrationTrial(positive, negative, gen, trial, sign, means);
      }
    } else {
      fillCalibrationTrial(positive, negative, gen, nTrainingTrials, sign, means);
      fillCalibrationTrial(positive, negative, gen, nTrainingTrials + 1, sign, means);
    }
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
      registry.fill(HIST("Calibration/hGenPt"), parent.Pt());
      if ((responseHash(static_cast<std::uint64_t>(mcCollision.globalIndex())) & 1ULL) == 0) {
        registry.fill(HIST("Calibration/hGenPtTrain"), parent.Pt());
      }
    }

    // Keep one reconstruction per true daughter, selected by track quality.
    std::map<ParticleId, MatchedPhiTracks> tracksByMother;
    const auto selectedTracks = tracks.sliceBy(tracksPerCollision, collision.globalIndex());
    for (const auto& track : selectedTracks) {
      if (!selectionKaon(track, mcCollision.globalIndex())) {
        continue;
      }
      const auto mcKaon = track.mcParticle();
      const MatchedKaon kaon{.rec = {track.px(), track.py(), track.pz()}, .gen = {mcKaon.px(), mcKaon.py(), mcKaon.pz()}, .nTPCClusters = static_cast<int>(track.tpcNClsFound())};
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
      fillMatchedPhi(daughters.positive.begin()->second, daughters.negative.begin()->second, responseHash(static_cast<std::uint64_t>(mcCollision.globalIndex())));
    }
  }
  PROCESS_SWITCH(PhiMassShiftStudy, processPhiMassShift, "Fill inclusive single-phi mass trials", true);

  static PhiDecay inspectPhiDecay(const aod::McParticle& phi)
  {
    const auto daughters = phi.daughters_as<aod::McParticles>();
    if (daughters.size() != 2) {
      return {.channel = kPhiWrongDaughterCount, .kaons = {-1, -1}, .p4 = {}};
    }

    PhiDecay decay{.channel = kPhiToKaons, .kaons = {-1, -1}, .p4 = {}};
    std::array<KaonVector, 2> kaonVectors;
    for (const auto& daughter : daughters) {
      const auto pdg = daughter.pdgCode();
      if (std::abs(pdg) != PDG_t::kKPlus) {
        return {.channel = kPhiWrongDaughters, .kaons = {-1, -1}, .p4 = {}};
      }
      const std::size_t index = pdg > 0 ? 0 : 1;
      decay.kaons[index] = daughter.globalIndex();
      kaonVectors[index] = kaonVector({daughter.px(), daughter.py(), daughter.pz()});
    }
    if (decay.kaons[0] < 0 || decay.kaons[1] < 0) {
      return {.channel = kPhiWrongDaughters, .kaons = {-1, -1}, .p4 = {}};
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

  bool passesResponsePhi(const KaonVector& phi) const
  {
    return passesPhiKinematics(phi) && phi.M() >= config.minPhiMassForDoublePhi.value && phi.M() <= config.maxPhiMassForDoublePhi.value;
  }

  bool passesResponseSkim(const std::array<KaonVector, 4>& kaons) const
  {
    const auto p1 = kaons[0] + kaons[1];
    const auto p2 = kaons[2] + kaons[3];
    return p1.M() >= cfgResponseSkimMassLow.value && p1.M() <= cfgResponseSkimMassHigh.value &&
           p2.M() >= cfgResponseSkimMassLow.value && p2.M() <= cfgResponseSkimMassHigh.value;
  }

  bool passesResponsePair(const std::array<KaonVector, 4>& kaons, const KaonVector& p1, const KaonVector& p2, const KaonVector& parent) const
  {
    if (!passesResponsePhi(p1) || !passesResponsePhi(p2) || !passesMotherRapidity(parent.Rapidity())) {
      return false;
    }
    if (cfgResponseCrossPairRejection.value) {
      const double m1 = (kaons[0] + kaons[3]).M();
      const double m2 = (kaons[2] + kaons[1]).M();
      if (m1 > cfgResponseCrossPhiLow.value && m1 < cfgResponseCrossPhiHigh.value &&
          m2 > cfgResponseCrossPhiLow.value && m2 < cfgResponseCrossPhiHigh.value &&
          std::hypot(m1 - o2::constants::physics::MassPhi, m2 - o2::constants::physics::MassPhi) <
            std::hypot(p1.M() - o2::constants::physics::MassPhi, p2.M() - o2::constants::physics::MassPhi)) {
        return false;
      }
    }
    return true;
  }

  bool selectedResponse(const std::array<KaonVector, 4>& kaons, KaonVector& parent) const
  {
    const auto p1 = kaons[0] + kaons[1];
    const auto p2 = kaons[2] + kaons[3];
    parent = p1 + p2;
    return passesResponsePair(kaons, p1, p2, parent) &&
           std::hypot(p1.M() - cfgResponsePhiMassCenter.value, p2.M() - cfgResponsePhiMassCenter.value) < cfgResponseDeltaMass.value;
  }

  bool fillSelectedDoublePhiResponse(const GeneratedDoublePhi& gen, const ROOT::Math::PxPyPzEVector& mother, const std::map<ParticleId, ReconstructedKaon>& recoKaons, std::uint64_t)
  {
    // Use the generated daughters for mass and the injected mother for pT.
    const double mg = gen.p4.M();
    const double pg = mother.Pt();
    std::array<KaonVector, 4> raw{};
    std::array<MatchedKaon, 4> matched{};
    for (std::size_t i = 0; i < raw.size(); ++i) {
      const auto found = recoKaons.find(gen.kaons[i / 2][i % 2]);
      if (found == recoKaons.end()) {
        return false;
      }
      const auto& tr = found->second;
      raw[i] = tr.p4;
      matched[i] = {.rec = {tr.p4.Px(), tr.p4.Py(), tr.p4.Pz()}, .gen = tr.gen, .nTPCClusters = tr.nTPCClusters};
    }
    KaonVector parent{};
    bool rawSelected = false;
    if (passesResponseSkim(raw)) {
      const auto p1 = raw[0] + raw[1];
      const auto p2 = raw[2] + raw[3];
      parent = p1 + p2;
      if (passesResponsePair(raw, p1, p2, parent)) {
        if (cfgFillDoublePhiResponse.value) {
          registry.fill(HIST("DoublePhi/Response/Raw/hPhiMassCorrelation"), p1.M(), p2.M(), parent.Pt());
        }
        if (std::hypot(p1.M() - cfgResponsePhiMassCenter.value, p2.M() - cfgResponsePhiMassCenter.value) < cfgResponseDeltaMass.value) {
          rawSelected = true;
          fillDoublePhiResponse(gen, parent, pg);
          if (cfgFillDoublePhiResponse.value) {
            registry.fill(HIST("DoublePhi/Response/Raw/hRec"), mother.M(), pg);
            registry.fill(HIST("DoublePhi/Response/Raw/hMassResponse"), mg, pg, parent.M(), parent.Pt());
            registry.fill(HIST("DoublePhi/Response/Raw/hMassResidual"), mg, pg, parent.M() - mg);
          }
        }
      }
    }
    if (!cfgFillDoublePhiResponse.value) {
      return rawSelected;
    }
    const double sign = 1.;
    std::array<Momentum, 4> means{};
    for (std::size_t i = 0; i < matched.size(); ++i) {
      means[i] = nativeMeanResidual(matched[i], i % 2 == 0);
    }
    // Only four matched tracks; no additional track-combination loops.
    for (int t = 0; t < nTrainingTrials; ++t) {
      const auto& params = responseTrials[t];
      std::array<KaonVector, 4> tuned{}, corr{};
      bool valid = true;
      bool corrValid = true;
      for (std::size_t i = 0; i < matched.size(); ++i) {
        const auto p = trialMomentum(matched[i], params, sign, means[i]);
        if (!passesCalibrationTrack(p)) {
          valid = false;
          break;
        }
        tuned[i] = kaonVector(p);
        const auto c = correctedMomentum(p, params);
        if (!passesCalibrationTrack(c)) {
          corrValid = false;
        } else {
          corr[i] = kaonVector(c);
        }
      }
      if (!valid || !passesResponseSkim(tuned)) {
        continue;
      }
      if (selectedResponse(tuned, parent)) {
        registry.fill(HIST("DoublePhi/Response/hTunedPtTrials"), mg, pg, parent.Pt(), t);
        if (passesAnalysisResponse(parent)) {
          registry.fill(HIST("DoublePhi/Response/hTunedMassTrials"), mg, pg, parent.M(), t);
          registry.fill(HIST("DoublePhi/Response/hTunedResidualTrials"), mg, pg, parent.M() - mg, t);
        }
      }
      if (corrValid && selectedResponse(corr, parent)) {
        registry.fill(HIST("DoublePhi/Response/hCorrectedPtTrials"), mg, pg, parent.Pt(), t);
        if (passesAnalysisResponse(parent)) {
          registry.fill(HIST("DoublePhi/Response/hCorrectedMassTrials"), mg, pg, parent.M(), t);
          registry.fill(HIST("DoublePhi/Response/hCorrectedResidualTrials"), mg, pg, parent.M() - mg, t);
        }
      }
    }
    return rawSelected;
  }

  void fillDoublePhiResponse(const GeneratedDoublePhi& gen, const KaonVector& rec, double ptGen)
  {
    const double ptRec = rec.Pt();
    const double deltaMass = rec.M() - gen.p4.M();
    registry.fill(HIST("DoublePhi/hRecMatchedPtGen"), ptGen);
    registry.fill(HIST("DoublePhi/hRecPt"), ptRec);
    registry.fill(HIST("DoublePhi/hPtResponse"), ptGen, ptRec);
    registry.fill(HIST("DoublePhi/hMassResidualVsPtGen"), ptGen, deltaMass);
    registry.fill(HIST("DoublePhi/pMassResidualVsPtGen"), ptGen, deltaMass);
    if (ptGen > 0.) {
      const double relativePtResidual = (ptRec - ptGen) / ptGen;
      registry.fill(HIST("DoublePhi/hPtRelResidualVsPtGen"), ptGen, relativePtResidual);
      registry.fill(HIST("DoublePhi/pPtRelResidualVsPtGen"), ptGen, relativePtResidual);
    }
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
    if (std::abs(collision.posZ()) >= config.vertexZCut.value) {
      return;
    }
    bool hasInjectedMother = false;
    std::map<ParticleId, ROOT::Math::PxPyPzEVector> generatedMothers;
    for (const auto& particle : mcParticles) {
      if (particle.pdgCode() != kInjectedDoublePhiPdg) {
        continue;
      }
      hasInjectedMother = true;
      // Use the stored mother four-vector without assuming an injected mass.
      const ROOT::Math::PxPyPzEVector mother{particle.px(), particle.py(), particle.pz(), particle.e()};
      if (!passesMotherRapidity(mother.Rapidity())) {
        continue;
      }
      generatedMothers.emplace(particle.globalIndex(), mother);
      registry.fill(HIST("DoublePhi/hGenPt"), mother.Pt());
      if (cfgFillDoublePhiResponse.value) {
        registry.fill(HIST("DoublePhi/Response/hGen"), mother.M(), mother.Pt());
      }
    }
    if (!hasInjectedMother) {
      return;
    }
    registry.fill(HIST("DoublePhi/hEventCounts"), 1);
    if (!generatedMothers.empty()) {
      registry.fill(HIST("DoublePhi/hEventCounts"), 2);
    }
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

      const ReconstructedKaon candidate{.p4 = kaonVector({track.px(), track.py(), track.pz()}), .nTPCClusters = track.tpcNClsFound(), .gen = {mcParticle.px(), mcParticle.py(), mcParticle.pz()}};
      const auto [match, inserted] = recoKaons.try_emplace(particleId, candidate);
      // Resolve duplicate reconstructions by track quality, independently of the 4K mass.
      if (!inserted && candidate.nTPCClusters > match->second.nTPCClusters) {
        match->second = candidate;
      }
    }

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
      const int nMatchedPhis = static_cast<int>(nKaonsFirstPhi == 2) + static_cast<int>(nKaonsSecondPhi == 2);
      registry.fill(HIST("DecayQA/Rec/hMatchedPhisVsKaons"), nMatchedPhis, nKaonsFirstPhi + nKaonsSecondPhi);
      const auto mother = generatedMothers.find(particle.globalIndex());
      if (mother == generatedMothers.end()) {
        continue;
      }
      // Do not overwrite the four-kaon truth vector with the stored mother vector.
      if (cfgFillDoublePhiResponse.value) {
        registry.fill(HIST("DoublePhi/Response/hGen4KForResponse"), candidate.p4.M(), mother->second.Pt());
        registry.fill(HIST("DoublePhi/Response/hMotherMassVs4KMass"), mother->second.M(), candidate.p4.M());
        registry.fill(HIST("DoublePhi/Response/hMotherYVs4KY"), mother->second.Rapidity(), candidate.p4.Rapidity());
      }
      if (fillSelectedDoublePhiResponse(candidate, mother->second, recoKaons, responseHash(static_cast<std::uint64_t>(mcCollision.globalIndex())))) {
        hasReconstructedCandidate = true;
      }
    }
    if (hasReconstructedCandidate) {
      registry.fill(HIST("DoublePhi/hEventCounts"), 3);
    }
  }
  PROCESS_SWITCH(PhiMassShiftStudy, processDoublePhiEfficiency, "Measure injected double-phi acceptance times efficiency and resolution", true);
};

WorkflowSpec defineDataProcessing(ConfigContext const& context)
{
  return WorkflowSpec{adaptAnalysisTask<PhiMassShiftStudy>(context, TaskName{"phimassshiftstudy"})};
}
