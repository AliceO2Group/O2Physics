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

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <numbers>
#include <set>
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

  // Grid convention: id=9*ia+3*ib+is; nominal id=13.
  // 27=independent nominal validation, 28=independent injected validation.
  static constexpr int kCalibrationNominal = 13;
  static constexpr int kCalibrationHoldout = 27;
  static constexpr int kCalibrationInjected = 28;
  static constexpr std::array<double, 3> kScaleGrid{-0.003, 0., 0.003};
  static constexpr std::array<double, 3> kCurvatureGrid{-0.001, 0., 0.001};
  static constexpr std::array<double, 3> kResolutionGrid{0.8, 1., 1.2};
  Configurable<float> cfgCalibrationYMax{"cfgCalibrationYMax", 0.8f, "Maximum absolute phi rapidity for compact calibration"};

  void initPhiMassShiftHistograms()
  {
    const AxisSpec calibMass{480, 0.98, 1.10, "m_{KK} (GeV/c^{2})"};
    const AxisSpec calibPt{std::vector<double>{0., 0.5, 1., 1.5, 2., 3., 4., 5., 7., 9., 12., 16., 24., 50., 100.}, "p_{T,#phi} (GeV/c)"};
    const AxisSpec trialAxis{29, -0.5, 28.5, "Response trial ID"};
    const AxisSpec trackMomentum{std::vector<double>{-100., -50., -30., -20., -15., -12., -10., -8., -6., -5., -4., -3., -2., -1., -0.5, 0., 0.5, 1., 2., 3., 4., 5., 6., 8., 10., 12., 15., 20., 30., 50., 100.}, "Reconstructed kaon momentum (GeV/c)"};
    const AxisSpec momentAxis{5, -0.5, 4.5, "0 count; 1-4 powers of residual"};
    const AxisSpec massResidual{1000, -0.05, 0.05, "m_rec - m_gen (GeV/c^{2})"};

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

  // Empirical forward folding: preserve the actual joint response of both
  // tracks, including non-Gaussian tails, by scaling their measured residuals.
  // kappa is unsigned 1/pT, phi is azimuth, lambda = pz/pT (tan lambda).
  static Momentum trialMomentum(const MatchedKaon& kaon, double a, double b, double s)
  {
    if (a == 0. && b == 0. && s == 1.) {
      return kaon.rec; // exact nominal closure, no numerical round trip
    }
    const double pg = std::hypot(kaon.gen[0], kaon.gen[1]);
    const double pr = std::hypot(kaon.rec[0], kaon.rec[1]);
    if (!(pg > 0. && pr > 0.)) {
      return {};
    }
    const double kg = 1. / pg;
    const double kr = 1. / pr;
    const double k = kg + s * (kr - kg) + a * kg + b;
    if (!(k > 0.) || !std::isfinite(k)) {
      return {};
    }
    const double phig = std::atan2(kaon.gen[1], kaon.gen[0]);
    const double phir = std::atan2(kaon.rec[1], kaon.rec[0]);
    const double phi = phig + s * std::remainder(phir - phig, kTwoPi);
    const double lg = kaon.gen[2] / pg;
    const double lr = kaon.rec[2] / pr;
    const double l = lg + s * (lr - lg);
    const double pt = 1. / k;
    return {pt * std::cos(phi), pt * std::sin(phi), pt * l};
  }

  bool passesCalibrationTrack(const Momentum& p) const
  {
    const double pt = std::hypot(p[0], p[1]);
    if (!(pt >= config.minKaonPt.value && pt <= config.maxKaonPt.value && pt > 0.)) {
      return false;
    }
    return std::abs(std::asinh(p[2] / pt)) < config.trackEtaCut.value;
  }

  bool passesCalibrationPair(const KaonVector& phi) const
  {
    return phi.M() >= 0.98 && phi.M() < 1.10 &&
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
                            const KaonVector& generated, int trial, double a, double b, double s)
  {
    const auto kp = trialMomentum(positive, a, b, s);
    const auto km = trialMomentum(negative, a, b, s);
    if (!passesCalibrationTrack(kp) || !passesCalibrationTrack(km)) {
      return;
    }
    const auto phi = kaonVector(kp) + kaonVector(km);
    if (!passesCalibrationPair(phi)) {
      return;
    }
    registry.fill(HIST("Calibration/hMassTemplates"), phi.M(), phi.Pt(), generated.Pt(), trial);
    const double d = phi.M() - generated.M(); // rec - gen, GeV/c^2
    double w = 1.;
    for (int q = 0; q < 5; ++q) {
      registry.fill(HIST("Calibration/hMassMoments"), phi.Pt(), trial, q, w);
      w *= d;
    }
    fillCalibrationKaonMoments(positive.gen, kp, generated.Pt(), trial);
    fillCalibrationKaonMoments(negative.gen, km, generated.Pt(), trial);
  }

  void fillMatchedPhi(const MatchedKaon& positive, const MatchedKaon& negative, int split)
  {
    const auto rec = kaonVector(positive.rec) + kaonVector(negative.rec);
    const auto gen = kaonVector(positive.gen) + kaonVector(negative.gen);
    // Independent of the narrow signal phi mass selection.
    if (passesCalibrationTrack(positive.rec) && passesCalibrationTrack(negative.rec) &&
        passesCalibrationPair(rec)) {
      registry.fill(HIST("Calibration/hPhiMassVsPt"), rec.M(), rec.Pt());
      registry.fill(HIST("Calibration/hPhiMassResidualVsPt"), rec.Pt(), rec.M() - gen.M());
      registry.fill(HIST("Calibration/hMatchedGenPt"), gen.Pt());
    }

    if (split == 0) {
      for (int ia = 0; ia < 3; ++ia) {
        for (int ib = 0; ib < 3; ++ib) {
          for (int is = 0; is < 3; ++is) {
            const int trial = 9 * ia + 3 * ib + is;
            fillCalibrationTrial(positive, negative, gen, trial,
                                 kScaleGrid[ia], kCurvatureGrid[ib], kResolutionGrid[is]);
          }
        }
      }
    } else {
      fillCalibrationTrial(positive, negative, gen, kCalibrationHoldout, 0., 0., 1.);
      // Off-grid pseudo-data: test whether interpolation/fit recovers the injection.
      fillCalibrationTrial(positive, negative, gen, kCalibrationInjected, 0.0015, -0.0005, 1.1);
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
      if (mcCollision.globalIndex() % 2 == 0) {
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
      fillMatchedPhi(daughters.positive.begin()->second, daughters.negative.begin()->second, mcCollision.globalIndex() % 2);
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

      const ReconstructedKaon candidate{.p4 = kaonVector({track.px(), track.py(), track.pz()}), .nTPCClusters = track.tpcNClsFound()};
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
