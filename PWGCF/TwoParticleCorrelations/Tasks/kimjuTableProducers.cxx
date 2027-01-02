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

/// \file   kimjuTableProducers.cxx
/// \author Jungeol Kim jungeol.kim@cern.ch
/// \since  2026-08-18
/// \brief  Track and Collision Tree table Producer and QA/Efficiency Task matching spectraTOF standards

#include "kimjuTableProducers.h"

using namespace o2;
using namespace o2::track;
using namespace o2::framework;
using namespace o2::framework::expressions;

struct KimjuTableProducers {
  // ------------------------------------------------------------------------------------------------------------------
  // 1. CONFIGURABLE OPTIONS (Defaults matched to verified spectraTOF configuration)
  // ------------------------------------------------------------------------------------------------------------------

  // Event selection configurables
  struct : ConfigurableGroup {
    Configurable<float> cfgCutVertex{"cfgCutVertex", 10.0f, "Accepted z-vertex range in cm"};
    Configurable<int> cfgINELCut{"cfgINELCut", 0, "INEL event selection: 0 no sel, 1 INEL>0, 2 INEL>1"};
    Configurable<bool> askForCustomTVX{"askForCustomTVX", true, "Ask for custom TVX trigger rather than sel8"};
    Configurable<bool> removeITSROFrameBorder{"removeITSROFrameBorder", false, "Remove ITS RO frame border"};
    Configurable<bool> removeNoSameBunchPileup{"removeNoSameBunchPileup", false, "Remove same bunch pileup"};
    Configurable<bool> requireIsGoodZvtxFT0vsPV{"requireIsGoodZvtxFT0vsPV", false, "Require vertex consistency FT0 vs PV"};
    Configurable<bool> requireIsVertexITSTPC{"requireIsVertexITSTPC", false, "Require vertex contributor ITS-TPC"};
    Configurable<bool> removeNoTimeFrameBorder{"removeNoTimeFrameBorder", true, "Remove TimeFrame border"};
    Configurable<bool> requirekIsVertexTOFmatched{"requirekIsVertexTOFmatched", false, "Require vertex TOF matched"};
    Configurable<int> cfgMaxDebugCollisions{"cfgMaxDebugCollisions", -1, "Maximum collisions to process for debug tree (-1 for all)"};
  } evselOptions;

  // Track selection configurables
  struct : ConfigurableGroup {
    Configurable<float> cfgCutEtaMin{"cfgCutEtaMin", -0.9f, "Min eta range for tracks"};
    Configurable<float> cfgCutEtaMax{"cfgCutEtaMax", 0.9f, "Max eta range for tracks"};
    Configurable<float> cfgCutNsigma{"cfgCutNsigma", 100.0f, "nsigma cut range for TPC/TOF PID"};
    Configurable<float> cfgCutdcaZMin{"cfgCutdcaZMin", -0.02f, "Min dcaZ range for tracks in cm"};
    Configurable<float> cfgCutdcaZMax{"cfgCutdcaZMax", 0.02f, "Max dcaZ range for tracks in cm"};
    Configurable<float> cfgCutY{"cfgCutY", 0.3f, "Rapidity range for tracks"};
    Configurable<int> lastRequiredTrdCluster{"lastRequiredTrdCluster", 5, "Last cluster to require in TRD for track selection. -1 does not require any TRD cluster"};
    Configurable<bool> requireTrdOnly{"requireTrdOnly", false, "Require only tracks from TRD"};
    Configurable<bool> requireNoTrd{"requireNoTrd", false, "Require tracks without TRD"};
    Configurable<int> selectEvTime{"selectEvTime", 0, "Select event time flags; 0: any event time, 1: isEvTimeDefined, 2: IsEvTimeTOF, 3: IsEvTimeT0AC, 4: IsEvTimeTOFT0AC, 5: NOT isEvTimeDefined"};
  } trkselOptions;

  // Histogram binning configurables
  struct : ConfigurableGroup {
    ConfigurableAxis binsPt{"binsPt", {VARIABLE_WIDTH, 0.0, 0.1, 0.12, 0.14, 0.16, 0.18, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.2, 3.4, 3.6, 3.8, 4.0, 4.2, 4.4, 4.6, 4.8, 5.0}, "Binning of the pT axis"};
    ConfigurableAxis binsDca{"binsDca", {VARIABLE_WIDTH, -3.0, -2.95, -2.9, -2.85, -2.8, -2.75, -2.7, -2.65, -2.6, -2.55, -2.5, -2.45, -2.4, -2.35, -2.3, -2.25, -2.2, -2.15, -2.1, -2.05, -2.0, -1.975, -1.95, -1.925, -1.9, -1.875, -1.85, -1.825, -1.8, -1.775, -1.75, -1.725, -1.7, -1.675, -1.65, -1.625, -1.6, -1.575, -1.55, -1.525, -1.5, -1.475, -1.45, -1.425, -1.4, -1.375, -1.35, -1.325, -1.3, -1.275, -1.25, -1.225, -1.2, -1.175, -1.15, -1.125, -1.1, -1.075, -1.05, -1.025, -1.0, -0.99, -0.98, -0.97, -0.96, -0.95, -0.94, -0.93, -0.92, -0.91, -0.9, -0.89, -0.88, -0.87, -0.86, -0.85, -0.84, -0.83, -0.82, -0.81, -0.8, -0.79, -0.78, -0.77, -0.76, -0.75, -0.74, -0.73, -0.72, -0.71, -0.7, -0.69, -0.68, -0.67, -0.66, -0.65, -0.64, -0.63, -0.62, -0.61, -0.6, -0.59, -0.58, -0.57, -0.56, -0.55, -0.54, -0.53, -0.52, -0.51, -0.5, -0.49, -0.48, -0.47, -0.46, -0.45, -0.44, -0.43, -0.42, -0.41, -0.4, -0.396, -0.392, -0.388, -0.384, -0.38, -0.376, -0.372, -0.368, -0.364, -0.36, -0.356, -0.352, -0.348, -0.344, -0.34, -0.336, -0.332, -0.328, -0.324, -0.32, -0.316, -0.312, -0.308, -0.304, -0.3, -0.296, -0.292, -0.288, -0.284, -0.28, -0.276, -0.272, -0.268, -0.264, -0.26, -0.256, -0.252, -0.248, -0.244, -0.24, -0.236, -0.232, -0.228, -0.224, -0.22, -0.216, -0.212, -0.208, -0.204, -0.2, -0.198, -0.196, -0.194, -0.192, -0.19, -0.188, -0.186, -0.184, -0.182, -0.18, -0.178, -0.176, -0.174, -0.172, -0.17, -0.168, -0.166, -0.164, -0.162, -0.16, -0.158, -0.156, -0.154, -0.152, -0.15, -0.148, -0.146, -0.144, -0.142, -0.14, -0.138, -0.136, -0.134, -0.132, -0.13, -0.128, -0.126, -0.124, -0.122, -0.12, -0.118, -0.116, -0.114, -0.112, -0.11, -0.108, -0.106, -0.104, -0.102, -0.1, -0.099, -0.098, -0.097, -0.096, -0.095, -0.094, -0.093, -0.092, -0.091, -0.09, -0.089, -0.088, -0.087, -0.086, -0.085, -0.084, -0.083, -0.082, -0.081, -0.08, -0.079, -0.078, -0.077, -0.076, -0.075, -0.074, -0.073, -0.072, -0.071, -0.07, -0.069, -0.068, -0.067, -0.066, -0.065, -0.064, -0.063, -0.062, -0.061, -0.06, -0.059, -0.058, -0.057, -0.056, -0.055, -0.054, -0.053, -0.052, -0.051, -0.05, -0.049, -0.048, -0.047, -0.046, -0.045, -0.044, -0.043, -0.042, -0.041, -0.04, -0.039, -0.038, -0.037, -0.036, -0.035, -0.034, -0.033, -0.032, -0.031, -0.03, -0.029, -0.028, -0.027, -0.026, -0.025, -0.024, -0.023, -0.022, -0.021, -0.02, -0.019, -0.018, -0.017, -0.016, -0.015, -0.014, -0.013, -0.012, -0.011, -0.01, -0.009, -0.008, -0.007, -0.006, -0.005, -0.004, -0.003, -0.002, -0.001, -0.0, 0.001, 0.002, 0.003, 0.004, 0.005, 0.006, 0.007, 0.008, 0.009, 0.01, 0.011, 0.012, 0.013, 0.014, 0.015, 0.016, 0.017, 0.018, 0.019, 0.02, 0.021, 0.022, 0.023, 0.024, 0.025, 0.026, 0.027, 0.028, 0.029, 0.03, 0.031, 0.032, 0.033, 0.034, 0.035, 0.036, 0.037, 0.038, 0.039, 0.04, 0.041, 0.042, 0.043, 0.044, 0.045, 0.046, 0.047, 0.048, 0.049, 0.05, 0.051, 0.052, 0.053, 0.054, 0.055, 0.056, 0.057, 0.058, 0.059, 0.06, 0.061, 0.062, 0.063, 0.064, 0.065, 0.066, 0.067, 0.068, 0.069, 0.07, 0.071, 0.072, 0.073, 0.074, 0.075, 0.076, 0.077, 0.078, 0.079, 0.08, 0.081, 0.082, 0.083, 0.084, 0.085, 0.086, 0.087, 0.088, 0.089, 0.09, 0.091, 0.092, 0.093, 0.094, 0.095, 0.096, 0.097, 0.098, 0.099, 0.1, 0.102, 0.104, 0.106, 0.108, 0.11, 0.112, 0.114, 0.116, 0.118, 0.12, 0.122, 0.124, 0.126, 0.128, 0.13, 0.132, 0.134, 0.136, 0.138, 0.14, 0.142, 0.144, 0.146, 0.148, 0.15, 0.152, 0.154, 0.156, 0.158, 0.16, 0.162, 0.164, 0.166, 0.168, 0.17, 0.172, 0.174, 0.176, 0.178, 0.18, 0.182, 0.184, 0.186, 0.188, 0.19, 0.192, 0.194, 0.196, 0.198, 0.2, 0.204, 0.208, 0.212, 0.216, 0.22, 0.224, 0.228, 0.232, 0.236, 0.24, 0.244, 0.248, 0.252, 0.256, 0.26, 0.264, 0.268, 0.272, 0.276, 0.28, 0.284, 0.288, 0.292, 0.296, 0.3, 0.304, 0.308, 0.312, 0.316, 0.32, 0.324, 0.328, 0.332, 0.336, 0.34, 0.344, 0.348, 0.352, 0.356, 0.36, 0.364, 0.368, 0.372, 0.376, 0.38, 0.384, 0.388, 0.392, 0.396, 0.4, 0.41, 0.42, 0.43, 0.44, 0.45, 0.46, 0.47, 0.48, 0.49, 0.5, 0.51, 0.52, 0.53, 0.54, 0.55, 0.56, 0.57, 0.58, 0.59, 0.6, 0.61, 0.62, 0.63, 0.64, 0.65, 0.66, 0.67, 0.68, 0.69, 0.7, 0.71, 0.72, 0.73, 0.74, 0.75, 0.76, 0.77, 0.78, 0.79, 0.8, 0.81, 0.82, 0.83, 0.84, 0.85, 0.86, 0.87, 0.88, 0.89, 0.9, 0.91, 0.92, 0.93, 0.94, 0.95, 0.96, 0.97, 0.98, 0.99, 1.0, 1.025, 1.05, 1.075, 1.1, 1.125, 1.15, 1.175, 1.2, 1.225, 1.25, 1.275, 1.3, 1.325, 1.35, 1.375, 1.4, 1.425, 1.45, 1.475, 1.5, 1.525, 1.55, 1.575, 1.6, 1.625, 1.65, 1.675, 1.7, 1.725, 1.75, 1.775, 1.8, 1.825, 1.85, 1.875, 1.9, 1.925, 1.95, 1.975, 2.0, 2.05, 2.1, 2.15, 2.2, 2.25, 2.3, 2.35, 2.4, 2.45, 2.5, 2.55, 2.6, 2.65, 2.7, 2.75, 2.8, 2.85, 2.9, 2.95, 3.0}, "Binning of DCA xy axis"};
    ConfigurableAxis binsMultiplicity{"binsMultiplicity", {100, 0, 100}, "Binning for multiplicity / centrality"};
    ConfigurableAxis binsPercentile{"binsPercentile", {0, 0, 0.01, 0.05, 0.1, 0.5, 1, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70, 75, 80, 85, 90, 95, 100}, "Binning for percentiles"};
    ConfigurableAxis binsnsigmaTPC{"binsnsigmaTPC", {200, -10, 10}, "Binning of the nsigma TPC axis"};
    ConfigurableAxis binsnsigmaTOF{"binsnsigmaTOF", {200, -10, 10}, "Binning of the nsigma TOF axis"};
    ConfigurableAxis binsdeltaTPC{"binsdeltaTPC", {100, -500, 500}, "Binning of the delta TPC axis"};
    ConfigurableAxis binsdeltaTOF{"binsdeltaTOF", {100, -5000, 5000}, "Binning of the delta TOF axis"};
  } binsOptions;

  // Multiplicity / Centrality estimator code
  Configurable<int> multiplicityEstimator{"multiplicityEstimator", 9, "Flag for multiplicity estimator: 0 no mult, 8 CentralityFT0C, 9 CentralityFT0M, 10 CentralityFV0A"};

  // Data PID and DCA configurables
  Configurable<bool> enableTPCTOFHistograms{"enableTPCTOFHistograms", true, "Enable TPC TOF histograms"};
  Configurable<bool> enableTPCTOFVsMult{"enableTPCTOFVsMult", true, "Enable TPC TOF vs Multiplicity histograms"};
  Configurable<bool> enableDeltaHistograms{"enableDeltaHistograms", true, "Enable Delta histograms"};
  Configurable<bool> enableDcaGoodEvents{"enableDcaGoodEvents", true, "Enable DCA for good events"};
  Configurable<bool> kaonIsPvContrib{"kaonIsPvContrib", true, "Require Kaon to be PV Contributor"};
  Configurable<float> DcaMaxCombinedSigma{"DcaMaxCombinedSigma", 3.0f, "Max combined TPC+TOF nSigma for pure DCA sample"};
  Configurable<float> DcaTrkPtCut{"DcaTrkPtCut", 0.5f, "Pt threshold below which only TPC nSigma is used for pure DCA"};
  Configurable<float> DcaMaxTPCSigma{"DcaMaxTPCSigma", 3.0f, "Max TPC nSigma for pure DCA sample below threshold"};

  // Custom track cut configurables
  TrackSelection customTrackCuts;
  Configurable<bool> useCustomTrackCuts{"useCustomTrackCuts", false, "Flag to use custom track cuts"};
  Configurable<int> itsPattern{"itsPattern", 0, "0 = Run3ITSibAny, 1 = Run3ITSallAny, 2 = Run3ITSall7Layers, 3 = Run3ITSibTwo"};
  Configurable<bool> requireITS{"requireITS", true, "Require ITS refit"};
  Configurable<bool> requireTPC{"requireTPC", true, "Require TPC refit"};
  Configurable<bool> requireGoldenChi2{"requireGoldenChi2", true, "Require Golden Chi2"};
  Configurable<float> minNCrossedRowsTPC{"minNCrossedRowsTPC", 70.f, "Min crossed rows in TPC"};
  Configurable<float> minNCrossedRowsOverFindableClustersTPC{"minNCrossedRowsOverFindableClustersTPC", 0.8f, "Min ratio crossed rows / findable clusters in TPC"};
  Configurable<float> minChi2PerClusterTPC{"minChi2PerClusterTPC", 0.5f, "Min chi2 per cluster in TPC"};
  Configurable<float> maxChi2PerClusterTPC{"maxChi2PerClusterTPC", 4.f, "Max chi2 per cluster in TPC"};
  Configurable<float> maxChi2PerClusterITS{"maxChi2PerClusterITS", 36.f, "Max chi2 per cluster in ITS"};
  Configurable<float> maxDcaZ{"maxDcaZ", 0.1f, "Max DCA z in cm"};
  Configurable<float> minTPCNClsFound{"minTPCNClsFound", 0.f, "Min found clusters in TPC"};
  Configurable<float> maxDcaXYFactor{"maxDcaXYFactor", 1.f, "Additional cut on the maximum value of the DCA xy (multiplicative factor)"};

  // ------------------------------------------------------------------------------------------------------------------
  // 2. HISTOGRAM REGISTRY & JOINT TABLE ALIASES
  // ------------------------------------------------------------------------------------------------------------------

  HistogramRegistry histos{"Histos", {}, OutputObjHandlingPolicy::AnalysisObject};
  std::shared_ptr<TH2> hMultiplicityvsPercentile;

  // Tables
  using CollisionCandidates = soa::Join<aod::Collisions, aod::EvSels,
                                        aod::PVMults, aod::TPCMults, aod::MultZeqs,
                                        aod::CentFV0As, aod::CentFT0Ms, aod::CentFT0As, aod::CentFT0Cs, aod::FT0Corrected>;
  
  using TrackCandidates = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksCov, aod::TracksDCA, aod::TracksDCACov, aod::TracksDCACov,
                                    aod::TrackSelection, aod::pidEvTimeFlags, aod::TOFEvTime, aod::TOFSignal, aod::pidTOFbeta,
                                    aod::pidTPCFullPi, aod::pidTPCFullKa, aod::pidTPCFullPr, aod::pidTPCFullEl,
                                    aod::pidTOFFullPi, aod::pidTOFFullKa, aod::pidTOFFullPr, aod::pidTOFFullEl>; // Full table for +-10 sigma (8bit int vs 32bit float)

  using CollisionCandidatesMC = soa::Join<CollisionCandidates, aod::McCollisionLabels>;
  using TrackCandidatesMC = soa::Join<TrackCandidates, aod::McTrackLabels>;

  using GenMCCollisions = soa::Join<aod::McCollisions, aod::McCentFT0Ms>;
  using RecoMCCollisions = soa::Join<aod::Collisions, aod::McCollisionLabels, aod::EvSels,
                                     aod::CentFT0As, aod::CentFT0Cs, aod::TPCMults, aod::PVMults, aod::MultZeqs, aod::CentFT0Ms>;

  // PDG Database Service
  Service<o2::framework::O2DatabasePDG> pdgDB;

  // Slice cache
  Preslice<aod::McParticles> perMCCol = aod::mcparticle::mcCollisionId;
  SliceCache cache;

  // Debug event counters
  int mProcessedCols = 0;
  int mProcessedMCCols = 0;
  int mProcessedTrackCols = 0;

  // ------------------------------------------------------------------------------------------------------------------
  // 3. TABLE PRODUCER MEMBERS
  // ------------------------------------------------------------------------------------------------------------------

  Produces<aod::SpRecoColSels> selRecoCols;
  Produces<aod::SpMCColSels> selMcCols;
  Produces<aod::SpTrackSels> selTracks;
  Produces<aod::SpMCTrackSels> selMcTracks;
  Produces<aod::SpMCGenTracks> selMcGenTracks;

  // ------------------------------------------------------------------------------------------------------------------
  // 4. VERIFIED EVENT & TRACK SELECTION HELPERS
  // ------------------------------------------------------------------------------------------------------------------

  template <bool fillHistograms = false, typename CollisionType>
  bool isEventSelected(CollisionType const& collision)
  {
    if constexpr (fillHistograms) {
      histos.fill(HIST("evsel"), 1.f);
      if (collision.isInelGt0()) {
        histos.fill(HIST("evsel"), 2.f);
      }
      if (collision.isInelGt1()) {
        histos.fill(HIST("evsel"), 3.f);
      }
    }

    if (evselOptions.askForCustomTVX) {
      if (!collision.selection_bit(aod::evsel::kIsTriggerTVX)) { // sel8() condition 1 of 3
        return false;
      }
    } else {
      if (!collision.sel8()) { // == kIsTriggerTVX && kNoTimeFrameBorder && kNoITSROFrameBorder
        return false;
      }
    }

    if (evselOptions.requirekIsVertexTOFmatched && !collision.selection_bit(aod::evsel::kIsVertexTOFmatched)) {
      return false;
    }

    if constexpr (fillHistograms) {
      histos.fill(HIST("evsel"), 4.f);
    }

    if (evselOptions.removeITSROFrameBorder && !collision.selection_bit(aod::evsel::kNoITSROFrameBorder)) { // sel8() condition 2 of 3
      return false;
    }
    if constexpr (fillHistograms) {
      histos.fill(HIST("evsel"), 5.f);
    }

    if (evselOptions.removeNoSameBunchPileup && !collision.selection_bit(aod::evsel::kNoSameBunchPileup)) {
      return false;
    }
    if constexpr (fillHistograms) {
      histos.fill(HIST("evsel"), 6.f);
    }

    if (evselOptions.requireIsGoodZvtxFT0vsPV && !collision.selection_bit(aod::evsel::kIsGoodZvtxFT0vsPV)) {
      return false;
    }
    if constexpr (fillHistograms) {
      histos.fill(HIST("evsel"), 7.f);
    }

    if (evselOptions.requireIsVertexITSTPC && !collision.selection_bit(aod::evsel::kIsVertexITSTPC)) {
      return false;
    }
    if constexpr (fillHistograms) {
      histos.fill(HIST("evsel"), 8.f);
    }

    if (evselOptions.removeNoTimeFrameBorder && !collision.selection_bit(aod::evsel::kNoTimeFrameBorder)) { // sel8() condition 3 of 3
      return false;
    }
    if constexpr (fillHistograms) {
      histos.fill(HIST("evsel"), 9.f);
    }

    if constexpr (fillHistograms) {
      histos.fill(HIST("evsel"), 10.f);
      if (collision.isInelGt0()) {
        histos.fill(HIST("evsel"), 11.f);
      }
      if (collision.isInelGt1()) {
        histos.fill(HIST("evsel"), 12.f);
      }
    }

    if (std::abs(collision.posZ()) > evselOptions.cfgCutVertex) {
      return false;
    }

    if constexpr (fillHistograms) {
      histos.fill(HIST("evsel"), 13.f);
      if (collision.isInelGt0()) {
        histos.fill(HIST("evsel"), 14.f);
      } else if (evselOptions.cfgINELCut == 1) {
        return false;
      }
      if (collision.isInelGt1()) {
        histos.fill(HIST("evsel"), 15.f);
      } else if (evselOptions.cfgINELCut == 2) {
        return false;
      }

      histos.fill(HIST("event/vertexz"), collision.posZ());
    } else {
      if (evselOptions.cfgINELCut == 1 && !collision.isInelGt0()) {
        return false;
      }
      if (evselOptions.cfgINELCut == 2 && !collision.isInelGt1()) {
        return false;
      }
    }

    return true;
  }

  template <typename TrackType>
  bool passesCutWoDCA(TrackType const& track) const
  {
    if (useCustomTrackCuts.value) {
      for (int i = 0; i < static_cast<int>(TrackSelection::TrackCuts::kNCuts); i++) {
        if (i == static_cast<int>(TrackSelection::TrackCuts::kDCAxy)) {
          continue;
        }
        if (i == static_cast<int>(TrackSelection::TrackCuts::kDCAz)) {
          continue;
        }
        if (!customTrackCuts.IsSelected(track, static_cast<TrackSelection::TrackCuts>(i))) {
          return false;
        }
      }
      return true;
    }
    return track.isGlobalTrackWoDCA();
  }

  template <bool fillHistograms = false, typename TrackType, typename CollisionType>
  bool isTrackSelected(TrackType const& track, CollisionType const& /*collision*/)
  {
    if constexpr (fillHistograms) {
      histos.fill(HIST("tracksel"), 1);
    }

    // Pseudorapidity Cut
    if (track.eta() < trkselOptions.cfgCutEtaMin || track.eta() > trkselOptions.cfgCutEtaMax) {
      return false;
    }

    // Essential DCAz Pre-filter (Matched with spectraTOF: cfgCutdcaZMin ~ cfgCutdcaZMax)
    if (track.dcaZ() < trkselOptions.cfgCutdcaZMin || track.dcaZ() > trkselOptions.cfgCutdcaZMax) {
      return false;
    }

    if constexpr (fillHistograms) {
      histos.fill(HIST("tracksel"), 2);
    }

    // TPC Chi2 per cluster
    if (track.tpcChi2NCl() < minChi2PerClusterTPC || track.tpcChi2NCl() > maxChi2PerClusterTPC) {
      return false;
    }

    // Global Track without DCA requirement
    if (!passesCutWoDCA(track)) {
      return false;
    }

    if constexpr (fillHistograms) {
      histos.fill(HIST("tracksel"), 3);
      if (track.hasTOF()) {
        histos.fill(HIST("tracksel"), 4);
      }
    }

    return true;
  }

  template <typename TrackType>
  bool passesDCAxyCut(TrackType const& track) const
  {
    if (useCustomTrackCuts.value) {
      for (int i = 0; i < static_cast<int>(TrackSelection::TrackCuts::kNCuts); i++) {
        if (i == static_cast<int>(TrackSelection::TrackCuts::kDCAxy) ||
            i == static_cast<int>(TrackSelection::TrackCuts::kDCAz)) {
          continue;
        }
        if (!customTrackCuts.IsSelected(track, static_cast<TrackSelection::TrackCuts>(i))) {
          return false;
        }
      }
      return (std::abs(track.dcaXY()) <= (maxDcaXYFactor.value * (0.0105f + 0.0350f / std::pow(track.pt(), 1.1f))));
    }
    return track.isGlobalTrack();
  }

  /// \brief Track selection helper for Run 3 Nch,good and baseline correlation analysis
  template <typename TrackType>
  bool checkTJBaseline(TrackType const& track, bool rejectElectron = true) const
  {
    if (track.pt() < 0.3f || std::abs(track.eta()) > 0.8f) {
      return false;
    }
    if (!passesCutWoDCA(track)) {
      return false;
    }
    // Baseline DCA cuts: |DCAxy| < 2.4 cm, |DCAz| < 3.2 cm
    if (std::abs(track.dcaXY()) > 2.4f || std::abs(track.dcaZ()) > 3.2f) {
      return false;
    }
    if (rejectElectron && std::abs(track.tpcNSigmaEl()) < 2.0f) {
      return false;
    }
    return true;
  }

  // Alias for backward compatibility
  /*
  template <typename TrackType>
  bool isPassesDCAxyCut(TrackType const& track) const
  {
    return passesDCAxyCut(track);
  }
  */

  template <typename CollisionType>
  float getMultiplicity(const CollisionType& collision) const
  {
    switch (multiplicityEstimator.value) {
      case 0:
        return 50.f;
      case 8:
        return collision.centFT0C();
      case 9:
        return collision.centFT0M();
      case 10:
        return collision.centFV0A();
      default:
        return collision.centFT0M();
    }
  }

  template <typename CollisionType>
  float getMultiplicityMC(const CollisionType& collision) const
  {
    switch (multiplicityEstimator.value) {
      case 0:
        return 50.f;
      case 9:
        return collision.centFT0M();
      default:
        return collision.centFT0M();
    }
  }

  // ------------------------------------------------------------------------------------------------------------------
  // 4.5 HISTOGRAM FILLING TEMPLATE HELPERS (spectraTOF standard)
  // ------------------------------------------------------------------------------------------------------------------

  template <std::size_t i, typename TrackType, typename ParticleType>
  void fillTrackHistogramsMC(TrackType const& track, ParticleType const& particle, float multiplicity, bool isPhysicalPrimary, int mcProcess, bool passedDCAxy)
  {
    if (particle.pdgCode() != PDGs[i]) {
      return;
    }

    // 1. DCA Separated Histograms (Filled for all tracks passing quality cuts, matching spectraTOF)
    if (!isPhysicalPrimary) {
      if (mcProcess == kPDecay) {
        histos.fill(HIST(hdcaxystr[i]), track.pt(), track.dcaXY());
      } else {
        histos.fill(HIST(hdcaxymat[i]), track.pt(), track.dcaXY());
      }
    } else {
      histos.fill(HIST(hdcaxyprm[i]), track.pt(), track.dcaXY());
    }

    // 2. Tracking Efficiency Numerator (Requires DCAxy cut, matching spectraTOF)
    if (!passedDCAxy) {
      return;
    }

    if (isPhysicalPrimary) {
      histos.fill(HIST(hpt_num_prm[i]), track.pt(), multiplicity);
    }
  }

  template <std::size_t i, typename ParticleType>
  void fillParticleHistogramsMCRecoEvs(ParticleType const& mcParticle, float multiplicity)
  {
    if (mcParticle.pdgCode() != PDGs[i]) {
      return;
    }

    histos.fill(HIST(hpt_den_prm_goodev[i]), mcParticle.pt(), multiplicity);
  }

  template <std::size_t i, typename ParticleType>
  void fillParticleHistogramsMCGenEvs(ParticleType const& mcParticle, float multiplicity)
  {
    if (mcParticle.pdgCode() != PDGs[i]) {
      return;
    }

    histos.fill(HIST(hpt_den_prm[i]), mcParticle.pt(), multiplicity);
  }

  template <std::size_t i, typename TrackType, typename CollisionType>
  void fillParticleHistogramsData(TrackType const& track, CollisionType const& /*collision*/, float multiplicity)
  {
    constexpr int id = i % Np;
    constexpr bool isPos = (i < Np);

    if ((track.sign() > 0) != isPos) {
      return;
    }

    // Supported species in standard TrackCandidates: Electron, Pion, Kaon, Proton
    if constexpr (id != PID::Electron && id != PID::Pion && id != PID::Kaon && id != PID::Proton) {
      return;
    }

    if (std::abs(track.rapidity(PID::getMass(id))) > trkselOptions.cfgCutY) {
      return;
    }

    if constexpr (id == PID::Kaon) {
      if (kaonIsPvContrib.value && !track.isPVContributor()) {
        return;
      }
    }

    // TPC PID nSigma
    float nsigmaTPC = 0.f;
    if constexpr (id == PID::Electron) {
      nsigmaTPC = track.tpcNSigmaEl();
    } else if constexpr (id == PID::Pion) {
      nsigmaTPC = track.tpcNSigmaPi();
    } else if constexpr (id == PID::Kaon) {
      nsigmaTPC = track.tpcNSigmaKa();
    } else if constexpr (id == PID::Proton) {
      nsigmaTPC = track.tpcNSigmaPr();
    }

    // TPC NSigma histogram
    histos.fill(HIST(hnsigmatpc[i]), track.pt(), nsigmaTPC, multiplicity);

    // TOF Part
    if (!track.hasTOF()) {
      return;
    }

    // TOF PID nSigma
    float nsigmaTOF = 0.f;
    if constexpr (id == PID::Electron) {
      nsigmaTOF = track.tofNSigmaEl();
    } else if constexpr (id == PID::Pion) {
      nsigmaTOF = track.tofNSigmaPi();
    } else if constexpr (id == PID::Kaon) {
      nsigmaTOF = track.tofNSigmaKa();
    } else if constexpr (id == PID::Proton) {
      nsigmaTOF = track.tofNSigmaPr();
    }

    // TOF NSigma histogram
    histos.fill(HIST(hnsigmatof[i]), track.pt(), nsigmaTOF, multiplicity);

    // TPC-TOF correlation
    if (enableTPCTOFHistograms.value) {
      histos.fill(HIST(hnsigmatpctof[i]), track.pt(), nsigmaTPC, nsigmaTOF, multiplicity);
    }

    // DCA Pure Sample Selection & Histograms (spectraTOF standard)
    if (enableDcaGoodEvents.value) {
      bool isDCAPureSample = (std::sqrt(nsigmaTOF * nsigmaTOF + nsigmaTPC * nsigmaTPC) < DcaMaxCombinedSigma.value);
      if (track.pt() <= DcaTrkPtCut.value) {
        isDCAPureSample = (std::abs(nsigmaTPC) < DcaMaxTPCSigma.value);
      }
      if (isDCAPureSample) {
        histos.fill(HIST(hdcaxy[i]), track.pt(), track.dcaXY());
        histos.fill(HIST(hdcaz[i]), track.pt(), track.dcaZ());
      }
    }
  }

  // ------------------------------------------------------------------------------------------------------------------
  // 5. INITIALIZATION & HISTOGRAM REGISTRATION
  // ------------------------------------------------------------------------------------------------------------------

  void init(o2::framework::InitContext&)
  {
    if (useCustomTrackCuts.value) {
      LOG(info) << "Initializing custom track cuts for KimjuTableProducers";
      customTrackCuts = getGlobalTrackSelectionRun3ITSMatch(itsPattern.value);
      customTrackCuts.SetRequireITSRefit(requireITS.value);
      customTrackCuts.SetRequireTPCRefit(requireTPC.value);
      customTrackCuts.SetMinNClustersTPC(minTPCNClsFound.value);
      customTrackCuts.SetRequireGoldenChi2(requireGoldenChi2.value);
      customTrackCuts.SetMaxChi2PerClusterTPC(maxChi2PerClusterTPC.value);
      customTrackCuts.SetMaxChi2PerClusterITS(maxChi2PerClusterITS.value);
      customTrackCuts.SetMinNCrossedRowsTPC(minNCrossedRowsTPC.value);
      customTrackCuts.SetMinNCrossedRowsOverFindableClustersTPC(minNCrossedRowsOverFindableClustersTPC.value);
      customTrackCuts.SetMaxDcaXYPtDep([](float /*pt*/) { return 10000.f; });
      customTrackCuts.SetMaxDcaZ(maxDcaZ.value);
      customTrackCuts.print();
    }

    // 1. Diagnostic QA Histograms (Event & Track Selection - Matching spectraTOF standards)
    const AxisSpec vtxZAxis{100, -20, 20, "Vtx_{z} (cm)"};
    histos.add("event/vertexz", "Vertex Z distribution", HistType::kTH1D, {vtxZAxis});

    auto hEvsel = histos.add<TH1>("evsel", "evsel", HistType::kTH1D, {{20, 0.5, 20.5}});
    hEvsel->GetXaxis()->SetBinLabel(1, "Events read");
    hEvsel->GetXaxis()->SetBinLabel(2, "INEL>0 (fraction)");
    hEvsel->GetXaxis()->SetBinLabel(3, "INEL>1 (fraction)");
    hEvsel->GetXaxis()->SetBinLabel(4, "Ev. sel. passed");
    hEvsel->GetXaxis()->SetBinLabel(5, "NoITSROFrameBorder");
    hEvsel->GetXaxis()->SetBinLabel(6, "NoSameBunchPileup");
    hEvsel->GetXaxis()->SetBinLabel(7, "IsGoodZvtxFT0vsPV");
    hEvsel->GetXaxis()->SetBinLabel(8, "IsVertexITSTPC");
    hEvsel->GetXaxis()->SetBinLabel(9, "NoTimeFrameBorder");
    hEvsel->GetXaxis()->SetBinLabel(10, "Quality bits passed");
    hEvsel->GetXaxis()->SetBinLabel(11, "INEL>0 (fraction)");
    hEvsel->GetXaxis()->SetBinLabel(12, "INEL>1 (fraction)");
    hEvsel->GetXaxis()->SetBinLabel(13, "posZ passed");
    hEvsel->GetXaxis()->SetBinLabel(14, evselOptions.cfgINELCut == 1 ? "INEL>0" : "INEL>0 (fraction)");
    hEvsel->GetXaxis()->SetBinLabel(15, evselOptions.cfgINELCut == 2 ? "INEL>1" : "INEL>1 (fraction)");

    auto hTracksel = histos.add<TH1>("tracksel", "Track selection QA", HistType::kTH1D, {{10, 0.5, 10.5}});
    hTracksel->GetXaxis()->SetBinLabel(1, "Inspected");
    hTracksel->GetXaxis()->SetBinLabel(2, "Eta & DCAz passed");
    hTracksel->GetXaxis()->SetBinLabel(3, "Quality passed");
    hTracksel->GetXaxis()->SetBinLabel(4, "Selected");

    hMultiplicityvsPercentile = histos.add<TH2>("Mult/vsPercentile", "Multiplicity vs percentile", HistType::kTH2D, {{150, 0, 150}, {100, 0, 100, "Track multiplicity"}});

    auto hEvTime = histos.add<TH1>("evtime_tof", "Event Time TOF status", HistType::kTH1D, {{10, -0.5, 9.5}});
    hEvTime->GetXaxis()->SetBinLabel(1, "All");
    hEvTime->GetXaxis()->SetBinLabel(2, "Defined");
    hEvTime->GetXaxis()->SetBinLabel(3, "TOF");
    hEvTime->GetXaxis()->SetBinLabel(4, "T0AC");
    hEvTime->GetXaxis()->SetBinLabel(5, "TOFT0AC");

    // 2. Axes Definitions
    const AxisSpec ptAxis{binsOptions.binsPt, "#it{p}_{T} (GeV/#it{c})"};
    const AxisSpec dcaXyAxis{binsOptions.binsDca, "DCA_{xy} (cm)"};
    const AxisSpec dcaZAxis{binsOptions.binsDca, "DCA_{z} (cm)"};
    const AxisSpec multAxis{binsOptions.binsMultiplicity, "Multiplicity / Centrality FT0M (%)"};
    const AxisSpec percentileAxis{binsOptions.binsPercentile, "Multiplicity / Centrality FT0M (%)"};
    const AxisSpec nsigmaTPCAxis{binsOptions.binsnsigmaTPC, "N_{#sigma}^{TPC}"};
    const AxisSpec nsigmaTOFAxis{binsOptions.binsnsigmaTOF, "N_{#sigma}^{TOF}"};
    const AxisSpec deltaTPCAxis{binsOptions.binsdeltaTPC, "#Delta^{TPC}"};
    const AxisSpec deltaTOFAxis{binsOptions.binsdeltaTOF, "#Delta^{TOF}"};

    // Detector hit combination QA
    histos.add("Data/pos/pt/its_tpc_trd_tof", "pos ITS-TPC-TRD-TOF", HistType::kTH1D, {ptAxis});
    histos.add("Data/neg/pt/its_tpc_trd_tof", "neg ITS-TPC-TRD-TOF", HistType::kTH1D, {ptAxis});
    histos.add("Data/pos/pt/its_tpc_tof", "pos ITS-TPC-TOF", HistType::kTH1D, {ptAxis});
    histos.add("Data/neg/pt/its_tpc_tof", "neg ITS-TPC-TOF", HistType::kTH1D, {ptAxis});
    histos.add("Data/pos/pt/its_tpc", "pos ITS-TPC", HistType::kTH1D, {ptAxis});
    histos.add("Data/neg/pt/its_tpc", "neg ITS-TPC", HistType::kTH1D, {ptAxis});
    histos.add("Data/pos/pt/tpc_tof", "pos TPC-TOF", HistType::kTH1D, {ptAxis});
    histos.add("Data/neg/pt/tpc_tof", "neg TPC-TOF", HistType::kTH1D, {ptAxis});
    histos.add("Data/pos/pt/its_tof", "pos ITS-TOF", HistType::kTH1D, {ptAxis});
    histos.add("Data/neg/pt/its_tof", "neg ITS-TOF", HistType::kTH1D, {ptAxis});

    // 3. Data PID/DCA & MC QA Histograms across all 18 channels
    for (int i = 0; i < NpCharge; ++i) {
      // Data PID nSigma
      histos.add(hnsigmatpc[i].data(), pTCharge[i], HistType::kTH3D, {ptAxis, nsigmaTPCAxis, percentileAxis});
      histos.add(hnsigmatof[i].data(), pTCharge[i], HistType::kTH3D, {ptAxis, nsigmaTOFAxis, percentileAxis});

      if (enableTPCTOFHistograms.value) {
        histos.add(hnsigmatpctof[i].data(), pTCharge[i], HistType::kTHnSparseD, {ptAxis, nsigmaTPCAxis, nsigmaTOFAxis, percentileAxis});
      }

      // Data Inclusive DCA Distributions (pt vs dcaXY, pt vs dcaZ)
      histos.add(hdcaxy[i].data(), pTCharge[i], HistType::kTH2D, {ptAxis, dcaXyAxis});
      histos.add(hdcaz[i].data(), pTCharge[i], HistType::kTH2D, {ptAxis, dcaZAxis});

      // MC DCA Separated Distributions (pt vs dcaXY)
      histos.add(hdcaxyprm[i].data(), pTCharge[i], HistType::kTH2D, {ptAxis, dcaXyAxis});
      histos.add(hdcaxymat[i].data(), pTCharge[i], HistType::kTH2D, {ptAxis, dcaXyAxis});
      histos.add(hdcaxystr[i].data(), pTCharge[i], HistType::kTH2D, {ptAxis, dcaXyAxis});

      // MC Tracking Efficiency Distributions (pt vs multiplicity) - spectraTOF Standard (num vs den vs dengoodev)
      histos.add(hpt_num_prm[i].data(), pTCharge[i], HistType::kTH2D, {ptAxis, multAxis});
      histos.add(hpt_den_prm[i].data(), pTCharge[i], HistType::kTH2D, {ptAxis, multAxis});
      histos.add(hpt_den_prm_goodev[i].data(), pTCharge[i], HistType::kTH2D, {ptAxis, multAxis});
    }

    // 4. MC Normalization & Generated Collision QA Histograms (spectraTOF Standard)
    auto hhGenReco = histos.add<TH1>("MC/GenRecoCollisions", "Generated and Reconstructed MC Collisions", HistType::kTH1D, {{10, 0.5, 10.5}});
    hhGenReco->GetXaxis()->SetBinLabel(1, "Collisions generated");
    hhGenReco->GetXaxis()->SetBinLabel(2, "Collisions reconstructed");
    hhGenReco->GetXaxis()->SetBinLabel(3, "INEL>0");
    hhGenReco->GetXaxis()->SetBinLabel(4, "INEL>1");
    hhGenReco->GetXaxis()->SetBinLabel(5, "hasParticleInFT0C && hasParticleInFT0A");

    histos.add("MC/MultiplicityRecoEv", "MC multiplicity", HistType::kTH1D, {multAxis});
    histos.add("MC/Multiplicity", "MC multiplicity", HistType::kTH1D, {multAxis});
    histos.add("MC/MultiplicityMCINELgt0", "MC multiplicity", HistType::kTH1D, {multAxis});
    histos.add("MC/MultiplicityMCINELgt1", "MC multiplicity", HistType::kTH1D, {multAxis});
    histos.add("Vertex/histGenVtxMC", "Generated MC Vertex Z", HistType::kTH1D, {vtxZAxis});

    // 5. TOF Matching Debugging QA Histograms
    histos.add("TOF/hTOFChi2", "TOF matching #chi^{2};#chi^{2}_{TOF};Entries", HistType::kTH1D, {{100, 0, 10}});
    histos.add("TOF/hTOFSignal", "TOF raw signal time;t_{TOF} (ps);Entries", HistType::kTH1D, {{500, 0, 50000}});
    histos.add("TOF/hTOFBeta_vs_Pt", "TOF #beta vs p_{T};p_{T} (GeV/c);#beta", HistType::kTH2D, {ptAxis, {200, 0.2, 1.2}});
    histos.add("TOF/hTOFMissing_EtaPhi", "Tracks without TOF (#eta vs #phi);#eta;#phi (rad)", HistType::kTH2D, {{50, -0.8, 0.8}, {72, 0, 2 * M_PI}});
    histos.add("TOF/hTOFMatched_EtaPhi", "Tracks with TOF (#eta vs #phi);#eta;#phi (rad)", HistType::kTH2D, {{50, -0.8, 0.8}, {72, 0, 2 * M_PI}});

    // 6. Background Contamination & Track Origin QA (for Track Selection validation)
    auto hTrackOrigin = histos.add<TH2>("MC/bkg/hTrackOrigin_vs_Pt", "Track Origin vs p_{T};Origin Category;p_{T} (GeV/c)", HistType::kTH2D, {{6, 0.5, 6.5}, ptAxis});
    hTrackOrigin->GetXaxis()->SetBinLabel(1, "All Selected");
    hTrackOrigin->GetXaxis()->SetBinLabel(2, "Physical Primary");
    hTrackOrigin->GetXaxis()->SetBinLabel(3, "Sec Decay");
    hTrackOrigin->GetXaxis()->SetBinLabel(4, "Sec Material");
    hTrackOrigin->GetXaxis()->SetBinLabel(5, "Fake/Ghost");
    hTrackOrigin->GetXaxis()->SetBinLabel(6, "Pileup Coll");

    histos.add("MC/bkg/h2Rprod_vs_Pt", "Production Radius vs p_{T};p_{T} (GeV/c);R_{prod} (cm)", HistType::kTH2D, {ptAxis, {100, 0, 50}});
    histos.add("MC/bkg/h2MotherPDG_vs_Pt", "Mother PDG vs p_{T};p_{T} (GeV/c);|Mother PDG|", HistType::kTH2D, {ptAxis, {4000, 0, 4000}});
    histos.add("MC/bkg/h2DCAxy_vs_Pt_Primary", "DCA_{xy} vs p_{T} (Primary);p_{T} (GeV/c);DCA_{xy} (cm)", HistType::kTH2D, {ptAxis, dcaXyAxis});
    histos.add("MC/bkg/h2DCAxy_vs_Pt_SecDecay", "DCA_{xy} vs p_{T} (Sec Decay);p_{T} (GeV/c);DCA_{xy} (cm)", HistType::kTH2D, {ptAxis, dcaXyAxis});
    histos.add("MC/bkg/h2DCAxy_vs_Pt_SecMaterial", "DCA_{xy} vs p_{T} (Sec Material);p_{T} (GeV/c);DCA_{xy} (cm)", HistType::kTH2D, {ptAxis, dcaXyAxis});
    histos.add("MC/bkg/h2DCAxy_vs_Pt_Fake", "DCA_{xy} vs p_{T} (Fake/Ghost);p_{T} (GeV/c);DCA_{xy} (cm)", HistType::kTH2D, {ptAxis, dcaXyAxis});

    // 7. Charged Particle Inclusive Tracking Efficiency (Numerator & Denominators for |eta| < 0.8)
    histos.add("MC/ch/num", "Inclusive Charged Primary Reco (|#eta| < 0.8);p_{T} (GeV/c);Multiplicity", HistType::kTH2D, {ptAxis, multAxis});
    histos.add("MC/ch/den", "Inclusive Charged Primary Gen INEL>0 (|#eta| < 0.8);p_{T} (GeV/c);Multiplicity", HistType::kTH2D, {ptAxis, multAxis});
    histos.add("MC/ch/dengoodev", "Inclusive Charged Primary Gen GoodEv (|#eta| < 0.8);p_{T} (GeV/c);Multiplicity", HistType::kTH2D, {ptAxis, multAxis});
    histos.add("Data/ch/pt", "Inclusive Charged Tracks Data (|#eta| < 0.8);p_{T} (GeV/c);Multiplicity", HistType::kTH2D, {ptAxis, multAxis});

    // 8. Single Track Selection Debugging Spectra (for Background contamination & DCA cut optimization)
    // WoDCA Selection (Quality cuts passed, DCAxy uncut)
    histos.add("MC/debug/hPt_reco_WoDCA", "All Reco Tracks (WoDCA);p_{T} (GeV/c);Entries", HistType::kTH1D, {ptAxis});
    histos.add("MC/debug/hPt_truth_all_WoDCA", "All Truth-matched Tracks (WoDCA);p_{T} (GeV/c);Entries", HistType::kTH1D, {ptAxis});
    histos.add("MC/debug/hPt_truth_prim_WoDCA", "MC Truth Physical Primaries (WoDCA);p_{T} (GeV/c);Entries", HistType::kTH1D, {ptAxis});
    histos.add("MC/debug/hPt_truth_secdecay_WoDCA", "MC Truth Sec. Weak Decay (WoDCA);p_{T} (GeV/c);Entries", HistType::kTH1D, {ptAxis});
    histos.add("MC/debug/hPt_truth_secmat_WoDCA", "MC Truth Sec. Material (WoDCA);p_{T} (GeV/c);Entries", HistType::kTH1D, {ptAxis});
    histos.add("MC/debug/hPt_fake_WoDCA", "Fake/Ghost Tracks (WoDCA);p_{T} (GeV/c);Entries", HistType::kTH1D, {ptAxis});

    // WithDCA Selection (Quality cuts + DCAxy + DCAz passed)
    histos.add("MC/debug/hPt_reco_WithDCA", "All Reco Tracks (WithDCA);p_{T} (GeV/c);Entries", HistType::kTH1D, {ptAxis});
    histos.add("MC/debug/hPt_truth_all_WithDCA", "All Truth-matched Tracks (WithDCA);p_{T} (GeV/c);Entries", HistType::kTH1D, {ptAxis});
    histos.add("MC/debug/hPt_truth_prim_WithDCA", "MC Truth Physical Primaries (WithDCA);p_{T} (GeV/c);Entries", HistType::kTH1D, {ptAxis});
    histos.add("MC/debug/hPt_truth_secdecay_WithDCA", "MC Truth Sec. Weak Decay (WithDCA);p_{T} (GeV/c);Entries", HistType::kTH1D, {ptAxis});
    histos.add("MC/debug/hPt_truth_secmat_WithDCA", "MC Truth Sec. Material (WithDCA);p_{T} (GeV/c);Entries", HistType::kTH1D, {ptAxis});
    histos.add("MC/debug/hPt_fake_WithDCA", "Fake/Ghost Tracks (WithDCA);p_{T} (GeV/c);Entries", HistType::kTH1D, {ptAxis});

    // TJBaseline Selection (passesCutWoDCA + pT >= 0.3 + |eta| <= 0.8 + electron rejection)
    histos.add("MC/debug/hPt_reco_TJBaseline", "All Reco Tracks (TJBaseline);p_{T} (GeV/c);Entries", HistType::kTH1D, {ptAxis});
    histos.add("MC/debug/hPt_truth_prim_TJBaseline", "MC Truth Primaries (TJBaseline);p_{T} (GeV/c);Entries", HistType::kTH1D, {ptAxis});

    // DCAxy vs pT before DCA cut (for DCA template fit & cut optimization)
    histos.add("MC/bkg/h2DCAxy_vs_Pt_All_WoDCA", "DCA_{xy} vs p_{T} (All Reco WoDCA);p_{T} (GeV/c);DCA_{xy} (cm)", HistType::kTH2D, {ptAxis, dcaXyAxis});
    histos.add("MC/bkg/h2DCAxy_vs_Pt_Primary_WoDCA", "DCA_{xy} vs p_{T} (Primary WoDCA);p_{T} (GeV/c);DCA_{xy} (cm)", HistType::kTH2D, {ptAxis, dcaXyAxis});
    histos.add("MC/bkg/h2DCAxy_vs_Pt_SecDecay_WoDCA", "DCA_{xy} vs p_{T} (Sec Decay WoDCA);p_{T} (GeV/c);DCA_{xy} (cm)", HistType::kTH2D, {ptAxis, dcaXyAxis});
    histos.add("MC/bkg/h2DCAxy_vs_Pt_SecMaterial_WoDCA", "DCA_{xy} vs p_{T} (Sec Material WoDCA);p_{T} (GeV/c);DCA_{xy} (cm)", HistType::kTH2D, {ptAxis, dcaXyAxis});
    histos.add("MC/bkg/h2DCAxy_vs_Pt_Fake_WoDCA", "DCA_{xy} vs p_{T} (Fake WoDCA);p_{T} (GeV/c);DCA_{xy} (cm)", HistType::kTH2D, {ptAxis, dcaXyAxis});

    // Data Debugging Spectra
    histos.add("Data/debug/hPt_reco_WoDCA", "Data Reco Tracks (WoDCA);p_{T} (GeV/c);Entries", HistType::kTH1D, {ptAxis});
    histos.add("Data/debug/hPt_reco_WithDCA", "Data Reco Tracks (WithDCA);p_{T} (GeV/c);Entries", HistType::kTH1D, {ptAxis});
    histos.add("Data/debug/hPt_reco_TJBaseline", "Data Reco Tracks (TJBaseline);p_{T} (GeV/c);Entries", HistType::kTH1D, {ptAxis});
    histos.add("Data/debug/h2DCAxy_vs_Pt_WoDCA", "Data DCA_{xy} vs p_{T} (WoDCA);p_{T} (GeV/c);DCA_{xy} (cm)", HistType::kTH2D, {ptAxis, dcaXyAxis});

    LOG(info) << "KimjuTableProducers initialized with spectraTOF standard QA, PID, DCA & Tracking Efficiency histograms.";
  }

  // ------------------------------------------------------------------------------------------------------------------
  // 6. PROCESS FUNCTIONS (TABLE PRODUCERS & HISTOGRAM FILLING)
  // ------------------------------------------------------------------------------------------------------------------

  /// \brief Produce SpRecoColSels table and fill event selection QA histograms
  void processCollisionTree(CollisionCandidates::iterator const& collision, aod::BCs const&)
  {
    if (!isEventSelected<true>(collision)) {
      return;
    }
    
    // General
    const int64_t colGlobalIdx = collision.globalIndex();
    const int runNumber = collision.bc().runNumber();

    // Centrality & Multiplicity
    const float centFT0M = collision.centFT0M();
    const float centFT0A = collision.centFT0A();
    const float centFT0C = collision.centFT0C();
    const float centFV0A = collision.centFV0A();
    const int multPV = collision.multNTracksPV();
    const int multTPC = collision.multTPC();

    // Position & Covariance
    const float posX = collision.posX();
    const float posY = collision.posY();
    const float posZ = collision.posZ();
    const float covZZ = collision.covZZ();

    // Event Selection QA Flags
    const bool isTriggerTVX = collision.selection_bit(aod::evsel::kIsTriggerTVX);
    const bool isInelGt0 = collision.isInelGt0();
    const bool noTimeFrameBorder = collision.selection_bit(aod::evsel::kNoTimeFrameBorder);
    const bool noITSROFrameBorder = collision.selection_bit(aod::evsel::kNoITSROFrameBorder);
    const bool noSameBunchPileup = collision.selection_bit(aod::evsel::kNoSameBunchPileup);
    const bool isGoodZvtxFT0vsPV = collision.selection_bit(aod::evsel::kIsGoodZvtxFT0vsPV);
    const bool isVertexITSTPC = collision.selection_bit(aod::evsel::kIsVertexITSTPC);
    const bool isVertexTOFmatched = collision.selection_bit(aod::evsel::kIsVertexTOFmatched);

    // FT0 Precise Collision Time (ps)
    const float t0AC = collision.t0ACValid() ? (collision.t0AC() * 1000.f) : -999.f;
    const float t0Resolution = collision.t0ACValid() ? (collision.t0resolution() * 1000.f) : -999.f;

    if (evselOptions.cfgMaxDebugCollisions.value <= 0 || mProcessedCols < evselOptions.cfgMaxDebugCollisions.value) {
      selRecoCols(colGlobalIdx, collision.bcId(), runNumber,
                  collision.numContrib(), centFT0M, centFT0A, centFT0C, centFV0A, multPV, multTPC,
                  posX, posY, posZ, covZZ,
                  isTriggerTVX, isInelGt0, noTimeFrameBorder, noITSROFrameBorder, noSameBunchPileup,
                  isGoodZvtxFT0vsPV, isVertexITSTPC, isVertexTOFmatched,
                  t0AC, t0Resolution);
      mProcessedCols++;
    }
  }
  PROCESS_SWITCH(KimjuTableProducers, processCollisionTree, "Data/MCReco Collision Tree filling", false);
  
  
  /// \brief Produce SpMCColSels table, MC QA histograms, and fill Tracking Efficiency Denominators (den & dengoodev)
  void processMCCollisionTree(CollisionCandidatesMC const& collisions,
                              aod::McParticles const& mcParticles,
                              GenMCCollisions const& mcCollisions,
                              aod::BCs const& bcs)
  {
    // 1. Event Normalization counters (spectraTOF standard)
    histos.fill(HIST("MC/GenRecoCollisions"), 1.f, mcCollisions.size());
    histos.fill(HIST("MC/GenRecoCollisions"), 2.f, collisions.size());

    const int runNumber = (bcs.size() > 0) ? bcs.iteratorAt(0).runNumber() : (collisions.size() > 0 ? collisions.iteratorAt(0).bc().runNumber() : 0);

    // 1.1 Pre-scan reconstructed collisions to build mapping to MC collisions
    struct MatchedRecoInfo {
      int64_t colGlobalIdx = -1;
      bool isReconstructed = false;
      bool isEventSelected = false;
      float posX = -999.f;
      float posY = -999.f;
      float posZ = -999.f;
      float multiplicity = -1.f;
      bool isInelGt0 = false;
      int numContrib = 0;
    };
    std::unordered_map<int64_t, MatchedRecoInfo> recoByMcId;
    for (const auto& collision : collisions) {
      if (!collision.has_mcCollision()) continue;
      const auto& mcCollision = collision.mcCollision_as<GenMCCollisions>();
      const int64_t mcCollGlobalIdx = mcCollision.globalIndex();
      const int64_t colGlobalIdx = collision.globalIndex();
      const bool isEvSel = isEventSelected<false>(collision);
      const float multiplicity = getMultiplicity(collision);
      const bool isInelGt0 = collision.isInelGt0();
      const int numContrib = collision.numContrib();

      auto& entry = recoByMcId[mcCollGlobalIdx];
      if (!entry.isReconstructed || (!entry.isEventSelected && isEvSel) || (isEvSel == entry.isEventSelected && numContrib > entry.numContrib)) {
        entry.colGlobalIdx = colGlobalIdx;
        entry.isReconstructed = true;
        entry.isEventSelected |= isEvSel;
        entry.posX = collision.posX();
        entry.posY = collision.posY();
        entry.posZ = collision.posZ();
        entry.multiplicity = multiplicity;
        entry.isInelGt0 = isInelGt0;
        entry.numContrib = numContrib;
      } else {
        entry.isEventSelected |= isEvSel;
      }
    }

    // 2. Loop on reconstructed collisions (for dengoodev & Reco QA histograms)
    for (const auto& collision : collisions) {
      if (!collision.has_mcCollision()) continue;
      const auto& mcCollision = collision.mcCollision_as<GenMCCollisions>();
      const bool isEvSel = isEventSelected<false>(collision);
      const float multiplicity = getMultiplicity(collision);

      const auto& particlesInCollision = mcParticles.sliceByCached(aod::mcparticle::mcCollisionId, mcCollision.globalIndex(), cache);

      // Reconstructed Good Event Multiplicity QA
      if (isEvSel) {
        histos.fill(HIST("MC/MultiplicityRecoEv"), multiplicity);
        for (const auto& mcParticle : particlesInCollision) {
          if (!mcParticle.isPhysicalPrimary()) continue;
          if (std::abs(mcParticle.eta()) < 0.8f) {
            auto* pdgInfo = pdgDB->GetParticle(mcParticle.pdgCode());
            if (pdgInfo && std::abs(pdgInfo->Charge()) > 0.f) {
              histos.fill(HIST("MC/ch/dengoodev"), mcParticle.pt(), multiplicity);
            }
          }
          if (std::abs(mcParticle.y()) > trkselOptions.cfgCutY) continue;
          static_for<0, 17>([&](auto i) {
            fillParticleHistogramsMCRecoEvs<i>(mcParticle, multiplicity);
          });
        }
      }
    }

    // 3. Loop on generated collisions (Pure MC Truth events for SpMCColSels Tree, Event Loss & Total Efficiency Denominator: den)
    for (const auto& mcCollision : mcCollisions) {
      const int64_t mcCollGlobalIdx = mcCollision.globalIndex();
      const auto& particlesInCollision = mcParticles.sliceByCached(aod::mcparticle::mcCollisionId, mcCollGlobalIdx, cache);
      const int nGenParticles = static_cast<int>(particlesInCollision.size());
      const bool isMcINELgt0 = o2::pwglf::isINELgt0mc(particlesInCollision, pdgDB);
      const bool isMcINELgt1 = o2::pwglf::isINELgt1mc(particlesInCollision, pdgDB);

      int64_t colGlobalIdx = -1;
      bool isReconstructed = false;
      bool isEvSel = false;
      float posX = -999.f, posY = -999.f, posZ = -999.f;
      float multiplicity = -1.f;
      bool isInelGt0 = false;

      auto it = recoByMcId.find(mcCollGlobalIdx);
      if (it != recoByMcId.end()) {
        colGlobalIdx = it->second.colGlobalIdx;
        isReconstructed = it->second.isReconstructed;
        isEvSel = it->second.isEventSelected;
        posX = it->second.posX;
        posY = it->second.posY;
        posZ = it->second.posZ;
        multiplicity = it->second.multiplicity;
        isInelGt0 = it->second.isInelGt0;
      }

      // Fill SpMCColSels Tree for EVERY MC Collision
      if (evselOptions.cfgMaxDebugCollisions.value <= 0 || mProcessedMCCols < evselOptions.cfgMaxDebugCollisions.value) {
        selMcCols(mcCollGlobalIdx, colGlobalIdx,
                  isReconstructed, isEvSel,
                  runNumber,
                  mcCollision.posX(), mcCollision.posY(), mcCollision.posZ(),
                  posX, posY, posZ,
                  multiplicity, nGenParticles,
                  isInelGt0, isMcINELgt0);
        mProcessedMCCols++;
      }

      histos.fill(HIST("Vertex/histGenVtxMC"), mcCollision.posZ());

      if (std::abs(mcCollision.posZ()) > evselOptions.cfgCutVertex) {
        continue;
      }

      const float multMC = getMultiplicityMC(mcCollision);
      histos.fill(HIST("MC/Multiplicity"), multMC);

      if (evselOptions.cfgINELCut.value == 1) { // INEL>0 selection
        if (!isMcINELgt0) {
          continue;
        }
      }
      histos.fill(HIST("MC/MultiplicityMCINELgt0"), multMC);

      if (evselOptions.cfgINELCut.value == 2) { // INEL>1 selection
        if (!isMcINELgt1) {
          continue;
        }
      }
      histos.fill(HIST("MC/MultiplicityMCINELgt1"), multMC);

      // Total Generated Particles Efficiency Denominator (den)
      for (const auto& mcParticle : particlesInCollision) {
        if (!mcParticle.isPhysicalPrimary()) continue;
        if (std::abs(mcParticle.eta()) < 0.8f) {
          auto* pdgInfo = pdgDB->GetParticle(mcParticle.pdgCode());
          if (pdgInfo && std::abs(pdgInfo->Charge()) > 0.f) {
            histos.fill(HIST("MC/ch/den"), mcParticle.pt(), multMC);
          }
        }
        if (std::abs(mcParticle.y()) > trkselOptions.cfgCutY) continue;
        static_for<0, 17>([&](auto i) {
          fillParticleHistogramsMCGenEvs<i>(mcParticle, multMC);
        });
      }

      if (isMcINELgt0) {
        histos.fill(HIST("MC/GenRecoCollisions"), 3.f);
      }
      if (isMcINELgt1) {
        histos.fill(HIST("MC/GenRecoCollisions"), 4.f);
      }
    }
  }
  PROCESS_SWITCH(KimjuTableProducers, processMCCollisionTree, "MC Collision Truth & Efficiency Denominator filling", false);


  /// \brief Produce SpTrackSels table for Real Data / Reco tracks and fill Data QA/PID/DCA histograms
  void processTrackTree(CollisionCandidates::iterator const& collision,
                        TrackCandidates const& tracks,
                        aod::BCs const&)
  {
    // 1. Event Selection & Event QA
    if (!isEventSelected<false>(collision)) {
      return;
    }

    const float multiplicity = getMultiplicity(collision);
    hMultiplicityvsPercentile->Fill(multiplicity, collision.multNTracksPV());

    const int runNumber = collision.bc().runNumber();
    const auto colGlobalIdx = collision.globalIndex();

    // 2. Pre-scan for Uncorrected Charged Multiplicity (ANA-1318 / Taejun Kim Run 2 Note baseline)
    int multNCh = 0;
    for (const auto& trk : tracks) {
      if (checkTJBaseline(trk)) {
        multNCh++;
      }
    }

    // 3. Track Loop
    for (const auto& track : tracks) {
      // QA histograms (Inspected -> Eta & DCAz -> Quality -> Selected)
      const bool isTrkSelected = isTrackSelected<true>(track, collision);
      
      // Track selections
      if (!passesCutWoDCA(track)) {
        continue;
      }
      if (track.eta() < trkselOptions.cfgCutEtaMin || track.eta() > trkselOptions.cfgCutEtaMax) {
        continue;
      }

      // Detector hit combination QA
      if (track.sign() > 0) {
        if (track.hasITS() && track.hasTPC() && track.hasTRD() && track.hasTOF()) histos.fill(HIST("Data/pos/pt/its_tpc_trd_tof"), track.pt());
        if (track.hasITS() && track.hasTPC() && track.hasTOF()) histos.fill(HIST("Data/pos/pt/its_tpc_tof"), track.pt());
        if (track.hasITS() && track.hasTPC()) histos.fill(HIST("Data/pos/pt/its_tpc"), track.pt());
        if (track.hasTPC() && track.hasTOF()) histos.fill(HIST("Data/pos/pt/tpc_tof"), track.pt());
        if (track.hasITS() && track.hasTOF()) histos.fill(HIST("Data/pos/pt/its_tof"), track.pt());
      } else {
        if (track.hasITS() && track.hasTPC() && track.hasTRD() && track.hasTOF()) histos.fill(HIST("Data/neg/pt/its_tpc_trd_tof"), track.pt());
        if (track.hasITS() && track.hasTPC() && track.hasTOF()) histos.fill(HIST("Data/neg/pt/its_tpc_tof"), track.pt());
        if (track.hasITS() && track.hasTPC()) histos.fill(HIST("Data/neg/pt/its_tpc"), track.pt());
        if (track.hasTPC() && track.hasTOF()) histos.fill(HIST("Data/neg/pt/tpc_tof"), track.pt());
        if (track.hasITS() && track.hasTOF()) histos.fill(HIST("Data/neg/pt/its_tof"), track.pt());
      }

      // TOF Event Time QA
      if (track.hasTOF()) {
        histos.fill(HIST("evtime_tof"), 0.f);
        if (track.isEvTimeDefined()) histos.fill(HIST("evtime_tof"), 1.f);
        if (track.isEvTimeTOF()) histos.fill(HIST("evtime_tof"), 2.f);
        if (track.isEvTimeT0AC()) histos.fill(HIST("evtime_tof"), 3.f);
        if (track.isEvTimeTOFT0AC()) histos.fill(HIST("evtime_tof"), 4.f);

        bool passEvTime = true;
        switch (trkselOptions.selectEvTime) {
          case 1: passEvTime = track.isEvTimeDefined(); break;
          case 2: passEvTime = track.isEvTimeTOF(); break;
          case 3: passEvTime = track.isEvTimeT0AC(); break;
          case 4: passEvTime = track.isEvTimeTOFT0AC(); break;
          case 5: passEvTime = !track.isEvTimeDefined(); break;
          default: passEvTime = true; break;
        }
        if (passEvTime) {
          histos.fill(HIST("evtime_tof"), 5.f);
          if (track.isEvTimeDefined()) histos.fill(HIST("evtime_tof"), 6.f);
          if (track.isEvTimeTOF()) histos.fill(HIST("evtime_tof"), 7.f);
          if (track.isEvTimeT0AC()) histos.fill(HIST("evtime_tof"), 8.f);
          if (track.isEvTimeTOFT0AC()) histos.fill(HIST("evtime_tof"), 9.f);
        }
      }

      // 3. Data PID & DCA Histograms filling across all 18 species/charge channels
      static_for<0, 17>([&](auto i) {
        fillParticleHistogramsData<i>(track, collision, multiplicity);
      });

      // 4. Fill SpTrackSels Table
      const bool passedDCAxy = passesDCAxyCut(track);
      const bool passedDCAz = (track.dcaZ() >= trkselOptions.cfgCutdcaZMin && track.dcaZ() <= trkselOptions.cfgCutdcaZMax);
      const bool isGlobalTrack = track.isGlobalTrack();
      const bool isGlobalTrackWoDCA = passesCutWoDCA(track);

      // TPC PID NSigmas
      const float nsigmaTPCPi = track.tpcNSigmaPi();
      const float nsigmaTPCKa = track.tpcNSigmaKa();
      const float nsigmaTPCPr = track.tpcNSigmaPr();
      const float nsigmaTPCEl = track.tpcNSigmaEl();

      // TOF PID NSigmas
      const float nsigmaTOFPi = track.tofNSigmaPi();
      const float nsigmaTOFKa = track.tofNSigmaKa();
      const float nsigmaTOFPr = track.tofNSigmaPr();
      const float nsigmaTOFEl = track.tofNSigmaEl();

      // Boolean PID flags
      const bool isTPCPi = track.hasTPC() && (std::abs(nsigmaTPCPi) < trkselOptions.cfgCutNsigma);
      const bool isTPCKa = track.hasTPC() && (std::abs(nsigmaTPCKa) < trkselOptions.cfgCutNsigma);
      const bool isTPCPr = track.hasTPC() && (std::abs(nsigmaTPCPr) < trkselOptions.cfgCutNsigma);
      const bool isTPCEl = track.hasTPC() && (std::abs(nsigmaTPCEl) < trkselOptions.cfgCutNsigma);

      const bool isTOFPi = track.hasTOF() && (std::abs(nsigmaTOFPi) < trkselOptions.cfgCutNsigma);
      const bool isTOFKa = track.hasTOF() && (std::abs(nsigmaTOFKa) < trkselOptions.cfgCutNsigma);
      const bool isTOFPr = track.hasTOF() && (std::abs(nsigmaTOFPr) < trkselOptions.cfgCutNsigma);
      const bool isTOFEl = track.hasTOF() && (std::abs(nsigmaTOFEl) < trkselOptions.cfgCutNsigma);

      // Detector raw signals
      const float dedxTPC = track.hasTPC() ? track.tpcSignal() : -999.f;
      const float dedxTOF = track.hasTOF() ? track.tofSignal() : -999.f;
      const float betaTOF = track.hasTOF() ? track.beta()      : -999.f;

      // Pack into 16-bit binned format
      const auto tpcNsigmaStorePi = aod::spectra::packInTable<aod::spectra::binningNSigma>(nsigmaTPCPi);
      const auto tpcNsigmaStoreKa = aod::spectra::packInTable<aod::spectra::binningNSigma>(nsigmaTPCKa);
      const auto tpcNsigmaStorePr = aod::spectra::packInTable<aod::spectra::binningNSigma>(nsigmaTPCPr);
      const auto tpcNsigmaStoreEl = aod::spectra::packInTable<aod::spectra::binningNSigma>(nsigmaTPCEl);

      const auto tofNsigmaStorePi = aod::spectra::packInTable<aod::spectra::binningNSigma>(nsigmaTOFPi);
      const auto tofNsigmaStoreKa = aod::spectra::packInTable<aod::spectra::binningNSigma>(nsigmaTOFKa);
      const auto tofNsigmaStorePr = aod::spectra::packInTable<aod::spectra::binningNSigma>(nsigmaTOFPr);
      const auto tofNsigmaStoreEl = aod::spectra::packInTable<aod::spectra::binningNSigma>(nsigmaTOFEl);

      // Additional Track Quality & Covariance Variables
      const bool isPVContrib = track.isPVContributor();
      const int nCrossedRows = track.tpcNClsCrossedRows();
      const int nFindableCls = track.tpcNClsFindable();
      const float crossedRowsOverFindable = (nFindableCls > 0) ? (static_cast<float>(nCrossedRows) / static_cast<float>(nFindableCls)) : 0.f;
      const uint8_t itsClsMap = track.itsClusterMap();
      const uint8_t trdPattern = track.hasTRD() ? track.trdPattern() : 0;
      const float sigmaDcaXY2 = track.sigmaDcaXY2();
      const float sigmaDcaZ2 = track.sigmaDcaZ2();

      // Additional TOF Precise Timing & Kinematics Variables
      const uint8_t tofEvTimeFlags = track.hasTOF() ? track.tofFlags() : 0;
      const float tofExpMom = track.hasTOF() ? track.tofExpMom() : -999.f;
      const float trackLength = track.length();
      const float tofEvTime = track.hasTOF() ? track.tofEvTime() : -999.f;
      const float tofEvTimeErr = track.hasTOF() ? track.tofEvTimeErr() : -999.f;
      const float tofChi2 = track.hasTOF() ? track.tofChi2() : -999.f;
      const float tofSignal = track.hasTOF() ? track.tofSignal() : -999.f;

      // Fill TOF Matching QA Histograms
      if (track.hasTOF()) {
        histos.fill(HIST("TOF/hTOFChi2"), track.tofChi2());
        histos.fill(HIST("TOF/hTOFSignal"), track.tofSignal());
        histos.fill(HIST("TOF/hTOFBeta_vs_Pt"), track.pt(), track.beta());
        histos.fill(HIST("TOF/hTOFMatched_EtaPhi"), track.eta(), track.phi());
      } else {
        histos.fill(HIST("TOF/hTOFMissing_EtaPhi"), track.eta(), track.phi());
      }

      // Two-Particle Correlation & Inclusive Hadron variables
      const float tpcFracSharedCls = track.tpcFractionSharedCls();
      const bool isTJBaseline = checkTJBaseline(track);

      if (isTrkSelected && std::abs(track.eta()) <= 0.8f) {
        histos.fill(HIST("Data/ch/pt"), track.pt(), multiplicity);
      }

      // Fill Debug Single Track Spectra (Data)
      if (std::abs(track.eta()) <= 0.8f) {
        histos.fill(HIST("Data/debug/hPt_reco_WoDCA"), track.pt());
        histos.fill(HIST("Data/debug/h2DCAxy_vs_Pt_WoDCA"), track.pt(), track.dcaXY());
        if (passedDCAxy && passedDCAz) {
          histos.fill(HIST("Data/debug/hPt_reco_WithDCA"), track.pt());
        }
        if (isTJBaseline) {
          histos.fill(HIST("Data/debug/hPt_reco_TJBaseline"), track.pt());
        }
      }

      // Fill SpTrackSels Table (1st argument colGlobalIdx perfectly matches SpRecoColSels::colGlobalIdx)
      selTracks(colGlobalIdx, runNumber, (track.sign() * track.pt()), track.eta(), track.phi(), betaTOF,
                nCrossedRows, crossedRowsOverFindable,
                track.tpcChi2NCl(), track.tpcNClsFound(), track.itsChi2NCl(), track.itsNCls(), itsClsMap,
                track.dcaXY(), track.dcaZ(), sigmaDcaXY2, sigmaDcaZ2,
                passedDCAxy, passedDCAz, isTrkSelected, isGlobalTrack, isGlobalTrackWoDCA, isPVContrib,
                track.hasITS(), track.hasTPC(), track.hasTOF(), track.hasTRD(),
                trdPattern, tofEvTimeFlags, tofExpMom, trackLength, tofEvTime, tofEvTimeErr,
                isTPCPi, isTPCKa, isTPCPr, isTPCEl, isTOFPi, isTOFKa, isTOFPr, isTOFEl,
                tpcNsigmaStorePi, tpcNsigmaStoreKa, tpcNsigmaStorePr, tpcNsigmaStoreEl,
                tofNsigmaStorePi, tofNsigmaStoreKa, tofNsigmaStorePr, tofNsigmaStoreEl,
                dedxTPC, dedxTOF,
                tofChi2, tofSignal,
                nsigmaTOFPi, nsigmaTOFKa, nsigmaTOFPr,
                nsigmaTPCEl, tpcFracSharedCls, isTJBaseline, multNCh);
    }
  }
  PROCESS_SWITCH(KimjuTableProducers, processTrackTree, "Track Tree filling from AO2D", false);


  /// \brief Produce SpMCTrackSels table, fill separated DCA histograms, and fill Tracking Efficiency (num/dengoodev)
  void processMCTrackTree(CollisionCandidatesMC const& collisions,
                          TrackCandidatesMC const& tracks,
                          aod::McParticles const& mcParticles,
                          GenMCCollisions const& mcCollisions,
                          aod::BCs const& bcs)
  {
    // Pre-scan for Uncorrected Charged Multiplicity per collision (ANA-1318 / Taejun Kim Run 2 Note baseline)
    std::unordered_map<int64_t, int> collMultNCh;
    for (const auto& trk : tracks) {
      if (trk.has_collision() && checkTJBaseline(trk)) {
        collMultNCh[trk.collision_as<CollisionCandidatesMC>().globalIndex()]++;
      }
    }

    // ----------------------------------------------------------------------------------------------------------------
    // Pass 1: Reconstructed Tracks Loop (Fill SpMCTrackSels Table + DCA Separated Histograms + Efficiency Numerator: num)
    // ----------------------------------------------------------------------------------------------------------------
    for (const auto& track : tracks) {
      if (!track.has_collision()) {
        continue;
      }

      const auto& collReco = track.collision_as<CollisionCandidatesMC>();
      if (!isEventSelected<false>(collReco)) {
        continue;
      }

      if (!collReco.has_mcCollision()) {
        continue;
      }

      // Track selection QA histogram filling
      const bool isTrkSelected = isTrackSelected<true>(track, collReco);

      if (!passesCutWoDCA(track)) {
        continue;
      }

      if (track.eta() < trkselOptions.cfgCutEtaMin || track.eta() > trkselOptions.cfgCutEtaMax) {
        continue;
      }

      const bool passedDCAxy = passesDCAxyCut(track);
      const bool passedDCAz = (track.dcaZ() >= trkselOptions.cfgCutdcaZMin && track.dcaZ() <= trkselOptions.cfgCutdcaZMax);
      const bool isGlobalTrack = track.isGlobalTrack();
      const bool isGlobalTrackWoDCA = passesCutWoDCA(track);
      const bool isTJBaseline = checkTJBaseline(track);
      const bool hasMCPart = track.has_mcParticle();
      
      const int runNumber = collReco.bc().runNumber();
      const float multiplicity = getMultiplicity(collReco);
      const int multNCh = collMultNCh[collReco.globalIndex()];

      // TPC PID NSigmas
      const float nsigmaTPCPi = track.tpcNSigmaPi();
      const float nsigmaTPCKa = track.tpcNSigmaKa();
      const float nsigmaTPCPr = track.tpcNSigmaPr();
      const float nsigmaTPCEl = track.tpcNSigmaEl();

      // TOF PID NSigmas
      const float nsigmaTOFPi = track.tofNSigmaPi();
      const float nsigmaTOFKa = track.tofNSigmaKa();
      const float nsigmaTOFPr = track.tofNSigmaPr();
      const float nsigmaTOFEl = track.tofNSigmaEl();

      // Boolean PID flags
      const bool isTPCPi = track.hasTPC() && (std::abs(nsigmaTPCPi) < trkselOptions.cfgCutNsigma);
      const bool isTPCKa = track.hasTPC() && (std::abs(nsigmaTPCKa) < trkselOptions.cfgCutNsigma);
      const bool isTPCPr = track.hasTPC() && (std::abs(nsigmaTPCPr) < trkselOptions.cfgCutNsigma);
      const bool isTPCEl = track.hasTPC() && (std::abs(nsigmaTPCEl) < trkselOptions.cfgCutNsigma);

      const bool isTOFPi = track.hasTOF() && (std::abs(nsigmaTOFPi) < trkselOptions.cfgCutNsigma);
      const bool isTOFKa = track.hasTOF() && (std::abs(nsigmaTOFKa) < trkselOptions.cfgCutNsigma);
      const bool isTOFPr = track.hasTOF() && (std::abs(nsigmaTOFPr) < trkselOptions.cfgCutNsigma);
      const bool isTOFEl = track.hasTOF() && (std::abs(nsigmaTOFEl) < trkselOptions.cfgCutNsigma);

      // Detector raw signals
      const float dedxTPC = track.hasTPC() ? track.tpcSignal() : -999.f;
      const float dedxTOF = track.hasTOF() ? track.tofSignal() : -999.f;
      const float betaTOF = track.hasTOF() ? track.beta()      : -999.f;

      // Pack into 16-bit binned format
      const auto tpcNsigmaStorePi = aod::spectra::packInTable<aod::spectra::binningNSigma>(nsigmaTPCPi);
      const auto tpcNsigmaStoreKa = aod::spectra::packInTable<aod::spectra::binningNSigma>(nsigmaTPCKa);
      const auto tpcNsigmaStorePr = aod::spectra::packInTable<aod::spectra::binningNSigma>(nsigmaTPCPr);
      const auto tpcNsigmaStoreEl = aod::spectra::packInTable<aod::spectra::binningNSigma>(nsigmaTPCEl);

      const auto tofNsigmaStorePi = aod::spectra::packInTable<aod::spectra::binningNSigma>(nsigmaTOFPi);
      const auto tofNsigmaStoreKa = aod::spectra::packInTable<aod::spectra::binningNSigma>(nsigmaTOFKa);
      const auto tofNsigmaStorePr = aod::spectra::packInTable<aod::spectra::binningNSigma>(nsigmaTOFPr);
      const auto tofNsigmaStoreEl = aod::spectra::packInTable<aod::spectra::binningNSigma>(nsigmaTOFEl);

      // Track Quality & TOF Timing Variables (Same as Data)
      const bool isPVContrib = track.isPVContributor();
      const int nCrossedRows = track.tpcNClsCrossedRows();
      const int nFindableCls = track.tpcNClsFindable();
      const float crossedRowsOverFindable = (nFindableCls > 0) ? (static_cast<float>(nCrossedRows) / static_cast<float>(nFindableCls)) : 0.f;
      const uint8_t itsClsMap = track.itsClusterMap();
      const uint8_t trdPattern = track.hasTRD() ? track.trdPattern() : 0;
      const float sigmaDcaXY2 = track.sigmaDcaXY2();
      const float sigmaDcaZ2 = track.sigmaDcaZ2();

      const uint8_t tofEvTimeFlags = track.hasTOF() ? track.tofFlags() : 0;
      const float tofExpMom = track.hasTOF() ? track.tofExpMom() : -999.f;
      const float trackLength = track.length();
      const float tofEvTime = track.hasTOF() ? track.tofEvTime() : -999.f;
      const float tofEvTimeErr = track.hasTOF() ? track.tofEvTimeErr() : -999.f;
      const float tofChi2 = track.hasTOF() ? track.tofChi2() : -999.f;
      const float tofSignal = track.hasTOF() ? track.tofSignal() : -999.f;

      // Fill TOF Matching QA Histograms
      if (track.hasTOF()) {
        histos.fill(HIST("TOF/hTOFChi2"), track.tofChi2());
        histos.fill(HIST("TOF/hTOFSignal"), track.tofSignal());
        histos.fill(HIST("TOF/hTOFBeta_vs_Pt"), track.pt(), track.beta());
        histos.fill(HIST("TOF/hTOFMatched_EtaPhi"), track.eta(), track.phi());
      } else {
        histos.fill(HIST("TOF/hTOFMissing_EtaPhi"), track.eta(), track.phi());
      }

      // Two-Particle Correlation & Inclusive Hadron variables
      const float tpcFracSharedCls = track.tpcFractionSharedCls();

      // ==============================================================================================
      // Debug Single Track Spectra & Background / DCA Study Histograms
      // ==============================================================================================
      if (std::abs(track.eta()) <= 0.8f) {
        // 1. All Reconstructed Tracks (WoDCA selection)
        histos.fill(HIST("MC/debug/hPt_reco_WoDCA"), track.pt());
        if (passedDCAz) {
          histos.fill(HIST("MC/bkg/h2DCAxy_vs_Pt_All_WoDCA"), track.pt(), track.dcaXY());
        }
        if (passedDCAxy && passedDCAz) {
          histos.fill(HIST("MC/debug/hPt_reco_WithDCA"), track.pt());
        }
        if (isTJBaseline) {
          histos.fill(HIST("MC/debug/hPt_reco_TJBaseline"), track.pt());
        }

        // 2. Truth breakdown (Fake vs Primary vs Secondary)
        if (!hasMCPart) {
          histos.fill(HIST("MC/debug/hPt_fake_WoDCA"), track.pt());
          if (passedDCAz) {
            histos.fill(HIST("MC/bkg/h2DCAxy_vs_Pt_Fake_WoDCA"), track.pt(), track.dcaXY());
          }
          if (passedDCAxy && passedDCAz) {
            histos.fill(HIST("MC/debug/hPt_fake_WithDCA"), track.pt());
            histos.fill(HIST("MC/bkg/hTrackOrigin_vs_Pt"), 5.0, track.pt());
            histos.fill(HIST("MC/bkg/h2DCAxy_vs_Pt_Fake"), track.pt(), track.dcaXY());
          }
        } else {
          const auto& particle = track.mcParticle();
          const bool isPhysicalPrimary = particle.isPhysicalPrimary();
          const int mcProcess = particle.getProcess();

          histos.fill(HIST("MC/debug/hPt_truth_all_WoDCA"), track.pt());
          if (passedDCAxy && passedDCAz) {
            histos.fill(HIST("MC/debug/hPt_truth_all_WithDCA"), track.pt());
          }

          if (isPhysicalPrimary) {
            histos.fill(HIST("MC/debug/hPt_truth_prim_WoDCA"), track.pt());
            if (passedDCAz) {
              histos.fill(HIST("MC/bkg/h2DCAxy_vs_Pt_Primary_WoDCA"), track.pt(), track.dcaXY());
            }
            if (passedDCAxy && passedDCAz) {
              histos.fill(HIST("MC/debug/hPt_truth_prim_WithDCA"), track.pt());
              histos.fill(HIST("MC/bkg/hTrackOrigin_vs_Pt"), 2.0, track.pt());
              histos.fill(HIST("MC/bkg/h2DCAxy_vs_Pt_Primary"), track.pt(), track.dcaXY());

              auto* pdgInfo = pdgDB->GetParticle(particle.pdgCode());
              if (pdgInfo && std::abs(pdgInfo->Charge()) > 0.f) {
                histos.fill(HIST("MC/ch/num"), track.pt(), multiplicity);
              }
            }
            if (isTJBaseline) {
              histos.fill(HIST("MC/debug/hPt_truth_prim_TJBaseline"), track.pt());
            }
          } else if (mcProcess == TMCProcess::kPDecay) {
            histos.fill(HIST("MC/debug/hPt_truth_secdecay_WoDCA"), track.pt());
            if (passedDCAz) {
              histos.fill(HIST("MC/bkg/h2DCAxy_vs_Pt_SecDecay_WoDCA"), track.pt(), track.dcaXY());
            }
            if (passedDCAxy && passedDCAz) {
              histos.fill(HIST("MC/debug/hPt_truth_secdecay_WithDCA"), track.pt());
              histos.fill(HIST("MC/bkg/hTrackOrigin_vs_Pt"), 3.0, track.pt());
              histos.fill(HIST("MC/bkg/h2DCAxy_vs_Pt_SecDecay"), track.pt(), track.dcaXY());
              if (particle.has_mothers()) {
                const auto& mcMother = mcParticles.iteratorAt(particle.mothersIds()[0]);
                histos.fill(HIST("MC/bkg/h2MotherPDG_vs_Pt"), track.pt(), static_cast<float>(std::abs(mcMother.pdgCode())));
              }
            }
          } else {
            histos.fill(HIST("MC/debug/hPt_truth_secmat_WoDCA"), track.pt());
            if (passedDCAz) {
              histos.fill(HIST("MC/bkg/h2DCAxy_vs_Pt_SecMaterial_WoDCA"), track.pt(), track.dcaXY());
            }
            if (passedDCAxy && passedDCAz) {
              histos.fill(HIST("MC/debug/hPt_truth_secmat_WithDCA"), track.pt());
              histos.fill(HIST("MC/bkg/hTrackOrigin_vs_Pt"), 4.0, track.pt());
              histos.fill(HIST("MC/bkg/h2DCAxy_vs_Pt_SecMaterial"), track.pt(), track.dcaXY());
            }
          }

          // Production radius and Out-of-bunch Pileup QA
          if (passedDCAxy && passedDCAz) {
            if (!isPhysicalPrimary) {
              const float mcProdRadius = std::sqrt(particle.vx() * particle.vx() + particle.vy() * particle.vy());
              histos.fill(HIST("MC/bkg/h2Rprod_vs_Pt"), track.pt(), mcProdRadius);
            }
            if (collReco.has_mcCollision() && particle.has_mcCollision() &&
                collReco.mcCollisionId() != particle.mcCollisionId()) {
              histos.fill(HIST("MC/bkg/hTrackOrigin_vs_Pt"), 6.0, track.pt());
            } else {
              histos.fill(HIST("MC/bkg/hTrackOrigin_vs_Pt"), 1.0, track.pt());
            }
          }
        }
      }

      // Fake tracks cannot be stored in SpMCTrackSels table without a valid MC particle
      if (!hasMCPart) {
        continue;
      }

      const auto& particle = track.mcParticle();
      const int mcPdgCode = particle.pdgCode();
      const bool isPhysicalPrimary = particle.isPhysicalPrimary();
      const int mcProcess = particle.getProcess();

      // MC Truth Extended Variables
      const float mcPt = particle.pt();
      const float mcEta = particle.eta();
      const float mcPhi = particle.phi();
      const float mcY = particle.y();
      const int mcMotherPID = particle.has_mothers() ? mcParticles.iteratorAt(particle.mothersIds()[0]).pdgCode() : 0;
      const float mcProdRadius = std::sqrt(particle.vx() * particle.vx() + particle.vy() * particle.vy());

      // Fill Separated DCA & Tracking Efficiency Numerator (hpt_num_prm)
      if (std::abs(particle.y()) <= trkselOptions.cfgCutY) {
        static_for<0, 17>([&](auto i) {
          fillTrackHistogramsMC<i>(track, particle, multiplicity, isPhysicalPrimary, mcProcess, passedDCAxy);
        });
      }

      // Fill tree
      selMcTracks(collReco.globalIndex(), particle.globalIndex(), runNumber,
                  (track.sign() * track.pt()), track.eta(), track.phi(), betaTOF,
                  mcPdgCode, mcPt, mcEta, mcPhi, mcY, mcMotherPID, mcProdRadius,
                  nCrossedRows, crossedRowsOverFindable, track.tpcChi2NCl(), track.tpcNClsFound(), track.itsChi2NCl(), track.itsNCls(), itsClsMap,
                  track.dcaXY(), track.dcaZ(), sigmaDcaXY2, sigmaDcaZ2,
                  passedDCAxy, passedDCAz, isTrkSelected, isGlobalTrack, isGlobalTrackWoDCA,
                  isPhysicalPrimary, mcProcess, isPVContrib,
                  track.hasITS(), track.hasTPC(), track.hasTOF(), track.hasTRD(),
                  trdPattern, tofEvTimeFlags, tofExpMom, trackLength, tofEvTime, tofEvTimeErr,
                  isTPCPi, isTPCKa, isTPCPr, isTPCEl,
                  isTOFPi, isTOFKa, isTOFPr, isTOFEl,
                  tpcNsigmaStorePi, tpcNsigmaStoreKa, tpcNsigmaStorePr, tpcNsigmaStoreEl,
                  tofNsigmaStorePi, tofNsigmaStoreKa, tofNsigmaStorePr, tofNsigmaStoreEl,
                  dedxTPC, dedxTOF,
                  tofChi2, tofSignal,
                  nsigmaTOFPi, nsigmaTOFKa, nsigmaTOFPr,
                  nsigmaTPCEl, tpcFracSharedCls, isTJBaseline, multNCh);
    }

    // ----------------------------------------------------------------------------------------------------------------
    // Pass 2: Generated Particles Loop (Fill SpMCGenTracks Table for Tracking & Event Efficiency Denominators)
    // ----------------------------------------------------------------------------------------------------------------
    const int genRunNumber = (bcs.size() > 0) ? bcs.iteratorAt(0).runNumber() : (collisions.size() > 0 ? collisions.iteratorAt(0).bc().runNumber() : 0);

    for (const auto& mcCollision : mcCollisions) {
      const int64_t mcCollGlobalIdx = mcCollision.globalIndex();
      const auto& particlesInCollision = mcParticles.sliceByCached(aod::mcparticle::mcCollisionId, mcCollGlobalIdx, cache);
      for (const auto& mcParticle : particlesInCollision) {
        if (!mcParticle.isPhysicalPrimary()) continue;
        if (std::abs(mcParticle.eta()) > trkselOptions.cfgCutEtaMax) continue;

        auto* pdgInfo = pdgDB->GetParticle(mcParticle.pdgCode());
        if (!pdgInfo || std::abs(pdgInfo->Charge()) <= 0.f) continue;

        // Fill SpMCGenTracks table for primary charged particles with MC Collision ID
        selMcGenTracks(mcCollGlobalIdx, static_cast<int>(mcParticle.globalIndex()), genRunNumber,
                       mcParticle.pdgCode(), mcParticle.pt(), mcParticle.eta(),
                       mcParticle.phi(), mcParticle.y(), true);
      }
    }
  }
  PROCESS_SWITCH(KimjuTableProducers, processMCTrackTree, "MCReco Track Tree filling & QA/Efficiency Histograms", false);
};

// Data processing entrypoint
WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<KimjuTableProducers>(cfgc)};
}
