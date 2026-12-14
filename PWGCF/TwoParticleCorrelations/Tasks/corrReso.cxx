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

/// \file corrReso.cxx
/// \brief Ultra long range correlation using forward FIT detectors and TPC, with focus on resonances
/// \author Thor Jensen (thor.kjaersgaard.jensen@cern.ch)

#include "PWGCF/TwoParticleCorrelations/Core/DihadronContainer.h"
#include "PWGLF/DataModel/LFStrangenessTables.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/CCDB/RCTSelectionFlags.h"
#include "Common/Core/RecoDecay.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/PIDResponseITS.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <DetectorsCommonDataFormats/AlignParam.h>
#include <FT0Base/Geometry.h>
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
#include <Framework/StepTHn.h>
#include <Framework/runDataProcessing.h>
#include <ReconstructionDataFormats/PID.h>

#include <TF1.h>
#include <TFile.h>
#include <TH3.h>
#include <TRandom3.h>

#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::aod::rctsel;
using namespace constants::math;

#define O2_DEFINE_CONFIGURABLE(NAME, TYPE, DEFAULT, HELP) Configurable<TYPE> NAME{#NAME, (DEFAULT), (HELP)}; // NOLINT(bugprone-macro-parentheses)

template <typename T, typename P>
auto readMatrix(Array2D<T> const& mat, P& array)
{
  for (auto i = 0; i < static_cast<int>(mat.rows); ++i) {
    for (auto j = 0; j < static_cast<int>(mat.cols); ++j) {
      array[i][j] = mat(i, j);
    }
  }

  return;
}

static constexpr std::array<std::array<float, 3>, 20> LongArrayFloat = {{{{1.1, 2.1, 3.1}}, {{1.2, 2.2, 3.2}}, {{1.3, 2.3, 3.3}}, {{-1.1, -2.1, -3.1}}, {{-1.2, -2.2, -3.2}}, {{-1.3, -2.3, -3.3}}, {{1.1, 1.1, 1.1}}, {{1.2, 1.2, 1.2}}, {{1.3, 1.3, 1.3}}, {{-1.1, -1.1, -1.1}}, {{-1.2, -1.2, -1.2}}, {{-1.3, -1.3, -1.3}}, {{1.1, 1.1, 1.1}}, {{1.2, 1.2, 1.2}}, {{1.3, 1.3, 1.3}}, {{-1.1, -1.1, -1.1}}, {{-1.2, -1.2, -1.2}}, {{-1.3, -1.3, -1.3}}, {{1.1, 1.1, 1.1}}, {{1.2, 1.2, 1.2}}}};
static constexpr std::array<std::array<int, 3>, 20> LongArrayInt = {{{{1, 2, 3}}, {{1, 2, 3}}, {{1, 2, 3}}, {{0, 0, 0}}, {{0, 0, 0}}, {{0, 0, 0}}, {{1, 1, 1}}, {{1, 1, 1}}, {{1, 1, 1}}, {{0, 0, 0}}, {{0, 0, 0}}, {{0, 0, 0}}, {{1, 1, 1}}, {{1, 1, 1}}, {{1, 1, 1}}, {{0, 0, 0}}, {{0, 0, 0}}, {{0, 0, 0}}, {{1, 1, 1}}, {{1, 1, 1}}}};

struct CorrReso {
  o2::aod::ITSResponse itsResponse;
  Service<ccdb::BasicCCDBManager> ccdb{};

  struct : ConfigurableGroup {
    std::string prefix = "General";
    O2_DEFINE_CONFIGURABLE(cfgQABasic, bool, true, "Enable QA histograms for event and track selection")
    O2_DEFINE_CONFIGURABLE(cfgStrictTrackCounter, bool, false, "Strict track counter for multiplicity correlation cut, counts only tracks that pass all cuts and are used in the correlation")
    O2_DEFINE_CONFIGURABLE(cfgSampleSize, int, 10, "Sample size for mixed event")
    O2_DEFINE_CONFIGURABLE(cfgAnalyzeTPCFT0A, bool, true, "Switch for doing TPC-FT0A correlations")
    O2_DEFINE_CONFIGURABLE(cfgAnalyzeTPCFT0C, bool, true, "Switch for doing TPC-FT0C correlations")
    O2_DEFINE_CONFIGURABLE(cfgMinMixEventNum, int, 5, "Minimum number of events to mix")
    Configurable<std::vector<int>> cfgRunRemoveList{"cfgRunRemoveList", std::vector<int>{-1}, "excluded run numbers"};
    Configurable<std::string> cfgGainEqPath{"cfgGainEqPath", "Analysis/EventPlane/GainEq", "CCDB path for gain equalization constants"};
    Configurable<int> cfgCorrLevel{"cfgCorrLevel", 0, "calibration step: 0 = no corr, 1 = gain corr"};
  } General;

  struct : ConfigurableGroup {
    std::string prefix = "Weights";
    O2_DEFINE_CONFIGURABLE(cfgEfficiency, std::string, "", "CCDB path to efficiency object")
    O2_DEFINE_CONFIGURABLE(cfgEfficiencyNch, std::string, "", "CCDB path to multiplicity dependent efficiency object")
    O2_DEFINE_CONFIGURABLE(cfgUseEventWeights, bool, false, "Use event weights for mixed event")
    O2_DEFINE_CONFIGURABLE(cfgCentralityWeight, std::string, "", "CCDB path to centrality weight object")
    O2_DEFINE_CONFIGURABLE(cfgLocalEfficiency, bool, false, "Use local efficiency object")
    O2_DEFINE_CONFIGURABLE(cfgLocalEfficiencyNch, bool, false, "Use local multiplicity dependent efficiency object")
  } Weights;

  struct : ConfigurableGroup {
    std::string prefix = "TrkSel";
    O2_DEFINE_CONFIGURABLE(cfgGlobalPtMin, float, 0.2f, "minimum accepted track pT")
    O2_DEFINE_CONFIGURABLE(cfgGlobalPtMax, float, 10.0f, "maximum accepted track pT")
    O2_DEFINE_CONFIGURABLE(cfgGlobalEta, float, 0.8f, "Eta cut")
    O2_DEFINE_CONFIGURABLE(cfgGlobalChi2prTPCcls, float, 2.5f, "Maximum chi2 per TPC clusters")
    O2_DEFINE_CONFIGURABLE(cfgGlobalDCAz, float, 2.0f, "Maximum DCA to vertex z")
    Configurable<std::vector<std::string>> cfgTrackCutsDCAxy{"cfgTrackCutsDCAxy", std::vector<std::string>{"[0]*(0.0026+0.005/(x^1.01))", "[0]*(0.0026+0.005/(x^1.01))"}, "Functional form of pt-dependent DCAxy cut"};
    Configurable<std::vector<std::string>> cfgTrackCutsDCAz{"cfgTrackCutsDCAz", std::vector<std::string>{"", ""}, "Functional form of pt-dependent DCAz cut"};
    Configurable<LabeledArray<float>> cfgTrackCuts{"cfgTrackCuts", {LongArrayFloat.front().data(), 10, 2, {"PtMin", "PtMax", "EtaCut", "Chi2PrTpcCls", "TpcCluster", "TpcCrossedRows", "ItsCluster", "DCAz", "DCAzNsigma", "DCAxyNsigma"}, {"General", "SelNch"}}, "Labeled array for track selections"};
  } TrkSel;

  struct : ConfigurableGroup {
    std::string prefix = "EvSel";
    O2_DEFINE_CONFIGURABLE(cfgGlobalCutVertex, float, 10.0f, "Accepted z-vertex range")
    O2_DEFINE_CONFIGURABLE(cfgCutOccupancyHigh, int, 2000, "High cut on TPC occupancy")
    O2_DEFINE_CONFIGURABLE(cfgCutOccupancyLow, int, 0, "Low cut on TPC occupancy")
    O2_DEFINE_CONFIGURABLE(cfgUseAdditionalEventCut, bool, true, "Use additional event cut on mult correlations")
    O2_DEFINE_CONFIGURABLE(cfgMinMultForCorrelations, int, 0, "minimum multiplicity for correlations")
    O2_DEFINE_CONFIGURABLE(cfgMaxMultForCorrelations, int, 20, "maximum multiplicity for correlations")
    O2_DEFINE_CONFIGURABLE(cfgSelCollByNch, bool, true, "Select collisions by Nch or centrality")
    O2_DEFINE_CONFIGURABLE(cfgCentEstimator, int, 0, "0:FT0C; 1:FT0CVariant1; 2:FT0M; 3:FV0A")
    O2_DEFINE_CONFIGURABLE(cfgMinCentForCorrelations, int, 0, "minimum centrality for correlations")
    O2_DEFINE_CONFIGURABLE(cfgMaxCentForCorrelations, int, 20, "maximum centrality for correlations")
    O2_DEFINE_CONFIGURABLE(cfgUseCol2ForMixedEvSel, bool, true, "Use Mult/Cent cut on collision 2 during mixed event")
    O2_DEFINE_CONFIGURABLE(cfgEvSelRCTflags, std::string, "", "keep empty to disable, usage: 'CentralBarrelTracking (CBT)', 'CBT_hadronPID' ")
    Configurable<LabeledArray<int>> cfgUseEventCuts{"cfgUseEventCuts", {LongArrayInt.front().data(), 14, 1, {"Filtered Events", "Sel8", "kNoTimeFrameBorder", "kNoITSROFrameBorder", "kNoSameBunchPileup", "kIsGoodZvtxFT0vsPV", "kNoCollInTimeRangeStandard", "kIsGoodITSLayersAll", "kIsGoodITSLayer0123", "kNoCollInRofStandard", "kNoHighMultCollInPrevRof", "Occupancy", "Multcorrelation", "T0AV0ACut"}, {"EvCuts"}}, "Labeled array (int) for various cuts on resonances"};
  } EvSel;

  struct : ConfigurableGroup {
    std::string prefix = "FuncParas";
    O2_DEFINE_CONFIGURABLE(cfgMultCentHighCutFunction, std::string, "[0] + [1]*x + [2]*x*x + [3]*x*x*x + [4]*x*x*x*x + 10.*([5] + [6]*x + [7]*x*x + [8]*x*x*x + [9]*x*x*x*x)", "Functional for multiplicity correlation cut")
    O2_DEFINE_CONFIGURABLE(cfgMultCentLowCutFunction, std::string, "[0] + [1]*x + [2]*x*x + [3]*x*x*x + [4]*x*x*x*x - 3.*([5] + [6]*x + [7]*x*x + [8]*x*x*x + [9]*x*x*x*x)", "Functional for multiplicity correlation cut")
    O2_DEFINE_CONFIGURABLE(cfgMultT0CCutEnabled, bool, false, "Enable Global multiplicity vs T0C centrality cut")
    Configurable<std::vector<double>> cfgMultT0CCutPars{"cfgMultT0CCutPars", std::vector<double>{143.04, -4.58368, 0.0766055, -0.000727796, 2.86153e-06, 23.3108, -0.36304, 0.00437706, -4.717e-05, 1.98332e-07}, "Global multiplicity vs T0C centrality cut parameter values"};
    O2_DEFINE_CONFIGURABLE(cfgMultPVT0CCutEnabled, bool, false, "Enable PV multiplicity vs T0C centrality cut")
    Configurable<std::vector<double>> cfgMultPVT0CCutPars{"cfgMultPVT0CCutPars", std::vector<double>{195.357, -6.15194, 0.101313, -0.000955828, 3.74793e-06, 30.0326, -0.43322, 0.00476265, -5.11206e-05, 2.13613e-07}, "PV multiplicity vs T0C centrality cut parameter values"};
    O2_DEFINE_CONFIGURABLE(cfgMultMultPVHighCutFunction, std::string, "[0]+[1]*x + 5.*([2]+[3]*x)", "Functional for multiplicity correlation cut")
    O2_DEFINE_CONFIGURABLE(cfgMultMultPVLowCutFunction, std::string, "[0]+[1]*x - 5.*([2]+[3]*x)", "Functional for multiplicity correlation cut")
    O2_DEFINE_CONFIGURABLE(cfgMultGlobalPVCutEnabled, bool, false, "Enable global multiplicity vs PV multiplicity cut")
    Configurable<std::vector<double>> cfgMultGlobalPVCutPars{"cfgMultGlobalPVCutPars", std::vector<double>{-0.140809, 0.734344, 2.77495, 0.0165935}, "PV multiplicity vs T0C centrality cut parameter values"};
    O2_DEFINE_CONFIGURABLE(cfgMultMultV0AHighCutFunction, std::string, "[0] + [1]*x + [2]*x*x + [3]*x*x*x + [4]*x*x*x*x + 4.*([5] + [6]*x + [7]*x*x + [8]*x*x*x + [9]*x*x*x*x)", "Functional for multiplicity correlation cut")
    O2_DEFINE_CONFIGURABLE(cfgMultMultV0ALowCutFunction, std::string, "[0] + [1]*x + [2]*x*x + [3]*x*x*x + [4]*x*x*x*x - 3.*([5] + [6]*x + [7]*x*x + [8]*x*x*x + [9]*x*x*x*x)", "Functional for multiplicity correlation cut")
    O2_DEFINE_CONFIGURABLE(cfgMultMultV0ACutEnabled, bool, false, "Enable global multiplicity vs V0A multiplicity cut")
    Configurable<std::vector<double>> cfgMultMultV0ACutPars{"cfgMultMultV0ACutPars", std::vector<double>{534.893, 184.344, 0.423539, -0.00331436, 5.34622e-06, 871.239, 53.3735, -0.203528, 0.000122758, 5.41027e-07}, "Global multiplicity vs V0A multiplicity cut parameter values"};
    std::vector<double> multT0CCutPars;
    std::vector<double> multPVT0CCutPars;
    std::vector<double> multGlobalPVCutPars;
    std::vector<double> multMultV0ACutPars;
    std::unique_ptr<TF1> fMultPVT0CCutLow = nullptr;
    std::unique_ptr<TF1> fMultPVT0CCutHigh = nullptr;
    std::unique_ptr<TF1> fMultT0CCutLow = nullptr;
    std::unique_ptr<TF1> fMultT0CCutHigh = nullptr;
    std::unique_ptr<TF1> fMultGlobalPVCutLow = nullptr;
    std::unique_ptr<TF1> fMultGlobalPVCutHigh = nullptr;
    std::unique_ptr<TF1> fMultMultV0ACutLow = nullptr;
    std::unique_ptr<TF1> fMultMultV0ACutHigh = nullptr;
    std::unique_ptr<TF1> fT0AV0AMean = nullptr;
    std::unique_ptr<TF1> fT0AV0ASigma = nullptr;
    std::unique_ptr<TF1> fPtDepDCAxy = nullptr;
    std::unique_ptr<TF1> fPtDepDCAxyForNch = nullptr;
    std::unique_ptr<TF1> fPtDepDCAz = nullptr;
    std::unique_ptr<TF1> fPtDepDCAzForNch = nullptr;
    O2_DEFINE_CONFIGURABLE(cfgV0AT0Acut, int, 5, "V0AT0A cut")
  } FuncParas;

  struct : ConfigurableGroup {
    std::string prefix = "PIDConfigs";
    O2_DEFINE_CONFIGURABLE(cfgTofPtCut, float, 0.4f, "Minimum pt to use TOF N-sigma")
    O2_DEFINE_CONFIGURABLE(cfgUseItsPID, bool, false, "Use ITS PID for particle identification")
    O2_DEFINE_CONFIGURABLE(cfgPIDUseRejection, bool, true, "True: use exclusion exclusion criteria for PID determination, false: don't use exclusion")
    Configurable<LabeledArray<float>> nSigmas{"nSigmas", {LongArrayFloat.front().data(), 6, 3, {"UpCut_pi", "UpCut_ka", "UpCut_pr", "LowCut_pi", "LowCut_ka", "LowCut_pr"}, {"TPC", "TOF", "ITS"}}, "Labeled array for n-sigma values for TPC, TOF, ITS for pions, kaons, protons (positive and negative)"};
    O2_DEFINE_CONFIGURABLE(cfgUseOnlyTPC, bool, true, "Use only TPC PID for daughter selection")
    O2_DEFINE_CONFIGURABLE(cfgPIDParticle, int, 0, "4 = kshort, 5 = lambda, 0 for no PID")
    Configurable<LabeledArray<float>> cfgResoCuts{"cfgResoCuts", {LongArrayFloat.front().data(), 16, 2, {"cos_PAs", "massMin", "massMax", "PosTrackPt", "NegTrackPt", "DCAPosToPVMin", "DCANegToPVMin", "Lifetime", "RadiusMin", "RadiusMax", "RapidityMin", "RapidityMax", "ArmPodMinVal", "DCABetDaug", "CompMassRej", "onlyTPCcut"}, {"K0", "Lambda"}}, "Labeled array (float) for various cuts on resonances"};
    Configurable<LabeledArray<int>> cfgResoSwitches{"cfgResoSwitches", {LongArrayInt.front().data(), 10, 2, {"NMassBins", "UseRapidity", "UseDCAtoPV", "UseDCABetDaug", "UseV0Radius", "UseCosPA", "UseProperLifetime", "UseArmPodCut", "UseCompMassRej", "UsePIDdaughters"}, {"K0", "Lambda"}}, "Labeled array (int) for various cuts on resonances"};
  } PIDConfigs;

  SliceCache cache;

  // Axes for general QA
  ConfigurableAxis axisVertex{"axisVertex", {10, -10, 10}, "vertex axis for histograms"};
  ConfigurableAxis axisMult{"axisMult", {10, 0, 100}, "multiplicity axis for QA histograms"};
  ConfigurableAxis axisCent{"axisCent", {100, 0, 100}, "centrality axis for QA histograms"};
  ConfigurableAxis axisEta{"axisEta", {40, -1., 1.}, "eta axis for histograms"};
  ConfigurableAxis axisPhi{"axisPhi", {72, 0.0, constants::math::TwoPI}, "phi axis for histograms"};
  ConfigurableAxis axisPtFiner{"axisPtFiner", {98, 0.2, 10.0}, "pt axis for histograms"};

  // Axes for Correlations
  ConfigurableAxis axisMultForCorr{"axisMultForCorr", {VARIABLE_WIDTH, 0, 5, 10, 20, 50, 100, 150, 200, 300, 500}, "multiplicity axis for correlation histograms"};
  ConfigurableAxis axisCentForCorr{"axisCentForCorr", {VARIABLE_WIDTH, 0, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100}, "centrality axis for correlation histograms"};
  ConfigurableAxis axisDeltaPhi{"axisDeltaPhi", {72, -PIHalf, PIHalf * 3}, "delta phi axis for histograms"};
  ConfigurableAxis axisDeltaEtaTpcFt0a{"axisDeltaEtaTpcFt0a", {32, -5.8, -2.6}, "delta eta axis, -5.8~-2.6 for TPC-FT0A,"};
  ConfigurableAxis axisDeltaEtaTpcFt0c{"axisDeltaEtaTpcFt0c", {32, 1.2, 4.2}, "delta eta axis, 1.2~4.2 for TPC-FT0C"};
  ConfigurableAxis axisVtxMix{"axisVtxMix", {VARIABLE_WIDTH, -10, -9, -8, -7, -6, -5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10}, "vertex axis for mixed event histograms"};
  ConfigurableAxis axisMultMix{"axisMultMix", {VARIABLE_WIDTH, 0, 10, 20, 40, 60, 80, 100, 120, 140, 160, 180, 200, 220, 240, 260}, "multiplicity / centrality axis for mixed event histograms"};
  ConfigurableAxis axisPtTrigger{"axisPtTrigger", {VARIABLE_WIDTH, 0.2, 0.5, 1, 1.5, 2, 3, 4, 6, 10}, "pt trigger axis for histograms"};

  // Axes for long-range correlations QA
  ConfigurableAxis axisAmplitudeFt0{"axisAmplitudeFt0", {5000, 0, 1000}, "FT0A amplitude"};
  ConfigurableAxis axisChannelFt0aAxis{"axisChannelFt0aAxis", {96, 0.0, 96.0}, "FT0A channel"};
  ConfigurableAxis axisChannelFt0cAxis{"axisChannelFt0cAxis", {96, 0.0, 96.0}, "FT0C channel"};

  // Axes for PID QA
  ConfigurableAxis axisNsigmaTPC{"axisNsigmaTPC", {80, -5, 5}, "nsigmaTPC axis"};
  ConfigurableAxis axisNsigmaTOF{"axisNsigmaTOF", {80, -5, 5}, "nsigmaTOF axis"};
  Filter collisionFilter = (nabs(aod::collision::posZ) < EvSel.cfgGlobalCutVertex);
  Filter trackFilter = (nabs(aod::track::eta) < TrkSel.cfgGlobalEta) && (aod::track::pt > TrkSel.cfgGlobalPtMin) && (aod::track::pt < TrkSel.cfgGlobalPtMax) && ((requireGlobalTrackInFilter()) || (aod::track::isGlobalTrackSDD == static_cast<uint8_t>(true))) && (nabs(aod::track::dcaZ) < TrkSel.cfgGlobalDCAz) && (aod::track::tpcChi2NCl < TrkSel.cfgGlobalChi2prTPCcls);

  using FilteredCollisions = soa::Filtered<soa::Join<aod::Collisions, aod::EvSel, aod::CentFT0Cs, aod::CentFT0CVariant1s, aod::CentFT0Ms, aod::CentFV0As, aod::Mults>>;
  using FilteredTracks = soa::Filtered<soa::Join<aod::Tracks, aod::TrackSelection, aod::TracksExtra, aod::TracksDCA, aod::pidTPCFullPi, aod::pidTPCFullKa, aod::pidTPCFullPr, aod::pidTOFbeta, aod::pidTOFFullPi, aod::pidTOFFullKa, aod::pidTOFFullPr>>;
  using V0TrackCandidate = aod::V0Datas;

  // FT0 geometry
  o2::ft0::Geometry ft0Det;
  static constexpr uint64_t Ft0IndexA = 96;
  std::vector<o2::detectors::AlignParam>* offsetFT0 = nullptr;
  std::vector<float> cstFT0RelGain;

  // Corrections
  TH3D* mEfficiency = nullptr;
  TH1D* mEfficiencyNch = nullptr;
  TH1D* mCentralityWeight = nullptr;
  bool correctionsLoaded = false;

  // Define the outputs
  OutputObj<DihadronContainer> sameTpcFt0a{"sameEvent_TPC_FT0A"};
  OutputObj<DihadronContainer> mixedTpcFt0a{"mixedEvent_TPC_FT0A"};
  OutputObj<DihadronContainer> sameTpcFt0c{"sameEvent_TPC_FT0C"};
  OutputObj<DihadronContainer> mixedTpcFt0c{"mixedEvent_TPC_FT0C"};

  HistogramRegistry histos{"histos"};

  // For Labelled array value containers
  std::array<std::array<float, 2>, 10> trackCuts{};
  std::array<std::array<int, 1>, 14> eventCuts{};
  std::array<std::array<float, 3>, 6> nSigmaVals{};
  std::array<std::array<float, 2>, 16> resoCutVals{};
  std::array<std::array<int, 2>, 10> resoSwitchVals{};

  // define global variables
  TRandom3 fRandom{0};

  enum EventType {
    SameEvent = 1,
    MixedEvent = 3
  };

  enum FITIndex {
    IndexFT0A = 0,
    IndexFT0C = 1
  };

  enum PIDIndex {
    UseCharged = 0,
    UsePions,
    UseKaons,
    UseProtons,
    UseK0,
    UseLambda,
  };

  enum PiKpArrayIndex {
    IndexPionUp = 0,
    IndexKaonUp,
    IndexProtonUp,
    IndexPionLow,
    IndexKaonLow,
    IndexProtonLow
  };
  enum DetectorType {
    UseTPC = 0,
    UseTOF,
    UseITS
  };

  enum EventCutTypes {
    FilteredEvents = 0,
    AfterSel8,
    UseNoTimeFrameBorder,
    UseNoITSROFrameBorder,
    UseNoSameBunchPileup,
    UseGoodZvtxFT0vsPV,
    UseNoCollInTimeRangeStandard,
    UseGoodITSLayersAll,
    UseGoodITSLayer0123,
    UseNoCollInRofStandard,
    UseNoHighMultCollInPrevRof,
    UseOccupancy,
    UseMultCorrCut,
    UseT0AV0ACut,
    HaveFT0Cut,
    NumEventCuts
  };

  enum EventCutType {
    EvCut1 = 0,
    NumEvCutTypes = 1
  };

  enum TrackCuts {
    TrkCutPtMin = 0,
    TrkCutPtMax,
    TrkCutEtaCut,
    TrkCutChi2PrTpcCls,
    TrkCutTpcCluster,
    TrkCutTpcCrossedRows,
    TrkCutItsCluster,
    TrkCutDCAz,
    TrkCutDCAzNsigma,
    TrkCutDCAxyNsigma
  };

  enum TrackCutGroup {
    UseGenTrkCuts = 0,
    UseNchSelCuts,
    NumTrackCutTypes
  };
  enum ResoArrayIndex {
    IndexK0 = 0,
    IndexLambda = 1
  };
  enum ResoParticleCuts {
    CutCosPA = 0,
    CutMassMin,
    CutMassMax,
    CutPosTrackPt,
    CutNegTrackPt,
    CutDCAPosToPVMin,
    CutDCANegToPVMin,
    CutLifeTime,
    CutRadiusMin,
    CutRadiusMax,
    CutRapidityMin,
    CutRapidityMax,
    CutArmPodMinVal,
    CutDCABetDaug,
    CutCompMassRej,
    CutOnlyTPC,
    NumParticleCuts
  };
  enum ResoParticleSwitches {
    UseMassBins = 0,
    UseRapidity,
    UseDCAtoPV,
    UseDCABetDaug,
    UseV0Radius,
    UseCosPA,
    UseProperLifetime,
    UseArmPodCut,
    UseCompMassRej,
    UsePIDselectionOnDaughters
  };

  enum ResoSelectionFlags {
    FillCandidate = 0,
    FillDaughterPt,
    FillMassCut,
    FillRapidityCut,
    FillDCAtoPV,
    FillDCABetDaug,
    FillV0Radius,
    FillCosPA,
    FillProperLifetime,
    FillArmPodCut,
    FillCompetingMass,
    FillPIDDaughterTrackSelected
  };

  enum CentEstimators {
    UseCentFT0C = 0,
    UseCentFT0CVariant1,
    UseCentFT0M,
    UseCentFV0A,
    // Count the total number of enum
    NumCentEstimators
  };

  RCTFlagsChecker rctChecker{"CBT"};

  void init(InitContext&)
  {
    // ----------------------------------------------------------------------------------------------------------------------
    // The way the code is initialized, TPC-FT0 correlations are done together
    // ----------------------------------------------------------------------------------------------------------------------

    ccdb->setURL("http://alice-ccdb.cern.ch");
    ccdb->setCaching(true);
    auto now = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
    ccdb->setCreatedNotAfter(now);

    LOGF(info, "Starting init");

    readMatrix(TrkSel.cfgTrackCuts->getData(), trackCuts);
    readMatrix(EvSel.cfgUseEventCuts->getData(), eventCuts);
    readMatrix(PIDConfigs.nSigmas->getData(), nSigmaVals);
    readMatrix(PIDConfigs.cfgResoCuts->getData(), resoCutVals);
    readMatrix(PIDConfigs.cfgResoSwitches->getData(), resoSwitchVals);

    if (PIDConfigs.cfgPIDParticle < UseK0) {
      LOGF(fatal, "The input number does not correspond to any particle");
      return;
    }

    // Creating mass axis depending on particle - 4 = kshort, 5 = lambda, 6 = phi
    AxisSpec axisInvMass = {10, 0, 1, "mass"};
    if (PIDConfigs.cfgPIDParticle == UseK0) {
      const auto bins = resoSwitchVals[UseMassBins][IndexK0];
      const auto min = resoCutVals[CutMassMin][IndexK0];
      const auto max = resoCutVals[CutMassMax][IndexK0];

      axisInvMass = {bins, min, max, "M_{#pi^{+}#pi^{-}} (GeV/c^{2})"};
    }
    if (PIDConfigs.cfgPIDParticle == UseLambda) {
      const auto bins = resoSwitchVals[UseMassBins][IndexLambda];
      const auto min = resoCutVals[CutMassMin][IndexLambda];
      const auto max = resoCutVals[CutMassMax][IndexLambda];

      axisInvMass = {bins, min, max, "M_{p#pi} (GeV/c^{2})"};
    }

    // Set the sample axis
    auto maxSample = static_cast<double>(General.cfgSampleSize);
    AxisSpec axisSample{General.cfgSampleSize, 0, maxSample, "Sample"};

    // Choose if it is Nch selection or Centrality selection
    AxisSpec axisEventClass = {axisMultForCorr, "N_{ch}"};

    if (!EvSel.cfgSelCollByNch) {
      axisEventClass = {axisCentForCorr, "Centrality"};
    }

    if (PIDConfigs.cfgPIDParticle == UseK0) { // For K0
      histos.add("PiPlusTPC_K0", "", {HistType::kTH2D, {{axisPtFiner, axisNsigmaTPC}}});
      histos.add("PiMinusTPC_K0", "", {HistType::kTH2D, {{axisPtFiner, axisNsigmaTPC}}});
      histos.add("PiPlusTOF_K0", "", {HistType::kTH2D, {{axisPtFiner, axisNsigmaTOF}}});
      histos.add("PiMinusTOF_K0", "", {HistType::kTH2D, {{axisPtFiner, axisNsigmaTOF}}});
      histos.add("hK0Phi", "", {HistType::kTH1D, {axisPhi}});
      histos.add("hK0Rap", "", {HistType::kTH1D, {axisEta}});
      histos.add("hK0Eta", "", {HistType::kTH1D, {axisEta}});

      histos.add("hK0Count", "Number of K0;; Count", {HistType::kTH1D, {{12, -0.5, 11.5}}});
      histos.get<TH1>(HIST("hK0Count"))->GetXaxis()->SetBinLabel(FillCandidate + 1, "K0 candidates");
      histos.get<TH1>(HIST("hK0Count"))->GetXaxis()->SetBinLabel(FillDaughterPt + 1, "Daughter pt");
      histos.get<TH1>(HIST("hK0Count"))->GetXaxis()->SetBinLabel(FillMassCut + 1, "Mass cut");
      histos.get<TH1>(HIST("hK0Count"))->GetXaxis()->SetBinLabel(FillRapidityCut + 1, "Rapidity cut");
      histos.get<TH1>(HIST("hK0Count"))->GetXaxis()->SetBinLabel(FillDCAtoPV + 1, "DCA to PV");
      histos.get<TH1>(HIST("hK0Count"))->GetXaxis()->SetBinLabel(FillDCABetDaug + 1, "DCA between daughters");
      histos.get<TH1>(HIST("hK0Count"))->GetXaxis()->SetBinLabel(FillV0Radius + 1, "V0radius");
      histos.get<TH1>(HIST("hK0Count"))->GetXaxis()->SetBinLabel(FillCosPA + 1, "CosPA");
      histos.get<TH1>(HIST("hK0Count"))->GetXaxis()->SetBinLabel(FillProperLifetime + 1, "Proper lifetime");
      histos.get<TH1>(HIST("hK0Count"))->GetXaxis()->SetBinLabel(FillArmPodCut + 1, "ArmenterosPod");
      histos.get<TH1>(HIST("hK0Count"))->GetXaxis()->SetBinLabel(FillCompetingMass + 1, "CompetingMassRejection");
      histos.get<TH1>(HIST("hK0Count"))->GetXaxis()->SetBinLabel(FillPIDDaughterTrackSelected + 1, "Daughter track selection");
    }

    if (PIDConfigs.cfgPIDParticle == UseLambda) { // For Lambda
      histos.add("PrPlusTPC_La", "", {HistType::kTH2D, {{axisPtFiner, axisNsigmaTPC}}});
      histos.add("PiMinusTPC_La", "", {HistType::kTH2D, {{axisPtFiner, axisNsigmaTPC}}});
      histos.add("PrPlusTOF_La", "", {HistType::kTH2D, {{axisPtFiner, axisNsigmaTOF}}});
      histos.add("PiMinusTOF_La", "", {HistType::kTH2D, {{axisPtFiner, axisNsigmaTOF}}});

      histos.add("PrMinusTPC_Al", "", {HistType::kTH2D, {{axisPtFiner, axisNsigmaTPC}}});
      histos.add("PiPlusTPC_Al", "", {HistType::kTH2D, {{axisPtFiner, axisNsigmaTPC}}});
      histos.add("PrMinusTOF_Al", "", {HistType::kTH2D, {{axisPtFiner, axisNsigmaTOF}}});
      histos.add("PiPlusTOF_Al", "", {HistType::kTH2D, {{axisPtFiner, axisNsigmaTOF}}});

      histos.add("hLambdaPhi", "", {HistType::kTH1D, {axisPhi}});
      histos.add("hLambdaRap", "", {HistType::kTH1D, {axisEta}});
      histos.add("hLambdaEta", "", {HistType::kTH1D, {axisEta}});

      histos.add("hLambdaCount", "Number of Lambda;; Count", {HistType::kTH1D, {{12, -0.5, 11.5}}});
      histos.get<TH1>(HIST("hLambdaCount"))->GetXaxis()->SetBinLabel(FillCandidate + 1, "Lambda candidates");
      histos.get<TH1>(HIST("hLambdaCount"))->GetXaxis()->SetBinLabel(FillDaughterPt + 1, "Daughter pt");
      histos.get<TH1>(HIST("hLambdaCount"))->GetXaxis()->SetBinLabel(FillMassCut + 1, "Mass cut");
      histos.get<TH1>(HIST("hLambdaCount"))->GetXaxis()->SetBinLabel(FillRapidityCut + 1, "Rapidity cut");
      histos.get<TH1>(HIST("hLambdaCount"))->GetXaxis()->SetBinLabel(FillDCAtoPV + 1, "DCA to PV");
      histos.get<TH1>(HIST("hLambdaCount"))->GetXaxis()->SetBinLabel(FillDCABetDaug + 1, "DCA between daughters");
      histos.get<TH1>(HIST("hLambdaCount"))->GetXaxis()->SetBinLabel(FillV0Radius + 1, "V0radius");
      histos.get<TH1>(HIST("hLambdaCount"))->GetXaxis()->SetBinLabel(FillCosPA + 1, "CosPA");
      histos.get<TH1>(HIST("hLambdaCount"))->GetXaxis()->SetBinLabel(FillProperLifetime + 1, "Proper lifetime");
      histos.get<TH1>(HIST("hLambdaCount"))->GetXaxis()->SetBinLabel(FillArmPodCut + 1, "ArmenterosPod");
      histos.get<TH1>(HIST("hLambdaCount"))->GetXaxis()->SetBinLabel(FillCompetingMass + 1, "CompetingMassRejection");
      histos.get<TH1>(HIST("hLambdaCount"))->GetXaxis()->SetBinLabel(FillPIDDaughterTrackSelected + 1, "Daughter track selection");
    }

    histos.add("hEventCountRct", "Number of Event;; Count", {HistType::kTH1D, {{2, 0, 2}}});
    histos.get<TH1>(HIST("hEventCountRct"))->GetXaxis()->SetBinLabel(1, "rct fail");
    histos.get<TH1>(HIST("hEventCountRct"))->GetXaxis()->SetBinLabel(2, "rct pass");
    histos.add("hEventCount", "Number of Event;; Count", {HistType::kTH1D, {{15, -0.5, 14.5}}});
    histos.get<TH1>(HIST("hEventCount"))->GetXaxis()->SetBinLabel(FilteredEvents + 1, "Filtered events");
    histos.get<TH1>(HIST("hEventCount"))->GetXaxis()->SetBinLabel(AfterSel8 + 1, "After sel8");
    histos.get<TH1>(HIST("hEventCount"))->GetXaxis()->SetBinLabel(UseNoTimeFrameBorder + 1, "kNoTimeFrameBorder");
    histos.get<TH1>(HIST("hEventCount"))->GetXaxis()->SetBinLabel(UseNoITSROFrameBorder + 1, "kNoITSROFrameBorder");
    histos.get<TH1>(HIST("hEventCount"))->GetXaxis()->SetBinLabel(UseNoSameBunchPileup + 1, "kNoSameBunchPileup");
    histos.get<TH1>(HIST("hEventCount"))->GetXaxis()->SetBinLabel(UseGoodZvtxFT0vsPV + 1, "kIsGoodZvtxFT0vsPV");
    histos.get<TH1>(HIST("hEventCount"))->GetXaxis()->SetBinLabel(UseNoCollInTimeRangeStandard + 1, "kNoCollInTimeRangeStandard");
    histos.get<TH1>(HIST("hEventCount"))->GetXaxis()->SetBinLabel(UseGoodITSLayersAll + 1, "kIsGoodITSLayersAll");
    histos.get<TH1>(HIST("hEventCount"))->GetXaxis()->SetBinLabel(UseGoodITSLayer0123 + 1, "kIsGoodITSLayer0123");
    histos.get<TH1>(HIST("hEventCount"))->GetXaxis()->SetBinLabel(UseNoCollInRofStandard + 1, "kNoCollInRofStandard");
    histos.get<TH1>(HIST("hEventCount"))->GetXaxis()->SetBinLabel(UseNoHighMultCollInPrevRof + 1, "kNoHighMultCollInPrevRof");
    histos.get<TH1>(HIST("hEventCount"))->GetXaxis()->SetBinLabel(UseOccupancy + 1, "Occupancy Cut");
    histos.get<TH1>(HIST("hEventCount"))->GetXaxis()->SetBinLabel(UseMultCorrCut + 1, "MultCorrelation Cut");
    histos.get<TH1>(HIST("hEventCount"))->GetXaxis()->SetBinLabel(UseT0AV0ACut + 1, "T0AV0A cut");
    histos.get<TH1>(HIST("hEventCount"))->GetXaxis()->SetBinLabel(HaveFT0Cut + 1, "Event has FT0 cut");

    if (General.cfgQABasic) {
      histos.add("hPassedEventSelection", "Number of Event;; Count", {HistType::kTH1D, {{12, -0.5, 11.5}}});
      histos.get<TH1>(HIST("hPassedEventSelection"))->GetXaxis()->SetBinLabel(FilteredEvents + 1, "Filtered events");
      histos.get<TH1>(HIST("hPassedEventSelection"))->GetXaxis()->SetBinLabel(AfterSel8 + 1, "After sel8");
      histos.get<TH1>(HIST("hPassedEventSelection"))->GetXaxis()->SetBinLabel(UseNoTimeFrameBorder + 1, "kNoTimeFrameBorder");
      histos.get<TH1>(HIST("hPassedEventSelection"))->GetXaxis()->SetBinLabel(UseNoITSROFrameBorder + 1, "kNoITSROFrameBorder");
      histos.get<TH1>(HIST("hPassedEventSelection"))->GetXaxis()->SetBinLabel(UseNoSameBunchPileup + 1, "kNoSameBunchPileup");
      histos.get<TH1>(HIST("hPassedEventSelection"))->GetXaxis()->SetBinLabel(UseGoodZvtxFT0vsPV + 1, "kIsGoodZvtxFT0vsPV");
      histos.get<TH1>(HIST("hPassedEventSelection"))->GetXaxis()->SetBinLabel(UseNoCollInTimeRangeStandard + 1, "kNoCollInTimeRangeStandard");
      histos.get<TH1>(HIST("hPassedEventSelection"))->GetXaxis()->SetBinLabel(UseGoodITSLayersAll + 1, "kIsGoodITSLayersAll");
      histos.get<TH1>(HIST("hPassedEventSelection"))->GetXaxis()->SetBinLabel(UseGoodITSLayer0123 + 1, "kIsGoodITSLayer0123");
      histos.get<TH1>(HIST("hPassedEventSelection"))->GetXaxis()->SetBinLabel(UseNoCollInRofStandard + 1, "kNoCollInRofStandard");
      histos.get<TH1>(HIST("hPassedEventSelection"))->GetXaxis()->SetBinLabel(UseNoHighMultCollInPrevRof + 1, "kNoHighMultCollInPrevRof");
      histos.get<TH1>(HIST("hPassedEventSelection"))->GetXaxis()->SetBinLabel(UseOccupancy + 1, "Occupancy Cut");
    }

    // Multiplicity correlation cuts
    if (eventCuts[UseMultCorrCut][EvCut1] != 0) {
      FuncParas.multT0CCutPars = FuncParas.cfgMultT0CCutPars;
      FuncParas.multPVT0CCutPars = FuncParas.cfgMultPVT0CCutPars;
      FuncParas.multGlobalPVCutPars = FuncParas.cfgMultGlobalPVCutPars;
      FuncParas.multMultV0ACutPars = FuncParas.cfgMultMultV0ACutPars;

      FuncParas.fMultPVT0CCutLow = std::make_unique<TF1>("fMultPVT0CCutLow", FuncParas.cfgMultCentLowCutFunction->c_str(), 0, 100);
      FuncParas.fMultPVT0CCutLow->SetParameters(FuncParas.multPVT0CCutPars.data());
      FuncParas.fMultPVT0CCutHigh = std::make_unique<TF1>("fMultPVT0CCutHigh", FuncParas.cfgMultCentHighCutFunction->c_str(), 0, 100);
      FuncParas.fMultPVT0CCutHigh->SetParameters(FuncParas.multPVT0CCutPars.data());

      FuncParas.fMultT0CCutLow = std::make_unique<TF1>("fMultT0CCutLow", FuncParas.cfgMultCentLowCutFunction->c_str(), 0, 100);
      FuncParas.fMultT0CCutLow->SetParameters(FuncParas.multT0CCutPars.data());
      FuncParas.fMultT0CCutHigh = std::make_unique<TF1>("fMultT0CCutHigh", FuncParas.cfgMultCentHighCutFunction->c_str(), 0, 100);
      FuncParas.fMultT0CCutHigh->SetParameters(FuncParas.multT0CCutPars.data());

      FuncParas.fMultGlobalPVCutLow = std::make_unique<TF1>("fMultGlobalPVCutLow", FuncParas.cfgMultMultPVLowCutFunction->c_str(), 0, 4000);
      FuncParas.fMultGlobalPVCutLow->SetParameters(FuncParas.multGlobalPVCutPars.data());
      FuncParas.fMultGlobalPVCutHigh = std::make_unique<TF1>("fMultGlobalPVCutHigh", FuncParas.cfgMultMultPVHighCutFunction->c_str(), 0, 4000);
      FuncParas.fMultGlobalPVCutHigh->SetParameters(FuncParas.multGlobalPVCutPars.data());

      FuncParas.fMultMultV0ACutLow = std::make_unique<TF1>("fMultMultV0ACutLow", FuncParas.cfgMultMultV0ALowCutFunction->c_str(), 0, 4000);
      FuncParas.fMultMultV0ACutLow->SetParameters(FuncParas.multMultV0ACutPars.data());
      FuncParas.fMultMultV0ACutHigh = std::make_unique<TF1>("fMultMultV0ACutHigh", FuncParas.cfgMultMultV0AHighCutFunction->c_str(), 0, 4000);
      FuncParas.fMultMultV0ACutHigh->SetParameters(FuncParas.multMultV0ACutPars.data());
    }
    if (eventCuts[UseT0AV0ACut][EvCut1] != 0) {
      FuncParas.fT0AV0AMean = std::make_unique<TF1>("fT0AV0AMean", "[0]+[1]*x", 0, 200000);
      FuncParas.fT0AV0AMean->SetParameters(-1601.0581, 9.417652e-01);
      FuncParas.fT0AV0ASigma = std::make_unique<TF1>("fT0AV0ASigma", "[0]+[1]*x+[2]*x*x+[3]*x*x*x+[4]*x*x*x*x", 0, 200000);
      FuncParas.fT0AV0ASigma->SetParameters(463.4144, 6.796509e-02, -9.097136e-07, 7.971088e-12, -2.600581e-17);
    }

    if (!TrkSel.cfgTrackCutsDCAxy.value[UseGenTrkCuts].empty()) {
      FuncParas.fPtDepDCAxy = std::make_unique<TF1>("ptDepDCAxy", TrkSel.cfgTrackCutsDCAxy.value[UseGenTrkCuts].c_str(), 0.001, 1000);
      FuncParas.fPtDepDCAxy->SetParameter(0, trackCuts[TrkCutDCAxyNsigma][UseGenTrkCuts]);
      LOGF(info, "DCAxy pt-dependence function: %0.1f * %s", trackCuts[TrkCutDCAxyNsigma][UseGenTrkCuts], TrkSel.cfgTrackCutsDCAxy.value[UseGenTrkCuts].c_str());
    }
    if (!TrkSel.cfgTrackCutsDCAxy.value[UseNchSelCuts].empty()) {
      FuncParas.fPtDepDCAxyForNch = std::make_unique<TF1>("ptDepDCAxyForNch", TrkSel.cfgTrackCutsDCAxy.value[UseNchSelCuts].c_str(), 0.001, 1000);
      FuncParas.fPtDepDCAxyForNch->SetParameter(0, trackCuts[TrkCutDCAxyNsigma][UseNchSelCuts]);
      LOGF(info, "DCAxy pt-dependence function for Nch: %0.1f * %s", trackCuts[TrkCutDCAxyNsigma][UseNchSelCuts], TrkSel.cfgTrackCutsDCAxy.value[UseNchSelCuts].c_str());
    }

    if (!TrkSel.cfgTrackCutsDCAz.value[UseGenTrkCuts].empty()) {
      FuncParas.fPtDepDCAz = std::make_unique<TF1>("ptDepDCAz", TrkSel.cfgTrackCutsDCAz.value[UseGenTrkCuts].c_str(), 0.001, 1000);
      FuncParas.fPtDepDCAz->SetParameter(0, trackCuts[TrkCutDCAzNsigma][UseGenTrkCuts]);
      LOGF(info, "DCAz pt-dependence function: %0.1f * %s", trackCuts[TrkCutDCAzNsigma][UseGenTrkCuts], TrkSel.cfgTrackCutsDCAz.value[UseGenTrkCuts].c_str());
    }
    if (!TrkSel.cfgTrackCutsDCAz.value[UseNchSelCuts].empty()) {
      FuncParas.fPtDepDCAzForNch = std::make_unique<TF1>("ptDepDCAzForNch", TrkSel.cfgTrackCutsDCAz.value[UseNchSelCuts].c_str(), 0.001, 1000);
      FuncParas.fPtDepDCAzForNch->SetParameter(0, trackCuts[TrkCutDCAzNsigma][UseNchSelCuts]);
      LOGF(info, "DCAz pt-dependence function for Nch: %0.1f * %s", trackCuts[TrkCutDCAzNsigma][UseNchSelCuts], TrkSel.cfgTrackCutsDCAz.value[UseNchSelCuts].c_str());
    }

    if (doprocessSameTpcFt0) {
      histos.add("zVtx", "zVtx", {HistType::kTH1D, {axisVertex}});
      histos.add("Nch", "N_{ch}", {HistType::kTH1D, {axisMult}});
      histos.add("Centrality", "Centrality", {HistType::kTH1D, {axisCent}});

      if (General.cfgStrictTrackCounter) {
        histos.add("Nch_corrected", "N_{ch} corrected", {HistType::kTH1D, {axisMult}});
      }
      if (!EvSel.cfgSelCollByNch) {
        histos.add("CentralityWeighted", "Centrality (weighted)", {HistType::kTH1D, {axisCent}});
      }

      if (General.cfgQABasic) {
        histos.add("Phi", "Phi", {HistType::kTH1D, {axisPhi}});
        histos.add("Eta", "Eta", {HistType::kTH1D, {axisEta}});
        histos.add("EtaCorrected", "EtaCorrected", {HistType::kTH1D, {axisEta}});
        histos.add("pTFiner", "pTFiner", {HistType::kTH1D, {axisPtFiner}});
        histos.add("pTFinerCorrected", "pTFinerCorrected", {HistType::kTH1D, {axisPtFiner}});
      }

      if (General.cfgAnalyzeTPCFT0A) {
        histos.add("deltaEta_deltaPhi_same_TPC_FT0A", "", {HistType::kTH2D, {axisDeltaPhi, axisDeltaEtaTpcFt0a}}); // check to see the delta eta and delta phi distribution
        histos.add("Assoc_amp_same_TPC_FT0A", "", {HistType::kTH2D, {axisChannelFt0aAxis, axisAmplitudeFt0}});
        histos.add("Trig_hist_TPC_FT0A", "", {HistType::kTHnSparseF, {{axisSample, axisVertex, axisEventClass, axisPtTrigger, axisInvMass}}});
      }
      if (General.cfgAnalyzeTPCFT0C) {
        histos.add("deltaEta_deltaPhi_same_TPC_FT0C", "", {HistType::kTH2D, {axisDeltaPhi, axisDeltaEtaTpcFt0c}}); // check to see the delta eta and delta phi distribution
        histos.add("Assoc_amp_same_TPC_FT0C", "", {HistType::kTH2D, {axisChannelFt0cAxis, axisAmplitudeFt0}});
        histos.add("Trig_hist_TPC_FT0C", "", {HistType::kTHnSparseF, {{axisSample, axisVertex, axisEventClass, axisPtTrigger, axisInvMass}}});
      }
    }

    if (doprocessMixedTpcFt0) {
      if (General.cfgAnalyzeTPCFT0A) {
        histos.add("deltaEta_deltaPhi_mixed_TPC_FT0A", "", {HistType::kTH2D, {axisDeltaPhi, axisDeltaEtaTpcFt0a}});
        histos.add("Assoc_amp_mixed_TPC_FT0A", "", {HistType::kTH2D, {axisChannelFt0aAxis, axisAmplitudeFt0}});
      }
      if (General.cfgAnalyzeTPCFT0C) {
        histos.add("deltaEta_deltaPhi_mixed_TPC_FT0C", "", {HistType::kTH2D, {axisDeltaPhi, axisDeltaEtaTpcFt0c}});
        histos.add("Assoc_amp_mixed_TPC_FT0C", "", {HistType::kTH2D, {axisChannelFt0cAxis, axisAmplitudeFt0}});
      }
    }

    histos.add("eventcount", "bin", {HistType::kTH1F, {{4, 0, 4, "bin"}}}); // histogram to see how many events are in the same and mixed event

    LOGF(info, "Initializing correlation container");

    // Initialize containers
    std::vector<AxisSpec> corrAxisTpcFt0a = {{axisSample},
                                             {axisVertex, "z-vtx (cm)"},
                                             {axisEventClass},
                                             {axisPtTrigger, "p_{T} (GeV/c)"},
                                             {axisInvMass},
                                             {axisDeltaPhi, "#Delta#varphi (rad)"},
                                             {axisDeltaEtaTpcFt0a, "#Delta#eta"}};

    std::vector<AxisSpec> corrAxisTpcFt0c = {{axisSample},
                                             {axisVertex, "z-vtx (cm)"},
                                             {axisEventClass},
                                             {axisPtTrigger, "p_{T} (GeV/c)"},
                                             {axisInvMass},
                                             {axisDeltaPhi, "#Delta#varphi (rad)"},
                                             {axisDeltaEtaTpcFt0c, "#Delta#eta"}};

    if (General.cfgAnalyzeTPCFT0A) {
      sameTpcFt0a.setObject(new DihadronContainer("sameEvent_TPC_FT0A", "sameEvent_TPC_FT0A", corrAxisTpcFt0a));
      mixedTpcFt0a.setObject(new DihadronContainer("mixedEvent_TPC_FT0A", "mixedEvent_TPC_FT0A", corrAxisTpcFt0a));
    }
    if (General.cfgAnalyzeTPCFT0C) {
      sameTpcFt0c.setObject(new DihadronContainer("sameEvent_TPC_FT0C", "sameEvent_TPC_FT0C", corrAxisTpcFt0c));
      mixedTpcFt0c.setObject(new DihadronContainer("mixedEvent_TPC_FT0C", "mixedEvent_TPC_FT0C", corrAxisTpcFt0c));
    }

    if (!EvSel.cfgEvSelRCTflags.value.empty()) {
      rctChecker.init(EvSel.cfgEvSelRCTflags.value); // override initialzation
    }

    LOGF(info, "End of init");
  }

  template <typename TCollision>
  double getCentrality(TCollision const& collision)
  {
    double cent = 0.0;
    switch (EvSel.cfgCentEstimator) {
      case UseCentFT0C:
        cent = collision.centFT0C();
        break;
      case UseCentFT0CVariant1:
        cent = collision.centFT0CVariant1();
        break;
      case UseCentFT0M:
        cent = collision.centFT0M();
        break;
      case UseCentFV0A:
        cent = collision.centFV0A();
        break;
      default:
        cent = collision.centFT0C();
    }
    return cent;
  }

  template <typename TCollision>
  bool eventRct(TCollision const& collision, const bool fillCounter)
  {
    if (EvSel.cfgEvSelRCTflags.value.empty()) {
      return true;
    }
    if (!rctChecker(collision)) {
      if (fillCounter) {
        histos.fill(HIST("hEventCountRct"), 0.5);
      }

      return false;
    }
    if (fillCounter) {
      histos.fill(HIST("hEventCountRct"), 1.5);
    }

    return true;
  }

  template <typename TCollision>
  bool eventSelected(TCollision const& collision, const int mult, const double cent, const bool fillCounter)
  {
    if (fillCounter) {
      histos.fill(HIST("hEventCount"), FilteredEvents);
    }
    if (!collision.sel8()) {
      return false;
    }
    if (fillCounter) {
      histos.fill(HIST("hEventCount"), AfterSel8);
    }

    if (eventCuts[UseNoTimeFrameBorder][EvCut1] && !collision.selection_bit(aod::evsel::kNoTimeFrameBorder)) {
      return false;
    }
    if (fillCounter && eventCuts[UseNoTimeFrameBorder][EvCut1]) {
      histos.fill(HIST("hEventCount"), UseNoTimeFrameBorder);
    }

    if (eventCuts[UseNoITSROFrameBorder][EvCut1] && !collision.selection_bit(aod::evsel::kNoITSROFrameBorder)) {
      return false;
    }
    if (fillCounter && eventCuts[UseNoITSROFrameBorder][EvCut1]) {
      histos.fill(HIST("hEventCount"), UseNoITSROFrameBorder);
    }

    if (eventCuts[UseNoSameBunchPileup][EvCut1] && !collision.selection_bit(aod::evsel::kNoSameBunchPileup)) {
      // rejects collisions which are associated with the same "found-by-T0" bunch crossing
      // https://indico.cern.ch/event/1396220/#1-event-selection-with-its-rof
      return false;
    }
    if (fillCounter && eventCuts[UseNoSameBunchPileup][EvCut1]) {
      histos.fill(HIST("hEventCount"), UseNoSameBunchPileup);
    }

    if (eventCuts[UseGoodZvtxFT0vsPV][EvCut1] && !collision.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV)) {
      // removes collisions with large differences between z of PV by tracks and z of PV from FT0 A-C time difference
      // use this cut at low multiplicities with caution
      return false;
    }
    if (fillCounter && eventCuts[UseGoodZvtxFT0vsPV][EvCut1]) {
      histos.fill(HIST("hEventCount"), UseGoodZvtxFT0vsPV);
    }

    if (eventCuts[UseNoCollInTimeRangeStandard][EvCut1] && !collision.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStandard)) {
      // no collisions in specified time range
      return false;
    }

    if (fillCounter && eventCuts[UseNoCollInTimeRangeStandard][EvCut1]) {
      histos.fill(HIST("hEventCount"), UseNoCollInTimeRangeStandard);
    }

    if (eventCuts[UseGoodITSLayersAll][EvCut1] && !collision.selection_bit(o2::aod::evsel::kIsGoodITSLayersAll)) {
      // from Jan 9 2025 AOT meeting
      // cut time intervals with dead ITS staves
      return false;
    }

    if (fillCounter && eventCuts[UseGoodITSLayersAll][EvCut1]) {
      histos.fill(HIST("hEventCount"), UseGoodITSLayersAll);
    }

    if (eventCuts[UseGoodITSLayer0123][EvCut1] && !collision.selection_bit(o2::aod::evsel::kIsGoodITSLayer0123)) {
      return false;
    }
    if (fillCounter && eventCuts[UseGoodITSLayer0123][EvCut1]) {
      histos.fill(HIST("hEventCount"), UseGoodITSLayer0123);
    }

    if (eventCuts[UseNoCollInRofStandard][EvCut1] && !collision.selection_bit(o2::aod::evsel::kNoCollInRofStandard)) {
      // no other collisions in this Readout Frame with per-collision multiplicity above threshold
      return false;
    }

    if (fillCounter && eventCuts[UseNoCollInRofStandard][EvCut1]) {
      histos.fill(HIST("hEventCount"), UseNoCollInRofStandard);
    }

    if (eventCuts[UseNoHighMultCollInPrevRof][EvCut1] && !collision.selection_bit(o2::aod::evsel::kNoHighMultCollInPrevRof)) {
      // veto an event if FT0C amplitude in previous ITS ROF is above threshold
      return false;
    }
    if (fillCounter && eventCuts[UseNoHighMultCollInPrevRof][EvCut1]) {
      histos.fill(HIST("hEventCount"), UseNoHighMultCollInPrevRof);
    }

    auto multNTracksPV = collision.multNTracksPV();
    auto occupancy = collision.trackOccupancyInTimeRange();

    if (eventCuts[UseOccupancy][EvCut1] && (occupancy < EvSel.cfgCutOccupancyLow || occupancy > EvSel.cfgCutOccupancyHigh)) {
      return false;
    }
    if (fillCounter && eventCuts[UseOccupancy][EvCut1]) {
      histos.fill(HIST("hEventCount"), UseOccupancy);
    }

    if (eventCuts[UseMultCorrCut][EvCut1]) {
      if (FuncParas.cfgMultPVT0CCutEnabled) {
        if (multNTracksPV < FuncParas.fMultPVT0CCutLow->Eval(cent)) {
          return false;
        }
        if (multNTracksPV > FuncParas.fMultPVT0CCutHigh->Eval(cent)) {
          return false;
        }
      }
      if (FuncParas.cfgMultT0CCutEnabled) {
        if (mult < FuncParas.fMultT0CCutLow->Eval(cent)) {
          return false;
        }
        if (mult > FuncParas.fMultT0CCutHigh->Eval(cent)) {
          return false;
        }
      }
      if (FuncParas.cfgMultGlobalPVCutEnabled) {
        if (mult < FuncParas.fMultGlobalPVCutLow->Eval(multNTracksPV)) {
          return false;
        }
        if (mult > FuncParas.fMultGlobalPVCutHigh->Eval(multNTracksPV)) {
          return false;
        }
      }
      if (FuncParas.cfgMultMultV0ACutEnabled) {
        if (collision.multFV0A() < FuncParas.fMultMultV0ACutLow->Eval(mult)) {
          return false;
        }
        if (collision.multFV0A() > FuncParas.fMultMultV0ACutHigh->Eval(mult)) {
          return false;
        }
      }
    }

    if (fillCounter && eventCuts[UseMultCorrCut][EvCut1]) {
      histos.fill(HIST("hEventCount"), UseMultCorrCut);
    }
    // V0A T0A 5 sigma cut
    if (eventCuts[UseT0AV0ACut][EvCut1] && (std::fabs(collision.multFV0A() - FuncParas.fT0AV0AMean->Eval(collision.multFT0A())) > FuncParas.cfgV0AT0Acut * FuncParas.fT0AV0ASigma->Eval(collision.multFT0A()))) {
      return false;
    }
    if (fillCounter && eventCuts[UseT0AV0ACut][EvCut1]) {
      histos.fill(HIST("hEventCount"), UseT0AV0ACut);
    }
    return true;
  }

  template <typename TCollision>
  void eventSelectedIndividually(TCollision const& collision)
  {
    histos.fill(HIST("hPassedEventSelection"), FilteredEvents);

    if (collision.sel8()) {
      histos.fill(HIST("hPassedEventSelection"), AfterSel8);
    }

    if (collision.selection_bit(o2::aod::evsel::kNoTimeFrameBorder)) {
      histos.fill(HIST("hPassedEventSelection"), UseNoTimeFrameBorder);
    }

    if (collision.selection_bit(o2::aod::evsel::kNoITSROFrameBorder)) {
      histos.fill(HIST("hPassedEventSelection"), UseNoITSROFrameBorder);
    }

    if (collision.selection_bit(o2::aod::evsel::kNoSameBunchPileup)) {
      histos.fill(HIST("hPassedEventSelection"), UseNoSameBunchPileup);
    }

    if (collision.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV)) {
      histos.fill(HIST("hPassedEventSelection"), UseGoodZvtxFT0vsPV);
    }

    if (collision.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStandard)) {
      histos.fill(HIST("hPassedEventSelection"), UseNoCollInTimeRangeStandard);
    }

    if (collision.selection_bit(o2::aod::evsel::kIsGoodITSLayersAll)) {
      histos.fill(HIST("hPassedEventSelection"), UseGoodITSLayersAll);
    }

    if (collision.selection_bit(o2::aod::evsel::kIsGoodITSLayer0123)) {
      histos.fill(HIST("hPassedEventSelection"), UseGoodITSLayer0123);
    }

    if (collision.selection_bit(o2::aod::evsel::kNoCollInRofStandard)) {
      histos.fill(HIST("hPassedEventSelection"), UseNoCollInRofStandard);
    }

    if (collision.selection_bit(o2::aod::evsel::kNoHighMultCollInPrevRof)) {
      histos.fill(HIST("hPassedEventSelection"), UseNoHighMultCollInPrevRof);
    }

    auto occupancy = collision.trackOccupancyInTimeRange();
    if (eventCuts[UseOccupancy][EvCut1] && (occupancy > EvSel.cfgCutOccupancyLow && occupancy < EvSel.cfgCutOccupancyHigh)) {
      histos.fill(HIST("hPassedEventSelection"), UseOccupancy);
    }
  }

  double getPhiFT0(uint64_t chno, int i)
  {
    // offsetFT0[0]: FT0A, offsetFT0[1]: FT0C
    if (i > 1 || i < 0) {
      LOGF(fatal, "kFIT Index %d out of range", i);
    }

    ft0Det.calculateChannelCenter();
    auto chPos = ft0Det.getChannelCenter(chno);
    return RecoDecay::phi(chPos.X() + (*offsetFT0)[i].getX(), chPos.Y() + (*offsetFT0)[i].getY());
  }

  double getEtaFT0(uint64_t chno, int i)
  {
    // offsetFT0[0]: FT0A, offsetFT0[1]: FT0C
    if (i > 1 || i < 0) {
      LOGF(fatal, "kFIT Index %d out of range", i);
    }
    ft0Det.calculateChannelCenter();
    auto chPos = ft0Det.getChannelCenter(chno);
    auto x = chPos.X() + (*offsetFT0)[i].getX();
    auto y = chPos.Y() + (*offsetFT0)[i].getY();
    auto z = chPos.Z() + (*offsetFT0)[i].getZ();
    if (chno >= Ft0IndexA) {
      z = -z;
    }
    auto r = std::sqrt(x * x + y * y);
    auto theta = std::atan2(r, z);
    return -std::log(std::tan(0.5 * theta));
  }

  void loadAlignParam(uint64_t timestamp)
  {
    offsetFT0 = ccdb->getForTimeStamp<std::vector<o2::detectors::AlignParam>>("FT0/Calib/Align", timestamp);
    if (offsetFT0 == nullptr) {
      LOGF(fatal, "Could not load FT0/Calib/Align for timestamp %d", timestamp);
    }
  }

  template <typename TTrack>
  bool trackSelected(TTrack const& track)
  {
    if (!TrkSel.cfgTrackCutsDCAxy.value[UseGenTrkCuts].empty() && std::fabs(track.dcaXY()) > FuncParas.fPtDepDCAxy->Eval(track.pt())) {
      return false;
    }

    if (!TrkSel.cfgTrackCutsDCAz.value[UseGenTrkCuts].empty()) {
      if (std::fabs(track.dcaZ()) > FuncParas.fPtDepDCAz->Eval(track.pt())) {
        return false;
      }
    } else {
      if (std::fabs(track.dcaZ()) > trackCuts[TrkCutDCAz][UseGenTrkCuts]) {
        return false;
      }
    }

    return ((track.pt() > trackCuts[TrkCutPtMin][UseGenTrkCuts]) && (track.pt() < trackCuts[TrkCutPtMax][UseGenTrkCuts]) && (std::abs(track.eta()) < trackCuts[TrkCutEtaCut][UseGenTrkCuts]) && (track.tpcChi2NCl() < trackCuts[TrkCutChi2PrTpcCls][UseGenTrkCuts]) && (track.tpcNClsFound() >= trackCuts[TrkCutTpcCluster][UseGenTrkCuts]) && (track.tpcNClsCrossedRows() >= trackCuts[TrkCutTpcCrossedRows][UseGenTrkCuts]) && (track.itsNCls() >= trackCuts[TrkCutItsCluster][UseGenTrkCuts]));
  }

  template <typename TTrack>
  bool trackSelectedForNch(TTrack const& track)
  {
    if (!TrkSel.cfgTrackCutsDCAxy.value[UseNchSelCuts].empty() && (std::fabs(track.dcaXY()) > FuncParas.fPtDepDCAxyForNch->Eval(track.pt()))) {
      return false;
    }
    if (!TrkSel.cfgTrackCutsDCAz.value[UseNchSelCuts].empty()) {
      if (std::fabs(track.dcaZ()) > FuncParas.fPtDepDCAzForNch->Eval(track.pt())) {
        return false;
      }
    } else {
      if (std::fabs(track.dcaZ()) > trackCuts[TrkCutDCAz][UseNchSelCuts]) {
        return false;
      }
    }
    return ((track.pt() > trackCuts[TrkCutPtMin][UseNchSelCuts]) && (track.pt() < trackCuts[TrkCutPtMax][UseNchSelCuts]) && (std::abs(track.eta()) < trackCuts[TrkCutEtaCut][UseNchSelCuts]) && (track.tpcChi2NCl() < trackCuts[TrkCutChi2PrTpcCls][UseNchSelCuts]) && (track.tpcNClsFound() >= trackCuts[TrkCutTpcCluster][UseNchSelCuts]) && (track.tpcNClsCrossedRows() >= trackCuts[TrkCutTpcCrossedRows][UseNchSelCuts]) && (track.itsNCls() >= trackCuts[TrkCutItsCluster][UseNchSelCuts]));
  }

  void loadGain(aod::BCsWithTimestamps::iterator const& bc)
  {
    cstFT0RelGain.clear();
    std::string fullPath;

    auto timestamp = bc.timestamp();
    constexpr int ChannelsFT0 = 208;
    if (General.cfgCorrLevel == 0) {
      for (auto i{0u}; i < ChannelsFT0; i++) {
        cstFT0RelGain.push_back(1.);
      }
    } else {
      fullPath = General.cfgGainEqPath;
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

  template <typename TFT0s>
  void getChannel(TFT0s const& ft0, std::size_t const& iCh, int& id, float& ampl, int fitType)
  {
    if (fitType == IndexFT0C) {
      id = ft0.channelC()[iCh];
      id = id + Ft0IndexA;
      ampl = ft0.amplitudeC()[iCh];
      ampl = ampl / cstFT0RelGain[id];
    } else if (fitType == IndexFT0A) {
      id = ft0.channelA()[iCh];
      ampl = ft0.amplitudeA()[iCh];
      ampl = ampl / cstFT0RelGain[id];
    } else {
      LOGF(fatal, "Cor Index %d out of range", fitType);
    }
  }

  template <typename TTrack>
  int getNsigmaPID(const TTrack& track)
  {
    // Computing Nsigma arrays for pion, kaon, and protons
    std::array<float, 3> nSigmaTPC = {track.tpcNSigmaPi(), track.tpcNSigmaKa(), track.tpcNSigmaPr()};
    std::array<float, 3> nSigmaTOF = {track.tofNSigmaPi(), track.tofNSigmaKa(), track.tofNSigmaPr()};
    std::array<float, 3> nSigmaITS = {itsResponse.nSigmaITS<o2::track::PID::Pion>(track), itsResponse.nSigmaITS<o2::track::PID::Kaon>(track), itsResponse.nSigmaITS<o2::track::PID::Proton>(track)};
    int pid = -1; // -1 = not identified, 1 = pion, 2 = kaon, 3 = proton

    std::array<float, 3> nSigmaToUse = PIDConfigs.cfgUseItsPID ? nSigmaITS : nSigmaTPC; // Choose which nSigma to use: TPC or ITS
    int useIndexDetector = UseTPC;
    useIndexDetector = PIDConfigs.cfgUseItsPID ? UseITS : UseTPC; // Choose which nSigma to use: TPC or ITS

    bool isPion = false;
    bool isKaon = false;
    bool isProton = false;
    bool isDetectedPion = false;
    bool isDetectedKaon = false;
    bool isDetectedProton = false;
    bool isTofPion = false;
    bool isTofKaon = false;
    bool isTofProton = false;

    isDetectedPion = nSigmaToUse[IndexPionUp] < nSigmaVals[IndexPionUp][useIndexDetector] && nSigmaToUse[IndexPionUp] > nSigmaVals[IndexPionLow][useIndexDetector];
    isDetectedKaon = nSigmaToUse[IndexKaonUp] < nSigmaVals[IndexKaonUp][useIndexDetector] && nSigmaToUse[IndexKaonUp] > nSigmaVals[IndexKaonLow][useIndexDetector];
    isDetectedProton = nSigmaToUse[IndexProtonUp] < nSigmaVals[IndexProtonUp][useIndexDetector] && nSigmaToUse[IndexProtonUp] > nSigmaVals[IndexProtonLow][useIndexDetector];

    isTofPion = nSigmaTOF[IndexPionUp] < nSigmaVals[IndexPionUp][UseTOF] && nSigmaTOF[IndexPionUp] > nSigmaVals[IndexPionLow][UseTOF];
    isTofKaon = nSigmaTOF[IndexKaonUp] < nSigmaVals[IndexKaonUp][UseTOF] && nSigmaTOF[IndexKaonUp] > nSigmaVals[IndexKaonLow][UseTOF];
    isTofProton = nSigmaTOF[IndexProtonUp] < nSigmaVals[IndexProtonUp][UseTOF] && nSigmaTOF[IndexProtonUp] > nSigmaVals[IndexProtonLow][UseTOF];

    if (track.pt() > PIDConfigs.cfgTofPtCut && !track.hasTOF()) {
      return -1;
    }
    if (track.pt() > PIDConfigs.cfgTofPtCut && track.hasTOF()) {
      isPion = isTofPion && isDetectedPion;
      isKaon = isTofKaon && isDetectedKaon;
      isProton = isTofProton && isDetectedProton;
    } else {
      isPion = isDetectedPion;
      isKaon = isDetectedKaon;
      isProton = isDetectedProton;
    }

    if (PIDConfigs.cfgPIDUseRejection && ((isPion && isKaon) || (isPion && isProton) || (isKaon && isProton))) {
      return -1; // more than one particle satisfy the criteria
    }

    if (isPion) {
      pid = UsePions;
    } else if (isKaon) {
      pid = UseKaons;
    } else if (isProton) {
      pid = UseProtons;
    } else {
      return -1; // no particle satisfies the criteria
    }

    return pid; // -1 = not identified, 1 = pion, 2 = kaon, 3 = proton
  }

  template <typename TTrack>
  bool isSelectedV0Daughter(TTrack const& track, int pid, int v0tag)
  {
    if (!(track.itsNCls() >= trackCuts[TrkCutItsCluster][UseGenTrkCuts])) {
      return false;
    }
    if (!track.hasTPC()) {
      return false;
    }
    if (!(track.tpcNClsFound() >= trackCuts[TrkCutTpcCluster][UseGenTrkCuts])) {
      return false;
    }
    if (!(track.tpcNClsCrossedRows() >= trackCuts[TrkCutTpcCrossedRows][UseGenTrkCuts])) {
      return false;
    }

    if (PIDConfigs.cfgUseOnlyTPC) {
      if (pid == UsePions && std::abs(track.tpcNSigmaPi()) > resoCutVals[CutOnlyTPC][v0tag]) {
        return false;
      }
      if (pid == UseKaons && std::abs(track.tpcNSigmaKa()) > resoCutVals[CutOnlyTPC][v0tag]) {
        return false;
      }
      if (pid == UseProtons && std::abs(track.tpcNSigmaPr()) > resoCutVals[CutOnlyTPC][v0tag]) {
        return false;
      }
    } else {
      int partIndex = getNsigmaPID(track);
      int pidIndex = partIndex; // 1 = pion, 2 = kaon, 3 = proton
      if (pidIndex != pid) {
        return false;
      }
    }

    return true;
  }

  void loadCorrection(uint64_t timestamp)
  {
    if (correctionsLoaded) {
      return;
    }
    if (!Weights.cfgEfficiency.value.empty()) {
      if (Weights.cfgLocalEfficiency) {
        TFile* fEfficiencyTrigger = nullptr;
        fEfficiencyTrigger = TFile::Open(Weights.cfgEfficiency.value.c_str(), "READ");
        mEfficiency = dynamic_cast<TH3D*>(fEfficiencyTrigger->Get("ccdb_object"));
      } else {
        mEfficiency = ccdb->getForTimeStamp<TH3D>(Weights.cfgEfficiency, timestamp);
      }
      if (mEfficiency == nullptr) {
        LOGF(fatal, "Could not load efficiency histogram for trigger particles from %s", Weights.cfgEfficiency.value.c_str());
      }
      LOGF(info, "Loaded efficiency histogram from %s (%p)", Weights.cfgEfficiency.value.c_str(), static_cast<void*>(mEfficiency));
    }
    if (!Weights.cfgEfficiencyNch.value.empty()) {
      if (Weights.cfgLocalEfficiencyNch) {
        TFile* fEfficiencyTrigger = nullptr;
        fEfficiencyTrigger = TFile::Open(Weights.cfgEfficiencyNch.value.c_str(), "READ");
        mEfficiencyNch = dynamic_cast<TH1D*>(fEfficiencyTrigger->Get("ccdb_object"));

      } else {
        mEfficiencyNch = ccdb->getForTimeStamp<TH1D>(Weights.cfgEfficiencyNch, timestamp);
      }
      if (!mEfficiencyNch) {
        LOGF(fatal, "Could not load efficiency histogram for trigger particles from %s", Weights.cfgEfficiencyNch.value.c_str());
      }
      LOGF(info, "Loaded efficiency histogram from %s (%p)", Weights.cfgEfficiencyNch.value.c_str(), static_cast<void*>(mEfficiencyNch));
    }
    if (!Weights.cfgCentralityWeight.value.empty()) {
      mCentralityWeight = ccdb->getForTimeStamp<TH1D>(Weights.cfgCentralityWeight, timestamp);
      if (mCentralityWeight == nullptr) {
        LOGF(fatal, "Could not load efficiency histogram for trigger particles from %s", Weights.cfgCentralityWeight.value.c_str());
      }
      LOGF(info, "Loaded efficiency histogram from %s (%p)", Weights.cfgCentralityWeight.value.c_str(), static_cast<void*>(mCentralityWeight));
    }
    correctionsLoaded = true;
  }

  bool getEfficiencyCorrectionNch(float& weightNch, float pt)
  {
    float effNch = 1.;
    if (mEfficiencyNch) {
      int ptBin = mEfficiencyNch->FindBin(pt);
      effNch = mEfficiencyNch->GetBinContent(ptBin);
    } else {
      effNch = 1.0;
    }
    if (effNch == 0) {
      return false;
    }
    weightNch = 1. / effNch;
    return true;
  }

  bool getCentralityWeight(float& weightCent, const double centrality)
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
    weightCent = weight;
    return true;
  }

  template <typename TTracks>
  void nchCounter(const TTracks& tracks, double& multiplicity) // function to count the number of tracks in the event and fill the histogram
  {
    double nTracksCorrected = 0;
    float weightNch = 1.0f;
    for (auto const& track : tracks) {
      if (!trackSelectedForNch(track)) {
        continue;
      }

      if (!getEfficiencyCorrectionNch(weightNch, track.pt())) {
        continue;
      }
      nTracksCorrected += weightNch;
    }
    multiplicity = nTracksCorrected;
  }

  template <typename V0>
  bool isSelectedK0(V0 const& candidate, float posZ, float posY, float posX, int system, int corType)
  {
    double mk0 = candidate.mK0Short();

    // separate the positive and negative V0 daughters
    auto postrack = candidate.template posTrack_as<FilteredTracks>();
    auto negtrack = candidate.template negTrack_as<FilteredTracks>();

    // All candidates
    if (system == SameEvent && corType == IndexFT0A) {
      histos.fill(HIST("hK0Count"), FillCandidate);
    }
    // pT cut for daughters
    if (postrack.pt() < resoCutVals[CutPosTrackPt][IndexK0] || negtrack.pt() < resoCutVals[CutNegTrackPt][IndexK0]) {
      return false;
    }
    if (system == SameEvent && corType == IndexFT0A) {
      histos.fill(HIST("hK0Count"), FillDaughterPt);
    }
    // Mass cut for K0
    if (mk0 < resoCutVals[CutMassMin][IndexK0] || mk0 > resoCutVals[CutMassMax][IndexK0]) {
      return false;
    }
    if (system == SameEvent && corType == IndexFT0A) {
      histos.fill(HIST("hK0Count"), FillMassCut);
    }
    // Rapidity cut
    if (resoSwitchVals[UseRapidity][IndexK0] && (candidate.yK0Short() > resoCutVals[CutRapidityMax][IndexK0] || candidate.yK0Short() < resoCutVals[CutRapidityMin][IndexK0])) {
      return false;
    }
    if (system == SameEvent && corType == IndexFT0A && resoSwitchVals[UseRapidity][IndexK0]) {
      histos.fill(HIST("hK0Count"), FillRapidityCut);
    }
    // DCA cuts for K0short
    if (resoSwitchVals[UseDCAtoPV][IndexK0] && (std::abs(candidate.dcapostopv()) < resoCutVals[CutDCAPosToPVMin][IndexK0] || std::abs(candidate.dcanegtopv()) < resoCutVals[CutDCANegToPVMin][IndexK0])) {
      return false;
    }
    if (system == SameEvent && corType == IndexFT0A && resoSwitchVals[UseDCAtoPV][IndexK0]) {
      histos.fill(HIST("hK0Count"), FillDCAtoPV);
    }
    // DCA between daughters cut
    if (resoSwitchVals[UseDCABetDaug][IndexK0] && std::abs(candidate.dcaV0daughters()) > resoCutVals[CutDCABetDaug][IndexK0]) {
      return false;
    }
    if (system == SameEvent && corType == IndexFT0A && resoSwitchVals[UseDCABetDaug][IndexK0]) {
      histos.fill(HIST("hK0Count"), FillDCABetDaug);
    }
    // v0 radius cuts
    if (resoSwitchVals[UseV0Radius][IndexK0] && (candidate.v0radius() < resoCutVals[CutRadiusMin][IndexK0] || candidate.v0radius() > resoCutVals[CutRadiusMax][IndexK0])) {
      return false;
    }
    if (system == SameEvent && corType == IndexFT0A && resoSwitchVals[UseV0Radius][IndexK0]) {
      histos.fill(HIST("hK0Count"), FillV0Radius);
    }
    // cosine pointing angle cuts
    if (resoSwitchVals[UseCosPA][IndexK0] && candidate.v0cosPA() < resoCutVals[CutCosPA][IndexK0]) {
      return false;
    }
    if (system == SameEvent && corType == IndexFT0A && resoSwitchVals[UseCosPA][IndexK0]) {
      histos.fill(HIST("hK0Count"), FillCosPA);
    }
    // Proper lifetime
    float cTauK0 = candidate.distovertotmom(posX, posY, posZ) * massK0Short;
    if (resoSwitchVals[UseProperLifetime][IndexK0] && cTauK0 > resoCutVals[CutLifeTime][IndexK0]) {
      return false;
    }
    if (system == SameEvent && corType == IndexFT0A && resoSwitchVals[UseProperLifetime][IndexK0]) {
      histos.fill(HIST("hK0Count"), FillProperLifetime);
    }
    // ArmenterosPodolanskiCut
    if (resoSwitchVals[UseArmPodCut][IndexK0] && (candidate.qtarm() / std::abs(candidate.alpha())) < resoCutVals[CutArmPodMinVal][IndexK0]) {
      return false;
    }
    if (system == SameEvent && corType == IndexFT0A && resoSwitchVals[UseArmPodCut][IndexK0]) {
      histos.fill(HIST("hK0Count"), FillArmPodCut);
    }
    // Competing mass rejection cut
    if (resoSwitchVals[UseCompMassRej][IndexK0]) {
      if (std::abs(candidate.mLambda() - o2::constants::physics::MassLambda) < resoCutVals[CutCompMassRej][IndexK0]) {
        return false;
      }
      if (std::abs(candidate.mAntiLambda() - o2::constants::physics::MassLambda) < resoCutVals[CutCompMassRej][IndexK0]) {
        return false;
      }
    }
    if (system == SameEvent && corType == IndexFT0A && resoSwitchVals[UseCompMassRej][IndexK0]) {
      histos.fill(HIST("hK0Count"), FillCompetingMass);
    }

    // Selection on V0 daughters
    if (resoSwitchVals[UsePIDselectionOnDaughters][IndexK0] && (!isSelectedV0Daughter(postrack, UsePions, IndexK0) || !isSelectedV0Daughter(negtrack, UsePions, IndexK0))) {
      return false;
    }
    if (system == SameEvent && corType == IndexFT0A) {
      if (resoSwitchVals[UsePIDselectionOnDaughters][IndexK0]) {
        histos.fill(HIST("hK0Count"), FillPIDDaughterTrackSelected);
      }
      histos.fill(HIST("hK0Phi"), candidate.phi());
      histos.fill(HIST("hK0Rap"), candidate.yK0Short());
      histos.fill(HIST("hK0Eta"), candidate.eta());
      histos.fill(HIST("PiPlusTPC_K0"), postrack.pt(), postrack.tpcNSigmaPi());
      histos.fill(HIST("PiPlusTOF_K0"), postrack.pt(), postrack.tofNSigmaPi());
      histos.fill(HIST("PiMinusTPC_K0"), negtrack.pt(), negtrack.tpcNSigmaPi());
      histos.fill(HIST("PiMinusTOF_K0"), negtrack.pt(), negtrack.tofNSigmaPi());
    }

    return true;
  }

  template <typename V0>
  bool isSelectedLambda(V0 const& candidate, float posZ, float posY, float posX, int system, int corType)
  {
    bool isL = false;  // Is lambda candidate
    bool isAL = false; // Is anti-lambda candidate

    double mlambda = candidate.mLambda();
    double mantilambda = candidate.mAntiLambda();

    // separate the positive and negative V0 daughters
    auto postrack = candidate.template posTrack_as<FilteredTracks>();
    auto negtrack = candidate.template negTrack_as<FilteredTracks>();

    // All candidates
    if (system == SameEvent && corType == IndexFT0A) {
      histos.fill(HIST("hLambdaCount"), FillCandidate);
    }
    // pT cut for daughters
    if (postrack.pt() < resoCutVals[CutPosTrackPt][IndexLambda] || negtrack.pt() < resoCutVals[CutNegTrackPt][IndexLambda]) {
      return false;
    }
    if (system == SameEvent && corType == IndexFT0A) {
      histos.fill(HIST("hLambdaCount"), FillDaughterPt);
    }
    // Mass cut for Lambda and Anti-lambda
    if (mlambda > resoCutVals[CutMassMin][IndexLambda] && mlambda < resoCutVals[CutMassMax][IndexLambda]) {
      isL = true;
    }
    if (mantilambda > resoCutVals[CutMassMin][IndexLambda] && mantilambda < resoCutVals[CutMassMax][IndexLambda]) {
      isAL = true;
    }
    if (!isL && !isAL) {
      return false;
    }
    if (system == SameEvent && corType == IndexFT0A) {
      histos.fill(HIST("hLambdaCount"), FillMassCut);
    }
    // Rapidity cut
    if (resoSwitchVals[UseRapidity][IndexLambda] && (candidate.yLambda() > resoCutVals[CutRapidityMax][IndexLambda] || candidate.yLambda() < resoCutVals[CutRapidityMin][IndexLambda])) {
      return false;
    }
    if (system == SameEvent && corType == IndexFT0A && resoSwitchVals[UseRapidity][IndexLambda]) {
      histos.fill(HIST("hLambdaCount"), FillRapidityCut);
    }
    // DCA cuts for lambda and antilambda
    if (resoSwitchVals[UseDCAtoPV][IndexLambda] && isL && (std::abs(candidate.dcapostopv()) < resoCutVals[CutDCAPosToPVMin][IndexLambda] || std::abs(candidate.dcanegtopv()) < resoCutVals[CutDCANegToPVMin][IndexLambda])) {
      isL = false;
    }
    if (resoSwitchVals[UseDCAtoPV][IndexLambda] && isAL && (std::abs(candidate.dcapostopv()) < resoCutVals[CutDCANegToPVMin][IndexLambda] || std::abs(candidate.dcanegtopv()) < resoCutVals[CutDCAPosToPVMin][IndexLambda])) {
      isAL = false;
    }
    if (!isL && !isAL) {
      return false;
    }
    if (system == SameEvent && corType == IndexFT0A && resoSwitchVals[UseDCAtoPV][IndexLambda]) {
      histos.fill(HIST("hLambdaCount"), FillDCAtoPV);
    }
    // DCA between daughter cut
    if (resoSwitchVals[UseDCABetDaug][IndexLambda] && std::abs(candidate.dcaV0daughters()) > resoCutVals[CutDCABetDaug][IndexLambda]) {
      return false;
    }
    if (system == SameEvent && corType == IndexFT0A && resoSwitchVals[UseDCABetDaug][IndexLambda]) {
      histos.fill(HIST("hLambdaCount"), FillDCABetDaug);
    }
    // v0 radius cuts
    if (resoSwitchVals[UseV0Radius][IndexLambda] && (candidate.v0radius() < resoCutVals[CutRadiusMin][IndexLambda] || candidate.v0radius() > resoCutVals[CutRadiusMax][IndexLambda])) {
      return false;
    }
    if (system == SameEvent && corType == IndexFT0A && resoSwitchVals[UseV0Radius][IndexLambda]) {
      histos.fill(HIST("hLambdaCount"), FillV0Radius);
    }
    // cosine pointing angle cuts
    if (resoSwitchVals[UseCosPA][IndexLambda] && candidate.v0cosPA() < resoCutVals[CutCosPA][IndexLambda]) {
      return false;
    }
    if (system == SameEvent && corType == IndexFT0A && resoSwitchVals[UseCosPA][IndexLambda]) {
      histos.fill(HIST("hLambdaCount"), FillCosPA);
    }
    // Proper lifetime
    float cTauLambda = candidate.distovertotmom(posX, posY, posZ) * massLambda;
    if (resoSwitchVals[UseProperLifetime][IndexLambda] && cTauLambda > resoCutVals[CutLifeTime][IndexLambda]) {
      return false;
    }
    if (system == SameEvent && corType == IndexFT0A && resoSwitchVals[UseProperLifetime][IndexLambda]) {
      histos.fill(HIST("hLambdaCount"), FillProperLifetime);
    }
    // ArmenterosPodolanskiCut
    if (resoSwitchVals[UseArmPodCut][IndexLambda] && (candidate.qtarm() / std::abs(candidate.alpha())) < resoCutVals[CutArmPodMinVal][IndexLambda]) {
      return false;
    }
    if (system == SameEvent && corType == IndexFT0A && resoSwitchVals[UseArmPodCut][IndexLambda]) {
      histos.fill(HIST("hLambdaCount"), FillArmPodCut);
    }
    // Competing mass rejection cut
    if (resoSwitchVals[UseCompMassRej][IndexLambda]) {
      if (std::abs(candidate.mK0Short() - o2::constants::physics::MassK0Short) < resoCutVals[CutCompMassRej][IndexLambda]) {
        return false;
      }
    }
    if (system == SameEvent && corType == IndexFT0A && resoSwitchVals[UseCompMassRej][IndexLambda]) {
      histos.fill(HIST("hLambdaCount"), FillCompetingMass);
    }
    // Selection on V0 daughters
    if (isL) {
      if (resoSwitchVals[UsePIDselectionOnDaughters][IndexLambda] && (!isSelectedV0Daughter(postrack, UseProtons, IndexLambda) || !isSelectedV0Daughter(negtrack, UsePions, IndexLambda))) {
        isL = false;
      }
    }
    if (isAL) {
      if (resoSwitchVals[UsePIDselectionOnDaughters][IndexLambda] && (!isSelectedV0Daughter(postrack, UsePions, IndexLambda) || !isSelectedV0Daughter(negtrack, UseProtons, IndexLambda))) {
        isAL = false;
      }
    }
    if (!isL && !isAL) {
      return false;
    }
    if (system == SameEvent && corType == IndexFT0A) {
      if (resoSwitchVals[UsePIDselectionOnDaughters][IndexLambda]) {
        histos.fill(HIST("hLambdaCount"), FillPIDDaughterTrackSelected);
      }
      histos.fill(HIST("hLambdaPhi"), candidate.phi());
      histos.fill(HIST("hLambdaEta"), candidate.eta());
      histos.fill(HIST("hLambdaRap"), candidate.yLambda());
    }
    if (isL && system == SameEvent && corType == IndexFT0A) {
      histos.fill(HIST("PrPlusTPC_La"), postrack.pt(), postrack.tpcNSigmaPr());
      histos.fill(HIST("PrPlusTOF_La"), postrack.pt(), postrack.tofNSigmaPr());
      histos.fill(HIST("PiMinusTPC_La"), negtrack.pt(), negtrack.tpcNSigmaPi());
      histos.fill(HIST("PiMinusTOF_La"), negtrack.pt(), negtrack.tofNSigmaPi());
    }
    if (isAL && system == SameEvent && corType == IndexFT0A) {
      histos.fill(HIST("PrMinusTPC_Al"), negtrack.pt(), negtrack.tpcNSigmaPr());
      histos.fill(HIST("PrMinusTOF_Al"), negtrack.pt(), negtrack.tofNSigmaPr());
      histos.fill(HIST("PiPlusTPC_Al"), postrack.pt(), postrack.tpcNSigmaPi());
      histos.fill(HIST("PiPlusTOF_Al"), postrack.pt(), postrack.tofNSigmaPi());
    }

    return true;
  }

  template <typename TV0Tracks, typename TFT0s>
  void fillCorrelationsTPCFT0(const TV0Tracks& tracks1, TFT0s const& ft0, float posZ, float posY, float posX, int system, double eventClass, int corType, float eventWeight) // function to fill the Output functions (sparse) and the delta eta and delta phi histograms
  {
    int fSampleIndex = static_cast<int>(fRandom.Uniform(0.0, General.cfgSampleSize));

    float triggerWeight = 1.0f;
    // loop over all tracks
    for (auto const& track1 : tracks1) {
      double resoMass = -1;

      // 4 = kshort, 5 = lambda, 6 = phi
      if (PIDConfigs.cfgPIDParticle == UseK0) {
        if (!isSelectedK0(track1, posZ, posY, posX, system, corType)) {
          continue; // Reject if called for K0 but V0 is not K0
        }

        resoMass = track1.mK0Short();
      }

      if (PIDConfigs.cfgPIDParticle == UseLambda) {
        if (!isSelectedLambda(track1, posZ, posY, posX, system, corType)) {
          continue; // Reject if called for Lambda but V0 is not lambda
        }

        resoMass = track1.mLambda();
      }

      if (system == SameEvent) {
        if (corType == IndexFT0C) {
          histos.fill(HIST("Trig_hist_TPC_FT0C"), fSampleIndex, posZ, eventClass, track1.pt(), resoMass, eventWeight * triggerWeight);
        } else if (corType == IndexFT0A) {
          histos.fill(HIST("Trig_hist_TPC_FT0A"), fSampleIndex, posZ, eventClass, track1.pt(), resoMass, eventWeight * triggerWeight);
        }
      }

      std::size_t channelSize = 0;
      if (corType == IndexFT0C) {
        channelSize = ft0.channelC().size();
      } else if (corType == IndexFT0A) {
        channelSize = ft0.channelA().size();
      } else {
        LOGF(fatal, "Cor Index %d out of range", corType);
      }
      for (std::size_t iCh = 0; iCh < channelSize; iCh++) {
        int chanelid = 0;
        float ampl = 0.;
        getChannel(ft0, iCh, chanelid, ampl, corType);

        auto phi = getPhiFT0(chanelid, corType);
        auto eta = getEtaFT0(chanelid, corType);

        float deltaPhi = RecoDecay::constrainAngle(track1.phi() - phi, -PIHalf);
        float deltaEta = track1.eta() - eta;
        // fill the right sparse and histograms
        if (system == SameEvent) {
          if (corType == IndexFT0A) {
            histos.fill(HIST("Assoc_amp_same_TPC_FT0A"), chanelid, ampl);
            histos.fill(HIST("deltaEta_deltaPhi_same_TPC_FT0A"), deltaPhi, deltaEta, ampl * eventWeight * triggerWeight);
            sameTpcFt0a->getCorrHist()->Fill(0, fSampleIndex, posZ, eventClass, track1.pt(), resoMass, deltaPhi, deltaEta, ampl * eventWeight * triggerWeight);
          } else if (corType == IndexFT0C) {
            histos.fill(HIST("Assoc_amp_same_TPC_FT0C"), chanelid, ampl);
            histos.fill(HIST("deltaEta_deltaPhi_same_TPC_FT0C"), deltaPhi, deltaEta, ampl * eventWeight * triggerWeight);
            sameTpcFt0c->getCorrHist()->Fill(0, fSampleIndex, posZ, eventClass, track1.pt(), resoMass, deltaPhi, deltaEta, ampl * eventWeight * triggerWeight);
          }
        } else if (system == MixedEvent) {
          if (corType == IndexFT0A) {
            histos.fill(HIST("Assoc_amp_mixed_TPC_FT0A"), chanelid, ampl);
            histos.fill(HIST("deltaEta_deltaPhi_mixed_TPC_FT0A"), deltaPhi, deltaEta, ampl * eventWeight * triggerWeight);
            mixedTpcFt0a->getCorrHist()->Fill(0, fSampleIndex, posZ, eventClass, track1.pt(), resoMass, deltaPhi, deltaEta, ampl * eventWeight * triggerWeight);
          } else if (corType == IndexFT0C) {
            histos.fill(HIST("Assoc_amp_mixed_TPC_FT0C"), chanelid, ampl);
            histos.fill(HIST("deltaEta_deltaPhi_mixed_TPC_FT0C"), deltaPhi, deltaEta, ampl * eventWeight * triggerWeight);
            mixedTpcFt0c->getCorrHist()->Fill(0, fSampleIndex, posZ, eventClass, track1.pt(), resoMass, deltaPhi, deltaEta, ampl * eventWeight * triggerWeight);
          }
        }
      }
    }
  }

  bool isGoodRun(int runNumber)
  {
    for (const auto& excludedRun : General.cfgRunRemoveList.value) {
      if (runNumber == excludedRun) {
        return false;
      }
    }

    return true;
  }

  double massLambda = o2::constants::physics::MassLambda;   // same as MassLambda0 and MassLambda0Bar
  double massK0Short = o2::constants::physics::MassK0Short; // same as o2::constants::physics::MassK0 and o2::constants::physics::MassK0Bar

  void processSameTpcFt0(FilteredCollisions::iterator const& collision, FilteredTracks const& tracks, aod::FT0s const&, aod::BCsWithTimestamps const&, V0TrackCandidate const& V0s)
  {
    if (General.cfgQABasic) {
      eventSelectedIndividually(collision);
    }

    if (!eventRct(collision, true)) {
      return;
    }

    auto bc = collision.bc_as<aod::BCsWithTimestamps>();

    int currentRunNumber = bc.runNumber();
    if (!General.cfgRunRemoveList.value.empty()) {
      if (!isGoodRun(currentRunNumber)) { // Rejects runs if bad run number
        return;
      }
    }

    auto cent = getCentrality(collision);
    if (EvSel.cfgUseAdditionalEventCut && !eventSelected(collision, tracks.size(), cent, true)) {
      return;
    }

    if (!collision.has_foundFT0()) {
      return;
    }

    histos.fill(HIST("hEventCount"), HaveFT0Cut);

    loadAlignParam(bc.timestamp());
    loadGain(bc);
    loadCorrection(bc.timestamp());
    float weightCent = 1.0f;

    histos.fill(HIST("Centrality"), cent);
    if (!EvSel.cfgSelCollByNch) {
      if (!getCentralityWeight(weightCent, cent)) {
        return; // or continue in a loop
      }
      histos.fill(HIST("CentralityWeighted"), cent, weightCent);
    }

    histos.fill(HIST("zVtx"), collision.posZ());

    auto multiplicity = static_cast<double>(tracks.size());
    histos.fill(HIST("Nch"), multiplicity);

    if (General.cfgStrictTrackCounter) {
      nchCounter(tracks, multiplicity);
      histos.fill(HIST("Nch_corrected"), multiplicity);
    }

    if (EvSel.cfgSelCollByNch && (multiplicity > EvSel.cfgMaxMultForCorrelations || multiplicity < EvSel.cfgMinMultForCorrelations)) {
      return;
    }
    if (!EvSel.cfgSelCollByNch && (cent > EvSel.cfgMaxCentForCorrelations || cent < EvSel.cfgMinCentForCorrelations)) {
      return;
    }

    histos.fill(HIST("eventcount"), SameEvent);
    auto eventClass = (EvSel.cfgSelCollByNch) ? multiplicity : cent;

    const auto& ft0 = collision.foundFT0();
    if (General.cfgAnalyzeTPCFT0A) {
      fillCorrelationsTPCFT0(V0s, ft0, collision.posZ(), collision.posY(), collision.posX(), SameEvent, eventClass, IndexFT0A, weightCent);
    }
    if (General.cfgAnalyzeTPCFT0C) {
      fillCorrelationsTPCFT0(V0s, ft0, collision.posZ(), collision.posY(), collision.posX(), SameEvent, eventClass, IndexFT0C, weightCent);
    }
  }
  PROCESS_SWITCH(CorrReso, processSameTpcFt0, "Process same event for TPC-FT0 correlation", false);

  void processMixedTpcFt0(FilteredCollisions const& collisions, FilteredTracks const& tracks, aod::FT0s const&, aod::BCsWithTimestamps const&, V0TrackCandidate const& V0s)
  {
    auto getTracksSize = [&tracks, this](FilteredCollisions::iterator const& collision) {
      auto associatedTracks = tracks.sliceByCached(o2::aod::track::collisionId, collision.globalIndex(), this->cache);
      auto mult = associatedTracks.size();
      return mult;
    };

    using MixedBinning = FlexibleBinningPolicy<std::tuple<decltype(getTracksSize)>, aod::collision::PosZ, decltype(getTracksSize)>;

    MixedBinning binningOnVtxAndMult{{getTracksSize}, {axisVtxMix, axisMultMix}, true};

    auto tracksTuple = std::make_tuple(V0s, tracks);
    Pair<FilteredCollisions, V0TrackCandidate, FilteredTracks, MixedBinning> pairs{binningOnVtxAndMult, General.cfgMinMixEventNum, -1, collisions, tracksTuple, &cache}; // -1 is the number of the bin to skip
    for (auto it = pairs.begin(); it != pairs.end(); it++) {
      auto& [collision1, v0s1, collision2, tracks2] = *it;

      if (!collision1.sel8() || !collision2.sel8()) { // Doing this at the top of mixed events loop to reduce computation (This cut is also there inside eventSelected)
        continue;
      }

      if (!eventRct(collision1, false) || !eventRct(collision2, false)) {
        continue;
      }

      auto tracks1 = tracks.sliceByCached(o2::aod::track::collisionId, collision1.globalIndex(), this->cache);

      auto cent1 = getCentrality(collision1);
      auto cent2 = getCentrality(collision2);

      if (EvSel.cfgUseAdditionalEventCut && !eventSelected(collision1, tracks1.size(), cent1, false)) {
        continue;
      }
      if (EvSel.cfgUseAdditionalEventCut && !eventSelected(collision2, tracks2.size(), cent2, false)) {
        continue;
      }

      if (!(collision1.has_foundFT0() && collision2.has_foundFT0())) {
        continue;
      }

      auto bc = collision1.bc_as<aod::BCsWithTimestamps>();
      int currentRunNumber = bc.runNumber();
      if (!General.cfgRunRemoveList.value.empty()) {
        if (!isGoodRun(currentRunNumber)) { // Rejects runs if bad run number
          continue;
        }
      }

      loadAlignParam(bc.timestamp());
      loadCorrection(bc.timestamp());

      auto multiplicity1 = static_cast<double>(tracks1.size());
      auto multiplicity2 = static_cast<double>(tracks2.size());

      if (EvSel.cfgSelCollByNch && General.cfgStrictTrackCounter) {
        nchCounter(tracks1, multiplicity1);
        if (EvSel.cfgUseCol2ForMixedEvSel) {
          nchCounter(tracks2, multiplicity2);
        }
      }

      if (EvSel.cfgSelCollByNch && (multiplicity1 > EvSel.cfgMaxMultForCorrelations || multiplicity1 < EvSel.cfgMinMultForCorrelations)) {
        continue;
      }
      if (EvSel.cfgSelCollByNch && EvSel.cfgUseCol2ForMixedEvSel && (multiplicity2 > EvSel.cfgMaxMultForCorrelations || multiplicity2 < EvSel.cfgMinMultForCorrelations)) {
        continue;
      }
      if (!EvSel.cfgSelCollByNch && (cent1 > EvSel.cfgMaxCentForCorrelations || cent1 < EvSel.cfgMinCentForCorrelations)) {
        continue;
      }
      if (!EvSel.cfgSelCollByNch && EvSel.cfgUseCol2ForMixedEvSel && (cent2 > EvSel.cfgMaxCentForCorrelations || cent2 < EvSel.cfgMinCentForCorrelations)) {
        continue;
      }

      histos.fill(HIST("eventcount"), MixedEvent);
      auto eventClass = (EvSel.cfgSelCollByNch) ? multiplicity1 : cent1;

      float eventWeight = 1.0f;

      if (Weights.cfgUseEventWeights) {
        eventWeight = 1.0f / it.currentWindowNeighbours();
      }
      float weightCent = 1.0f;
      if (!EvSel.cfgSelCollByNch) {
        if (!getCentralityWeight(weightCent, cent1)) {
          continue; // or continue in a loop
        }
      }

      const auto& ft0 = collision2.foundFT0();
      if (General.cfgAnalyzeTPCFT0A) {
        fillCorrelationsTPCFT0(v0s1, ft0, collision1.posZ(), collision1.posY(), collision1.posX(), MixedEvent, eventClass, IndexFT0A, eventWeight * weightCent);
      }
      if (General.cfgAnalyzeTPCFT0C) {
        fillCorrelationsTPCFT0(v0s1, ft0, collision1.posZ(), collision1.posY(), collision1.posX(), MixedEvent, eventClass, IndexFT0C, eventWeight * weightCent);
      }
    }
  }
  PROCESS_SWITCH(CorrReso, processMixedTpcFt0, "Process mixed events for TPC-FT0 correlations", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{
    adaptAnalysisTask<CorrReso>(cfgc),
  };
}
