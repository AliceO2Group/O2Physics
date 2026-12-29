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

/// \file flowGenericFramework.cxx
/// \brief Task to analyse angular and transverse momentum correlations with GFW
/// \author Emil Gorm Nielsen, NBI, emil.gorm.nielsen@cern.ch

#include "PWGCF/GenericFramework/Core/FlowContainer.h"
#include "PWGCF/GenericFramework/Core/FlowPtContainer.h"
#include "PWGCF/GenericFramework/Core/GFW.h"
#include "PWGCF/GenericFramework/Core/GFWConfig.h"
#include "PWGCF/GenericFramework/Core/GFWWeights.h"
#include "PWGCF/GenericFramework/DataModel/GfwDerived.h"
#include "PWGLF/DataModel/LFStrangenessTables.h"

#include "Common/CCDB/EventSelectionParams.h"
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
#include <DataFormatsParameters/GRPMagField.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Array2D.h>
#include <Framework/Configurable.h>
#include <Framework/Expressions.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/runDataProcessing.h>
#include <ReconstructionDataFormats/PID.h>

#include <TF1.h>
#include <TH1.h>
#include <TH3.h>
#include <TNamed.h>
#include <TObjArray.h>
#include <TPDGCode.h>
#include <TProfile.h>
#include <TRandom3.h>
#include <TString.h>

#include <sys/types.h>

#include <RtypesCore.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <ios>
#include <iterator>
#include <map>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::analysis::genericframework;

#define O2_DEFINE_CONFIGURABLE(NAME, TYPE, DEFAULT, HELP) Configurable<TYPE> NAME{#NAME, (DEFAULT), (HELP)}; // NOLINT(bugprone-macro-parentheses)

constexpr float DefaultMagneticFieldCut = 99999.f;

template <typename T>
auto projectMatrix(Array2D<T> const& mat, std::array<float, 6>& array1, std::array<float, 6>& array2, std::array<float, 6>& array3)
{
  for (auto j = 0; j < static_cast<int>(mat.rows); ++j) {
    array1[j] = mat(j, 0);
    array2[j] = mat(j, 1);
    array3[j] = mat(j, 2);
  }
  return;
}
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

// static constexpr float LongArrayFloat[3][20] = {{1.1, 1.2, 1.3, -1.1, -1.2, -1.3, 1.1, 1.2, 1.3, -1.1, -1.2, -1.3, 1.1, 1.2, 1.3, -1.1, -1.2, -1.3, 1.1, 1.2}, {2.1, 2.2, 2.3, -2.1, -2.2, -2.3, 1.1, 1.2, 1.3, -1.1, -1.2, -1.3, 1.1, 1.2, 1.3, -1.1, -1.2, -1.3, 1.1, 1.2}, {3.1, 3.2, 3.3, -3.1, -3.2, -3.3, 1.1, 1.2, 1.3, -1.1, -1.2, -1.3, 1.1, 1.2, 1.3, -1.1, -1.2, -1.3, 1.1, 1.2}};
// static constexpr int LongArrayInt[3][20] = {{1, 1, 1, 0, 0, 0, 1, 1, 1, 0, 0, 0, 1, 1, 1, 0, 0, 0, 1, 1}, {2, 2, 2, 0, 0, 0, 1, 1, 1, 0, 0, 0, 1, 1, 1, 0, 0, 0, 1, 1}, {3, 3, 3, 0, 0, 0, 1, 1, 1, 0, 0, 0, 1, 1, 1, 0, 0, 0, 1, 1}};
static constexpr std::array<std::array<float, 3>, 20> LongArrayFloat = {{{{1.1, 2.1, 3.1}}, {{1.2, 2.2, 3.2}}, {{1.3, 2.3, 3.3}}, {{-1.1, -2.1, -3.1}}, {{-1.2, -2.2, -3.2}}, {{-1.3, -2.3, -3.3}}, {{1.1, 1.1, 1.1}}, {{1.2, 1.2, 1.2}}, {{1.3, 1.3, 1.3}}, {{-1.1, -1.1, -1.1}}, {{-1.2, -1.2, -1.2}}, {{-1.3, -1.3, -1.3}}, {{1.1, 1.1, 1.1}}, {{1.2, 1.2, 1.2}}, {{1.3, 1.3, 1.3}}, {{-1.1, -1.1, -1.1}}, {{-1.2, -1.2, -1.2}}, {{-1.3, -1.3, -1.3}}, {{1.1, 1.1, 1.1}}, {{1.2, 1.2, 1.2}}}};
static constexpr std::array<std::array<int, 3>, 20> LongArrayInt = {{{{1, 2, 3}}, {{1, 2, 3}}, {{1, 2, 3}}, {{0, 0, 0}}, {{0, 0, 0}}, {{0, 0, 0}}, {{1, 1, 1}}, {{1, 1, 1}}, {{1, 1, 1}}, {{0, 0, 0}}, {{0, 0, 0}}, {{0, 0, 0}}, {{1, 1, 1}}, {{1, 1, 1}}, {{1, 1, 1}}, {{0, 0, 0}}, {{0, 0, 0}}, {{0, 0, 0}}, {{1, 1, 1}}, {{1, 1, 1}}}};
static constexpr std::array<std::array<double, 2>, 4> LongArrayDouble = {{{{-0.8, -0.5}}, {{0.5, 0.8}}, {{-2, -2}}, {{-2, -2}}}};

struct FlowGenericFramework {
  O2_DEFINE_CONFIGURABLE(cfgNbootstrap, int, 10, "Number of subsamples")
  O2_DEFINE_CONFIGURABLE(cfgMpar, int, 8, "Highest order of pt-pt correlations")
  O2_DEFINE_CONFIGURABLE(cfgCentEstimator, int, 0, "0:FT0C; 1:FT0CVariant1; 2:FT0M; 3:FT0A, 4:NTPV, 5:NGlobal, 6:MFT")
  struct : ConfigurableGroup {
    O2_DEFINE_CONFIGURABLE(cfgRunByRun, bool, false, "Use run-by-run NUA");
    O2_DEFINE_CONFIGURABLE(cfgFillWeights, bool, false, "Fill NUA weights");
    O2_DEFINE_CONFIGURABLE(cfgFillQA, bool, false, "Fill QA histograms");
    O2_DEFINE_CONFIGURABLE(cfgFillV0QA, bool, true, "Fill QA histograms for V0 reconstruction");
    O2_DEFINE_CONFIGURABLE(cfgRejectXiFeeddown, bool, false, "Veto reconstructed MC Lambdas from charged or neutral Xi decays");
    O2_DEFINE_CONFIGURABLE(cfgFillRunByRunQA, bool, false, "Fill histograms on a run-by-run basis");
    O2_DEFINE_CONFIGURABLE(cfgAnalyseChargedHadrons, bool, true, "Store radial-flow and fraction outputs for charged tracks, pions, kaons, and protons");
    O2_DEFINE_CONFIGURABLE(cfgAnalyseK0Lambda, bool, true, "Store radial-flow and fraction outputs for K0 and Lambda candidates");
    O2_DEFINE_CONFIGURABLE(cfgUsePID, bool, true, "Enable PID information");
    O2_DEFINE_CONFIGURABLE(cfgUsePIDTotal, bool, false, "use fraction of PID total");
  } cfgFill;
  struct : ConfigurableGroup {
    O2_DEFINE_CONFIGURABLE(cfgUseCentralMoments, bool, true, "Use central moments in vn-pt calculations");
    O2_DEFINE_CONFIGURABLE(cfgUseGapMethod, bool, false, "Use gap method in vn-pt calculations");
    O2_DEFINE_CONFIGURABLE(cfgUsePtCorrWeights, bool, true, "Enable or disable the use of multiplicity-based event weighting for pt-pt correlations");
    O2_DEFINE_CONFIGURABLE(cfgUseMultiplicityFlowWeights, bool, true, "Enable or disable the use of multiplicity-based event weighting for azimuthal correlations");
    O2_DEFINE_CONFIGURABLE(cfgUseMultiplicityFractionWeights, bool, false, "Enable or disable the use of multiplicity-based event weighting for the spectral fraction");
    O2_DEFINE_CONFIGURABLE(cfgStoreCombinedFractionWeights, bool, false, "Store additional V02 fractions weighted by flow tuples times dnsV02, and V0 fractions and mean pT weighted by corrDen[1] times dnsV0");
    Configurable<std::vector<int>> cfgFlowProfileWeightModes{"cfgFlowProfileWeightModes", {}, "Per cfgCorrConfig: 0 uses the flow tuple denominator, 1 uses that denominator times dnsV02; empty keeps legacy behavior"};
  } cfgMethod;
  struct : ConfigurableGroup {
    O2_DEFINE_CONFIGURABLE(cfgEfficiencyPath, std::string, "", "CCDB path to efficiency object");
    O2_DEFINE_CONFIGURABLE(cfgUsePIDEfficiencies, bool, false, "Use species dependent efficiencies");
    O2_DEFINE_CONFIGURABLE(cfgUse2DEfficiency, bool, false, "Toggle the use of 2D (pt, centrality) efficiency versus centrality integrated efficiency");
    O2_DEFINE_CONFIGURABLE(cfgUseDensityDependentCorrection, bool, false, "Use density dependent efficiency correction based on Run 2 measurements");
  } cfgEfficiency;
  O2_DEFINE_CONFIGURABLE(cfgAcceptance, std::string, "", "CCDB path to acceptance object")
  struct : ConfigurableGroup {
    Configurable<std::pair<float, float>> cfgEtaNptV02{"cfgEtaNptV02", {-0.5, 0.5}, "eta cut for v02 fractional spectra"};
    Configurable<std::pair<float, float>> cfgEtaNptV0{"cfgEtaNptV0", {-0.5, 0.5}, "eta cut for v0 fractional spectra"};
    Configurable<std::pair<float, float>> cfgEta{"cfgEta", {-0.8, 0.8}, "eta cut"};
    Configurable<std::pair<float, float>> cfgEtaNch{"cfgEtaNch", {-0.5, 0.5}, "eta cut for nch selection"};
    Configurable<std::pair<float, float>> cfgEtaPtPt{"cfgEtaPtPt", {-0.5, 0.5}, "eta for pt-pt correlation"};
    O2_DEFINE_CONFIGURABLE(cfgPtMin, float, 0.2, "minimum pt (GeV/c)");
    O2_DEFINE_CONFIGURABLE(cfgPtmax, float, 10, "maximum pt (GeV/c)");
  } cfgKinematics;
  Configurable<LabeledArray<double>> cfgPtPtGaps{"cfgPtPtGaps", {LongArrayDouble.front().data(), 4, 2, {"subevent 1", "subevent 2", "subevent 3", "subevent 4"}, {"etamin", "etamax"}}, "{etamin,etamax} for all ptpt-subevents"};
  O2_DEFINE_CONFIGURABLE(cfgVtxZ, float, 10, "vertex cut (cm)");
  struct : ConfigurableGroup {
    O2_DEFINE_CONFIGURABLE(cfgDCAxyNSigma, float, 7, "Cut on number of sigma deviations from expected DCA in the transverse direction");
    O2_DEFINE_CONFIGURABLE(cfgDCAxyPtDep, std::string, "(0.0105 + 0.0350/(x^1.1))", "Functional form of pt-dependent 7 sigma DCAxy cut");
    O2_DEFINE_CONFIGURABLE(cfgDCAzPtDep, std::string, "(0.0105 + 0.0350/(x^1.1))", "Functional form of pt-dependent DCAz cut");
    O2_DEFINE_CONFIGURABLE(cfgDCAz, float, 2, "Cut on DCA in the longitudinal direction (cm)");
    O2_DEFINE_CONFIGURABLE(cfgNTPCCls, float, 50, "Cut on number of TPC clusters found");
    O2_DEFINE_CONFIGURABLE(cfgNTPCXrows, float, 70, "Cut on number of TPC crossed rows");
    O2_DEFINE_CONFIGURABLE(cfgMinNITSCls, float, 5, "Cut on minimum number of ITS clusters found");
    O2_DEFINE_CONFIGURABLE(cfgNTPCClsDaughters, float, 50, "Cut on number of TPC clusters found of V0 daughter tracks");
    O2_DEFINE_CONFIGURABLE(cfgNTPCXrowsDaughters, float, 70, "Cut on number of TPC crossed rows of V0 daughter tracks");
    O2_DEFINE_CONFIGURABLE(cfgMinNITSClsDaughters, float, 5, "Cut on minimum number of ITS clusters found of V0 daughter tracks");
    O2_DEFINE_CONFIGURABLE(cfgChi2PrITSCls, float, 36, "Cut on chi^2 per ITS clusters found");
    O2_DEFINE_CONFIGURABLE(cfgChi2PrTPCCls, float, 2.5, "Cut on chi^2 per TPC clusters found");
    O2_DEFINE_CONFIGURABLE(cfgTPCSectorCut, bool, false, "Cut on pt-phi distribution");
    O2_DEFINE_CONFIGURABLE(cfgIsPVContributor, bool, false, "Select tracks contributing to the PV");
  } cfgTrackCuts;
  struct : ConfigurableGroup {
    O2_DEFINE_CONFIGURABLE(cfgNoSameBunchPileupCut, bool, true, "NoSameBunchPileupCut");
    O2_DEFINE_CONFIGURABLE(cfgIsGoodZvtxFT0vsPV, bool, true, "IsGoodZvtxFT0vsPV");
    O2_DEFINE_CONFIGURABLE(cfgIsGoodITSLayersAll, bool, true, "IsGoodITSLayersAll");
    O2_DEFINE_CONFIGURABLE(cfgNoCollInTimeRangeStandard, bool, false, "NoCollInTimeRangeStandard");
    O2_DEFINE_CONFIGURABLE(cfgNoCollInRofStandard, bool, false, "NoCollInRofStandard");
    O2_DEFINE_CONFIGURABLE(cfgNoHighMultCollInPrevRof, bool, false, "NoHighMultCollInPrevRof");
    O2_DEFINE_CONFIGURABLE(cfgNoITSROFrameBorder, bool, false, "NoITSROFrameBorder");
    O2_DEFINE_CONFIGURABLE(cfgNoTimeFrameBorder, bool, false, "NoTimeFrameBorder");
    O2_DEFINE_CONFIGURABLE(cfgTVXinTRD, bool, false, "TVXinTRD - Use TVXinTRD (reject TRD triggered events)");
    O2_DEFINE_CONFIGURABLE(cfgIsVertexITSTPC, bool, false, "IsVertexITSTPC - Selects collisions with at least one ITS-TPC track");
  } cfgEventCutFlags;
  struct : ConfigurableGroup {
    O2_DEFINE_CONFIGURABLE(cfgUseNch, bool, false, "Do correlations as function of Nch");
    O2_DEFINE_CONFIGURABLE(cfgUseNchCorrection, int, 1, "Use correction for Nch; 0: Use size of tracks table, 1: Use efficiency-corrected Nch values, 2: Use uncorrected Nch values");
    O2_DEFINE_CONFIGURABLE(cfgOccupancySelection, int, -999, "Max occupancy selection, -999 to disable");
    O2_DEFINE_CONFIGURABLE(cfgMagField, float, 99999, "Configurable magnetic field; default CCDB will be queried");
    O2_DEFINE_CONFIGURABLE(cfgMultCut, bool, false, "Use additional event cut on mult correlations");
  } cfgEventSelection;
  Configurable<std::vector<double>> cfgTrackDensityP0{"cfgTrackDensityP0", std::vector<double>{0.7217476707, 0.7384792571, 0.7542625668, 0.7640680200, 0.7701951667, 0.7755299053, 0.7805901710, 0.7849446786, 0.7957356586, 0.8113039262, 0.8211968966, 0.8280558878, 0.8329342135}, "parameter 0 for track density efficiency correction"};
  Configurable<std::vector<double>> cfgTrackDensityP1{"cfgTrackDensityP1", std::vector<double>{-2.169488e-05, -2.191913e-05, -2.295484e-05, -2.556538e-05, -2.754463e-05, -2.816832e-05, -2.846502e-05, -2.843857e-05, -2.705974e-05, -2.477018e-05, -2.321730e-05, -2.203315e-05, -2.109474e-05}, "parameter 1 for track density efficiency correction"};
  struct : ConfigurableGroup {
    Configurable<std::vector<double>> cfgMultGlobalCutPars{"cfgMultGlobalCutPars", std::vector<double>{2272.16, -76.6932, 1.01204, -0.00631545, 1.59868e-05, 136.336, -4.97006, 0.121199, -0.0015921, 7.66197e-06}, "Global vs FT0C multiplicity cut parameter values"};
    Configurable<std::vector<double>> cfgMultPVCutPars{"cfgMultPVCutPars", std::vector<double>{3074.43, -106.192, 1.46176, -0.00968364, 2.61923e-05, 182.128, -7.43492, 0.193901, -0.00256715, 1.22594e-05}, "PV vs FT0C multiplicity cut parameter values"};
    Configurable<std::vector<double>> cfgMultGlobalPVCutPars{"cfgMultGlobalPVCutPars", std::vector<double>{-0.223013, 0.715849, 0.664242, 0.0829653, -0.000503733, 1.21185e-06}, "Global vs PV multiplicity cut parameter values"};
    O2_DEFINE_CONFIGURABLE(cfgMultCorrHighCutFunction, std::string, "[0] + [1]*x + [2]*x*x + [3]*x*x*x + [4]*x*x*x*x + 3.*([5] + [6]*x + [7]*x*x + [8]*x*x*x + [9]*x*x*x*x)", "Functional for multiplicity correlation cut");
    O2_DEFINE_CONFIGURABLE(cfgMultCorrLowCutFunction, std::string, "[0] + [1]*x + [2]*x*x + [3]*x*x*x + [4]*x*x*x*x - 3.*([5] + [6]*x + [7]*x*x + [8]*x*x*x + [9]*x*x*x*x)", "Functional for multiplicity correlation cut");
    O2_DEFINE_CONFIGURABLE(cfgMultGlobalPVCorrCutFunction, std::string, "[0] + [1]*x + 3*([2] + [3]*x + [4]*x*x + [5]*x*x*x)", "Functional for global vs pv multiplicity correlation cut");
    O2_DEFINE_CONFIGURABLE(cfgMultGlobalASideCorrCutFunction, std::string, "[0]+[1]*x+[2]*x*x+[3]*x*x*x+[4]*x*x*x*x + [10]*([5]+[6]*x+[7]*x*x+[8]*x*x*x+[9]*x*x*x*x)", "Functional for global vs V0A multiplicity low correlation cut");
    Configurable<std::vector<double>> cfgMultGlobalV0ACutPars{"cfgMultGlobalV0ACutPars", std::vector<double>{567.785, 172.715, 0.77888, -0.00693466, 1.40564e-05, 679.853, 66.8068, -0.444332, 0.00115002, -4.92064e-07}, "Global vs FV0A multiplicity cut parameter values"};
    Configurable<std::vector<double>> cfgMultGlobalT0ACutPars{"cfgMultGlobalT0ACutPars", std::vector<double>{241.618, 61.8402, 0.348049, -0.00306078, 6.20357e-06, 315.235, 29.1491, -0.188639, 0.00044528, -9.08912e-08}, "Global vs FT0A multiplicity cut parameter values"};
    O2_DEFINE_CONFIGURABLE(cfgGlobalV0ALowSigma, float, -3, "Number of sigma deviations below expected value in global vs V0A correlation");
    O2_DEFINE_CONFIGURABLE(cfgGlobalV0AHighSigma, float, 4, "Number of sigma deviations above expected value in global vs V0A correlation");
    O2_DEFINE_CONFIGURABLE(cfgGlobalT0ALowSigma, float, -3., "Number of sigma deviations below expected value in global vs T0A correlation");
    O2_DEFINE_CONFIGURABLE(cfgGlobalT0AHighSigma, float, 4, "Number of sigma deviations above expected value in global vs T0A correlation");
  } cfgMultCorrCuts;
  Configurable<LabeledArray<float>> nSigmas{"nSigmas", {LongArrayFloat.front().data(), 6, 3, {"pos_pi", "pos_ka", "pos_pr", "neg_pi", "neg_ka", "neg_pr"}, {"TPC", "TOF", "ITS"}}, "Labeled array for n-sigma values for TPC, TOF, ITS for pions, kaons, protons (positive and negative)"};
  Configurable<LabeledArray<float>> resonanceCuts{"resonanceCuts", {LongArrayFloat.front().data(), 14, 3, {"cos_PAs", "massMin", "massMax", "PosTrackPt", "NegTrackPt", "DCAPosToPVMin", "DCANegToPVMin", "DCAxDaughters", "Lifetime", "RadiusMin", "RadiusMax", "Rapidity", "ArmPodMin", "MassRejection"}, {"K0", "Lambda", "Phi"}}, "Labeled array (float) for various cuts on resonances"};
  Configurable<LabeledArray<int>> resonanceSwitches{"resonanceSwitches", {LongArrayInt.front().data(), 8, 3, {"UseParticle", "UseCosPA", "NMassBins", "UseDCAxDaughters", "UseProperLifetime", "UseV0Radius", "UseArmPodCut", "UseCompetingMassRejection"}, {"K0", "Lambda", "Phi"}}, "Labeled array (int) for various cuts on resonances"};

  struct : ConfigurableGroup {
    O2_DEFINE_CONFIGURABLE(cfgUseOnlyTPC, bool, true, "Use only TPC PID for daughter selection");
    O2_DEFINE_CONFIGURABLE(cfgDaughterPIDRejection, bool, false, "Require daughter PID for non-derived V0s (systematic variation)");
    O2_DEFINE_CONFIGURABLE(cfgUseAsymmetricPID, bool, false, "Use asymmetric PID cuts");
    O2_DEFINE_CONFIGURABLE(cfgTPCNsigmaCut, float, 3.0f, "TPC N-sigma cut for pions, kaons, protons");
    O2_DEFINE_CONFIGURABLE(cfgUseStrictPID, bool, true, "Use strict PID cuts for TPC");
    O2_DEFINE_CONFIGURABLE(cfgTofPtCut, float, 0.5, "pt cut on TOF for PID");
    O2_DEFINE_CONFIGURABLE(cfgUseItsPID, bool, true, "Use ITS PID for particle identification");
    O2_DEFINE_CONFIGURABLE(cfgK0SignalMin, float, 0.48, "Minimum cut on K0 mT signal");
    O2_DEFINE_CONFIGURABLE(cfgK0SignalMax, float, 0.51, "Maximum cut on K0 mT signal");
    O2_DEFINE_CONFIGURABLE(cfgLambdaSignalMin, float, 1.1, "Minimum cut on Lambda mT signal");
    O2_DEFINE_CONFIGURABLE(cfgLambdaSignalMax, float, 1.3, "Maximum cut on Lambda mT signal");
    O2_DEFINE_CONFIGURABLE(cfgK0SideBand1Min, float, 0.44, "Minimum cut on K0 side band 1");
    O2_DEFINE_CONFIGURABLE(cfgK0SideBand1Max, float, 0.47, "Maximum cut on K0 side band 1");
    O2_DEFINE_CONFIGURABLE(cfgK0SideBand2Min, float, 0.52, "Minimum cut on K0 side band 2");
    O2_DEFINE_CONFIGURABLE(cfgK0SideBand2Max, float, 0.56, "Maximum cut on K0 side band 2");
    O2_DEFINE_CONFIGURABLE(cfgLambdaSideBand1Min, float, 1.0, "Minimum cut on Lambda side band 1");
    O2_DEFINE_CONFIGURABLE(cfgLambdaSideBand1Max, float, 1.05, "Maximum cut on Lambda side band 1");
    O2_DEFINE_CONFIGURABLE(cfgLambdaSideBand2Min, float, 1.4, "Minimum cut on Lambda side band 2");
    O2_DEFINE_CONFIGURABLE(cfgLambdaSideBand2Max, float, 1.6, "Maximum cut on Lambda side band 2");
  } cfgPIDCuts;

  struct : ConfigurableGroup {
    O2_DEFINE_CONFIGURABLE(cfgTrackSelectionMask, uint32_t, static_cast<uint32_t>(aod::gfwtrack::NominalMask), "Required GFW-derived track-selection bits");
    O2_DEFINE_CONFIGURABLE(cfgK0SelectionMask, uint32_t, static_cast<uint32_t>(aod::gfwv0candidate::kNominal), "Required derived K0S bits (1 nominal, 2 daughter PID)");
    O2_DEFINE_CONFIGURABLE(cfgLambdaSelectionMask, uint32_t, static_cast<uint32_t>(aod::gfwv0candidate::kNominal), "Required derived Lambda and anti-Lambda bits (1 nominal, 2 daughter PID)");
    O2_DEFINE_CONFIGURABLE(cfgPidWindow, int, static_cast<int>(aod::gfwtrack::PidWindowNominal), "PID window in GFW-derived track bits: 0 nominal, 1 tight, 2 loose");
  } cfgDerived;

  Configurable<GFWBinningCuts> cfgGFWBinning{"cfgGFWBinning", {40, 16, 72, 300, 0, 3000, 0.2, 10.0, 0.2, 3.0, {0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.25, 1.5, 1.75, 2, 2.25, 2.5, 2.75, 3, 3.25, 3.5, 3.75, 4, 4.5, 5, 5.5, 6, 7, 8, 9, 10}, {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60, 61, 62, 63, 64, 65, 66, 67, 68, 69, 70, 71, 72, 73, 74, 75, 76, 77, 78, 79, 80, 81, 82, 83, 84, 85, 86, 87, 88, 89, 90}}, "Configuration for binning"};
  Configurable<GFWRegions> cfgRegions{"cfgRegions", {{"refN", "refP", "refFull"}, {-0.8, 0.4, -0.8}, {-0.4, 0.8, 0.8}, {0, 0, 0}, {1, 1, 1}}, "Configurations for GFW regions"};

  Configurable<GFWCorrConfigs> cfgCorrConfig{"cfgCorrConfig", {{"refP {2} refN {-2}", "refP {3} refN {-3}", "refP {4} refN {-4}", "refFull {2 -2}", "refFull {2 2 -2 -2}"}, {"ChGap22", "ChGap32", "ChGap42", "ChFull22", "ChFull24"}, {0, 0, 0, 0, 0}, {15, 1, 1, 0, 0}}, "Configurations for each correlation to calculate"};
  Configurable<GFWCorrConfigs> cfgCorrConfigV02{"cfgCorrConfigV02", {{"refP {2} refN {-2}", "refP {3} refN {-3}", "refP {4} refN {-4}"}, {"ChGap22", "ChGap32", "ChGap42"}, {1, 1, 1}, {0, 0, 0}}, "Configurations for each radial flow correlation to calculate"};
  Configurable<GFWCorrConfigs> cfgCorrConfigV0{"cfgCorrConfigV0", {{"refP {2} refN {-2}", "refP {3} refN {-3}", "refP {4} refN {-4}"}, {"ChGap22", "ChGap32", "ChGap42"}, {1, 1, 1}, {0, 0, 0}}, "Configurations for each radial flow correlation to calculate"};

  ConfigurableAxis axisNsigmaTPC{"axisNsigmaTPC", {80, -5, 5}, "nsigmaTPC axis"};
  ConfigurableAxis axisNsigmaTOF{"axisNsigmaTOF", {80, -5, 5}, "nsigmaTOF axis"};
  ConfigurableAxis axisFeeddownXiPt{"axisFeeddownXiPt", {VARIABLE_WIDTH, 0, 0.1, 0.5, 0.9, 1.1, 1.3, 1.5, 1.7, 1.9, 2.1, 2.3, 2.5, 2.7, 2.9, 3.9, 4.9, 5.9, 9.9, 16.0}, "Xi pt axis for Lambda feeddown correction"};

  struct GFWMemberCache {
    std::vector<double> ptbinning = {0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2, 2.2, 2.4, 2.6, 2.8, 3, 3.5, 4, 5, 6, 8, 10};
    float ptpoilow = 0.2;
    float ptpoiup = 10.0;
    float ptreflow = 0.2;
    float ptrefup = 3.0;
    float ptlow = 0.2;
    float ptup = 10.0;
    int etabins = 100;
    float etalow = -1;
    float etaup = 1;
    int vtxZbins = 40;
    float vtxZlow = -10.0;
    float vtxZup = 10.0;
    int phibins = 72;
    float philow = 0.0;
    float phiup = o2::constants::math::TwoPI;
    int nchbins = 300;
    float nchlow = 0;
    float nchup = 3000;
    std::vector<double> centbinning = std::vector<double>(90);
    GFWRegions regions;
    GFWCorrConfigs configs;
    GFWCorrConfigs configsV02;
    GFWCorrConfigs configsV0;
    std::vector<std::pair<double, double>> etagapsPtPt;
    std::vector<double> multGlobalCorrCutPars;
    std::vector<double> multPVCorrCutPars;
    std::vector<double> multGlobalPVCorrCutPars;
    std::vector<double> multGlobalV0ACutPars;
    std::vector<double> multGlobalT0ACutPars;
  } gfwMemberCache;

  //  Connect to ccdb
  Service<ccdb::BasicCCDBManager> ccdb{};
  Service<o2::framework::O2DatabasePDG> pdgDB{};

  o2::aod::ITSResponse itsResponse;

  struct Config {
    TH1* mEfficiency = nullptr;
    std::vector<TH1*> mPIDEfficiencies;
    std::vector<GFWWeights*> mAcceptance;
    std::map<int, std::vector<std::shared_ptr<GFWWeights>>> mAcceptanceByRun;
    bool correctionsLoaded = false;
  } cfg;

  // Define output
  OutputObj<FlowContainer> fFC{"FlowContainer"};
  OutputObj<FlowPtContainer> fFCpt{"FlowPtContainer"};
  OutputObj<FlowContainer> fFCgen{"FlowContainer_gen"};
  OutputObj<FlowPtContainer> fFCptGen{"FlowPtContainer_gen"};
  HistogramRegistry registry{"registry"};
  HistogramRegistry registryGen{"registryGen"};
  HistogramRegistry registryQA{"registryQA"};

  std::array<std::array<float, 3>, 14> resoCutVals{};
  std::array<std::array<int, 3>, 8> resoSwitchVals{};
  std::array<float, 6> tofNsigmaCut{};
  std::array<float, 6> itsNsigmaCut{};
  std::array<float, 6> tpcNsigmaCut{};

  enum FractionSetup {
    FractionV02 = 0,
    FractionV0,
    FractionSetupCount
  };
  enum EfficiencyStep {
    EfficiencyGenerated = 0,
    EfficiencyReconstructed,
    EfficiencyStepCount
  };

  // QA outputs
  std::map<int, std::vector<std::shared_ptr<TH1>>> th1sList;
  std::map<int, std::vector<std::shared_ptr<TH3>>> th3sList;
  std::array<std::vector<std::unique_ptr<TH1>>, FractionSetupCount> histosNpt;
  std::array<std::vector<std::unique_ptr<TH1>>, FractionSetupCount> histosResoNpt;
  enum OutputTH1Names {
    Phi = 0,
    Eta,
    VtxZ,
    Mult,
    Cent,
    EventSel,
    TH1NameCount
  };
  // NUA outputs
  enum OutputTH3Names {
    NUAref = 0,
    NUAch,
    NUApi,
    NUAka,
    NUApr,
    PtPhiMult,
    TH3NameCount
  };
  enum CentEstimators {
    CentFT0C = 0,
    CentFT0CVariant1,
    CentFT0M,
    CentFV0A,
    CentNTPV,
    CentNGlobal,
    CentMFT
  };
  std::map<int, std::string> centNamesMap = {{CentFT0C, "FT0C"}, {CentFT0CVariant1, "FT0C variant1"}, {CentFT0M, "FT0M"}, {CentFV0A, "FV0A"}, {CentNTPV, "NTPV"}, {CentNGlobal, "NGlobal"}, {CentMFT, "MFT"}};

  enum EventSelFlags {
    FilteredEvent = 1,
    Sel8,
    Occupancy,
    TVXinTRD,
    NoSameBunchPileup,
    IsGoodZvtxFT0vsPV,
    NoCollInTimeRangeStandard,
    NoCollInRofStandard,
    NoHighMultCollInPrevRof,
    NoTimeFrameBorder,
    NoITSROFrameBorder,
    IsVertexITSTPC,
    IsGoodITSLayersAll,
    MultCuts,
    TrackCent
  };
  struct EventCut {
    bool enabled;
    int histBin;
    int flag; // just store the enum
  };
  std::vector<EventCut> eventcutflags;
  enum Particles {
    Pions,
    Kaons,
    Protons
  };
  enum ParticleIDs {
    ChargedID = 0,
    PionID,
    KaonID,
    ProtonID,
    SpeciesCount
  };
  enum EfficiencySpecies {
    EfficiencyCharged = 0,
    EfficiencyPion,
    EfficiencyKaon,
    EfficiencyProton,
    EfficiencyK0,
    EfficiencyLambda,
    EfficiencySpeciesCount
  };
  enum V0EfficiencyStage {
    V0EfficiencyCandidate = 0,
    V0EfficiencyDaughterMCLabels,
    V0EfficiencyDaughterMothers,
    V0EfficiencyCommonPrimaryMother,
    V0EfficiencyMotherSpecies,
    V0EfficiencyMotherRapidity,
    V0EfficiencySelection,
    V0EfficiencyGeneratedDaughterEta,
    V0EfficiencyRecoDaughterEta,
    V0EfficiencyFilled,
    V0EfficiencyStageCount
  };
  enum V0EfficiencyDaughterPdgCategory {
    V0EfficiencyDaughterOther = 0,
    V0EfficiencyDaughterPiPlus,
    V0EfficiencyDaughterPiMinus,
    V0EfficiencyDaughterProton,
    V0EfficiencyDaughterAntiProton,
    V0EfficiencyDaughterElectron,
    V0EfficiencyDaughterPositron,
    V0EfficiencyDaughterKaon,
    V0EfficiencyDaughterPdgCategoryCount
  };
  enum LambdaFeeddownSpecies {
    FeeddownLambdaFromXiMinus = 0,
    FeeddownAntiLambdaFromXiPlus,
    LambdaFeeddownSpeciesCount
  };
  enum ResoIDs {
    K0Sideband1 = 0,
    K0Signal,
    K0Sideband2,
    LambdaSideband1,
    LambdaSignal,
    LambdaSideband2,
    ResonanceCount
  };
  enum DataType {
    Reco,
    Gen
  };
  enum OutputSpecies {
    K0 = 0,
    Lambda,
    PhiMeson,
    LambdaBar,
    RefParticle,
    OutputSpeciesCount
  };
  enum ParticleCuts {
    CosPA = 0,
    MassMin,
    MassMax,
    PosTrackPt,
    NegTrackPt,
    DCAPosToPVMin,
    DCANegToPVMin,
    DCAxDaughters,
    LifeTime,
    RadiusMin,
    RadiusMax,
    Rapidity,
    ArmPodMin,
    MassRejection
  };
  enum ParticleSwitches {
    UseParticle = 0,
    UseCosPA,
    MassBins,
    UseDCAxDaughters,
    UseProperLifetime,
    UseV0Radius,
    UseArmPodCut,
    UseCompetingMassRejection
  };
  enum V0SelectionFlags {
    FillCandidate = 1,
    FillDaughterPt,
    FillMassCut,
    FillRapidityCut,
    FillDCAtoPV,
    FillDCAxDaughters,
    FillV0Radius,
    FillCosPA,
    FillProperLifetime,
    FillArmPodCut,
    FillCompetingMass,
    FillDaughterTrackSelected,
    FillV02DaughterTrackSelection,
    FillV0DaughterTrackSelection
  };

  // Define global variables
  // Generic Framework
  GFW* fGFW = new GFW();
  std::vector<GFW::CorrConfig> corrconfigs;

  std::vector<GFW::CorrConfig> corrconfigsV02;
  std::vector<GFW::CorrConfig> corrconfigsV0;

  TRandom3* fRndm = new TRandom3(0);
  TAxis* fPtAxis = nullptr;
  int lastRun = -1;
  std::vector<int> runNumbers;

  // Density dependent eff correction
  std::vector<TF1*> funcEff;
  TH1D* hFindPtBin = nullptr;
  TF1* funcV2 = nullptr;
  TF1* funcV3 = nullptr;
  TF1* funcV4 = nullptr;
  struct DensityCorr {
    double psi2Est = 0.;
    double psi3Est = 0.;
    double psi4Est = 0.;
    double v2 = 0.;
    double v3 = 0.;
    double v4 = 0.;
    int density = 0;
  };

  // Event selection cuts - multiplicity correlation
  TF1* fMultPVCutLow = nullptr;
  TF1* fMultPVCutHigh = nullptr;
  TF1* fMultCutLow = nullptr;
  TF1* fMultCutHigh = nullptr;
  TF1* fMultPVGlobalCutHigh = nullptr;
  TF1* fMultGlobalV0ACutLow = nullptr;
  TF1* fMultGlobalV0ACutHigh = nullptr;
  TF1* fMultGlobalT0ACutLow = nullptr;
  TF1* fMultGlobalT0ACutHigh = nullptr;

  // Track selection - pt-phi cuts
  TF1* fPhiCutLow = nullptr;
  TF1* fPhiCutHigh = nullptr;

  // Track selection - DCA functions
  TF1* fPtDepDCAxy = nullptr;
  TF1* fPtDepDCAz = nullptr;

  void init(InitContext const&)
  {
    if (doprocessMC || doprocessMCReco || doprocessMCGen) {
      fRndm->SetSeed(42);
    }
    LOGF(info, "FlowGenericFramework::init()");
    if (cfgDerived.cfgPidWindow < aod::gfwtrack::PidWindowNominal || cfgDerived.cfgPidWindow > aod::gfwtrack::PidWindowLoose) {
      LOGF(fatal, "cfgDerived.cfgPidWindow must be 0 (nominal), 1 (tight), or 2 (loose)");
    }
    if (!cfgFill.cfgAnalyseChargedHadrons && !cfgFill.cfgAnalyseK0Lambda) {
      LOGF(fatal, "Enable at least one radial-flow analysis channel");
    }
    gfwMemberCache.regions.SetNames(cfgRegions->GetNames());
    gfwMemberCache.regions.SetEtaMin(cfgRegions->GetEtaMin());
    gfwMemberCache.regions.SetEtaMax(cfgRegions->GetEtaMax());
    gfwMemberCache.regions.SetpTDifs(cfgRegions->GetpTDifs());
    gfwMemberCache.regions.SetBitmasks(cfgRegions->GetBitmasks());
    gfwMemberCache.configs.SetCorrs(cfgCorrConfig->GetCorrs());
    gfwMemberCache.configs.SetHeads(cfgCorrConfig->GetHeads());
    gfwMemberCache.configs.SetpTDifs(cfgCorrConfig->GetpTDifs());
    gfwMemberCache.configs.SetpTCorrMasks(cfgCorrConfig->GetpTCorrMasks());
    gfwMemberCache.regions.Print();
    gfwMemberCache.configs.Print();
    gfwMemberCache.configsV02.SetCorrs(cfgCorrConfigV02->GetCorrs());
    gfwMemberCache.configsV02.SetHeads(cfgCorrConfigV02->GetHeads());
    gfwMemberCache.configsV02.SetpTDifs(cfgCorrConfigV02->GetpTDifs());
    gfwMemberCache.configsV02.SetpTCorrMasks(cfgCorrConfigV02->GetpTCorrMasks());
    gfwMemberCache.configsV02.Print();
    gfwMemberCache.configsV0.SetCorrs(cfgCorrConfigV0->GetCorrs());
    gfwMemberCache.configsV0.SetHeads(cfgCorrConfigV0->GetHeads());
    gfwMemberCache.configsV0.SetpTDifs(cfgCorrConfigV0->GetpTDifs());
    gfwMemberCache.configsV0.SetpTCorrMasks(cfgCorrConfigV0->GetpTCorrMasks());
    gfwMemberCache.configsV0.Print();
    gfwMemberCache.ptbinning = cfgGFWBinning->GetPtBinning();
    gfwMemberCache.ptpoilow = cfgGFWBinning->GetPtPOImin();
    gfwMemberCache.ptpoiup = cfgGFWBinning->GetPtPOImax();
    gfwMemberCache.ptreflow = cfgGFWBinning->GetPtRefMin();
    gfwMemberCache.ptrefup = cfgGFWBinning->GetPtRefMax();
    gfwMemberCache.ptlow = cfgKinematics.cfgPtMin;
    gfwMemberCache.ptup = cfgKinematics.cfgPtmax;
    gfwMemberCache.etabins = cfgGFWBinning->GetEtaBins();
    gfwMemberCache.vtxZbins = cfgGFWBinning->GetVtxZbins();
    gfwMemberCache.phibins = cfgGFWBinning->GetPhiBins();
    gfwMemberCache.philow = 0.0f;
    gfwMemberCache.phiup = o2::constants::math::TwoPI;
    gfwMemberCache.nchbins = cfgGFWBinning->GetNchBins();
    gfwMemberCache.nchlow = cfgGFWBinning->GetNchMin();
    gfwMemberCache.nchup = cfgGFWBinning->GetNchMax();
    gfwMemberCache.centbinning = cfgGFWBinning->GetCentBinning();
    cfgGFWBinning->Print();
    LOGF(info, "Eta cuts: Filter [%.1f,%.1f] | Nch [%.1f,%.1f] | Npt v02 [%.1f, %.1f] | Npt v0 [%.1f, %.1f] | Pt-Pt [%.1f, %.1f]", cfgKinematics.cfgEta->first, cfgKinematics.cfgEta->second, cfgKinematics.cfgEtaNch->first, cfgKinematics.cfgEtaNch->second, cfgKinematics.cfgEtaNptV02->first, cfgKinematics.cfgEtaNptV02->second, cfgKinematics.cfgEtaNptV0->first, cfgKinematics.cfgEtaNptV0->second, cfgKinematics.cfgEtaPtPt->first, cfgKinematics.cfgEtaPtPt->second);
    gfwMemberCache.multGlobalCorrCutPars = cfgMultCorrCuts.cfgMultGlobalCutPars;
    gfwMemberCache.multPVCorrCutPars = cfgMultCorrCuts.cfgMultPVCutPars;
    gfwMemberCache.multGlobalPVCorrCutPars = cfgMultCorrCuts.cfgMultGlobalPVCutPars;
    gfwMemberCache.multGlobalV0ACutPars = cfgMultCorrCuts.cfgMultGlobalV0ACutPars;
    gfwMemberCache.multGlobalT0ACutPars = cfgMultCorrCuts.cfgMultGlobalT0ACutPars;

    projectMatrix(nSigmas->getData(), tpcNsigmaCut, tofNsigmaCut, itsNsigmaCut);
    readMatrix(resonanceCuts->getData(), resoCutVals);
    readMatrix(resonanceSwitches->getData(), resoSwitchVals);
    printResoCuts();

    const auto& ptPtGaps = cfgPtPtGaps->getData();

    for (uint32_t i = 0; i < ptPtGaps.rows; ++i) {
      const auto etaMin = ptPtGaps(i, 0);
      const auto etaMax = ptPtGaps(i, 1);

      if (etaMin < -1. || etaMax < -1.) {
        continue;
      }

      gfwMemberCache.etagapsPtPt.emplace_back(etaMin, etaMax);
    }

    for (const auto& [etamin, etamax] : gfwMemberCache.etagapsPtPt) {
      LOGF(info, "pt-pt subevent: {%.1f,%.1f}", etamin, etamax);
    }

    // Setup event cuts
    eventcutflags.push_back({.enabled = cfgEventCutFlags.cfgNoSameBunchPileupCut, .histBin = NoSameBunchPileup, .flag = o2::aod::evsel::kNoSameBunchPileup});
    eventcutflags.push_back({.enabled = cfgEventCutFlags.cfgIsGoodZvtxFT0vsPV, .histBin = IsGoodZvtxFT0vsPV, .flag = o2::aod::evsel::kIsGoodZvtxFT0vsPV});
    eventcutflags.push_back({.enabled = cfgEventCutFlags.cfgNoCollInTimeRangeStandard, .histBin = NoCollInTimeRangeStandard, .flag = o2::aod::evsel::kNoCollInTimeRangeStandard});
    eventcutflags.push_back({.enabled = cfgEventCutFlags.cfgNoCollInRofStandard, .histBin = NoCollInRofStandard, .flag = o2::aod::evsel::kNoCollInRofStandard});
    eventcutflags.push_back({.enabled = cfgEventCutFlags.cfgNoHighMultCollInPrevRof, .histBin = NoHighMultCollInPrevRof, .flag = o2::aod::evsel::kNoHighMultCollInPrevRof});
    eventcutflags.push_back({.enabled = cfgEventCutFlags.cfgNoTimeFrameBorder, .histBin = NoTimeFrameBorder, .flag = o2::aod::evsel::kNoTimeFrameBorder});
    eventcutflags.push_back({.enabled = cfgEventCutFlags.cfgNoITSROFrameBorder, .histBin = NoITSROFrameBorder, .flag = o2::aod::evsel::kNoITSROFrameBorder});
    eventcutflags.push_back({.enabled = cfgEventCutFlags.cfgIsVertexITSTPC, .histBin = IsVertexITSTPC, .flag = o2::aod::evsel::kIsVertexITSTPC});
    eventcutflags.push_back({.enabled = cfgEventCutFlags.cfgIsGoodITSLayersAll, .histBin = IsGoodITSLayersAll, .flag = o2::aod::evsel::kIsGoodITSLayersAll});
    for (const auto& cut : eventcutflags) {
      LOGF(info, "Flag %d is %senabled", cut.histBin, (cut.enabled) ? "" : "not ");
    }

    AxisSpec phiAxis = {gfwMemberCache.phibins, gfwMemberCache.philow, gfwMemberCache.phiup, "#phi"};
    AxisSpec phiModAxis = {100, 0, constants::math::PI / 9, "fmod(#varphi,#pi/9)"};
    AxisSpec etaAxis = {gfwMemberCache.etabins, cfgKinematics.cfgEta->first, cfgKinematics.cfgEta->second, "#eta"};
    AxisSpec vtxAxis = {gfwMemberCache.vtxZbins, -cfgVtxZ, cfgVtxZ, "Vtx_{z} (cm)"};
    AxisSpec ptAxis = {gfwMemberCache.ptbinning, "#it{p}_{T} GeV/#it{c}"};
    std::string sCentralityEstimator = centNamesMap[cfgCentEstimator] + " centrality (%)";
    AxisSpec centAxis = {gfwMemberCache.centbinning, sCentralityEstimator.c_str()};
    std::vector<double> nchbinning;
    const double nchskip = (gfwMemberCache.nchup - gfwMemberCache.nchlow) / gfwMemberCache.nchbins;
    for (int i = 0; i <= gfwMemberCache.nchbins; ++i) {
      nchbinning.push_back(nchskip * i + gfwMemberCache.nchlow + 0.5);
    }
    AxisSpec nchAxis = {nchbinning, "N_{ch}"};
    AxisSpec bAxis = {200, 0, 20, "#it{b}"};
    AxisSpec t0cAxis = {1000, 0, 50000, "N_{ch} (T0C)"};
    AxisSpec t0aAxis = {1800, 0, 180000, "N_{ch} (T0A)"};
    AxisSpec v0aAxis = {1800, 0, 180000, "N_{ch} (V0A)"};
    AxisSpec multpvAxis = {3500, 0, 3500, "N_{ch} (PV)"};
    AxisSpec occAxis = {500, 0, 5000, "occupancy"};
    AxisSpec multAxis = (doprocessOnTheFly) ? bAxis : centAxis;
    if (cfgEventSelection.cfgUseNch) {
      multAxis = nchAxis;
    }
    AxisSpec dcaZAXis = {200, -2, 2, "DCA_{z} (cm)"};
    AxisSpec dcaXYAXis = {200, -1, 1, "DCA_{xy} (cm)"};
    AxisSpec singleCount = {1, 0, 1};
    AxisSpec efficiencyParticleAxis = {EfficiencySpeciesCount, -0.5, static_cast<float>(EfficiencySpeciesCount) - 0.5, "particle"};
    AxisSpec efficiencyStepAxis = {EfficiencyStepCount, -0.5, static_cast<float>(EfficiencyStepCount) - 0.5, "generated/reconstructed"};
    AxisSpec v0EfficiencyStageAxis = {V0EfficiencyStageCount, -0.5, static_cast<float>(V0EfficiencyStageCount) - 0.5, "stage"};
    AxisSpec v0EfficiencyDebugEtaAxis = {160, -4.f, 4.f, "#eta"};
    AxisSpec v0EfficiencyDaughterPdgAxis = {V0EfficiencyDaughterPdgCategoryCount, -0.5, static_cast<float>(V0EfficiencyDaughterPdgCategoryCount) - 0.5, "daughter PDG category"};
    AxisSpec lambdaFeeddownSpeciesAxis = {LambdaFeeddownSpeciesCount, -0.5, static_cast<float>(LambdaFeeddownSpeciesCount) - 0.5, "species"};
    ccdb->setURL("http://alice-ccdb.cern.ch");
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();

    int64_t now = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
    ccdb->setCreatedNotAfter(now);

    const int ptbins = static_cast<int>(gfwMemberCache.ptbinning.size() - 1);
    fPtAxis = new TAxis(ptbins, gfwMemberCache.ptbinning.data());

    if (doprocessMCGen || doprocessOnTheFly || doprocessMC) {
      if (cfgFill.cfgFillQA) {
        registryQA.add("MCGen/before/pt_gen", "", {HistType::kTH1D, {ptAxis}});
        registryQA.add("MCGen/before/phi_eta_vtxZ_gen", "", {HistType::kTH3D, {phiAxis, etaAxis, vtxAxis}});
        registryQA.addClone("MCGen/before/", "MCGen/after/");
        if (doprocessOnTheFly) {
          registryQA.add("MCGen/impactParameter", "", {HistType::kTH2D, {{bAxis, nchAxis}}});
        }
      }
    }
    if (doprocessEfficiency) {
      registry.add("Efficiency/efficiencyHist", "; #it{p}_{T}^{MC}; Centrality (%)", {HistType::kTHnSparseF, {{ptAxis, centAxis, efficiencyParticleAxis, efficiencyStepAxis}}});
      registry.add("Efficiency/v0RecoDebug", "; #it{p}_{T}; Centrality (%)", {HistType::kTHnSparseF, {{ptAxis, centAxis, efficiencyParticleAxis, v0EfficiencyStageAxis}}});
      registry.add("Efficiency/v0RecoDaughterEtaDebug", "; Centrality (%); particle; #eta^{MC}_{pos}; #eta^{MC}_{neg}; #eta^{reco}_{pos}; #eta^{reco}_{neg}", {HistType::kTHnSparseF, {{centAxis, efficiencyParticleAxis, v0EfficiencyDebugEtaAxis, v0EfficiencyDebugEtaAxis, v0EfficiencyDebugEtaAxis, v0EfficiencyDebugEtaAxis}}});
      registry.add("Efficiency/v0RecoDaughterPdgDebug", "; Centrality (%); particle; PDG^{MC}_{pos}; PDG^{MC}_{neg}", {HistType::kTHnSparseF, {{centAxis, efficiencyParticleAxis, v0EfficiencyDaughterPdgAxis, v0EfficiencyDaughterPdgAxis}}});
      registry.add("Efficiency/lambdaFeeddownRecoXi", "; #it{p}_{T}^{#Lambda, reco}; #it{p}_{T}^{#Xi, gen}; Centrality (%)", {HistType::kTHnSparseF, {{ptAxis, axisFeeddownXiPt, centAxis, lambdaFeeddownSpeciesAxis}}});
      registry.add("Efficiency/lambdaFeeddownGeneratedXi", "; #it{p}_{T}^{#Xi, gen}; Centrality (%)", {HistType::kTHnSparseF, {{axisFeeddownXiPt, centAxis, lambdaFeeddownSpeciesAxis}}});
    }
    if (doprocessMCReco || doprocessData || doprocessDerivedData || doprocessRun2 || doprocessEfficiency || doprocessMC) {
      if (cfgFill.cfgFillQA) {
        registryQA.add("trackQA/before/phi_eta_vtxZ", "", {HistType::kTH3D, {phiAxis, etaAxis, vtxAxis}});
        registryQA.add("trackQA/before/pt_dcaXY_dcaZ", "", {HistType::kTH3D, {ptAxis, dcaXYAXis, dcaZAXis}});
        registryQA.add("trackQA/before/pt_phi", "", {HistType::kTH2D, {ptAxis, phiModAxis}});
        registryQA.add("trackQA/before/chi2prTPCcls", "#chi^{2}/cluster for the TPC track segment", {HistType::kTH1D, {{100, 0., 5.}}});
        registryQA.add("trackQA/before/chi2prITScls", "#chi^{2}/cluster for the ITS track", {HistType::kTH1D, {{100, 0., 50.}}});
        registryQA.add("trackQA/before/nTPCClusters", "Number of found TPC clusters", {HistType::kTH1D, {{100, 40, 180}}});
        registryQA.add("trackQA/before/nITSClusters", "Number of found ITS clusters", {HistType::kTH1D, {{100, 0, 20}}});
        registryQA.add("trackQA/before/nTPCCrossedRows", "Number of crossed TPC Rows", {HistType::kTH1D, {{100, 40, 180}}});

        registryQA.addClone("trackQA/before/", "trackQA/after/");
        registryQA.add("trackQA/after/pt_ref", "; #it{p}_{T}; Counts", {HistType::kTH1D, {{100, gfwMemberCache.ptreflow, gfwMemberCache.ptrefup}}});
        registryQA.add("trackQA/after/pt_poi", "; #it{p}_{T}; Counts", {HistType::kTH1D, {{100, gfwMemberCache.ptpoilow, gfwMemberCache.ptpoiup}}});
        registryQA.add("trackQA/after/Nch_corrected", "; N_{ch}; Counts", {HistType::kTH1D, {nchAxis}});
        registryQA.add("trackQA/after/Nch_uncorrected", "; N_{ch}; Counts", {HistType::kTH1D, {nchAxis}});
        registryQA.add("trackQA/after/etaNch", "; #eta; Counts", {HistType::kTH1D, {etaAxis}});
        registryQA.add("trackQA/after/etaPtPt", "; #eta; Counts", {HistType::kTH1D, {etaAxis}});
        if (!cfgFill.cfgFillRunByRunQA) {
          if (cfgFill.cfgUsePID) {
            registryQA.add<TH3>("phi_eta_vtxz_ref", "", {HistType::kTH3D, {phiAxis, etaAxis, vtxAxis}});
            registryQA.add<TH3>("phi_eta_vtxz_ch", "", {HistType::kTH3D, {phiAxis, etaAxis, vtxAxis}});
            registryQA.add<TH3>("phi_eta_vtxz_pi", "", {HistType::kTH3D, {phiAxis, etaAxis, vtxAxis}});
            registryQA.add<TH3>("phi_eta_vtxz_ka", "", {HistType::kTH3D, {phiAxis, etaAxis, vtxAxis}});
            registryQA.add<TH3>("phi_eta_vtxz_pr", "", {HistType::kTH3D, {phiAxis, etaAxis, vtxAxis}});
          } else {
            registryQA.add<TH3>("phi_eta_vtxz_ref", "", {HistType::kTH3D, {phiAxis, etaAxis, vtxAxis}});
          }
        }
        registryQA.add("eventQA/before/globalTracks_centT0C", "; FT0C centrality (%); N_{global}", {HistType::kTH2D, {centAxis, nchAxis}});
        registryQA.add("eventQA/before/PVTracks_centT0C", "; FT0C centrality (%); N_{PV}", {HistType::kTH2D, {centAxis, multpvAxis}});
        registryQA.add("eventQA/before/globalTracks_PVTracks", "; N_{PV}; N_{global}", {HistType::kTH2D, {multpvAxis, nchAxis}});
        registryQA.add("eventQA/before/globalTracks_multT0A", "; multT0A; N_{global}", {HistType::kTH2D, {t0aAxis, nchAxis}});
        registryQA.add("eventQA/before/globalTracks_multV0A", "; multV0A; N_{global}", {HistType::kTH2D, {v0aAxis, nchAxis}});
        registryQA.add("eventQA/before/multV0A_multT0A", "; multV0A; multT0A", {HistType::kTH2D, {t0aAxis, v0aAxis}});
        registryQA.add("eventQA/before/multT0C_centT0C", "; multT0C; FT0C centrality (%)", {HistType::kTH2D, {centAxis, t0cAxis}});
        registryQA.add("eventQA/before/occ_mult_cent", "; occupancy; N_{ch}; centrality (%)", {HistType::kTH3D, {occAxis, nchAxis, centAxis}});
      }
      registryQA.add("eventQA/before/centrality", "; centrality (%); Counts", {HistType::kTH1D, {centAxis}});
      registryQA.add("eventQA/before/multiplicity", "; N_{ch}; Counts", {HistType::kTH1D, {nchAxis}});
      registryQA.addClone("eventQA/before/", "eventQA/after/");
      registryQA.add("eventQA/eventSel", "Number of Events;; Counts", {HistType::kTH1D, {{15, 0.5, 15.5}}});
      registryQA.get<TH1>(HIST("eventQA/eventSel"))->GetXaxis()->SetBinLabel(FilteredEvent, "Filtered event");
      registryQA.get<TH1>(HIST("eventQA/eventSel"))->GetXaxis()->SetBinLabel(Sel8, "sel8");
      registryQA.get<TH1>(HIST("eventQA/eventSel"))->GetXaxis()->SetBinLabel(Occupancy, "occupancy");
      registryQA.get<TH1>(HIST("eventQA/eventSel"))->GetXaxis()->SetBinLabel(TVXinTRD, "TVXinTRD");
      registryQA.get<TH1>(HIST("eventQA/eventSel"))->GetXaxis()->SetBinLabel(NoSameBunchPileup, "NoSameBunchPileup");
      registryQA.get<TH1>(HIST("eventQA/eventSel"))->GetXaxis()->SetBinLabel(IsGoodZvtxFT0vsPV, "IsGoodZvtxFT0vsPV");
      registryQA.get<TH1>(HIST("eventQA/eventSel"))->GetXaxis()->SetBinLabel(NoCollInTimeRangeStandard, "NoCollInTimeRangeStandard");
      registryQA.get<TH1>(HIST("eventQA/eventSel"))->GetXaxis()->SetBinLabel(NoCollInRofStandard, "NoCollInRofStandard");
      registryQA.get<TH1>(HIST("eventQA/eventSel"))->GetXaxis()->SetBinLabel(NoHighMultCollInPrevRof, "NoHighMultCollInPrevRof");
      registryQA.get<TH1>(HIST("eventQA/eventSel"))->GetXaxis()->SetBinLabel(NoTimeFrameBorder, "NoTimeFrameBorder");
      registryQA.get<TH1>(HIST("eventQA/eventSel"))->GetXaxis()->SetBinLabel(NoITSROFrameBorder, "NoITSROFrameBorder");
      registryQA.get<TH1>(HIST("eventQA/eventSel"))->GetXaxis()->SetBinLabel(IsVertexITSTPC, "IsVertexITSTPC");
      registryQA.get<TH1>(HIST("eventQA/eventSel"))->GetXaxis()->SetBinLabel(IsGoodITSLayersAll, "IsGoodITSLayersAll");
      registryQA.get<TH1>(HIST("eventQA/eventSel"))->GetXaxis()->SetBinLabel(MultCuts, "after Mult cuts");
      registryQA.get<TH1>(HIST("eventQA/eventSel"))->GetXaxis()->SetBinLabel(TrackCent, "has track + within cent");

      AxisSpec axisK0Mass = {resoSwitchVals[MassBins][K0], resoCutVals[MassMin][K0], resoCutVals[MassMax][K0]};
      AxisSpec axisLambdaMass = {resoSwitchVals[MassBins][Lambda], resoCutVals[MassMin][Lambda], resoCutVals[MassMax][Lambda]};
      AxisSpec yAxis = {100, -1, 1};
      // QA histograms for V0s
      if (cfgFill.cfgAnalyseK0Lambda && cfgFill.cfgFillV0QA && (resoSwitchVals[UseParticle][K0] != 0 || resoSwitchVals[UseParticle][Lambda] != 0)) {
        registryQA.add("trackQA/after/etaV02", "; #eta; Counts", {HistType::kTH1D, {etaAxis}});
        registryQA.add("trackQA/after/etaV0", "; #eta; Counts", {HistType::kTH1D, {etaAxis}});
      }
      if (cfgFill.cfgAnalyseK0Lambda && resoSwitchVals[UseParticle][K0] != 0) {
        if (cfgFill.cfgFillV0QA) {
          registryQA.add("K0/PiPlusTPC_K0", "", {HistType::kTH2D, {{ptAxis, axisNsigmaTPC}}});
          registryQA.add("K0/PiMinusTPC_K0", "", {HistType::kTH2D, {{ptAxis, axisNsigmaTPC}}});
          registryQA.add("K0/PiPlusTOF_K0", "", {HistType::kTH2D, {{ptAxis, axisNsigmaTOF}}});
          registryQA.add("K0/PiMinusTOF_K0", "", {HistType::kTH2D, {{ptAxis, axisNsigmaTOF}}});
          registryQA.add("K0/hK0Phi", "", {HistType::kTH1D, {phiAxis}});
          registryQA.add("K0/hK0EtaY", "", {HistType::kTH2D, {etaAxis, yAxis}});
          registryQA.add("K0/hK0AP", "", {HistType::kTH2D, {{100, -1, 1}, {250, 0, 0.5}}});
          registryQA.add("K0/hK0Mass_sparse", "", {HistType::kTHnSparseF, {{axisK0Mass, ptAxis, nchAxis}}});
          registryQA.add("K0/hK0s", "", {HistType::kTH1D, {singleCount}});
          registryQA.add("K0/hK0s_corrected", "", {HistType::kTH1D, {singleCount}});
        }
        registryQA.add("K0/hK0Count", "Number of K0;; Count", {HistType::kTH1D, {{14, 0.5, 14.5}}});
        registryQA.get<TH1>(HIST("K0/hK0Count"))->GetXaxis()->SetBinLabel(FillCandidate, "K0 candidates");
        registryQA.get<TH1>(HIST("K0/hK0Count"))->GetXaxis()->SetBinLabel(FillDaughterPt, "Daughter pt");
        registryQA.get<TH1>(HIST("K0/hK0Count"))->GetXaxis()->SetBinLabel(FillMassCut, "Mass cut");
        registryQA.get<TH1>(HIST("K0/hK0Count"))->GetXaxis()->SetBinLabel(FillRapidityCut, "Rapidity cut");
        registryQA.get<TH1>(HIST("K0/hK0Count"))->GetXaxis()->SetBinLabel(FillDCAtoPV, "DCA to PV");
        registryQA.get<TH1>(HIST("K0/hK0Count"))->GetXaxis()->SetBinLabel(FillDCAxDaughters, "DCA between daughters");
        registryQA.get<TH1>(HIST("K0/hK0Count"))->GetXaxis()->SetBinLabel(FillV0Radius, "V0radius");
        registryQA.get<TH1>(HIST("K0/hK0Count"))->GetXaxis()->SetBinLabel(FillCosPA, "CosPA");
        registryQA.get<TH1>(HIST("K0/hK0Count"))->GetXaxis()->SetBinLabel(FillProperLifetime, "Proper lifetime");
        registryQA.get<TH1>(HIST("K0/hK0Count"))->GetXaxis()->SetBinLabel(FillArmPodCut, "Armenteros-Podolanski cut");
        registryQA.get<TH1>(HIST("K0/hK0Count"))->GetXaxis()->SetBinLabel(FillCompetingMass, "Competing mass rejection");
        registryQA.get<TH1>(HIST("K0/hK0Count"))->GetXaxis()->SetBinLabel(FillDaughterTrackSelected, "Daughter track selected");
        registryQA.get<TH1>(HIST("K0/hK0Count"))->GetXaxis()->SetBinLabel(FillV02DaughterTrackSelection, "v02 Daughter eta selection");
        registryQA.get<TH1>(HIST("K0/hK0Count"))->GetXaxis()->SetBinLabel(FillV0DaughterTrackSelection, "v0 Daughter eta selection");
      }

      if (cfgFill.cfgAnalyseK0Lambda && resoSwitchVals[UseParticle][Lambda] != 0) {
        if (cfgFill.cfgFillV0QA) {
          registryQA.add("Lambda/PrPlusTPC_L", "", {HistType::kTH2D, {{ptAxis, axisNsigmaTPC}}});
          registryQA.add("Lambda/PiMinusTPC_L", "", {HistType::kTH2D, {{ptAxis, axisNsigmaTPC}}});
          registryQA.add("Lambda/PrPlusTOF_L", "", {HistType::kTH2D, {{ptAxis, axisNsigmaTOF}}});
          registryQA.add("Lambda/PiMinusTOF_L", "", {HistType::kTH2D, {{ptAxis, axisNsigmaTOF}}});
          registryQA.add("Lambda/hLambdaPhi", "", {HistType::kTH1D, {phiAxis}});
          registryQA.add("Lambda/hLambdaEtaY", "", {HistType::kTH2D, {etaAxis, yAxis}});
          registryQA.add("Lambda/hLambdaAP", "", {HistType::kTH2D, {{100, -1, 1}, {250, 0, 0.5}}});
          registryQA.add("Lambda/hLambdaMass_sparse", "", {HistType::kTHnSparseF, {{axisLambdaMass, ptAxis, nchAxis}}});
          registryQA.add("Lambda/PiPlusTPC_AL", "", {HistType::kTH2D, {{ptAxis, axisNsigmaTPC}}});
          registryQA.add("Lambda/PrMinusTPC_AL", "", {HistType::kTH2D, {{ptAxis, axisNsigmaTPC}}});
          registryQA.add("Lambda/PiPlusTOF_AL", "", {HistType::kTH2D, {{ptAxis, axisNsigmaTOF}}});
          registryQA.add("Lambda/PrMinusTOF_AL", "", {HistType::kTH2D, {{ptAxis, axisNsigmaTOF}}});
          registryQA.add("Lambda/hAntiLambdaPhi", "", {HistType::kTH1D, {phiAxis}});
          registryQA.add("Lambda/hAntiLambdaEtaY", "", {HistType::kTH2D, {etaAxis, yAxis}});
          registryQA.add("Lambda/hAntiLambdaAP", "", {HistType::kTH2D, {{100, -1, 1}, {250, 0, 0.5}}});
          registryQA.add("Lambda/hAntiLambdaMass_sparse", "", {HistType::kTHnSparseF, {{axisLambdaMass, ptAxis, nchAxis}}});
          registryQA.add("Lambda/hLambdas", "", {HistType::kTH1D, {singleCount}});
          registryQA.add("Lambda/hLambdas_corrected", "", {HistType::kTH1D, {singleCount}});
        }
        registryQA.add("Lambda/hLambdaCount", "Number of Lambda;; Count", {HistType::kTH1D, {{14, 0.5, 14.5}}});
        registryQA.get<TH1>(HIST("Lambda/hLambdaCount"))->GetXaxis()->SetBinLabel(FillCandidate, "Lambda candidates");
        registryQA.get<TH1>(HIST("Lambda/hLambdaCount"))->GetXaxis()->SetBinLabel(FillDaughterPt, "Daughter pt");
        registryQA.get<TH1>(HIST("Lambda/hLambdaCount"))->GetXaxis()->SetBinLabel(FillMassCut, "Mass cut");
        registryQA.get<TH1>(HIST("Lambda/hLambdaCount"))->GetXaxis()->SetBinLabel(FillRapidityCut, "Rapidity cut");
        registryQA.get<TH1>(HIST("Lambda/hLambdaCount"))->GetXaxis()->SetBinLabel(FillDCAtoPV, "DCA to PV");
        registryQA.get<TH1>(HIST("Lambda/hLambdaCount"))->GetXaxis()->SetBinLabel(FillDCAxDaughters, "DCA between daughters");
        registryQA.get<TH1>(HIST("Lambda/hLambdaCount"))->GetXaxis()->SetBinLabel(FillV0Radius, "V0radius");
        registryQA.get<TH1>(HIST("Lambda/hLambdaCount"))->GetXaxis()->SetBinLabel(FillCosPA, "CosPA");
        registryQA.get<TH1>(HIST("Lambda/hLambdaCount"))->GetXaxis()->SetBinLabel(FillProperLifetime, "Proper lifetime");
        registryQA.get<TH1>(HIST("Lambda/hLambdaCount"))->GetXaxis()->SetBinLabel(FillArmPodCut, "Armenteros-Podolanski cut");
        registryQA.get<TH1>(HIST("Lambda/hLambdaCount"))->GetXaxis()->SetBinLabel(FillCompetingMass, "Competing mass rejection");
        registryQA.get<TH1>(HIST("Lambda/hLambdaCount"))->GetXaxis()->SetBinLabel(FillDaughterTrackSelected, "Daughter track selected");
        registryQA.get<TH1>(HIST("Lambda/hLambdaCount"))->GetXaxis()->SetBinLabel(FillV02DaughterTrackSelection, "v02 Daughter track selection");
        registryQA.get<TH1>(HIST("Lambda/hLambdaCount"))->GetXaxis()->SetBinLabel(FillV0DaughterTrackSelection, "v0 Daughter track selection");
      }
    }
    if (!doprocessEfficiency) {
      if (doprocessData || doprocessDerivedData || doprocessRun2 || doprocessMCReco || doprocessMC) {
        if (cfgFill.cfgAnalyseChargedHadrons) {
          registry.add("npt_v02_ch", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
          registry.add("npt_v02_pi", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
          registry.add("npt_v02_ka", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
          registry.add("npt_v02_pr", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
          registry.add("npt_v0_ch", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
          registry.add("npt_v0_pi", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
          registry.add("npt_v0_ka", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
          registry.add("npt_v0_pr", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
        }
        if (cfgFill.cfgAnalyseK0Lambda) {
          registry.add("npt_v02_K0_sig", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
          registry.add("npt_v02_K0_sb1", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
          registry.add("npt_v02_K0_sb2", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
          registry.add("npt_v02_Lambda_sig", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
          registry.add("npt_v02_Lambda_sb1", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
          registry.add("npt_v02_Lambda_sb2", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
          registry.add("npt_v0_K0_sig", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
          registry.add("npt_v0_K0_sb1", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
          registry.add("npt_v0_K0_sb2", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
          registry.add("npt_v0_Lambda_sig", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
          registry.add("npt_v0_Lambda_sb1", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
          registry.add("npt_v0_Lambda_sb2", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
        }
      }
      if (doprocessMCGen || doprocessOnTheFly || doprocessMC) {
        if (cfgFill.cfgAnalyseChargedHadrons) {
          registryGen.add("MCGen/npt_v02_ch", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
          registryGen.add("MCGen/npt_v02_pi", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
          registryGen.add("MCGen/npt_v02_ka", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
          registryGen.add("MCGen/npt_v02_pr", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
          registryGen.add("MCGen/npt_v0_ch", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
          registryGen.add("MCGen/npt_v0_pi", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
          registryGen.add("MCGen/npt_v0_ka", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
          registryGen.add("MCGen/npt_v0_pr", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
        }
        if (cfgFill.cfgAnalyseK0Lambda) {
          registryGen.add("MCGen/npt_v02_K0_sig", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
          registryGen.add("MCGen/npt_v02_Lambda_sig", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
          registryGen.add("MCGen/npt_v0_K0_sig", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
          registryGen.add("MCGen/npt_v0_Lambda_sig", "; #it{p}_{T} (GeV/#it{c}; ; centrality (%); fraction)", {HistType::kTProfile2D, {ptAxis, centAxis}});
        }
      }
      if (cfgMethod.cfgStoreCombinedFractionWeights) {
        for (const auto& name : {"npt_v02_ch", "npt_v02_pi", "npt_v02_ka", "npt_v02_pr",
                                 "npt_v0_ch", "npt_v0_pi", "npt_v0_ka", "npt_v0_pr",
                                 "npt_v02_K0_sig", "npt_v02_K0_sb1", "npt_v02_K0_sb2",
                                 "npt_v02_Lambda_sig", "npt_v02_Lambda_sb1", "npt_v02_Lambda_sb2",
                                 "npt_v0_K0_sig", "npt_v0_K0_sb1", "npt_v0_K0_sb2",
                                 "npt_v0_Lambda_sig", "npt_v0_Lambda_sb1", "npt_v0_Lambda_sb2"}) {
          const std::string source{name};
          const bool resonance = source.find("_K0") != std::string::npos || source.find("_Lambda") != std::string::npos;
          if (resonance ? !cfgFill.cfgAnalyseK0Lambda : !cfgFill.cfgAnalyseChargedHadrons) {
            continue;
          }
          const std::string target = source + (source.starts_with("npt_v02_") ? "_w3pc" : "_w2pc");
          if (doprocessData || doprocessDerivedData || doprocessRun2 || doprocessMCReco || doprocessMC) {
            registry.addClone(source, target);
          }
          if ((doprocessMCGen || doprocessOnTheFly || doprocessMC) && source.find("_sb") == std::string::npos) {
            registryGen.addClone("MCGen/" + source, "MCGen/" + target);
          }
        }
      }
    }
    for (auto setup = 0; setup < FractionSetupCount; ++setup) {
      const char* setupName = (setup == FractionV02) ? "V02" : "V0";
      histosNpt[setup].resize(SpeciesCount);
      histosNpt[setup][ChargedID] = std::make_unique<TH1D>(Form("npt%sCh", setupName), "; #it{p}_{T} (GeV/#it{c}; Count)", ptAxis.binEdges.size() - 1, ptAxis.binEdges.data());
      histosNpt[setup][PionID] = std::make_unique<TH1D>(Form("npt%sPi", setupName), "; #it{p}_{T} (GeV/#it{c}; Count)", ptAxis.binEdges.size() - 1, ptAxis.binEdges.data());
      histosNpt[setup][KaonID] = std::make_unique<TH1D>(Form("npt%sKa", setupName), "; #it{p}_{T} (GeV/#it{c}; Count)", ptAxis.binEdges.size() - 1, ptAxis.binEdges.data());
      histosNpt[setup][ProtonID] = std::make_unique<TH1D>(Form("npt%sPr", setupName), "; #it{p}_{T} (GeV/#it{c}; Count)", ptAxis.binEdges.size() - 1, ptAxis.binEdges.data());

      if (cfgFill.cfgAnalyseK0Lambda) {
        histosResoNpt[setup].resize(ResonanceCount);
        histosResoNpt[setup][K0Sideband1] = std::make_unique<TH1D>(Form("npt%sK0SB1", setupName), "; #it{p}_{T} (GeV/#it{c}; Count", ptAxis.binEdges.size() - 1, ptAxis.binEdges.data());
        histosResoNpt[setup][K0Signal] = std::make_unique<TH1D>(Form("npt%sK0Sig", setupName), "; #it{p}_{T} (GeV/#it{c}; Count", ptAxis.binEdges.size() - 1, ptAxis.binEdges.data());
        histosResoNpt[setup][K0Sideband2] = std::make_unique<TH1D>(Form("npt%sK0SB2", setupName), "; #it{p}_{T} (GeV/#it{c}; Count", ptAxis.binEdges.size() - 1, ptAxis.binEdges.data());
        histosResoNpt[setup][LambdaSideband1] = std::make_unique<TH1D>(Form("npt%sLambdaSB1", setupName), "; #it{p}_{T} (GeV/#it{c}; Count", ptAxis.binEdges.size() - 1, ptAxis.binEdges.data());
        histosResoNpt[setup][LambdaSignal] = std::make_unique<TH1D>(Form("npt%sLambdaSig", setupName), "; #it{p}_{T} (GeV/#it{c}; Count", ptAxis.binEdges.size() - 1, ptAxis.binEdges.data());
        histosResoNpt[setup][LambdaSideband2] = std::make_unique<TH1D>(Form("npt%sLambdaSB2", setupName), "; #it{p}_{T} (GeV/#it{c}; Count", ptAxis.binEdges.size() - 1, ptAxis.binEdges.data());
      }
    }

    if (gfwMemberCache.regions.GetSize() < 0) {
      LOGF(error, "Configuration contains vectors of different size - check the GFWRegions configurable");
    }
    for (auto i(0); i < gfwMemberCache.regions.GetSize(); ++i) {
      fGFW->AddRegion(gfwMemberCache.regions.GetNames()[i], gfwMemberCache.regions.GetEtaMin()[i], gfwMemberCache.regions.GetEtaMax()[i], (gfwMemberCache.regions.GetpTDifs()[i] != 0) ? ptbins + 1 : 1, gfwMemberCache.regions.GetBitmasks()[i]);
    }
    for (auto i = 0; i < gfwMemberCache.configs.GetSize(); ++i) {
      corrconfigs.push_back(fGFW->GetCorrelatorConfig(gfwMemberCache.configs.GetCorrs()[i], gfwMemberCache.configs.GetHeads()[i], gfwMemberCache.configs.GetpTDifs()[i] != 0));
    }
    if (corrconfigs.empty()) {
      LOGF(error, "Configuration contains vectors of different size - check the GFWCorrConfig configurable");
    }
    const auto& flowWeightModes = cfgMethod.cfgFlowProfileWeightModes.value;
    if (!flowWeightModes.empty() && flowWeightModes.size() != corrconfigs.size()) {
      LOGF(fatal, "cfgFlowProfileWeightModes must have one entry per cfgCorrConfig");
    }
    for (const int& mode : flowWeightModes) {
      if (mode != 0 && mode != 1) {
        LOGF(fatal, "Invalid flow profile weight mode %d", mode);
      }
    }

    // Radial flow configs
    for (auto i = 0; i < gfwMemberCache.configsV02.GetSize(); ++i) {
      corrconfigsV02.push_back(fGFW->GetCorrelatorConfig(gfwMemberCache.configsV02.GetCorrs()[i], gfwMemberCache.configsV02.GetHeads()[i], gfwMemberCache.configsV02.GetpTDifs()[i] != 0));
    }
    if (corrconfigsV02.empty()) {
      LOGF(error, "Radial (V02) configuration contains vectors of different size - check the GFWCorrConfig configurable");
    }
    for (auto i = 0; i < gfwMemberCache.configsV0.GetSize(); ++i) {
      corrconfigsV0.push_back(fGFW->GetCorrelatorConfig(gfwMemberCache.configsV0.GetCorrs()[i], gfwMemberCache.configsV0.GetHeads()[i], gfwMemberCache.configsV0.GetpTDifs()[i] != 0));
    }
    if (corrconfigsV0.empty()) {
      LOGF(error, "Radial (V0) configuration contains vectors of different size - check the GFWCorrConfig configurable");
    }
    const auto requiredChargedConfigs = static_cast<size_t>(SpeciesCount);
    const size_t requiredResonanceConfigs = requiredChargedConfigs + static_cast<size_t>(ResonanceCount);
    if (cfgFill.cfgAnalyseChargedHadrons && (corrconfigsV02.size() < requiredChargedConfigs || corrconfigsV0.size() < requiredChargedConfigs)) {
      LOGF(fatal, "Charged-hadron analysis requires at least %zu V02 and V0 correlation configurations", requiredChargedConfigs);
    }
    if (cfgFill.cfgAnalyseK0Lambda && (corrconfigsV02.size() < requiredResonanceConfigs || corrconfigsV0.size() < requiredResonanceConfigs)) {
      LOGF(fatal, "K0/Lambda analysis requires at least %zu V02 and V0 correlation configurations", requiredResonanceConfigs);
    }

    fGFW->CreateRegions();
    const size_t v02ResonanceEnd = std::min(requiredResonanceConfigs, corrconfigsV02.size());
    const size_t v0ResonanceEnd = std::min(requiredResonanceConfigs, corrconfigsV0.size());
    auto oba = new TObjArray();
    addConfigObjectsToObjArray<Reco>(oba, corrconfigs, 0, corrconfigs.size());
    if (cfgFill.cfgAnalyseChargedHadrons) {
      addConfigObjectsToObjArray<Reco>(oba, corrconfigsV02, 0, std::min<size_t>(SpeciesCount, corrconfigsV02.size()));
    }
    if (cfgFill.cfgAnalyseK0Lambda) {
      addConfigObjectsToObjArray<Reco>(oba, corrconfigsV02, std::min<size_t>(SpeciesCount, corrconfigsV02.size()), v02ResonanceEnd);
    }
    if (cfgFill.cfgAnalyseChargedHadrons) {
      addConfigObjectsToObjArray<Reco>(oba, corrconfigsV0, 0, std::min<size_t>(SpeciesCount, corrconfigsV0.size()));
    }
    if (cfgFill.cfgAnalyseK0Lambda) {
      addConfigObjectsToObjArray<Reco>(oba, corrconfigsV0, std::min<size_t>(SpeciesCount, corrconfigsV0.size()), v0ResonanceEnd);
    }

    if (doprocessData || doprocessDerivedData || doprocessRun2 || doprocessMCReco || doprocessMC) {
      fFC.setObject(new FlowContainer("FlowContainer"));
      fFC->SetXAxis(fPtAxis);
      fFC->Initialize(oba, multAxis, cfgNbootstrap);

      fFCpt.setObject(new FlowPtContainer("FlowPtContainer"));
      fFCpt->setEventWeight(cfgMethod.cfgUsePtCorrWeights ? eventweight::TupleWeight : eventweight::UnityWeight);
      fFCpt->setUseCentralMoments(cfgMethod.cfgUseCentralMoments);
      fFCpt->setUseGapMethod(cfgMethod.cfgUseGapMethod);
      fFCpt->initialise(multAxis, cfgMpar, gfwMemberCache.configs, cfgNbootstrap);
      if (cfgMethod.cfgStoreCombinedFractionWeights) {
        for (const auto& name : {"mpt1_w2pc_ch", "mpt1_w2pc_pi", "mpt1_w2pc_ka", "mpt1_w2pc_pr"}) {
          if (!cfgFill.cfgAnalyseChargedHadrons && std::string_view{name} != "mpt1_w2pc_ch") {
            continue;
          }
          if (!fFCpt->addPtProfile(name, 1)) {
            LOGF(fatal, "Could not add mean-pT profile %s", name);
          }
        }
      }
      fFCpt->initialiseSubevent(multAxis, cfgMpar, gfwMemberCache.etagapsPtPt.size(), cfgNbootstrap);
    }
    delete oba;
    auto obaGen = new TObjArray();
    addConfigObjectsToObjArray<Gen>(obaGen, corrconfigs, 0, corrconfigs.size());
    if (cfgFill.cfgAnalyseChargedHadrons) {
      addConfigObjectsToObjArray<Gen>(obaGen, corrconfigsV02, 0, std::min<size_t>(SpeciesCount, corrconfigsV02.size()));
    }
    if (cfgFill.cfgAnalyseK0Lambda) {
      addConfigObjectsToObjArray<Gen>(obaGen, corrconfigsV02, std::min<size_t>(SpeciesCount, corrconfigsV02.size()), v02ResonanceEnd, true);
    }
    if (cfgFill.cfgAnalyseChargedHadrons) {
      addConfigObjectsToObjArray<Gen>(obaGen, corrconfigsV0, 0, std::min<size_t>(SpeciesCount, corrconfigsV0.size()));
    }
    if (cfgFill.cfgAnalyseK0Lambda) {
      addConfigObjectsToObjArray<Gen>(obaGen, corrconfigsV0, std::min<size_t>(SpeciesCount, corrconfigsV0.size()), v0ResonanceEnd, true);
    }
    if (doprocessMCGen || doprocessOnTheFly || doprocessMC) {
      fFCgen.setObject(new FlowContainer("FlowContainer_gen"));
      fFCgen->SetXAxis(fPtAxis);
      fFCgen->Initialize(obaGen, multAxis, cfgNbootstrap);

      fFCptGen.setObject(new FlowPtContainer("FlowPtContainer_gen"));
      fFCptGen->setEventWeight(cfgMethod.cfgUsePtCorrWeights ? eventweight::TupleWeight : eventweight::UnityWeight);
      fFCptGen->setUseCentralMoments(cfgMethod.cfgUseCentralMoments);
      fFCptGen->setUseGapMethod(cfgMethod.cfgUseGapMethod);
      fFCptGen->initialise(multAxis, cfgMpar, gfwMemberCache.configs, cfgNbootstrap);
      if (cfgMethod.cfgStoreCombinedFractionWeights) {
        for (const auto& name : {"mpt1_w2pc_ch", "mpt1_w2pc_pi", "mpt1_w2pc_ka", "mpt1_w2pc_pr"}) {
          if (!cfgFill.cfgAnalyseChargedHadrons && std::string_view{name} != "mpt1_w2pc_ch") {
            continue;
          }
          if (!fFCptGen->addPtProfile(name, 1)) {
            LOGF(fatal, "Could not add generated mean-pT profile %s", name);
          }
        }
      }
      fFCptGen->initialiseSubevent(multAxis, cfgMpar, gfwMemberCache.etagapsPtPt.size(), cfgNbootstrap);
    }
    delete obaGen;
    fPtDepDCAxy = new TF1("ptDepDCAxy", Form("[0]*%s", cfgTrackCuts.cfgDCAxyPtDep->c_str()), 0.001, 100);
    fPtDepDCAxy->SetParameter(0, cfgTrackCuts.cfgDCAxyNSigma / 7.);
    LOGF(info, "DCAxy pt-dependence function: %s", Form("[0]*%s", cfgTrackCuts.cfgDCAxyPtDep->c_str()));
    if (!cfgTrackCuts.cfgDCAzPtDep.value.empty()) {
      fPtDepDCAz = new TF1("ptDepDCAz", Form("%s", cfgTrackCuts.cfgDCAzPtDep->c_str()), 0.001, 100);
      LOGF(info, "DCAz pt-dependence function: %s", Form("%s", cfgTrackCuts.cfgDCAzPtDep->c_str()));
    }

    // Multiplicity correlation cuts
    if (cfgEventSelection.cfgMultCut) {
      fMultPVCutLow = new TF1("fMultPVCutLow", cfgMultCorrCuts.cfgMultCorrLowCutFunction->c_str(), 0, 100);
      fMultPVCutLow->SetParameters(gfwMemberCache.multPVCorrCutPars.data());
      fMultPVCutHigh = new TF1("fMultPVCutHigh", cfgMultCorrCuts.cfgMultCorrHighCutFunction->c_str(), 0, 100);
      fMultPVCutHigh->SetParameters(gfwMemberCache.multPVCorrCutPars.data());
      fMultCutLow = new TF1("fMultCutLow", cfgMultCorrCuts.cfgMultCorrLowCutFunction->c_str(), 0, 100);
      fMultCutLow->SetParameters(gfwMemberCache.multGlobalCorrCutPars.data());
      fMultCutHigh = new TF1("fMultCutHigh", cfgMultCorrCuts.cfgMultCorrHighCutFunction->c_str(), 0, 100);
      fMultCutHigh->SetParameters(gfwMemberCache.multGlobalCorrCutPars.data());
      fMultPVGlobalCutHigh = new TF1("fMultPVGlobalCutHigh", cfgMultCorrCuts.cfgMultGlobalPVCorrCutFunction->c_str(), 0, nchbinning.back());
      fMultPVGlobalCutHigh->SetParameters(gfwMemberCache.multGlobalPVCorrCutPars.data());

      LOGF(info, "Global V0A function: %s in range 0-%g", cfgMultCorrCuts.cfgMultGlobalASideCorrCutFunction->c_str(), v0aAxis.binEdges.back());
      fMultGlobalV0ACutLow = new TF1("fMultGlobalV0ACutLow", cfgMultCorrCuts.cfgMultGlobalASideCorrCutFunction->c_str(), 0, v0aAxis.binEdges.back());
      for (std::size_t i = 0; i < gfwMemberCache.multGlobalV0ACutPars.size(); ++i) {
        fMultGlobalV0ACutLow->SetParameter(i, gfwMemberCache.multGlobalV0ACutPars[i]);
      }
      fMultGlobalV0ACutLow->SetParameter(gfwMemberCache.multGlobalV0ACutPars.size(), cfgMultCorrCuts.cfgGlobalV0ALowSigma);
      for (int i = 0; i < fMultGlobalV0ACutLow->GetNpar(); ++i) {
        LOGF(info, "fMultGlobalV0ACutLow par %d = %g", i, fMultGlobalV0ACutLow->GetParameter(i));
      }

      fMultGlobalV0ACutHigh = new TF1("fMultGlobalV0ACutHigh", cfgMultCorrCuts.cfgMultGlobalASideCorrCutFunction->c_str(), 0, v0aAxis.binEdges.back());
      for (std::size_t i = 0; i < gfwMemberCache.multGlobalV0ACutPars.size(); ++i) {
        fMultGlobalV0ACutHigh->SetParameter(i, gfwMemberCache.multGlobalV0ACutPars[i]);
      }
      fMultGlobalV0ACutHigh->SetParameter(gfwMemberCache.multGlobalV0ACutPars.size(), cfgMultCorrCuts.cfgGlobalV0AHighSigma);
      for (int i = 0; i < fMultGlobalV0ACutHigh->GetNpar(); ++i) {
        LOGF(info, "fMultGlobalV0ACutHigh par %d = %g", i, fMultGlobalV0ACutHigh->GetParameter(i));
      }

      LOGF(info, "Global T0A function: %s", cfgMultCorrCuts.cfgMultGlobalASideCorrCutFunction->c_str());
      fMultGlobalT0ACutLow = new TF1("fMultGlobalT0ACutLow", cfgMultCorrCuts.cfgMultGlobalASideCorrCutFunction->c_str(), 0, t0aAxis.binEdges.back());
      for (std::size_t i = 0; i < gfwMemberCache.multGlobalT0ACutPars.size(); ++i) {
        fMultGlobalT0ACutLow->SetParameter(i, gfwMemberCache.multGlobalT0ACutPars[i]);
      }
      fMultGlobalT0ACutLow->SetParameter(gfwMemberCache.multGlobalT0ACutPars.size(), cfgMultCorrCuts.cfgGlobalT0ALowSigma);
      for (int i = 0; i < fMultGlobalT0ACutLow->GetNpar(); ++i) {
        LOGF(info, "fMultGlobalT0ACutLow par %d = %g", i, fMultGlobalT0ACutLow->GetParameter(i));
      }

      fMultGlobalT0ACutHigh = new TF1("fMultGlobalT0ACutHigh", cfgMultCorrCuts.cfgMultGlobalASideCorrCutFunction->c_str(), 0, t0aAxis.binEdges.back());
      for (std::size_t i = 0; i < gfwMemberCache.multGlobalT0ACutPars.size(); ++i) {
        fMultGlobalT0ACutHigh->SetParameter(i, gfwMemberCache.multGlobalT0ACutPars[i]);
      }
      fMultGlobalT0ACutHigh->SetParameter(gfwMemberCache.multGlobalT0ACutPars.size(), cfgMultCorrCuts.cfgGlobalT0AHighSigma);
      for (int i = 0; i < fMultGlobalT0ACutHigh->GetNpar(); ++i) {
        LOGF(info, "fMultGlobalT0ACutHigh par %d = %g", i, fMultGlobalT0ACutHigh->GetParameter(i));
      }
    }

    if (cfgTrackCuts.cfgTPCSectorCut) {
      fPhiCutLow = new TF1("fPhiCutLow", "0.06/x+pi/18.0-0.06", 0, 100);
      fPhiCutHigh = new TF1("fPhiCutHigh", "0.1/x+pi/18.0+0.06", 0, 100);
    }
    // Density dependent corrections
    if (cfgEfficiency.cfgUseDensityDependentCorrection) {
      std::vector<double> pTEffBins = {0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.4, 1.8, 2.2, 2.6, 3.0};
      hFindPtBin = new TH1D("hFindPtBin", "hFindPtBin", pTEffBins.size() - 1, pTEffBins.data());
      funcEff.resize(pTEffBins.size() - 1);
      // LHC24g3 Eff
      std::vector<double> f1p0 = cfgTrackDensityP0;
      std::vector<double> f1p1 = cfgTrackDensityP1;
      for (uint ifunc = 0; ifunc < pTEffBins.size() - 1; ifunc++) {
        funcEff[ifunc] = new TF1(Form("funcEff%i", ifunc), "[0]+[1]*x", 0, 3000);
        funcEff[ifunc]->SetParameters(f1p0[ifunc], f1p1[ifunc]);
      }
      funcV2 = new TF1("funcV2", "[0]+[1]*x+[2]*x*x+[3]*x*x*x+[4]*x*x*x*x", 0, 100);
      funcV2->SetParameters(0.0186111, 0.00351907, -4.38264e-05, 1.35383e-07, -3.96266e-10);
      funcV3 = new TF1("funcV3", "[0]+[1]*x+[2]*x*x+[3]*x*x*x+[4]*x*x*x*x", 0, 100);
      funcV3->SetParameters(0.0174056, 0.000703329, -1.45044e-05, 1.91991e-07, -1.62137e-09);
      funcV4 = new TF1("funcV4", "[0]+[1]*x+[2]*x*x+[3]*x*x*x+[4]*x*x*x*x", 0, 100);
      funcV4->SetParameters(0.008845, 0.000259668, -3.24435e-06, 4.54837e-08, -6.01825e-10);
    }
  }

  static constexpr std::array<std::string_view, 2> FillTimeName = {"before/", "after/"};

  void printResoCuts()
  {
    auto printTable = [](const auto& lbl, const auto& valuesMatrix, const std::string& title) {
      LOGF(info, "===== %s =====", title.c_str());

      size_t nRows = lbl.labels_rows.size();
      size_t nCols = lbl.labels_cols.size();

      // Compute column widths: max of header or value string length
      std::vector<size_t> colWidths(nCols);
      for (size_t c = 0; c < nCols; ++c) {
        size_t maxValLen = 0;
        for (size_t r = 0; r < nRows; ++r) {
          std::ostringstream oss;
          oss << std::fixed << std::setprecision(3) << valuesMatrix[r][c];
          maxValLen = std::max(maxValLen, oss.str().length());
        }
        colWidths[c] = std::max(lbl.labels_cols[c].size(), maxValLen);
      }

      // Determine row label width
      size_t rowLabelWidth = 0;
      for (const auto& rowName : lbl.labels_rows) {
        rowLabelWidth = std::max(rowLabelWidth, rowName.size());
      }
      rowLabelWidth += 2; // for ": "

      // Print header
      std::ostringstream header;
      header << std::setw(rowLabelWidth) << " ";
      for (size_t c = 0; c < nCols; ++c) {
        header << std::setw(colWidths[c]) << lbl.labels_cols[c] << "  ";
      }
      LOGF(info, "%s", header.str().c_str());

      // Print rows
      for (size_t r = 0; r < nRows; ++r) {
        std::ostringstream line;
        line << std::setw(rowLabelWidth) << (lbl.labels_rows[r] + ":");
        for (size_t c = 0; c < nCols; ++c) {
          line << std::setw(colWidths[c]) << std::fixed << std::setprecision(3) << valuesMatrix[r][c] << "  ";
        }
        LOGF(info, "%s", line.str().c_str());
      }
    };

    // ----- nSigma PID -----
    // Map arrays into a 2D vector
    std::vector<std::vector<float>> nSigmaVals(6, std::vector<float>(3));
    for (size_t i = 0; i < nSigmaVals.size(); i++) {
      nSigmaVals[i][0] = tpcNsigmaCut[i]; // TPC
      nSigmaVals[i][1] = tofNsigmaCut[i]; // TOF
      nSigmaVals[i][2] = itsNsigmaCut[i]; // ITS
    }
    printTable(nSigmas.value, nSigmaVals, "nSigma PID Cuts");

    // ----- Resonance Cuts -----
    std::vector<std::vector<float>> resoCutsVals(resoCutVals.size());
    for (size_t r = 0; r < resoCutVals.size(); ++r) {
      resoCutsVals[r] = std::vector<float>(resoCutVals[r].begin(), resoCutVals[r].end());
    }
    printTable(resonanceCuts.value, resoCutsVals, "Resonance Cuts");

    // ----- Resonance Switches -----
    std::vector<std::vector<float>> resoSwitchValsF(resoSwitchVals.size());
    for (size_t r = 0; r < resoSwitchVals.size(); ++r) {
      resoSwitchValsF[r] = std::vector<float>(resoSwitchVals[r].begin(), resoSwitchVals[r].end());
    }
    printTable(resonanceSwitches.value, resoSwitchValsF, "Resonance Switches");
  }
  enum QAFillTime {
    Before,
    After
  };

  template <DataType dt>
  void addConfigObjectsToObjArray(TObjArray* oba, const std::vector<GFW::CorrConfig>& configs, size_t first, size_t last, bool resonanceConfigs = false)
  {
    if (first > last || last > configs.size()) {
      LOGF(fatal, "Invalid correlation configuration range [%zu, %zu) for %zu entries", first, last, configs.size());
    }
    if constexpr (dt == Gen) {
      if (resonanceConfigs && first < static_cast<size_t>(SpeciesCount)) {
        LOGF(fatal, "Generated resonance configurations must start at index %d or later", static_cast<int>(SpeciesCount));
      }
    }
    for (auto it = configs.begin() + first; it != configs.begin() + last; ++it) {
      if constexpr (dt == Gen) {
        if (resonanceConfigs) {
          const auto resonanceIndex = static_cast<size_t>(std::distance(configs.begin(), it)) - SpeciesCount;
          if (resonanceIndex != K0Signal && resonanceIndex != LambdaSignal) {
            continue;
          }
        }
      }
      if (it->pTDif) {
        std::string suffix = "_ptDiff";
        for (auto i = 0; i < fPtAxis->GetNbins(); ++i) {
          std::string index = Form("_pt_%i", i + 1);
          oba->Add(new TNamed(it->Head + index, it->Head + suffix));
        }
      } else {
        oba->Add(new TNamed(it->Head.c_str(), it->Head.c_str()));
      }
    }
  }

  int getMagneticField(uint64_t timestamp)
  {
    // TODO done only once (and not per run). Will be replaced by CCDBConfigurable
    // static o2::parameters::GRPObject* grpo = nullptr;
    static o2::parameters::GRPMagField* grpo = nullptr;
    if (grpo == nullptr) {
      // grpo = ccdb->getForTimeStamp<o2::parameters::GRPObject>("GLO/GRP/GRP", timestamp);
      grpo = ccdb->getForTimeStamp<o2::parameters::GRPMagField>("GLO/Config/GRPMagField", timestamp);
      if (grpo == nullptr) {
        LOGF(fatal, "GRP object not found for timestamp %llu", timestamp);
        return 0;
      }
      LOGF(info, "Retrieved GRP for timestamp %llu with magnetic field of %d kG", timestamp, grpo->getNominalL3Field());
    }
    return grpo->getNominalL3Field();
  }

  void loadCorrections(uint64_t timestamp, int run)
  {
    if (!cfgFill.cfgRunByRun && cfg.correctionsLoaded) {
      return;
    }
    if (!cfgAcceptance.value.empty()) {
      const int acceptanceKey = cfgFill.cfgRunByRun ? run : 0;
      auto cachedAcceptance = cfg.mAcceptanceByRun.find(acceptanceKey);
      if (cachedAcceptance == cfg.mAcceptanceByRun.end()) {
        std::vector<std::shared_ptr<GFWWeights>> acceptanceWeights;
        auto loadAcceptance = [&](const std::string& path) {
          auto* weights = ccdb->getForTimeStamp<GFWWeights>(path, timestamp);
          if (weights == nullptr) {
            LOGF(fatal, "Could not load acceptance weights from %s", path.c_str());
            return;
          }
          auto* clonedWeights = dynamic_cast<GFWWeights*>(weights->Clone());
          if (clonedWeights == nullptr) {
            LOGF(fatal, "Could not clone acceptance weights from %s", path.c_str());
            return;
          }
          acceptanceWeights.emplace_back(clonedWeights);
        };

        std::string runstr = (cfgFill.cfgRunByRun) ? "RunByRun/" : "";
        if (cfgFill.cfgUsePID) {
          loadAcceptance(cfgAcceptance.value + runstr + "ref/");
          loadAcceptance(cfgAcceptance.value + runstr + "ch/");
          loadAcceptance(cfgAcceptance.value + runstr + "pi/");
          loadAcceptance(cfgAcceptance.value + runstr + "ka/");
          loadAcceptance(cfgAcceptance.value + runstr + "pr/");
        } else {
          loadAcceptance(cfgAcceptance.value + runstr);
        }
        cachedAcceptance = cfg.mAcceptanceByRun.emplace(acceptanceKey, std::move(acceptanceWeights)).first;
        LOGF(info, "Loaded acceptance weights for run %d", run);
      }

      cfg.mAcceptance.clear();
      cfg.mAcceptance.reserve(cachedAcceptance->second.size());
      for (const auto& weights : cachedAcceptance->second) {
        cfg.mAcceptance.push_back(weights.get());
      }
    }
    // Run-by-run efficiencies are not supported at the moment
    if (cfg.correctionsLoaded) {
      return;
    }
    if (!cfgEfficiency.cfgEfficiencyPath.value.empty()) {
      if (!cfgEfficiency.cfgUsePIDEfficiencies) {
        if (cfgEfficiency.cfgUse2DEfficiency) {
          cfg.mEfficiency = ccdb->getForTimeStamp<TH2D>(cfgEfficiency.cfgEfficiencyPath, timestamp);
        } else {
          cfg.mEfficiency = ccdb->getForTimeStamp<TH1D>(cfgEfficiency.cfgEfficiencyPath, timestamp);
        }
        if (cfg.mEfficiency == nullptr) {
          LOGF(fatal, "Could not load efficiency histogram from %s", cfgEfficiency.cfgEfficiencyPath.value.c_str());
        }
        LOGF(info, "Loaded efficiency histogram from %s", cfgEfficiency.cfgEfficiencyPath.value.c_str());
      } else {
        std::vector<std::string> species = {"ch", "pi", "ka", "pr", "k0", "lambda"};
        for (const auto& sp : species) {
          if (cfgEfficiency.cfgUse2DEfficiency) {
            cfg.mPIDEfficiencies.push_back(ccdb->getForTimeStamp<TH2D>(cfgEfficiency.cfgEfficiencyPath.value + "/" + sp, timestamp));
          } else {
            cfg.mPIDEfficiencies.push_back(ccdb->getForTimeStamp<TH1D>(cfgEfficiency.cfgEfficiencyPath.value + "/" + sp, timestamp));
          }
          if (cfg.mPIDEfficiencies.back() == nullptr) {
            LOGF(fatal, "Could not load PID efficiency histograms from %s", cfgEfficiency.cfgEfficiencyPath.value + "/" + sp);
          }
          LOGF(info, "Loaded PID efficiency histogram from %s", cfgEfficiency.cfgEfficiencyPath.value + "/" + sp);
        }
      }
    }
    cfg.correctionsLoaded = true;
  }

  void loadCorrections(aod::BCsWithTimestamps::iterator const& bc)
  {
    loadCorrections(bc.timestamp(), bc.runNumber());
  }

  template <typename TTrack>
  double getAcceptance(const TTrack& track, const double& vtxz, int index)
  { // 0 ref, 1 ch, 2 pi, 3 ka, 4 pr
    double wacc = 1;
    if (!cfg.mAcceptance.empty()) {
      wacc = cfg.mAcceptance[index]->getNUA(track.phi(), track.eta(), vtxz);
    }
    return wacc;
  }

  template <typename TTrack>
  double getEfficiency(const TTrack& track, const float& centrality, int pidIndex = 0)
  { //-1 ref, 0 ch, 1 pi, 2 ka, 3 pr, 4 k0, 5 lambda
    double eff = 1.;
    if (!cfgEfficiency.cfgUsePIDEfficiencies) {
      if (!cfg.mEfficiency) {
        return eff;
      }
      if (cfgEfficiency.cfgUse2DEfficiency) {
        eff = dynamic_cast<TH2D*>(cfg.mEfficiency)->GetBinContent(dynamic_cast<TH2D*>(cfg.mEfficiency)->FindBin(track.pt(), centrality));
      } else {
        eff = dynamic_cast<TH1D*>(cfg.mEfficiency)->GetBinContent(dynamic_cast<TH1D*>(cfg.mEfficiency)->FindBin(track.pt()));
      }
    } else {
      if (cfg.mPIDEfficiencies.empty()) {
        return eff;
      }
      if (cfgEfficiency.cfgUse2DEfficiency) {
        eff = dynamic_cast<TH2D*>(cfg.mPIDEfficiencies[pidIndex])->GetBinContent(dynamic_cast<TH2D*>(cfg.mPIDEfficiencies[pidIndex])->FindBin(track.pt(), centrality));
      } else {
        eff = dynamic_cast<TH1D*>(cfg.mPIDEfficiencies[pidIndex])->GetBinContent(dynamic_cast<TH1D*>(cfg.mPIDEfficiencies[pidIndex])->FindBin(track.pt()));
      }
    }
    if (eff == 0) {
      return -1.;
    }
    return 1. / eff;
  }

  template <typename TTrack>
  int getNsigmaPID(const TTrack& track)
  {
    if constexpr (requires { track.trackSel(); }) {
      const int shift = cfgDerived.cfgPidWindow * aod::gfwtrack::PidWindowBits;
      const uint64_t selection = track.trackSel();
      int identified = -1;
      for (int species = Pions; species <= Protons; ++species) {
        const auto bitOffset = static_cast<unsigned int>(shift + species);
        const auto tpcBit = static_cast<uint64_t>(aod::gfwtrack::kTpcPi) << bitOffset;
        const auto tofBit = static_cast<uint64_t>(aod::gfwtrack::kTofPi) << bitOffset;
        bool accepted = (selection & tpcBit) != 0;
        if (track.pt() > cfgPIDCuts.cfgTofPtCut) {
          accepted = accepted && track.hasTOF() && (selection & tofBit) != 0;
        }
        if (!accepted) {
          continue;
        }
        if (identified >= 0) {
          return 0;
        }
        identified = species;
      }
      return identified + 1;
    } else {
      // Computing Nsigma arrays for pion, kaon, and protons
      std::array<float, 3> nSigmaTPC = {track.tpcNSigmaPi(), track.tpcNSigmaKa(), track.tpcNSigmaPr()};
      std::array<float, 3> nSigmaCombined = {std::hypot(track.tpcNSigmaPi(), track.tofNSigmaPi()), std::hypot(track.tpcNSigmaKa(), track.tofNSigmaKa()), std::hypot(track.tpcNSigmaPr(), track.tofNSigmaPr())};
      int pid = -1;
      float nsigma = 3.0;

      // Choose which nSigma to use
      std::array<float, 3> nSigmaToUse = (track.pt() > cfgPIDCuts.cfgTofPtCut && track.hasTOF()) ? nSigmaCombined : nSigmaTPC;
      if (track.pt() > cfgPIDCuts.cfgTofPtCut && !track.hasTOF()) {
        return 0;
      }

      const int numSpecies = 3;
      int pidCount = 0;
      // Select particle with the lowest nsigma
      for (int i = 0; i < numSpecies; ++i) {
        if (std::abs(nSigmaToUse[i]) < nsigma) {
          if (pidCount > 0 && cfgPIDCuts.cfgUseStrictPID) {
            return 0; // more than one particle with low nsigma
          }

          pidCount++;
          pid = i;
          if (!cfgPIDCuts.cfgUseStrictPID) {
            nsigma = std::abs(nSigmaToUse[i]);
          }
        }
      }

      return pid + 1; // shift the pid by 1, 1 = pion, 2 = kaon, 3 = proton
    }
  }

  template <typename TTrack>
  int getNsigmaPIDAssymmetric(const TTrack& track)
  {
    // Computing Nsigma arrays for pion, kaon, and protons
    std::array<float, 3> nSigmaTPC = {track.tpcNSigmaPi(), track.tpcNSigmaKa(), track.tpcNSigmaPr()};
    std::array<float, 3> nSigmaTOF = {track.tofNSigmaPi(), track.tofNSigmaKa(), track.tofNSigmaPr()};
    std::array<float, 3> nSigmaITS = {itsResponse.nSigmaITS<o2::track::PID::Pion>(track), itsResponse.nSigmaITS<o2::track::PID::Kaon>(track), itsResponse.nSigmaITS<o2::track::PID::Proton>(track)};
    int pid = -1;

    std::array<float, 3> nSigmaToUse = cfgPIDCuts.cfgUseItsPID ? nSigmaITS : nSigmaTPC;             // Choose which nSigma to use: TPC or ITS
    std::array<float, 6> detectorNsigmaCut = cfgPIDCuts.cfgUseItsPID ? itsNsigmaCut : tpcNsigmaCut; // Choose which nSigma to use: TPC or ITS

    bool isPion = false, isKaon = false, isProton = false;
    bool isDetectedPion = nSigmaToUse[0] < detectorNsigmaCut[0] && nSigmaToUse[0] > detectorNsigmaCut[0 + 3];
    bool isDetectedKaon = nSigmaToUse[1] < detectorNsigmaCut[1] && nSigmaToUse[1] > detectorNsigmaCut[1 + 3];
    bool isDetectedProton = nSigmaToUse[2] < detectorNsigmaCut[2] && nSigmaToUse[2] > detectorNsigmaCut[2 + 3];

    bool isTofPion = nSigmaTOF[0] < tofNsigmaCut[0] && nSigmaTOF[0] > tofNsigmaCut[0 + 3];
    bool isTofKaon = nSigmaTOF[1] < tofNsigmaCut[1] && nSigmaTOF[1] > tofNsigmaCut[1 + 3];
    bool isTofProton = nSigmaTOF[2] < tofNsigmaCut[2] && nSigmaTOF[2] > tofNsigmaCut[2 + 3];

    if (track.pt() > cfgPIDCuts.cfgTofPtCut && !track.hasTOF()) {
      return 0;
    }

    if (track.pt() > cfgPIDCuts.cfgTofPtCut && track.hasTOF()) {
      isPion = isTofPion && isDetectedPion;
      isKaon = isTofKaon && isDetectedKaon;
      isProton = isTofProton && isDetectedProton;
    } else {
      isPion = isDetectedPion;
      isKaon = isDetectedKaon;
      isProton = isDetectedProton;
    }

    if ((isPion && isKaon) || (isPion && isProton) || (isKaon && isProton)) {
      return 0; // more than one particle satisfy the criteria
    }

    if (isPion) {
      pid = Pions;
    } else if (isKaon) {
      pid = Kaons;
    } else if (isProton) {
      pid = Protons;
    } else {
      return 0; // no particle satisfies the criteria
    }

    return pid + 1; // shift the pid by 1, 1 = pion, 2 = kaon, 3 = proton
  }

  template <typename TCollision>
  bool eventSelected(const TCollision& collision, const int multTrk, const int run)
  {
    // Cut on trigger alias
    if (cfgEventCutFlags.cfgTVXinTRD) {
      if (collision.alias_bit(TVXinTRD)) {
        // TRD triggered
        // "CMTVX-B-NOPF-TRD,minbias_TVX"
        return false;
      }
      registryQA.fill(HIST("eventQA/eventSel"), TVXinTRD);
      if (cfgFill.cfgFillRunByRunQA) {
        th1sList[run][EventSel]->Fill(TVXinTRD);
      }
    }
    // Cut on event selection flags
    for (const auto& cut : eventcutflags) {
      if (!cut.enabled) {
        continue;
      }
      if (!collision.selection_bit(cut.flag)) {
        return false;
      }
      registryQA.fill(HIST("eventQA/eventSel"), cut.histBin);
      if (cfgFill.cfgFillRunByRunQA) {
        th1sList[run][EventSel]->Fill(cut.histBin);
      }
    }
    // Cut on vertex
    if (!selectVertex(collision)) {
      return false;
    }
    // Cut on multiplicity correlations - data driven
    if (cfgEventSelection.cfgMultCut) {
      if (!selectMultiplicityCorrelation(collision, multTrk, run)) {
        return false;
      }
    }
    return true;
  }

  template <typename TCollision>
  bool selectVertex(const TCollision& collision)
  {
    float vtxz = -999;
    if (collision.numContrib() > 1) {
      vtxz = collision.posZ();
      float zRes = std::sqrt(collision.covZZ());
      float minZRes = 0.25;
      int minNContrib = 20;
      if (zRes > minZRes && collision.numContrib() < minNContrib) {
        vtxz = -999;
      }
    }
    if (vtxz > gfwMemberCache.vtxZup || vtxz < gfwMemberCache.vtxZlow) {
      return false;
    }

    return true;
  }

  template <typename TCollision>
  bool selectMultiplicityCorrelation(const TCollision& collision, const int multTrk, const int run)
  {
    auto multNTracksPV = collision.multNTracksPV();
    if (multNTracksPV < fMultPVCutLow->Eval(collision.centFT0C())) {
      return false;
    }
    if (multNTracksPV > fMultPVCutHigh->Eval(collision.centFT0C())) {
      return false;
    }
    if (multTrk < fMultCutLow->Eval(collision.centFT0C())) {
      return false;
    }
    if (multTrk > fMultCutHigh->Eval(collision.centFT0C())) {
      return false;
    }
    if (multTrk > fMultPVGlobalCutHigh->Eval(collision.multNTracksPV())) {
      return false;
    }

    if (!(cfgMultCorrCuts.cfgMultGlobalASideCorrCutFunction->empty()) && static_cast<double>(collision.multFV0A()) < fMultGlobalV0ACutLow->Eval(multTrk)) {
      return false;
    }
    if (!(cfgMultCorrCuts.cfgMultGlobalASideCorrCutFunction->empty()) && static_cast<double>(collision.multFV0A()) > fMultGlobalV0ACutHigh->Eval(multTrk)) {
      return false;
    }
    if (!(cfgMultCorrCuts.cfgMultGlobalASideCorrCutFunction->empty()) && static_cast<double>(collision.multFT0A()) < fMultGlobalT0ACutLow->Eval(multTrk)) {
      return false;
    }
    if (!(cfgMultCorrCuts.cfgMultGlobalASideCorrCutFunction->empty()) && static_cast<double>(collision.multFT0A()) > fMultGlobalT0ACutHigh->Eval(multTrk)) {
      return false;
    }
    registryQA.fill(HIST("eventQA/eventSel"), MultCuts);
    if (cfgFill.cfgFillRunByRunQA) {
      th1sList[run][EventSel]->Fill(MultCuts);
    }
    return true;
  }

  template <typename TTrack>
  bool trackSelected(const TTrack& track, const int field)
  {
    if constexpr (requires { track.trackSel(); }) {
      const uint32_t required = cfgDerived.cfgTrackSelectionMask;
      return (track.trackSel() & required) == required;
    } else {
      if (cfgTrackCuts.cfgTPCSectorCut) {
        double phimodn = track.phi();
        if (field < 0) { // for negative polarity field
          phimodn = o2::constants::math::TwoPI - phimodn;
        }
        if (track.sign() < 0) { // for negative charge
          phimodn = o2::constants::math::TwoPI - phimodn;
        }
        if (phimodn < 0) {
          LOGF(warning, "phi < 0: %g", phimodn);
        }

        phimodn += o2::constants::math::PI / 18.0; // to center gap in the middle
        phimodn = fmod(phimodn, o2::constants::math::PI / 9.0);
        if (cfgFill.cfgFillQA) {
          registryQA.fill(HIST("trackQA/before/pt_phi"), track.pt(), phimodn);
        }
        if (phimodn < fPhiCutHigh->Eval(track.pt()) && phimodn > fPhiCutLow->Eval(track.pt())) {
          return false; // reject track
        }
        if (cfgFill.cfgFillQA) {
          registryQA.fill(HIST("trackQA/after/pt_phi"), track.pt(), phimodn);
        }
      }
      if (cfgTrackCuts.cfgDCAxyNSigma && (std::fabs(track.dcaXY()) > fPtDepDCAxy->Eval(track.pt()))) {
        return false;
      }
      if (!cfgTrackCuts.cfgDCAzPtDep.value.empty() && std::fabs(track.dcaZ()) > fPtDepDCAz->Eval(track.pt())) {
        return false;
      }
      if (cfgTrackCuts.cfgIsPVContributor && !track.isPVContributor()) {
        return false;
      }
      return ((track.tpcNClsCrossedRows() >= cfgTrackCuts.cfgNTPCXrows) && (track.tpcNClsFound() >= cfgTrackCuts.cfgNTPCCls) && (track.itsNCls() >= cfgTrackCuts.cfgMinNITSCls));
    }
  }

  template <typename TTrack>
  bool nchSelected(const TTrack& track)
  {
    if constexpr (requires { track.trackSel(); }) {
      return (track.trackSel() & aod::gfwtrack::NominalMask) == aod::gfwtrack::NominalMask;
    } else {
      // Renormalise to default cut
      const float defaultNsigma = 7;
      if (cfgTrackCuts.cfgDCAxyNSigma && (std::fabs(track.dcaXY()) > defaultNsigma / cfgTrackCuts.cfgDCAxyNSigma * fPtDepDCAxy->Eval(track.pt()))) {
        return false;
      }
      if (!cfgTrackCuts.cfgDCAzPtDep.value.empty() && std::fabs(track.dcaZ()) > fPtDepDCAz->Eval(track.pt())) {
        return false;
      }
      int tpcNClsCrossedRowsDefault = 70;
      int tpcNClsFoundDefault = 50;
      int itsNclsDefault = 5;
      return ((track.tpcNClsCrossedRows() >= tpcNClsCrossedRowsDefault) && (track.tpcNClsFound() >= tpcNClsFoundDefault) && (track.itsNCls() >= itsNclsDefault));
    }
  }

  template <typename TTrack>
  void fillWeights(const TTrack& track, const double vtxz, const int pid_index, const int run)
  {
    if (cfgFill.cfgUsePID) {
      std::array<double, SpeciesCount> ptpidmins = {gfwMemberCache.ptpoilow, gfwMemberCache.ptpoilow, 0.3, 0.5}; // min pt for ch, pi, ka, pr
      std::array<double, SpeciesCount> ptpidmaxs = {gfwMemberCache.ptpoiup, gfwMemberCache.ptpoiup, 6.0, 6.0};   // max pt for ch, pi, ka, pr
      bool withinPtPOI = (ptpidmins[pid_index] < track.pt()) && (track.pt() < ptpidmaxs[pid_index]);             // within POI pT range
      bool withinPtRef = (gfwMemberCache.ptreflow < track.pt()) && (track.pt() < gfwMemberCache.ptrefup);        // within RF pT range
      if (cfgFill.cfgFillRunByRunQA) {
        if (withinPtRef && !pid_index) {
          th3sList[run][NUAref]->Fill(track.phi(), track.eta(), vtxz); // pt-subset of charged particles for ref flow
        }
        if (withinPtPOI) {
          th3sList[run][NUAch + pid_index]->Fill(track.phi(), track.eta(), vtxz); // charged and id'ed particle weights
        }
      } else {
        if (withinPtRef && !pid_index) {
          registryQA.fill(HIST("phi_eta_vtxz_ref"), track.phi(), track.eta(), vtxz); // pt-subset of charged particles for ref flow
        }
        if (withinPtPOI) {
          switch (pid_index) {
            case 0:
              registryQA.fill(HIST("phi_eta_vtxz_ch"), track.phi(), track.eta(), vtxz); // charged particle weights
              break;
            case 1:
              registryQA.fill(HIST("phi_eta_vtxz_pi"), track.phi(), track.eta(), vtxz); // pion weights
              break;
            case 2:
              registryQA.fill(HIST("phi_eta_vtxz_ka"), track.phi(), track.eta(), vtxz); // kaon weights
              break;
            case 3:
              registryQA.fill(HIST("phi_eta_vtxz_pr"), track.phi(), track.eta(), vtxz); // proton weights
              break;
            default:
              break;
          }
        }
      }
    } else {
      if (cfgFill.cfgFillRunByRunQA) {
        th3sList[run][NUAref]->Fill(track.phi(), track.eta(), vtxz);
      } else {
        registryQA.fill(HIST("phi_eta_vtxz_ref"), track.phi(), track.eta(), vtxz);
      }
    }
  }

  void createRunByRunHistograms(const int run)
  {
    LOGF(info, "Creating histograms for run %d", run);
    AxisSpec phiAxis = {gfwMemberCache.phibins, gfwMemberCache.philow, gfwMemberCache.phiup, "#phi"};
    AxisSpec phiModAxis = {100, 0, constants::math::PI / 9, "fmod(#varphi,#pi/9)"};
    AxisSpec etaAxis = {gfwMemberCache.etabins, cfgKinematics.cfgEta->first, cfgKinematics.cfgEta->second, "#eta"};
    AxisSpec vtxAxis = {gfwMemberCache.vtxZbins, -cfgVtxZ, cfgVtxZ, "Vtx_{z} (cm)"};
    AxisSpec nchAxis = {gfwMemberCache.nchbins, gfwMemberCache.nchlow, gfwMemberCache.nchup, "N_{ch}"};
    AxisSpec centAxis = {gfwMemberCache.centbinning, "Centrality (%)"};
    AxisSpec ptAxis = {gfwMemberCache.ptbinning, "#it{p}_{T} GeV/#it{c}"};
    std::vector<std::shared_ptr<TH1>> histos(TH1NameCount);
    histos[Phi] = registryQA.add<TH1>(Form("%d/phi", run), "", {HistType::kTH1D, {phiAxis}});
    histos[Eta] = registryQA.add<TH1>(Form("%d/eta", run), "", {HistType::kTH1D, {etaAxis}});
    histos[VtxZ] = registryQA.add<TH1>(Form("%d/vtxz", run), "", {HistType::kTH1D, {vtxAxis}});
    histos[Mult] = registryQA.add<TH1>(Form("%d/mult", run), "", {HistType::kTH1D, {nchAxis}});
    histos[Cent] = registryQA.add<TH1>(Form("%d/cent", run), "", {HistType::kTH1D, {centAxis}});
    histos[EventSel] = registryQA.add<TH1>(Form("%d/eventSel", run), "Number of Events;; Counts", {HistType::kTH1D, {{15, 0.5, 15.5}}});
    histos[EventSel]->GetXaxis()->SetBinLabel(FilteredEvent, "Filtered event");
    histos[EventSel]->GetXaxis()->SetBinLabel(Sel8, "sel8");
    histos[EventSel]->GetXaxis()->SetBinLabel(Occupancy, "occupancy");
    histos[EventSel]->GetXaxis()->SetBinLabel(TVXinTRD, "TVXinTRD");
    histos[EventSel]->GetXaxis()->SetBinLabel(NoSameBunchPileup, "NoSameBunchPileup");
    histos[EventSel]->GetXaxis()->SetBinLabel(IsGoodZvtxFT0vsPV, "IsGoodZvtxFT0vsPV");
    histos[EventSel]->GetXaxis()->SetBinLabel(NoCollInTimeRangeStandard, "NoCollInTimeRangeStandard");
    histos[EventSel]->GetXaxis()->SetBinLabel(NoCollInRofStandard, "NoCollInRofStandard");
    histos[EventSel]->GetXaxis()->SetBinLabel(NoHighMultCollInPrevRof, "NoHighMultCollInPrevRof");
    histos[EventSel]->GetXaxis()->SetBinLabel(NoTimeFrameBorder, "NoTimeFrameBorder");
    histos[EventSel]->GetXaxis()->SetBinLabel(NoITSROFrameBorder, "NoITSROFrameBorder");
    histos[EventSel]->GetXaxis()->SetBinLabel(IsVertexITSTPC, "IsVertexITSTPC");
    histos[EventSel]->GetXaxis()->SetBinLabel(IsGoodITSLayersAll, "IsGoodITSLayersAll");
    histos[EventSel]->GetXaxis()->SetBinLabel(MultCuts, "after Mult cuts");
    histos[EventSel]->GetXaxis()->SetBinLabel(TrackCent, "has track + within cent");
    th1sList.insert(std::make_pair(run, histos));
    std::vector<std::shared_ptr<TH3>> histos3d(TH3NameCount);
    if (cfgFill.cfgUsePID) {
      histos3d[NUAref] = registryQA.add<TH3>(Form("%d/phi_eta_vtxz_ref", run), "", {HistType::kTH3D, {phiAxis, etaAxis, vtxAxis}});
      histos3d[NUAch] = registryQA.add<TH3>(Form("%d/phi_eta_vtxz_ch", run), "", {HistType::kTH3D, {phiAxis, etaAxis, vtxAxis}});
      histos3d[NUApi] = registryQA.add<TH3>(Form("%d/phi_eta_vtxz_pi", run), "", {HistType::kTH3D, {phiAxis, etaAxis, vtxAxis}});
      histos3d[NUAka] = registryQA.add<TH3>(Form("%d/phi_eta_vtxz_ka", run), "", {HistType::kTH3D, {phiAxis, etaAxis, vtxAxis}});
      histos3d[NUApr] = registryQA.add<TH3>(Form("%d/phi_eta_vtxz_pr", run), "", {HistType::kTH3D, {phiAxis, etaAxis, vtxAxis}});
    } else {
      histos3d[NUAref] = registryQA.add<TH3>(Form("%d/phi_eta_vtxz_ref", run), "", {HistType::kTH3D, {phiAxis, etaAxis, vtxAxis}});
    }
    histos3d[PtPhiMult] = registryQA.add<TH3>(Form("%d/pt_phi_mult", run), "", {HistType::kTH3D, {ptAxis, phiModAxis, (cfgEventSelection.cfgUseNch) ? nchAxis : centAxis}});
    th3sList.insert(std::make_pair(run, histos3d));
  }

  struct AcceptedTracks {
    float total = 0;
    unsigned int totaluncorr = 0;
  };

  using NptHistos = std::vector<std::unique_ptr<TH1>>;
  using NptDenominators = std::array<double, SpeciesCount>;

  NptDenominators getNptDenominators(const NptHistos& nptHistos)
  {
    NptDenominators dns = {nptHistos[ChargedID]->Integral(), nptHistos[ChargedID]->Integral(), nptHistos[ChargedID]->Integral(), nptHistos[ChargedID]->Integral()};
    if (cfgFill.cfgUsePIDTotal) {
      dns[PionID] = nptHistos[PionID]->Integral();
      dns[KaonID] = nptHistos[KaonID]->Integral();
      dns[ProtonID] = nptHistos[ProtonID]->Integral();
    }
    return dns;
  }

  template <DataType dt, typename TRecoName, typename TGenName, typename... Args>
  void fillFractionProfile(const TRecoName& recoName, const TGenName& genName, Args... args)
  {
    if constexpr (dt == Gen) {
      registryGen.fill(genName, args...);
    } else {
      registry.fill(recoName, args...);
    }
  }

  template <DataType dt>
  void fillCombinedFractionProfile(FractionSetup setup, int index, bool resonance, double pt, double centmult, double fraction, double weight)
  {
    if (!cfgMethod.cfgStoreCombinedFractionWeights || weight <= 0. ||
        (resonance ? !cfgFill.cfgAnalyseK0Lambda : !cfgFill.cfgAnalyseChargedHadrons)) {
      return;
    }
    if constexpr (dt == Gen) {
      if (resonance && index != K0Signal && index != LambdaSignal) {
        return;
      }
    }
    if (setup == FractionV02) {
      if (resonance) {
        switch (index) {
          case 0:
            fillFractionProfile<dt>(HIST("npt_v02_K0_sb1_w3pc"), HIST("MCGen/npt_v02_K0_sb1_w3pc"), pt, centmult, fraction, weight);
            break;
          case 1:
            fillFractionProfile<dt>(HIST("npt_v02_K0_sig_w3pc"), HIST("MCGen/npt_v02_K0_sig_w3pc"), pt, centmult, fraction, weight);
            break;
          case 2:
            fillFractionProfile<dt>(HIST("npt_v02_K0_sb2_w3pc"), HIST("MCGen/npt_v02_K0_sb2_w3pc"), pt, centmult, fraction, weight);
            break;
          case 3:
            fillFractionProfile<dt>(HIST("npt_v02_Lambda_sb1_w3pc"), HIST("MCGen/npt_v02_Lambda_sb1_w3pc"), pt, centmult, fraction, weight);
            break;
          case 4:
            fillFractionProfile<dt>(HIST("npt_v02_Lambda_sig_w3pc"), HIST("MCGen/npt_v02_Lambda_sig_w3pc"), pt, centmult, fraction, weight);
            break;
          case 5:
            fillFractionProfile<dt>(HIST("npt_v02_Lambda_sb2_w3pc"), HIST("MCGen/npt_v02_Lambda_sb2_w3pc"), pt, centmult, fraction, weight);
            break;
          default:
            return;
        }
      } else {
        switch (index) {
          case 0:
            fillFractionProfile<dt>(HIST("npt_v02_ch_w3pc"), HIST("MCGen/npt_v02_ch_w3pc"), pt, centmult, fraction, weight);
            break;
          case 1:
            fillFractionProfile<dt>(HIST("npt_v02_pi_w3pc"), HIST("MCGen/npt_v02_pi_w3pc"), pt, centmult, fraction, weight);
            break;
          case 2:
            fillFractionProfile<dt>(HIST("npt_v02_ka_w3pc"), HIST("MCGen/npt_v02_ka_w3pc"), pt, centmult, fraction, weight);
            break;
          case 3:
            fillFractionProfile<dt>(HIST("npt_v02_pr_w3pc"), HIST("MCGen/npt_v02_pr_w3pc"), pt, centmult, fraction, weight);
            break;
          default:
            return;
        }
      }
    } else {
      if (resonance) {
        switch (index) {
          case 0:
            fillFractionProfile<dt>(HIST("npt_v0_K0_sb1_w2pc"), HIST("MCGen/npt_v0_K0_sb1_w2pc"), pt, centmult, fraction, weight);
            break;
          case 1:
            fillFractionProfile<dt>(HIST("npt_v0_K0_sig_w2pc"), HIST("MCGen/npt_v0_K0_sig_w2pc"), pt, centmult, fraction, weight);
            break;
          case 2:
            fillFractionProfile<dt>(HIST("npt_v0_K0_sb2_w2pc"), HIST("MCGen/npt_v0_K0_sb2_w2pc"), pt, centmult, fraction, weight);
            break;
          case 3:
            fillFractionProfile<dt>(HIST("npt_v0_Lambda_sb1_w2pc"), HIST("MCGen/npt_v0_Lambda_sb1_w2pc"), pt, centmult, fraction, weight);
            break;
          case 4:
            fillFractionProfile<dt>(HIST("npt_v0_Lambda_sig_w2pc"), HIST("MCGen/npt_v0_Lambda_sig_w2pc"), pt, centmult, fraction, weight);
            break;
          case 5:
            fillFractionProfile<dt>(HIST("npt_v0_Lambda_sb2_w2pc"), HIST("MCGen/npt_v0_Lambda_sb2_w2pc"), pt, centmult, fraction, weight);
            break;
          default:
            return;
        }
      } else {
        switch (index) {
          case 0:
            fillFractionProfile<dt>(HIST("npt_v0_ch_w2pc"), HIST("MCGen/npt_v0_ch_w2pc"), pt, centmult, fraction, weight);
            break;
          case 1:
            fillFractionProfile<dt>(HIST("npt_v0_pi_w2pc"), HIST("MCGen/npt_v0_pi_w2pc"), pt, centmult, fraction, weight);
            break;
          case 2:
            fillFractionProfile<dt>(HIST("npt_v0_ka_w2pc"), HIST("MCGen/npt_v0_ka_w2pc"), pt, centmult, fraction, weight);
            break;
          case 3:
            fillFractionProfile<dt>(HIST("npt_v0_pr_w2pc"), HIST("MCGen/npt_v0_pr_w2pc"), pt, centmult, fraction, weight);
            break;
          default:
            return;
        }
      }
    }
  }

  template <DataType dt>
  void fillNptRegistry(FractionSetup setup, const float& centmult, const NptHistos& nptHistos, const NptDenominators& dns)
  {
    if (!cfgFill.cfgAnalyseChargedHadrons || dns[ChargedID] <= 0) {
      return;
    }

    for (int i = 1; i <= fPtAxis->GetNbins(); ++i) {
      if (setup == FractionV02) {
        fillFractionProfile<dt>(HIST("npt_v02_ch"), HIST("MCGen/npt_v02_ch"), fPtAxis->GetBinCenter(i), centmult, nptHistos[ChargedID]->GetBinContent(i) / dns[ChargedID], cfgMethod.cfgUseMultiplicityFractionWeights ? dns[ChargedID] : 1.0);
        if (dns[PionID] > 0) {
          fillFractionProfile<dt>(HIST("npt_v02_pi"), HIST("MCGen/npt_v02_pi"), fPtAxis->GetBinCenter(i), centmult, nptHistos[PionID]->GetBinContent(i) / dns[PionID], cfgMethod.cfgUseMultiplicityFractionWeights ? dns[PionID] : 1.0);
        }
        if (dns[KaonID] > 0) {
          fillFractionProfile<dt>(HIST("npt_v02_ka"), HIST("MCGen/npt_v02_ka"), fPtAxis->GetBinCenter(i), centmult, nptHistos[KaonID]->GetBinContent(i) / dns[KaonID], cfgMethod.cfgUseMultiplicityFractionWeights ? dns[KaonID] : 1.0);
        }
        if (dns[ProtonID] > 0) {
          fillFractionProfile<dt>(HIST("npt_v02_pr"), HIST("MCGen/npt_v02_pr"), fPtAxis->GetBinCenter(i), centmult, nptHistos[ProtonID]->GetBinContent(i) / dns[ProtonID], cfgMethod.cfgUseMultiplicityFractionWeights ? dns[ProtonID] : 1.0);
        }
      } else {
        fillFractionProfile<dt>(HIST("npt_v0_ch"), HIST("MCGen/npt_v0_ch"), fPtAxis->GetBinCenter(i), centmult, nptHistos[ChargedID]->GetBinContent(i) / dns[ChargedID], cfgMethod.cfgUseMultiplicityFractionWeights ? dns[ChargedID] : 1.0);
        if (dns[PionID] > 0) {
          fillFractionProfile<dt>(HIST("npt_v0_pi"), HIST("MCGen/npt_v0_pi"), fPtAxis->GetBinCenter(i), centmult, nptHistos[PionID]->GetBinContent(i) / dns[PionID], cfgMethod.cfgUseMultiplicityFractionWeights ? dns[PionID] : 1.0);
        }
        if (dns[KaonID] > 0) {
          fillFractionProfile<dt>(HIST("npt_v0_ka"), HIST("MCGen/npt_v0_ka"), fPtAxis->GetBinCenter(i), centmult, nptHistos[KaonID]->GetBinContent(i) / dns[KaonID], cfgMethod.cfgUseMultiplicityFractionWeights ? dns[KaonID] : 1.0);
        }
        if (dns[ProtonID] > 0) {
          fillFractionProfile<dt>(HIST("npt_v0_pr"), HIST("MCGen/npt_v0_pr"), fPtAxis->GetBinCenter(i), centmult, nptHistos[ProtonID]->GetBinContent(i) / dns[ProtonID], cfgMethod.cfgUseMultiplicityFractionWeights ? dns[ProtonID] : 1.0);
        }
      }
    }
  }

  void fillNptHistos(NptHistos& nptHistos, const float pt, const int pidIndex, const double weightCh, const double weightPid)
  {
    if (weightCh > 0) {
      nptHistos[ChargedID]->Fill(pt, weightCh);
    }
    if (pidIndex == PionID && weightPid > 0) {
      nptHistos[PionID]->Fill(pt, weightPid);
    }
    if (pidIndex == KaonID && weightPid > 0) {
      nptHistos[KaonID]->Fill(pt, weightPid);
    }
    if (pidIndex == ProtonID && weightPid > 0) {
      nptHistos[ProtonID]->Fill(pt, weightPid);
    }
  }

  void fillNptHistosForEta(const float eta, const float pt, const int pidIndex, const double weightCh, const double weightPid)
  {
    if (eta > cfgKinematics.cfgEtaNptV02->first && eta < cfgKinematics.cfgEtaNptV02->second) {
      fillNptHistos(histosNpt[FractionV02], pt, pidIndex, weightCh, weightPid);
    }
    if (eta > cfgKinematics.cfgEtaNptV0->first && eta < cfgKinematics.cfgEtaNptV0->second) {
      fillNptHistos(histosNpt[FractionV0], pt, pidIndex, weightCh, weightPid);
    }
  }

  template <DataType dt>
  void fillOutputContainers(const float& centmult, const double& rndm)
  {
    auto& flowContainer = (dt == Gen) ? fFCgen : fFC;
    auto& flowPtContainer = (dt == Gen) ? fFCptGen : fFCpt;
    const auto& nptV02 = histosNpt[FractionV02];
    const auto& nptV0 = histosNpt[FractionV0];
    const auto dnsV02 = getNptDenominators(nptV02);
    const auto dnsV0 = getNptDenominators(nptV0);
    const auto& flowWeightModes = cfgMethod.cfgFlowProfileWeightModes.value;
    auto useV02Denominator = [&](uint index) {
      return flowWeightModes.empty() ? (cfgMethod.cfgUseMultiplicityFractionWeights && corrconfigs[index].Head.find("3pcW") != std::string::npos) : flowWeightModes[index] == 1;
    };

    flowPtContainer->calculateCorrelations();
    flowPtContainer->calculateSubeventCorrelations();
    flowPtContainer->fillPtProfiles(centmult, rndm);
    flowPtContainer->fillSubeventPtProfiles(centmult, rndm);
    flowPtContainer->fillCMProfiles(centmult, rndm);
    flowPtContainer->fillCMSubeventProfiles(centmult, rndm);
    if (!cfgMethod.cfgUseGapMethod) {
      flowPtContainer->fillVnPtStdProfiles(centmult, rndm);
    }

    for (uint l_ind = 0; l_ind < corrconfigs.size(); ++l_ind) {
      if (!corrconfigs.at(l_ind).pTDif) {
        auto dnx = fGFW->Calculate(corrconfigs.at(l_ind), 0, kTRUE).real();
        if (dnx == 0) {
          continue;
        }
        auto val = fGFW->Calculate(corrconfigs.at(l_ind), 0, kFALSE).real() / dnx;
        if (std::abs(val) < 1) {
          if (useV02Denominator(l_ind)) {
            dnx *= dnsV02[ChargedID];
          }
          flowContainer->FillProfile(corrconfigs.at(l_ind).Head.c_str(), centmult, val, cfgMethod.cfgUseMultiplicityFlowWeights ? dnx : 1.0, rndm);
          if (cfgMethod.cfgUseGapMethod) {
            flowPtContainer->fillVnPtProfiles(centmult, val, dnx, rndm, gfwMemberCache.configs.GetpTCorrMasks()[l_ind]);
          }
        }
        continue;
      }
      for (int i = 1; i <= fPtAxis->GetNbins(); i++) {
        auto dnx = fGFW->Calculate(corrconfigs.at(l_ind), i - 1, kTRUE).real();
        if (dnx == 0) {
          continue;
        }
        auto val = fGFW->Calculate(corrconfigs.at(l_ind), i - 1, kFALSE).real() / dnx;
        if (std::abs(val) < 1) {
          if (useV02Denominator(l_ind)) {
            dnx *= dnsV02[ChargedID];
          }
          flowContainer->FillProfile(Form("%s_pt_%i", corrconfigs.at(l_ind).Head.c_str(), i), centmult, val, cfgMethod.cfgUseMultiplicityFlowWeights ? dnx : 1.0, rndm);
        }
      }
    }

    fillNptRegistry<dt>(FractionV02, centmult, nptV02, dnsV02);
    fillNptRegistry<dt>(FractionV0, centmult, nptV0, dnsV0);
    if (cfgMethod.cfgStoreCombinedFractionWeights && flowPtContainer->corrDen[1] > 0.) {
      constexpr std::array<const char*, SpeciesCount> ProfileNames = {"mpt1_w2pc_ch", "mpt1_w2pc_pi", "mpt1_w2pc_ka", "mpt1_w2pc_pr"};
      for (int species = 0; species < SpeciesCount; ++species) {
        if (species != ChargedID && !cfgFill.cfgAnalyseChargedHadrons) {
          continue;
        }
        flowPtContainer->fillPtProfile(ProfileNames[species], 1, centmult, flowPtContainer->corrDen[1] * dnsV0[species], rndm);
      }
    }

    if (cfgFill.cfgAnalyseChargedHadrons && corrconfigsV02.size() < SpeciesCount) {
      return;
    }

    if (cfgFill.cfgAnalyseChargedHadrons && dnsV02[ChargedID] > 0) {
      for (uint l_ind = 0; l_ind < SpeciesCount; ++l_ind) {
        for (int i = 1; i <= fPtAxis->GetNbins(); i++) {
          auto dnx = fGFW->Calculate(corrconfigsV02.at(l_ind), i - 1, kTRUE).real();
          if (dnx == 0) {
            continue;
          }
          auto val = fGFW->Calculate(corrconfigsV02.at(l_ind), i - 1, kFALSE).real() / dnx;
          if (std::abs(val) < 1 && dnsV02[l_ind] > 0) {
            fillCombinedFractionProfile<dt>(FractionV02, l_ind, false, fPtAxis->GetBinCenter(i), centmult, nptV02[l_ind]->GetBinContent(i) / dnsV02[l_ind], dnx * dnsV02[l_ind]);
            if (cfgMethod.cfgUseMultiplicityFractionWeights) {
              dnx *= dnsV02[l_ind];
            }
            flowContainer->FillProfile(Form("%s_pt_%i", corrconfigsV02.at(l_ind).Head.c_str(), i), centmult, val * nptV02[l_ind]->GetBinContent(i) / dnsV02[l_ind], cfgMethod.cfgUseMultiplicityFlowWeights ? dnx : 1.0, rndm);
          }
        }
      }
    }

    if (!cfgFill.cfgAnalyseChargedHadrons) {
      return;
    }
    if (corrconfigsV0.size() < SpeciesCount) {
      return;
    }

    if (flowPtContainer->corrDen[1] == 0.) {
      return;
    }
    double dnx = flowPtContainer->corrDen[1];
    double mpt = flowPtContainer->corrNum[1] / dnx;
    if (std::isnan(mpt)) {
      return;
    }

    for (uint l_ind = 0; l_ind < SpeciesCount; ++l_ind) {
      for (int i = 1; i <= fPtAxis->GetNbins(); i++) {
        if (dnsV0[l_ind] > 0) {
          fillCombinedFractionProfile<dt>(FractionV0, l_ind, false, fPtAxis->GetBinCenter(i), centmult, nptV0[l_ind]->GetBinContent(i) / dnsV0[l_ind], dnx * dnsV0[l_ind]);
          double profileWeight = dnx;
          if (cfgMethod.cfgUseMultiplicityFractionWeights) {
            profileWeight *= dnsV0[l_ind];
          }
          flowContainer->FillProfile(Form("%s_pt_%i", corrconfigsV0.at(l_ind).Head.c_str(), i), centmult, mpt * nptV0[l_ind]->GetBinContent(i) / dnsV0[l_ind], cfgMethod.cfgUsePtCorrWeights ? profileWeight : 1.0, rndm);
        }
      }
    }
  }

  template <DataType dt>
  void fillResonanceOutput(FractionSetup setup, const float& centmult, const double& rndm)
  {
    if (!cfgFill.cfgAnalyseK0Lambda) {
      return;
    }
    auto& flowContainer = (dt == Gen) ? fFCgen : fFC;
    const auto& flowPtContainer = (dt == Gen) ? *fFCptGen : *fFCpt;

    if (setup == FractionV02) {
      if (histosNpt[FractionV02][ChargedID]->Integral() <= 0) {
        return;
      }

      double dnK0SB1 = histosNpt[FractionV02][ChargedID]->Integral();
      double dnK0Sig = histosNpt[FractionV02][ChargedID]->Integral();
      double dnK0SB2 = histosNpt[FractionV02][ChargedID]->Integral();
      double dnLambdaSB1 = histosNpt[FractionV02][ChargedID]->Integral();
      double dnLambdaSig = histosNpt[FractionV02][ChargedID]->Integral();
      double dnLambdaSB2 = histosNpt[FractionV02][ChargedID]->Integral();

      if (cfgFill.cfgUsePIDTotal) {
        dnK0SB1 = histosResoNpt[FractionV02][K0Sideband1]->Integral();
        dnK0Sig = histosResoNpt[FractionV02][K0Signal]->Integral();
        dnK0SB2 = histosResoNpt[FractionV02][K0Sideband2]->Integral();
        dnLambdaSB1 = histosResoNpt[FractionV02][LambdaSideband1]->Integral();
        dnLambdaSig = histosResoNpt[FractionV02][LambdaSignal]->Integral();
        dnLambdaSB2 = histosResoNpt[FractionV02][LambdaSideband2]->Integral();
      }

      for (int i = 1; i <= fPtAxis->GetNbins(); ++i) {
        if constexpr (dt != Gen) {
          if (dnK0SB1 > 0) {
            fillFractionProfile<dt>(HIST("npt_v02_K0_sb1"), HIST("MCGen/npt_v02_K0_sb1"), fPtAxis->GetBinCenter(i), centmult, histosResoNpt[FractionV02][K0Sideband1]->GetBinContent(i) / dnK0SB1, cfgMethod.cfgUseMultiplicityFractionWeights ? dnK0SB1 : 1.);
          }
          if (dnK0SB2 > 0) {
            fillFractionProfile<dt>(HIST("npt_v02_K0_sb2"), HIST("MCGen/npt_v02_K0_sb2"), fPtAxis->GetBinCenter(i), centmult, histosResoNpt[FractionV02][K0Sideband2]->GetBinContent(i) / dnK0SB2, cfgMethod.cfgUseMultiplicityFractionWeights ? dnK0SB2 : 1.);
          }
          if (dnLambdaSB1 > 0) {
            fillFractionProfile<dt>(HIST("npt_v02_Lambda_sb1"), HIST("MCGen/npt_v02_Lambda_sb1"), fPtAxis->GetBinCenter(i), centmult, histosResoNpt[FractionV02][LambdaSideband1]->GetBinContent(i) / dnLambdaSB1, cfgMethod.cfgUseMultiplicityFractionWeights ? dnLambdaSB1 : 1.);
          }
          if (dnLambdaSB2 > 0) {
            fillFractionProfile<dt>(HIST("npt_v02_Lambda_sb2"), HIST("MCGen/npt_v02_Lambda_sb2"), fPtAxis->GetBinCenter(i), centmult, histosResoNpt[FractionV02][LambdaSideband2]->GetBinContent(i) / dnLambdaSB2, cfgMethod.cfgUseMultiplicityFractionWeights ? dnLambdaSB2 : 1.);
          }
        }
        if (dnK0Sig > 0) {
          fillFractionProfile<dt>(HIST("npt_v02_K0_sig"), HIST("MCGen/npt_v02_K0_sig"), fPtAxis->GetBinCenter(i), centmult, histosResoNpt[FractionV02][K0Signal]->GetBinContent(i) / dnK0Sig, cfgMethod.cfgUseMultiplicityFractionWeights ? dnK0Sig : 1.);
        }
        if (dnLambdaSig > 0) {
          fillFractionProfile<dt>(HIST("npt_v02_Lambda_sig"), HIST("MCGen/npt_v02_Lambda_sig"), fPtAxis->GetBinCenter(i), centmult, histosResoNpt[FractionV02][LambdaSignal]->GetBinContent(i) / dnLambdaSig, cfgMethod.cfgUseMultiplicityFractionWeights ? dnLambdaSig : 1.);
        }
      }

      std::array<double, ResonanceCount> dns = {dnK0SB1, dnK0Sig, dnK0SB2, dnLambdaSB1, dnLambdaSig, dnLambdaSB2};

      const size_t resonanceConfigEnd = std::min(static_cast<size_t>(SpeciesCount) + static_cast<size_t>(ResonanceCount), corrconfigsV02.size());
      for (size_t l_ind = SpeciesCount; l_ind < resonanceConfigEnd; ++l_ind) {
        const auto resonanceIndex = l_ind - SpeciesCount;
        if constexpr (dt == Gen) {
          if (resonanceIndex != K0Signal && resonanceIndex != LambdaSignal) {
            continue;
          }
        }
        for (int i = 1; i <= fPtAxis->GetNbins(); i++) {
          auto dnx = fGFW->Calculate(corrconfigsV02.at(l_ind), i - 1, kTRUE).real();
          if (dnx == 0) {
            continue;
          }
          auto val = fGFW->Calculate(corrconfigsV02.at(l_ind), i - 1, kFALSE).real() / dnx;
          if (std::abs(val) < 1 && dns[resonanceIndex] > 0) {
            fillCombinedFractionProfile<dt>(FractionV02, resonanceIndex, true, fPtAxis->GetBinCenter(i), centmult, histosResoNpt[FractionV02][resonanceIndex]->GetBinContent(i) / dns[resonanceIndex], dnx * dns[resonanceIndex]);
            if (cfgMethod.cfgUseMultiplicityFractionWeights) {
              dnx *= dns[resonanceIndex];
            }
            flowContainer->FillProfile(Form("%s_pt_%i", corrconfigsV02.at(l_ind).Head.c_str(), i), centmult, val * histosResoNpt[FractionV02][resonanceIndex]->GetBinContent(i) / dns[resonanceIndex], cfgMethod.cfgUseMultiplicityFlowWeights ? dnx : 1.0, rndm);
          }
        }
      }
    } else {
      if (histosNpt[FractionV0][ChargedID]->Integral() <= 0) {
        return;
      }

      double dnK0SB1 = histosNpt[FractionV0][ChargedID]->Integral();
      double dnK0Sig = histosNpt[FractionV0][ChargedID]->Integral();
      double dnK0SB2 = histosNpt[FractionV0][ChargedID]->Integral();
      double dnLambdaSB1 = histosNpt[FractionV0][ChargedID]->Integral();
      double dnLambdaSig = histosNpt[FractionV0][ChargedID]->Integral();
      double dnLambdaSB2 = histosNpt[FractionV0][ChargedID]->Integral();

      if (cfgFill.cfgUsePIDTotal) {
        dnK0SB1 = histosResoNpt[FractionV0][K0Sideband1]->Integral();
        dnK0Sig = histosResoNpt[FractionV0][K0Signal]->Integral();
        dnK0SB2 = histosResoNpt[FractionV0][K0Sideband2]->Integral();
        dnLambdaSB1 = histosResoNpt[FractionV0][LambdaSideband1]->Integral();
        dnLambdaSig = histosResoNpt[FractionV0][LambdaSignal]->Integral();
        dnLambdaSB2 = histosResoNpt[FractionV0][LambdaSideband2]->Integral();
      }

      for (int i = 1; i <= fPtAxis->GetNbins(); ++i) {
        if constexpr (dt != Gen) {
          if (dnK0SB1 > 0) {
            fillFractionProfile<dt>(HIST("npt_v0_K0_sb1"), HIST("MCGen/npt_v0_K0_sb1"), fPtAxis->GetBinCenter(i), centmult, histosResoNpt[FractionV0][K0Sideband1]->GetBinContent(i) / dnK0SB1, cfgMethod.cfgUseMultiplicityFractionWeights ? dnK0SB1 : 1.);
          }
          if (dnK0SB2 > 0) {
            fillFractionProfile<dt>(HIST("npt_v0_K0_sb2"), HIST("MCGen/npt_v0_K0_sb2"), fPtAxis->GetBinCenter(i), centmult, histosResoNpt[FractionV0][K0Sideband2]->GetBinContent(i) / dnK0SB2, cfgMethod.cfgUseMultiplicityFractionWeights ? dnK0SB2 : 1.);
          }
          if (dnLambdaSB1 > 0) {
            fillFractionProfile<dt>(HIST("npt_v0_Lambda_sb1"), HIST("MCGen/npt_v0_Lambda_sb1"), fPtAxis->GetBinCenter(i), centmult, histosResoNpt[FractionV0][LambdaSideband1]->GetBinContent(i) / dnLambdaSB1, cfgMethod.cfgUseMultiplicityFractionWeights ? dnLambdaSB1 : 1.);
          }
          if (dnLambdaSB2 > 0) {
            fillFractionProfile<dt>(HIST("npt_v0_Lambda_sb2"), HIST("MCGen/npt_v0_Lambda_sb2"), fPtAxis->GetBinCenter(i), centmult, histosResoNpt[FractionV0][LambdaSideband2]->GetBinContent(i) / dnLambdaSB2, cfgMethod.cfgUseMultiplicityFractionWeights ? dnLambdaSB2 : 1.);
          }
        }
        if (dnK0Sig > 0) {
          fillFractionProfile<dt>(HIST("npt_v0_K0_sig"), HIST("MCGen/npt_v0_K0_sig"), fPtAxis->GetBinCenter(i), centmult, histosResoNpt[FractionV0][K0Signal]->GetBinContent(i) / dnK0Sig, cfgMethod.cfgUseMultiplicityFractionWeights ? dnK0Sig : 1.);
        }
        if (dnLambdaSig > 0) {
          fillFractionProfile<dt>(HIST("npt_v0_Lambda_sig"), HIST("MCGen/npt_v0_Lambda_sig"), fPtAxis->GetBinCenter(i), centmult, histosResoNpt[FractionV0][LambdaSignal]->GetBinContent(i) / dnLambdaSig, cfgMethod.cfgUseMultiplicityFractionWeights ? dnLambdaSig : 1.);
        }
      }

      std::array<double, ResonanceCount> dns = {dnK0SB1, dnK0Sig, dnK0SB2, dnLambdaSB1, dnLambdaSig, dnLambdaSB2};

      if (flowPtContainer.corrDenSub[0][1] == 0. || flowPtContainer.corrDenSub[1][1] == 0.) {
        return;
      }

      double mpt = 0;
      double dnx = 0;
      if (cfgKinematics.cfgEtaPtPt->first * cfgKinematics.cfgEtaPtPt->second >= 0) {
        if (flowPtContainer.corrDen[1] == 0.) {
          return;
        }
        dnx = flowPtContainer.corrDen[1];
        mpt = flowPtContainer.corrNum[1] / dnx;
      } else {
        if (flowPtContainer.corrDenSub[0][1] == 0. || flowPtContainer.corrDenSub[1][1] == 0.) {
          return;
        }
        double mptSub1 = flowPtContainer.corrNumSub[0][1] / flowPtContainer.corrDenSub[0][1];
        double mptSub2 = flowPtContainer.corrNumSub[1][1] / flowPtContainer.corrDenSub[1][1];
        dnx = 0.5 * (flowPtContainer.corrDenSub[0][1] + flowPtContainer.corrDenSub[1][1]);
        mpt = 0.5 * (mptSub1 + mptSub2);
      }

      if (std::isnan(mpt)) {
        return;
      }

      const size_t resonanceConfigEnd = std::min(static_cast<size_t>(SpeciesCount) + static_cast<size_t>(ResonanceCount), corrconfigsV0.size());
      for (size_t l_ind = SpeciesCount; l_ind < resonanceConfigEnd; ++l_ind) {
        const auto resonanceIndex = l_ind - SpeciesCount;
        if constexpr (dt == Gen) {
          if (resonanceIndex != K0Signal && resonanceIndex != LambdaSignal) {
            continue;
          }
        }
        for (int i = 1; i <= fPtAxis->GetNbins(); i++) {
          if (dns[resonanceIndex] <= 0) {
            continue;
          }
          double profileWeight = dnx;
          if (cfgMethod.cfgUseMultiplicityFractionWeights) {
            profileWeight *= dns[resonanceIndex];
          }
          const double value = mpt * histosResoNpt[FractionV0][resonanceIndex]->GetBinContent(i) / dns[resonanceIndex];
          const double weight = cfgMethod.cfgUsePtCorrWeights ? profileWeight : 1.0;
          fillCombinedFractionProfile<dt>(FractionV0, resonanceIndex, true, fPtAxis->GetBinCenter(i), centmult, histosResoNpt[FractionV0][resonanceIndex]->GetBinContent(i) / dns[resonanceIndex], flowPtContainer.corrDen[1] * dns[resonanceIndex]);
          flowContainer->FillProfile(Form("%s_pt_%i", corrconfigsV0.at(l_ind).Head.c_str(), i), centmult, value, weight, rndm);
        }
      }
    }
  }

  template <DataType dt, typename TCollision, typename TTracks, typename TV0s>
  void processCollision(const TCollision& collision, const TTracks& tracks, const TV0s& v0s, const float& centrality, const int field, const int run)
  {
    const auto isInputTrack = [this](const auto& track) {
      if constexpr (requires { track.trackSel(); }) {
        return track.eta() > cfgKinematics.cfgEta->first && track.eta() < cfgKinematics.cfgEta->second && track.pt() > cfgKinematics.cfgPtMin && track.pt() < cfgKinematics.cfgPtmax;
      }
      return true;
    };
    size_t inputTrackCount = 0;
    for (const auto& track : tracks) {
      inputTrackCount += isInputTrack(track);
    }
    if (inputTrackCount < 1) {
      return;
    }
    if (dt != Gen && (centrality < gfwMemberCache.centbinning.front() || centrality > gfwMemberCache.centbinning.back())) {
      return;
    }
    if (dt != Gen) {
      registryQA.fill(HIST("eventQA/eventSel"), TrackCent);
      if (cfgFill.cfgFillRunByRunQA) {
        th1sList[run][EventSel]->Fill(TrackCent);
      }
    }
    float vtxz = collision.posZ();
    if (dt != Gen && cfgFill.cfgFillRunByRunQA) {
      th1sList[run][VtxZ]->Fill(vtxz);
      th1sList[run][Mult]->Fill(inputTrackCount);
      th1sList[run][Cent]->Fill(centrality);
    }
    fGFW->Clear();
    auto& flowPtContainer = (dt == Gen) ? fFCptGen : fFCpt;
    flowPtContainer->clearVector();

    float lRandom = fRndm->Rndm();
    // be cautious, this only works for Pb-Pb
    // esimate the Event plane and vn for this event
    DensityCorr densitycorrections;
    if (cfgEfficiency.cfgUseDensityDependentCorrection) {
      double psi2Est = 0, psi3Est = 0, psi4Est = 0;
      double v2 = 0, v3 = 0, v4 = 0;
      double q2x = 0, q2y = 0;
      double q3x = 0, q3y = 0;
      double q4x = 0, q4y = 0;
      for (const auto& track : tracks) {
        if (!isInputTrack(track)) {
          continue;
        }
        bool withinPtRef = (gfwMemberCache.ptreflow < track.pt()) && (track.pt() < gfwMemberCache.ptrefup); // within RF pT rang
        if (withinPtRef) {
          q2x += std::cos(2 * track.phi());
          q2y += std::sin(2 * track.phi());
          q3x += std::cos(3 * track.phi());
          q3y += std::sin(3 * track.phi());
          q4x += std::cos(4 * track.phi());
          q4y += std::sin(4 * track.phi());
        }
      }
      psi2Est = std::atan2(q2y, q2x) / 2.;
      psi3Est = std::atan2(q3y, q3x) / 3.;
      psi4Est = std::atan2(q4y, q4x) / 4.;
      v2 = funcV2->Eval(centrality);
      v3 = funcV3->Eval(centrality);
      v4 = funcV4->Eval(centrality);
      densitycorrections.psi2Est = psi2Est;
      densitycorrections.psi3Est = psi3Est;
      densitycorrections.psi4Est = psi4Est;
      densitycorrections.v2 = v2;
      densitycorrections.v3 = v3;
      densitycorrections.v4 = v4;
      densitycorrections.density = inputTrackCount;
    }
    // process tracks
    AcceptedTracks acceptedTracks;
    // Reset fraction histograms per event
    for (const auto& vec : histosNpt) {
      for (const auto& h : vec) {
        h->Reset("ICESM");
      }
    }
    for (const auto& track : tracks) {
      processTrack(track, vtxz, field, run, densitycorrections, centrality, acceptedTracks);
    }
    if (dt != Gen && cfgFill.cfgFillQA) {
      registryQA.fill(HIST("trackQA/after/Nch_corrected"), acceptedTracks.total);
      registryQA.fill(HIST("trackQA/after/Nch_uncorrected"), acceptedTracks.totaluncorr);
    }

    float multiplicity = 0.f;
    switch (cfgEventSelection.cfgUseNchCorrection) {
      case 0:
        multiplicity = inputTrackCount;
        break;
      case 1:
        multiplicity = acceptedTracks.total;
        break;
      case 2:
        multiplicity = acceptedTracks.totaluncorr;
        break;
      default:
        multiplicity = inputTrackCount;
        break;
    }

    if (cfgFill.cfgFillWeights) {
      return;
    }

    fillOutputContainers<dt>((cfgEventSelection.cfgUseNch) ? multiplicity : centrality, lRandom);

    if (cfgFill.cfgAnalyseK0Lambda) {
      // Reset fraction histograms per event
      for (const auto& vec : histosResoNpt) {
        for (const auto& h : vec) {
          h->Reset("ICESM");
        }
      }

      // Process V0s only for reconstructed-track workflows.
      if constexpr (dt != Gen) {
        for (const auto& v0 : v0s) {
          if constexpr (requires { v0.selectionMask(); v0.acceptanceMask(); v0.species(); v0.mass(); }) {
            processDerivedV0(v0, centrality);
          } else {
            processV0<Reco>(v0, tracks, collision, centrality);
          }
        }
      } else {
        for (const auto& particle : tracks) {
          processV0<Gen>(particle, tracks, collision, centrality);
        }
      }

      for (auto setup = 0; setup < FractionSetupCount; ++setup) {
        auto fractionSetup = static_cast<FractionSetup>(setup);
        fillResonanceOutput<dt>(fractionSetup, (cfgEventSelection.cfgUseNch) ? multiplicity : centrality, lRandom);
      }
    }
  }

  template <typename TV0>
  inline void processDerivedV0(const TV0& v0, const float& centrality)
  {
    const bool isK0 = v0.species() == aod::gfwv0candidate::K0Short;
    const bool isLambda = v0.species() == aod::gfwv0candidate::Lambda || v0.species() == aod::gfwv0candidate::AntiLambda;
    if ((!isK0 && !isLambda) || (isK0 && resoSwitchVals[UseParticle][K0] == 0) || (isLambda && resoSwitchVals[UseParticle][Lambda] == 0)) {
      return;
    }
    const uint32_t requiredSelection = isK0 ? cfgDerived.cfgK0SelectionMask.value : cfgDerived.cfgLambdaSelectionMask.value;
    if ((v0.selectionMask() & requiredSelection) != requiredSelection) {
      return;
    }

    double weff = 1.;
    if (cfgEfficiency.cfgUsePIDEfficiencies) {
      weff = getEfficiency(v0, centrality, isK0 ? EfficiencyK0 : EfficiencyLambda);
      if (weff < 0.) {
        return;
      }
    }

    if (isK0) {
      registryQA.fill(HIST("K0/hK0Count"), FillCandidate);
      if (cfgFill.cfgFillV0QA) {
        registryQA.fill(HIST("K0/hK0Mass_sparse"), v0.mass(), v0.pt(), centrality);
        registryQA.fill(HIST("K0/hK0Phi"), v0.phi());
      }
    } else {
      registryQA.fill(HIST("Lambda/hLambdaCount"), FillCandidate);
      if (cfgFill.cfgFillV0QA) {
        if (v0.species() == aod::gfwv0candidate::Lambda) {
          registryQA.fill(HIST("Lambda/hLambdaMass_sparse"), v0.mass(), v0.pt(), centrality);
          registryQA.fill(HIST("Lambda/hLambdaPhi"), v0.phi());
        } else {
          registryQA.fill(HIST("Lambda/hAntiLambdaMass_sparse"), v0.mass(), v0.pt(), centrality);
          registryQA.fill(HIST("Lambda/hAntiLambdaPhi"), v0.phi());
        }
      }
    }

    for (auto setup = 0; setup < FractionSetupCount; ++setup) {
      const auto fractionSetup = static_cast<FractionSetup>(setup);
      const uint8_t requiredAcceptance = (fractionSetup == FractionV02) ? aod::gfwv0candidate::kV02PT : aod::gfwv0candidate::kV0PT;
      if ((v0.acceptanceMask() & requiredAcceptance) == 0) {
        continue;
      }

      if (isK0) {
        registryQA.fill(HIST("K0/hK0Count"), (fractionSetup == FractionV02) ? FillV02DaughterTrackSelection : FillV0DaughterTrackSelection);
        if (v0.mass() > cfgPIDCuts.cfgK0SideBand1Min && v0.mass() < cfgPIDCuts.cfgK0SideBand1Max) {
          histosResoNpt[fractionSetup][K0Sideband1]->Fill(v0.pt(), cfgEventSelection.cfgUseNchCorrection ? weff : 1.);
        }
        if (v0.mass() > cfgPIDCuts.cfgK0SignalMin && v0.mass() < cfgPIDCuts.cfgK0SignalMax) {
          histosResoNpt[fractionSetup][K0Signal]->Fill(v0.pt(), cfgEventSelection.cfgUseNchCorrection ? weff : 1.);
        }
        if (v0.mass() > cfgPIDCuts.cfgK0SideBand2Min && v0.mass() < cfgPIDCuts.cfgK0SideBand2Max) {
          histosResoNpt[fractionSetup][K0Sideband2]->Fill(v0.pt(), cfgEventSelection.cfgUseNchCorrection ? weff : 1.);
        }
      } else {
        registryQA.fill(HIST("Lambda/hLambdaCount"), (fractionSetup == FractionV02) ? FillV02DaughterTrackSelection : FillV0DaughterTrackSelection);
        if (v0.mass() > cfgPIDCuts.cfgLambdaSideBand1Min && v0.mass() < cfgPIDCuts.cfgLambdaSideBand1Max) {
          histosResoNpt[fractionSetup][LambdaSideband1]->Fill(v0.pt(), cfgEventSelection.cfgUseNchCorrection ? weff : 1.);
        }
        if (v0.mass() > cfgPIDCuts.cfgLambdaSignalMin && v0.mass() < cfgPIDCuts.cfgLambdaSignalMax) {
          histosResoNpt[fractionSetup][LambdaSignal]->Fill(v0.pt(), cfgEventSelection.cfgUseNchCorrection ? weff : 1.);
        }
        if (v0.mass() > cfgPIDCuts.cfgLambdaSideBand2Min && v0.mass() < cfgPIDCuts.cfgLambdaSideBand2Max) {
          histosResoNpt[fractionSetup][LambdaSideband2]->Fill(v0.pt(), cfgEventSelection.cfgUseNchCorrection ? weff : 1.);
        }
      }
    }
  }

  template <typename TTrack>
  inline void processTrack(const TTrack& track, const float& vtxz, const int field, const int run, const DensityCorr& densitycorrections, const float& centrality, AcceptedTracks& acceptedTracks)
  {
    if constexpr (framework::has_type_v<aod::mctracklabel::McParticleId, typename TTrack::all_columns>) {
      if (track.mcParticleId() < 0 || !(track.has_mcParticle())) {
        return;
      }
      auto mcParticle = track.mcParticle();
      if (!mcParticle.isPhysicalPrimary()) {
        return;
      }
      if (cfgFill.cfgFillQA) {
        fillTrackQA<Reco, Before>(track, vtxz);
      }
      if (mcParticle.eta() < gfwMemberCache.etalow || mcParticle.eta() > gfwMemberCache.etaup || mcParticle.pt() < gfwMemberCache.ptlow || mcParticle.pt() > gfwMemberCache.ptup) {
        return;
      }
      if (!trackSelected(track, field)) {
        return;
      }
      double weffCh = getEfficiency(track, centrality, 0);
      if (track.eta() > cfgKinematics.cfgEtaNch->first && track.eta() < cfgKinematics.cfgEtaNch->second) {
        if (weffCh > 0) {
          acceptedTracks.total += (cfgEventSelection.cfgUseNchCorrection) ? weffCh : 1.0;
        }
        ++acceptedTracks.totaluncorr;
      }
      int pidIndex = 0;
      if (std::abs(mcParticle.pdgCode()) == kPiPlus) {
        pidIndex = PionID;
      }
      if (std::abs(mcParticle.pdgCode()) == kKPlus) {
        pidIndex = KaonID;
      }
      if (std::abs(mcParticle.pdgCode()) == kProton) {
        pidIndex = ProtonID;
      }
      double weff = getEfficiency(track, centrality, pidIndex);
      double nptWeightCh = (weffCh > 0) ? ((cfgEventSelection.cfgUseNchCorrection) ? weffCh : 1.0) : -1.0;
      double nptWeightPid = (weff > 0) ? ((cfgEventSelection.cfgUseNchCorrection) ? weff : 1.0) : -1.0;
      fillNptHistosForEta(track.eta(), track.pt(), pidIndex, nptWeightCh, nptWeightPid);
      if (cfgFill.cfgFillWeights) {
        fillWeights(mcParticle, vtxz, 0, run);
      } else {
        fillPtSums<Reco>(track, centrality, vtxz);
        fillGFW<Reco>(mcParticle, centrality, vtxz, pidIndex, densitycorrections);
      }
      if (cfgFill.cfgFillQA) {
        fillTrackQA<Reco, After>(track, vtxz);
        if (cfgFill.cfgFillRunByRunQA) {
          th1sList[run][Phi]->Fill(track.phi());
          th1sList[run][Eta]->Fill(track.eta());
        }
      }

    } else if constexpr (framework::has_type_v<aod::mcparticle::McCollisionId, typename TTrack::all_columns>) {
      if (!track.isPhysicalPrimary()) {
        return;
      }
      auto pdgParticle = pdgDB->GetParticle(track.pdgCode());
      if (!pdgParticle || pdgParticle->Charge() == 0.) {
        return;
      }
      if (cfgFill.cfgFillQA) {
        fillTrackQA<Gen, Before>(track, vtxz);
      }
      if (track.eta() < gfwMemberCache.etalow || track.eta() > gfwMemberCache.etaup || track.pt() < gfwMemberCache.ptlow || track.pt() > gfwMemberCache.ptup) {
        return;
      }

      int pidIndex = 0;
      if (std::abs(track.pdgCode()) == kPiPlus) {
        pidIndex = PionID;
      }
      if (std::abs(track.pdgCode()) == kKPlus) {
        pidIndex = KaonID;
      }
      if (std::abs(track.pdgCode()) == kProton) {
        pidIndex = ProtonID;
      }

      if (track.eta() > cfgKinematics.cfgEtaNch->first && track.eta() < cfgKinematics.cfgEtaNch->second) {
        ++acceptedTracks.total;
        ++acceptedTracks.totaluncorr;
      }
      fillNptHistosForEta(track.eta(), track.pt(), pidIndex, 1.0, 1.0);

      fillPtSums<Gen>(track, centrality, vtxz);
      fillGFW<Gen>(track, centrality, vtxz, pidIndex, densitycorrections);
      if (cfgFill.cfgFillQA) {
        fillTrackQA<Gen, After>(track, vtxz);
      }

    } else {
      if constexpr (requires { track.trackSel(); }) {
        if (track.eta() <= cfgKinematics.cfgEta->first || track.eta() >= cfgKinematics.cfgEta->second || track.pt() <= cfgKinematics.cfgPtMin || track.pt() >= cfgKinematics.cfgPtmax) {
          return;
        }
      }
      if (cfgFill.cfgFillQA) {
        fillTrackQA<Reco, Before>(track, vtxz);
      }

      if (!trackSelected(track, field)) {
        return;
      }

      double weffCh = getEfficiency(track, centrality, 0);
      if (track.eta() > cfgKinematics.cfgEtaNch->first && track.eta() < cfgKinematics.cfgEtaNch->second) {
        if (weffCh > 0) {
          acceptedTracks.total += (cfgEventSelection.cfgUseNchCorrection) ? weffCh : 1.0;
        }
        ++acceptedTracks.totaluncorr;
      }

      // int pidIndex = 0;
      // if (cfgFill.cfgUsePID) Need PID for v02
      int pidIndex = getNsigmaPID(track);

      double weff = getEfficiency(track, centrality, pidIndex);
      double nptWeightCh = (weffCh > 0) ? ((cfgEventSelection.cfgUseNchCorrection) ? weffCh : 1.0) : -1.0;
      double nptWeightPid = (weff > 0) ? ((cfgEventSelection.cfgUseNchCorrection) ? weff : 1.0) : -1.0;
      fillNptHistosForEta(track.eta(), track.pt(), pidIndex, nptWeightCh, nptWeightPid);
      if (cfgFill.cfgFillWeights) {
        fillWeights(track, vtxz, pidIndex, run);
      } else {
        fillPtSums<Reco>(track, centrality, vtxz);
        fillGFW<Reco>(track, centrality, vtxz, pidIndex, densitycorrections);
      }
      if (cfgFill.cfgFillQA) {
        fillTrackQA<Reco, After>(track, vtxz);
        if (cfgFill.cfgFillRunByRunQA) {
          th1sList[run][Phi]->Fill(track.phi());
          th1sList[run][Eta]->Fill(track.eta());
        }
      }
    }
  }

  template <DataType dt, typename TV0, typename TTracks, typename TCollision>
  inline void processV0(const TV0& v0, const TTracks& tracks, const TCollision& collision, const float& centrality)
  {
    if constexpr (dt == Reco) {
      using V0TrackTable = std::decay_t<TTracks>;
      auto postrack = v0.template posTrack_as<V0TrackTable>();
      auto negtrack = v0.template negTrack_as<V0TrackTable>();

      if (resoSwitchVals[UseParticle][K0] != 0) {
        double weff = 1;
        bool fillK0 = true;
        if (cfgEfficiency.cfgUsePIDEfficiencies) {
          weff = getEfficiency(v0, centrality, 4);
          if (weff < 0) {
            fillK0 = false;
          }
        }
        if (fillK0) {
          auto k0Selection = selectK0(collision, v0, tracks);
          if (k0Selection.selected) {
            for (auto setup = 0; setup < FractionSetupCount; ++setup) {
              auto fractionSetup = static_cast<FractionSetup>(setup);
              if (!selectionV0DaughterEta(postrack, fractionSetup) || !selectionV0DaughterEta(negtrack, fractionSetup)) {
                continue;
              }
              registryQA.fill(HIST("K0/hK0Count"), (fractionSetup == FractionV02) ? FillV02DaughterTrackSelection : FillV0DaughterTrackSelection);

              if (cfgFill.cfgFillV0QA && fractionSetup == FractionV02) {
                fillV0QA(k0Selection, v0, postrack, negtrack, centrality, weff);
              }

              if (v0.mK0Short() > cfgPIDCuts.cfgK0SideBand1Min && v0.mK0Short() < cfgPIDCuts.cfgK0SideBand1Max) {
                histosResoNpt[fractionSetup][K0Sideband1]->Fill(v0.pt(), (cfgEventSelection.cfgUseNchCorrection) ? weff : 1.0);
              }
              if (v0.mK0Short() > cfgPIDCuts.cfgK0SignalMin && v0.mK0Short() < cfgPIDCuts.cfgK0SignalMax) {
                histosResoNpt[fractionSetup][K0Signal]->Fill(v0.pt(), (cfgEventSelection.cfgUseNchCorrection) ? weff : 1.0);
              }
              if (v0.mK0Short() > cfgPIDCuts.cfgK0SideBand2Min && v0.mK0Short() < cfgPIDCuts.cfgK0SideBand2Max) {
                histosResoNpt[fractionSetup][K0Sideband2]->Fill(v0.pt(), (cfgEventSelection.cfgUseNchCorrection) ? weff : 1.0);
              }
            }
          }
        }
      }
      if (resoSwitchVals[UseParticle][Lambda] != 0) {
        double weff = 1.;
        bool fillLambda = true;
        if (cfgEfficiency.cfgUsePIDEfficiencies) {
          weff = getEfficiency(v0, centrality, 5);
          if (weff < 0) {
            fillLambda = false;
          }
        }
        if (fillLambda) {
          auto lambdaSelection = selectLambda(collision, v0, tracks);
          if (lambdaSelection.selected) {
            const double lambdaMass = lambdaSelection.isL ? v0.mLambda() : v0.mAntiLambda();
            if constexpr (requires { postrack.has_mcParticle(); }) {
              if (cfgFill.cfgRejectXiFeeddown) {
                const auto xi = findLambdaXiParent(postrack, negtrack, false);
                if (xi && (xi->pdgCode() > 0) == lambdaSelection.isL) {
                  return;
                }
              }
            }
            for (auto setup = 0; setup < FractionSetupCount; ++setup) {
              auto fractionSetup = static_cast<FractionSetup>(setup);
              if (!selectionLambdaDaughterEta(postrack, negtrack, lambdaSelection, fractionSetup)) {
                continue;
              }
              registryQA.fill(HIST("Lambda/hLambdaCount"), (fractionSetup == FractionV02) ? FillV02DaughterTrackSelection : FillV0DaughterTrackSelection);

              if (cfgFill.cfgFillV0QA && fractionSetup == FractionV02) {
                fillV0QA(lambdaSelection, v0, postrack, negtrack, centrality, weff);
              }
              if (lambdaMass > cfgPIDCuts.cfgLambdaSideBand1Min && lambdaMass < cfgPIDCuts.cfgLambdaSideBand1Max) {
                histosResoNpt[fractionSetup][LambdaSideband1]->Fill(v0.pt(), (cfgEventSelection.cfgUseNchCorrection) ? weff : 1.0);
              }
              if (lambdaMass > cfgPIDCuts.cfgLambdaSignalMin && lambdaMass < cfgPIDCuts.cfgLambdaSignalMax) {
                histosResoNpt[fractionSetup][LambdaSignal]->Fill(v0.pt(), (cfgEventSelection.cfgUseNchCorrection) ? weff : 1.0);
              }
              if (lambdaMass > cfgPIDCuts.cfgLambdaSideBand2Min && lambdaMass < cfgPIDCuts.cfgLambdaSideBand2Max) {
                histosResoNpt[fractionSetup][LambdaSideband2]->Fill(v0.pt(), (cfgEventSelection.cfgUseNchCorrection) ? weff : 1.0);
              }
            }
          }
        }
      }
    } else {
      if (!v0.isPhysicalPrimary()) {
        return;
      }
      if (!v0.has_daughters()) {
        return;
      }

      bool isK0 = (v0.pdgCode() == PDG_t::kK0Short);
      bool isLambda = (std::abs(v0.pdgCode()) == PDG_t::kLambda0);

      if (!isK0 && !isLambda) {
        return;
      }

      // To match reconstructed - check that daughters are within v02/v0 eta acceptance
      bool isWithinV0Acceptance = true;
      bool isWithinV02Acceptance = true;
      for (const auto& d : v0.template daughters_as<aod::McParticles>()) {

        if (d.eta() < cfgKinematics.cfgEtaNptV02->first || d.eta() > cfgKinematics.cfgEtaNptV02->second) {
          isWithinV02Acceptance = false;
        }
        if (d.eta() < cfgKinematics.cfgEtaNptV0->first || d.eta() > cfgKinematics.cfgEtaNptV0->second) {
          isWithinV0Acceptance = false;
        }
      }

      if (isK0) {
        if (isWithinV02Acceptance) {
          histosResoNpt[FractionV02][K0Signal]->Fill(v0.pt(), 1.0);
        }
        if (isWithinV0Acceptance) {
          histosResoNpt[FractionV0][K0Signal]->Fill(v0.pt(), 1.0);
        }
      }
      if (isLambda) {
        if (isWithinV02Acceptance) {
          histosResoNpt[FractionV02][LambdaSignal]->Fill(v0.pt(), 1.0);
        }
        if (isWithinV0Acceptance) {
          histosResoNpt[FractionV0][LambdaSignal]->Fill(v0.pt(), 1.0);
        }
      }
    }
  }

  std::pair<float, float> getFractionEtaRange(FractionSetup setup)
  {
    return (setup == FractionV02) ? std::make_pair(cfgKinematics.cfgEtaNptV02->first, cfgKinematics.cfgEtaNptV02->second) : std::make_pair(cfgKinematics.cfgEtaNptV0->first, cfgKinematics.cfgEtaNptV0->second);
  }

  struct V0Selection {
    bool selected = false;
    bool isK0 = false;
    bool isL = false;
    bool isAL = false;
  };

  // V0 daughter track selection has no DCA cuts
  template <typename TTrack>
  bool selectionV0Daughter(const TTrack& track, int pid)
  {
    // Only accept daughters consistent with the expected identities of K0 or Lambda decay.
    if (cfgPIDCuts.cfgDaughterPIDRejection) {
      if (cfgPIDCuts.cfgUseOnlyTPC) {
        if (pid == Pions) {
          return std::abs(track.tpcNSigmaPi()) <= cfgPIDCuts.cfgTPCNsigmaCut;
        }
        if (pid == Protons) {
          return std::abs(track.tpcNSigmaPr()) <= cfgPIDCuts.cfgTPCNsigmaCut;
        }
        return false;
      }
      int partIndex = cfgPIDCuts.cfgUseAsymmetricPID ? getNsigmaPIDAssymmetric(track) : getNsigmaPID(track);
      int pidIndex = partIndex - 1; // 0 = pion, 1 = kaon, 2 = proton
      if (pid != Pions && pid != Protons) {
        return false;
      }
      if (pidIndex != pid) {
        return false;
      }
    }
    return ((track.tpcNClsCrossedRows() >= cfgTrackCuts.cfgNTPCXrowsDaughters) && (track.tpcNClsFound() >= cfgTrackCuts.cfgNTPCClsDaughters) && (track.itsNCls() >= cfgTrackCuts.cfgMinNITSClsDaughters));
  }

  template <typename TTrack>
  bool selectionV0DaughterEta(const TTrack& track, FractionSetup setup)
  {
    const auto [etaMin, etaMax] = getFractionEtaRange(setup);
    if (track.eta() < etaMin || track.eta() > etaMax) {
      return false;
    }
    if (cfgFill.cfgFillV0QA) {
      if (setup == FractionV02) {
        registryQA.fill(HIST("trackQA/after/etaV02"), track.eta());
      }
      if (setup == FractionV0) {
        registryQA.fill(HIST("trackQA/after/etaV0"), track.eta());
      }
    }
    return true;
  }

  template <typename TTrack>
  bool selectionLambdaDaughterEta(const TTrack& postrack, const TTrack& negtrack, const V0Selection& lambdaSelection, FractionSetup setup)
  {
    if (lambdaSelection.isL && (!selectionV0DaughterEta(postrack, setup) || !selectionV0DaughterEta(negtrack, setup))) {
      return false;
    }
    if (lambdaSelection.isAL && (!selectionV0DaughterEta(postrack, setup) || !selectionV0DaughterEta(negtrack, setup))) {
      return false;
    }
    return true;
  }

  template <typename TCollision, typename TV0, typename TTracks>
  V0Selection selectK0(const TCollision& collision, const TV0& v0, const TTracks&)
  {
    using V0TrackTable = std::decay_t<TTracks>;

    V0Selection selection;

    double massK0s = v0.mK0Short();

    auto postrack = v0.template posTrack_as<V0TrackTable>();
    auto negtrack = v0.template negTrack_as<V0TrackTable>();

    registryQA.fill(HIST("K0/hK0Count"), FillCandidate);
    if (postrack.pt() < resoCutVals[PosTrackPt][K0] || negtrack.pt() < resoCutVals[NegTrackPt][K0]) {
      return selection;
    }
    registryQA.fill(HIST("K0/hK0Count"), FillDaughterPt);
    if (massK0s < resoCutVals[MassMin][K0] || massK0s > resoCutVals[MassMax][K0]) {
      return selection;
    }
    registryQA.fill(HIST("K0/hK0Count"), FillMassCut);
    // Rapidity correction
    if (std::abs(v0.yK0Short()) > resoCutVals[Rapidity][K0]) {
      return selection;
    }
    registryQA.fill(HIST("K0/hK0Count"), FillRapidityCut);
    // DCA cuts for K0short
    if (std::abs(v0.dcapostopv()) < resoCutVals[DCAPosToPVMin][K0] || std::abs(v0.dcanegtopv()) < resoCutVals[DCANegToPVMin][K0]) {
      return selection;
    }
    registryQA.fill(HIST("K0/hK0Count"), FillDCAtoPV);
    if (resoSwitchVals[UseDCAxDaughters][K0] != 0 && std::abs(v0.dcaV0daughters()) > resoCutVals[DCAxDaughters][K0]) {
      return selection;
    }
    registryQA.fill(HIST("K0/hK0Count"), FillDCAxDaughters);
    // v0 radius cuts
    if (resoSwitchVals[UseV0Radius][K0] != 0 && (v0.v0radius() < resoCutVals[RadiusMin][K0] || v0.v0radius() > resoCutVals[RadiusMax][K0])) {
      return selection;
    }
    registryQA.fill(HIST("K0/hK0Count"), FillV0Radius);
    // cosine pointing angle cuts
    if (v0.v0cosPA() < resoCutVals[CosPA][K0]) {
      return selection;
    }
    registryQA.fill(HIST("K0/hK0Count"), FillCosPA);
    // Proper lifetime
    if (resoSwitchVals[UseProperLifetime][K0] != 0 && v0.distovertotmom(collision.posX(), collision.posY(), collision.posZ()) * massK0Short > resoCutVals[LifeTime][K0]) {
      return selection;
    }
    registryQA.fill(HIST("K0/hK0Count"), FillProperLifetime);
    // ArmenterosPodolanskiCut
    if (resoSwitchVals[UseArmPodCut][K0] != 0 && (v0.qtarm() / std::abs(v0.alpha())) < resoCutVals[ArmPodMin][K0]) {
      return selection;
    }
    registryQA.fill(HIST("K0/hK0Count"), FillArmPodCut);
    registryQA.fill(HIST("K0/hK0Count"), FillCompetingMass);
    if (!selectionV0Daughter(postrack, Pions) || !selectionV0Daughter(negtrack, Pions)) {
      return selection;
    }
    registryQA.fill(HIST("K0/hK0Count"), FillDaughterTrackSelected);
    selection.selected = true;
    selection.isK0 = true;
    if (cfgFill.cfgFillV0QA) {
      registryQA.fill(HIST("K0/hK0AP"), v0.alpha(), v0.qtarm());
    }
    return selection;
  }

  template <typename TCollision, typename TV0, typename TTracks>
  V0Selection selectLambda(const TCollision& collision, const TV0& v0, const TTracks&, bool fillSelectionQA = true)
  {
    using V0TrackTable = std::decay_t<TTracks>;
    V0Selection selection;

    double mlambda = v0.mLambda();
    double mantilambda = v0.mAntiLambda();

    // separate the positive and negative V0 daughters
    auto postrack = v0.template posTrack_as<V0TrackTable>();
    auto negtrack = v0.template negTrack_as<V0TrackTable>();

    if (fillSelectionQA) {
      registryQA.fill(HIST("Lambda/hLambdaCount"), FillCandidate);
    }
    if (postrack.pt() < resoCutVals[PosTrackPt][Lambda] || negtrack.pt() < resoCutVals[NegTrackPt][Lambda]) {
      return selection;
    }

    if (fillSelectionQA) {
      registryQA.fill(HIST("Lambda/hLambdaCount"), FillDaughterPt);
    }
    if (mlambda > resoCutVals[MassMin][Lambda] && mlambda < resoCutVals[MassMax][Lambda]) {
      selection.isL = true;
    }
    if (mantilambda > resoCutVals[MassMin][Lambda] && mantilambda < resoCutVals[MassMax][Lambda]) {
      selection.isAL = true;
    }

    if (!selection.isL && !selection.isAL) {
      return selection;
    }
    if (fillSelectionQA) {
      registryQA.fill(HIST("Lambda/hLambdaCount"), FillMassCut);
    }

    // Rapidity correction
    if (std::abs(v0.yLambda()) > resoCutVals[Rapidity][Lambda]) {
      return selection;
    }
    if (fillSelectionQA) {
      registryQA.fill(HIST("Lambda/hLambdaCount"), FillRapidityCut);
    }
    // DCA cuts for lambda and antilambda
    if (selection.isL) {
      if (std::abs(v0.dcapostopv()) < resoCutVals[DCAPosToPVMin][Lambda] || std::abs(v0.dcanegtopv()) < resoCutVals[DCANegToPVMin][Lambda]) {
        return selection;
      }
    }
    if (selection.isAL) {
      if (std::abs(v0.dcapostopv()) < resoCutVals[DCANegToPVMin][Lambda] || std::abs(v0.dcanegtopv()) < resoCutVals[DCAPosToPVMin][Lambda]) {
        return selection;
      }
    }
    if (fillSelectionQA) {
      registryQA.fill(HIST("Lambda/hLambdaCount"), FillDCAtoPV);
    }
    if (resoSwitchVals[UseDCAxDaughters][Lambda] != 0 && std::abs(v0.dcaV0daughters()) > resoCutVals[DCAxDaughters][Lambda]) {
      return selection;
    }
    if (fillSelectionQA) {
      registryQA.fill(HIST("Lambda/hLambdaCount"), FillDCAxDaughters);
    }
    // v0 radius cuts
    if (resoSwitchVals[UseV0Radius][Lambda] != 0 && (v0.v0radius() < resoCutVals[RadiusMin][Lambda] || v0.v0radius() > resoCutVals[RadiusMax][Lambda])) {
      return selection;
    }
    if (fillSelectionQA) {
      registryQA.fill(HIST("Lambda/hLambdaCount"), FillV0Radius);
    }
    // cosine pointing angle cuts
    if (v0.v0cosPA() < resoCutVals[CosPA][Lambda]) {
      return selection;
    }
    if (fillSelectionQA) {
      registryQA.fill(HIST("Lambda/hLambdaCount"), FillCosPA);
    }
    // Proper lifetime
    if (resoSwitchVals[UseProperLifetime][Lambda] != 0 && v0.distovertotmom(collision.posX(), collision.posY(), collision.posZ()) * massLambda > resoCutVals[LifeTime][Lambda]) {
      return selection;
    }
    if (fillSelectionQA) {
      registryQA.fill(HIST("Lambda/hLambdaCount"), FillProperLifetime);
    }
    // ArmenterosPodolanskiCut
    if (resoSwitchVals[UseArmPodCut][Lambda] != 0 && (v0.qtarm() / std::abs(v0.alpha())) < resoCutVals[ArmPodMin][Lambda]) {
      return selection;
    }
    if (fillSelectionQA) {
      registryQA.fill(HIST("Lambda/hLambdaCount"), FillArmPodCut);
    }
    if (resoSwitchVals[UseCompetingMassRejection][Lambda] != 0) {
      if (std::abs(v0.mK0Short() - o2::constants::physics::MassK0Short) < resoCutVals[MassRejection][Lambda]) {
        return selection;
      }
    }
    if (fillSelectionQA) {
      registryQA.fill(HIST("Lambda/hLambdaCount"), FillCompetingMass);
    }
    if (selection.isL) {
      if (!selectionV0Daughter(postrack, Protons) || !selectionV0Daughter(negtrack, Pions)) {
        return selection;
      }
      if (fillSelectionQA && cfgFill.cfgFillV0QA) {
        registryQA.fill(HIST("Lambda/hLambdaAP"), v0.alpha(), v0.qtarm());
      }
    }
    if (selection.isAL) {
      if (!selectionV0Daughter(postrack, Pions) || !selectionV0Daughter(negtrack, Protons)) {
        return selection;
      }
      if (fillSelectionQA && cfgFill.cfgFillV0QA) {
        registryQA.fill(HIST("Lambda/hAntiLambdaAP"), v0.alpha(), v0.qtarm());
      }
    }
    if (fillSelectionQA) {
      registryQA.fill(HIST("Lambda/hLambdaCount"), FillDaughterTrackSelected);
    }
    selection.selected = true;

    return selection;
  }

  template <DataType dt, typename TTrack>
  inline void fillPtSums(const TTrack& track, const float& centrality, const double& vtxz)
  {
    auto& flowPtContainer = (dt == Gen) ? fFCptGen : fFCpt;
    double wacc = (dt == Gen) ? 1. : getAcceptance(track, vtxz, 0);
    double weff = (dt == Gen) ? 1. : getEfficiency(track, centrality);
    if (weff < 0) {
      return;
    }

    // Fill the nominal sums
    if (track.eta() > cfgKinematics.cfgEtaPtPt->first && track.eta() < cfgKinematics.cfgEtaPtPt->second) {
      flowPtContainer->fill(weff, track.pt());
    }

    // Fill the subevent sums
    std::size_t index = 0;
    for (const auto& [etamin, etamax] : gfwMemberCache.etagapsPtPt) {
      if (etamin < track.eta() && track.eta() < etamax) {
        flowPtContainer->fillSub(weff, track.pt(), index);
      }
      ++index;
    }
    if (!cfgMethod.cfgUseGapMethod) {
      std::complex<double> q2p = {weff * wacc * std::cos(2 * track.phi()), weff * wacc * std::sin(2 * track.phi())};
      std::complex<double> q2n = {weff * wacc * std::cos(-2 * track.phi()), weff * wacc * std::sin(-2 * track.phi())};
      flowPtContainer->fillArray(q2p, q2n, weff * track.pt(), weff);
      flowPtContainer->fillArray(weff * wacc, weff * wacc, weff, weff);
    }
  }

  template <DataType dt, typename TTrack>
  inline void fillGFW(const TTrack& track, const float& centrality, const double& vtxz, int pid_index, const DensityCorr& densitycorrections)
  {
    if (cfgFill.cfgUsePID) { // Analysing POI flow with id'ed particles
      std::array<double, SpeciesCount> ptmins = {gfwMemberCache.ptpoilow, gfwMemberCache.ptpoilow, 0.3, 0.5};
      std::array<double, SpeciesCount> ptmaxs = {gfwMemberCache.ptpoiup, gfwMemberCache.ptpoiup, 6.0, 6.0};
      bool withinPtRef = (track.pt() > gfwMemberCache.ptreflow && track.pt() < gfwMemberCache.ptrefup);
      bool withinPtPOI = (track.pt() > ptmins[pid_index] && track.pt() < ptmaxs[pid_index]);
      bool withinPtNch = (track.pt() > ptmins[0] && track.pt() < ptmaxs[0]);
      if (!withinPtPOI && !withinPtRef) {
        return;
      }

      double waccRef = (dt == Gen) ? 1. : getAcceptance(track, vtxz, 0);
      double waccPOI = (dt == Gen) ? 1. : withinPtPOI ? getAcceptance(track, vtxz, pid_index + 1)
                                                      : getAcceptance(track, vtxz, 0); //
      if (withinPtRef && withinPtPOI && pid_index) {
        waccRef = waccPOI; // if particle is both (then it's overlap), override ref with POI
      }
      if (withinPtRef) {
        fGFW->Fill(track.eta(), fPtAxis->FindBin(track.pt()) - 1, track.phi(), waccRef, 1);
      }
      if (withinPtPOI && pid_index) {
        fGFW->Fill(track.eta(), fPtAxis->FindBin(track.pt()) - 1, track.phi(), waccPOI, static_cast<int>(1u << static_cast<unsigned int>(pid_index + 1)));
      }
      if (withinPtNch) {
        fGFW->Fill(track.eta(), fPtAxis->FindBin(track.pt()) - 1, track.phi(), waccPOI, 2);
      }
      if (withinPtPOI && withinPtRef && pid_index) {
        fGFW->Fill(track.eta(), fPtAxis->FindBin(track.pt()) - 1, track.phi(), waccPOI, static_cast<int>(1u << static_cast<unsigned int>(pid_index + 5)));
      }
      if (withinPtNch && withinPtRef) {
        fGFW->Fill(track.eta(), fPtAxis->FindBin(track.pt()) - 1, track.phi(), waccPOI, 32);
      }
    } else { // Analysing only integrated flow
      bool withinPtRef = (track.pt() > gfwMemberCache.ptreflow && track.pt() < gfwMemberCache.ptrefup);
      bool withinPtPOI = (track.pt() > gfwMemberCache.ptpoilow && track.pt() < gfwMemberCache.ptpoiup);
      if (!withinPtPOI && !withinPtRef) {
        return;
      }
      double weff = (dt == Gen) ? 1. : getEfficiency(track, centrality, 0);
      if (weff < 0) {
        return;
      }
      if (cfgEfficiency.cfgUseDensityDependentCorrection && withinPtRef && dt != Gen) {
        double fphi = densitycorrections.v2 * std::cos(2 * (track.phi() - densitycorrections.psi2Est)) + densitycorrections.v3 * std::cos(3 * (track.phi() - densitycorrections.psi3Est)) + densitycorrections.v4 * std::cos(4 * (track.phi() - densitycorrections.psi4Est));
        fphi = (1 + 2 * fphi);
        int pTBinForEff = hFindPtBin->FindBin(track.pt());
        if (pTBinForEff >= 1 && pTBinForEff <= hFindPtBin->GetNbinsX()) {
          float wEPeff = funcEff[pTBinForEff - 1]->Eval(fphi * densitycorrections.density);
          if (wEPeff > 0.) {
            wEPeff = 1. / wEPeff;
            weff *= wEPeff;
          }
        }
      }
      double wacc = (dt == Gen) ? 1. : getAcceptance(track, vtxz, 0);
      if (withinPtRef) {
        fGFW->Fill(track.eta(), fPtAxis->FindBin(track.pt()) - 1, track.phi(), weff * wacc, 1);
      }
      if (withinPtPOI) {
        fGFW->Fill(track.eta(), fPtAxis->FindBin(track.pt()) - 1, track.phi(), weff * wacc, 2);
      }
      if (withinPtRef && withinPtPOI) {
        fGFW->Fill(track.eta(), fPtAxis->FindBin(track.pt()) - 1, track.phi(), weff * wacc, 4);
      }
    }
  }

  template <DataType dt, QAFillTime ft, typename TTrack>
  inline void fillTrackQA(const TTrack& track, const float vtxz)
  {
    if constexpr (dt == Gen) {
      registryQA.fill(HIST("MCGen/") + HIST(FillTimeName[ft]) + HIST("phi_eta_vtxZ_gen"), track.phi(), track.eta(), vtxz);
      registryQA.fill(HIST("MCGen/") + HIST(FillTimeName[ft]) + HIST("pt_gen"), track.pt());
    } else {
      double wacc = getAcceptance(track, vtxz, 0);
      registryQA.fill(HIST("trackQA/") + HIST(FillTimeName[ft]) + HIST("phi_eta_vtxZ"), track.phi(), track.eta(), vtxz, (ft == After) ? wacc : 1.0);
      if constexpr (requires { track.dcaXY(); track.dcaZ(); track.tpcChi2NCl(); track.itsChi2NCl(); track.tpcNClsFound(); track.itsNCls(); track.tpcNClsCrossedRows(); }) {
        registryQA.fill(HIST("trackQA/") + HIST(FillTimeName[ft]) + HIST("pt_dcaXY_dcaZ"), track.pt(), track.dcaXY(), track.dcaZ());
        registryQA.fill(HIST("trackQA/") + HIST(FillTimeName[ft]) + HIST("chi2prTPCcls"), track.tpcChi2NCl());
        registryQA.fill(HIST("trackQA/") + HIST(FillTimeName[ft]) + HIST("chi2prITScls"), track.itsChi2NCl());
        registryQA.fill(HIST("trackQA/") + HIST(FillTimeName[ft]) + HIST("nTPCClusters"), track.tpcNClsFound());
        registryQA.fill(HIST("trackQA/") + HIST(FillTimeName[ft]) + HIST("nITSClusters"), track.itsNCls());
        registryQA.fill(HIST("trackQA/") + HIST(FillTimeName[ft]) + HIST("nTPCCrossedRows"), track.tpcNClsCrossedRows());
      }

      if (ft == After) {
        registryQA.fill(HIST("trackQA/") + HIST(FillTimeName[ft]) + HIST("pt_ref"), track.pt());
        registryQA.fill(HIST("trackQA/") + HIST(FillTimeName[ft]) + HIST("pt_poi"), track.pt());

        if (track.eta() > cfgKinematics.cfgEtaNch->first && track.eta() < cfgKinematics.cfgEtaNch->second) {
          registryQA.fill(HIST("trackQA/after/etaNch"), track.eta());
        }
        if (track.eta() > cfgKinematics.cfgEtaPtPt->first && track.eta() < cfgKinematics.cfgEtaPtPt->second && cfgFill.cfgFillQA) {
          registryQA.fill(HIST("trackQA/after/etaPtPt"), track.eta());
        }
      }
    }
  }

  template <typename TV0, typename TTrack>
  inline void fillV0QA(const V0Selection& selection, TV0 const& v0, const TTrack& postrack, const TTrack& negtrack, const float& centrality, const float& weff)
  {
    if (selection.isK0) {
      registryQA.fill(HIST("K0/hK0Mass_sparse"), v0.mK0Short(), v0.pt(), centrality);
      registryQA.fill(HIST("K0/hK0Phi"), v0.phi());
      registryQA.fill(HIST("K0/hK0EtaY"), v0.eta(), v0.yK0Short());
      registryQA.fill(HIST("K0/PiPlusTPC_K0"), postrack.pt(), postrack.tpcNSigmaKa());
      registryQA.fill(HIST("K0/PiPlusTOF_K0"), postrack.pt(), postrack.tofNSigmaKa());
      registryQA.fill(HIST("K0/PiMinusTPC_K0"), negtrack.pt(), negtrack.tpcNSigmaKa());
      registryQA.fill(HIST("K0/PiMinusTOF_K0"), negtrack.pt(), negtrack.tofNSigmaKa());

      registryQA.fill(HIST("K0/hK0s"), 0.5, 1);
      if (cfgEfficiency.cfgUsePIDEfficiencies) {
        registryQA.fill(HIST("K0/hK0s_corrected"), 0.5, weff);
      }
    }
    if (selection.isL) {
      registryQA.fill(HIST("Lambda/hLambdaMass_sparse"), v0.mLambda(), v0.pt(), centrality);
      registryQA.fill(HIST("Lambda/hLambdaPhi"), v0.phi());
      registryQA.fill(HIST("Lambda/hLambdaEtaY"), v0.eta(), v0.yLambda());
      registryQA.fill(HIST("Lambda/PrPlusTPC_L"), postrack.pt(), postrack.tpcNSigmaKa());
      registryQA.fill(HIST("Lambda/PrPlusTOF_L"), postrack.pt(), postrack.tofNSigmaKa());
      registryQA.fill(HIST("Lambda/PiMinusTPC_L"), negtrack.pt(), negtrack.tpcNSigmaKa());
      registryQA.fill(HIST("Lambda/PiMinusTOF_L"), negtrack.pt(), negtrack.tofNSigmaKa());
    }
    if (selection.isAL) {
      registryQA.fill(HIST("Lambda/hAntiLambdaMass_sparse"), v0.mAntiLambda(), v0.pt(), centrality);
      registryQA.fill(HIST("Lambda/hAntiLambdaPhi"), v0.phi());
      registryQA.fill(HIST("Lambda/hAntiLambdaEtaY"), v0.eta(), v0.yLambda());
      registryQA.fill(HIST("Lambda/PiPlusTPC_AL"), postrack.pt(), postrack.tpcNSigmaKa());
      registryQA.fill(HIST("Lambda/PiPlusTOF_AL"), postrack.pt(), postrack.tofNSigmaKa());
      registryQA.fill(HIST("Lambda/PrMinusTPC_AL"), negtrack.pt(), negtrack.tpcNSigmaKa());
      registryQA.fill(HIST("Lambda/PrMinusTOF_AL"), negtrack.pt(), negtrack.tofNSigmaKa());
    }
    if (selection.isL || selection.isAL) {
      registryQA.fill(HIST("Lambda/hLambdas"), 0.5, 1);
      if (cfgEfficiency.cfgUsePIDEfficiencies) {
        registryQA.fill(HIST("Lambda/hLambdas_corrected"), 0.5, weff);
      }
    }
  }

  template <typename TCollision>
  float getCentrality(const TCollision& collision)
  {
    switch (cfgCentEstimator) {
      case CentFT0C:
        return collision.centFT0C();
      case CentFT0CVariant1:
        return collision.centFT0CVariant1();
      case CentFT0M:
        return collision.centFT0M();
      case CentFV0A:
        return collision.centFV0A();
      case CentNTPV:
        return collision.centNTPV();
      case CentNGlobal:
        return collision.centNGlobal();
      case CentMFT:
        return collision.centMFT();
      default:
        return collision.centFT0C();
    }
  }

  template <QAFillTime ft, typename TCollision, typename TTracks>
  inline void fillEventQA(const TCollision& collision, const TTracks& tracks)
  {
    registryQA.fill(HIST("eventQA/") + HIST(FillTimeName[ft]) + HIST("globalTracks_centT0C"), collision.centFT0C(), tracks.size());
    registryQA.fill(HIST("eventQA/") + HIST(FillTimeName[ft]) + HIST("PVTracks_centT0C"), collision.centFT0C(), collision.multNTracksPV());
    registryQA.fill(HIST("eventQA/") + HIST(FillTimeName[ft]) + HIST("globalTracks_PVTracks"), collision.multNTracksPV(), tracks.size());
    registryQA.fill(HIST("eventQA/") + HIST(FillTimeName[ft]) + HIST("globalTracks_multT0A"), collision.multFT0A(), tracks.size());
    registryQA.fill(HIST("eventQA/") + HIST(FillTimeName[ft]) + HIST("globalTracks_multV0A"), collision.multFV0A(), tracks.size());
    registryQA.fill(HIST("eventQA/") + HIST(FillTimeName[ft]) + HIST("multV0A_multT0A"), collision.multFT0A(), collision.multFV0A());
    registryQA.fill(HIST("eventQA/") + HIST(FillTimeName[ft]) + HIST("multT0C_centT0C"), collision.centFT0C(), collision.multFT0C());
  }

  o2::framework::expressions::Filter collisionFilter = nabs(aod::collision::posZ) < cfgVtxZ;
  o2::framework::expressions::Filter trackFilter = (aod::track::eta > cfgKinematics.cfgEta->first) && (aod::track::eta < cfgKinematics.cfgEta->second) && (aod::track::pt > cfgKinematics.cfgPtMin) && (aod::track::pt < cfgKinematics.cfgPtmax) && (requireGlobalTrackInFilter() || (aod::track::isGlobalTrackSDD == static_cast<uint8_t>(true))) && (aod::track::itsChi2NCl < cfgTrackCuts.cfgChi2PrITSCls) && (aod::track::tpcChi2NCl < cfgTrackCuts.cfgChi2PrTPCCls) && nabs(aod::track::dcaZ) < cfgTrackCuts.cfgDCAz;

  using GFWCollisions = soa::Filtered<soa::Join<aod::Collisions, aod::EvSels, aod::Mults, aod::CentFT0Cs, aod::CentFT0CVariant1s, aod::CentFT0Ms, aod::CentFV0As, aod::CentNTPVs, aod::CentNGlobals, aod::CentMFTs>>;
  using GFWMCCollisions = soa::Join<aod::Collisions, aod::EvSels, aod::Mults, aod::CentFT0Cs, aod::CentFT0CVariant1s, aod::CentFT0Ms, aod::CentFV0As, aod::CentNTPVs, aod::CentNGlobals, aod::CentMFTs, aod::McCollisionLabels>;
  // using GFWTracks = soa::Filtered<soa::Join<aod::Tracks, aod::TracksExtra, aod::TrackSelection, aod::TracksDCA, aod::pidTOFPi, aod::pidTPCPi, aod::pidTOFKa, aod::pidTPCKa, aod::pidTOFPr, aod::pidTPCPr>>;
  using GFWTracks = soa::Filtered<soa::Join<aod::Tracks, aod::TracksExtra, aod::TrackSelection, aod::TracksDCA, aod::pidTPCFullPi, aod::pidTPCFullKa, aod::pidTPCFullPr, aod::pidTOFbeta, aod::pidTOFFullPi, aod::pidTOFFullKa, aod::pidTOFFullPr>>;
  using GFWMCTracks = soa::Filtered<soa::Join<aod::Tracks, aod::TracksExtra, aod::TrackSelection, aod::TracksDCA, aod::pidTPCFullPi, aod::pidTPCFullKa, aod::pidTPCFullPr, aod::pidTOFbeta, aod::pidTOFFullPi, aod::pidTOFFullKa, aod::pidTOFFullPr, aod::McTrackLabels>>;

  SliceCache cache;
  Preslice<GFWMCTracks> mcTracksPerCollision = aod::track::collisionId;
  Preslice<aod::V0Datas> mcV0sPerCollision = aod::v0data::collisionId;
  Partition<GFWTracks> posTracks = aod::track::signed1Pt > 0.0f;
  Partition<GFWTracks> negTracks = aod::track::signed1Pt < 0.0f;

  double massKaPlus = o2::constants::physics::MassKPlus;
  double massLambda = o2::constants::physics::MassLambda;
  double massK0Short = o2::constants::physics::MassK0Short;

  uint16_t getDerivedEventSelectionMask()
  {
    uint16_t mask = aod::gfwcollision::kGoodVertex;
    if (cfgEventCutFlags.cfgNoSameBunchPileupCut) {
      mask |= aod::gfwcollision::kNoSameBunchPileup;
    }
    if (cfgEventCutFlags.cfgIsGoodZvtxFT0vsPV) {
      mask |= aod::gfwcollision::kIsGoodZvtxFT0vsPV;
    }
    if (cfgEventCutFlags.cfgNoCollInTimeRangeStandard) {
      mask |= aod::gfwcollision::kNoCollInTimeRangeStandard;
    }
    if (cfgEventCutFlags.cfgNoCollInRofStandard) {
      mask |= aod::gfwcollision::kNoCollInRofStandard;
    }
    if (cfgEventCutFlags.cfgNoHighMultCollInPrevRof) {
      mask |= aod::gfwcollision::kNoHighMultCollInPrevRof;
    }
    if (cfgEventCutFlags.cfgNoTimeFrameBorder) {
      mask |= aod::gfwcollision::kNoTimeFrameBorder;
    }
    if (cfgEventCutFlags.cfgNoITSROFrameBorder) {
      mask |= aod::gfwcollision::kNoITSROFrameBorder;
    }
    if (cfgEventCutFlags.cfgIsVertexITSTPC) {
      mask |= aod::gfwcollision::kIsVertexITSTPC;
    }
    if (cfgEventCutFlags.cfgIsGoodITSLayersAll) {
      mask |= aod::gfwcollision::kIsGoodITSLayersAll;
    }
    if (cfgEventCutFlags.cfgTVXinTRD) {
      mask |= aod::gfwcollision::kNotTVXinTRD;
    }
    if (cfgEventSelection.cfgOccupancySelection >= 0) {
      mask |= aod::gfwcollision::kOccupancy;
    }
    if (cfgEventSelection.cfgMultCut) {
      mask |= aod::gfwcollision::kMultCorr;
    }
    return mask;
  }

  template <typename TCollision, typename TTracks, typename TV0s>
  void processDerived(const TCollision& collision, const TTracks& tracks, const TV0s& v0s)
  {
    const int run = collision.runNumber();
    if (run != lastRun) {
      lastRun = run;
      LOGF(info, "run = %d", run);
      if (cfgFill.cfgFillRunByRunQA && th1sList.find(run) == th1sList.end()) {
        createRunByRunHistograms(run);
      }
    }
    if (!cfgFill.cfgFillWeights) {
      loadCorrections(collision.timestamp(), run);
    }

    registryQA.fill(HIST("eventQA/eventSel"), 0.5);
    if (cfgFill.cfgFillRunByRunQA) {
      th1sList[run][EventSel]->Fill(0.5);
    }
    if (std::abs(collision.posZ()) > cfgVtxZ) {
      return;
    }
    const uint16_t requiredEventSelection = getDerivedEventSelectionMask();
    if ((collision.eventSel() & requiredEventSelection) != requiredEventSelection) {
      return;
    }
    registryQA.fill(HIST("eventQA/eventSel"), 1.5);
    if (cfgFill.cfgFillRunByRunQA) {
      th1sList[run][EventSel]->Fill(1.5);
    }

    const float centrality = collision.centrality();
    registryQA.fill(HIST("eventQA/before/centrality"), centrality);
    registryQA.fill(HIST("eventQA/before/multiplicity"), collision.multiplicity());
    registryQA.fill(HIST("eventQA/after/centrality"), centrality);
    registryQA.fill(HIST("eventQA/after/multiplicity"), collision.multiplicity());
    processCollision<Reco>(collision, tracks, v0s, centrality, 0, run);
  }

  void processDerivedData(aod::GfwCollision const& collision, aod::GfwTracks const& tracks, aod::GfwV0Candidates const& v0s)
  {
    processDerived(collision, tracks, v0s);
  }
  PROCESS_SWITCH(FlowGenericFramework, processDerivedData, "Process analysis for GFW derived data", false);

  void processData(GFWCollisions::iterator const& collision, aod::BCsWithTimestamps const&, GFWTracks const& tracks, aod::V0Datas const& v0s)
  {
    auto bc = collision.bc_as<aod::BCsWithTimestamps>();
    int run = bc.runNumber();
    if (run != lastRun) {
      lastRun = run;
      LOGF(info, "run = %d", run);
      if (cfgFill.cfgRunByRun) {
        if (std::find(runNumbers.begin(), runNumbers.end(), run) == runNumbers.end()) {
          if (cfgFill.cfgFillRunByRunQA) {
            createRunByRunHistograms(run);
          }
          runNumbers.push_back(run);
        } else {
          LOGF(info, "run %d already in runNumbers", run);
        }
        if (!cfgFill.cfgFillWeights) {
          loadCorrections(bc);
        }
      }
    }
    if (!cfgFill.cfgFillWeights && !cfgFill.cfgRunByRun) {
      loadCorrections(bc);
    }
    registryQA.fill(HIST("eventQA/eventSel"), 0.5);
    if (cfgFill.cfgFillRunByRunQA) {
      th1sList[run][EventSel]->Fill(0.5);
    }
    if (!collision.sel8()) {
      return;
    }
    registryQA.fill(HIST("eventQA/eventSel"), 1.5);
    if (cfgFill.cfgFillRunByRunQA) {
      th1sList[run][EventSel]->Fill(1.5);
    }
    float centrality = getCentrality(collision);
    if (cfgEventSelection.cfgOccupancySelection >= 0) {
      int occupancy = collision.trackOccupancyInTimeRange();
      if (cfgFill.cfgFillQA) {
        registryQA.fill(HIST("eventQA/before/occ_mult_cent"), occupancy, tracks.size(), centrality);
      }
      if (occupancy < 0 || occupancy > cfgEventSelection.cfgOccupancySelection) {
        return;
      }
      if (cfgFill.cfgFillQA) {
        registryQA.fill(HIST("eventQA/after/occ_mult_cent"), occupancy, tracks.size(), centrality);
      }
    }
    registryQA.fill(HIST("eventQA/eventSel"), 2.5);
    if (cfgFill.cfgFillRunByRunQA) {
      th1sList[run][EventSel]->Fill(2.5);
    }
    if (cfgFill.cfgFillQA) {
      fillEventQA<Before>(collision, tracks);
    }
    registryQA.fill(HIST("eventQA/before/centrality"), centrality);
    registryQA.fill(HIST("eventQA/before/multiplicity"), tracks.size());
    if (!eventSelected(collision, tracks.size(), run)) {
      return;
    }
    if (cfgFill.cfgFillQA) {
      fillEventQA<After>(collision, tracks);
    }
    registryQA.fill(HIST("eventQA/after/centrality"), centrality);
    registryQA.fill(HIST("eventQA/after/multiplicity"), tracks.size());
    // Get magnetic field polarity
    auto field = (cfgEventSelection.cfgMagField == DefaultMagneticFieldCut) ? getMagneticField(bc.timestamp()) : static_cast<int>(cfgEventSelection.cfgMagField);

    processCollision<Reco>(collision, tracks, v0s, centrality, field, run);
  }
  PROCESS_SWITCH(FlowGenericFramework, processData, "Process analysis for non-derived data", true);

  void processMC(soa::Filtered<aod::McCollisions>::iterator const& mcCollision, soa::SmallGroups<soa::Join<aod::McCollisionLabels, aod::Collisions, aod::EvSels, aod::Mults, aod::CentFT0Cs, aod::CentFT0CVariant1s, aod::CentFT0Ms, aod::CentFV0As, aod::CentNTPVs, aod::CentNGlobals, aod::CentMFTs>> const& collisions, aod::McParticles const& particles, aod::BCsWithTimestamps const&, GFWMCTracks const& tracks, aod::V0Datas const& v0s)
  {
    if (collisions.size() != 1) {
      return;
    }
    int run = 0;
    float centrality = -1;
    for (const auto& collision : collisions) {
      centrality = getCentrality(collision);
    }
    processCollision<Gen>(mcCollision, particles, v0s, centrality, -999, run);

    for (const auto& collision : collisions) {
      auto bc = collision.bc_as<aod::BCsWithTimestamps>();
      run = bc.runNumber();
      if (run != lastRun) {
        lastRun = run;
        if (cfgFill.cfgFillRunByRunQA) {
          createRunByRunHistograms(run);
        }
        if (!cfgFill.cfgFillWeights && cfgFill.cfgRunByRun) {
          loadCorrections(bc);
        }
      }
      if (!cfgFill.cfgFillWeights && !cfgFill.cfgRunByRun) {
        loadCorrections(bc);
      }

      registryQA.fill(HIST("eventQA/eventSel"), 0.5);
      if (cfgFill.cfgFillRunByRunQA) {
        th1sList[run][EventSel]->Fill(0.5);
      }

      if (!collision.sel8()) {
        return;
      }

      registryQA.fill(HIST("eventQA/eventSel"), 1.5);
      if (cfgFill.cfgFillRunByRunQA) {
        th1sList[run][EventSel]->Fill(1.5);
      }

      const auto recoCentrality = getCentrality(collision);

      if (cfgEventSelection.cfgOccupancySelection >= 0) {
        int occupancy = collision.trackOccupancyInTimeRange();
        if (cfgFill.cfgFillQA) {
          registryQA.fill(HIST("eventQA/before/occ_mult_cent"), occupancy, tracks.size(), recoCentrality);
        }
        if (occupancy < 0 || occupancy > cfgEventSelection.cfgOccupancySelection) {
          return;
        }
        if (cfgFill.cfgFillQA) {
          registryQA.fill(HIST("eventQA/after/occ_mult_cent"), occupancy, tracks.size(), recoCentrality);
        }
      }
      registryQA.fill(HIST("eventQA/eventSel"), 2.5);
      if (cfgFill.cfgFillRunByRunQA) {
        th1sList[run][EventSel]->Fill(2.5);
      }

      if (cfgFill.cfgFillQA) {
        fillEventQA<Before>(collision, tracks);
      }
      if (!eventSelected(collision, tracks.size(), run)) {
        return;
      }
      if (cfgFill.cfgFillQA) {
        fillEventQA<After>(collision, tracks);
      }

      auto field = (cfgEventSelection.cfgMagField == DefaultMagneticFieldCut) ? getMagneticField(bc.timestamp()) : static_cast<int>(cfgEventSelection.cfgMagField);
      const auto groupedTracks = tracks.sliceBy(mcTracksPerCollision, collision.globalIndex());
      const auto groupedV0s = v0s.sliceBy(mcV0sPerCollision, collision.globalIndex());
      processCollision<Reco>(collision, groupedTracks, groupedV0s, recoCentrality, field, run);
    }
  }
  PROCESS_SWITCH(FlowGenericFramework, processMC, "Process analysis for MC reconstructed and generated events simultaneously", false);

  void processMCReco(GFWCollisions::iterator const& collision, aod::BCsWithTimestamps const&, GFWMCTracks const& tracks, aod::McParticles const&, aod::V0Datas const& v0s)
  {
    auto bc = collision.bc_as<aod::BCsWithTimestamps>();
    int run = bc.runNumber();
    if (run != lastRun) {
      lastRun = run;
      if (cfgFill.cfgFillRunByRunQA) {
        createRunByRunHistograms(run);
      }
    }

    registryQA.fill(HIST("eventQA/eventSel"), 0.5);
    if (cfgFill.cfgFillRunByRunQA) {
      th1sList[run][EventSel]->Fill(0.5);
    }

    if (!collision.sel8()) {
      return;
    }

    registryQA.fill(HIST("eventQA/eventSel"), 1.5);
    if (cfgFill.cfgFillRunByRunQA) {
      th1sList[run][EventSel]->Fill(1.5);
    }

    const auto centrality = getCentrality(collision);

    if (cfgEventSelection.cfgOccupancySelection >= 0) {
      int occupancy = collision.trackOccupancyInTimeRange();
      if (cfgFill.cfgFillQA) {
        registryQA.fill(HIST("eventQA/before/occ_mult_cent"), occupancy, tracks.size(), centrality);
      }
      if (occupancy < 0 || occupancy > cfgEventSelection.cfgOccupancySelection) {
        return;
      }
      if (cfgFill.cfgFillQA) {
        registryQA.fill(HIST("eventQA/after/occ_mult_cent"), occupancy, tracks.size(), centrality);
      }
    }
    registryQA.fill(HIST("eventQA/eventSel"), 2.5);
    if (cfgFill.cfgFillRunByRunQA) {
      th1sList[run][EventSel]->Fill(2.5);
    }

    if (cfgFill.cfgFillQA) {
      fillEventQA<Before>(collision, tracks);
    }
    if (!eventSelected(collision, tracks.size(), run)) {
      return;
    }
    if (cfgFill.cfgFillQA) {
      fillEventQA<After>(collision, tracks);
    }

    if (!cfgFill.cfgFillWeights) {
      loadCorrections(bc);
    }
    auto field = (cfgEventSelection.cfgMagField == DefaultMagneticFieldCut) ? getMagneticField(bc.timestamp()) : static_cast<int>(cfgEventSelection.cfgMagField);
    processCollision<Reco>(collision, tracks, v0s, centrality, field, run);
  }
  PROCESS_SWITCH(FlowGenericFramework, processMCReco, "Process analysis for MC reconstructed events", false);

  o2::framework::expressions::Filter mcCollFilter = nabs(aod::mccollision::posZ) < cfgVtxZ;
  void processMCGen(soa::Filtered<aod::McCollisions>::iterator const& mcCollision, soa::SmallGroups<soa::Join<aod::McCollisionLabels, aod::Collisions, aod::CentFT0Cs, aod::CentFT0CVariant1s, aod::CentFT0Ms, aod::CentFV0As, aod::CentNTPVs, aod::CentNGlobals, aod::CentMFTs>> const& collisions, aod::McParticles const& particles, aod::V0Datas const& v0s)
  {
    if (collisions.size() != 1) {
      return;
    }
    float centrality = -1;
    for (const auto& collision : collisions) {
      centrality = getCentrality(collision);
    }
    int run = 0;
    processCollision<Gen>(mcCollision, particles, v0s, centrality, -999, run);
  }
  PROCESS_SWITCH(FlowGenericFramework, processMCGen, "Process analysis for MC generated events", false);

  void processOnTheFly(soa::Filtered<aod::McCollisions>::iterator const& mcCollision, aod::McParticles const& mcParticles, aod::V0Datas const& v0s)
  {
    int run = 0;
    if (cfgFill.cfgFillQA) {
      registryQA.fill(HIST("MCGen/impactParameter"), mcCollision.impactParameter(), mcParticles.size());
    }
    processCollision<Gen>(mcCollision, mcParticles, v0s, mcCollision.impactParameter(), -999, run);
  }
  PROCESS_SWITCH(FlowGenericFramework, processOnTheFly, "Process analysis for MC on-the-fly generated events", false);

  template <typename TParticle>
  bool isGeneratedEfficiencyV0(const TParticle& particle, int pdgCode, int resonanceIndex)
  {
    return particle.isPhysicalPrimary() && std::abs(particle.pdgCode()) == pdgCode && std::abs(particle.y()) < resoCutVals[Rapidity][resonanceIndex];
  }

  template <typename TParticle>
  bool isGeneratedEfficiencyTrack(const TParticle& particle)
  {
    auto pdgParticle = pdgDB->GetParticle(particle.pdgCode());
    return pdgParticle && pdgParticle->Charge() != 0 && particle.isPhysicalPrimary() && particle.eta() > gfwMemberCache.etalow && particle.eta() < gfwMemberCache.etaup && particle.pt() > gfwMemberCache.ptlow && particle.pt() < gfwMemberCache.ptup;
  }

  template <typename TParticle>
  int getEfficiencyTruthPID(const TParticle& particle)
  {
    if (std::abs(particle.pdgCode()) == kPiPlus) {
      return EfficiencyPion;
    }
    if (std::abs(particle.pdgCode()) == kKPlus) {
      return EfficiencyKaon;
    }
    if (std::abs(particle.pdgCode()) == kProton) {
      return EfficiencyProton;
    }
    return EfficiencyCharged;
  }

  template <typename TParticle>
  void fillGeneratedEfficiencyTrack(const TParticle& particle, float centrality)
  {
    if (!isGeneratedEfficiencyTrack(particle)) {
      return;
    }
    if (particle.eta() <= cfgKinematics.cfgEta->first || particle.eta() >= cfgKinematics.cfgEta->second) {
      return;
    }

    const int pidIndex = getEfficiencyTruthPID(particle);
    registry.fill(HIST("Efficiency/efficiencyHist"), particle.pt(), centrality, EfficiencyCharged, EfficiencyGenerated);
    if (pidIndex != EfficiencyCharged) {
      registry.fill(HIST("Efficiency/efficiencyHist"), particle.pt(), centrality, pidIndex, EfficiencyGenerated);
    }
  }

  template <typename TParticle>
  void fillGeneratedEfficiencyV0(const TParticle& particle, int particleIndex, float centrality)
  {
    if (!particle.has_daughters()) {
      return;
    }
    for (const auto& daughter : particle.template daughters_as<aod::McParticles>()) {
      if (daughter.eta() <= cfgKinematics.cfgEta->first || daughter.eta() >= cfgKinematics.cfgEta->second) {
        return;
      }
    }
    registry.fill(HIST("Efficiency/efficiencyHist"), particle.pt(), centrality, particleIndex, EfficiencyGenerated);
  }

  template <typename TParticle>
  bool isGeneratedFeeddownXi(const TParticle& particle)
  {
    return particle.isPhysicalPrimary() && std::abs(particle.pdgCode()) == PDG_t::kXiMinus && std::abs(particle.y()) < resoCutVals[Rapidity][Lambda];
  }

  template <typename TParticle>
  int getLambdaFeeddownSpeciesFromXi(const TParticle& xiParticle)
  {
    return xiParticle.pdgCode() == PDG_t::kXiMinus ? FeeddownLambdaFromXiMinus : FeeddownAntiLambdaFromXiPlus;
  }

  template <typename TParticle>
  void fillGeneratedLambdaFeeddownXi(const TParticle& particle, float centrality)
  {
    if (resoSwitchVals[UseParticle][Lambda] == 0) {
      return;
    }
    if (!isGeneratedFeeddownXi(particle)) {
      return;
    }
    registry.fill(HIST("Efficiency/lambdaFeeddownGeneratedXi"), particle.pt(), centrality, getLambdaFeeddownSpeciesFromXi(particle));
  }

  template <typename TCollision>
  bool isEfficiencyEventSelected(const TCollision& collision, const int multTrk, float& centrality)
  {
    if (!collision.sel8()) {
      return false;
    }
    centrality = getCentrality(collision);
    if (centrality < gfwMemberCache.centbinning.front() || centrality > gfwMemberCache.centbinning.back()) {
      return false;
    }
    if (cfgEventSelection.cfgOccupancySelection >= 0) {
      int occupancy = collision.trackOccupancyInTimeRange();
      if (occupancy < 0 || occupancy > cfgEventSelection.cfgOccupancySelection) {
        return false;
      }
    }
    const int run = 0;
    return eventSelected(collision, multTrk, run);
  }

  template <typename TTrack>
  bool isWithinEfficiencyEtaAcceptance(const TTrack& track)
  {
    return track.eta() > cfgKinematics.cfgEta->first && track.eta() < cfgKinematics.cfgEta->second;
  }

  template <typename TParticle>
  int getV0EfficiencyDaughterPdgCategory(const TParticle& particle)
  {
    const int pdgCode = particle.pdgCode();
    if (pdgCode == kPiPlus) {
      return V0EfficiencyDaughterPiPlus;
    }
    if (pdgCode == -kPiPlus) {
      return V0EfficiencyDaughterPiMinus;
    }
    if (pdgCode == kProton) {
      return V0EfficiencyDaughterProton;
    }
    if (pdgCode == -kProton) {
      return V0EfficiencyDaughterAntiProton;
    }
    if (pdgCode == kElectron) {
      return V0EfficiencyDaughterElectron;
    }
    if (pdgCode == -kElectron) {
      return V0EfficiencyDaughterPositron;
    }
    if (std::abs(pdgCode) == kKPlus) {
      return V0EfficiencyDaughterKaon;
    }
    return V0EfficiencyDaughterOther;
  }

  template <typename TParticle, typename TTrack>
  void fillV0EfficiencyDaughterDebug(int particleIndex, float centrality, const TParticle& posMcParticle, const TParticle& negMcParticle, const TTrack& postrack, const TTrack& negtrack)
  {
    registry.fill(HIST("Efficiency/v0RecoDaughterEtaDebug"), centrality, particleIndex, posMcParticle.eta(), negMcParticle.eta(), postrack.eta(), negtrack.eta());
    registry.fill(HIST("Efficiency/v0RecoDaughterPdgDebug"), centrality, particleIndex, getV0EfficiencyDaughterPdgCategory(posMcParticle), getV0EfficiencyDaughterPdgCategory(negMcParticle));
  }

  void fillV0EfficiencyRecoDebug(float pt, float centrality, int particleIndex, int stage)
  {
    registry.fill(HIST("Efficiency/v0RecoDebug"), pt, centrality, particleIndex, stage);
  }

  template <typename TV0>
  void fillEnabledV0EfficiencyRecoDebug(const TV0& v0, float centrality, int stage)
  {
    if (resoSwitchVals[UseParticle][K0] != 0) {
      fillV0EfficiencyRecoDebug(v0.pt(), centrality, EfficiencyK0, stage);
    }
    if (resoSwitchVals[UseParticle][Lambda] != 0) {
      fillV0EfficiencyRecoDebug(v0.pt(), centrality, EfficiencyLambda, stage);
    }
  }

  template <typename TTrack>
  std::optional<aod::McParticles::iterator> findLambdaXiParent(const TTrack& postrack, const TTrack& negtrack, bool useResponseSelection)
  {
    if (!postrack.has_mcParticle() || !negtrack.has_mcParticle()) {
      return std::nullopt;
    }
    const auto posMcParticle = postrack.template mcParticle_as<aod::McParticles>();
    const auto negMcParticle = negtrack.template mcParticle_as<aod::McParticles>();
    if (!posMcParticle.has_mothers() || !negMcParticle.has_mothers()) {
      return std::nullopt;
    }
    for (const auto& posMother : posMcParticle.template mothers_as<aod::McParticles>()) {
      if (std::abs(posMother.pdgCode()) != PDG_t::kLambda0 || !posMother.has_mothers()) {
        continue;
      }
      for (const auto& negMother : negMcParticle.template mothers_as<aod::McParticles>()) {
        if (posMother.globalIndex() != negMother.globalIndex()) {
          continue;
        }
        for (const auto& xi : posMother.template mothers_as<aod::McParticles>()) {
          const int absPdg = std::abs(xi.pdgCode());
          if (absPdg != PDG_t::kXiMinus && absPdg != o2::constants::physics::Pdg::kXi0) {
            continue;
          }
          if ((xi.pdgCode() > 0) != (posMother.pdgCode() > 0) || (useResponseSelection && !isGeneratedFeeddownXi(xi))) {
            continue;
          }
          return xi;
        }
      }
    }
    return std::nullopt;
  }

  template <typename TV0, typename TCollision, typename TTracks>
  void fillLambdaFeeddownReco(const TV0& v0, const TCollision& collision, const TTracks& tracks, float centrality)
  {
    if (resoSwitchVals[UseParticle][Lambda] == 0) {
      return;
    }
    using V0TrackTable = std::decay_t<TTracks>;
    const auto postrack = v0.template posTrack_as<V0TrackTable>();
    const auto negtrack = v0.template negTrack_as<V0TrackTable>();
    const auto xi = findLambdaXiParent(postrack, negtrack, true);
    if (!xi) {
      return;
    }
    const auto selection = selectLambda(collision, v0, tracks, false);
    if (!selection.selected || (xi->pdgCode() > 0 ? !selection.isL : !selection.isAL)) {
      return;
    }
    if (!isWithinEfficiencyEtaAcceptance(postrack.template mcParticle_as<aod::McParticles>()) ||
        !isWithinEfficiencyEtaAcceptance(negtrack.template mcParticle_as<aod::McParticles>()) ||
        !isWithinEfficiencyEtaAcceptance(postrack) || !isWithinEfficiencyEtaAcceptance(negtrack)) {
      return;
    }
    registry.fill(HIST("Efficiency/lambdaFeeddownRecoXi"), v0.pt(), xi->pt(), centrality, getLambdaFeeddownSpeciesFromXi(*xi));
  }

  template <typename TTrack>
  void fillEfficiencyRecoTrack(const TTrack& track, int field, float centrality)
  {
    if (track.mcParticleId() < 0 || !track.has_mcParticle()) {
      return;
    }
    auto mcParticle = track.mcParticle();
    if (!isGeneratedEfficiencyTrack(mcParticle)) {
      return;
    }
    if (!trackSelected(track, field)) {
      return;
    }
    if (!isWithinEfficiencyEtaAcceptance(mcParticle) || !isWithinEfficiencyEtaAcceptance(track)) {
      return;
    }

    const int pidIndex = getEfficiencyTruthPID(mcParticle);
    registry.fill(HIST("Efficiency/efficiencyHist"), mcParticle.pt(), centrality, EfficiencyCharged, EfficiencyReconstructed);
    if (pidIndex != EfficiencyCharged) {
      registry.fill(HIST("Efficiency/efficiencyHist"), mcParticle.pt(), centrality, pidIndex, EfficiencyReconstructed);
    }
  }

  template <typename TV0, typename TCollision, typename TTracks>
  void fillEfficiencyRecoV0(const TV0& v0, const TCollision& collision, const TTracks& tracks, float centrality)
  {
    using V0TrackTable = std::decay_t<TTracks>;
    if (cfgFill.cfgFillV0QA) {
      fillEnabledV0EfficiencyRecoDebug(v0, centrality, V0EfficiencyCandidate);
    }

    auto postrack = v0.template posTrack_as<V0TrackTable>();
    auto negtrack = v0.template negTrack_as<V0TrackTable>();

    if (!postrack.has_mcParticle() || !negtrack.has_mcParticle()) {
      return;
    }
    if (cfgFill.cfgFillV0QA) {
      fillEnabledV0EfficiencyRecoDebug(v0, centrality, V0EfficiencyDaughterMCLabels);
    }

    auto posMcParticle = postrack.template mcParticle_as<aod::McParticles>();
    auto negMcParticle = negtrack.template mcParticle_as<aod::McParticles>();
    if (!posMcParticle.has_mothers() || !negMcParticle.has_mothers()) {
      return;
    }
    if (cfgFill.cfgFillV0QA) {
      fillEnabledV0EfficiencyRecoDebug(v0, centrality, V0EfficiencyDaughterMothers);
    }

    for (const auto& posMother : posMcParticle.template mothers_as<aod::McParticles>()) {
      for (const auto& negMother : negMcParticle.template mothers_as<aod::McParticles>()) {
        if (posMother.globalIndex() != negMother.globalIndex() || !posMother.isPhysicalPrimary()) {
          continue;
        }

        int pdgCode = std::abs(posMother.pdgCode());
        if (pdgCode == PDG_t::kK0Short && resoSwitchVals[UseParticle][K0] != 0) {
          if (cfgFill.cfgFillV0QA) {
            fillV0EfficiencyRecoDebug(posMother.pt(), centrality, EfficiencyK0, V0EfficiencyCommonPrimaryMother);
            fillV0EfficiencyRecoDebug(posMother.pt(), centrality, EfficiencyK0, V0EfficiencyMotherSpecies);
          }
          if (std::abs(posMother.y()) >= resoCutVals[Rapidity][K0]) {
            return;
          }
          if (cfgFill.cfgFillV0QA) {
            fillV0EfficiencyRecoDebug(posMother.pt(), centrality, EfficiencyK0, V0EfficiencyMotherRapidity);
          }
          auto selection = selectK0(collision, v0, tracks);
          if (!selection.selected) {
            return;
          }
          if (cfgFill.cfgFillV0QA) {
            fillV0EfficiencyRecoDebug(posMother.pt(), centrality, EfficiencyK0, V0EfficiencySelection);
            fillV0EfficiencyDaughterDebug(EfficiencyK0, centrality, posMcParticle, negMcParticle, postrack, negtrack);
          }
          if (!isWithinEfficiencyEtaAcceptance(posMcParticle) || !isWithinEfficiencyEtaAcceptance(negMcParticle)) {
            return;
          }
          if (cfgFill.cfgFillV0QA) {
            fillV0EfficiencyRecoDebug(posMother.pt(), centrality, EfficiencyK0, V0EfficiencyGeneratedDaughterEta);
          }
          if (!isWithinEfficiencyEtaAcceptance(postrack) || !isWithinEfficiencyEtaAcceptance(negtrack)) {
            return;
          }
          if (cfgFill.cfgFillV0QA) {
            fillV0EfficiencyRecoDebug(posMother.pt(), centrality, EfficiencyK0, V0EfficiencyRecoDaughterEta);
          }
          registry.fill(HIST("Efficiency/efficiencyHist"), posMother.pt(), centrality, EfficiencyK0, EfficiencyReconstructed);
          if (cfgFill.cfgFillV0QA) {
            fillV0EfficiencyRecoDebug(posMother.pt(), centrality, EfficiencyK0, V0EfficiencyFilled);
          }
          return;
        }

        if (pdgCode == PDG_t::kLambda0 && resoSwitchVals[UseParticle][Lambda] != 0) {
          if (cfgFill.cfgFillV0QA) {
            fillV0EfficiencyRecoDebug(posMother.pt(), centrality, EfficiencyLambda, V0EfficiencyCommonPrimaryMother);
            fillV0EfficiencyRecoDebug(posMother.pt(), centrality, EfficiencyLambda, V0EfficiencyMotherSpecies);
          }
          if (std::abs(posMother.y()) >= resoCutVals[Rapidity][Lambda]) {
            return;
          }
          if (cfgFill.cfgFillV0QA) {
            fillV0EfficiencyRecoDebug(posMother.pt(), centrality, EfficiencyLambda, V0EfficiencyMotherRapidity);
          }
          auto selection = selectLambda(collision, v0, tracks);
          if (!selection.selected) {
            return;
          }
          if (cfgFill.cfgFillV0QA) {
            fillV0EfficiencyRecoDebug(posMother.pt(), centrality, EfficiencyLambda, V0EfficiencySelection);
            fillV0EfficiencyDaughterDebug(EfficiencyLambda, centrality, posMcParticle, negMcParticle, postrack, negtrack);
          }
          if (!isWithinEfficiencyEtaAcceptance(posMcParticle) || !isWithinEfficiencyEtaAcceptance(negMcParticle)) {
            return;
          }
          if (cfgFill.cfgFillV0QA) {
            fillV0EfficiencyRecoDebug(posMother.pt(), centrality, EfficiencyLambda, V0EfficiencyGeneratedDaughterEta);
          }
          if (!isWithinEfficiencyEtaAcceptance(postrack) || !isWithinEfficiencyEtaAcceptance(negtrack)) {
            return;
          }
          if (cfgFill.cfgFillV0QA) {
            fillV0EfficiencyRecoDebug(posMother.pt(), centrality, EfficiencyLambda, V0EfficiencyRecoDaughterEta);
          }
          registry.fill(HIST("Efficiency/efficiencyHist"), posMother.pt(), centrality, EfficiencyLambda, EfficiencyReconstructed);
          if (cfgFill.cfgFillV0QA) {
            fillV0EfficiencyRecoDebug(posMother.pt(), centrality, EfficiencyLambda, V0EfficiencyFilled);
          }
          return;
        }
      }
    }
  }

  void processEfficiency(soa::Filtered<aod::McCollisions>::iterator const& mcCollision, soa::SmallGroups<GFWMCCollisions> const& collisions, aod::BCsWithTimestamps const&, GFWMCTracks const& tracks, aod::V0Datas const& v0s, aod::McParticles const& mcParticles)
  {
    bool hasSelectedCollision = false;
    int bestNumContrib = -1;
    int bestCollisionIndex = -1;
    float selectedCentrality = -1.f;

    for (const auto& collision : collisions) {
      int tracksThisCollision = 0;
      for (const auto& track : tracks) {
        if (track.collisionId() == collision.globalIndex()) {
          ++tracksThisCollision;
        }
      }
      float centrality = -1.f;
      if (!isEfficiencyEventSelected(collision, tracksThisCollision, centrality)) {
        continue;
      }
      if (!hasSelectedCollision || collision.numContrib() > bestNumContrib) {
        hasSelectedCollision = true;
        bestNumContrib = collision.numContrib();
        bestCollisionIndex = collision.globalIndex();
        selectedCentrality = centrality;
      }
    }
    if (!hasSelectedCollision) {
      return;
    }

    for (const auto& particle : mcParticles) {
      if (particle.mcCollisionId() != mcCollision.globalIndex()) {
        continue;
      }
      fillGeneratedEfficiencyTrack(particle, selectedCentrality);
      if (cfgFill.cfgFillV0QA) {
        fillGeneratedLambdaFeeddownXi(particle, selectedCentrality);
      }
      if (isGeneratedEfficiencyV0(particle, PDG_t::kK0Short, K0) && resoSwitchVals[UseParticle][K0] != 0) {
        fillGeneratedEfficiencyV0(particle, EfficiencyK0, selectedCentrality);
      }
      if (isGeneratedEfficiencyV0(particle, PDG_t::kLambda0, Lambda) && resoSwitchVals[UseParticle][Lambda] != 0) {
        fillGeneratedEfficiencyV0(particle, EfficiencyLambda, selectedCentrality);
      }
    }

    for (const auto& collision : collisions) {
      if (collision.globalIndex() != bestCollisionIndex) {
        continue;
      }
      auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
      auto field = (cfgEventSelection.cfgMagField == DefaultMagneticFieldCut) ? getMagneticField(bc.timestamp()) : static_cast<int>(cfgEventSelection.cfgMagField);
      for (const auto& track : tracks) {
        if (track.collisionId() != bestCollisionIndex) {
          continue;
        }
        fillEfficiencyRecoTrack(track, field, selectedCentrality);
      }
      for (const auto& v0 : v0s) {
        if (v0.collisionId() != bestCollisionIndex) {
          continue;
        }
        if (cfgFill.cfgFillV0QA) {
          fillLambdaFeeddownReco(v0, collision, tracks, selectedCentrality);
        }
        fillEfficiencyRecoV0(v0, collision, tracks, selectedCentrality);
      }
      break;
    }
  }
  PROCESS_SWITCH(FlowGenericFramework, processEfficiency, "Process reconstruction efficiency for charged particles, K0Short, and Lambda", false);

  void processRun2(soa::Filtered<soa::Join<aod::Collisions, aod::EvSels, aod::Mults, aod::CentRun2V0Ms>>::iterator const& collision, aod::BCsWithTimestamps const&, GFWTracks const& tracks, aod::V0Datas const& v0s)
  {
    auto bc = collision.bc_as<aod::BCsWithTimestamps>();
    int run = bc.runNumber();
    if (run != lastRun) {
      lastRun = run;
      if (cfgFill.cfgFillRunByRunQA) {
        createRunByRunHistograms(run);
      }
    }
    if (!collision.sel7()) {
      return;
    }
    const auto centrality = collision.centRun2V0M();
    if (!cfgFill.cfgFillWeights) {
      loadCorrections(bc);
    }
    auto field = (cfgEventSelection.cfgMagField == DefaultMagneticFieldCut) ? getMagneticField(bc.timestamp()) : static_cast<int>(cfgEventSelection.cfgMagField);
    processCollision<Reco>(collision, tracks, v0s, centrality, field, run);
  }
  PROCESS_SWITCH(FlowGenericFramework, processRun2, "Process analysis for Run 2 converted data", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{
    adaptAnalysisTask<FlowGenericFramework>(cfgc),
  };
}
