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
//
/// \file flowGfwV02.cxx
/// \brief Skeleton copy of flowGfwLightIons with empty function bodies
/// \author Maxim Virta, NBI, maxim.virta@cern.ch

#include "PWGCF/DataModel/CorrelationsDerived.h"
#include "PWGCF/GenericFramework/Core/GFW.h"
#include "PWGCF/GenericFramework/Core/GFWConfig.h"
#include "PWGCF/GenericFramework/Core/GFWWeights.h"
#include "PWGCF/GenericFramework/DataModel/GfwDerived.h"
#include "PWGCF/JCorran/DataModel/JCatalyst.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/CCDB/TriggerAliases.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/PIDResponseITS.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/MathConstants.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Array2D.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/runDataProcessing.h>
#include <ReconstructionDataFormats/PID.h>

#include <TF1.h>
#include <TH1.h>
#include <TNamed.h>
#include <TObjArray.h>
#include <TProfile.h>
#include <TRandom3.h>
#include <TString.h>

#include <boost/algorithm/string/find.hpp>

#include <RtypesCore.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cinttypes>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <iterator>
#include <map>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace analysis::genericframework;

#define O2_DEFINE_CONFIGURABLE(NAME, TYPE, DEFAULT, HELP) Configurable<TYPE> NAME{#NAME, (DEFAULT), (HELP)}; // NOLINT(bugprone-macro-parentheses)
static constexpr std::array<std::array<float, 3>, 20> LongArrayFloat = {{{{1.1, 2.1, 3.1}}, {{1.2, 2.2, 3.2}}, {{1.3, 2.3, 3.3}}, {{-1.1, -2.1, -3.1}}, {{-1.2, -2.2, -3.2}}, {{-1.3, -2.3, -3.3}}, {{1.1, 1.1, 1.1}}, {{1.2, 1.2, 1.2}}, {{1.3, 1.3, 1.3}}, {{-1.1, -1.1, -1.1}}, {{-1.2, -1.2, -1.2}}, {{-1.3, -1.3, -1.3}}, {{1.1, 1.1, 1.1}}, {{1.2, 1.2, 1.2}}, {{1.3, 1.3, 1.3}}, {{-1.1, -1.1, -1.1}}, {{-1.2, -1.2, -1.2}}, {{-1.3, -1.3, -1.3}}, {{1.1, 1.1, 1.1}}, {{1.2, 1.2, 1.2}}}};
// Rows: UpCut_pi, UpCut_ka, UpCut_pr, LowCut_pi, LowCut_ka, LowCut_pr. Columns: TPC, TOF, ITS.
static constexpr std::array<std::array<float, 3>, 6> HighPurityNsigma = {{{{1.5f, 0.f, 0.f}}, {{0.f, 1.5f, 0.f}}, {{0.f, 1.5f, 0.f}}, {{0.f, -1.5f, 0.f}}, {{-1.5f, 0.f, 0.f}}, {{-1.5f, 0.f, 0.f}}}};

template <typename T>
auto projectMatrix(Array2D<T> const& mat, std::array<float, 6>& array1, std::array<float, 6>& array2, std::array<float, 6>& array3)
{
  for (auto j = 0; j < static_cast<int>(mat.rows); ++j) {
    array1[j] = mat(j, 0);
    array2[j] = mat(j, 1);
    array3[j] = mat(j, 2);
  }
}

namespace
{
enum DerivedSelectionRow : int {
  DerivedDCAxy = 0,
  DerivedDCAz,
  DerivedTPCXrows,
  DerivedTPCCls,
  DerivedChi2TPC,
  DerivedChi2ITS,
  DerivedITSCls,
  DerivedPID,
  DerivedVtxZ,
  DerivedSelectionRows
};
constexpr int DerivedSelectionCols = 3;
constexpr int DerivedTrackRows = DerivedPID;
constexpr uint64_t NoDerivedBit = 0;
constexpr std::array<const char*, DerivedSelectionRows> DerivedRowName = {"DCAxy", "DCAz", "TPCXrows", "TPCCls", "Chi2TPC", "Chi2ITS", "ITSCls", "PID", "VtxZ"};
constexpr std::array<const char*, DerivedSelectionCols> DerivedColName = {"loose", "medium", "tight"};
// Zero means that level is not stored. Medium is the producer nominal bit, except DCAxy:
// loose is the producer nominal 7 nSigma bit, medium is 6 nSigma, and tight is 5 nSigma.
// DCAz loose is the pT-dependent bit; medium and tight are the constant 0.5 cm and 0.1 cm bits.
constexpr std::array<std::array<uint64_t, DerivedSelectionCols>, DerivedTrackRows> DerivedTrackBits = {{{{o2::aod::gfwtrack::kDCAxy, o2::aod::gfwtrack::kDCAxyTight, o2::aod::gfwtrack::kDCAxyTighter}},
                                                                                                        {{o2::aod::gfwtrack::kDCAzPtDep, o2::aod::gfwtrack::kDCAz, o2::aod::gfwtrack::kDCAzTight}},
                                                                                                        {{o2::aod::gfwtrack::kTPCXrowsLoose, o2::aod::gfwtrack::kTPCXrows, o2::aod::gfwtrack::kTPCXrowsTight}},
                                                                                                        {{o2::aod::gfwtrack::kTPCClsLoose, o2::aod::gfwtrack::kTPCCls, o2::aod::gfwtrack::kTPCClsTight}},
                                                                                                        {{o2::aod::gfwtrack::kChi2TPCLoose, o2::aod::gfwtrack::kChi2TPC, NoDerivedBit}},
                                                                                                        {{NoDerivedBit, o2::aod::gfwtrack::kChi2ITS, o2::aod::gfwtrack::kChi2ITSTight}},
                                                                                                        {{o2::aod::gfwtrack::kITSClsLoose, o2::aod::gfwtrack::kITSCls, NoDerivedBit}}}};
constexpr std::array<const char*, DerivedTrackRows> DerivedTrackAvailable = {"loose, medium, tight", "loose, medium, tight", "loose, medium, tight", "loose, medium, tight", "loose, medium", "medium, tight", "loose, medium"};
constexpr std::array<int, DerivedSelectionCols> DerivedPidWindow = {o2::aod::gfwtrack::PidWindowLoose, o2::aod::gfwtrack::PidWindowNominal, o2::aod::gfwtrack::PidWindowTight};
constexpr std::array<uint16_t, DerivedSelectionCols> DerivedVertexBit = {o2::aod::gfwcollision::kVtxZ, o2::aod::gfwcollision::kVtxZTight, o2::aod::gfwcollision::kVtxZTighter};
// Rows follow DerivedSelectionRow. Columns are loose, medium, tight. DCAxy defaults to loose, the 7 nSigma window. VtxZ defaults to loose, the 10 cm window.
constexpr std::array<std::array<int, DerivedSelectionCols>, DerivedSelectionRows> DerivedSelDefault = {{{{1, 0, 0}},
                                                                                                        {{0, 1, 0}},
                                                                                                        {{0, 1, 0}},
                                                                                                        {{0, 1, 0}},
                                                                                                        {{0, 1, 0}},
                                                                                                        {{0, 1, 0}},
                                                                                                        {{0, 1, 0}},
                                                                                                        {{0, 1, 0}},
                                                                                                        {{1, 0, 0}}}};
} // namespace

struct FlowGfwV02 {

  struct GFWMemberCache {
    std::vector<double> ptbinning = {0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2, 2.2, 2.4, 2.6, 2.8, 3, 3.5, 4, 5, 6, 8, 10};
    float ptpoilow = 0.2, ptpoiup = 10.0;
    float ptreflow = 0.2, ptrefup = 3.0;
    float ptlow = 0.2, ptup = 10.0;
    int etabins = 16;
    float etalow = -0.8, etaup = 0.8;
    int vtxZbins = 40;
    float vtxZlow = -10.0, vtxZup = 10.0;
    int phibins = 72;
    float philow = 0.0;
    float phiup = o2::constants::math::TwoPI;
    int nchbins = 300;
    float nchlow = 0;
    float nchup = 300;
    std::vector<double> centbinning{90};
    int nBootstrap = 10;
    GFWRegions regions;
    GFWCorrConfigs configs;
    std::vector<double> multGlobalCorrCutPars;
    std::vector<double> multPVCorrCutPars;
    std::vector<double> multGlobalPVCorrCutPars;
  } gfwMemberCache;

  O2_DEFINE_CONFIGURABLE(cfgNbootstrap, int, 10, "Number of subsamples");
  O2_DEFINE_CONFIGURABLE(cfgMpar, int, 4, "Highest order of pt-pt correlations");
  O2_DEFINE_CONFIGURABLE(cfgCentEstimator, int, 0, "0:FT0C; 1:FT0CVariant1; 2:FT0M; 3:FT0A");
  O2_DEFINE_CONFIGURABLE(cfgCentralityFactor, double, 1., "Correction factor for testing centrality robustness");
  O2_DEFINE_CONFIGURABLE(cfgFillQA, bool, false, "Fill QA histograms");
  O2_DEFINE_CONFIGURABLE(cfgUseAdditionalEventCut, bool, false, "Use additional event cut on mult correlations");
  O2_DEFINE_CONFIGURABLE(cfgEfficiency, std::string, "", "CCDB path to efficiency object");
  O2_DEFINE_CONFIGURABLE(cfgAcceptance, std::string, "", "CCDB path to acceptance object");
  O2_DEFINE_CONFIGURABLE(cfgPIDEfficiency, bool, false, "Use PID efficiency for efficiency calculation");
  O2_DEFINE_CONFIGURABLE(cfgFixedMultMin, int, 1, "Minimum for fixed nch range");
  O2_DEFINE_CONFIGURABLE(cfgFixedMultMax, int, 3000, "Maximum for fixed nch range");
  O2_DEFINE_CONFIGURABLE(cfgTofPtCut, float, 0.5f, "Minimum pt to use TOF N-sigma");
  O2_DEFINE_CONFIGURABLE(cfgUsePVContributor, bool, false, "Use PV contributor for particle identification");
  O2_DEFINE_CONFIGURABLE(cfgUseItsPID, bool, true, "Use ITS PID for particle identification");
  O2_DEFINE_CONFIGURABLE(cfgUseHighPurityPID, bool, false, "Use high purity PID for particle identification");
  O2_DEFINE_CONFIGURABLE(cfgHighPurityPtMin, float, 3.f, "Minimum pt (GeV/c) for high purity PID");
  O2_DEFINE_CONFIGURABLE(cfgGetNsigmaQA, bool, true, "Get QA histograms for selection of pions, kaons, and protons");
  O2_DEFINE_CONFIGURABLE(cfgGetdEdx, bool, true, "Get dEdx histograms for pions, kaons, and protons");
  O2_DEFINE_CONFIGURABLE(cfgUseMultiplicityFlowWeights, bool, true, "Enable or disable the use of multiplicity-based event weighting");
  O2_DEFINE_CONFIGURABLE(cfgUseMultiplicityFracWeights, bool, false, "Enable or disable the use of multiplicity-based event weighting for pT fraction");
  O2_DEFINE_CONFIGURABLE(cfgNormalizeByCharged, bool, true, "Enable or disable the normalization by charged particles");
  O2_DEFINE_CONFIGURABLE(cfgConsistentEventFlag, int, 15, "Flag for consistent event selection");
  O2_DEFINE_CONFIGURABLE(cfgMultCut, bool, true, "Use additional event cut on mult correlations");
  O2_DEFINE_CONFIGURABLE(cfgUseV02, bool, false, "Use V02 analysis");
  O2_DEFINE_CONFIGURABLE(cfgUseV0, bool, false, "Use V0 analysis");

  // Event selection cuts
  struct : ConfigurableGroup {
    O2_DEFINE_CONFIGURABLE(cfgNoSameBunchPileupCut, bool, true, "kNoSameBunchPileupCut");
    O2_DEFINE_CONFIGURABLE(cfgIsGoodZvtxFT0vsPV, bool, true, "kIsGoodZvtxFT0vsPV");
    O2_DEFINE_CONFIGURABLE(cfgIsGoodITSLayersAll, bool, true, "kIsGoodITSLayersAll");
    O2_DEFINE_CONFIGURABLE(cfgNoCollInTimeRangeStandard, bool, true, "kNoCollInTimeRangeStandard");
    O2_DEFINE_CONFIGURABLE(cfgNoCollInRofStandard, bool, true, "kNoCollInRofStandard");
    O2_DEFINE_CONFIGURABLE(cfgNoHighMultCollInPrevRof, bool, true, "kNoHighMultCollInPrevRof");
    O2_DEFINE_CONFIGURABLE(cfgNoITSROFrameBorder, bool, true, "kNoITSROFrameBorder");
    O2_DEFINE_CONFIGURABLE(cfgNoTimeFrameBorder, bool, true, "kNoTimeFrameBorder");
    O2_DEFINE_CONFIGURABLE(cfgTVXinTRD, bool, true, "kTVXinTRD - Use kTVXinTRD (reject TRD triggered events)");
    O2_DEFINE_CONFIGURABLE(cfgIsVertexITSTPC, bool, true, "kIsVertexITSTPC - Selects collisions with at least one ITS-TPC track");
  } cfgEventCutFlags;

  // Event selection cuts
  struct : ConfigurableGroup {
    O2_DEFINE_CONFIGURABLE(cfgEtaSubAMin, float, -0.8, "Minimum eta for subevent A");
    O2_DEFINE_CONFIGURABLE(cfgEtaSubAMax, float, -0.5, "Maximum eta for subevent A");
    O2_DEFINE_CONFIGURABLE(cfgEtaSubBMin, float, 0.5, "Minimum eta for subevent B");
    O2_DEFINE_CONFIGURABLE(cfgEtaSubBMax, float, 0.8, "Maximum eta for subevent B");
    O2_DEFINE_CONFIGURABLE(cfgEtaSubCMin, float, -0.4, "Minimum eta for subevent C");
    O2_DEFINE_CONFIGURABLE(cfgEtaSubCMax, float, 0.4, "Maximum eta for subevent C");
  } cfgSubeventCuts;

  struct : ConfigurableGroup {
    Configurable<std::vector<double>> cfgMultGlobalCutPars{"cfgMultGlobalCutPars", std::vector<double>{2272.16, -76.6932, 1.01204, -0.00631545, 1.59868e-05, 136.336, -4.97006, 0.121199, -0.0015921, 7.66197e-06}, "Global vs FT0C multiplicity cut parameter values"};
    Configurable<std::vector<double>> cfgMultPVCutPars{"cfgMultPVCutPars", std::vector<double>{3074.43, -106.192, 1.46176, -0.00968364, 2.61923e-05, 182.128, -7.43492, 0.193901, -0.00256715, 1.22594e-05}, "PV vs FT0C multiplicity cut parameter values"};
    Configurable<std::vector<double>> cfgMultGlobalPVCutPars{"cfgMultGlobalPVCutPars", std::vector<double>{-0.223013, 0.715849, 0.664242, 0.0829653, -0.000503733, 1.21185e-06}, "Global vs PV multiplicity cut parameter values"};
    O2_DEFINE_CONFIGURABLE(cfgMultCorrHighCutFunction, std::string, "[0] + [1]*x + [2]*x*x + [3]*x*x*x + [4]*x*x*x*x + 3.*([5] + [6]*x + [7]*x*x + [8]*x*x*x + [9]*x*x*x*x)", "Functional for multiplicity correlation cut");
    O2_DEFINE_CONFIGURABLE(cfgMultCorrLowCutFunction, std::string, "[0] + [1]*x + [2]*x*x + [3]*x*x*x + [4]*x*x*x*x - 3.*([5] + [6]*x + [7]*x*x + [8]*x*x*x + [9]*x*x*x*x)", "Functional for multiplicity correlation cut");
    O2_DEFINE_CONFIGURABLE(cfgMultGlobalPVCorrCutFunction, std::string, "[0] + [1]*x + 3*([2] + [3]*x + [4]*x*x + [5]*x*x*x)", "Functional for global vs pv multiplicity correlation cut");
  } cfgMultCorrCuts;

  // Track selection cuts
  struct : ConfigurableGroup {
    O2_DEFINE_CONFIGURABLE(cfgDCAxyNSigma, float, 7, "Cut on number of sigma deviations from expected DCA in the transverse direction");
    O2_DEFINE_CONFIGURABLE(cfgDCAxy, std::string, "(0.0026+0.005/(x^1.01))", "Functional form of pt-dependent DCAxy cut");
    O2_DEFINE_CONFIGURABLE(cfgDCAz, float, 2, "Cut on DCA in the longitudinal direction (cm)");
    O2_DEFINE_CONFIGURABLE(cfgNTPCCls, float, 50, "Cut on number of TPC clusters found");
    O2_DEFINE_CONFIGURABLE(cfgNTPCXrows, float, 70, "Cut on number of TPC crossed rows");
    O2_DEFINE_CONFIGURABLE(cfgMinNITSCls, float, 5, "Cut on minimum number of ITS clusters found");
    O2_DEFINE_CONFIGURABLE(cfgChi2PrITSCls, float, 36, "Cut on chi^2 per ITS clusters found");
    O2_DEFINE_CONFIGURABLE(cfgChi2PrTPCCls, float, 2.5, "Cut on chi^2 per TPC clusters found");
    O2_DEFINE_CONFIGURABLE(cfgPtMin, float, 0.2, "minimum pt (GeV/c)");
    O2_DEFINE_CONFIGURABLE(cfgPtMax, float, 10, "maximum pt (GeV/c)");
    O2_DEFINE_CONFIGURABLE(cfgEtaMax, float, 0.8, "eta cut");
    O2_DEFINE_CONFIGURABLE(cfgVtxZ, float, 10, "vertex cut (cm)");
    O2_DEFINE_CONFIGURABLE(cfgOccupancySelection, int, 2000, "Max occupancy selection, -999 to disable");
  } cfgTrackCuts;

  struct : ConfigurableGroup {
    ConfigurableAxis cfgAxisPt{"cfgAxisPt", {VARIABLE_WIDTH, 0.2f, 0.5f, 1.f, 1.5f, 2.f, 3.f, 4.f, 6.f, 10.f}, "pt axis for histograms"};
    ConfigurableAxis cfgAxisNsigmaTPC{"cfgAxisNsigmaTPC", {80, -5.f, 5.f}, "nsigmaTPC axis"};
    ConfigurableAxis cfgAxisNsigmaTOF{"cfgAxisNsigmaTOF", {80, -5.f, 5.f}, "nsigmaTOF axis"};
    ConfigurableAxis cfgAxisNsigmaITS{"cfgAxisNsigmaITS", {80, -5.f, 5.f}, "nsigmaITS axis"};
    ConfigurableAxis cfgAxisTpcSignal{"cfgAxisTpcSignal", {250, 0.f, 250.f}, "dEdx axis for TPC"};
    ConfigurableAxis cfgAxisSigma{"cfgAxisSigma", {200, 0, 20}, "sigma axis for TPC"};
  } cfgPIDHistograms;

  // GFW binning
  Configurable<GFWBinningCuts> cfgGFWBinning{"cfgGFWBinning", {40, 16, 72, 300, 0, 3000, 0.2, 10.0, 0.2, 5.0, {0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.25, 1.5, 1.75, 2, 2.25, 2.5, 2.75, 3, 3.25, 3.5, 3.75, 4, 4.5, 5}, {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60, 61, 62, 63, 64, 65, 66, 67, 68, 69, 70, 71, 72, 73, 74, 75, 76, 77, 78, 79, 80, 81, 82, 83, 84, 85, 86, 87, 88, 89, 90}}, "Configuration for binning"};
  Configurable<GFWRegions> cfgRegions{"cfgRegions", {{"refN", "refP", "refFull", "refMid", "piP", "kaP", "prP"}, {-0.8, 0.5, -0.8, -0.4, 0.5, 0.5, 0.5}, {-0.5, 0.8, 0.8, 0.4, 0.8, 0.8, 0.8}, {0, 0, 0, 0, 1, 1, 1}, {1, 1, 1, 1, 1, 1, 1}}, "Configurations for GFW regions"};

  Configurable<GFWCorrConfigs> cfgCorrConfig{"cfgCorrConfig", {{"refP {2} refN {-2}", "refP {2 2} refN {-2 -2}", "piP {2} refN {-2}", "kaP {2} refN {-2}", "prP {2} refN {-2}", "refFull {2 -2}", "refFull {2 -2}", "refFull {2 -2}", "refFull {2 -2}", "refFull {2 -2}", "refFull {2 -2}", "refFull {2 -2}", "refFull {2 -2}", "refFull {2 -2}"}, {"ChGap22", "ChGap24", "PiGap22", "KaGap22", "PrGap22", "ChFull22", "nchCh", "nchPi", "nchKa", "nchPr", "v02ptCh", "v02ptPi", "v02ptKa", "v02ptPr"}, {0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1}, {15, 15, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}}, "Configurations for each correlation to calculate"};
  Configurable<LabeledArray<float>> nSigmas{"nSigmas", {LongArrayFloat.front().data(), 6, 3, {"UpCut_pi", "UpCut_ka", "UpCut_pr", "LowCut_pi", "LowCut_ka", "LowCut_pr"}, {"TPC", "TOF", "ITS"}}, "Labeled array for n-sigma values for TPC, TOF, ITS for pions, kaons, protons (positive and negative)"};
  Configurable<LabeledArray<float>> nSigmasHighPurity{"nSigmasHighPurity", {HighPurityNsigma.front().data(), 6, 3, {"UpCut_pi", "UpCut_ka", "UpCut_pr", "LowCut_pi", "LowCut_ka", "LowCut_pr"}, {"TPC", "TOF", "ITS"}}, "High purity n-sigma windows for TPC, TOF, ITS for pions, kaons, and protons"};

  struct : ConfigurableGroup {
    Configurable<float> cfgZvtxMax{"cfgZvtxMax", 10.0f, "Maximum primary vertex cut applied for the events."};
    Configurable<int> cfgMultMin{"cfgMultMin", 10, "Minimum number of particles required for the event to have."};
  } cfgEventCuts;

  // Derived-data selections. One 1 per row chooses loose, medium, or tight. All zeros skips a track or vertex cut.
  Configurable<LabeledArray<int>> cfgDerivedSelections{"cfgDerivedSelections", {DerivedSelDefault.front().data(), DerivedSelectionRows, DerivedSelectionCols, {"DCAxy", "DCAz", "TPCXrows", "TPCCls", "Chi2TPC", "Chi2ITS", "ITSCls", "PID", "VtxZ"}, {"loose", "medium", "tight"}}, "Derived-data selection level. Set exactly one 1 per row. All zeros skips that track or vertex cut. The PID row must select one level."};

  o2::framework::expressions::Filter collFilter = (nabs(aod::collision::posZ) < cfgEventCuts.cfgZvtxMax);
  o2::framework::expressions::Filter trackFilter = (aod::track::pt > cfgTrackCuts.cfgPtMin) && (aod::track::pt < cfgTrackCuts.cfgPtMax) && nabs(aod::track::eta) < cfgTrackCuts.cfgEtaMax && ((requireGlobalTrackInFilter()) || (aod::track::isGlobalTrackSDD == static_cast<uint8_t>(true))) && (aod::track::itsChi2NCl < cfgTrackCuts.cfgChi2PrITSCls) && (aod::track::tpcChi2NCl < cfgTrackCuts.cfgChi2PrTPCCls) && nabs(aod::track::dcaZ) < cfgTrackCuts.cfgDCAz;
  o2::framework::expressions::Filter gfwTrackFilter = (aod::gfwtrack::pt > cfgTrackCuts.cfgPtMin) && (aod::gfwtrack::pt < cfgTrackCuts.cfgPtMax) && (nabs(aod::gfwtrack::eta) < cfgTrackCuts.cfgEtaMax);

  //  Connect to ccdb
  Service<ccdb::BasicCCDBManager> ccdb{};

  struct Config {
    std::array<TH1D*, 4> mEfficiency{nullptr, nullptr, nullptr, nullptr};
    GFWWeights* mAcceptance = nullptr;
    bool correctionsLoaded = false;
  } cfg{};

  // Define output
  HistogramRegistry registry{"registry"};

  enum CentEstimators {
    kCentFT0C = 0,
    kCentFT0CVariant1,
    kCentFT0M,
    kCentFV0A,
    kCentNTPV,
    kCentNGlobal,
    kCentMFT
  };
  std::map<int, std::string> centNamesMap = {{kCentFT0C, "FT0C"}, {kCentFT0CVariant1, "FT0C variant1"}, {kCentFT0M, "FT0M"}, {kCentFV0A, "FV0A"}, {kCentNTPV, "NTPV"}, {kCentNGlobal, "NGlobal"}, {kCentMFT, "MFT"}};

  enum EventSelFlags {
    kFilteredEvent = 1,
    kSel8,
    kOccupancy,
    kTVXinTRD,
    kNoSameBunchPileup,
    kIsGoodZvtxFT0vsPV,
    kNoCollInTimeRangeStandard,
    kNoCollInRofStandard,
    kNoHighMultCollInPrevRof,
    kNoTimeFrameBorder,
    kNoITSROFrameBorder,
    kIsVertexITSTPC,
    kIsGoodITSLayersAll,
    kMultCuts,
    kTrackCent
  };

  std::unique_ptr<GFW> fGFW{std::make_unique<GFW>()};
  std::unique_ptr<TRandom3> fRndm{std::make_unique<TRandom3>(0)};
  std::unique_ptr<TAxis> fSecondAxis{nullptr};
  std::vector<GFW::CorrConfig> corrconfigs;
  int lastRun = -1;

  // region indices for consistency flag
  int posRegionIndex = -1;
  int negRegionIndex = -1;
  int fullRegionIndex = -1;
  int midRegionIndex = -1;
  // PID

  struct PIDState {
    o2::aod::ITSResponse itsResponse;
    std::array<float, 6> tofNsigmaCut{};
    std::array<float, 6> itsNsigmaCut{};
    std::array<float, 6> tpcNsigmaCut{};
    std::array<float, 6> highPurityTofNsigmaCut{};
    std::array<float, 6> highPurityItsNsigmaCut{};
    std::array<float, 6> highPurityTpcNsigmaCut{};
    std::array<std::unique_ptr<TH1D>, 4> hPtMid{};
    std::array<std::unique_ptr<TH1D>, 4> hPtForward{};
    std::array<std::unique_ptr<TH1D>, 4> hPtBackward{};
  };
  PIDState pidStates;

  // Event selection cuts - Alex
  std::unique_ptr<TF1> fMultPVCutLow;
  std::unique_ptr<TF1> fMultPVCutHigh;
  std::unique_ptr<TF1> fMultCutLow;
  std::unique_ptr<TF1> fMultCutHigh;
  std::unique_ptr<TF1> fMultPVGlobalCutHigh;

  std::unique_ptr<TF1> fPtDepDCAxy;
  uint64_t trackBitMask = o2::aod::gfwtrack::NominalMask;
  uint16_t eventBitMask = o2::aod::gfwcollision::DefaultEventMask;
  uint16_t derivedVertexBit = 0;
  int derivedPidWindow = o2::aod::gfwtrack::PidWindowNominal;

  using GFWTracks = soa::Filtered<soa::Join<aod::Tracks, aod::TracksExtra, aod::TrackSelection, aod::TracksDCA, aod::pidTPCFullPi, aod::pidTPCFullKa, aod::pidTPCFullPr, aod::pidTOFbeta, aod::pidTOFFullPi, aod::pidTOFFullKa, aod::pidTOFFullPr>>;

  enum PIDIndex {
    PidCharged = 0,
    PidPions,
    PidKaons,
    PidProtons,
    PidTotal
  };
  enum PiKpArrayIndex {
    IndPionUp = 0,
    IndKaonUp,
    IndProtonUp,
    IndPionLow,
    IndKaonLow,
    IndProtonLow
  };

  // Required gfwcollision::EventSel bits for derived data, taken from the event-cut configurables.
  uint16_t eventSelectionMask()
  {
    uint16_t mask = 0;
    if (cfgEventCutFlags.cfgNoSameBunchPileupCut) {
      mask |= o2::aod::gfwcollision::kNoSameBunchPileup;
    }
    if (cfgEventCutFlags.cfgIsGoodZvtxFT0vsPV) {
      mask |= o2::aod::gfwcollision::kIsGoodZvtxFT0vsPV;
    }
    if (cfgEventCutFlags.cfgNoCollInTimeRangeStandard) {
      mask |= o2::aod::gfwcollision::kNoCollInTimeRangeStandard;
    }
    if (cfgEventCutFlags.cfgNoCollInRofStandard) {
      mask |= o2::aod::gfwcollision::kNoCollInRofStandard;
    }
    if (cfgEventCutFlags.cfgNoHighMultCollInPrevRof) {
      mask |= o2::aod::gfwcollision::kNoHighMultCollInPrevRof;
    }
    if (cfgEventCutFlags.cfgIsVertexITSTPC) {
      mask |= o2::aod::gfwcollision::kIsVertexITSTPC;
    }
    if (cfgEventCutFlags.cfgIsGoodITSLayersAll) {
      mask |= o2::aod::gfwcollision::kIsGoodITSLayersAll;
    }
    if (cfgEventCutFlags.cfgNoTimeFrameBorder) {
      mask |= o2::aod::gfwcollision::kNoTimeFrameBorder;
    }
    if (cfgEventCutFlags.cfgNoITSROFrameBorder) {
      mask |= o2::aod::gfwcollision::kNoITSROFrameBorder;
    }
    if (cfgEventCutFlags.cfgTVXinTRD) {
      mask |= o2::aod::gfwcollision::kNotTVXinTRD;
    }
    if (cfgTrackCuts.cfgOccupancySelection >= 0) {
      mask |= o2::aod::gfwcollision::kOccupancy;
    }
    if (cfgUseAdditionalEventCut) {
      mask |= o2::aod::gfwcollision::kGoodVertex;
      if (cfgMultCut) {
        mask |= o2::aod::gfwcollision::kMultCorr;
      }
    }
    return mask;
  }

  // cfgZvtxMax still applies the exact |z| cut. The VtxZ row adds the producer bit on top of it.
  void applyDerivedSelections()
  {
    const auto matrix = cfgDerivedSelections->getData();
    if (static_cast<int>(matrix.rows) != DerivedSelectionRows || static_cast<int>(matrix.cols) != DerivedSelectionCols) {
      LOGF(fatal, "cfgDerivedSelections must have %d rows and %d columns", static_cast<int>(DerivedSelectionRows), DerivedSelectionCols);
    }
    trackBitMask = 0;
    derivedVertexBit = 0;
    derivedPidWindow = aod::gfwtrack::PidWindowNominal;
    for (int row = 0; row < DerivedSelectionRows; ++row) {
      int chosen = -1;
      int nChosen = 0;
      for (int col = 0; col < DerivedSelectionCols; ++col) {
        const int value = matrix(row, col);
        if (value != 0 && value != 1) {
          LOGF(fatal, "cfgDerivedSelections %s/%s must be 0 or 1", DerivedRowName[row], DerivedColName[col]);
        }
        if (value == 1) {
          chosen = col;
          ++nChosen;
        }
      }
      if (nChosen > 1) {
        LOGF(fatal, "cfgDerivedSelections row %s has more than one selection", DerivedRowName[row]);
      }
      if (row == DerivedPID) {
        if (nChosen != 1) {
          LOGF(fatal, "cfgDerivedSelections row PID must select exactly one of loose, medium, tight");
        }
        derivedPidWindow = DerivedPidWindow[chosen];
        continue;
      }
      if (nChosen == 0) {
        continue;
      }
      if (row == DerivedVtxZ) {
        derivedVertexBit = DerivedVertexBit[chosen];
        continue;
      }
      const uint64_t bit = DerivedTrackBits[row][chosen];
      if (bit == NoDerivedBit) {
        LOGF(fatal, "cfgDerivedSelections row %s has no %s selection; available columns: %s", DerivedRowName[row], DerivedColName[chosen], DerivedTrackAvailable[row]);
      }
      trackBitMask |= bit;
    }
  }

  void init(InitContext const&)
  {
    applyDerivedSelections();
    if (doprocessDerived || doprocessDerivedCorrected || doprocessNUADerived) {
      eventBitMask = static_cast<uint16_t>(eventSelectionMask() | derivedVertexBit);
      LOGF(info, "GFW derived track-selection mask: %" PRIu64, trackBitMask);
      LOGF(info, "GFW derived event-selection mask: %u", static_cast<unsigned>(eventBitMask));
      LOGF(info, "GFW derived PID window: %d", derivedPidWindow);
      if (trackBitMask == 0ULL) {
        LOGF(warning, "GFW derived track mask is empty; every derived track is accepted");
      }
    }
    if (doprocessDerived || doprocessDerivedCorrected) {
      if (cfgUseItsPID) {
        LOGF(warning, "cfgUseItsPID has no effect on GFW derived data; PID bits are TPC and TOF only");
      }
      if (cfgUseHighPurityPID) {
        LOGF(warning, "cfgUseHighPurityPID has no effect on GFW derived data; only the nominal, tight, and loose windows are stored");
      }
      if (cfgUsePVContributor) {
        LOGF(warning, "cfgUsePVContributor has no effect on GFW derived data; the producer does not store a PV-contributor bit");
      }
    }

    projectMatrix(nSigmas->getData(), pidStates.tpcNsigmaCut, pidStates.tofNsigmaCut, pidStates.itsNsigmaCut);
    projectMatrix(nSigmasHighPurity->getData(), pidStates.highPurityTpcNsigmaCut, pidStates.highPurityTofNsigmaCut, pidStates.highPurityItsNsigmaCut);

    if (cfgGetNsigmaQA) {
      if (cfgUseItsPID) {
        registry.add("QA_PID/before/TofItsNsigma", "", {HistType::kTHnSparseD, {cfgPIDHistograms.cfgAxisNsigmaITS, cfgPIDHistograms.cfgAxisNsigmaTOF, cfgPIDHistograms.cfgAxisPt}});
      } else {
        registry.add("QA_PID/before/TofTpcNsigma_pions", "", {HistType::kTHnSparseD, {cfgPIDHistograms.cfgAxisNsigmaTPC, cfgPIDHistograms.cfgAxisNsigmaTOF, cfgPIDHistograms.cfgAxisPt}});
        registry.add("QA_PID/before/TofTpcNsigma_kaons", "", {HistType::kTHnSparseD, {cfgPIDHistograms.cfgAxisNsigmaTPC, cfgPIDHistograms.cfgAxisNsigmaTOF, cfgPIDHistograms.cfgAxisPt}});
        registry.add("QA_PID/before/TofTpcNsigma_protons", "", {HistType::kTHnSparseD, {cfgPIDHistograms.cfgAxisNsigmaTPC, cfgPIDHistograms.cfgAxisNsigmaTOF, cfgPIDHistograms.cfgAxisPt}});
      }

      registry.add("QA_PID/before/TpcdEdx_ptwise_pions", "", {HistType::kTHnSparseD, {{cfgPIDHistograms.cfgAxisPt, cfgPIDHistograms.cfgAxisTpcSignal, cfgPIDHistograms.cfgAxisNsigmaTOF}}});
      registry.add("QA_PID/before/ExpTpcdEdx_ptwise_pions", "", {HistType::kTHnSparseD, {{cfgPIDHistograms.cfgAxisPt, cfgPIDHistograms.cfgAxisTpcSignal, cfgPIDHistograms.cfgAxisNsigmaTOF}}});
      registry.add("QA_PID/before/ExpSigma_ptwise_pions", "", {HistType::kTHnSparseD, {{cfgPIDHistograms.cfgAxisPt, cfgPIDHistograms.cfgAxisSigma, cfgPIDHistograms.cfgAxisNsigmaTOF}}});
      registry.add("QA_PID/before/TpcdEdx_ptwise_kaons", "", {HistType::kTHnSparseD, {{cfgPIDHistograms.cfgAxisPt, cfgPIDHistograms.cfgAxisTpcSignal, cfgPIDHistograms.cfgAxisNsigmaTOF}}});
      registry.add("QA_PID/before/ExpTpcdEdx_ptwise_kaons", "", {HistType::kTHnSparseD, {{cfgPIDHistograms.cfgAxisPt, cfgPIDHistograms.cfgAxisTpcSignal, cfgPIDHistograms.cfgAxisNsigmaTOF}}});
      registry.add("QA_PID/before/ExpSigma_ptwise_kaons", "", {HistType::kTHnSparseD, {{cfgPIDHistograms.cfgAxisPt, cfgPIDHistograms.cfgAxisSigma, cfgPIDHistograms.cfgAxisNsigmaTOF}}});
      registry.add("QA_PID/before/TpcdEdx_ptwise_protons", "", {HistType::kTHnSparseD, {{cfgPIDHistograms.cfgAxisPt, cfgPIDHistograms.cfgAxisTpcSignal, cfgPIDHistograms.cfgAxisNsigmaTOF}}});
      registry.add("QA_PID/before/ExpTpcdEdx_ptwise_protons", "", {HistType::kTHnSparseD, {{cfgPIDHistograms.cfgAxisPt, cfgPIDHistograms.cfgAxisTpcSignal, cfgPIDHistograms.cfgAxisNsigmaTOF}}});
      registry.add("QA_PID/before/ExpSigma_ptwise_protons", "", {HistType::kTHnSparseD, {{cfgPIDHistograms.cfgAxisPt, cfgPIDHistograms.cfgAxisSigma, cfgPIDHistograms.cfgAxisNsigmaTOF}}});
      registry.addClone("QA_PID/before/", "QA_PID/after/");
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
    gfwMemberCache.ptbinning = cfgGFWBinning->GetPtBinning();
    gfwMemberCache.ptpoilow = cfgGFWBinning->GetPtPOImin();
    gfwMemberCache.ptpoiup = cfgGFWBinning->GetPtPOImax();
    gfwMemberCache.ptreflow = cfgGFWBinning->GetPtRefMin();
    gfwMemberCache.ptrefup = cfgGFWBinning->GetPtRefMax();
    gfwMemberCache.ptlow = cfgTrackCuts.cfgPtMin;
    gfwMemberCache.ptup = cfgTrackCuts.cfgPtMax;
    gfwMemberCache.etabins = cfgGFWBinning->GetEtaBins();
    gfwMemberCache.vtxZbins = cfgGFWBinning->GetVtxZbins();
    gfwMemberCache.phibins = cfgGFWBinning->GetPhiBins();
    gfwMemberCache.philow = 0.0f;
    gfwMemberCache.phiup = o2::constants::math::TwoPI;
    gfwMemberCache.nchbins = cfgGFWBinning->GetNchBins();
    gfwMemberCache.nchlow = cfgGFWBinning->GetNchMin();
    gfwMemberCache.nchup = cfgGFWBinning->GetNchMax();
    gfwMemberCache.centbinning = cfgGFWBinning->GetCentBinning();
    gfwMemberCache.nBootstrap = cfgNbootstrap;
    cfgGFWBinning->Print();
    gfwMemberCache.multGlobalCorrCutPars = cfgMultCorrCuts.cfgMultGlobalCutPars;
    gfwMemberCache.multPVCorrCutPars = cfgMultCorrCuts.cfgMultPVCutPars;
    gfwMemberCache.multGlobalPVCorrCutPars = cfgMultCorrCuts.cfgMultGlobalPVCutPars;

    // Initialise pt spectra histograms for different particles
    pidStates.hPtMid[PidCharged] = std::make_unique<TH1D>("hPtMid_charged", "hPtMid_charged", gfwMemberCache.ptbinning.size() - 1, gfwMemberCache.ptbinning.data());
    pidStates.hPtMid[PidPions] = std::make_unique<TH1D>("hPtMid_pions", "hPtMid_pions", gfwMemberCache.ptbinning.size() - 1, gfwMemberCache.ptbinning.data());
    pidStates.hPtMid[PidKaons] = std::make_unique<TH1D>("hPtMid_kaons", "hPtMid_kaons", gfwMemberCache.ptbinning.size() - 1, gfwMemberCache.ptbinning.data());
    pidStates.hPtMid[PidProtons] = std::make_unique<TH1D>("hPtMid_protons", "hPtMid_protons", gfwMemberCache.ptbinning.size() - 1, gfwMemberCache.ptbinning.data());
    pidStates.hPtMid[PidCharged]->SetDirectory(nullptr);
    pidStates.hPtMid[PidPions]->SetDirectory(nullptr);
    pidStates.hPtMid[PidKaons]->SetDirectory(nullptr);
    pidStates.hPtMid[PidProtons]->SetDirectory(nullptr);

    pidStates.hPtForward[PidCharged] = std::make_unique<TH1D>("hPtForward_charged", "hPtForward_charged", gfwMemberCache.ptbinning.size() - 1, gfwMemberCache.ptbinning.data());
    pidStates.hPtForward[PidPions] = std::make_unique<TH1D>("hPtForward_pions", "hPtForward_pions", gfwMemberCache.ptbinning.size() - 1, gfwMemberCache.ptbinning.data());
    pidStates.hPtForward[PidKaons] = std::make_unique<TH1D>("hPtForward_kaons", "hPtForward_kaons", gfwMemberCache.ptbinning.size() - 1, gfwMemberCache.ptbinning.data());
    pidStates.hPtForward[PidProtons] = std::make_unique<TH1D>("hPtForward_protons", "hPtForward_protons", gfwMemberCache.ptbinning.size() - 1, gfwMemberCache.ptbinning.data());
    pidStates.hPtForward[PidCharged]->SetDirectory(nullptr);
    pidStates.hPtForward[PidPions]->SetDirectory(nullptr);
    pidStates.hPtForward[PidKaons]->SetDirectory(nullptr);
    pidStates.hPtForward[PidProtons]->SetDirectory(nullptr);

    pidStates.hPtBackward[PidCharged] = std::make_unique<TH1D>("hPtBackward_charged", "hPtBackward_charged", gfwMemberCache.ptbinning.size() - 1, gfwMemberCache.ptbinning.data());
    pidStates.hPtBackward[PidPions] = std::make_unique<TH1D>("hPtBackward_pions", "hPtBackward_pions", gfwMemberCache.ptbinning.size() - 1, gfwMemberCache.ptbinning.data());
    pidStates.hPtBackward[PidKaons] = std::make_unique<TH1D>("hPtBackward_kaons", "hPtBackward_kaons", gfwMemberCache.ptbinning.size() - 1, gfwMemberCache.ptbinning.data());
    pidStates.hPtBackward[PidProtons] = std::make_unique<TH1D>("hPtBackward_protons", "hPtBackward_protons", gfwMemberCache.ptbinning.size() - 1, gfwMemberCache.ptbinning.data());
    pidStates.hPtBackward[PidCharged]->SetDirectory(nullptr);
    pidStates.hPtBackward[PidPions]->SetDirectory(nullptr);
    pidStates.hPtBackward[PidKaons]->SetDirectory(nullptr);
    pidStates.hPtBackward[PidProtons]->SetDirectory(nullptr);

    AxisSpec phiAxis = {gfwMemberCache.phibins, gfwMemberCache.philow, gfwMemberCache.phiup, "#phi"};
    AxisSpec etaAxis = {gfwMemberCache.etabins, -cfgTrackCuts.cfgEtaMax, cfgTrackCuts.cfgEtaMax, "#eta"};
    AxisSpec vtxAxis = {gfwMemberCache.vtxZbins, -cfgEventCuts.cfgZvtxMax, cfgEventCuts.cfgZvtxMax, "Vtx_{z} (cm)"};
    AxisSpec ptAxis = {gfwMemberCache.ptbinning, "#it{p}_{T} GeV/#it{c}"};

    std::string sCentralityEstimator = "FT0C centrality (%)";
    AxisSpec centAxis = {gfwMemberCache.centbinning, sCentralityEstimator.c_str()};

    std::vector<double> nchbinning;
    const double nchskip = (gfwMemberCache.nchup - gfwMemberCache.nchlow) / static_cast<double>(gfwMemberCache.nchbins);
    for (int i = 0; i <= gfwMemberCache.nchbins; ++i) {
      nchbinning.push_back(nchskip * i + gfwMemberCache.nchlow + 0.5);
    }
    AxisSpec nchAxis = {nchbinning, "N_{ch}"};
    AxisSpec t0cAxis = {1000, 0, 10000, "N_{ch} (T0C)"};
    AxisSpec t0aAxis = {300, 0, 30000, "N_{ch} (T0A)"};
    AxisSpec v0aAxis = {800, 0, 80000, "N_{ch} (V0A)"};
    AxisSpec multpvAxis = {600, 0, 600, "N_{ch} (PV)"};
    AxisSpec dcaZAxis = {200, -2, 2, "DCA_{z} (cm)"};
    AxisSpec dcaXYAxis = {200, -0.5, 0.5, "DCA_{xy} (cm)"};
    AxisSpec bsAxis = {gfwMemberCache.nBootstrap, -0.5, gfwMemberCache.nBootstrap - 0.5, "Bootstrap Index"};

    // V0 spectra
    registry.add("analysis/charged/v0AB", "", {HistType::kTProfile3D, {bsAxis, ptAxis, centAxis}});
    registry.add("analysis/charged/v0BA", "", {HistType::kTProfile3D, {bsAxis, ptAxis, centAxis}});
    registry.add("analysis/charged/nchA", "", {HistType::kTProfile3D, {bsAxis, ptAxis, centAxis}});
    registry.add("analysis/charged/nchB", "", {HistType::kTProfile3D, {bsAxis, ptAxis, centAxis}});

    // V02 spectra
    registry.add("analysis/charged/v22npt", "", {HistType::kTProfile3D, {bsAxis, ptAxis, centAxis}});
    registry.add("analysis/charged/nchC", "", {HistType::kTProfile3D, {bsAxis, ptAxis, centAxis}});

    if (cfgUseMultiplicityFracWeights) {
      registry.add("analysis/charged/nchA2pc", "", {HistType::kTProfile3D, {bsAxis, ptAxis, centAxis}});
      registry.add("analysis/charged/nchB2pc", "", {HistType::kTProfile3D, {bsAxis, ptAxis, centAxis}});
      registry.add("analysis/charged/nchC3pc", "", {HistType::kTProfile3D, {bsAxis, ptAxis, centAxis}});
    }

    registry.addClone("analysis/charged/", "analysis/pion/");
    registry.addClone("analysis/charged/", "analysis/kaon/");
    registry.addClone("analysis/charged/", "analysis/proton/");

    // Only charged particles
    registry.add("analysis/charged/v22pt", "", {HistType::kTProfile2D, {bsAxis, centAxis}});
    registry.add("analysis/charged/ptA", "", {HistType::kTProfile2D, {bsAxis, centAxis}});
    registry.add("analysis/charged/ptB", "", {HistType::kTProfile2D, {bsAxis, centAxis}});
    registry.add("analysis/charged/ptAB", "", {HistType::kTProfile2D, {bsAxis, centAxis}});
    registry.add("analysis/charged/ptC", "", {HistType::kTProfile2D, {bsAxis, centAxis}});
    registry.add("analysis/charged/v22", "", {HistType::kTProfile2D, {bsAxis, centAxis}});
    registry.add("analysis/charged/v24", "", {HistType::kTProfile2D, {bsAxis, centAxis}});

    if (cfgUseMultiplicityFracWeights) {
      registry.add("analysis/charged/ptA2pc", "", {HistType::kTProfile2D, {bsAxis, centAxis}});
      registry.add("analysis/charged/ptB2pc", "", {HistType::kTProfile2D, {bsAxis, centAxis}});
      registry.add("analysis/charged/ptC3pc", "", {HistType::kTProfile2D, {bsAxis, centAxis}});
      registry.add("analysis/charged/v223pc", "", {HistType::kTProfile2D, {bsAxis, centAxis}});
      registry.add("analysis/charged/v224pc", "", {HistType::kTProfile2D, {bsAxis, centAxis}});
    }

    ccdb->setURL("http://alice-ccdb.cern.ch");
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();

    int64_t now = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
    ccdb->setCreatedNotAfter(now);

    int ptbins = gfwMemberCache.ptbinning.size() - 1;
    fSecondAxis = std::make_unique<TAxis>(ptbins, gfwMemberCache.ptbinning.data());

    // QA histograms
    registry.add("trackQA/before/phi_eta_vtxZ", "", {HistType::kTH3D, {phiAxis, etaAxis, vtxAxis}});
    registry.add("trackQA/before/pt_dcaXY_dcaZ", "", {HistType::kTH3D, {ptAxis, dcaXYAxis, dcaZAxis}});
    registry.add("trackQA/before/nch_pt", "#it{p}_{T} vs multiplicity; N_{ch}; #it{p}_{T}", {HistType::kTH2D, {nchAxis, ptAxis}});
    registry.add("trackQA/after/pt_ref", "", {HistType::kTH1D, {{100, gfwMemberCache.ptreflow, gfwMemberCache.ptrefup}}});
    registry.add("trackQA/after/pt_poi", "", {HistType::kTH1D, {{100, gfwMemberCache.ptpoilow, gfwMemberCache.ptpoiup}}});
    registry.add("trackQA/before/chi2prTPCcls", "#chi^{2}/cluster for the TPC track segment; #chi^{2}/TPC cluster", {HistType::kTH1D, {{100, 0., 5.}}});
    registry.add("trackQA/before/chi2prITScls", "#chi^{2}/cluster for the ITS track; #chi^{2}/ITS cluster", {HistType::kTH1D, {{100, 0., 50.}}});
    registry.add("trackQA/before/nTPCClusters_nTPCCrossedRows_pt", "Number of found TPC clusters and crossed rows; TPC N_{cls}; TPC X-rows; #it{p}_{T} (GeV/#it{c})", {HistType::kTH3D, {{120, 40, 160}, {120, 40, 160}, ptAxis}});
    registry.add("trackQA/before/nITSClusters", "Number of found ITS clusters; ITS N_{cls}; Counts", {HistType::kTH1D, {{100, 0, 20}}});
    registry.addClone("trackQA/before/", "trackQA/after/");

    registry.add("eventQA/before/globalTracks_centT0C", "", {HistType::kTH2D, {centAxis, nchAxis}});
    registry.add("eventQA/before/PVTracks_centT0C", "", {HistType::kTH2D, {centAxis, multpvAxis}});
    registry.add("eventQA/before/multT0C_centT0C", "", {HistType::kTH2D, {centAxis, t0cAxis}});

    registry.add("eventQA/before/centT0M_centT0C", "", {HistType::kTH2D, {centAxis, centAxis}});
    registry.add("eventQA/before/centV0A_centT0C", "", {HistType::kTH2D, {centAxis, centAxis}});
    registry.add("eventQA/before/centGlobal_centT0C", "", {HistType::kTH2D, {centAxis, centAxis}});
    registry.add("eventQA/before/centNTPV_centT0C", "", {HistType::kTH2D, {centAxis, centAxis}});
    registry.add("eventQA/before/centMFT_centT0C", "", {HistType::kTH2D, {centAxis, centAxis}});

    registry.add("eventQA/before/globalTracks_PVTracks", "", {HistType::kTH2D, {multpvAxis, nchAxis}});
    registry.add("eventQA/before/globalTracks_multT0A", "", {HistType::kTH2D, {t0aAxis, nchAxis}});
    registry.add("eventQA/before/globalTracks_multV0A", "", {HistType::kTH2D, {v0aAxis, nchAxis}});
    registry.add("eventQA/before/multV0A_multT0A", "", {HistType::kTH2D, {t0aAxis, v0aAxis}});

    registry.add("eventQA/before/multiplicity", "", {HistType::kTH1D, {nchAxis}});
    registry.add("eventQA/before/centrality", "", {HistType::kTH1D, {centAxis}});
    registry.addClone("eventQA/before/", "eventQA/after/");

    // Event selection histograms
    registry.add("eventQA/eventSel", "Number of Events;; Counts", {HistType::kTH1D, {{15, 0.5, 15.5}}});
    registry.get<TH1>(HIST("eventQA/eventSel"))->GetXaxis()->SetBinLabel(kFilteredEvent, "Filtered event");
    registry.get<TH1>(HIST("eventQA/eventSel"))->GetXaxis()->SetBinLabel(kSel8, "sel8");
    registry.get<TH1>(HIST("eventQA/eventSel"))->GetXaxis()->SetBinLabel(kOccupancy, "occupancy");
    registry.get<TH1>(HIST("eventQA/eventSel"))->GetXaxis()->SetBinLabel(kTVXinTRD, "kTVXinTRD");
    registry.get<TH1>(HIST("eventQA/eventSel"))->GetXaxis()->SetBinLabel(kNoSameBunchPileup, "kNoSameBunchPileup");
    registry.get<TH1>(HIST("eventQA/eventSel"))->GetXaxis()->SetBinLabel(kIsGoodZvtxFT0vsPV, "kIsGoodZvtxFT0vsPV");
    registry.get<TH1>(HIST("eventQA/eventSel"))->GetXaxis()->SetBinLabel(kNoCollInTimeRangeStandard, "kNoCollInTimeRangeStandard");
    registry.get<TH1>(HIST("eventQA/eventSel"))->GetXaxis()->SetBinLabel(kNoCollInRofStandard, "kNoCollInRofStandard");
    registry.get<TH1>(HIST("eventQA/eventSel"))->GetXaxis()->SetBinLabel(kNoHighMultCollInPrevRof, "kNoHighMultCollInPrevRof");
    registry.get<TH1>(HIST("eventQA/eventSel"))->GetXaxis()->SetBinLabel(kNoTimeFrameBorder, "kNoTimeFrameBorder");
    registry.get<TH1>(HIST("eventQA/eventSel"))->GetXaxis()->SetBinLabel(kNoITSROFrameBorder, "kNoITSROFrameBorder");
    registry.get<TH1>(HIST("eventQA/eventSel"))->GetXaxis()->SetBinLabel(kIsVertexITSTPC, "kIsVertexITSTPC");
    registry.get<TH1>(HIST("eventQA/eventSel"))->GetXaxis()->SetBinLabel(kIsGoodITSLayersAll, "kIsGoodITSLayersAll");
    registry.get<TH1>(HIST("eventQA/eventSel"))->GetXaxis()->SetBinLabel(kMultCuts, "after Mult cuts");
    registry.get<TH1>(HIST("eventQA/eventSel"))->GetXaxis()->SetBinLabel(kTrackCent, "has track + within cent");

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
    fGFW->CreateRegions();
    auto* oba = new TObjArray();
    oba->SetOwner(kTRUE);
    addConfigObjectsToObjArray(oba, corrconfigs);
    LOGF(info, "Number of correlators: %d", oba->GetEntries());
    delete oba;

    if (cfgConsistentEventFlag != 0) {
      posRegionIndex = [&]() {
        auto begin = cfgRegions->GetNames().begin();
        auto end = cfgRegions->GetNames().end();
        auto it = std::find(begin, end, "refP");
        return (it != end) ? std::distance(begin, it) : -1;
      }();
      negRegionIndex = [&]() {
        auto begin = cfgRegions->GetNames().begin();
        auto end = cfgRegions->GetNames().end();
        auto it = std::find(begin, end, "refN");
        return (it != end) ? std::distance(begin, it) : -1;
      }();
      fullRegionIndex = [&]() {
        auto begin = cfgRegions->GetNames().begin();
        auto end = cfgRegions->GetNames().end();
        auto it = std::find(begin, end, "refFull");
        return (it != end) ? std::distance(begin, it) : -1;
      }();
      midRegionIndex = [&]() {
        auto begin = cfgRegions->GetNames().begin();
        auto end = cfgRegions->GetNames().end();
        auto it = std::find(begin, end, "refMid");
        return (it != end) ? std::distance(begin, it) : -1;
      }();
    }

    if (cfgUseAdditionalEventCut) {
      fMultPVCutLow = std::make_unique<TF1>("fMultPVCutLow", cfgMultCorrCuts.cfgMultCorrLowCutFunction->c_str(), 0, 100);
      fMultPVCutLow->SetParameters(gfwMemberCache.multPVCorrCutPars.data());
      fMultPVCutHigh = std::make_unique<TF1>("fMultPVCutHigh", cfgMultCorrCuts.cfgMultCorrHighCutFunction->c_str(), 0, 100);
      fMultPVCutHigh->SetParameters(gfwMemberCache.multPVCorrCutPars.data());
      fMultCutLow = std::make_unique<TF1>("fMultCutLow", cfgMultCorrCuts.cfgMultCorrLowCutFunction->c_str(), 0, 100);
      fMultCutLow->SetParameters(gfwMemberCache.multGlobalCorrCutPars.data());
      fMultCutHigh = std::make_unique<TF1>("fMultCutHigh", cfgMultCorrCuts.cfgMultCorrHighCutFunction->c_str(), 0, 100);
      fMultCutHigh->SetParameters(gfwMemberCache.multGlobalCorrCutPars.data());
      fMultPVGlobalCutHigh = std::make_unique<TF1>("fMultPVGlobalCutHigh", cfgMultCorrCuts.cfgMultGlobalPVCorrCutFunction->c_str(), 0, nchbinning.back());
      fMultPVGlobalCutHigh->SetParameters(gfwMemberCache.multGlobalPVCorrCutPars.data());
    }
    // Set DCAxy cut
    fPtDepDCAxy = std::make_unique<TF1>("ptDepDCAxy", Form("[0]*%s", cfgTrackCuts.cfgDCAxy->c_str()), 0.001, 100);
    fPtDepDCAxy->SetParameter(0, cfgTrackCuts.cfgDCAxyNSigma);
  }

  static constexpr std::array<std::string_view, 2> FillTimeName = {"before/", "after/"};
  enum QAFillTime {
    kBefore,
    kAfter
  };

  void addConfigObjectsToObjArray(TObjArray* oba, const std::vector<GFW::CorrConfig>& configs)
  {
    for (auto it = configs.begin(); it != configs.end(); ++it) {
      if (it->pTDif) {
        std::string suffix = "_ptDiff";
        for (auto i = 0; i < fSecondAxis->GetNbins(); ++i) {
          std::string index = Form("_pt_%i", i + 1);
          oba->Add(new TNamed(it->Head + index, it->Head + suffix));
        }
      } else {
        oba->Add(new TNamed(it->Head.c_str(), it->Head.c_str()));
      }
    }
  }

  template <typename TTrack>
  int getNsigmaPID(TTrack const& track)
  {
    int pid = -1; // -1 = not identified, 1 = pion, 2 = kaon, 3 = proton
    bool isPion = false, isKaon = false, isProton = false;
    bool isDetectedPion = false;
    bool isDetectedKaon = false;
    bool isDetectedProton = false;
    bool isTofPion = false;
    bool isTofKaon = false;
    bool isTofProton = false;
    if constexpr (requires { track.trackSel(); }) {
      // Nominal TPC bits start at kTpcPi and nominal TOF bits at kTofPi. One window is PidWindowBits wide.
      const auto shift = static_cast<unsigned int>(derivedPidWindow * aod::gfwtrack::PidWindowBits);
      const uint64_t trackSel = track.trackSel();
      isDetectedPion = (trackSel & (static_cast<uint64_t>(aod::gfwtrack::kTpcPi) << shift)) != 0;
      isDetectedKaon = (trackSel & (static_cast<uint64_t>(aod::gfwtrack::kTpcKa) << shift)) != 0;
      isDetectedProton = (trackSel & (static_cast<uint64_t>(aod::gfwtrack::kTpcPr) << shift)) != 0;
      isTofPion = (trackSel & (static_cast<uint64_t>(aod::gfwtrack::kTofPi) << shift)) != 0;
      isTofKaon = (trackSel & (static_cast<uint64_t>(aod::gfwtrack::kTofKa) << shift)) != 0;
      isTofProton = (trackSel & (static_cast<uint64_t>(aod::gfwtrack::kTofPr) << shift)) != 0;
    } else if constexpr (requires { track.tpcNSigmaPi(); track.tofNSigmaPi(); }) {
      const std::array<float, 3> nSigmaTPC = {track.tpcNSigmaPi(), track.tpcNSigmaKa(), track.tpcNSigmaPr()};
      const std::array<float, 3> nSigmaTOF = {track.tofNSigmaPi(), track.tofNSigmaKa(), track.tofNSigmaPr()};
      constexpr bool HasItsResponse = requires {
        track.itsClusterSizes();
        track.p();
      };
      if (cfgUseHighPurityPID && track.pt() > cfgHighPurityPtMin) {
        const bool isHighPurityPion = nSigmaTPC[IndPionUp] < pidStates.highPurityTpcNsigmaCut[IndPionUp] && nSigmaTPC[IndPionUp] > pidStates.highPurityTpcNsigmaCut[IndPionLow] && nSigmaTOF[IndPionUp] < pidStates.highPurityTofNsigmaCut[IndPionUp] && nSigmaTOF[IndPionUp] > pidStates.highPurityTofNsigmaCut[IndPionLow];
        const bool isHighPurityKaon = nSigmaTPC[IndKaonUp] < pidStates.highPurityTpcNsigmaCut[IndKaonUp] && nSigmaTPC[IndKaonUp] > pidStates.highPurityTpcNsigmaCut[IndKaonLow] && nSigmaTOF[IndKaonUp] < pidStates.highPurityTofNsigmaCut[IndKaonUp] && nSigmaTOF[IndKaonUp] > pidStates.highPurityTofNsigmaCut[IndKaonLow];
        const bool isHighPurityProton = nSigmaTPC[IndProtonUp] < pidStates.highPurityTpcNsigmaCut[IndProtonUp] && nSigmaTPC[IndProtonUp] > pidStates.highPurityTpcNsigmaCut[IndProtonLow] && nSigmaTOF[IndProtonUp] < pidStates.highPurityTofNsigmaCut[IndProtonUp] && nSigmaTOF[IndProtonUp] > pidStates.highPurityTofNsigmaCut[IndProtonLow];
        if (isHighPurityPion) {
          return PidPions;
        }
        if (isHighPurityKaon) {
          return PidKaons;
        }
        if (isHighPurityProton) {
          return PidProtons;
        }
        return -1;
      }
      std::array<float, 3> nSigmaITS{};
      if constexpr (HasItsResponse) {
        nSigmaITS = {pidStates.itsResponse.nSigmaITS<o2::track::PID::Pion>(track), pidStates.itsResponse.nSigmaITS<o2::track::PID::Kaon>(track), pidStates.itsResponse.nSigmaITS<o2::track::PID::Proton>(track)};
      }
      const bool useItsPid = cfgUseItsPID && HasItsResponse;
      const std::array<float, 3> nSigmaToUse = useItsPid ? nSigmaITS : nSigmaTPC;
      const std::array<float, 6> detectorNsigmaCut = useItsPid ? pidStates.itsNsigmaCut : pidStates.tpcNsigmaCut;
      isDetectedPion = nSigmaToUse[IndPionUp] < detectorNsigmaCut[IndPionUp] && nSigmaToUse[IndPionUp] > detectorNsigmaCut[IndPionLow];
      isDetectedKaon = nSigmaToUse[IndKaonUp] < detectorNsigmaCut[IndKaonUp] && nSigmaToUse[IndKaonUp] > detectorNsigmaCut[IndKaonLow];
      isDetectedProton = nSigmaToUse[IndProtonUp] < detectorNsigmaCut[IndProtonUp] && nSigmaToUse[IndProtonUp] > detectorNsigmaCut[IndProtonLow];
      isTofPion = nSigmaTOF[IndPionUp] < pidStates.tofNsigmaCut[IndPionUp] && nSigmaTOF[IndPionUp] > pidStates.tofNsigmaCut[IndPionLow];
      isTofKaon = nSigmaTOF[IndKaonUp] < pidStates.tofNsigmaCut[IndKaonUp] && nSigmaTOF[IndKaonUp] > pidStates.tofNsigmaCut[IndKaonLow];
      isTofProton = nSigmaTOF[IndProtonUp] < pidStates.tofNsigmaCut[IndProtonUp] && nSigmaTOF[IndProtonUp] > pidStates.tofNsigmaCut[IndProtonLow];
    } else {
      return -1;
    }

    if constexpr (requires { track.hasTOF(); }) {
      if (track.pt() > cfgTofPtCut && !track.hasTOF()) {
        return -1;
      }
      if (track.pt() > cfgTofPtCut && track.hasTOF()) {
        isPion = isTofPion && isDetectedPion;
        isKaon = isTofKaon && isDetectedKaon;
        isProton = isTofProton && isDetectedProton;
      } else {
        isPion = isDetectedPion;
        isKaon = isDetectedKaon;
        isProton = isDetectedProton;
      }
    } else {
      return -1;
    }

    if ((isPion && isKaon) || (isPion && isProton) || (isKaon && isProton)) {
      return -1; // more than one particle satisfy the criteria
    }

    if (isPion) {
      pid = PidPions;
    } else if (isKaon) {
      pid = PidKaons;
    } else if (isProton) {
      pid = PidProtons;
    } else {
      return -1; // no particle satisfies the criteria
    }

    return pid; // -1 = not identified, 1 = pion, 2 = kaon, 3 = proton
  }

  void loadCorrections(aod::BCsWithTimestamps::iterator const& bc)
  {
    uint64_t timestamp = bc.timestamp();
    if (cfg.correctionsLoaded) {
      return;
    }
    if (!cfgAcceptance.value.empty()) {
      cfg.mAcceptance = ccdb->getForTimeStamp<GFWWeights>(cfgAcceptance.value, timestamp);
    }
    if (!cfgEfficiency.value.empty()) {
      if (cfgPIDEfficiency) {
        const std::array<std::string, 4> pidStrings = {"ch", "pi", "ka", "pr"};
        for (int i = 0; i < PidTotal; i++) {

          cfg.mEfficiency[i] = ccdb->getForTimeStamp<TH1D>(cfgEfficiency.value + pidStrings[i], timestamp);
          if (cfg.mEfficiency[i] == nullptr) {
            LOGF(fatal, "Could not load PID efficiency histogram from %s", (cfgEfficiency.value + pidStrings[i]).c_str());
          }
          LOGF(info, "Loaded PID efficiency histogram from %s (%p)", (cfgEfficiency.value + pidStrings[i]).c_str(), static_cast<void*>(cfg.mEfficiency[i]));
        }
      } else {
        cfg.mEfficiency[PidCharged] = ccdb->getForTimeStamp<TH1D>(cfgEfficiency.value, timestamp);
        if (cfg.mEfficiency[PidCharged] == nullptr) {
          LOGF(fatal, "Could not load efficiency histogram from %s", cfgEfficiency.value.c_str());
        }
        LOGF(info, "Loaded efficiency histogram from %s (%p)", cfgEfficiency.value.c_str(), static_cast<void*>(cfg.mEfficiency[PidCharged]));
      }
    }
    cfg.correctionsLoaded = true;
  }

  void loadCorrections(int runnumber)
  {
    if (cfg.correctionsLoaded) {
      return;
    }
    if (!cfgAcceptance.value.empty()) {
      cfg.mAcceptance = ccdb->getForRun<GFWWeights>(cfgAcceptance.value, runnumber);
    }
    if (!cfgEfficiency.value.empty()) {
      if (cfgPIDEfficiency) {
        const std::array<std::string, 4> pidStrings = {"ch", "pi", "ka", "pr"};
        for (int i = 0; i < PidTotal; i++) {
          cfg.mEfficiency[i] = ccdb->getForRun<TH1D>(cfgEfficiency.value + pidStrings[i], runnumber);
          if (cfg.mEfficiency[i] == nullptr) {
            LOGF(fatal, "Could not load PID efficiency histogram from %s", (cfgEfficiency.value + pidStrings[i]).c_str());
          }
          LOGF(info, "Loaded PID efficiency histogram from %s (%p)", (cfgEfficiency.value + pidStrings[i]).c_str(), static_cast<void*>(cfg.mEfficiency[i]));
        }
      } else {
        cfg.mEfficiency[PidCharged] = ccdb->getForRun<TH1D>(cfgEfficiency.value, runnumber);
        if (cfg.mEfficiency[PidCharged] == nullptr) {
          LOGF(fatal, "Could not load efficiency histogram from %s", cfgEfficiency.value.c_str());
        }
        LOGF(info, "Loaded efficiency histogram from %s (%p)", cfgEfficiency.value.c_str(), static_cast<void*>(cfg.mEfficiency[PidCharged]));
      }
    }
    cfg.correctionsLoaded = true;
  }

  // JWeights, filled by jflucWeightsLoader from a local file or CCDB, stores the same
  // correction used by flowJSPCAnalysis: acceptance is 1/weightNUA and efficiency is weightEff.
  template <typename TTrack>
  double getJTrackAcceptance(TTrack const& track)
  {
    double wacc = 1;
    if constexpr (requires { track.weightNUA(); }) {
      const double nua = track.weightNUA();
      wacc = (nua == 0.) ? 1. : 1. / nua;
    }
    return wacc;
  }

  template <typename TTrack>
  double getJTrackEfficiency(TTrack const& track)
  {
    double eff = 1.;
    if constexpr (requires { track.weightEff(); }) {
      eff = track.weightEff();
    }
    return eff;
  }

  template <typename TTrack>
  double getAcceptance(TTrack const& track, const double& vtxz)
  {
    if constexpr (requires { track.weightNUA(); }) {
      return getJTrackAcceptance(track);
    } else {
      double wacc = 1;
      if (cfg.mAcceptance) {
        wacc = cfg.mAcceptance->getNUA(track.phi(), track.eta(), vtxz);
      }
      return wacc;
    }
  }

  template <typename TTrack>
  double getEfficiency(TTrack const& track, const int& pid = PidCharged)
  {
    if constexpr (requires { track.weightEff(); }) {
      const double eff = getJTrackEfficiency(track);
      if (eff == 0.) {
        return -1.;
      }
      return eff;
    } else {
      double eff = 1.;
      if (cfg.mEfficiency[pid]) {
        eff = cfg.mEfficiency[pid]->GetBinContent(cfg.mEfficiency[pid]->FindBin(track.pt()));
      }
      if (eff == 0) {
        return -1.;
      }
      return 1. / eff;
    }
  }

  template <typename TCollision>
  bool eventSelected(TCollision const& collision, const int& multTrk, const float& centrality)
  {
    if (cfgEventCutFlags.cfgTVXinTRD) {
      if (collision.alias_bit(::kTVXinTRD)) {
        // TRD triggered
        // "CMTVX-B-NOPF-TRD,minbias_TVX"
        return 0;
      }
      registry.fill(HIST("eventQA/eventSel"), kTVXinTRD);
    }
    if (cfgEventCutFlags.cfgNoSameBunchPileupCut) {
      if (!collision.selection_bit(o2::aod::evsel::kNoSameBunchPileup)) {
        // rejects collisions which are associated with the same "found-by-T0" bunch crossing
        // https://indico.cern.ch/event/1396220/#1-event-selection-with-its-rof
        return 0;
      }
      registry.fill(HIST("eventQA/eventSel"), kNoSameBunchPileup);
    }
    if (cfgEventCutFlags.cfgIsGoodZvtxFT0vsPV) {
      if (!collision.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV)) {
        // removes collisions with large differences between z of PV by tracks and z of PV from FT0 A-C time difference
        // use this cut at low multiplicities with caution
        return 0;
      }
      registry.fill(HIST("eventQA/eventSel"), kIsGoodZvtxFT0vsPV);
    }
    if (cfgEventCutFlags.cfgNoCollInTimeRangeStandard) {
      if (!collision.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStandard)) {
        //  Rejection of the collisions which have other events nearby
        return 0;
      }
      registry.fill(HIST("eventQA/eventSel"), kNoCollInTimeRangeStandard);
    }

    if (cfgEventCutFlags.cfgNoCollInRofStandard) {
      if (!collision.selection_bit(o2::aod::evsel::kNoCollInRofStandard)) {
        //  Rejection of the collisions which have other events nearby
        return 0;
      }
      registry.fill(HIST("eventQA/eventSel"), kNoCollInRofStandard);
    }

    if (cfgEventCutFlags.cfgNoHighMultCollInPrevRof) {
      if (!collision.selection_bit(o2::aod::evsel::kNoHighMultCollInPrevRof)) {
        //  Rejection of the collisions which have other events nearby
        return 0;
      }
      registry.fill(HIST("eventQA/eventSel"), kNoHighMultCollInPrevRof);
    }

    if (cfgEventCutFlags.cfgIsVertexITSTPC) {
      if (!collision.selection_bit(o2::aod::evsel::kIsVertexITSTPC)) {
        // selects collisions with at least one ITS-TPC track, and thus rejects vertices built from ITS-only tracks
        return 0;
      }
      registry.fill(HIST("eventQA/eventSel"), kIsVertexITSTPC);
    }

    if (cfgEventCutFlags.cfgIsGoodITSLayersAll) {
      if (!collision.selection_bit(o2::aod::evsel::kIsGoodITSLayersAll)) {
        return 0;
      }
      registry.fill(HIST("eventQA/eventSel"), kIsGoodITSLayersAll);
    }

    if (cfgEventCutFlags.cfgNoTimeFrameBorder) {
      if (!collision.selection_bit(o2::aod::evsel::kNoTimeFrameBorder)) {
        return 0;
      }
      registry.fill(HIST("eventQA/eventSel"), kNoTimeFrameBorder);
    }

    if (cfgEventCutFlags.cfgNoITSROFrameBorder) {
      if (!collision.selection_bit(o2::aod::evsel::kNoITSROFrameBorder)) {
        return 0;
      }
      registry.fill(HIST("eventQA/eventSel"), kNoITSROFrameBorder);
    }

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
    auto multNTracksPV = collision.multNTracksPV();

    if (vtxz > gfwMemberCache.vtxZup || vtxz < gfwMemberCache.vtxZlow) {
      return 0;
    }

    if (cfgMultCut) {
      if (multNTracksPV < fMultPVCutLow->Eval(centrality)) {
        return 0;
      }
      if (multNTracksPV > fMultPVCutHigh->Eval(centrality)) {
        return 0;
      }
      if (multTrk < fMultCutLow->Eval(centrality)) {
        return 0;
      }
      if (multTrk > fMultCutHigh->Eval(centrality)) {
        return 0;
      }
      if (multTrk > fMultPVGlobalCutHigh->Eval(collision.multNTracksPV())) {
        return 0;
      }
      registry.fill(HIST("eventQA/eventSel"), kMultCuts);
    }
    return 1;
  }

  // Define the data type
  enum DataType {
    kReco,
    kGen
  };

  int getPIDIndex(const std::string& corrconfig)
  {
    if (!boost::ifind_first(corrconfig, "pi").empty()) {
      return PidPions;
    }
    if (!boost::ifind_first(corrconfig, "ka").empty()) {
      return PidKaons;
    }
    if (!boost::ifind_first(corrconfig, "pr").empty()) {
      return PidProtons;
    }
    return PidCharged;
  }

  template <DataType dt>
  void fillOutputContainers(const float& centmult)
  {
    constexpr double Threshold = 1.01;
    constexpr double MinDnxAB = 1e-8; // skip events with vanishing V22 weight

    int bootstrap = fRndm->Integer(gfwMemberCache.nBootstrap);
    // Calculate V02
    if (cfgUseV02) {
      double v22npt = 0;
      double ptMeanMid = pidStates.hPtMid[PidCharged]->GetMean();
      double ptFractionMid = 0.;
      double dnxAB = fGFW->Calculate(corrconfigs.at(0), 0, kTRUE).real();   // V22 weight for AB
      double dnxABAB = fGFW->Calculate(corrconfigs.at(1), 0, kTRUE).real(); // V22 weight for ABAB

      // Check if the V22 weight is valid
      const bool validAB = dnxAB >= MinDnxAB;
      const bool validABAB = dnxABAB >= MinDnxAB;
      const double valAB = validAB ? fGFW->Calculate(corrconfigs.at(0), 0, kFALSE).real() / dnxAB : 0.;
      const double valABAB = validABAB ? fGFW->Calculate(corrconfigs.at(1), 0, kFALSE).real() / dnxABAB : 0.;
      const bool acceptAB = validAB && std::isfinite(valAB) && std::abs(valAB) <= Threshold;
      const bool acceptABAB = validABAB && std::isfinite(valABAB) && std::abs(valABAB) <= Threshold;
      if (acceptAB && acceptABAB) {
        double v22pt = valAB * ptMeanMid;
        double weightAB = (cfgUseMultiplicityFlowWeights) ? dnxAB : 1.0;
        double weightABAB = (cfgUseMultiplicityFlowWeights) ? dnxABAB : 1.0;
        double weightC = 1.0;
        // Calculate V02 for each particle type
        for (int pid = 0; pid < PidTotal; pid++) {
          int normIndex = (cfgNormalizeByCharged) ? PidCharged : pid;
          if (!(pidStates.hPtMid[normIndex]->Integral() > 0)) {
            continue; // Mid pT distribution is not defined
          }
          if (cfgUseMultiplicityFracWeights) {
            weightC = pidStates.hPtMid[PidCharged]->Integral(); // Mean pt/npt C weight
          }
          for (int i = 1; i <= fSecondAxis->GetNbins(); i++) {
            ptFractionMid = pidStates.hPtMid[pid]->GetBinContent(i) / pidStates.hPtMid[normIndex]->Integral();
            v22npt = valAB * ptFractionMid;

            switch (pid) {
              case PidCharged:
                registry.fill(HIST("analysis/charged/v22npt"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, v22npt, weightC * weightAB);
                registry.fill(HIST("analysis/charged/nchC"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, ptFractionMid, weightC);
                if (cfgUseMultiplicityFracWeights) {
                  registry.fill(HIST("analysis/charged/nchC3pc"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, ptFractionMid, weightC * weightAB);
                }
                break;
              case PidPions:
                registry.fill(HIST("analysis/pion/v22npt"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, v22npt, weightC * weightAB);
                registry.fill(HIST("analysis/pion/nchC"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, ptFractionMid, weightC);
                if (cfgUseMultiplicityFracWeights) {
                  registry.fill(HIST("analysis/pion/nchC3pc"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, ptFractionMid, weightC * weightAB);
                }
                break;
              case PidKaons:
                registry.fill(HIST("analysis/kaon/v22npt"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, v22npt, weightC * weightAB);
                registry.fill(HIST("analysis/kaon/nchC"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, ptFractionMid, weightC);
                if (cfgUseMultiplicityFracWeights) {
                  registry.fill(HIST("analysis/kaon/nchC3pc"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, ptFractionMid, weightC * weightAB);
                }
                break;
              case PidProtons:
                registry.fill(HIST("analysis/proton/v22npt"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, v22npt, weightC * weightAB);
                registry.fill(HIST("analysis/proton/nchC"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, ptFractionMid, weightC);
                if (cfgUseMultiplicityFracWeights) {
                  registry.fill(HIST("analysis/proton/nchC3pc"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, ptFractionMid, weightC * weightAB);
                }
                break;
              default:
                break;
            }
          }
        }

        // Calculate NCv22pt
        if (cfgUseMultiplicityFracWeights) {
          weightC = pidStates.hPtMid[PidCharged]->Integral();
        }

        registry.fill(HIST("analysis/charged/v22pt"), bootstrap, centmult, v22pt, weightC * weightAB);
        registry.fill(HIST("analysis/charged/v22"), bootstrap, centmult, valAB, weightAB);
        registry.fill(HIST("analysis/charged/v24"), bootstrap, centmult, valABAB, weightABAB);
        registry.fill(HIST("analysis/charged/ptC"), bootstrap, centmult, ptMeanMid, weightC);
        if (cfgUseMultiplicityFracWeights) {
          registry.fill(HIST("analysis/charged/v223pc"), bootstrap, centmult, valAB, weightC * weightAB);
          registry.fill(HIST("analysis/charged/v224pc"), bootstrap, centmult, valAB, weightABAB);
          registry.fill(HIST("analysis/charged/ptC3pc"), bootstrap, centmult, ptMeanMid, weightC * weightAB);
        }
      }
    } // End of V02

    // Calculate V0
    if (cfgUseV0) {
      double v0corrAB = 0;
      double v0corrBA = 0;
      double ptMeanForward = pidStates.hPtForward[PidCharged]->GetMean();
      double ptMeanBackward = pidStates.hPtBackward[PidCharged]->GetMean();
      double ptFractionForward = 0.;
      double ptFractionBackward = 0.;
      double weightA = 1.0;
      double weightB = 1.0;
      for (int pid = 0; pid < PidTotal; pid++) {
        int normIndex = (cfgNormalizeByCharged) ? PidCharged : pid;
        if (!(pidStates.hPtForward[normIndex]->Integral() > 0) || !(pidStates.hPtBackward[normIndex]->Integral() > 0)) {
          continue; // Forward or backward pT distribution is not defined
        }
        if (cfgUseMultiplicityFracWeights) {
          weightA = pidStates.hPtForward[PidCharged]->Integral();
          weightB = pidStates.hPtBackward[PidCharged]->Integral();
        }
        for (int i = 1; i <= fSecondAxis->GetNbins(); i++) {
          ptFractionForward = pidStates.hPtForward[pid]->GetBinContent(i) / pidStates.hPtForward[normIndex]->Integral();
          ptFractionBackward = pidStates.hPtBackward[pid]->GetBinContent(i) / pidStates.hPtBackward[normIndex]->Integral();
          v0corrAB = ptFractionForward * ptMeanBackward;
          v0corrBA = ptFractionBackward * ptMeanForward;
          switch (pid) {
            case PidCharged:
              registry.fill(HIST("analysis/charged/v0AB"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, v0corrAB, weightA * weightB);
              registry.fill(HIST("analysis/charged/v0BA"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, v0corrBA, weightA * weightB);
              registry.fill(HIST("analysis/charged/nchA"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, ptFractionForward, weightA);
              registry.fill(HIST("analysis/charged/nchB"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, ptFractionBackward, weightB);
              if (cfgUseMultiplicityFracWeights) {
                registry.fill(HIST("analysis/charged/nchA2pc"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, ptFractionForward, weightA * weightB);
                registry.fill(HIST("analysis/charged/nchB2pc"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, ptFractionBackward, weightA * weightB);
              }
              break;
            case PidPions:
              registry.fill(HIST("analysis/pion/v0AB"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, v0corrAB, weightA * weightB);
              registry.fill(HIST("analysis/pion/v0BA"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, v0corrBA, weightA * weightB);
              registry.fill(HIST("analysis/pion/nchA"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, ptFractionForward, weightA);
              registry.fill(HIST("analysis/pion/nchB"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, ptFractionBackward, weightB);
              if (cfgUseMultiplicityFracWeights) {
                registry.fill(HIST("analysis/pion/nchA2pc"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, ptFractionForward, weightA * weightB);
                registry.fill(HIST("analysis/pion/nchB2pc"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, ptFractionBackward, weightA * weightB);
              }
              break;
            case PidKaons:
              registry.fill(HIST("analysis/kaon/v0AB"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, v0corrAB, weightA * weightB);
              registry.fill(HIST("analysis/kaon/v0BA"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, v0corrBA, weightA * weightB);
              registry.fill(HIST("analysis/kaon/nchA"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, ptFractionForward, weightA);
              registry.fill(HIST("analysis/kaon/nchB"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, ptFractionBackward, weightB);
              if (cfgUseMultiplicityFracWeights) {
                registry.fill(HIST("analysis/kaon/nchA2pc"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, ptFractionForward, weightA * weightB);
                registry.fill(HIST("analysis/kaon/nchB2pc"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, ptFractionBackward, weightA * weightB);
              }
              break;
            case PidProtons:
              registry.fill(HIST("analysis/proton/v0AB"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, v0corrAB, weightA * weightB);
              registry.fill(HIST("analysis/proton/v0BA"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, v0corrBA, weightA * weightB);
              registry.fill(HIST("analysis/proton/nchA"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, ptFractionForward, weightA);
              registry.fill(HIST("analysis/proton/nchB"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, ptFractionBackward, weightB);
              if (cfgUseMultiplicityFracWeights) {
                registry.fill(HIST("analysis/proton/nchA2pc"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, ptFractionForward, weightA * weightB);
                registry.fill(HIST("analysis/proton/nchB2pc"), bootstrap, fSecondAxis->GetBinCenter(i), centmult, ptFractionBackward, weightA * weightB);
              }
              break;
            default:
              break;
          }
        }
      } // End of PID dependent parts of V0

      // Calculate PID independent parts of V0
      if (cfgUseMultiplicityFracWeights) {
        weightA = pidStates.hPtForward[PidCharged]->Integral();
        weightB = pidStates.hPtBackward[PidCharged]->Integral();
      }
      registry.fill(HIST("analysis/charged/ptA"), bootstrap, centmult, ptMeanForward, weightA);
      registry.fill(HIST("analysis/charged/ptB"), bootstrap, centmult, ptMeanBackward, weightB);
      if (cfgUseMultiplicityFracWeights) {
        registry.fill(HIST("analysis/charged/ptA2pc"), bootstrap, centmult, ptMeanForward, weightA * weightB);
        registry.fill(HIST("analysis/charged/ptB2pc"), bootstrap, centmult, ptMeanBackward, weightA * weightB);
      }
      registry.fill(HIST("analysis/charged/ptAB"), bootstrap, centmult, ptMeanForward * ptMeanBackward, weightA * weightB);

    } // End of V0
  } // End of Filling

  struct XAxis {
    float centrality;
    int64_t multiplicity;
  };

  struct AcceptedTracks {
    int nPos;
    int nNeg;
    int nFull;
    int nMid;
  };

  template <DataType dt, typename TCollision, typename TTracks>
  void processCollision(TCollision const& collision, TTracks const& tracks, const XAxis& xaxis)
  {
    float vtxz = collision.posZ();
    if (tracks.size() < 1) {
      return;
    }
    if (xaxis.centrality >= 0 && (xaxis.centrality < gfwMemberCache.centbinning.front() || xaxis.centrality > gfwMemberCache.centbinning.back())) {
      return;
    }
    if (xaxis.multiplicity < cfgFixedMultMin || xaxis.multiplicity > cfgFixedMultMax) {
      return;
    }
    fGFW->Clear();
    pidStates.hPtMid[PidCharged]->Reset();
    pidStates.hPtMid[PidPions]->Reset();
    pidStates.hPtMid[PidKaons]->Reset();
    pidStates.hPtMid[PidProtons]->Reset();
    pidStates.hPtBackward[PidCharged]->Reset();
    pidStates.hPtBackward[PidPions]->Reset();
    pidStates.hPtBackward[PidKaons]->Reset();
    pidStates.hPtBackward[PidProtons]->Reset();
    pidStates.hPtForward[PidCharged]->Reset();
    pidStates.hPtForward[PidPions]->Reset();
    pidStates.hPtForward[PidKaons]->Reset();
    pidStates.hPtForward[PidProtons]->Reset();

    // Loop over tracks and check if they are accepted
    AcceptedTracks acceptedTracks{.nPos = 0, .nNeg = 0, .nFull = 0, .nMid = 0};
    for (const auto& track : tracks) {
      processTrack(track, vtxz, xaxis.multiplicity, acceptedTracks);
    }
    const auto consistentEventFlag = static_cast<unsigned int>(cfgConsistentEventFlag);
    if ((consistentEventFlag & 1u) != 0u) {
      if (!acceptedTracks.nPos || !acceptedTracks.nNeg) {
        return;
      }
    }
    if ((consistentEventFlag & 2u) != 0u) {
      if (acceptedTracks.nFull < 4) { // o2-linter: disable=magic-number (at least four tracks in full acceptance)
        return;
      }
    }
    if ((consistentEventFlag & 4u) != 0u) {
      if (acceptedTracks.nPos < 2 || acceptedTracks.nNeg < 2) { // o2-linter: disable=magic-number (at least two tracks in each subevent)
        return;
      }
    }
    if ((consistentEventFlag & 8u) != 0u) {
      if (acceptedTracks.nPos < 2 || acceptedTracks.nMid < 2 || acceptedTracks.nNeg < 2) { // o2-linter: disable=magic-number (at least two tracks in all three subevents)
        return;
      }
    }
    // Fill output containers
    fillOutputContainers<dt>(xaxis.centrality);
  }

  template <typename TTrack>
  void fillAcceptedTracks(TTrack const& track, AcceptedTracks& acceptedTracks)
  {
    if (posRegionIndex >= 0 && track.eta() > gfwMemberCache.regions.GetEtaMin()[posRegionIndex] && track.eta() < gfwMemberCache.regions.GetEtaMax()[posRegionIndex]) {
      ++acceptedTracks.nPos;
    }
    if (negRegionIndex >= 0 && track.eta() > gfwMemberCache.regions.GetEtaMin()[negRegionIndex] && track.eta() < gfwMemberCache.regions.GetEtaMax()[negRegionIndex]) {
      ++acceptedTracks.nNeg;
    }
    if (fullRegionIndex >= 0 && track.eta() > gfwMemberCache.regions.GetEtaMin()[fullRegionIndex] && track.eta() < gfwMemberCache.regions.GetEtaMax()[fullRegionIndex]) {
      ++acceptedTracks.nFull;
    }
    if (midRegionIndex >= 0 && track.eta() > gfwMemberCache.regions.GetEtaMin()[midRegionIndex] && track.eta() < gfwMemberCache.regions.GetEtaMax()[midRegionIndex]) {
      ++acceptedTracks.nMid;
    }
  }

  template <typename TTrack>
  bool trackSelected(TTrack const& track)
  {
    if constexpr (requires { track.trackSel(); }) {
      const uint64_t mask = trackBitMask;
      return (track.trackSel() & mask) == mask;
    } else if constexpr (requires { track.dcaXY(); track.tpcNClsCrossedRows(); track.tpcNClsFound(); track.itsNCls(); }) {
      if (cfgUsePVContributor && !track.isPVContributor()) {
        return false;
      }
      if (cfgTrackCuts.cfgDCAxyNSigma && (std::fabs(track.dcaXY()) > fPtDepDCAxy->Eval(track.pt()))) {
        return false;
      }
      return ((track.tpcNClsCrossedRows() >= cfgTrackCuts.cfgNTPCXrows) && (track.tpcNClsFound() >= cfgTrackCuts.cfgNTPCCls) && (track.itsNCls() >= cfgTrackCuts.cfgMinNITSCls));
    } else {
      return true;
    }
  }

  template <typename TCollision>
  float getCentrality(TCollision const& collision)
  {
    switch (cfgCentEstimator) {
      case kCentFT0C:
        return cfgCentralityFactor * collision.centFT0C();
      case kCentFT0CVariant1:
        return cfgCentralityFactor * collision.centFT0CVariant1();
      case kCentFT0M:
        return cfgCentralityFactor * collision.centFT0M();
      case kCentFV0A:
        return cfgCentralityFactor * collision.centFV0A();
      case kCentNTPV:
        return cfgCentralityFactor * collision.centNTPV();
      case kCentNGlobal:
        return cfgCentralityFactor * collision.centNGlobal();
      case kCentMFT:
        return cfgCentralityFactor * collision.centMFT();
      default:
        return cfgCentralityFactor * collision.centFT0C();
    }
  }

  template <typename TTrack>
  inline void processTrack(TTrack const& track, const float& vtxz, const int& multiplicity, AcceptedTracks& acceptedTracks)
  {

    if (cfgFillQA) {
      fillTrackQA<kBefore>(track, vtxz);
      registry.fill(HIST("trackQA/before/nch_pt"), multiplicity, track.pt());
    }

    if (cfgGetNsigmaQA) {
      fillPidQA<kBefore>(track, getNsigmaPID(track));
    }

    if (!trackSelected(track)) {
      return;
    }

    fillGFW<kReco>(track, vtxz);               // Fill GFW
    fillAcceptedTracks(track, acceptedTracks); // Fill accepted tracks
    if (cfgFillQA) {
      fillTrackQA<kAfter>(track, vtxz);
      registry.fill(HIST("trackQA/after/nch_pt"), multiplicity, track.pt());
    }

    if (cfgGetNsigmaQA) {
      fillPidQA<kAfter>(track, getNsigmaPID(track));
    }

    const double weffCh = getEfficiency(track, PidCharged);
    if (weffCh > 0) {
      if (track.eta() > cfgSubeventCuts.cfgEtaSubCMin && track.eta() < cfgSubeventCuts.cfgEtaSubCMax) {
        pidStates.hPtMid[PidCharged]->Fill(track.pt(), weffCh);
      }
      if (track.eta() > cfgSubeventCuts.cfgEtaSubAMin && track.eta() < cfgSubeventCuts.cfgEtaSubAMax) { // add mean pT
        pidStates.hPtBackward[PidCharged]->Fill(track.pt(), weffCh);
      }
      if (track.eta() > cfgSubeventCuts.cfgEtaSubBMin && track.eta() < cfgSubeventCuts.cfgEtaSubBMax) { // add mean pT
        pidStates.hPtForward[PidCharged]->Fill(track.pt(), weffCh);
      }
    }
    // If PID is identified, fill pt spectrum for the corresponding particle
    const int pidInd = getNsigmaPID(track);
    if (pidInd == -1) {
      return;
    }
    const double weffPid = cfgPIDEfficiency ? getEfficiency(track, pidInd) : weffCh;
    if (weffPid <= 0) {
      return;
    }
    if (track.eta() > cfgSubeventCuts.cfgEtaSubCMin && track.eta() < cfgSubeventCuts.cfgEtaSubCMax) {
      pidStates.hPtMid[pidInd]->Fill(track.pt(), weffPid);
    }
    if (track.eta() > cfgSubeventCuts.cfgEtaSubAMin && track.eta() < cfgSubeventCuts.cfgEtaSubAMax) {
      pidStates.hPtBackward[pidInd]->Fill(track.pt(), weffPid);
    }
    if (track.eta() > cfgSubeventCuts.cfgEtaSubBMin && track.eta() < cfgSubeventCuts.cfgEtaSubBMax) {
      pidStates.hPtForward[pidInd]->Fill(track.pt(), weffPid);
    }
  }

  template <DataType dt, typename TTrack>
  inline void fillGFW(TTrack const& track, const double& vtxz)
  {
    int pidInd = getNsigmaPID(track);

    bool withinPtRef = (track.pt() > gfwMemberCache.ptreflow && track.pt() < gfwMemberCache.ptrefup);
    bool withinPtPOI = (track.pt() > gfwMemberCache.ptpoilow && track.pt() < gfwMemberCache.ptpoiup);

    if (!withinPtPOI && !withinPtRef) {
      return;
    }
    double weff = getEfficiency(track, PidCharged);
    if (weff < 0) {
      return;
    }

    double wacc = getAcceptance(track, vtxz);

    if (withinPtRef) {
      fGFW->Fill(track.eta(), fSecondAxis->FindBin(track.pt()) - 1, track.phi(), weff * wacc, 1);
    }
    if (!withinPtPOI || pidInd == -1) {
      return;
    }

    double weffPid = weff;
    if (cfgPIDEfficiency) {
      weffPid = getEfficiency(track, pidInd);
      if (weffPid < 0) {
        return;
      }
    }
    if (pidInd == PidPions) {
      fGFW->Fill(track.eta(), fSecondAxis->FindBin(track.pt()) - 1, track.phi(), weffPid * wacc, PidPions + 1);
    }
    if (pidInd == PidKaons) {
      fGFW->Fill(track.eta(), fSecondAxis->FindBin(track.pt()) - 1, track.phi(), weffPid * wacc, PidKaons + 1);
    }
    if (pidInd == PidProtons) {
      fGFW->Fill(track.eta(), fSecondAxis->FindBin(track.pt()) - 1, track.phi(), weffPid * wacc, PidProtons + 1);
    }
  }

  template <QAFillTime ft, typename TTrack>
  void fillPidDedxQA(TTrack const& track, const int& pid)
  {
    if constexpr (requires { track.tpcSignal(); track.tpcExpSigmaPi(); track.tpcExpSigmaKa(); track.tpcExpSigmaPr(); }) {
      if (!cfgGetdEdx) {
        return;
      }
      if (ft == kBefore || pid == PidPions) {
        const double tpcExpSignalPi = track.tpcSignal() - (track.tpcNSigmaPi() * track.tpcExpSigmaPi());
        registry.fill(HIST("QA_PID/") + HIST(FillTimeName[ft]) + HIST("TpcdEdx_ptwise_pions"), track.pt(), track.tpcSignal(), track.tofNSigmaPi());
        registry.fill(HIST("QA_PID/") + HIST(FillTimeName[ft]) + HIST("ExpTpcdEdx_ptwise_pions"), track.pt(), tpcExpSignalPi, track.tofNSigmaPi());
        registry.fill(HIST("QA_PID/") + HIST(FillTimeName[ft]) + HIST("ExpSigma_ptwise_pions"), track.pt(), track.tpcExpSigmaPi(), track.tofNSigmaPi());
      }
      if (ft == kBefore || pid == PidKaons) {
        const double tpcExpSignalKa = track.tpcSignal() - (track.tpcNSigmaKa() * track.tpcExpSigmaKa());
        registry.fill(HIST("QA_PID/") + HIST(FillTimeName[ft]) + HIST("TpcdEdx_ptwise_kaons"), track.pt(), track.tpcSignal(), track.tofNSigmaKa());
        registry.fill(HIST("QA_PID/") + HIST(FillTimeName[ft]) + HIST("ExpTpcdEdx_ptwise_kaons"), track.pt(), tpcExpSignalKa, track.tofNSigmaKa());
        registry.fill(HIST("QA_PID/") + HIST(FillTimeName[ft]) + HIST("ExpSigma_ptwise_kaons"), track.pt(), track.tpcExpSigmaKa(), track.tofNSigmaKa());
      }
      if (ft == kBefore || pid == PidProtons) {
        const double tpcExpSignalPr = track.tpcSignal() - (track.tpcNSigmaPr() * track.tpcExpSigmaPr());
        registry.fill(HIST("QA_PID/") + HIST(FillTimeName[ft]) + HIST("TpcdEdx_ptwise_protons"), track.pt(), track.tpcSignal(), track.tofNSigmaPr());
        registry.fill(HIST("QA_PID/") + HIST(FillTimeName[ft]) + HIST("ExpTpcdEdx_ptwise_protons"), track.pt(), tpcExpSignalPr, track.tofNSigmaPr());
        registry.fill(HIST("QA_PID/") + HIST(FillTimeName[ft]) + HIST("ExpSigma_ptwise_protons"), track.pt(), track.tpcExpSigmaPr(), track.tofNSigmaPr());
      }
    }
  }

  template <QAFillTime ft, typename TTrack>
  inline void fillPidQA(TTrack const& track, const int& pid)
  {
    // Fill Nsigma QA. The derived tables store PID bits and have no nSigma columns.
    if constexpr (requires { track.tpcNSigmaPi(); track.tofNSigmaPi(); }) {
      if (!cfgUseItsPID) {
        if (ft == kBefore) {
          registry.fill(HIST("QA_PID/") + HIST(FillTimeName[ft]) + HIST("TofTpcNsigma_pions"), track.tpcNSigmaPi(), track.tofNSigmaPi(), track.pt());
          registry.fill(HIST("QA_PID/") + HIST(FillTimeName[ft]) + HIST("TofTpcNsigma_kaons"), track.tpcNSigmaKa(), track.tofNSigmaKa(), track.pt());
          registry.fill(HIST("QA_PID/") + HIST(FillTimeName[ft]) + HIST("TofTpcNsigma_protons"), track.tpcNSigmaPr(), track.tofNSigmaPr(), track.pt());
        } else if (ft == kAfter) {
          if (pid == PidPions) {
            registry.fill(HIST("QA_PID/") + HIST(FillTimeName[ft]) + HIST("TofTpcNsigma_pions"), track.tpcNSigmaPi(), track.tofNSigmaPi(), track.pt());
          }
          if (pid == PidKaons) {
            registry.fill(HIST("QA_PID/") + HIST(FillTimeName[ft]) + HIST("TofTpcNsigma_kaons"), track.tpcNSigmaKa(), track.tofNSigmaKa(), track.pt());
          }
          if (pid == PidProtons) {
            registry.fill(HIST("QA_PID/") + HIST(FillTimeName[ft]) + HIST("TofTpcNsigma_protons"), track.tpcNSigmaPr(), track.tofNSigmaPr(), track.pt());
          }
        }
        fillPidDedxQA<ft>(track, pid);
      }
    }
  }

  template <QAFillTime ft, typename TTrack>
  inline void fillTrackQA(TTrack const& track, const float vtxz)
  {
    double wacc = getAcceptance(track, vtxz);
    registry.fill(HIST("trackQA/") + HIST(FillTimeName[ft]) + HIST("phi_eta_vtxZ"), track.phi(), track.eta(), vtxz, (ft == kAfter) ? wacc : 1.0);

    if constexpr (requires { track.dcaXY(); track.dcaZ(); }) {
      registry.fill(HIST("trackQA/") + HIST(FillTimeName[ft]) + HIST("pt_dcaXY_dcaZ"), track.pt(), track.dcaXY(), track.dcaZ());
    }

    if constexpr (requires { track.tpcChi2NCl(); track.itsChi2NCl(); track.tpcNClsFound(); track.itsNCls(); track.tpcNClsCrossedRows(); }) {
      registry.fill(HIST("trackQA/") + HIST(FillTimeName[ft]) + HIST("chi2prTPCcls"), track.tpcChi2NCl());
      registry.fill(HIST("trackQA/") + HIST(FillTimeName[ft]) + HIST("chi2prITScls"), track.itsChi2NCl());
      registry.fill(HIST("trackQA/") + HIST(FillTimeName[ft]) + HIST("nTPCClusters_nTPCCrossedRows_pt"), track.tpcNClsFound(), track.tpcNClsCrossedRows(), track.pt());
      registry.fill(HIST("trackQA/") + HIST(FillTimeName[ft]) + HIST("nITSClusters"), track.itsNCls());
    }

    if (ft == kAfter) {
      registry.fill(HIST("trackQA/") + HIST(FillTimeName[ft]) + HIST("pt_ref"), track.pt());
      registry.fill(HIST("trackQA/") + HIST(FillTimeName[ft]) + HIST("pt_poi"), track.pt());
    }
  }
  template <QAFillTime ft, typename TCollision>
  inline void fillEventQA(TCollision const& collision, XAxis xaxis)
  {
    if constexpr (framework::has_type_v<aod::cent::CentFT0C, typename TCollision::all_columns>) {
      registry.fill(HIST("eventQA/") + HIST(FillTimeName[ft]) + HIST("globalTracks_centT0C"), collision.centFT0C(), xaxis.multiplicity);
      registry.fill(HIST("eventQA/") + HIST(FillTimeName[ft]) + HIST("PVTracks_centT0C"), collision.centFT0C(), collision.multNTracksPV());
      registry.fill(HIST("eventQA/") + HIST(FillTimeName[ft]) + HIST("multT0C_centT0C"), collision.centFT0C(), collision.multFT0C());
      registry.fill(HIST("eventQA/") + HIST(FillTimeName[ft]) + HIST("centT0M_centT0C"), collision.centFT0C(), collision.centFT0M());
      registry.fill(HIST("eventQA/") + HIST(FillTimeName[ft]) + HIST("centV0A_centT0C"), collision.centFT0C(), collision.centFV0A());
      registry.fill(HIST("eventQA/") + HIST(FillTimeName[ft]) + HIST("centGlobal_centT0C"), collision.centFT0C(), collision.centNGlobal());
      registry.fill(HIST("eventQA/") + HIST(FillTimeName[ft]) + HIST("centNTPV_centT0C"), collision.centFT0C(), collision.centNTPV());
      registry.fill(HIST("eventQA/") + HIST(FillTimeName[ft]) + HIST("centMFT_centT0C"), collision.centFT0C(), collision.centMFT());
    }
    registry.fill(HIST("eventQA/") + HIST(FillTimeName[ft]) + HIST("globalTracks_PVTracks"), collision.multNTracksPV(), xaxis.multiplicity);
    registry.fill(HIST("eventQA/") + HIST(FillTimeName[ft]) + HIST("globalTracks_multT0A"), collision.multFT0A(), xaxis.multiplicity);
    registry.fill(HIST("eventQA/") + HIST(FillTimeName[ft]) + HIST("globalTracks_multV0A"), collision.multFV0A(), xaxis.multiplicity);
    registry.fill(HIST("eventQA/") + HIST(FillTimeName[ft]) + HIST("multV0A_multT0A"), collision.multFT0A(), collision.multFV0A());
  }

  double getTimeSinceStartOfFill(uint64_t, int) { return 0.0; }

  void processData(soa::Filtered<soa::Join<aod::Collisions, aod::EvSels, aod::Mults, aod::CentFT0Cs, aod::CentFT0CVariant1s, aod::CentFT0Ms, aod::CentFV0As, aod::CentNTPVs, aod::CentNGlobals, aod::CentMFTs>>::iterator const& collision, aod::BCsWithTimestamps const&, GFWTracks const& tracks)
  {
    auto bc = collision.bc_as<aod::BCsWithTimestamps>();
    int run = bc.runNumber();
    if (run != lastRun) {
      lastRun = run;
      LOGF(info, "run = %d", run);
    }
    loadCorrections(bc);

    registry.fill(HIST("eventQA/eventSel"), kFilteredEvent);
    if (!collision.sel8()) {
      return;
    }
    registry.fill(HIST("eventQA/eventSel"), kSel8);
    registry.fill(HIST("eventQA/eventSel"), kOccupancy); // Add occupancy selection later

    const XAxis xaxis{.centrality = getCentrality(collision), .multiplicity = tracks.size()};
    if (cfgFillQA) {
      fillEventQA<kBefore>(collision, xaxis);
      registry.fill(HIST("eventQA/before/centrality"), xaxis.centrality);
      registry.fill(HIST("eventQA/before/multiplicity"), xaxis.multiplicity);
    }
    if (cfgUseAdditionalEventCut && !eventSelected(collision, xaxis.multiplicity, xaxis.centrality)) {
      return;
    }
    if (cfgFillQA) {
      fillEventQA<kAfter>(collision, xaxis);
    }

    registry.fill(HIST("eventQA/after/centrality"), xaxis.centrality);
    registry.fill(HIST("eventQA/after/multiplicity"), xaxis.multiplicity);
    processCollision<kReco>(collision, tracks, xaxis);
  }
  PROCESS_SWITCH(FlowGfwV02, processData, "Process analysis for non-derived data", true);

  void processCFDerived(aod::CFCollision const& collision, soa::Filtered<aod::CFTracks> const& tracks)
  {
    int run = collision.runNumber();
    if (run != lastRun) {
      lastRun = run;
      LOGF(info, "run = %d", run);
    }
    loadCorrections(run);
    const XAxis xaxis{.centrality = collision.multiplicity(), .multiplicity = tracks.size()};

    registry.fill(HIST("eventQA/after/centrality"), xaxis.centrality);
    registry.fill(HIST("eventQA/after/multiplicity"), xaxis.multiplicity);

    // processCollision<kReco>(collision, tracks, xaxis);
  }
  PROCESS_SWITCH(FlowGfwV02, processCFDerived, "Process analysis for CF derived data", false);
  void processCFDerivedCorrected(aod::CFCollision const& collision, soa::Filtered<soa::Join<aod::CFTracks, aod::JWeights>> const& tracks)
  {
    int run = collision.runNumber();
    if (run != lastRun) {
      lastRun = run;
      LOGF(info, "run = %d", run);
    }
    const XAxis xaxis{.centrality = collision.multiplicity(), .multiplicity = tracks.size()};
    registry.fill(HIST("eventQA/after/centrality"), xaxis.centrality);
    registry.fill(HIST("eventQA/after/multiplicity"), xaxis.multiplicity);
    processCollision<kReco>(collision, tracks, xaxis);
  }
  PROCESS_SWITCH(FlowGfwV02, processCFDerivedCorrected, "Process CF derived data with JWeights acceptance and efficiency corrections", false);

  void processDerived(aod::GfwCollision const& collision, soa::Filtered<aod::GfwTracks> const& tracks)
  {
    int run = collision.runNumber();
    if (run != lastRun) {
      lastRun = run;
      LOGF(info, "run = %d", run);
    }
    loadCorrections(run);

    if ((collision.eventSel() & eventBitMask) != eventBitMask) {
      return;
    }
    if (std::abs(collision.posZ()) > cfgEventCuts.cfgZvtxMax) {
      return;
    }

    // The producer stores the number of kept tracks in multiplicity, not multNTracksGlobal.
    const XAxis xaxis{.centrality = static_cast<float>(cfgCentralityFactor * collision.centrality()), .multiplicity = static_cast<int64_t>(collision.multiplicity())};
    registry.fill(HIST("eventQA/after/centrality"), xaxis.centrality);
    registry.fill(HIST("eventQA/after/multiplicity"), xaxis.multiplicity);
    processCollision<kReco>(collision, tracks, xaxis);
  }
  PROCESS_SWITCH(FlowGfwV02, processDerived, "Process analysis for GFW derived data", false);

  void processNUADerived(aod::GfwCollision const& collision, soa::Filtered<aod::GfwTracks> const& tracks)
  {
    if ((collision.eventSel() & eventBitMask) != eventBitMask) {
      return;
    }
    if (std::abs(collision.posZ()) > cfgEventCuts.cfgZvtxMax) {
      return;
    }
    if (tracks.size() < 1) {
      return;
    }
    const float centrality = static_cast<float>(cfgCentralityFactor * collision.centrality());
    const auto multiplicity = static_cast<int64_t>(collision.multiplicity());
    if (centrality >= 0.f && (centrality < gfwMemberCache.centbinning.front() || centrality > gfwMemberCache.centbinning.back())) {
      return;
    }
    if (multiplicity < cfgFixedMultMin || multiplicity > cfgFixedMultMax) {
      return;
    }

    registry.fill(HIST("eventQA/after/centrality"), centrality);

    const float vtxz = collision.posZ();
    for (const auto& track : tracks) {
      if (!trackSelected(track)) {
        continue;
      }
      registry.fill(HIST("trackQA/after/phi_eta_vtxZ"), track.phi(), track.eta(), vtxz);
    }
  }
  PROCESS_SWITCH(FlowGfwV02, processNUADerived, "Fill phi-eta-vtxZ for selected GFW derived tracks", false);

  void processDerivedCorrected(aod::GfwCollision const& collision, soa::Filtered<soa::Join<aod::GfwTracks, aod::JWeights>> const& tracks)
  {
    int run = collision.runNumber();
    if (run != lastRun) {
      lastRun = run;
      LOGF(info, "run = %d", run);
    }

    if ((collision.eventSel() & eventBitMask) != eventBitMask) {
      return;
    }
    if (std::abs(collision.posZ()) > cfgEventCuts.cfgZvtxMax) {
      return;
    }

    // The producer stores the number of kept tracks in multiplicity, not multNTracksGlobal.
    const XAxis xaxis{.centrality = static_cast<float>(cfgCentralityFactor * collision.centrality()), .multiplicity = static_cast<int64_t>(collision.multiplicity())};
    registry.fill(HIST("eventQA/after/centrality"), xaxis.centrality);
    registry.fill(HIST("eventQA/after/multiplicity"), xaxis.multiplicity);
    processCollision<kReco>(collision, tracks, xaxis);
  }
  PROCESS_SWITCH(FlowGfwV02, processDerivedCorrected, "Process GFW derived data with JWeights acceptance and efficiency corrections", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{
    adaptAnalysisTask<FlowGfwV02>(cfgc),
  };
}
