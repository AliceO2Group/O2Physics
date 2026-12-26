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

/// \file flowGfwDerivedProducer.cxx
/// \brief Produce the GFW derived dataset used by the v02/v0 flow analysis.
///
/// Keeps sel8 collisions and global tracks that pass the ITS cluster and ITS chi2
/// cuts. Stores the event mask and the combined track and PID bitmask. PID bits
/// stay unset above the TOF pT cut when the track has no TOF match. Run it after
/// event selection, track selection, multiplicity, centrality, and the TPC/TOF PID
/// helpers (pid-tpc, pid-tof-full, pid-tof-beta).
/// K0Short and Lambda/AntiLambda candidates are fully selected here and stored
/// as compact V0 hypothesis rows with nominal and systematic-selection bits.
///
/// \author Maxim Virta, NBI, maxim.virta@cern.ch

#include "PWGCF/GenericFramework/DataModel/GfwDerived.h"
#include "PWGLF/DataModel/LFStrangenessTables.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/CCDB/RCTSelectionFlags.h"
#include "Common/CCDB/TriggerAliases.h"
#include "Common/Core/RecoDecay.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/PhysicsConstants.h>
#include <DetectorsCommonDataFormats/AlignParam.h>
#include <FT0Base/Geometry.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Array2D.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <TF1.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::aod::rctsel;

namespace
{
constexpr float VertexResMax = 0.25f;
constexpr int VertexContribMin = 20;
constexpr float DcaShapeMinPt = 0.001f;
constexpr float DcaShapeMaxPt = 100.f;
constexpr float NsigmaScaleNominal = 1.f;
constexpr float NsigmaScaleTight = 2.f / 3.f;
constexpr float NsigmaScaleLoose = 4.f / 3.f;
constexpr float NsigmaScaleV0Daughters = 8.f / 3.f;
constexpr uint32_t NsigmaRows = 6;
constexpr uint32_t NsigmaCols = 3;
constexpr int NsigmaUpPi = 0;
constexpr int NsigmaUpKa = 1;
constexpr int NsigmaUpPr = 2;
constexpr int NsigmaLowPi = 3;
constexpr int NsigmaLowKa = 4;
constexpr int NsigmaLowPr = 5;
constexpr int NsigmaColTpc = 0;
constexpr int NsigmaColTof = 1;
constexpr std::array<std::array<float, NsigmaCols>, NsigmaRows> NsigmaDefault = {{{{1.1f, 2.1f, 3.1f}}, {{1.2f, 2.2f, 3.2f}}, {{1.3f, 2.3f, 3.3f}}, {{-1.1f, -2.1f, -3.1f}}, {{-1.2f, -2.2f, -3.2f}}, {{-1.3f, -2.3f, -3.3f}}}};
constexpr uint32_t V0CutSpeciesCount = 2;
constexpr uint32_t V0CutCount = 14;
constexpr uint32_t V0SwitchCount = 8;
using V0CutArray = std::array<std::array<float, V0CutSpeciesCount>, V0CutCount>;
using V0SwitchArray = std::array<std::array<int, V0CutSpeciesCount>, V0SwitchCount>;
constexpr V0CutArray V0CutsDefault = {{{{0.97f, 0.995f}},
                                       {{0.44f, 1.09f}},
                                       {{0.56f, 1.16f}},
                                       {{0.15f, 0.15f}},
                                       {{0.15f, 0.15f}},
                                       {{0.1f, 0.05f}},
                                       {{0.1f, 0.2f}},
                                       {{1.f, 1.f}},
                                       {{20.f, 30.f}},
                                       {{0.5f, 0.5f}},
                                       {{200.f, 200.f}},
                                       {{999.f, 999.f}},
                                       {{0.2f, 0.2f}},
                                       {{0.005f, 0.01f}}}};
constexpr V0SwitchArray V0SwitchesDefault = {{{{1, 1}},
                                              {{1, 1}},
                                              {{120, 120}},
                                              {{1, 1}},
                                              {{1, 1}},
                                              {{1, 1}},
                                              {{1, 0}},
                                              {{0, 1}}}};
} // namespace

struct FlowGfwDerivedProducer {
  Service<ccdb::BasicCCDBManager> ccdb{};

  using CollisionsWithInfo = soa::Join<aod::Collisions, aod::EvSels, aod::Mults, aod::MultsGlobal, aod::CentFT0Cs, aod::CentFT0CVariant1s, aod::CentFT0Ms, aod::CentFV0As, aod::CentNTPVs, aod::CentNGlobals, aod::CentMFTs>;
  using TracksWithPid = soa::Join<aod::Tracks, aod::TracksExtra, aod::TrackSelection, aod::TracksDCA, aod::pidTPCFullPi, aod::pidTPCFullKa, aod::pidTPCFullPr, aod::pidTOFbeta, aod::pidTOFFullPi, aod::pidTOFFullKa, aod::pidTOFFullPr>;

  enum CentEstimator : int {
    CentFT0C = 0,
    CentFT0CVariant1,
    CentFT0M,
    CentFV0A,
    CentNTPV,
    CentNGlobal,
    CentMFT
  };

  enum V0CutSpecies : int {
    K0 = 0,
    Lambda
  };

  enum V0Cut : int {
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

  enum V0Switch : int {
    UseParticle = 0,
    UseCosPA,
    MassBins,
    UseDCAxDaughters,
    UseProperLifetime,
    UseV0Radius,
    UseArmPodCut,
    UseCompetingMassRejection
  };

  enum DaughterPid : int {
    Pions = 0,
    Kaons,
    Protons
  };

  Configurable<float> cfgVtxZ{"cfgVtxZ", 10.f, "Maximum |z| of collisions written to the derived dataset (cm)"};
  Configurable<float> cfgVtxZTight{"cfgVtxZTight", 9.f, "Tight maximum |z| of collisions"};
  Configurable<float> cfgVtxZTighter{"cfgVtxZTighter", 8.f, "Tighter maximum |z| of collisions"};
  Configurable<float> cfgPtMin{"cfgPtMin", 0.2f, "Minimum track pT written to the derived dataset (GeV/c)"};
  Configurable<float> cfgPtMax{"cfgPtMax", 10.f, "Maximum track pT written to the derived dataset (GeV/c)"};
  Configurable<float> cfgEtaMax{"cfgEtaMax", 0.8f, "Maximum |eta| of tracks written to the derived dataset"};
  Configurable<bool> cfgSkipEmptyEvents{"cfgSkipEmptyEvents", true, "Do not write collisions that keep no tracks"};
  Configurable<bool> cfgRequireLooseTrackBits{"cfgRequireLooseTrackBits", false, "Keep only tracks that pass the loose DCA and TPC-crossed-rows bits"};
  Configurable<int> cfgCentEstimator{"cfgCentEstimator", 0, "0:FT0C; 1:FT0CVariant1; 2:FT0M; 3:FV0A; 4:NTPV; 5:NGlobal; 6:MFT"};
  Configurable<int> cfgOccupancyMax{"cfgOccupancyMax", 2000, "Maximum track occupancy for the occupancy bit; negative disables the cut"};
  Configurable<bool> cfgUseITSLayers0123{"cfgUseITSLayers0123", false, "Store kIsGoodITSLayer0123 instead of kIsGoodITSLayersAll in the derived ITS-layer bit"};
  Configurable<std::string> cfgEvSelRCTflags{"cfgEvSelRCTflags", "", "RCT event selection; keep empty to disable (e.g. CBT or CBT_hadronPID)"};
  Configurable<int> cfgFT0CorrLevel{"cfgFT0CorrLevel", 0, "FT0 amplitude correction level: 0 = raw amplitudes, 1 = apply gain equalization"};
  Configurable<std::string> cfgFT0GainEqPath{"cfgFT0GainEqPath", "Analysis/EventPlane/GainEq", "CCDB path for FT0 gain equalization constants"};

  Configurable<float> cfgDCAxyNSigma{"cfgDCAxyNSigma", 7.f, "Nominal pT-dependent DCAxy nSigma. Non-positive disables the nominal bit"};
  Configurable<float> cfgDCAxyNSigmaTight{"cfgDCAxyNSigmaTight", 6.f, "Tight pT-dependent DCAxy nSigma"};
  Configurable<float> cfgDCAxyNSigmaTighter{"cfgDCAxyNSigmaTighter", 5.f, "Tighter pT-dependent DCAxy nSigma"};
  Configurable<std::string> cfgDCAxy{"cfgDCAxy", "(0.0026+0.005/(x^1.01))", "1-sigma shape of the pT-dependent DCAxy cut; a bit passes when |DCAxy| <= nSigma*shape(pT)"};
  Configurable<float> cfgDCAz{"cfgDCAz", 0.5f, "Nominal DCAz cut"};
  Configurable<float> cfgDCAzTight{"cfgDCAzTight", 0.1f, "Tighter DCAz cut"};
  Configurable<std::string> cfgDCAzPtDep{"cfgDCAzPtDep", "(0.0105+0.0350/(x^1.1))", "7-sigma pT-dependent DCAz shape; a bit passes when |DCAz| <= (nSigma/7)*shape(pT)."};
  Configurable<float> cfgNTPCXrows{"cfgNTPCXrows", 80.f, "Nominal minimum number of TPC crossed rows"};
  Configurable<float> cfgNTPCXrowsTight{"cfgNTPCXrowsTight", 90.f, "Tight minimum number of TPC crossed rows"};
  Configurable<float> cfgNTPCXrowsLoose{"cfgNTPCXrowsLoose", 70.f, "Loose minimum number of TPC crossed rows"};
  Configurable<float> cfgNTPCCls{"cfgNTPCCls", 50.f, "Nominal minimum number of found TPC clusters"};
  Configurable<float> cfgNTPCClsTight{"cfgNTPCClsTight", 60.f, "Tight minimum number of found TPC clusters"};
  Configurable<float> cfgNTPCClsLoose{"cfgNTPCClsLoose", 40.f, "Loose minimum number of found TPC clusters"};
  Configurable<float> cfgMinNITSCls{"cfgMinNITSCls", 6.f, "Minimum number of ITS clusters required to keep a track"};
  Configurable<float> cfgMinNITSClsLoose{"cfgMinNITSClsLoose", 5.f, "Minimum number of ITS clusters required to keep a track"};
  Configurable<float> cfgChi2PrTPCCls{"cfgChi2PrTPCCls", 2.5f, "Nominal maximum chi2 per TPC cluster"};
  Configurable<float> cfgChi2PrTPCClsLoose{"cfgChi2PrTPCClsLoose", 4.f, "Loose maximum chi2 per TPC cluster"};
  Configurable<float> cfgChi2PrITSCls{"cfgChi2PrITSCls", 36.f, "Maximum chi2 per ITS cluster required to keep a track"};
  Configurable<float> cfgChi2PrITSClsTight{"cfgChi2PrITSClsTight", 24.f, "Tight maximum chi2 per ITS cluster required to keep a track"};

  Configurable<std::vector<double>> cfgMultGlobalCutPars{"cfgMultGlobalCutPars", std::vector<double>{2272.16, -76.6932, 1.01204, -0.00631545, 1.59868e-05, 136.336, -4.97006, 0.121199, -0.0015921, 7.66197e-06}, "Global vs FT0C multiplicity cut parameters"};
  Configurable<std::vector<double>> cfgMultPVCutPars{"cfgMultPVCutPars", std::vector<double>{3074.43, -106.192, 1.46176, -0.00968364, 2.61923e-05, 182.128, -7.43492, 0.193901, -0.00256715, 1.22594e-05}, "PV vs FT0C multiplicity cut parameters"};
  Configurable<std::vector<double>> cfgMultGlobalPVCutPars{"cfgMultGlobalPVCutPars", std::vector<double>{-0.223013, 0.715849, 0.664242, 0.0829653, -0.000503733, 1.21185e-06}, "Global vs PV multiplicity cut parameters"};
  Configurable<std::string> cfgMultCorrHighCutFunction{"cfgMultCorrHighCutFunction", "[0] + [1]*x + [2]*x*x + [3]*x*x*x + [4]*x*x*x*x + 3.*([5] + [6]*x + [7]*x*x + [8]*x*x*x + [9]*x*x*x*x)", "Upper multiplicity-correlation cut"};
  Configurable<std::string> cfgMultCorrLowCutFunction{"cfgMultCorrLowCutFunction", "[0] + [1]*x + [2]*x*x + [3]*x*x*x + [4]*x*x*x*x - 3.*([5] + [6]*x + [7]*x*x + [8]*x*x*x + [9]*x*x*x*x)", "Lower multiplicity-correlation cut"};
  Configurable<std::string> cfgMultGlobalPVCorrCutFunction{"cfgMultGlobalPVCorrCutFunction", "[0] + [1]*x + 3*([2] + [3]*x + [4]*x*x + [5]*x*x*x)", "Global vs PV multiplicity-correlation cut"};
  Configurable<float> cfgTofPtCut{"cfgTofPtCut", 0.5f, "Above this pT, PID bits stay unset when the track has no TOF match"};
  Configurable<LabeledArray<float>> nSigmas{"nSigmas", {NsigmaDefault.front().data(), NsigmaRows, NsigmaCols, {"UpCut_pi", "UpCut_ka", "UpCut_pr", "LowCut_pi", "LowCut_ka", "LowCut_pr"}, {"TPC", "TOF", "ITS"}}, "Nominal nSigma windows for TPC, TOF, and ITS. ITS is accepted so the analysis JSON can be reused and is not stored as a bit"};
  Configurable<float> cfgNsigmaScaleTight{"cfgNsigmaScaleTight", static_cast<float>(NsigmaScaleTight), "Scale applied to the nominal nSigma bounds for the tight PID bits"};
  Configurable<float> cfgNsigmaScaleLoose{"cfgNsigmaScaleLoose", static_cast<float>(NsigmaScaleLoose), "Scale applied to the nominal nSigma bounds for the loose PID bits"};

  Configurable<std::pair<float, float>> cfgEtaNptV02{"cfgEtaNptV02", {-0.5f, 0.5f}, "Daughter eta range for the V02 fraction"};
  Configurable<std::pair<float, float>> cfgEtaNptV0{"cfgEtaNptV0", {-0.8f, -0.5f}, "Daughter eta range for the V0 fraction"};
  Configurable<float> cfgNTPCXrowsDaughters{"cfgNTPCXrowsDaughters", 70.f, "Minimum TPC crossed rows for V0 daughters"};
  Configurable<float> cfgNTPCClsDaughters{"cfgNTPCClsDaughters", 50.f, "Minimum found TPC clusters for V0 daughters"};
  Configurable<float> cfgMinNITSClsDaughters{"cfgMinNITSClsDaughters", 5.f, "Minimum ITS clusters for V0 daughters"};
  Configurable<LabeledArray<float>> v0Cuts{"v0Cuts", {V0CutsDefault.front().data(), V0CutCount, V0CutSpeciesCount, {"cos_PAs", "massMin", "massMax", "PosTrackPt", "NegTrackPt", "DCAPosToPVMin", "DCANegToPVMin", "DCAxDaughters", "Lifetime", "RadiusMin", "RadiusMax", "Rapidity", "ArmPodMin", "MassRejection"}, {"K0", "Lambda"}}, "V0 selection cuts"};
  Configurable<LabeledArray<int>> v0Switches{"v0Switches", {V0SwitchesDefault.front().data(), V0SwitchCount, V0CutSpeciesCount, {"UseParticle", "UseCosPA", "NMassBins", "UseDCAxDaughters", "UseProperLifetime", "UseV0Radius", "UseArmPodCut", "UseCompetingMassRejection"}, {"K0", "Lambda"}}, "V0 selection switches"};
  Configurable<std::vector<float>> cfgLifetimeTight{"cfgLifetimeTight", std::vector<float>{17.5f, 25.f}, "Tight K0 and Lambda proper-lifetime cuts"};
  Configurable<std::vector<float>> cfgLifetimeLoose{"cfgLifetimeLoose", std::vector<float>{25.f, 35.f}, "Loose K0 and Lambda proper-lifetime cuts"};
  Configurable<float> cfgK0ArmPodTight{"cfgK0ArmPodTight", 0.22f, "Tight K0 Armenteros-Podolanski cut"};
  Configurable<float> cfgK0ArmPodLoose{"cfgK0ArmPodLoose", 0.182f, "Loose K0 Armenteros-Podolanski cut"};
  Configurable<float> cfgLambdaMassRejectionTight{"cfgLambdaMassRejectionTight", 0.012f, "Tight Lambda competing-mass rejection cut"};
  Configurable<float> cfgLambdaMassRejectionLoose{"cfgLambdaMassRejectionLoose", 0.008f, "Loose Lambda competing-mass rejection cut"};
  Configurable<std::vector<float>> cfgCosPATight{"cfgCosPATight", std::vector<float>{0.99f, 0.998f}, "Tight K0 and Lambda cosine-pointing-angle cuts"};
  Configurable<std::vector<float>> cfgCosPALoose{"cfgCosPALoose", std::vector<float>{0.96f, 0.99f}, "Loose K0 and Lambda cosine-pointing-angle cuts"};

  Filter collisionFilter = nabs(aod::collision::posZ) < cfgVtxZ.value;
  Filter trackFilter = (aod::track::pt > cfgPtMin) && (aod::track::pt < cfgPtMax) && (nabs(aod::track::eta) < cfgEtaMax);

  Produces<aod::GfwCollisions> outputCollisions;
  Produces<aod::GfwTracks> outputTracks;
  Produces<aod::GfwV0Candidates> outputV0Candidates;
  Produces<aod::GfwFT0Channels> outputFT0Channels;

  o2::ft0::Geometry ft0Geometry;
  static constexpr uint16_t Ft0IndexA = 96;
  static constexpr std::size_t TotalFt0Channels = 208;
  std::vector<o2::detectors::AlignParam>* ft0Alignment = nullptr;
  std::vector<float> ft0RelativeGain;

  HistogramRegistry registry{"registry", {}, OutputObjHandlingPolicy::AnalysisObject};
  RCTFlagsChecker rctChecker{};
  std::unique_ptr<TF1> fDcaXyShape;
  std::unique_ptr<TF1> fDcaZShape;
  std::array<float, NsigmaRows> tpcNsigmaCut{};
  std::array<float, NsigmaRows> tofNsigmaCut{};
  V0CutArray v0CutValues{};
  V0CutArray v0CutValuesLifetimeTight{};
  V0CutArray v0CutValuesLifetimeLoose{};
  V0CutArray v0CutValuesArmPodTight{};
  V0CutArray v0CutValuesArmPodLoose{};
  V0CutArray v0CutValuesMassRejectionTight{};
  V0CutArray v0CutValuesMassRejectionLoose{};
  V0CutArray v0CutValuesCosPATight{};
  V0CutArray v0CutValuesCosPALoose{};
  V0SwitchArray v0SwitchValues{};
  std::unique_ptr<TF1> fMultPVCutLow;
  std::unique_ptr<TF1> fMultPVCutHigh;
  std::unique_ptr<TF1> fMultCutLow;
  std::unique_ptr<TF1> fMultCutHigh;
  std::unique_ptr<TF1> fMultPVGlobalCutHigh;

  void init(InitContext const&)
  {
    if (!cfgEvSelRCTflags.value.empty()) {
      rctChecker.init(cfgEvSelRCTflags.value);
    }

    const AxisSpec axisCounter{1, 0., 1., ""};
    registry.add("events", "Written derived collisions", HistType::kTH1F, {axisCounter});
    registry.add("tracks", "Written derived tracks", HistType::kTH1F, {axisCounter});
    registry.add("v0Candidates", "Written selected V0 hypotheses", HistType::kTH1F, {axisCounter});

    const std::string dcaXyFormula = "[0]*" + cfgDCAxy.value;
    fDcaXyShape = std::make_unique<TF1>("gfwDerivedDcaXy", dcaXyFormula.c_str(), DcaShapeMinPt, DcaShapeMaxPt);
    fDcaXyShape->SetParameter(0, 1.f);
    fDcaZShape = std::make_unique<TF1>("gfwDerivedDcaZ", cfgDCAzPtDep.value.c_str(), DcaShapeMinPt, DcaShapeMaxPt);

    const auto nsigma = nSigmas->getData();
    for (uint32_t row = 0; row < NsigmaRows; ++row) {
      tpcNsigmaCut[row] = nsigma(row, NsigmaColTpc);
      tofNsigmaCut[row] = nsigma(row, NsigmaColTof);
    }

    const auto v0CutData = v0Cuts->getData();
    for (uint32_t row = 0; row < v0CutValues.size(); ++row) {
      for (uint32_t col = 0; col < v0CutValues[row].size(); ++col) {
        v0CutValues[row][col] = v0CutData(row, col);
      }
    }
    v0CutValuesLifetimeTight = v0CutValues;
    v0CutValuesLifetimeLoose = v0CutValues;
    v0CutValuesArmPodTight = v0CutValues;
    v0CutValuesArmPodLoose = v0CutValues;
    v0CutValuesMassRejectionTight = v0CutValues;
    v0CutValuesMassRejectionLoose = v0CutValues;
    v0CutValuesCosPATight = v0CutValues;
    v0CutValuesCosPALoose = v0CutValues;
    if (cfgLifetimeTight->size() != V0CutSpeciesCount ||
        cfgLifetimeLoose->size() != V0CutSpeciesCount ||
        cfgCosPATight->size() != V0CutSpeciesCount ||
        cfgCosPALoose->size() != V0CutSpeciesCount) {
      LOGF(fatal, "Each two-species GFW V0 selection configurable must contain exactly the K0 and Lambda values");
    }
    v0CutValuesLifetimeTight[LifeTime][K0] = cfgLifetimeTight->at(K0);
    v0CutValuesLifetimeTight[LifeTime][Lambda] = cfgLifetimeTight->at(Lambda);
    v0CutValuesLifetimeLoose[LifeTime][K0] = cfgLifetimeLoose->at(K0);
    v0CutValuesLifetimeLoose[LifeTime][Lambda] = cfgLifetimeLoose->at(Lambda);
    v0CutValuesArmPodTight[ArmPodMin][K0] = cfgK0ArmPodTight.value;
    v0CutValuesArmPodLoose[ArmPodMin][K0] = cfgK0ArmPodLoose.value;
    v0CutValuesMassRejectionTight[MassRejection][Lambda] = cfgLambdaMassRejectionTight.value;
    v0CutValuesMassRejectionLoose[MassRejection][Lambda] = cfgLambdaMassRejectionLoose.value;
    v0CutValuesCosPATight[CosPA][K0] = cfgCosPATight->at(K0);
    v0CutValuesCosPATight[CosPA][Lambda] = cfgCosPATight->at(Lambda);
    v0CutValuesCosPALoose[CosPA][K0] = cfgCosPALoose->at(K0);
    v0CutValuesCosPALoose[CosPA][Lambda] = cfgCosPALoose->at(Lambda);
    const auto v0SwitchData = v0Switches->getData();
    for (uint32_t row = 0; row < v0SwitchValues.size(); ++row) {
      for (uint32_t col = 0; col < v0SwitchValues[row].size(); ++col) {
        v0SwitchValues[row][col] = v0SwitchData(row, col);
      }
    }

    constexpr double MultCorrMaxCent = 100.;
    constexpr double MultCorrMaxNch = 3000.;
    fMultPVCutLow = std::make_unique<TF1>("gfwDerivedMultPVCutLow", cfgMultCorrLowCutFunction.value.c_str(), 0., MultCorrMaxCent);
    fMultPVCutLow->SetParameters(cfgMultPVCutPars.value.data());
    fMultPVCutHigh = std::make_unique<TF1>("gfwDerivedMultPVCutHigh", cfgMultCorrHighCutFunction.value.c_str(), 0., MultCorrMaxCent);
    fMultPVCutHigh->SetParameters(cfgMultPVCutPars.value.data());
    fMultCutLow = std::make_unique<TF1>("gfwDerivedMultCutLow", cfgMultCorrLowCutFunction.value.c_str(), 0., MultCorrMaxCent);
    fMultCutLow->SetParameters(cfgMultGlobalCutPars.value.data());
    fMultCutHigh = std::make_unique<TF1>("gfwDerivedMultCutHigh", cfgMultCorrHighCutFunction.value.c_str(), 0., MultCorrMaxCent);
    fMultCutHigh->SetParameters(cfgMultGlobalCutPars.value.data());
    fMultPVGlobalCutHigh = std::make_unique<TF1>("gfwDerivedMultPVGlobalCutHigh", cfgMultGlobalPVCorrCutFunction.value.c_str(), 0., MultCorrMaxNch);
    fMultPVGlobalCutHigh->SetParameters(cfgMultGlobalPVCutPars.value.data());
  }

  template <typename TCollision>
  float centrality(TCollision const& collision) const
  {
    switch (cfgCentEstimator.value) {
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

  template <typename TCollision>
  bool vertexQuality(TCollision const& collision) const
  {
    if (collision.numContrib() <= 1) {
      return false;
    }
    const float zRes = std::sqrt(collision.covZZ());
    return !(zRes > VertexResMax && collision.numContrib() < VertexContribMin);
  }

  template <typename TCollision>
  bool multiplicityCorrelated(TCollision const& collision, float cent, float multTrk) const
  {
    const float multPV = collision.multNTracksPV();
    if (multPV < fMultPVCutLow->Eval(cent) || multPV > fMultPVCutHigh->Eval(cent)) {
      return false;
    }
    if (multTrk < fMultCutLow->Eval(cent) || multTrk > fMultCutHigh->Eval(cent)) {
      return false;
    }
    return multTrk <= fMultPVGlobalCutHigh->Eval(multPV);
  }

  template <typename TCollision>
  uint16_t packEventSel(TCollision const& collision, float cent, float multTrk) const
  {
    uint16_t bits = 0;
    if (collision.selection_bit(aod::evsel::kNoSameBunchPileup)) {
      bits |= aod::gfwcollision::kNoSameBunchPileup;
    }
    if (collision.selection_bit(aod::evsel::kIsGoodZvtxFT0vsPV)) {
      bits |= aod::gfwcollision::kIsGoodZvtxFT0vsPV;
    }
    if (collision.selection_bit(aod::evsel::kNoCollInTimeRangeStandard)) {
      bits |= aod::gfwcollision::kNoCollInTimeRangeStandard;
    }
    if (collision.selection_bit(aod::evsel::kNoCollInRofStandard)) {
      bits |= aod::gfwcollision::kNoCollInRofStandard;
    }
    if (collision.selection_bit(aod::evsel::kNoHighMultCollInPrevRof)) {
      bits |= aod::gfwcollision::kNoHighMultCollInPrevRof;
    }
    if (collision.selection_bit(aod::evsel::kIsVertexITSTPC)) {
      bits |= aod::gfwcollision::kIsVertexITSTPC;
    }
    const auto itsLayersFlag = cfgUseITSLayers0123.value ? aod::evsel::kIsGoodITSLayer0123 : aod::evsel::kIsGoodITSLayersAll;
    if (collision.selection_bit(itsLayersFlag)) {
      bits |= aod::gfwcollision::kIsGoodITSLayersAll;
    }
    if (collision.selection_bit(aod::evsel::kNoTimeFrameBorder)) {
      bits |= aod::gfwcollision::kNoTimeFrameBorder;
    }
    if (collision.selection_bit(aod::evsel::kNoITSROFrameBorder)) {
      bits |= aod::gfwcollision::kNoITSROFrameBorder;
    }
    const int occupancy = collision.trackOccupancyInTimeRange();
    if (cfgOccupancyMax.value < 0 || (occupancy >= 0 && occupancy <= cfgOccupancyMax.value)) {
      bits |= aod::gfwcollision::kOccupancy;
    }
    if (!collision.alias_bit(kTVXinTRD)) {
      bits |= aod::gfwcollision::kNotTVXinTRD;
    }
    if (vertexQuality(collision)) {
      bits |= aod::gfwcollision::kGoodVertex;
    }
    if (multiplicityCorrelated(collision, cent, multTrk)) {
      bits |= aod::gfwcollision::kMultCorr;
    }
    if (std::abs(collision.posZ()) <= cfgVtxZ.value) {
      bits |= aod::gfwcollision::kVtxZ;
    }
    if (std::abs(collision.posZ()) <= cfgVtxZTight.value) {
      bits |= aod::gfwcollision::kVtxZTight;
    }
    if (std::abs(collision.posZ()) <= cfgVtxZTighter.value) {
      bits |= aod::gfwcollision::kVtxZTighter;
    }
    return bits;
  }

  template <typename TTrack>
  bool withinDcaXy(TTrack const& track, float nSigma) const
  {
    return std::abs(track.dcaXY()) <= nSigma * fDcaXyShape->Eval(track.pt());
  }

  template <typename TTrack>
  bool withinDcaZ(TTrack const& track) const
  {
    return std::abs(track.dcaZ()) <= fDcaZShape->Eval(track.pt());
  }

  template <typename TTrack>
  bool passProducerTrackCuts(TTrack const& track) const
  {
    const bool global = track.isGlobalTrack() || track.isGlobalTrackSDD() != 0;
    return global;
  }

  template <typename TTrack>
  uint64_t packTrackSel(TTrack const& track) const
  {
    uint64_t bits = 0;
    if (cfgDCAxyNSigma.value <= 0.f || withinDcaXy(track, cfgDCAxyNSigma.value)) {
      bits |= aod::gfwtrack::kDCAxy;
    }
    if (withinDcaXy(track, cfgDCAxyNSigmaTight.value)) {
      bits |= aod::gfwtrack::kDCAxyTight;
    }
    if (withinDcaXy(track, cfgDCAxyNSigmaTighter.value)) {
      bits |= aod::gfwtrack::kDCAxyTighter;
    }
    if (std::abs(track.dcaZ()) <= cfgDCAz.value) {
      bits |= aod::gfwtrack::kDCAz;
    }
    if (std::abs(track.dcaZ()) <= cfgDCAzTight.value) {
      bits |= aod::gfwtrack::kDCAzTight;
    }
    if (cfgDCAzPtDep->empty() || withinDcaZ(track)) {
      bits |= aod::gfwtrack::kDCAzPtDep;
    }
    if (track.tpcNClsCrossedRows() >= cfgNTPCXrows.value) {
      bits |= aod::gfwtrack::kTPCXrows;
    }
    if (track.tpcNClsCrossedRows() >= cfgNTPCXrowsTight.value) {
      bits |= aod::gfwtrack::kTPCXrowsTight;
    }
    if (track.tpcNClsCrossedRows() >= cfgNTPCXrowsLoose.value) {
      bits |= aod::gfwtrack::kTPCXrowsLoose;
    }
    if (track.tpcNClsFound() >= cfgNTPCCls.value) {
      bits |= aod::gfwtrack::kTPCCls;
    }
    if (track.tpcNClsFound() >= cfgNTPCClsTight.value) {
      bits |= aod::gfwtrack::kTPCClsTight;
    }
    if (track.tpcNClsFound() >= cfgNTPCClsLoose.value) {
      bits |= aod::gfwtrack::kTPCClsLoose;
    }
    if (track.tpcChi2NCl() <= cfgChi2PrTPCCls.value) {
      bits |= aod::gfwtrack::kChi2TPC;
    }
    if (track.tpcChi2NCl() <= cfgChi2PrTPCClsLoose.value) {
      bits |= aod::gfwtrack::kChi2TPCLoose;
    }
    if (track.itsChi2NCl() <= cfgChi2PrITSCls.value) {
      bits |= aod::gfwtrack::kChi2ITS;
    }
    if (track.itsChi2NCl() <= cfgChi2PrITSClsTight.value) {
      bits |= aod::gfwtrack::kChi2ITSTight;
    }
    if (track.itsNCls() >= cfgMinNITSCls.value) {
      bits |= aod::gfwtrack::kITSCls;
    }
    if (track.itsNCls() >= cfgMinNITSClsLoose.value) {
      bits |= aod::gfwtrack::kITSClsLoose;
    }
    return bits;
  }

  static bool insideNsigma(float nsigma, float up, float low, float scale)
  {
    return nsigma < up * scale && nsigma > low * scale;
  }

  template <typename TTrack>
  uint64_t packPidWindow(TTrack const& track, float scale) const
  {
    if (track.pt() > cfgTofPtCut.value && !track.hasTOF()) {
      return 0;
    }
    uint64_t bits = 0;
    if (insideNsigma(track.tpcNSigmaPi(), tpcNsigmaCut[NsigmaUpPi], tpcNsigmaCut[NsigmaLowPi], scale)) {
      bits |= aod::gfwtrack::kTpcPi;
    }
    if (insideNsigma(track.tpcNSigmaKa(), tpcNsigmaCut[NsigmaUpKa], tpcNsigmaCut[NsigmaLowKa], scale)) {
      bits |= aod::gfwtrack::kTpcKa;
    }
    if (insideNsigma(track.tpcNSigmaPr(), tpcNsigmaCut[NsigmaUpPr], tpcNsigmaCut[NsigmaLowPr], scale)) {
      bits |= aod::gfwtrack::kTpcPr;
    }
    if (insideNsigma(track.tofNSigmaPi(), tofNsigmaCut[NsigmaUpPi], tofNsigmaCut[NsigmaLowPi], scale)) {
      bits |= aod::gfwtrack::kTofPi;
    }
    if (insideNsigma(track.tofNSigmaKa(), tofNsigmaCut[NsigmaUpKa], tofNsigmaCut[NsigmaLowKa], scale)) {
      bits |= aod::gfwtrack::kTofKa;
    }
    if (insideNsigma(track.tofNSigmaPr(), tofNsigmaCut[NsigmaUpPr], tofNsigmaCut[NsigmaLowPr], scale)) {
      bits |= aod::gfwtrack::kTofPr;
    }
    return bits;
  }

  template <typename TTrack>
  uint64_t packPidSel(TTrack const& track) const
  {
    const uint64_t nominal = packPidWindow(track, NsigmaScaleNominal);
    const uint64_t tight = packPidWindow(track, cfgNsigmaScaleTight.value);
    const uint64_t loose = packPidWindow(track, cfgNsigmaScaleLoose.value);
    // Nominal TPC bits start at bit 14 and nominal TOF bits at bit 23. Shifting by one window moves each detector into its tight or loose block.
    return nominal | (tight << (aod::gfwtrack::PidWindowTight * aod::gfwtrack::PidWindowBits)) | (loose << (aod::gfwtrack::PidWindowLoose * aod::gfwtrack::PidWindowBits));
  }

  template <typename TTrack>
  int daughterPid(TTrack const& track) const
  {
    const uint64_t pidBits = packPidWindow(track, NsigmaScaleV0Daughters);
    int identifiedPid = -1;
    for (int species = Pions; species <= Protons; ++species) {
      const auto tpcBit = static_cast<uint64_t>(aod::gfwtrack::kTpcPi) << species;
      bool accepted = (pidBits & tpcBit) != 0;
      if (!accepted) {
        continue;
      }
      if (identifiedPid >= 0) {
        return -1;
      }
      identifiedPid = species;
    }
    return identifiedPid;
  }

  template <typename TTrack>
  bool selectedV0Daughter(TTrack const& track, int pid,
                          bool requireDaughterPid) const
  {
    if (track.tpcNClsCrossedRows() < cfgNTPCXrowsDaughters.value ||
        track.tpcNClsFound() < cfgNTPCClsDaughters.value ||
        track.itsNCls() < cfgMinNITSClsDaughters.value) {
      return false;
    }
    if (requireDaughterPid &&
        ((pid != Pions && pid != Protons) || daughterPid(track) != pid)) {
      return false;
    }
    return true;
  }

  template <typename TTrackTable, typename TCollision, typename TV0>
  bool selectedK0(TCollision const& collision, TV0 const& v0,
                  V0CutArray const& cuts, bool requireDaughterPid) const
  {
    const auto positive = v0.template posTrack_as<TTrackTable>();
    const auto negative = v0.template negTrack_as<TTrackTable>();
    const float mass = v0.mK0Short();
    if (positive.pt() < cuts[PosTrackPt][K0] ||
        negative.pt() < cuts[NegTrackPt][K0]) {
      return false;
    }
    if (mass < cuts[MassMin][K0] || mass > cuts[MassMax][K0]) {
      return false;
    }
    if (std::abs(v0.yK0Short()) > cuts[Rapidity][K0]) {
      return false;
    }
    if (std::abs(v0.dcapostopv()) < cuts[DCAPosToPVMin][K0] ||
        std::abs(v0.dcanegtopv()) < cuts[DCANegToPVMin][K0]) {
      return false;
    }
    if (v0SwitchValues[UseDCAxDaughters][K0] != 0 &&
        std::abs(v0.dcaV0daughters()) > cuts[DCAxDaughters][K0]) {
      return false;
    }
    if (v0SwitchValues[UseV0Radius][K0] != 0 &&
        (v0.v0radius() < cuts[RadiusMin][K0] ||
         v0.v0radius() > cuts[RadiusMax][K0])) {
      return false;
    }
    if (v0.v0cosPA() < cuts[CosPA][K0]) {
      return false;
    }
    if (v0SwitchValues[UseProperLifetime][K0] != 0 &&
        v0.distovertotmom(collision.posX(), collision.posY(), collision.posZ()) *
            o2::constants::physics::MassK0Short >
          cuts[LifeTime][K0]) {
      return false;
    }
    if (v0SwitchValues[UseArmPodCut][K0] != 0 &&
        v0.qtarm() / std::abs(v0.alpha()) < cuts[ArmPodMin][K0]) {
      return false;
    }
    return selectedV0Daughter(positive, Pions, requireDaughterPid) &&
           selectedV0Daughter(negative, Pions, requireDaughterPid);
  }

  template <typename TTrackTable, typename TCollision, typename TV0>
  uint8_t selectedLambdaHypotheses(
    TCollision const& collision, TV0 const& v0,
    V0CutArray const& cuts, bool requireDaughterPid) const
  {
    const auto positive = v0.template posTrack_as<TTrackTable>();
    const auto negative = v0.template negTrack_as<TTrackTable>();
    bool isLambda = v0.mLambda() > cuts[MassMin][Lambda] &&
                    v0.mLambda() < cuts[MassMax][Lambda];
    bool isAntiLambda = v0.mAntiLambda() > cuts[MassMin][Lambda] &&
                        v0.mAntiLambda() < cuts[MassMax][Lambda];
    if (positive.pt() < cuts[PosTrackPt][Lambda] ||
        negative.pt() < cuts[NegTrackPt][Lambda] ||
        (!isLambda && !isAntiLambda)) {
      return 0;
    }
    if (std::abs(v0.yLambda()) > cuts[Rapidity][Lambda]) {
      return 0;
    }
    if (isLambda && (std::abs(v0.dcapostopv()) < cuts[DCAPosToPVMin][Lambda] ||
                     std::abs(v0.dcanegtopv()) < cuts[DCANegToPVMin][Lambda])) {
      return 0;
    }
    if (isAntiLambda &&
        (std::abs(v0.dcapostopv()) < cuts[DCANegToPVMin][Lambda] ||
         std::abs(v0.dcanegtopv()) < cuts[DCAPosToPVMin][Lambda])) {
      return 0;
    }
    if (v0SwitchValues[UseDCAxDaughters][Lambda] != 0 &&
        std::abs(v0.dcaV0daughters()) > cuts[DCAxDaughters][Lambda]) {
      return 0;
    }
    if (v0SwitchValues[UseV0Radius][Lambda] != 0 &&
        (v0.v0radius() < cuts[RadiusMin][Lambda] ||
         v0.v0radius() > cuts[RadiusMax][Lambda])) {
      return 0;
    }
    if (v0.v0cosPA() < cuts[CosPA][Lambda]) {
      return 0;
    }
    if (v0SwitchValues[UseProperLifetime][Lambda] != 0 &&
        v0.distovertotmom(collision.posX(), collision.posY(), collision.posZ()) *
            o2::constants::physics::MassLambda >
          cuts[LifeTime][Lambda]) {
      return 0;
    }
    if (v0SwitchValues[UseArmPodCut][Lambda] != 0 &&
        v0.qtarm() / std::abs(v0.alpha()) < cuts[ArmPodMin][Lambda]) {
      return 0;
    }
    if (v0SwitchValues[UseCompetingMassRejection][Lambda] != 0 &&
        std::abs(v0.mK0Short() - o2::constants::physics::MassK0Short) <
          cuts[MassRejection][Lambda]) {
      return 0;
    }
    if (isLambda && (!selectedV0Daughter(positive, Protons, requireDaughterPid) ||
                     !selectedV0Daughter(negative, Pions, requireDaughterPid))) {
      return 0;
    }
    if (isAntiLambda && (!selectedV0Daughter(positive, Pions, requireDaughterPid) ||
                         !selectedV0Daughter(negative, Protons, requireDaughterPid))) {
      return 0;
    }
    uint8_t hypotheses = 0;
    if (isLambda) {
      hypotheses |= 1 << 0;
    }
    if (isAntiLambda) {
      hypotheses |= 1 << 1;
    }
    return hypotheses;
  }

  template <typename TTrack>
  uint8_t v0AcceptanceMask(TTrack const& positive,
                           TTrack const& negative) const
  {
    uint8_t mask = 0;
    const auto inRange = [](float eta, std::pair<float, float> const& range) {
      return eta >= range.first && eta <= range.second;
    };
    if (inRange(positive.eta(), cfgEtaNptV02.value) &&
        inRange(negative.eta(), cfgEtaNptV02.value)) {
      mask |= aod::gfwv0candidate::kV02PT;
    }
    if (inRange(positive.eta(), cfgEtaNptV0.value) &&
        inRange(negative.eta(), cfgEtaNptV0.value)) {
      mask |= aod::gfwv0candidate::kV0PT;
    }
    return mask;
  }

  struct V0SelectionSetup {
    V0CutArray const* cuts;
    uint16_t bit;
    bool requireDaughterPid;
    uint8_t speciesMask;
  };

  std::array<V0SelectionSetup, 10> v0SelectionSetups() const
  {
    constexpr uint8_t bothSpecies = 1 << K0 | 1 << Lambda;
    return {{{.cuts = &v0CutValues, .bit = aod::gfwv0candidate::kNominal, .requireDaughterPid = false, .speciesMask = bothSpecies},
             {.cuts = &v0CutValues, .bit = aod::gfwv0candidate::kDaughterPID, .requireDaughterPid = true, .speciesMask = bothSpecies},
             {.cuts = &v0CutValuesLifetimeTight, .bit = aod::gfwv0candidate::kLifetimeTight, .requireDaughterPid = false, .speciesMask = bothSpecies},
             {.cuts = &v0CutValuesLifetimeLoose, .bit = aod::gfwv0candidate::kLifetimeLoose, .requireDaughterPid = false, .speciesMask = bothSpecies},
             {.cuts = &v0CutValuesArmPodTight, .bit = aod::gfwv0candidate::kArmPodTight, .requireDaughterPid = false, .speciesMask = 1 << K0},
             {.cuts = &v0CutValuesArmPodLoose, .bit = aod::gfwv0candidate::kArmPodLoose, .requireDaughterPid = false, .speciesMask = 1 << K0},
             {.cuts = &v0CutValuesMassRejectionTight, .bit = aod::gfwv0candidate::kMassRejectionTight, .requireDaughterPid = false, .speciesMask = 1 << Lambda},
             {.cuts = &v0CutValuesMassRejectionLoose, .bit = aod::gfwv0candidate::kMassRejectionLoose, .requireDaughterPid = false, .speciesMask = 1 << Lambda},
             {.cuts = &v0CutValuesCosPATight, .bit = aod::gfwv0candidate::kCosPATight, .requireDaughterPid = false, .speciesMask = bothSpecies},
             {.cuts = &v0CutValuesCosPALoose, .bit = aod::gfwv0candidate::kCosPALoose, .requireDaughterPid = false, .speciesMask = bothSpecies}}};
  }

  template <typename TTrackTable, typename TCollision, typename TV0>
  std::array<uint32_t, 3> packV0Sel(TCollision const& collision,
                                    TV0 const& v0) const
  {
    std::array<uint32_t, 3> bits{};
    for (auto const& setup : v0SelectionSetups()) {
      if (v0SwitchValues[UseParticle][K0] != 0 &&
          (setup.speciesMask & (1 << K0)) != 0 &&
          selectedK0<TTrackTable>(collision, v0, *setup.cuts,
                                  setup.requireDaughterPid)) {
        bits[aod::gfwv0candidate::K0Short] |= setup.bit;
      }
      if (v0SwitchValues[UseParticle][Lambda] == 0 ||
          (setup.speciesMask & (1 << Lambda)) == 0) {
        continue;
      }
      const uint8_t hypotheses = selectedLambdaHypotheses<TTrackTable>(
        collision, v0, *setup.cuts, setup.requireDaughterPid);
      if ((hypotheses & (1 << 0)) != 0) {
        bits[aod::gfwv0candidate::Lambda] |= setup.bit;
      } else if ((hypotheses & (1 << 1)) != 0) {
        // lambda wins if both hypotheses pass.
        bits[aod::gfwv0candidate::AntiLambda] |= setup.bit;
      }
    }
    return bits;
  }

  template <typename TCollision, typename TV0s, typename TTracks>
  void fillV0Candidates(TCollision const& collision, TV0s const& v0s,
                        TTracks const&)
  {
    using TrackTable = std::decay_t<TTracks>;
    for (const auto& v0 : v0s) {
      const auto positive = v0.template posTrack_as<TrackTable>();
      const auto negative = v0.template negTrack_as<TrackTable>();
      const uint8_t acceptance = v0AcceptanceMask(positive, negative);
      const auto selection = packV0Sel<TrackTable>(collision, v0);
      const auto writeHypothesis = [&](uint8_t species, float mass) {
        if (selection[species] == 0) {
          return;
        }
        outputV0Candidates(outputCollisions.lastIndex(), v0.pt(), v0.eta(),
                           v0.phi(), mass, species, acceptance,
                           selection[species]);
        registry.fill(HIST("v0Candidates"), 0.5);
      };
      writeHypothesis(aod::gfwv0candidate::K0Short, v0.mK0Short());
      writeHypothesis(aod::gfwv0candidate::Lambda, v0.mLambda());
      writeHypothesis(aod::gfwv0candidate::AntiLambda, v0.mAntiLambda());
    }
  }

  template <typename TTrack>
  void fillTrack(TTrack const& track, uint64_t bits)
  {
    outputTracks(outputCollisions.lastIndex(), track.pt(), track.eta(), track.phi(),
                 track.hasTOF(), bits | packPidSel(track));
    registry.fill(HIST("tracks"), 0.5);
  }

  template <typename TCollision>
  void fillFT0Channels(TCollision const& collision, uint64_t gfwCollisionIndex)
  {
    if (!collision.has_foundFT0()) {
      return;
    }

    const auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
    const auto timestamp = bc.timestamp();
    ft0Alignment = ccdb->getForTimeStamp<std::vector<o2::detectors::AlignParam>>("FT0/Calib/Align", timestamp);
    if (ft0Alignment == nullptr || ft0Alignment->size() < 2) {
      LOGF(fatal, "Could not load valid FT0/Calib/Align for timestamp %d", timestamp);
    }

    ft0RelativeGain.assign(TotalFt0Channels, 1.f);
    if (cfgFT0CorrLevel.value > 0) {
      const std::string gainPath = cfgFT0GainEqPath.value;
      const auto* gains = ccdb->getForTimeStamp<std::vector<float>>(gainPath, timestamp);
      if (gains != nullptr) {
        if (gains->size() < TotalFt0Channels) {
          LOGF(fatal, "FT0 gain object at %s has %zu entries; expected at least %u", gainPath.c_str(), gains->size(), TotalFt0Channels);
        }
        ft0RelativeGain = *gains;
      } else {
        LOGF(warn, "No FT0 gain equalization object at %s for timestamp %d; using raw amplitudes", gainPath.c_str(), timestamp);
      }
    }

    const auto& ft0 = collision.foundFT0();
    ft0Geometry.calculateChannelCenter();
    const auto writeChannel = [&](uint16_t channelId, uint8_t side, float rawAmplitude, std::size_t alignmentIndex) {
      if (channelId >= ft0RelativeGain.size()) {
        LOGF(fatal, "FT0 channel ID %u is outside the gain table", channelId);
      }
      const float gain = ft0RelativeGain[channelId];
      if (!std::isfinite(gain) || gain <= 0.f) {
        LOGF(fatal, "Invalid FT0 relative gain %.6g for channel %u", gain, channelId);
      }
      const float amplitude = rawAmplitude / gain;
      const auto channelPosition = ft0Geometry.getChannelCenter(channelId);
      const auto& alignment = ft0Alignment->at(alignmentIndex);
      const double x = channelPosition.X() + alignment.getX();
      const double y = channelPosition.Y() + alignment.getY();
      double z = channelPosition.Z() + alignment.getZ();
      if (channelId >= Ft0IndexA) {
        z = -z;
      }
      const float phi = RecoDecay::phi(x, y);
      const double radius = std::sqrt(x * x + y * y);
      const double theta = std::atan2(radius, z);
      const float eta = -std::log(std::tan(0.5 * theta));
      outputFT0Channels(gfwCollisionIndex, side, channelId, amplitude, eta, phi);
    };

    for (std::size_t i = 0; i < ft0.channelA().size(); ++i) {
      writeChannel(ft0.channelA()[i], aod::gfwft0channel::FT0A, ft0.amplitudeA()[i], 0);
    }
    for (std::size_t i = 0; i < ft0.channelC().size(); ++i) {
      const auto channelId = static_cast<uint16_t>(ft0.channelC()[i] + Ft0IndexA);
      writeChannel(channelId, aod::gfwft0channel::FT0C, ft0.amplitudeC()[i], 1);
    }
  }

  void process(soa::Filtered<CollisionsWithInfo>::iterator const& collision, aod::BCsWithTimestamps const&, aod::FT0s const&, soa::Filtered<TracksWithPid> const& tracks, aod::V0Datas const& v0s)
  {
    if (!collision.sel8()) {
      return;
    }
    if (!cfgEvSelRCTflags.value.empty() && !rctChecker(collision)) {
      return;
    }

    const auto bc = collision.bc_as<aod::BCsWithTimestamps>();
    int nKept = 0;
    int nForMultCorr = 0;
    for (const auto& track : tracks) {
      if (!passProducerTrackCuts(track)) {
        continue;
      }
      const uint64_t bits = packTrackSel(track);
      const bool passLoose = !cfgRequireLooseTrackBits || ((bits & aod::gfwtrack::LooseSkimMask) == aod::gfwtrack::LooseSkimMask);
      if (!passLoose) {
        continue;
      }
      ++nKept;
      if ((bits & aod::gfwtrack::MultCorrTrackMask) == aod::gfwtrack::MultCorrTrackMask) {
        ++nForMultCorr;
      }
    }
    if (nKept == 0 && cfgSkipEmptyEvents) {
      return;
    }

    const float cent = centrality(collision);
    outputCollisions(bc.runNumber(), collision.posZ(), cent, static_cast<float>(nKept), bc.timestamp(), packEventSel(collision, cent, static_cast<float>(nForMultCorr)));
    registry.fill(HIST("events"), 0.5);
    fillFT0Channels(collision, outputCollisions.lastIndex());
    fillV0Candidates(collision, v0s, tracks);

    for (const auto& track : tracks) {
      if (!passProducerTrackCuts(track)) {
        continue;
      }
      const uint64_t bits = packTrackSel(track);
      const bool passLoose = !cfgRequireLooseTrackBits || ((bits & aod::gfwtrack::LooseSkimMask) == aod::gfwtrack::LooseSkimMask);
      if (!passLoose) {
        continue;
      }
      fillTrack(track, bits);
    }
  }
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{
    adaptAnalysisTask<FlowGfwDerivedProducer>(cfgc),
  };
}
