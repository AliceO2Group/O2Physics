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
/// \file forwardCorrelations.cxx
///
/// \brief TPC-MFT / TPC-FT0A / TPC-FT0C / MFT-FT0A / FT0A-FT0C correlations from the forward correlations derived data model
/// \author Alexian Lejeune <alexian.lejeune@cern.ch>, Czech Technical University in Prague

#include "PWGCF/Core/CorrelationContainer.h"
#include "PWGCF/TwoParticleCorrelations/DataModel/forwardCorrelationsDerived.h"

#include "Common/Core/RecoDecay.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/MathConstants.h>
#include <DataFormatsParameters/GRPMagField.h>
#include <Framework/ASoAHelpers.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/BinningPolicy.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/runDataProcessing.h>
#include <MathUtils/Utils.h>

#include <TH1.h>
#include <TH3.h>
#include <THn.h>
#include <TRandom.h>
#include <TString.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::constants::math;

enum CorrelationCase {
  TpcMft = 0,
  TpcFt0a,
  TpcFt0c,
  MftFt0a,
  Ft0aFt0c
};

enum FITIndex {
  isFT0A = 0,
  isFT0C = 1
};

enum FT0DetectorChannels {
  FT0AInnerRingMin = 0,
  FT0AInnerRingMax = 31,
  FT0AOuterRingMin = 32,
  FT0AOuterRingMax = 95,
  FT0CInnerRingMin = 96,
  FT0CInnerRingMax = 143,
  FT0COuterRingMin = 144,
  FT0COuterRingMax = 207
};

enum FT0InnerOrOuter {
  FT0Error,
  FT0InnerRing,
  FT0OuterRing,
  NFT0InnerOrOuterSteps
};

enum MftTrackAmbiguityStep {
  AllMftTracks = 0,
  AfterTrackSelection,
  AmbiguousTracks,
  NonAmbiguousTracks,
  NMftAmbiguitySteps
};

enum MftTrackSelectionStep {
  NoSelection = 0,
  Eta,
  Cluster,
  Pt,
  DCAxy,
  DCAz,
  Chi2OverNdf,
  Phi,
  IsLTF,
  IsCA,
  NMftTrackSelectionSteps
};

static constexpr std::array<std::string_view, 5> WhatCorrelationCase = {"TpcMft/", "TpcFt0a/", "TpcFt0c/", "MftFt0a/", "Ft0aFt0c/"};
static constexpr std::array<std::string_view, 5> WhatTrigHist = {"Trig_hist_TPC_MFT", "Trig_hist_TPC_FT0A", "Trig_hist_TPC_FT0C", "Trig_hist_MFT_FT0A", "Trig_hist_FT0A_FT0C"};

struct ForwardCorrelations {

  struct : ConfigurableGroup {
    std::string prefix = "ConfigCcdb_group";
    Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "Address of the CCDB to browse"};
    Configurable<int64_t> noLaterThan{"noLaterThan", std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count(), "Latest acceptable timestamp of creation for the object"};
  } configCcdb;

  struct : ConfigurableGroup {
    std::string prefix = "ConfigTask_group";
    Configurable<bool> doEtaDependentFlow{"doEtaDependentFlow", false, "Flag to know if eta dependent flow should be done"};
    Configurable<bool> doVariationContainers{"doVariationContainers", false, "Flag to know if variation containers should be filled"};
    Configurable<int> nMixedEvents{"nMixedEvents", 5, "Number of mixed events per event"};
    Configurable<int> nSamples{"nSamples", 10, "number of different samples for correlations"};
    Configurable<bool> removeQAForSystematics{"removeQAForSystematics", false, "Remove QA plots for systematics, deactivate all plots except trigger hist"};
    Configurable<bool> useEfficiencyCorrection{"useEfficiencyCorrection", false, "Choose to use or not use efficiency correction, if not used, weight is set to 1"};
    Configurable<std::string> loadEfficienciesForTpc{"loadEfficienciesForTpc", "", "Ccdb path to Tpc tracks efficiency correction"};
    Configurable<std::string> loadEfficienciesForMft{"loadEfficienciesForMft", "", "Ccdb path to Mft tracks efficiency correction"};
    Configurable<std::string> loadEfficienciesForNch{"loadEfficienciesForNch", "", "Ccdb path to Nch estimation efficiency correction"};
    Configurable<std::string> loadCentralityWeight{"loadCentralityWeight", "", "Ccdb path to centrality weight correction"};
  } configTask;

  struct : ConfigurableGroup {
    std::string prefix = "ConfigCollision_group";
    Configurable<bool> useCentrality{"useCentrality", false, "use centrality instead of multiplicity"};
    Configurable<bool> useWeightedCentrality{"useWeightedCentrality", false, "use the centrality-weight-corrected centrality instead of the raw one"};
    Configurable<bool> useMultiplicityFromTracks{"useMultiplicityFromTracks", false, "Use multiplicity from counting central tracks instead of the stored collision multiplicity"};
    Configurable<bool> useCorrectedMultiplicityFromTracks{"useCorrectedMultiplicityFromTracks", false, "If useMultiplicityFromTracks, use the efficiency-corrected count instead of the raw track count"};
    Configurable<int> maxCentrality{"maxCentrality", 20, "maximum centrality"};
    Configurable<int> minCentrality{"minCentrality", 0, "minimum centrality"};
    Configurable<int> maxMultiplicity{"maxMultiplicity", 300, "maximum multiplicity selection for collision"};
    Configurable<int> minMultiplicity{"minMultiplicity", 0, "minimum multiplicity selection for collision"};
    Configurable<float> zVertexMax{"zVertexMax", 10.0f, "Accepted z-vertex range (final cut re-applied on top of the one baked into the derived data)"};
  } configCollision;

  struct : ConfigurableGroup {
    std::string prefix = "ConfigCentral_group";
    Configurable<float> etaCentralTrackMax{"etaCentralTrackMax", 0.8f, "max. eta of central tracks"};
    Configurable<float> ptCentralTrackMin{"ptCentralTrackMin", 0.2f, "min. pT of central tracks"};
    Configurable<float> ptCentralTrackMax{"ptCentralTrackMax", 10.0f, "max. pT of central tracks"};
    Configurable<float> minTpcClusters{"minTpcClusters", 50.0f, "cut for minimum TPC clusters"};
    Configurable<float> minTpcCrossedRows{"minTpcCrossedRows", 70.0f, "cut for minimum TPC crossed rows"};
    Configurable<float> minItsClusters{"minItsClusters", 5.0f, "cut for minimum ITS clusters"};
    Configurable<bool> isApplyIndexOrdering{"isApplyIndexOrdering", false, "apply track1.index() <= track2.index() cut"};
    Configurable<bool> isApplyPtOrderingSameEvent{"isApplyPtOrderingSameEvent", false, "apply track1.pt() <= track2.pt() cut"};
    Configurable<bool> isApplyPtOrderingMixedEvent{"isApplyPtOrderingMixedEvent", false, "apply track1.pt() <= track2.pt() cut"};
    Configurable<bool> isApplySameTrackCut{"isApplySameTrackCut", false, "apply track1 == track2 cut"};
  } configCentral;

  struct : ConfigurableGroup {
    std::string prefix = "ConfigMft_group";
    Configurable<float> etaMftTrackMax{"etaMftTrackMax", -2.4f, "Maximum value for the eta of MFT tracks when used in cut function"};
    Configurable<float> etaMftTrackMin{"etaMftTrackMin", -3.36f, "Minimum value for the eta of MFT tracks when used in cut function"};
    Configurable<float> maxChi2OverNdf{"maxChi2OverNdf", 1000.f, "maximum chi2/ndf for MFT tracks"};
    Configurable<bool> useMftChi2OverNdfCut{"useMftChi2OverNdfCut", false, "use mft track chi2/ndf cut"};
    Configurable<int> nClustersMftTrack{"nClustersMftTrack", 5, "Minimum number of clusters for the reconstruction of MFT tracks"};
    Configurable<bool> cutOnDcaXY{"cutOnDcaXY", false, "if true, cut on DCA XY"};
    Configurable<bool> cutOnDcaZ{"cutOnDcaZ", false, "if true, cut on DCA Z"};
    Configurable<float> mftMaxDCAxy{"mftMaxDCAxy", 2.0f, "Cut on dcaXY for MFT tracks"};
    Configurable<float> mftMaxDCAz{"mftMaxDCAz", 2.0f, "Cut on dcaZ for MFT tracks"};
    Configurable<float> ptMftTrackMin{"ptMftTrackMin", 0.f, "min value of MFT tracks pT when used in cut function"};
    Configurable<float> ptMftTrackMax{"ptMftTrackMax", 10.0f, "max value of MFT tracks pT when used in cut function"};
    Configurable<bool> useMftPtCut{"useMftPtCut", false, "if true, use the Mft pt function cut"};
    Configurable<float> phiMftTrackMin{"phiMftTrackMin", 0.1, "Minimum value for the phi of MFT tracks when used in cut function"};
    Configurable<float> phiMftTrackMiddleMin{"phiMftTrackMiddleMin", PI - 0.1, "cut to remove before phi = pi for MFT tracks when used in cut function"};
    Configurable<float> phiMftTrackMiddleMax{"phiMftTrackMiddleMax", PI + 0.1, "cut to remove after phi = pi for MFT tracks when used in cut function"};
    Configurable<float> phiMftTrackMax{"phiMftTrackMax", TwoPI - 0.1, "Maximum value for the phi of MFT tracks when used in cut function"};
    Configurable<bool> useMftPhiCut{"useMftPhiCut", false, "if true, use the Mft phi function cut"};
    Configurable<bool> useOnlyCATracks{"useOnlyCATracks", false, "if true, use strictly MFT tracks reconstructed with CA algo."};
    Configurable<bool> useOnlyLTFTracks{"useOnlyLTFTracks", false, "if true, use strictly MFT tracks reconstructed with LTF algo."};
    Configurable<bool> cutAmbiguousMftTracks{"cutAmbiguousMftTracks", false, "if true, reject MFT tracks flagged as ambiguous (isAmbiguous column) instead of just tagging them"};
  } configMft;

  struct : ConfigurableGroup {
    std::string prefix = "ConfigFit_group";
    Configurable<bool> discriminateInnerOrOuter{"discriminateInnerOrOuter", false, "if true, fill correlationContainer with either Inner or Outer ring index for FIT, if false, fill with real eta information"};
  } configFit;

  struct : ConfigurableGroup {
    std::string prefix = "ConfigAxis_group";
    ConfigurableAxis binsMixingMultiplicity{"binsMixingMultiplicity", {VARIABLE_WIDTH, 0, 5, 10, 20, 30, 40, 50, 100.1}, "multiplicity bins for event mixing"};
    ConfigurableAxis binsMixingVertex{"binsMixingVertex", {20, -10, 10}, "vertex bins for event mixing"};
    ConfigurableAxis axisCentrality{"axisCentrality", {VARIABLE_WIDTH, 0, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100}, "centrality axis for histograms"};
    ConfigurableAxis axisChi2Ndf{"axisChi2Ndf", {100, 0, 100}, "chi2/ndf axis for MFT histograms"};
    ConfigurableAxis axisNClusters{"axisNClusters", {9, 1, 10}, "axis for number of clusters of MFT tracks"};
    ConfigurableAxis axisEtaEfficiency{"axisEtaEfficiency", {1, -1.0, 1.0}, "eta axis for efficiency histograms"};
    ConfigurableAxis axisEtaAssociated{"axisEtaAssociated", {48, -4, -2}, "eta axis for associated-side histograms"};
    ConfigurableAxis axisEtaTrigger{"axisEtaTrigger", {48, -1, 1}, "eta axis for trigger-side histograms"};
    ConfigurableAxis axisDcaXY{"axisDcaXY", {100, 0, 2}, "dcaXY axis for MFT histograms"};
    ConfigurableAxis axisDcaZ{"axisDcaZ", {100, -2, 2}, "dcaZ axis for MFT histograms"};
    ConfigurableAxis axisDeltaPhi{"axisDeltaPhi", {72, -PIHalf, PIHalf * 3}, "delta phi axis for histograms"};
    ConfigurableAxis axisDeltaEta{"axisDeltaEta", {48, -2.4, 2.4}, "delta eta axis for histograms"};
    ConfigurableAxis axisMultiplicity{"axisMultiplicity", {VARIABLE_WIDTH, 0, 5, 10, 20, 30, 40, 50, 100.1}, "multiplicity axis for histograms"};
    ConfigurableAxis axisPhi{"axisPhi", {72, 0, TwoPI}, "phi axis for histograms"};
    ConfigurableAxis axisPt{"axisPt", {72, 0, 36}, "pt axis for histograms"};
    ConfigurableAxis axisPtAssoc{"axisPtAssoc", {VARIABLE_WIDTH, 0.2, 0.5, 1, 1.5, 2, 3, 4, 6, 10}, "pt associated axis for histograms"};
    ConfigurableAxis axisPtEfficiency{"axisPtEfficiency", {VARIABLE_WIDTH, 0.2, 10}, "pt axis for efficiency histograms"};
    ConfigurableAxis axisPtTrigger{"axisPtTrigger", {VARIABLE_WIDTH, 0.2, 0.5, 1, 1.5, 2, 3, 4, 6, 10}, "pt trigger axis for histograms"};
    ConfigurableAxis axisVertex{"axisVertex", {20, -10, 10}, "vertex axis for histograms"};
    ConfigurableAxis axisVertexEfficiency{"axisVertexEfficiency", {1, -10, 10}, "vertex axis for efficiency histograms"};
    ConfigurableAxis axisSamples{"axisSamples", {10, 0, 10}, "sample axis for correlation containers"};
  } configAxis;

  SliceCache cache;
  Service<o2::ccdb::BasicCCDBManager> ccdb{};

  TH3D* mEfficiencyTpc = nullptr;
  TH3D* mEfficiencyMft = nullptr;
  TH1D* mEfficiencyNch = nullptr;
  TH1D* mCentralityWeight = nullptr;
  bool areCorrectionsLoaded = false;

  HistogramRegistry registry{"registry"};

  OutputObj<CorrelationContainer> sameEventTpcMft{"sameEvent_TPC_MFT"};
  OutputObj<CorrelationContainer> mixedEventTpcMft{"mixedEvent_TPC_MFT"};
  OutputObj<CorrelationContainer> sameEventTpcFt0a{"sameEvent_TPC_FT0A"};
  OutputObj<CorrelationContainer> mixedEventTpcFt0a{"mixedEvent_TPC_FT0A"};
  OutputObj<CorrelationContainer> sameEventTpcFt0c{"sameEvent_TPC_FT0C"};
  OutputObj<CorrelationContainer> mixedEventTpcFt0c{"mixedEvent_TPC_FT0C"};
  OutputObj<CorrelationContainer> sameEventMftFt0a{"sameEvent_MFT_FT0A"};
  OutputObj<CorrelationContainer> mixedEventMftFt0a{"mixedEvent_MFT_FT0A"};
  OutputObj<CorrelationContainer> sameEventFt0aFt0c{"sameEvent_FT0A_FT0C"};
  OutputObj<CorrelationContainer> mixedEventFt0aFt0c{"mixedEvent_FT0A_FT0C"};

  Preslice<aod::ForwardDerivedCentralTracks> perColCentralTracks = aod::fwdcorrderivedcentraltrk::forwardDerivedCollisionId;
  Preslice<aod::ForwardDerivedMftTracks> perColMftTracks = aod::fwdcorrderivedmfttrk::forwardDerivedCollisionId;
  Preslice<aod::ForwardDerivedFt0aPseudoTracks> perColFt0aTracks = aod::fwdcorrderivedfit::forwardDerivedCollisionId;
  Preslice<aod::ForwardDerivedFt0cPseudoTracks> perColFt0cTracks = aod::fwdcorrderivedfit::forwardDerivedCollisionId;

  template <CorrelationCase Case>
  void addHistograms()
  {
    registry.add(Form("%shEtaTrigger", WhatCorrelationCase[Case].data()), "", {HistType::kTH1D, {configAxis.axisEtaTrigger}});
    registry.add(Form("%shPhiTrigger", WhatCorrelationCase[Case].data()), "", {HistType::kTH1D, {configAxis.axisPhi}});
    registry.add(Form("%shPtTrigger", WhatCorrelationCase[Case].data()), "", {HistType::kTH1D, {configAxis.axisPt}});
    registry.add(Form("%shYieldsTrigger", WhatCorrelationCase[Case].data()), "", {HistType::kTH3F, {configAxis.axisMultiplicity, configAxis.axisPt, configAxis.axisEtaTrigger}});
    registry.add(Form("%shEtaPhiTrigger", WhatCorrelationCase[Case].data()), "", {HistType::kTH3F, {configAxis.axisMultiplicity, configAxis.axisEtaTrigger, configAxis.axisPhi}});
    registry.add(Form("%shEtaAssociated", WhatCorrelationCase[Case].data()), "", {HistType::kTH1D, {configAxis.axisEtaAssociated}});
    registry.add(Form("%shPhiAssociated", WhatCorrelationCase[Case].data()), "", {HistType::kTH1D, {configAxis.axisPhi}});
    registry.add(Form("%shEtaPhiAssociated", WhatCorrelationCase[Case].data()), "", {HistType::kTH3F, {configAxis.axisMultiplicity, configAxis.axisEtaAssociated, configAxis.axisPhi}});
  }

  void addMftHistograms()
  {
    if (registry.contains(HIST("Mft/hMftTracksSelection"))) {
      return;
    }
    registry.add("Mft/hAmbiguityOfMftTracks", "", {HistType::kTH1D, {{MftTrackAmbiguityStep::NMftAmbiguitySteps, -0.5, +MftTrackAmbiguityStep::NMftAmbiguitySteps - 0.5}}});
    registry.add("Mft/hMftTracksSelection", "", {HistType::kTH1D, {{MftTrackSelectionStep::NMftTrackSelectionSteps, -0.5, +MftTrackSelectionStep::NMftTrackSelectionSteps - 0.5}}});
    registry.add("Mft/hChi2OverNdfMft", "", {HistType::kTH1D, {configAxis.axisChi2Ndf}});
    registry.add("Mft/hPtMft", "", {HistType::kTH1D, {configAxis.axisPt}});
    registry.add("Mft/hPtVsClustersLTF", "", {HistType::kTH2D, {configAxis.axisPt, configAxis.axisNClusters}});
    registry.add("Mft/hPtVsClustersCA", "", {HistType::kTH2D, {configAxis.axisPt, configAxis.axisNClusters}});
    registry.add("Mft/hDcaXYMft", "", {HistType::kTH1D, {configAxis.axisDcaXY}});
    registry.add("Mft/hDcaZMft", "", {HistType::kTH1D, {configAxis.axisDcaZ}});
    registry.add("Mft/hNMftTracks", "", {HistType::kTH1F, {configAxis.axisMultiplicity}});
  }

  void init(InitContext&)
  {
    ccdb->setURL(configCcdb.ccdbUrl);
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    ccdb->setCreatedNotAfter(std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count());

    if (!configTask.removeQAForSystematics) {
      registry.add("hVtxZ", "v_{z} (cm)", {HistType::kTH1D, {configAxis.axisVertex}});
      registry.add("hNTracks", "", {HistType::kTH1F, {configAxis.axisMultiplicity}});
      registry.add("hMultiplicityUsed", "", {HistType::kTH1D, {configAxis.axisMultiplicity}});
      registry.add("hCentralityUsed", "", {HistType::kTH1D, {configAxis.axisCentrality}});
      registry.add("hMagneticField", "", {HistType::kTH1D, {{100, -10, 10}}});
    }

    std::vector<AxisSpec> const corrAxis = {{configAxis.axisDeltaEta, "#Delta#eta"},
                                            {configAxis.axisPtAssoc, "p_{T} (GeV/c)"},
                                            {configAxis.axisPtTrigger, "p_{T} (GeV/c)"},
                                            {configAxis.axisMultiplicity, "multiplicity"},
                                            {configAxis.axisDeltaPhi, "#Delta#varphi (rad)"},
                                            {configAxis.axisVertex, "z-vtx (cm)"}};
    std::vector<AxisSpec> const corrAxisEta = {{configAxis.axisSamples, "sampling"},
                                               {configAxis.axisVertex, "z-vtx (cm)"},
                                               {configAxis.axisEtaAssociated, "#eta_{associated}"},
                                               {configAxis.axisEtaTrigger, "#eta_{trigger}"},
                                               {configAxis.axisDeltaPhi, "#Delta#varphi (rad)"},
                                               {configAxis.axisDeltaEta, "#Delta#eta"}};
    std::vector<AxisSpec> const corrAxisVariations = {{configAxis.axisSamples, "sampling"},
                                                      {configAxis.axisVertex, "z-vtx (cm)"},
                                                      {configAxis.axisPtTrigger, "p_{T} (GeV/c)"},
                                                      {configAxis.axisMultiplicity, "multiplicity"},
                                                      {configAxis.axisDeltaPhi, "#Delta#varphi (rad)"},
                                                      {configAxis.axisDeltaEta, "#Delta#eta"}};
    std::vector<AxisSpec> const effAxis = {{configAxis.axisEtaEfficiency, "#eta"},
                                           {configAxis.axisPtEfficiency, "p_{T} (GeV/c)"},
                                           {configAxis.axisVertexEfficiency, "z-vtx (cm)"}};

    auto const& corrAxisUsed = configTask.doEtaDependentFlow ? corrAxisEta : (configTask.doVariationContainers ? corrAxisVariations : corrAxis);

    if (doprocessSameTpcMftChCh || doprocessMixedTpcMftChCh) {
      if (!configTask.removeQAForSystematics) {
        addHistograms<TpcMft>();
        addMftHistograms();
      }
      registry.add(WhatTrigHist[TpcMft].data(), "", {HistType::kTHnSparseF, {{configAxis.axisSamples, configAxis.axisVertex, configTask.doEtaDependentFlow ? configAxis.axisEtaTrigger : configAxis.axisPtTrigger}}});
      sameEventTpcMft.setObject(new CorrelationContainer("sameEvent_TPC_MFT", "sameEvent_TPC_MFT", corrAxisUsed, effAxis, {}));
      mixedEventTpcMft.setObject(new CorrelationContainer("mixedEvent_TPC_MFT", "mixedEvent_TPC_MFT", corrAxisUsed, effAxis, {}));
    }
    if (doprocessSameTpcFt0aChCh || doprocessMixedTpcFt0aChCh) {
      if (!configTask.removeQAForSystematics) {
        addHistograms<TpcFt0a>();
      }
      registry.add(WhatTrigHist[TpcFt0a].data(), "", {HistType::kTHnSparseF, {{configAxis.axisSamples, configAxis.axisVertex, configTask.doEtaDependentFlow ? configAxis.axisEtaTrigger : configAxis.axisPtTrigger}}});
      sameEventTpcFt0a.setObject(new CorrelationContainer("sameEvent_TPC_FT0A", "sameEvent_TPC_FT0A", corrAxisUsed, effAxis, {}));
      mixedEventTpcFt0a.setObject(new CorrelationContainer("mixedEvent_TPC_FT0A", "mixedEvent_TPC_FT0A", corrAxisUsed, effAxis, {}));
    }
    if (doprocessSameTpcFt0cChCh || doprocessMixedTpcFt0cChCh) {
      if (!configTask.removeQAForSystematics) {
        addHistograms<TpcFt0c>();
      }
      registry.add(WhatTrigHist[TpcFt0c].data(), "", {HistType::kTHnSparseF, {{configAxis.axisSamples, configAxis.axisVertex, configTask.doEtaDependentFlow ? configAxis.axisEtaTrigger : configAxis.axisPtTrigger}}});
      sameEventTpcFt0c.setObject(new CorrelationContainer("sameEvent_TPC_FT0C", "sameEvent_TPC_FT0C", corrAxisUsed, effAxis, {}));
      mixedEventTpcFt0c.setObject(new CorrelationContainer("mixedEvent_TPC_FT0C", "mixedEvent_TPC_FT0C", corrAxisUsed, effAxis, {}));
    }
    if (doprocessSameMftFt0aChCh || doprocessMixedMftFt0aChCh) {
      if (!configTask.removeQAForSystematics) {
        addHistograms<MftFt0a>();
        addMftHistograms();
      }
      registry.add(WhatTrigHist[MftFt0a].data(), "", {HistType::kTHnSparseF, {{configAxis.axisSamples, configAxis.axisVertex, configTask.doEtaDependentFlow ? configAxis.axisEtaTrigger : configAxis.axisPtTrigger}}});
      sameEventMftFt0a.setObject(new CorrelationContainer("sameEvent_MFT_FT0A", "sameEvent_MFT_FT0A", corrAxisUsed, effAxis, {}));
      mixedEventMftFt0a.setObject(new CorrelationContainer("mixedEvent_MFT_FT0A", "mixedEvent_MFT_FT0A", corrAxisUsed, effAxis, {}));
    }
    if (doprocessSameFt0aFt0c || doprocessMixedFt0aFt0c) {
      if (!configTask.removeQAForSystematics) {
        addHistograms<Ft0aFt0c>();
      }
      registry.add(WhatTrigHist[Ft0aFt0c].data(), "", {HistType::kTHnSparseF, {{configAxis.axisSamples, configAxis.axisVertex, configTask.doEtaDependentFlow ? configAxis.axisEtaTrigger : configAxis.axisPtTrigger}}});
      sameEventFt0aFt0c.setObject(new CorrelationContainer("sameEvent_FT0A_FT0C", "sameEvent_FT0A_FT0C", corrAxisUsed, effAxis, {}));
      mixedEventFt0aFt0c.setObject(new CorrelationContainer("mixedEvent_FT0A_FT0C", "mixedEvent_FT0A_FT0C", corrAxisUsed, effAxis, {}));
    }
  }

  // =========================
  //      QA fillers
  // =========================

  template <CorrelationCase Case>
  void fillTriggerQa(float multiplicity, float const& eta, float const& phi, float const& pt)
  {
    registry.fill(HIST(WhatCorrelationCase[Case]) + HIST("hPtTrigger"), pt);
    registry.fill(HIST(WhatCorrelationCase[Case]) + HIST("hEtaTrigger"), eta);
    registry.fill(HIST(WhatCorrelationCase[Case]) + HIST("hPhiTrigger"), phi);
    registry.fill(HIST(WhatCorrelationCase[Case]) + HIST("hYieldsTrigger"), multiplicity, pt, eta);
    registry.fill(HIST(WhatCorrelationCase[Case]) + HIST("hEtaPhiTrigger"), multiplicity, eta, phi);
  }

  template <CorrelationCase Case>
  void fillAssociatedQa(float multiplicity, float const& eta, float const& phi)
  {
    registry.fill(HIST(WhatCorrelationCase[Case]) + HIST("hEtaAssociated"), eta);
    registry.fill(HIST(WhatCorrelationCase[Case]) + HIST("hPhiAssociated"), phi);
    registry.fill(HIST(WhatCorrelationCase[Case]) + HIST("hEtaPhiAssociated"), multiplicity, eta, phi);
  }

  // =========================
  //      Estimators (read back from the derived collision columns)
  // =========================

  template <typename TCollision>
  float getMultiplicityEstimator(TCollision const& collision, bool isSameEvent)
  {
    float multiplicity = collision.multiplicity();
    if (isSameEvent && !configTask.removeQAForSystematics) {
      registry.fill(HIST("hMultiplicityUsed"), multiplicity);
    }
    return multiplicity;
  }

  template <typename TCollision>
  float getCentralityEstimator(TCollision const& collision, bool isSameEvent)
  {
    float centrality = configCollision.useWeightedCentrality ? collision.centralityWeighted() : collision.centrality();
    if (isSameEvent && !configTask.removeQAForSystematics) {
      registry.fill(HIST("hCentralityUsed"), centrality);
    }
    return centrality;
  }

  // Note: tracks are already restricted to the eta/pt/global-track window by the Filters applied
  // in forwardCorrelationsProducer.cxx at write time, so (unlike isAcceptedCentralTrack) no extra
  // cut is re-applied here -- same behaviour as the eta/pt-only check in taskFlow.cxx's version.
  template <typename TTracks>
  float getCorrectedMultiplicity(TTracks const& tracks)
  {
    float trackCounter = 0.f;
    for (auto const& track : tracks) {
      auto weightMultiplicity = 1.0f;
      if (configTask.useEfficiencyCorrection && mEfficiencyNch) {
        int ptBin = mEfficiencyNch->FindBin(track.pt());
        float efficiencyNch = mEfficiencyNch->GetBinContent(ptBin);
        if (efficiencyNch != 0) {
          weightMultiplicity = 1.f / efficiencyNch;
        }
      }
      trackCounter += weightMultiplicity;
    }
    return trackCounter;
  }

  bool getCentralityWeight(float& weightCent, float centrality)
  {
    float weight = 1.;
    if (mCentralityWeight) {
      weight = mCentralityWeight->GetBinContent(mCentralityWeight->FindBin(centrality));
    }
    if (weight == 0) {
      return false;
    }
    weightCent = weight;
    return true;
  }

  int getMagneticField(uint64_t timestamp)
  {
    static o2::parameters::GRPMagField* grpo = nullptr;
    if (grpo == nullptr) {
      grpo = ccdb->getForTimeStamp<o2::parameters::GRPMagField>("/GLO/Config/GRPMagField", timestamp);
      if (grpo == nullptr) {
        LOGF(fatal, "GRP object not found for timestamp %llu", timestamp);
        return 0;
      }
    }
    return grpo->getNominalL3Field();
  }

  void loadEfficiencyCorrection(uint64_t timestamp)
  {
    if (areCorrectionsLoaded) {
      return;
    }
    if (!configTask.loadEfficienciesForTpc.value.empty()) {
      mEfficiencyTpc = ccdb->getForTimeStamp<TH3D>(configTask.loadEfficienciesForTpc, timestamp);
      if (mEfficiencyTpc == nullptr) {
        LOGF(fatal, "Could not load efficiency histogram for TPC tracks from %s", configTask.loadEfficienciesForTpc.value.c_str());
      }
    }
    if (!configTask.loadEfficienciesForMft.value.empty()) {
      mEfficiencyMft = ccdb->getForTimeStamp<TH3D>(configTask.loadEfficienciesForMft, timestamp);
      if (mEfficiencyMft == nullptr) {
        LOGF(fatal, "Could not load efficiency histogram for MFT tracks from %s", configTask.loadEfficienciesForMft.value.c_str());
      }
    }
    if (!configTask.loadEfficienciesForNch.value.empty()) {
      mEfficiencyNch = ccdb->getForTimeStamp<TH1D>(configTask.loadEfficienciesForNch, timestamp);
      if (!mEfficiencyNch) {
        LOGF(fatal, "Could not load efficiency histogram for Nch estimator from %s", configTask.loadEfficienciesForNch.value.c_str());
      }
    }
    if (!configTask.loadCentralityWeight.value.empty()) {
      mCentralityWeight = ccdb->getForTimeStamp<TH1D>(configTask.loadCentralityWeight, timestamp);
      if (mCentralityWeight == nullptr) {
        LOGF(fatal, "Could not load centrality weight correction from %s", configTask.loadCentralityWeight.value.c_str());
      }
    }
    areCorrectionsLoaded = true;
  }

  bool getEfficiencyCorrectionTpc(float& weightTpc, float pt, float eta, float vertex)
  {
    float efficiencyTpc = 1.;
    if (mEfficiencyTpc) {
      int ptBin = mEfficiencyTpc->GetXaxis()->FindBin(pt);
      int etaBin = mEfficiencyTpc->GetYaxis()->FindBin(eta);
      int vertexBin = mEfficiencyTpc->GetZaxis()->FindBin(vertex);
      efficiencyTpc = mEfficiencyTpc->GetBinContent(ptBin, etaBin, vertexBin);
    }
    if (efficiencyTpc == 0) {
      return false;
    }
    weightTpc = 1. / efficiencyTpc;
    return true;
  }

  bool getEfficiencyCorrectionMft(float& weightMft, float pt, float eta, float vertex)
  {
    float efficiencyMft = 1.;
    if (mEfficiencyMft) {
      int ptBin = mEfficiencyMft->GetXaxis()->FindBin(pt);
      int etaBin = mEfficiencyMft->GetYaxis()->FindBin(eta);
      int vertexBin = mEfficiencyMft->GetZaxis()->FindBin(vertex);
      efficiencyMft = mEfficiencyMft->GetBinContent(ptBin, etaBin, vertexBin);
    }
    if (efficiencyMft == 0) {
      return false;
    }
    weightMft = 1. / efficiencyMft;
    return true;
  }

  int isInnerOrOuter(int channelId, int fitType)
  {
    if (fitType == isFT0C) {
      if (channelId >= FT0DetectorChannels::FT0CInnerRingMin && channelId <= FT0DetectorChannels::FT0CInnerRingMax) {
        return FT0InnerOrOuter::FT0InnerRing;
      } else if (channelId >= FT0DetectorChannels::FT0COuterRingMin && channelId <= FT0DetectorChannels::FT0COuterRingMax) {
        return FT0InnerOrOuter::FT0OuterRing;
      }
      LOGF(fatal, "Channel ID %d out of range for FT0C", channelId);
      return FT0InnerOrOuter::FT0Error;
    } else if (fitType == isFT0A) {
      if (channelId >= FT0DetectorChannels::FT0AInnerRingMin && channelId <= FT0DetectorChannels::FT0AInnerRingMax) {
        return FT0InnerOrOuter::FT0InnerRing;
      } else if (channelId >= FT0DetectorChannels::FT0AOuterRingMin && channelId <= FT0DetectorChannels::FT0AOuterRingMax) {
        return FT0InnerOrOuter::FT0OuterRing;
      }
      LOGF(fatal, "Channel ID %d out of range for FT0A", channelId);
      return FT0InnerOrOuter::FT0Error;
    }
    LOGF(fatal, "Fit type %d is not valid for FT0", fitType);
    return FT0InnerOrOuter::FT0Error;
  }

  // =========================
  //      Cuts
  // =========================

  template <typename TCollision>
  bool isAcceptedCollision(TCollision const& collision)
  {
    if (std::abs(collision.posZ()) >= configCollision.zVertexMax) {
      return false;
    }
    if (!configTask.removeQAForSystematics) {
      registry.fill(HIST("hVtxZ"), collision.posZ());
    }
    return true;
  }

  template <typename TCollision, typename TTracks>
  bool isAcceptedEventActivity(TCollision const& collision, TTracks const& tracks, float& multiplicity, float& centrality, float& centralityWeight)
  {
    if (configCollision.useMultiplicityFromTracks) {
      multiplicity = configCollision.useCorrectedMultiplicityFromTracks ? getCorrectedMultiplicity(tracks) : static_cast<float>(tracks.size());
    } else {
      multiplicity = getMultiplicityEstimator(collision, true);
    }

    centrality = getCentralityEstimator(collision, true);

    if (configCollision.useCentrality) {
      getCentralityWeight(centralityWeight, centrality);
      if (centrality < configCollision.minCentrality || centrality >= configCollision.maxCentrality) {
        return false;
      }
    } else {
      if (multiplicity < configCollision.minMultiplicity || multiplicity >= configCollision.maxMultiplicity) {
        return false;
      }
    }
    if (!configTask.removeQAForSystematics) {
      registry.fill(HIST("hNTracks"), tracks.size());
    }
    return true;
  }

  template <typename TTrack>
  bool isAcceptedCentralTrack(TTrack const& track)
  {
    if (track.tpcNClsFound() < configCentral.minTpcClusters) {
      return false;
    }
    if (track.tpcNClsCrossedRows() < configCentral.minTpcCrossedRows) {
      return false;
    }
    if (track.itsNCls() < configCentral.minItsClusters) {
      return false;
    }
    return true;
  }

  template <typename TTrack>
  bool isAcceptedMftTrack(TTrack const& mftTrack, bool fillHistograms)
  {
    if (mftTrack.eta() > configMft.etaMftTrackMax || mftTrack.eta() < configMft.etaMftTrackMin) {
      return false;
    }
    if (fillHistograms && !configTask.removeQAForSystematics) {
      registry.fill(HIST("Mft/hMftTracksSelection"), MftTrackSelectionStep::Eta);
    }

    if (mftTrack.nClusters() < configMft.nClustersMftTrack) {
      return false;
    }
    if (fillHistograms && !configTask.removeQAForSystematics) {
      registry.fill(HIST("Mft/hMftTracksSelection"), MftTrackSelectionStep::Cluster);
    }

    if (configMft.useMftPtCut && (mftTrack.pt() > configMft.ptMftTrackMax || mftTrack.pt() < configMft.ptMftTrackMin)) {
      return false;
    }
    if (fillHistograms && !configTask.removeQAForSystematics) {
      registry.fill(HIST("Mft/hPtMft"), mftTrack.pt());
      registry.fill(HIST("Mft/hMftTracksSelection"), MftTrackSelectionStep::Pt);
    }

    if (configMft.cutOnDcaXY && std::abs(mftTrack.dcaXY()) > configMft.mftMaxDCAxy) {
      return false;
    }
    if (fillHistograms && !configTask.removeQAForSystematics) {
      registry.fill(HIST("Mft/hMftTracksSelection"), MftTrackSelectionStep::DCAxy);
    }
    if (configMft.cutOnDcaZ && std::abs(mftTrack.dcaZ()) > configMft.mftMaxDCAz) {
      return false;
    }
    if (fillHistograms && !configTask.removeQAForSystematics) {
      registry.fill(HIST("Mft/hDcaXYMft"), mftTrack.dcaXY());
      registry.fill(HIST("Mft/hDcaZMft"), mftTrack.dcaZ());
      registry.fill(HIST("Mft/hMftTracksSelection"), MftTrackSelectionStep::DCAz);
    }

    if (configMft.useMftChi2OverNdfCut) {
      float ndfMftTrack = std::max(2.0f * mftTrack.nClusters() - 5.0f, 1.0f);
      if (mftTrack.chi2() / ndfMftTrack > configMft.maxChi2OverNdf) {
        return false;
      }
    }
    if (fillHistograms && !configTask.removeQAForSystematics) {
      registry.fill(HIST("Mft/hChi2OverNdfMft"), mftTrack.chi2() / std::max(2.0f * mftTrack.nClusters() - 5.0f, 1.0f));
      registry.fill(HIST("Mft/hMftTracksSelection"), MftTrackSelectionStep::Chi2OverNdf);
    }

    if (configMft.useMftPhiCut) {
      auto phiMftTrack = mftTrack.phi();
      o2::math_utils::bringTo02Pi(phiMftTrack);
      if (phiMftTrack > configMft.phiMftTrackMax || phiMftTrack < configMft.phiMftTrackMin ||
          (phiMftTrack > configMft.phiMftTrackMiddleMin && phiMftTrack < configMft.phiMftTrackMiddleMax)) {
        return false;
      }
    }
    if (fillHistograms && !configTask.removeQAForSystematics) {
      registry.fill(HIST("Mft/hMftTracksSelection"), MftTrackSelectionStep::Phi);
    }

    if (mftTrack.isCA()) {
      if (fillHistograms && !configTask.removeQAForSystematics) {
        registry.fill(HIST("Mft/hMftTracksSelection"), MftTrackSelectionStep::IsCA);
        registry.fill(HIST("Mft/hPtVsClustersCA"), mftTrack.pt(), mftTrack.nClusters());
      }
      if (configMft.useOnlyLTFTracks) {
        return false;
      }
    } else {
      if (fillHistograms && !configTask.removeQAForSystematics) {
        registry.fill(HIST("Mft/hMftTracksSelection"), MftTrackSelectionStep::IsLTF);
        registry.fill(HIST("Mft/hPtVsClustersLTF"), mftTrack.pt(), mftTrack.nClusters());
      }
      if (configMft.useOnlyCATracks) {
        return false;
      }
    }

    return true;
  }

  // The ambDegree/isAmbiguous flag is already computed by forwardCorrelationsProducer.cxx; this
  // just reads it back, fills the QA histogram, and (if cutAmbiguousMftTracks is set) tells the
  // caller to reject the track.
  template <typename TTrack>
  bool isAmbiguousMftTrack(TTrack const& mftTrack, bool fillHistograms)
  {
    if (mftTrack.isAmbiguous()) {
      if (fillHistograms && !configTask.removeQAForSystematics) {
        registry.fill(HIST("Mft/hAmbiguityOfMftTracks"), MftTrackAmbiguityStep::AmbiguousTracks);
      }
      return true;
    }
    if (fillHistograms && !configTask.removeQAForSystematics) {
      registry.fill(HIST("Mft/hAmbiguityOfMftTracks"), MftTrackAmbiguityStep::NonAmbiguousTracks);
    }
    return false;
  }

  // =========================
  //      Correlation functions
  // =========================

  // Handles the TPC-MFT case.
  template <typename TTarget, typename TTracksTrig, typename TTracksAssoc>
  void fillCorrelations(TTarget target, CorrelationContainer::CFStep step,
                        TTracksTrig const& tracksTrigger, TTracksAssoc const& tracksAssoc,
                        float multiplicity, float posZ, bool isSameEvent, float centralityWeight)
  {
    auto triggerWeight = 1.0f;
    auto associatedWeight = 1.0f;
    auto loopCounter = 0;
    int sampleIndex = static_cast<int>(gRandom->Uniform(0, configTask.nSamples));

    for (auto const& track1 : tracksTrigger) {
      loopCounter++;

      if (!isAcceptedCentralTrack(track1)) {
        continue;
      }

      float const eta1 = track1.eta();
      float const pt1 = track1.pt();
      float const phi1 = track1.phi();

      if (configTask.useEfficiencyCorrection && !getEfficiencyCorrectionTpc(triggerWeight, pt1, eta1, posZ)) {
        continue;
      }

      target->getTriggerHist()->Fill(step, pt1, multiplicity, posZ, centralityWeight * triggerWeight);
      if (configTask.doEtaDependentFlow) {
        registry.fill(HIST(WhatTrigHist[TpcMft]), sampleIndex, posZ, eta1, centralityWeight * triggerWeight);
      } else if (configTask.doVariationContainers) {
        registry.fill(HIST(WhatTrigHist[TpcMft]), sampleIndex, posZ, pt1, centralityWeight * triggerWeight);
      }

      if (isSameEvent && (step == CorrelationContainer::kCFStepReconstructed) && !configTask.removeQAForSystematics) {
        fillTriggerQa<TpcMft>(multiplicity, eta1, phi1, pt1);
      }

      for (auto const& track2 : tracksAssoc) {

        if (isSameEvent && loopCounter == 1) {
          if (!configTask.removeQAForSystematics) {
            registry.fill(HIST("Mft/hMftTracksSelection"), MftTrackSelectionStep::NoSelection);
          }
          if (!isAcceptedMftTrack(track2, true)) {
            continue;
          }
        } else {
          if (!isAcceptedMftTrack(track2, false)) {
            continue;
          }
        }

        if (isAmbiguousMftTrack(track2, (isSameEvent && loopCounter == 1)) && configMft.cutAmbiguousMftTracks) {
          continue;
        }

        if (configCentral.isApplySameTrackCut && (track1.globalIndex() == track2.globalIndex())) {
          continue;
        }
        if (configCentral.isApplyPtOrderingSameEvent && isSameEvent && (track1.pt() <= track2.pt())) {
          continue;
        }
        if (configCentral.isApplyPtOrderingMixedEvent && !isSameEvent && (track1.pt() <= track2.pt())) {
          continue;
        }
        if (configCentral.isApplyIndexOrdering && (track1.index() <= track2.index())) {
          continue;
        }

        float const eta2 = track2.eta();
        float const pt2 = track2.pt();
        float phi2 = track2.phi();
        o2::math_utils::bringTo02Pi(phi2);

        if (configTask.useEfficiencyCorrection && !getEfficiencyCorrectionMft(associatedWeight, pt2, eta2, posZ)) {
          continue;
        }

        float deltaPhi = RecoDecay::constrainAngle(phi1 - phi2, -PIHalf);

        if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
          target->getPairHist()->Fill(step, eta1 - eta2, pt2, pt1, multiplicity, deltaPhi, posZ,
                                      centralityWeight * triggerWeight * associatedWeight);
        } else if (configTask.doEtaDependentFlow) {
          target->getPairHist()->Fill(step, sampleIndex, posZ, eta2, eta1, deltaPhi, eta1 - eta2,
                                      centralityWeight * triggerWeight * associatedWeight);
        } else {
          target->getPairHist()->Fill(step, sampleIndex, posZ, pt1, multiplicity, deltaPhi, eta1 - eta2,
                                      centralityWeight * triggerWeight * associatedWeight);
        }

        if (isSameEvent && (loopCounter == 1) && (step == CorrelationContainer::kCFStepReconstructed) && !configTask.removeQAForSystematics) {
          fillAssociatedQa<TpcMft>(multiplicity, eta2, phi2);
        }
      } // end of loop over associated tracks
    } // end of loop over trigger tracks
  }

  // Handles TPC-FT0A, TPC-FT0C, MFT-FT0A and FT0A-FT0C: the associated side is always an FT0
  // pseudo-track table, and the trigger side may be central tracks, MFT tracks, or (for the
  // FT0A-FT0C case) FT0A pseudo-tracks itself -- all three look like a plain "track" table in the
  // derived data model, which is what lets a single function cover all four cases.
  template <typename TTarget, typename TTracksTrig, typename TTracksAssoc>
  void fillCorrelationsFIT(TTarget target, CorrelationContainer::CFStep step,
                           TTracksTrig const& tracksTrigger, TTracksAssoc const& tracksAssoc,
                           float multiplicity, float posZ, bool isSameEvent, float centralityWeight)
  {
    constexpr bool TriggerIsMft = std::is_same_v<TTracksTrig, aod::ForwardDerivedMftTracks>;
    constexpr bool TriggerIsFt0 = std::is_same_v<TTracksTrig, aod::ForwardDerivedFt0aPseudoTracks>;
    constexpr bool AssocIsFt0a = std::is_same_v<TTracksAssoc, aod::ForwardDerivedFt0aPseudoTracks>;
    constexpr int assocFitType = AssocIsFt0a ? isFT0A : isFT0C;

    constexpr CorrelationCase Case = TriggerIsFt0 ? Ft0aFt0c : (TriggerIsMft ? MftFt0a : (AssocIsFt0a ? TpcFt0a : TpcFt0c));

    auto triggerWeight = 1.0f;
    auto associatedWeight = 1.0f;
    auto loopCounter = 0;
    int sampleIndex = static_cast<int>(gRandom->Uniform(0, configTask.nSamples));

    for (auto const& track1 : tracksTrigger) {
      loopCounter++;

      if constexpr (TriggerIsMft) {
        if (isSameEvent && loopCounter == 1) {
          if (!configTask.removeQAForSystematics) {
            registry.fill(HIST("Mft/hMftTracksSelection"), MftTrackSelectionStep::NoSelection);
          }
          if (!isAcceptedMftTrack(track1, true)) {
            continue;
          }
        } else {
          if (!isAcceptedMftTrack(track1, false)) {
            continue;
          }
        }
        if (isAmbiguousMftTrack(track1, (isSameEvent && loopCounter == 1)) && configMft.cutAmbiguousMftTracks) {
          continue;
        }
      } else if constexpr (!TriggerIsFt0) { // central tracks
        if (!isAcceptedCentralTrack(track1)) {
          continue;
        }
      }

      float eta1 = track1.eta();
      float phi1 = track1.phi();
      float pt1 = 0.f;

      if constexpr (TriggerIsFt0) {
        pt1 = 0.5f; // dummy "pt" placeholder, consistent with the FT0 trigger convention below
        triggerWeight = track1.amplitudeCorrected();
      } else {
        if constexpr (TriggerIsMft) {
          o2::math_utils::bringTo02Pi(phi1);
        }
        pt1 = track1.pt();
        bool ok = TriggerIsMft ? getEfficiencyCorrectionMft(triggerWeight, pt1, eta1, posZ) : getEfficiencyCorrectionTpc(triggerWeight, pt1, eta1, posZ);
        if (configTask.useEfficiencyCorrection && !ok) {
          continue;
        }
      }

      target->getTriggerHist()->Fill(step, pt1, multiplicity, posZ, centralityWeight * triggerWeight);
      if (configTask.doEtaDependentFlow) {
        registry.fill(HIST(WhatTrigHist[Case]), sampleIndex, posZ, eta1, centralityWeight * triggerWeight);
      } else if (configTask.doVariationContainers) {
        registry.fill(HIST(WhatTrigHist[Case]), sampleIndex, posZ, pt1, centralityWeight * triggerWeight);
      }

      if (isSameEvent && (step == CorrelationContainer::kCFStepReconstructed) && !configTask.removeQAForSystematics) {
        fillTriggerQa<Case>(multiplicity, eta1, phi1, pt1);
      }

      for (auto const& track2 : tracksAssoc) {
        float const eta2 = track2.eta();
        float const phi2 = track2.phi();
        associatedWeight = track2.amplitudeCorrected();

        float deltaPhi = RecoDecay::constrainAngle(phi1 - phi2, -PIHalf);

        if (!configTask.doEtaDependentFlow && !configTask.doVariationContainers) {
          target->getPairHist()->Fill(step, eta1 - eta2, 0.5, pt1, multiplicity, deltaPhi, posZ,
                                      centralityWeight * triggerWeight * associatedWeight);
        } else if (configTask.doEtaDependentFlow) {
          if (!configFit.discriminateInnerOrOuter) {
            target->getPairHist()->Fill(step, sampleIndex, posZ, eta2, eta1, deltaPhi, eta1 - eta2,
                                        centralityWeight * triggerWeight * associatedWeight);
          } else {
            // Matches taskFlow.cxx: for a track trigger (TPC/MFT), the trigger-side axis stays the
            // raw eta1; only when the trigger is itself FT0 (the FT0A-FT0C case) does it become a
            // ring index too.
            float const ring2 = static_cast<float>(isInnerOrOuter(static_cast<int>(track2.channelId()), assocFitType));
            if constexpr (TriggerIsFt0) {
              float const ring1 = static_cast<float>(isInnerOrOuter(static_cast<int>(track1.channelId()), isFT0A));
              target->getPairHist()->Fill(step, sampleIndex, posZ, ring2, ring1, deltaPhi, eta1 - eta2,
                                          centralityWeight * triggerWeight * associatedWeight);
            } else {
              target->getPairHist()->Fill(step, sampleIndex, posZ, ring2, eta1, deltaPhi, eta1 - eta2,
                                          centralityWeight * triggerWeight * associatedWeight);
            }
          }
        } else {
          target->getPairHist()->Fill(step, sampleIndex, posZ, pt1, multiplicity, deltaPhi, eta1 - eta2,
                                      centralityWeight * triggerWeight * associatedWeight);
        }

        if (isSameEvent && (loopCounter == 1) && (step == CorrelationContainer::kCFStepReconstructed) && !configTask.removeQAForSystematics) {
          fillAssociatedQa<Case>(multiplicity, eta2, phi2);
        }
      } // end of loop over associated FT0 pseudo-tracks
    } // end of loop over trigger
  }

  // =========================
  //      Event mixing (one function for all five correlation cases)
  // =========================

  template <typename TTracksTpc, typename TTracksTrig, typename TTracksAssoc, typename TPresliceTrig, typename TPresliceAssoc>
  void mixCollisions(aod::ForwardDerivedCollisions const& collisions, CorrelationContainer::CFStep step,
                     TTracksTpc const& tracksTpc, TTracksTrig const& tracksTrigger, TTracksAssoc const& tracksAssoc,
                     TPresliceTrig const& presliceTrigger, TPresliceAssoc const& presliceAssoc,
                     OutputObj<CorrelationContainer>& corrContainer)
  {
    auto getMultiplicity = [&tracksTpc, this](aod::ForwardDerivedCollisions::iterator const& collision) {
      if (configCollision.useMultiplicityFromTracks) {
        auto slicedTpc = tracksTpc.sliceByCached(aod::fwdcorrderivedcentraltrk::forwardDerivedCollisionId, collision.globalIndex(), this->cache);
        return configCollision.useCorrectedMultiplicityFromTracks ? getCorrectedMultiplicity(slicedTpc) : static_cast<float>(slicedTpc.size());
      }
      return getMultiplicityEstimator(collision, false);
    };

    using MixedBinning = FlexibleBinningPolicy<std::tuple<decltype(getMultiplicity)>, aod::collision::PosZ, decltype(getMultiplicity)>;
    MixedBinning const binningOnVtxAndMult{{getMultiplicity}, {configAxis.binsMixingVertex, configAxis.binsMixingMultiplicity}};

    for (auto const& [collision1, collision2] : soa::selfCombinations(binningOnVtxAndMult, configTask.nMixedEvents, -1, collisions, collisions)) {

      if (!isAcceptedCollision(collision1) || !isAcceptedCollision(collision2)) {
        continue;
      }
      if (collision1.globalIndex() == collision2.globalIndex()) {
        continue;
      }

      loadEfficiencyCorrection(collision1.timestamp());

      auto slicedTpcTracks = tracksTpc.sliceByCached(aod::fwdcorrderivedcentraltrk::forwardDerivedCollisionId, collision1.globalIndex(), cache);
      float multiplicity = 0.f;
      float centrality = -1.f;
      float centralityWeight = 1.f;
      if (!isAcceptedEventActivity(collision1, slicedTpcTracks, multiplicity, centrality, centralityWeight)) {
        continue;
      }

      auto slicedTriggerTracks = tracksTrigger.sliceBy(presliceTrigger, collision1.globalIndex());
      auto slicedAssociatedTracks = tracksAssoc.sliceBy(presliceAssoc, collision2.globalIndex());

      corrContainer->fillEvent(multiplicity, step);
      if constexpr (std::is_same_v<TTracksAssoc, aod::ForwardDerivedMftTracks>) {
        fillCorrelations(corrContainer, step, slicedTriggerTracks, slicedAssociatedTracks, multiplicity, collision1.posZ(), false, centralityWeight);
      } else {
        fillCorrelationsFIT(corrContainer, step, slicedTriggerTracks, slicedAssociatedTracks, multiplicity, collision1.posZ(), false, centralityWeight);
      }
    }
  }

  // =========================
  //      Same-event process functions
  // =========================

  void processSameTpcMftChCh(aod::ForwardDerivedCollisions::iterator const& collision,
                             aod::ForwardDerivedCentralTracks const& tracks,
                             aod::ForwardDerivedMftTracks const& mftTracks)
  {
    if (!isAcceptedCollision(collision)) {
      return;
    }
    loadEfficiencyCorrection(collision.timestamp());
    if (!configTask.removeQAForSystematics) {
      registry.fill(HIST("hMagneticField"), getMagneticField(collision.timestamp()));
    }

    float multiplicity = 0.f, centrality = -1.f, centralityWeight = 1.f;
    if (!isAcceptedEventActivity(collision, tracks, multiplicity, centrality, centralityWeight)) {
      return;
    }

    sameEventTpcMft->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
    fillCorrelations(sameEventTpcMft, CorrelationContainer::kCFStepReconstructed, tracks, mftTracks, multiplicity, collision.posZ(), true, centralityWeight);
  }
  PROCESS_SWITCH(ForwardCorrelations, processSameTpcMftChCh, "Process same-event correlations for TPC-MFT h-h case", false);

  void processSameTpcFt0aChCh(aod::ForwardDerivedCollisions::iterator const& collision,
                              aod::ForwardDerivedCentralTracks const& tracks,
                              aod::ForwardDerivedFt0aPseudoTracks const& ft0aTracks)
  {
    if (!isAcceptedCollision(collision)) {
      return;
    }
    loadEfficiencyCorrection(collision.timestamp());

    float multiplicity = 0.f, centrality = -1.f, centralityWeight = 1.f;
    if (!isAcceptedEventActivity(collision, tracks, multiplicity, centrality, centralityWeight)) {
      return;
    }

    sameEventTpcFt0a->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
    fillCorrelationsFIT(sameEventTpcFt0a, CorrelationContainer::kCFStepReconstructed, tracks, ft0aTracks, multiplicity, collision.posZ(), true, centralityWeight);
  }
  PROCESS_SWITCH(ForwardCorrelations, processSameTpcFt0aChCh, "Process same-event correlations for TPC-FT0A h-h case", false);

  void processSameTpcFt0cChCh(aod::ForwardDerivedCollisions::iterator const& collision,
                              aod::ForwardDerivedCentralTracks const& tracks,
                              aod::ForwardDerivedFt0cPseudoTracks const& ft0cTracks)
  {
    if (!isAcceptedCollision(collision)) {
      return;
    }
    loadEfficiencyCorrection(collision.timestamp());

    float multiplicity = 0.f, centrality = -1.f, centralityWeight = 1.f;
    if (!isAcceptedEventActivity(collision, tracks, multiplicity, centrality, centralityWeight)) {
      return;
    }

    sameEventTpcFt0c->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
    fillCorrelationsFIT(sameEventTpcFt0c, CorrelationContainer::kCFStepReconstructed, tracks, ft0cTracks, multiplicity, collision.posZ(), true, centralityWeight);
  }
  PROCESS_SWITCH(ForwardCorrelations, processSameTpcFt0cChCh, "Process same-event correlations for TPC-FT0C h-h case", false);

  void processSameMftFt0aChCh(aod::ForwardDerivedCollisions::iterator const& collision,
                              aod::ForwardDerivedCentralTracks const& tracks,
                              aod::ForwardDerivedMftTracks const& mftTracks,
                              aod::ForwardDerivedFt0aPseudoTracks const& ft0aTracks)
  {
    if (!isAcceptedCollision(collision)) {
      return;
    }
    loadEfficiencyCorrection(collision.timestamp());

    float multiplicity = 0.f, centrality = -1.f, centralityWeight = 1.f;
    if (!isAcceptedEventActivity(collision, tracks, multiplicity, centrality, centralityWeight)) {
      return;
    }

    sameEventMftFt0a->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
    fillCorrelationsFIT(sameEventMftFt0a, CorrelationContainer::kCFStepReconstructed, mftTracks, ft0aTracks, multiplicity, collision.posZ(), true, centralityWeight);
  }
  PROCESS_SWITCH(ForwardCorrelations, processSameMftFt0aChCh, "Process same-event correlations for MFT-FT0A h-h case", false);

  void processSameFt0aFt0c(aod::ForwardDerivedCollisions::iterator const& collision,
                           aod::ForwardDerivedCentralTracks const& tracks,
                           aod::ForwardDerivedFt0aPseudoTracks const& ft0aTracks,
                           aod::ForwardDerivedFt0cPseudoTracks const& ft0cTracks)
  {
    if (!isAcceptedCollision(collision)) {
      return;
    }
    loadEfficiencyCorrection(collision.timestamp());

    float multiplicity = 0.f, centrality = -1.f, centralityWeight = 1.f;
    if (!isAcceptedEventActivity(collision, tracks, multiplicity, centrality, centralityWeight)) {
      return;
    }

    sameEventFt0aFt0c->fillEvent(multiplicity, CorrelationContainer::kCFStepReconstructed);
    fillCorrelationsFIT(sameEventFt0aFt0c, CorrelationContainer::kCFStepReconstructed, ft0aTracks, ft0cTracks, multiplicity, collision.posZ(), true, centralityWeight);
  }
  PROCESS_SWITCH(ForwardCorrelations, processSameFt0aFt0c, "Process same-event correlations for FT0A-FT0C h-h case", false);

  // =========================
  //      Mixed-event process functions
  // =========================

  void processMixedTpcMftChCh(aod::ForwardDerivedCollisions const& collisions,
                              aod::ForwardDerivedCentralTracks const& tracks,
                              aod::ForwardDerivedMftTracks const& mftTracks)
  {
    mixCollisions(collisions, CorrelationContainer::kCFStepReconstructed, tracks, tracks, mftTracks, perColCentralTracks, perColMftTracks, mixedEventTpcMft);
  }
  PROCESS_SWITCH(ForwardCorrelations, processMixedTpcMftChCh, "Process mixed-event correlations for TPC-MFT h-h case", false);

  void processMixedTpcFt0aChCh(aod::ForwardDerivedCollisions const& collisions,
                               aod::ForwardDerivedCentralTracks const& tracks,
                               aod::ForwardDerivedFt0aPseudoTracks const& ft0aTracks)
  {
    mixCollisions(collisions, CorrelationContainer::kCFStepReconstructed, tracks, tracks, ft0aTracks, perColCentralTracks, perColFt0aTracks, mixedEventTpcFt0a);
  }
  PROCESS_SWITCH(ForwardCorrelations, processMixedTpcFt0aChCh, "Process mixed-event correlations for TPC-FT0A h-h case", false);

  void processMixedTpcFt0cChCh(aod::ForwardDerivedCollisions const& collisions,
                               aod::ForwardDerivedCentralTracks const& tracks,
                               aod::ForwardDerivedFt0cPseudoTracks const& ft0cTracks)
  {
    mixCollisions(collisions, CorrelationContainer::kCFStepReconstructed, tracks, tracks, ft0cTracks, perColCentralTracks, perColFt0cTracks, mixedEventTpcFt0c);
  }
  PROCESS_SWITCH(ForwardCorrelations, processMixedTpcFt0cChCh, "Process mixed-event correlations for TPC-FT0C h-h case", false);

  void processMixedMftFt0aChCh(aod::ForwardDerivedCollisions const& collisions,
                               aod::ForwardDerivedCentralTracks const& tracks,
                               aod::ForwardDerivedMftTracks const& mftTracks,
                               aod::ForwardDerivedFt0aPseudoTracks const& ft0aTracks)
  {
    mixCollisions(collisions, CorrelationContainer::kCFStepReconstructed, tracks, mftTracks, ft0aTracks, perColMftTracks, perColFt0aTracks, mixedEventMftFt0a);
  }
  PROCESS_SWITCH(ForwardCorrelations, processMixedMftFt0aChCh, "Process mixed-event correlations for MFT-FT0A h-h case", false);

  void processMixedFt0aFt0c(aod::ForwardDerivedCollisions const& collisions,
                            aod::ForwardDerivedCentralTracks const& tracks,
                            aod::ForwardDerivedFt0aPseudoTracks const& ft0aTracks,
                            aod::ForwardDerivedFt0cPseudoTracks const& ft0cTracks)
  {
    mixCollisions(collisions, CorrelationContainer::kCFStepReconstructed, tracks, ft0aTracks, ft0cTracks, perColFt0aTracks, perColFt0cTracks, mixedEventFt0aFt0c);
  }
  PROCESS_SWITCH(ForwardCorrelations, processMixedFt0aFt0c, "Process mixed-event correlations for FT0A-FT0C h-h case", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& context)
{
  return WorkflowSpec{
    adaptAnalysisTask<ForwardCorrelations>(context)};
}
