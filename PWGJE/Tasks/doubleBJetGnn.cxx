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

/// \file doubleBJetGnn.cxx
/// \brief Double-b-jet structure analysis using a GNN-based b-jet tagger.
///
/// \author Changhwan Choi <changhwan.choi@cern.ch>, Yonsei University

#include "PWGJE/Core/BJetPartialReco.h"
#include "PWGJE/Core/JetDerivedDataUtilities.h"
#include "PWGJE/Core/JetTaggingUtilities.h"
#include "PWGJE/Core/JetUtilities.h"
#include "PWGJE/DataModel/Jet.h"
#include "PWGJE/DataModel/JetReducedData.h"
#include "PWGJE/DataModel/JetSubtraction.h"
#include "PWGJE/DataModel/JetTagging.h"

#include <Framework/ASoA.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/runDataProcessing.h>

#include <TAxis.h>
#include <TH1.h>
#include <TH2.h>
#include <THnSparse.h>

#include <fmt/format.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <unordered_set>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;

struct DoubleBJetGnn {
  HistogramRegistry registry{"histograms"};
  HistogramRegistry productionRegistry{"production", {}, OutputObjHandlingPolicy::AnalysisObject, false, true};

  struct : ConfigurableGroup {
    std::string prefix = "eventSelection";
    Configurable<float> vertexZCut{"vertexZCut", 10.f, "Accepted z-vertex range"};
    Configurable<std::string> eventSelections{"eventSelections", "sel8", "choose event selection"};
    Configurable<bool> useEventWeight{"useEventWeight", true, "Flag whether to scale histograms with the event weight"};
    Configurable<int> trainingDatasetRatioParam{"trainingDatasetRatioParam", 0, "Parameter for splitting training/evaluation datasets by collisionId"};
  } eventSelection;

  struct : ConfigurableGroup {
    std::string prefix = "trackSelection";
    Configurable<std::string> trackSelections{"trackSelections", "QualityTracks", "set track selections"};
    Configurable<float> trackPtMin{"trackPtMin", 0.15, "minimum track pT"};
    Configurable<float> trackPtMax{"trackPtMax", 1000.0, "maximum track pT"};
    Configurable<float> trackEtaMin{"trackEtaMin", -0.9, "minimum track eta"};
    Configurable<float> trackEtaMax{"trackEtaMax", 0.9, "maximum track eta"};
    Configurable<float> trackPtMinGnn{"trackPtMinGnn", 0.15, "minimum track pT for GNN inputs"};
    Configurable<float> maxIPxy{"maxIPxy", 10, "maximum track DCA in xy plane"};
    Configurable<float> maxIPz{"maxIPz", 10, "maximum track DCA in z direction"};
  } trackSelection;

  struct : ConfigurableGroup {
    std::string prefix = "jetSelection";
    Configurable<int> jetPtNbins{"jetPtNbins", 300, "number of bins for jet pT"};
    Configurable<float> jetPtMin{"jetPtMin", 0.f, "minimum jet pT"};
    Configurable<float> jetPtMax{"jetPtMax", 300.f, "maximum jet pT"};
    Configurable<float> jetEtaMin{"jetEtaMin", -0.9, "minimum jet pseudorapidity"};
    Configurable<float> jetEtaMax{"jetEtaMax", 0.9, "maximum jet pseudorapidity"};
    Configurable<float> leadingConstituentPtMin{"leadingConstituentPtMin", -99.f, "minimum pT selection on jet constituent"};
    Configurable<float> leadingConstituentPtMax{"leadingConstituentPtMax", 9999.f, "maximum pT selection on jet constituent"};
    Configurable<float> jetAreaFractionMin{"jetAreaFractionMin", -99.f, "used to make a cut on the jet areas"};
  } jetSelection;

  struct : ConfigurableGroup {
    std::string prefix = "productionConfig";
    ConfigurableAxis jetPt{"jetPt", {300, 0., 300.}, "Jet pT binning for production"};
    ConfigurableAxis jetPtSub{"jetPtSub", {300, -50., 250.}, "UE-subtracted jet pT binning for production"};
  } productionConfig;

  struct : ConfigurableGroup {
    std::string prefix = "gnnConfig";
    Configurable<float> doubleBScoreMin{"doubleBScoreMin", 0.5f, "Minimum double-b GNN probability for reconstructed candidates"};
  } gnnConfig;

  struct : ConfigurableGroup {
    std::string prefix = "performanceConfig";
    ConfigurableAxis performanceJetPtBins{"performanceJetPtBins", {VARIABLE_WIDTH, 5., 20., 70., 120., 200.}, "Detector-level jet pT binning for production and clustering performance"};
    ConfigurableAxis performanceRBBBins{"performanceRBBBins", {VARIABLE_WIDTH, 0., 0.2, 0.4, 0.6}, "Detector-level truth-chain pair delta R binning for clustering performance"};
    ConfigurableAxis performanceATBins{"performanceATBins", {VARIABLE_WIDTH, 0., 0.2, 0.5, 1.}, "Detector-level truth-chain pT asymmetry binning for clustering performance"};
    ConfigurableAxis performanceLeadingBPtBins{"performanceLeadingBPtBins", {VARIABLE_WIDTH, 1., 5., 10., 20., 50., 100., 200.}, "Leading B hadron or partial-chain pT binning for clustering performance"};
  } performanceConfig;

  struct : ConfigurableGroup {
    std::string prefix = "jetColourRingConfig";
    ConfigurableAxis colourRingJetPtBins{"colourRingJetPtBins", {VARIABLE_WIDTH, 5., 20., 70., 120., 200.}, "Jet pT binning for the jet colour ring"};
    ConfigurableAxis colourRingRBBBins{"colourRingRBBBins", {VARIABLE_WIDTH, 0., 0.2, 0.4, 0.6}, "B-pair delta R binning for the jet colour ring"};
    ConfigurableAxis colourRingATBins{"colourRingATBins", {VARIABLE_WIDTH, 0., 0.2, 0.5, 1.}, "B-pair pT asymmetry binning for the jet colour ring"};
    ConfigurableAxis colourRingLeadingBPtBins{"colourRingLeadingBPtBins", {VARIABLE_WIDTH, 1., 5., 10., 20., 50., 100., 200.}, "Leading B hadron or partial-chain pT binning for the jet colour ring"};
  } jetColourRingConfig;

  Filter collisionFilter = nabs(aod::jcollision::posZ) < eventSelection.vertexZCut;
  Filter jetFilter = (aod::jet::pt >= jetSelection.jetPtMin && aod::jet::pt < jetSelection.jetPtMax && aod::jet::eta < jetSelection.jetEtaMax - aod::jet::r / 100.f && aod::jet::eta > jetSelection.jetEtaMin + aod::jet::r / 100.f);

  using CollisionsData = aod::JetCollisions;
  using FilteredCollisionsData = soa::Filtered<CollisionsData>;
  using CollisionsMCD = soa::Join<aod::JetCollisionsMCD, aod::JCollisionPIs, aod::JCollisionOutliers>;
  using FilteredCollisionsMCD = soa::Filtered<CollisionsMCD>;

  using DataJets = soa::Join<aod::ChargedJets, aod::ChargedJetConstituents, aod::ChargedJetGnnTrackIds, aod::ChargedJetDoubleBTags, aod::ChargedJetOpenBTags>;
  using FilteredDataJets = soa::Filtered<DataJets>;
  using DataSelectionJets = soa::Filtered<soa::Join<aod::ChargedJets, aod::ChargedJetConstituents>>;
  using MCDJets = soa::Join<aod::ChargedMCDetectorLevelJets, aod::ChargedMCDetectorLevelJetConstituents, aod::ChargedMCDetectorLevelJetsMatchedToChargedMCParticleLevelJets, aod::ChargedMCDetectorLevelJetFlavourDefMultipleB, aod::ChargedMCDetectorLevelJetGnnTrackIds, aod::ChargedMCDetectorLevelJetDoubleBTags, aod::ChargedMCDetectorLevelJetOpenBTags>;
  using FilteredMCDJets = soa::Filtered<MCDJets>;
  using MCPJets = soa::Join<aod::ChargedMCParticleLevelJets, aod::ChargedMCParticleLevelJetFlavourDefMultipleB, aod::ChargedMCParticleLevelJetBeautyHadronIds>;

  using McCollisions = soa::Join<aod::JetMcCollisions, aod::JMcCollisionPIs, aod::JMcCollisionOutliers>;

  using CollisionsDataSub = soa::Join<CollisionsData, aod::BkgChargedRhos>;
  using CollisionsMCDSub = soa::Join<CollisionsMCD, aod::BkgChargedRhos>;

  using TracksMCD = soa::Join<aod::JetTracksMCD, aod::JTrackExtras>;
  using GnnTracks = soa::Join<aod::ChargedMCDetectorLevelJetGnnTracks, aod::ChargedMCDetectorLevelJetVertexIndexDef>;
  using RecoTracks = soa::Join<aod::JetTracks, aod::JTrackExtras>;
  using DataGnnTracks = soa::Join<aod::ChargedJetGnnTracks, aod::ChargedJetGnnTrackOriginTags>;
  using RecoGnnTracks = aod::ChargedMCDetectorLevelJetGnnTracks;

  using RecoClusters = aod::ChargedMCDetectorLevelJetDecayChainClusters;
  using TruthClusters = aod::ChargedMCDetectorLevelJetTruthDecayClusters;

  using BPairObservables = analysis::bjet::BPairObservables;
  using FourVector = analysis::bjet::FourVector;
  using TruthBeautyHadron = analysis::bjet::TruthBeautyHadron;
  using BeautyPairOrigin = jettaggingutilities::BeautyPairOrigin;

  PresliceOptional<RecoClusters> clustersPerJet = aod::jetdecaychain::mcdJetId;
  PresliceOptional<TruthClusters> truthClustersPerJet = aod::jetdecaychain::mcdJetId;
  PresliceOptional<FilteredMCDJets> truthQaJetsPerCollision = aod::jet::collisionId;
  PresliceOptional<MCPJets> jetsPerMcCollision = aod::jet::mcCollisionId;
  PresliceUnsortedOptional<CollisionsMCD> recoCollisionsPerMcCollision = aod::jmccollisionlb::mcCollisionId;

  // Keep the standard bjetTaggingGnn event-selection stage order.
  static constexpr std::array<const char*, 14> eventStageLabels{
    "INEL", "INEL+Zvtx", "Coll", "Coll+Zvtx", "TVX", "TVX+Zvtx",
    "SelMC", "SelMC+Zvtx", "Sel8", "Sel8+Zvtx", "Sel8Full", "Sel8Full+Zvtx",
    "Sel8FullGood", "Sel8FullGood+Zvtx"};
  static constexpr std::array<const char*, 5> recoStageSelections{"TVX", "selMC", "sel8", "sel8Full", "sel8Full+IsGoodZvtxFT0vsPV"};
  static constexpr std::array<const char*, 4> nOpenBLabels{"non-b", "single-b", "double-b", "multiple-b"};
  using EventStages = std::array<bool, eventStageLabels.size()>;
  std::array<std::vector<int>, recoStageSelections.size()> recoStageBits;

  TAxis performanceJetPtAxis;
  std::vector<std::shared_ptr<TH2>> performanceByJetPt;
  std::vector<std::shared_ptr<TH2>> performanceByJetPtSub;

  std::vector<int> eventSelectionBits;
  int trackSelectionBits{};

  static constexpr std::array clusterQualityLabels{
    "jets", "truthTracks", "recoTracks", "backgroundTracks", "b3PrecisionSum", "b3RecallSum",
    "truthChains", "recoChains", "missedTruthChains", "splitTruthChains", "mergedRecoChains",
    "truthSingletons", "recoSingletons", "exactSingletons", "matchesIoU050", "matchesIoU075", "bestTruthIoUSum"};

  void initPerformanceHistograms()
  {
    const AxisSpec jetPt{performanceConfig.performanceJetPtBins, "Detector-level jet #it{p}_{T} (GeV/#it{c})"};
    const AxisSpec rBB{performanceConfig.performanceRBBBins, "Detector-level truth-chain #Delta#it{R}_{BB}"};
    const AxisSpec aT{performanceConfig.performanceATBins, "Detector-level truth-chain #it{A}_{T}"};
    const AxisSpec predictedOpenB{4, -0.5, 3.5, "GNN-predicted #it{N}_{open B}"};
    const AxisSpec recoCount{33, -0.5, 32.5, "Reco clusters (32+ in last bin)"};
    const AxisSpec truthCount{33, -0.5, 32.5, "Truth track clusters (32+ in last bin)"};
    // A truth chain row exists only after at least one GNN node was assigned to it.
    const AxisSpec chainSize{32, 0.5, 32.5, "GNN nodes in truth chain (32+ in last bin)"};
    const AxisSpec inputTracks{65, -0.5, 64.5, "GNN input tracks (64+ in last bin)"};
    auto labelOpenB = [](TAxis* axis, int firstBin = 1) {
      axis->SetBinLabel(firstBin, "0");
      axis->SetBinLabel(firstBin + 1, "1");
      axis->SetBinLabel(firstBin + 2, "2");
      axis->SetBinLabel(firstBin + 3, ">2");
    };
    const AxisSpec recoOpenB{5, -1.5, 3.5, "Detector-level jet truth #it{N}_{open B}"};
    auto openBVertexAll = registry.add<TH2>("performance/h2_nOpenB_nChainClusters", "Cluster count for all detector-level jets",
                                            HistType::kTH2F, {recoOpenB, recoCount}, true);
    openBVertexAll->GetXaxis()->SetBinLabel(1, "Unlabelled");
    labelOpenB(openBVertexAll->GetXaxis(), 2);
    auto clusterPerformance = registry.add<THnSparse>("performance/hSparse_clusterPerformance", "Truth and reco cluster counts for detector-level jets",
                                                      HistType::kTHnSparseF, {jetPt, recoOpenB, recoCount, truthCount, predictedOpenB, inputTracks, rBB, aT}, true);
    clusterPerformance->GetAxis(1)->SetBinLabel(1, "Unlabelled");
    labelOpenB(clusterPerformance->GetAxis(1), 2);
    labelOpenB(clusterPerformance->GetAxis(4));

    const AxisSpec metric{static_cast<int>(clusterQualityLabels.size()), -0.5, clusterQualityLabels.size() - 0.5, "Clustering statistic"};
    auto quality = registry.add<THnSparse>("performance/hSparse_clusterQuality", "Weighted sums for clustering-quality ratios", HistType::kTHnSparseF,
                                           {jetPt, rBB, aT, predictedOpenB, metric}, true);
    labelOpenB(quality->GetAxis(3));
    for (std::size_t i = 0; i < clusterQualityLabels.size(); ++i) {
      quality->GetAxis(4)->SetBinLabel(i + 1, clusterQualityLabels[i]);
    }

    const AxisSpec bestIoU{101, -0.005, 1.005, "Best track IoU, rounded down to 0.01"};
    const AxisSpec matched{2, -0.5, 1.5, "One-to-one match at IoU #geq 0.50"};
    auto recovery = registry.add<THnSparse>("performance/hSparse_truthChainRecovery", "One entry per truth track chain", HistType::kTHnSparseF,
                                            {jetPt, rBB, aT, predictedOpenB, chainSize, bestIoU, matched}, true);
    labelOpenB(recovery->GetAxis(3));
    recovery->GetAxis(6)->SetBinLabel(1, "Unmatched");
    recovery->GetAxis(6)->SetBinLabel(2, "Matched");

    const AxisSpec matchType{2, -0.5, 1.5, "Track IoU match type"};
    auto labelMatchAxes = [&](THnSparse* hist) {
      labelOpenB(hist->GetAxis(3));
      hist->GetAxis(4)->SetBinLabel(1, "Exact");
      hist->GetAxis(4)->SetBinLabel(2, "Partial");
    };
    auto addCorrelation = [&](std::string const& observable, AxisSpec axis) {
      auto truthAxis = axis;
      truthAxis.title = "Truth " + *axis.title;
      axis.title = "Reco " + *axis.title;
      auto correlation = registry.add<THnSparse>("performance/hSparse_chain" + observable + "Correlation", "One-to-one matches at track IoU #geq 0.50",
                                                 HistType::kTHnSparseF, {jetPt, rBB, aT, predictedOpenB, matchType, truthAxis, axis}, true);
      labelMatchAxes(correlation.get());
    };
    addCorrelation("Pt", {std::vector<double>{0., 0.25, 0.5, 0.75, 1., 1.5, 2., 3., 4., 5., 6., 8., 10., 12., 15., 20., 25., 30., 40., 50., 60., 80., 100., 125., 150., 200., 300., 500.}, "chain #it{p}_{T} (GeV/#it{c})"});
    addCorrelation("Mass", {100, 0., 10., "chain mass (GeV/#it{c}^{2})"});
    auto chainDeltaR = registry.add<THnSparse>("performance/hSparse_chainDeltaR", "One-to-one matches at track IoU #geq 0.50", HistType::kTHnSparseF,
                                               {jetPt, rBB, aT, predictedOpenB, matchType, {100, 0., 1., "#Delta#it{R}(reco chain, truth chain)"}}, true);
    labelMatchAxes(chainDeltaR.get());

    auto addResidual = [&](std::string const& observable, AxisSpec const& axis) {
      auto residual = registry.add<THnSparse>("performance/hSparse_chain" + observable + "Residual", "Partial matches with 0.50 #leq track IoU < 1",
                                              HistType::kTHnSparseF, {jetPt, rBB, aT, predictedOpenB, axis}, true);
      labelOpenB(residual->GetAxis(3));
    };
    addResidual("Pt", {160, -1., 3., "(#it{p}_{T}^{reco} - #it{p}_{T}^{truth}) / #it{p}_{T}^{truth}"});
    addResidual("Mass", {160, -4., 4., "#it{m}^{reco} - #it{m}^{truth} (GeV/#it{c}^{2})"});
    addResidual("RelativeMass", {160, -1., 3., "(#it{m}^{reco} - #it{m}^{truth}) / #it{m}^{truth}"});
  }

  // Optional processes run in declaration order for each dataframe. Load the
  // row-aligned MC densities before any production process consumes them.
  std::vector<float> mcpRho;
  void loadMcpRho(aod::BkgChargedMcRhos const& rhos)
  {
    mcpRho.clear();
    mcpRho.reserve(rhos.size());
    for (auto const& row : rhos) {
      mcpRho.push_back(row.rho());
    }
  }
  PROCESS_SWITCH_FULL(DoubleBJetGnn, loadMcpRho, withSubMcp, "Subtract MC rho times jet area from MCP jet pT in _sub histograms", false);

  bool useSubtractedMcpPt(std::string_view suffix) const
  {
    return suffix == "_sub" && dowithSubMcp.value;
  }

  float productionMcpJetPt(auto const& jet, auto suffix) const
  {
    return useSubtractedMcpPt(suffix.str) ? jet.pt() - mcpRho.at(jet.mcCollisionId()) * jet.area() : jet.pt();
  }

  void initProductionHistograms()
  {
    struct {
      AxisSpec jetPt;
      AxisSpec jetPtSub;
      AxisSpec nOpenB{4, -0.5, 3.5, "#it{n}_{B}"};
      AxisSpec evtsel{static_cast<int>(eventStageLabels.size()), -0.5, eventStageLabels.size() - 0.5, "event selection"};
    } const axisProduction{
      {productionConfig.jetPt, "#it{p}_{T, ch jet} (GeV/#it{c})"},
      {productionConfig.jetPtSub, "#it{p}_{T, ch jet}^{sub} (GeV/#it{c})"}};

    auto labelAxis = [](TAxis* axis, auto const& labels) {
      for (std::size_t i = 0; i < labels.size(); ++i) {
        axis->SetBinLabel(i + 1, labels[i]);
      }
    };
    auto addPtHistograms = [&](std::string const& suffix, AxisSpec const& pt, bool spectrum, bool prior, bool reco, bool evtsel) {
      const AxisSpec& mcpPt = useSubtractedMcpPt(suffix) ? axisProduction.jetPtSub : axisProduction.jetPt;
      auto addJetPtByNOpenB = [&](std::string const& name, char const* title, AxisSpec const& ptAxis) {
        auto hist = productionRegistry.add<TH2>(name + suffix, title, HistType::kTH2F, {ptAxis, axisProduction.nOpenB}, true);
        labelAxis(hist->GetYaxis(), nOpenBLabels);
        return hist;
      };
      if (spectrum) {
        addJetPtByNOpenB("data/h2_jetPt_nOpenB", "Jet spectrum by GNN-predicted beauty multiplicity", pt);
      }
      if (prior) {
        addJetPtByNOpenB("unfolding/h2_prior", "Particle-level jets in selected events", mcpPt);
      }
      if (reco) {
        auto response = productionRegistry.add<THnSparse>("unfolding/hSparse_response" + suffix, "Matched detector- and particle-level jet response",
                                                          HistType::kTHnSparseF, {pt, axisProduction.nOpenB, mcpPt, axisProduction.nOpenB}, true);
        labelAxis(response->GetAxis(1), nOpenBLabels);
        labelAxis(response->GetAxis(3), nOpenBLabels);
        addJetPtByNOpenB("unfolding/h2_prior_matched", "Particle-level jets matched to detector-level jets", mcpPt);
        auto posterior = addJetPtByNOpenB("unfolding/h2_posterior", "Detector-level jets by GNN-predicted beauty multiplicity", pt);
        auto matched = addJetPtByNOpenB("unfolding/h_posterior_matched", "Matched detector-level jets by GNN-predicted beauty multiplicity", pt);
        posterior->GetYaxis()->SetTitle("GNN-predicted #it{n}_{B}");
        matched->GetYaxis()->SetTitle("GNN-predicted #it{n}_{B}");
      }
      if (evtsel) {
        auto jets = productionRegistry.add<TH2>("event_selection/h2_mcpJetPt_evtsel" + suffix, "Particle-level jets by collision selection",
                                                HistType::kTH2F, {mcpPt, axisProduction.evtsel}, true);
        labelAxis(jets->GetYaxis(), eventStageLabels);
        for (std::string const flavour : {"0b", "sb", "db", "xb"}) {
          productionRegistry.addClone("event_selection/h2_mcpJetPt_evtsel" + suffix, "event_selection/h2_mcpJetPt_" + flavour + "_evtsel" + suffix);
        }
      }
    };
    addPtHistograms("", axisProduction.jetPt, doprocessData || doprocessMCReco, doprocessMCTruth, doprocessMCReco, doprocessMCTruthSel);
    addPtHistograms("_sub", axisProduction.jetPtSub, doprocessDataSub || doprocessMCRecoSub, doprocessMCTruthSub, doprocessMCRecoSub, doprocessMCTruthSelSub);
    if (doprocessMCReco || doprocessMCRecoSub) {
      auto addPerformance = [&](std::string const& name, std::string const& title) {
        auto hist = productionRegistry.add<TH2>(name, title.c_str(), HistType::kTH2F, {axisProduction.nOpenB, axisProduction.nOpenB}, true);
        labelAxis(hist->GetXaxis(), nOpenBLabels);
        labelAxis(hist->GetYaxis(), nOpenBLabels);
        return hist;
      };
      const std::string name = "performance/h2_perf_nOpenB";
      const std::string title = "Detector-level truth and GNN-predicted beauty multiplicity";
      addPerformance(name, title);

      const AxisSpec ptBins{performanceConfig.performanceJetPtBins};
      if (ptBins.getNbins() <= 0 || ptBins.binEdges.size() < 2) {
        LOGF(fatal, "performanceJetPtBins must define at least one pT interval");
      }
      if (ptBins.nBins) {
        performanceJetPtAxis.Set(*ptBins.nBins, ptBins.binEdges.front(), ptBins.binEdges.back());
      } else {
        performanceJetPtAxis.Set(ptBins.getNbins(), ptBins.binEdges.data());
      }
      for (int bin = 1; bin <= performanceJetPtAxis.GetNbins(); ++bin) {
        const auto binName = fmt::format("{}_ptBin{}", name, bin);
        auto binTitle = [&](char const* ptLabel) {
          return fmt::format("{} ({} #leq {} < {} GeV/#it{{c}})", title, performanceJetPtAxis.GetBinLowEdge(bin), ptLabel, performanceJetPtAxis.GetBinUpEdge(bin));
        };
        if (doprocessMCReco) {
          performanceByJetPt.push_back(addPerformance(binName, binTitle("#it{p}_{T}")));
        }
        if (doprocessMCRecoSub) {
          performanceByJetPtSub.push_back(addPerformance(binName + "_sub", binTitle("#it{p}_{T}^{sub}")));
        }
      }
    }
  }

  void initEventSelectionHistograms()
  {
    if (!doprocessDataSel && !doprocessDataSelSub && !doprocessMCRecoSel && !doprocessMCTruthSel && !doprocessMCTruthSelSub) {
      return;
    }
    for (std::size_t i = 0; i < recoStageSelections.size(); ++i) {
      recoStageBits[i] = jetderiveddatautilities::initialiseEventSelectionBits(recoStageSelections[i]);
    }

    const AxisSpec counterAxis{static_cast<int>(eventStageLabels.size()), 1., eventStageLabels.size() + 1.};
    const AxisSpec stageAxis{static_cast<int>(eventStageLabels.size()), -0.5, eventStageLabels.size() - 0.5, "evt. sel. stage"};
    const AxisSpec jetPtAxis{jetSelection.jetPtNbins, jetSelection.jetPtMin, jetSelection.jetPtMax, "#it{p}_{T, ch jet} (GeV/#it{c})"};
    constexpr std::array collisionStageLabels{
      "Coll", "Coll+TVX", "Coll+TVX+NoTFB", "Coll+TVX+NoTFB+NoITSROFB",
      "Coll+TVX+NoTFB+NoITSROFB+NoPileup", "Coll+TVX+NoTFB+NoITSROFB+NoPileup+GoodZvtx"};
    auto labelJetStages = [](TAxis* axis) {
      for (std::size_t i = 0; i < eventStageLabels.size(); ++i) {
        axis->SetBinLabel(i + 1, eventStageLabels[i]);
      }
    };
    if (doprocessMCRecoSel || doprocessDataSel || doprocessDataSelSub) {
      auto collisions = registry.add<TH1>("event_selection/hCollCounter", ";collision counter", HistType::kTH1F, {counterAxis}, true);
      collisions->GetXaxis()->SetBinLabel(1, "_1");
      collisions->GetXaxis()->SetBinLabel(2, "_2");
      for (std::size_t i = 0; i < collisionStageLabels.size(); ++i) {
        const std::string label{collisionStageLabels[i]};
        collisions->GetXaxis()->SetBinLabel(3 + 2 * i, label.c_str());
        collisions->GetXaxis()->SetBinLabel(4 + 2 * i, (label + "+Zvtx").c_str());
      }
      auto addRecoJetStages = [&](const char* name, AxisSpec const& pt) {
        auto jets = registry.add<TH2>(name, "", HistType::kTH2F, {pt, stageAxis}, true);
        labelJetStages(jets->GetYaxis());
        jets->GetYaxis()->SetBinLabel(1, "_1");
        jets->GetYaxis()->SetBinLabel(2, "_2");
      };
      if (doprocessMCRecoSel || doprocessDataSel) {
        addRecoJetStages("event_selection/h2_jetpT_evtsel", jetPtAxis);
      }
      if (doprocessDataSelSub) {
        addRecoJetStages("event_selection/h2_jetpT_evtsel_sub", {productionConfig.jetPtSub, "#it{p}_{T, ch jet}^{sub} (GeV/#it{c})"});
      }
    }
    if (doprocessMCTruthSel) {
      auto collisions = registry.add<TH1>("event_selection/hMcCollCounter", ";MC collision counter", HistType::kTH1F, {counterAxis}, true);
      collisions->GetXaxis()->SetBinLabel(1, "McColl(INEL)");
      collisions->GetXaxis()->SetBinLabel(2, "McColl+Zvtx");
      for (std::size_t i = 0; i < collisionStageLabels.size(); ++i) {
        const std::string label{collisionStageLabels[i]};
        collisions->GetXaxis()->SetBinLabel(3 + 2 * i, ("McColl(-> " + label + ")").c_str());
        collisions->GetXaxis()->SetBinLabel(4 + 2 * i, ("McColl+Zvtx(-> " + label + "+Zvtx)").c_str());
      }
    }
  }

  void init(InitContext const&)
  {
    eventSelectionBits = jetderiveddatautilities::initialiseEventSelectionBits(eventSelection.eventSelections);
    trackSelectionBits = jetderiveddatautilities::initialiseTrackSelection(trackSelection.trackSelections);
    initProductionHistograms();
    initEventSelectionHistograms();
    if (doprocessMCReco) {
      initPerformanceHistograms();
    }

    const AxisSpec axisChainMass{240, 0., 12., "#it{m}_{B}^{partial} (GeV/#it{c}^{2})"};
    auto addMatchedMassHistograms = [&](std::string const& suffix) {
      registry.add("hadron/h_partialMass_track_meson" + suffix, "Pion-mass chains matched to truth beauty mesons", HistType::kTH1F, {axisChainMass}, true);
      registry.add("hadron/h_partialMass_track_baryon" + suffix, "Pion-mass chains matched to truth beauty baryons", HistType::kTH1F, {axisChainMass}, true);
    };
    if (doprocessMCTruth) {
      const AxisSpec jetPt{jetSelection.jetPtNbins, jetSelection.jetPtMin, jetSelection.jetPtMax, "#it{p}_{T, ch jet} (GeV/#it{c})"};
      const AxisSpec nOpenB{21, -0.5, 20.5, "Truth #it{N}_{open B}"};
      const AxisSpec axisNChains{21, -0.5, 20.5, "Pion-mass #it{N}_{decay chains}"};

      registry.add("b_multiplicity/h_jetpT_sb", "Single-b jets", HistType::kTH1F, {jetPt}, true);
      registry.add("b_multiplicity/h_jetpT_db", "Double-b jets", HistType::kTH1F, {jetPt}, true);
      registry.add("b_multiplicity/h_jetpT_xb", "Multiple-b jets", HistType::kTH1F, {jetPt}, true);
      registry.add("b_multiplicity/h2_nOpenB_nChains", "", HistType::kTH2F, {nOpenB, axisNChains}, true);
      registry.add("hadron/h_partialMass_track", "Pion-mass partial reconstruction", HistType::kTH1F, {axisChainMass}, true);
      registry.add("hadron/h_partialMass_charged", "Track-matched-particle partial reconstruction", HistType::kTH1F, {axisChainMass}, true);
      addMatchedMassHistograms("_truth");
    }
    const bool enableRecoHistograms = doprocessMCReco || doprocessData;
    if (enableRecoHistograms) {
      registry.add("b_multiplicity/h_nChains", "GNN-selected double-b candidates", HistType::kTH1F, {{21, -0.5, 20.5, "Predicted #it{N}_{decay chains}"}}, true);
      registry.add("hadron/h_partialMass", "Pion-mass partial reconstruction in GNN-selected double-b candidates", HistType::kTH1F, {axisChainMass}, true);
    }
    if (doprocessMCReco) {
      addMatchedMassHistograms("_reco");
    }

    auto addPairHistograms = [&](std::string const& name, AxisSpec const& axis) {
      auto recoAxis = axis;
      recoAxis.title = "Pion-mass " + *axis.title;
      if (enableRecoHistograms) {
        registry.add("double_b_pair/h_" + name, "GNN-selected double-b candidates", HistType::kTH1F, {recoAxis}, true);
      }
      if (!doprocessMCTruth) {
        return;
      }
      auto truthAxis = axis;
      truthAxis.title = "Truth " + *axis.title;
      registry.add("double_b_pair/h_" + name + "_truth", "Double-b jets", HistType::kTH1F, {truthAxis}, true);

      registry.add("double_b_pair/h_" + name + "_track", "Double-b jets", HistType::kTH1F, {recoAxis}, true);
      registry.add("double_b_pair/h2_" + name + "_truth_track", "Double-b jets", HistType::kTH2F, {truthAxis, recoAxis}, true);

      recoAxis.title = "Track-matched-particle " + *axis.title;
      registry.add("double_b_pair/h_" + name + "_charged", "Double-b jets", HistType::kTH1F, {recoAxis}, true);
      registry.add("double_b_pair/h2_" + name + "_truth_charged", "Double-b jets", HistType::kTH2F, {truthAxis, recoAxis}, true);
    };
    addPairHistograms("deltaRBB", {200, 0., 2., "#Delta R_{BB}"});
    addPairHistograms("rBB", {200, 0., 2., "#it{r}_{BB} = #Delta R(BB, jet)"});
    addPairHistograms("kTBB", {200, 0., 100., "#it{k}_{T,BB} (GeV/#it{c})"});
    addPairHistograms("mBB", {200, 0., 80., "#it{m}_{BB} (GeV/#it{c}^{2})"});
    addPairHistograms("AT", {101, 0., 1.01, "#it{A}_{T}"});

    const AxisSpec axisColourRing{200, 0., 10., "Jet colour ring #it{O}"};
    const AxisSpec colourRingJetPt{jetColourRingConfig.colourRingJetPtBins, "Charged jet #it{p}_{T} (GeV/#it{c})"};
    const AxisSpec colourRingRBB{jetColourRingConfig.colourRingRBBBins, "#Delta #it{R}_{BB} of the ring reference pair"};
    const AxisSpec colourRingAT{jetColourRingConfig.colourRingATBins, "#it{A}_{T} of the ring reference pair"};
    const AxisSpec colourRingLeadingBPt{jetColourRingConfig.colourRingLeadingBPtBins, "Leading B or chain #it{p}_{T} (GeV/#it{c})"};
    auto addColourRing = [&](std::string const& suffix, char const* title) {
      registry.add("double_b_radiation/h_colourRing" + suffix, title, HistType::kTH1F, {axisColourRing}, true);
      registry.add("double_b_radiation/hSparse_colourRing" + suffix, title, HistType::kTHnSparseF,
                   {axisColourRing, colourRingJetPt, colourRingRBB, colourRingAT, colourRingLeadingBPt}, true);
    };
    if (doprocessMCTruth) {
      for (std::string const pair : {"_truth", "_track", "_charged"}) {
        for (auto origin : {"", "_octet", "_singlet", "_other"}) {
          addColourRing(pair + origin, "Truth-selected double-b jets");
        }
      }
    }
    if (enableRecoHistograms) {
      addColourRing("", "GNN-selected double-b candidates");
    }
  }

  bool isEvaluationCollision(int64_t originalCollisionId) const
  {
    const int ratio = eventSelection.trainingDatasetRatioParam.value;
    return ratio == 0 || originalCollisionId % ratio != 0;
  }

  bool passesRecoEventSelection(auto const& collision) const
  {
    return std::abs(collision.posZ()) < eventSelection.vertexZCut.value && jetderiveddatautilities::selectCollision(collision, eventSelectionBits);
  }

  bool passesOutlierRejection(auto const& collision) const
  {
    return !collision.isOutlier() &&
           (!collision.has_mcCollision() || !collision.template mcCollision_as<McCollisions>().isOutlier());
  }

  bool isEvaluationRecoCollision(auto const& collision) const
  {
    // Use the same evaluation split for a generated collision and its reco copies.
    return isEvaluationCollision(collision.has_mcCollision() ? collision.template mcCollision_as<McCollisions>().mcCollisionId() : collision.collisionId());
  }

  bool isSelectedMcdCollision(auto const& collision) const
  {
    return passesOutlierRejection(collision) && passesRecoEventSelection(collision) && isEvaluationRecoCollision(collision);
  }

  static float subtractedRecoJetPt(auto const& jet, auto const& collision)
  {
    return jet.pt() - collision.rho() * jet.area();
  }

  EventStages getRecoEventStages(auto const& collision) const
  {
    EventStages stages{};
    const bool zvtx = std::abs(collision.posZ()) < eventSelection.vertexZCut.value;
    stages[2] = true;
    stages[3] = zvtx;
    for (std::size_t i = 0; i < recoStageBits.size(); ++i) {
      if (!jetderiveddatautilities::selectCollision(collision, recoStageBits[i])) {
        break;
      }
      stages[4 + 2 * i] = true;
      stages[5 + 2 * i] = zvtx;
    }
    return stages;
  }

  bool isAcceptedJetTrack(auto const& track)
  {
    return track.pt() >= trackSelection.trackPtMin && track.pt() < trackSelection.trackPtMax &&
           track.eta() > trackSelection.trackEtaMin && track.eta() < trackSelection.trackEtaMax &&
           jetderiveddatautilities::selectTrack(track, trackSelectionBits) &&
           jettaggingutilities::trackAcceptanceWithDca(track, trackSelection.maxIPxy, trackSelection.maxIPz);
  }

  bool isAcceptedTrack(auto const& track)
  {
    return track.pt() >= trackSelection.trackPtMinGnn && isAcceptedJetTrack(track);
  }

  bool isDoubleBTagged(auto const& jet) const
  {
    const float score = jet.doubleBScore();
    return score >= 0.f && score <= 1.f && score >= gnnConfig.doubleBScoreMin.value;
  }

  static bool isValidOpenBPrediction(int prediction)
  {
    return prediction >= 0 && prediction <= 3;
  }

  template <typename Tracks>
  bool isAcceptedRecoJetShape(auto const& jet) const
  {
    return jettaggingutilities::jetAcceptanceWithAreaAndLeadingConstituentPt<Tracks>(jet, jetSelection.jetAreaFractionMin.value, jetSelection.leadingConstituentPtMin.value, jetSelection.leadingConstituentPtMax.value);
  }

  bool isAcceptedJetKinematics(auto const& jet) const
  {
    return jet.pt() >= jetSelection.jetPtMin.value && jet.pt() < jetSelection.jetPtMax.value &&
           jet.eta() > jetSelection.jetEtaMin.value + jet.r() / 100.f && jet.eta() < jetSelection.jetEtaMax.value - jet.r() / 100.f;
  }

  static BeautyPairOrigin beautyPairOrigin(aod::JMcParticles const& particles, TruthBeautyHadron const& first, TruthBeautyHadron const& second)
  {
    return jettaggingutilities::getBeautyPairOrigin(particles, particles.rawIteratorAt(first.particleId - particles.offset()),
                                                    particles.rawIteratorAt(second.particleId - particles.offset()));
  }

  void fillMatchedPartialMassHistograms(auto const& decayChains, auto getMomentum, std::vector<analysis::bjet::TruthBeautyHadron> const& hadrons, double maxDeltaR, auto suffix, double weight)
  {
    if (decayChains.empty() || hadrons.empty()) {
      return;
    }
    std::vector<analysis::bjet::FourVector> momenta;
    momenta.reserve(decayChains.size());
    for (auto const& [chainIndex, chain] : decayChains) {
      auto const& momentum = getMomentum(chain);
      if (std::isfinite(momentum.M())) {
        momenta.push_back(momentum);
      }
    }
    for (auto const& [chainIndex, hadronIndex] : analysis::bjet::matchDecayChainsToBeautyHadrons(momenta, hadrons, maxDeltaR)) {
      const double mass = momenta[chainIndex].M();
      if (hadrons[hadronIndex].isBaryon()) {
        registry.fill(HIST("hadron/h_partialMass_track_baryon") + suffix, mass, weight);
      } else {
        registry.fill(HIST("hadron/h_partialMass_track_meson") + suffix, mass, weight);
      }
    }
  }

  void fillJetHistograms(analysis::bjet::BJetCategory category, float jetPt, int nOpenB, analysis::bjet::PartialDecayChains const& decayChains, double weight)
  {
    switch (category) {
      case analysis::bjet::BJetCategory::NonB:
        return;
      case analysis::bjet::BJetCategory::SingleB:
        registry.fill(HIST("b_multiplicity/h_jetpT_sb"), jetPt, weight);
        break;
      case analysis::bjet::BJetCategory::DoubleB:
        registry.fill(HIST("b_multiplicity/h_jetpT_db"), jetPt, weight);
        break;
      case analysis::bjet::BJetCategory::MultipleB:
        registry.fill(HIST("b_multiplicity/h_jetpT_xb"), jetPt, weight);
        break;
    }
    registry.fill(HIST("b_multiplicity/h2_nOpenB_nChains"), nOpenB, decayChains.size(), weight);
    for (auto const& [chainIndex, chain] : decayChains) {
      registry.fill(HIST("hadron/h_partialMass_track"), chain.pionTrackMomentum.M(), weight);
      if (!chain.matchedParticleIds.empty()) {
        registry.fill(HIST("hadron/h_partialMass_charged"), chain.matchedParticleMomentum.M(), weight);
      }
    }
  }

  template <typename Tracks>
  void fillJetColourRing(auto const& jet, FourVector const& first, FourVector const& second, std::unordered_set<int64_t> const& usedTrackIds, auto fill)
  {
    const double pt1 = first.Pt();
    const double pt2 = second.Pt();
    const double separation = jetutilities::deltaR(first.Eta(), first.Phi(), second.Eta(), second.Phi());
    if (!(pt1 > 0. && pt2 > 0. && std::isfinite(pt1 + pt2) && separation > 0. && std::isfinite(separation))) {
      return;
    }
    const double separationSquared = separation * separation;
    const double asymmetry = std::abs(pt1 - pt2) / (pt1 + pt2);
    const double leadingBPt = std::max(pt1, pt2);
    for (auto const& track : jet.template tracks_as<Tracks>()) {
      if (usedTrackIds.contains(track.globalIndex()) || !isAcceptedJetTrack(track) || !std::isfinite(track.phi())) {
        continue;
      }
      // Eq. (13) of arXiv:2006.10480, with each remaining track as the emission probe.
      const double firstDistance = jetutilities::deltaR(first.Eta(), first.Phi(), track.eta(), track.phi());
      const double secondDistance = jetutilities::deltaR(second.Eta(), second.Phi(), track.eta(), track.phi());
      const double ring = (firstDistance * firstDistance + secondDistance * secondDistance) / separationSquared;
      if (std::isfinite(ring)) {
        fill(ring, separation, asymmetry, leadingBPt);
      }
    }
  }

  void fillColourRingHistograms(auto suffix, double ring, double jetPt, double separation, double asymmetry, double leadingBPt, double weight)
  {
    registry.fill(HIST("double_b_radiation/h_colourRing") + suffix, ring, weight);
    registry.fill(HIST("double_b_radiation/hSparse_colourRing") + suffix, ring, jetPt, separation, asymmetry, leadingBPt, weight);
  }

  void fillTruthColourRing(auto const& jet, FourVector const& first, FourVector const& second, std::unordered_set<int64_t> const& usedTrackIds, auto suffix, BeautyPairOrigin origin, double weight)
  {
    fillJetColourRing<TracksMCD>(jet, first, second, usedTrackIds, [&](double ring, double separation, double asymmetry, double leadingBPt) {
      auto fill = [&](auto category) {
        fillColourRingHistograms(suffix + category, ring, jet.pt(), separation, asymmetry, leadingBPt, weight);
      };
      fill(HIST(""));
      switch (origin) {
        case BeautyPairOrigin::Octet:
          fill(HIST("_octet"));
          break;
        case BeautyPairOrigin::Singlet:
          fill(HIST("_singlet"));
          break;
        case BeautyPairOrigin::Other:
          fill(HIST("_other"));
          break;
      }
    });
  }

  void fillPairObservable(auto name, double BPairObservables::* observable, BPairObservables const& truth, std::optional<BPairObservables> const& pion, std::optional<BPairObservables> const& matched, double weight)
  {
    const double truthValue = truth.*observable;
    if (std::isfinite(truthValue)) {
      registry.fill(HIST("double_b_pair/h_") + name + HIST("_truth"), truthValue, weight);
    }

    auto fillReconstructed = [&](auto suffix, std::optional<BPairObservables> const& values) {
      if (!values) {
        return;
      }
      const double value = (*values).*observable;
      if (std::isfinite(value)) {
        registry.fill(HIST("double_b_pair/h_") + name + suffix, value, weight);
        if (std::isfinite(truthValue)) {
          registry.fill(HIST("double_b_pair/h2_") + name + HIST("_truth") + suffix, truthValue, value, weight);
        }
      }
    };
    fillReconstructed(HIST("_track"), pion);
    fillReconstructed(HIST("_charged"), matched);
  }

  void fillDoubleBPairHistograms(auto const& jet, auto const& mcpJet, std::vector<analysis::bjet::TruthBeautyHadron> const& hadrons, analysis::bjet::PartialDecayChains const& decayChains, std::unordered_set<int64_t> const& usedTrackIds, aod::JMcParticles const& particles, double weight)
  {
    if (hadrons.size() != 2 || hadrons[0].particleId == hadrons[1].particleId) {
      return;
    }
    const auto truth = analysis::bjet::getBPairObservables(hadrons[0].momentum, hadrons[1].momentum, mcpJet.eta(), mcpJet.phi());
    const auto origin = beautyPairOrigin(particles, hadrons[0], hadrons[1]);
    fillTruthColourRing(jet, hadrons[0].momentum, hadrons[1].momentum, usedTrackIds, HIST("_truth"), origin, weight);

    std::optional<BPairObservables> pion;
    std::optional<BPairObservables> matched;
    // The observables are symmetric under interchange of the two chains.
    if (decayChains.size() == 2) {
      const auto& first = decayChains.begin()->second;
      const auto& second = std::next(decayChains.begin())->second;
      pion = analysis::bjet::getBPairObservables(first.pionTrackMomentum, second.pionTrackMomentum, jet.eta(), jet.phi());
      fillTruthColourRing(jet, first.pionTrackMomentum, second.pionTrackMomentum, usedTrackIds, HIST("_track"), origin, weight);
      if (!first.matchedParticleIds.empty() && !second.matchedParticleIds.empty()) {
        matched = analysis::bjet::getBPairObservables(first.matchedParticleMomentum, second.matchedParticleMomentum, jet.eta(), jet.phi());
        fillTruthColourRing(jet, first.matchedParticleMomentum, second.matchedParticleMomentum, usedTrackIds, HIST("_charged"), origin, weight);
      }
    }

    fillPairObservable(HIST("deltaRBB"), &BPairObservables::deltaR, truth, pion, matched, weight);
    fillPairObservable(HIST("rBB"), &BPairObservables::radius, truth, pion, matched, weight);
    fillPairObservable(HIST("kTBB"), &BPairObservables::kt, truth, pion, matched, weight);
    fillPairObservable(HIST("mBB"), &BPairObservables::mass, truth, pion, matched, weight);
    fillPairObservable(HIST("AT"), &BPairObservables::asymmetry, truth, pion, matched, weight);
  }

  template <typename Tracks>
  void fillRecoHistograms(auto const& jet, auto const& decayChains, std::unordered_set<int64_t> const& usedTrackIds, double weight)
  {
    auto fillFinite = [&](auto name, double value) {
      if (std::isfinite(value)) {
        registry.fill(name, value, weight);
      }
    };
    registry.fill(HIST("b_multiplicity/h_nChains"), decayChains.size(), weight);
    for (auto const& [chainIndex, momentum] : decayChains) {
      fillFinite(HIST("hadron/h_partialMass"), momentum.M());
    }
    if (decayChains.size() != 2) {
      return;
    }

    const auto& first = decayChains.begin()->second;
    const auto& second = std::next(decayChains.begin())->second;
    const auto pair = analysis::bjet::getBPairObservables(first, second, jet.eta(), jet.phi());
    fillFinite(HIST("double_b_pair/h_deltaRBB"), pair.deltaR);
    fillFinite(HIST("double_b_pair/h_rBB"), pair.radius);
    fillFinite(HIST("double_b_pair/h_kTBB"), pair.kt);
    fillFinite(HIST("double_b_pair/h_mBB"), pair.mass);
    fillFinite(HIST("double_b_pair/h_AT"), pair.asymmetry);
    fillJetColourRing<Tracks>(jet, first, second, usedTrackIds, [&](double ring, double separation, double asymmetry, double leadingBPt) {
      fillColourRingHistograms(HIST(""), ring, jet.pt(), separation, asymmetry, leadingBPt, weight);
    });
  }

  void fillTruthQa(FilteredCollisionsMCD::iterator const& collision, FilteredMCDJets const& jets, aod::JMcParticles const& particles)
  {
    const double weight = eventSelection.useEventWeight ? collision.weight() : 1.;
    for (auto const& jet : jets) {
      if (jet.nOpenB() <= 0 || !isAcceptedRecoJetShape<TracksMCD>(jet)) {
        continue;
      }

      const auto category = analysis::bjet::getBJetCategory(jet.nOpenB());
      const bool isDoubleB = category == analysis::bjet::BJetCategory::DoubleB;
      std::unordered_set<int64_t> usedTrackIds;
      const auto decayChains = analysis::bjet::reconstructDecayChains<TracksMCD, GnnTracks>(jet, collision.mcCollisionId(), [this](auto const& track) { return isAcceptedTrack(track); }, isDoubleB ? &usedTrackIds : nullptr);
      fillJetHistograms(category, jet.pt(), jet.nOpenB(), decayChains, weight);
      if (decayChains.empty() && !isDoubleB) {
        continue;
      }
      const auto match = passesMatchedMcpVertexSelection(collision) ? findMatchedMcpJet(collision, jet) : std::nullopt;
      if (match) {
        const auto hadrons = analysis::bjet::collectTruthBeautyHadrons(*match);
        fillMatchedPartialMassHistograms(decayChains, [](auto const& chain) -> auto const& { return chain.pionTrackMomentum; }, hadrons, jet.r() / 100., HIST("_truth"), weight);
        if (isDoubleB) {
          fillDoubleBPairHistograms(jet, *match, hadrons, decayChains, usedTrackIds, particles, weight);
        }
      }
    }
  }

  void fillMcpPrior(FilteredCollisionsMCD const& collisions, MCPJets const& jets, auto suffix)
  {
    std::unordered_set<int64_t> selectedMcCollisions;
    for (auto const& collision : collisions) {
      if (!collision.has_mcCollision() || !isSelectedMcdCollision(collision) ||
          !selectedMcCollisions.insert(collision.mcCollisionId()).second) {
        continue;
      }
      const auto mcCollision = collision.mcCollision_as<McCollisions>();
      const double weight = eventSelection.useEventWeight ? mcCollision.weight() : 1.;
      for (auto const& jet : jets.sliceBy(jetsPerMcCollision, collision.mcCollisionId())) {
        if (jet.nOpenB() >= 0 && isAcceptedJetKinematics(jet)) {
          productionRegistry.fill(HIST("unfolding/h2_prior") + suffix, productionMcpJetPt(jet, suffix), std::min(jet.nOpenB(), 3), weight);
        }
      }
    }
  }

  void processMCTruth(FilteredCollisionsMCD const& collisions, FilteredMCDJets const& jets, TracksMCD const&, GnnTracks const&, MCPJets const& mcpJets, aod::JMcParticles const& particles, McCollisions const&)
  {
    fillMcpPrior(collisions, mcpJets, HIST(""));
    for (auto const& collision : collisions) {
      if (collision.has_mcCollision() && isSelectedMcdCollision(collision)) {
        const auto jetsInCollision = jets.sliceBy(truthQaJetsPerCollision, collision.globalIndex());
        fillTruthQa(collision, jetsInCollision, particles);
      }
    }
  }
  PROCESS_SWITCH(DoubleBJetGnn, processMCTruth, "Analyze MC jets using truth beauty multiplicity and decay-chain indices", true);

  void processMCTruthSub(FilteredCollisionsMCD const& collisions, MCPJets const& jets, McCollisions const&)
  {
    fillMcpPrior(collisions, jets, HIST("_sub"));
  }
  PROCESS_SWITCH(DoubleBJetGnn, processMCTruthSub, "Fill the _sub particle-level prior using withSubMcp for its pT axis", false);

  std::optional<MCPJets::iterator> findMatchedMcpJet(auto const& collision, auto const& jet) const
  {
    if (!collision.has_mcCollision()) {
      return std::nullopt;
    }

    std::optional<MCPJets::iterator> match;
    float bestDistance = 0.f;
    for (auto const& candidate : jet.template matchedJetGeo_as<MCPJets>()) {
      if (candidate.mcCollisionId() != collision.mcCollisionId() || candidate.r() != jet.r() ||
          candidate.nOpenB() < 0 || !isAcceptedJetKinematics(candidate)) {
        continue;
      }
      const float distance = jetutilities::deltaR(jet, candidate);
      if (std::isfinite(distance) &&
          (!match || distance < bestDistance || (distance == bestDistance && candidate.globalIndex() < match->globalIndex()))) {
        match.emplace(candidate);
        bestDistance = distance;
      }
    }
    return match;
  }

  bool passesMatchedMcpVertexSelection(auto const& collision) const
  {
    return collision.has_mcCollision() &&
           std::abs(collision.template mcCollision_as<McCollisions>().posZ()) < eventSelection.vertexZCut.value;
  }

  void fillMcdProduction(MCDJets::iterator const& jet, std::optional<MCPJets::iterator> const& match, float jetPt, float matchedPt, double weight, auto suffix, bool fillInclusivePerformance)
  {
    const int prediction = jet.nOpenBML();
    const int nOpenB = std::min(jet.nOpenB(), 3);
    const bool validPrediction = isValidOpenBPrediction(prediction);
    if (validPrediction) {
      productionRegistry.fill(HIST("data/h2_jetPt_nOpenB") + suffix, jetPt, prediction, weight);
      productionRegistry.fill(HIST("unfolding/h2_posterior") + suffix, jetPt, prediction, weight);
      if (match) {
        productionRegistry.fill(HIST("unfolding/h_posterior_matched") + suffix, jetPt, prediction, weight);
      }
    }
    if (match) {
      productionRegistry.fill(HIST("unfolding/h2_prior_matched") + suffix, matchedPt, std::min(match->nOpenB(), 3), weight);
    }
    if (nOpenB < 0) {
      return;
    }
    if (validPrediction) {
      if (fillInclusivePerformance) {
        productionRegistry.fill(HIST("performance/h2_perf_nOpenB"), nOpenB, prediction, weight);
      }
      const int bin = performanceJetPtAxis.FindFixBin(jetPt);
      if (bin >= 1 && bin <= performanceJetPtAxis.GetNbins()) {
        auto const& histograms = std::string_view(suffix.str) == "_sub" ? performanceByJetPtSub : performanceByJetPt;
        histograms[bin - 1]->Fill(nOpenB, prediction, weight);
      }
      if (match) {
        productionRegistry.fill(HIST("unfolding/hSparse_response") + suffix, jetPt, prediction, matchedPt, nOpenB, weight);
      }
    }
  }

  void fillMatchedChainPerformance(FourVector const& reco, FourVector const& truth, double iou, double jetPt, BPairObservables const& pair, int prediction, double weight)
  {
    const bool partial = iou < 1.;
    auto fillCorrelation = [&](auto name, double truthValue, double recoValue) {
      if (std::isfinite(truthValue) && std::isfinite(recoValue)) {
        registry.fill(name, jetPt, pair.deltaR, pair.asymmetry, prediction, static_cast<int>(partial), truthValue, recoValue, weight);
      }
    };
    auto fillResidual = [&](auto name, double value) {
      if (std::isfinite(value)) {
        registry.fill(name, jetPt, pair.deltaR, pair.asymmetry, prediction, value, weight);
      }
    };

    const double recoPt = reco.Pt();
    const double truthPt = truth.Pt();
    const double recoMass = reco.M();
    const double truthMass = truth.M();
    fillCorrelation(HIST("performance/hSparse_chainPtCorrelation"), truthPt, recoPt);
    fillCorrelation(HIST("performance/hSparse_chainMassCorrelation"), truthMass, recoMass);
    if (recoPt > 0. && truthPt > 0.) {
      const double deltaR = jetutilities::deltaR(truth.Eta(), truth.Phi(), reco.Eta(), reco.Phi());
      if (std::isfinite(deltaR)) {
        registry.fill(HIST("performance/hSparse_chainDeltaR"), jetPt, pair.deltaR, pair.asymmetry, prediction, static_cast<int>(partial), deltaR, weight);
      }
    }
    if (partial) {
      if (truthPt > 0.) {
        fillResidual(HIST("performance/hSparse_chainPtResidual"), (recoPt - truthPt) / truthPt);
      }
      fillResidual(HIST("performance/hSparse_chainMassResidual"), recoMass - truthMass);
      if (truthMass > 0.) {
        fillResidual(HIST("performance/hSparse_chainRelativeMassResidual"), (recoMass - truthMass) / truthMass);
      }
    }
  }

  void fillClusteringPerformance(MCDJets::iterator const& jet, RecoClusters const& recoRows, TruthClusters const& truthClusters, double weight)
  {
    using namespace analysis::decaychain;
    const double jetPt = jet.pt();
    const int nOpenB = jet.nOpenB();
    const int prediction = jet.nOpenBML();
    const auto truthRows = truthClusters.sliceBy(truthClustersPerJet, jet.globalIndex());

    // Keep jets without a usable pair in the pair-axis underflows for inclusive projections.
    BPairObservables pair{};
    pair.deltaR = -1.;
    pair.asymmetry = -1.;
    if (nOpenB == 2 && truthRows.size() == 2) {
      const auto first = truthRows.rawIteratorAt(0);
      const auto second = truthRows.rawIteratorAt(1);
      const FourVector p1{first.px(), first.py(), first.pz(), first.e()};
      const FourVector p2{second.px(), second.py(), second.pz(), second.e()};
      if (first.clusterId() != second.clusterId() && std::isfinite(p1.Pt()) && std::isfinite(p2.Pt())) {
        const auto kinematics = analysis::bjet::getBPairObservables(p1, p2, jet.eta(), jet.phi());
        if (std::isfinite(kinematics.deltaR) && std::isfinite(kinematics.asymmetry)) {
          pair = kinematics;
        }
      }
    }
    registry.fill(HIST("performance/hSparse_clusterPerformance"), jetPt, std::clamp(nOpenB, -1, 3), std::min<int64_t>(recoRows.size(), 32),
                  std::min<int64_t>(truthRows.size(), 32), prediction, std::min<std::size_t>(jet.tracksGnnIds().size(), 64), pair.deltaR, pair.asymmetry, weight);
    if (nOpenB != 2) {
      return;
    }

    const auto reco = loadClusterPartition(recoRows);
    const auto truth = loadClusterPartition(truthRows);
    const auto quality = evaluateClusterQuality(reco, truth);
    const std::array sums{
      1., static_cast<double>(quality.truthTracks), static_cast<double>(quality.recoTracks), static_cast<double>(quality.backgroundTracks),
      quality.bcubedPrecisionSum, quality.bcubedRecallSum,
      static_cast<double>(truth.size()), static_cast<double>(reco.size()), static_cast<double>(quality.missed), static_cast<double>(quality.split), static_cast<double>(quality.merged),
      static_cast<double>(quality.truthSingletons), static_cast<double>(quality.recoSingletons), static_cast<double>(quality.exactSingletons),
      static_cast<double>(quality.matchesAtHalfIoU.size()), static_cast<double>(quality.matchedAtThreeQuartersIoU), quality.bestIoUSum};
    static_assert(sums.size() == clusterQualityLabels.size());
    for (std::size_t metric = 0; metric < sums.size(); ++metric) {
      if (sums[metric] != 0.) {
        registry.fill(HIST("performance/hSparse_clusterQuality"), jetPt, pair.deltaR, pair.asymmetry, prediction, metric, weight * sums[metric]);
      }
    }
    for (auto const& [truthId, recovery] : quality.recovery) {
      const double bestIoU = std::floor(100. * recovery.bestIoU + 1.e-9) / 100.;
      registry.fill(HIST("performance/hSparse_truthChainRecovery"), jetPt, pair.deltaR, pair.asymmetry, prediction,
                    std::min<std::size_t>(truth.at(truthId).members.size(), 32), bestIoU, static_cast<int>(recovery.matchedAtHalfIoU), weight);
    }
    for (auto const& [recoId, match] : quality.matchesAtHalfIoU) {
      fillMatchedChainPerformance(reco.at(recoId).momentum, truth.at(match.truthId).momentum, match.iou, jetPt, pair, prediction, weight);
    }
  }

  std::map<uint16_t, FourVector> getRecoDecayChains(RecoClusters const& clusters, std::unordered_set<int64_t>& usedTrackIds)
  {
    std::map<uint16_t, FourVector> decayChains;
    for (auto const& cluster : clusters) {
      FourVector momentum;
      std::size_t nAccepted = 0;
      const auto members = cluster.tracksGnn_as<RecoGnnTracks>();
      for (auto const& member : members) {
        const auto track = member.track_as<RecoTracks>();
        if (isAcceptedTrack(track)) {
          momentum += analysis::bjet::pionTrackMomentum(track);
          usedTrackIds.insert(track.globalIndex());
          ++nAccepted;
        }
      }
      if (nAccepted == members.size()) {
        momentum.SetCoordinates(cluster.px(), cluster.py(), cluster.pz(), cluster.e());
      }
      if (nAccepted > 0) {
        decayChains.emplace(cluster.clusterId(), momentum);
      }
    }
    return decayChains;
  }

  void processMCReco(CollisionsMCD::iterator const& collision, MCDJets const& jets, RecoTracks const&, RecoGnnTracks const&, RecoClusters const& clusters, TruthClusters const& truthClusters, MCPJets const&, aod::JMcParticles const&, McCollisions const&)
  {
    const bool acceptedCollision = isSelectedMcdCollision(collision);
    const double weight = eventSelection.useEventWeight ? collision.weight() : 1.;
    for (auto const& jet : jets) {
      // Include jets with no truth label or no cluster rows, including jets rejected by GNN selection.
      const auto recoRows = clusters.sliceBy(clustersPerJet, jet.globalIndex());
      registry.fill(HIST("performance/h2_nOpenB_nChainClusters"), std::clamp(jet.nOpenB(), -1, 3), std::min<int64_t>(recoRows.size(), 32), weight);
      if (!acceptedCollision || !isAcceptedJetKinematics(jet) || !isAcceptedRecoJetShape<RecoTracks>(jet)) {
        continue;
      }
      const bool validPrediction = isValidOpenBPrediction(jet.nOpenBML());
      if (validPrediction && jet.tracksGnnIds().size() >= 2) {
        fillClusteringPerformance(jet, recoRows, truthClusters, weight);
      }
      const bool fillCandidateQa = isDoubleBTagged(jet);
      const auto match = findMatchedMcpJet(collision, jet);
      fillMcdProduction(jet, match, jet.pt(), match ? match->pt() : 0.f, weight, HIST(""), true);
      if (!fillCandidateQa) {
        continue;
      }
      std::unordered_set<int64_t> usedTrackIds;
      const auto decayChains = getRecoDecayChains(recoRows, usedTrackIds);
      fillRecoHistograms<RecoTracks>(jet, decayChains, usedTrackIds, weight);
      if (match && !decayChains.empty() && passesMatchedMcpVertexSelection(collision)) {
        const auto hadrons = analysis::bjet::collectTruthBeautyHadrons(*match);
        fillMatchedPartialMassHistograms(decayChains, [](auto const& chain) -> auto const& { return chain; }, hadrons, jet.r() / 100., HIST("_reco"), weight);
      }
    }
  }
  PROCESS_SWITCH(DoubleBJetGnn, processMCReco, "Fill the unfolding response, clustering performance and reco candidate QA", false);

  void processMCRecoSub(CollisionsMCDSub::iterator const& collision, MCDJets const& jets, RecoTracks const&, MCPJets const&, McCollisions const&)
  {
    if (!isSelectedMcdCollision(collision)) {
      return;
    }
    const double weight = eventSelection.useEventWeight ? collision.weight() : 1.;
    for (auto const& jet : jets) {
      if (!isAcceptedJetKinematics(jet) || !isAcceptedRecoJetShape<RecoTracks>(jet)) {
        continue;
      }
      const auto match = findMatchedMcpJet(collision, jet);
      const float matchedPt = match ? productionMcpJetPt(*match, HIST("_sub")) : 0.f;
      fillMcdProduction(jet, match, subtractedRecoJetPt(jet, collision), matchedPt, weight, HIST("_sub"), !doprocessMCReco);
    }
  }
  PROCESS_SWITCH(DoubleBJetGnn, processMCRecoSub, "Fill UE-subtracted MCD closure and unfolding histograms", false);

  void fillRecoEventSelection(EventStages const& stages, auto const& jets, double weight, bool fillCounter, auto histogram, auto getJetPt)
  {
    if (fillCounter) {
      for (std::size_t i = 0; i < stages.size(); ++i) {
        if (stages[i]) {
          registry.fill(HIST("event_selection/hCollCounter"), i + 1, weight);
        }
      }
    }
    for (auto const& jet : jets) {
      if (!isAcceptedRecoJetShape<RecoTracks>(jet)) {
        continue;
      }
      const float jetPt = getJetPt(jet);
      for (std::size_t i = 0; i < stages.size(); ++i) {
        if (stages[i]) {
          registry.fill(histogram, jetPt, i, weight);
        }
      }
    }
  }

  void processMCRecoSel(CollisionsMCD::iterator const& collision, FilteredMCDJets const& jets, RecoTracks const&, McCollisions const&)
  {
    if (!passesOutlierRejection(collision) || !isEvaluationRecoCollision(collision)) {
      return;
    }
    const double weight = eventSelection.useEventWeight ? collision.weight() : 1.;
    fillRecoEventSelection(getRecoEventStages(collision), jets, weight, true, HIST("event_selection/h2_jetpT_evtsel"), [](auto const& jet) { return jet.pt(); });
  }
  PROCESS_SWITCH(DoubleBJetGnn, processMCRecoSel, "Count reco collisions and jets at each event-selection stage", false);

  void fillMcpJetEventSelection(MCPJets const& jets, EventStages const& stages, double weight, auto suffix)
  {
    for (auto const& jet : jets) {
      if (!isAcceptedJetKinematics(jet)) {
        continue;
      }
      const float jetPt = productionMcpJetPt(jet, suffix);
      for (std::size_t i = 0; i < stages.size(); ++i) {
        if (!stages[i]) {
          continue;
        }
        productionRegistry.fill(HIST("event_selection/h2_mcpJetPt_evtsel") + suffix, jetPt, i, weight);
        switch (std::clamp(jet.nOpenB(), -1, 3)) {
          case 0:
            productionRegistry.fill(HIST("event_selection/h2_mcpJetPt_0b_evtsel") + suffix, jetPt, i, weight);
            break;
          case 1:
            productionRegistry.fill(HIST("event_selection/h2_mcpJetPt_sb_evtsel") + suffix, jetPt, i, weight);
            break;
          case 2:
            productionRegistry.fill(HIST("event_selection/h2_mcpJetPt_db_evtsel") + suffix, jetPt, i, weight);
            break;
          case 3:
            productionRegistry.fill(HIST("event_selection/h2_mcpJetPt_xb_evtsel") + suffix, jetPt, i, weight);
            break;
          default:
            break;
        }
      }
    }
  }

  void analyzeMcEventStages(McCollisions const& mcCollisions, MCPJets const& jets, CollisionsMCD const& collisions, auto suffix, bool fillCounter)
  {
    for (auto const& mcCollision : mcCollisions) {
      if (mcCollision.isOutlier() || !isEvaluationCollision(mcCollision.mcCollisionId())) {
        continue;
      }
      EventStages stages{};
      stages[0] = true;
      stages[1] = std::abs(mcCollision.posZ()) < eventSelection.vertexZCut;
      const auto jetsInCollision = jets.sliceBy(jetsPerMcCollision, mcCollision.globalIndex());
      for (auto const& recoCollision : collisions.sliceBy(recoCollisionsPerMcCollision, mcCollision.globalIndex())) {
        if (recoCollision.isOutlier()) {
          continue;
        }
        auto recoStages = getRecoEventStages(recoCollision);
        recoStages[0] = stages[0];
        recoStages[1] = stages[1];
        const double weight = eventSelection.useEventWeight ? recoCollision.weight() : 1.;
        fillMcpJetEventSelection(jetsInCollision, recoStages, weight, suffix);
        if (fillCounter && stages[1]) {
          for (std::size_t i = 2; i < stages.size(); ++i) {
            stages[i] |= recoStages[i];
          }
        }
      }
      if (fillCounter) {
        const double weight = eventSelection.useEventWeight ? mcCollision.weight() : 1.;
        for (std::size_t i = 0; i < stages.size(); ++i) {
          if (stages[i]) {
            registry.fill(HIST("event_selection/hMcCollCounter"), i + 1, weight);
          }
        }
      }
    }
  }

  void processMCTruthSelSub(McCollisions const& mcCollisions, MCPJets const& jets, CollisionsMCD const& collisions)
  {
    analyzeMcEventStages(mcCollisions, jets, collisions, HIST("_sub"), false);
  }
  PROCESS_SWITCH(DoubleBJetGnn, processMCTruthSelSub, "Fill _sub particle-level event-selection histograms using withSubMcp for jet pT", false);

  void processMCTruthSel(McCollisions const& mcCollisions, MCPJets const& jets, CollisionsMCD const& collisions)
  {
    analyzeMcEventStages(mcCollisions, jets, collisions, HIST(""), true);
  }
  PROCESS_SWITCH(DoubleBJetGnn, processMCTruthSel, "Count particle-level collisions and jets at each event-selection stage", false);

  void processDataSel(CollisionsData::iterator const& collision, DataSelectionJets const& jets, RecoTracks const&)
  {
    if (!doprocessMCRecoSel) {
      fillRecoEventSelection(getRecoEventStages(collision), jets, 1., true, HIST("event_selection/h2_jetpT_evtsel"), [](auto const& jet) { return jet.pt(); });
    }
  }
  PROCESS_SWITCH(DoubleBJetGnn, processDataSel, "Count data collisions and jets at each event-selection stage", false);

  void processDataSelSub(CollisionsDataSub::iterator const& collision, DataSelectionJets const& jets, RecoTracks const&)
  {
    const bool fillCounter = !doprocessDataSel && !doprocessMCRecoSel;
    fillRecoEventSelection(getRecoEventStages(collision), jets, 1., fillCounter, HIST("event_selection/h2_jetpT_evtsel_sub"), [&](auto const& jet) { return subtractedRecoJetPt(jet, collision); });
  }
  PROCESS_SWITCH(DoubleBJetGnn, processDataSelSub, "Count data jets by UE-subtracted pT at each event-selection stage", false);

  void processDataSub(soa::Filtered<CollisionsDataSub>::iterator const& collision, FilteredDataJets const& jets, RecoTracks const&)
  {
    if (doprocessMCRecoSub || !passesRecoEventSelection(collision)) {
      return;
    }
    for (auto const& jet : jets) {
      if (isValidOpenBPrediction(jet.nOpenBML()) && isAcceptedRecoJetShape<RecoTracks>(jet)) {
        productionRegistry.fill(HIST("data/h2_jetPt_nOpenB_sub"), subtractedRecoJetPt(jet, collision), jet.nOpenBML(), 1.);
      }
    }
  }
  PROCESS_SWITCH(DoubleBJetGnn, processDataSub, "Fill the UE-subtracted data jet spectrum", false);

  void processData(FilteredCollisionsData::iterator const& collision, FilteredDataJets const& jets, RecoTracks const&, DataGnnTracks const&)
  {
    if (!passesRecoEventSelection(collision)) {
      return;
    }

    for (auto const& jet : jets) {
      if (!isAcceptedRecoJetShape<RecoTracks>(jet)) {
        continue;
      }
      if (!doprocessMCReco && isValidOpenBPrediction(jet.nOpenBML())) {
        productionRegistry.fill(HIST("data/h2_jetPt_nOpenB"), jet.pt(), jet.nOpenBML(), 1.);
      }
      if (!isDoubleBTagged(jet)) {
        continue;
      }
      std::unordered_set<int64_t> usedTrackIds;
      const auto decayChains = analysis::bjet::reconstructPredictedDecayChains<RecoTracks, DataGnnTracks>(jet, [this](auto const& track) { return isAcceptedTrack(track); }, &usedTrackIds);
      fillRecoHistograms<RecoTracks>(jet, decayChains, usedTrackIds, 1.);
    }
  }
  PROCESS_SWITCH(DoubleBJetGnn, processData, "Analyze GNN-selected data double-b candidates using predicted decay chains", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<DoubleBJetGnn>(cfgc, TaskName{"double-b-jet-gnn"})};
}
