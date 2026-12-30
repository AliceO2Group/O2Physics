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

#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"

#include <CommonConstants/PhysicsConstants.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <Math/Vector4D.h> // IWYU pragma: keep (Lorentz vector and coordinate definitions)
#include <Math/Vector4Dfwd.h>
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
#include <type_traits>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace o2::analysis::bjet::pair
{
// The inclusive pair and performance use all members. Candidate QA applies the analysis track cuts.
struct PidCluster {
  FourVector full;
  FourVector accepted;
};
using PidClusters = std::vector<PidCluster>;

// Equal-pT clusters retain their order in the producer table (ascending cluster ID).
inline Values clusterPair(auto const& jet, auto const& rows, bool exact, PidClusters const* pid = nullptr)
{
  if (rows.size() < 2 || (exact && rows.size() != 2)) {
    return {.pt = jet.pt()};
  }
  std::array<FourVector, 2> leading{};
  std::array<double, 2> pts{-1., -1.};
  for (auto const& row : rows) {
    const auto momentum = pid ? pid->at(row.globalIndex()).full : FourVector{row.px(), row.py(), row.pz(), row.e()};
    const double pt = momentum.Pt();
    if (pt > pts[0]) {
      leading[1] = leading[0];
      pts[1] = pts[0];
      leading[0] = momentum;
      pts[0] = pt;
    } else if (pt > pts[1]) {
      leading[1] = momentum;
      pts[1] = pt;
    }
  }
  return pts[1] >= 0. ? observables(jet, leading[0], leading[1]) : Values{.pt = jet.pt()};
}

inline Values hadronPair(auto const& jet)
{
  const auto ids = jet.beautyHadronsIds();
  if (ids.size() != 2 || ids[0] == ids[1]) {
    return {.pt = jet.pt()};
  }
  const auto hadrons = collectTruthBeautyHadrons(jet);
  return observables(jet, hadrons[0].momentum, hadrons[1].momentum);
}

struct Selection {
  const char* suffix;
  bool pass;
};

// The first two suffixes also define the data categories.
constexpr auto recoSelections(int prediction, int nOpenB)
{
  const bool g = prediction == 2;
  const bool truth = nOpenB == 2;
  return std::array{Selection{.suffix = "", .pass = true}, Selection{.suffix = "-g", .pass = g},
                    Selection{.suffix = "-truth", .pass = truth}, Selection{.suffix = "-g-truth", .pass = g && truth}};
}
constexpr std::array RecoFamilies{"_gnn", "_gnnm"};
constexpr int DataCategories = 2;

// An unmatched MCP jet has zero reconstructed chains and no prediction.
constexpr auto truthSelections(int count, int prediction, bool matched)
{
  const bool exact = count == 2;
  const bool multi = count >= 2;
  const bool g = prediction == 2;
  return std::array{Selection{.suffix = "_truth", .pass = true}, Selection{.suffix = "_truth-nreco", .pass = !matched},
                    Selection{.suffix = "_truth-gnn", .pass = exact}, Selection{.suffix = "_truth-gnn-g", .pass = exact && g},
                    Selection{.suffix = "_truth-gnnm", .pass = multi}, Selection{.suffix = "_truth-gnnm-g", .pass = multi && g}};
}

struct Axes {
  framework::AxisSpec pt, separation, radius, asymmetry, z, kt, mass, singleMass;
};

// Reassigning track masses changes energy only. Both sparse spectra include a mass axis.
struct MassSpectra {
  std::shared_ptr<TH1> mass, singleMass;
  std::shared_ptr<TH2> masses;
  std::shared_ptr<THnSparse> pairSparse, chainSparse;

  void book(framework::HistogramRegistry& registry, std::string const& path, std::string const& suffix, Axes const& axes)
  {
    using framework::HistType;
    auto add = [&](char const* name, framework::AxisSpec const& axis) {
      return registry.add<TH1>(path + name + suffix, "", HistType::kTH1F, {axis}, true);
    };
    mass = add("h_mBB", axes.mass);
    singleMass = add("h_mB", axes.singleMass);
    auto leadingMass = axes.singleMass;
    auto subleadingMass = axes.singleMass;
    if (axes.singleMass.title.has_value()) {
      leadingMass.title = "Leading " + *axes.singleMass.title;
      subleadingMass.title = "Subleading " + *axes.singleMass.title;
    }
    masses = registry.add<TH2>(path + "h2_mB" + suffix, "", HistType::kTH2F, {leadingMass, subleadingMass}, true);
    pairSparse = registry.add<THnSparse>(path + "hSparse_BB" + suffix, "", HistType::kTHnSparseF,
                                         {axes.pt, axes.separation, axes.radius, axes.asymmetry, axes.z, axes.kt, axes.mass}, true);
    chainSparse = registry.add<THnSparse>(path + "hSparse_B" + suffix, "", HistType::kTHnSparseF,
                                          {axes.pt, axes.separation, axes.asymmetry, leadingMass, subleadingMass}, true);
  }

  void fill(Values const& v, double weight) const
  {
    mass->Fill(v.mass, weight);
    singleMass->Fill(v.leadingMass, weight);
    singleMass->Fill(v.subleadingMass, weight);
    masses->Fill(v.leadingMass, v.subleadingMass, weight);
    const std::array bb{v.pt, v.separation, v.radius, v.asymmetry, v.z, v.kt, v.mass};
    const std::array b{v.pt, v.separation, v.asymmetry, v.leadingMass, v.subleadingMass};
    pairSparse->Fill(bb.data(), weight);
    chainSparse->Fill(b.data(), weight);
  }
};

struct Spectra {
  MassSpectra massSpectra;
  std::shared_ptr<TH1> separation, radius, asymmetry, z, kt;

  void book(framework::HistogramRegistry& registry, std::string const& path, std::string const& suffix, Axes const& axes)
  {
    massSpectra.book(registry, path, suffix, axes);
    auto add = [&](char const* name, framework::AxisSpec const& axis) {
      return registry.add<TH1>(path + name + suffix, "", framework::HistType::kTH1F, {axis}, true);
    };
    separation = add("h_RBB", axes.separation);
    radius = add("h_rBB", axes.radius);
    asymmetry = add("h_AT", axes.asymmetry);
    z = add("h_zBB", axes.z);
    kt = add("h_kTBB", axes.kt);
  }

  void fill(Values const& v, double weight) const
  {
    massSpectra.fill(v, weight);
    separation->Fill(v.separation, weight);
    radius->Fill(v.radius, weight);
    asymmetry->Fill(v.asymmetry, weight);
    z->Fill(v.z, weight);
    kt->Fill(v.kt, weight);
  }
};

} // namespace o2::analysis::bjet::pair

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;

namespace bbpair = o2::analysis::bjet::pair;

struct DoubleBJetGnn {
  HistogramRegistry registry{"histograms"};
  HistogramRegistry productionRegistry{"production", {}, OutputObjHandlingPolicy::AnalysisObject, false, true};

  // Each registry holds at most 512 objects. Use disjoint paths in the same ROOT directory.
  HistogramRegistry pairGnnRegistry{"pairGnn"};
  HistogramRegistry pairChainRegistry{"pairChain"};
  HistogramRegistry pairHadronRegistry{"pairHadron"};

  struct : ConfigurableGroup {
    std::string prefix = "axisBB";
    ConfigurableAxis jetPt{"jetPt", {300, 0., 300.}, ";#it{p}_{T, ch jet} (GeV/#it{c});"};
    ConfigurableAxis jetPtSub{"jetPtSub", {300, -50., 250.}, ";#it{p}_{T, ch jet}^{sub} (GeV/#it{c});"};
    ConfigurableAxis nOpenB{"nOpenB", {4, -0.5, 3.5}, ";#it{n}_{B};"};
    ConfigurableAxis RBB{"RBB", {6, 0., 0.6}, ";#Delta#it{R}_{BB};"};
    ConfigurableAxis rBB{"rBB", {6, 0., 0.6}, ";#it{r}_{BB};"};
    ConfigurableAxis AT{"AT", {4, 0., 1.}, ";#it{A}_{T, BB};"};
    ConfigurableAxis zBB{"zBB", {5, 0.0, 1.0}, ";#it{z}_{BB};"};
    ConfigurableAxis kTBB{"kTBB", {200, 0., 100.}, ";#it{k}_{T, BB} (GeV/#it{c});"};
    ConfigurableAxis mBB{"mBB", {200, 0., 200.}, ";#it{m}_{BB} (GeV/#it{c}^{2});"};
    ConfigurableAxis mB{"mB", {200, 0., 100.}, ";#it{m}_{B} (GeV/#it{c}^{2});"};
  } axisBB;

  struct RecoPairSpectra {
    bbpair::Spectra gnnchain, chain;
    bbpair::MassSpectra gnnPid, nsigmaPid;
  };
  std::array<std::array<bbpair::Spectra, bbpair::DataCategories>, bbpair::RecoFamilies.size()> dataPairs;
  std::array<std::array<bbpair::MassSpectra, bbpair::DataCategories>, bbpair::RecoFamilies.size()> dataPidPairs, dataNSigmaPairs;
  std::array<std::array<RecoPairSpectra, bbpair::recoSelections(0, 0).size()>, bbpair::RecoFamilies.size()> recoPairs;
  std::array<bbpair::Spectra, bbpair::truthSelections(0, 0, false).size()> truthPairs;
  std::shared_ptr<TH2> dataJetPtCategory, mcdJetPtCategory, mcpJetPtCategory;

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
    Configurable<float> nSigmaMax{"nSigmaMax", 3.f, "Maximum TPC or combined TPC/TOF distance for pion, kaon and proton identification"};
    Configurable<bool> useLeptonMass{"useLeptonMass", true, "Use electron and muon masses for predicted leptons in GNN PID clusters (otherwise use the charged pion mass)"};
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
  using CollisionsMCD = soa::Join<aod::JetCollisionsMCD, aod::JCollisionPIs, aod::BJetCollisionOutliers>;
  using FilteredCollisionsMCD = soa::Filtered<CollisionsMCD>;

  using DataJets = soa::Join<aod::BJetDataJets, aod::BJetDataConstituents, aod::ChargedJetDoubleBTags, aod::ChargedJetOpenBTags>;
  using FilteredDataJets = soa::Filtered<DataJets>;
  using DataSelectionJets = soa::Filtered<soa::Join<aod::BJetDataJets, aod::BJetDataConstituents>>;
  using MCDJets = soa::Join<aod::BJetMCDJets, aod::BJetMCDConstituents, aod::BJetMCDMatches, aod::ChargedMCDetectorLevelJetFlavourDefMultipleB, aod::ChargedMCDetectorLevelJetGnnTrackIds, aod::ChargedMCDetectorLevelJetDoubleBTags, aod::ChargedMCDetectorLevelJetOpenBTags>;
  using TaggedMCDJets = soa::Join<MCDJets, aod::ChargedMCDetectorLevelJetFlavourDef, aod::ChargedMCDetectorLevelJetTags>;
  using FilteredMCDJets = soa::Filtered<MCDJets>;
  using MCPJets = soa::Join<aod::BJetMCPJets, aod::ChargedMCParticleLevelJetFlavourDefMultipleB, aod::ChargedMCParticleLevelJetBeautyHadronIds>;

  using McCollisions = soa::Join<aod::JetMcCollisions, aod::JMcCollisionPIs, aod::BJetMcCollisionOutliers>;

  using CollisionsDataSub = soa::Join<CollisionsData, aod::BkgChargedRhos>;
  using CollisionsMCDSub = soa::Join<CollisionsMCD, aod::BkgChargedRhos>;

  using TracksMCD = soa::Join<aod::BJetInputTracksMCD, aod::JTrackExtras>;
  using GnnTracks = soa::Join<aod::ChargedMCDetectorLevelJetGnnTracks, aod::ChargedMCDetectorLevelJetVertexIndexDef>;
  using RecoTracks = soa::Join<aod::BJetInputTracks, aod::JTrackExtras>;
  using DataGnnTracks = aod::ChargedJetGnnTracks;
  using RecoGnnTracks = aod::ChargedMCDetectorLevelJetGnnTracks;

  using RecoClusters = aod::ChargedMCDetectorLevelJetDecayChainClusters;
  using TruthClusters = aod::ChargedMCDetectorLevelJetTruthDecayClusters;

  using BPairObservables = analysis::bjet::BPairObservables;
  using FourVector = analysis::bjet::FourVector;
  using BeautyPairOrigin = jettaggingutilities::BeautyPairOrigin;

  using DataClusters = aod::ChargedJetDecayChainClusters;
  PresliceOptional<DataClusters> dataClustersPerJet = aod::jetdecaychain::jetId;
  PresliceOptional<TaggedMCDJets> recoJetsPerCollision = aod::jet::collisionId;
  PresliceOptional<RecoClusters> clustersPerJet = aod::jetdecaychain::mcdJetId;
  PresliceOptional<TruthClusters> truthClustersPerJet = aod::jetdecaychain::mcdJetId;
  PresliceOptional<FilteredMCDJets> truthQaJetsPerCollision = aod::jet::collisionId;
  PresliceOptional<MCPJets> jetsPerMcCollision = aod::jet::mcCollisionId;
  PresliceUnsortedOptional<CollisionsMCD> recoCollisionsPerMcCollision = aod::jmccollisionlb::mcCollisionId;

  // Keep the standard bjetTaggingGnn event-selection stage order.
  static constexpr std::array<const char*, 14> eventStageLabels{
    "INEL", "INEL+Zvtx", "Coll", "Coll+Zvtx", "TVX", "TVX+Zvtx",
    "TVX+NoTFB", "TVX+NoTFB+Zvtx", "Sel8", "Sel8+Zvtx", "Sel8Full", "Sel8Full+Zvtx",
    "Sel8FullGood", "Sel8FullGood+Zvtx"};
  static constexpr std::array<const char*, 5> recoStageSelections{"TVX", "TVX+NoTimeFrameBorder", "sel8", "sel8Full", "sel8Full+IsGoodZvtxFT0vsPV"};
  static constexpr std::array<const char*, 4> nOpenBLabels{"non-b", "single-b", "double-b", "multiple-b"};
  using EventStages = std::array<bool, eventStageLabels.size()>;
  std::array<std::vector<int>, recoStageSelections.size()> recoStageBits;

  static constexpr std::array DbFlavourNames{"lf", "c", "sb", "db", "xb"};
  std::array<std::shared_ptr<TH2>, DbFlavourNames.size()> dbByFlavour;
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

  // Read PID only on request. GNN node IDs, unlike JTrack IDs, identify a track in a particular jet.
  bbpair::PidClusters dataPidClusters, mcdPidClusters;
  bbpair::PidClusters dataNSigmaClusters, mcdNSigmaClusters;
  bool useNSigma() const { return dowithNSigmaData.value || dowithNSigmaMcd.value; }
  bool usePid() const { return dowithPidData.value || dowithPidMcd.value; }

  using NSigmaTracks = soa::Join<aod::Tracks, aod::TracksExtra, aod::pidEvTimeFlags,
                                 aod::pidTPCFullPi, aod::pidTPCFullKa, aod::pidTPCFullPr,
                                 aod::pidTOFFullPi, aod::pidTOFFullKa, aod::pidTOFFullPr>;

  // Same pi/K/p minimum-distance prescription as BeautyAliGN compare_nsigma.py.
  // Keep untagged tracks in the cluster with their baseline pion mass.
  double nSigmaMass(NSigmaTracks::iterator const& track) const
  {
    constexpr std::array Masses{constants::physics::MassPionCharged, constants::physics::MassKaonCharged, constants::physics::MassProton};
    const auto valid = [](float value) { return std::isfinite(value) && value != -999.f; };
    const std::array tpc{track.tpcNSigmaPi(), track.tpcNSigmaKa(), track.tpcNSigmaPr()};
    if (!track.hasTPC() || !std::ranges::all_of(tpc, valid)) {
      return Masses.front();
    }
    const std::array tof{track.tofNSigmaPi(), track.tofNSigmaKa(), track.tofNSigmaPr()};
    const bool useTof = track.hasTOF() && track.isEvTimeDefined() && std::ranges::all_of(tof, valid);
    double best = gnnConfig.nSigmaMax.value;
    std::size_t species = 0;
    for (std::size_t i = 0; i < tpc.size(); ++i) {
      const double distance = useTof ? std::hypot(tpc[i], tof[i]) : std::abs(tpc[i]);
      if (distance < best) {
        species = i;
        best = distance;
      }
    }
    return Masses[species];
  }

  void sumClusters(auto const& clusters, bbpair::PidClusters& result, auto massFor)
  {
    result.clear();
    result.reserve(clusters.size());
    for (auto const& cluster : clusters) {
      auto& sums = result.emplace_back();
      for (auto const& member : cluster.tracksGnn()) {
        const auto track = member.template track_as<RecoTracks>();
        const double mass = massFor(member, track);
        const ROOT::Math::PxPyPzMVector p{track.px(), track.py(), track.pz(), mass};
        sums.full += p;
        if (isAcceptedTrack(track)) {
          sums.accepted += p;
        }
      }
      // Mass assignment changes only the energy. Keep the stored three-momentum
      // so rounding cannot move z or the leading pair across a selection boundary.
      sums.full = ROOT::Math::PxPyPzMVector{cluster.px(), cluster.py(), cluster.pz(), sums.full.M()};
    }
  }

  void loadPidClusters(auto const& clusters, auto const& nodes, auto const& tags, bbpair::PidClusters& result)
  {
    using Pid = aod::jetgnnscore::TrackPid;
    if (nodes.size() != tags.size()) {
      LOG(fatal) << "Expected one PID flag per GNN node. Enable full inference with a track_pid_logits head.";
    }
    sumClusters(clusters, result, [&](auto const& member, auto const&) {
      const auto pid = static_cast<Pid>(tags.rawIteratorAt(member.globalIndex()).trackPidML());
      if (pid < Pid::Background || pid > Pid::Other) {
        LOG(fatal) << "Missing or invalid PID for clustered GNN node " << member.globalIndex();
      }
      // Background and other retain the pion hypothesis and stay in the cluster.
      double mass = constants::physics::MassPionCharged;
      if (pid == Pid::Kaon) {
        mass = constants::physics::MassKaonCharged;
      } else if (pid == Pid::Proton) {
        mass = constants::physics::MassProton;
      } else if (gnnConfig.useLeptonMass && pid == Pid::Electron) {
        mass = constants::physics::MassElectron;
      } else if (gnnConfig.useLeptonMass && pid == Pid::Muon) {
        mass = constants::physics::MassMuon;
      }
      return mass;
    });
  }

  void loadNSigmaClusters(auto const& clusters, aod::JTrackPIs const& indices, NSigmaTracks const& original, bbpair::PidClusters& result)
  {
    // EWCS tracks preserve JTrack row order. Use the original track only for PID.
    sumClusters(clusters, result, [&](auto const&, auto const& track) {
      const auto id = indices.rawIteratorAt(track.globalIndex()).trackId();
      if (id < 0 || id >= original.size()) {
        LOG(fatal) << "Invalid original track index for nSigma PID: " << id;
      }
      return nSigmaMass(original.rawIteratorAt(id));
    });
  }

  void loadDataNSigma(DataClusters const& clusters, DataGnnTracks const&, RecoTracks const&, aod::JTrackPIs const& indices, NSigmaTracks const& original)
  {
    loadNSigmaClusters(clusters, indices, original, dataNSigmaClusters);
  }
  PROCESS_SWITCH_FULL(DoubleBJetGnn, loadDataNSigma, withNSigmaData, "Add TPC/TOF nSigma masses to data clusters", false);

  void loadMcdNSigma(RecoClusters const& clusters, RecoGnnTracks const&, RecoTracks const&, aod::JTrackPIs const& indices, NSigmaTracks const& original)
  {
    loadNSigmaClusters(clusters, indices, original, mcdNSigmaClusters);
  }
  PROCESS_SWITCH_FULL(DoubleBJetGnn, loadMcdNSigma, withNSigmaMcd, "Add TPC/TOF nSigma masses to detector-level MC clusters", false);

  void loadDataPid(DataClusters const& clusters, DataGnnTracks const& nodes, aod::ChargedJetGnnTrackPidTags const& tags, RecoTracks const&)
  {
    loadPidClusters(clusters, nodes, tags, dataPidClusters);
  }
  PROCESS_SWITCH_FULL(DoubleBJetGnn, loadDataPid, withPidData, "Add PID-mass cluster histograms to processData", false);

  void loadMcdPid(RecoClusters const& clusters, RecoGnnTracks const& nodes, aod::ChargedMCDetectorLevelJetGnnTrackPidTags const& tags, RecoTracks const&)
  {
    loadPidClusters(clusters, nodes, tags, mcdPidClusters);
  }
  PROCESS_SWITCH_FULL(DoubleBJetGnn, loadMcdPid, withPidMcd, "Add PID-mass cluster histograms to processMCReco", false);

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
    return useSubtractedMcpPt(&suffix.str[0]) ? jet.pt() - mcpRho.at(jet.mcCollisionId()) * jet.area() : jet.pt();
  }

  void initProductionHistograms()
  {
    struct {
      AxisSpec jetPt;
      AxisSpec jetPtSub;
      AxisSpec nOpenB{4, -0.5, 3.5, ";#it{n}_{B};"};
      AxisSpec evtsel{static_cast<int>(eventStageLabels.size()), -0.5, eventStageLabels.size() - 0.5, ";event selection;"};
    } const axisProduction{
      .jetPt = {productionConfig.jetPt, ";#it{p}_{T, ch jet} (GeV/#it{c});"},
      .jetPtSub = {productionConfig.jetPtSub, ";#it{p}_{T, ch jet}^{sub} (GeV/#it{c});"}};

    auto labelAxis = [](TAxis* axis, auto const& labels) {
      for (std::size_t i = 0; i < labels.size(); ++i) {
        axis->SetBinLabel(i + 1, labels[i]);
      }
    };
    if (doprocessMCTruth) {
      const AxisSpec origin{5, -2.5, 2.5, "Leading B pair origin"};
      for (auto name : {"h2_mcdJetPt_origin", "h2_mcpJetPt_origin", "h2_doubleBJetPt_origin", "h2_doubleBJetPt_origin_counts"}) {
        auto hist = productionRegistry.add<TH2>(std::string("beauty_pair/") + name, "Leading open-beauty pair", HistType::kTH2D, {axisProduction.jetPt, origin}, true);
        labelAxis(hist->GetYaxis(), jettaggingutilities::BeautyPairOriginLabels);
      }
      productionRegistry.add("beauty_pair/h_doubleBJetPt", "All truth jets with exactly two open-beauty hadrons", HistType::kTH1D, {axisProduction.jetPt}, true);
      productionRegistry.add("beauty_pair/h_correlatedDoubleBJetPt", "Truth double-b jets from one gluon or neutral boson", HistType::kTH1D, {axisProduction.jetPt}, true);
      productionRegistry.add("beauty_pair/p_correlatedFraction", "Confirmed fraction among all truth double-b jets", HistType::kTProfile, {axisProduction.jetPt}, true);
      productionRegistry.add("beauty_pair/h2_correlatedJetPt_RBB", "Confirmed truth pairs", HistType::kTH2D, {axisProduction.jetPt, {axisBB.RBB, "#Delta#it{R}_{BB}"}}, true);
      productionRegistry.add("beauty_pair/h2_correlatedJetPt_mBB", "Confirmed truth pairs", HistType::kTH2D, {axisProduction.jetPt, {axisBB.mBB, "#it{m}_{BB} (GeV/#it{c}^{2})"}}, true);
    }
    auto addPtHistograms = [&](std::string const& suffix, AxisSpec const& pt, bool spectrum, bool prior, bool reco, bool evtsel) {
      const AxisSpec& mcpPt = useSubtractedMcpPt(suffix) ? axisProduction.jetPtSub : axisProduction.jetPt;
      auto addJetPtByNOpenB = [&](std::string const& name, char const* title, AxisSpec const& ptAxis) {
        auto hist = productionRegistry.add<TH2>(name + suffix, title, HistType::kTH2F, {ptAxis, axisProduction.nOpenB}, true);
        labelAxis(hist->GetYaxis(), nOpenBLabels);
        return hist;
      };
      if (spectrum) {
        addJetPtByNOpenB("data/h2_measured", "Jet spectrum by GNN-predicted beauty multiplicity", pt);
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
        for (auto const* flavour : {"0b", "sb", "db", "xb"}) {
          productionRegistry.addClone("event_selection/h2_mcpJetPt_evtsel" + suffix, fmt::format("event_selection/h2_mcpJetPt_{}_evtsel{}", flavour, suffix));
        }
      }
    };
    addPtHistograms("", axisProduction.jetPt, doprocessData || doprocessMCReco, doprocessMCTruth, doprocessMCReco, doprocessMCTruthSel);
    addPtHistograms("_sub", axisProduction.jetPtSub, doprocessDataSub || doprocessMCRecoSub, doprocessMCTruthSub, doprocessMCRecoSub, doprocessMCTruthSelSub);
    if (doprocessMCReco) {
      const AxisSpec dbAxis{300, -15., 15., "#it{D}_{b}"};
      for (size_t i = 0; i < DbFlavourNames.size(); ++i) {
        dbByFlavour[i] = productionRegistry.add<TH2>(fmt::format("performance/h2_jetPt_Db_{}", DbFlavourNames[i]), "Detector-level jet tagging discriminant", HistType::kTH2D, {axisProduction.jetPt, dbAxis}, true);
      }
    }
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

  void initPairHistograms()
  {
    if (!doprocessData && !doprocessMCReco) {
      return;
    }
    const bbpair::Axes axes{.pt = {axisBB.jetPt, "#it{p}_{T, ch jet} (GeV/#it{c})"},
                            .separation = {axisBB.RBB, "#Delta#it{R}_{BB}"},
                            .radius = {axisBB.rBB, "#it{r}_{BB}"},
                            .asymmetry = {axisBB.AT, "#it{A}_{T, BB}"},
                            .z = {axisBB.zBB, "#it{z}_{BB}"},
                            .kt = {axisBB.kTBB, "#it{k}_{T, BB} (GeV/#it{c})"},
                            .mass = {axisBB.mBB, "#it{m}_{BB} (GeV/#it{c}^{2})"},
                            .singleMass = {axisBB.mB, "#it{m}_{B} (GeV/#it{c}^{2})"}};
    const std::string path = "double_b_pair/unfolding/";
    const auto reco = bbpair::recoSelections(0, 0);
    auto bookJetCounts = [&](const std::string& name, int categories) {
      return pairGnnRegistry.add<TH2>(name, "Jet yield by pair selection", HistType::kTH2D,
                                      {axes.pt, {categories, -0.5, categories - 0.5, "Pair selection"}}, true);
    };
    dataJetPtCategory = bookJetCounts("double_b_pair/data/h2_jetPt_category", dataPairs.size() * bbpair::DataCategories);
    if (doprocessMCReco) {
      mcdJetPtCategory = bookJetCounts(path + "h2_mcdJetPt_category", recoPairs.size() * reco.size());
      mcpJetPtCategory = bookJetCounts(path + "h2_mcpJetPt_category", truthPairs.size());
    }
    for (size_t family = 0; family < bbpair::RecoFamilies.size(); ++family) {
      for (size_t i = 0; i < reco.size(); ++i) {
        const std::string suffix = std::string(bbpair::RecoFamilies[family]) + reco[i].suffix;
        if (i < bbpair::DataCategories) {
          dataPairs[family][i].book(pairGnnRegistry, "double_b_pair/data/", suffix, axes);
          if (usePid()) {
            const auto pidSuffix = std::string(bbpair::RecoFamilies[family]) + "_pid" + reco[i].suffix;
            dataPidPairs[family][i].book(pairGnnRegistry, "double_b_pair/data/", pidSuffix, axes);
          }
          if (useNSigma()) {
            dataNSigmaPairs[family][i].book(pairGnnRegistry, "double_b_pair/data/nsigma_pid/", suffix, axes);
          }
          dataJetPtCategory->GetYaxis()->SetBinLabel(1 + family * bbpair::DataCategories + i, suffix.c_str());
        }
        if (doprocessMCReco) {
          auto& spectra = recoPairs[family][i];
          mcdJetPtCategory->GetYaxis()->SetBinLabel(1 + family * reco.size() + i, suffix.c_str());
          spectra.gnnchain.book(pairGnnRegistry, path + "gnnchain/", suffix, axes);
          if (dowithPidMcd) {
            spectra.gnnPid.book(pairGnnRegistry, path + "gnn_pid/", suffix, axes);
          }
          if (dowithNSigmaMcd) {
            spectra.nsigmaPid.book(pairGnnRegistry, path + "nsigma_pid/", suffix, axes);
          }
          spectra.chain.book(pairChainRegistry, path + "chain/", suffix, axes);
        }
      }
    }
    if (doprocessMCReco) {
      const auto truth = bbpair::truthSelections(0, 0, false);
      for (size_t i = 0; i < truth.size(); ++i) {
        truthPairs[i].book(pairHadronRegistry, path + "hadron/", truth[i].suffix, axes);
        mcpJetPtCategory->GetYaxis()->SetBinLabel(1 + i, truth[i].suffix);
      }
      auto addPositionResponse = [&](char const* suffix) {
        pairGnnRegistry.add(fmt::format("{}hSparse_response_positionBB{}", path, suffix), "Detector GNN pair to particle hadron pair", HistType::kTHnSparseF,
                            {axes.pt, axes.separation, axes.radius, axes.pt, axes.separation, axes.radius}, true);
      };
      auto addMassResponse = [&](char const* suffix) {
        pairGnnRegistry.add(fmt::format("{}hSparse_response_mBB{}", path, suffix), "Detector GNN pair to particle hadron pair", HistType::kTHnSparseF,
                            {axes.pt, axes.kt, axes.mass, axes.pt, axes.kt, axes.mass}, true);
      };
      addPositionResponse("_gnn-truth");
      addPositionResponse("_gnn-g-truth");
      addMassResponse("_gnn-truth");
      addMassResponse("_gnn-g-truth");
      if (dowithPidMcd) {
        addMassResponse("_gnn_pid-truth");
        addMassResponse("_gnn_pid-g-truth");
      }
      if (dowithNSigmaMcd) {
        addMassResponse("_nsigma_pid-truth");
        addMassResponse("_nsigma_pid-g-truth");
      }
    }
  }

  void fillRecoPairs(int count, int prediction, int nOpenB, bbpair::Values const& gnn, bbpair::Values const* pid, bbpair::Values const* nsigma, double weight, bbpair::Values const* truthChain = nullptr)
  {
    const auto selections = bbpair::recoSelections(prediction, nOpenB);
    for (size_t family = 0; family < bbpair::RecoFamilies.size(); ++family) {
      const bool inclusiveChains = family == 1;
      if (count < 2 || (!inclusiveChains && count != 2)) {
        continue;
      }
      for (size_t i = 0; i < selections.size(); ++i) {
        if (selections[i].pass) {
          if (i < bbpair::DataCategories) {
            dataPairs[family][i].fill(gnn, weight);
            if (pid) {
              dataPidPairs[family][i].fill(*pid, weight);
            }
            if (nsigma) {
              dataNSigmaPairs[family][i].fill(*nsigma, weight);
            }
            dataJetPtCategory->Fill(gnn.pt, family * bbpair::DataCategories + i, weight);
          }
          if (truthChain) {
            auto const& spectra = recoPairs[family][i];
            mcdJetPtCategory->Fill(gnn.pt, family * selections.size() + i, weight);
            spectra.gnnchain.fill(gnn, weight);
            if (pid) {
              spectra.gnnPid.fill(*pid, weight);
            }
            if (nsigma) {
              spectra.nsigmaPid.fill(*nsigma, weight);
            }
            spectra.chain.fill(*truthChain, weight);
          }
        }
      }
    }
  }

  struct MatchedRecoPair {
    int64_t jetId = -1;
    double distance = 0.;
    int count = 0;
    int prediction = -1;
    int nOpenB = 0;
    bbpair::Values gnn, gnnPid, nsigmaPid;
    double weight = 1.;
  };

  void fillTruthPair(auto const& jet, MatchedRecoPair const* match, double weight)
  {
    const auto hadron = bbpair::hadronPair(jet);
    const auto selections = bbpair::truthSelections(match ? match->count : 0, match ? match->prediction : -1, match != nullptr);
    for (size_t i = 0; i < selections.size(); ++i) {
      if (selections[i].pass) {
        truthPairs[i].fill(hadron, weight);
        mcpJetPtCategory->Fill(jet.pt(), i, weight);
      }
    }
    if (match && match->count == 2 && match->nOpenB == 2 && hadron.mass != bbpair::Underflow) {
      auto fillPosition = [&](auto suffix) {
        const auto& gnn = match->gnn;
        pairGnnRegistry.fill(HIST("double_b_pair/unfolding/hSparse_response_positionBB") + suffix, gnn.pt, gnn.separation, gnn.radius, hadron.pt, hadron.separation, hadron.radius, match->weight);
      };
      // Use the same reconstructed pair and generated hadrons for every mass hypothesis.
      auto fillMass = [&](auto suffix, double mass) {
        pairGnnRegistry.fill(HIST("double_b_pair/unfolding/hSparse_response_mBB") + suffix, match->gnn.pt, match->gnn.kt, mass, hadron.pt, hadron.kt, hadron.mass, match->weight);
      };
      fillPosition(HIST("_gnn-truth"));
      fillMass(HIST("_gnn-truth"), match->gnn.mass);
      if (dowithPidMcd) {
        fillMass(HIST("_gnn_pid-truth"), match->gnnPid.mass);
      }
      if (dowithNSigmaMcd) {
        fillMass(HIST("_nsigma_pid-truth"), match->nsigmaPid.mass);
      }
      if (match->prediction == 2) {
        fillPosition(HIST("_gnn-g-truth"));
        fillMass(HIST("_gnn-g-truth"), match->gnn.mass);
        if (dowithPidMcd) {
          fillMass(HIST("_gnn_pid-g-truth"), match->gnnPid.mass);
        }
        if (dowithNSigmaMcd) {
          fillMass(HIST("_nsigma_pid-g-truth"), match->nsigmaPid.mass);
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
      auto collisions = registry.add<TH1>("event_count/hCollCounter", ";collision counter", HistType::kTH1F, {counterAxis}, true);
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
        addRecoJetStages("event_count/h2_jetpT_evtsel", jetPtAxis);
      }
      if (doprocessDataSelSub) {
        addRecoJetStages("event_count/h2_jetpT_evtsel_sub", {productionConfig.jetPtSub, "#it{p}_{T, ch jet}^{sub} (GeV/#it{c})"});
      }
    }
    if (doprocessMCTruthSel) {
      auto collisions = registry.add<TH1>("event_count/hMcCollCounter", ";MC collision counter", HistType::kTH1F, {counterAxis}, true);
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
    if (aod::BJetUsesEwcs && (dowithSubMcp || doprocessMCRecoSub || doprocessMCTruthSub || doprocessMCTruthSelSub || doprocessDataSub || doprocessDataSelSub)) {
      LOGF(fatal, "EWCS jets are already corrected. Disable all rho-area subtraction processes.");
    }
    if ((dowithNSigmaData && !doprocessData) || (dowithNSigmaMcd && !doprocessMCReco)) {
      LOG(fatal) << "withNSigmaData requires processData and withNSigmaMcd requires processMCReco";
    }
    if (useNSigma() && (!std::isfinite(gnnConfig.nSigmaMax.value) || gnnConfig.nSigmaMax.value <= 0.f)) {
      LOG(fatal) << "gnnConfig.nSigmaMax must be finite and positive";
    }
    if ((dowithPidData && !doprocessData) || (dowithPidMcd && !doprocessMCReco)) {
      LOG(fatal) << "withPidData requires processData and withPidMcd requires processMCReco";
    }
    eventSelectionBits = jetderiveddatautilities::initialiseEventSelectionBits(eventSelection.eventSelections);
    trackSelectionBits = jetderiveddatautilities::initialiseTrackSelection(trackSelection.trackSelections);
    initProductionHistograms();
    initPairHistograms();
    initEventSelectionHistograms();
    if (doprocessMCReco) {
      initPerformanceHistograms();
      for (const std::string observable : {"MassCorrelation", "MassResidual", "RelativeMassResidual"}) {
        const auto name = "performance/hSparse_chain" + observable;
        if (dowithPidMcd) {
          registry.addClone(name, name + "_gnn_pid");
        }
        if (dowithNSigmaMcd) {
          registry.addClone(name, name + "_nsigma_pid");
        }
      }
    }

    const AxisSpec axisChainMass{240, 0., 12., "#it{m}_{B}^{partial} (GeV/#it{c}^{2})"};
    auto addMatchedMassHistograms = [&](std::string const& suffix, std::string const& hypothesis = "Pion") {
      registry.add("hadron/h_partialMass_track_meson" + suffix, (hypothesis + "-mass chains matched to truth beauty mesons").c_str(), HistType::kTH1F, {axisChainMass}, true);
      registry.add("hadron/h_partialMass_track_baryon" + suffix, (hypothesis + "-mass chains matched to truth beauty baryons").c_str(), HistType::kTH1F, {axisChainMass}, true);
    };
    if (doprocessMCTruth) {
      registry.add("hadron/h_partialMass_track", "Pion-mass partial reconstruction", HistType::kTH1F, {axisChainMass}, true);
      registry.add("hadron/h_partialMass_charged", "Track-matched-particle partial reconstruction", HistType::kTH1F, {axisChainMass}, true);
      addMatchedMassHistograms("_truth");
    }
    const bool enableRecoHistograms = doprocessMCReco || doprocessData;
    if (enableRecoHistograms || doprocessMCRecoSub || doprocessDataSub) {
      registry.add("event_count/h_vertexZ", "Vertex Z;#it{Z} (cm)", HistType::kTH1F, {{100, -20., 20.}}, true);
    }
    if (enableRecoHistograms) {
      registry.add("hadron/h_partialMass", "Pion-mass partial reconstruction in GNN-selected double-b candidates", HistType::kTH1F, {axisChainMass}, true);
    }
    if (doprocessMCReco) {
      addMatchedMassHistograms("_reco");
      if (dowithPidMcd) {
        addMatchedMassHistograms("_reco_gnn_pid", "PID");
      }
      if (dowithNSigmaMcd) {
        addMatchedMassHistograms("_reco_nsigma_pid", "TPC/TOF nSigma");
      }
    }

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
      if (usePid()) {
        registry.add("hadron/h_partialMass_gnn_pid", "PID-mass partial reconstruction in GNN-selected double-b candidates", HistType::kTH1F, {axisChainMass}, true);
      }
      if (useNSigma()) {
        registry.add("hadron/h_partialMass_nsigma_pid", "TPC/TOF nSigma-mass partial reconstruction in GNN-selected double-b candidates", HistType::kTH1F, {axisChainMass}, true);
      }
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
    // Evaluate sel8 directly. The intermediate TVX+NoTFB bin is only a QA counter.
    for (std::size_t i = 0; i < recoStageBits.size(); ++i) {
      if (!jetderiveddatautilities::selectCollision(collision, recoStageBits[i])) {
        continue;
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

  void fillMatchedPartialMassHistograms(auto const& decayChains, auto getMomentum, auto getHadronId, MCPJets::iterator const& jet, aod::JMcParticles const& particles, std::vector<analysis::bjet::TruthBeautyHadron> const& hadrons, auto suffix, double weight)
  {
    if (decayChains.empty() || hadrons.empty()) {
      return;
    }
    auto fill = [&](double mass, std::size_t index) {
      if (hadrons[index].isBaryon()) {
        registry.fill(HIST("hadron/h_partialMass_track_baryon") + suffix, mass, weight);
      } else {
        registry.fill(HIST("hadron/h_partialMass_track_meson") + suffix, mass, weight);
      }
    };
    std::vector<FourVector> momenta;
    for (auto const& [chainIndex, chain] : decayChains) {
      auto const& momentum = getMomentum(chain);
      if (!std::isfinite(momentum.M())) {
        continue;
      }
      if (jet.nOpenBFromConstituents()) {
        // The predicted cluster inherits its hadron only from the matched
        // truth cluster. Never assign an unmatched cluster to a nearby B.
        const auto index = jettaggingutilities::jetBeautyHadronIndex(jet.beautyHadronsIds(), getHadronId(chainIndex, chain), particles);
        if (index >= 0) {
          fill(momentum.M(), index);
        }
      } else {
        momenta.push_back(momentum);
      }
    }
    if (!momenta.empty()) {
      for (auto const& [chainIndex, hadronIndex] : analysis::bjet::matchDecayChainsToBeautyHadrons(momenta, hadrons, jet.r() / 100.)) {
        fill(momenta[chainIndex].M(), hadronIndex);
      }
    }
  }

  void fillPartialMassHistograms(analysis::bjet::PartialDecayChains const& decayChains, double weight)
  {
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
    if (pt1 <= 0. || pt2 <= 0. || !std::isfinite(pt1 + pt2) || separation <= 0. || !std::isfinite(separation)) {
      return;
    }
    const double separationSquared = separation * separation;
    const double asymmetry = std::abs(pt1 - pt2) / (pt1 + pt2);
    const double leadingBPt = std::max(pt1, pt2);
    for (auto const& track : jet.template tracks_as<Tracks>()) {
      if (usedTrackIds.contains(track.globalIndex()) || !isAcceptedJetTrack(track) || !std::isfinite(track.phi())) {
        continue;
      }
      const double ring = bbpair::colourRing(first, second, separationSquared, track);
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
        case BeautyPairOrigin::NoPair:
        case BeautyPairOrigin::Unknown:
        case BeautyPairOrigin::Other:
          fill(HIST("_other"));
          break;
      }
    });
  }

  void fillDoubleBColourRings(auto const& jet, std::vector<analysis::bjet::TruthBeautyHadron> const& hadrons, analysis::bjet::PartialDecayChains const& decayChains, std::unordered_set<int64_t> const& usedTrackIds, BeautyPairOrigin origin, double weight)
  {
    if (hadrons.size() != 2 || hadrons[0].particleId == hadrons[1].particleId) {
      return;
    }
    fillTruthColourRing(jet, hadrons[0].momentum, hadrons[1].momentum, usedTrackIds, HIST("_truth"), origin, weight);

    // The observables are symmetric under interchange of the two chains.
    if (decayChains.size() == 2) {
      const auto& first = decayChains.begin()->second;
      const auto& second = std::next(decayChains.begin())->second;
      fillTruthColourRing(jet, first.pionTrackMomentum, second.pionTrackMomentum, usedTrackIds, HIST("_track"), origin, weight);
      if (!first.matchedParticleIds.empty() && !second.matchedParticleIds.empty()) {
        fillTruthColourRing(jet, first.matchedParticleMomentum, second.matchedParticleMomentum, usedTrackIds, HIST("_charged"), origin, weight);
      }
    }
  }

  void fillPartialMass(auto const& decayChains, double weight, auto suffix)
  {
    for (auto const& [chainIndex, momentum] : decayChains) {
      const double mass = momentum.M();
      if (std::isfinite(mass)) {
        registry.fill(HIST("hadron/h_partialMass") + suffix, mass, weight);
      }
    }
  }

  void fillTruthQa(FilteredCollisionsMCD::iterator const& collision, FilteredMCDJets const& jets, aod::JMcParticles const& particles)
  {
    const double weight = eventSelection.useEventWeight ? collision.weight() : 1.;
    for (auto const& jet : jets) {
      if (jet.nOpenB() <= 0 || !isAcceptedRecoJetShape<TracksMCD>(jet)) {
        continue;
      }

      if (jet.nOpenB() >= 2) {
        productionRegistry.fill(HIST("beauty_pair/h2_mcdJetPt_origin"), jet.pt(), jet.leadingBPairOrigin(), weight);
      }
      const auto category = analysis::bjet::getBJetCategory(jet.nOpenB());
      const bool isDoubleB = category == analysis::bjet::BJetCategory::DoubleB;
      std::unordered_set<int64_t> usedTrackIds;
      const auto decayChains = analysis::bjet::reconstructDecayChains<TracksMCD, GnnTracks>(jet, collision.mcCollisionId(), [this](auto const& track) { return isAcceptedTrack(track); }, isDoubleB ? &usedTrackIds : nullptr);
      fillPartialMassHistograms(decayChains, weight);
      if (decayChains.empty() && !isDoubleB) {
        continue;
      }
      const auto match = passesMatchedMcpVertexSelection(collision) ? findMatchedMcpJet(collision, jet) : std::nullopt;
      if (match) {
        const auto hadrons = analysis::bjet::collectTruthBeautyHadrons(*match);
        fillMatchedPartialMassHistograms(decayChains, [](auto const& chain) -> auto const& { return chain.pionTrackMomentum; }, [](auto, auto const& chain) { return chain.beautyHadronId; }, *match, particles, hadrons, HIST("_truth"), weight);
        if (isDoubleB) {
          fillDoubleBColourRings(jet, hadrons, decayChains, usedTrackIds, static_cast<BeautyPairOrigin>(match->leadingBPairOrigin()), weight);
        }
      }
    }
  }

  // Count each truth jet once, including those without a reconstructed jet.
  // The denominator includes unresolved lineages, but excludes nOpenB > 2.
  void fillTruthPairOrigin(auto const& jet, double weight)
  {
    if (jet.nOpenB() < 2) {
      return;
    }
    const auto origin = static_cast<BeautyPairOrigin>(jet.leadingBPairOrigin());
    productionRegistry.fill(HIST("beauty_pair/h2_mcpJetPt_origin"), jet.pt(), jet.leadingBPairOrigin(), weight);
    if (jet.nOpenB() != 2) {
      return;
    }
    const bool correlated = origin == BeautyPairOrigin::Octet || origin == BeautyPairOrigin::Singlet;
    productionRegistry.fill(HIST("beauty_pair/h2_doubleBJetPt_origin"), jet.pt(), jet.leadingBPairOrigin(), weight);
    productionRegistry.fill(HIST("beauty_pair/h2_doubleBJetPt_origin_counts"), jet.pt(), jet.leadingBPairOrigin());
    productionRegistry.fill(HIST("beauty_pair/h_doubleBJetPt"), jet.pt(), weight);
    productionRegistry.fill(HIST("beauty_pair/p_correlatedFraction"), jet.pt(), correlated ? 1. : 0., weight);
    if (correlated) {
      const auto pair = bbpair::hadronPair(jet);
      productionRegistry.fill(HIST("beauty_pair/h_correlatedDoubleBJetPt"), jet.pt(), weight);
      productionRegistry.fill(HIST("beauty_pair/h2_correlatedJetPt_RBB"), jet.pt(), pair.separation, weight);
      productionRegistry.fill(HIST("beauty_pair/h2_correlatedJetPt_mBB"), jet.pt(), pair.mass, weight);
    }
  }

  template <bool FillPairQa>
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
          if constexpr (FillPairQa) {
            fillTruthPairOrigin(jet, weight);
          }
          productionRegistry.fill(HIST("unfolding/h2_prior") + suffix, productionMcpJetPt(jet, suffix), std::min(jet.nOpenB(), 3), weight);
        }
      }
    }
  }

  void processMCTruth(FilteredCollisionsMCD const& collisions, FilteredMCDJets const& jets, TracksMCD const&, GnnTracks const&, MCPJets const& mcpJets, aod::JMcParticles const& particles, McCollisions const&)
  {
    fillMcpPrior<true>(collisions, mcpJets, HIST(""));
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
    fillMcpPrior<false>(collisions, jets, HIST("_sub"));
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

  void fillMcdProduction(auto const& jet, std::optional<MCPJets::iterator> const& match, float jetPt, float matchedPt, double weight, auto suffix, bool fillInclusivePerformance)
  {
    const int prediction = jet.nOpenBML();
    const int nOpenB = std::min(jet.nOpenB(), 3);
    const bool validPrediction = isValidOpenBPrediction(prediction);
    if (validPrediction) {
      productionRegistry.fill(HIST("data/h2_measured") + suffix, jetPt, prediction, weight);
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
        auto const& histograms = std::string_view(&suffix.str[0]) == "_sub" ? performanceByJetPtSub : performanceByJetPt;
        histograms[bin - 1]->Fill(nOpenB, prediction, weight);
      }
      if (match) {
        productionRegistry.fill(HIST("unfolding/hSparse_response") + suffix, jetPt, prediction, matchedPt, nOpenB, weight);
      }
    }
  }

  template <bool MassOnly = false>
  void fillMatchedChainPerformance(FourVector const& reco, FourVector const& truth, double iou, double jetPt, BPairObservables const& pair, int prediction, double weight, auto suffix)
  {
    const bool partial = iou < 1.;
    auto fillCorrelation = [&](auto name, double truthValue, double recoValue) {
      if (std::isfinite(truthValue) && std::isfinite(recoValue)) {
        registry.fill(name + suffix, jetPt, pair.deltaR, pair.asymmetry, prediction, static_cast<int>(partial), truthValue, recoValue, weight);
      }
    };
    auto fillResidual = [&](auto name, double value) {
      if (std::isfinite(value)) {
        registry.fill(name + suffix, jetPt, pair.deltaR, pair.asymmetry, prediction, value, weight);
      }
    };

    const double recoMass = reco.M();
    const double truthMass = truth.M();
    fillCorrelation(HIST("performance/hSparse_chainMassCorrelation"), truthMass, recoMass);
    if constexpr (!MassOnly) {
      const double recoPt = reco.Pt();
      const double truthPt = truth.Pt();
      fillCorrelation(HIST("performance/hSparse_chainPtCorrelation"), truthPt, recoPt);
      if (recoPt > 0. && truthPt > 0.) {
        const double deltaR = jetutilities::deltaR(truth.Eta(), truth.Phi(), reco.Eta(), reco.Phi());
        if (std::isfinite(deltaR)) {
          registry.fill(HIST("performance/hSparse_chainDeltaR") + suffix, jetPt, pair.deltaR, pair.asymmetry, prediction, static_cast<int>(partial), deltaR, weight);
        }
      }
      if (partial && truthPt > 0.) {
        fillResidual(HIST("performance/hSparse_chainPtResidual"), (recoPt - truthPt) / truthPt);
      }
    }
    if (partial) {
      fillResidual(HIST("performance/hSparse_chainMassResidual"), recoMass - truthMass);
      if (truthMass > 0.) {
        fillResidual(HIST("performance/hSparse_chainRelativeMassResidual"), (recoMass - truthMass) / truthMass);
      }
    }
  }

  void fillClusteringPerformance(TaggedMCDJets::iterator const& jet, RecoClusters const& recoRows, TruthClusters const& truthClusters, double weight)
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
      const auto& cluster = reco.at(recoId);
      const auto& reference = truth.at(match.truthId).momentum;
      fillMatchedChainPerformance(cluster.momentum, reference, match.iou, jetPt, pair, prediction, weight, HIST(""));
      if (dowithPidMcd) {
        fillMatchedChainPerformance<true>(mcdPidClusters.at(cluster.row).full, reference, match.iou, jetPt, pair, prediction, weight, HIST("_gnn_pid"));
      }
      if (dowithNSigmaMcd) {
        fillMatchedChainPerformance<true>(mcdNSigmaClusters.at(cluster.row).full, reference, match.iou, jetPt, pair, prediction, weight, HIST("_nsigma_pid"));
      }
    }
  }

  struct CandidateChains {
    std::map<uint16_t, FourVector> pion, pid, nsigma;
    std::map<uint16_t, int32_t> hadronIds;
  };

  template <typename Clusters>
  CandidateChains fillRecoCandidates(auto const& jet, Clusters const& clusters, double weight, bbpair::PidClusters const* pid, bbpair::PidClusters const* nsigma)
  {
    CandidateChains chains;
    std::unordered_set<int64_t> usedTrackIds;
    for (auto const& cluster : clusters) {
      FourVector momentum;
      std::size_t nAccepted = 0;
      const auto members = cluster.tracksGnn();
      for (auto const& member : members) {
        const auto track = member.template track_as<RecoTracks>();
        if (isAcceptedTrack(track)) {
          momentum += analysis::bjet::pionTrackMomentum(track);
          usedTrackIds.insert(track.globalIndex());
          ++nAccepted;
        }
      }
      // Preserve the track sum for data QA. Only MC used the stored float momentum for complete clusters.
      const bool useStoredMomentum = std::is_same_v<Clusters, RecoClusters> && nAccepted == members.size();
      if (useStoredMomentum) {
        momentum.SetCoordinates(cluster.px(), cluster.py(), cluster.pz(), cluster.e());
      }
      if (nAccepted > 0) {
        chains.pion.emplace(cluster.clusterId(), momentum);
        if constexpr (std::is_same_v<Clusters, RecoClusters>) {
          if (jet.nOpenBFromConstituents()) {
            chains.hadronIds.emplace(cluster.clusterId(), cluster.chainBeautyHadronId());
          }
        }
        if (pid) {
          const auto& sums = pid->at(cluster.globalIndex());
          chains.pid.emplace(cluster.clusterId(), useStoredMomentum ? sums.full : sums.accepted);
        }
        if (nsigma) {
          const auto& sums = nsigma->at(cluster.globalIndex());
          chains.nsigma.emplace(cluster.clusterId(), useStoredMomentum ? sums.full : sums.accepted);
        }
      }
    }
    if (chains.pion.size() == 2) {
      const auto& first = chains.pion.begin()->second;
      const auto& second = std::next(chains.pion.begin())->second;
      fillJetColourRing<RecoTracks>(jet, first, second, usedTrackIds, [&](double ring, double separation, double asymmetry, double leadingBPt) {
        fillColourRingHistograms(HIST(""), ring, jet.pt(), separation, asymmetry, leadingBPt, weight);
      });
    }
    fillPartialMass(chains.pion, weight, HIST(""));
    if (pid) {
      fillPartialMass(chains.pid, weight, HIST("_gnn_pid"));
    }
    if (nsigma) {
      fillPartialMass(chains.nsigma, weight, HIST("_nsigma_pid"));
    }
    return chains;
  }

  bool isPairCollision(auto const& collision) const
  {
    static const std::vector<int> sel8{jetderiveddatautilities::JCollisionSel::sel8};
    return std::abs(collision.posZ()) < eventSelection.vertexZCut.value && jetderiveddatautilities::selectCollision(collision, sel8);
  }

  using PairMatches = std::unordered_map<int64_t, MatchedRecoPair>;

  void analyzeRecoPair(TaggedMCDJets::iterator const& jet, RecoClusters const& rows, TruthClusters const& truthClusters, std::optional<MCPJets::iterator> const& match, double weight, PairMatches& matches)
  {
    const int count = rows.size();
    if (count < 2 && (!match || match->nOpenB() != 2)) {
      return;
    }
    const auto gnn = bbpair::clusterPair(jet, rows, false);
    const auto pid = dowithPidMcd ? bbpair::clusterPair(jet, rows, false, &mcdPidClusters) : bbpair::Values{};
    const auto nsigma = dowithNSigmaMcd ? bbpair::clusterPair(jet, rows, false, &mcdNSigmaClusters) : bbpair::Values{};
    if (count >= 2) {
      const auto chain = bbpair::clusterPair(jet, truthClusters.sliceBy(truthClustersPerJet, jet.globalIndex()), true);
      fillRecoPairs(count, jet.nOpenBML(), jet.nOpenB(), gnn, dowithPidMcd ? &pid : nullptr, dowithNSigmaMcd ? &nsigma : nullptr, weight, &chain);
    }
    if (match && match->nOpenB() == 2) {
      const double distance = jetutilities::deltaR(jet, *match);
      const auto it = matches.find(match->globalIndex());
      if (it == matches.end() || distance < it->second.distance || (distance == it->second.distance && jet.globalIndex() < it->second.jetId)) {
        matches.insert_or_assign(match->globalIndex(), MatchedRecoPair{.jetId = jet.globalIndex(),
                                                                       .distance = distance,
                                                                       .count = count,
                                                                       .prediction = jet.nOpenBML(),
                                                                       .nOpenB = jet.nOpenB(),
                                                                       .gnn = gnn,
                                                                       .gnnPid = pid,
                                                                       .nsigmaPid = nsigma,
                                                                       .weight = weight});
      }
    }
  }

  void analyzeRecoCollision(CollisionsMCD::iterator const& collision, TaggedMCDJets const& jets, RecoClusters const& clusters, TruthClusters const& truthClusters, aod::JMcParticles const& particles, bool pairCollision, PairMatches& matches)
  {
    const bool acceptedCollision = isSelectedMcdCollision(collision);
    const double weight = eventSelection.useEventWeight ? collision.weight() : 1.;
    if (acceptedCollision) {
      registry.fill(HIST("event_count/h_vertexZ"), collision.posZ(), weight);
    }
    for (auto const& jet : jets) {
      // Include jets with no truth label or no cluster rows, including jets rejected by GNN selection.
      const auto recoRows = clusters.sliceBy(clustersPerJet, jet.globalIndex());
      registry.fill(HIST("performance/h2_nOpenB_nChainClusters"), std::clamp(jet.nOpenB(), -1, 3), std::min<int64_t>(recoRows.size(), 32), weight);
      if ((!acceptedCollision && !pairCollision) || !isAcceptedJetKinematics(jet) || !isAcceptedRecoJetShape<RecoTracks>(jet)) {
        continue;
      }
      const auto match = findMatchedMcpJet(collision, jet);
      if (pairCollision) {
        analyzeRecoPair(jet, recoRows, truthClusters, match, weight, matches);
      }
      if (!acceptedCollision) {
        continue;
      }
      // Negative multiplicity denotes a missing truth label. Score flow bins count untagged jets in the threshold scan.
      if (jet.nOpenB() >= 0 && std::isfinite(jet.scoreML())) {
        const int category = jet.nOpenB() > 0 ? 1 + std::min(jet.nOpenB(), 3) : static_cast<int>(jet.origin() == JetTaggingSpecies::charm);
        dbByFlavour[category]->Fill(jet.pt(), jet.scoreML(), weight);
      }
      const bool validPrediction = isValidOpenBPrediction(jet.nOpenBML());
      if (validPrediction && jet.tracksGnnIds().size() >= 2) {
        fillClusteringPerformance(jet, recoRows, truthClusters, weight);
      }
      const bool fillCandidateQa = isDoubleBTagged(jet);
      fillMcdProduction(jet, match, jet.pt(), match ? match->pt() : 0.f, weight, HIST(""), true);
      if (!fillCandidateQa) {
        continue;
      }
      const auto [decayChains, pidChains, nsigmaChains, hadronIds] = fillRecoCandidates(jet, recoRows, weight, dowithPidMcd ? &mcdPidClusters : nullptr, dowithNSigmaMcd ? &mcdNSigmaClusters : nullptr);
      if (match && !decayChains.empty() && passesMatchedMcpVertexSelection(collision)) {
        const auto hadrons = analysis::bjet::collectTruthBeautyHadrons(*match);
        auto momentum = [](auto const& chain) -> auto const& { return chain; };
        auto hadronId = [&](auto id, auto const&) { return hadronIds.at(id); };
        fillMatchedPartialMassHistograms(decayChains, momentum, hadronId, *match, particles, hadrons, HIST("_reco"), weight);
        if (dowithPidMcd) {
          fillMatchedPartialMassHistograms(pidChains, momentum, hadronId, *match, particles, hadrons, HIST("_reco_gnn_pid"), weight);
        }
        if (dowithNSigmaMcd) {
          fillMatchedPartialMassHistograms(nsigmaChains, momentum, hadronId, *match, particles, hadrons, HIST("_reco_nsigma_pid"), weight);
        }
      }
    }
  }

  void processMCReco(CollisionsMCD const& collisions, TaggedMCDJets const& jets, RecoTracks const&, RecoGnnTracks const&, RecoClusters const& clusters, TruthClusters const& truthClusters, MCPJets const& mcpJets, aod::JMcParticles const& particles, McCollisions const& mcCollisions)
  {
    std::unordered_set<int64_t> selectedMcCollisions;
    PairMatches matches;
    for (auto const& collision : collisions) {
      const bool pairCollision = isPairCollision(collision) && passesOutlierRejection(collision) && isEvaluationRecoCollision(collision);
      if (pairCollision && collision.has_mcCollision()) {
        selectedMcCollisions.insert(collision.mcCollisionId());
      }
      analyzeRecoCollision(collision, jets.sliceBy(recoJetsPerCollision, collision.globalIndex()), clusters, truthClusters, particles, pairCollision, matches);
    }
    // A generated collision may have several selected reconstructed collisions.
    // Count each particle jet once, including jets with no accepted detector match.
    for (const auto id : selectedMcCollisions) {
      const auto collision = mcCollisions.rawIteratorAt(id - mcCollisions.offset());
      const double weight = eventSelection.useEventWeight ? collision.weight() : 1.;
      for (auto const& jet : mcpJets.sliceBy(jetsPerMcCollision, id)) {
        if (jet.nOpenB() == 2 && isAcceptedJetKinematics(jet)) {
          const auto it = matches.find(jet.globalIndex());
          fillTruthPair(jet, it == matches.end() ? nullptr : &it->second, weight);
        }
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
    if (!doprocessMCReco) {
      registry.fill(HIST("event_count/h_vertexZ"), collision.posZ(), weight);
    }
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
          registry.fill(HIST("event_count/hCollCounter"), i + 1, weight);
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
    fillRecoEventSelection(getRecoEventStages(collision), jets, weight, true, HIST("event_count/h2_jetpT_evtsel"), [](auto const& jet) { return jet.pt(); });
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
        if (!stages[1] || recoCollision.isOutlier()) {
          continue;
        }
        const auto recoStages = getRecoEventStages(recoCollision);
        for (std::size_t i = 2; i < stages.size(); ++i) {
          stages[i] |= recoStages[i];
        }
      }
      // Include unreconstructed INEL collisions and count split collisions only once per stage.
      const double weight = eventSelection.useEventWeight ? mcCollision.weight() : 1.;
      fillMcpJetEventSelection(jetsInCollision, stages, weight, suffix);
      if (fillCounter) {
        for (std::size_t i = 0; i < stages.size(); ++i) {
          if (stages[i]) {
            registry.fill(HIST("event_count/hMcCollCounter"), i + 1, weight);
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
      fillRecoEventSelection(getRecoEventStages(collision), jets, 1., true, HIST("event_count/h2_jetpT_evtsel"), [](auto const& jet) { return jet.pt(); });
    }
  }
  PROCESS_SWITCH(DoubleBJetGnn, processDataSel, "Count data collisions and jets at each event-selection stage", false);

  void processDataSelSub(CollisionsDataSub::iterator const& collision, DataSelectionJets const& jets, RecoTracks const&)
  {
    const bool fillCounter = !doprocessDataSel && !doprocessMCRecoSel;
    fillRecoEventSelection(getRecoEventStages(collision), jets, 1., fillCounter, HIST("event_count/h2_jetpT_evtsel_sub"), [&](auto const& jet) { return subtractedRecoJetPt(jet, collision); });
  }
  PROCESS_SWITCH(DoubleBJetGnn, processDataSelSub, "Count data jets by UE-subtracted pT at each event-selection stage", false);

  void processDataSub(soa::Filtered<CollisionsDataSub>::iterator const& collision, FilteredDataJets const& jets, RecoTracks const&)
  {
    if (doprocessMCRecoSub || !passesRecoEventSelection(collision)) {
      return;
    }
    if (!doprocessData && !doprocessMCReco) {
      registry.fill(HIST("event_count/h_vertexZ"), collision.posZ());
    }
    for (auto const& jet : jets) {
      if (isValidOpenBPrediction(jet.nOpenBML()) && isAcceptedRecoJetShape<RecoTracks>(jet)) {
        productionRegistry.fill(HIST("data/h2_measured_sub"), subtractedRecoJetPt(jet, collision), jet.nOpenBML(), 1.);
      }
    }
  }
  PROCESS_SWITCH(DoubleBJetGnn, processDataSub, "Fill the UE-subtracted data jet spectrum", false);

  void processData(FilteredCollisionsData::iterator const& collision, FilteredDataJets const& jets, RecoTracks const&, DataGnnTracks const&, DataClusters const& clusters)
  {
    const bool pairCollision = !doprocessMCReco && isPairCollision(collision);
    const bool acceptedCollision = passesRecoEventSelection(collision);
    if (acceptedCollision && !doprocessMCReco && !doprocessMCRecoSub) {
      registry.fill(HIST("event_count/h_vertexZ"), collision.posZ());
    }
    if (!pairCollision && !acceptedCollision) {
      return;
    }

    for (auto const& jet : jets) {
      if (!isAcceptedRecoJetShape<RecoTracks>(jet)) {
        continue;
      }
      const auto rows = clusters.sliceBy(dataClustersPerJet, jet.globalIndex());
      if (pairCollision && rows.size() >= 2) {
        const auto pid = dowithPidData ? bbpair::clusterPair(jet, rows, false, &dataPidClusters) : bbpair::Values{};
        const auto nsigma = dowithNSigmaData ? bbpair::clusterPair(jet, rows, false, &dataNSigmaClusters) : bbpair::Values{};
        fillRecoPairs(rows.size(), jet.nOpenBML(), -1, bbpair::clusterPair(jet, rows, false), dowithPidData ? &pid : nullptr, dowithNSigmaData ? &nsigma : nullptr, 1.);
      }
      if (!acceptedCollision) {
        continue;
      }
      if (!doprocessMCReco && isValidOpenBPrediction(jet.nOpenBML())) {
        productionRegistry.fill(HIST("data/h2_measured"), jet.pt(), jet.nOpenBML(), 1.);
      }
      if (!isDoubleBTagged(jet)) {
        continue;
      }
      fillRecoCandidates(jet, rows, 1., dowithPidData ? &dataPidClusters : nullptr, dowithNSigmaData ? &dataNSigmaClusters : nullptr);
    }
  }
  PROCESS_SWITCH(DoubleBJetGnn, processData, "Analyze GNN-selected data double-b candidates using predicted decay chains", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& context)
{
  return WorkflowSpec{adaptAnalysisTask<DoubleBJetGnn>(context, TaskName{"double-b-jet-gnn"})};
}
