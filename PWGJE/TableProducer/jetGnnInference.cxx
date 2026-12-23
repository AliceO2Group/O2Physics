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

/// \file jetGnnInference.cxx
/// \brief Task to produce tables for GNN inference
///
/// \author Changhwan Choi <changhwan.choi@cern.ch>

#include "PWGJE/Core/BJetPartialReco.h"
#include "PWGJE/Core/JetDerivedDataUtilities.h"
#include "PWGJE/Core/JetTaggingUtilities.h"
#include "PWGJE/Core/MlResponseHfTagging.h"
#include "PWGJE/DataModel/Jet.h"
#include "PWGJE/DataModel/JetReducedData.h"
#include "PWGJE/DataModel/JetTagging.h"

#include "Common/DataModel/PIDResponseTOF.h"
#include "Tools/ML/model.h"

#include <CCDB/CCDBTimeStampUtils.h>
#include <CCDB/CcdbApi.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <TH1.h>
#include <TH2.h>

#include <onnxruntime_cxx_api.h>
#include <rapidjson/document.h>
#include <rapidjson/rapidjson.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <filesystem>
#include <fstream>
#include <ios>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <type_traits>
#include <unordered_map>
#include <vector>

#include <stdlib.h> // NOLINT(modernize-deprecated-headers): POSIX mkdtemp is declared here.

using namespace o2;
using namespace o2::framework;

namespace jet_gnn_inference
{
// Optional outputs for track-origin and future vertex prediction tables.
template <typename T>
struct OptionalProduces : Produces<T> {
};
template <>
struct OptionalProduces<void> {
};

using o2::analysis::decaychain::BundleManifest;

using o2::analysis::decaychain::PidClasses;
static_assert(PidClasses.size() == aod::jetgnnscore::MissingTrackPidLogits.size());

struct GnnManifest : private BundleManifest {
  static constexpr auto file = "gnn_manifest.json";
  static constexpr auto packedLayout = "symmetric_upper_triangle_row_major_including_diagonal";
  static constexpr auto directedLayout = "directed_input_order_including_diagonal";

  struct Slots {
    int flavour = -1;
    int edge = -1;
    int track = -1;
    int openB = -1;
    int pid = -1;
  };

  GnnManifest() = default;
  GnnManifest(std::filesystem::path const& path, bool fullInference)
  {
    const auto doc = read(path);
    if (!field(doc, "schema_version").IsInt() || field(doc, "schema_version").GetInt() != 1) {
      throw std::runtime_error("Unsupported GNN manifest schema_version");
    }
    const auto& model = field(doc, "model");
    modelFile = fileName(field(model, "file"));
    if (model.HasMember("sha256")) {
      modelSha256 = string(field(model, "sha256"));
    }
    if (doc.HasMember("deep_sets_manifest_file")) {
      deepSetsFile = fileName(field(doc, "deep_sets_manifest_file"));
    }
    if (doc.HasMember("deep_sets_manifest_sha256")) {
      deepSetsSha256 = string(field(doc, "deep_sets_manifest_sha256"));
    }
    features = readTransform(doc);
    checkGnnInputs(doc, features.nodeWidth());
    if (features.hasPid()) {
      const auto& limits = field(doc, "pid_limits");
      tpcMax = number(field(limits, "pid_tpc_max"));
      betaMax = number(field(limits, "pid_beta_max"));
      if (!std::isfinite(tpcMax) || !std::isfinite(betaMax) || tpcMax <= 0.f || betaMax <= 0.f) {
        throw std::runtime_error("Expected positive finite PID measurement limits");
      }
    }

    const auto& outputs = field(doc, "gnn_outputs");
    flavourName = headName(outputs, "flavour_logits");
    if (outputs.HasMember("track_pid_logits")) {
      pidName = headName(outputs, "track_pid_logits");
      const auto& names = field(doc, "track_pid_classes");
      if (!names.IsArray() || names.Size() != PidClasses.size()) {
        throw std::runtime_error("Expected seven track_pid_classes");
      }
      std::array<bool, PidClasses.size()> seen{};
      for (rapidjson::SizeType i = 0; i < names.Size(); ++i) {
        const auto label = string(names[i]);
        const auto index = std::ranges::find(PidClasses, label) - PidClasses.begin();
        if (index == std::ssize(PidClasses) || seen[index]) {
          throw std::runtime_error("Unknown or duplicate track_pid_classes entry: " + label);
        }
        seen[index] = true;
        pidClasses[i] = static_cast<int8_t>(index);
      }
    }
    if (outputs.HasMember("track_origin_logits")) {
      trackName = headName(outputs, "track_origin_logits");
      const auto& names = field(doc, "origin_names");
      if (names.IsArray() && names.Size() == 6) {
        checkStrings(names, {"p_trk_bkg", "p_trk_pri", "p_trk_sec", "p_trk_c", "p_trk_bc", "p_trk_b"}, "origin_names");
        nTrackOrigins = 6;
      } else {
        checkStrings(names, {"p_trk_bkg", "p_trk_c", "p_trk_b", "p_trk_pri", "p_trk_sec"}, "origin_names");
      }
    }
    if (outputs.HasMember("open_b_logits")) {
      openBName = headName(outputs, "open_b_logits");
      checkStrings(field(doc, "open_b_classes"), {"0", "1", "2", ">=3"}, "open_b_classes");
    }
    if (fullInference || doc.HasMember("gnn_edge_layout")) {
      const auto layout = string(field(doc, "gnn_edge_layout"));
      if (layout != packedLayout && layout != directedLayout) {
        throw std::runtime_error("Unsupported GNN edge layout " + layout);
      }
      packed = layout == packedLayout;
    }
    if (fullInference) {
      edgeName = headName(outputs, "edge_logits");
      if (trackName.empty() || (packed && (nTrackOrigins != 6 || openBName.empty()))) {
        throw std::runtime_error("GNN full inference requires a track-origin head. Packed inference requires six origins and the nOpenB head.");
      }
    }

    const auto& selection = field(doc, "jet_selection");
    const auto& minimum = field(selection, "min_ntracks");
    const auto& maximum = field(selection, "max_ntracks");
    constexpr unsigned int maxNodeCount = std::numeric_limits<uint8_t>::max() + 1U;
    if (!minimum.IsUint() || !maximum.IsUint() || minimum.GetUint() < 1 ||
        maximum.GetUint() > maxNodeCount || minimum.GetUint() > maximum.GetUint()) {
      throw std::runtime_error("Expected 1 <= min_ntracks <= max_ntracks <= 256");
    }
    minTracks = minimum.GetUint();
    maxTracks = maximum.GetUint();
    trackPtMin = optionalNumber(selection, "track_pt_min", trackPtMin);
    trackDcaXYMax = optionalNumber(selection, "track_dca_xy_max", trackDcaXYMax);
    trackDcaZMax = optionalNumber(selection, "track_dca_z_max", trackDcaZMax);
    if (!std::isfinite(trackPtMin) || !std::isfinite(trackDcaXYMax) || !std::isfinite(trackDcaZMax) ||
        trackPtMin < 0.f || trackDcaXYMax < 0.f || trackDcaZMax < 0.f) {
      throw std::runtime_error("Expected finite nonnegative GNN input-track cuts");
    }
    if (doc.HasMember("inference")) {
      const auto& inference = field(doc, "inference");
      fC = optionalNumber(inference, "f_c", fC);
      trackFC = optionalNumber(inference, "track_f_c", trackFC);
      edgeThreshold = optionalNumber(inference, "edge_logit_threshold", edgeThreshold);
      singletonThreshold = optionalNumber(inference, "singleton_logit_threshold", singletonThreshold);
      if (fC < 0. || fC > 1. || trackFC < 0. || trackFC > 1. || !std::isfinite(edgeThreshold)) {
        throw std::runtime_error("Invalid GNN discriminant fractions or edge threshold");
      }
    }
  }

  [[nodiscard]] Slots validateModel(Ort::Session const& session, bool fullInference) const
  {
    if (session.GetInputCount() != 2) {
      throw std::runtime_error("Expected two inputs in the GNN graph");
    }
    checkTensor(session, 0, true, {.name = "edges", .type = Int64, .shape = {2, -1}});
    checkTensor(session, 1, true, {.name = "node_features", .type = Float, .shape = {-1, features.nodeWidth()}});

    Slots slots;
    Ort::AllocatorWithDefaultOptions allocator;
    for (std::size_t i = 0; i < session.GetOutputCount(); ++i) {
      const auto name = session.GetOutputNameAllocated(i, allocator);
      const std::string_view output(name.get());
      const auto info = session.GetOutputTypeInfo(i);
      const auto type = info.GetTensorTypeAndShapeInfo();
      if (type.GetElementType() != Float) {
        throw std::runtime_error("Expected float32 GNN output " + std::string(output));
      }
      if (output == flavourName) {
        slots.flavour = i;
      }
      if (output == edgeName) {
        slots.edge = i;
      }
      if (output == trackName) {
        slots.track = i;
      }
      if (output == pidName) {
        slots.pid = i;
      }
      if (output == openBName) {
        slots.openB = i;
      }
    }
    if (slots.flavour < 0 || (!pidName.empty() && slots.pid < 0) || (fullInference && (slots.edge < 0 || slots.track < 0 || (!openBName.empty() && slots.openB < 0)))) {
      throw std::runtime_error("GNN graph is missing an output named in gnn_outputs");
    }
    if (slots.pid >= 0) {
      if (slots.pid == slots.flavour || slots.pid == slots.edge || slots.pid == slots.track || slots.pid == slots.openB) {
        throw std::runtime_error("The PID head must name a distinct ONNX output");
      }
      checkTensor(session, slots.pid, false, {.name = pidName, .type = Float, .shape = {-1, static_cast<int64_t>(PidClasses.size())}});
    }
    if (fullInference) {
      std::array indices{slots.flavour, slots.edge, slots.track, slots.openB};
      std::ranges::sort(indices);
      if (std::ranges::adjacent_find(indices) != indices.end()) {
        throw std::runtime_error("Each GNN head must name a distinct ONNX output");
      }
      if (packed) {
        checkTensor(session, slots.edge, false, {.name = edgeName, .type = Float, .shape = {-1}});
        checkTensor(session, slots.track, false, {.name = trackName, .type = Float, .shape = {-1, 6}});
        checkTensor(session, slots.openB, false, {.name = openBName, .type = Float, .shape = {4}});
        checkTensor(session, slots.flavour, false, {.name = flavourName, .type = Float, .shape = {3}});
      }
    }
    return slots;
  }

  Transform features;
  std::string modelFile, modelSha256, deepSetsSha256;
  std::string deepSetsFile = "manifest.json";
  std::string flavourName, edgeName, trackName, openBName, pidName;
  std::array<int8_t, PidClasses.size()> pidClasses{};
  float tpcMax = 0.f;
  float betaMax = 0.f;
  std::size_t minTracks = 2;
  int maxTracks = 100;
  int nTrackOrigins = 5;
  double fC = 0.018;
  double trackFC = 0.018;
  double edgeThreshold = 0.;
  double singletonThreshold = 0.;
  float trackPtMin = 0.15f;
  float trackDcaXYMax = 1.f;
  float trackDcaZMax = 2.f;
  bool packed = false;

 private:
  static std::string headName(Json const& outputs, char const* key)
  {
    auto name = string(field(outputs, key));
    if (name.empty()) {
      throw std::runtime_error(std::string("Empty ONNX output name for ") + key);
    }
    return name;
  }

  static double optionalNumber(Json const& object, char const* key, double fallback)
  {
    if (!object.IsObject()) {
      throw std::runtime_error("Expected an object for GNN manifest settings");
    }
    return object.HasMember(key) ? number(field(object, key)) : fallback;
  }
};

struct CcdbVersion {
  int64_t created = 0;
  std::string etag;
};

using CcdbVersions = std::map<std::string, CcdbVersion>;

// A shared CCDB key can hold several filenames, each with its own versions.
CcdbVersions listBundleFiles(o2::ccdb::CcdbApi const& api, std::filesystem::path const& key, int64_t timestamp)
{
  CcdbVersions versions;
  if (api.isSnapshotMode()) {
    return versions;
  }
  const auto listing = api.list((key / std::to_string(timestamp)).generic_string(), false, "application/json");
  rapidjson::Document doc;
  doc.Parse(listing.c_str());
  if (!doc.IsObject()) {
    return versions; // File-per-key repositories can also be served without a listing.
  }
  const auto objects = doc.FindMember("objects");
  if (objects == doc.MemberEnd() || !objects->value.IsArray()) {
    return versions;
  }
  for (const auto& entry : objects->value.GetArray()) {
    const auto name = BundleManifest::string(BundleManifest::field(entry, "fileName"));
    const auto& created = BundleManifest::field(entry, "createTime");
    if (!created.IsInt64()) {
      throw std::runtime_error("Invalid CCDB creation time for " + name);
    }
    const auto it = versions.find(name);
    if (it == versions.end() || it->second.created < created.GetInt64()) {
      versions.insert_or_assign(name, CcdbVersion{.created = created.GetInt64(), .etag = BundleManifest::string(BundleManifest::field(entry, "ETag"))});
    }
  }
  return versions;
}

struct DownloadDirectory {
  std::filesystem::path path;

  void create()
  {
    auto pattern = (std::filesystem::temp_directory_path() / "o2-jet-gnn-XXXXXX").string();
    const auto* directory = ::mkdtemp(pattern.data());
    if (!directory) {
      throw std::runtime_error("Cannot create temporary directory for the CCDB GNN bundle");
    }
    path = directory;
  }

  ~DownloadDirectory()
  {
    if (!path.empty()) {
      std::error_code error;
      std::filesystem::remove_all(path, error);
    }
  }
};
} // namespace jet_gnn_inference

template <bool isMCD, typename JetTable, typename JetTaggingTable, typename JetDoubleBTaggingTable, typename JetGnnTrackIdsTable, typename JetGnnTracksTable, typename JetGnnInfTrackTable = void, typename JetGnnInfVertexTable = void>
struct JetGnnInferenceTask {
  static constexpr int nFlavourClasses = aod::jetgnnscore::MissingFlavourLogits.size();
  static constexpr float invalidGnnScore = -999.f;
  static constexpr float invalidDoubleBScore = -1.f;
  static constexpr std::size_t nOpenBClasses = aod::jetgnnscore::MissingOpenBLogits.size();

  Produces<JetTaggingTable> taggingTable;
  Produces<JetDoubleBTaggingTable> doubleBTaggingTable;
  Produces<std::conditional_t<isMCD, aod::ChargedMCDetectorLevelJetOpenBTags, aod::ChargedJetOpenBTags>> openBTaggingTable;
  Produces<std::conditional_t<isMCD, aod::ChargedMCDetectorLevelJetFlavourLogits, aod::ChargedJetFlavourLogits>> flavourLogitTable;
  Produces<std::conditional_t<isMCD, aod::ChargedMCDetectorLevelJetOpenBLogits, aod::ChargedJetOpenBLogits>> openBLogitTable;
  Produces<std::conditional_t<isMCD, aod::ChargedMCDetectorLevelJetTrackOriginLogits, aod::ChargedJetTrackOriginLogits>> trackLogitTable;
  Produces<std::conditional_t<isMCD, aod::ChargedMCDetectorLevelJetGnnTrackPidTags, aod::ChargedJetGnnTrackPidTags>> pidTable;
  Produces<std::conditional_t<isMCD, aod::ChargedMCDetectorLevelJetTrackPidLogits, aod::ChargedJetTrackPidLogits>> pidLogitTable;
  jet_gnn_inference::OptionalProduces<JetGnnInfTrackTable> gnnTrackTable;
  jet_gnn_inference::OptionalProduces<JetGnnInfVertexTable> gnnVertexTable;
  Produces<std::conditional_t<isMCD, aod::ChargedMCDetectorLevelJetDecayChainClusters, aod::ChargedJetDecayChainClusters>> recoClusters;
  jet_gnn_inference::OptionalProduces<std::conditional_t<isMCD, aod::ChargedMCDetectorLevelJetTruthDecayClusters, void>> truthClusters;

  Configurable<float> vertexZCut{"vertexZCut", 10.0f, "Accepted z-vertex range"};
  Configurable<std::string> eventSelections{"eventSelections", "sel8", "choose event selection"};
  std::vector<int> eventSelectionBits;

  // Match the jetFilter and isAcceptedJet criteria in bjetTaggingGnn.cxx.
  Configurable<float> jetPtMin{"jetPtMin", 0.0, "minimum jet pT"};
  Configurable<float> jetPtMax{"jetPtMax", 300.0, "maximum jet pT"};
  Configurable<float> jetEtaMin{"jetEtaMin", -0.9, "minimum jet pseudorapidity"};
  Configurable<float> jetEtaMax{"jetEtaMax", 0.9, "maximum jet pseudorapidity"};
  Configurable<float> leadingConstituentPtMin{"leadingConstituentPtMin", -99.0, "minimum pT selection on jet constituent"};
  Configurable<float> leadingConstituentPtMax{"leadingConstituentPtMax", 9999.0, "maximum pT selection on jet constituent"};
  Configurable<float> jetAreaFractionMin{"jetAreaFractionMin", -99.0, "used to make a cut on the jet areas"};
  Configurable<std::string> gnnBundleDir{"gnnBundleDir", "", "Local GNN bundle directory, shared CCDB object path, or CCDB prefix with one key per file"};
  Configurable<bool> loadModelsFromCCDB{"loadModelsFromCCDB", false, "Retrieve the GNN bundle's files from CCDB"};
  Configurable<std::string> clusteringAlgorithm{"clusteringAlgorithm", "auto", "Full inference clustering: auto (DeepSets for packed edges, connected components for directed edges), deepsets or complete (packed edges)"};
  Configurable<std::string> deepSetsMassMode{"deepSetsMassMode", "auto", "DeepSets candidate masses: auto follows the bundle, pid uses predicted PID, pion uses charged pions"};
  Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "URL of the CCDB repository"};
  Configurable<int64_t> timestampCCDB{"timestampCCDB", -1, "CCDB timestamp used for all files in the GNN bundle"};
  Configurable<float> dbMin{"dbMin", -15., "minimum GNN Db for QA"};
  Configurable<float> dbMax{"dbMax", 15., "maximum GNN Db for QA"};
  Configurable<bool> useRawLogits{"useRawLogits", false, "Write raw jet heads and full-inference origin and optional PID logits"};
  Configurable<bool> useBeautyDecayChains{"useBeautyDecayChains", false, "Interpret MC track truth labels using the six decay-chain categories"};
  Configurable<double> minMatchIoU{"minMatchIoU", 0.5, "Minimum shared-track IoU for one-to-one MC decay-chain cluster matching"};

  using OriginalTracksWithPid = soa::Join<aod::Tracks, aod::TracksExtra, aod::pidEvTimeFlags, aod::pidTOFbeta>;
  using JetTracksExt = soa::Join<aod::BJetInputTracks, aod::JTrackExtras, aod::JTrackPIs>;
  using AnalysisJets = std::conditional_t<isMCD, soa::Join<JetTable, aod::ChargedMCDetectorLevelJetFlavourDef>, JetTable>;
  using Collisions = std::conditional_t<isMCD, soa::Join<aod::JetCollisions, aod::JMcCollisionLbs, aod::BJetCollisionOutliers>, aod::JetCollisions>;
  using McCollisions = soa::Join<aod::JetMcCollisions, aod::BJetMcCollisionOutliers>;
  // Data reuses the already subscribed JCollisions table; only MCD requires
  // a separate context to dereference the matched MC collision's outlier flag.
  using CollisionContext = std::conditional_t<isMCD, McCollisions, aod::JCollisions>;

  o2::analysis::GNNBjetAllocator tensorAlloc;
  std::unique_ptr<o2::analysis::decaychain::DeepSets> deepSets;
  jet_gnn_inference::GnnManifest gnnManifest;
  jet_gnn_inference::GnnManifest::Slots gnnSlots;
  o2::ml::OnnxModel gnnModel;

  template <typename Collision>
  bool isAcceptedCollision(Collision const& collision)
  {
    if (!(std::abs(collision.posZ()) < vertexZCut) ||
        !jetderiveddatautilities::selectCollision(collision, eventSelectionBits)) {
      return false;
    }
    if constexpr (isMCD) {
      if (collision.isOutlier() ||
          (collision.has_mcCollision() && collision.template mcCollision_as<McCollisions>().isOutlier())) {
        return false;
      }
    }
    return true;
  }

  template <typename Tracks, typename Jet>
  bool isAcceptedJet(Jet const& jet)
  {
    // Apply the analysis jetFilter as a predicate rather than dropping rows
    // with soa::Filtered: taggingTable must remain joinable to every input jet.
    if (!(jet.pt() >= jetPtMin && jet.pt() < jetPtMax &&
          jet.eta() < jetEtaMax - jet.r() / 100.f &&
          jet.eta() > jetEtaMin + jet.r() / 100.f)) {
      return false;
    }

    return jettaggingutilities::jetAcceptanceWithAreaAndLeadingConstituentPt<Tracks>(jet, jetAreaFractionMin.value, leadingConstituentPtMin.value, leadingConstituentPtMax.value);
  }

  template <typename Jet>
  void fillHistograms(Jet const& jet, float db, std::vector<float> const* trackScores = nullptr)
  {
    float dbRange = 2.5f; // overflow
    if (db < dbMin) {
      dbRange = 0.5f; // underflow
    } else if (db < dbMax) {
      dbRange = 1.5f; // in range
    }
    registry.fill(HIST("h2_count_db"), 3.5, dbRange); // incl jet
    if constexpr (isMCD) {
      switch (jet.origin()) {
        case 2:
          registry.fill(HIST("h_db_b"), db);
          registry.fill(HIST("h2_count_db"), 0.5, dbRange);
          break;
        case 1:
          registry.fill(HIST("h_db_c"), db);
          registry.fill(HIST("h2_count_db"), 1.5, dbRange);
          break;
        case 0:
        case 3:
          registry.fill(HIST("h_db_lf"), db);
          registry.fill(HIST("h2_count_db"), 2.5, dbRange);
          break;
        default:
          LOGF(debug, "GNN inference, unexpected origin value: %d (%d)", jet.origin(), jet.globalIndex());
      }
    }
    registry.fill(HIST("h2_pt_db"), jet.pt(), db);

    // The tag-only jet type has no GNN-track array. Compile this block only
    // for full inference, and require MC truth only for the flavour split.
    if constexpr (requires { jet.tracksGnnIds(); }) {
      if (trackScores) {
        auto const gnnTracks = jet.template tracksGnn_as<JetGnnTracksTable>();
        if (trackScores->size() != gnnTracks.size()) {
          LOG(fatal) << "Track QA requires one score per GNN backbone row.";
        }
        for (auto const& track : gnnTracks) {
          std::size_t nodeIndex = track.trackIndex();
          if (nodeIndex >= trackScores->size()) {
            LOG(fatal) << "GNN trackIndex is out of range for the track QA scores.";
          }
          float score = (*trackScores)[nodeIndex];
          if (score == invalidGnnScore || !std::isfinite(score)) {
            continue;
          }
          registry.fill(HIST("h_trackDb"), score);
          if constexpr (isMCD) {
            int origin = track.origin();
            if (useBeautyDecayChains) {
              switch (static_cast<jettaggingutilities::DecayChainTrackOrigin>(origin)) {
                case jettaggingutilities::DecayChainTrackOrigin::NonPromptCharm:
                case jettaggingutilities::DecayChainTrackOrigin::Beauty:
                  origin = JetTaggingSpecies::beauty;
                  break;
                case jettaggingutilities::DecayChainTrackOrigin::PromptCharm:
                  origin = JetTaggingSpecies::charm;
                  break;
                case jettaggingutilities::DecayChainTrackOrigin::Background:
                case jettaggingutilities::DecayChainTrackOrigin::LightPrimary:
                case jettaggingutilities::DecayChainTrackOrigin::LightSecondary:
                  origin = JetTaggingSpecies::none;
                  break;
              }
            }
            switch (origin) {
              case 2:
                registry.fill(HIST("h_trackDb_b"), score);
                break;
              case 1:
                registry.fill(HIST("h_trackDb_c"), score);
                break;
              case 0:
              case 3:
              case 4:
                registry.fill(HIST("h_trackDb_lf"), score);
                break;
              default:
                LOGF(debug, "GNN inference, unexpected track origin value: %d", track.origin());
            }
          }
        }
      }
    }
  }

  void fillClusterHistograms(std::vector<uint16_t> const& vertexIndices)
  {
    std::unordered_map<uint16_t, int> clusterSizes;
    for (auto index : vertexIndices) {
      if (index != 0) {
        ++clusterSizes[index];
      }
    }
    registry.fill(HIST("h_nClusters"), std::min<std::size_t>(clusterSizes.size(), 3));
    for (auto const& [index, size] : clusterSizes) {
      registry.fill(HIST("h_clusterSize"), size);
    }
  }

  HistogramRegistry registry{"registry", {}, OutputObjHandlingPolicy::AnalysisObject};

  void initGnn(bool fullInference)
  {
    using jet_gnn_inference::BundleManifest;
    using jet_gnn_inference::GnnManifest;
    if (gnnBundleDir.value.empty()) {
      throw std::runtime_error("Set gnnBundleDir to a directory containing gnn_manifest.json");
    }

    const std::filesystem::path source(gnnBundleDir.value);
    auto directory = source;
    jet_gnn_inference::DownloadDirectory staging;
    o2::ccdb::CcdbApi ccdbApi;
    jet_gnn_inference::CcdbVersions versions;
    auto timestamp = timestampCCDB.value;
    if (loadModelsFromCCDB) {
      staging.create();
      directory = staging.path;
      ccdbApi.init(ccdbUrl);
      if (timestamp < 0) {
        timestamp = o2::ccdb::getCurrentTimestamp();
      }
      versions = jet_gnn_inference::listBundleFiles(ccdbApi, source, timestamp);
    } else if (!std::filesystem::is_directory(directory)) {
      throw std::runtime_error("gnnBundleDir is not a directory: " + directory.string());
    }
    auto fetch = [&](std::string const& file) {
      auto path = directory / file;
      if (loadModelsFromCCDB) {
        auto key = (source / file).generic_string();
        std::string created;
        std::string etag;
        if (versions.contains(GnnManifest::file)) {
          const auto it = versions.find(file);
          if (it == versions.end()) {
            throw std::runtime_error("Missing GNN bundle file " + file + " at CCDB key " + source.string());
          }
          key = source.generic_string();
          created = std::to_string(it->second.created);
          etag = it->second.etag;
        }
        std::vector<char> bytes;
        std::map<std::string, std::string> headers;
        ccdbApi.loadFileToMemory(bytes, key, {}, timestamp, &headers, "", created, created, false);
        if (bytes.empty() || headers.contains("Error") || (!etag.empty() && headers["ETag"] != etag)) {
          throw std::runtime_error("Cannot retrieve GNN bundle file " + file + " at CCDB key " + key);
        }
        std::ofstream stream(path, std::ios::binary);
        if (!stream.write(bytes.data(), bytes.size())) {
          throw std::runtime_error("Cannot stage GNN bundle file " + path.string());
        }
      }
      return path;
    };

    gnnManifest = GnnManifest(fetch(GnnManifest::file), fullInference);
    if (gnnManifest.features.hasPid() != (doprocessGnnFullWithPid || doprocessGnnTagWithPid)) {
      throw std::runtime_error("Select a WithPid process exactly when the bundle declares the five PID input columns");
    }
    const bool packedInference = fullInference && gnnManifest.packed;
    if (fullInference && clusteringAlgorithm.value != "auto") {
      if (clusteringAlgorithm.value != "deepsets" && clusteringAlgorithm.value != "complete") {
        throw std::runtime_error("clusteringAlgorithm must be auto, deepsets or complete");
      }
      if (!packedInference) {
        throw std::runtime_error("Explicit deepsets or complete clustering requires a GNN with packed edges");
      }
    }
    const auto modelPath = fetch(gnnManifest.modelFile);
    BundleManifest::verifyHash(modelPath, gnnManifest.modelSha256);
    gnnModel.initModel(modelPath.string(), false, packedInference ? 1 : 0);
    const auto session = gnnModel.getSession();
    gnnSlots = gnnManifest.validateModel(*session, fullInference);

    auto& features = gnnManifest.features;
    if (packedInference && clusteringAlgorithm.value != "complete") {
      const auto manifestPath = fetch(gnnManifest.deepSetsFile);
      BundleManifest::verifyHash(manifestPath, gnnManifest.deepSetsSha256);
      if (loadModelsFromCCDB) {
        const auto doc = BundleManifest::read(manifestPath);
        const auto& graphs = BundleManifest::field(doc, "graphs");
        for (const char* key : {"track_encoder", "cluster_scorer"}) {
          const auto& graph = BundleManifest::field(graphs, key);
          fetch(BundleManifest::fileName(BundleManifest::field(graph, "file")));
        }
      }
      deepSets = std::make_unique<o2::analysis::decaychain::DeepSets>(manifestPath, deepSetsMassMode.value);
      if (features != deepSets->gnnTransform()) {
        throw std::runtime_error("GNN and DeepSets manifests disagree on the GNN feature transform");
      }
      deepSets->validateGnn(*session, gnnSlots.edge, gnnSlots.track, gnnSlots.openB, gnnSlots.flavour, gnnSlots.pid);
      LOG(info) << "DeepSets candidate masses: " << (deepSets->usesPidMass() ? "predicted PID" : "charged pion");
    }

    tensorAlloc = o2::analysis::GNNBjetAllocator(features.jetMean.size(), features.trackMean.size(), nFlavourClasses, gnnManifest.nTrackOrigins,
                                                 features.jetMean, features.jetStdev, features.trackMean, features.trackStdev, gnnManifest.maxTracks, features.function);
  }

  void init(InitContext const&)
  {
    eventSelectionBits = jetderiveddatautilities::initialiseEventSelectionBits(eventSelections);
    const bool fullInference = doprocessGnnFull || doprocessGnnFullWithPid;
    const int modes = doprocessGnnTag.value + doprocessGnnFull.value + doprocessGnnTagWithPid.value + doprocessGnnFullWithPid.value;
    if (modes > 1) {
      LOG(fatal) << "Enable only one GNN inference process (Tag or Full, with or without PID).";
    }
    if constexpr (std::is_void_v<JetGnnInfTrackTable>) {
      if (fullInference) {
        LOG(fatal) << "processGnnFull requires a task with a track prediction output.";
      }
    }
    if constexpr (isMCD) {
      if (fullInference && (!std::isfinite(minMatchIoU.value) || minMatchIoU.value <= 0. || minMatchIoU.value > 1.)) {
        LOG(fatal) << "minMatchIoU must be in (0, 1].";
      }
    }
    if (modes != 0) {
      try {
        initGnn(fullInference);
      } catch (std::exception const& e) {
        LOG(fatal) << "Cannot initialize the GNN bundle " << gnnBundleDir.value << ": " << e.what();
      }
      if (gnnSlots.pid >= 0) {
        constexpr int nPidClasses = jet_gnn_inference::PidClasses.size();
        auto counts = registry.add<TH1>("h_trackPid", "Track PID predictions;Predicted class;Tracks", HistType::kTH1D, {{nPidClasses, -0.5, nPidClasses - 0.5}});
        for (std::size_t i = 0; i < jet_gnn_inference::PidClasses.size(); ++i) {
          counts->GetXaxis()->SetBinLabel(i + 1, jet_gnn_inference::PidClasses[i]);
        }
      }
      registry.add("h2_count_db", "#it{D}_{b} underflow/overflow;Jet flavour;#it{D}_{b} range", {HistType::kTH2F, {{4, 0., 4.}, {3, 0., 3.}}});
      auto h2CountDb = registry.get<TH2>(HIST("h2_count_db"));
      h2CountDb->GetXaxis()->SetBinLabel(1, "b-jet");
      h2CountDb->GetXaxis()->SetBinLabel(2, "c-jet");
      h2CountDb->GetXaxis()->SetBinLabel(3, "lf-jet");
      h2CountDb->GetXaxis()->SetBinLabel(4, "incl jet");
      h2CountDb->GetYaxis()->SetBinLabel(1, "underflow");
      h2CountDb->GetYaxis()->SetBinLabel(2, "in range");
      h2CountDb->GetYaxis()->SetBinLabel(3, "overflow");

      registry.add("h_db_b", "#it{D}_{b} b-jet;#it{D}_{b}", {HistType::kTH1F, {{50, -20., 30.}}});
      registry.add("h_db_c", "#it{D}_{b} c-jet;#it{D}_{b}", {HistType::kTH1F, {{50, -20., 30.}}});
      registry.add("h_db_lf", "#it{D}_{b} lf-jet;#it{D}_{b}", {HistType::kTH1F, {{50, -20., 30.}}});
      registry.add("h2_pt_db", "#it{p}_{T} vs. #it{D}_{b};#it{p}_{T}^{ch jet} (GeV/#it{c}^{2});#it{D}_{b}", {HistType::kTH2F, {{100, 0., 200.}, {50, -20., 30.}}});
    }
    if (fullInference) {
      registry.add("h_nClusters", "Predicted clusters per jet;Number of clusters;Jets", {HistType::kTH1F, {{4, -0.5, 3.5}}});
      auto nClustersHist = registry.get<TH1>(HIST("h_nClusters"));
      nClustersHist->GetXaxis()->SetBinLabel(1, "0");
      nClustersHist->GetXaxis()->SetBinLabel(2, "1");
      nClustersHist->GetXaxis()->SetBinLabel(3, "2");
      nClustersHist->GetXaxis()->SetBinLabel(4, ">2");
      registry.add("h_clusterSize", "Predicted cluster size;Tracks per cluster;Clusters", {HistType::kTH1F, {{gnnManifest.maxTracks, 0.5, gnnManifest.maxTracks + 0.5}}});
      registry.add("h_trackDb", "#it{d}_{b} inclusive track;#it{d}_{b}", {HistType::kTH1F, {{50, -20., 30.}}});
      if constexpr (isMCD) {
        registry.add("h_trackDb_b", "#it{d}_{b} b-track;#it{d}_{b}", {HistType::kTH1F, {{50, -20., 30.}}});
        registry.add("h_trackDb_c", "#it{d}_{b} c-track;#it{d}_{b}", {HistType::kTH1F, {{50, -20., 30.}}});
        registry.add("h_trackDb_lf", "#it{d}_{b} lf-track;#it{d}_{b}", {HistType::kTH1F, {{50, -20., 30.}}});
      }
    }
  }

  struct JetScores {
    float db = invalidGnnScore;
    float doubleB = invalidDoubleBScore;
    int8_t nOpenB = -1;
    std::array<float, nFlavourClasses> flavourLogits = aod::jetgnnscore::MissingFlavourLogits;
    std::array<float, nOpenBClasses> openBLogits = aod::jetgnnscore::MissingOpenBLogits;
    std::vector<float> nodeLogits;
    std::vector<int8_t> pid;
    std::vector<float> pidLogits;
  };

  // Provisional discriminant: the softmax probability of the exactly-two class.
  static float getDoubleBScore(std::span<const float, nOpenBClasses> logits)
  {
    if (!std::ranges::all_of(logits, [](float logit) { return std::isfinite(logit); })) {
      return invalidDoubleBScore;
    }
    const double maxLogit = *std::ranges::max_element(logits);
    double sum = 0.;
    for (const auto logit : logits) {
      sum += std::exp(logit - maxLogit);
    }
    return std::exp(logits[2] - maxLogit) / sum;
  }

  void appendPid(std::vector<float>& features, auto const& constituent) const
  {
    const auto track = constituent.template track_as<OriginalTracksWithPid>();
    const float signal = track.tpcSignal();
    const float beta = track.beta();
    // BeautyAliGN pid.measurements: retain the raw detector flags for the ONNX mask,
    // and zero missing measurements before normalization, including non-finite values.
    const bool goodTpc = track.hasTPC() && signal > 0.f && signal < gnnManifest.tpcMax;
    const bool goodTof = track.hasTOF() && track.isEvTimeDefined() && beta > 0.f && beta < gnnManifest.betaMax;
    features.insert(features.end(), {goodTpc ? signal : 0.f, goodTof ? beta : 0.f, static_cast<float>(track.hasTPC()),
                                     static_cast<float>(track.hasTOF()), static_cast<float>(track.isEvTimeDefined())});
  }

  template <typename Jet, typename Tracks>
  JetScores evaluateJet(Jet const& jet, Tracks const& tracks)
  {
    return evaluateJetImpl<false>(jet, tracks, nullptr, nullptr);
  }

  template <typename Jet, typename Tracks>
  JetScores evaluateJet(Jet const& jet, Tracks const& tracks, std::vector<float>& trackScores, std::vector<uint16_t>& vertexIndices)
  {
    return evaluateJetImpl<true>(jet, tracks, &trackScores, &vertexIndices);
  }

  template <bool fullInference, typename Jet, typename Tracks>
  JetScores evaluateJetImpl(Jet const& jet, Tracks const& tracks, std::vector<float>* trackScores, std::vector<uint16_t>* vertexIndices)
  {
    std::vector<std::vector<float>> trkFeat;
    if constexpr (fullInference) {
      if constexpr (!std::is_void_v<JetGnnInfTrackTable> && requires { jet.tracksGnnIds(); }) {
        // The definition backbone owns track selection and model-node order.
        // Do not reapply inference-side cuts or select a different track subset.
        auto const gnnTracks = jet.template tracksGnn_as<JetGnnTracksTable>();
        trackScores->assign(gnnTracks.size(), invalidGnnScore);
        vertexIndices->assign(gnnTracks.size(), 0);
        if (gnnTracks.size() > static_cast<std::size_t>(gnnManifest.maxTracks)) {
          LOG(fatal) << "GNN backbone contains " << gnnTracks.size() << " tracks, exceeding the bundle max_ntracks=" << gnnManifest.maxTracks << ". Configure jetGnnDefinition.nJetConst to match the bundle.";
        }
        trkFeat.reserve(gnnTracks.size());
        for (std::size_t nodeIndex = 0; nodeIndex < gnnTracks.size(); ++nodeIndex) {
          auto const& node = gnnTracks[nodeIndex];
          if (node.trackIndex() != nodeIndex || node.jetId() != jet.globalIndex()) {
            LOG(fatal) << "GNN backbone node order or jet reference does not match the jet's tracksGnnIds().";
          }
          auto const track = node.template track_as<Tracks>();
          int sign = jettaggingutilities::getGeoSign(jet, track);
          trkFeat.emplace_back(std::vector<float>{track.pt(), track.phi(), track.eta(), static_cast<float>(track.sign()), std::abs(track.dcaXY()) * sign, track.sigmadcaXY(), std::abs(track.dcaZ()) * sign, track.sigmadcaZ()});
          if (gnnManifest.features.hasPid()) {
            appendPid(trkFeat.back(), track);
          }
        }
      } else {
        LOG(fatal) << "Track-origin inference requires a task with a track prediction output.";
      }
    } else {
      std::vector<std::size_t> indices;
      jettaggingutilities::analyzeJetTrackInfo4GNN(jet, tracks, trkFeat, gnnManifest.trackPtMin, gnnManifest.trackDcaXYMax, gnnManifest.trackDcaZMax, gnnManifest.maxTracks,
                                                   gnnManifest.features.hasPid() ? &indices : nullptr);
      if (gnnManifest.features.hasPid()) {
        const auto constituents = jet.template tracks_as<Tracks>();
        for (std::size_t i = 0; i < indices.size(); ++i) {
          appendPid(trkFeat[i], constituents[indices[i]]);
        }
      }
      if (trkFeat.empty() || trkFeat.size() < gnnManifest.minTracks) {
        LOGF(debug, "GNN inference, fewer selected tracks than required by the bundle (%d)", jet.globalIndex());
        return {};
      }
    }

    std::vector<float> jetFeat{jet.pt(), jet.phi(), jet.eta(), jet.mass()};
    if constexpr (fullInference) {
      if (gnnManifest.packed) {
        using o2::analysis::decaychain::finiteOrZero;
        std::ranges::transform(jetFeat, jetFeat.begin(), finiteOrZero);
        for (auto& track : trkFeat) {
          std::ranges::transform(track, track.begin(), finiteOrZero);
        }
      }
    }
    std::vector<float> feat;
    std::vector<Ort::Value> gnnInput;
    tensorAlloc.getGNNInput(jetFeat, trkFeat, feat, gnnInput);
    if (fullInference && gnnManifest.packed && !o2::analysis::decaychain::allFinite(feat)) {
      LOG(fatal) << "Packed GNN normalization produced non-finite input for jet " << jet.globalIndex();
    }

    const auto outputs = gnnModel.evalModelFull<float>(gnnInput);
    if (outputs.empty()) {
      if (fullInference && gnnManifest.packed) {
        LOG(fatal) << "Packed GNN inference failed for jet " << jet.globalIndex();
      }
      LOG(error) << "GNN returned no outputs; keeping invalid predictions.";
      return {};
    }
    auto getOutput = [&outputs](int index, std::size_t expectedSize, char const* head, bool allowExtraLogits = false) {
      if (index < 0 || static_cast<std::size_t>(index) >= outputs.size()) {
        LOG(fatal) << "Missing GNN output " << head;
      }
      auto const& logits = outputs[index];
      if (logits.size() < expectedSize || (!allowExtraLogits && logits.size() != expectedSize)) {
        LOG(fatal) << "GNN output " << head << " has " << logits.size() << " logits; expected " << expectedSize;
      }
      return std::span<const float>(logits).first(expectedSize);
    };

    JetScores scores;
    const auto flavourLogits = getOutput(gnnSlots.flavour, nFlavourClasses, "flavour_logits", !fullInference);
    scores.db = jettaggingutilities::getDb(std::vector<float>(flavourLogits.begin(), flavourLogits.end()), gnnManifest.fC);
    if (useRawLogits) {
      std::ranges::copy(flavourLogits, scores.flavourLogits.begin());
    }
    if (gnnSlots.openB >= 0 && (fullInference || useRawLogits)) {
      const auto logits = getOutput(gnnSlots.openB, nOpenBClasses, "open_b_logits");
      if (useRawLogits) {
        std::ranges::copy(logits, scores.openBLogits.begin());
      }
      if constexpr (fullInference) {
        scores.doubleB = getDoubleBScore(std::span<const float, nOpenBClasses>{logits});
        if (scores.doubleB != invalidDoubleBScore) {
          scores.nOpenB = static_cast<int8_t>(std::ranges::max_element(logits) - logits.begin());
        }
      }
    }
    if (gnnSlots.pid >= 0) {
      constexpr auto width = jet_gnn_inference::PidClasses.size();
      const auto logits = getOutput(gnnSlots.pid, trkFeat.size() * width, "track_pid_logits");
      if constexpr (fullInference) {
        scores.pid.reserve(trkFeat.size());
        if (useRawLogits) {
          scores.pidLogits.assign(logits.begin(), logits.end());
        }
      }
      for (std::size_t i = 0; i < trkFeat.size(); ++i) {
        const auto row = logits.subspan(i * width, width);
        auto pid = static_cast<int8_t>(aod::jetgnnscore::TrackPid::Missing);
        if (analysis::decaychain::allFinite(row)) {
          pid = gnnManifest.pidClasses[std::ranges::max_element(row) - row.begin()];
          registry.fill(HIST("h_trackPid"), pid);
        }
        if constexpr (fullInference) {
          scores.pid.push_back(pid);
        }
      }
    }
    if constexpr (fullInference) {
      const auto nEdges = trkFeat.size() * trkFeat.size();
      const auto nOutputEdges = gnnManifest.packed ? trkFeat.size() * (trkFeat.size() + 1) / 2 : nEdges;
      const auto edgeLogits = getOutput(gnnSlots.edge, nOutputEdges, "edge_logits");
      const auto nodeLogits = getOutput(gnnSlots.track, trkFeat.size() * gnnManifest.nTrackOrigins, "track_origin_logits");
      if (useRawLogits) {
        scores.nodeLogits.assign(nodeLogits.begin(), nodeLogits.end());
      }
      if (gnnManifest.packed) {
        if (deepSets && deepSets->usesPidMass() && std::ranges::find(scores.pid, static_cast<int8_t>(aod::jetgnnscore::TrackPid::Missing)) != scores.pid.end()) {
          LOGF(debug, "Invalid PID prediction for jet %d; skipping DeepSets refinement", jet.globalIndex());
          return scores;
        }
        if (deepSets && scores.nOpenB < 0) {
          LOGF(debug, "Invalid Open-B prediction for jet %d; skipping DeepSets refinement", jet.globalIndex());
          return scores;
        }
        try {
          if (deepSets) {
            const auto openB = getOutput(gnnSlots.openB, nOpenBClasses, "open_b_logits");
            *vertexIndices = deepSets->run(std::span<const float, 4>{jetFeat}, trkFeat, feat, edgeLogits, nodeLogits, std::span<const float, nOpenBClasses>{openB}, scores.pid).labels;
          } else {
            using namespace o2::analysis::decaychain;
            const EdgeLogits edges(trkFeat.size(), edgeLogits);
            const auto groups = initialClusters(edges, {.edgeCut = gnnManifest.edgeThreshold, .singletonCut = gnnManifest.singletonThreshold});
            *vertexIndices = clusterLabels(groups, edges.size());
          }
        } catch (std::exception const& e) {
          LOG(fatal) << "Decay-chain clustering failed for jet " << jet.globalIndex() << ": " << e.what();
        }
      } else {
        // Directed logits follow the edge-input ordering: sources, then targets.
        const auto* edgeIndices = gnnInput.front().GetTensorData<int64_t>();
        *vertexIndices = jettaggingutilities::connectedComponents(trkFeat.size(), std::span{edgeIndices, nEdges}, std::span{edgeIndices + nEdges, nEdges}, edgeLogits, gnnManifest.edgeThreshold);
      }
      fillClusterHistograms(*vertexIndices);
      std::vector<float> trackLogits(gnnManifest.nTrackOrigins);
      for (std::size_t nodeIndex = 0; nodeIndex < trkFeat.size(); ++nodeIndex) {
        for (std::size_t category = 0; category < trackLogits.size(); ++category) {
          trackLogits[category] = nodeLogits[nodeIndex * trackLogits.size() + category];
        }
        float score = jettaggingutilities::getTrackDb(trackLogits, gnnManifest.trackFC);
        (*trackScores)[nodeIndex] = !std::isfinite(score) ? invalidGnnScore : score;
      }
    }
    if (!std::isfinite(scores.db)) {
      LOGF(debug, "GNN inference, Db is non-finite (%d)", jet.globalIndex());
      scores.db = 999.f;
    }
    return scores;
  }

  void writeJetTags(JetScores const& scores)
  {
    taggingTable(0, -1.f, scores.db);
    if (useRawLogits) {
      flavourLogitTable(scores.flavourLogits.data());
      openBLogitTable(scores.openBLogits.data());
    }
  }

  void processDummy(aod::JetCollisions::iterator const&)
  {
  }
  PROCESS_SWITCH(JetGnnInferenceTask, processDummy, "Dummy process", true);

  void runTag(typename Collisions::iterator const& collision, AnalysisJets const& jets, JetTracksExt const& tracks)
  {
    const bool acceptedCollision = isAcceptedCollision(collision);
    // Preserve a one-to-one positional join with Jets, including jets rejected
    // by collision/jet selection or with insufficient GNN input tracks.
    for (auto const& jet : jets) {
      if (taggingTable.lastIndex() + 1 != jet.globalIndex()) {
        LOG(fatal) << "GNN inference requires jets ordered by collision with valid collision indices.";
      }
      const bool acceptedJet = acceptedCollision && isAcceptedJet<JetTracksExt>(jet);
      const auto scores = acceptedJet ? evaluateJet(jet, tracks) : JetScores{};
      writeJetTags(scores);
      if (acceptedJet) {
        fillHistograms(jet, scores.db);
      }
    }
  }

  void processGnnTagWithPid(typename Collisions::iterator const& collision, AnalysisJets const& jets, JetTracksExt const& tracks, CollisionContext const&, OriginalTracksWithPid const&)
  {
    runTag(collision, jets, tracks);
  }
  PROCESS_SWITCH(JetGnnInferenceTask, processGnnTagWithPid, "Run jet tagging and track PID QA with original-track PID", false);

  void processGnnTag(typename Collisions::iterator const& collision, AnalysisJets const& jets, JetTracksExt const& tracks, CollisionContext const&)
  {
    runTag(collision, jets, tracks);
  }
  PROCESS_SWITCH(JetGnnInferenceTask, processGnnTag, "Run GNN inference and fill jet tagging tables", false);

  void writeDecayChainClusters(int64_t jetId, analysis::decaychain::Clusters const& reco, analysis::decaychain::Clusters& truth,
                               analysis::decaychain::Overlaps const& overlaps)
  {
    if constexpr (isMCD) {
      for (auto& [id, cluster] : truth) {
        const auto& p = cluster.momentum;
        truthClusters(jetId, id, cluster.members, p.Px(), p.Py(), p.Pz(), p.E(), p.M(), cluster.beautyHadronId);
        cluster.row = truthClusters.lastIndex();
      }
      const auto matches = analysis::decaychain::matchClusters(reco, truth, overlaps, minMatchIoU.value);
      for (auto const& [id, cluster] : reco) {
        const auto match = matches.find(id);
        const auto association = match != matches.end() ? match->second : analysis::decaychain::ClusterMatch{};
        const auto& p = cluster.momentum;
        const int32_t hadronId = association.truthRow >= 0 ? truth.at(association.truthId).beautyHadronId : -1;
        recoClusters(jetId, id, cluster.members, p.Px(), p.Py(), p.Pz(), p.E(), p.M(), association.truthRow, association.shared, association.iou, hadronId);
      }
    } else {
      for (auto const& [id, cluster] : reco) {
        const auto& p = cluster.momentum;
        recoClusters(jetId, id, cluster.members, p.Px(), p.Py(), p.Pz(), p.E(), p.M());
      }
    }
  }

  void runFull(typename Collisions::iterator const& collision, soa::Join<AnalysisJets, JetGnnTrackIdsTable> const& jets, JetTracksExt const& tracks)
  {
    if constexpr (!std::is_void_v<JetGnnInfTrackTable>) {
      using namespace analysis::decaychain;
      const bool acceptedCollision = isAcceptedCollision(collision);
      std::vector<float> trackScores;
      std::vector<uint16_t> vertexIndices;
      for (auto const& jet : jets) {
        if (taggingTable.lastIndex() + 1 != jet.globalIndex()) {
          LOG(fatal) << "GNN inference requires jets ordered by collision with valid collision indices.";
        }
        JetScores scores;
        const bool acceptedJet = acceptedCollision && isAcceptedJet<JetTracksExt>(jet);
        const auto nTracks = jet.tracksGnnIds().size();
        if (acceptedJet && nTracks > 0 && nTracks >= gnnManifest.minTracks) {
          scores = evaluateJet(jet, tracks, trackScores, vertexIndices);
        } else {
          // Preserve positional joins for rejected jets and jets with too few input tracks.
          trackScores.assign(nTracks, invalidGnnScore);
          vertexIndices.assign(nTracks, 0);
        }
        writeJetTags(scores);
        // Preserve positional alignment when the jet or the optional head has no prediction.
        doubleBTaggingTable(scores.doubleB);
        openBTaggingTable(scores.nOpenB);
        Clusters reco, truth;
        Overlaps overlaps;
        auto const nodes = jet.template tracksGnn_as<JetGnnTracksTable>();
        for (std::size_t nodeIndex = 0; nodeIndex < nodes.size(); ++nodeIndex) {
          auto const& node = nodes[nodeIndex];
          // Thin prediction tables join positionally with the input backbone.
          if (node.globalIndex() != (useRawLogits ? trackLogitTable.lastIndex() : gnnTrackTable.lastIndex()) + 1 ||
              node.jetId() != jet.globalIndex() || node.trackIndex() != nodeIndex) {
            LOG(fatal) << "GNN backbone rows are not in jet/node order; refusing a misaligned track prediction table.";
          }
          const auto recoId = vertexIndices[nodeIndex];
          if (useRawLogits) {
            auto logits = aod::jetgnnscore::MissingTrackOriginLogits;
            if (!scores.nodeLogits.empty()) {
              auto prediction = std::span<const float>(scores.nodeLogits).subspan(nodeIndex * gnnManifest.nTrackOrigins, gnnManifest.nTrackOrigins);
              std::ranges::copy(prediction, logits.begin());
            }
            trackLogitTable(logits.data(), recoId);
          } else {
            gnnTrackTable(trackScores[nodeIndex], recoId);
          }
          if (gnnSlots.pid >= 0) {
            pidTable(scores.pid.empty() ? static_cast<int8_t>(aod::jetgnnscore::TrackPid::Missing) : scores.pid[nodeIndex]);
            if (useRawLogits) {
              auto const& missing = aod::jetgnnscore::MissingTrackPidLogits;
              pidLogitTable(scores.pidLogits.empty() ? missing.data() : scores.pidLogits.data() + nodeIndex * missing.size());
            }
          }
          uint16_t truthId = 0;
          if constexpr (isMCD) {
            truthId = std::max<int16_t>(0, node.vertexIndex());
            if (recoId == 0 && truthId == 0) {
              continue;
            }
          } else if (recoId == 0) {
            continue;
          }
          const auto track = node.template track_as<JetTracksExt>();
          // Store the pion baseline. doubleBJetGnn computes the PID hypothesis alongside it.
          const auto [energy, px, py, pz] = trackMomentum(std::max(0.f, finiteOrZero(track.pt())), finiteOrZero(track.eta()), finiteOrZero(track.phi()), PionMass);
          const analysis::bjet::FourVector momentum(px, py, pz, energy);
          if (recoId != 0) {
            addTrack(reco[recoId], node.globalIndex(), momentum);
          }
          if constexpr (isMCD) {
            if (truthId != 0) {
              addTrack(truth[truthId], node.globalIndex(), momentum);
              truth[truthId].beautyHadronId = node.chainBeautyHadronId();
              if (recoId != 0) {
                ++overlaps[{recoId, truthId}];
              }
            }
          }
        }
        writeDecayChainClusters(jet.globalIndex(), reco, truth, overlaps);
        if (acceptedJet) {
          fillHistograms(jet, scores.db, &trackScores);
        }
      }
    }
  }

  void processGnnFullWithPid(typename Collisions::iterator const& collision, soa::Join<AnalysisJets, JetGnnTrackIdsTable> const& jets, JetTracksExt const& tracks, JetGnnTracksTable const&, CollisionContext const&, OriginalTracksWithPid const&)
  {
    runFull(collision, jets, tracks);
  }
  PROCESS_SWITCH(JetGnnInferenceTask, processGnnFullWithPid, "Run full inference with original-track PID and write track PID predictions", false);

  void processGnnFull(typename Collisions::iterator const& collision, soa::Join<AnalysisJets, JetGnnTrackIdsTable> const& jets, JetTracksExt const& tracks, JetGnnTracksTable const&, CollisionContext const&)
  {
    runFull(collision, jets, tracks);
  }
  PROCESS_SWITCH(JetGnnInferenceTask, processGnnFull, "Run GNN inference and write jet tags, track predictions and decay-chain clusters", false);
};

// One task per jet type owns the tag-only and full-inference outputs.
using JetGnnInferenceData = JetGnnInferenceTask<false,
                                                soa::Join<aod::BJetDataJets, aod::BJetDataConstituents>,
                                                aod::ChargedJetTags, aod::ChargedJetDoubleBTags,
                                                aod::ChargedJetGnnTrackIds, aod::ChargedJetGnnTracks, aod::ChargedJetGnnTrackOriginTags>;
using JetGnnInferenceMcd = JetGnnInferenceTask<true,
                                               soa::Join<aod::BJetMCDJets, aod::BJetMCDConstituents>,
                                               aod::ChargedMCDetectorLevelJetTags, aod::ChargedMCDetectorLevelJetDoubleBTags,
                                               aod::ChargedMCDetectorLevelJetGnnTrackIds,
                                               soa::Join<aod::ChargedMCDetectorLevelJetGnnTracks, aod::ChargedMCDetectorLevelJetTrackOriginDef, aod::ChargedMCDetectorLevelJetVertexIndexDef>,
                                               aod::ChargedMCDetectorLevelJetGnnTrackOriginTags>;

WorkflowSpec defineDataProcessing(ConfigContext const& context)
{
  return WorkflowSpec{
    adaptAnalysisTask<JetGnnInferenceData>(
      context, SetDefaultProcesses{}, TaskName{"jet-gnn-inference-data"}), // o2-linter: disable=name/o2-task (custom device name for templated task alias)
    adaptAnalysisTask<JetGnnInferenceMcd>(
      context, SetDefaultProcesses{}, TaskName{"jet-gnn-inference-mcd"})}; // o2-linter: disable=name/o2-task (custom device name for templated task alias)
}
