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

/// \file jetGnnDefinition.cxx
/// \brief Task to produce GNN track indices and MC prediction label definitions
///
/// \author Changhwan Choi <changhwan.choi@cern.ch>

#include "PWGJE/Core/JetDerivedDataUtilities.h"
#include "PWGJE/Core/JetTaggingUtilities.h"
#include "PWGJE/DataModel/Jet.h"
#include "PWGJE/DataModel/JetReducedData.h"
#include "PWGJE/DataModel/JetTagging.h"

#ifdef PWGJE_BJET_EWCS
#include "PWGJE/DataModel/JetSubtraction.h"
#endif

#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/runDataProcessing.h>

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;

#ifdef PWGJE_BJET_EWCS
// Expand the compact, rapidity-sorted EWCS lists once per dataframe. This
// lets all consumers share the original index space without copying DCA,
// labels or PID. Only survivors can appear in the EWCS jet constituents.
struct BJetEwcsInputs {
  Produces<aod::BJetEwcsTracks> tracks;
  Produces<aod::BJetDataConstituents> dataConstituents;
  Produces<aod::BJetMCDConstituents> mcdConstituents;
  Produces<aod::BJetMCPConstituents> mcpConstituents;
  Produces<aod::BJetCollisionOutliers> collisionOutliers;
  Produces<aod::BJetMcCollisionOutliers> mcCollisionOutliers;

  Configurable<float> ptHatMax{"ptHatMax", 4.f, "Maximum leading EWCS jet pT relative to pT hard"};
  Configurable<bool> checkmcCollisionForCollision{"checkmcCollisionForCollision", true, "Propagate the MC outlier decision to reconstructed collisions"};

  void init(InitContext const&)
  {
    if (doprocessData.value == doprocessMC.value) {
      LOG(fatal) << "Select exactly one of processData and processMC for bjet-ewcs-inputs";
    }
  }

  // Keep the jet order and the pT ordering established by the EWCS finder.
  template <typename Table>
  static void remap(auto const& constituents, auto const& subs, Produces<Table>& output)
  {
    std::vector<int32_t> ids;
    for (auto const& row : constituents) {
      ids.clear();
      for (auto index : row.tracksIds()) {
        if (index < 0 || index >= subs.size()) {
          LOG(fatal) << "Invalid EWCS constituent row " << index;
        }
        auto const sub = subs.rawIteratorAt(index);
        if constexpr (requires { sub.particleId(); }) {
          ids.push_back(sub.particleId());
        } else {
          ids.push_back(sub.trackId());
        }
      }
      output(ids);
    }
  }

  void processData(aod::ChargedEventWiseSubtractedJetConstituents const& jets, aod::JTrackSubs const& subs)
  {
    remap(jets, subs, dataConstituents);
  }
  PROCESS_SWITCH(BJetEwcsInputs, processData, "Link EWCS data jets to the original tracks", false);

  // Match the charged-jet cut in mc-outlier-rejector using the first jet of
  // each collision. Empty collisions never fail the jet cut.
  static auto firstJetPt(auto const& jets, int64_t size, auto collisionId)
  {
    std::vector<float> pt(size, -std::numeric_limits<float>::infinity());
    for (auto const& jet : jets) {
      auto& first = pt.at(collisionId(jet));
      if (first < 0.f) {
        first = jet.pt();
      }
    }
    return pt;
  }

  void writeOutliers(aod::JetCollisionsMCD const& collisions, aod::JetMcCollisions const& mcCollisions, aod::BJetMCDJets const& mcdJets, aod::BJetMCPJets const& mcpJets)
  {
    const auto particlePt = firstJetPt(mcpJets, mcCollisions.size(), [](auto const& jet) { return jet.mcCollisionId(); });
    const auto detectorPt = firstJetPt(mcdJets, collisions.size(), [](auto const& jet) { return jet.collisionId(); });
    for (auto const& mc : mcCollisions) {
      mcCollisionOutliers(particlePt[mc.globalIndex()] > ptHatMax * mc.ptHard());
    }
    for (auto const& collision : collisions) {
      if (!collision.has_mcCollision()) {
        collisionOutliers(false);
        continue;
      }
      // Split collisions share the particle-level decision but keep their own detector cut.
      const auto mc = collision.mcCollision_as<aod::JetMcCollisions>();
      const float limit = ptHatMax * mc.ptHard();
      collisionOutliers(detectorPt[collision.globalIndex()] > limit || (checkmcCollisionForCollision && particlePt[mc.globalIndex()] > limit));
    }
  }

  void processMC(aod::ChargedMCDetectorLevelEventWiseSubtractedJetConstituents const& mcdJets, aod::ChargedMCParticleLevelEventWiseSubtractedJetConstituents const& mcpJets, aod::JTrackSubs const& tracksSub, aod::JMcParticleSubs const& particlesSub,
                 aod::JetCollisionsMCD const& collisions, aod::JetMcCollisions const& mcCollisions, aod::BJetMCDJets const& detectorJets, aod::BJetMCPJets const& particleJets)
  {
    remap(mcdJets, tracksSub, mcdConstituents);
    remap(mcpJets, particlesSub, mcpConstituents);
    writeOutliers(collisions, mcCollisions, detectorJets, particleJets);
  }
  PROCESS_SWITCH(BJetEwcsInputs, processMC, "Link EWCS MC jets to the original tracks and particles", false);

  void process(aod::JTracks const& sources, aod::JTrackSubs const& subs)
  {
    std::vector<int32_t> ids(sources.size(), -1);
    for (auto const& row : subs) {
      const auto id = row.trackId();
      if (id < 0 || id >= sources.size() || ids[id] != -1) {
        LOG(fatal) << "Invalid or duplicate EWCS source row " << id;
      }
      ids[id] = row.globalIndex();
    }
    for (auto const& source : sources) {
      const auto id = ids[source.globalIndex()];
      if (id < 0) {
        tracks(source.collisionId(), 0.f, source.eta(), source.phi(), source.trackSel());
        continue;
      }
      const auto sub = subs.rawIteratorAt(id);
      if (sub.collisionId() != source.collisionId()) {
        LOG(fatal) << "EWCS track and source have different collisions";
      }
      tracks(source.collisionId(), sub.pt(), sub.eta(), sub.phi(), source.trackSel());
    }
  }
};
#endif

namespace jet_gnn_definition
{
// Optional outputs for MC track-origin and vertex definition tables.
template <typename T>
struct OptionalProduces : Produces<T> {
};
template <>
struct OptionalProduces<void> {
};
} // namespace jet_gnn_definition

template <bool isMCD, typename JetTable, typename JetGnnDefTrackTable = void, typename JetGnnDefVertexTable = void>
struct JetGnnDefinitionTask {

  Produces<std::conditional_t<isMCD, aod::ChargedMCDetectorLevelJetGnnTracks, aod::ChargedJetGnnTracks>> gnnTrackTable;
  Produces<std::conditional_t<isMCD, aod::ChargedMCDetectorLevelJetGnnTrackIds, aod::ChargedJetGnnTrackIds>> gnnTrackIndicesTable;
  jet_gnn_definition::OptionalProduces<std::conditional_t<isMCD, JetGnnDefTrackTable, void>> gnnDefTrackTable;
  jet_gnn_definition::OptionalProduces<std::conditional_t<isMCD, JetGnnDefVertexTable, void>> gnnDefVertexTable;

  Configurable<float> vertexZCut{"vertexZCut", 10.0f, "Accepted z-vertex range"};
  Configurable<std::string> eventSelections{"eventSelections", "sel8", "choose event selection"};
  std::vector<int> eventSelectionBits;

  // Track selection for GNN inputs
  Configurable<float> trackDcaXYMax{"trackDcaXYMax", 1, "maximum DCA xy acceptance for tracks [cm]"};
  Configurable<float> trackDcaZMax{"trackDcaZMax", 2, "maximum DCA z acceptance for tracks [cm]"};

  // Match the jetFilter and isAcceptedJet criteria in bjetTaggingGnn.cxx.
  Configurable<float> jetPtMin{"jetPtMin", 0.0, "minimum jet pT"};
  Configurable<float> jetPtMax{"jetPtMax", 300.0, "maximum jet pT"};
  Configurable<float> jetEtaMin{"jetEtaMin", -0.9, "minimum jet pseudorapidity"};
  Configurable<float> jetEtaMax{"jetEtaMax", 0.9, "maximum jet pseudorapidity"};
  Configurable<float> leadingConstituentPtMin{"leadingConstituentPtMin", -99.0, "minimum pT selection on jet constituent"};
  Configurable<float> leadingConstituentPtMax{"leadingConstituentPtMax", 9999.0, "maximum pT selection on jet constituent"};
  Configurable<float> jetAreaFractionMin{"jetAreaFractionMin", -99.0, "used to make a cut on the jet areas"};

  Configurable<float> trackPtMin{"trackPtMin", 0.15, "minimum track pT"};
  Configurable<int> nJetConst{"nJetConst", 100, "maximum number of jet constituents to be used for ML evaluation"};
  Configurable<bool> useStableIpOrder{"useStableIpOrder", false, "When truncating GNN inputs, use the last nJetConst nodes of a stable ascending signed IP significance sort"};
  Configurable<float> vtxRes{"vtxRes", 0.01, "MC vertex resolution in cm: light-track distance to the PV in decay-chain mode, spatial cluster size otherwise"};
  Configurable<bool> searchUpToQuark{"searchUpToQuark", false, "Flag whether to search for track origins up to the quark level"};
  Configurable<bool> useBeautyDecayChains{"useBeautyDecayChains", false, "Use open-beauty decay chain labels and six track-origin categories for MC detector-level tracks"};

  using JetTracksExt = std::conditional_t<isMCD, soa::Join<aod::BJetInputTracksMCD, aod::JTrackExtras>, soa::Join<aod::BJetInputTracks, aod::JTrackExtras>>;
  using AnalysisJets = JetTable;
  using CollisionsData = aod::JetCollisions;
  using CollisionsMcd = soa::Join<aod::JetCollisions, aod::JMcCollisionLbs, aod::BJetCollisionOutliers>;
  using McCollisions = soa::Join<aod::JetMcCollisions, aod::BJetMcCollisionOutliers>;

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
    // with soa::Filtered: GnnTrackIds must remain joinable to every input jet.
    if (!(jet.pt() >= jetPtMin && jet.pt() < jetPtMax &&
          jet.eta() < jetEtaMax - jet.r() / 100.f &&
          jet.eta() > jetEtaMin + jet.r() / 100.f)) {
      return false;
    }

    return jettaggingutilities::jetAcceptanceWithAreaAndLeadingConstituentPt<Tracks>(jet, jetAreaFractionMin.value, leadingConstituentPtMin.value, leadingConstituentPtMax.value);
  }

  void init(InitContext const&)
  {
    eventSelectionBits = jetderiveddatautilities::initialiseEventSelectionBits(eventSelections);
    constexpr int MaxGnnTracks = std::numeric_limits<uint8_t>::max() + 1;
    if ((doprocessMcd || doprocessData) && (nJetConst < 1 || nJetConst > MaxGnnTracks)) {
      LOGF(fatal, "nJetConst must be in [1, %d] to fit the uint8_t trackIndex", MaxGnnTracks);
    }
    if ((doprocessMcd && !isMCD) || (doprocessData && isMCD)) {
      LOGF(fatal, "Use processMcd for MC detector-level jets and processData for data jets");
    }
  }

  void processDummy(aod::JetCollisions::iterator const&)
  {
  }
  PROCESS_SWITCH(JetGnnDefinitionTask, processDummy, "Dummy process", true);

  template <typename GetTrackLabels>
  void fillTrackTables(AnalysisJets const& jets, JetTracksExt const& tracks, bool acceptedCollision, GetTrackLabels const& getTrackLabels)
  {
    for (auto const& jet : jets) {
      // Collision grouping must preserve the positional extension of Jets.
      if (gnnTrackIndicesTable.lastIndex() + 1 != jet.globalIndex()) {
        LOG(fatal) << "GNN definition requires jets ordered by collision with valid collision indices.";
      }
      std::vector<int32_t> gnnTrackIds;
      if (!acceptedCollision || !isAcceptedJet<JetTracksExt>(jet)) {
        gnnTrackIndicesTable(gnnTrackIds);
        continue;
      }

      auto const constituents = jet.template tracks_as<JetTracksExt>();
      std::vector<std::size_t> constituentIndices;
      if (constituents.size() <= static_cast<std::size_t>(nJetConst.value)) {
        // With no truncation the model keeps accepted tracks in constituent order.
        constituentIndices.reserve(constituents.size());
        for (std::size_t i = 0; i < constituents.size(); ++i) {
          if (jettaggingutilities::passesGnnTrackCuts(constituents[i], trackPtMin, trackDcaXYMax, trackDcaZMax)) {
            constituentIndices.push_back(i);
          }
        }
      } else {
        std::vector<std::vector<float>> trackFeatures;
        jettaggingutilities::analyzeJetTrackInfo4GNN(jet, tracks, trackFeatures, trackPtMin, trackDcaXYMax, trackDcaZMax, nJetConst, &constituentIndices, useStableIpOrder);
      }
      if (constituentIndices.empty()) {
        gnnTrackIndicesTable(gnnTrackIds);
        continue;
      }

      std::vector<int> origins;
      std::vector<int> vertexIndices;
      std::vector<int32_t> rankedHadronIds;
      if constexpr (isMCD) {
        getTrackLabels(jet, origins, vertexIndices, rankedHadronIds);
      }

      gnnTrackIds.reserve(constituentIndices.size());
      for (std::size_t nodeIndex = 0; nodeIndex < constituentIndices.size(); ++nodeIndex) {
        auto const constituentIndex = constituentIndices[nodeIndex];
        auto const& track = constituents[constituentIndex];
        gnnTrackTable(jet.globalIndex(), track.globalIndex(), static_cast<uint8_t>(nodeIndex));
        if constexpr (isMCD) {
          // The backbone and truth table share exactly the same row order.
          gnnDefTrackTable(static_cast<uint8_t>(origins[constituentIndex]));
          if constexpr (!std::is_void_v<JetGnnDefVertexTable>) {
            const int rank = vertexIndices[constituentIndex];
            gnnDefVertexTable(rank, useBeautyDecayChains && rank > 0 ? rankedHadronIds.at(rank - 1) : -1);
          }
        }
        gnnTrackIds.push_back(gnnTrackTable.lastIndex());
      }
      gnnTrackIndicesTable(gnnTrackIds);
    }
  }

  // PROCESS_SWITCH compiles both entry points for each task specialization,
  // including the disabled one. Their table-specific code needs compile-time guards.
  void processData(CollisionsData::iterator const& collision, AnalysisJets const& jets, JetTracksExt const& tracks)
  {
    if constexpr (!isMCD) {
      bool acceptedCollision = isAcceptedCollision(collision);
      fillTrackTables(jets, tracks, acceptedCollision, [](auto const&, std::vector<int>&, std::vector<int>&, std::vector<int32_t>&) {});
    }
  }
  PROCESS_SWITCH(JetGnnDefinitionTask, processData, "Produce GNN track indices for data jets", false);

  void processMcd(CollisionsMcd::iterator const& collision, AnalysisJets const& jets, JetTracksExt const& tracks, McCollisions const&, aod::JetParticles const& particles)
  {
    if constexpr (isMCD) {
      bool acceptedCollision = isAcceptedCollision(collision);
      fillTrackTables(jets, tracks, acceptedCollision, [&](auto const& jet, std::vector<int>& origins, std::vector<int>& vertexIndices, std::vector<int32_t>& rankedHadronIds) {
        if (!collision.has_mcCollision()) {
          origins.assign(jet.tracksIds().size(), 0);
          vertexIndices.assign(jet.tracksIds().size(), useBeautyDecayChains ? 0 : -1);
          return;
        }
        const auto mcCollision = collision.template mcCollision_as<McCollisions>();
        if (useBeautyDecayChains) {
          // Keep full-jet chain ranks when projecting onto GNN nodes. These
          // tables consume per-track labels only, so no pair labels are needed.
          jettaggingutilities::labelOpenBeautyDecayChains(mcCollision, jet.template tracks_as<JetTracksExt>(), particles, origins, vertexIndices, vtxRes, trackPtMin, &rankedHadronIds);
          return;
        }
        std::unordered_map<std::string, std::vector<int>> trackLabels{{"trkVtxIndex", {}}, {"trkOrigin", {}}};
        jettaggingutilities::vertexClustering(mcCollision, jet, tracks, particles, trackLabels, searchUpToQuark, vtxRes, trackPtMin);
        origins = std::move(trackLabels.at("trkOrigin"));
        vertexIndices = std::move(trackLabels.at("trkVtxIndex"));
      });
    }
  }
  PROCESS_SWITCH(JetGnnDefinitionTask, processMcd, "Produce GNN track indices, origin and vertex definitions for MC detector-level jets", false);
};

using JetGnnDefinitionData = JetGnnDefinitionTask<false, soa::Join<aod::BJetDataJets, aod::BJetDataConstituents>>;
using JetGnnDefinitionMcd = JetGnnDefinitionTask<true, soa::Join<aod::BJetMCDJets, aod::BJetMCDConstituents>, aod::ChargedMCDetectorLevelJetTrackOriginDef, aod::ChargedMCDetectorLevelJetVertexIndexDef>;

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{
#ifdef PWGJE_BJET_EWCS
    adaptAnalysisTask<BJetEwcsInputs>(cfgc, TaskName{"bjet-ewcs-inputs"}),
#endif
    adaptAnalysisTask<JetGnnDefinitionData>(
      cfgc, SetDefaultProcesses{}, TaskName{"jet-gnn-definition-data"}), // o2-linter: disable=name/o2-task (custom device name for templated task alias)
    adaptAnalysisTask<JetGnnDefinitionMcd>(
      cfgc, SetDefaultProcesses{}, TaskName{"jet-gnn-definition-mcd"})}; // o2-linter: disable=name/o2-task (custom device name for templated task alias)
}
