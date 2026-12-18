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

/// \file doubleBJetTableProducer.cxx
/// \brief Charged-jet detector response, beauty pairs and constituents for OmniFold.
///
/// \author Changhwan Choi <changhwan.choi@cern.ch>, Yonsei University

#include "PWGJE/Core/JetDerivedDataUtilities.h"
#include "PWGJE/Core/JetTaggingUtilities.h"
#include "PWGJE/DataModel/Jet.h"
#include "PWGJE/DataModel/JetReducedData.h"
#include "PWGJE/DataModel/JetTagging.h"

#include <CommonConstants/PhysicsConstants.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/InitContext.h>
#include <Framework/InputRecord.h>
#include <Framework/InputSpec.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/ProcessingContext.h>
#include <Framework/runDataProcessing.h>

#include <Math/Vector4D.h> // IWYU pragma: keep (Lorentz vector and coordinate definitions)
#include <Math/Vector4Dfwd.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace o2::aod
{
namespace dbjet
{
DECLARE_SOA_COLUMN(Pt, pt, float);
DECLARE_SOA_COLUMN(Eta, eta, float);
DECLARE_SOA_COLUMN(Phi, phi, float);
DECLARE_SOA_COLUMN(Mass, mass, float);
DECLARE_SOA_COLUMN(Radius, radius, uint8_t); //! Jet radius times 100
DECLARE_SOA_COLUMN(EventWeight, eventWeight, float);
DECLARE_SOA_COLUMN(SourceMcCollisionId, sourceMcCollisionId, int32_t); //! Input JMcCollisions row in this DF, -1 if unavailable
DECLARE_SOA_COLUMN(Flavour, flavour, int8_t);                          //! JetTaggingSpecies from jet-hf-definition
DECLARE_SOA_COLUMN(NOpenB, nOpenB, int16_t);                           //! Independent in-cone open-beauty hadrons, -1 if unavailable
DECLARE_SOA_COLUMN(NChains, nChains, uint16_t);                        //! All reco clusters or distinct truth beauty chains represented by charged constituents
DECLARE_SOA_COLUMN(InDecayChain, inDecayChain, bool);                  //! Membership in any chain, including those outside the leading pair
DECLARE_SOA_COLUMN(TrackOrigin, trackOrigin, int8_t);                  //! MC label from the GNN definition backbone, -1 for a track outside it
DECLARE_SOA_COLUMN(Charge, charge, int8_t);                            //! Reconstructed track charge sign
DECLARE_SOA_COLUMN(PdgCode, pdgCode, int32_t);                         //! Signed PDG code of the original open-beauty hadron
} // namespace dbjet

DECLARE_SOA_TABLE(DbDataJets, "AOD", "DBDATAJET", soa::Index<>, dbjet::Pt, dbjet::Eta, dbjet::Phi, dbjet::Mass, dbjet::Radius, dbjet::NChains, jetgnnscore::FlavourLogits, jetgnnscore::OpenBLogits);
DECLARE_SOA_TABLE(DbDataTracks, "AOD", "DBDATATRACK", soa::Index<>, dbjet::Pt, dbjet::Eta, dbjet::Phi, dbjet::InDecayChain, dbjet::Charge, jetgnnscore::TrackOriginLogits);
DECLARE_SOA_TABLE(DbDataChains, "AOD", "DBDATACHAIN", soa::Index<>, dbjet::Pt, dbjet::Eta, dbjet::Phi, dbjet::Mass);
DECLARE_SOA_TABLE(DbRecoJets, "AOD", "DBRECOJET", soa::Index<>, dbjet::Pt, dbjet::Eta, dbjet::Phi, dbjet::Mass, dbjet::Radius, dbjet::EventWeight, dbjet::SourceMcCollisionId, dbjet::Flavour, dbjet::NOpenB, dbjet::NChains, jetgnnscore::FlavourLogits, jetgnnscore::OpenBLogits);
DECLARE_SOA_TABLE(DbTruthJets, "AOD", "DBTRUTHJET", soa::Index<>, dbjet::Pt, dbjet::Eta, dbjet::Phi, dbjet::Mass, dbjet::Radius, dbjet::EventWeight, dbjet::SourceMcCollisionId, dbjet::Flavour, dbjet::NOpenB, dbjet::NChains);
DECLARE_SOA_TABLE(DbTracks, "AOD", "DBTRACK", soa::Index<>, dbjet::Pt, dbjet::Eta, dbjet::Phi, dbjet::InDecayChain, dbjet::TrackOrigin, dbjet::Charge, jetgnnscore::TrackOriginLogits);
DECLARE_SOA_TABLE(DbParticles, "AOD", "DBPARTICLE", soa::Index<>, dbjet::Pt, dbjet::Eta, dbjet::Phi, dbjet::Mass, dbjet::InDecayChain);
DECLARE_SOA_TABLE(DbChains, "AOD", "DBCHAIN", soa::Index<>, dbjet::Pt, dbjet::Eta, dbjet::Phi, dbjet::Mass);
DECLARE_SOA_TABLE(DbHadrons, "AOD", "DBHADRON", soa::Index<>, dbjet::Pt, dbjet::Eta, dbjet::Phi, dbjet::Mass, dbjet::PdgCode);

namespace dbjet
{
DECLARE_SOA_ARRAY_INDEX_COLUMN(DbDataTrack, dbDataTrack);
DECLARE_SOA_ARRAY_INDEX_COLUMN(DbDataChain, dbDataChain);
DECLARE_SOA_ARRAY_INDEX_COLUMN(DbTrack, dbTrack);
DECLARE_SOA_ARRAY_INDEX_COLUMN(DbParticle, dbParticle);
DECLARE_SOA_ARRAY_INDEX_COLUMN(DbChain, dbChain);
DECLARE_SOA_ARRAY_INDEX_COLUMN(DbHadron, dbHadron);
DECLARE_SOA_INDEX_COLUMN(DbRecoJet, dbRecoJet);
DECLARE_SOA_INDEX_COLUMN(DbTruthJet, dbTruthJet);
} // namespace dbjet

// One positional extension per jet. Chain and hadron lists contain at most two rows in descending pT.
DECLARE_SOA_TABLE(DbDataJetIndices, "AOD", "DBDATAJETIDX", dbjet::DbDataTrackIds, dbjet::DbDataChainIds);
DECLARE_SOA_TABLE(DbRecoJetIndices, "AOD", "DBRECOJETIDX", dbjet::DbTrackIds, dbjet::DbChainIds);
DECLARE_SOA_TABLE(DbTruthJetIndices, "AOD", "DBTRUTHJETIDX", dbjet::DbParticleIds, dbjet::DbHadronIds);
DECLARE_SOA_TABLE(DbJetMatches, "AOD", "DBJETMATCH", dbjet::DbRecoJetId, dbjet::DbTruthJetId);
} // namespace o2::aod

using namespace o2;
using namespace o2::framework;

namespace
{
// SplitMix64 gives a reproducible uniform draw without process-local RNG state.
uint64_t splitMix64(uint64_t x)
{
  x += 0x9e3779b97f4a7c15ULL;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}

// Reject out-of-range values instead of wrapping multiplicities or references.
template <typename T>
T checkedInteger(auto value)
{
  if (!std::in_range<T>(value)) {
    throw std::overflow_error("Value outside the double-b jet table column range");
  }
  return static_cast<T>(value);
}

using FourVector = ROOT::Math::PxPyPzEVector;

struct BeautyObject {
  FourVector momentum;
  int32_t pdgCode = 0;
};

// Source order breaks ties. Write real objects only, in leading/subleading order.
std::vector<int32_t> writeLeadingPair(std::vector<BeautyObject>& objects, auto writeObject)
{
  const auto end = objects.begin() + std::min<std::size_t>(2, objects.size());
  std::stable_sort(objects.begin(), objects.end(), [](auto const& a, auto const& b) { return a.momentum.Pt() > b.momentum.Pt(); });
  std::vector<int32_t> rows;
  for (auto it = objects.begin(); it != end; ++it) {
    rows.push_back(checkedInteger<int32_t>(writeObject(*it)));
  }
  return rows;
}
} // namespace

struct DoubleBJetTableProducer {
  Produces<aod::DbDataJets> dataJets;
  Produces<aod::DbDataTracks> dataTracks;
  Produces<aod::DbDataChains> dataChains;
  Produces<aod::DbDataJetIndices> dataIndices;
  Produces<aod::DbRecoJets> recoJets;
  Produces<aod::DbTruthJets> truthJets;
  Produces<aod::DbTracks> tracks;
  Produces<aod::DbParticles> particles;
  Produces<aod::DbChains> chains;
  Produces<aod::DbHadrons> hadrons;
  Produces<aod::DbRecoJetIndices> recoIndices;
  Produces<aod::DbTruthJetIndices> truthIndices;
  Produces<aod::DbJetMatches> matches;

  Configurable<std::string> eventSelections{"eventSelections", "sel8", "Required reco collision selection bits"};
  Configurable<double> reductionFactor{"reductionFactor", 1., "Fraction of selected collisions to retain [0, 1], sampled jointly for reco and truth"};
  Configurable<float> vertexZCut{"vertexZCut", 10.f, "Maximum absolute reconstructed collision vertex z (cm)"};
  Configurable<float> jetPtMin{"jetPtMin", 5.f, "Inclusive lower reco jet pT (GeV/c)"};
  Configurable<float> jetPtMax{"jetPtMax", 1000.f, "Exclusive upper reco jet pT (GeV/c)"};
  Configurable<float> jetEtaMin{"jetEtaMin", -0.9f, "Lower constituent acceptance edge for reco and truth jet axes (eta > jetEtaMin + R)"};
  Configurable<float> jetEtaMax{"jetEtaMax", 0.9f, "Upper constituent acceptance edge for reco and truth jet axes (eta < jetEtaMax - R)"};
  Configurable<unsigned int> nTracksMin{"nTracksMin", 2, "Inclusive minimum number of selected constituent tracks per detector-level jet"};
  Configurable<float> trackPtMin{"trackPtMin", 0.15f, "Inclusive lower reco constituent pT (GeV/c)"};
  Configurable<float> trackPtMax{"trackPtMax", 100.f, "Exclusive upper reco constituent pT (GeV/c)"};
  Service<o2::framework::O2DatabasePDG> pdg{};
  std::vector<int> eventSelectionBits;

  using DataJets = soa::Join<aod::ChargedJets, aod::ChargedJetConstituents, aod::ChargedJetGnnTrackIds>;
  using DataRawJetLogits = soa::Join<aod::ChargedJetFlavourLogits, aod::ChargedJetOpenBLogits>;
  using MCDJets = soa::Join<aod::ChargedMCDetectorLevelJets, aod::ChargedMCDetectorLevelJetConstituents, aod::ChargedMCDetectorLevelJetsMatchedToChargedMCParticleLevelJets, aod::ChargedMCDetectorLevelJetFlavourDef, aod::ChargedMCDetectorLevelJetFlavourDefMultipleB, aod::ChargedMCDetectorLevelJetGnnTrackIds>;
  using MCPJets = soa::Join<aod::ChargedMCParticleLevelJets, aod::ChargedMCParticleLevelJetConstituents, aod::ChargedMCParticleLevelJetFlavourDef, aod::ChargedMCParticleLevelJetFlavourDefMultipleB>;
  // This positional extension and MCP constituents both call their physical index column fIndexArrayJMcParticles.
  using BeautyHadronIds = aod::ChargedMCParticleLevelJetBeautyHadronIds;
  using RecoClusters = aod::ChargedMCDetectorLevelJetDecayChainClusters;
  using GnnTracks = soa::Join<aod::ChargedMCDetectorLevelJetGnnTracks, aod::ChargedMCDetectorLevelJetTrackOriginDef>;
  // Optional extensions are empty with useRawLogits off. Keep them separate from the backbone.
  using RawJetLogits = soa::Join<aod::ChargedMCDetectorLevelJetFlavourLogits, aod::ChargedMCDetectorLevelJetOpenBLogits>;
  using RawTrackLogits = aod::ChargedMCDetectorLevelJetTrackOriginLogits;

  PresliceOptional<aod::ChargedJetDecayChainClusters> dataClustersPerJet = aod::jetdecaychain::jetId;
  PresliceOptional<RecoClusters> clustersPerJet = aod::jetdecaychain::mcdJetId;
  PresliceOptional<MCPJets> jetsPerMcCollision = aod::jet::mcCollisionId;

  // Both processes address the same truth rows, including jets matched from split collisions.
  std::unordered_map<int64_t, int32_t> truthJetRows;
  uint64_t dataframeSeed = 0;

  void init(InitContext const&)
  {
    if (!std::isfinite(reductionFactor.value) || reductionFactor.value < 0. || reductionFactor.value > 1.) {
      throw std::invalid_argument("reductionFactor must be in [0, 1]");
    }
    eventSelectionBits = jetderiveddatautilities::initialiseEventSelectionBits(eventSelections);
  }

  void run(ProcessingContext& pc)
  {
    truthJetRows.clear(); // Input and output indices restart for each dataframe.
    dataframeSeed = splitMix64(pc.inputs().get<uint64_t>("tfn"));
  }

  bool selectedReco(auto const& collision, int32_t mcCollisionId = -1) const
  {
    if (!(std::abs(collision.posZ()) < vertexZCut.value && jetderiveddatautilities::selectCollision(collision, eventSelectionBits, false, false))) {
      return false;
    }
    if (reductionFactor.value == 1.) {
      return true;
    }
    // Split reco collisions share their MC key. Reserve odd keys for data and unlabelled reco collisions.
    const bool hasMC = mcCollisionId >= 0;
    const uint64_t id = hasMC ? mcCollisionId : collision.globalIndex();
    const uint64_t key = (id << 1) | static_cast<uint64_t>(!hasMC);
    const double draw = static_cast<double>(splitMix64(dataframeSeed ^ key) >> 11) * 0x1.0p-53;
    return draw < reductionFactor.value;
  }

  bool selectedJetEta(auto const& jet) const
  {
    const float radius = jet.r() / 100.f;
    return jet.eta() > jetEtaMin.value + radius && jet.eta() < jetEtaMax.value - radius;
  }

  bool selectedTrack(auto const& track) const
  {
    return track.pt() >= trackPtMin.value && track.pt() < trackPtMax.value;
  }

  bool selectedRecoJet(auto const& jet) const
  {
    if (!(jet.pt() >= jetPtMin.value && jet.pt() < jetPtMax.value && selectedJetEta(jet))) {
      return false;
    }
    if (nTracksMin.value == 0) {
      return true;
    }
    unsigned int nTracks = 0;
    for (auto const& track : jet.template tracks_as<aod::JetTracks>()) {
      if (selectedTrack(track) && ++nTracks >= nTracksMin.value) {
        return true;
      }
    }
    return false;
  }

  int32_t writeTruthJet(MCPJets::iterator const& jet, float weight, aod::JMcParticles const& mcParticles, BeautyHadronIds const& beautyIds)
  {
    if (auto it = truthJetRows.find(jet.globalIndex()); it != truthJetRows.end()) {
      return it->second;
    }

    std::vector<BeautyObject> beautyHadrons;
    for (auto const& hadron : beautyIds.rawIteratorAt(jet.globalIndex() - beautyIds.offset()).beautyHadrons_as<aod::JMcParticles>()) {
      beautyHadrons.push_back({{hadron.px(), hadron.py(), hadron.pz(), hadron.e()}, hadron.pdgCode()});
    }
    const auto hadronIds = writeLeadingPair(beautyHadrons, [&](auto const& hadron) {
      auto const& p = hadron.momentum;
      hadrons(p.Pt(), p.Eta(), p.Phi(), p.M(), hadron.pdgCode);
      return hadrons.lastIndex();
    });

    FourVector sum;
    std::vector<int32_t> particleIds;
    particleIds.reserve(jet.tracksIds().size());
    std::unordered_set<int64_t> lightAncestors, chainIds;
    std::unordered_map<int64_t, int64_t> quarkOrigins;
    for (auto const& particle : jet.tracks_as<aod::JMcParticles>()) {
      const auto ancestry = jettaggingutilities::detail::findDecayChainAncestry(mcParticles, particle, lightAncestors);
      const bool inChain = ancestry.openBeautyHadronId >= 0;
      if (inChain) {
        const auto parent = mcParticles.rawIteratorAt(ancestry.openBeautyHadronId - mcParticles.offset());
        chainIds.insert(jettaggingutilities::detail::openBeautyHadronOrigin<aod::JMcParticles>(parent, quarkOrigins).chainId());
      }
      // Use the species mass used to cluster charged particle-level jets.
      const float mass = pdg->Mass(particle.pdgCode());
      sum += ROOT::Math::PtEtaPhiMVector(particle.pt(), particle.eta(), particle.phi(), mass);
      particles(particle.pt(), particle.eta(), particle.phi(), mass, inChain);
      particleIds.push_back(checkedInteger<int32_t>(particles.lastIndex()));
    }
    truthJets(jet.pt(), jet.eta(), jet.phi(), sum.M(), checkedInteger<uint8_t>(jet.r()), weight, jet.mcCollisionId(), jet.origin(), checkedInteger<int16_t>(jet.nOpenB()), checkedInteger<uint16_t>(chainIds.size()));
    truthIndices(particleIds, hadronIds);
    const auto row = checkedInteger<int32_t>(truthJets.lastIndex());
    truthJetRows.emplace(jet.globalIndex(), row);
    return row;
  }

  template <bool isMCD, typename Nodes>
  int32_t writeRecoJet(auto const& jet, auto const& collision, auto const& jetClusters, Nodes const&, auto const& rawJets, auto const& rawTracks, auto& chainTable)
  {
    std::unordered_set<int64_t> chainTracks;
    std::vector<BeautyObject> recoChains;
    for (auto const& cluster : jetClusters) {
      FourVector momentum;
      for (auto const& node : cluster.template tracksGnn_as<Nodes>()) {
        const auto track = node.template track_as<aod::JetTracks>();
        if (!selectedTrack(track)) {
          continue;
        }
        chainTracks.insert(track.globalIndex());
        momentum += ROOT::Math::PtEtaPhiMVector(track.pt(), track.eta(), track.phi(), constants::physics::MassPionCharged);
      }
      if (momentum.E() > 0.) {
        recoChains.push_back({momentum});
      }
    }
    const auto chainIds = writeLeadingPair(recoChains, [&](auto const& chain) {
      auto const& p = chain.momentum;
      chainTable(p.Pt(), p.Eta(), p.Phi(), p.M());
      return chainTable.lastIndex();
    });

    // Track predictions and truth labels belong to (jet, track) pairs in model-node order.
    // Keep constituents outside the backbone, with no origin label or logits.
    struct TrackPrediction {
      int8_t origin = -1;
      const float* logits = aod::jetgnnscore::MissingTrackOriginLogits.data();
    };
    std::unordered_map<int32_t, TrackPrediction> predictions;
    for (auto const& node : jet.template tracksGnn_as<Nodes>()) {
      TrackPrediction prediction;
      if constexpr (isMCD) {
        prediction.origin = checkedInteger<int8_t>(node.origin());
      }
      if (rawTracks.size() != 0) {
        prediction.logits = std::data(rawTracks.rawIteratorAt(node.globalIndex() - rawTracks.offset()).trackOriginLogits());
      }
      predictions.emplace(node.trackId(), prediction);
    }
    FourVector sum;
    std::vector<int32_t> trackIds;
    trackIds.reserve(jet.tracksIds().size());
    for (auto const& track : jet.template tracks_as<aod::JetTracks>()) {
      if (!selectedTrack(track)) {
        continue;
      }
      sum += ROOT::Math::PtEtaPhiMVector(track.pt(), track.eta(), track.phi(), constants::physics::MassPionCharged);
      const auto it = predictions.find(track.globalIndex());
      const auto prediction = it == predictions.end() ? TrackPrediction{} : it->second;
      const bool inChain = chainTracks.contains(track.globalIndex());
      if constexpr (isMCD) {
        tracks(track.pt(), track.eta(), track.phi(), inChain, prediction.origin, track.sign(), prediction.logits);
        trackIds.push_back(checkedInteger<int32_t>(tracks.lastIndex()));
      } else {
        dataTracks(track.pt(), track.eta(), track.phi(), inChain, track.sign(), prediction.logits);
        trackIds.push_back(checkedInteger<int32_t>(dataTracks.lastIndex()));
      }
    }
    const float* flavourLogits = aod::jetgnnscore::MissingFlavourLogits.data();
    const float* openBLogits = aod::jetgnnscore::MissingOpenBLogits.data();
    if (rawJets.size() != 0) {
      const auto prediction = rawJets.rawIteratorAt(jet.globalIndex() - rawJets.offset());
      flavourLogits = std::data(prediction.flavourLogits());
      openBLogits = std::data(prediction.openBLogits());
    }
    const auto radius = checkedInteger<uint8_t>(jet.r());
    const auto nChains = checkedInteger<uint16_t>(recoChains.size());
    if constexpr (isMCD) {
      recoJets(jet.pt(), jet.eta(), jet.phi(), sum.M(), radius, collision.weight(), collision.mcCollisionId(), jet.origin(), checkedInteger<int16_t>(jet.nOpenB()), nChains, flavourLogits, openBLogits);
      recoIndices(trackIds, chainIds);
      return checkedInteger<int32_t>(recoJets.lastIndex());
    } else {
      dataJets(jet.pt(), jet.eta(), jet.phi(), sum.M(), radius, nChains, flavourLogits, openBLogits);
      dataIndices(trackIds, chainIds);
      return checkedInteger<int32_t>(dataJets.lastIndex());
    }
  }

  void processData(aod::JetCollision const& collision, DataJets const& jets, aod::JetTracks const&, aod::ChargedJetGnnTracks const& nodes, aod::ChargedJetDecayChainClusters const& clusters, DataRawJetLogits const& rawJets, aod::ChargedJetTrackOriginLogits const& rawTracks)
  {
    if (!selectedReco(collision)) {
      return;
    }
    for (auto const& jet : jets) {
      if (selectedRecoJet(jet)) {
        writeRecoJet<false>(jet, collision, clusters.sliceBy(dataClustersPerJet, jet.globalIndex()), nodes, rawJets, rawTracks, dataChains);
      }
    }
  }
  PROCESS_SWITCH(DoubleBJetTableProducer, processData, "Write selected data jets, tracks and reconstructed decay chains", false);

  void processMCD(aod::JetCollisionMCD const& collision, MCDJets const& jets, MCPJets const&, BeautyHadronIds const& beautyIds, aod::JetTracks const&, GnnTracks const& nodes, RecoClusters const& clusters, RawJetLogits const& rawJets, RawTrackLogits const& rawTracks, aod::JMcParticles const& mcParticles, aod::JetMcCollisions const&)
  {
    if (!selectedReco(collision, collision.mcCollisionId())) {
      return;
    }
    for (auto const& jet : jets) {
      if (!selectedRecoJet(jet)) {
        continue;
      }
      const auto row = writeRecoJet<true>(jet, collision, clusters.sliceBy(clustersPerJet, jet.globalIndex()), nodes, rawJets, rawTracks, chains);
      if (!collision.has_mcCollision()) {
        continue;
      }
      const auto mcCollision = collision.mcCollision_as<aod::JetMcCollisions>();
      // Each upstream geometric match gets a row, including matches shared by split collisions.
      for (auto const& match : jet.matchedJetGeo_as<MCPJets>()) {
        if (match.mcCollisionId() == mcCollision.globalIndex() && match.r() == jet.r() && selectedJetEta(match)) {
          matches(row, writeTruthJet(match, mcCollision.weight(), mcParticles, beautyIds));
        }
      }
    }
  }
  PROCESS_SWITCH(DoubleBJetTableProducer, processMCD, "Write selected detector jets and all their geometric matches", true);

  void processMCP(aod::JetMcCollisions const& mcCollisions, MCPJets const& jets, BeautyHadronIds const& beautyIds, aod::JetCollisionsMCD const& collisions, aod::JMcParticles const& mcParticles)
  {
    std::unordered_set<int64_t> selectedMcCollisions;
    for (auto const& collision : collisions) {
      if (collision.has_mcCollision() && selectedReco(collision, collision.mcCollisionId())) {
        selectedMcCollisions.insert(collision.mcCollisionId());
      }
    }
    for (auto const& mcCollision : mcCollisions) {
      if (!selectedMcCollisions.contains(mcCollision.globalIndex())) {
        continue;
      }
      for (auto const& jet : jets.sliceBy(jetsPerMcCollision, mcCollision.globalIndex())) {
        if (selectedJetEta(jet)) {
          writeTruthJet(jet, mcCollision.weight(), mcParticles, beautyIds);
        }
      }
    }
  }
  PROCESS_SWITCH(DoubleBJetTableProducer, processMCP, "Write fiducial particle jets with a selected reconstructed collision", true);
};

WorkflowSpec defineDataProcessing(ConfigContext const& context)
{
  auto producer = adaptAnalysisTask<DoubleBJetTableProducer>(context);
  producer.inputs.emplace_back(InputSpec{"tfn", "TFN", "TFNumber"});
  return WorkflowSpec{std::move(producer)};
}
