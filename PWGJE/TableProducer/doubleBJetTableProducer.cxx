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

#define PWGJE_BJET_NO_ML
#include "PWGJE/Core/BJetPartialReco.h"
#undef PWGJE_BJET_NO_ML
#include "PWGJE/Core/JetDerivedDataUtilities.h"
#include "PWGJE/Core/JetTaggingUtilities.h"
#include "PWGJE/DataModel/Jet.h"
#include "PWGJE/DataModel/JetReducedData.h"
#include "PWGJE/DataModel/JetSubtraction.h"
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
#include <type_traits>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace o2::aod
{
namespace dbjet
{
DECLARE_SOA_COLUMN(Pt, pt, float);
DECLARE_SOA_COLUMN(PtSub, ptSub, float);     //! Corrected jet pT. Equal to Pt for EWCS, otherwise Pt minus rho times jet area
DECLARE_SOA_COLUMN(Db, db, float);           //! Flavour discriminant from the GNN jet tag
DECLARE_SOA_COLUMN(MassSum, massSum, float); //! Sum of the individual masses of up to two highest-pT objects
DECLARE_SOA_COLUMN(RBB, rBB, float);
DECLARE_SOA_COLUMN(RadiusBB, radiusBB, float);
DECLARE_SOA_COLUMN(AT, aT, float);
DECLARE_SOA_COLUMN(ZBB, zBB, float);
DECLARE_SOA_COLUMN(KtBB, ktBB, float);
DECLARE_SOA_COLUMN(MBB, mBB, float);
DECLARE_SOA_COLUMN(LeadingMass, leadingMass, float);
DECLARE_SOA_COLUMN(SubleadingMass, subleadingMass, float);
DECLARE_SOA_COLUMN(LeadingPt, leadingPt, float);
DECLARE_SOA_COLUMN(ColourRing, colourRing, std::vector<float>); //! One entry per non-chain constituent in jet order
DECLARE_SOA_COLUMN(Eta, eta, float);
DECLARE_SOA_COLUMN(Phi, phi, float);
DECLARE_SOA_COLUMN(Mass, mass, float);
DECLARE_SOA_COLUMN(Radius, radius, uint8_t); //! Jet radius times 100
DECLARE_SOA_COLUMN(EventWeight, eventWeight, float);
DECLARE_SOA_COLUMN(SourceMcCollisionId, sourceMcCollisionId, int32_t);                      //! Input JMcCollisions row in this DF, -1 if unavailable
DECLARE_SOA_COLUMN(Flavour, flavour, int8_t);                                               //! JetTaggingSpecies from jet-hf-definition
DECLARE_SOA_COLUMN(NOpenB, nOpenB, int16_t);                                                //! Independent open-beauty chains associated to the MCP jet, -1 if unavailable
DECLARE_SOA_COLUMN(NChains, nChains, uint16_t);                                             //! All reco clusters or distinct truth beauty chains represented by charged constituents
DECLARE_SOA_COLUMN(InDecayChain, inDecayChain, bool);                                       //! Membership in any chain, including those outside the leading pair
DECLARE_SOA_COLUMN(TrackOrigin, trackOrigin, int8_t);                                       //! MC label from the GNN definition backbone, -1 for a track outside it
DECLARE_SOA_COLUMN(Charge, charge, int8_t);                                                 //! Reconstructed track charge sign
DECLARE_SOA_COLUMN(JetBeautyHadronPdgCodes, jetBeautyHadronPdgCodes, std::vector<int32_t>); //! Associated MCP hadrons in descending truth pT
DECLARE_SOA_COLUMN(JetHadronIndex, jetHadronIndex, int32_t);                                //! Jet-local index into dbHadronIds (particle) or jetBeautyHadronPdgCodes (chain), -1 if absent
DECLARE_SOA_COLUMN(LeadingHadronPdgCode, leadingHadronPdgCode, int32_t);                    //! Hadron of the leading object in the pair, 0 for an unmatched reco chain
DECLARE_SOA_COLUMN(SubleadingHadronPdgCode, subleadingHadronPdgCode, int32_t);
DECLARE_SOA_COLUMN(PdgCode, pdgCode, int32_t); //! Signed PDG code of the original open-beauty hadron
} // namespace dbjet

DECLARE_SOA_TABLE(DbDataJets, "AOD", "DBDATAJET", soa::Index<>, dbjet::Pt, dbjet::Eta, dbjet::Phi, dbjet::Mass, dbjet::Radius, dbjet::PtSub, dbjet::NChains, jetgnnscore::FlavourLogits, jetgnnscore::OpenBLogits);
DECLARE_SOA_TABLE(DbDataTracks, "AOD", "DBDATATRACK", soa::Index<>, dbjet::Pt, dbjet::Eta, dbjet::Phi, dbjet::InDecayChain, dbjet::Charge, jetgnnscore::TrackOriginLogits, jetgnnscore::TrackPidLogits);
DECLARE_SOA_TABLE(DbDataChains, "AOD", "DBDATACHAIN", soa::Index<>, dbjet::Pt, dbjet::Eta, dbjet::Phi, dbjet::Mass);
DECLARE_SOA_TABLE(DbRecoJets, "AOD", "DBRECOJET", soa::Index<>, dbjet::Pt, dbjet::Eta, dbjet::Phi, dbjet::Mass, dbjet::Radius, dbjet::PtSub, dbjet::EventWeight, dbjet::SourceMcCollisionId, dbjet::Flavour, dbjet::NOpenB, jettagging::flavourdef::LeadingBPairOrigin, dbjet::NChains, jetgnnscore::FlavourLogits, jetgnnscore::OpenBLogits);
DECLARE_SOA_TABLE(DbTruthJets, "AOD", "DBTRUTHJET", soa::Index<>, dbjet::Pt, dbjet::Eta, dbjet::Phi, dbjet::Mass, dbjet::Radius, dbjet::PtSub, dbjet::EventWeight, dbjet::SourceMcCollisionId, dbjet::Flavour, dbjet::NOpenB, jettagging::flavourdef::LeadingBPairOrigin, dbjet::NChains);
DECLARE_SOA_TABLE(DbTracks, "AOD", "DBTRACK", soa::Index<>, dbjet::Pt, dbjet::Eta, dbjet::Phi, dbjet::InDecayChain, dbjet::TrackOrigin, dbjet::Charge, jetgnnscore::TrackOriginLogits, jetgnnscore::TrackPidLogits);
DECLARE_SOA_TABLE(DbParticles, "AOD", "DBPARTICLE", soa::Index<>, dbjet::Pt, dbjet::Eta, dbjet::Phi, dbjet::Mass, dbjet::InDecayChain, dbjet::JetHadronIndex);
DECLARE_SOA_TABLE(DbChains, "AOD", "DBCHAIN", soa::Index<>, dbjet::Pt, dbjet::Eta, dbjet::Phi, dbjet::Mass, dbjet::PdgCode, dbjet::JetHadronIndex);
DECLARE_SOA_TABLE(DbHadrons, "AOD", "DBHADRON", soa::Index<>, dbjet::Pt, dbjet::Eta, dbjet::Phi, dbjet::Mass, dbjet::PdgCode);

DECLARE_SOA_TABLE(DbDataPairs, "AOD", "DBDATAPAIR", soa::Index<>, dbjet::Pt, dbjet::PtSub, dbjet::Radius, dbjet::NChains, jetgnnscore::NOpenBML, dbjet::Db, jetgnnscore::DoubleBScore, dbjet::RBB, dbjet::RadiusBB, dbjet::AT, dbjet::ZBB, dbjet::KtBB, dbjet::MBB, dbjet::LeadingMass, dbjet::SubleadingMass, dbjet::LeadingPt, dbjet::ColourRing);
DECLARE_SOA_TABLE(DbRecoPairs, "AOD", "DBRECOPAIR", soa::Index<>, dbjet::Pt, dbjet::PtSub, dbjet::Radius, dbjet::EventWeight, dbjet::SourceMcCollisionId, dbjet::Flavour, dbjet::NOpenB, jettagging::flavourdef::LeadingBPairOrigin, dbjet::NChains, jetgnnscore::NOpenBML, dbjet::Db, jetgnnscore::DoubleBScore, dbjet::RBB, dbjet::RadiusBB, dbjet::AT, dbjet::ZBB, dbjet::KtBB, dbjet::MBB, dbjet::LeadingMass, dbjet::SubleadingMass, dbjet::LeadingPt, dbjet::ColourRing, dbjet::LeadingHadronPdgCode, dbjet::SubleadingHadronPdgCode);
DECLARE_SOA_TABLE(DbTruthPairs, "AOD", "DBTRUTHPAIR", soa::Index<>, dbjet::Pt, dbjet::PtSub, dbjet::Radius, dbjet::EventWeight, dbjet::SourceMcCollisionId, dbjet::Flavour, dbjet::NOpenB, jettagging::flavourdef::LeadingBPairOrigin, dbjet::RBB, dbjet::RadiusBB, dbjet::AT, dbjet::ZBB, dbjet::KtBB, dbjet::MBB, dbjet::LeadingMass, dbjet::SubleadingMass, dbjet::LeadingPt, dbjet::ColourRing, dbjet::LeadingHadronPdgCode, dbjet::SubleadingHadronPdgCode);

DECLARE_SOA_TABLE(DbDataProds, "AOD", "DBDATAPROD", soa::Index<>, dbjet::Pt, dbjet::PtSub, dbjet::Radius, dbjet::NChains, jetgnnscore::NOpenBML, dbjet::Db, dbjet::MassSum);
DECLARE_SOA_TABLE(DbRecoProds, "AOD", "DBRECOPROD", soa::Index<>, dbjet::Pt, dbjet::PtSub, dbjet::Radius, dbjet::EventWeight, dbjet::SourceMcCollisionId, dbjet::Flavour, dbjet::NOpenB, jettagging::flavourdef::LeadingBPairOrigin, dbjet::NChains, jetgnnscore::NOpenBML, dbjet::Db, dbjet::MassSum);
DECLARE_SOA_TABLE(DbTruthProds, "AOD", "DBTRUTHPROD", soa::Index<>, dbjet::Pt, dbjet::PtSub, dbjet::Radius, dbjet::EventWeight, dbjet::SourceMcCollisionId, dbjet::Flavour, dbjet::NOpenB, jettagging::flavourdef::LeadingBPairOrigin, dbjet::MassSum);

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
DECLARE_SOA_INDEX_COLUMN(DbRecoPair, dbRecoPair);
DECLARE_SOA_INDEX_COLUMN(DbTruthPair, dbTruthPair);
DECLARE_SOA_INDEX_COLUMN(DbRecoProd, dbRecoProd);
DECLARE_SOA_INDEX_COLUMN(DbTruthProd, dbTruthProd);
} // namespace dbjet

// Chain and hadron lists are ordered by descending pT. Constituent-mode truth
// keeps every represented hadron so every beauty daughter can be linked.
DECLARE_SOA_TABLE(DbDataJetIndices, "AOD", "DBDATAJETIDX", dbjet::DbDataTrackIds, dbjet::DbDataChainIds);
DECLARE_SOA_TABLE(DbRecoJetIndices, "AOD", "DBRECOJETIDX", dbjet::DbTrackIds, dbjet::DbChainIds, dbjet::JetBeautyHadronPdgCodes);
DECLARE_SOA_TABLE(DbTruthJetIndices, "AOD", "DBTRUTHJETIDX", dbjet::DbParticleIds, dbjet::DbHadronIds);
DECLARE_SOA_TABLE(DbJetMatches, "AOD", "DBJETMATCH", dbjet::DbRecoJetId, dbjet::DbTruthJetId);
DECLARE_SOA_TABLE(DbPairMatches, "AOD", "DBPAIRMATCH", dbjet::DbRecoPairId, dbjet::DbTruthPairId);
DECLARE_SOA_TABLE(DbProdMatches, "AOD", "DBPRODMATCH", dbjet::DbRecoProdId, dbjet::DbTruthProdId);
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

using o2::analysis::bjet::FourVector;
namespace bbpair = o2::analysis::bjet::pair;

// Pair and inclusive tables have independent row numbers. A jet without a pair
// can still be matched in the inclusive sample.
struct JetRows {
  int32_t full = -1;
  int32_t pair = -1;
  int32_t prod = -1;
};

constexpr std::size_t PairSize = 2;

struct BeautyObject {
  FourVector momentum;
  int32_t pdgCode = 0;
  int32_t jetHadronIndex = -1;
};

// Source order breaks ties. Write real objects only, in leading/subleading order.
void sortByPt(std::vector<BeautyObject>& objects)
{
  std::stable_sort(objects.begin(), objects.end(), [](auto const& a, auto const& b) { return a.momentum.Pt() > b.momentum.Pt(); });
}

float massSum(std::vector<BeautyObject> const& objects)
{
  if (objects.empty()) {
    return 0.f;
  }
  return objects.front().momentum.M() + (objects.size() > 1 ? objects[1].momentum.M() : 0.);
}

std::vector<int32_t> writeObjects(std::vector<BeautyObject> const& objects, auto writeObject, bool keepAll = false)
{
  const auto end = keepAll ? objects.end() : objects.begin() + std::min(PairSize, objects.size());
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
  Produces<aod::DbDataPairs> dataPairs;
  Produces<aod::DbRecoPairs> recoPairs;
  Produces<aod::DbTruthPairs> truthPairs;
  Produces<aod::DbPairMatches> pairMatches;
  Produces<aod::DbDataProds> dataProds;
  Produces<aod::DbRecoProds> recoProds;
  Produces<aod::DbTruthProds> truthProds;
  Produces<aod::DbProdMatches> prodMatches;

  Configurable<bool> useDoubleBSlimTable{"useDoubleBSlimTable", false, "Write pair observables for jets with at least two clusters or beauty hadrons instead of full constituent tables"};
  Configurable<bool> useProductionSlimTable{"useProductionSlimTable", false, "Write inclusive jet production observables instead of full constituent tables"};

  Configurable<std::string> eventSelections{"eventSelections", "sel8", "Required reco collision selection bits"};
  Configurable<double> reductionFactor{"reductionFactor", 1., "Collision retention probability [0, 1], shared by reco and truth. Retained MC jet weights are divided by this probability"};
  Configurable<double> lfReductionFactor{"lfReductionFactor", 1., "Extra MC jet retention probability for lightflavour and none [0, 1]. Retained jets receive inverse-probability weights"};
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

  using DataCollisions = soa::Join<aod::JetCollisions, aod::BkgChargedRhos>;
  using MCDCollisions = soa::Join<aod::JetCollisionsMCD, aod::BkgChargedRhos>;
  using McCollisions = soa::Join<aod::JetMcCollisions, aod::BkgChargedMcRhos>;
  using DataJets = soa::Join<aod::ChargedJets, aod::ChargedJetConstituents, aod::ChargedJetGnnTrackIds, aod::ChargedJetTags, aod::ChargedJetOpenBTags, aod::ChargedJetDoubleBTags>;
  using DataRawJetLogits = soa::Join<aod::ChargedJetFlavourLogits, aod::ChargedJetOpenBLogits>;
  using MCDJets = soa::Join<aod::ChargedMCDetectorLevelJets, aod::ChargedMCDetectorLevelJetConstituents, aod::ChargedMCDetectorLevelJetsMatchedToChargedMCParticleLevelJets, aod::ChargedMCDetectorLevelJetFlavourDef, aod::ChargedMCDetectorLevelJetFlavourDefMultipleB, aod::ChargedMCDetectorLevelJetBeautyHadronIds, aod::ChargedMCDetectorLevelJetGnnTrackIds, aod::ChargedMCDetectorLevelJetTags, aod::ChargedMCDetectorLevelJetOpenBTags, aod::ChargedMCDetectorLevelJetDoubleBTags>;
  using MCPJets = soa::Join<aod::ChargedMCParticleLevelJets, aod::ChargedMCParticleLevelJetConstituents, aod::ChargedMCParticleLevelJetFlavourDef, aod::ChargedMCParticleLevelJetFlavourDefMultipleB>;
  // This positional extension and MCP constituents both call their physical index column fIndexArrayJMcParticles.
  using BeautyHadronIds = aod::ChargedMCParticleLevelJetBeautyHadronIds;
  using RecoClusters = aod::ChargedMCDetectorLevelJetDecayChainClusters;
  using GnnTracks = soa::Join<aod::ChargedMCDetectorLevelJetGnnTracks, aod::ChargedMCDetectorLevelJetTrackOriginDef>;
  // Keep raw tables separate from the backbone. PID logits can be empty even when origin logits are present.
  using RawJetLogits = soa::Join<aod::ChargedMCDetectorLevelJetFlavourLogits, aod::ChargedMCDetectorLevelJetOpenBLogits>;
  using RawTrackLogits = aod::ChargedMCDetectorLevelJetTrackOriginLogits;

  PresliceOptional<aod::ChargedJetDecayChainClusters> dataClustersPerJet = aod::jetdecaychain::jetId;
  PresliceOptional<RecoClusters> clustersPerJet = aod::jetdecaychain::mcdJetId;
  PresliceOptional<MCPJets> jetsPerMcCollision = aod::jet::mcCollisionId;

  // Both processes address the same truth rows, including jets matched from split collisions.
  std::unordered_map<int64_t, JetRows> truthJetRows;
  uint64_t dataframeSeed = 0;

  jettaggingutilities::JetParticleMomenta<aod::BJetUsesEwcs> particleMomenta;
#ifdef PWGJE_BJET_EWCS
  void process(aod::JMcParticleSubs const& subs)
  {
    particleMomenta.load(subs);
  }
#endif

  void init(InitContext const&)
  {
    if (!std::isfinite(reductionFactor.value) || reductionFactor.value < 0. || reductionFactor.value > 1.) {
      throw std::invalid_argument("reductionFactor must be in [0, 1]");
    }
    if (!std::isfinite(lfReductionFactor.value) || lfReductionFactor.value < 0. || lfReductionFactor.value > 1.) {
      throw std::invalid_argument("lfReductionFactor must be in [0, 1]");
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

  static bool isLightJet(auto const& jet)
  {
    return jet.origin() == JetTaggingSpecies::lightflavour || jet.origin() == JetTaggingSpecies::none;
  }

  // Use a separate stream from collision reduction. A geometric match and all
  // its split-collision copies use the MCP jet row. Unmatched MCD rows use odd keys.
  bool keepLightJet(uint64_t index, bool unmatched = false) const
  {
    const uint64_t key = (index << 1) | static_cast<uint64_t>(unmatched);
    const double draw = static_cast<double>(splitMix64(splitMix64(dataframeSeed) ^ key) >> 11) * 0x1.0p-53;
    return draw < lfReductionFactor.value;
  }

  bool keepDetectorJet(auto const& jet, int32_t mcCollisionId) const
  {
    if (lfReductionFactor.value == 1. || !isLightJet(jet)) {
      return true;
    }
    if (mcCollisionId >= 0) {
      for (auto const& match : jet.template matchedJetGeo_as<MCPJets>()) {
        if (match.mcCollisionId() == mcCollisionId && match.r() == jet.r()) {
          return keepLightJet(match.globalIndex());
        }
      }
    }
    return keepLightJet(jet.globalIndex(), true);
  }

  // Called only after selection, so zero retention never divides by zero.
  float jetWeight(auto const& jet, float weight) const
  {
    const double retention = reductionFactor.value * (isLightJet(jet) ? lfReductionFactor.value : 1.);
    return weight / retention;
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
    for (auto const& track : jet.template tracks_as<aod::BJetInputTracks>()) {
      if (selectedTrack(track) && ++nTracks >= nTracksMin.value) {
        return true;
      }
    }
    return false;
  }

  // Keep the same pair definitions as double-b-jet-gnn. No scalar reduction
  // of the colour ring: the histogram has one entry per emission probe.
  template <typename Tracks>
  int32_t writePair(auto& table, auto const& jet, float ptSub, std::vector<BeautyObject> const& objects, auto isProbe, auto... metadata)
  {
    if (objects.size() < PairSize) {
      return -1;
    }
    const auto& first = objects[0].momentum;
    const auto& second = objects[1].momentum;
    const auto pair = bbpair::observables(jet, first, second);
    std::vector<float> rings;
    if (pair.separation > 0.) {
      for (auto const& probe : jet.template tracks_as<Tracks>()) {
        if (!isProbe(probe)) {
          continue;
        }
        const auto& momentum = [&]() -> auto const& {
          if constexpr (std::is_same_v<Tracks, aod::JMcParticles>) {
            return particleMomenta(probe);
          } else {
            return probe;
          }
        }();
        const double ring = bbpair::colourRing(first, second, pair.separation * pair.separation, momentum);
        if (std::isfinite(ring)) {
          rings.push_back(ring);
        }
      }
    }
    auto write = [&](auto... codes) {
      table(jet.pt(), ptSub, checkedInteger<uint8_t>(jet.r()), metadata..., pair.separation, pair.radius, pair.asymmetry, pair.z, pair.kt, pair.mass, pair.leadingMass, pair.subleadingMass, first.Pt(), rings, codes...);
    };
    if constexpr (requires { jet.nOpenB(); }) {
      write(objects[0].pdgCode, objects[1].pdgCode);
    } else {
      write();
    }
    return checkedInteger<int32_t>(table.lastIndex());
  }

  JetRows writeTruthJet(MCPJets::iterator const& jet, McCollisions::iterator const& mcCollision, aod::JMcParticles const& mcParticles, BeautyHadronIds const& beautyIds)
  {
    if (auto it = truthJetRows.find(jet.globalIndex()); it != truthJetRows.end()) {
      return it->second;
    }

    if (lfReductionFactor.value < 1. && isLightJet(jet) && !keepLightJet(jet.globalIndex())) {
      return {};
    }
    const auto associated = beautyIds.rawIteratorAt(jet.globalIndex() - beautyIds.offset());
    std::vector<BeautyObject> beautyHadrons;
    for (auto const& hadron : associated.beautyHadrons_as<aod::JMcParticles>()) {
      beautyHadrons.push_back({{hadron.px(), hadron.py(), hadron.pz(), hadron.e()}, hadron.pdgCode()});
    }
    // jet-hf-definition already orders these by pT for the leading-pair label.
    const auto radius = checkedInteger<uint8_t>(jet.r());
    const auto nOpenB = checkedInteger<int16_t>(jet.nOpenB());
    const float weight = jetWeight(jet, mcCollision.weight());
    const float ptSub = aod::BJetUsesEwcs ? jet.pt() : jet.pt() - mcCollision.rho() * jet.area();
    JetRows rows;
    if (useProductionSlimTable || useDoubleBSlimTable) {
      // The hadron list follows the nOpenB definition selected in jet-hf-definition.
      if (useProductionSlimTable) {
        truthProds(jet.pt(), ptSub, radius, weight, jet.mcCollisionId(), jet.origin(), nOpenB, jet.leadingBPairOrigin(), massSum(beautyHadrons));
        rows.prod = checkedInteger<int32_t>(truthProds.lastIndex());
      }
      if (useDoubleBSlimTable) {
        std::unordered_set<int64_t> lightAncestors;
        auto isProbe = [&](auto const& particle) {
          return jettaggingutilities::detail::findDecayChainAncestry(mcParticles, particle, lightAncestors).openBeautyHadronId < 0;
        };
        rows.pair = writePair<aod::JMcParticles>(truthPairs, jet, ptSub, beautyHadrons, isProbe, weight, jet.mcCollisionId(), jet.origin(), nOpenB, jet.leadingBPairOrigin());
      }
      truthJetRows.emplace(jet.globalIndex(), rows);
      return rows;
    }
    const auto hadronIds = writeObjects(beautyHadrons, [&](auto const& hadron) {
      auto const& p = hadron.momentum;
      hadrons(p.Pt(), p.Eta(), p.Phi(), p.M(), hadron.pdgCode);
      return hadrons.lastIndex(); }, jet.nOpenBFromConstituents());

    FourVector sum;
    std::vector<int32_t> particleIds;
    particleIds.reserve(jet.tracksIds().size());
    std::unordered_set<int64_t> lightAncestors, chainIds;
    std::unordered_map<int64_t, int64_t> quarkOrigins;
    for (auto const& particle : jet.tracks_as<aod::JMcParticles>()) {
      const auto ancestry = jettaggingutilities::detail::findDecayChainAncestry(mcParticles, particle, lightAncestors);
      const bool inChain = ancestry.openBeautyHadronId >= 0;
      int32_t jetHadronIndex = -1;
      if (inChain) {
        const auto parent = mcParticles.rawIteratorAt(ancestry.openBeautyHadronId - mcParticles.offset());
        const auto origin = jettaggingutilities::detail::openBeautyHadronOrigin<aod::JMcParticles>(parent, quarkOrigins);
        chainIds.insert(origin.chainId());
        jetHadronIndex = jettaggingutilities::jetBeautyHadronIndex(associated.beautyHadronsIds(), origin.hadronId, mcParticles);
        if (jetHadronIndex >= static_cast<int32_t>(hadronIds.size())) {
          jetHadronIndex = -1;
        }
      }
      // Use the species mass used to cluster charged particle-level jets.
      const float mass = pdg->Mass(particle.pdgCode());
      const auto& p = particleMomenta(particle);
      sum += ROOT::Math::PtEtaPhiMVector(p.pt(), p.eta(), p.phi(), mass);
      particles(p.pt(), p.eta(), p.phi(), mass, inChain, jetHadronIndex);
      particleIds.push_back(checkedInteger<int32_t>(particles.lastIndex()));
    }
    truthJets(jet.pt(), jet.eta(), jet.phi(), sum.M(), radius, ptSub, weight, jet.mcCollisionId(), jet.origin(), nOpenB, jet.leadingBPairOrigin(), checkedInteger<uint16_t>(chainIds.size()));
    truthIndices(particleIds, hadronIds);
    rows.full = checkedInteger<int32_t>(truthJets.lastIndex());
    truthJetRows.emplace(jet.globalIndex(), rows);
    return rows;
  }

  template <bool isMCD, typename Nodes>
  JetRows writeRecoJet(auto const& jet, auto const& collision, auto const& jetClusters, Nodes const&, auto const& rawJets, auto const& rawTracks, auto const& rawPid, auto& chainTable, aod::JMcParticles const* mcParticles = nullptr)
  {
    std::unordered_set<int64_t> chainTracks;
    std::vector<BeautyObject> recoChains;
    for (auto const& cluster : jetClusters) {
      FourVector momentum;
      for (auto const& node : cluster.template tracksGnn_as<Nodes>()) {
        const auto track = node.template track_as<aod::BJetInputTracks>();
        if (!selectedTrack(track)) {
          continue;
        }
        if (!useProductionSlimTable || useDoubleBSlimTable) {
          chainTracks.insert(track.globalIndex());
        }
        momentum += ROOT::Math::PtEtaPhiMVector(track.pt(), track.eta(), track.phi(), constants::physics::MassPionCharged);
      }
      if (momentum.E() > 0.) {
        BeautyObject chain{momentum};
        if constexpr (isMCD) {
          const auto id = cluster.chainBeautyHadronId();
          if (id >= 0) {
            chain.pdgCode = mcParticles->rawIteratorAt(id - mcParticles->offset()).pdgCode();
            chain.jetHadronIndex = jettaggingutilities::jetBeautyHadronIndex(jet.beautyHadronsIds(), id, *mcParticles);
          }
        }
        recoChains.push_back(chain);
      }
    }
    sortByPt(recoChains);
    const float ptSub = aod::BJetUsesEwcs ? jet.pt() : jet.pt() - collision.rho() * jet.area();
    const auto radius = checkedInteger<uint8_t>(jet.r());
    const auto nChains = checkedInteger<uint16_t>(recoChains.size());
    JetRows rows;
    if (useProductionSlimTable || useDoubleBSlimTable) {
      auto writeSlim = [&](auto& prodTable, auto& pairTable, auto... metadata) {
        if (useProductionSlimTable) {
          prodTable(jet.pt(), ptSub, radius, metadata..., nChains, jet.nOpenBML(), jet.scoreML(), massSum(recoChains));
          rows.prod = checkedInteger<int32_t>(prodTable.lastIndex());
        }
        if (useDoubleBSlimTable) {
          auto isProbe = [&](auto const& track) { return selectedTrack(track) && !chainTracks.contains(track.globalIndex()); };
          rows.pair = writePair<aod::BJetInputTracks>(pairTable, jet, ptSub, recoChains, isProbe, metadata..., nChains, jet.nOpenBML(), jet.scoreML(), jet.doubleBScore());
        }
      };
      if constexpr (isMCD) {
        writeSlim(recoProds, recoPairs, jetWeight(jet, collision.weight()), collision.mcCollisionId(), jet.origin(), checkedInteger<int16_t>(jet.nOpenB()), jet.leadingBPairOrigin());
      } else {
        writeSlim(dataProds, dataPairs);
      }
      return rows;
    }
    const auto chainIds = writeObjects(recoChains, [&](auto const& chain) {
      auto const& p = chain.momentum;
      if constexpr (isMCD) {
        chainTable(p.Pt(), p.Eta(), p.Phi(), p.M(), chain.pdgCode, chain.jetHadronIndex);
      } else {
        chainTable(p.Pt(), p.Eta(), p.Phi(), p.M());
      }
      return chainTable.lastIndex();
    });

    // Track predictions and truth labels belong to (jet, track) pairs in model-node order.
    // Keep constituents outside the backbone, with no origin label or logits.
    struct TrackPrediction {
      int8_t origin = -1;
      const float* originLogits = aod::jetgnnscore::MissingTrackOriginLogits.data();
      const float* pidLogits = aod::jetgnnscore::MissingTrackPidLogits.data();
    };
    std::unordered_map<int32_t, TrackPrediction> predictions;
    for (auto const& node : jet.template tracksGnn_as<Nodes>()) {
      TrackPrediction prediction;
      if constexpr (isMCD) {
        prediction.origin = checkedInteger<int8_t>(node.origin());
      }
      if (rawTracks.size() != 0) {
        prediction.originLogits = std::data(rawTracks.rawIteratorAt(node.globalIndex() - rawTracks.offset()).trackOriginLogits());
      }
      if (rawPid.size() != 0) {
        prediction.pidLogits = std::data(rawPid.rawIteratorAt(node.globalIndex() - rawPid.offset()).trackPidLogits());
      }
      predictions.emplace(node.trackId(), prediction);
    }
    FourVector sum;
    std::vector<int32_t> trackIds;
    trackIds.reserve(jet.tracksIds().size());
    for (auto const& track : jet.template tracks_as<aod::BJetInputTracks>()) {
      if (!selectedTrack(track)) {
        continue;
      }
      sum += ROOT::Math::PtEtaPhiMVector(track.pt(), track.eta(), track.phi(), constants::physics::MassPionCharged);
      const auto it = predictions.find(track.globalIndex());
      const auto prediction = it == predictions.end() ? TrackPrediction{} : it->second;
      const bool inChain = chainTracks.contains(track.globalIndex());
      if constexpr (isMCD) {
        tracks(track.pt(), track.eta(), track.phi(), inChain, prediction.origin, track.sign(), prediction.originLogits, prediction.pidLogits);
        trackIds.push_back(checkedInteger<int32_t>(tracks.lastIndex()));
      } else {
        dataTracks(track.pt(), track.eta(), track.phi(), inChain, track.sign(), prediction.originLogits, prediction.pidLogits);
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
    if constexpr (isMCD) {
      recoJets(jet.pt(), jet.eta(), jet.phi(), sum.M(), radius, ptSub, jetWeight(jet, collision.weight()), collision.mcCollisionId(), jet.origin(), checkedInteger<int16_t>(jet.nOpenB()), jet.leadingBPairOrigin(), nChains, flavourLogits, openBLogits);
      std::vector<int32_t> jetCodes;
      for (auto id : jet.beautyHadronsIds()) {
        jetCodes.push_back(mcParticles->rawIteratorAt(id - mcParticles->offset()).pdgCode());
      }
      recoIndices(trackIds, chainIds, jetCodes);
      rows.full = checkedInteger<int32_t>(recoJets.lastIndex());
    } else {
      dataJets(jet.pt(), jet.eta(), jet.phi(), sum.M(), radius, ptSub, nChains, flavourLogits, openBLogits);
      dataIndices(trackIds, chainIds);
      rows.full = checkedInteger<int32_t>(dataJets.lastIndex());
    }
    return rows;
  }

  void processData(DataCollisions::iterator const& collision, DataJets const& jets, aod::BJetInputTracks const&, aod::ChargedJetGnnTracks const& nodes, aod::ChargedJetDecayChainClusters const& clusters, DataRawJetLogits const& rawJets, aod::ChargedJetTrackOriginLogits const& rawTracks, aod::ChargedJetTrackPidLogits const& rawPid)
  {
    if (!selectedReco(collision)) {
      return;
    }
    for (auto const& jet : jets) {
      if (selectedRecoJet(jet)) {
        writeRecoJet<false>(jet, collision, clusters.sliceBy(dataClustersPerJet, jet.globalIndex()), nodes, rawJets, rawTracks, rawPid, dataChains);
      }
    }
  }
  PROCESS_SWITCH(DoubleBJetTableProducer, processData, "Write selected data jets, tracks and reconstructed decay chains", false);

  void processMCD(MCDCollisions::iterator const& collision, MCDJets const& jets, MCPJets const&, BeautyHadronIds const& beautyIds, aod::BJetInputTracks const&, GnnTracks const& nodes, RecoClusters const& clusters, RawJetLogits const& rawJets, RawTrackLogits const& rawTracks, aod::ChargedMCDetectorLevelJetTrackPidLogits const& rawPid, aod::JMcParticles const& mcParticles, McCollisions const&)
  {
    if (!selectedReco(collision, collision.mcCollisionId())) {
      return;
    }
    for (auto const& jet : jets) {
      if (!selectedRecoJet(jet) || !keepDetectorJet(jet, collision.mcCollisionId())) {
        continue;
      }
      const auto reco = writeRecoJet<true>(jet, collision, clusters.sliceBy(clustersPerJet, jet.globalIndex()), nodes, rawJets, rawTracks, rawPid, chains, &mcParticles);
      if (!collision.has_mcCollision()) {
        continue;
      }
      const auto mcCollision = collision.mcCollision_as<McCollisions>();
      // Each upstream geometric match gets a row, including matches shared by split collisions.
      for (auto const& match : jet.matchedJetGeo_as<MCPJets>()) {
        if (match.mcCollisionId() == mcCollision.globalIndex() && match.r() == jet.r() && selectedJetEta(match)) {
          const auto truth = writeTruthJet(match, mcCollision, mcParticles, beautyIds);
          if (reco.full >= 0 && truth.full >= 0) {
            matches(reco.full, truth.full);
          }
          if (reco.prod >= 0 && truth.prod >= 0) {
            prodMatches(reco.prod, truth.prod);
          }
          if (reco.pair >= 0 && truth.pair >= 0) {
            pairMatches(reco.pair, truth.pair);
          }
        }
      }
    }
  }
  PROCESS_SWITCH(DoubleBJetTableProducer, processMCD, "Write selected detector jets and all their geometric matches", true);

  void processMCP(McCollisions const& mcCollisions, MCPJets const& jets, BeautyHadronIds const& beautyIds, aod::JetCollisionsMCD const& collisions, aod::JMcParticles const& mcParticles)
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
          writeTruthJet(jet, mcCollision, mcParticles, beautyIds);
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
