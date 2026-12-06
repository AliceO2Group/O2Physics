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
#include "PWGJE/DataModel/Jet.h"
#include "PWGJE/DataModel/JetReducedData.h"
#include "PWGJE/DataModel/JetTagging.h"

#include <Framework/ASoA.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/runDataProcessing.h>

#include <cmath>
#include <cstdint>
#include <iterator>
#include <optional>
#include <string>
#include <unordered_set>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;

struct DoubleBJetGnn {
  HistogramRegistry registry{"histograms"};

  Configurable<float> vertexZCut{"vertexZCut", 10.f, "Accepted z-vertex range"};
  Configurable<std::string> eventSelections{"eventSelections", "sel8", "choose event selection"};
  Configurable<bool> useEventWeight{"useEventWeight", true, "Flag whether to scale histograms with the event weight"};
  Configurable<int> trainingDatasetRatioParam{"trainingDatasetRatioParam", 0, "Parameter for splitting training/evaluation datasets by collisionId"};

  Configurable<std::string> trackSelections{"trackSelections", "QualityTracks", "set track selections"};
  Configurable<float> trackPtMin{"trackPtMin", 0.15, "minimum track pT"};
  Configurable<float> trackPtMax{"trackPtMax", 1000.0, "maximum track pT"};
  Configurable<float> trackEtaMin{"trackEtaMin", -0.9, "minimum track eta"};
  Configurable<float> trackEtaMax{"trackEtaMax", 0.9, "maximum track eta"};
  Configurable<float> trackPtMinGnn{"trackPtMinGnn", 0.15, "minimum track pT for GNN inputs"};
  Configurable<float> maxIPxy{"maxIPxy", 10, "maximum track DCA in xy plane"};
  Configurable<float> maxIPz{"maxIPz", 10, "maximum track DCA in z direction"};

  Configurable<int> jetPtNbins{"jetPtNbins", 300, "number of bins for jet pT"};
  Configurable<float> jetPtMin{"jetPtMin", 0.f, "minimum jet pT"};
  Configurable<float> jetPtMax{"jetPtMax", 300.f, "maximum jet pT"};
  Configurable<float> jetEtaMin{"jetEtaMin", -0.9, "minimum jet pseudorapidity"};
  Configurable<float> jetEtaMax{"jetEtaMax", 0.9, "maximum jet pseudorapidity"};
  Configurable<float> leadingConstituentPtMin{"leadingConstituentPtMin", -99.f, "minimum pT selection on jet constituent"};
  Configurable<float> leadingConstituentPtMax{"leadingConstituentPtMax", 9999.f, "maximum pT selection on jet constituent"};
  Configurable<float> jetAreaFractionMin{"jetAreaFractionMin", -99.f, "used to make a cut on the jet areas"};
  Configurable<float> doubleBScoreMin{"doubleBScoreMin", 0.5f, "Minimum double-b GNN probability for reconstructed candidates"};

  Filter collisionFilter = nabs(aod::jcollision::posZ) < vertexZCut;
  Filter jetFilter = (aod::jet::pt >= jetPtMin && aod::jet::pt < jetPtMax && aod::jet::eta < jetEtaMax - aod::jet::r / 100.f && aod::jet::eta > jetEtaMin + aod::jet::r / 100.f);

  using FilteredCollisionsData = soa::Filtered<aod::JetCollisions>;
  using FilteredCollisionsMCD = soa::Filtered<soa::Join<aod::JetCollisionsMCD, aod::JCollisionPIs, aod::JCollisionOutliers>>;
  using FilteredDataJets = soa::Filtered<soa::Join<aod::ChargedJets, aod::ChargedJetConstituents, aod::ChargedJetGnnTrackIds, aod::ChargedJetDoubleBTags>>;
  using FilteredMCDJets = soa::Filtered<soa::Join<aod::ChargedMCDetectorLevelJets, aod::ChargedMCDetectorLevelJetConstituents, aod::ChargedMCDetectorLevelJetsMatchedToChargedMCParticleLevelJets, aod::ChargedMCDetectorLevelJetFlavourDef, aod::ChargedMCDetectorLevelJetFlavourDefMultipleB, aod::ChargedMCDetectorLevelJetGnnTrackIds>>;
  using FilteredRecoJets = soa::Filtered<soa::Join<aod::ChargedMCDetectorLevelJets, aod::ChargedMCDetectorLevelJetConstituents, aod::ChargedMCDetectorLevelJetsMatchedToChargedMCParticleLevelJets, aod::ChargedMCDetectorLevelJetGnnTrackIds, aod::ChargedMCDetectorLevelJetDoubleBTags>>;
  using MCPJets = soa::Join<aod::ChargedMCParticleLevelJets, aod::ChargedMCParticleLevelJetBeautyHadronIds>;
  using McCollisions = soa::Join<aod::JetMcCollisions, aod::JMcCollisionOutliers>;
  using TracksMCD = soa::Join<aod::JetTracksMCD, aod::JTrackExtras>;
  using GnnTracks = soa::Join<aod::ChargedMCDetectorLevelJetGnnTracks, aod::ChargedMCDetectorLevelJetVertexIndexDef>;
  using RecoTracks = soa::Join<aod::JetTracks, aod::JTrackExtras>;
  using DataGnnTracks = soa::Join<aod::ChargedJetGnnTracks, aod::ChargedJetGnnTrackOriginTags>;
  using RecoGnnTracks = soa::Join<aod::ChargedMCDetectorLevelJetGnnTracks, aod::ChargedMCDetectorLevelJetGnnTrackOriginTags>;

  std::vector<int> eventSelectionBits;
  int trackSelectionBits{};

  void init(InitContext const&)
  {
    eventSelectionBits = jetderiveddatautilities::initialiseEventSelectionBits(eventSelections);
    trackSelectionBits = jetderiveddatautilities::initialiseTrackSelection(trackSelections);

    const AxisSpec axisChainMass{240, 0., 12., "#it{m}_{B}^{partial} (GeV/#it{c}^{2})"};
    auto addMatchedMassHistograms = [&](std::string const& suffix) {
      registry.add("hadron/h_partialMass_track_meson" + suffix, "Pion-mass chains matched to truth beauty mesons", HistType::kTH1F, {axisChainMass}, true);
      registry.add("hadron/h_partialMass_track_baryon" + suffix, "Pion-mass chains matched to truth beauty baryons", HistType::kTH1F, {axisChainMass}, true);
    };
    if (doprocessMCTruth) {
      const AxisSpec axisJetPt{jetPtNbins, jetPtMin, jetPtMax, "#it{p}_{T, ch jet} (GeV/#it{c})"};
      const AxisSpec axisNOpenB{21, -0.5, 20.5, "Truth #it{N}_{open B}"};
      const AxisSpec axisNChains{21, -0.5, 20.5, "Pion-mass #it{N}_{decay chains}"};

      registry.add("b_multiplicity/h_jetpT_sb", "Single-b jets", HistType::kTH1F, {axisJetPt}, true);
      registry.add("b_multiplicity/h_jetpT_db", "Double-b jets", HistType::kTH1F, {axisJetPt}, true);
      registry.add("b_multiplicity/h_jetpT_xb", "Multiple-b jets", HistType::kTH1F, {axisJetPt}, true);
      registry.add("b_multiplicity/h2_nOpenB_nChains", "", HistType::kTH2F, {axisNOpenB, axisNChains}, true);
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

    const AxisSpec axisColorRing{200, 0., 10., "Jet color ring #it{O}"};
    if (doprocessMCTruth) {
      for (std::string const pair : {"_truth", "_track", "_charged"}) {
        for (auto origin : {"", "_gluon", "_singlet", "_other"}) {
          registry.add("double_b_radiation/h_colorRing" + pair + origin, "Truth-selected double-b jets", HistType::kTH1F, {axisColorRing}, true);
        }
      }
    }
    if (enableRecoHistograms) {
      registry.add("double_b_radiation/h_colorRing", "GNN-selected double-b candidates", HistType::kTH1F, {axisColorRing}, true);
    }
  }

  bool isAcceptedCollision(FilteredCollisionsMCD::iterator const& collision)
  {
    return jetderiveddatautilities::selectCollision(collision, eventSelectionBits) && !collision.isOutlier() &&
           (!collision.has_mcCollision() || !collision.mcCollision_as<McCollisions>().isOutlier()) &&
           (!trainingDatasetRatioParam || collision.collisionId() % trainingDatasetRatioParam != 0);
  }

  bool isAcceptedJetTrack(auto const& track)
  {
    return track.pt() >= trackPtMin && track.pt() < trackPtMax &&
           track.eta() > trackEtaMin && track.eta() < trackEtaMax &&
           jetderiveddatautilities::selectTrack(track, trackSelectionBits) &&
           jettaggingutilities::trackAcceptanceWithDca(track, maxIPxy, maxIPz);
  }

  bool isAcceptedTrack(auto const& track)
  {
    return track.pt() >= trackPtMinGnn && isAcceptedJetTrack(track);
  }

  bool isAcceptedRecoJet(auto const& jet)
  {
    const float score = jet.doubleBScore();
    return score >= 0.f && score <= 1.f && score >= doubleBScoreMin &&
           jettaggingutilities::jetAcceptanceWithAreaAndLeadingConstituentPt<RecoTracks>(jet, jetAreaFractionMin, leadingConstituentPtMin, leadingConstituentPtMax);
  }

  bool isAcceptedMcpJet(MCPJets::iterator const& jet, int64_t mcCollisionId)
  {
    return jet.mcCollisionId() == mcCollisionId && jet.pt() >= jetPtMin && jet.pt() < jetPtMax &&
           jet.eta() > jetEtaMin + jet.r() / 100.f && jet.eta() < jetEtaMax - jet.r() / 100.f;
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

  using BPairObservables = analysis::bjet::BPairObservables;
  using FourVector = analysis::bjet::FourVector;
  using BeautyPairOrigin = jettaggingutilities::BeautyPairOrigin;

  template <typename Tracks>
  void fillJetColorRing(auto const& jet, FourVector const& first, FourVector const& second, std::unordered_set<int64_t> const& usedTrackIds, auto fill)
  {
    const double separation = jetutilities::deltaR(first.Eta(), first.Phi(), second.Eta(), second.Phi());
    if (!(first.Pt() > 0. && second.Pt() > 0. && separation > 0. && std::isfinite(separation))) {
      return;
    }
    const double separationSquared = separation * separation;
    for (auto const& track : jet.template tracks_as<Tracks>()) {
      if (usedTrackIds.contains(track.globalIndex()) || !isAcceptedJetTrack(track) || !std::isfinite(track.phi())) {
        continue;
      }
      // Eq. (13) of arXiv:2006.10480, with each remaining track as the emission probe.
      const double firstDistance = jetutilities::deltaR(first.Eta(), first.Phi(), track.eta(), track.phi());
      const double secondDistance = jetutilities::deltaR(second.Eta(), second.Phi(), track.eta(), track.phi());
      const double ring = (firstDistance * firstDistance + secondDistance * secondDistance) / separationSquared;
      if (std::isfinite(ring)) {
        fill(ring);
      }
    }
  }

  void fillTruthColorRing(auto const& jet, FourVector const& first, FourVector const& second, std::unordered_set<int64_t> const& usedTrackIds, auto suffix, BeautyPairOrigin origin, double weight)
  {
    const auto name = HIST("double_b_radiation/h_colorRing") + suffix;
    fillJetColorRing<TracksMCD>(jet, first, second, usedTrackIds, [&](double ring) {
      registry.fill(name, ring, weight);
      switch (origin) {
        case BeautyPairOrigin::Gluon:
          registry.fill(name + HIST("_gluon"), ring, weight);
          break;
        case BeautyPairOrigin::Singlet:
          registry.fill(name + HIST("_singlet"), ring, weight);
          break;
        case BeautyPairOrigin::Other:
          registry.fill(name + HIST("_other"), ring, weight);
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
    const auto firstHadron = particles.rawIteratorAt(hadrons[0].particleId - particles.offset());
    const auto secondHadron = particles.rawIteratorAt(hadrons[1].particleId - particles.offset());
    const auto origin = jettaggingutilities::getBeautyPairOrigin(particles, firstHadron, secondHadron);
    fillTruthColorRing(jet, hadrons[0].momentum, hadrons[1].momentum, usedTrackIds, HIST("_truth"), origin, weight);

    std::optional<BPairObservables> pion;
    std::optional<BPairObservables> matched;
    // The observables are symmetric under interchange of the two chains.
    if (decayChains.size() == 2) {
      const auto& first = decayChains.begin()->second;
      const auto& second = std::next(decayChains.begin())->second;
      pion = analysis::bjet::getBPairObservables(first.pionTrackMomentum, second.pionTrackMomentum, jet.eta(), jet.phi());
      fillTruthColorRing(jet, first.pionTrackMomentum, second.pionTrackMomentum, usedTrackIds, HIST("_track"), origin, weight);
      if (!first.matchedParticleIds.empty() && !second.matchedParticleIds.empty()) {
        matched = analysis::bjet::getBPairObservables(first.matchedParticleMomentum, second.matchedParticleMomentum, jet.eta(), jet.phi());
        fillTruthColorRing(jet, first.matchedParticleMomentum, second.matchedParticleMomentum, usedTrackIds, HIST("_charged"), origin, weight);
      }
    }

    fillPairObservable(HIST("deltaRBB"), &BPairObservables::deltaR, truth, pion, matched, weight);
    fillPairObservable(HIST("rBB"), &BPairObservables::radius, truth, pion, matched, weight);
    fillPairObservable(HIST("kTBB"), &BPairObservables::kt, truth, pion, matched, weight);
    fillPairObservable(HIST("mBB"), &BPairObservables::mass, truth, pion, matched, weight);
    fillPairObservable(HIST("AT"), &BPairObservables::asymmetry, truth, pion, matched, weight);
  }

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
    fillJetColorRing<RecoTracks>(jet, first, second, usedTrackIds, [&](double ring) {
      registry.fill(HIST("double_b_radiation/h_colorRing"), ring, weight);
    });
  }

  void processMCTruth(FilteredCollisionsMCD::iterator const& collision, FilteredMCDJets const& jets, TracksMCD const&, GnnTracks const&, MCPJets const&, aod::JMcParticles const& particles, McCollisions const&)
  {
    if (!collision.has_mcCollision() || !isAcceptedCollision(collision)) {
      return;
    }

    const double weight = useEventWeight ? collision.weight() : 1.;
    for (auto const& jet : jets) {
      if (jet.origin() != JetTaggingSpecies::beauty || jet.nOpenB() <= 0 ||
          !jettaggingutilities::jetAcceptanceWithAreaAndLeadingConstituentPt<TracksMCD>(jet, jetAreaFractionMin, leadingConstituentPtMin, leadingConstituentPtMax)) {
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
      for (auto const& mcpJet : jet.matchedJetGeo_as<MCPJets>()) {
        if (!isAcceptedMcpJet(mcpJet, collision.mcCollisionId())) {
          continue;
        }
        const auto hadrons = analysis::bjet::collectTruthBeautyHadrons(mcpJet);
        fillMatchedPartialMassHistograms(decayChains, [](auto const& chain) -> auto const& { return chain.pionTrackMomentum; }, hadrons, jet.r() / 100., HIST("_truth"), weight);
        if (isDoubleB) {
          fillDoubleBPairHistograms(jet, mcpJet, hadrons, decayChains, usedTrackIds, particles, weight);
        }
      }
    }
  }
  PROCESS_SWITCH(DoubleBJetGnn, processMCTruth, "Analyze MC jets using truth beauty multiplicity and decay-chain indices", true);

  void processMCReco(FilteredCollisionsMCD::iterator const& collision, FilteredRecoJets const& jets, RecoTracks const&, RecoGnnTracks const&, MCPJets const&, aod::JMcParticles const&, McCollisions const&)
  {
    if (!isAcceptedCollision(collision)) {
      return;
    }

    const double weight = useEventWeight ? collision.weight() : 1.;
    for (auto const& jet : jets) {
      if (!isAcceptedRecoJet(jet)) {
        continue;
      }

      std::unordered_set<int64_t> usedTrackIds;
      const auto decayChains = analysis::bjet::reconstructPredictedDecayChains<RecoTracks, RecoGnnTracks>(jet, [this](auto const& track) { return isAcceptedTrack(track); }, &usedTrackIds);
      fillRecoHistograms(jet, decayChains, usedTrackIds, weight);
      if (collision.has_mcCollision() && !decayChains.empty()) {
        for (auto const& mcpJet : jet.matchedJetGeo_as<MCPJets>()) {
          if (isAcceptedMcpJet(mcpJet, collision.mcCollisionId())) {
            const auto hadrons = analysis::bjet::collectTruthBeautyHadrons(mcpJet);
            fillMatchedPartialMassHistograms(decayChains, [](auto const& momentum) -> auto const& { return momentum; }, hadrons, jet.r() / 100., HIST("_reco"), weight);
          }
        }
      }
    }
  }
  PROCESS_SWITCH(DoubleBJetGnn, processMCReco, "Analyze GNN-selected MC double-b candidates using predicted decay chains", false);

  void processData(FilteredCollisionsData::iterator const& collision, FilteredDataJets const& jets, RecoTracks const&, DataGnnTracks const&)
  {
    if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits)) {
      return;
    }

    for (auto const& jet : jets) {
      if (!isAcceptedRecoJet(jet)) {
        continue;
      }

      std::unordered_set<int64_t> usedTrackIds;
      const auto decayChains = analysis::bjet::reconstructPredictedDecayChains<RecoTracks, DataGnnTracks>(jet, [this](auto const& track) { return isAcceptedTrack(track); }, &usedTrackIds);
      fillRecoHistograms(jet, decayChains, usedTrackIds, 1.);
    }
  }
  PROCESS_SWITCH(DoubleBJetGnn, processData, "Analyze GNN-selected data double-b candidates using predicted decay chains", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<DoubleBJetGnn>(cfgc, TaskName{"double-b-jet-gnn"})};
}
