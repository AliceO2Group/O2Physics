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

/// \file BJetPartialReco.h
/// \brief Partial reconstruction of open-beauty decay chains in jets.
///
/// \author Changhwan Choi <changhwan.choi@cern.ch>, Yonsei University

#ifndef PWGJE_CORE_BJETPARTIALRECO_H_
#define PWGJE_CORE_BJETPARTIALRECO_H_

#include "PWGJE/Core/JetUtilities.h"
#include "PWGJE/DataModel/JetReducedData.h"

#include <CommonConstants/PhysicsConstants.h>

#include <Math/Vector4D.h> // IWYU pragma: keep
#include <Math/Vector4Dfwd.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <numbers>
#include <span>
#include <unordered_set>
#include <vector>

namespace o2::analysis::bjet
{
using FourVector = ROOT::Math::PxPyPzEVector;

enum class BJetCategory {
  NonB,
  SingleB,
  DoubleB,
  MultipleB
};

struct PartialDecayChain {
  FourVector matchedParticleMomentum;
  FourVector pionTrackMomentum;
  std::unordered_set<int64_t> matchedParticleIds;
  int nTracks = 0;
};
using PartialDecayChains = std::map<int16_t, PartialDecayChain>;

struct TruthBeautyHadron {
  int64_t particleId = -1;
  FourVector momentum;
  int pdgCode = 0;

  [[nodiscard]] bool isBaryon() const { return (std::abs(pdgCode) / 1000) % 10 != 0; }
};

struct BeautyHadronMatch {
  std::size_t chainIndex;
  std::size_t hadronIndex;
};

struct BPairObservables {
  double deltaR;
  double radius;
  double kt;
  double mass;
  double asymmetry;
};

inline BPairObservables getBPairObservables(FourVector const& first, FourVector const& second, double jetEta, double jetPhi)
{
  const auto pair = first + second;
  const double pt1 = first.Pt();
  const double pt2 = second.Pt();
  const double ptSum = pt1 + pt2;
  constexpr double undefined = std::numeric_limits<double>::quiet_NaN();
  const double deltaR = pt1 > 0. && pt2 > 0. ? jetutilities::deltaR(first.Eta(), first.Phi(), second.Eta(), second.Phi()) : undefined;
  const double radius = pair.Pt() > 0. && std::isfinite(jetPhi) ? jetutilities::deltaR(pair.Eta(), pair.Phi(), jetEta, jetPhi) : undefined;
  const double kt = std::min(pt1, pt2) * std::sin(std::min(deltaR, std::numbers::pi / 2.));
  return {.deltaR = deltaR, .radius = radius, .kt = kt, .mass = pair.M(), .asymmetry = ptSum > 0. ? std::abs(pt1 - pt2) / ptSum : undefined};
}

/// Classify a jet with at least one open-beauty hadron.
inline BJetCategory getBJetCategory(int nOpenB)
{
  if (nOpenB <= 0) {
    return BJetCategory::NonB;
  }
  if (nOpenB == 1) {
    return BJetCategory::SingleB;
  }
  if (nOpenB == 2) {
    return BJetCategory::DoubleB;
  }
  return BJetCategory::MultipleB;
}

inline FourVector particleMomentum(aod::JMcParticle const& particle)
{
  return {particle.px(), particle.py(), particle.pz(), particle.e()};
}

inline ROOT::Math::PxPyPzMVector pionTrackMomentum(auto const& track)
{
  return {track.px(), track.py(), track.pz(), constants::physics::MassPionCharged};
}

/// Match four-vector directions in increasing deltaR, using each chain and truth particle at most once.
inline std::vector<BeautyHadronMatch> matchDecayChainsToBeautyHadrons(std::span<const FourVector> chains, std::span<const TruthBeautyHadron> hadrons, double maxDeltaR)
{
  struct Candidate {
    BeautyHadronMatch match;
    double deltaR;
  };
  std::vector<Candidate> candidates;
  auto hasDirection = [](FourVector const& momentum) {
    return momentum.Pt() > 0. && std::isfinite(momentum.Pt()) && std::isfinite(momentum.Eta()) && std::isfinite(momentum.Phi());
  };
  for (std::size_t i = 0; i < chains.size(); ++i) {
    if (!hasDirection(chains[i])) {
      continue;
    }
    for (std::size_t j = 0; j < hadrons.size(); ++j) {
      auto const& momentum = hadrons[j].momentum;
      if (!hasDirection(momentum)) {
        continue;
      }
      const double deltaR = jetutilities::deltaR(chains[i].Eta(), chains[i].Phi(), momentum.Eta(), momentum.Phi());
      if (deltaR < maxDeltaR) {
        candidates.push_back({.match = {.chainIndex = i, .hadronIndex = j}, .deltaR = deltaR});
      }
    }
  }
  std::ranges::stable_sort(candidates, {}, &Candidate::deltaR);

  std::vector<BeautyHadronMatch> matches;
  std::vector<bool> matchedChains(chains.size(), false);
  std::unordered_set<int64_t> matchedHadronIds;
  for (auto const& candidate : candidates) {
    auto const& match = candidate.match;
    if (!matchedChains[match.chainIndex] && matchedHadronIds.insert(hadrons[match.hadronIndex].particleId).second) {
      matchedChains[match.chainIndex] = true;
      matches.push_back(match);
    }
  }
  return matches;
}

/// Sum track and particle momenta by GNN decay-chain index and optionally collect the contributing track IDs.
template <typename Tracks, typename GnnTracks, typename Jet, typename TrackSelection>
PartialDecayChains reconstructDecayChains(Jet const& jet, int64_t mcCollisionId, TrackSelection isAcceptedTrack, std::unordered_set<int64_t>* usedTrackIds = nullptr)
{
  PartialDecayChains decayChains;
  // jet-gnn-definition-mcd must use useBeautyDecayChains. Zero means no assigned chain.
  for (auto const& node : jet.template tracksGnn_as<GnnTracks>()) {
    const auto chainIndex = node.vertexIndex();
    if (chainIndex <= 0) {
      continue;
    }
    const auto track = node.template track_as<Tracks>();
    if (!isAcceptedTrack(track)) {
      continue;
    }
    auto& chain = decayChains[chainIndex];
    chain.pionTrackMomentum += pionTrackMomentum(track);
    if (usedTrackIds) {
      usedTrackIds->insert(track.globalIndex());
    }
    ++chain.nTracks;
    if (track.has_mcParticle()) {
      const auto particle = track.template mcParticle_as<aod::JMcParticles>();
      if (particle.mcCollisionId() == mcCollisionId && chain.matchedParticleIds.insert(particle.globalIndex()).second) {
        chain.matchedParticleMomentum += particleMomentum(particle);
      }
    }
  }
  return decayChains;
}

/// Sum pion-mass track momenta by the predicted GNN decay-chain index and optionally collect the contributing track IDs.
template <typename Tracks, typename GnnTracks, typename Jet, typename TrackSelection>
std::map<uint16_t, FourVector> reconstructPredictedDecayChains(Jet const& jet, TrackSelection isAcceptedTrack, std::unordered_set<int64_t>* usedTrackIds = nullptr)
{
  std::map<uint16_t, FourVector> decayChains;
  for (auto const& node : jet.template tracksGnn_as<GnnTracks>()) {
    const auto chainIndex = node.vertexIndexML();
    if (chainIndex == 0) {
      continue;
    }
    const auto track = node.template track_as<Tracks>();
    if (isAcceptedTrack(track)) {
      decayChains[chainIndex] += pionTrackMomentum(track);
      if (usedTrackIds) {
        usedTrackIds->insert(track.globalIndex());
      }
    }
  }
  return decayChains;
}

template <typename Jet>
std::vector<TruthBeautyHadron> collectTruthBeautyHadrons(Jet const& jet)
{
  std::vector<TruthBeautyHadron> truthHadrons;
  truthHadrons.reserve(jet.beautyHadronsIds().size());
  for (auto const& hadron : jet.template beautyHadrons_as<aod::JMcParticles>()) {
    truthHadrons.push_back({hadron.globalIndex(), particleMomentum(hadron), hadron.pdgCode()});
  }
  return truthHadrons;
}
} // namespace o2::analysis::bjet

#endif // PWGJE_CORE_BJETPARTIALRECO_H_
