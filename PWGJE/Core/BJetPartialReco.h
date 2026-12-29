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
/// \brief Open-beauty pair kinematics, partial reconstruction and DeepSets refinement in jets.
///
/// \author Changhwan Choi <changhwan.choi@cern.ch>, Yonsei University

#ifndef PWGJE_CORE_BJETPARTIALRECO_H_
#define PWGJE_CORE_BJETPARTIALRECO_H_

#include "PWGJE/Core/JetUtilities.h"
#include "PWGJE/DataModel/JetReducedData.h"

#include <CommonConstants/PhysicsConstants.h>

#include <Math/Vector4D.h> // IWYU pragma: keep
#include <Math/Vector4Dfwd.h>

// Table production uses the kinematic helpers without running a model.
#ifndef PWGJE_BJET_NO_ML
#include "Tools/ML/model.h"

#include <onnxruntime_c_api.h>
#include <onnxruntime_cxx_api.h>
#include <openssl/evp.h>
#include <openssl/opensslv.h>
#if OPENSSL_VERSION_NUMBER >= 0x30000000L
#include <openssl/types.h>
#else
#include <openssl/ossl_typ.h>
#endif
#include <rapidjson/document.h>
#include <rapidjson/istreamwrapper.h>
#include <rapidjson/rapidjson.h>
#include <rapidjson/reader.h>
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <initializer_list>
#include <iomanip>
#include <ios>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <numbers>
#include <numeric>
#include <span>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace o2::analysis::bjet
{
using FourVector = ROOT::Math::PxPyPzEVector;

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
  constexpr double Undefined = std::numeric_limits<double>::quiet_NaN();
  const double deltaR = pt1 > 0. && pt2 > 0. ? jetutilities::deltaR(first.Eta(), first.Phi(), second.Eta(), second.Phi()) : Undefined;
  const double radius = pair.Pt() > 0. && std::isfinite(jetPhi) ? jetutilities::deltaR(pair.Eta(), pair.Phi(), jetEta, jetPhi) : Undefined;
  const double kt = std::min(pt1, pt2) * std::sin(std::min(deltaR, std::numbers::pi / 2.));
  return {.deltaR = deltaR, .radius = radius, .kt = kt, .mass = pair.M(), .asymmetry = ptSum > 0. ? std::abs(pt1 - pt2) / ptSum : Undefined};
}

namespace pair
{
// All physical pair axes start at zero. Keep weighted ROOT coordinate moments finite.
constexpr double Underflow = -999.;

struct Values {
  double pt = Underflow;
  double separation = Underflow;
  double radius = Underflow;
  double asymmetry = Underflow;
  double z = Underflow;
  double kt = Underflow;
  double mass = Underflow;
  double leadingMass = Underflow;
  double subleadingMass = Underflow;
};

inline Values observables(auto const& jet, FourVector first, FourVector second)
{
  if (first.Pt() < second.Pt()) {
    std::swap(first, second);
  }
  const auto pair = first + second;
  const double p = jet.p();
  const double z = p > 0. ? (pair.Px() * jet.px() + pair.Py() * jet.py() + pair.Pz() * jet.pz()) / (p * p) : Underflow;
  const auto obs = getBPairObservables(first, second, jet.eta(), jet.phi());
  auto finite = [](double value) { return std::isfinite(value) ? value : Underflow; };
  return {jet.pt(), finite(obs.deltaR), finite(obs.radius), finite(obs.asymmetry), finite(z), finite(obs.kt), finite(obs.mass), finite(first.M()), finite(second.M())};
}

// Eq. (13) of arXiv:2006.10480. The caller selects the emission probes.
inline double colourRing(FourVector const& first, FourVector const& second, double separationSquared, auto const& probe)
{
  const double firstDistance = jetutilities::deltaR(first.Eta(), first.Phi(), probe.eta(), probe.phi());
  const double secondDistance = jetutilities::deltaR(second.Eta(), second.Phi(), probe.eta(), probe.phi());
  return (firstDistance * firstDistance + secondDistance * secondDistance) / separationSquared;
}
} // namespace pair

enum class BJetCategory {
  NonB,
  SingleB,
  DoubleB,
  MultipleB
};

struct PartialDecayChain {
  int32_t beautyHadronId = -1;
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
    chain.beautyHadronId = node.chainBeautyHadronId();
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

#ifndef PWGJE_BJET_NO_ML
namespace o2::analysis::decaychain
{
using Group = std::vector<std::size_t>;
using Partition = std::vector<Group>;
using TrackFeatures = std::array<float, 16>;
using Embedding = std::array<float, 32>;

inline constexpr double PionMass = 0.13957039;
// Canonical TrackPid order, independent of the order of the model output columns.
inline constexpr std::array PidClasses{"background", "pion", "kaon", "proton", "electron", "muon", "other"};
using MassTable = std::array<double, PidClasses.size()>;
inline constexpr MassTable DefaultTrackMasses{PionMass, PionMass, 0.493677, 0.93827208816, 0.00051099895, 0.1056583755, PionMass};
inline constexpr double Epsilon = 1.e-8;
inline constexpr std::size_t BatchLimit = 8192;

struct Settings {
  double edgeCut = 0.;
  double singletonCut = 0.;
  double clusterCost = 0.55;
  double multiplicityWeight = 0.;
  double beautyWeight = 0.;
  std::size_t maxIterations = 20;
};

struct Candidate {
  Embedding embeddingSum{};
  int64_t size = 0;
  std::array<float, 9> context{};
};

struct Result {
  std::vector<uint16_t> labels;
  std::size_t nClusters = 0;
  double initialScore = 0.;
  double finalScore = 0.;
  std::size_t acceptedIterations = 0;
};

inline float finiteOrZero(float x)
{
  return std::isfinite(x) ? x : 0.f;
}

inline bool allFinite(std::span<const float> values)
{
  return std::ranges::all_of(values, [](float x) { return std::isfinite(x); });
}

inline std::array<double, 4> trackMomentum(double pt, double eta, double phi, double mass)
{
  const double pz = pt * std::sinh(eta);
  return {std::sqrt(mass * mass + pt * pt + pz * pz), pt * std::cos(phi), pt * std::sin(phi), pz};
}

class EdgeLogits
{
 public:
  EdgeLogits(std::size_t n, std::span<const float> packed) : mSize(n), mLogits(packed)
  {
    if (packed.size() != n * (n + 1) / 2 || !allFinite(packed)) {
      throw std::invalid_argument("Expected finite upper-triangle edge logits including the diagonal");
    }
  }

  float operator()(std::size_t i, std::size_t j) const
  {
    if (i > j) {
      std::swap(i, j);
    }
    return mLogits[i * (2 * mSize - i + 1) / 2 + j - i];
  }

  std::size_t size() const { return mSize; }

 private:
  std::size_t mSize;
  std::span<const float> mLogits;
};

struct JetFeatures {
  std::vector<TrackFeatures> tracks;
  std::vector<std::array<double, 4>> trackVectors;
  std::vector<float> beauty;
  double pt{};
  double eta{};
  double phi{};
};

inline JetFeatures makeFeatures(std::span<const float, 4> jet, std::span<const std::vector<float>> tracks,
                                std::span<const float> transformed, std::span<const float> origins, EdgeLogits const& edges,
                                std::span<const int8_t> pid = {}, MassTable const& masses = DefaultTrackMasses)
{
  if (!pid.empty() && pid.size() != tracks.size()) {
    throw std::invalid_argument("Expected one PID prediction per DeepSets track");
  }
  const auto n = tracks.size();
  // PID occupies the tail of each GNN node. The DeepSets encoder still uses only the four IP columns at offset 8.
  const auto stride = tracks.empty() ? 12 : 4 + tracks.front().size();
  if ((stride != 12 && stride != 17) || edges.size() != n || transformed.size() != stride * n || origins.size() != 6 * n || !allFinite(transformed) || !allFinite(origins)) {
    throw std::invalid_argument("Expected finite track-major GNN features and six origin logits per track");
  }
  JetFeatures result{.tracks = std::vector<TrackFeatures>(n),
                     .trackVectors = std::vector<std::array<double, 4>>(n),
                     .beauty = std::vector<float>(n),
                     .pt = std::max(0.f, finiteOrZero(jet[0])),
                     .eta = finiteOrZero(jet[2]),
                     .phi = finiteOrZero(jet[1])};
  for (std::size_t i = 0; i < n; ++i) {
    if (4 + tracks[i].size() != stride) {
      throw std::invalid_argument("Inconsistent GNN track feature widths");
    }
    const double pt = std::max(0.f, finiteOrZero(tracks[i][0]));
    const double phi = finiteOrZero(tracks[i][1]);
    const double eta = finiteOrZero(tracks[i][2]);
    const double dphi = phi - result.phi;
    auto& input = result.tracks[i];
    input = {static_cast<float>(std::log1p(pt)), static_cast<float>(eta - result.eta),
             static_cast<float>(std::sin(dphi)), static_cast<float>(std::cos(dphi)), finiteOrZero(tracks[i][3])};
    std::copy_n(transformed.begin() + stride * i + 8, 4, input.begin() + 5);
    const auto logits = origins.subspan(6 * i, 6);
    const float peak = *std::ranges::max_element(logits);
    float sum = 0.f;
    for (float logit : logits) {
      sum += std::exp(logit - peak);
    }
    const float denominator = std::log(sum);
    const float floor = std::log(1.e-6f);
    float mean = 0.f;
    for (std::size_t c = 0; c < logits.size(); ++c) {
      const float logp = (logits[c] - peak) - denominator;
      if (c >= 4) {
        result.beauty[i] += std::exp(logp);
      }
      input[9 + c] = std::max(logp, floor);
      mean += input[9 + c];
    }
    for (std::size_t c = 0; c < logits.size(); ++c) {
      input[9 + c] -= mean / 6.f;
    }
    input[15] = edges(i, i);
    if (!pid.empty() && (pid[i] < 0 || pid[i] >= std::ssize(masses))) {
      throw std::invalid_argument("Invalid DeepSets track PID");
    }
    result.trackVectors[i] = trackMomentum(pt, eta, phi, pid.empty() ? PionMass : masses[pid[i]]);
  }
  return result;
}

inline Candidate makeCandidate(Group const& members, JetFeatures const& jet, EdgeLogits const& edges, std::span<const Embedding> embeddings)
{
  Candidate result;
  result.size = members.size();
  std::array<double, 4> p4{};
  float pairMean = 0.f;
  for (auto i : members) {
    for (std::size_t f = 0; f < p4.size(); ++f) {
      p4[f] += jet.trackVectors[i][f];
    }
    for (std::size_t f = 0; f < result.embeddingSum.size(); ++f) {
      result.embeddingSum[f] += embeddings[i][f];
    }
    for (auto j : members) {
      if (j > i) {
        pairMean += edges(i, j);
      }
    }
  }
  const auto nPairs = members.size() * (members.size() - 1) / 2;
  float variance = 0.f;
  if (nPairs != 0) {
    pairMean /= static_cast<float>(nPairs);
    for (auto i = members.begin(); i != members.end(); ++i) {
      for (auto j = std::next(i); j != members.end(); ++j) {
        const float diff = edges(*i, *j) - pairMean;
        variance += diff * diff;
      }
    }
    variance /= static_cast<float>(nPairs);
  }
  const auto [energy, px, py, pz] = p4;
  const double pt = std::hypot(px, py);
  const double mass = std::sqrt(std::max(0., energy * energy - pt * pt - pz * pz));
  const double eta = std::asinh(pz / std::max(pt, Epsilon));
  const double dphi = std::remainder(std::atan2(py, px) - jet.phi, 2. * std::numbers::pi);
  result.context = {static_cast<float>(std::log1p(members.size())), static_cast<float>(std::log1p(pt)),
                    static_cast<float>(std::log1p(mass)), static_cast<float>(std::hypot(eta - jet.eta, dphi)),
                    pairMean, std::sqrt(variance), nPairs ? 1.f : 0.f,
                    static_cast<float>(std::log1p(jet.pt)), static_cast<float>(std::log1p(edges.size()))};
  return result;
}

using Response = std::array<std::vector<float>, 4>;

inline std::vector<float> chainPrior(std::span<const float, 4> logits, Response const& response, std::size_t n)
{
  if (!allFinite(logits)) {
    throw std::invalid_argument("Expected four finite nOpenB logits");
  }
  const float peak = *std::ranges::max_element(logits);
  std::array<float, 4> probabilities{};
  std::ranges::transform(logits, probabilities.begin(), [peak](float x) { return std::exp(x - peak); });
  const float sum = std::accumulate(probabilities.begin(), probabilities.end(), 0.f);
  std::vector<float> q(n + 1, 0.f);
  for (std::size_t b = 0; b < probabilities.size(); ++b) {
    const float probability = probabilities[b] / sum;
    for (std::size_t k = 0; k < std::min(q.size(), response[b].size()); ++k) {
      q[k] += probability * response[b][k];
    }
  }
  return q;
}

struct Merge {
  std::size_t left;
  std::size_t right;
  double height;
};

// SciPy complete linkage, including the previous-neighbour tie rule
// and stable relabelling of the chain's slot merges by increasing height.
inline std::vector<Merge> completeLinkage(Group const& members, EdgeLogits const& edges, double peak)
{
  const auto n = members.size();
  std::vector<double> distances(n * n);
  auto distance = [&](std::size_t a, std::size_t b) -> double& { return distances[a * n + b]; };
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = i + 1; j < n; ++j) {
      distance(i, j) = distance(j, i) = peak - edges(members[i], members[j]);
    }
  }
  std::vector<Merge> merges;
  std::vector<std::size_t> chain;
  std::vector<bool> active(n, true);
  for (std::size_t step = 1; step < n; ++step) {
    if (chain.empty()) {
      chain.push_back(std::find(active.begin(), active.end(), true) - active.begin());
    }
    std::size_t x{}, y{};
    double d{};
    while (true) {
      x = chain.back();
      const auto previous = chain.size() > 1 ? chain[chain.size() - 2] : n;
      y = previous;
      d = y == n ? std::numeric_limits<double>::infinity() : distance(x, y);
      for (std::size_t i = 0; i < n; ++i) {
        if (active[i] && i != x && distance(x, i) < d) {
          y = i;
          d = distance(x, i);
        }
      }
      if (y == previous) {
        break;
      }
      chain.push_back(y);
    }
    chain.resize(chain.size() - 2);
    if (x > y) {
      std::swap(x, y);
    }
    merges.push_back({.left = x, .right = y, .height = d});
    active[x] = false;
    for (std::size_t i = 0; i < n; ++i) {
      if (active[i] && i != y) {
        distance(y, i) = distance(i, y) = std::max(distance(x, i), distance(y, i));
      }
    }
  }
  std::ranges::stable_sort(merges, {}, &Merge::height);
  if (merges.empty()) {
    return merges;
  }
  std::vector<std::size_t> parents(2 * n - 1);
  std::iota(parents.begin(), parents.end(), 0);
  auto root = [&](std::size_t i) {
    while (parents[i] != i) {
      parents[i] = parents[parents[i]];
      i = parents[i];
    }
    return i;
  };
  for (std::size_t i = 0; i < merges.size(); ++i) {
    auto& merge = merges[i];
    merge.left = root(merge.left);
    merge.right = root(merge.right);
    if (merge.left > merge.right) {
      std::swap(merge.left, merge.right);
    }
    parents[merge.left] = parents[merge.right] = n + i;
  }
  return merges;
}

inline double peakLogit(Group const& members, EdgeLogits const& edges)
{
  double peak = -std::numeric_limits<double>::infinity();
  for (auto i : members) {
    for (auto j : members) {
      if (j > i) {
        peak = std::max(peak, static_cast<double>(edges(i, j)));
      }
    }
  }
  return peak;
}

inline Group collectLeaves(std::size_t root, Group const& members, std::span<const Merge> merges)
{
  Group leaves;
  std::vector<std::size_t> pending{root};
  while (!pending.empty()) {
    const auto id = pending.back();
    pending.pop_back();
    if (id < members.size()) {
      leaves.push_back(members[id]);
    } else {
      const auto& merge = merges[id - members.size()];
      pending.push_back(merge.left);
      pending.push_back(merge.right);
    }
  }
  std::ranges::sort(leaves);
  return leaves;
}

inline Partition initialClusters(EdgeLogits const& edges, Settings const& settings)
{
  const auto n = edges.size();
  Group members(n);
  std::iota(members.begin(), members.end(), 0);
  Partition groups;
  const double peak = peakLogit(members, edges);
  if (n < 2 || peak < settings.edgeCut) {
    for (auto i : members) {
      if (edges(i, i) > settings.singletonCut) {
        groups.push_back({i});
      }
    }
    return groups;
  }
  const auto merges = completeLinkage(members, edges, peak);
  std::vector<std::size_t> pending{2 * n - 2};
  while (!pending.empty()) {
    const auto id = pending.back();
    pending.pop_back();
    if (id < n) {
      if (edges(id, id) > settings.singletonCut) {
        groups.push_back({id});
      }
    } else if (merges[id - n].height <= peak - settings.edgeCut) {
      groups.push_back(collectLeaves(id, members, merges));
    } else {
      pending.push_back(merges[id - n].left);
      pending.push_back(merges[id - n].right);
    }
  }
  std::ranges::sort(groups);
  return groups;
}

inline std::vector<uint16_t> clusterLabels(Partition const& groups, std::size_t nTracks)
{
  if (groups.size() > std::numeric_limits<uint16_t>::max()) {
    throw std::overflow_error("Decay-chain cluster IDs exceed the AOD vertex-index range");
  }
  std::vector<uint16_t> labels(nTracks, 0);
  for (std::size_t i = 0; i < groups.size(); ++i) {
    for (auto member : groups[i]) {
      labels[member] = i + 1;
    }
  }
  return labels;
}

inline Partition splitCluster(Group const& group, EdgeLogits const& edges)
{
  const auto merges = completeLinkage(group, edges, peakLogit(group, edges));
  Partition halves{collectLeaves(merges.back().left, group, merges), collectLeaves(merges.back().right, group, merges)};
  std::ranges::sort(halves);
  return halves;
}

struct Edit {
  Partition removed;
  Partition added;
};

inline Group attach(Group group, std::size_t track)
{
  group.insert(std::ranges::lower_bound(group, track), track);
  return group;
}

inline std::vector<Edit> partitionEdits(Partition const& groups, EdgeLogits const& edges, Settings const& settings, std::map<Group, Partition>& splits)
{
  std::vector<bool> assigned(edges.size(), false);
  for (auto const& group : groups) {
    for (auto track : group) {
      assigned[track] = true;
    }
  }
  Group unassigned;
  std::vector<Edit> edits;
  for (std::size_t i = 0; i < assigned.size(); ++i) {
    if (!assigned[i]) {
      unassigned.push_back(i);
      if (edges(i, i) > settings.singletonCut) {
        edits.push_back({.removed = {}, .added = {{i}}});
      }
    }
  }
  for (auto a = unassigned.begin(); a != unassigned.end(); ++a) {
    for (auto b = std::next(a); b != unassigned.end(); ++b) {
      if (edges(*a, *b) >= settings.edgeCut) {
        edits.push_back({.removed = {}, .added = {{*a, *b}}});
      }
    }
  }
  for (auto a = groups.begin(); a != groups.end(); ++a) {
    for (auto b = std::next(a); b != groups.end(); ++b) {
      Group merged;
      std::ranges::merge(*a, *b, std::back_inserter(merged));
      edits.push_back({.removed = {*a, *b}, .added = {std::move(merged)}});
    }
  }
  auto eligible = [&](Group const& group) {
    return group.size() > 1 || edges(group.front(), group.front()) > settings.singletonCut;
  };
  for (auto const& group : groups) {
    edits.push_back({.removed = {group}, .added = {}});
    for (auto track : unassigned) {
      edits.push_back({.removed = {group}, .added = {attach(group, track)}});
    }
    if (group.size() == 1) {
      continue;
    }
    auto [split, inserted] = splits.try_emplace(group);
    if (inserted) {
      split->second = splitCluster(group, edges);
    }
    if (std::ranges::all_of(split->second, eligible)) {
      edits.push_back({.removed = {group}, .added = split->second});
    }
    for (std::size_t i = 0; i < group.size(); ++i) {
      Group remainder = group;
      remainder.erase(remainder.begin() + i);
      if (!eligible(remainder)) {
        continue;
      }
      edits.push_back({.removed = {group}, .added = {remainder}});
      for (auto const& other : groups) {
        if (other != group) {
          edits.push_back({.removed = {group, other}, .added = {remainder, attach(other, group[i])}});
        }
      }
    }
  }
  return edits;
}

// The encoder and scorer are injected to allow the exact same refinement to
// run on ONNX outputs or on deterministic test scores.
template <typename Encoder, typename Scorer>
Result refine(EdgeLogits const& edges, JetFeatures const& jet, std::span<const float> q,
              Settings const& settings, Encoder&& encode, Scorer&& score)
{
  if (q.size() != edges.size() + 1 || jet.beauty.size() != edges.size() ||
      jet.tracks.size() != edges.size() || jet.trackVectors.size() != edges.size()) {
    throw std::invalid_argument("Inconsistent DeepSets features, edge logits, or multiplicity prior");
  }
  Result result;
  auto groups = initialClusters(edges, settings);
  const float beautySum = std::accumulate(jet.beauty.begin(), jet.beauty.end(), 0.f);
  auto beauty = jet.beauty;
  for (auto& value : beauty) {
    value = static_cast<float>(settings.beautyWeight) * value / std::max(1.f, beautySum);
  }
  const double beautyTotal = std::accumulate(beauty.begin(), beauty.end(), 0.f);
  std::vector<double> prior(q.size());
  std::ranges::transform(q, prior.begin(), [&](float p) { return settings.multiplicityWeight * std::log(p + Epsilon); });
  if (groups.empty()) {
    result.labels.resize(edges.size());
    result.initialScore = result.finalScore = prior.front() - beautyTotal;
    return result;
  }

  const auto embeddings = encode(jet.tracks);
  if (embeddings.size() != edges.size() || !std::ranges::all_of(embeddings, [](auto const& row) { return allFinite(row); })) {
    throw std::runtime_error("Invalid DeepSets track embeddings");
  }
  std::map<Group, double> values;
  using ScoreEntry = std::map<Group, double>::iterator;
  auto enqueue = [&](Partition const& candidates, std::vector<ScoreEntry>& unseen) {
    for (auto const& group : candidates) {
      auto [it, inserted] = values.try_emplace(group);
      if (inserted) {
        unseen.push_back(it);
      }
    }
  };
  auto cacheScores = [&](std::vector<ScoreEntry> const& unseen) {
    for (std::size_t offset = 0; offset < unseen.size(); offset += BatchLimit) {
      const auto count = std::min(BatchLimit, unseen.size() - offset);
      std::vector<Candidate> batch;
      batch.reserve(count);
      for (auto it : std::span(unseen).subspan(offset, count)) {
        batch.push_back(makeCandidate(it->first, jet, edges, embeddings));
      }
      const auto qualities = score(batch);
      if (qualities.size() != count) {
        throw std::runtime_error("Wrong number of DeepSets candidate scores");
      }
      for (std::size_t i = 0; i < count; ++i) {
        const auto it = unseen[offset + i];
        const auto quality = qualities[i];
        if (!std::isfinite(quality) || quality < 0.f || quality > 1.f) {
          throw std::runtime_error("Invalid DeepSets candidate quality");
        }
        float term = 0.f;
        for (auto member : it->first) {
          term += beauty[member];
        }
        it->second = static_cast<double>(quality) - settings.clusterCost + term;
      }
    }
  };
  auto sumLocal = [&](Partition const& partition) {
    double sum = 0.;
    for (auto const& group : partition) {
      sum += values.at(group);
    }
    return sum;
  };

  std::vector<ScoreEntry> unseen;
  enqueue(groups, unseen);
  cacheScores(unseen);
  result.initialScore = sumLocal(groups) + prior[groups.size()] - beautyTotal;
  std::map<Group, Partition> splits;
  while (result.acceptedIterations < settings.maxIterations) {
    const auto edits = partitionEdits(groups, edges, settings, splits);
    unseen.clear();
    for (auto const& edit : edits) {
      enqueue(edit.added, unseen);
    }
    cacheScores(unseen);
    const Edit* best = nullptr;
    double bestGain = Epsilon;
    for (auto const& edit : edits) {
      const auto n = groups.size() - edit.removed.size() + edit.added.size();
      const double gain = sumLocal(edit.added) - sumLocal(edit.removed) + prior[n] - prior[groups.size()];
      if (gain > bestGain) {
        bestGain = gain;
        best = &edit;
      }
    }
    if (!best) {
      break;
    }
    std::erase_if(groups, [&](auto const& g) { return std::ranges::find(best->removed, g) != best->removed.end(); });
    groups.insert(groups.end(), best->added.begin(), best->added.end());
    std::ranges::sort(groups);
    ++result.acceptedIterations;
  }
  result.labels = clusterLabels(groups, edges.size());
  result.nClusters = groups.size();
  result.finalScore = sumLocal(groups) + prior[groups.size()] - beautyTotal;
  return result;
}

struct TrackCluster {
  bjet::FourVector momentum;
  std::vector<int32_t> members;
  int32_t row = -1;
  int32_t beautyHadronId = -1;
};

using Clusters = std::map<uint16_t, TrackCluster>;
using Overlaps = std::map<std::pair<uint16_t, uint16_t>, uint16_t>;

struct ClusterMatch {
  int32_t truthRow = -1;
  uint16_t shared = 0;
  double iou = 0.;
  uint16_t truthId = 0;
};

// Rectangular Hungarian assignment. The caller supplies at least as many
// columns as rows. Potentials and predecessors use a dummy column at zero.
inline std::vector<std::size_t> assignClusters(std::vector<std::vector<double>> const& weights)
{
  const auto nRows = weights.size();
  const auto nCols = weights.front().size();
  std::vector<double> rowPotential(nRows + 1), colPotential(nCols + 1);
  std::vector<std::size_t> rowAtColumn(nCols + 1), previous(nCols + 1);
  for (std::size_t row = 1; row <= nRows; ++row) {
    rowAtColumn[0] = row;
    std::size_t column = 0;
    std::vector<double> slack(nCols + 1, std::numeric_limits<double>::infinity());
    std::vector<bool> used(nCols + 1);
    do {
      used[column] = true;
      const auto activeRow = rowAtColumn[column];
      double delta = std::numeric_limits<double>::infinity();
      std::size_t next = 0;
      for (std::size_t j = 1; j <= nCols; ++j) {
        if (used[j]) {
          continue;
        }
        const double reducedCost = -weights[activeRow - 1][j - 1] - rowPotential[activeRow] - colPotential[j];
        if (reducedCost < slack[j]) {
          slack[j] = reducedCost;
          previous[j] = column;
        }
        if (slack[j] < delta) {
          delta = slack[j];
          next = j;
        }
      }
      for (std::size_t j = 0; j <= nCols; ++j) {
        if (used[j]) {
          rowPotential[rowAtColumn[j]] += delta;
          colPotential[j] -= delta;
        } else {
          slack[j] -= delta;
        }
      }
      column = next;
    } while (rowAtColumn[column] != 0);
    do {
      const auto predecessor = previous[column];
      rowAtColumn[column] = rowAtColumn[predecessor];
      column = predecessor;
    } while (column != 0);
  }
  std::vector<std::size_t> columns(nRows);
  for (std::size_t column = 1; column <= nCols; ++column) {
    if (rowAtColumn[column] != 0) {
      columns[rowAtColumn[column] - 1] = column - 1;
    }
  }
  return columns;
}

inline std::map<uint16_t, ClusterMatch> matchClusters(Clusters const& reco, Clusters const& truth, Overlaps const& overlaps, double minIoU)
{
  std::map<uint16_t, ClusterMatch> matches;
  if (overlaps.empty()) {
    return matches;
  }

  std::vector<Clusters::const_iterator> recoClusters, truthClusters;
  for (auto it = reco.begin(); it != reco.end(); ++it) {
    recoClusters.push_back(it);
  }
  for (auto it = truth.begin(); it != truth.end(); ++it) {
    truthClusters.push_back(it);
  }
  const bool truthIsRow = truth.size() <= reco.size();
  const auto nRows = std::min(reco.size(), truth.size());
  const auto nCols = std::max(reco.size(), truth.size());
  // A matched pair must outweigh every possible change in the summed IoU.
  const double matchBonus = nRows + 1.;
  auto pairAt = [&](std::size_t row, std::size_t column) {
    return truthIsRow ? std::pair{recoClusters[column], truthClusters[row]} : std::pair{recoClusters[row], truthClusters[column]};
  };
  std::vector<std::vector<double>> weights(nRows, std::vector<double>(nCols));
  for (std::size_t row = 0; row < nRows; ++row) {
    for (std::size_t column = 0; column < nCols; ++column) {
      const auto [r, t] = pairAt(row, column);
      auto overlap = overlaps.find({r->first, t->first});
      if (overlap == overlaps.end()) {
        continue;
      }
      const double iou = static_cast<double>(overlap->second) / (r->second.members.size() + t->second.members.size() - overlap->second);
      if (iou >= minIoU) {
        weights[row][column] = matchBonus + iou;
      }
    }
  }

  const auto columns = assignClusters(weights);
  for (std::size_t row = 0; row < nRows; ++row) {
    const auto column = columns[row];
    if (weights[row][column] > 0.) {
      const auto [r, t] = pairAt(row, column);
      const auto shared = overlaps.at({r->first, t->first});
      const double iou = static_cast<double>(shared) / (r->second.members.size() + t->second.members.size() - shared);
      matches.emplace(r->first, ClusterMatch{.truthRow = t->second.row, .shared = shared, .iou = iou, .truthId = t->first});
    }
  }
  return matches;
}

struct TruthClusterRecovery {
  double bestIoU = 0.;
  std::size_t recoParts = 0;
  bool matchedAtHalfIoU = false;
};

struct ClusterQuality {
  std::size_t truthTracks = 0;
  std::size_t recoTracks = 0;
  std::size_t backgroundTracks = 0;
  double bcubedPrecisionSum = 0.;
  double bcubedRecallSum = 0.;
  std::size_t missed = 0;
  std::size_t split = 0;
  std::size_t merged = 0;
  std::size_t truthSingletons = 0;
  std::size_t recoSingletons = 0;
  std::size_t exactSingletons = 0;
  std::size_t matchedAtThreeQuartersIoU = 0;
  double bestIoUSum = 0.;
  std::map<uint16_t, TruthClusterRecovery> recovery;
  std::map<uint16_t, ClusterMatch> matchesAtHalfIoU;
};

/// Evaluate the foreground partitions of the same GNN nodes. Missing and background
/// nodes contribute only to the truth and reco track denominators, respectively.
inline ClusterQuality evaluateClusterQuality(Clusters const& reco, Clusters const& truth)
{
  ClusterQuality quality;
  std::unordered_map<int32_t, uint16_t> truthByTrack;
  for (auto const& [truthId, cluster] : truth) {
    quality.truthTracks += cluster.members.size();
    quality.truthSingletons += cluster.members.size() == 1;
    quality.recovery.try_emplace(truthId);
    for (auto trackId : cluster.members) {
      truthByTrack.emplace(trackId, truthId);
    }
  }

  Overlaps overlaps;
  for (auto const& [recoId, cluster] : reco) {
    const auto recoSize = cluster.members.size();
    quality.recoTracks += recoSize;
    quality.recoSingletons += recoSize == 1;
    std::map<uint16_t, uint16_t> sharedByTruth;
    for (auto trackId : cluster.members) {
      const auto truthTrack = truthByTrack.find(trackId);
      if (truthTrack == truthByTrack.end()) {
        ++quality.backgroundTracks;
      } else {
        ++sharedByTruth[truthTrack->second];
      }
    }
    quality.merged += sharedByTruth.size() > 1;
    for (auto const& [truthId, shared] : sharedByTruth) {
      const auto truthSize = truth.at(truthId).members.size();
      const double sharedSquared = static_cast<double>(shared) * shared;
      quality.bcubedPrecisionSum += sharedSquared / recoSize;
      quality.bcubedRecallSum += sharedSquared / truthSize;
      quality.exactSingletons += recoSize == 1 && truthSize == 1;
      auto& recovery = quality.recovery.at(truthId);
      ++recovery.recoParts;
      const double iou = static_cast<double>(shared) / (recoSize + truthSize - shared);
      recovery.bestIoU = std::max(recovery.bestIoU, iou);
      overlaps.emplace(std::pair{recoId, truthId}, shared);
    }
  }

  for (auto const& entry : quality.recovery) {
    const auto& recovery = entry.second;
    quality.missed += recovery.recoParts == 0;
    quality.split += recovery.recoParts > 1;
    quality.bestIoUSum += recovery.bestIoU;
  }
  quality.matchesAtHalfIoU = matchClusters(reco, truth, overlaps, 0.5);
  quality.matchedAtThreeQuartersIoU = matchClusters(reco, truth, overlaps, 0.75).size();
  for (auto const& entry : quality.matchesAtHalfIoU) {
    quality.recovery.at(entry.second.truthId).matchedAtHalfIoU = true;
  }
  return quality;
}

/// Load the unfiltered inference partition on the original GNN nodes.
inline Clusters loadClusterPartition(auto const& rows)
{
  Clusters partition;
  for (auto const& row : rows) {
    auto& cluster = partition[row.clusterId()];
    const auto members = row.tracksGnnIds();
    cluster.members.assign(members.begin(), members.end());
    cluster.momentum.SetCoordinates(row.px(), row.py(), row.pz(), row.e());
    cluster.row = row.globalIndex();
  }
  return partition;
}

inline void addTrack(TrackCluster& cluster, int32_t nodeId, bjet::FourVector const& momentum)
{
  cluster.members.push_back(nodeId);
  cluster.momentum += momentum;
}

struct BundleManifest {
  using Json = rapidjson::Value;
  using DType = ONNXTensorElementDataType;
  static constexpr auto Float = ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT;
  static constexpr auto Int64 = ONNX_TENSOR_ELEMENT_DATA_TYPE_INT64;

  struct Tensor {
    std::string name;
    DType type;
    std::vector<int64_t> shape;
  };

  static Json const& field(Json const& object, char const* name)
  {
    if (object.IsObject()) {
      auto it = object.FindMember(name);
      if (it != object.MemberEnd()) {
        return it->value;
      }
    }
    throw std::runtime_error(std::string("Missing manifest field: ") + name);
  }

  static std::string string(Json const& value)
  {
    if (!value.IsString()) {
      throw std::runtime_error("Expected string in manifest");
    }
    return {value.GetString(), value.GetStringLength()};
  }

  static double number(Json const& value)
  {
    if (!value.IsNumber() || !std::isfinite(value.GetDouble())) {
      throw std::runtime_error("Expected finite number in manifest");
    }
    return value.GetDouble();
  }

  static void checkStrings(Json const& value, std::initializer_list<std::string_view> names, char const* description)
  {
    if (!value.IsArray() || value.Size() != names.size() ||
        !std::ranges::equal(value.GetArray(), names, {}, [](auto const& x) { return string(x); })) {
      throw std::runtime_error(std::string("Unsupported manifest ") + description);
    }
  }

  static void checkManifestTensor(Json const& declarations, Tensor const& tensor, std::string_view axis)
  {
    auto const& value = field(declarations, tensor.name.c_str());
    if (!value.IsArray() || value.Size() != tensor.shape.size() + 1 || string(value[0]) != (tensor.type == Float ? "float32" : "int64")) {
      throw std::runtime_error("Invalid manifest tensor " + tensor.name);
    }
    for (std::size_t i = 0; i < tensor.shape.size(); ++i) {
      auto const& dimension = value[static_cast<rapidjson::SizeType>(i + 1)];
      const auto extent = tensor.shape[i];
      if (extent < 0 ? string(dimension) != axis : number(dimension) != extent) {
        throw std::runtime_error("Invalid manifest dimensions for " + tensor.name);
      }
    }
  }

  static void checkTensor(Ort::Session const& session, std::size_t index, bool input, Tensor const& tensor)
  {
    const auto count = input ? session.GetInputCount() : session.GetOutputCount();
    if (index >= count) {
      throw std::runtime_error("Missing ONNX tensor " + tensor.name);
    }
    Ort::AllocatorWithDefaultOptions allocator;
    const auto name = input ? session.GetInputNameAllocated(index, allocator) : session.GetOutputNameAllocated(index, allocator);
    const auto info = input ? session.GetInputTypeInfo(index) : session.GetOutputTypeInfo(index);
    const auto shape = info.GetTensorTypeAndShapeInfo();
    if (tensor.name != name.get() || shape.GetElementType() != tensor.type || shape.GetShape() != tensor.shape) {
      throw std::runtime_error("Unexpected ONNX name, dtype, or shape for tensor " + tensor.name + " at slot " + std::to_string(index));
    }
  }

  static std::string fileHash(std::filesystem::path const& path)
  {
    std::ifstream stream(path, std::ios::binary);
    std::unique_ptr<EVP_MD_CTX, decltype(&EVP_MD_CTX_free)> context(EVP_MD_CTX_new(), EVP_MD_CTX_free);
    if (!stream || !context || EVP_DigestInit_ex(context.get(), EVP_sha256(), nullptr) != 1) {
      throw std::runtime_error("Cannot hash model " + path.string());
    }
    std::array<char, 8192> buffer{};
    while (stream.read(buffer.data(), buffer.size()) || stream.gcount() > 0) {
      if (EVP_DigestUpdate(context.get(), buffer.data(), stream.gcount()) != 1) {
        throw std::runtime_error("Cannot hash model " + path.string());
      }
    }
    std::array<unsigned char, 32> bytes{};
    if (!stream.eof() || stream.bad() || EVP_DigestFinal_ex(context.get(), bytes.data(), nullptr) != 1) {
      throw std::runtime_error("Cannot hash model " + path.string());
    }
    std::ostringstream result;
    result << std::hex << std::setfill('0');
    for (auto byte : bytes) {
      result << std::setw(2) << static_cast<unsigned int>(byte);
    }
    return result.str();
  }

  static void loadTransform(Json const& value, std::size_t columns, std::vector<float>& means, std::vector<float>& widths)
  {
    if (!value.IsArray() || value.Size() != columns) {
      throw std::runtime_error("GNN normalization width mismatch");
    }
    for (auto const& row : value.GetArray()) {
      if (!row.IsArray() || row.Size() != 2) {
        throw std::runtime_error("Expected (mean, standard deviation) in GNN normalization");
      }
      const float mean = number(row[0]);
      const float width = number(row[1]);
      if (!std::isfinite(mean) || !std::isfinite(width) || width <= 0.f) {
        throw std::runtime_error("Invalid GNN normalization values");
      }
      means.push_back(mean);
      widths.push_back(width);
    }
  }

  struct Transform {
    std::vector<float> jetMean, jetStdev, trackMean, trackStdev;
    std::string function;
    [[nodiscard]] int64_t nodeWidth() const { return jetMean.size() + trackMean.size(); }
    [[nodiscard]] bool hasPid() const { return trackMean.size() == 13; }
    bool operator==(Transform const&) const = default;
  };

  static Transform readTransform(Json const& doc)
  {
    const auto& columns = field(doc, "gnn_feature_columns");
    checkStrings(field(columns, "jet_variables"), {"fJetpT", "fJetPhi", "fJetEta", "fJetMass"}, "jet columns");
    const auto& tracks = field(columns, "track_variables");
    if (tracks.IsArray() && tracks.Size() == 13) {
      checkStrings(tracks, {"fTrackpT", "fTrackPhi", "fTrackEta", "fTrackCharge", "fSignedIP2D", "fSignedIP2DSign", "fSignedIPz", "fSignedIPzSign", "fTPCSignal", "fBeta", "fHasTPC", "fHasTOF", "fIsEvTimeDefined"}, "PID track columns");
    } else {
      checkStrings(tracks, {"fTrackpT", "fTrackPhi", "fTrackEta", "fTrackCharge", "fSignedIP2D", "fSignedIP2DSign", "fSignedIPz", "fSignedIPzSign"}, "track columns");
    }

    const auto& transforms = field(doc, "gnn_feature_transform");
    Transform result;
    result.function = string(field(transforms, "tf_function"));
    if (result.function != "asinh" && result.function != "linear" && result.function != "tanh") {
      throw std::runtime_error("Unsupported GNN feature transform " + result.function);
    }
    loadTransform(field(transforms, "jet_feature"), 4, result.jetMean, result.jetStdev);
    loadTransform(field(transforms, "track_feature"), tracks.Size(), result.trackMean, result.trackStdev);
    return result;
  }

  static void checkGnnInputs(Json const& doc, int64_t nodeWidth)
  {
    const auto& inputs = field(doc, "gnn_inputs");
    checkManifestTensor(inputs, {.name = "edges", .type = Int64, .shape = {2, -1}}, "T*T");
    checkManifestTensor(inputs, {.name = "node_features", .type = Float, .shape = {-1, nodeWidth}}, "T");
  }

  static rapidjson::Document read(std::filesystem::path const& manifest)
  {
    std::ifstream stream(manifest);
    if (!stream) {
      throw std::runtime_error("Cannot read manifest " + manifest.string());
    }
    rapidjson::IStreamWrapper wrapper(stream);
    rapidjson::Document doc;
    doc.ParseStream<rapidjson::kParseFullPrecisionFlag>(wrapper);
    if (doc.HasParseError() || !doc.IsObject()) {
      throw std::runtime_error("Invalid JSON object in manifest " + manifest.string());
    }
    return doc;
  }

  static std::string fileName(Json const& value)
  {
    const auto name = string(value);
    const std::filesystem::path path(name);
    if (path.empty() || path.has_parent_path() || path == "." || path == "..") {
      throw std::runtime_error("Expected a file name within the model bundle");
    }
    return name;
  }

  static void verifyHash(std::filesystem::path const& path, std::string const& expected)
  {
    if (!expected.empty() && fileHash(path) != expected) {
      throw std::runtime_error("SHA-256 mismatch for " + path.string());
    }
  }
};

class DeepSets : private BundleManifest
{
  static void loadGraph(o2::ml::OnnxModel& model, std::filesystem::path const& bundle, Json const& graph,
                        std::initializer_list<Tensor> inputs, std::initializer_list<Tensor> outputs, std::string_view axis)
  {
    const auto path = bundle / fileName(field(graph, "file"));
    if (graph.HasMember("sha256")) {
      verifyHash(path, string(field(graph, "sha256")));
    }
    model.initModel(path.string(), false, 1);
    const auto session = model.getSession();
    if (session->GetInputCount() != inputs.size() || session->GetOutputCount() != outputs.size()) {
      throw std::runtime_error("Incorrect input/output count in DeepSets model " + path.string());
    }
    auto validate = [&](bool input, auto const& tensors) {
      const auto& declarations = field(graph, input ? "inputs" : "outputs");
      if (!declarations.IsObject() || declarations.MemberCount() != tensors.size()) {
        throw std::runtime_error("Incorrect tensor declarations for " + path.string());
      }
      std::size_t index = 0;
      for (auto const& tensor : tensors) {
        checkManifestTensor(declarations, tensor, axis);
        checkTensor(*session, index++, input, tensor);
      }
    };
    validate(true, inputs);
    validate(false, outputs);
  }

  static std::span<const float> output(Ort::Value const& tensor, std::vector<int64_t> const& expected)
  {
    const auto metadata = tensor.GetTensorTypeAndShapeInfo();
    if (metadata.GetElementType() != Float || metadata.GetShape() != expected) {
      throw std::runtime_error("Unexpected DeepSets ONNX output dtype or shape");
    }
    std::span values(tensor.GetTensorData<float>(), metadata.GetElementCount());
    if (!allFinite(values)) {
      throw std::runtime_error("Non-finite DeepSets ONNX output");
    }
    return values;
  }

 public:
  explicit DeepSets(std::filesystem::path const& manifest, std::string_view massMode = "auto")
  {
    const auto doc = read(manifest);
    const auto scipy = string(field(doc, "scipy_reference_version"));
    if (scipy != "1.14.0" && scipy != "1.18.1") {
      throw std::runtime_error("Unsupported DeepSets SciPy clustering reference: " + scipy);
    }
    if (number(field(doc, "schema_version")) != 1 || number(field(doc, "opset")) != 17 ||
        string(field(doc, "gnn_edge_layout")) != "symmetric_upper_triangle_row_major_including_diagonal") {
      throw std::runtime_error("Unsupported DeepSets bundle schema, opset, or clustering contract");
    }
    checkStrings(field(doc, "origin_names"), {"p_trk_bkg", "p_trk_pri", "p_trk_sec", "p_trk_c", "p_trk_bc", "p_trk_b"}, "origin columns");
    checkStrings(field(doc, "open_b_classes"), {"0", "1", "2", ">=3"}, "nOpenB classes");
    checkStrings(field(doc, "candidate_logit_columns"), {"validity", "purity", "completeness"}, "candidate logit columns");
    checkStrings(field(doc, "track_features"),
                 {"log1p_track_pt", "delta_eta", "sin_delta_phi", "cos_delta_phi", "charge", "signed_ip2d", "signed_ip2d_sign", "signed_ipz", "signed_ipz_sign",
                  "centered_log_p_origin_0", "centered_log_p_origin_1", "centered_log_p_origin_2", "centered_log_p_origin_3", "centered_log_p_origin_4", "centered_log_p_origin_5", "self_loop_logit"},
                 "encoder features");
    checkStrings(field(doc, "context_features"),
                 {"log1p_size", "log1p_cluster_pt", "log1p_cluster_mass", "cluster_jet_delta_r", "mean_pair_logit", "std_pair_logit", "has_pair", "log1p_jet_pt", "log1p_jet_ntracks"},
                 "scorer context");

    const auto& beauty = field(doc, "beauty_origin_indices");
    if (!beauty.IsArray() || beauty.Size() != 2 || number(beauty[0]) != 4 || number(beauty[1]) != 5) {
      throw std::runtime_error("Unexpected DeepSets beauty indices");
    }
    const auto& constants = field(doc, "constants");
    if (number(field(constants, "pion_mass_gev")) != PionMass || number(field(constants, "origin_probability_floor")) != 1.e-6 ||
        number(field(constants, "denominator_epsilon")) != Epsilon || number(field(constants, "minimum_improvement")) != Epsilon ||
        number(field(constants, "candidate_batch_limit")) != BatchLimit) {
      throw std::runtime_error("Unexpected DeepSets constants");
    }

    mTransform = readTransform(doc);
    checkGnnInputs(doc, mTransform.nodeWidth());
    const auto& gnnOutputs = field(doc, "gnn_outputs");
    gnnEdge = string(field(gnnOutputs, "packed_edge_logits"));
    gnnOrigin = string(field(gnnOutputs, "track_origin_logits"));
    gnnOpenB = string(field(gnnOutputs, "open_b_logits"));
    gnnFlavour = string(field(gnnOutputs, "flavour_logits"));

    const auto policy = doc.HasMember("track_mass_policy") ? string(field(doc, "track_mass_policy")) : "pion";
    if (policy != "pion" && policy != "predicted_pid_argmax") {
      throw std::runtime_error("Unsupported DeepSets track_mass_policy: " + policy);
    }
    if (massMode != "auto" && massMode != "pid" && massMode != "pion") {
      throw std::runtime_error("deepSetsMassMode must be auto, pid or pion");
    }
    mUsePidMass = massMode == "pid" || (massMode == "auto" && policy == "predicted_pid_argmax");
    if (policy == "predicted_pid_argmax") {
      const auto& labels = field(doc, "track_pid_classes");
      const auto& masses = field(constants, "track_masses_gev");
      if (!labels.IsArray() || !masses.IsArray() || labels.Size() != PidClasses.size() || masses.Size() != labels.Size()) {
        throw std::runtime_error("Expected one DeepSets mass per PID class");
      }
      mTrackMasses.fill(0.);
      for (rapidjson::SizeType i = 0; i < labels.Size(); ++i) {
        const auto label = string(labels[i]);
        const auto index = std::ranges::find(PidClasses, label) - PidClasses.begin();
        const double mass = number(masses[i]);
        if (index == std::ssize(PidClasses) || mTrackMasses[index] != 0. || mass <= 0.) {
          throw std::runtime_error("Invalid DeepSets PID class or mass: " + label);
        }
        mTrackMasses[index] = mass;
      }
      gnnPid = string(field(gnnOutputs, "track_pid_logits"));
    }
    const auto& matrix = field(doc, "multiplicity_response");
    if (!matrix.IsArray() || matrix.Size() != mResponse.size() || !matrix[0].IsArray() || matrix[0].Empty()) {
      throw std::runtime_error("Expected four nonempty DeepSets multiplicity response rows");
    }
    for (rapidjson::SizeType i = 0; i < matrix.Size(); ++i) {
      const auto& row = matrix[i];
      if (!row.IsArray() || row.Size() != matrix[0].Size()) {
        throw std::runtime_error("Inconsistent DeepSets multiplicity response row widths");
      }
      for (auto const& cell : row.GetArray()) {
        const double p = number(cell);
        if (p < 0. || p > 1.) {
          throw std::runtime_error("Expected DeepSets response probabilities in [0, 1]");
        }
        mResponse[i].push_back(p);
      }
      if (std::abs(std::accumulate(mResponse[i].begin(), mResponse[i].end(), 0.) - 1.) > 1.e-5) {
        throw std::runtime_error("Expected normalized DeepSets multiplicity response");
      }
    }
    const auto& settings = field(doc, "refinement_settings");
    const auto& iterations = field(settings, "max_iterations");
    if (!iterations.IsUint()) {
      throw std::runtime_error("Expected nonnegative DeepSets max_iterations");
    }
    mSettings = {.edgeCut = number(field(settings, "edge_logit_threshold")),
                 .singletonCut = number(field(settings, "singleton_logit_threshold")),
                 .clusterCost = number(field(settings, "cluster_cost")),
                 .multiplicityWeight = number(field(settings, "multiplicity_weight")),
                 .beautyWeight = number(field(settings, "beauty_weight")),
                 .maxIterations = iterations.GetUint()};
    if (mSettings.clusterCost < 0. || mSettings.multiplicityWeight < 0. || mSettings.beautyWeight < 0.) {
      throw std::runtime_error("Expected nonnegative DeepSets score weights");
    }

    const auto& graphs = field(doc, "graphs");
    loadGraph(mEncoder, manifest.parent_path(), field(graphs, "track_encoder"),
              {{.name = "track_features", .type = Float, .shape = {-1, 16}}},
              {{.name = "track_embeddings", .type = Float, .shape = {-1, 32}}}, "T");
    loadGraph(mScorer, manifest.parent_path(), field(graphs, "cluster_scorer"),
              {{.name = "embedding_sums", .type = Float, .shape = {-1, 32}},
               {.name = "cluster_sizes", .type = Int64, .shape = {-1}},
               {.name = "cluster_context", .type = Float, .shape = {-1, 9}}},
              {{.name = "candidate_logits", .type = Float, .shape = {-1, 3}},
               {.name = "candidate_quality", .type = Float, .shape = {-1}}},
              "C");
  }

  void validateGnn(Ort::Session const& model, int edge, int origin, int openB, int flavour, int pid = -1) const
  {
    if (model.GetInputCount() != 2) {
      throw std::runtime_error("Expected two inputs in the packed GNN model");
    }
    if (mUsePidMass) {
      if (pid < 0 || !mTransform.hasPid()) {
        throw std::runtime_error("DeepSets PID masses require full inference with a PID head");
      }
      if (!gnnPid.empty()) {
        checkTensor(model, pid, false, {.name = gnnPid, .type = Float, .shape = {-1, static_cast<int64_t>(PidClasses.size())}});
      }
    }
    checkTensor(model, 0, true, {.name = "edges", .type = Int64, .shape = {2, -1}});
    checkTensor(model, 1, true, {.name = "node_features", .type = Float, .shape = {-1, mTransform.nodeWidth()}});
    checkTensor(model, edge, false, {.name = gnnEdge, .type = Float, .shape = {-1}});
    checkTensor(model, origin, false, {.name = gnnOrigin, .type = Float, .shape = {-1, 6}});
    checkTensor(model, openB, false, {.name = gnnOpenB, .type = Float, .shape = {4}});
    checkTensor(model, flavour == -1 ? model.GetOutputCount() - 1 : static_cast<std::size_t>(flavour), false, {.name = gnnFlavour, .type = Float, .shape = {3}});
  }

 private:
  // Contiguous staging buffers own the input tensors' memory through Run.
  std::vector<Embedding> encode(std::span<const TrackFeatures> features)
  {
    if (features.empty()) {
      return {};
    }
    std::vector<float> flat;
    flat.reserve(features.size() * TrackFeatures{}.size());
    for (auto const& row : features) {
      flat.insert(flat.end(), row.begin(), row.end());
    }
    if (!allFinite(flat)) {
      throw std::runtime_error("Non-finite DeepSets encoder features");
    }
    const int64_t n = features.size();
    std::vector<Ort::Value> inputs;
    const std::array<int64_t, 2> shape{n, 16};
    inputs.push_back(Ort::Value::CreateTensor<float>(mMemory, flat.data(), flat.size(), shape.data(), shape.size()));
    auto outputs = mEncoder.evalModelRaw(inputs);
    if (outputs.size() != 1) {
      throw std::runtime_error("DeepSets encoder inference failed");
    }
    const auto values = output(outputs[0], {n, 32});
    std::vector<Embedding> embeddings(n);
    for (std::size_t i = 0; i < embeddings.size(); ++i) {
      std::copy_n(values.begin() + i * 32, 32, embeddings[i].begin());
    }
    return embeddings;
  }

  std::vector<float> score(std::span<const Candidate> candidates)
  {
    if (candidates.empty()) {
      return {};
    }
    std::vector<float> sums, context;
    std::vector<int64_t> sizes;
    sums.reserve(candidates.size() * Embedding{}.size());
    sizes.reserve(candidates.size());
    context.reserve(candidates.size() * Candidate{}.context.size());
    for (auto const& candidate : candidates) {
      if (candidate.size <= 0) {
        throw std::runtime_error("Empty DeepSets candidate");
      }
      sums.insert(sums.end(), candidate.embeddingSum.begin(), candidate.embeddingSum.end());
      context.insert(context.end(), candidate.context.begin(), candidate.context.end());
      sizes.push_back(candidate.size);
    }
    if (!allFinite(sums) || !allFinite(context)) {
      throw std::runtime_error("Non-finite DeepSets candidate input");
    }
    const int64_t n = candidates.size();
    const std::array<int64_t, 2> sumShape{n, 32};
    const std::array<int64_t, 2> contextShape{n, 9};
    std::vector<Ort::Value> inputs;
    inputs.push_back(Ort::Value::CreateTensor<float>(mMemory, sums.data(), sums.size(), sumShape.data(), sumShape.size()));
    inputs.push_back(Ort::Value::CreateTensor<int64_t>(mMemory, sizes.data(), sizes.size(), &n, 1));
    inputs.push_back(Ort::Value::CreateTensor<float>(mMemory, context.data(), context.size(), contextShape.data(), contextShape.size()));
    auto outputs = mScorer.evalModelRaw(inputs);
    if (outputs.size() != 2) {
      throw std::runtime_error("DeepSets cluster scorer inference failed");
    }
    output(outputs[0], {n, 3});
    const auto quality = output(outputs[1], {n});
    return {quality.begin(), quality.end()};
  }

 public:
  [[nodiscard]] bool usesPidMass() const { return mUsePidMass; }

  JetFeatures jetFeatures(std::span<const float, 4> jet, std::span<const std::vector<float>> tracks, std::span<const float> transformed,
                          std::span<const float> origins, EdgeLogits const& edges, std::span<const int8_t> pid) const
  {
    if (mUsePidMass && pid.size() != tracks.size()) {
      throw std::invalid_argument("Expected one PID prediction per DeepSets track");
    }
    return makeFeatures(jet, tracks, transformed, origins, edges, mUsePidMass ? pid : std::span<const int8_t>{}, mTrackMasses);
  }

  Result run(std::span<const float, 4> jet, std::span<const std::vector<float>> tracks, std::span<const float> transformed,
             std::span<const float> packed, std::span<const float> origins, std::span<const float, 4> openB, std::span<const int8_t> pid = {})
  {
    const EdgeLogits edges(tracks.size(), packed);
    const auto features = jetFeatures(jet, tracks, transformed, origins, edges, pid);
    const auto q = chainPrior(openB, mResponse, tracks.size());
    return refine(edges, features, q, mSettings, [this](auto const& input) { return encode(input); }, [this](auto const& candidates) { return score(candidates); });
  }

  Transform const& gnnTransform() const { return mTransform; }

 private:
  Transform mTransform;
  std::string gnnEdge, gnnOrigin, gnnOpenB, gnnFlavour, gnnPid;
  bool mUsePidMass = false;
  MassTable mTrackMasses = DefaultTrackMasses;
  Settings mSettings;
  Response mResponse;
  Ort::MemoryInfo mMemory = Ort::MemoryInfo::CreateCpu(OrtArenaAllocator, OrtMemTypeDefault);
  o2::ml::OnnxModel mEncoder;
  o2::ml::OnnxModel mScorer;
};
} // namespace o2::analysis::decaychain
#endif // PWGJE_BJET_NO_ML

#endif // PWGJE_CORE_BJETPARTIALRECO_H_
