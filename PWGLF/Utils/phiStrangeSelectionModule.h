// Copyright 2019-2020 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive any privileges or immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.
///
/// \file phiStrangeSelectionModule.h
/// \brief Selections of the candidates of the phi-strangeness correlation, shared by its producers and its task
/// \author Stefano Cannito (stefano.cannito@cern.ch)
///
/// The cuts are a ConfigurableGroup that each device instantiates and the selections are functions of it, so that a
/// candidate can be selected in a producer, which writes a reduced table, or in phi-strange-correlation itself, whose
/// subwagons can then vary the cuts. No table is produced here.

#ifndef PWGLF_UTILS_PHISTRANGESELECTIONMODULE_H_
#define PWGLF_UTILS_PHISTRANGESELECTIONMODULE_H_

#include "PWGLF/DataModel/LFStrangenessTables.h"

#include "Common/DataModel/PIDResponseTPC.h"

#include <CommonConstants/PhysicsConstants.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/Configurable.h>
#include <Framework/Expressions.h>
#include <Framework/Logger.h>

#include <TPDGCode.h>

#include <fmt/format.h>
#include <fmt/ranges.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <iterator>
#include <optional>
#include <string>
#include <string_view>
#include <type_traits>
#include <unordered_map>
#include <vector>

namespace o2::pwglf::phistrangeselection
{

// From the names in a configurable (key) to the positions of labels: which species a device handles
template <std::size_t N>
std::array<bool, N> activeByName(std::vector<std::string> const& names, std::array<std::string_view, N> const& labels, std::string_view key)
{
  std::array<bool, N> active{};
  for (const auto& name : names) {
    const auto label = std::ranges::find(labels, name);
    if (label == labels.end()) {
      LOG(fatal) << key << ": unknown species '" << name << "', expected any of " << fmt::format("{}", fmt::join(labels, ", "));
    }
    active[std::distance(labels.begin(), label)] = true;
  }
  return active;
}

enum V0Type { kK0S = 0,
              kLambda,
              kAntiLambda };

template <V0Type v0Type>
constexpr int getV0PdgCode()
{
  if constexpr (v0Type == kK0S) {
    return PDG_t::kK0Short;
  } else if constexpr (v0Type == kLambda) {
    return PDG_t::kLambda0;
  } else {
    return PDG_t::kLambda0Bar;
  }
}

// The defaults of the topological cuts, the proper lifetime, the competing-mass rejection in the Lambda and the
// Armenteros cut are those of the K0S and Lambda analysis in pp at 13.6 TeV (V0 production vs multiplicity, analysis
// note of June 2026, Table 1)
struct V0SelectionConfigurables : o2::framework::ConfigurableGroup {
  std::string prefix = "v0SelectionOpts";

  // Daughter tracks
  o2::framework::Configurable<float> etaMax{"etaMax", 0.8f, "eta max"};
  o2::framework::Configurable<float> nSigmaCutTPCSecPion{"nSigmaCutTPCSecPion", 4.0f, "Value of the TPC Nsigma cut for secondary Pions"};
  o2::framework::Configurable<float> nSigmaCutTPCSecProton{"nSigmaCutTPCSecProton", 4.0f, "Value of the TPC Nsigma cut for secondary Protons"};
  o2::framework::Configurable<int> minTPCnClsFound{"minTPCnClsFound", 70, "min number of found TPC clusters"};
  o2::framework::Configurable<int> minNCrossedRowsTPC{"minNCrossedRowsTPC", 70, "min number of TPC crossed rows"};
  o2::framework::Configurable<float> maxChi2TPC{"maxChi2TPC", 4.0f, "max chi2 per cluster TPC"};

  // V0, the topological cuts the devices also apply as a Filter (dcaV0Dau, dcaPosToPV, dcaNegToPV)
  o2::framework::Configurable<float> decayRadius{"decayRadius", 0.9f, "V0 decay radius"};
  o2::framework::Configurable<float> dcaV0Dau{"dcaV0Dau", 0.5f, "DCA V0 Daughters"};
  o2::framework::Configurable<float> dcaPosToPV{"dcaPosToPV", 0.06f, "DCA Pos To PV"};
  o2::framework::Configurable<float> dcaNegToPV{"dcaNegToPV", 0.06f, "DCA Neg To PV"};
  o2::framework::Configurable<bool> applyCtauCut{"applyCtauCut", true, "Apply the ctau cuts (ctauK0S, ctauLambda)"};
  o2::framework::Configurable<float> yAcceptance{"yAcceptance", 0.5f, "Rapidity acceptance"};

  // K0S
  o2::framework::Configurable<float> cosPAK0S{"cosPAK0S", 0.98f, "K0S CosPA"};
  o2::framework::Configurable<float> ctauK0S{"ctauK0S", 20.0f, "C tau K0s(cm)"};
  o2::framework::Configurable<float> rejMassK0S{"rejMassK0S", 0.005f, "K0S: half-width of the window around the Lambda mass in which vetoLambdaInK0S rejects (GeV/c2)"};
  o2::framework::Configurable<float> paramArmenterosCutK0S{"paramArmenterosCutK0S", 0.2f, "Parameter for Armenteros Cut for K0S"};
  o2::framework::Configurable<bool> applyArmenterosCutK0S{"applyArmenterosCutK0S", true, "Apply the Armenteros cut to the K0S (qT > paramArmenterosCutK0S |alpha|)"};
  o2::framework::Configurable<bool> vetoLambdaInK0S{"vetoLambdaInK0S", false, "Reject K0S candidates whose mass under the Lambda or AntiLambda hypothesis is within rejMassK0S of the Lambda mass"};
  o2::framework::Configurable<float> minPtK0S{"minPtK0S", 0.0f, "K0S min pt"};

  // Lambda and AntiLambda
  o2::framework::Configurable<float> cosPALambda{"cosPALambda", 0.995f, "Lambda CosPA"};
  o2::framework::Configurable<float> ctauLambda{"ctauLambda", 30.0f, "C tau Lambda(cm)"};
  o2::framework::Configurable<float> rejMassLambda{"rejMassLambda", 0.01f, "Lambda: half-width of the window around the K0S mass in which vetoK0SInLambda rejects (GeV/c2)"};
  o2::framework::Configurable<bool> vetoK0SInLambda{"vetoK0SInLambda", true, "Reject Lambda and AntiLambda candidates whose mass under the K0S hypothesis is within rejMassLambda of the K0S mass"};
  o2::framework::Configurable<float> minPtLambda{"minPtLambda", 0.8f, "Lambda min pt"};
};

// The tables the V0 selection reads: the V0s (in MC with their labels), filtered by makeV0PreFilter, and the daughter
// tracks with the TPC PID
using FilteredV0s = o2::soa::Filtered<o2::aod::V0Datas>;
using FilteredMCV0s = o2::soa::Filtered<o2::soa::Join<o2::aod::V0Datas, o2::aod::McV0Labels>>;
using V0DauTracks = o2::soa::Join<o2::aod::TracksIU, o2::aod::TracksExtra, o2::aod::pidTPCFullPi, o2::aod::pidTPCFullPr>;
using V0DauMCTracks = o2::soa::Join<V0DauTracks, o2::aod::McTrackLabels>;

// The cuts of the group that the V0 table applies itself, as the Filter each device declares as a member. The
// placeholders refer to the configurables of opts, whose names DPL prefixes with the group's later: opts must be the
// device's member, declared before the Filter
inline o2::framework::expressions::Filter makeV0PreFilter(V0SelectionConfigurables const& opts)
{
  using namespace o2::framework::expressions;
  return nabs(o2::aod::v0data::dcapostopv) > opts.dcaPosToPV &&
         nabs(o2::aod::v0data::dcanegtopv) > opts.dcaNegToPV &&
         o2::aod::v0data::dcaV0daughters < opts.dcaV0Dau;
}

// Single track selection for strangeness sector
template <typename TTrack>
bool selectV0DaughterTrack(TTrack const& track, V0SelectionConfigurables const& opts)
{
  if (!track.hasTPC()) {
    return false;
  }
  if (track.tpcNClsFound() < opts.minTPCnClsFound.value) {
    return false;
  }
  if (track.tpcNClsCrossedRows() < opts.minNCrossedRowsTPC.value) {
    return false;
  }
  if (track.tpcChi2NCl() > opts.maxChi2TPC.value) {
    return false;
  }
  if (std::abs(track.eta()) > opts.etaMax.value) {
    return false;
  }
  return true;
}

// V0 selection, beyond the Filter on the daughters' DCAs. The TPC PID of the daughters is applied in data only.
// TDauTracks is the caller's table of the daughter tracks, whose type the header cannot know
template <bool IsMC, V0Type v0Type, typename TDauTracks, typename TV0, typename TCollision>
bool selectV0(TV0 const& v0, TCollision const& collision, V0SelectionConfigurables const& opts)
{
  const auto& posDaughterTrack = v0.template posTrack_as<TDauTracks>();
  const auto& negDaughterTrack = v0.template negTrack_as<TDauTracks>();
  if (!selectV0DaughterTrack(posDaughterTrack, opts) || !selectV0DaughterTrack(negDaughterTrack, opts)) {
    return false;
  }

  if constexpr (!IsMC) {
    const float maxNSigmaPion = opts.nSigmaCutTPCSecPion.value;
    const float maxNSigmaProton = opts.nSigmaCutTPCSecProton.value;
    if constexpr (v0Type == kK0S) {
      if (std::abs(posDaughterTrack.tpcNSigmaPi()) > maxNSigmaPion || std::abs(negDaughterTrack.tpcNSigmaPi()) > maxNSigmaPion) {
        return false;
      }
    } else if constexpr (v0Type == kLambda) {
      if (std::abs(posDaughterTrack.tpcNSigmaPr()) > maxNSigmaProton || std::abs(negDaughterTrack.tpcNSigmaPi()) > maxNSigmaPion) {
        return false;
      }
    } else {
      if (std::abs(posDaughterTrack.tpcNSigmaPi()) > maxNSigmaPion || std::abs(negDaughterTrack.tpcNSigmaPr()) > maxNSigmaProton) {
        return false;
      }
    }
  }

  if (v0.v0radius() < opts.decayRadius.value) {
    return false;
  }
  if (std::abs(v0.rapidity(v0Type)) > opts.yAcceptance.value) {
    return false;
  }

  constexpr bool IsK0S = v0Type == kK0S;
  const float cutCosPA = IsK0S ? opts.cosPAK0S.value : opts.cosPALambda.value;
  const float cutMinPt = IsK0S ? opts.minPtK0S.value : opts.minPtLambda.value;
  const float cutCtau = IsK0S ? opts.ctauK0S.value : opts.ctauLambda.value;

  if (v0.v0cosPA() < cutCosPA) {
    return false;
  }
  if (v0.pt() < cutMinPt) {
    return false;
  }

  constexpr double MassK0S = o2::constants::physics::MassK0Short;
  constexpr double MassLambda = o2::constants::physics::MassLambda0;
  if (opts.applyCtauCut.value) {
    constexpr float AssumedMass = IsK0S ? MassK0S : MassLambda;
    if (v0.distovertotmom(collision.posX(), collision.posY(), collision.posZ()) * AssumedMass > cutCtau) {
      return false;
    }
  }

  // Separate switches: the competing-mass rejection of one species must be possible without changing the selection
  // of the other (a K0S whose pi+ passes the proton PID enters the Lambda mass spectrum with a kinematic edge
  // that falls under the Lambda peak at low pT)
  if constexpr (IsK0S) {
    if (opts.vetoLambdaInK0S.value &&
        (std::abs(v0.mLambda() - MassLambda) < opts.rejMassK0S.value || std::abs(v0.mAntiLambda() - MassLambda) < opts.rejMassK0S.value)) {
      return false;
    }
    if (opts.applyArmenterosCutK0S.value && v0.qtarm() < opts.paramArmenterosCutK0S.value * std::abs(v0.alpha())) {
      return false;
    }
  } else {
    if (opts.vetoK0SInLambda.value && std::abs(v0.mK0Short() - MassK0S) < opts.rejMassLambda.value) {
      return false;
    }
  }

  return true;
}

// A V0 selected in a task, with what the pairs and the efficiency read from a row of the producer's tables: the
// reconstructed mass, pT, y and phi in data; in MC the truth pT, y and phi with the reconstructed mass, as the
// producer writes its McReco tables
struct SelectedV0 {
  float mass;
  float ptValue;
  float yValue;
  float phiValue;

  [[nodiscard]] float m() const { return mass; }
  [[nodiscard]] float pt() const { return ptValue; }
  [[nodiscard]] float y() const { return yValue; }
  [[nodiscard]] float phi() const { return phiValue; }
  [[nodiscard]] bool inMassRegion(float minM, float maxM) const { return mass >= minM && mass <= maxM; }
};

// The V0s of type v0Type of one collision that pass the cuts, as v0-reduced-cand-producer selects them
// (processV0Type). In MC only the physical primaries of that species are kept
template <bool IsMC, V0Type v0Type, typename TCollision, typename TV0s>
std::vector<SelectedV0> selectV0s(TCollision const& collision, TV0s const& v0s, V0SelectionConfigurables const& opts,
                                  std::optional<std::reference_wrapper<const o2::aod::McParticles>> mcParticlesOpt = std::nullopt)
{
  using DauTracks = std::conditional_t<IsMC, V0DauMCTracks, V0DauTracks>;

  std::vector<SelectedV0> selected;
  for (const auto& v0 : v0s) {
    if (!selectV0<IsMC, v0Type, DauTracks>(v0, collision, opts)) {
      continue;
    }

    float mass{};
    if constexpr (v0Type == kK0S) {
      mass = v0.mK0Short();
    } else if constexpr (v0Type == kLambda) {
      mass = v0.mLambda();
    } else {
      mass = v0.mAntiLambda();
    }

    if constexpr (IsMC) {
      if (!v0.has_mcParticle() || !mcParticlesOpt) {
        continue;
      }
      const auto& mcParticles = mcParticlesOpt->get();
      const auto mcParticle = mcParticles.rawIteratorAt(v0.mcParticleId());
      if (mcParticle.pdgCode() != getV0PdgCode<v0Type>() || !mcParticle.isPhysicalPrimary()) {
        continue;
      }
      selected.push_back({mass, mcParticle.pt(), mcParticle.y(), mcParticle.phi()});
    } else {
      const float y = v0Type == kK0S ? v0.yK0Short() : v0.yLambda();
      selected.push_back({mass, v0.pt(), y, v0.phi()});
    }
  }
  return selected;
}

// For the mixed event: a function of (collision, its V0s) that selects the V0s of each collision once per DF, not at
// every mixing the collision enters. It keeps a reference to opts, the device's member
template <bool IsMC, V0Type v0Type>
auto selectV0sOncePerCollision(V0SelectionConfigurables const& opts,
                               std::optional<std::reference_wrapper<const o2::aod::McParticles>> mcParticlesOpt = std::nullopt)
{
  return [&opts, mcParticlesOpt, selected = std::unordered_map<int64_t, std::vector<SelectedV0>>{}](auto const& collision, auto const& v0s) mutable -> std::vector<SelectedV0> const& {
    auto [it, isNew] = selected.try_emplace(collision.globalIndex());
    if (isNew) {
      it->second = selectV0s<IsMC, v0Type>(collision, v0s, opts, mcParticlesOpt);
    }
    return it->second;
  };
}

} // namespace o2::pwglf::phistrangeselection

#endif // PWGLF_UTILS_PHISTRANGESELECTIONMODULE_H_
