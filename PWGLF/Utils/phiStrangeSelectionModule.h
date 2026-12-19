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

// The associated species of the analysis, in the order of the task's arrays. Xi and Omega count both charges, as
// the reduced tables do; Lambda and AntiLambda are two, two hypotheses on the same neutral V0
enum AssocPartType { kK0S = 0,
                     kLambda,
                     kAntiLambda,
                     kXi,
                     kOmega,
                     kPion,
                     kAssocPartSize };

// The PDG code of the species: the particle for Xi, Omega and pi, whose antiparticles are -code
template <AssocPartType assocPartType>
constexpr int getPdgCode()
{
  if constexpr (assocPartType == kK0S) {
    return PDG_t::kK0Short;
  } else if constexpr (assocPartType == kLambda) {
    return PDG_t::kLambda0;
  } else if constexpr (assocPartType == kAntiLambda) {
    return PDG_t::kLambda0Bar;
  } else if constexpr (assocPartType == kXi) {
    return PDG_t::kXiMinus;
  } else if constexpr (assocPartType == kOmega) {
    return PDG_t::kOmegaMinus;
  } else {
    static_assert(assocPartType == kPion, "no PDG code for this species");
    return PDG_t::kPiPlus;
  }
}

// The rapidity of a candidate under the hypothesis of its species, from the column named after it: the integer argument
// of rapidity() counts differently in the V0 tables (0 K0S, 1-2 Lambda) and in the cascade tables (0-1 Xi, 2-3 Omega)
template <AssocPartType assocPartType, typename TCand>
float candidateRapidity(TCand const& cand)
{
  if constexpr (assocPartType == kK0S) {
    return cand.yK0Short();
  } else if constexpr (assocPartType == kLambda || assocPartType == kAntiLambda) {
    return cand.yLambda();
  } else if constexpr (assocPartType == kXi) {
    return cand.yXi();
  } else {
    static_assert(assocPartType == kOmega, "no rapidity hypothesis for this species");
    return cand.yOmega();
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

// The daughter-track cuts are those of V0SelectionConfigurables, written again with the kaon for the bachelor of the
// Omega, so that V0s and cascades are varied independently
struct CascadeSelectionConfigurables : o2::framework::ConfigurableGroup {
  std::string prefix = "cascadeSelectionOpts";

  // Daughter tracks
  o2::framework::Configurable<float> etaMax{"etaMax", 0.8f, "eta max"};
  o2::framework::Configurable<float> nSigmaCutTPCSecPion{"nSigmaCutTPCSecPion", 4.0f, "Value of the TPC Nsigma cut for secondary Pions"};
  o2::framework::Configurable<float> nSigmaCutTPCSecKaon{"nSigmaCutTPCSecKaon", 4.0f, "Value of the TPC Nsigma cut for secondary Kaons"};
  o2::framework::Configurable<float> nSigmaCutTPCSecProton{"nSigmaCutTPCSecProton", 4.0f, "Value of the TPC Nsigma cut for secondary Protons"};
  o2::framework::Configurable<int> minTPCnClsFound{"minTPCnClsFound", 70, "min number of found TPC clusters"};
  o2::framework::Configurable<int> minNCrossedRowsTPC{"minNCrossedRowsTPC", 70, "min number of TPC crossed rows"};
  o2::framework::Configurable<float> maxChi2TPC{"maxChi2TPC", 4.0f, "max chi2 per cluster TPC"};

  // Cascade, a few topological cuts
  o2::framework::Configurable<float> dcaBachToPV{"dcaBachToPV", 0.05f, "DCA Bach To PV"};
  o2::framework::Configurable<bool> applyDcaV0ToPVCut{"applyDcaV0ToPVCut", false, "Apply the minimum DCA of the V0 to the PV (dcaV0ToPVXi, dcaV0ToPVOmega)"};
  o2::framework::Configurable<bool> applyBachBaryonCut{"applyBachBaryonCut", false, "Apply the minimum DCAxy to the PV of the bachelor-baryon pair (dcaBachBaryonXi, dcaBachBaryonOmega)"};
  o2::framework::Configurable<bool> applyLambdaMassWindow{"applyLambdaMassWindow", false, "Apply the Lambda mass window to the V0 (massWindowLambdaXi, massWindowLambdaOmega)"};
  o2::framework::Configurable<bool> applyCtauCut{"applyCtauCut", false, "Apply the proper decay length cuts (ctauXi, ctauOmega)"};
  o2::framework::Configurable<float> yAcceptance{"yAcceptance", 0.5f, "Rapidity acceptance"};
  o2::framework::Configurable<bool> vetoXiInOmega{"vetoXiInOmega", false, "Reject Omega candidates within rejMassXiInOmega of the Xi mass"};

  // Xi
  o2::framework::Configurable<float> dcaPosToPVXi{"dcaPosToPVXi", 0.06f, "Xi: DCA Pos To PV"};
  o2::framework::Configurable<float> dcaNegToPVXi{"dcaNegToPVXi", 0.06f, "Xi: DCA Neg To PV"};
  o2::framework::Configurable<float> dcaV0DauXi{"dcaV0DauXi", 0.5f, "Xi: DCA V0 Daughters"};
  o2::framework::Configurable<float> dcaCascDauXi{"dcaCascDauXi", 0.25f, "Xi: DCA Cascade Daughters (bachelor and V0)"};
  o2::framework::Configurable<float> dcaV0ToPVXi{"dcaV0ToPVXi", 0.03f, "Xi: DCA V0 To PV"};
  o2::framework::Configurable<float> dcaBachBaryonXi{"dcaBachBaryonXi", 0.02f, "Xi: minimum DCAxy to PV of the bachelor-baryon pair"};
  o2::framework::Configurable<float> v0CosPAXi{"v0CosPAXi", 0.9876f, "Xi V0 CosPA"};
  o2::framework::Configurable<float> cosPAXi{"cosPAXi", 0.9947f, "Xi CosPA"};
  o2::framework::Configurable<float> v0RadiusXi{"v0RadiusXi", 1.2f, "V0 decay radius"};
  o2::framework::Configurable<float> radiusXi{"radiusXi", 1.0f, "Xi decay radius"};
  o2::framework::Configurable<float> massWindowLambdaXi{"massWindowLambdaXi", 0.0116f, "Xi: maximum |m(V0) - m(Lambda)| (GeV/c2)"};
  o2::framework::Configurable<float> ctauXi{"ctauXi", 22.6f, "Xi: maximum proper decay length L m / p (cm); the note's 4.6 c tau, with c tau = 4.91 cm (PDG)"};
  o2::framework::Configurable<float> minPtXi{"minPtXi", 0.8f, "Xi min pt"};

  // Omega
  o2::framework::Configurable<float> dcaPosToPVOmega{"dcaPosToPVOmega", 0.05f, "Omega: DCA Pos To PV"};
  o2::framework::Configurable<float> dcaNegToPVOmega{"dcaNegToPVOmega", 0.05f, "Omega: DCA Neg To PV"};
  o2::framework::Configurable<float> dcaV0DauOmega{"dcaV0DauOmega", 0.4f, "Omega: DCA V0 Daughters"};
  o2::framework::Configurable<float> dcaCascDauOmega{"dcaCascDauOmega", 0.8f, "Omega: DCA Cascade Daughters (bachelor and V0)"};
  o2::framework::Configurable<float> dcaV0ToPVOmega{"dcaV0ToPVOmega", 0.04f, "Omega: DCA V0 To PV"};
  o2::framework::Configurable<float> dcaBachBaryonOmega{"dcaBachBaryonOmega", 0.015f, "Omega: minimum DCAxy to PV of the bachelor-baryon pair"};
  o2::framework::Configurable<float> v0CosPAOmega{"v0CosPAOmega", 0.985f, "Omega V0 CosPA"};
  o2::framework::Configurable<float> cosPAOmega{"cosPAOmega", 0.99f, "Omega CosPA"};
  o2::framework::Configurable<float> v0RadiusOmega{"v0RadiusOmega", 1.2f, "V0 decay radius"};
  o2::framework::Configurable<float> radiusOmega{"radiusOmega", 0.8f, "Omega decay radius"};
  o2::framework::Configurable<float> massWindowLambdaOmega{"massWindowLambdaOmega", 0.0075f, "Omega: maximum |m(V0) - m(Lambda)| (GeV/c2)"};
  o2::framework::Configurable<float> ctauOmega{"ctauOmega", 17.2f, "Omega: maximum proper decay length L m / p (cm); the note's 7 c tau, with c tau = 2.461 cm (PDG)"};
  o2::framework::Configurable<float> rejMassXiInOmega{"rejMassXiInOmega", 0.01f, "Omega: reject candidates within this distance of the Xi mass (GeV/c2)"};
  o2::framework::Configurable<float> minPtOmega{"minPtOmega", 0.8f, "Omega min pt"};
};

// The tables the selections read: the V0s and the cascades (in MC with their labels), filtered by makeV0PreFilter and
// makeCascadePreFilter, and the daughter tracks of both with the TPC PID
using FilteredV0s = o2::soa::Filtered<o2::aod::V0Datas>;
using FilteredMCV0s = o2::soa::Filtered<o2::soa::Join<o2::aod::V0Datas, o2::aod::McV0Labels>>;
using FilteredCascades = o2::soa::Filtered<o2::aod::CascDatas>;
using FilteredMCCascades = o2::soa::Filtered<o2::soa::Join<o2::aod::CascDatas, o2::aod::McCascLabels>>;
using DauTracks = o2::soa::Join<o2::aod::TracksIU, o2::aod::TracksExtra, o2::aod::pidTPCFullPi, o2::aod::pidTPCFullKa, o2::aod::pidTPCFullPr>;
using DauMCTracks = o2::soa::Join<DauTracks, o2::aod::McTrackLabels>;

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

// As makeV0PreFilter, for the cascades
inline o2::framework::expressions::Filter makeCascadePreFilter(CascadeSelectionConfigurables const& opts)
{
  using namespace o2::framework::expressions;
  return nabs(o2::aod::cascdata::dcabachtopv) > opts.dcaBachToPV;
}

// Quality of a daughter track of a V0 or a cascade, with the cuts of its group (both have the same keys)
template <typename TTrack, typename TSelectionOpts>
bool selectDaughterTrack(TTrack const& track, TSelectionOpts const& opts)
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

// V0 selection, beyond the Filter on the daughters' DCAs. The TPC PID of the daughters is applied in data only. The
// caller subscribes to DauTracks (DauMCTracks in MC), the table the daughters are read from
template <bool IsMC, AssocPartType assocPartType, typename TV0, typename TCollision>
bool selectV0(TV0 const& v0, TCollision const& collision, V0SelectionConfigurables const& opts)
{
  static_assert(assocPartType == kK0S || assocPartType == kLambda || assocPartType == kAntiLambda, "selectV0 is for the V0 species");
  using TDauTracks = std::conditional_t<IsMC, DauMCTracks, DauTracks>;

  const auto& posDaughterTrack = v0.template posTrack_as<TDauTracks>();
  const auto& negDaughterTrack = v0.template negTrack_as<TDauTracks>();
  if (!selectDaughterTrack(posDaughterTrack, opts) || !selectDaughterTrack(negDaughterTrack, opts)) {
    return false;
  }

  if constexpr (!IsMC) {
    const float maxNSigmaPion = opts.nSigmaCutTPCSecPion.value;
    const float maxNSigmaProton = opts.nSigmaCutTPCSecProton.value;
    if constexpr (assocPartType == kK0S) {
      if (std::abs(posDaughterTrack.tpcNSigmaPi()) > maxNSigmaPion || std::abs(negDaughterTrack.tpcNSigmaPi()) > maxNSigmaPion) {
        return false;
      }
    } else if constexpr (assocPartType == kLambda) {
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
  if (std::abs(candidateRapidity<assocPartType>(v0)) > opts.yAcceptance.value) {
    return false;
  }

  constexpr bool IsK0S = assocPartType == kK0S;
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

// Cascade selection, beyond the Filter on the bachelor's DCA. Xi and Omega of both charges: the charge, which the
// cascade carries, says which daughter of the V0 is the baryon and, in MC, the sign of the PDG code to expect. The TPC
// PID of the daughters is applied in data only. The caller subscribes to DauTracks (DauMCTracks in MC)
template <bool IsMC, AssocPartType assocPartType, typename TCascade, typename TCollision>
bool selectCascade(TCascade const& cascade, TCollision const& collision, CascadeSelectionConfigurables const& opts)
{
  static_assert(assocPartType == kXi || assocPartType == kOmega, "selectCascade is for Xi and Omega");
  using TDauTracks = std::conditional_t<IsMC, DauMCTracks, DauTracks>;
  constexpr double MassLambda = o2::constants::physics::MassLambda0;
  constexpr double MassXi = o2::constants::physics::MassXiMinus;
  constexpr double MassOmega = o2::constants::physics::MassOmegaMinus;
  constexpr bool IsXi = assocPartType == kXi;

  const auto& posDaughterTrack = cascade.template posTrack_as<TDauTracks>();
  const auto& negDaughterTrack = cascade.template negTrack_as<TDauTracks>();
  const auto& bachDaughterTrack = cascade.template bachelor_as<TDauTracks>();

  if (!selectDaughterTrack(posDaughterTrack, opts) || !selectDaughterTrack(negDaughterTrack, opts) || !selectDaughterTrack(bachDaughterTrack, opts)) {
    return false;
  }

  if constexpr (!IsMC) {
    // Matter (negative) decays to a Lambda, whose proton is the positive daughter; antimatter to an AntiLambda
    const bool isMatter = cascade.sign() < 0;
    const auto& baryonTrack = isMatter ? posDaughterTrack : negDaughterTrack;
    const auto& mesonTrack = isMatter ? negDaughterTrack : posDaughterTrack;
    if (std::abs(baryonTrack.tpcNSigmaPr()) > opts.nSigmaCutTPCSecProton.value) {
      return false;
    }
    if (std::abs(mesonTrack.tpcNSigmaPi()) > opts.nSigmaCutTPCSecPion.value) {
      return false;
    }

    if constexpr (IsXi) {
      if (std::abs(bachDaughterTrack.tpcNSigmaPi()) > opts.nSigmaCutTPCSecPion.value) {
        return false;
      }
    } else {
      if (std::abs(bachDaughterTrack.tpcNSigmaKa()) > opts.nSigmaCutTPCSecKaon.value) {
        return false;
      }
    }
  }

  if (std::abs(candidateRapidity<assocPartType>(cascade)) > opts.yAcceptance.value) {
    return false;
  }

  const float cutDcaPosToPV = IsXi ? opts.dcaPosToPVXi.value : opts.dcaPosToPVOmega.value;
  const float cutDcaNegToPV = IsXi ? opts.dcaNegToPVXi.value : opts.dcaNegToPVOmega.value;
  const float cutDcaV0Dau = IsXi ? opts.dcaV0DauXi.value : opts.dcaV0DauOmega.value;
  const float cutDcaCascDau = IsXi ? opts.dcaCascDauXi.value : opts.dcaCascDauOmega.value;
  const float cutDcaV0ToPV = IsXi ? opts.dcaV0ToPVXi.value : opts.dcaV0ToPVOmega.value;
  const float cutDcaBachBaryon = IsXi ? opts.dcaBachBaryonXi.value : opts.dcaBachBaryonOmega.value;
  const float cutV0CosPA = IsXi ? opts.v0CosPAXi.value : opts.v0CosPAOmega.value;
  const float cutCosPA = IsXi ? opts.cosPAXi.value : opts.cosPAOmega.value;
  const float cutV0Radius = IsXi ? opts.v0RadiusXi.value : opts.v0RadiusOmega.value;
  const float cutRadius = IsXi ? opts.radiusXi.value : opts.radiusOmega.value;
  const float cutMassWindowLambda = IsXi ? opts.massWindowLambdaXi.value : opts.massWindowLambdaOmega.value;
  const float cutCtau = IsXi ? opts.ctauXi.value : opts.ctauOmega.value;
  const float cutMinPt = IsXi ? opts.minPtXi.value : opts.minPtOmega.value;

  const auto& pvx = collision.posX();
  const auto& pvy = collision.posY();
  const auto& pvz = collision.posZ();

  if (std::abs(cascade.dcapostopv()) < cutDcaPosToPV || std::abs(cascade.dcanegtopv()) < cutDcaNegToPV) {
    return false;
  }
  if (cascade.dcaV0daughters() > cutDcaV0Dau || cascade.dcacascdaughters() > cutDcaCascDau) {
    return false;
  }
  if (opts.applyDcaV0ToPVCut.value && cascade.dcav0topv(pvx, pvy, pvz) < cutDcaV0ToPV) {
    return false;
  }
  // The bachelor and the baryon of the V0, fitted by the builder as a pair (bachBaryonDCAxyToPV): in a true cascade
  // they come from two decay vertices and the pair does not point to the PV; when it does, the two are likely the
  // pion and proton of a primary Lambda, joined by an unrelated track into a fake cascade, and such candidates pile
  // up in a structure in the invariant mass
  if (opts.applyBachBaryonCut.value && std::abs(cascade.bachBaryonDCAxyToPV()) < cutDcaBachBaryon) {
    return false;
  }
  if (cascade.v0cosPA(pvx, pvy, pvz) < cutV0CosPA) {
    return false;
  }
  if (cascade.casccosPA(pvx, pvy, pvz) < cutCosPA) {
    return false;
  }
  if (cascade.v0radius() < cutV0Radius) {
    return false;
  }
  if (cascade.cascradius() < cutRadius) {
    return false;
  }
  if (opts.applyLambdaMassWindow.value && std::abs(cascade.mLambda() - MassLambda) > cutMassWindowLambda) {
    return false;
  }
  if constexpr (!IsXi) {
    if (opts.vetoXiInOmega.value && std::abs(cascade.mXi() - MassXi) < opts.rejMassXiInOmega.value) {
      return false;
    }
  }
  // Proper decay length L m / p in cm, as for the V0s (ctauK0S, ctauLambda); computed here, since the cascade tables
  // have no distovertotmom (only the V0 tables do)
  if (opts.applyCtauCut.value) {
    const float decayLength = std::hypot(cascade.x() - pvx, cascade.y() - pvy, cascade.z() - pvz);
    const float properLength = decayLength * (IsXi ? MassXi : MassOmega) / std::hypot(cascade.px(), cascade.py(), cascade.pz());
    if (properLength > cutCtau) {
      return false;
    }
  }
  if (cascade.pt() < cutMinPt) {
    return false;
  }

  return true;
}

// The reconstructed mass of a candidate under the hypothesis of its species
template <AssocPartType assocPartType, typename TCand>
float candidateMass(TCand const& cand)
{
  if constexpr (assocPartType == kK0S) {
    return cand.mK0Short();
  } else if constexpr (assocPartType == kLambda) {
    return cand.mLambda();
  } else if constexpr (assocPartType == kAntiLambda) {
    return cand.mAntiLambda();
  } else if constexpr (assocPartType == kXi) {
    return cand.mXi();
  } else {
    static_assert(assocPartType == kOmega, "no mass hypothesis for this species");
    return cand.mOmega();
  }
}

// The PDG code the MC particle of a selected candidate must have: the species' for a V0; for a cascade, the particle
// if negative and the antiparticle if positive, as the cascade's charge says
template <AssocPartType assocPartType, typename TCand>
int expectedPdgCode(TCand const& cand)
{
  if constexpr (assocPartType == kXi || assocPartType == kOmega) {
    return (cand.sign() < 0 ? 1 : -1) * getPdgCode<assocPartType>();
  } else {
    return getPdgCode<assocPartType>();
  }
}

// The onMcMatched of the Lambda (AntiLambda) feed-down, for forEachSelectedStrangeAssoc: (Lambda pT, mother Xi pT) of
// every candidate matched to a Lambda whose mother is a primary Xi- (histChargedXi of histos) or Xi0 (histNeutralXi),
// their antiparticles for the AntiLambda, whose PDG codes are the opposite. Only primary Xi as mothers, as the
// denominators of phi-strange-correlation count, since a Xi from an Omega decay is part of the Omega's feed-down, not
// of the measured Xi yield. The device chooses the registry and the histograms, this function how they are filled, the
// same in the producer and in phi-strange-correlation
template <AssocPartType assocPartType, typename TRegistry, typename THistCharged, typename THistNeutral>
auto fillFeedDownXi(TRegistry& histos, o2::aod::McParticles const& mcParticles, THistCharged histChargedXi, THistNeutral histNeutralXi)
{
  static_assert(assocPartType == kLambda || assocPartType == kAntiLambda, "the Xi feed-down is of the Lambda and AntiLambda");
  return [&histos, &mcParticles, histChargedXi, histNeutralXi](auto const& v0, auto const& v0McParticle) {
    if (!v0.has_mcMotherParticle()) {
      return;
    }

    const auto mother = mcParticles.rawIteratorAt(v0.mcMotherParticleId());
    if (!mother.isPhysicalPrimary()) {
      return;
    }

    constexpr int PdgSign = assocPartType == kLambda ? 1 : -1;
    if (mother.pdgCode() == PdgSign * PDG_t::kXiMinus) {
      histos.fill(histChargedXi, v0McParticle.pt(), mother.pt());
    } else if (mother.pdgCode() == PdgSign * o2::constants::physics::Pdg::kXi0) {
      histos.fill(histNeutralXi, v0McParticle.pt(), mother.pt());
    }
  };
}

// A V0 or cascade selected in a task, with what the pairs and the efficiency read from a row of the producer's
// tables: the reconstructed mass, pT, y and phi in data; in MC the truth pT, y and phi with the reconstructed mass, as
// the producers write their McReco tables
struct SelectedStrangeAssoc {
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

// What selectStrangeAssocs does by default with each selected candidate matched in MC to its species: nothing
struct IgnoreMcMatched {
  template <typename TCand, typename TMcParticle>
  void operator()(TCand const& /*cand*/, TMcParticle const& /*mcParticle*/) const
  {
  }
};

// The candidates of species assocPartType of one collision, V0s or cascades, that pass the cuts of opts (the group of
// their family), as the producers select them: onSelected(selected) is called on each, with the values a row of the
// producer's tables holds. In MC only the physical primaries of that species are passed on, and
// onMcMatched(cand, mcParticle) is called on every selected candidate matched to a particle of that species, before the
// primary check: the Lambda feed-down counts the secondaries, which onSelected does not see
template <bool IsMC, AssocPartType assocPartType, typename TCollision, typename TCands, typename TSelectionOpts, typename TOnSelected, typename TOnMcMatched = IgnoreMcMatched>
void forEachSelectedStrangeAssoc(TCollision const& collision, TCands const& cands, TSelectionOpts const& opts, TOnSelected onSelected,
                                 std::optional<std::reference_wrapper<const o2::aod::McParticles>> mcParticlesOpt = std::nullopt,
                                 TOnMcMatched onMcMatched = {})
{
  for (const auto& cand : cands) {
    if constexpr (assocPartType == kXi || assocPartType == kOmega) {
      if (!selectCascade<IsMC, assocPartType>(cand, collision, opts)) {
        continue;
      }
    } else {
      if (!selectV0<IsMC, assocPartType>(cand, collision, opts)) {
        continue;
      }
    }

    const float mass = candidateMass<assocPartType>(cand);
    if constexpr (IsMC) {
      if (!cand.has_mcParticle() || !mcParticlesOpt) {
        continue;
      }
      const auto& mcParticles = mcParticlesOpt->get();
      const auto mcParticle = mcParticles.rawIteratorAt(cand.mcParticleId());
      if (mcParticle.pdgCode() != expectedPdgCode<assocPartType>(cand)) {
        continue;
      }
      onMcMatched(cand, mcParticle);
      if (!mcParticle.isPhysicalPrimary()) {
        continue;
      }
      onSelected(SelectedStrangeAssoc{mass, mcParticle.pt(), mcParticle.y(), mcParticle.phi()});
    } else {
      onSelected(SelectedStrangeAssoc{mass, cand.pt(), candidateRapidity<assocPartType>(cand), cand.phi()});
    }
  }
}

// The same candidates collected, for a task that pairs them
template <bool IsMC, AssocPartType assocPartType, typename TCollision, typename TCands, typename TSelectionOpts, typename TOnMcMatched = IgnoreMcMatched>
std::vector<SelectedStrangeAssoc> selectStrangeAssocs(TCollision const& collision, TCands const& cands, TSelectionOpts const& opts,
                                                      std::optional<std::reference_wrapper<const o2::aod::McParticles>> mcParticlesOpt = std::nullopt,
                                                      TOnMcMatched onMcMatched = {})
{
  std::vector<SelectedStrangeAssoc> selected;
  forEachSelectedStrangeAssoc<IsMC, assocPartType>(
    collision, cands, opts, [&selected](SelectedStrangeAssoc const& cand) { selected.push_back(cand); }, mcParticlesOpt, onMcMatched);
  return selected;
}

// For the mixed event: a function of (collision, its candidates) that selects the candidates of each collision once
// per DF, not at every mixing the collision enters. It keeps a reference to opts, the device's member
template <bool IsMC, AssocPartType assocPartType, typename TSelectionOpts>
auto selectStrangeAssocsOncePerCollision(TSelectionOpts const& opts,
                                         std::optional<std::reference_wrapper<const o2::aod::McParticles>> mcParticlesOpt = std::nullopt)
{
  return [&opts, mcParticlesOpt, selected = std::unordered_map<int64_t, std::vector<SelectedStrangeAssoc>>{}](auto const& collision, auto const& cands) mutable -> std::vector<SelectedStrangeAssoc> const& {
    auto [it, isNew] = selected.try_emplace(collision.globalIndex());
    if (isNew) {
      it->second = selectStrangeAssocs<IsMC, assocPartType>(collision, cands, opts, mcParticlesOpt);
    }
    return it->second;
  };
}

} // namespace o2::pwglf::phistrangeselection

#endif // PWGLF_UTILS_PHISTRANGESELECTIONMODULE_H_
