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

#include "PWGLF/DataModel/LFPhiStrangeCorrelationTables.h"
#include "PWGLF/DataModel/LFStrangenessTables.h"

#include "Common/Core/RecoDecay.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CommonConstants/PhysicsConstants.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/Configurable.h>
#include <Framework/Expressions.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/Logger.h>
#include <ReconstructionDataFormats/PID.h>

#include <Math/Vector4D.h>
#include <Math/Vector4Dfwd.h>
#include <TMCProcess.h>
#include <TPDGCode.h>

#include <fmt/format.h>
#include <fmt/ranges.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <optional>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace o2::pwglf::phistrangeselection
{

// The associated species of the analysis, in the order of the task's arrays. Xi and Omega count both charges, as
// the reduced tables do; Lambda and AntiLambda are two, two hypotheses on the same neutral V0
enum AssocPartType { kK0S = 0,
                     kLambda,
                     kAntiLambda,
                     kXi,
                     kOmega,
                     kPion,
                     kAssocPartSize };

// Their names, in the configurables and in the names of the histograms
inline constexpr std::array<std::string_view, kAssocPartSize> AssocParticleLabels{"K0S", "Lambda", "AntiLambda", "Xi", "Omega", "Pi"};

// From the names in a configurable (key) to the species they turn on, among the allowed ones: which a device handles
template <std::size_t N>
std::array<bool, kAssocPartSize> activeByName(std::vector<std::string> const& names, std::array<AssocPartType, N> const& allowed, std::string_view key)
{
  std::array<bool, kAssocPartSize> active{};
  for (const auto& name : names) {
    const auto species = std::ranges::find(allowed, name, [](AssocPartType assocPartType) { return AssocParticleLabels[assocPartType]; });
    if (species == allowed.end()) {
      std::vector<std::string_view> allowedNames;
      std::ranges::transform(allowed, std::back_inserter(allowedNames), [](AssocPartType assocPartType) { return AssocParticleLabels[assocPartType]; });
      LOG(fatal) << key << ": unknown species '" << name << "', expected any of " << fmt::format("{}", fmt::join(allowedNames, ", "));
    }
    active[*species] = true;
  }
  return active;
}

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

// The numerators of the Lambda (AntiLambda) feed-down matrix, (Lambda pT, mother Xi pT), the charged and the neutral
// mother apart: their sum subtracts the Xi0 with the generator's Xi-/Xi0 ratio, twice the charged one is the
// alternative. Booked in directory dir ("" for the root, otherwise ending in '/'), with the Lambda and Xi pT axes of
// the device. The names and axes of the histograms this header fills are written here, once for the producers and the
// task; the device chooses the directory, HIST("") for the root (HIST("") + HIST(name) is HIST(name))
template <AssocPartType assocPartType, typename TRegistry>
void addFeedDownXiHistos(TRegistry& histos, std::string const& dir, o2::framework::AxisSpec const& ptLambdaAxis, o2::framework::AxisSpec const& ptXiAxis)
{
  static_assert(assocPartType == kLambda || assocPartType == kAntiLambda, "the Xi feed-down is of the Lambda and AntiLambda");
  using o2::framework::kTH2F;
  constexpr bool IsLambda = assocPartType == kLambda;
  const std::string name = fmt::format("{}h2{}From", dir, AssocParticleLabels[assocPartType]);
  histos.add((name + "ChargedXi").c_str(), IsLambda ? "#Lambda from #Xi^{-}" : "#bar{#Lambda} from #bar{#Xi}^{+}", kTH2F, {ptLambdaAxis, ptXiAxis});
  histos.add((name + "NeutralXi").c_str(), IsLambda ? "#Lambda from #Xi^{0}" : "#bar{#Lambda} from #bar{#Xi}^{0}", kTH2F, {ptLambdaAxis, ptXiAxis});
}

// The onMcMatched of the Lambda (AntiLambda) feed-down, for forEachSelectedStrangeAssoc: (Lambda pT, mother Xi pT) of
// every candidate matched to a Lambda whose mother is a primary Xi- or Xi0, in the histograms of addFeedDownXiHistos in
// directory dir (a HIST); their antiparticles for the AntiLambda, whose PDG codes are the opposite. Only primary Xi as
// mothers, as the denominators of phi-strange-correlation count, since a Xi from an Omega decay is part of the Omega's
// feed-down, not of the measured Xi yield
template <AssocPartType assocPartType, typename TRegistry, typename TDir>
auto fillFeedDownXi(TRegistry& histos, TDir dir, o2::aod::McParticles const& mcParticles)
{
  static_assert(assocPartType == kLambda || assocPartType == kAntiLambda, "the Xi feed-down is of the Lambda and AntiLambda");
  return [&histos, dir, &mcParticles](auto const& v0, auto const& v0McParticle) {
    if (!v0.has_mcMotherParticle()) {
      return;
    }

    const auto mother = mcParticles.rawIteratorAt(v0.mcMotherParticleId());
    if (!mother.isPhysicalPrimary()) {
      return;
    }

    constexpr int PdgSign = assocPartType == kLambda ? 1 : -1;
    if (mother.pdgCode() == PdgSign * PDG_t::kXiMinus) {
      histos.fill(dir + HIST("h2") + HIST(AssocParticleLabels[assocPartType]) + HIST("FromChargedXi"), v0McParticle.pt(), mother.pt());
    } else if (mother.pdgCode() == PdgSign * o2::constants::physics::Pdg::kXi0) {
      histos.fill(dir + HIST("h2") + HIST(AssocParticleLabels[assocPartType]) + HIST("FromNeutralXi"), v0McParticle.pt(), mother.pt());
    }
  };
}

// A V0, cascade or phi meson selected in a task, with what the pairs and the efficiency read from a row of the
// producer's tables: the reconstructed mass, pT, y and phi in data; in MC the truth pT, y and phi with the
// reconstructed mass, as the producers write their McReco tables
struct SelectedCandidate {
  float mass;
  float ptValue;
  float yValue;
  float phiValue;

  [[nodiscard]] float m() const { return mass; }
  [[nodiscard]] float pt() const { return ptValue; }
  [[nodiscard]] float y() const { return yValue; }
  [[nodiscard]] float phi() const { return phiValue; }
  [[nodiscard]] bool inMassRegion(float minM, float maxM) const { return o2::aod::lf_selection_mass::isInMassRegion(mass, minM, maxM); }
};

// The McParticles argument of the selections in the data, which have none. In MC the selections need the McParticles,
// without them no candidate would pass: each loop asks for them in MC and only there (McParticlesMatch), so that
// forgetting them, or passing them to a selection of the data, does not compile
struct NoMcParticles {
};

template <bool IsMC, typename TMcParticles>
inline constexpr bool McParticlesMatch = IsMC != std::is_same_v<TMcParticles, NoMcParticles>;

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
template <bool IsMC, AssocPartType assocPartType, typename TCollision, typename TCands, typename TSelectionOpts, typename TOnSelected, typename TMcParticles = NoMcParticles, typename TOnMcMatched = IgnoreMcMatched>
void forEachSelectedStrangeAssoc(TCollision const& collision, TCands const& cands, TSelectionOpts const& opts, TOnSelected onSelected,
                                 TMcParticles const& mcParticles = {}, TOnMcMatched onMcMatched = {})
{
  static_assert(McParticlesMatch<IsMC, TMcParticles>, "the McParticles are passed in MC, and only there");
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
      if (!cand.has_mcParticle()) {
        continue;
      }
      const auto mcParticle = mcParticles.rawIteratorAt(cand.mcParticleId());
      if (mcParticle.pdgCode() != expectedPdgCode<assocPartType>(cand)) {
        continue;
      }
      onMcMatched(cand, mcParticle);
      if (!mcParticle.isPhysicalPrimary()) {
        continue;
      }
      onSelected(SelectedCandidate{.mass = mass, .ptValue = mcParticle.pt(), .yValue = mcParticle.y(), .phiValue = mcParticle.phi()});
    } else {
      onSelected(SelectedCandidate{.mass = mass, .ptValue = cand.pt(), .yValue = candidateRapidity<assocPartType>(cand), .phiValue = cand.phi()});
    }
  }
}

// The same candidates collected, for a task that pairs them
template <bool IsMC, AssocPartType assocPartType, typename TCollision, typename TCands, typename TSelectionOpts, typename TMcParticles = NoMcParticles, typename TOnMcMatched = IgnoreMcMatched>
std::vector<SelectedCandidate> selectStrangeAssocs(TCollision const& collision, TCands const& cands, TSelectionOpts const& opts,
                                                   TMcParticles const& mcParticles = {}, TOnMcMatched onMcMatched = {})
{
  std::vector<SelectedCandidate> selected;
  forEachSelectedStrangeAssoc<IsMC, assocPartType>(
    collision, cands, opts, [&selected](SelectedCandidate const& cand) { selected.push_back(cand); }, mcParticles, onMcMatched);
  return selected;
}

// The mass spectra of the selected V0s and cascades, the inputs of their purity, filled by the producers and by the
// task: the K0S one keeps the name the producer has always given it, which the readers of its output know
inline constexpr std::array<std::string_view, kPion> CandidatesMassHistos{"h3K0sCandidatesMass", "h3LambdaCandidatesMass", "h3AntiLambdaCandidatesMass", "h3XiCandidatesMass", "h3OmegaCandidatesMass"};

// The mass spectrum of species assocPartType, booked in directory dir ("" for the root, otherwise ending in '/')
template <AssocPartType assocPartType, typename TRegistry>
void addCandidatesMassHisto(TRegistry& histos, std::string const& dir, o2::framework::AxisSpec const& multAxis, o2::framework::AxisSpec const& ptAxis)
{
  static_assert(assocPartType < kPion, "the mass spectra are of the V0s and cascades");
  static constexpr std::array<std::string_view, kPion> Titles{"K^{0}_{S}", "#Lambda", "#bar{#Lambda}", "#Xi", "#Omega"};
  static constexpr std::array<std::pair<float, float>, kPion> MassRanges{{{0.45f, 0.55f}, {1.08f, 1.15f}, {1.08f, 1.15f}, {1.2f, 1.4f}, {1.6f, 1.8f}}};

  const auto [minMass, maxMass] = MassRanges[assocPartType];
  const o2::framework::AxisSpec massAxis = {200, minMass, maxMass, "#it{M}_{inv} [GeV/#it{c}^{2}]"};
  histos.add(fmt::format("{}{}", dir, CandidatesMassHistos[assocPartType]).c_str(), fmt::format("{} candidate invariant mass", Titles[assocPartType]).c_str(),
             o2::framework::kTH3F, {multAxis, ptAxis, massAxis});
}

// One selected candidate in the spectrum of addCandidatesMassHisto in directory dir (a HIST)
template <AssocPartType assocPartType, typename TRegistry, typename TDir>
void fillCandidatesMass(TRegistry& histos, TDir dir, float multiplicity, SelectedCandidate const& cand)
{
  histos.fill(dir + HIST(CandidatesMassHistos[assocPartType]), multiplicity, cand.pt(), cand.m());
}

// The default multiplicity and pT edges of the histograms the producers and the task both fill, so that the two are the
// same histograms
inline const std::vector<double> MultEdges{0.0, 1.0, 5.0, 10.0, 15.0, 20.0, 30.0, 40.0, 50.0, 70.0, 100.0};
inline const std::vector<double> PtEdgesK0S{0.0, 0.3, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.3, 3.6, 3.9, 4.2, 4.6, 5.0, 5.4, 5.9, 6.4, 7.0, 8.0, 10.0};
inline const std::vector<double> PtEdgesLambda{0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.3, 3.6, 3.9, 4.2, 4.6, 5.0, 5.4, 5.9, 6.4, 7.0, 8.0, 10.0};
inline const std::vector<double> PtEdgesCascade{0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.3, 3.6, 3.9, 4.2, 4.6, 5.0, 5.4, 5.9, 6.4};
inline const std::vector<double> PtEdgesPion{0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.2, 3.4, 3.6, 3.8, 4.0};
// The mother Xi of the Lambda feed-down, numerators and denominators alike: the cascade edges, extended to the Xi that
// feed the Lambda bins from below and above (0.75-8.6 GeV/c for Lambda in 0.8-6.4)
inline const std::vector<double> PtEdgesXiFeedDown{0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.3, 3.6, 3.9, 4.2, 4.6, 5.0, 5.4, 5.9, 6.4, 7.0, 8.0, 9.0};

// The DCA cut p0 + p1 / pT^p2 of the pion and kaon tracks, in cm
inline float maxDca(std::vector<float> const& params, float pt)
{
  return params.at(0) + (params.at(1) / std::pow(pt, params.at(2)));
}

// ---- Pions ----

// The cuts of the pion tracks, those of pion-track-producer. nSigmaCutTPCPrimPion, nSigmaCutCombinedPi,
// trkPIDspecies, pidTPCMax and pidTOFMax are read only by the commented-out selections below
struct PionSelectionConfigurables : o2::framework::ConfigurableGroup {
  std::string prefix = "pionSelectionOpts";

  o2::framework::Configurable<float> cMinPionPtcut{"cMinPionPtcut", 0.2f, "Track minimum pt cut"};
  // As the etaMax of the phi kaons. With |y| < cfgYAcceptance = 0.5 and pT >= 0.2 GeV/c a pion has |eta| < 0.6, so 0.8
  // removes no track: it is written for the two selections to read alike
  o2::framework::Configurable<float> etaMax{"etaMax", 0.8f, "Maximum |eta| of the pion tracks"};
  o2::framework::Configurable<float> nSigmaCutTPCPrimPion{"nSigmaCutTPCPrimPion", 2.0f, "Value of the TPC Nsigma cut for primary Pions"};
  o2::framework::Configurable<float> nSigmaCutCombinedPi{"nSigmaCutCombinedPi", 2.0f, "Value of the TPC and TOF Nsigma cut for Pions"};

  o2::framework::Configurable<bool> cfgIsTOFChecked{"cfgIsTOFChecked", true, "Is TOF checked in PID for pions"};
  o2::framework::Configurable<std::vector<float>> cMaxDCArToPVPion{"cMaxDCArToPVPion", {0.004f, 0.013f, 1.0f}, "Track DCAr cut to PV for Pions"};
  o2::framework::Configurable<float> cMaxDCAzToPVcut{"cMaxDCAzToPVcut", 2.0f, "Track DCAz cut to PV Maximum"};
  o2::framework::Configurable<bool> cfgIsDCAzParameterized{"cfgIsDCAzParameterized", false, "IsDCAzParameterized"};
  o2::framework::Configurable<std::vector<float>> cMaxDCAzToPVPion{"cMaxDCAzToPVPion", {0.004f, 0.013f, 1.0f}, "Track DCAz cut to PV for Pions"};

  o2::framework::Configurable<int> minTPCnClsFound{"minTPCnClsFound", 70, "min number of found TPC clusters"};
  o2::framework::Configurable<int> minITSnCls{"minITSnCls", 4, "min number of ITS clusters"};

  // o2::framework::Configurable<bool> forceTOF{"forceTOF", false, "force the TOF signal for the PID"};
  // It bounds the TOF requirement and decides where the TOF enters the PID (useTOFInPID)
  o2::framework::Configurable<float> minPtTOFInPID{"minPtTOFInPID", 0.5, "pT from which the TOF is required (cfgIsTOFChecked) and enters the pion PID, here and in the nSigma window of phiStrangeCorrelation"};
  o2::framework::Configurable<std::vector<int>> trkPIDspecies{"trkPIDspecies", std::vector<int>{o2::track::PID::Kaon, o2::track::PID::Proton}, "Trk sel: Particles species for PID rejection, kaon, proton"};
  o2::framework::Configurable<bool> applyElRejection{"applyElRejection", false, "Apply or not the electron rejection"};
  o2::framework::Configurable<std::pair<float, float>> pidRangeTPCEl{"pidRangeTPCEl", {-3.0f, 5.0f}, "nSigma TPC range for electrons"};
  o2::framework::Configurable<float> pidTPCMaxHadrons{"pidTPCMaxHadrons", 3.0f, "maximum nSigma TPC for hadrons"};
  o2::framework::Configurable<float> pidTOFMaxHadrons{"pidTOFMaxHadrons", 3.0f, "maximum nSigma TOF for hadrons"};
  o2::framework::Configurable<std::vector<float>> pidTPCMax{"pidTPCMax", std::vector<float>{3.0f, 3.0f}, "maximum nSigma TPC"};
  o2::framework::Configurable<std::vector<float>> pidTOFMax{"pidTOFMax", std::vector<float>{3.0f, 3.0f}, "maximum nSigma TOF"};

  o2::framework::Configurable<float> cfgYAcceptance{"cfgYAcceptance", 0.5f, "Rapidity acceptance"};
};

// The tracks the pion and kaon selections read: one join for both, so that a task selecting pions and phi subscribes
// to the tracks once
using PidTracks = o2::soa::Join<o2::aod::Tracks, o2::aod::TracksExtra, o2::aod::TracksDCA, o2::aod::TrackSelection,
                                o2::aod::pidTPCFullEl, o2::aod::pidTPCFullPi, o2::aod::pidTPCFullKa, o2::aod::pidTPCFullPr,
                                o2::aod::pidTOFFullPi, o2::aod::pidTOFFullKa, o2::aod::pidTOFFullPr>;
using PidMCTracks = o2::soa::Join<PidTracks, o2::aod::McTrackLabels>;

/*// PID selection for Pions
template <typename T>
bool pidSelectionPion(const T& track, PionSelectionConfigurables const& opts)
{
  for (size_t speciesIndex = 0; speciesIndex < opts.trkPIDspecies.value.size(); ++speciesIndex) {
    auto const& pid = opts.trkPIDspecies.value.at(speciesIndex);
    auto nSigmaTPC = o2::aod::pidutils::tpcNSigma(pid, track);

    if (opts.forceTOF.value && !track.hasTOF()) {
      return false;
    }

    if (speciesIndex == 0) { // First species logic
      if (std::abs(nSigmaTPC) >= opts.pidTPCMax.value.at(speciesIndex)) {
        return false; // TPC check failed
      }
      if (opts.forceTOF.value || (track.pt() >= opts.minPtTOFInPID.value && track.hasTOF())) {
        auto nSigmaTOF = o2::aod::pidutils::tofNSigma(pid, track);
        if (std::abs(nSigmaTOF) >= opts.pidTOFMax.value.at(speciesIndex)) {
          return false; // TOF check failed
        }
      }
    } else {                                                          // Other species logic
      if (std::abs(nSigmaTPC) < opts.pidTPCMax.value.at(speciesIndex)) { // Check TPC nSigma  first
        if (track.hasTOF()) {
          auto nSigmaTOF = o2::aod::pidutils::tofNSigma(pid, track);
          if (std::abs(nSigmaTOF) < opts.pidTOFMax.value.at(speciesIndex)) {
            return false; // Reject if both TPC and TOF are within thresholds
          }
        } else {
          return false; // Reject if only TPC is within threshold and TOF is unavailable
        }
      }
    }
  }

  return true;
}*/

// The TOF enters the pion PID from minPtTOFInPID up and never below, in the K/p rejection and in the nSigma window of
// phiStrangeCorrelation (the UseTOFInPID column). Below the threshold the TPC separates the pion alone; a TOF cut on
// the tracks that happen to have a TOF signal only adds the matching and the mismatch to the efficiency, on a fraction
// of the tracks that changes with pT, and the old fit-based analysis did not use the TOF there either
template <typename TTrack>
bool useTOFInPID(TTrack const& track, PionSelectionConfigurables const& opts)
{
  return track.pt() >= opts.minPtTOFInPID.value && track.hasTOF();
}

// PID Hypotheses rejection for Pions
template <typename TTrack>
bool pidHypothesesRejection(TTrack const& track, PionSelectionConfigurables const& opts)
{
  // Electron rejection (if enabled)
  if (opts.applyElRejection.value) {
    auto nSigmaTPCEl = o2::aod::pidutils::tpcNSigma(o2::track::PID::Electron, track);

    if (nSigmaTPCEl > opts.pidRangeTPCEl.value.first && nSigmaTPCEl < opts.pidRangeTPCEl.value.second) {
      auto nSigmaTPCPi = o2::aod::pidutils::tpcNSigma(o2::track::PID::Pion, track);
      auto nSigmaTPCKa = o2::aod::pidutils::tpcNSigma(o2::track::PID::Kaon, track);
      auto nSigmaTPCPr = o2::aod::pidutils::tpcNSigma(o2::track::PID::Proton, track);

      if (std::abs(nSigmaTPCPi) > opts.pidTPCMaxHadrons.value &&
          std::abs(nSigmaTPCKa) > opts.pidTPCMaxHadrons.value &&
          std::abs(nSigmaTPCPr) > opts.pidTPCMaxHadrons.value) {
        return false;
      }
    }
  }

  // Other hadron species rejection
  for (const auto& pid : {o2::track::PID::Kaon, o2::track::PID::Proton}) {
    auto nSigmaTPC = o2::aod::pidutils::tpcNSigma(pid, track);

    if (std::abs(nSigmaTPC) < opts.pidTPCMaxHadrons.value) {
      // Reject if only TPC is within threshold and TOF is not used or if both TPC and TOF are within thresholds
      if (!useTOFInPID(track, opts) || std::abs(o2::aod::pidutils::tofNSigma(pid, track)) < opts.pidTOFMaxHadrons.value) {
        return false;
      }
    }
  }

  // Other hadron species rejection
  /*for (size_t speciesIndex = 0; speciesIndex < opts.trkPIDspecies.value.size(); ++speciesIndex) {
    auto const& pid = opts.trkPIDspecies.value.at(speciesIndex);
    auto nSigmaTPC = o2::aod::pidutils::tpcNSigma(pid, track);

    if (std::abs(nSigmaTPC) < opts.pidTPCMax.value.at(speciesIndex)) { // Check TPC nSigma first
      if (track.hasTOF()) {
        auto nSigmaTOF = o2::aod::pidutils::tofNSigma(pid, track);
        if (std::abs(nSigmaTOF) < opts.pidTOFMax.value.at(speciesIndex)) {
          return false; // Reject if both TPC and TOF are within thresholds
        }
      } else {
        return false; // Reject if only TPC is within threshold and TOF is unavailable
      }
    }
  }*/

  return true;
}

// Track selection for Pions
template <typename TTrack>
bool selectPionTrack(TTrack const& track, PionSelectionConfigurables const& opts)
{
  if (!track.isGlobalTrackWoDCA()) {
    return false;
  }

  if (track.itsNCls() < opts.minITSnCls.value) {
    return false;
  }
  if (track.tpcNClsFound() < opts.minTPCnClsFound.value) {
    return false;
  }

  if (track.pt() < opts.cMinPionPtcut.value) {
    return false;
  }
  if (std::abs(track.eta()) > opts.etaMax.value) {
    return false;
  }

  if (std::abs(track.dcaXY()) > maxDca(opts.cMaxDCArToPVPion.value, track.pt())) {
    return false;
  }
  if (opts.cfgIsDCAzParameterized.value) {
    if (std::abs(track.dcaZ()) > maxDca(opts.cMaxDCAzToPVPion.value, track.pt())) {
      return false;
    }
  } else {
    if (std::abs(track.dcaZ()) > opts.cMaxDCAzToPVcut.value) {
      return false;
    }
  }

  if (opts.cfgIsTOFChecked.value && track.pt() >= opts.minPtTOFInPID.value && !track.hasTOF()) {
    return false;
  }

  /*if (analysisMode == 1 && !pidSelectionPion(track, opts))
    return false;*/

  if (!pidHypothesesRejection(track, opts)) {
    return false;
  }

  /*
  if (analysisMode == 1) {
    if (track.pt() < opts.minPtTOFInPID.value && std::abs(track.tpcNSigmaPi()) >= opts.nSigmaCutTPCPrimPion.value)
      return false;
    if (opts.cfgIsTOFChecked.value && track.pt() >= opts.minPtTOFInPID.value && (std::pow(track.tofNSigmaPi(), 2) + std::pow(track.tpcNSigmaPi(), 2)) >= std::pow(opts.nSigmaCutCombinedPi.value, 2))
      return false;
  }
  */

  if (std::abs(track.rapidity(o2::constants::physics::MassPiPlus)) > opts.cfgYAcceptance.value) {
    return false;
  }

  return true;
}

// A pion selected in a task, with what the pairs and the efficiency read from a row of pion-track-producer's tables:
// the reconstructed values, in MC as in data
struct SelectedPion {
  float nSigmaTPCValue;
  float nSigmaTOFValue;
  float ptValue;
  float yValue;
  float phiValue;
  bool useTOFInPIDValue;

  [[nodiscard]] float nSigmaTPC() const { return nSigmaTPCValue; }
  [[nodiscard]] float nSigmaTOF() const { return nSigmaTOFValue; }
  [[nodiscard]] float pt() const { return ptValue; }
  [[nodiscard]] float y() const { return yValue; }
  [[nodiscard]] float phi() const { return phiValue; }
  [[nodiscard]] bool useTOFInPID() const { return useTOFInPIDValue; }
  [[nodiscard]] bool inNSigmaRegion(float pidTPCMax, float pidTOFMax) const
  {
    return o2::aod::lf_selection_pion_track::isInNSigmaRegion(nSigmaTPCValue, useTOFInPIDValue, nSigmaTOFValue, pidTPCMax, pidTOFMax);
  }
};

// The histograms of the selected pions, the inputs of the pion purity, of the nSigma-window efficiency and of the
// fraction of primaries, booked in directory dir ("" for the root, otherwise ending in '/')
template <typename TRegistry>
void addPionSelectionHistos(TRegistry& histos, std::string const& dir, o2::framework::AxisSpec const& multAxis, o2::framework::AxisSpec const& ptAxis)
{
  using o2::framework::kTH3F;
  using o2::framework::kTHnSparseF;
  o2::framework::AxisSpec nSigmaTPCPiAxis = {100, -10.0f, 10.0f, "N#sigma_{TPC} #pi"};
  o2::framework::AxisSpec nSigmaTOFPiAxis = {100, -10.0f, 10.0f, "N#sigma_{TOF} #pi"};
  // Wide enough for the DCAxy cut at the lowest pT (0.004 + 0.013 / 0.2 = 0.069 cm with the defaults), so that the
  // templates are not truncated where the secondaries weigh most.
  o2::framework::AxisSpec dcaXYPiAxis = {800, -0.1f, 0.1f, "DCA_{xy} (cm)"};

  // The selected pions split by TOF: with TOF, the TPC and TOF nSigma together; without TOF, the TPC one alone.
  // phiStrangeCorrelation counts in the TPC window alone below minPtTOFInPID and in both windows above it
  // (useTOFInPID), so fits of these give the purity and the nSigma-window efficiency of the counted sample, which
  // separate TPC and TOF distributions over every track cannot. Those are projections of these two: the TPC one is the
  // sparse projected on its TPC axis plus the tracks without TOF; the TOF one is the sparse projected on its TOF axis,
  // the tracks without TOF being in its underflow. Below the threshold, the tracks with TOF also show what a TOF cut
  // would remove there
  histos.add((dir + "h4PionTPCTOFnSigma").c_str(), "Pion TPC and TOF nSigma, tracks with TOF", kTHnSparseF, {multAxis, ptAxis, nSigmaTPCPiAxis, nSigmaTOFPiAxis});
  histos.add((dir + "h3PionTPCnSigmaNoTOF").c_str(), "Pion TPC nSigma, tracks without TOF", kTH3F, {multAxis, ptAxis, nSigmaTPCPiAxis});
  // The same for the true primary pions, to compare the nSigma shapes of data and MC
  histos.add((dir + "h4RecMCPionTPCTOFnSigma").c_str(), "True primary pion TPC and TOF nSigma, tracks with TOF", kTHnSparseF, {multAxis, ptAxis, nSigmaTPCPiAxis, nSigmaTOFPiAxis});
  histos.add((dir + "h3RecMCPionTPCnSigmaNoTOF").c_str(), "True primary pion TPC nSigma, tracks without TOF", kTH3F, {multAxis, ptAxis, nSigmaTPCPiAxis});

  // The data to fit with the templates below: every selected track, so with whatever is not a pion among them. In
  // multiplicity too, as the nSigma ones: the fraction of secondaries from weak decays follows the K0S/pi and
  // Lambda/pi ratios, which rise with multiplicity, so the primary fraction is looked at per class before it is
  // integrated
  histos.add((dir + "h3PionDCAxy").c_str(), "Dcaxy distribution vs pt for selected Pion tracks", kTH3F, {multAxis, ptAxis, dcaXYPiAxis});
  histos.add((dir + "h3RecMCDCAxyPrimPi").c_str(), "Dcaxy distribution vs pt for Primary Pions", kTH3F, {multAxis, ptAxis, dcaXYPiAxis});
  histos.add((dir + "h3RecMCDCAxySecWeakDecayPi").c_str(), "Dcaxy distribution vs pt for Secondary Pions from Weak Decay", kTH3F, {multAxis, ptAxis, dcaXYPiAxis});
  histos.add((dir + "h3RecMCDCAxySecMaterialPi").c_str(), "Dcaxy distribution vs pt for Secondary Pions from Material", kTH3F, {multAxis, ptAxis, dcaXYPiAxis});
}

// Fills the histograms of addPionSelectionHistos, in the registry and directory (a HIST) of a device, at the
// multiplicity of the collision (the generated one in MC, as for the efficiencies)
template <typename TRegistry, typename TDir>
struct PionSelectionHistos {
  TRegistry* histos;
  TDir dir;
  float multiplicity;

  // Every selected track, whatever it is: the distributions that are fitted in data. In MC too, before any truth
  // requirement (muons, electrons, kaons, protons, secondary and fake tracks included): against the true primary pions,
  // the difference is what is not a primary pion, inside the nSigma windows as well, where no fit of the data can
  // separate it
  template <typename TTrack>
  void selectedTrack(TTrack const& track) const
  {
    if (track.hasTOF()) {
      histos->fill(dir + HIST("h4PionTPCTOFnSigma"), multiplicity, track.pt(), track.tpcNSigmaPi(), track.tofNSigmaPi());
    } else {
      histos->fill(dir + HIST("h3PionTPCnSigmaNoTOF"), multiplicity, track.pt(), track.tpcNSigmaPi());
    }
    histos->fill(dir + HIST("h3PionDCAxy"), multiplicity, track.pt(), track.dcaXY());
  }

  // Every selected track matched to a pion in MC: the DCA templates by origin, and the nSigma of the primaries
  template <typename TTrack, typename TMcParticle>
  void matchedPion(TTrack const& track, TMcParticle const& mcParticle) const
  {
    if (!mcParticle.isPhysicalPrimary()) {
      if (mcParticle.getProcess() == TMCProcess::kPDecay) { // Selection of secondary pions from weak decay
        histos->fill(dir + HIST("h3RecMCDCAxySecWeakDecayPi"), multiplicity, track.pt(), track.dcaXY());
      } else { // Selection of secondary pions from material interactions
        histos->fill(dir + HIST("h3RecMCDCAxySecMaterialPi"), multiplicity, track.pt(), track.dcaXY());
      }
      return;
    }

    histos->fill(dir + HIST("h3RecMCDCAxyPrimPi"), multiplicity, track.pt(), track.dcaXY());
    if (track.hasTOF()) {
      histos->fill(dir + HIST("h4RecMCPionTPCTOFnSigma"), multiplicity, track.pt(), track.tpcNSigmaPi(), track.tofNSigmaPi());
    } else {
      histos->fill(dir + HIST("h3RecMCPionTPCnSigmaNoTOF"), multiplicity, track.pt(), track.tpcNSigmaPi());
    }
  }
};

// The histograms of the selected pions not filled, where a device selects pions only to pair them
struct NoPionSelectionHistos {
  template <typename TTrack>
  void selectedTrack(TTrack const& /*track*/) const
  {
  }
  template <typename TTrack, typename TMcParticle>
  void matchedPion(TTrack const& /*track*/, TMcParticle const& /*mcParticle*/) const
  {
  }
};

// The pions of one collision that pass the cuts of opts, as pion-track-producer selects them: onSelected(selected) is
// called on each, with the values a row of its tables holds. In MC only the physical primary pions are passed on.
// pionHistos fills the histograms of the selected pions (PionSelectionHistos) or nothing (NoPionSelectionHistos)
template <bool IsMC, typename TTracks, typename TOnSelected, typename TMcParticles = NoMcParticles, typename TPionHistos = NoPionSelectionHistos>
void forEachSelectedPion(TTracks const& tracks, PionSelectionConfigurables const& opts, TOnSelected onSelected,
                         TMcParticles const& mcParticles = {}, TPionHistos const& pionHistos = {})
{
  static_assert(McParticlesMatch<IsMC, TMcParticles>, "the McParticles are passed in MC, and only there");
  for (const auto& track : tracks) {
    if (!selectPionTrack(track, opts)) {
      continue;
    }

    pionHistos.selectedTrack(track);

    if constexpr (IsMC) {
      if (!track.has_mcParticle()) {
        continue;
      }
      const auto mcParticle = mcParticles.rawIteratorAt(track.mcParticleId());
      if (std::abs(mcParticle.pdgCode()) != PDG_t::kPiPlus) {
        continue;
      }
      pionHistos.matchedPion(track, mcParticle);
      if (!mcParticle.isPhysicalPrimary()) {
        continue;
      }
    }
    onSelected(SelectedPion{.nSigmaTPCValue = track.tpcNSigmaPi(), .nSigmaTOFValue = track.tofNSigmaPi(), .ptValue = track.pt(), .yValue = track.rapidity(o2::constants::physics::MassPiPlus), .phiValue = track.phi(), .useTOFInPIDValue = useTOFInPID(track, opts)});
  }
}

// The same pions collected, for a task that pairs them
template <bool IsMC, typename TTracks, typename TMcParticles = NoMcParticles, typename TPionHistos = NoPionSelectionHistos>
std::vector<SelectedPion> selectPions(TTracks const& tracks, PionSelectionConfigurables const& opts,
                                      TMcParticles const& mcParticles = {}, TPionHistos const& pionHistos = {})
{
  std::vector<SelectedPion> selected;
  forEachSelectedPion<IsMC>(
    tracks, opts, [&selected](SelectedPion const& pion) { selected.push_back(pion); }, mcParticles, pionHistos);
  return selected;
}

// ---- Phi mesons ----

// The cuts of the phi candidates, those of phi-meson-cand-producer: its kaon tracks, then the K+K- pairs, and which
// generated phi make an event with a phi. cfgIsDCAzParameterized is read by no selection
struct PhiSelectionConfigurables : o2::framework::ConfigurableGroup {
  std::string prefix = "phiSelectionOpts";

  o2::framework::Configurable<float> cfgCutCharge{"cfgCutCharge", 0.0f, "Cut on charge"};
  o2::framework::Configurable<bool> cfgGlobalWoDCATrack{"cfgGlobalWoDCATrack", true, "Global track selection without DCA"};
  o2::framework::Configurable<bool> cfgPVContributor{"cfgPVContributor", true, "PV contributor track selection"};
  o2::framework::Configurable<float> cMinKaonPtcut{"cMinKaonPtcut", 0.15f, "Track minimum pt cut"};
  o2::framework::Configurable<float> etaMax{"etaMax", 0.8f, "Maximum |eta| of the kaons, reconstructed and generated"};
  o2::framework::Configurable<float> pTToUseTOF{"pTToUseTOF", 0.5f, "pT above which use TOF"};
  o2::framework::Configurable<float> cMaxDCAzToPVcut{"cMaxDCAzToPVcut", 2.0f, "Track DCAz cut to PV Maximum"};
  o2::framework::Configurable<std::vector<float>> cMaxDCArToPVPhi{"cMaxDCArToPVPhi", {0.004f, 0.013f, 1.0f}, "Track DCAr cut to PV for Phi"};
  o2::framework::Configurable<bool> cfgIsDCAzParameterized{"cfgIsDCAzParameterized", false, "IsDCAzParameterized"};
  o2::framework::Configurable<float> nSigmaCutTPCKa{"nSigmaCutTPCKa", 3.0f, "Value of the TPC Nsigma cut for Kaons"};
  o2::framework::Configurable<float> nSigmaCutCombinedKa{"nSigmaCutCombinedKa", 3.0f, "Value of the TPC and TOF Nsigma cut for Kaons"};
  o2::framework::Configurable<int> minTPCnClsFound{"minTPCnClsFound", 70, "min number of found TPC clusters"};

  o2::framework::Configurable<float> maxMPhi{"maxMPhi", 1.5f, "Maximum mass for Phi candidates"};
  o2::framework::Configurable<float> minPhiPt{"minPhiPt", 0.4f, "Minimum pT for Phi candidates"};
  o2::framework::Configurable<float> cfgYAcceptance{"cfgYAcceptance", 0.5f, "Rapidity acceptance"};

  o2::framework::Configurable<bool> trueGenPhi{"trueGenPhi", false, "Phi trigger in MC Collisions: false - gen K+K- pair, true - gen phi meson decaying to K+K-"};
};

// A kaon track of a phi candidate: track quality, then the TPC nSigma below pTToUseTOF and the combined TPC and TOF one
// above it
template <typename TTrack>
bool selectKaonTrack(TTrack const& track, PhiSelectionConfigurables const& opts)
{
  if (opts.cfgGlobalWoDCATrack.value && !track.isGlobalTrackWoDCA()) {
    return false;
  }
  if (opts.cfgPVContributor.value && !track.isPVContributor()) {
    return false;
  }
  if (track.tpcNClsFound() < opts.minTPCnClsFound.value) {
    return false;
  }
  if (track.pt() < opts.cMinKaonPtcut.value) {
    return false;
  }
  if (std::abs(track.eta()) > opts.etaMax.value) {
    return false;
  }
  if (std::abs(track.dcaXY()) > maxDca(opts.cMaxDCArToPVPhi.value, track.pt())) {
    return false;
  }
  if (std::abs(track.dcaZ()) > opts.cMaxDCAzToPVcut.value) {
    return false;
  }

  if (track.pt() < opts.pTToUseTOF.value) {
    return std::abs(track.tpcNSigmaKa()) < opts.nSigmaCutTPCKa.value;
  }
  return track.hasTOF() && (std::pow(track.tofNSigmaKa(), 2) + std::pow(track.tpcNSigmaKa(), 2)) < std::pow(opts.nSigmaCutCombinedKa.value, 2);
}

// The phi candidate of a K+K- pair, of tracks or of generated kaons, if it passes the pair cuts of opts
template <typename TKaonPlus, typename TKaonMinus>
std::optional<SelectedCandidate> makePhi(TKaonPlus const& kPlus, TKaonMinus const& kMinus, PhiSelectionConfigurables const& opts)
{
  const ROOT::Math::PxPyPzMVector pair = ROOT::Math::PxPyPzMVector(kPlus.px(), kPlus.py(), kPlus.pz(), o2::constants::physics::MassKPlus) +
                                         ROOT::Math::PxPyPzMVector(kMinus.px(), kMinus.py(), kMinus.pz(), o2::constants::physics::MassKPlus);
  if (pair.Pt() < opts.minPhiPt.value || pair.M() > opts.maxMPhi.value || std::abs(pair.Rapidity()) > opts.cfgYAcceptance.value) {
    return std::nullopt;
  }
  return SelectedCandidate{.mass = static_cast<float>(pair.M()), .ptValue = static_cast<float>(pair.Pt()), .yValue = static_cast<float>(pair.Rapidity()), .phiValue = static_cast<float>(pair.Phi())};
}

// The phi candidates of one collision, K+K- pairs of its tracks that pass the cuts of opts, as phi-meson-cand-producer
// selects them: onSelected(selected) is called on each, with the values a row of its tables holds. K+ outside, K-
// inside, both in the order of the tracks. In MC both kaons must be true primary kaons with a common phi mother, whose
// pT, y and phi are passed on with the reconstructed mass
template <bool IsMC, typename TTracks, typename TOnSelected, typename TMcParticles = NoMcParticles>
void forEachSelectedPhi(TTracks const& tracks, PhiSelectionConfigurables const& opts, TOnSelected onSelected,
                        TMcParticles const& mcParticles = {})
{
  static_assert(McParticlesMatch<IsMC, TMcParticles>, "the McParticles are passed in MC, and only there");

  // Each kaon selected once, not once per pair it enters
  using TTrack = std::decay_t<decltype(*tracks.begin())>;
  std::vector<TTrack> posKaons;
  std::vector<TTrack> negKaons;
  for (const auto& track : tracks) {
    const bool isPositive = track.signed1Pt() > opts.cfgCutCharge.value;
    const bool isNegative = track.signed1Pt() < opts.cfgCutCharge.value;
    if ((!isPositive && !isNegative) || !selectKaonTrack(track, opts)) {
      continue;
    }
    if constexpr (IsMC) {
      if (!track.has_mcParticle()) {
        continue;
      }
      const auto mcParticle = mcParticles.rawIteratorAt(track.mcParticleId());
      if (mcParticle.pdgCode() != (isPositive ? PDG_t::kKPlus : PDG_t::kKMinus) || !mcParticle.isPhysicalPrimary()) {
        continue;
      }
    }
    (isPositive ? posKaons : negKaons).push_back(track);
  }

  for (const auto& track1 : posKaons) {
    for (const auto& track2 : negKaons) {
      const auto phi = makePhi(track1, track2, opts);
      if (!phi) {
        continue;
      }

      if constexpr (IsMC) {
        const auto mothers1 = mcParticles.rawIteratorAt(track1.mcParticleId()).mothersIds();
        const auto mothers2 = mcParticles.rawIteratorAt(track2.mcParticleId()).mothersIds();
        const auto genPhi = [&]() -> std::optional<o2::aod::McParticles::iterator> {
          for (const auto& mother1Index : mothers1) {
            for (const auto& mother2Index : mothers2) {
              if (mother1Index != mother2Index) {
                continue;
              }
              const auto mother = mcParticles.rawIteratorAt(mother1Index);
              if (std::abs(mother.pdgCode()) == o2::constants::physics::Pdg::kPhi) {
                return mother;
              }
            }
          }
          return std::nullopt;
        }();
        if (!genPhi) {
          continue;
        }
        onSelected(SelectedCandidate{.mass = phi->m(), .ptValue = genPhi->pt(), .yValue = genPhi->y(), .phiValue = genPhi->phi()});
      } else {
        onSelected(*phi);
      }
    }
  }
}

// The same phi candidates collected, for a task that pairs them
template <bool IsMC, typename TTracks, typename TMcParticles = NoMcParticles>
std::vector<SelectedCandidate> selectPhis(TTracks const& tracks, PhiSelectionConfigurables const& opts,
                                          TMcParticles const& mcParticles = {})
{
  std::vector<SelectedCandidate> selected;
  forEachSelectedPhi<IsMC>(
    tracks, opts, [&selected](SelectedCandidate const& phi) { selected.push_back(phi); }, mcParticles);
  return selected;
}

// The generated phi of one MC collision, those phi-meson-cand-producer writes for the events with a phi: with
// trueGenPhi the phi -> K+K-, otherwise every pair of a primary K+ and a primary K- in |eta| < etaMax, K+ outside and K-
// inside; both with the pT, y and mass cuts of opts. onSelected(selected) is called on each
template <typename TMcParticles, typename TOnSelected>
void forEachGenPhi(TMcParticles const& mcParticles, PhiSelectionConfigurables const& opts, TOnSelected onSelected)
{
  if (opts.trueGenPhi.value) {
    for (const auto& mcParticle : mcParticles) {
      if (std::abs(mcParticle.pdgCode()) != o2::constants::physics::Pdg::kPhi) {
        continue;
      }
      // Only phi -> K+K-, as the events with a phi of data and of trueGenPhi false
      if (!RecoDecay::isMatchedMCGen(mcParticles, mcParticle, o2::constants::physics::Pdg::kPhi, std::array{-PDG_t::kKPlus, +PDG_t::kKPlus})) {
        continue;
      }
      if (mcParticle.pt() < opts.minPhiPt.value || std::abs(mcParticle.y()) > opts.cfgYAcceptance.value) {
        continue;
      }
      // Its own mass, not a placeholder: the events with a phi keep the candidates in the phi signal window, the
      // generated phi as the K+K- pairs of trueGenPhi false (a mass of 0 made every event fail it)
      onSelected(SelectedCandidate{.mass = static_cast<float>(RecoDecay::m(mcParticle.p(), mcParticle.e())), .ptValue = static_cast<float>(mcParticle.pt()), .yValue = static_cast<float>(mcParticle.y()), .phiValue = static_cast<float>(mcParticle.phi())});
    }
    return;
  }

  for (const auto& kPlus : mcParticles) {
    if (kPlus.pdgCode() != PDG_t::kKPlus || !kPlus.isPhysicalPrimary() || std::abs(kPlus.eta()) > opts.etaMax.value) {
      continue;
    }
    for (const auto& kMinus : mcParticles) {
      if (kMinus.pdgCode() != PDG_t::kKMinus || !kMinus.isPhysicalPrimary() || std::abs(kMinus.eta()) > opts.etaMax.value) {
        continue;
      }
      if (const auto phi = makePhi(kPlus, kMinus, opts)) {
        onSelected(*phi);
      }
    }
  }
}

// The generated phi of one MC collision collected, for an event selection
template <typename TMcParticles>
std::vector<SelectedCandidate> selectGenPhis(TMcParticles const& mcParticles, PhiSelectionConfigurables const& opts)
{
  std::vector<SelectedCandidate> selected;
  forEachGenPhi(mcParticles, opts, [&selected](SelectedCandidate const& phi) { selected.push_back(phi); });
  return selected;
}

// ---- Events with a phi ----

// What makes an event an event with a phi (eventSelectionType 1 of phiStrangeCorrelation), the group of
// event-selection-producer and of phiStrangeCorrelation, which decides it from its own phi when it selects them
struct EventWithPhiConfigurables : o2::framework::ConfigurableGroup {
  std::string prefix = "eventWithPhiOpts";

  o2::framework::Configurable<std::pair<float, float>> rangeMPhiSignal{"rangeMPhiSignal", {1.0f, 1.05f}, "Phi mass range for signal extraction"};
  o2::framework::Configurable<bool> withTrueGenPhi{"withTrueGenPhi", false, "Require the presence of a true generated phi meson in the event"};
};

// Whether the phi candidates of an event, a slice of a producer's table or the candidates a task selected, make it an
// event with a phi: one in the signal window, or any with withTrueGenPhi
template <typename TPhis>
bool isEventWithPhi(TPhis const& phiCandidates, EventWithPhiConfigurables const& opts)
{
  if (opts.withTrueGenPhi.value) {
    return phiCandidates.size() > 0;
  }
  const auto& [minMass, maxMass] = opts.rangeMPhiSignal.value;
  for (const auto& phi : phiCandidates) {
    if (phi.inMassRegion(minMass, maxMass)) {
      return true;
    }
  }
  return false;
}

} // namespace o2::pwglf::phistrangeselection

#endif // PWGLF_UTILS_PHISTRANGESELECTIONMODULE_H_
