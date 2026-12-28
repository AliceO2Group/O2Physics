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

/// \file taskCorrelationHfHadronsMcGen.cxx
/// \brief Heavy-flavour trigger - charged hadron azimuthal correlations from generator-level MC only
///
/// Standalone task working on generator-level MC only, to run directly on on-the-fly generated samples
/// (o2-sim-dpl-eventgen | ... | o2-sim-mctracks-to-aod), without any reconstruction workflow upstream.
/// processMcGen reads only aod::McCollisions and aod::McParticles. The process functions with centrality
/// also read the MC centrality aod::McCentFT0Ms / aod::McCentFT0Cs (o2-analysis-lf-mc-centrality).
/// The trigger particle is selected by its PDG code.
/// Optionally, the associated particles can be restricted to one identified species (isIdParticleCorrel, pdgCodeAssoc)
/// and the charge combination of the pair can be stored for like-sign/unlike-sign studies (storePairSign).
///
/// \author Antonio Palasciano <antonio.palasciano@ba.infn.it>, INFN Bari

#include "PWGLF/DataModel/mcCentrality.h"

#include "Common/Core/RecoDecay.h"

#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <TH1.h>
#include <TPDGCode.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <vector>

using namespace o2;
using namespace o2::constants::math;
using namespace o2::framework;

/// Heavy-flavour trigger - charged hadron correlations at generator level
struct HfTaskCorrelationHfHadronsMcGen {
  // trigger particle
  Configurable<int> pdgCodeTrigger{"pdgCodeTrigger", static_cast<int>(o2::constants::physics::Pdg::kDPlus), "PDG code of the trigger particle"};
  Configurable<bool> acceptAntiParticles{"acceptAntiParticles", true, "Accept also the antiparticle of the trigger particle"};
  Configurable<float> yTriggerMax{"yTriggerMax", 0.5, "max. |y| of the trigger particle"};
  Configurable<float> ptTriggerMin{"ptTriggerMin", 1., "min. pT of the trigger particle"};
  Configurable<float> ptTriggerMax{"ptTriggerMax", 50., "max. pT of the trigger particle"};
  // associated particles
  Configurable<float> etaAssocMax{"etaAssocMax", 0.8, "max. |eta| of the associated particles"};
  Configurable<float> ptAssocMin{"ptAssocMin", 0.3, "min. pT of the associated particles"};
  Configurable<float> ptAssocMax{"ptAssocMax", 50., "max. pT of the associated particles"};
  Configurable<bool> removeTriggerDaughters{"removeTriggerDaughters", true, "Remove the decay products of the trigger particle from the associated particles"};
  Configurable<bool> isIdParticleCorrel{"isIdParticleCorrel", false, "Correlate only with identified associated particles of PDG code pdgCodeAssoc (otherwise e, mu, pi, K, p)"};
  Configurable<int> pdgCodeAssoc{"pdgCodeAssoc", static_cast<int>(kPiPlus), "PDG code of the identified associated particle (charge conjugates included), used if isIdParticleCorrel is true"};
  // trigger-associated pairs
  Configurable<float> deltaEtaMax{"deltaEtaMax", 1., "max. |#Delta#eta| of the trigger-associated pairs"};
  // optional axis of the correlation THnSparse (if disabled, the axis is collapsed to a single bin)
  Configurable<bool> storePairSign{"storePairSign", false, "Store the charge combination of the pair (like sign / unlike sign) in the correlation THnSparse"};
  // event selection
  Configurable<float> zVtxMax{"zVtxMax", 10., "max. |z| of the generated primary vertex"};
  // histogram axes
  ConfigurableAxis binsPtTrigger{"binsPtTrigger", {VARIABLE_WIDTH, 1., 2., 3., 4., 5., 6., 8., 12., 16., 24., 36., 50.}, "pT bins of the trigger particle"};
  ConfigurableAxis binsPtAssoc{"binsPtAssoc", {VARIABLE_WIDTH, 0.3, 1., 2., 3., 4., 8., 12., 50.}, "pT bins of the associated particles"};
  ConfigurableAxis binsDeltaPhi{"binsDeltaPhi", {64, -PIHalf, 3. * PIHalf}, "#Delta#varphi bins"};
  ConfigurableAxis binsDeltaEta{"binsDeltaEta", {40, -2., 2.}, "#Delta#eta bins"};
  ConfigurableAxis binsY{"binsY", {20, -1., 1.}, "rapidity bins of the trigger particle"};
  ConfigurableAxis binsPosZ{"binsPosZ", {60, -30., 30.}, "z of the generated primary vertex"};
  ConfigurableAxis binsCentrality{"binsCentrality", {VARIABLE_WIDTH, 0., 1., 5., 10., 20., 30., 40., 50., 70., 100.}, "centrality bins (%); collisions outside the axis range are rejected"};
  ConfigurableAxis binsImpactParameter{"binsImpactParameter", {200, 0., 20.}, "impact parameter bins"};

  Service<o2::framework::O2DatabasePDG> pdg{};
  Preslice<aod::McParticles> particlesPerMcCollision = aod::mcparticle::mcCollisionId;
  double centralityMin{0.}; // range of the centrality axis, set in init()
  double centralityMax{100.};

  HistogramRegistry registry{"registry", {}, OutputObjHandlingPolicy::AnalysisObject};

  enum EventSelectionStep { kEventAll = 0,
                            kEventPosZ,
                            kEventCentrality,
                            kNEventSteps };

  /// centrality estimators (from aod::McCentFT0Ms / aod::McCentFT0Cs)
  enum CentEstimator { kNoCentrality = 0,
                       kCentFT0M,
                       kCentFT0C };

  /// charge combination of the trigger-associated pair
  enum PairSign { kLikeSign = 0, // (+, +) or (-, -)
                  kUnlikeSign,   // (+, -) or (-, +)
                  kNPairSigns };

  /// Returns the electric charge of a particle (in units of e/3, as in TParticlePDG), 0 if the PDG code is unknown
  /// \param pdgCode is the PDG code of the particle
  double getCharge(int pdgCode)
  {
    auto const* particlePdg = pdg->GetParticle(pdgCode);
    return particlePdg != nullptr ? particlePdg->Charge() : 0.;
  }

  /// Returns true if the associated particle is accepted: the identified species if isIdParticleCorrel is true, otherwise e, mu, pi, K, p
  /// \param pdgCode is the PDG code of the associated particle
  bool isSelectedAssocSpecies(int pdgCode)
  {
    int const absPdgCode = std::abs(pdgCode);
    if (isIdParticleCorrel) {
      return absPdgCode == std::abs(pdgCodeAssoc);
    }
    return absPdgCode == kElectron || absPdgCode == kMuonMinus || absPdgCode == kPiPlus || absPdgCode == kKPlus || absPdgCode == kProton;
  }

  /// Returns the charge combination of the trigger-associated pair
  /// \param chargeTrigger is the charge of the trigger particle (non-zero)
  /// \param chargeAssoc is the charge of the associated particle (non-zero)
  static PairSign getPairSign(double chargeTrigger, double chargeAssoc)
  {
    return chargeTrigger * chargeAssoc > 0. ? kLikeSign : kUnlikeSign;
  }

  void init(InitContext&)
  {
    int const nProcessEnabled = static_cast<int>(doprocessMcGen) + static_cast<int>(doprocessMcGenWithCentFT0M) + static_cast<int>(doprocessMcGenWithCentFT0C);
    if (nProcessEnabled != 1) {
      LOGF(fatal, "Exactly one process function must be enabled (processMcGen, processMcGenWithCentFT0M or processMcGenWithCentFT0C), %d enabled", nProcessEnabled);
    }
    bool const storeCentrality = doprocessMcGenWithCentFT0M || doprocessMcGenWithCentFT0C;
    // range of the centrality axis: {VARIABLE_WIDTH, edges...} or {nBins, min, max}
    auto const& centAxisValues = binsCentrality.value;
    centralityMin = centAxisValues.at(1);
    centralityMax = centAxisValues.at(0) == VARIABLE_WIDTH ? centAxisValues.back() : centAxisValues.at(2);

    AxisSpec const axisPtTrigger = {binsPtTrigger, "#it{p}_{T}^{trig} (GeV/#it{c})"};
    AxisSpec const axisPtAssoc = {binsPtAssoc, "#it{p}_{T}^{assoc} (GeV/#it{c})"};
    AxisSpec const axisDeltaPhi = {binsDeltaPhi, "#Delta#varphi (rad)"};
    AxisSpec const axisDeltaEta = {binsDeltaEta, "#Delta#eta"};
    AxisSpec const axisY = {binsY, "#it{y}^{trig}"};
    AxisSpec const axisPosZ = {binsPosZ, "#it{z}_{vtx}^{gen} (cm)"};
    AxisSpec const axisImpactParameter = {binsImpactParameter, "#it{b} (fm)"};
    // origin: 0 = none (e.g. light flavour), 1 = prompt, 2 = non-prompt (RecoDecay::OriginType)
    AxisSpec const axisOriginTrigger = {RecoDecay::OriginType::NonPrompt + 1, +RecoDecay::OriginType::None - 0.5, +RecoDecay::OriginType::NonPrompt + 0.5, "trigger origin"};
    AxisSpec const axisOriginAssoc = {RecoDecay::OriginType::NonPrompt + 1, +RecoDecay::OriginType::None - 0.5, +RecoDecay::OriginType::NonPrompt + 0.5, "associated origin"};
    // pair sign: 0 = like sign, 1 = unlike sign; single bin if not stored
    if (storePairSign && getCharge(pdgCodeTrigger) == 0.) {
      LOGF(fatal, "storePairSign requires a charged trigger particle, while the trigger PDG code %d corresponds to a neutral particle", pdgCodeTrigger.value);
    }
    int const nBinsPairSign = storePairSign ? static_cast<int>(kNPairSigns) : 1;
    AxisSpec const axisPairSign = {nBinsPairSign, -0.5, nBinsPairSign - 0.5, "pair sign"};
    // centrality; single bin if no process function with centrality is enabled
    AxisSpec const axisCentrality = storeCentrality ? AxisSpec{binsCentrality, "centrality (%)"} : AxisSpec{1, -0.5, 0.5, "centrality (%)"};

    // events (hEventsVsCentrality is used for the per-event normalisation)
    auto hEvents = registry.add<TH1>("hEvents", "MC collisions;;entries", {HistType::kTH1F, {{kNEventSteps, -0.5, +kNEventSteps - 0.5}}});
    hEvents->GetXaxis()->SetBinLabel(kEventAll + 1, "all");
    hEvents->GetXaxis()->SetBinLabel(kEventPosZ + 1, "|z_{vtx}| < z_{max}");
    hEvents->GetXaxis()->SetBinLabel(kEventCentrality + 1, "in centrality range");
    registry.add("hPosZ", "Generated primary vertex;#it{z}_{vtx}^{gen} (cm);entries", {HistType::kTH1F, {axisPosZ}});
    registry.add("hEventsVsCentrality", "Selected MC collisions;centrality (%);entries", {HistType::kTH1F, {axisCentrality}});
    registry.add("hNTriggersPerEvent", "Trigger particles per event;#it{N}_{trig};entries", {HistType::kTH1F, {{20, -0.5, 19.5}}});
    if (storeCentrality) {
      registry.add("hCentralityVsImpactParameter", "MC centrality vs impact parameter;#it{b} (fm);centrality (%)", {HistType::kTH2F, {axisImpactParameter, {100, 0., 100.}}});
    }

    // trigger and associated particles (trigger counts are used to normalise the correlations)
    registry.add("hPtTrigger", "Trigger particles", {HistType::kTHnSparseD, {axisPtTrigger, axisOriginTrigger, {3, -1.5, 1.5, "charge sign"}, axisCentrality}});
    registry.add("hYVsPtTrigger", "Trigger particles;#it{p}_{T}^{trig} (GeV/#it{c});#it{y}^{trig}", {HistType::kTH2F, {axisPtTrigger, axisY}});
    registry.add("hPtAssoc", "Associated particles;#it{p}_{T}^{assoc} (GeV/#it{c});origin", {HistType::kTH2F, {axisPtAssoc, axisOriginAssoc}});

    // correlations
    registry.add("hDeltaPhiPtInt", "Trigger-hadron correlations;#Delta#varphi (rad);entries", {HistType::kTH1F, {axisDeltaPhi}});
    registry.add("hDeltaEtaPtInt", "Trigger-hadron correlations;#Delta#eta;entries", {HistType::kTH1F, {axisDeltaEta}});
    registry.add("hCorrel2DPtInt", "Trigger-hadron correlations;#Delta#varphi (rad);#Delta#eta", {HistType::kTH2F, {axisDeltaPhi, axisDeltaEta}});
    registry.add("hCorrel2DVsPt", "Trigger-hadron correlations", {HistType::kTHnSparseD, {axisDeltaPhi, axisDeltaEta, axisPtTrigger, axisPtAssoc, axisOriginTrigger, axisOriginAssoc, axisPairSign, axisCentrality}});
  }

  /// Fills the trigger-hadron correlations
  /// \tparam CentEstimator is the centrality estimator: kNoCentrality, kCentFT0M or kCentFT0C
  /// \param mcCollisions are the MC collisions (joined with the centrality table, if any)
  /// \param mcParticles are the MC particles
  template <int CentEstimator, typename TMcCollisions>
  void runCorrelations(TMcCollisions const& mcCollisions, aod::McParticles const& mcParticles)
  {
    constexpr std::size_t NSpeciesAssocFinal{6u}; // e, mu, pi, K, p, identified associated species
    std::vector<int> indicesDescendants{};
    for (const auto& mcCollision : mcCollisions) {
      registry.fill(HIST("hEvents"), kEventAll);
      if (std::abs(mcCollision.posZ()) > zVtxMax) {
        continue;
      }
      registry.fill(HIST("hEvents"), kEventPosZ);
      registry.fill(HIST("hPosZ"), mcCollision.posZ());

      // centrality of the collision (0 if not stored, i.e. single-bin axis)
      double centrality = 0.;
      if constexpr (CentEstimator != kNoCentrality) {
        if constexpr (CentEstimator == kCentFT0M) {
          centrality = mcCollision.centFT0M();
        } else {
          centrality = mcCollision.centFT0C();
        }
        registry.fill(HIST("hCentralityVsImpactParameter"), mcCollision.impactParameter(), centrality);
        if (centrality < centralityMin || centrality > centralityMax) {
          continue; // outside the range of the centrality axis
        }
      }
      registry.fill(HIST("hEvents"), kEventCentrality);
      registry.fill(HIST("hEventsVsCentrality"), centrality);

      auto const particlesThisColl = mcParticles.sliceBy(particlesPerMcCollision, mcCollision.globalIndex());

      int nTriggers = 0;
      for (const auto& trigger : particlesThisColl) {
        // trigger selection
        bool const isTrigger = trigger.pdgCode() == pdgCodeTrigger || (acceptAntiParticles && trigger.pdgCode() == -pdgCodeTrigger);
        if (!isTrigger) {
          continue;
        }
        float const ptTrigger = trigger.pt();
        float const yTrigger = trigger.y();
        if (std::abs(yTrigger) > yTriggerMax || ptTrigger < ptTriggerMin || ptTrigger > ptTriggerMax) {
          continue;
        }
        ++nTriggers;
        int const originTrigger = RecoDecay::getCharmHadronOrigin(mcParticles, trigger);
        double const chargeTrigger = getCharge(trigger.pdgCode());
        int const signTrigger = (chargeTrigger > 0.) - (chargeTrigger < 0.);
        registry.fill(HIST("hPtTrigger"), ptTrigger, originTrigger, signTrigger, centrality);
        registry.fill(HIST("hYVsPtTrigger"), ptTrigger, yTrigger);

        // decay products of the trigger, to be removed from the associated particles
        // (final-state daughters along the whole decay chain, stopping at the species that can be associated particles)
        indicesDescendants.clear();
        if (removeTriggerDaughters) {
          std::array<int, NSpeciesAssocFinal> const arrPdgFinal = {kElectron, kMuonMinus, kPiPlus, kKPlus, kProton, pdgCodeAssoc.value};
          RecoDecay::getDaughters(trigger, &indicesDescendants, arrPdgFinal, -1);
        }

        // associated particles: charged physical primaries, optionally of the selected species
        for (const auto& assoc : particlesThisColl) {
          if (assoc.globalIndex() == trigger.globalIndex() || !assoc.isPhysicalPrimary()) {
            continue;
          }
          float const ptAssoc = assoc.pt();
          if (std::abs(assoc.eta()) > etaAssocMax || ptAssoc < ptAssocMin || ptAssoc > ptAssocMax) {
            continue;
          }
          if (!isSelectedAssocSpecies(assoc.pdgCode())) {
            continue;
          }
          double const chargeAssoc = getCharge(assoc.pdgCode());
          if (chargeAssoc == 0.) {
            continue;
          }
          if (removeTriggerDaughters && std::find(indicesDescendants.begin(), indicesDescendants.end(), assoc.globalIndex()) != indicesDescendants.end()) {
            continue;
          }
          double const deltaEta = assoc.eta() - trigger.eta();
          if (std::abs(deltaEta) > deltaEtaMax) {
            continue;
          }
          int const originAssoc = RecoDecay::getCharmHadronOrigin(mcParticles, assoc, true);
          int const pairSign = storePairSign ? static_cast<int>(getPairSign(chargeTrigger, chargeAssoc)) : 0;
          double const deltaPhi = RecoDecay::constrainAngle(assoc.phi() - trigger.phi(), -PIHalf);

          registry.fill(HIST("hPtAssoc"), ptAssoc, originAssoc);
          registry.fill(HIST("hDeltaPhiPtInt"), deltaPhi);
          registry.fill(HIST("hDeltaEtaPtInt"), deltaEta);
          registry.fill(HIST("hCorrel2DPtInt"), deltaPhi, deltaEta);
          registry.fill(HIST("hCorrel2DVsPt"), deltaPhi, deltaEta, ptTrigger, ptAssoc, originTrigger, originAssoc, pairSign, centrality);
        }
      }
      registry.fill(HIST("hNTriggersPerEvent"), nTriggers);
    }
  }

  void processMcGen(aod::McCollisions const& mcCollisions,
                    aod::McParticles const& mcParticles)
  {
    runCorrelations<kNoCentrality>(mcCollisions, mcParticles);
  }
  PROCESS_SWITCH(HfTaskCorrelationHfHadronsMcGen, processMcGen, "Process MC Gen without centrality", true);

  void processMcGenWithCentFT0M(soa::Join<aod::McCollisions, aod::McCentFT0Ms> const& mcCollisions,
                                aod::McParticles const& mcParticles)
  {
    runCorrelations<kCentFT0M>(mcCollisions, mcParticles);
  }
  PROCESS_SWITCH(HfTaskCorrelationHfHadronsMcGen, processMcGenWithCentFT0M, "Process MC Gen with FT0M centrality (requires o2-analysis-lf-mc-centrality)", false);

  void processMcGenWithCentFT0C(soa::Join<aod::McCollisions, aod::McCentFT0Cs> const& mcCollisions,
                                aod::McParticles const& mcParticles)
  {
    runCorrelations<kCentFT0C>(mcCollisions, mcParticles);
  }
  PROCESS_SWITCH(HfTaskCorrelationHfHadronsMcGen, processMcGenWithCentFT0C, "Process MC Gen with FT0C centrality (requires o2-analysis-lf-mc-centrality)", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<HfTaskCorrelationHfHadronsMcGen>(cfgc)};
}
