// Copyright 2019-2025 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

/// \file mcBuilder.h
/// \brief monte carlo builder
/// \author Anton Riedel, TU München, anton.riedel@cern.ch

#ifndef PWGCF_FEMTO_CORE_MCBUILDER_H_
#define PWGCF_FEMTO_CORE_MCBUILDER_H_

#include "PWGCF/Femto/Core/dataTypes.h"
#include "PWGCF/Femto/Core/femtoUtils.h"
#include "PWGCF/Femto/Core/modes.h"
#include "PWGCF/Femto/DataModel/FemtoTables.h"

#include "Common/Core/RecoDecay.h"

#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/Configurable.h>
#include <Framework/Logger.h>

#include <TMCProcess.h>
#include <TPDGCode.h>

#include <array>
#include <cmath>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

namespace o2::analysis::femto::mcbuilder
{

struct ConfMc : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("MonteCarlo");
  o2::framework::Configurable<bool> passThrough{"passThrough", false, "Passthrough all MC collisions and particles"};
  o2::framework::Configurable<bool> findLastPartonicMother{"findLastPartonicMother", true, "If true, the partonic mother will be the first parton directly after the initial collision. If false, the partonic mother will be the last parton before hadronization"};
  o2::framework::Configurable<float> etaAcceptanceMcOnly{"etaAcceptanceMcOnly", 0.8, "For MC ONLY processing. |eta| acceptance for estimating primary track multiplicity"};
  o2::framework::Configurable<float> etaAcceptanceMcReco{"etaAcceptanceMcReco", 1, "For MC/RECO processing. |eta| acceptance for generated particles"};
  o2::framework::Configurable<float> charmYGenMax{"charmYGenMax", 0.8f, "Max |y| (rapidity) for generated charm hadrons (mc-only truth acceptance)"};
};

struct McBuilderProducts : o2::framework::ProducesGroup {
  o2::framework::Produces<o2::aod::FMcCols> producedMcCollisions;
  o2::framework::Produces<o2::aod::FMcParticles> producedMcParticles;
  o2::framework::Produces<o2::aod::FMcMothers> producedMothers;
  o2::framework::Produces<o2::aod::FMcPartMoths> producedPartonicMothers;
  o2::framework::Produces<o2::aod::FMcMotherLabels> producedMcMotherLabels;

  o2::framework::Produces<o2::aod::FColLabels> producedCollisionLabels;
  o2::framework::Produces<o2::aod::FTrackLabels> producedTrackLabels;
  o2::framework::Produces<o2::aod::FDaughterLabels> producedDaughterLabels;
  o2::framework::Produces<o2::aod::FPhotonLabels> producedPhotonLabels;
  o2::framework::Produces<o2::aod::FLambdaLabels> producedLambdaLabels;
  o2::framework::Produces<o2::aod::FK0shortLabels> producedK0shortLabels;
  o2::framework::Produces<o2::aod::FD0Labels> producedD0Labels;
  o2::framework::Produces<o2::aod::FLcLabels> producedLcLabels;
  o2::framework::Produces<o2::aod::FSigmaLabels> producedSigmaLabels;
  o2::framework::Produces<o2::aod::FSigmaPlusLabels> producedSigmaPlusLabels;
  o2::framework::Produces<o2::aod::FSigmaPlusPcmLabels> producedSigmaPlusPcmLabels;
  o2::framework::Produces<o2::aod::FXiLabels> producedXiLabels;
  o2::framework::Produces<o2::aod::FOmegaLabels> producedOmegaLabels;
};

struct ConfMcTables : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("McTables");
  o2::framework::Configurable<int> produceMcCollisions{"produceMcCollisions", -1, "Produce MC collisions (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceMcParticles{"produceMcParticles", -1, "Produce MC particles (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceMcMothers{"produceMcMothers", -1, "Produce MC mother particles (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceMcPartonicMothers{"produceMcPartonicMothers", -1, "Produce MC partonic mother particles (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> producedMcMotherLabels{"producedMcMotherLabels", -1, "Produce mother/partonic-mother labels (-1: auto; 0 off; 1 on)"};

  o2::framework::Configurable<int> producedCollisionLabels{"producedCollisionLabels", -1, "Produce MC collision labels (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> producedTrackLabels{"producedTrackLabels", -1, "Produce track labels (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> producedDaughterLabels{"producedDaughterLabels", -1, "Produce daughter labels (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> producedPhotonLabels{"producedPhotonLabels", -1, "Produce photon (PCM) labels (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> producedLambdaLabels{"producedLambdaLabels", -1, "Produce lambda labels (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> producedK0shortLabels{"producedK0shortLabels", -1, "Produce k0short labels (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> producedD0Labels{"producedD0Labels", -1, "Produce D0 labels (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> producedLcLabels{"producedLcLabels", -1, "Produce Lc labels (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> producedSigmaLabels{"producedSigmaLabels", -1, "Produce sigma labels (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> producedSigmaPlusLabels{"producedSigmaPlusLabels", -1, "Produce sigma plus labels (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> producedSigmaPlusPcmLabels{"producedSigmaPlusPcmLabels", -1, "Produce sigma plus (PCM) labels (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> producedXiLabels{"producedXiLabels", -1, "Produce xi labels (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> producedOmegaLabels{"producedOmegaLabels", -1, "Produce omega labels (-1: auto; 0 off; 1 on)"};
};

// filter/selections for mc collision and mc particles

struct ConfMcCollisionFilters : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("McCollisionFilter");
  o2::framework::Configurable<float> vtxZMin{"vtxZMin", -10.f, "Minimum vertex Z position (cm)"};
  o2::framework::Configurable<float> vtxZMax{"vtxZMax", 10.f, "Maximum vertex Z position (cm)"};
  o2::framework::Configurable<float> multMin{"multMin", 0.f, "Minimum multiplicity"};
  o2::framework::Configurable<float> multMax{"multMax", 5000.f, "Maximum multiplicity"};
  o2::framework::Configurable<float> centMin{"centMin", 0.f, "Minimum centrality (multiplicity percentile)"};
  o2::framework::Configurable<float> centMax{"centMax", 100.f, "Maximum centrality (multiplicity percentile)"};
};

template <auto& Prefix>
struct ConfMcParticleSelection : o2::framework::ConfigurableGroup {
  std::string prefix = std::string(Prefix);
  // kinematic cuts
  o2::framework::Configurable<float> ptMin{"ptMin", 0.2f, "Minimum pT"};
  o2::framework::Configurable<float> ptMax{"ptMax", 6.f, "Maximum pT"};
  o2::framework::Configurable<float> etaMin{"etaMin", -0.9f, "Minimum eta"};
  o2::framework::Configurable<float> etaMax{"etaMax", 0.9f, "Maximum eta"};
  o2::framework::Configurable<float> phiMin{"phiMin", 0.f, "Minimum phi"};
  o2::framework::Configurable<float> phiMax{"phiMax", 1.f * o2::constants::math::TwoPI, "Maximum phi"};
  // pdg code and charge
  o2::framework::Configurable<int> pdgCodeAbs{"pdgCodeAbs", 2212, "Absolute value of PDG code. Set sign of charge to -1 for antiparticle."};
  o2::framework::Configurable<int> chargeSign{"chargeSign", 1, "Particle charge sign: +1 for positive, -1 for negative, 0 for both"};
  // origin
  o2::framework::Configurable<bool> requireOrigin{"requireOrigin", false, "If true, only particles with the origin given in 'origin' are selected"};
  o2::framework::Configurable<int> origin{"origin", static_cast<int>(modes::McOrigin::kPhysicalPrimary), "Required mc origin, only used if requireOrigin is true (see modes::McOrigin; 2: physical primary)"};
};

constexpr const char PrefixMcParticleSelection1[] = "McParticleSelection1";
constexpr const char PrefixMcParticleSelection2[] = "McParticleSelection2";
constexpr const char PrefixMcParticleSelection3[] = "McParticleSelection3";

using ConfMcParticleSelection1 = ConfMcParticleSelection<PrefixMcParticleSelection1>;
using ConfMcParticleSelection2 = ConfMcParticleSelection<PrefixMcParticleSelection2>;
using ConfMcParticleSelection3 = ConfMcParticleSelection<PrefixMcParticleSelection3>;

class McBuilder
{
 public:
  McBuilder() = default;
  ~McBuilder() = default;

  template <typename T1, typename T2, typename T3>
  void init(T1& config, T2& table, T3& initContext)
  {
    LOG(info) << "Initialize monte carlo builder...";

    mPassThrough = config.passThrough.value;
    mEtaAcceptanceMcOnly = config.etaAcceptanceMcOnly.value;
    mEtaAcceptanceMcReco = config.etaAcceptanceMcReco.value;
    mFindLastPartonicMother = config.findLastPartonicMother.value;
    mCharmYGenMax = config.charmYGenMax.value;

    mProduceMcCollisions = utils::enableTable("FMcCols_001", table.produceMcCollisions.value, initContext);
    mProduceMcParticles = utils::enableTable("FMcParticles_001", table.produceMcParticles.value, initContext);
    mProduceMcMothers = utils::enableTable("FMcMothers_002", table.produceMcMothers.value, initContext);
    mProduceMcPartonicMothers = utils::enableTable("FMcPartMoths_001", table.produceMcPartonicMothers.value, initContext);
    mProduceMcMotherLabels = utils::enableTable("FMcMotherLabels_001", table.producedMcMotherLabels.value, initContext);

    mProduceCollisionLabels = utils::enableTable("FColLabels_001", table.producedCollisionLabels.value, initContext);
    mProduceTrackLabels = utils::enableTable("FTrackLabels_001", table.producedTrackLabels.value, initContext);
    mProduceDaughterLabels = utils::enableTable("FDaughterLabels_001", table.producedDaughterLabels.value, initContext);
    mProducePhotonLabels = utils::enableTable("FPhotonLabels_001", table.producedPhotonLabels.value, initContext);
    mProduceLambdaLabels = utils::enableTable("FLambdaLabels_001", table.producedLambdaLabels.value, initContext);
    mProduceK0shortLabels = utils::enableTable("FK0shortLabels_001", table.producedK0shortLabels.value, initContext);
    mProduceD0Labels = utils::enableTable("FD0Labels_001", table.producedD0Labels.value, initContext);
    mProduceLcLabels = utils::enableTable("FLcLabels_001", table.producedLcLabels.value, initContext);
    mProduceSigmaLabels = utils::enableTable("FSigmaLabels_001", table.producedSigmaLabels.value, initContext);
    mProduceSigmaPlusLabels = utils::enableTable("FSigmaPlusLabels_001", table.producedSigmaPlusLabels.value, initContext);
    mProduceSigmaPlusPcmLabels = utils::enableTable("FSigmaPlusPcmLabels_001", table.producedSigmaPlusPcmLabels.value, initContext);
    mProduceXiLabels = utils::enableTable("FXiLabels_001", table.producedXiLabels.value, initContext);
    mProduceOmegaLabels = utils::enableTable("FOmegaLabels_001", table.producedOmegaLabels.value, initContext);

    if (mProduceMcCollisions || mProduceCollisionLabels ||
        mProduceMcParticles || mProduceMcMotherLabels ||
        mProduceMcMothers || mProduceMcPartonicMothers ||
        mProduceTrackLabels || mProduceDaughterLabels || mProducePhotonLabels ||
        mProduceLambdaLabels || mProduceK0shortLabels ||
        mProduceSigmaLabels || mProduceSigmaPlusLabels || mProduceSigmaPlusPcmLabels ||
        mProduceXiLabels || mProduceOmegaLabels ||
        mProduceD0Labels || mProduceLcLabels) {
      mFillAnyTable = true;
    } else {
      LOG(info) << "No tables configured...";
      LOG(info) << "Initialization done...";
      return;
    }
    LOG(info) << "Initialization done...";
  }

  template <modes::System system, typename T1, typename T2, typename T3>
  void fillMcCollisionWithLabel(T1 const& col, T2 const& /*mcCols*/, T3& mcProducts)
  {
    if (!mProduceCollisionLabels) {
      mcProducts.producedCollisionLabels(-1);
      return;
    }
    // Case: This reconstructed collision has an MC collision
    if (col.has_mcCollision()) {
      const auto originalIndex = col.mcCollisionId();
      // check if MC collision already exists in femto table
      auto it = mCollisionMap.find(originalIndex);
      if (it == mCollisionMap.end()) {
        // Not yet created → create it
        auto mcCol = col.template mcCollision_as<T2>();
        this->fillMcCollision<system>(mcCol, mcProducts);
      }
      // Add label
      mcProducts.producedCollisionLabels(mCollisionMap.at(originalIndex)); // mc collision has been added so we can now safely retrieve the index
    } else {
      // If no MC collision associated, fill empty label
      mcProducts.producedCollisionLabels(-1);
    }
  }

  template <modes::System system, typename T1, typename T2>
  void fillMcCollision(T1 const& mcCol, T2& mcProducts)
  {
    // check if collision already exists
    if (mCollisionMap.find(mcCol.globalIndex()) != mCollisionMap.end()) {
      return;
    }
    float centrality = -1;
    float multiplicity = -1;
    if constexpr (modes::isFlagSet(system, modes::System::kPP)) {
      centrality = mcCol.centFT0M();
      multiplicity = mcCol.multMCNParticlesEta08();
    }
    if constexpr (modes::isFlagSet(system, modes::System::kPbPb)) {
      centrality = mcCol.centFT0C();
      multiplicity = mcCol.multMCNParticlesEta08();
    }

    mcProducts.producedMcCollisions(
      mcCol.posZ(),
      multiplicity,
      centrality);
    mCollisionMap.emplace(mcCol.globalIndex(), mcProducts.producedMcCollisions.lastIndex());
  }

  // for mc only
  template <typename T1, typename T2, typename T3, typename T4>
  void fillMcCollision(T1 const& mcCol, T2 const& mcParticles, T3& mcProducts, T4& pdgDb)
  {
    // check if collision already exists
    if (mCollisionMap.find(mcCol.globalIndex()) != mCollisionMap.end()) {
      return;
    }

    float centrality = 0;   // no centrality estimator for mc only, so set to 0
    float multiplicity = 0; // no multiplicity estimator for mc only

    // define multiplicity ourselves by counting primary particles for |eta|< some config threshold
    // this is similar to how define it in data
    for (auto const& mcParticle : mcParticles) {
      if (!mcParticle.isPhysicalPrimary() || std::fabs(mcParticle.eta()) > mEtaAcceptanceMcOnly) {
        continue;
      }
      const auto* pdgParticle = pdgDb->GetParticle(mcParticle.pdgCode());
      if (pdgParticle == nullptr || std::fabs(pdgParticle->Charge()) < o2::constants::math::Almost0) {
        continue;
      }
      multiplicity += 1;
    }

    mcProducts.producedMcCollisions(
      mcCol.posZ(),
      multiplicity,
      centrality);
    mCollisionMap.emplace(mcCol.globalIndex(), mcProducts.producedMcCollisions.lastIndex());
  }

  template <modes::System system, typename T1, typename T2, typename T3, typename T4>
  void fillMcParticle(T1 const& mcParticle, T2 const& mcParticles, T3 const& mcCol, T4& mcProducts)
  {
    // charm hadrons get a prompt/non-prompt origin, consistent with the reco-matched path;
    // all other particles use the generic getOrigin inside getOrCreateMcParticleRow
    const int pdgAbs = std::abs(mcParticle.pdgCode());
    if (pdgAbs == o2::constants::physics::Pdg::kD0) {
      // truth-level acceptance for the efficiency denominator: keep only
      // generated D0 -> K pi decays inside the rapidity acceptance
      int8_t sign = 0;
      if (!RecoDecay::isMatchedMCGen(mcParticles, mcParticle, o2::constants::physics::Pdg::kD0, std::array{+kPiPlus, -kKPlus}, true, &sign)) {
        return;
      }
      if (std::abs(mcParticle.y()) > mCharmYGenMax) {
        return;
      }
    }
    if (pdgAbs == o2::constants::physics::Pdg::kLambdaCPlus) {
      int8_t sign = 0;
      if (!RecoDecay::isMatchedMCGen(mcParticles, mcParticle, o2::constants::physics::Pdg::kLambdaCPlus, std::array{+kProton, -kKPlus, +kPiPlus}, true, &sign, 2)) {
        return;
      }
      if (std::abs(mcParticle.y()) > mCharmYGenMax) {
        return;
      }
    }
    this->getOrCreateMcParticleRow<system>(mcParticle, mcParticles, mcCol, mcProducts);
  }

  /// Write all generated physical primaries within the eta acceptance.
  /// No charge requirement is applied here: neutral primaries (e.g. Lambdas) are needed for generator-level
  /// pair triggers. Charge (and any other) selection has to be done downstream.
  /// NOTE: FMcParticles also contains rows created through reco labels (secondaries, particles outside the
  ///       acceptance), so a dNch/deta loop must still require origin == kPhysicalPrimary, a charged pdg code
  ///       and the eta acceptance
  template <modes::System system, typename T1, typename T2, typename T3, typename T4>
  void fillMcPassThrough(T1 const& mcCols, T2 const& mcParticles, T3& perMcCollision, T4& mcProducts)
  {
    if (!mPassThrough) {
      return;
    }
    for (const auto& mcCol : mcCols) {
      // every MC collision unconditionally: E_all is counted over all of them
      this->fillMcCollision<system>(mcCol, mcProducts);

      auto particlesThisCollision = mcParticles.sliceBy(perMcCollision, mcCol.globalIndex());
      for (const auto& mcParticle : particlesThisCollision) {
        if (!mcParticle.isPhysicalPrimary() || std::fabs(mcParticle.eta()) > mEtaAcceptanceMcReco) {
          continue;
        }
        // NOTE: full mcParticles table, never the slice - the ancestry walk resolves global indices
        this->fillMcParticle<system>(mcParticle, mcParticles, mcCol, mcProducts);
      }
    }
  }

  template <modes::System system, typename T1, typename T2, typename T3, typename T4>
  void fillMcTrackWithLabel(T1 const& track, T2 const& mcParticles, T3 const& mcCols, T4& mcProducts)
  {
    if (!mProduceTrackLabels) {
      mcProducts.producedTrackLabels(-1);
      return;
    }
    fillMcLabelGeneric<system>(track, mcParticles, mcCols, mcProducts, [](auto& prod, int64_t p) { prod.producedTrackLabels(p); });
  }

  /// write the FDaughterLabels row of a daughter of a composite particle, call exactly once per FDaughters row
  template <modes::System system, typename T1, typename T2, typename T3, typename T4>
  void fillMcDaughterWithLabel(T1 const& daughter, T2 const& mcParticles, T3 const& mcCols, T4& mcProducts)
  {
    if (!mProduceDaughterLabels) {
      return;
    }
    fillMcLabelGeneric<system>(daughter, mcParticles, mcCols, mcProducts, [](auto& prod, int64_t p) { prod.producedDaughterLabels(p); });
  }

  /// write the FPhotonLabels row of a PCM photon. The legs (V0Legs) carry the index of their track, whose mc label
  /// gives the generated electron; the photon is labelled with the common mother of both legs, which is a photon
  /// for a true conversion (and e.g. a pi0 for a Dalitz decay). Legs without a common mother give -1.
  /// tracks: the full (not sliced) track table joined with McTrackLabels
  template <modes::System system, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6>
  void fillMcPhotonWithLabel(T1 const& photon, T2 const& /*v0legs*/, T3 const& tracks, T4 const& mcParticles, T5 const& /*mcCols*/, T6& mcProducts)
  {
    if (!mProducePhotonLabels) {
      return;
    }
    auto mcMotherOfLeg = [&](auto const& leg) -> int64_t {
      auto track = tracks.rawIteratorAt(leg.trackId() - tracks.offset());
      if (!track.has_mcParticle()) {
        return -1;
      }
      auto mcParticle = track.template mcParticle_as<T4>();
      if (!mcParticle.has_mothers()) {
        return -1;
      }
      return mcParticle.template mothers_as<T4>().front().globalIndex();
    };
    const int64_t posMother = mcMotherOfLeg(photon.template posTrack_as<T2>());
    const int64_t negMother = mcMotherOfLeg(photon.template negTrack_as<T2>());
    if (posMother < 0 || posMother != negMother) {
      mcProducts.producedPhotonLabels(-1);
      return;
    }
    auto mcPhoton = mcParticles.rawIteratorAt(posMother - mcParticles.offset());
    auto mcCol = mcPhoton.template mcCollision_as<T5>();
    mcProducts.producedPhotonLabels(this->getOrCreateMcParticleRow<system>(mcPhoton, mcParticles, mcCol, mcProducts));
  }

  template <modes::System system, typename T1, typename T2, typename T3, typename T4>
  void fillMcLambdaWithLabel(T1 const& lambda, T2 const& mcParticles, T3 const& mcCols, T4& mcProducts)
  {
    if (!mProduceLambdaLabels) {
      mcProducts.producedLambdaLabels(-1);
      return;
    }
    fillMcLabelGeneric<system>(lambda, mcParticles, mcCols, mcProducts, [](auto& prod, int64_t p) { prod.producedLambdaLabels(p); });
  }

  template <modes::System system, typename T1, typename T2, typename T3, typename T4>
  void fillMcK0shortWithLabel(T1 const& k0short, T2 const& mcParticles, T3 const& mcCols, T4& mcProducts)
  {
    if (!mProduceK0shortLabels) {
      mcProducts.producedK0shortLabels(-1);
      return;
    }
    fillMcLabelGeneric<system>(k0short, mcParticles, mcCols, mcProducts, [](auto& prod, int64_t p) { prod.producedK0shortLabels(p); });
  }

  // D0 has no direct MC label (2-prong hypothesis built by PWGHF), so fillMcLabelGeneric
  // cannot be reused. Both prongs are matched to a generated D0 -> K pi decay with
  // RecoDecay::getMatchedMCRec, which returns the index of the generated mother;
  // unmatched candidates get -1.
  template <modes::System system, typename T1, typename T2, typename T3, typename T4, typename T5>
  void fillMcD0WithLabel(T1 const& d0candidate, T2 const& /*tracks*/, T3 const& mcParticles, T4 const& /*mcCols*/, T5& mcProducts)
  {
    if (!mProduceD0Labels) {
      mcProducts.producedD0Labels(-1);
      return;
    }

    auto prong0 = d0candidate.template prong0_as<T2>();
    auto prong1 = d0candidate.template prong1_as<T2>();
    auto arrayDaughters = std::array{prong0, prong1};
    int8_t sign = 0;
    const int indexMcRec = RecoDecay::getMatchedMCRec(mcParticles, arrayDaughters, o2::constants::physics::Pdg::kD0, std::array{+kPiPlus, -kKPlus}, true, &sign);

    if (indexMcRec < 0) {
      mcProducts.producedD0Labels(-1);
      return;
    }

    auto mcParticle = mcParticles.rawIteratorAt(indexMcRec);
    auto mcCol = mcParticle.template mcCollision_as<T4>();
    int64_t mcParticleRow = this->getOrCreateMcParticleRow<system>(mcParticle, mcParticles, mcCol, mcProducts);

    mcProducts.producedD0Labels(mcParticleRow);
  }

  // Lc has no direct MC label. The three prongs are matched to a generated
  // Lc -> p K pi decay;depthMax = 2 because the decay also proceeds through intermediate resonances.
  template <modes::System system, typename T1, typename T2, typename T3, typename T4, typename T5>
  void fillMcLcWithLabel(T1 const& lcCandidate, T2 const& /*tracks*/, T3 const& mcParticles, T4 const& /*mcCols*/, T5& mcProducts)
  {
    if (!mProduceLcLabels) {
      mcProducts.producedLcLabels(-1);
      return;
    }

    auto prong0 = lcCandidate.template prong0_as<T2>();
    auto prong1 = lcCandidate.template prong1_as<T2>();
    auto prong2 = lcCandidate.template prong2_as<T2>();
    auto arrayDaughters = std::array{prong0, prong1, prong2};
    int8_t sign = 0;
    const int indexMcRec = RecoDecay::getMatchedMCRec(mcParticles, arrayDaughters, o2::constants::physics::Pdg::kLambdaCPlus, std::array{+kProton, -kKPlus, +kPiPlus}, true, &sign, 2);

    if (indexMcRec < 0) {
      mcProducts.producedLcLabels(-1);
      return;
    }

    auto mcParticle = mcParticles.rawIteratorAt(indexMcRec);
    auto mcCol = mcParticle.template mcCollision_as<T4>();
    int64_t mcParticleRow = this->getOrCreateMcParticleRow<system>(mcParticle, mcParticles, mcCol, mcProducts);

    mcProducts.producedLcLabels(mcParticleRow);
  }

  template <modes::System system, typename T1, typename T2, typename T3, typename T4>
  void fillMcSigmaWithLabel(T1 const& sigmaDaughter, T2 const& mcParticles, T3 const& mcCols, T4& mcProducts)
  {
    if (!mProduceSigmaLabels) {
      mcProducts.producedSigmaLabels(-1);
      return;
    }
    fillMcLabelGeneric<system>(sigmaDaughter, mcParticles, mcCols, mcProducts, [](auto& prod, int64_t p) { prod.producedSigmaLabels(p); }, true);
  }

  template <modes::System system, typename T1, typename T2, typename T3, typename T4>
  void fillMcSigmaPlusWithLabel(T1 const& sigmaPlusDaughter, T2 const& mcParticles, T3 const& mcCols, T4& mcProducts)
  {
    if (!mProduceSigmaPlusLabels) {
      mcProducts.producedSigmaPlusLabels(-1);
      return;
    }
    fillMcLabelGeneric<system>(sigmaPlusDaughter, mcParticles, mcCols, mcProducts, [](auto& prod, int64_t p) { prod.producedSigmaPlusLabels(p); }, true);
  }

  template <modes::System system, typename T1, typename T2, typename T3, typename T4, typename T5>
  void fillMcSigmaPlusPcmWithLabel(T1 const& sigmaPlusPcm, T2 const& chaDaughter, T3 const& mcParticles, T4 const& mcCols, T5& mcProducts)
  {
    if (!mProduceSigmaPlusPcmLabels) {
      mcProducts.producedSigmaPlusPcmLabels(-1);
      return;
    }
    // true sigma plus (proton and photon from it): label of the sigma plus, otherwise label of the proton, its mother gives the origin of the background
    if (sigmaPlusPcm.has_mcParticle()) {
      fillMcLabelGeneric<system>(sigmaPlusPcm, mcParticles, mcCols, mcProducts, [](auto& prod, int64_t p) { prod.producedSigmaPlusPcmLabels(p); });
    } else {
      fillMcLabelGeneric<system>(chaDaughter, mcParticles, mcCols, mcProducts, [](auto& prod, int64_t p) { prod.producedSigmaPlusPcmLabels(p); });
    }
  }

  template <modes::System system, typename T1, typename T2, typename T3, typename T4>
  void fillMcXiWithLabel(T1 const& xi, T2 const& mcParticles, T3 const& mcCols, T4& mcProducts)
  {
    if (!mProduceXiLabels) {
      mcProducts.producedXiLabels(-1);
      return;
    }
    fillMcLabelGeneric<system>(xi, mcParticles, mcCols, mcProducts, [](auto& prod, int64_t p) { prod.producedXiLabels(p); });
  }

  template <modes::System system, typename T1, typename T2, typename T3, typename T4>
  void fillMcOmegaWithLabel(T1 const& omega, T2 const& mcParticles, T3 const& mcCols, T4& mcProducts)
  {
    if (!mProduceOmegaLabels) {
      mcProducts.producedOmegaLabels(-1);
      return;
    }
    fillMcLabelGeneric<system>(omega, mcParticles, mcCols, mcProducts, [](auto& prod, int64_t p) { prod.producedOmegaLabels(p); });
  }

  bool fillAnyTable() const { return mFillAnyTable; }
  bool isPassThrough() const { return mPassThrough; }

  template <typename T1, typename T2>
  void reset(T1 const& mcCollisions, T2 const& mcParticles)
  {
    mCollisionMap.clear();
    mCollisionMap.reserve(mcCollisions.size());
    mMcParticleMap.clear();
    mMcParticleMap.reserve(mcParticles.size());
    mMcMotherMap.clear();
    mMcMotherMap.reserve(mcParticles.size());
    mMcPartonicMotherMap.clear();
    mMcPartonicMotherMap.reserve(mcParticles.size());
  }

 private:
  // classify a charm hadron as prompt (charm from a c quark) or non-prompt (charm from a
  // beauty decay) from the mc decay tree; shared by the reco-matched and generator-level paths
  template <typename T1, typename T2>
  modes::McOrigin getHeavyFlavourOrigin(T1 const& mcParticle, T2 const& mcParticles)
  {
    const int charmOrigin = RecoDecay::getCharmHadronOrigin(mcParticles, mcParticle);
    return (charmOrigin == RecoDecay::OriginType::NonPrompt) ? modes::McOrigin::kNonPrompt : modes::McOrigin::kPrompt;
  }

  template <typename T1>
  modes::McOrigin getOrigin(T1 const& mcParticle)
  {
    // whether a particle is misidentified or not can only be checked by qa/pair task later so it is not set here
    // whether a particle is associated to the wrong collision or not can only be checked by qa/pair task later so it is not set here
    if (mcParticle.isPhysicalPrimary()) {
      return modes::McOrigin::kPhysicalPrimary;
    }

    // A non-primary the generator itself produced can only come from a decay the generator
    // performed, and strong/EM decay products are primaries by definition - so this is a
    // weak decay. NOTE: getProcess() returns kPrimary (0) for every generator particle,
    // so the kPDecay check below never fires for them.
    if (mcParticle.producedByGenerator()) {
      return modes::McOrigin::kFromSecondaryDecay;
    }
    // produced by transport: kPDecay means GEANT decayed it, the usual path for
    // Lambda / K0s / Xi / Omega since ALICE hands them to transport undecayed
    const int process = mcParticle.getProcess();
    if (process == TMCProcess::kPDecay || process == TMCProcess::kPRadDecay) {
      return modes::McOrigin::kFromSecondaryDecay;
    }

    // not a primary and not from a decay we label as material
    return modes::McOrigin::kFromMaterial;
  }

  template <modes::System system, typename T1, typename T2>
  int64_t getMcColId(T1 const& mcCol, T2& mcProducts)
  {
    auto gid = mcCol.globalIndex();
    // Find or create
    auto it = mCollisionMap.find(gid);
    if (it == mCollisionMap.end()) {
      this->fillMcCollision<system>(mcCol, mcProducts);
      it = mCollisionMap.find(gid);
      return it->second;
    }
    return it->second;
  }

  template <modes::System system, typename T1, typename T2, typename T3, typename T4>
  int64_t getOrCreateMcParticleRow(T1 const& mcParticle, T2 const& mcParticles, T3 const& mcCol, T4& mcProducts)
  {
    const int pdgAbs = std::abs(mcParticle.pdgCode());
    const bool isCharmHadron = (pdgAbs == o2::constants::physics::Pdg::kD0 ||
                                pdgAbs == o2::constants::physics::Pdg::kLambdaCPlus);
    auto origin = isCharmHadron
                    ? this->getHeavyFlavourOrigin(mcParticle, mcParticles)
                    : this->getOrigin(mcParticle);
    return this->buildMcParticleRow<system>(mcParticle, mcParticles, mcCol, origin, mcProducts);
  }

  /// Find-or-create the FMcParticles row for mcParticle. On first creation, also
  /// resolves the mother / partonic mother (with kinematics) and writes the single
  /// corresponding FMcMotherLabels row, so it always stays in lockstep, one row
  /// per FMcParticles row.
  template <modes::System system, typename T1, typename T2, typename T3, typename T4>
  int64_t buildMcParticleRow(T1 const& mcParticle, T2 const& mcParticles, T3 const& mcCol, modes::McOrigin origin, T4& mcProducts)
  {
    int64_t mcParticleIndex = mcParticle.globalIndex();

    auto itP = mMcParticleMap.find(mcParticleIndex);
    if (itP != mMcParticleMap.end()) {
      return itP->second;
    }

    int64_t mcColId = this->getMcColId<system>(mcCol, mcProducts);

    mcProducts.producedMcParticles(
      mcColId,
      static_cast<datatypes::McOriginType>(origin),
      mcParticle.pdgCode(),
      mcParticle.pt() * utils::signum(mcParticle.pdgCode()),
      mcParticle.eta(),
      mcParticle.phi());

    int64_t mcParticleRow = mcProducts.producedMcParticles.lastIndex();
    mMcParticleMap[mcParticleIndex] = mcParticleRow;

    // --- mother ---
    int64_t mcMotherRow = -1;
    if (mProduceMcMothers && mcParticle.has_mothers()) {
      auto mothers = mcParticle.template mothers_as<T2>();
      auto const& motherParticle = mothers.front();
      auto mcMotherIndex = motherParticle.globalIndex();

      auto itM = mMcMotherMap.find(mcMotherIndex);
      if (itM != mMcMotherMap.end()) {
        mcMotherRow = itM->second;
      } else {
        auto motherOrigin = this->getOrigin(motherParticle);
        // the pdg code of the mother of the mother, e.g. of the mother of a resonance whose label points to this row
        int grandMotherPdgCode = 0;
        if (motherParticle.has_mothers()) {
          grandMotherPdgCode = motherParticle.template mothers_as<T2>().front().pdgCode();
        }
        mcProducts.producedMothers(
          static_cast<datatypes::McOriginType>(motherOrigin),
          motherParticle.pdgCode(),
          motherParticle.pt() * utils::signum(motherParticle.pdgCode()),
          motherParticle.eta(),
          motherParticle.phi(),
          grandMotherPdgCode);
        mcMotherRow = mcProducts.producedMothers.lastIndex();
        mMcMotherMap[mcMotherIndex] = mcMotherRow;
      }
    }

    // --- partonic mother ---
    int64_t mcPartonicMotherRow = -1;
    int64_t mcPartonicMotherIndex = -1;
    if (mProduceMcPartonicMothers) {
      mcPartonicMotherIndex = mFindLastPartonicMother
                                ? this->findLastPartonicMother(mcParticle, mcParticles)
                                : this->findFirstPartonicMother(mcParticle, mcParticles);
    }
    if (mcPartonicMotherIndex >= 0) {
      auto itPM = mMcPartonicMotherMap.find(mcPartonicMotherIndex);
      if (itPM != mMcPartonicMotherMap.end()) {
        mcPartonicMotherRow = itPM->second;
      } else {
        mcProducts.producedPartonicMothers(
          mcParticles.iteratorAt(mcPartonicMotherIndex).pdgCode());
        mcPartonicMotherRow = mcProducts.producedPartonicMothers.lastIndex();
        mMcPartonicMotherMap[mcPartonicMotherIndex] = mcPartonicMotherRow;
      }
    }

    // exactly one FMcMotherLabels row per FMcParticles row, written here and only here
    if (mProduceMcMotherLabels) {
      mcProducts.producedMcMotherLabels(mcMotherRow, mcPartonicMotherRow);
    }

    return mcParticleRow;
  }

  template <modes::System system, typename T1, typename T2, typename T3, typename T4, typename T5>
  void fillMcLabelGeneric(T1 const& particle,
                          T2 const& mcParticles,
                          T3 const& /*mcCols*/,
                          T4& mcProducts,
                          T5 writeLabels,
                          bool startFromMotherParticle = false)
  {
    if (!particle.has_mcParticle()) {
      writeLabels(mcProducts, -1);
      return;
    }

    auto mcParticle = particle.template mcParticle_as<T2>();
    auto mcCol = mcParticle.template mcCollision_as<T3>();

    if (startFromMotherParticle) {
      // in case of e.g. sigmas we do not reconstruct the mother but the daughter, so here we want to start from the mother particle
      auto mcDaughterParticle = particle.template mcParticle_as<T2>();
      if (!mcDaughterParticle.has_mothers()) {
        writeLabels(mcProducts, -1);
        return;
      }
      auto mothersOfDaughter = mcDaughterParticle.template mothers_as<T2>();
      mcParticle = mothersOfDaughter.front();
    }

    int64_t mcParticleRow = this->getOrCreateMcParticleRow<system>(mcParticle, mcParticles, mcCol, mcProducts);

    writeLabels(mcProducts, mcParticleRow);
  }

  template <typename T1, typename T2>
  int64_t findFirstPartonicMother(const T1& mcParticle, const T2& mcParticles, int depth = 0)
  {
    // guards against cyclic/malformed mother chains in some MC productions, which would
    // otherwise recurse unboundedly and crash with a stack overflow; no physically sensible
    // generator history is anywhere close to this deep
    constexpr int MaxPartonicMotherDepth = 100;
    if (depth >= MaxPartonicMotherDepth) {
      // some productions hit this on a large fraction of particles (e.g. a mother-range
      // heuristic below misfiring on this production's indexing convention), so warn once per
      // device lifetime rather than once per particle
      if (!mWarnedPartonicMotherDepth) {
        LOG(warn) << "findFirstPartonicMother exceeded max recursion depth (" << MaxPartonicMotherDepth << ") at least once; mother chain may be cyclic or malformed for this MC production. Consider using findLastPartonicMother instead. Further occurrences will be suppressed.";
        mWarnedPartonicMotherDepth = true;
      }
      return -1;
    }
    if (!mcParticle.has_mothers()) {
      return -1;
    }
    // RecoDecay::getOrderedMotherIds() implements the Pythia mother-id-range expansion (gated on the particle's gen status code)
    std::vector<int64_t> allMotherIds;
    RecoDecay::getOrderedMotherIds(mcParticle, allMotherIds, /*searchUpToQuark=*/true);
    // Loop over all mothers
    for (const int64_t& i : allMotherIds) {

      if (i < 0 || i >= mcParticles.size()) {
        continue;
      }
      const auto& mother = mcParticles.iteratorAt(i);
      int pdgAbs = std::abs(mother.pdgCode());
      // Is it a parton? (quark or gluon)
      if (pdgAbs <= PDG_t::kTop || pdgAbs == PDG_t::kGluon) {
        return i; // Found a parton → return index
      }
      // Recurse upward
      int64_t found = this->findFirstPartonicMother(mother, mcParticles, depth + 1);
      if (found != -1) {
        return found;
      }
    }
    // No partonic ancestor found
    return -1;
  }

  template <typename T1, typename T2>
  int64_t findLastPartonicMother(const T1& mcParticle, const T2& mcParticles)
  {
    int64_t lastPartonIndex = -1;
    int64_t currentIndex = mcParticle.globalIndex();
    while (currentIndex >= 0 && currentIndex < mcParticles.size()) {
      const auto& current = mcParticles.iteratorAt(currentIndex);
      if (!current.has_mothers()) {
        break;
      }
      // RecoDecay::getOrderedMotherIds() implements the Pythia mother-id-range expansion (gated on
      // the particle's gen status code). This function only ever follows a single branch upward,
      // so just the first ordered id is used.
      std::vector<int64_t> motherIdsOrdered;
      RecoDecay::getOrderedMotherIds(current, motherIdsOrdered, /*searchUpToQuark=*/true);
      int64_t nextIndex = motherIdsOrdered.empty() ? -1 : motherIdsOrdered.front();

      if (nextIndex < 0 || nextIndex >= mcParticles.size()) {
        break;
      }
      const auto& mother = mcParticles.iteratorAt(nextIndex);
      int pdgAbs = std::abs(mother.pdgCode());
      int status = std::abs(o2::mcgenstatus::getGenStatusCode(mother.statusCode()));
      bool isParton = (pdgAbs <= PDG_t::kTop || pdgAbs == PDG_t::kGluon);
      const int isBeamParticleLowerLimit = 11;
      const int isBeamParticleUpperLimit = 19;
      bool isBeam = (status >= isBeamParticleLowerLimit && status <= isBeamParticleUpperLimit);
      if (isBeam) {
        return lastPartonIndex;
      }
      if (isParton) {
        lastPartonIndex = nextIndex;
      }
      currentIndex = nextIndex;
    }
    return lastPartonIndex;
  }

  bool mPassThrough = false;
  bool mFindLastPartonicMother = false;
  bool mWarnedPartonicMotherDepth = false;
  bool mFillAnyTable = false;
  bool mProduceMcCollisions = false;
  bool mProduceMcParticles = false;
  bool mProduceMcMothers = false;
  bool mProduceMcPartonicMothers = false;

  bool mProduceCollisionLabels = false;
  bool mProduceTrackLabels = false;
  bool mProduceDaughterLabels = false;
  bool mProducePhotonLabels = false;
  bool mProduceLambdaLabels = false;
  bool mProduceK0shortLabels = false;
  bool mProduceD0Labels = false;
  bool mProduceLcLabels = false;
  bool mProduceSigmaLabels = false;
  bool mProduceSigmaPlusLabels = false;
  bool mProduceSigmaPlusPcmLabels = false;
  bool mProduceXiLabels = false;
  bool mProduceOmegaLabels = false;
  bool mProduceMcMotherLabels = false;
  float mCharmYGenMax = 0.8f;

  float mEtaAcceptanceMcOnly = 0.8f;
  float mEtaAcceptanceMcReco = 1.f;

  std::unordered_map<int64_t, int64_t> mCollisionMap;

  std::unordered_map<int64_t, int64_t> mMcParticleMap;
  std::unordered_map<int64_t, int64_t> mMcMotherMap;
  std::unordered_map<int64_t, int64_t> mMcPartonicMotherMap;
};

struct McBuilderDerivedToDerivedProducts : o2::framework::ProducesGroup {
  o2::framework::Produces<o2::aod::StoredFMcCols> producedMcCollisions;
  o2::framework::Produces<o2::aod::StoredFMcParticles> producedMcParticles;
  o2::framework::Produces<o2::aod::StoredFMcMothers> producedMothers;
  o2::framework::Produces<o2::aod::StoredFMcPartMoths> producedPartonicMothers;
  o2::framework::Produces<o2::aod::StoredFMcMotherLabels> producedMcMotherLabels;

  o2::framework::Produces<o2::aod::StoredFColLabels> producedCollisionLabels;
  o2::framework::Produces<o2::aod::StoredFTrackLabels> producedTrackLabels;
  o2::framework::Produces<o2::aod::StoredFDaughterLabels> producedDaughterLabels;
  o2::framework::Produces<o2::aod::StoredFSigmaLabels> producedSigmaLabels;
  o2::framework::Produces<o2::aod::StoredFSigmaPlusLabels> producedSigmaPlusLabels;
  o2::framework::Produces<o2::aod::StoredFSigmaPlusPcmLabels> producedSigmaPlusPcmLabels;
  o2::framework::Produces<o2::aod::StoredFLambdaLabels> producedLambdaLabels;
  o2::framework::Produces<o2::aod::StoredFXiLabels> producedXiLabels;
};

struct ConfMcTablesDerivedToDerived : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("McTables");
  o2::framework::Configurable<bool> requireMcLabel{"requireMcLabel", false, "Reject particles without an associated MC particle instead of writing a -1 label"}; // dummy configuration for now
};

/// Copies MC information from one femto derived file into another.
/// The ancestry is already resolved upstream (FMcMothers / FMcPartMoths /
/// FMcMotherLabels), so this only remaps indices: each source row is copied on
/// first use and cached for the rest of the dataframe.
class McBuilderDerivedToDerived
{
 public:
  McBuilderDerivedToDerived() = default;
  ~McBuilderDerivedToDerived() = default;

  template <typename T>
  void init(T& config)
  {
    LOG(info) << "Initialize derived-to-derived monte carlo builder...";
    mRequireMcLabel = config.requireMcLabel.value;
    LOG(info) << "Initialization done...";
  }

  /// Write one FColLabels row. Call exactly once per produced collision,
  /// directly after collisionBuilder.processCollision().
  template <typename T1, typename T2, typename T3>
  void fillCollisionWithLabel(T1 const& col, T2 const& /*mcCols*/, T3& mcProducts)
  {
    if (!col.has_fMcCol()) {
      mcProducts.producedCollisionLabels(-1);
      return;
    }
    auto mcCol = col.template fMcCol_as<T2>();
    mcProducts.producedCollisionLabels(this->getOrCreateMcCollisionRow(mcCol, mcProducts));
  }

  /// True if this track has no MC particle and we are configured to drop such tracks.
  template <typename T>
  bool rejectParticle(T const& particle) const
  {
    return mRequireMcLabel && !particle.has_fMcParticle();
  }

  /// Write one FTrackLabels row. Call exactly once per produced track row.
  /// mcParticles must be joined with FMcMotherLabels so the mother indices resolve.
  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename T6>
  void fillTrackWithLabel(T1 const& track, T2 const& mcCols, T3 const& /*mcParticles*/, T4 const& mcMothers, T5 const& mcPartonicMothers, T6& mcProducts)
  {
    if (!track.has_fMcParticle()) {
      mcProducts.producedTrackLabels(-1);
      return;
    }
    auto mcParticle = track.template fMcParticle_as<T3>();
    mcProducts.producedTrackLabels(
      this->getOrCreateMcParticleRow(mcParticle, mcCols, mcMothers, mcPartonicMothers, mcProducts));
  }

  /// Write one FDaughterLabels row. Call exactly once per produced daughter row.
  /// daughter must be a row of FDaughters joined with FDaughterLabels upstream.
  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename T6>
  void fillDaughterWithLabel(T1 const& daughter, T2 const& mcCols, T3 const& /*mcParticles*/, T4 const& mcMothers, T5 const& mcPartonicMothers, T6& mcProducts)
  {
    if (!daughter.has_fMcParticle()) {
      mcProducts.producedDaughterLabels(-1);
      return;
    }
    auto mcParticle = daughter.template fMcParticle_as<T3>();
    mcProducts.producedDaughterLabels(
      this->getOrCreateMcParticleRow(mcParticle, mcCols, mcMothers, mcPartonicMothers, mcProducts));
  }

  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename T6>
  void fillSigmaWithLabel(T1 const& sigma, T2 const& mcCols, T3 const& /*mcParticles*/, T4 const& mcMothers, T5 const& mcPartonicMothers, T6& mcProducts)
  {
    if (!sigma.has_fMcParticle()) {
      mcProducts.producedSigmaLabels(-1);
      return;
    }
    auto mcParticle = sigma.template fMcParticle_as<T3>();
    mcProducts.producedSigmaLabels(
      this->getOrCreateMcParticleRow(mcParticle, mcCols, mcMothers, mcPartonicMothers, mcProducts));
  }

  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename T6>
  void fillSigmaPlusWithLabel(T1 const& sigmaPlus, T2 const& mcCols, T3 const& /*mcParticles*/, T4 const& mcMothers, T5 const& mcPartonicMothers, T6& mcProducts)
  {
    if (!sigmaPlus.has_fMcParticle()) {
      mcProducts.producedSigmaPlusLabels(-1);
      return;
    }
    auto mcParticle = sigmaPlus.template fMcParticle_as<T3>();
    mcProducts.producedSigmaPlusLabels(
      this->getOrCreateMcParticleRow(mcParticle, mcCols, mcMothers, mcPartonicMothers, mcProducts));
  }

  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename T6>
  void fillSigmaPlusPcmWithLabel(T1 const& sigmaPlusPcm, T2 const& mcCols, T3 const& /*mcParticles*/, T4 const& mcMothers, T5 const& mcPartonicMothers, T6& mcProducts)
  {
    if (!sigmaPlusPcm.has_fMcParticle()) {
      mcProducts.producedSigmaPlusPcmLabels(-1);
      return;
    }
    auto mcParticle = sigmaPlusPcm.template fMcParticle_as<T3>();
    mcProducts.producedSigmaPlusPcmLabels(
      this->getOrCreateMcParticleRow(mcParticle, mcCols, mcMothers, mcPartonicMothers, mcProducts));
  }

  /// Write one FLambdaLabels row. lambda must be joined with FLambdaLabels upstream.
  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename T6>
  void fillLambdaWithLabel(T1 const& lambda, T2 const& mcCols, T3 const& /*mcParticles*/, T4 const& mcMothers, T5 const& mcPartonicMothers, T6& mcProducts)
  {
    if (!lambda.has_fMcParticle()) {
      mcProducts.producedLambdaLabels(-1);
      return;
    }
    auto mcParticle = lambda.template fMcParticle_as<T3>();
    mcProducts.producedLambdaLabels(
      this->getOrCreateMcParticleRow(mcParticle, mcCols, mcMothers, mcPartonicMothers, mcProducts));
  }

  /// Write one FXiLabels row. xi must be joined with FXiLabels upstream.
  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename T6>
  void fillXiWithLabel(T1 const& xi, T2 const& mcCols, T3 const& /*mcParticles*/, T4 const& mcMothers, T5 const& mcPartonicMothers, T6& mcProducts)
  {
    if (!xi.has_fMcParticle()) {
      mcProducts.producedXiLabels(-1);
      return;
    }
    auto mcParticle = xi.template fMcParticle_as<T3>();
    mcProducts.producedXiLabels(
      this->getOrCreateMcParticleRow(mcParticle, mcCols, mcMothers, mcPartonicMothers, mcProducts));
  }

  template <typename T1, typename T2>
  void reset(T1 const& mcCols, T2 const& mcParticles)
  {
    mCollisionMap.clear();
    mCollisionMap.reserve(mcCols.size());
    mMcParticleMap.clear();
    mMcParticleMap.reserve(mcParticles.size());
    mMcMotherMap.clear();
    mMcMotherMap.reserve(mcParticles.size());
    mMcPartonicMotherMap.clear();
    mMcPartonicMotherMap.reserve(mcParticles.size());
  }

 private:
  template <typename T1, typename T2>
  int64_t getOrCreateMcCollisionRow(T1 const& mcCol, T2& mcProducts)
  {
    const int64_t gid = mcCol.globalIndex();
    auto it = mCollisionMap.find(gid);
    if (it != mCollisionMap.end()) {
      return it->second;
    }
    mcProducts.producedMcCollisions(mcCol.posZ(),
                                    mcCol.mult(),
                                    mcCol.cent());
    const int64_t row = mcProducts.producedMcCollisions.lastIndex();
    mCollisionMap.emplace(gid, row);
    return row;
  }

  /// Find-or-create the FMcParticles row. On first creation the mother and
  /// partonic mother rows are copied and the single matching FMcMotherLabels row
  /// is written, so the two tables stay in lockstep exactly as in McBuilder.
  template <typename T1, typename T2, typename T3, typename T4, typename T5>
  int64_t getOrCreateMcParticleRow(T1 const& mcParticle, T2 const& /*mcCols*/, T3 const& /*mcMothers*/, T4 const& /*mcPartonicMothers*/, T5& mcProducts)
  {
    const int64_t gid = mcParticle.globalIndex();
    auto it = mMcParticleMap.find(gid);
    if (it != mMcParticleMap.end()) {
      return it->second;
    }

    // NOTE: the MC collision of the particle, not of the reconstructed collision.
    // These differ for wrongly associated particles, which is the point of keeping it.
    int64_t mcColId = -1;
    if (mcParticle.has_fMcCol()) {
      auto mcCol = mcParticle.template fMcCol_as<T2>();
      mcColId = this->getOrCreateMcCollisionRow(mcCol, mcProducts);
    }

    mcProducts.producedMcParticles(mcColId,
                                   mcParticle.origin(),
                                   mcParticle.pdgCode(),
                                   mcParticle.signedPt(),
                                   mcParticle.eta(),
                                   mcParticle.phi());
    const int64_t row = mcProducts.producedMcParticles.lastIndex();
    mMcParticleMap.emplace(gid, row);

    // --- mother ---
    int64_t mcMotherRow = -1;
    if (mcParticle.has_fMcMother()) {
      auto mother = mcParticle.template fMcMother_as<T3>();
      const int64_t motherGid = mother.globalIndex();
      auto itM = mMcMotherMap.find(motherGid);
      if (itM != mMcMotherMap.end()) {
        mcMotherRow = itM->second;
      } else {
        mcProducts.producedMothers(mother.origin(),
                                   mother.pdgCode(),
                                   mother.signedPt(),
                                   mother.eta(),
                                   mother.phi(),
                                   mother.grandMotherPdgCode());
        mcMotherRow = mcProducts.producedMothers.lastIndex();
        mMcMotherMap.emplace(motherGid, mcMotherRow);
      }
    }

    // --- partonic mother ---
    int64_t mcPartonicMotherRow = -1;
    if (mcParticle.has_fMcPartMoth()) {
      auto partonicMother = mcParticle.template fMcPartMoth_as<T4>();
      const int64_t partonicGid = partonicMother.globalIndex();
      auto itPM = mMcPartonicMotherMap.find(partonicGid);
      if (itPM != mMcPartonicMotherMap.end()) {
        mcPartonicMotherRow = itPM->second;
      } else {
        mcProducts.producedPartonicMothers(partonicMother.pdgCode());
        mcPartonicMotherRow = mcProducts.producedPartonicMothers.lastIndex();
        mMcPartonicMotherMap.emplace(partonicGid, mcPartonicMotherRow);
      }
    }

    // exactly one FMcMotherLabels row per FMcParticles row, written here and only here
    mcProducts.producedMcMotherLabels(mcMotherRow, mcPartonicMotherRow);

    return row;
  }

  bool mRequireMcLabel = false;

  std::unordered_map<int64_t, int64_t> mCollisionMap;
  std::unordered_map<int64_t, int64_t> mMcParticleMap;
  std::unordered_map<int64_t, int64_t> mMcMotherMap;
  std::unordered_map<int64_t, int64_t> mMcPartonicMotherMap;
};

} // namespace o2::analysis::femto::mcbuilder

#endif // PWGCF_FEMTO_CORE_MCBUILDER_H_
