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
#include <Framework/O2DatabasePDGPlugin.h>

#include <TMCProcess.h>
#include <TPDGCode.h>
#include <TParticlePDG.h>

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
  o2::framework::Configurable<int> ancestryDepth{"ancestryDepth", 1, "MC reco: number of generations of ancestors stored for the particles the reconstructed particles are labelled with (1: mother, 2: also the grandmother, ...; at least 1). Generated particles (mc only and pass through) get no extra ancestors, their mother is linked if it is stored anyway"};
  o2::framework::Configurable<bool> storePartonicMothers{"storePartonicMothers", true, "Store the partonic mother of every stored particle (not limited by ancestryDepth)"};
  o2::framework::Configurable<bool> findLastPartonicMother{"findLastPartonicMother", true, "If true, the partonic mother will be the first parton directly after the initial collision. If false, the partonic mother will be the last parton before hadronization"};
  o2::framework::Configurable<float> etaAcceptanceMcOnly{"etaAcceptanceMcOnly", 0.8, "For MC ONLY processing. |eta| acceptance for estimating primary track multiplicity"};
  o2::framework::Configurable<float> etaAcceptanceMcReco{"etaAcceptanceMcReco", 1, "For MC/RECO processing. |eta| acceptance for generated particles"};
  o2::framework::Configurable<float> charmYGenMax{"charmYGenMax", 0.8f, "Max |y| (rapidity) for generated charm hadrons (mc-only truth acceptance)"};
};

struct McBuilderProducts : o2::framework::ProducesGroup {
  o2::framework::Produces<o2::aod::FMcCols> producedMcCollisions;
  o2::framework::Produces<o2::aod::FMcParticles> producedMcParticles;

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
  o2::framework::Configurable<int> pdgCodeAbs{"pdgCodeAbs", 2212, "PDG code, only its absolute value is used (0: all). Select particle or antiparticle with chargeSign"};
  o2::framework::Configurable<int> chargeSign{"chargeSign", 1, "Sign of the electric charge: +1 positive, -1 negative, 0 both (e.g. -1 with 3312 selects Xi-). For neutral particles +1 (-1) selects particles (antiparticles), i.e. the sign of the pdg code"};
  // origin
  o2::framework::Configurable<bool> requireOrigin{"requireOrigin", false, "If true, only particles with the origin given in 'origin' are selected"};
  o2::framework::Configurable<int> origin{"origin", static_cast<int>(modes::McOrigin::kPhysicalPrimary), "Required mc origin, only used if requireOrigin is true (see modes::McOrigin; 2: physical primary)"};
};

inline constexpr const char PrefixMcParticleSelection1[] = "McParticleSelection1";
inline constexpr const char PrefixMcParticleSelection2[] = "McParticleSelection2";
inline constexpr const char PrefixMcParticleSelection3[] = "McParticleSelection3";

using ConfMcParticleSelection1 = ConfMcParticleSelection<PrefixMcParticleSelection1>;
using ConfMcParticleSelection2 = ConfMcParticleSelection<PrefixMcParticleSelection2>;
using ConfMcParticleSelection3 = ConfMcParticleSelection<PrefixMcParticleSelection3>;

class McBuilder
{
 public:
  McBuilder() = default;
  ~McBuilder() = default;

  template <typename T1, typename T2, typename T3, typename T4>
  void init(T1& config, T2& table, T3& initContext, T4& pdgDb)
  {
    LOG(info) << "Initialize monte carlo builder...";

    // needed for the charge of the mc particles (sign of the stored signed pt)
    mPdgDb = pdgDb.operator->();

    mPassThrough = config.passThrough.value;
    mEtaAcceptanceMcOnly = config.etaAcceptanceMcOnly.value;
    mEtaAcceptanceMcReco = config.etaAcceptanceMcReco.value;
    mFindLastPartonicMother = config.findLastPartonicMother.value;
    mAncestryDepth = config.ancestryDepth.value;
    if (mAncestryDepth < 1) {
      // the mother of the daughters is the label of resonances, Sigma0s, ... and the true mother is needed by the pair cleaner
      LOG(fatal) << "MonteCarlo.ancestryDepth has to be >= 1 (1: mother, 2: also the grandmother, ...). Breaking...";
    }
    mStorePartonicMothers = config.storePartonicMothers.value;
    mCharmYGenMax = config.charmYGenMax.value;

    mProduceMcCollisions = utils::enableTable("FMcCols_001", table.produceMcCollisions.value, initContext);
    mProduceMcParticles = utils::enableTable("FMcParticles_002", table.produceMcParticles.value, initContext);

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
        mProduceMcParticles ||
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
    // all other particles use the generic getOrigin inside createMcParticleRow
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
    // generated particles get no extra ancestors, their mother is linked if it is stored anyway
    this->getOrCreateMcParticleRow<system>(mcParticle, mcParticles, mcCol, mcProducts, 0);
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
      return;
    }
    fillMcLabelGeneric<system>(lambda, mcParticles, mcCols, mcProducts, [](auto& prod, int64_t p) { prod.producedLambdaLabels(p); });
  }

  template <modes::System system, typename T1, typename T2, typename T3, typename T4>
  void fillMcK0shortWithLabel(T1 const& k0short, T2 const& mcParticles, T3 const& mcCols, T4& mcProducts)
  {
    if (!mProduceK0shortLabels) {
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

    auto mcParticle = mcParticles.rawIteratorAt(indexMcRec - mcParticles.offset());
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

    auto mcParticle = mcParticles.rawIteratorAt(indexMcRec - mcParticles.offset());
    auto mcCol = mcParticle.template mcCollision_as<T4>();
    int64_t mcParticleRow = this->getOrCreateMcParticleRow<system>(mcParticle, mcParticles, mcCol, mcProducts);

    mcProducts.producedLcLabels(mcParticleRow);
  }

  template <modes::System system, typename T1, typename T2, typename T3, typename T4>
  void fillMcSigmaWithLabel(T1 const& sigmaDaughter, T2 const& mcParticles, T3 const& mcCols, T4& mcProducts)
  {
    if (!mProduceSigmaLabels) {
      return;
    }
    fillMcLabelGeneric<system>(sigmaDaughter, mcParticles, mcCols, mcProducts, [](auto& prod, int64_t p) { prod.producedSigmaLabels(p); }, true);
  }

  template <modes::System system, typename T1, typename T2, typename T3, typename T4>
  void fillMcSigmaPlusWithLabel(T1 const& sigmaPlusDaughter, T2 const& mcParticles, T3 const& mcCols, T4& mcProducts)
  {
    if (!mProduceSigmaPlusLabels) {
      return;
    }
    fillMcLabelGeneric<system>(sigmaPlusDaughter, mcParticles, mcCols, mcProducts, [](auto& prod, int64_t p) { prod.producedSigmaPlusLabels(p); }, true);
  }

  template <modes::System system, typename T1, typename T2, typename T3, typename T4, typename T5>
  void fillMcSigmaPlusPcmWithLabel(T1 const& sigmaPlusPcm, T2 const& chaDaughter, T3 const& mcParticles, T4 const& mcCols, T5& mcProducts)
  {
    if (!mProduceSigmaPlusPcmLabels) {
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
      return;
    }
    fillMcLabelGeneric<system>(xi, mcParticles, mcCols, mcProducts, [](auto& prod, int64_t p) { prod.producedXiLabels(p); });
  }

  template <modes::System system, typename T1, typename T2, typename T3, typename T4>
  void fillMcOmegaWithLabel(T1 const& omega, T2 const& mcParticles, T3 const& mcCols, T4& mcProducts)
  {
    if (!mProduceOmegaLabels) {
      return;
    }
    fillMcLabelGeneric<system>(omega, mcParticles, mcCols, mcProducts, [](auto& prod, int64_t p) { prod.producedOmegaLabels(p); });
  }

  bool fillAnyTable() const { return mFillAnyTable; }
  bool isPassThrough() const { return mPassThrough; }

  template <typename T1, typename T2>
  void reset(T1 const& mcCollisions, T2 const& mcParticles)
  {
    if (!mPendingMcParticles.empty()) {
      LOG(fatal) << "The mc particles of the previous dataframe were not written, flushMcParticles() has to be called at the end of every process function. Breaking...";
    }
    mCollisionMap.clear();
    mCollisionMap.reserve(mcCollisions.size());
    mMcParticleMap.clear();
    mMcParticleMap.reserve(mcParticles.size());
  }

  /// write the mc particles of the dataframe, call once at the end of every process function. The rows are written
  /// in the order they were created (so the labels written before stay valid), the mother and the partonic mother of
  /// every row are linked if they are stored, independent of which particle needed them first
  template <typename T1>
  void flushMcParticles(T1& mcProducts)
  {
    auto rowOf = [this](int64_t generatorIndex) -> int64_t {
      if (generatorIndex < 0) {
        return -1;
      }
      auto it = mMcParticleMap.find(generatorIndex);
      return it == mMcParticleMap.end() ? -1 : it->second;
    };
    for (auto const& particle : mPendingMcParticles) {
      mcProducts.producedMcParticles(particle.mcColRow,
                                     particle.origin,
                                     particle.pdgCode,
                                     particle.signedPt,
                                     particle.eta,
                                     particle.phi,
                                     rowOf(particle.motherIndex),
                                     rowOf(particle.partonicMotherIndex));
    }
    mPendingMcParticles.clear();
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

  /// end of the decay history: beam particles, strings/clusters and partons are not mothers of a particle
  template <typename T1>
  static bool isEndOfAncestry(T1 const& particle)
  {
    const int pdgAbs = std::abs(particle.pdgCode());
    const bool isParton = pdgAbs <= PDG_t::kTop || pdgAbs == PDG_t::kGluon;
    const bool isDiquark = RecoDecay::isDiquark(pdgAbs);
    constexpr int CodeCluster = 91;
    constexpr int CodeString = 92;
    const bool isStringOrCluster = pdgAbs == CodeCluster || pdgAbs == CodeString;
    constexpr int BeamStatusMin = 11; // generator status codes of the beam particles and the incoming partons
    constexpr int BeamStatusMax = 19;
    // the status code is a generator status only for particles of the generator, for particles of the transport code
    // it holds the creation process (e.g. kPDecay = 4, which would be read as the HepMC beam status)
    bool isBeam = false;
    if (particle.producedByGenerator()) {
      const int status = std::abs(o2::mcgenstatus::getGenStatusCode(particle.statusCode()));
      constexpr int HepMcBeamStatus = 4;
      isBeam = (status >= BeamStatusMin && status <= BeamStatusMax) || o2::mcgenstatus::getHepMCStatusCode(particle.statusCode()) == HepMcBeamStatus;
    }
    return isParton || isDiquark || isStringOrCluster || isBeam;
  }

  /// generator index of the mother of a particle, -1 if it has none (see isEndOfAncestry)
  template <typename T1, typename T2>
  static int64_t motherIndex(T2 const& particle)
  {
    if (!particle.has_mothers()) {
      return -1;
    }
    auto mother = particle.template mothers_as<T1>().front();
    return isEndOfAncestry(mother) ? -1 : mother.globalIndex();
  }

  /// origin of a short-lived particle the generator decayed in a strong/electromagnetic decay (a resonance like
  /// rho, phi, K*, omega, pi0, eta, Sigma0): it is never a physical primary, the products of its decay are.
  /// - from a secondary decay if one of its ancestors is a physical primary (e.g. a weakly decaying strange hadron,
  ///   decayed by the generator): by definition the decay products of a physical primary are secondaries
  /// - non-prompt if a charm or beauty hadron is among its ancestors (it comes from a heavy-flavour decay, the
  ///   resonance does not tell which); charm and beauty hadrons are not physical primaries
  /// - prompt otherwise
  template <typename T1, typename T2>
  modes::McOrigin getResonanceOrigin(T2 const& particle, T1 const& mcParticles)
  {
    constexpr int MaxAncestryDepth = 30; // guards against cyclic mother chains, hadronic decay chains are much shorter
    int64_t index = motherIndex<T1>(particle);
    for (int depth = 0; index >= 0 && depth < MaxAncestryDepth; depth++) {
      auto ancestor = mcParticles.rawIteratorAt(index - mcParticles.offset());
      if (ancestor.isPhysicalPrimary()) {
        return modes::McOrigin::kFromSecondaryDecay;
      }
      index = motherIndex<T1>(ancestor);
    }
    // RecoDecay::getParticleOrigin returns none, charm or beauty; it needs an iterator of the full particle table
    const auto origin = RecoDecay::getParticleOrigin(mcParticles, mcParticles.rawIteratorAt(particle.globalIndex() - mcParticles.offset()));
    return origin == RecoDecay::OriginType::None ? modes::McOrigin::kPrompt : modes::McOrigin::kNonPrompt;
  }

  template <typename T1, typename T2>
  modes::McOrigin getOrigin(T2 const& mcParticle, T1 const& mcParticles)
  {
    // whether a particle is misidentified or not can only be checked by qa/pair task later so it is not set here
    // whether a particle is associated to the wrong collision or not can only be checked by qa/pair task later so it is not set here
    if (mcParticle.isPhysicalPrimary()) {
      return modes::McOrigin::kPhysicalPrimary;
    }

    if (mcParticle.producedByGenerator()) {
      // a short-lived particle decayed by the generator in a strong/electromagnetic decay: its decay products are
      // physical primaries
      if (mcParticle.has_daughters()) {
        for (auto const& daughter : mcParticle.template daughters_as<T1>()) {
          if (daughter.isPhysicalPrimary()) {
            return this->getResonanceOrigin(mcParticle, mcParticles);
          }
        }
      }
      // A non-primary the generator itself produced can only come from a decay the generator
      // performed, and strong/EM decay products are primaries by definition - so this is a
      // weak decay. NOTE: getProcess() returns kPrimary (0) for every generator particle,
      // so the kPDecay check below never fires for them.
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

  /// row of a generated particle in FMcParticles, created on first use (written by flushMcParticles()). The
  /// ancestors of the particle are created up to ancestryDepth generations (0 for generated particles in mc only and
  /// pass through, which only link their mother if it is stored anyway).
  template <modes::System system, typename T1, typename T2, typename T3, typename T4>
  int64_t getOrCreateMcParticleRow(T1 const& mcParticle, T2 const& mcParticles, T3 const& mcCol, T4& mcProducts, int ancestryDepth = -1)
  {
    const int64_t row = this->createMcParticleRow<system>(mcParticle, mcParticles, mcCol, mcProducts);
    const int depth = ancestryDepth < 0 ? mAncestryDepth : ancestryDepth;
    int64_t index = motherIndex<T2>(mcParticle);
    for (int generation = 0; generation < depth && index >= 0; generation++) {
      auto mother = mcParticles.rawIteratorAt(index - mcParticles.offset());
      this->createMcParticleRow<system>(mother, mcParticles, mcCol, mcProducts);
      index = motherIndex<T2>(mother);
    }
    return row;
  }

  struct PendingMcParticle {
    int64_t mcColRow = -1;
    datatypes::McOriginType origin = 0;
    int pdgCode = 0;
    float signedPt = 0.f;
    float eta = 0.f;
    float phi = 0.f;
    int64_t motherIndex = -1;         // generator index, resolved to a row in flushMcParticles()
    int64_t partonicMotherIndex = -1; // generator index, resolved to a row in flushMcParticles()
  };

  /// find-or-create the row of one particle (without its ancestors), the partonic mother is a row as well
  template <modes::System system, typename T1, typename T2, typename T3, typename T4>
  int64_t createMcParticleRow(T1 const& mcParticle, T2 const& mcParticles, T3 const& mcCol, T4& mcProducts, bool isPartonicMother = false)
  {
    const int64_t generatorIndex = mcParticle.globalIndex();
    if (auto it = mMcParticleMap.find(generatorIndex); it != mMcParticleMap.end()) {
      return it->second;
    }
    PendingMcParticle particle;
    particle.mcColRow = this->getMcColId<system>(mcCol, mcProducts);
    particle.pdgCode = mcParticle.pdgCode();
    particle.signedPt = mcParticle.pt() * this->chargeSign(mcParticle.pdgCode());
    particle.eta = mcParticle.eta();
    particle.phi = mcParticle.phi();
    if (isPartonicMother) {
      // partons have no origin and no ancestry of their own
      particle.origin = static_cast<datatypes::McOriginType>(modes::McOrigin::kNoMcParticle);
    } else {
      const int pdgAbs = std::abs(mcParticle.pdgCode());
      const bool isCharmHadron = pdgAbs == o2::constants::physics::Pdg::kD0 || pdgAbs == o2::constants::physics::Pdg::kLambdaCPlus;
      particle.origin = static_cast<datatypes::McOriginType>(isCharmHadron ? this->getHeavyFlavourOrigin(mcParticle, mcParticles) : this->getOrigin(mcParticle, mcParticles));
      particle.motherIndex = motherIndex<T2>(mcParticle);
      if (mStorePartonicMothers) {
        particle.partonicMotherIndex = mFindLastPartonicMother ? this->findLastPartonicMother(mcParticle, mcParticles) : this->findFirstPartonicMother(mcParticle, mcParticles);
      }
    }
    const auto row = static_cast<int64_t>(mPendingMcParticles.size());
    mPendingMcParticles.push_back(particle);
    mMcParticleMap.emplace(generatorIndex, row);
    if (particle.partonicMotherIndex >= 0) {
      this->createMcParticleRow<system>(mcParticles.rawIteratorAt(particle.partonicMotherIndex - mcParticles.offset()), mcParticles, mcCol, mcProducts, true);
    }
    return row;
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

  /// sign stored with the pt of an mc particle: the sign of its electric charge, like for reconstructed particles
  /// (not the sign of the pdg code, which differs e.g. for Xi-, Omega-, Sigma-, e- and mu-, whose pdg codes are positive).
  /// Neutral particles (and pdg codes unknown to the database) get the sign of the pdg code, so that particles and
  /// antiparticles (e.g. Lambda and anti-Lambda) can still be told apart
  [[nodiscard]] float chargeSign(int pdgCode) const
  {
    const auto* pdgParticle = mPdgDb->GetParticle(pdgCode);
    if (pdgParticle != nullptr && std::fabs(pdgParticle->Charge()) > o2::constants::math::Almost0) {
      return pdgParticle->Charge() > 0. ? 1.f : -1.f;
    }
    return static_cast<float>(utils::signum(pdgCode));
  }

  o2::framework::O2DatabasePDGImpl* mPdgDb = nullptr;
  bool mPassThrough = false;
  bool mFindLastPartonicMother = false;
  bool mWarnedPartonicMotherDepth = false;
  bool mFillAnyTable = false;
  bool mProduceMcCollisions = false;
  bool mProduceMcParticles = false;
  int mAncestryDepth = 1;
  bool mStorePartonicMothers = true;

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
  float mCharmYGenMax = 0.8f;

  float mEtaAcceptanceMcOnly = 0.8f;
  float mEtaAcceptanceMcReco = 1.f;

  std::unordered_map<int64_t, int64_t> mCollisionMap;

  std::unordered_map<int64_t, int64_t> mMcParticleMap;
  std::vector<PendingMcParticle> mPendingMcParticles;
};

struct McBuilderDerivedToDerivedProducts : o2::framework::ProducesGroup {
  o2::framework::Produces<o2::aod::StoredFMcCols> producedMcCollisions;
  o2::framework::Produces<o2::aod::StoredFMcParticles> producedMcParticles;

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
/// The ancestry is already resolved upstream (mother and partonic mother are rows
/// of FMcParticles), so this only remaps indices: each source row is copied on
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
  template <typename T1, typename T2, typename T3, typename T4>
  void fillTrackWithLabel(T1 const& track, T2 const& mcCols, T3 const& /*mcParticles*/, T4& mcProducts)
  {
    if (!track.has_fMcParticle()) {
      mcProducts.producedTrackLabels(-1);
      return;
    }
    auto mcParticle = track.template fMcParticle_as<T3>();
    mcProducts.producedTrackLabels(
      this->template getOrCreateMcParticleRow<T3>(mcParticle, mcCols, mcProducts));
  }

  /// Write one FDaughterLabels row. Call exactly once per produced daughter row.
  /// daughter must be a row of FDaughters joined with FDaughterLabels upstream.
  template <typename T1, typename T2, typename T3, typename T4>
  void fillDaughterWithLabel(T1 const& daughter, T2 const& mcCols, T3 const& /*mcParticles*/, T4& mcProducts)
  {
    if (!daughter.has_fMcParticle()) {
      mcProducts.producedDaughterLabels(-1);
      return;
    }
    auto mcParticle = daughter.template fMcParticle_as<T3>();
    mcProducts.producedDaughterLabels(
      this->template getOrCreateMcParticleRow<T3>(mcParticle, mcCols, mcProducts));
  }

  template <typename T1, typename T2, typename T3, typename T4>
  void fillSigmaWithLabel(T1 const& sigma, T2 const& mcCols, T3 const& /*mcParticles*/, T4& mcProducts)
  {
    if (!sigma.has_fMcParticle()) {
      mcProducts.producedSigmaLabels(-1);
      return;
    }
    auto mcParticle = sigma.template fMcParticle_as<T3>();
    mcProducts.producedSigmaLabels(
      this->template getOrCreateMcParticleRow<T3>(mcParticle, mcCols, mcProducts));
  }

  template <typename T1, typename T2, typename T3, typename T4>
  void fillSigmaPlusWithLabel(T1 const& sigmaPlus, T2 const& mcCols, T3 const& /*mcParticles*/, T4& mcProducts)
  {
    if (!sigmaPlus.has_fMcParticle()) {
      mcProducts.producedSigmaPlusLabels(-1);
      return;
    }
    auto mcParticle = sigmaPlus.template fMcParticle_as<T3>();
    mcProducts.producedSigmaPlusLabels(
      this->template getOrCreateMcParticleRow<T3>(mcParticle, mcCols, mcProducts));
  }

  template <typename T1, typename T2, typename T3, typename T4>
  void fillSigmaPlusPcmWithLabel(T1 const& sigmaPlusPcm, T2 const& mcCols, T3 const& /*mcParticles*/, T4& mcProducts)
  {
    if (!sigmaPlusPcm.has_fMcParticle()) {
      mcProducts.producedSigmaPlusPcmLabels(-1);
      return;
    }
    auto mcParticle = sigmaPlusPcm.template fMcParticle_as<T3>();
    mcProducts.producedSigmaPlusPcmLabels(
      this->template getOrCreateMcParticleRow<T3>(mcParticle, mcCols, mcProducts));
  }

  /// Write one FLambdaLabels row. lambda must be joined with FLambdaLabels upstream.
  template <typename T1, typename T2, typename T3, typename T4>
  void fillLambdaWithLabel(T1 const& lambda, T2 const& mcCols, T3 const& /*mcParticles*/, T4& mcProducts)
  {
    if (!lambda.has_fMcParticle()) {
      mcProducts.producedLambdaLabels(-1);
      return;
    }
    auto mcParticle = lambda.template fMcParticle_as<T3>();
    mcProducts.producedLambdaLabels(
      this->template getOrCreateMcParticleRow<T3>(mcParticle, mcCols, mcProducts));
  }

  /// Write one FXiLabels row. xi must be joined with FXiLabels upstream.
  template <typename T1, typename T2, typename T3, typename T4>
  void fillXiWithLabel(T1 const& xi, T2 const& mcCols, T3 const& /*mcParticles*/, T4& mcProducts)
  {
    if (!xi.has_fMcParticle()) {
      mcProducts.producedXiLabels(-1);
      return;
    }
    auto mcParticle = xi.template fMcParticle_as<T3>();
    mcProducts.producedXiLabels(
      this->template getOrCreateMcParticleRow<T3>(mcParticle, mcCols, mcProducts));
  }

  template <typename T1, typename T2>
  void reset(T1 const& mcCols, T2 const& mcParticles)
  {
    mCollisionMap.clear();
    mCollisionMap.reserve(mcCols.size());
    mMcParticleMap.clear();
    mMcParticleMap.reserve(mcParticles.size());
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

  /// Find-or-create the FMcParticles row of a particle of the input table. The ancestors stored with it (mother and
  /// partonic mother, rows of the same table) are copied first, so their new rows are known when the row is written.
  template <typename T1, typename T2, typename T3, typename T4>
  int64_t getOrCreateMcParticleRow(T2 const& mcParticle, T3 const& mcCols, T4& mcProducts)
  {
    const int64_t gid = mcParticle.globalIndex();
    if (auto it = mMcParticleMap.find(gid); it != mMcParticleMap.end()) {
      return it->second;
    }
    int64_t motherRow = -1;
    if (mcParticle.has_fMcMother()) {
      motherRow = this->template getOrCreateMcParticleRow<T1>(mcParticle.template fMcMother_as<T1>(), mcCols, mcProducts);
    }
    int64_t partonicMotherRow = -1;
    if (mcParticle.has_fMcPartMoth()) {
      partonicMotherRow = this->template getOrCreateMcParticleRow<T1>(mcParticle.template fMcPartMoth_as<T1>(), mcCols, mcProducts);
    }

    // NOTE: the MC collision of the particle, not of the reconstructed collision.
    // These differ for wrongly associated particles, which is the point of keeping it.
    int64_t mcColId = -1;
    if (mcParticle.has_fMcCol()) {
      auto mcCol = mcParticle.template fMcCol_as<T3>();
      mcColId = this->getOrCreateMcCollisionRow(mcCol, mcProducts);
    }

    mcProducts.producedMcParticles(mcColId,
                                   mcParticle.origin(),
                                   mcParticle.pdgCode(),
                                   mcParticle.signedPt(),
                                   mcParticle.eta(),
                                   mcParticle.phi(),
                                   motherRow,
                                   partonicMotherRow);
    const int64_t row = mcProducts.producedMcParticles.lastIndex();
    mMcParticleMap.emplace(gid, row);
    return row;
  }

  bool mRequireMcLabel = false;

  std::unordered_map<int64_t, int64_t> mCollisionMap;
  std::unordered_map<int64_t, int64_t> mMcParticleMap;
};

} // namespace o2::analysis::femto::mcbuilder

#endif // PWGCF_FEMTO_CORE_MCBUILDER_H_
