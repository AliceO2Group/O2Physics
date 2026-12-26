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

/// \file JetTaggingUtilities.h
/// \brief Jet tagging related utilities
///
/// \author Nima Zardoshti <nima.zardoshti@cern.ch>
/// \author Hanseo Park <hanseo.park@cern.ch>

#ifndef PWGJE_CORE_JETTAGGINGUTILITIES_H_
#define PWGJE_CORE_JETTAGGINGUTILITIES_H_

#include "PWGJE/Core/JetUtilities.h"

#include "Common/Core/RecoDecay.h"

#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/Logger.h>

#include <TF1.h>
#include <TMath.h>

#include <Rtypes.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <limits>
#include <memory>
#include <numeric>
#include <span>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

enum JetTaggingSpecies {
  none = 0,
  charm = 1,
  beauty = 2,
  lightflavour = 3,
  lightquark = 4,
  gluon = 5,
  udg = 6,
  strange = 7,
};

enum BJetTaggingMethod {
  IPsN1 = 0,
  IPsN2 = 1,
  IPsN3 = 2,
  IPs3DN1 = 3,
  IPs3DN2 = 4,
  IPs3DN3 = 5,
  SV = 6,
  SV3D = 7
};

namespace jettaggingutilities
{
const int cmTomum = 10000; // using cm -> #mum for impact parameter (dca)

/// Look up corrected charged constituents by original JMcParticle index.
/// Keep the full truth graph in its original table, including unmodified
/// beauty-hadron momenta. Build this sparse map once per dataframe.
template <bool UseEwcs>
class JetParticleMomenta
{
  struct Momentum {
    float transverse, pseudorapidity, azimuth;
    int32_t collision;
    [[nodiscard]] float pt() const { return transverse; }
    [[nodiscard]] float eta() const { return pseudorapidity; }
    [[nodiscard]] float phi() const { return azimuth; }
  };
  std::unordered_map<int32_t, Momentum> momenta;

 public:
  void load(auto const& subs)
  {
    momenta.clear();
    momenta.reserve(subs.size());
    for (auto const& sub : subs) {
      if (sub.particleId() < 0 || !momenta.emplace(sub.particleId(), Momentum{sub.pt(), sub.eta(), sub.phi(), sub.mcCollisionId()}).second) {
        LOG(fatal) << "Invalid or duplicate EWCS particle source " << sub.particleId();
      }
    }
  }

  auto const& operator()(auto const& particle) const
  {
    if constexpr (UseEwcs) {
      const auto it = momenta.find(particle.globalIndex());
      if (it == momenta.end() || it->second.collision != particle.mcCollisionId()) {
        LOG(fatal) << "Missing or mismatched EWCS particle " << particle.globalIndex();
      }
      return it->second;
    } else {
      return particle;
    }
  }
};

enum class DecayChainTrackOrigin : uint8_t {
  Background = 0,
  LightPrimary = 1,
  LightSecondary = 2,
  PromptCharm = 3,
  NonPromptCharm = 4,
  Beauty = 5,
};

struct BJetParams {
  float jetpT = 0.0;
  float jetEta = 0.0;
  float jetPhi = 0.0;
  int nTracks = -1;
  int nSV = -1;
  float jetMass = 0.0;
};

struct BJetTrackParams {
  double trackpT = 0.0;
  double trackEta = 0.0;
  double dotProdTrackJet = 0.0;
  double dotProdTrackJetOverJet = 0.0;
  double deltaRJetTrack = 0.0;
  double signedIP2D = 0.0;
  double signedIP2DSign = 0.0;
  double signedIPz = 0.0;
  double signedIPzSign = 0.0;
  double signedIP3D = 0.0;
  double signedIP3DSign = 0.0;
  double momFraction = 0.0;
  double deltaRTrackVertex = 0.0;
  double trackPhi = 0.0;
  double trackCharge = 0.0;
  double trackITSChi2NCl = 0.0;
  double trackTPCChi2NCl = 0.0;
  double trackITSNCls = 0.0;
  double trackTPCNCls = 0.0;
  double trackTPCNCrossedRows = 0.0;
  int trackOrigin = -1;
  int trackVtxIndex = -1;
};

struct BJetSVParams {
  double svpT = 0.0;
  double deltaRSVJet = 0.0;
  double svMass = 0.0;
  double svfE = 0.0;
  double svIPxy = 0.0;
  double svCPA = 0.0;
  double svChi2PCA = 0.0;
  double dispersion = 0.0;
  double decayLength2D = 0.0;
  double decayLength2DError = 0.0;
  double decayLength3D = 0.0;
  double decayLength3DError = 0.0;
};

/// Classify particles and antiparticles using the jet tagger's hadron PDG lists.
inline JetTaggingSpecies getHadronFlavour(int pdgCode)
{
  using o2::constants::physics::Pdg;
  switch (std::abs(static_cast<int64_t>(pdgCode))) {
    case Pdg::kB0:
    case Pdg::kBPlus:
    case 10511:
    case 10521:
    case 513:
    case 523:
    case 10513:
    case 10523:
    case 20513:
    case 20523:
    case 515:
    case 525:
    case Pdg::kBS:
    case 10531:
    case 533:
    case 10533:
    case 20533:
    case 535:
    case 541:
    case 10541:
    case 543:
    case 10543:
    case 20543:
    case 545:
    case 551:
    case 10551:
    case 100551:
    case 110551:
    case 200551:
    case 210551:
    case 553:
    case 10553:
    case 20553:
    case 30553:
    case 100553:
    case 110553:
    case 120553:
    case 130553:
    case 200553:
    case 210553:
    case 220553:
    case 300553:
    case 9000553:
    case 9010553:
    case 555:
    case 10555:
    case 20555:
    case 100555:
    case 110555:
    case 120555:
    case 200555:
    case 557:
    case 100557:
    case Pdg::kLambdaB0:
    case 5112:
    case 5212:
    case 5222:
    case 5114:
    case 5214:
    case 5224:
    case 5132:
    case Pdg::kXiB0:
    case 5312:
    case 5322:
    case 5314:
    case 5324:
    case 5332:
    case 5334:
    case 5142:
    case 5242:
    case 5412:
    case 5422:
    case 5414:
    case 5424:
    case 5342:
    case 5432:
    case 5434:
    case 5442:
    case 5444:
    case 5512:
    case 5522:
    case 5514:
    case 5524:
    case 5532:
    case 5534:
    case 5542:
    case 5544:
    case 5554:
      return JetTaggingSpecies::beauty;
    case Pdg::kDPlus:
    case Pdg::kD0:
    case Pdg::kD0StarPlus:
    case Pdg::kD0Star0:
    case 413:
    case 423:
    case 10413:
    case 10423:
    case 20413:
    case 20423:
    case Pdg::kD2StarPlus:
    case Pdg::kD2Star0:
    case Pdg::kDS:
    case 10431:
    case Pdg::kDSStar:
    case Pdg::kDS1:
    case 20433:
    case Pdg::kDS2Star:
    case 441:
    case 10441:
    case 100441:
    case Pdg::kJPsi:
    case 10443:
    case Pdg::kChiC1:
    case 100443:
    case 30443:
    case 9000443:
    case 9010443:
    case 9020443:
    case 445:
    case 100445:
    case Pdg::kLambdaCPlus:
    case Pdg::kSigmaCPlusPlus:
    case 4212:
    case Pdg::kSigmaC0:
    case 4224:
    case 4214:
    case 4114:
    case Pdg::kXiCPlus:
    case Pdg::kXiC0:
    case 4322:
    case 4312:
    case 4324:
    case 4314:
    case Pdg::kOmegaC0:
    case 4334:
    case 4412:
    case Pdg::kXiCCPlusPlus:
    case 4414:
    case 4424:
    case 4432:
    case 4434:
    case 4444:
      return JetTaggingSpecies::charm;
    default:
      return JetTaggingSpecies::none;
  }
}

inline bool isBHadron(int pdgCode)
{
  return getHadronFlavour(pdgCode) == JetTaggingSpecies::beauty;
}

inline bool isCHadron(int pdgCode)
{
  return getHadronFlavour(pdgCode) == JetTaggingSpecies::charm;
}

/**
 * returns the globalIndex of the earliest mother of a particle in the shower. returns -1 if a suitable mother is not found
 *
 * @param particle MCParticle whose mother is to be found
 */
template <typename T>
int getOriginalMotherIndex(const typename T::iterator& particle)
{

  // if (!particle) {
  //   return -1.0;
  // }
  auto mother = particle;

  while (mother.has_mothers()) {

    mother = mother.template mothers_first_as<T>();

    int motherStatusCode = std::abs(mother.getGenStatusCode());

    if (motherStatusCode == 23 || motherStatusCode == 33 || motherStatusCode == 43 || motherStatusCode == 63) {
      return mother.globalIndex();
    }
  }
  return -1.0;
}

/**
 * returns the globalIndex of the earliest HF mother of a particle in the shower. returns -1 if a suitable mother is not found. Should be used only on already identified HF particles
 *
 * @param hfparticle MCParticle whose mother is to be found
 */

template <typename T>
int getOriginalHFMotherIndex(const typename T::iterator& hfparticle)
{

  // if (!hfparticle) {
  //   return -1.0;
  // }
  auto mother = hfparticle;

  while (mother.has_mothers()) {

    mother = mother.template mothers_first_as<T>();

    int motherStatusCode = std::abs(mother.getGenStatusCode());

    if (motherStatusCode == 23 || motherStatusCode == 33 || motherStatusCode == 43 || motherStatusCode == 63 || (motherStatusCode == 51 && mother.template mothers_first_as<T>().pdgCode() == 21)) {
      return mother.globalIndex();
    }
  }
  return -1.0;
}

/**
 * checks if atrack in a reco level jet originates from a HF shower. 0:no HF shower, 1:charm shower, 2:beauty shower. The first track originating from an HF shower can be extracted by reference
 *
 * @param jet
 * @param particles table of generator level particles to be searched through
 * @param hftrack track passed as reference which is then replaced by the first track that originated from an HF shower
 */
template <typename T, typename U, typename V>
int jetTrackFromHFShower(T const& jet, U const& /*tracks*/, V const& particles, typename U::iterator& hftrack, bool searchUpToQuark)
{

  bool hasMcParticle = false;
  int origin = -1;
  for (auto const& track : jet.template tracks_as<U>()) {
    hftrack = track; // for init if origin is 1 or 2, the track is not hftrack
    if (!track.has_mcParticle()) {
      continue;
    }
    hasMcParticle = true;
    auto const& particle = track.template mcParticle_as<V>();
    origin = RecoDecay::getParticleOrigin(particles, particle, searchUpToQuark);
    if (origin == RecoDecay::OriginType::Prompt || origin == RecoDecay::OriginType::NonPrompt) { // 1=charm , 2=beauty
      hftrack = track;
      if (origin == RecoDecay::OriginType::Prompt) {
        return JetTaggingSpecies::charm;
      }
      if (origin == RecoDecay::OriginType::NonPrompt) {
        return JetTaggingSpecies::beauty;
      }
    }
  }

  if (hasMcParticle) {
    return JetTaggingSpecies::lightflavour;
  } else {
    return JetTaggingSpecies::none;
  }
}

/**
 * checks if a particle in a generator level jet originates from a HF shower. 0:no HF shower, 1:charm shower, 2:beauty shower. The first particle originating from an HF shower can be extracted by reference
 *
 * @param jet
 * @param particles table of generator level particles to be searched through
 * @param hfparticle particle passed as reference which is then replaced by the first track that originated from an HF shower
 */
template <typename T, typename U>
int jetParticleFromHFShower(T const& jet, U const& particles, typename U::iterator& hfparticle, bool searchUpToQuark)
{

  for (const auto& particle : jet.template tracks_as<U>()) {
    hfparticle = particle; // for init if origin is 1 or 2, the particle is not hfparticle
    int origin = RecoDecay::getParticleOrigin(particles, particle, searchUpToQuark);
    if (origin == RecoDecay::OriginType::Prompt || origin == RecoDecay::OriginType::NonPrompt) { // 1=charm , 2=beauty
      hfparticle = particle;
      if (origin == RecoDecay::OriginType::Prompt) {
        return JetTaggingSpecies::charm;
      }
      if (origin == RecoDecay::OriginType::NonPrompt) {
        return JetTaggingSpecies::beauty;
      }
    }
  }
  return JetTaggingSpecies::lightflavour;
}

/**
 * returns if a reco level jet originates from a HF shower. 0:no HF shower, 1:charm shower, 2:beauty shower. The requirement is that the jet contains a particle from an HF shower and that the original HF quark is within dRMax of the jet axis in eta-phi
 *
 * @param jet
 * @param particles table of generator level particles to be searched through
 * @param dRMax maximum distance in eta-phi of initiating heavy-flavour quark from the jet axis
 */

template <typename T, typename U, typename V>
int mcdJetFromHFShower(T const& jet, U const& tracks, V const& particles, float dRMax = 0.25, bool searchUpToQuark = false)
{

  typename U::iterator hftrack;
  int origin = jetTrackFromHFShower(jet, tracks, particles, hftrack, searchUpToQuark);
  if (origin == JetTaggingSpecies::charm || origin == JetTaggingSpecies::beauty) {
    if (!hftrack.has_mcParticle()) {
      return JetTaggingSpecies::none;
    }
    auto const& hfparticle = hftrack.template mcParticle_as<V>();

    int originalHFMotherIndex = getOriginalHFMotherIndex<V>(hfparticle);
    if (originalHFMotherIndex > -1.0) {

      if (jetutilities::deltaR(jet, particles.iteratorAt(originalHFMotherIndex)) < dRMax) {

        return origin;

      } else {
        return JetTaggingSpecies::none;
      }

    } else {
      return JetTaggingSpecies::none;
    }

  } else {

    return JetTaggingSpecies::lightflavour;
  }
}

/**
 * checks if a generator level jet originates from a HF shower. 0:no HF shower, 1:charm shower, 2:beauty shower. The requirement is that the jet contains a particle from an HF shower and that the original HF quark is within dRMax of the jet axis in eta-phi
 *
 * @param jet
 * @param particles table of generator level particles to be searched through
 * @param dRMax maximum distance in eta-phi of initiating heavy-flavour quark from the jet axis
 */

template <typename T, typename U>
int mcpJetFromHFShower(T const& jet, U const& particles, float dRMax = 0.25, bool searchUpToQuark = false)
{

  typename U::iterator hfparticle;
  int origin = jetParticleFromHFShower(jet, particles, hfparticle, searchUpToQuark);
  if (origin == JetTaggingSpecies::charm || origin == JetTaggingSpecies::beauty) {

    int originalHFMotherIndex = getOriginalHFMotherIndex<U>(hfparticle);
    if (originalHFMotherIndex > -1.0) {

      if (jetutilities::deltaR(jet, particles.iteratorAt(originalHFMotherIndex)) < dRMax) {

        return origin;

      } else {
        return JetTaggingSpecies::none;
      }

    } else {
      return JetTaggingSpecies::none;
    }

  } else {

    return JetTaggingSpecies::lightflavour;
  }
}

/**
 * returns the pdg code of the original scattered parton closest to the jet axis, with the restriction that the parton and jet axis must be within dRMax in eta-phi
 *
 * @param jet
 * @param particles table of generator level particles to be searched through
 * @param dRMax maximum distance in eta-phi of initiating heavy-flavour quark from the jet axis
 */

template <typename T, typename U>
int jetOrigin(T const& jet, U const& particles, float dRMax = 0.25)
{
  bool firstPartonFound = false;
  typename U::iterator parton1;
  typename U::iterator parton2;
  for (auto const& particle : particles) {
    if (std::abs(particle.getGenStatusCode()) == 23) {
      if (!firstPartonFound) {
        parton1 = particle;
        firstPartonFound = true;
      } else {
        parton2 = particle;
      }
    }
  }

  float dR1 = jetutilities::deltaR(jet, parton1);
  float dR2 = jetutilities::deltaR(jet, parton2);

  if (dR1 <= dR2 && dR1 < dRMax) {

    return parton1.pdgCode();
  }
  if (dR2 <= dR1 && dR2 < dRMax) {

    return parton2.pdgCode();
  }

  return 0;
}

/**
 * return the jet flavor: 0 for lf-jet, 1 for c-jet, 2 for b-jet
 *
 * @param AnyJet the jet that we need to study its flavor
 * @param AllMCParticles a vector of all the mc particles stack
 */
template <typename AnyJet, typename AllMCParticles>
int16_t getJetFlavor(AnyJet const& jet, AllMCParticles const& mcparticles)
{
  bool charmQuark = false;
  for (auto const& mcpart : mcparticles) {
    int pdgcode = mcpart.pdgCode();
    if (std::abs(pdgcode) == 21 || (std::abs(pdgcode) >= 1 && std::abs(pdgcode) <= 5)) {
      double dR = jetutilities::deltaR(jet, mcpart);

      if (dR < jet.r() / 100.f) {
        if (std::abs(pdgcode) == 5) {
          return JetTaggingSpecies::beauty; // Beauty jet
        } else if (std::abs(pdgcode) == 4) {
          charmQuark = true;
        }
      }
    }
  }

  if (charmQuark) {
    return JetTaggingSpecies::charm; // Charm jet
  }

  return JetTaggingSpecies::lightflavour; // Light flavor jet
}

/**
 * return also the s-jet flavor: 1 for c-jet, 2 for b-jet, 7 for s-jet
 *                               6 for u,d or g jets.
 *
 * @param AnyJet the jet that we need to study its flavor
 * @param AllMCParticles a vector of all the mc particles stack
 */
template <typename AnyJet, typename AllMCParticles>
int16_t getSJetFlavor(AnyJet const& jet, AllMCParticles const& mcparticles)
{
  bool charmQuark = false;
  bool strangeQuark = false;

  for (auto const& mcpart : mcparticles) {
    int pdgcode = mcpart.pdgCode();
    if (std::abs(pdgcode) == 21 || (std::abs(pdgcode) >= 1 && std::abs(pdgcode) <= 5)) {
      double dR = jetutilities::deltaR(jet, mcpart);

      if (dR < jet.r() / 100.f) {
        if (std::abs(pdgcode) == 5) {
          return JetTaggingSpecies::beauty; // Beauty jet
        } else if (std::abs(pdgcode) == 4) {
          charmQuark = true;
        } else if (std::abs(pdgcode) == 3) {
          strangeQuark = true;
        }
      }
    }
  }

  if (charmQuark) {
    return JetTaggingSpecies::charm; // Charm jet
  } else if (strangeQuark) {
    return JetTaggingSpecies::strange; // Strange jet
  }

  return JetTaggingSpecies::udg; // Up, Down or Gluon jet
}

namespace detail
{
inline bool isBottomonium(int pdgCode)
{
  return (std::abs(pdgCode) / 10) % 1000 == 55;
}
} // namespace detail

/**
 * Classify by open beauty, then charm, within the jet cone.
 *
 * @param AnyJet the jet that we need to study its flavor
 * @param AllMCParticles a vector of all the mc particles stack
 */
template <typename AnyJet, typename AllMCParticles>
int16_t getJetFlavorHadron(AnyJet const& jet, AllMCParticles const& mcparticles)
{
  bool charmHadron = false;

  for (auto const& mcpart : mcparticles) {
    const int pdgCode = mcpart.pdgCode();
    const auto flavour = getHadronFlavour(pdgCode);
    if (flavour != JetTaggingSpecies::none && !detail::isBottomonium(pdgCode) && jetutilities::deltaR(jet, mcpart) < jet.r() / 100.f) {
      if (flavour == JetTaggingSpecies::beauty) {
        return JetTaggingSpecies::beauty;
      }
      charmHadron = true;
    }
  }

  if (charmHadron) {
    return JetTaggingSpecies::charm; // Charm jet
  }

  return JetTaggingSpecies::lightflavour; // Light flavor jet
}

namespace detail
{
template <typename AllMCParticles, typename Particle>
int64_t beautyQuarkOrigin(Particle const& particle, std::unordered_map<int64_t, int64_t>& origins)
{
  const auto id = particle.globalIndex();
  if (auto [it, inserted] = origins.try_emplace(id, id); !inserted) {
    return it->second;
  }

  int64_t origin = std::numeric_limits<int64_t>::max();
  if (particle.has_mothers()) {
    for (auto const& mother : particle.template mothers_as<AllMCParticles>()) {
      if (mother.pdgCode() == particle.pdgCode()) {
        origin = std::min(origin, beautyQuarkOrigin<AllMCParticles>(mother, origins));
      }
    }
  }
  if (origin == std::numeric_limits<int64_t>::max()) {
    origin = id;
  }
  origins.at(id) = origin;
  return origin;
}

template <typename AllMCParticles, typename Particle>
bool hasBottomoniumAncestor(Particle const& particle, std::unordered_map<int64_t, bool>& ancestry)
{
  const auto id = particle.globalIndex();
  if (auto [it, inserted] = ancestry.try_emplace(id, false); !inserted) {
    return it->second;
  }
  if (particle.has_mothers()) {
    for (auto const& mother : particle.template mothers_as<AllMCParticles>()) {
      const int pdgCode = mother.pdgCode();
      if ((isBottomonium(pdgCode) && isBHadron(pdgCode)) || hasBottomoniumAncestor<AllMCParticles>(mother, ancestry)) {
        ancestry.at(id) = true;
        return true;
      }
    }
  }
  return false;
}

// An open-beauty meson with positive PDG code contains anti-b, whereas a
// positive beauty baryon contains b. Use this to resolve opposite-sign mothers.
inline int openBeautyQuarkPdg(int pdgCode)
{
  const bool isBaryon = (std::abs(pdgCode) / 1000) % 10 != 0;
  return (pdgCode > 0) == isBaryon ? 5 : -5;
}

struct BeautyHadronOrigin {
  int64_t hadronId;
  int64_t quarkId;
  float hadronPt;

  [[nodiscard]] int64_t chainId() const { return quarkId >= 0 ? quarkId : hadronId; }
};

template <typename AllMCParticles, typename Particle>
BeautyHadronOrigin openBeautyHadronOrigin(Particle const& particle, std::unordered_map<int64_t, int64_t>& quarkOrigins, std::unordered_set<int64_t>* openBeautyAncestors = nullptr)
{
  std::unordered_set<int64_t> visited;
  std::unordered_set<int64_t> matchingQuarkOrigins;
  int64_t hadronOrigin = std::numeric_limits<int64_t>::max();
  float hadronPt = particle.pt();

  auto visit = [&](auto const& self, auto const& hadron, int quarkPdg) -> void {
    if (!visited.insert(hadron.globalIndex()).second) {
      return;
    }
    const bool hiddenAncestor = isBottomonium(hadron.pdgCode());
    if (!hiddenAncestor) {
      quarkPdg = openBeautyQuarkPdg(hadron.pdgCode());
    }
    bool hasOpenBeautyMother = false;
    if (hadron.has_mothers()) {
      for (auto const& mother : hadron.template mothers_as<AllMCParticles>()) {
        if (isBHadron(mother.pdgCode())) {
          if (!isBottomonium(mother.pdgCode())) {
            hasOpenBeautyMother = true;
            if (openBeautyAncestors) {
              openBeautyAncestors->insert(mother.globalIndex());
            }
          }
          self(self, mother, quarkPdg);
        } else if (quarkPdg != 0 && mother.pdgCode() == quarkPdg) {
          matchingQuarkOrigins.insert(beautyQuarkOrigin<AllMCParticles>(mother, quarkOrigins));
        }
      }
    }
    // With no unambiguous quark link, keep the earliest hadron in the chain.
    // In particular, two open-beauty daughters can share a bottomonium mother.
    if (!hasOpenBeautyMother && !hiddenAncestor && hadron.globalIndex() < hadronOrigin) {
      hadronOrigin = hadron.globalIndex();
      hadronPt = hadron.pt();
    }
  };

  visit(visit, particle, 0);
  if (hadronOrigin == std::numeric_limits<int64_t>::max()) {
    hadronOrigin = particle.globalIndex();
  }
  const int64_t quarkOrigin = matchingQuarkOrigins.size() == 1 ? *matchingQuarkOrigins.begin() : -1;
  return {.hadronId = hadronOrigin, .quarkId = quarkOrigin, .hadronPt = hadronPt};
}

struct DecayChainAncestry {
  int64_t openBeautyHadronId = -1;
  bool hasCharmHadron = false;
  bool hasCharmFromBeauty = false;
};

/// Find the nearest open-beauty hadron and distinguish charm downstream of beauty.
template <typename AllMCParticles, typename Particle>
DecayChainAncestry findDecayChainAncestry(AllMCParticles const& particles, Particle const& particle, std::unordered_set<int64_t>& lightAncestors)
{
  DecayChainAncestry ancestry;
  if (!particle.has_mothers() || lightAncestors.contains(particle.globalIndex())) {
    return ancestry;
  }
  std::vector<std::pair<int64_t, bool>> pending{{particle.globalIndex(), false}};
  // A common ancestor can be reached along paths both with and without charm.
  std::array<std::unordered_set<int64_t>, 2> visited;
  visited[false].insert(particle.globalIndex());
  visited[true].insert(particle.globalIndex());
  for (std::size_t index = 0; index < pending.size(); ++index) {
    const auto [id, charmDownstream] = pending[index];
    const auto ancestor = particles.rawIteratorAt(id - particles.offset());
    const auto pdgCode = ancestor.pdgCode();
    if (index > 0 && isBHadron(pdgCode) && !isBottomonium(pdgCode)) {
      if (ancestry.openBeautyHadronId < 0) {
        ancestry.openBeautyHadronId = id;
      }
      if (charmDownstream) {
        ancestry.hasCharmFromBeauty = true;
        break;
      }
      continue;
    }
    const bool pathHasCharm = charmDownstream || (index > 0 && isCHadron(pdgCode));
    ancestry.hasCharmHadron |= pathHasCharm;
    if (ancestor.has_mothers()) {
      for (auto const& mother : ancestor.template mothers_as<AllMCParticles>()) {
        if (!lightAncestors.contains(mother.globalIndex()) && visited[pathHasCharm].insert(mother.globalIndex()).second) {
          pending.emplace_back(mother.globalIndex(), pathHasCharm);
        }
      }
    }
  }
  // Only a completed walk with no heavy-flavour hadrons proves that these
  // branches can be skipped by the next constituent. Check the starting
  // particle separately because its own PDG is excluded from the walk.
  if (ancestry.openBeautyHadronId < 0 && !ancestry.hasCharmHadron && !isCHadron(particle.pdgCode()) && !isBHadron(particle.pdgCode())) {
    lightAncestors.insert(visited[false].begin(), visited[false].end());
  }
  return ancestry;
}
} // namespace detail

// Persisted as fLeadingBPairOrigin. Positive values identify a confirmed b bbar pair.
enum class BeautyPairOrigin : int8_t {
  NoPair = -2,
  Unknown = -1,
  Other = 0,
  Octet = 1,  // g
  Singlet = 2 // gamma, Z or H
};

inline constexpr std::array BeautyPairOriginLabels{"No pair", "Unknown", "Other", "g", "#gamma/Z/H"};

/// Require opposite beauty lines and the same single production parent after
/// following quark copies. A shared hard scatter or distant ancestor is insufficient.
template <typename AllMCParticles, typename Particle>
BeautyPairOrigin getBeautyPairOrigin(AllMCParticles const& particles, Particle const& first, Particle const& second)
{
  std::unordered_map<int64_t, int64_t> quarkOrigins;
  const auto firstId = detail::openBeautyHadronOrigin<AllMCParticles>(first, quarkOrigins).quarkId;
  const auto secondId = detail::openBeautyHadronOrigin<AllMCParticles>(second, quarkOrigins).quarkId;
  const auto offset = static_cast<int64_t>(particles.offset());
  auto inSlice = [&](int64_t id) { return id >= offset && id - offset < static_cast<int64_t>(particles.size()); };
  if (!inSlice(firstId) || !inSlice(secondId)) {
    return BeautyPairOrigin::Unknown;
  }
  const auto q1 = particles.rawIteratorAt(firstId - offset);
  const auto q2 = particles.rawIteratorAt(secondId - offset);
  if (q1.pdgCode() != -q2.pdgCode()) {
    return BeautyPairOrigin::Other;
  }
  const auto mothers1 = q1.mothersIds();
  const auto mothers2 = q2.mothersIds();
  if (mothers1.empty() || mothers2.empty()) {
    return BeautyPairOrigin::Unknown;
  }
  if (mothers1.size() != 1 || mothers2.size() != 1) {
    return BeautyPairOrigin::Other;
  }
  if (!inSlice(mothers1[0]) || !inSlice(mothers2[0])) {
    return BeautyPairOrigin::Unknown;
  }
  if (mothers1[0] != mothers2[0]) {
    return BeautyPairOrigin::Other;
  }
  switch (particles.rawIteratorAt(mothers1[0] - offset).pdgCode()) {
    case 21:
      return BeautyPairOrigin::Octet;
    case 22:
    case 23:
    case 25:
      return BeautyPairOrigin::Singlet;
    default:
      return BeautyPairOrigin::Other;
  }
}

// Zero-based index into the jet's pT-ordered hadron list. Detector-chain
// ranks and MCP hadron ranks can differ, even for perfectly matched jets.
template <typename AllMCParticles>
int32_t jetBeautyHadronIndex(auto const& ids, int32_t hadronId, AllMCParticles const& particles)
{
  if (hadronId < 0 || ids.empty()) {
    return -1;
  }
  auto it = std::find(ids.begin(), ids.end(), hadronId);
  if (it != ids.end()) {
    return static_cast<int32_t>(it - ids.begin());
  }
  // Different branches of one beauty line can have different representatives.
  std::unordered_map<int64_t, int64_t> origins;
  auto chain = [&](int32_t id) {
    return detail::openBeautyHadronOrigin<AllMCParticles>(particles.rawIteratorAt(id - particles.offset()), origins).chainId();
  };
  const auto key = chain(hadronId);
  it = std::find_if(ids.begin(), ids.end(), [&](int32_t id) { return chain(id) == key; });
  return it == ids.end() ? -1 : static_cast<int32_t>(it - ids.begin());
}

struct JetFlavourMultipleB {
  int16_t origin = JetTaggingSpecies::lightflavour;
  int nOpenB = 0;
  bool hasClosedB = false;
  bool hasOpenBFromClosedB = false;
  BeautyPairOrigin leadingBPairOrigin = BeautyPairOrigin::NoPair;
  std::vector<int32_t> beautyHadronIds;
};

/// Associate independent open-beauty chains by hadron distance or by their
/// daughters in the particle jet. Charm and bottomonium use the matching cone.
template <typename AnyJet, typename AllMCParticles>
JetFlavourMultipleB getJetFlavorHadronMultipleB(AnyJet const& jet, AllMCParticles const& mcparticles, float hadronMatchRadius = -1.f, bool nOpenBFromConstituents = false)
{
  JetFlavourMultipleB result;
  const float radius = hadronMatchRadius < 0.f ? jet.r() / 100.f : hadronMatchRadius;
  bool charmHadron = false;
  std::unordered_map<int64_t, int64_t> quarkOrigins;
  std::unordered_map<int64_t, bool> bottomoniumAncestry;
  std::unordered_map<int64_t, detail::BeautyHadronOrigin> openBeautyCandidates;
  std::unordered_set<int64_t> openBeautyAncestors;

  auto addHadron = [&](auto const& hadron) {
    if (openBeautyCandidates.contains(hadron.globalIndex())) {
      return;
    }
    const auto origin = detail::openBeautyHadronOrigin<AllMCParticles>(hadron, quarkOrigins, nOpenBFromConstituents ? nullptr : &openBeautyAncestors);
    openBeautyCandidates.emplace(hadron.globalIndex(), origin);
    result.hasOpenBFromClosedB = result.hasOpenBFromClosedB || detail::hasBottomoniumAncestor<AllMCParticles>(hadron, bottomoniumAncestry);
  };
  for (auto const& mcpart : mcparticles) {
    const int pdgCode = mcpart.pdgCode();
    const auto flavour = getHadronFlavour(pdgCode);
    if (flavour != JetTaggingSpecies::none && jetutilities::deltaR(jet, mcpart) < radius) {
      if (flavour == JetTaggingSpecies::charm) {
        charmHadron = true;
      } else if (detail::isBottomonium(pdgCode)) {
        result.hasClosedB = true;
      } else if (!nOpenBFromConstituents) {
        addHadron(mcpart);
      }
    }
  }

  if (nOpenBFromConstituents) {
    // Use the actual MCP constituents, including surviving EWCS particles.
    // A parent outside the matching cone can contribute daughters to this jet.
    std::unordered_set<int64_t> lightAncestors;
    for (auto const& particle : jet.template tracks_as<AllMCParticles>()) {
      const auto ancestry = detail::findDecayChainAncestry(mcparticles, particle, lightAncestors);
      if (ancestry.openBeautyHadronId >= 0) {
        addHadron(mcparticles.rawIteratorAt(ancestry.openBeautyHadronId - mcparticles.offset()));
      }
    }
  }

  // Keep the earliest open-beauty hadron for each represented chain.
  // If multiple branches share a chain ID, prefer the ancestor with the highest pT.
  std::unordered_map<int64_t, std::pair<float, int64_t>> chainOrigins;
  for (auto const& [id, origin] : openBeautyCandidates) {
    if (openBeautyAncestors.contains(id)) {
      continue;
    }
    const float pt = origin.hadronPt;
    const float rankPt = std::isfinite(pt) ? pt : -std::numeric_limits<float>::infinity();
    auto [chain, inserted] = chainOrigins.try_emplace(origin.chainId(), rankPt, origin.hadronId);
    auto& [bestPt, bestId] = chain->second;
    if (!inserted && (rankPt > bestPt || (rankPt == bestPt && origin.hadronId < bestId))) {
      chain->second = {rankPt, origin.hadronId};
    }
  }
  result.beautyHadronIds.reserve(chainOrigins.size());
  for (auto const& [chainId, representative] : chainOrigins) {
    result.beautyHadronIds.push_back(representative.second);
  }
  // All consumers use this order, including jets with more than two hadrons.
  auto hadron = [&](int32_t id) { return mcparticles.rawIteratorAt(id - mcparticles.offset()); };
  std::sort(result.beautyHadronIds.begin(), result.beautyHadronIds.end(), [&](int32_t a, int32_t b) {
    const float ptA = hadron(a).pt();
    const float ptB = hadron(b).pt();
    return ptA != ptB ? ptA > ptB : a < b;
  });
  if (result.beautyHadronIds.size() >= 2) {
    result.leadingBPairOrigin = getBeautyPairOrigin(mcparticles, hadron(result.beautyHadronIds[0]), hadron(result.beautyHadronIds[1]));
  }
  result.nOpenB = static_cast<int>(result.beautyHadronIds.size());
  if (result.nOpenB > 0) {
    result.origin = JetTaggingSpecies::beauty;
  } else if (charmHadron) {
    result.origin = JetTaggingSpecies::charm;
  }
  return result;
}

/**
 * return acceptance of track about DCA xy and z due to cut for QualityTracks
 */
template <typename T>
bool trackAcceptanceWithDca(T const& track, float trackDcaXYMax, float trackDcaZMax)
{
  if (std::abs(track.dcaXY()) > trackDcaXYMax)
    return false;
  if (std::abs(track.dcaZ()) > trackDcaZMax)
    return false;
  return true;
}

template <typename Tracks, typename Jet>
bool jetAcceptanceWithAreaAndLeadingConstituentPt(Jet const& jet, float minAreaFraction, float minLeadingPt, float maxLeadingPt)
{
  constexpr float disabledMin = -98.f;
  constexpr float disabledMax = 9999.f;
  if (minAreaFraction > disabledMin && jet.area() < minAreaFraction * o2::constants::math::PI * (jet.r() / 100.0) * (jet.r() / 100.0)) {
    return false;
  }
  const bool checkMin = minLeadingPt > disabledMin;
  const bool checkMax = maxLeadingPt < disabledMax;
  if (!checkMin && !checkMax) {
    return true;
  }
  bool passesMin = !checkMin;
  for (auto const& track : jet.template tracks_as<Tracks>()) {
    if (checkMax && track.pt() > maxLeadingPt) {
      return false;
    }
    passesMin |= track.pt() >= minLeadingPt;
  }
  return passesMin;
}

/**
 * retrun acceptance of prong due to cut for high quality secondary vertex
 */
template <typename T>
bool prongAcceptance(T const& prong, float prongChi2PCAMin, float prongChi2PCAMax, float prongsigmaLxyMax, float prongIPxyMin, float prongIPxyMax, bool doXYZ)
{
  if (prong.chi2PCA() < prongChi2PCAMin)
    return false;
  if (prong.chi2PCA() > prongChi2PCAMax)
    return false;
  if (std::abs(prong.impactParameterXY()) < prongIPxyMin)
    return false;
  if (std::abs(prong.impactParameterXY()) > prongIPxyMax)
    return false;

  if (!doXYZ) {
    if (prong.errorDecayLengthXY() > prongsigmaLxyMax)
      return false;
  } else {
    if (prong.errorDecayLength() > prongsigmaLxyMax)
      return false;
  }
  return true;
}

/**
 * retrun acceptance of secondary vertex due to cut for high quality secondary vertex
 */
template <typename T>
bool svAcceptance(T const& sv, float svDispersionMax)
{
  if (sv.dispersion() > svDispersionMax)
    return false;
  return true;
}

/**
 * return geometric sign which is calculated scalar product between jet axis with DCA (track propagated to PV )
 * positive and negative value are expected from primary vertex
 * positive value is expected from secondary vertex
 *
 * @param jet
 * @param track which is needed o2::aod::JTrackExtras
 */
template <typename T, typename U>
int getGeoSign(T const& jet, U const& track)
{
  auto sign = TMath::Sign(1, track.dcaX() * jet.px() + track.dcaY() * jet.py() + track.dcaZ() * jet.pz());
  if (sign < -1 || sign > 1)
    LOGF(info, Form("Sign is %d", sign));
  return sign;
}

/**
 * Orders the tracks associated with a jet based on signed impact parameter significance and stores them
 * in a vector in descending order.
 */
template <typename T, typename U, typename Vec = std::vector<float>>
void orderForIPJetTracks(T const& jet, U const& /*tracks*/, float trackDcaXYMax, float trackDcaZMax, Vec& vecSignImpSig, bool useIPxyz)
{
  for (auto const& track : jet.template tracks_as<U>()) {
    if (!trackAcceptanceWithDca(track, trackDcaXYMax, trackDcaZMax))
      continue;
    auto geoSign = getGeoSign(jet, track);
    float varSignImpSig = NAN;
    if (!useIPxyz) {
      varSignImpSig = geoSign * std::abs(track.dcaXY()) / track.sigmadcaXY();
    } else {
      varSignImpSig = geoSign * std::abs(track.dcaXYZ()) / track.sigmadcaXYZ();
    }
    vecSignImpSig.push_back(varSignImpSig);
  }
  std::sort(vecSignImpSig.begin(), vecSignImpSig.end(), std::greater<float>());
}

/**
 * Checks if a jet is greater than the given tagging working point based on the signed impact parameter significances
 * return (true, true, true) if the jet is tagged by the 1st, 2nd and 3rd largest IPs
 */
template <typename T, typename U>
std::tuple<bool, bool, bool> isGreaterThanTaggingPoint(T const& jet, U const& tracks, float trackDcaXYMax, float trackDcaZMax, float taggingPoint = 1.0, bool useIPxyz = false)
{
  bool taggedIPsN1 = false;
  bool taggedIPsN2 = false;
  bool taggedIPsN3 = false;
  std::vector<float> vecSignImpSig;
  orderForIPJetTracks(jet, tracks, trackDcaXYMax, trackDcaZMax, vecSignImpSig, useIPxyz);
  if (vecSignImpSig.size() > 0) {
    if (vecSignImpSig[0] > taggingPoint) { // tagger point set
      taggedIPsN1 = true;
    }
  }
  if (vecSignImpSig.size() > 1) {
    if (vecSignImpSig[1] > taggingPoint) { // tagger point set
      taggedIPsN2 = true;
    }
  }
  if (vecSignImpSig.size() > 2) {
    if (vecSignImpSig[2] > taggingPoint) { // tagger point set
      taggedIPsN3 = true;
    }
  }
  return std::make_tuple(taggedIPsN1, taggedIPsN2, taggedIPsN3);
}

/**
 * Creates and sets the parameters of a resolution function (TF1) for constituents of jet based on signed impact parameter significnace in plane XY
 * This function is typically used to set up a resolution function for jet tagging purposes.
 *
 * @param vecParams A vector containing the parameters for the resolution function.
 * @return A unique pointer to the TF1 resolution function with the parameters set.
 */
template <typename T>
std::unique_ptr<TF1> setResolutionFunction(T const& vecParams)
{
  std::unique_ptr<TF1> fResoFunc(new TF1("fResoFunc", "gaus(0)+expo(3)+expo(5)+expo(7)", -40, 0));
  for (typename T::size_type i = 0; i < vecParams.size(); i++) {
    fResoFunc->SetParameter(i, vecParams[i]);
  }

  return fResoFunc;
}

/**
 * Calculates the probability of a given track being associated with a jet, based on the geometric
 * sign and the resolution function of the jet's impact parameter significance. This probability
 * helps in distinguishing between tracks likely originating from the primary vertex and those from
 * secondary vertices, aiding in jet flavor tagging.
 *
 * @param fResoFuncjet The resolution function for the jet, used to model the distribution of impact
 *                     parameter significances for tracks associated with the jet.
 * @param track The track for which the probability is being calculated.
 * @param minSignImpXYSig The minimum significance of the impact parameter in the XY plane, used as
 *                        the lower limit for integration of the resolution function. Defaults to -40.
 * @return The calculated probability of the track being associated with the jet, based on its
 *         impact parameter significance.
 */
template <typename T, typename U>
float getTrackProbability(T const& fResoFuncjet, U const& track, float minSignImpXYSig = -40)
{
  float probTrack = 0;
  auto varSignImpXYSig = std::abs(track.dcaXY()) / track.sigmadcaXY();
  if (-varSignImpXYSig < minSignImpXYSig)
    varSignImpXYSig = -minSignImpXYSig - 0.01; // To avoid overflow for integral
  probTrack = fResoFuncjet->Integral(minSignImpXYSig, -varSignImpXYSig) / fResoFuncjet->Integral(minSignImpXYSig, 0);

  return probTrack;
}

/**
 * Computes the jet probability (JP) for a given jet, considering only tracks with a positive geometric
 * sign. JP is calculated using the product of individual track probabilities and the sum of logarithmic
 * terms derived from these probabilities, providing a measure for the likelihood of the jet being
 * associated with a particular flavor based on its constituent tracks' impact parameters.
 *
 * @param fResoFuncjet: The resolution function for the jet, applied to each track within the jet to
 *                     assess its probability based on the impact parameter significance.
 * @param collision: The collision event data, necessary for geometric sign calculations.
 * @param jet: The jet for which the probability is being calculated.
 * @param tracks: Tracks in jets
 * @param cnt: ordering number of impact parameter cnt=0: untagged, cnt=1: first, cnt=2: seconde, cnt=3: third.
 * @param tagPoint: tagging working point which is selected by condiered efficiency and puriy
 * @param minSignImpXYSig: To avoid over fitting
 * @return The jet probability (JP), indicating the likelihood of the jet's association with a
 *         specific flavor. Returns -1 if the jet contains fewer than two tracks with a positive
 *         geometric sign.
 */
template <typename T, typename U, typename V>
float getJetProbability(T const& fResoFuncjet, U const& jet, V const& /*tracks*/, float trackDcaXYMax, float trackDcaZMax, float minSignImpXYSig = -10)
{
  std::vector<float> jetTracksPt;
  float trackjetProb = 1.;

  for (auto const& track : jet.template tracks_as<V>()) {
    if (!trackAcceptanceWithDca(track, trackDcaXYMax, trackDcaZMax))
      continue;

    float probTrack = getTrackProbability(fResoFuncjet, track, minSignImpXYSig);

    auto geoSign = getGeoSign(jet, track);
    if (geoSign > 0) { // only take positive sign track for JP calculation
      trackjetProb *= probTrack;
      jetTracksPt.push_back(track.pt());
    }
  }

  float jetProb = -1.;
  if (jetTracksPt.size() < 2)
    return -1;

  float sumjetProb = 0.;
  for (std::vector<float>::size_type i = 0; i < jetTracksPt.size(); i++) {
    sumjetProb += (std::pow(-1 * std::log(trackjetProb), static_cast<int>(i)) / TMath::Factorial(i));
  }

  jetProb = trackjetProb * sumjetProb;
  return jetProb;
}

// overloading for the case of using resolution function for each pt range
template <typename T, typename U, typename V>
float getJetProbability(std::vector<std::unique_ptr<T>> const& fResoFuncjets, U const& jet, V const& /*tracks*/, float trackDcaXYMax, float trackDcaZMax, float minSignImpXYSig = -10)
{
  std::vector<float> jetTracksPt;
  float trackjetProb = 1.;

  for (auto const& track : jet.template tracks_as<V>()) {
    if (!trackAcceptanceWithDca(track, trackDcaXYMax, trackDcaZMax))
      continue;

    float probTrack = -1;
    // choose the proper resolution function for the track based on its pt.
    if (track.pt() >= 0.0 && track.pt() < 0.5) {
      probTrack = getTrackProbability(fResoFuncjets.at(0), track, minSignImpXYSig);
    } else if (track.pt() >= 0.5 && track.pt() < 1.0) {
      probTrack = getTrackProbability(fResoFuncjets.at(1), track, minSignImpXYSig);
    } else if (track.pt() >= 1.0 && track.pt() < 2.0) {
      probTrack = getTrackProbability(fResoFuncjets.at(2), track, minSignImpXYSig);
    } else if (track.pt() >= 2.0 && track.pt() < 4.0) {
      probTrack = getTrackProbability(fResoFuncjets.at(3), track, minSignImpXYSig);
    } else if (track.pt() >= 4.0 && track.pt() < 6.0) {
      probTrack = getTrackProbability(fResoFuncjets.at(4), track, minSignImpXYSig);
    } else if (track.pt() >= 6.0 && track.pt() < 9.0) {
      probTrack = getTrackProbability(fResoFuncjets.at(5), track, minSignImpXYSig);
    } else if (track.pt() >= 9.0) {
      probTrack = getTrackProbability(fResoFuncjets.at(6), track, minSignImpXYSig);
    }

    auto geoSign = getGeoSign(jet, track);
    if (geoSign > 0) { // only take positive sign track for JP calculation
      trackjetProb *= probTrack;
      jetTracksPt.push_back(track.pt());
    }
  }

  float jetProb = -1.;
  if (jetTracksPt.size() < 2)
    return -1;

  float sumjetProb = 0.;
  for (std::vector<float>::size_type i = 0; i < jetTracksPt.size(); i++) {
    sumjetProb += (std::pow(-1 * std::log(trackjetProb), static_cast<int>(i)) / TMath::Factorial(i));
  }

  jetProb = trackjetProb * sumjetProb;
  return jetProb;
}

// For secaondy vertex method utilites
template <typename ProngType, typename JetType>
typename ProngType::iterator jetFromProngMaxDecayLength(const JetType& jet, float const& prongChi2PCAMin, float prongChi2PCAMax, float prongsigmaLxyMax, float prongIPxyMin, float prongIPxyMax, bool doXYZ = false, bool* checkSv = nullptr)
{
  if (checkSv)
    *checkSv = false;
  float maxSxy = -1.0f;
  typename ProngType::iterator bjetCand;
  for (const auto& prong : jet.template secondaryVertices_as<ProngType>()) {
    if (!prongAcceptance(prong, prongChi2PCAMin, prongChi2PCAMax, prongsigmaLxyMax, prongIPxyMin, prongIPxyMax, doXYZ))
      continue;
    *checkSv = true;
    float sxy = -1.0f;
    if (!doXYZ) {
      sxy = prong.decayLengthXY() / prong.errorDecayLengthXY();
    } else {
      sxy = prong.decayLength() / prong.errorDecayLength();
    }
    if (maxSxy < sxy) {
      maxSxy = sxy;
      bjetCand = prong;
    }
  }
  return bjetCand;
}

template <typename T, typename U>
bool isTaggedJetSV(T const jet, U const& /*prongs*/, float prongChi2PCAMin, float prongChi2PCAMax, float prongsigmaLxyMax, float prongIPxyMin, float prongIPxyMax, float svDispersionMax, bool doXYZ = false, float tagPointForSV = 15.)
{
  bool checkSv = false;
  auto bjetCand = jetFromProngMaxDecayLength<U>(jet, prongChi2PCAMin, prongChi2PCAMax, prongsigmaLxyMax, prongIPxyMin, prongIPxyMax, doXYZ, &checkSv);
  if (!(checkSv && svAcceptance(bjetCand, svDispersionMax)))
    return false;
  if (!doXYZ) {
    auto maxSxy = bjetCand.decayLengthXY() / bjetCand.errorDecayLengthXY();
    if (maxSxy < tagPointForSV)
      return false;
  } else {
    auto maxSxyz = bjetCand.decayLength() / bjetCand.errorDecayLength();
    if (maxSxyz < tagPointForSV)
      return false;
  }
  return true;
}

template <typename T, typename U, typename V = float>
uint16_t setTaggingIPBit(T const& jet, U const& tracks, V trackDcaXYMax, V trackDcaZMax, V tagPointForIP)
{
  uint16_t bit = 0;
  auto [taggedIPsN1, taggedIPsN2, taggedIPsN3] = isGreaterThanTaggingPoint(jet, tracks, trackDcaXYMax, trackDcaZMax, tagPointForIP, false);
  if (taggedIPsN1) {
    SETBIT(bit, BJetTaggingMethod::IPsN1);
  }
  if (taggedIPsN2) {
    SETBIT(bit, BJetTaggingMethod::IPsN2);
  }
  if (taggedIPsN3) {
    SETBIT(bit, BJetTaggingMethod::IPsN3);
  }

  auto [taggedIPs3DN1, taggedIPs3DN2, taggedIPs3DN3] = isGreaterThanTaggingPoint(jet, tracks, trackDcaXYMax, trackDcaZMax, tagPointForIP, true);
  if (taggedIPs3DN1) {
    SETBIT(bit, BJetTaggingMethod::IPs3DN1);
  }
  if (taggedIPs3DN2) {
    SETBIT(bit, BJetTaggingMethod::IPs3DN2);
  }
  if (taggedIPs3DN3) {
    SETBIT(bit, BJetTaggingMethod::IPs3DN3);
  }
  return bit;
}

template <typename T, typename U, typename V = float>
uint16_t setTaggingSVBit(T const& jet, U const& prongs, V prongChi2PCAMin, V prongChi2PCAMax, V prongsigmaLxyMax, float prongIPxyMin, float prongIPxyMax, V svDispersionMax, V tagPointForSV)
{
  uint16_t bit = 0;
  if (isTaggedJetSV(jet, prongs, prongChi2PCAMin, prongChi2PCAMax, prongsigmaLxyMax, prongIPxyMin, prongIPxyMax, svDispersionMax, false, tagPointForSV)) {
    SETBIT(bit, BJetTaggingMethod::SV);
  }
  if (isTaggedJetSV(jet, prongs, prongChi2PCAMin, prongChi2PCAMax, prongsigmaLxyMax, prongIPxyMin, prongIPxyMax, svDispersionMax, true, tagPointForSV)) {
    SETBIT(bit, BJetTaggingMethod::SV3D);
  }
  return bit;
}

namespace detail
{
template <typename Particle>
DecayChainTrackOrigin getDecayChainTrackOrigin(Particle const& particle, DecayChainAncestry const& ancestry, std::array<float, 3> const& primaryVertex, double vertexResolutionSquared)
{
  if (ancestry.hasCharmFromBeauty) {
    return DecayChainTrackOrigin::NonPromptCharm;
  }
  if (ancestry.openBeautyHadronId >= 0) {
    return DecayChainTrackOrigin::Beauty;
  }
  if (ancestry.hasCharmHadron) {
    return DecayChainTrackOrigin::PromptCharm;
  }
  const double distanceSquared = RecoDecay::sumOfSquares(particle.vx() - primaryVertex[0], particle.vy() - primaryVertex[1], particle.vz() - primaryVertex[2]);
  return distanceSquared <= vertexResolutionSquared ? DecayChainTrackOrigin::LightPrimary : DecayChainTrackOrigin::LightSecondary;
}
} // namespace detail

/// Label same-collision constituents, including transport secondaries, and rank their open-beauty chains.
template <typename AnyCollision, typename Tracks, typename AnyParticles>
int labelOpenBeautyDecayChains(AnyCollision const& collision, Tracks const& tracks, AnyParticles const& particles, std::vector<int>& trackOrigins, std::vector<int>& chainIndices, float vertexResolution, float trackPtMin, std::vector<int32_t>* rankedHadronIds = nullptr)
{
  const std::array<float, 3> primaryVertex{collision.posX(), collision.posY(), collision.posZ()};
  const double vertexResolutionSquared = vertexResolution < 0.f ? -1. : RecoDecay::sq(vertexResolution);
  const auto nTracks = static_cast<std::size_t>(tracks.size());
  chainIndices.assign(nTracks, 0);
  trackOrigins.assign(nTracks, static_cast<int>(DecayChainTrackOrigin::Background));
  std::unordered_map<int64_t, int64_t> quarkOrigins;
  std::unordered_map<int64_t, int64_t> hadronChainIds;
  std::unordered_map<int64_t, std::pair<float, int64_t>> representatives;
  std::vector<int64_t> trackChainIds(nTracks, -1);
  std::unordered_set<int64_t> lightAncestors;
  for (std::size_t trackIndex = 0; trackIndex < nTracks; ++trackIndex) {
    auto const& track = tracks[trackIndex];
    if (!track.has_mcParticle() || track.pt() < trackPtMin) {
      continue;
    }
    auto const& particle = track.template mcParticle_as<AnyParticles>();
    if (particle.mcCollisionId() != collision.globalIndex()) {
      continue;
    }
    const auto ancestry = detail::findDecayChainAncestry(particles, particle, lightAncestors);
    trackOrigins[trackIndex] = static_cast<int>(detail::getDecayChainTrackOrigin(particle, ancestry, primaryVertex, vertexResolutionSquared));
    const auto hadronId = ancestry.openBeautyHadronId;
    if (hadronId < 0) {
      continue;
    }
    auto [hadronChain, inserted] = hadronChainIds.try_emplace(hadronId, -1);
    if (inserted) {
      const auto hadron = particles.rawIteratorAt(hadronId - particles.offset());
      const auto origin = detail::openBeautyHadronOrigin<AnyParticles>(hadron, quarkOrigins);
      hadronChain->second = origin.chainId();
      // A shared quark origin can identify multiple hadron branches. Rank the
      // chain by the highest truth pT among their earliest open-beauty hadrons.
      const float pt = origin.hadronPt;
      const float rankPt = std::isfinite(pt) ? pt : -std::numeric_limits<float>::infinity();
      auto [chain, insertedChain] = representatives.try_emplace(origin.chainId(), rankPt, origin.hadronId);
      auto& [bestPt, bestId] = chain->second;
      if (!insertedChain && (rankPt > bestPt || (rankPt == bestPt && origin.hadronId < bestId))) {
        chain->second = {rankPt, origin.hadronId};
      }
    }
    trackChainIds[trackIndex] = hadronChain->second;
  }

  std::vector<std::pair<int64_t, float>> rankedChains;
  rankedChains.reserve(representatives.size());
  for (auto const& [key, representative] : representatives) {
    rankedChains.emplace_back(key, representative.first);
  }
  if (rankedHadronIds) {
    rankedHadronIds->clear();
    rankedHadronIds->reserve(rankedChains.size());
  }
  std::sort(rankedChains.begin(), rankedChains.end(), [](auto const& a, auto const& b) {
    return a.second != b.second ? a.second > b.second : a.first < b.first;
  });
  std::unordered_map<int64_t, int> chainRanks;
  for (std::size_t rank = 0; rank < rankedChains.size(); ++rank) {
    chainRanks.emplace(rankedChains[rank].first, static_cast<int>(rank) + 1);
    if (rankedHadronIds) {
      rankedHadronIds->push_back(representatives.at(rankedChains[rank].first).second);
    }
  }
  for (std::size_t trackIndex = 0; trackIndex < nTracks; ++trackIndex) {
    if (trackChainIds[trackIndex] >= 0) {
      chainIndices[trackIndex] = chainRanks.at(trackChainIds[trackIndex]);
    }
  }

  return static_cast<int>(rankedChains.size());
}

/**
 * Clusters jet constituent tracks and labels their origins for GNN b-jet tagging.
 * @param trkLabels Spatial-mode labels trkVtxIndex and trkOrigin (0: background, 1: charm, 2: beauty, 3: primary, 4: other secondary).
 * @param vtxResParam Vertex resolution parameter which determines the cluster size. (cm)
 * @param trackPtMin Minimum value of track pT.
 * @param useBeautyDecayChains Use DecayChainTrackOrigin and rank open-beauty chains by descending hadron truth pT starting at 1. Use 0 outside a chain.
 * Also fill edgeLabels in row-major order for the upper triangle (i <= j) of constituent track pairs.
 * Equal positive chain indices give label 1, including on the diagonal. Other pairs give label 0.
 * @return The number of spatial vertices or beauty decay chains, depending on the mode.
 */
template <typename AnyCollision, typename AnalysisJet, typename AnyTracks, typename AnyParticles>
int vertexClustering(AnyCollision const& collision, AnalysisJet const& jet, AnyTracks const&, AnyParticles const& particles, std::unordered_map<std::string, std::vector<int>>& trkLabels, bool searchUpToQuark, float vtxResParam = 0.01 /* 0.01cm = 100um */, float trackPtMin = 0.5, bool useBeautyDecayChains = false)
{
  const auto& tracks = jet.template tracks_as<AnyTracks>();
  if (useBeautyDecayChains) {
    auto& chainIndices = trkLabels["trkVtxIndex"];
    const int nChains = labelOpenBeautyDecayChains(collision, tracks, particles, trkLabels["trkOrigin"], chainIndices, vtxResParam, trackPtMin);
    auto& edgeLabels = trkLabels["edgeLabels"];
    edgeLabels.clear();
    const auto nTracks = chainIndices.size();
    edgeLabels.reserve(nTracks * (nTracks + 1) / 2);
    for (std::size_t i = 0; i < nTracks; ++i) {
      for (std::size_t j = i; j < nTracks; ++j) {
        edgeLabels.push_back(chainIndices[i] > 0 && chainIndices[i] == chainIndices[j]);
      }
    }
    return nChains;
  }
  const int nTrks = tracks.size();

  // trkVtxIndex

  std::vector<int> tempTrkVtxIndex;

  int i = 0;
  for (const auto& constituent : tracks) {
    if (!constituent.has_mcParticle() || !constituent.template mcParticle_as<AnyParticles>().isPhysicalPrimary() || constituent.pt() < trackPtMin)
      tempTrkVtxIndex.push_back(-1);
    else
      tempTrkVtxIndex.push_back(i++);
  }
  tempTrkVtxIndex.push_back(i); // temporary index for PV
  if (nTrks < 1) {              // the process should be done for nTrks == 1 as well
    trkLabels["trkVtxIndex"] = tempTrkVtxIndex;
    return nTrks;
  }

  int nPos = nTrks + 1;
  std::vector<float> dists(nPos * (nPos - 1) / 2);
  auto trkPairIdx = [nPos](int ti, int tj) {
    if (ti == tj || ti >= nPos || tj >= nPos || ti < 0 || tj < 0) {
      LOGF(info, "Track pair index out of range");
      return -1;
    } else {
      return (ti < tj) ? (ti * nPos - (ti * (ti + 1)) / 2 + tj - ti - 1) : (tj * nPos - (tj * (tj + 1)) / 2 + ti - tj - 1);
    }
  }; // index nTrks is for PV

  for (int ti = 0; ti < nPos - 1; ti++)
    for (int tj = ti + 1; tj < nPos; tj++) {
      std::array<float, 3> posi{}, posj{};

      if (tj < nTrks) {
        if (tracks[tj].has_mcParticle()) {
          const auto& pj = tracks[tj].template mcParticle_as<AnyParticles>();
          posj = std::array<float, 3>{pj.vx(), pj.vy(), pj.vz()};
        } else {
          dists[trkPairIdx(ti, tj)] = std::numeric_limits<float>::max();
          continue;
        }
      } else {
        posj = std::array<float, 3>{collision.posX(), collision.posY(), collision.posZ()};
      }

      if (tracks[ti].has_mcParticle()) {
        const auto& pi = tracks[ti].template mcParticle_as<AnyParticles>();
        posi = std::array<float, 3>{pi.vx(), pi.vy(), pi.vz()};
      } else {
        dists[trkPairIdx(ti, tj)] = std::numeric_limits<float>::max();
        continue;
      }

      dists[trkPairIdx(ti, tj)] = RecoDecay::distance(posi, posj);
    }

  int clusteri = -1, clusterj = -1;
  float minMinDist = -1.f; // If there is an not-merge-able minDist pair, check the 2nd-minDist pair.
  while (true) {

    float minDist = -1.f; // Get minDist pair
    for (int ti = 0; ti < nPos - 1; ti++)
      for (int tj = ti + 1; tj < nPos; tj++)
        if (tempTrkVtxIndex[ti] != tempTrkVtxIndex[tj] && tempTrkVtxIndex[ti] >= 0 && tempTrkVtxIndex[tj] >= 0) {
          float dist = dists[trkPairIdx(ti, tj)];
          if ((dist < minDist || minDist < 0.f) && dist > minMinDist) {
            minDist = dist;
            clusteri = ti;
            clusterj = tj;
          }
        }
    if (clusteri < 0 || clusterj < 0)
      break;

    bool mrg = true; // Merge-ability check
    for (int ti = 0; ti < nPos && mrg; ti++)
      if (tempTrkVtxIndex[ti] == tempTrkVtxIndex[clusteri] && tempTrkVtxIndex[ti] >= 0) {
        for (int tj = 0; tj < nPos && mrg; tj++)
          if (tj != ti && tempTrkVtxIndex[tj] == tempTrkVtxIndex[clusterj] && tempTrkVtxIndex[tj] >= 0) {
            if (dists[trkPairIdx(ti, tj)] > vtxResParam) { // If there is more distant pair compared to vtx_res between two clusters, they cannot be merged.
              mrg = false;
              minMinDist = minDist;
            }
          }
      }
    if (minDist > vtxResParam || minDist < 0.f)
      break;

    if (mrg) { // Merge two clusters
      int oldIndex = tempTrkVtxIndex[clusterj];
      for (int t = 0; t < nPos; t++)
        if (tempTrkVtxIndex[t] == oldIndex)
          tempTrkVtxIndex[t] = tempTrkVtxIndex[clusteri];
    }
  }

  int nVertices = 0;

  // Sort the indices from PV (as 0) to the most distant SV (as 1~).
  int idxPV = tempTrkVtxIndex[nTrks];
  for (int t = 0; t < nTrks; t++)
    if (tempTrkVtxIndex[t] == idxPV) {
      tempTrkVtxIndex[t] = -2;
      nVertices = 1; // There is a track originating from PV
    }

  std::unordered_map<int, float> avgDistances;
  std::unordered_map<int, int> count;
  for (int t = 0; t < nTrks; t++) {
    if (tempTrkVtxIndex[t] >= 0) {
      avgDistances[tempTrkVtxIndex[t]] += dists[trkPairIdx(t, nTrks)];
      count[tempTrkVtxIndex[t]]++;
    }
  }

  trkLabels["trkVtxIndex"] = std::vector<int>(nTrks, -1);
  if (count.size() != 0) {                        // If there is any SV cluster not only PV cluster
    for (auto& [idx, avgDistance] : avgDistances) // o2-linter: disable=const-ref-in-for-loop
      avgDistance /= count[idx];

    nVertices += avgDistances.size();

    std::vector<std::pair<int, float>> sortedIndices(avgDistances.begin(), avgDistances.end());
    std::sort(sortedIndices.begin(), sortedIndices.end(), [](const auto& a, const auto& b) { return a.second < b.second; });
    int rank = 1;
    for (auto const& [idx, avgDistance] : sortedIndices) {
      bool found = false;
      for (int t = 0; t < nTrks; t++)
        if (tempTrkVtxIndex[t] == idx) {
          trkLabels["trkVtxIndex"][t] = rank;
          found = true;
        }
      rank += found;
    }
  }

  for (int t = 0; t < nTrks; t++)
    if (tempTrkVtxIndex[t] == -2)
      trkLabels["trkVtxIndex"][t] = 0;

  // trkOrigin

  int trkIdx = 0;
  for (auto const& constituent : jet.template tracks_as<AnyTracks>()) {
    if (!constituent.has_mcParticle() || !constituent.template mcParticle_as<AnyParticles>().isPhysicalPrimary() || constituent.pt() < trackPtMin) {
      trkLabels["trkOrigin"].push_back(0); // fake track, non-physical primary track
    } else {
      const auto& particle = constituent.template mcParticle_as<AnyParticles>();
      if (particle.mcCollisionId() != collision.globalIndex()) {
        trkLabels["trkOrigin"].push_back(0); // mismatched coll track
      } else {
        int orig = RecoDecay::getParticleOrigin(particles, particle, searchUpToQuark);
        trkLabels["trkOrigin"].push_back((orig != RecoDecay::OriginType::None) ? orig : (trkLabels["trkVtxIndex"][trkIdx] == 0) ? 3
                                                                                                                                : 4); // 1: charm, 2: beauty, 3: primary, 4: other secondary
      }
    }

    trkIdx++;
  }

  return nVertices;
}

/// Each logit corresponds to the edge at the same position in sources and targets.
/// A positive edge in either direction joins its endpoints. A positive self-loop
/// also allows an isolated track to form its own vertex.
inline std::vector<uint16_t> connectedComponents(std::size_t nTracks, std::span<const int64_t> sources, std::span<const int64_t> targets, std::span<const float> logits, float threshold)
{
  std::vector<std::size_t> parents(nTracks);
  std::iota(parents.begin(), parents.end(), std::size_t{0});
  auto findRoot = [&parents](std::size_t node) {
    while (node != parents[node]) {
      parents[node] = parents[parents[node]];
      node = parents[node];
    }
    return node;
  };

  std::vector<bool> assigned(nTracks, false);
  for (std::size_t edge = 0; edge < logits.size(); ++edge) {
    if (!std::isfinite(logits[edge]) || logits[edge] <= threshold) {
      continue;
    }
    const auto source = static_cast<std::size_t>(sources[edge]);
    const auto target = static_cast<std::size_t>(targets[edge]);
    assigned[source] = true;
    assigned[target] = true;
    parents[findRoot(target)] = findRoot(source);
  }

  std::vector<uint16_t> vertexIndices(nTracks, 0);
  std::vector<uint16_t> rootIndices(nTracks, 0);
  uint16_t nVertices = 0;
  for (std::size_t track = 0; track < nTracks; ++track) {
    if (assigned[track]) {
      auto& index = rootIndices[findRoot(track)];
      if (index == 0) {
        index = ++nVertices;
      }
      vertexIndices[track] = index;
    }
  }
  return vertexIndices;
}

// Looping over the SV info and putting them in the input vector
template <typename AnalysisJet, typename AnyTracks, typename SecondaryVertices>
void analyzeJetSVInfo4ML(AnalysisJet const& myJet, AnyTracks const& /*allTracks*/, SecondaryVertices const& /*allSVs*/, std::vector<BJetSVParams>& svsParams, float svPtMin = 1.0, int svReductionFactor = 3)
{
  using SVType = typename SecondaryVertices::iterator;

  // Min-heap to store the top 30 SVs by decayLengthXY/errorDecayLengthXY
  auto compare = [](SVType& sv1, SVType& sv2) {
    return (sv1.decayLengthXY() / sv1.errorDecayLengthXY()) > (sv2.decayLengthXY() / sv2.errorDecayLengthXY());
  };

  auto svs = myJet.template secondaryVertices_as<SecondaryVertices>();

  // Sort the SVs based on their decay length significance in descending order
  // This is needed in order to select longest SVs since some jets could have thousands of SVs
  std::sort(svs.begin(), svs.end(), compare);

  for (const auto& candSV : svs) {

    if (candSV.pt() < svPtMin) {
      continue;
    }

    double deltaRJetSV = jetutilities::deltaR(myJet, candSV);
    double massSV = candSV.m();
    double energySV = candSV.e();

    if (svsParams.size() < (svReductionFactor * myJet.template tracks_as<AnyTracks>().size())) {
      svsParams.emplace_back(BJetSVParams{candSV.pt(), deltaRJetSV, massSV, energySV / myJet.energy(), candSV.impactParameterXY(), candSV.cpa(), candSV.chi2PCA(), candSV.dispersion(), candSV.decayLengthXY(), candSV.errorDecayLengthXY(), candSV.decayLength(), candSV.errorDecayLength()});
    }
  }
}

// Looping over the track info and putting them in the input vector
template <typename AnalysisJet, typename AnyTracks, typename SecondaryVertices>
void analyzeJetTrackInfo4ML(AnalysisJet const& analysisJet, AnyTracks const& /*allTracks*/, SecondaryVertices const& /*allSVs*/, std::vector<BJetTrackParams>& tracksParams, float trackPtMin = 0.5, float trackDcaXYMax = 10.0, float trackDcaZMax = 10.0)
{
  for (const auto& constituent : analysisJet.template tracks_as<AnyTracks>()) {

    if (constituent.pt() < trackPtMin || !trackAcceptanceWithDca(constituent, trackDcaXYMax, trackDcaZMax)) {
      continue;
    }

    double deltaRJetTrack = jetutilities::deltaR(analysisJet, constituent);
    double dotProduct = RecoDecay::dotProd(std::array<float, 3>{analysisJet.px(), analysisJet.py(), analysisJet.pz()}, std::array<float, 3>{constituent.px(), constituent.py(), constituent.pz()});
    int sign = getGeoSign(analysisJet, constituent);

    float rClosestSV = 10.;
    for (const auto& candSV : analysisJet.template secondaryVertices_as<SecondaryVertices>()) {
      double deltaRTrackSV = jetutilities::deltaR(constituent, candSV);
      if (deltaRTrackSV < rClosestSV) {
        rClosestSV = deltaRTrackSV;
      }
    }

    tracksParams.emplace_back(BJetTrackParams{constituent.pt(), constituent.eta(), dotProduct, dotProduct / analysisJet.p(), deltaRJetTrack, std::abs(constituent.dcaXY()) * sign, constituent.sigmadcaXY(), std::abs(constituent.dcaZ()) * sign, constituent.sigmadcaZ(), std::abs(constituent.dcaXYZ()) * sign, constituent.sigmadcaXYZ(), constituent.p() / analysisJet.p(), rClosestSV});
  }

  auto compare = [](const BJetTrackParams& tr1, const BJetTrackParams& tr2) {
    return (tr1.signedIP2D / tr1.signedIP2DSign) > (tr2.signedIP2D / tr2.signedIP2DSign);
  };

  // Sort the tracks based on their IP significance in descending order
  std::sort(tracksParams.begin(), tracksParams.end(), compare);
}

// Looping over the track info and putting them in the input vector without using any SV info
template <typename AnalysisJet, typename AnyTracks>
void analyzeJetTrackInfo4MLnoSV(AnalysisJet const& analysisJet, AnyTracks const& /*allTracks*/, std::vector<BJetTrackParams>& tracksParams, float trackPtMin = 0.5, float trackDcaXYMax = 10.0, float trackDcaZMax = 10.0)
{
  for (const auto& constituent : analysisJet.template tracks_as<AnyTracks>()) {

    if (constituent.pt() < trackPtMin || !trackAcceptanceWithDca(constituent, trackDcaXYMax, trackDcaZMax)) {
      continue;
    }

    double deltaRJetTrack = jetutilities::deltaR(analysisJet, constituent);
    double dotProduct = RecoDecay::dotProd(std::array<float, 3>{analysisJet.px(), analysisJet.py(), analysisJet.pz()}, std::array<float, 3>{constituent.px(), constituent.py(), constituent.pz()});
    int sign = getGeoSign(analysisJet, constituent);

    tracksParams.emplace_back(BJetTrackParams{constituent.pt(), constituent.eta(), dotProduct, dotProduct / analysisJet.p(), deltaRJetTrack, std::abs(constituent.dcaXY()) * sign, constituent.sigmadcaXY(), std::abs(constituent.dcaZ()) * sign, constituent.sigmadcaZ(), std::abs(constituent.dcaXYZ()) * sign, constituent.sigmadcaXYZ(), constituent.p() / analysisJet.p(), 0.0});
  }

  auto compare = [](const BJetTrackParams& tr1, const BJetTrackParams& tr2) {
    return (tr1.signedIP2D / tr1.signedIP2DSign) > (tr2.signedIP2D / tr2.signedIP2DSign);
  };

  // Sort the tracks based on their IP significance in descending order
  std::sort(tracksParams.begin(), tracksParams.end(), compare);
}

// Looping over the track info and putting them in the input vector, with extra input features (for GNN b-jet tagging)
template <typename AnalysisJet, typename AnyTracks, typename AnyOriginalTracks>
void analyzeJetTrackInfo4GNNwExtra(AnalysisJet const& analysisJet, AnyTracks const& /*allTracks*/, AnyOriginalTracks const& /*origTracks*/, std::vector<std::vector<float>>& tracksParams, float trackPtMin = 0.5, float trackDcaXYMax = 10.0, float trackDcaZMax = 10.0, int64_t nMaxConstit = 40)
{
  for (const auto& constituent : analysisJet.template tracks_as<AnyTracks>()) {

    if (constituent.pt() < trackPtMin || !trackAcceptanceWithDca(constituent, trackDcaXYMax, trackDcaZMax)) {
      continue;
    }

    int sign = getGeoSign(analysisJet, constituent);

    auto origConstit = constituent.template track_as<AnyOriginalTracks>();

    if (static_cast<int64_t>(tracksParams.size()) < nMaxConstit) {
      tracksParams.emplace_back(std::vector<float>{constituent.pt(), origConstit.phi(), constituent.eta(), static_cast<float>(constituent.sign()), std::abs(constituent.dcaXY()) * sign, constituent.sigmadcaXY(), std::abs(constituent.dcaZ()) * sign, constituent.sigmadcaZ(), static_cast<float>(origConstit.itsNCls()), static_cast<float>(origConstit.tpcNClsFound()), static_cast<float>(origConstit.tpcNClsCrossedRows()), origConstit.itsChi2NCl(), origConstit.tpcChi2NCl()});
    } else {
      // If there are more than nMaxConstit constituents in the jet, select only nMaxConstit constituents with the highest DCA_XY significance.
      size_t minIdx = 0;
      for (size_t i = 0; i < tracksParams.size(); ++i) {
        if (tracksParams[i][4] / tracksParams[i][5] < tracksParams[minIdx][4] / tracksParams[minIdx][5])
          minIdx = i;
      }
      if (std::abs(constituent.dcaXY()) * sign / constituent.sigmadcaXY() > tracksParams[minIdx][4] / tracksParams[minIdx][5])
        tracksParams[minIdx] = std::vector<float>{constituent.pt(), origConstit.phi(), constituent.eta(), static_cast<float>(constituent.sign()), std::abs(constituent.dcaXY()) * sign, constituent.sigmadcaXY(), std::abs(constituent.dcaZ()) * sign, constituent.sigmadcaZ(), static_cast<float>(origConstit.itsNCls()), static_cast<float>(origConstit.tpcNClsFound()), static_cast<float>(origConstit.tpcNClsCrossedRows()), origConstit.itsChi2NCl(), origConstit.tpcChi2NCl()};
    }
  }
}

template <typename Track>
bool passesGnnTrackCuts(Track const& track, float trackPtMin, float trackDcaXYMax, float trackDcaZMax)
{
  return !(track.pt() < trackPtMin) && trackAcceptanceWithDca(track, trackDcaXYMax, trackDcaZMax);
}

// Looping over the track info and putting them in the input vector (for GNN b-jet tagging)
template <typename AnalysisJet, typename AnyTracks>
void analyzeJetTrackInfo4GNN(AnalysisJet const& analysisJet, AnyTracks const& /*allTracks*/, std::vector<std::vector<float>>& tracksParams, float trackPtMin = 0.5, float trackDcaXYMax = 10.0, float trackDcaZMax = 10.0, int64_t nMaxConstit = 40, std::vector<std::size_t>* constituentIndices = nullptr, bool useStableIpOrder = false)
{
  // Optionally retain constituent-array positions in exactly the model-node
  // order, including replacements when the maximum track count is exceeded.
  auto const tracks = analysisJet.template tracks_as<AnyTracks>();
  for (std::size_t constituentIndex = 0; constituentIndex < tracks.size(); ++constituentIndex) {
    auto const& constituent = tracks[constituentIndex];

    if (!passesGnnTrackCuts(constituent, trackPtMin, trackDcaXYMax, trackDcaZMax)) {
      continue;
    }

    int sign = getGeoSign(analysisJet, constituent);

    if (useStableIpOrder || static_cast<int64_t>(tracksParams.size()) < nMaxConstit) {
      tracksParams.emplace_back(std::vector<float>{constituent.pt(), constituent.phi(), constituent.eta(), static_cast<float>(constituent.sign()), std::abs(constituent.dcaXY()) * sign, constituent.sigmadcaXY(), std::abs(constituent.dcaZ()) * sign, constituent.sigmadcaZ()});
      if (constituentIndices) {
        constituentIndices->push_back(constituentIndex);
      }
    } else {
      // If there are more than nMaxConstit constituents in the jet, select only nMaxConstit constituents with the highest DCA_XY significance.
      size_t minIdx = 0;
      for (size_t i = 0; i < tracksParams.size(); ++i) {
        if (tracksParams[i][4] / tracksParams[i][5] < tracksParams[minIdx][4] / tracksParams[minIdx][5])
          minIdx = i;
      }
      if (std::abs(constituent.dcaXY()) * sign / constituent.sigmadcaXY() > tracksParams[minIdx][4] / tracksParams[minIdx][5]) {
        tracksParams[minIdx] = std::vector<float>{constituent.pt(), constituent.phi(), constituent.eta(), static_cast<float>(constituent.sign()), std::abs(constituent.dcaXY()) * sign, constituent.sigmadcaXY(), std::abs(constituent.dcaZ()) * sign, constituent.sigmadcaZ()};
        if (constituentIndices) {
          (*constituentIndices)[minIdx] = constituentIndex;
        }
      }
    }
  }
  if (useStableIpOrder && static_cast<int64_t>(tracksParams.size()) > nMaxConstit) {
    std::vector<std::size_t> order(tracksParams.size());
    std::iota(order.begin(), order.end(), 0);
    std::ranges::stable_sort(order, {}, [&](std::size_t i) {
      const auto& track = tracksParams[i];
      const float ip = track[4] / track[5];
      return std::isfinite(ip) ? ip : -std::numeric_limits<float>::infinity();
    });
    std::vector<std::vector<float>> sortedTracks;
    std::vector<std::size_t> sortedIndices;
    sortedTracks.reserve(nMaxConstit);
    sortedIndices.reserve(nMaxConstit);
    for (auto index : std::span(order).last(nMaxConstit)) {
      sortedTracks.push_back(std::move(tracksParams[index]));
      if (constituentIndices) {
        sortedIndices.push_back((*constituentIndices)[index]);
      }
    }
    tracksParams = std::move(sortedTracks);
    if (constituentIndices) {
      *constituentIndices = std::move(sortedIndices);
    }
  }
}

// Looping over the track info and putting them in the input vectors (for ParT b-jet tagging).
template <typename AnalysisJet, typename AnyTracks>
void analyzeJetTrackInfo4ParT(AnalysisJet const& analysisJet, AnyTracks const& /*allTracks*/, std::vector<std::vector<float>>& featConstit, std::vector<std::vector<float>>& vecConstit, float trackPtMin = 0.5, float trackDcaXYMax = 10.0, float trackDcaZMax = 10.0)
{
  for (const auto& constituent : analysisJet.template tracks_as<AnyTracks>()) {

    if (constituent.pt() < trackPtMin || !trackAcceptanceWithDca(constituent, trackDcaXYMax, trackDcaZMax)) {
      continue;
    }

    int sign = getGeoSign(analysisJet, constituent);

    float trackPt = constituent.pt();
    float trackEta = constituent.eta();
    float trackPhi = constituent.phi();

    float ip2d = std::abs(constituent.dcaXY()) * sign;
    float ipz = std::abs(constituent.dcaZ()) * sign;
    float ip2dSigma = constituent.sigmadcaXY();
    float ipzSigma = constituent.sigmadcaZ();

    float dPhi = std::atan2(std::sin(trackPhi - analysisJet.phi()), std::cos(trackPhi - analysisJet.phi()));

    featConstit.emplace_back(std::vector<float>{
      std::log(trackPt),
      std::log(trackPt / analysisJet.pt()),
      jetutilities::deltaR(analysisJet, constituent),
      trackEta - analysisJet.eta(),
      dPhi,
      std::tanh(ip2d),
      std::tanh(ipz),
      (ip2dSigma != 0.f) ? ip2d / ip2dSigma : 0.f,
      (ipzSigma != 0.f) ? ipz / ipzSigma : 0.f,
      static_cast<float>(constituent.sign())});

    vecConstit.emplace_back(std::vector<float>{
      trackPt * std::cos(trackPhi),
      trackPt * std::sin(trackPhi),
      trackPt * std::sinh(trackEta),
      trackPt * std::cosh(trackEta)});
  }
}

// Discriminant value. Probability order is assumed to be [b, c, lf].
template <typename T>
T getDbFromProb(const std::vector<T>& probs, double fC = 0.018)
{
  // MlResponse::getModelOutput() returns exactly nClassesMl entries, so a mismatched
  // nClassesMl silently truncates the model output and would read out of bounds here.
  if (probs.size() < 3) {
    LOG(fatal) << "getDbFromProb expects 3 class probabilities but received " << probs.size() << ". Set the nClassesMl configurable to 3 (and give cutDirMl 3 entries to match).";
  }
  T denominator = fC * probs[1] + (1. - fC) * probs[2];
  if (probs[0] <= 0. || denominator <= 0.) {
    return std::numeric_limits<T>::quiet_NaN();
  }
  return std::log(probs[0] / denominator);
}

// Discriminant value for GNN b-jet tagging
template <typename T>
T getDb(const std::vector<T>& logits, double fC = 0.018)
{
  if (logits.size() < 3) {
    LOG(fatal) << "getDb expects at least 3 class logits, received " << logits.size();
  }
  auto softmax = [](const std::vector<T>& logits) {
    std::vector<T> res;
    T maxLogit = *std::max_element(logits.begin(), logits.end());
    T sumLogit = 0.;
    for (size_t i = 0; i < logits.size(); ++i) {
      res.push_back(std::exp(logits[i] - maxLogit));
      sumLogit += res[i];
    }
    for (size_t i = 0; i < logits.size(); ++i) {
      res[i] /= sumLogit;
    }
    return res;
  };

  std::vector<T> softmaxLogits = softmax(logits);

  auto denominator = fC * softmaxLogits[1] + (1. - fC) * softmaxLogits[2];
  if (!std::isfinite(softmaxLogits[0]) || !std::isfinite(denominator) || softmaxLogits[0] <= 0. || denominator <= 0.) {
    LOG(debug) << "jettaggingutilities::getDb, non-positive or non-finite numerator/denominator";
    return std::numeric_limits<T>::quiet_NaN();
  }

  return std::log(softmaxLogits[0] / denominator);
}

// Track-origin discriminant for the legacy five classes or DecayChainTrackOrigin.
// Charm from beauty contributes to the beauty probability in the six-class model.
template <typename T>
T getTrackDb(const std::vector<T>& trackLogits, double trackFC)
{
  const bool useDecayChainOrigins = trackLogits.size() == 6;
  if (trackLogits.size() != 5 && !useDecayChainOrigins) {
    LOG(fatal) << "getTrackDb expects 5 or 6 track-origin logits, received " << trackLogits.size();
  }

  std::array<T, 6> softmaxLogits{};
  T maxLogit = *std::max_element(trackLogits.begin(), trackLogits.end());
  T sumLogit = 0.;
  for (std::size_t i = 0; i < trackLogits.size(); ++i) {
    softmaxLogits[i] = std::exp(trackLogits[i] - maxLogit);
    sumLogit += softmaxLogits[i];
  }
  for (auto& probability : softmaxLogits) {
    probability /= sumLogit;
  }

  const T beauty = useDecayChainOrigins ? softmaxLogits[4] + softmaxLogits[5] : softmaxLogits[2];
  const T charm = useDecayChainOrigins ? softmaxLogits[3] : softmaxLogits[1];
  const T background = softmaxLogits[0] + (useDecayChainOrigins ? softmaxLogits[1] + softmaxLogits[2] : softmaxLogits[3] + softmaxLogits[4]);
  const T denominator = trackFC * charm + (1. - trackFC) * background;
  if (!std::isfinite(beauty) || !std::isfinite(denominator) || beauty <= 0. || denominator <= 0.) {
    LOG(debug) << "jettaggingutilities::getTrackDb, non-positive or non-finite numerator/denominator";
    return std::numeric_limits<T>::quiet_NaN();
  }
  return std::log(beauty / denominator);
}

}; // namespace jettaggingutilities

#endif // PWGJE_CORE_JETTAGGINGUTILITIES_H_
