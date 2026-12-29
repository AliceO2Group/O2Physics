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

/// \file decayTrajectories.h
/// \brief Trajectories of primary tracks and of the charged daughters of composite particles from the femto tables
/// \author Anton Riedel, TU München, anton.riedel@tum.de
///
/// Primary tracks start at the primary vertex (the origin). Daughters start at their decay vertex (stored relative to the
/// primary vertex), with the momentum reconstructed from the mother kinematics and the decay tables (see decayKinematics.h).
/// Charged mothers (cascades, kinks) store phi at the primary vertex, which is rotated back to the decay vertex.

#ifndef PWGCF_FEMTO_CORE_DECAYTRAJECTORIES_H_
#define PWGCF_FEMTO_CORE_DECAYTRAJECTORIES_H_

#include "PWGCF/Femto/Core/decayKinematics.h"
#include "PWGCF/Femto/Core/femtoUtils.h"
#include "PWGCF/Femto/Core/modes.h"

#include <CommonConstants/PhysicsConstants.h>

#include <array>
#include <cmath>

namespace o2::analysis::femto::decaytrajectories
{
using decaykinematics::Trajectory;

/// trajectory of a daughter with lab momentum p (at its decay vertex) and charge sign
inline Trajectory makeTrajectory(decaykinematics::Vec3 const& p, float chargeSign, float x0, float y0, float z0)
{
  const auto kinematics = decaykinematics::toPtEtaPhi(p);
  return Trajectory{.signedPt = chargeSign * kinematics.pt, .eta = kinematics.eta, .phi = kinematics.phi, .x0 = x0, .y0 = y0, .z0 = z0};
}

/// trajectory of a primary track (starts at the primary vertex)
/// chargeAbs: absolute charge, multiplied to the stored signed pt as for the usual phi* calculation
template <typename T>
Trajectory primaryTrajectory(T const& track, int chargeAbs = 1)
{
  return Trajectory{static_cast<float>(chargeAbs) * track.signedPt(), track.eta(), track.phi(), 0.f, 0.f, 0.f};
}

/// masses of the positive and negative daughter of a V0 (lambda/antilambda from the sign of the stored pt, k0short otherwise)
template <typename T>
std::array<double, 2> v0DaughterMasses(T const& v0)
{
  if constexpr (requires { v0.signedPt(); }) {
    if (v0.signedPt() > 0.f) {
      return {o2::constants::physics::MassProton, o2::constants::physics::MassPionCharged};
    }
    return {o2::constants::physics::MassPionCharged, o2::constants::physics::MassProton};
  } else {
    return {o2::constants::physics::MassPionCharged, o2::constants::physics::MassPionCharged};
  }
}

/// trajectories of the positive and negative daughter of a V0 (V0 table joined with its decay table)
template <typename T>
std::array<Trajectory, 2> v0DaughterTrajectories(T const& v0)
{
  const auto masses = v0DaughterMasses(v0);
  const auto momenta = decaykinematics::reconstructDaughters(v0.pt(), v0.eta(), v0.phi(), v0.mass(), masses[0], masses[1], v0.thetaStar(), v0.psiStar());
  return {makeTrajectory(momenta.first, 1.f, v0.vtxX(), v0.vtxY(), v0.vtxZ()),
          makeTrajectory(momenta.second, -1.f, v0.vtxX(), v0.vtxY(), v0.vtxZ())};
}

/// trajectories of the bachelor, the positive and the negative daughter of a cascade (cascade table joined with its decay table)
/// D0 -> pi+ K-, D0bar -> K+ pi-: masses of the positive and negative prong
template <typename T>
std::array<double, 2> d0DaughterMasses(T const& d0)
{
  if (d0.sign() > 0) {
    return {o2::constants::physics::MassPionCharged, o2::constants::physics::MassKaonCharged};
  }
  return {o2::constants::physics::MassKaonCharged, o2::constants::physics::MassPionCharged};
}

/// D0 prongs from the decay table; the D0 decays close to the primary vertex, so the prongs start at the origin
template <typename T>
std::array<Trajectory, 2> d0DaughterTrajectories(T const& d0)
{
  const auto masses = d0DaughterMasses(d0);
  const auto momenta = decaykinematics::reconstructDaughters(d0.pt(), d0.eta(), d0.phi(), d0.mass(), masses[0], masses[1], d0.thetaStar(), d0.psiStar());
  return {makeTrajectory(momenta.first, 1.f, 0.f, 0.f, 0.f),
          makeTrajectory(momenta.second, -1.f, 0.f, 0.f, 0.f)};
}

/// two-body decays with a decay table: V0s store their decay vertex, D0s decay at the primary vertex
template <typename T>
constexpr bool HasDecayVertex = requires(T const& candidate) { candidate.vtxX(); };

template <typename T>
std::array<double, 2> twoBodyDaughterMasses(T const& candidate)
{
  if constexpr (HasDecayVertex<T>) {
    return v0DaughterMasses(candidate);
  } else {
    return d0DaughterMasses(candidate);
  }
}

template <typename T>
std::array<Trajectory, 2> twoBodyDaughterTrajectories(T const& candidate)
{
  if constexpr (HasDecayVertex<T>) {
    return v0DaughterTrajectories(candidate);
  } else {
    return d0DaughterTrajectories(candidate);
  }
}

/// Lc -> p K pi prong momenta (proton, kaon, pion) at the decay vertex, from the decay table
template <typename T>
decaykinematics::ThreeBodyDaughterMomenta lcDaughterMomenta(T const& lc)
{
  return decaykinematics::reconstructThreeBodyDaughters(lc.pt(), lc.eta(), lc.phi(), lc.mass(),
                                                        o2::constants::physics::MassProton, o2::constants::physics::MassKaonCharged, o2::constants::physics::MassPionCharged,
                                                        lc.m2ProtonKaon(), lc.m2KaonPion(), lc.thetaStar(), lc.psiStar(), lc.chiStar());
}

/// Lc prong trajectories (proton, kaon, pion); proton and pion carry the charge of the Lc, the kaon the opposite one.
/// The Lc decays close to the primary vertex, so the prongs start at the origin
template <typename T>
std::array<Trajectory, 3> lcDaughterTrajectories(T const& lc)
{
  const auto momenta = lcDaughterMomenta(lc);
  const auto sign = static_cast<float>(lc.sign());
  return {makeTrajectory(momenta.first, sign, 0.f, 0.f, 0.f),
          makeTrajectory(momenta.second, -sign, 0.f, 0.f, 0.f),
          makeTrajectory(momenta.third, sign, 0.f, 0.f, 0.f)};
}

template <modes::Cascade cascadeType, typename T>
std::array<Trajectory, 3> cascadeDaughterTrajectories(T const& cascade)
{
  // Xi-/Omega- -> Lambda (p pi-) bachelor-, Xi+/Omega+ -> AntiLambda (pi+ antiproton) bachelor+
  const bool isMatter = cascade.sign() < 0;
  const double massPos = isMatter ? o2::constants::physics::MassProton : o2::constants::physics::MassPionCharged;
  const double massNeg = isMatter ? o2::constants::physics::MassPionCharged : o2::constants::physics::MassProton;
  const double massBachelor = modes::isEqual(cascadeType, modes::Cascade::kOmega) ? o2::constants::physics::MassKaonCharged : o2::constants::physics::MassPionCharged;
  const float phiAtDecayVertex = utils::phiAtDecayVertex(cascade.phi(), cascade.vtxX(), cascade.vtxY());
  const auto momenta = decaykinematics::reconstructCascadeDaughters(cascade.pt(), cascade.eta(), phiAtDecayVertex, cascade.mass(), massBachelor, cascade.thetaStar(), cascade.psiStar(),
                                                                    cascade.v0Mass(), massPos, massNeg, cascade.v0ThetaStar(), cascade.v0PsiStar());
  return {makeTrajectory(momenta.bachelor, static_cast<float>(cascade.sign()), cascade.vtxX(), cascade.vtxY(), cascade.vtxZ()),
          makeTrajectory(momenta.pos, 1.f, cascade.v0VtxX(), cascade.v0VtxY(), cascade.v0VtxZ()),
          makeTrajectory(momenta.neg, -1.f, cascade.v0VtxX(), cascade.v0VtxY(), cascade.v0VtxZ())};
}

/// masses of mother, charged and neutral daughter of a kink, as used for the decay table
/// (the recalculated pt of the kinks fixes the decay mass to the PDG mass, the PCM sigma plus stores it)
template <modes::Kink kinkType, typename T>
std::array<double, 3> kinkMasses(T const& kink)
{
  if constexpr (modes::isEqual(kinkType, modes::Kink::kSigma)) {
    return {o2::constants::physics::MassSigmaMinus, o2::constants::physics::MassPionCharged, o2::constants::physics::MassNeutron};
  } else if constexpr (modes::isEqual(kinkType, modes::Kink::kSigmaPlus)) {
    return {o2::constants::physics::MassSigmaPlus, o2::constants::physics::MassProton, o2::constants::physics::MassPionNeutral};
  } else {
    return {kink.decayMass(), o2::constants::physics::MassProton, o2::constants::physics::MassPionNeutral};
  }
}

/// lab momentum of the charged daughter of a kink at the decay vertex (kink table joined with its decay table)
template <modes::Kink kinkType, typename T>
decaykinematics::Vec3 kinkChargedDaughterMomentum(T const& kink)
{
  const auto masses = kinkMasses<kinkType>(kink);
  const float phiAtDecayVertex = utils::phiAtDecayVertex(kink.phi(), kink.vtxX(), kink.vtxY());
  return decaykinematics::reconstructDaughters(kink.pt(), kink.eta(), phiAtDecayVertex, masses[0], masses[1], masses[2], kink.thetaStar(), kink.psiStar()).first;
}

/// trajectory of the charged daughter of a kink, which has the charge of the mother
template <modes::Kink kinkType, typename T>
Trajectory kinkDaughterTrajectory(T const& kink)
{
  return makeTrajectory(kinkChargedDaughterMomentum<kinkType>(kink), static_cast<float>(kink.sign()), kink.vtxX(), kink.vtxY(), kink.vtxZ());
}
} // namespace o2::analysis::femto::decaytrajectories

#endif // PWGCF_FEMTO_CORE_DECAYTRAJECTORIES_H_
