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

/// \file decayKinematics.h
/// \brief Compact encoding of two- and three-body decay kinematics for femto derived data
/// \author Anton Riedel, TU München, anton.riedel@tum.de
///
/// A two-body decay M -> d1 d2 is fully determined by the mother momentum, the
/// mother invariant mass (computed with the d1/d2 mass hypotheses) and the
/// direction of d1 in the mother rest frame (two angles). Storing the two
/// angles instead of the daughter momenta allows to reconstruct both daughter
/// momenta at the decay vertex exactly (up to storage precision).
///
/// Rest frame axes (defined from the lab mother direction n, so that they are
/// unchanged by the boost along n):
///   ez = n
///   ey = (zBeam x n) / |zBeam x n|
///   ex = ey x ez
/// thetaStar in [0, pi]: polar angle of d1 w.r.t. ez
/// psiStar in [0, 2pi): azimuth of d1 around ez, measured from ex
///
/// Cascades (Xi/Omega -> Lambda bachelor, Lambda -> p pi) are encoded in two steps: the bachelor angles in the cascade
/// rest frame (cascade mass computed with the PDG Lambda mass) give the bachelor and Lambda momenta, the Lambda mass and
/// the angles of its positive daughter in the Lambda rest frame then give the Lambda daughters.
///
/// Three-body decays M -> d1 d2 d3 (e.g. Lc -> p K pi) need five numbers: the Dalitz variables m^2(d1 d2) and
/// m^2(d2 d3), which fix the rest frame momenta and the opening angles, the direction (thetaStar, psiStar) of d1
/// in the rest frame axes above, and the azimuth chiStar of d3 around the d1 direction (measured from the direction
/// of increasing thetaStar).

#ifndef PWGCF_FEMTO_CORE_DECAYKINEMATICS_H_
#define PWGCF_FEMTO_CORE_DECAYKINEMATICS_H_

#include "Common/Core/RecoDecay.h"

#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>

#include <Math/GenVector/Boost.h>
#include <Math/GenVector/Rotation3D.h>
#include <Math/GenVector/RotationY.h>
#include <Math/GenVector/RotationZ.h>
#include <Math/Vector3D.h> // IWYU pragma: keep (do not replace with Math/Vector3Dfwd.h)
#include <Math/Vector3Dfwd.h>
#include <Math/Vector4D.h> // IWYU pragma: keep (do not replace with Math/Vector4Dfwd.h)
#include <Math/Vector4Dfwd.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <optional>

namespace o2::analysis::femto::decaykinematics
{

using Vec3 = std::array<double, 3>;

struct RestFrameAngles {
  float thetaStar = 0.f;
  float psiStar = 0.f;
};

struct DaughterMomenta {
  Vec3 first{};  // daughter d1 (e.g. positive daughter)
  Vec3 second{}; // daughter d2 (e.g. negative daughter)
};

struct CascadeDaughterMomenta {
  Vec3 bachelor{};
  Vec3 pos{}; // positive daughter of the Lambda
  Vec3 neg{}; // negative daughter of the Lambda
};

struct ThreeBodyDaughterMomenta {
  Vec3 first{};  // daughter d1 (e.g. proton in Lc -> p K pi)
  Vec3 second{}; // daughter d2 (e.g. kaon)
  Vec3 third{};  // daughter d3 (e.g. pion)
};

/// three-body decay M -> d1 d2 d3: Dalitz variables and orientation of the decay plane in the rest frame of M
/// thetaStar, psiStar: direction of d1 in the rest frame (same axes as for two-body decays)
/// chiStar: rotation of d3 around the direction of d1
struct ThreeBodyDecay {
  float m2D1D2 = 0.f; // m^2(d1 d2)
  float m2D2D3 = 0.f; // m^2(d2 d3)
  float thetaStar = 0.f;
  float psiStar = 0.f;
  float chiStar = 0.f;
};

struct PtEtaPhi {
  float pt = 0.f;
  float eta = 0.f;
  float phi = 0.f; // in [0, 2pi), as in the femto tables
};

namespace detail
{
using XYZVector = ROOT::Math::XYZVector;
using Polar3DVector = ROOT::Math::Polar3DVector;
using PxPyPzMVector = ROOT::Math::PxPyPzMVector;

inline XYZVector toXYZ(Vec3 const& p) { return {p[0], p[1], p[2]}; }
inline Vec3 toVec3(XYZVector const& v) { return {v.X(), v.Y(), v.Z()}; }

/// rotation from the rest frame axes (ex, ey, ez), see file documentation, to the lab axes
/// (the rest frame axes are defined by the lab mother direction, so they are unchanged by the boost along it).
/// With the polar angle theta and azimuth phi of the mother, ez is the mother direction, ey = zBeam x ez points
/// along increasing phi and ex = ey x ez along increasing theta, i.e. the axes are the lab axes rotated by
/// RotationY(theta), then RotationZ(phi)
inline ROOT::Math::Rotation3D restFrameAxes(XYZVector const& mother)
{
  return ROOT::Math::RotationZ(mother.Phi()) * ROOT::Math::RotationY(mother.Theta());
}

/// rotation to the lab axes from the frame in which the direction (thetaStar, psiStar) of the rest frame axes is the z axis;
/// the x (y) axis of this frame points along increasing thetaStar (psiStar)
inline ROOT::Math::Rotation3D directionFrame(ROOT::Math::Rotation3D const& axes, double thetaStar, double psiStar)
{
  return axes * ROOT::Math::RotationZ(psiStar) * ROOT::Math::RotationY(thetaStar);
}

/// boost from the mother rest frame to the lab
inline ROOT::Math::Boost boostToLab(PxPyPzMVector const& mother)
{
  return ROOT::Math::Boost(mother.BoostToCM()).Inverse();
}

/// momentum of a particle with energy e and mass m (0 if below threshold)
inline double momentum(double e, double m)
{
  return std::sqrt(std::max(0., e * e - m * m));
}
} // namespace detail

/// transverse momentum, pseudorapidity and azimuthal angle of a momentum vector
inline PtEtaPhi toPtEtaPhi(Vec3 const& p)
{
  return {static_cast<float>(RecoDecay::pt(p)), static_cast<float>(RecoDecay::eta(p)), static_cast<float>(RecoDecay::phi(p))};
}

/// momentum of the daughters in the rest frame of a mother with mass m decaying into masses m1 and m2
inline double twoBodyMomentum(double m, double m1, double m2)
{
  // energy of d1 in the rest frame: E1 = (m^2 + m1^2 - m2^2) / 2m
  return detail::momentum((m * m + m1 * m1 - m2 * m2) / (2. * m), m1);
}

/// rest frame angles of d1 (mass m1) for a two-body decay into d1 and d2, from the daughter momenta (lab frame)
inline RestFrameAngles computeRestFrameAngles(Vec3 const& p1, Vec3 const& p2, double m1, double m2)
{
  const detail::PxPyPzMVector d1(p1[0], p1[1], p1[2], m1);
  const auto mother = d1 + detail::PxPyPzMVector(p2[0], p2[1], p2[2], m2);
  // d1 in the rest frame, expressed in the rest frame axes
  const detail::Polar3DVector d1Star(detail::restFrameAxes(mother.Vect()).Inverse()(ROOT::Math::Boost(mother.BoostToCM())(d1).Vect()));
  return {static_cast<float>(d1Star.Theta()), static_cast<float>(RecoDecay::constrainAngle(d1Star.Phi()))};
}

/// invariant mass of two particles
inline double invariantMass(Vec3 const& p1, Vec3 const& p2, double m1, double m2)
{
  return RecoDecay::m(std::array{p1, p2}, std::array{m1, m2});
}

/// daughter momenta (lab frame) of a two-body decay, inverse of computeRestFrameAngles
inline DaughterMomenta reconstructDaughters(Vec3 const& motherMomentum, double mass, double m1, double m2, double thetaStar, double psiStar)
{
  const detail::PxPyPzMVector mother(motherMomentum[0], motherMomentum[1], motherMomentum[2], mass);
  const detail::XYZVector d1Star(detail::restFrameAxes(mother.Vect())(detail::Polar3DVector(twoBodyMomentum(mass, m1, m2), thetaStar, psiStar)));
  const auto d1 = detail::boostToLab(mother)(detail::PxPyPzMVector(d1Star.X(), d1Star.Y(), d1Star.Z(), m1)).Vect();
  return {detail::toVec3(d1), detail::toVec3(mother.Vect() - d1)};
}

inline DaughterMomenta reconstructDaughters(double pt, double eta, double phi, double mass, double m1, double m2, double thetaStar, double psiStar)
{
  return reconstructDaughters(RecoDecayPtEtaPhi::pVector(pt, eta, phi), mass, m1, m2, thetaStar, psiStar);
}

/// Dalitz variables and decay plane orientation of a three-body decay, from the daughter momenta (lab frame)
inline ThreeBodyDecay computeThreeBodyDecay(Vec3 const& p1, Vec3 const& p2, Vec3 const& p3, double m1, double m2, double m3)
{
  const detail::PxPyPzMVector d1(p1[0], p1[1], p1[2], m1);
  const detail::PxPyPzMVector d3(p3[0], p3[1], p3[2], m3);
  const auto mother = d1 + detail::PxPyPzMVector(p2[0], p2[1], p2[2], m2) + d3;
  const ROOT::Math::Boost toRestFrame(mother.BoostToCM());
  const auto axes = detail::restFrameAxes(mother.Vect());

  ThreeBodyDecay decay;
  decay.m2D1D2 = static_cast<float>(RecoDecay::m2(std::array{p1, p2}, std::array{m1, m2}));
  decay.m2D2D3 = static_cast<float>(RecoDecay::m2(std::array{p2, p3}, std::array{m2, m3}));
  // direction of d1 in the rest frame axes
  const detail::Polar3DVector d1Star(axes.Inverse()(toRestFrame(d1).Vect()));
  decay.thetaStar = static_cast<float>(d1Star.Theta());
  decay.psiStar = static_cast<float>(RecoDecay::constrainAngle(d1Star.Phi()));
  // azimuth of d3 around d1 (its polar angle w.r.t. d1 follows from the Dalitz variables)
  const detail::Polar3DVector d3Star(detail::directionFrame(axes, d1Star.Theta(), d1Star.Phi()).Inverse()(toRestFrame(d3).Vect()));
  decay.chiStar = static_cast<float>(RecoDecay::constrainAngle(d3Star.Phi()));
  return decay;
}

/// daughter momenta (lab frame) of a three-body decay, inverse of computeThreeBodyDecay
inline ThreeBodyDaughterMomenta reconstructThreeBodyDaughters(double pt, double eta, double phi, double mass, double m1, double m2, double m3,
                                                              double m2D1D2, double m2D2D3, double thetaStar, double psiStar, double chiStar)
{
  const auto pMother = RecoDecayPtEtaPhi::pVector(pt, eta, phi);
  const detail::PxPyPzMVector mother(pMother[0], pMother[1], pMother[2], mass);

  // rest frame energies: m^2(d2 d3) = (P - d1)^2 = M^2 + m1^2 - 2 M E1, analogously for d3
  const double e1 = (mass * mass + m1 * m1 - m2D2D3) / (2. * mass);
  const double e3 = (mass * mass + m3 * m3 - m2D1D2) / (2. * mass);
  const double q1 = detail::momentum(e1, m1);
  const double q2 = detail::momentum(mass - e1 - e3, m2);
  const double q3 = detail::momentum(e3, m3);
  // opening angle between d1 and d3 from momentum balance: q2^2 = q1^2 + q3^2 + 2 q1 q3 cos(alpha)
  const double cosAlpha = (q1 > 0. && q3 > 0.) ? std::clamp((q2 * q2 - q1 * q1 - q3 * q3) / (2. * q1 * q3), -1., 1.) : 1.;

  const auto frame = detail::directionFrame(detail::restFrameAxes(mother.Vect()), thetaStar, psiStar);
  const detail::XYZVector d1Star(frame(detail::XYZVector(0., 0., q1)));
  const detail::XYZVector d3Star(frame(detail::XYZVector(detail::Polar3DVector(q3, std::acos(cosAlpha), chiStar))));

  const auto toLab = detail::boostToLab(mother);
  const auto d1 = toLab(detail::PxPyPzMVector(d1Star.X(), d1Star.Y(), d1Star.Z(), m1)).Vect();
  const auto d3 = toLab(detail::PxPyPzMVector(d3Star.X(), d3Star.Y(), d3Star.Z(), m3)).Vect();
  return {detail::toVec3(d1), detail::toVec3(mother.Vect() - d1 - d3), detail::toVec3(d3)};
}

inline CascadeDaughterMomenta reconstructCascadeDaughters(double pt, double eta, double phi, double mass, double mBachelor, double thetaStar, double psiStar,
                                                          double v0Mass, double mPos, double mNeg, double v0ThetaStar, double v0PsiStar)
{
  const auto first = reconstructDaughters(pt, eta, phi, mass, mBachelor, o2::constants::physics::MassLambda, thetaStar, psiStar);
  const auto second = reconstructDaughters(first.second, v0Mass, mPos, mNeg, v0ThetaStar, v0PsiStar);
  return {first.first, second.first, second.second};
}

/// trajectory of a charged particle in a uniform solenoidal field
/// starting point relative to the primary vertex (primary particles start at the origin), momentum at the starting point
struct Trajectory {
  float signedPt = 0.f; // charge sign times pt, as used for the curvature
  float eta = 0.f;
  float phi = 0.f;
  float x0 = 0.f;
  float y0 = 0.f;
  float z0 = 0.f;
};

/// angular position of a point on a trajectory, seen from the primary vertex
struct AngularPosition {
  float phi = 0.f; // azimuth of the position, in [0, 2pi)
  float eta = 0.f; // pseudorapidity of the position
};

/// angular positions of a trajectory at a set of radii, seen from the primary vertex
template <std::size_t N>
struct AngularPositions {
  std::array<float, N> phi{};  // azimuth of the position, in [0, 2pi)
  std::array<float, N> eta{};  // pseudorapidity of the position
  std::array<bool, N> valid{}; // false if the trajectory never reaches the radius after its starting point
};

/// angular positions of the trajectory where it first crosses the cylinders with the given radii (cm, around the beam axis
/// through the primary vertex), magField in kG. A position is invalid if the trajectory never reaches the radius after its
/// starting point (e.g. a daughter of a decay outside the radius, or a curler).
/// Everything that does not depend on the radius (curvature, centre of the circle, ...) is computed once for all radii.
/// For a particle starting at the primary vertex phi is phi - asin(0.3 * B * R / (2 * signedPt)), the usual phi*.
template <std::size_t N>
AngularPositions<N> angularPositionsAtRadii(Trajectory const& trajectory, std::array<float, N> const& radii, float magField)
{
  AngularPositions<N> positions;
  const double pt = std::abs(trajectory.signedPt);
  if (pt <= 0.) {
    return positions;
  }
  const double phi0 = trajectory.phi;
  const double tanLambda = std::sinh(trajectory.eta);
  const double r0 = std::hypot(trajectory.x0, trajectory.y0);
  // position at the given radius: azimuth of the position and path length in the transverse plane
  auto set = [&](std::size_t i, double phi, double arcLength) {
    positions.phi[i] = static_cast<float>(RecoDecay::constrainAngle(phi));
    positions.eta[i] = static_cast<float>(std::asinh((trajectory.z0 + arcLength * tanLambda) / radii[i]));
    positions.valid[i] = true;
  };

  if (magField == 0.f) {
    // straight line: solve |start + t * u| = radius for t > 0
    const double ux = std::cos(phi0);
    const double uy = std::sin(phi0);
    const double b = trajectory.x0 * ux + trajectory.y0 * uy;
    for (std::size_t i = 0; i < N; i++) {
      const double radius = radii[i];
      if (r0 >= radius) {
        continue;
      }
      const double arcLength = -b + std::sqrt(b * b - r0 * r0 + radius * radius);
      set(i, std::atan2(trajectory.y0 + arcLength * uy, trajectory.x0 + arcLength * ux), arcLength);
    }
    return positions;
  }

  // radius of curvature in cm: pt (GeV) / (0.3 * B (T)) in m; the momentum turns clockwise (seen from +z) for s > 0
  const double rho = 100. * pt / (0.3 * 0.1 * std::abs(magField));
  const double s = (trajectory.signedPt * magField > 0.f) ? 1. : -1.;

  if (r0 == 0.) {
    // starting at the primary vertex: after turning by the angle a, the chord to the position has length 2 rho sin(a / 2)
    // and points along phi0 - s * a / 2
    for (std::size_t i = 0; i < N; i++) {
      const double sinHalfTurning = radii[i] / (2. * rho);
      if (sinHalfTurning > 1.) {
        continue; // curler
      }
      const double halfTurning = std::asin(sinHalfTurning);
      set(i, phi0 - s * halfTurning, 2. * rho * halfTurning);
    }
    return positions;
  }

  // centre of the circle; the direction at turning angle a is phi0 - s * a, the position is c - rhoSigned * (sin, -cos)
  const double rhoSigned = s * rho;
  const double cx = trajectory.x0 + rhoSigned * std::sin(phi0);
  const double cy = trajectory.y0 - rhoSigned * std::cos(phi0);
  const double c = std::hypot(cx, cy);
  if (c == 0.) {
    return positions; // circle centred on the beam axis, the radius never changes
  }
  const double beta = std::atan2(cy, cx);
  for (std::size_t i = 0; i < N; i++) {
    const double radius = radii[i];
    if (r0 >= radius) {
      continue;
    }
    // |c - rhoSigned * (sin phi, -cos phi)| = radius  <=>  sin(phi - beta) = a
    const double a = (c * c + rho * rho - radius * radius) / (2. * rhoSigned * c);
    if (std::abs(a) > 1.) {
      continue; // the circle does not reach the radius
    }
    // two crossings, take the one reached first (smallest positive turning angle; the start lies inside the radius)
    const double asinA = std::asin(a);
    const double turning = std::min(RecoDecay::constrainAngle(s * (phi0 - beta - asinA)),
                                    RecoDecay::constrainAngle(s * (phi0 - beta - o2::constants::math::PI + asinA)));
    const double phiCross = phi0 - s * turning;
    set(i, std::atan2(cy + rhoSigned * std::cos(phiCross), cx - rhoSigned * std::sin(phiCross)), rho * turning);
  }
  return positions;
}

/// angular position of the trajectory at a single radius, see angularPositionsAtRadii
inline std::optional<AngularPosition> angularPositionAtRadius(Trajectory const& trajectory, float radius, float magField)
{
  const auto positions = angularPositionsAtRadii(trajectory, std::array<float, 1>{radius}, magField);
  if (!positions.valid[0]) {
    return std::nullopt;
  }
  return AngularPosition{positions.phi[0], positions.eta[0]};
}

} // namespace o2::analysis::femto::decaykinematics

#endif // PWGCF_FEMTO_CORE_DECAYKINEMATICS_H_
