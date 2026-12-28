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
/// Overview
/// ========
/// The femto tables store composite candidates (V0s, cascades, kinks, charm hadrons) by their own kinematics
/// (pt, eta, phi, mass). The daughter momenta are needed only for a few things (close pair rejection, daughter
/// kinematics in QA, ...), so instead of storing them they are encoded in a few angles in the rest frame of the
/// mother, from which they can be reconstructed exactly (up to the float precision of the stored columns).
///
/// Counting degrees of freedom
/// ---------------------------
/// The daughters of a two-body decay M -> d1 d2 have 2 x 3 = 6 momentum components (their masses are fixed by the
/// mass hypotheses). The mother momentum (3 numbers) and the invariant mass M (1 number) are stored anyway, so two
/// numbers are missing. In the rest frame of M the daughters are back to back with a momentum q that is fixed by
/// the masses alone (see twoBodyMomentum), so the only freedom left is the direction of d1 in the rest frame:
/// two angles, (thetaStar, psiStar). d2 then follows from momentum conservation.
///
/// A three-body decay M -> d1 d2 d3 has 9 momentum components, i.e. five numbers in addition to the mother
/// momentum and mass: two Dalitz variables, which fix the size of the three momenta in the rest frame and the
/// angles between them (the shape of the momentum triangle), and three angles, which fix the orientation of
/// this triangle in space (see computeThreeBodyDecay).
///
/// Rest frame axes
/// ---------------
/// The angles are measured in a coordinate system built from the lab flight direction n = p(M) / |p(M)| of the
/// mother and the beam axis zBeam:
///   ez = n                                  (flight direction of the mother, "helicity axis")
///   ey = (zBeam x n) / |zBeam x n|          (normal to the plane spanned by the beam and the mother)
///   ex = ey x ez                            (in that plane, perpendicular to n)
/// In the lab spherical coordinates (theta, phi) of n, ez, ex and ey are the unit vectors along r, increasing theta
/// and increasing phi; this is also how they are computed (see detail::restFrameAxes), which keeps them well
/// defined for a mother along the beam axis as well.
///
/// The lab and the rest frame of M are related by a pure boost along n. Such a boost only changes the momentum
/// component (and the energy) along n and leaves the components perpendicular to n untouched, so the same three
/// unit vectors can be used as axes in both frames. Explicitly, with beta = |p(M)| / E(M) and gamma = E(M) / M,
/// a daughter with rest frame energy E* and momentum q at the angles (thetaStar, psiStar) has in the lab
///   p_x = q sin(thetaStar) cos(psiStar)      (unchanged by the boost)
///   p_y = q sin(thetaStar) sin(psiStar)      (unchanged by the boost)
///   p_z = gamma (q cos(thetaStar) + beta E*) (along the flight direction)
/// in the (ex, ey, ez) components.
///
/// The two angles are then the spherical coordinates of d1 in the rest frame:
///   thetaStar in [0, pi]:  polar angle of d1 w.r.t. ez, i.e. the usual helicity angle of the decay
///   psiStar in [0, 2pi):   azimuth of d1 around ez, measured from ex (towards ey)
/// For an unpolarised mother decaying isotropically, cos(thetaStar) and psiStar are uniformly distributed.
///
/// Cascades
/// --------
/// Cascades (Xi/Omega -> Lambda bachelor, Lambda -> p pi) are two chained two-body decays and are encoded in two
/// steps with the same scheme:
///   1. Xi/Omega -> bachelor Lambda: the bachelor angles in the cascade rest frame, with the cascade mass and the
///      PDG Lambda mass (the cascade invariant mass is computed with the PDG Lambda mass), give the bachelor and
///      the Lambda momentum.
///   2. Lambda -> pos neg: the Lambda mass (computed with the p/pi hypotheses of the daughters) and the angles of the
///      positive daughter in the Lambda rest frame (axes built from the Lambda momentum of step 1) give the momenta
///      of the Lambda daughters.
/// Only the 3-momentum of the Lambda is passed from step 1 to step 2, so using different Lambda masses in the two
/// steps is consistent: both steps conserve the 3-momentum exactly.
///
/// Trajectories
/// ------------
/// The second part of this file propagates charged daughters (helices in the solenoidal field) to fixed radii, as
/// needed for the close pair rejection; see angularPositionsAtRadii.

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
/// m2D1D2, m2D2D3: Dalitz variables; they fix |q1|, |q2|, |q3| and the angles between the daughters in the rest
///                 frame (the third invariant mass is not independent: m^2(d1 d2) + m^2(d2 d3) + m^2(d1 d3)
///                 = M^2 + m1^2 + m2^2 + m3^2). They carry the dynamics of the decay (e.g. resonant
///                 contributions such as Lc -> p K*0(-> K pi) show up as bands in the Dalitz plot)
/// thetaStar, psiStar: direction of d1 in the rest frame (same axes and same meaning as for two-body decays)
/// chiStar: rotation of the decay plane around the direction of d1, i.e. azimuth of d3 around d1, measured from the
///          direction of increasing thetaStar (see detail::directionFrame)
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
/// RotationY(theta), then RotationZ(phi).
///
/// Check by applying R = Rz(phi) Ry(theta) to the lab unit vectors:
///   R (0, 0, 1) = (sin(theta) cos(phi), sin(theta) sin(phi),  cos(theta)) = n                   = ez
///   R (1, 0, 0) = (cos(theta) cos(phi), cos(theta) sin(phi), -sin(theta)) = dn/dtheta           = ex
///   R (0, 1, 0) = (-sin(phi), cos(phi), 0)                                = (zBeam x n) / sin(theta) = ey
/// The columns of R are the rest frame axes in lab components, so R maps (ex, ey, ez) components to lab
/// components and R^-1 maps lab components to (ex, ey, ez) components. Unlike the cross product, R stays well
/// defined for a mother along the beam (theta = 0), where ex and ey are then fixed by the phi of the mother.
inline ROOT::Math::Rotation3D restFrameAxes(XYZVector const& mother)
{
  return ROOT::Math::RotationZ(mother.Phi()) * ROOT::Math::RotationY(mother.Theta());
}

/// rotation to the lab axes from the frame in which the direction (thetaStar, psiStar) of the rest frame axes is the z axis;
/// the x (y) axis of this frame points along increasing thetaStar (psiStar)
///
/// This is the same construction as restFrameAxes, applied one level deeper: Rz(psiStar) Ry(thetaStar) turns the
/// z axis into the direction (thetaStar, psiStar) in (ex, ey, ez) components, and axes turns those into lab
/// components. In three-body decays the d1 direction is the z axis of this frame, and the azimuth of d3 around it
/// (chiStar) is measured from its x axis.
inline ROOT::Math::Rotation3D directionFrame(ROOT::Math::Rotation3D const& axes, double thetaStar, double psiStar)
{
  return axes * ROOT::Math::RotationZ(psiStar) * ROOT::Math::RotationY(thetaStar);
}

/// boost from the mother rest frame to the lab
/// BoostToCM() is the velocity -p/E that brings the mother to rest; its inverse is the boost with velocity
/// +p/E = beta n, which takes a 4-vector at rest in M to the lab (both in lab axis components)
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
  return {.pt = static_cast<float>(RecoDecay::pt(p)), .eta = static_cast<float>(RecoDecay::eta(p)), .phi = static_cast<float>(RecoDecay::phi(p))};
}

/// momentum of the daughters in the rest frame of a mother with mass m decaying into masses m1 and m2
/// In the rest frame the daughters are back to back with equal |q|, and E1 + E2 = m. With E2^2 = q^2 + m2^2
/// = E1^2 - m1^2 + m2^2 this gives E1 = (m^2 + m1^2 - m2^2) / 2m and q = sqrt(E1^2 - m1^2)
/// (= sqrt(lambda(m^2, m1^2, m2^2)) / 2m with the Kallen function lambda). q depends on the masses only, so it is
/// not stored. Since m is the invariant mass computed with the same m1/m2 hypotheses, q is exactly the rest
/// frame momentum of the measured daughters (and never below threshold, up to rounding).
inline double twoBodyMomentum(double m, double m1, double m2)
{
  // energy of d1 in the rest frame: E1 = (m^2 + m1^2 - m2^2) / 2m
  return detail::momentum((m * m + m1 * m1 - m2 * m2) / (2. * m), m1);
}

/// rest frame angles of d1 (mass m1) for a two-body decay into d1 and d2, from the daughter momenta (lab frame)
/// Steps:
///   1. build the mother 4-vector P = p1 + p2 from the daughter 4-vectors (mass hypotheses m1, m2)
///   2. boost d1 into the rest frame of P (still in lab axis components)
///   3. rotate it into the rest frame axes (ex, ey, ez) with the inverse of restFrameAxes
///   4. read off its polar angle (thetaStar) and azimuth (psiStar, mapped to [0, 2pi))
/// Only the direction of d1 is kept: its size is q = twoBodyMomentum(M, m1, m2), and d2* = -d1*.
inline RestFrameAngles computeRestFrameAngles(Vec3 const& p1, Vec3 const& p2, double m1, double m2)
{
  const detail::PxPyPzMVector d1(p1[0], p1[1], p1[2], m1);
  const auto mother = d1 + detail::PxPyPzMVector(p2[0], p2[1], p2[2], m2);
  // d1 in the rest frame, expressed in the rest frame axes
  const detail::Polar3DVector d1Star(detail::restFrameAxes(mother.Vect()).Inverse()(ROOT::Math::Boost(mother.BoostToCM())(d1).Vect()));
  return {.thetaStar = static_cast<float>(d1Star.Theta()), .psiStar = static_cast<float>(RecoDecay::constrainAngle(d1Star.Phi()))};
}

/// invariant mass of two particles
inline double invariantMass(Vec3 const& p1, Vec3 const& p2, double m1, double m2)
{
  return RecoDecay::m(std::array{p1, p2}, std::array{m1, m2});
}

/// daughter momenta (lab frame) of a two-body decay, inverse of computeRestFrameAngles
/// Steps (the reverse of computeRestFrameAngles):
///   1. d1 in the rest frame: size q = twoBodyMomentum(mass, m1, m2), direction (thetaStar, psiStar) in the
///      (ex, ey, ez) axes
///   2. rotate it to lab axis components with restFrameAxes (still in the rest frame)
///   3. boost the 4-vector (q, E1*) to the lab with the mother velocity, see the explicit formulas in the file
///      documentation
///   4. d2 = p(M) - d1 from 3-momentum conservation in the lab
/// The energy of d2 is consistent automatically: the mother 4-vector has the stored invariant mass, which was
/// computed with the same mass hypotheses.
inline DaughterMomenta reconstructDaughters(Vec3 const& motherMomentum, double mass, double m1, double m2, double thetaStar, double psiStar)
{
  const detail::PxPyPzMVector mother(motherMomentum[0], motherMomentum[1], motherMomentum[2], mass);
  const detail::XYZVector d1Star(detail::restFrameAxes(mother.Vect())(detail::Polar3DVector(twoBodyMomentum(mass, m1, m2), thetaStar, psiStar)));
  const auto d1 = detail::boostToLab(mother)(detail::PxPyPzMVector(d1Star.X(), d1Star.Y(), d1Star.Z(), m1)).Vect();
  return {.first = detail::toVec3(d1), .second = detail::toVec3(mother.Vect() - d1)};
}

inline DaughterMomenta reconstructDaughters(double pt, double eta, double phi, double mass, double m1, double m2, double thetaStar, double psiStar)
{
  return reconstructDaughters(RecoDecayPtEtaPhi::pVector(pt, eta, phi), mass, m1, m2, thetaStar, psiStar);
}

/// Dalitz variables and decay plane orientation of a three-body decay, from the daughter momenta (lab frame)
/// In the rest frame of M the three momenta add up to zero, so they lie in a plane (the decay plane) and form a
/// closed triangle. The Dalitz variables fix the shape of the triangle (side lengths, see
/// reconstructThreeBodyDaughters), so only its orientation in space is left, which takes three angles (like
/// the Euler angles of a rigid body):
///   thetaStar, psiStar: direction of d1 in the rest frame axes, exactly as for a two-body decay
///   chiStar:            rotation of the triangle around the d1 direction, i.e. azimuth of d3 in the frame of
///                       detail::directionFrame, whose z axis is d1
/// d2 is not needed: it is fixed by d1 and d3 through momentum conservation.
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
/// Steps:
///   1. rest frame energies from the Dalitz variables. With P = (M, 0) in the rest frame,
///      m^2(d2 d3) = (P - p1)^2 = M^2 + m1^2 - 2 M E1, so E1 = (M^2 + m1^2 - m^2(d2 d3)) / 2M, likewise
///      E3 = (M^2 + m3^2 - m^2(d1 d2)) / 2M, and E2 = M - E1 - E3 from energy conservation
///   2. momenta q_i = sqrt(E_i^2 - m_i^2)
///   3. opening angle alpha between d1 and d3 from the closed triangle q1 + q2 + q3 = 0:
///      q2^2 = |q1 + q3|^2 = q1^2 + q3^2 + 2 q1 q3 cos(alpha)
///   4. place d1 along the z axis of detail::directionFrame (i.e. at (thetaStar, psiStar)) and d3 at polar angle
///      alpha and azimuth chiStar in that frame, then rotate both to lab axis components
///   5. boost d1 and d3 to the lab; d2 = p(M) - d1 - d3 from 3-momentum conservation
/// If q1 or q3 vanishes (edge of the Dalitz plot), alpha is undefined and irrelevant; cos(alpha) is set to 1. The
/// clamp only protects against rounding of the stored floats.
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
  return {.first = detail::toVec3(d1), .second = detail::toVec3(mother.Vect() - d1 - d3), .third = detail::toVec3(d3)};
}

/// daughter momenta (lab frame) of a cascade, two chained two-body decays (see the file documentation):
/// first Xi/Omega -> bachelor Lambda with the cascade mass and the PDG Lambda mass, then Lambda -> pos neg with the
/// reconstructed Lambda 3-momentum and the measured Lambda mass v0Mass
inline CascadeDaughterMomenta reconstructCascadeDaughters(double pt, double eta, double phi, double mass, double mBachelor, double thetaStar, double psiStar,
                                                          double v0Mass, double mPos, double mNeg, double v0ThetaStar, double v0PsiStar)
{
  const auto first = reconstructDaughters(pt, eta, phi, mass, mBachelor, o2::constants::physics::MassLambda, thetaStar, psiStar);
  const auto second = reconstructDaughters(first.second, v0Mass, mPos, mNeg, v0ThetaStar, v0PsiStar);
  return {.bachelor = first.first, .pos = second.first, .neg = second.second};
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
/// For a particle starting at the primary vertex phi is phi - asin(0.3 * B * R / (2 * signedPt)) (B in T, R in m, pt in
/// GeV/c), the usual phi*.
///
/// Physics: in a uniform field B along the beam axis the Lorentz force q v x B has no z component, so pt and pz are
/// constant and the particle moves on a helix: a circle in the transverse plane, with z rising linearly with the
/// path length s_T in the transverse plane, dz/ds_T = pz / pt = tan(lambda) = sinh(eta).
///   - radius of the circle: rho [m] = pt [GeV/c] / (0.2998 |q| B [T]) (|q| = 1, 0.2998 = c / 10^9 in m/s), i.e. with B
///     in kG and rho in cm: rho [cm] = pt [GeV/c] / (2.998e-4 |B [kG]|), where 2.998e-4 = |o2::constants::math::B2C|
///     (the exact constant matters: rounding it to 0.3 shifts phi by up to ~2e-3 rad for soft tracks at large radii)
///   - sense of rotation: a positive particle in a field along +z turns clockwise seen from +z (its azimuth
///     decreases); s = sign(signedPt * B) is +1 for clockwise and -1 for anticlockwise motion
///   - eta of the position (not of the momentum!) seen from the primary vertex: a point at transverse radius R and
///     height z has eta = asinh(z / R)
/// Three cases are handled:
///   - B = 0: straight line from the starting point
///   - start at the primary vertex: the circle passes through the origin, and the closed form phi* is used
///   - start displaced (decay daughters): general intersection of the circle with the cylinder of radius R
/// Only the first crossing after the starting point counts; a starting point outside the radius (decay outside)
/// gives an invalid position, even if a curling track could come back to the radius.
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
    // straight line: solve |start + t * u| = radius for t > 0, i.e. t^2 + 2 b t + r0^2 - radius^2 = 0 with b = start . u;
    // for r0 < radius the roots have opposite signs, the positive one is the crossing in flight direction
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

  // radius of curvature in cm (pt in GeV/c, magField in kG); the momentum turns clockwise (seen from +z) for s > 0
  const double rho = pt / (std::abs(o2::constants::math::B2C) * std::abs(magField));
  const double s = (trajectory.signedPt * magField > 0.f) ? 1. : -1.;

  if (r0 == 0.) {
    // starting at the primary vertex: after turning by the angle a, the chord to the position has length 2 rho sin(a / 2)
    // and points along phi0 - s * a / 2 (the chord bisects the turning angle, as for any circular arc). The chord is
    // the position vector, so the radius is reached at sin(a / 2) = radius / (2 rho); no solution means the track
    // curls up before (2 rho < radius, i.e. pt too low to reach the radius). The transverse path length is rho * a.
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
  // The centre lies at distance rho perpendicular to the momentum, to the right (left) of it for clockwise (anticlockwise)
  // motion: c = start + rhoSigned * (sin(phi0), -cos(phi0)). A point on the circle where the momentum has azimuth phi is
  // c - rhoSigned * (sin(phi), -cos(phi)), which gives back the start at phi = phi0.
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
    // (square it: c^2 + rho^2 - 2 rhoSigned c (cos(beta) sin(phi) - sin(beta) cos(phi)) = radius^2, with c = |c| (cos, sin)(beta))
    const double a = (c * c + rho * rho - radius * radius) / (2. * rhoSigned * c);
    if (std::abs(a) > 1.) {
      continue; // the circle does not reach the radius
    }
    // two crossings, take the one reached first (smallest positive turning angle; the start lies inside the radius)
    // phi = beta + asin(a) or phi = beta + pi - asin(a); the turning angle to reach phi is s * (phi0 - phi), mapped to [0, 2pi)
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
  return AngularPosition{.phi = positions.phi[0], .eta = positions.eta[0]};
}

} // namespace o2::analysis::femto::decaykinematics

#endif // PWGCF_FEMTO_CORE_DECAYKINEMATICS_H_
