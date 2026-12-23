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

/// \file ItsMatchPairGeometry.h
/// \brief Geometry of e+e- pairs built from TPC tracks for photons that convert beyond the ITS.
///        A wrong ITS match bends the fitted track, so each leg is described by its position and
///        direction at a reference radius inside the TPC and by the curvature of the TPC-only momentum.
///        No dependence on O2: the header is tested stand-alone against the ROOT macro it was ported from.
/// \author Stefanie Mrozinski, stefanie.mrozinski@cern.ch

#ifndef PWGEM_PHOTONMESON_UTILS_ITSMATCHPAIRGEOMETRY_H_
#define PWGEM_PHOTONMESON_UTILS_ITSMATCHPAIRGEOMETRY_H_

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <vector>

namespace o2::pwgem::photonmeson::itsmatch
{
constexpr double B2C = 0.000299792458; // GeV/c per (kG cm)
constexpr double Pi = 3.14159265358979323846;
constexpr float NoSeparation = 999.f; // returned when no radius could be compared
// radii in cm, as the pair-merging radii of photonhbt
constexpr std::array<float, 17> SeparationRadii = {85.f, 95.f, 105.f, 115.f, 125.f, 135.f, 145.f, 155.f, 165.f, 175.f, 185.f, 195.f, 205.f, 215.f, 225.f, 235.f, 245.f};

/// ITS content of a leg
enum ItsKind : uint8_t {
  NoIts = 0,         // TPC only
  Afterburner = 1,   // ITS hits attached by the afterburner
  StandardOuter = 2, // matched to an ITS track without inner-barrel hit
  StandardInner = 3, // matched to an ITS track with an inner-barrel hit
  BothLegsIts = 4    // photon class only: both legs have ITS hits
};
constexpr int NPhotonClasses = 5;

/// Kind of a photon candidate in photon pairs
enum PairKind : uint8_t {
  CleanStored = 0,    // no ITS leg, stored V0 with these two tracks
  CleanNotStored = 1, // no ITS leg, no stored V0
  AfterburnerLeg = 2, // one leg with ITS hits from the afterburner
  ItsTrackLeg = 3,    // one leg matched to an ITS track
  NoPairKind = 255    // both legs with ITS hits: not used in pairs
};
constexpr int NPairKinds = 4;
constexpr int NPairKindCombinations = 10; // unordered pairs of the four kinds
constexpr int NPairTruths = 4;            // MC truth of a pair: two true photons, one true photon twice, electrons of two photons involved, other

/// One electron candidate as a circle in the transverse plane
struct Leg {
  double gx = 0., gy = 0.; // global position at the reference radius (cm)
  double phi = 0.;         // direction at the reference radius
  double curv = 0.;        // signed curvature (1/cm), TPC-only momentum
  double cx = 0., cy = 0.; // circle centre (cm)
  double rad = 0.;         // circle radius (cm)
  float pt = 0.f;          // transverse momentum from the circle radius (GeV/c)
  float tgl = 0.f;
  float z = 0.f;    // z at the reference radius (cm)
  float time = 0.f; // track time relative to the start of the data frame (ns)
  float nSigmaEl = 0.f;
  int32_t trackId = -1;
  int32_t collisionId = -1;
  int32_t mcLabel = -1;
  int8_t sign = 0;
  uint8_t itsKind = NoIts;
};

/// Geometry of a plus-minus pair
struct PairGeo {
  float touch = 0.f;    // distance of the two circles, 0 = they touch (cm)
  float pointing = 0.f; // angle between the pair direction and the position vector at the touching point
  float radius = 0.f;   // conversion radius (cm)
  float x = 0.f, y = 0.f, z = 0.f;
  float dz = 0.f; // z difference of the two legs at the touching point (cm)
};

/// Photon candidate
struct Photon {
  float px = 0.f, py = 0.f, pz = 0.f;
  float radius = 0.f, x = 0.f, y = 0.f, z = 0.f;
  float time = 0.f;
  Leg pos, neg;
  int32_t collisionId = -1;
  uint8_t kind = NoIts;  // photon class: no ITS leg, the ITS content of the one ITS leg, or both legs with ITS
  int8_t truth = -1;     // -1 no MC, 0 other, 1 true photon, 2 electrons of two photons
  int32_t mcPhoton = -1; // MC: index of the photon both legs come from (truth 1)
  bool hasV0 = false;
  bool isTag = false;
  bool isRotated = false;
};

/// Pair of photons
struct PairKin {
  float qinv = 0.f;
  float qoutAbs = 0.f; // |q_out| in the LCMS
  float kt = 0.f;
};

inline double wrapAngle(double a)
{
  while (a > Pi) {
    a -= 2. * Pi;
  }
  while (a < -Pi) {
    a += 2. * Pi;
  }
  return a;
}

/// Outgoing crossing of the circle (cx, cy, rad, curv) with the radius r. Returns false if the circle does not reach r.
inline bool crossAt(double cx, double cy, double rad, double curv, double r, double& x, double& y, double& dir)
{
  const double dist = std::hypot(cx, cy);
  if (r > dist + rad || r < std::fabs(dist - rad) || dist <= 0.) {
    return false;
  }
  const double base = std::atan2(cy, cx);
  const double cosA = (r * r + dist * dist - rad * rad) / (2. * r * dist);
  const double da = std::acos(std::max(-1., std::min(1., cosA)));
  const double side = curv > 0. ? 1. : -1.;
  bool found = false;
  for (int i = -1; i < 2; i += 2) { // o2-linter: disable=magic-number (the two crossing points)
    const double a = base + i * da;
    const double xi = r * std::cos(a), yi = r * std::sin(a);
    const double d = std::atan2(yi - cy, xi - cx) + side * Pi / 2.;
    if (xi * std::cos(d) + yi * std::sin(d) > 0.) { // moving outwards
      x = xi;
      y = yi;
      dir = d;
      found = true;
    }
  }
  return found;
}

/// Leg from the stored track parameters. Position and direction are taken at the radius rRef, the curvature from the
/// TPC-only momentum tpcInnerParam. bzKG is the signed field in kG. Returns false if the track does not reach rRef.
inline bool makeLeg(float x, float alpha, float y, float z, float snp, float tgl, float signed1Pt, float tpcInnerParam, float bzKG, float rRef, Leg& out)
{
  if (signed1Pt == 0.f || bzKG == 0.f) {
    return false;
  }
  const double ca = std::cos(alpha), sa = std::sin(alpha);
  const double gx0 = x * ca - y * sa, gy0 = x * sa + y * ca;
  const double phi0 = alpha + std::asin(std::max(-0.9999f, std::min(0.9999f, snp)));
  const double k0 = -B2C * bzKG * signed1Pt;
  const double r0 = 1. / std::fabs(k0);
  const double cx0 = gx0 - std::sin(phi0) / k0, cy0 = gy0 + std::cos(phi0) / k0;
  double gx = 0., gy = 0., dir = 0.;
  if (!crossAt(cx0, cy0, r0, k0, rRef, gx, gy, dir)) {
    return false;
  }
  out.gx = gx;
  out.gy = gy;
  out.phi = dir;
  out.z = static_cast<float>(z + tgl * wrapAngle(dir - phi0) / k0);
  out.tgl = tgl;
  out.sign = signed1Pt > 0.f ? 1 : -1;
  double k = k0;
  if (tpcInnerParam > 0.f) {
    const double ptFit = 1. / std::fabs(signed1Pt);
    k = k0 * ptFit / (tpcInnerParam / std::sqrt(1. + static_cast<double>(tgl) * tgl));
  }
  out.curv = k;
  out.rad = 1. / std::fabs(k);
  out.cx = gx - std::sin(dir) / k;
  out.cy = gy + std::cos(dir) / k;
  out.pt = static_cast<float>(B2C * std::fabs(bzKG) * out.rad);
  return true;
}

/// Direction of the leg at the point of its circle closest to (x, y)
inline double dirAt(const Leg& l, double x, double y)
{
  return std::atan2(y - l.cy, x - l.cx) + (l.curv > 0. ? 1. : -1.) * Pi / 2.;
}

/// z of the leg at the point of its circle closest to (x, y)
inline double zAt(const Leg& l, double x, double y)
{
  return l.z + l.tgl * wrapAngle(dirAt(l, x, y) - l.phi) / l.curv;
}

/// Geometry of a pair in the transverse plane: the point between the two circles on the line of their centres
inline PairGeo pairGeo(const Leg& a, const Leg& b)
{
  PairGeo g;
  const double dx = b.cx - a.cx, dy = b.cy - a.cy;
  const double dist = std::hypot(dx, dy);
  if (dist <= 0.) {
    g.touch = NoSeparation;
    return g;
  }
  const double d = dist - a.rad - b.rad;
  const double s = a.rad + 0.5 * d;
  const double x = a.cx + dx / dist * s, y = a.cy + dy / dist * s;
  const double za = zAt(a, x, y), zb = zAt(b, x, y);
  g.touch = static_cast<float>(d);
  g.x = static_cast<float>(x);
  g.y = static_cast<float>(y);
  g.radius = static_cast<float>(std::hypot(x, y));
  g.pointing = static_cast<float>(wrapAngle(dirAt(a, x, y) - std::atan2(y, x)));
  g.dz = static_cast<float>(za - zb);
  g.z = static_cast<float>(0.5 * (za + zb));
  return g;
}

/// Rotation of a leg around the beam axis (background from sector rotations)
inline void rotateLeg(Leg& l, double angle)
{
  const double c = std::cos(angle), s = std::sin(angle);
  const double gx = c * l.gx - s * l.gy, gy = s * l.gx + c * l.gy;
  const double cx = c * l.cx - s * l.cy, cy = s * l.cx + c * l.cy;
  l.gx = gx;
  l.gy = gy;
  l.cx = cx;
  l.cy = cy;
  l.phi += angle;
}

/// Class of a photon candidate: NoIts, the ITS content of its one ITS leg, or BothLegsIts
inline uint8_t photonClass(const Leg& pos, const Leg& neg)
{
  if (pos.itsKind != NoIts && neg.itsKind != NoIts) {
    return BothLegsIts;
  }
  return std::max(pos.itsKind, neg.itsKind);
}

/// Photon from two legs. The momentum is the sum of the leg momenta, each taken along its circle at the touching point.
inline Photon makePhoton(const Leg& pos, const Leg& neg, const PairGeo& g)
{
  Photon p;
  const double dp = dirAt(pos, g.x, g.y), dn = dirAt(neg, g.x, g.y);
  p.px = static_cast<float>(pos.pt * std::cos(dp) + neg.pt * std::cos(dn));
  p.py = static_cast<float>(pos.pt * std::sin(dp) + neg.pt * std::sin(dn));
  p.pz = pos.pt * pos.tgl + neg.pt * neg.tgl;
  p.radius = g.radius;
  p.x = g.x;
  p.y = g.y;
  p.z = g.z;
  p.time = 0.5f * (pos.time + neg.time);
  p.pos = pos;
  p.neg = neg;
  p.kind = photonClass(pos, neg);
  return p;
}

/// Q_inv, |q_out| in the LCMS and k_T of two photons (massless). The boost along z leaves q_out unchanged.
inline PairKin pairKin(const Photon& a, const Photon& b)
{
  PairKin k;
  const double ea = std::sqrt(static_cast<double>(a.px) * a.px + static_cast<double>(a.py) * a.py + static_cast<double>(a.pz) * a.pz);
  const double eb = std::sqrt(static_cast<double>(b.px) * b.px + static_cast<double>(b.py) * b.py + static_cast<double>(b.pz) * b.pz);
  const double dot = static_cast<double>(a.px) * b.px + static_cast<double>(a.py) * b.py + static_cast<double>(a.pz) * b.pz;
  k.qinv = static_cast<float>(std::sqrt(std::max(0., 2. * (ea * eb - dot))));
  const double sx = static_cast<double>(a.px) + b.px, sy = static_cast<double>(a.py) + b.py;
  const double st = std::hypot(sx, sy);
  k.kt = static_cast<float>(0.5 * st);
  if (st > 0.) {
    k.qoutAbs = static_cast<float>(std::fabs(((static_cast<double>(a.px) - b.px) * sx + (static_cast<double>(a.py) - b.py) * sy) / st));
  }
  return k;
}

/// Kind of a photon candidate in pairs, from its ITS content and the stored-V0 flag
inline uint8_t pairKind(const Photon& p)
{
  switch (p.kind) {
    case NoIts:
      return p.hasV0 ? CleanStored : CleanNotStored;
    case Afterburner:
      return AfterburnerLeg;
    case StandardOuter:
    case StandardInner:
      return ItsTrackLeg;
    default:
      return NoPairKind;
  }
}

/// Index 0..9 of the unordered pair of two kinds: (0,0) (0,1) (0,2) (0,3) (1,1) (1,2) (1,3) (2,2) (2,3) (3,3)
inline int pairKindIndex(uint8_t a, uint8_t b)
{
  const int lo = std::min(a, b), hi = std::max(a, b);
  return lo * NPairKinds - lo * (lo - 1) / 2 + (hi - lo);
}

/// True if two candidates of the same data frame use the same track as positive or as negative leg
inline bool shareLeg(const Photon& a, const Photon& b)
{
  return a.pos.trackId == b.pos.trackId || a.neg.trackId == b.neg.trackId;
}

/// Smallest distance of the same-sign legs of two photons over the TPC radii of SeparationRadii (r-phi chord and z
/// combined). Radii where the two legs are on opposite sides in z are skipped. NoSeparation if nothing could be compared.
inline float legSeparation(const Photon& a, const Photon& b)
{
  float dMin = NoSeparation;
  const std::array<const Leg*, 2> la{&a.pos, &a.neg};
  const std::array<const Leg*, 2> lb{&b.pos, &b.neg};
  for (int i = 0; i < 2; ++i) { // o2-linter: disable=magic-number (two same-sign leg pairs)
    for (const float r : SeparationRadii) {
      double x1 = 0., y1 = 0., d1 = 0., x2 = 0., y2 = 0., d2 = 0.;
      if (!crossAt(la[i]->cx, la[i]->cy, la[i]->rad, la[i]->curv, r, x1, y1, d1) || !crossAt(lb[i]->cx, lb[i]->cy, lb[i]->rad, lb[i]->curv, r, x2, y2, d2)) {
        continue;
      }
      const double z1 = la[i]->z + la[i]->tgl * wrapAngle(d1 - la[i]->phi) / la[i]->curv;
      const double z2 = lb[i]->z + lb[i]->tgl * wrapAngle(d2 - lb[i]->phi) / lb[i]->curv;
      if (z1 * z2 < 0.) {
        continue;
      }
      dMin = std::min(dMin, static_cast<float>(std::hypot(std::hypot(x1 - x2, y1 - y2), z1 - z2)));
    }
  }
  return dMin;
}

/// One candidate in the competition for its two legs
struct LegClaim {
  uint32_t pos = 0, neg = 0; // indices of the positive and of the negative leg
  float quality = 0.f;       // smaller is better
  uint8_t sample = 0;        // 0 real, 1, 2, ... one rotation of the negative leg each
  bool kept = false;
};

/// Quality of a candidate: its three cut variables in units of their widths for true photons, summed in quadrature
inline float candidateQuality(float touch, float pointing, float dTgl, float widthTouch, float widthPointing, float widthDTgl)
{
  const float t = touch / widthTouch, p = pointing / widthPointing, d = dTgl / widthDTgl;
  return t * t + p * p + d * d;
}

/// A leg belongs to one candidate only. Two photons close to each other also give two candidates made of the positron
/// of the one and the electron of the other, and the rotated sample does not describe pairs of those.
/// The candidates are taken in the order of their quality. A real candidate is kept if no better real candidate has one
/// of its legs. A rotated candidate stands for an unrelated pair of tracks in the real sample, so it is kept under the
/// same condition: no better real candidate has one of its legs. It takes no leg away from any other candidate.
inline void oneCandidatePerLeg(std::vector<LegClaim>& claims, size_t nPos, size_t nNeg)
{
  std::vector<uint32_t> order(claims.size());
  std::iota(order.begin(), order.end(), 0u);
  std::sort(order.begin(), order.end(), [&claims](uint32_t i, uint32_t j) {
    const auto& a = claims[i];
    const auto& b = claims[j];
    if (a.quality != b.quality) {
      return a.quality < b.quality;
    }
    if (a.pos != b.pos) {
      return a.pos < b.pos;
    }
    if (a.neg != b.neg) {
      return a.neg < b.neg;
    }
    return a.sample < b.sample;
  });
  std::vector<uint8_t> taken(nPos + nNeg, 0); // leg already in a kept real candidate
  for (const auto i : order) {
    auto& c = claims[i];
    const size_t iPos = c.pos, iNeg = nPos + c.neg;
    c.kept = taken[iPos] == 0 && taken[iNeg] == 0;
    if (c.kept && c.sample == 0) {
      taken[iPos] = 1;
      taken[iNeg] = 1;
    }
  }
}
} // namespace o2::pwgem::photonmeson::itsmatch

#endif // PWGEM_PHOTONMESON_UTILS_ITSMATCHPAIRGEOMETRY_H_
