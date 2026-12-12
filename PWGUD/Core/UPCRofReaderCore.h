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

/// \file UPCRofReaderCore.h
/// \brief Framework-independent algorithms of the ITS-ROF-based UPC analysis of the upc-rof-skim derived data:
///        FIT activity of a BC, non-TOF vertex / pair time, accidental FT0 activity, the quiet-window test with its
///        accidental weight, and the luminosity-set layout. Shared by the offline reader macro and the analysis tasks.
/// \author Minjung Kim (CERN)

#ifndef PWGUD_CORE_UPCROFREADERCORE_H_
#define PWGUD_CORE_UPCROFREADERCORE_H_

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace o2::upc::rofreader
{
/// bunch spacing used to convert track / vertex times into BCs (ns)
constexpr double BCns = 24.95;

/// FT0 activity thresholds of a BC (as the veto list UPCRofs::vetoBCs: FT0A >= 150 or FT0C >= 50, in time)
struct FitThresholds {
  float ampA = 150.f;
  float ampC = 50.f;
  float maxTime = 30.f; // ns
};

/// FIT information of one BC (one UPCRofBCs row). Amplitudes are -1 when the detector has no entry.
struct BCFit {
  float a = -1, c = -1, v = -1; // FT0A, FT0C, FV0A sum amplitudes
  int trg = 0, flags = 0;       // FT0 trigger mask, UPCRofBCs::bcFlags
  float ta = 999, tc = 999;     // FT0A / FT0C time (ns)
  /// FT0 record with zero amplitude on both sides: the amplitude was lost, the activity is unknown
  [[nodiscard]] bool fitZero() const { return a == 0 && c == 0; }
  /// FT0 activity above the thresholds, or a lost amplitude (never "quiet")
  [[nodiscard]] bool ft0Active(const FitThresholds& t = {}) const
  {
    return (ta < t.maxTime && a >= t.ampA) || (tc < t.maxTime && c >= t.ampC) || fitZero();
  }
};

/// Error-weighted mean time of tracks (the non-TOF PV contributors of a vertex, or the legs of a pair), in ns from the ROF start.
/// A time error flagged as a range (UPCTracks::trkFlags bit 2) is the half width of a uniform distribution: sigma = res / sqrt(3).
struct TimeMean {
  double sw = 0., swt = 0.;
  void add(float t, float res, bool isRange)
  {
    const double s = isRange ? res / std::sqrt(3.) : res;
    if (s > 0) {
      sw += 1. / (s * s);
      swt += t / (s * s);
    }
  }
  [[nodiscard]] bool valid() const { return sw > 0; }
  [[nodiscard]] double mean() const { return valid() ? swt / sw : NAN; }
  [[nodiscard]] double err() const { return valid() ? 1. / std::sqrt(sw) : NAN; }
};

/// Accidental FT0 activity per BC position, measured in ROFs without any collision (stored, RCT, no vertex):
/// [0] colliding, [1] non-colliding BC positions inside the ROF.
struct AccidentalRate {
  std::array<double, 2> nAct = {0., 0.};
  std::array<double, 2> nPos = {0., 0.};
  void addActive(bool colliding) { nAct[colliding ? 0 : 1] += 1; }
  void addPosition(bool colliding) { nPos[colliding ? 0 : 1] += 1; }
  [[nodiscard]] double pc(double fallback) const { return nPos[0] > 0 ? nAct[0] / nPos[0] : fallback; }
  [[nodiscard]] double pn(double fallback) const { return nPos[1] > 0 ? nAct[1] / nPos[1] : fallback; }
};

/// Window rule of the quiet test
struct WindowRule {
  int tofHalf = 1;    // TOF-timed object: +-tofHalf around the TOF BC
  double nSigma = 3.; // otherwise: +-max(minHalf, nSigma * sigma) around the mean time (sigma: raw error, in BC)
  int minHalf = 3;
  int fallbackHalf = 6; // no time at all: +-fallbackHalf around the fallback BC
};

/// Centre (BC in ROF) and half width (BC) of the quiet window
struct Window {
  int ctr = 0;
  double half = 0.;
};

/// Window of an object with a TOF BC (hasTof), else with a mean time tMean +- tErr (ns from the ROF start), else around fallbackBC
inline Window quietWindow(bool hasTof, int tofBC, double tMean, double tErr, int fallbackBC, const WindowRule& r = {})
{
  if (hasTof) {
    return {.ctr = tofBC, .half = static_cast<double>(r.tofHalf)};
  }
  if (std::isfinite(tMean)) {
    return {.ctr = static_cast<int>(std::lround(tMean / BCns)), .half = std::max<double>(r.minHalf, r.nSigma * tErr / BCns)};
  }
  return {.ctr = fallbackBC, .half = static_cast<double>(r.fallbackHalf)};
}

/// Quiet test: no FT0-active BC at |BC - ctr| <= half. With clip, the window is first clipped to [-1, rofLength]: the collision BC
/// lies inside the ITS ROF of its tracks, so outside only accidental activity can appear (the +-1 keeps the FT0 echo at the ROF edge).
/// On success w = 1 / [(1 - pc)^(nColl - 1) (1 - pn)^nNonColl] over the (clipped) window positions, the object's own BC excluded.
/// rows: iterable of (bcInRof, BCFit) pairs; isColliding(j): BC j (in ROF) is a colliding BC.
template <typename Rows, typename IsColl>
bool quietTest(const Rows& rows, const IsColl& isColliding, const Window& win, bool clip, int rofLength, double pc, double pn, double& w,
               const FitThresholds& thr = {})
{
  w = 0.;
  const int h = static_cast<int>(std::floor(win.half + 1e-9));
  const int jLo = clip ? std::max(win.ctr - h, -1) : win.ctr - h;
  const int jHi = clip ? std::min(win.ctr + h, rofLength) : win.ctr + h;
  if (jLo > jHi) {
    return false; // window entirely outside the ROF: the time estimate is incompatible with the ROF
  }
  for (const auto& [j, bc] : rows) {
    if (j >= jLo && j <= jHi && bc.ft0Active(thr)) {
      return false;
    }
  }
  int nColl = 0;
  for (int j = jLo; j <= jHi; ++j) {
    nColl += isColliding(j) ? 1 : 0;
  }
  const int nNon = jHi - jLo + 1 - nColl;
  w = 1. / (std::pow(1. - pc, std::max(nColl - 1, 0)) * std::pow(1. - pn, nNon));
  return true;
}

/// Luminosity-set layout (per colliding bunch and time bin, counts of crossings)
namespace lumiset
{
constexpr int NBase = 9;                       // 3 k + c: c = 0 all ROFs, 1 UPC class (no std vertex), 2 empty; k = 0 all, 1 stored, 2 stored & FT0A max < cut
constexpr int NClean = 4;                      // clean add-back nMax = 2, 4, 6, no limit
constexpr int X = 15;                          // every colliding bunch of the RCT in-TF ROFs, ROF border included, no veto
constexpr int VetoUpcS = 16, VetoUpcSCut = 17; // FT0-vetoed crossings of the stored UPC-class ROFs (without / with FT0A max < cut)
constexpr int CleanAll = 18;                   // clean add-back without nContrib limit (18 stored, 19 stored & FT0A max < cut)
constexpr int FitZero = 20;                    // FIT zero-amplitude crossings of the stored UPC-class ROFs (20, 21)
constexpr int N = 22;
constexpr int NoLimit = 1 << 30;
constexpr std::array<int, NClean> CleanNMax = {2, 4, 6, NoLimit};
/// set index of the clean add-back i (nMax index), k (0 stored, 1 stored & FT0A max < cut)
constexpr int clean(int i, int k) { return i < 3 ? NBase + 2 * i + k : CleanAll + k; }
/// base sets 0-8 of an RCT, in-TF ROF
inline std::vector<int> base(bool stored, int nStd, int nUpc, float ft0AMax, float rofACut)
{
  std::vector<int> s;
  const std::array<bool, 3> cls = {true, nStd == 0, nStd == 0 && nUpc == 0};
  const std::array<bool, 3> kk = {true, stored, stored && ft0AMax < rofACut};
  for (int k = 0; k < 3; ++k) {
    for (int c = 0; c < 3; ++c) {
      if (kk[k] && cls[c]) {
        s.push_back(3 * k + c);
      }
    }
  }
  return s;
}
} // namespace lumiset

} // namespace o2::upc::rofreader

#endif // PWGUD_CORE_UPCROFREADERCORE_H_
