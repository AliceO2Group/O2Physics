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

/// \file UPCRofCandHelpers.h
/// \brief Helpers shared by the candidate producers that run on the upc-rof-skim derived data (UPCRofTables.h), e.g. the two-track
///        and the charm producers: per-run conditions (Bz, beam line), colliding bunches, the per-data-frame grouping by ROF with the
///        accidental FT0 activity, track selection and propagation to the beam line, the candidate time / BC, and the rows of the
///        ROF / ROF-BC context tables (same column layout for every producer).
/// \author Minjung Kim (CERN)

#ifndef PWGUD_CORE_UPCROFCANDHELPERS_H_
#define PWGUD_CORE_UPCROFCANDHELPERS_H_

#include "PWGUD/Core/UPCRofReaderCore.h"
#include "PWGUD/DataModel/UPCRofTables.h"

#include <CommonConstants/LHCConstants.h>
#include <DataFormatsCalibration/MeanVertexObject.h>
#include <DataFormatsParameters/GRPMagField.h>
#include <Framework/DataTypes.h>
#include <Framework/Logger.h>
#include <ReconstructionDataFormats/DCA.h>
#include <ReconstructionDataFormats/Track.h>
#include <ReconstructionDataFormats/Vertex.h>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <map>
#include <utility>
#include <vector>

namespace o2::upc::rofcand
{
namespace core = o2::upc::rofreader;

constexpr int NBC = o2::constants::lhc::LHCMaxBunches;
constexpr int DefaultRofLength = 594;
constexpr int BCRowOffset = 64; // UPCRofBCs rows cover the ROF +- W (W = 10): position j is stored at j + BCRowOffset

// ---------------------------------------------------------------- small utilities

/// keeps the leading mantissa bits of a float (as the AO2D truncation); bits >= 23 keeps the value
inline float truncateMantissa(float x, int bits)
{
  if (!std::isfinite(x) || bits >= 23) {
    return x;
  }
  auto u = std::bit_cast<uint32_t>(x);
  u &= ~((1u << (23 - bits)) - 1u);
  return std::bit_cast<float>(u);
}

/// TPC nsigma in units of 0.1, saturated
inline int8_t packNSigma(float n)
{
  const int64_t v = std::lround(n * 10.f);
  return static_cast<int8_t>(std::clamp<int64_t>(v, -127, 127));
}

/// deterministic uniform number in [0, 1) of (a, b, salt): prescale / sampling decisions that do not depend on the job splitting
inline double hashUniform(uint64_t a, uint64_t b, uint64_t salt)
{
  uint64_t z = a * 0x9E3779B97F4A7C15ULL + b * 0xBF58476D1CE4E5B9ULL + salt * 0x94D049BB133111EBULL + 0x2545F4914F6CDD1DULL;
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  z ^= z >> 31;
  return static_cast<double>(z >> 11) * 0x1.0p-53;
}

// ---------------------------------------------------------------- per-run conditions

/// Bz and beam-line position per run from the CCDB (cached); ccdb: anything with operator-> to a BasicCCDBManager (e.g. the Service)
class RunConditions
{
 public:
  template <typename Ccdb>
  float bz(Ccdb& ccdb, int run)
  {
    auto it = mBz.find(run);
    if (it != mBz.end()) {
      return it->second;
    }
    auto* grp = ccdb->template getForRun<o2::parameters::GRPMagField>("GLO/Config/GRPMagField", run);
    const float b = grp ? grp->getNominalL3Field() : 0.f;
    if (!grp) {
      LOGF(error, "UPCRofCandHelpers: no GRPMagField for run %d", run);
    }
    mBz[run] = b;
    return b;
  }

  /// the GRPMagField object of the run (cached), nullptr if missing
  template <typename Ccdb>
  const o2::parameters::GRPMagField* grpMag(Ccdb& ccdb, int run)
  {
    auto it = mGrp.find(run);
    if (it != mGrp.end()) {
      return it->second;
    }
    return mGrp[run] = ccdb->template getForRun<o2::parameters::GRPMagField>("GLO/Config/GRPMagField", run);
  }

  /// the MeanVertexObject of the run (cached), nullptr if missing
  template <typename Ccdb>
  const o2::dataformats::MeanVertexObject* meanVertex(Ccdb& ccdb, int run)
  {
    auto it = mMv.find(run);
    if (it != mMv.end()) {
      return it->second;
    }
    return mMv[run] = ccdb->template getForRun<o2::dataformats::MeanVertexObject>("GLO/Calib/MeanVertex", run);
  }

  /// x, y, z of the mean vertex, [3] = 1 if found
  template <typename Ccdb>
  const std::array<float, 4>& beam(Ccdb& ccdb, int run)
  {
    auto it = mBeam.find(run);
    if (it != mBeam.end()) {
      return it->second;
    }
    auto* mv = ccdb->template getForRun<o2::dataformats::MeanVertexObject>("GLO/Calib/MeanVertex", run);
    std::array<float, 4> b = {0.f, 0.f, 0.f, 0.f};
    if (mv) {
      b = {mv->getX(), mv->getY(), mv->getZ(), 1.f};
    } else {
      LOGF(error, "UPCRofCandHelpers: no MeanVertex for run %d, beam line at (0, 0)", run);
    }
    return mBeam[run] = b;
  }

 private:
  std::map<int, float> mBz;
  std::map<int, std::array<float, 4>> mBeam;
  std::map<int, const o2::parameters::GRPMagField*> mGrp;
  std::map<int, const o2::dataformats::MeanVertexObject*> mMv;
};

/// colliding bunches per run, filled from UPCLumiBunches
class CollidingMask
{
 public:
  void add(int run, int bcInOrbit)
  {
    auto& m = mMask[run];
    if (m.empty()) {
      m.assign(NBC, 0);
    }
    m[bcInOrbit] = 1;
  }
  template <typename Lumis>
  void fill(const Lumis& lumis)
  {
    for (const auto& l : lumis) {
      add(l.runNumber(), l.bcInOrbit());
    }
  }
  /// functor isColliding(j) for the BC j (in ROF) of the ROF starting at rofBC; false for an unknown run
  [[nodiscard]] auto forRof(int run, uint64_t rofBC) const
  {
    auto it = mMask.find(run);
    const std::vector<char>* m = it == mMask.end() ? nullptr : &it->second;
    return [m, rofBC](int j) {
      if (!m) {
        return false;
      }
      const int64_t b = ((static_cast<int64_t>(rofBC % NBC) + j) % NBC + NBC) % NBC;
      return (*m)[b] != 0;
    };
  }

 private:
  std::map<int, std::vector<char>> mMask;
};

// ---------------------------------------------------------------- per data frame

/// grouping of the skim rows of one data frame by ROF
struct DFContext {
  int nRof = 0;
  int rofLength = DefaultRofLength;
  std::vector<std::vector<std::pair<int, core::BCFit>>> bcFit; // per ROF: (bcInRof, FIT)
  std::vector<std::vector<int>> bcRows;                        // per ROF: UPCRofBCs rows, parallel to bcFit
  std::vector<std::vector<int>> rofVtx, rofTrk;                // per ROF: UPCVtxs / UPCTracks rows
  std::vector<core::TimeMean> vtxNoTof;                        // per vertex: mean time of the non-TOF PV contributors

  /// ROF length: rofLengthCfg > 0, else the smallest rofBC step of consecutive ROFs of a TF, fallback DefaultRofLength
  template <typename Rofs>
  static int deriveRofLength(const Rofs& rofs, int rofLengthCfg)
  {
    if (rofLengthCfg > 0) {
      return rofLengthCfg;
    }
    int64_t best = 0;
    uint64_t prevBC = 0;
    uint32_t prevTf = 0;
    bool first = true;
    for (const auto& r : rofs) {
      if (!first && r.tfId() == prevTf && r.rofBC() > prevBC) {
        const auto d = static_cast<int64_t>(r.rofBC() - prevBC);
        best = best == 0 ? d : std::min(best, d);
      }
      prevBC = r.rofBC();
      prevTf = r.tfId();
      first = false;
    }
    return best > 0 && best < NBC ? static_cast<int>(best) : DefaultRofLength;
  }

  template <typename Rofs, typename RofBCs, typename Vtxs, typename Tracks>
  void build(const Rofs& rofs, const RofBCs& rofBCs, const Vtxs& vtxs, const Tracks& tracks, int rofLengthCfg)
  {
    nRof = rofs.size();
    rofLength = deriveRofLength(rofs, rofLengthCfg);
    bcFit.assign(nRof, {});
    bcRows.assign(nRof, {});
    rofVtx.assign(nRof, {});
    rofTrk.assign(nRof, {});
    vtxNoTof.assign(vtxs.size(), {});
    int row = -1;
    for (const auto& b : rofBCs) {
      ++row; // UPCRofBCs has no index column
      const int r = b.upcRofId();
      if (r < 0 || r >= nRof) {
        continue;
      }
      core::BCFit f;
      f.a = b.ft0AAmp();
      f.c = b.ft0CAmp();
      f.v = b.fv0AAmp();
      f.trg = b.ft0TriggerMask();
      f.flags = b.bcFlags();
      f.ta = b.ft0ATime();
      f.tc = b.ft0CTime();
      bcFit[r].emplace_back(b.bcInRof(), f);
      bcRows[r].push_back(row);
    }
    for (const auto& v : vtxs) {
      const int r = v.upcRofId();
      if (r >= 0 && r < nRof) {
        rofVtx[r].push_back(v.globalIndex());
      }
    }
    for (const auto& t : tracks) {
      const int r = t.upcRofId();
      if (r >= 0 && r < nRof) {
        rofTrk[r].push_back(t.globalIndex());
      }
      const int iv = t.upcVertexId();
      if (iv >= 0 && iv < vtxs.size() && (t.trkFlags() & o2::aod::upctrk::kTrkPVContributor) != 0 && (t.detectorMap() & o2::aod::track::TOF) == 0) {
        vtxNoTof[iv].add(t.timeInRof(), t.timeRes(), (t.trkFlags() & o2::aod::upctrk::kTrkTimeRange) != 0);
      }
    }
  }

  /// BC j (in ROF) inside the ROF border margins
  [[nodiscard]] bool inside(int j, int startMargin, int endMargin) const { return j > startMargin && j < rofLength - endMargin; }
};

/// Beam position (x, y, cm) from the vertices of a data frame: median of the vertices with at least ncMin contributors; false if
/// fewer than minN such vertices. Preferred to the CCDB MeanVertex: the online MeanVertex objects need not match the vertex frame
/// of the reconstruction pass (LHC26ak apass1, run 572227: CCDB (-0.039, 0.001) cm, vertices (-0.006, -0.181) cm).
template <typename Vtxs>
bool beamFromVertices(const Vtxs& vtxs, int ncMin, int minN, std::array<float, 2>& xy)
{
  std::vector<float> x, y;
  for (const auto& v : vtxs) {
    if (v.numContrib() >= ncMin) {
      x.push_back(v.posX());
      y.push_back(v.posY());
    }
  }
  if (static_cast<int>(x.size()) < minN) {
    return false;
  }
  auto median = [](std::vector<float>& a) {
    const size_t h = a.size() / 2;
    std::nth_element(a.begin(), a.begin() + h, a.end());
    float m = a[h];
    if (a.size() % 2 == 0) {
      m = 0.5f * (m + *std::max_element(a.begin(), a.begin() + h));
    }
    return m;
  };
  xy = {median(x), median(y)};
  return true;
}

/// BC rows of one ROF by position j (bcInRof), from -BCRowOffset to rofLength + BCRowOffset
class RofBCLookup
{
 public:
  RofBCLookup(const DFContext& ctx, int r) : mFit(&ctx.bcFit[r]), mRows(&ctx.bcRows[r]), mAt(ctx.rofLength + 2 * BCRowOffset, -1)
  {
    for (size_t k = 0; k < mFit->size(); ++k) {
      const int j = (*mFit)[k].first + BCRowOffset;
      if (j >= 0 && j < static_cast<int>(mAt.size())) {
        mAt[j] = static_cast<int>(k);
      }
    }
  }
  /// FIT of BC j, nullptr without a row
  [[nodiscard]] const core::BCFit* fit(int j) const
  {
    const int k = slot(j);
    return k >= 0 ? &(*mFit)[k].second : nullptr;
  }
  /// UPCRofBCs row of BC j, -1 without a row
  [[nodiscard]] int row(int j) const
  {
    const int k = slot(j);
    return k >= 0 ? (*mRows)[k] : -1;
  }

 private:
  [[nodiscard]] int slot(int j) const
  {
    const int k = j + BCRowOffset;
    return (k >= 0 && k < static_cast<int>(mAt.size())) ? mAt[k] : -1;
  }
  const std::vector<std::pair<int, core::BCFit>>* mFit; // not owned: the data frame context outlives the lookup
  const std::vector<int>* mRows;
  std::vector<int> mAt;
};

/// categories of the per-position callback of measureAccidental
enum AccidCategory {
  kAccFT0Active = 0,
  kAccPosition,
  kAccZNA,
  kAccZNC,
  kAccZNAC,
  kAccFitZero,
  kAccNoFitRecord
};

/// Accidental FT0 activity per BC position, measured in the stored RCT ROFs without vertices. For every position of these ROFs
/// onPos(category, colliding, bcRow) is called once per matching category (bcRow: UPCRofBCs row, -1 without a row).
template <typename Rofs, typename OnPos>
core::AccidentalRate measureAccidental(const Rofs& rofs, const DFContext& ctx, const CollidingMask& coll, const OnPos& onPos)
{
  core::AccidentalRate accid;
  for (int r = 0; r < ctx.nRof; ++r) {
    const auto x = rofs.iteratorAt(r);
    if ((x.rofFlags() & o2::aod::upcrof::kRofGood) != o2::aod::upcrof::kRofGood || x.nVtxStd() != 0 || x.nVtxUpc() != 0) {
      continue;
    }
    const auto isColl = coll.forRof(x.runNumber(), x.rofBC());
    const RofBCLookup bcs(ctx, r);
    for (int j = 0; j < ctx.rofLength; ++j) {
      const bool c = isColl(j);
      accid.addPosition(c);
      onPos(kAccPosition, c, -1);
      const auto* f = bcs.fit(j);
      if (!f) {
        onPos(kAccNoFitRecord, c, -1);
        continue;
      }
      const int row = bcs.row(j);
      if (f->ft0Active()) {
        accid.addActive(c);
        onPos(kAccFT0Active, c, row);
      }
      if (f->fitZero()) {
        onPos(kAccFitZero, c, row);
      }
      const bool za = (f->flags & o2::aod::upcrofbc::kBcZNA) != 0, zc = (f->flags & o2::aod::upcrofbc::kBcZNC) != 0;
      if (za) {
        onPos(kAccZNA, c, row);
      }
      if (zc) {
        onPos(kAccZNC, c, row);
      }
      if (za && zc) {
        onPos(kAccZNAC, c, row);
      }
    }
  }
  return accid;
}

// ---------------------------------------------------------------- tracks

/// track selection; ITS is always required
struct TrackCuts {
  bool requireTPC = true; // detectorMap bit 1
  int minIBLayers = 3;    // ITS inner-barrel layers with a cluster (3 = all)
  int minTpcCls = 70;     // TPC clusters found (only with TPC)
  float maxItsChi2 = -1;  // ITS chi2 / cluster max (<= 0: no cut)
  float ptMin = 0.1f;     // at the innermost update
  float etaMax = 0.9f;
};

template <typename T>
bool passTrack(const T& t, const TrackCuts& c)
{
  const uint8_t dm = t.detectorMap();
  if ((dm & o2::aod::track::ITS) == 0 || (c.requireTPC && (dm & o2::aod::track::TPC) == 0)) {
    return false;
  }
  const uint32_t cs = t.itsClusterSizes();
  const int nIB = ((cs & 0xF) != 0) + (((cs >> 4) & 0xF) != 0) + (((cs >> 8) & 0xF) != 0);
  if (nIB < c.minIBLayers) {
    return false;
  }
  if ((dm & 2) && t.tpcNClsFound() < c.minTpcCls) {
    return false;
  }
  if (c.maxItsChi2 > 0 && t.itsChi2NCl() > c.maxItsChi2) {
    return false;
  }
  const float pt = std::fabs(t.signed1Pt()) > 0 ? 1.f / std::fabs(t.signed1Pt()) : 0.f;
  return pt >= c.ptMin && std::fabs(std::asinh(t.tgl())) <= c.etaMax;
}

/// track parameters with covariance at the innermost update, rebuilt from the sigmas and the packed correlations (rho / 128)
template <typename T>
o2::track::TrackParCov trackParCov(const T& t)
{
  auto rho = [](int8_t q, float s1, float s2) { return q / 128.f * s1 * s2; };
  const float sy = t.sigmaY(), sz = t.sigmaZ(), ssnp = t.sigmaSnp(), stgl = t.sigmaTgl(), s1 = t.sigma1Pt();
  const std::array<float, 15> cov = {sy * sy, rho(t.rhoZY(), sz, sy), sz * sz, rho(t.rhoSnpY(), ssnp, sy), rho(t.rhoSnpZ(), ssnp, sz),
                                     ssnp * ssnp, rho(t.rhoTglY(), stgl, sy), rho(t.rhoTglZ(), stgl, sz), rho(t.rhoTglSnp(), stgl, ssnp),
                                     stgl * stgl, rho(t.rho1PtY(), s1, sy), rho(t.rho1PtZ(), s1, sz), rho(t.rho1PtSnp(), s1, ssnp),
                                     rho(t.rho1PtTgl(), s1, stgl), s1 * s1};
  const std::array<float, 5> par = {t.y(), t.z(), t.snp(), t.tgl(), t.signed1Pt()};
  return o2::track::TrackParCov(t.x(), t.alpha(), par, cov);
}

/// a selected track propagated to the beam line
struct CandTrack {
  int row = -1;                   // row in the UPCTracks table of the data frame
  o2::track::TrackParCov par;     // at the beam-line DCA point
  float pt = 0, eta = 0, phi = 0; // at the beam-line DCA point
  std::array<float, 3> p = {0, 0, 0};
  float dcaXY = 0, dcaXYErr = 0, zDca = 0;
  float t = 0, tRes = 0, tSigma = 0; // time from the ROF start, its stored error, gaussian-equivalent sigma
  bool range = false, tof = false, pv = false;
  int sign = 0, vtx = -1;
  std::array<float, 5> ns = {0, 0, 0, 0, 0}; // TPC nsigma e, mu, pi, K, p
};

/// fills l from the skim track t (row: its row in UPCTracks) propagated to the beam line (x, y of the mean vertex, no material);
/// false if the propagation fails
template <typename T>
bool makeCandTrack(const T& t, int row, int nVtx, float bz, const std::array<float, 4>& beam, CandTrack& l)
{
  l.row = row;
  l.par = trackParCov(t);
  o2::dataformats::VertexBase bl;
  bl.setXYZ(beam[0], beam[1], 0.f);
  o2::dataformats::DCA dca;
  if (!l.par.propagateToDCA(bl, bz, &dca)) {
    return false;
  }
  l.pt = l.par.getPt();
  l.eta = l.par.getEta();
  l.phi = l.par.getPhi();
  l.par.getPxPyPzGlo(l.p);
  l.dcaXY = dca.getY();
  l.dcaXYErr = std::sqrt(std::max(dca.getSigmaY2(), 0.f));
  l.zDca = l.par.getZ();
  l.t = t.timeInRof();
  l.tRes = t.timeRes();
  l.range = (t.trkFlags() & o2::aod::upctrk::kTrkTimeRange) != 0;
  l.tSigma = l.range ? l.tRes / std::sqrt(3.f) : l.tRes;
  l.tof = (t.detectorMap() & o2::aod::track::TOF) != 0;
  l.pv = (t.trkFlags() & o2::aod::upctrk::kTrkPVContributor) != 0;
  l.sign = t.signed1Pt() > 0 ? 1 : -1;
  l.vtx = t.upcVertexId() >= 0 && t.upcVertexId() < nVtx ? t.upcVertexId() : -1;
  l.ns = {t.tpcNSigmaEl(), t.tpcNSigmaMu(), t.tpcNSigmaPi(), t.tpcNSigmaKa(), t.tpcNSigmaPr()};
  return true;
}

/// time of a candidate (ns from the ROF start) and its BC in the ROF
struct CandTime {
  float t = 0, err = 0;
  int16_t bc = 0;
  bool tof = false; // from a TOF daughter
};

/// TOF daughter(s): the time of the TOF daughter with the smallest sigma; otherwise the error-weighted mean of the daughters
inline CandTime candidateTime(std::initializer_list<const CandTrack*> daughters)
{
  CandTime ct;
  const CandTrack* best = nullptr;
  for (const auto* d : daughters) {
    if (d->tof && (!best || d->tSigma < best->tSigma)) {
      best = d;
    }
  }
  if (best) {
    ct.t = best->t;
    ct.err = best->tSigma;
    ct.tof = true;
  } else {
    core::TimeMean tm;
    double sum = 0;
    for (const auto* d : daughters) {
      tm.add(d->t, d->tRes, d->range);
      sum += d->t;
    }
    ct.t = tm.valid() ? tm.mean() : sum / daughters.size();
    ct.err = tm.valid() ? tm.err() : 1e4;
  }
  ct.bc = static_cast<int16_t>(std::lround(ct.t / core::BCns));
  return ct;
}

// ---------------------------------------------------------------- context-table rows

/// one row of a ROF context table (UPCPairRofs layout); sample: producer-specific sample bits
template <typename Cursor, typename Rof>
void fillRofRow(Cursor& out, const Rof& x, uint8_t sample, int nTracks, int nGood, int nFitZero)
{
  const auto vetoSpan = x.vetoBCs();
  std::vector<int16_t> veto(vetoSpan.begin(), vetoSpan.end());
  out(x.runNumber(), x.tfId(), x.rofBC(), x.rofFlags(), sample, x.nVtxStd(), x.nVtxUpc(), x.maxContrib(), truncateMantissa(x.ft0AMax(), 10),
      truncateMantissa(x.ft0CMax(), 10), truncateMantissa(x.fv0AMax(), 10), truncateMantissa(x.fddAMax(), 10), truncateMantissa(x.fddCMax(), 10),
      x.nZNA(), x.nZNC(), veto, x.nOrphans(), x.nTPCOnly(), static_cast<uint16_t>(std::min(nTracks, 65535)),
      static_cast<uint16_t>(std::min(nGood, 65535)), static_cast<uint16_t>(nFitZero));
}

/// the ROF-BC rows (UPCPairRofBCs layout) of the UPCRofBCs rows `rows`, pointing to the context row rofRow
template <typename Cursor, typename RofBCs>
void fillRofBCRows(Cursor& out, int rofRow, const RofBCs& rofBCs, const std::vector<int>& rows)
{
  for (const int ib : rows) {
    const auto bc = rofBCs.iteratorAt(ib);
    out(rofRow, bc.bcInRof(), truncateMantissa(bc.ft0AAmp(), 10), truncateMantissa(bc.ft0CAmp(), 10), bc.ft0ATime(), bc.ft0CTime(),
        bc.ft0TriggerMask(), truncateMantissa(bc.fv0AAmp(), 10), bc.fv0ATime(), truncateMantissa(bc.znaEnergy(), 10),
        truncateMantissa(bc.zncEnergy(), 10), bc.znaTime(), bc.zncTime(), bc.bcFlags());
  }
}

} // namespace o2::upc::rofcand

#endif // PWGUD_CORE_UPCROFCANDHELPERS_H_
