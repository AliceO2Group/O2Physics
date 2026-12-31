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

/// \file upcRofCharmProducer.cxx
/// \brief Charm-hadron candidates (D0 -> K pi, D*+ -> D0 pi+, D+ -> K pi pi, D+/Ds+ -> K K pi, Lc+ -> p K pi) from the upc-rof-skim
///        derived data (UPCRofTables.h), built ROF by ROF without any vertex requirement, written to UPCCharmTables.h.
///
/// Per stored ROF:
///   - prong tracks (ITS+TPC, >= 1 ITS inner-barrel layer, TPC clusters, ITS chi2, pT, |eta|, |TPC nsigma| of an assigned species),
///     propagated to the beam line (UPCRofCandHelpers.h)
///   - 2-prong (opposite charge) and 3-prong (charge +-1) combinations, secondary vertex with DCAFitterN, hypotheses from the TPC
///     nsigma and the mass windows, topology w.r.t. the beam line, the PV of the prongs and that PV refitted without the prongs
///     (PVertexer), candidate time / BC (TOF prong, else error-weighted mean), per-side FT0 quiet test, FIT / ZN at the candidate BC
///   - D*: soft pions (ITS, >= 1 inner-barrel layer, ITS chi2, no TPC requirement, no PID, beam-line DCA) attached to the D0 candidates
///     in the D0 mass window; a D0 candidate pointed to by a D* is always stored (kForDstar)
///   - prescale of the busy ROFs (good tracks as in the pair producer), weight 1 / p
/// Histograms: candidates per channel and prescale class before / after the prescale, selection variables before the topological cut
/// and the prescale (for the size and cut studies), PV refit closure (all contributors), refit shifts.
/// \author Minjung Kim (CERN)

#include "PWGUD/Core/UPCRofCandHelpers.h"
#include "PWGUD/Core/UPCRofReaderCore.h"
#include "PWGUD/DataModel/UPCCharmTables.h"
#include "PWGUD/DataModel/UPCPairTables.h"
#include "PWGUD/DataModel/UPCRofTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/PhysicsConstants.h>
#include <CommonUtils/ConfigurableParam.h>
#include <DCAFitter/DCAFitterN.h>
#include <DataFormatsCalibration/MeanVertexObject.h>
#include <DetectorsBase/Propagator.h>
#include <DetectorsVertexing/PVertexer.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/DataTypes.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>
#include <ReconstructionDataFormats/Track.h>
#include <ReconstructionDataFormats/Vertex.h>

#include <TH1.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;
namespace core = o2::upc::rofreader;
namespace cand = o2::upc::rofcand;
namespace uc = o2::aod::upccharm;

namespace
{
using SkimTracks = soa::Join<aod::UPCTracks, aod::UPCTracksCov, aod::UPCTracksExtra, aod::UPCTracksPID>;
using cand::CandTrack;
using cand::truncateMantissa;

constexpr double MPi = o2::constants::physics::MassPionCharged;
constexpr double MK = o2::constants::physics::MassKaonCharged;
constexpr double MP = o2::constants::physics::MassProton;
constexpr double MD0 = o2::constants::physics::MassD0;
constexpr int B14 = 14, B10 = 10;

enum Channel { kChD0 = 0,
               kChDstar,
               kChKPiPi,
               kChKKPi,
               kChPKPi,
               kNChannels };

/// invariant mass of momenta p[i] with masses m[i]
template <size_t N>
double invMass(const std::array<std::array<float, 3>, N>& p, const std::array<double, N>& m)
{
  double e = 0, px = 0, py = 0, pz = 0;
  for (size_t i = 0; i < N; ++i) {
    e += std::sqrt(m[i] * m[i] + p[i][0] * p[i][0] + p[i][1] * p[i][1] + p[i][2] * p[i][2]);
    px += p[i][0];
    py += p[i][1];
    pz += p[i][2];
  }
  return std::sqrt(std::max(e * e - px * px - py * py - pz * pz, 0.));
}

/// flat symmetric 3x3 covariance (xx, xy, yy, xz, yz, zz)
using Cov6 = std::array<float, 6>;

/// decay length / pointing of a secondary vertex sv (covariance csv) w.r.t. a primary vertex pv (covariance cpv), momentum p
struct Pointing {
  float decLen = -1, decLenErr = -1, decLenXY = -1, decLenXYErr = -1, cosPA = -2, cosPAXY = -2;
};
Pointing pointing(const std::array<double, 3>& sv, const Cov6& csv, const std::array<double, 3>& pv, const Cov6& cpv, const std::array<double, 3>& p)
{
  Pointing r;
  const std::array<double, 3> d = {sv[0] - pv[0], sv[1] - pv[1], sv[2] - pv[2]};
  const double l = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
  const double lxy = std::hypot(d[0], d[1]);
  const double pp = std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
  const double pxy = std::hypot(p[0], p[1]);
  Cov6 c;
  for (int i = 0; i < 6; ++i) {
    c[i] = csv[i] + cpv[i];
  }
  r.decLen = l;
  r.decLenXY = lxy;
  if (l > 0) {
    const std::array<double, 3> u = {d[0] / l, d[1] / l, d[2] / l};
    const double s2 = u[0] * u[0] * c[0] + 2 * u[0] * u[1] * c[1] + u[1] * u[1] * c[2] + 2 * u[0] * u[2] * c[3] + 2 * u[1] * u[2] * c[4] + u[2] * u[2] * c[5];
    r.decLenErr = std::sqrt(std::max(s2, 0.));
  }
  if (lxy > 0) {
    const std::array<double, 2> u = {d[0] / lxy, d[1] / lxy};
    const double s2 = u[0] * u[0] * c[0] + 2 * u[0] * u[1] * c[1] + u[1] * u[1] * c[2];
    r.decLenXYErr = std::sqrt(std::max(s2, 0.));
  }
  if (l > 0 && pp > 0) {
    r.cosPA = (d[0] * p[0] + d[1] * p[1] + d[2] * p[2]) / (l * pp);
  }
  if (lxy > 0 && pxy > 0) {
    r.cosPAXY = (d[0] * p[0] + d[1] * p[1]) / (lxy * pxy);
  }
  return r;
}

/// candidate before the output
template <int N>
struct Cand {
  std::array<int, N> leg{};                   // indices in the ROF prong list
  std::array<o2::track::TrackParCov, N> atSv; // prongs at the secondary vertex
  std::array<std::array<float, 3>, N> p{};    // prong momenta at the secondary vertex
  std::array<double, 3> sv{};
  Cov6 svCov{};
  float chi2 = 0;
  uint8_t hyp = 0, flags = 0;
  float weight = 1;
  bool keep = false; // passed the prescale
  Pointing beam, pv, rf;
  uint16_t pvNContrib = 0, rfNContrib = 0;
  int8_t pvMode = -1;
  cand::CandTime time;
  uint8_t quiet = 0;
  float ft0A = -1, ft0C = -1, fv0A = -1, zna = -999, znc = -999;
  uint8_t nVtxOther = 0;
  uint16_t maxContribOther = 0;
  int pclass = 0;
};

struct DstarOut {
  int d0 = -1;   // index in the ROF D0 list
  int soft = -1; // index in the ROF soft-pion list
  float deltaM = 0;
};
} // namespace

struct UpcRofCharmProducer {
  Produces<aod::UPCCharmRofs> outRofs;
  Produces<aod::UPCCharmRofBCs> outRofBCs;
  Produces<aod::UPCD0Cands> outD0;
  Produces<aod::UPCDstarCands> outDstar;
  Produces<aod::UPCKPiPiCands> outKPiPi;
  Produces<aod::UPCKKPiCands> outKKPi;
  Produces<aod::UPCPKPiCands> outPKPi;

  // channels (switch on one or two at a time; the tables of the others stay empty)
  Configurable<bool> doD0{"doD0", true, "store D0 -> K pi candidates (UPCD0Cands)"};
  Configurable<bool> doDstar{"doDstar", true, "store D* -> D0 pi candidates (UPCDstarCands, with the D0 rows they point to)"};
  Configurable<bool> doKPiPi{"doKPiPi", false, "store K pi pi candidates (UPCKPiPiCands)"};
  Configurable<bool> doKKPi{"doKKPi", false, "store K K pi candidates (UPCKKPiCands)"};
  Configurable<bool> doPKPi{"doPKPi", false, "store p K pi candidates (UPCPKPiCands)"};

  // prongs
  Configurable<float> prongPtMin{"prongPtMin", 0.3f, "prong pT min (GeV/c)"};
  Configurable<float> prongEtaMax{"prongEtaMax", 0.9f, "prong |eta| max"};
  Configurable<int> prongMinTpcCls{"prongMinTpcCls", 70, "prong TPC clusters (found) min"};
  Configurable<int> prongMinIB{"prongMinIB", 1, "prong ITS inner-barrel layers with a cluster, min"};
  Configurable<float> prongMaxItsChi2{"prongMaxItsChi2", 36.f, "prong ITS chi2 / cluster max"};
  Configurable<float> prongNSigma{"prongNSigma", 3.f, "|TPC nsigma| max of the assigned species"};
  Configurable<float> prongDcaXYMin{"prongDcaXYMin", 0.f, "prong |DCA to the beam line| in xy min (cm)"};
  Configurable<int> maxProngs2{"maxProngs2", 200, "ROFs with more prong tracks are skipped for the 2-prong candidates"};
  Configurable<int> maxProngs3{"maxProngs3", 60, "ROFs with more prong tracks are skipped for the 3-prong candidates"};
  // candidates
  Configurable<float> mD0Min{"mD0Min", 1.65f, "D0: M min"};
  Configurable<float> mD0Max{"mD0Max", 2.10f, "D0: M max"};
  Configurable<float> mKPiPiMin{"mKPiPiMin", 1.65f, "K pi pi: M min"};
  Configurable<float> mKPiPiMax{"mKPiPiMax", 2.10f, "K pi pi: M max"};
  Configurable<float> mKKPiMin{"mKKPiMin", 1.65f, "K K pi: M min"};
  Configurable<float> mKKPiMax{"mKKPiMax", 2.20f, "K K pi: M max"};
  Configurable<float> mPKPiMin{"mPKPiMin", 2.10f, "p K pi: M min"};
  Configurable<float> mPKPiMax{"mPKPiMax", 2.50f, "p K pi: M max"};
  Configurable<float> preMassMargin{"preMassMargin", 0.15f, "margin of the mass pre-check with the beam-line momenta (GeV/c^2)"};
  Configurable<float> cosPAXYBeamMin{"cosPAXYBeamMin", -2.f, "cos of the pointing angle in xy w.r.t. the beam line, min (-2: no cut)"};
  Configurable<float> chi2PCAMax{"chi2PCAMax", 100.f, "DCAFitter chi2 at the PCA max"};
  // D*
  Configurable<float> dstarD0Window{"dstarD0Window", 0.08f, "D*: |M(K pi) - M(D0)| max of the D0 candidate"};
  Configurable<float> dstarDeltaMMax{"dstarDeltaMMax", 0.17f, "D*: Delta M max"};
  Configurable<float> softPtMin{"softPtMin", 0.05f, "soft pion pT min"};
  Configurable<float> softEtaMax{"softEtaMax", 0.9f, "soft pion |eta| max"};
  Configurable<int> softMinIB{"softMinIB", 1, "soft pion ITS inner-barrel layers, min"};
  Configurable<float> softMaxItsChi2{"softMaxItsChi2", 36.f, "soft pion ITS chi2 / cluster max"};
  Configurable<float> softDcaXYMax{"softDcaXYMax", 0.1f, "soft pion |DCA to the beam line| in xy max (cm)"};
  // prescale of the busy ROFs (good tracks of the pair producer); D* candidates are never prescaled
  Configurable<int> nGoodFull{"nGoodFull", 20, "ROF good tracks up to which every candidate is stored"};
  Configurable<int> nGoodMid{"nGoodMid", 50, "ROF good tracks up to which prescaleMid applies (above: prescaleHigh)"};
  Configurable<float> prescaleMid{"prescaleMid", 1.f, "prescale factor of the middle class"};
  Configurable<float> prescaleHigh{"prescaleHigh", 1.f, "prescale factor of the busiest class"};
  Configurable<int> hashSalt{"hashSalt", 0, "salt of the deterministic prescale decisions"};
  Configurable<bool> storeRofBCs{"storeRofBCs", true, "store the UPCRofBCs rows of the ROFs with a candidate"};
  // ROF geometry, quiet test
  Configurable<int> rofLengthCfg{"rofLengthCfg", -1, "ITS ROF length in BC (-1: from the data, fallback 594)"};
  Configurable<int> rofStartMargin{"rofStartMargin", 10, "ROF start margin (BC)"};
  Configurable<int> rofEndMargin{"rofEndMargin", 20, "ROF end margin (BC)"};
  Configurable<bool> requireCandBCInsideRof{"requireCandBCInsideRof", true, "candidate BC inside the ROF border margins"};
  Configurable<int> quietTofHalf{"quietTofHalf", 1, "quiet window half width around a TOF BC"};
  Configurable<int> quietMinHalf{"quietMinHalf", 3, "quiet window minimum half width (no TOF)"};
  Configurable<float> quietAmpA{"quietAmpA", 150.f, "quiet test, side A: FT0A amplitude threshold"};
  Configurable<float> quietAmpC{"quietAmpC", 50.f, "quiet test, side C: FT0C amplitude threshold"};
  Configurable<float> quietMaxTime{"quietMaxTime", 30.f, "quiet test: FT0 time max (ns) of an active side"};
  // PV refit
  Configurable<bool> pvRefit{"pvRefit", true, "refit the PV without the prongs (PVertexer)"};
  Configurable<bool> pvRefitMeanVertex{"pvRefitMeanVertex", true, "PVertexer: use the mean-vertex constraint (as the reconstruction)"};
  Configurable<int> closMaxContrib{"closMaxContrib", 100, "refit closure: vertices with up to this many contributors"};
  // histograms
  ConfigurableAxis axisMass{"axisMass", {170, 1.6, 2.6}, "M (GeV/c^2)"};
  ConfigurableAxis axisPt{"axisPt", {20, 0., 10.}, "p_{T} (GeV/c)"};
  // beam line
  Configurable<bool> beamFromData{"beamFromData", true, "beam line (x, y) from the vertices of each data frame (else, or if too few, the CCDB MeanVertex)"};
  Configurable<int> beamNcMin{"beamNcMin", 5, "beam from data: vertices with at least this many contributors"};
  Configurable<int> beamMinVtx{"beamMinVtx", 10, "beam from data: minimum number of such vertices in the data frame"};
  // CCDB
  Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "CCDB url"};

  Service<o2::ccdb::BasicCCDBManager> ccdb{};
  HistogramRegistry registry{"registry", {}, OutputObjHandlingPolicy::AnalysisObject};

  o2::vertexing::DCAFitterN<2> fitter2;
  o2::vertexing::DCAFitterN<3> fitter3;
  o2::vertexing::PVertexer vertexer;
  int vertexerRun = -1;
  std::array<float, 2> vertexerBeam = {-999.f, -999.f};
  o2::dataformats::MeanVertexObject mvBeam;
  cand::RunConditions cond;
  cand::CollidingMask collMask;
  cand::DFContext ctx;
  cand::TrackCuts prongCuts, softCuts, goodCuts;
  std::vector<CandTrack> prongs; // prong tracks of the current ROF

  void init(InitContext&)
  {
    ccdb->setURL(ccdbUrl.value);
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    ccdb->setFatalWhenNull(false);

    fitter2.setPropagateToPCA(true);
    fitter2.setMaxR(200.f);
    fitter2.setMaxDZIni(4.f);
    fitter2.setMinParamChange(1e-3);
    fitter2.setMinRelChi2Change(0.9);
    fitter2.setUseAbsDCA(false);
    fitter3.setPropagateToPCA(true);
    fitter3.setMaxR(200.f);
    fitter3.setMaxDZIni(4.f);
    fitter3.setMinParamChange(1e-3);
    fitter3.setMinRelChi2Change(0.9);
    fitter3.setUseAbsDCA(false);

    prongCuts.requireTPC = true;
    prongCuts.minIBLayers = prongMinIB;
    prongCuts.minTpcCls = prongMinTpcCls;
    prongCuts.maxItsChi2 = prongMaxItsChi2;
    prongCuts.ptMin = prongPtMin;
    prongCuts.etaMax = prongEtaMax;
    softCuts.requireTPC = false;
    softCuts.minIBLayers = softMinIB;
    softCuts.minTpcCls = 0;
    softCuts.maxItsChi2 = softMaxItsChi2;
    softCuts.ptMin = softPtMin;
    softCuts.etaMax = softEtaMax;
    // goodCuts: default TrackCuts = the good tracks of the pair producer (environment / prescale class)

    const std::vector<std::string> cnt = {"DFs", "ROFs stored", "prong tracks", "soft pions", "ROFs skipped 2-prong", "ROFs skipped 3-prong",
                                          "2-prong fits", "2-prong fit failures", "3-prong fits", "3-prong fit failures", "charm ROF rows",
                                          "BC rows", "PV refits", "PV refit failures", "vertices for closure"};
    auto h = registry.add<TH1>("hCounters", "bookkeeping", HistType::kTH1D, {{static_cast<int>(cnt.size()), -0.5, cnt.size() - 0.5}});
    for (size_t i = 0; i < cnt.size(); ++i) {
      h->GetXaxis()->SetBinLabel(i + 1, cnt[i].c_str());
    }
    const AxisSpec axCh{kNChannels, -0.5, static_cast<double>(kNChannels) - 0.5, "channel (D0, D*, K#pi#pi, KK#pi, pK#pi)"};
    registry.add("hCands", "candidates;channel;prescale class;0 before prescale, 1 stored, 2 stored weighted", HistType::kTH3D,
                 {axCh, {3, -0.5, 2.5}, {3, -0.5, 2.5}});
    registry.add("hSel", "candidates in the mass window before the cos(PA) cut and the prescale;channel;M;p_{T};environment (good tracks <=2, 3-20, 21-50, >50);cos#theta_{P}^{xy} (beam);L_{xy}/#sigma (beam)",
                 HistType::kTHnSparseF, {axCh, axisMass, axisPt, {4, -0.5, 3.5}, {40, -1., 1.}, {25, 0., 25.}});
    registry.add("hHF", "size comparison;channel (D0, K#pi#pi, KK#pi, pK#pi, any 3-prong);environment;0 in window, 1 stored (cos#theta_{P}^{xy} beam), 2 with PV, 3 PWGHF preselection, 4 PWGHF without p_{T} #geq 1",
                 HistType::kTH3D, {{5, -0.5, 4.5}, {4, -0.5, 3.5}, {5, -0.5, 4.5}});
    registry.add("hHFL", "candidates with a PV;type (0 D0, 1 3-prong);environment;decay length 3D (PV) (#mum);p_{T} #geq 1;channels passing PWGHF without p_{T} and decay-length cuts (bits: D0, K#pi#pi, KK#pi, pK#pi)",
                 HistType::kTHnSparseF, {{2, -0.5, 1.5}, {4, -0.5, 3.5}, {{0., 25., 50., 75., 100., 125., 150., 200., 250., 300., 400., 500., 1.e5}, "L"}, {2, -0.5, 1.5}, {16, -0.5, 15.5}});
    registry.add("hDstar", "D* candidates;#Delta M;p_{T};environment", HistType::kTH3F, {{100, 0.135, 0.185}, axisPt, {4, -0.5, 3.5}});
    // PV refit closure on all vertices of the stored ROFs: refit with every contributor
    registry.add("refit/hContrib", "vertices;n contributors;found contributors - n contributors", HistType::kTH2D, {{101, -0.5, 100.5}, {21, -10.5, 10.5}});
    registry.add("refit/hStatus", "closure;n contributors;0 ok, 1 not doable, 2 failed", HistType::kTH2D, {{101, -0.5, 100.5}, {3, -0.5, 2.5}});
    for (const auto* nm : {"refit/hDx", "refit/hDy", "refit/hDz"}) {
      registry.add(nm, "closure: refit - stored (#mum);n contributors;mode (0 std, 1 UPC);#Delta (#mum)", HistType::kTH3F,
                   {{101, -0.5, 100.5}, {2, -0.5, 1.5}, {200, -100., 100.}});
    }
    registry.add("beam/hBeamXY", "beam position per data frame (from the vertices);x (#mum);y (#mum)", HistType::kTH2F, {{400, -2000., 2000.}, {400, -2000., 2000.}});
    registry.add("beam/hSource", "beam position per data frame: 0 data, 1 CCDB", HistType::kTH1D, {{2, -0.5, 1.5}});
    registry.add("refit/hCandShift", "candidates: refitted PV - PV;removed prongs;#Delta z (#mum)", HistType::kTH2F, {{4, -0.5, 3.5}, {200, -500., 500.}});
  }

  /// PVertexer of the run: field from the GRP, mean-vertex constraint from the CCDB
  bool setupVertexer(int run)
  {
    if (run == vertexerRun) {
      return true;
    }
    const auto* grp = cond.grpMag(ccdb, run);
    if (!grp) {
      return false;
    }
    o2::base::Propagator::initFieldFromGRP(grp);
    o2::conf::ConfigurableParam::updateFromString(pvRefitMeanVertex ? "pvertexer.useMeanVertexConstraint=true" : "pvertexer.useMeanVertexConstraint=false");
    vertexer.init();
    vertexer.setBz(cond.bz(ccdb, run));
    vertexer.setMatCorrType(o2::base::Propagator::MatCorrType::USEMatCorrNONE);
    if (const auto* mv = cond.meanVertex(ccdb, run)) {
      LOGF(info, "upc-rof-charm-producer: run %d CCDB MeanVertex (%.4f, %.4f, %.4f) sigma (%.4f, %.4f, %.4f), Bz %.3f", run, mv->getX(), mv->getY(),
           mv->getZ(), std::sqrt(mv->getSigmaX2()), std::sqrt(mv->getSigmaY2()), std::sqrt(mv->getSigmaZ2()), cond.bz(ccdb, run));
    }
    vertexerRun = run;
    vertexerBeam = {-999.f, -999.f};
    return true;
  }

  /// mean-vertex constraint of the refit at the beam position of the data frame (sigmas of the CCDB object)
  void setVertexerBeam(int run, const std::array<float, 2>& xy)
  {
    if (!pvRefitMeanVertex || xy == vertexerBeam) {
      return;
    }
    const auto* mv = cond.meanVertex(ccdb, run);
    if (!mv) {
      return;
    }
    mvBeam = *mv;
    mvBeam.setX(xy[0]);
    mvBeam.setY(xy[1]);
    vertexer.setMeanVertex(&mvBeam);
    vertexerBeam = xy;
  }

  static o2::dataformats::VertexBase vertexBase(const aod::UPCVtx& v)
  {
    o2::dataformats::VertexBase b;
    b.setXYZ(v.posX(), v.posY(), v.posZ());
    b.setCov(v.covXX(), v.covXY(), v.covYY(), v.covXZ(), v.covYZ(), v.covZZ());
    return b;
  }

  void process(aod::UPCRofs const& rofs, aod::UPCRofBCs const& rofBCs, aod::UPCVtxs const& vtxs, SkimTracks const& tracks,
               aod::UPCLumiBunches const& lumis)
  {
    registry.fill(HIST("hCounters"), 0);
    if (rofs.size() == 0) {
      return;
    }
    collMask.fill(lumis);
    ctx.build(rofs, rofBCs, vtxs, tracks, rofLengthCfg);
    const auto accid = cand::measureAccidental(rofs, ctx, collMask, [](int, bool, int) {});
    const double pc = accid.pc(0.0038), pn = accid.pn(0.00023);
    const core::WindowRule rule3{.tofHalf = quietTofHalf, .nSigma = 3., .minHalf = quietMinHalf, .fallbackHalf = 6};
    // one side at a time: the threshold of the other side is out of reach
    const core::FitThresholds thrA{.ampA = quietAmpA, .ampC = 1e30f, .maxTime = quietMaxTime};
    const core::FitThresholds thrC{.ampA = 1e30f, .ampC = quietAmpC, .maxTime = quietMaxTime};
    // beam line of the data frame
    const int dfRun = rofs.iteratorAt(0).runNumber();
    std::array<float, 2> beamXY{};
    const bool beamData = beamFromData && cand::beamFromVertices(vtxs, beamNcMin, beamMinVtx, beamXY);
    if (!beamData) {
      const auto& b = cond.beam(ccdb, dfRun);
      beamXY = {b[0], b[1]};
    }
    registry.fill(HIST("beam/hSource"), beamData ? 0 : 1);
    if (beamData) {
      registry.fill(HIST("beam/hBeamXY"), beamXY[0] * 1e4, beamXY[1] * 1e4);
    }
    if (pvRefit && setupVertexer(dfRun)) {
      setVertexerBeam(dfRun, beamXY);
    }

    // contributors of each vertex (rows of UPCTracks)
    std::vector<std::vector<int>> contrib(vtxs.size());
    for (int r = 0; r < ctx.nRof; ++r) {
      for (const int it : ctx.rofTrk[r]) {
        const auto t = tracks.iteratorAt(it);
        const int iv = t.upcVertexId();
        if ((t.trkFlags() & o2::aod::upctrk::kTrkPVContributor) != 0 && iv >= 0 && iv < vtxs.size()) {
          contrib[iv].push_back(it);
        }
      }
    }

    // ---- PV refit closure: refit every vertex of the stored ROFs with all its contributors
    if (pvRefit) {
      for (const auto& v : vtxs) {
        const int r = v.upcRofId();
        if (r < 0 || r >= ctx.nRof || (rofs.iteratorAt(r).rofFlags() & o2::aod::upcrof::kRofStored) == 0 || v.numContrib() > closMaxContrib) {
          continue;
        }
        if (rofs.iteratorAt(r).runNumber() != vertexerRun) {
          continue; // one run per data frame
        }
        registry.fill(HIST("hCounters"), 14);
        const int nc = v.numContrib();
        const auto& cl = contrib[v.globalIndex()];
        registry.fill(HIST("refit/hContrib"), nc, static_cast<int>(cl.size()) - nc);
        std::vector<o2::track::TrackParCov> trk;
        for (const int it : cl) {
          trk.push_back(cand::trackParCov(tracks.iteratorAt(it)));
        }
        const auto seed = vertexBase(v);
        if (!vertexer.prepareVertexRefit(trk, seed)) {
          registry.fill(HIST("refit/hStatus"), nc, 1);
          continue;
        }
        const auto rv = vertexer.refitVertex(std::vector<bool>(trk.size(), true), seed);
        if (rv.getChi2() < 0) {
          registry.fill(HIST("refit/hStatus"), nc, 2);
          continue;
        }
        registry.fill(HIST("refit/hStatus"), nc, 0);
        const int mode = (v.vtxFlags() & o2::aod::upcvtx::kVtxUPCMode) != 0 ? 1 : 0;
        registry.fill(HIST("refit/hDx"), nc, mode, (rv.getX() - v.posX()) * 1e4);
        registry.fill(HIST("refit/hDy"), nc, mode, (rv.getY() - v.posY()) * 1e4);
        registry.fill(HIST("refit/hDz"), nc, mode, (rv.getZ() - v.posZ()) * 1e4);
      }
    }

    // ---- ROF loop
    std::vector<CandTrack> softs;
    std::vector<Cand<2>> d0s;
    std::vector<Cand<3>> c3s;
    std::vector<DstarOut> dstars;
    for (int r = 0; r < ctx.nRof; ++r) {
      const auto x = rofs.iteratorAt(r);
      if ((x.rofFlags() & o2::aod::upcrof::kRofStored) == 0) {
        continue;
      }
      registry.fill(HIST("hCounters"), 1);
      const int run = x.runNumber();
      const auto isColl = collMask.forRof(run, x.rofBC());
      const cand::RofBCLookup bcs(ctx, r);
      const float bz = cond.bz(ccdb, run);
      auto bm = cond.beam(ccdb, run);
      bm[0] = beamXY[0];
      bm[1] = beamXY[1];
      const auto* mv = cond.meanVertex(ccdb, run);
      const Cov6 beamCov = mv ? Cov6{mv->getSigmaX2(), mv->getSigmaXY(), mv->getSigmaY2(), 0.f, 0.f, 0.f} : Cov6{0, 0, 0, 0, 0, 0};

      // good tracks (environment), prong tracks
      int nGood = 0;
      prongs.clear();
      for (const int it : ctx.rofTrk[r]) {
        const auto t = tracks.iteratorAt(it);
        if (cand::passTrack(t, goodCuts)) {
          ++nGood;
        }
        if (!cand::passTrack(t, prongCuts)) {
          continue;
        }
        const float nsMin = std::min({std::fabs(t.tpcNSigmaPi()), std::fabs(t.tpcNSigmaKa()), std::fabs(t.tpcNSigmaPr())});
        if (nsMin >= prongNSigma) {
          continue;
        }
        CandTrack l;
        if (!cand::makeCandTrack(t, it, vtxs.size(), bz, bm, l) || std::fabs(l.dcaXY) < prongDcaXYMin) {
          continue;
        }
        prongs.push_back(l);
      }
      registry.fill(HIST("hCounters"), 2, prongs.size());
      const int pcls = nGood <= nGoodFull ? 0 : (nGood <= nGoodMid ? 1 : 2);
      const double pKeep = pcls == 0 ? 1. : 1. / (pcls == 1 ? prescaleMid : prescaleHigh);
      const int envCls = nGood <= 2 ? 0 : (nGood <= 20 ? 1 : (nGood <= 50 ? 2 : 3));
      auto isPi = [&](const CandTrack& l) { return std::fabs(l.ns[2]) < prongNSigma; };
      auto isK = [&](const CandTrack& l) { return std::fabs(l.ns[3]) < prongNSigma; };
      auto isP = [&](const CandTrack& l) { return std::fabs(l.ns[4]) < prongNSigma; };

      // common part of a candidate: topology, time, FIT, environment, prescale
      int lastPrepared = -1;
      std::vector<o2::track::TrackParCov> refitTrk;
      std::vector<int> refitRows;
      // hHF channels: 0 D0, 1 K pi pi, 2 K K pi, 3 p K pi, 4 any 3-prong (one entry per triplet)
      auto fillHF = [&](int N, uint8_t mask, int stage) {
        for (int k = 0; k < 4; ++k) {
          if (mask & (1u << k)) {
            registry.fill(HIST("hHF"), k, envCls, stage);
          }
        }
        if (N == 3 && mask) {
          registry.fill(HIST("hHF"), 4, envCls, stage);
        }
      };
      auto finish = [&](auto& c, int ch, double mass, double pt, uint64_t comboKey, uint8_t inMask, auto&& hfFn) -> bool {
        constexpr int N = std::tuple_size_v<std::decay_t<decltype(c.leg)>>;
        std::array<double, 3> pc3 = {0, 0, 0};
        for (int i = 0; i < N; ++i) {
          for (int k = 0; k < 3; ++k) {
            pc3[k] += c.p[i][k];
          }
        }
        std::array<const CandTrack*, N> lg{};
        for (int i = 0; i < N; ++i) {
          lg[i] = &prongs[c.leg[i]];
        }
        // time and BC
        if constexpr (N == 2) {
          c.time = cand::candidateTime({lg[0], lg[1]});
        } else {
          c.time = cand::candidateTime({lg[0], lg[1], lg[2]});
        }
        if (requireCandBCInsideRof && !ctx.inside(c.time.bc, rofStartMargin, rofEndMargin)) {
          return false;
        }
        // PV of the prongs: the vertex most of them belong to
        std::map<int, int> nAt;
        for (int i = 0; i < N; ++i) {
          if (lg[i]->vtx >= 0) {
            ++nAt[lg[i]->vtx];
          }
        }
        int pvIdx = -1, best = 0;
        for (const auto& [iv, n] : nAt) {
          if (n > best) {
            best = n;
            pvIdx = iv;
          }
        }
        if (best == N) {
          c.flags |= 1u << uc::kSameVertex;
        }
        if (pvIdx >= 0) {
          c.flags |= 1u << uc::kHasPV;
          const auto v = vtxs.iteratorAt(pvIdx);
          c.pvNContrib = v.numContrib();
          c.pvMode = (v.vtxFlags() & o2::aod::upcvtx::kVtxUPCMode) != 0 ? 1 : 0;
          const Cov6 cv = {v.covXX(), v.covXY(), v.covYY(), v.covXZ(), v.covYZ(), v.covZZ()};
          c.pv = pointing(c.sv, c.svCov, {v.posX(), v.posY(), v.posZ()}, cv, pc3);
        }
        // HF-like preselection (PWGHF trackIndexSkimCreator defaults, w.r.t. the PV), for the size comparison
        fillHF(N, inMask, 0);
        if (pvIdx >= 0) {
          fillHF(N, inMask, 2);
          fillHF(N, hfFn(c, pt, false, false), 3);
          fillHF(N, hfFn(c, pt, true, false), 4);
          // per candidate: decay length (3D, PV), pT >= 1, channels passing the PWGHF preselection without pT and decay-length cuts
          registry.fill(HIST("hHFL"), N == 2 ? 0 : 1, envCls, c.pv.decLen * 1e4, pt >= 1. ? 1 : 0, hfFn(c, pt, true, true));
        }
        // topology w.r.t. the beam line
        c.beam = pointing(c.sv, c.svCov, {bm[0], bm[1], c.sv[2]}, beamCov, pc3);
        const double sig = c.beam.decLenXYErr > 0 ? c.beam.decLenXY / c.beam.decLenXYErr : 0.;
        registry.fill(HIST("hSel"), ch, mass, pt, envCls, c.beam.cosPAXY, sig);
        if (c.beam.cosPAXY < cosPAXYBeamMin) {
          return false;
        }
        fillHF(N, inMask, 1);
        // quiet test, FIT
        const auto win = core::quietWindow(c.time.tof, c.time.bc, c.time.t, c.time.err, c.time.bc, rule3);
        double w = 0;
        if (core::quietTest(ctx.bcFit[r], isColl, win, true, ctx.rofLength, pc, pn, w, thrA)) {
          c.quiet |= 1u << uc::kQuietA;
        }
        if (core::quietTest(ctx.bcFit[r], isColl, win, true, ctx.rofLength, pc, pn, w, thrC)) {
          c.quiet |= 1u << uc::kQuietC;
        }
        if (const auto* f = bcs.fit(c.time.bc)) {
          c.ft0A = f->a;
          c.ft0C = f->c;
          c.fv0A = f->v;
          const auto b = rofBCs.iteratorAt(bcs.row(c.time.bc));
          c.zna = b.znaEnergy();
          c.znc = b.zncEnergy();
        }
        if (pvIdx >= 0) {
          const auto v = vtxs.iteratorAt(pvIdx);
          // refit without the prongs that contribute to it
          if (pvRefit && setupVertexer(run)) {
            std::vector<int> removed;
            for (int i = 0; i < N; ++i) {
              if (lg[i]->pv && lg[i]->vtx == pvIdx) {
                removed.push_back(lg[i]->row);
              }
            }
            if (removed.empty()) {
              c.rf = c.pv;
              c.rfNContrib = c.pvNContrib;
              c.flags |= 1u << uc::kRefitOK;
            } else {
              const auto seed = vertexBase(v);
              bool ok = true;
              if (lastPrepared != pvIdx) {
                refitRows = contrib[pvIdx];
                refitTrk.clear();
                for (const int it : refitRows) {
                  refitTrk.push_back(cand::trackParCov(tracks.iteratorAt(it)));
                }
                ok = vertexer.prepareVertexRefit(refitTrk, seed);
                lastPrepared = ok ? pvIdx : -2;
              } else if (lastPrepared == -2) {
                ok = false;
              }
              if (ok) {
                std::vector<bool> use(refitRows.size(), true);
                int nUse = refitRows.size();
                for (size_t k = 0; k < refitRows.size(); ++k) {
                  if (std::find(removed.begin(), removed.end(), refitRows[k]) != removed.end()) {
                    use[k] = false;
                    --nUse;
                  }
                }
                registry.fill(HIST("hCounters"), 12);
                if (nUse >= 2) {
                  const auto rv = vertexer.refitVertex(use, seed);
                  if (rv.getChi2() >= 0) {
                    const Cov6 cr = {rv.getSigmaX2(), rv.getSigmaXY(), rv.getSigmaY2(), rv.getSigmaXZ(), rv.getSigmaYZ(), rv.getSigmaZ2()};
                    c.rf = pointing(c.sv, c.svCov, {rv.getX(), rv.getY(), rv.getZ()}, cr, pc3);
                    c.rfNContrib = rv.getNContributors();
                    c.flags |= 1u << uc::kRefitOK;
                    registry.fill(HIST("refit/hCandShift"), removed.size(), (rv.getZ() - v.posZ()) * 1e4);
                  } else {
                    registry.fill(HIST("hCounters"), 13);
                  }
                }
              }
            }
          }
        }
        // environment without the candidate
        int nOther = 0, maxOther = 0;
        for (const int iv : ctx.rofVtx[r]) {
          if (nAt.contains(iv)) {
            continue;
          }
          ++nOther;
          maxOther = std::max<int>(maxOther, vtxs.iteratorAt(iv).numContrib());
        }
        c.nVtxOther = static_cast<uint8_t>(std::min(nOther, 255));
        c.maxContribOther = static_cast<uint16_t>(maxOther);
        // prescale
        c.pclass = pcls;
        c.keep = pKeep >= 1. || cand::hashUniform(x.rofBC(), comboKey, hashSalt + 10 + ch) < pKeep;
        c.weight = static_cast<float>(1. / pKeep);
        if (c.keep) {
          c.flags |= 1u << uc::kPrescaleKept;
        }
        registry.fill(HIST("hCands"), ch, pcls, 0);
        return true;
      };

      // ---- 2-prong
      d0s.clear();
      if (!doD0 && !doDstar) {
        // no 2-prong channel
      } else if (static_cast<int>(prongs.size()) > maxProngs2) {
        registry.fill(HIST("hCounters"), 4);
      } else {
        for (size_t i = 0; i < prongs.size(); ++i) {
          for (size_t j = i + 1; j < prongs.size(); ++j) {
            if (prongs[i].sign == prongs[j].sign) {
              continue;
            }
            const int ip = prongs[i].sign > 0 ? i : j, in = prongs[i].sign > 0 ? j : i;
            const auto& a = prongs[ip];
            const auto& b = prongs[in];
            uint8_t hyp = 0;
            const std::array<std::array<float, 3>, 2> pb = {a.p, b.p};
            if (isPi(a) && isK(b) && std::fabs(invMass<2>(pb, {MPi, MK}) - 0.5 * (mD0Min + mD0Max)) < 0.5 * (mD0Max - mD0Min) + preMassMargin) {
              hyp |= 1u << uc::kD0ToKPi;
            }
            if (isK(a) && isPi(b) && std::fabs(invMass<2>(pb, {MK, MPi}) - 0.5 * (mD0Min + mD0Max)) < 0.5 * (mD0Max - mD0Min) + preMassMargin) {
              hyp |= 1u << uc::kD0barToKPi;
            }
            if (hyp == 0) {
              continue;
            }
            Cand<2> c;
            c.leg = {ip, in};
            registry.fill(HIST("hCounters"), 6);
            try {
              if (fitter2.process(a.par, b.par) <= 0 || fitter2.isPropagationFailure()) {
                registry.fill(HIST("hCounters"), 7);
                continue;
              }
            } catch (...) {
              registry.fill(HIST("hCounters"), 7);
              continue;
            }
            c.chi2 = fitter2.getChi2AtPCACandidate();
            if (c.chi2 > chi2PCAMax) {
              continue;
            }
            const auto& v = fitter2.getPCACandidate();
            c.sv = {v[0], v[1], v[2]};
            c.svCov = fitter2.calcPCACovMatrixFlat();
            for (int k = 0; k < 2; ++k) {
              c.atSv[k] = fitter2.getTrack(k);
              c.atSv[k].getPxPyPzGlo(c.p[k]);
            }
            const double m1 = invMass<2>(c.p, {MPi, MK}), m2 = invMass<2>(c.p, {MK, MPi});
            uint8_t h2 = 0;
            if ((hyp & 1) != 0 && m1 > mD0Min && m1 < mD0Max) {
              h2 |= 1u << uc::kD0ToKPi;
            }
            if ((hyp & 2) != 0 && m2 > mD0Min && m2 < mD0Max) {
              h2 |= 1u << uc::kD0barToKPi;
            }
            if (h2 == 0) {
              continue;
            }
            c.hyp = h2;
            const double pt = std::hypot(c.p[0][0] + c.p[1][0], c.p[0][1] + c.p[1][1]);
            auto hfD0 = [&](const Cand<2>& cc, double ptc, bool noPt, bool) -> uint8_t {
              if ((!noPt && ptc < 1.) || cc.pv.cosPA < 0.5) {
                return 0;
              }
              const double mA = invMass<2>(cc.p, {MPi, MK}), mB = invMass<2>(cc.p, {MK, MPi});
              return (((cc.hyp & 1) && mA >= 1.65 && mA < 2.15) || ((cc.hyp & 2) && mB >= 1.65 && mB < 2.15)) ? 1 : 0;
            };
            if (!finish(c, kChD0, (h2 & 1) != 0 ? m1 : m2, pt, (static_cast<uint64_t>(a.row) << 32) | static_cast<uint64_t>(b.row), 1, hfD0)) {
              continue;
            }
            d0s.push_back(c);
          }
        }
      }

      // ---- D*: soft pions on the D0 candidates in the D0 window
      dstars.clear();
      softs.clear();
      bool anyInWindow = false;
      for (const auto& c : d0s) {
        if (!doDstar) {
          break;
        }
        const double m1 = invMass<2>(c.p, {MPi, MK}), m2 = invMass<2>(c.p, {MK, MPi});
        anyInWindow |= ((c.hyp & 1) != 0 && std::fabs(m1 - MD0) < dstarD0Window) || ((c.hyp & 2) != 0 && std::fabs(m2 - MD0) < dstarD0Window);
      }
      if (anyInWindow) {
        for (const int it : ctx.rofTrk[r]) {
          const auto t = tracks.iteratorAt(it);
          if (!cand::passTrack(t, softCuts)) {
            continue;
          }
          CandTrack l;
          if (!cand::makeCandTrack(t, it, vtxs.size(), bz, bm, l) || std::fabs(l.dcaXY) > softDcaXYMax) {
            continue;
          }
          softs.push_back(l);
        }
        registry.fill(HIST("hCounters"), 3, softs.size());
        for (size_t ic = 0; ic < d0s.size(); ++ic) {
          auto& c = d0s[ic];
          for (int h = 0; h < 2; ++h) {
            if ((c.hyp & (1u << h)) == 0u) {
              continue;
            }
            // h = 0: D0 -> K- pi+ (prong 1 K), soft pi+; h = 1: D0bar -> K+ pi- (prong 0 K), soft pi-
            const std::array<double, 2> m = h == 0 ? std::array<double, 2>{MPi, MK} : std::array<double, 2>{MK, MPi};
            const double mKpi = invMass<2>(c.p, m);
            if (std::fabs(mKpi - MD0) >= dstarD0Window) {
              continue;
            }
            const int softSign = h == 0 ? 1 : -1;
            for (size_t is = 0; is < softs.size(); ++is) {
              const auto& s = softs[is];
              if (s.sign != softSign || s.row == prongs[c.leg[0]].row || s.row == prongs[c.leg[1]].row) {
                continue;
              }
              const std::array<std::array<float, 3>, 3> p3 = {c.p[0], c.p[1], s.p};
              const double dm = invMass<3>(p3, {m[0], m[1], MPi}) - mKpi;
              if (dm >= dstarDeltaMMax) {
                continue;
              }
              dstars.push_back({static_cast<int>(ic), static_cast<int>(is), static_cast<float>(dm)});
              c.flags |= 1u << uc::kForDstar;
              const double pt = std::hypot(c.p[0][0] + c.p[1][0] + s.p[0], c.p[0][1] + c.p[1][1] + s.p[1]);
              registry.fill(HIST("hDstar"), dm, pt, envCls);
              registry.fill(HIST("hCands"), kChDstar, pcls, 0);
            }
          }
        }
      }

      // ---- 3-prong
      c3s.clear();
      const uint8_t on3 = (doKPiPi ? (1u << uc::kKPiPi) : 0) | (doKKPi ? ((1u << uc::kKKPi0) | (1u << uc::kKKPi2)) : 0) |
                          (doPKPi ? ((1u << uc::kPKPi) | (1u << uc::kPiKP)) : 0);
      if (on3 == 0) {
        // no 3-prong channel
      } else if (static_cast<int>(prongs.size()) > maxProngs3) {
        registry.fill(HIST("hCounters"), 5);
      } else {
        const int n = prongs.size();
        for (int i = 0; i < n; ++i) {
          for (int j = i + 1; j < n; ++j) {
            for (int k = j + 1; k < n; ++k) {
              const int q = prongs[i].sign + prongs[j].sign + prongs[k].sign;
              if (std::abs(q) != 1) {
                continue;
              }
              // prongs 0, 2: the charge of the candidate; prong 1: the opposite one
              std::array<int, 3> o{};
              if (prongs[i].sign != q) {
                o = {j, i, k};
              } else if (prongs[j].sign != q) {
                o = {i, j, k};
              } else {
                o = {i, k, j};
              }
              const auto& a = prongs[o[0]];
              const auto& b = prongs[o[1]];
              const auto& d = prongs[o[2]];
              const std::array<std::array<float, 3>, 3> pb = {a.p, b.p, d.p};
              auto inWin = [&](double mm, double lo, double hi, double margin) { return mm > lo - margin && mm < hi + margin; };
              const std::array<std::array<double, 3>, uc::kN3ProngHypotheses> hm = {
                std::array<double, 3>{MPi, MK, MPi}, {MK, MK, MPi}, {MPi, MK, MK}, {MP, MK, MPi}, {MPi, MK, MP}};
              const std::array<bool, uc::kN3ProngHypotheses> pid = {isPi(a) && isK(b) && isPi(d), isK(a) && isK(b) && isPi(d),
                                                                    isPi(a) && isK(b) && isK(d), isP(a) && isK(b) && isPi(d),
                                                                    isPi(a) && isK(b) && isP(d)};
              auto window = [&](int h) -> std::pair<double, double> {
                switch (h) {
                  case uc::kKPiPi:
                    return {mKPiPiMin, mKPiPiMax};
                  case uc::kKKPi0:
                  case uc::kKKPi2:
                    return {mKKPiMin, mKKPiMax};
                  default:
                    return {mPKPiMin, mPKPiMax};
                }
              };
              uint8_t hyp = 0;
              for (int h = 0; h < uc::kN3ProngHypotheses; ++h) {
                const auto [lo, hi] = window(h);
                if ((on3 & (1u << h)) != 0u && pid[h] && inWin(invMass<3>(pb, hm[h]), lo, hi, preMassMargin)) {
                  hyp |= 1u << h;
                }
              }
              if (hyp == 0) {
                continue;
              }
              Cand<3> c;
              c.leg = {o[0], o[1], o[2]};
              registry.fill(HIST("hCounters"), 8);
              try {
                if (fitter3.process(a.par, b.par, d.par) <= 0 || fitter3.isPropagationFailure()) {
                  registry.fill(HIST("hCounters"), 9);
                  continue;
                }
              } catch (...) {
                registry.fill(HIST("hCounters"), 9);
                continue;
              }
              c.chi2 = fitter3.getChi2AtPCACandidate();
              if (c.chi2 > chi2PCAMax) {
                continue;
              }
              const auto& v = fitter3.getPCACandidate();
              c.sv = {v[0], v[1], v[2]};
              c.svCov = fitter3.calcPCACovMatrixFlat();
              for (int kk = 0; kk < 3; ++kk) {
                c.atSv[kk] = fitter3.getTrack(kk);
                c.atSv[kk].getPxPyPzGlo(c.p[kk]);
              }
              uint8_t h3 = 0;
              int chMain = -1;
              double mMain = 0;
              for (int h = 0; h < uc::kN3ProngHypotheses; ++h) {
                if ((hyp & (1u << h)) == 0u) {
                  continue;
                }
                const double mm = invMass<3>(c.p, hm[h]);
                const auto [lo, hi] = window(h);
                if (mm > lo && mm < hi) {
                  h3 |= 1u << h;
                  if (chMain < 0) {
                    chMain = h == uc::kKPiPi ? kChKPiPi : (h <= uc::kKKPi2 ? kChKKPi : kChPKPi);
                    mMain = mm;
                  }
                }
              }
              if (h3 == 0) {
                continue;
              }
              c.hyp = h3;
              const double pt = std::hypot(c.p[0][0] + c.p[1][0] + c.p[2][0], c.p[0][1] + c.p[1][1] + c.p[2][1]);
              const uint64_t key = (static_cast<uint64_t>(a.row) << 42) ^ (static_cast<uint64_t>(b.row) << 21) ^ static_cast<uint64_t>(d.row);
              uint8_t inMask = 0;
              inMask |= (h3 & (1u << uc::kKPiPi)) != 0u ? 2 : 0;
              inMask |= (h3 & ((1u << uc::kKKPi0) | (1u << uc::kKKPi2))) != 0u ? 4 : 0;
              inMask |= (h3 & ((1u << uc::kPKPi) | (1u << uc::kPiKP))) != 0u ? 8 : 0;
              // PWGHF defaults: pT >= 1, cos(PA) > 0.7 (pT < 5) / 0.5, decay length > 0.02 cm; D+ 1.75-2.05, Ds 1.70-2.15 with
              // |M(KK) - M(phi)| < 0.02; Lc: the default window of PWGHF is that of the D+ (set per wagon), here 2.10-2.50
              auto hf3 = [&](const Cand<3>& cc, double ptc, bool noPt, bool noL) -> uint8_t {
                if ((!noPt && ptc < 1.) || cc.pv.cosPA < (ptc < 5. ? 0.7 : 0.5) || (!noL && cc.pv.decLen < 0.02)) {
                  return 0;
                }
                uint8_t m = 0;
                for (int h = 0; h < uc::kN3ProngHypotheses; ++h) {
                  if (!(cc.hyp & (1u << h))) {
                    continue;
                  }
                  const double mm = invMass<3>(cc.p, hm[h]);
                  if (h == uc::kKPiPi && mm >= 1.75 && mm < 2.05) {
                    m |= 2;
                  } else if (h == uc::kKKPi0 || h == uc::kKKPi2) {
                    const std::array<std::array<float, 3>, 2> kk = {h == uc::kKKPi0 ? cc.p[0] : cc.p[2], cc.p[1]};
                    if (mm >= 1.70 && mm < 2.15 && std::fabs(invMass<2>(kk, {MK, MK}) - o2::constants::physics::MassPhi) < 0.02) {
                      m |= 4;
                    }
                  } else if ((h == uc::kPKPi || h == uc::kPiKP) && mm >= mPKPiMin && mm < mPKPiMax) {
                    m |= 8;
                  }
                }
                return m;
              };
              if (!finish(c, chMain, mMain, pt, key, inMask, hf3)) {
                continue;
              }
              // the other channels of the same triplet (counted once per channel)
              for (int h = 0; h < uc::kN3ProngHypotheses; ++h) {
                if ((h3 & (1u << h)) == 0u) {
                  continue;
                }
                const int ch = h == uc::kKPiPi ? kChKPiPi : (h <= uc::kKKPi2 ? kChKKPi : kChPKPi);
                if (ch != chMain && (h != uc::kKKPi2 || (h3 & (1u << uc::kKKPi0)) == 0) && (h != uc::kPiKP || (h3 & (1u << uc::kPKPi)) == 0)) {
                  registry.fill(HIST("hCands"), ch, pcls, 0);
                }
              }
              c3s.push_back(c);
            }
          }
        }
      }

      // ---- output
      // with doD0 off, the D0 rows are only those the D* candidates point to, without kPrescaleKept
      if (!doD0) {
        for (auto& c : d0s) {
          c.keep = false;
          c.flags &= ~(1u << uc::kPrescaleKept);
        }
      }
      const bool anyD0 = std::any_of(d0s.begin(), d0s.end(), [](const auto& c) { return c.keep || (c.flags & (1u << uc::kForDstar)) != 0; });
      const bool any3 = std::any_of(c3s.begin(), c3s.end(), [](const auto& c) { return c.keep; });
      if (!anyD0 && !any3) {
        continue;
      }
      int nFitZero = 0;
      for (const auto& [j, f] : ctx.bcFit[r]) {
        if (f.fitZero() && ctx.inside(j, rofStartMargin, rofEndMargin) && isColl(j)) {
          ++nFitZero;
        }
      }
      uint8_t sample = 1u << uc::kHasCand;
      sample |= storeRofBCs ? (1u << uc::kRofBCs) : 0;
      cand::fillRofRow(outRofs, x, sample, ctx.rofTrk[r].size(), nGood, nFitZero);
      const int rofRow = outRofs.lastIndex();
      registry.fill(HIST("hCounters"), 10);
      if (storeRofBCs) {
        cand::fillRofBCRows(outRofBCs, rofRow, rofBCs, ctx.bcRows[r]);
        registry.fill(HIST("hCounters"), 11, ctx.bcRows[r].size());
      }
      std::vector<int> d0Row(d0s.size(), -1);
      for (size_t ic = 0; ic < d0s.size(); ++ic) {
        const auto& c = d0s[ic];
        if (!c.keep && (c.flags & (1u << uc::kForDstar)) == 0) {
          continue;
        }
        if (c.keep) {
          registry.fill(HIST("hCands"), kChD0, c.pclass, 1);
          registry.fill(HIST("hCands"), kChD0, c.pclass, 2, c.weight);
        }
        fillD0(rofRow, c, tracks);
        d0Row[ic] = outD0.lastIndex();
      }
      for (const auto& ds : dstars) {
        const auto& s = softs[ds.soft];
        const auto t = tracks.iteratorAt(s.row);
        uint8_t fl = 0;
        fl |= s.pv ? (1u << o2::aod::upcpair::kPV) : 0;
        fl |= s.vtx < 0 ? (1u << o2::aod::upcpair::kOrphan) : 0;
        fl |= s.range ? (1u << o2::aod::upcpair::kTimeRange) : 0;
        fl |= s.tof ? (1u << o2::aod::upcpair::kTOF) : 0;
        fl |= s.sign > 0 ? (1u << o2::aod::upcpair::kPositive) : 0;
        const bool hasTpc = (t.detectorMap() & o2::aod::track::TPC) != 0;
        outDstar(d0Row[ds.d0], truncateMantissa(ds.deltaM, 18), truncateMantissa(s.pt, B14), truncateMantissa(s.eta, B14),
                 truncateMantissa(s.phi, B14), truncateMantissa(s.dcaXY, B14), truncateMantissa(s.dcaXYErr, B10), fl,
                 hasTpc ? cand::packNSigma(s.ns[2]) : static_cast<int8_t>(-128), t.itsClusterSizes(), t.tpcNClsFound(),
                 truncateMantissa(t.itsChi2NCl(), B10));
        registry.fill(HIST("hCands"), kChDstar, d0s[ds.d0].pclass, 1);
        registry.fill(HIST("hCands"), kChDstar, d0s[ds.d0].pclass, 2);
      }
      for (const auto& c : c3s) {
        if (!c.keep) {
          continue;
        }
        for (int ch = kChKPiPi; ch <= kChPKPi; ++ch) {
          const uint8_t bits = ch == kChKPiPi ? (1u << uc::kKPiPi) : (ch == kChKKPi ? ((1u << uc::kKKPi0) | (1u << uc::kKKPi2)) : ((1u << uc::kPKPi) | (1u << uc::kPiKP)));
          if ((c.hyp & bits) != 0) {
            registry.fill(HIST("hCands"), ch, c.pclass, 1);
            registry.fill(HIST("hCands"), ch, c.pclass, 2, c.weight);
          }
        }
        if ((c.hyp & (1u << uc::kKPiPi)) != 0u) {
          fill3P(outKPiPi, rofRow, c, c.hyp & (1u << uc::kKPiPi), tracks);
        }
        if ((c.hyp & ((1u << uc::kKKPi0) | (1u << uc::kKKPi2))) != 0u) {
          fill3P(outKKPi, rofRow, c, c.hyp & ((1u << uc::kKKPi0) | (1u << uc::kKKPi2)), tracks);
        }
        if ((c.hyp & ((1u << uc::kPKPi) | (1u << uc::kPiKP))) != 0u) {
          fill3P(outPKPi, rofRow, c, c.hyp & ((1u << uc::kPKPi) | (1u << uc::kPiKP)), tracks);
        }
      }
    }
  }

  // ---- output rows
  template <typename C>
  auto candColumns(const C& c)
  {
    return std::make_tuple(c.hyp, c.flags, c.weight, truncateMantissa(c.sv[0], B14), truncateMantissa(c.sv[1], B14), truncateMantissa(c.sv[2], B14),
                           truncateMantissa(c.chi2, B10), truncateMantissa(c.beam.decLenXY, B14), truncateMantissa(c.beam.decLenXYErr, B10),
                           truncateMantissa(c.beam.cosPAXY, B14), truncateMantissa(c.pv.decLen, B14), truncateMantissa(c.pv.decLenErr, B10),
                           truncateMantissa(c.pv.decLenXY, B14), truncateMantissa(c.pv.cosPA, B14), truncateMantissa(c.pv.cosPAXY, B14),
                           c.pvNContrib, c.pvMode, truncateMantissa(c.rf.decLen, B14), truncateMantissa(c.rf.decLenErr, B10),
                           truncateMantissa(c.rf.decLenXY, B14), truncateMantissa(c.rf.cosPA, B14), truncateMantissa(c.rf.cosPAXY, B14),
                           c.rfNContrib, c.time.t, c.time.err, c.time.bc, c.quiet, truncateMantissa(c.ft0A, B10), truncateMantissa(c.ft0C, B10),
                           truncateMantissa(c.fv0A, B10), truncateMantissa(c.zna, B10), truncateMantissa(c.znc, B10), c.nVtxOther,
                           c.maxContribOther);
  }

  auto prongColumns(const CandTrack& l, const o2::track::TrackParCov& atSv, SkimTracks const& tracks)
  {
    const auto t = tracks.iteratorAt(l.row);
    uint8_t fl = 0;
    fl |= l.pv ? (1u << o2::aod::upcpair::kPV) : 0;
    fl |= l.vtx < 0 ? (1u << o2::aod::upcpair::kOrphan) : 0;
    fl |= l.range ? (1u << o2::aod::upcpair::kTimeRange) : 0;
    fl |= l.tof ? (1u << o2::aod::upcpair::kTOF) : 0;
    fl |= l.sign > 0 ? (1u << o2::aod::upcpair::kPositive) : 0;
    return std::make_tuple(truncateMantissa(atSv.getPt(), B14), truncateMantissa(atSv.getEta(), B14), truncateMantissa(atSv.getPhi(), B14),
                           truncateMantissa(l.dcaXY, B14), truncateMantissa(l.dcaXYErr, B10), l.t, l.tRes, fl, truncateMantissa(t.tpcSignal(), B10),
                           truncateMantissa(t.tpcInnerParam(), B14), cand::packNSigma(l.ns[2]), cand::packNSigma(l.ns[3]),
                           cand::packNSigma(l.ns[4]), t.itsClusterSizes(), t.tpcNClsFound(), t.tpcNClsCrossedRows(),
                           truncateMantissa(t.itsChi2NCl(), B10), truncateMantissa(t.tpcChi2NCl(), B10));
  }

  void fillD0(int rofRow, const Cand<2>& c, SkimTracks const& tracks)
  {
    auto all = std::tuple_cat(std::make_tuple(rofRow), candColumns(c), prongColumns(prongs[c.leg[0]], c.atSv[0], tracks),
                              prongColumns(prongs[c.leg[1]], c.atSv[1], tracks));
    std::apply([&](auto... a) { outD0(a...); }, all);
  }

  template <typename Cursor>
  void fill3P(Cursor& out, int rofRow, const Cand<3>& c, uint8_t hyp, SkimTracks const& tracks)
  {
    auto cols = candColumns(c);
    std::get<0>(cols) = hyp; // only the bits of this final state
    auto all = std::tuple_cat(std::make_tuple(rofRow), cols, prongColumns(prongs[c.leg[0]], c.atSv[0], tracks),
                              prongColumns(prongs[c.leg[1]], c.atSv[1], tracks), prongColumns(prongs[c.leg[2]], c.atSv[2], tracks));
    std::apply([&](auto... a) { out(a...); }, all);
  }
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<UpcRofCharmProducer>(cfgc)};
}
