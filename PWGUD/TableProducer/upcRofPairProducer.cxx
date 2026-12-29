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

/// \file upcRofPairProducer.cxx
/// \brief Two-track candidates of coherent photoproduction from the upc-rof-skim derived data (UPCRofTables.h), built ROF by ROF
///        without any vertex requirement, written to UPCPairTables.h with the zero-bias normalisation samples and the histograms.
///
/// Per data frame:
///   - colliding bunches per run (UPCLumiBunches), accidental FT0 activity per BC position (stored RCT empty ROFs)
///   - per stored ROF: good tracks (ITS+TPC, all 3 ITS inner-barrel layers, TPC clusters, |eta|, pT), propagated to the beam line (mean
///     vertex of the run, no material); all pairs with pair pT < pairPtMax and the pair BC inside the ROF margins; hypothesis bits from the
///     TPC nsigma of the two legs (the only species-dependent cut) and the mass windows; prescale of the busy ROFs (weight 1 / p), never for
///     ee and the ee tag-and-probe; two-track DCA (DCAFitterN), quiet test of the pair BC (core::quietTest, window clipped to the ROF +-1),
///     FIT / ZN at the pair BC, vertex topology and the environment without the pair
///   - UPCPairRofs rows for the ROFs with a stored pair and for the zero-bias samples; UPCPairRofBCs rows for the ROFs with an ee / mumu /
///     probe pair and for the 1% zero-bias sample
/// Histograms (A-G of JPSI_EE_DATA_PLAN.md 6.6):
///   A perRun/<run>/hLumiBunch, hEnvLumi   per (bunch, TF bin, RCT): crossings and ZN counts (mu), and the stored-ROF crossings without FT0
///                                         activity per environment class (good tracks, vertices) of the ROF
///   B accid/                              accidental FT0 / ZN / FIT-zero activity per colliding / non-colliding BC position (empty ROFs)
///   C closure/                            quiet-test closure on TOF vertices (truth: TOF BC +-1; estimate: non-TOF time, 3 sigma rule)
///   D pairTime/                           one-TOF-leg pairs: (t_noTOF - t_TOF) / sigma vs pT
///   E hCounters, hPairsCand/Stored        bookkeeping, pairs per hypothesis and prescale class before / after the prescale
///   F pid/hTpc                            TPC dE/dx vs p_inner and eta of the good tracks of quiet ROFs
///   G pairs/hPairs                        pairs per hypothesis before the prescale and the mass windows
/// \author Minjung Kim (CERN)

#include "PWGUD/Core/UPCRofCandHelpers.h"
#include "PWGUD/Core/UPCRofReaderCore.h"
#include "PWGUD/DataModel/UPCPairTables.h"
#include "PWGUD/DataModel/UPCRofTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/PhysicsConstants.h>
#include <DCAFitter/DCAFitterN.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>
#include <ReconstructionDataFormats/TrackParametrizationWithError.h>

#include <TH1.h>
#include <THnSparse.h>
#include <TList.h>
#include <TString.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;
namespace core = o2::upc::rofreader;
namespace cand = o2::upc::rofcand;

namespace
{
using SkimTracks = soa::Join<aod::UPCTracks, aod::UPCTracksCov, aod::UPCTracksExtra, aod::UPCTracksPID>;

constexpr int NBC = cand::NBC;
constexpr int NHyp = o2::aod::upcpair::kNHypotheses;
constexpr std::array<double, 5> SpeciesMass = {o2::constants::physics::MassElectron, o2::constants::physics::MassMuon,
                                               o2::constants::physics::MassPionCharged, o2::constants::physics::MassKaonCharged,
                                               o2::constants::physics::MassProton};
constexpr std::array<int, NHyp> HypSpecies = {0, 1, 2, 3, 4, 0}; // species index of each hypothesis (probe: electrons)
using Leg = cand::CandTrack;
using cand::truncateMantissa;

/// one stored pair before the output
struct PairOut {
  uint8_t hypMask = 0;
  float weight = 1.f;
  uint8_t topo = 0;
  float dcaPair = -1.f, dcaPairNorm = -1.f, chi2 = -1.f;
  uint8_t fitStatus = 1;
  float dz = 0, dtPull = 0, pairTime = 0, pairTimeErr = 0;
  int16_t pairBC = 0;
  uint8_t quietFlags = 0;
  float w3 = 0, w4 = 0;
  float ft0A = -1, ft0C = -1, fv0A = -1, zna = -999, znc = -999;
  uint8_t nActive3 = 0, nVtxOther = 0;
  uint16_t maxContribOther = 0;
  int l1 = -1, l2 = -1; // indices in the ROF leg list
};
} // namespace

struct UpcRofPairProducer {
  Produces<aod::UPCPairRofs> outRofs;
  Produces<aod::UPCPairRofBCs> outRofBCs;
  Produces<aod::UPCPairs> outPairs;

  // legs (common to every hypothesis)
  Configurable<float> legPtMin{"legPtMin", 0.1f, "leg pT min (GeV/c)"};
  Configurable<float> legEtaMax{"legEtaMax", 0.9f, "leg |eta| max"};
  Configurable<int> legMinTpcCls{"legMinTpcCls", 70, "leg TPC clusters (found) min"};
  Configurable<int> legMinIBLayers{"legMinIBLayers", 0, "leg ITS inner-barrel layers with a cluster min (0: no requirement; ITS track still required)"};
  Configurable<int> envMinIBLayers{"envMinIBLayers", 3, "ITS inner-barrel layers min of the good tracks counted for the ROF environment (nGood: luminosity classes, prescale)"};
  Configurable<float> legNSigma{"legNSigma", 3.f, "|TPC nsigma| max of the species of the hypothesis"};
  // hypotheses stored (the histograms G are filled for all of them)
  Configurable<bool> doEE{"doEE", true, "store ee pairs"};
  Configurable<bool> doMuMu{"doMuMu", true, "store mumu pairs"};
  Configurable<bool> doPiPi{"doPiPi", true, "store pipi pairs"};
  Configurable<bool> doKK{"doKK", true, "store KK pairs"};
  Configurable<bool> doPPbar{"doPPbar", true, "store p pbar pairs"};
  Configurable<bool> doEEProbe{"doEEProbe", true, "store ee tag-and-probe pairs"};
  // pairs
  Configurable<float> pairPtMax{"pairPtMax", 0.3f, "pair pT max (GeV/c)"};
  Configurable<float> mEEMin{"mEEMin", 1.0f, "ee (and probe): M min"};
  Configurable<float> mMuMuMin{"mMuMuMin", 1.98f, "mumu: M min"};
  Configurable<float> mPiPiMax{"mPiPiMax", 2.0f, "pipi: M max"};
  Configurable<float> mKKMax{"mKKMax", 2.5f, "KK: M max"};
  Configurable<float> probeTagPiReject{"probeTagPiReject", 3.f, "probe pairs: tag leg |nsigma_pi| > this"};
  Configurable<bool> requirePairBCInsideRof{"requirePairBCInsideRof", true, "pair BC inside the ROF border margins (as the luminosity)"};
  // prescale of the busy ROFs (ROF good tracks), never for ee and the probe
  Configurable<int> nGoodFull{"nGoodFull", 20, "ROF good tracks up to which every pair is stored"};
  Configurable<int> nGoodMid{"nGoodMid", 50, "ROF good tracks up to which prescaleMid applies (above: prescaleHigh)"};
  Configurable<float> prescaleMid{"prescaleMid", 50.f, "prescale factor of the middle class"};
  Configurable<float> prescaleHigh{"prescaleHigh", 200.f, "prescale factor of the busiest class"};
  Configurable<int> probeMaxGood{"probeMaxGood", 20, "probe pairs only in ROFs with up to this many good tracks"};
  // zero-bias samples
  Configurable<float> zbFraction{"zbFraction", 0.10f, "fraction of the stored ROFs in the zero-bias summary sample"};
  Configurable<float> zbBCFraction{"zbBCFraction", 0.01f, "fraction of the stored ROFs in the zero-bias sample with BC rows"};
  Configurable<int> hashSalt{"hashSalt", 0, "salt of the deterministic prescale / sampling decisions"};
  // ROF geometry and quiet test
  Configurable<int> rofLengthCfg{"rofLengthCfg", -1, "ITS ROF length in BC (-1: from the data, fallback 594)"};
  Configurable<int> rofStartMargin{"rofStartMargin", 10, "ROF start margin (BC)"};
  Configurable<int> rofEndMargin{"rofEndMargin", 20, "ROF end margin (BC)"};
  Configurable<int> quietTofHalf{"quietTofHalf", 1, "quiet window half width around a TOF BC"};
  Configurable<int> quietMinHalf{"quietMinHalf", 3, "quiet window minimum half width (no TOF)"};
  Configurable<double> pcDefault{"pcDefault", 0.0038, "accidental FT0 activity per colliding BC position if not measurable"};
  Configurable<double> pnDefault{"pnDefault", 0.00023, "accidental FT0 activity per non-colliding BC position if not measurable"};
  // histograms
  Configurable<int> tfBinWidth{"tfBinWidth", 400000, "TF ids per luminosity time bin"};
  Configurable<int> pidMapMaxGood{"pidMapMaxGood", 4, "PID map: ROFs with up to this many good tracks"};
  Configurable<int> closMaxContrib{"closMaxContrib", 20, "closure: TOF vertices with up to this many contributors"};
  ConfigurableAxis axisMass{"axisMass", {250, 0., 5.}, "pair mass (GeV/c^2)"};
  ConfigurableAxis axisPairPt{"axisPairPt", {15, 0., 0.3}, "pair pT (GeV/c)"};
  ConfigurableAxis axisRap{"axisRap", {9, -0.9, 0.9}, "pair rapidity"};
  // beam line
  Configurable<bool> beamFromData{"beamFromData", true, "beam line (x, y) from the vertices of each data frame (else, or if too few, the CCDB MeanVertex)"};
  Configurable<int> beamNcMin{"beamNcMin", 5, "beam from data: vertices with at least this many contributors"};
  Configurable<int> beamMinVtx{"beamMinVtx", 10, "beam from data: minimum number of such vertices in the data frame"};
  // CCDB
  Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "CCDB url"};

  Service<o2::ccdb::BasicCCDBManager> ccdb{};
  HistogramRegistry registry{"registry", {}, OutputObjHandlingPolicy::AnalysisObject};
  OutputObj<TList> perRun{"perRun"};

  o2::vertexing::DCAFitterN<2> fitter;
  cand::RunConditions cond;
  cand::CollidingMask collMask;
  cand::DFContext ctx;
  struct RunHists {
    THnSparseD* lumiBunch = nullptr; // bunch, TF bin, RCT, quantity
    THnSparseD* envLumi = nullptr;   // bunch, TF bin, RCT, good-track class, vertex class
  };
  std::map<int, RunHists> runHists;

  cand::TrackCuts legCuts;
  cand::TrackCuts envCuts; // tracks counted in nGood (environment); same as legCuts except the ITS inner-barrel requirement

  void init(InitContext&)
  {
    legCuts.requireTPC = true;
    legCuts.minIBLayers = legMinIBLayers;
    legCuts.minTpcCls = legMinTpcCls;
    legCuts.ptMin = legPtMin;
    legCuts.etaMax = legEtaMax;
    envCuts = legCuts;
    envCuts.minIBLayers = envMinIBLayers;

    ccdb->setURL(ccdbUrl.value);
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    ccdb->setFatalWhenNull(false);

    fitter.setPropagateToPCA(true);
    fitter.setMaxR(200.f);
    fitter.setMaxDZIni(4.f);
    fitter.setMinParamChange(1e-3);
    fitter.setMinRelChi2Change(0.9);
    fitter.setUseAbsDCA(false);

    perRun.setObject(new TList());
    perRun->SetOwner(true);

    const std::vector<std::string> cnt = {"DFs", "ROFs", "ROFs stored", "ROFs stored RCT in-TF", "tracks", "good tracks", "legs propagation failed",
                                          "pairs (pT, margins)", "pairs with a hypothesis", "pairs stored", "pair ROF rows", "ZB ROFs", "ZB-BC ROFs",
                                          "BC rows", "fit converged", "fit no candidate", "fit failure"};
    auto h = registry.add<TH1>("hCounters", "bookkeeping", HistType::kTH1D, {{static_cast<int>(cnt.size()), -0.5, cnt.size() - 0.5}});
    for (size_t i = 0; i < cnt.size(); ++i) {
      h->GetXaxis()->SetBinLabel(i + 1, cnt[i].c_str());
    }
    const AxisSpec axHyp{NHyp, -0.5, NHyp - 0.5, "hypothesis (ee, #mu#mu, #pi#pi, KK, p#bar{p}, ee probe)"};
    const AxisSpec axCls{3, -0.5, 2.5, "prescale class"};
    registry.add("hPairsCand", "pairs with the hypothesis bit (before prescale)", HistType::kTH2D, {axHyp, axCls});
    registry.add("hPairsStored", "stored pairs", HistType::kTH2D, {axHyp, axCls});
    registry.add("hPairsStoredW", "stored pairs, weighted", HistType::kTH2D, {axHyp, axCls});
    // B: accidental activity per BC position of the stored RCT empty ROFs
    registry.add("accid/hAccid", "empty ROFs: 0 FT0 active, 1 positions, 2 ZNA, 3 ZNC, 4 ZNA&ZNC, 5 FIT zero, 6 no FIT record;category;colliding",
                 HistType::kTH2D, {{7, -0.5, 6.5}, {2, -0.5, 1.5}});
    registry.add("accid/hZNE", "empty ROFs, colliding positions with ZN;ZNA energy;ZNC energy", HistType::kTH2F, {{200, -10., 190.}, {200, -10., 190.}});
    // C: closure of the quiet test on TOF vertices
    registry.add("closure/hClos", "TOF vertices: 0 truth quiet, 1 estimate (weighted), 2 estimate (unweighted), 3 vertices;n contributors;category",
                 HistType::kTH2D, {{21, -0.5, 20.5}, {4, -0.5, 3.5}});
    registry.add("closure/hTimePull", "TOF vertices: (t_{noTOF} - t_{TOF}) / #sigma;n contributors;pull", HistType::kTH2F, {{21, -0.5, 20.5}, {200, -10., 10.}});
    // D: pair time
    registry.add("pairTime/hPull", "one-TOF-leg pairs: (t_{noTOF leg} - t_{TOF leg}) / #sigma;p_{T} of the non-TOF leg (GeV/c);pull", HistType::kTH2F,
                 {{30, 0., 3.}, {200, -10., 10.}});
    // F: PID map
    registry.add("pid/hTpc", "good tracks of quiet ROFs;p_{inner} (GeV/c);TPC dE/dx;#eta", HistType::kTH3F, {{250, 0., 5.}, {200, 0., 200.}, {9, -0.9, 0.9}});
    registry.add("beam/hBeamXY", "beam position per data frame (from the vertices);x (#mum);y (#mum)", HistType::kTH2F, {{400, -2000., 2000.}, {400, -2000., 2000.}});
    registry.add("beam/hSource", "beam position per data frame: 0 data, 1 CCDB", HistType::kTH1D, {{2, -0.5, 1.5}});
    // G: pairs per hypothesis before the prescale and the mass windows
    registry.add("pairs/hPairs", "pairs;hypothesis;charge (0 OS, 1 LS);environment (good tracks <=2, 3-20, 21-50, >50);topology;ZN class (0 0n0n, 1 0nXn, 2 Xn0n, 3 XnXn);M;p_{T};y",
                 HistType::kTHnSparseF,
                 {axHyp, {2, -0.5, 1.5}, {4, -0.5, 3.5}, {6, -0.5, 5.5}, {4, -0.5, 3.5}, axisMass, axisPairPt, axisRap});
  }

  RunHists& hists(int run)
  {
    auto it = runHists.find(run);
    if (it != runHists.end()) {
      return it->second;
    }
    auto* list = new TList();
    list->SetName(Form("%d", run));
    list->SetOwner(true);
    perRun->Add(list);
    RunHists r;
    const int nTf = 64;
    {
      const std::array<int, 4> nb = {NBC, nTf, 2, 6};
      const std::array<double, 4> lo = {-0.5, -0.5, -0.5, -0.5}, hi = {NBC - 0.5, nTf - 0.5, 1.5, 5.5};
      r.lumiBunch = new THnSparseD("hLumiBunch", "per (bunch, TF bin, RCT): 0 crossings, 1 ZNA or ZNC, 2 ZNA, 3 ZNC, 4 TVX, 5 TCE;bunch;TF bin;RCT;quantity",
                                   4, nb.data(), lo.data(), hi.data());
    }
    {
      const std::array<int, 5> nb = {NBC, nTf, 2, 22, 3};
      const std::array<double, 5> lo = {-0.5, -0.5, -0.5, -0.5, -0.5}, hi = {NBC - 0.5, nTf - 0.5, 1.5, 21.5, 2.5};
      r.envLumi = new THnSparseD("hEnvLumi", "stored in-TF ROFs: colliding crossings inside the ROF margins without FT0 activity (veto or FIT zero);bunch;TF bin;RCT;good tracks (21: >20);vertices (2: >=2)",
                                 5, nb.data(), lo.data(), hi.data());
    }
    list->Add(r.lumiBunch);
    list->Add(r.envLumi);
    return runHists[run] = r;
  }

  void process(aod::UPCRofs const& rofs, aod::UPCRofBCs const& rofBCs, aod::UPCVtxs const& vtxs, SkimTracks const& tracks,
               aod::UPCLumiBunches const& lumis)
  {
    registry.fill(HIST("hCounters"), 0);
    const int nRof = rofs.size();
    if (nRof == 0) {
      return;
    }

    // ---- colliding bunches per run, luminosity counters (A)
    std::map<std::pair<int, std::array<int, 4>>, double> lumiAcc;
    for (const auto& l : lumis) {
      collMask.add(l.runNumber(), l.bcInOrbit());
      const int tfb = std::min<int>(l.tfId() / tfBinWidth, 63);
      const int rct = (l.lumiFlags() & o2::aod::upclumi::kLumiRct) != 0 ? 1 : 0;
      const std::array<int, 6> q = {l.nCross(), l.nZNAorC(), l.nZNA(), l.nZNC(), l.nTVX(), l.nTCE()};
      for (int k = 0; k < 6; ++k) {
        if (q[k] > 0) {
          lumiAcc[{l.runNumber(), {l.bcInOrbit(), tfb, rct, k}}] += q[k];
        }
      }
    }
    for (const auto& [key, w] : lumiAcc) {
      const std::array<double, 4> x = {static_cast<double>(key.second[0]), static_cast<double>(key.second[1]), static_cast<double>(key.second[2]),
                                       static_cast<double>(key.second[3])};
      hists(key.first).lumiBunch->Fill(x.data(), w);
    }

    // ---- grouping by ROF, ROF length
    ctx.build(rofs, rofBCs, vtxs, tracks, rofLengthCfg);
    const int rofLength = ctx.rofLength;
    const auto& bcFit = ctx.bcFit;
    const auto& rofVtx = ctx.rofVtx;
    const auto& rofTrk = ctx.rofTrk;
    auto insideRof = [&](int j) { return ctx.inside(j, rofStartMargin, rofEndMargin); };
    registry.fill(HIST("hCounters"), 1, nRof);
    registry.fill(HIST("hCounters"), 4, tracks.size());
    std::array<float, 2> beamXY{};
    const bool beamData = beamFromData && cand::beamFromVertices(vtxs, beamNcMin, beamMinVtx, beamXY);
    registry.fill(HIST("beam/hSource"), beamData ? 0 : 1);
    if (beamData) {
      registry.fill(HIST("beam/hBeamXY"), beamXY[0] * 1e4, beamXY[1] * 1e4);
    }

    // ---- accidental activity in the stored RCT empty ROFs (B)
    const auto accid = cand::measureAccidental(rofs, ctx, collMask, [&](int cat, bool c, int row) {
      registry.fill(HIST("accid/hAccid"), cat, c);
      if (c && row >= 0 && (cat == cand::kAccZNA || cat == cand::kAccZNC)) {
        // once per position with ZN: at the ZNA entry, or at the ZNC entry without ZNA
        const auto b = rofBCs.iteratorAt(row);
        if (cat == cand::kAccZNA || (b.bcFlags() & o2::aod::upcrofbc::kBcZNA) == 0) {
          registry.fill(HIST("accid/hZNE"), b.znaEnergy(), b.zncEnergy());
        }
      }
    });
    const double pc = accid.pc(pcDefault), pn = accid.pn(pnDefault);
    const core::WindowRule rule3{.tofHalf = quietTofHalf, .nSigma = 3., .minHalf = quietMinHalf, .fallbackHalf = 6};
    const core::WindowRule rule4{.tofHalf = quietTofHalf, .nSigma = 4., .minHalf = quietMinHalf, .fallbackHalf = 6};

    // ---- closure of the quiet test on TOF vertices (C)
    for (const auto& v : vtxs) {
      const int r = v.upcRofId();
      if (r < 0 || r >= nRof || v.nTofContrib() == 0 || v.numContrib() > closMaxContrib) {
        continue;
      }
      const auto x = rofs.iteratorAt(r);
      const int bcTof = v.bcInRof() + v.tofBcOffset();
      if ((x.rofFlags() & o2::aod::upcrof::kRofGood) != o2::aod::upcrof::kRofGood || !insideRof(bcTof)) {
        continue;
      }
      const auto isColl = collMask.forRof(x.runNumber(), x.rofBC());
      const int nc = v.numContrib();
      registry.fill(HIST("closure/hClos"), nc, 3);
      double w = 0.;
      if (core::quietTest(bcFit[r], isColl, core::Window{.ctr = bcTof, .half = static_cast<double>(quietTofHalf)}, false, rofLength, pc, pn, w)) {
        registry.fill(HIST("closure/hClos"), nc, 0);
      }
      const auto& tm = ctx.vtxNoTof[v.globalIndex()];
      if (tm.valid()) {
        registry.fill(HIST("closure/hTimePull"), nc, (tm.mean() - bcTof * core::BCns) / tm.err());
        const auto win = core::quietWindow(false, 0, tm.mean(), tm.err(), v.bcInRof(), rule3);
        if (core::quietTest(bcFit[r], isColl, win, true, rofLength, pc, pn, w)) {
          registry.fill(HIST("closure/hClos"), nc, 1, w);
          registry.fill(HIST("closure/hClos"), nc, 2);
        }
      }
    }

    // ---- ROF loop
    std::map<std::pair<int, std::array<int, 5>>, double> envAcc;
    std::vector<Leg> legs;
    std::vector<PairOut> outs;
    for (int r = 0; r < nRof; ++r) {
      const auto x = rofs.iteratorAt(r);
      if ((x.rofFlags() & o2::aod::upcrof::kRofStored) == 0) {
        continue; // content not stored
      }
      registry.fill(HIST("hCounters"), 2);
      const int run = x.runNumber();
      const auto isColl = collMask.forRof(run, x.rofBC());
      const bool rctIn = (x.rofFlags() & (o2::aod::upcrof::kRofRct | o2::aod::upcrof::kRofInsideTf)) == (o2::aod::upcrof::kRofRct | o2::aod::upcrof::kRofInsideTf);
      if (rctIn) {
        registry.fill(HIST("hCounters"), 3);
      }

      // BC rows of the ROF by position
      const cand::RofBCLookup bcs(ctx, r);
      auto fitAt = [&](int j) { return bcs.fit(j); };
      int nFitZero = 0;
      for (const auto& [j, f] : bcFit[r]) {
        if (f.fitZero() && insideRof(j) && isColl(j)) {
          ++nFitZero;
        }
      }

      // good tracks, propagated to the beam line
      legs.clear();
      int nGood = 0;
      const float b = cond.bz(ccdb, run);
      auto bm = cond.beam(ccdb, run);
      if (beamData) {
        bm[0] = beamXY[0];
        bm[1] = beamXY[1];
      }
      for (const int it : rofTrk[r]) {
        const auto t = tracks.iteratorAt(it);
        if (cand::passTrack(t, envCuts)) {
          ++nGood;
        }
        if (!cand::passTrack(t, legCuts)) {
          continue;
        }
        Leg l;
        if (!cand::makeCandTrack(t, it, vtxs.size(), b, bm, l)) {
          registry.fill(HIST("hCounters"), 6);
          continue;
        }
        legs.push_back(l);
      }
      registry.fill(HIST("hCounters"), 5, nGood);
      if (nGood <= pidMapMaxGood) {
        for (const auto& l : legs) {
          const auto t = tracks.iteratorAt(l.row);
          registry.fill(HIST("pid/hTpc"), t.tpcInnerParam(), t.tpcSignal(), l.eta);
        }
      }

      // environment of the ROF for the luminosity (A)
      if ((x.rofFlags() & o2::aod::upcrof::kRofInsideTf) != 0) {
        const auto veto = x.vetoBCs();
        const int gCls = std::min(nGood, 21);
        const int vCls = std::min(static_cast<int>(x.nVtxStd()) + x.nVtxUpc(), 2);
        const int tfb = std::min<int>(x.tfId() / tfBinWidth, 63);
        const int b0 = static_cast<int>(x.rofBC() % NBC);
        for (int j = rofStartMargin + 1; j < rofLength - rofEndMargin; ++j) {
          if (!isColl(j) || std::find(veto.begin(), veto.end(), j) != veto.end()) {
            continue;
          }
          const auto* f = fitAt(j);
          if (f && f->fitZero()) {
            continue;
          }
          envAcc[{run, {(b0 + j) % NBC, tfb, (x.rofFlags() & o2::aod::upcrof::kRofRct) != 0 ? 1 : 0, gCls, vCls}}] += 1.;
        }
      }

      // pairs
      const int pcls = nGood <= nGoodFull ? 0 : (nGood <= nGoodMid ? 1 : 2);
      const double pKeep = pcls == 0 ? 1. : 1. / (pcls == 1 ? prescaleMid : prescaleHigh);
      const int envCls = nGood <= 2 ? 0 : (nGood <= 20 ? 1 : (nGood <= 50 ? 2 : 3));
      outs.clear();
      bool needBCs = false;
      for (size_t i1 = 0; i1 < legs.size(); ++i1) {
        for (size_t i2 = i1 + 1; i2 < legs.size(); ++i2) {
          const Leg* a = &legs[i1];
          const Leg* c = &legs[i2];
          const bool os = a->sign != c->sign;
          if (os && a->sign < 0) {
            std::swap(a, c); // OS: leg 1 positive
          }
          const double px = a->p[0] + c->p[0], py = a->p[1] + c->p[1], pz = a->p[2] + c->p[2];
          const double pt = std::hypot(px, py);
          if (pt >= pairPtMax) {
            continue;
          }
          // pair time and BC
          PairOut o;
          const auto ct = cand::candidateTime({a, c});
          o.pairTime = ct.t;
          o.pairTimeErr = ct.err;
          o.pairBC = ct.bc;
          if (requirePairBCInsideRof && !insideRof(o.pairBC)) {
            continue;
          }
          registry.fill(HIST("hCounters"), 7);
          // topology
          const auto pvBoth = a->pv && c->pv;
          if (a->vtx < 0 && c->vtx < 0) {
            o.topo = 5;
          } else if (a->vtx < 0 || c->vtx < 0) {
            o.topo = 4;
          } else if (a->vtx != c->vtx) {
            o.topo = 3;
          } else if (!pvBoth) {
            o.topo = 2;
          } else {
            o.topo = vtxs.iteratorAt(a->vtx).numContrib() == 2 ? 0 : 1;
          }
          // ZN class at the pair BC
          const auto* fp = fitAt(o.pairBC);
          const bool za = fp != nullptr && (fp->flags & o2::aod::upcrofbc::kBcZNA) != 0, zc = fp != nullptr && (fp->flags & o2::aod::upcrofbc::kBcZNC) != 0;
          const int znCls = (za ? 2 : 0) + (zc ? 1 : 0);
          // hypotheses
          const uint8_t hypOn = (doEE ? 1u << o2::aod::upcpair::kEE : 0) | (doMuMu ? 1u << o2::aod::upcpair::kMuMu : 0) |
                                (doPiPi ? 1u << o2::aod::upcpair::kPiPi : 0) | (doKK ? 1u << o2::aod::upcpair::kKK : 0) |
                                (doPPbar ? 1u << o2::aod::upcpair::kPPbar : 0) | (doEEProbe ? 1u << o2::aod::upcpair::kEEProbe : 0);
          uint8_t mask = 0;
          for (int h = 0; h < NHyp; ++h) {
            const int s = HypSpecies[h];
            bool pid = false;
            if (h == o2::aod::upcpair::kEEProbe) {
              auto tag = [&](const Leg* l) { return std::fabs(l->ns[0]) < legNSigma && std::fabs(l->ns[2]) > probeTagPiReject; };
              pid = nGood <= probeMaxGood && (tag(a) || tag(c));
            } else {
              pid = std::fabs(a->ns[s]) < legNSigma && std::fabs(c->ns[s]) < legNSigma;
            }
            if (!pid) {
              continue;
            }
            const double m = SpeciesMass[s];
            const double e1 = std::sqrt(m * m + a->p[0] * a->p[0] + a->p[1] * a->p[1] + a->p[2] * a->p[2]);
            const double e2 = std::sqrt(m * m + c->p[0] * c->p[0] + c->p[1] * c->p[1] + c->p[2] * c->p[2]);
            const double e = e1 + e2;
            const double mm = std::sqrt(std::max(e * e - px * px - py * py - pz * pz, 0.));
            const double y = 0.5 * std::log((e + pz) / (e - pz));
            registry.fill(HIST("pairs/hPairs"), h, os ? 0 : 1, envCls, o.topo, znCls, mm, pt, y);
            bool win = true;
            switch (h) {
              case o2::aod::upcpair::kEE:
              case o2::aod::upcpair::kEEProbe:
                win = mm > mEEMin;
                break;
              case o2::aod::upcpair::kMuMu:
                win = mm > mMuMuMin;
                break;
              case o2::aod::upcpair::kPiPi:
                win = mm < mPiPiMax;
                break;
              case o2::aod::upcpair::kKK:
                win = mm < mKKMax;
                break;
              default:
                break;
            }
            if (win && (hypOn & (1u << h)) != 0u) {
              mask |= 1u << h;
            }
          }
          if (mask == 0) {
            continue;
          }
          registry.fill(HIST("hCounters"), 8);
          const bool unprescaled = (mask & ((1u << o2::aod::upcpair::kEE) | (1u << o2::aod::upcpair::kEEProbe))) != 0u;
          const double p = unprescaled ? 1. : pKeep;
          for (int h = 0; h < NHyp; ++h) {
            if ((mask & (1u << h)) != 0u) {
              registry.fill(HIST("hPairsCand"), h, pcls);
            }
          }
          // D: pair time with one TOF leg
          if (a->tof != c->tof) {
            const Leg* tl = a->tof ? a : c;
            const Leg* nl = a->tof ? c : a;
            if (nl->tSigma > 0) {
              registry.fill(HIST("pairTime/hPull"), nl->pt, (nl->t - tl->t) / nl->tSigma);
            }
          }
          if (p < 1. && cand::hashUniform(x.rofBC(), (static_cast<uint64_t>(a->row) << 32) | static_cast<uint64_t>(c->row), hashSalt) >= p) {
            continue;
          }
          o.hypMask = mask;
          o.weight = static_cast<float>(1. / p);
          for (int h = 0; h < NHyp; ++h) {
            if ((mask & (1u << h)) != 0u) {
              registry.fill(HIST("hPairsStored"), h, pcls);
              registry.fill(HIST("hPairsStoredW"), h, pcls, o.weight);
            }
          }
          o.l1 = static_cast<int>(a - legs.data());
          o.l2 = static_cast<int>(c - legs.data());
          // two-track DCA
          try {
            const int nCand = fitter.process(a->par, c->par);
            if (nCand > 0 && !fitter.isPropagationFailure()) {
              const auto& t1 = fitter.getTrack(0);
              const auto& t2 = fitter.getTrack(1);
              const auto x1 = t1.getXYZGlo(), x2 = t2.getXYZGlo();
              const std::array<double, 3> d = {x1.X() - x2.X(), x1.Y() - x2.Y(), x1.Z() - x2.Z()};
              const double dd = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
              std::array<float, 21> c1{}, c2{};
              t1.getCovXYZPxPyPzGlo(c1);
              t2.getCovXYZPxPyPzGlo(c2);
              // lower-triangle xyz block: xx, yx, yy, zx, zy, zz
              auto proj = [&](const std::array<float, 21>& cc) {
                if (dd <= 0) {
                  return 0.;
                }
                const std::array<double, 3> u = {d[0] / dd, d[1] / dd, d[2] / dd};
                return u[0] * u[0] * cc[0] + 2 * u[0] * u[1] * cc[1] + u[1] * u[1] * cc[2] + 2 * u[0] * u[2] * cc[3] + 2 * u[1] * u[2] * cc[4] +
                       u[2] * u[2] * cc[5];
              };
              const double s2 = proj(c1) + proj(c2);
              o.dcaPair = static_cast<float>(dd);
              o.dcaPairNorm = s2 > 0 ? static_cast<float>(dd / std::sqrt(s2)) : -1.f;
              o.chi2 = fitter.getChi2AtPCACandidate();
              o.fitStatus = 0;
              registry.fill(HIST("hCounters"), 14);
            } else {
              o.fitStatus = nCand > 0 ? 2 : 1;
              registry.fill(HIST("hCounters"), nCand > 0 ? 16 : 15);
            }
          } catch (...) {
            o.fitStatus = 2;
            registry.fill(HIST("hCounters"), 16);
          }
          o.dz = a->zDca - c->zDca;
          const double st = std::hypot(a->tSigma, c->tSigma);
          o.dtPull = st > 0 ? static_cast<float>((a->t - c->t) / st) : 0.f;
          // quiet test of the pair BC (window clipped to the ROF +- 1)
          const bool hasTof = a->tof || c->tof;
          double w = 0.;
          if (core::quietTest(bcFit[r], isColl, core::quietWindow(hasTof, o.pairBC, o.pairTime, o.pairTimeErr, o.pairBC, rule3), true, rofLength, pc, pn, w)) {
            o.quietFlags |= 1u << o2::aod::upcpair::kQuiet3Sigma;
            o.w3 = static_cast<float>(w);
          }
          if (core::quietTest(bcFit[r], isColl, core::quietWindow(hasTof, o.pairBC, o.pairTime, o.pairTimeErr, o.pairBC, rule4), true, rofLength, pc, pn, w)) {
            o.quietFlags |= 1u << o2::aod::upcpair::kQuiet4Sigma;
            o.w4 = static_cast<float>(w);
          }
          if (fp) {
            o.ft0A = fp->a;
            o.ft0C = fp->c;
            o.fv0A = fp->v;
            const auto bcRow = rofBCs.iteratorAt(bcs.row(o.pairBC));
            o.zna = bcRow.znaEnergy();
            o.znc = bcRow.zncEnergy();
          }
          for (int j = o.pairBC - 3; j <= o.pairBC + 3; ++j) {
            const auto* f = fitAt(j);
            if (f != nullptr && f->ft0Active()) {
              ++o.nActive3;
            }
          }
          // environment without the pair
          int nOther = 0, maxOther = 0;
          for (const int iv : rofVtx[r]) {
            if (iv == a->vtx || iv == c->vtx) {
              continue;
            }
            ++nOther;
            maxOther = std::max<int>(maxOther, vtxs.iteratorAt(iv).numContrib());
          }
          o.nVtxOther = static_cast<uint8_t>(std::min(nOther, 255));
          o.maxContribOther = static_cast<uint16_t>(maxOther);
          if ((mask & ((1u << o2::aod::upcpair::kEE) | (1u << o2::aod::upcpair::kMuMu) | (1u << o2::aod::upcpair::kEEProbe))) != 0u) {
            needBCs = true;
          }
          outs.push_back(o);
        }
      }

      // zero-bias samples and the ROF row
      const double u = cand::hashUniform(x.rofBC(), 0xFFFFFFFFULL, hashSalt + 1);
      const bool zb = u < zbFraction, zbBC = u < zbBCFraction;
      if (outs.empty() && !zb) {
        continue;
      }
      const bool withBCs = needBCs || zbBC;
      uint8_t sample = 0;
      sample |= outs.empty() ? 0 : (1u << o2::aod::upcpair::kHasPair);
      sample |= zb ? (1u << o2::aod::upcpair::kZB) : 0;
      sample |= zbBC ? (1u << o2::aod::upcpair::kZBBCs) : 0;
      sample |= withBCs ? (1u << o2::aod::upcpair::kRofBCs) : 0;
      cand::fillRofRow(outRofs, x, sample, rofTrk[r].size(), nGood, nFitZero);
      const int rofRow = outRofs.lastIndex();
      registry.fill(HIST("hCounters"), 10);
      if (zb) {
        registry.fill(HIST("hCounters"), 11);
      }
      if (zbBC) {
        registry.fill(HIST("hCounters"), 12);
      }
      if (withBCs) {
        cand::fillRofBCRows(outRofBCs, rofRow, rofBCs, ctx.bcRows[r]);
        registry.fill(HIST("hCounters"), 13, ctx.bcRows[r].size());
      }
      for (const auto& o : outs) {
        fillPair(rofRow, o, legs[o.l1], legs[o.l2], tracks, vtxs);
      }
      registry.fill(HIST("hCounters"), 9, outs.size());
    }
    for (const auto& [key, w] : envAcc) {
      const std::array<double, 5> xx = {static_cast<double>(key.second[0]), static_cast<double>(key.second[1]), static_cast<double>(key.second[2]),
                                        static_cast<double>(key.second[3]), static_cast<double>(key.second[4])};
      hists(key.first).envLumi->Fill(xx.data(), w);
    }
  }

  /// one UPCPairs row
  void fillPair(int rofRow, const PairOut& o, const Leg& l1, const Leg& l2, SkimTracks const& tracks, aod::UPCVtxs const& vtxs)
  {
    constexpr int B14 = 14, B10 = 10;
    auto leg = [&](const Leg& l) {
      const auto t = tracks.iteratorAt(l.row);
      uint8_t fl = 0;
      fl |= l.pv ? (1u << o2::aod::upcpair::kPV) : 0;
      fl |= l.vtx < 0 ? (1u << o2::aod::upcpair::kOrphan) : 0;
      fl |= l.range ? (1u << o2::aod::upcpair::kTimeRange) : 0;
      fl |= l.tof ? (1u << o2::aod::upcpair::kTOF) : 0;
      fl |= l.sign > 0 ? (1u << o2::aod::upcpair::kPositive) : 0;
      int8_t mode = -1;
      uint16_t nc = 0;
      uint8_t ntof = 0;
      float vz = -999.f;
      int16_t vbc = -999;
      if (l.vtx >= 0) {
        const auto v = vtxs.iteratorAt(l.vtx);
        mode = (v.vtxFlags() & o2::aod::upcvtx::kVtxUPCMode) != 0 ? 1 : 0;
        nc = v.numContrib();
        ntof = v.nTofContrib();
        vz = v.posZ();
        vbc = static_cast<int16_t>(v.bcInRof() + v.tofBcOffset());
      }
      return std::make_tuple(truncateMantissa(l.pt, B14), truncateMantissa(l.eta, B14), truncateMantissa(l.phi, B14), truncateMantissa(l.dcaXY, B14),
                             truncateMantissa(l.dcaXYErr, B10), truncateMantissa(l.zDca, B14), l.t, l.tRes, fl, truncateMantissa(t.tpcSignal(), B10),
                             truncateMantissa(t.tpcInnerParam(), B14), cand::packNSigma(l.ns[0]), cand::packNSigma(l.ns[1]), cand::packNSigma(l.ns[2]),
                             cand::packNSigma(l.ns[3]), cand::packNSigma(l.ns[4]), t.itsClusterSizes(), t.tpcNClsFound(), t.tpcNClsCrossedRows(),
                             t.tpcNClsFindable(), t.tpcNClsShared(), truncateMantissa(t.itsChi2NCl(), B10), truncateMantissa(t.tpcChi2NCl(), B10), mode,
                             nc, ntof, truncateMantissa(vz, B14), vbc);
    };
    std::apply(
      [&](auto... a1) {
        std::apply(
          [&](auto... a2) {
            outPairs(rofRow, o.hypMask, o.weight, o.topo, truncateMantissa(o.dcaPair, B14), truncateMantissa(o.dcaPairNorm, B10),
                     truncateMantissa(o.chi2, B10), o.fitStatus, truncateMantissa(o.dz, B14), truncateMantissa(o.dtPull, B10), o.pairTime,
                     o.pairTimeErr, o.pairBC, o.quietFlags, truncateMantissa(o.w3, B14), truncateMantissa(o.w4, B14),
                     truncateMantissa(o.ft0A, B10), truncateMantissa(o.ft0C, B10), truncateMantissa(o.fv0A, B10), truncateMantissa(o.zna, B10),
                     truncateMantissa(o.znc, B10), o.nActive3, o.nVtxOther, o.maxContribOther, a1..., a2...);
          },
          leg(l2));
      },
      leg(l1));
  }
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<UpcRofPairProducer>(cfgc)};
}
