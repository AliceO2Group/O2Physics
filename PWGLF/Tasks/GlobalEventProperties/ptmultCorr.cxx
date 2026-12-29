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
///
/// \file ptmultCorr.cxx
///
/// \brief task for analysis of charged-particle RAA at midrapidity in light-ion collisions
/// \author Abhi Modak (abhi.modak@cern.ch)
/// \since October 01, 2025

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/CCDB/RCTSelectionFlags.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CommonConstants/MathConstants.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <TH1.h>
#include <TMCProcess.h>
#include <TPDGCode.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::aod::track;
using namespace o2::aod::evsel;
using namespace o2::aod::rctsel;

using ColDataTablePbPb = soa::Join<aod::Collisions, aod::EvSels, aod::Mults, aod::PVMults, aod::CentFT0Cs>;
using ColDataTablepp = soa::Join<aod::Collisions, aod::EvSels, aod::Mults, aod::PVMults>;
using ColMCRecTablePbPb = soa::SmallGroups<soa::Join<aod::McCollisionLabels, aod::Collisions, aod::EvSels, aod::Mults, aod::PVMults, aod::CentFT0Cs>>;
using ColMCRecTablepp = soa::SmallGroups<soa::Join<aod::McCollisionLabels, aod::Collisions, aod::EvSels, aod::Mults, aod::PVMults>>;
using ColMCTrueTable = soa::Join<aod::McCollisions, aod::MultMCExtras>;
using TrackDataTable = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection>;
using TrackMCRecTable = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::McTrackLabels, aod::TrackSelection>;
using TrackMCTrueTable = aod::McParticles;
using BCsWithSel = soa::Join<aod::BCs, aod::BcSels>;
enum {
  kTrackTypebegin = 0,
  kGlobalplusITS,
  kGlobalonly,
  kITSonly,
  kTrackTypeend
};

enum {
  kGenpTbegin = 0,
  kNoGenpTVar,
  kGenpTup,
  kGenpTdown,
  kGenpTend
};

// ── CHANGE 1 ────────────────────────────────────────────────────────────────
// Added kGenAllCharged as the new last bin before kGenTrkTypeend.
// Numerator  : kGenAll        → MC truth physical primaries
// Denominator: kGenAllCharged → MC truth all charged (primaries + secondaries)
// Primary fraction from MC = kGenAll / kGenAllCharged per pT bin.
// axisGenTrkType (built from kGenTrkTypeend) auto-expands from 5 → 6 bins.
// ────────────────────────────────────────────────────────────────────────────
enum {
  kGenTrkTypebegin = 0,
  kGenAll,
  kGenPion,
  kGenKaon,
  kGenProton,
  kGenOther,
  kGenAllCharged, // all charged particles (primaries + secondaries) — denominator for primary fraction
  kGenTrkTypeend
};

enum {
  kRecTrkTypebegin = 0,
  kRecoAll,
  kRecoHasmc,
  kRecoPrimary,
  kRecoPion,
  kRecoKaon,
  kRecoProton,
  kRecoOther,
  kRecoSecondary,
  kRecoWeakDecay,
  kRecoMaterial,
  kRecoFake,
  kRecoBkg,
  kRecTrkTypeend
};

const AxisSpec axisEvent{15, 0.5, 15.5, "#Event", "EventAxis"};
const AxisSpec axisVtxZ{40, -20, 20, "Vertex Z", "VzAxis"};
const AxisSpec axisEta{40, -2, 2, "#eta", "EtaAxis"};
const AxisSpec axisPhi2{629, 0, o2::constants::math::TwoPI, "#phi"};
const AxisSpec axisCent{100, 0, 100, "#Cent"};
const AxisSpec axisDeltaPt{50, -1.0, +1.0, "#Delta(pT)"};
const AxisSpec axisGenPtVary = {kGenpTend - 1, +kGenpTbegin + 0.5, +kGenpTend - 0.5, "", "GenpTVaryAxis"};
const AxisSpec axisGenTrkType = {kGenTrkTypeend - 1, +kGenTrkTypebegin + 0.5, +kGenTrkTypeend - 0.5, "", "GenTrackTypeAxis"};
const AxisSpec axisRecTrkType = {kRecTrkTypeend - 1, +kRecTrkTypebegin + 0.5, +kRecTrkTypeend - 0.5, "", "RecTrackTypeAxis"};
const AxisSpec axisTrackType = {kTrackTypeend - 1, +kTrackTypebegin + 0.5, +kTrackTypeend - 0.5, "", "TrackTypeAxis"};

// class axis: 1 INEL, 2 INEL>0, 3 TVX, 4 TVX && INEL>0
const AxisSpec axisGenClass{4, 0.5, 4.5, "gen class", "GenClassAxis"};

// DCAxy template classes (bin index = value)
enum {
  kTplbegin = 0,
  kTplAll,
  kTplPrimary,
  kTplWeakDecay,
  kTplMaterial,
  kTplend
};
const AxisSpec axisTplClass = {kTplend - 1, +kTplbegin + 0.5, +kTplend - 0.5, "", "TplClassAxis"};
auto static constexpr KminCharge = 3.f;
static constexpr float ZeroFloat{0.f};

struct PtmultCorr {

  HistogramRegistry histos{"histos", {}, OutputObjHandlingPolicy::AnalysisObject};
  Service<o2::framework::O2DatabasePDG> pdg{};
  Preslice<TrackMCRecTable> perCollision = aod::track::collisionId;
  Configurable<float> etaRange{"etaRange", 0.8f, "Eta range to consider"};
  Configurable<float> vtxRange{"vtxRange", 10.0f, "Vertex Z range to consider"};
  Configurable<float> occuRange{"occuRange", 500.0f, "Occupancy range to consider"};
  Configurable<float> cfgPtCutMin{"cfgPtCutMin", 0.1f, "minimum accepted track pT"};
  Configurable<float> cfgPtCutMax{"cfgPtCutMax", 1e9f, "maximum accepted track pT"};
  Configurable<float> extraphicut1{"extraphicut1", 3.07666f, "Extra Phi cut 1"};
  Configurable<float> extraphicut2{"extraphicut2", 3.12661f, "Extra Phi cut 2"};
  Configurable<float> extraphicut3{"extraphicut3", 0.03f, "Extra Phi cut 3"};
  Configurable<float> extraphicut4{"extraphicut4", 6.253f, "Extra Phi cut 4"};
  Configurable<bool> isZvtxPosSelMC{"isZvtxPosSelMC", true, "Zvtx position selection for MC events"};

  Configurable<int16_t> cfgMinNCrossedRows{"cfgMinNCrossedRows", 70, "Minimum TPC crossed rows"};
  Configurable<bool> cfgUseNclsPID{"cfgUseNclsPID", false, "Use NclsPID instead of NclsFound for the Ncls cut"};
  Configurable<float> cfgMinChi2ClsTPC{"cfgMinChi2ClsTPC", 0.5f, "Minimum TPC chi2/cls"};
  Configurable<float> cfgMaxChi2ClsTPC{"cfgMaxChi2ClsTPC", 4.0f, "Maximum TPC chi2/cls"};
  Configurable<float> cfgMaxChi2ClsITS{"cfgMaxChi2ClsITS", 36.0f, "Maximum ITS chi2/cls"};
  Configurable<float> cfgDCAz{"cfgDCAz", 0.04, "DCAz cut in cm"};

  // ── pT-dependent DCAxy cut ──────────────────────────────────────────────────
  // The full DCAxy distribution (template fit) is kept in the dense hDcaTpl*
  // histograms (global tracks, reco pT). When the flag is on, the *DcaCut
  // spectra are filled only with tracks passing |DCAxy| < N * (A + B/pT^C), reco pT.
  Configurable<bool> cfgApplyPtDepDcaXY{"cfgApplyPtDepDcaXY", false, "fill *DcaCut spectra with |DCAxy| < N*(A + B/pT^C)"};
  Configurable<float> cfgDcaXYSigmaA{"cfgDcaXYSigmaA", 0.0015f, "sigma_DCAxy(pT) = A + B/pT^C : A (cm)"};
  Configurable<float> cfgDcaXYSigmaB{"cfgDcaXYSigmaB", 0.0050f, "sigma_DCAxy(pT) = A + B/pT^C : B (cm (GeV/c)^C)"};
  Configurable<float> cfgDcaXYSigmaC{"cfgDcaXYSigmaC", 1.1f, "sigma_DCAxy(pT) = A + B/pT^C : C"};
  Configurable<float> cfgDcaXYNSigma{"cfgDcaXYNSigma", 7.f, "number of sigmas for the DCAxy cut"};

  // DCAxy binning of the template histograms, by regions in |DCAxy| from 0 outwards:
  // region i spans (edge[i-1], edge[i]] with bin width width[i].
  // Default: 10 um for |DCAxy| < 0.05 cm, 100 um up to 1 cm (290 bins in total)
  Configurable<std::vector<double>> cfgDcaXYRegionEdges{"cfgDcaXYRegionEdges", {0.05, 1.0}, "DCAxy binning: outer |DCAxy| edge of each region (cm), increasing"};
  Configurable<std::vector<double>> cfgDcaXYRegionWidths{"cfgDcaXYRegionWidths", {0.001, 0.01}, "DCAxy binning: bin width in each region (cm)"};
  Configurable<bool> cfgFillFineDca{"cfgFillFineDca", false, "fill the fine DCAxy histograms of primaries (sigma(pT) extraction, MC only)"};

  Configurable<bool> useMCWeight{"useMCWeight", true, "Apply mcCollision.weight() to MC fills"};

  // Fine DCAxy vs reco pT of primaries (sigma(pT) extraction, MC only)
  ConfigurableAxis binsDcaXYFine{"binsDcaXYFine", {4000, -0.4, 0.4}, "fine DCAxy binning for sigma(pT) (cm)"};
  ConfigurableAxis binsPtDcaFine{"binsPtDcaFine", {VARIABLE_WIDTH, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0, 1.1, 1.2, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.2, 3.6, 4.0, 5.0, 6.0, 8.0, 10.0, 13.0, 20.0, 30.0, 50.0}, "reco pT binning of the fine DCAxy histograms"};

  // reco class -> DCAxy template class (0 = not a template)
  static int tplClass(int cls)
  {
    switch (cls) {
      case kRecoAll:
        return kTplAll;
      case kRecoPrimary:
        return kTplPrimary;
      case kRecoWeakDecay:
        return kTplWeakDecay;
      case kRecoMaterial:
        return kTplMaterial;
      default:
        return 0;
    }
  }

  bool passDcaXY(float pt, float dcaXY) const
  {
    if (pt <= ZeroFloat) {
      return false;
    }
    const float sigma = cfgDcaXYSigmaA.value + cfgDcaXYSigmaB.value / std::pow(pt, cfgDcaXYSigmaC.value);
    return std::fabs(dcaXY) < cfgDcaXYNSigma.value * sigma;
  }

  static std::vector<double> makeDcaXYEdges(const std::vector<double>& regionEdges, const std::vector<double>& regionWidths)
  {
    if (regionEdges.empty() || regionEdges.size() != regionWidths.size()) {
      LOGF(fatal, "DCAxy binning: %zu region edges vs %zu widths", regionEdges.size(), regionWidths.size());
    }
    std::vector<double> pos{0.};
    double x0 = 0.;
    for (size_t i = 0; i < regionEdges.size(); ++i) {
      const double xMax = regionEdges[i];
      const double w = regionWidths[i];
      if (xMax <= x0 || w <= ZeroFloat) {
        LOGF(fatal, "DCAxy binning: region %zu invalid (edge %g after %g, width %g)", i, xMax, x0, w);
      }
      const int n = std::max(1, static_cast<int>(std::lround((xMax - x0) / w)));
      for (int j = 1; j <= n; ++j) {
        pos.push_back(x0 + j * (xMax - x0) / n); // integer steps: region edges are exact
      }
      if (std::fabs((xMax - x0) / n - w) > WidthRelTol * w) {
        LOGF(warning, "DCAxy binning: region %zu width adjusted from %g to %g cm to fit the range", i, w, (xMax - x0) / n);
      }
      x0 = xMax;
    }
    std::vector<double> edges;
    for (auto it = pos.rbegin(); it != pos.rend(); ++it) {
      if (*it > ZeroFloat) {
        edges.push_back(-*it);
      }
    }
    edges.insert(edges.end(), pos.begin(), pos.end());
    LOGF(info, "DCAxy axis: %zu bins in [%g, %g] cm", edges.size() - 1, edges.front(), edges.back());
    return edges;
  }

  ConfigurableAxis ptHistBin{"ptHistBin", {200, 0., 20.}, ""};
  ConfigurableAxis centralityBinning{"centralityBinning", {VARIABLE_WIDTH, 0, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100}, ""};
  ConfigurableAxis binsImpactPar{"binsImpactPar", {VARIABLE_WIDTH, 0.0, 3.00065, 4.28798, 6.14552, 7.6196, 8.90942, 10.0897, 11.2002, 12.2709, 13.3167, 14.4173, 23.2518}, "Binning of the impact parameter axis"};

  Configurable<bool> isSameBunchPileup{"isSameBunchPileup", false, "Enable SameBunchPileup cut"};
  Configurable<bool> isGoodZvtxFT0vsPV{"isGoodZvtxFT0vsPV", false, "Enable GoodZvtxFT0vsPV cut"};
  Configurable<bool> applyExtraPhiCut{"applyExtraPhiCut", false, "Enable extra phi cut"};
  Configurable<bool> isNoCollInTimeRangeStandard{"isNoCollInTimeRangeStandard", false, "Enable NoCollInTimeRangeStandard cut"};
  Configurable<bool> isNoCollInTimeRangeStrict{"isNoCollInTimeRangeStrict", false, "use isNoCollInTimeRangeStrict?"};

  Configurable<bool> selHasBC{"selHasBC", true, "Require has_foundBC"};
  Configurable<bool> selHasFT0{"selHasFT0", true, "Require has_foundFT0"};

  Configurable<bool> isNoCollInRofStandard{"isNoCollInRofStandard", false, "Enable NoCollInRofStandard cut"};
  Configurable<bool> isNoCollInRofStrict{"isNoCollInRofStrict", false, "use isNoCollInRofStrict?"};

  Configurable<bool> isNoHighMultCollInPrevRof{"isNoHighMultCollInPrevRof", false, "use isNoHighMultCollInPrevRof?"};
  Configurable<bool> isNoCollInTimeRangeNarrow{"isNoCollInTimeRangeNarrow", false, "use isNoCollInTimeRangeNarrow?"};

  Configurable<bool> applyFT0CbasedOccupancy{"applyFT0CbasedOccupancy", false, "Enable FT0CbasedOccupancy cut"};
  Configurable<bool> applyInelgt0{"applyInelgt0", true, "Enable INEL > 0 condition"};
  Configurable<bool> applyOccuCut{"applyOccuCut", true, "Enable occupancy selection"};

  Configurable<std::string> rctLabel{"rctLabel", "CBT_hadronPID", "RCT selection flag"};
  Configurable<bool> rctCheckZDC{"rctCheckZDC", false, "Check ZDC in RCT"};
  Configurable<bool> rctTreatLimitedAcceptanceAsBad{"rctTreatLimitedAcceptanceAsBad", false, "Treat limited acceptance as bad"};
  Configurable<bool> requireGoodRct{"requireGoodRct", true, "Apply RCT selection"};

  // RCT checker instance
  RCTFlagsChecker rctChecker;

  static constexpr int ZeroInt{0};
  static constexpr float One{1.0f};
  static constexpr double WidthRelTol{1e-3};

  void init(InitContext const&)
  {
    if (requireGoodRct) {
      rctChecker.init(rctLabel.value, rctCheckZDC.value, rctTreatLimitedAcceptanceAsBad.value);
    }
    AxisSpec centAxis = {centralityBinning, "Centrality", "CentralityAxis"};
    AxisSpec axisPt = {ptHistBin, "pT", "pTAxis"};
    AxisSpec impactParAxis = {binsImpactPar, "Impact Parameter"};
    const AxisSpec axisDCAxy{makeDcaXYEdges(cfgDcaXYRegionEdges.value, cfgDcaXYRegionWidths.value), "DCA_{xy} (cm)", "DCAxyAxis"};
    const AxisSpec axisDcaXYFine{binsDcaXYFine, "DCA_{xy} (cm)", "DCAxyFineAxis"};
    const AxisSpec axisPtDcaFine{binsPtDcaFine, "#it{p}_{T}^{rec} (GeV/#it{c})", "pTDcaFineAxis"};

    histos.add("EventHist", "EventHist", kTH1D, {axisEvent}, false);
    histos.add("VtxZHist", "VtxZHist", kTH1D, {axisVtxZ}, false);
    histos.add("CentPercentileHist", "CentPercentileHist", kTH1D, {axisCent}, false);
    histos.add("PhiVsEtaHistNoCut", "PhiVsEtaHistNoCut", kTH2D, {axisPhi2, axisEta}, false);
    histos.add("PhiVsEtaHistWithCut", "PhiVsEtaHistWithCut", kTH2D, {axisPhi2, axisEta}, false);

    if (doprocessDataPbPb) {
      histos.add("hdatazvtxcent", "hdatazvtxcent", kTH2D, {axisVtxZ, centAxis}, false);
      // spectra (no vz / phi / DCAxy axes): without and with the DCAxy cut
      histos.add("hdatahistPbPb", "hdatahistPbPb", kTH3D, {centAxis, axisPt, axisTrackType}, false);
      if (cfgApplyPtDepDcaXY) {
        histos.add("hdatahistPbPbDcaCut", "hdatahistPbPbDcaCut", kTH3D, {centAxis, axisPt, axisTrackType}, false);
      }
      // DCAxy template input: global tracks, reco pT
      histos.add("hDcaTplDataPbPb", "hDcaTplDataPbPb", kTH3D, {axisPtDcaFine, axisDCAxy, centAxis}, false);
    }

    if (doprocessDatapp) {
      histos.add("hdatahistpp", "hdatahistpp", kTH2D, {axisPt, axisTrackType}, false);
      if (cfgApplyPtDepDcaXY) {
        histos.add("hdatahistppDcaCut", "hdatahistppDcaCut", kTH2D, {axisPt, axisTrackType}, false);
      }
      histos.add("hDcaTplDatapp", "hDcaTplDatapp", kTH2D, {axisPtDcaFine, axisDCAxy}, false);
    }

    if (doprocessMCeffPbPb) {
      histos.add("hPbPbGenMCvtxz", "hPbPbGenMCvtxz", kTH1D, {axisVtxZ}, true);
      histos.add("hPbPbGenMCvtxzcent", "hPbPbGenMCvtxzcent", kTH2D, {axisVtxZ, centAxis}, true);
      histos.add("hPbPbGenMCAssoRecvtxz", "hPbPbGenMCAssoRecvtxz", kTH1D, {axisVtxZ}, true);
      histos.add("hPbPbGenMCAssoRecvtxzcent", "hPbPbGenMCAssoRecvtxzcent", kTH2D, {axisVtxZ, centAxis}, true);
      histos.add("hPbPbGenMCdndpt", "hPbPbGenMCdndpt", kTH2D, {centAxis, axisPt}, true);
      // axisGenTrkType now has 6 bins: kGenAll(1)…kGenOther(5), kGenAllCharged(6)
      histos.add("hPbPbGenMCAssoRecdndpt", "hPbPbGenMCAssoRecdndpt", kTHnD, {centAxis, axisPt, axisGenTrkType, axisGenPtVary}, true);

      histos.add("hPbPbRecMCvtxz", "hPbPbRecMCvtxz", kTH1D, {axisVtxZ}, true);
      histos.add("hPbPbRecMCvtxzcent", "hPbPbRecMCvtxzcent", kTH2D, {axisVtxZ, centAxis}, true);
      histos.add("hPbPbRecMCcent", "hPbPbRecMCcent", kTH1D, {axisCent}, true);
      // classes filled with MC pT for has-MC classes (as before), reco pT otherwise
      histos.add("hPbPbRecMCdndpt", "hPbPbRecMCdndpt", kTHnD, {centAxis, axisPt, axisRecTrkType, axisTrackType}, true);
      // reconstructed primaries vs RECO pT (efficiency including pT migration)
      histos.add("hPbPbRecMCPrimRecPt", "hPbPbRecMCPrimRecPt", kTH3D, {centAxis, axisPt, axisTrackType}, true);
      if (cfgApplyPtDepDcaXY) {
        histos.add("hPbPbRecMCdndptDcaCut", "hPbPbRecMCdndptDcaCut", kTHnD, {centAxis, axisPt, axisRecTrkType, axisTrackType}, true);
        histos.add("hPbPbRecMCPrimRecPtDcaCut", "hPbPbRecMCPrimRecPtDcaCut", kTH3D, {centAxis, axisPt, axisTrackType}, true);
      }
      // DCAxy templates: global tracks, reco pT; class 1 all, 2 primary, 3 weak decay, 4 material
      histos.add("hDcaTplMCPbPb", "hDcaTplMCPbPb", kTHnD, {axisPtDcaFine, axisDCAxy, centAxis, axisTplClass}, true);
      histos.add("hPbPbEtaReso", "hPbPbEtaReso", kTH2D, {axisPt, axisDeltaPt}, true);
      // DCAxy of reco primaries (global tracks, same MC collision) vs RECO pT and centrality
      if (cfgFillFineDca) {
        histos.add("hPbPbDcaXYPrimFine", "hPbPbDcaXYPrimFine", kTH3D, {axisPtDcaFine, axisDcaXYFine, centAxis}, true);
        // primaries whose MC particle belongs to another MC collision (mis-association)
        histos.add("hPbPbDcaXYPrimWrongColl", "hPbPbDcaXYPrimWrongColl", kTH2D, {axisPtDcaFine, axisDcaXYFine}, true);
      }
    }

    if (doprocessMCeffpp) {
      histos.add("hppGenMCvtxz", "hppGenMCvtxz", kTH1D, {axisVtxZ}, true);
      histos.add("hppGenMCAssoRecvtxz", "hppGenMCAssoRecvtxz", kTH1D, {axisVtxZ}, true);
      histos.add("hppGenMCdndpt", "hppGenMCdndpt", kTH1D, {axisPt}, true);
      // axisGenTrkType now has 6 bins: kGenAll(1)…kGenOther(5), kGenAllCharged(6)
      histos.add("hppGenMCAssoRecdndpt", "hppGenMCAssoRecdndpt", kTH3D, {axisPt, axisGenTrkType, axisGenPtVary}, true);

      histos.add("hppRecMCvtxz", "hppRecMCvtxz", kTH1D, {axisVtxZ}, true);
      histos.add("hppRecMCdndpt", "hppRecMCdndpt", kTH3D, {axisPt, axisRecTrkType, axisTrackType}, true);
      histos.add("hppRecMCPrimRecPt", "hppRecMCPrimRecPt", kTH2D, {axisPt, axisTrackType}, true);
      if (cfgApplyPtDepDcaXY) {
        histos.add("hppRecMCdndptDcaCut", "hppRecMCdndptDcaCut", kTH3D, {axisPt, axisRecTrkType, axisTrackType}, true);
        histos.add("hppRecMCPrimRecPtDcaCut", "hppRecMCPrimRecPtDcaCut", kTH2D, {axisPt, axisTrackType}, true);
      }
      histos.add("hDcaTplMCpp", "hDcaTplMCpp", kTH3D, {axisPtDcaFine, axisDCAxy, axisTplClass}, true);
      histos.add("hppEtaReso", "hppEtaReso", kTH2D, {axisPt, axisDeltaPt}, true);
      if (cfgFillFineDca) {
        histos.add("hppDcaXYPrimFine", "hppDcaXYPrimFine", kTH2D, {axisPtDcaFine, axisDcaXYFine}, true);
        histos.add("hppDcaXYPrimWrongColl", "hppDcaXYPrimWrongColl", kTH2D, {axisPtDcaFine, axisDcaXYFine}, true);
      }
    }

    if (doprocessEvtLossSigLossMCpp || doprocessEvtLossSigLossMCPbPb) {
      // generator-level event classes (1 INEL, 2 INEL>0, 3 TVX, 4 TVX && INEL>0), read-out MC collisions, |z_gen| < vtxRange
      histos.add("hGenEvt", "generated events per class", kTH2F, {{500, 0, 500, "Gen N_{ch} |#eta|<0.8"}, axisGenClass}, true);
      histos.add("hGenEvtSel", "generated events per class with a selected best collision", kTH2F, {{500, 0, 500, "Gen N_{ch} |#eta|<0.8"}, axisGenClass}, true);
      histos.add("hGenPart", "generated primaries per event class", kTH3F, {axisPt, {500, 0, 500, "Gen N_{ch} |#eta|<0.8"}, axisGenClass}, true);
      histos.add("hGenPartSel", "generated primaries per event class, selected best collision", kTH3F, {axisPt, {500, 0, 500, "Gen N_{ch} |#eta|<0.8"}, axisGenClass}, true);

      histos.add("MCEventHist", "MCEventHist", kTH1F, {axisEvent}, true);
      auto hstat = histos.get<TH1>(HIST("MCEventHist"));
      auto* x = hstat->GetXaxis();
      x->SetBinLabel(1, "All MC events");
      x->SetBinLabel(2, "MC events with atleast one reco event");
      histos.add("hgenptBeforeEvtSel", "hgenptBeforeEvtSel", kTH1F, {axisPt}, true);
      histos.add("hgenptAfterEvtSel", "hgenptAfterEvtSel", kTH1F, {axisPt}, true);
      histos.add("hgenptBeforeEvtSelPbPb", "hgenptBeforeEvtSelPbPb", kTH2F, {axisPt, impactParAxis}, true);
      histos.add("hgenptAfterEvtSelPbPb", "hgenptAfterEvtSelPbPb", kTH2F, {axisPt, impactParAxis}, true);
      histos.add("hImpactParameterGen", "Impact parameter of generated MC events", kTH1F, {impactParAxis}, true);
      histos.add("hImpactParameterRec", "Impact parameter of selected MC events", kTH1F, {impactParAxis}, true);
      histos.add("hImpactParvsCentrRec", "Impact parameter of selected MC events vs centrality", kTH2F, {axisCent, impactParAxis}, true);

      // CO map: centrality vs generated Nch (for N_rec_at_least_once events)
      histos.add("hNchVsCent_WithRecoEvt", "hNchVsCent_WithRecoEvt",
                 kTH2F, {axisCent, {500, 0, 500, "Gen N_{ch} |#eta|<0.8"}}, true);

      // Event loss denominator: Nch distribution of all generated events
      histos.add("hNchMC_AllGen", "hNchMC_AllGen",
                 kTH1F, {{500, 0, 500, "Gen N_{ch} |#eta|<0.8"}}, true);

      // Event loss numerator: Nch distribution of N_rec_at_least_once events
      histos.add("hNchMC_WithRecoEvt", "hNchMC_WithRecoEvt",
                 kTH1F, {{500, 0, 500, "Gen N_{ch} |#eta|<0.8"}}, true);

      // Event splitting: centrality distributions
      histos.add("hCent_WRecoEvtWSelCri", "N_rec_at_least_once (with sel)", kTH1F, {axisCent}, true);
      histos.add("hCent_AllRecoEvt", "N_rec (with sel)", kTH1F, {axisCent}, true);

      // Signal loss: pT vs Nch (2D), for all gen events and N_rec_at_least_once
      histos.add("hPtVsNchMC_AllGen", "hPtVsNchMC_AllGen",
                 kTH2F, {{axisPt}, {500, 0, 500, "Gen N_{ch} |#eta|<0.8"}}, true);
      histos.add("hPtVsNchMC_WithRecoEvt", "hPtVsNchMC_WithRecoEvt",
                 kTH2F, {{axisPt}, {500, 0, 500, "Gen N_{ch} |#eta|<0.8"}}, true);
    }

    if (doprocessEvtLossSigLossMCpp) {
      histos.add("hNch_AllRecoEvt",
                 "All reco collisions passing partial cuts (event split denom pp)",
                 kTH1F, {{500, 0, 500, "N_{ch}  |#eta|<0.8"}}, true);
      histos.add("hNch_WRecoEvtWSelCri",
                 "Best reco collision passing full selection (event split num pp)",
                 kTH1F, {{500, 0, 500, "N_{ch}  |#eta|<0.8"}}, true);
    }
    if (doprocessDatapp || doprocessDataPbPb) {
      histos.add("RCTSel", "All=1 | RCT passed=2", kTH1F, {{2, 0.5, 2.5}});
      auto hrct = histos.get<TH1>(HIST("RCTSel"));
      hrct->GetXaxis()->SetBinLabel(1, "All");
      hrct->GetXaxis()->SetBinLabel(2, "RCT passed");
    }
    auto hstat = histos.get<TH1>(HIST("EventHist"));
    auto* x = hstat->GetXaxis();
    x->SetBinLabel(1, "All events");
    x->SetBinLabel(2, "has_foundBC");
    x->SetBinLabel(3, "has_foundFT0");
    x->SetBinLabel(4, "kIsTriggerTVX");
    x->SetBinLabel(5, "kNoITSROFrameBorder");
    x->SetBinLabel(6, "kNoTimeFrameBorder");
    x->SetBinLabel(7, "|vz|<vtxRange");
    x->SetBinLabel(8, "kIsGoodZvtxFT0vsPV");
    x->SetBinLabel(9, "kNoSameBunchPileup");
    x->SetBinLabel(10, "kNoCollInTimeRangeStrict");
    x->SetBinLabel(11, "kNoCollInRofStrict");
    x->SetBinLabel(12, "kNoHighMultCollInPrevRof");
    x->SetBinLabel(13, "INEL>0");
    x->SetBinLabel(14, "Occupancy");
  }

  template <typename CheckCol>
  bool isEventSelected(CheckCol const& col)
  {
    histos.fill(HIST("EventHist"), 1);

    if (!col.sel8()) {
      return false;
    }
    // TVX trigger (replaces sel8 as primary trigger requirement)
    // if (!col.selection_bit(o2::aod::evsel::kIsTriggerTVX))
    // return false;
    // histos.fill(HIST("EventHist"), 4);

    // ITS ROF border
    if (!col.selection_bit(o2::aod::evsel::kNoITSROFrameBorder)) {
      return false;
    }
    histos.fill(HIST("EventHist"), 5);

    // Time frame border
    if (!col.selection_bit(o2::aod::evsel::kNoTimeFrameBorder)) {
      return false;
    }
    histos.fill(HIST("EventHist"), 6);

    // vtxZ
    if (std::abs(col.posZ()) > vtxRange) {
      return false;
    }
    histos.fill(HIST("EventHist"), 7);

    // Good ZvtxFT0vsPV
    if (isGoodZvtxFT0vsPV &&
        !col.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV)) {
      return false;
    }
    histos.fill(HIST("EventHist"), 8);

    // No same bunch pileup
    if (isSameBunchPileup &&
        !col.selection_bit(o2::aod::evsel::kNoSameBunchPileup)) {
      return false;
    }
    histos.fill(HIST("EventHist"), 9);

    // Time range isolation — Strict (replaces Standard)
    if (isNoCollInTimeRangeStrict &&
        !col.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStrict)) {
      return false;
    }
    histos.fill(HIST("EventHist"), 10);

    // ROF isolation — Strict (replaces Standard)
    if (isNoCollInRofStrict &&
        !col.selection_bit(o2::aod::evsel::kNoCollInRofStrict)) {
      return false;
    }
    histos.fill(HIST("EventHist"), 11);

    // No high mult collision in previous ROF
    if (isNoHighMultCollInPrevRof &&
        !col.selection_bit(o2::aod::evsel::kNoHighMultCollInPrevRof)) {
      return false;
    }
    histos.fill(HIST("EventHist"), 12);

    // INEL > 0
    if (applyInelgt0 && !col.isInelGt0()) {
      return false;
    }
    histos.fill(HIST("EventHist"), 13);

    // Occupancy
    auto occu = applyFT0CbasedOccupancy
                  ? col.ft0cOccupancyInTimeRange()
                  : col.trackOccupancyInTimeRange();
    if (applyOccuCut && occu > occuRange) {
      return false;
    }
    histos.fill(HIST("EventHist"), 14);

    return true;
  }

  // All track cuts EXCEPT the pT-dependent DCAxy cut (the flat DCAz cut is included).
  // The DCAxy cut is applied at the fill points via passDcaXY(), so that the
  // THnSparses keep the full DCAxy distribution for the template fit.
  template <typename CheckTrack>
  bool isTrackSelected(CheckTrack const& track)
  {
    // --- eta (applied to all track types) ---
    if (std::abs(track.eta()) >= etaRange) {
      return false;
    }

    // --- pT (applied to all track types) ---
    if (track.pt() < cfgPtCutMin || track.pt() > cfgPtCutMax) {
      return false;
    }

    // ITS inner-barrel hit: must fire layer 0 or layer 1
    constexpr uint32_t ItsFirstTwoLayers = 0x3u;
    if ((static_cast<uint32_t>(track.itsClusterMap()) & ItsFirstTwoLayers) == 0u) {
      return false;
    }

    // ITS chi2 cut (also part of ITS cuts)
    if (track.itsChi2NCl() > cfgMaxChi2ClsITS) {
      return false;
    }

    if (track.hasTPC()) {

      if (track.tpcNClsCrossedRows() < cfgMinNCrossedRows) {
        return false;
      }

      if (track.tpcChi2NCl() < cfgMinChi2ClsTPC || track.tpcChi2NCl() > cfgMaxChi2ClsTPC) {
        return false;
      }
    }

    if (std::abs(track.dcaZ()) > cfgDCAz) {
      return false;
    }

    // --- optional phi cut (applied to all track types) ---
    histos.fill(HIST("PhiVsEtaHistNoCut"), track.phi(), track.eta());
    if (applyExtraPhiCut && ((track.phi() > extraphicut1 && track.phi() < extraphicut2) || track.phi() <= extraphicut3 || track.phi() >= extraphicut4)) {
      return false;
    }
    histos.fill(HIST("PhiVsEtaHistWithCut"), track.phi(), track.eta());

    return true;
  }

  // Selects MC truth physical primaries (numerator for primary fraction).
  // Requires: isPhysicalPrimary + producedByGenerator + charged + |eta| < etaRange
  template <typename CheckGenTrack>
  bool isGenTrackSelected(CheckGenTrack const& track)
  {
    if (!track.isPhysicalPrimary()) {
      return false;
    }
    if (track.pt() < cfgPtCutMin || track.pt() > cfgPtCutMax) {
      return false;
    }
    auto pdgTrack = pdg->GetParticle(track.pdgCode());
    if (pdgTrack == nullptr) {
      return false;
    }
    if (std::abs(pdgTrack->Charge()) < KminCharge) {
      return false;
    }
    if (std::abs(track.eta()) >= etaRange) {
      return false;
    }
    if (applyExtraPhiCut && ((track.phi() > extraphicut1 && track.phi() < extraphicut2) || track.phi() <= extraphicut3 || track.phi() >= extraphicut4)) {
      return false;
    }
    return true;
  }

  // New helper: selects ALL charged particles in acceptance (denominator).
  // Identical to isGenTrackSelected but WITHOUT the isPhysicalPrimary() check,
  // so secondaries (weak-decay daughters, material interactions) also pass.
  // Used to fill kGenAllCharged → primary fraction = kGenAll / kGenAllCharged.

  template <typename CheckGenTrack>
  bool isGenChargedTrackSelected(CheckGenTrack const& track)
  {
    if (track.pt() < cfgPtCutMin || track.pt() > cfgPtCutMax) {
      return false;
    }
    auto pdgTrack = pdg->GetParticle(track.pdgCode());
    if (pdgTrack == nullptr) {
      return false;
    }
    if (std::abs(pdgTrack->Charge()) < KminCharge) {
      return false;
    }
    if (std::abs(track.eta()) >= etaRange) {
      return false;
    }
    if (applyExtraPhiCut && ((track.phi() > extraphicut1 && track.phi() < extraphicut2) || track.phi() <= extraphicut3 || track.phi() >= extraphicut4)) {
      return false;
    }
    return true;
  }

  void processDataPbPb(ColDataTablePbPb::iterator const& cols, TrackDataTable const& tracks)
  {
    if (requireGoodRct) {
      histos.fill(HIST("RCTSel"), 1); // all events
      if (!rctChecker(cols)) {
        return;
      }
      histos.fill(HIST("RCTSel"), 2); // passed RCT
    }
    if (!isEventSelected(cols)) {
      return;
    }
    histos.fill(HIST("VtxZHist"), cols.posZ());
    histos.fill(HIST("CentPercentileHist"), cols.centFT0C());
    histos.fill(HIST("hdatazvtxcent"), cols.posZ(), cols.centFT0C());

    for (const auto& track : tracks) {
      if (!isTrackSelected(track)) {
        continue;
      }
      auto trkType = track.hasTPC() ? kGlobalonly : kITSonly;
      // spectrum without the DCAxy cut
      histos.fill(HIST("hdatahistPbPb"), cols.centFT0C(), track.pt(), kGlobalplusITS);
      histos.fill(HIST("hdatahistPbPb"), cols.centFT0C(), track.pt(), trkType);
      // full DCAxy distribution of global tracks (template fit)
      if (track.hasTPC()) {
        histos.fill(HIST("hDcaTplDataPbPb"), track.pt(), track.dcaXY(), cols.centFT0C());
      }
      // spectrum with the pT-dependent DCAxy cut
      if (cfgApplyPtDepDcaXY && passDcaXY(track.pt(), track.dcaXY())) {
        histos.fill(HIST("hdatahistPbPbDcaCut"), cols.centFT0C(), track.pt(), kGlobalplusITS);
        histos.fill(HIST("hdatahistPbPbDcaCut"), cols.centFT0C(), track.pt(), trkType);
      }
    }
  }

  void processDatapp(ColDataTablepp::iterator const& cols, TrackDataTable const& tracks)
  {
    if (requireGoodRct) {
      histos.fill(HIST("RCTSel"), 1); // all events
      if (!rctChecker(cols)) {
        return;
      }
      histos.fill(HIST("RCTSel"), 2); // passed RCT
    }
    if (!isEventSelected(cols)) {
      return;
    }
    histos.fill(HIST("VtxZHist"), cols.posZ());

    for (const auto& track : tracks) {
      if (!isTrackSelected(track)) {
        continue;
      }
      auto trkType = track.hasTPC() ? kGlobalonly : kITSonly;
      // spectrum without the DCAxy cut
      histos.fill(HIST("hdatahistpp"), track.pt(), kGlobalplusITS);
      histos.fill(HIST("hdatahistpp"), track.pt(), trkType);
      // full DCAxy distribution of global tracks (template fit)
      if (track.hasTPC()) {
        histos.fill(HIST("hDcaTplDatapp"), track.pt(), track.dcaXY());
      }
      // spectrum with the pT-dependent DCAxy cut
      if (cfgApplyPtDepDcaXY && passDcaXY(track.pt(), track.dcaXY())) {
        histos.fill(HIST("hdatahistppDcaCut"), track.pt(), kGlobalplusITS);
        histos.fill(HIST("hdatahistppDcaCut"), track.pt(), trkType);
      }
    }
  }

  void processMCeffPbPb(ColMCTrueTable::iterator const& mcCollision, ColMCRecTablePbPb const& RecCols, TrackMCTrueTable const& GenParticles, TrackMCRecTable const& RecTracks)
  {

    const float w = useMCWeight ? mcCollision.weight() : 1.f; // generator weight (Angantyr impact-parameter sampling); 1 if unweighted
    float gencent = -999.f;
    bool atLeastOne = false;
    int bestCollisionIndex = -1;
    int biggestNContribs = -1;
    for (const auto& RecCol : RecCols) {
      if (biggestNContribs < RecCol.numContrib()) {
        biggestNContribs = RecCol.numContrib();
        bestCollisionIndex = RecCol.globalIndex();
      }
    }
    for (const auto& RecCol : RecCols) {

      if (!isEventSelected(RecCol)) {
        continue;
      }

      if (RecCol.globalIndex() != bestCollisionIndex) {
        continue;
      }

      atLeastOne = true;
      gencent = RecCol.centFT0C();
    }
    histos.fill(HIST("hPbPbGenMCvtxz"), mcCollision.posZ(), w);
    histos.fill(HIST("hPbPbGenMCvtxzcent"), mcCollision.posZ(), gencent, w);
    if (atLeastOne) {
      histos.fill(HIST("hPbPbGenMCAssoRecvtxz"), mcCollision.posZ(), w);
      histos.fill(HIST("hPbPbGenMCAssoRecvtxzcent"), mcCollision.posZ(), gencent, w);
    }

    // ── CHANGE 3 ────────────────────────────────────────────────────────────
    // Restructured PbPb gen particle loop for primary fraction from MC truth.
    //
    // Pass 1 (loose): isGenChargedTrackSelected — all charged in acceptance.
    //   → fills kGenAllCharged (denominator) when associated with a reco event.
    //
    // Pass 2 (tight): additionally require isPhysicalPrimary (via continue).
    //   → fills kGenAll and species bins (numerator) — identical to before.
    //
    // Primary fraction (PbPb) = hPbPbGenMCAssoRecdndpt[kGenAll]
    //                         / hPbPbGenMCAssoRecdndpt[kGenAllCharged]  per pT bin
    // ────────────────────────────────────────────────────────────────────────
    for (const auto& particle : GenParticles) {
      // Loose check: charged + |eta| + phi (no isPhysicalPrimary requirement)
      if (!isGenChargedTrackSelected(particle)) {
        continue;
      }
      // Fill denominator: all charged particles (primaries + secondaries)
      if (atLeastOne) {
        histos.fill(HIST("hPbPbGenMCAssoRecdndpt"), gencent, particle.pt(), static_cast<double>(kGenAllCharged), kNoGenpTVar, w);
      }
      // Tight check: physical primaries only — skip secondaries from this point on
      if (!particle.isPhysicalPrimary()) {
        continue;
      }
      // Fill primary-only histograms (numerator + species breakdown)
      histos.fill(HIST("hPbPbGenMCdndpt"), gencent, particle.pt(), w);
      if (atLeastOne) {
        histos.fill(HIST("hPbPbGenMCAssoRecdndpt"), gencent, particle.pt(), static_cast<double>(kGenAll), kNoGenpTVar, w);
        if (particle.pt() < cfgPtCutMin) {
          histos.fill(HIST("hPbPbGenMCAssoRecdndpt"), gencent, particle.pt(), static_cast<double>(kGenAll), kGenpTup, (-10.0 * particle.pt() + 2) * w);
          histos.fill(HIST("hPbPbGenMCAssoRecdndpt"), gencent, particle.pt(), static_cast<double>(kGenAll), kGenpTdown, (5.0 * particle.pt() + 0.5) * w);
        } else {
          histos.fill(HIST("hPbPbGenMCAssoRecdndpt"), gencent, particle.pt(), static_cast<double>(kGenAll), kGenpTup, w);
          histos.fill(HIST("hPbPbGenMCAssoRecdndpt"), gencent, particle.pt(), static_cast<double>(kGenAll), kGenpTdown, w);
        }
        int pid = 0;
        switch (std::abs(particle.pdgCode())) {
          case PDG_t::kPiPlus:
            pid = kGenPion;
            break;
          case PDG_t::kKPlus:
            pid = kGenKaon;
            break;
          case PDG_t::kProton:
            pid = kGenProton;
            break;
          default:
            pid = kGenOther;
            break;
        }
        histos.fill(HIST("hPbPbGenMCAssoRecdndpt"), gencent, particle.pt(), static_cast<double>(pid), kNoGenpTVar, w);
      } // Associated with reco col
    } // track (mcgen) loop

    for (const auto& RecCol : RecCols) {

      if (!isEventSelected(RecCol)) {
        continue;
      }

      if (RecCol.globalIndex() != bestCollisionIndex) {
        continue;
      }

      histos.fill(HIST("hPbPbRecMCvtxz"), RecCol.posZ(), w);
      histos.fill(HIST("hPbPbRecMCcent"), RecCol.centFT0C(), w);
      histos.fill(HIST("hPbPbRecMCvtxzcent"), RecCol.posZ(), RecCol.centFT0C(), w);
      auto recTracksPart = RecTracks.sliceBy(perCollision, RecCol.globalIndex());
      std::vector<int> mclabels;
      for (const auto& Rectrack : recTracksPart) {
        if (!isTrackSelected(Rectrack)) { // all cuts except the pT-dependent DCAxy cut
          continue;
        }
        auto trkType = Rectrack.hasTPC() ? kGlobalonly : kITSonly;
        // DCAxy cut always evaluated with RECO pT (as in data)
        const bool passCut = cfgApplyPtDepDcaXY && passDcaXY(Rectrack.pt(), Rectrack.dcaXY());

        // spectra / efficiency numerator (without and with the DCAxy cut), the
        // DCAxy templates (global tracks, reco pT) and the reco-pT primaries
        auto fillRec = [&](float pt, int cls) {
          histos.fill(HIST("hPbPbRecMCdndpt"), RecCol.centFT0C(), pt, static_cast<double>(cls), kGlobalplusITS, w);
          histos.fill(HIST("hPbPbRecMCdndpt"), RecCol.centFT0C(), pt, static_cast<double>(cls), trkType, w);
          if (passCut) {
            histos.fill(HIST("hPbPbRecMCdndptDcaCut"), RecCol.centFT0C(), pt, static_cast<double>(cls), kGlobalplusITS, w);
            histos.fill(HIST("hPbPbRecMCdndptDcaCut"), RecCol.centFT0C(), pt, static_cast<double>(cls), trkType, w);
          }
          if (cls == kRecoPrimary) {
            histos.fill(HIST("hPbPbRecMCPrimRecPt"), RecCol.centFT0C(), Rectrack.pt(), kGlobalplusITS, w);
            histos.fill(HIST("hPbPbRecMCPrimRecPt"), RecCol.centFT0C(), Rectrack.pt(), trkType, w);
            if (passCut) {
              histos.fill(HIST("hPbPbRecMCPrimRecPtDcaCut"), RecCol.centFT0C(), Rectrack.pt(), kGlobalplusITS, w);
              histos.fill(HIST("hPbPbRecMCPrimRecPtDcaCut"), RecCol.centFT0C(), Rectrack.pt(), trkType, w);
            }
          }
          if (Rectrack.hasTPC()) {
            const int tpl = tplClass(cls);
            if (tpl > 0) {
              histos.fill(HIST("hDcaTplMCPbPb"), Rectrack.pt(), Rectrack.dcaXY(), RecCol.centFT0C(), static_cast<double>(tpl), w);
            }
          }
        };

        fillRec(Rectrack.pt(), kRecoAll);

        if (Rectrack.has_mcParticle()) {
          int pid = 0;
          auto mcpart = Rectrack.mcParticle();
          histos.fill(HIST("hPbPbEtaReso"), Rectrack.pt(), Rectrack.pt() - mcpart.pt(), w);
          fillRec(mcpart.pt(), kRecoHasmc);
          if (mcpart.isPhysicalPrimary()) {
            // fine DCAxy for sigma(pT): global tracks, reco pT, no DCAxy cut
            if (cfgFillFineDca && Rectrack.hasTPC()) {
              if (mcpart.mcCollisionId() == mcCollision.globalIndex()) {
                histos.fill(HIST("hPbPbDcaXYPrimFine"), Rectrack.pt(), Rectrack.dcaXY(), RecCol.centFT0C(), w);
              } else {
                histos.fill(HIST("hPbPbDcaXYPrimWrongColl"), Rectrack.pt(), Rectrack.dcaXY(), w);
              }
            }
            fillRec(mcpart.pt(), kRecoPrimary);
            switch (std::abs(mcpart.pdgCode())) {
              case PDG_t::kPiPlus:
                pid = kRecoPion;
                break;
              case PDG_t::kKPlus:
                pid = kRecoKaon;
                break;
              case PDG_t::kProton:
                pid = kRecoProton;
                break;
              default:
                pid = kRecoOther;
                break;
            }
          } else {
            // non-primary → split weak-decay vs material by production mechanism
            if (mcpart.getProcess() == TMCProcess::kPDecay) {
              pid = kRecoWeakDecay;
            } else {
              pid = kRecoMaterial;
            }
            // also fill the union bin as a cross-check (weak + material)
            fillRec(mcpart.pt(), kRecoSecondary);
          }

          // duplicate-track (split) relabel — overrides origin, as before
          if (find(mclabels.begin(), mclabels.end(), Rectrack.mcParticleId()) != mclabels.end()) {
            pid = kRecoFake;
          }
          mclabels.push_back(Rectrack.mcParticleId());

          fillRec(mcpart.pt(), pid);
        } else {
          fillRec(Rectrack.pt(), kRecoBkg);
        }
      }
    } // collision loop
  }

  void processMCeffpp(ColMCTrueTable::iterator const& mcCollision, ColMCRecTablepp const& RecCols, TrackMCTrueTable const& GenParticles, TrackMCRecTable const& RecTracks)
  {
    const float w = useMCWeight ? mcCollision.weight() : 1.f; // generator weight (Angantyr impact-parameter sampling); 1 if unweighted

    bool atLeastOne = false;
    int bestCollisionIndex = -1;
    int biggestNContribs = -1;
    for (const auto& RecCol : RecCols) {
      if (biggestNContribs < RecCol.numContrib()) {
        biggestNContribs = RecCol.numContrib();
        bestCollisionIndex = RecCol.globalIndex();
      }
    }
    for (const auto& RecCol : RecCols) {

      if (!isEventSelected(RecCol)) {
        continue;
      }

      if (RecCol.globalIndex() != bestCollisionIndex) {
        continue;
      }

      atLeastOne = true;
    }
    histos.fill(HIST("hppGenMCvtxz"), mcCollision.posZ(), w);
    if (atLeastOne) {
      histos.fill(HIST("hppGenMCAssoRecvtxz"), mcCollision.posZ(), w);
    }

    // ── CHANGE 4 ────────────────────────────────────────────────────────────
    // Restructured pp gen particle loop for primary fraction from MC truth.
    //   Pass 1 (loose): isGenChargedTrackSelected → fills kGenAllCharged (denom).
    //   Pass 2 (tight):  + isPhysicalPrimary      → fills kGenAll + species (num).
    //   Primary fraction (pp) = kGenAll / kGenAllCharged per pT bin.
    // ────────────────────────────────────────────────────────────────────────
    for (const auto& particle : GenParticles) {
      if (!isGenChargedTrackSelected(particle)) {
        continue;
      }
      if (atLeastOne) {
        histos.fill(HIST("hppGenMCAssoRecdndpt"), particle.pt(), static_cast<double>(kGenAllCharged), kNoGenpTVar, w);
      }
      if (!particle.isPhysicalPrimary()) {
        continue;
      }
      histos.fill(HIST("hppGenMCdndpt"), particle.pt(), w);
      if (atLeastOne) {
        histos.fill(HIST("hppGenMCAssoRecdndpt"), particle.pt(), static_cast<double>(kGenAll), kNoGenpTVar, w);
        if (particle.pt() < cfgPtCutMin) {
          histos.fill(HIST("hppGenMCAssoRecdndpt"), particle.pt(), static_cast<double>(kGenAll), kGenpTup, (-10.0 * particle.pt() + 2) * w);
          histos.fill(HIST("hppGenMCAssoRecdndpt"), particle.pt(), static_cast<double>(kGenAll), kGenpTdown, (5.0 * particle.pt() + 0.5) * w);
        } else {
          histos.fill(HIST("hppGenMCAssoRecdndpt"), particle.pt(), static_cast<double>(kGenAll), kGenpTup, w);
          histos.fill(HIST("hppGenMCAssoRecdndpt"), particle.pt(), static_cast<double>(kGenAll), kGenpTdown, w);
        }
        int pid = 0;
        switch (std::abs(particle.pdgCode())) {
          case PDG_t::kPiPlus:
            pid = kGenPion;
            break;
          case PDG_t::kKPlus:
            pid = kGenKaon;
            break;
          case PDG_t::kProton:
            pid = kGenProton;
            break;
          default:
            pid = kGenOther;
            break;
        }
        histos.fill(HIST("hppGenMCAssoRecdndpt"), particle.pt(), static_cast<double>(pid), kNoGenpTVar, w);
      } // Associated with reco col
    } // track (mcgen) loop

    for (const auto& RecCol : RecCols) {

      if (!isEventSelected(RecCol)) {
        continue;
      }

      if (RecCol.globalIndex() != bestCollisionIndex) {
        continue;
      }

      histos.fill(HIST("hppRecMCvtxz"), RecCol.posZ(), w);
      auto recTracksPart = RecTracks.sliceBy(perCollision, RecCol.globalIndex());
      std::vector<int> mclabels;
      for (const auto& Rectrack : recTracksPart) {
        if (!isTrackSelected(Rectrack)) { // all cuts except the pT-dependent DCAxy cut
          continue;
        }
        auto trkType = Rectrack.hasTPC() ? kGlobalonly : kITSonly;
        // DCAxy cut always evaluated with RECO pT (as in data)
        const bool passCut = cfgApplyPtDepDcaXY && passDcaXY(Rectrack.pt(), Rectrack.dcaXY());

        auto fillRec = [&](float pt, int cls) {
          histos.fill(HIST("hppRecMCdndpt"), pt, static_cast<double>(cls), kGlobalplusITS, w);
          histos.fill(HIST("hppRecMCdndpt"), pt, static_cast<double>(cls), trkType, w);
          if (passCut) {
            histos.fill(HIST("hppRecMCdndptDcaCut"), pt, static_cast<double>(cls), kGlobalplusITS, w);
            histos.fill(HIST("hppRecMCdndptDcaCut"), pt, static_cast<double>(cls), trkType, w);
          }
          if (cls == kRecoPrimary) {
            histos.fill(HIST("hppRecMCPrimRecPt"), Rectrack.pt(), kGlobalplusITS, w);
            histos.fill(HIST("hppRecMCPrimRecPt"), Rectrack.pt(), trkType, w);
            if (passCut) {
              histos.fill(HIST("hppRecMCPrimRecPtDcaCut"), Rectrack.pt(), kGlobalplusITS, w);
              histos.fill(HIST("hppRecMCPrimRecPtDcaCut"), Rectrack.pt(), trkType, w);
            }
          }
          if (Rectrack.hasTPC()) {
            const int tpl = tplClass(cls);
            if (tpl > 0) {
              histos.fill(HIST("hDcaTplMCpp"), Rectrack.pt(), Rectrack.dcaXY(), static_cast<double>(tpl), w);
            }
          }
        };

        fillRec(Rectrack.pt(), kRecoAll);

        if (Rectrack.has_mcParticle()) {
          int pid = 0;
          auto mcpart = Rectrack.mcParticle();
          histos.fill(HIST("hppEtaReso"), Rectrack.pt(), Rectrack.pt() - mcpart.pt(), w);
          fillRec(mcpart.pt(), kRecoHasmc);
          if (mcpart.isPhysicalPrimary()) {
            // fine DCAxy for sigma(pT): global tracks, reco pT, no DCAxy cut
            if (cfgFillFineDca && Rectrack.hasTPC()) {
              if (mcpart.mcCollisionId() == mcCollision.globalIndex()) {
                histos.fill(HIST("hppDcaXYPrimFine"), Rectrack.pt(), Rectrack.dcaXY(), w);
              } else {
                histos.fill(HIST("hppDcaXYPrimWrongColl"), Rectrack.pt(), Rectrack.dcaXY(), w);
              }
            }
            fillRec(mcpart.pt(), kRecoPrimary);
            switch (std::abs(mcpart.pdgCode())) {
              case PDG_t::kPiPlus:
                pid = kRecoPion;
                break;
              case PDG_t::kKPlus:
                pid = kRecoKaon;
                break;
              case PDG_t::kProton:
                pid = kRecoProton;
                break;
              default:
                pid = kRecoOther;
                break;
            }
          } else {
            // non-primary → split weak-decay vs material by production mechanism
            if (mcpart.getProcess() == TMCProcess::kPDecay) {
              pid = kRecoWeakDecay;
            } else {
              pid = kRecoMaterial;
            }
            // union cross-check bin (weak + material)
            fillRec(mcpart.pt(), kRecoSecondary);
          }
          // duplicate-track (split) relabel — overrides origin, as before
          if (find(mclabels.begin(), mclabels.end(), Rectrack.mcParticleId()) != mclabels.end()) {
            pid = kRecoFake;
          }
          mclabels.push_back(Rectrack.mcParticleId());
          fillRec(mcpart.pt(), pid);
        } else {
          fillRec(Rectrack.pt(), kRecoBkg);
        }
      } // track (mcrec) loop
    } // collision loop
  }
  void processEvtLossSigLossMCpp(ColMCTrueTable::iterator const& mcCollision, ColMCRecTablepp const& RecCols, TrackMCTrueTable const& GenParticles, BCsWithSel const&)
  {
    const float w = useMCWeight ? mcCollision.weight() : 1.f; // generator weight (Angantyr impact-parameter sampling); 1 if unweighted
    // ── MC collision must be read out (unread orbit before each TF) and inside |z| ──
    auto bc = mcCollision.bc_as<BCsWithSel>();
    if (!bc.selection_bit(o2::aod::evsel::kNoTimeFrameBorder)) {
      return;
    }
    if (isZvtxPosSelMC && std::fabs(mcCollision.posZ()) > vtxRange) {
      return;
    }

    // ── Count generated Nch in |eta| < etaRange for event loss ──────────────
    int nChMC = 0;
    int nChMCEta1 = 0;
    for (const auto& particle : GenParticles) {
      if (!particle.isPhysicalPrimary()) {
        continue;
      }
      auto pdgParticle = pdg->GetParticle(particle.pdgCode());
      if (!pdgParticle) {
        continue;
      }
      if (std::abs(pdgParticle->Charge()) < KminCharge) {
        continue;
      }
      if (std::abs(particle.eta()) < etaRange) {
        nChMC++;
      }
      if (std::abs(particle.eta()) > One) {
        continue;
      }
      nChMCEta1++;
    }

    // ── Generator classes (after nChMCEta1 is known) ─────────────────────────
    const bool isTVX = bc.selection_bit(o2::aod::evsel::kIsTriggerTVX);
    const bool isGt0 = nChMCEta1 > ZeroInt;
    std::vector<int> cls{1};
    if (isGt0) {
      cls.push_back(2);
    }
    if (isTVX) {
      cls.push_back(3);
    }
    if (isTVX && isGt0) {
      cls.push_back(4);
    }

    bool atLeastOne = false;
    int bestCollisionIndex = -1;
    int biggestNContribs = -1;

    const bool keepOld = !applyInelgt0 || isGt0; // old histograms: as before
    for (const auto& RecCol : RecCols) {

      if (biggestNContribs < RecCol.numContrib()) {
        biggestNContribs = RecCol.numContrib();
        bestCollisionIndex = RecCol.globalIndex();
      }

      if (!RecCol.sel8()) {
        continue;
      }

      if (!RecCol.selection_bit(o2::aod::evsel::kNoITSROFrameBorder)) {
        continue;
      }
      if (!RecCol.selection_bit(o2::aod::evsel::kNoTimeFrameBorder)) {
        continue;
      }
      if (std::fabs(RecCol.posZ()) > vtxRange) {
        continue;
      }
      if (isGoodZvtxFT0vsPV &&
          !RecCol.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV)) {
        continue;
      }
      if (isSameBunchPileup &&
          !RecCol.selection_bit(o2::aod::evsel::kNoSameBunchPileup)) {
        continue;
      }

      if (keepOld) {
        histos.fill(HIST("hNch_AllRecoEvt"), nChMC, w);
      } // denominator for event splitting
    }

    // ── Find best collision, apply full selection ────────────────────────────

    for (const auto& RecCol : RecCols) {
      if (!isEventSelected(RecCol)) {
        continue;
      }

      if (RecCol.globalIndex() != bestCollisionIndex) {
        continue;
      }
      atLeastOne = true;
      if (keepOld) {
        histos.fill(HIST("hNch_WRecoEvtWSelCri"), nChMC, w); // numerator for event splitting
      }
    }

    // ── NEW: class histograms (all generator classes, before the INEL>0 return) ──
    for (const int& c : cls) {
      histos.fill(HIST("hGenEvt"), nChMC, c, w);
      if (atLeastOne) {
        histos.fill(HIST("hGenEvtSel"), nChMC, c, w);
      }
    }
    for (const auto& p : GenParticles) {
      if (!isGenTrackSelected(p)) {
        continue;
      }
      for (const int& c : cls) {
        histos.fill(HIST("hGenPart"), p.pt(), nChMC, c, w);
        if (atLeastOne) {
          histos.fill(HIST("hGenPartSel"), p.pt(), nChMC, c, w);
        }
      }
    }

    if (!keepOld) {
      return;
    }
    // ── Event loss histograms ────────────────────────────────────────────────
    histos.fill(HIST("MCEventHist"), 1, w);
    histos.fill(HIST("hNchMC_AllGen"), nChMC, w); // denominator for event loss

    if (atLeastOne) {
      histos.fill(HIST("MCEventHist"), 2, w);
      histos.fill(HIST("hNchMC_WithRecoEvt"), nChMC, w); // numerator for event loss
    }

    // ── Signal loss particle loop ────────────────────────────────────────────
    for (const auto& particle : GenParticles) {
      if (!isGenTrackSelected(particle)) {
        continue;
      }

      histos.fill(HIST("hPtVsNchMC_AllGen"), particle.pt(), nChMC, w); // denominator: all generated events
      histos.fill(HIST("hgenptBeforeEvtSel"), particle.pt(), w);

      if (atLeastOne) {
        histos.fill(HIST("hPtVsNchMC_WithRecoEvt"), particle.pt(), nChMC, w); // numerator: ≥1 reco collision passing selection
        histos.fill(HIST("hgenptAfterEvtSel"), particle.pt(), w);
      }
    }
  }

  void processEvtLossSigLossMCPbPb(ColMCTrueTable::iterator const& mcCollision, ColMCRecTablePbPb const& RecCols,
                                   TrackMCTrueTable const& GenParticles, BCsWithSel const&)
  {
    const float w = useMCWeight ? mcCollision.weight() : 1.f; // generator weight (Angantyr impact-parameter sampling); 1 if unweighted
    auto bc = mcCollision.bc_as<BCsWithSel>();
    if (!bc.selection_bit(o2::aod::evsel::kNoTimeFrameBorder)) {
      return;
    }
    if (isZvtxPosSelMC && std::fabs(mcCollision.posZ()) > vtxRange) {
      return;
    }

    // ── Count generated Nch ──────────────────────────────────────────────────
    int nChMC = 0;
    int nChMCEta1 = 0;
    for (const auto& particle : GenParticles) {
      if (!particle.isPhysicalPrimary()) {
        continue;
      }
      auto pdgParticle = pdg->GetParticle(particle.pdgCode());
      if (!pdgParticle) {
        continue;
      }
      if (std::abs(pdgParticle->Charge()) < KminCharge) {
        continue;
      }
      if (std::abs(particle.eta()) < etaRange) {
        nChMC++;
      }
      if (std::abs(particle.eta()) > One) {
        continue;
      }
      nChMCEta1++;
    }

    // ── Generator classes (after nChMCEta1 is known) ─────────────────────────
    const bool isTVX = bc.selection_bit(o2::aod::evsel::kIsTriggerTVX);
    const bool isGt0 = nChMCEta1 > ZeroInt;
    std::vector<int> cls{1};
    if (isGt0) {
      cls.push_back(2);
    }
    if (isTVX) {
      cls.push_back(3);
    }
    if (isTVX && isGt0) {
      cls.push_back(4);
    }

    // ── Best collision, event-split denominator ──────────────────────────────
    bool atLeastOne = false;
    int bestCollisionIndex = -1;
    int biggestNContribs = -1;
    const bool keepOld = !applyInelgt0 || isGt0; // old histograms: as before
    for (const auto& RecCol : RecCols) {
      if (biggestNContribs < RecCol.numContrib()) {
        biggestNContribs = RecCol.numContrib();
        bestCollisionIndex = RecCol.globalIndex();
      }
      if (!RecCol.sel8()) {
        continue;
      }
      if (!RecCol.selection_bit(o2::aod::evsel::kNoITSROFrameBorder)) {
        continue;
      }
      if (!RecCol.selection_bit(o2::aod::evsel::kNoTimeFrameBorder)) {
        continue;
      }
      if (std::fabs(RecCol.posZ()) > vtxRange) {
        continue;
      }
      if (isGoodZvtxFT0vsPV && !RecCol.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV)) {
        continue;
      }
      if (isSameBunchPileup && !RecCol.selection_bit(o2::aod::evsel::kNoSameBunchPileup)) {
        continue;
      }
      if (keepOld) {
        histos.fill(HIST("hCent_AllRecoEvt"), RecCol.centFT0C(), w); // event split denominator
      }
    }

    // ── Best collision with full selection ───────────────────────────────────
    auto centrality = -999.f;
    for (const auto& RecCol : RecCols) {
      if (RecCol.globalIndex() != bestCollisionIndex) {
        continue;
      }
      if (!isEventSelected(RecCol)) {
        continue;
      }
      atLeastOne = true;
      centrality = RecCol.centFT0C();
      if (keepOld) {
        histos.fill(HIST("hCent_WRecoEvtWSelCri"), RecCol.centFT0C(), w); // event split numerator
      }
    }

    // ── NEW: class histograms (all generator classes, before the INEL>0 return) ──
    for (const int& c : cls) {
      histos.fill(HIST("hGenEvt"), nChMC, c, w);
      if (atLeastOne) {
        histos.fill(HIST("hGenEvtSel"), nChMC, c, w);
      }
    }
    for (const auto& p : GenParticles) {
      if (!isGenTrackSelected(p)) {
        continue;
      }
      for (const int& c : cls) {
        histos.fill(HIST("hGenPart"), p.pt(), nChMC, c, w);
        if (atLeastOne) {
          histos.fill(HIST("hGenPartSel"), p.pt(), nChMC, c, w);
        }
      }
    }

    // ── Old histograms: only INEL>0 events when applyInelgt0 ─────────────────
    if (!keepOld) {
      return;
    }

    histos.fill(HIST("MCEventHist"), 1, w);
    histos.fill(HIST("hImpactParameterGen"), mcCollision.impactParameter(), w);
    histos.fill(HIST("hNchMC_AllGen"), nChMC, w); // denominator for event loss
    if (atLeastOne) {
      histos.fill(HIST("MCEventHist"), 2, w);
      histos.fill(HIST("hImpactParameterRec"), mcCollision.impactParameter(), w);
      histos.fill(HIST("hImpactParvsCentrRec"), centrality, mcCollision.impactParameter(), w);
      histos.fill(HIST("hNchMC_WithRecoEvt"), nChMC, w);
      histos.fill(HIST("hNchVsCent_WithRecoEvt"), centrality, nChMC, w);
    }
    for (const auto& particle : GenParticles) {
      if (!isGenTrackSelected(particle)) {
        continue;
      }
      histos.fill(HIST("hPtVsNchMC_AllGen"), particle.pt(), nChMC, w);
      histos.fill(HIST("hgenptBeforeEvtSelPbPb"), particle.pt(), mcCollision.impactParameter(), w);
      if (atLeastOne) {
        histos.fill(HIST("hPtVsNchMC_WithRecoEvt"), particle.pt(), nChMC, w);
        histos.fill(HIST("hgenptAfterEvtSelPbPb"), particle.pt(), mcCollision.impactParameter(), w);
      }
    }
  }

  PROCESS_SWITCH(PtmultCorr, processDataPbPb, "process data heavy-ion", false);
  PROCESS_SWITCH(PtmultCorr, processDatapp, "process data pp", false);
  PROCESS_SWITCH(PtmultCorr, processMCeffPbPb, "process MC heavy-ion", false);
  PROCESS_SWITCH(PtmultCorr, processMCeffpp, "process MC pp", false);
  PROCESS_SWITCH(PtmultCorr, processEvtLossSigLossMCpp, "process Signal Loss, Event Loss", false);
  PROCESS_SWITCH(PtmultCorr, processEvtLossSigLossMCPbPb, "process Signal Loss, Event Loss", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<PtmultCorr>(cfgc)};
}
