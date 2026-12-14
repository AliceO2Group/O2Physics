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

/// \file taskLambdaSpinCorr.cxx
/// \brief Analysis task for Lambda spin spin correlation
///
/// \author sourav.kundu@cern.ch
/// \author ravindra.singh@cern.ch

#include "PWGLF/DataModel/LFSpincorrelationTables.h"

#include "Common/Core/RecoDecay.h"

#include <CCDB/BasicCCDBManager.h>
#include <CCDB/CcdbApi.h>
#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/ASoAHelpers.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/BinningPolicy.h>
#include <Framework/Configurable.h>
#include <Framework/EndOfStreamContext.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <Math/GenVector/Boost.h>
#include <Math/Vector4D.h> // IWYU pragma: keep (do not replace with Math/Vector4Dfwd.h)
#include <Math/Vector4Dfwd.h>
#include <TH3.h>
#include <TMath.h>
#include <TVector3.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath> // for std::abs
#include <cstddef>
#include <cstdint>
#include <deque>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::soa;

// Compute the competing mass under the K0s (pi+, pi-) hypothesis.
template <typename T>
static double getK0sCompetingMass(T const& v0)
{
  const ROOT::Math::PtEtaPhiMVector lambda(
    v0.lambdaPt(), v0.lambdaEta(), v0.lambdaPhi(), v0.lambdaMass());

  const ROOT::Math::PtEtaPhiMVector posDaugh(
    v0.protonPt(), v0.protonEta(), v0.protonPhi(),
    o2::constants::physics::MassProton);

  const auto negDaugh = lambda - posDaugh;

  //
  const ROOT::Math::PtEtaPhiMVector pi1(
    posDaugh.Pt(), posDaugh.Eta(), posDaugh.Phi(),
    o2::constants::physics::MassPionCharged);

  const ROOT::Math::PtEtaPhiMVector pi2(
    negDaugh.Pt(), negDaugh.Eta(), negDaugh.Phi(),
    o2::constants::physics::MassPionCharged);

  return (pi1 + pi2).M();
}

template <typename Container, typename SelectionFunc>
static std::vector<int64_t> getCleanCandidateIndices(
  const Container& candidates,
  SelectionFunc&& passSelection)
{
  std::vector<int64_t> selected;
  selected.reserve(candidates.size());

  for (auto const& c : candidates) {
    if (passSelection(c)) {
      selected.push_back(c.globalIndex());
    }
  }

  std::vector<bool> dirty(selected.size(), false);
  for (size_t i = 0; i < selected.size(); ++i) {
    for (size_t j = i + 1; j < selected.size(); ++j) {
      auto a = candidates.iteratorAt(selected[i]);
      auto b = candidates.iteratorAt(selected[j]);
      if (hasSharedDaughters(a, b)) {
        dirty[i] = true;
        dirty[j] = true;
      }
    }
  }

  std::vector<int64_t> clean;
  clean.reserve(selected.size());
  for (size_t i = 0; i < selected.size(); ++i) {
    if (!dirty[i]) {
      clean.push_back(selected[i]);
    }
  }
  return clean;
}

static inline double getKStar(
  const ROOT::Math::PtEtaPhiMVector& p1,
  const ROOT::Math::PtEtaPhiMVector& p2)
{
  const auto pair = p1 + p2;

  ROOT::Math::Boost boostToPairCM(pair.BoostToCM());
  const auto p1CM = boostToPairCM(p1);

  return std::sqrt(
    p1CM.Px() * p1CM.Px() +
    p1CM.Py() * p1CM.Py() +
    p1CM.Pz() * p1CM.Pz());
}

struct PionKin {
  double pt, eta, phi;
};

static inline PionKin getPionKinematics(
  double lambdaPt, double lambdaEta, double lambdaPhi,
  double protonPt, double protonEta, double protonPhi)
{
  // const double mP = o2::constants::physics::MassProton;

  // Λ momentum energy
  const double pxL = lambdaPt * std::cos(lambdaPhi);
  const double pyL = lambdaPt * std::sin(lambdaPhi);
  const double pzL = lambdaPt * std::sinh(lambdaEta);
  // const double EL  = std::sqrt(pxL*pxL + pyL*pyL + pzL*pzL + lambdaMass*lambdaMass);

  // proton momentum and energy
  const double pxP = protonPt * std::cos(protonPhi);
  const double pyP = protonPt * std::sin(protonPhi);
  const double pzP = protonPt * std::sinh(protonEta);
  // const double EP  = std::sqrt(pxP*pxP + pyP*pyP + pzP*pzP + mP*mP);

  // π momentum and energy
  const double pxPi = pxL - pxP;
  const double pyPi = pyL - pyP;
  const double pzPi = pzL - pzP;

  PionKin out{};
  out.pt = std::sqrt(pxPi * pxPi + pyPi * pyPi);

  if (out.pt < 1e-6) {
    out.eta = 0.0;
    out.phi = 0.0;
    return out;
  }
  out.eta = std::asinh(pzPi / out.pt);
  out.phi = std::atan2(pyPi, pxPi);
  return out;
}

namespace mcacc
{
// event
template <typename Coll>
static inline float cent(const Coll& c)
{
  return c.centmc();
}

template <typename Coll>
static inline float posz(const Coll& c)
{
  return c.poszmc();
}

// pair / v0 candidate
template <typename T>
static inline int v0Status(const T& t)
{
  return t.v0Statusmc();
}

template <typename T>
static inline bool doubleStatus(const T& t)
{
  return t.doubleStatusmc();
}

template <typename T>
static inline float v0CosPA(const T& t)
{
  return t.v0Cospamc();
}

template <typename T>
static inline float v0Radius(const T& t)
{
  return t.v0Radiusmc();
}

template <typename T>
static inline float dcaPos(const T& t)
{
  return t.dcaPositivemc();
}

template <typename T>
static inline float dcaNeg(const T& t)
{
  return t.dcaNegativemc();
}

template <typename T>
static inline float dcaDau(const T& t)
{
  return t.dcaBetweenDaughtermc();
}

template <typename T>
static inline float lamPt(const T& t)
{
  return t.lambdaPtmc();
}

template <typename T>
static inline float lamEta(const T& t)
{
  return t.lambdaEtamc();
}

template <typename T>
static inline float lamPhi(const T& t)
{
  return t.lambdaPhimc();
}

template <typename T>
static inline float lamMass(const T& t)
{
  return t.lambdaMassmc();
}

template <typename T>
static inline float prPt(const T& t)
{
  return t.protonPtmc();
}

template <typename T>
static inline float prEta(const T& t)
{
  return t.protonEtamc();
}

template <typename T>
static inline float prPhi(const T& t)
{
  return t.protonPhimc();
}

template <typename T>
static inline int prIdx(const T& t)
{
  return t.protonIndexmc();
}

template <typename T>
static inline int piIdx(const T& t)
{
  return t.pionIndexmc();
}

template <typename T>
static inline float dcaV0ToPVMC(const T& t)
{
  return t.dcaV0ToPVmc();
}

} // namespace mcacc

// Optional fixed-leg correction pointers kept outside the task struct.
static TH3D* gFixedLLRep1 = nullptr;
static TH3D* gFixedULRep1 = nullptr;
static TH3D* gFixedALALRep1 = nullptr;

static TH3D* gFixedLLRep2 = nullptr;
static TH3D* gFixedULRep2 = nullptr;
static TH3D* gFixedALALRep2 = nullptr;

struct lambdaspincorrderived {
  // BinningType colBinning;
  struct : ConfigurableGroup {
    Configurable<std::string> cfgURL{"cfgURL", "http://alice-ccdb.cern.ch", "Address of the CCDB to browse"};
    Configurable<int64_t> nolaterthan{"ccdb-no-later-than", std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count(), "Latest acceptable timestamp of creation for the object"};
    Configurable<bool> useFixedWeight{"useFixedWeight", false, "Use additional fixed-leg correction with useweight"};
    Configurable<std::vector<std::string>> ConfWeightPaths{
      "ConfWeightPaths",
      std::vector<std::string>{},
      "Replaced-leg CCDB paths in order: REP_LL_leg1,REP_UL_leg1,REP_ALAL_leg1,REP_LL_leg2,REP_UL_leg2,REP_ALAL_leg2"};
    Configurable<std::vector<std::string>> ConfFixedWeightPaths{
      "ConfFixedWeightPaths",
      std::vector<std::string>{},
      "Fixed-leg CCDB paths in order: FIX_LL_forRepLeg1,FIX_UL_forRepLeg1,FIX_ALAL_forRepLeg1,FIX_LL_forRepLeg2,FIX_UL_forRepLeg2,FIX_ALAL_forRepLeg2"};
  } cfgCcdbParam;

  struct : ConfigurableGroup {
    ConfigurableAxis cfgMixRadiusBins{"cfgMixRadiusBins", {VARIABLE_WIDTH, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 10.0, 12.0, 15.0, 20.0, 25.0, 33.0}, "Radius bins for V6 radius buffer"};
  } cfgMixRadiusParam;

  // Enable access to the CCDB for the offset and correction constants and save them in dedicated variables.
  Service<o2::ccdb::BasicCCDBManager> ccdb{};
  o2::ccdb::CcdbApi ccdbApi;
  TH3D* hweight1{};
  TH3D* hweight2{};
  TH3D* hweight3{};
  TH3D* hweight4{};

  TH3D* hweight12{};
  TH3D* hweight22{};
  TH3D* hweight32{};
  TH3D* hweight42{};

  // ---------- NUA single-particle weights in (phi, eta) ----------
  TH2D* hNUALambda = nullptr;
  TH2D* hNUAAntiLambda = nullptr;

  Configurable<bool> useNUA{"useNUA", false, "Apply single-candidate NUA weight in (phi,eta)"};
  Configurable<std::string> ConfNUAPathLambda{"ConfNUAPathLambda", "", "CCDB path for Lambda NUA TH2D(phi,eta)"};
  Configurable<std::string> ConfNUAPathAntiLambda{"ConfNUAPathAntiLambda", "", "CCDB path for AntiLambda NUA TH2D(phi,eta)"};

  // Mixing selection and binning
  Configurable<std::vector<float>> massMixEdges{"massMixEdges", {1.09f, 1.108f, 1.122f, 1.14f}, "Mass-mixing region edges: [SB low | signal | SB high]"};
  Configurable<int> cfgMixLegMode{"cfgMixLegMode", 0, "0=replace leg-1 only, 1=replace leg-2 only, 2=do both one-leg replacements"};
  Configurable<int> cfgV5MassBins{"cfgV5MassBins", 5, "Number of fixed mass bins for V5 mixing"};
  Configurable<int> cfgV5NeighborPt{"cfgV5NeighborPt", 0, "v5: neighbor bins in pT (use symmetric ±N, edge-safe)"};
  Configurable<int> cfgV5NeighborEta{"cfgV5NeighborEta", 0, "v5: neighbor bins in eta (use symmetric ±N, edge-safe)"};
  Configurable<int> cfgV5NeighborPhi{"cfgV5NeighborPhi", 0, "v5: neighbor bins in phi (use symmetric ±N, periodic wrap)"};
  Configurable<int> cfgV5MaxMatches{"cfgV5MaxMatches", 50, "v5: max ME replacements per SE pair (after all cuts)"};
  Configurable<uint64_t> cfgMixSeed{"cfgMixSeed", 0xdecafbadULL, "RNG seed for downsampling matches (deterministic)"};
  Configurable<bool> cfgV6CarryUnmatched{"cfgV6CarryUnmatched", false, "Carry data and MC V6 replacement branches with zero matches to later data frames"};
  Configurable<int> cfgV6MaxPendingBranches{"cfgV6MaxPendingBranches", 0, "Maximum retained V6 branches per data or MC buffer; <=0 means unlimited"};
  Configurable<int> cfgV6MaxPendingAge{"cfgV6MaxPendingAge", 0, "Maximum later data frames searched by a retained V6 branch; <=0 means unlimited"};
  Configurable<bool> cfgV6LogPending{"cfgV6LogPending", false, "Print one V6 pending-branch summary per data frame"};

  // Event and candidate mixing cuts
  Configurable<float> centMin{"centMin", 0, "Minimum Centrality"};
  Configurable<float> centMax{"centMax", 80, "Maximum Centrality"};
  Configurable<int> nEvtMixing{"nEvtMixing", 10, "Number of events to mix"};
  ConfigurableAxis CfgVtxBins{"CfgVtxBins", {VARIABLE_WIDTH, -10, -8, -6, -4, -2, 0, 2, 4, 6, 8, 10}, "Mixing bins - z-vertex"};
  ConfigurableAxis CfgMultBins{"CfgMultBins", {VARIABLE_WIDTH, 0, 110}, "Mixing bins - centrality"};
  Configurable<float> etaMix{"etaMix", 0.1, "Eta cut on event mixing"};
  Configurable<float> ptMix{"ptMix", 0.1, "Pt cut on event mixing"};
  Configurable<float> phiMix{"phiMix", 0.1, "Phi cut on event mixing"};
  Configurable<float> massMix{"massMix", 0.0028, "Masscut on event mixing"};
  Configurable<bool> userapidity{"userapidity", 1, "Use Rapidity for mixing"};

  // Lambda selection ////////////
  Configurable<unsigned> harmonic{"harmonic", 1, "Harmonic phi"};
  Configurable<unsigned> harmonicDphi{"harmonicDphi", 2, "Harmonic delta phi"};
  Configurable<bool> useweight{"useweight", 0, "Use weight"};
  Configurable<bool> usePDGM{"usePDGM", 1, "Use PDG mass"};
  Configurable<bool> useAdditionalHisto{"useAdditionalHisto", 0, "Backward-compatible switch for extra Rap/Phi/PairMass THnSparse"};

  // Output-control switches.  Keep the final mass-mass-costheta sparse on by default,
  // but allow heavy QA/additional sparses to be disabled in production.

  struct : ConfigurableGroup {
    Configurable<bool> fillBasicQAHistos{"fillBasicQAHistos", true, "Fill light QA histograms: pT-y, phi-eta, centrality, dphi, pt/eta vs cent"};
    Configurable<bool> fillReplacementQAHistos{"fillReplacementQAHistos", true, "Fill raw TGT/REP single-candidate replacement QA maps"};
    Configurable<bool> fillFixedLegQAHistos{"fillFixedLegQAHistos", false, "Fill fixed-leg TGT/SUC QA maps"};
    Configurable<bool> fillWeightQAHistos{"fillWeightQAHistos", true, "Fill weighted/final-weighted REP/FIX QA maps"};
    Configurable<bool> fillAnalysisSparses{"fillAnalysisSparses", false, "Fill extra deltaR/deltaRap/deltaPhi Analysis THnSparse objects"};
    Configurable<bool> fillAdditionalSparses{"fillAdditionalSparses", false, "Fill extra rapidity/dphi/pair-mass THnSparse objects"};
    Configurable<bool> checkDoubleStatus{"checkDoubleStatus", 0, "Check Double status"};

    Configurable<bool> fillkStarSparses{"fillkStarSparses", true, "Fill extra deltaR/deltaRap/deltaPhi kStar THnSparse objects"};

  } fillHistConfig;

  Configurable<float> ptMin{"ptMin", 0.5, "V0 Pt minimum"};
  Configurable<float> ptMax{"ptMax", 3.0, "V0 Pt maximum"};
  Configurable<float> MassMin{"MassMin", 1.09, "V0 Mass minimum"};
  Configurable<float> MassMax{"MassMax", 1.14, "V0 Mass maximum"};

  Configurable<float> rapidity{"rapidity", 0.5, "Rapidity cut on lambda"};
  Configurable<float> v0eta{"v0eta", 0.8, "Eta cut on lambda"};

  struct : ConfigurableGroup {
    std::string prefix = "v0Configuration";
    Configurable<float> cosPA{"cosPA", 0.995, "Cosine Pointing Angle"};
    Configurable<float> radiusMin{"radiusMin", 3, "Minimum V0 radius"};
    Configurable<float> radiusMax{"radiusMax", 30, "Maximum V0 radius"};
    Configurable<float> dcaProton{"dcaProton", 0.1, "DCA Proton"};
    Configurable<float> dcaPion{"dcaPion", 0.2, "DCA Pion"};
    Configurable<float> dcaDaughters{"dcaDaughters", 1.0, "DCA between daughters"};
    Configurable<float> dcaV0ToPV{"dcaV0ToPV", 1.2, "DCA V0 to PV cut on lambda"};
    Configurable<float> v0etaMixBuffer{"v0etaMixBuffer", 0.5, "Eta cut on mix event buffer"};

    Configurable<bool> useK0sRejection{"useK0sRejection", true, "Apply K0s competing mass rejection"};
    Configurable<float> confK0sMassWindow{"confK0sMassWindow", 0.01f, "K0s competing mass rejection window (GeV/c^2)"};

  } v0Configurations;

  // Event Mixing
  Configurable<int> cosDef{"cosDef", 1, "Defination of cos"};

  ConfigurableAxis ax_dphi_h{"ax_dphi_h", {VARIABLE_WIDTH, 0.0, 2.0 * TMath::Pi()}, "Δφ_h"};
  ConfigurableAxis ax_deta{"ax_deta", {VARIABLE_WIDTH, -1.0, 1.0}, "Δη"};
  ConfigurableAxis ax_ptpair{"ax_ptpair", {VARIABLE_WIDTH, 0.0, 10.0}, "p_{T,pair} (GeV/c)"};

  // THnsparse bining
  ConfigurableAxis configThnAxisInvMass{"configThnAxisInvMass", {50, 1.09, 1.14}, "#it{M} (GeV/#it{c}^{2})"};
  ConfigurableAxis configThnAxisR{"configThnAxisR", {VARIABLE_WIDTH, 0.0, 8.0}, "#it{R}"};
  ConfigurableAxis configThnAxisPt{"configThnAxisPt", {40, 0.5, 4.5}, "#it{R}"};
  ConfigurableAxis configThnAxisRap{"configThnAxisRap", {16, -0.8, 0.8}, "#it{R}"};
  ConfigurableAxis configThnAxisPol{"configThnAxisPol", {VARIABLE_WIDTH, 0.0, 8.0}, "cos#it{#theta *}"};
  ConfigurableAxis configThnAxisCentrality{"configThnAxisCentrality", {VARIABLE_WIDTH, 0.0, 80.0}, "Centrality"};
  ConfigurableAxis configThnAxisRapidity{"configThnAxisRapidity", {VARIABLE_WIDTH, 0.0, 1.0}, "Rapidity"};
  ConfigurableAxis configThnAxisPairMass{"configThnAxisPairMass", {VARIABLE_WIDTH, 2.0, 3.0}, "PairMass"};
  ConfigurableAxis configThnAxisPhi{"configThnAxisPhi", {VARIABLE_WIDTH, 0.0, 2.0 * TMath::Pi()}, "Phi"};

  ConfigurableAxis configThnAxisDeltaPhi{"configThnAxisDeltaPhi", {VARIABLE_WIDTH, 0.0, TMath::Pi() / 6, 2.0 * TMath::Pi() / 6, 3.0 * TMath::Pi() / 6, 4.0 * TMath::Pi() / 6, 5.0 * TMath::Pi() / 6, TMath::Pi()}, "Delta Phi"};
  ConfigurableAxis configThnAxisDeltaR{"configThnAxisDeltaR", {VARIABLE_WIDTH, 0.0, 0.5, 1.2, 2.0, 3.1, 4.0}, "Delta R"};
  ConfigurableAxis configThnAxisDeltaRnew{"configThnAxisDeltaRnew", {VARIABLE_WIDTH, 0.0, 0.4, 0.8, 1.2, 1.8, 2.4, 3.1}, "Delta R"};
  ConfigurableAxis configThnAxisDeltaRap{"configThnAxisDeltaRap", {VARIABLE_WIDTH, 0.0, 0.2, 0.5, 1.0, 1.6}, "Delta Rap"};

  ConfigurableAxis configThnAxisKStar{"configThnAxisKStar", {VARIABLE_WIDTH, 0.0, 0.1, 0.2, 1.0}, "#it{k}^{*} (GeV/#it{c})"};

  // Lambda pairs inside the same V0 jet (processDataJets, input table aod::LambdaJets).
  // Kept in one group: the task is close to the framework limit of 99 data members.
  struct : ConfigurableGroup {
    std::string prefix = "jetConfiguration";
    Configurable<std::vector<float>> jetRadii{"jetRadii", std::vector<float>{}, "Accepted jet radii R (empty: all radii stored by the producer); R is also an axis of the jet sparses"};
    Configurable<float> jetPtMin{"jetPtMin", 5.f, "Minimum jet pT (GeV/c)"};
    Configurable<float> jetPtMax{"jetPtMax", 1000.f, "Maximum jet pT (GeV/c)"};
    Configurable<float> jetEtaMax{"jetEtaMax", 0.9f, "Track acceptance |eta|, used for the jet eta cut"};
    Configurable<bool> useFiducialEta{"useFiducialEta", true, "Jet axis inside |eta| < jetEtaMax - R (false: |eta| < jetEtaMax)"};
    Configurable<float> maxDeltaRLambdaJet{"maxDeltaRLambdaJet", -1.f, "If > 0, also require DeltaR(Lambda, jet axis) < maxDeltaRLambdaJet"};
    Configurable<float> minZLambda{"minZLambda", 0.f, "Minimum z = pT(Lambda) / pT(jet)"};
    Configurable<bool> doMixing{"doMixing", true, "Also fill the mixed-event in-jet sparses"};
    Configurable<bool> mixRequireInJet{"mixRequireInJet", true, "Mixed event: the replacing Lambda must be inside a selected jet with the same R (false: any selected Lambda)"};
    ConfigurableAxis configThnAxisJetPt{"configThnAxisJetPt", {VARIABLE_WIDTH, 5.0, 10.0, 15.0, 20.0, 30.0, 50.0, 200.0}, "#it{p}_{T,jet} (GeV/#it{c})"};
    ConfigurableAxis configThnAxisJetR{"configThnAxisJetR", {VARIABLE_WIDTH, 0.15, 0.25, 0.35, 0.45, 0.55, 0.65}, "jet #it{R}"};
    ConfigurableAxis configThnAxisJetPairDeltaR{"configThnAxisJetPairDeltaR", {VARIABLE_WIDTH, 0.0, 0.1, 0.2, 0.3, 0.4, 0.6, 0.8, 1.2}, "#Delta#it{R}_{#Lambda#Lambda}"};
  } jetConfiguration;

  HistogramRegistry histos{"histos", {}, OutputObjHandlingPolicy::AnalysisObject};

  // -------------------------
  // Systematics control
  // -------------------------

  struct SysCuts {
    // Topology cut
    float maxDcaDaughters;
    float minRadius;
    float maxRadius;
    float mincosPA;
    float mindcaProton;
    float mindcaPion;
    float maxdcaV0ToPV;
  };

  std::vector<SysCuts> sysCuts; // sysCuts[0] = default; sysCuts[1..] random unique
  int nSysTotal = 1;

  void buildSystematicCuts()
  {

    // 2/3 options per cut: index 0 = DEFAULT, index 1/2 = variations
    // Fill these with the exact values you want (I used your def as index 0 + your old options as 1/2)
    const std::array<float, 2> optDcaDaughter{1.00f, 0.90f};
    const std::array<float, 2> optminRadius{1.20f, 1.00f};
    const std::array<float, 2> optmaxRadius{23.0f, 35.0f};
    const std::array<float, 2> optcosPA{0.999f, 0.995f};

    const std::array<float, 3> optdcaProton{0.07f, 0.05f, 0.08f};
    const std::array<float, 3> optdcaPion{0.2f, 0.1f, 0.3f};
    const std::array<float, 3> optdcaV0ToPV{1.2f, 1.0f, 1.4f};

    // Helper: build SysCuts from chosen indices (0..2)
    auto buildFromIdx = [&](int i0, int i1, int i2, int i3,
                            int i4, int i5, int i6) -> SysCuts {
      SysCuts c{};
      c.maxDcaDaughters = optDcaDaughter[i0];
      c.minRadius = optminRadius[i1];
      c.maxRadius = optmaxRadius[i2];
      c.mincosPA = optcosPA[i3];

      c.mindcaProton = optdcaProton[i4];
      c.mindcaPion = optdcaPion[i5];
      c.maxdcaV0ToPV = optdcaV0ToPV[i6];
      return c;
    };
    sysCuts.clear();
    // sysId=0 must be strict default (all indices = 0)
    SysCuts def = buildFromIdx(0, 0, 0, 0, 0, 0, 0);
    sysCuts.push_back(def);
    // sysId = 1:
    sysCuts.push_back(buildFromIdx(1, 0, 0, 0, 0, 0, 0));
    // sysId = 2:
    sysCuts.push_back(buildFromIdx(0, 1, 0, 0, 0, 0, 0));
    // sysId = 3
    sysCuts.push_back(buildFromIdx(0, 0, 1, 0, 0, 0, 0));
    // sysId = 4
    sysCuts.push_back(buildFromIdx(0, 0, 0, 1, 0, 0, 0));

    // sysId = 5
    sysCuts.push_back(buildFromIdx(0, 0, 0, 0, 1, 0, 0));
    // sysId = 6
    sysCuts.push_back(buildFromIdx(0, 0, 0, 0, 2, 0, 0));
    // sysId = 7
    sysCuts.push_back(buildFromIdx(0, 0, 0, 0, 0, 1, 0));
    // sysId = 8
    sysCuts.push_back(buildFromIdx(0, 0, 0, 0, 0, 2, 0));
    // sysId = 9
    sysCuts.push_back(buildFromIdx(0, 0, 0, 0, 0, 0, 1));
    // sysId = 10
    sysCuts.push_back(buildFromIdx(0, 0, 0, 0, 0, 0, 2));

    nSysTotal = static_cast<int>(sysCuts.size());

    // print all configurations
    LOGF(info, "========================================");
    LOGF(info, "Total systematic configurations: %d", nSysTotal);
    LOGF(info, "sysId=0: DEFAULT (all cuts at default)");
    LOGF(info, "sysId=1: maxDcaDaughters %.2f -> %.2f",
         optDcaDaughter[0], optDcaDaughter[1]);
    LOGF(info, "sysId=2: minRadius %.2f -> %.2f",
         optminRadius[0], optminRadius[1]);
    LOGF(info, "sysId=3: maxRadius %.2f -> %.2f",
         optmaxRadius[0], optmaxRadius[1]);
    LOGF(info, "sysId=4: mincosPA %.3f -> %.3f",
         optcosPA[0], optcosPA[1]);
    LOGF(info, "sysId=5: mindcaProton %.2f -> %.2f (tighter)",
         optdcaProton[0], optdcaProton[1]);
    LOGF(info, "sysId=6: mindcaProton %.2f -> %.2f (looser)",
         optdcaProton[0], optdcaProton[2]);
    LOGF(info, "sysId=7: mindcaPion %.2f -> %.2f (tighter)",
         optdcaPion[0], optdcaPion[1]);
    LOGF(info, "sysId=8: mindcaPion %.2f -> %.2f (looser)",
         optdcaPion[0], optdcaPion[2]);
    LOGF(info, "sysId=9: maxdcaV0ToPV %.2f -> %.2f (tighter)",
         optdcaV0ToPV[0], optdcaV0ToPV[1]);
    LOGF(info, "sysId=10: maxdcaV0ToPV %.2f -> %.2f (looser)",
         optdcaV0ToPV[0], optdcaV0ToPV[2]);
    LOGF(info, "========================================");
  }

  void init(o2::framework::InitContext&)
  {

    const AxisSpec effPt{25, 0., 5., "truth pT (GeV/c)"};
    const AxisSpec effDR{120, 0., 6., "truth deltaR (y,phi)"};
    const AxisSpec effY{40, -1., 1., "truth rapidity"};

    const AxisSpec effPhi{36, -TMath::Pi(), TMath::Pi(), "truth phi (rad)"};
    const AxisSpec effCent{100, 0., 100., "selected reconstructed-event percentile"};
    histos.add("PairEff/GenLL", "Generated LL;pT1;pT2;deltaR;centrality;y1;y2;phi1;phi2", HistType::kTHnSparseF, {effPt, effPt, effDR, effCent, effY, effY, effPhi, effPhi}, true);
    histos.add("PairEff/MatchedLL", "Matched LL;pT1;pT2;deltaR;centrality;y1;y2;phi1;phi2", HistType::kTHnSparseF, {effPt, effPt, effDR, effCent, effY, effY, effPhi, effPhi}, true);
    histos.add("PairEff/GenUL", "Generated UL;pT Lambda;pT antiLambda;deltaR;centrality;y1;y2;phi1;phi2", HistType::kTHnSparseF, {effPt, effPt, effDR, effCent, effY, effY, effPhi, effPhi}, true);
    histos.add("PairEff/MatchedUL", "Matched UL;pT Lambda;pT antiLambda;deltaR;centrality;y1;y2;phi1;phi2", HistType::kTHnSparseF, {effPt, effPt, effDR, effCent, effY, effY, effPhi, effPhi}, true);
    histos.add("PairEff/GenAA", "Generated AA;pT1;pT2;deltaR;centrality;y1;y2;phi1;phi2", HistType::kTHnSparseF, {effPt, effPt, effDR, effCent, effY, effY, effPhi, effPhi}, true);
    histos.add("PairEff/MatchedAA", "Matched AA;pT1;pT2;deltaR;centrality;y1;y2;phi1;phi2", HistType::kTHnSparseF, {effPt, effPt, effDR, effCent, effY, effY, effPhi, effPhi}, true);
    histos.add("PairEff/GenCounts", "Generated pairs;LL / UL / AA", HistType::kTH1D, {{3, 0., 3.}}, true);
    histos.add("PairEff/MatchedCounts", "Matched pairs;LL / UL / AA", HistType::kTH1D, {{3, 0., 3.}}, true);
    histos.add("PairEff/Events", "Selected event rows examined", HistType::kTH1D, {{1, 0., 1.}});

    // Single-particle efficiency: independent of whether another Lambda exists.
    histos.add("SingleEff/GenLambda", "Generated Lambda;pT;y;phi", HistType::kTHnSparseF, {effPt, effY, effPhi}, true);
    histos.add("SingleEff/MatchedLambda", "Matched Lambda;pT;y;phi", HistType::kTHnSparseF, {effPt, effY, effPhi}, true);
    histos.add("SingleEff/GenAntiLambda", "Generated antiLambda;pT;y;phi", HistType::kTHnSparseF, {effPt, effY, effPhi}, true);
    histos.add("SingleEff/MatchedAntiLambda", "Matched antiLambda;pT;y;phi", HistType::kTHnSparseF, {effPt, effY, effPhi}, true);

    // Laura: Δη–Δφ for same-charge ΛΛ in the first ΔR bin
    const int nBinsDEta = 80;
    const double dEtaMin = -0.15;
    const double dEtaMax = 0.15;

    const int nBinsDPhi = 80;
    const double dPhiMin = -0.15;
    const double dPhiMax = 0.15;

    histos.add("hDEtaDPhiKStar_pp_SE",
               "p-p #Delta#eta vs #Delta#phi vs #DeltaR vs #it{k}^{*} (same-charge #Lambda#Lambda);#Delta#eta;#Delta#phi;#DeltaR;#it{k}^{*}",
               HistType::kTHnSparseF,
               {{nBinsDEta, dEtaMin, dEtaMax},
                {nBinsDPhi, dPhiMin, dPhiMax},
                {configThnAxisDeltaRnew},
                {configThnAxisKStar}});

    histos.add("hDEtaDPhiKStar_pipi_SE",
               "#pi-#pi #Delta#eta vs #Delta#phi vs #DeltaR vs #it{k}^{*} (same-charge #Lambda#Lambda);#Delta#eta;#Delta#phi;#DeltaR;#it{k}^{*}",
               HistType::kTHnSparseF,
               {{nBinsDEta, dEtaMin, dEtaMax},
                {nBinsDPhi, dPhiMin, dPhiMax},
                {configThnAxisDeltaRnew},
                {configThnAxisKStar}});

    histos.add("hDEtaDPhiKStar_ppi_SE",
               "p-#pi #Delta#eta vs #Delta#phi vs #DeltaR vs #it{k}^{*} (same-charge #Lambda#Lambda);#Delta#eta;#Delta#phi;#DeltaR;#it{k}^{*}",
               HistType::kTHnSparseF,
               {{nBinsDEta, dEtaMin, dEtaMax},
                {nBinsDPhi, dPhiMin, dPhiMax},
                {configThnAxisDeltaRnew},
                {configThnAxisKStar}});

    histos.add("hDEtaDPhiKStar_pip_SE",
               "#pi-p #Delta#eta vs #Delta#phi vs #DeltaR vs #it{k}^{*} (same-charge #Lambda#Lambda);#Delta#eta;#Delta#phi;#DeltaR;#it{k}^{*}",
               HistType::kTHnSparseF,
               {{nBinsDEta, dEtaMin, dEtaMax},
                {nBinsDPhi, dPhiMin, dPhiMax},
                {configThnAxisDeltaRnew},
                {configThnAxisKStar}});

    buildSystematicCuts();

    nSysTotal = static_cast<int>(sysCuts.size()); // or whatever vector you fill
    LOGF(info, "sysCuts.size()=%zu  nSysTotal=%d", sysCuts.size(), nSysTotal);
    const AxisSpec thnAxisSys{nSysTotal, -0.5f, static_cast<float>(nSysTotal) - 0.5f, "sysId"};

    if (fillHistConfig.fillBasicQAHistos) {
      histos.add("hPtRadiusV0", "V0 QA;#it{p}_{T}^{V0} (GeV/#it{c});V0 decay radius (cm)", kTH2F, {{100, 0.0, 10.0}, {120, 0.0, 45.0}});
      histos.add("hPtYSame", "hPtYSame", kTH2F, {{100, 0.0, 10.0}, {200, -1.0, 1.0}});
      histos.add("hPtYMix", "hPtYMix", kTH2F, {{100, 0.0, 10.0}, {200, -1.0, 1.0}});
      histos.add("hPhiEtaSame", "hPhiEtaSame", kTH2F, {{720, 0.0, 2.0 * TMath::Pi()}, {200, -1.0, 1.0}});
      histos.add("hPhiEtaMix", "hPhiEtaMix", kTH2F, {{720, 0.0, 2.0 * TMath::Pi()}, {200, -1.0, 1.0}});
      histos.add("hCentrality", "Centrality distribution", kTH1F, {{configThnAxisCentrality}});
      histos.add("deltaPhiSame", "deltaPhiSame", HistType::kTH1D, {{72, -TMath::Pi(), TMath::Pi()}}, true);
      histos.add("deltaPhiMix", "deltaPhiMix", HistType::kTH1D, {{72, -TMath::Pi(), TMath::Pi()}}, true);
      histos.add("ptCent", "ptCent", HistType::kTH2D, {{100, 0.0, 10.0}, {8, 0.0, 80.0}}, true);
      histos.add("etaCent", "etaCent", HistType::kTH2D, {{32, -0.8, 0.8}, {8, 0.0, 80.0}}, true);
      histos.add("hNMEperSE_leg1", "ME replacements per SE pair, leg1", HistType::kTH1D, {{12, -0.5, 11.5}}, true);
      histos.add("hNMEperSE_leg2", "ME replacements per SE pair, leg2", HistType::kTH1D, {{12, -0.5, 11.5}}, true);
    }

    if (fillHistConfig.fillWeightQAHistos) {
      // QA for weighting
      histos.add("REP_LL_leg1_weighted",
                 "Weighted repl LL leg1;#phi;y/#eta;p_{T}",
                 HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      histos.add("REP_LAL_leg1_weighted",
                 "Weighted repl LAL leg1;#phi;y/#eta;p_{T}",
                 HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      histos.add("REP_ALL_leg1_weighted",
                 "Weighted repl ALL leg1;#phi;y/#eta;p_{T}",
                 HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      histos.add("REP_ALAL_leg1_weighted",
                 "Weighted repl ALAL leg1;#phi;y/#eta;p_{T}",
                 HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      histos.add("REP_LL_leg2_weighted",
                 "Weighted repl LL leg2;#phi;y/#eta;p_{T}",
                 HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      histos.add("REP_LAL_leg2_weighted",
                 "Weighted repl LAL leg2;#phi;y/#eta;p_{T}",
                 HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      histos.add("REP_ALL_leg2_weighted",
                 "Weighted repl ALL leg2;#phi;y/#eta;p_{T}",
                 HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      histos.add("REP_ALAL_leg2_weighted",
                 "Weighted repl ALAL leg2;#phi;y/#eta;p_{T}",
                 HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
    }
    if (fillHistConfig.fillFixedLegQAHistos) {
      // Fixed-leg QA for replacement-leg bias check.
      // For repLeg1: leg1 is replaced, fixed leg is original leg2.
      // For repLeg2: leg2 is replaced, fixed leg is original leg1.

      // Target fixed-leg maps: all requested SE pairs
      histos.add("TGT_FIX_LL_forRepLeg1", "Target fixed LL for rep leg1;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("TGT_FIX_LAL_forRepLeg1", "Target fixed LAL for rep leg1;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("TGT_FIX_ALL_forRepLeg1", "Target fixed ALL for rep leg1;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("TGT_FIX_ALAL_forRepLeg1", "Target fixed ALAL for rep leg1;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      histos.add("TGT_FIX_LL_forRepLeg2", "Target fixed LL for rep leg2;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("TGT_FIX_LAL_forRepLeg2", "Target fixed LAL for rep leg2;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("TGT_FIX_ALL_forRepLeg2", "Target fixed ALL for rep leg2;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("TGT_FIX_ALAL_forRepLeg2", "Target fixed ALAL for rep leg2;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      // Successful fixed-leg maps: only pairs where replacement was found
      histos.add("SUC_FIX_LL_forRepLeg1", "Successful fixed LL for rep leg1;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("SUC_FIX_LAL_forRepLeg1", "Successful fixed LAL for rep leg1;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("SUC_FIX_ALL_forRepLeg1", "Successful fixed ALL for rep leg1;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("SUC_FIX_ALAL_forRepLeg1", "Successful fixed ALAL for rep leg1;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      histos.add("SUC_FIX_LL_forRepLeg2", "Successful fixed LL for rep leg2;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("SUC_FIX_LAL_forRepLeg2", "Successful fixed LAL for rep leg2;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("SUC_FIX_ALL_forRepLeg2", "Successful fixed ALL for rep leg2;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("SUC_FIX_ALAL_forRepLeg2", "Successful fixed ALAL for rep leg2;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
    }

    histos.add("hEtaPhiLambdaRaw", "Lambda raw;#phi;#eta", kTH2D,
               {{360, 0.0, 2.0 * TMath::Pi()}, {32, -0.8, 0.8}});
    histos.add("hEtaPhiAntiLambdaRaw", "AntiLambda raw;#phi;#eta", kTH2D,
               {{360, 0.0, 2.0 * TMath::Pi()}, {32, -0.8, 0.8}});

    histos.add("hNUAWeightLambda", "Lambda NUA weight", kTH1D, {{200, 0.0, 5.0}});
    histos.add("hNUAWeightAntiLambda", "AntiLambda NUA weight", kTH1D, {{200, 0.0, 5.0}});

    if (fillHistConfig.fillReplacementQAHistos) {
      // --- target/replacement single-leg occupancy maps for replacement correction
      histos.add("TGT_LL_leg1", "Target LL leg1", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("TGT_LAL_leg1", "Target LAL leg1", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("TGT_ALL_leg1", "Target ALL leg1", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("TGT_ALAL_leg1", "Target ALAL leg1", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      histos.add("REP_LL_leg1", "Repl LL leg1", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("REP_LAL_leg1", "Repl LAL leg1", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("REP_ALL_leg1", "Repl ALL leg1", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("REP_ALAL_leg1", "Repl ALAL leg1", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      histos.add("TGT_LL_leg2", "Target LL leg2", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("TGT_LAL_leg2", "Target LAL leg2", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("TGT_ALL_leg2", "Target ALL leg2", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("TGT_ALAL_leg2", "Target ALAL leg2", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      histos.add("REP_LL_leg2", "Repl LL leg2", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("REP_LAL_leg2", "Repl LAL leg2", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("REP_ALL_leg2", "Repl ALL leg2", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("REP_ALAL_leg2", "Repl ALAL leg2", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
    }
    if (fillHistConfig.fillWeightQAHistos) {
      // Final-weighted QA: filled with the exact same mixing correction weight
      // used for the mixed-event sparse, excluding NUA.
      // Correction categories are LL, UL=(LAL+ALL), ALAL.
      histos.add("REP_LL_leg1_finalWeighted", "Final weighted REP LL leg1;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("REP_UL_leg1_finalWeighted", "Final weighted REP UL leg1;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("REP_ALAL_leg1_finalWeighted", "Final weighted REP ALAL leg1;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      histos.add("REP_LL_leg2_finalWeighted", "Final weighted REP LL leg2;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("REP_UL_leg2_finalWeighted", "Final weighted REP UL leg2;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("REP_ALAL_leg2_finalWeighted", "Final weighted REP ALAL leg2;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      histos.add("SUC_FIX_LL_forRepLeg1_finalWeighted", "Final weighted fixed LL for rep leg1;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("SUC_FIX_UL_forRepLeg1_finalWeighted", "Final weighted fixed UL for rep leg1;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("SUC_FIX_ALAL_forRepLeg1_finalWeighted", "Final weighted fixed ALAL for rep leg1;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);

      histos.add("SUC_FIX_LL_forRepLeg2_finalWeighted", "Final weighted fixed LL for rep leg2;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("SUC_FIX_UL_forRepLeg2_finalWeighted", "Final weighted fixed UL for rep leg2;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
      histos.add("SUC_FIX_ALAL_forRepLeg2_finalWeighted", "Final weighted fixed ALAL for rep leg2;#phi;y/#eta;p_{T}", HistType::kTH3D, {ax_dphi_h, ax_deta, ax_ptpair}, true);
    }
    histos.add("hSparseLambdaLambda", "hSparseLambdaLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR}, true);
    histos.add("hSparseLambdaAntiLambda", "hSparseLambdaAntiLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR}, true);
    histos.add("hSparseAntiLambdaLambda", "hSparseAntiLambdLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR}, true);
    histos.add("hSparseAntiLambdaAntiLambda", "hSparseAntiLambdaAntiLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR}, true);

    histos.add("hSparseLambdaLambdaMixed", "hSparseLambdaLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR}, true);
    histos.add("hSparseLambdaAntiLambdaMixed", "hSparseLambdaAntiLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR}, true);
    histos.add("hSparseAntiLambdaLambdaMixed", "hSparseAntiLambdaLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR}, true);
    histos.add("hSparseAntiLambdaAntiLambdaMixed", "hSparseAntiLambdaAntiLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR}, true);

    // Systematic THnSparse for analysis
    histos.add("hSparseLambdaLambdaSys", "hSparseLambdaLambdaSys", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR, thnAxisSys}, true);
    histos.add("hSparseLambdaAntiLambdaSys", "hSparseLambdaAntiLambdaSys", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR, thnAxisSys}, true);
    histos.add("hSparseAntiLambdaLambdaSys", "hSparseAntiLambdLambdaSys", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR, thnAxisSys}, true);
    histos.add("hSparseAntiLambdaAntiLambdaSys", "hSparseAntiLambdaAntiLambdaSys", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR, thnAxisSys}, true);

    histos.add("hSparseLambdaLambdaMixedSys", "hSparseLambdaLambdaMixedSys", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR, thnAxisSys}, true);
    histos.add("hSparseLambdaAntiLambdaMixedSys", "hSparseLambdaAntiLambdaMixedSys", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR, thnAxisSys}, true);
    histos.add("hSparseAntiLambdaLambdaMixedSys", "hSparseAntiLambdaLambdaMixedSys", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR, thnAxisSys}, true);
    histos.add("hSparseAntiLambdaAntiLambdaMixedSys", "hSparseAntiLambdaAntiLambdaMixedSys", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR, thnAxisSys}, true);

    if (fillHistConfig.fillkStarSparses) {

      histos.add("hSparseLambdaLambda_kStar", "hSparseLambdaLambda_kStar", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR, configThnAxisKStar}, true);
      histos.add("hSparseLambdaAntiLambda_kStar", "hSparseLambdaAntiLambda_kStar", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR, configThnAxisKStar}, true);
      histos.add("hSparseAntiLambdaLambda_kStar", "hSparseAntiLambdaLambda_kStar", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR, configThnAxisKStar}, true);
      histos.add("hSparseAntiLambdaAntiLambda_kStar", "hSparseAntiLambdaAntiLambda_kStar", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR, configThnAxisKStar}, true);

      histos.add("hSparseLambdaLambdaMixed_kStar", "hSparseLambdaLambdaMixed_kStar", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR, configThnAxisKStar}, true);
      histos.add("hSparseLambdaAntiLambdaMixed_kStar", "hSparseLambdaAntiLambdaMixed_kStar", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR, configThnAxisKStar}, true);
      histos.add("hSparseAntiLambdaLambdaMixed_kStar", "hSparseAntiLambdaLambdaMixed_kStar", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR, configThnAxisKStar}, true);
      histos.add("hSparseAntiLambdaAntiLambdaMixed_kStar", "hSparseAntiLambdaAntiLambdaMixed_kStar", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisR, configThnAxisKStar}, true);
    }

    if (fillHistConfig.fillAnalysisSparses) {
      histos.add("hSparseLambdaLambdaAnalysis", "hSparseLambdaLambdaAnalysis", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisDeltaR, configThnAxisDeltaRap, configThnAxisDeltaPhi}, true);
      histos.add("hSparseLambdaAntiLambdaAnalysis", "hSparseLambdaAntiLambdaAnalysis", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisDeltaR, configThnAxisDeltaRap, configThnAxisDeltaPhi}, true);
      histos.add("hSparseAntiLambdaLambdaAnalysis", "hSparseAntiLambdLambdaAnalysis", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisDeltaR, configThnAxisDeltaRap, configThnAxisDeltaPhi}, true);
      histos.add("hSparseAntiLambdaAntiLambdaAnalysis", "hSparseAntiLambdaAntiLambdaAnalysis", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisDeltaR, configThnAxisDeltaRap, configThnAxisDeltaPhi}, true);

      histos.add("hSparseLambdaLambdaMixedAnalysis", "hSparseLambdaLambdaMixedAnalysis", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisDeltaR, configThnAxisDeltaRap, configThnAxisDeltaPhi}, true);
      histos.add("hSparseLambdaAntiLambdaMixedAnalysis", "hSparseLambdaAntiLambdaMixedAnalysis", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisDeltaR, configThnAxisDeltaRap, configThnAxisDeltaPhi}, true);
      histos.add("hSparseAntiLambdaLambdaMixedAnalysis", "hSparseAntiLambdaLambdaMixedAnalysis", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisDeltaR, configThnAxisDeltaRap, configThnAxisDeltaPhi}, true);
      histos.add("hSparseAntiLambdaAntiLambdaMixedAnalysis", "hSparseAntiLambdaAntiLambdaMixedAnalysis", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisDeltaR, configThnAxisDeltaRap, configThnAxisDeltaPhi}, true);
    }

    if (useAdditionalHisto || fillHistConfig.fillAdditionalSparses) {
      histos.add("hSparseRapLambdaLambda", "hSparseRapLambdaLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisRapidity}, true);
      histos.add("hSparseRapLambdaAntiLambda", "hSparseRapLambdaAntiLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisRapidity}, true);
      histos.add("hSparseRapAntiLambdaLambda", "hSparseRapAntiLambdLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisRapidity}, true);
      histos.add("hSparseRapAntiLambdaAntiLambda", "hSparseRapAntiLambdaAntiLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisRapidity}, true);

      histos.add("hSparseRapLambdaLambdaMixed", "hSparseRapLambdaLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisRapidity}, true);
      histos.add("hSparseRapLambdaAntiLambdaMixed", "hSparseRapLambdaAntiLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisRapidity}, true);
      histos.add("hSparseRapAntiLambdaLambdaMixed", "hSparseRapAntiLambdaLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisRapidity}, true);
      histos.add("hSparseRapAntiLambdaAntiLambdaMixed", "hSparseRapAntiLambdaAntiLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisRapidity}, true);

      histos.add("hSparsePhiLambdaLambda", "hSparsePhiLambdaLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, ax_dphi_h}, true);
      histos.add("hSparsePhiLambdaAntiLambda", "hSparsePhiLambdaAntiLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, ax_dphi_h}, true);
      histos.add("hSparsePhiAntiLambdaLambda", "hSparsePhiAntiLambdLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, ax_dphi_h}, true);
      histos.add("hSparsePhiAntiLambdaAntiLambda", "hSparsePhiAntiLambdaAntiLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, ax_dphi_h}, true);

      histos.add("hSparsePhiLambdaLambdaMixed", "hSparsePhiLambdaLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, ax_dphi_h}, true);
      histos.add("hSparsePhiLambdaAntiLambdaMixed", "hSparsePhiLambdaAntiLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, ax_dphi_h}, true);
      histos.add("hSparsePhiAntiLambdaLambdaMixed", "hSparsePhiAntiLambdaLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, ax_dphi_h}, true);
      histos.add("hSparsePhiAntiLambdaAntiLambdaMixed", "hSparsePhiAntiLambdaAntiLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, ax_dphi_h}, true);

      histos.add("hSparsePairMassLambdaLambda", "hSparsePairMassLambdaLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisPairMass}, true);
      histos.add("hSparsePairMassLambdaAntiLambda", "hSparsePairMassLambdaAntiLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisPairMass}, true);
      histos.add("hSparsePairMassAntiLambdaLambda", "hSparsePairMassAntiLambdLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisPairMass}, true);
      histos.add("hSparsePairMassAntiLambdaAntiLambda", "hSparsePairMassAntiLambdaAntiLambda", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisPairMass}, true);

      histos.add("hSparsePairMassLambdaLambdaMixed", "hSparsePairMassLambdaLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisPairMass}, true);
      histos.add("hSparsePairMassLambdaAntiLambdaMixed", "hSparsePairMassLambdaAntiLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisPairMass}, true);
      histos.add("hSparsePairMassAntiLambdaLambdaMixed", "hSparsePairMassAntiLambdaLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisPairMass}, true);
      histos.add("hSparsePairMassAntiLambdaAntiLambdaMixed", "hSparsePairMassAntiLambdaAntiLambdaMixed", HistType::kTHnSparseF, {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, configThnAxisPairMass}, true);
    }

    // Lambda pairs inside the same V0 jet (only booked when processDataJets is enabled)
    if (doprocessDataJets) {
      histos.add("hJetPtR", "Selected jets;#it{p}_{T,jet} (GeV/#it{c});jet #it{R}", kTH2F, {{200, 0.0, 200.0}, {jetConfiguration.configThnAxisJetR}});
      histos.add("hJetEtaPhi", "Selected jets;#eta_{jet};#varphi_{jet}", kTH2F, {{40, -1.0, 1.0}, {72, 0.0, o2::constants::math::TwoPI}});
      histos.add("hNLambdaInJet", "Selected #Lambda/#bar{#Lambda} per selected jet;#it{N}_{#Lambda} in jet;#it{p}_{T,jet} (GeV/#it{c})", kTH2F, {{10, -0.5, 9.5}, {jetConfiguration.configThnAxisJetPt}});
      histos.add("hLambdaJetDeltaRZ", "#Lambda in selected jets;#Delta#it{R}(#Lambda, jet axis);#it{z} = #it{p}_{T,#Lambda}/#it{p}_{T,jet};jet #it{R}", kTH3F, {{100, 0.0, 1.0}, {50, 0.0, 1.0}, {jetConfiguration.configThnAxisJetR}});
      histos.add("hNMEperSEJet", "ME replacements per in-jet SE pair;#it{N}_{replacements};counts", kTH1D, {{51, -0.5, 50.5}});

      // axes: m(1), m(2), cos(Delta theta), DeltaR(Lambda, Lambda), pT(jet), R(jet)
      const std::vector<AxisSpec> axesJetSparse = {configThnAxisInvMass, configThnAxisInvMass, configThnAxisPol, jetConfiguration.configThnAxisJetPairDeltaR, jetConfiguration.configThnAxisJetPt, jetConfiguration.configThnAxisJetR};
      histos.add("hSparseLambdaLambdaJet", "hSparseLambdaLambdaJet", HistType::kTHnSparseF, axesJetSparse, true);
      histos.add("hSparseLambdaAntiLambdaJet", "hSparseLambdaAntiLambdaJet", HistType::kTHnSparseF, axesJetSparse, true);
      histos.add("hSparseAntiLambdaAntiLambdaJet", "hSparseAntiLambdaAntiLambdaJet", HistType::kTHnSparseF, axesJetSparse, true);
      histos.add("hSparseLambdaLambdaJetMixed", "hSparseLambdaLambdaJetMixed", HistType::kTHnSparseF, axesJetSparse, true);
      histos.add("hSparseLambdaAntiLambdaJetMixed", "hSparseLambdaAntiLambdaJetMixed", HistType::kTHnSparseF, axesJetSparse, true);
      histos.add("hSparseAntiLambdaAntiLambdaJetMixed", "hSparseAntiLambdaAntiLambdaJetMixed", HistType::kTHnSparseF, axesJetSparse, true);
    }
    ccdb->setURL(cfgCcdbParam.cfgURL);
    ccdbApi.init("http://alice-ccdb.cern.ch");
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    ccdb->setCreatedNotAfter(cfgCcdbParam.nolaterthan.value);
    LOGF(info, "Getting alignment offsets from the CCDB (check carefully)...");
    if (useweight) {
      const auto& repPaths = cfgCcdbParam.ConfWeightPaths.value;
      if (repPaths.size() < 6) {
        LOGF(fatal, "ConfWeightPaths must contain 6 paths: REP_LL_leg1, REP_UL_leg1, REP_ALAL_leg1, REP_LL_leg2, REP_UL_leg2, REP_ALAL_leg2. Found %zu", repPaths.size());
      }
      for (size_t i = 0; i < repPaths.size(); ++i) {
        LOGF(info, "ConfWeightPaths[%zu] = '%s'", i, repPaths[i].c_str());
      }

      auto loadRep = [&](int idx, const char* name) -> TH3D* {
        if (idx < 0 || idx >= static_cast<int>(repPaths.size()) || repPaths[idx].empty()) {
          LOGF(fatal, "Missing replaced-leg path index %d for %s", idx, name);
          return nullptr;
        }
        auto* h = ccdb->getForTimeStamp<TH3D>(repPaths[idx], cfgCcdbParam.nolaterthan.value);
        if (!h) {
          LOGF(fatal, "Could not load replaced-leg weight %s from path %s", name, repPaths[idx].c_str());
        }
        return h;
      };

      hweight1 = loadRep(0, "REP_LL_leg1");
      hweight2 = loadRep(1, "REP_UL_leg1");
      hweight4 = loadRep(2, "REP_ALAL_leg1");
      hweight12 = loadRep(3, "REP_LL_leg2");
      hweight22 = loadRep(4, "REP_UL_leg2");
      hweight42 = loadRep(5, "REP_ALAL_leg2");

      // Keep the old ALL pointers as aliases to the UL maps to avoid accidental null access.
      hweight3 = hweight2;
      hweight32 = hweight22;

      if (cfgCcdbParam.useFixedWeight) {
        const auto& fixPaths = cfgCcdbParam.ConfFixedWeightPaths.value;
        if (fixPaths.size() < 6) {
          LOGF(fatal, "ConfFixedWeightPaths must contain 6 paths: FIX_LL_forRepLeg1, FIX_UL_forRepLeg1, FIX_ALAL_forRepLeg1, FIX_LL_forRepLeg2, FIX_UL_forRepLeg2, FIX_ALAL_forRepLeg2. Found %zu", fixPaths.size());
        }
        for (size_t i = 0; i < fixPaths.size(); ++i) {
          LOGF(info, "ConfFixedWeightPaths[%zu] = '%s'", i, fixPaths[i].c_str());
        }

        auto loadFixed = [&](int idx, const char* name) -> TH3D* {
          if (idx < 0 || idx >= static_cast<int>(fixPaths.size()) || fixPaths[idx].empty()) {
            LOGF(fatal, "Missing fixed-leg path index %d for %s", idx, name);
            return nullptr;
          }
          auto* h = ccdb->getForTimeStamp<TH3D>(fixPaths[idx], cfgCcdbParam.nolaterthan.value);
          if (!h) {
            LOGF(fatal, "Could not load fixed-leg weight %s from path %s", name, fixPaths[idx].c_str());
          }
          return h;
        };

        gFixedLLRep1 = loadFixed(0, "FIX_LL_forRepLeg1");
        gFixedULRep1 = loadFixed(1, "FIX_UL_forRepLeg1");
        gFixedALALRep1 = loadFixed(2, "FIX_ALAL_forRepLeg1");
        gFixedLLRep2 = loadFixed(3, "FIX_LL_forRepLeg2");
        gFixedULRep2 = loadFixed(4, "FIX_UL_forRepLeg2");
        gFixedALALRep2 = loadFixed(5, "FIX_ALAL_forRepLeg2");

        LOGF(info, "Fixed-leg weights enabled. Loaded paths: %zu", fixPaths.size());
      }
    }
    if (useNUA) {
      hNUALambda = ccdb->getForTimeStamp<TH2D>(ConfNUAPathLambda.value, cfgCcdbParam.nolaterthan.value);
      hNUAAntiLambda = ccdb->getForTimeStamp<TH2D>(ConfNUAPathAntiLambda.value, cfgCcdbParam.nolaterthan.value);

      if (!hNUALambda) {
        LOGF(fatal, "NUA enabled but Lambda NUA histogram not found at path: %s", ConfNUAPathLambda.value.data());
      }
      if (!hNUAAntiLambda) {
        LOGF(fatal, "NUA enabled but AntiLambda NUA histogram not found at path: %s", ConfNUAPathAntiLambda.value.data());
      }
    }
  }

  template <typename T>
  bool selectionV0(T const& candidate)
  {
    auto particle = ROOT::Math::PtEtaPhiMVector(candidate.lambdaPt(), candidate.lambdaEta(), candidate.lambdaPhi(), candidate.lambdaMass());
    if (std::abs(particle.Rapidity()) > rapidity || std::abs(particle.Eta()) > v0eta) {
      return false;
    }
    if (candidate.lambdaMass() < MassMin || candidate.lambdaMass() > MassMax) {
      return false;
    }
    if (candidate.v0Cospa() < v0Configurations.cosPA) {
      return false;
    }
    if (fillHistConfig.checkDoubleStatus && candidate.doubleStatus()) {
      return false;
    }
    if (candidate.v0Radius() > v0Configurations.radiusMax) {
      return false;
    }
    if (candidate.v0Radius() < v0Configurations.radiusMin) {
      return false;
    }
    if (candidate.dcaBetweenDaughter() > v0Configurations.dcaDaughters) {
      return false;
    }

    if (candidate.dcaV0ToPV() > v0Configurations.dcaV0ToPV) {
      return false;
    }

    if (candidate.v0Status() == 0 && (std::abs(candidate.dcaPositive()) < v0Configurations.dcaProton || std::abs(candidate.dcaNegative()) < v0Configurations.dcaPion)) {
      return false;
    }
    if (candidate.v0Status() == 1 && (std::abs(candidate.dcaPositive()) < v0Configurations.dcaPion || std::abs(candidate.dcaNegative()) < v0Configurations.dcaProton)) {
      return false;
    }
    if (candidate.lambdaPt() < ptMin) {
      return false;
    }
    if (candidate.lambdaPt() > ptMax) {
      return false;
    }
    if (v0Configurations.useK0sRejection) {
      const double mK0s = getK0sCompetingMass(candidate);
      if (std::abs(mK0s - o2::constants::physics::MassK0Short) < v0Configurations.confK0sMassWindow) {
        return false;
      }
    }

    return true;
  }

  template <typename T1, typename T2>
  bool selectionV0Sys(T1 const& candidate, T2 const& SysCuts)
  {
    auto particle = ROOT::Math::PtEtaPhiMVector(candidate.lambdaPt(), candidate.lambdaEta(), candidate.lambdaPhi(), candidate.lambdaMass());
    if (std::abs(particle.Rapidity()) > rapidity || std::abs(particle.Eta()) > v0eta) {
      return false;
    }
    if (candidate.lambdaMass() < MassMin || candidate.lambdaMass() > MassMax) {
      return false;
    }
    if (candidate.v0Cospa() < SysCuts.mincosPA) {
      return false;
    }
    if (fillHistConfig.checkDoubleStatus && candidate.doubleStatus()) {
      return false;
    }
    if (candidate.v0Radius() > SysCuts.maxRadius) {
      return false;
    }
    if (candidate.v0Radius() < SysCuts.minRadius) {
      return false;
    }
    if (candidate.dcaBetweenDaughter() > SysCuts.maxDcaDaughters) {
      return false;
    }

    if (candidate.dcaV0ToPV() > SysCuts.maxdcaV0ToPV) {
      return false;
    }

    if (candidate.v0Status() == 0 && (std::abs(candidate.dcaPositive()) < SysCuts.mindcaProton || std::abs(candidate.dcaNegative()) < SysCuts.mindcaPion)) {
      return false;
    }
    if (candidate.v0Status() == 1 && (std::abs(candidate.dcaPositive()) < SysCuts.mindcaPion || std::abs(candidate.dcaNegative()) < SysCuts.mindcaProton)) {
      return false;
    }
    if (candidate.lambdaPt() < ptMin) {
      return false;
    }
    if (candidate.lambdaPt() > ptMax) {
      return false;
    }
    return true;
  }

  template <typename T1, typename T2>
  bool checkKinematics(T1 const& c1, T2 const& c2)
  {
    if (c1.v0Status() != c2.v0Status()) {
      return false;
    }

    if (std::abs(c1.lambdaPt() - c2.lambdaPt()) > ptMix) {
      return false;
    }

    if (!userapidity) {
      if (std::abs(c1.lambdaEta() - c2.lambdaEta()) > etaMix) {
        return false;
      }
    } else {
      const auto l1 = ROOT::Math::PtEtaPhiMVector(c1.lambdaPt(), c1.lambdaEta(), c1.lambdaPhi(), c1.lambdaMass());
      const auto l2 = ROOT::Math::PtEtaPhiMVector(c2.lambdaPt(), c2.lambdaEta(), c2.lambdaPhi(), c2.lambdaMass());
      if (std::abs(l1.Rapidity() - l2.Rapidity()) > etaMix) { // etaMix used as Δy
        return false;
      }
    }

    const float dphi = deltaPhiMinusPiToPi(static_cast<float>(c1.lambdaPhi()), static_cast<float>(c2.lambdaPhi()));
    if (std::abs(dphi) > phiMix) {
      return false;
    }

    if (std::abs(c1.lambdaMass() - c2.lambdaMass()) > massMix) {
      return false;
    }

    return true;
  }
  double getNUAWeight(int v0Status, double phi, double eta)
  {
    if (!useNUA) {
      return 1.0;
    }

    TH2D* h = (v0Status == 0) ? hNUALambda : hNUAAntiLambda;
    if (!h) {
      return 1.0;
    }

    const double phiWrap = RecoDecay::constrainAngle(phi, 0.0F, harmonic); // [0,2pi)
    const int bin = h->FindBin(phiWrap, eta);                              // assumes axes are (phi, eta)
    const double w = h->GetBinContent(bin);

    if (!std::isfinite(w) || w <= 0.0) {
      return 1.0;
    }
    return w;
  }

  int getWeightCategory(int tag1, int tag2) const
  {
    // Correction categories:
    // 0 = LL, 1 = UL = LAL + ALL, 2 = ALAL
    if (tag1 == 0 && tag2 == 0) {
      return 0;
    }
    if (tag1 == 1 && tag2 == 1) {
      return 2;
    }
    return 1;
  }

  template <typename LV>
  void fillFinalWeightedMixingQA(int tag1, int tag2,
                                 int mapLeg,
                                 int replacedPos,
                                 LV const& particle1,
                                 LV const& particle2,
                                 double weight)
  {
    // This QA is filled with the exact same mixing-correction weight used
    // for the mixed-event sparse, before the NUA factor is applied.
    // mapLeg      = physical replacement branch used for the CCDB map (1 or 2)
    // replacedPos = position of the replaced candidate after possible L#bar{L} reordering (1 or 2)
    if (!fillHistConfig.fillWeightQAHistos) {
      return;
    }
    if (!std::isfinite(weight) || weight <= 0.0) {
      return;
    }
    if (mapLeg != 1 && mapLeg != 2) {
      return;
    }

    auto getEtaOrY = [&](LV const& p) {
      return userapidity ? p.Rapidity() : p.Eta();
    };

    const LV& rep = (replacedPos == 2) ? particle2 : particle1;
    const LV& fix = (replacedPos == 2) ? particle1 : particle2;

    const double ptRep = rep.Pt();
    const double phiRep = RecoDecay::constrainAngle(rep.Phi(), 0.0F, harmonic);
    const double etaRep = getEtaOrY(rep);

    const double ptFix = fix.Pt();
    const double phiFix = RecoDecay::constrainAngle(fix.Phi(), 0.0F, harmonic);
    const double etaFix = getEtaOrY(fix);

    // Exact four pair tags are filled for the legacy REP_*_weighted maps.
    // These are useful because UL can be formed later as LAL+ALL.
    if (mapLeg == 1) {
      if (tag1 == 0 && tag2 == 0) {
        histos.fill(HIST("REP_LL_leg1_weighted"), phiRep, etaRep, ptRep, weight);
      } else if (tag1 == 0 && tag2 == 1) {
        histos.fill(HIST("REP_LAL_leg1_weighted"), phiRep, etaRep, ptRep, weight);
      } else if (tag1 == 1 && tag2 == 0) {
        histos.fill(HIST("REP_ALL_leg1_weighted"), phiRep, etaRep, ptRep, weight);
      } else if (tag1 == 1 && tag2 == 1) {
        histos.fill(HIST("REP_ALAL_leg1_weighted"), phiRep, etaRep, ptRep, weight);
      }
    } else { // mapLeg == 2
      if (tag1 == 0 && tag2 == 0) {
        histos.fill(HIST("REP_LL_leg2_weighted"), phiRep, etaRep, ptRep, weight);
      } else if (tag1 == 0 && tag2 == 1) {
        histos.fill(HIST("REP_LAL_leg2_weighted"), phiRep, etaRep, ptRep, weight);
      } else if (tag1 == 1 && tag2 == 0) {
        histos.fill(HIST("REP_ALL_leg2_weighted"), phiRep, etaRep, ptRep, weight);
      } else if (tag1 == 1 && tag2 == 1) {
        histos.fill(HIST("REP_ALAL_leg2_weighted"), phiRep, etaRep, ptRep, weight);
      }
    }

    // Combined categories are filled for the final-weighted QA maps.
    const int wcat = getWeightCategory(tag1, tag2); // 0=LL, 1=UL, 2=ALAL

    if (mapLeg == 1) {
      if (wcat == 0) {
        histos.fill(HIST("REP_LL_leg1_finalWeighted"), phiRep, etaRep, ptRep, weight);
        histos.fill(HIST("SUC_FIX_LL_forRepLeg1_finalWeighted"), phiFix, etaFix, ptFix, weight);
      } else if (wcat == 1) {
        histos.fill(HIST("REP_UL_leg1_finalWeighted"), phiRep, etaRep, ptRep, weight);
        histos.fill(HIST("SUC_FIX_UL_forRepLeg1_finalWeighted"), phiFix, etaFix, ptFix, weight);
      } else if (wcat == 2) {
        histos.fill(HIST("REP_ALAL_leg1_finalWeighted"), phiRep, etaRep, ptRep, weight);
        histos.fill(HIST("SUC_FIX_ALAL_forRepLeg1_finalWeighted"), phiFix, etaFix, ptFix, weight);
      }
    } else { // mapLeg == 2
      if (wcat == 0) {
        histos.fill(HIST("REP_LL_leg2_finalWeighted"), phiRep, etaRep, ptRep, weight);
        histos.fill(HIST("SUC_FIX_LL_forRepLeg2_finalWeighted"), phiFix, etaFix, ptFix, weight);
      } else if (wcat == 1) {
        histos.fill(HIST("REP_UL_leg2_finalWeighted"), phiRep, etaRep, ptRep, weight);
        histos.fill(HIST("SUC_FIX_UL_forRepLeg2_finalWeighted"), phiFix, etaFix, ptFix, weight);
      } else if (wcat == 2) {
        histos.fill(HIST("REP_ALAL_leg2_finalWeighted"), phiRep, etaRep, ptRep, weight);
        histos.fill(HIST("SUC_FIX_ALAL_forRepLeg2_finalWeighted"), phiFix, etaFix, ptFix, weight);
      }
    }
  }

  void fillHistograms(int tag1, int tag2,
                      const ROOT::Math::PtEtaPhiMVector& particle1, const ROOT::Math::PtEtaPhiMVector& particle2,
                      const ROOT::Math::PtEtaPhiMVector& daughpart1, const ROOT::Math::PtEtaPhiMVector& daughpart2,
                      int datatype, float mixpairweight, int replacedLeg = 1, int weightMapLeg = -1)
  {
    auto lambda1Mass = 0.0;
    auto lambda2Mass = 0.0;
    if (!usePDGM) {
      lambda1Mass = particle1.M();
      lambda2Mass = particle2.M();
    } else {
      lambda1Mass = o2::constants::physics::MassLambda;
      lambda2Mass = o2::constants::physics::MassLambda;
    }

    const auto pion1 = getPionKinematics(
      particle1.Pt(), particle1.Eta(), particle1.Phi(),
      daughpart1.Pt(), daughpart1.Eta(), daughpart1.Phi());

    const auto pion2 = getPionKinematics(
      particle2.Pt(), particle2.Eta(), particle2.Phi(),
      daughpart2.Pt(), daughpart2.Eta(), daughpart2.Phi());

    const auto pion1Vec = ROOT::Math::PtEtaPhiMVector(
      pion1.pt, pion1.eta, pion1.phi, o2::constants::physics::MassPionCharged);
    const auto pion2Vec = ROOT::Math::PtEtaPhiMVector(
      pion2.pt, pion2.eta, pion2.phi, o2::constants::physics::MassPionCharged);

    const double kStar_pp = getKStar(daughpart1, daughpart2);
    const double kStar_pipi = getKStar(pion1Vec, pion2Vec);
    const double kStar_ppi = getKStar(daughpart1, pion2Vec);
    const double kStar_pip = getKStar(pion1Vec, daughpart2);

    auto particle1Dummy = ROOT::Math::PtEtaPhiMVector(particle1.Pt(), particle1.Eta(), particle1.Phi(), lambda1Mass);
    auto particle2Dummy = ROOT::Math::PtEtaPhiMVector(particle2.Pt(), particle2.Eta(), particle2.Phi(), lambda2Mass);
    auto pairDummy = particle1Dummy + particle2Dummy;
    ROOT::Math::Boost boostPairToCM{pairDummy.BoostToCM()};

    // Step1: Boost both Lambdas to pair rest frame
    auto lambda1CM = boostPairToCM(particle1Dummy);
    auto lambda2CM = boostPairToCM(particle2Dummy);

    // Step2: Boost each Lambda to its own rest frame
    ROOT::Math::Boost boostLambda1ToCM{lambda1CM.BoostToCM()};
    ROOT::Math::Boost boostLambda2ToCM{lambda2CM.BoostToCM()};

    // Also boost daughter protons to pair CM
    auto proton1pairCM = boostPairToCM(daughpart1);
    auto proton2pairCM = boostPairToCM(daughpart2);

    // Then into each Lambda rest frame
    auto proton1LambdaRF = boostLambda1ToCM(proton1pairCM);
    auto proton2LambdaRF = boostLambda2ToCM(proton2pairCM);

    // STAR-style alternative
    ROOT::Math::Boost boostL1_LabToRF{particle1Dummy.BoostToCM()};
    ROOT::Math::Boost boostL2_LabToRF{particle2Dummy.BoostToCM()};

    auto p1_LRF = boostL1_LabToRF(daughpart1);
    auto p2_LRF = boostL2_LabToRF(daughpart2);

    TVector3 u1 = TVector3(p1_LRF.Px(), p1_LRF.Py(), p1_LRF.Pz()).Unit();
    TVector3 u2 = TVector3(p2_LRF.Px(), p2_LRF.Py(), p2_LRF.Pz()).Unit();

    TVector3 k1(proton1LambdaRF.Px(), proton1LambdaRF.Py(), proton1LambdaRF.Pz());
    k1 = k1.Unit();
    TVector3 k2(proton2LambdaRF.Px(), proton2LambdaRF.Py(), proton2LambdaRF.Pz());
    k2 = k2.Unit();

    double cosDeltaTheta_STAR_naive = u1.Dot(u2);
    if (cosDeltaTheta_STAR_naive > 1.0) {
      cosDeltaTheta_STAR_naive = 111.0;
    }
    if (cosDeltaTheta_STAR_naive < -1.0) {
      cosDeltaTheta_STAR_naive = -111.0;
    }

    double cosDeltaTheta_hel = k1.Dot(k2);
    if (cosDeltaTheta_hel > 1.0) {
      cosDeltaTheta_hel = 111.0;
    }
    if (cosDeltaTheta_hel < -1.0) {
      cosDeltaTheta_hel = -111.0;
    }

    double cosThetaDiff = (cosDef == 0) ? cosDeltaTheta_STAR_naive : cosDeltaTheta_hel;

    double pt1 = particle1.Pt();
    double dphi1 = RecoDecay::constrainAngle(particle1.Phi(), 0.0F, harmonic);
    double deta1 = particle1.Eta();

    double pt2 = particle2.Pt();
    double dphi2 = RecoDecay::constrainAngle(particle2.Phi(), 0.0F, harmonic);
    double deta2 = particle2.Eta();

    double nuaWeight1 = getNUAWeight(tag1, particle1.Phi(), particle1.Eta());
    double nuaWeight2 = getNUAWeight(tag2, particle2.Phi(), particle2.Eta());
    const double pairNUAWeight = nuaWeight1 * nuaWeight2;

    double dphi_pair = RecoDecay::constrainAngle(dphi1 - dphi2, -TMath::Pi(), harmonicDphi);
    double deltaRap = std::abs(particle1.Rapidity() - particle2.Rapidity());
    double deltaR = TMath::Sqrt(deltaRap * deltaRap + dphi_pair * dphi_pair);

    // only for weight lookup; must match fillReplacementControlMap()
    double yOrEta1_forWeight = deta1;
    double yOrEta2_forWeight = deta2;

    if (userapidity) {
      yOrEta1_forWeight = particle1.Rapidity();
      yOrEta2_forWeight = particle2.Rapidity();
    }

    // `replacedLeg` is the position of the replaced candidate in the ordered pair
    // passed to fillHistograms: 1 -> particle1, 2 -> particle2.
    // `weightMapLeg` is the physical replacement branch used to select the CCDB map:
    // 1 -> REP_*_leg1, 2 -> REP_*_leg2.  This distinction is needed for unlike-sign
    // pairs where the pair is reordered to Lambda-AntiLambda before filling.
    const int replacedPos = replacedLeg;
    const int ccdbMapLeg = (weightMapLeg > 0) ? weightMapLeg : replacedLeg;

    double epsWeightReplaced = 1.0;
    double epsWeightFixed = 1.0;

    if (useweight && datatype == 1) {
      const int wcat = getWeightCategory(tag1, tag2);

      auto getRepEps = [&](int mapLeg, double phi, double yOrEta, double pt) -> double {
        TH3D* h = nullptr;
        if (mapLeg == 1) {
          if (wcat == 0) {
            h = hweight1;
          } else if (wcat == 1) {
            h = hweight2;
          } else if (wcat == 2) {
            h = hweight4;
          }
        } else if (mapLeg == 2) {
          if (wcat == 0) {
            h = hweight12;
          } else if (wcat == 1) {
            h = hweight22;
          } else if (wcat == 2) {
            h = hweight42;
          }
        }
        if (!h) {
          return 1.0;
        }
        return h->GetBinContent(h->FindBin(phi, yOrEta, pt));
      };

      auto getFixedEps = [&](int mapLeg, double phi, double yOrEta, double pt) -> double {
        TH3D* h = nullptr;
        if (mapLeg == 1) {
          if (wcat == 0) {
            h = gFixedLLRep1;
          } else if (wcat == 1) {
            h = gFixedULRep1;
          } else if (wcat == 2) {
            h = gFixedALALRep1;
          }
        } else if (mapLeg == 2) {
          if (wcat == 0) {
            h = gFixedLLRep2;
          } else if (wcat == 1) {
            h = gFixedULRep2;
          } else if (wcat == 2) {
            h = gFixedALALRep2;
          }
        }
        if (!h) {
          return 1.0;
        }
        return h->GetBinContent(h->FindBin(phi, yOrEta, pt));
      };

      const double phiRep = (replacedPos == 2) ? dphi2 : dphi1;
      const double yRep = (replacedPos == 2) ? yOrEta2_forWeight : yOrEta1_forWeight;
      const double ptRep = (replacedPos == 2) ? pt2 : pt1;
      epsWeightReplaced = getRepEps(ccdbMapLeg, phiRep, yRep, ptRep);

      if (cfgCcdbParam.useFixedWeight) {
        const int fixedPos = (replacedPos == 2) ? 1 : 2;
        const double phiFix = (fixedPos == 2) ? dphi2 : dphi1;
        const double yFix = (fixedPos == 2) ? yOrEta2_forWeight : yOrEta1_forWeight;
        const double ptFix = (fixedPos == 2) ? pt2 : pt1;
        epsWeightFixed = getFixedEps(ccdbMapLeg, phiFix, yFix, ptFix);
      }
    }

    if (datatype == 0) {
      const double weight = pairNUAWeight;

      // ---- Δη–Δφ for same-charge ΛΛ, first ΔR bin ----
      if (tag1 == tag2) {
        if (particle1.M() > 1.11 && particle1.M() < 1.12 &&
            particle2.M() > 1.11 && particle2.M() < 1.12) {

          if (deltaR >= 0.0 && deltaR < 3.1) {

            histos.fill(HIST("hDEtaDPhiKStar_pp_SE"),
                        daughpart1.Eta() - daughpart2.Eta(),
                        deltaPhiMinusPiToPi(daughpart1.Phi(), daughpart2.Phi()),
                        deltaR,
                        kStar_pp);

            histos.fill(HIST("hDEtaDPhiKStar_pipi_SE"),
                        pion1.eta - pion2.eta,
                        deltaPhiMinusPiToPi(pion1.phi, pion2.phi),
                        deltaR,
                        kStar_pipi);

            histos.fill(HIST("hDEtaDPhiKStar_ppi_SE"),
                        daughpart1.Eta() - pion2.eta,
                        deltaPhiMinusPiToPi(daughpart1.Phi(), pion2.phi),
                        deltaR,
                        kStar_ppi);

            histos.fill(HIST("hDEtaDPhiKStar_pip_SE"),
                        pion1.eta - daughpart2.Eta(),
                        deltaPhiMinusPiToPi(pion1.phi, daughpart2.Phi()),
                        deltaR,
                        kStar_pip);
          }
        }
      }

      if (tag1 == 0 && tag2 == 0) {
        if (fillHistConfig.fillBasicQAHistos) {
          histos.fill(HIST("hPtYSame"), particle1.Pt(), particle1.Rapidity(), nuaWeight1);
        }
        if (fillHistConfig.fillBasicQAHistos) {
          histos.fill(HIST("hPhiEtaSame"), dphi1, particle1.Eta(), nuaWeight1);
        }
        histos.fill(HIST("hSparseLambdaLambda"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, weight);

        if (fillHistConfig.fillkStarSparses) {
          histos.fill(HIST("hSparseLambdaLambda_kStar"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, kStar_pp, weight);
        }

        if (fillHistConfig.fillAnalysisSparses) {
          histos.fill(HIST("hSparseLambdaLambdaAnalysis"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, deltaRap, std::abs(dphi_pair), weight);
        }
        if (useAdditionalHisto || fillHistConfig.fillAdditionalSparses) {
          histos.fill(HIST("hSparseRapLambdaLambda"), particle1.M(), particle2.M(), cosThetaDiff, deltaRap, weight);
          histos.fill(HIST("hSparsePhiLambdaLambda"), particle1.M(), particle2.M(), cosThetaDiff, dphi_pair, weight);
          histos.fill(HIST("hSparsePairMassLambdaLambda"), particle1.M(), particle2.M(), cosThetaDiff, pairDummy.M(), weight);
        }
      } else if (tag1 == 0 && tag2 == 1) {
        histos.fill(HIST("hSparseLambdaAntiLambda"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, weight);
        if (fillHistConfig.fillAnalysisSparses) {
          histos.fill(HIST("hSparseLambdaAntiLambdaAnalysis"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, deltaRap, std::abs(dphi_pair), weight);
        }
        if (useAdditionalHisto || fillHistConfig.fillAdditionalSparses) {
          histos.fill(HIST("hSparseRapLambdaAntiLambda"), particle1.M(), particle2.M(), cosThetaDiff, deltaRap, weight);
          histos.fill(HIST("hSparsePhiLambdaAntiLambda"), particle1.M(), particle2.M(), cosThetaDiff, dphi_pair, weight);
          histos.fill(HIST("hSparsePairMassLambdaAntiLambda"), particle1.M(), particle2.M(), cosThetaDiff, pairDummy.M(), weight);
        }
        if (fillHistConfig.fillkStarSparses) {
          histos.fill(HIST("hSparseLambdaAntiLambda_kStar"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, kStar_pp, weight);
        }

      } else if (tag1 == 1 && tag2 == 0) {
        histos.fill(HIST("hSparseAntiLambdaLambda"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, weight);
        if (fillHistConfig.fillAnalysisSparses) {
          histos.fill(HIST("hSparseAntiLambdaLambdaAnalysis"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, deltaRap, std::abs(dphi_pair), weight);
        }
        if (useAdditionalHisto || fillHistConfig.fillAdditionalSparses) {
          histos.fill(HIST("hSparseRapAntiLambdaLambda"), particle1.M(), particle2.M(), cosThetaDiff, deltaRap, weight);
          histos.fill(HIST("hSparsePhiAntiLambdaLambda"), particle1.M(), particle2.M(), cosThetaDiff, dphi_pair, weight);
          histos.fill(HIST("hSparsePairMassAntiLambdaLambda"), particle1.M(), particle2.M(), cosThetaDiff, pairDummy.M(), weight);
        }
        if (fillHistConfig.fillkStarSparses) {
          histos.fill(HIST("hSparseAntiLambdaLambda_kStar"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, kStar_pp, weight);
        }
      } else if (tag1 == 1 && tag2 == 1) {
        histos.fill(HIST("hSparseAntiLambdaAntiLambda"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, weight);
        if (fillHistConfig.fillAnalysisSparses) {
          histos.fill(HIST("hSparseAntiLambdaAntiLambdaAnalysis"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, deltaRap, std::abs(dphi_pair), weight);
        }
        if (useAdditionalHisto || fillHistConfig.fillAdditionalSparses) {
          histos.fill(HIST("hSparseRapAntiLambdaAntiLambda"), particle1.M(), particle2.M(), cosThetaDiff, deltaRap, weight);
          histos.fill(HIST("hSparsePhiAntiLambdaAntiLambda"), particle1.M(), particle2.M(), cosThetaDiff, dphi_pair, weight);
          histos.fill(HIST("hSparsePairMassAntiLambdaAntiLambda"), particle1.M(), particle2.M(), cosThetaDiff, pairDummy.M(), weight);
        }

        if (fillHistConfig.fillkStarSparses) {
          histos.fill(HIST("hSparseAntiLambdaAntiLambda_kStar"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, kStar_pp, weight);
        }
      }

    } else if (datatype == 1) {
      double weight = mixpairweight;

      if (useweight) {
        const double epsWeightTotal = epsWeightReplaced * epsWeightFixed;

        if (!std::isfinite(epsWeightTotal) || epsWeightTotal <= 0.0) {
          return;
        }
        weight = mixpairweight / epsWeightTotal;
      }

      // This is the pure mixing-correction weight.
      // Do not include NUA here, because TGT/REP/FIX QA maps were filled without NUA.
      const double weightMixingQA = weight;

      if (useweight) {
        fillFinalWeightedMixingQA(tag1, tag2, ccdbMapLeg, replacedPos, particle1, particle2, weightMixingQA);
      }

      weight *= pairNUAWeight;
      if (!std::isfinite(weight) || weight <= 0.0) {
        return;
      }

      if (tag1 == 0 && tag2 == 0) {
        if (replacedLeg == 1 || replacedLeg == 2) {
          if (fillHistConfig.fillBasicQAHistos) {
            histos.fill(HIST("hPtYMix"), particle1.Pt(), particle1.Rapidity(), nuaWeight1 * mixpairweight);
          }
          if (fillHistConfig.fillBasicQAHistos) {
            histos.fill(HIST("hPhiEtaMix"), dphi1, particle1.Eta(), nuaWeight1 * mixpairweight);
          }
        }
        histos.fill(HIST("hSparseLambdaLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, weight);

        if (fillHistConfig.fillkStarSparses) {
          histos.fill(HIST("hSparseLambdaLambdaMixed_kStar"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, kStar_pp, weight);
        }

        if (fillHistConfig.fillAnalysisSparses) {
          histos.fill(HIST("hSparseLambdaLambdaMixedAnalysis"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, deltaRap, std::abs(dphi_pair), weight);
        }
        if (useAdditionalHisto || fillHistConfig.fillAdditionalSparses) {
          histos.fill(HIST("hSparseRapLambdaLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, deltaRap, weight);
          histos.fill(HIST("hSparsePhiLambdaLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, dphi_pair, weight);
          histos.fill(HIST("hSparsePairMassLambdaLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, pairDummy.M(), weight);
        }

      } else if (tag1 == 0 && tag2 == 1) {
        histos.fill(HIST("hSparseLambdaAntiLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, weight);
        if (fillHistConfig.fillAnalysisSparses) {
          histos.fill(HIST("hSparseLambdaAntiLambdaMixedAnalysis"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, deltaRap, std::abs(dphi_pair), weight);
        }
        if (useAdditionalHisto || fillHistConfig.fillAdditionalSparses) {
          histos.fill(HIST("hSparseRapLambdaAntiLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, deltaRap, weight);
          histos.fill(HIST("hSparsePhiLambdaAntiLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, dphi_pair, weight);
          histos.fill(HIST("hSparsePairMassLambdaAntiLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, pairDummy.M(), weight);
        }
        if (fillHistConfig.fillkStarSparses) {
          histos.fill(HIST("hSparseLambdaAntiLambdaMixed_kStar"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, kStar_pp, weight);
        }
      } else if (tag1 == 1 && tag2 == 0) {
        histos.fill(HIST("hSparseAntiLambdaLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, weight);
        if (fillHistConfig.fillAnalysisSparses) {
          histos.fill(HIST("hSparseAntiLambdaLambdaMixedAnalysis"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, deltaRap, std::abs(dphi_pair), weight);
        }
        if (useAdditionalHisto || fillHistConfig.fillAdditionalSparses) {
          histos.fill(HIST("hSparseRapAntiLambdaLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, deltaRap, weight);
          histos.fill(HIST("hSparsePhiAntiLambdaLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, dphi_pair, weight);
          histos.fill(HIST("hSparsePairMassAntiLambdaLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, pairDummy.M(), weight);
        }
        if (fillHistConfig.fillkStarSparses) {
          histos.fill(HIST("hSparseAntiLambdaLambdaMixed_kStar"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, kStar_pp, weight);
        }
      } else if (tag1 == 1 && tag2 == 1) {
        histos.fill(HIST("hSparseAntiLambdaAntiLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, weight);
        if (fillHistConfig.fillAnalysisSparses) {
          histos.fill(HIST("hSparseAntiLambdaAntiLambdaMixedAnalysis"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, deltaRap, std::abs(dphi_pair), weight);
        }
        if (useAdditionalHisto || fillHistConfig.fillAdditionalSparses) {
          histos.fill(HIST("hSparseRapAntiLambdaAntiLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, deltaRap, weight);
          histos.fill(HIST("hSparsePhiAntiLambdaAntiLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, dphi_pair, weight);
          histos.fill(HIST("hSparsePairMassAntiLambdaAntiLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, pairDummy.M(), weight);
        }
        if (fillHistConfig.fillkStarSparses) {
          histos.fill(HIST("hSparseAntiLambdaAntiLambdaMixed_kStar"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, kStar_pp, weight);
        }
      }
    }
  }

  void fillHistogramsSys(int tag1, int tag2,
                         const ROOT::Math::PtEtaPhiMVector& particle1, const ROOT::Math::PtEtaPhiMVector& particle2,
                         const ROOT::Math::PtEtaPhiMVector& daughpart1, const ROOT::Math::PtEtaPhiMVector& daughpart2,
                         int datatype, float mixpairweight, int SysId, int replacedLeg = 1, int weightMapLeg = -1)
  {

    auto lambda1Mass = 0.0;
    auto lambda2Mass = 0.0;
    if (!usePDGM) {
      lambda1Mass = particle1.M();
      lambda2Mass = particle2.M();
    } else {
      lambda1Mass = o2::constants::physics::MassLambda;
      lambda2Mass = o2::constants::physics::MassLambda;
    }

    auto particle1Dummy = ROOT::Math::PtEtaPhiMVector(particle1.Pt(), particle1.Eta(), particle1.Phi(), lambda1Mass);
    auto particle2Dummy = ROOT::Math::PtEtaPhiMVector(particle2.Pt(), particle2.Eta(), particle2.Phi(), lambda2Mass);
    auto pairDummy = particle1Dummy + particle2Dummy;
    ROOT::Math::Boost boostPairToCM{pairDummy.BoostToCM()};

    // Step1: Boost both Lambdas to pair rest frame
    auto lambda1CM = boostPairToCM(particle1Dummy);
    auto lambda2CM = boostPairToCM(particle2Dummy);

    // Step2: Boost each Lambda to its own rest frame
    ROOT::Math::Boost boostLambda1ToCM{lambda1CM.BoostToCM()};
    ROOT::Math::Boost boostLambda2ToCM{lambda2CM.BoostToCM()};

    // Also boost daughter protons to pair CM
    auto proton1pairCM = boostPairToCM(daughpart1);
    auto proton2pairCM = boostPairToCM(daughpart2);

    // Then into each Lambda rest frame
    auto proton1LambdaRF = boostLambda1ToCM(proton1pairCM);
    auto proton2LambdaRF = boostLambda2ToCM(proton2pairCM);

    // STAR-style alternative
    ROOT::Math::Boost boostL1_LabToRF{particle1Dummy.BoostToCM()};
    ROOT::Math::Boost boostL2_LabToRF{particle2Dummy.BoostToCM()};

    auto p1_LRF = boostL1_LabToRF(daughpart1);
    auto p2_LRF = boostL2_LabToRF(daughpart2);

    TVector3 u1 = TVector3(p1_LRF.Px(), p1_LRF.Py(), p1_LRF.Pz()).Unit();
    TVector3 u2 = TVector3(p2_LRF.Px(), p2_LRF.Py(), p2_LRF.Pz()).Unit();

    TVector3 k1(proton1LambdaRF.Px(), proton1LambdaRF.Py(), proton1LambdaRF.Pz());
    k1 = k1.Unit();
    TVector3 k2(proton2LambdaRF.Px(), proton2LambdaRF.Py(), proton2LambdaRF.Pz());
    k2 = k2.Unit();

    double cosDeltaTheta_STAR_naive = u1.Dot(u2);
    if (cosDeltaTheta_STAR_naive > 1.0) {
      cosDeltaTheta_STAR_naive = 111.0;
    }
    if (cosDeltaTheta_STAR_naive < -1.0) {
      cosDeltaTheta_STAR_naive = -111.0;
    }

    double cosDeltaTheta_hel = k1.Dot(k2);
    if (cosDeltaTheta_hel > 1.0) {
      cosDeltaTheta_hel = 111.0;
    }
    if (cosDeltaTheta_hel < -1.0) {
      cosDeltaTheta_hel = -111.0;
    }

    double cosThetaDiff = (cosDef == 0) ? cosDeltaTheta_STAR_naive : cosDeltaTheta_hel;

    double pt1 = particle1.Pt();
    double dphi1 = RecoDecay::constrainAngle(particle1.Phi(), 0.0F, harmonic);
    double deta1 = particle1.Eta();

    double pt2 = particle2.Pt();
    double dphi2 = RecoDecay::constrainAngle(particle2.Phi(), 0.0F, harmonic);
    double deta2 = particle2.Eta();

    double nuaWeight1 = getNUAWeight(tag1, particle1.Phi(), particle1.Eta());
    double nuaWeight2 = getNUAWeight(tag2, particle2.Phi(), particle2.Eta());
    const double pairNUAWeight = nuaWeight1 * nuaWeight2;

    double dphi_pair = RecoDecay::constrainAngle(dphi1 - dphi2, -TMath::Pi(), harmonicDphi);
    double deltaRap = std::abs(particle1.Rapidity() - particle2.Rapidity());
    double deltaR = TMath::Sqrt(deltaRap * deltaRap + dphi_pair * dphi_pair);

    // only for weight lookup; must match fillReplacementControlMap()
    double yOrEta1_forWeight = deta1;
    double yOrEta2_forWeight = deta2;

    if (userapidity) {
      yOrEta1_forWeight = particle1.Rapidity();
      yOrEta2_forWeight = particle2.Rapidity();
    }

    // `replacedLeg` is the position of the replaced candidate in the ordered pair
    // passed to fillHistograms: 1 -> particle1, 2 -> particle2.
    // `weightMapLeg` is the physical replacement branch used to select the CCDB map:
    // 1 -> REP_*_leg1, 2 -> REP_*_leg2.  This distinction is needed for unlike-sign
    // pairs where the pair is reordered to Lambda-AntiLambda before filling.
    const int replacedPos = replacedLeg;
    const int ccdbMapLeg = (weightMapLeg > 0) ? weightMapLeg : replacedLeg;

    double epsWeightReplaced = 1.0;
    double epsWeightFixed = 1.0;

    if (useweight && datatype == 1) {
      const int wcat = getWeightCategory(tag1, tag2);

      auto getRepEps = [&](int mapLeg, double phi, double yOrEta, double pt) -> double {
        TH3D* h = nullptr;
        if (mapLeg == 1) {
          if (wcat == 0) {
            h = hweight1;
          } else if (wcat == 1) {
            h = hweight2;
          } else if (wcat == 2) {
            h = hweight4;
          }
        } else if (mapLeg == 2) {
          if (wcat == 0) {
            h = hweight12;
          } else if (wcat == 1) {
            h = hweight22;
          } else if (wcat == 2) {
            h = hweight42;
          }
        }
        if (!h) {
          return 1.0;
        }
        return h->GetBinContent(h->FindBin(phi, yOrEta, pt));
      };

      auto getFixedEps = [&](int mapLeg, double phi, double yOrEta, double pt) -> double {
        TH3D* h = nullptr;
        if (mapLeg == 1) {
          if (wcat == 0) {
            h = gFixedLLRep1;
          } else if (wcat == 1) {
            h = gFixedULRep1;
          } else if (wcat == 2) {
            h = gFixedALALRep1;
          }
        } else if (mapLeg == 2) {
          if (wcat == 0) {
            h = gFixedLLRep2;
          } else if (wcat == 1) {
            h = gFixedULRep2;
          } else if (wcat == 2) {
            h = gFixedALALRep2;
          }
        }
        if (!h) {
          return 1.0;
        }
        return h->GetBinContent(h->FindBin(phi, yOrEta, pt));
      };

      const double phiRep = (replacedPos == 2) ? dphi2 : dphi1;
      const double yRep = (replacedPos == 2) ? yOrEta2_forWeight : yOrEta1_forWeight;
      const double ptRep = (replacedPos == 2) ? pt2 : pt1;
      epsWeightReplaced = getRepEps(ccdbMapLeg, phiRep, yRep, ptRep);

      if (cfgCcdbParam.useFixedWeight) {
        const int fixedPos = (replacedPos == 2) ? 1 : 2;
        const double phiFix = (fixedPos == 2) ? dphi2 : dphi1;
        const double yFix = (fixedPos == 2) ? yOrEta2_forWeight : yOrEta1_forWeight;
        const double ptFix = (fixedPos == 2) ? pt2 : pt1;
        epsWeightFixed = getFixedEps(ccdbMapLeg, phiFix, yFix, ptFix);
      }
    }

    if (datatype == 0) {
      const double weight = pairNUAWeight;
      if (tag1 == 0 && tag2 == 0) {
        histos.fill(HIST("hSparseLambdaLambdaSys"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, SysId, weight);
      } else if (tag1 == 0 && tag2 == 1) {
        histos.fill(HIST("hSparseLambdaAntiLambdaSys"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, SysId, weight);
      } else if (tag1 == 1 && tag2 == 0) {
        histos.fill(HIST("hSparseAntiLambdaLambdaSys"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, SysId, weight);
      } else if (tag1 == 1 && tag2 == 1) {
        histos.fill(HIST("hSparseAntiLambdaAntiLambdaSys"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, SysId, weight);
      }

    } else if (datatype == 1) {
      double weight = mixpairweight;

      if (useweight) {
        const double epsWeightTotal = epsWeightReplaced * epsWeightFixed;

        if (!std::isfinite(epsWeightTotal) || epsWeightTotal <= 0.0) {
          return;
        }
        weight = mixpairweight / epsWeightTotal;
      }

      // This is the pure mixing-correction weight.
      // Do not include NUA here, because TGT/REP/FIX QA maps were filled without NUA.
      const double weightMixingQA = weight;

      if (useweight) {
        fillFinalWeightedMixingQA(tag1, tag2, ccdbMapLeg, replacedPos, particle1, particle2, weightMixingQA);
      }

      weight *= pairNUAWeight;
      if (!std::isfinite(weight) || weight <= 0.0) {
        return;
      }

      if (tag1 == 0 && tag2 == 0) {
        histos.fill(HIST("hSparseLambdaLambdaMixedSys"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, SysId, weight);
      } else if (tag1 == 0 && tag2 == 1) {
        histos.fill(HIST("hSparseLambdaAntiLambdaMixedSys"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, SysId, weight);
      } else if (tag1 == 1 && tag2 == 0) {
        histos.fill(HIST("hSparseAntiLambdaLambdaMixedSys"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, SysId, weight);
      } else if (tag1 == 1 && tag2 == 1) {
        histos.fill(HIST("hSparseAntiLambdaAntiLambdaMixedSys"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, SysId, weight);
      }
    }
  }

  static inline int pairTypeCode(int tag1, int tag2)
  {
    if (tag1 == 0 && tag2 == 0) {
      return 0; // LL
    } else if (tag1 == 0 && tag2 == 1) {
      return 1; // LAL
    } else if (tag1 == 1 && tag2 == 0) {
      return 2; // ALL
    } else {
      return 3; // ALAL
    }
  }

  template <typename A, typename B>
  static inline bool hasSharedDaughters(const A& a, const B& b)
  {
    return (a.protonIndex() == b.protonIndex()) ||
           (a.pionIndex() == b.pionIndex()) ||
           (a.protonIndex() == b.pionIndex()) ||
           (a.pionIndex() == b.protonIndex());
  }

  template <typename A, typename B>
  static inline bool hasSharedDaughtersMC(const A& a, const B& b)
  {
    return (a.protonIndexmc() == b.protonIndexmc()) ||
           (a.pionIndexmc() == b.pionIndexmc()) ||
           (a.protonIndexmc() == b.pionIndexmc()) ||
           (a.pionIndexmc() == b.protonIndexmc());
  }

  ROOT::Math::PtEtaPhiMVector lambda0, proton0;
  ROOT::Math::PtEtaPhiMVector lambda, proton;
  ROOT::Math::PtEtaPhiMVector lambda2, proton2;

  Filter centralityFilter = (nabs(aod::lambdaevent::cent) < centMax && nabs(aod::lambdaevent::cent) > centMin);

  using EventCandidates = soa::Filtered<aod::LambdaEvents>;
  using AllTrackCandidates = aod::LambdaPairs;

  void processData(EventCandidates::iterator const& collision, AllTrackCandidates const& V0s)
  {
    auto centrality = collision.cent();
    for (const auto& v0 : V0s) {
      if (!selectionV0(v0)) {
        continue;
      }
      if (fillHistConfig.fillBasicQAHistos) {
        histos.fill(HIST("hPtRadiusV0"), v0.lambdaPt(), v0.v0Radius());
      }
      if (fillHistConfig.fillBasicQAHistos) {
        histos.fill(HIST("ptCent"), v0.lambdaPt(), centrality);
      }
      if (fillHistConfig.fillBasicQAHistos) {
        histos.fill(HIST("etaCent"), v0.lambdaEta(), centrality);
      }
      proton = ROOT::Math::PtEtaPhiMVector(v0.protonPt(), v0.protonEta(), v0.protonPhi(), o2::constants::physics::MassProton);
      lambda = ROOT::Math::PtEtaPhiMVector(v0.lambdaPt(), v0.lambdaEta(), v0.lambdaPhi(), v0.lambdaMass());
      const double phi = RecoDecay::constrainAngle(v0.lambdaPhi(), 0.0F, harmonic);
      const double eta = v0.lambdaEta();

      if (v0.v0Status() == 0) {
        histos.fill(HIST("hEtaPhiLambdaRaw"), phi, eta, getNUAWeight(0, v0.lambdaPhi(), v0.lambdaEta()));
      } else {
        histos.fill(HIST("hEtaPhiAntiLambdaRaw"), phi, eta, getNUAWeight(1, v0.lambdaPhi(), v0.lambdaEta()));
      }
      for (const auto& v02 : V0s) {
        if (v02.index() <= v0.index()) {
          continue;
        }
        if (!selectionV0(v02)) {
          continue;
        }
        if (hasSharedDaughters(v0, v02)) {
          continue;
        }
        proton2 = ROOT::Math::PtEtaPhiMVector(v02.protonPt(), v02.protonEta(), v02.protonPhi(), o2::constants::physics::MassProton);
        lambda2 = ROOT::Math::PtEtaPhiMVector(v02.lambdaPt(), v02.lambdaEta(), v02.lambdaPhi(), v02.lambdaMass());
        if ((v0.v0Status() == 0 && v02.v0Status() == 1) || (v0.v0Status() == 1 && v02.v0Status() == 0)) {
          if (fillHistConfig.fillBasicQAHistos) {
            histos.fill(HIST("deltaPhiSame"), RecoDecay::constrainAngle(v0.lambdaPhi() - v02.lambdaPhi(), -TMath::Pi(), harmonicDphi));
          }
        }

        // const int ptype = pairTypeCode(v0.v0Status(), v02.v0Status());
        if (v0.v0Status() == 0 && v02.v0Status() == 0) {
          fillHistograms(0, 0, lambda, lambda2, proton, proton2, 0, 1.0);
        }
        if (v0.v0Status() == 0 && v02.v0Status() == 1) {
          fillHistograms(0, 1, lambda, lambda2, proton, proton2, 0, 1.0);
        }
        if (v0.v0Status() == 1 && v02.v0Status() == 0) {
          fillHistograms(1, 0, lambda, lambda2, proton, proton2, 0, 1.0);
        }
        if (v0.v0Status() == 1 && v02.v0Status() == 1) {
          fillHistograms(1, 1, lambda, lambda2, proton, proton2, 0, 1.0);
        }
      }
    }
  }
  PROCESS_SWITCH(lambdaspincorrderived, processData, "Process data", true);

  void processDataShareDaughter(EventCandidates::iterator const& collision, AllTrackCandidates const& V0s)
  {
    auto centrality = collision.cent();

    // ------------------------------------------------------------
    // Candidate-level shared-daughter rejection
    //
    // First collect all candidates in this event that pass selectionV0,
    // then flag every candidate that shares a daughter track with any
    // other selected candidate. Only candidates that are not flagged
    // are kept for the subsequent SE pairing.
    //
    // This corresponds to the lambdaSharingDauFlag + trueLambdaFlag
    // approach used in Subhadeep Roy's analysis: a candidate that
    // shares a daughter track is removed entirely, rather than only
    // vetoing the specific pair that shares the track.
    //
    // Implementation note: we store index() (not globalIndex()) because
    // V0s.iteratorAt() expects the row index within the current table.
    // ------------------------------------------------------------
    std::vector<int64_t> selected;
    selected.reserve(V0s.size());

    for (auto const& v0 : V0s) {
      if (selectionV0(v0)) {
        selected.push_back(v0.index());
      }
    }

    std::vector<bool> isDirty(selected.size(), false);
    for (size_t i = 0; i < selected.size(); ++i) {
      for (size_t j = i + 1; j < selected.size(); ++j) {
        auto a = V0s.iteratorAt(static_cast<uint64_t>(selected[i]));
        auto b = V0s.iteratorAt(static_cast<uint64_t>(selected[j]));
        if (hasSharedDaughters(a, b)) {
          isDirty[i] = true;
          isDirty[j] = true;
        }
      }
    }

    std::vector<int64_t> clean;
    clean.reserve(selected.size());
    for (size_t i = 0; i < selected.size(); ++i) {
      if (!isDirty[i]) {
        clean.push_back(selected[i]);
      }
    }

    // ------------------------------------------------------------
    // SE pairing on clean candidates only
    // ------------------------------------------------------------
    for (size_t i = 0; i < clean.size(); ++i) {
      const auto& v0 = V0s.iteratorAt(static_cast<uint64_t>(clean[i]));

      if (fillHistConfig.fillBasicQAHistos) {
        histos.fill(HIST("hPtRadiusV0"), v0.lambdaPt(), v0.v0Radius());
      }
      if (fillHistConfig.fillBasicQAHistos) {
        histos.fill(HIST("ptCent"), v0.lambdaPt(), centrality);
      }
      if (fillHistConfig.fillBasicQAHistos) {
        histos.fill(HIST("etaCent"), v0.lambdaEta(), centrality);
      }

      proton = ROOT::Math::PtEtaPhiMVector(v0.protonPt(), v0.protonEta(), v0.protonPhi(),
                                           o2::constants::physics::MassProton);
      lambda = ROOT::Math::PtEtaPhiMVector(v0.lambdaPt(), v0.lambdaEta(), v0.lambdaPhi(),
                                           v0.lambdaMass());

      const double phi = RecoDecay::constrainAngle(v0.lambdaPhi(), 0.0F, harmonic);
      const double eta = v0.lambdaEta();

      if (v0.v0Status() == 0) {
        histos.fill(HIST("hEtaPhiLambdaRaw"), phi, eta,
                    getNUAWeight(0, v0.lambdaPhi(), v0.lambdaEta()));
      } else {
        histos.fill(HIST("hEtaPhiAntiLambdaRaw"), phi, eta,
                    getNUAWeight(1, v0.lambdaPhi(), v0.lambdaEta()));
      }

      for (size_t j = i + 1; j < clean.size(); ++j) {
        const auto& v02 = V0s.iteratorAt(static_cast<uint64_t>(clean[j]));

        // Note: hasSharedDaughters(v0, v02) is no longer needed here.
        // All clean candidates are already guaranteed not to share a
        // daughter track with any other selected candidate.

        proton2 = ROOT::Math::PtEtaPhiMVector(v02.protonPt(), v02.protonEta(), v02.protonPhi(),
                                              o2::constants::physics::MassProton);
        lambda2 = ROOT::Math::PtEtaPhiMVector(v02.lambdaPt(), v02.lambdaEta(), v02.lambdaPhi(),
                                              v02.lambdaMass());

        if ((v0.v0Status() == 0 && v02.v0Status() == 1) ||
            (v0.v0Status() == 1 && v02.v0Status() == 0)) {
          if (fillHistConfig.fillBasicQAHistos) {
            histos.fill(HIST("deltaPhiSame"),
                        RecoDecay::constrainAngle(v0.lambdaPhi() - v02.lambdaPhi(),
                                                  -TMath::Pi(), harmonicDphi));
          }
        }

        // const int ptype = pairTypeCode(v0.v0Status(), v02.v0Status());
        if (v0.v0Status() == 0 && v02.v0Status() == 0) {
          fillHistograms(0, 0, lambda, lambda2, proton, proton2, 0, 1.0);
        }
        if (v0.v0Status() == 0 && v02.v0Status() == 1) {
          fillHistograms(0, 1, lambda, lambda2, proton, proton2, 0, 1.0);
        }
        if (v0.v0Status() == 1 && v02.v0Status() == 0) {
          fillHistograms(1, 0, lambda, lambda2, proton, proton2, 0, 1.0);
        }
        if (v0.v0Status() == 1 && v02.v0Status() == 1) {
          fillHistograms(1, 1, lambda, lambda2, proton, proton2, 0, 1.0);
        }
      }
    }
  }
  PROCESS_SWITCH(lambdaspincorrderived, processDataShareDaughter, "Process data share daughter", false);

  void processMEV6ShareDaughter(EventCandidates const& collisions, AllTrackCandidates const& V0s)
  {
    MixBinnerR mb{
      ptMin.value,
      ptMax.value,
      ptMix.value,
      v0Configurations.v0etaMixBuffer.value,
      etaMix.value,
      phiMix.value,
      MassMin.value,
      MassMax.value,
      cfgV5MassBins.value,
      cfgMixRadiusParam.cfgMixRadiusBins.value};

    const int nCol = colBinning.getAllBinsCount();
    const int nStat = N_STATUS;
    const int nPt = mb.nPt();
    const int nEta = mb.nEta();
    const int nPhi = mb.nPhi();
    const int nM = mb.nM();
    const int nR = mb.nR();

    const size_t nKeys = static_cast<size_t>(nCol) * nStat * nPt * nEta * nPhi * nM * nR;
    std::vector<std::vector<BufferCandR>> buffer(nKeys);

    // -------- PASS 1: fill buffer --------
    for (auto const& col : collisions) {
      const int colBin = colBinning.getBin(std::make_tuple(col.posz(), col.cent()));
      if (colBin < 0) {
        continue;
      }

      auto slice = V0s.sliceBy(tracksPerCollisionV0, col.index());

      // ------------------------------------------------------------
      // Candidate-level shared-daughter rejection (PASS 1)
      //
      // Only clean candidates are inserted into the mixing buffer.
      // A candidate is dirty if it shares a daughter track with any
      // other selected candidate in the same event.
      //
      // Implementation note: we store index() (not globalIndex()) because
      // slice.iteratorAt() expects the row index within the current table.
      // ------------------------------------------------------------
      std::vector<int64_t> selected;
      selected.reserve(slice.size());
      for (auto const& t : slice) {
        if (selectionV0(t)) {
          selected.push_back(t.index());
        }
      }

      std::vector<bool> isDirty(selected.size(), false);
      for (size_t i = 0; i < selected.size(); ++i) {
        for (size_t j = i + 1; j < selected.size(); ++j) {
          auto a = slice.iteratorAt(static_cast<uint64_t>(selected[i]));
          auto b = slice.iteratorAt(static_cast<uint64_t>(selected[j]));
          if (hasSharedDaughters(a, b)) {
            isDirty[i] = true;
            isDirty[j] = true;
          }
        }
      }

      for (size_t i = 0; i < selected.size(); ++i) {
        if (isDirty[i]) {
          continue;
        }
        const auto& t = slice.iteratorAt(static_cast<uint64_t>(selected[i]));

        const int status = static_cast<int>(t.v0Status());
        if (status < 0 || status >= nStat) {
          continue;
        }

        const int ptB = mb.ptBin(t.lambdaPt());

        int etaB = mb.etaBin(t.lambdaEta());
        if (userapidity) {
          const auto lv = ROOT::Math::PtEtaPhiMVector(t.lambdaPt(), t.lambdaEta(), t.lambdaPhi(), t.lambdaMass());
          etaB = mb.etaBin(lv.Rapidity());
        }

        const int phiB = mb.phiBin(RecoDecay::constrainAngle(t.lambdaPhi(), 0.0, harmonic));
        const int mB = getMassMixClassFromEdges(t.lambdaMass(), massMixEdges.value);
        const int rB = mb.radiusBin(t.v0Radius());

        if (ptB < 0 || etaB < 0 || phiB < 0 || mB < 0 || rB < 0) {
          continue;
        }

        const size_t key = linearKeyR(colBin, status, ptB, etaB, phiB, mB, rB,
                                      nStat, nPt, nEta, nPhi, nM, nR);

        buffer[key].push_back(BufferCandR{
          .collisionIdx = col.index(),
          .rowIndex = t.globalIndex(),
          .v0Status = static_cast<uint8_t>(status),
          .ptBin = static_cast<uint16_t>(ptB),
          .etaBin = static_cast<uint16_t>(etaB),
          .phiBin = static_cast<uint16_t>(phiB),
          .mBin = static_cast<uint16_t>(mB),
          .rBin = static_cast<uint16_t>(rB)});
      }
    }

    const int nN_pt = std::max(0, cfgV5NeighborPt.value);
    const int nN_eta = std::max(0, cfgV5NeighborEta.value);
    const int nN_phi = std::max(0, cfgV5NeighborPhi.value);

    std::vector<int> ptBins, etaBins, phiBins;
    std::vector<MatchRef> matches1, matches2;
    matches1.reserve(256);
    matches2.reserve(256);

    auto collectMatchesForReplacedLeg = [&](auto const& tRep, auto const& tKeep, int colBin, int64_t curColIdx, std::vector<MatchRef>& matches) {
      matches.clear();

      const int status = static_cast<int>(tRep.v0Status());
      if (status < 0 || status >= nStat) {
        return;
      }

      const int ptB = mb.ptBin(tRep.lambdaPt());

      int etaB = mb.etaBin(tRep.lambdaEta());
      if (userapidity) {
        const auto lv = ROOT::Math::PtEtaPhiMVector(tRep.lambdaPt(), tRep.lambdaEta(), tRep.lambdaPhi(), tRep.lambdaMass());
        etaB = mb.etaBin(lv.Rapidity());
      }

      const int phiB = mb.phiBin(RecoDecay::constrainAngle(tRep.lambdaPhi(), 0.0, harmonic));
      const int mB = getMassMixClassFromEdges(tRep.lambdaMass(), massMixEdges.value);
      const int rB = mb.radiusBin(tRep.v0Radius());

      if (ptB < 0 || etaB < 0 || phiB < 0 || mB < 0 || rB < 0) {
        return;
      }
      auto collectFromBins = [&](const std::vector<int>& ptUseBins,
                                 const std::vector<int>& etaUseBins,
                                 const std::vector<int>& phiUseBins) {
        for (const auto& ptUse : ptUseBins) {
          for (const auto& etaUse : etaUseBins) {
            for (const auto& phiUse : phiUseBins) {
              const auto& vec = buffer[linearKeyR(colBin, status, ptUse, etaUse, phiUse, mB, rB,
                                                  nStat, nPt, nEta, nPhi, nM, nR)];

              for (auto const& bc : vec) {
                if (bc.collisionIdx == curColIdx) {
                  continue;
                }

                auto tX = V0s.iteratorAt(static_cast<uint64_t>(bc.rowIndex));

                if (!selectionV0(tX)) {
                  continue;
                }
                if (!checkKinematics(tRep, tX)) {
                  continue;
                }

                if (tX.globalIndex() == tRep.globalIndex()) {
                  continue;
                }
                if (tX.globalIndex() == tKeep.globalIndex()) {
                  continue;
                }

                if (hasSharedDaughters(tX, tKeep)) {
                  continue;
                }
                if (hasSharedDaughters(tX, tRep)) {
                  continue;
                }

                matches.push_back(MatchRef{.collisionIdx = bc.collisionIdx, .rowIndex = bc.rowIndex});
              }
            }
          }
        }
      };

      matches.clear();

      // 1) exact bin first
      ptBins.clear();
      etaBins.clear();
      phiBins.clear();

      ptBins.push_back(ptB);
      etaBins.push_back(etaB);
      phiBins.push_back(phiB);

      collectFromBins(ptBins, etaBins, phiBins);

      // 2) if exact bin gives fewer than required matches, also search neighbors
      const int targetMatches = (cfgV5MaxMatches.value > 0) ? cfgV5MaxMatches.value : 1;

      if (static_cast<int>(matches.size()) < targetMatches) {
        std::vector<int> ptBinsN, etaBinsN, phiBinsN;
        collectNeighborBinsClamp(ptB, nPt, nN_pt, ptBinsN);
        collectNeighborBinsClamp(etaB, nEta, nN_eta, etaBinsN);
        collectNeighborBinsPhi(phiB, nPhi, nN_phi, phiBinsN);

        for (const auto& ptUse : ptBinsN) {
          for (const auto& etaUse : etaBinsN) {
            for (const auto& phiUse : phiBinsN) {
              if (ptUse == ptB && etaUse == etaB && phiUse == phiB) {
                continue;
              }

              const auto& vec = buffer[linearKeyR(colBin, status, ptUse, etaUse, phiUse, mB, rB,
                                                  nStat, nPt, nEta, nPhi, nM, nR)];

              for (auto const& bc : vec) {
                if (bc.collisionIdx == curColIdx) {
                  continue;
                }

                auto tX = V0s.iteratorAt(static_cast<uint64_t>(bc.rowIndex));

                if (!selectionV0(tX)) {
                  continue;
                }
                if (!checkKinematics(tRep, tX)) {
                  continue;
                }

                if (tX.globalIndex() == tRep.globalIndex()) {
                  continue;
                }
                if (tX.globalIndex() == tKeep.globalIndex()) {
                  continue;
                }

                if (hasSharedDaughters(tX, tKeep)) {
                  continue;
                }
                if (hasSharedDaughters(tX, tRep)) {
                  continue;
                }

                matches.push_back(MatchRef{.collisionIdx = bc.collisionIdx, .rowIndex = bc.rowIndex});
              }
            }
          }
        }
      }

      std::sort(matches.begin(), matches.end(),
                [](auto const& a, auto const& b) {
                  return std::tie(a.collisionIdx, a.rowIndex) < std::tie(b.collisionIdx, b.rowIndex);
                });
      matches.erase(std::unique(matches.begin(), matches.end(),
                                [](auto const& a, auto const& b) {
                                  return a.collisionIdx == b.collisionIdx && a.rowIndex == b.rowIndex;
                                }),
                    matches.end());
    };

    auto downsampleMatches = [&](std::vector<MatchRef>& matches, uint64_t seedBase) {
      if (cfgV5MaxMatches.value > 0 && static_cast<int>(matches.size()) > cfgV5MaxMatches.value) {
        uint64_t seed = cfgMixSeed.value ^ splitmix64(seedBase);
        const int K = cfgV5MaxMatches.value;
        for (int i = 0; i < K; ++i) {
          seed = splitmix64(seed);
          const int j = i + static_cast<int>((seed % static_cast<uint64_t>((matches.size() - i))));
          std::swap(matches[i], matches[j]);
        }
        matches.resize(K);
      }
    };

    const size_t pendingAtStart = v6Pending.data.size();
    size_t pendingMatched = 0;
    size_t pendingExpired = 0;
    size_t pendingAdded = 0;
    if (!cfgV6CarryUnmatched) {
      v6Pending.data.clear();
    } else {
      for (auto it = v6Pending.data.begin(); it != v6Pending.data.end();) {
        auto& pending = *it;
        ++pending.age;
        if (cfgV6MaxPendingAge.value > 0 && pending.age > cfgV6MaxPendingAge.value) {
          ++pendingExpired;
          it = v6Pending.data.erase(it);
          continue;
        }

        auto& matches = pending.replacedLeg == 1 ? matches1 : matches2;
        collectMatchesForReplacedLeg(pending.target, pending.fixed, pending.colBin, -1, matches);
        limitMatchesToNEvents(matches, nEvtMixing.value);
        downsampleMatches(matches, pending.seed ^ splitmix64(static_cast<uint64_t>(pending.age)));

        int nAccepted = 0;
        for (auto const& m : matches) {
          auto replacement = V0s.iteratorAt(static_cast<uint64_t>(m.rowIndex));
          if (!selectionV0(replacement) || !checkKinematics(pending.target, replacement)) {
            continue;
          }
          if (replacement.globalIndex() == pending.target.globalIndex() || replacement.globalIndex() == pending.fixed.globalIndex()) {
            continue;
          }
          if (hasSharedDaughters(replacement, pending.target) || hasSharedDaughters(replacement, pending.fixed)) {
            continue;
          }
          ++nAccepted;
        }

        if (nAccepted == 0) {
          ++it;
          continue;
        }

        const float controlWeight = 1.0f / static_cast<float>(nAccepted);
        const float branchNorm = cfgMixLegMode.value == 2 ? 0.5f : 1.0f;
        const float mixWeight = branchNorm * controlWeight;
        for (auto const& m : matches) {
          auto replacement = V0s.iteratorAt(static_cast<uint64_t>(m.rowIndex));
          if (!selectionV0(replacement) || !checkKinematics(pending.target, replacement)) {
            continue;
          }
          if (replacement.globalIndex() == pending.target.globalIndex() || replacement.globalIndex() == pending.fixed.globalIndex()) {
            continue;
          }
          if (hasSharedDaughters(replacement, pending.target) || hasSharedDaughters(replacement, pending.fixed)) {
            continue;
          }
          fillV6MixedBranch(replacement, pending.fixed, pending.replacedLeg, controlWeight, mixWeight);
        }
        ++pendingMatched;
        it = v6Pending.data.erase(it);
      }
    }

    // -------- PASS 2: configurable one-leg / two-leg mixing --------
    for (auto const& col1 : collisions) {
      const int colBin = colBinning.getBin(std::make_tuple(col1.posz(), col1.cent()));
      if (colBin < 0) {
        continue;
      }

      const int64_t curColIdx = col1.index();
      auto poolA = V0s.sliceBy(tracksPerCollisionV0, col1.index());

      // ------------------------------------------------------------
      // Candidate-level shared-daughter rejection (PASS 2)
      //
      // Build the clean set for this event so that SE pairing only
      // uses clean candidates. The mixing buffer already contains
      // only clean candidates, so matched replacements are clean.
      //
      // Implementation note: we store index() (not globalIndex()) because
      // poolA.iteratorAt() expects the row index within the current table.
      // ------------------------------------------------------------
      std::vector<int64_t> selectedA;
      selectedA.reserve(poolA.size());
      for (auto const& t : poolA) {
        if (selectionV0(t)) {
          selectedA.push_back(t.index());
        }
      }

      std::vector<bool> dirtyA(selectedA.size(), false);
      for (size_t i = 0; i < selectedA.size(); ++i) {
        for (size_t j = i + 1; j < selectedA.size(); ++j) {
          auto a = poolA.iteratorAt(static_cast<uint64_t>(selectedA[i]));
          auto b = poolA.iteratorAt(static_cast<uint64_t>(selectedA[j]));
          if (hasSharedDaughters(a, b)) {
            dirtyA[i] = true;
            dirtyA[j] = true;
          }
        }
      }

      // Build a set of clean row indices for fast lookup in the pairing loop.
      // We use index() here, matching what soa::combinations yields via t.index().
      std::unordered_set<int64_t> cleanIdxSet;
      cleanIdxSet.reserve(selectedA.size());
      for (size_t i = 0; i < selectedA.size(); ++i) {
        if (!dirtyA[i]) {
          cleanIdxSet.insert(selectedA[i]);
        }
      }

      for (auto const& [t1, t2] : soa::combinations(o2::soa::CombinationsFullIndexPolicy(poolA, poolA))) {
        if (!selectionV0(t1) || !selectionV0(t2)) {
          continue;
        }
        if (!cleanIdxSet.count(t1.index()) || !cleanIdxSet.count(t2.index())) {
          continue;
        }
        if (t2.index() <= t1.index()) {
          continue;
        }

        // Note: hasSharedDaughters(t1, t2) is no longer needed here.
        // Both t1 and t2 are guaranteed to be clean candidates.

        const bool doMixLeg1 = (cfgMixLegMode.value == 0 || cfgMixLegMode.value == 2);
        const bool doMixLeg2 = (cfgMixLegMode.value == 1 || cfgMixLegMode.value == 2);

        // Fill TGT maps before searching for replacements.  This makes TGT the
        // true same-event target phase space for the selected pair, matching the
        // hPtYSame definition.  REP below is filled only for accepted replacements.
        if (doMixLeg1) {
          fillReplacementControlMap(t1.v0Status(), t2.v0Status(), 1, true,
                                    ROOT::Math::PtEtaPhiMVector(t1.lambdaPt(), t1.lambdaEta(), t1.lambdaPhi(), t1.lambdaMass()),
                                    1.0f);
          fillFixedLegControlMap(t1.v0Status(), t2.v0Status(), 1, true,
                                 ROOT::Math::PtEtaPhiMVector(t2.lambdaPt(), t2.lambdaEta(), t2.lambdaPhi(), t2.lambdaMass()),
                                 1.0f);
        }
        if (doMixLeg2) {
          fillReplacementControlMap(t1.v0Status(), t2.v0Status(), 2, true,
                                    ROOT::Math::PtEtaPhiMVector(t2.lambdaPt(), t2.lambdaEta(), t2.lambdaPhi(), t2.lambdaMass()),
                                    1.0f);
          fillFixedLegControlMap(t1.v0Status(), t2.v0Status(), 2, true,
                                 ROOT::Math::PtEtaPhiMVector(t1.lambdaPt(), t1.lambdaEta(), t1.lambdaPhi(), t1.lambdaMass()),
                                 1.0f);
        }

        if (doMixLeg1) {
          collectMatchesForReplacedLeg(t1, t2, colBin, curColIdx, matches1);
          limitMatchesToNEvents(matches1, nEvtMixing.value);
          downsampleMatches(matches1, static_cast<uint64_t>(t1.globalIndex()) ^ (splitmix64(static_cast<uint64_t>(t2.globalIndex())) + 0x111ULL) ^ splitmix64(static_cast<uint64_t>(curColIdx)));
        } else {
          matches1.clear();
        }

        if (doMixLeg2) {
          collectMatchesForReplacedLeg(t2, t1, colBin, curColIdx, matches2);
          limitMatchesToNEvents(matches2, nEvtMixing.value);
          downsampleMatches(matches2, static_cast<uint64_t>(t2.globalIndex()) ^ (splitmix64(static_cast<uint64_t>(t1.globalIndex())) + 0x222ULL) ^ splitmix64(static_cast<uint64_t>(curColIdx)));
        } else {
          matches2.clear();
        }

        // Do not fill TGT here. TGT has already been filled above as the
        // selected same-event target phase space, independent of replacement success.
        int nFill1 = 0;
        int nFill2 = 0;
        // count actual accepted fills for leg-1 replacement
        if (doMixLeg1) {
          for (auto const& m : matches1) {
            auto tX = V0s.iteratorAt(static_cast<uint64_t>(m.rowIndex));
            if (!selectionV0(tX)) {
              continue;
            }
            if (tX.v0Status() != t1.v0Status()) {
              continue;
            }
            if (!checkKinematics(t1, tX)) {
              continue;
            }
            if (tX.globalIndex() == t1.globalIndex()) {
              continue;
            }
            if (tX.globalIndex() == t2.globalIndex()) {
              continue;
            }
            if (hasSharedDaughters(tX, t2)) {
              continue;
            }
            if (hasSharedDaughters(tX, t1)) {
              continue;
            }
            ++nFill1;
          }
        }

        // count actual accepted fills for leg-2 replacement
        if (doMixLeg2) {
          for (auto const& m : matches2) {
            auto tY = V0s.iteratorAt(static_cast<uint64_t>(m.rowIndex));
            if (!selectionV0(tY)) {
              continue;
            }
            if (tY.v0Status() != t2.v0Status()) {
              continue;
            }
            if (!checkKinematics(t2, tY)) {
              continue;
            }
            if (tY.globalIndex() == t2.globalIndex()) {
              continue;
            }
            if (tY.globalIndex() == t1.globalIndex()) {
              continue;
            }
            if (hasSharedDaughters(tY, t2)) {
              continue;
            }
            if (hasSharedDaughters(tY, t1)) {
              continue;
            }
            ++nFill2;
          }
        }

        if (cfgV6CarryUnmatched) {
          const auto hasPendingSpace = [&]() {
            return cfgV6MaxPendingBranches.value <= 0 || static_cast<int>(v6Pending.data.size()) < cfgV6MaxPendingBranches.value;
          };
          if (doMixLeg1 && nFill1 == 0 && hasPendingSpace()) {
            v6Pending.data.push_back({storeV6Candidate(t1, curColIdx), storeV6Candidate(t2, curColIdx), colBin, 1, 0,
                                      static_cast<uint64_t>(t1.globalIndex()) ^ splitmix64(static_cast<uint64_t>(t2.globalIndex())) ^ splitmix64(static_cast<uint64_t>(curColIdx))});
            ++pendingAdded;
          }
          if (doMixLeg2 && nFill2 == 0 && hasPendingSpace()) {
            v6Pending.data.push_back({storeV6Candidate(t2, curColIdx), storeV6Candidate(t1, curColIdx), colBin, 2, 0,
                                      static_cast<uint64_t>(t2.globalIndex()) ^ splitmix64(static_cast<uint64_t>(t1.globalIndex())) ^ splitmix64(static_cast<uint64_t>(curColIdx))});
            ++pendingAdded;
          }
        }
        histos.fill(HIST("hNMEperSE_leg2"), nFill2);
        histos.fill(HIST("hNMEperSE_leg1"), nFill1);

        if (nFill1 <= 0 && nFill2 <= 0) {
          continue;
        }
        // Residual-weight QA needs a leg-specific normalization:
        // TGT_leg is filled once per same-event target candidate with weight 1.
        // REP_leg is the average replacement distribution for that same target.
        const float wSELeg1 = (nFill1 > 0) ? 1.0f / static_cast<float>(nFill1) : 0.0f;
        const float wSELeg2 = (nFill2 > 0) ? 1.0f / static_cast<float>(nFill2) : 0.0f;

        const int nActiveMixBranches = ((doMixLeg1 && nFill1 > 0) ? 1 : 0) +
                                       ((doMixLeg2 && nFill2 > 0) ? 1 : 0);
        float branchNorm = 1.0f;
        if (cfgMixLegMode.value == 2) {
          branchNorm = cfgV6CarryUnmatched ? 0.5f : 1.0f / static_cast<float>(nActiveMixBranches);
        }
        const float finalMixWeightLeg1 = branchNorm * wSELeg1;
        const float finalMixWeightLeg2 = branchNorm * wSELeg2;

        // Do not fill target maps here: TGT has already been filled above,
        // before searching for replacements, so that TGT represents all selected
        // same-event targets rather than only targets with successful replacements.

        if (doMixLeg1 && nFill1 > 0) {
          for (auto const& m : matches1) {
            auto tX = V0s.iteratorAt(static_cast<uint64_t>(m.rowIndex));
            if (!selectionV0(tX)) {
              continue;
            }
            if (tX.v0Status() != t1.v0Status()) {
              continue;
            }
            if (!checkKinematics(t1, tX)) {
              continue;
            }
            if (tX.globalIndex() == t1.globalIndex()) {
              continue;
            }
            if (tX.globalIndex() == t2.globalIndex()) {
              continue;
            }
            if (hasSharedDaughters(tX, t1)) {
              continue;
            }
            if (hasSharedDaughters(tX, t2)) {
              continue;
            }
            fillReplacementControlMap(tX.v0Status(), t2.v0Status(), 1, false,
                                      ROOT::Math::PtEtaPhiMVector(tX.lambdaPt(), tX.lambdaEta(), tX.lambdaPhi(), tX.lambdaMass()),
                                      wSELeg1);
            // Fixed leg for leg1 replacement is original t2.
            // Fill only for successful replacement.
            fillFixedLegControlMap(tX.v0Status(), t2.v0Status(), 1, false,
                                   ROOT::Math::PtEtaPhiMVector(t2.lambdaPt(), t2.lambdaEta(), t2.lambdaPhi(), t2.lambdaMass()),
                                   wSELeg1);
            auto protonVec1 = ROOT::Math::PtEtaPhiMVector(tX.protonPt(), tX.protonEta(), tX.protonPhi(), o2::constants::physics::MassProton);
            auto lambdaVec1 = ROOT::Math::PtEtaPhiMVector(tX.lambdaPt(), tX.lambdaEta(), tX.lambdaPhi(), tX.lambdaMass());
            auto protonVec2 = ROOT::Math::PtEtaPhiMVector(t2.protonPt(), t2.protonEta(), t2.protonPhi(), o2::constants::physics::MassProton);
            auto lambdaVec2 = ROOT::Math::PtEtaPhiMVector(t2.lambdaPt(), t2.lambdaEta(), t2.lambdaPhi(), t2.lambdaMass());

            // const int ptype = pairTypeCode(tX.v0Status(), t2.v0Status());

            const float meWeight = finalMixWeightLeg1;
            const float dPhi = deltaPhiMinusPiToPi(static_cast<float>(lambdaVec1.Phi()), static_cast<float>(lambdaVec2.Phi()));
            if ((tX.v0Status() == 0 && t2.v0Status() == 1) || (tX.v0Status() == 1 && t2.v0Status() == 0)) {
              if (fillHistConfig.fillBasicQAHistos) {
                histos.fill(HIST("deltaPhiMix"), dPhi, meWeight);
              }
            }
            const int s1 = tX.v0Status();
            const int s2 = t2.v0Status();

            if (s1 == 0 && s2 == 1) {
              fillHistograms(0, 1, lambdaVec1, lambdaVec2, protonVec1, protonVec2, 1, meWeight, 1, 1);
            } else if (s1 == 1 && s2 == 0) {
              fillHistograms(1, 0, lambdaVec1, lambdaVec2, protonVec2, protonVec1, 1, meWeight, 2, 1);
            } else {
              fillHistograms(s1, s2, lambdaVec1, lambdaVec2, protonVec1, protonVec2, 1, meWeight, 1, 1);
            }
          }
        }

        if (doMixLeg2 && nFill2 > 0) {
          for (auto const& m : matches2) {
            auto tY = V0s.iteratorAt(static_cast<uint64_t>(m.rowIndex));
            if (!selectionV0(tY)) {
              continue;
            }
            if (tY.v0Status() != t2.v0Status()) {
              continue;
            }
            if (!checkKinematics(t2, tY)) {
              continue;
            }
            if (tY.globalIndex() == t2.globalIndex()) {
              continue;
            }
            if (tY.globalIndex() == t1.globalIndex()) {
              continue;
            }
            if (hasSharedDaughters(tY, t1)) {
              continue;
            }
            if (hasSharedDaughters(tY, t2)) {
              continue;
            }
            fillReplacementControlMap(t1.v0Status(), tY.v0Status(), 2, false,
                                      ROOT::Math::PtEtaPhiMVector(tY.lambdaPt(), tY.lambdaEta(), tY.lambdaPhi(), tY.lambdaMass()),
                                      wSELeg2);
            // Fixed leg for leg2 replacement is original t1.
            // Fill only for successful replacement.
            fillFixedLegControlMap(t1.v0Status(), tY.v0Status(), 2, false,
                                   ROOT::Math::PtEtaPhiMVector(t1.lambdaPt(), t1.lambdaEta(), t1.lambdaPhi(), t1.lambdaMass()),
                                   wSELeg2);
            auto protonVec1 = ROOT::Math::PtEtaPhiMVector(t1.protonPt(), t1.protonEta(), t1.protonPhi(), o2::constants::physics::MassProton);
            auto lambdaVec1 = ROOT::Math::PtEtaPhiMVector(t1.lambdaPt(), t1.lambdaEta(), t1.lambdaPhi(), t1.lambdaMass());
            auto protonVec2 = ROOT::Math::PtEtaPhiMVector(tY.protonPt(), tY.protonEta(), tY.protonPhi(), o2::constants::physics::MassProton);
            auto lambdaVec2 = ROOT::Math::PtEtaPhiMVector(tY.lambdaPt(), tY.lambdaEta(), tY.lambdaPhi(), tY.lambdaMass());

            // const int ptype = pairTypeCode(t1.v0Status(), tY.v0Status());
            const float meWeight = finalMixWeightLeg2;
            const float dPhi = deltaPhiMinusPiToPi(static_cast<float>(lambdaVec1.Phi()), static_cast<float>(lambdaVec2.Phi()));
            if (fillHistConfig.fillBasicQAHistos) {
              histos.fill(HIST("deltaPhiMix"), dPhi, meWeight);
            }
            const int s1 = t1.v0Status();
            const int s2 = tY.v0Status();
            if (s1 == 0 && s2 == 1) {
              fillHistograms(0, 1, lambdaVec1, lambdaVec2, protonVec1, protonVec2, 1, meWeight, 2, 2);
            } else if (s1 == 1 && s2 == 0) {
              fillHistograms(1, 0, lambdaVec1, lambdaVec2, protonVec1, protonVec2, 1, meWeight, 2, 2);
            } else {
              fillHistograms(s1, s2, lambdaVec1, lambdaVec2, protonVec1, protonVec2, 1, meWeight, 2, 2);
            }
          }
        }
      }
    }
    if (cfgV6LogPending) {
      LOGF(info, "MEV6 data pending branches: carriedIn=%zu matched=%zu expired=%zu newlyPropagated=%zu carriedToNext=%zu",
           pendingAtStart, pendingMatched, pendingExpired, pendingAdded, v6Pending.data.size());
    }
  }
  PROCESS_SWITCH(lambdaspincorrderived, processMEV6ShareDaughter, "Process data ME v6 with radius buffer share daughter", false);

  void processDataSys(EventCandidates::iterator const&, AllTrackCandidates const& V0s)
  {
    for (const auto& v0 : V0s) {

      std::vector<int> activeSys;
      activeSys.reserve(static_cast<size_t>(nSysTotal));

      for (int sysId = 0; sysId < nSysTotal; ++sysId) {
        const auto& sc = sysCuts[sysId];
        if (selectionV0Sys(v0, sc)) {
          activeSys.push_back(sysId);
        }
      }

      if (activeSys.empty()) {
        continue;
      }

      proton = ROOT::Math::PtEtaPhiMVector(v0.protonPt(), v0.protonEta(), v0.protonPhi(),
                                           o2::constants::physics::MassProton);
      lambda = ROOT::Math::PtEtaPhiMVector(v0.lambdaPt(), v0.lambdaEta(), v0.lambdaPhi(),
                                           v0.lambdaMass());

      for (const auto& v02 : V0s) {
        if (v02.index() <= v0.index()) {
          continue;
        }
        if (hasSharedDaughters(v0, v02)) {
          continue;
        }

        std::vector<int> activePair;
        activePair.reserve(activeSys.size());

        for (const auto& sysId : activeSys) {
          const auto& sc = sysCuts[sysId];
          if (selectionV0Sys(v02, sc)) {
            activePair.push_back(sysId);
          }
        }

        if (activePair.empty()) {
          continue;
        }

        proton2 = ROOT::Math::PtEtaPhiMVector(v02.protonPt(), v02.protonEta(), v02.protonPhi(),
                                              o2::constants::physics::MassProton);
        lambda2 = ROOT::Math::PtEtaPhiMVector(v02.lambdaPt(), v02.lambdaEta(), v02.lambdaPhi(),
                                              v02.lambdaMass());

        for (const auto& sysId : activePair) {

          if (v0.v0Status() == 0 && v02.v0Status() == 0) {
            fillHistogramsSys(0, 0, lambda, lambda2, proton, proton2, 0, 1.0, sysId);
          } else if (v0.v0Status() == 0 && v02.v0Status() == 1) {
            fillHistogramsSys(0, 1, lambda, lambda2, proton, proton2, 0, 1.0, sysId);
          } else if (v0.v0Status() == 1 && v02.v0Status() == 0) {
            fillHistogramsSys(1, 0, lambda, lambda2, proton, proton2, 0, 1.0, sysId);
          } else if (v0.v0Status() == 1 && v02.v0Status() == 1) {
            fillHistogramsSys(1, 1, lambda, lambda2, proton, proton2, 0, 1.0, sysId);
          }
        }
      }
    }
  }
  PROCESS_SWITCH(lambdaspincorrderived, processDataSys, "Process Sys analysis", false);

  template <typename LV>
  void fillReplacementControlMap(int tag1, int tag2, int leg, bool isTarget, LV const& particle, float weight)
  {

    if (!fillHistConfig.fillReplacementQAHistos) {
      return;
    }
    const double pt = particle.Pt();
    const double phi = RecoDecay::constrainAngle(particle.Phi(), 0.0F, harmonic);

    double etaOrY = particle.Eta();
    if (userapidity) {
      etaOrY = particle.Rapidity();
    }

    if (leg == 1 && isTarget) {
      if (tag1 == 0 && tag2 == 0) {
        histos.fill(HIST("TGT_LL_leg1"), phi, etaOrY, pt, weight);
      } else if (tag1 == 0 && tag2 == 1) {
        histos.fill(HIST("TGT_LAL_leg1"), phi, etaOrY, pt, weight);
      } else if (tag1 == 1 && tag2 == 0) {
        histos.fill(HIST("TGT_ALL_leg1"), phi, etaOrY, pt, weight);
      } else if (tag1 == 1 && tag2 == 1) {
        histos.fill(HIST("TGT_ALAL_leg1"), phi, etaOrY, pt, weight);
      }
      return;
    }

    if (leg == 1 && !isTarget) {

      // Raw REP map: used to produce CCDB weight.
      if (tag1 == 0 && tag2 == 0) {
        histos.fill(HIST("REP_LL_leg1"), phi, etaOrY, pt, weight);
      } else if (tag1 == 0 && tag2 == 1) {
        histos.fill(HIST("REP_LAL_leg1"), phi, etaOrY, pt, weight);
      } else if (tag1 == 1 && tag2 == 0) {
        histos.fill(HIST("REP_ALL_leg1"), phi, etaOrY, pt, weight);
      } else if (tag1 == 1 && tag2 == 1) {
        histos.fill(HIST("REP_ALAL_leg1"), phi, etaOrY, pt, weight);
      }
      // Correct weighted REP QA is filled in fillHistograms(), after the exact final weight is computed.
      return;
    }

    if (leg == 2 && isTarget) {
      if (tag1 == 0 && tag2 == 0) {
        histos.fill(HIST("TGT_LL_leg2"), phi, etaOrY, pt, weight);
      } else if (tag1 == 0 && tag2 == 1) {
        histos.fill(HIST("TGT_LAL_leg2"), phi, etaOrY, pt, weight);
      } else if (tag1 == 1 && tag2 == 0) {
        histos.fill(HIST("TGT_ALL_leg2"), phi, etaOrY, pt, weight);
      } else if (tag1 == 1 && tag2 == 1) {
        histos.fill(HIST("TGT_ALAL_leg2"), phi, etaOrY, pt, weight);
      }
      return;
    }

    if (leg == 2 && !isTarget) {

      // Raw REP map: used to produce CCDB weight.
      if (tag1 == 0 && tag2 == 0) {
        histos.fill(HIST("REP_LL_leg2"), phi, etaOrY, pt, weight);
      } else if (tag1 == 0 && tag2 == 1) {
        histos.fill(HIST("REP_LAL_leg2"), phi, etaOrY, pt, weight);
      } else if (tag1 == 1 && tag2 == 0) {
        histos.fill(HIST("REP_ALL_leg2"), phi, etaOrY, pt, weight);
      } else if (tag1 == 1 && tag2 == 1) {
        histos.fill(HIST("REP_ALAL_leg2"), phi, etaOrY, pt, weight);
      }
      // Correct weighted REP QA is filled in fillHistograms(), after the exact final weight is computed.
      return;
    }
  }
  template <typename LV>
  void fillFixedLegControlMap(int tag1, int tag2,
                              int repLeg,
                              bool isTarget,
                              LV const& fixedParticle,
                              float weight)
  {
    if (!fillHistConfig.fillFixedLegQAHistos) {
      return;
    }
    const double pt = fixedParticle.Pt();
    const double phi = RecoDecay::constrainAngle(fixedParticle.Phi(), 0.0F, harmonic);

    double etaOrY = fixedParticle.Eta();
    if (userapidity) {
      etaOrY = fixedParticle.Rapidity();
    }

    if (repLeg == 1) {
      // leg1 is replaced, fixed leg is original leg2
      if (isTarget) {
        if (tag1 == 0 && tag2 == 0) {
          histos.fill(HIST("TGT_FIX_LL_forRepLeg1"), phi, etaOrY, pt, weight);
        } else if (tag1 == 0 && tag2 == 1) {
          histos.fill(HIST("TGT_FIX_LAL_forRepLeg1"), phi, etaOrY, pt, weight);
        } else if (tag1 == 1 && tag2 == 0) {
          histos.fill(HIST("TGT_FIX_ALL_forRepLeg1"), phi, etaOrY, pt, weight);
        } else if (tag1 == 1 && tag2 == 1) {
          histos.fill(HIST("TGT_FIX_ALAL_forRepLeg1"), phi, etaOrY, pt, weight);
        }
      } else {
        if (tag1 == 0 && tag2 == 0) {
          histos.fill(HIST("SUC_FIX_LL_forRepLeg1"), phi, etaOrY, pt, weight);
        } else if (tag1 == 0 && tag2 == 1) {
          histos.fill(HIST("SUC_FIX_LAL_forRepLeg1"), phi, etaOrY, pt, weight);
        } else if (tag1 == 1 && tag2 == 0) {
          histos.fill(HIST("SUC_FIX_ALL_forRepLeg1"), phi, etaOrY, pt, weight);
        } else if (tag1 == 1 && tag2 == 1) {
          histos.fill(HIST("SUC_FIX_ALAL_forRepLeg1"), phi, etaOrY, pt, weight);
        }
      }
      return;
    }

    if (repLeg == 2) {
      // leg2 is replaced, fixed leg is original leg1
      if (isTarget) {
        if (tag1 == 0 && tag2 == 0) {
          histos.fill(HIST("TGT_FIX_LL_forRepLeg2"), phi, etaOrY, pt, weight);
        } else if (tag1 == 0 && tag2 == 1) {
          histos.fill(HIST("TGT_FIX_LAL_forRepLeg2"), phi, etaOrY, pt, weight);
        } else if (tag1 == 1 && tag2 == 0) {
          histos.fill(HIST("TGT_FIX_ALL_forRepLeg2"), phi, etaOrY, pt, weight);
        } else if (tag1 == 1 && tag2 == 1) {
          histos.fill(HIST("TGT_FIX_ALAL_forRepLeg2"), phi, etaOrY, pt, weight);
        }
      } else {
        if (tag1 == 0 && tag2 == 0) {
          histos.fill(HIST("SUC_FIX_LL_forRepLeg2"), phi, etaOrY, pt, weight);
        } else if (tag1 == 0 && tag2 == 1) {
          histos.fill(HIST("SUC_FIX_LAL_forRepLeg2"), phi, etaOrY, pt, weight);
        } else if (tag1 == 1 && tag2 == 0) {
          histos.fill(HIST("SUC_FIX_ALL_forRepLeg2"), phi, etaOrY, pt, weight);
        } else if (tag1 == 1 && tag2 == 1) {
          histos.fill(HIST("SUC_FIX_ALAL_forRepLeg2"), phi, etaOrY, pt, weight);
        }
      }
      return;
    }
  }
  // Processing Event Mixing
  SliceCache cache;
  using BinningType = ColumnBinningPolicy<aod::lambdaevent::Posz, aod::lambdaevent::Cent>;
  BinningType colBinning{{CfgVtxBins, CfgMultBins}, true};
  Preslice<aod::LambdaPairs> tracksPerCollisionV0 = aod::lambdapair::lambdaeventId;

  void processMEV3(EventCandidates const& collisions, AllTrackCandidates const& V0s)
  {
    auto nBins = colBinning.getAllBinsCount();
    std::vector<std::deque<std::pair<int, AllTrackCandidates>>> eventPools(nBins);

    for (const auto& collision1 : collisions) {
      const int bin = colBinning.getBin(std::make_tuple(collision1.posz(), collision1.cent()));
      if (bin < 0) {
        continue;
      }

      auto poolA = V0s.sliceBy(tracksPerCollisionV0, collision1.index());

      // if pool empty, push and continue
      if (eventPools[bin].empty()) {
        eventPools[bin].emplace_back(collision1.index(), std::move(poolA));
        if (static_cast<int>(eventPools[bin].size()) > nEvtMixing) {
          eventPools[bin].pop_front();
        }
        continue;
      }

      for (const auto& [t1, t2] : soa::combinations(o2::soa::CombinationsFullIndexPolicy(poolA, poolA))) {
        if (!selectionV0(t1) || !selectionV0(t2)) {
          continue;
        }
        if (t2.index() <= t1.index()) {
          continue;
        }
        if (hasSharedDaughters(t1, t2)) {
          continue;
        }
        const bool doMixLeg1 = (cfgMixLegMode.value == 0 || cfgMixLegMode.value == 2);
        const bool doMixLeg2 = (cfgMixLegMode.value == 1 || cfgMixLegMode.value == 2);

        struct PV {
          AllTrackCandidates* pool = nullptr;
          int nRepl1 = 0;
          int nRepl2 = 0;
        };

        std::vector<PV> usable;
        int totalRepl = 0;
        int totalRepl1 = 0;
        int totalRepl2 = 0;

        int mixes = 0;
        for (auto it = eventPools[bin].rbegin(); it != eventPools[bin].rend() && mixes < nEvtMixing; ++it, ++mixes) {
          const int collision2idx = it->first;
          auto& poolB = it->second;

          if (collision2idx == collision1.index()) {
            continue;
          }

          int nRepl1 = 0;
          int nRepl2 = 0;

          for (const auto& tX : poolB) {
            if (!selectionV0(tX)) {
              continue;
            }

            if (doMixLeg1) {
              // Single-track replacement: replace a candidate only by the same species.
              if (tX.v0Status() == t1.v0Status() && checkKinematics(t1, tX)) {
                ++nRepl1;
              }
            }

            if (doMixLeg2) {
              // Single-track replacement: replace a candidate only by the same species.
              if (tX.v0Status() == t2.v0Status() && checkKinematics(t2, tX)) {
                ++nRepl2;
              }
            }
          }

          if (nRepl1 > 0 || nRepl2 > 0) {
            usable.push_back(PV{.pool = &poolB, .nRepl1 = nRepl1, .nRepl2 = nRepl2});
            totalRepl += nRepl1 + nRepl2;
            totalRepl1 += nRepl1;
            totalRepl2 += nRepl2;
          }
        }

        if (totalRepl <= 0) {
          continue;
        }

        const float wBase = 1.0f / static_cast<float>(totalRepl);

        // Single-track replacement target must use the same branch normalization
        // as the actually used replacement candidates.  Per SE pair:
        //   sum REP_leg1 weights = totalRepl1 / totalRepl
        //   sum REP_leg2 weights = totalRepl2 / totalRepl
        // Therefore TGT leg1/leg2 are filled with the same weights.
        if (doMixLeg1 && totalRepl1 > 0) {
          fillReplacementControlMap(t1.v0Status(), t2.v0Status(), 1, true,
                                    ROOT::Math::PtEtaPhiMVector(t1.lambdaPt(), t1.lambdaEta(), t1.lambdaPhi(), t1.lambdaMass()),
                                    static_cast<float>(totalRepl1) * wBase);
          fillFixedLegControlMap(t1.v0Status(), t2.v0Status(), 1, true,
                                 ROOT::Math::PtEtaPhiMVector(t2.lambdaPt(), t2.lambdaEta(), t2.lambdaPhi(), t2.lambdaMass()),
                                 static_cast<float>(totalRepl1) * wBase);
        }
        if (doMixLeg2 && totalRepl2 > 0) {
          fillReplacementControlMap(t1.v0Status(), t2.v0Status(), 2, true,
                                    ROOT::Math::PtEtaPhiMVector(t2.lambdaPt(), t2.lambdaEta(), t2.lambdaPhi(), t2.lambdaMass()),
                                    static_cast<float>(totalRepl2) * wBase);
          fillFixedLegControlMap(t1.v0Status(), t2.v0Status(), 2, true,
                                 ROOT::Math::PtEtaPhiMVector(t1.lambdaPt(), t1.lambdaEta(), t1.lambdaPhi(), t1.lambdaMass()),
                                 static_cast<float>(totalRepl2) * wBase);
        }

        for (const auto& pv : usable) {
          const auto& poolB = *pv.pool;

          for (const auto& tX : poolB) {
            if (!selectionV0(tX)) {
              continue;
            }

            // -------- leg-1 replacement: (tX, t2)
            if (doMixLeg1) {
              if (tX.v0Status() == t1.v0Status() && checkKinematics(t1, tX)) {
                fillReplacementControlMap(tX.v0Status(), t2.v0Status(), 1, false,
                                          ROOT::Math::PtEtaPhiMVector(tX.lambdaPt(), tX.lambdaEta(), tX.lambdaPhi(), tX.lambdaMass()),
                                          wBase);
                auto protonVec1 = ROOT::Math::PtEtaPhiMVector(tX.protonPt(), tX.protonEta(), tX.protonPhi(),
                                                              o2::constants::physics::MassProton);
                auto lambdaVec1 = ROOT::Math::PtEtaPhiMVector(tX.lambdaPt(), tX.lambdaEta(), tX.lambdaPhi(),
                                                              tX.lambdaMass());
                auto protonVec2 = ROOT::Math::PtEtaPhiMVector(t2.protonPt(), t2.protonEta(), t2.protonPhi(),
                                                              o2::constants::physics::MassProton);
                auto lambdaVec2 = ROOT::Math::PtEtaPhiMVector(t2.lambdaPt(), t2.lambdaEta(), t2.lambdaPhi(),
                                                              t2.lambdaMass());

                const float dPhi = RecoDecay::constrainAngle(
                  RecoDecay::constrainAngle(lambdaVec1.Phi(), 0.0F, harmonic) -
                    RecoDecay::constrainAngle(lambdaVec2.Phi(), 0.0F, harmonic),
                  -TMath::Pi(), harmonicDphi);

                if (fillHistConfig.fillBasicQAHistos) {
                  histos.fill(HIST("deltaPhiMix"), dPhi, wBase);
                }
                fillHistograms(tX.v0Status(), t2.v0Status(),
                               lambdaVec1, lambdaVec2, protonVec1, protonVec2,
                               1, wBase, 1);
              }
            }

            // -------- leg-2 replacement: (t1, tX)
            if (doMixLeg2) {
              if (tX.v0Status() == t2.v0Status() && checkKinematics(t2, tX)) {
                fillReplacementControlMap(t1.v0Status(), tX.v0Status(), 2, false,
                                          ROOT::Math::PtEtaPhiMVector(tX.lambdaPt(), tX.lambdaEta(), tX.lambdaPhi(), tX.lambdaMass()),
                                          wBase);
                auto protonVec1 = ROOT::Math::PtEtaPhiMVector(t1.protonPt(), t1.protonEta(), t1.protonPhi(),
                                                              o2::constants::physics::MassProton);
                auto lambdaVec1 = ROOT::Math::PtEtaPhiMVector(t1.lambdaPt(), t1.lambdaEta(), t1.lambdaPhi(),
                                                              t1.lambdaMass());
                auto protonVec2 = ROOT::Math::PtEtaPhiMVector(tX.protonPt(), tX.protonEta(), tX.protonPhi(),
                                                              o2::constants::physics::MassProton);
                auto lambdaVec2 = ROOT::Math::PtEtaPhiMVector(tX.lambdaPt(), tX.lambdaEta(), tX.lambdaPhi(),
                                                              tX.lambdaMass());

                const float dPhi = RecoDecay::constrainAngle(
                  RecoDecay::constrainAngle(lambdaVec1.Phi(), 0.0F, harmonic) -
                    RecoDecay::constrainAngle(lambdaVec2.Phi(), 0.0F, harmonic),
                  -TMath::Pi(), harmonicDphi);

                if (fillHistConfig.fillBasicQAHistos) {
                  histos.fill(HIST("deltaPhiMix"), dPhi, wBase);
                }
                fillHistograms(t1.v0Status(), tX.v0Status(),
                               lambdaVec1, lambdaVec2, protonVec1, protonVec2,
                               1, wBase, 2);
              }
            }
          }
        }
      }

      // push current event into pool
      auto sliced = V0s.sliceBy(tracksPerCollisionV0, collision1.index());
      eventPools[bin].emplace_back(collision1.index(), std::move(sliced));
      if (static_cast<int>(eventPools[bin].size()) > nEvtMixing) {
        eventPools[bin].pop_front();
      }
    }
  }
  PROCESS_SWITCH(lambdaspincorrderived, processMEV3, "Process data ME (first-leg, pair-3D maps)", false);

  static constexpr int N_STATUS = 2; // v0Status ∈ {0,1}
  struct MatchRef {
    int64_t collisionIdx;
    int64_t rowIndex;
  };

  static inline void limitMatchesToNEvents(std::vector<MatchRef>& matches, int nMixEvents)
  {
    if (nMixEvents <= 0 || matches.empty()) {
      return;
    }
    std::vector<MatchRef> kept;
    kept.reserve(matches.size());

    std::unordered_set<int64_t> usedEvents;
    usedEvents.reserve(nMixEvents * 2);

    for (const auto& m : matches) {
      if (usedEvents.count(m.collisionIdx) || static_cast<int>(usedEvents.size()) < nMixEvents) {
        kept.push_back(m);
        usedEvents.insert(m.collisionIdx);
      }
    }
    matches.swap(kept);
  }

  struct MixBinnerR {
    float ptMin, ptMax, ptStep;
    float etaMin, etaMax, etaStep;
    float phiMin{0.f}, phiMax, phiStep;

    float mMin, mMax, mStep{0.f};
    int nM_;

    std::vector<double> rEdges;
    int nR_{0};

    int nPt_{0}, nEta_{0}, nPhi_{0};

    MixBinnerR(float ptMin_, float ptMax_, float ptStep_,
               float etaAbsMax, float etaStep_,
               float phiStep_,
               float mMin_, float mMax_, int nMassBins_,
               std::vector<double> rEdges_)
      : ptMin(ptMin_),
        ptMax(ptMax_),
        ptStep(ptStep_),
        etaMin(-etaAbsMax),
        etaMax(+etaAbsMax),
        etaStep(etaStep_),

        phiMax(static_cast<float>(2.0 * TMath::Pi())),
        phiStep(phiStep_),
        mMin(mMin_),
        mMax(mMax_),

        nM_(std::max(1, nMassBins_)),
        rEdges(std::move(rEdges_))

    {
      ptStep = (ptStep > 0.f ? ptStep : 0.1f);
      etaStep = (etaStep > 0.f ? etaStep : 0.1f);
      phiStep = (phiStep > 0.f ? phiStep : 0.1f);

      if (!(mMax > mMin)) {
        mMin = 1.09f;
        mMax = 1.14f;
      }
      mStep = (mMax - mMin) / static_cast<float>(nM_);
      if (!(mStep > 0.f)) {
        nM_ = 5;
        mMin = 1.09f;
        mMax = 1.14f;
        mStep = (mMax - mMin) / static_cast<float>(nM_);
      }

      if (rEdges.size() < 2) {
        rEdges = {3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0};
      }
      nR_ = static_cast<int>(rEdges.size()) - 1;

      nPt_ = std::max(1, static_cast<int>(std::floor((ptMax - ptMin) / ptStep + 0.5f)));
      nEta_ = std::max(1, static_cast<int>(std::floor((etaMax - etaMin) / etaStep + 0.5f)));
      nPhi_ = std::max(1, static_cast<int>(std::ceil((phiMax - phiMin) / phiStep)));
    }

    inline int nPt() const { return nPt_; }
    inline int nEta() const { return nEta_; }
    inline int nPhi() const { return nPhi_; }
    inline int nM() const { return nM_; }
    inline int nR() const { return nR_; }

    inline int binFromValue(float v, float vmin, float step, int nBins) const
    {
      if (!std::isfinite(v) || !std::isfinite(vmin) || !std::isfinite(step) || step <= 0.f || nBins <= 0) {
        return -1;
      }
      const float x = (v - vmin) / step;
      int b = static_cast<int>(std::floor(x + 1e-6f));
      if (b < 0) {
        return -1;
      }
      if (b >= nBins) {
        b = nBins - 1;
      }
      return b;
    }

    inline int ptBin(float pt) const { return binFromValue(pt, ptMin, ptStep, nPt_); }
    inline int etaBin(float eta) const { return binFromValue(eta, etaMin, etaStep, nEta_); }
    inline int phiBin(float phi) const { return binFromValue(phi, phiMin, phiStep, nPhi_); }
    inline int radiusBin(float r) const
    {
      if (!std::isfinite(r) || nR_ <= 0) {
        return -1;
      }
      if (r < rEdges.front() || r >= rEdges.back()) {
        return -1;
      }
      auto it = std::upper_bound(rEdges.begin(), rEdges.end(), static_cast<double>(r));
      return static_cast<int>(it - rEdges.begin()) - 1;
    }
  };

  struct BufferCandR {
    int64_t collisionIdx;
    int64_t rowIndex;
    uint8_t v0Status;
    uint16_t ptBin, etaBin, phiBin, mBin, rBin;
  };

  struct StoredV6Candidate {
    int64_t collisionIdx = -1;
    int64_t globalIdx = -1;
    int status = -1;
    bool isDouble = false;
    float cospa = 0.f;
    float radius = 0.f;
    float dcaPos = 0.f;
    float dcaNeg = 0.f;
    float dcaDau = 0.f;
    float lPt = 0.f;
    float lEta = 0.f;
    float lPhi = 0.f;
    float lMass = 0.f;
    float pPt = 0.f;
    float pEta = 0.f;
    float pPhi = 0.f;
    int64_t pIndex = -1;
    int64_t piIndex = -1;

    int v0Status() const { return status; }
    bool doubleStatus() const { return isDouble; }
    float v0Cospa() const { return cospa; }
    float v0Radius() const { return radius; }
    float dcaPositive() const { return dcaPos; }
    float dcaNegative() const { return dcaNeg; }
    float dcaBetweenDaughter() const { return dcaDau; }
    float lambdaPt() const { return lPt; }
    float lambdaEta() const { return lEta; }
    float lambdaPhi() const { return lPhi; }
    float lambdaMass() const { return lMass; }
    float protonPt() const { return pPt; }
    float protonEta() const { return pEta; }
    float protonPhi() const { return pPhi; }
    int64_t protonIndex() const { return pIndex; }
    int64_t pionIndex() const { return piIndex; }
    int64_t globalIndex() const { return globalIdx; }
  };

  struct PendingV6Branch {
    StoredV6Candidate target;
    StoredV6Candidate fixed;
    int colBin = -1;
    int replacedLeg = 1;
    int age = 0;
    uint64_t seed = 0;
  };

  template <typename T>
  StoredV6Candidate storeV6Candidate(T const& t, int64_t collisionIdx) const
  {
    return {collisionIdx, static_cast<int64_t>(t.globalIndex()), static_cast<int>(t.v0Status()), static_cast<bool>(t.doubleStatus()),
            t.v0Cospa(), t.v0Radius(), t.dcaPositive(), t.dcaNegative(), t.dcaBetweenDaughter(),
            t.lambdaPt(), t.lambdaEta(), t.lambdaPhi(), t.lambdaMass(),
            t.protonPt(), t.protonEta(), t.protonPhi(),
            static_cast<int64_t>(t.protonIndex()), static_cast<int64_t>(t.pionIndex())};
  }

  template <typename TRep, typename TFixed>
  void fillV6MixedBranch(TRep const& replacement, TFixed const& fixed, int replacedLeg, float controlWeight, float mixWeight)
  {
    const auto repProton = ROOT::Math::PtEtaPhiMVector(replacement.protonPt(), replacement.protonEta(), replacement.protonPhi(), o2::constants::physics::MassProton);
    const auto repLambda = ROOT::Math::PtEtaPhiMVector(replacement.lambdaPt(), replacement.lambdaEta(), replacement.lambdaPhi(), replacement.lambdaMass());
    const auto fixedProton = ROOT::Math::PtEtaPhiMVector(fixed.protonPt(), fixed.protonEta(), fixed.protonPhi(), o2::constants::physics::MassProton);
    const auto fixedLambda = ROOT::Math::PtEtaPhiMVector(fixed.lambdaPt(), fixed.lambdaEta(), fixed.lambdaPhi(), fixed.lambdaMass());
    const int repStatus = replacement.v0Status();
    const int fixedStatus = fixed.v0Status();

    if (replacedLeg == 1) {
      fillReplacementControlMap(repStatus, fixedStatus, 1, false, repLambda, controlWeight);
      fillFixedLegControlMap(repStatus, fixedStatus, 1, false, fixedLambda, controlWeight);
      if ((repStatus == 0 && fixedStatus == 1) || (repStatus == 1 && fixedStatus == 0)) {
        if (fillHistConfig.fillBasicQAHistos) {
          histos.fill(HIST("deltaPhiMix"), deltaPhiMinusPiToPi(static_cast<float>(repLambda.Phi()), static_cast<float>(fixedLambda.Phi())), mixWeight);
        }
      }
      if (repStatus == 0 && fixedStatus == 1) {
        fillHistograms(0, 1, repLambda, fixedLambda, repProton, fixedProton, 1, mixWeight, 1, 1);
      } else if (repStatus == 1 && fixedStatus == 0) {
        fillHistograms(1, 0, repLambda, fixedLambda, repProton, fixedProton, 1, mixWeight, 1, 1);
      } else {
        fillHistograms(repStatus, fixedStatus, repLambda, fixedLambda, repProton, fixedProton, 1, mixWeight, 1, 1);
      }
      return;
    }

    fillReplacementControlMap(fixedStatus, repStatus, 2, false, repLambda, controlWeight);
    fillFixedLegControlMap(fixedStatus, repStatus, 2, false, fixedLambda, controlWeight);
    if (fillHistConfig.fillBasicQAHistos) {
      histos.fill(HIST("deltaPhiMix"), deltaPhiMinusPiToPi(static_cast<float>(fixedLambda.Phi()), static_cast<float>(repLambda.Phi())), mixWeight);
    }
    if (fixedStatus == 0 && repStatus == 1) {
      fillHistograms(0, 1, fixedLambda, repLambda, fixedProton, repProton, 1, mixWeight, 2, 2);
    } else if (fixedStatus == 1 && repStatus == 0) {
      fillHistograms(1, 0, fixedLambda, repLambda, fixedProton, repProton, 1, mixWeight, 2, 2);
    } else {
      fillHistograms(fixedStatus, repStatus, fixedLambda, repLambda, fixedProton, repProton, 1, mixWeight, 2, 2);
    }
  }

  struct StoredV6CandidateMC {
    int64_t globalIdx = -1;
    int status = -1;
    bool isDouble = false;
    float cospa = 0.f;
    float radius = 0.f;
    float dcaPos = 0.f;
    float dcaNeg = 0.f;
    float dcaDau = 0.f;
    float lPt = 0.f;
    float lEta = 0.f;
    float lPhi = 0.f;
    float lMass = 0.f;
    float pPt = 0.f;
    float pEta = 0.f;
    float pPhi = 0.f;
    int64_t pIndex = -1;
    int64_t piIndex = -1;

    int v0Statusmc() const { return status; }
    bool doubleStatusmc() const { return isDouble; }
    float v0Cospamc() const { return cospa; }
    float v0Radiusmc() const { return radius; }
    float dcaPositivemc() const { return dcaPos; }
    float dcaNegativemc() const { return dcaNeg; }
    float dcaBetweenDaughtermc() const { return dcaDau; }
    float lambdaPtmc() const { return lPt; }
    float lambdaEtamc() const { return lEta; }
    float lambdaPhimc() const { return lPhi; }
    float lambdaMassmc() const { return lMass; }
    float protonPtmc() const { return pPt; }
    float protonEtamc() const { return pEta; }
    float protonPhimc() const { return pPhi; }
    int64_t protonIndexmc() const { return pIndex; }
    int64_t pionIndexmc() const { return piIndex; }
    int64_t globalIndex() const { return globalIdx; }
  };

  struct PendingV6BranchMC {
    StoredV6CandidateMC target;
    StoredV6CandidateMC fixed;
    int colBin = -1;
    int replacedLeg = 1;
    int age = 0;
    uint64_t seed = 0;
  };

  struct V6PendingState {
    std::deque<PendingV6Branch> data;
    std::deque<PendingV6BranchMC> mc;
  };

  V6PendingState v6Pending;

  template <typename T>
  StoredV6CandidateMC storeV6CandidateMC(T const& t) const
  {
    return {static_cast<int64_t>(t.globalIndex()), mcacc::v0Status(t), mcacc::doubleStatus(t),
            mcacc::v0CosPA(t), mcacc::v0Radius(t), mcacc::dcaPos(t), mcacc::dcaNeg(t), mcacc::dcaDau(t),
            mcacc::lamPt(t), mcacc::lamEta(t), mcacc::lamPhi(t), mcacc::lamMass(t),
            mcacc::prPt(t), mcacc::prEta(t), mcacc::prPhi(t),
            static_cast<int64_t>(mcacc::prIdx(t)), static_cast<int64_t>(mcacc::piIdx(t))};
  }

  template <typename TRep, typename TFixed>
  void fillV6MixedBranchMC(TRep const& replacement, TFixed const& fixed, int replacedLeg, float controlWeight, float mixWeight)
  {
    const auto repProton = ROOT::Math::PtEtaPhiMVector(mcacc::prPt(replacement), mcacc::prEta(replacement), mcacc::prPhi(replacement), o2::constants::physics::MassProton);
    const auto repLambda = ROOT::Math::PtEtaPhiMVector(mcacc::lamPt(replacement), mcacc::lamEta(replacement), mcacc::lamPhi(replacement), mcacc::lamMass(replacement));
    const auto fixedProton = ROOT::Math::PtEtaPhiMVector(mcacc::prPt(fixed), mcacc::prEta(fixed), mcacc::prPhi(fixed), o2::constants::physics::MassProton);
    const auto fixedLambda = ROOT::Math::PtEtaPhiMVector(mcacc::lamPt(fixed), mcacc::lamEta(fixed), mcacc::lamPhi(fixed), mcacc::lamMass(fixed));
    const int repStatus = mcacc::v0Status(replacement);
    const int fixedStatus = mcacc::v0Status(fixed);

    if (replacedLeg == 1) {
      fillReplacementControlMap(repStatus, fixedStatus, 1, false, repLambda, controlWeight);
      fillFixedLegControlMap(repStatus, fixedStatus, 1, false, fixedLambda, controlWeight);
      if (fillHistConfig.fillBasicQAHistos) {
        histos.fill(HIST("deltaPhiMix"), deltaPhiMinusPiToPi(static_cast<float>(repLambda.Phi()), static_cast<float>(fixedLambda.Phi())), mixWeight);
      }
      if (repStatus == 0 && fixedStatus == 1) {
        fillHistograms(0, 1, repLambda, fixedLambda, repProton, fixedProton, 1, mixWeight, 1, 1);
      } else if (repStatus == 1 && fixedStatus == 0) {
        fillHistograms(0, 1, fixedLambda, repLambda, fixedProton, repProton, 1, mixWeight, 2, 1);
      } else {
        fillHistograms(repStatus, fixedStatus, repLambda, fixedLambda, repProton, fixedProton, 1, mixWeight, 1, 1);
      }
      return;
    }

    fillReplacementControlMap(fixedStatus, repStatus, 2, false, repLambda, controlWeight);
    fillFixedLegControlMap(fixedStatus, repStatus, 2, false, fixedLambda, controlWeight);
    if (fillHistConfig.fillBasicQAHistos) {
      histos.fill(HIST("deltaPhiMix"), deltaPhiMinusPiToPi(static_cast<float>(fixedLambda.Phi()), static_cast<float>(repLambda.Phi())), mixWeight);
    }
    if (fixedStatus == 0 && repStatus == 1) {
      fillHistograms(0, 1, fixedLambda, repLambda, fixedProton, repProton, 1, mixWeight, 2, 2);
    } else if (fixedStatus == 1 && repStatus == 0) {
      fillHistograms(0, 1, repLambda, fixedLambda, repProton, fixedProton, 1, mixWeight, 1, 2);
    } else {
      fillHistograms(fixedStatus, repStatus, fixedLambda, repLambda, fixedProton, repProton, 1, mixWeight, 2, 2);
    }
  }

  static inline size_t linearKeyR(int colBin, int statBin,
                                  int ptBin, int etaBin, int phiBin, int mBin, int rBin,
                                  int nStatus, int nPt, int nEta, int nPhi, int nM, int nR)
  {
    return (((((((static_cast<size_t>(colBin) * nStatus + statBin) * nPt + ptBin) * nEta + etaBin) * nPhi + phiBin) * nM + mBin) * nR + rBin));
  }

  // -------------------------------------
  // 2) MC-only selection + kinematics cuts
  // -------------------------------------
  template <typename T>
  bool selectionV0MC(T const& candidate)
  {
    auto particle = ROOT::Math::PtEtaPhiMVector(mcacc::lamPt(candidate),
                                                mcacc::lamEta(candidate),
                                                mcacc::lamPhi(candidate),
                                                mcacc::lamMass(candidate));
    if (std::abs(particle.Rapidity()) > rapidity || std::abs(particle.Eta()) > v0eta) {
      return false;
    }
    if (mcacc::lamMass(candidate) < MassMin || mcacc::lamMass(candidate) > MassMax) {
      return false;
    }
    if (mcacc::v0CosPA(candidate) < v0Configurations.cosPA) {
      return false;
    }
    if (fillHistConfig.checkDoubleStatus && mcacc::doubleStatus(candidate)) {
      return false;
    }
    if (mcacc::v0Radius(candidate) > v0Configurations.radiusMax) {
      return false;
    }
    if (mcacc::v0Radius(candidate) < v0Configurations.radiusMin) {
      return false;
    }
    if (mcacc::dcaDau(candidate) > v0Configurations.dcaDaughters) {
      return false;
    }

    if (mcacc::dcaV0ToPVMC(candidate) > v0Configurations.dcaV0ToPV) {
      return false;
    }

    if (mcacc::v0Status(candidate) == 0 && (std::abs(mcacc::dcaPos(candidate)) < v0Configurations.dcaProton || std::abs(mcacc::dcaNeg(candidate)) < v0Configurations.dcaPion)) {
      return false;
    }
    if (mcacc::v0Status(candidate) == 1 && (std::abs(mcacc::dcaPos(candidate)) < v0Configurations.dcaPion || std::abs(mcacc::dcaNeg(candidate)) < v0Configurations.dcaProton)) {
      return false;
    }
    if (mcacc::lamPt(candidate) < ptMin) {
      return false;
    }
    if (mcacc::lamPt(candidate) > ptMax) {
      return false;
    }
    return true;
  }

  template <typename T1, typename T2>
  bool checkKinematicsMC(T1 const& candidate1, T2 const& candidate2)
  {
    // keep same species/status
    if (mcacc::v0Status(candidate1) != mcacc::v0Status(candidate2)) {
      return false;
    }

    // pT window
    if (std::abs(mcacc::lamPt(candidate1) - mcacc::lamPt(candidate2)) > ptMix) {
      return false;
    }

    // eta or rapidity window (etaMix used as Δη or Δy)
    if (!userapidity) {
      if (std::abs(mcacc::lamEta(candidate1) - mcacc::lamEta(candidate2)) > etaMix) {
        return false;
      }
    } else {
      const auto l1 = ROOT::Math::PtEtaPhiMVector(mcacc::lamPt(candidate1), mcacc::lamEta(candidate1),
                                                  mcacc::lamPhi(candidate1), mcacc::lamMass(candidate1));
      const auto l2 = ROOT::Math::PtEtaPhiMVector(mcacc::lamPt(candidate2), mcacc::lamEta(candidate2),
                                                  mcacc::lamPhi(candidate2), mcacc::lamMass(candidate2));
      if (std::abs(l1.Rapidity() - l2.Rapidity()) > etaMix) {
        return false;
      }
    }

    // delta-phi window (wrapped)
    const float dphi = deltaPhiMinusPiToPi(static_cast<float>(mcacc::lamPhi(candidate1)),
                                           static_cast<float>(mcacc::lamPhi(candidate2)));
    if (std::abs(dphi) > phiMix) {
      return false;
    }

    // mass window (optional but consistent with data)
    if (std::abs(mcacc::lamMass(candidate1) - mcacc::lamMass(candidate2)) > massMix) {
      return false;
    }

    return true;
  }

  // -----------------------------------------
  // 3) MC filter + aliases (distinct from data)
  // -----------------------------------------
  Filter centralityFilterMC = (nabs(aod::lambdaeventmc::centmc) < centMax && nabs(aod::lambdaeventmc::centmc) > centMin);

  using EventCandidatesMC = soa::Filtered<aod::LambdaEventmcs>;
  using AllTrackCandidatesMC = aod::LambdaPairmcs;

  // IMPORTANT: MC preslice uses the MC event index column
  Preslice<aod::LambdaPairmcs> tracksPerCollisionV0mc = aod::lambdapairmc::lambdaeventmcId;

  // -----------------------------------------
  // 4) MC Same-event processing (like processData)
  // -----------------------------------------
  void processMC(EventCandidatesMC::iterator const& collision, AllTrackCandidatesMC const& V0sMC)
  {
    const float centrality = mcacc::cent(collision);

    for (const auto& v0 : V0sMC) {
      if (!selectionV0MC(v0)) {
        continue;
      }
      if (fillHistConfig.fillBasicQAHistos) {
        histos.fill(HIST("hPtRadiusV0"), mcacc::lamPt(v0), mcacc::v0Radius(v0));
      }
      if (fillHistConfig.fillBasicQAHistos) {
        histos.fill(HIST("ptCent"), mcacc::lamPt(v0), centrality);
      }
      if (fillHistConfig.fillBasicQAHistos) {
        histos.fill(HIST("etaCent"), mcacc::lamEta(v0), centrality);
      }

      proton = ROOT::Math::PtEtaPhiMVector(mcacc::prPt(v0), mcacc::prEta(v0), mcacc::prPhi(v0),
                                           o2::constants::physics::MassProton);
      lambda = ROOT::Math::PtEtaPhiMVector(mcacc::lamPt(v0), mcacc::lamEta(v0), mcacc::lamPhi(v0),
                                           mcacc::lamMass(v0));
      if (mcacc::v0Status(v0) == 0) {
        histos.fill(HIST("hEtaPhiLambdaRaw"), lambda.Phi(), lambda.Eta(), getNUAWeight(0, lambda.Phi(), lambda.Eta()));
      } else {
        histos.fill(HIST("hEtaPhiAntiLambdaRaw"), lambda.Phi(), lambda.Eta(), getNUAWeight(1, lambda.Phi(), lambda.Eta()));
      }

      for (const auto& v02 : V0sMC) {
        if (v02.index() <= v0.index()) {
          continue;
        }
        if (!selectionV0MC(v02)) {
          continue;
        }
        if (hasSharedDaughtersMC(v0, v02)) {
          continue;
        }
        proton2 = ROOT::Math::PtEtaPhiMVector(mcacc::prPt(v02), mcacc::prEta(v02), mcacc::prPhi(v02),
                                              o2::constants::physics::MassProton);
        lambda2 = ROOT::Math::PtEtaPhiMVector(mcacc::lamPt(v02), mcacc::lamEta(v02), mcacc::lamPhi(v02),
                                              mcacc::lamMass(v02));

        histos.fill(HIST("deltaPhiSame"),
                    RecoDecay::constrainAngle(mcacc::lamPhi(v0) - mcacc::lamPhi(v02),
                                              -TMath::Pi(), harmonicDphi));

        const int s1 = mcacc::v0Status(v0);
        const int s2 = mcacc::v0Status(v02);

        if (s1 == 0 && s2 == 0) {
          fillHistograms(0, 0, lambda, lambda2, proton, proton2, 0, 1.0f);
        } else if (s1 == 0 && s2 == 1) {
          fillHistograms(0, 1, lambda, lambda2, proton, proton2, 0, 1.0f);
        } else if (s1 == 1 && s2 == 0) {
          fillHistograms(0, 1, lambda2, lambda, proton2, proton, 0, 1.0f);
        } else if (s1 == 1 && s2 == 1) {
          fillHistograms(1, 1, lambda, lambda2, proton, proton2, 0, 1.0f);
        }
      }
    }
  }
  PROCESS_SWITCH(lambdaspincorrderived, processMC, "Process MC (SE)", false);

  static inline float phi0To2Pi(float phi)
  {
    // harmonic=1, min=0 => [0, 2pi)
    return RecoDecay::constrainAngle(phi, 0.0f, 1);
  }

  static inline float deltaPhiMinusPiToPi(float phiA, float phiB)
  {
    // returns in [-pi, pi)
    const float d = phi0To2Pi(phiA) - phi0To2Pi(phiB);
    return RecoDecay::constrainAngle(d, -TMath::Pi(), 1);
  }

  static inline float absDeltaPhi(float phiA, float phiB)
  {
    return std::abs(deltaPhiMinusPiToPi(phiA, phiB));
  }

  // symmetric neighbors for phi with periodic wrap at 0/2pi
  static inline void collectNeighborBinsPhi(int b, int nPhi, int nNeighbor, std::vector<int>& out)
  {
    out.clear();
    if (nPhi <= 0 || b < 0 || b >= nPhi) {
      return;
    }

    if (2 * nNeighbor + 1 >= nPhi) {
      out.reserve(nPhi);
      for (int bb = 0; bb < nPhi; ++bb) {
        out.push_back(bb);
      }
      return;
    }

    out.reserve(2 * nNeighbor + 1);
    for (int d = -nNeighbor; d <= nNeighbor; ++d) {
      int bb = (b + d) % nPhi;
      if (bb < 0) {
        bb += nPhi;
      }
      out.push_back(bb);
    }

    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
  }

  static inline void collectNeighborBinsClamp(int b, int nBins, int nNeighbor, std::vector<int>& out)
  {
    out.clear();
    out.reserve(2 * nNeighbor + 1);
    for (int d = -nNeighbor; d <= nNeighbor; ++d) {
      const int bb = b + d;
      if (bb >= 0 && bb < nBins) {
        out.push_back(bb);
      }
    }
  }
  static inline void collectNeighborBinsMass(int b, int nBins, int nNeighbor, std::vector<int>& out)
  {
    out.clear();
    out.reserve(2 * nNeighbor + 1);

    for (int d = -nNeighbor; d <= nNeighbor; ++d) {
      const int bb = b + d;
      if (bb >= 0 && bb < nBins) {
        out.push_back(bb);
      }
    }

    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
  }

  static inline int getMassRegionFromEdges(float m, const std::vector<float>& edges)
  {
    if (edges.size() != 4) {
      return -1;
    }

    if (m >= edges[0] && m < edges[1]) {
      return 0; // low sideband
    }
    if (m >= edges[1] && m < edges[2]) {
      return 1; // signal
    }
    if (m >= edges[2] && m < edges[3]) {
      return 2; // high sideband
    }

    return -1;
  }
  static inline int getMassMixClassFromEdges(float m, const std::vector<float>& edges)
  {
    // no mass separation
    if (edges.size() == 2) {
      if (m >= edges[0] && m < edges[1]) {
        return 0;
      }
      return -1;
    }

    // 3 regions: SB low, signal, SB high
    if (edges.size() == 4) {
      if (m >= edges[0] && m < edges[1]) {
        return 0; // low sideband
      }
      if (m >= edges[1] && m < edges[2]) {
        return 1; // signal
      }
      if (m >= edges[2] && m < edges[3]) {
        return 0; // high sideband merged with low sideband
      }
      return -1;
    }

    return -1;
  }
  static inline uint64_t splitmix64(uint64_t x)
  {
    // simple deterministic hash for reproducible shuffling
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
  }

  void processMEV6(EventCandidates const& collisions, AllTrackCandidates const& V0s)
  {
    MixBinnerR mb{
      ptMin.value,
      ptMax.value,
      ptMix.value,
      v0Configurations.v0etaMixBuffer.value,
      etaMix.value,
      phiMix.value,
      MassMin.value,
      MassMax.value,
      cfgV5MassBins.value,
      cfgMixRadiusParam.cfgMixRadiusBins.value};

    const int nCol = colBinning.getAllBinsCount();
    const int nStat = N_STATUS;
    const int nPt = mb.nPt();
    const int nEta = mb.nEta();
    const int nPhi = mb.nPhi();
    const int nM = mb.nM();
    const int nR = mb.nR();

    const size_t nKeys = static_cast<size_t>(nCol) * nStat * nPt * nEta * nPhi * nM * nR;
    std::vector<std::vector<BufferCandR>> buffer(nKeys);

    // -------- PASS 1: fill buffer --------
    for (auto const& col : collisions) {
      const int colBin = colBinning.getBin(std::make_tuple(col.posz(), col.cent()));
      if (colBin < 0) {
        continue;
      }

      auto slice = V0s.sliceBy(tracksPerCollisionV0, col.index());

      for (auto const& t : slice) {
        if (!selectionV0(t)) {
          continue;
        }

        const int status = static_cast<int>(t.v0Status());
        if (status < 0 || status >= nStat) {
          continue;
        }

        const int ptB = mb.ptBin(t.lambdaPt());

        int etaB = mb.etaBin(t.lambdaEta());
        if (userapidity) {
          const auto lv = ROOT::Math::PtEtaPhiMVector(t.lambdaPt(), t.lambdaEta(), t.lambdaPhi(), t.lambdaMass());
          etaB = mb.etaBin(lv.Rapidity());
        }

        const int phiB = mb.phiBin(RecoDecay::constrainAngle(t.lambdaPhi(), 0.0, harmonic));
        const int mB = getMassMixClassFromEdges(t.lambdaMass(), massMixEdges.value);
        const int rB = mb.radiusBin(t.v0Radius());

        if (ptB < 0 || etaB < 0 || phiB < 0 || mB < 0 || rB < 0) {
          continue;
        }

        const size_t key = linearKeyR(colBin, status, ptB, etaB, phiB, mB, rB,
                                      nStat, nPt, nEta, nPhi, nM, nR);

        buffer[key].push_back(BufferCandR{
          .collisionIdx = col.index(),
          .rowIndex = t.globalIndex(),
          .v0Status = static_cast<uint8_t>(status),
          .ptBin = static_cast<uint16_t>(ptB),
          .etaBin = static_cast<uint16_t>(etaB),
          .phiBin = static_cast<uint16_t>(phiB),
          .mBin = static_cast<uint16_t>(mB),
          .rBin = static_cast<uint16_t>(rB)});
      }
    }

    const int nN_pt = std::max(0, cfgV5NeighborPt.value);
    const int nN_eta = std::max(0, cfgV5NeighborEta.value);
    const int nN_phi = std::max(0, cfgV5NeighborPhi.value);

    std::vector<int> ptBins, etaBins, phiBins;
    std::vector<MatchRef> matches1, matches2;
    matches1.reserve(256);
    matches2.reserve(256);

    auto collectMatchesForReplacedLeg = [&](auto const& tRep, auto const& tKeep, int colBin, int64_t curColIdx, std::vector<MatchRef>& matches) {
      matches.clear();

      const int status = static_cast<int>(tRep.v0Status());
      if (status < 0 || status >= nStat) {
        return;
      }

      const int ptB = mb.ptBin(tRep.lambdaPt());

      int etaB = mb.etaBin(tRep.lambdaEta());
      if (userapidity) {
        const auto lv = ROOT::Math::PtEtaPhiMVector(tRep.lambdaPt(), tRep.lambdaEta(), tRep.lambdaPhi(), tRep.lambdaMass());
        etaB = mb.etaBin(lv.Rapidity());
      }

      const int phiB = mb.phiBin(RecoDecay::constrainAngle(tRep.lambdaPhi(), 0.0, harmonic));
      const int mB = getMassMixClassFromEdges(tRep.lambdaMass(), massMixEdges.value);
      const int rB = mb.radiusBin(tRep.v0Radius());

      if (ptB < 0 || etaB < 0 || phiB < 0 || mB < 0 || rB < 0) {
        return;
      }
      auto collectFromBins = [&](const std::vector<int>& ptUseBins,
                                 const std::vector<int>& etaUseBins,
                                 const std::vector<int>& phiUseBins) {
        for (const auto& ptUse : ptUseBins) {
          for (const auto& etaUse : etaUseBins) {
            for (const auto& phiUse : phiUseBins) {
              const auto& vec = buffer[linearKeyR(colBin, status, ptUse, etaUse, phiUse, mB, rB,
                                                  nStat, nPt, nEta, nPhi, nM, nR)];

              for (auto const& bc : vec) {
                if (bc.collisionIdx == curColIdx) {
                  continue;
                }

                auto tX = V0s.iteratorAt(static_cast<uint64_t>(bc.rowIndex));

                if (!selectionV0(tX)) {
                  continue;
                }
                if (!checkKinematics(tRep, tX)) {
                  continue;
                }

                if (tX.globalIndex() == tRep.globalIndex()) {
                  continue;
                }
                if (tX.globalIndex() == tKeep.globalIndex()) {
                  continue;
                }

                if (hasSharedDaughters(tX, tKeep)) {
                  continue;
                }
                if (hasSharedDaughters(tX, tRep)) {
                  continue;
                }

                matches.push_back(MatchRef{.collisionIdx = bc.collisionIdx, .rowIndex = bc.rowIndex});
              }
            }
          }
        }
      };

      matches.clear();

      // 1) exact bin first
      ptBins.clear();
      etaBins.clear();
      phiBins.clear();

      ptBins.push_back(ptB);
      etaBins.push_back(etaB);
      phiBins.push_back(phiB);

      collectFromBins(ptBins, etaBins, phiBins);

      // 2) if exact bin gives fewer than required matches, also search neighbors
      const int targetMatches = (cfgV5MaxMatches.value > 0) ? cfgV5MaxMatches.value : 1;

      if (static_cast<int>(matches.size()) < targetMatches) {
        std::vector<int> ptBinsN, etaBinsN, phiBinsN;
        collectNeighborBinsClamp(ptB, nPt, nN_pt, ptBinsN);
        collectNeighborBinsClamp(etaB, nEta, nN_eta, etaBinsN);
        collectNeighborBinsPhi(phiB, nPhi, nN_phi, phiBinsN);

        for (const auto& ptUse : ptBinsN) {
          for (const auto& etaUse : etaBinsN) {
            for (const auto& phiUse : phiBinsN) {
              if (ptUse == ptB && etaUse == etaB && phiUse == phiB) {
                continue;
              }

              const auto& vec = buffer[linearKeyR(colBin, status, ptUse, etaUse, phiUse, mB, rB,
                                                  nStat, nPt, nEta, nPhi, nM, nR)];

              for (auto const& bc : vec) {
                if (bc.collisionIdx == curColIdx) {
                  continue;
                }

                auto tX = V0s.iteratorAt(static_cast<uint64_t>(bc.rowIndex));

                if (!selectionV0(tX)) {
                  continue;
                }
                if (!checkKinematics(tRep, tX)) {
                  continue;
                }

                if (tX.globalIndex() == tRep.globalIndex()) {
                  continue;
                }
                if (tX.globalIndex() == tKeep.globalIndex()) {
                  continue;
                }

                if (hasSharedDaughters(tX, tKeep)) {
                  continue;
                }
                if (hasSharedDaughters(tX, tRep)) {
                  continue;
                }

                matches.push_back(MatchRef{.collisionIdx = bc.collisionIdx, .rowIndex = bc.rowIndex});
              }
            }
          }
        }
      }

      std::sort(matches.begin(), matches.end(),
                [](auto const& a, auto const& b) {
                  return std::tie(a.collisionIdx, a.rowIndex) < std::tie(b.collisionIdx, b.rowIndex);
                });
      matches.erase(std::unique(matches.begin(), matches.end(),
                                [](auto const& a, auto const& b) {
                                  return a.collisionIdx == b.collisionIdx && a.rowIndex == b.rowIndex;
                                }),
                    matches.end());
    };

    auto downsampleMatches = [&](std::vector<MatchRef>& matches, uint64_t seedBase) {
      if (cfgV5MaxMatches.value > 0 && static_cast<int>(matches.size()) > cfgV5MaxMatches.value) {
        uint64_t seed = cfgMixSeed.value ^ splitmix64(seedBase);
        const int K = cfgV5MaxMatches.value;
        for (int i = 0; i < K; ++i) {
          seed = splitmix64(seed);
          const int j = i + static_cast<int>((seed % static_cast<uint64_t>((matches.size() - i))));
          std::swap(matches[i], matches[j]);
        }
        matches.resize(K);
      }
    };

    const size_t pendingAtStart = v6Pending.data.size();
    size_t pendingMatched = 0;
    size_t pendingExpired = 0;
    size_t pendingAdded = 0;
    if (!cfgV6CarryUnmatched) {
      v6Pending.data.clear();
    } else {
      for (auto it = v6Pending.data.begin(); it != v6Pending.data.end();) {
        auto& pending = *it;
        ++pending.age;
        if (cfgV6MaxPendingAge.value > 0 && pending.age > cfgV6MaxPendingAge.value) {
          ++pendingExpired;
          it = v6Pending.data.erase(it);
          continue;
        }

        auto& matches = pending.replacedLeg == 1 ? matches1 : matches2;
        collectMatchesForReplacedLeg(pending.target, pending.fixed, pending.colBin, -1, matches);
        limitMatchesToNEvents(matches, nEvtMixing.value);
        downsampleMatches(matches, pending.seed ^ splitmix64(static_cast<uint64_t>(pending.age)));

        int nAccepted = 0;
        for (auto const& m : matches) {
          auto replacement = V0s.iteratorAt(static_cast<uint64_t>(m.rowIndex));
          if (!selectionV0(replacement) || !checkKinematics(pending.target, replacement)) {
            continue;
          }
          if (replacement.globalIndex() == pending.target.globalIndex() || replacement.globalIndex() == pending.fixed.globalIndex()) {
            continue;
          }
          if (hasSharedDaughters(replacement, pending.target) || hasSharedDaughters(replacement, pending.fixed)) {
            continue;
          }
          ++nAccepted;
        }

        if (nAccepted == 0) {
          ++it;
          continue;
        }

        const float controlWeight = 1.0f / static_cast<float>(nAccepted);
        const float branchNorm = cfgMixLegMode.value == 2 ? 0.5f : 1.0f;
        const float mixWeight = branchNorm * controlWeight;
        for (auto const& m : matches) {
          auto replacement = V0s.iteratorAt(static_cast<uint64_t>(m.rowIndex));
          if (!selectionV0(replacement) || !checkKinematics(pending.target, replacement)) {
            continue;
          }
          if (replacement.globalIndex() == pending.target.globalIndex() || replacement.globalIndex() == pending.fixed.globalIndex()) {
            continue;
          }
          if (hasSharedDaughters(replacement, pending.target) || hasSharedDaughters(replacement, pending.fixed)) {
            continue;
          }
          fillV6MixedBranch(replacement, pending.fixed, pending.replacedLeg, controlWeight, mixWeight);
        }
        ++pendingMatched;
        it = v6Pending.data.erase(it);
      }
    }

    // -------- PASS 2: configurable one-leg / two-leg mixing --------
    for (auto const& col1 : collisions) {
      const int colBin = colBinning.getBin(std::make_tuple(col1.posz(), col1.cent()));
      if (colBin < 0) {
        continue;
      }

      const int64_t curColIdx = col1.index();
      auto poolA = V0s.sliceBy(tracksPerCollisionV0, col1.index());

      for (auto const& [t1, t2] : soa::combinations(o2::soa::CombinationsFullIndexPolicy(poolA, poolA))) {
        if (!selectionV0(t1) || !selectionV0(t2)) {
          continue;
        }
        if (t2.index() <= t1.index()) {
          continue;
        }
        if (hasSharedDaughters(t1, t2)) {
          continue;
        }
        const bool doMixLeg1 = (cfgMixLegMode.value == 0 || cfgMixLegMode.value == 2);
        const bool doMixLeg2 = (cfgMixLegMode.value == 1 || cfgMixLegMode.value == 2);

        // Fill TGT maps before searching for replacements.  This makes TGT the
        // true same-event target phase space for the selected pair, matching the
        // hPtYSame definition.  REP below is filled only for accepted replacements.
        if (doMixLeg1) {
          fillReplacementControlMap(t1.v0Status(), t2.v0Status(), 1, true,
                                    ROOT::Math::PtEtaPhiMVector(t1.lambdaPt(), t1.lambdaEta(), t1.lambdaPhi(), t1.lambdaMass()),
                                    1.0f);
          fillFixedLegControlMap(t1.v0Status(), t2.v0Status(), 1, true,
                                 ROOT::Math::PtEtaPhiMVector(t2.lambdaPt(), t2.lambdaEta(), t2.lambdaPhi(), t2.lambdaMass()),
                                 1.0f);
        }
        if (doMixLeg2) {
          fillReplacementControlMap(t1.v0Status(), t2.v0Status(), 2, true,
                                    ROOT::Math::PtEtaPhiMVector(t2.lambdaPt(), t2.lambdaEta(), t2.lambdaPhi(), t2.lambdaMass()),
                                    1.0f);
          fillFixedLegControlMap(t1.v0Status(), t2.v0Status(), 2, true,
                                 ROOT::Math::PtEtaPhiMVector(t1.lambdaPt(), t1.lambdaEta(), t1.lambdaPhi(), t1.lambdaMass()),
                                 1.0f);
        }

        if (doMixLeg1) {
          collectMatchesForReplacedLeg(t1, t2, colBin, curColIdx, matches1);
          limitMatchesToNEvents(matches1, nEvtMixing.value);
          downsampleMatches(matches1, static_cast<uint64_t>(t1.globalIndex()) ^ (splitmix64(static_cast<uint64_t>(t2.globalIndex())) + 0x111ULL) ^ splitmix64(static_cast<uint64_t>(curColIdx)));
        } else {
          matches1.clear();
        }

        if (doMixLeg2) {
          collectMatchesForReplacedLeg(t2, t1, colBin, curColIdx, matches2);
          limitMatchesToNEvents(matches2, nEvtMixing.value);
          downsampleMatches(matches2, static_cast<uint64_t>(t2.globalIndex()) ^ (splitmix64(static_cast<uint64_t>(t1.globalIndex())) + 0x222ULL) ^ splitmix64(static_cast<uint64_t>(curColIdx)));
        } else {
          matches2.clear();
        }

        // Do not fill TGT here. TGT has already been filled above as the
        // selected same-event target phase space, independent of replacement success.
        int nFill1 = 0;
        int nFill2 = 0;
        // count actual accepted fills for leg-1 replacement
        if (doMixLeg1) {
          for (auto const& m : matches1) {
            auto tX = V0s.iteratorAt(static_cast<uint64_t>(m.rowIndex));
            if (!selectionV0(tX)) {
              continue;
            }
            if (tX.v0Status() != t1.v0Status()) {
              continue;
            }
            if (!checkKinematics(t1, tX)) {
              continue;
            }
            if (tX.globalIndex() == t1.globalIndex()) {
              continue;
            }
            if (tX.globalIndex() == t2.globalIndex()) {
              continue;
            }
            if (hasSharedDaughters(tX, t2)) {
              continue;
            }
            if (hasSharedDaughters(tX, t1)) {
              continue;
            }
            ++nFill1;
          }
        }

        // count actual accepted fills for leg-2 replacement
        if (doMixLeg2) {
          for (auto const& m : matches2) {
            auto tY = V0s.iteratorAt(static_cast<uint64_t>(m.rowIndex));
            if (!selectionV0(tY)) {
              continue;
            }
            if (tY.v0Status() != t2.v0Status()) {
              continue;
            }
            if (!checkKinematics(t2, tY)) {
              continue;
            }
            if (tY.globalIndex() == t2.globalIndex()) {
              continue;
            }
            if (tY.globalIndex() == t1.globalIndex()) {
              continue;
            }
            if (hasSharedDaughters(tY, t2)) {
              continue;
            }
            if (hasSharedDaughters(tY, t1)) {
              continue;
            }
            ++nFill2;
          }
        }

        if (cfgV6CarryUnmatched) {
          const auto hasPendingSpace = [&]() {
            return cfgV6MaxPendingBranches.value <= 0 || static_cast<int>(v6Pending.data.size()) < cfgV6MaxPendingBranches.value;
          };
          if (doMixLeg1 && nFill1 == 0 && hasPendingSpace()) {
            v6Pending.data.push_back({storeV6Candidate(t1, curColIdx), storeV6Candidate(t2, curColIdx), colBin, 1, 0,
                                      static_cast<uint64_t>(t1.globalIndex()) ^ splitmix64(static_cast<uint64_t>(t2.globalIndex())) ^ splitmix64(static_cast<uint64_t>(curColIdx))});
            ++pendingAdded;
          }
          if (doMixLeg2 && nFill2 == 0 && hasPendingSpace()) {
            v6Pending.data.push_back({storeV6Candidate(t2, curColIdx), storeV6Candidate(t1, curColIdx), colBin, 2, 0,
                                      static_cast<uint64_t>(t2.globalIndex()) ^ splitmix64(static_cast<uint64_t>(t1.globalIndex())) ^ splitmix64(static_cast<uint64_t>(curColIdx))});
            ++pendingAdded;
          }
        }
        histos.fill(HIST("hNMEperSE_leg2"), nFill2);
        histos.fill(HIST("hNMEperSE_leg1"), nFill1);

        if (nFill1 <= 0 && nFill2 <= 0) {
          continue;
        }
        // Residual-weight QA needs a leg-specific normalization:
        // TGT_leg is filled once per same-event target candidate with weight 1.
        // REP_leg is the average replacement distribution for that same target.
        const float wSELeg1 = (nFill1 > 0) ? 1.0f / static_cast<float>(nFill1) : 0.0f;
        const float wSELeg2 = (nFill2 > 0) ? 1.0f / static_cast<float>(nFill2) : 0.0f;

        const int nActiveMixBranches = ((doMixLeg1 && nFill1 > 0) ? 1 : 0) +
                                       ((doMixLeg2 && nFill2 > 0) ? 1 : 0);
        float branchNorm = 1.0f;
        if (cfgMixLegMode.value == 2) {
          branchNorm = cfgV6CarryUnmatched ? 0.5f : 1.0f / static_cast<float>(nActiveMixBranches);
        }
        const float finalMixWeightLeg1 = branchNorm * wSELeg1;
        const float finalMixWeightLeg2 = branchNorm * wSELeg2;

        // Do not fill target maps here: TGT has already been filled above,
        // before searching for replacements, so that TGT represents all selected
        // same-event targets rather than only targets with successful replacements.

        if (doMixLeg1 && nFill1 > 0) {
          for (auto const& m : matches1) {
            auto tX = V0s.iteratorAt(static_cast<uint64_t>(m.rowIndex));
            if (!selectionV0(tX)) {
              continue;
            }
            if (tX.v0Status() != t1.v0Status()) {
              continue;
            }
            if (!checkKinematics(t1, tX)) {
              continue;
            }
            if (tX.globalIndex() == t1.globalIndex()) {
              continue;
            }
            if (tX.globalIndex() == t2.globalIndex()) {
              continue;
            }
            if (hasSharedDaughters(tX, t1)) {
              continue;
            }
            if (hasSharedDaughters(tX, t2)) {
              continue;
            }
            fillReplacementControlMap(tX.v0Status(), t2.v0Status(), 1, false,
                                      ROOT::Math::PtEtaPhiMVector(tX.lambdaPt(), tX.lambdaEta(), tX.lambdaPhi(), tX.lambdaMass()),
                                      wSELeg1);
            // Fixed leg for leg1 replacement is original t2.
            // Fill only for successful replacement.
            fillFixedLegControlMap(tX.v0Status(), t2.v0Status(), 1, false,
                                   ROOT::Math::PtEtaPhiMVector(t2.lambdaPt(), t2.lambdaEta(), t2.lambdaPhi(), t2.lambdaMass()),
                                   wSELeg1);
            auto protonVec1 = ROOT::Math::PtEtaPhiMVector(tX.protonPt(), tX.protonEta(), tX.protonPhi(), o2::constants::physics::MassProton);
            auto lambdaVec1 = ROOT::Math::PtEtaPhiMVector(tX.lambdaPt(), tX.lambdaEta(), tX.lambdaPhi(), tX.lambdaMass());
            auto protonVec2 = ROOT::Math::PtEtaPhiMVector(t2.protonPt(), t2.protonEta(), t2.protonPhi(), o2::constants::physics::MassProton);
            auto lambdaVec2 = ROOT::Math::PtEtaPhiMVector(t2.lambdaPt(), t2.lambdaEta(), t2.lambdaPhi(), t2.lambdaMass());

            // const int ptype = pairTypeCode(tX.v0Status(), t2.v0Status());

            const float meWeight = finalMixWeightLeg1;
            const float dPhi = deltaPhiMinusPiToPi(static_cast<float>(lambdaVec1.Phi()), static_cast<float>(lambdaVec2.Phi()));
            if ((tX.v0Status() == 0 && t2.v0Status() == 1) || (tX.v0Status() == 1 && t2.v0Status() == 0)) {
              if (fillHistConfig.fillBasicQAHistos) {
                histos.fill(HIST("deltaPhiMix"), dPhi, meWeight);
              }
            }
            const int s1 = tX.v0Status();
            const int s2 = t2.v0Status();

            if (s1 == 0 && s2 == 1) {
              fillHistograms(0, 1, lambdaVec1, lambdaVec2, protonVec1, protonVec2, 1, meWeight, 1, 1);
            } else if (s1 == 1 && s2 == 0) {
              fillHistograms(1, 0, lambdaVec1, lambdaVec2, protonVec1, protonVec2, 1, meWeight, 1, 1);
            } else {
              fillHistograms(s1, s2, lambdaVec1, lambdaVec2, protonVec1, protonVec2, 1, meWeight, 1, 1);
            }
          }
        }

        if (doMixLeg2 && nFill2 > 0) {
          for (auto const& m : matches2) {
            auto tY = V0s.iteratorAt(static_cast<uint64_t>(m.rowIndex));
            if (!selectionV0(tY)) {
              continue;
            }
            if (tY.v0Status() != t2.v0Status()) {
              continue;
            }
            if (!checkKinematics(t2, tY)) {
              continue;
            }
            if (tY.globalIndex() == t2.globalIndex()) {
              continue;
            }
            if (tY.globalIndex() == t1.globalIndex()) {
              continue;
            }
            if (hasSharedDaughters(tY, t1)) {
              continue;
            }
            if (hasSharedDaughters(tY, t2)) {
              continue;
            }
            fillReplacementControlMap(t1.v0Status(), tY.v0Status(), 2, false,
                                      ROOT::Math::PtEtaPhiMVector(tY.lambdaPt(), tY.lambdaEta(), tY.lambdaPhi(), tY.lambdaMass()),
                                      wSELeg2);
            // Fixed leg for leg2 replacement is original t1.
            // Fill only for successful replacement.
            fillFixedLegControlMap(t1.v0Status(), tY.v0Status(), 2, false,
                                   ROOT::Math::PtEtaPhiMVector(t1.lambdaPt(), t1.lambdaEta(), t1.lambdaPhi(), t1.lambdaMass()),
                                   wSELeg2);
            auto protonVec1 = ROOT::Math::PtEtaPhiMVector(t1.protonPt(), t1.protonEta(), t1.protonPhi(), o2::constants::physics::MassProton);
            auto lambdaVec1 = ROOT::Math::PtEtaPhiMVector(t1.lambdaPt(), t1.lambdaEta(), t1.lambdaPhi(), t1.lambdaMass());
            auto protonVec2 = ROOT::Math::PtEtaPhiMVector(tY.protonPt(), tY.protonEta(), tY.protonPhi(), o2::constants::physics::MassProton);
            auto lambdaVec2 = ROOT::Math::PtEtaPhiMVector(tY.lambdaPt(), tY.lambdaEta(), tY.lambdaPhi(), tY.lambdaMass());

            // const int ptype = pairTypeCode(t1.v0Status(), tY.v0Status());
            const float meWeight = finalMixWeightLeg2;
            const float dPhi = deltaPhiMinusPiToPi(static_cast<float>(lambdaVec1.Phi()), static_cast<float>(lambdaVec2.Phi()));
            if (fillHistConfig.fillBasicQAHistos) {
              histos.fill(HIST("deltaPhiMix"), dPhi, meWeight);
            }
            const int s1 = t1.v0Status();
            const int s2 = tY.v0Status();
            if (s1 == 0 && s2 == 1) {
              fillHistograms(0, 1, lambdaVec1, lambdaVec2, protonVec1, protonVec2, 1, meWeight, 2, 2);
            } else if (s1 == 1 && s2 == 0) {
              fillHistograms(1, 0, lambdaVec1, lambdaVec2, protonVec1, protonVec2, 1, meWeight, 2, 2);
            } else {
              fillHistograms(s1, s2, lambdaVec1, lambdaVec2, protonVec1, protonVec2, 1, meWeight, 2, 2);
            }
          }
        }
      }
    }
    if (cfgV6LogPending) {
      LOGF(info, "MEV6 data pending branches: carriedIn=%zu matched=%zu expired=%zu newlyPropagated=%zu carriedToNext=%zu",
           pendingAtStart, pendingMatched, pendingExpired, pendingAdded, v6Pending.data.size());
    }
  }
  PROCESS_SWITCH(lambdaspincorrderived, processMEV6, "Process data ME v6 with radius buffer", true);

  void processMEV6Sys(EventCandidates const& collisions, AllTrackCandidates const& V0s)
  {
    MixBinnerR mb{
      ptMin.value,
      ptMax.value,
      ptMix.value,
      v0Configurations.v0etaMixBuffer.value,
      etaMix.value,
      phiMix.value,
      MassMin.value,
      MassMax.value,
      cfgV5MassBins.value,
      cfgMixRadiusParam.cfgMixRadiusBins.value};

    const int nCol = colBinning.getAllBinsCount();
    const int nStat = N_STATUS;
    const int nPt = mb.nPt();
    const int nEta = mb.nEta();
    const int nPhi = mb.nPhi();
    const int nM = mb.nM();
    const int nR = mb.nR();

    const size_t nKeys = static_cast<size_t>(nCol) * nStat * nPt * nEta * nPhi * nM * nR;
    std::vector<std::vector<BufferCandR>> buffer(nKeys);

    // -------- PASS 1: fill buffer --------
    for (auto const& col : collisions) {
      const int colBin = colBinning.getBin(std::make_tuple(col.posz(), col.cent()));
      if (colBin < 0) {
        continue;
      }

      auto slice = V0s.sliceBy(tracksPerCollisionV0, col.index());

      for (auto const& t : slice) {

        bool passedAny = false;
        for (int sysId = 0; sysId < nSysTotal; ++sysId) {
          if (selectionV0Sys(t, sysCuts[sysId])) {
            passedAny = true;
            break;
          }
        }
        if (!passedAny) {
          continue;
        }

        const int status = static_cast<int>(t.v0Status());
        if (status < 0 || status >= nStat) {
          continue;
        }

        const int ptB = mb.ptBin(t.lambdaPt());

        int etaB = mb.etaBin(t.lambdaEta());
        if (userapidity) {
          const auto lv = ROOT::Math::PtEtaPhiMVector(t.lambdaPt(), t.lambdaEta(), t.lambdaPhi(), t.lambdaMass());
          etaB = mb.etaBin(lv.Rapidity());
        }

        const int phiB = mb.phiBin(RecoDecay::constrainAngle(t.lambdaPhi(), 0.0, harmonic));
        const int mB = getMassMixClassFromEdges(t.lambdaMass(), massMixEdges.value);
        const int rB = mb.radiusBin(t.v0Radius());

        if (ptB < 0 || etaB < 0 || phiB < 0 || mB < 0 || rB < 0) {
          continue;
        }

        const size_t key = linearKeyR(colBin, status, ptB, etaB, phiB, mB, rB,
                                      nStat, nPt, nEta, nPhi, nM, nR);

        buffer[key].push_back(BufferCandR{
          .collisionIdx = col.index(),
          .rowIndex = t.globalIndex(),
          .v0Status = static_cast<uint8_t>(status),
          .ptBin = static_cast<uint16_t>(ptB),
          .etaBin = static_cast<uint16_t>(etaB),
          .phiBin = static_cast<uint16_t>(phiB),
          .mBin = static_cast<uint16_t>(mB),
          .rBin = static_cast<uint16_t>(rB)});
      }
    }

    const int nN_pt = std::max(0, cfgV5NeighborPt.value);
    const int nN_eta = std::max(0, cfgV5NeighborEta.value);
    const int nN_phi = std::max(0, cfgV5NeighborPhi.value);

    std::vector<int> ptBins, etaBins, phiBins;
    std::vector<MatchRef> matches1, matches2;
    matches1.reserve(256);
    matches2.reserve(256);

    auto collectMatchesForReplacedLeg = [&](auto const& tRep, auto const& tKeep, int colBin, int64_t curColIdx, std::vector<MatchRef>& matches) {
      matches.clear();

      const int status = static_cast<int>(tRep.v0Status());
      if (status < 0 || status >= nStat) {
        return;
      }

      const int ptB = mb.ptBin(tRep.lambdaPt());

      int etaB = mb.etaBin(tRep.lambdaEta());
      if (userapidity) {
        const auto lv = ROOT::Math::PtEtaPhiMVector(tRep.lambdaPt(), tRep.lambdaEta(), tRep.lambdaPhi(), tRep.lambdaMass());
        etaB = mb.etaBin(lv.Rapidity());
      }

      const int phiB = mb.phiBin(RecoDecay::constrainAngle(tRep.lambdaPhi(), 0.0, harmonic));
      const int mB = getMassMixClassFromEdges(tRep.lambdaMass(), massMixEdges.value);
      const int rB = mb.radiusBin(tRep.v0Radius());

      if (ptB < 0 || etaB < 0 || phiB < 0 || mB < 0 || rB < 0) {
        return;
      }
      auto collectFromBins = [&](const std::vector<int>& ptUseBins,
                                 const std::vector<int>& etaUseBins,
                                 const std::vector<int>& phiUseBins) {
        for (const auto& ptUse : ptUseBins) {
          for (const auto& etaUse : etaUseBins) {
            for (const auto& phiUse : phiUseBins) {
              const auto& vec = buffer[linearKeyR(colBin, status, ptUse, etaUse, phiUse, mB, rB,
                                                  nStat, nPt, nEta, nPhi, nM, nR)];

              for (auto const& bc : vec) {
                if (bc.collisionIdx == curColIdx) {
                  continue;
                }

                auto tX = V0s.iteratorAt(static_cast<uint64_t>(bc.rowIndex));

                bool tXPassed = false;
                for (int sysId = 0; sysId < nSysTotal; ++sysId) {
                  if (selectionV0Sys(tX, sysCuts[sysId])) {
                    tXPassed = true;
                    break;
                  }
                }
                if (!tXPassed) {
                  continue;
                }

                if (!checkKinematics(tRep, tX)) {
                  continue;
                }

                if (tX.globalIndex() == tRep.globalIndex()) {
                  continue;
                }
                if (tX.globalIndex() == tKeep.globalIndex()) {
                  continue;
                }

                if (hasSharedDaughters(tX, tKeep)) {
                  continue;
                }
                if (hasSharedDaughters(tX, tRep)) {
                  continue;
                }

                matches.push_back(MatchRef{.collisionIdx = bc.collisionIdx, .rowIndex = bc.rowIndex});
              }
            }
          }
        }
      };

      matches.clear();

      // 1) exact bin first
      ptBins.clear();
      etaBins.clear();
      phiBins.clear();

      ptBins.push_back(ptB);
      etaBins.push_back(etaB);
      phiBins.push_back(phiB);

      collectFromBins(ptBins, etaBins, phiBins);

      // 2) if exact bin gives fewer than required matches, also search neighbors
      const int targetMatches = (cfgV5MaxMatches.value > 0) ? cfgV5MaxMatches.value : 1;

      if (static_cast<int>(matches.size()) < targetMatches) {
        std::vector<int> ptBinsN, etaBinsN, phiBinsN;
        collectNeighborBinsClamp(ptB, nPt, nN_pt, ptBinsN);
        collectNeighborBinsClamp(etaB, nEta, nN_eta, etaBinsN);
        collectNeighborBinsPhi(phiB, nPhi, nN_phi, phiBinsN);

        for (const auto& ptUse : ptBinsN) {
          for (const auto& etaUse : etaBinsN) {
            for (const auto& phiUse : phiBinsN) {
              if (ptUse == ptB && etaUse == etaB && phiUse == phiB) {
                continue;
              }

              const auto& vec = buffer[linearKeyR(colBin, status, ptUse, etaUse, phiUse, mB, rB,
                                                  nStat, nPt, nEta, nPhi, nM, nR)];

              for (auto const& bc : vec) {
                if (bc.collisionIdx == curColIdx) {
                  continue;
                }

                auto tX = V0s.iteratorAt(static_cast<uint64_t>(bc.rowIndex));

                bool tXPassed = false;
                for (int sysId = 0; sysId < nSysTotal; ++sysId) {
                  if (selectionV0Sys(tX, sysCuts[sysId])) {
                    tXPassed = true;
                    break;
                  }
                }
                if (!tXPassed) {
                  continue;
                }

                if (!checkKinematics(tRep, tX)) {
                  continue;
                }

                if (tX.globalIndex() == tRep.globalIndex()) {
                  continue;
                }
                if (tX.globalIndex() == tKeep.globalIndex()) {
                  continue;
                }

                if (hasSharedDaughters(tX, tKeep)) {
                  continue;
                }
                if (hasSharedDaughters(tX, tRep)) {
                  continue;
                }

                matches.push_back(MatchRef{.collisionIdx = bc.collisionIdx, .rowIndex = bc.rowIndex});
              }
            }
          }
        }
      }

      std::sort(matches.begin(), matches.end(),
                [](auto const& a, auto const& b) {
                  return std::tie(a.collisionIdx, a.rowIndex) < std::tie(b.collisionIdx, b.rowIndex);
                });
      matches.erase(std::unique(matches.begin(), matches.end(),
                                [](auto const& a, auto const& b) {
                                  return a.collisionIdx == b.collisionIdx && a.rowIndex == b.rowIndex;
                                }),
                    matches.end());
    };

    auto downsampleMatches = [&](std::vector<MatchRef>& matches, uint64_t seedBase) {
      if (cfgV5MaxMatches.value > 0 && static_cast<int>(matches.size()) > cfgV5MaxMatches.value) {
        uint64_t seed = cfgMixSeed.value ^ splitmix64(seedBase);
        const int K = cfgV5MaxMatches.value;
        for (int i = 0; i < K; ++i) {
          seed = splitmix64(seed);
          const int j = i + static_cast<int>((seed % static_cast<uint64_t>((matches.size() - i))));
          std::swap(matches[i], matches[j]);
        }
        matches.resize(K);
      }
    };

    const size_t pendingAtStart = v6Pending.data.size();
    size_t pendingMatched = 0;
    size_t pendingExpired = 0;
    size_t pendingAdded = 0;
    if (!cfgV6CarryUnmatched) {
      v6Pending.data.clear();
    } else {
      for (auto it = v6Pending.data.begin(); it != v6Pending.data.end();) {
        auto& pending = *it;
        ++pending.age;
        if (cfgV6MaxPendingAge.value > 0 && pending.age > cfgV6MaxPendingAge.value) {
          ++pendingExpired;
          it = v6Pending.data.erase(it);
          continue;
        }

        auto& matches = pending.replacedLeg == 1 ? matches1 : matches2;
        collectMatchesForReplacedLeg(pending.target, pending.fixed, pending.colBin, -1, matches);
        limitMatchesToNEvents(matches, nEvtMixing.value);
        downsampleMatches(matches, pending.seed ^ splitmix64(static_cast<uint64_t>(pending.age)));

        int nAccepted = 0;
        for (auto const& m : matches) {
          auto replacement = V0s.iteratorAt(static_cast<uint64_t>(m.rowIndex));
          if (!selectionV0(replacement) || !checkKinematics(pending.target, replacement)) {
            continue;
          }
          if (replacement.globalIndex() == pending.target.globalIndex() || replacement.globalIndex() == pending.fixed.globalIndex()) {
            continue;
          }
          if (hasSharedDaughters(replacement, pending.target) || hasSharedDaughters(replacement, pending.fixed)) {
            continue;
          }
          ++nAccepted;
        }

        if (nAccepted == 0) {
          ++it;
          continue;
        }

        const float controlWeight = 1.0f / static_cast<float>(nAccepted);
        const float branchNorm = cfgMixLegMode.value == 2 ? 0.5f : 1.0f;
        const float mixWeight = branchNorm * controlWeight;
        for (auto const& m : matches) {
          auto replacement = V0s.iteratorAt(static_cast<uint64_t>(m.rowIndex));
          if (!selectionV0(replacement) || !checkKinematics(pending.target, replacement)) {
            continue;
          }
          if (replacement.globalIndex() == pending.target.globalIndex() || replacement.globalIndex() == pending.fixed.globalIndex()) {
            continue;
          }
          if (hasSharedDaughters(replacement, pending.target) || hasSharedDaughters(replacement, pending.fixed)) {
            continue;
          }
          fillV6MixedBranch(replacement, pending.fixed, pending.replacedLeg, controlWeight, mixWeight);
        }
        ++pendingMatched;
        it = v6Pending.data.erase(it);
      }
    }

    // -------- PASS 2: configurable one-leg / two-leg mixing --------
    for (auto const& col1 : collisions) {
      const int colBin = colBinning.getBin(std::make_tuple(col1.posz(), col1.cent()));
      if (colBin < 0) {
        continue;
      }

      const int64_t curColIdx = col1.index();
      auto poolA = V0s.sliceBy(tracksPerCollisionV0, col1.index());

      for (auto const& [t1, t2] : soa::combinations(o2::soa::CombinationsFullIndexPolicy(poolA, poolA))) {

        std::vector<int> commonSys;
        for (int sysId = 0; sysId < nSysTotal; ++sysId) {
          if (selectionV0Sys(t1, sysCuts[sysId]) && selectionV0Sys(t2, sysCuts[sysId])) {
            commonSys.push_back(sysId);
          }
        }
        if (commonSys.empty()) {
          continue;
        }

        if (t2.index() <= t1.index()) {
          continue;
        }
        if (hasSharedDaughters(t1, t2)) {
          continue;
        }
        const bool doMixLeg1 = (cfgMixLegMode.value == 0 || cfgMixLegMode.value == 2);
        const bool doMixLeg2 = (cfgMixLegMode.value == 1 || cfgMixLegMode.value == 2);

        // Fill TGT maps before searching for replacements.
        if (doMixLeg1) {
          fillReplacementControlMap(t1.v0Status(), t2.v0Status(), 1, true,
                                    ROOT::Math::PtEtaPhiMVector(t1.lambdaPt(), t1.lambdaEta(), t1.lambdaPhi(), t1.lambdaMass()),
                                    1.0f);
          fillFixedLegControlMap(t1.v0Status(), t2.v0Status(), 1, true,
                                 ROOT::Math::PtEtaPhiMVector(t2.lambdaPt(), t2.lambdaEta(), t2.lambdaPhi(), t2.lambdaMass()),
                                 1.0f);
        }
        if (doMixLeg2) {
          fillReplacementControlMap(t1.v0Status(), t2.v0Status(), 2, true,
                                    ROOT::Math::PtEtaPhiMVector(t2.lambdaPt(), t2.lambdaEta(), t2.lambdaPhi(), t2.lambdaMass()),
                                    1.0f);
          fillFixedLegControlMap(t1.v0Status(), t2.v0Status(), 2, true,
                                 ROOT::Math::PtEtaPhiMVector(t1.lambdaPt(), t1.lambdaEta(), t1.lambdaPhi(), t1.lambdaMass()),
                                 1.0f);
        }

        if (doMixLeg1) {
          collectMatchesForReplacedLeg(t1, t2, colBin, curColIdx, matches1);
          limitMatchesToNEvents(matches1, nEvtMixing.value);
          downsampleMatches(matches1, static_cast<uint64_t>(t1.globalIndex()) ^ (splitmix64(static_cast<uint64_t>(t2.globalIndex())) + 0x111ULL) ^ splitmix64(static_cast<uint64_t>(curColIdx)));
        } else {
          matches1.clear();
        }

        if (doMixLeg2) {
          collectMatchesForReplacedLeg(t2, t1, colBin, curColIdx, matches2);
          limitMatchesToNEvents(matches2, nEvtMixing.value);
          downsampleMatches(matches2, static_cast<uint64_t>(t2.globalIndex()) ^ (splitmix64(static_cast<uint64_t>(t1.globalIndex())) + 0x222ULL) ^ splitmix64(static_cast<uint64_t>(curColIdx)));
        } else {
          matches2.clear();
        }

        int nFill1 = 0;
        int nFill2 = 0;

        // count actual accepted fills for leg-1 replacement
        if (doMixLeg1) {
          for (auto const& m : matches1) {
            auto tX = V0s.iteratorAt(static_cast<uint64_t>(m.rowIndex));

            bool hasCommon = false;
            for (const auto& sysId : commonSys) {
              if (selectionV0Sys(tX, sysCuts[sysId])) {
                hasCommon = true;
                break;
              }
            }
            if (!hasCommon) {
              continue;
            }
            if (tX.v0Status() != t1.v0Status()) {
              continue;
            }
            if (!checkKinematics(t1, tX)) {
              continue;
            }
            if (tX.globalIndex() == t1.globalIndex()) {
              continue;
            }
            if (tX.globalIndex() == t2.globalIndex()) {
              continue;
            }
            if (hasSharedDaughters(tX, t2)) {
              continue;
            }
            if (hasSharedDaughters(tX, t1)) {
              continue;
            }
            ++nFill1;
          }
        }

        if (doMixLeg2) {
          for (auto const& m : matches2) {
            auto tY = V0s.iteratorAt(static_cast<uint64_t>(m.rowIndex));
            bool hasCommon = false;
            for (const auto& sysId : commonSys) {
              if (selectionV0Sys(tY, sysCuts[sysId])) {
                hasCommon = true;
                break;
              }
            }
            if (!hasCommon) {
              continue;
            }
            if (tY.v0Status() != t2.v0Status()) {
              continue;
            }
            if (!checkKinematics(t2, tY)) {
              continue;
            }
            if (tY.globalIndex() == t2.globalIndex()) {
              continue;
            }
            if (tY.globalIndex() == t1.globalIndex()) {
              continue;
            }
            if (hasSharedDaughters(tY, t2)) {
              continue;
            }
            if (hasSharedDaughters(tY, t1)) {
              continue;
            }
            ++nFill2;
          }
        }

        if (cfgV6CarryUnmatched) {
          const auto hasPendingSpace = [&]() {
            return cfgV6MaxPendingBranches.value <= 0 || static_cast<int>(v6Pending.data.size()) < cfgV6MaxPendingBranches.value;
          };
          if (doMixLeg1 && nFill1 == 0 && hasPendingSpace()) {
            v6Pending.data.push_back({storeV6Candidate(t1, curColIdx), storeV6Candidate(t2, curColIdx), colBin, 1, 0,
                                      static_cast<uint64_t>(t1.globalIndex()) ^ splitmix64(static_cast<uint64_t>(t2.globalIndex())) ^ splitmix64(static_cast<uint64_t>(curColIdx))});
            ++pendingAdded;
          }
          if (doMixLeg2 && nFill2 == 0 && hasPendingSpace()) {
            v6Pending.data.push_back({storeV6Candidate(t2, curColIdx), storeV6Candidate(t1, curColIdx), colBin, 2, 0,
                                      static_cast<uint64_t>(t2.globalIndex()) ^ splitmix64(static_cast<uint64_t>(t1.globalIndex())) ^ splitmix64(static_cast<uint64_t>(curColIdx))});
            ++pendingAdded;
          }
        }

        if (nFill1 <= 0 && nFill2 <= 0) {
          continue;
        }

        const float wSELeg1 = (nFill1 > 0) ? 1.0f / static_cast<float>(nFill1) : 0.0f;
        const float wSELeg2 = (nFill2 > 0) ? 1.0f / static_cast<float>(nFill2) : 0.0f;

        const int nActiveMixBranches = ((doMixLeg1 && nFill1 > 0) ? 1 : 0) +
                                       ((doMixLeg2 && nFill2 > 0) ? 1 : 0);
        float branchNorm = 1.0f;
        if (cfgMixLegMode.value == 2) {
          branchNorm = cfgV6CarryUnmatched ? 0.5f : 1.0f / static_cast<float>(nActiveMixBranches);
        }
        const float finalMixWeightLeg1 = branchNorm * wSELeg1;
        const float finalMixWeightLeg2 = branchNorm * wSELeg2;

        if (doMixLeg1 && nFill1 > 0) {
          for (auto const& m : matches1) {
            auto tX = V0s.iteratorAt(static_cast<uint64_t>(m.rowIndex));
            if (!selectionV0(tX)) {
              continue;
            }
            if (tX.v0Status() != t1.v0Status()) {
              continue;
            }
            if (!checkKinematics(t1, tX)) {
              continue;
            }
            if (tX.globalIndex() == t1.globalIndex()) {
              continue;
            }
            if (tX.globalIndex() == t2.globalIndex()) {
              continue;
            }
            if (hasSharedDaughters(tX, t1)) {
              continue;
            }
            if (hasSharedDaughters(tX, t2)) {
              continue;
            }

            fillReplacementControlMap(tX.v0Status(), t2.v0Status(), 1, false,
                                      ROOT::Math::PtEtaPhiMVector(tX.lambdaPt(), tX.lambdaEta(), tX.lambdaPhi(), tX.lambdaMass()),
                                      wSELeg1);
            fillFixedLegControlMap(tX.v0Status(), t2.v0Status(), 1, false,
                                   ROOT::Math::PtEtaPhiMVector(t2.lambdaPt(), t2.lambdaEta(), t2.lambdaPhi(), t2.lambdaMass()),
                                   wSELeg1);

            auto protonVec1 = ROOT::Math::PtEtaPhiMVector(tX.protonPt(), tX.protonEta(), tX.protonPhi(), o2::constants::physics::MassProton);
            auto lambdaVec1 = ROOT::Math::PtEtaPhiMVector(tX.lambdaPt(), tX.lambdaEta(), tX.lambdaPhi(), tX.lambdaMass());
            auto protonVec2 = ROOT::Math::PtEtaPhiMVector(t2.protonPt(), t2.protonEta(), t2.protonPhi(), o2::constants::physics::MassProton);
            auto lambdaVec2 = ROOT::Math::PtEtaPhiMVector(t2.lambdaPt(), t2.lambdaEta(), t2.lambdaPhi(), t2.lambdaMass());

            const float meWeight = finalMixWeightLeg1;
            const float dPhi = deltaPhiMinusPiToPi(static_cast<float>(lambdaVec1.Phi()), static_cast<float>(lambdaVec2.Phi()));
            if ((tX.v0Status() == 0 && t2.v0Status() == 1) || (tX.v0Status() == 1 && t2.v0Status() == 0)) {
              if (fillHistConfig.fillBasicQAHistos) {
                histos.fill(HIST("deltaPhiMix"), dPhi, meWeight);
              }
            }

            const int s1 = tX.v0Status();
            const int s2 = t2.v0Status();

            for (const auto& sysId : commonSys) {
              if (selectionV0Sys(tX, sysCuts[sysId])) {
                if (s1 == 0 && s2 == 1) {
                  fillHistogramsSys(0, 1, lambdaVec1, lambdaVec2, protonVec1, protonVec2, 1, meWeight, sysId, 1, 1);
                } else if (s1 == 1 && s2 == 0) {
                  fillHistogramsSys(0, 1, lambdaVec2, lambdaVec1, protonVec2, protonVec1, 1, meWeight, sysId, 2, 1);
                } else {
                  fillHistogramsSys(s1, s2, lambdaVec1, lambdaVec2, protonVec1, protonVec2, 1, meWeight, sysId, 1, 1);
                }
              }
            }
          }
        }

        if (doMixLeg2 && nFill2 > 0) {
          for (auto const& m : matches2) {
            auto tY = V0s.iteratorAt(static_cast<uint64_t>(m.rowIndex));
            if (!selectionV0(tY)) {
              continue;
            }
            if (tY.v0Status() != t2.v0Status()) {
              continue;
            }
            if (!checkKinematics(t2, tY)) {
              continue;
            }
            if (tY.globalIndex() == t2.globalIndex()) {
              continue;
            }
            if (tY.globalIndex() == t1.globalIndex()) {
              continue;
            }
            if (hasSharedDaughters(tY, t1)) {
              continue;
            }
            if (hasSharedDaughters(tY, t2)) {
              continue;
            }

            fillReplacementControlMap(t1.v0Status(), tY.v0Status(), 2, false,
                                      ROOT::Math::PtEtaPhiMVector(tY.lambdaPt(), tY.lambdaEta(), tY.lambdaPhi(), tY.lambdaMass()),
                                      wSELeg2);
            fillFixedLegControlMap(t1.v0Status(), tY.v0Status(), 2, false,
                                   ROOT::Math::PtEtaPhiMVector(t1.lambdaPt(), t1.lambdaEta(), t1.lambdaPhi(), t1.lambdaMass()),
                                   wSELeg2);

            auto protonVec1 = ROOT::Math::PtEtaPhiMVector(t1.protonPt(), t1.protonEta(), t1.protonPhi(), o2::constants::physics::MassProton);
            auto lambdaVec1 = ROOT::Math::PtEtaPhiMVector(t1.lambdaPt(), t1.lambdaEta(), t1.lambdaPhi(), t1.lambdaMass());
            auto protonVec2 = ROOT::Math::PtEtaPhiMVector(tY.protonPt(), tY.protonEta(), tY.protonPhi(), o2::constants::physics::MassProton);
            auto lambdaVec2 = ROOT::Math::PtEtaPhiMVector(tY.lambdaPt(), tY.lambdaEta(), tY.lambdaPhi(), tY.lambdaMass());

            const float meWeight = finalMixWeightLeg2;
            const float dPhi = deltaPhiMinusPiToPi(static_cast<float>(lambdaVec1.Phi()), static_cast<float>(lambdaVec2.Phi()));
            if (fillHistConfig.fillBasicQAHistos) {
              histos.fill(HIST("deltaPhiMix"), dPhi, meWeight);
            }

            const int s1 = t1.v0Status();
            const int s2 = tY.v0Status();

            for (const auto& sysId : commonSys) {
              if (selectionV0Sys(tY, sysCuts[sysId])) {
                if (s1 == 0 && s2 == 1) {
                  fillHistogramsSys(0, 1, lambdaVec1, lambdaVec2, protonVec1, protonVec2, 1, meWeight, sysId, 2, 2);
                } else if (s1 == 1 && s2 == 0) {
                  fillHistogramsSys(0, 1, lambdaVec2, lambdaVec1, protonVec2, protonVec1, 1, meWeight, sysId, 1, 2);
                } else {
                  fillHistogramsSys(s1, s2, lambdaVec1, lambdaVec2, protonVec1, protonVec2, 1, meWeight, sysId, 2, 2);
                }
              }
            }
          }
        }
      }
    }
    if (cfgV6LogPending) {
      LOGF(info, "MEV6 data pending branches: carriedIn=%zu matched=%zu expired=%zu newlyPropagated=%zu carriedToNext=%zu",
           pendingAtStart, pendingMatched, pendingExpired, pendingAdded, v6Pending.data.size());
    }
  }
  PROCESS_SWITCH(lambdaspincorrderived, processMEV6Sys, "Process data ME v6 Sys analysis", false);

  void processMCMEV6(EventCandidatesMC const& collisions, AllTrackCandidatesMC const& V0sMC)
  {
    MixBinnerR mb{
      ptMin.value,
      ptMax.value,
      ptMix.value,
      v0Configurations.v0etaMixBuffer.value,
      etaMix.value,
      phiMix.value,
      MassMin.value,
      MassMax.value,
      cfgV5MassBins.value,
      cfgMixRadiusParam.cfgMixRadiusBins.value};

    const int nCol = colBinning.getAllBinsCount();
    const int nStat = N_STATUS;
    const int nPt = mb.nPt();
    const int nEta = mb.nEta();
    const int nPhi = mb.nPhi();
    const int nM = mb.nM();
    const int nR = mb.nR();

    const size_t nKeys = static_cast<size_t>(nCol) * nStat * nPt * nEta * nPhi * nM * nR;
    std::vector<std::vector<BufferCandR>> buffer(nKeys);

    // -------- PASS 1: fill buffer --------
    for (auto const& col : collisions) {
      const int colBin = colBinning.getBin(std::make_tuple(mcacc::posz(col), mcacc::cent(col)));
      if (colBin < 0) {
        continue;
      }

      auto slice = V0sMC.sliceBy(tracksPerCollisionV0mc, col.index());

      for (auto const& t : slice) {
        if (!selectionV0MC(t)) {
          continue;
        }

        const int status = mcacc::v0Status(t);
        if (status < 0 || status >= nStat) {
          continue;
        }

        const int ptB = mb.ptBin(mcacc::lamPt(t));

        int etaB = mb.etaBin(mcacc::lamEta(t));
        if (userapidity) {
          const auto lv = ROOT::Math::PtEtaPhiMVector(mcacc::lamPt(t), mcacc::lamEta(t), mcacc::lamPhi(t), mcacc::lamMass(t));
          etaB = mb.etaBin(lv.Rapidity());
        }

        const int phiB = mb.phiBin(RecoDecay::constrainAngle(mcacc::lamPhi(t), 0.0, harmonic));
        const int mB = getMassMixClassFromEdges(mcacc::lamMass(t), massMixEdges.value);
        const int rB = mb.radiusBin(mcacc::v0Radius(t));

        if (ptB < 0 || etaB < 0 || phiB < 0 || mB < 0 || rB < 0) {
          continue;
        }

        const size_t key = linearKeyR(colBin, status, ptB, etaB, phiB, mB, rB,
                                      nStat, nPt, nEta, nPhi, nM, nR);

        buffer[key].push_back(BufferCandR{
          .collisionIdx = col.index(),
          .rowIndex = t.globalIndex(),
          .v0Status = static_cast<uint8_t>(status),
          .ptBin = static_cast<uint16_t>(ptB),
          .etaBin = static_cast<uint16_t>(etaB),
          .phiBin = static_cast<uint16_t>(phiB),
          .mBin = static_cast<uint16_t>(mB),
          .rBin = static_cast<uint16_t>(rB)});
      }
    }

    const int nN_pt = std::max(0, cfgV5NeighborPt.value);
    const int nN_eta = std::max(0, cfgV5NeighborEta.value);
    const int nN_phi = std::max(0, cfgV5NeighborPhi.value);

    std::vector<int> ptBins, etaBins, phiBins;
    std::vector<MatchRef> matches1, matches2;
    matches1.reserve(256);
    matches2.reserve(256);

    auto collectMatchesForReplacedLeg = [&](auto const& tRep, auto const& tKeep, int colBin, int64_t curColIdx, std::vector<MatchRef>& matches) {
      matches.clear();

      const int status = mcacc::v0Status(tRep);
      if (status < 0 || status >= nStat) {
        return;
      }

      const int ptB = mb.ptBin(mcacc::lamPt(tRep));

      int etaB = mb.etaBin(mcacc::lamEta(tRep));
      if (userapidity) {
        const auto lv = ROOT::Math::PtEtaPhiMVector(mcacc::lamPt(tRep), mcacc::lamEta(tRep), mcacc::lamPhi(tRep), mcacc::lamMass(tRep));
        etaB = mb.etaBin(lv.Rapidity());
      }

      const int phiB = mb.phiBin(RecoDecay::constrainAngle(mcacc::lamPhi(tRep), 0.0, harmonic));
      const int mB = getMassMixClassFromEdges(mcacc::lamMass(tRep), massMixEdges.value);
      const int rB = mb.radiusBin(mcacc::v0Radius(tRep));

      if (ptB < 0 || etaB < 0 || phiB < 0 || mB < 0 || rB < 0) {
        return;
      }
      auto collectFromBins = [&](const std::vector<int>& ptUseBins,
                                 const std::vector<int>& etaUseBins,
                                 const std::vector<int>& phiUseBins) {
        for (const auto& ptUse : ptUseBins) {
          for (const auto& etaUse : etaUseBins) {
            for (const auto& phiUse : phiUseBins) {
              const auto& vec = buffer[linearKeyR(colBin, status, ptUse, etaUse, phiUse, mB, rB,
                                                  nStat, nPt, nEta, nPhi, nM, nR)];

              for (auto const& bc : vec) {
                if (bc.collisionIdx == curColIdx) {
                  continue;
                }

                auto tX = V0sMC.iteratorAt(static_cast<uint64_t>(bc.rowIndex));

                if (!selectionV0MC(tX)) {
                  continue;
                }
                if (!checkKinematicsMC(tRep, tX)) {
                  continue;
                }

                if (tX.globalIndex() == tRep.globalIndex()) {
                  continue;
                }
                if (tX.globalIndex() == tKeep.globalIndex()) {
                  continue;
                }

                if (hasSharedDaughtersMC(tX, tKeep)) {
                  continue;
                }
                if (hasSharedDaughtersMC(tX, tRep)) {
                  continue;
                }

                matches.push_back(MatchRef{.collisionIdx = bc.collisionIdx, .rowIndex = bc.rowIndex});
              }
            }
          }
        }
      };

      matches.clear();
      // 1) try exact bin only
      ptBins.clear();
      etaBins.clear();
      phiBins.clear();

      ptBins.push_back(ptB);
      etaBins.push_back(etaB);
      phiBins.push_back(phiB);

      collectFromBins(ptBins, etaBins, phiBins);

      // 2) if exact bin gives fewer than required matches, also search neighbors
      const int targetMatches = (cfgV5MaxMatches.value > 0) ? cfgV5MaxMatches.value : 1;

      if (static_cast<int>(matches.size()) < targetMatches) {
        std::vector<int> ptBinsN, etaBinsN, phiBinsN;
        collectNeighborBinsClamp(ptB, nPt, nN_pt, ptBinsN);
        collectNeighborBinsClamp(etaB, nEta, nN_eta, etaBinsN);
        collectNeighborBinsPhi(phiB, nPhi, nN_phi, phiBinsN);

        for (const auto& ptUse : ptBinsN) {
          for (const auto& etaUse : etaBinsN) {
            for (const auto& phiUse : phiBinsN) {
              if (ptUse == ptB && etaUse == etaB && phiUse == phiB) {
                continue;
              }

              const auto& vec = buffer[linearKeyR(colBin, status, ptUse, etaUse, phiUse, mB, rB,
                                                  nStat, nPt, nEta, nPhi, nM, nR)];

              for (auto const& bc : vec) {
                if (bc.collisionIdx == curColIdx) {
                  continue;
                }

                auto tX = V0sMC.iteratorAt(static_cast<uint64_t>(bc.rowIndex));

                if (!selectionV0MC(tX)) {
                  continue;
                }
                if (!checkKinematicsMC(tRep, tX)) {
                  continue;
                }

                if (tX.globalIndex() == tRep.globalIndex()) {
                  continue;
                }
                if (tX.globalIndex() == tKeep.globalIndex()) {
                  continue;
                }

                if (hasSharedDaughtersMC(tX, tKeep)) {
                  continue;
                }
                if (hasSharedDaughtersMC(tX, tRep)) {
                  continue;
                }

                matches.push_back(MatchRef{.collisionIdx = bc.collisionIdx, .rowIndex = bc.rowIndex});
              }
            }
          }
        }
      }
      std::sort(matches.begin(), matches.end(),
                [](auto const& a, auto const& b) {
                  return std::tie(a.collisionIdx, a.rowIndex) < std::tie(b.collisionIdx, b.rowIndex);
                });
      matches.erase(std::unique(matches.begin(), matches.end(),
                                [](auto const& a, auto const& b) {
                                  return a.collisionIdx == b.collisionIdx && a.rowIndex == b.rowIndex;
                                }),
                    matches.end());
    };

    auto downsampleMatches = [&](std::vector<MatchRef>& matches, uint64_t seedBase) {
      if (cfgV5MaxMatches.value > 0 && static_cast<int>(matches.size()) > cfgV5MaxMatches.value) {
        uint64_t seed = cfgMixSeed.value ^ splitmix64(seedBase);
        const int K = cfgV5MaxMatches.value;
        for (int i = 0; i < K; ++i) {
          seed = splitmix64(seed);
          const int j = i + static_cast<int>((seed % static_cast<uint64_t>((matches.size() - i))));
          std::swap(matches[i], matches[j]);
        }
        matches.resize(K);
      }
    };

    const size_t pendingAtStartMC = v6Pending.mc.size();
    size_t pendingMatchedMC = 0;
    size_t pendingExpiredMC = 0;
    size_t pendingAddedMC = 0;
    if (!cfgV6CarryUnmatched) {
      v6Pending.mc.clear();
    } else {
      for (auto it = v6Pending.mc.begin(); it != v6Pending.mc.end();) {
        auto& pending = *it;
        ++pending.age;
        if (cfgV6MaxPendingAge.value > 0 && pending.age > cfgV6MaxPendingAge.value) {
          ++pendingExpiredMC;
          it = v6Pending.mc.erase(it);
          continue;
        }

        auto& matches = pending.replacedLeg == 1 ? matches1 : matches2;
        collectMatchesForReplacedLeg(pending.target, pending.fixed, pending.colBin, -1, matches);
        limitMatchesToNEvents(matches, nEvtMixing.value);
        downsampleMatches(matches, pending.seed ^ splitmix64(static_cast<uint64_t>(pending.age)));

        int nAccepted = 0;
        for (auto const& m : matches) {
          auto replacement = V0sMC.iteratorAt(static_cast<uint64_t>(m.rowIndex));
          if (!selectionV0MC(replacement) || !checkKinematicsMC(pending.target, replacement)) {
            continue;
          }
          if (replacement.globalIndex() == pending.target.globalIndex() || replacement.globalIndex() == pending.fixed.globalIndex()) {
            continue;
          }
          if (hasSharedDaughtersMC(replacement, pending.target) || hasSharedDaughtersMC(replacement, pending.fixed)) {
            continue;
          }
          ++nAccepted;
        }

        if (nAccepted == 0) {
          ++it;
          continue;
        }

        const float controlWeight = 1.0f / static_cast<float>(nAccepted);
        const float branchNorm = cfgMixLegMode.value == 2 ? 0.5f : 1.0f;
        const float mixWeight = branchNorm * controlWeight;
        for (auto const& m : matches) {
          auto replacement = V0sMC.iteratorAt(static_cast<uint64_t>(m.rowIndex));
          if (!selectionV0MC(replacement) || !checkKinematicsMC(pending.target, replacement)) {
            continue;
          }
          if (replacement.globalIndex() == pending.target.globalIndex() || replacement.globalIndex() == pending.fixed.globalIndex()) {
            continue;
          }
          if (hasSharedDaughtersMC(replacement, pending.target) || hasSharedDaughtersMC(replacement, pending.fixed)) {
            continue;
          }
          fillV6MixedBranchMC(replacement, pending.fixed, pending.replacedLeg, controlWeight, mixWeight);
        }
        ++pendingMatchedMC;
        it = v6Pending.mc.erase(it);
      }
    }

    // -------- PASS 2: configurable one-leg / two-leg mixing --------
    for (auto const& col1 : collisions) {
      const int colBin = colBinning.getBin(std::make_tuple(mcacc::posz(col1), mcacc::cent(col1)));
      if (colBin < 0) {
        continue;
      }

      const int64_t curColIdx = col1.index();
      auto poolA = V0sMC.sliceBy(tracksPerCollisionV0mc, col1.index());

      for (auto const& [t1, t2] : soa::combinations(o2::soa::CombinationsFullIndexPolicy(poolA, poolA))) {
        if (!selectionV0MC(t1) || !selectionV0MC(t2)) {
          continue;
        }
        if (t2.index() <= t1.index()) {
          continue;
        }
        if (hasSharedDaughtersMC(t1, t2)) {
          continue;
        }
        const bool doMixLeg1 = (cfgMixLegMode.value == 0 || cfgMixLegMode.value == 2);
        const bool doMixLeg2 = (cfgMixLegMode.value == 1 || cfgMixLegMode.value == 2);

        // Fill MC TGT maps before searching for replacements, same definition as data:
        // TGT is the selected same-event target phase space, independent of replacement success.
        if (doMixLeg1) {
          fillReplacementControlMap(mcacc::v0Status(t1), mcacc::v0Status(t2), 1, true,
                                    ROOT::Math::PtEtaPhiMVector(mcacc::lamPt(t1), mcacc::lamEta(t1), mcacc::lamPhi(t1), mcacc::lamMass(t1)),
                                    1.0f);
          fillFixedLegControlMap(mcacc::v0Status(t1), mcacc::v0Status(t2), 1, true,
                                 ROOT::Math::PtEtaPhiMVector(mcacc::lamPt(t2), mcacc::lamEta(t2), mcacc::lamPhi(t2), mcacc::lamMass(t2)),
                                 1.0f);
        }
        if (doMixLeg2) {
          fillReplacementControlMap(mcacc::v0Status(t1), mcacc::v0Status(t2), 2, true,
                                    ROOT::Math::PtEtaPhiMVector(mcacc::lamPt(t2), mcacc::lamEta(t2), mcacc::lamPhi(t2), mcacc::lamMass(t2)),
                                    1.0f);
          fillFixedLegControlMap(mcacc::v0Status(t1), mcacc::v0Status(t2), 2, true,
                                 ROOT::Math::PtEtaPhiMVector(mcacc::lamPt(t1), mcacc::lamEta(t1), mcacc::lamPhi(t1), mcacc::lamMass(t1)),
                                 1.0f);
        }

        if (doMixLeg1) {
          collectMatchesForReplacedLeg(t1, t2, colBin, curColIdx, matches1);
          limitMatchesToNEvents(matches1, nEvtMixing.value);
          downsampleMatches(matches1, static_cast<uint64_t>(t1.globalIndex()) ^ (splitmix64(static_cast<uint64_t>(t2.globalIndex())) + 0x111ULL) ^ splitmix64(static_cast<uint64_t>(curColIdx)));
        } else {
          matches1.clear();
        }
        if (doMixLeg2) {
          collectMatchesForReplacedLeg(t2, t1, colBin, curColIdx, matches2);
          limitMatchesToNEvents(matches2, nEvtMixing.value);
          downsampleMatches(matches2, static_cast<uint64_t>(t2.globalIndex()) ^ (splitmix64(static_cast<uint64_t>(t1.globalIndex())) + 0x222ULL) ^ splitmix64(static_cast<uint64_t>(curColIdx)));
        } else {
          matches2.clear();
        }

        // Do not fill TGT here. TGT has already been filled above as the
        // selected same-event target phase space, independent of replacement success.
        int nFill1 = 0;
        int nFill2 = 0;

        // count actual accepted fills for leg-1 replacement
        if (doMixLeg1) {
          for (auto const& m : matches1) {
            auto tX = V0sMC.iteratorAt(static_cast<uint64_t>(m.rowIndex));

            if (!selectionV0MC(tX)) {
              continue;
            }
            if (mcacc::v0Status(tX) != mcacc::v0Status(t1)) {
              continue;
            }
            if (!checkKinematicsMC(t1, tX)) {
              continue;
            }
            if (tX.globalIndex() == t1.globalIndex()) {
              continue;
            }
            if (tX.globalIndex() == t2.globalIndex()) {
              continue;
            }
            if (hasSharedDaughtersMC(tX, t1)) {
              continue;
            }
            if (hasSharedDaughtersMC(tX, t2)) {
              continue;
            }
            ++nFill1;
          }
        }

        // count actual accepted fills for leg-2 replacement
        if (doMixLeg2) {
          for (auto const& m : matches2) {
            auto tY = V0sMC.iteratorAt(static_cast<uint64_t>(m.rowIndex));

            if (!selectionV0MC(tY)) {
              continue;
            }
            if (mcacc::v0Status(tY) != mcacc::v0Status(t2)) {
              continue;
            }
            if (!checkKinematicsMC(t2, tY)) {
              continue;
            }
            if (tY.globalIndex() == t2.globalIndex()) {
              continue;
            }
            if (tY.globalIndex() == t1.globalIndex()) {
              continue;
            }
            if (hasSharedDaughtersMC(tY, t1)) {
              continue;
            }
            if (hasSharedDaughtersMC(tY, t2)) {
              continue;
            }
            ++nFill2;
          }
        }

        if (cfgV6CarryUnmatched) {
          const auto hasPendingSpace = [&]() {
            return cfgV6MaxPendingBranches.value <= 0 || static_cast<int>(v6Pending.mc.size()) < cfgV6MaxPendingBranches.value;
          };
          if (doMixLeg1 && nFill1 == 0 && hasPendingSpace()) {
            v6Pending.mc.push_back({storeV6CandidateMC(t1), storeV6CandidateMC(t2), colBin, 1, 0,
                                    static_cast<uint64_t>(t1.globalIndex()) ^ splitmix64(static_cast<uint64_t>(t2.globalIndex())) ^ splitmix64(static_cast<uint64_t>(curColIdx))});
            ++pendingAddedMC;
          }
          if (doMixLeg2 && nFill2 == 0 && hasPendingSpace()) {
            v6Pending.mc.push_back({storeV6CandidateMC(t2), storeV6CandidateMC(t1), colBin, 2, 0,
                                    static_cast<uint64_t>(t2.globalIndex()) ^ splitmix64(static_cast<uint64_t>(t1.globalIndex())) ^ splitmix64(static_cast<uint64_t>(curColIdx))});
            ++pendingAddedMC;
          }
        }

        if (nFill1 <= 0 && nFill2 <= 0) {
          continue;
        }
        // Residual-weight QA needs the same leg-specific REP normalization in MC.
        const float wSELeg1 = (nFill1 > 0) ? 1.0f / static_cast<float>(nFill1) : 0.0f;
        const float wSELeg2 = (nFill2 > 0) ? 1.0f / static_cast<float>(nFill2) : 0.0f;

        const int nActiveMixBranches = ((doMixLeg1 && nFill1 > 0) ? 1 : 0) +
                                       ((doMixLeg2 && nFill2 > 0) ? 1 : 0);
        float branchNorm = 1.0f;
        if (cfgMixLegMode.value == 2) {
          branchNorm = cfgV6CarryUnmatched ? 0.5f : 1.0f / static_cast<float>(nActiveMixBranches);
        }
        const float finalMixWeightLeg1 = branchNorm * wSELeg1;
        const float finalMixWeightLeg2 = branchNorm * wSELeg2;

        if (doMixLeg1 && nFill1 > 0) {
          for (auto const& m : matches1) {
            auto tX = V0sMC.iteratorAt(static_cast<uint64_t>(m.rowIndex));

            if (!selectionV0MC(tX)) {
              continue;
            }
            if (mcacc::v0Status(tX) != mcacc::v0Status(t1)) {
              continue;
            }
            if (!checkKinematicsMC(t1, tX)) {
              continue;
            }
            if (tX.globalIndex() == t1.globalIndex()) {
              continue;
            }
            if (tX.globalIndex() == t2.globalIndex()) {
              continue;
            }
            if (hasSharedDaughtersMC(tX, t1)) {
              continue;
            }
            if (hasSharedDaughtersMC(tX, t2)) {
              continue;
            }
            fillReplacementControlMap(mcacc::v0Status(tX), mcacc::v0Status(t2), 1, false,
                                      ROOT::Math::PtEtaPhiMVector(mcacc::lamPt(tX), mcacc::lamEta(tX), mcacc::lamPhi(tX), mcacc::lamMass(tX)),
                                      wSELeg1);
            // Fixed leg for MC leg1 replacement is original t2.
            // Fill only for successful replacement.
            fillFixedLegControlMap(mcacc::v0Status(tX), mcacc::v0Status(t2), 1, false,
                                   ROOT::Math::PtEtaPhiMVector(mcacc::lamPt(t2),
                                                               mcacc::lamEta(t2),
                                                               mcacc::lamPhi(t2),
                                                               mcacc::lamMass(t2)),
                                   wSELeg1);
            auto pX = ROOT::Math::PtEtaPhiMVector(mcacc::prPt(tX), mcacc::prEta(tX), mcacc::prPhi(tX),
                                                  o2::constants::physics::MassProton);
            auto lX = ROOT::Math::PtEtaPhiMVector(mcacc::lamPt(tX), mcacc::lamEta(tX), mcacc::lamPhi(tX),
                                                  mcacc::lamMass(tX));
            auto p2 = ROOT::Math::PtEtaPhiMVector(mcacc::prPt(t2), mcacc::prEta(t2), mcacc::prPhi(t2),
                                                  o2::constants::physics::MassProton);
            auto l2 = ROOT::Math::PtEtaPhiMVector(mcacc::lamPt(t2), mcacc::lamEta(t2), mcacc::lamPhi(t2),
                                                  mcacc::lamMass(t2));

            // const int ptype = pairTypeCode(mcacc::v0Status(tX), mcacc::v0Status(t2));
            const float meWeight = finalMixWeightLeg1;
            const float dPhi = deltaPhiMinusPiToPi(static_cast<float>(lX.Phi()), static_cast<float>(l2.Phi()));
            if (fillHistConfig.fillBasicQAHistos) {
              histos.fill(HIST("deltaPhiMix"), dPhi, meWeight);
            }
            const int s1 = mcacc::v0Status(tX);
            const int s2 = mcacc::v0Status(t2);

            if (s1 == 0 && s2 == 1) {
              fillHistograms(0, 1, lX, l2, pX, p2, 1, meWeight, 1, 1);
            } else if (s1 == 1 && s2 == 0) {
              fillHistograms(0, 1, l2, lX, p2, pX, 1, meWeight, 2, 1);
            } else {
              fillHistograms(s1, s2, lX, l2, pX, p2, 1, meWeight, 1, 1);
            }
          }
        }
        if (doMixLeg2 && nFill2 > 0) {
          for (auto const& m : matches2) {
            auto tY = V0sMC.iteratorAt(static_cast<uint64_t>(m.rowIndex));

            if (!selectionV0MC(tY)) {
              continue;
            }
            if (mcacc::v0Status(tY) != mcacc::v0Status(t2)) {
              continue;
            }
            if (!checkKinematicsMC(t2, tY)) {
              continue;
            }
            if (tY.globalIndex() == t2.globalIndex()) {
              continue;
            }
            if (tY.globalIndex() == t1.globalIndex()) {
              continue;
            }
            if (hasSharedDaughtersMC(tY, t1)) {
              continue;
            }
            if (hasSharedDaughtersMC(tY, t2)) {
              continue;
            }
            fillReplacementControlMap(mcacc::v0Status(t1), mcacc::v0Status(tY), 2, false,
                                      ROOT::Math::PtEtaPhiMVector(mcacc::lamPt(tY), mcacc::lamEta(tY), mcacc::lamPhi(tY), mcacc::lamMass(tY)),
                                      wSELeg2);
            // Fixed leg for MC leg2 replacement is original t1.
            // Fill only for successful replacement.
            fillFixedLegControlMap(mcacc::v0Status(t1), mcacc::v0Status(tY), 2, false,
                                   ROOT::Math::PtEtaPhiMVector(mcacc::lamPt(t1),
                                                               mcacc::lamEta(t1),
                                                               mcacc::lamPhi(t1),
                                                               mcacc::lamMass(t1)),
                                   wSELeg2);
            auto p1 = ROOT::Math::PtEtaPhiMVector(mcacc::prPt(t1), mcacc::prEta(t1), mcacc::prPhi(t1),
                                                  o2::constants::physics::MassProton);
            auto l1 = ROOT::Math::PtEtaPhiMVector(mcacc::lamPt(t1), mcacc::lamEta(t1), mcacc::lamPhi(t1),
                                                  mcacc::lamMass(t1));
            auto pY = ROOT::Math::PtEtaPhiMVector(mcacc::prPt(tY), mcacc::prEta(tY), mcacc::prPhi(tY),
                                                  o2::constants::physics::MassProton);
            auto lY = ROOT::Math::PtEtaPhiMVector(mcacc::lamPt(tY), mcacc::lamEta(tY), mcacc::lamPhi(tY),
                                                  mcacc::lamMass(tY));

            // const int ptype = pairTypeCode(mcacc::v0Status(t1), mcacc::v0Status(tY));
            const float meWeight = finalMixWeightLeg2;
            const float dPhi = deltaPhiMinusPiToPi(static_cast<float>(l1.Phi()), static_cast<float>(lY.Phi()));
            if (fillHistConfig.fillBasicQAHistos) {
              histos.fill(HIST("deltaPhiMix"), dPhi, meWeight);
            }
            const int s1 = mcacc::v0Status(t1);
            const int s2 = mcacc::v0Status(tY);

            if (s1 == 0 && s2 == 1) {
              fillHistograms(0, 1, l1, lY, p1, pY, 1, meWeight, 2, 2);
            } else if (s1 == 1 && s2 == 0) {
              fillHistograms(0, 1, lY, l1, pY, p1, 1, meWeight, 1, 2);
            } else {
              fillHistograms(s1, s2, l1, lY, p1, pY, 1, meWeight, 2, 2);
            }
          }
        }
      }
    }
    if (cfgV6LogPending) {
      LOGF(info, "MEV6 MC pending branches: carriedIn=%zu matched=%zu expired=%zu newlyPropagated=%zu carriedToNext=%zu",
           pendingAtStartMC, pendingMatchedMC, pendingExpiredMC, pendingAddedMC, v6Pending.mc.size());
    }
  }
  PROCESS_SWITCH(lambdaspincorrderived, processMCMEV6, "Process MC ME v6 with radius buffer", false);

  Preslice<aod::LambdaGenEffs> effGenPerEvent = aod::lambdageneff::lambdaeventmcId;

  void processPairEfficiency(EventCandidatesMC const& collisions, AllTrackCandidatesMC const& V0sMC,
                             aod::LambdaGenEffs const& genEff, aod::LambdaMatchEffs const& matchEff)
  {
    // Efficiency is evaluated before any mixing-pool/replacement requirement.
    // Use the same phi convention in single-particle and pair histograms.
    const auto wrapPhi = [](double phi) {
      const double wrapped = std::remainder(phi, 2. * TMath::Pi());
      return wrapped >= TMath::Pi() ? wrapped - 2. * TMath::Pi() : wrapped;
    };
    std::unordered_map<int64_t, int64_t> motherByReco;
    for (const auto& match : matchEff) {
      motherByReco.emplace(match.lambdapairmcId(), match.matchedMotherId());
    }
    for (const auto& event : collisions) {
      histos.fill(HIST("PairEff/Events"), 0.5);
      const auto reco = V0sMC.sliceBy(tracksPerCollisionV0mc, event.globalIndex());
      // Deduplicate true pairs, not reconstructed candidates: any valid combination suffices.
      std::set<std::pair<int64_t, int64_t>> acceptedPairs;
      std::set<int64_t> acceptedMothers;
      for (const auto& first : reco) {
        if (!selectionV0MC(first)) {
          continue;
        }
        const auto foundFirst = motherByReco.find(first.globalIndex());
        if (foundFirst == motherByReco.end() || foundFirst->second < 0) {
          continue;
        }
        // A selected, truth-matched candidate is enough for single efficiency.
        // No second candidate or pair/shared-daughter cut is required here.
        acceptedMothers.emplace(foundFirst->second);
        for (const auto& second : reco) {
          if (second.globalIndex() <= first.globalIndex() || !selectionV0MC(second) ||
              hasSharedDaughtersMC(first, second)) {
            continue;
          }
          const auto foundSecond = motherByReco.find(second.globalIndex());
          if (foundSecond == motherByReco.end() || foundSecond->second < 0 ||
              foundSecond->second == foundFirst->second) {
            continue;
          }
          acceptedPairs.emplace(std::min(foundFirst->second, foundSecond->second),
                                std::max(foundFirst->second, foundSecond->second));
        }
      }
      const auto truth = genEff.sliceBy(effGenPerEvent, event.globalIndex());
      for (const auto& first : truth) {
        const ROOT::Math::PtEtaPhiMVector p1(first.truthPt(), first.truthEta(), first.truthPhi(), first.truthMass());
        if (p1.Pt() < ptMin || p1.Pt() > ptMax || std::abs(p1.Eta()) > v0eta || std::abs(p1.Rapidity()) > rapidity) {
          continue;
        }
        // Each generated particle contributes once, outside the pair loop.
        // Numerator uses the same truth coordinates as the denominator.
        const bool singleMatched = acceptedMothers.count(first.truthMotherId()) != 0;
        const double singlePhi = wrapPhi(p1.Phi());
        if (first.truthStatus() == 0) {
          histos.fill(HIST("SingleEff/GenLambda"), p1.Pt(), p1.Eta(), singlePhi);
          if (singleMatched) {
            histos.fill(HIST("SingleEff/MatchedLambda"), p1.Pt(), p1.Eta(), singlePhi);
          }
        } else if (first.truthStatus() == 1) {
          histos.fill(HIST("SingleEff/GenAntiLambda"), p1.Pt(), p1.Eta(), singlePhi);
          if (singleMatched) {
            histos.fill(HIST("SingleEff/MatchedAntiLambda"), p1.Pt(), p1.Eta(), singlePhi);
          }
        }
        for (const auto& second : truth) {
          if (second.globalIndex() <= first.globalIndex()) {
            continue;
          }
          const ROOT::Math::PtEtaPhiMVector p2(second.truthPt(), second.truthEta(), second.truthPhi(), second.truthMass());
          if (p2.Pt() < ptMin || p2.Pt() > ptMax || std::abs(p2.Eta()) > v0eta || std::abs(p2.Rapidity()) > rapidity) {
            continue;
          }
          // Same species: descending truth pT, then truth ID. UL: Lambda first.
          const bool swapLegs = first.truthStatus() != second.truthStatus()
                                  ? first.truthStatus() == 1
                                  : (p2.Pt() > p1.Pt() || (p2.Pt() == p1.Pt() && second.truthMotherId() < first.truthMotherId()));
          const double pt1 = swapLegs ? p2.Pt() : p1.Pt();
          const double pt2 = swapLegs ? p1.Pt() : p2.Pt();
          // Keep y and phi attached to the same ordered legs as pT.
          const double y1 = swapLegs ? p2.Rapidity() : p1.Rapidity();
          const double y2 = swapLegs ? p1.Rapidity() : p2.Rapidity();
          const double phi1 = wrapPhi(swapLegs ? p2.Phi() : p1.Phi());
          const double phi2 = wrapPhi(swapLegs ? p1.Phi() : p2.Phi());
          const double dphi = std::remainder(p1.Phi() - p2.Phi(), 2. * TMath::Pi());
          const double dr = std::hypot(p1.Rapidity() - p2.Rapidity(), dphi);
          const double cent = mcacc::cent(event);
          const int channel = first.truthStatus() + second.truthStatus();
          const bool matched = acceptedPairs.count({std::min(first.truthMotherId(), second.truthMotherId()),
                                                    std::max(first.truthMotherId(), second.truthMotherId())}) != 0;
          histos.fill(HIST("PairEff/GenCounts"), channel + 0.5);
          if (matched) {
            histos.fill(HIST("PairEff/MatchedCounts"), channel + 0.5);
          }
          if (channel == 0) {
            histos.fill(HIST("PairEff/GenLL"), pt1, pt2, dr, cent, y1, y2, phi1, phi2);
            if (matched) {
              histos.fill(HIST("PairEff/MatchedLL"), pt1, pt2, dr, cent, y1, y2, phi1, phi2);
            }
          } else if (channel == 1) {
            histos.fill(HIST("PairEff/GenUL"), pt1, pt2, dr, cent, y1, y2, phi1, phi2);
            if (matched) {
              histos.fill(HIST("PairEff/MatchedUL"), pt1, pt2, dr, cent, y1, y2, phi1, phi2);
            }
          } else {
            histos.fill(HIST("PairEff/GenAA"), pt1, pt2, dr, cent, y1, y2, phi1, phi2);
            if (matched) {
              histos.fill(HIST("PairEff/MatchedAA"), pt1, pt2, dr, cent, y1, y2, phi1, phi2);
            }
          }
        }
      }
    }
  }
  PROCESS_SWITCH(lambdaspincorrderived, processPairEfficiency, "Compute truth-matched same-event Lambda pair efficiency", false);

  // =====================================================================================
  // Lambda-Lambda spin correlation for pairs inside the same V0 jet.
  // Input: aod::LambdaJets, produced by lambdaspincorrelation with processDataWithJets.
  // Each stored jet points (array index) to the LambdaPairs rows that are its constituents.
  // =====================================================================================
  static constexpr float JetRadiusScale = 100.f; // PWGJE stores the jet radius as R x 100

  template <typename T>
  static ROOT::Math::PtEtaPhiMVector lambdaVector(T const& v0)
  {
    return ROOT::Math::PtEtaPhiMVector(v0.lambdaPt(), v0.lambdaEta(), v0.lambdaPhi(), v0.lambdaMass());
  }

  template <typename T>
  static ROOT::Math::PtEtaPhiMVector protonVector(T const& v0)
  {
    return ROOT::Math::PtEtaPhiMVector(v0.protonPt(), v0.protonEta(), v0.protonPhi(), o2::constants::physics::MassProton);
  }

  template <typename TJet>
  bool selectJet(TJet const& jet)
  {
    const float jetR = jet.jetR() / JetRadiusScale;
    if (!jetConfiguration.jetRadii.value.empty()) {
      bool radiusAccepted = false;
      for (const auto& radius : jetConfiguration.jetRadii.value) {
        if (jet.jetR() == static_cast<int>(std::lround(radius * JetRadiusScale))) {
          radiusAccepted = true;
          break;
        }
      }
      if (!radiusAccepted) {
        return false;
      }
    }
    if (jet.jetPt() < jetConfiguration.jetPtMin || jet.jetPt() > jetConfiguration.jetPtMax) {
      return false;
    }
    const float jetEtaMax = jetConfiguration.useFiducialEta ? jetConfiguration.jetEtaMax - jetR : jetConfiguration.jetEtaMax.value;
    return std::abs(jet.jetEta()) < jetEtaMax;
  }

  // Lambda/AntiLambda constituents of the jet that pass the standard selection (selectionV0) and the in-jet cuts
  template <typename TJet>
  void getSelectedLambdasInJet(TJet const& jet, std::vector<AllTrackCandidates::iterator>& selected, bool fillQA)
  {
    selected.clear();
    for (const auto& v0 : jet.template lambdaPairs_as<AllTrackCandidates>()) {
      if (!selectionV0(v0)) {
        continue;
      }
      const float z = v0.lambdaPt() / jet.jetPt();
      const float deltaEta = v0.lambdaEta() - jet.jetEta();
      const float deltaPhi = deltaPhiMinusPiToPi(v0.lambdaPhi(), jet.jetPhi());
      const float deltaRLambdaJet = std::sqrt(deltaEta * deltaEta + deltaPhi * deltaPhi);
      if (z < jetConfiguration.minZLambda) {
        continue;
      }
      if (jetConfiguration.maxDeltaRLambdaJet > 0.f && deltaRLambdaJet > jetConfiguration.maxDeltaRLambdaJet) {
        continue;
      }
      if (fillQA) {
        histos.fill(HIST("hLambdaJetDeltaRZ"), deltaRLambdaJet, z, jet.jetR() / JetRadiusScale);
      }
      selected.push_back(v0);
    }
  }

  // cos(Delta theta) between the two (anti)protons in their (anti)Lambda rest frames,
  // same definitions as in fillHistograms (cosDef = 0: lab -> Lambda RF, otherwise lab -> pair RF -> Lambda RF)
  double getCosThetaDiff(const ROOT::Math::PtEtaPhiMVector& particle1, const ROOT::Math::PtEtaPhiMVector& particle2,
                         const ROOT::Math::PtEtaPhiMVector& daughpart1, const ROOT::Math::PtEtaPhiMVector& daughpart2)
  {
    const double lambda1Mass = usePDGM ? o2::constants::physics::MassLambda : particle1.M();
    const double lambda2Mass = usePDGM ? o2::constants::physics::MassLambda : particle2.M();
    const auto particle1Dummy = ROOT::Math::PtEtaPhiMVector(particle1.Pt(), particle1.Eta(), particle1.Phi(), lambda1Mass);
    const auto particle2Dummy = ROOT::Math::PtEtaPhiMVector(particle2.Pt(), particle2.Eta(), particle2.Phi(), lambda2Mass);

    double cosThetaDiff = 0.;
    if (cosDef == 0) {
      ROOT::Math::Boost boostL1LabToRF{particle1Dummy.BoostToCM()};
      ROOT::Math::Boost boostL2LabToRF{particle2Dummy.BoostToCM()};
      cosThetaDiff = boostL1LabToRF(daughpart1).Vect().Unit().Dot(boostL2LabToRF(daughpart2).Vect().Unit());
    } else {
      const auto pairDummy = particle1Dummy + particle2Dummy;
      ROOT::Math::Boost boostPairToCM{pairDummy.BoostToCM()};
      ROOT::Math::Boost boostLambda1ToCM{boostPairToCM(particle1Dummy).BoostToCM()};
      ROOT::Math::Boost boostLambda2ToCM{boostPairToCM(particle2Dummy).BoostToCM()};
      const auto proton1LambdaRF = boostLambda1ToCM(boostPairToCM(daughpart1));
      const auto proton2LambdaRF = boostLambda2ToCM(boostPairToCM(daughpart2));
      cosThetaDiff = proton1LambdaRF.Vect().Unit().Dot(proton2LambdaRF.Vect().Unit());
    }
    // same overflow convention as fillHistograms
    if (cosThetaDiff > 1.0) {
      cosThetaDiff = 111.0;
    }
    if (cosThetaDiff < -1.0) {
      cosThetaDiff = -111.0;
    }
    return cosThetaDiff;
  }

  // tag = v0Status (0 = Lambda, 1 = AntiLambda); unlike-sign pairs are always filled as (Lambda, AntiLambda).
  // DeltaR(Lambda, Lambda) = sqrt(Delta y^2 + Delta phi^2), Delta phi in [-pi, pi).
  template <bool isMixed>
  void fillJetPairHistograms(int tag1, int tag2,
                             const ROOT::Math::PtEtaPhiMVector& particle1, const ROOT::Math::PtEtaPhiMVector& particle2,
                             const ROOT::Math::PtEtaPhiMVector& daughpart1, const ROOT::Math::PtEtaPhiMVector& daughpart2,
                             float jetPt, float jetR, float weight)
  {
    if (tag1 == 1 && tag2 == 0) {
      fillJetPairHistograms<isMixed>(tag2, tag1, particle2, particle1, daughpart2, daughpart1, jetPt, jetR, weight);
      return;
    }
    const double cosThetaDiff = getCosThetaDiff(particle1, particle2, daughpart1, daughpart2);
    const double deltaRap = std::abs(particle1.Rapidity() - particle2.Rapidity());
    const double deltaPhi = deltaPhiMinusPiToPi(particle1.Phi(), particle2.Phi());
    const double deltaR = std::sqrt(deltaRap * deltaRap + deltaPhi * deltaPhi);
    const double pairWeight = weight * getNUAWeight(tag1, particle1.Phi(), particle1.Eta()) * getNUAWeight(tag2, particle2.Phi(), particle2.Eta());
    if (!std::isfinite(pairWeight) || pairWeight <= 0.0) {
      return;
    }
    if constexpr (isMixed) {
      if (tag1 == 0 && tag2 == 0) {
        histos.fill(HIST("hSparseLambdaLambdaJetMixed"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, jetPt, jetR, pairWeight);
      } else if (tag1 == 0 && tag2 == 1) {
        histos.fill(HIST("hSparseLambdaAntiLambdaJetMixed"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, jetPt, jetR, pairWeight);
      } else if (tag1 == 1 && tag2 == 1) {
        histos.fill(HIST("hSparseAntiLambdaAntiLambdaJetMixed"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, jetPt, jetR, pairWeight);
      }
    } else {
      if (tag1 == 0 && tag2 == 0) {
        histos.fill(HIST("hSparseLambdaLambdaJet"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, jetPt, jetR, pairWeight);
      } else if (tag1 == 0 && tag2 == 1) {
        histos.fill(HIST("hSparseLambdaAntiLambdaJet"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, jetPt, jetR, pairWeight);
      } else if (tag1 == 1 && tag2 == 1) {
        histos.fill(HIST("hSparseAntiLambdaAntiLambdaJet"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, jetPt, jetR, pairWeight);
      }
    }
  }

  // Lambda pairs inside the same selected V0 jet.
  // Same event (SE): all pairs of selected Lambdas that are constituents of the same selected jet.
  // Mixed event (ME, if jetConfiguration.doMixing): one leg of each in-jet SE pair is replaced by a
  // kinematically matching (checkKinematics) Lambda of the same species from up to nEvtMixing earlier
  // events of the same (vz, centrality) class; with mixRequireInJet the replacement must be inside a
  // selected jet with the same R. Each SE pair carries a total ME weight of 1 (1 / number of
  // replacements), as in processMEV3. SE and ME use the same event loop and selections.
  void processDataJets(EventCandidates const& collisions, AllTrackCandidates const& V0s, aod::LambdaJets const& jets)
  {
    struct MixLambda {
      int64_t rowIndex; // row of LambdaPairs
      int jetR;         // R x 100 of the jet containing the Lambda (-1 if not required to be in a jet)
    };
    std::vector<std::deque<std::vector<MixLambda>>> eventPools(colBinning.getAllBinsCount());

    // cfgMixLegMode as in processMEV3: 0 = replace leg 1, 1 = replace leg 2, 2 = both one-leg replacements
    constexpr int MixLeg1 = 0;
    constexpr int MixLeg2 = 1;
    constexpr int MixBothLegs = 2;
    const bool doMixing = jetConfiguration.doMixing.value;
    const bool doMixLeg1 = (cfgMixLegMode.value == MixLeg1 || cfgMixLegMode.value == MixBothLegs);
    const bool doMixLeg2 = (cfgMixLegMode.value == MixLeg2 || cfgMixLegMode.value == MixBothLegs);
    const bool requireInJet = jetConfiguration.mixRequireInJet.value;

    std::vector<AllTrackCandidates::iterator> lambdasInJet;
    std::vector<int64_t> replacementsLeg1, replacementsLeg2;

    // LambdaJets rows of each LambdaEvents row (grouped here rather than with a Preslice data member:
    // the task is at the framework limit of 99 data members)
    std::unordered_map<int64_t, std::vector<int64_t>> jetRowsPerEvent;
    for (const auto& jet : jets) {
      jetRowsPerEvent[jet.lambdaEventId()].push_back(jet.globalIndex());
    }
    const std::vector<int64_t> noJets{};

    for (const auto& collision : collisions) {
      const int bin = doMixing ? colBinning.getBin(std::make_tuple(collision.posz(), collision.cent())) : -1;
      const bool mixThisEvent = doMixing && bin >= 0;
      std::vector<MixLambda> currentEvent; // candidates of this event offered to later events for mixing

      if (mixThisEvent && !requireInJet) {
        for (const auto& v0 : V0s.sliceBy(tracksPerCollisionV0, collision.globalIndex())) {
          if (selectionV0(v0)) {
            currentEvent.push_back(MixLambda{v0.globalIndex(), -1});
          }
        }
      }

      const auto jetRows = jetRowsPerEvent.find(collision.globalIndex());
      for (const auto jetRow : (jetRows != jetRowsPerEvent.end() ? jetRows->second : noJets)) {
        const auto jet = jets.iteratorAt(jetRow);
        if (!selectJet(jet)) {
          continue;
        }
        const float jetR = jet.jetR() / JetRadiusScale;
        histos.fill(HIST("hJetPtR"), jet.jetPt(), jetR);
        histos.fill(HIST("hJetEtaPhi"), jet.jetEta(), phi0To2Pi(jet.jetPhi()));
        getSelectedLambdasInJet(jet, lambdasInJet, true);
        histos.fill(HIST("hNLambdaInJet"), lambdasInJet.size(), jet.jetPt());
        if (mixThisEvent && requireInJet) {
          for (const auto& v0 : lambdasInJet) {
            currentEvent.push_back(MixLambda{v0.globalIndex(), jet.jetR()});
          }
        }

        for (size_t i = 0; i < lambdasInJet.size(); ++i) {
          for (size_t j = i + 1; j < lambdasInJet.size(); ++j) {
            const auto& t1 = lambdasInJet[i];
            const auto& t2 = lambdasInJet[j];
            if (hasSharedDaughters(t1, t2)) {
              continue;
            }
            // same event
            fillJetPairHistograms<false>(t1.v0Status(), t2.v0Status(), lambdaVector(t1), lambdaVector(t2),
                                         protonVector(t1), protonVector(t2), jet.jetPt(), jetR, 1.f);

            // mixed event
            if (!mixThisEvent || eventPools[bin].empty()) {
              continue;
            }
            replacementsLeg1.clear();
            replacementsLeg2.clear();
            for (const auto& mixEvent : eventPools[bin]) {
              for (const auto& cand : mixEvent) {
                if (requireInJet && cand.jetR != jet.jetR()) {
                  continue;
                }
                auto tX = V0s.iteratorAt(cand.rowIndex);
                if (doMixLeg1 && checkKinematics(t1, tX) && !hasSharedDaughters(tX, t2)) {
                  replacementsLeg1.push_back(cand.rowIndex);
                }
                if (doMixLeg2 && checkKinematics(t2, tX) && !hasSharedDaughters(tX, t1)) {
                  replacementsLeg2.push_back(cand.rowIndex);
                }
              }
            }
            const size_t nReplacements = replacementsLeg1.size() + replacementsLeg2.size();
            histos.fill(HIST("hNMEperSEJet"), nReplacements);
            if (nReplacements == 0) {
              continue;
            }
            const float mixWeight = 1.f / static_cast<float>(nReplacements);
            for (const auto& row : replacementsLeg1) {
              auto tX = V0s.iteratorAt(row);
              fillJetPairHistograms<true>(tX.v0Status(), t2.v0Status(), lambdaVector(tX), lambdaVector(t2),
                                          protonVector(tX), protonVector(t2), jet.jetPt(), jetR, mixWeight);
            }
            for (const auto& row : replacementsLeg2) {
              auto tX = V0s.iteratorAt(row);
              fillJetPairHistograms<true>(t1.v0Status(), tX.v0Status(), lambdaVector(t1), lambdaVector(tX),
                                          protonVector(t1), protonVector(tX), jet.jetPt(), jetR, mixWeight);
            }
          }
        }
      }

      // the current event becomes available for mixing only after its own pairs were processed
      if (mixThisEvent && !currentEvent.empty()) {
        eventPools[bin].push_back(std::move(currentEvent));
        if (static_cast<int>(eventPools[bin].size()) > nEvtMixing) {
          eventPools[bin].pop_front();
        }
      }
    }
  }
  PROCESS_SWITCH(lambdaspincorrderived, processDataJets, "Process data: SE (and ME if jetConfiguration.doMixing) for Lambda pairs inside the same V0 jet (needs LambdaJets)", false);

  void endOfStream(EndOfStreamContext&)
  {
    if (cfgV6LogPending) {
      LOGF(info, "MEV6 end of stream: unmatchedData=%zu unmatchedMC=%zu", v6Pending.data.size(), v6Pending.mc.size());
    }
    v6Pending.data.clear();
    v6Pending.mc.clear();
  }
};
WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<lambdaspincorrderived>(cfgc)};
}
