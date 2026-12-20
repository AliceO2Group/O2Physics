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

/// \file taskLambdaSpinCorrJet.cxx
/// \brief Lambda-Lambda spin correlation for pairs inside the same V0 jet, directly from AO2Ds
///
/// Jets: PWGJE V0 jet finder (o2-analysis-je-jet-finder-v0-data-charged, run with candPDG = 3122).
/// The jet pT is background subtracted, pT - rho * area (jetConfiguration.subtractRho), with rho from the
/// PWGJE rho estimator (o2-analysis-je-estimator-rho, processChargedCollisions), which must be in the workflow.
/// The event and Lambda selections are those of processData in taskLambdaSpinCorr.cxx.
///
/// \author Ravindra Singh <ravindra.singh@cern.ch>

#include "PWGJE/DataModel/Jet.h"
#include "PWGJE/DataModel/JetReducedData.h"
#include "PWGJE/DataModel/JetSubtraction.h"
#include "PWGLF/DataModel/LFStrangenessTables.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/CCDB/RCTSelectionFlags.h"
#include "Common/Core/RecoDecay.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/ASoAHelpers.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisTask.h>
#include <Framework/BinningPolicy.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <Math/GenVector/Boost.h>
#include <Math/Vector4D.h> // IWYU pragma: keep (do not replace with Math/Vector4Dfwd.h)
#include <Math/Vector4Dfwd.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::aod::rctsel;

struct TaskLambdaSpinCorrJet {

  struct : ConfigurableGroup {
    Configurable<bool> requireRCTFlagChecker{"requireRCTFlagChecker", true, "Check event quality in run condition table"};
    Configurable<std::string> cfgEvtRCTFlagCheckerLabel{"cfgEvtRCTFlagCheckerLabel", "CBT_hadronPID", "Evt sel: RCT flag checker label"};
    Configurable<bool> cfgEvtRCTFlagCheckerZDCCheck{"cfgEvtRCTFlagCheckerZDCCheck", false, "Evt sel: RCT flag checker ZDC check"};
    Configurable<bool> cfgEvtRCTFlagCheckerLimitAcceptAsBad{"cfgEvtRCTFlagCheckerLimitAcceptAsBad", true, "Evt sel: RCT flag checker treat Limited Acceptance As Bad"};
  } rctCut;

  // Event selection
  Configurable<int> cfgCutOccupancy{"cfgCutOccupancy", 2000, "Occupancy cut"};
  Configurable<bool> additionalEvSel{"additionalEvSel", false, "Apply kNoSameBunchPileup and kIsGoodZvtxFT0vsPV"};
  Configurable<bool> additionalEvSel3{"additionalEvSel3", false, "Apply kNoTimeFrameBorder and kNoITSROFrameBorder"};
  Configurable<bool> useNoITSROFrameBorder{"useNoITSROFrameBorder", true, "Include kNoITSROFrameBorder in additionalEvSel3; sel8 already contains it except for pp 2026"};
  Configurable<bool> additionalEvSel4{"additionalEvSel4", false, "Apply kNoCollInTimeRangeStandard"};
  Configurable<bool> additionalEvSel5{"additionalEvSel5", false, "Apply kIsGoodITSLayersAll"};
  Configurable<float> cfgCutVertex{"cfgCutVertex", 10.0f, "Accepted z-vertex range"};
  Configurable<float> cfgCutCentralityMax{"cfgCutCentralityMax", 50.0f, "Accepted maximum Centrality (FT0C)"};
  Configurable<float> cfgCutCentralityMin{"cfgCutCentralityMin", 30.0f, "Accepted minimum Centrality (FT0C)"};

  // Event mixing
  ConfigurableAxis axisVertex{"axisVertex", {5, -10, 10}, "vertex axis for bin"};
  ConfigurableAxis axisMultiplicityClass{"axisMultiplicityClass", {8, 0, 80}, "multiplicity percentile for bin"};
  Configurable<int> nMix{"nMix", 5, "number of event mixing"};
  Configurable<float> ptMix{"ptMix", 1.0, "pt cut on mixing"};
  Configurable<float> etaMix{"etaMix", 0.4, "eta cut on mixing"};
  Configurable<float> phiMix{"phiMix", 0.2, "phi cut on mixing"};

  // V0 selection
  Configurable<float> confV0PtMin{"confV0PtMin", 0.f, "Minimum transverse momentum of V0"};
  Configurable<float> confV0PtMax{"confV0PtMax", 1000.f, "Maximum transverse momentum of V0"};
  Configurable<float> confV0Rap{"confV0Rap", 0.8f, "Rapidity range of V0"};
  Configurable<float> confV0DCADaughMax{"confV0DCADaughMax", 0.2f, "Maximum DCA between the V0 daughters"};
  Configurable<double> confV0CPAMin{"confV0CPAMin", 0.9998f, "Minimum CPA of V0"};
  Configurable<float> confV0TranRadV0Min{"confV0TranRadV0Min", 1.5f, "Minimum transverse radius"};
  Configurable<float> confV0TranRadV0Max{"confV0TranRadV0Max", 100.f, "Maximum transverse radius"};
  Configurable<double> cMaxV0DCA{"cMaxV0DCA", 1.2, "Maximum V0 DCA to PV"};
  Configurable<float> cMinV0DCAPr{"cMinV0DCAPr", 0.05, "Minimum V0 daughters DCA to PV for Pr"};
  Configurable<float> cMinV0DCAPi{"cMinV0DCAPi", 0.05, "Minimum V0 daughters DCA to PV for Pi"};
  Configurable<float> cMaxV0LifeTime{"cMaxV0LifeTime", 20, "Maximum V0 life time"};

  // V0 daughter selection
  Configurable<float> confDaughEta{"confDaughEta", 0.8f, "V0 Daugh sel: max eta"};
  Configurable<float> cfgDaughPrPt{"cfgDaughPrPt", 0.4, "minimum daughter proton pt"};
  Configurable<float> cfgDaughPiPt{"cfgDaughPiPt", 0.2, "minimum daughter pion pt"};
  Configurable<float> confDaughTPCnclsMin{"confDaughTPCnclsMin", 50.f, "V0 Daugh sel: Min. nCls TPC"};
  Configurable<int> cfgDaughTPCCrossedRows{"cfgDaughTPCCrossedRows", 70, "V0 Daugh sel: Min. TPC crossed rows"};
  Configurable<float> confDaughPIDCuts{"confDaughPIDCuts", 3, "PID selections for Lambda daughters"};

  // Jet selection
  struct : ConfigurableGroup {
    std::string prefix = "jetConfiguration";
    Configurable<std::vector<float>> jetRadii{"jetRadii", std::vector<float>{}, "Accepted jet radii R (empty: all radii of the jet finder)"};
    Configurable<bool> subtractRho{"subtractRho", true, "Jet pT = pT - rho * area for the jet pT cut and axis (false: raw jet pT)"};
    Configurable<float> jetPtMin{"jetPtMin", 5.f, "Minimum jet pT (GeV/c), background subtracted if subtractRho"};
    Configurable<float> jetPtMax{"jetPtMax", 1000.f, "Maximum jet pT (GeV/c), background subtracted if subtractRho"};
    Configurable<float> jetEtaMax{"jetEtaMax", 0.9f, "Track acceptance |eta|, used for the jet eta cut"};
    Configurable<bool> useFiducialEta{"useFiducialEta", true, "Jet axis inside |eta| < jetEtaMax - R (false: |eta| < jetEtaMax)"};
    Configurable<bool> doMixing{"doMixing", true, "Also fill the mixed-event in-jet sparses"};
    Configurable<bool> mixRequireInJet{"mixRequireInJet", true, "Mixed event: the replacing Lambda must be inside a selected jet with the same R (false: any selected Lambda)"};
    ConfigurableAxis configthnAxisJetPt{"configthnAxisJetPt", {VARIABLE_WIDTH, 5.0, 10.0, 15.0, 20.0, 30.0, 50.0, 200.0}, "#it{p}_{T,jet} (GeV/#it{c})"};
    ConfigurableAxis configthnAxisJetR{"configthnAxisJetR", {VARIABLE_WIDTH, 0.15, 0.25, 0.35, 0.45, 0.55, 0.65}, "jet #it{R}"};
    ConfigurableAxis configthnAxisJetPairDeltaR{"configthnAxisJetPairDeltaR", {VARIABLE_WIDTH, 0.0, 0.1, 0.2, 0.3, 0.4, 0.6, 0.8, 1.2}, "#Delta#it{R}_{#Lambda#Lambda}"};
  } jetConfiguration;

  // Pair observables
  Configurable<int> cosCalculation{"cosCalculation", 0, "0 = cos of the angle between the two protons, 1 = product of their cos with respect to the Lambda direction in the pair rest frame"};
  Configurable<int> iMNbins{"iMNbins", 100, "Number of bins in invariant mass"};
  Configurable<float> lbinIM{"lbinIM", 1.0, "lower bin value in IM histograms"};
  Configurable<float> hbinIM{"hbinIM", 1.2, "higher bin value in IM histograms"};
  ConfigurableAxis configcentAxis{"configcentAxis", {VARIABLE_WIDTH, 0.0, 10.0, 40.0, 80.0}, "Centrality FT0C"};
  ConfigurableAxis configthnAxisPol{"configthnAxisPol", {VARIABLE_WIDTH, -1.0, -0.6, -0.2, 0, 0.2, 0.4, 0.8}, "Pol"};

  HistogramRegistry histos{"histos", {}, OutputObjHandlingPolicy::AnalysisObject};
  RCTFlagsChecker rctChecker;

  Filter collisionFilter = nabs(aod::collision::posZ) < cfgCutVertex;
  Filter centralityFilter = (nabs(aod::cent::centFT0C) < cfgCutCentralityMax && nabs(aod::cent::centFT0C) > cfgCutCentralityMin);

  using EventCandidates = soa::Filtered<soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Cs>>;
  using AllTrackCandidates = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection, aod::pidTPCFullPi, aod::pidTPCFullPr>;
  using ResoV0s = aod::V0Datas;
  using V0JetsWithConstituents = soa::Join<aod::V0ChargedJets, aod::V0ChargedJetConstituents>;
  // rho of each JCollision (rows of BkgChargedRhos are 1:1 with JCollisions, which are 1:1 with aod::Collisions)
  using JetCollisionRhos = soa::Join<aod::JCollisionPIs, aod::BkgChargedRhos>;
  using BinningType = ColumnBinningPolicy<aod::collision::PosZ, aod::cent::CentFT0C>;
  BinningType colBinning{{axisVertex, axisMultiplicityClass}};
  Preslice<aod::V0Datas> v0sPerCollision = aod::v0data::collisionId;
  // JCollisions are produced 1:1 with aod::Collisions by o2-analysis-je-jet-deriveddata-producer,
  // hence jet.collisionId() == collision.globalIndex(); the jet V0 constituents (candidatesIds) are rows of aod::V0Datas
  Preslice<V0JetsWithConstituents> jetsPerCollision = aod::jet::collisionId;

  static constexpr float JetRadiusScale = 100.f; // PWGJE stores the jet radius as R x 100
  static constexpr float MinCrossedRowsOverFindable = 0.8f;

  // Jet-radius classes of the in-jet sparses: R <= 0.2, 0.2 < R <= 0.4, 0.4 < R <= 0.6 (jets with R > 0.6 are not filled)
  static constexpr int NJetRClasses = 3;
  static constexpr std::array<int, NJetRClasses> JetRClassMax = {20, 40, 60}; // upper edge of each class, R x 100
  static constexpr std::array<std::string_view, NJetRClasses> JetRClassDir = {"JetR02", "JetR04", "JetR06"};

  struct JetLambda {
    ROOT::Math::PxPyPzMVector lambda; // Lambda or AntiLambda
    ROOT::Math::PxPyPzMVector proton; // proton or antiproton daughter
    int status = -1;                  // 0 = Lambda, 1 = AntiLambda
    int64_t posTrackId = -1;
    int64_t negTrackId = -1;
    int jetR = -1; // R x 100 of the jet containing the candidate (-1: not taken from a jet)
  };

  void init(InitContext&)
  {
    rctChecker.init(rctCut.cfgEvtRCTFlagCheckerLabel, rctCut.cfgEvtRCTFlagCheckerZDCCheck, rctCut.cfgEvtRCTFlagCheckerLimitAcceptAsBad);

    histos.add("hRhoCent", "Selected events;centrality FT0C (%);#rho (GeV/#it{c} per unit area)", kTH2F, {{110, -5.0, 105.0}, {300, 0.0, 300.0}});
    histos.add("hJetPtRawSub", "Jets in the R and #eta acceptance;#it{p}_{T,jet}^{raw} (GeV/#it{c});#it{p}_{T,jet}^{raw} - #rho#it{A} (GeV/#it{c});jet #it{R}", kTH3F, {{100, 0.0, 250.0}, {125, -50.0, 200.0}, {jetConfiguration.configthnAxisJetR}});
    histos.add("hJetPtR", "Selected jets;#it{p}_{T,jet} (GeV/#it{c}, background subtracted if subtractRho);jet #it{R}", kTH2F, {{200, 0.0, 200.0}, {jetConfiguration.configthnAxisJetR}});
    histos.add("hNLambdaInJet", "Selected #Lambda/#bar{#Lambda} per selected jet;#it{N}_{#Lambda} in jet;#it{p}_{T,jet} (GeV/#it{c})", kTH2F, {{10, -0.5, 9.5}, {jetConfiguration.configthnAxisJetPt}});

    // axes: m(1), m(2), cos(Delta theta), centrality, DeltaR(Lambda, Lambda), pT(jet).
    // One set of sparses per jet-radius class (folders JetR02, JetR04, JetR06), to keep each THnSparse small.
    const AxisSpec axisInvMass{iMNbins, lbinIM, hbinIM, "#it{M} (GeV/#it{c}^{2})"};
    const std::vector<AxisSpec> axesJetSparse = {axisInvMass, axisInvMass, configthnAxisPol, configcentAxis, jetConfiguration.configthnAxisJetPairDeltaR, jetConfiguration.configthnAxisJetPt};
    for (const auto& dir : JetRClassDir) {
      for (const auto& name : {"hSparseLambdaLambdaJet", "hSparseLambdaAntiLambdaJet", "hSparseAntiLambdaAntiLambdaJet",
                               "hSparseLambdaLambdaJetMixed", "hSparseLambdaAntiLambdaJetMixed", "hSparseAntiLambdaAntiLambdaJetMixed"}) {
        const std::string histName = std::string(dir) + "/" + name;
        histos.add(histName.c_str(), histName.c_str(), HistType::kTHnSparseF, axesJetSparse, true);
      }
    }
  }

  // ---------------------------------------------------------------- selections

  template <typename TCollision>
  bool isSelectedCollision(TCollision const& collision)
  {
    if (rctCut.requireRCTFlagChecker && !rctChecker(collision)) {
      return false;
    }
    if (!collision.sel8()) {
      return false;
    }
    if (additionalEvSel && (!collision.selection_bit(aod::evsel::kNoSameBunchPileup) || !collision.selection_bit(aod::evsel::kIsGoodZvtxFT0vsPV))) {
      return false;
    }
    if (additionalEvSel3 && (!collision.selection_bit(aod::evsel::kNoTimeFrameBorder) || (useNoITSROFrameBorder && !collision.selection_bit(aod::evsel::kNoITSROFrameBorder)))) {
      return false;
    }
    if (additionalEvSel4 && !collision.selection_bit(aod::evsel::kNoCollInTimeRangeStandard)) {
      return false;
    }
    if (additionalEvSel5 && !collision.selection_bit(aod::evsel::kIsGoodITSLayersAll)) {
      return false;
    }
    return collision.trackOccupancyInTimeRange() <= cfgCutOccupancy;
  }

  // rho of the collision from the PWGJE rho estimator
  template <typename TCollision>
  static float getRho(TCollision const& collision, JetCollisionRhos const& rhos)
  {
    const int64_t index = collision.globalIndex();
    if (index >= static_cast<int64_t>(rhos.size())) {
      LOGF(fatal, "No BkgChargedRhos row for collision %ld (%ld rows): add o2-analysis-je-estimator-rho (processChargedCollisions) to the workflow", index, static_cast<int64_t>(rhos.size()));
    }
    const auto row = rhos.iteratorAt(index);
    if (row.collisionId() != index) {
      LOGF(fatal, "BkgChargedRhos row %ld belongs to collision %d: the jet collisions are not 1:1 with aod::Collisions", index, row.collisionId());
    }
    return row.rho();
  }

  // jet pT used in the analysis: background subtracted (pT - rho * area) if jetConfiguration.subtractRho
  template <typename TJet>
  float getJetPt(TJet const& jet, float rho)
  {
    return jetConfiguration.subtractRho ? jet.pt() - rho * jet.area() : jet.pt();
  }

  // fillQA: fill hJetPtRawSub for jets in the R and eta acceptance (only once per jet, in the same-event loop)
  template <typename TJet>
  bool selectJet(TJet const& jet, float rho, bool fillQA = false)
  {
    if (!jetConfiguration.jetRadii.value.empty()) {
      bool radiusAccepted = false;
      for (const auto& radius : jetConfiguration.jetRadii.value) {
        if (jet.r() == static_cast<int>(std::lround(radius * JetRadiusScale))) {
          radiusAccepted = true;
          break;
        }
      }
      if (!radiusAccepted) {
        return false;
      }
    }
    const float jetEtaMax = jetConfiguration.useFiducialEta ? jetConfiguration.jetEtaMax - jet.r() / JetRadiusScale : jetConfiguration.jetEtaMax.value;
    if (std::abs(jet.eta()) >= jetEtaMax) {
      return false;
    }
    if (fillQA) {
      histos.fill(HIST("hJetPtRawSub"), jet.pt(), jet.pt() - rho * jet.area(), jet.r() / JetRadiusScale);
    }
    const float jetPt = getJetPt(jet, rho);
    return jetPt >= jetConfiguration.jetPtMin && jetPt <= jetConfiguration.jetPtMax;
  }

  template <typename TCollision, typename TV0>
  bool selectionV0(TCollision const& collision, TV0 const& candidate)
  {
    if (std::abs(candidate.dcav0topv()) > cMaxV0DCA) {
      return false;
    }
    if (candidate.pt() < confV0PtMin || candidate.pt() > confV0PtMax) {
      return false;
    }
    if (std::abs(candidate.dcaV0daughters()) > confV0DCADaughMax) {
      return false;
    }
    if (candidate.v0cosPA() < confV0CPAMin) {
      return false;
    }
    if (candidate.v0radius() < confV0TranRadV0Min || candidate.v0radius() > confV0TranRadV0Max) {
      return false;
    }
    const float ctauLambda = candidate.distovertotmom(collision.posX(), collision.posY(), collision.posZ()) * o2::constants::physics::MassLambda;
    return std::abs(ctauLambda) <= cMaxV0LifeTime && std::abs(candidate.yLambda()) <= confV0Rap;
  }

  // isProton: the track is tested as the (anti)proton daughter, otherwise as the pion daughter
  template <typename TV0, typename TTrack>
  bool isSelectedV0Daughter(TV0 const& candidate, TTrack const& track, bool isProton)
  {
    if (track.tpcNClsCrossedRows() < cfgDaughTPCCrossedRows || track.tpcNClsFound() < confDaughTPCnclsMin || track.tpcCrossedRowsOverFindableCls() < MinCrossedRowsOverFindable) {
      return false;
    }
    if (std::abs(isProton ? track.tpcNSigmaPr() : track.tpcNSigmaPi()) > confDaughPIDCuts) {
      return false;
    }
    if (std::abs(candidate.positiveeta()) > confDaughEta || std::abs(candidate.negativeeta()) > confDaughEta) {
      return false;
    }
    const float ptMinPositive = isProton ? cfgDaughPrPt : cfgDaughPiPt;
    const float ptMinNegative = isProton ? cfgDaughPiPt : cfgDaughPrPt;
    if (candidate.positivept() < ptMinPositive || candidate.negativept() < ptMinNegative) {
      return false;
    }
    const float dcaMinPositive = isProton ? cMinV0DCAPr : cMinV0DCAPi;
    const float dcaMinNegative = isProton ? cMinV0DCAPi : cMinV0DCAPr;
    return std::abs(candidate.dcapostopv()) >= dcaMinPositive && std::abs(candidate.dcanegtopv()) >= dcaMinNegative;
  }

  // Candidates compatible with both Lambda and AntiLambda are rejected
  template <typename TV0, typename TCollision>
  bool buildLambda(TV0 const& v0, TCollision const& collision, int jetR, JetLambda& out)
  {
    const auto posTrack = v0.template posTrack_as<AllTrackCandidates>();
    const auto negTrack = v0.template negTrack_as<AllTrackCandidates>();
    if (posTrack.sign() < 0 || negTrack.sign() > 0) {
      return false;
    }
    const bool isLambda = isSelectedV0Daughter(v0, posTrack, true) && isSelectedV0Daughter(v0, negTrack, false);
    const bool isAntiLambda = isSelectedV0Daughter(v0, negTrack, true) && isSelectedV0Daughter(v0, posTrack, false);
    if (isLambda == isAntiLambda || !selectionV0(collision, v0)) {
      return false;
    }
    const ROOT::Math::PxPyPzMVector positive(v0.pxpos(), v0.pypos(), v0.pzpos(), isLambda ? o2::constants::physics::MassProton : o2::constants::physics::MassPionCharged);
    const ROOT::Math::PxPyPzMVector negative(v0.pxneg(), v0.pyneg(), v0.pzneg(), isLambda ? o2::constants::physics::MassPionCharged : o2::constants::physics::MassProton);
    out.lambda = positive + negative;
    if (out.lambda.M() < lbinIM || out.lambda.M() > hbinIM) {
      return false;
    }
    out.proton = isLambda ? positive : negative;
    out.status = isLambda ? 0 : 1;
    out.posTrackId = v0.posTrackId();
    out.negTrackId = v0.negTrackId();
    out.jetR = jetR;
    return true;
  }

  template <typename TJet, typename TCollision>
  void getSelectedLambdasInJet(TJet const& jet, TCollision const& collision, std::vector<JetLambda>& selected)
  {
    selected.clear();
    JetLambda candidate;
    for (const auto& v0 : jet.template candidates_as<ResoV0s>()) {
      if (buildLambda(v0, collision, jet.r(), candidate)) {
        selected.push_back(candidate);
      }
    }
  }

  static bool hasSharedDaughters(JetLambda const& a, JetLambda const& b)
  {
    return a.posTrackId == b.posTrackId || a.negTrackId == b.negTrackId;
  }

  static double deltaPhiMinusPiToPi(JetLambda const& a, JetLambda const& b)
  {
    return RecoDecay::constrainAngle(a.lambda.Phi() - b.lambda.Phi(), -o2::constants::math::PI);
  }

  // Can candidate c2 replace c1 in the mixed event?
  bool checkKinematics(JetLambda const& c1, JetLambda const& c2)
  {
    return c1.status == c2.status &&
           std::abs(c1.lambda.Pt() - c2.lambda.Pt()) <= ptMix &&
           std::abs(c1.lambda.Eta() - c2.lambda.Eta()) <= etaMix &&
           std::abs(deltaPhiMinusPiToPi(c1, c2)) <= phiMix;
  }

  // ---------------------------------------------------------------- pair observables

  // class of a jet radius given as R x 100 (PWGJE convention); -1 if R is above the last class
  static int getJetRClass(int jetRx100)
  {
    for (int iClass = 0; iClass < NJetRClasses; ++iClass) {
      if (jetRx100 <= JetRClassMax[iClass]) {
        return iClass;
      }
    }
    return -1;
  }

  // in-jet sparses of jet-radius class rClass; pairType: 0 = Lambda-Lambda, 1 = Lambda-AntiLambda, 2 = AntiLambda-AntiLambda
  template <int rClass, bool isMixed>
  void fillJetSparse(int pairType, double mass1, double mass2, double cosThetaDiff, double centrality, double deltaR, float jetPt)
  {
    if constexpr (isMixed) {
      if (pairType == 0) {
        histos.fill(HIST(JetRClassDir[rClass]) + HIST("/hSparseLambdaLambdaJetMixed"), mass1, mass2, cosThetaDiff, centrality, deltaR, jetPt);
      } else if (pairType == 1) {
        histos.fill(HIST(JetRClassDir[rClass]) + HIST("/hSparseLambdaAntiLambdaJetMixed"), mass1, mass2, cosThetaDiff, centrality, deltaR, jetPt);
      } else {
        histos.fill(HIST(JetRClassDir[rClass]) + HIST("/hSparseAntiLambdaAntiLambdaJetMixed"), mass1, mass2, cosThetaDiff, centrality, deltaR, jetPt);
      }
    } else {
      if (pairType == 0) {
        histos.fill(HIST(JetRClassDir[rClass]) + HIST("/hSparseLambdaLambdaJet"), mass1, mass2, cosThetaDiff, centrality, deltaR, jetPt);
      } else if (pairType == 1) {
        histos.fill(HIST(JetRClassDir[rClass]) + HIST("/hSparseLambdaAntiLambdaJet"), mass1, mass2, cosThetaDiff, centrality, deltaR, jetPt);
      } else {
        histos.fill(HIST(JetRClassDir[rClass]) + HIST("/hSparseAntiLambdaAntiLambdaJet"), mass1, mass2, cosThetaDiff, centrality, deltaR, jetPt);
      }
    }
  }

  // Unlike-sign pairs are always filled as (Lambda, AntiLambda).
  // DeltaR(Lambda, Lambda) = sqrt(Delta eta^2 + Delta phi^2), Delta phi in [-pi, pi).
  // jetRx100: radius of the jet (R x 100), which selects the set of sparses (getJetRClass).
  template <bool isMixed>
  void fillJetPairHistograms(JetLambda const& cand1, JetLambda const& cand2, double centrality, float jetPt, int jetRx100)
  {
    if (cand1.status == 1 && cand2.status == 0) {
      fillJetPairHistograms<isMixed>(cand2, cand1, centrality, jetPt, jetRx100);
      return;
    }
    const auto& particle1 = cand1.lambda;
    const auto& particle2 = cand2.lambda;
    const ROOT::Math::Boost boostLabToPair{(particle1 + particle2).BoostToCM()};
    const auto lambda1PairRF = boostLabToPair(particle1);
    const auto lambda2PairRF = boostLabToPair(particle2);
    const ROOT::Math::Boost boostPairToLambda1{lambda1PairRF.BoostToCM()};
    const ROOT::Math::Boost boostPairToLambda2{lambda2PairRF.BoostToCM()};
    const auto proton1Direction = boostPairToLambda1(boostLabToPair(cand1.proton)).Vect().Unit();
    const auto proton2Direction = boostPairToLambda2(boostLabToPair(cand2.proton)).Vect().Unit();

    double cosThetaDiff = -999.0;
    if (cosCalculation == 0) {
      cosThetaDiff = proton1Direction.Dot(proton2Direction);
    } else if (cosCalculation == 1) {
      const auto quantizationAxis = lambda1PairRF.Vect().Unit();
      cosThetaDiff = proton1Direction.Dot(quantizationAxis) * proton2Direction.Dot(quantizationAxis);
    }
    const double deltaPhi = deltaPhiMinusPiToPi(cand1, cand2);
    const double deltaEta = particle1.Eta() - particle2.Eta();
    const double deltaR = std::sqrt(deltaEta * deltaEta + deltaPhi * deltaPhi);

    const int pairType = cand1.status + cand2.status; // (0, 0) -> 0, (0, 1) -> 1, (1, 1) -> 2
    switch (getJetRClass(jetRx100)) {
      case 0:
        fillJetSparse<0, isMixed>(pairType, particle1.M(), particle2.M(), cosThetaDiff, centrality, deltaR, jetPt);
        break;
      case 1:
        fillJetSparse<1, isMixed>(pairType, particle1.M(), particle2.M(), cosThetaDiff, centrality, deltaR, jetPt);
        break;
      case 2:
        fillJetSparse<2, isMixed>(pairType, particle1.M(), particle2.M(), cosThetaDiff, centrality, deltaR, jetPt);
        break;
      default: // R above the last class
        break;
    }
  }

  // ---------------------------------------------------------------- process

  // Same event (SE): all pairs of selected Lambdas that are constituents of the same selected jet.
  // Mixed event (ME, if jetConfiguration.doMixing): as in processME of taskLambdaSpinCorr.cxx, the first Lambda of
  // each in-jet pair of collision1 is replaced by the first matching Lambda of the same species of collision2
  // (|Delta pT| < ptMix, |Delta eta| < etaMix, |Delta phi| < phiMix); with mixRequireInJet the replacement
  // must be inside a selected jet of collision2 with the same R.
  void processDataJets(EventCandidates const& collisions, AllTrackCandidates const&, ResoV0s const& V0s, V0JetsWithConstituents const& jets, JetCollisionRhos const& rhos)
  {
    std::vector<JetLambda> lambdasInJet;
    std::vector<JetLambda> mixCandidates;

    // same event
    for (const auto& collision : collisions) {
      if (!isSelectedCollision(collision)) {
        continue;
      }
      const float rho = getRho(collision, rhos);
      histos.fill(HIST("hRhoCent"), collision.centFT0C(), rho);
      for (const auto& jet : jets.sliceBy(jetsPerCollision, collision.globalIndex())) {
        if (!selectJet(jet, rho, true)) {
          continue;
        }
        const float jetPt = getJetPt(jet, rho);
        histos.fill(HIST("hJetPtR"), jetPt, jet.r() / JetRadiusScale);
        getSelectedLambdasInJet(jet, collision, lambdasInJet);
        histos.fill(HIST("hNLambdaInJet"), lambdasInJet.size(), jetPt);
        for (std::size_t i = 0; i < lambdasInJet.size(); ++i) {
          for (std::size_t j = i + 1; j < lambdasInJet.size(); ++j) {
            if (!hasSharedDaughters(lambdasInJet[i], lambdasInJet[j])) {
              fillJetPairHistograms<false>(lambdasInJet[i], lambdasInJet[j], collision.centFT0C(), jetPt, jet.r());
            }
          }
        }
      }
    }

    if (!jetConfiguration.doMixing) {
      return;
    }

    // mixed event
    for (const auto& [collision1, collision2] : selfCombinations(colBinning, nMix, -1, collisions, collisions)) {
      if (collision1.index() == collision2.index()) {
        continue;
      }
      if (!isSelectedCollision(collision1) || !isSelectedCollision(collision2)) {
        continue;
      }
      const auto jets1 = jets.sliceBy(jetsPerCollision, collision1.globalIndex());
      if (jets1.size() == 0) {
        continue;
      }
      const float rho1 = getRho(collision1, rhos);

      // replacement candidates from collision2
      mixCandidates.clear();
      if (jetConfiguration.mixRequireInJet) {
        const float rho2 = getRho(collision2, rhos);
        for (const auto& jet2 : jets.sliceBy(jetsPerCollision, collision2.globalIndex())) {
          if (!selectJet(jet2, rho2)) {
            continue;
          }
          getSelectedLambdasInJet(jet2, collision2, lambdasInJet);
          mixCandidates.insert(mixCandidates.end(), lambdasInJet.begin(), lambdasInJet.end());
        }
      } else {
        JetLambda candidate;
        for (const auto& v0 : V0s.sliceBy(v0sPerCollision, collision2.globalIndex())) {
          if (buildLambda(v0, collision2, -1, candidate)) {
            mixCandidates.push_back(candidate);
          }
        }
      }
      if (mixCandidates.empty()) {
        continue;
      }

      for (const auto& jet : jets1) {
        if (!selectJet(jet, rho1)) {
          continue;
        }
        const float jetPt = getJetPt(jet, rho1);
        getSelectedLambdasInJet(jet, collision1, lambdasInJet);
        const std::size_t nLambda = lambdasInJet.size();
        std::vector<bool> usedPair(mixCandidates.size() * nLambda, false); // (replacement, kept Lambda) already used
        for (std::size_t i = 0; i < nLambda; ++i) {
          for (std::size_t j = i + 1; j < nLambda; ++j) {
            const auto& replaced = lambdasInJet[i];
            const auto& kept = lambdasInJet[j];
            if (hasSharedDaughters(replaced, kept)) {
              continue;
            }
            for (std::size_t k = 0; k < mixCandidates.size(); ++k) {
              const auto& replacement = mixCandidates[k];
              if (usedPair[k * nLambda + j] || !checkKinematics(replaced, replacement) || hasSharedDaughters(replacement, kept)) {
                continue;
              }
              if (jetConfiguration.mixRequireInJet && replacement.jetR != jet.r()) {
                continue;
              }
              fillJetPairHistograms<true>(kept, replacement, collision1.centFT0C(), jetPt, jet.r());
              usedPair[k * nLambda + j] = true;
              break;
            }
          }
        }
      }
    }
  }
  PROCESS_SWITCH(TaskLambdaSpinCorrJet, processDataJets, "Process data: SE (and ME if jetConfiguration.doMixing) for Lambda pairs inside the same V0 jet (needs o2-analysis-je-estimator-rho)", true);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<TaskLambdaSpinCorrJet>(cfgc)};
}
