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

/// \file lambdaSpinCorrJetUpcProducer.cxx
/// \brief Table producer for the Lambda-Lambda spin correlation in jets and in UPC (single-gap) events
///
/// processDataWithJets: LambdaEvents, LambdaPairs and LambdaJets (V0 jets with their Lambda constituents and the
///                      event rho), to be analysed with lambdaSpinCorrJetDerived.cxx; the stored events can be
///                      downscaled (downscaleConfig), e.g. for a train that saves the tables for the event mixing
/// processDataUPC:      LambdaEvents and LambdaPairs of UPC events (inclusive Lambdas),
///                      to be analysed with lambdaspincorrderived.cxx
/// The tables and the Lambda selection are those of lambdaspincorrelation.cxx.
///
/// \author Ravindra Singh <ravindra.singh@cern.ch>

#include "PWGJE/DataModel/Jet.h"
#include "PWGJE/DataModel/JetReducedData.h"
#include "PWGJE/DataModel/JetSubtraction.h"
#include "PWGLF/DataModel/LFSpincorrelationTables.h"
#include "PWGLF/DataModel/LFStrangenessTables.h"
#include "PWGUD/Core/SGCutParHolder.h"
#include "PWGUD/Core/SGSelector.h"
#include "PWGUD/Core/UDHelpers.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/CCDB/RCTSelectionFlags.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <CommonDataFormat/TimeStamp.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>
#include <ReconstructionDataFormats/Vertex.h>

#include <Math/Vector4D.h> // IWYU pragma: keep (do not replace with Math/Vector4Dfwd.h)
#include <Math/Vector4Dfwd.h>
#include <TH1.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <string>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::aod::rctsel;

struct LambdaSpinCorrJetUpcProducer {

  Produces<aod::LambdaEvents> lambdaEvent;
  Produces<aod::LambdaPairs> lambdaPair;
  Produces<aod::LambdaJets> lambdaJet; // filled only by processDataWithJets and processDataWithChargedJets

  // V0-jet association (processDataWithJets). The jets are taken from the PWGJE V0 jet finder
  // (o2-analysis-je-jet-finder-v0-data-charged, run with candPDG=3122); all jet radii are stored.
  // The underlying-event density rho is taken from the PWGJE rho estimator (o2-analysis-je-estimator-rho,
  // processChargedCollisions) and stored with each jet, so that pT,sub = pT - rho * area can be used.
  struct : ConfigurableGroup {
    std::string prefix = "jetConfig";
    Configurable<float> cfgJetPtMin{"cfgJetPtMin", 0.f, "Minimum jet pT (raw, not background subtracted) for a jet to be stored in LambdaJets"};
    Configurable<int> cfgMinLambdaInJet{"cfgMinLambdaInJet", 1, "Minimum number of stored Lambda/AntiLambda candidates (LambdaPairs rows) inside a jet for the jet to be stored"};
  } jetConfig;

  // Downscaling of the events stored by processDataWithJets, e.g. for a separate train that saves the tables for the
  // event mixing. An event (selected, with at least two Lambdas) inside the centrality window is stored with probability
  // cfgEventFraction (>= 1: all). The choice is a hash of the global BC and cfgSeed: it does not depend on the event
  // content and is the same when the same data are processed again.
  struct : ConfigurableGroup {
    std::string prefix = "downscaleConfig";
    Configurable<float> cfgEventFraction{"cfgEventFraction", 1.f, "Fraction of the events stored in LambdaEvents/LambdaPairs/LambdaJets (>= 1: all, e.g. 0.1: 10% at random)"};
    Configurable<float> cfgCentMin{"cfgCentMin", -1.f, "Minimum centrality of the stored events"};
    Configurable<float> cfgCentMax{"cfgCentMax", 101.f, "Maximum centrality of the stored events"};
    Configurable<int> cfgSeed{"cfgSeed", 12345, "Seed of the random event choice"};
  } downscaleConfig;

  // UPC event selection (processDataUPC). sel8 is not required, since most single-gap events do not
  // fire the FT0 TVX trigger. The gap is found with the PWGUD SGSelector from the FIT activity in the BCs
  // compatible with the collision time: gap A = no FV0A/FT0A activity and FT0C activity, gap C = FT0A
  // (or FV0A) activity and no FT0C activity. SGSelector::trueGap then adds the ZN energy requirement on
  // the gap side, and the ZN times give the neutron class: gap A = 0nXn, gap C = Xn0n, double gap = 0n0n.
  // In UPC mode the cent column of LambdaEvents holds the gap side: 0 = A, 1 = C, 2 = double gap.
  struct : ConfigurableGroup {
    std::string prefix = "upcConfig";
    Configurable<int> cfgGapSide{"cfgGapSide", -1, "Gap side to keep: -1 = single gap A or C, 0 = A, 1 = C, 2 = double gap"};
    Configurable<int> nDtColl{"nDtColl", 1, "Range of BCs checked for FIT activity, in units of the collision time resolution"};
    Configurable<int> nBcsMin{"nBcsMin", 2, "Minimum half-width (in BCs) of the range checked for FIT activity"};
    Configurable<int> nContribMin{"nContribMin", 2, "Minimum number of PV contributors"};
    Configurable<int> nContribMax{"nContribMax", 1000, "Maximum number of PV contributors"};
    Configurable<float> maxFITTime{"maxFITTime", 34.f, "Maximum FIT time (ns); keep above 32.767 ns, the FIT time of a side without signal"};
    Configurable<float> fv0aMax{"fv0aMax", 50.f, "FV0A amplitude threshold, A side (<0: not used)"};
    Configurable<float> ft0aMax{"ft0aMax", 150.f, "FT0A amplitude threshold, A side (<0: not used)"};
    Configurable<float> ft0cMax{"ft0cMax", 50.f, "FT0C amplitude threshold, C side (<0: not used)"};
    Configurable<float> zdcMax{"zdcMax", 1.f, "ZN common energy threshold on the gap side (<0: no ZDC requirement)"};
    Configurable<bool> keepReclassifiedDG{"keepReclassifiedDG", false, "Also keep FIT double-gap events that trueGap moves to a single gap because of ZN activity (no FIT activity on either side)"};
    Configurable<bool> useZdcTimeCut{"useZdcTimeCut", true, "ZDC neutron class from the ZN times: gap A = 0nXn, gap C = Xn0n, double gap = 0n0n"};
    Configurable<float> zdcTimeCut{"zdcTimeCut", 2.f, "ZN with neutrons (Xn): |time| < zdcTimeCut (ns), otherwise 0n"};
    Configurable<bool> requireVertexITSTPC{"requireVertexITSTPC", true, "Apply kIsVertexITSTPC (as in the PWGUD SG candidate producer)"};
    Configurable<bool> rejectSameBunchPileup{"rejectSameBunchPileup", true, "Apply kNoSameBunchPileup"};
    Configurable<bool> useNoCollInTimeRangeNarrow{"useNoCollInTimeRangeNarrow", true, "Apply kNoCollInTimeRangeNarrow"};
    Configurable<bool> requireUPCMode{"requireUPCMode", false, "Require the vertex to be reconstructed in UPC mode"};
  } upcConfig;

  struct : ConfigurableGroup {
    Configurable<bool> requireRCTFlagChecker{"requireRCTFlagChecker", true, "Check event quality in run condition table"};
    Configurable<std::string> cfgEvtRCTFlagCheckerLabel{"cfgEvtRCTFlagCheckerLabel", "CBT_hadronPID", "Evt sel: RCT flag checker label"};
    Configurable<bool> cfgEvtRCTFlagCheckerZDCCheck{"cfgEvtRCTFlagCheckerZDCCheck", false, "Evt sel: RCT flag checker ZDC check"};
    Configurable<bool> cfgEvtRCTFlagCheckerLimitAcceptAsBad{"cfgEvtRCTFlagCheckerLimitAcceptAsBad", true, "Evt sel: RCT flag checker treat Limited Acceptance As Bad"};
  } rctCut;

  // Event selection
  Configurable<bool> useNoCollInTimeRangeStandard{"useNoCollInTimeRangeStandard", false, "Apply kNoCollInTimeRangeStandard selection bit"};
  Configurable<bool> useGoodITSLayersAll{"useGoodITSLayersAll", true, "Apply kIsGoodITSLayersAll selection bit"};
  Configurable<bool> useNoITSROFrameBorder{"useNoITSROFrameBorder", true, "Apply kNoITSROFrameBorder in processDataUPC and in the pp event selection (cfgEventTypepp); sel8, required by processDataWithJets, already contains it except for pp 2026"};
  Configurable<int> cfgCutOccupancy{"cfgCutOccupancy", 2000, "Occupancy cut"};
  Configurable<bool> cfgEventTypepp{"cfgEventTypepp", false, "Type of collisions (true: apply the pp event-selection bits)"};
  Configurable<bool> cfgCentTypepp{"cfgCentTypepp", true, "Centrality estimator stored in LambdaEvents by processDataWithJets: true = FT0M, false = FT0C"};
  Configurable<float> cfgCutVertex{"cfgCutVertex", 10.0f, "Accepted z-vertex range"};

  // V0 selection
  Configurable<float> confV0PtMin{"confV0PtMin", 0.f, "Minimum transverse momentum of V0"};
  Configurable<float> confV0PtMax{"confV0PtMax", 1000.f, "Maximum transverse momentum of V0"};
  Configurable<float> confV0DCADaughMax{"confV0DCADaughMax", 1.0f, "Maximum DCA between the V0 daughters"};
  Configurable<double> confV0CPAMin{"confV0CPAMin", 0.9998f, "Minimum CPA of V0"};
  Configurable<float> confV0TranRadV0Min{"confV0TranRadV0Min", 1.5f, "Minimum transverse radius"};
  Configurable<float> confV0TranRadV0Max{"confV0TranRadV0Max", 100.f, "Maximum transverse radius"};
  Configurable<double> cMaxV0DCA{"cMaxV0DCA", 1.2, "Maximum V0 DCA to PV"};
  Configurable<float> cMinV0DCAPr{"cMinV0DCAPr", 0.05, "Minimum V0 daughters DCA to PV for Pr"};
  Configurable<float> cMinV0DCAPi{"cMinV0DCAPi", 0.05, "Minimum V0 daughters DCA to PV for Pi"};

  // V0 daughter selection
  Configurable<float> confDaughEta{"confDaughEta", 0.8f, "V0 Daugh sel: max eta"};
  Configurable<float> cfgDaughPrPt{"cfgDaughPrPt", 0.2, "minimum daughter proton pt"};
  Configurable<float> cfgDaughPiPt{"cfgDaughPiPt", 0.2, "minimum daughter pion pt"};
  Configurable<float> confDaughTPCnclsMin{"confDaughTPCnclsMin", 50.f, "V0 Daugh sel: Min. nCls TPC"};

  struct : ConfigurableGroup {
    std::string prefix = "v0Configuration";
    Configurable<int> cfgDaughTPCCrossedRows{"cfgDaughTPCCrossedRows", 70, "Min. TPC crossed rows for V0 daughters"};
    Configurable<float> cMaxV0LifeTime{"cMaxV0LifeTime", 30, "Maximum V0 life time"};
    Configurable<float> confDaughPIDCuts{"confDaughPIDCuts", 4, "PID selections for Lambda daughters"};
  } v0Configurations;

  Configurable<int> iMNbins{"iMNbins", 50, "Number of bins in invariant mass"};
  Configurable<float> lbinIM{"lbinIM", 1.09, "lower bin value in IM histograms"};
  Configurable<float> hbinIM{"hbinIM", 1.14, "higher bin value in IM histograms"};

  HistogramRegistry histos{"histos", {}, OutputObjHandlingPolicy::AnalysisObject};
  RCTFlagsChecker rctChecker;
  SGSelector sgSelector;
  SGCutParHolder sgCuts;

  Filter collisionFilter = nabs(aod::collision::posZ) < cfgCutVertex;

  using EventCandidates = soa::Filtered<soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Cs, aod::CentFT0Ms>>;
  using AllTrackCandidates = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection, aod::pidTPCFullPi, aod::pidTPCFullPr>;
  using ResoV0s = aod::V0Datas;
  using BCsWithFIT = soa::Join<aod::BCs, aod::BcSels, aod::Run3MatchedToBCSparse>;
  // V0 jets from the PWGJE V0 jet finder. JCollisions are produced 1:1 with aod::Collisions by
  // o2-analysis-je-jet-deriveddata-producer, hence jet.collisionId() == collision.globalIndex(),
  // and the jet V0 constituents (candidatesIds) are rows of V0Cores == rows of aod::V0Datas.
  using V0JetsWithConstituents = soa::Join<aod::V0ChargedJets, aod::V0ChargedJetConstituents>;
  // rho of each JCollision (rows of BkgChargedRhos are 1:1 with JCollisions, which are 1:1 with aod::Collisions)
  using JetCollisionRhos = soa::Join<aod::JCollisionPIs, aod::BkgChargedRhos>;
  Preslice<V0JetsWithConstituents> jetsPerCollision = aod::jet::collisionId;
  using ChargedJetsWithConstituents = soa::Join<aod::ChargedJets, aod::ChargedJetConstituents>;
  Preslice<ChargedJetsWithConstituents> chargedJetsPerCollision = aod::jet::collisionId;

  static constexpr float JetRadiusScale = 100.f; // PWGJE stores the jet radius as R x 100
  static constexpr int NLambdaMin = 2;           // minimum number of candidates for an event to be stored
  static constexpr float MinCrossedRowsOverFindable = 0.8f;

  // Selected Lambda or AntiLambda candidate, one row of LambdaPairs
  struct SelectedLambda {
    ROOT::Math::PxPyPzMVector lambda; // Lambda or AntiLambda
    ROOT::Math::PxPyPzMVector proton; // proton or antiproton daughter
    int status = 0;                   // 0 = Lambda, 1 = AntiLambda
    bool doubleStatus = false;        // candidate passes both the Lambda and the AntiLambda selection
    float cosPA = 0.f;
    float radius = 0.f;
    float dcaPositive = 0.f;
    float dcaNegative = 0.f;
    float dcaDaughters = 0.f;
    float dcaToPV = 0.f;
    float massK0s = 0.f;         // mass under the pi+ pi- hypothesis
    float protonTPCNSigma = 0.f; // (anti)proton daughter, proton hypothesis
    float pionTPCNSigma = 0.f;   // pion daughter, pion hypothesis
    int positiveCrossedRows = 0; // TPC crossed rows
    int negativeCrossedRows = 0;
    float ctau = 0.f; // proper decay length (cm)
    int positiveIndex = -1;
    int negativeIndex = -1;
    int64_t v0Index = -1; // row of aod::V0Datas
  };

  void init(InitContext&)
  {
    if (static_cast<int>(doprocessDataWithJets) + static_cast<int>(doprocessDataWithChargedJets) + static_cast<int>(doprocessDataUPC) > 1) {
      LOGF(fatal, "processDataWithJets, processDataWithChargedJets and processDataUPC all fill LambdaEvents/LambdaPairs: enable only one of them");
    }

    rctChecker.init(rctCut.cfgEvtRCTFlagCheckerLabel, rctCut.cfgEvtRCTFlagCheckerZDCCheck, rctCut.cfgEvtRCTFlagCheckerLimitAcceptAsBad);

    const AxisSpec axisInvMass{iMNbins, lbinIM, hbinIM, "#it{M} (GeV/#it{c}^{2})"};
    histos.add("hEvtSelInfo", "0.5 = all, 1.5 = selected, 2.5 = stored events;;counts", kTH1F, {{10, 0, 10.0}});
    histos.add("hLambdaMass", "Selected #Lambda and #bar{#Lambda}", kTH1F, {axisInvMass});
    histos.add("hV0Info", "0.5 = #Lambda, 1.5 = #bar{#Lambda}, 2.5 = #Lambda, 3.5 = #bar{#Lambda} after the ambiguity is resolved;;counts", kTH1F, {{5, 0, 5.0}});

    if (doprocessDataWithJets || doprocessDataWithChargedJets) {
      histos.add("hJetInfo", "Jets: 0.5 = all jets in stored events, 1.5 = pass pT cut, 2.5 = stored;;counts", kTH1F, {{3, 0, 3.0}});
      histos.add("hNLambdaInJet", "Stored Lambda/AntiLambda per jet;#it{N}_{#Lambda} in jet;jet #it{R}", kTH2F, {{10, -0.5, 9.5}, {10, 0.05, 1.05}});
      histos.add("hRhoCent", "Stored events;centrality (%);#rho (GeV/#it{c} per unit area)", kTH2F, {{110, -5.0, 105.0}, {300, 0.0, 300.0}});
      histos.add("hJetPtRawSub", "Stored jets;#it{p}_{T,jet}^{raw} (GeV/#it{c});#it{p}_{T,jet}^{raw} - #rho#it{A} (GeV/#it{c});jet #it{R}", kTH3F, {{100, 0.0, 250.0}, {125, -50.0, 200.0}, {10, 0.05, 1.05}});
      histos.add("hDownscaleInfo", "Events with >= 2 #Lambda: 0.5 = all, 1.5 = in centrality window, 2.5 = kept by the downscaling;;counts", kTH1F, {{3, 0, 3.0}});
    }

    if (doprocessDataUPC) {
      sgCuts.SetNDtcoll(upcConfig.nDtColl);
      sgCuts.SetMinNBCs(upcConfig.nBcsMin);
      sgCuts.SetNTracks(upcConfig.nContribMin, upcConfig.nContribMax);
      sgCuts.SetMaxFITtime(upcConfig.maxFITTime);
      sgCuts.SetFITAmpLimits({upcConfig.fv0aMax, upcConfig.ft0aMax, upcConfig.ft0cMax, -1.f, -1.f}); // FV0A, FT0A, FT0C, FDDA, FDDC
      histos.add("hUPCEvtSel", "UPC event selection;;counts", kTH1F, {{6, 0, 6.0}});
      auto hUPCEvtSel = histos.get<TH1>(HIST("hUPCEvtSel"));
      hUPCEvtSel->GetXaxis()->SetBinLabel(1, "|v_{z}| cut");
      hUPCEvtSel->GetXaxis()->SetBinLabel(2, "event quality (no TVX)");
      hUPCEvtSel->GetXaxis()->SetBinLabel(3, "FIT gap (SGSelector)");
      hUPCEvtSel->GetXaxis()->SetBinLabel(4, "ZN energy (trueGap)");
      hUPCEvtSel->GetXaxis()->SetBinLabel(5, "ZN time (0nXn / Xn0n)");
      hUPCEvtSel->GetXaxis()->SetBinLabel(6, "selected gap side");
      histos.add("hUPCGapSideSG", "SGSelector result (-1 none, 0 A, 1 C, 2 DG, 3 no UPC, 4 N_{contrib} out of range);gap side;counts", kTH1F, {{7, -1.5, 5.5}});
      histos.add("hUPCGapSideTrue", "Gap side after the ZDC requirement (trueGap);gap side;counts", kTH1F, {{7, -1.5, 5.5}});
      histos.add("hUPCZNTime", "ZN times before the neutron-class cut (no signal: underflow);ZNA time (ns);ZNC time (ns);gap side", kTH3F, {{200, -10., 10.}, {200, -10., 10.}, {3, -0.5, 2.5}});
      histos.add("hUPCNContrib", "Selected UPC events;#it{N}_{PV contributors};gap side", kTH2F, {{200, 0, 200}, {3, -0.5, 2.5}});
    }
  }

  // ---------------------------------------------------------------- Lambda selection (as in lambdaspincorrelation.cxx)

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
    return std::abs(ctauLambda) <= v0Configurations.cMaxV0LifeTime;
  }

  // isProton: the track is tested as the (anti)proton daughter, otherwise as the pion daughter
  template <typename TV0, typename TTrack>
  bool isSelectedV0Daughter(TV0 const& candidate, TTrack const& track, bool isProton)
  {
    if (track.tpcNClsCrossedRows() < v0Configurations.cfgDaughTPCCrossedRows || track.tpcNClsFound() < confDaughTPCnclsMin || track.tpcCrossedRowsOverFindableCls() < MinCrossedRowsOverFindable) {
      return false;
    }
    if (std::abs(isProton ? track.tpcNSigmaPr() : track.tpcNSigmaPi()) > v0Configurations.confDaughPIDCuts) {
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

  // Selected Lambda and AntiLambda candidates of the event
  std::vector<SelectedLambda> selectLambdas(EventCandidates::iterator const& collision, ResoV0s const& V0s)
  {
    std::vector<SelectedLambda> selected;
    for (const auto& v0 : V0s) {
      const auto posTrack = v0.template posTrack_as<AllTrackCandidates>();
      const auto negTrack = v0.template negTrack_as<AllTrackCandidates>();
      if (posTrack.sign() < 0 || negTrack.sign() > 0) {
        continue;
      }
      bool isLambda = isSelectedV0Daughter(v0, posTrack, true) && isSelectedV0Daughter(v0, negTrack, false) && v0.mLambda() > lbinIM && v0.mLambda() < hbinIM;
      const bool isAntiLambda = isSelectedV0Daughter(v0, negTrack, true) && isSelectedV0Daughter(v0, posTrack, false) && v0.mAntiLambda() > lbinIM && v0.mAntiLambda() < hbinIM;
      if ((!isLambda && !isAntiLambda) || !selectionV0(collision, v0)) {
        continue;
      }
      if (isLambda) {
        histos.fill(HIST("hV0Info"), 0.5);
      }
      if (isAntiLambda) {
        histos.fill(HIST("hV0Info"), 1.5);
      }
      // ambiguous candidates: take the hypothesis with the mass closer to the Lambda mass
      const bool isAmbiguous = isLambda && isAntiLambda;
      if (isAmbiguous) {
        isLambda = std::abs(v0.mLambda() - o2::constants::physics::MassLambda) < std::abs(v0.mAntiLambda() - o2::constants::physics::MassLambda);
      }
      histos.fill(HIST("hV0Info"), isLambda ? 2.5 : 3.5);

      const ROOT::Math::PxPyPzMVector positive(v0.pxpos(), v0.pypos(), v0.pzpos(), isLambda ? o2::constants::physics::MassProton : o2::constants::physics::MassPionCharged);
      const ROOT::Math::PxPyPzMVector negative(v0.pxneg(), v0.pyneg(), v0.pzneg(), isLambda ? o2::constants::physics::MassPionCharged : o2::constants::physics::MassProton);
      SelectedLambda candidate;
      candidate.lambda = positive + negative;
      candidate.proton = isLambda ? positive : negative;
      candidate.status = isLambda ? 0 : 1;
      candidate.doubleStatus = isAmbiguous;
      candidate.cosPA = v0.v0cosPA();
      candidate.radius = v0.v0radius();
      candidate.dcaPositive = std::abs(v0.dcapostopv());
      candidate.dcaNegative = std::abs(v0.dcanegtopv());
      candidate.dcaDaughters = std::abs(v0.dcaV0daughters());
      candidate.dcaToPV = std::abs(v0.dcav0topv());
      candidate.massK0s = v0.mK0Short();
      candidate.protonTPCNSigma = isLambda ? posTrack.tpcNSigmaPr() : negTrack.tpcNSigmaPr();
      candidate.pionTPCNSigma = isLambda ? negTrack.tpcNSigmaPi() : posTrack.tpcNSigmaPi();
      candidate.positiveCrossedRows = posTrack.tpcNClsCrossedRows();
      candidate.negativeCrossedRows = negTrack.tpcNClsCrossedRows();
      candidate.ctau = v0.distovertotmom(collision.posX(), collision.posY(), collision.posZ()) * o2::constants::physics::MassLambda;
      candidate.positiveIndex = static_cast<int>(posTrack.globalIndex());
      candidate.negativeIndex = static_cast<int>(negTrack.globalIndex());
      candidate.v0Index = v0.globalIndex();
      histos.fill(HIST("hLambdaMass"), candidate.lambda.M());
      selected.push_back(candidate);
    }
    return selected;
  }

  // ---------------------------------------------------------------- output tables

  // cent: centrality, or gap side for UPC events
  void fillEventAndPairTables(float cent, float posZ, std::vector<SelectedLambda> const& selected)
  {
    histos.fill(HIST("hEvtSelInfo"), 2.5);
    lambdaEvent(cent, posZ);
    const auto indexEvent = lambdaEvent.lastIndex();
    for (const auto& cand : selected) {
      lambdaPair(indexEvent, cand.status, cand.doubleStatus, cand.cosPA, cand.radius, cand.dcaPositive, cand.dcaNegative, cand.dcaDaughters,
                 cand.lambda.Pt(), cand.lambda.Eta(), cand.lambda.Phi(), cand.lambda.M(),
                 cand.proton.Pt(), cand.proton.Eta(), cand.proton.Phi(), cand.positiveIndex, cand.negativeIndex, cand.dcaToPV,
                 cand.massK0s, cand.protonTPCNSigma, cand.pionTPCNSigma, cand.positiveCrossedRows, cand.negativeCrossedRows, cand.ctau);
    }
  }

  // Positions in selected of the candidates that are V0 constituents of the jet
  template <typename TJet>
  static void getLambdaPositionsInJet(TJet const& jet, std::vector<SelectedLambda> const& selected, std::vector<int64_t>& positions)
  {
    positions.clear();
    for (const auto& candidateId : jet.candidatesIds()) {
      const auto found = std::find_if(selected.begin(), selected.end(), [candidateId](SelectedLambda const& cand) { return cand.v0Index == static_cast<int64_t>(candidateId); });
      if (found != selected.end()) {
        positions.push_back(std::distance(selected.begin(), found));
      }
    }
  }

  // Store the V0 jets of this collision that contain at least jetConfig.cfgMinLambdaInJet of the selected candidates.
  // The candidates were just written to LambdaPairs as its last selected.size() rows. rho: underlying-event density of the event.
  void fillJetTable(EventCandidates::iterator const& collision, V0JetsWithConstituents const& jets, std::vector<SelectedLambda> const& selected, float rho)
  {
    const int64_t firstPairRow = lambdaPair.lastIndex() - static_cast<int64_t>(selected.size()) + 1;
    std::vector<int64_t> positions;
    std::vector<int32_t> rows;
    for (const auto& jet : jets.sliceBy(jetsPerCollision, collision.globalIndex())) {
      histos.fill(HIST("hJetInfo"), 0.5);
      if (jet.pt() < jetConfig.cfgJetPtMin) {
        continue;
      }
      histos.fill(HIST("hJetInfo"), 1.5);
      getLambdaPositionsInJet(jet, selected, positions);
      histos.fill(HIST("hNLambdaInJet"), positions.size(), jet.r() / JetRadiusScale);
      if (static_cast<int>(positions.size()) < jetConfig.cfgMinLambdaInJet) {
        continue;
      }
      histos.fill(HIST("hJetInfo"), 2.5);
      histos.fill(HIST("hJetPtRawSub"), jet.pt(), jet.pt() - rho * jet.area(), jet.r() / JetRadiusScale);
      const int nTracks = static_cast<int>(jet.tracksIds().size());
      const int nV0s = static_cast<int>(jet.candidatesIds().size());
      rows.clear();
      for (const auto& position : positions) {
        rows.push_back(static_cast<int32_t>(firstPairRow + position));
      }
      lambdaJet(lambdaEvent.lastIndex(), jet.pt(), jet.eta(), jet.phi(), jet.r(), jet.area(), rho, nTracks, nV0s, rows);
    }
  }

  // Store the charged jets of this collision with at least jetConfig.cfgMinLambdaInJet selected candidates inside the jet
  // cone: DeltaR = sqrt(deta^2 + dphi^2) between the Lambda and the jet axis below the jet radius (geometric matching).
  // The candidates were just written to LambdaPairs as its last selected.size() rows. In the LambdaJets column nV0s the
  // charged jets store the number of these candidates with at least one daughter track among the jet constituents.
  void fillChargedJetTable(EventCandidates::iterator const& collision, ChargedJetsWithConstituents const& jets, aod::JTrackPIs const& trackPIs,
                           std::vector<SelectedLambda> const& selected, float rho)
  {
    const int64_t firstPairRow = lambdaPair.lastIndex() - static_cast<int64_t>(selected.size()) + 1;
    std::vector<int32_t> rows;
    std::vector<int64_t> jetTrackIds; // aod::Tracks rows of the jet constituents
    for (const auto& jet : jets.sliceBy(chargedJetsPerCollision, collision.globalIndex())) {
      histos.fill(HIST("hJetInfo"), 0.5);
      if (jet.pt() < jetConfig.cfgJetPtMin) {
        continue;
      }
      histos.fill(HIST("hJetInfo"), 1.5);
      const float jetR = jet.r() / JetRadiusScale;
      rows.clear();
      jetTrackIds.clear();
      for (const auto& trackId : jet.tracksIds()) {
        jetTrackIds.push_back(trackPIs.rawIteratorAt(trackId).trackId());
      }
      int nWithDaughter = 0;
      for (std::size_t i = 0; i < selected.size(); ++i) {
        const auto& cand = selected[i];
        const float dEta = cand.lambda.Eta() - jet.eta();
        const float dPhi = std::remainder(cand.lambda.Phi() - jet.phi(), o2::constants::math::TwoPI);
        if (std::hypot(dEta, dPhi) >= jetR) {
          continue;
        }
        rows.push_back(static_cast<int32_t>(firstPairRow + static_cast<int64_t>(i)));
        const bool hasDaughter = std::find(jetTrackIds.begin(), jetTrackIds.end(), static_cast<int64_t>(cand.positiveIndex)) != jetTrackIds.end() ||
                                 std::find(jetTrackIds.begin(), jetTrackIds.end(), static_cast<int64_t>(cand.negativeIndex)) != jetTrackIds.end();
        if (hasDaughter) {
          ++nWithDaughter;
        }
      }
      histos.fill(HIST("hNLambdaInJet"), rows.size(), jetR);
      if (static_cast<int>(rows.size()) < jetConfig.cfgMinLambdaInJet) {
        continue;
      }
      histos.fill(HIST("hJetInfo"), 2.5);
      histos.fill(HIST("hJetPtRawSub"), jet.pt(), jet.pt() - rho * jet.area(), jetR);
      lambdaJet(lambdaEvent.lastIndex(), jet.pt(), jet.eta(), jet.phi(), jet.r(), jet.area(), rho, static_cast<int>(jet.tracksIds().size()), nWithDaughter, rows);
    }
  }

  // Uniform number in [0, 1) from a 64-bit key (splitmix64 finaliser)
  static double uniformFromKey(uint64_t key)
  {
    constexpr uint64_t Increment = 0x9E3779B97F4A7C15ULL;
    constexpr uint64_t Multiplier1 = 0xBF58476D1CE4E5B9ULL;
    constexpr uint64_t Multiplier2 = 0x94D049BB133111EBULL;
    constexpr uint64_t Shift1 = 30;
    constexpr uint64_t Shift2 = 27;
    constexpr uint64_t Shift3 = 31;
    constexpr uint64_t MantissaShift = 11;                   // keep the 53 highest bits
    constexpr double InvTwoPow53 = 1.0 / 9007199254740992.0; // 2^-53
    key += Increment;
    key = (key ^ (key >> Shift1)) * Multiplier1;
    key = (key ^ (key >> Shift2)) * Multiplier2;
    key ^= key >> Shift3;
    return static_cast<double>(key >> MantissaShift) * InvTwoPow53;
  }

  // Is the event stored? Centrality window and random downscaling (see downscaleConfig)
  bool keepEvent(uint64_t globalBC, float cent)
  {
    constexpr uint64_t SeedMultiplier = 0xD6E8FEB86659FD93ULL;
    histos.fill(HIST("hDownscaleInfo"), 0.5);
    if (cent < downscaleConfig.cfgCentMin || cent >= downscaleConfig.cfgCentMax) {
      return false;
    }
    histos.fill(HIST("hDownscaleInfo"), 1.5);
    if (downscaleConfig.cfgEventFraction < 1.f && uniformFromKey(globalBC ^ (static_cast<uint64_t>(downscaleConfig.cfgSeed) * SeedMultiplier)) >= downscaleConfig.cfgEventFraction) {
      return false;
    }
    histos.fill(HIST("hDownscaleInfo"), 2.5);
    return true;
  }

  // rho of the collision from the PWGJE rho estimator (one BkgChargedRhos row per JCollision, 1:1 with aod::Collisions)

  static float getRho(EventCandidates::iterator const& collision, JetCollisionRhos const& rhos)
  {
    if (rhos.size() != 1) {
      LOGF(fatal, "Expected 1 BkgChargedRhos row for collision %ld, found %ld: add o2-analysis-je-estimator-rho (processChargedCollisions) to the workflow", collision.globalIndex(), rhos.size());
    }
    const auto row = rhos.begin();
    if (row.collisionId() != collision.globalIndex()) {
      LOGF(fatal, "BkgChargedRhos row belongs to collision %d, not %ld", row.collisionId(), collision.globalIndex());
    }
    return row.rho();
  }

  // ---------------------------------------------------------------- jets

  template <typename TCollision>
  bool isSelectedCollision(TCollision const& collision)
  {
    if (rctCut.requireRCTFlagChecker && !rctChecker(collision)) {
      return false;
    }
    if (cfgEventTypepp && (!collision.selection_bit(aod::evsel::kNoSameBunchPileup) ||
                           !collision.selection_bit(aod::evsel::kIsGoodZvtxFT0vsPV) ||
                           !collision.selection_bit(aod::evsel::kNoTimeFrameBorder) ||
                           (useNoITSROFrameBorder && !collision.selection_bit(aod::evsel::kNoITSROFrameBorder)))) {
      return false;
    }
    if (useNoCollInTimeRangeStandard && !collision.selection_bit(aod::evsel::kNoCollInTimeRangeStandard)) {
      return false;
    }
    if (useGoodITSLayersAll && !collision.selection_bit(aod::evsel::kIsGoodITSLayersAll)) {
      return false;
    }
    return collision.sel8() && collision.trackOccupancyInTimeRange() < cfgCutOccupancy;
  }

  // Events with at least two selected Lambdas, plus the V0 jets of the event with their Lambda constituents and the
  // event rho. The stored events can be downscaled (downscaleConfig).
  void processDataWithJets(EventCandidates::iterator const& collision, aod::BCs const&, AllTrackCandidates const&, ResoV0s const& V0s,
                           V0JetsWithConstituents const& jets, JetCollisionRhos const& rhos)
  {
    histos.fill(HIST("hEvtSelInfo"), 0.5);
    if (!isSelectedCollision(collision)) {
      return;
    }
    histos.fill(HIST("hEvtSelInfo"), 1.5);
    const auto selected = selectLambdas(collision, V0s);
    if (selected.size() < NLambdaMin) {
      return;
    }
    const float cent = cfgCentTypepp ? collision.centFT0M() : collision.centFT0C();
    if (!keepEvent(collision.bc_as<aod::BCs>().globalBC(), cent)) {
      return;
    }
    const float rho = getRho(collision, rhos);
    histos.fill(HIST("hRhoCent"), cent, rho);
    fillEventAndPairTables(cent, collision.posZ(), selected);
    fillJetTable(collision, jets, selected, rho);
  }
  PROCESS_SWITCH(LambdaSpinCorrJetUpcProducer, processDataWithJets, "Process data: Lambdas, the V0 jets (PWGJE) containing them and rho (needs o2-analysis-je-estimator-rho)", true);

  // Same as processDataWithJets, but with charged jets (tracks only) and geometric Lambda-jet matching (DeltaR < R)
  void processDataWithChargedJets(EventCandidates::iterator const& collision, aod::BCs const&, AllTrackCandidates const&, ResoV0s const& V0s,
                                  ChargedJetsWithConstituents const& jets, aod::JTrackPIs const& trackPIs, JetCollisionRhos const& rhos)
  {
    histos.fill(HIST("hEvtSelInfo"), 0.5);
    if (!isSelectedCollision(collision)) {
      return;
    }
    histos.fill(HIST("hEvtSelInfo"), 1.5);
    const auto selected = selectLambdas(collision, V0s);
    if (selected.size() < NLambdaMin) {
      return;
    }
    const float cent = cfgCentTypepp ? collision.centFT0M() : collision.centFT0C();
    if (!keepEvent(collision.bc_as<aod::BCs>().globalBC(), cent)) {
      return;
    }
    const float rho = getRho(collision, rhos);
    histos.fill(HIST("hRhoCent"), cent, rho);
    fillEventAndPairTables(cent, collision.posZ(), selected);
    fillChargedJetTable(collision, jets, trackPIs, selected, rho);
  }
  PROCESS_SWITCH(LambdaSpinCorrJetUpcProducer, processDataWithChargedJets, "Process data: Lambdas, the charged jets (PWGJE, tracks only) with Lambdas inside DeltaR < R, and rho", false);

  // ---------------------------------------------------------------- UPC

  // Minimal stand-in for the UD collision tables, so that SGSelector::trueGap can be used on raw AO2Ds
  struct UpcGapInput {
    int gap = o2::aod::sgselector::NoGap;
    float ampFV0A = 0.f;
    float ampFT0A = 0.f;
    float ampFT0C = 0.f;
    float energyZNA = -999.f; // no ZDC entry in the BC: no neutron
    float energyZNC = -999.f;
    [[nodiscard]] int gapSide() const { return gap; }
    [[nodiscard]] float totalFV0AmplitudeA() const { return ampFV0A; }
    [[nodiscard]] float totalFT0AmplitudeA() const { return ampFT0A; }
    [[nodiscard]] float totalFT0AmplitudeC() const { return ampFT0C; }
    [[nodiscard]] float energyCommonZNA() const { return energyZNA; }
    [[nodiscard]] float energyCommonZNC() const { return energyZNC; }
  };

  // negative threshold = not used (trueGap rejects on value > threshold)
  static float upcThreshold(float threshold) { return threshold < 0.f ? std::numeric_limits<float>::infinity() : threshold; }

  // UPC event selection: returns the gap side (0 = A, 1 = C, 2 = double gap) of an accepted
  // collision, -1 otherwise. Same gap logic as the PWGUD SG candidate producer + trueGap, plus the
  // ZN-time neutron class (|t| < 2 ns), as in derivedupcanalysis and the PWGUD/PWGHF UPC analyses.
  template <typename TCollision, typename TBCs>
  int getUPCGapSide(TCollision const& collision, TBCs const& bcs)
  {
    histos.fill(HIST("hUPCEvtSel"), 0.5);
    // sel8 without the TVX trigger requirement, plus pile-up and quality cuts
    if (!collision.selection_bit(aod::evsel::kNoTimeFrameBorder) ||
        (useNoITSROFrameBorder && !collision.selection_bit(aod::evsel::kNoITSROFrameBorder)) ||
        (upcConfig.rejectSameBunchPileup && !collision.selection_bit(aod::evsel::kNoSameBunchPileup)) ||
        (upcConfig.useNoCollInTimeRangeNarrow && !collision.selection_bit(aod::evsel::kNoCollInTimeRangeNarrow)) ||
        (useNoCollInTimeRangeStandard && !collision.selection_bit(aod::evsel::kNoCollInTimeRangeStandard)) ||
        (useGoodITSLayersAll && !collision.selection_bit(aod::evsel::kIsGoodITSLayersAll)) ||
        (upcConfig.requireVertexITSTPC && !collision.selection_bit(aod::evsel::kIsVertexITSTPC)) ||
        collision.trackOccupancyInTimeRange() >= cfgCutOccupancy ||
        (rctCut.requireRCTFlagChecker && !rctChecker(collision)) ||
        (upcConfig.requireUPCMode && !(collision.flags() & o2::dataformats::Vertex<o2::dataformats::TimeStamp<int>>::Flags::UPCMode))) {
      return o2::aod::sgselector::NoGap;
    }
    histos.fill(HIST("hUPCEvtSel"), 1.5);
    if (!collision.has_foundBC()) {
      return o2::aod::sgselector::NoGap;
    }

    // FIT gap in the BCs compatible with the collision time
    auto bc = collision.template foundBC_as<TBCs>();
    const auto bcRange = udhelpers::compatibleBCs(collision, sgCuts.NDtcoll(), bcs, sgCuts.minNBCs());
    const auto sgResult = sgSelector.IsSelected(sgCuts, collision, bcRange, bc);
    histos.fill(HIST("hUPCGapSideSG"), sgResult.value);
    if (sgResult.value != o2::aod::sgselector::SingleGapA && sgResult.value != o2::aod::sgselector::SingleGapC && sgResult.value != o2::aod::sgselector::DoubleGap) {
      return o2::aod::sgselector::NoGap;
    }
    histos.fill(HIST("hUPCEvtSel"), 2.5);

    // FIT amplitudes and ZN energies of the selected BC (as in the SG candidate producer), then trueGap
    auto newbc = bc;
    if (sgResult.bc && sgResult.value != o2::aod::sgselector::DoubleGap) {
      newbc = *(sgResult.bc);
    }
    UpcGapInput gapInput;
    gapInput.gap = sgResult.value;
    if (newbc.has_foundFV0()) {
      gapInput.ampFV0A = udhelpers::FV0AmplitudeA(newbc.foundFV0());
    }
    if (newbc.has_foundFT0()) {
      gapInput.ampFT0A = udhelpers::FT0AmplitudeA(newbc.foundFT0());
      gapInput.ampFT0C = udhelpers::FT0AmplitudeC(newbc.foundFT0());
    }
    // ZDC entry of the BC; a missing entry or channel means no signal (O2 returns -inf for both)
    float timeZNA = -std::numeric_limits<float>::infinity();
    float timeZNC = -std::numeric_limits<float>::infinity();
    if (newbc.has_zdc()) {
      const auto zdc = newbc.zdc();
      gapInput.energyZNA = zdc.energyCommonZNA();
      gapInput.energyZNC = zdc.energyCommonZNC();
      timeZNA = zdc.timeZNA();
      timeZNC = zdc.timeZNC();
    }
    const int gapSide = sgSelector.trueGap(gapInput, upcThreshold(upcConfig.fv0aMax), upcThreshold(upcConfig.ft0aMax), upcThreshold(upcConfig.ft0cMax), upcThreshold(upcConfig.zdcMax));
    histos.fill(HIST("hUPCGapSideTrue"), gapSide);
    if (gapSide != o2::aod::sgselector::SingleGapA && gapSide != o2::aod::sgselector::SingleGapC && gapSide != o2::aod::sgselector::DoubleGap) {
      return o2::aod::sgselector::NoGap;
    }
    // a single gap needs FIT activity on the other side (e.g. gap A: FT0C above threshold), unless the
    // FIT double-gap events moved to a single gap by ZN activity are explicitly kept
    if (!upcConfig.keepReclassifiedDG && gapSide != sgResult.value) {
      return o2::aod::sgselector::NoGap;
    }
    histos.fill(HIST("hUPCEvtSel"), 3.5);

    // neutron class from the ZN times: Xn if |time| < zdcTimeCut, 0n otherwise (incl. no signal)
    histos.fill(HIST("hUPCZNTime"), timeZNA, timeZNC, gapSide);
    if (upcConfig.useZdcTimeCut) {
      const bool neutronsA = std::abs(timeZNA) < upcConfig.zdcTimeCut;
      const bool neutronsC = std::abs(timeZNC) < upcConfig.zdcTimeCut;
      const bool goodNeutronClass = (gapSide == o2::aod::sgselector::SingleGapA && !neutronsA && neutronsC) || // 0nXn
                                    (gapSide == o2::aod::sgselector::SingleGapC && neutronsA && !neutronsC) || // Xn0n
                                    (gapSide == o2::aod::sgselector::DoubleGap && !neutronsA && !neutronsC);   // 0n0n
      if (!goodNeutronClass) {
        return o2::aod::sgselector::NoGap;
      }
    }
    histos.fill(HIST("hUPCEvtSel"), 4.5);

    const bool keepGap = upcConfig.cfgGapSide < 0 ? (gapSide == o2::aod::sgselector::SingleGapA || gapSide == o2::aod::sgselector::SingleGapC) : (gapSide == upcConfig.cfgGapSide);
    if (!keepGap) {
      return o2::aod::sgselector::NoGap;
    }
    histos.fill(HIST("hUPCEvtSel"), 5.5);
    histos.fill(HIST("hUPCNContrib"), collision.numContrib(), gapSide);
    return gapSide;
  }

  // UPC (gap) events with at least two selected Lambdas. The cent column of LambdaEvents holds the gap side.
  void processDataUPC(EventCandidates::iterator const& collision, BCsWithFIT const& bcs, aod::FT0s const&, aod::FV0As const&, aod::FDDs const&, aod::Zdcs const&, AllTrackCandidates const&, ResoV0s const& V0s)
  {
    const int gapSide = getUPCGapSide(collision, bcs);
    if (gapSide < 0) {
      return;
    }
    histos.fill(HIST("hEvtSelInfo"), 0.5);
    histos.fill(HIST("hEvtSelInfo"), 1.5);
    const auto selected = selectLambdas(collision, V0s);
    if (selected.size() < NLambdaMin) {
      return;
    }
    fillEventAndPairTables(static_cast<float>(gapSide), collision.posZ(), selected);
  }
  PROCESS_SWITCH(LambdaSpinCorrJetUpcProducer, processDataUPC, "Process data: UPC events (gap selection, no sel8); LambdaEvents cent = gap side (0 A, 1 C, 2 DG)", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<LambdaSpinCorrJetUpcProducer>(cfgc)};
}
