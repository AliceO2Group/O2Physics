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
/// \author prottay.das@cern.ch
/// \author sourav.kundu@cern.ch
/// \author ravindra.singh@cern.ch

#include "PWGJE/DataModel/Jet.h"
#include "PWGLF/DataModel/LFStrangenessPIDTables.h"
#include "PWGLF/DataModel/LFStrangenessTables.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/CCDB/RCTSelectionFlags.h"
#include "Common/Core/RecoDecay.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/ASoAHelpers.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/BinningPolicy.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <Math/GenVector/Boost.h>
#include <Math/Vector3Dfwd.h>
#include <Math/Vector4D.h> // IWYU pragma: keep (do not replace with Math/Vector4Dfwd.h)
#include <Math/Vector4Dfwd.h>
#include <TMath.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::aod::rctsel;

using dauTracks = soa::Join<aod::DauTrackExtras, aod::DauTrackTPCPIDs>;
using v0Candidates = soa::Join<aod::V0CollRefs, aod::V0Cores, aod::V0Extras>;

struct LfTaskLambdaSpinCorr {

  Service<o2::ccdb::BasicCCDBManager> ccdb;

  struct : ConfigurableGroup {
    Configurable<bool> requireRCTFlagChecker{"requireRCTFlagChecker", true, "Check event quality in run condition table"};
    Configurable<std::string> cfgEvtRCTFlagCheckerLabel{"cfgEvtRCTFlagCheckerLabel", "CBT_hadronPID", "Evt sel: RCT flag checker label"};
    Configurable<bool> cfgEvtRCTFlagCheckerZDCCheck{"cfgEvtRCTFlagCheckerZDCCheck", false, "Evt sel: RCT flag checker ZDC check"};
    Configurable<bool> cfgEvtRCTFlagCheckerLimitAcceptAsBad{"cfgEvtRCTFlagCheckerLimitAcceptAsBad", true, "Evt sel: RCT flag checker treat Limited Acceptance As Bad"};
  } rctCut;
  // mixing
  Configurable<int> cosCalculation{"cosCalculation", 0, "cos calculation"};
  Configurable<int> mixingCombination{"mixingCombination", 0, "mixing Combination"};
  Configurable<int> cfgCutOccupancy{"cfgCutOccupancy", 2000, "Occupancy cut"};
  ConfigurableAxis axisVertex{"axisVertex", {5, -10, 10}, "vertex axis for bin"};
  ConfigurableAxis axisMultiplicityClass{"axisMultiplicityClass", {8, 0, 80}, "multiplicity percentile for bin"};
  Configurable<int> nMix{"nMix", 5, "number of event mixing"};
  Configurable<float> ptMix{"ptMix", 1.0, "pt cut on mixing"};
  Configurable<float> etaMix{"etaMix", 0.4, "eta cut on mixing"};
  Configurable<float> phiMix{"phiMix", 0.2, "phi cut on mixing"};
  // fill output
  Configurable<bool> additionalEvSel{"additionalEvSel", false, "additionalEvSel"};
  Configurable<bool> additionalEvSel3{"additionalEvSel3", false, "additionalEvSel3"};
  Configurable<bool> additionalEvSel4{"additionalEvSel4", false, "additionalEvSel4"};
  Configurable<bool> additionalEvSel5{"additionalEvSel5", false, "additionalEvSel5"};
  Configurable<bool> fillGEN{"fillGEN", false, "filling generated histograms"};
  Configurable<bool> fillQA{"fillQA", false, "filling QA histograms"};

  // events
  Configurable<float> cfgCutVertex{"cfgCutVertex", 10.0f, "Accepted z-vertex range"};
  Configurable<float> cfgCutCentralityMax{"cfgCutCentralityMax", 50.0f, "Accepted maximum Centrality"};
  Configurable<float> cfgCutCentralityMin{"cfgCutCentralityMin", 30.0f, "Accepted minimum Centrality"};

  // Configs for track
  Configurable<float> cfgCutPt{"cfgCutPt", 0.2, "Pt cut on daughter track"};
  Configurable<float> cfgCutEta{"cfgCutEta", 0.8, "Eta cut on daughter track"};
  // Configs for V0
  Configurable<float> confV0PtMin{"confV0PtMin", 0.f, "Minimum transverse momentum of V0"};
  Configurable<float> confV0PtMax{"confV0PtMax", 0.f, "Maximum transverse momentum of V0"};
  Configurable<float> confV0Rap{"confV0Rap", 0.8f, "Rapidity range of V0"};
  Configurable<float> confV0DCADaughMax{"confV0DCADaughMax", 0.2f, "Maximum DCA between the V0 daughters"};
  Configurable<double> confV0CPAMin{"confV0CPAMin", 0.9998f, "Minimum CPA of V0"};
  Configurable<float> confV0TranRadV0Min{"confV0TranRadV0Min", 1.5f, "Minimum transverse radius"};
  Configurable<float> confV0TranRadV0Max{"confV0TranRadV0Max", 100.f, "Maximum transverse radius"};
  Configurable<double> cMaxV0DCA{"cMaxV0DCA", 1.2, "Maximum V0 DCA to PV"};
  Configurable<float> cMinV0DCAPr{"cMinV0DCAPr", 0.05, "Minimum V0 daughters DCA to PV for Pr"};
  Configurable<float> cMinV0DCAPi{"cMinV0DCAPi", 0.05, "Minimum V0 daughters DCA to PV for Pi"};
  Configurable<float> cMaxV0LifeTime{"cMaxV0LifeTime", 20, "Maximum V0 life time"};

  // config for V0 daughters
  Configurable<float> confDaughEta{"confDaughEta", 0.8f, "V0 Daugh sel: max eta"};
  Configurable<float> cfgDaughPrPt{"cfgDaughPrPt", 0.4, "minimum daughter proton pt"};
  Configurable<float> cfgDaughPiPt{"cfgDaughPiPt", 0.2, "minimum daughter pion pt"};
  Configurable<float> confDaughTPCnclsMin{"confDaughTPCnclsMin", 50.f, "V0 Daugh sel: Min. nCls TPC"};
  Configurable<double> confDaughDCAMin{"confDaughDCAMin", 0.08f, "V0 Daugh sel:  Max. DCA Daugh to PV (cm)"};
  Configurable<float> confDaughPIDCuts{"confDaughPIDCuts", 3, "PID selections for Lambda daughters"};

  Configurable<int> iMNbins{"iMNbins", 100, "Number of bins in invariant mass"};
  Configurable<float> lbinIM{"lbinIM", 1.0, "lower bin value in IM histograms"};
  Configurable<float> hbinIM{"hbinIM", 1.2, "higher bin value in IM histograms"};
  Configurable<int> iMNbinspair{"iMNbinspair", 400, "Number of bins in invariant mass pair"};
  Configurable<float> lbinIMpair{"lbinIMpair", 0.0, "lower bin value in IMpair histograms"};
  Configurable<float> hbinIMpair{"hbinIMpair", 8.0, "higher bin value in IMpair histograms"};

  ConfigurableAxis configcentAxis{"configcentAxis", {VARIABLE_WIDTH, 0.0, 10.0, 40.0, 80.0}, "Cent V0M"};
  ConfigurableAxis configthnAxisPt{"configthnAxisPt", {VARIABLE_WIDTH, 0.2, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.5, 8.0, 10.0, 100.0}, "#it{p}_{T} (GeV/#it{c})"};
  ConfigurableAxis configthnAxisPol{"configthnAxisPol", {VARIABLE_WIDTH, -1.0, -0.6, -0.2, 0, 0.2, 0.4, 0.8}, "Pol"};

  // Lambda pairs inside the same V0 jet (processDataJets). Jets from the PWGJE V0 jet finder
  // (o2-analysis-je-jet-finder-v0-data-charged with candPDG = 3122).
  // Kept in one group: the task is close to the framework limit of 99 data members.
  struct : ConfigurableGroup {
    std::string prefix = "jetConfiguration";
    Configurable<std::vector<float>> jetRadii{"jetRadii", std::vector<float>{}, "Accepted jet radii R (empty: all radii of the jet finder)"};
    Configurable<float> jetPtMin{"jetPtMin", 5.f, "Minimum jet pT (GeV/c)"};
    Configurable<float> jetPtMax{"jetPtMax", 1000.f, "Maximum jet pT (GeV/c)"};
    Configurable<float> jetEtaMax{"jetEtaMax", 0.9f, "Track acceptance |eta|, used for the jet eta cut"};
    Configurable<bool> useFiducialEta{"useFiducialEta", true, "Jet axis inside |eta| < jetEtaMax - R (false: |eta| < jetEtaMax)"};
    Configurable<bool> doMixing{"doMixing", true, "Also fill the mixed-event in-jet sparses"};
    Configurable<bool> mixRequireInJet{"mixRequireInJet", true, "Mixed event: the replacing Lambda must be inside a selected jet with the same R (false: any selected Lambda)"};
    ConfigurableAxis configthnAxisJetPt{"configthnAxisJetPt", {VARIABLE_WIDTH, 5.0, 10.0, 15.0, 20.0, 30.0, 50.0, 200.0}, "#it{p}_{T,jet} (GeV/#it{c})"};
    ConfigurableAxis configthnAxisJetR{"configthnAxisJetR", {VARIABLE_WIDTH, 0.15, 0.25, 0.35, 0.45, 0.55, 0.65}, "jet #it{R}"};
    ConfigurableAxis configthnAxisJetPairDeltaR{"configthnAxisJetPairDeltaR", {VARIABLE_WIDTH, 0.0, 0.1, 0.2, 0.3, 0.4, 0.6, 0.8, 1.2}, "#Delta#it{R}_{#Lambda#Lambda}"};
  } jetConfiguration;

  HistogramRegistry histos{"histos", {}, OutputObjHandlingPolicy::AnalysisObject};
  RCTFlagsChecker rctChecker;
  void init(o2::framework::InitContext&)
  {
    rctChecker.init(rctCut.cfgEvtRCTFlagCheckerLabel, rctCut.cfgEvtRCTFlagCheckerZDCCheck, rctCut.cfgEvtRCTFlagCheckerLimitAcceptAsBad);
    AxisSpec thnAxisInvMass{iMNbins, lbinIM, hbinIM, "#it{M} (GeV/#it{c}^{2})"};
    AxisSpec thnAxisInvMasspair{iMNbinspair, lbinIMpair, hbinIMpair, "#it{M} (GeV/#it{c}^{2})"};
    histos.add("hEvtSelInfo", "hEvtSelInfo", kTH1F, {{10, 0, 10.0}});
    histos.add("hPtDiff", "hPtDiff", kTH1F, {{1000, 0, 100.0}});
    histos.add("hPhiDiff", "hPhiDiff", kTH1F, {{800, -8.0, 8.0}});
    histos.add("hRDiff", "hRDiff", kTH1F, {{640, -16.0, 16.0}});
    histos.add("hv0Mult", "hv0Mult", kTH1F, {{10001, -0.5, 10000.5}});
    histos.add("hCentrality", "Centrality distribution", kTH1F, {{configcentAxis}});
    histos.add("hSparseLambdaLambda", "hSparseLambdaLambda", HistType::kTHnSparseF, {thnAxisInvMass, thnAxisInvMass, configthnAxisPol, configcentAxis, thnAxisInvMasspair}, true);
    histos.add("hSparseLambdaAntiLambda", "hSparseLambdaAntiLambda", HistType::kTHnSparseF, {thnAxisInvMass, thnAxisInvMass, configthnAxisPol, configcentAxis, thnAxisInvMasspair}, true);
    histos.add("hSparseAntiLambdaAntiLambda", "hSparseAntiLambdaAntiLambda", HistType::kTHnSparseF, {thnAxisInvMass, thnAxisInvMass, configthnAxisPol, configcentAxis, thnAxisInvMasspair}, true);

    histos.add("hSparseLambdaLambdaMixed", "hSparseLambdaLambdaMixed", HistType::kTHnSparseF, {thnAxisInvMass, thnAxisInvMass, configthnAxisPol, configcentAxis, thnAxisInvMasspair}, true);
    histos.add("hSparseLambdaAntiLambdaMixed", "hSparseLambdaAntiLambdaMixed", HistType::kTHnSparseF, {thnAxisInvMass, thnAxisInvMass, configthnAxisPol, configcentAxis, thnAxisInvMasspair}, true);
    histos.add("hSparseAntiLambdaAntiLambdaMixed", "hSparseAntiLambdaAntiLambdaMixed", HistType::kTHnSparseF, {thnAxisInvMass, thnAxisInvMass, configthnAxisPol, configcentAxis, thnAxisInvMasspair}, true);

    if (fillQA) {
      ///////// along quantization axes///////////
      histos.add("hSparseLambdaLambdaQA", "hSparseLambdaLambdaQA", HistType::kTHnSparseF, {thnAxisInvMass, thnAxisInvMass, configthnAxisPol, configcentAxis, thnAxisInvMasspair}, true);
      histos.add("hSparseLambdaAntiLambdaQA", "hSparseLambdaAntiLambdaQA", HistType::kTHnSparseF, {thnAxisInvMass, thnAxisInvMass, configthnAxisPol, configcentAxis, thnAxisInvMasspair}, true);
      histos.add("hSparseAntiLambdaAntiLambdaQA", "hSparseAntiLambdaAntiLambdaQA", HistType::kTHnSparseF, {thnAxisInvMass, thnAxisInvMass, configthnAxisPol, configcentAxis, thnAxisInvMasspair}, true);
    }
    if (fillGEN) {
      histos.add("hSparseLambdaLambdaMC", "hSparseLambdaLambdaMC", HistType::kTHnSparseF, {thnAxisInvMass, thnAxisInvMass, configthnAxisPol, configcentAxis, thnAxisInvMasspair}, true);
      histos.add("hSparseLambdaAntiLambdaMC", "hSparseLambdaAntiLambdaMC", HistType::kTHnSparseF, {thnAxisInvMass, thnAxisInvMass, configthnAxisPol, configcentAxis, thnAxisInvMasspair}, true);
      histos.add("hSparseAntiLambdaAntiLambdaMC", "hSparseAntiLambdaAntiLambdaMC", HistType::kTHnSparseF, {thnAxisInvMass, thnAxisInvMass, configthnAxisPol, configcentAxis, thnAxisInvMasspair}, true);
      if (fillQA) {
        histos.add("hSparseLambdaLambdaMCQA", "hSparseLambdaLambdaMCQA", HistType::kTHnSparseF, {thnAxisInvMass, thnAxisInvMass, configthnAxisPol, configcentAxis, thnAxisInvMasspair}, true);
        histos.add("hSparseLambdaAntiLambdaMCQA", "hSparseLambdaAntiLambdaMCQA", HistType::kTHnSparseF, {thnAxisInvMass, thnAxisInvMass, configthnAxisPol, configcentAxis, thnAxisInvMasspair}, true);
        histos.add("hSparseAntiLambdaAntiLambdaMCQA", "hSparseAntiLambdaAntiLambdaMCQA", HistType::kTHnSparseF, {thnAxisInvMass, thnAxisInvMass, configthnAxisPol, configcentAxis, thnAxisInvMasspair}, true);
      }
    }
    // Lambda pairs inside the same V0 jet (only booked when processDataJets is enabled)
    if (doprocessDataJets) {
      histos.add("hJetPtR", "Selected jets;#it{p}_{T,jet} (GeV/#it{c});jet #it{R}", kTH2F, {{200, 0.0, 200.0}, {jetConfiguration.configthnAxisJetR}});
      histos.add("hNLambdaInJet", "Selected #Lambda/#bar{#Lambda} per selected jet;#it{N}_{#Lambda} in jet;#it{p}_{T,jet} (GeV/#it{c})", kTH2F, {{10, -0.5, 9.5}, {jetConfiguration.configthnAxisJetPt}});
      // axes: m(1), m(2), cos(Delta theta), centrality, DeltaR(Lambda, Lambda), pT(jet).
      // One set of sparses per jet-radius class (folders JetR02, JetR04, JetR06), to keep each THnSparse small.
      const std::vector<AxisSpec> axesJetSparse = {thnAxisInvMass, thnAxisInvMass, configthnAxisPol, configcentAxis, jetConfiguration.configthnAxisJetPairDeltaR, jetConfiguration.configthnAxisJetPt};
      for (const auto& dir : JetRClassDir) {
        for (const auto& name : {"hSparseLambdaLambdaJet", "hSparseLambdaAntiLambdaJet", "hSparseAntiLambdaAntiLambdaJet",
                                 "hSparseLambdaLambdaJetMixed", "hSparseLambdaAntiLambdaJetMixed", "hSparseAntiLambdaAntiLambdaJetMixed"}) {
          const std::string histName = std::string(dir) + "/" + name;
          histos.add(histName.c_str(), histName.c_str(), HistType::kTHnSparseF, axesJetSparse, true);
        }
      }
    }
  }

  template <typename Collision, typename V0>
  bool selectionV0(Collision const& collision, V0 const& candidate)
  {
    if (std::abs(candidate.dcav0topv()) > cMaxV0DCA) {
      return false;
    }
    const float pT = candidate.pt();
    const float tranRad = candidate.v0radius();
    const float dcaDaughv0 = std::abs(candidate.dcaV0daughters());
    const float cpav0 = candidate.v0cosPA();

    float ctauLambda = candidate.distovertotmom(collision.posX(), collision.posY(), collision.posZ()) * (o2::constants::physics::MassLambda);

    if (pT < confV0PtMin) {
      return false;
    }
    if (pT > confV0PtMax) {
      return false;
    }
    if (dcaDaughv0 > confV0DCADaughMax) {
      return false;
    }
    if (cpav0 < confV0CPAMin) {
      return false;
    }
    if (tranRad < confV0TranRadV0Min) {
      return false;
    }
    if (tranRad > confV0TranRadV0Max) {
      return false;
    }
    if (std::abs(ctauLambda) > cMaxV0LifeTime) {
      return false;
    }
    if (std::abs(candidate.yLambda()) > confV0Rap) {
      return false;
    }
    return true;
  }

  template <typename V0, typename T>
  bool isSelectedV0Daughter(V0 const& candidate, T const& track, int pid)
  {
    const auto tpcNClsF = track.tpcNClsFound();
    const auto ncr = 70;
    const auto ncrfc = 0.8;

    if (track.tpcNClsCrossedRows() < ncr) {
      return false;
    }
    if (tpcNClsF < confDaughTPCnclsMin) {
      return false;
    }
    if (track.tpcCrossedRowsOverFindableCls() < ncrfc) {
      return false;
    }

    if (pid == 0 && std::abs(track.tpcNSigmaPr()) > confDaughPIDCuts) {
      return false;
    }
    if (pid == 1 && std::abs(track.tpcNSigmaPi()) > confDaughPIDCuts) {
      return false;
    }
    if (pid == 0 && (candidate.positivept() < cfgDaughPrPt || candidate.negativept() < cfgDaughPiPt)) {
      return false;
    }
    if (pid == 1 && (candidate.positivept() < cfgDaughPiPt || candidate.negativept() < cfgDaughPrPt)) {
      return false;
    }
    if (std::abs(candidate.positiveeta()) > confDaughEta || std::abs(candidate.negativeeta()) > confDaughEta) {
      return false;
    }

    if (pid == 0 && (std::abs(candidate.dcapostopv()) < cMinV0DCAPr || std::abs(candidate.dcanegtopv()) < cMinV0DCAPi)) {
      return false;
    }
    if (pid == 1 && (std::abs(candidate.dcapostopv()) < cMinV0DCAPi || std::abs(candidate.dcanegtopv()) < cMinV0DCAPr)) {
      return false;
    }

    return true;
  }

  bool shouldReject(bool lambdaTag, bool aLambdaTag,
                    const ROOT::Math::PxPyPzMVector& Lambdadummy,
                    const ROOT::Math::PxPyPzMVector& AntiLambdadummy)
  {
    const double minMass = 1.09;
    const double maxMass = 1.14;
    return (lambdaTag && aLambdaTag &&
            (Lambdadummy.M() > minMass && Lambdadummy.M() < maxMass) &&
            (AntiLambdadummy.M() > minMass && AntiLambdadummy.M() < maxMass));
  }

  void fillHistograms(bool tag1, bool tag2, bool tag3, bool tag4,
                      const ROOT::Math::PxPyPzMVector& particle1, const ROOT::Math::PxPyPzMVector& particle2,
                      const ROOT::Math::PxPyPzMVector& daughpart1, const ROOT::Math::PxPyPzMVector& daughpart2,
                      double centrality, int datatype)
  {

    // auto particle1Dummy = ROOT::Math::PxPyPzMVector(particle1.Px(), particle1.Py(), particle1.Pz(), 1.115683);
    // auto particle2Dummy = ROOT::Math::PxPyPzMVector(particle2.Px(), particle2.Py(), particle2.Pz(), 1.115683);
    auto particle1Dummy = ROOT::Math::PxPyPzMVector(particle1.Px(), particle1.Py(), particle1.Pz(), particle1.M());
    auto particle2Dummy = ROOT::Math::PxPyPzMVector(particle2.Px(), particle2.Py(), particle2.Pz(), particle2.M());
    auto pairDummy = particle1Dummy + particle2Dummy;

    // auto pairParticle = particle1 + particle2;

    ROOT::Math::Boost boostPairToCM{pairDummy.BoostToCM()}; // boosting vector for pair CM
    // Boosting both Lambdas to Lambda-Lambda pair rest frame
    auto lambda1CM = boostPairToCM(particle1Dummy);
    auto lambda2CM = boostPairToCM(particle2Dummy);

    // Step 2: Boost Each Lambda to its Own Rest Frame
    ROOT::Math::Boost boostLambda1ToCM{lambda1CM.BoostToCM()};
    ROOT::Math::Boost boostLambda2ToCM{lambda2CM.BoostToCM()};

    // Also boost the daughter protons to the same frame
    auto proton1pairCM = boostPairToCM(daughpart1); // proton1 to pair CM
    auto proton2pairCM = boostPairToCM(daughpart2); // proton2 to pair CM

    // Boost protons into their respective Lambda rest frames
    auto proton1LambdaRF = boostLambda1ToCM(proton1pairCM);
    auto proton2LambdaRF = boostLambda2ToCM(proton2pairCM);

    auto cosThetaDiff = -999.0;
    if (cosCalculation == 0) {
      cosThetaDiff = proton1LambdaRF.Vect().Unit().Dot(proton2LambdaRF.Vect().Unit());
    }

    if (cosCalculation == 1) {
      ROOT::Math::XYZVector quantizationAxis = lambda1CM.Vect().Unit();
      double cosTheta1 = proton1LambdaRF.Vect().Unit().Dot(quantizationAxis);
      double cosTheta2 = proton2LambdaRF.Vect().Unit().Dot(quantizationAxis);
      cosThetaDiff = cosTheta1 * cosTheta2;
    }
    double deltaPhi = RecoDecay::constrainAngle(particle1.Phi() - particle2.Phi(), 0.0);
    double deltaR = TMath::Sqrt(TMath::Power(particle1.Eta() - particle2.Eta(), 2.0) + TMath::Power(deltaPhi, 2.0));
    if (datatype == 0) {
      if (tag1 && tag3) {
        histos.fill(HIST("hSparseLambdaLambda"), particle1.M(), particle2.M(), cosThetaDiff, centrality, deltaR);
      }
      if (tag2 && tag4) {
        histos.fill(HIST("hSparseAntiLambdaAntiLambda"), particle1.M(), particle2.M(), cosThetaDiff, centrality, deltaR);
      }
      if (tag1 && tag4) {
        histos.fill(HIST("hSparseLambdaAntiLambda"), particle1.M(), particle2.M(), cosThetaDiff, centrality, deltaR);
      }
      if (tag2 && tag3) {
        histos.fill(HIST("hSparseLambdaAntiLambda"), particle2.M(), particle1.M(), cosThetaDiff, centrality, deltaR);
      }
    }

    if (datatype == 1) {
      if (tag1 && tag3) {
        histos.fill(HIST("hSparseLambdaLambdaMC"), particle1.M(), particle2.M(), cosThetaDiff, centrality, deltaR);
      }
      if (tag2 && tag4) {
        histos.fill(HIST("hSparseAntiLambdaAntiLambdaMC"), particle1.M(), particle2.M(), cosThetaDiff, centrality, deltaR);
      }
      if (tag1 && tag4) {
        histos.fill(HIST("hSparseLambdaAntiLambdaMC"), particle1.M(), particle2.M(), cosThetaDiff, centrality, deltaR);
      }
      if (tag2 && tag3) {
        histos.fill(HIST("hSparseLambdaAntiLambdaMC"), particle2.M(), particle1.M(), cosThetaDiff, centrality, deltaR);
      }
    }

    if (datatype == 2) {
      if (tag1 && tag3) {
        histos.fill(HIST("hSparseLambdaLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, centrality, deltaR);
      }
      if (tag2 && tag4) {
        histos.fill(HIST("hSparseAntiLambdaAntiLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, centrality, deltaR);
      }
      if (tag1 && tag4) {
        histos.fill(HIST("hSparseLambdaAntiLambdaMixed"), particle1.M(), particle2.M(), cosThetaDiff, centrality, deltaR);
      }
      if (tag2 && tag3) {
        histos.fill(HIST("hSparseLambdaAntiLambdaMixed"), particle2.M(), particle1.M(), cosThetaDiff, centrality, deltaR);
      }
    }
  }

  std::tuple<int, int, bool> getLambdaTags(const auto& v0, const auto& collision)
  {
    auto postrack = v0.template posTrack_as<AllTrackCandidates>();
    auto negtrack = v0.template negTrack_as<AllTrackCandidates>();

    int lambdaTag = 0;
    int aLambdaTag = 0;

    const auto signpos = postrack.sign();
    const auto signneg = negtrack.sign();

    if (signpos < 0 || signneg > 0) {
      return {0, 0, false}; // Invalid candidate
    }

    if (isSelectedV0Daughter(v0, postrack, 0) && isSelectedV0Daughter(v0, negtrack, 1)) {
      lambdaTag = 1;
    }
    if (isSelectedV0Daughter(v0, negtrack, 0) && isSelectedV0Daughter(v0, postrack, 1)) {
      aLambdaTag = 1;
    }

    if (!lambdaTag && !aLambdaTag) {
      return {0, 0, false}; // No valid tags
    }

    if (!selectionV0(collision, v0)) {
      return {0, 0, false}; // Fails selection
    }

    return {lambdaTag, aLambdaTag, true}; // Valid candidate
  }

  std::tuple<int, int, bool> getLambdaTagsDD(const auto& v0, const auto& collision)
  {
    auto postrack = v0.template posTrackExtra_as<dauTracks>();
    auto negtrack = v0.template negTrackExtra_as<dauTracks>();

    int lambdaTag = 0;
    int aLambdaTag = 0;

    if (isSelectedV0Daughter(v0, postrack, 0) && isSelectedV0Daughter(v0, negtrack, 1)) {
      lambdaTag = 1;
    }
    if (isSelectedV0Daughter(v0, negtrack, 0) && isSelectedV0Daughter(v0, postrack, 1)) {
      aLambdaTag = 1;
    }

    if (!lambdaTag && !aLambdaTag) {
      return {0, 0, false}; // No valid tags
    }

    if (!selectionV0(collision, v0)) {
      return {0, 0, false}; // Fails selection
    }

    return {lambdaTag, aLambdaTag, true}; // Valid candidate
  }

  std::tuple<int, int, bool> getLambdaTagsMC(const auto& v0, const auto& collision)
  {
    auto postrack = v0.template posTrack_as<TrackMCRecTable>();
    auto negtrack = v0.template negTrack_as<TrackMCRecTable>();

    int lambdaTag = 0;
    int aLambdaTag = 0;

    const auto signpos = postrack.sign();
    const auto signneg = negtrack.sign();

    if (signpos < 0 || signneg > 0) {
      return {0, 0, false}; // Invalid candidate
    }

    if (isSelectedV0Daughter(v0, postrack, 0) && isSelectedV0Daughter(v0, negtrack, 1)) {
      lambdaTag = 1;
    }
    if (isSelectedV0Daughter(v0, negtrack, 0) && isSelectedV0Daughter(v0, postrack, 1)) {
      aLambdaTag = 1;
    }

    if (!lambdaTag && !aLambdaTag) {
      return {0, 0, false}; // No valid tags
    }

    if (!selectionV0(collision, v0)) {
      return {0, 0, false}; // Fails selection
    }

    const auto netav = 0.8;
    if (std::abs(v0.eta()) > netav) {
      return {0, 0, false}; // Fails selection
    }

    return {lambdaTag, aLambdaTag, true}; // Valid candidate
  }
  ROOT::Math::PxPyPzMVector lambda0, antiLambda0, proton0, pion0, antiProton0, antiPion0;
  ROOT::Math::PxPyPzMVector lambda, antiLambda, proton, pion, antiProton, antiPion;
  ROOT::Math::PxPyPzMVector lambda2, antiLambda2, proton2, pion2, antiProton2, antiPion2;
  ROOT::Math::PxPyPzMVector lambdamc, antiLambdamc, protonmc, pionmc, antiProtonmc, antiPionmc;
  ROOT::Math::PxPyPzMVector lambda2mc, antiLambda2mc, proton2mc, pion2mc, antiProton2mc, antiPion2mc;

  Filter collisionFilter = nabs(aod::collision::posZ) < cfgCutVertex;
  Filter centralityFilter = (nabs(aod::cent::centFT0C) < cfgCutCentralityMax && nabs(aod::cent::centFT0C) > cfgCutCentralityMin);
  // Filter acceptanceFilter = (nabs(aod::track::eta) < cfgCutEta && nabs(aod::track::pt) > cfgCutPt);

  // using EventCandidates = soa::Filtered<soa::Join<aod::Collisions, aod::EvSels, aod::FT0Mults, aod::FV0Mults, aod::TPCMults, aod::CentFV0As, aod::CentFT0Ms, aod::CentFT0Cs, aod::CentFT0As, aod::Mults>>;
  using EventCandidates = soa::Filtered<soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Cs>>;
  using AllTrackCandidates = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection, aod::pidTPCFullPi, aod::pidTPCFullPr>;
  using ResoV0s = aod::V0Datas;

  void processData(EventCandidates::iterator const& collision, AllTrackCandidates const& /*tracks*/, ResoV0s const& V0s)
  {
    histos.fill(HIST("hEvtSelInfo"), 0.5);
    if (rctCut.requireRCTFlagChecker && !rctChecker(collision)) {
      return;
    }
    histos.fill(HIST("hEvtSelInfo"), 1.5);
    if (!collision.sel8()) {
      return;
    }
    histos.fill(HIST("hEvtSelInfo"), 2.5);
    auto centrality = collision.centFT0C();
    int occupancy = collision.trackOccupancyInTimeRange();
    if (additionalEvSel && (!collision.selection_bit(aod::evsel::kNoSameBunchPileup) || !collision.selection_bit(aod::evsel::kIsGoodZvtxFT0vsPV))) {
      return;
    }
    histos.fill(HIST("hEvtSelInfo"), 3.5);
    if (additionalEvSel3 && (!collision.selection_bit(aod::evsel::kNoTimeFrameBorder) || !collision.selection_bit(aod::evsel::kNoITSROFrameBorder))) {
      return;
    }
    histos.fill(HIST("hEvtSelInfo"), 4.5);
    if (additionalEvSel4 && !collision.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStandard)) {
      return;
    }
    histos.fill(HIST("hEvtSelInfo"), 5.5);
    if (additionalEvSel5 && !collision.selection_bit(o2::aod::evsel::kIsGoodITSLayersAll)) {
      return;
    }
    histos.fill(HIST("hEvtSelInfo"), 6.5);
    if (occupancy > cfgCutOccupancy) {
      return;
    }
    histos.fill(HIST("hEvtSelInfo"), 7.5);
    histos.fill(HIST("hCentrality"), centrality);
    for (const auto& v0 : V0s) {
      auto [lambdaTag, aLambdaTag, isValid] = getLambdaTags(v0, collision);
      if (!isValid) {
        continue;
      }
      if (lambdaTag && aLambdaTag) {
        continue;
      }
      if (lambdaTag) {
        proton = ROOT::Math::PxPyPzMVector(v0.pxpos(), v0.pypos(), v0.pzpos(), o2::constants::physics::MassProton);
        antiPion = ROOT::Math::PxPyPzMVector(v0.pxneg(), v0.pyneg(), v0.pzneg(), o2::constants::physics::MassPionCharged);
        lambda = proton + antiPion;
      }
      if (aLambdaTag) {
        antiProton = ROOT::Math::PxPyPzMVector(v0.pxneg(), v0.pyneg(), v0.pzneg(), o2::constants::physics::MassProton);
        pion = ROOT::Math::PxPyPzMVector(v0.pxpos(), v0.pypos(), v0.pzpos(), o2::constants::physics::MassPionCharged);
        antiLambda = antiProton + pion;
      }
      if (lambdaTag && (lambda.M() < lbinIM || lambda.M() > hbinIM)) {
        continue;
      }
      if (aLambdaTag && (antiLambda.M() < lbinIM || antiLambda.M() > hbinIM)) {
        continue;
      }
      auto postrack1 = v0.template posTrack_as<AllTrackCandidates>();
      auto negtrack1 = v0.template negTrack_as<AllTrackCandidates>();

      // 2nd loop for combination of lambda lambda
      for (const auto& v02 : V0s) {
        if (v02.index() <= v0.index()) {
          continue;
        }
        auto [lambdaTag2, aLambdaTag2, isValid2] = getLambdaTags(v02, collision);
        if (!isValid2) {
          continue;
        }
        if (lambdaTag2 && aLambdaTag2) {
          continue;
        }
        if (lambdaTag2) {
          proton2 = ROOT::Math::PxPyPzMVector(v02.pxpos(), v02.pypos(), v02.pzpos(), o2::constants::physics::MassProton);
          antiPion2 = ROOT::Math::PxPyPzMVector(v02.pxneg(), v02.pyneg(), v02.pzneg(), o2::constants::physics::MassPionCharged);
          lambda2 = proton2 + antiPion2;
        }
        if (aLambdaTag2) {
          antiProton2 = ROOT::Math::PxPyPzMVector(v02.pxneg(), v02.pyneg(), v02.pzneg(), o2::constants::physics::MassProton);
          pion2 = ROOT::Math::PxPyPzMVector(v02.pxpos(), v02.pypos(), v02.pzpos(), o2::constants::physics::MassPionCharged);
          antiLambda2 = antiProton2 + pion2;
        }
        if (lambdaTag2 && (lambda2.M() < lbinIM || lambda2.M() > hbinIM)) {
          continue;
        }
        if (aLambdaTag2 && (antiLambda2.M() < lbinIM || antiLambda2.M() > hbinIM)) {
          continue;
        }
        auto postrack2 = v02.template posTrack_as<AllTrackCandidates>();
        auto negtrack2 = v02.template negTrack_as<AllTrackCandidates>();
        if (postrack1.globalIndex() == postrack2.globalIndex() || negtrack1.globalIndex() == negtrack2.globalIndex()) {
          continue;
        }
        if (lambdaTag && lambdaTag2) {
          fillHistograms(1, 0, 1, 0, lambda, lambda2, proton, proton2, centrality, 0);
        }
        if (aLambdaTag && aLambdaTag2) {
          fillHistograms(0, 1, 0, 1, antiLambda, antiLambda2, antiProton, antiProton2, centrality, 0);
        }
        if (lambdaTag && aLambdaTag2) {
          fillHistograms(1, 0, 0, 1, lambda, antiLambda2, proton, antiProton2, centrality, 0);
        }
        if (aLambdaTag && lambdaTag2) {
          fillHistograms(0, 1, 1, 0, antiLambda, lambda2, antiProton, proton2, centrality, 0);
        }
      }
    }
  }
  PROCESS_SWITCH(LfTaskLambdaSpinCorr, processData, "Process data", false);

  // Processing Event Mixing
  SliceCache cache;
  using BinningType = ColumnBinningPolicy<aod::collision::PosZ, aod::cent::CentFT0C>;
  BinningType colBinning{{axisVertex, axisMultiplicityClass}};
  Preslice<aod::V0Datas> tracksPerCollisionV0 = aod::v0data::collisionId;
  void processME(EventCandidates const& collisions, AllTrackCandidates const&, ResoV0s const& V0s)
  {
    for (auto& [collision1, collision2] : selfCombinations(colBinning, nMix, -1, collisions, collisions)) {
      // LOGF(info, "Mixed event collisions: (%d, %d)", collision1.index(), collision2.index());
      if (rctCut.requireRCTFlagChecker && !rctChecker(collision1)) {
        continue;
      }
      if (rctCut.requireRCTFlagChecker && !rctChecker(collision2)) {
        continue;
      }
      int occupancy1 = collision1.trackOccupancyInTimeRange();
      int occupancy2 = collision2.trackOccupancyInTimeRange();

      if (collision1.index() == collision2.index()) {
        continue;
      }
      if (!collision1.sel8() || !collision2.sel8()) {
        continue;
      }
      if (additionalEvSel && (!collision1.selection_bit(aod::evsel::kNoSameBunchPileup) || !collision1.selection_bit(aod::evsel::kIsGoodZvtxFT0vsPV))) {
        continue;
      }
      if (occupancy1 > cfgCutOccupancy) {
        continue;
      }
      if (additionalEvSel && (!collision2.selection_bit(aod::evsel::kNoSameBunchPileup) || !collision2.selection_bit(aod::evsel::kIsGoodZvtxFT0vsPV))) {
        continue;
      }
      if (occupancy2 > cfgCutOccupancy) {
        continue;
      }

      if (additionalEvSel3 && (!collision1.selection_bit(aod::evsel::kNoTimeFrameBorder) || !collision1.selection_bit(aod::evsel::kNoITSROFrameBorder))) {
        continue;
      }
      if (additionalEvSel4 && !collision1.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStandard)) {
        continue;
      }
      if (additionalEvSel5 && !collision1.selection_bit(o2::aod::evsel::kIsGoodITSLayersAll)) {
        continue;
      }

      if (additionalEvSel3 && (!collision2.selection_bit(aod::evsel::kNoTimeFrameBorder) || !collision2.selection_bit(aod::evsel::kNoITSROFrameBorder))) {
        continue;
      }
      if (additionalEvSel4 && !collision2.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStandard)) {
        continue;
      }
      if (additionalEvSel5 && !collision2.selection_bit(o2::aod::evsel::kIsGoodITSLayersAll)) {
        continue;
      }

      auto centrality = collision1.centFT0C();
      auto groupV01 = V0s.sliceBy(tracksPerCollisionV0, collision1.globalIndex());
      auto groupV02 = V0s.sliceBy(tracksPerCollisionV0, collision1.globalIndex());
      auto groupV03 = V0s.sliceBy(tracksPerCollisionV0, collision2.globalIndex());
      // for (auto& [t1, t2, t3] : soa::combinations(o2::soa::CombinationsFullIndexPolicy(groupV01, groupV02, groupV03))) {
      // LOGF(info, "Mixed event collisions: (%d, %d, %d)", t1.collisionId(),t2.collisionId(),t3.collisionId());

      // auto maxV0Size = 1400;
      // if (groupV01.size() > maxV0Size || groupV02.size() > maxV0Size || groupV03.size() > maxV0Size) {
      //  continue;
      // }
      // bool pairStatus[1500][1500] = {{false}};

      size_t rows = groupV03.size() + 20;
      size_t cols = groupV01.size() + 20;
      std::vector<std::vector<bool>> pairStatus(rows, std::vector<bool>(cols, false));
      histos.fill(HIST("hv0Mult"), groupV01.size());
      for (auto& [t1, t2] : soa::combinations(o2::soa::CombinationsFullIndexPolicy(groupV01, groupV02))) {
        bool pairfound = false;
        if (t2.index() <= t1.index()) {
          continue;
        }
        if (t1.collisionId() != t2.collisionId()) {
          continue;
        }

        auto [lambdaTag1, aLambdaTag1, isValid1] = getLambdaTags(t1, collision1);
        auto [lambdaTag2, aLambdaTag2, isValid2] = getLambdaTags(t2, collision1);
        if (!isValid1) {
          continue;
        }
        if (!isValid2) {
          continue;
        }
        if (lambdaTag1 && aLambdaTag1) {
          continue;
        }
        if (lambdaTag2 && aLambdaTag2) {
          continue;
        }
        auto postrack1 = t1.template posTrack_as<AllTrackCandidates>();
        auto negtrack1 = t1.template negTrack_as<AllTrackCandidates>();
        auto postrack2 = t2.template posTrack_as<AllTrackCandidates>();
        auto negtrack2 = t2.template negTrack_as<AllTrackCandidates>();
        if (postrack1.globalIndex() == postrack2.globalIndex() || negtrack1.globalIndex() == negtrack2.globalIndex()) {
          continue;
        }
        // auto samePairSumPt = t1.pt() + t2.pt();
        double deltaPhiSame = RecoDecay::constrainAngle(t1.phi() - t2.phi(), 0.0);
        auto samePairR = TMath::Sqrt(TMath::Power(deltaPhiSame, 2.0) + TMath::Power(t1.eta() - t2.eta(), 2.0));

        if (lambdaTag1) {
          proton0 = ROOT::Math::PxPyPzMVector(t1.pxpos(), t1.pypos(), t1.pzpos(), o2::constants::physics::MassProton);
          antiPion0 = ROOT::Math::PxPyPzMVector(t1.pxneg(), t1.pyneg(), t1.pzneg(), o2::constants::physics::MassPionCharged);
          lambda0 = proton0 + antiPion0;
        }
        if (aLambdaTag1) {
          antiProton0 = ROOT::Math::PxPyPzMVector(t1.pxneg(), t1.pyneg(), t1.pzneg(), o2::constants::physics::MassProton);
          pion0 = ROOT::Math::PxPyPzMVector(t1.pxpos(), t1.pypos(), t1.pzpos(), o2::constants::physics::MassPionCharged);
          antiLambda0 = antiProton0 + pion0;
        }
        if (lambdaTag1 && (lambda0.M() < lbinIM || lambda0.M() > hbinIM)) {
          continue;
        }
        if (aLambdaTag1 && (antiLambda0.M() < lbinIM || antiLambda0.M() > hbinIM)) {
          continue;
        }
        if (lambdaTag2) {
          proton = ROOT::Math::PxPyPzMVector(t2.pxpos(), t2.pypos(), t2.pzpos(), o2::constants::physics::MassProton);
          antiPion = ROOT::Math::PxPyPzMVector(t2.pxneg(), t2.pyneg(), t2.pzneg(), o2::constants::physics::MassPionCharged);
          lambda = proton + antiPion;
        }
        if (aLambdaTag2) {
          antiProton = ROOT::Math::PxPyPzMVector(t2.pxneg(), t2.pyneg(), t2.pzneg(), o2::constants::physics::MassProton);
          pion = ROOT::Math::PxPyPzMVector(t2.pxpos(), t2.pypos(), t2.pzpos(), o2::constants::physics::MassPionCharged);
          antiLambda = antiProton + pion;
        }
        if (lambdaTag2 && (lambda.M() < lbinIM || lambda.M() > hbinIM)) {
          continue;
        }
        if (aLambdaTag2 && (antiLambda.M() < lbinIM || antiLambda.M() > hbinIM)) {
          continue;
        }
        for (const auto& t3 : groupV03) {
          // if (pairStatus[t3.index()][t2.index()]) {
          // LOGF(info, "repeat match found v0 id: (%d, %d)", t3.index(), t2.index());
          // continue;
          // }
          if (pairStatus[t3.index()][t2.index()]) {
            continue;
          }
          if (t1.collisionId() == t3.collisionId()) {
            continue;
          }
          auto [lambdaTag3, aLambdaTag3, isValid3] = getLambdaTags(t3, collision2);
          if (!isValid3) {
            continue;
          }
          if (lambdaTag3 && aLambdaTag3) {
            continue;
          }
          if (lambdaTag1 != lambdaTag3 || aLambdaTag1 != aLambdaTag3) {
            continue;
          }

          if (lambdaTag3) {
            proton2 = ROOT::Math::PxPyPzMVector(t3.pxpos(), t3.pypos(), t3.pzpos(), o2::constants::physics::MassProton);
            antiPion2 = ROOT::Math::PxPyPzMVector(t3.pxneg(), t3.pyneg(), t3.pzneg(), o2::constants::physics::MassPionCharged);
            lambda2 = proton2 + antiPion2;
          }
          if (aLambdaTag3) {
            antiProton2 = ROOT::Math::PxPyPzMVector(t3.pxneg(), t3.pyneg(), t3.pzneg(), o2::constants::physics::MassProton);
            pion2 = ROOT::Math::PxPyPzMVector(t3.pxpos(), t3.pypos(), t3.pzpos(), o2::constants::physics::MassPionCharged);
            antiLambda2 = antiProton2 + pion2;
          }
          if (lambdaTag3 && (lambda2.M() < lbinIM || lambda2.M() > hbinIM)) {
            continue;
          }
          if (aLambdaTag3 && (antiLambda2.M() < lbinIM || antiLambda2.M() > hbinIM)) {
            continue;
          }
          double deltaPhiMix = RecoDecay::constrainAngle(t3.phi() - t2.phi(), 0.0);
          auto mixPairR = TMath::Sqrt(TMath::Power(deltaPhiMix, 2.0) + TMath::Power(t3.eta() - t2.eta(), 2.0));
          auto etaDiff = t1.eta() - t3.eta();
          auto phiDiff = RecoDecay::constrainAngle(t1.phi() - t3.phi(), 0.0);

          histos.fill(HIST("hPtDiff"), t1.pt() - t3.pt());
          histos.fill(HIST("hPhiDiff"), phiDiff);
          histos.fill(HIST("hRDiff"), etaDiff);

          if (mixingCombination == 0 && std::abs(t1.pt() - t3.pt()) > ptMix) {
            continue;
          }
          if (mixingCombination == 0 && t1.eta() * t3.eta() > 0 && std::abs(etaDiff) > etaMix) {
            continue;
          }
          if (mixingCombination == 0 && phiDiff > phiMix) {
            continue;
          }

          if (mixingCombination == 1 && std::abs(t1.pt() - t3.pt()) > ptMix) {
            continue;
          }
          if (mixingCombination == 1 && std::abs(mixPairR - samePairR) > etaMix) {
            continue;
          }

          if (lambdaTag2 && lambdaTag3) {
            fillHistograms(1, 0, 1, 0, lambda, lambda2, proton, proton2, centrality, 2);
          } else if (aLambdaTag2 && aLambdaTag3) {
            fillHistograms(0, 1, 0, 1, antiLambda, antiLambda2, antiProton, antiProton2, centrality, 2);
          } else if (lambdaTag2 && aLambdaTag3) {
            fillHistograms(1, 0, 0, 1, lambda, antiLambda2, proton, antiProton2, centrality, 2);
          } else if (aLambdaTag2 && lambdaTag3) {
            fillHistograms(0, 1, 1, 0, antiLambda, lambda2, antiProton, proton2, centrality, 2);
          } else {
            continue;
          }
          pairfound = true;
          pairStatus[t3.index()][t2.index()] = true;
          // LOGF(info, "v0 id: (%d, %d)", t3.index(), t2.index());
          if (pairfound) {
            // LOGF(info, "Pair found");
            break;
          }
        }
      }
    }
  }
  PROCESS_SWITCH(LfTaskLambdaSpinCorr, processME, "Process data ME", true);

  Filter v0der = (nabs(aod::v0data::dcapostopv) > cMinV0DCAPr && nabs(aod::v0data::dcanegtopv) > cMinV0DCAPi && nabs(aod::v0data::dcaV0daughters) < confV0DCADaughMax);
  using v0Cand = soa::Filtered<v0Candidates>;

  // void processDerivedData(soa::Join<aod::StraCollisions, aod::StraCents, aod::StraEvSels, aod::StraStamps>::iterator const& collision, v0Candidates const& V0s, dauTracks const&)
  void processDerivedData(soa::Join<aod::StraCollisions, aod::StraCents, aod::StraEvSels, aod::StraEvSelExtras, aod::StraStamps>::iterator const& collision, v0Cand const& V0s, dauTracks const&)
  {
    histos.fill(HIST("hEvtSelInfo"), 0.5);
    if (rctCut.requireRCTFlagChecker && !rctChecker(collision)) {
      return;
    }
    histos.fill(HIST("hEvtSelInfo"), 1.5);
    if (!collision.sel8()) {
      return;
    }
    histos.fill(HIST("hEvtSelInfo"), 2.5);
    auto centrality = collision.centFT0C();
    int occupancy = collision.trackOccupancyInTimeRange();
    if (additionalEvSel && (!collision.selection_bit(aod::evsel::kNoSameBunchPileup) || !collision.selection_bit(aod::evsel::kIsGoodZvtxFT0vsPV))) {
      return;
    }
    histos.fill(HIST("hEvtSelInfo"), 3.5);
    if (additionalEvSel3 && (!collision.selection_bit(aod::evsel::kNoTimeFrameBorder) || !collision.selection_bit(aod::evsel::kNoITSROFrameBorder))) {
      return;
    }
    histos.fill(HIST("hEvtSelInfo"), 4.5);
    if (additionalEvSel4 && !collision.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStandard)) {
      return;
    }
    histos.fill(HIST("hEvtSelInfo"), 5.5);
    if (additionalEvSel5 && !collision.selection_bit(o2::aod::evsel::kIsGoodITSLayersAll)) {
      return;
    }
    histos.fill(HIST("hEvtSelInfo"), 6.5);
    if (occupancy > cfgCutOccupancy) {
      return;
    }
    histos.fill(HIST("hEvtSelInfo"), 7.5);
    histos.fill(HIST("hCentrality"), centrality);

    for (const auto& v0 : V0s) {
      auto [lambdaTag, aLambdaTag, isValid] = getLambdaTagsDD(v0, collision);
      if (!isValid) {
        continue;
      }

      if (lambdaTag && aLambdaTag) {
        continue;
      }

      if (lambdaTag) {
        proton = ROOT::Math::PxPyPzMVector(v0.pxpos(), v0.pypos(), v0.pzpos(), o2::constants::physics::MassProton);
        antiPion = ROOT::Math::PxPyPzMVector(v0.pxneg(), v0.pyneg(), v0.pzneg(), o2::constants::physics::MassPionCharged);
        lambda = proton + antiPion;
      }
      if (aLambdaTag) {
        antiProton = ROOT::Math::PxPyPzMVector(v0.pxneg(), v0.pyneg(), v0.pzneg(), o2::constants::physics::MassProton);
        pion = ROOT::Math::PxPyPzMVector(v0.pxpos(), v0.pypos(), v0.pzpos(), o2::constants::physics::MassPionCharged);
        antiLambda = antiProton + pion;
      }

      if (lambdaTag && (lambda.M() < lbinIM || lambda.M() > hbinIM)) {
        continue;
      }
      if (aLambdaTag && (antiLambda.M() < lbinIM || antiLambda.M() > hbinIM)) {
        continue;
      }

      // auto postrack1 = v0.template posTrackExtra_as<dauTracks>();
      // auto negtrack1 = v0.template negTrackExtra_as<dauTracks>();

      // 2nd loop for combination of lambda lambda
      for (const auto& v02 : V0s) {
        if (v02.index() <= v0.index()) {
          continue;
        }
        auto [lambdaTag2, aLambdaTag2, isValid2] = getLambdaTagsDD(v02, collision);
        if (!isValid2) {
          continue;
        }
        if (lambdaTag2 && aLambdaTag2) {
          continue;
        }
        if (lambdaTag2) {
          proton2 = ROOT::Math::PxPyPzMVector(v02.pxpos(), v02.pypos(), v02.pzpos(), o2::constants::physics::MassProton);
          antiPion2 = ROOT::Math::PxPyPzMVector(v02.pxneg(), v02.pyneg(), v02.pzneg(), o2::constants::physics::MassPionCharged);
          lambda2 = proton2 + antiPion2;
        }
        if (aLambdaTag2) {
          antiProton2 = ROOT::Math::PxPyPzMVector(v02.pxneg(), v02.pyneg(), v02.pzneg(), o2::constants::physics::MassProton);
          pion2 = ROOT::Math::PxPyPzMVector(v02.pxpos(), v02.pypos(), v02.pzpos(), o2::constants::physics::MassPionCharged);
          antiLambda2 = antiProton2 + pion2;
        }

        if (lambdaTag2 && (lambda2.M() < lbinIM || lambda2.M() > hbinIM)) {
          continue;
        }
        if (aLambdaTag2 && (antiLambda2.M() < lbinIM || antiLambda2.M() > hbinIM)) {
          continue;
        }

        // auto postrack2 = v02.template posTrackExtra_as<dauTracks>();
        // auto negtrack2 = v02.template negTrackExtra_as<dauTracks>();
        if (v0.posTrackExtraId() == v02.posTrackExtraId() || v0.negTrackExtraId() == v02.negTrackExtraId()) {
          continue;
        }

        if (lambdaTag && lambdaTag2) {
          fillHistograms(1, 0, 1, 0, lambda, lambda2, proton, proton2, centrality, 0);
        }
        if (aLambdaTag && aLambdaTag2) {
          fillHistograms(0, 1, 0, 1, antiLambda, antiLambda2, antiProton, antiProton2, centrality, 0);
        }
        if (lambdaTag && aLambdaTag2) {
          fillHistograms(1, 0, 0, 1, lambda, antiLambda2, proton, antiProton2, centrality, 0);
        }
        if (aLambdaTag && lambdaTag2) {
          fillHistograms(0, 1, 1, 0, antiLambda, lambda2, antiProton, proton2, centrality, 0);
        }
      }
    }
  }
  PROCESS_SWITCH(LfTaskLambdaSpinCorr, processDerivedData, "Process derived data", true);

  // Preslice<v0Candidates> tracksPerCollisionV0Mixed = o2::aod::v0data::straCollisionId; // for derived data only
  Preslice<v0Cand> tracksPerCollisionV0Mixed = o2::aod::v0data::straCollisionId; // for derived data only
  // void processDerivedDataMixed(soa::Join<aod::StraCollisions, aod::StraCents, aod::StraEvSels, aod::StraStamps> const& collisions, v0Candidates const& V0s, dauTracks const&)
  void processDerivedDataMixed(soa::Join<aod::StraCollisions, aod::StraCents, aod::StraEvSels, aod::StraEvSelExtras, aod::StraStamps> const& collisions, v0Cand const& V0s, dauTracks const&)

  {

    for (auto& [collision1, collision2] : selfCombinations(colBinning, nMix, -1, collisions, collisions)) {
      // LOGF(info, "Mixed event collisions: (%d, %d)", collision1.index(), collision2.index());
      if (rctCut.requireRCTFlagChecker && !rctChecker(collision1)) {
        continue;
      }
      if (rctCut.requireRCTFlagChecker && !rctChecker(collision2)) {
        continue;
      }
      int occupancy1 = collision1.trackOccupancyInTimeRange();
      int occupancy2 = collision2.trackOccupancyInTimeRange();

      if (collision1.index() == collision2.index()) {
        continue;
      }
      if (!collision1.sel8() || !collision2.sel8()) {
        continue;
      }
      if (additionalEvSel && (!collision1.selection_bit(aod::evsel::kNoSameBunchPileup) || !collision1.selection_bit(aod::evsel::kIsGoodZvtxFT0vsPV))) {
        continue;
      }
      if (occupancy1 > cfgCutOccupancy) {
        continue;
      }
      if (additionalEvSel && (!collision2.selection_bit(aod::evsel::kNoSameBunchPileup) || !collision2.selection_bit(aod::evsel::kIsGoodZvtxFT0vsPV))) {
        continue;
      }
      if (occupancy2 > cfgCutOccupancy) {
        continue;
      }
      if (additionalEvSel3 && (!collision1.selection_bit(aod::evsel::kNoTimeFrameBorder) || !collision1.selection_bit(aod::evsel::kNoITSROFrameBorder))) {
        continue;
      }
      if (additionalEvSel4 && !collision1.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStandard)) {
        continue;
      }
      if (additionalEvSel5 && !collision1.selection_bit(o2::aod::evsel::kIsGoodITSLayersAll)) {
        continue;
      }

      if (additionalEvSel3 && (!collision2.selection_bit(aod::evsel::kNoTimeFrameBorder) || !collision2.selection_bit(aod::evsel::kNoITSROFrameBorder))) {
        continue;
      }
      if (additionalEvSel4 && !collision2.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStandard)) {
        continue;
      }
      if (additionalEvSel5 && !collision2.selection_bit(o2::aod::evsel::kIsGoodITSLayersAll)) {
        continue;
      }
      auto centrality = collision1.centFT0C();
      // auto groupV01 = V0s.sliceBy(tracksPerCollisionV0Mixed, collision1.globalIndex());
      // auto groupV02 = V0s.sliceBy(tracksPerCollisionV0Mixed, collision1.globalIndex());
      // auto groupV03 = V0s.sliceBy(tracksPerCollisionV0Mixed, collision2.globalIndex());
      auto groupV01 = V0s.sliceBy(tracksPerCollisionV0Mixed, collision1.index());
      auto groupV02 = V0s.sliceBy(tracksPerCollisionV0Mixed, collision1.index());
      auto groupV03 = V0s.sliceBy(tracksPerCollisionV0Mixed, collision2.index());

      size_t rows = groupV03.size() + 1600;
      size_t cols = groupV01.size() + 1600;
      std::vector<std::vector<bool>> pairStatus(rows, std::vector<bool>(cols, false));
      histos.fill(HIST("hv0Mult"), groupV01.size());
      for (auto& [t1, t2] : soa::combinations(o2::soa::CombinationsFullIndexPolicy(groupV01, groupV02))) {
        bool pairfound = false;
        if (t2.index() <= t1.index()) {
          continue;
        }
        if (t1.straCollisionId() != t2.straCollisionId()) {
          continue;
        }

        auto [lambdaTag1, aLambdaTag1, isValid1] = getLambdaTagsDD(t1, collision1);
        auto [lambdaTag2, aLambdaTag2, isValid2] = getLambdaTagsDD(t2, collision1);
        if (!isValid1) {
          continue;
        }
        if (!isValid2) {
          continue;
        }
        if (lambdaTag1 && aLambdaTag1) {
          continue;
        }
        if (lambdaTag2 && aLambdaTag2) {
          continue;
        }
        // auto postrack1 = t1.template posTrackExtra_as<dauTracks>();
        // auto negtrack1 = t1.template negTrackExtra_as<dauTracks>();
        // auto postrack2 = t2.template posTrackExtra_as<dauTracks>();
        // auto negtrack2 = t2.template negTrackExtra_as<dauTracks>();
        if (t1.posTrackExtraId() == t2.posTrackExtraId() || t1.negTrackExtraId() == t2.negTrackExtraId()) {
          continue;
        }
        // auto samePairSumPt = t1.pt() + t2.pt();
        // auto samePairR = TMath::Sqrt(TMath::Power(t1.phi() - t2.phi(), 2.0) + TMath::Power(t1.eta() - t2.eta(), 2.0));

        double deltaPhiSame = RecoDecay::constrainAngle(t1.phi() - t2.phi(), 0.0);
        auto samePairR = TMath::Sqrt(TMath::Power(deltaPhiSame, 2.0) + TMath::Power(t1.eta() - t2.eta(), 2.0));

        if (lambdaTag1) {
          proton0 = ROOT::Math::PxPyPzMVector(t1.pxpos(), t1.pypos(), t1.pzpos(), o2::constants::physics::MassProton);
          antiPion0 = ROOT::Math::PxPyPzMVector(t1.pxneg(), t1.pyneg(), t1.pzneg(), o2::constants::physics::MassPionCharged);
          lambda0 = proton0 + antiPion0;
        }
        if (aLambdaTag1) {
          antiProton0 = ROOT::Math::PxPyPzMVector(t1.pxneg(), t1.pyneg(), t1.pzneg(), o2::constants::physics::MassProton);
          pion0 = ROOT::Math::PxPyPzMVector(t1.pxpos(), t1.pypos(), t1.pzpos(), o2::constants::physics::MassPionCharged);
          antiLambda0 = antiProton0 + pion0;
        }
        if (lambdaTag1 && (lambda0.M() < lbinIM || lambda0.M() > hbinIM)) {
          continue;
        }
        if (aLambdaTag1 && (antiLambda0.M() < lbinIM || antiLambda0.M() > hbinIM)) {
          continue;
        }
        if (lambdaTag2) {
          proton = ROOT::Math::PxPyPzMVector(t2.pxpos(), t2.pypos(), t2.pzpos(), o2::constants::physics::MassProton);
          antiPion = ROOT::Math::PxPyPzMVector(t2.pxneg(), t2.pyneg(), t2.pzneg(), o2::constants::physics::MassPionCharged);
          lambda = proton + antiPion;
        }
        if (aLambdaTag2) {
          antiProton = ROOT::Math::PxPyPzMVector(t2.pxneg(), t2.pyneg(), t2.pzneg(), o2::constants::physics::MassProton);
          pion = ROOT::Math::PxPyPzMVector(t2.pxpos(), t2.pypos(), t2.pzpos(), o2::constants::physics::MassPionCharged);
          antiLambda = antiProton + pion;
        }
        if (lambdaTag2 && (lambda.M() < lbinIM || lambda.M() > hbinIM)) {
          continue;
        }
        if (aLambdaTag2 && (antiLambda.M() < lbinIM || antiLambda.M() > hbinIM)) {
          continue;
        }

        for (const auto& t3 : groupV03) {
          if (pairStatus[t3.index()][t2.index()]) {
            continue;
          }
          if (t1.straCollisionId() == t3.straCollisionId()) {
            continue;
          }
          auto [lambdaTag3, aLambdaTag3, isValid3] = getLambdaTagsDD(t3, collision2);
          if (!isValid3) {
            continue;
          }
          if (lambdaTag3 && aLambdaTag3) {
            continue;
          }
          if (lambdaTag1 != lambdaTag3 || aLambdaTag1 != aLambdaTag3) {
            continue;
          }

          if (lambdaTag3) {
            proton2 = ROOT::Math::PxPyPzMVector(t3.pxpos(), t3.pypos(), t3.pzpos(), o2::constants::physics::MassProton);
            antiPion2 = ROOT::Math::PxPyPzMVector(t3.pxneg(), t3.pyneg(), t3.pzneg(), o2::constants::physics::MassPionCharged);
            lambda2 = proton2 + antiPion2;
          }
          if (aLambdaTag3) {
            antiProton2 = ROOT::Math::PxPyPzMVector(t3.pxneg(), t3.pyneg(), t3.pzneg(), o2::constants::physics::MassProton);
            pion2 = ROOT::Math::PxPyPzMVector(t3.pxpos(), t3.pypos(), t3.pzpos(), o2::constants::physics::MassPionCharged);
            antiLambda2 = antiProton2 + pion2;
          }
          if (lambdaTag3 && (lambda2.M() < lbinIM || lambda2.M() > hbinIM)) {
            continue;
          }

          if (aLambdaTag3 && (antiLambda2.M() < lbinIM || antiLambda2.M() > hbinIM)) {
            continue;
          }

          double deltaPhiMix = RecoDecay::constrainAngle(t3.phi() - t2.phi(), 0.0);
          auto mixPairR = TMath::Sqrt(TMath::Power(deltaPhiMix, 2.0) + TMath::Power(t3.eta() - t2.eta(), 2.0));

          auto etaDiff = t1.eta() - t3.eta();
          auto phiDiff = RecoDecay::constrainAngle(t1.phi() - t3.phi(), 0.0);

          histos.fill(HIST("hPtDiff"), t1.pt() - t3.pt());
          histos.fill(HIST("hPhiDiff"), phiDiff);
          histos.fill(HIST("hRDiff"), etaDiff);

          if (mixingCombination == 0 && std::abs(t1.pt() - t3.pt()) > ptMix) {
            continue;
          }
          if (mixingCombination == 0 && t1.eta() * t3.eta() > 0 && std::abs(etaDiff) > etaMix) {
            continue;
          }
          if (mixingCombination == 0 && phiDiff > phiMix) {
            continue;
          }
          if (mixingCombination == 1 && std::abs(t1.pt() - t3.pt()) > ptMix) {
            continue;
          }
          if (mixingCombination == 1 && std::abs(mixPairR - samePairR) > etaMix) {
            continue;
          }
          if (lambdaTag2 && lambdaTag3) {
            fillHistograms(1, 0, 1, 0, lambda, lambda2, proton, proton2, centrality, 2);
          } else if (aLambdaTag2 && aLambdaTag3) {
            fillHistograms(0, 1, 0, 1, antiLambda, antiLambda2, antiProton, antiProton2, centrality, 2);
          } else if (lambdaTag2 && aLambdaTag3) {
            fillHistograms(1, 0, 0, 1, lambda, antiLambda2, proton, antiProton2, centrality, 2);
          } else if (aLambdaTag2 && lambdaTag3) {
            fillHistograms(0, 1, 1, 0, antiLambda, lambda2, antiProton, proton2, centrality, 2);
          } else {
            continue;
          }
          pairfound = true;
          pairStatus[t3.index()][t2.index()] = true;
          if (pairfound) {
            break;
          }
        }
      }
    }
  }

  PROCESS_SWITCH(LfTaskLambdaSpinCorr, processDerivedDataMixed, "Process mixed derived data", true);

  using CollisionMCRecTableCentFT0C = soa::Join<aod::Collisions, aod::CentFT0Cs, aod::EvSels>;
  using TrackMCRecTable = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection, aod::pidTPCFullPi, aod::pidTPCFullPr>;
  using V0TrackCandidatesMC = soa::Join<aod::V0Datas, aod::McV0Labels>;

  void processMC(CollisionMCRecTableCentFT0C::iterator const& collision, TrackMCRecTable const& /*tracks*/, V0TrackCandidatesMC const& V0s)
  {

    // for (const auto& RecCollis : collision) {
    if (!collision.sel8()) {
      return;
    }
    if (std::abs(collision.posZ()) > cfgCutVertex) {
      return;
    }
    auto centrality = collision.centFT0C();
    histos.fill(HIST("hCentrality"), centrality);
    for (const auto& v0 : V0s) {
      auto [lambdaTag, aLambdaTag, isValid] = getLambdaTagsMC(v0, collision);
      if (!isValid) {
        continue;
      }
      if (lambdaTag) {
        proton = ROOT::Math::PxPyPzMVector(v0.pxpos(), v0.pypos(), v0.pzpos(), o2::constants::physics::MassProton);
        antiPion = ROOT::Math::PxPyPzMVector(v0.pxneg(), v0.pyneg(), v0.pzneg(), o2::constants::physics::MassPionCharged);
        lambda = proton + antiPion;
      }
      if (aLambdaTag) {
        antiProton = ROOT::Math::PxPyPzMVector(v0.pxneg(), v0.pyneg(), v0.pzneg(), o2::constants::physics::MassProton);
        pion = ROOT::Math::PxPyPzMVector(v0.pxpos(), v0.pypos(), v0.pzpos(), o2::constants::physics::MassPionCharged);
        antiLambda = antiProton + pion;
      }
      if (lambdaTag && aLambdaTag) {
        continue;
      }
      auto postrack1 = v0.template posTrack_as<TrackMCRecTable>();
      auto negtrack1 = v0.template negTrack_as<TrackMCRecTable>();
      // 2nd loop for combination of lambda lambda
      for (const auto& v02 : V0s) {
        if (v02.index() <= v0.index()) {
          continue;
        }
        auto [lambdaTag2, aLambdaTag2, isValid2] = getLambdaTagsMC(v02, collision);
        if (!isValid2) {
          continue;
        }
        if (lambdaTag2) {
          proton2 = ROOT::Math::PxPyPzMVector(v02.pxpos(), v02.pypos(), v02.pzpos(), o2::constants::physics::MassProton);
          antiPion2 = ROOT::Math::PxPyPzMVector(v02.pxneg(), v02.pyneg(), v02.pzneg(), o2::constants::physics::MassPionCharged);
          lambda2 = proton2 + antiPion2;
        }
        if (aLambdaTag2) {
          antiProton2 = ROOT::Math::PxPyPzMVector(v02.pxneg(), v02.pyneg(), v02.pzneg(), o2::constants::physics::MassProton);
          pion2 = ROOT::Math::PxPyPzMVector(v02.pxpos(), v02.pypos(), v02.pzpos(), o2::constants::physics::MassPionCharged);
          antiLambda2 = antiProton2 + pion2;
        }
        if (lambdaTag && aLambdaTag) {
          continue;
        }
        auto postrack2 = v02.template posTrack_as<TrackMCRecTable>();
        auto negtrack2 = v02.template negTrack_as<TrackMCRecTable>();
        if (postrack1.globalIndex() == postrack2.globalIndex() || negtrack1.globalIndex() == negtrack2.globalIndex()) {
          continue; // no shared decay products
        }
        if (lambdaTag && lambdaTag2) {
          fillHistograms(1, 0, 1, 0, lambda, lambda2, proton, proton2, centrality, 0);
        }
        if (aLambdaTag && aLambdaTag2) {
          fillHistograms(0, 1, 0, 1, antiLambda, antiLambda2, antiProton, antiProton2, centrality, 0);
        }
        if (lambdaTag && aLambdaTag2) {
          fillHistograms(1, 0, 0, 1, lambda, antiLambda2, proton, antiProton2, centrality, 0);
        }
        if (aLambdaTag && lambdaTag2) {
          fillHistograms(0, 1, 1, 0, antiLambda, lambda2, antiProton, proton2, centrality, 0);
        }
      }
    }
  }
  PROCESS_SWITCH(LfTaskLambdaSpinCorr, processMC, "Process montecarlo", false);

  // Processing Event Mixing MC
  void processMEMC(CollisionMCRecTableCentFT0C const& collisions, TrackMCRecTable const&, V0TrackCandidatesMC const& V0s)
  {
    for (auto& [collision1, collision2] : selfCombinations(colBinning, nMix, -1, collisions, collisions)) {
      // LOGF(info, "Mixed event collisions: (%d, %d)", collision1.index(), collision2.index());

      if (collision1.index() == collision2.index()) {
        continue;
      }
      if (!collision1.sel8() || !collision2.sel8()) {
        continue;
      }
      if (std::abs(collision1.posZ()) > cfgCutVertex) {
        continue;
      }
      if (std::abs(collision2.posZ()) > cfgCutVertex) {
        continue;
      }

      auto centrality = collision1.centFT0C();
      auto groupV01 = V0s.sliceBy(tracksPerCollisionV0, collision1.globalIndex());
      auto groupV02 = V0s.sliceBy(tracksPerCollisionV0, collision1.globalIndex());
      auto groupV03 = V0s.sliceBy(tracksPerCollisionV0, collision2.globalIndex());
      // for (auto& [t1, t2, t3] : soa::combinations(o2::soa::CombinationsFullIndexPolicy(groupV01, groupV02, groupV03))) {
      // LOGF(info, "Mixed event collisions: (%d, %d, %d)", t1.collisionId(),t2.collisionId(),t3.collisionId());
      auto maxV0Size = 1100;
      if (groupV01.size() > maxV0Size || groupV02.size() > maxV0Size || groupV03.size() > maxV0Size) {
        continue;
      }
      bool pairStatus[1150][1150] = {{false}};
      for (auto& [t1, t2] : soa::combinations(o2::soa::CombinationsFullIndexPolicy(groupV01, groupV02))) {
        bool pairfound = false;
        if (t2.index() <= t1.index()) {
          continue;
        }
        if (t1.collisionId() != t2.collisionId()) {
          continue;
        }
        auto [lambdaTag1, aLambdaTag1, isValid1] = getLambdaTagsMC(t1, collision1);
        auto [lambdaTag2, aLambdaTag2, isValid2] = getLambdaTagsMC(t2, collision1);
        if (!isValid1) {
          continue;
        }
        if (!isValid2) {
          continue;
        }
        if (lambdaTag1 && aLambdaTag1) {
          continue;
        }
        if (lambdaTag2 && aLambdaTag2) {
          continue;
        }
        auto postrack1 = t1.template posTrack_as<AllTrackCandidates>();
        auto negtrack1 = t1.template negTrack_as<AllTrackCandidates>();
        auto postrack2 = t2.template posTrack_as<AllTrackCandidates>();
        auto negtrack2 = t2.template negTrack_as<AllTrackCandidates>();
        if (postrack1.globalIndex() == postrack2.globalIndex() || negtrack1.globalIndex() == negtrack2.globalIndex()) {
          continue;
        }
        for (const auto& t3 : groupV03) {
          if (pairStatus[t3.index()][t2.index()]) {
            // LOGF(info, "repeat match found v0 id: (%d, %d)", t3.index(), t2.index());
            continue;
          }
          if (t1.collisionId() == t3.collisionId()) {
            continue;
          }
          auto [lambdaTag3, aLambdaTag3, isValid3] = getLambdaTagsMC(t3, collision2);
          if (!isValid3) {
            continue;
          }
          if (lambdaTag3 && aLambdaTag3) {
            continue;
          }
          if (lambdaTag1 != lambdaTag3 || aLambdaTag1 != aLambdaTag3) {
            continue;
          }
          if (std::abs(t1.pt() - t3.pt()) > ptMix) {
            continue;
          }
          if (std::abs(t1.eta() - t3.eta()) > etaMix) {
            continue;
          }
          if (std::abs(t1.phi() - t3.phi()) > phiMix) {
            continue;
          }
          if (lambdaTag2) {
            proton = ROOT::Math::PxPyPzMVector(t2.pxpos(), t2.pypos(), t2.pzpos(), o2::constants::physics::MassProton);
            antiPion = ROOT::Math::PxPyPzMVector(t2.pxneg(), t2.pyneg(), t2.pzneg(), o2::constants::physics::MassPionCharged);
            lambda = proton + antiPion;
          }
          if (aLambdaTag2) {
            antiProton = ROOT::Math::PxPyPzMVector(t2.pxneg(), t2.pyneg(), t2.pzneg(), o2::constants::physics::MassProton);
            pion = ROOT::Math::PxPyPzMVector(t2.pxpos(), t2.pypos(), t2.pzpos(), o2::constants::physics::MassPionCharged);
            antiLambda = antiProton + pion;
          }
          if (lambdaTag3) {
            proton2 = ROOT::Math::PxPyPzMVector(t3.pxpos(), t3.pypos(), t3.pzpos(), o2::constants::physics::MassProton);
            antiPion2 = ROOT::Math::PxPyPzMVector(t3.pxneg(), t3.pyneg(), t3.pzneg(), o2::constants::physics::MassPionCharged);
            lambda2 = proton2 + antiPion2;
          }
          if (aLambdaTag3) {
            antiProton2 = ROOT::Math::PxPyPzMVector(t3.pxneg(), t3.pyneg(), t3.pzneg(), o2::constants::physics::MassProton);
            pion2 = ROOT::Math::PxPyPzMVector(t3.pxpos(), t3.pypos(), t3.pzpos(), o2::constants::physics::MassPionCharged);
            antiLambda2 = antiProton2 + pion2;
          }
          if (lambdaTag2 && lambdaTag3) {
            fillHistograms(1, 0, 1, 0, lambda, lambda2, proton, proton2, centrality, 2);
          }
          if (aLambdaTag2 && aLambdaTag3) {
            fillHistograms(0, 1, 0, 1, antiLambda, antiLambda2, antiProton, antiProton2, centrality, 2);
          }
          if (lambdaTag2 && aLambdaTag3) {
            fillHistograms(1, 0, 0, 1, lambda, antiLambda2, proton, antiProton2, centrality, 2);
          }
          if (aLambdaTag2 && lambdaTag3) {
            fillHistograms(0, 1, 1, 0, antiLambda, lambda2, antiProton, proton2, centrality, 2);
          }
          pairfound = true;
          pairStatus[t3.index()][t2.index()] = true;
          if (pairfound) {
            // LOGF(info, "Pair found");
            break;
          }
        }
      }
    }
  }
  PROCESS_SWITCH(LfTaskLambdaSpinCorr, processMEMC, "Process MC ME", false);

  // =====================================================================================
  // Lambda-Lambda spin correlation for pairs inside the same V0 jet (AO2D input).
  // Jets: PWGJE V0 jet finder; the jet V0 constituents (candidatesIds) are rows of aod::V0Datas.
  // =====================================================================================
  using V0JetsWithConstituents = soa::Join<aod::V0ChargedJets, aod::V0ChargedJetConstituents>;
  // JCollisions are produced 1:1 with aod::Collisions by o2-analysis-je-jet-deriveddata-producer,
  // hence jet.collisionId() == collision.globalIndex()
  Preslice<V0JetsWithConstituents> jetsPerCollision = aod::jet::collisionId;
  static constexpr float JetRadiusScale = 100.f; // PWGJE stores the jet radius as R x 100

  // Jet-radius classes of the in-jet sparses: R <= 0.2, 0.2 < R <= 0.4, 0.4 < R <= 0.6 (jets with R > 0.6 are not filled)
  static constexpr int NJetRClasses = 3;
  static constexpr std::array<int, NJetRClasses> JetRClassMax = {20, 40, 60}; // upper edge of each class, R x 100
  static constexpr std::array<std::string_view, NJetRClasses> JetRClassDir = {"JetR02", "JetR04", "JetR06"};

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

  struct JetLambda {
    ROOT::Math::PxPyPzMVector lambda; // Lambda or AntiLambda
    ROOT::Math::PxPyPzMVector proton; // proton or antiproton daughter
    int status = -1;                  // 0 = Lambda, 1 = AntiLambda
    int64_t posTrackId = -1;
    int64_t negTrackId = -1;
    int jetR = -1; // R x 100 of the jet containing the candidate (-1: not taken from a jet)
  };

  static bool shareDaughters(JetLambda const& a, JetLambda const& b)
  {
    return a.posTrackId == b.posTrackId || a.negTrackId == b.negTrackId;
  }

  // event selection of processData
  template <typename TCollision>
  bool passEventSelection(TCollision const& collision)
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
    if (additionalEvSel3 && (!collision.selection_bit(aod::evsel::kNoTimeFrameBorder) || !collision.selection_bit(aod::evsel::kNoITSROFrameBorder))) {
      return false;
    }
    if (additionalEvSel4 && !collision.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStandard)) {
      return false;
    }
    if (additionalEvSel5 && !collision.selection_bit(o2::aod::evsel::kIsGoodITSLayersAll)) {
      return false;
    }
    return collision.trackOccupancyInTimeRange() <= cfgCutOccupancy;
  }

  template <typename TJet>
  bool selectJet(TJet const& jet)
  {
    const float jetR = jet.r() / JetRadiusScale;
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
    if (jet.pt() < jetConfiguration.jetPtMin || jet.pt() > jetConfiguration.jetPtMax) {
      return false;
    }
    const float jetEtaMax = jetConfiguration.useFiducialEta ? jetConfiguration.jetEtaMax - jetR : jetConfiguration.jetEtaMax.value;
    return std::abs(jet.eta()) < jetEtaMax;
  }

  // Lambda selection of processData: getLambdaTags, ambiguous (Lambda and AntiLambda) candidates rejected, mass window
  template <typename TV0, typename TCollision>
  bool buildJetLambda(TV0 const& v0, TCollision const& collision, int jetR, JetLambda& out)
  {
    auto [lambdaTag, aLambdaTag, isValid] = getLambdaTags(v0, collision);
    if (!isValid || (lambdaTag && aLambdaTag)) {
      return false;
    }
    const auto positive = ROOT::Math::PxPyPzMVector(v0.pxpos(), v0.pypos(), v0.pzpos(), lambdaTag ? o2::constants::physics::MassProton : o2::constants::physics::MassPionCharged);
    const auto negative = ROOT::Math::PxPyPzMVector(v0.pxneg(), v0.pyneg(), v0.pzneg(), lambdaTag ? o2::constants::physics::MassPionCharged : o2::constants::physics::MassProton);
    out.lambda = positive + negative;
    if (out.lambda.M() < lbinIM || out.lambda.M() > hbinIM) {
      return false;
    }
    out.proton = lambdaTag ? positive : negative;
    out.status = lambdaTag ? 0 : 1;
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
      if (buildJetLambda(v0, collision, jet.r(), candidate)) {
        selected.push_back(candidate);
      }
    }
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
      } else if (pairType == 2) {
        histos.fill(HIST(JetRClassDir[rClass]) + HIST("/hSparseAntiLambdaAntiLambdaJetMixed"), mass1, mass2, cosThetaDiff, centrality, deltaR, jetPt);
      }
    } else {
      if (pairType == 0) {
        histos.fill(HIST(JetRClassDir[rClass]) + HIST("/hSparseLambdaLambdaJet"), mass1, mass2, cosThetaDiff, centrality, deltaR, jetPt);
      } else if (pairType == 1) {
        histos.fill(HIST(JetRClassDir[rClass]) + HIST("/hSparseLambdaAntiLambdaJet"), mass1, mass2, cosThetaDiff, centrality, deltaR, jetPt);
      } else if (pairType == 2) {
        histos.fill(HIST(JetRClassDir[rClass]) + HIST("/hSparseAntiLambdaAntiLambdaJet"), mass1, mass2, cosThetaDiff, centrality, deltaR, jetPt);
      }
    }
  }

  // cos(Delta theta) as in fillHistograms (cosCalculation); unlike-sign pairs are filled as (Lambda, AntiLambda);
  // DeltaR(Lambda, Lambda) = sqrt(Delta eta^2 + Delta phi^2) with Delta phi in [-pi, pi).
  // jetRx100: radius of the jet (R x 100), which selects the set of sparses (getJetRClass).
  template <bool isMixed>
  void fillHistogramsJet(JetLambda const& cand1, JetLambda const& cand2, double centrality, float jetPt, int jetRx100)
  {
    const int rClass = getJetRClass(jetRx100);
    if (rClass < 0) {
      return;
    }
    if (cand1.status == 1 && cand2.status == 0) {
      fillHistogramsJet<isMixed>(cand2, cand1, centrality, jetPt, jetRx100);
      return;
    }
    const auto& particle1 = cand1.lambda;
    const auto& particle2 = cand2.lambda;
    ROOT::Math::Boost boostPairToCM{(particle1 + particle2).BoostToCM()};
    const auto lambda1CM = boostPairToCM(particle1);
    const auto lambda2CM = boostPairToCM(particle2);
    ROOT::Math::Boost boostLambda1ToCM{lambda1CM.BoostToCM()};
    ROOT::Math::Boost boostLambda2ToCM{lambda2CM.BoostToCM()};
    const auto proton1LambdaRF = boostLambda1ToCM(boostPairToCM(cand1.proton));
    const auto proton2LambdaRF = boostLambda2ToCM(boostPairToCM(cand2.proton));

    double cosThetaDiff = -999.0;
    if (cosCalculation == 0) {
      cosThetaDiff = proton1LambdaRF.Vect().Unit().Dot(proton2LambdaRF.Vect().Unit());
    }
    if (cosCalculation == 1) {
      const auto quantizationAxis = lambda1CM.Vect().Unit();
      cosThetaDiff = proton1LambdaRF.Vect().Unit().Dot(quantizationAxis) * proton2LambdaRF.Vect().Unit().Dot(quantizationAxis);
    }
    const double deltaPhi = RecoDecay::constrainAngle(particle1.Phi() - particle2.Phi(), -o2::constants::math::PI);
    const double deltaEta = particle1.Eta() - particle2.Eta();
    const double deltaR = std::sqrt(deltaEta * deltaEta + deltaPhi * deltaPhi);

    const int pairType = cand1.status + cand2.status; // (0, 0) -> 0, (0, 1) -> 1, (1, 1) -> 2
    switch (rClass) {
      case 0:
        fillJetSparse<0, isMixed>(pairType, particle1.M(), particle2.M(), cosThetaDiff, centrality, deltaR, jetPt);
        break;
      case 1:
        fillJetSparse<1, isMixed>(pairType, particle1.M(), particle2.M(), cosThetaDiff, centrality, deltaR, jetPt);
        break;
      case 2:
        fillJetSparse<2, isMixed>(pairType, particle1.M(), particle2.M(), cosThetaDiff, centrality, deltaR, jetPt);
        break;
      default:
        break;
    }
  }

  // Same event (SE): all pairs of selected Lambdas that are constituents of the same selected jet.
  // Mixed event (ME, if jetConfiguration.doMixing): as in processME, the first lambda of each in-jet pair of
  // collision1 is replaced by the first matching Lambda of the same species of collision2
  // (|Delta pT| < ptMix, |Delta eta| < etaMix, |Delta phi| < phiMix); with mixRequireInJet the replacement
  // must be inside a selected jet of collision2 with the same R.
  void processDataJets(EventCandidates const& collisions, AllTrackCandidates const&, ResoV0s const& V0s, V0JetsWithConstituents const& jets)
  {
    std::vector<JetLambda> lambdasInJet;
    std::vector<JetLambda> mixCandidates;

    // same event
    for (const auto& collision : collisions) {
      if (!passEventSelection(collision)) {
        continue;
      }
      const double centrality = collision.centFT0C();
      for (const auto& jet : jets.sliceBy(jetsPerCollision, collision.globalIndex())) {
        if (!selectJet(jet)) {
          continue;
        }
        const float jetR = jet.r() / JetRadiusScale;
        histos.fill(HIST("hJetPtR"), jet.pt(), jetR);
        getSelectedLambdasInJet(jet, collision, lambdasInJet);
        histos.fill(HIST("hNLambdaInJet"), lambdasInJet.size(), jet.pt());
        for (size_t i = 0; i < lambdasInJet.size(); ++i) {
          for (size_t j = i + 1; j < lambdasInJet.size(); ++j) {
            if (shareDaughters(lambdasInJet[i], lambdasInJet[j])) {
              continue;
            }
            fillHistogramsJet<false>(lambdasInJet[i], lambdasInJet[j], centrality, jet.pt(), jet.r());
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
      if (!passEventSelection(collision1) || !passEventSelection(collision2)) {
        continue;
      }
      auto jets1 = jets.sliceBy(jetsPerCollision, collision1.globalIndex());
      if (jets1.size() == 0) {
        continue;
      }
      // replacement candidates from collision2
      mixCandidates.clear();
      if (jetConfiguration.mixRequireInJet) {
        for (const auto& jet2 : jets.sliceBy(jetsPerCollision, collision2.globalIndex())) {
          if (!selectJet(jet2)) {
            continue;
          }
          getSelectedLambdasInJet(jet2, collision2, lambdasInJet);
          mixCandidates.insert(mixCandidates.end(), lambdasInJet.begin(), lambdasInJet.end());
        }
      } else {
        JetLambda candidate;
        for (const auto& v0 : V0s.sliceBy(tracksPerCollisionV0, collision2.globalIndex())) {
          if (buildJetLambda(v0, collision2, -1, candidate)) {
            mixCandidates.push_back(candidate);
          }
        }
      }
      if (mixCandidates.empty()) {
        continue;
      }

      const double centrality = collision1.centFT0C();
      for (const auto& jet : jets1) {
        if (!selectJet(jet)) {
          continue;
        }
        getSelectedLambdasInJet(jet, collision1, lambdasInJet);
        const size_t nLambda = lambdasInJet.size();
        std::vector<char> usedPair(mixCandidates.size() * nLambda, 0); // (replacement, kept lambda) already used, as pairStatus in processME
        for (size_t i = 0; i < nLambda; ++i) {
          for (size_t j = i + 1; j < nLambda; ++j) {
            const auto& t1 = lambdasInJet[i]; // replaced lambda
            const auto& t2 = lambdasInJet[j]; // kept lambda
            if (shareDaughters(t1, t2)) {
              continue;
            }
            for (size_t k = 0; k < mixCandidates.size(); ++k) {
              const auto& t3 = mixCandidates[k];
              if (usedPair[k * nLambda + j] || t3.status != t1.status) {
                continue;
              }
              if (jetConfiguration.mixRequireInJet && t3.jetR != jet.r()) {
                continue;
              }
              if (std::abs(t1.lambda.Pt() - t3.lambda.Pt()) > ptMix || std::abs(t1.lambda.Eta() - t3.lambda.Eta()) > etaMix ||
                  std::abs(RecoDecay::constrainAngle(t1.lambda.Phi() - t3.lambda.Phi(), -o2::constants::math::PI)) > phiMix) {
                continue;
              }
              if (shareDaughters(t3, t2)) {
                continue;
              }
              fillHistogramsJet<true>(t2, t3, centrality, jet.pt(), jet.r());
              usedPair[k * nLambda + j] = 1;
              break;
            }
          }
        }
      }
    }
  }
  PROCESS_SWITCH(LfTaskLambdaSpinCorr, processDataJets, "Process data (AO2D): SE (and ME if jetConfiguration.doMixing) for Lambda pairs inside the same V0 jet", false);
};
WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<LfTaskLambdaSpinCorr>(cfgc)};
}
