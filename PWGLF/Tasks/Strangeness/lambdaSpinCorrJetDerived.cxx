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

/// \file lambdaSpinCorrJetDerived.cxx
/// \brief Lambda-Lambda spin correlation for pairs inside the same V0 jet, from derived tables
///
/// Input: LambdaEvents, LambdaPairs and LambdaJets, produced by lambdaSpinCorrJetUpcProducer.cxx (processDataWithJets).
/// Each stored jet points (array index) to the LambdaPairs rows that are its constituents.
/// The jet pT is background subtracted, pT - rho * area (jetConfiguration.subtractRho).
/// The Lambda selection and the pair observables are those of lambdaspincorrderived.cxx.
///
/// \author Ravindra Singh <ravindra.singh@cern.ch>

#include "PWGLF/DataModel/LFSpincorrelationTables.h"

#include "Common/Core/RecoDecay.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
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
#include <TH2.h>

#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;

struct LambdaSpinCorrJetDerived {

  // Event selection and mixing
  Configurable<float> centMin{"centMin", 0, "Minimum Centrality"};
  Configurable<float> centMax{"centMax", 80, "Maximum Centrality"};
  Configurable<int> nEvtMixing{"nEvtMixing", 10, "Number of events to mix"};
  ConfigurableAxis cfgVtxBins{"cfgVtxBins", {VARIABLE_WIDTH, -10, -8, -6, -4, -2, 0, 2, 4, 6, 8, 10}, "Mixing bins - z-vertex"};
  ConfigurableAxis cfgMultBins{"cfgMultBins", {VARIABLE_WIDTH, 0, 110}, "Mixing bins - centrality"};
  Configurable<int> cfgMixLegMode{"cfgMixLegMode", 0, "0 = replace Lambda 1 only, 1 = replace Lambda 2 only, 2 = do both replacements"};
  Configurable<float> etaMix{"etaMix", 0.1, "Eta (or rapidity, if userapidity) cut on event mixing"};
  Configurable<float> ptMix{"ptMix", 0.1, "Pt cut on event mixing"};
  Configurable<float> phiMix{"phiMix", 0.1, "Phi cut on event mixing"};
  Configurable<float> massMix{"massMix", 0.0028, "Mass cut on event mixing"};
  Configurable<bool> userapidity{"userapidity", true, "Use rapidity for mixing"};

  // Lambda selection
  Configurable<float> ptMin{"ptMin", 0.5, "V0 Pt minimum"};
  Configurable<float> ptMax{"ptMax", 3.0, "V0 Pt maximum"};
  Configurable<float> massMin{"massMin", 1.09, "V0 Mass minimum"};
  Configurable<float> massMax{"massMax", 1.14, "V0 Mass maximum"};
  Configurable<float> rapidity{"rapidity", 0.5, "Rapidity cut on lambda"};
  Configurable<float> v0eta{"v0eta", 0.8, "Eta cut on lambda"};
  Configurable<bool> checkDoubleStatus{"checkDoubleStatus", false, "Reject candidates compatible with both Lambda and AntiLambda"};

  struct : ConfigurableGroup {
    std::string prefix = "v0Configuration";
    Configurable<float> cosPA{"cosPA", 0.995, "Cosine Pointing Angle"};
    Configurable<float> radiusMin{"radiusMin", 3, "Minimum V0 radius"};
    Configurable<float> radiusMax{"radiusMax", 30, "Maximum V0 radius"};
    Configurable<float> dcaProton{"dcaProton", 0.1, "DCA Proton"};
    Configurable<float> dcaPion{"dcaPion", 0.2, "DCA Pion"};
    Configurable<float> dcaDaughters{"dcaDaughters", 1.0, "DCA between daughters"};
    Configurable<float> dcaV0ToPV{"dcaV0ToPV", 1.2, "DCA V0 to PV cut on lambda"};
    Configurable<bool> useK0sRejection{"useK0sRejection", true, "Apply K0s competing mass rejection"};
    Configurable<float> confK0sMassWindow{"confK0sMassWindow", 0.01f, "K0s competing mass rejection window (GeV/c^2)"};
  } v0Configurations;

  // Jet selection
  struct : ConfigurableGroup {
    std::string prefix = "jetConfiguration";
    Configurable<std::vector<float>> jetRadii{"jetRadii", std::vector<float>{}, "Accepted jet radii R (empty: all radii stored by the producer); R is also an axis of the jet sparses"};
    Configurable<bool> subtractRho{"subtractRho", true, "Jet pT = pT - rho * area for the jet pT cut and axis (false: raw jet pT)"};
    Configurable<float> jetPtMin{"jetPtMin", 5.f, "Minimum jet pT (GeV/c), background subtracted if subtractRho"};
    Configurable<float> jetPtMax{"jetPtMax", 1000.f, "Maximum jet pT (GeV/c), background subtracted if subtractRho"};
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

  // Pair observable
  Configurable<int> cosDef{"cosDef", 1, "Definition of cos(Delta theta): 0 = lab -> Lambda RF, otherwise lab -> pair RF -> Lambda RF"};
  Configurable<bool> usePDGM{"usePDGM", true, "Use the PDG Lambda mass in the boosts"};
  ConfigurableAxis configThnAxisInvMass{"configThnAxisInvMass", {50, 1.09, 1.14}, "#it{M} (GeV/#it{c}^{2})"};
  ConfigurableAxis configThnAxisPol{"configThnAxisPol", {20, -1.0, 1.0}, "cos#it{#theta *}"};

  // Single-candidate NUA weights in (phi, eta)
  Configurable<bool> useNUA{"useNUA", false, "Apply single-candidate NUA weight in (phi,eta)"};
  Configurable<std::string> confNUAPathLambda{"confNUAPathLambda", "", "CCDB path for Lambda NUA TH2D(phi,eta)"};
  Configurable<std::string> confNUAPathAntiLambda{"confNUAPathAntiLambda", "", "CCDB path for AntiLambda NUA TH2D(phi,eta)"};
  Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "Address of the CCDB to browse"};
  Configurable<int64_t> ccdbNoLaterThan{"ccdbNoLaterThan", std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count(), "Latest acceptable timestamp of creation for the object"};

  Service<o2::ccdb::BasicCCDBManager> ccdb{};
  TH2D* hNUALambda = nullptr;
  TH2D* hNUAAntiLambda = nullptr;

  HistogramRegistry histos{"histos", {}, OutputObjHandlingPolicy::AnalysisObject};

  Filter centralityFilter = (nabs(aod::lambdaevent::cent) < centMax && nabs(aod::lambdaevent::cent) > centMin);

  using EventCandidates = soa::Filtered<aod::LambdaEvents>;
  using LambdaCandidates = aod::LambdaPairs;
  using BinningType = ColumnBinningPolicy<aod::lambdaevent::Posz, aod::lambdaevent::Cent>;
  BinningType colBinning{{cfgVtxBins, cfgMultBins}, true};
  Preslice<aod::LambdaPairs> lambdasPerEvent = aod::lambdapair::lambdaeventId;
  Preslice<aod::LambdaJets> jetsPerEvent = aod::lambdajet::lambdaEventId;

  static constexpr float JetRadiusScale = 100.f; // the jet radius is stored as R x 100 (PWGJE convention)

  // values of cfgMixLegMode
  static constexpr int MixLambda1 = 0;
  static constexpr int MixLambda2 = 1;
  static constexpr int MixBoth = 2;

  void init(InitContext&)
  {
    histos.add("hRhoCent", "Events with jets;centrality (%);#rho (GeV/#it{c} per unit area)", kTH2F, {{110, -5.0, 105.0}, {300, 0.0, 300.0}});
    histos.add("hJetPtRawSub", "Jets in the R and #eta acceptance;#it{p}_{T,jet}^{raw} (GeV/#it{c});#it{p}_{T,jet}^{raw} - #rho#it{A} (GeV/#it{c});jet #it{R}", kTH3F, {{100, 0.0, 250.0}, {125, -50.0, 200.0}, {jetConfiguration.configThnAxisJetR}});
    histos.add("hJetPtR", "Selected jets;#it{p}_{T,jet} (GeV/#it{c}, background subtracted if subtractRho);jet #it{R}", kTH2F, {{200, 0.0, 200.0}, {jetConfiguration.configThnAxisJetR}});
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

    if (useNUA) {
      ccdb->setURL(ccdbUrl);
      ccdb->setCaching(true);
      ccdb->setLocalObjectValidityChecking();
      ccdb->setCreatedNotAfter(ccdbNoLaterThan);
      hNUALambda = ccdb->getForTimeStamp<TH2D>(confNUAPathLambda.value, ccdbNoLaterThan);
      hNUAAntiLambda = ccdb->getForTimeStamp<TH2D>(confNUAPathAntiLambda.value, ccdbNoLaterThan);
      if (!hNUALambda) {
        LOGF(fatal, "NUA enabled but Lambda NUA histogram not found at path: %s", confNUAPathLambda.value.data());
      }
      if (!hNUAAntiLambda) {
        LOGF(fatal, "NUA enabled but AntiLambda NUA histogram not found at path: %s", confNUAPathAntiLambda.value.data());
      }
    }
  }

  // ---------------------------------------------------------------- helpers

  static float phi0To2Pi(float phi)
  {
    return RecoDecay::constrainAngle(phi, 0.f);
  }

  // phiA - phiB in [-pi, pi)
  static float deltaPhiMinusPiToPi(float phiA, float phiB)
  {
    return RecoDecay::constrainAngle(phi0To2Pi(phiA) - phi0To2Pi(phiB), -o2::constants::math::PI);
  }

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

  // mass of the candidate under the K0s (pi+, pi-) hypothesis
  template <typename T>
  static double getK0sCompetingMass(T const& v0)
  {
    const auto proton = protonVector(v0);
    const auto pion = lambdaVector(v0) - proton;
    const ROOT::Math::PtEtaPhiMVector pion1(proton.Pt(), proton.Eta(), proton.Phi(), o2::constants::physics::MassPionCharged);
    const ROOT::Math::PtEtaPhiMVector pion2(pion.Pt(), pion.Eta(), pion.Phi(), o2::constants::physics::MassPionCharged);
    return (pion1 + pion2).M();
  }

  template <typename A, typename B>
  static bool hasSharedDaughters(A const& a, B const& b)
  {
    return a.protonIndex() == b.protonIndex() || a.pionIndex() == b.pionIndex() ||
           a.protonIndex() == b.pionIndex() || a.pionIndex() == b.protonIndex();
  }

  double getNUAWeight(int v0Status, double phi, double eta)
  {
    if (!useNUA) {
      return 1.0;
    }
    TH2D* hist = (v0Status == 0) ? hNUALambda : hNUAAntiLambda;
    const double weight = hist->GetBinContent(hist->FindBin(RecoDecay::constrainAngle(phi, 0.0), eta)); // axes: (phi, eta)
    return (std::isfinite(weight) && weight > 0.0) ? weight : 1.0;
  }

  // ---------------------------------------------------------------- selections

  // Lambda selection, same as selectionV0 in lambdaspincorrderived.cxx
  template <typename T>
  bool selectionV0(T const& candidate)
  {
    if (std::abs(lambdaVector(candidate).Rapidity()) > rapidity || std::abs(candidate.lambdaEta()) > v0eta) {
      return false;
    }
    if (candidate.lambdaMass() < massMin || candidate.lambdaMass() > massMax) {
      return false;
    }
    if (candidate.lambdaPt() < ptMin || candidate.lambdaPt() > ptMax) {
      return false;
    }
    if (checkDoubleStatus && candidate.doubleStatus()) {
      return false;
    }
    if (candidate.v0Cospa() < v0Configurations.cosPA) {
      return false;
    }
    if (candidate.v0Radius() < v0Configurations.radiusMin || candidate.v0Radius() > v0Configurations.radiusMax) {
      return false;
    }
    if (candidate.dcaBetweenDaughter() > v0Configurations.dcaDaughters || candidate.dcaV0ToPV() > v0Configurations.dcaV0ToPV) {
      return false;
    }
    const bool isLambda = candidate.v0Status() == 0;
    const float dcaMinPositive = isLambda ? v0Configurations.dcaProton : v0Configurations.dcaPion;
    const float dcaMinNegative = isLambda ? v0Configurations.dcaPion : v0Configurations.dcaProton;
    if (std::abs(candidate.dcaPositive()) < dcaMinPositive || std::abs(candidate.dcaNegative()) < dcaMinNegative) {
      return false;
    }
    return !v0Configurations.useK0sRejection || std::abs(getK0sCompetingMass(candidate) - o2::constants::physics::MassK0Short) >= v0Configurations.confK0sMassWindow;
  }

  // Can candidate c2 replace c1 in the mixed event? Same as checkKinematics in lambdaspincorrderived.cxx
  template <typename T1, typename T2>
  bool checkKinematics(T1 const& c1, T2 const& c2)
  {
    if (c1.v0Status() != c2.v0Status()) {
      return false;
    }
    if (std::abs(c1.lambdaPt() - c2.lambdaPt()) > ptMix || std::abs(c1.lambdaMass() - c2.lambdaMass()) > massMix) {
      return false;
    }
    if (std::abs(deltaPhiMinusPiToPi(c1.lambdaPhi(), c2.lambdaPhi())) > phiMix) {
      return false;
    }
    if (userapidity) {
      return std::abs(lambdaVector(c1).Rapidity() - lambdaVector(c2).Rapidity()) <= etaMix;
    }
    return std::abs(c1.lambdaEta() - c2.lambdaEta()) <= etaMix;
  }

  // jet pT used in the analysis: background subtracted (pT - rho * area) if jetConfiguration.subtractRho
  template <typename TJet>
  float getJetPt(TJet const& jet)
  {
    return jetConfiguration.subtractRho ? jet.jetPtSub() : jet.jetPt();
  }

  // jet radius and eta acceptance
  template <typename TJet>
  bool isJetInAcceptance(TJet const& jet)
  {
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
    const float jetEtaMax = jetConfiguration.useFiducialEta ? jetConfiguration.jetEtaMax - jet.jetR() / JetRadiusScale : jetConfiguration.jetEtaMax.value;
    return std::abs(jet.jetEta()) < jetEtaMax;
  }

  template <typename TJet>
  bool selectJet(TJet const& jet)
  {
    if (!isJetInAcceptance(jet)) {
      return false;
    }
    histos.fill(HIST("hJetPtRawSub"), jet.jetPt(), jet.jetPtSub(), jet.jetR() / JetRadiusScale);
    const float jetPt = getJetPt(jet);
    return jetPt >= jetConfiguration.jetPtMin && jetPt <= jetConfiguration.jetPtMax;
  }

  // Lambda/AntiLambda constituents of the jet that pass the Lambda selection and the in-jet cuts
  template <typename TJet>
  void getSelectedLambdasInJet(TJet const& jet, std::vector<LambdaCandidates::iterator>& selected)
  {
    selected.clear();
    for (const auto& v0 : jet.template lambdaPairs_as<LambdaCandidates>()) {
      if (!selectionV0(v0)) {
        continue;
      }
      const float z = v0.lambdaPt() / jet.jetPt(); // raw jet pT: the Lambda momentum is part of it
      const float deltaEta = v0.lambdaEta() - jet.jetEta();
      const float deltaPhi = deltaPhiMinusPiToPi(v0.lambdaPhi(), jet.jetPhi());
      const float deltaRLambdaJet = std::sqrt(deltaEta * deltaEta + deltaPhi * deltaPhi);
      if (z < jetConfiguration.minZLambda) {
        continue;
      }
      if (jetConfiguration.maxDeltaRLambdaJet > 0.f && deltaRLambdaJet > jetConfiguration.maxDeltaRLambdaJet) {
        continue;
      }
      histos.fill(HIST("hLambdaJetDeltaRZ"), deltaRLambdaJet, z, jet.jetR() / JetRadiusScale);
      selected.push_back(v0);
    }
  }

  // ---------------------------------------------------------------- pair observables

  // cos(Delta theta) between the two (anti)protons in their (anti)Lambda rest frames, same definitions as in lambdaspincorrderived.cxx
  double getCosThetaDiff(ROOT::Math::PtEtaPhiMVector const& particle1, ROOT::Math::PtEtaPhiMVector const& particle2,
                         ROOT::Math::PtEtaPhiMVector const& proton1, ROOT::Math::PtEtaPhiMVector const& proton2)
  {
    const ROOT::Math::PtEtaPhiMVector lambda1(particle1.Pt(), particle1.Eta(), particle1.Phi(), usePDGM ? o2::constants::physics::MassLambda : particle1.M());
    const ROOT::Math::PtEtaPhiMVector lambda2(particle2.Pt(), particle2.Eta(), particle2.Phi(), usePDGM ? o2::constants::physics::MassLambda : particle2.M());
    if (cosDef == 0) {
      const ROOT::Math::Boost boostLabToLambda1{lambda1.BoostToCM()};
      const ROOT::Math::Boost boostLabToLambda2{lambda2.BoostToCM()};
      return boostLabToLambda1(proton1).Vect().Unit().Dot(boostLabToLambda2(proton2).Vect().Unit());
    }
    const ROOT::Math::Boost boostLabToPair{(lambda1 + lambda2).BoostToCM()};
    const ROOT::Math::Boost boostPairToLambda1{boostLabToPair(lambda1).BoostToCM()};
    const ROOT::Math::Boost boostPairToLambda2{boostLabToPair(lambda2).BoostToCM()};
    return boostPairToLambda1(boostLabToPair(proton1)).Vect().Unit().Dot(boostPairToLambda2(boostLabToPair(proton2)).Vect().Unit());
  }

  // Unlike-sign pairs are always filled as (Lambda, AntiLambda).
  // DeltaR(Lambda, Lambda) = sqrt(Delta y^2 + Delta phi^2), Delta phi in [-pi, pi).
  template <bool isMixed, typename T1, typename T2>
  void fillJetPairHistograms(T1 const& cand1, T2 const& cand2, float jetPt, float jetR, float weight)
  {
    if (cand1.v0Status() == 1 && cand2.v0Status() == 0) {
      fillJetPairHistograms<isMixed>(cand2, cand1, jetPt, jetR, weight);
      return;
    }
    const auto particle1 = lambdaVector(cand1);
    const auto particle2 = lambdaVector(cand2);
    const double cosThetaDiff = getCosThetaDiff(particle1, particle2, protonVector(cand1), protonVector(cand2));
    const double deltaRap = particle1.Rapidity() - particle2.Rapidity();
    const double deltaPhi = deltaPhiMinusPiToPi(particle1.Phi(), particle2.Phi());
    const double deltaR = std::sqrt(deltaRap * deltaRap + deltaPhi * deltaPhi);
    const double pairWeight = weight * getNUAWeight(cand1.v0Status(), particle1.Phi(), particle1.Eta()) * getNUAWeight(cand2.v0Status(), particle2.Phi(), particle2.Eta());

    const int pairType = cand1.v0Status() + cand2.v0Status(); // 0 = Lambda-Lambda, 1 = Lambda-AntiLambda, 2 = AntiLambda-AntiLambda
    if constexpr (isMixed) {
      if (pairType == 0) {
        histos.fill(HIST("hSparseLambdaLambdaJetMixed"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, jetPt, jetR, pairWeight);
      } else if (pairType == 1) {
        histos.fill(HIST("hSparseLambdaAntiLambdaJetMixed"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, jetPt, jetR, pairWeight);
      } else {
        histos.fill(HIST("hSparseAntiLambdaAntiLambdaJetMixed"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, jetPt, jetR, pairWeight);
      }
    } else {
      if (pairType == 0) {
        histos.fill(HIST("hSparseLambdaLambdaJet"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, jetPt, jetR, pairWeight);
      } else if (pairType == 1) {
        histos.fill(HIST("hSparseLambdaAntiLambdaJet"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, jetPt, jetR, pairWeight);
      } else {
        histos.fill(HIST("hSparseAntiLambdaAntiLambdaJet"), particle1.M(), particle2.M(), cosThetaDiff, deltaR, jetPt, jetR, pairWeight);
      }
    }
  }

  // ---------------------------------------------------------------- process

  // Same event (SE): all pairs of selected Lambdas that are constituents of the same selected jet.
  // Mixed event (ME, if jetConfiguration.doMixing): one Lambda of each in-jet SE pair is replaced by a
  // kinematically matching (checkKinematics) Lambda of the same species from up to nEvtMixing earlier
  // events of the same (vz, centrality) class; with mixRequireInJet the replacement must be inside a
  // selected jet with the same R. Each SE pair carries a total ME weight of 1 (1 / number of replacements).
  // The mixing pools live within one call, i.e. one data frame: in the same workflow as the producer they hold
  // few events, on saved and merged derived data many more.
  void processDataJets(EventCandidates const& collisions, LambdaCandidates const& V0s, aod::LambdaJets const& jets)
  {
    struct MixLambda {
      int64_t rowIndex; // row of LambdaPairs
      int jetR;         // R x 100 of the jet containing the Lambda (-1 if not required to be in a jet)
    };
    std::vector<std::deque<std::vector<MixLambda>>> eventPools(colBinning.getAllBinsCount());

    const bool doMixing = jetConfiguration.doMixing;
    const bool requireInJet = jetConfiguration.mixRequireInJet;
    const bool replaceLambda1 = cfgMixLegMode == MixLambda1 || cfgMixLegMode == MixBoth;
    const bool replaceLambda2 = cfgMixLegMode == MixLambda2 || cfgMixLegMode == MixBoth;

    std::vector<LambdaCandidates::iterator> lambdasInJet;
    std::vector<int64_t> replacements1, replacements2; // rows of LambdaPairs that can replace Lambda 1 and Lambda 2

    for (const auto& collision : collisions) {
      const int bin = doMixing ? colBinning.getBin(std::make_tuple(collision.posz(), collision.cent())) : -1;
      const bool mixThisEvent = bin >= 0;
      std::vector<MixLambda> currentEvent; // candidates of this event offered to later events for mixing

      if (mixThisEvent && !requireInJet) {
        for (const auto& v0 : V0s.sliceBy(lambdasPerEvent, collision.globalIndex())) {
          if (selectionV0(v0)) {
            currentEvent.push_back(MixLambda{.rowIndex = v0.globalIndex(), .jetR = -1});
          }
        }
      }

      const auto jetsThisEvent = jets.sliceBy(jetsPerEvent, collision.globalIndex());
      if (jetsThisEvent.size() > 0) {
        histos.fill(HIST("hRhoCent"), collision.cent(), jetsThisEvent.begin().jetRho());
      }
      for (const auto& jet : jetsThisEvent) {
        if (!selectJet(jet)) {
          continue;
        }
        const float jetR = jet.jetR() / JetRadiusScale;
        const float jetPt = getJetPt(jet);
        histos.fill(HIST("hJetPtR"), jetPt, jetR);
        histos.fill(HIST("hJetEtaPhi"), jet.jetEta(), phi0To2Pi(jet.jetPhi()));
        getSelectedLambdasInJet(jet, lambdasInJet);
        histos.fill(HIST("hNLambdaInJet"), lambdasInJet.size(), jetPt);
        if (mixThisEvent && requireInJet) {
          for (const auto& v0 : lambdasInJet) {
            currentEvent.push_back(MixLambda{.rowIndex = v0.globalIndex(), .jetR = jet.jetR()});
          }
        }

        for (std::size_t i = 0; i < lambdasInJet.size(); ++i) {
          for (std::size_t j = i + 1; j < lambdasInJet.size(); ++j) {
            const auto& lambda1 = lambdasInJet[i];
            const auto& lambda2 = lambdasInJet[j];
            if (hasSharedDaughters(lambda1, lambda2)) {
              continue;
            }
            // same event
            fillJetPairHistograms<false>(lambda1, lambda2, jetPt, jetR, 1.f);

            // mixed event
            if (!mixThisEvent || eventPools[bin].empty()) {
              continue;
            }
            replacements1.clear();
            replacements2.clear();
            for (const auto& mixEvent : eventPools[bin]) {
              for (const auto& cand : mixEvent) {
                if (requireInJet && cand.jetR != jet.jetR()) {
                  continue;
                }
                const auto replacement = V0s.iteratorAt(cand.rowIndex);
                if (replaceLambda1 && checkKinematics(lambda1, replacement) && !hasSharedDaughters(replacement, lambda2)) {
                  replacements1.push_back(cand.rowIndex);
                }
                if (replaceLambda2 && checkKinematics(lambda2, replacement) && !hasSharedDaughters(replacement, lambda1)) {
                  replacements2.push_back(cand.rowIndex);
                }
              }
            }
            const std::size_t nReplacements = replacements1.size() + replacements2.size();
            histos.fill(HIST("hNMEperSEJet"), nReplacements);
            if (nReplacements == 0) {
              continue;
            }
            const float mixWeight = 1.f / static_cast<float>(nReplacements);
            for (const auto& row : replacements1) {
              fillJetPairHistograms<true>(V0s.iteratorAt(row), lambda2, jetPt, jetR, mixWeight);
            }
            for (const auto& row : replacements2) {
              fillJetPairHistograms<true>(lambda1, V0s.iteratorAt(row), jetPt, jetR, mixWeight);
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
  PROCESS_SWITCH(LambdaSpinCorrJetDerived, processDataJets, "Process data: SE (and ME if jetConfiguration.doMixing) for Lambda pairs inside the same V0 jet", true);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<LambdaSpinCorrJetDerived>(cfgc)};
}
