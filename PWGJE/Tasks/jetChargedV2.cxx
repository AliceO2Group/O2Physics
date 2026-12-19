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
//
/// \author Yubiao Wang <yubiao.wang@cern.ch>
/// \file jetChargedV2.cxx
/// \brief This file contains the implementation for the Charged Jet v2 analysis in the ALICE experiment

#include "PWGJE/Core/JetDerivedDataUtilities.h"
#include "PWGJE/Core/JetFindingUtilities.h"
#include "PWGJE/Core/JetUtilities.h"
#include "PWGJE/DataModel/Jet.h"
#include "PWGJE/DataModel/JetReducedData.h"
#include "PWGJE/DataModel/JetSubtraction.h"

#include "Common/Core/EventPlaneHelper.h"
#include "Common/Core/RecoDecay.h"
#include "Common/DataModel/Qvectors.h"

#include <CommonConstants/MathConstants.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <TH1.h>
#include <THn.h>
#include <THnSparse.h>
#include <TMath.h>
#include <TRandom3.h>
#include <TString.h>

#include <sys/types.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <string>
#include <type_traits>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;

struct JetChargedV2 {
  using JetBkgRhoMcCollisions = soa::Join<aod::JetMcCollisions, aod::BkgChargedMcRhos>;
  using ChargedMCDMatchedJets = soa::Join<aod::ChargedMCDetectorLevelJets, aod::ChargedMCDetectorLevelJetConstituents, aod::ChargedMCDetectorLevelJetsMatchedToChargedMCParticleLevelJets>;
  using ChargedMCPMatchedJets = soa::Join<aod::ChargedMCParticleLevelJets, aod::ChargedMCParticleLevelJetConstituents, aod::ChargedMCParticleLevelJetsMatchedToChargedMCDetectorLevelJets>;
  using ChargedMCDMatchedJetsWeighted = soa::Join<aod::ChargedMCDetectorLevelJets, aod::ChargedMCDetectorLevelJetConstituents, aod::ChargedMCDetectorLevelJetsMatchedToChargedMCParticleLevelJets, aod::ChargedMCDetectorLevelJetEventWeights>;
  using ChargedMCPMatchedJetsWeighted = soa::Join<aod::ChargedMCParticleLevelJets, aod::ChargedMCParticleLevelJetConstituents, aod::ChargedMCParticleLevelJetsMatchedToChargedMCDetectorLevelJets, aod::ChargedMCParticleLevelJetEventWeights>;
  using JetParticlesWithOriginal = soa::Join<aod::JetParticles, aod::JMcParticlePIs>;

  HistogramRegistry registry;
  HistogramRegistry histosQA{"histosQA", {}, OutputObjHandlingPolicy::AnalysisObject, false, false};

  Configurable<std::string> eventSelections{"eventSelections", "sel8", "choose event selection"};
  Configurable<float> vertexZCut{"vertexZCut", 10.0f, "Accepted z-vertex range"};
  Configurable<int> centralityMode{"centralityMode", 0, "0 = FT0C (default), 1 = FT0M, 2 = FT0A"};
  Configurable<float> centralityMin{"centralityMin", -999.0, "minimum centrality"};
  Configurable<float> centralityMax{"centralityMax", 999.0, "maximum centrality"};

  Configurable<std::string> trackSelections{"trackSelections", "globalTracks", "set track selections"};
  Configurable<int> trackOccupancyInTimeRangeMax{"trackOccupancyInTimeRangeMax", 999999, "maximum occupancy of tracks in neighbouring collisions in a given time range; only applied to reconstructed collisions (data and mcd jets), not mc collisions (mcp jets)"};
  Configurable<int> trackOccupancyInTimeRangeMin{"trackOccupancyInTimeRangeMin", -999999, "minimum occupancy of tracks in neighbouring collisions in a given time range; only applied to reconstructed collisions (data and mcd jets), not mc collisions (mcp jets)"};
  Configurable<float> trackPtMin{"trackPtMin", 0.15, "minimum pT acceptance for tracks"};
  Configurable<float> trackPtMax{"trackPtMax", 1000., "maximum pT acceptance for tracks"};
  Configurable<float> trackEtaMin{"trackEtaMin", -0.9, "minimum eta acceptance for tracks"};
  Configurable<float> trackEtaMax{"trackEtaMax", 0.9, "maximum eta acceptance for tracks"};

  Configurable<float> selectedJetsRadius{"selectedJetsRadius", 0.2, "resolution parameter for histograms without radius"};
  Configurable<float> jetAreaFractionMin{"jetAreaFractionMin", -99.0, "used to make a cut on the jet areas"};
  Configurable<float> leadingConstituentPtMin{"leadingConstituentPtMin", -99.0, "minimum pT selection on jet constituent"};
  Configurable<float> leadingConstituentPtMax{"leadingConstituentPtMax", 9999.0, "maximum pT selection on jet constituent"};
  Configurable<float> jetPtMax{"jetPtMax", 200.0, "maximum pT acceptance for jets"};
  Configurable<float> jetEtaMin{"jetEtaMin", -0.9, "minimum eta acceptance for jets"};
  Configurable<float> jetEtaMax{"jetEtaMax", 0.9, "maximum eta acceptance for jets"};
  Configurable<int> nBinsEta{"nBinsEta", 200, "number of bins for eta axes"};
  Configurable<float> randomConeLeadJetDeltaR{"randomConeLeadJetDeltaR", -99.0, "min distance between leading jet axis and random cone (RC) axis; if negative, min distance is set to automatic value of R_leadJet+R_RC "};
  Configurable<float> randomConeR{"randomConeR", 0.4, "size of random Cone for estimating background fluctuations"};
  Configurable<int> nBinsFluct{"nBinsFluct", 1000, "number of bins for fluctuations axes"};
  Configurable<double> deltaPtMinMaxFluct{"deltaPtMinMaxFluct", 200, "maximum and minimum delta pt value for fluctuation axes"};
  Configurable<int> nBinsFluctCentrality{"nBinsFluctCentrality", 1100, "number of centrality bins for the fluctuation axes; reduce it (e.g. 110) to cut the memory of the fluctuation histograms"};
  Configurable<int> nBinsDeltaPhi{"nBinsDeltaPhi", 96, "number of Delta phi bins for the fluctuation axes and the sparse; 96 keeps the pi/4 in-/out-of-plane edges exactly on bin boundaries"};
  Configurable<bool> fillFluctH3{"fillFluctH3", false, "fill the 3D centrality-vs-deltaPt-vs-DeltaPhi fluctuation histograms (memory heavy); the direct 2D in-/out-of-plane histograms are always filled"};
  Configurable<bool> fillQvecQA{"fillQvecQA", true, "fill the Q-vector QA histograms (histQvec*V#, 3D Qx-vs-Qy-vs-centrality, memory heavy); the event-plane QA histograms are always filled"};

  //=====================< tracking efficiency >=====================//
  Configurable<float> pTHatExponent{"pTHatExponent", 6.0, "exponent of the event weight for the calculation of pTHat"};

  //=====================< evt pln >=====================//
  struct EpQvecSettings : ConfigurableGroup {
    Configurable<std::string> cfgDetName{"cfgDetName", "FT0C", "The name of detector to be analyzed"};
    Configurable<std::string> cfgDetCheckName{"cfgDetCheckName", "FT0M", "The name of detector to be analyzed"};
    Configurable<std::string> cfgRefAName{"cfgRefAName", "TPCpos", "The name of detector for reference A"};
    Configurable<std::string> cfgRefBName{"cfgRefBName", "TPCneg", "The name of detector for reference B"};
    Configurable<std::vector<int>> cfgnMods{"cfgnMods", {2}, "Modulation of interest"};
    Configurable<int> cfgnTotalSystem{"cfgnTotalSystem", 7, "total qvector number"};
    Configurable<int> detCheck{"detCheck", 4, "total qvector number"};
    ConfigurableAxis cfgAxisQvecF{"cfgAxisQvecF", {300, -1, 1}, ""};
    ConfigurableAxis cfgAxisQvec{"cfgAxisQvec", {100, -3, 3}, ""};
    ConfigurableAxis cfgAxisCent{"cfgAxisCent", {90, 0, 90}, ""};
    ConfigurableAxis cfgAxisEvtfit{"cfgAxisEvtfit", {10000, 0, 10000}, ""};
  } epQvec;
  Configurable<float> rhoFitRangeMargin{"rhoFitRangeMargin", 0.5, "extension of the rho modulation fit function range"};
  Configurable<bool> checkAbsDeltaPhi{"checkAbsDeltaPhi", false, "use 0-pi event-plane region for in/out-plane"};

  ConfigurableAxis cfgAxisVnCent{"cfgAxisVnCent", {VARIABLE_WIDTH, 0, 5, 10, 20, 30, 50, 70, 100}, " % "};
  EventPlaneHelper helperEP;
  Configurable<bool> fillTHnSparse{"fillTHnSparse", false, "switch to fill the THnSparse"};
  // subsample the sparse filling: 1 = every jet/cone, N = only every N-th.  At full statistics the
  // sparse costs O(entries) * 40 B, so use e.g. 100 to keep the output at the MB level.
  Configurable<int> sparseSubsample{"sparseSubsample", 1, "fill every N-th jet/cone into the THnSparse (1 = all)"};
  // binning of the THnSparse histograms: by default every axis is booked with exactly the binning of
  // the corresponding analysis histogram (jetPtAxisRhoAreaSub, centralityAxis, fluctDeltaPhiAxis,
  // fluctDeltaPtAxis), so that the sparse can be analysed with the same bin set as the plots.  The two
  // configurables below are only an override for memory-limited productions; an empty vector means
  // "same as the analysis histograms".
  // (nbins, min, max) triples, in the order pT, centrality, Delta phi
  Configurable<std::vector<float>> sparseAxes{"sparseAxes", {}, "override of the sparse binning as (nbins, min, max) triples: pT, centrality, Delta phi; empty = same binning as the analysis histograms"};
  // (nbins, min, max) triples for delta pT (random cones) and for area / number of tracks (jet QA)
  Configurable<std::vector<float>> sparseExtraAxes{"sparseExtraAxes", {}, "override of the extra sparse axes as (nbins, min, max) triples: delta pT, area, N tracks; empty = analysis binning for delta pT and coarse QA binning for area / N tracks"};
  // In-plane / out-of-plane windows on |dphi - Psi2| folded into [0, 180] degrees:
  //   in-plane     : |dphi-Psi2| < inPlaneMaxDeg  (plus the symmetric back side)
  //   out-of-plane : inPlaneMaxDeg <= |dphi-Psi2| < outPlaneMaxDeg
  // the defaults reproduce the usual 45-degree definition; use 60 / 120 for the 60-degree one
  Configurable<float> inPlaneMaxDeg{"inPlaneMaxDeg", 45., "in-plane: |dphi - Psi2| < this (and the back side), in degrees"};
  Configurable<float> outPlaneMaxDeg{"outPlaneMaxDeg", 135., "out-of-plane: inPlaneMaxDeg <= |dphi - Psi2| < this, in degrees"};
  Configurable<bool> doSumw2Sparse{"doSumw2Sparse", true, "Flag whether to set Sumw2() for the sparse histograms"};
  std::shared_ptr<THnSparse> hJetQA;                     //! per-jet QA quantities (pT, eta, phi, area, nTracks, centrality)
  std::shared_ptr<THnSparse> hRhoMedian;                 //! per-jet information using the event-averaged (median) rho
  std::shared_ptr<THnSparse> hRhoLocal;                  //! per-jet information using the local rho of that jet
  std::shared_ptr<THnSparse> hRhoQA;                     //! both background-density definitions of the same jet (rho QA)
  std::shared_ptr<THnSparse> hFluctQAwoLeadingJet;       //! per-random-cone QA, leading jet removed from the cone (local rho)
  std::shared_ptr<THnSparse> hFluctQAwoLeadingJetMedian; //! the same cones with the event-averaged rho
  int detId = 0;
  int refAId = 0;
  int refBId = 0;
  int detIdCheck = 0;

  //=====================< jetSpectraConfig to this analysis >=====================//
  Configurable<int> acceptSplitCollisions{"acceptSplitCollisions", 0, "0: only look at mcCollisions that are not split; 1: accept split mcCollisions, 2: accept split mcCollisions but only look at the first reco collision associated with it"};
  Configurable<float> pTHatAbsoluteMin{"pTHatAbsoluteMin", -99.0, "minimum value of pTHat"};
  Configurable<bool> applyRCTSelections{"applyRCTSelections", true, "decide to apply RCT selections"};
  Configurable<bool> skipMBGapEvents{"skipMBGapEvents", false, "flag to choose to reject min. bias gap events; jet-level rejection can also be applied at the jet finder level for jets only, here rejection is applied for collision and track process functions for the first time, and on jets in case it was set to false at the jet finder level"};
  Configurable<float> pTHatMaxMCD{"pTHatMaxMCD", 999.0, "maximum fraction of hard scattering for jet acceptance in detector MC"};
  Configurable<float> pTHatMaxMCP{"pTHatMaxMCP", 999.0, "maximum fraction of hard scattering for jet acceptance in particle MC"};
  Configurable<bool> checkLeadConstituentPtForMcpJets{"checkLeadConstituentPtForMcpJets", false, "flag to choose whether particle level jets should have their lead track pt above leadingConstituentPtMin to be accepted; off by default, as leadingConstituentPtMin cut is only applied on MCD jets for the Pb-Pb analysis using pp MC anchored to Pb-Pb for the response matrix"};
  Configurable<bool> cfgChkFitQuality{"cfgChkFitQuality", false, "check fit quality"};
  Configurable<bool> subtractMCPBackground{"subtractMCPBackground", true, "subtract MCP Background with General Purpose anchored MC"};
  Configurable<bool> useMedianRho{"useMedianRho", false, "use median rho for subtract MCP Background"};
  Configurable<bool> useLocalRho{"useLocalRho", false, "use local rho for subtract MCP Background"};
  Configurable<bool> isMCGenOnly{"isMCGenOnly", false, "analysis is run over mcGen only"};
  Configurable<float> kappa{"kappa", 1.0, "angularity kappa"};
  Configurable<float> alpha{"alpha", 1.0, "angularity alpha"};

  enum AcceptSplitCollisionsOptions {
    NonSplitOnly = 0,
    SplitOkCheckAnyAssocColl,      // 1
    SplitOkCheckFirstAssocCollOnly // 2
  };

  template <typename T>
  int getDetId(const T& name)
  {
    if (name.value == "FT0C") {
      return 0;
    }
    if (name.value == "FT0A") {
      return 1;
    }
    if (name.value == "FT0M") {
      return 2;
    }
    if (name.value == "FV0A") {
      return 3;
    }
    if (name.value == "TPCpos" || name.value == "BPos") {
      return 4;
    }
    if (name.value == "TPCneg" || name.value == "BNeg") {
      return 5;
    }
    if (name.value == "TPCall" || name.value == "BTot") {
      return 6;
    }
    return 0;
  }
  //=====================< evt p615ln | end >=====================//
  std::vector<double> jetPtBins;
  std::vector<double> jetPtBinsRhoAreaSub;

  std::vector<int> eventSelectionBits;
  int trackSelection = -1;
  bool doSumw2 = false;
  double evtnum = 0;
  float collQvecAmpDetId = 1e-8;
  TH1F* hPtsumSumptFit = nullptr;
  TH1F* hPtsumSumptFitMCP = nullptr;
  TF1* fFitModulationV2v3 = 0x0;
  TF1* fFitModulationV2v3P = 0x0;
  TH1F* hPtsumSumptFitRM = nullptr;
  TF1* fFitModulationRM = 0x0;
  TRandom3 randomNumber;

  void init(o2::framework::InitContext&)
  {
    doSumw2 = skipMBGapEvents;
    detId = getDetId(epQvec.cfgDetName);
    detIdCheck = getDetId(epQvec.cfgDetCheckName);
    refAId = getDetId(epQvec.cfgRefAName);
    refBId = getDetId(epQvec.cfgRefBName);
    if (detId < 0 || detIdCheck < 0 || refAId < 0 || refBId < 0) {
      LOGF(fatal, "unknown detector name (signal='%s', check='%s', refA='%s', refB='%s')",
           epQvec.cfgDetName.value.c_str(), epQvec.cfgDetCheckName.value.c_str(),
           epQvec.cfgRefAName.value.c_str(), epQvec.cfgRefBName.value.c_str());
    }
    // the signal detector must differ from the reference detectors; only the conflicting
    // piece is changed, so that any detector (including FT0A) can be used for the event plane
    if (detId == refAId || detId == refBId || refAId == refBId) {
      LOGF(warn, "signal detector '%s' overlaps with the reference detectors '%s'/'%s': falling back to FT0C/TPCpos/TPCneg",
           epQvec.cfgDetName.value.c_str(), epQvec.cfgRefAName.value.c_str(), epQvec.cfgRefBName.value.c_str());
      detId = 0;
      refAId = 4;
      refBId = 5;
    }
    if (detId == detIdCheck) {
      LOGF(warn, "cfgDetName and cfgDetCheckName are both '%s': using FT0C for the check detector",
           epQvec.cfgDetName.value.c_str());
      detIdCheck = 0;
    }
    LOGF(info, "event plane from '%s' (id %d), check detector '%s' (id %d), references %d/%d",
         epQvec.cfgDetName.value.c_str(), detId, epQvec.cfgDetCheckName.value.c_str(), detIdCheck, refAId, refBId);

    auto jetPtTemp = 0.0;
    jetPtBins.push_back(jetPtTemp);
    jetPtBinsRhoAreaSub.push_back(jetPtTemp);
    while (jetPtTemp < jetPtMax) {
      double jetPtTempA = 100.0;
      double jetPtTempB = 100.0;
      if (jetPtTemp < jetPtTempA) {
        jetPtTemp += 1.0;
        jetPtBins.push_back(jetPtTemp);
        jetPtBinsRhoAreaSub.push_back(jetPtTemp);
        jetPtBinsRhoAreaSub.push_back(-jetPtTemp);
      } else if (jetPtTemp < jetPtTempB) {
        jetPtTemp += 5.0;
        jetPtBins.push_back(jetPtTemp);
        jetPtBinsRhoAreaSub.push_back(jetPtTemp);
        jetPtBinsRhoAreaSub.push_back(-jetPtTemp);

      } else {
        jetPtTemp += 10.0;
        jetPtBins.push_back(jetPtTemp);
        jetPtBinsRhoAreaSub.push_back(jetPtTemp);
        jetPtBinsRhoAreaSub.push_back(-jetPtTemp);
      }
    }
    std::sort(jetPtBinsRhoAreaSub.begin(), jetPtBinsRhoAreaSub.end());

    //< MCAxis >//
    AxisSpec centralityAxis = {1200, -10., 110., "Centrality"};
    AxisSpec trackPtAxis = {200, -0.5, 199.5, "#it{p}_{T} (GeV/#it{c})"};
    AxisSpec trackEtaAxis = {nBinsEta, -1.0, 1.0, "#eta"};
    AxisSpec phiAxis = {160, -1.0, 7.0, "#varphi"};
    AxisSpec jetPtAxis = {200, 0., 200., "#it{p}_{T} (GeV/#it{c})"};
    AxisSpec jetPtAxisRhoAreaSub = {400, -200., 200., "#it{p}_{T} (GeV/#it{c})"};
    AxisSpec jetEtaAxis = {nBinsEta, -1.0, 1.0, "#eta"};
    // fluctuation axes, same as jetBackgroundAnalysis's h2_centrality_rhorandomcone*
    AxisSpec fluctCentralityAxis = {nBinsFluctCentrality, 0.0, 110.0, "centrality (%)"};
    AxisSpec fluctDeltaPtAxis = {nBinsFluct, -deltaPtMinMaxFluct, deltaPtMinMaxFluct, "#delta #it{p}_{T} (GeV/#it{c})"};
    AxisSpec fluctDeltaPhiAxis = {nBinsDeltaPhi, 0., o2::constants::math::TwoPI, "#Delta#varphi_{jet}"};

    AxisSpec axisPt = {40, 0.0, 4.0};
    AxisSpec axisEta = {32, -0.8, 0.8};
    AxisSpec axixCent = {20, 0, 100};
    AxisSpec axisChID = {220, 0, 220};

    eventSelectionBits = jetderiveddatautilities::initialiseEventSelectionBits(eventSelections);
    trackSelection = jetderiveddatautilities::initialiseTrackSelection(trackSelections);
    randomNumber.SetSeed(0);

    if (doprocessCollisions || doprocessCollisionsWeighted) {
      registry.add("h_collisions", "number of events;event status;entries", {HistType::kTH1F, {{4, 0.0, 4.0}}});
      registry.get<TH1>(HIST("h_collisions"))->GetXaxis()->SetBinLabel(1, "allColl");
      registry.get<TH1>(HIST("h_collisions"))->GetXaxis()->SetBinLabel(2, "qualitySel");
      registry.get<TH1>(HIST("h_collisions"))->GetXaxis()->SetBinLabel(3, "centralitycut");
      registry.get<TH1>(HIST("h_collisions"))->GetXaxis()->SetBinLabel(4, "occupancycut");
      registry.add("h_collisions_weighted", "number of events;event status;entries", {HistType::kTH1F, {{4, 0.0, 4.0}}});
      registry.get<TH1>(HIST("h_collisions_weighted"))->GetXaxis()->SetBinLabel(1, "allColl");
      registry.get<TH1>(HIST("h_collisions_weighted"))->GetXaxis()->SetBinLabel(2, "qualitySel");
      registry.get<TH1>(HIST("h_collisions_weighted"))->GetXaxis()->SetBinLabel(3, "centralitycut");
      registry.get<TH1>(HIST("h_collisions_weighted"))->GetXaxis()->SetBinLabel(4, "occupancycut");
      registry.add("h_coll_phat", "collision #hat{p};#hat{p} (GeV/#it{c});entries", {HistType::kTH1F, {{1000, 0, 1000}}});
      registry.add("h_coll_phat_weighted", "collision #hat{p};#hat{p} (GeV/#it{c});entries", {HistType::kTH1F, {{1000, 0, 1000}}});
      registry.add("h_collisions_Zvertex", "position of collision ;#it{Z} (cm)", {HistType::kTH1F, {{300, -15.0, 15.0}}});
      registry.add("h_fakecollisions", "event status;event status;entries", {HistType::kTH1F, {{4, 0.0, 4.0}}}); // is not filled if running on data
      registry.add("h2_centrality_collisions", "event status vs. centrality;entries;centrality", {HistType::kTH2F, {centralityAxis, {4, 0.0, 4.0}}});
      registry.add("h2_centrality_occupancy", "centrality vs occupancy; centrality; occupancy", {HistType::kTH2F, {centralityAxis, {60, 0, 30000}}});
    }

    if (doprocessMCCollisions || doprocessMCCollisionsWeighted) {
      registry.add("h_mccollisions", "number of mc events; event status; entries", {HistType::kTH1F, {{10, 0.0, 10}}});
      registry.get<TH1>(HIST("h_mccollisions"))->GetXaxis()->SetBinLabel(1, "allMcColl");
      registry.get<TH1>(HIST("h_mccollisions"))->GetXaxis()->SetBinLabel(2, "noRecoColl");
      registry.get<TH1>(HIST("h_mccollisions"))->GetXaxis()->SetBinLabel(3, "splitColl");
      registry.get<TH1>(HIST("h_mccollisions"))->GetXaxis()->SetBinLabel(4, "recoEvtSel");
      registry.get<TH1>(HIST("h_mccollisions"))->GetXaxis()->SetBinLabel(5, "centralitycut");
      registry.get<TH1>(HIST("h_mccollisions"))->GetXaxis()->SetBinLabel(6, "occupancycut");
      registry.add("h_mccollisions_weighted", "event status;event status;entries", {HistType::kTH1F, {{10, 0.0, 10.0}}});
      registry.get<TH1>(HIST("h_mccollisions_weighted"))->GetXaxis()->SetBinLabel(1, "allMcColl");
      registry.get<TH1>(HIST("h_mccollisions_weighted"))->GetXaxis()->SetBinLabel(2, "noRecoColl");
      registry.get<TH1>(HIST("h_mccollisions_weighted"))->GetXaxis()->SetBinLabel(3, "splitColl");
      registry.get<TH1>(HIST("h_mccollisions_weighted"))->GetXaxis()->SetBinLabel(4, "recoEvtSel");
      registry.get<TH1>(HIST("h_mccollisions_weighted"))->GetXaxis()->SetBinLabel(5, "centralitycut");
      registry.get<TH1>(HIST("h_mccollisions_weighted"))->GetXaxis()->SetBinLabel(6, "occupancycut");
      registry.add("h_mccoll_phat", "mc collision #hat{p};#hat{p} (GeV/#it{c});entries", {HistType::kTH1F, {{1000, 0, 1000}}});
      registry.add("h_mccoll_phat_weighted", "mc collision #hat{p};#hat{p} (GeV/#it{c});entries", {HistType::kTH1F, {{1000, 0, 1000}}});
      registry.add("h_mccollisions_zvertex", "position of mc collision ;#it{Z} (cm)", {HistType::kTH1F, {{300, -15.0, 15.0}}});
      registry.add("h2_centrality_mccollisions", "mc event status vs. centrality;entries;centrality", {HistType::kTH2F, {centralityAxis, {4, 0.0, 4.0}}});
    }

    // test plots in JJMC
    if (doprocessSigmaPtMCD) {
      registry.add("h2_centrality_jet_pt", "centrality vs. jet pT;centrality; #it{p}_{T,jet} (GeV/#it{c}); counts", {HistType::kTH2F, {centralityAxis, jetPtAxis}});
      registry.add("h2_centrality_jet_eta", "centrality vs. jet eta;centrality; #eta; counts", {HistType::kTH2F, {centralityAxis, jetEtaAxis}});
      registry.add("h2_centrality_jet_phi", "centrality vs. jet phi;centrality; #varphi; counts", {HistType::kTH2F, {centralityAxis, phiAxis}});
      registry.add("h2_jet_pt_jet_area", "jet #it{p}_{T,jet} vs. Area_{jet}; #it{p}_{T,jet} (GeV/#it{c}); Area_{jet}", {HistType::kTH2F, {jetPtAxis, {150, 0., 1.5}}});
      registry.add("h2_jet_pt_jet_ntracks", "jet #it{p}_{T,jet} vs. N_{jet tracks}; #it{p}_{T,jet} (GeV/#it{c}); N_{jet, tracks}", {HistType::kTH2F, {jetPtAxis, {200, -0.5, 199.5}}});
      registry.add("h2_jet_pt_track_pt", "jet #it{p}_{T,jet} vs. #it{p}_{T,track}; #it{p}_{T,jet} (GeV/#it{c});  #it{p}_{T,track} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxis, trackPtAxis}});
      registry.add("h3_jet_pt_jet_eta_jet_phi", "jet pt vs. eta vs. phi", {HistType::kTH3F, {jetPtAxis, jetEtaAxis, phiAxis}});
    }
    // test end plots in JJMC

    if (doprocessInOutJetV2 || doprocessInOutJetV2MCD || doprocessSigmaPtData || doprocessSigmaPtMCD || doprocessSigmaPtAreaSubMCD) {
      // test
      registry.add("h_mcd_pt_before_matching_mcdprocess", "jet pT;#it{p}_{T,jet} (GeV/#it{c});entries", {HistType::kTH1F, {jetPtAxisRhoAreaSub}});

      //=====================< evt pln plot >=====================//
      AxisSpec axisCent{epQvec.cfgAxisCent, "centrality"};
      AxisSpec axisQvec{epQvec.cfgAxisQvec, "Q"};
      AxisSpec axisQvecF{epQvec.cfgAxisQvecF, "Q"};
      AxisSpec axisEvtPl{360, -constants::math::PI, constants::math::PI};
      for (uint i = 0; i < epQvec.cfgnMods->size(); i++) {
        if (fillQvecQA) { // 3D Qx-vs-Qy-vs-centrality, memory heavy
          histosQA.add(Form("histQvecUncorV%d", epQvec.cfgnMods->at(i)), "", {HistType::kTH3F, {axisQvecF, axisQvecF, axisCent}});
          histosQA.add(Form("histQvecRectrV%d", epQvec.cfgnMods->at(i)), "", {HistType::kTH3F, {axisQvecF, axisQvecF, axisCent}});
          histosQA.add(Form("histQvecTwistV%d", epQvec.cfgnMods->at(i)), "", {HistType::kTH3F, {axisQvecF, axisQvecF, axisCent}});
          histosQA.add(Form("histQvecFinalV%d", epQvec.cfgnMods->at(i)), "", {HistType::kTH3F, {axisQvec, axisQvec, axisCent}});
        }

        histosQA.add(Form("histEvtPlUncorV%d", epQvec.cfgnMods->at(i)), "", {HistType::kTH2F, {axisEvtPl, axisCent}});
        histosQA.add(Form("histEvtPlRectrV%d", epQvec.cfgnMods->at(i)), "", {HistType::kTH2F, {axisEvtPl, axisCent}});
        histosQA.add(Form("histEvtPlTwistV%d", epQvec.cfgnMods->at(i)), "", {HistType::kTH2F, {axisEvtPl, axisCent}});
        histosQA.add(Form("histEvtPlFinalV%d", epQvec.cfgnMods->at(i)), "", {HistType::kTH2F, {axisEvtPl, axisCent}});

        histosQA.add(Form("h_ep2_FT0CV%d", epQvec.cfgnMods->at(i)), "", {HistType::kTH2F, {axisEvtPl, axisCent}});
        histosQA.add(Form("h_ep2_FT0MV%d", epQvec.cfgnMods->at(i)), "", {HistType::kTH2F, {axisEvtPl, axisCent}});

        histosQA.add(Form("histEvtPlRes_SigRefAV%d", epQvec.cfgnMods->at(i)), "", {HistType::kTH2F, {axisEvtPl, axisCent}});
        histosQA.add(Form("histEvtPlRes_SigRefBV%d", epQvec.cfgnMods->at(i)), "", {HistType::kTH2F, {axisEvtPl, axisCent}});
        histosQA.add(Form("histEvtPlRes_RefARefBV%d", epQvec.cfgnMods->at(i)), "", {HistType::kTH2F, {axisEvtPl, axisCent}});
      }
      histosQA.add("histCent", "Centrality TrkProcess", HistType::kTH1F, {axisCent});

      histosQA.add("h2_ep2_FT0C_FT0M", "event_plane_FT0C_FT0M; FT0C; FT0M; cent", {HistType::kTH3F, {{100, -o2::constants::math::PIHalf, o2::constants::math::PIHalf}, {100, -o2::constants::math::PIHalf, o2::constants::math::PIHalf}, {100, 0.0, 100.0}}});
      histosQA.add("h2_ep2_FT0C_FT0M_bumpRegion", "event_plane_FT0C_FT0M_bumpRegion; FT0C; FT0M; cent", {HistType::kTH3F, {{100, -o2::constants::math::PIHalf, o2::constants::math::PIHalf}, {100, -o2::constants::math::PIHalf, o2::constants::math::PIHalf}, {100, 0.0, 100.0}}});

      //< fit quality >//
      registry.add("h_PvalueCDF_CombinFit", "cDF #chi^{2}; entries", {HistType::kTH1F, {{50, 0, 1}}});
      registry.add("h2_PvalueCDFCent_CombinFit", "p-value cDF vs centrality; centrality; p-value", {HistType::kTH2F, {{100, 0, 100}, {40, 0, 1}}});
      registry.add("h2_Chi2Cent_CombinFit", "Chi2 vs centrality; centrality; #tilde{#chi^{2}}", {HistType::kTH2F, {{100, 0, 100}, {100, 0, 5}}});
      registry.add("h2_PChi2_CombinFit", "p-value vs #tilde{#chi^{2}}; p-value; #tilde{#chi^{2}}", {HistType::kTH2F, {{100, 0, 1}, {100, 0, 5}}});

      registry.add("h2_PChi2_CombinFitA", "p-value vs #tilde{#chi^{2}}; p-value; #tilde{#chi^{2}}", {HistType::kTH2F, {{100, 0, 1}, {100, 0, 5}}});
      registry.add("h2_PChi2_CombinFitB", "p-value vs #tilde{#chi^{2}}; p-value; #tilde{#chi^{2}}", {HistType::kTH2F, {{100, 0, 1}, {100, 0, 5}}});

      registry.add("h_evtnum_NTrk", "eventNumber vs Number of Track ; #eventNumber", {HistType::kTH1F, {{1000, 0.0, 1000}}});

      registry.add("h_v2obs_centrality", "fitparameter v2obs vs centrality ; #centrality", {HistType::kTProfile, {cfgAxisVnCent}});
      registry.add("h_v3obs_centrality", "fitparameter v3obs vs centrality ; #centrality", {HistType::kTProfile, {cfgAxisVnCent}});
      registry.add("h_fitparaRho_evtnum", "fitparameter #rho_{0} vs evtnum ; #eventnumber", {HistType::kTH1F, {{1000, 0.0, 1000}}});
      registry.add("h_fitparaPsi2_evtnum", "fitparameter #Psi_{2} vs evtnum ; #eventnumber", {HistType::kTH1F, {{1000, 0.0, 1000}}});
      registry.add("h_fitparaPsi3_evtnum", "fitparameter #Psi_{3} vs evtnum ; #eventnumber", {HistType::kTH1F, {{1000, 0.0, 1000}}});
      registry.add("h_evtnum_centrlity", "eventNumber vs centrality ; #eventNumber", {HistType::kTH1F, {{1000, 0.0, 1000}}});

      registry.add("h2_phi_rholocal", "#varphi vs #rho(#varphi); #varphi - #Psi_{EP,2};  #rho(#varphi) ", {HistType::kTH2F, {{40, 0., o2::constants::math::TwoPI}, {210, -10.0, 200.0}}});
      registry.add("h2_centrality_pT", "centrality vs p_{T}; p_{T}; centrality ", {HistType::kTH2F, {{210, -10.0, 200.0}, {100, 0., 100}}});

      registry.add("h2_rho_cent_median_in", "#rho vs centrality, in-plane, <#rho>; #centrality (%); <#rho> (GeV/#it{c})", {HistType::kTH2F, {{110, -10., 100.}, {210, -10., 200.}}});
      registry.add("h2_rho_cent_median_out", "#rho vs centrality, out-of-plane, <#rho>; #centrality (%); <#rho> (GeV/#it{c})", {HistType::kTH2F, {{110, -10., 100.}, {210, -10., 200.}}});
      registry.add("h2_rho_cent_local_in", "#rho vs centrality, in-plane, #rho(#varphi); #centrality (%); #rho(#varphi) (GeV/#it{c})", {HistType::kTH2F, {{110, -10., 100.}, {210, -10., 200.}}});
      registry.add("h2_rho_cent_local_out", "#rho vs centrality, out-of-plane, #rho(#varphi); #centrality (%); #rho(#varphi) (GeV/#it{c})", {HistType::kTH2F, {{110, -10., 100.}, {210, -10., 200.}}});
      registry.add("h2_rholocal_cent", "#centrality vs #rho(#varphi); #centrality;  #rho(#varphi) ", {HistType::kTH2F, {{110, -10., 100}, {210, -10.0, 200.0}}});
      registry.add("h2_averagerho_cent", "#centrality vs #rho; #centrality;  #rho ", {HistType::kTH2F, {{110, -10., 100}, {210, -10.0, 200.0}}});

      registry.add("h2_rholocal_pt", "#varphi vs #it{p}_{T}; #it{p}_{T};  #rho(#varphi) ", {HistType::kTH2F, {{110, -10., 100}, {210, -10.0, 200.0}}});
      registry.add("h2_rholocal_raw_pt", "#varphi vs #it{p}_{T}; #it{p}_{T} - #rhoArea;  #rho(#varphi) ", {HistType::kTH2F, {{110, -10., 100}, {210, -10.0, 200.0}}});
      registry.add("h2_rholocal_pt_inplane", "#varphi vs #it{p}_{T}; #it{p}_{T};  #rho(#varphi) ", {HistType::kTH2F, {{110, -10., 100}, {210, -10.0, 200.0}}});
      registry.add("h2_rholocal_pt_outplane", "#varphi vs #it{p}_{T}; #it{p}_{T};  #rho(#varphi) ", {HistType::kTH2F, {{110, -10., 100}, {210, -10.0, 200.0}}});

      registry.add("h2_averagerho_pt", "#varphi vs #it{p}_{T}; #it{p}_{T};  <#rho> ", {HistType::kTH2F, {{110, -10., 100}, {210, -10.0, 200.0}}});
      // event-level versions of the rho vs pT profile: the background density is an event property,
      // so the activity axis should be the leading jet pT (one entry per event) rather than the pT of
      // every single jet, which mixes the jet itself into the background and weights events by their
      // jet multiplicity
      registry.add("h2_averagerho_leadJetPt", "#it{#rho} vs leading jet #it{p}_{T}; #it{p}_{T,lead jet}^{raw} (GeV/#it{c});  <#it{#rho}> ", {HistType::kTH2F, {{200, 0., 200.}, {210, -10.0, 200.0}}});
      registry.add("h2_rholocalAtLeadJet_leadJetPt", "#it{#rho}(#varphi_{lead jet}) vs leading jet #it{p}_{T}; #it{p}_{T,lead jet}^{raw} (GeV/#it{c});  #it{#rho}(#varphi_{lead jet}) ", {HistType::kTH2F, {{200, 0., 200.}, {210, -10.0, 200.0}}});
      registry.add("h3_centrality_leadJetPt_rho", "centrality vs leading jet #it{p}_{T} vs #it{#rho}; centrality (%); #it{p}_{T,lead jet}^{raw} (GeV/#it{c}); #it{#rho} ", {HistType::kTH3F, {{110, 0., 110.}, {200, 0., 200.}, {110, 0., 110.}}});
      registry.add("h2_averagerho_raw_pt", "#varphi vs #it{p}_{T}; #it{p}_{T} - <#rho>Area;  <#rho> ", {HistType::kTH2F, {{110, -10., 100}, {210, -10.0, 200.0}}});
      registry.add("h2_averagerho_pt_inplane", "#varphi vs #it{p}_{T}; #it{p}_{T};  <#rho> ", {HistType::kTH2F, {{110, -10., 100}, {210, -10.0, 200.0}}});
      registry.add("h2_averagerho_pt_outplane", "#varphi vs #it{p}_{T}; #it{p}_{T};  <#rho> ", {HistType::kTH2F, {{110, -10., 100}, {210, -10.0, 200.0}}});

      registry.add("h_good_bad_ugly", "local rho large than 0, less than 0 and total", {HistType::kTH1F, {{5, 0.0, 5.0}}});
      registry.get<TH1>(HIST("h_good_bad_ugly"))->GetXaxis()->SetBinLabel(1, "#rho_{local} > 0");
      registry.get<TH1>(HIST("h_good_bad_ugly"))->GetXaxis()->SetBinLabel(2, "#rho_{local} <= 0");
      registry.get<TH1>(HIST("h_good_bad_ugly"))->GetXaxis()->SetBinLabel(3, "#rho_{local} total");
      registry.add("h_jet_pt_badRhoLocal", "local rho info, Jet Pt", {HistType::kTH1F, {jetPtAxis}});
      registry.add("h_jet_phi_badRhoLocal", "local rho info, Jet #phi ", {HistType::kTH1F, {phiAxis}});
      registry.add("h_jet_eta_badRhoLocal", "local rho info, Jet #eta ", {HistType::kTH1F, {jetEtaAxis}});
      //< \sigma p_T at local rho test plot | end >

      registry.add("h_jet_pt_inclusive_v2", "jet pT rhoareasubtracted;#it{p}_{T,jet} (GeV/#it{c}); entries", {HistType::kTH1F, {jetPtAxisRhoAreaSub}});

      registry.add("leadJetPt", "leadJet Pt ", {HistType::kTH1F, {{200, 0., 200.0}}});
      registry.add("leadJetPhi", "leadJet constituent #phi ", {HistType::kTH1F, {{80, -1.0, 7.}}});
      registry.add("leadJetEta", "leadJet constituent #eta ", {HistType::kTH1F, {{100, -1.0, 1.0}}});

      //< RC test plots >//
      if (fillFluctH3) {
        registry.add("h3_centrality_deltapT_RandomCornPhi_localrhovsphi", "centrality; #it{p}_{T,random cone} - #it{area, random cone} * #it{rho}; #Delta#varphi_{jet}", {HistType::kTH3F, {fluctCentralityAxis, fluctDeltaPtAxis, fluctDeltaPhiAxis}});
      }
      registry.add("h2_centrality_deltapT_RandomCornPhi_localrhovsphi_in", "centrality; #it{p}_{T,random cone} - #it{area, random cone} * #it{rho}; #Delta#varphi_{jet}", {HistType::kTH2F, {fluctCentralityAxis, fluctDeltaPtAxis}});
      registry.add("h2_centrality_deltapT_RandomCornPhi_localrhovsphi_out", "centrality; #it{p}_{T,random cone} - #it{area, random cone} * #it{rho}; #Delta#varphi_{jet}", {HistType::kTH2F, {fluctCentralityAxis, fluctDeltaPtAxis}});
      if (fillFluctH3) {
        registry.add("h3_centrality_deltapT_RandomCornPhi_rhorandomconewithoutleadingjet", "centrality; #it{p}_{T,random cone} - #it{area, random cone} * #it{rho}; #Delta#varphi_{jet}", {HistType::kTH3F, {fluctCentralityAxis, fluctDeltaPtAxis, fluctDeltaPhiAxis}});
      }
      registry.add("h2_centrality_deltapT_RandomCornPhi_rhorandomconewithoutleadingjet", "centrality; #it{p}_{T,random cone} - #it{area, random cone} * #it{rho}; #Delta#varphi_{jet}", {HistType::kTH2F, {fluctCentralityAxis, fluctDeltaPtAxis}});
      registry.add("h2_centrality_deltapT_RandomCornPhi_rhorandomconewithoutleadingjet_in", "centrality; #it{p}_{T,random cone} - #it{area, random cone} * #it{rho}; #Delta#varphi_{jet}", {HistType::kTH2F, {fluctCentralityAxis, fluctDeltaPtAxis}});
      registry.add("h2_centrality_deltapT_RandomCornPhi_rhorandomconewithoutleadingjet_out", "centrality; #it{p}_{T,random cone} - #it{area, random cone} * #it{rho}; #Delta#varphi_{jet}", {HistType::kTH2F, {fluctCentralityAxis, fluctDeltaPtAxis}});
      if (fillFluctH3) {
        registry.add("h3_centrality_deltapT_RandomCornPhi_localrhovsphiwithoutleadingjet", "centrality; #it{p}_{T,random cone} - #it{area, random cone} * #it{rho}(#varphi); #Delta#varphi_{jet}", {HistType::kTH3F, {fluctCentralityAxis, fluctDeltaPtAxis, fluctDeltaPhiAxis}});
      }
      registry.add("h2_centrality_deltapT_RandomCornPhi_localrhovsphiwithoutleadingjet", "centrality; #it{p}_{T,random cone} - #it{area, random cone} * #it{rho}(#varphi); #Delta#varphi_{jet}", {HistType::kTH2F, {fluctCentralityAxis, fluctDeltaPtAxis}});
      registry.add("h2_centrality_deltapT_RandomCornPhi_localrhovsphiwithoutleadingjet_in", "centrality; #it{p}_{T,random cone} - #it{area, random cone} * #it{rho}(#varphi); #Delta#varphi_{jet}", {HistType::kTH2F, {fluctCentralityAxis, fluctDeltaPtAxis}});
      registry.add("h2_centrality_deltapT_RandomCornPhi_localrhovsphiwithoutleadingjet_out", "centrality; #it{p}_{T,random cone} - #it{area, random cone} * #it{rho}(#varphi); #Delta#varphi_{jet}", {HistType::kTH2F, {fluctCentralityAxis, fluctDeltaPtAxis}});
      if (checkAbsDeltaPhi) {
        registry.add("h2_phi_rholocal_absDelta", "#varphi vs #rho(#varphi)absDelta, absDelta; #varphi - #Psi_{EP,2};  #rho(#varphi) ", {HistType::kTH2F, {{40, 0., o2::constants::math::PI}, {210, -10.0, 200.0}}});
        registry.add("h2_phi_averagerho_absDelta", "#varphi vs #rho(0)absDelta, absDelta; #varphi - #Psi_{EP,2};  #rho(#varphi) ", {HistType::kTH2F, {{40, 0., o2::constants::math::PI}, {210, -10.0, 200.0}}});

        registry.add("h2_phi_rholocal_absDelta_low", "#varphi vs #rho(#varphi)absDeltaLow, absDelta; #varphi - #Psi_{EP,2};  #rho(#varphi) ", {HistType::kTH2F, {{40, 0., o2::constants::math::PI}, {210, -10.0, 200.0}}});
        registry.add("h2_phi_rholocal_absDelta_medium", "#varphi vs #rho(#varphi)absDeltaMediun, absDelta; #varphi - #Psi_{EP,2};  #rho(#varphi) ", {HistType::kTH2F, {{40, 0., o2::constants::math::PI}, {210, -10.0, 200.0}}});
        registry.add("h2_phi_rholocal_absDelta_high", "#varphi vs #rho(#varphi)absDeltahigh, absDelta; #varphi - #Psi_{EP,2};  #rho(#varphi) ", {HistType::kTH2F, {{40, 0., o2::constants::math::PI}, {210, -10.0, 200.0}}});

        registry.add("h_jet_pt_in_plane_v2_abs", "jet pT;#it{p}^{in-plane}_{T,jet} (GeV/#it{c});entries", {HistType::kTH1F, {jetPtAxisRhoAreaSub}});
        registry.add("h_jet_pt_in_plane_v2_rho_abs", "jet pT;#it{p}^{in-plane}_{T,jet} (GeV/#it{c});entries", {HistType::kTH1F, {jetPtAxisRhoAreaSub}});
        registry.add("h_jet_pt_out_of_plane_v2_abs", "jet pT;#it{p}^{out-of-plane}_{T,jet} (GeV/#it{c});entries", {HistType::kTH1F, {jetPtAxisRhoAreaSub}});
        registry.add("h_jet_pt_out_of_plane_v2_rho_abs", "jet pT;#it{p}^{out-of-plane}_{T,jet} (GeV/#it{c});entries", {HistType::kTH1F, {jetPtAxisRhoAreaSub}});

        registry.add("h2_centrality_deltapT_RandomCornPhi_localrhovsphi_in_abs", "centrality; #it{p}_{T,random cone} - #it{area, random cone} * #it{rho}; #Delta#varphi_{jet}", {HistType::kTH2F, {fluctCentralityAxis, fluctDeltaPtAxis}});
        registry.add("h2_centrality_deltapT_RandomCornPhi_localrhovsphi_out_abs", "centrality; #it{p}_{T,random cone} - #it{area, random cone} * #it{rho}; #Delta#varphi_{jet}", {HistType::kTH2F, {fluctCentralityAxis, fluctDeltaPtAxis}});
        registry.add("h2_centrality_deltapT_RandomCornPhi_localrhovsphiwithoutleadingjet_in_abs", "centrality; #it{p}_{T,random cone} - #it{area, random cone} * #it{rho}; #Delta#varphi_{jet}", {HistType::kTH2F, {fluctCentralityAxis, fluctDeltaPtAxis}});
        registry.add("h2_centrality_deltapT_RandomCornPhi_localrhovsphiwithoutleadingjet_out_abs", "centrality; #it{p}_{T,random cone} - #it{area, random cone} * #it{rho}; #Delta#varphi_{jet}", {HistType::kTH2F, {fluctCentralityAxis, fluctDeltaPtAxis}});
        registry.add("h2_centrality_deltapT_RandomCornPhi_rhorandomconewithoutleadingjet_in_abs", "centrality; #it{p}_{T,random cone} - #it{area, random cone} * #it{rho}; #Delta#varphi_{jet}", {HistType::kTH2F, {fluctCentralityAxis, fluctDeltaPtAxis}});
        registry.add("h2_centrality_deltapT_RandomCornPhi_rhorandomconewithoutleadingjet_out_abs", "centrality; #it{p}_{T,random cone} - #it{area, random cone} * #it{rho}; #Delta#varphi_{jet}", {HistType::kTH2F, {fluctCentralityAxis, fluctDeltaPtAxis}});
      }
      //< bkg sub plot | end >//
      //< median rho >//
      registry.add("h_jet_pt_in_plane_v2", "jet pT;#it{p}^{in-plane}_{T,jet} (GeV/#it{c});entries", {HistType::kTH1F, {jetPtAxisRhoAreaSub}});
      registry.add("h_jet_pt_out_of_plane_v2", "jet pT;#it{p}^{out-of-plane}_{T,jet} (GeV/#it{c});entries", {HistType::kTH1F, {jetPtAxisRhoAreaSub}});

      registry.add("h2_phi_rholocal_Delta_low_inplane", "#varphi vs #rho(#varphi)absDeltaLow inplane, absDelta; #varphi - #Psi_{EP,2};  #rho(#varphi) ", {HistType::kTH2F, {{40, 0., o2::constants::math::TwoPI}, {210, -10.0, 200.0}}});
      registry.add("h2_phi_rholocal_Delta_medium_inplane", "#varphi vs #rho(#varphi)absDeltaMediun inplane, absDelta; #varphi - #Psi_{EP,2};  #rho(#varphi) ", {HistType::kTH2F, {{40, 0., o2::constants::math::TwoPI}, {210, -10.0, 200.0}}});
      registry.add("h2_phi_rholocal_Delta_high_inplane", "#varphi vs #rho(#varphi)absDeltahigh inplane, absDelta; #varphi - #Psi_{EP,2};  #rho(#varphi) ", {HistType::kTH2F, {{40, 0., o2::constants::math::TwoPI}, {210, -10.0, 200.0}}});

      registry.add("h2_phi_rholocal_Delta_low_outplane", "#varphi vs #rho(#varphi)absDeltaLow outplane, absDelta; #varphi - #Psi_{EP,2};  #rho(#varphi) ", {HistType::kTH2F, {{40, 0., o2::constants::math::TwoPI}, {210, -10.0, 200.0}}});
      registry.add("h2_phi_rholocal_Delta_medium_outplane", "#varphi vs #rho(#varphi)absDeltaMediun outplane, absDelta; #varphi - #Psi_{EP,2};  #rho(#varphi) ", {HistType::kTH2F, {{40, 0., o2::constants::math::TwoPI}, {210, -10.0, 200.0}}});
      registry.add("h2_phi_rholocal_Delta_high_outplane", "#varphi vs #rho(#varphi)absDeltahigh outplane, absDelta; #varphi - #Psi_{EP,2};  #rho(#varphi) ", {HistType::kTH2F, {{40, 0., o2::constants::math::TwoPI}, {210, -10.0, 200.0}}});

      registry.add("h_jet_pt_in_plane_v3", "jet pT;#it{p}^{in-plane}_{T,jet} (GeV/#it{c});entries", {HistType::kTH1F, {jetPtAxisRhoAreaSub}});
      registry.add("h_jet_pt_out_of_plane_v3", "jet pT;#it{p}^{out-of-plane}_{T,jet} (GeV/#it{c});entries", {HistType::kTH1F, {jetPtAxisRhoAreaSub}});

      registry.add("h2_centrality_jet_pt_in_plane_v2", "centrality vs #it{p}^{in-plane}_{T,jet}; centrality; #it{p}_{T,jet} (GeV/#it{c})", {HistType::kTH2F, {{120, -10.0, 110.0}, jetPtAxisRhoAreaSub}});
      registry.add("h2_centrality_jet_pt_out_of_plane_v2", "centrality vs #it{p}^{out-of-plane}_{T,jet}; centrality; #it{p}_{T,jet} (GeV/#it{c})", {HistType::kTH2F, {{120, -10.0, 110.0}, jetPtAxisRhoAreaSub}});
      //< rho(phi) >//
      registry.add("h_jet_pt_inclusive_v2_rho", "jet pT;#it{p}_{T,jet} (GeV/#it{c});entries", {HistType::kTH1F, {jetPtAxisRhoAreaSub}});
      registry.add("h_jet_pt_in_plane_v2_rho", "jet pT;#it{p}^{in-plane}_{T,jet} (GeV/#it{c});entries", {HistType::kTH1F, {jetPtAxisRhoAreaSub}});
      registry.add("h_jet_pt_out_of_plane_v2_rho", "jet pT;#it{p}^{out-of-plane}_{T,jet} (GeV/#it{c});entries", {HistType::kTH1F, {jetPtAxisRhoAreaSub}});
      registry.add("h_jet_pt_in_plane_v3_rho", "jet pT;#it{p}^{in-plane}_{T,jet} (GeV/#it{c});entries", {HistType::kTH1F, {jetPtAxisRhoAreaSub}});
      registry.add("h_jet_pt_out_of_plane_v3_rho", "jet pT;#it{p}^{out-of-plane}_{T,jet} (GeV/#it{c});entries", {HistType::kTH1F, {jetPtAxisRhoAreaSub}});

      registry.add("h2_centrality_jet_pt_in_plane_v2_rho", "centrality vs #it{p}^{in-plane}_{T,jet}; centrality; #it{p}_{T,jet} (GeV/#it{c})", {HistType::kTH2F, {{120, -10.0, 110.0}, jetPtAxisRhoAreaSub}});
      registry.add("h2_centrality_jet_pt_out_of_plane_v2_rho", "centrality vs #it{p}^{out-of-plane}_{T,jet}; centrality; #it{p}_{T,jet} (GeV/#it{c})", {HistType::kTH2F, {{120, -10.0, 110.0}, jetPtAxisRhoAreaSub}});

      registry.add("h2_centrality_jet_pt_rhoareasubtracted", "centrality vs. jet pT;centrality; #it{p}_{T,jet} (GeV/#it{c}); counts", {HistType::kTH2F, {centralityAxis, jetPtAxisRhoAreaSub}});
      registry.add("h2_centrality_jet_eta_rhoareasubtracted", "centrality vs. jet eta;centrality; #eta; counts", {HistType::kTH2F, {centralityAxis, jetEtaAxis}});
      registry.add("h2_centrality_jet_phi_rhoareasubtracted", "centrality vs. jet phi;centrality; #varphi; counts", {HistType::kTH2F, {centralityAxis, phiAxis}});
      registry.add("h2_jet_pt_track_pt_rhoareasubtracted", "jet #it{p}_{T,jet} vs. #it{p}_{T,track}; #it{p}_{T,jet} (GeV/#it{c});  #it{p}_{T,track} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxisRhoAreaSub, trackPtAxis}});

      registry.add("h_jet_pt_rhoareasubtracted", "jet pT;#it{p}_{T,jet} (GeV/#it{c}); counts", {HistType::kTH1F, {jetPtAxisRhoAreaSub}}, doSumw2);
      registry.add("h_jet_eta_rhoareasubtracted", "jet eta;#eta; counts", {HistType::kTH1F, {jetEtaAxis}}, doSumw2);
      registry.add("h_jet_phi_rhoareasubtracted", "jet phi;#phi; counts", {HistType::kTH1F, {phiAxis}}, doSumw2);
      registry.add("h2_jet_pt_jet_area_rhoareasubtracted", "jet #it{p}_{T,jet} vs. Area_{jet}; #it{p}_{T,jet} (GeV/#it{c}); Area_{jet}", {HistType::kTH2F, {jetPtAxis, {150, 0., 1.5}}}, doSumw2);
      registry.add("h2_jet_pt_jet_ntracks_rhoareasubtracted", "jet #it{p}_{T,jet} vs. N_{jet tracks}; #it{p}_{T,jet} (GeV/#it{c}); N_{jet, tracks}", {HistType::kTH2F, {jetPtAxis, {200, -0.5, 199.5}}}, doSumw2);
      registry.add("h2_jet_pt_jet_corr_pt_rhoareasubtracted", "jet #it{p}_{T,jet} vs. #it{p}_{T,corr}; #it{p}_{T,jet} (GeV/#it{c});  #it{p}_{T,corr} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxis, jetPtAxisRhoAreaSub}}, doSumw2);
      registry.add("h2_jet_pt_jet_angularity_rhoareasubtracted", "jet #it{p}_{T,jet} vs. angularity;#it{p}_{T,jet} (GeV/#it{c});angularity", {HistType::kTH2F, {jetPtAxisRhoAreaSub, {30, 0., 1.}}}, doSumw2);
      registry.add("h3_jet_pt_jet_eta_jet_phi_rhoareasubtracted", "jet_pt_eta_phi_rhoareasubtracted", {HistType::kTH3F, {jetPtAxisRhoAreaSub, jetEtaAxis, phiAxis}}, doSumw2);
    }

    if (doprocessSigmaPtMCP || doprocessSigmaPtAreaSubMCP) {
      registry.add("h_mccollisions_zvertex_mcp", "position of mc collision in mcp process ;#it{Z} (cm)", {HistType::kTH1F, {{300, -15.0, 15.0}}});
      registry.add("h_jet_pt_part", "partvjet pT;#it{p}_{T,jet}^{part} (GeV/#it{c}); counts", {HistType::kTH1F, {jetPtAxis}});
      registry.add("h_jet_eta_part", "part jet #eta;#eta^{part}; counts", {HistType::kTH1F, {jetEtaAxis}});
      registry.add("h_jet_phi_part", "part jet #varphi;#phi^{part}; counts", {HistType::kTH1F, {phiAxis}});
      registry.add("h2_jet_pt_part_jet_area_part", "part jet #it{p}_{T,jet} vs. Area_{jet}; #it{p}_{T,jet}^{part} (GeV/#it{c}); Area_{jet}^{part}", {HistType::kTH2F, {jetPtAxis, {150, 0., 1.5}}});
      registry.add("h2_jet_pt_part_jet_ntracks_part", "part jet #it{p}_{T,jet} vs. N_{jet tracks}; #it{p}_{T,jet}^{part} (GeV/#it{c}); N_{jet, tracks}^{part}", {HistType::kTH2F, {jetPtAxis, {200, -0.5, 199.5}}});
      registry.add("h3_jet_pt_jet_eta_jet_phi_part", "part jet pt vs. eta vs. phi", {HistType::kTH3F, {jetPtAxis, jetEtaAxis, phiAxis}});

      registry.add("h_jet_pt_part_rhoareasubtracted", "part jet corr pT;#it{p}_{T,jet}^{part} (GeV/#it{c}); counts", {HistType::kTH1F, {jetPtAxisRhoAreaSub}});
      registry.add("h_jet_eta_part_rhoareasubtracted", "part jet #eta;#eta^{part}; counts", {HistType::kTH1F, {jetEtaAxis}});
      registry.add("h_jet_phi_part_rhoareasubtracted", "part jet #varphi;#varphi^{part}; counts", {HistType::kTH1F, {phiAxis}});

      registry.add("leadJetPtMCP", "MCP leadJet Pt ", {HistType::kTH1F, {{200, 0., 200.0}}});
      registry.add("leadJetPhiMCP", "MCP leadJet constituent #phi ", {HistType::kTH1F, {{80, -1.0, 7.}}});
      registry.add("leadJetEtaMCP", "MCP leadJet constituent #eta ", {HistType::kTH1F, {{100, -1.0, 1.0}}});

      registry.add("h_mcp_v2obs_centrality", "fitparameter v2obs vs centrality ; #centrality", {HistType::kTProfile, {cfgAxisVnCent}});
      registry.add("h_mcp_v3obs_centrality", "fitparameter v3obs vs centrality ; #centrality", {HistType::kTProfile, {cfgAxisVnCent}});
      registry.add("h_mcp_fitparaRho_evtnum", "fitparameter #rho_{0} vs evtnum ; #eventnumber", {HistType::kTH1F, {{1000, 0.0, 1000}}});
      registry.add("h_mcp_fitparaPsi2_evtnum", "fitparameter #Psi_{2} vs evtnum ; #eventnumber", {HistType::kTH1F, {{1000, 0.0, 1000}}});
      registry.add("h_mcp_fitparaPsi3_evtnum", "fitparameter #Psi_{3} vs evtnum ; #eventnumber", {HistType::kTH1F, {{1000, 0.0, 1000}}});

      registry.add("h2_mcp_phi_rholocal", "#varphi vs #rho(#varphi); #varphi - #Psi_{EP,2};  #rho(#varphi) ", {HistType::kTH2F, {{40, 0., o2::constants::math::TwoPI}, {210, -10.0, 200.0}}});
      registry.add("h2_mcp_centrality_rholocal", "#varphi vs #rho(#varphi); #varphi - #Psi_{EP,2};  #rho(#varphi) ", {HistType::kTH2F, {{120, -10.0, 110.0}, {210, -10.0, 200.0}}});
      registry.add("h_mcp_jet_pt_rhoareasubtracted", "jet pT rholocal;#it{p}_{T,jet} (GeV/#it{c});entries", {HistType::kTH1F, {jetPtAxisRhoAreaSub}});
      registry.add("h_mcp_jet_pt_rholocal", "jet pT rholocal;#it{p}_{T,jet} (GeV/#it{c});entries", {HistType::kTH1F, {jetPtAxisRhoAreaSub}});

      //< MCP fit quality (independent from the data/MCD QA histograms) >//
      registry.add("h_mcp_PvalueCDF_CombinFit", "cDF #chi^{2}; entries", {HistType::kTH1F, {{50, 0, 1}}});
      registry.add("h2_mcp_PvalueCDFCent_CombinFit", "p-value cDF vs centrality; centrality; p-value", {HistType::kTH2F, {{100, 0, 100}, {40, 0, 1}}});
      registry.add("h2_mcp_Chi2Cent_CombinFit", "Chi2 vs centrality; centrality; #tilde{#chi^{2}}", {HistType::kTH2F, {{100, 0, 100}, {100, 0, 5}}});
      registry.add("h2_mcp_PChi2_CombinFit", "p-value vs #tilde{#chi^{2}}; p-value; #tilde{#chi^{2}}", {HistType::kTH2F, {{100, 0, 1}, {100, 0, 5}}});
      registry.add("h2_mcp_PChi2_CombinFitA", "p-value vs #tilde{#chi^{2}}; p-value; #tilde{#chi^{2}}", {HistType::kTH2F, {{100, 0, 1}, {100, 0, 5}}});
      registry.add("h2_mcp_PChi2_CombinFitB", "p-value vs #tilde{#chi^{2}}; p-value; #tilde{#chi^{2}}", {HistType::kTH2F, {{100, 0, 1}, {100, 0, 5}}});
      //< MCP fit test >//
      registry.add("h_mcp_evtnum_centrlity", "eventNumber vs centrality ; #eventNumber", {HistType::kTH1F, {{1000, 0.0, 1000}}});
      registry.add("h_ep2_evtnum", "fitparameter #rho_{0} vs evtnum ; #eventnumber", {HistType::kTH1F, {{1000, 0.0, 1000}}});
      registry.add("h_ep3_evtnum", "fitparameter #Psi_{2} vs evtnum ; #eventnumber", {HistType::kTH1F, {{1000, 0.0, 1000}}});

      registry.add("h_mcp_jet_pt_in_plane_v2_rho", "jet pT;#it{p}^{in-plane}_{T,jet} (GeV/#it{c});entries", {HistType::kTH1F, {jetPtAxisRhoAreaSub}});
      registry.add("h_mcp_jet_pt_out_of_plane_v2_rho", "jet pT;#it{p}^{out-of-plane}_{T,jet} (GeV/#it{c});entries", {HistType::kTH1F, {jetPtAxisRhoAreaSub}});
      registry.add("h_mcp_jet_pt_in_plane_v3_rho", "jet pT;#it{p}^{in-plane}_{T,jet} (GeV/#it{c});entries", {HistType::kTH1F, {jetPtAxisRhoAreaSub}});
      registry.add("h_mcp_jet_pt_out_of_plane_v3_rho", "jet pT;#it{p}^{out-of-plane}_{T,jet} (GeV/#it{c});entries", {HistType::kTH1F, {jetPtAxisRhoAreaSub}});

      registry.add("h2_mcp_centrality_jet_pt_in_plane_v2_rho", "centrality vs #it{p}^{in-plane}_{T,jet}; centrality; #it{p}_{T,jet} (GeV/#it{c})", {HistType::kTH2F, {{120, -10.0, 110.0}, jetPtAxisRhoAreaSub}});
      registry.add("h2_mcp_centrality_jet_pt_out_of_plane_v2_rho", "centrality vs #it{p}^{out-of-plane}_{T,jet}; centrality; #it{p}_{T,jet} (GeV/#it{c})", {HistType::kTH2F, {{120, -10.0, 110.0}, jetPtAxisRhoAreaSub}});
      registry.add("h2_mcp_centrality_jet_pt_in_plane_v3_rho", "centrality vs #it{p}^{in-plane}_{T,jet}; centrality; #it{p}_{T,jet} (GeV/#it{c})", {HistType::kTH2F, {{120, -10.0, 110.0}, jetPtAxisRhoAreaSub}});
      registry.add("h2_mcp_centrality_jet_pt_out_of_plane_v3_rho", "centrality vs #it{p}^{out-of-plane}_{T,jet}; centrality; #it{p}_{T,jet} (GeV/#it{c})", {HistType::kTH2F, {{120, -10.0, 110.0}, jetPtAxisRhoAreaSub}});

      registry.add("h3_mcp_centrality_deltapT_RandomCornPhi_localrhovsphi", "centrality; #it{p}_{T,random cone} - #it{area, random cone} * #it{rho}; #Delta#varphi_{jet}", {HistType::kTH3F, {{100, 0.0, 100.0}, {400, -200.0, 200.0}, {100, 0., o2::constants::math::TwoPI}}});

      registry.add("h_mcColl_counts", " number of mc events; event status; entries", {HistType::kTH1F, {{10, 0, 10}}});
      registry.get<TH1>(HIST("h_mcColl_counts"))->GetXaxis()->SetBinLabel(1, "allMcColl");
      registry.get<TH1>(HIST("h_mcColl_counts"))->GetXaxis()->SetBinLabel(2, "vertexZ");
      registry.get<TH1>(HIST("h_mcColl_counts"))->GetXaxis()->SetBinLabel(3, "noRecoColl");
      registry.get<TH1>(HIST("h_mcColl_counts"))->GetXaxis()->SetBinLabel(4, "splitColl");
      registry.get<TH1>(HIST("h_mcColl_counts"))->GetXaxis()->SetBinLabel(5, "recoEvtSel");
      registry.get<TH1>(HIST("h_mcColl_counts"))->GetXaxis()->SetBinLabel(6, "centralitycut");
      registry.get<TH1>(HIST("h_mcColl_counts"))->GetXaxis()->SetBinLabel(7, "occupancycut");
      registry.add("h_mcColl_rho", "mc collision rho;#rho (GeV/#it{c}); counts", {HistType::kTH1F, {{500, 0.0, 500.0}}});
      registry.add("h_mc_zvertex", "position of collision ;#it{Z} (cm)", {HistType::kTH1F, {{300, -15.0, 15.0}}});
    }
    if (doprocessJetsMatched || doprocessJetsMatchedWeighted) {
      registry.add("h2_jet_pt_mcd_jet_pt_mcp_matchedgeo_mcdetaconstraint", "pT mcd vs. pT mcp;#it{p}_{T,jet}^{mcd} (GeV/#it{c});#it{p}_{T,jet}^{mcp} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxis, jetPtAxis}});
      registry.add("h2_jet_pt_mcd_jet_pt_mcp_matchedgeo_mcpetaconstraint", "pT mcd vs. pT mcp;#it{p}_{T,jet}^{mcd} (GeV/#it{c});#it{p}_{T,jet}^{mcp} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxis, jetPtAxis}});
      registry.add("h2_jet_pt_mcp_jet_pt_diff_matchedgeo", "jet mcp pT vs. delta pT / jet mcp pt;#it{p}_{T,jet}^{mcp} (GeV/#it{c}); (#it{p}_{T,jet}^{mcp} (GeV/#it{c}) - #it{p}_{T,jet}^{mcd} (GeV/#it{c})) / #it{p}_{T,jet}^{mcp} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxis, {1000, -5.0, 2.0}}});
      registry.add("h2_jet_pt_mcd_jet_pt_diff_matchedgeo", "jet mcd pT vs. delta pT / jet mcd pt;#it{p}_{T,jet}^{mcd} (GeV/#it{c}); (#it{p}_{T,jet}^{mcd} (GeV/#it{c}) - #it{p}_{T,jet}^{mcp} (GeV/#it{c})) / #it{p}_{T,jet}^{mcd} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxis, {1000, -5.0, 2.0}}});
      registry.add("h2_jet_pt_mcp_jet_pt_ratio_matchedgeo", "jet mcp pT vs. jet mcd pT / jet mcp pt;#it{p}_{T,jet}^{mcp} (GeV/#it{c}); #it{p}_{T,jet}^{mcd} (GeV/#it{c}) / #it{p}_{T,jet}^{mcp} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxis, {1000, -5.0, 5.0}}});
    }
    if (doprocessJetsMatchedSubtracted) {
      registry.add("h_mc_collisions_matched", "mc collisions status;event status;entries", {HistType::kTH1F, {{5, 0.0, 5.0}}});
      registry.add("h_mcd_events_matched", "mcd event status;event status;entries", {HistType::kTH1F, {{6, 0.0, 6.0}}});
      registry.add("h_mc_rho_matched", "mc collision rho;#rho (GeV/#it{c}); counts", {HistType::kTH1F, {{500, -100.0, 500.0}}});
      registry.add("h_accept_Track_Match", "all and accept track;Track;entries", {HistType::kTH1F, {{10, 0.0, 10.0}}});
      registry.add("h_mcd_pt_before_matching", "jet pT;#it{p}_{T,jet} (GeV/#it{c});entries", {HistType::kTH1F, {jetPtAxisRhoAreaSub}});
      registry.add("h_mcd_pt_after_matching", "jet pT;#it{p}_{T,jet} (GeV/#it{c});entries", {HistType::kTH1F, {jetPtAxisRhoAreaSub}});

      if (useMedianRho) {
        registry.add("h2_jet_pt_mcd_jet_pt_mcp_matchedgeo_mcdetaconstraint", "pT mcd vs. pT mcp;#it{p}_{T,jet}^{mcd} (GeV/#it{c});#it{p}_{T,jet}^{mcp} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxisRhoAreaSub, jetPtAxisRhoAreaSub}});
        registry.add("h2_jet_pt_mcd_jet_pt_mcp_matchedgeo_mcpetaconstraint", "pT mcd vs. pT mcp;#it{p}_{T,jet}^{mcd} (GeV/#it{c});#it{p}_{T,jet}^{mcp} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxisRhoAreaSub, jetPtAxisRhoAreaSub}});
        registry.add("h2_jet_pt_mcp_jet_pt_diff_matchedgeo", "jet mcp pT vs. delta pT / jet mcp pt;#it{p}_{T,jet}^{mcp} (GeV/#it{c}); (#it{p}_{T,jet}^{mcp} (GeV/#it{c}) - #it{p}_{T,jet}^{mcd} (GeV/#it{c})) / #it{p}_{T,jet}^{mcp} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxis, {1000, -5.0, 2.0}}});
        registry.add("h2_jet_pt_mcd_jet_pt_diff_matchedgeo", "jet mcd pT vs. delta pT / jet mcd pt;#it{p}_{T,jet}^{mcd} (GeV/#it{c}); (#it{p}_{T,jet}^{mcd} (GeV/#it{c}) - #it{p}_{T,jet}^{mcp} (GeV/#it{c})) / #it{p}_{T,jet}^{mcd} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxis, {1000, -5.0, 2.0}}});
        registry.add("h2_jet_pt_mcp_jet_pt_ratio_matchedgeo", "jet mcp pT vs. jet mcd pT / jet mcp pt;#it{p}_{T,jet}^{mcp} (GeV/#it{c}); #it{p}_{T,jet}^{mcd} (GeV/#it{c}) / #it{p}_{T,jet}^{mcp} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxis, {1000, -5.0, 5.0}}});

        registry.add("h2_jet_pt_mcd_jet_pt_mcp_matchedgeo_in_mcdetaconstraint", "corr pT mcd vs. corr cpT mcp in-plane;#it{p}_{T,jet}^{mcd} (GeV/#it{c});#it{p}_{T,jet}^{mcp} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxisRhoAreaSub, jetPtAxisRhoAreaSub}});
        registry.add("h2_jet_pt_mcd_jet_pt_mcp_matchedgeo_in_mcpetaconstraint", "corr pT mcd vs. corr cpT mcp in-plane;#it{p}_{T,jet}^{mcd} (GeV/#it{c});#it{p}_{T,jet}^{mcp} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxisRhoAreaSub, jetPtAxisRhoAreaSub}});
        registry.add("h2_jet_pt_mcp_jet_pt_diff_matchedgeo_in", "jet mcp corr pT vs. corr delta pT / jet mcp corr pt in-plane;#it{p}_{T,jet}^{mcp} (GeV/#it{c}); (#it{p}_{T,jet}^{mcp} (GeV/#it{c}) - #it{p}_{T,jet}^{mcd} (GeV/#it{c})) / #it{p}_{T,jet}^{mcp} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxisRhoAreaSub, {1000, -5.0, 5.0}}});
        registry.add("h2_jet_pt_mcd_jet_pt_diff_matchedgeo_in", "jet mcd corr pT vs. corr delta pT / jet mcd corr pt in-plane;#it{p}_{T,jet}^{mcd} (GeV/#it{c}); (#it{p}_{T,jet}^{mcd} (GeV/#it{c}) - #it{p}_{T,jet}^{mcp} (GeV/#it{c})) / #it{p}_{T,jet}^{mcd} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxisRhoAreaSub, {1000, -5.0, 5.0}}});
        registry.add("h2_jet_pt_mcp_jet_pt_ratio_matchedgeo_in", "jet mcp corr pT vs. jet mcd corr pT / jet mcp corr pt in-plane;#it{p}_{T,jet}^{mcp} (GeV/#it{c}); #it{p}_{T,jet}^{mcd} (GeV/#it{c}) / #it{p}_{T,jet}^{mcp} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxisRhoAreaSub, {1000, -5.0, 5.0}}});

        registry.add("h2_jet_pt_mcd_jet_pt_mcp_matchedgeo_out_mcdetaconstraint", "corr pT mcd vs. corr cpT mcp out-of-plane;#it{p}_{T,jet}^{mcd} (GeV/#it{c});#it{p}_{T,jet}^{mcp} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxisRhoAreaSub, jetPtAxisRhoAreaSub}});
        registry.add("h2_jet_pt_mcd_jet_pt_mcp_matchedgeo_out_mcpetaconstraint", "corr pT mcd vs. corr cpT mcp out-of-plane;#it{p}_{T,jet}^{mcd} (GeV/#it{c});#it{p}_{T,jet}^{mcp} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxisRhoAreaSub, jetPtAxisRhoAreaSub}});
        registry.add("h2_jet_pt_mcp_jet_pt_diff_matchedgeo_out", "jet mcp corr pT vs. corr delta pT / jet mcp corr pt out-of-plane;#it{p}_{T,jet}^{mcp} (GeV/#it{c}); (#it{p}_{T,jet}^{mcp} (GeV/#it{c}) - #it{p}_{T,jet}^{mcd} (GeV/#it{c})) / #it{p}_{T,jet}^{mcp} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxisRhoAreaSub, {1000, -5.0, 5.0}}});
        registry.add("h2_jet_pt_mcd_jet_pt_diff_matchedgeo_out", "jet mcd corr pT vs. corr delta pT / jet mcd corr pt out-of-plane;#it{p}_{T,jet}^{mcd} (GeV/#it{c}); (#it{p}_{T,jet}^{mcd} (GeV/#it{c}) - #it{p}_{T,jet}^{mcp} (GeV/#it{c})) / #it{p}_{T,jet}^{mcd} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxisRhoAreaSub, {1000, -5.0, 5.0}}});
        registry.add("h2_jet_pt_mcp_jet_pt_ratio_matchedgeo_out", "jet mcp corr pT vs. jet mcd corr pT / jet mcp corr pt out-of-plane;#it{p}_{T,jet}^{mcp} (GeV/#it{c}); #it{p}_{T,jet}^{mcd} (GeV/#it{c}) / #it{p}_{T,jet}^{mcp} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxisRhoAreaSub, {1000, -5.0, 5.0}}});
      }
      if (useLocalRho) {
        registry.add("h2_jet_pt_mcd_jet_pt_mcp_matchedgeo_incl_rhoareasubtracted_mcdetaconstraint", "corr pT mcd vs. corr cpT mcp in-plane;#it{p}_{T,jet}^{mcd} (GeV/#it{c});#it{p}_{T,jet}^{mcp} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxisRhoAreaSub, jetPtAxisRhoAreaSub}});
        registry.add("h2_jet_pt_mcd_jet_pt_mcp_matchedgeo_incl_rhoareasubtracted_mcpetaconstraint", "corr pT mcd vs. corr cpT mcp in-plane;#it{p}_{T,jet}^{mcd} (GeV/#it{c});#it{p}_{T,jet}^{mcp} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxisRhoAreaSub, jetPtAxisRhoAreaSub}});
        registry.add("h2_jet_pt_mcp_jet_pt_diff_matchedgeo_incl_rhoareasubtracted", "jet mcp corr pT vs. corr delta pT / jet mcp corr pt in-plane;#it{p}_{T,jet}^{mcp} (GeV/#it{c}); (#it{p}_{T,jet}^{mcp} (GeV/#it{c}) - #it{p}_{T,jet}^{mcd} (GeV/#it{c})) / #it{p}_{T,jet}^{mcp} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxisRhoAreaSub, {1000, -5.0, 5.0}}});
        registry.add("h2_jet_pt_mcd_jet_pt_diff_matchedgeo_incl_rhoareasubtracted", "jet mcd corr pT vs. corr delta pT / jet mcd corr pt in-plane;#it{p}_{T,jet}^{mcd} (GeV/#it{c}); (#it{p}_{T,jet}^{mcd} (GeV/#it{c}) - #it{p}_{T,jet}^{mcp} (GeV/#it{c})) / #it{p}_{T,jet}^{mcd} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxisRhoAreaSub, {1000, -5.0, 5.0}}});
        registry.add("h2_jet_pt_mcp_jet_pt_ratio_matchedgeo_incl_rhoareasubtracted", "jet mcp corr pT vs. jet mcd corr pT / jet mcp corr pt in-plane;#it{p}_{T,jet}^{mcp} (GeV/#it{c}); #it{p}_{T,jet}^{mcd} (GeV/#it{c}) / #it{p}_{T,jet}^{mcp} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxisRhoAreaSub, {1000, -5.0, 5.0}}});

        registry.add("h2_jet_pt_mcd_jet_pt_mcp_matchedgeo_in_rhoareasubtracted_mcdetaconstraint", "corr pT mcd vs. corr cpT mcp in-plane;#it{p}_{T,jet}^{mcd} (GeV/#it{c});#it{p}_{T,jet}^{mcp} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxisRhoAreaSub, jetPtAxisRhoAreaSub}});
        registry.add("h2_jet_pt_mcd_jet_pt_mcp_matchedgeo_in_rhoareasubtracted_mcpetaconstraint", "corr pT mcd vs. corr cpT mcp in-plane;#it{p}_{T,jet}^{mcd} (GeV/#it{c});#it{p}_{T,jet}^{mcp} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxisRhoAreaSub, jetPtAxisRhoAreaSub}});
        registry.add("h2_jet_pt_mcp_jet_pt_diff_matchedgeo_in_rhoareasubtracted", "jet mcp corr pT vs. corr delta pT / jet mcp corr pt in-plane;#it{p}_{T,jet}^{mcp} (GeV/#it{c}); (#it{p}_{T,jet}^{mcp} (GeV/#it{c}) - #it{p}_{T,jet}^{mcd} (GeV/#it{c})) / #it{p}_{T,jet}^{mcp} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxisRhoAreaSub, {1000, -5.0, 5.0}}});
        registry.add("h2_jet_pt_mcd_jet_pt_diff_matchedgeo_in_rhoareasubtracted", "jet mcd corr pT vs. corr delta pT / jet mcd corr pt in-plane;#it{p}_{T,jet}^{mcd} (GeV/#it{c}); (#it{p}_{T,jet}^{mcd} (GeV/#it{c}) - #it{p}_{T,jet}^{mcp} (GeV/#it{c})) / #it{p}_{T,jet}^{mcd} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxisRhoAreaSub, {1000, -5.0, 5.0}}});
        registry.add("h2_jet_pt_mcp_jet_pt_ratio_matchedgeo_in_rhoareasubtracted", "jet mcp corr pT vs. jet mcd corr pT / jet mcp corr pt in-plane;#it{p}_{T,jet}^{mcp} (GeV/#it{c}); #it{p}_{T,jet}^{mcd} (GeV/#it{c}) / #it{p}_{T,jet}^{mcp} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxisRhoAreaSub, {1000, -5.0, 5.0}}});

        registry.add("h2_jet_pt_mcd_jet_pt_mcp_matchedgeo_out_rhoareasubtracted_mcdetaconstraint", "corr pT mcd vs. corr cpT mcp out-of-plane;#it{p}_{T,jet}^{mcd} (GeV/#it{c});#it{p}_{T,jet}^{mcp} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxisRhoAreaSub, jetPtAxisRhoAreaSub}});
        registry.add("h2_jet_pt_mcd_jet_pt_mcp_matchedgeo_out_rhoareasubtracted_mcpetaconstraint", "corr pT mcd vs. corr cpT mcp out-of-plane;#it{p}_{T,jet}^{mcd} (GeV/#it{c});#it{p}_{T,jet}^{mcp} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxisRhoAreaSub, jetPtAxisRhoAreaSub}});
        registry.add("h2_jet_pt_mcp_jet_pt_diff_matchedgeo_out_rhoareasubtracted", "jet mcp corr pT vs. corr delta pT / jet mcp corr pt out-of-plane;#it{p}_{T,jet}^{mcp} (GeV/#it{c}); (#it{p}_{T,jet}^{mcp} (GeV/#it{c}) - #it{p}_{T,jet}^{mcd} (GeV/#it{c})) / #it{p}_{T,jet}^{mcp} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxisRhoAreaSub, {1000, -5.0, 5.0}}});
        registry.add("h2_jet_pt_mcd_jet_pt_diff_matchedgeo_out_rhoareasubtracted", "jet mcd corr pT vs. corr delta pT / jet mcd corr pt out-of-plane;#it{p}_{T,jet}^{mcd} (GeV/#it{c}); (#it{p}_{T,jet}^{mcd} (GeV/#it{c}) - #it{p}_{T,jet}^{mcp} (GeV/#it{c})) / #it{p}_{T,jet}^{mcd} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxisRhoAreaSub, {1000, -5.0, 5.0}}});
        registry.add("h2_jet_pt_mcp_jet_pt_ratio_matchedgeo_out_rhoareasubtracted", "jet mcp corr pT vs. jet mcd corr pT / jet mcp corr pt out-of-plane;#it{p}_{T,jet}^{mcp} (GeV/#it{c}); #it{p}_{T,jet}^{mcd} (GeV/#it{c}) / #it{p}_{T,jet}^{mcp} (GeV/#it{c})", {HistType::kTH2F, {jetPtAxisRhoAreaSub, {1000, -5.0, 5.0}}});
      }
    }

    registry.add("h_accept_Track", "all and accept track;Track;entries", {HistType::kTH1F, {{10, 0.0, 10.0}}});
    registry.get<TH1>(HIST("h_accept_Track"))->GetXaxis()->SetBinLabel(1, "acceptTrk");
    registry.get<TH1>(HIST("h_accept_Track"))->GetXaxis()->SetBinLabel(2, "acceptTrkInFit");
    registry.get<TH1>(HIST("h_accept_Track"))->GetXaxis()->SetBinLabel(3, "beforeSumptFit");
    registry.get<TH1>(HIST("h_accept_Track"))->GetXaxis()->SetBinLabel(4, "afterSumptFit");
    registry.get<TH1>(HIST("h_accept_Track"))->GetXaxis()->SetBinLabel(5, "getNtrk");
    registry.get<TH1>(HIST("h_accept_Track"))->GetXaxis()->SetBinLabel(6, "getNtrkMCP");

    registry.add("h_track_pt", "track #it{p}_{T} ; #it{p}_{T,track} (GeV/#it{c})", {HistType::kTH1F, {trackPtAxis}});
    registry.add("h2_track_eta_track_phi", "track eta vs. track phi; #eta; #phi; counts", {HistType::kTH2F, {trackEtaAxis, phiAxis}});

    // optional sparse storage of the analysis ingredients (booked always, filled only on request,
    // so that the output merging always sees the same object names).
    // The sparse only carries what has to be projected offline, and every axis repeats the binning of
    // the corresponding analysis histogram:
    //   per-jet  : centrality, background-subtracted pT, Delta phi (full 2 pi, folded offline)
    //   rho QA   : centrality, pT, rho(median), rho(local), Delta phi, leading-constituent pT, area
    //   per-cone : centrality, delta pT, |Delta phi|  (one sparse per background-density definition)
    // so that any in-/out-of-plane window can be projected with the same bin set as the plots, and
    // the loosest objects carry only the quantities that have to be projected offline.  The jet QA
    // quantities stay together in hJetQA, the two background densities of the same jet in hRhoQA;
    // everything else is already in the regular histograms, which are always filled.
    // an AxisSpec with a fixed number of bins always carries {min, max} in binEdges
    auto sameBinning = [](const AxisSpec& ref, const char* title) {
      return ref.nBins.has_value() ? AxisSpec{*ref.nBins, ref.binEdges[0], ref.binEdges[1], title}
                                   : AxisSpec{ref.binEdges, title};
    };
    auto triple = [](const std::vector<float>& v, int k, const char* title) {
      return AxisSpec{static_cast<int>(v[3 * k]), v[3 * k + 1], v[3 * k + 2], title};
    };

    const auto& axes = sparseAxes.value;
    const bool overrideAxes = !axes.empty();
    if (overrideAxes && axes.size() < 9) {
      LOGF(fatal, "sparseAxes needs 9 numbers (3 x (nbins, min, max)), got %d", static_cast<int>(axes.size()));
    }
    const auto& extra = sparseExtraAxes.value;
    const bool overrideExtra = !extra.empty();
    if (overrideExtra && extra.size() < 9) {
      LOGF(fatal, "sparseExtraAxes needs 9 numbers (3 x (nbins, min, max)), got %d", static_cast<int>(extra.size()));
    }

    const AxisSpec axisQAPtRaw = overrideAxes ? triple(axes, 0, "#it{p}_{T,jet}^{raw} (GeV/#it{c})")
                                              : sameBinning(jetPtAxisRhoAreaSub, "#it{p}_{T,jet}^{raw} (GeV/#it{c})");
    // the per-jet sparses store the background-subtracted pT, so that the spectra are exact
    const AxisSpec axisQAPtCorr = overrideAxes ? triple(axes, 0, "#it{p}_{T,jet}^{raw} - #it{#rho}#upointA (GeV/#it{c})")
                                               : sameBinning(jetPtAxisRhoAreaSub, "#it{p}_{T,jet}^{raw} - #it{#rho}#upointA (GeV/#it{c})");
    const AxisSpec axisQACent = overrideAxes ? triple(axes, 1, "centrality (%)")
                                             : sameBinning(centralityAxis, "centrality (%)");
    const AxisSpec axisQADphi = overrideAxes ? triple(axes, 2, "#varphi - #Psi_{EP,2} (rad)")
                                             : sameBinning(fluctDeltaPhiAxis, "#varphi - #Psi_{EP,2} (rad)");
    const AxisSpec axisFluctDpt = overrideExtra ? triple(extra, 0, "#delta#it{p}_{T}^{#it{#rho}(#varphi)} (GeV/#it{c})")
                                                : sameBinning(fluctDeltaPtAxis, "#delta#it{p}_{T}^{#it{#rho}(#varphi)} (GeV/#it{c})");
    // the same cone with the event-averaged density: the unfolding and the raw checks use both
    const AxisSpec axisFluctDptEvt = overrideExtra ? triple(extra, 0, "#delta#it{p}_{T}^{#it{#rho}} (GeV/#it{c})")
                                                   : sameBinning(fluctDeltaPtAxis, "#delta#it{p}_{T}^{#it{#rho}} (GeV/#it{c})");
    const AxisSpec axisFluctAbsDphi = overrideAxes ? triple(axes, 2, "|#varphi_{cone} - #Psi_{EP,2}| (rad)")
                                                   : sameBinning(fluctDeltaPhiAxis, "|#varphi_{cone} - #Psi_{EP,2}| (rad)");
    // jet QA axes (hJetQA only)
    const AxisSpec axisQAEta = {20, -1., 1., "#it{#eta}_{jet}"};
    const AxisSpec axisQAPhi = overrideAxes ? triple(axes, 2, "#varphi_{jet} (rad)")
                                            : sameBinning(fluctDeltaPhiAxis, "#varphi_{jet} (rad)");
    // leading-constituent pT: stored in the rho sparses, together with the background density
    const AxisSpec axisQALeadTrkPt = {20, 0., 60., "#it{p}_{T,lead const.} (GeV/#it{c})"};
    const AxisSpec axisQAArea = overrideExtra ? triple(extra, 1, "area") : AxisSpec{8, 0., 0.8, "area"};
    const AxisSpec axisQANtracks = overrideExtra ? triple(extra, 2, "N_{tracks}") : AxisSpec{20, 0., 100., "N_{tracks}"};

    LOGF(info, "THnSparse binning (%s): pT %ld [%.1f, %.1f], centrality %ld [%.1f, %.1f], delta phi %ld [%.2f, %.2f], delta pT %ld [%.1f, %.1f]",
         (overrideAxes || overrideExtra) ? "overridden" : "same as the analysis histograms",
         axisQAPtCorr.getNbins(), axisQAPtCorr.binEdges[0], axisQAPtCorr.binEdges[1],
         axisQACent.getNbins(), axisQACent.binEdges[0], axisQACent.binEdges[1],
         axisQADphi.getNbins(), axisQADphi.binEdges[0], axisQADphi.binEdges[1],
         axisFluctDpt.getNbins(), axisFluctDpt.binEdges[0], axisFluctDpt.binEdges[1]);

    LOGF(info, "in-/out-of-plane windows: in-plane |dphi-Psi2| < %.1f deg (and the back side >= %.1f deg), out-of-plane the band in between",
         inPlaneMaxDeg.value, outPlaneMaxDeg.value);

    hJetQA = registry.add<THnSparse>("hJetQA", "per-jet QA", {HistType::kTHnSparseF, {{axisQAPtRaw}, {axisQAEta}, {axisQAPhi}, {axisQAArea}, {axisQANtracks}, {axisQACent}}}, doSumw2Sparse);
    // analysis: centrality | background-subtracted pT | Delta phi; any in-/out-of-plane window is a
    // projection of the Delta phi axis
    hRhoMedian = registry.add<THnSparse>("hRhoMedian", "per-jet information, event-averaged (median) rho", {HistType::kTHnSparseF, {{axisQACent}, {axisQAPtCorr}, {axisQADphi}}}, doSumw2Sparse);
    hRhoLocal = registry.add<THnSparse>("hRhoLocal", "per-jet information, local rho", {HistType::kTHnSparseF, {{axisQACent}, {axisQAPtCorr}, {axisQADphi}}}, doSumw2Sparse);
    // rho QA: both background-density definitions of the same jet in one object, so that every rho QA
    // plot (rho vs centrality / vs pT / vs Delta phi, the local-over-median ratio and the leading
    // constituent pT) can be made offline
    const AxisSpec axisQARhoMedian{210, -10., 200., "#it{#rho} (event median) (GeV)"};
    const AxisSpec axisQARhoLocal{210, -10., 200., "#it{#rho}(#varphi) (local) (GeV)"};
    hRhoQA = registry.add<THnSparse>("hRhoQA", "per-jet background density, both definitions and QA quantities", {HistType::kTHnSparseF, {{axisQACent}, {axisQAPtRaw}, {axisQARhoMedian}, {axisQARhoLocal}, {axisQADphi}, {axisQALeadTrkPt}, {axisQAArea}}}, doSumw2Sparse);
    // the two background-density definitions stay independent, as for the jets
    hFluctQAwoLeadingJet = registry.add<THnSparse>("hFluctQAwoLeadingJet", "per-random-cone QA, leading jet removed from the cone, local rho", {HistType::kTHnSparseF, {{axisQACent}, {axisFluctDpt}, {axisFluctAbsDphi}}}, doSumw2Sparse);
    hFluctQAwoLeadingJetMedian = registry.add<THnSparse>("hFluctQAwoLeadingJetMedian", "per-random-cone QA, leading jet removed from the cone, event-averaged rho", {HistType::kTHnSparseF, {{axisQACent}, {axisFluctDptEvt}, {axisFluctAbsDphi}}}, doSumw2Sparse);
  }

  Filter trackCuts = (aod::jtrack::pt >= trackPtMin && aod::jtrack::pt < trackPtMax && aod::jtrack::eta > trackEtaMin && aod::jtrack::eta < trackEtaMax);
  Filter eventCuts = (nabs(aod::jcollision::posZ) < vertexZCut);
  Filter mcEventCuts = (nabs(aod::jmccollision::posZ) < vertexZCut);

  Preslice<aod::JetTracksMCD> tracksPerJCollision = o2::aod::jtrack::collisionId;

  template <typename TTracks, typename TJets>
  bool isAcceptedJet(TJets const& jet, bool mcLevelIsParticleLevel = false)
  {
    double jetAreaFractionMinAcc = -98.0;
    double leadingConstituentPtMinAcc = -98.0;
    double leadingConstituentPtMaxAcc = 9998.0;
    if (jetAreaFractionMin > jetAreaFractionMinAcc) {
      if (jet.area() < jetAreaFractionMin * o2::constants::math::PI * (jet.r() / 100.0) * (jet.r() / 100.0)) {
        return false;
      }
    }
    bool checkConstituentPt = true;
    bool checkConstituentMinPt = (leadingConstituentPtMin > leadingConstituentPtMinAcc);
    bool checkConstituentMaxPt = (leadingConstituentPtMax < leadingConstituentPtMaxAcc);
    if (!checkConstituentMinPt && !checkConstituentMaxPt) {
      checkConstituentPt = false;
    }
    if (mcLevelIsParticleLevel && !checkLeadConstituentPtForMcpJets) {
      checkConstituentPt = false;
    }

    if (checkConstituentPt) {
      bool isMinLeadingConstituent = !checkConstituentMinPt;
      bool isMaxLeadingConstituent = true;

      for (const auto& constituent : jet.template tracks_as<TTracks>()) {
        double pt = constituent.pt();

        if (checkConstituentMinPt && pt >= leadingConstituentPtMin) {
          isMinLeadingConstituent = true;
        }
        if (checkConstituentMaxPt && pt > leadingConstituentPtMax) {
          isMaxLeadingConstituent = false;
        }
      }
      return isMinLeadingConstituent && isMaxLeadingConstituent;
    }
    return true;
  }

  //< collisions accept >//
  template <typename TColl>
  bool applyCollisionCuts(TColl const& collision, bool fillHistograms = false, bool isWeighted = false, float eventWeight = 1.0)
  {
    float centrality = -1.0;
    switch (centralityMode) {
      case 1:
        centrality = collision.centFT0M();
        break;
      case 2:
        centrality = collision.centFT0A();
        break;
      default:
        centrality = collision.centFT0C();
        break;
    }

    if (fillHistograms) {
      registry.fill(HIST("h_collisions"), 0.5);
      registry.fill(HIST("h2_centrality_collisions"), centrality, 0.5, eventWeight);
      if (isWeighted) {
        registry.fill(HIST("h_collisions_weighted"), 0.5, eventWeight);
      }
    }

    if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, applyRCTSelections)) {
      return false;
    }
    if (fillHistograms) {
      registry.fill(HIST("h_collisions"), 1.5);
      registry.fill(HIST("h2_centrality_collisions"), centrality, 1.5, eventWeight);
      if (isWeighted) {
        registry.fill(HIST("h_collisions_weighted"), 1.5, eventWeight);
      }
    }

    if (centrality < centralityMin || centralityMax < centrality) {
      return false;
    }
    if (fillHistograms) {
      registry.fill(HIST("h_collisions"), 2.5);
      registry.fill(HIST("h2_centrality_collisions"), centrality, 2.5, eventWeight);
      if (isWeighted) {
        registry.fill(HIST("h_collisions_weighted"), 2.5, eventWeight);
      }
    }

    if (collision.trackOccupancyInTimeRange() < trackOccupancyInTimeRangeMin || trackOccupancyInTimeRangeMax < collision.trackOccupancyInTimeRange()) {
      return false;
    }
    if (fillHistograms) {
      registry.fill(HIST("h_collisions"), 3.5);
      registry.fill(HIST("h2_centrality_collisions"), centrality, 3.5, eventWeight);
      if (isWeighted) {
        registry.fill(HIST("h_collisions_weighted"), 3.5, eventWeight);
      }
    }

    return true;
  }

  template <typename TMCColl, typename TCollisions>
  bool applyMCCollisionCuts(TMCColl const& mccollision, TCollisions const& collisions, bool fillHistograms = false, bool isWeighted = false, float eventWeight = 1.0)
  {
    if (isMCGenOnly) {
      if (fillHistograms) {
        registry.fill(HIST("h_mccollisions"), 0.5);
      }
      return true;
    } // if isMCGenOnly is true, skip MC selection and accept all of them

    float centrality = -1.0;
    centrality = mccollision.centFT0M();

    if (fillHistograms) {
      registry.fill(HIST("h_mccollisions"), 0.5);
      registry.fill(HIST("h2_centrality_mccollisions"), centrality, 0.5, eventWeight);
      if (isWeighted) {
        registry.fill(HIST("h_mccollisions_weighted"), 0.5, eventWeight);
      }
    }

    if (collisions.size() < 1) {
      return false;
    }
    if (fillHistograms) {
      registry.fill(HIST("h_mccollisions"), 1.5);
      registry.fill(HIST("h2_centrality_mccollisions"), centrality, 1.5, eventWeight);
      if (isWeighted) {
        registry.fill(HIST("h_mccollisions_weighted"), 1.5, eventWeight);
      }
    }

    if (acceptSplitCollisions == NonSplitOnly && collisions.size() > 1) {
      return false;
    }
    if (fillHistograms) {
      registry.fill(HIST("h_mccollisions"), 2.5);
      registry.fill(HIST("h2_centrality_mccollisions"), centrality, 2.5, eventWeight);
      if (isWeighted) {
        registry.fill(HIST("h_mccollisions_weighted"), 2.5, eventWeight);
      }
    }

    bool hasSel8Coll = false;
    bool centralityIsGood = false;
    bool occupancyIsGood = false;
    if (acceptSplitCollisions == SplitOkCheckFirstAssocCollOnly) {
      if (jetderiveddatautilities::selectCollision(collisions.begin(), eventSelectionBits, skipMBGapEvents, applyRCTSelections)) {
        hasSel8Coll = true;
      }
      if ((trackOccupancyInTimeRangeMin < collisions.begin().trackOccupancyInTimeRange()) && (collisions.begin().trackOccupancyInTimeRange() < trackOccupancyInTimeRangeMax)) {
        occupancyIsGood = true;
      }

      if ((centralityMin < centrality) && (centrality < centralityMax)) {
        centralityIsGood = true;
      }
    } else {
      for (auto const& collision : collisions) {
        if (jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, applyRCTSelections)) {
          hasSel8Coll = true;
        }
        if ((trackOccupancyInTimeRangeMin < collision.trackOccupancyInTimeRange()) && (collision.trackOccupancyInTimeRange() < trackOccupancyInTimeRangeMax)) {
          occupancyIsGood = true;
        }

        switch (centralityMode) {
          case 1:
            centrality = collision.centFT0M();
            break;
          case 2:
            centrality = collision.centFT0A();
            break;
          default:
            centrality = collision.centFT0C();
            break;
        }
        if ((centralityMin < centrality) && (centrality < centralityMax)) {
          centralityIsGood = true;
        }
      }
    }

    if (!hasSel8Coll) {
      return false;
    }
    if (fillHistograms) {
      registry.fill(HIST("h_mccollisions"), 3.5);
      registry.fill(HIST("h2_centrality_mccollisions"), centrality, 3.5, eventWeight);
      if (isWeighted) {
        registry.fill(HIST("h_mccollisions_weighted"), 3.5, eventWeight);
      }
    }

    if (!centralityIsGood) {
      return false;
    }
    if (fillHistograms) {
      registry.fill(HIST("h_mccollisions"), 4.5);
      registry.fill(HIST("h2_centrality_mccollisions"), centrality, 4.5, eventWeight);
      if (isWeighted) {
        registry.fill(HIST("h_mccollisions_weighted"), 4.5, eventWeight);
      }
    }

    if (!occupancyIsGood) {
      return false;
    }
    if (fillHistograms) {
      registry.fill(HIST("h_mccollisions"), 5.5);
      registry.fill(HIST("h2_centrality_mccollisions"), centrality, 5.5, eventWeight);
      if (isWeighted) {
        registry.fill(HIST("h_mccollisions_weighted"), 5.5, eventWeight);
      }
    }

    return true;
  }

  template <typename TJets>
  void fillJetSpectraHistograms(TJets const& jet, float centrality, float weight = 1.0)
  {
    float pTHat = 10. / (std::pow(weight, 1.0 / pTHatExponent));
    if (jet.pt() > pTHatMaxMCD * pTHat || pTHat < pTHatAbsoluteMin) {
      return;
    }
    if (jet.r() == round(selectedJetsRadius * 100.0f)) {
      registry.fill(HIST("h2_centrality_jet_pt"), centrality, jet.pt(), weight);
      registry.fill(HIST("h2_centrality_jet_eta"), centrality, jet.eta(), weight);
      registry.fill(HIST("h2_centrality_jet_phi"), centrality, jet.phi(), weight);
      registry.fill(HIST("h2_jet_pt_jet_area"), jet.pt(), jet.area(), weight);
      registry.fill(HIST("h2_jet_pt_jet_ntracks"), jet.pt(), jet.tracksIds().size(), weight);
      registry.fill(HIST("h3_jet_pt_jet_eta_jet_phi"), jet.pt(), jet.eta(), jet.phi(), weight);
    }

    for (const auto& constituent : jet.template tracks_as<aod::JetTracks>()) {
      registry.fill(HIST("h2_jet_pt_track_pt"), jet.pt(), constituent.pt(), weight);
    }
  }

  template <typename TJets>
  void fillJetAreaSubHistograms(TJets const& jet, float centrality, float rho, float weight = 1.0, float pTHat = 999.0)
  {
    if (jet.pt() > pTHatMaxMCD * pTHat || pTHat < pTHatAbsoluteMin) {
      return;
    }
    double jetcorrpt = jet.pt() - (rho * jet.area());
    if (jet.r() == round(selectedJetsRadius * 100.0f)) {
      // fill jet histograms after area-based subtraction
      registry.fill(HIST("h_jet_pt_rhoareasubtracted"), jetcorrpt, weight);
      registry.fill(HIST("h2_centrality_jet_pt_rhoareasubtracted"), centrality, jetcorrpt, weight);
      registry.fill(HIST("h2_jet_pt_jet_corr_pt_rhoareasubtracted"), jet.pt(), jetcorrpt, weight);
      registry.fill(HIST("h3_jet_pt_jet_eta_jet_phi_rhoareasubtracted"), jetcorrpt, jet.eta(), jet.phi(), weight);
      if (jetcorrpt > 0) {
        registry.fill(HIST("h_jet_eta_rhoareasubtracted"), jet.eta(), weight);
        registry.fill(HIST("h_jet_phi_rhoareasubtracted"), jet.phi(), weight);
        registry.fill(HIST("h2_centrality_jet_eta_rhoareasubtracted"), centrality, jet.eta(), weight);
        registry.fill(HIST("h2_centrality_jet_phi_rhoareasubtracted"), centrality, jet.phi(), weight);
        registry.fill(HIST("h2_jet_pt_jet_area_rhoareasubtracted"), jetcorrpt, jet.area(), weight);
        registry.fill(HIST("h2_jet_pt_jet_ntracks_rhoareasubtracted"), jetcorrpt, jet.tracksIds().size(), weight);
      }
    }

    float angularity = 0.;
    for (const auto& constituent : jet.template tracks_as<aod::JetTracks>()) {
      registry.fill(HIST("h2_jet_pt_track_pt_rhoareasubtracted"), jetcorrpt, constituent.pt(), weight);
      angularity += std::pow(constituent.pt(), kappa) * std::pow(jetutilities::deltaR(jet, constituent), alpha);
    }
    angularity /= (jet.pt() * (jet.r() / 100.f));
    registry.fill(HIST("h2_jet_pt_jet_angularity_rhoareasubtracted"), jetcorrpt, angularity, weight);
  }

  double chiSquareCDF(int nDF, double x)
  {
    return TMath::Gamma(nDF / 2., x / 2.);
  }

  // leading jet fill
  template <typename T>
  void fillLeadingJetQA(T const& jets, double& leadingJetPt, double& leadingJetPhi, double& leadingJetEta, double& leadingJetR)
  {
    for (const auto& jet : jets) {
      if (jet.pt() > leadingJetPt) {
        leadingJetPt = jet.pt();
        leadingJetEta = jet.eta();
        leadingJetPhi = jet.phi();
        leadingJetR = jet.r() / 100.0;
      }
    }
    registry.fill(HIST("leadJetPt"), leadingJetPt);
    registry.fill(HIST("leadJetPhi"), leadingJetPhi);
    registry.fill(HIST("leadJetEta"), leadingJetEta);
  }

  // create h_ptsum_sumpt_fit, with number of Track
  template <typename T, typename U>
  void getNtrk(T const& tracks, U const& jets, int& nTrk, double& evtnumNtrk, double& leadingJetEta)
  {
    if (jets.size() > 0) {
      for (auto const& track : tracks) {
        double localRhoFitPtMin = 0.2;
        double localRhoFitPtMax = 5;
        if (jetderiveddatautilities::selectTrack(track, trackSelection) && (std::fabs(track.eta() - leadingJetEta) > selectedJetsRadius) && track.pt() >= localRhoFitPtMin && track.pt() <= localRhoFitPtMax) {
          registry.fill(HIST("h_accept_Track"), 4.5);
          nTrk += 1;
        }
      }
      registry.fill(HIST("h_evtnum_NTrk"), evtnumNtrk, nTrk);
    }
  }

  // |dphi - Psi2| folded into [0, pi]; the argument may be given in [0, 2pi) or already folded
  double foldedDphi(double dphi)
  {
    double a = std::fmod(std::fabs(dphi), o2::constants::math::TwoPI);
    if (a > o2::constants::math::PI) {
      a = o2::constants::math::TwoPI - a;
    }
    return a;
  }

  // in-plane: |dphi-Psi2| < inPlaneMaxDeg or, on the back side, |dphi-Psi2| > 180 - inPlaneMaxDeg;
  // out-of-plane is then the complementary band [inPlaneMaxDeg, outPlaneMaxDeg)
  bool isInPlane(double dphi)
  {
    const double a = foldedDphi(dphi);
    return a < inPlaneMaxDeg * o2::constants::math::Deg2Rad || a >= outPlaneMaxDeg * o2::constants::math::Deg2Rad;
  }

  // fill nTrk plot for fit rho(varphi)
  template <typename U, typename J>
  void fillNtrkCheck(U const& tracks, J const& jets, TH1F* hPtsumSumptFitFill, double& leadingJetEta)
  {
    if (jets.size() > 0) {
      double localRhoFitPtMin = 0.2;
      double localRhoFitPtMax = 5;
      for (auto const& trackfit : tracks) {
        registry.fill(HIST("h_accept_Track"), 0.5);
        if (jetderiveddatautilities::selectTrack(trackfit, trackSelection) && (std::fabs(trackfit.eta() - leadingJetEta) > selectedJetsRadius) && trackfit.pt() >= localRhoFitPtMin && trackfit.pt() <= localRhoFitPtMax) {
          registry.fill(HIST("h_accept_Track"), 1.5);
        }
      }

      for (auto const& track : tracks) {
        registry.fill(HIST("h_accept_Track"), 2.5);
        if (jetderiveddatautilities::selectTrack(track, trackSelection) && (std::fabs(track.eta() - leadingJetEta) > selectedJetsRadius) && track.pt() >= localRhoFitPtMin && track.pt() <= localRhoFitPtMax) {
          registry.fill(HIST("h_accept_Track"), 3.5);
          hPtsumSumptFitFill->Fill(track.phi(), track.pt());
        }
      }
    }
  }

  // MCP leading jet fill
  template <typename T>
  void fillLeadingJetQAMCP(T const& jets, double& leadingJetPt, double& leadingJetPhi, double& leadingJetEta)
  {
    for (const auto& jet : jets) {
      if (jet.pt() > leadingJetPt) {
        leadingJetPt = jet.pt();
        leadingJetEta = jet.eta();
        leadingJetPhi = jet.phi();
      }
    }
    registry.fill(HIST("leadJetPtMCP"), leadingJetPt);
    registry.fill(HIST("leadJetPhiMCP"), leadingJetPhi);
    registry.fill(HIST("leadJetEtaMCP"), leadingJetEta);
  }

  // Integrate the rho modulation fit over [phi - radius, phi + radius]. Both limits are
  // wrapped into [0, 2pi) with RecoDecay::constrainAngle; when the wrapped interval
  // crosses zero it is split into two pieces (a plain integral between the two wrapped
  // limits would be negative there).
  double getRhoLocalIntegral(TF1* fitFunc, double phi, double radius, float fitRangeMargin)
  {
    if (!fitFunc) {
      return 0.0;
    }
    if (radius > fitRangeMargin) {
      static bool warnOnce = true;
      if (warnOnce) {
        LOGF(warning, "Rho fit range margin (%.3f) is smaller than integration radius (%.3f)", fitRangeMargin, radius);
        warnOnce = false;
      }
    }
    const double twoPi = o2::constants::math::TwoPI;
    const double low = RecoDecay::constrainAngle(phi - radius, 0.);
    const double high = RecoDecay::constrainAngle(phi + radius, 0.);
    if (high < low) { // wrapped interval crosses zero
      return fitFunc->Integral(low, twoPi) + fitFunc->Integral(0., high);
    }
    return fitFunc->Integral(low, high);
  }

  void getRhoLocalIntegral(TF1* fitFunc, double phi, double radius, float fitRangeMargin, double& integralValue)
  {
    integralValue = getRhoLocalIntegral(fitFunc, phi, radius, fitRangeMargin);
  }

  // Run General_Purpose MC MCP
  template <typename U, typename J>
  void fitFncAreaSubMCP(U const& collision, J const& jets, TH1F* hPtsumSumptFitMCPFill, bool mcLevelIsParticleLevel, float weight = 1.0)
  {
    float centrality = -1.0;
    switch (centralityMode) {
      case 1:
        centrality = collision.centFT0M();
        break;
      case 2:
        centrality = collision.centFT0A();
        break;
      default:
        centrality = collision.centFT0C();
        break;
    }

    double ep2 = 0.;
    double ep3 = 0.;
    int cfgNmodA = 2;
    int cfgNmodB = 3;
    for (uint i = 0; i < epQvec.cfgnMods->size(); i++) {
      int nmode = epQvec.cfgnMods->at(i);
      int detInd = detId * 4 + epQvec.cfgnTotalSystem * 4 * (nmode - 2);
      if (nmode == cfgNmodA) {
        if (collision.qvecAmp()[detId] > collQvecAmpDetId) {
          ep2 = helperEP.GetEventPlane(collision.qvecRe()[detInd + 3], collision.qvecIm()[detInd + 3], nmode);
        }
      } else if (nmode == cfgNmodB) {
        if (collision.qvecAmp()[detId] > collQvecAmpDetId) {
          ep3 = helperEP.GetEventPlane(collision.qvecRe()[detInd + 3], collision.qvecIm()[detInd + 3], nmode);
        }
      }
    }

    const char* fitFunctionV2v3P = "[0] * (1. + 2. * ([1] * std::cos(2. * (x - [2])) + [3] * std::cos(3. * (x - [4]))))";
    fFitModulationV2v3P = new TF1("fit_kV3", fitFunctionV2v3P, 0, o2::constants::math::TwoPI);
    //=========================< set parameter >=========================//
    fFitModulationV2v3P->SetParameter(0, 1.);
    fFitModulationV2v3P->SetParameter(1, 0.01);
    fFitModulationV2v3P->SetParameter(3, 0.01);

    if (ep2 < 0) {
      double ep2fix = RecoDecay::constrainAngle(ep2);
      fFitModulationV2v3P->FixParameter(2, ep2fix);
    } else {
      fFitModulationV2v3P->FixParameter(2, ep2);
    }
    if (ep3 < 0) {
      double ep3fix = RecoDecay::constrainAngle(ep3);
      fFitModulationV2v3P->FixParameter(4, ep3fix);
    } else {
      fFitModulationV2v3P->FixParameter(4, ep3);
    }

    hPtsumSumptFitMCPFill->Fit(fFitModulationV2v3P, "Q", "ep", 0, o2::constants::math::TwoPI);

    std::array<double, 5> temppara{};
    temppara[0] = fFitModulationV2v3P->GetParameter(0);
    temppara[1] = fFitModulationV2v3P->GetParameter(1);
    temppara[2] = fFitModulationV2v3P->GetParameter(2);
    temppara[3] = fFitModulationV2v3P->GetParameter(3);
    temppara[4] = fFitModulationV2v3P->GetParameter(4);

    registry.fill(HIST("h_mcp_fitparaRho_evtnum"), evtnum, temppara[0]);
    registry.fill(HIST("h_mcp_fitparaPsi2_evtnum"), evtnum, temppara[2]);
    registry.fill(HIST("h_mcp_fitparaPsi3_evtnum"), evtnum, temppara[4]);
    registry.fill(HIST("h_mcp_v2obs_centrality"), centrality, temppara[1]);
    registry.fill(HIST("h_mcp_v3obs_centrality"), centrality, temppara[3]);
    registry.fill(HIST("h_mcp_evtnum_centrlity"), evtnum, centrality);

    const int numOfFreePara = 3; // psi2/psi3 are fixed with FixParameter -> [0], [1], [3] are free
    int nBinsUsed = 0;
    double chi2 = 0.;
    for (int i = 0; i < hPtsumSumptFitMCPFill->GetXaxis()->GetNbins(); i++) {
      if (hPtsumSumptFitMCPFill->GetBinContent(i + 1) <= 0.) {
        continue; // empty bins do not enter the chi2 and must not count in the dof
      }
      nBinsUsed++;
      chi2 += std::pow((hPtsumSumptFitMCPFill->GetBinContent(i + 1) - fFitModulationV2v3P->Eval(hPtsumSumptFitMCPFill->GetXaxis()->GetBinCenter(1 + i))), 2) / hPtsumSumptFitMCPFill->GetBinContent(i + 1);
    }
    const int nDF = nBinsUsed - numOfFreePara; // number of fitted points minus the free parameters

    int evtCentAreaMin = 0;
    int evtCentAreaMax = 5;
    int evtMidAreaMin = 30;
    int evtMidAreaMax = 50;

    if (nDF > 0 && cfgChkFitQuality) {
      const double chiSqr = chi2;
      const double cDF = 1. - chiSquareCDF(nDF, chiSqr);
      registry.fill(HIST("h_mcp_PvalueCDF_CombinFit"), cDF);
      registry.fill(HIST("h2_mcp_PvalueCDFCent_CombinFit"), centrality, cDF);
      registry.fill(HIST("h2_mcp_Chi2Cent_CombinFit"), centrality, chiSqr / static_cast<float>(nDF));
      registry.fill(HIST("h2_mcp_PChi2_CombinFit"), cDF, chiSqr / static_cast<float>(nDF));
      if (centrality >= evtCentAreaMin && centrality <= evtCentAreaMax) {
        registry.fill(HIST("h2_mcp_PChi2_CombinFitA"), cDF, chiSqr / static_cast<float>(nDF));
      } else if (centrality >= evtMidAreaMin && centrality <= evtMidAreaMax) {
        registry.fill(HIST("h2_mcp_PChi2_CombinFitB"), cDF, chiSqr / static_cast<float>(nDF));
      }
    }

    for (uint i = 0; i < epQvec.cfgnMods->size(); i++) {
      int nmode = epQvec.cfgnMods->at(i);
      int detInd = detId * 4 + epQvec.cfgnTotalSystem * 4 * (nmode - 2);

      for (auto const& jet : jets) {
        if (!jetfindingutilities::isInEtaAcceptance(jet, jetEtaMin, jetEtaMax, trackEtaMin, trackEtaMax)) {
          continue;
        }
        if (!isAcceptedJet<aod::JetParticles>(jet, mcLevelIsParticleLevel)) {
          continue;
        }
        if (jet.r() != round(selectedJetsRadius * 100.0f)) {
          continue;
        }

        double integralValue = getRhoLocalIntegral(fFitModulationV2v3P, jet.phi(), selectedJetsRadius, rhoFitRangeMargin);
        double rholocal = collision.rho() / (2 * selectedJetsRadius * temppara[0]) * integralValue;
        registry.fill(HIST("h2_mcp_phi_rholocal"), jet.phi() - ep2, rholocal, weight);
        registry.fill(HIST("h2_mcp_centrality_rholocal"), centrality, rholocal, weight);
        if (nmode == cfgNmodA) {
          registry.fill(HIST("h_mcp_jet_pt_rholocal"), jet.pt() - (rholocal * jet.area()), weight);

          double phiMinusPsi2 = 0.0;
          if (collision.qvecAmp()[detId] < collQvecAmpDetId) {
            continue;
          }
          // phiMinusPsi2 = jet.phi() - ep2;
          phiMinusPsi2 = RecoDecay::constrainAngle(jet.phi() - ep2, 0.0f);
          // same in-/out-of-plane definition as in processSigmaPtData (unfolded phi - Psi2)
          if (isInPlane(phiMinusPsi2)) {
            registry.fill(HIST("h_mcp_jet_pt_in_plane_v2_rho"), jet.pt() - (rholocal * jet.area()), weight);
            registry.fill(HIST("h2_mcp_centrality_jet_pt_in_plane_v2_rho"), centrality, jet.pt() - (rholocal * jet.area()), weight);
          } else {
            registry.fill(HIST("h_mcp_jet_pt_out_of_plane_v2_rho"), jet.pt() - (rholocal * jet.area()), weight);
            registry.fill(HIST("h2_mcp_centrality_jet_pt_out_of_plane_v2_rho"), centrality, jet.pt() - (rholocal * jet.area()), weight);
          }
        } else if (nmode == cfgNmodB) {
          double phiMinusPsi3 = 0.0;

          if (collision.qvecAmp()[detId] < collQvecAmpDetId) {
            continue;
          }
          ep3 = helperEP.GetEventPlane(collision.qvecRe()[detInd], collision.qvecIm()[detInd], nmode);
          // phiMinusPsi3 = jet.phi() - ep3;
          phiMinusPsi3 = RecoDecay::constrainAngle(jet.phi() - ep3, -o2::constants::math::PI);
          float absDelta3 = std::abs(phiMinusPsi3);
          if (isInPlane(absDelta3)) {
            registry.fill(HIST("h_mcp_jet_pt_in_plane_v3_rho"), jet.pt() - (rholocal * jet.area()), weight);
            registry.fill(HIST("h2_mcp_centrality_jet_pt_in_plane_v3_rho"), centrality, jet.pt() - (rholocal * jet.area()), weight);
          } else {
            registry.fill(HIST("h_mcp_jet_pt_out_of_plane_v3_rho"), jet.pt() - (rholocal * jet.area()), weight);
            registry.fill(HIST("h2_mcp_centrality_jet_pt_out_of_plane_v3_rho"), centrality, jet.pt() - (rholocal * jet.area()), weight);
          }
        }
      }
    }
  }

  // Run General_Purpose MC MCP
  template <typename TJets>
  void fillMCPAreaSubHistograms(TJets const& jet, float rho = 0.0, float weight = 1.0)
  {
    float pTHat = 10. / (std::pow(weight, 1.0 / pTHatExponent));
    if (jet.pt() > pTHatMaxMCP * pTHat || pTHat < pTHatAbsoluteMin) {
      return;
    }
    if (jet.r() == round(selectedJetsRadius * 100.0f)) {
      // fill mcp jet histograms
      double jetcorrpt = jet.pt() - (rho * jet.area());
      registry.fill(HIST("h_jet_pt_part_rhoareasubtracted"), jetcorrpt, weight);
      if (jetcorrpt > 0) {
        registry.fill(HIST("h_jet_eta_part_rhoareasubtracted"), jet.eta(), weight);
        registry.fill(HIST("h_jet_phi_part_rhoareasubtracted"), jet.phi(), weight);
      }
    }
  }

  // Run jet-jet MC MCP
  template <typename TJets>
  void fillMCPHistograms(TJets const& jet, float weight = 1.0)
  {
    float pTHat = 10. / (std::pow(weight, 1.0 / pTHatExponent));
    if (jet.pt() > pTHatMaxMCP * pTHat || pTHat < pTHatAbsoluteMin) {
      return;
    }
    if (jet.r() == round(selectedJetsRadius * 100.0f)) {
      // fill mcp jet histograms
      registry.fill(HIST("h_jet_pt_part"), jet.pt(), weight);
      registry.fill(HIST("h_jet_eta_part"), jet.eta(), weight);
      registry.fill(HIST("h_jet_phi_part"), jet.phi(), weight);
      registry.fill(HIST("h3_jet_pt_jet_eta_jet_phi_part"), jet.pt(), jet.eta(), jet.phi(), weight);
      registry.fill(HIST("h2_jet_pt_part_jet_area_part"), jet.pt(), jet.area(), weight);
      registry.fill(HIST("h2_jet_pt_part_jet_ntracks_part"), jet.pt(), jet.tracksIds().size(), weight);
    }
  }

  template <typename TBase, typename TTag>
  void fillGeoMatchedHistograms(TBase const& jetMCD, double ep2, float rho, float mcrho = 0.0, float weight = 1.0)
  {
    float pTHat = 10. / (std::pow(weight, 1.0 / pTHatExponent));
    if (jetMCD.pt() > pTHatMaxMCD * pTHat) {
      return;
    }
    if (jetMCD.has_matchedJetGeo()) {
      for (const auto& jetMCP : jetMCD.template matchedJetGeo_as<std::decay_t<TTag>>()) {
        if (jetMCP.pt() > pTHatMaxMCD * pTHat) {
          continue;
        }
        if (jetMCD.r() == round(selectedJetsRadius * 100.0f)) {
          double phiMinusPsi2 = 0.0;
          // double phiMinusPsi2 = jetMCD.phi() - ep2;
          phiMinusPsi2 = RecoDecay::constrainAngle(jetMCD.phi() - ep2, -o2::constants::math::PI);
          float absDelta = std::abs(phiMinusPsi2);
          double corrTagjetpt = jetMCP.pt() - (mcrho * jetMCP.area());
          double corrBasejetpt = jetMCD.pt() - (rho * jetMCD.area());
          double dcorrpt = corrTagjetpt - corrBasejetpt;
          if (jetfindingutilities::isInEtaAcceptance(jetMCD, jetEtaMin, jetEtaMax, trackEtaMin, trackEtaMax)) {
            registry.fill(HIST("h2_jet_pt_mcd_jet_pt_mcp_matchedgeo_mcdetaconstraint"), corrBasejetpt, corrTagjetpt, weight);
            registry.fill(HIST("h2_jet_pt_mcd_jet_pt_diff_matchedgeo"), corrBasejetpt, dcorrpt / corrBasejetpt, weight);
            if (isInPlane(absDelta)) {
              registry.fill(HIST("h2_jet_pt_mcd_jet_pt_mcp_matchedgeo_in_mcdetaconstraint"), corrBasejetpt, corrTagjetpt, weight);
              registry.fill(HIST("h2_jet_pt_mcd_jet_pt_diff_matchedgeo_in"), corrBasejetpt, dcorrpt / corrBasejetpt, weight);
            } else {
              registry.fill(HIST("h2_jet_pt_mcd_jet_pt_mcp_matchedgeo_out_mcdetaconstraint"), corrBasejetpt, corrTagjetpt, weight);
              registry.fill(HIST("h2_jet_pt_mcd_jet_pt_diff_matchedgeo_out"), corrBasejetpt, dcorrpt / corrBasejetpt, weight);
            }
          }
          if (jetfindingutilities::isInEtaAcceptance(jetMCP, jetEtaMin, jetEtaMax, trackEtaMin, trackEtaMax)) {
            registry.fill(HIST("h2_jet_pt_mcd_jet_pt_mcp_matchedgeo_mcpetaconstraint"), corrBasejetpt, corrTagjetpt, weight);
            registry.fill(HIST("h2_jet_pt_mcp_jet_pt_diff_matchedgeo"), corrTagjetpt, dcorrpt / corrTagjetpt, weight);
            registry.fill(HIST("h2_jet_pt_mcp_jet_pt_ratio_matchedgeo"), corrTagjetpt, corrBasejetpt / corrTagjetpt, weight);
            if (isInPlane(absDelta)) {
              registry.fill(HIST("h2_jet_pt_mcd_jet_pt_mcp_matchedgeo_in_mcpetaconstraint"), corrBasejetpt, corrTagjetpt, weight);
              registry.fill(HIST("h2_jet_pt_mcp_jet_pt_diff_matchedgeo_in"), corrTagjetpt, dcorrpt / corrTagjetpt, weight);
              registry.fill(HIST("h2_jet_pt_mcp_jet_pt_ratio_matchedgeo_in"), corrTagjetpt, corrBasejetpt / corrTagjetpt, weight);
            } else {
              registry.fill(HIST("h2_jet_pt_mcd_jet_pt_mcp_matchedgeo_out_mcpetaconstraint"), corrBasejetpt, corrTagjetpt, weight);
              registry.fill(HIST("h2_jet_pt_mcp_jet_pt_diff_matchedgeo_out"), corrTagjetpt, dcorrpt / corrTagjetpt, weight);
              registry.fill(HIST("h2_jet_pt_mcp_jet_pt_ratio_matchedgeo_out"), corrTagjetpt, corrBasejetpt / corrTagjetpt, weight);
            }
          }
        }
      }
    }
  }

  template <typename TBase, typename TTag>
  void fillGeoMatchedCorrHistograms(TBase const& jetMCD, TF1* fFitModulationRMFill, float tempparaA, double ep2, float rho, bool subtractMCPBackgroundBool, float mcrho, float weight = 1.0)
  {
    float pTHat = 10. / (std::pow(weight, 1.0 / pTHatExponent));
    if (jetMCD.pt() > pTHatMaxMCD * pTHat) {
      return;
    }

    if (jetMCD.r() == round(selectedJetsRadius * 100.0f) && jetfindingutilities::isInEtaAcceptance(jetMCD, jetEtaMin, jetEtaMax, trackEtaMin, trackEtaMax)) {
      double corrBasejetpt = jetMCD.pt() - rho * jetMCD.area();
      registry.fill(HIST("h_mcd_pt_before_matching"), corrBasejetpt, weight);
    }

    if (jetMCD.has_matchedJetGeo()) {
      for (const auto& jetMCP : jetMCD.template matchedJetGeo_as<std::decay_t<TTag>>()) {
        if (jetMCP.pt() > pTHatMaxMCD * pTHat) {
          continue;
        }
        if (jetMCD.r() == round(selectedJetsRadius * 100.0f)) {
          if (jetMCD.r() == round(selectedJetsRadius * 100.0f) && jetfindingutilities::isInEtaAcceptance(jetMCD, jetEtaMin, jetEtaMax, trackEtaMin, trackEtaMax)) {
            double corrBasejetpt = jetMCD.pt() - rho * jetMCD.area();
            registry.fill(HIST("h_mcd_pt_after_matching"), corrBasejetpt, weight);
          }
        }
        if (jetMCD.r() == round(selectedJetsRadius * 100.0f)) {
          double integralValue = getRhoLocalIntegral(fFitModulationRMFill, jetMCD.phi(), selectedJetsRadius, rhoFitRangeMargin);
          double rholocal = rho / (2 * selectedJetsRadius * tempparaA) * integralValue;
          double corrBasejetpt = jetMCD.pt() - (rholocal * jetMCD.area());
          double corrTagjetpt = 0.0;
          if (subtractMCPBackgroundBool) {
            double integralValueMCP = getRhoLocalIntegral(fFitModulationRMFill, jetMCP.phi(), selectedJetsRadius, rhoFitRangeMargin);
            double rholocalMCP = mcrho / (2 * selectedJetsRadius * tempparaA) * integralValueMCP;
            corrTagjetpt = jetMCP.pt() - (rholocalMCP * jetMCP.area());
          } else {
            corrTagjetpt = jetMCP.pt() - (mcrho * jetMCP.area());
          }
          double dcorrpt = corrTagjetpt - corrBasejetpt;
          double phiMinusPsi2 = 0.0;
          // double phiMinusPsi2 = jetMCD.phi() - ep2;
          phiMinusPsi2 = RecoDecay::constrainAngle(jetMCD.phi() - ep2, -o2::constants::math::PI);
          float absDelta = std::abs(phiMinusPsi2);
          if (jetfindingutilities::isInEtaAcceptance(jetMCD, jetEtaMin, jetEtaMax, trackEtaMin, trackEtaMax)) {
            registry.fill(HIST("h2_jet_pt_mcd_jet_pt_mcp_matchedgeo_incl_rhoareasubtracted_mcdetaconstraint"), corrBasejetpt, corrTagjetpt, weight);
            registry.fill(HIST("h2_jet_pt_mcd_jet_pt_diff_matchedgeo_incl_rhoareasubtracted"), corrBasejetpt, dcorrpt / corrBasejetpt, weight);
            if (isInPlane(absDelta)) {
              registry.fill(HIST("h2_jet_pt_mcd_jet_pt_mcp_matchedgeo_in_rhoareasubtracted_mcdetaconstraint"), corrBasejetpt, corrTagjetpt, weight);
              registry.fill(HIST("h2_jet_pt_mcd_jet_pt_diff_matchedgeo_in_rhoareasubtracted"), corrBasejetpt, dcorrpt / corrBasejetpt, weight);
            } else {
              registry.fill(HIST("h2_jet_pt_mcd_jet_pt_mcp_matchedgeo_out_rhoareasubtracted_mcdetaconstraint"), corrBasejetpt, corrTagjetpt, weight);
              registry.fill(HIST("h2_jet_pt_mcd_jet_pt_diff_matchedgeo_out_rhoareasubtracted"), corrBasejetpt, dcorrpt / corrBasejetpt, weight);
            }
          }
          if (jetfindingutilities::isInEtaAcceptance(jetMCP, jetEtaMin, jetEtaMax, trackEtaMin, trackEtaMax)) {
            registry.fill(HIST("h2_jet_pt_mcd_jet_pt_mcp_matchedgeo_incl_rhoareasubtracted_mcpetaconstraint"), corrBasejetpt, corrTagjetpt, weight);
            registry.fill(HIST("h2_jet_pt_mcp_jet_pt_diff_matchedgeo_incl_rhoareasubtracted"), corrTagjetpt, dcorrpt / corrTagjetpt, weight);
            registry.fill(HIST("h2_jet_pt_mcp_jet_pt_ratio_matchedgeo_incl_rhoareasubtracted"), corrTagjetpt, corrBasejetpt / corrTagjetpt, weight);
            if (isInPlane(absDelta)) {
              registry.fill(HIST("h2_jet_pt_mcd_jet_pt_mcp_matchedgeo_in_rhoareasubtracted_mcpetaconstraint"), corrBasejetpt, corrTagjetpt, weight);
              registry.fill(HIST("h2_jet_pt_mcp_jet_pt_diff_matchedgeo_in_rhoareasubtracted"), corrTagjetpt, dcorrpt / corrTagjetpt, weight);
              registry.fill(HIST("h2_jet_pt_mcp_jet_pt_ratio_matchedgeo_in_rhoareasubtracted"), corrTagjetpt, corrBasejetpt / corrTagjetpt, weight);
            } else {
              registry.fill(HIST("h2_jet_pt_mcd_jet_pt_mcp_matchedgeo_out_rhoareasubtracted_mcpetaconstraint"), corrBasejetpt, corrTagjetpt, weight);
              registry.fill(HIST("h2_jet_pt_mcp_jet_pt_diff_matchedgeo_out_rhoareasubtracted"), corrTagjetpt, dcorrpt / corrTagjetpt, weight);
              registry.fill(HIST("h2_jet_pt_mcp_jet_pt_ratio_matchedgeo_out_rhoareasubtracted"), corrTagjetpt, corrBasejetpt / corrTagjetpt, weight);
            }
          }
        }
      }
    }
  }

  template <typename TBase, typename TTag>
  void fillMatchedHistograms(TBase const& jetMCD, float weight = 1.0)
  {
    float pTHat = 10. / (std::pow(weight, 1.0 / pTHatExponent));
    if (jetMCD.pt() > pTHatMaxMCD * pTHat || pTHat < pTHatAbsoluteMin) {
      return;
    }
    // fill geometry matched histograms
    if (jetMCD.has_matchedJetGeo()) {
      for (const auto& jetMCP : jetMCD.template matchedJetGeo_as<std::decay_t<TTag>>()) {
        if (jetMCP.pt() > pTHatMaxMCP * pTHat || pTHat < pTHatAbsoluteMin) {
          continue;
        }
        if (jetMCD.r() == round(selectedJetsRadius * 100.0f)) {
          double dpt = jetMCD.pt() - jetMCP.pt();
          if (jetfindingutilities::isInEtaAcceptance(jetMCD, jetEtaMin, jetEtaMax, trackEtaMin, trackEtaMax)) {
            registry.fill(HIST("h2_jet_pt_mcd_jet_pt_mcp_matchedgeo_mcdetaconstraint"), jetMCD.pt(), jetMCP.pt(), weight);
            registry.fill(HIST("h2_jet_pt_mcd_jet_pt_diff_matchedgeo"), jetMCD.pt(), dpt / jetMCD.pt(), weight);
          }
          if (jetfindingutilities::isInEtaAcceptance(jetMCP, jetEtaMin, jetEtaMax, trackEtaMin, trackEtaMax)) {
            registry.fill(HIST("h2_jet_pt_mcd_jet_pt_mcp_matchedgeo_mcpetaconstraint"), jetMCD.pt(), jetMCP.pt(), weight);
            registry.fill(HIST("h2_jet_pt_mcp_jet_pt_diff_matchedgeo"), jetMCP.pt(), dpt / jetMCP.pt(), weight);
            registry.fill(HIST("h2_jet_pt_mcp_jet_pt_ratio_matchedgeo"), jetMCP.pt(), jetMCD.pt() / jetMCP.pt(), weight);
          }
        }
      }
    }
  }

  void processCollisions(soa::Filtered<aod::JetCollisions>::iterator const& collision)
  {
    bool fillHistograms = true;
    bool isWeighted = false;
    if (!applyCollisionCuts(collision, fillHistograms, isWeighted)) {
      return;
    }

    registry.fill(HIST("h_collisions_Zvertex"), collision.posZ());
  }
  PROCESS_SWITCH(JetChargedV2, processCollisions, "collisions Data and MCD", true);

  void processCollisionsWeighted(soa::Filtered<soa::Join<aod::JetCollisions, aod::JMcCollisionLbs>>::iterator const& collision,
                                 aod::JetMcCollisions const&)
  {
    if (!collision.has_mcCollision()) {
      registry.fill(HIST("h_fakecollisions"), 0.5);
    }
    bool fillHistograms = true;
    bool isWeighted = true;
    float eventWeight = collision.weight();
    if (!applyCollisionCuts(collision, fillHistograms, isWeighted, eventWeight)) {
      return;
    }

    registry.fill(HIST("h_collisions_Zvertex"), collision.posZ(), eventWeight);

    float pTHat = 10. / (std::pow(eventWeight, 1.0 / pTHatExponent));
    registry.fill(HIST("h_coll_phat"), pTHat);
    registry.fill(HIST("h_coll_phat_weighted"), pTHat, eventWeight);
  }
  PROCESS_SWITCH(JetChargedV2, processCollisionsWeighted, "weighted collisions for MCD", false);

  void processMCCollisions(soa::Filtered<aod::JetMcCollisions>::iterator const& mccollision, soa::SmallGroups<aod::JetCollisionsMCD> const& collisions)
  {
    bool fillHistograms = true;
    bool isWeighted = false;
    if (!applyMCCollisionCuts(mccollision, collisions, fillHistograms, isWeighted)) {
      return;
    }

    registry.fill(HIST("h_mccollisions_zvertex"), mccollision.posZ());
  }
  PROCESS_SWITCH(JetChargedV2, processMCCollisions, "collisions MCP", false);

  void processMCCollisionsWeighted(soa::Filtered<aod::JetMcCollisions>::iterator const& mccollision, soa::SmallGroups<aod::JetCollisionsMCD> const& collisions)
  {
    bool fillHistograms = true;
    bool isWeighted = true;
    float eventWeight = mccollision.weight();
    if (!applyMCCollisionCuts(mccollision, collisions, fillHistograms, isWeighted, eventWeight)) {
      return;
    }

    registry.fill(HIST("h_mccollisions_zvertex"), mccollision.posZ(), eventWeight);

    float pTHat = 10. / (std::pow(eventWeight, 1.0 / pTHatExponent));
    registry.fill(HIST("h_mccoll_phat"), pTHat);
    registry.fill(HIST("h_mccoll_phat_weighted"), pTHat, eventWeight);
  }
  PROCESS_SWITCH(JetChargedV2, processMCCollisionsWeighted, "weighted collisions for MCP", false);

  void processInOutJetV2(soa::Filtered<soa::Join<aod::JetCollisions, aod::BkgChargedRhos, aod::Qvectors>>::iterator const& collision,
                         soa::Join<aod::ChargedJets, aod::ChargedJetConstituents> const& jets,
                         aod::JetTracks const&)
  {
    bool fillHistograms = true;
    bool isWeighted = false;
    if (!applyCollisionCuts(collision, fillHistograms, isWeighted)) {
      return;
    }
    for (auto const& jet : jets) {
      if (!jetfindingutilities::isInEtaAcceptance(jet, jetEtaMin, jetEtaMax, trackEtaMin, trackEtaMax)) {
        continue;
      }
      if (!isAcceptedJet<aod::JetTracks>(jet)) {
        continue;
      }
    }
    //=====================< evt pln [n=2->\Psi_2, n=3->\Psi_3] >=====================//
    histosQA.fill(HIST("histCent"), collision.cent());

    //=====================< evt pln [n=2->\Psi_2, n=3->\Psi_3] >=====================//
    int cfgNmodA = 2;
    int cfgNmodB = 3;
    for (uint i = 0; i < epQvec.cfgnMods->size(); i++) {
      int nmode = epQvec.cfgnMods->at(i);
      int detInd = detId * 4 + epQvec.cfgnTotalSystem * 4 * (nmode - 2);
      const int detIdFT0M = 2; // fixed ordering of the q-vector table: FT0C=0, FT0A=1, FT0M=2, FV0A=3, TPCpos=4 ...
      int detIndFT0M = detIdFT0M * 4 + epQvec.cfgnTotalSystem * 4 * (nmode - 2);
      int refAInd = refAId * 4 + epQvec.cfgnTotalSystem * 4 * (nmode - 2);
      int refBInd = refBId * 4 + epQvec.cfgnTotalSystem * 4 * (nmode - 2);

      if (nmode == cfgNmodA) {
        if (collision.qvecAmp()[detId] > collQvecAmpDetId && collision.qvecAmp()[refAId] > collQvecAmpDetId && collision.qvecAmp()[refBId] > collQvecAmpDetId) {
          if (fillQvecQA) {
            histosQA.fill(HIST("histQvecUncorV2"), collision.qvecRe()[detInd], collision.qvecIm()[detInd], collision.cent());
            histosQA.fill(HIST("histQvecRectrV2"), collision.qvecRe()[detInd + 1], collision.qvecIm()[detInd + 1], collision.cent());
            histosQA.fill(HIST("histQvecTwistV2"), collision.qvecRe()[detInd + 2], collision.qvecIm()[detInd + 2], collision.cent());
            histosQA.fill(HIST("histQvecFinalV2"), collision.qvecRe()[detInd + 3], collision.qvecIm()[detInd + 3], collision.cent());
          }

          histosQA.fill(HIST("histEvtPlUncorV2"), helperEP.GetEventPlane(collision.qvecRe()[detInd], collision.qvecIm()[detInd], nmode), collision.cent());
          histosQA.fill(HIST("histEvtPlRectrV2"), helperEP.GetEventPlane(collision.qvecRe()[detInd + 1], collision.qvecIm()[detInd + 1], nmode), collision.cent());
          histosQA.fill(HIST("histEvtPlTwistV2"), helperEP.GetEventPlane(collision.qvecRe()[detInd + 2], collision.qvecIm()[detInd + 2], nmode), collision.cent());
          histosQA.fill(HIST("histEvtPlFinalV2"), helperEP.GetEventPlane(collision.qvecRe()[detInd + 3], collision.qvecIm()[detInd + 3], nmode), collision.cent());

          histosQA.fill(HIST("h_ep2_FT0CV2"), helperEP.GetEventPlane(collision.qvecRe()[detInd + 3], collision.qvecIm()[detInd + 3], nmode), collision.cent());
          histosQA.fill(HIST("h_ep2_FT0MV2"), helperEP.GetEventPlane(collision.qvecRe()[detIndFT0M + 3], collision.qvecIm()[detIndFT0M + 3], nmode), collision.cent());
          histosQA.fill(HIST("h2_ep2_FT0C_FT0M"), helperEP.GetEventPlane(collision.qvecRe()[detInd + 3], collision.qvecIm()[detInd + 3], nmode), helperEP.GetEventPlane(collision.qvecRe()[detIndFT0M + 3], collision.qvecIm()[detIndFT0M + 3], nmode), collision.cent());

          histosQA.fill(HIST("histEvtPlRes_SigRefAV2"), helperEP.GetResolution(helperEP.GetEventPlane(collision.qvecRe()[detInd + 3], collision.qvecIm()[detInd + 3], nmode), helperEP.GetEventPlane(collision.qvecRe()[refAInd + 3], collision.qvecIm()[refAInd + 3], nmode), nmode), collision.cent());
          histosQA.fill(HIST("histEvtPlRes_SigRefBV2"), helperEP.GetResolution(helperEP.GetEventPlane(collision.qvecRe()[detInd + 3], collision.qvecIm()[detInd + 3], nmode), helperEP.GetEventPlane(collision.qvecRe()[refBInd + 3], collision.qvecIm()[refBInd + 3], nmode), nmode), collision.cent());
          histosQA.fill(HIST("histEvtPlRes_RefARefBV2"), helperEP.GetResolution(helperEP.GetEventPlane(collision.qvecRe()[refAInd + 3], collision.qvecIm()[refAInd + 3], nmode), helperEP.GetEventPlane(collision.qvecRe()[refBInd + 3], collision.qvecIm()[refBInd + 3], nmode), nmode), collision.cent());
        }
      } else if (nmode == cfgNmodB) {
        if (fillQvecQA) {
          histosQA.fill(HIST("histQvecUncorV3"), collision.qvecRe()[detInd], collision.qvecIm()[detInd], collision.cent());
          histosQA.fill(HIST("histQvecRectrV3"), collision.qvecRe()[detInd + 1], collision.qvecIm()[detInd + 1], collision.cent());
          histosQA.fill(HIST("histQvecTwistV3"), collision.qvecRe()[detInd + 2], collision.qvecIm()[detInd + 2], collision.cent());
          histosQA.fill(HIST("histQvecFinalV3"), collision.qvecRe()[detInd + 3], collision.qvecIm()[detInd + 3], collision.cent());
        }

        histosQA.fill(HIST("histEvtPlUncorV3"), helperEP.GetEventPlane(collision.qvecRe()[detInd], collision.qvecIm()[detInd], nmode), collision.cent());
        histosQA.fill(HIST("histEvtPlRectrV3"), helperEP.GetEventPlane(collision.qvecRe()[detInd + 1], collision.qvecIm()[detInd + 1], nmode), collision.cent());
        histosQA.fill(HIST("histEvtPlTwistV3"), helperEP.GetEventPlane(collision.qvecRe()[detInd + 2], collision.qvecIm()[detInd + 2], nmode), collision.cent());
        histosQA.fill(HIST("histEvtPlFinalV3"), helperEP.GetEventPlane(collision.qvecRe()[detInd + 3], collision.qvecIm()[detInd + 3], nmode), collision.cent());

        histosQA.fill(HIST("histEvtPlRes_SigRefAV3"), helperEP.GetResolution(helperEP.GetEventPlane(collision.qvecRe()[detInd + 3], collision.qvecIm()[detInd + 3], nmode), helperEP.GetEventPlane(collision.qvecRe()[refAInd + 3], collision.qvecIm()[refAInd + 3], nmode), nmode), collision.cent());
        histosQA.fill(HIST("histEvtPlRes_SigRefBV3"), helperEP.GetResolution(helperEP.GetEventPlane(collision.qvecRe()[detInd + 3], collision.qvecIm()[detInd + 3], nmode), helperEP.GetEventPlane(collision.qvecRe()[refBInd + 3], collision.qvecIm()[refBInd + 3], nmode), nmode), collision.cent());
        histosQA.fill(HIST("histEvtPlRes_RefARefBV3"), helperEP.GetResolution(helperEP.GetEventPlane(collision.qvecRe()[refAInd + 3], collision.qvecIm()[refAInd + 3], nmode), helperEP.GetEventPlane(collision.qvecRe()[refBInd + 3], collision.qvecIm()[refBInd + 3], nmode), nmode), collision.cent());
      }
    }
  }
  PROCESS_SWITCH(JetChargedV2, processInOutJetV2, "Jet V2 in and out of plane", false);

  void processInOutJetV2MCD(soa::Filtered<soa::Join<aod::JetCollisions, aod::BkgChargedRhos, aod::Qvectors>>::iterator const& collision,
                            soa::Join<aod::ChargedMCDetectorLevelJets, aod::ChargedMCDetectorLevelJetConstituents> const& jets,
                            aod::JetTracks const&)
  {
    if (!applyCollisionCuts(collision)) {
      return;
    }
    for (auto const& jet : jets) {
      if (!jetfindingutilities::isInEtaAcceptance(jet, jetEtaMin, jetEtaMax, trackEtaMin, trackEtaMax)) {
        continue;
      }
      if (!isAcceptedJet<aod::JetTracks>(jet)) {
        continue;
      }
    }
    //=====================< evt pln [n=2->\Psi_2, n=3->\Psi_3] >=====================//
    histosQA.fill(HIST("histCent"), collision.cent());
    //=====================< evt pln [n=2->\Psi_2, n=3->\Psi_3] >=====================//
    int cfgNmodA = 2;
    int cfgNmodB = 3;
    for (uint i = 0; i < epQvec.cfgnMods->size(); i++) {
      int nmode = epQvec.cfgnMods->at(i);
      int detInd = detId * 4 + epQvec.cfgnTotalSystem * 4 * (nmode - 2);
      int refAInd = refAId * 4 + epQvec.cfgnTotalSystem * 4 * (nmode - 2);
      int refBInd = refBId * 4 + epQvec.cfgnTotalSystem * 4 * (nmode - 2);

      if (nmode == cfgNmodA) {
        if (collision.qvecAmp()[detId] > collQvecAmpDetId && collision.qvecAmp()[refAId] > collQvecAmpDetId && collision.qvecAmp()[refBId] > collQvecAmpDetId) {
          if (fillQvecQA) {
            histosQA.fill(HIST("histQvecUncorV2"), collision.qvecRe()[detInd], collision.qvecIm()[detInd], collision.cent());
            histosQA.fill(HIST("histQvecRectrV2"), collision.qvecRe()[detInd + 1], collision.qvecIm()[detInd + 1], collision.cent());
            histosQA.fill(HIST("histQvecTwistV2"), collision.qvecRe()[detInd + 2], collision.qvecIm()[detInd + 2], collision.cent());
            histosQA.fill(HIST("histQvecFinalV2"), collision.qvecRe()[detInd + 3], collision.qvecIm()[detInd + 3], collision.cent());
          }

          histosQA.fill(HIST("histEvtPlUncorV2"), helperEP.GetEventPlane(collision.qvecRe()[detInd], collision.qvecIm()[detInd], nmode), collision.cent());
          histosQA.fill(HIST("histEvtPlRectrV2"), helperEP.GetEventPlane(collision.qvecRe()[detInd + 1], collision.qvecIm()[detInd + 1], nmode), collision.cent());
          histosQA.fill(HIST("histEvtPlTwistV2"), helperEP.GetEventPlane(collision.qvecRe()[detInd + 2], collision.qvecIm()[detInd + 2], nmode), collision.cent());
          histosQA.fill(HIST("histEvtPlFinalV2"), helperEP.GetEventPlane(collision.qvecRe()[detInd + 3], collision.qvecIm()[detInd + 3], nmode), collision.cent());

          histosQA.fill(HIST("histEvtPlRes_SigRefAV2"), helperEP.GetResolution(helperEP.GetEventPlane(collision.qvecRe()[detInd + 3], collision.qvecIm()[detInd + 3], nmode), helperEP.GetEventPlane(collision.qvecRe()[refAInd + 3], collision.qvecIm()[refAInd + 3], nmode), nmode), collision.cent());
          histosQA.fill(HIST("histEvtPlRes_SigRefBV2"), helperEP.GetResolution(helperEP.GetEventPlane(collision.qvecRe()[detInd + 3], collision.qvecIm()[detInd + 3], nmode), helperEP.GetEventPlane(collision.qvecRe()[refBInd + 3], collision.qvecIm()[refBInd + 3], nmode), nmode), collision.cent());
          histosQA.fill(HIST("histEvtPlRes_RefARefBV2"), helperEP.GetResolution(helperEP.GetEventPlane(collision.qvecRe()[refAInd + 3], collision.qvecIm()[refAInd + 3], nmode), helperEP.GetEventPlane(collision.qvecRe()[refBInd + 3], collision.qvecIm()[refBInd + 3], nmode), nmode), collision.cent());
        }
      } else if (nmode == cfgNmodB) {
        if (fillQvecQA) {
          histosQA.fill(HIST("histQvecUncorV3"), collision.qvecRe()[detInd], collision.qvecIm()[detInd], collision.cent());
          histosQA.fill(HIST("histQvecRectrV3"), collision.qvecRe()[detInd + 1], collision.qvecIm()[detInd + 1], collision.cent());
          histosQA.fill(HIST("histQvecTwistV3"), collision.qvecRe()[detInd + 2], collision.qvecIm()[detInd + 2], collision.cent());
          histosQA.fill(HIST("histQvecFinalV3"), collision.qvecRe()[detInd + 3], collision.qvecIm()[detInd + 3], collision.cent());
        }

        histosQA.fill(HIST("histEvtPlUncorV3"), helperEP.GetEventPlane(collision.qvecRe()[detInd], collision.qvecIm()[detInd], nmode), collision.cent());
        histosQA.fill(HIST("histEvtPlRectrV3"), helperEP.GetEventPlane(collision.qvecRe()[detInd + 1], collision.qvecIm()[detInd + 1], nmode), collision.cent());
        histosQA.fill(HIST("histEvtPlTwistV3"), helperEP.GetEventPlane(collision.qvecRe()[detInd + 2], collision.qvecIm()[detInd + 2], nmode), collision.cent());
        histosQA.fill(HIST("histEvtPlFinalV3"), helperEP.GetEventPlane(collision.qvecRe()[detInd + 3], collision.qvecIm()[detInd + 3], nmode), collision.cent());

        histosQA.fill(HIST("histEvtPlRes_SigRefAV3"), helperEP.GetResolution(helperEP.GetEventPlane(collision.qvecRe()[detInd + 3], collision.qvecIm()[detInd + 3], nmode), helperEP.GetEventPlane(collision.qvecRe()[refAInd + 3], collision.qvecIm()[refAInd + 3], nmode), nmode), collision.cent());
        histosQA.fill(HIST("histEvtPlRes_SigRefBV3"), helperEP.GetResolution(helperEP.GetEventPlane(collision.qvecRe()[detInd + 3], collision.qvecIm()[detInd + 3], nmode), helperEP.GetEventPlane(collision.qvecRe()[refBInd + 3], collision.qvecIm()[refBInd + 3], nmode), nmode), collision.cent());
        histosQA.fill(HIST("histEvtPlRes_RefARefBV3"), helperEP.GetResolution(helperEP.GetEventPlane(collision.qvecRe()[refAInd + 3], collision.qvecIm()[refAInd + 3], nmode), helperEP.GetEventPlane(collision.qvecRe()[refBInd + 3], collision.qvecIm()[refBInd + 3], nmode), nmode), collision.cent());
      }
    }
  }
  PROCESS_SWITCH(JetChargedV2, processInOutJetV2MCD, "Jet V2 in and out of plane MCD", false);

  void processSigmaPtData(soa::Filtered<soa::Join<aod::JetCollisions, aod::BkgChargedRhos, aod::Qvectors>>::iterator const& collision,
                          soa::Join<aod::ChargedJets, aod::ChargedJetConstituents> const& jets,
                          aod::JetTracks const& tracks)
  {
    if (!applyCollisionCuts(collision)) {
      return;
    }

    float centrality = -1.0;
    switch (centralityMode) {
      case 1:
        centrality = collision.centFT0M();
        break;
      case 2:
        centrality = collision.centFT0A();
        break;
      default:
        centrality = collision.centFT0C();
        break;
    }
    for (auto const& jet : jets) {
      if (!jetfindingutilities::isInEtaAcceptance(jet, jetEtaMin, jetEtaMax, trackEtaMin, trackEtaMax)) {
        continue;
      }
      if (!isAcceptedJet<aod::JetTracks>(jet)) {
        continue;
      }
      fillJetAreaSubHistograms(jet, centrality, collision.rho());
    }

    double leadingJetPt = -1;
    double leadingJetPhi = -1;
    double leadingJetEta = -1;
    double leadingJetR = -1;
    fillLeadingJetQA(jets, leadingJetPt, leadingJetPhi, leadingJetEta, leadingJetR);

    int nTrk = 0;
    getNtrk(tracks, jets, nTrk, evtnum, leadingJetEta);
    if (nTrk <= 0) {
      registry.fill(HIST("h_collisions"), 4.5);
      return; // otherwise the fit histogram below would be created with 0 bins
    }
    hPtsumSumptFit = new TH1F("h_ptsum_sumpt_fit", "h_ptsum_sumpt fit use", TMath::CeilNint(std::sqrt(nTrk)), 0., o2::constants::math::TwoPI);

    fillNtrkCheck(tracks, jets, hPtsumSumptFit, leadingJetEta);

    double ep2 = 0.;
    double ep3 = 0.;
    int cfgNmodA = 2;
    int cfgNmodB = 3;
    // In-plane / out-of-plane windows, set by inPlaneMaxDeg / outPlaneMaxDeg (defaults 45 / 135 deg,
    // i.e. the usual definition [0, pi/4) U [3pi/4, pi) in-plane and [pi/4, 3pi/4) out-of-plane for
    // |Delta phi| folded into [0, pi]).  Use 60 / 120 for the 60-degree definition.
    for (uint i = 0; i < epQvec.cfgnMods->size(); i++) {
      int nmode = epQvec.cfgnMods->at(i);
      int detInd = detId * 4 + epQvec.cfgnTotalSystem * 4 * (nmode - 2);

      if (nmode == cfgNmodA) {
        if (collision.qvecAmp()[detId] > collQvecAmpDetId) {
          ep2 = helperEP.GetEventPlane(collision.qvecRe()[detInd + 3], collision.qvecIm()[detInd + 3], nmode);
        }
      } else if (nmode == cfgNmodB) {
        if (collision.qvecAmp()[detId] > collQvecAmpDetId) {
          ep3 = helperEP.GetEventPlane(collision.qvecRe()[detInd + 3], collision.qvecIm()[detInd + 3], nmode);
        }
      }
    }

    const char* fitFunctionV2v3 = "[0] * (1. + 2. * ([1] * std::cos(2. * (x - [2])) + [3] * std::cos(3. * (x - [4]))))";
    fFitModulationV2v3 = new TF1("fit_kV3", fitFunctionV2v3, -1, o2::constants::math::TwoPI + 1);
    //=========================< set parameter >=========================//
    fFitModulationV2v3->SetParameter(0, 1.);
    fFitModulationV2v3->SetParameter(1, 0.01);
    fFitModulationV2v3->SetParameter(3, 0.01);

    if (ep2 < 0) {
      double ep2fix = RecoDecay::constrainAngle(ep2);
      fFitModulationV2v3->FixParameter(2, ep2fix);
    } else {
      fFitModulationV2v3->FixParameter(2, ep2);
    }
    if (ep3 < 0) {
      double ep3fix = RecoDecay::constrainAngle(ep3);
      fFitModulationV2v3->FixParameter(4, ep3fix);
    } else {
      fFitModulationV2v3->FixParameter(4, ep3);
    }

    hPtsumSumptFit->Fit(fFitModulationV2v3, "Q", "ep", 0, o2::constants::math::TwoPI);

    // double temppara[5];
    std::array<double, 5> temppara{};
    temppara[0] = fFitModulationV2v3->GetParameter(0);
    temppara[1] = fFitModulationV2v3->GetParameter(1);
    temppara[2] = fFitModulationV2v3->GetParameter(2);
    temppara[3] = fFitModulationV2v3->GetParameter(3);
    temppara[4] = fFitModulationV2v3->GetParameter(4);

    registry.fill(HIST("h_fitparaRho_evtnum"), evtnum, temppara[0]);
    registry.fill(HIST("h_fitparaPsi2_evtnum"), evtnum, temppara[2]);
    registry.fill(HIST("h_fitparaPsi3_evtnum"), evtnum, temppara[4]);
    registry.fill(HIST("h_v2obs_centrality"), centrality, temppara[1]);
    registry.fill(HIST("h_v3obs_centrality"), centrality, temppara[3]);
    registry.fill(HIST("h_evtnum_centrlity"), evtnum, centrality);

    if (leadingJetPt > 0) { // event-level rho profiles, one entry per event
      const double integralLeadJet = getRhoLocalIntegral(fFitModulationV2v3, leadingJetPhi, selectedJetsRadius, rhoFitRangeMargin);
      const double rholocalLeadJet = integralLeadJet > 0 ? collision.rho() / (2 * selectedJetsRadius * temppara[0]) * integralLeadJet : collision.rho();
      registry.fill(HIST("h2_averagerho_leadJetPt"), leadingJetPt, collision.rho(), 1.0);
      registry.fill(HIST("h2_rholocalAtLeadJet_leadJetPt"), leadingJetPt, rholocalLeadJet, 1.0);
      registry.fill(HIST("h3_centrality_leadJetPt_rho"), centrality, leadingJetPt, collision.rho(), 1.0);
    }

    const int numOfFreePara = 3; // psi2/psi3 are fixed with FixParameter -> [0], [1], [3] are free
    int nBinsUsed = 0;
    double chi2 = 0.;
    for (int i = 0; i < hPtsumSumptFit->GetXaxis()->GetNbins(); i++) {
      if (hPtsumSumptFit->GetBinContent(i + 1) <= 0.) {
        continue; // empty bins do not enter the chi2 and must not count in the dof
      }
      nBinsUsed++;
      chi2 += std::pow((hPtsumSumptFit->GetBinContent(i + 1) - fFitModulationV2v3->Eval(hPtsumSumptFit->GetXaxis()->GetBinCenter(1 + i))), 2) / hPtsumSumptFit->GetBinContent(i + 1);
    }
    const int nDF = nBinsUsed - numOfFreePara; // number of fitted points minus the free parameters

    int evtCentAreaMin = 0;
    int evtCentAreaMax = 5;
    int evtMidAreaMin = 30;
    int evtMidAreaMax = 50;

    if (nDF > 0 && cfgChkFitQuality) {
      const double chiSqr = chi2;
      const double cDF = 1. - chiSquareCDF(nDF, chiSqr);
      registry.fill(HIST("h_PvalueCDF_CombinFit"), cDF);
      registry.fill(HIST("h2_PvalueCDFCent_CombinFit"), centrality, cDF);
      registry.fill(HIST("h2_Chi2Cent_CombinFit"), centrality, chiSqr / static_cast<float>(nDF));
      registry.fill(HIST("h2_PChi2_CombinFit"), cDF, chiSqr / static_cast<float>(nDF));
      if (centrality >= evtCentAreaMin && centrality <= evtCentAreaMax) {
        registry.fill(HIST("h2_PChi2_CombinFitA"), cDF, chiSqr / static_cast<float>(nDF));
      } else if (centrality >= evtMidAreaMin && centrality <= evtMidAreaMax) {
        registry.fill(HIST("h2_PChi2_CombinFitB"), cDF, chiSqr / static_cast<float>(nDF));
      }
    }

    for (uint i = 0; i < epQvec.cfgnMods->size(); i++) {
      int nmode = epQvec.cfgnMods->at(i);
      int detInd = detId * 4 + epQvec.cfgnTotalSystem * 4 * (nmode - 2);
      const int detIdFT0M = 2; // fixed ordering of the q-vector table: FT0C=0, FT0A=1, FT0M=2, FV0A=3, TPCpos=4 ...
      int detIndFT0M = detIdFT0M * 4 + epQvec.cfgnTotalSystem * 4 * (nmode - 2);
      int bumpLow = 75;
      int bumpUp = 125;

      bool hasBumpJet = false;
      for (auto const& jet : jets) {
        if (!jetfindingutilities::isInEtaAcceptance(jet, jetEtaMin, jetEtaMax, trackEtaMin, trackEtaMax)) {
          continue;
        }
        if (!isAcceptedJet<aod::JetTracks>(jet)) {
          continue;
        }
        if (jet.r() != round(selectedJetsRadius * 100.0f)) {
          continue;
        }
        if (jet.pt() > bumpLow && jet.pt() < bumpUp) {
          hasBumpJet = true;
        }
      }
      if (hasBumpJet && nmode == cfgNmodA) {
        if (collision.qvecAmp()[detId] >= collQvecAmpDetId) {
          histosQA.fill(HIST("h2_ep2_FT0C_FT0M_bumpRegion"), helperEP.GetEventPlane(collision.qvecRe()[detInd + 3], collision.qvecIm()[detInd + 3], nmode), helperEP.GetEventPlane(collision.qvecRe()[detIndFT0M + 3], collision.qvecIm()[detIndFT0M + 3], nmode), collision.cent());
        }
      }

      for (auto const& jet : jets) {
        if (!jetfindingutilities::isInEtaAcceptance(jet, jetEtaMin, jetEtaMax, trackEtaMin, trackEtaMax)) {
          continue;
        }
        if (!isAcceptedJet<aod::JetTracks>(jet)) {
          continue;
        }
        if (jet.r() != round(selectedJetsRadius * 100.0f)) {
          continue;
        }
        double integralValue = getRhoLocalIntegral(fFitModulationV2v3, jet.phi(), selectedJetsRadius, rhoFitRangeMargin);

        double rholocal = 0.0;
        if (integralValue <= 0) {
          rholocal = collision.rho();
          registry.fill(HIST("h_jet_pt_badRhoLocal"), jet.pt(), 1.0);
          registry.fill(HIST("h_jet_phi_badRhoLocal"), jet.phi(), 1.0);
          registry.fill(HIST("h_jet_eta_badRhoLocal"), jet.eta(), 1.0);
          registry.fill(HIST("h_good_bad_ugly"), 1.5);
          // LOGF(info, "integral rho_local got 0, checking jet info: pT=%.1f, eta=%.1f, phi=%.1f, integralValue=%.1f", jet.pt(), jet.eta(), jet.phi(), integralValue);
        } else {
          // integralValue = fFitModulationV2v3->Integral(phi - selectedJetsRadius, phi + selectedJetsRadius);
          rholocal = collision.rho() / (2 * selectedJetsRadius * temppara[0]) * integralValue;
          registry.fill(HIST("h_good_bad_ugly"), 0.5);
        }
        registry.fill(HIST("h_good_bad_ugly"), 2.5);

        if (nmode == cfgNmodA) {
          double phiMinusPsi2 = 0.0;
          if (collision.qvecAmp()[detId] < collQvecAmpDetId) {
            continue;
          }
          // phiMinusPsi2 = jet.phi() - ep2;
          phiMinusPsi2 = RecoDecay::constrainAngle(jet.phi() - ep2, 0.0f);
          // folded |Delta phi| in [0, pi], only used by the checkAbsDeltaPhi cross-check
          float absDelta = std::abs(RecoDecay::constrainAngle(jet.phi() - ep2, -o2::constants::math::PI));
          registry.fill(HIST("h2_rholocal_cent"), centrality, rholocal, 1.0);
          registry.fill(HIST("h2_averagerho_cent"), centrality, collision.rho(), 1.0);
          registry.fill(HIST("h2_centrality_pT"), jet.pt(), centrality, 1.0);
          registry.fill(HIST("h2_phi_rholocal"), phiMinusPsi2, rholocal, 1.0);
          registry.fill(HIST("h2_rholocal_pt"), jet.pt(), rholocal, 1.0);
          registry.fill(HIST("h2_rholocal_raw_pt"), jet.pt() - rholocal * jet.area(), rholocal, 1.0);
          registry.fill(HIST("h2_averagerho_pt"), jet.pt(), collision.rho(), 1.0);
          registry.fill(HIST("h2_averagerho_raw_pt"), jet.pt() - collision.rho() * jet.area(), collision.rho(), 1.0);

          if (checkAbsDeltaPhi) {
            int lowPtCut = 20;
            int mediumPtCut = 40;
            int highPtCut = 70;
            int highPtCutEnd = 100;
            registry.fill(HIST("h2_phi_rholocal_absDelta"), absDelta, rholocal, 1.0);
            registry.fill(HIST("h2_phi_averagerho_absDelta"), absDelta, collision.rho(), 1.0);
            if (jet.pt() >= lowPtCut && jet.pt() < mediumPtCut) {
              registry.fill(HIST("h2_phi_rholocal_absDelta_low"), absDelta, rholocal, 1.0);
            } else if (jet.pt() >= mediumPtCut && jet.pt() < highPtCut) {
              registry.fill(HIST("h2_phi_rholocal_absDelta_medium"), absDelta, rholocal, 1.0);
            } else if (jet.pt() >= highPtCut && jet.pt() < highPtCutEnd) {
              registry.fill(HIST("h2_phi_rholocal_absDelta_high"), absDelta, rholocal, 1.0);
            }
          }
          registry.fill(HIST("h_jet_pt_inclusive_v2"), jet.pt() - (collision.rho() * jet.area()), 1.0);
          registry.fill(HIST("h_jet_pt_inclusive_v2_rho"), jet.pt() - (rholocal * jet.area()), 1.0);
          if (fillTHnSparse && sparseSubsample > 0 && (jet.globalIndex() % sparseSubsample) == 0) {
            // pT of the leading constituent, used instead of the jet phi because the jet phi is
            // already available in the 2D histograms
            double leadConstPt = 0.;
            for (const auto& constituent : jet.tracks_as<aod::JetTracks>()) {
              if (constituent.pt() > leadConstPt) {
                leadConstPt = constituent.pt();
              }
            }
            const std::array<double, 6> qaJet = {jet.pt(), jet.eta(), jet.phi(), jet.area(), static_cast<double>(jet.tracksIds().size()), centrality};
            hJetQA->Fill(qaJet.data(), 1.0);
            // the jet pT stored in the two analysis sparses is the background-subtracted one; the
            // raw pT and both background densities of the same jet are in hRhoQA
            const double ptCorrMedian = jet.pt() - collision.rho() * jet.area();
            const double ptCorrLocal = jet.pt() - rholocal * jet.area();
            const std::array<double, 3> rhoMedianData = {centrality, ptCorrMedian, phiMinusPsi2};
            hRhoMedian->Fill(rhoMedianData.data(), 1.0);
            const std::array<double, 3> rhoLocalData = {centrality, ptCorrLocal, phiMinusPsi2};
            hRhoLocal->Fill(rhoLocalData.data(), 1.0);
            // both densities of the same jet, for the rho QA plots
            const std::array<double, 7> rhoQAData = {centrality, jet.pt(), collision.rho(), rholocal, phiMinusPsi2, leadConstPt, jet.area()};
            hRhoQA->Fill(rhoQAData.data(), 1.0);
          }

          if (jet.pt() > bumpLow && jet.pt() < bumpUp) {
            histosQA.fill(HIST("h2_ep2_FT0C_FT0M_bumpRegion"), helperEP.GetEventPlane(collision.qvecRe()[detInd + 3], collision.qvecIm()[detInd + 3], nmode), helperEP.GetEventPlane(collision.qvecRe()[detIndFT0M + 3], collision.qvecIm()[detIndFT0M + 3], nmode), collision.cent());
          }

          int lowPtCut = 20;
          int mediumPtCut = 40;
          int highPtCut = 70;
          int highPtCutEnd = 100;
          if (isInPlane(phiMinusPsi2)) {
            registry.fill(HIST("h_jet_pt_in_plane_v2"), jet.pt() - (collision.rho() * jet.area()), 1.0);
            registry.fill(HIST("h2_centrality_jet_pt_in_plane_v2"), centrality, jet.pt() - (collision.rho() * jet.area()), 1.0);
            registry.fill(HIST("h_jet_pt_in_plane_v2_rho"), jet.pt() - (rholocal * jet.area()), 1.0);
            registry.fill(HIST("h2_centrality_jet_pt_in_plane_v2_rho"), centrality, jet.pt() - (rholocal * jet.area()), 1.0);

            if (jet.pt() >= lowPtCut && jet.pt() < mediumPtCut) {
              registry.fill(HIST("h2_phi_rholocal_Delta_low_inplane"), phiMinusPsi2, rholocal, 1.0);
            } else if (jet.pt() >= mediumPtCut && jet.pt() < highPtCut) {
              registry.fill(HIST("h2_phi_rholocal_Delta_medium_inplane"), phiMinusPsi2, rholocal, 1.0);
            } else if (jet.pt() >= highPtCut && jet.pt() < highPtCutEnd) {
              registry.fill(HIST("h2_phi_rholocal_Delta_high_inplane"), phiMinusPsi2, rholocal, 1.0);
            }

            registry.fill(HIST("h2_averagerho_pt_inplane"), jet.pt(), collision.rho(), 1.0);
            registry.fill(HIST("h2_rholocal_pt_inplane"), jet.pt(), rholocal, 1.0);
            registry.fill(HIST("h2_rho_cent_median_in"), centrality, collision.rho(), 1.0);
            registry.fill(HIST("h2_rho_cent_local_in"), centrality, rholocal, 1.0);
          } else {
            registry.fill(HIST("h_jet_pt_out_of_plane_v2"), jet.pt() - (collision.rho() * jet.area()), 1.0);
            registry.fill(HIST("h2_centrality_jet_pt_out_of_plane_v2"), centrality, jet.pt() - (collision.rho() * jet.area()), 1.0);

            registry.fill(HIST("h_jet_pt_out_of_plane_v2_rho"), jet.pt() - (rholocal * jet.area()), 1.0);
            registry.fill(HIST("h2_centrality_jet_pt_out_of_plane_v2_rho"), centrality, jet.pt() - (rholocal * jet.area()), 1.0);

            if (jet.pt() >= lowPtCut && jet.pt() < mediumPtCut) {
              registry.fill(HIST("h2_phi_rholocal_Delta_low_outplane"), phiMinusPsi2, rholocal, 1.0);
            } else if (jet.pt() >= mediumPtCut && jet.pt() < highPtCut) {
              registry.fill(HIST("h2_phi_rholocal_Delta_medium_outplane"), phiMinusPsi2, rholocal, 1.0);
            } else if (jet.pt() >= highPtCut && jet.pt() < highPtCutEnd) {
              registry.fill(HIST("h2_phi_rholocal_Delta_high_outplane"), phiMinusPsi2, rholocal, 1.0);
            }

            registry.fill(HIST("h2_averagerho_pt_outplane"), jet.pt(), collision.rho(), 1.0);
            registry.fill(HIST("h2_rholocal_pt_outplane"), jet.pt(), rholocal, 1.0);
            registry.fill(HIST("h2_rho_cent_median_out"), centrality, collision.rho(), 1.0);
            registry.fill(HIST("h2_rho_cent_local_out"), centrality, rholocal, 1.0);
          }
          if (checkAbsDeltaPhi) {
            if (isInPlane(absDelta)) {
              registry.fill(HIST("h_jet_pt_in_plane_v2_abs"), jet.pt() - (collision.rho() * jet.area()), 1.0);
              registry.fill(HIST("h_jet_pt_in_plane_v2_rho_abs"), jet.pt() - (rholocal * jet.area()), 1.0);
            } else {
              registry.fill(HIST("h_jet_pt_out_of_plane_v2_abs"), jet.pt() - (collision.rho() * jet.area()), 1.0);
              registry.fill(HIST("h_jet_pt_out_of_plane_v2_rho_abs"), jet.pt() - (rholocal * jet.area()), 1.0);
            }
          }
        } else if (nmode == cfgNmodB) {
          double phiMinusPsi3 = 0.0;
          if (collision.qvecAmp()[detId] < collQvecAmpDetId) {
            continue;
          }
          ep3 = helperEP.GetEventPlane(collision.qvecRe()[detInd], collision.qvecIm()[detInd], nmode);
          phiMinusPsi3 = RecoDecay::constrainAngle(jet.phi() - ep3, -o2::constants::math::PI);
          float absDelta3 = std::abs(phiMinusPsi3);

          if (isInPlane(absDelta3)) {
            registry.fill(HIST("h_jet_pt_in_plane_v3"), jet.pt() - (collision.rho() * jet.area()), 1.0);
            registry.fill(HIST("h_jet_pt_in_plane_v3_rho"), jet.pt() - (rholocal * jet.area()), 1.0);
          } else {
            registry.fill(HIST("h_jet_pt_out_of_plane_v3"), jet.pt() - (collision.rho() * jet.area()), 1.0);
            registry.fill(HIST("h_jet_pt_out_of_plane_v3_rho"), jet.pt() - (rholocal * jet.area()), 1.0);
          }
        }
      }
    }
    // RCpT
    for (uint i = 0; i < epQvec.cfgnMods->size(); i++) {
      float randomConeEta = randomNumber.Uniform(trackEtaMin + randomConeR, trackEtaMax - randomConeR);
      float randomConePhi = randomNumber.Uniform(0.0, o2::constants::math::TwoPI);
      float randomConePt = 0;
      double integralValueRC = 0.0;
      double rholocalRC = 0.0;
      integralValueRC = getRhoLocalIntegral(fFitModulationV2v3, randomConePhi, randomConeR, rhoFitRangeMargin);
      rholocalRC = collision.rho() / (2 * randomConeR * temppara[0]) * integralValueRC;

      int nmode = epQvec.cfgnMods->at(i);
      if (nmode == cfgNmodA) {
        double rcPhiPsi2 = 0.0;
        float absRcPhiPsi2 = 0.0;
        rcPhiPsi2 = RecoDecay::constrainAngle(randomConePhi - ep2, 0.0);
        // folded |Delta phi| in [0, pi], only used by the checkAbsDeltaPhi cross-check
        absRcPhiPsi2 = std::abs(RecoDecay::constrainAngle(randomConePhi - ep2, -o2::constants::math::PI));

        for (auto const& track : tracks) {
          if (jetderiveddatautilities::selectTrack(track, trackSelection)) {
            float dPhi = RecoDecay::constrainAngle(track.phi() - randomConePhi, -o2::constants::math::PI);
            float dEta = track.eta() - randomConeEta;
            if (std::sqrt(dEta * dEta + dPhi * dPhi) < randomConeR) {
              randomConePt += track.pt();
            }
          }
        }
        if (fillFluctH3) {
          registry.fill(HIST("h3_centrality_deltapT_RandomCornPhi_localrhovsphi"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * rholocalRC, rcPhiPsi2, 1.0);
        }

        if (isInPlane(rcPhiPsi2)) {
          registry.fill(HIST("h2_centrality_deltapT_RandomCornPhi_localrhovsphi_in"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * rholocalRC, 1.0);
        } else {
          registry.fill(HIST("h2_centrality_deltapT_RandomCornPhi_localrhovsphi_out"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * rholocalRC, 1.0);
        }
        if (checkAbsDeltaPhi) {
          if (isInPlane(absRcPhiPsi2)) {
            registry.fill(HIST("h2_centrality_deltapT_RandomCornPhi_localrhovsphi_in_abs"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * rholocalRC, 1.0);
          } else {
            registry.fill(HIST("h2_centrality_deltapT_RandomCornPhi_localrhovsphi_out_abs"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * rholocalRC, 1.0);
          }
        }

        // removing the leading jet from the random cone
        if (jets.size() > 0) { // if there are no jets in the acceptance (from the jetfinder cuts) then there can be no leading jet
          float dPhiLeadingJet = RecoDecay::constrainAngle(leadingJetPhi - randomConePhi, -o2::constants::math::PI);
          float dEtaLeadingJet = leadingJetEta - randomConeEta;

          bool jetWasInCone = false;
          while ((randomConeLeadJetDeltaR <= 0 && (std::sqrt(dEtaLeadingJet * dEtaLeadingJet + dPhiLeadingJet * dPhiLeadingJet) < leadingJetR + randomConeR)) || (randomConeLeadJetDeltaR > 0 && (std::sqrt(dEtaLeadingJet * dEtaLeadingJet + dPhiLeadingJet * dPhiLeadingJet) < randomConeLeadJetDeltaR))) {
            jetWasInCone = true;
            randomConeEta = randomNumber.Uniform(trackEtaMin + randomConeR, trackEtaMax - randomConeR);
            randomConePhi = randomNumber.Uniform(0.0, o2::constants::math::TwoPI);
            dPhiLeadingJet = RecoDecay::constrainAngle(leadingJetPhi - randomConePhi, -o2::constants::math::PI);
            dEtaLeadingJet = leadingJetEta - randomConeEta;
          }
          if (jetWasInCone) {
            randomConePt = 0.0;
            integralValueRC = getRhoLocalIntegral(fFitModulationV2v3, randomConePhi, randomConeR, rhoFitRangeMargin);
            rholocalRC = collision.rho() / (2 * randomConeR * temppara[0]) * integralValueRC;
            rcPhiPsi2 = RecoDecay::constrainAngle(randomConePhi - ep2, 0.0);
            absRcPhiPsi2 = std::abs(RecoDecay::constrainAngle(randomConePhi - ep2, -o2::constants::math::PI));

            for (auto const& track : tracks) {
              if (jetderiveddatautilities::selectTrack(track, trackSelection)) { // if track selection is uniformTrack, dcaXY and dcaZ cuts need to be added as they aren't in the selection so that they can be studied here
                float dPhi = RecoDecay::constrainAngle(track.phi() - randomConePhi, -o2::constants::math::PI);
                float dEta = track.eta() - randomConeEta;
                if (std::sqrt(dEta * dEta + dPhi * dPhi) < randomConeR) {
                  randomConePt += track.pt();
                }
              }
            }
          }
        }
        if (fillFluctH3) {
          registry.fill(HIST("h3_centrality_deltapT_RandomCornPhi_localrhovsphiwithoutleadingjet"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * rholocalRC, rcPhiPsi2, 1.0);
          registry.fill(HIST("h3_centrality_deltapT_RandomCornPhi_rhorandomconewithoutleadingjet"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * collision.rho(), rcPhiPsi2, 1.0);
        }
        registry.fill(HIST("h2_centrality_deltapT_RandomCornPhi_localrhovsphiwithoutleadingjet"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * rholocalRC, 1.0);
        registry.fill(HIST("h2_centrality_deltapT_RandomCornPhi_rhorandomconewithoutleadingjet"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * collision.rho(), 1.0);
        if (isInPlane(rcPhiPsi2)) {
          registry.fill(HIST("h2_centrality_deltapT_RandomCornPhi_localrhovsphiwithoutleadingjet_in"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * rholocalRC, 1.0);
          registry.fill(HIST("h2_centrality_deltapT_RandomCornPhi_rhorandomconewithoutleadingjet_in"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * collision.rho(), 1.0);
        } else {
          registry.fill(HIST("h2_centrality_deltapT_RandomCornPhi_localrhovsphiwithoutleadingjet_out"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * rholocalRC, 1.0);
          registry.fill(HIST("h2_centrality_deltapT_RandomCornPhi_rhorandomconewithoutleadingjet_out"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * collision.rho(), 1.0);
        }
        if (fillTHnSparse && sparseSubsample > 0 && (collision.globalIndex() % sparseSubsample) == 0) {
          // both background-density definitions, kept in two independent sparses: the unfolding and
          // the raw checks use the local and the event-averaged one
          const std::array<double, 3> qaFluctWo = {centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * rholocalRC,
                                                   std::fabs(rcPhiPsi2)};
          hFluctQAwoLeadingJet->Fill(qaFluctWo.data(), 1.0);
          const std::array<double, 3> qaFluctWoMedian = {centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * collision.rho(),
                                                         std::fabs(rcPhiPsi2)};
          hFluctQAwoLeadingJetMedian->Fill(qaFluctWoMedian.data(), 1.0);
        }
        if (checkAbsDeltaPhi) {
          if (isInPlane(absRcPhiPsi2)) {
            registry.fill(HIST("h2_centrality_deltapT_RandomCornPhi_localrhovsphiwithoutleadingjet_in_abs"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * rholocalRC, 1.0);
            registry.fill(HIST("h2_centrality_deltapT_RandomCornPhi_rhorandomconewithoutleadingjet_in_abs"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * collision.rho(), 1.0);
          } else {
            registry.fill(HIST("h2_centrality_deltapT_RandomCornPhi_localrhovsphiwithoutleadingjet_out_abs"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * rholocalRC, 1.0);
            registry.fill(HIST("h2_centrality_deltapT_RandomCornPhi_rhorandomconewithoutleadingjet_out_abs"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * collision.rho(), 1.0);
          }
        }
      } else if (nmode == cfgNmodB) {
        continue;
      }
    }
    delete hPtsumSumptFit;
    delete fFitModulationV2v3;
    evtnum += 1;
  }
  PROCESS_SWITCH(JetChargedV2, processSigmaPtData, "Sigma pT and bkg as fcn of phi", false);

  void processSigmaPtMCD(soa::Filtered<aod::JetCollisions>::iterator const& collision,
                         soa::Join<aod::ChargedMCDetectorLevelJets, aod::ChargedMCDetectorLevelJetConstituents> const& jets,
                         aod::JetTracks const&)
  {
    if (!applyCollisionCuts(collision)) {
      return;
    }

    float centrality = -1.0;
    switch (centralityMode) {
      case 1:
        centrality = collision.centFT0M();
        break;
      case 2:
        centrality = collision.centFT0A();
        break;
      default:
        centrality = collision.centFT0C();
        break;
    }

    for (auto const& jet : jets) {
      if (!jetfindingutilities::isInEtaAcceptance(jet, jetEtaMin, jetEtaMax, trackEtaMin, trackEtaMax)) {
        continue;
      }
      if (!isAcceptedJet<aod::JetTracks>(jet)) {
        continue;
      }
      fillJetSpectraHistograms(jet, centrality);
    }
  }
  PROCESS_SWITCH(JetChargedV2, processSigmaPtMCD, "jet spectra for MCD", false);

  void processSigmaPtAreaSubMCD(soa::Filtered<soa::Join<aod::JetCollisions, aod::BkgChargedRhos, aod::Qvectors>>::iterator const& collision,
                                soa::Join<aod::ChargedMCDetectorLevelJets, aod::ChargedMCDetectorLevelJetConstituents> const& jets,
                                aod::JetTracks const& tracks)
  {
    if (!applyCollisionCuts(collision)) {
      return;
    }

    float centrality = -1.0;
    switch (centralityMode) {
      case 1:
        centrality = collision.centFT0M();
        break;
      case 2:
        centrality = collision.centFT0A();
        break;
      default:
        centrality = collision.centFT0C();
        break;
    }

    for (auto const& jet : jets) {
      if (!jetfindingutilities::isInEtaAcceptance(jet, jetEtaMin, jetEtaMax, trackEtaMin, trackEtaMax)) {
        continue;
      }
      if (!isAcceptedJet<aod::JetTracks>(jet)) {
        continue;
      }
    }

    double leadingJetPt = -1;
    double leadingJetPhi = -1;
    double leadingJetEta = -1;
    double leadingJetR = -1;
    fillLeadingJetQA(jets, leadingJetPt, leadingJetPhi, leadingJetEta, leadingJetR);

    int nTrk = 0;
    getNtrk(tracks, jets, nTrk, evtnum, leadingJetEta);
    if (nTrk <= 0) {
      return;
    }
    hPtsumSumptFit = new TH1F("h_ptsum_sumpt_fit", "h_ptsum_sumpt fit use", TMath::CeilNint(std::sqrt(nTrk)), 0., o2::constants::math::TwoPI);

    fillNtrkCheck(tracks, jets, hPtsumSumptFit, leadingJetEta);

    double ep2 = 0.;
    double ep3 = 0.;
    int cfgNmodA = 2;
    int cfgNmodB = 3;
    for (uint i = 0; i < epQvec.cfgnMods->size(); i++) {
      int nmode = epQvec.cfgnMods->at(i);
      int detInd = detId * 4 + epQvec.cfgnTotalSystem * 4 * (nmode - 2);
      if (nmode == cfgNmodA) {
        if (collision.qvecAmp()[detId] > collQvecAmpDetId) {
          ep2 = helperEP.GetEventPlane(collision.qvecRe()[detInd + 3], collision.qvecIm()[detInd + 3], nmode);
        }
      } else if (nmode == cfgNmodB) {
        if (collision.qvecAmp()[detId] > collQvecAmpDetId) {
          ep3 = helperEP.GetEventPlane(collision.qvecRe()[detInd + 3], collision.qvecIm()[detInd + 3], nmode);
        }
      }
    }

    const char* fitFunctionV2v3 = "[0] * (1. + 2. * ([1] * std::cos(2. * (x - [2])) + [3] * std::cos(3. * (x - [4]))))";
    fFitModulationV2v3 = new TF1("fit_kV3", fitFunctionV2v3, 0, o2::constants::math::TwoPI);
    //=========================< set parameter >=========================//
    fFitModulationV2v3->SetParameter(0, 1.);
    fFitModulationV2v3->SetParameter(1, 0.01);
    fFitModulationV2v3->SetParameter(3, 0.01);

    double ep2fix = 0.;
    double ep3fix = 0.;

    if (ep2 < 0) {
      ep2fix = RecoDecay::constrainAngle(ep2);
      fFitModulationV2v3->FixParameter(2, ep2fix);
    } else {
      fFitModulationV2v3->FixParameter(2, ep2);
    }
    if (ep3 < 0) {
      ep3fix = RecoDecay::constrainAngle(ep3);
      fFitModulationV2v3->FixParameter(4, ep3fix);
    } else {
      fFitModulationV2v3->FixParameter(4, ep3);
    }

    hPtsumSumptFit->Fit(fFitModulationV2v3, "Q", "ep", 0, o2::constants::math::TwoPI);

    // double temppara[5];
    std::array<double, 5> temppara{};
    temppara[0] = fFitModulationV2v3->GetParameter(0);
    temppara[1] = fFitModulationV2v3->GetParameter(1);
    temppara[2] = fFitModulationV2v3->GetParameter(2);
    temppara[3] = fFitModulationV2v3->GetParameter(3);
    temppara[4] = fFitModulationV2v3->GetParameter(4);

    registry.fill(HIST("h_fitparaRho_evtnum"), evtnum, temppara[0]);
    registry.fill(HIST("h_fitparaPsi2_evtnum"), evtnum, temppara[2]);
    registry.fill(HIST("h_fitparaPsi3_evtnum"), evtnum, temppara[4]);
    registry.fill(HIST("h_v2obs_centrality"), centrality, temppara[1]);
    registry.fill(HIST("h_v3obs_centrality"), centrality, temppara[3]);
    registry.fill(HIST("h_evtnum_centrlity"), evtnum, centrality);

    const int numOfFreePara = 3; // psi2/psi3 are fixed with FixParameter -> [0], [1], [3] are free
    int nBinsUsed = 0;
    double chi2 = 0.;
    for (int i = 0; i < hPtsumSumptFit->GetXaxis()->GetNbins(); i++) {
      if (hPtsumSumptFit->GetBinContent(i + 1) <= 0.) {
        continue; // empty bins do not enter the chi2 and must not count in the dof
      }
      nBinsUsed++;
      chi2 += std::pow((hPtsumSumptFit->GetBinContent(i + 1) - fFitModulationV2v3->Eval(hPtsumSumptFit->GetXaxis()->GetBinCenter(1 + i))), 2) / hPtsumSumptFit->GetBinContent(i + 1);
    }
    const int nDF = nBinsUsed - numOfFreePara; // number of fitted points minus the free parameters

    int evtCentAreaMin = 0;
    int evtCentAreaMax = 5;
    int evtMidAreaMin = 30;
    int evtMidAreaMax = 50;

    if (nDF > 0 && cfgChkFitQuality) {
      const double chiSqr = chi2;
      const double cDF = 1. - chiSquareCDF(nDF, chiSqr);
      registry.fill(HIST("h_PvalueCDF_CombinFit"), cDF);
      registry.fill(HIST("h2_PvalueCDFCent_CombinFit"), centrality, cDF);
      registry.fill(HIST("h2_Chi2Cent_CombinFit"), centrality, chiSqr / static_cast<float>(nDF));
      registry.fill(HIST("h2_PChi2_CombinFit"), cDF, chiSqr / static_cast<float>(nDF));
      if (centrality >= evtCentAreaMin && centrality <= evtCentAreaMax) {
        registry.fill(HIST("h2_PChi2_CombinFitA"), cDF, chiSqr / static_cast<float>(nDF));
      } else if (centrality >= evtMidAreaMin && centrality <= evtMidAreaMax) {
        registry.fill(HIST("h2_PChi2_CombinFitB"), cDF, chiSqr / static_cast<float>(nDF));
      }
    }

    for (uint i = 0; i < epQvec.cfgnMods->size(); i++) {
      int nmode = epQvec.cfgnMods->at(i);
      int detInd = detId * 4 + epQvec.cfgnTotalSystem * 4 * (nmode - 2);

      for (auto const& jet : jets) {
        if (!jetfindingutilities::isInEtaAcceptance(jet, jetEtaMin, jetEtaMax, trackEtaMin, trackEtaMax)) {
          continue;
        }
        if (!isAcceptedJet<aod::JetTracks>(jet)) {
          continue;
        }

        if (jet.r() == round(selectedJetsRadius * 100.0f) && jetfindingutilities::isInEtaAcceptance(jet, jetEtaMin, jetEtaMax, trackEtaMin, trackEtaMax)) {
          double corrBasejetpt = jet.pt() - collision.rho() * jet.area();
          registry.fill(HIST("h_mcd_pt_before_matching_mcdprocess"), corrBasejetpt);
        }

        double integralValue = getRhoLocalIntegral(fFitModulationV2v3, jet.phi(), selectedJetsRadius, rhoFitRangeMargin);
        double rholocal = collision.rho() / (2 * selectedJetsRadius * temppara[0]) * integralValue;
        registry.fill(HIST("h2_rholocal_cent"), centrality, rholocal, 1.0);

        if (nmode == cfgNmodA) {
          double phiMinusPsi2 = 0.0;
          if (collision.qvecAmp()[detId] < collQvecAmpDetId) {
            continue;
          }
          // phiMinusPsi2 = jet.phi() - ep2;
          phiMinusPsi2 = RecoDecay::constrainAngle(jet.phi() - ep2, 0.0f);
          // same in-/out-of-plane definition as in processSigmaPtData (unfolded phi - Psi2)
          registry.fill(HIST("h2_phi_rholocal"), jet.phi() - ep2, rholocal, 1.0);
          registry.fill(HIST("h_jet_pt_inclusive_v2_rho"), jet.pt() - (rholocal * jet.area()), 1.0);

          if (isInPlane(phiMinusPsi2)) {
            registry.fill(HIST("h_jet_pt_in_plane_v2_rho"), jet.pt() - (rholocal * jet.area()), 1.0);
            registry.fill(HIST("h2_centrality_jet_pt_in_plane_v2_rho"), centrality, jet.pt() - (rholocal * jet.area()), 1.0);
          } else {
            registry.fill(HIST("h_jet_pt_out_of_plane_v2_rho"), jet.pt() - (rholocal * jet.area()), 1.0);
            registry.fill(HIST("h2_centrality_jet_pt_out_of_plane_v2_rho"), centrality, jet.pt() - (rholocal * jet.area()), 1.0);
          }
        } else if (nmode == cfgNmodB) {
          double phiMinusPsi3 = 0.0;
          if (collision.qvecAmp()[detId] < collQvecAmpDetId) {
            continue;
          }
          ep3 = helperEP.GetEventPlane(collision.qvecRe()[detInd], collision.qvecIm()[detInd], nmode);
          // phiMinusPsi3 = jet.phi() - ep3;
          phiMinusPsi3 = RecoDecay::constrainAngle(jet.phi() - ep3, -o2::constants::math::PI);
          float absDelta3 = std::abs(phiMinusPsi3);

          if (isInPlane(absDelta3)) {
            registry.fill(HIST("h_jet_pt_in_plane_v3_rho"), jet.pt() - (rholocal * jet.area()), 1.0);
          } else {
            registry.fill(HIST("h_jet_pt_out_of_plane_v3_rho"), jet.pt() - (rholocal * jet.area()), 1.0);
          }
        }
      }
    }
    // RCpT
    for (uint i = 0; i < epQvec.cfgnMods->size(); i++) {
      float randomConeEta = randomNumber.Uniform(trackEtaMin + randomConeR, trackEtaMax - randomConeR);
      float randomConePhi = randomNumber.Uniform(0.0, o2::constants::math::TwoPI);
      float randomConePt = 0;
      double integralValueRC = getRhoLocalIntegral(fFitModulationV2v3, randomConePhi, randomConeR, rhoFitRangeMargin);
      double rholocalRC = collision.rho() / (2 * randomConeR * temppara[0]) * integralValueRC;

      int nmode = epQvec.cfgnMods->at(i);
      if (nmode == cfgNmodA) {
        double rcPhiPsi2 = 0.0;
        float absRcPhiPsi2 = 0.0;
        // rcPhiPsi2 = randomConePhi - ep2;
        rcPhiPsi2 = RecoDecay::constrainAngle(randomConePhi - ep2, 0.0);
        // folded |Delta phi| in [0, pi], only used by the checkAbsDeltaPhi cross-check
        absRcPhiPsi2 = std::abs(RecoDecay::constrainAngle(randomConePhi - ep2, -o2::constants::math::PI));

        for (auto const& track : tracks) {
          if (jetderiveddatautilities::selectTrack(track, trackSelection)) {
            float dPhi = RecoDecay::constrainAngle(track.phi() - randomConePhi, -o2::constants::math::PI);
            float dEta = track.eta() - randomConeEta;
            if (std::sqrt(dEta * dEta + dPhi * dPhi) < randomConeR) {
              randomConePt += track.pt();
            }
          }
        }
        if (fillFluctH3) {
          registry.fill(HIST("h3_centrality_deltapT_RandomCornPhi_localrhovsphi"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * rholocalRC, rcPhiPsi2, 1.0);
        }
        if (isInPlane(rcPhiPsi2)) {
          registry.fill(HIST("h2_centrality_deltapT_RandomCornPhi_localrhovsphi_in"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * rholocalRC, 1.0);
        } else {
          registry.fill(HIST("h2_centrality_deltapT_RandomCornPhi_localrhovsphi_out"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * rholocalRC, 1.0);
        }
        if (checkAbsDeltaPhi) {
          if (isInPlane(absRcPhiPsi2)) {
            registry.fill(HIST("h2_centrality_deltapT_RandomCornPhi_localrhovsphi_in_abs"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * rholocalRC, 1.0);
          } else {
            registry.fill(HIST("h2_centrality_deltapT_RandomCornPhi_localrhovsphi_out_abs"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * rholocalRC, 1.0);
          }
        }

        // removing the leading jet from the random cone
        if (jets.size() > 0) { // if there are no jets in the acceptance (from the jetfinder cuts) then there can be no leading jet
          // float dPhiLeadingJet = RecoDecay::constrainAngle(jets.iteratorAt(0).phi() - randomConePhi, -o2::constants::math::PI);
          // float dEtaLeadingJet = jets.iteratorAt(0).eta() - randomConeEta;
          float dPhiLeadingJet = RecoDecay::constrainAngle(leadingJetPhi - randomConePhi, -o2::constants::math::PI);
          float dEtaLeadingJet = leadingJetEta - randomConeEta;

          bool jetWasInCone = false;
          // while ((randomConeLeadJetDeltaR <= 0 && (std::sqrt(dEtaLeadingJet * dEtaLeadingJet + dPhiLeadingJet * dPhiLeadingJet) < jets.iteratorAt(0).r() / 100.0 + randomConeR)) || (randomConeLeadJetDeltaR > 0 && (std::sqrt(dEtaLeadingJet * dEtaLeadingJet + dPhiLeadingJet * dPhiLeadingJet) < randomConeLeadJetDeltaR))) {
          while ((randomConeLeadJetDeltaR <= 0 && (std::sqrt(dEtaLeadingJet * dEtaLeadingJet + dPhiLeadingJet * dPhiLeadingJet) < leadingJetR + randomConeR)) || (randomConeLeadJetDeltaR > 0 && (std::sqrt(dEtaLeadingJet * dEtaLeadingJet + dPhiLeadingJet * dPhiLeadingJet) < randomConeLeadJetDeltaR))) {
            jetWasInCone = true;
            randomConeEta = randomNumber.Uniform(trackEtaMin + randomConeR, trackEtaMax - randomConeR);
            randomConePhi = randomNumber.Uniform(0.0, o2::constants::math::TwoPI);
            dPhiLeadingJet = RecoDecay::constrainAngle(jets.iteratorAt(0).phi() - randomConePhi, -o2::constants::math::PI);
            dEtaLeadingJet = jets.iteratorAt(0).eta() - randomConeEta;
          }
          if (jetWasInCone) {
            randomConePt = 0.0;
            integralValueRC = getRhoLocalIntegral(fFitModulationV2v3, randomConePhi, randomConeR, rhoFitRangeMargin);
            rholocalRC = collision.rho() / (2 * randomConeR * temppara[0]) * integralValueRC;
            rcPhiPsi2 = RecoDecay::constrainAngle(randomConePhi - ep2, 0.0);
            absRcPhiPsi2 = std::abs(RecoDecay::constrainAngle(randomConePhi - ep2, -o2::constants::math::PI));
            for (auto const& track : tracks) {
              // if (jetderiveddatautilities::selectTrack(track, trackSelection) && (std::fabs(track.eta() - leadingJetEta) > randomConeR)) { // if track selection is uniformTrack, dcaXY and dcaZ cuts need to be added as they aren't in the selection so that they can be studied here
              //   float dPhi = RecoDecay::constrainAngle(track.phi() - randomConePhi, -o2::constants::math::PI);
              //   float dEta = track.eta() - randomConeEta;
              //   if (std::sqrt(dEta * dEta + dPhi * dPhi) < randomConeR) {
              //     randomConePt += track.pt();
              //   }
              // }
              if (jetderiveddatautilities::selectTrack(track, trackSelection)) { // if track selection is uniformTrack, dcaXY and dcaZ cuts need to be added as they aren't in the selection so that they can be studied here
                float dPhi = RecoDecay::constrainAngle(track.phi() - randomConePhi, -o2::constants::math::PI);
                float dEta = track.eta() - randomConeEta;
                if (std::sqrt(dEta * dEta + dPhi * dPhi) < randomConeR) {
                  randomConePt += track.pt();
                }
              }
            }
          }
        }
        if (fillFluctH3) {
          registry.fill(HIST("h3_centrality_deltapT_RandomCornPhi_localrhovsphiwithoutleadingjet"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * rholocalRC, rcPhiPsi2, 1.0);
          registry.fill(HIST("h3_centrality_deltapT_RandomCornPhi_rhorandomconewithoutleadingjet"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * collision.rho(), rcPhiPsi2, 1.0);
        }
        if (isInPlane(rcPhiPsi2)) {
          registry.fill(HIST("h2_centrality_deltapT_RandomCornPhi_localrhovsphiwithoutleadingjet_in"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * rholocalRC, 1.0);
          registry.fill(HIST("h2_centrality_deltapT_RandomCornPhi_rhorandomconewithoutleadingjet_in"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * collision.rho(), 1.0);
        } else {
          registry.fill(HIST("h2_centrality_deltapT_RandomCornPhi_localrhovsphiwithoutleadingjet_out"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * rholocalRC, 1.0);
          registry.fill(HIST("h2_centrality_deltapT_RandomCornPhi_rhorandomconewithoutleadingjet_out"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * collision.rho(), 1.0);
        }
        if (checkAbsDeltaPhi) {
          if (isInPlane(absRcPhiPsi2)) {
            registry.fill(HIST("h2_centrality_deltapT_RandomCornPhi_localrhovsphiwithoutleadingjet_in_abs"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * rholocalRC, 1.0);
            registry.fill(HIST("h2_centrality_deltapT_RandomCornPhi_rhorandomconewithoutleadingjet_in_abs"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * collision.rho(), 1.0);
          } else {
            registry.fill(HIST("h2_centrality_deltapT_RandomCornPhi_localrhovsphiwithoutleadingjet_out_abs"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * rholocalRC, 1.0);
            registry.fill(HIST("h2_centrality_deltapT_RandomCornPhi_rhorandomconewithoutleadingjet_out_abs"), centrality, randomConePt - o2::constants::math::PI * randomConeR * randomConeR * collision.rho(), 1.0);
          }
        }
      } else if (nmode == cfgNmodB) {
        continue;
      }
    }
    delete hPtsumSumptFit;
    delete fFitModulationV2v3;
    evtnum += 1;
  }
  PROCESS_SWITCH(JetChargedV2, processSigmaPtAreaSubMCD, "jet spectra with rho-area subtraction for MCD", false);

  void processSigmaPtMCP(soa::Filtered<aod::JetMcCollisions>::iterator const& mccollision,
                         soa::SmallGroups<aod::JetCollisionsMCD> const& collisions,
                         soa::Join<aod::ChargedMCParticleLevelJets, aod::ChargedMCParticleLevelJetConstituents> const& jets,
                         aod::JetParticles const&)
  {
    bool mcLevelIsParticleLevel = true;

    if (!applyMCCollisionCuts(mccollision, collisions)) {
      return;
    }
    registry.fill(HIST("h_mccollisions_zvertex_mcp"), mccollision.posZ());

    for (auto const& jet : jets) {
      if (!jetfindingutilities::isInEtaAcceptance(jet, jetEtaMin, jetEtaMax, trackEtaMin, trackEtaMax)) {
        continue;
      }
      if (!isAcceptedJet<aod::JetParticles>(jet, mcLevelIsParticleLevel)) {
        continue;
      }
      fillMCPHistograms(jet);
    }
  }
  PROCESS_SWITCH(JetChargedV2, processSigmaPtMCP, "jet charged v2 for MC particle level", false);

  void processSigmaPtAreaSubMCP(JetBkgRhoMcCollisions::iterator const& mccollision,
                                soa::SmallGroups<soa::Join<aod::JetCollisionsMCD, aod::BkgChargedRhos, aod::Qvectors>> const& collisions,
                                soa::Join<aod::ChargedMCParticleLevelJets, aod::ChargedMCParticleLevelJetConstituents> const& jets,
                                aod::JetTracks const& tracks,
                                aod::JetParticles const&)
  {
    bool mcLevelIsParticleLevel = true;

    if (!applyMCCollisionCuts(mccollision, collisions)) {
      return;
    }
    registry.fill(HIST("h_mccollisions_zvertex_mcp"), mccollision.posZ());

    for (auto const& jet : jets) {
      if (!jetfindingutilities::isInEtaAcceptance(jet, jetEtaMin, jetEtaMax, trackEtaMin, trackEtaMax)) {
        continue;
      }
      if (!isAcceptedJet<aod::JetParticles>(jet, mcLevelIsParticleLevel)) {
        continue;
      }
      fillMCPAreaSubHistograms(jet, mccollision.rho());
    }

    double leadingJetPt = -1;
    double leadingJetPhi = -1;
    double leadingJetEta = -1;
    int nTrk = 0;
    for (auto const& collision : collisions) {
      auto collTracks = tracks.sliceBy(tracksPerJCollision, collision.globalIndex());
      fillLeadingJetQAMCP(jets, leadingJetPt, leadingJetPhi, leadingJetEta);

      double localRhoFitPtMin = 0.2;
      double localRhoFitPtMax = 5;
      if (jets.size() > 0) {
        for (auto const& track : collTracks) {
          if (jetderiveddatautilities::selectTrack(track, trackSelection) && (std::fabs(track.eta() - leadingJetEta) > selectedJetsRadius) && track.pt() >= localRhoFitPtMin && track.pt() <= localRhoFitPtMax) {
            nTrk += 1;
          }
        }
      }
      if (nTrk <= 0) {
        return;
      }
      hPtsumSumptFitMCP = new TH1F("h_ptsum_sumpt_fit", "h_ptsum_sumpt fit use", TMath::CeilNint(std::sqrt(nTrk)), 0., o2::constants::math::TwoPI);

      if (jets.size() > 0) {
        for (auto const& track : collTracks) {
          if (jetderiveddatautilities::selectTrack(track, trackSelection) && (std::fabs(track.eta() - leadingJetEta) > selectedJetsRadius) && track.pt() >= localRhoFitPtMin && track.pt() <= localRhoFitPtMax) {
            hPtsumSumptFitMCP->Fill(track.phi(), track.pt());
          }
        }
      }
      fitFncAreaSubMCP(collision, jets, hPtsumSumptFitMCP, mcLevelIsParticleLevel);
      delete hPtsumSumptFitMCP;
      delete fFitModulationV2v3P;
    }
    evtnum += 1;
  }
  PROCESS_SWITCH(JetChargedV2, processSigmaPtAreaSubMCP, "jet spectra with area-based subtraction for MC particle level", false);

  void processJetsMatched(soa::Filtered<aod::JetCollisions>::iterator const& collision,
                          ChargedMCDMatchedJets const& mcdjets,
                          ChargedMCPMatchedJets const&,
                          aod::JetTracks const&, aod::JetParticles const&)
  {
    if (!applyCollisionCuts(collision)) {
      return;
    }

    for (const auto& mcdjet : mcdjets) {
      if (!isAcceptedJet<aod::JetTracks>(mcdjet)) {
        continue;
      }
      fillMatchedHistograms<ChargedMCDMatchedJets::iterator, ChargedMCPMatchedJets>(mcdjet);
    }
  }
  PROCESS_SWITCH(JetChargedV2, processJetsMatched, "matched mcp and mcd jets", false);

  void processJetsMatchedWeighted(soa::Filtered<aod::JetCollisions>::iterator const& collision,
                                  ChargedMCDMatchedJetsWeighted const& mcdjets,
                                  ChargedMCPMatchedJetsWeighted const&,
                                  aod::JetTracks const&, aod::JetParticles const&)
  {
    bool fillHistograms = false;
    bool isWeighted = true;
    float eventWeight = collision.weight();
    if (!applyCollisionCuts(collision, fillHistograms, isWeighted, eventWeight)) {
      return;
    }

    for (const auto& mcdjet : mcdjets) {
      if (!isAcceptedJet<aod::JetTracks>(mcdjet)) {
        continue;
      }
      fillMatchedHistograms<ChargedMCDMatchedJetsWeighted::iterator, ChargedMCPMatchedJetsWeighted>(mcdjet, mcdjet.eventWeight());
    }
  }
  PROCESS_SWITCH(JetChargedV2, processJetsMatchedWeighted, "matched mcp and mcd jets with weighted events", false);

  void processJetsMatchedSubtracted(soa::Filtered<soa::Join<aod::JetCollisionsMCD, aod::BkgChargedRhos, aod::Qvectors>>::iterator const& collision,
                                    JetBkgRhoMcCollisions const&,
                                    ChargedMCDMatchedJets const& mcdjets,
                                    ChargedMCPMatchedJets const&,
                                    aod::JetTracks const& tracks, aod::JetParticles const&)
  {
    if (!applyCollisionCuts(collision)) {
      return;
    }

    double mcrho = collision.has_mcCollision() ? collision.mcCollision_as<JetBkgRhoMcCollisions>().rho() : -1;
    registry.fill(HIST("h_mc_rho_matched"), mcrho);

    auto collTracks = tracks.sliceBy(tracksPerJCollision, collision.globalIndex());
    for (const auto& mcdjet : mcdjets) {
      if (!isAcceptedJet<aod::JetTracks>(mcdjet)) {
        continue;
      }

      double leadingJetPt = -1;
      double leadingJetEta = -1;

      if (mcdjet.pt() > leadingJetPt) {
        leadingJetPt = mcdjet.pt();
        leadingJetEta = mcdjet.eta();
      }
      registry.fill(HIST("leadJetPt"), leadingJetPt);
      registry.fill(HIST("leadJetEta"), leadingJetEta);
      int nTrk = 0;
      double localRhoFitPtMin = 0.2;
      double localRhoFitPtMax = 5;
      for (auto const& track : collTracks) {
        if (jetderiveddatautilities::selectTrack(track, trackSelection) && (std::fabs(track.eta() - leadingJetEta) > selectedJetsRadius) && track.pt() >= localRhoFitPtMin && track.pt() <= localRhoFitPtMax) {
          registry.fill(HIST("h_accept_Track"), 4.5);
          nTrk += 1;
        }
      }
      if (nTrk <= 0) {
        return;
      }
      hPtsumSumptFitRM = new TH1F("h_ptsum_sumpt_fit_RM", "h_ptsum_sumpt_RM fit use", TMath::CeilNint(std::sqrt(nTrk)), 0., o2::constants::math::TwoPI);
      for (auto const& track : collTracks) {
        if (jetderiveddatautilities::selectTrack(track, trackSelection) && (std::fabs(track.eta() - leadingJetEta) > selectedJetsRadius) && track.pt() >= localRhoFitPtMin && track.pt() <= localRhoFitPtMax) {
          registry.fill(HIST("h_accept_Track_Match"), 0.5);
          hPtsumSumptFitRM->Fill(track.phi(), track.pt());
        }
      }

      double ep2 = 0.;
      double ep3 = 0.;
      int cfgNmodA = 2;
      int cfgNmodB = 3;

      for (uint i = 0; i < epQvec.cfgnMods->size(); i++) {
        int nmode = epQvec.cfgnMods->at(i);
        int detInd = detId * 4 + epQvec.cfgnTotalSystem * 4 * (nmode - 2);
        if (nmode == cfgNmodA) {
          if (collision.qvecAmp()[detId] > collQvecAmpDetId) {
            ep2 = helperEP.GetEventPlane(collision.qvecRe()[detInd + 3], collision.qvecIm()[detInd + 3], nmode);
          }
        } else if (nmode == cfgNmodB) {
          if (collision.qvecAmp()[detId] > collQvecAmpDetId) {
            ep3 = helperEP.GetEventPlane(collision.qvecRe()[detInd + 3], collision.qvecIm()[detInd + 3], nmode);
          }
        }
      }

      const char* fitFunctionRM = "[0] * (1. + 2. * ([1] * std::cos(2. * (x - [2])) + [3] * std::cos(3. * (x - [4]))))";
      fFitModulationRM = new TF1("fit_kV3", fitFunctionRM, 0, o2::constants::math::TwoPI);
      //=========================< set parameter >=========================//
      fFitModulationRM->SetParameter(0, 1.);
      fFitModulationRM->SetParameter(1, 0.01);
      fFitModulationRM->SetParameter(3, 0.01);

      double ep2fix = 0.;
      double ep3fix = 0.;

      if (ep2 < 0) {
        ep2fix = RecoDecay::constrainAngle(ep2);
        fFitModulationRM->FixParameter(2, ep2fix);
      } else {
        fFitModulationRM->FixParameter(2, ep2);
      }
      if (ep3 < 0) {
        ep3fix = RecoDecay::constrainAngle(ep3);
        fFitModulationRM->FixParameter(4, ep3fix);
      } else {
        fFitModulationRM->FixParameter(4, ep3);
      }

      hPtsumSumptFitRM->Fit(fFitModulationRM, "Q", "ep", 0, o2::constants::math::TwoPI);

      float tempparaA = 0.f;
      tempparaA = fFitModulationRM->GetParameter(0);

      if (tempparaA == 0) {
        return;
      }
      if (useMedianRho) {
        fillGeoMatchedHistograms<ChargedMCDMatchedJets::iterator, ChargedMCPMatchedJets>(mcdjet, ep2, collision.rho(), mcrho);
      }
      if (useLocalRho) {
        fillGeoMatchedCorrHistograms<ChargedMCDMatchedJets::iterator, ChargedMCPMatchedJets>(mcdjet, fFitModulationRM, tempparaA, ep2, collision.rho(), subtractMCPBackground, mcrho);
      }
      delete hPtsumSumptFitRM;
      delete fFitModulationRM;
      evtnum += 1;
    }
  }
  PROCESS_SWITCH(JetChargedV2, processJetsMatchedSubtracted, "matched mcp and mcd jets", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& context)
{
  return WorkflowSpec{adaptAnalysisTask<JetChargedV2>(context)};
}
