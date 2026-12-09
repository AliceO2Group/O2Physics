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

/// \file lambdaJetpolarization.cxx
/// \brief Lambda and AntiLambda selection and quality assurance
/// \author Youpeng Su (yousu@cern.ch), Xiaohui Liu (xiaohui.liu@cern.ch)

#include "PWGLF/DataModel/LFStrangenessTables.h"

#include "Common/CCDB/EventSelectionParams.h"
// #include "Common/CCDB/ctpRateFetcher.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/PIDResponseTPC.h"
// #include "Common/DataModel/TrackSelectionTables.h"

// #include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/AnalysisTask.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/runDataProcessing.h>

#include <TProfile.h>

#include <cmath>
// #include <string>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;

struct LambdaJetpolarization {
  HistogramRegistry registryData{"registryData", {}, OutputObjHandlingPolicy::AnalysisObject, true, true};
  Configurable<float> etaMin{"etaMin", -0.9f, "eta min"};
  Configurable<float> etaMax{"etaMax", +0.9f, "eta max"};
  Configurable<float> minITSnCls{"minITSnCls", 2.0f, "min number of ITS clusters"};
  Configurable<float> minTPCnClsFound{"minTPCnClsFound", 70.0f, "min number of found TPC clusters"};
  Configurable<float> minNCrossedRowsTPC{"minNCrossedRowsTPC", 70.0f, "min number of TPC crossed rows"};
  Configurable<float> minTpcNcrossedRowsOverFindable{"minTpcNcrossedRowsOverFindable", 0.8, "crossed rows/findable"};
  Configurable<bool> requireTOF{"requireTOF", false, "require TOF hit"};
  Configurable<bool> requireITS{"requireITS", false, "require ITS hit"};
  Configurable<bool> requireMaxTPCSharedCls{"requireMaxTPCSharedCls", false, "require max TPC shared clusters"};
  Configurable<float> maxTPCSharedCls{"maxTPCSharedCls", 100, "maxTPCSharedCls"};
  Configurable<float> maxChi2TPC{"maxChi2TPC", 4, "maxChi2TPC"};
  Configurable<float> maxChi2ITS{"maxChi2ITS", 36, "maxChi2ITS"};
  Configurable<float> nsigmaTPCmin{"nsigmaTPCmin", -4.0f, "Minimum nsigma TPC"};
  Configurable<float> nsigmaTPCmax{"nsigmaTPCmax", +4.0f, "Maximum nsigma TPC"};
  Configurable<float> v0Ptmin{"v0Ptmin", 0.6f, "Minimum V0 pT"};
  Configurable<float> v0Ptmax{"v0Ptmax", 3.0f, "Maximum V0 pT"};
  Configurable<float> daughterPtMin{"daughterPtMin", 0.15f, "Minimum daughter pT"};
  Configurable<float> lambdaMassMin{"lambdaMassMin", 1.09f, "Minimum Lambda mass"};
  Configurable<float> lambdaMassMax{"lambdaMassMax", 1.14f, "Maximum Lambda mass"};
  Configurable<float> dcaV0ToPVMax{"dcaV0ToPVMax", 1.2f, "Maximum 3D V0 DCA to PV (cm)"};
  Configurable<float> dcaProtonToPVMin{"dcaProtonToPVMin", 0.07f, "Minimum proton DCA to PV (cm)"};
  Configurable<float> dcaPionToPVMin{"dcaPionToPVMin", 0.2f, "Minimum pion DCA to PV (cm)"};
  Configurable<float> v0cospaMin{"v0cospaMin", 0.999f, "Minimum V0 CosPA"};
  Configurable<float> minimumV0Radius{"minimumV0Radius", 1.2f, "Minimum V0 Radius"};
  Configurable<float> maximumV0Radius{"maximumV0Radius", 30.0f, "Maximum V0 Radius"};
  Configurable<float> dcaV0DaughtersMax{"dcaV0DaughtersMax", 1.0f, "Maximum DCA Daughters"};
  Configurable<bool> sel8{"sel8", 1, "Apply sel8 event selection"};
  Configurable<bool> isTriggerTVX{"isTriggerTVX", 0, "TVX trigger"};
  Configurable<bool> iscutzvertex{"iscutzvertex", 1, "Accepted z-vertex range (cm)"};
  Configurable<bool> isNoTimeFrameBorder{"isNoTimeFrameBorder", 0, "TF border cut"};
  Configurable<bool> isNoITSROFrameBorder{"isNoITSROFrameBorder", 0, "ITS ROF border cut"};
  Configurable<bool> isVertexTOFmatched{"isVertexTOFmatched", 0, "Is Vertex TOF matched"};
  Configurable<bool> isGoodZvtxFT0vsPV{"isGoodZvtxFT0vsPV", 0, "isGoodZvtxFT0vsPV"};
  Configurable<float> cutzvertex{"cutzvertex", 10.0f, "Accepted z-vertex range (cm)"};
  Configurable<float> cTau{"cTau", 30, "C tau (cm)"};
  Configurable<float> v0TracketaMax{"v0TracketaMax", +0.8f, "eta max track"};
  Configurable<float> yMin{"yMin", -0.5f, "minimum y"};
  Configurable<float> yMax{"yMax", +0.5f, "maximum y"};
  Configurable<float> v0rejLambda{"v0rejLambda", 0.01, "V0 rej Lambda"};
  Configurable<float> paramArmenterosCut{"paramArmenterosCut", 0.2, "parameter Armenteros Cut"};
  Configurable<bool> doArmenterosCut{"doArmenterosCut", 0, "do Armenteros Cut"};
  Configurable<bool> evSel{"evSel", 1, "evSel"};
  Configurable<bool> hasTOF2Leg{"hasTOF2Leg", 0, "hasTOF2Leg"};
  Configurable<bool> hasTOF1Leg{"hasTOF1Leg", 0, "hasTOF1Leg"};

  //   // LHC26ac apass1 production 33592: runs 570143 to 570515, one bin per integer run.
  //   ConfigurableAxis axisRun{"axisRun", {373, 570142.5, 570515.5}, "run number"};
  //   Configurable<bool> fillRunRate{"fillRunRate", false, "Fetch CTP interaction rate from CCDB for run QA"};
  //   Configurable<std::string> runRateSource{"runRateSource", "T0VTX", "CTP rate source: T0VTX, T0CE, T0SC or ZNC hadronic"};
  //   Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "CCDB URL for CTP rate"};
  //   Service<o2::ccdb::BasicCCDBManager> ccdb;
  //   o2::ctpRateFetcher rateFetcher;
  //
  void init(InitContext const&)
  {
    //     if (fillRunRate) {
    //       ccdb->setURL(ccdbUrl);
    //       ccdb->setCaching(true);
    //       ccdb->setLocalObjectValidityChecking();
    //     }
    //     const AxisSpec runAxis = {axisRun, "run number"};
    //     registryData.add("RunQA/hEventsSelected", ";run number;events after event selection", kTH1F, {runAxis});
    //     registryData.add("RunQA/hPVx", ";run number;PV_{x} (cm)", kTH2F, {runAxis, {100, -1., 1.}});
    //     registryData.add("RunQA/hPVy", ";run number;PV_{y} (cm)", kTH2F, {runAxis, {100, -1., 1.}});
    //     registryData.add("RunQA/hPVz", ";run number;PV_{z} (cm)", kTH2F, {runAxis, {120, -30., 30.}});
    //     registryData.add("RunQA/hTrackDcaXY", ";run number;track DCA_{xy} (cm)", kTH2F, {runAxis, {200, -5., 5.}});
    //     registryData.add("RunQA/hTrackDcaZ", ";run number;track DCA_{z} (cm)", kTH2F, {runAxis, {200, -5., 5.}});
    //     registryData.add("RunQA/hV0DecayLength", ";run number;V0 3D decay length (cm)", kTH2F, {runAxis, {200, 0., 100.}});
    //     registryData.add("RunQA/hV0DcaToPV", ";run number;|V0 DCA to PV| (cm)", kTH2F, {runAxis, {100, 0., 5.}});
    //     registryData.add("RunQA/hDaughtersDca", ";run number;|V0 daughters DCA| (cm)", kTH2F, {runAxis, {100, 0., 5.}});
    //     registryData.add("RunQA/hPosDcaToPV", ";run number;|positive daughter DCA to PV| (cm)", kTH2F, {runAxis, {100, 0., 10.}});
    //     registryData.add("RunQA/hNegDcaToPV", ";run number;|negative daughter DCA to PV| (cm)", kTH2F, {runAxis, {100, 0., 10.}});
    //     registryData.add("RunQA/hV0CosPA", ";run number;V0 cos(PA)", kTH2F, {runAxis, {100, 0.95, 1.}});
    //     registryData.add("RunQA/hCentrality", ";run number;FT0M centrality (%)", kTH2F, {runAxis, {100, 0., 100.}});
    //     registryData.add("RunQA/hInteractionRate", ";run number;CTP interaction rate (kHz)", kTH2F, {runAxis, {200, 0., 2000.}});
    //     registryData.add("RunQA/hRateUnavailable", ";run number;events with unavailable CTP rate", kTH1F, {runAxis});
    const AxisSpec axisPx{100, -10, 10, "#it{p}_{x} (GeV/#it{c})"};
    const AxisSpec axisPy{100, -10, 10, "#it{p}_{y} (GeV/#it{c})"};
    const AxisSpec axisPz{100, -10, 10, "#it{p}_{z} (GeV/#it{c})"};
    const AxisSpec axisPT{200, 0, 50, "#it{p}_{T} (GeV/#it{c})"};
    const AxisSpec ptAxis{100, 0.0f, 10.0f, "#it{p}_{T} (GeV/#it{c})"};
    const AxisSpec invMassLambdaAxis{200, 1.016, 1.216, "m_{p#pi} (GeV/#it{c}^{2})"};
    registryData.add("number_of_events_vsmultiplicity", "number of events in data vs multiplicity", HistType::kTH1D, {{101, 0, 101, "Multiplicity percentile"}});
    registryData.add("h_track_pt", "track pT;#it{p}_{T,track} (GeV/#it{c});entries", kTH1F, {{200, 0., 200.}});
    registryData.add("h_track_eta", "track #eta;#eta_{track};entries", kTH1F, {{100, -1.f, 1.f}});
    registryData.add("h_track_phi", "track #varphi;#varphi_{track};entries", kTH1F, {{80, -1.f, 7.f}});
    registryData.add("h_track_pt_sel", "track pT;#it{p}_{T,track} (GeV/#it{c});entries", kTH1F, {{200, 0., 200.}});
    registryData.add("h_track_eta_sel", "track #eta;#eta_{track};entries", kTH1F, {{100, -1.f, 1.f}});
    registryData.add("h_track_phi_sel", "track #varphi;#varphi_{track};entries", kTH1F, {{80, -1.f, 7.f}});
    registryData.add("nV0sPerEvent", "nV0sPerEvent", kTH1F, {{10, 0.0, 10.0}});
    registryData.add("LambdaPtMass", "LambdaPtMass", HistType::kTH2F, {ptAxis, invMassLambdaAxis});
    registryData.add("AntiLambdaPtMass", "AntiLambdaPtMass", HistType::kTH2F, {ptAxis, invMassLambdaAxis});
    registryData.add("hMassLambda", "hMassLambda", {HistType::kTH1F, {invMassLambdaAxis}});
    registryData.add("hMassAntiLambda", "hMassAntiLambda", {HistType::kTH1F, {invMassLambdaAxis}});
    registryData.add("V0pTInLab", "V0pTInLab", kTH1F, {axisPT});
    registryData.add("V0pxInLab", "V0pxInLab", kTH1F, {axisPx});
    registryData.add("V0pyInLab", "V0pyInLab", kTH1F, {axisPy});
    registryData.add("V0pzInLab", "V0pzInLab", kTH1F, {axisPz});
    registryData.add("protonQA/V0protonpxInLab", "V0protonpxInLab", kTH1F, {axisPx});
    registryData.add("protonQA/V0protonpyInLab", "V0protonpyInLab", kTH1F, {axisPy});
    registryData.add("protonQA/V0protonpzInLab", "V0protonpzInLab", kTH1F, {axisPz});
    registryData.add("hNEvents", "hNEvents", {HistType::kTH1D, {{10, 0.f, 10.f}}});
    registryData.add("QA/hMassVsCutLambda", "Lambda cumulative cut flow;selection step;m_{p#pi} (GeV/#it{c}^{2})", kTH2F, {{25, -0.5, 24.5}, invMassLambdaAxis});
    registryData.add("QA/hMassVsCutAntiLambda", "AntiLambda cumulative cut flow;selection step;m_{#bar{p}#pi} (GeV/#it{c}^{2})", kTH2F, {{25, -0.5, 24.5}, invMassLambdaAxis});
    const char* cutLabels[] = {"All", "INEL", "TPC crossed rows", "TPC found clusters", "TPC crossed/findable", "TPC PID", "Daughter pT", "Daughter eta", "Proton DCA to PV", "Pion DCA to PV", "V0 pT", "V0 DCA to PV", "Daughters DCA", "cosPA", "V0 radius", "ctau", "Rapidity", "ITS", "TOF >= 1 leg", "TOF 2 legs", "TPC shared clusters", "Track chi2", "K0S rejection", "Armenteros", "Mass window"};
    constexpr int NCutSteps = 25;
    for (int i = 0; i < NCutSteps; ++i) {
      registryData.get<TH2>(HIST("QA/hMassVsCutLambda"))->GetXaxis()->SetBinLabel(i + 1, cutLabels[i]);
      registryData.get<TH2>(HIST("QA/hMassVsCutAntiLambda"))->GetXaxis()->SetBinLabel(i + 1, cutLabels[i]);
    }
    // Profiles retain the configured values when output from workers is merged.
    registryData.add("QA/hConfiguredCuts", "Configured cut thresholds;cut;value", kTProfile, {{22, 0., 22.}});
    auto thresholds = registryData.get<TProfile>(HIST("QA/hConfiguredCuts"));
    const char* thresholdNames[] = {"TPC crossed min", "TPC found min", "TPC ratio min", "TPC nsigma min", "TPC nsigma max", "daughter pT min", "daughter |eta| max", "proton DCA min", "pion DCA min", "V0 pT min", "V0 pT max", "V0 DCA max", "daughters DCA max", "cosPA min", "radius min", "radius max", "ctau max", "y min", "y max", "mass min", "mass max", "K0 rejection"};
    const float thresholdValues[] = {minNCrossedRowsTPC, minTPCnClsFound, minTpcNcrossedRowsOverFindable, nsigmaTPCmin, nsigmaTPCmax, daughterPtMin, v0TracketaMax, dcaProtonToPVMin, dcaPionToPVMin, v0Ptmin, v0Ptmax, dcaV0ToPVMax, dcaV0DaughtersMax, v0cospaMin, minimumV0Radius, maximumV0Radius, cTau, yMin, yMax, lambdaMassMin, lambdaMassMax, v0rejLambda};
    constexpr int NCutThresholds = 22;
    for (int i = 0; i < NCutThresholds; ++i) {
      thresholds->GetXaxis()->SetBinLabel(i + 1, thresholdNames[i]);
      thresholds->Fill(i + 0.5, thresholdValues[i]);
    }
    // Separate candidate-species distributions. Values are filled just before
    // their corresponding cut, after all preceding cuts have passed.
    registryData.add("QA/Lambda/hProtonTPCcrossedRows", "Lambda;Proton TPCcrossedRows;entries", kTH1F, {{160, 0, 160}});
    registryData.add("QA/AntiLambda/hProtonTPCcrossedRows", "AntiLambda;Proton TPCcrossedRows;entries", kTH1F, {{160, 0, 160}});
    registryData.add("QA/Lambda/hPionTPCcrossedRows", "Lambda;Pion TPCcrossedRows;entries", kTH1F, {{160, 0, 160}});
    registryData.add("QA/AntiLambda/hPionTPCcrossedRows", "AntiLambda;Pion TPCcrossedRows;entries", kTH1F, {{160, 0, 160}});
    registryData.add("QA/Lambda/hProtonTPCfoundClusters", "Lambda;Proton TPCfoundClusters;entries", kTH1F, {{160, 0, 160}});
    registryData.add("QA/AntiLambda/hProtonTPCfoundClusters", "AntiLambda;Proton TPCfoundClusters;entries", kTH1F, {{160, 0, 160}});
    registryData.add("QA/Lambda/hPionTPCfoundClusters", "Lambda;Pion TPCfoundClusters;entries", kTH1F, {{160, 0, 160}});
    registryData.add("QA/AntiLambda/hPionTPCfoundClusters", "AntiLambda;Pion TPCfoundClusters;entries", kTH1F, {{160, 0, 160}});
    registryData.add("QA/Lambda/hProtonTPCcrossedOverFindable", "Lambda;Proton TPCcrossedOverFindable;entries", kTH1F, {{120, 0, 1.2}});
    registryData.add("QA/AntiLambda/hProtonTPCcrossedOverFindable", "AntiLambda;Proton TPCcrossedOverFindable;entries", kTH1F, {{120, 0, 1.2}});
    registryData.add("QA/Lambda/hPionTPCcrossedOverFindable", "Lambda;Pion TPCcrossedOverFindable;entries", kTH1F, {{120, 0, 1.2}});
    registryData.add("QA/AntiLambda/hPionTPCcrossedOverFindable", "AntiLambda;Pion TPCcrossedOverFindable;entries", kTH1F, {{120, 0, 1.2}});
    registryData.add("QA/Lambda/hProtonPt", "Lambda;Proton Pt;entries", kTH1F, {{200, 0, 10}});
    registryData.add("QA/AntiLambda/hProtonPt", "AntiLambda;Proton Pt;entries", kTH1F, {{200, 0, 10}});
    registryData.add("QA/Lambda/hPionPt", "Lambda;Pion Pt;entries", kTH1F, {{200, 0, 10}});
    registryData.add("QA/AntiLambda/hPionPt", "AntiLambda;Pion Pt;entries", kTH1F, {{200, 0, 10}});
    registryData.add("QA/Lambda/hProtonEta", "Lambda;Proton Eta;entries", kTH1F, {{120, -1.5, 1.5}});
    registryData.add("QA/AntiLambda/hProtonEta", "AntiLambda;Proton Eta;entries", kTH1F, {{120, -1.5, 1.5}});
    registryData.add("QA/Lambda/hPionEta", "Lambda;Pion Eta;entries", kTH1F, {{120, -1.5, 1.5}});
    registryData.add("QA/AntiLambda/hPionEta", "AntiLambda;Pion Eta;entries", kTH1F, {{120, -1.5, 1.5}});
    registryData.add("QA/Lambda/hTPCcrossedRows", "Lambda;TPCcrossedRows;entries", kTH1F, {{160, 0, 160}});
    registryData.add("QA/AntiLambda/hTPCcrossedRows", "AntiLambda;TPCcrossedRows;entries", kTH1F, {{160, 0, 160}});
    registryData.add("QA/Lambda/hTPCfoundClusters", "Lambda;TPCfoundClusters;entries", kTH1F, {{160, 0, 160}});
    registryData.add("QA/AntiLambda/hTPCfoundClusters", "AntiLambda;TPCfoundClusters;entries", kTH1F, {{160, 0, 160}});
    registryData.add("QA/Lambda/hTPCcrossedOverFindable", "Lambda;TPCcrossedOverFindable;entries", kTH1F, {{120, 0, 1.2}});
    registryData.add("QA/AntiLambda/hTPCcrossedOverFindable", "AntiLambda;TPCcrossedOverFindable;entries", kTH1F, {{120, 0, 1.2}});
    registryData.add("QA/Lambda/hTPCnsigmaProton", "Lambda;TPCnsigmaProton;entries", kTH1F, {{200, -10, 10}});
    registryData.add("QA/AntiLambda/hTPCnsigmaProton", "AntiLambda;TPCnsigmaProton;entries", kTH1F, {{200, -10, 10}});
    registryData.add("QA/Lambda/hTPCnsigmaPion", "Lambda;TPCnsigmaPion;entries", kTH1F, {{200, -10, 10}});
    registryData.add("QA/AntiLambda/hTPCnsigmaPion", "AntiLambda;TPCnsigmaPion;entries", kTH1F, {{200, -10, 10}});
    registryData.add("QA/Lambda/hDaughterPt", "Lambda;DaughterPt;entries", kTH1F, {{200, 0, 10}});
    registryData.add("QA/AntiLambda/hDaughterPt", "AntiLambda;DaughterPt;entries", kTH1F, {{200, 0, 10}});
    registryData.add("QA/Lambda/hDaughterEta", "Lambda;DaughterEta;entries", kTH1F, {{120, -1.5, 1.5}});
    registryData.add("QA/AntiLambda/hDaughterEta", "AntiLambda;DaughterEta;entries", kTH1F, {{120, -1.5, 1.5}});
    registryData.add("QA/Lambda/hProtonDcaToPV", "Lambda;ProtonDcaToPV;entries", kTH1F, {{200, 0, 10}});
    registryData.add("QA/AntiLambda/hProtonDcaToPV", "AntiLambda;ProtonDcaToPV;entries", kTH1F, {{200, 0, 10}});
    registryData.add("QA/Lambda/hPionDcaToPV", "Lambda;PionDcaToPV;entries", kTH1F, {{200, 0, 10}});
    registryData.add("QA/AntiLambda/hPionDcaToPV", "AntiLambda;PionDcaToPV;entries", kTH1F, {{200, 0, 10}});
    registryData.add("QA/Lambda/hV0Pt", "Lambda;V0Pt;entries", kTH1F, {{200, 0, 10}});
    registryData.add("QA/AntiLambda/hV0Pt", "AntiLambda;V0Pt;entries", kTH1F, {{200, 0, 10}});
    registryData.add("QA/Lambda/hV0DcaToPV", "Lambda;V0DcaToPV;entries", kTH1F, {{200, 0, 5}});
    registryData.add("QA/AntiLambda/hV0DcaToPV", "AntiLambda;V0DcaToPV;entries", kTH1F, {{200, 0, 5}});
    registryData.add("QA/Lambda/hDaughtersDca", "Lambda;DaughtersDca;entries", kTH1F, {{200, 0, 5}});
    registryData.add("QA/AntiLambda/hDaughtersDca", "AntiLambda;DaughtersDca;entries", kTH1F, {{200, 0, 5}});
    registryData.add("QA/Lambda/hCosPA", "Lambda;CosPA;entries", kTH1F, {{200, 0.98, 1.0}});
    registryData.add("QA/AntiLambda/hCosPA", "AntiLambda;CosPA;entries", kTH1F, {{200, 0.98, 1.0}});
    registryData.add("QA/Lambda/hV0Radius", "Lambda;V0Radius;entries", kTH1F, {{200, 0, 100}});
    registryData.add("QA/AntiLambda/hV0Radius", "AntiLambda;V0Radius;entries", kTH1F, {{200, 0, 100}});
    registryData.add("QA/Lambda/hCTau", "Lambda;CTau;entries", kTH1F, {{200, 0, 100}});
    registryData.add("QA/AntiLambda/hCTau", "AntiLambda;CTau;entries", kTH1F, {{200, 0, 100}});
    registryData.add("QA/Lambda/hV0Eta", "Lambda;V0 #eta;entries", kTH1F, {{120, -1.5, 1.5}});
    registryData.add("QA/AntiLambda/hV0Eta", "AntiLambda;V0 #eta;entries", kTH1F, {{120, -1.5, 1.5}});
    registryData.add("QA/Lambda/hMass", "Lambda;Mass;entries", kTH1F, {{200, 1.016, 1.216}});
    registryData.add("QA/AntiLambda/hMass", "AntiLambda;Mass;entries", kTH1F, {{200, 1.016, 1.216}});
    registryData.get<TH1>(HIST("hNEvents"))->GetXaxis()->SetBinLabel(1, "all");
    registryData.get<TH1>(HIST("hNEvents"))->GetXaxis()->SetBinLabel(2, "sel8");
    registryData.get<TH1>(HIST("hNEvents"))->GetXaxis()->SetBinLabel(3, "TVX");
    registryData.get<TH1>(HIST("hNEvents"))->GetXaxis()->SetBinLabel(4, "zvertex");
    registryData.get<TH1>(HIST("hNEvents"))->GetXaxis()->SetBinLabel(5, "TFBorder");
    registryData.get<TH1>(HIST("hNEvents"))->GetXaxis()->SetBinLabel(6, "ITSROFBorder");
    registryData.get<TH1>(HIST("hNEvents"))->GetXaxis()->SetBinLabel(7, "isTOFVertexMatched");
    registryData.get<TH1>(HIST("hNEvents"))->GetXaxis()->SetBinLabel(8, "isGoodZvtxFT0vsPV");
    registryData.get<TH1>(HIST("hNEvents"))->GetXaxis()->SetBinLabel(9, "Applied selected");
    registryData.add("nAntiV0sPerEvent", "nAntiV0sPerEvent", kTH1F, {{10, 0.0, 10.0}});
  }

  // A candidate contributes to the mass spectrum after each successive cut.
  // The mass window is deliberately last so preceding spectra retain sidebands.
  template <typename Lambda, typename TrackPos, typename TrackNeg, typename TCollision>
  bool acceptV0(const Lambda& v0, const TrackPos& pos, const TrackNeg& neg, const TCollision& collision, bool anti)
  {
    const float mass = anti ? v0.mAntiLambda() : v0.mLambda();
    auto pass = [&](int step) {
      if (anti) {
        registryData.fill(HIST("QA/hMassVsCutAntiLambda"), step, mass);
      } else {
        registryData.fill(HIST("QA/hMassVsCutLambda"), step, mass);
      }
    };
    pass(0);
    if (evSel && !collision.isInelGt0())
      return false;
    pass(1);

    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hProtonTPCcrossedRows"), anti ? neg.tpcNClsCrossedRows() : pos.tpcNClsCrossedRows());
    } else {
      registryData.fill(HIST("QA/Lambda/hProtonTPCcrossedRows"), anti ? neg.tpcNClsCrossedRows() : pos.tpcNClsCrossedRows());
    }
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hPionTPCcrossedRows"), anti ? pos.tpcNClsCrossedRows() : neg.tpcNClsCrossedRows());
    } else {
      registryData.fill(HIST("QA/Lambda/hPionTPCcrossedRows"), anti ? pos.tpcNClsCrossedRows() : neg.tpcNClsCrossedRows());
    }
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hTPCcrossedRows"), pos.tpcNClsCrossedRows());
    } else {
      registryData.fill(HIST("QA/Lambda/hTPCcrossedRows"), pos.tpcNClsCrossedRows());
    }
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hTPCcrossedRows"), neg.tpcNClsCrossedRows());
    } else {
      registryData.fill(HIST("QA/Lambda/hTPCcrossedRows"), neg.tpcNClsCrossedRows());
    }
    if (pos.tpcNClsCrossedRows() <= minNCrossedRowsTPC || neg.tpcNClsCrossedRows() <= minNCrossedRowsTPC)
      return false;
    pass(2);
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hProtonTPCfoundClusters"), anti ? neg.tpcNClsFound() : pos.tpcNClsFound());
    } else {
      registryData.fill(HIST("QA/Lambda/hProtonTPCfoundClusters"), anti ? neg.tpcNClsFound() : pos.tpcNClsFound());
    }
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hPionTPCfoundClusters"), anti ? pos.tpcNClsFound() : neg.tpcNClsFound());
    } else {
      registryData.fill(HIST("QA/Lambda/hPionTPCfoundClusters"), anti ? pos.tpcNClsFound() : neg.tpcNClsFound());
    }
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hTPCfoundClusters"), pos.tpcNClsFound());
    } else {
      registryData.fill(HIST("QA/Lambda/hTPCfoundClusters"), pos.tpcNClsFound());
    }
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hTPCfoundClusters"), neg.tpcNClsFound());
    } else {
      registryData.fill(HIST("QA/Lambda/hTPCfoundClusters"), neg.tpcNClsFound());
    }
    if (pos.tpcNClsFound() <= minTPCnClsFound || neg.tpcNClsFound() <= minTPCnClsFound)
      return false;
    pass(3);
    const float posRatio = pos.tpcNClsFindable() > 0 ? static_cast<float>(pos.tpcNClsCrossedRows()) / pos.tpcNClsFindable() : -1.f;
    const float negRatio = neg.tpcNClsFindable() > 0 ? static_cast<float>(neg.tpcNClsCrossedRows()) / neg.tpcNClsFindable() : -1.f;
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hProtonTPCcrossedOverFindable"), anti ? negRatio : posRatio);
    } else {
      registryData.fill(HIST("QA/Lambda/hProtonTPCcrossedOverFindable"), anti ? negRatio : posRatio);
    }
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hPionTPCcrossedOverFindable"), anti ? posRatio : negRatio);
    } else {
      registryData.fill(HIST("QA/Lambda/hPionTPCcrossedOverFindable"), anti ? posRatio : negRatio);
    }
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hTPCcrossedOverFindable"), posRatio);
    } else {
      registryData.fill(HIST("QA/Lambda/hTPCcrossedOverFindable"), posRatio);
    }
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hTPCcrossedOverFindable"), negRatio);
    } else {
      registryData.fill(HIST("QA/Lambda/hTPCcrossedOverFindable"), negRatio);
    }
    if (posRatio <= minTpcNcrossedRowsOverFindable || negRatio <= minTpcNcrossedRowsOverFindable)
      return false;
    pass(4);
    const float protonSigma = anti ? neg.tpcNSigmaPr() : pos.tpcNSigmaPr();
    const float pionSigma = anti ? pos.tpcNSigmaPi() : neg.tpcNSigmaPi();
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hTPCnsigmaProton"), protonSigma);
    } else {
      registryData.fill(HIST("QA/Lambda/hTPCnsigmaProton"), protonSigma);
    }
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hTPCnsigmaPion"), pionSigma);
    } else {
      registryData.fill(HIST("QA/Lambda/hTPCnsigmaPion"), pionSigma);
    }
    if (!(protonSigma > nsigmaTPCmin && protonSigma < nsigmaTPCmax && pionSigma > nsigmaTPCmin && pionSigma < nsigmaTPCmax))
      return false;
    pass(5);
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hProtonPt"), anti ? neg.pt() : pos.pt());
    } else {
      registryData.fill(HIST("QA/Lambda/hProtonPt"), anti ? neg.pt() : pos.pt());
    }
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hPionPt"), anti ? pos.pt() : neg.pt());
    } else {
      registryData.fill(HIST("QA/Lambda/hPionPt"), anti ? pos.pt() : neg.pt());
    }
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hDaughterPt"), pos.pt());
    } else {
      registryData.fill(HIST("QA/Lambda/hDaughterPt"), pos.pt());
    }
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hDaughterPt"), neg.pt());
    } else {
      registryData.fill(HIST("QA/Lambda/hDaughterPt"), neg.pt());
    }
    if (pos.pt() <= daughterPtMin || neg.pt() <= daughterPtMin)
      return false;
    pass(6);
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hProtonEta"), anti ? neg.eta() : pos.eta());
    } else {
      registryData.fill(HIST("QA/Lambda/hProtonEta"), anti ? neg.eta() : pos.eta());
    }
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hPionEta"), anti ? pos.eta() : neg.eta());
    } else {
      registryData.fill(HIST("QA/Lambda/hPionEta"), anti ? pos.eta() : neg.eta());
    }
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hDaughterEta"), pos.eta());
    } else {
      registryData.fill(HIST("QA/Lambda/hDaughterEta"), pos.eta());
    }
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hDaughterEta"), neg.eta());
    } else {
      registryData.fill(HIST("QA/Lambda/hDaughterEta"), neg.eta());
    }
    if (std::abs(pos.eta()) >= v0TracketaMax || std::abs(neg.eta()) >= v0TracketaMax)
      return false;
    pass(7);
    const float protonDca = std::abs(anti ? v0.dcanegtopv() : v0.dcapostopv());
    const float pionDca = std::abs(anti ? v0.dcapostopv() : v0.dcanegtopv());
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hProtonDcaToPV"), protonDca);
    } else {
      registryData.fill(HIST("QA/Lambda/hProtonDcaToPV"), protonDca);
    }
    if (protonDca <= dcaProtonToPVMin)
      return false;
    pass(8);
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hPionDcaToPV"), pionDca);
    } else {
      registryData.fill(HIST("QA/Lambda/hPionDcaToPV"), pionDca);
    }
    if (pionDca <= dcaPionToPVMin)
      return false;
    pass(9);
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hV0Pt"), v0.pt());
    } else {
      registryData.fill(HIST("QA/Lambda/hV0Pt"), v0.pt());
    }
    if (v0.pt() <= v0Ptmin || v0.pt() >= v0Ptmax)
      return false;
    pass(10);
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hV0DcaToPV"), std::abs(v0.dcav0topv()));
    } else {
      registryData.fill(HIST("QA/Lambda/hV0DcaToPV"), std::abs(v0.dcav0topv()));
    }
    if (std::abs(v0.dcav0topv()) >= dcaV0ToPVMax)
      return false;
    pass(11);
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hDaughtersDca"), std::abs(v0.dcaV0daughters()));
    } else {
      registryData.fill(HIST("QA/Lambda/hDaughtersDca"), std::abs(v0.dcaV0daughters()));
    }
    if (std::abs(v0.dcaV0daughters()) >= dcaV0DaughtersMax)
      return false;
    pass(12);
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hCosPA"), v0.v0cosPA());
    } else {
      registryData.fill(HIST("QA/Lambda/hCosPA"), v0.v0cosPA());
    }
    if (v0.v0cosPA() <= v0cospaMin)
      return false;
    pass(13);
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hV0Radius"), v0.v0radius());
    } else {
      registryData.fill(HIST("QA/Lambda/hV0Radius"), v0.v0radius());
    }
    if (v0.v0radius() <= minimumV0Radius || v0.v0radius() >= maximumV0Radius)
      return false;
    pass(14);
    const float ctau = v0.distovertotmom(collision.posX(), collision.posY(), collision.posZ()) * o2::constants::physics::MassLambda0;
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hCTau"), ctau);
    } else {
      registryData.fill(HIST("QA/Lambda/hCTau"), ctau);
    }
    if (!(ctau < cTau))
      return false;
    pass(15);
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hV0Eta"), v0.eta());
    } else {
      registryData.fill(HIST("QA/Lambda/hV0Eta"), v0.eta());
    }
    if (!(v0.yLambda() > yMin && v0.yLambda() < yMax))
      return false;
    pass(16);
    // Disabled optional cuts still get a step, identical to the preceding one.
    if (requireITS && (!pos.hasITS() || !neg.hasITS() || pos.itsNCls() < minITSnCls || neg.itsNCls() < minITSnCls))
      return false;
    pass(17);
    if (hasTOF1Leg && !pos.hasTOF() && !neg.hasTOF())
      return false;
    pass(18);
    if (hasTOF2Leg && (!pos.hasTOF() || !neg.hasTOF()))
      return false;
    pass(19);
    if (requireMaxTPCSharedCls && (pos.tpcNClsShared() > maxTPCSharedCls || neg.tpcNClsShared() > maxTPCSharedCls))
      return false;
    pass(20);
    if (pos.itsChi2NCl() > maxChi2ITS || neg.itsChi2NCl() > maxChi2ITS || pos.tpcChi2NCl() > maxChi2TPC || neg.tpcChi2NCl() > maxChi2TPC)
      return false;
    pass(21);
    if (std::abs(v0.mK0Short() - o2::constants::physics::MassK0Short) < v0rejLambda)
      return false;
    pass(22);
    if (doArmenterosCut && v0.qtarm() > paramArmenterosCut * std::abs(v0.alpha()))
      return false;
    pass(23);
    if (anti) {
      registryData.fill(HIST("QA/AntiLambda/hMass"), mass);
    } else {
      registryData.fill(HIST("QA/Lambda/hMass"), mass);
    }
    if (!(mass > lambdaMassMin && mass < lambdaMassMax))
      return false;
    pass(24);
    return true;
  }

  template <typename Track>
  bool passedSingleTrackSelection(const Track& track)
  {
    if (requireITS && (!track.hasITS()))
      return false;
    if (requireITS && track.itsNCls() < minITSnCls)
      return false;
    if (!track.hasTPC())
      return false;
    if (track.tpcNClsFound() < minTPCnClsFound)
      return false;
    if (track.tpcNClsCrossedRows() < minNCrossedRowsTPC)
      return false;
    if (track.tpcNClsFindable() <= 0 || (static_cast<float>(track.tpcNClsCrossedRows()) / static_cast<float>(track.tpcNClsFindable())) < minTpcNcrossedRowsOverFindable)
      return false;
    if (track.tpcChi2NCl() > maxChi2TPC)
      return false;
    if (track.eta() < etaMin || track.eta() > etaMax)
      return false;
    if (requireTOF && (!track.hasTOF()))
      return false;
    return true;
  }

  ///////Event selection
  template <typename TCollision>
  bool acceptEvent(TCollision const& collision)
  {
    if (sel8 && !collision.sel8()) {
      return false;
    }
    registryData.fill(HIST("hNEvents"), 1.5);

    if (isTriggerTVX && !collision.selection_bit(aod::evsel::kIsTriggerTVX)) {
      return false;
    }
    registryData.fill(HIST("hNEvents"), 2.5);

    if (iscutzvertex && std::abs(collision.posZ()) > cutzvertex) {
      return false;
    }
    registryData.fill(HIST("hNEvents"), 3.5);

    if (isNoTimeFrameBorder && !collision.selection_bit(aod::evsel::kNoTimeFrameBorder)) {
      return false;
    }

    registryData.fill(HIST("hNEvents"), 4.5);

    if (isNoITSROFrameBorder && !collision.selection_bit(aod::evsel::kNoITSROFrameBorder)) {
      return false;
    }
    registryData.fill(HIST("hNEvents"), 5.5);
    if (isVertexTOFmatched && !collision.selection_bit(aod::evsel::kIsVertexTOFmatched)) {
      return false;
    }
    registryData.fill(HIST("hNEvents"), 6.5);
    if (isGoodZvtxFT0vsPV && !collision.selection_bit(aod::evsel::kIsGoodZvtxFT0vsPV)) {
      return false;
    }
    registryData.fill(HIST("hNEvents"), 7.5);

    return true;
  }

  using SelV0Collisions = soa::Join<aod::Collisions, aod::EvSels, aod::PVMults, aod::CentFT0Ms>;
  // Restore aod::TracksDCA when re-enabling run-by-run track DCA QA.
  using StrHadronDaughterTracks = soa::Join<aod::Tracks, aod::TracksExtra, aod::pidTPCFullPi, aod::pidTPCFullPr>;

  // Restore the aod::BCsWithTimestamps argument when re-enabling run-by-run QA.
  void processData(SelV0Collisions::iterator const& collision, aod::V0Datas const& v0s, StrHadronDaughterTracks const& tracks)
  {
    //     const auto bc = collision.bc_as<aod::BCsWithTimestamps>();
    //     const int runNumber = bc.runNumber();
    registryData.fill(HIST("hNEvents"), 0.5);
    if (!acceptEvent(collision)) {
      return;
    }
    registryData.fill(HIST("hNEvents"), 8.5);
    //     registryData.fill(HIST("RunQA/hEventsSelected"), runNumber);
    //     registryData.fill(HIST("RunQA/hPVx"), runNumber, collision.posX());
    //     registryData.fill(HIST("RunQA/hPVy"), runNumber, collision.posY());
    //     registryData.fill(HIST("RunQA/hPVz"), runNumber, collision.posZ());
    //     registryData.fill(HIST("RunQA/hCentrality"), runNumber, collision.centFT0M());
    //     if (fillRunRate) {
    //       const double rateKHz = rateFetcher.fetch(ccdb.service, bc.timestamp(), runNumber, runRateSource.value, false) * 1.e-3;
    //       if (std::isfinite(rateKHz) && rateKHz >= 0.) {
    //         registryData.fill(HIST("RunQA/hInteractionRate"), runNumber, rateKHz);
    //       } else {
    //         registryData.fill(HIST("RunQA/hRateUnavailable"), runNumber);
    //       }
    //     }
    registryData.fill(HIST("number_of_events_vsmultiplicity"), collision.centFT0M());
    for (auto const& track : tracks) {
      registryData.fill(HIST("h_track_pt"), track.pt());
      registryData.fill(HIST("h_track_eta"), track.eta());
      registryData.fill(HIST("h_track_phi"), track.phi());
      if (!passedSingleTrackSelection(track)) {
        continue;
      }
      //       registryData.fill(HIST("RunQA/hTrackDcaXY"), runNumber, track.dcaXY());
      //       registryData.fill(HIST("RunQA/hTrackDcaZ"), runNumber, track.dcaZ());
      registryData.fill(HIST("h_track_pt_sel"), track.pt());
      registryData.fill(HIST("h_track_eta_sel"), track.eta());
      registryData.fill(HIST("h_track_phi_sel"), track.phi());
    }
    int nLambda = 0;
    int nAntiLambda = 0;
    for (auto const& v0 : v0s) {
      auto const& pos = v0.posTrack_as<StrHadronDaughterTracks>();
      auto const& neg = v0.negTrack_as<StrHadronDaughterTracks>();
      const bool isLambda = acceptV0(v0, pos, neg, collision, false);
      const bool isAntiLambda = acceptV0(v0, pos, neg, collision, true);
      //       if (isLambda || isAntiLambda) {
      //         // Fill once per V0 if at least one mass hypothesis passes all selections.
      //         const float dx = v0.x() - collision.posX();
      //         const float dy = v0.y() - collision.posY();
      //         const float dz = v0.z() - collision.posZ();
      //         registryData.fill(HIST("RunQA/hV0DecayLength"), runNumber, std::sqrt(dx * dx + dy * dy + dz * dz));
      //         registryData.fill(HIST("RunQA/hV0DcaToPV"), runNumber, std::abs(v0.dcav0topv()));
      //         registryData.fill(HIST("RunQA/hDaughtersDca"), runNumber, std::abs(v0.dcaV0daughters()));
      //         registryData.fill(HIST("RunQA/hPosDcaToPV"), runNumber, std::abs(v0.dcapostopv()));
      //         registryData.fill(HIST("RunQA/hNegDcaToPV"), runNumber, std::abs(v0.dcanegtopv()));
      //         registryData.fill(HIST("RunQA/hV0CosPA"), runNumber, v0.v0cosPA());
      //       }
      if (isLambda) {
        ++nLambda;
        registryData.fill(HIST("LambdaPtMass"), v0.pt(), v0.mLambda());
        registryData.fill(HIST("hMassLambda"), v0.mLambda());
        registryData.fill(HIST("V0pTInLab"), v0.pt());
        registryData.fill(HIST("V0pxInLab"), v0.px());
        registryData.fill(HIST("V0pyInLab"), v0.py());
        registryData.fill(HIST("V0pzInLab"), v0.pz());
        registryData.fill(HIST("protonQA/V0protonpxInLab"), pos.px());
        registryData.fill(HIST("protonQA/V0protonpyInLab"), pos.py());
        registryData.fill(HIST("protonQA/V0protonpzInLab"), pos.pz());
      }
      if (isAntiLambda) {
        ++nAntiLambda;
        registryData.fill(HIST("AntiLambdaPtMass"), v0.pt(), v0.mAntiLambda());
        registryData.fill(HIST("hMassAntiLambda"), v0.mAntiLambda());
      }
    }
    registryData.fill(HIST("nV0sPerEvent"), nLambda);
    registryData.fill(HIST("nAntiV0sPerEvent"), nAntiLambda);
  }
  PROCESS_SWITCH(LambdaJetpolarization, processData, "Process reconstructed data", true);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<LambdaJetpolarization>(cfgc)};
}
