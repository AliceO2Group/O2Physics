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

/// \file dataCreatorJpsiHadReduced.cxx
/// \brief Creation of J/Psi-LF hadron pairs for Beauty hadron analyses
///
/// \author Fabrizio Chinu <fabrizio.chinu@cern.ch>, Università degli Studi and INFN Torino
/// \author Fabrizio Grosa <fabrizio.grosa@cern.ch>, CERN

#include "PWGHF/Core/CentralityEstimation.h"
#include "PWGHF/Core/DecayChannels.h"
#include "PWGHF/Core/HfHelper.h"
#include "PWGHF/Core/SelectorCuts.h"
#include "PWGHF/D2H/DataModel/ReducedDataModel.h"
#include "PWGHF/D2H/Utils/utilsRedDataFormat.h"
#include "PWGHF/DataModel/AliasTables.h"
#include "PWGHF/DataModel/CandidateReconstructionTables.h"
#include "PWGHF/DataModel/CandidateSelectionTables.h"
#include "PWGHF/DataModel/TrackIndexSkimmingTables.h"
#include "PWGHF/Utils/utilsEvSelHf.h"
#include "PWGHF/Utils/utilsTrkCandHf.h"

#include "Common/Core/RecoDecay.h"
#include "Common/Core/TrackSelectorPID.h"
#include "Common/Core/ZorroSummary.h"
#include "Common/Core/trackUtilities.h"
#include "Common/DataModel/CollisionAssociationTables.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/PhysicsConstants.h>
#include <DCAFitter/DCAFitterN.h>
#include <DataFormatsParameters/GRPMagField.h>
#include <DetectorsBase/Propagator.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Array2D.h>
#include <Framework/Configurable.h>
#include <Framework/DeviceSpec.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/RunningWorkflowInfo.h>
#include <Framework/WorkflowSpec.h>
#include <Framework/runDataProcessing.h>
#include <ReconstructionDataFormats/DCA.h>

#include <TH1.h>
#include <TH2.h>
#include <TPDGCode.h>

#include <Rtypes.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using namespace o2;
using namespace o2::analysis;
using namespace o2::aod;
using namespace o2::constants::physics;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::hf_trkcandsel;

enum Event : uint8_t { // TODO: check if needed
  Processed = 0,
  NoCharmHadPiSelected,
  CharmHadPiSelected,
  NEvent
};

enum DecayChannel : uint8_t {
  B0ToJpsiK0Star = 0,
  BplusToJpsiK,
  BsToJpsiPhi
};

enum WrongCollisionType : uint8_t {
  None = 0,
  WrongAssociation,
  SplitCollision,
};

std::map<int, hf_decay::hf_cand_beauty::DecayChannelToJpsiMain> const partlyRecoDecayMapMuMu = {
  {Pdg::kB0, hf_decay::hf_cand_beauty::DecayChannelToJpsiMain::B0ToJpsiXToMuMuX},
  {Pdg::kBPlus, hf_decay::hf_cand_beauty::DecayChannelToJpsiMain::BplusToJpsiXToMuMuX},
  {Pdg::kBS, hf_decay::hf_cand_beauty::DecayChannelToJpsiMain::BsToJpsiXToMuMuX},
  {Pdg::kLambdaB0, hf_decay::hf_cand_beauty::DecayChannelToJpsiMain::LbToJpsiXToMuMuX}};

std::map<int, hf_decay::hf_cand_beauty::DecayChannelToJpsiMain> const partlyRecoDecayMapEE = {
  {Pdg::kB0, hf_decay::hf_cand_beauty::DecayChannelToJpsiMain::B0ToJpsiXToEEX},
  {Pdg::kBPlus, hf_decay::hf_cand_beauty::DecayChannelToJpsiMain::BplusToJpsiXToEEX},
  {Pdg::kBS, hf_decay::hf_cand_beauty::DecayChannelToJpsiMain::BsToJpsiXToEEX},
  {Pdg::kLambdaB0, hf_decay::hf_cand_beauty::DecayChannelToJpsiMain::LbToJpsiXToEEX}};

/// Creation of Jpsi-Had pairs for Beauty hadrons
struct HfDataCreatorJpsiHadReduced {
  // Produces AOD tables to store track information
  // collision related tables
  Produces<aod::HfRedCollisions> hfReducedCollision;
  Produces<aod::HfRedCollCents> hfReducedCollCentrality;
  Produces<aod::HfRedQvectors> hfReducedQvector;
  Produces<aod::HfRedCollExtras> hfReducedCollExtra;
  Produces<aod::HfOrigColCounts> hfCollisionCounter;
  // J/Psi related tables
  Produces<aod::HfRedJpsis> hfJpsi;
  Produces<aod::HfRedJpsiCov> hfRedJpsiCov;
  Produces<aod::HfRedJpsiDauPid> hfRedJpsiDauPid;
  // Ka bachelor related tables
  Produces<aod::HfRedBach0Bases> hfTrackLfDau0;
  Produces<aod::HfRedBach0Cov> hfTrackCovLfDau0;
  Produces<aod::HfRedBach1Bases> hfTrackLfDau1;
  Produces<aod::HfRedBach1Cov> hfTrackCovLfDau1;
  // MC related tables
  Produces<aod::HfMcRecRedJPKs> rowHfJpsiKMcRecReduced;
  Produces<aod::HfMcRecRedJPK0ss> rowHfJpsiK0StarMcRecReduced;
  Produces<aod::HfMcRecRedJPPhis> rowHfJpsiPhiMcRecReduced;
  Produces<aod::HfMcGenRedBps> rowHfBpMcGenReduced;
  Produces<aod::HfMcGenRedB0s> rowHfB0McGenReduced;
  Produces<aod::HfMcGenRedBss> rowHfBsMcGenReduced;

  Produces<aod::HfCfgBpToJpsis> rowCandidateConfigBplus;
  Produces<aod::HfCfgB0ToJpsis> rowCandidateConfigB0;
  Produces<aod::HfCfgBsToJpsis> rowCandidateConfigBs;

  Configurable<bool> skipRejectedCollisions{"skipRejectedCollisions", true, "skips collisions rejected by the event selection, instead of flagging only"};
  Configurable<bool> propagateToPCA{"propagateToPCA", true, "create tracks version propagated to PCA"};
  Configurable<bool> useAbsDCA{"useAbsDCA", false, "Minimise abs. distance rather than chi2"};
  Configurable<bool> useWeightedFinalPCA{"useWeightedFinalPCA", false, "Recalculate vertex position using track covariances, effective only if useAbsDCA is true"};
  Configurable<double> maxR{"maxR", 200., "reject PCA's above this radius"};
  Configurable<double> maxDZIni{"maxDZIni", 4., "reject (if>0) PCA candidate if tracks DZ exceeds threshold"};
  Configurable<double> minParamChange{"minParamChange", 1.e-3, "stop iterations if largest change of any B0 is smaller than this"};
  Configurable<double> minRelChi2Change{"minRelChi2Change", 0.9, "stop iterations is chi2/chi2old > this"};
  Configurable<double> maxChi2JPsiVtx{"maxChi2JPsiVtx", 1e9, "maximum value of chi2 for JPsi vertex computed with DCAFitter"};
  Configurable<double> maxChi2BhadVtx{"maxChi2BhadVtx", 0.9, "maximum value of chi2 for B-hadron vertex computed with DCAFitter"};

  struct : o2::framework::ConfigurableGroup {
    // TPC PID
    Configurable<double> ptPidTpcMin{"ptPidTpcMin", 0.15, "Lower bound of track pT for TPC PID"};
    Configurable<double> ptPidTpcMax{"ptPidTpcMax", 5., "Upper bound of track pT for TPC PID"};
    Configurable<double> nSigmaTpcElMinForVeto{"nSigmaTpcElMinForVeto", -1., "Electron nsigma cut on TPC only for veto (electrons within min and max are discarded)"};
    Configurable<double> nSigmaTpcElMaxForVeto{"nSigmaTpcElMaxForVeto", 1., "Electron nsigma cut on TPC only for veto (electrons within min and max are discarded)"};
  } selectionsPid;
  Configurable<double> ptJpsiMin{"ptJpsiMin", 0., "Lower bound of J/Psi pT"};
  Configurable<double> ptJpsiMax{"ptJpsiMax", 50., "Upper bound of J/Psi pT"};
  Configurable<bool> useTrackIsGlobalTrackWoDCA{"useTrackIsGlobalTrackWoDCA", true, "check isGlobalTrackWoDCA status for the bachelor tracks"};
  Configurable<double> ptTrackMin{"ptTrackMin", 0.5, "minimum bachelor track pT threshold (GeV/c)"};
  Configurable<double> absEtaTrackMax{"absEtaTrackMax", 0.8, "maximum bachelor track absolute eta threshold"};
  Configurable<std::vector<double>> binsPtTrack{"binsPtTrack", std::vector<double>{hf_cuts_single_track::vecBinsPtTrack}, "track pT bin limits for bachelor track DCA XY pT-dependent cut"};
  Configurable<LabeledArray<double>> cutsTrackDCA{"cutsTrackDCA", {&hf_cuts_single_track::CutsTrack[0][0], hf_cuts_single_track::NBinsPtTrack, hf_cuts_single_track::NCutVarsTrack, hf_cuts_single_track::labelsPtTrack, hf_cuts_single_track::labelsCutVarTrack}, "Single-track selections per pT bin for bachelor track"};
  // topological/kinematic cuts
  Configurable<std::vector<double>> binsPt{"binsPt", std::vector<double>{hf_cuts_jpsi_to_mu_mu::vecBinsPt}, "J/Psi pT bin limits"};
  Configurable<LabeledArray<double>> cuts{"cuts", {&hf_cuts_jpsi_to_mu_mu::Cuts[0][0], hf_cuts_jpsi_to_mu_mu::NBinsPt, hf_cuts_jpsi_to_mu_mu::NCutVars, hf_cuts_jpsi_to_mu_mu::labelsPt, hf_cuts_jpsi_to_mu_mu::labelsCutVar}, "J/Psi candidate selection per pT bin"};
  Configurable<double> invMassWindowJpsiHad{"invMassWindowJpsiHad", 0.3, "invariant-mass window for Jpsi-Had pair preselections (GeV/c2)"};
  Configurable<double> deltaMPhiMax{"deltaMPhiMax", 0.02, "invariant-mass window for phi preselections (GeV/c2) (only for Bs->J/PsiPhi)"};
  Configurable<double> deltaMK0StarMax{"deltaMK0StarMax", 0.15, "invariant-mass window for K*0 preselections (GeV/c2) (only for B0->J/PsiK0*)"};
  Configurable<double> cpaMin{"cpaMin", 0., "Minimum cosine of pointing angle for B candidates"};
  Configurable<double> decLenMin{"decLenMin", 0., "Minimum decay length for B candidates"};
  Configurable<bool> checkDecayTypeMc{"checkDecayTypeMc", false, "flag to enable MC checks on decay type"};

  // magnetic field setting from CCDB
  Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "url of the ccdb repository"};
  Configurable<std::string> ccdbPathGrpMag{"ccdbPathGrpMag", "GLO/Config/GRPMagField", "CCDB path of the GRPMagField object (Run 3)"};

  TrackSelectorEl selectorElectron;

  // CCDB service
  Service<o2::ccdb::BasicCCDBManager> ccdb{};
  // O2DatabasePDG service
  Service<o2::framework::O2DatabasePDG> pdg{};

  using TracksPid = soa::Join<aod::pidTPCFullPi, aod::pidTOFFullPi, aod::pidTPCFullKa, aod::pidTOFFullKa, aod::pidTPCFullPr, aod::pidTOFFullPr, aod::pidTPCFullEl, aod::pidTOFFullEl, aod::pidTPCFullMu, aod::pidTOFFullMu>;
  using TracksPidWithSel = soa::Join<aod::TracksWCovDcaExtra, TracksPid, aod::TrackSelection>;
  using TracksPidWithSelAndMc = soa::Join<TracksPidWithSel, aod::McTrackLabels>;
  using CollisionsWCMcLabels = soa::Join<aod::Collisions, aod::McCollisionLabels, aod::EvSels, aod::PVMults>;
  using BCsInfo = soa::Join<aod::BCsWithTimestamps, aod::BcSels>;

  Preslice<aod::HfCand2ProngWPid> candsJpsiPerCollision = aod::track_association::collisionId;
  Preslice<aod::TrackAssoc> trackIndicesPerCollision = aod::track_association::collisionId;
  Preslice<aod::McParticles> mcParticlesPerMcCollision = aod::mcparticle::mcCollisionId;
  PresliceUnsorted<CollisionsWCMcLabels> colPerMcCollision = aod::mccollisionlabel::mcCollisionId;

  o2::base::Propagator::MatCorrType noMatCorr = o2::base::Propagator::MatCorrType::USEMatCorrNONE;
  int runNumber{};
  double bz{0.};
  double invMass2JpsiHadMin{}, invMass2JpsiHadMax{};
  bool isHfCandBhadConfigFilled = false;
  static constexpr int nProngsJpsi = 2;

  o2::hf_evsel::HfEventSelection hfEvSel;
  o2::hf_evsel::HfEventSelectionMc hfEvSelMc;

  o2::vertexing::DCAFitterN<2> df2;
  o2::vertexing::DCAFitterN<3> df3;
  o2::vertexing::DCAFitterN<4> df4;

  HistogramRegistry registry{"registry"};
  OutputObj<ZorroSummary> zorroSummary{"zorroSummary"};

  void init(InitContext& initContext)
  {
    selectorElectron.setRangePtTpc(selectionsPid.ptPidTpcMin, selectionsPid.ptPidTpcMax);
    selectorElectron.setRangeNSigmaTpc(selectionsPid.nSigmaTpcElMinForVeto, selectionsPid.nSigmaTpcElMaxForVeto);

    if (doprocessJpsiKData && doprocessJpsiKMc) {
      LOGP(fatal, "Cannot enable both J/Psi-K data and MC processing at the same time, please fix your configuration!");
    }
    if (doprocessJpsiK0StarData && doprocessJpsiK0StarMc) {
      LOGP(fatal, "Cannot enable both J/Psi-K*0 data and MC processing at the same time, please fix your configuration!");
    }
    if (doprocessJpsiPhiData && doprocessJpsiPhiMc) {
      LOGP(fatal, "Cannot enable both J/Psi-Phi data and MC processing at the same time, please fix your configuration!");
    }

    std::array<bool, 6> doProcess = {doprocessJpsiKData, doprocessJpsiKMc, doprocessJpsiK0StarData, doprocessJpsiK0StarMc, doprocessJpsiPhiData, doprocessJpsiPhiMc};
    if (std::accumulate(doProcess.begin(), doProcess.end(), 0) == 0) {
      LOGP(fatal, "Enable at least one process function, please fix your configuration!");
    }

    // Set up the histogram registry
    constexpr int NumBinsSelections = 2 + aod::SelectionStep::RecoPID;
    std::array<std::string, NumBinsSelections> labels;
    labels[0] = "No selection";
    labels[1 + aod::SelectionStep::RecoSkims] = "Skims selection";
    labels[1 + aod::SelectionStep::RecoTopol] = "Skims & Topological selections";
    labels[1 + aod::SelectionStep::RecoPID] = "Skims & Topological & PID selections";
    static const AxisSpec axisSelections = {NumBinsSelections, 0.5, NumBinsSelections + 0.5, ""};
    registry.add("hSelectionsJpsi", "J/Psi selection;;#it{p}_{T} (GeV/#it{c})", {HistType::kTH2F, {axisSelections, {std::vector<double>(binsPt), "#it{p}_{T} (GeV/#it{c})"}}});
    for (int iBin = 0; iBin < NumBinsSelections; ++iBin) {
      registry.get<TH2>(HIST("hSelectionsJpsi"))->GetXaxis()->SetBinLabel(iBin + 1, labels[iBin].data());
    }

    constexpr int NumBinsEvents = NEvent;
    std::array<std::string, NumBinsEvents> labelsEvents;
    labelsEvents[Event::Processed] = "processed";
    labelsEvents[Event::NoCharmHadPiSelected] = "without CharmHad-Pi pairs";
    labelsEvents[Event::CharmHadPiSelected] = "with CharmHad-Pi pairs";
    static const AxisSpec axisEvents = {NumBinsEvents, 0.5, NumBinsEvents + 0.5, ""};
    registry.add("hEvents", "Events;;entries", HistType::kTH1D, {axisEvents});
    for (int iBin = 0; iBin < NumBinsEvents; iBin++) {
      registry.get<TH1>(HIST("hEvents"))->GetXaxis()->SetBinLabel(iBin + 1, labelsEvents[iBin].data());
    }

    registry.add("hMassJpsi", "J/Psi mass;#it{M}_{#mu#mu} (GeV/#it{c}^{2});Counts", {HistType::kTH1D, {{600, 2.8, 3.4, "#it{p}_{T} (GeV/#it{c})"}}});
    registry.add("hPtJpsi", "J/Psi #it{p}_{T};#it{p}_{T} (GeV/#it{c});Counts", {HistType::kTH1D, {{std::vector<double>(binsPt), "#it{p}_{T} (GeV/#it{c})"}}});
    registry.add("hCpaJpsi", "J/Psi cos#theta_{p};J/Psi cos#theta_{p};Counts", {HistType::kTH1D, {{200, -1., 1, "J/Psi cos#theta_{p}"}}});
    std::shared_ptr<TH1> hFitCandidatesJpsi = registry.add<TH1>("hFitCandidatesJpsi", "Jpsi candidate counter", {HistType::kTH1D, {axisCands}});
    std::shared_ptr<TH1> hFitCandidatesBPlus = registry.add<TH1>("hFitCandidatesBPlus", "hFitCandidatesBPlus candidate counter", {HistType::kTH1D, {axisCands}});
    std::shared_ptr<TH1> hFitCandidatesB0 = registry.add<TH1>("hFitCandidatesB0", "hFitCandidatesB0 candidate counter", {HistType::kTH1D, {axisCands}});
    std::shared_ptr<TH1> hFitCandidatesBS = registry.add<TH1>("hFitCandidatesBS", "hFitCandidatesBS candidate counter", {HistType::kTH1D, {axisCands}});
    setLabelHistoCands(hFitCandidatesJpsi);
    setLabelHistoCands(hFitCandidatesBPlus);
    setLabelHistoCands(hFitCandidatesB0);
    setLabelHistoCands(hFitCandidatesBS);
    if (doprocessJpsiKData || doprocessJpsiKMc) {
      registry.add("hPtKaon", "Kaon #it{p}_{T};#it{p}_{T} (GeV/#it{c});Counts", {HistType::kTH1D, {{100, 0., 10.}}});
      registry.add("hMassJpsiKaon", "J/Psi Kaon mass;#it{M}_{J/#PsiK} (GeV/#it{c}^{2});Counts", {HistType::kTH1D, {{800, 4.9, 5.7}}});
    }
    if (doprocessJpsiK0StarData || doprocessJpsiK0StarMc) {
      registry.add("hPtK0Star", "K*0 #it{p}_{T};#it{p}_{T} (GeV/#it{c});Counts", {HistType::kTH1D, {{100, 0., 10.}}});
      registry.add("hMassK0Star", "K*0 mass;#it{M}_{#piK} (GeV/#it{c}^{2});Counts", {HistType::kTH1D, {{400, 0.6, 1.2}}});
      registry.add("hMassJpsiK0Star", "J/Psi K*0 mass;#it{M}_{J/#PsiK*0} (GeV/#it{c}^{2});Counts", {HistType::kTH1D, {{800, 4.9, 5.7}}});
      std::shared_ptr<TH1> hFitCandidatesK0Star = registry.add<TH1>("hFitCandidatesK0Star", "K*0 candidate counter", {HistType::kTH1D, {axisCands}});
      setLabelHistoCands(hFitCandidatesK0Star);
    }
    if (doprocessJpsiPhiData || doprocessJpsiPhiMc) {
      registry.add("hPtPhi", "Phi #it{p}_{T};#it{p}_{T} (GeV/#it{c});Counts", {HistType::kTH1D, {{100, 0., 10.}}});
      registry.add("hMassPhi", "Phi mass;#it{M}_{KK} (GeV/#it{c}^{2});Counts", {HistType::kTH1D, {{400, 0.9, 1.2}}});
      registry.add("hMassJpsiPhi", "J/Psi Phi mass;#it{M}_{J/#Psi#phi} (GeV/#it{c}^{2});Counts", {HistType::kTH1D, {{800, 4.9, 5.7}}});
      std::shared_ptr<TH1> hFitCandidatesPhi = registry.add<TH1>("hFitCandidatesPhi", "Phi candidate counter", {HistType::kTH1D, {axisCands}});
      setLabelHistoCands(hFitCandidatesPhi);
    }

    df2.setPropagateToPCA(propagateToPCA);
    df2.setMaxR(maxR);
    df2.setMaxDZIni(maxDZIni);
    df2.setMinParamChange(minParamChange);
    df2.setMinRelChi2Change(minRelChi2Change);
    df2.setMaxChi2(maxChi2JPsiVtx);
    df2.setUseAbsDCA(useAbsDCA);
    df2.setWeightedFinalPCA(useWeightedFinalPCA);
    df2.setMatCorrType(noMatCorr);

    if (doprocessJpsiKData || doprocessJpsiKMc) {
      df3.setPropagateToPCA(propagateToPCA);
      df3.setMaxR(maxR);
      df3.setMaxDZIni(maxDZIni);
      df3.setMinParamChange(minParamChange);
      df3.setMinRelChi2Change(minRelChi2Change);
      df3.setMaxChi2(maxChi2BhadVtx);
      df3.setUseAbsDCA(useAbsDCA);
      df3.setWeightedFinalPCA(useWeightedFinalPCA);
      df3.setMatCorrType(noMatCorr);
    } else {
      df4.setPropagateToPCA(propagateToPCA);
      df4.setMaxR(maxR);
      df4.setMaxDZIni(maxDZIni);
      df4.setMinParamChange(minParamChange);
      df4.setMinRelChi2Change(minRelChi2Change);
      df4.setMaxChi2(maxChi2BhadVtx);
      df4.setUseAbsDCA(useAbsDCA);
      df4.setWeightedFinalPCA(useWeightedFinalPCA);
      df4.setMatCorrType(noMatCorr);
    }

    // Configure CCDB access
    ccdb->setURL(ccdbUrl);
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    runNumber = 0;

    if (doprocessJpsiKData || doprocessJpsiKMc) {
      invMass2JpsiHadMin = (MassBPlus - invMassWindowJpsiHad) * (MassBPlus - invMassWindowJpsiHad);
      invMass2JpsiHadMax = (MassBPlus + invMassWindowJpsiHad) * (MassBPlus + invMassWindowJpsiHad);
    } else if (doprocessJpsiK0StarData || doprocessJpsiK0StarMc) {
      invMass2JpsiHadMin = (MassB0 - invMassWindowJpsiHad) * (MassB0 - invMassWindowJpsiHad);
      invMass2JpsiHadMax = (MassB0 + invMassWindowJpsiHad) * (MassB0 + invMassWindowJpsiHad);
    } else if (doprocessJpsiPhiData || doprocessJpsiPhiMc) {
      invMass2JpsiHadMin = (MassBS - invMassWindowJpsiHad) * (MassBS - invMassWindowJpsiHad);
      invMass2JpsiHadMax = (MassBS + invMassWindowJpsiHad) * (MassBS + invMassWindowJpsiHad);
    }

    // init HF event selection helper
    hfEvSel.init(registry, &zorroSummary);
    if (doprocessJpsiKMc || doprocessJpsiPhiMc) {
      const auto& workflows = initContext.services().get<RunningWorkflowInfo const>();
      for (const DeviceSpec& device : workflows.devices) {
        if (device.name == "hf-data-creator-jpsi-had-reduced") {
          // init HF event selection helper
          hfEvSelMc.init(device, registry);
          break;
        }
      }
    }
  }

  /// Topological cuts
  /// \param candidate is candidate
  /// \param trackPos is the positive track
  /// \param trackNeg is the negative track
  /// \return true if candidate passes all cuts
  template <typename T1, typename T2>
  bool selectionTopol(const T1& candidate, const T2& trackPos, const T2& trackNeg)
  {
    auto candpT = candidate.pt();
    auto candInvMass = HfHelper::invMassJpsiToMuMu(candidate);
    auto pseudoPropDecLen = candidate.decayLengthXY() * candInvMass / candpT;
    auto pTBin = findBin(binsPt, candpT);
    if (pTBin == -1) {
      return false;
    }

    // check that the candidate pT is within the analysis range
    if (candpT < ptJpsiMin || candpT >= ptJpsiMax) {
      return false;
    }

    // cut on μ+ μ− (e+e−) invariant mass
    if (std::abs(candInvMass - o2::constants::physics::MassJPsi) > cuts->get(pTBin, "m")) {
      return false;
    }

    // cut on daughter pT (same cut used for both channels)
    if (trackNeg.pt() < cuts->get(pTBin, "pT mu") || trackPos.pt() < cuts->get(pTBin, "pT mu")) {
      return false;
    }

    // decay length
    if (candidate.decayLength() < cuts->get(pTBin, "decay length")) {
      return false;
    }

    // decay length in XY plane
    if (candidate.decayLengthXY() < cuts->get(pTBin, "decay length xy")) {
      return false;
    }

    // cosine of pointing angle
    if (candidate.cpa() < cuts->get(pTBin, "cpa")) {
      return false;
    }

    // cosine of pointing angle XY
    if (candidate.cpaXY() < cuts->get(pTBin, "cpa xy")) {
      return false;
    }

    // product of daughter impact parameters
    if (candidate.impactParameterProduct() > cuts->get(pTBin, "d0xd0")) {
      return false;
    }

    // pseudoproper decay length
    if (pseudoPropDecLen < cuts->get(pTBin, "pseudoprop. decay length")) {
      return false;
    }

    return true;
  }

  /// Kaon selection (J/Psi K+ <-- B+)
  /// \param track is the considered track
  /// \param trackParCov is the track parametrisation
  /// \param dca is the 2-D array with track DCAs
  /// \param jPsiDautracks J/Psi daughter tracks
  /// \return true if track passes all cuts
  template <typename T1, typename T2, typename T3>
  bool isTrackSelected(const T1& track, const T2& trackParCov, const T3& dca, const std::vector<T1>& jPsiDautracks)
  {
    // check isGlobalTrackWoDCA status for kaons if wanted
    if (useTrackIsGlobalTrackWoDCA && !track.isGlobalTrackWoDCA()) {
      return false;
    }
    // minimum pT, eta, and DCA selection
    if (trackParCov.getPt() < ptTrackMin || std::abs(trackParCov.getEta()) > absEtaTrackMax || !isSelectedTrackDCA(trackParCov, dca, binsPtTrack, cutsTrackDCA)) {
      return false;
    }
    // reject kaons that are J/Psi daughters
    for (const auto& trackJpsi : jPsiDautracks) {
      if (track.globalIndex() == trackJpsi.globalIndex()) {
        return false;
      }
    }

    return true;
  }

  template <typename T1>
  bool isSelectedJpsiDauPid(const T1& track)
  {
    int pidElectron = -1;

    pidElectron = selectorElectron.statusTpc(track, track.tpcNSigmaEl());

    return pidElectron != TrackSelectorPID::Accepted;
  }

  /// B meson preselections
  /// \param momentum is the B meson momentum
  /// \param secondaryVertex is the reconstructed secondary vertex
  /// \param collision is the reconstructed collision
  template <typename T1, typename T2, typename T3>
  bool isBSelected(const T1& momentum, const T2& secondaryVertex, const T3& collision)
  {
    // B candidate CPA
    if (RecoDecay::cpa(std::array{collision.posX(), collision.posY(), collision.posZ()}, secondaryVertex, momentum) < cpaMin) {
      return false;
    }

    // B candidate decay length
    if (RecoDecay::distance(std::array{collision.posX(), collision.posY(), collision.posZ()}, secondaryVertex) < decLenMin) {
      return false;
    }

    return true;
  }

  /// Checks if the B meson is associated with a different collision than the one it was generated in
  /// \param particleMother is the mother particle
  /// \param collision is the reconstructed collision
  /// \param indexCollisionMaxNumContrib is the index of the collision associated with a given MC collision with the largest number of contributors.
  /// \param flagWrongCollision is the flag indicating if whether the associated collision is incorrect.
  template <typename PParticle, typename CColl>
  void checkWrongCollision(const PParticle& particleMother,
                           const CColl& collision,
                           const int64_t& indexCollisionMaxNumContrib,
                           int8_t& flagWrongCollision)
  {

    if (particleMother.mcCollisionId() != collision.mcCollisionId()) {
      flagWrongCollision = WrongCollisionType::WrongAssociation;
    } else {
      if (collision.globalIndex() != indexCollisionMaxNumContrib) {
        flagWrongCollision = WrongCollisionType::SplitCollision;
      }
    }
  }

  /// Function for filling MC reco information in the tables
  /// \param particlesMc is the table with MC particles
  /// \param vecDaughtersB is the vector with all daughter tracks (Jpsi daughters in first position)
  /// \param indexHfCandJpsi is the index of the Jpsi candidate
  /// \param selectedTracksBach is the map with the indices of selected bachelor pion tracks
  template <uint8_t DecChannel, typename CColl, typename PParticles, typename TTrack>
  void fillMcRecoInfo(CColl const& collision,
                      PParticles const& particlesMc,
                      std::vector<TTrack> const& vecDaughtersB,
                      const int64_t indexHfCandJpsi,
                      std::array<std::map<int64_t, int64_t>, 2> selectedTracksBach,
                      const int64_t indexCollisionMaxNumContrib)
  {

    // we check the MC matching to be stored
    int8_t sign{0}, flag{0}, channel{0};
    bool flagSwapped{false};
    int8_t flagWrongCollision{WrongCollisionType::None};
    int8_t debug{0};
    float motherPt{-1.f};

    if constexpr (DecChannel == DecayChannel::BplusToJpsiK) {
      // B+ → J/Psi K+ → (µ+µ-) K+
      int indexRec = -1;
      // We set acceptIncompleteReco to true to accept the case of bremsstrahlung
      indexRec = RecoDecay::getMatchedMCRec<false, false, true, true, true>(particlesMc, std::array{vecDaughtersB[0], vecDaughtersB[1], vecDaughtersB[2]}, Pdg::kBPlus, std::array{-kMuonMinus, +kMuonMinus, +kKPlus}, true, &sign, 2);
      if (indexRec > -1) {
        const auto& bParticle = particlesMc.rawIteratorAt(indexRec);
        std::vector<int> dauIndices{};
        const int8_t signB = sign;
        // Since J/Psi is self-conjugate, we need to set acceptAntiParticles to false
        if (RecoDecay::isMatchedMCGen(particlesMc, bParticle, signB * Pdg::kBPlus, std::array{+kJPsi, signB * kKPlus}, false, nullptr, 1, &dauIndices)) {
          const auto& jpsiPart = particlesMc.rawIteratorAt(dauIndices[0]);
          // Now we check that subtracting gammas from bremsstrahlung, the number of daughters of the J/Psi is 2 (µ+µ-)
          // In EVTGEN, bremmstralhung photons are considered as daughters of the J/Psi
          std::vector<int> jpsiDauPdgs{};
          for (const auto& dau : jpsiPart.template daughters_as<PParticles>()) {
            jpsiDauPdgs.push_back(dau.pdgCode());
          }
          if (jpsiDauPdgs.size() - std::count(jpsiDauPdgs.begin(), jpsiDauPdgs.end(), kGamma) == nProngsJpsi) {
            flag = signB * o2::hf_decay::hf_cand_beauty::BplusToJpsiKToMuMuK;
            auto const& kaonPart = vecDaughtersB[2].template mcParticle_as<PParticles>();
            if (std::abs(kaonPart.pdgCode()) == +kMuonMinus) {
              flagSwapped = true;
            }
          }
        }

        auto indexMother = RecoDecay::getMother(particlesMc, vecDaughtersB.back().template mcParticle_as<PParticles>(), Pdg::kBPlus, true);
        if (indexMother >= 0) {
          auto particleMother = particlesMc.rawIteratorAt(indexMother);
          motherPt = particleMother.pt();
          checkWrongCollision(particleMother, collision, indexCollisionMaxNumContrib, flagWrongCollision);
        }
      }

      // additional checks for correlated backgrounds
      if (checkDecayTypeMc) {
        // B+ → J/Psi K+ → (e+e-) K+
        if (!flag) {
          // We set acceptIncompleteReco to true to accept the case of bremsstrahlung
          indexRec = RecoDecay::getMatchedMCRec<false, false, true, true, true>(particlesMc, std::array{vecDaughtersB[0], vecDaughtersB[1], vecDaughtersB[2]}, Pdg::kBPlus, std::array{-kElectron, +kElectron, +kKPlus}, true, &sign, 2);
          if (indexRec > -1) {
            const auto& bParticle = particlesMc.rawIteratorAt(indexRec);
            std::vector<int> dauIndices{};
            const int8_t signB = sign;
            // Since J/Psi is self-conjugate, we need to set acceptAntiParticles to false
            if (RecoDecay::isMatchedMCGen(particlesMc, bParticle, signB * Pdg::kBPlus, std::array{+kJPsi, signB * kKPlus}, false, nullptr, 1, &dauIndices)) {
              const auto& jpsiPart = particlesMc.rawIteratorAt(dauIndices[0]);

              // Now we check that subtracting gammas from bremsstrahlung, the number of daughters of the J/Psi is 2 (e+e-)
              // In EVTGEN, bremmstralhung photons are considered as daughters of the J/Psi
              std::vector<int> jpsiDauPdgs{};
              for (const auto& dau : jpsiPart.template daughters_as<PParticles>()) {
                jpsiDauPdgs.push_back(dau.pdgCode());
              }
              if (jpsiDauPdgs.size() - std::count(jpsiDauPdgs.begin(), jpsiDauPdgs.end(), kGamma) == nProngsJpsi) {
                flag = signB * o2::hf_decay::hf_cand_beauty::BplusToJpsiKToEEK;
                auto const& kaonPart = vecDaughtersB[2].template mcParticle_as<PParticles>();
                if (std::abs(kaonPart.pdgCode()) == +kElectron) {
                  flagSwapped = true;
                }
              }
            }
          }
        }

        // Partly reconstructed decays, i.e. the 3 prongs have a common b-hadron ancestor
        // convention: final state particles are prong0,1,2
        if (!flag) {
          // b-hadron hypothesis
          std::array<int, 4> const bHadronMotherHypos = {Pdg::kB0, Pdg::kBPlus, Pdg::kBS, Pdg::kLambdaB0};

          for (const auto& bHadronMotherHypo : bHadronMotherHypos) {
            for (const auto& jpsiDau : std::array{kMuonMinus, kElectron}) {
              auto indexRecB = RecoDecay::getMatchedMCRec<false, false, true, true, true>(particlesMc, std::array{vecDaughtersB[0], vecDaughtersB[1]}, bHadronMotherHypo, std::array{-jpsiDau, +jpsiDau}, true, &sign, 2);
              auto signB = sign;
              auto indexRecJPsi = RecoDecay::getMatchedMCRec<false, false, true, true, true>(particlesMc, std::array{vecDaughtersB[0], vecDaughtersB[1]}, Pdg::kJPsi, std::array{-jpsiDau, +jpsiDau}, true, nullptr, 1);

              // check that the other prongs come from the same b-hadron
              int const index2Mother = RecoDecay::getMother(particlesMc, vecDaughtersB[2].mcParticle(), bHadronMotherHypo, true);
              if (indexRecB > -1 && indexRecJPsi > -1 && index2Mother > -1 && index2Mother == indexRecB) {
                flag = jpsiDau == kMuonMinus ? signB * partlyRecoDecayMapMuMu.at(std::abs(bHadronMotherHypo)) : signB * partlyRecoDecayMapEE.at(std::abs(bHadronMotherHypo));
                break;
              }
            }
            if (flag) {
              break;
            }
          }
        }
      }
      rowHfJpsiKMcRecReduced(indexHfCandJpsi, selectedTracksBach[0][vecDaughtersB[2].globalIndex()], flag, channel, flagWrongCollision, debug, motherPt, flagSwapped);
    } else if constexpr (DecChannel == DecayChannel::B0ToJpsiK0Star) {
      // B0 → J/Psi K0* → (µ+µ-) (K+pi-)
      int indexRec = -1;
      // We set acceptIncompleteReco to true to accept the case of bremsstrahlung
      indexRec = RecoDecay::getMatchedMCRec<false, false, true, true, true>(particlesMc, std::array{vecDaughtersB[0], vecDaughtersB[1], vecDaughtersB[2], vecDaughtersB[3]}, Pdg::kB0, std::array{-kMuonMinus, +kMuonMinus, +kKPlus, -kPiPlus}, true, &sign, 2);
      if (indexRec > -1) {
        const auto& bParticle = particlesMc.rawIteratorAt(indexRec);
        std::vector<int> dauIndices{};
        const int8_t signB = sign;
        // Since J/Psi is self-conjugate, we need to set acceptAntiParticles to false
        if (RecoDecay::isMatchedMCGen(particlesMc, bParticle, signB * Pdg::kB0, std::array{+kJPsi, signB * kKPlus, -1 * signB * kPiPlus}, false, nullptr, 2, &dauIndices) || RecoDecay::isMatchedMCGen(particlesMc, bParticle, signB * Pdg::kB0, std::array{+kJPsi, signB * kKPlus, -1 * signB * kPiPlus, +kGamma}, false, nullptr, 2, &dauIndices)) {
          const auto& jpsiPart = particlesMc.rawIteratorAt(dauIndices[0]);

          // Now we check that subtracting gammas from bremsstrahlung, the number of daughters of the J/Psi is 2 (µ+µ-)
          // In EVTGEN, bremmstralhung photons are considered as daughters of the J/Psi
          std::vector<int> jpsiDauPdgs{};
          for (const auto& dau : jpsiPart.template daughters_as<PParticles>()) {
            jpsiDauPdgs.push_back(dau.pdgCode());
          }
          if (jpsiDauPdgs.size() - std::count(jpsiDauPdgs.begin(), jpsiDauPdgs.end(), kGamma) == nProngsJpsi) {
            flag = signB * o2::hf_decay::hf_cand_beauty::B0ToJpsiPiKToMuMuPiK;
            const auto& kstarPart = particlesMc.rawIteratorAt(dauIndices[0] + 1);
            if (RecoDecay::isMatchedMCGen(particlesMc, kstarPart, Pdg::kK0Star892, std::array{+kKPlus, -kPiPlus}, true, nullptr, 1) || RecoDecay::isMatchedMCGen(particlesMc, kstarPart, signB * Pdg::kK0Star892, std::array{signB * kKPlus, -1 * signB * kPiPlus, +kGamma}, false, nullptr, 1)) {
              // we found the K* in the right decay channel, we check possible reflections
              channel = o2::hf_decay::hf_cand_beauty::B0ToJpsiKstar0;
              indexRec = RecoDecay::getMatchedMCRec<false, false, true, true, true>(particlesMc, std::array{vecDaughtersB[2], vecDaughtersB[3]}, Pdg::kK0Star892, std::array{+kKPlus, -kPiPlus}, true, nullptr, 1);
              // we also test pi(K)-mu swapping
              if (indexRec < 0) {
                indexRec = RecoDecay::getMatchedMCRec<false, false, true, true, true>(particlesMc, std::array{vecDaughtersB[0], vecDaughtersB[3]}, Pdg::kK0Star892, std::array{+kKPlus, -kPiPlus}, true, nullptr, 1);
                if (indexRec > -1) {
                  flagSwapped = true;
                }
              }
              if (indexRec < 0) {
                indexRec = RecoDecay::getMatchedMCRec<false, false, true, true, true>(particlesMc, std::array{vecDaughtersB[2], vecDaughtersB[1]}, Pdg::kK0Star892, std::array{+kKPlus, -kPiPlus}, true, nullptr, 1);
                if (indexRec > -1) {
                  flagSwapped = true;
                }
              }
            }
          }
        }

        auto indexMother = RecoDecay::getMother(particlesMc, vecDaughtersB.back().template mcParticle_as<PParticles>(), Pdg::kB0, true);
        if (indexMother >= 0) {
          auto particleMother = particlesMc.rawIteratorAt(indexMother);
          motherPt = particleMother.pt();
          checkWrongCollision(particleMother, collision, indexCollisionMaxNumContrib, flagWrongCollision);
        }
      }

      // additional checks for correlated backgrounds
      if (checkDecayTypeMc) {
        // B0 → J/Psi K*0 → (e+e-) K+pi-
        if (!flag) {
          indexRec = RecoDecay::getMatchedMCRec<false, false, true, true, true>(particlesMc, std::array{vecDaughtersB[0], vecDaughtersB[1], vecDaughtersB[2], vecDaughtersB[3]}, Pdg::kB0, std::array{-kElectron, +kElectron, +kKPlus, -kPiPlus}, true, &sign, 2);
          if (indexRec > -1) {
            const auto& bParticle = particlesMc.rawIteratorAt(indexRec);
            std::vector<int> dauIndices{};
            const int8_t signB = sign;

            // Since J/Psi is self-conjugate, we need to set acceptAntiParticles to false
            if (RecoDecay::isMatchedMCGen(particlesMc, bParticle, signB * Pdg::kB0, std::array{+kJPsi, signB * kKPlus, -1 * signB * kPiPlus}, false, nullptr, 2, &dauIndices) || RecoDecay::isMatchedMCGen(particlesMc, bParticle, signB * Pdg::kB0, std::array{+kJPsi, signB * kKPlus, -1 * signB * kPiPlus, +kGamma}, false, nullptr, 2, &dauIndices)) {
              const auto& jpsiPart = particlesMc.rawIteratorAt(dauIndices[0]);

              // Now we check that subtracting gammas from bremsstrahlung, the number of daughters of the J/Psi is 2 (e+e-)
              // In EVTGEN, bremmstralhung photons are considered as daughters of the J/Psi
              std::vector<int> jpsiDauPdgs{};
              for (const auto& dau : jpsiPart.template daughters_as<PParticles>()) {
                jpsiDauPdgs.push_back(dau.pdgCode());
              }
              if (jpsiDauPdgs.size() - std::count(jpsiDauPdgs.begin(), jpsiDauPdgs.end(), kGamma) == nProngsJpsi) {
                flag = signB * o2::hf_decay::hf_cand_beauty::B0ToJpsiPiKToEEPiK;
                const auto& kstarPart = particlesMc.rawIteratorAt(dauIndices[0] + 1);
                if (RecoDecay::isMatchedMCGen(particlesMc, kstarPart, Pdg::kK0Star892, std::array{+kKPlus, -kPiPlus}, true, nullptr, 1) || RecoDecay::isMatchedMCGen(particlesMc, kstarPart, signB * Pdg::kK0Star892, std::array{signB * kKPlus, -1 * signB * kPiPlus, +kGamma}, false, nullptr, 1)) {
                  // we found the K* in the right decay channel, we check possible reflections
                  channel = o2::hf_decay::hf_cand_beauty::B0ToJpsiKstar0;
                  indexRec = RecoDecay::getMatchedMCRec<false, false, true, true, true>(particlesMc, std::array{vecDaughtersB[2], vecDaughtersB[3]}, Pdg::kK0Star892, std::array{+kKPlus, -kPiPlus}, true, nullptr, 1);
                  // we also test pi(K)-e swapping
                  if (indexRec < 0) {
                    indexRec = RecoDecay::getMatchedMCRec<false, false, true, true, true>(particlesMc, std::array{vecDaughtersB[0], vecDaughtersB[3]}, Pdg::kK0Star892, std::array{+kKPlus, -kPiPlus}, true, nullptr, 1);
                    if (indexRec > -1) {
                      flagSwapped = true;
                    }
                  }
                  if (indexRec < 0) {
                    indexRec = RecoDecay::getMatchedMCRec<false, false, true, true, true>(particlesMc, std::array{vecDaughtersB[2], vecDaughtersB[1]}, Pdg::kK0Star892, std::array{+kKPlus, -kPiPlus}, true, nullptr, 1);
                    if (indexRec > -1) {
                      flagSwapped = true;
                    }
                  }
                }
              }
            }

            auto indexMother = RecoDecay::getMother(particlesMc, vecDaughtersB.back().template mcParticle_as<PParticles>(), Pdg::kB0, true);
            if (indexMother >= 0) {
              auto particleMother = particlesMc.rawIteratorAt(indexMother);
              motherPt = particleMother.pt();
              checkWrongCollision(particleMother, collision, indexCollisionMaxNumContrib, flagWrongCollision);
            }
          }
        }

        // Partly reconstructed decays, i.e. the 4 prongs have a common b-hadron ancestor
        // convention: final state particles are prong0,1,2,3
        if (!flag) {
          // b-hadron hypothesis
          std::array<int, 4> const bHadronMotherHypos = {Pdg::kB0, Pdg::kBPlus, Pdg::kBS, Pdg::kLambdaB0};

          for (const auto& bHadronMotherHypo : bHadronMotherHypos) {
            for (const auto& jpsiDau : std::array{kMuonMinus, kElectron}) {
              auto indexRecB = RecoDecay::getMatchedMCRec<false, false, true, true, true>(particlesMc, std::array{vecDaughtersB[0], vecDaughtersB[1]}, bHadronMotherHypo, std::array{-jpsiDau, +jpsiDau}, true, &sign, 2);
              auto signB = sign;
              auto indexRecJPsi = RecoDecay::getMatchedMCRec<false, false, true, true, true>(particlesMc, std::array{vecDaughtersB[0], vecDaughtersB[1]}, Pdg::kJPsi, std::array{-jpsiDau, +jpsiDau}, true, nullptr, 1);
              // check that the other prongs come from the same b-hadron
              int const index2Mother = RecoDecay::getMother(particlesMc, vecDaughtersB[2].mcParticle(), bHadronMotherHypo, true);
              int const index3Mother = RecoDecay::getMother(particlesMc, vecDaughtersB[3].mcParticle(), bHadronMotherHypo, true);
              if (indexRecB > -1 && indexRecJPsi > -1 && index2Mother > -1 && index3Mother > -1 && index2Mother == indexRecB && index3Mother == indexRecB) {
                flag = jpsiDau == kMuonMinus ? signB * partlyRecoDecayMapMuMu.at(std::abs(bHadronMotherHypo)) : signB * partlyRecoDecayMapEE.at(std::abs(bHadronMotherHypo));
                break;
              }
            }
            if (flag) {
              break;
            }
          }
        }
      }
      rowHfJpsiK0StarMcRecReduced(indexHfCandJpsi, selectedTracksBach[0][vecDaughtersB[2].globalIndex()], selectedTracksBach[1][vecDaughtersB[3].globalIndex()], flag, channel, flagWrongCollision, debug, motherPt, flagSwapped);
    } else if constexpr (DecChannel == DecayChannel::BsToJpsiPhi) {
      // Bs → J/Psi phi → (µ+µ-) (K+K-)
      int indexRec = -1;
      // We set acceptIncompleteReco to true to accept the case of bremsstrahlung
      indexRec = RecoDecay::getMatchedMCRec<false, false, true, true, true>(particlesMc, std::array{vecDaughtersB[0], vecDaughtersB[1], vecDaughtersB[2], vecDaughtersB[3]}, Pdg::kBS, std::array{-kMuonMinus, +kMuonMinus, +kKPlus, -kKPlus}, true, &sign, 2);
      if (indexRec > -1) {
        const auto& bParticle = particlesMc.rawIteratorAt(indexRec);
        std::vector<int> dauIndices{};
        const int8_t signB = sign;
        // Since J/Psi and phi are self-conjugate, we need to set acceptAntiParticles to false
        if (RecoDecay::isMatchedMCGen(particlesMc, bParticle, signB * Pdg::kBS, std::array{+kJPsi, +kKPlus, -kKPlus}, false, nullptr, 2, &dauIndices) || RecoDecay::isMatchedMCGen(particlesMc, bParticle, signB * Pdg::kBS, std::array{+kJPsi, +kKPlus, -kKPlus, +kGamma}, false, nullptr, 2, &dauIndices)) {
          const auto& jpsiPart = particlesMc.rawIteratorAt(dauIndices[0]);

          // Now we check that subtracting gammas from bremsstrahlung, the number of daughters of the J/Psi is 2 (e+e-)
          // In EVTGEN, bremmstralhung photons are considered as daughters of the J/Psi
          std::vector<int> jpsiDauPdgs{};
          for (const auto& dau : jpsiPart.template daughters_as<PParticles>()) {
            jpsiDauPdgs.push_back(dau.pdgCode());
          }
          if (jpsiDauPdgs.size() - std::count(jpsiDauPdgs.begin(), jpsiDauPdgs.end(), kGamma) == nProngsJpsi) {
            flag = signB * o2::hf_decay::hf_cand_beauty::BsToJpsiKKToMuMuKK;
            indexRec = RecoDecay::getMatchedMCRec<false, false, false, true, true>(particlesMc, std::array{vecDaughtersB[2], vecDaughtersB[3]}, Pdg::kPhi, std::array{+kKPlus, -kKPlus}, true, &sign, 1);
            if (indexRec < 0) {
              indexRec = RecoDecay::getMatchedMCRec<false, false, false, true, true>(particlesMc, std::array{vecDaughtersB[0], vecDaughtersB[3]}, Pdg::kPhi, std::array{+kKPlus, -kKPlus}, true, &sign, 1);
              if (indexRec > -1) {
                flagSwapped = true;
              }
            }
            if (indexRec < 0) {
              indexRec = RecoDecay::getMatchedMCRec<false, false, false, true, true>(particlesMc, std::array{vecDaughtersB[2], vecDaughtersB[1]}, Pdg::kPhi, std::array{+kKPlus, -kKPlus}, true, &sign, 1);
              if (indexRec > -1) {
                flagSwapped = true;
              }
            }
            if (indexRec > -1) {
              channel = o2::hf_decay::hf_cand_beauty::BsToJpsiPhi;
            }
          }
        }

        auto indexMother = RecoDecay::getMother(particlesMc, vecDaughtersB.back().template mcParticle_as<PParticles>(), Pdg::kBS, true);
        if (indexMother >= 0) {
          auto particleMother = particlesMc.rawIteratorAt(indexMother);
          motherPt = particleMother.pt();
          checkWrongCollision(particleMother, collision, indexCollisionMaxNumContrib, flagWrongCollision);
        }
      }

      // additional checks for correlated backgrounds
      if (checkDecayTypeMc) {
        // Bs → J/Psi phi → (e+e-) K+K-
        if (!flag) {
          indexRec = RecoDecay::getMatchedMCRec<false, false, true, true, true>(particlesMc, std::array{vecDaughtersB[0], vecDaughtersB[1], vecDaughtersB[2], vecDaughtersB[3]}, Pdg::kBS, std::array{-kElectron, +kElectron, +kKPlus, -kKPlus}, true, &sign, 2);
          if (indexRec > -1) {
            const auto& bParticle = particlesMc.rawIteratorAt(indexRec);
            std::vector<int> dauIndices{};
            const int8_t signB = sign;

            // Since J/Psi and phi are self-conjugate, we need to set acceptAntiParticles to false
            if (RecoDecay::isMatchedMCGen(particlesMc, bParticle, signB * Pdg::kBS, std::array{+kJPsi, +kKPlus, -kKPlus}, false, nullptr, 2, &dauIndices) || RecoDecay::isMatchedMCGen(particlesMc, bParticle, signB * Pdg::kBS, std::array{+kJPsi, +kKPlus, -kKPlus, +kGamma}, false, nullptr, 2, &dauIndices)) {
              const auto& jpsiPart = particlesMc.rawIteratorAt(dauIndices[0]);

              // Now we check that subtracting gammas from bremsstrahlung, the number of daughters of the J/Psi is 2 (e+e-)
              // In EVTGEN, bremmstralhung photons are considered as daughters of the J/Psi
              std::vector<int> jpsiDauPdgs{};
              for (const auto& dau : jpsiPart.template daughters_as<PParticles>()) {
                jpsiDauPdgs.push_back(dau.pdgCode());
              }
              if (jpsiDauPdgs.size() - std::count(jpsiDauPdgs.begin(), jpsiDauPdgs.end(), kGamma) == nProngsJpsi) {
                flag = signB * o2::hf_decay::hf_cand_beauty::BsToJpsiKKToEEKK;
                indexRec = RecoDecay::getMatchedMCRec<false, false, false, true, true>(particlesMc, std::array{vecDaughtersB[2], vecDaughtersB[3]}, Pdg::kPhi, std::array{+kKPlus, -kKPlus}, true, &sign, 1);
                if (indexRec < 0) {
                  indexRec = RecoDecay::getMatchedMCRec<false, false, false, true, true>(particlesMc, std::array{vecDaughtersB[0], vecDaughtersB[3]}, Pdg::kPhi, std::array{+kKPlus, -kKPlus}, true, &sign, 1);
                  if (indexRec > -1) {
                    flagSwapped = true;
                  }
                }
                if (indexRec < 0) {
                  indexRec = RecoDecay::getMatchedMCRec<false, false, false, true, true>(particlesMc, std::array{vecDaughtersB[2], vecDaughtersB[1]}, Pdg::kPhi, std::array{+kKPlus, -kKPlus}, true, &sign, 1);
                  if (indexRec > -1) {
                    flagSwapped = true;
                  }
                }
                if (indexRec > -1) {
                  channel = o2::hf_decay::hf_cand_beauty::BsToJpsiPhi;
                }
              }
            }

            auto indexMother = RecoDecay::getMother(particlesMc, vecDaughtersB.back().template mcParticle_as<PParticles>(), Pdg::kBS, true);
            if (indexMother >= 0) {
              auto particleMother = particlesMc.rawIteratorAt(indexMother);
              motherPt = particleMother.pt();
              checkWrongCollision(particleMother, collision, indexCollisionMaxNumContrib, flagWrongCollision);
            }
          }
        }

        // Partly reconstructed decays, i.e. the 4 prongs have a common b-hadron ancestor
        // convention: final state particles are prong0,1,2,3
        if (!flag) {
          // b-hadron hypothesis
          std::array<int, 4> const bHadronMotherHypos = {Pdg::kB0, Pdg::kBPlus, Pdg::kBS, Pdg::kLambdaB0};

          for (const auto& bHadronMotherHypo : bHadronMotherHypos) {
            for (const auto& jpsiDau : std::array{kMuonMinus, kElectron}) {
              auto indexRecB = RecoDecay::getMatchedMCRec<false, false, true, true, true>(particlesMc, std::array{vecDaughtersB[0], vecDaughtersB[1]}, bHadronMotherHypo, std::array{-jpsiDau, +jpsiDau}, true, &sign, 2);
              auto signB = sign;
              auto indexRecJPsi = RecoDecay::getMatchedMCRec<false, false, true, true, true>(particlesMc, std::array{vecDaughtersB[0], vecDaughtersB[1]}, Pdg::kJPsi, std::array{-jpsiDau, +jpsiDau}, true, nullptr, 1);

              // check that the other prongs come from the same b-hadron
              int const index2Mother = RecoDecay::getMother(particlesMc, vecDaughtersB[2].mcParticle(), bHadronMotherHypo, true);
              int const index3Mother = RecoDecay::getMother(particlesMc, vecDaughtersB[3].mcParticle(), bHadronMotherHypo, true);
              if (indexRecB > -1 && indexRecJPsi > -1 && index2Mother > -1 && index3Mother > -1 && index2Mother == indexRecB && index3Mother == indexRecB) {
                flag = jpsiDau == kMuonMinus ? signB * partlyRecoDecayMapMuMu.at(std::abs(bHadronMotherHypo)) : signB * partlyRecoDecayMapEE.at(std::abs(bHadronMotherHypo));
                break;
              }
            }
            if (flag) {
              break;
            }
          }
        }
      }
      rowHfJpsiPhiMcRecReduced(indexHfCandJpsi, selectedTracksBach[0][vecDaughtersB[2].globalIndex()], selectedTracksBach[1][vecDaughtersB[3].globalIndex()], flag, channel, flagWrongCollision, debug, motherPt, flagSwapped);
    }
  }

  /// Calculates the index of the collision with the maximum number of contributions.
  ///\param collisions are the collisions to search through.
  ///\return The index of the collision with the maximum number of contributions.
  template <typename CColl>
  int64_t getIndexCollisionMaxNumContrib(const CColl& collisions)
  {
    unsigned maxNumContrib = 0;
    int64_t indexCollisionMaxNumContrib = -1;
    for (const auto& collision : collisions) {
      if (collision.numContrib() > maxNumContrib) {
        maxNumContrib = collision.numContrib();
        indexCollisionMaxNumContrib = collision.globalIndex();
      }
    }
    return indexCollisionMaxNumContrib;
  }

  template <uint8_t DecChannel>
  void runMcGen(soa::Join<aod::McCollisions, aod::MultsExtraMC>::iterator const& mcCollision,
                aod::McParticles const& particlesMc,
                CollisionsWCMcLabels const& collisions,
                BCsInfo const&)
  {
    // Check event selection
    float centDummy{-1.f}, centFT0C{-1.f}, centFT0M{-1.f};
    const auto collSlice = collisions.sliceBy(colPerMcCollision, mcCollision.globalIndex());
    auto hfRejMap = hfEvSelMc.getHfMcCollisionRejectionMask<BCsInfo, o2::hf_centrality::CentralityEstimator::None>(mcCollision, collSlice, centDummy);
    if (skipRejectedCollisions && hfRejMap != 0) {
      return;
    }

    const auto mcParticlesPerMcColl = particlesMc.sliceBy(mcParticlesPerMcCollision, mcCollision.globalIndex());

    // Match generated particles.
    for (int iPart{0}; iPart < mcParticlesPerMcColl.size(); ++iPart) {
      const auto particle = mcParticlesPerMcColl.iteratorAt(iPart);
      int8_t sign = particle.pdgCode() > 0 ? 1 : -1;
      int8_t flag{0}, channel{0};
      if constexpr (DecChannel == DecayChannel::BplusToJpsiK) {
        // B+ → J/Psi K+ → (µ+µ-) K+
        // Since J/Psi is self-conjugate, we need to set acceptAntiParticles to false
        if (RecoDecay::isMatchedMCGen(particlesMc, particle, sign * Pdg::kBPlus, std::array{static_cast<int>(Pdg::kJPsi), sign * kKPlus}, false)) {
          // Match J/Psi -> µ+µ-
          const auto& jpsiPart = particlesMc.rawIteratorAt(particle.daughtersIds().front());
          // Now we check that subtracting gammas from bremsstrahlung, the number of daughters of the J/Psi is 2 (µ+µ-)
          // In EVTGEN, bremmstralhung photons are considered as daughters of the J/Psi
          std::vector<int> jpsiDauPdgs{};
          for (const auto& dau : jpsiPart.template daughters_as<aod::McParticles>()) {
            jpsiDauPdgs.push_back(dau.pdgCode());
          }
          if (std::count(jpsiDauPdgs.begin(), jpsiDauPdgs.end(), kMuonMinus) == 1 && std::count(jpsiDauPdgs.begin(), jpsiDauPdgs.end(), -kMuonMinus) == 1 && jpsiDauPdgs.size() - std::count(jpsiDauPdgs.begin(), jpsiDauPdgs.end(), kGamma) == nProngsJpsi) {
            flag = sign * o2::hf_decay::hf_cand_beauty::BplusToJpsiKToMuMuK;
          }
        }

        // save information for B+ task
        if (std::abs(flag) != o2::hf_decay::hf_cand_beauty::BplusToJpsiKToMuMuK) {
          continue;
        }

        auto ptParticle = particle.pt();
        auto yParticle = RecoDecay::y(particle.pVector(), MassBPlus);
        auto etaParticle = particle.eta();

        std::array<float, 2> ptProngs{};
        std::array<float, 2> yProngs{};
        std::array<float, 2> etaProngs{};
        int counter = 0;
        for (const auto& daught : particle.daughters_as<aod::McParticles>()) {
          ptProngs[counter] = daught.pt();
          etaProngs[counter] = daught.eta();
          yProngs[counter] = RecoDecay::y(daught.pVector(), pdg->Mass(daught.pdgCode()));
          counter++;
        }
        rowHfBpMcGenReduced(flag, channel, ptParticle, yParticle, etaParticle,
                            ptProngs[0], yProngs[0], etaProngs[0],
                            ptProngs[1], yProngs[1], etaProngs[1], hfRejMap, centFT0C, centFT0M);
      } else if constexpr (DecChannel == DecayChannel::B0ToJpsiK0Star) {
        // B0 → J/Psi K*0 → (µ+µ-) (K+pi-)
        // Since J/Psi is self-conjugate, we need to set acceptAntiParticles to false
        if (RecoDecay::isMatchedMCGen(particlesMc, particle, sign * Pdg::kB0, std::array{static_cast<int>(Pdg::kJPsi), sign * kKPlus, -1 * sign * kPiPlus}, false, nullptr, 2) || RecoDecay::isMatchedMCGen(particlesMc, particle, sign * Pdg::kB0, std::array{static_cast<int>(Pdg::kJPsi), sign * kKPlus, -1 * sign * kPiPlus, +kGamma}, false, nullptr, 2)) {
          // Match J/Psi -> µ+µ- and K*0 -> K+pi-
          const auto& jpsiPart = particlesMc.rawIteratorAt(particle.daughtersIds().front());
          // Now we check that subtracting gammas from bremsstrahlung, the number of daughters of the J/Psi is 2 (µ+µ-)
          // In EVTGEN bremmstralhung photons are considered as daughters of the J/Psi
          // Same happens for the K*0
          std::vector<int> jpsiDauPdgs{};
          for (const auto& dau : jpsiPart.template daughters_as<aod::McParticles>()) {
            jpsiDauPdgs.push_back(dau.pdgCode());
          }
          if (std::count(jpsiDauPdgs.begin(), jpsiDauPdgs.end(), kMuonMinus) == 1 && std::count(jpsiDauPdgs.begin(), jpsiDauPdgs.end(), -kMuonMinus) == 1 && jpsiDauPdgs.size() - std::count(jpsiDauPdgs.begin(), jpsiDauPdgs.end(), kGamma) == nProngsJpsi) {
            flag = sign * o2::hf_decay::hf_cand_beauty::B0ToJpsiPiKToMuMuPiK;
            // Check K*0 -> K+pi-
            const auto& kStarPart = particlesMc.rawIteratorAt(particle.daughtersIds().back());
            if (RecoDecay::isMatchedMCGen(particlesMc, kStarPart, static_cast<int>(Pdg::kK0Star892), std::array{+kKPlus, -kPiPlus}, true) || RecoDecay::isMatchedMCGen(particlesMc, kStarPart, sign * static_cast<int>(Pdg::kK0Star892), std::array{sign * kKPlus, -1 * sign * kPiPlus, +kGamma}, false)) {
              channel = o2::hf_decay::hf_cand_beauty::B0ToJpsiKstar0;
            }
          }
        }

        // save information for B0 task
        if (std::abs(flag) != o2::hf_decay::hf_cand_beauty::B0ToJpsiPiKToMuMuPiK) {
          continue;
        }

        auto ptParticle = particle.pt();
        auto yParticle = RecoDecay::y(particle.pVector(), MassB0);
        auto etaParticle = particle.eta();

        std::array<float, 2> ptProngs{};
        std::array<float, 2> yProngs{};
        std::array<float, 2> etaProngs{};
        int counter = 0;
        for (const auto& daught : particle.daughters_as<aod::McParticles>()) {
          ptProngs[counter] = daught.pt();
          etaProngs[counter] = daught.eta();
          yProngs[counter] = RecoDecay::y(daught.pVector(), pdg->Mass(daught.pdgCode()));
          counter++;
        }
        rowHfB0McGenReduced(flag, channel, ptParticle, yParticle, etaParticle,
                            ptProngs[0], yProngs[0], etaProngs[0],
                            ptProngs[1], yProngs[1], etaProngs[1], hfRejMap, centFT0C, centFT0M);
      } else if constexpr (DecChannel == DecayChannel::BsToJpsiPhi) {
        // Bs → J/Psi phi → (µ+µ-) (K+K-)
        // Since J/Psi is self-conjugate, we need to set acceptAntiParticles to false
        if (RecoDecay::isMatchedMCGen(particlesMc, particle, sign * Pdg::kBS, std::array{static_cast<int>(Pdg::kJPsi), sign * kKPlus, -1 * sign * kKPlus}, false, nullptr, 2) || RecoDecay::isMatchedMCGen(particlesMc, particle, sign * Pdg::kBS, std::array{static_cast<int>(Pdg::kJPsi), sign * kKPlus, -1 * sign * kKPlus, +kGamma}, false, nullptr, 2)) {
          // Match J/Psi -> µ+µ- and phi -> K+K-
          const auto& jpsiPart = particlesMc.rawIteratorAt(particle.daughtersIds().front());
          // Now we check that subtracting gammas from bremsstrahlung, the number of daughters of the J/Psi is 2 (µ+µ-)
          // In EVTGEN, bremmstralhung photons are considered as daughters of the J/Psi
          std::vector<int> jpsiDauPdgs{};
          for (const auto& dau : jpsiPart.template daughters_as<aod::McParticles>()) {
            jpsiDauPdgs.push_back(dau.pdgCode());
          }
          if (std::count(jpsiDauPdgs.begin(), jpsiDauPdgs.end(), kMuonMinus) == 1 && std::count(jpsiDauPdgs.begin(), jpsiDauPdgs.end(), -kMuonMinus) == 1 && jpsiDauPdgs.size() - std::count(jpsiDauPdgs.begin(), jpsiDauPdgs.end(), kGamma) == nProngsJpsi) {
            flag = sign * o2::hf_decay::hf_cand_beauty::BsToJpsiKKToMuMuKK;
            // Check phi -> K+K-
            const auto& phiPart = particlesMc.rawIteratorAt(particle.daughtersIds().back());
            if (RecoDecay::isMatchedMCGen(particlesMc, phiPart, static_cast<int>(Pdg::kPhi), std::array{-kKPlus, +kKPlus}, false) || RecoDecay::isMatchedMCGen(particlesMc, phiPart, static_cast<int>(Pdg::kPhi), std::array{-kKPlus, +kKPlus, +kGamma}, false)) {
              channel = o2::hf_decay::hf_cand_beauty::BsToJpsiPhi;
            }
          }
        }

        // save information for Bs task
        if (std::abs(flag) != o2::hf_decay::hf_cand_beauty::BsToJpsiKKToMuMuKK) {
          continue;
        }

        auto ptParticle = particle.pt();
        auto yParticle = RecoDecay::y(particle.pVector(), MassBS);
        auto etaParticle = particle.eta();

        std::array<float, 2> ptProngs{};
        std::array<float, 2> yProngs{};
        std::array<float, 2> etaProngs{};
        int counter = 0;
        for (const auto& daught : particle.daughters_as<aod::McParticles>()) {
          ptProngs[counter] = daught.pt();
          etaProngs[counter] = daught.eta();
          yProngs[counter] = RecoDecay::y(daught.pVector(), pdg->Mass(daught.pdgCode()));
          counter++;
        }
        rowHfBsMcGenReduced(flag, channel, ptParticle, yParticle, etaParticle,
                            ptProngs[0], yProngs[0], etaProngs[0],
                            ptProngs[1], yProngs[1], etaProngs[1], hfRejMap, centFT0C, centFT0M);
      }
    } // gen
  }

  // Jpsi candidate selection
  template <bool DoMc, uint8_t DecChannel, typename Coll, typename JpsiCands, typename TTracks, typename PParticles, typename BBCs>
  void runDataCreation(Coll const& collision,
                       JpsiCands const& candsJpsi,
                       aod::TrackAssoc const& trackIndices,
                       TTracks const&,
                       PParticles const& particlesMc,
                       uint64_t const& indexCollisionMaxNumContrib,
                       BBCs const&,
                       int& zvtxColl,
                       int& sel8Coll,
                       int& zvtxAndSel8Coll,
                       int& zvtxAndSel8CollAndSoftTrig,
                       int& allSelColl)
  {

    registry.fill(HIST("hEvents"), 1 + Event::Processed);
    const auto hfRejMap = o2::hf_evsel::getEvSel<true, o2::hf_centrality::CentralityEstimator::None, BBCs>(collision, hfEvSel, zvtxColl, sel8Coll, zvtxAndSel8Coll, zvtxAndSel8CollAndSoftTrig, allSelColl, ccdb, registry);
    if (skipRejectedCollisions && hfRejMap != 0) {
      return;
    }

    // helpers for ReducedTables filling
    int const indexHfReducedCollision = hfReducedCollision.lastIndex() + 1;
    // std::map where the key is the track.globalIndex() and
    // the value is the track index in the table of the selected tracks
    std::map<int64_t, int64_t> selectedTracksBach;
    std::map<int64_t, int64_t> selectedTracksBach2; // for the second daughter (for B0 and Bs)

    bool fillHfReducedCollision = false;

    auto primaryVertex = getPrimaryVertex(collision);

    // Set the magnetic field from ccdb.
    // The static instance of the propagator was already modified in the HFTrackIndexSkimCreator,
    // but this is not true when running on Run2 data/MC already converted into AO2Ds.
    auto bc = collision.template bc_as<BBCs>();
    if (runNumber != bc.runNumber()) {
      LOG(info) << ">>>>>>>>>>>> Current run number: " << runNumber;
      auto* grpo = ccdb->getForTimeStamp<o2::parameters::GRPMagField>(ccdbPathGrpMag, bc.timestamp());
      if (grpo == nullptr) {
        LOGF(fatal, "Run 3 GRP object (type o2::parameters::GRPMagField) is not available in CCDB for run=%d at timestamp=%llu", bc.runNumber(), bc.timestamp());
      }
      o2::base::Propagator::initFieldFromGRP(grpo);
      bz = o2::base::Propagator::Instance()->getNominalBz();
      LOG(info) << ">>>>>>>>>>>> Magnetic field: " << bz;
      runNumber = bc.runNumber();
    }
    df2.setBz(bz);
    if constexpr (DecChannel == DecayChannel::BplusToJpsiK) {
      df3.setBz(bz);
    } else {
      df4.setBz(bz);
    }

    auto thisCollId = collision.globalIndex();
    // looping over 2-prong candidates
    for (const auto& candidate : candsJpsi) {

      // Apply the selections on the J/Psi candidates
      registry.fill(HIST("hSelectionsJpsi"), 1, candidate.pt());

      if (!TESTBIT(candidate.hfflag(), aod::hf_cand_2prong::DecayType::JpsiToMuMu)) {
        continue;
      }
      registry.fill(HIST("hSelectionsJpsi"), 2 + aod::SelectionStep::RecoSkims, candidate.pt());

      auto trackPos = candidate.template prong0_as<TTracks>(); // positive daughter
      auto trackNeg = candidate.template prong1_as<TTracks>(); // negative daughter

      auto trackPosParCov = getTrackParCov(trackPos);
      auto trackNegParCov = getTrackParCov(trackNeg);

      std::vector<typename TTracks::iterator> jPsiDauTracks{trackPos, trackNeg};

      auto dca0 = o2::dataformats::DCA(jPsiDauTracks[0].dcaXY(), jPsiDauTracks[0].dcaZ(), jPsiDauTracks[0].cYY(), jPsiDauTracks[0].cZY(), jPsiDauTracks[0].cZZ());
      auto dca1 = o2::dataformats::DCA(jPsiDauTracks[1].dcaXY(), jPsiDauTracks[1].dcaZ(), jPsiDauTracks[1].cYY(), jPsiDauTracks[1].cZY(), jPsiDauTracks[1].cZZ());

      // repropagate tracks to this collision if needed
      if (jPsiDauTracks[0].collisionId() != thisCollId) {
        trackPosParCov.propagateToDCA(primaryVertex, bz, &dca0);
      }

      if (jPsiDauTracks[1].collisionId() != thisCollId) {
        trackNegParCov.propagateToDCA(primaryVertex, bz, &dca1);
      }

      // ---------------------------------
      // reconstruct J/Psi candidate secondary vertex
      std::array<float, 3> pVecJpsi{};
      registry.fill(HIST("hFitCandidatesJpsi"), SVFitting::BeforeFit);
      try {
        if (df2.process(trackPosParCov, trackNegParCov) == 0) {
          continue;
        }
      } catch (const std::runtime_error& error) {
        LOG(info) << "Run time error found: " << error.what() << ". DCAFitterN cannot work, skipping the candidate.";
        registry.fill(HIST("hFitCandidatesJpsi"), SVFitting::Fail);
        continue;
      }
      registry.fill(HIST("hFitCandidatesJpsi"), SVFitting::FitOk);

      // topological selection
      if (!selectionTopol(candidate, trackPos, trackNeg)) {
        continue;
      }
      registry.fill(HIST("hSelectionsJpsi"), 2 + aod::SelectionStep::RecoTopol, candidate.pt());

      // PID selection
      if (!isSelectedJpsiDauPid(trackPos) || !isSelectedJpsiDauPid(trackNeg)) {
        continue;
      }
      registry.fill(HIST("hSelectionsJpsi"), 2 + aod::SelectionStep::RecoPID, candidate.pt());

      int const indexHfCandJpsi = hfJpsi.lastIndex() + 1;
      float invMassJpsi = HfHelper::invMassJpsiToMuMu(candidate);
      registry.fill(HIST("hMassJpsi"), invMassJpsi);
      registry.fill(HIST("hPtJpsi"), candidate.pt());
      registry.fill(HIST("hCpaJpsi"), candidate.cpa());

      bool fillHfCandJpsi = false;

      // TODO: add single track information (min eta, min ITS/TPC clusters, etc.)
      double invMass2JpsiHad{0.};
      for (const auto& trackId : trackIndices) {
        auto trackBach = trackId.template track_as<TTracks>();

        // apply selections on bachelor tracks
        auto trackParCovBach = getTrackParCov(trackBach);
        std::array<float, 2> dcaBach{trackBach.dcaXY(), trackBach.dcaZ()};
        std::array<float, 3> pVecBach = trackBach.pVector();
        if (trackBach.collisionId() != thisCollId) {
          o2::base::Propagator::Instance()->propagateToDCABxByBz({collision.posX(), collision.posY(), collision.posZ()}, trackParCovBach, 2.f, noMatCorr, &dcaBach);
          getPxPyPz(trackParCovBach, pVecBach);
        }

        // apply selections on bachelor tracks
        if (!isTrackSelected(trackBach, trackParCovBach, dcaBach, jPsiDauTracks)) {
          continue;
        }

        if constexpr (DecChannel == DecayChannel::BplusToJpsiK) {
          registry.fill(HIST("hPtKaon"), trackParCovBach.getPt());

          registry.fill(HIST("hFitCandidatesBPlus"), SVFitting::BeforeFit);
          try {
            if (df3.process(trackPosParCov, trackNegParCov, trackParCovBach) == 0) {
              continue;
            }
          } catch (const std::runtime_error& error) {
            LOG(info) << "Run time error found: " << error.what() << ". DCAFitterN cannot work, skipping the candidate.";
            registry.fill(HIST("hFitCandidatesBPlus"), SVFitting::Fail);
            continue;
          }
          registry.fill(HIST("hFitCandidatesBPlus"), SVFitting::FitOk);

          std::array<float, 3> pVecBPlus{}, pVec0{}, pVec1{}, pVec2{};

          auto secondaryVertexBPlus = df3.getPCACandidate();
          df3.getTrack(0).getPxPyPzGlo(pVec0);
          df3.getTrack(1).getPxPyPzGlo(pVec1);
          df3.getTrack(2).getPxPyPzGlo(pVec2);
          pVecBPlus = RecoDecay::pVec(pVec0, pVec1, pVec2);
          pVecJpsi = RecoDecay::pVec(pVec0, pVec1);

          if (!isBSelected(pVecBPlus, secondaryVertexBPlus, collision)) {
            continue;
          }
          // compute invariant mass square and apply selection
          invMass2JpsiHad = RecoDecay::m2(std::array{pVecJpsi, pVec2}, std::array{MassJPsi, MassKPlus});
          if ((invMass2JpsiHad < invMass2JpsiHadMin) || (invMass2JpsiHad > invMass2JpsiHadMax)) {
            continue;
          }
          registry.fill(HIST("hMassJpsiKaon"), std::sqrt(invMass2JpsiHad));

          // fill Kaon tracks table
          // if information on track already stored, go to next track
          if (!selectedTracksBach.contains(trackBach.globalIndex())) {
            hfTrackLfDau0(trackBach.globalIndex(), indexHfReducedCollision,
                          trackParCovBach.getX(), trackParCovBach.getAlpha(),
                          trackParCovBach.getY(), trackParCovBach.getZ(), trackParCovBach.getSnp(),
                          trackParCovBach.getTgl(), trackParCovBach.getQ2Pt(),
                          trackBach.itsNCls(), trackBach.tpcNClsCrossedRows(), trackBach.tpcChi2NCl(), trackBach.itsChi2NCl(),
                          trackBach.hasTPC(), trackBach.hasTOF(),
                          trackBach.tpcNSigmaPi(), trackBach.tofNSigmaPi(),
                          trackBach.tpcNSigmaKa(), trackBach.tofNSigmaKa(),
                          trackBach.tpcNSigmaPr(), trackBach.tofNSigmaPr());
            hfTrackCovLfDau0(trackParCovBach.getSigmaY2(), trackParCovBach.getSigmaZY(), trackParCovBach.getSigmaZ2(),
                             trackParCovBach.getSigmaSnpY(), trackParCovBach.getSigmaSnpZ(),
                             trackParCovBach.getSigmaSnp2(), trackParCovBach.getSigmaTglY(), trackParCovBach.getSigmaTglZ(),
                             trackParCovBach.getSigmaTglSnp(), trackParCovBach.getSigmaTgl2(),
                             trackParCovBach.getSigma1PtY(), trackParCovBach.getSigma1PtZ(), trackParCovBach.getSigma1PtSnp(),
                             trackParCovBach.getSigma1PtTgl(), trackParCovBach.getSigma1Pt2());
            // add trackBach.globalIndex() to a list
            // to keep memory of the pions filled in the table and avoid refilling them if they are paired to another Jpsi candidate
            // and keep track of their index in hfTrackLfDau0 for McRec purposes
            selectedTracksBach[trackBach.globalIndex()] = hfTrackLfDau0.lastIndex();
          }

          if constexpr (DoMc) {
            std::vector<typename TTracks::iterator> beautyHadDauTracks{};
            beautyHadDauTracks.reserve(jPsiDauTracks.size());
            for (const auto& track : jPsiDauTracks) {
              beautyHadDauTracks.push_back(track);
            }
            beautyHadDauTracks.push_back(trackBach);
            fillMcRecoInfo<DecayChannel::BplusToJpsiK>(collision, particlesMc, beautyHadDauTracks, indexHfCandJpsi, std::array<std::map<int64_t, int64_t>, 2>{selectedTracksBach}, indexCollisionMaxNumContrib);
          }
          fillHfCandJpsi = true;
        } else if constexpr (DecChannel == DecayChannel::B0ToJpsiK0Star) {
          for (auto trackBachId2 = trackId + 1; trackBachId2 != trackIndices.end(); ++trackBachId2) {
            auto trackBach2 = trackBachId2.template track_as<TTracks>();
            if (trackBach.sign() == trackBach2.sign()) {
              continue;
            }
            auto trackBach2ParCov = getTrackParCov(trackBach2);

            std::array<float, 2> dcaBach2{trackBach2.dcaXY(), trackBach2.dcaZ()};
            std::array<float, 3> pVecBach2 = trackBach2.pVector();
            if (trackBach2.collisionId() != thisCollId) {
              o2::base::Propagator::Instance()->propagateToDCABxByBz({collision.posX(), collision.posY(), collision.posZ()}, trackBach2ParCov, 2.f, noMatCorr, &dcaBach2);
              getPxPyPz(trackBach2ParCov, pVecBach2);
            }

            // apply selections on bachelor tracks
            if (!isTrackSelected(trackBach2, trackBach2ParCov, dcaBach2, jPsiDauTracks)) {
              continue;
            }
            std::array<float, 3> pVec2{trackBach.pVector()}, pVec3{trackBach2.pVector()};
            auto invMassPiK = RecoDecay::m(std::array{pVec2, pVec3}, std::array{MassPiPlus, MassKPlus});
            auto invMassKPi = RecoDecay::m(std::array{pVec2, pVec3}, std::array{MassKPlus, MassPiPlus});
            bool isK0StarPiK = std::abs(invMassPiK - MassK0Star892) < deltaMK0StarMax;
            bool isK0StarKPi = std::abs(invMassKPi - MassK0Star892) < deltaMK0StarMax;

            if (!isK0StarPiK && !isK0StarKPi) {
              continue;
            }

            // ---------------------------------
            // reconstruct B0 candidate secondary vertex

            registry.fill(HIST("hFitCandidatesB0"), SVFitting::BeforeFit);
            try {
              if (df4.process(trackPosParCov, trackNegParCov, trackParCovBach, trackBach2ParCov) == 0) {
                continue;
              }
            } catch (const std::runtime_error& error) {
              LOG(info) << "Run time error found: " << error.what() << ". DCAFitterN cannot work, skipping the candidate.";
              registry.fill(HIST("hFitCandidatesB0"), SVFitting::Fail);
              continue;
            }
            registry.fill(HIST("hFitCandidatesB0"), SVFitting::FitOk);

            std::array<float, 3> pVecB0{}, pVec0{}, pVec1{}, pVecK0Star{};

            auto secondaryVertexB0 = df4.getPCACandidate();
            df4.getTrack(0).getPxPyPzGlo(pVec0);
            df4.getTrack(1).getPxPyPzGlo(pVec1);
            df4.getTrack(2).getPxPyPzGlo(pVec2);
            df4.getTrack(3).getPxPyPzGlo(pVec3);
            pVecB0 = RecoDecay::pVec(pVec0, pVec1, pVec2, pVec3);
            pVecJpsi = RecoDecay::pVec(pVec0, pVec1);
            pVecK0Star = RecoDecay::pVec(pVec2, pVec3);

            if (!isBSelected(pVecB0, secondaryVertexB0, collision)) {
              continue;
            }

            registry.fill(HIST("hPtK0Star"), RecoDecay::pt(pVecBach, pVecBach2));
            registry.fill(HIST("hMassK0Star"), RecoDecay::m(std::array{pVecBach, pVecBach2}, isK0StarPiK ? std::array{MassPiPlus, MassKPlus} : std::array{MassKPlus, MassPiPlus}));
            invMass2JpsiHad = RecoDecay::m2(std::array{pVecJpsi, pVecK0Star}, std::array{MassJPsi, MassK0Star892});
            if ((invMass2JpsiHad < invMass2JpsiHadMin) || (invMass2JpsiHad > invMass2JpsiHadMax)) {
              continue;
            }
            registry.fill(HIST("hMassJpsiK0Star"), std::sqrt(invMass2JpsiHad));

            // fill daughter tracks table (positive daughter as Dau0, negative daughter as Dau1)
            const auto& posDauTrack = trackBach.sign() > 0 ? trackBach : trackBach2;
            const auto& negDauTrack = trackBach.sign() > 0 ? trackBach2 : trackBach;
            const auto& posDauTrackParCov = trackBach.sign() > 0 ? trackParCovBach : trackBach2ParCov;
            const auto& negDauTrackParCov = trackBach.sign() > 0 ? trackBach2ParCov : trackParCovBach;

            // if information on track already stored, go to next track
            if (!selectedTracksBach.contains(posDauTrack.globalIndex())) {
              hfTrackLfDau0(posDauTrack.globalIndex(), indexHfReducedCollision,
                            posDauTrackParCov.getX(), posDauTrackParCov.getAlpha(),
                            posDauTrackParCov.getY(), posDauTrackParCov.getZ(), posDauTrackParCov.getSnp(),
                            posDauTrackParCov.getTgl(), posDauTrackParCov.getQ2Pt(),
                            posDauTrack.itsNCls(), posDauTrack.tpcNClsCrossedRows(), posDauTrack.tpcChi2NCl(), posDauTrack.itsChi2NCl(),
                            posDauTrack.hasTPC(), posDauTrack.hasTOF(),
                            posDauTrack.tpcNSigmaPi(), posDauTrack.tofNSigmaPi(),
                            posDauTrack.tpcNSigmaKa(), posDauTrack.tofNSigmaKa(),
                            posDauTrack.tpcNSigmaPr(), posDauTrack.tofNSigmaPr());
              hfTrackCovLfDau0(posDauTrackParCov.getSigmaY2(), posDauTrackParCov.getSigmaZY(), posDauTrackParCov.getSigmaZ2(),
                               posDauTrackParCov.getSigmaSnpY(), posDauTrackParCov.getSigmaSnpZ(),
                               posDauTrackParCov.getSigmaSnp2(), posDauTrackParCov.getSigmaTglY(), posDauTrackParCov.getSigmaTglZ(),
                               posDauTrackParCov.getSigmaTglSnp(), posDauTrackParCov.getSigmaTgl2(),
                               posDauTrackParCov.getSigma1PtY(), posDauTrackParCov.getSigma1PtZ(), posDauTrackParCov.getSigma1PtSnp(),
                               posDauTrackParCov.getSigma1PtTgl(), posDauTrackParCov.getSigma1Pt2());
              // add trackBach.globalIndex() to a list
              // to keep memory of the pions filled in the table and avoid refilling them if they are paired to another Jpsi candidate
              // and keep track of their index in hfTrackLfDau0 for McRec purposes
              selectedTracksBach[posDauTrack.globalIndex()] = hfTrackLfDau0.lastIndex();
            }

            // fill daughter tracks table
            // if information on track already stored, go to next track
            if (!selectedTracksBach2.contains(negDauTrack.globalIndex())) {
              hfTrackLfDau1(negDauTrack.globalIndex(), indexHfReducedCollision,
                            negDauTrackParCov.getX(), negDauTrackParCov.getAlpha(),
                            negDauTrackParCov.getY(), negDauTrackParCov.getZ(), negDauTrackParCov.getSnp(),
                            negDauTrackParCov.getTgl(), negDauTrackParCov.getQ2Pt(),
                            negDauTrack.itsNCls(), negDauTrack.tpcNClsCrossedRows(), negDauTrack.tpcChi2NCl(), negDauTrack.itsChi2NCl(),
                            negDauTrack.hasTPC(), negDauTrack.hasTOF(),
                            negDauTrack.tpcNSigmaPi(), negDauTrack.tofNSigmaPi(),
                            negDauTrack.tpcNSigmaKa(), negDauTrack.tofNSigmaKa(),
                            negDauTrack.tpcNSigmaPr(), negDauTrack.tofNSigmaPr());
              hfTrackCovLfDau1(negDauTrackParCov.getSigmaY2(), negDauTrackParCov.getSigmaZY(), negDauTrackParCov.getSigmaZ2(),
                               negDauTrackParCov.getSigmaSnpY(), negDauTrackParCov.getSigmaSnpZ(),
                               negDauTrackParCov.getSigmaSnp2(), negDauTrackParCov.getSigmaTglY(), negDauTrackParCov.getSigmaTglZ(),
                               negDauTrackParCov.getSigmaTglSnp(), negDauTrackParCov.getSigmaTgl2(),
                               negDauTrackParCov.getSigma1PtY(), negDauTrackParCov.getSigma1PtZ(), negDauTrackParCov.getSigma1PtSnp(),
                               negDauTrackParCov.getSigma1PtTgl(), negDauTrackParCov.getSigma1Pt2());
              // add negDauTrack.globalIndex() to a list
              // to keep memory of the pions filled in the table and avoid refilling them if they are paired to another Jpsi candidate
              // and keep track of their index in hfTrackLfDau1 for McRec purposes
              selectedTracksBach2[negDauTrack.globalIndex()] = hfTrackLfDau1.lastIndex();
            }

            if constexpr (DoMc) {
              std::vector<typename TTracks::iterator> beautyHadDauTracks{};
              beautyHadDauTracks.reserve(jPsiDauTracks.size());
              for (const auto& track : jPsiDauTracks) {
                beautyHadDauTracks.push_back(track);
              }
              beautyHadDauTracks.push_back(posDauTrack);
              beautyHadDauTracks.push_back(negDauTrack);
              fillMcRecoInfo<DecayChannel::B0ToJpsiK0Star>(collision, particlesMc, beautyHadDauTracks, indexHfCandJpsi, std::array<std::map<int64_t, int64_t>, 2>{selectedTracksBach, selectedTracksBach2}, indexCollisionMaxNumContrib);
            }
            fillHfCandJpsi = true;
          }
        } else if constexpr (DecChannel == DecayChannel::BsToJpsiPhi) {
          for (auto trackBachId2 = trackId + 1; trackBachId2 != trackIndices.end(); ++trackBachId2) {
            auto trackBach2 = trackBachId2.template track_as<TTracks>();
            if (trackBach.sign() == trackBach2.sign()) {
              continue;
            }
            auto trackBach2ParCov = getTrackParCov(trackBach2);

            std::array<float, 2> dcaBach2{trackBach2.dcaXY(), trackBach2.dcaZ()};
            std::array<float, 3> pVecBach2 = trackBach2.pVector();
            if (trackBach2.collisionId() != thisCollId) {
              o2::base::Propagator::Instance()->propagateToDCABxByBz({collision.posX(), collision.posY(), collision.posZ()}, trackBach2ParCov, 2.f, noMatCorr, &dcaBach2);
              getPxPyPz(trackBach2ParCov, pVecBach2);
            }

            // apply selections on bachelor tracks
            if (!isTrackSelected(trackBach2, trackBach2ParCov, dcaBach2, jPsiDauTracks)) {
              continue;
            }
            std::array<float, 3> pVec2{trackBach.pVector()}, pVec3{trackBach2.pVector()};
            auto invMassPhi = RecoDecay::m(std::array{pVec2, pVec3}, std::array{MassKPlus, MassKPlus});

            if (std::abs(invMassPhi - MassPhi) > deltaMPhiMax) {
              continue;
            }

            // ---------------------------------
            // reconstruct Bs candidate secondary vertex

            registry.fill(HIST("hFitCandidatesBS"), SVFitting::BeforeFit);
            try {
              if (df4.process(trackPosParCov, trackNegParCov, trackParCovBach, trackBach2ParCov) == 0) {
                continue;
              }
            } catch (const std::runtime_error& error) {
              LOG(info) << "Run time error found: " << error.what() << ". DCAFitterN cannot work, skipping the candidate.";
              registry.fill(HIST("hFitCandidatesBS"), SVFitting::Fail);
              continue;
            }
            registry.fill(HIST("hFitCandidatesBS"), SVFitting::FitOk);

            std::array<float, 3> pVecBS{}, pVec0{}, pVec1{}, pVecPhi{};

            auto secondaryVertexBS = df4.getPCACandidate();
            df4.getTrack(0).getPxPyPzGlo(pVec0);
            df4.getTrack(1).getPxPyPzGlo(pVec1);
            df4.getTrack(2).getPxPyPzGlo(pVec2);
            df4.getTrack(3).getPxPyPzGlo(pVec3);
            pVecBS = RecoDecay::pVec(pVec0, pVec1, pVec2, pVec3);
            pVecJpsi = RecoDecay::pVec(pVec0, pVec1);
            pVecPhi = RecoDecay::pVec(pVec2, pVec3);

            if (!isBSelected(pVecBS, secondaryVertexBS, collision)) {
              continue;
            }

            registry.fill(HIST("hPtPhi"), RecoDecay::pt(pVecBach, pVecBach2));
            registry.fill(HIST("hMassPhi"), RecoDecay::m(std::array{pVecBach, pVecBach2}, std::array{MassKPlus, MassKPlus}));
            invMass2JpsiHad = RecoDecay::m2(std::array{pVecJpsi, pVecPhi}, std::array{MassJPsi, MassPhi});
            if ((invMass2JpsiHad < invMass2JpsiHadMin) || (invMass2JpsiHad > invMass2JpsiHadMax)) {
              continue;
            }
            registry.fill(HIST("hMassJpsiPhi"), std::sqrt(invMass2JpsiHad));

            // fill daughter tracks table (positive daughter as Dau0, negative daughter as Dau1)
            const auto& posDauTrack = trackBach.sign() > 0 ? trackBach : trackBach2;
            const auto& negDauTrack = trackBach.sign() > 0 ? trackBach2 : trackBach;
            const auto& posDauTrackParCov = trackBach.sign() > 0 ? trackParCovBach : trackBach2ParCov;
            const auto& negDauTrackParCov = trackBach.sign() > 0 ? trackBach2ParCov : trackParCovBach;

            // if information on track already stored, go to next track
            if (!selectedTracksBach.contains(posDauTrack.globalIndex())) {
              hfTrackLfDau0(posDauTrack.globalIndex(), indexHfReducedCollision,
                            posDauTrackParCov.getX(), posDauTrackParCov.getAlpha(),
                            posDauTrackParCov.getY(), posDauTrackParCov.getZ(), posDauTrackParCov.getSnp(),
                            posDauTrackParCov.getTgl(), posDauTrackParCov.getQ2Pt(),
                            posDauTrack.itsNCls(), posDauTrack.tpcNClsCrossedRows(), posDauTrack.tpcChi2NCl(), posDauTrack.itsChi2NCl(),
                            posDauTrack.hasTPC(), posDauTrack.hasTOF(),
                            posDauTrack.tpcNSigmaPi(), posDauTrack.tofNSigmaPi(),
                            posDauTrack.tpcNSigmaKa(), posDauTrack.tofNSigmaKa(),
                            posDauTrack.tpcNSigmaPr(), posDauTrack.tofNSigmaPr());
              hfTrackCovLfDau0(posDauTrackParCov.getSigmaY2(), posDauTrackParCov.getSigmaZY(), posDauTrackParCov.getSigmaZ2(),
                               posDauTrackParCov.getSigmaSnpY(), posDauTrackParCov.getSigmaSnpZ(),
                               posDauTrackParCov.getSigmaSnp2(), posDauTrackParCov.getSigmaTglY(), posDauTrackParCov.getSigmaTglZ(),
                               posDauTrackParCov.getSigmaTglSnp(), posDauTrackParCov.getSigmaTgl2(),
                               posDauTrackParCov.getSigma1PtY(), posDauTrackParCov.getSigma1PtZ(), posDauTrackParCov.getSigma1PtSnp(),
                               posDauTrackParCov.getSigma1PtTgl(), posDauTrackParCov.getSigma1Pt2());
              // add posDauTrack.globalIndex() to a list
              // to keep memory of the pions filled in the table and avoid refilling them if they are paired to another Jpsi candidate
              // and keep track of their index in hfTrackLfDau0 for McRec purposes
              selectedTracksBach[posDauTrack.globalIndex()] = hfTrackLfDau0.lastIndex();
            }

            // fill daughter tracks table
            // if information on track already stored, go to next track
            if (!selectedTracksBach2.contains(negDauTrack.globalIndex())) {
              hfTrackLfDau1(negDauTrack.globalIndex(), indexHfReducedCollision,
                            negDauTrackParCov.getX(), negDauTrackParCov.getAlpha(),
                            negDauTrackParCov.getY(), negDauTrackParCov.getZ(), negDauTrackParCov.getSnp(),
                            negDauTrackParCov.getTgl(), negDauTrackParCov.getQ2Pt(),
                            negDauTrack.itsNCls(), negDauTrack.tpcNClsCrossedRows(), negDauTrack.tpcChi2NCl(), negDauTrack.itsChi2NCl(),
                            negDauTrack.hasTPC(), negDauTrack.hasTOF(),
                            negDauTrack.tpcNSigmaPi(), negDauTrack.tofNSigmaPi(),
                            negDauTrack.tpcNSigmaKa(), negDauTrack.tofNSigmaKa(),
                            negDauTrack.tpcNSigmaPr(), negDauTrack.tofNSigmaPr());
              hfTrackCovLfDau1(negDauTrackParCov.getSigmaY2(), negDauTrackParCov.getSigmaZY(), negDauTrackParCov.getSigmaZ2(),
                               negDauTrackParCov.getSigmaSnpY(), negDauTrackParCov.getSigmaSnpZ(),
                               negDauTrackParCov.getSigmaSnp2(), negDauTrackParCov.getSigmaTglY(), negDauTrackParCov.getSigmaTglZ(),
                               negDauTrackParCov.getSigmaTglSnp(), negDauTrackParCov.getSigmaTgl2(),
                               negDauTrackParCov.getSigma1PtY(), negDauTrackParCov.getSigma1PtZ(), negDauTrackParCov.getSigma1PtSnp(),
                               negDauTrackParCov.getSigma1PtTgl(), negDauTrackParCov.getSigma1Pt2());
              // add negDauTrack.globalIndex() to a list
              // to keep memory of the pions filled in the table and avoid refilling them if they are paired to another Jpsi candidate
              // and keep track of their index in hfTrackLfDau1 for McRec purposes
              selectedTracksBach2[negDauTrack.globalIndex()] = hfTrackLfDau1.lastIndex();
            }

            if constexpr (DoMc) {
              std::vector<typename TTracks::iterator> beautyHadDauTracks{};
              beautyHadDauTracks.reserve(jPsiDauTracks.size());
              for (const auto& track : jPsiDauTracks) {
                beautyHadDauTracks.push_back(track);
              }
              beautyHadDauTracks.push_back(posDauTrack);
              beautyHadDauTracks.push_back(negDauTrack);
              fillMcRecoInfo<DecayChannel::BsToJpsiPhi>(collision, particlesMc, beautyHadDauTracks, indexHfCandJpsi, std::array<std::map<int64_t, int64_t>, 2>{selectedTracksBach, selectedTracksBach2}, indexCollisionMaxNumContrib);
            }
            fillHfCandJpsi = true;
          }
        }
      } // kaon loop
      if (fillHfCandJpsi) { // fill Jpsi table only once per Jpsi candidate
        invMassJpsi = HfHelper::invMassJpsiToMuMu(candidate);
        hfJpsi(trackPos.globalIndex(), trackNeg.globalIndex(),
               indexHfReducedCollision,
               candidate.xSecondaryVertex(), candidate.ySecondaryVertex(), candidate.zSecondaryVertex(),
               invMassJpsi,
               trackPos.itsNCls(), trackPos.tpcNClsCrossedRows(), trackPos.tpcChi2NCl(), trackPos.itsChi2NCl(),
               trackNeg.itsNCls(), trackNeg.tpcNClsCrossedRows(), trackNeg.tpcChi2NCl(), trackNeg.itsChi2NCl(),
               trackPosParCov.getX(), trackNegParCov.getX(),
               trackPosParCov.getY(), trackNegParCov.getY(),
               trackPosParCov.getZ(), trackNegParCov.getZ(),
               trackPosParCov.getAlpha(), trackNegParCov.getAlpha(),
               trackPosParCov.getSnp(), trackNegParCov.getSnp(),
               trackPosParCov.getTgl(), trackNegParCov.getTgl(),
               trackPosParCov.getQ2Pt(), trackNegParCov.getQ2Pt()); // Q/pT
        hfRedJpsiCov(trackPosParCov.getSigmaY2(), trackNegParCov.getSigmaY2(),
                     trackPosParCov.getSigmaZY(), trackNegParCov.getSigmaZY(),
                     trackPosParCov.getSigmaZ2(), trackNegParCov.getSigmaZ2(),
                     trackPosParCov.getSigmaSnpY(), trackNegParCov.getSigmaSnpY(),
                     trackPosParCov.getSigmaSnpZ(), trackNegParCov.getSigmaSnpZ(),
                     trackPosParCov.getSigmaSnp2(), trackNegParCov.getSigmaSnp2(),
                     trackPosParCov.getSigmaTglY(), trackNegParCov.getSigmaTglY(),
                     trackPosParCov.getSigmaTglZ(), trackNegParCov.getSigmaTglZ(),
                     trackPosParCov.getSigmaTglSnp(), trackNegParCov.getSigmaTglSnp(),
                     trackPosParCov.getSigmaTgl2(), trackNegParCov.getSigmaTgl2(),
                     trackPosParCov.getSigma1PtY(), trackNegParCov.getSigma1PtY(),
                     trackPosParCov.getSigma1PtZ(), trackNegParCov.getSigma1PtZ(),
                     trackPosParCov.getSigma1PtSnp(), trackNegParCov.getSigma1PtSnp(),
                     trackPosParCov.getSigma1PtTgl(), trackNegParCov.getSigma1PtTgl(),
                     trackPosParCov.getSigma1Pt2(), trackNegParCov.getSigma1Pt2());
        hfRedJpsiDauPid(trackPos.tpcNSigmaMu(), trackNeg.tpcNSigmaMu(),
                        trackPos.tpcNSigmaEl(), trackNeg.tpcNSigmaEl(),
                        trackPos.tofNSigmaMu(), trackNeg.tofNSigmaMu(),
                        trackPos.tofNSigmaEl(), trackNeg.tofNSigmaEl());
        fillHfReducedCollision = true;
      }
    } // candsJpsi loop

    if (!fillHfReducedCollision) {
      registry.fill(HIST("hEvents"), 1 + Event::NoCharmHadPiSelected);
      return;
    }
    registry.fill(HIST("hEvents"), 1 + Event::CharmHadPiSelected);
    // fill collision table if it contains a J/Psi K pair at minimum
    hfReducedCollision(collision.posX(), collision.posY(), collision.posZ(), collision.numContrib(), hfRejMap, bz);
    hfReducedCollExtra(collision.covXX(), collision.covXY(), collision.covYY(),
                       collision.covXZ(), collision.covYZ(), collision.covZZ());
    // hfReducedCollCentrality(collision.centFT0C(), collision.centFT0M(), collision.trackOccupancyInTimeRange(), collision.ft0cOccupancyInTimeRange()); // TODO: add
    // if constexpr (withQvec) {
    //   hfReducedQvector(collision.qvecFT0CRe(), collision.qvecFT0CIm(), collision.sumAmplFT0C(),
    //                    collision.qvecFT0ARe(), collision.qvecFT0AIm(), collision.sumAmplFT0A(),
    //                    collision.qvecFT0MRe(), collision.qvecFT0MIm(), collision.sumAmplFT0M(),
    //                    collision.qvecTPCposRe(), collision.qvecTPCposIm(), collision.nTrkTPCpos(),
    //                    collision.qvecTPCnegRe(), collision.qvecTPCnegIm(), collision.nTrkTPCneg(),
    //                    collision.qvecTPCallRe(), collision.qvecTPCallIm(), collision.nTrkTPCall());
    // }
  }

  void processJpsiKData(soa::Join<aod::Collisions, aod::EvSels, aod::PVMults> const& collisions,
                        aod::HfCand2ProngWPid const& candsJpsi,
                        aod::TrackAssoc const& trackIndices,
                        TracksPidWithSel const& tracks,
                        aod::BCsWithTimestamps const& bcs)
  {
    // store configurables needed for B0 workflow
    if (!isHfCandBhadConfigFilled) {
      rowCandidateConfigBplus(invMassWindowJpsiHad.value);
      isHfCandBhadConfigFilled = true;
    }

    int zvtxColl{0};
    int sel8Coll{0};
    int zvtxAndSel8Coll{0};
    int zvtxAndSel8CollAndSoftTrig{0};
    int allSelColl{0};
    for (const auto& collision : collisions) {
      auto thisCollId = collision.globalIndex();
      auto candsJpsiThisColl = candsJpsi.sliceBy(candsJpsiPerCollision, thisCollId);
      auto trackIdsThisCollision = trackIndices.sliceBy(trackIndicesPerCollision, thisCollId);
      runDataCreation<false, DecayChannel::BplusToJpsiK>(collision, candsJpsiThisColl, trackIdsThisCollision, tracks, tracks, -1, bcs, zvtxColl, sel8Coll, zvtxAndSel8Coll, zvtxAndSel8CollAndSoftTrig, allSelColl);
    }
    // handle normalization by the right number of collisions
    hfCollisionCounter(collisions.tableSize(), zvtxColl, sel8Coll, zvtxAndSel8Coll, zvtxAndSel8CollAndSoftTrig, allSelColl);
  }
  PROCESS_SWITCH(HfDataCreatorJpsiHadReduced, processJpsiKData, "Process J/Psi K without MC info", true);

  void processJpsiPhiData(soa::Join<aod::Collisions, aod::EvSels, aod::PVMults> const& collisions,
                          aod::HfCand2ProngWPid const& candsJpsi,
                          aod::TrackAssoc const& trackIndices,
                          TracksPidWithSel const& tracks,
                          aod::BCsWithTimestamps const& bcs)
  {
    // store configurables needed for Bs workflow
    if (!isHfCandBhadConfigFilled) {
      rowCandidateConfigBs(invMassWindowJpsiHad.value);
      isHfCandBhadConfigFilled = true;
    }

    int zvtxColl{0};
    int sel8Coll{0};
    int zvtxAndSel8Coll{0};
    int zvtxAndSel8CollAndSoftTrig{0};
    int allSelColl{0};
    for (const auto& collision : collisions) {
      auto thisCollId = collision.globalIndex();
      auto candsJpsiThisColl = candsJpsi.sliceBy(candsJpsiPerCollision, thisCollId);
      auto trackIdsThisCollision = trackIndices.sliceBy(trackIndicesPerCollision, thisCollId);
      runDataCreation<false, DecayChannel::BsToJpsiPhi>(collision, candsJpsiThisColl, trackIdsThisCollision, tracks, tracks, -1, bcs, zvtxColl, sel8Coll, zvtxAndSel8Coll, zvtxAndSel8CollAndSoftTrig, allSelColl);
    }
    // handle normalization by the right number of collisions
    hfCollisionCounter(collisions.tableSize(), zvtxColl, sel8Coll, zvtxAndSel8Coll, zvtxAndSel8CollAndSoftTrig, allSelColl);
  }
  PROCESS_SWITCH(HfDataCreatorJpsiHadReduced, processJpsiPhiData, "Process J/Psi phi without MC info", false);

  void processJpsiK0StarData(soa::Join<aod::Collisions, aod::EvSels, aod::PVMults> const& collisions,
                             aod::HfCand2ProngWPid const& candsJpsi,
                             aod::TrackAssoc const& trackIndices,
                             TracksPidWithSel const& tracks,
                             aod::BCsWithTimestamps const& bcs)
  {
    // store configurables needed for B0 workflow
    if (!isHfCandBhadConfigFilled) {
      rowCandidateConfigB0(invMassWindowJpsiHad.value);
      isHfCandBhadConfigFilled = true;
    }

    int zvtxColl{0};
    int sel8Coll{0};
    int zvtxAndSel8Coll{0};
    int zvtxAndSel8CollAndSoftTrig{0};
    int allSelColl{0};
    for (const auto& collision : collisions) {
      auto thisCollId = collision.globalIndex();
      auto candsJpsiThisColl = candsJpsi.sliceBy(candsJpsiPerCollision, thisCollId);
      auto trackIdsThisCollision = trackIndices.sliceBy(trackIndicesPerCollision, thisCollId);
      runDataCreation<false, DecayChannel::B0ToJpsiK0Star>(collision, candsJpsiThisColl, trackIdsThisCollision, tracks, tracks, -1, bcs, zvtxColl, sel8Coll, zvtxAndSel8Coll, zvtxAndSel8CollAndSoftTrig, allSelColl);
    }
    // handle normalization by the right number of collisions
    hfCollisionCounter(collisions.tableSize(), zvtxColl, sel8Coll, zvtxAndSel8Coll, zvtxAndSel8CollAndSoftTrig, allSelColl);
  }
  PROCESS_SWITCH(HfDataCreatorJpsiHadReduced, processJpsiK0StarData, "Process J/Psi K*0 without MC info", false);

  void processJpsiKMc(CollisionsWCMcLabels const& collisions,
                      aod::HfCand2ProngWPid const& candsJpsi,
                      aod::TrackAssoc const& trackIndices,
                      TracksPidWithSelAndMc const& tracks,
                      aod::McParticles const& particlesMc,
                      BCsInfo const& bcs,
                      soa::Join<aod::McCollisions, aod::MultsExtraMC> const& mcCollisions)
  {
    // store configurables needed for B+ workflow
    if (!isHfCandBhadConfigFilled) {
      rowCandidateConfigBplus(invMassWindowJpsiHad.value);
      isHfCandBhadConfigFilled = true;
    }

    int zvtxColl{0};
    int sel8Coll{0};
    int zvtxAndSel8Coll{0};
    int zvtxAndSel8CollAndSoftTrig{0};
    int allSelColl{0};
    for (const auto& collision : collisions) {
      auto thisCollId = collision.globalIndex();
      auto candsJpsiThisColl = candsJpsi.sliceBy(candsJpsiPerCollision, thisCollId);
      auto trackIdsThisCollision = trackIndices.sliceBy(trackIndicesPerCollision, thisCollId);
      auto collsSameMcCollision = collisions.sliceBy(colPerMcCollision, collision.mcCollisionId());
      int64_t const indexCollisionMaxNumContrib = getIndexCollisionMaxNumContrib(collsSameMcCollision);
      runDataCreation<true, DecayChannel::BplusToJpsiK>(collision, candsJpsiThisColl, trackIdsThisCollision, tracks, particlesMc, indexCollisionMaxNumContrib, bcs, zvtxColl, sel8Coll, zvtxAndSel8Coll, zvtxAndSel8CollAndSoftTrig, allSelColl);
    }
    // handle normalization by the right number of collisions
    hfCollisionCounter(collisions.tableSize(), zvtxColl, sel8Coll, zvtxAndSel8Coll, zvtxAndSel8CollAndSoftTrig, allSelColl);
    for (const auto& mcCollision : mcCollisions) {
      runMcGen<DecayChannel::BplusToJpsiK>(mcCollision, particlesMc, collisions, bcs);
    }
  }
  PROCESS_SWITCH(HfDataCreatorJpsiHadReduced, processJpsiKMc, "Process J/Psi K with MC info", false);

  void processJpsiK0StarMc(CollisionsWCMcLabels const& collisions,
                           aod::HfCand2ProngWPid const& candsJpsi,
                           aod::TrackAssoc const& trackIndices,
                           TracksPidWithSelAndMc const& tracks,
                           aod::McParticles const& particlesMc,
                           BCsInfo const& bcs,
                           soa::Join<aod::McCollisions, aod::MultsExtraMC> const& mcCollisions)
  {
    // store configurables needed for B+ workflow
    if (!isHfCandBhadConfigFilled) {
      rowCandidateConfigB0(invMassWindowJpsiHad.value);
      isHfCandBhadConfigFilled = true;
    }

    int zvtxColl{0};
    int sel8Coll{0};
    int zvtxAndSel8Coll{0};
    int zvtxAndSel8CollAndSoftTrig{0};
    int allSelColl{0};
    for (const auto& collision : collisions) {
      auto thisCollId = collision.globalIndex();
      auto candsJpsiThisColl = candsJpsi.sliceBy(candsJpsiPerCollision, thisCollId);
      auto trackIdsThisCollision = trackIndices.sliceBy(trackIndicesPerCollision, thisCollId);
      auto collsSameMcCollision = collisions.sliceBy(colPerMcCollision, collision.mcCollisionId());
      int64_t const indexCollisionMaxNumContrib = getIndexCollisionMaxNumContrib(collsSameMcCollision);
      runDataCreation<true, DecayChannel::B0ToJpsiK0Star>(collision, candsJpsiThisColl, trackIdsThisCollision, tracks, particlesMc, indexCollisionMaxNumContrib, bcs, zvtxColl, sel8Coll, zvtxAndSel8Coll, zvtxAndSel8CollAndSoftTrig, allSelColl);
    }
    // handle normalization by the right number of collisions
    hfCollisionCounter(collisions.tableSize(), zvtxColl, sel8Coll, zvtxAndSel8Coll, zvtxAndSel8CollAndSoftTrig, allSelColl);
    for (const auto& mcCollision : mcCollisions) {
      runMcGen<DecayChannel::B0ToJpsiK0Star>(mcCollision, particlesMc, collisions, bcs);
    }
  }
  PROCESS_SWITCH(HfDataCreatorJpsiHadReduced, processJpsiK0StarMc, "Process J/Psi K0* with MC info", false);

  void processJpsiPhiMc(CollisionsWCMcLabels const& collisions,
                        aod::HfCand2ProngWPid const& candsJpsi,
                        aod::TrackAssoc const& trackIndices,
                        TracksPidWithSelAndMc const& tracks,
                        aod::McParticles const& particlesMc,
                        BCsInfo const& bcs,
                        soa::Join<aod::McCollisions, aod::MultsExtraMC> const& mcCollisions)
  {
    // store configurables needed for B+ workflow
    if (!isHfCandBhadConfigFilled) {
      rowCandidateConfigBs(invMassWindowJpsiHad.value);
      isHfCandBhadConfigFilled = true;
    }

    int zvtxColl{0};
    int sel8Coll{0};
    int zvtxAndSel8Coll{0};
    int zvtxAndSel8CollAndSoftTrig{0};
    int allSelColl{0};
    for (const auto& collision : collisions) {
      auto thisCollId = collision.globalIndex();
      auto candsJpsiThisColl = candsJpsi.sliceBy(candsJpsiPerCollision, thisCollId);
      auto trackIdsThisCollision = trackIndices.sliceBy(trackIndicesPerCollision, thisCollId);
      auto collsSameMcCollision = collisions.sliceBy(colPerMcCollision, collision.mcCollisionId());
      int64_t const indexCollisionMaxNumContrib = getIndexCollisionMaxNumContrib(collsSameMcCollision);
      runDataCreation<true, DecayChannel::BsToJpsiPhi>(collision, candsJpsiThisColl, trackIdsThisCollision, tracks, particlesMc, indexCollisionMaxNumContrib, bcs, zvtxColl, sel8Coll, zvtxAndSel8Coll, zvtxAndSel8CollAndSoftTrig, allSelColl);
    }
    // handle normalization by the right number of collisions
    hfCollisionCounter(collisions.tableSize(), zvtxColl, sel8Coll, zvtxAndSel8Coll, zvtxAndSel8CollAndSoftTrig, allSelColl);
    for (const auto& mcCollision : mcCollisions) {
      runMcGen<DecayChannel::BsToJpsiPhi>(mcCollision, particlesMc, collisions, bcs);
    }
  }
  PROCESS_SWITCH(HfDataCreatorJpsiHadReduced, processJpsiPhiMc, "Process J/Psi phi with MC info", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<HfDataCreatorJpsiHadReduced>(cfgc)};
}
