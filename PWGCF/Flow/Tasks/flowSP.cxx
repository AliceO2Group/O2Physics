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

/// \file   flowSP.cxx
/// \author Noor Koster
/// \since  01/12/2024
/// \brief  task to evaluate flow with respect to spectator plane.

#include "PWGCF/DataModel/SPTableZDC.h"
#include "PWGCF/GenericFramework/Core/GFWWeights.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/CCDB/RCTSelectionFlags.h"
#include "Common/Core/RecoDecay.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/MathConstants.h>
#include <DataFormatsParameters/GRPLHCIFData.h>
#include <DataFormatsParameters/GRPMagField.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/Expressions.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <TF1.h>
#include <TH1.h>
#include <TH2.h>
#include <TH3.h>
#include <TPDGCode.h>
#include <TProfile.h>
#include <TProfile2D.h>
#include <TProfile3D.h>

#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <map>
#include <memory>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::aod::rctsel;
// using namespace o2::analysis;

#define O2_DEFINE_CONFIGURABLE(NAME, TYPE, DEFAULT, HELP) Configurable<TYPE> NAME{#NAME, DEFAULT, HELP}; // NOLINT(bugprone-macro-parentheses)

struct FlowSP {

  // event selection configurable group
  struct : ConfigurableGroup {
    O2_DEFINE_CONFIGURABLE(cEvtUseRCTFlagChecker, bool, true, "Evt sel: use RCT flag checker");
    O2_DEFINE_CONFIGURABLE(cEvtRCTFlagCheckerLabel, std::string, "CBT_hadronPID", "Evt sel: RCT flag checker label (CBT, CBT_hadronPID)"); // all Labels can be found in Common/CCDB/RCTSelectionFlags.h
    O2_DEFINE_CONFIGURABLE(cEvtRCTFlagCheckerZDCCheck, bool, true, "Evt sel: RCT flag checker ZDC check");
    O2_DEFINE_CONFIGURABLE(cEvtRCTFlagCheckerLimitAcceptAsBad, bool, true, "Evt sel: RCT flag checker treat Limited Acceptance As Bad");
    O2_DEFINE_CONFIGURABLE(cEvSelsUseAdditionalEventCut, bool, true, "Bool to enable Additional Event Cut");
    O2_DEFINE_CONFIGURABLE(cEvSelsMaxOccupancy, int, 10000, "Maximum occupancy of selected events");
    O2_DEFINE_CONFIGURABLE(cEvSelsMinOccupancy, int, 0, "Minimum occupancy of selected events");
    O2_DEFINE_CONFIGURABLE(cEvSelsNoSameBunchPileupCut, bool, true, "kNoSameBunchPileupCut");
    O2_DEFINE_CONFIGURABLE(cEvSelsIsGoodZvtxFT0vsPV, bool, true, "kIsGoodZvtxFT0vsPV");
    O2_DEFINE_CONFIGURABLE(cEvSelsNoCollInTimeRangeStandard, bool, true, "kNoCollInTimeRangeStandard");
    O2_DEFINE_CONFIGURABLE(cEvSelsNoCollInTimeRangeNarrow, bool, false, "kNoCollInTimeRangeNarrow");
    O2_DEFINE_CONFIGURABLE(cEvSelsDoOccupancySel, bool, true, "Bool for event selection on detector occupancy");
    O2_DEFINE_CONFIGURABLE(cEvSelsIsVertexITSTPC, bool, true, "Selects collisions with at least one ITS-TPC track");
    O2_DEFINE_CONFIGURABLE(cEvSelsIsGoodITSLayersAll, bool, true, "Cut time intervals with dead ITS staves");
    O2_DEFINE_CONFIGURABLE(cEvSelsIsGoodITSLayer0123, bool, false, "Cut time intervals with dead ITS staves");

    // QA Plots
    O2_DEFINE_CONFIGURABLE(cFillEventQA, bool, false, "Fill histograms for event QA");
    O2_DEFINE_CONFIGURABLE(cFillTrackQA, bool, false, "Fill histograms for track QA");
    O2_DEFINE_CONFIGURABLE(cFillPIDQA, bool, false, "Fill histograms for PID QA");
    O2_DEFINE_CONFIGURABLE(cFillEventPlaneQA, bool, false, "Fill histograms for Event Plane QA");
    O2_DEFINE_CONFIGURABLE(cFillQABefore, bool, false, "Fill QA histograms before cuts, only for processData");
    O2_DEFINE_CONFIGURABLE(cFillMeanPT, bool, false, "Fill histograms for mean PX/PT");
    O2_DEFINE_CONFIGURABLE(cFillMeanPTextra, bool, false, "Fill histograms for mean PX/PT extra");
    O2_DEFINE_CONFIGURABLE(cUseCentAveragePt, bool, false, "Use <pt> in 1% centrality intervals and not cent average");
    O2_DEFINE_CONFIGURABLE(cFillWithMCParticle, bool, false, "Fill histograms with MCParticle instead of Track");
    // Flags to make and fill histograms
    O2_DEFINE_CONFIGURABLE(cFillGeneralV1Histos, bool, true, "Fill histograms for vn analysis");
    O2_DEFINE_CONFIGURABLE(cFillMixedHarmonics, bool, true, "Flag to make and fill histos for mixed harmonics");
    O2_DEFINE_CONFIGURABLE(cFillEventPlane, bool, false, "Flag to make and fill histos with Event Plane");
    O2_DEFINE_CONFIGURABLE(cFillXandYterms, bool, false, "Flag to make and fill histos for with separate x and y terms for SPM");
    O2_DEFINE_CONFIGURABLE(cFillChargeDependence, bool, true, "Flag to make and fill histos for charge dependent flow");
    O2_DEFINE_CONFIGURABLE(cFillChargeDependenceQA, bool, true, "Flag to make and fill QA histos for charge dependent flow");
    O2_DEFINE_CONFIGURABLE(cFillPID, bool, false, "Flag to make and fill histos for PID flow");
    // Centrality Estimators -> standard is FT0C
    O2_DEFINE_CONFIGURABLE(cCentFT0Cvariant1, bool, false, "Set centrality estimator to CentFT0Cvariant1");
    O2_DEFINE_CONFIGURABLE(cCentFT0M, bool, false, "Set centrality estimator to CentFT0M");
    O2_DEFINE_CONFIGURABLE(cCentFV0A, bool, false, "Set centrality estimator to CentFV0A");
    O2_DEFINE_CONFIGURABLE(cCentNGlobal, bool, false, "Set centrality estimator to CentNGlobal");
    // Standard selections
    O2_DEFINE_CONFIGURABLE(cTrackSelsDCAxy, float, 0.2, "Cut on DCA in the transverse direction (cm)");
    O2_DEFINE_CONFIGURABLE(cTrackSelsDCAz, float, 0.2, "Cut on DCA in the longitudinal direction (cm)");
    O2_DEFINE_CONFIGURABLE(cTrackSelsNcls, float, 70, "Cut on number of TPC clusters found");
    O2_DEFINE_CONFIGURABLE(cTrackSelsFshcls, float, 0.4, "Cut on fraction of shared TPC clusters found");
    O2_DEFINE_CONFIGURABLE(cTrackSelsPtmin, float, 0.2, "minimum pt (GeV/c)");
    O2_DEFINE_CONFIGURABLE(cTrackSelsPtmax, float, 10, "maximum pt (GeV/c)");
    O2_DEFINE_CONFIGURABLE(cTrackSelsEta, float, 0.8, "eta cut");
    O2_DEFINE_CONFIGURABLE(cIsMCReco, bool, false, "Is MC Reco");
    O2_DEFINE_CONFIGURABLE(cEvSelsVtxZ, float, 10, "vertex cut (cm)");
    O2_DEFINE_CONFIGURABLE(cMagField, int, 99999, "Configurable magnetic field;default CCDB will be queried");
    O2_DEFINE_CONFIGURABLE(cCentMin, float, 0, "Minimum cenrality for selected events");
    O2_DEFINE_CONFIGURABLE(cCentMax, float, 90, "Maximum cenrality for selected events");
    O2_DEFINE_CONFIGURABLE(cFilterLeptons, bool, true, "Filter out leptons from MCGenerated by requiring |pdgCode| > 100");
    O2_DEFINE_CONFIGURABLE(cDoGeneratedInReco, bool, true, "Do MC Generated inside the MCReco process function on mcCollisions");
    // NUA and NUE weights
    O2_DEFINE_CONFIGURABLE(cFillWeights, bool, true, "Fill NUA weights");
    O2_DEFINE_CONFIGURABLE(cFillWeightsPOS, bool, true, "Fill NUA weights only for positive charges");
    O2_DEFINE_CONFIGURABLE(cFillWeightsNEG, bool, true, "Fill NUA weights only for negative charges");
    O2_DEFINE_CONFIGURABLE(cUseNUA1D, bool, true, "Use 1D NUA weights (only phi)");
    O2_DEFINE_CONFIGURABLE(cUseNUA2D, bool, false, "Use 2D NUA weights (phi and eta)");
    O2_DEFINE_CONFIGURABLE(cUseNUE2D, bool, false, "Use 2D NUE weights");
    O2_DEFINE_CONFIGURABLE(cUseNUE3D, bool, true, "Use 3D NUE weights (pt, eta, centrality)");
    O2_DEFINE_CONFIGURABLE(cUseNUE2Deta, bool, false, "Use 2D NUE weights TRUE: (pt and eta) FALSE: (pt and centrality)");
    // Additional track Selections
    O2_DEFINE_CONFIGURABLE(cTrackSelsUseAdditionalTrackCut, bool, false, "Bool to enable Additional Track Cut");
    O2_DEFINE_CONFIGURABLE(cTrackSelsDoDCApt, bool, true, "Apply Pt dependent DCAz cut");
    O2_DEFINE_CONFIGURABLE(cTrackSelsDCAfunc, std::string, "0.0105 + 0.035 / TMath::Power(x,1.1)", "Function for pT-dependent DCA-cut (Default y = 0.0105 + 0.035 / TMath::Power(x,1.1))");
    O2_DEFINE_CONFIGURABLE(cTrackSelsPIDNsigma, float, 2.0, "nSigma cut for PID");
    O2_DEFINE_CONFIGURABLE(cTrackSelDoTrackQAvsCent, bool, true, "Do track selection QA plots as function of centrality");
    // harmonics for v coefficients
    O2_DEFINE_CONFIGURABLE(cHarm, int, 1, "Flow harmonic n for ux and uy: (Cos(n*phi), Sin(n*phi))");
    O2_DEFINE_CONFIGURABLE(cHarmMixed, int, 2, "Flow harmonic n for ux and uy in mixed harmonics (MH): (Cos(n*phi), Sin(n*phi))");
    // settings for CCDB data
    O2_DEFINE_CONFIGURABLE(cCCDBdir_QQ, std::string, "Users/c/ckoster/ZDC/LHC23_PbPb_pass5/meanQQ/noGain/Default", "ccdb dir for average QQ values in 1% centrality bins");
    O2_DEFINE_CONFIGURABLE(cCCDBdir_SP, std::string, "", "ccdb dir for average event plane resolution in 1% centrality bins");
    O2_DEFINE_CONFIGURABLE(cCCDB_NUA, std::string, "Users/c/ckoster/flowSP/LHC23_PbPb_pass5/noGain/Default", "ccdb dir for NUA corrections");
    O2_DEFINE_CONFIGURABLE(cCCDB_NUE, std::string, "", "ccdb dir for NUE corrections (pt)");
    O2_DEFINE_CONFIGURABLE(cCCDB_NUE2D, std::string, "", "ccdb dir for NUE 2D corrections (pt, eta)");
    O2_DEFINE_CONFIGURABLE(cCCDB_NUE3D, std::string, "Users/c/ckoster/flowSP/LHC23_PbPb_pass5/NUE3D/Default", "ccdb dir for NUE 3D corrections (pt, eta, centrality)");
    O2_DEFINE_CONFIGURABLE(cCCDBdir_centrality, std::string, "Users/c/ckoster/flowSP/LHC23_PbPb_pass5/centWeight/Default", "ccdb dir for Centrality corrections");
    O2_DEFINE_CONFIGURABLE(cCCDBdir_meanPt, std::string, "", "ccdb dir for Mean Pt corrections");
    O2_DEFINE_CONFIGURABLE(cCCDBdir_meanPt3D, std::string, "", "ccdb dir for Mean Pt corrections binned in Pt (to check corrections)");

    // Configurables containing vector
    O2_DEFINE_CONFIGURABLE(cUsePredeFinedSigma, bool, true, "Use one of the pre-defines settings for the multiplicity vs. centrality plots");
    O2_DEFINE_CONFIGURABLE(cUsePredeFinedSigmaYear, int, 2023, "Predifine what year you want to use (2023/2024)");
    O2_DEFINE_CONFIGURABLE(cUsePredeFinedSigmaNsigma, int, 2, "Sigma used for cuts (1,2,3)");
    Configurable<std::vector<double>> cEvSelsMultPv{"cEvSelsMultPv", std::vector<double>{2223.49, -75.1444, 0.963572, -0.00570399, 1.34877e-05, 3790.99, -137.064, 2.13044, -0.017122, 5.82834e-05}, "Multiplicity cuts (PV) first 5 parameters cutLOW last 5 cutHIGH (Default is +-2sigma pass5) "};
    Configurable<std::vector<double>> cEvSelsMult{"cEvSelsMult", std::vector<double>{1301.56, -41.4615, 0.478224, -0.00239449, 4.46966e-06, 2967.6, -102.927, 1.47488, -0.0106534, 3.28622e-05}, "Multiplicity cuts (Global) first 5 parameters cutLOW last 5 cutHIGH (Default is +-2sigma pass5) "};
    Configurable<std::vector<double>> cPtBinning{"cPtBinning", std::vector<double>{0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2, 2.2, 2.4, 2.6, 2.8, 3, 3.5, 4, 5, 6, 8, 10}, "pT binning for vn"};

    ConfigurableAxis cAxisCentMC{"cAxisCentMC", {90, 0, 90}, "Configurable centrality axis -> Used for MC!"};
    ConfigurableAxis cAxisEtaMeanPt{"cAxisEtaMeanPt", {64, -0.8, 0.8}, "Configurableeta axis -> Used for mean pt! "};

  } cfg;

  RCTFlagsChecker rctChecker;

  Filter collisionFilter = nabs(aod::collision::posZ) < cfg.cEvSelsVtxZ;
  Filter trackFilter = nabs(aod::track::eta) < cfg.cTrackSelsEta && aod::track::pt > cfg.cTrackSelsPtmin&& aod::track::pt < cfg.cTrackSelsPtmax && ((requireGlobalTrackInFilter()) || (aod::track::isGlobalTrackSDD == static_cast<uint8_t>(true)) || cfg.cIsMCReco) && nabs(aod::track::dcaXY) < cfg.cTrackSelsDCAxy&& nabs(aod::track::dcaZ) < cfg.cTrackSelsDCAz;
  Filter trackFilterMC = nabs(aod::mcparticle::eta) < cfg.cTrackSelsEta && aod::mcparticle::pt > cfg.cTrackSelsPtmin&& aod::mcparticle::pt < cfg.cTrackSelsPtmax;
  using GeneralCollisions = soa::Join<aod::Collisions, aod::EvSels, aod::Mults, aod::CentFT0Cs, aod::CentFT0CVariant1s, aod::CentFT0Ms, aod::CentFV0As, aod::CentNGlobals>;
  using UnfilteredTracksPID = soa::Join<aod::Tracks, aod::TracksExtra, aod::TrackSelection, aod::TrackSelectionExtension, aod::TracksDCA, aod::pidTPCFullPi, aod::pidTPCFullKa, aod::pidTPCFullPr, aod::pidTOFbeta, aod::pidTOFFullPi, aod::pidTOFFullKa, aod::pidTOFFullPr>;
  using UnfilteredTracks = soa::Join<aod::Tracks, aod::TracksExtra, aod::TrackSelection, aod::TracksDCA, aod::TrackSelectionExtension>;

  using UsedTracks = soa::Filtered<UnfilteredTracks>;
  using UsedTracksPID = soa::Filtered<UnfilteredTracksPID>;
  using ZDCCollisions = soa::Filtered<soa::Join<GeneralCollisions, aod::SPTableZDC>>;

  // For MC Reco and Gen
  using CCs = soa::Filtered<soa::Join<GeneralCollisions, aod::McCollisionLabels>>;
  using CC = CCs::iterator;
  using TCs = soa::Join<UnfilteredTracks, aod::McTrackLabels>;
  using FilteredTCs = soa::Filtered<TCs>;
  using TC = TCs::iterator;
  using MCs = soa::Filtered<aod::McParticles>;

  Preslice<aod::McParticles> partPerMcCollision = aod::mcparticle::mcCollisionId;
  PresliceUnsorted<CCs> colPerMcCollision = aod::mccollisionlabel::mcCollisionId;
  PresliceUnsorted<TCs> trackPerMcParticle = aod::mctracklabel::mcParticleId;
  Preslice<TCs> trackPerCollision = aod::track::collisionId;

  //  Connect to ccdb
  Service<ccdb::BasicCCDBManager> ccdb{};
  Service<o2::framework::O2DatabasePDG> pdg{};

  // struct to hold the correction histos/
  struct Config {
    std::vector<TH1D*> mEfficiency;
    std::vector<TH2D*> mEfficiency2D;
    std::vector<TH3D*> mEfficiency3D;
    std::vector<GFWWeights*> mAcceptance;
    std::vector<TH3D*> mAcceptance2D;
    bool correctionsLoaded = false;
    int lastRunNumber = 0;

    TProfile* hcorrQQ = nullptr;
    TProfile* hcorrQQx = nullptr;
    TProfile* hcorrQQy = nullptr;
    TProfile* hEvPlaneRes = nullptr;
    TH1D* hCentrality = nullptr;
    TProfile2D* hMeanPt = nullptr;
    TProfile3D* hMeanPt3D = nullptr;

    bool clQQ = false;
    bool clEvPlaneRes = false;
    bool clCentrality = false;
    bool clMeanPt = false;
    bool clMeanPt3D = false;

  } conf;

  struct SPMvars {
    std::vector<std::map<int, float>> wacc = {{{0, 1.0}, {1, 1.0}, {2, 1.0}, {3, 1.0}}, {{0, 1.0}, {1, 1.0}, {2, 1.0}, {3, 1.0}}, {{0, 1.0}, {1, 1.0}, {2, 1.0}, {3, 1.0}}}; // int for part species, float for weight vector for kIncl, kPos, kNeg
    std::vector<std::map<int, float>> weff = {{{0, 1.0}, {1, 1.0}, {2, 1.0}, {3, 1.0}}, {{0, 1.0}, {1, 1.0}, {2, 1.0}, {3, 1.0}}, {{0, 1.0}, {1, 1.0}, {2, 1.0}, {3, 1.0}}}; // int for part species, float for weight vector for kIncl, kPos, kNeg
    double centWeight = 1.0;
    double meanPtWeight = 1.0;
    double ux = 0;
    double uy = 0;
    double uxMH = 0;
    double uyMH = 0;
    double qxA = 0;
    double qyA = 0;
    double qxC = 0;
    double qyC = 0;
    double corrQQx = 1;
    double corrQQy = 1;
    double corrQQ = 1;
    double vnA = 0;
    double vnC = 0;
    double vnFull = 0;
    float centrality = 0;
    float vtxz = 0;
    double vx = 0;
    double vy = 0;
    double vz = 0;
    int charge = 0;
    double relPt = 1.;
    double psiA = 0;
    double psiC = 0;
    double psiFull = 0;
    double trackPxA = 0;
    double trackPxC = 0;
    double meanPxA = 0;
    double meanPxC = 0;
  } spm;

  struct PtMaps {
    std::unique_ptr<TProfile> meanPTMap = std::make_unique<TProfile>("meanPTMap", "meanPTMap", 8, -0.8, 0.8);
    std::unique_ptr<TProfile> meanPTMapPos = std::make_unique<TProfile>("meanPTMapPos", "meanPTMapPos", 8, -0.8, 0.8);
    std::unique_ptr<TProfile> meanPTMapNeg = std::make_unique<TProfile>("meanPTMapNeg", "meanPTMapNeg", 8, -0.8, 0.8);

    std::unique_ptr<TProfile> relPxA = std::make_unique<TProfile>("relPxA", "relPxA", 8, -0.8, 0.8);
    std::unique_ptr<TProfile> relPxC = std::make_unique<TProfile>("relPxC", "relPxC", 8, -0.8, 0.8);

    std::unique_ptr<TProfile> relPxANeg = std::make_unique<TProfile>("relPxANeg", "relPxANeg", 8, -0.8, 0.8);
    std::unique_ptr<TProfile> relPxAPos = std::make_unique<TProfile>("relPxAPos", "relPxAPos", 8, -0.8, 0.8);

    std::unique_ptr<TProfile> relPxCNeg = std::make_unique<TProfile>("relPxCNeg", "relPxCNeg", 8, -0.8, 0.8);
    std::unique_ptr<TProfile> relPxCPos = std::make_unique<TProfile>("relPxCPos", "relPxCPos", 8, -0.8, 0.8);
  } ptmaps;

  OutputObj<GFWWeights> fWeights{GFWWeights("weights")};
  OutputObj<GFWWeights> fWeightsPOS{GFWWeights("weights_positive")};
  OutputObj<GFWWeights> fWeightsNEG{GFWWeights("weights_negative")};

  HistogramRegistry registry{"registry"};
  HistogramRegistry histos{"QAhistos", {}, OutputObjHandlingPolicy::AnalysisObject, false, true};

  // Event selection cuts
  std::unique_ptr<TF1> fPhiCutLow = nullptr;
  std::unique_ptr<TF1> fPhiCutHigh = nullptr;
  std::unique_ptr<TF1> fMultPVCutLow = nullptr;
  std::unique_ptr<TF1> fMultPVCutHigh = nullptr;
  std::unique_ptr<TF1> fMultCutLow = nullptr;
  std::unique_ptr<TF1> fMultCutHigh = nullptr;
  std::unique_ptr<TF1> fMultMultPVCut = nullptr;

  // Track selection DCA cut
  std::unique_ptr<TF1> fDCACut = std::make_unique<TF1>("fDCACut", cfg.cTrackSelsDCAfunc.value.c_str(), 0, 100);

  enum SelectionCriteria {
    evSel_FilteredEvent,
    evSel_sel8,
    evSel_RCTFlagsZDC,
    evSel_occupancy,
    evSel_kNoSameBunchPileup,
    evSel_kIsGoodZvtxFT0vsPV,
    evSel_kNoCollInTimeRangeStandard,
    evSel_kNoCollInTimeRangeNarrow,
    evSel_kIsVertexITSTPC,
    evSel_kIsGoodITSLayersAll,
    evSel_kIsGoodITSLayer0123,
    evSel_MultCuts,
    evSel_isSelectedZDC,
    evSel_CentCuts,
    nEventSelections
  };

  enum TrackSelections {
    trackSel_ZeroCharge,
    trackSel_Eta,
    trackSel_Pt,
    trackSel_NCls,
    trackSel_TPCBoundary,
    trackSel_DCAxy,
    trackSel_DCAz,
    trackSel_FshCls,
    trackSel_GlobalTracks,
    trackSel_ParticleWeights,
    nTrackSelections
  };

  enum ChargeType {
    kInclusive,
    kPositive,
    kNegative,
    nChargeTypes
  };

  enum FillType {
    kBefore,
    kAfter,
    nFillTypes
  };

  enum ModeType {
    kGen,
    kReco,
    nModeTypes
  };

  enum ParticleType {
    kUnidentified,
    kPions,
    kKaons,
    kProtons,
    nParticleTypes
  };

  enum SelectionType {
    kEvent,
    kTrack,
    nSelectionTypes
  };

  static constexpr std::array<std::string_view, 3> Charge = {"incl/", "pos/", "neg/"};
  static constexpr std::array<std::string_view, 4> Species = {"", "pion/", "kaon/", "proton/"};
  static constexpr std::array<std::string_view, 2> Time = {"before/", "after/"};
  static constexpr std::array<std::string_view, 2> Selections = {"Event", "Track"};
  static constexpr std::array<std::string_view, 2> Mode = {"Gen/", "Reco/"};

  void init(InitContext const&)
  {

    ccdb->setURL("http://alice-ccdb.cern.ch");
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();

    int64_t now = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
    ccdb->setCreatedNotAfter(now);

    AxisSpec axisDCAz = {100, -.5, .5, "DCA_{z} (cm)"};
    AxisSpec axisDCAxy = {100, -.5, .5, "DCA_{xy} (cm)"};
    AxisSpec axisPhiMod = {100, 0, constants::math::PI / 9, "fmod(#varphi,#pi/9)"};
    AxisSpec axisPhi = {60, 0, constants::math::TwoPI, "#varphi"};
    AxisSpec axisEta = {64, -1.6, 1.6, "#eta"};
    AxisSpec axisEtaVn = {8, -.8, .8, "#eta"};
    AxisSpec axisCentralityFivePercent = {20, 0, 100, "Centrality (%)"};
    AxisSpec axisCentralityOnePercent = {90, 0, 90, "Centrality(%)"};
    AxisSpec axisVx = {40, -0.01, 0.01, "v_{x}"};
    AxisSpec axisVy = {40, -0.01, 0.01, "v_{y}"};
    AxisSpec axisVz = {40, -10, 10, "v_{z}"};
    AxisSpec axisPhiPlane = {100, -constants::math::PI, constants::math::PI, "#Psi"};
    AxisSpec axisT0c = {70, 0, 100000, "N_{ch} (T0C)"};
    AxisSpec axisT0a = {70, 0, 200000, "N_{ch} (T0A)"};
    AxisSpec axisV0a = {70, 0, 200000, "N_{ch} (V0A)"};
    AxisSpec axisShCl = {40, 0, 1, "Fraction shared cl. TPC"};
    AxisSpec axisCl = {80, 0, 160, "Number of cl. TPC"};
    AxisSpec axisNsigma = {100, -10, 10, "Nsigma for TPC and TOF"};
    AxisSpec axisdEdx = {300, 0, 300, "dEdx for PID"};
    AxisSpec axisBeta = {150, 0, 1.5, "Beta for PID"};
    AxisSpec axisCharge = {3, 0, 3, "Charge: 0 = inclusive, 1 = positive, 2 = negative"};
    AxisSpec axisPx = {100, -0.05, 0.05, "p_{x} (GeV/c)"};
    AxisSpec axisNch = {400, 0, 4000, "Global N_{ch}"};
    AxisSpec axisMultpv = {400, 0, 4000, "N_{ch} (PV)"};
    AxisSpec axisPt = {cfg.cPtBinning, "#it{p}_{T} GeV/#it{c}"};
    int ptbins = cfg.cPtBinning->size() - 1;

    rctChecker.init(cfg.cEvtRCTFlagCheckerLabel, cfg.cEvtRCTFlagCheckerZDCCheck, cfg.cEvtRCTFlagCheckerLimitAcceptAsBad);

    histos.add("hCentrality", "Centrality; Centrality (%); ", {HistType::kTH1D, {axisCentralityOnePercent}});
    histos.add("hCentralityCW", "Centrality; Centrality (%); Weighted counts", {HistType::kTH1D, {axisCentralityOnePercent}});

    histos.add("hEventCount", "Number of Event; Cut; #Events Passed Cut", {HistType::kTH1D, {{nEventSelections, 0, nEventSelections}}});
    histos.get<TH1>(HIST("hEventCount"))->GetXaxis()->SetBinLabel(evSel_FilteredEvent + 1, "Filtered events");
    histos.get<TH1>(HIST("hEventCount"))->GetXaxis()->SetBinLabel(evSel_RCTFlagsZDC + 1, "RCT Flags ZDC");
    histos.get<TH1>(HIST("hEventCount"))->GetXaxis()->SetBinLabel(evSel_sel8 + 1, "Sel8");
    histos.get<TH1>(HIST("hEventCount"))->GetXaxis()->SetBinLabel(evSel_occupancy + 1, "kOccupancy");
    histos.get<TH1>(HIST("hEventCount"))->GetXaxis()->SetBinLabel(evSel_kNoSameBunchPileup + 1, "kNoSameBunchPileup");
    histos.get<TH1>(HIST("hEventCount"))->GetXaxis()->SetBinLabel(evSel_kIsGoodZvtxFT0vsPV + 1, "kIsGoodZvtxFT0vsPV");
    histos.get<TH1>(HIST("hEventCount"))->GetXaxis()->SetBinLabel(evSel_kNoCollInTimeRangeStandard + 1, "kNoCollInTimeRangeStandard");
    histos.get<TH1>(HIST("hEventCount"))->GetXaxis()->SetBinLabel(evSel_kNoCollInTimeRangeNarrow + 1, "kNoCollInTimeRangeNarrow");
    histos.get<TH1>(HIST("hEventCount"))->GetXaxis()->SetBinLabel(evSel_kIsVertexITSTPC + 1, "kIsVertexITSTPC");
    histos.get<TH1>(HIST("hEventCount"))->GetXaxis()->SetBinLabel(evSel_CentCuts + 1, "Cenrality range");
    histos.get<TH1>(HIST("hEventCount"))->GetXaxis()->SetBinLabel(evSel_kIsGoodITSLayersAll + 1, "kIsGoodITSLayersAll");
    histos.get<TH1>(HIST("hEventCount"))->GetXaxis()->SetBinLabel(evSel_kIsGoodITSLayer0123 + 1, "kIsGoodITSLayer0123");
    histos.get<TH1>(HIST("hEventCount"))->GetXaxis()->SetBinLabel(evSel_MultCuts + 1, "Multiplicity Cuts Pilup");
    histos.get<TH1>(HIST("hEventCount"))->GetXaxis()->SetBinLabel(evSel_isSelectedZDC + 1, "isSelected");

    histos.add("hSingleEventRejection", "", {HistType::kTH1D, {{nEventSelections, 0, nEventSelections}}});
    histos.add("hEventRejectionMatrix", "", {HistType::kTH2D, {{nEventSelections, 0, nEventSelections}, {nEventSelections, 0, nEventSelections}}});

    for (int i = 1; i <= nEventSelections; i++) {
      const char* label = histos.get<TH1>(HIST("hEventCount"))->GetXaxis()->GetBinLabel(i);
      histos.get<TH2>(HIST("hEventRejectionMatrix"))->GetXaxis()->SetBinLabel(i, label);
      histos.get<TH2>(HIST("hEventRejectionMatrix"))->GetYaxis()->SetBinLabel(i, label);
      histos.get<TH1>(HIST("hSingleEventRejection"))->GetXaxis()->SetBinLabel(i, label);
    }

    histos.add("hTrackCount", "Number of Tracks; Cut; #Tracks Passed Cut", {HistType::kTH1D, {{nTrackSelections, 0, nTrackSelections}}});
    histos.get<TH1>(HIST("hTrackCount"))->GetXaxis()->SetBinLabel(trackSel_Eta + 1, "Eta");
    histos.get<TH1>(HIST("hTrackCount"))->GetXaxis()->SetBinLabel(trackSel_Pt + 1, "Pt");
    histos.get<TH1>(HIST("hTrackCount"))->GetXaxis()->SetBinLabel(trackSel_DCAxy + 1, "DCAxy");
    histos.get<TH1>(HIST("hTrackCount"))->GetXaxis()->SetBinLabel(trackSel_DCAz + 1, "DCAz");
    histos.get<TH1>(HIST("hTrackCount"))->GetXaxis()->SetBinLabel(trackSel_GlobalTracks + 1, "GlobalTracks");
    histos.get<TH1>(HIST("hTrackCount"))->GetXaxis()->SetBinLabel(trackSel_NCls + 1, "nClusters TPC");
    histos.get<TH1>(HIST("hTrackCount"))->GetXaxis()->SetBinLabel(trackSel_FshCls + 1, "Frac. sh. Cls TPC");
    histos.get<TH1>(HIST("hTrackCount"))->GetXaxis()->SetBinLabel(trackSel_TPCBoundary + 1, "TPC Boundary");
    histos.get<TH1>(HIST("hTrackCount"))->GetXaxis()->SetBinLabel(trackSel_ZeroCharge + 1, "Only charged");
    histos.get<TH1>(HIST("hTrackCount"))->GetXaxis()->SetBinLabel(trackSel_ParticleWeights + 1, "Apply weights");

    histos.add("hSingleTrackRejection", "", {HistType::kTH1D, {{nTrackSelections, 0, nTrackSelections}}});
    histos.add("hTrackRejectionMatrix", "", {HistType::kTH2D, {{nTrackSelections, 0, nTrackSelections}, {nTrackSelections, 0, nTrackSelections}}});

    for (int i = 1; i <= nTrackSelections; i++) {
      const char* label = histos.get<TH1>(HIST("hTrackCount"))->GetXaxis()->GetBinLabel(i);
      histos.get<TH2>(HIST("hTrackRejectionMatrix"))->GetXaxis()->SetBinLabel(i, label);
      histos.get<TH2>(HIST("hTrackRejectionMatrix"))->GetYaxis()->SetBinLabel(i, label);
      histos.get<TH1>(HIST("hSingleTrackRejection"))->GetXaxis()->SetBinLabel(i, label);
    }

    if (cfg.cFillWeights) {
      registry.add<TH3>("weights2D/hPhi_Eta_vz", "", kTH3D, {axisPhi, axisEta, axisVz});
      registry.add<TH3>("weights2D/hPhi_Eta_vz_positive", "", kTH3D, {axisPhi, axisEta, axisVz});
      registry.add<TH3>("weights2D/hPhi_Eta_vz_negative", "", kTH3D, {axisPhi, axisEta, axisVz});

      // define output objects
      fWeights->setPtBins(ptbins, cfg.cPtBinning.value.data());
      fWeights->init(true, false);

      fWeightsPOS->setPtBins(ptbins, cfg.cPtBinning.value.data());
      fWeightsPOS->init(true, false);

      fWeightsNEG->setPtBins(ptbins, cfg.cPtBinning.value.data());
      fWeightsNEG->init(true, false);
    }

    if (cfg.cFillEventQA) {
      histos.add("QA/after/hCentFT0C", " ; Cent FT0C (%); ", {HistType::kTH1D, {axisCentralityOnePercent}});
      histos.add("QA/after/hCentFT0M", "; Cent FT0M (%); ", {HistType::kTH1D, {axisCentralityOnePercent}});
      histos.add("QA/after/hCentFV0A", "; Cent FV0A (%); ", {HistType::kTH1D, {axisCentralityOnePercent}});
      histos.add("QA/after/hCentNGlobal", "; Cent NGlobal (%); ", {HistType::kTH1D, {axisCentralityOnePercent}});
      histos.add("QA/after/globalTracks_centT0C", "", {HistType::kTH2D, {axisCentralityOnePercent, axisNch}});
      histos.add("QA/after/PVTracks_centT0C", "", {HistType::kTH2D, {axisCentralityOnePercent, axisMultpv}});
      histos.add("QA/after/globalTracks_PVTracks", "", {HistType::kTH2D, {axisMultpv, axisNch}});
      histos.add("QA/after/globalTracks_multT0A", "", {HistType::kTH2D, {axisT0a, axisNch}});
      histos.add("QA/after/globalTracks_multV0A", "", {HistType::kTH2D, {axisV0a, axisNch}});
      histos.add("QA/after/multV0A_multT0A", "", {HistType::kTH2D, {axisT0a, axisV0a}});
      histos.add("QA/after/multT0C_centT0C", "", {HistType::kTH2D, {axisCentralityOnePercent, axisT0c}});
      histos.add("QA/after/CentFT0C_vs_CentFT0Cvariant1", " ; Cent FT0C (%); Cent FT0Cvariant1 (%) ", {HistType::kTH2D, {axisCentralityOnePercent, axisCentralityOnePercent}});
      histos.add("QA/after/CentFT0C_vs_CentFT0M", " ; Cent FT0C (%); Cent FT0M (%) ", {HistType::kTH2D, {axisCentralityOnePercent, axisCentralityOnePercent}});
      histos.add("QA/after/CentFT0C_vs_CentFV0A", " ; Cent FT0C (%); Cent FV0A (%) ", {HistType::kTH2D, {axisCentralityOnePercent, axisCentralityOnePercent}});
      histos.add("QA/after/CentFT0C_vs_CentNGlobal", " ; Cent FT0C (%); Cent NGlobal (%) ", {HistType::kTH2D, {axisCentralityOnePercent, axisCentralityOnePercent}});

      if (cfg.cFillEventPlaneQA && doprocessData) {
        histos.add("QA/after/PsiA_vs_Cent", "", {HistType::kTH2D, {axisPhiPlane, axisCentralityOnePercent}});
        histos.add("QA/after/PsiC_vs_Cent", "", {HistType::kTH2D, {axisPhiPlane, axisCentralityOnePercent}});
        histos.add("QA/after/PsiFull_vs_Cent", "", {HistType::kTH2D, {axisPhiPlane, axisCentralityOnePercent}});
        histos.add("QA/after/PsiA_vs_Vx", "", {HistType::kTH2D, {axisPhiPlane, axisVx}});
        histos.add("QA/after/PsiC_vs_Vx", "", {HistType::kTH2D, {axisPhiPlane, axisVx}});
        histos.add("QA/after/PsiFull_vs_Vx", "", {HistType::kTH2D, {axisPhiPlane, axisVx}});
        histos.add("QA/after/PsiA_vs_Vy", "", {HistType::kTH2D, {axisPhiPlane, axisVy}});
        histos.add("QA/after/PsiC_vs_Vy", "", {HistType::kTH2D, {axisPhiPlane, axisVy}});
        histos.add("QA/after/PsiFull_vs_Vy", "", {HistType::kTH2D, {axisPhiPlane, axisVy}});
        histos.add("QA/after/PsiA_vs_Vz", "", {HistType::kTH2D, {axisPhiPlane, axisVz}});
        histos.add("QA/after/PsiC_vs_Vz", "", {HistType::kTH2D, {axisPhiPlane, axisVz}});
        histos.add("QA/after/PsiFull_vs_Vz", "", {HistType::kTH2D, {axisPhiPlane, axisVz}});
      }

      if (cfg.cFillQABefore) {
        histos.addClone("QA/after/", "QA/before/");
      }
    }

    if (doprocessData || doprocessMCReco || doprocessDataPID) {

      if (cfg.cFillTrackQA) {
        histos.add("incl/QA/after/pt_phi", "", {HistType::kTH2D, {axisPt, axisPhiMod}});
        histos.add<TH3>("incl/QA/after/hPhi_Eta_vz", "", kTH3D, {axisPhi, axisEta, axisVz});
        histos.add<TH3>("incl/QA/after/hPhi_Eta_vz_corrected", "", kTH3D, {axisPhi, axisEta, axisVz});
        histos.add<TH2>("incl/QA/after/hDCAxy_pt", "", kTH2D, {axisPt, axisDCAxy});
        histos.add<TH2>("incl/QA/after/hDCAz_pt", "", kTH2D, {axisPt, axisDCAz});
        histos.add("incl/QA/after/hSharedClusters_pt", "", {HistType::kTH2D, {axisPt, axisShCl}});
        histos.add("incl/QA/after/hCrossedRows_pt", "", {HistType::kTH2D, {axisPt, axisCl}});
        histos.add("incl/QA/after/hCrossedRows_vs_SharedClusters", "", {HistType::kTH2D, {axisCl, axisShCl}});
        histos.add("incl/QA/after/hMeanPtEta", "", {HistType::kTProfile2D, {axisEta, axisCentralityOnePercent}});

        if (cfg.cTrackSelDoTrackQAvsCent) {
          histos.add<TH3>("incl/QA/after/hPt_Eta", "", kTH3D, {axisPt, axisEta, axisCentralityFivePercent});
          histos.add<TH3>("incl/QA/after/hPt_Eta_uncorrected", "", kTH3D, {axisPt, axisEta, axisCentralityFivePercent});
          histos.add<TH3>("incl/QA/after/hPhi_Eta", "", kTH3D, {axisPhi, axisEta, axisCentralityFivePercent});
          histos.add<TH3>("incl/QA/after/hPhi_Eta_uncorrected", "", kTH3D, {axisPhi, axisEta, axisCentralityFivePercent});
        } else {
          histos.add<TH3>("incl/QA/after/hPhi_Eta_Pt", "", kTH3D, {axisPhi, axisEta, axisPt});
          histos.add<TH3>("incl/QA/after/hPhi_Eta_Pt_corrected", "", kTH3D, {axisPhi, axisEta, axisPt});
        }

        if (cfg.cFillQABefore) {
          histos.addClone("incl/QA/after/", "incl/QA/before/");
        }
      }

      if (cfg.cFillPIDQA && doprocessDataPID) {
        histos.add<TH2>("hPIDcounts", "", kTH2D, {{{4, 0, 4}, axisPt}});
        histos.get<TH2>(HIST("hPIDcounts"))->GetXaxis()->SetBinLabel(1, "UFO");
        histos.get<TH2>(HIST("hPIDcounts"))->GetXaxis()->SetBinLabel(2, "Pion");
        histos.get<TH2>(HIST("hPIDcounts"))->GetXaxis()->SetBinLabel(3, "Kaon");
        histos.get<TH2>(HIST("hPIDcounts"))->GetXaxis()->SetBinLabel(4, "Proton");

        histos.add("incl/QA/after/hdEdxTPC_pt", "", {HistType::kTH2D, {axisPt, axisdEdx}});
        histos.add("incl/QA/after/hBetaTOF_pt", "", {HistType::kTH2D, {axisPt, axisBeta}});
        histos.add("incl/QA/before/hdEdxTPC_pt", "", {HistType::kTH2D, {axisPt, axisdEdx}});
        histos.add("incl/QA/before/hBetaTOF_pt", "", {HistType::kTH2D, {axisPt, axisBeta}});

        histos.add("incl/pion/QA/after/hNsigmaTPC_pt", "", {HistType::kTH2D, {axisPt, axisNsigma}});
        histos.add("incl/pion/QA/after/hNsigmaTOF_pt", "", {HistType::kTH2D, {axisPt, axisNsigma}});

        if (cfg.cTrackSelDoTrackQAvsCent) {
          histos.add<TH3>("incl/pion/QA/after/hPt_Eta", "", kTH3D, {axisPt, axisEta, axisCentralityFivePercent});
          histos.add<TH3>("incl/pion/QA/after/hPt_Eta_uncorrected", "", kTH3D, {axisPt, axisEta, axisCentralityFivePercent});
          histos.add<TH3>("incl/pion/QA/after/hPhi_Eta", "", kTH3D, {axisPhi, axisEta, axisCentralityFivePercent});
          histos.add<TH3>("incl/pion/QA/after/hPhi_Eta_uncorrected", "", kTH3D, {axisPhi, axisEta, axisCentralityFivePercent});
        } else {
          histos.add<TH3>("incl/pion/QA/after/hPhi_Eta_Pt", "", kTH3D, {axisPhi, axisEta, axisPt});
          histos.add<TH3>("incl/pion/QA/after/hPhi_Eta_Pt_corrected", "", kTH3D, {axisPhi, axisEta, axisPt});
        }
        histos.add<TH3>("incl/pion/QA/after/hPhi_Eta_vz", "", kTH3D, {axisPhi, axisEta, axisVz});
        histos.add<TH3>("incl/pion/QA/after/hPhi_Eta_vz_corrected", "", kTH3D, {axisPhi, axisEta, axisVz});
        histos.add<TH2>("incl/pion/QA/after/hDCAxy_pt", "", kTH2D, {axisPt, axisDCAxy});
        histos.add<TH2>("incl/pion/QA/after/hDCAz_pt", "", kTH2D, {axisPt, axisDCAz});
        histos.add("incl/pion/QA/after/hSharedClusters_pt", "", {HistType::kTH2D, {axisPt, axisShCl}});
        histos.add("incl/pion/QA/after/hCrossedRows_pt", "", {HistType::kTH2D, {axisPt, axisCl}});
        histos.add("incl/pion/QA/after/hCrossedRows_vs_SharedClusters", "", {HistType::kTH2D, {axisCl, axisShCl}});

        if (cfg.cFillQABefore) {
          histos.addClone("incl/pion/QA/after/", "incl/pion/QA/before/");
        }

        histos.addClone("incl/pion/", "incl/kaon/");
        histos.addClone("incl/pion/", "incl/proton/");
      }

      if (cfg.cFillEventQA) {
        histos.add("QA/hCentFull", " ; Centrality (%); ", {HistType::kTH1D, {axisCentralityOnePercent}});
      }

      if (doprocessMCReco) {
        registry.add("trackMCReco/after/incl/hIsPhysicalPrimary", "", {HistType::kTH3D, {axisCentralityFivePercent, axisEta, axisPt}});
        registry.add("trackMCReco/after/incl/hIsNotPhysicalPrimary", "", {HistType::kTH3D, {axisCentralityFivePercent, axisEta, axisPt}});
        registry.add("trackMCReco/incl/hPtMCPtTrack", "", {HistType::kTH2D, {axisPt, axisPt}});
        registry.add("trackMCReco/incl/hEtaMCEtaTrack", "", {HistType::kTH2D, {axisEta, axisEta}});
        registry.add("trackMCReco/incl/hPtPerTrackSelection", "", {HistType::kTH2D, {axisPt, {nTrackSelections, 0, nTrackSelections}}});
        registry.get<TH2>(HIST("trackMCReco/incl/hPtPerTrackSelection"))->GetYaxis()->SetBinLabel(trackSel_Eta + 1, "Eta");
        registry.get<TH2>(HIST("trackMCReco/incl/hPtPerTrackSelection"))->GetYaxis()->SetBinLabel(trackSel_Pt + 1, "Pt");
        registry.get<TH2>(HIST("trackMCReco/incl/hPtPerTrackSelection"))->GetYaxis()->SetBinLabel(trackSel_DCAxy + 1, "DCAxy");
        registry.get<TH2>(HIST("trackMCReco/incl/hPtPerTrackSelection"))->GetYaxis()->SetBinLabel(trackSel_DCAz + 1, "DCAz");
        registry.get<TH2>(HIST("trackMCReco/incl/hPtPerTrackSelection"))->GetYaxis()->SetBinLabel(trackSel_GlobalTracks + 1, "GlobalTracks");
        registry.get<TH2>(HIST("trackMCReco/incl/hPtPerTrackSelection"))->GetYaxis()->SetBinLabel(trackSel_NCls + 1, "nClusters TPC");
        registry.get<TH2>(HIST("trackMCReco/incl/hPtPerTrackSelection"))->GetYaxis()->SetBinLabel(trackSel_FshCls + 1, "Frac. sh. Cls TPC");
        registry.get<TH2>(HIST("trackMCReco/incl/hPtPerTrackSelection"))->GetYaxis()->SetBinLabel(trackSel_TPCBoundary + 1, "TPC Boundary");
        registry.get<TH2>(HIST("trackMCReco/incl/hPtPerTrackSelection"))->GetYaxis()->SetBinLabel(trackSel_ZeroCharge + 1, "Only charged");
        registry.get<TH2>(HIST("trackMCReco/incl/hPtPerTrackSelection"))->GetYaxis()->SetBinLabel(trackSel_ParticleWeights + 1, "Apply weights");

        registry.add("trackMCReco/hTrackSize_unFiltered", "", {HistType::kTH2D, {{100, 0, 4000}, axisCentralityFivePercent}});
        registry.add("trackMCReco/hTrackSize_Filtered", "", {HistType::kTH2D, {{100, 0, 4000}, axisCentralityFivePercent}});
        registry.add("trackMCReco/after/incl/hPt_hadron", "", {HistType::kTH3D, {axisPt, axisEta, cfg.cAxisCentMC}});
        registry.add("trackMCReco/after/incl/hPt_proton", "", {HistType::kTH3D, {axisPt, axisEta, cfg.cAxisCentMC}});
        registry.add("trackMCReco/after/incl/hPt_pion", "", {HistType::kTH3D, {axisPt, axisEta, cfg.cAxisCentMC}});
        registry.add("trackMCReco/after/incl/hPt_kaon", "", {HistType::kTH3D, {axisPt, axisEta, cfg.cAxisCentMC}});
        // Clone into particles and before/after
        registry.addClone("trackMCReco/after/incl/", "trackMCReco/after/pos/");
        registry.addClone("trackMCReco/after/incl/", "trackMCReco/after/neg/");
        registry.addClone("trackMCReco/incl/", "trackMCReco/neg/");
        registry.addClone("trackMCReco/incl/", "trackMCReco/pos/");
        registry.addClone("trackMCReco/after/", "trackMCReco/before/");
      }

      if (doprocessData) {
        registry.add<TProfile>("QQCorrelations/qAqCX", "", kTProfile, {axisCentralityOnePercent});
        registry.add<TProfile>("QQCorrelations/qAqCY", "", kTProfile, {axisCentralityOnePercent});
        registry.add<TProfile>("QQCorrelations/qAqCXY", "", kTProfile, {axisCentralityOnePercent});
        registry.add<TProfile>("QQCorrelations/qAXqCY", "", kTProfile, {axisCentralityOnePercent});
        registry.add<TProfile>("QQCorrelations/qAYqCX", "", kTProfile, {axisCentralityOnePercent});
        registry.add<TProfile>("QQCorrelations/qAXYqCXY", "", kTProfile, {axisCentralityOnePercent});
        registry.add<TProfile3D>("shift/ShiftZDCC", "ShiftZDCC", kTProfile3D, {{100, 0, 100}, {2, 0, 2}, {10, 0, 10}});
        registry.add<TProfile3D>("shift/ShiftZDCA", "ShiftZDCA", kTProfile3D, {{100, 0, 100}, {2, 0, 2}, {10, 0, 10}});

        if (cfg.cFillGeneralV1Histos) {
          // track properties per centrality and per eta, pt bin
          registry.add<TProfile3D>("incl/vnCodd", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/vnAodd", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/vnC", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/vnA", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/vnCCrossTPCZDC", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/vnACrossTPCZDC", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/vnOdd", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/vnEven", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
        }
        if (cfg.cFillMeanPT) {
          registry.add<TProfile3D>("incl/meanPT/ptV1A3D", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/meanPT/ptV1C3D", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});

          if (cfg.cFillMeanPTextra) {
            registry.add<TProfile2D>("incl/meanPT/meanRelPtA", "", kTProfile2D, {axisEtaVn, axisCentralityFivePercent});
            registry.add<TProfile2D>("incl/meanPT/meanRelPtC", "", kTProfile2D, {axisEtaVn, axisCentralityFivePercent});

            registry.add<TProfile2D>("incl/meanPT/hMeanPtEtaCent", "", kTProfile2D, {cfg.cAxisEtaMeanPt, axisCentralityOnePercent});
            registry.add<TProfile3D>("incl/meanPT/hMeanPtEtaCentPt", "", kTProfile3D, {cfg.cAxisEtaMeanPt, axisCentralityOnePercent, axisPt});
            registry.add<TProfile2D>("incl/meanPT/ptV1A", "", kTProfile2D, {axisEtaVn, axisCentralityFivePercent});
            registry.add<TProfile2D>("incl/meanPT/ptV1C", "", kTProfile2D, {axisEtaVn, axisCentralityFivePercent});
            registry.add<TProfile2D>("incl/meanPT/ptV1Aodd", "", kTProfile2D, {axisEtaVn, axisCentralityFivePercent});
            registry.add<TProfile2D>("incl/meanPT/ptV1Codd", "", kTProfile2D, {axisEtaVn, axisCentralityFivePercent});
            registry.add<TProfile>("incl/meanPT/hMeanPtCent", "", kTProfile, {axisCentralityOnePercent});

            registry.add<TProfile3D>("incl/meanPT/ptV1A3Dx", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
            registry.add<TProfile3D>("incl/meanPT/ptV1C3Dx", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});

            registry.add<TProfile3D>("incl/meanPT/ptV1A3Dy", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
            registry.add<TProfile3D>("incl/meanPT/ptV1C3Dy", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});

            registry.add<TH3>("incl/meanPT/meanPxA", "", kTH3D, {axisCentralityFivePercent, axisPhiPlane, axisPx});
            registry.add<TH3>("incl/meanPT/meanPxC", "", kTH3D, {axisCentralityFivePercent, axisPhiPlane, axisPx});
          }
        }
        if (cfg.cFillXandYterms) {
          registry.add<TProfile3D>("incl/vnAx", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/vnAxy", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/vnAy", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/vnAyx", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/vnCx", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/vnCxy", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/vnCy", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/vnCyx", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
        }
        if (cfg.cFillMixedHarmonics) {
          registry.add<TProfile3D>("incl/MH/vnAxCxUx_MH", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/MH/vnAyCyUx_MH", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/MH/vnAxCyUy_MH", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/MH/vnAyCxUy_MH", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
        }
        if (cfg.cFillEventPlane) {
          registry.add<TProfile3D>("incl/vnA_EP", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/vnC_EP", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/vnFull_EP", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
        }
        if (cfg.cFillEventPlaneQA) {
          histos.add<TH2>("QA/hSPplaneAC", "hSPplaneAC", kTH2D, {axisPhiPlane, axisPhiPlane});
          histos.add<TH1>("QA/hSPplaneFull", "hSPplaneFull", kTH1D, {axisPhiPlane});
          histos.add<TProfile>("QA/hCosPhiACosPhiC", "hCosPhiACosPhiC; Centrality(%); #LT Cos(#Psi^{A})Cos(#Psi^{C})#GT", kTProfile, {axisCentralityOnePercent});
          histos.add<TProfile>("QA/hSinPhiASinPhiC", "hSinPhiASinPhiC; Centrality(%); #LT Sin(#Psi^{A})Sin(#Psi^{C})#GT", kTProfile, {axisCentralityOnePercent});
          histos.add<TProfile>("QA/hSinPhiACosPhiC", "hSinPhiACosPhiC; Centrality(%); #LT Sin(#Psi^{A})Cos(#Psi^{C})#GT", kTProfile, {axisCentralityOnePercent});
          histos.add<TProfile>("QA/hCosPhiASinsPhiC", "hCosPhiASinsPhiC; Centrality(%); #LT Cos(#Psi^{A})Sin(#Psi^{C})#GT", kTProfile, {axisCentralityOnePercent});
          histos.add<TProfile>("QA/hFullEvPlaneRes", "hFullEvPlaneRes; Centrality(%); -#LT Cos(#Psi^{A} - #Psi^{C})#GT ", kTProfile, {axisCentralityOnePercent});
        }

      } // end of doProcessData

      if (cfg.cFillChargeDependence || cfg.cFillChargeDependenceQA) {
        LOGF(info, "Cloning charge dependence histograms");
        registry.addClone("incl/", "pos/");
        registry.addClone("incl/", "neg/");

        histos.addClone("incl/", "pos/");
        histos.addClone("incl/", "neg/");
      }

      if (doprocessDataPID) {
        if (cfg.cFillGeneralV1Histos) {
          registry.add<TProfile3D>("incl/pion/vnCodd", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/pion/vnAodd", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/pion/vnC", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/pion/vnA", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/vnCCrossTPCZDC", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/vnACrossTPCZDC", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
        }

        if (cfg.cFillEventPlane) {
          registry.add<TProfile3D>("incl/pion/vnA_EP", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/pion/vnC_EP", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/pion/vnFull_EP", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
        }
        if (cfg.cFillXandYterms) {
          registry.add<TProfile3D>("incl/pion/vnAx", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/pion/vnAy", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/pion/vnCx", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/pion/vnCy", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
        }
        if (cfg.cFillMixedHarmonics) {
          registry.add<TProfile3D>("incl/pion/MH/vnAxCxUx_MH", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/pion/MH/vnAyCyUx_MH", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/pion/MH/vnAxCyUy_MH", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
          registry.add<TProfile3D>("incl/pion/MH/vnAyCxUy_MH", "", kTProfile3D, {axisPt, axisEtaVn, axisCentralityFivePercent});
        }
        registry.addClone("incl/pion/", "incl/proton/");
        registry.addClone("incl/pion/", "incl/kaon/");
        if (cfg.cFillChargeDependence) {
          registry.addClone("incl/", "pos/");
          registry.addClone("incl/", "neg/");
        }
      }
    }
    if (doprocessMCGen || doprocessMCReco) {
      registry.add("trackMCGen/nCollReconstructedPerMcCollision", "", {HistType::kTH1D, {{10, -5, 5}}});
      registry.add("trackMCGen/after/incl/hPt_hadron", "", {HistType::kTH3D, {axisPt, axisEta, axisCentralityOnePercent}});
      registry.add("trackMCGen/after/incl/hPt_proton", "", {HistType::kTH3D, {axisPt, axisEta, axisCentralityOnePercent}});
      registry.add("trackMCGen/after/incl/hPt_pion", "", {HistType::kTH3D, {axisPt, axisEta, axisCentralityOnePercent}});
      registry.add("trackMCGen/after/incl/hPt_kaon", "", {HistType::kTH3D, {axisPt, axisEta, axisCentralityOnePercent}});
      registry.add("trackMCGen/after/incl/phi_eta_vtxZ_gen", "", {HistType::kTH3D, {axisPhi, axisEta, axisVz}});

      registry.addClone("trackMCGen/after/incl/", "trackMCGen/after/pos/");
      registry.addClone("trackMCGen/after/incl/", "trackMCGen/after/neg/");
      registry.addClone("trackMCGen/after/", "trackMCGen/before/");
    }

    if (cfg.cEvSelsUseAdditionalEventCut) {
      fMultPVCutLow = std::make_unique<TF1>("fMultPVCutLow", "[0]+[1]*x+[2]*x*x+[3]*x*x*x+[4]*x*x*x*x", 0, 100);
      fMultPVCutHigh = std::make_unique<TF1>("fMultPVCutHigh", "[0]+[1]*x+[2]*x*x+[3]*x*x*x+[4]*x*x*x*x", 0, 100);
      fMultCutLow = std::make_unique<TF1>("fMultCutLow", "[0]+[1]*x+[2]*x*x+[3]*x*x*x+[4]*x*x*x*x", 0, 100);
      fMultCutHigh = std::make_unique<TF1>("fMultCutHigh", "[0]+[1]*x+[2]*x*x+[3]*x*x*x+[4]*x*x*x*x", 0, 100);

      std::vector<double> paramsMultPVCut;
      std::vector<double> paramsMultCut;
      int y2023 = 2023;
      int y2024 = 2024;
      std::array<int, 3> nSigma = {1, 2, 3};

      if (cfg.cUsePredeFinedSigma) {
        if (cfg.cUsePredeFinedSigmaYear == y2023) {
          if (cfg.cUsePredeFinedSigmaNsigma == nSigma[0]) {
            paramsMultPVCut = {2615.47, -90.5747, 1.25125, -0.00847075, 2.41183e-05, 3399.72, -121.652, 1.84077, -0.0142886, 4.71449e-05};
            paramsMultCut = {1716.84, -56.5663, 0.715202, -0.00426007, 1.05075e-05, 2550.82, -87.4873, 1.22205, -0.00852644, 2.54248e-05};
          } else if (cfg.cUsePredeFinedSigmaNsigma == nSigma[1]) {
            paramsMultPVCut = {2223.49, -75.1444, 0.963572, -0.00570399, 1.34877e-05, 3790.99, -137.064, 2.13044, -0.017122, 5.82834e-05};
            paramsMultCut = {1301.56, -41.4615, 0.478224, -0.00239449, 4.46966e-06, 2967.6, -102.927, 1.47488, -0.0106534, 3.28622e-05};
          } else if (cfg.cUsePredeFinedSigmaNsigma == nSigma[2]) {
            paramsMultPVCut = {1837.75, -60.852, 0.724331, -0.00366975, 6.47562e-06, 4182.12, -152.459, 2.41955, -0.0199481, 6.93894e-05};
            paramsMultCut = {885.976, -26.3397, 0.240114, -0.000496168, -1.82704e-06, 3384.43, -118.377, 1.72823, -0.0127887, 4.03432e-05};
          } else {
            LOGF(fatal, "nSigma can only be 1-3 please reset the variable or give the parameters manually and set cfg.cUsePredeFinedSigma to FALSE");
          }
        } else if (cfg.cUsePredeFinedSigmaYear == y2024) {
          if (cfg.cUsePredeFinedSigmaNsigma == nSigma[0]) {
            paramsMultPVCut = {2726.93, -100.128, 1.45046, -0.0099354, 2.71182e-05, 3404.72, -126.569, 1.92500, -0.0142653, 4.31645e-05};
            paramsMultCut = {1858.77, -66.6070, 0.929146, -0.00606961, 1.57639e-05, 2672.43, -96.7708, 1.39109, -0.00942498, 2.54268e-05};
          } else if (cfg.cUsePredeFinedSigmaNsigma == nSigma[1]) {
            paramsMultPVCut = {2390.04, -87.3154, 1.23176, -0.00806869, 2.06624e-05, 3744.26, -139.927, 2.16863, -0.0165329, 5.17269e-05};
            paramsMultCut = {1451.23, -51.4314, 0.694609, -0.00433959, 1.06698e-05, 3080.42, -112.071, 1.63166, -0.0112533, 3.10348e-05};
          } else if (cfg.cUsePredeFinedSigmaNsigma == nSigma[2]) {
            paramsMultPVCut = {2053.64, -74.5950, 1.01563, -0.00621473, 1.41276e-05, 4083.79, -153.304, 2.41333, -0.0188198, 6.03974e-05};
            paramsMultCut = {1042.50, -35.9374, 0.440681, -0.00222218, 3.20643e-06, 3488.53, -127.396, 1.87339, -0.0131007, 3.67434e-05};
          } else {
            LOGF(fatal, "cUsePredeFinedSigmaNsigma can only be 1-3 please reset the variable or give the parameters manually and set cUsePredeFinedSigma to FALSE");
          }
        } else {
          LOGF(fatal, "cUsePredeFinedSigmaYear can only be 2023/2024 please reset the variable or give the parameters manually and set cUsePredeFinedSigma to FALSE");
        }
      } else {
        paramsMultPVCut = cfg.cEvSelsMultPv;
        paramsMultCut = cfg.cEvSelsMult;
      }

      // number of parameters required in cfg.cEvSelsMultPv and cfg.cEvSelsMult.  (5 Low + 5 High)
      uint64_t nParams = 10;

      if (paramsMultPVCut.size() < nParams) {
        LOGF(fatal, "cfg.cEvSelsMultPv not set properly.. size = %d (should be 10) --> Check your config files!", paramsMultPVCut.size());
      } else if (paramsMultCut.size() < nParams) {
        LOGF(fatal, "cfg.cEvSelsMult not set properly.. size = %d (should be 10) --> Check your config files!", paramsMultCut.size());
      } else {
        fMultPVCutLow->SetParameters(paramsMultPVCut[0], paramsMultPVCut[1], paramsMultPVCut[2], paramsMultPVCut[3], paramsMultPVCut[4]);
        fMultPVCutHigh->SetParameters(paramsMultPVCut[5], paramsMultPVCut[6], paramsMultPVCut[7], paramsMultPVCut[8], paramsMultPVCut[9]);
        fMultCutLow->SetParameters(paramsMultCut[0], paramsMultCut[1], paramsMultCut[2], paramsMultCut[3], paramsMultCut[4]);
        fMultCutHigh->SetParameters(paramsMultCut[5], paramsMultCut[6], paramsMultCut[7], paramsMultCut[8], paramsMultCut[9]);
      }
    }

    if (cfg.cTrackSelsUseAdditionalTrackCut) {
      fPhiCutLow = std::make_unique<TF1>("fPhiCutLow", "0.06/x+pi/18.0-0.06", 0, 100);
      fPhiCutHigh = std::make_unique<TF1>("fPhiCutHigh", "0.1/x+pi/18.0+0.06", 0, 100);
    }
  } // end of init

  float getNUA2D(TH3D* hNUA, float eta, float phi, float vtxz)
  {
    int xind = hNUA->GetXaxis()->FindBin(phi);
    int etaind = hNUA->GetYaxis()->FindBin(eta);
    int vzind = hNUA->GetZaxis()->FindBin(vtxz);
    float weight = hNUA->GetBinContent(xind, etaind, vzind);
    if (weight != 0) {
      return 1. / weight;
    }
    return 1;
  }

  template <typename TrackObject>
  ParticleType getTrackPID(const TrackObject& track)
  {

    float usedNSigmaPi = -1;
    float usedNSigmaKa = -1;
    float usedNSigmaPr = -1;

    if (track.hasTOF() && track.hasTPC()) {
      usedNSigmaPi = std::hypot(track.tofNSigmaPi(), track.tpcNSigmaPi());
      usedNSigmaKa = std::hypot(track.tofNSigmaKa(), track.tpcNSigmaKa());
      usedNSigmaPr = std::hypot(track.tofNSigmaPr(), track.tpcNSigmaPr());
    } else if (track.hasTOF()) {
      usedNSigmaPi = track.tofNSigmaPi();
      usedNSigmaKa = track.tofNSigmaKa();
      usedNSigmaPr = track.tofNSigmaPr();
    } else if (track.hasTPC()) {
      usedNSigmaPi = track.tpcNSigmaPi();
      usedNSigmaKa = track.tpcNSigmaKa();
      usedNSigmaPr = track.tpcNSigmaPr();
    } else {
      return kUnidentified; // No PID information available
    }

    std::unordered_map<float, ParticleType> usedNSigma = {{usedNSigmaPi, kPions}, {usedNSigmaKa, kKaons}, {usedNSigmaPr, kProtons}};

    int nIdentified = 0;
    ParticleType valPID = kUnidentified;

    for (const auto& nsigma : usedNSigma) {
      if (std::abs(nsigma.first) < cfg.cTrackSelsPIDNsigma) {
        valPID = nsigma.second;
        nIdentified++;
      }
    }

    if (nIdentified == 1) {
      return valPID;
    }

    return kUnidentified; // Multiple PID matches found
  }

  int getMagneticField(uint64_t timestamp)
  {
    // TODO done only once (and not per run). Will be replaced by CCDBConfigurable
    static o2::parameters::GRPMagField* grpo = nullptr;
    if (grpo == nullptr) {
      grpo = ccdb->getForTimeStamp<o2::parameters::GRPMagField>("GLO/Config/GRPMagField", timestamp);
      if (grpo == nullptr) {
        LOGF(fatal, "GRP object not found for timestamp %llu", timestamp);
        return 0;
      }
      LOGF(info, "Retrieved GRP for timestamp %llu with magnetic field of %d kG", timestamp, grpo->getNominalL3Field());
    }
    return grpo->getNominalL3Field();
  }

  std::pair<float, uint16_t> getCrossingAngleCCDB(uint64_t timestamp)
  {
    // TODO done only once (and not per run). Will be replaced by CCDBConfigurable
    auto grpo = ccdb->getForTimeStamp<o2::parameters::GRPLHCIFData>("GLO/Config/GRPLHCIF", timestamp);
    if (grpo == nullptr) {
      LOGF(fatal, "GRP object for Crossing Angle not found for timestamp %llu", timestamp);
      return {0, 0};
    }
    float crossingAngle = grpo->getCrossingAngle();
    uint16_t crossingAngleTime = grpo->getCrossingAngleTime();
    return {crossingAngle, crossingAngleTime};
  }

  // From Generic Framework
  void loadCorrections(uint64_t timestamp)
  {
    // corrections saved on CCDB as TList {incl, pos, neg} of GFWWeights (acc) TH1D (eff) objects!
    if (conf.correctionsLoaded) {
      return;
    }

    int nWeights = 3;

    if (cfg.cUseNUA1D) {
      if (!cfg.cCCDB_NUA.value.empty()) {
        auto* listCorrections = ccdb->getForTimeStamp<TList>(cfg.cCCDB_NUA, timestamp);
        conf.mAcceptance.push_back(dynamic_cast<GFWWeights*>(listCorrections->FindObject("weights")));
        conf.mAcceptance.push_back(dynamic_cast<GFWWeights*>(listCorrections->FindObject("weights_positive")));
        conf.mAcceptance.push_back(dynamic_cast<GFWWeights*>(listCorrections->FindObject("weights_negative")));
        int sizeAcc = conf.mAcceptance.size();
        if (sizeAcc < nWeights) {
          LOGF(fatal, "Could not load acceptance weights from %s", cfg.cCCDB_NUA.value.c_str());
        } else {
          LOGF(info, "Loaded acceptance weights from %s", cfg.cCCDB_NUA.value.c_str());
        }
      } else {
        LOGF(info, "cfg.cCCDB_NUA empty! No corrections loaded");
      }
    } else if (cfg.cUseNUA2D) {
      if (!cfg.cCCDB_NUA.value.empty()) {
        auto* hNUA2D = ccdb->getForTimeStamp<TH3D>(cfg.cCCDB_NUA, timestamp);
        if (!hNUA2D) {
          LOGF(fatal, "Could not load acceptance weights from %s", cfg.cCCDB_NUA.value.c_str());
        } else {
          LOGF(info, "Loaded acceptance weights from %s", cfg.cCCDB_NUA.value.c_str());
          conf.mAcceptance2D.push_back(hNUA2D);
        }
      } else {
        LOGF(info, "cfg.cCCDB_NUA empty! No corrections loaded");
      }
    }
    // Get Efficiency correction
    if (!cfg.cCCDB_NUE.value.empty()) {
      auto* listCorrections = ccdb->getForTimeStamp<TList>(cfg.cCCDB_NUE, timestamp);
      conf.mEfficiency.push_back(dynamic_cast<TH1D*>(listCorrections->FindObject("Efficiency")));
      conf.mEfficiency.push_back(dynamic_cast<TH1D*>(listCorrections->FindObject("Efficiency_pos")));
      conf.mEfficiency.push_back(dynamic_cast<TH1D*>(listCorrections->FindObject("Efficiency_neg")));
      int sizeEff = conf.mEfficiency.size();
      if (sizeEff < nWeights) {
        LOGF(fatal, "Could not load efficiency histogram for trigger particles from %s", cfg.cCCDB_NUE.value.c_str());
      } else {
        LOGF(info, "Loaded efficiency histogram from %s", cfg.cCCDB_NUE.value.c_str());
      }
    } else {
      LOGF(info, "cfg.cCCDB_NUE empty! No corrections loaded");
    }
    // Get Efficiency correction
    if (!cfg.cCCDB_NUE2D.value.empty()) {
      auto* listCorrections = ccdb->getForTimeStamp<TList>(cfg.cCCDB_NUE2D, timestamp);
      conf.mEfficiency2D.push_back(dynamic_cast<TH2D*>(listCorrections->FindObject("Efficiency")));
      conf.mEfficiency2D.push_back(dynamic_cast<TH2D*>(listCorrections->FindObject("Efficiency_pos")));
      conf.mEfficiency2D.push_back(dynamic_cast<TH2D*>(listCorrections->FindObject("Efficiency_neg")));
      int sizeEff = conf.mEfficiency2D.size();
      if (sizeEff < nWeights) {
        LOGF(fatal, "Could not load efficiency histogram for trigger particles from %s", cfg.cCCDB_NUE.value.c_str());
      } else {
        LOGF(info, "Loaded efficiency histogram from %s", cfg.cCCDB_NUE.value.c_str());
      }
    } else {
      LOGF(info, "cfg.cCCDB_NUE2 empty! No corrections loaded");
    }

    if (!cfg.cCCDB_NUE3D.value.empty()) {
      auto* listCorrections = ccdb->getForTimeStamp<TList>(cfg.cCCDB_NUE3D, timestamp);
      conf.mEfficiency3D.push_back(dynamic_cast<TH3D*>(listCorrections->FindObject("Efficiency")));
      conf.mEfficiency3D.push_back(dynamic_cast<TH3D*>(listCorrections->FindObject("Efficiency_pos")));
      conf.mEfficiency3D.push_back(dynamic_cast<TH3D*>(listCorrections->FindObject("Efficiency_neg")));
      int sizeEff = conf.mEfficiency3D.size();
      if (sizeEff < nWeights) {
        LOGF(fatal, "Could not load efficiency histogram for trigger particles from %s", cfg.cCCDB_NUE.value.c_str());
      } else {
        LOGF(info, "Loaded efficiency histogram from %s", cfg.cCCDB_NUE.value.c_str());
      }
    } else {
      LOGF(info, "cfg.cCCDB_NUE2 empty! No corrections loaded");
    }
    conf.correctionsLoaded = true;
  }

  // From Generic Framework
  bool setCurrentParticleWeights(int pID, int spec, const float& phi, const float& eta, const float& pt, const float& vtxz, const float& centrality)
  {
    float eff = 1.;
    int sizeEff = conf.mEfficiency.size();
    if (sizeEff > pID) {
      if (cfg.cUseNUE3D) {
        int binx = conf.mEfficiency3D[pID]->GetXaxis()->FindBin(pt);
        int biny = conf.mEfficiency3D[pID]->GetYaxis()->FindBin(eta);
        int binz = conf.mEfficiency3D[pID]->GetZaxis()->FindBin(centrality);
        eff = conf.mEfficiency3D[pID]->GetBinContent(binx, biny, binz);
      } else if (cfg.cUseNUE2D) {
        int binx = 0;
        int biny = 0;
        if (cfg.cUseNUE2Deta) {
          biny = conf.mEfficiency2D[pID]->GetYaxis()->FindBin(pt);
          binx = conf.mEfficiency2D[pID]->GetXaxis()->FindBin(eta);
        } else {
          binx = conf.mEfficiency2D[pID]->GetXaxis()->FindBin(pt);
          biny = conf.mEfficiency2D[pID]->GetYaxis()->FindBin(centrality);
        }
        eff = conf.mEfficiency2D[pID]->GetBinContent(binx, biny);
      } else {
        eff = conf.mEfficiency[pID]->GetBinContent(conf.mEfficiency[pID]->FindBin(pt));
      }
    } else {
      eff = 1.0;
    }
    if (eff == 0) {
      return false;
    }

    spm.weff[pID][spec] = 1. / eff;

    if (cfg.cUseNUA1D) {
      int sizeAcc = conf.mAcceptance.size();
      if (sizeAcc > pID) {
        spm.wacc[pID][spec] = conf.mAcceptance[pID]->getNUA(phi, eta, vtxz);
      } else {
        spm.wacc[pID][spec] = 1;
      }
    } else if (cfg.cUseNUA2D) {
      if (!conf.mAcceptance2D.empty()) {
        spm.wacc[pID][spec] = getNUA2D(conf.mAcceptance2D[0], eta, phi, vtxz);
      } else {
        spm.wacc[pID][spec] = 1;
      }
    }
    return true;
  }

  template <FillType ft, ChargeType ct, typename McParticleObject>
  inline void fillPrimaryHistos(const McParticleObject& mcparticle)
  {

    if (mcparticle.isPhysicalPrimary()) {
      registry.fill(HIST("trackMCReco/") + HIST(Time[ft]) + HIST(Charge[ct]) + HIST("hIsPhysicalPrimary"), spm.centrality, mcparticle.eta(), mcparticle.pt());
    } else {
      registry.fill(HIST("trackMCReco/") + HIST(Time[ft]) + HIST(Charge[ct]) + HIST("hIsNotPhysicalPrimary"), spm.centrality, mcparticle.eta(), mcparticle.pt());
    }
  }

  // HIER
  template <SelectionType st>
  void makeSelectionMatrix(const std::vector<bool>& passedCuts)
  {
    int nCuts = static_cast<int>(passedCuts.size());

    int nRejected = 0;
    int rejectedIndex = -1;

    for (int i = 0; i < nCuts; i++) {
      if (passedCuts[i]) {
        continue;
      }

      nRejected++;
      rejectedIndex = i;

      // Loop over entire matrix again for this specific cut that failed
      for (int j = 0; j < nCuts; j++) {
        if (!passedCuts[j]) {
          histos.fill(HIST("h") + HIST(Selections[st]) + HIST("RejectionMatrix"), i, j);
        }
      }
    }

    // Check if only one single selection rejected event or track
    if (nRejected == 1) {
      histos.fill(HIST("hSingle") + HIST(Selections[st]) + HIST("Rejection"), rejectedIndex);
    }
  }

  template <typename TCollision>
  bool eventSelected(const TCollision& collision, const int& multTrk)
  {

    bool isEventSelected = true;
    std::vector<bool> passedCuts(nEventSelections, true);

    if (!collision.sel8()) {
      isEventSelected = false;
      passedCuts[evSel_sel8] = false;
    }
    if (isEventSelected) {
      histos.fill(HIST("hEventCount"), evSel_sel8);
    }

    if (cfg.cEvtUseRCTFlagChecker && !rctChecker(collision)) {
      isEventSelected = false;
      passedCuts[evSel_RCTFlagsZDC] = false;
    }
    if (isEventSelected) {
      histos.fill(HIST("hEventCount"), evSel_RCTFlagsZDC);
    }

    // Occupancy
    if (cfg.cEvSelsDoOccupancySel) {
      auto occupancy = collision.trackOccupancyInTimeRange();
      if (occupancy > cfg.cEvSelsMaxOccupancy || occupancy < cfg.cEvSelsMinOccupancy) {
        isEventSelected = false;
        passedCuts[evSel_occupancy] = false;
      }
    }
    if (isEventSelected) {
      histos.fill(HIST("hEventCount"), evSel_occupancy);
    }

    if (cfg.cEvSelsNoSameBunchPileupCut) {
      if (!collision.selection_bit(o2::aod::evsel::kNoSameBunchPileup)) {
        // rejects collisions which are associated with the same "found-by-T0" bunch crossing
        // https://indico.cern.ch/event/1396220/#1-event-selection-with-its-rof
        isEventSelected = false;
        passedCuts[evSel_kNoSameBunchPileup] = false;
      }
    }
    if (isEventSelected) {
      histos.fill(HIST("hEventCount"), evSel_kNoSameBunchPileup);
    }
    if (cfg.cEvSelsIsGoodZvtxFT0vsPV) {
      if (!collision.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV)) {
        // removes collisions with large differences between z of PV by tracks and z of PV from FT0 A-C time difference
        // use this cut at low multiplicities with caution
        isEventSelected = false;
        passedCuts[evSel_kIsGoodZvtxFT0vsPV] = false;
      }
    }
    if (isEventSelected) {
      histos.fill(HIST("hEventCount"), evSel_kIsGoodZvtxFT0vsPV);
    }
    if (cfg.cEvSelsNoCollInTimeRangeStandard) {
      if (!collision.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStandard)) {
        //  Rejection of the collisions which have other events nearby
        isEventSelected = false;
        passedCuts[evSel_kNoCollInTimeRangeStandard] = false;
      }
    }
    if (isEventSelected) {
      histos.fill(HIST("hEventCount"), evSel_kNoCollInTimeRangeStandard);
    }
    if (cfg.cEvSelsNoCollInTimeRangeNarrow) {
      if (!collision.selection_bit(o2::aod::evsel::kNoCollInTimeRangeNarrow)) {
        // Rejection of the collisions which have other events nearby
        isEventSelected = false;
        passedCuts[evSel_kNoCollInTimeRangeNarrow] = false;
      }
    }
    if (isEventSelected) {
      histos.fill(HIST("hEventCount"), evSel_kNoCollInTimeRangeNarrow);
    }
    if (cfg.cEvSelsIsVertexITSTPC) {
      if (!collision.selection_bit(o2::aod::evsel::kIsVertexITSTPC)) {
        // selects collisions with at least one ITS-TPC track, and thus rejects vertices built from ITS-only tracks
        isEventSelected = false;
        passedCuts[evSel_kIsVertexITSTPC] = false;
      }
    }
    if (isEventSelected) {
      histos.fill(HIST("hEventCount"), evSel_kIsVertexITSTPC);
    }

    if (cfg.cEvSelsIsGoodITSLayersAll) {
      if (!collision.selection_bit(o2::aod::evsel::kIsGoodITSLayersAll)) {
        // New event selection bits to cut time intervals with dead ITS staves
        // https://indico.cern.ch/event/1493023/ (09-01-2025)
        isEventSelected = false;
        passedCuts[evSel_kIsGoodITSLayersAll] = false;
      }
    }
    if (isEventSelected) {
      histos.fill(HIST("hEventCount"), evSel_kIsGoodITSLayersAll);
    }
    if (cfg.cEvSelsIsGoodITSLayer0123) {
      if (!collision.selection_bit(o2::aod::evsel::kIsGoodITSLayer0123)) {
        isEventSelected = false;
        passedCuts[evSel_kIsGoodITSLayer0123] = false;
      }
    }
    if (isEventSelected) {
      histos.fill(HIST("hEventCount"), evSel_kIsGoodITSLayer0123);
    }

    if (cfg.cEvSelsUseAdditionalEventCut) {
      float vtxz = -999;
      if (collision.numContrib() > 1) {
        vtxz = collision.posZ();
        float zRes = std::sqrt(collision.covZZ());
        float minzRes = 0.25;
        int maxNumContrib = 20;
        if (zRes > minzRes && collision.numContrib() < maxNumContrib) {
          vtxz = -999;
        }
      }

      auto multNTracksPV = collision.multNTracksPV();

      if (vtxz > cfg.cEvSelsVtxZ || vtxz < -cfg.cEvSelsVtxZ || multNTracksPV < fMultPVCutLow->Eval(collision.centFT0C()) || multNTracksPV > fMultPVCutHigh->Eval(collision.centFT0C()) || multTrk < fMultCutLow->Eval(collision.centFT0C()) || multTrk > fMultCutHigh->Eval(collision.centFT0C())) {
        isEventSelected = false;
        passedCuts[evSel_MultCuts] = false;
      }
    }
    if (isEventSelected) {
      histos.fill(HIST("hEventCount"), evSel_MultCuts);
    }

    if constexpr (o2::framework::has_type_v<aod::sptablezdc::IsSelected, typename TCollision::all_columns>) {
      if (!collision.isSelected()) {
        isEventSelected = false;
        passedCuts[evSel_isSelectedZDC] = false;
      }
      if (isEventSelected) {
        histos.fill(HIST("hEventCount"), evSel_isSelectedZDC);
      }
    }

    if (spm.centrality > cfg.cCentMax || spm.centrality < cfg.cCentMin) {
      isEventSelected = false;
      passedCuts[evSel_CentCuts] = false;
    }
    histos.fill(HIST("hEventCount"), evSel_CentCuts);

    makeSelectionMatrix<kEvent>(passedCuts);

    return isEventSelected;
  }

  template <typename TrackObject>
  bool trackSelected(const TrackObject& track, const int& field)
  {

    bool isTrackSelected = true;
    std::vector<bool> passedCuts(nTrackSelections, true);

    //---- This is a lambda!!
    auto fillSpectraStudyMCReco = [&](TrackSelections sel) {
      if constexpr (o2::framework::has_type_v<aod::mctracklabel::McParticleId, typename TrackObject::all_columns>) {
        if (!track.has_mcParticle()) {
          return;
        }
        const auto mcParticle = track.template mcParticle_as<MCs>();
        if (doprocessMCReco && mcParticle.isPhysicalPrimary()) {
          registry.fill(HIST("trackMCReco/incl/hPtPerTrackSelection"), mcParticle.pt(), sel);
          if (track.sign() > 0) {
            registry.fill(HIST("trackMCReco/pos/hPtPerTrackSelection"), mcParticle.pt(), sel);
          } else if (track.sign() < 0) {
            registry.fill(HIST("trackMCReco/neg/hPtPerTrackSelection"), mcParticle.pt(), sel);
          }
        }
      }
    };
    //---- End of lambda

    if (std::fabs(track.eta()) > cfg.cTrackSelsEta) {
      isTrackSelected = false;
      passedCuts[trackSel_Eta] = false;
    }
    if (isTrackSelected) {
      histos.fill(HIST("hTrackCount"), trackSel_Eta);
      fillSpectraStudyMCReco(trackSel_Eta);
    }

    if (track.pt() < cfg.cTrackSelsPtmin || track.pt() > cfg.cTrackSelsPtmax) {
      isTrackSelected = false;
      passedCuts[trackSel_Pt] = false;
    }
    if (isTrackSelected) {
      histos.fill(HIST("hTrackCount"), trackSel_Pt);
      fillSpectraStudyMCReco(trackSel_Pt);
    }

    if (track.tpcNClsCrossedRows() < cfg.cTrackSelsNcls) {
      isTrackSelected = false;
      passedCuts[trackSel_NCls] = false;
    }
    if (isTrackSelected) {
      histos.fill(HIST("hTrackCount"), trackSel_NCls);
      fillSpectraStudyMCReco(trackSel_NCls);
    }

    double phimodn = track.phi();
    if (field < 0) {
      phimodn = o2::constants::math::TwoPI - phimodn;
    }
    if (track.sign() < 0) {
      phimodn = o2::constants::math::TwoPI - phimodn;
    }
    if (phimodn < 0) {
      LOGF(warning, "phi < 0: %g", phimodn);
    }

    phimodn += o2::constants::math::PI / 18.0; // to center gap in the middle
    phimodn = fmod(phimodn, o2::constants::math::PI / 9.0);
    if (cfg.cFillTrackQA && cfg.cFillQABefore) {
      histos.fill(HIST("incl/QA/before/pt_phi"), track.pt(), phimodn);
    }

    if (cfg.cTrackSelsUseAdditionalTrackCut) {
      if (phimodn < fPhiCutHigh->Eval(track.pt()) && phimodn > fPhiCutLow->Eval(track.pt())) {
        isTrackSelected = false;
        passedCuts[trackSel_TPCBoundary] = false; // reject track
      }
    }
    if (isTrackSelected) {
      histos.fill(HIST("hTrackCount"), trackSel_TPCBoundary);
      fillSpectraStudyMCReco(trackSel_TPCBoundary);
      if (cfg.cFillTrackQA) {
        histos.fill(HIST("incl/QA/after/pt_phi"), track.pt(), phimodn);
      }
    }

    if (track.tpcFractionSharedCls() > cfg.cTrackSelsFshcls) {
      isTrackSelected = false;
      passedCuts[trackSel_FshCls] = false;
    }
    if (isTrackSelected) {
      histos.fill(HIST("hTrackCount"), trackSel_FshCls);
      fillSpectraStudyMCReco(trackSel_FshCls);
    }

    // Only fill primary/secondary histos for MC data.
    if constexpr (o2::framework::has_type_v<aod::mctracklabel::McParticleId, typename TrackObject::all_columns>) {
      if (!track.has_mcParticle()) {
        return false;
      }
      auto mcParticle = track.template mcParticle_as<MCs>();

      if (isTrackSelected) {
        fillPrimaryHistos<kBefore, kInclusive>(mcParticle);
        if (spm.charge == kPositive) {
          fillPrimaryHistos<kBefore, kPositive>(mcParticle);
        } else {
          fillPrimaryHistos<kBefore, kNegative>(mcParticle);
        }
      }

      if (std::fabs(track.dcaXY()) > cfg.cTrackSelsDCAxy || std::fabs(track.dcaXY()) > fDCACut->Eval(track.pt())) {
        isTrackSelected = false;
        passedCuts[trackSel_DCAxy] = false;
      }
      if (isTrackSelected) {
        histos.fill(HIST("hTrackCount"), trackSel_DCAxy);
        fillSpectraStudyMCReco(trackSel_DCAxy);
      }

      if (std::fabs(track.dcaZ()) > cfg.cTrackSelsDCAz || (cfg.cTrackSelsDoDCApt && std::fabs(track.dcaZ()) > fDCACut->Eval(track.pt()))) {
        isTrackSelected = false;
        passedCuts[trackSel_DCAz] = false;
      }
      if (isTrackSelected) {
        histos.fill(HIST("hTrackCount"), trackSel_DCAz);
        fillSpectraStudyMCReco(trackSel_DCAz);
      }

      if (!track.isGlobalTrack()) {
        isTrackSelected = false;
        passedCuts[trackSel_GlobalTracks] = false;
      }
      if (isTrackSelected) {
        histos.fill(HIST("hTrackCount"), trackSel_GlobalTracks);
        fillSpectraStudyMCReco(trackSel_GlobalTracks);

        fillPrimaryHistos<kAfter, kInclusive>(mcParticle);
        if (spm.charge == kPositive) {
          fillPrimaryHistos<kAfter, kPositive>(mcParticle);
        } else {
          fillPrimaryHistos<kAfter, kNegative>(mcParticle);
        }
      }
    } else { // Only apply DCA-cuts for data (Do not fill secondary plots in between in data as we don't have that info)
      if (std::fabs(track.dcaXY()) > cfg.cTrackSelsDCAxy || std::fabs(track.dcaXY()) > fDCACut->Eval(track.pt())) {
        isTrackSelected = false;
        passedCuts[trackSel_DCAxy] = false;
      }
      if (isTrackSelected) {
        histos.fill(HIST("hTrackCount"), trackSel_DCAxy);
      }

      if (std::fabs(track.dcaZ()) > cfg.cTrackSelsDCAz || (cfg.cTrackSelsDoDCApt && std::fabs(track.dcaZ()) > fDCACut->Eval(track.pt()))) {
        isTrackSelected = false;
        passedCuts[trackSel_DCAz] = false;
      }
      if (isTrackSelected) {
        histos.fill(HIST("hTrackCount"), trackSel_DCAz);
        fillSpectraStudyMCReco(trackSel_DCAz);
      }

      if (!track.isGlobalTrack()) {
        isTrackSelected = false;
        passedCuts[trackSel_GlobalTracks] = false;
      }
      if (isTrackSelected) {
        histos.fill(HIST("hTrackCount"), trackSel_GlobalTracks);
        fillSpectraStudyMCReco(trackSel_GlobalTracks);
      }
    }

    makeSelectionMatrix<kTrack>(passedCuts);

    return isTrackSelected;
  }

  template <FillType ft, typename CollisionObject, typename TracksObject>
  inline void fillEventQA(const CollisionObject& collision, const TracksObject& tracks)
  {
    if (!cfg.cFillEventQA) {
      return;
    }

    histos.fill(HIST("QA/") + HIST(Time[ft]) + HIST("hCentFT0C"), collision.centFT0C(), spm.centWeight);
    histos.fill(HIST("QA/") + HIST(Time[ft]) + HIST("hCentNGlobal"), collision.centNGlobal(), spm.centWeight);
    histos.fill(HIST("QA/") + HIST(Time[ft]) + HIST("hCentFT0M"), collision.centFT0M(), spm.centWeight);
    histos.fill(HIST("QA/") + HIST(Time[ft]) + HIST("hCentFV0A"), collision.centFV0A(), spm.centWeight);
    histos.fill(HIST("QA/") + HIST(Time[ft]) + HIST("globalTracks_centT0C"), collision.centFT0C(), tracks.size(), spm.centWeight);
    histos.fill(HIST("QA/") + HIST(Time[ft]) + HIST("PVTracks_centT0C"), collision.centFT0C(), collision.multNTracksPV(), spm.centWeight);
    histos.fill(HIST("QA/") + HIST(Time[ft]) + HIST("globalTracks_PVTracks"), collision.multNTracksPV(), tracks.size(), spm.centWeight);
    histos.fill(HIST("QA/") + HIST(Time[ft]) + HIST("globalTracks_multT0A"), collision.multFT0A(), tracks.size(), spm.centWeight);
    histos.fill(HIST("QA/") + HIST(Time[ft]) + HIST("globalTracks_multV0A"), collision.multFV0A(), tracks.size(), spm.centWeight);
    histos.fill(HIST("QA/") + HIST(Time[ft]) + HIST("multV0A_multT0A"), collision.multFT0A(), collision.multFV0A(), spm.centWeight);
    histos.fill(HIST("QA/") + HIST(Time[ft]) + HIST("multT0C_centT0C"), collision.centFT0C(), collision.multFT0C(), spm.centWeight);
    histos.fill(HIST("QA/") + HIST(Time[ft]) + HIST("CentFT0C_vs_CentFT0Cvariant1"), collision.centFT0C(), collision.centFT0CVariant1(), spm.centWeight);
    histos.fill(HIST("QA/") + HIST(Time[ft]) + HIST("CentFT0C_vs_CentFT0M"), collision.centFT0C(), collision.centFT0M(), spm.centWeight);
    histos.fill(HIST("QA/") + HIST(Time[ft]) + HIST("CentFT0C_vs_CentFV0A"), collision.centFT0C(), collision.centFV0A(), spm.centWeight);
    histos.fill(HIST("QA/") + HIST(Time[ft]) + HIST("CentFT0C_vs_CentNGlobal"), collision.centFT0C(), collision.centNGlobal(), spm.centWeight);

    if (cfg.cFillEventPlaneQA) {
      if constexpr (o2::framework::has_type_v<aod::sptablezdc::Vertex, typename CollisionObject::all_columns>) {
        double psiA = 1.0 * std::atan2(collision.qyA(), collision.qxA());
        double psiC = 1.0 * std::atan2(collision.qyC(), collision.qxC());
        double psiFull = 1.0 * std::atan2(collision.qyA() + collision.qyC(), collision.qxA() + collision.qxC());

        histos.fill(HIST("QA/") + HIST(Time[ft]) + HIST("PsiA_vs_Cent"), psiA, collision.centFT0C(), spm.centWeight);
        histos.fill(HIST("QA/") + HIST(Time[ft]) + HIST("PsiC_vs_Cent"), psiC, collision.centFT0C(), spm.centWeight);
        histos.fill(HIST("QA/") + HIST(Time[ft]) + HIST("PsiFull_vs_Cent"), psiFull, collision.centFT0C(), spm.centWeight);
        histos.fill(HIST("QA/") + HIST(Time[ft]) + HIST("PsiA_vs_Vx"), psiA, collision.vertex()[0], spm.centWeight);
        histos.fill(HIST("QA/") + HIST(Time[ft]) + HIST("PsiC_vs_Vx"), psiC, collision.vertex()[0], spm.centWeight);
        histos.fill(HIST("QA/") + HIST(Time[ft]) + HIST("PsiFull_vs_Vx"), psiFull, collision.vertex()[0], spm.centWeight);
        histos.fill(HIST("QA/") + HIST(Time[ft]) + HIST("PsiA_vs_Vy"), psiA, collision.vertex()[1], spm.centWeight);
        histos.fill(HIST("QA/") + HIST(Time[ft]) + HIST("PsiC_vs_Vy"), psiC, collision.vertex()[1], spm.centWeight);
        histos.fill(HIST("QA/") + HIST(Time[ft]) + HIST("PsiFull_vs_Vy"), psiFull, collision.vertex()[1], spm.centWeight);
        histos.fill(HIST("QA/") + HIST(Time[ft]) + HIST("PsiA_vs_Vz"), psiA, collision.posZ(), spm.centWeight);
        histos.fill(HIST("QA/") + HIST(Time[ft]) + HIST("PsiC_vs_Vz"), psiC, collision.posZ(), spm.centWeight);
        histos.fill(HIST("QA/") + HIST(Time[ft]) + HIST("PsiFull_vs_Vz"), psiFull, collision.posZ(), spm.centWeight);
      }
    }
  }

  template <ChargeType ct, ParticleType pt, typename TrackObject>
  inline void fillHistograms(const TrackObject& track)
  {
    double weight = spm.wacc[ct][pt] * spm.weff[ct][pt] * spm.centWeight;
    float scale = 1.0;
    if (track.eta() < 0) {
      scale = -1.0;
    }

    const double invSqrtQQ = 1.0 / std::sqrt(std::fabs(spm.corrQQ));
    const double invSqrtQQx = 1.0 / std::sqrt(std::fabs(spm.corrQQx));
    const double invSqrtQQy = 1.0 / std::sqrt(std::fabs(spm.corrQQy));
    const double invMeanPtQQ = 1.0 / spm.meanPtWeight;

    const double uqA = spm.uy * spm.qyA + spm.ux * spm.qxA;
    const double uqC = spm.uy * spm.qyC + spm.ux * spm.qxC;
    const double uqCcross = spm.ux * spm.qyC + spm.uy * spm.qxC;
    const double uqACross = spm.ux * spm.qyA + spm.uy * spm.qxA;

    if (cfg.cFillGeneralV1Histos) {
      registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("vnAodd"), track.pt(), track.eta(), spm.centrality, scale * (uqA)*invSqrtQQ, weight);
      registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("vnCodd"), track.pt(), track.eta(), spm.centrality, scale * (uqC)*invSqrtQQ, weight);
      registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("vnOdd"), track.pt(), track.eta(), spm.centrality, scale * 0.5 * ((uqA) - (uqC)) * invSqrtQQ, weight);
      registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("vnEven"), track.pt(), track.eta(), spm.centrality, 0.5 * ((uqA) + (uqC)) * invSqrtQQ, weight);
      registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("vnA"), track.pt(), track.eta(), spm.centrality, (uqA)*invSqrtQQ, weight);
      registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("vnC"), track.pt(), track.eta(), spm.centrality, (uqC)*invSqrtQQ, weight);
      registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("vnCCrossTPCZDC"), track.pt(), track.eta(), spm.centrality, uqCcross * invSqrtQQ, weight);
      registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("vnACrossTPCZDC"), track.pt(), track.eta(), spm.centrality, uqACross * invSqrtQQ, weight);
    }

    if (cfg.cFillMixedHarmonics) {
      registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("MH/vnAxCxUx_MH"), track.pt(), track.eta(), spm.centrality, (spm.uxMH * spm.qxA * spm.qxC) / spm.corrQQx, weight);
      registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("MH/vnAyCyUx_MH"), track.pt(), track.eta(), spm.centrality, (spm.uxMH * spm.qyA * spm.qyC) / spm.corrQQy, weight);
      registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("MH/vnAxCyUy_MH"), track.pt(), track.eta(), spm.centrality, (spm.uyMH * spm.qxA * spm.qyC) / spm.corrQQx, weight);
      registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("MH/vnAyCxUy_MH"), track.pt(), track.eta(), spm.centrality, (spm.uyMH * spm.qyA * spm.qxC) / spm.corrQQy, weight);
    }

    if (cfg.cFillXandYterms) {
      registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("vnAx"), track.pt(), track.eta(), spm.centrality, (spm.ux * spm.qxA) * invSqrtQQx, weight);
      registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("vnAxy"), track.pt(), track.eta(), spm.centrality, (spm.ux * spm.qyA) * invSqrtQQx, weight);

      registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("vnAy"), track.pt(), track.eta(), spm.centrality, (spm.uy * spm.qyA) * invSqrtQQy, weight);
      registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("vnAyx"), track.pt(), track.eta(), spm.centrality, (spm.uy * spm.qxA) * invSqrtQQy, weight);

      registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("vnCx"), track.pt(), track.eta(), spm.centrality, (spm.ux * spm.qxC) * invSqrtQQx, weight);
      registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("vnCxy"), track.pt(), track.eta(), spm.centrality, (spm.ux * spm.qyC) * invSqrtQQ, weight);

      registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("vnCy"), track.pt(), track.eta(), spm.centrality, (spm.uy * spm.qyC) * invSqrtQQy, weight);
      registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("vnCyx"), track.pt(), track.eta(), spm.centrality, (spm.uy * spm.qxC) * invSqrtQQ, weight);
    }

    if (cfg.cFillEventPlane) { // only fill for inclusive!
      registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("vnA_EP"), track.pt(), track.eta(), spm.centrality, spm.vnA, weight);
      registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("vnC_EP"), track.pt(), track.eta(), spm.centrality, spm.vnC, weight);
      registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("vnFull_EP"), track.pt(), track.eta(), spm.centrality, spm.vnFull, weight);
    }

    if (cfg.cFillMeanPT) {
      registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("meanPT/ptV1A3D"), track.pt(), track.eta(), spm.centrality, track.pt() * ((uqA) * (invSqrtQQ * invMeanPtQQ)), weight);
      registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("meanPT/ptV1C3D"), track.pt(), track.eta(), spm.centrality, track.pt() * ((uqC) * (invSqrtQQ * invMeanPtQQ)), weight);

      if (cfg.cFillMeanPTextra) {
        registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("meanPT/hMeanPtEtaCent"), track.eta(), spm.centrality, track.pt(), weight);
        registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("meanPT/hMeanPtEtaCentPt"), track.eta(), spm.centrality, track.pt(), track.pt(), weight);
        registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("meanPT/hMeanPtCent"), spm.centrality, track.pt(), weight);

        registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("meanPT/ptV1A"), track.eta(), spm.centrality, track.pt() * ((uqA) * (invSqrtQQ * invMeanPtQQ)), weight);
        registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("meanPT/ptV1C"), track.eta(), spm.centrality, track.pt() * ((uqA) * (invSqrtQQ * invMeanPtQQ)), weight);

        registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("meanPT/ptV1Aodd"), track.eta(), spm.centrality, track.pt() * scale * ((uqA) * (invSqrtQQ * invMeanPtQQ)), weight);
        registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("meanPT/ptV1Codd"), track.eta(), spm.centrality, track.pt() * scale * ((uqA) * (invSqrtQQ * invMeanPtQQ)), weight);

        registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("meanPT/ptV1A3Dx"), track.pt(), track.eta(), spm.centrality, track.pt() * ((spm.ux * spm.qxA) * (invSqrtQQx * invMeanPtQQ)), weight);
        registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("meanPT/ptV1C3Dx"), track.pt(), track.eta(), spm.centrality, track.pt() * ((spm.ux * spm.qxC) * (invSqrtQQx * invMeanPtQQ)), weight);

        registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("meanPT/ptV1A3Dy"), track.pt(), track.eta(), spm.centrality, track.pt() * ((spm.uy * spm.qyA) * (invSqrtQQy * invMeanPtQQ)), weight);
        registry.fill(HIST(Charge[ct]) + HIST(Species[pt]) + HIST("meanPT/ptV1C3Dy"), track.pt(), track.eta(), spm.centrality, track.pt() * ((spm.uy * spm.qyC) * (invSqrtQQy * invMeanPtQQ)), weight);
      }
    }
  }

  template <FillType ft, ChargeType ct, ParticleType par, typename TrackObject>
  inline void fillTrackQA(const TrackObject& track)
  {
    if (!cfg.cFillTrackQA) {
      return;
    }

    double weight = spm.wacc[ct][par] * spm.weff[ct][par] * spm.centWeight;

    // NOTE: species[kUnidentified] = "" (when nocfg.cTrackSelDo) {
    if (cfg.cTrackSelDoTrackQAvsCent) {
      histos.fill(HIST(Charge[ct]) + HIST(Species[par]) + HIST("QA/") + HIST(Time[ft]) + HIST("hPt_Eta"), track.pt(), track.eta(), spm.centrality, weight);
      histos.fill(HIST(Charge[ct]) + HIST(Species[par]) + HIST("QA/") + HIST(Time[ft]) + HIST("hPt_Eta_uncorrected"), track.pt(), track.eta(), spm.centrality);
      histos.fill(HIST(Charge[ct]) + HIST(Species[par]) + HIST("QA/") + HIST(Time[ft]) + HIST("hPhi_Eta"), track.phi(), track.eta(), spm.centrality, weight);
      histos.fill(HIST(Charge[ct]) + HIST(Species[par]) + HIST("QA/") + HIST(Time[ft]) + HIST("hPhi_Eta_uncorrected"), track.phi(), track.eta(), spm.centrality);
    } else {
      histos.fill(HIST(Charge[ct]) + HIST(Species[par]) + HIST("QA/") + HIST(Time[ft]) + HIST("hPhi_Eta_Pt"), track.phi(), track.eta(), track.pt());
      histos.fill(HIST(Charge[ct]) + HIST(Species[par]) + HIST("QA/") + HIST(Time[ft]) + HIST("hPhi_Eta_Pt_corrected"), track.phi(), track.eta(), track.pt(), weight);
    }

    histos.fill(HIST(Charge[ct]) + HIST(Species[par]) + HIST("QA/") + HIST(Time[ft]) + HIST("hPhi_Eta_vz"), track.phi(), track.eta(), spm.vz);
    histos.fill(HIST(Charge[ct]) + HIST(Species[par]) + HIST("QA/") + HIST(Time[ft]) + HIST("hPhi_Eta_vz_corrected"), track.phi(), track.eta(), spm.vz, spm.wacc[ct][par]);
    histos.fill(HIST(Charge[ct]) + HIST(Species[par]) + HIST("QA/") + HIST(Time[ft]) + HIST("hDCAxy_pt"), track.pt(), track.dcaXY(), weight);
    histos.fill(HIST(Charge[ct]) + HIST(Species[par]) + HIST("QA/") + HIST(Time[ft]) + HIST("hDCAz_pt"), track.pt(), track.dcaZ(), weight);
    histos.fill(HIST(Charge[ct]) + HIST(Species[par]) + HIST("QA/") + HIST(Time[ft]) + HIST("hSharedClusters_pt"), track.pt(), track.tpcFractionSharedCls(), weight);
    histos.fill(HIST(Charge[ct]) + HIST(Species[par]) + HIST("QA/") + HIST(Time[ft]) + HIST("hCrossedRows_pt"), track.pt(), track.tpcNClsCrossedRows(), weight);
    histos.fill(HIST(Charge[ct]) + HIST(Species[par]) + HIST("QA/") + HIST(Time[ft]) + HIST("hCrossedRows_vs_SharedClusters"), track.tpcNClsCrossedRows(), track.tpcFractionSharedCls(), weight);
    histos.fill(HIST(Charge[ct]) + HIST(Species[par]) + HIST("QA/") + HIST(Time[ft]) + HIST("hMeanPtEta"), track.eta(), spm.centrality, track.pt(), weight);
  }

  template <FillType ft, ChargeType ct, typename TrackObject>
  inline void fillPIDQA(const TrackObject& track)
  {
    if (!cfg.cFillTrackQA) {
      return;
    }
    if constexpr (framework::has_type_v<aod::pidtof::TOFNSigmaPi, typename TrackObject::all_columns>) {
      histos.fill(HIST(Charge[ct]) + HIST("pion/") + HIST("QA/") + HIST(Time[ft]) + HIST("hNsigmaTOF_pt"), track.pt(), track.tofNSigmaPi());
      histos.fill(HIST(Charge[ct]) + HIST("pion/") + HIST("QA/") + HIST(Time[ft]) + HIST("hNsigmaTPC_pt"), track.pt(), track.tpcNSigmaPi());
      histos.fill(HIST(Charge[ct]) + HIST("kaon/") + HIST("QA/") + HIST(Time[ft]) + HIST("hNsigmaTOF_pt"), track.pt(), track.tofNSigmaKa());
      histos.fill(HIST(Charge[ct]) + HIST("kaon/") + HIST("QA/") + HIST(Time[ft]) + HIST("hNsigmaTPC_pt"), track.pt(), track.tpcNSigmaKa());
      histos.fill(HIST(Charge[ct]) + HIST("proton/") + HIST("QA/") + HIST(Time[ft]) + HIST("hNsigmaTOF_pt"), track.pt(), track.tofNSigmaPr());
      histos.fill(HIST(Charge[ct]) + HIST("proton/") + HIST("QA/") + HIST(Time[ft]) + HIST("hNsigmaTPC_pt"), track.pt(), track.tpcNSigmaPr());
      histos.fill(HIST(Charge[ct]) + HIST("QA/") + HIST(Time[ft]) + HIST("hdEdxTPC_pt"), track.pt(), track.tpcSignal());
      histos.fill(HIST(Charge[ct]) + HIST("QA/") + HIST(Time[ft]) + HIST("hBetaTOF_pt"), track.pt(), track.beta());
    }
  }

  template <FillType ft, ModeType md, typename TrackObject>
  inline void fillMCPtHistos(const TrackObject& track, int pdgCode)
  {
    registry.fill(HIST("trackMC") + HIST(Mode[md]) + HIST(Time[ft]) + HIST("incl/hPt_hadron"), track.pt(), track.eta(), spm.centrality);
    if (pdgCode > 0) {
      registry.fill(HIST("trackMC") + HIST(Mode[md]) + HIST(Time[ft]) + HIST("pos/hPt_hadron"), track.pt(), track.eta(), spm.centrality);
    } else {
      registry.fill(HIST("trackMC") + HIST(Mode[md]) + HIST(Time[ft]) + HIST("neg/hPt_hadron"), track.pt(), track.eta(), spm.centrality);
    }

    if (pdgCode == kPiPlus || pdgCode == kPiMinus) {
      registry.fill(HIST("trackMC") + HIST(Mode[md]) + HIST(Time[ft]) + HIST("incl/hPt_pion"), track.pt(), track.eta(), spm.centrality);
      if (pdgCode == kPiPlus) {
        registry.fill(HIST("trackMC") + HIST(Mode[md]) + HIST(Time[ft]) + HIST("pos/hPt_pion"), track.pt(), track.eta(), spm.centrality);
      } else {
        registry.fill(HIST("trackMC") + HIST(Mode[md]) + HIST(Time[ft]) + HIST("neg/hPt_pion"), track.pt(), track.eta(), spm.centrality);
      }
    } else if (pdgCode == kKPlus || pdgCode == kKMinus) {
      registry.fill(HIST("trackMC") + HIST(Mode[md]) + HIST(Time[ft]) + HIST("incl/hPt_kaon"), track.pt(), track.eta(), spm.centrality);
      if (pdgCode == kKPlus) {
        registry.fill(HIST("trackMC") + HIST(Mode[md]) + HIST(Time[ft]) + HIST("pos/hPt_kaon"), track.pt(), track.eta(), spm.centrality);
      } else {
        registry.fill(HIST("trackMC") + HIST(Mode[md]) + HIST(Time[ft]) + HIST("neg/hPt_kaon"), track.pt(), track.eta(), spm.centrality);
      }
    } else if (pdgCode == kProton || pdgCode == kProtonBar) {
      registry.fill(HIST("trackMC") + HIST(Mode[md]) + HIST(Time[ft]) + HIST("incl/hPt_proton"), track.pt(), track.eta(), spm.centrality);
      if (pdgCode == kProton) {
        registry.fill(HIST("trackMC") + HIST(Mode[md]) + HIST(Time[ft]) + HIST("pos/hPt_proton"), track.pt(), track.eta(), spm.centrality);
      } else {
        registry.fill(HIST("trackMC") + HIST(Mode[md]) + HIST(Time[ft]) + HIST("neg/hPt_proton"), track.pt(), track.eta(), spm.centrality);
      }
    }
  }

  template <FillType ft, ParticleType par, typename TrackObject>
  void fillAllQA(const TrackObject& track)
  {
    fillTrackQA<ft, kInclusive, par>(track);
    fillPIDQA<ft, kInclusive>(track);

    if (cfg.cFillChargeDependenceQA) {
      switch (spm.charge) {
        case kPositive: {
          fillTrackQA<ft, kPositive, par>(track);
          fillPIDQA<ft, kPositive>(track);
          break;
        }
        case kNegative: {
          fillTrackQA<ft, kNegative, par>(track);
          fillPIDQA<ft, kNegative>(track);
          break;
        }
        default: {
          break;
        }
      }
    }
  }

  void processData(ZDCCollisions::iterator const& collision, aod::BCsWithTimestamps const&, UsedTracks const& tracks)
  {

    histos.fill(HIST("hEventCount"), evSel_FilteredEvent);
    auto bc = collision.bc_as<aod::BCsWithTimestamps>();
    int standardMagField = 99999;
    auto field = (cfg.cMagField == standardMagField) ? getMagneticField(bc.timestamp()) : cfg.cMagField;

    if (bc.runNumber() != conf.lastRunNumber) {
      conf.correctionsLoaded = false;
      conf.clCentrality = false;
      conf.lastRunNumber = bc.runNumber();
      conf.mAcceptance.clear();
      LOGF(info, "Size of mAcceptance: %i (should be 0)", (int)conf.mAcceptance.size());
    }

    if (cfg.cFillQABefore) {
      fillEventQA<kBefore>(collision, tracks);
    }

    loadCorrections(bc.timestamp());

    spm.centrality = collision.centFT0C();

    if (cfg.cCentFT0Cvariant1) {
      spm.centrality = collision.centFT0CVariant1();
    }
    if (cfg.cCentFT0M) {
      spm.centrality = collision.centFT0M();
    }
    if (cfg.cCentFV0A) {
      spm.centrality = collision.centFV0A();
    }
    if (cfg.cCentNGlobal) {
      spm.centrality = collision.centNGlobal();
    }

    if (!eventSelected(collision, tracks.size())) {
      return;
    }
    // Always fill centrality histogram after event selections!
    histos.fill(HIST("hCentrality"), spm.centrality);

    spm.qxA = collision.qxA();
    spm.qyA = collision.qyA();
    spm.qxC = collision.qxC();
    spm.qyC = collision.qyC();

    spm.vz = collision.posZ();
    float vtxz = collision.posZ();

    spm.psiA = 1.0 * std::atan2(spm.qyA, spm.qxA);
    spm.psiC = 1.0 * std::atan2(spm.qyC, spm.qxC);

    int nshift = 10; // no. of iterations

    // https://twiki.cern.ch/twiki/pub/ALICE/DirectedFlowAnalysisNote/vn_ZDC_ALICE_INT_NOTE_version02.pdf
    spm.psiFull = 1.0 * std::atan2(spm.qyA + spm.qyC, spm.qxA + spm.qxC);

    // always fill these histograms!
    registry.fill(HIST("QQCorrelations/qAqCXY"), spm.centrality, spm.qxA * spm.qxC + spm.qyA * spm.qyC);
    registry.fill(HIST("QQCorrelations/qAXqCY"), spm.centrality, spm.qxA * spm.qyC);
    registry.fill(HIST("QQCorrelations/qAYqCX"), spm.centrality, spm.qyA * spm.qxC);
    registry.fill(HIST("QQCorrelations/qAXYqCXY"), spm.centrality, spm.qyA * spm.qxC + spm.qxA * spm.qyC);
    registry.fill(HIST("QQCorrelations/qAqCX"), spm.centrality, spm.qxA * spm.qxC);
    registry.fill(HIST("QQCorrelations/qAqCY"), spm.centrality, spm.qyA * spm.qyC);
    for (int ishift = 1; ishift <= nshift; ishift++) {
      registry.fill(HIST("shift/ShiftZDCC"), spm.centrality, 0.5, ishift - 0.5, std::sin(ishift * 1.0 * spm.psiC));
      registry.fill(HIST("shift/ShiftZDCC"), spm.centrality, 1.5, ishift - 0.5, std::cos(ishift * 1.0 * spm.psiC));
      registry.fill(HIST("shift/ShiftZDCA"), spm.centrality, 0.5, ishift - 0.5, std::sin(ishift * 1.0 * spm.psiA));
      registry.fill(HIST("shift/ShiftZDCA"), spm.centrality, 1.5, ishift - 0.5, std::cos(ishift * 1.0 * spm.psiA));
    }

    if (cfg.cFillEventQA) {
      histos.fill(HIST("QA/hCentFull"), spm.centrality, 1);
    }
    if (cfg.cFillEventPlaneQA) {
      histos.fill(HIST("QA/hSPplaneAC"), spm.psiA, spm.psiC, 1);
      histos.fill(HIST("QA/hSPplaneFull"), spm.psiFull, 1);
      histos.fill(HIST("QA/hCosPhiACosPhiC"), spm.centrality, std::cos(spm.psiA) * std::cos(spm.psiC));
      histos.fill(HIST("QA/hSinPhiASinPhiC"), spm.centrality, std::sin(spm.psiA) * std::sin(spm.psiC));
      histos.fill(HIST("QA/hSinPhiACosPhiC"), spm.centrality, std::sin(spm.psiA) * std::cos(spm.psiC));
      histos.fill(HIST("QA/hCosPhiASinsPhiC"), spm.centrality, std::cos(spm.psiA) * std::sin(spm.psiC));
      histos.fill(HIST("QA/hFullEvPlaneRes"), spm.centrality, -1 * std::cos(spm.psiA - spm.psiC));
    }

    // Load correlations and SP resolution needed for Scalar Product and event plane methods.
    // Only load once!
    // If not loaded set to 1

    if (!cfg.cCCDBdir_QQ.value.empty()) {
      if (!conf.clQQ) {
        auto* hcorrList = ccdb->getForTimeStamp<TList>(cfg.cCCDBdir_QQ.value, bc.timestamp());
        conf.hcorrQQ = dynamic_cast<TProfile*>(hcorrList->FindObject("qAqCXY"));
        conf.hcorrQQx = dynamic_cast<TProfile*>(hcorrList->FindObject("qAqCX"));
        conf.hcorrQQy = dynamic_cast<TProfile*>(hcorrList->FindObject("qAqCY"));
        conf.clQQ = true;
      }
      spm.corrQQ = conf.hcorrQQ->GetBinContent(conf.hcorrQQ->FindBin(spm.centrality));
      spm.corrQQx = conf.hcorrQQx->GetBinContent(conf.hcorrQQx->FindBin(spm.centrality));
      spm.corrQQy = conf.hcorrQQy->GetBinContent(conf.hcorrQQy->FindBin(spm.centrality));
    }

    double evPlaneRes = 1.;
    if (!cfg.cCCDBdir_SP.value.empty()) {
      if (!conf.clEvPlaneRes) {
        conf.hEvPlaneRes = ccdb->getForTimeStamp<TProfile>(cfg.cCCDBdir_SP.value, bc.timestamp());
        conf.clEvPlaneRes = true;
      }
      evPlaneRes = conf.hEvPlaneRes->GetBinContent(conf.hEvPlaneRes->FindBin(spm.centrality));
      if (evPlaneRes < 0) {
        LOGF(fatal, "<Cos(PsiA-PsiC)> > 0 for centrality %.2f! Cannot determine resolution.. Change centrality ranges!!!", spm.centrality);
      }
      evPlaneRes = std::sqrt(evPlaneRes);
    }

    spm.centWeight = 1.;
    if (!cfg.cCCDBdir_centrality.value.empty()) {
      if (!conf.clCentrality) {
        conf.hCentrality = ccdb->getForTimeStamp<TH1D>(cfg.cCCDBdir_centrality.value, bc.timestamp());
        conf.clCentrality = true;
      }
      double centW = conf.hCentrality->GetBinContent(conf.hCentrality->FindBin(spm.centrality));
      if (centW <= 0) {
        spm.centWeight = 0.;
        LOGF(fatal, "Centrality weight cannot be negative .. setting to 0. for (%.2f)", spm.centrality);
      } else {
        spm.centWeight = centW;
      }
    }

    // Always fill centrality histogram after event selections!
    histos.fill(HIST("hCentralityCW"), spm.centrality, spm.centWeight);

    fillEventQA<kAfter>(collision, tracks);

    ptmaps.meanPTMap->Reset();
    ptmaps.meanPTMapPos->Reset();
    ptmaps.meanPTMapNeg->Reset();

    ptmaps.relPxA->Reset();
    ptmaps.relPxC->Reset();

    ptmaps.relPxANeg->Reset();
    ptmaps.relPxAPos->Reset();

    ptmaps.relPxCNeg->Reset();
    ptmaps.relPxCPos->Reset();

    double sumPxAEvent = 0;
    double meanPxEventCount = 0;
    double sumPxCEvent = 0;

    for (const auto& track : tracks) {

      if (track.sign() == 0) {
        continue;
      }

      histos.fill(HIST("hTrackCount"), trackSel_ZeroCharge);

      spm.charge = ((track.sign() > 0)) ? kPositive : kNegative;

      if (cfg.cFillQABefore) {
        fillAllQA<kBefore, kUnidentified>(track);
      }

      if (!trackSelected(track, field)) {
        continue;
      }

      spm.meanPtWeight = 1.0;
      if (!cfg.cCCDBdir_meanPt.value.empty()) {
        if (!conf.clMeanPt) {
          conf.hMeanPt = ccdb->getForTimeStamp<TProfile2D>(cfg.cCCDBdir_meanPt.value, bc.timestamp());
          conf.clMeanPt = true;
        }
        int etaBin = conf.hMeanPt->GetXaxis()->FindBin(track.eta());
        int centBin = conf.hMeanPt->GetYaxis()->FindBin(spm.centrality);
        double weight = conf.hMeanPt->GetBinContent(etaBin, centBin);
        if (weight > 0) {
          spm.meanPtWeight = weight;
        } else {
          LOGF(info, "MeanPt cannot be negative or 0.. (weight = 1/meanPt) -> setting to 0. for (%.2f, %.2f)", track.eta(), spm.centrality);
          spm.meanPtWeight = 0.0;
        }
      }

      if (!cfg.cCCDBdir_meanPt3D.value.empty()) {
        if (!conf.clMeanPt) {
          conf.hMeanPt3D = ccdb->getForTimeStamp<TProfile3D>(cfg.cCCDBdir_meanPt.value, bc.timestamp());
          conf.clMeanPt3D = true;
        }
        int etaBin = conf.hMeanPt3D->GetXaxis()->FindBin(track.eta());
        int centBin = conf.hMeanPt3D->GetYaxis()->FindBin(spm.centrality);
        int ptBin = conf.hMeanPt3D->GetZaxis()->FindBin(track.pt());
        double weight = conf.hMeanPt3D->GetBinContent(etaBin, centBin, ptBin);
        if (weight > 0) {
          spm.meanPtWeight = weight;
        } else {
          LOGF(info, "MeanPt cannot be negative or 0.. (weight = 1/meanPt) -> setting to 0. for (%.2f, %.2f)", track.eta(), spm.centrality);
          spm.meanPtWeight = 0.0;
        }
      }

      // Add possibility to make 3D pt weights to check

      // constrain angle to 0 -> [0,0+2pi]
      auto phi = RecoDecay::constrainAngle(track.phi(), 0);

      // Fill NUA weights (last 0 is for Data see GFWWeights class (not a weight))
      // ToDo: Add pi, ka, proton here!
      if (cfg.cFillWeights) {
        fWeights->fill(phi, track.eta(), spm.vz, track.pt(), spm.centrality, 0);
        registry.fill(HIST("weights2D/hPhi_Eta_vz"), phi, track.eta(), spm.vz, 1);
      }
      if (cfg.cFillWeightsPOS && spm.charge == kPositive) {
        fWeightsPOS->fill(phi, track.eta(), spm.vz, track.pt(), spm.centrality, 0);
        registry.fill(HIST("weights2D/hPhi_Eta_vz_positive"), phi, track.eta(), spm.vz, 1);
      }
      if (cfg.cFillWeightsNEG && spm.charge == kNegative) {
        fWeightsNEG->fill(phi, track.eta(), spm.vz, track.pt(), spm.centrality, 0);
        registry.fill(HIST("weights2D/hPhi_Eta_vz_negative"), phi, track.eta(), spm.vz, 1);
      }

      // Set weff and wacc for inclusive, negative and positive hadrons
      if (!setCurrentParticleWeights(kInclusive, kUnidentified, phi, track.eta(), track.pt(), vtxz, spm.centrality)) {
        continue;
      }
      if (!setCurrentParticleWeights(spm.charge, kUnidentified, phi, track.eta(), track.pt(), vtxz, spm.centrality)) {
        continue;
      }

      histos.fill(HIST("hTrackCount"), trackSel_ParticleWeights);

      fillAllQA<kAfter, kUnidentified>(track);

      // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      spm.ux = std::cos(cfg.cHarm * phi);
      spm.uy = std::sin(cfg.cHarm * phi);

      spm.uxMH = std::cos(cfg.cHarmMixed * phi);
      spm.uyMH = std::sin(cfg.cHarmMixed * phi);
      // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

      spm.vnA = std::cos(cfg.cHarm * (phi - spm.psiA)) / evPlaneRes;
      spm.vnC = std::cos(cfg.cHarm * (phi - spm.psiC)) / evPlaneRes;
      spm.vnFull = std::cos(cfg.cHarm * (phi - spm.psiFull)) / evPlaneRes;

      // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

      spm.meanPxA = track.pt() * ((spm.uy * spm.qyA + spm.ux * spm.qxA) / (std::sqrt(std::fabs(spm.corrQQ)) * spm.meanPtWeight));
      spm.meanPxC = track.pt() * ((spm.uy * spm.qyC + spm.ux * spm.qxC) / (std::sqrt(std::fabs(spm.corrQQ)) * spm.meanPtWeight));

      fillHistograms<kInclusive, kUnidentified>(track);

      if (cfg.cFillChargeDependence) {
        switch (spm.charge) {
          case kPositive:
            fillHistograms<kPositive, kUnidentified>(track);
            break;
          case kNegative:
            fillHistograms<kNegative, kUnidentified>(track);
            break;
          default:
            break;
        }
      }

      double drelPxA = track.pt() * ((spm.uy * spm.qyA + spm.ux * spm.qxA) / std::sqrt(std::fabs(spm.corrQQ)));
      double drelPxC = track.pt() * ((spm.uy * spm.qyC + spm.ux * spm.qxC) / std::sqrt(std::fabs(spm.corrQQ)));

      double weightIncl = spm.wacc[kInclusive][kUnidentified] * spm.weff[kInclusive][kUnidentified] * spm.centWeight;
      double weightPos = spm.wacc[kPositive][kUnidentified] * spm.weff[kPositive][kUnidentified] * spm.centWeight;
      double weightNeg = spm.wacc[kNegative][kUnidentified] * spm.weff[kNegative][kUnidentified] * spm.centWeight;

      sumPxAEvent += spm.meanPxA * weightIncl;
      sumPxCEvent += spm.meanPxC * weightIncl;
      meanPxEventCount += weightIncl;

      ptmaps.meanPTMap->Fill(track.eta(), track.pt(), weightIncl);
      ptmaps.relPxA->Fill(track.eta(), drelPxA, weightIncl);
      ptmaps.relPxC->Fill(track.eta(), drelPxC, weightIncl);

      if (spm.charge == kPositive) {
        ptmaps.meanPTMapPos->Fill(track.eta(), track.pt(), weightPos);
        ptmaps.relPxAPos->Fill(track.eta(), drelPxA, weightPos);
        ptmaps.relPxCPos->Fill(track.eta(), drelPxC, weightPos);
      }

      if (spm.charge == kNegative) {
        ptmaps.meanPTMapNeg->Fill(track.eta(), track.pt(), weightNeg);
        ptmaps.relPxANeg->Fill(track.eta(), drelPxA, weightNeg);
        ptmaps.relPxCNeg->Fill(track.eta(), drelPxC, weightNeg);
      }

    } // end of track loop

    double meanPxAEvent = 0;
    double meanPxCEvent = 0;

    if (meanPxEventCount > 0) {
      meanPxAEvent = sumPxAEvent / meanPxEventCount;
      meanPxCEvent = sumPxCEvent / meanPxEventCount;
    }

    if (cfg.cFillMeanPTextra) {
      registry.fill(HIST("incl/meanPT/meanPxA"), spm.centrality, spm.psiA - spm.psiC, meanPxAEvent);
      registry.fill(HIST("incl/meanPT/meanPxC"), spm.centrality, spm.psiA - spm.psiC, meanPxCEvent);
    }

    // Now we want to fill the final relPt histogram
    // Loop over all eta and fill bins
    if (cfg.cFillMeanPTextra) {
      int nBinsEta = 8;
      for (int etabin = 1; etabin <= nBinsEta; etabin++) {
        // eta bin is 1 --> Find centbin!!
        double eta = ptmaps.meanPTMap->GetXaxis()->GetBinCenter(etabin);
        double meanPt = ptmaps.meanPTMap->GetBinContent(etabin);
        double meanPtPos = ptmaps.meanPTMapPos->GetBinContent(etabin);
        double meanPtNeg = ptmaps.meanPTMapNeg->GetBinContent(etabin);

        double drelPxA = ptmaps.relPxA->GetBinContent(etabin);
        double drelPxANeg = ptmaps.relPxANeg->GetBinContent(etabin);
        double drelPxAPos = ptmaps.relPxAPos->GetBinContent(etabin);

        double drelPxC = ptmaps.relPxC->GetBinContent(etabin);
        double drelPxCNeg = ptmaps.relPxCNeg->GetBinContent(etabin);
        double drelPxCPos = ptmaps.relPxCPos->GetBinContent(etabin);

        if (meanPt != 0) {
          registry.fill(HIST("incl/meanPT/meanRelPtA"), eta, spm.centrality, drelPxA / meanPt, spm.centWeight);
          registry.fill(HIST("incl/meanPT/meanRelPtC"), eta, spm.centrality, drelPxC / meanPt, spm.centWeight);

          if (cfg.cFillChargeDependence) {
            registry.fill(HIST("neg/meanPT/meanRelPtA"), eta, spm.centrality, drelPxANeg / meanPtNeg, spm.centWeight);
            registry.fill(HIST("pos/meanPT/meanRelPtA"), eta, spm.centrality, drelPxAPos / meanPtPos, spm.centWeight);
            registry.fill(HIST("neg/meanPT/meanRelPtC"), eta, spm.centrality, drelPxCNeg / meanPtNeg, spm.centWeight);
            registry.fill(HIST("pos/meanPT/meanRelPtC"), eta, spm.centrality, drelPxCPos / meanPtPos, spm.centWeight);
          }
        }
      }
    }
  }

  PROCESS_SWITCH(FlowSP, processData, "Process analysis for non-derived data", true);

  void processDataPID(ZDCCollisions::iterator const& collision, aod::BCsWithTimestamps const&, UsedTracksPID const& tracks)
  {

    histos.fill(HIST("hEventCount"), evSel_FilteredEvent);
    auto bc = collision.bc_as<aod::BCsWithTimestamps>();
    int standardMagField = 99999;
    auto field = (cfg.cMagField == standardMagField) ? getMagneticField(bc.timestamp()) : cfg.cMagField;

    if (bc.runNumber() != conf.lastRunNumber) {
      conf.correctionsLoaded = false;
      conf.clCentrality = false;
      conf.lastRunNumber = bc.runNumber();
      conf.mAcceptance.clear();
      LOGF(info, "Size of mAcceptance: %i (should be 0)", (int)conf.mAcceptance.size());
    }

    if (cfg.cFillQABefore) {
      fillEventQA<kBefore>(collision, tracks);
    }

    loadCorrections(bc.timestamp());

    spm.centrality = collision.centFT0C();

    if (cfg.cCentFT0Cvariant1) {
      spm.centrality = collision.centFT0CVariant1();
    }
    if (cfg.cCentFT0M) {
      spm.centrality = collision.centFT0M();
    }
    if (cfg.cCentFV0A) {
      spm.centrality = collision.centFV0A();
    }
    if (cfg.cCentNGlobal) {
      spm.centrality = collision.centNGlobal();
    }

    if (!eventSelected(collision, tracks.size())) {
      return;
    }

    if (!collision.isSelected()) { // selected by ZDCQVectors task (checks signal in ZDC) --> only possible in data not MC
      return;
    }
    histos.fill(HIST("hEventCount"), evSel_isSelectedZDC);

    // Always fill centrality histogram after event selections!
    histos.fill(HIST("hCentrality"), spm.centrality);

    spm.qxA = collision.qxA();
    spm.qyA = collision.qyA();
    spm.qxC = collision.qxC();
    spm.qyC = collision.qyC();

    spm.vz = collision.posZ();

    spm.psiA = 1.0 * std::atan2(spm.qyA, spm.qxA);
    spm.psiC = 1.0 * std::atan2(spm.qyC, spm.qxC);

    // https://twiki.cern.ch/twiki/pub/ALICE/DirectedFlowAnalysisNote/vn_ZDC_ALICE_INT_NOTE_version02.pdf
    spm.psiFull = 1.0 * std::atan2(spm.qyA + spm.qyC, spm.qxA + spm.qxC);

    if (spm.centrality > cfg.cCentMax || spm.centrality < cfg.cCentMin) {
      return;
    }

    // Load correlations and SP resolution needed for Scalar Product and event plane methods.
    // Only load once!
    // If not loaded set to 1

    if (!cfg.cCCDBdir_QQ.value.empty()) {
      if (!conf.clQQ) {
        auto* hcorrList = ccdb->getForTimeStamp<TList>(cfg.cCCDBdir_QQ.value, bc.timestamp());
        conf.hcorrQQ = dynamic_cast<TProfile*>(hcorrList->FindObject("qAqCXY"));
        conf.hcorrQQx = dynamic_cast<TProfile*>(hcorrList->FindObject("qAqCX"));
        conf.hcorrQQy = dynamic_cast<TProfile*>(hcorrList->FindObject("qAqCY"));
        conf.clQQ = true;
      }
      spm.corrQQ = conf.hcorrQQ->GetBinContent(conf.hcorrQQ->FindBin(spm.centrality));
      spm.corrQQx = conf.hcorrQQx->GetBinContent(conf.hcorrQQx->FindBin(spm.centrality));
      spm.corrQQy = conf.hcorrQQy->GetBinContent(conf.hcorrQQy->FindBin(spm.centrality));
    }

    double evPlaneRes = 1.;
    if (!cfg.cCCDBdir_SP.value.empty()) {
      if (!conf.clEvPlaneRes) {
        conf.hEvPlaneRes = ccdb->getForTimeStamp<TProfile>(cfg.cCCDBdir_SP.value, bc.timestamp());
        conf.clEvPlaneRes = true;
      }
      evPlaneRes = conf.hEvPlaneRes->GetBinContent(conf.hEvPlaneRes->FindBin(spm.centrality));
      if (evPlaneRes < 0) {
        LOGF(fatal, "<Cos(PsiA-PsiC)> > 0 for centrality %.2f! Cannot determine resolution.. Change centrality ranges!!!", spm.centrality);
      }
      evPlaneRes = std::sqrt(evPlaneRes);
    }

    spm.centWeight = 1.;
    if (!cfg.cCCDBdir_centrality.value.empty()) {
      if (!conf.clCentrality) {
        conf.hCentrality = ccdb->getForTimeStamp<TH1D>(cfg.cCCDBdir_centrality.value, bc.timestamp());
        conf.clCentrality = true;
      }
      double centW = conf.hCentrality->GetBinContent(conf.hCentrality->FindBin(spm.centrality));

      if (centW <= 0) {
        spm.centWeight = 0;
        LOGF(fatal, "Centrality weight cannot be negative .. setting to 0. for (%.2f)", spm.centrality);
      }
    }

    fillEventQA<kAfter>(collision, tracks);

    for (const auto& track : tracks) {

      ParticleType trackPID = (cfg.cFillPID || cfg.cFillPIDQA) ? getTrackPID(track) : kUnidentified;

      histos.fill(HIST("hPIDcounts"), trackPID, track.pt());

      if (track.sign() == 0) {
        continue;
      }

      histos.fill(HIST("hTrackCount"), trackSel_ZeroCharge);

      spm.charge = ((track.sign() > 0)) ? kPositive : kNegative;

      if (cfg.cFillQABefore) {
        switch (trackPID) {
          case kPions:
            fillAllQA<kBefore, kPions>(track);
            break;
          case kKaons:
            fillAllQA<kBefore, kKaons>(track);
            break;
          case kProtons:
            fillAllQA<kBefore, kProtons>(track);
            break;
          default: /* do nothing */
            break;
        }
      }

      if (!trackSelected(track, field)) {
        continue;
      }

      // constrain angle to 0 -> [0,0+2pi]
      auto phi = RecoDecay::constrainAngle(track.phi(), 0);

      switch (trackPID) {
        case kPions:
          fillAllQA<kAfter, kPions>(track);
          break;
        case kKaons:
          fillAllQA<kAfter, kKaons>(track);
          break;
        case kProtons:
          fillAllQA<kAfter, kProtons>(track);
          break;
        default: /* do nothing */
          break;
      }

      // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      spm.ux = std::cos(cfg.cHarm * phi);
      spm.uy = std::sin(cfg.cHarm * phi);

      spm.uxMH = std::cos(cfg.cHarmMixed * phi);
      spm.uyMH = std::sin(cfg.cHarmMixed * phi);
      // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

      spm.vnA = std::cos(cfg.cHarm * (phi - spm.psiA)) / evPlaneRes;
      spm.vnC = std::cos(cfg.cHarm * (phi - spm.psiC)) / evPlaneRes;
      spm.vnFull = std::cos(cfg.cHarm * (phi - spm.psiFull)) / evPlaneRes;

      // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

      fillHistograms<kInclusive, kUnidentified>(track);

      switch (trackPID) {
        case kPions:
          fillHistograms<kInclusive, kPions>(track);
          break;
        case kKaons:
          fillHistograms<kInclusive, kKaons>(track);
          break;
        case kProtons:
          fillHistograms<kInclusive, kProtons>(track);
          break;
        default: /* do nothing */
          break;
      }

      if (cfg.cFillChargeDependence) {
        switch (spm.charge) {
          case kPositive: {
            switch (trackPID) {
              case kPions:
                fillHistograms<kPositive, kPions>(track);
                break;
              case kKaons:
                fillHistograms<kPositive, kKaons>(track);
                break;
              case kProtons:
                fillHistograms<kPositive, kProtons>(track);
                break;
              default: /* do nothing */
                break;
            }
            break;
          }
          case kNegative: {
            switch (trackPID) {
              case kPions:
                fillHistograms<kNegative, kPions>(track);
                break;
              case kKaons:
                fillHistograms<kNegative, kKaons>(track);
                break;
              case kProtons:
                fillHistograms<kNegative, kProtons>(track);
                break;
              default: /* do nothing */
                break;
            }
            break;
          }
          default: 
            break;
        }
      }
    } // end of track loop
  }

  PROCESS_SWITCH(FlowSP, processDataPID, "Process analysis for non-derived data with PID", false);

  void processMCReco(CC const& collision, aod::BCsWithTimestamps const&, TCs const& tracks, FilteredTCs const& filteredTracks, MCs const& McParts, aod::McCollisions const&)
  {
    auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
    int standardMagField = 99999;
    auto field = (cfg.cMagField == standardMagField) ? getMagneticField(bc.timestamp()) : cfg.cMagField;

    spm.vz = collision.posZ();
    spm.centrality = collision.centFT0C();
    if (cfg.cCentFT0Cvariant1) {
      spm.centrality = collision.centFT0CVariant1();
    }
    if (cfg.cCentFT0M) {
      spm.centrality = collision.centFT0M();
    }
    if (cfg.cCentFV0A) {
      spm.centrality = collision.centFV0A();
    }
    if (cfg.cCentNGlobal) {
      spm.centrality = collision.centNGlobal();
    }

    histos.fill(HIST("hCentrality"), spm.centrality);

    if (cfg.cFillQABefore) {
      fillEventQA<kBefore>(collision, filteredTracks);
    }

    if (!eventSelected(collision, filteredTracks.size())) {
      return;
    }

    if (!collision.has_mcCollision()) {
      return;
    }

    fillEventQA<kAfter>(collision, filteredTracks);

    registry.fill(HIST("trackMCReco/hTrackSize_unFiltered"), tracks.size(), spm.centrality);
    registry.fill(HIST("trackMCReco/hTrackSize_Filtered"), filteredTracks.size(), spm.centrality);

    for (const auto& track : tracks) {

      if (!track.has_mcParticle()) {
        continue;
      }

      auto mcParticle = track.mcParticle_as<MCs>();

      if (track.sign() == 0.0) {
        continue;
      }
      histos.fill(HIST("hTrackCount"), trackSel_ZeroCharge);

      if (cfg.cFillWithMCParticle) {
        fillMCPtHistos<kBefore, kReco>(mcParticle, mcParticle.pdgCode());
      } else {
        fillMCPtHistos<kBefore, kReco>(track, mcParticle.pdgCode());
      }

      spm.charge = (track.sign() > 0) ? kPositive : kNegative;

      int minVal = 100;
      if (cfg.cFilterLeptons && std::abs(mcParticle.pdgCode()) < minVal) {
        continue;
      }

      // This neglects PID (for now) later use getPID like in data.
      if (cfg.cFillQABefore) {
        fillAllQA<kBefore, kUnidentified>(track);
        if (cfg.cFillPIDQA) {
          switch (std::abs(mcParticle.pdgCode())) {
            case kPiPlus:
              fillAllQA<kBefore, kPions>(track);
              break;
            case kKPlus:
              fillAllQA<kBefore, kKaons>(track);
              break;
            case kProton:
              fillAllQA<kBefore, kProtons>(track);
              break;
            default:
              break;
          }
        }
      }

      if (!trackSelected(track, field)) {
        continue;
      }

      auto phi = RecoDecay::constrainAngle(track.phi(), 0);

      if (cfg.cFillWeights) {
        fWeights->fill(phi, track.eta(), spm.vz, track.pt(), spm.centrality, 0);
        registry.fill(HIST("weights2D/hPhi_Eta_vz"), phi, track.eta(), spm.vz, 1);
      }
      if (cfg.cFillWeightsPOS && spm.charge == kPositive) {
        fWeightsPOS->fill(phi, track.eta(), spm.vz, track.pt(), spm.centrality, 0);
        registry.fill(HIST("weights2D/hPhi_Eta_vz_positive"), phi, track.eta(), spm.vz, 1);
      }
      if (cfg.cFillWeightsNEG && spm.charge == kNegative) {
        fWeightsNEG->fill(phi, track.eta(), spm.vz, track.pt(), spm.centrality, 0);
        registry.fill(HIST("weights2D/hPhi_Eta_vz_negative"), phi, track.eta(), spm.vz, 1);
      }

      if (!mcParticle.isPhysicalPrimary()) {
        continue;
      }

      registry.fill(HIST("trackMCReco/incl/hPtMCPtTrack"), mcParticle.pt(), track.pt());
      registry.fill(HIST("trackMCReco/incl/hEtaMCEtaTrack"), mcParticle.eta(), track.eta());
      if (spm.charge == kPositive) {
        registry.fill(HIST("trackMCReco/pos/hPtMCPtTrack"), mcParticle.pt(), track.pt());
        registry.fill(HIST("trackMCReco/pos/hEtaMCEtaTrack"), mcParticle.eta(), track.eta());
      } else if (spm.charge == kNegative) {
        registry.fill(HIST("trackMCReco/neg/hPtMCPtTrack"), mcParticle.pt(), track.pt());
        registry.fill(HIST("trackMCReco/neg/hEtaMCEtaTrack"), mcParticle.eta(), track.eta());
      }

      if (cfg.cFillWithMCParticle) {
        fillMCPtHistos<kAfter, kReco>(mcParticle, mcParticle.pdgCode());
      } else {
        fillMCPtHistos<kAfter, kReco>(track, mcParticle.pdgCode());
      }

      fillAllQA<kAfter, kUnidentified>(track);

      if (cfg.cFillPIDQA) {
        switch (std::abs(mcParticle.pdgCode())) {
          case kPions:
            fillAllQA<kAfter, kPions>(track);
            break;
          case kKaons:
            fillAllQA<kAfter, kKaons>(track);
            break;
          case kProtons:
            fillAllQA<kAfter, kProtons>(track);
            break;
          default:
            break;
        }
      }

    } // end of track loop

    if (cfg.cDoGeneratedInReco) {

      auto mcCollision = collision.mcCollision();
      float vtxz = mcCollision.posZ();

      // get McParticles which belong to mccollision
      auto partSlice = McParts.sliceBy(partPerMcCollision, mcCollision.globalIndex());

      for (const auto& particle : partSlice) {

        if (!particle.isPhysicalPrimary()) {
          continue;
        }

        auto pdgCode = particle.pdgCode();
        auto pdgInfo = pdg->GetParticle(pdgCode);

        if (std::abs(pdgInfo->Charge()) < 1) {
          continue;
        }

        spm.charge = (pdgInfo->Charge() > 0) ? kPositive : kNegative;

        int minVal = 100;
        if (cfg.cFilterLeptons && std::abs(pdgCode) < minVal) {
          continue;
        }

        fillMCPtHistos<kBefore, kGen>(particle, pdgCode);

        registry.fill(HIST("trackMCGen/before/incl/phi_eta_vtxZ_gen"), particle.phi(), particle.eta(), vtxz);

        if (spm.charge == kPositive) {
          registry.fill(HIST("trackMCGen/before/pos/phi_eta_vtxZ_gen"), particle.phi(), particle.eta(), vtxz);
        } else {
          registry.fill(HIST("trackMCGen/before/neg/phi_eta_vtxZ_gen"), particle.phi(), particle.eta(), vtxz);
        }

        if (particle.eta() < -cfg.cTrackSelsEta || particle.eta() > cfg.cTrackSelsEta || particle.pt() < cfg.cTrackSelsPtmin || particle.pt() > cfg.cTrackSelsPtmax) {
          continue;
        }

        fillMCPtHistos<kAfter, kGen>(particle, pdgCode);

        registry.fill(HIST("trackMCGen/after/incl/phi_eta_vtxZ_gen"), particle.phi(), particle.eta(), vtxz);

        if (spm.charge == kPositive) {
          registry.fill(HIST("trackMCGen/after/pos/phi_eta_vtxZ_gen"), particle.phi(), particle.eta(), vtxz);
        } else {
          registry.fill(HIST("trackMCGen/after/neg/phi_eta_vtxZ_gen"), particle.phi(), particle.eta(), vtxz);
        }
      }
    }
  }
  PROCESS_SWITCH(FlowSP, processMCReco, "Process analysis for MC reconstructed events", false);

  void processMCGen(aod::McCollisions const& mcCollisions, CCs const& collisions, TCs const& tracks, FilteredTCs const& filteredTracks, MCs const& McParts)
  {

    for (const auto& mcCollision : mcCollisions) {
      spm.centrality = -1;
      bool colSelected = true;

      // get McParticles which belong to mccollision
      auto partSlice = McParts.sliceBy(partPerMcCollision, mcCollision.globalIndex());

      // get reconstructed collision which belongs to mccollision
      auto colSlice = collisions.sliceBy(colPerMcCollision, mcCollision.globalIndex());
      registry.fill(HIST("trackMCGen/nCollReconstructedPerMcCollision"), colSlice.size());
      if (colSlice.size() != 1) { // check if MC collision is only reconstructed once! (https://indico.cern.ch/event/1425820/contributions/6170879/attachments/2947721/5180548/DDChinellato-O2AT4-HandsOn-03a.pdf)
        continue;
      }

      for (const auto& col : colSlice) {
        // get tracks that belong to reconstructed collision
        auto trackSlice = tracks.sliceBy(trackPerCollision, col.globalIndex());

        // get filtered tracks that belong to reconstructed collision
        // mcReco uses filtered tracks
        auto filteredTrackSlice = filteredTracks.sliceBy(trackPerCollision, col.globalIndex());

        spm.centrality = col.centFT0C();
        if (cfg.cCentFT0Cvariant1) {
          spm.centrality = col.centFT0CVariant1();
        }
        if (cfg.cCentFT0M) {
          spm.centrality = col.centFT0M();
        }
        if (cfg.cCentFV0A) {
          spm.centrality = col.centFV0A();
        }
        if (cfg.cCentNGlobal) {
          spm.centrality = col.centNGlobal();
        }

        if (cfg.cFillQABefore) {
          fillEventQA<kBefore>(col, filteredTrackSlice);
        }

        if (trackSlice.size() < 1) {
          colSelected = false;
          continue;
        }
        if (!eventSelected(col, filteredTrackSlice.size())) {
          colSelected = false;
          continue;
        }

        if (spm.centrality > cfg.cCentMax || spm.centrality < cfg.cCentMin) {
          colSelected = false;
          continue;
        }
        histos.fill(HIST("hEventCount"), evSel_CentCuts);

        fillEventQA<kAfter>(col, filteredTrackSlice);

      } // leave reconstructed collision loop

      if (!colSelected) {
        continue;
      }

      float vtxz = mcCollision.posZ();

      for (const auto& particle : partSlice) {
        if (!particle.isPhysicalPrimary()) {
          continue;
        }

        auto pdgCode = particle.pdgCode();
        auto pdgInfo = pdg->GetParticle(pdgCode);

        if (std::abs(pdgInfo->Charge()) < 1) {
          continue;
        }

        spm.charge = (pdgInfo->Charge() > 0) ? kPositive : kNegative;

        int minVal = 100;
        if (cfg.cFilterLeptons && std::abs(pdgCode) < minVal) {
          continue;
        }

        fillMCPtHistos<kBefore, kGen>(particle, pdgCode);

        registry.fill(HIST("trackMCGen/before/incl/phi_eta_vtxZ_gen"), particle.phi(), particle.eta(), vtxz);

        if (spm.charge == kPositive) {
          registry.fill(HIST("trackMCGen/before/pos/phi_eta_vtxZ_gen"), particle.phi(), particle.eta(), vtxz);
        } else {
          registry.fill(HIST("trackMCGen/before/neg/phi_eta_vtxZ_gen"), particle.phi(), particle.eta(), vtxz);
        }

        if (particle.eta() < -cfg.cTrackSelsEta || particle.eta() > cfg.cTrackSelsEta || particle.pt() < cfg.cTrackSelsPtmin || particle.pt() > cfg.cTrackSelsPtmax) {
          continue;
        }

        fillMCPtHistos<kAfter, kGen>(particle, pdgCode);

        registry.fill(HIST("trackMCGen/after/incl/phi_eta_vtxZ_gen"), particle.phi(), particle.eta(), vtxz);

        if (spm.charge == kPositive) {
          registry.fill(HIST("trackMCGen/after/pos/phi_eta_vtxZ_gen"), particle.phi(), particle.eta(), vtxz);
        } else {
          registry.fill(HIST("trackMCGen/after/neg/phi_eta_vtxZ_gen"), particle.phi(), particle.eta(), vtxz);
        }
      } // end of parts
    }
  }
  PROCESS_SWITCH(FlowSP, processMCGen, "Process analysis for MC generated events", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{
    adaptAnalysisTask<FlowSP>(cfgc)};
}
