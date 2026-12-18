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
/// \file lambdaJetPolarizationIons.cxx
/// \brief Lambda and antiLambda polarization analysis task using raw data
///
/// \author Cicero Domenico Muncinelli <cicero.domenico.muncinelli@cern.ch>, Campinas State University
//
// Jet Polarization Ions task
// ================
//
// This code loops over a V0Datas table and produces standard derived
// data as output. In the post-processing stage, this analysis aims
// to measure the formation of vorticity rings in HI collisions.
//
//    Comments, questions, complaints, suggestions?
//    Please write to:
//    cicero.domenico.muncinelli@cern.ch
//

#include "PWGLF/DataModel/lambdaJetPolarizationIons.h"

#include "ctpRateFetcher.h"

#include "PWGJE/Core/JetBkgSubUtils.h"
#include "PWGJE/Core/JetUtilities.h"
#include "PWGLF/DataModel/LFStrangenessPIDTables.h"
#include "PWGLF/DataModel/LFStrangenessTables.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/CCDB/RCTSelectionFlags.h"
#include "Common/Core/RecoDecay.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h" // for pp
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CCDB/CcdbApi.h>
#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <DataFormatsParameters/GRPMagField.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/DataTypes.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <TF1.h>
#include <TH1.h>
#include <TH2.h>

#include <fastjet/AreaDefinition.hh>
#include <fastjet/ClusterSequence.hh>
#include <fastjet/ClusterSequenceArea.hh>
#include <fastjet/GhostedAreaSpec.hh>
#include <fastjet/JetDefinition.hh>
#include <fastjet/PseudoJet.hh>

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::aod::rctsel;

///// Aliases for joined tables
/// Collisions:
using SelCollisions = soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Cs, aod::CentFT0Ms, aod::CentFV0As,
                                aod::PVMults, aod::FT0Mults, aod::FV0Mults>; // Added PVMults to get MultNTracksPVeta1 as centrality estimator
/// V0s and Daughter tracks:
using V0CandidatesWithTOF = soa::Join<aod::V0Datas, aod::V0TOFPIDs, aod::V0TOFNSigmas>; // Tables created by o2-analysis-lf-strangenesstofpid
using DauTracks = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::pidTPCFullPi, aod::pidTPCFullPr>;
/// Jets:
// using JetTracks = soa::Join<aod::Tracks, aod::TracksIU, aod::TracksExtra, aod::TracksDCA>; // Simpler tracks access, yet can't pass this and DauTracks as subscriptions simultaneously.
/// MC:
// using SimCollisions = soa::Join<aod::McCollisionLabels, aod::Collisions, aod::EvSels>;
// using DauTracksMC = soa::Join<DaughterTracks, aod::McTrackLabels>;

enum CentEstimator {
  kCentFT0C = 0,
  kCentFT0M,
  kCentFV0A
};

enum JetAlgorithm {
  kKt = 0,
  kCambridgeAachen,
  kAntiKt
};

enum JetRecombScheme {
  kEScheme = 0,
  kPtScheme = 1,
  kPt2Scheme = 2,
  kWTAScheme = 7
};

enum JetType {
  kChargedJet = 0,
  kFullJet,
  kPhotonJet,
  kZJet
};

enum BkgSubtraction {
  kNoSubtraction = 0,
  kAreaBased,
  kConstituentBased
};

//////////////////////////////////////////////
struct lambdajetpolarizationions {
  Produces<o2::aod::RingLaV0s> tableV0s;
  Produces<o2::aod::RingJets> tableJets;
  Produces<o2::aod::RingLeadPs> tableLeadParticles;
  Produces<o2::aod::RingCollisions> tableCollisions;

  // Define histogram registries:
  HistogramRegistry histos{"Histos", {}, OutputObjHandlingPolicy::AnalysisObject};

  // master analysis switches
  Configurable<bool> analyseLambda{"analyseLambda", true, "process Lambda-like candidates"};
  Configurable<bool> analyseAntiLambda{"analyseAntiLambda", true, "process AntiLambda-like candidates"};

  Configurable<bool> doPPAnalysis{"doPPAnalysis", false, "if in pp, set to true. Default is HI"};
  Configurable<std::string> irSource{"irSource", "ZNChadronic", "Estimator of the interaction rate (Recommended: pp --> T0VTX, Pb-Pb --> ZNChadronic)"}; // Renamed David's "ZNC hadronic" to the proper code "ZNChadronic"
  Configurable<int> centralityEstimatorForQA{"centralityEstimatorForQA", kCentFT0M, "Run 3 centrality estimator (0:CentFT0C, 1:CentFT0M, 2:CentFV0A)"};  // Default is FT0M

  /////////////////////////////////////////////
  Configurable<bool> doEventQA{"doEventQA", true, "do event QA histograms"};
  // Configurable<bool> qaCentrality{"qaCentrality", false, "qa centrality flag: check base raw values"};
  Configurable<bool> doTopoQA{"doTopoQA", true, "do topological variables QA histograms"};
  Configurable<bool> doV0KinematicQA{"doV0KinematicQA", true, "do kinematic variables QA histograms"};
  Configurable<bool> doArmenterosQA{"doArmenterosQA", false, "do Armenteros QA histograms"};
  Configurable<bool> doTPCQA{"doTPCQA", false, "do TPC QA histograms"};
  Configurable<bool> doTOFQA{"doTOFQA", false, "do TOF QA histograms"};
  Configurable<bool> doJetKinematicsQA{"doJetKinematicsQA", false, "do pT,Eta,Phi QA histograms for jets"};
  /////////////////////////////////////////////

  // /////////////////////////////////////////////
  // MC block -- not implemented! (TODO)
  // Configurable<bool> doMCAssociation{"doMCAssociation", true, "if MC, do MC association"};
  // Configurable<bool> doTreatPiToMuon{"doTreatPiToMuon", false, "Take pi decay into muon into account in MC"};
  // Configurable<bool> doCollisionAssociationQA{"doCollisionAssociationQA", true, "check collision association"};
  // /////////////////////////////////////////////

  // TODO: COMPLEMENTARY ANALYSES TO STUDY SPURIOUS POLARIZATION SOURCES!
  // TODO: add an event plane selection procedure to get an angle between the global polarization axis and the jet axis to uncouple polarizations?
  // TODO: (related to previous comment) if we already have event plane, also estimate v_2-caused polarization. Hydro papers indicate observable is unsensitive to this spurious polarization, but this is a perfect consistency check.
  // TODO: add a longitudinal polarization block of code to estimate other sources of polarization (and possibly study their differential dependence on the angle wrlt the jets and their rings)?
  // TODO: add a block of code that calculates polarization from Lambda fragmentation to estimate the contamination of this third source of polarization

  // Configurable groups:
  struct : ConfigurableGroup {
    std::string prefix = "eventSelections"; // JSON group name
    Configurable<bool> requireSel8{"requireSel8", true, "require sel8 event selection"};
    Configurable<bool> requireTriggerTVX{"requireTriggerTVX", true, "require FT0 vertex (acceptable FT0C-FT0A time difference) at trigger level"}; // part of sel8, actually
    // Detector status:
    Configurable<bool> rejectITSROFBorder{"rejectITSROFBorder", true, "reject events at ITS ROF border (Run 3 only)"};                                                     // part of sel8, actually
    Configurable<bool> rejectTFBorder{"rejectTFBorder", true, "reject events at TF border (Run 3 only)"};                                                                  // part of sel8, actually
    Configurable<bool> requireGoodITSLayersAll{"requireGoodITSLayersAll", false, "require number of inactive chips on all ITS layers to be below maximum allowed values"}; // Based off ITS holes DPG AOT selection
    // Vertex quality:
    Configurable<bool> requireIsVertexITSTPC{"requireIsVertexITSTPC", false, "require events with at least one ITS-TPC track (Run 3 only)"};
    Configurable<bool> requireIsGoodZvtxFT0VsPV{"requireIsGoodZvtxFT0VsPV", true, "require events with PV position along z consistent (within 1 cm) between PV reconstructed using tracks and PV using FT0 A-C time difference (Run 3 only)"}; // o2::aod::evsel::kIsGoodZvtxFT0vsPV. Recommended for OO
    Configurable<bool> requireIsVertexTOFmatched{"requireIsVertexTOFmatched", false, "require events with at least one of vertex contributors matched to TOF (Run 3 only)"};
    Configurable<bool> requireIsVertexTRDmatched{"requireIsVertexTRDmatched", false, "require events with at least one of vertex contributors matched to TRD (Run 3 only)"};
    Configurable<float> maxZVtxPosition{"maxZVtxPosition", 10., "max Z vtx position [cm]"};
    // Pileup and cannibalism rejection:
    Configurable<bool> rejectSameBunchPileup{"rejectSameBunchPileup", true, "reject collisions in case of pileup with another collision in the same foundBC (Run 3 only)"}; // o2::aod::evsel::kNoSameBunchPileup. Recommended for OO
    Configurable<bool> requireNoCollInTimeRangeStd{"requireNoCollInTimeRangeStd", false, "reject collisions corrupted by the cannibalism, with other collisions within +/- 2 microseconds or mult above a certain threshold in -4 - -2 microseconds (Run 3 only)"};
    Configurable<bool> requireNoCollInTimeRangeStrict{"requireNoCollInTimeRangeStrict", false, "reject collisions corrupted by the cannibalism, with other collisions within +/- 10 microseconds (Run 3 only)"};
    Configurable<bool> requireNoCollInTimeRangeNarrow{"requireNoCollInTimeRangeNarrow", false, "reject collisions corrupted by the cannibalism, with other collisions within +/- 2 microseconds (Run 3 only)"};
    Configurable<bool> requireNoCollInROFStd{"requireNoCollInROFStd", false, "reject collisions corrupted by the cannibalism, with other collisions within the same ITS ROF with mult. above a certain threshold (Run 3 only)"};
    Configurable<bool> requireNoCollInROFStrict{"requireNoCollInROFStrict", false, "reject collisions corrupted by the cannibalism, with other collisions within the same ITS ROF (Run 3 only)"};
    // Physics selections:
    Configurable<bool> requireINEL0{"requireINEL0", true, "require INEL>0 event selection. Only applied in pp"}; // Only truly useful in pp. Also only ever applied in pp
    Configurable<bool> requireINEL1{"requireINEL1", false, "require INEL>1 event selection. Only applied in pp"};
    // MC:
    Configurable<bool> useEvtSelInDenomEff{"useEvtSelInDenomEff", false, "Consider event selections in the recoed <-> gen collision association for the denominator (or numerator) of the acc. x eff. (or signal loss)?"};
    Configurable<bool> applyZVtxSelOnMCPV{"applyZVtxSelOnMCPV", true, "Apply Z-vtx cut on the PV of the generated collision?"}; // I see no reason as to not do this by default
    // Occupancy:
    Configurable<bool> useFT0CbasedOccupancy{"useFT0CbasedOccupancy", false, "Use sum of FT0-C amplitudes for estimating occupancy? (if not, use track-based definition)"};
    Configurable<float> minOccupancy{"minOccupancy", -1, "minimum occupancy from neighbouring collisions"};
    Configurable<float> maxOccupancy{"maxOccupancy", -1, "maximum occupancy from neighbouring collisions"};
    // Interaction rate:
    Configurable<float> minIR{"minIR", -1, "minimum IR collisions"};
    Configurable<float> maxIR{"maxIR", -1, "maximum IR collisions"};
  } eventSelections;

  struct : ConfigurableGroup {
    std::string prefix = "v0Selections"; // JSON group name
    Configurable<int> v0TypeSelection{"v0TypeSelection", 1, "select on a certain V0 type (leave negative if no selection desired)"};

    Configurable<float> rapidityCut{"rapidityCut", 1.0f, "rapidity"}; // This is actually a physics cut, not a proper acceptance cut
    // Selection criteria: acceptance of daughters
    Configurable<float> daughterEtaCut{"daughterEtaCut", 999.f, "max eta for daughters (in abs value)"}; // Default is 0.8f in LF analyses. Set configurable to a null-cut value

    // Standard 5 topological criteria -- Closed a bit more for the Lambda analysis
    Configurable<float> v0cospa{"v0cospa", 0.995, "min V0 CosPA"};              // Default is 0.97
    Configurable<float> dcav0dau{"dcav0dau", 1.2, "max DCA V0 Daughters (cm)"}; // Default is 1.0 in v0builder
    // Configurable<float> dcanegtopv{"dcanegtopv", .2, "min DCA Neg To PV (cm)"}; // Default is .05
    // Configurable<float> dcapostopv{"dcapostopv", .05, "min DCA Pos To PV (cm)"}; // Default is .05
    // Renamed for better consistency of candidate selection (the cut is not determined by charge, but by mass and how deflected the daughter is):
    Configurable<float> dcaPionToPV{"dcaPionToPV", .05, "min DCA pion-like daughter To PV (cm)"};       // .2 would suppress primary pion background, but we need to reduce fake-polarization signals enhanced by DCA-to-PV cuts
    Configurable<float> dcaProtonToPV{"dcaProtonToPV", .05, "min DCA proton-like daughter To PV (cm)"}; // Default is .05
    Configurable<float> v0radius{"v0radius", 1.0, "minimum V0 radius (cm)"};                            // Default is 1.2
    Configurable<float> v0radiusMax{"v0radiusMax", 1E5, "maximum V0 radius (cm)"};
    Configurable<float> lambdaLifetimeCut{"lambdaLifetimeCut", 30., "lifetime cut (c*tau) for Lambda (cm)"}; // For soft Lambdas, expect V0Radius < 30 cm. For hard ones, it can be > 30 cm.

    // invariant mass selection
    Configurable<float> compMassRejection{"compMassRejection", -1, "Competing mass rejection (GeV/c^2)"}; // This was creating bumps in the pp analysis code's invariant mass. Turned off for now.

    // Track quality
    Configurable<int> minTPCrows{"minTPCrows", 70, "minimum TPC crossed rows"};
    Configurable<int> minITSclusters{"minITSclusters", 3, "minimum ITS clusters"}; // Default is off
    Configurable<float> minTPCrowsOverFindableClusters{"minTPCrowsOverFindableClusters", -1, "minimum nbr of TPC crossed rows over findable clusters"};
    Configurable<float> minTPCfoundOverFindableClusters{"minTPCfoundOverFindableClusters", -1, "minimum nbr of found over findable TPC clusters"};
    Configurable<float> maxFractionTPCSharedClusters{"maxFractionTPCSharedClusters", 1e+09, "maximum fraction of TPC shared clusters"};
    Configurable<float> maxITSchi2PerNcls{"maxITSchi2PerNcls", 36.0f, "maximum ITS chi2 per clusters"}; // Default is 1e+09. New values from StraInJets recommendations
    Configurable<float> maxTPCchi2PerNcls{"maxTPCchi2PerNcls", 4.0f, "maximum TPC chi2 per clusters"};  // Default is 1e+09
    Configurable<bool> skipTPConly{"skipTPConly", false, "skip V0s comprised of at least one TPC only prong"};
    Configurable<bool> requirePosITSonly{"requirePosITSonly", false, "require that positive track is ITSonly (overrides TPC quality)"};
    Configurable<bool> requireNegITSonly{"requireNegITSonly", false, "require that negative track is ITSonly (overrides TPC quality)"};
    Configurable<bool> rejectPosITSafterburner{"rejectPosITSafterburner", false, "reject positive track formed out of afterburner ITS tracks"};
    Configurable<bool> rejectNegITSafterburner{"rejectNegITSafterburner", false, "reject negative track formed out of afterburner ITS tracks"};
    Configurable<bool> requirePosITSafterburnerOnly{"requirePosITSafterburnerOnly", false, "require positive track formed out of afterburner ITS tracks"};
    Configurable<bool> requireNegITSafterburnerOnly{"requireNegITSafterburnerOnly", false, "require negative track formed out of afterburner ITS tracks"};
    Configurable<bool> rejectTPCsectorBoundary{"rejectTPCsectorBoundary", false, "reject tracks close to the TPC sector boundaries"};
    Configurable<std::string> phiLowCut{"phiLowCut", "0.06/x+pi/18.0-0.06", "Low azimuth cut parametrisation"};
    Configurable<std::string> phiHighCut{"phiHighCut", "0.1/x+pi/18.0+0.06", "High azimuth cut parametrisation"};

    // PID (TPC/TOF)
    Configurable<float> tpcPidNsigmaCut{"tpcPidNsigmaCut", 5, "tpcPidNsigmaCut"}; // Default is 5
    Configurable<float> tofPidNsigmaCutLaPr{"tofPidNsigmaCutLaPr", 1e+6, "tofPidNsigmaCutLaPr"};
    Configurable<float> tofPidNsigmaCutLaPi{"tofPidNsigmaCutLaPi", 1e+6, "tofPidNsigmaCutLaPi"};

    // PID (TOF)
    Configurable<float> maxDeltaTimeProton{"maxDeltaTimeProton", 1e+9, "check maximum allowed time"};
    Configurable<float> maxDeltaTimePion{"maxDeltaTimePion", 1e+9, "check maximum allowed time"};
  } v0Selections;

  // Helpers for the "isTrackFarFromTPCBoundary" function:
  TF1* fPhiCutLow = new TF1("fPhiCutLow", v0Selections.phiLowCut.value.data(), 0, 100);
  TF1* fPhiCutHigh = new TF1("fPhiCutHigh", v0Selections.phiHighCut.value.data(), 0, 100);

  // Run Condition Table (RCT) configurables
  struct : ConfigurableGroup {
    std::string prefix = "rctConfigurations"; // JSON group name
    Configurable<std::string> cfgRCTLabel{"cfgRCTLabel", "CBT", "Which detector condition requirements? (CBT, CBT_hadronPID, CBT_electronPID, CBT_calo, CBT_muon, CBT_muon_glo)"};
    Configurable<bool> cfgCheckZDC{"cfgCheckZDC", false, "Include ZDC flags in the bit selection (for Pb-Pb only)"};
    Configurable<bool> cfgTreatLimitedAcceptanceAsBad{"cfgTreatLimitedAcceptanceAsBad", false, "reject all events where the detectors relevant for the specified Runlist are flagged as LimitedAcceptance"};
  } rctConfigurations;
  RCTFlagsChecker rctFlagsChecker{rctConfigurations.cfgRCTLabel.value};

  // ML SELECTIONS BLOCK -- NOT IMPLEMENTED! (TODO)

  // CCDB options
  struct : ConfigurableGroup {
    std::string prefix = "ccdbConfigurations"; // JSON group name
    Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "url of the ccdb repository"};
    Configurable<std::string> grpPath{"grpPath", "GLO/GRP/GRP", "Path of the grp file"};
    Configurable<std::string> grpmagPath{"grpmagPath", "GLO/Config/GRPMagField", "CCDB path of the GRPMagField object"};
    Configurable<std::string> lutPath{"lutPath", "GLO/Param/MatLUT", "Path of the Lut parametrization"};
    Configurable<std::string> geoPath{"geoPath", "GLO/Config/GeometryAligned", "Path of the geometry file"};
    Configurable<std::string> mVtxPath{"mVtxPath", "GLO/Calib/MeanVertex", "Path of the mean vertex file"};

    // manual magnetic field:
    Configurable<bool> useCustomMagField{"useCustomMagField", false, "Use custom magnetic field value"};
    Configurable<float> customMagField{"customMagField", 5.0f, "Manually set magnetic field"};
  } ccdbConfigurations;

  // Instantiating CCDB:
  o2::ccdb::CcdbApi ccdbApi;
  Service<o2::ccdb::BasicCCDBManager> ccdb{};

  // Other useful variables:
  ctpRateFetcher rateFetcher;
  int mRunNumber{};
  float magField{};
  // For some binning variables:
  int mBinHasRingJet{};
  int mBinHasRingV0{};
  o2::parameters::GRPMagField* grpmag = nullptr;

  // Histogram axes configuration:
  struct : ConfigurableGroup {
    std::string prefix = "axisConfigurations"; // JSON group name
    ConfigurableAxis axisPt{"axisPt", {VARIABLE_WIDTH, 0.0f, 0.1f, 0.2f, 0.3f, 0.4f, 0.5f, 0.6f, 0.7f, 0.8f, 0.9f, 1.0f, 1.1f, 1.2f, 1.3f, 1.4f, 1.5f, 1.6f, 1.7f, 1.8f, 1.9f, 2.0f, 2.2f, 2.4f, 2.6f, 2.8f, 3.0f, 3.2f, 3.4f, 3.6f, 3.8f, 4.0f, 4.4f, 4.8f, 5.2f, 5.6f, 6.0f, 6.5f, 7.0f, 7.5f, 8.0f, 9.0f, 10.0f, 11.0f, 12.0f, 13.0f, 14.0f, 15.0f, 17.0f, 19.0f, 21.0f, 23.0f, 25.0f, 30.0f, 35.0f, 40.0f, 50.0f}, "pt axis for analysis"};
    ConfigurableAxis axisPtXi{"axisPtXi", {VARIABLE_WIDTH, 0.0f, 0.1f, 0.2f, 0.3f, 0.4f, 0.5f, 0.6f, 0.7f, 0.8f, 0.9f, 1.0f, 1.1f, 1.2f, 1.3f, 1.4f, 1.5f, 1.6f, 1.7f, 1.8f, 1.9f, 2.0f, 2.2f, 2.4f, 2.6f, 2.8f, 3.0f, 3.2f, 3.4f, 3.6f, 3.8f, 4.0f, 4.4f, 4.8f, 5.2f, 5.6f, 6.0f, 6.5f, 7.0f, 7.5f, 8.0f, 9.0f, 10.0f, 11.0f, 12.0f, 13.0f, 14.0f, 15.0f, 17.0f, 19.0f, 21.0f, 23.0f, 25.0f, 30.0f, 35.0f, 40.0f, 50.0f}, "pt axis for feeddown from Xi"};
    ConfigurableAxis axisPtCoarse{"axisPtCoarse", {VARIABLE_WIDTH, 0.0f, 1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 7.0f, 10.0f, 15.0f}, "pt axis for QA"};
    ConfigurableAxis axisLambdaMass{"axisLambdaMass", {450, 1.08f, 1.15f}, ""}; // Default is {200, 1.101f, 1.131f}
    // ConfigurableAxis axisLambdaMassCoarse{"axisLambdaMassCoarse", {200, 1.101f, 1.131f}, ""};
    // Shared axis with the derived consumer, to focus on the peak-vs-sideband trends:
    ConfigurableAxis axisLambdaMassSigExtract{
      "axisLambdaMassSigExtract",
      {VARIABLE_WIDTH,
       // Left sideband (7 bins, 0.004 width)
       1.0800, 1.0840, 1.0880, 1.0920,
       1.0960, 1.1000, 1.1040, 1.1080,
       // Fine peak region (8 bins, 0.0016 width)
       1.1096, 1.1112, 1.1128, 1.1144,
       1.1160, 1.1176, 1.1192, 1.1208,
       // Right sideband (7 bins, 0.004 width)
       1.1248, 1.1288, 1.1328, 1.1368,
       1.1408, 1.1448, 1.1488},
      "Lambda mass in GeV/c"};
    ConfigurableAxis axisPVz{"axisPVz", {100, -20.0f, +20.0f}, "Primary Vertex Z [cm]"};
    ConfigurableAxis axisPVzCoarse{"axisPVzCoarse", {20, -20.0f, +20.0f}, "Primary Vertex Z [cm]"};
    // Centrality/IR/Occupancy:
    ConfigurableAxis axisCentrality{"axisCentrality", {VARIABLE_WIDTH, 0.0f, 5.0f, 10.0f, 20.0f, 30.0f, 40.0f, 50.0f, 60.0f, 70.0f, 80.0f, 90.0f}, "Centrality"};
    ConfigurableAxis axisNch{"axisNch", {500, 0.0f, +5000.0f}, "Number of charged particles"};
    ConfigurableAxis axisIRBinning{"axisIRBinning", {500, 0, 50}, "Binning for the interaction rate (kHz)"};
    ConfigurableAxis axisMultFT0M{"axisMultFT0M", {500, 0.0f, +100000.0f}, "Multiplicity FT0M"};
    ConfigurableAxis axisMultFT0C{"axisMultFT0C", {500, 0.0f, +10000.0f}, "Multiplicity FT0C"};
    ConfigurableAxis axisMultFV0A{"axisMultFV0A", {500, 0.0f, +100000.0f}, "Multiplicity FV0A"};
    ConfigurableAxis axisRawCentrality{"axisRawCentrality", {VARIABLE_WIDTH, 0.000f, 52.320f, 75.400f, 95.719f, 115.364f, 135.211f, 155.791f, 177.504f, 200.686f, 225.641f, 252.645f, 281.906f, 313.850f, 348.302f, 385.732f, 426.307f, 470.146f, 517.555f, 568.899f, 624.177f, 684.021f, 748.734f, 818.078f, 892.577f, 973.087f, 1058.789f, 1150.915f, 1249.319f, 1354.279f, 1465.979f, 1584.790f, 1710.778f, 1844.863f, 1985.746f, 2134.643f, 2291.610f, 2456.943f, 2630.653f, 2813.959f, 3006.631f, 3207.229f, 3417.641f, 3637.318f, 3865.785f, 4104.997f, 4354.938f, 4615.786f, 4885.335f, 5166.555f, 5458.021f, 5762.584f, 6077.881f, 6406.834f, 6746.435f, 7097.958f, 7462.579f, 7839.165f, 8231.629f, 8635.640f, 9052.000f, 9484.268f, 9929.111f, 10389.350f, 10862.059f, 11352.185f, 11856.823f, 12380.371f, 12920.401f, 13476.971f, 14053.087f, 14646.190f, 15258.426f, 15890.617f, 16544.433f, 17218.024f, 17913.465f, 18631.374f, 19374.983f, 20136.700f, 20927.783f, 21746.796f, 22590.880f, 23465.734f, 24372.274f, 25314.351f, 26290.488f, 27300.899f, 28347.512f, 29436.133f, 30567.840f, 31746.818f, 32982.664f, 34276.329f, 35624.859f, 37042.588f, 38546.609f, 40139.742f, 41837.980f, 43679.429f, 45892.130f, 400000.000f}, "raw centrality signal"}; // for QA
    ConfigurableAxis axisOccupancy{"axisOccupancy", {VARIABLE_WIDTH, 0.0f, 250.0f, 500.0f, 750.0f, 1000.0f, 1500.0f, 2000.0f, 3000.0f, 4500.0f, 6000.0f, 8000.0f, 10000.0f, 50000.0f}, "Occupancy"};
    // Topological variable QA axes:
    ConfigurableAxis axisDCAtoPV{"axisDCAtoPV", {30, 0.0f, 2.0f}, "DCA (cm)"};
    ConfigurableAxis axisDCAdau{"axisDCAdau", {20, 0.0f, 1.2f}, "DCA (cm)"};                           // This should follow v0Selections.dcav0dau's default
    ConfigurableAxis axisPointingAngle{"axisPointingAngle", {20, 0.0f, 0.4f}, "pointing angle (rad)"}; // cos(0.4 rad) is ~0.92 for cosPA
    ConfigurableAxis axisV0Radius{"axisV0Radius", {30, 0.0f, 60.0f}, "V0 2D radius (cm)"};
    // PID:
    ConfigurableAxis axisNsigmaTPC{"axisNsigmaTPC", {200, -10.0f, 10.0f}, "N sigma TPC"};
    ConfigurableAxis axisTPCsignal{"axisTPCsignal", {200, 0.0f, 200.0f}, "TPC signal"};
    ConfigurableAxis axisNsigmaTOF{"axisNsigmaTOF", {200, -10.0f, 10.0f}, "N sigma TOF"};
    ConfigurableAxis axisTOFdeltaT{"axisTOFdeltaT", {200, -5000.0f, 5000.0f}, "TOF Delta T (ps)"};
    ConfigurableAxis axisPhi{"axisPhi", {50, 0.0f, constants::math::TwoPI}, "Azimuth angle (rad)"};
    ConfigurableAxis axisPhiMod{"axisPhiMod", {100, 0.0f, constants::math::TwoPI / 18}, "Azimuth angle wrt TPC sector (rad.)"};
    ConfigurableAxis axisEta{"axisEta", {50, -1.0f, 1.0f}, "#eta"};
    ConfigurableAxis axisRapidity{"axisRapidity", {50, -1.0f, 1.0f}, "y"};
    // AP plot axes
    ConfigurableAxis axisAPAlpha{"axisAPAlpha", {220, -1.1f, 1.1f}, "V0 AP alpha"};
    ConfigurableAxis axisAPQt{"axisAPQt", {220, 0.0f, 0.5f}, "V0 AP alpha"};
    // Track quality axes
    ConfigurableAxis axisTPCrows{"axisTPCrows", {160, 0.0f, 160.0f}, "N TPC rows"};
    ConfigurableAxis axisITSclus{"axisITSclus", {7, 0.0f, 7.0f}, "N ITS Clusters"};
    // ConfigurableAxis axisITScluMap{"axisITScluMap", {128, -0.5f, 127.5f}, "ITS Cluster map"};
    // ConfigurableAxis axisDetMap{"axisDetMap", {16, -0.5f, 15.5f}, "Detector use map"};
    // ConfigurableAxis axisITScluMapCoarse{"axisITScluMapCoarse", {16, -3.5f, 12.5f}, "ITS Coarse cluster map"};
    // ConfigurableAxis axisDetMapCoarse{"axisDetMapCoarse", {5, -0.5f, 4.5f}, "Detector Coarse user map"};
    ConfigurableAxis axisITSchi2{"axisITSchi2", {100, 0.0f, 100.0f}, "#chi^{2} per ITS clusters"};
    ConfigurableAxis axisTPCchi2{"axisTPCchi2", {100, 0.0f, 100.0f}, "#chi^{2} per TPC clusters"};
    // ConfigurableAxis axisTPCrowsOverFindable{"axisTPCrowsOverFindable", {120, 0.0f, 1.2f}, "Fraction of TPC crossed rows over findable clusters"};
    // ConfigurableAxis axisTPCfoundOverFindable{"axisTPCfoundOverFindable", {120, 0.0f, 1.2f}, "Fraction of TPC found over findable clusters"};
    // ConfigurableAxis axisTPCsharedClusters{"axisTPCsharedClusters", {101, -0.005f, 1.005f}, "Fraction of TPC shared clusters"};

    // MC coll assoc QA axis
    ConfigurableAxis axisMonteCarloNch{"axisMonteCarloNch", {300, 0.0f, 3000.0f}, "N_{ch} MC"};

    // Jet QA axes:
    ConfigurableAxis axisJetsPerEvent{"axisJetsPerEvent", {20, 0, 20}, "Jets per event"};
    ConfigurableAxis axisJetConstituents{"axisJetConstituents", {200, 0, 200}, "Number of jet constituents"};
    ConfigurableAxis axisLeadingParticlePt{"axisLeadingParticlePt", {200, 0.f, 200.f}, "Leading particle p_{T} [GeV/c]"}; // Simpler version!
    ConfigurableAxis axisJetPt{"axisJetPt", {200, 0.f, 200.f}, "Jet p_{t} (GeV)"};
    ConfigurableAxis axisCosTheta{"axisCosTheta", {50, -1.f, 1.f}, "cos(#Delta #theta_{jet})"};
    ConfigurableAxis axisDeltaPhi{"axisDeltaPhi", {50, -constants::math::PI, constants::math::PI}, "#Delta #phi"};
    ConfigurableAxis axisDeltaEta{"axisDeltaEta", {50, -1.5f, 1.5f}, "#Delta #phi"};                     // Calculated as twice the subtraction "eta_max=0.9 - R_min=0.2", with a margin
    ConfigurableAxis axisDeltaR{"axisDeltaR", {50, 0, 3.5f}, "#Delta R"};                                // From 0 to about the maximum Delta R possible with R = 0.2
    ConfigurableAxis axisEnergy{"axisEnergy", {200, 0.f, 200.f}, "E_{jet} (GeV) (#pi mass hypothesis)"}; // Jet energy is not that well defined here, due to track mass hypothesis being of pions! This is just to include px,py,pz in full!
  } axisConfigurations;

  // Jet selection configuration:
  // (TODO: create a reasonable track selection for full, photon, and Z-tagged jet tracks, including detector angular acceptance parameters for EMCal)
  struct : ConfigurableGroup {
    std::string prefix = "jetConfigurations";                                                        // JSON group name
    Configurable<double> minJetPt{"minJetPt", 20.0f, "Minimum reconstructed pt of the jet (GeV/c)"}; // Something in between pp and PbPb minima. Change for bkgSubtraction true or false!
    Configurable<double> radiusJet{"radiusJet", 0.4f, "Jet resolution parameter (R)"};
    // Notice that the maximum Eta of the jet will then be 0.9 - R to keep the jet contained within the ITS+TPC barrel.

    Configurable<int> jetAlgorithm{"jetAlgorithm", kAntiKt, "jet clustering algorithm. 0 = kT, 1 = C/A, 2 = Anti-kT"};
    Configurable<int> jetRecombScheme{"jetRecombScheme", kEScheme, "Jet recombination scheme: 0: E_scheme, 1: pT-scheme, 2: pt2-scheme, 7: WTA_pt_scheme"};    // See PWGJE/JetFinders/jetFinder.h for more info.
    Configurable<int> bkgSubtraction{"bkgSubtraction", kNoSubtraction, "Jet background subtraction: No subtraction (false), Area (true), Constituent (TODO)"}; // Selection bool for background subtraction strategy
    Configurable<float> ghostedAreaSpecRapidity{"ghostedAreaSpecRapidity", 1.1, "Max ghost particle rapidity for jet area estimates"};                         // At least 1.0 for tracks and jets within the |eta| < 0.9 window of ITS+TPC
                                                                                                                                                               // Using an enum for readability:
    Configurable<int> jetType{"jetType", kChargedJet, "Jet type: 0: Charged Jet, 1: Full Jet, 2: Photon-tagged, 3: Z-tagged"};                                 // TODO: implement full, photon and Z jets
    // (TODO: check the maximum pT of jets used in my analyses! If it is way too hard, it might not be the best jet to use!)

    // (TODO: Check which of these configurables might be useful for the photon-tagged and regular analyses)
    // // Configurables from JE PWG:
    // Configurable<float> jetEWSPtMin{"jetEWSPtMin", 0.0, "minimum event-wise subtracted jet pT"};
    // Configurable<float> jetEWSPtMax{"jetEWSPtMax", 1000.0, "maximum event-wise subtracted jet pT"};
    // Configurable<float> jetGhostArea{"jetGhostArea", 0.005, "jet ghost area"};
    // Configurable<int> ghostRepeat{"ghostRepeat", 0, "set to 0 to gain speed if you dont need area calculation"};
    // Configurable<bool> DoTriggering{"DoTriggering", false, "used for the charged jet trigger to remove the eta constraint on the jet axis"};
    // Configurable<float> jetAreaFractionMin{"jetAreaFractionMin", -99.0, "used to make a cut on the jet areas"};
    // // cluster level configurables
    // Configurable<std::string> clusterDefinitionS{"clusterDefinition", "kV3Default", "cluster definition to be selected, e.g. V3Default"};
    // Configurable<float> clusterEtaMin{"clusterEtaMin", -0.71, "minimum cluster eta"}; // For ECMAL: |eta| < 0.7, phi = 1.40 - 3.26
    // Configurable<float> clusterEtaMax{"clusterEtaMax", 0.71, "maximum cluster eta"};  // For ECMAL: |eta| < 0.7, phi = 1.40 - 3.26
    // Configurable<float> clusterPhiMin{"clusterPhiMin", 1.39, "minimum cluster phi"};
    // Configurable<float> clusterPhiMax{"clusterPhiMax", 3.27, "maximum cluster phi"};
    // Configurable<float> clusterEnergyMin{"clusterEnergyMin", 0.5, "minimum cluster energy in EMCAL (GeV)"};
    // Configurable<float> clusterTimeMin{"clusterTimeMin", -25., "minimum Cluster time (ns)"};
    // Configurable<float> clusterTimeMax{"clusterTimeMax", 25., "maximum Cluster time (ns)"};
    // Configurable<bool> clusterRejectExotics{"clusterRejectExotics", true, "Reject exotic clusters"};
    // Configurable<int> hadronicCorrectionType{"hadronicCorrectionType", 0, "0 = no correction, 1 = CorrectedOneTrack1, 2 = CorrectedOneTrack2, 3 = CorrectedAllTracks1, 4 = CorrectedAllTracks2"};
    // Configurable<bool> doEMCALEventSelection{"doEMCALEventSelection", true, "apply the selection to the event alias_bit for full and neutral jets"};
    // Configurable<bool> doEMCALEventSelectionChargedJets{"doEMCALEventSelectionChargedJets", false, "apply the selection to the event alias_bit for charged jets"};

    Configurable<float> minLeadParticlePt{"minLeadParticlePt", 2.0f, "Minimum Pt for a lead track to be considered a valid proxy for a jet"}; // For OO, about 2 or 3 should be enough (z~0.3 of jet), and for PbPb maybe 8 GeV
  } jetConfigurations;

  // Creating a short map to make sure the proper FastJet enums are used (safeguard against possible updates in FastJet indices):
  fastjet::JetAlgorithm mapFJAlgorithm(int algoIdx)
  {
    switch (algoIdx) {
      case 0:
        return fastjet::kt_algorithm;
      case 1:
        return fastjet::cambridge_algorithm;
      case 2:
        return fastjet::antikt_algorithm;
      default:
        throw std::invalid_argument("Unknown jet algorithm");
    }
  }
  fastjet::RecombinationScheme mapFJRecombScheme(int schemeIdx)
  {
    switch (schemeIdx) {
      case 0:
        return fastjet::E_scheme;
      case 1:
        return fastjet::pt_scheme;
      case 2:
        return fastjet::pt2_scheme;
      case 7:
        return fastjet::WTA_pt_scheme;
      default:
        throw std::invalid_argument("Unknown recombination scheme");
    }
  }

  // Track analysis parameters -- A specific group that is different from the v0Selections. In jet analyses we need to control our PseudoJet candidates!
  // (TODO: include minimal selection criteria for electrons, muons and photons)
  // Notice you do NOT need any PID for the PseudoJet candidates! Only need is to know the 4-momentum appropriately. Thus removed nsigma checks on PID
  struct : ConfigurableGroup {
    std::string prefix = "pseudoJetCandidateTrackSelections"; // JSON group name
    Configurable<int> minNCrossedRowsTPC{"minNCrossedRowsTPC", 70, "Minimum number of TPC crossed rows"};
    Configurable<int> minITSnCls{"minITSnCls", -1, "Minimum number of ITS clusters"};
    Configurable<float> maxChi2TPC{"maxChi2TPC", 5.0f, "Maximum chi2 per cluster TPC"}; // Loose cuts for pseudojet candidate selection
    Configurable<float> maxChi2ITS{"maxChi2ITS", 40.0f, "Maximum chi2 per cluster ITS"};
    Configurable<float> etaCut{"etaCut", 0.9f, "Maximum eta absolute value"}; // (TODO: same test as the previous 0.8 eta cut)

    Configurable<float> minCandidatePt{"minCandidatePt", 0.15f, "Minimum track pt for pseudojet candidate (GeV/c)"}; // Reduces number of pseudojet candidates from IR radiation
    // (TODO: test these minimal ratios to suppress split tracks in high occupancy PbPb or OO)
    // Configurable<float> minTPCrowsOverFindableClusters{"minTPCrowsOverFindableClusters", -1, "minimum nbr of TPC crossed rows over findable clusters"};
    // Configurable<float> minTPCfoundOverFindableClusters{"minTPCfoundOverFindableClusters", 0.8f, "minimum nbr of found over findable TPC clusters"};

    // QA checks for detector asymmetry:
    Configurable<bool> forceNoITS{"forceNoITS", false, "Use onlt TPC-onwards tracks as pseudoJet candidates to QA asymmetries/pile-up in detector"};

    // Jets typical cuts (suppress non-primary candidates):
    Configurable<bool> doDCAcuts{"doDCAcuts", false, "Apply DCA cuts to jet candidates (biases towards primary-vertex/prompt hadron jets)"};
    Configurable<float> maxDCAz{"maxDCAz", 3.2f, "Max DCAz to primary vertex [cm] (remove pileup influence)"};

    // Configurable<float> maxDCAxy{"maxDCAxy", 2.4f,"Max DCAxy to primary vertex [cm]"};
    // Using same cuts as the StrangenessInJets analysis, with a pt dependence (which may bias high pt, so use with care):
    Configurable<float> dcaxyMaxTrackPar0{"dcaxyMaxTrackPar0", 0.0105f, "Asymptotic DCA resolution at high pt [cm]"};
    Configurable<float> dcaxyMaxTrackPar1{"dcaxyMaxTrackPar1", 0.035f, "Low pt multiple-scattering term for DCA resolution [cm*(GeV/c)^Par2]"};
    Configurable<float> dcaxyMaxTrackPar2{"dcaxyMaxTrackPar2", 1.1f, "Exponent of pt dependence of DCA resolution"};
  } pseudoJetCandidateTrackSelections;

  JetBkgSubUtils backgroundSub;

  /// \brief Books every histogram used by the producer and sets up the CCDB/RCT services.
  void init(InitContext const&)
  {
    // Setting CCDB service
    ccdb->setURL(ccdbConfigurations.ccdbUrl);
    ccdb->setCaching(true);
    ccdb->setFatalWhenNull(false);

    // Initialise the RCTFlagsChecker
    rctFlagsChecker.init(rctConfigurations.cfgRCTLabel.value, rctConfigurations.cfgCheckZDC, rctConfigurations.cfgTreatLimitedAcceptanceAsBad);

    // Event Counters
    histos.add("hEventSelection", "hEventSelection;;Counts", kTH1D, {{24, -0.5f, +23.5f}});
    histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(1, "All collisions");
    histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(2, "sel8 cut");
    histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(3, "kIsTriggerTVX");
    histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(4, "kNoITSROFrameBorder");
    histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(5, "kNoTimeFrameBorder");
    histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(6, "kIsGoodITSLayersAll");
    histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(7, "posZ cut");
    histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(8, "kIsVertexITSTPC");
    histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(9, "kIsGoodZvtxFT0vsPV");
    histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(10, "kIsVertexTOFmatched");
    histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(11, "kIsVertexTRDmatched");
    histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(12, "kNoSameBunchPileup");
    histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(13, "kNoCollInTimeRangeStd");
    histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(14, "kNoCollInTimeRangeStrict");
    histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(15, "kNoCollInTimeRangeNarrow");
    histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(16, "kNoCollInRofStd");
    histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(17, "kNoCollInRofStrict");
    if (doPPAnalysis) {
      histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(18, "INEL>0");
      histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(19, "INEL>1");
    } else {
      histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(18, "Below min occup.");
      histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(19, "Above max occup.");
    }
    histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(20, "Below min IR");
    histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(21, "Above max IR");
    histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(22, "RCT flags");
    histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(23, "hasRingJet");
    histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->SetBinLabel(24, "hasRingV0");
    // (notice we lack a hasRingJet AND hasRingV0 bin because the tasks run separately on all events!)
    // (this QA number can be obtained at derived data level with ease)
    // Cache the x-values of the last two stages for convenience:
    const int nEvSelBins = histos.get<TH1>(HIST("hEventSelection"))->GetXaxis()->GetNbins();
    mBinHasRingJet = nEvSelBins - 2;
    mBinHasRingV0 = nEvSelBins - 1;

    histos.add("Centrality/hEventCentrality", "hEventCentrality;Centrality (%);Counts", kTH1D, {{101, 0.0f, 101.0f}});
    histos.add("Centrality/hCentralityVsNch", "hCentralityVsNch;Centrality (%);N_{ch}", kTH2D, {{101, 0.0f, 101.0f}, axisConfigurations.axisNch});
    if (doEventQA) {
      histos.add("hEventSelectionVsCentrality", "hEventSelectionVsCentrality;;Centrality (%)", kTH2D, {{24, -0.5f, +23.5f}, {101, 0.0f, 101.0f}});
      histos.get<TH2>(HIST("hEventSelectionVsCentrality"))->GetXaxis()->SetBinLabel(1, "All collisions");
      histos.get<TH2>(HIST("hEventSelectionVsCentrality"))->GetXaxis()->SetBinLabel(2, "sel8 cut");
      histos.get<TH2>(HIST("hEventSelectionVsCentrality"))->GetXaxis()->SetBinLabel(3, "kIsTriggerTVX");
      histos.get<TH2>(HIST("hEventSelectionVsCentrality"))->GetXaxis()->SetBinLabel(4, "kNoITSROFrameBorder");
      histos.get<TH2>(HIST("hEventSelectionVsCentrality"))->GetXaxis()->SetBinLabel(5, "kNoTimeFrameBorder");
      histos.get<TH2>(HIST("hEventSelectionVsCentrality"))->GetXaxis()->SetBinLabel(6, "kIsGoodITSLayersAll");
      histos.get<TH2>(HIST("hEventSelectionVsCentrality"))->GetXaxis()->SetBinLabel(7, "posZ cut");
      histos.get<TH2>(HIST("hEventSelectionVsCentrality"))->GetXaxis()->SetBinLabel(8, "kIsVertexITSTPC");
      histos.get<TH2>(HIST("hEventSelectionVsCentrality"))->GetXaxis()->SetBinLabel(9, "kIsGoodZvtxFT0vsPV");
      histos.get<TH2>(HIST("hEventSelectionVsCentrality"))->GetXaxis()->SetBinLabel(10, "kIsVertexTOFmatched");
      histos.get<TH2>(HIST("hEventSelectionVsCentrality"))->GetXaxis()->SetBinLabel(11, "kIsVertexTRDmatched");
      histos.get<TH2>(HIST("hEventSelectionVsCentrality"))->GetXaxis()->SetBinLabel(12, "kNoSameBunchPileup");
      histos.get<TH2>(HIST("hEventSelectionVsCentrality"))->GetXaxis()->SetBinLabel(13, "kNoCollInTimeRangeStd");
      histos.get<TH2>(HIST("hEventSelectionVsCentrality"))->GetXaxis()->SetBinLabel(14, "kNoCollInTimeRangeStrict");
      histos.get<TH2>(HIST("hEventSelectionVsCentrality"))->GetXaxis()->SetBinLabel(15, "kNoCollInTimeRangeNarrow");
      histos.get<TH2>(HIST("hEventSelectionVsCentrality"))->GetXaxis()->SetBinLabel(16, "kNoCollInRofStd");
      histos.get<TH2>(HIST("hEventSelectionVsCentrality"))->GetXaxis()->SetBinLabel(17, "kNoCollInRofStrict");
      if (doPPAnalysis) {
        histos.get<TH2>(HIST("hEventSelectionVsCentrality"))->GetXaxis()->SetBinLabel(18, "INEL>0");
        histos.get<TH2>(HIST("hEventSelectionVsCentrality"))->GetXaxis()->SetBinLabel(19, "INEL>1");
      } else {
        histos.get<TH2>(HIST("hEventSelectionVsCentrality"))->GetXaxis()->SetBinLabel(18, "Below min occup.");
        histos.get<TH2>(HIST("hEventSelectionVsCentrality"))->GetXaxis()->SetBinLabel(19, "Above max occup.");
      }
      histos.get<TH2>(HIST("hEventSelectionVsCentrality"))->GetXaxis()->SetBinLabel(20, "Below min IR");
      histos.get<TH2>(HIST("hEventSelectionVsCentrality"))->GetXaxis()->SetBinLabel(21, "Above max IR");
      histos.get<TH2>(HIST("hEventSelectionVsCentrality"))->GetXaxis()->SetBinLabel(22, "RCT flags");
      histos.get<TH2>(HIST("hEventSelectionVsCentrality"))->GetXaxis()->SetBinLabel(23, "hasRingJet");
      histos.get<TH2>(HIST("hEventSelectionVsCentrality"))->GetXaxis()->SetBinLabel(24, "hasRingV0");

      // Centrality:
      histos.add("Centrality/hEventCentVsMultFT0M", "hEventCentVsMultFT0M;Centrality (%);Mult. FT0M", kTH2D, {{101, 0.0f, 101.0f}, axisConfigurations.axisMultFT0M});
      histos.add("Centrality/hEventCentVsMultFT0C", "hEventCentVsMultFT0C;Centrality (%);Mult. FT0C", kTH2D, {{101, 0.0f, 101.0f}, axisConfigurations.axisMultFT0C});
      histos.add("Centrality/hEventCentVsMultFV0A", "hEventCentVsMultFV0A;Centrality (%);Mult. FV0A", kTH2D, {{101, 0.0f, 101.0f}, axisConfigurations.axisMultFV0A});
      histos.add("Centrality/hEventMultFT0CvsMultFV0A", "hEventMultFT0CvsMultFV0A;Mult. FT0C;Mult. FV0A", kTH2D, {axisConfigurations.axisMultFT0C, axisConfigurations.axisMultFV0A});
    }

    histos.add("hEventPVz", "hEventPVz;PV_{z} [cm];Counts", kTH1D, {axisConfigurations.axisPVz});
    histos.add("hCentralityVsPVz", "hCentralityVsPVz;Centrality (%);PV_{z} [cm]", kTH2D, {{101, 0.0f, 101.0f}, axisConfigurations.axisPVz});

    // (TODO: add MC centrality vs PVz histos)

    histos.add("hEventOccupancy", "hEventOccupancy;Occupancy;Counts", kTH1D, {axisConfigurations.axisOccupancy});
    histos.add("hCentralityVsOccupancy", "hCentralityVsOccupancy;Centrality (%);Occupancy", kTH2D, {{101, 0.0f, 101.0f}, axisConfigurations.axisOccupancy});
    histos.add("hInteractionRate", "hInteractionRate;Interaction Rate;Counts", kTH1D, {axisConfigurations.axisIRBinning});
    histos.add("hCentralityVsInteractionRate", "hCentralityVsInteractionRate;Centrality (%);Interaction Rate", kTH2D, {{101, 0.0f, 101.0f}, axisConfigurations.axisIRBinning});
    histos.add("hInteractionRateVsOccupancy", "hInteractionRateVsOccupancy;Interaction Rate;Occupancy", kTH2D, {axisConfigurations.axisIRBinning, axisConfigurations.axisOccupancy});

    // for QA and test purposes
    // auto hRawCentrality = histos.add<TH1>("Centrality/hRawCentrality", "hRawCentrality", kTH1D, {axisConfigurations.axisRawCentrality});

    // for (int ii = 1; ii < 101; ii++) {
    //     float value = 100.5f - static_cast<float>(ii);
    //     hRawCentrality->SetBinContent(ii, value);
    // }

    //////////////////////////////////////////////////////////////
    /// Lambda / AntiLambda V0 selection QA
    //////////////////////////////////////////////////////////////
    struct CutLabel {
      std::string label;
      bool enabled;
    }; // A method of hiding labels of selections which were not used!
    std::vector<CutLabel> v0LambdaSelectionLabels = {
      {.label = "All V0 candidates", .enabled = true},
      {.label = "V0 radius (min)", .enabled = true},
      {.label = "V0 radius (max)", .enabled = true},
      {.label = "V0 cosPA", .enabled = true},
      {.label = "DCA_{V0 daughters}", .enabled = true},
      {.label = "|y_{#Lambda}|", .enabled = v0Selections.rapidityCut > 0.f},
      {.label = "|#eta_{Dau}| (pos)", .enabled = v0Selections.daughterEtaCut < 999.f},
      {.label = "|#eta_{Dau}| (neg)", .enabled = v0Selections.daughterEtaCut < 999.f},
      {.label = "K^{0}_{S} mass rejection", .enabled = v0Selections.compMassRejection >= 0.f},
      {.label = "ITS clusters (pos)", .enabled = v0Selections.minITSclusters > 0},
      {.label = "ITS #chi^{2}/N_{cls} (pos)", .enabled = v0Selections.maxITSchi2PerNcls < 1e8},
      {.label = "Reject ITS afterburner (pos)", .enabled = v0Selections.rejectPosITSafterburner},
      {.label = "Require ITS afterburner (pos)", .enabled = v0Selections.requirePosITSafterburnerOnly},
      {.label = "ITS clusters (neg)", .enabled = v0Selections.minITSclusters > 0},
      {.label = "ITS #chi^{2}/N_{cls} (neg)", .enabled = v0Selections.maxITSchi2PerNcls < 1e8},
      {.label = "Reject ITS afterburner (neg)", .enabled = v0Selections.rejectNegITSafterburner},
      {.label = "Require ITS afterburner (neg)", .enabled = v0Selections.requireNegITSafterburnerOnly},
      {.label = "TPC crossed rows (pos)", .enabled = v0Selections.minTPCrows > 0},
      {.label = "TPC #chi^{2}/N_{cls} (pos)", .enabled = v0Selections.maxTPCchi2PerNcls < 1e8},
      {.label = "TPC rows / findable (pos)", .enabled = v0Selections.minTPCrowsOverFindableClusters >= 0},
      {.label = "TPC found / findable (pos)", .enabled = v0Selections.minTPCfoundOverFindableClusters >= 0},
      {.label = "TPC shared clusters (pos)", .enabled = v0Selections.maxFractionTPCSharedClusters < 1e8},
      {.label = "TPC sector boundary (pos)", .enabled = v0Selections.rejectTPCsectorBoundary},
      {.label = "TPC crossed rows (neg)", .enabled = v0Selections.minTPCrows > 0},
      {.label = "TPC #chi^{2}/N_{cls} (neg)", .enabled = v0Selections.maxTPCchi2PerNcls < 1e8},
      {.label = "TPC rows / findable (neg)", .enabled = v0Selections.minTPCrowsOverFindableClusters >= 0},
      {.label = "TPC found / findable (neg)", .enabled = v0Selections.minTPCfoundOverFindableClusters >= 0},
      {.label = "TPC shared clusters (neg)", .enabled = v0Selections.maxFractionTPCSharedClusters < 1e8},
      {.label = "TPC sector boundary (neg)", .enabled = v0Selections.rejectTPCsectorBoundary},
      {.label = "Require ITS-only (pos)", .enabled = v0Selections.requirePosITSonly},
      {.label = "Require ITS-only (neg)", .enabled = v0Selections.requireNegITSonly},
      {.label = "Reject TPC-only (pos)", .enabled = v0Selections.skipTPConly},
      {.label = "Reject TPC-only (neg)", .enabled = v0Selections.skipTPConly},
    }; // First, the labels that are hypothesis-agnostic
    // Adding the Lambda or AntiLambda hypothesis labels as needed:
    auto addHypothesis = [&](bool isLambda, bool analysisEnabled) {
      if (!analysisEnabled)
        return; // i.e., don't add these labels if not analyzing said particle type
      std::string p = isLambda ? "#Lambda: " : "#bar{#Lambda}: ";
      v0LambdaSelectionLabels.insert(v0LambdaSelectionLabels.end(), {{.label = p + "DCA_{p} to PV", .enabled = true},
                                                                     {.label = p + "DCA_{#pi} to PV", .enabled = true},
                                                                     {.label = p + "TPC PID p", .enabled = v0Selections.tpcPidNsigmaCut > 0},
                                                                     {.label = p + "TPC PID #pi", .enabled = v0Selections.tpcPidNsigmaCut > 0},
                                                                     {.label = p + "TOF #Delta t p", .enabled = v0Selections.maxDeltaTimeProton < 1e+9},
                                                                     {.label = p + "TOF #Delta t #pi", .enabled = v0Selections.maxDeltaTimePion < 1e+9},
                                                                     {.label = p + "TOF PID p", .enabled = v0Selections.tofPidNsigmaCutLaPr < 1e+6},
                                                                     {.label = p + "TOF PID #pi", .enabled = v0Selections.tofPidNsigmaCutLaPi < 1e+6},
                                                                     {.label = p + "c#tau", .enabled = v0Selections.lambdaLifetimeCut > 0},
                                                                     {.label = p + "Ambiguous rejection", .enabled = true},
                                                                     {.label = p + "Final accepted", .enabled = true}});
    };
    constexpr bool Lambda = true;      // Some constexpr to make it more readable (works at compile level)
    constexpr bool AntiLambda = false; // "false" is just a flag for this addHypothesis function! It just means fill "AntiLambda" labels
    addHypothesis(Lambda, analyseLambda);
    addHypothesis(AntiLambda, analyseAntiLambda);

    auto hSelectionV0s = histos.add<TH1>("GeneralQA/hSelectionV0s", "V0 #rightarrow #Lambda / #bar{#Lambda} selection flow", kTH1D,
                                         {{static_cast<int>(v0LambdaSelectionLabels.size()), -0.5, static_cast<double>(v0LambdaSelectionLabels.size()) - 0.5}});
    for (size_t i = 0; i < v0LambdaSelectionLabels.size(); ++i) {
      auto lbl = v0LambdaSelectionLabels[i].label;
      if (!v0LambdaSelectionLabels[i].enabled)
        lbl.insert(0, "#color[16]{(off) ").append("}");           // String built in place to avoid temporary strings
      hSelectionV0s->GetXaxis()->SetBinLabel(i + 1, lbl.c_str()); // First non-underflow bin is bin 1
    }

    // TH2D: "selection flow" vs "Lambda invariant mass" (to investigate whether we are removing background or just signal)
    auto h2dSelectionLambdaMass = histos.add<TH2>("GeneralQA/h2dSelectionLambdaMass", "V0 selection flow vs M_{#Lambda}; ; M_{#Lambda} (GeV/#it{c}^{2})", kTH2D,
                                                  {{static_cast<int>(v0LambdaSelectionLabels.size()), -0.5, static_cast<double>(v0LambdaSelectionLabels.size()) - 0.5},
                                                   axisConfigurations.axisLambdaMassSigExtract});
    for (size_t i = 0; i < v0LambdaSelectionLabels.size(); ++i) {
      auto lbl = v0LambdaSelectionLabels[i].label;
      if (!v0LambdaSelectionLabels[i].enabled)
        lbl.insert(0, "#color[16]{(off) ").append("}");
      h2dSelectionLambdaMass->GetXaxis()->SetBinLabel(i + 1, lbl.c_str());
    }

    // Same for AntiLambda mass hypothesis:
    auto h2dSelectionAntiLambdaMass = histos.add<TH2>("GeneralQA/h2dSelectionAntiLambdaMass", "V0 selection flow vs M_{#bar{#Lambda}}; ; M_{#bar{#Lambda}} (GeV/#it{c}^{2})", kTH2D,
                                                      {{static_cast<int>(v0LambdaSelectionLabels.size()), -0.5, static_cast<double>(v0LambdaSelectionLabels.size()) - 0.5},
                                                       axisConfigurations.axisLambdaMassSigExtract});
    for (size_t i = 0; i < v0LambdaSelectionLabels.size(); ++i) {
      auto lbl = v0LambdaSelectionLabels[i].label;
      if (!v0LambdaSelectionLabels[i].enabled)
        lbl.insert(0, "#color[16]{(off) ").append("}");
      h2dSelectionAntiLambdaMass->GetXaxis()->SetBinLabel(i + 1, lbl.c_str());
    }
    ////////////////////////////////////////////////
    // Jet track candidate selection flow (analogous to hSelectionV0s):
    // Each label's "enabled" flag reflects whether the corresponding configurable
    // makes that cut active, so disabled stages are shown in grey in the output.
    std::vector<CutLabel> jetTrackSelectionLabels = {
      {.label = "All track candidates", .enabled = true},
      {.label = "forceNoITS", .enabled = pseudoJetCandidateTrackSelections.forceNoITS},
      {.label = "ITS clusters (min)", .enabled = pseudoJetCandidateTrackSelections.minITSnCls >= 0},
      {.label = "TPC crossed rows (min)", .enabled = pseudoJetCandidateTrackSelections.minNCrossedRowsTPC > 0},
      {.label = "TPC #chi^{2}/N_{cls} (max)", .enabled = pseudoJetCandidateTrackSelections.maxChi2TPC < 1.e8f},
      {.label = "ITS #chi^{2}/N_{cls} (max)", .enabled = pseudoJetCandidateTrackSelections.maxChi2ITS < 1.e8f},
      {.label = "p_{T} min", .enabled = pseudoJetCandidateTrackSelections.minCandidatePt > 0.f},
      {.label = "|#eta| cut", .enabled = pseudoJetCandidateTrackSelections.etaCut < 1.5f},
      {.label = "DCA_{z} to PV", .enabled = pseudoJetCandidateTrackSelections.doDCAcuts.value},
      {.label = "DCA_{xy} to PV (parametric)", .enabled = pseudoJetCandidateTrackSelections.doDCAcuts.value},
    };
    auto hSelectionJetTracks = histos.add<TH1>("GeneralQA/hSelectionJetTracks", "Charged pseudojet candidate selection flow", kTH1D,
                                               {{static_cast<int>(jetTrackSelectionLabels.size()), -0.5, static_cast<double>(jetTrackSelectionLabels.size()) - 0.5}});
    for (size_t i = 0; i < jetTrackSelectionLabels.size(); ++i) {
      auto lbl = jetTrackSelectionLabels[i].label;
      if (!jetTrackSelectionLabels[i].enabled)
        lbl.insert(0, "#color[16]{(off) ").append("}");
      hSelectionJetTracks->GetXaxis()->SetBinLabel(i + 1, lbl.c_str());
    }
    ////////////////////////////////////////////////

    // Histograms versus mass:
    if (analyseLambda) {
      histos.add("Lambda/h2dNbrOfLambdaVsCentrality", "h2dNbrOfLambdaVsCentrality;Centrality (%);N_{#Lambda} per event", kTH2D, {axisConfigurations.axisCentrality, {10, -0.5f, 9.5f}});
      histos.add("Lambda/h3dMassLambda", "h3dMassLambda;Centrality (%);p_{T} [GeV/c];M(p#pi) [GeV/c]", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPt, axisConfigurations.axisLambdaMass});
      // // Non-UPC info
      // histos.add("Lambda/h3dMassLambdaHadronic", "h3dMassLambdaHadronic;Centrality (%);p_{T} [GeV/c];M(p#pi) [GeV/c]", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPt, axisConfigurations.axisLambdaMass});
      if (doTPCQA) {
        histos.add("Lambda/h3dPosNsigmaTPC", "h3dPosNsigmaTPC;Centrality (%);p_{T} [GeV/c];N#sigma_{TPC}", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisNsigmaTPC});
        histos.add("Lambda/h3dNegNsigmaTPC", "h3dNegNsigmaTPC;Centrality (%);p_{T} [GeV/c];N#sigma_{TPC}", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisNsigmaTPC});
        histos.add("Lambda/h3dPosTPCsignal", "h3dPosTPCsignal;Centrality (%);p_{T} [GeV/c];TPC signal", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisTPCsignal});
        histos.add("Lambda/h3dNegTPCsignal", "h3dNegTPCsignal;Centrality (%);p_{T} [GeV/c];TPC signal", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisTPCsignal});
        histos.add("Lambda/h3dPosNsigmaTPCvsTrackPtot", "h3dPosNsigmaTPCvsTrackPtot;Centrality (%);p_{T} [GeV/c];N#sigma_{TPC}", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisNsigmaTPC});
        histos.add("Lambda/h3dNegNsigmaTPCvsTrackPtot", "h3dNegNsigmaTPCvsTrackPtot;Centrality (%);p_{T} [GeV/c];N#sigma_{TPC}", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisNsigmaTPC});
        histos.add("Lambda/h3dPosTPCsignalVsTrackPtot", "h3dPosTPCsignalVsTrackPtot;Centrality (%);p_{T} [GeV/c];TPC signal", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisTPCsignal});
        histos.add("Lambda/h3dNegTPCsignalVsTrackPtot", "h3dNegTPCsignalVsTrackPtot;Centrality (%);p_{T} [GeV/c];TPC signal", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisTPCsignal});
        histos.add("Lambda/h3dPosNsigmaTPCvsTrackPt", "h3dPosNsigmaTPCvsTrackPt;Centrality (%);p_{T} [GeV/c];N#sigma_{TPC}", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisNsigmaTPC});
        histos.add("Lambda/h3dNegNsigmaTPCvsTrackPt", "h3dNegNsigmaTPCvsTrackPt;Centrality (%);p_{T} [GeV/c];N#sigma_{TPC}", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisNsigmaTPC});
        histos.add("Lambda/h3dPosTPCsignalVsTrackPt", "h3dPosTPCsignalVsTrackPt;Centrality (%);p_{T} [GeV/c];TPC signal", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisTPCsignal});
        histos.add("Lambda/h3dNegTPCsignalVsTrackPt", "h3dNegTPCsignalVsTrackPt;Centrality (%);p_{T} [GeV/c];TPC signal", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisTPCsignal});
      }
      if (doTOFQA) {
        histos.add("Lambda/h3dPosNsigmaTOF", "h3dPosNsigmaTOF;Centrality (%);p_{T} [GeV/c];N#sigma_{TOF}", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisNsigmaTOF});
        histos.add("Lambda/h3dNegNsigmaTOF", "h3dNegNsigmaTOF;Centrality (%);p_{T} [GeV/c];N#sigma_{TOF}", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisNsigmaTOF});
        histos.add("Lambda/h3dPosTOFdeltaT", "h3dPosTOFdeltaT;Centrality (%);p_{T} [GeV/c];TOF #Delta t [ps]", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisTOFdeltaT});
        histos.add("Lambda/h3dNegTOFdeltaT", "h3dNegTOFdeltaT;Centrality (%);p_{T} [GeV/c];TOF #Delta t [ps]", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisTOFdeltaT});
        histos.add("Lambda/h3dPosNsigmaTOFvsTrackPtot", "h3dPosNsigmaTOFvsTrackPtot;Centrality (%);p_{T} [GeV/c];N#sigma_{TOF}", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisNsigmaTOF});
        histos.add("Lambda/h3dNegNsigmaTOFvsTrackPtot", "h3dNegNsigmaTOFvsTrackPtot;Centrality (%);p_{T} [GeV/c];N#sigma_{TOF}", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisNsigmaTOF});
        histos.add("Lambda/h3dPosTOFdeltaTvsTrackPtot", "h3dPosTOFdeltaTvsTrackPtot;Centrality (%);p_{T} [GeV/c];TOF #Delta t [ps]", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisTOFdeltaT});
        histos.add("Lambda/h3dNegTOFdeltaTvsTrackPtot", "h3dNegTOFdeltaTvsTrackPtot;Centrality (%);p_{T} [GeV/c];TOF #Delta t [ps]", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisTOFdeltaT});
        histos.add("Lambda/h3dPosNsigmaTOFvsTrackPt", "h3dPosNsigmaTOFvsTrackPt;Centrality (%);p_{T} [GeV/c];N#sigma_{TOF}", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisNsigmaTOF});
        histos.add("Lambda/h3dNegNsigmaTOFvsTrackPt", "h3dNegNsigmaTOFvsTrackPt;Centrality (%);p_{T} [GeV/c];N#sigma_{TOF}", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisNsigmaTOF});
        histos.add("Lambda/h3dPosTOFdeltaTvsTrackPt", "h3dPosTOFdeltaTvsTrackPt;Centrality (%);p_{T} [GeV/c];TOF #Delta t [ps]", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisTOFdeltaT});
        histos.add("Lambda/h3dNegTOFdeltaTvsTrackPt", "h3dNegTOFdeltaTvsTrackPt;Centrality (%);p_{T} [GeV/c];TOF #Delta t [ps]", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisTOFdeltaT});
      }
      // (TODO: add collision association capabilities in MC)
    }
    if (analyseAntiLambda) {
      histos.add("AntiLambda/h2dNbrOfAntiLambdaVsCentrality", "h2dNbrOfAntiLambdaVsCentrality;Centrality (%);N_{#bar{#Lambda}} per event", kTH2D, {axisConfigurations.axisCentrality, {10, -0.5f, 9.5f}});
      histos.add("AntiLambda/h3dMassAntiLambda", "h3dMassAntiLambda;Centrality (%);p_{T} [GeV/c];M(p#pi) [GeV/c]", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPt, axisConfigurations.axisLambdaMass});
      // // Non-UPC info
      // histos.add("AntiLambda/h3dMassAntiLambdaHadronic", "h3dMassAntiLambdaHadronic;Centrality (%);p_{T} [GeV/c];M(p#pi) [GeV/c]", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPt, axisConfigurations.axisLambdaMass});
      if (doTPCQA) {
        histos.add("AntiLambda/h3dPosNsigmaTPC", "h3dPosNsigmaTPC;Centrality (%);p_{T} [GeV/c];N#sigma_{TPC}", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisNsigmaTPC});
        histos.add("AntiLambda/h3dNegNsigmaTPC", "h3dNegNsigmaTPC;Centrality (%);p_{T} [GeV/c];N#sigma_{TPC}", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisNsigmaTPC});
        histos.add("AntiLambda/h3dPosTPCsignal", "h3dPosTPCsignal;Centrality (%);p_{T} [GeV/c];TPC signal", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisTPCsignal});
        histos.add("AntiLambda/h3dNegTPCsignal", "h3dNegTPCsignal;Centrality (%);p_{T} [GeV/c];TPC signal", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisTPCsignal});
        histos.add("AntiLambda/h3dPosNsigmaTPCvsTrackPtot", "h3dPosNsigmaTPCvsTrackPtot;Centrality (%);p_{T} [GeV/c];N#sigma_{TPC}", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisNsigmaTPC});
        histos.add("AntiLambda/h3dNegNsigmaTPCvsTrackPtot", "h3dNegNsigmaTPCvsTrackPtot;Centrality (%);p_{T} [GeV/c];N#sigma_{TPC}", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisNsigmaTPC});
        histos.add("AntiLambda/h3dPosTPCsignalVsTrackPtot", "h3dPosTPCsignalVsTrackPtot;Centrality (%);p_{T} [GeV/c];TPC signal", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisTPCsignal});
        histos.add("AntiLambda/h3dNegTPCsignalVsTrackPtot", "h3dNegTPCsignalVsTrackPtot;Centrality (%);p_{T} [GeV/c];TPC signal", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisTPCsignal});
        histos.add("AntiLambda/h3dPosNsigmaTPCvsTrackPt", "h3dPosNsigmaTPCvsTrackPt;Centrality (%);p_{T} [GeV/c];N#sigma_{TPC}", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisNsigmaTPC});
        histos.add("AntiLambda/h3dNegNsigmaTPCvsTrackPt", "h3dNegNsigmaTPCvsTrackPt;Centrality (%);p_{T} [GeV/c];N#sigma_{TPC}", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisNsigmaTPC});
        histos.add("AntiLambda/h3dPosTPCsignalVsTrackPt", "h3dPosTPCsignalVsTrackPt;Centrality (%);p_{T} [GeV/c];TPC signal", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisTPCsignal});
        histos.add("AntiLambda/h3dNegTPCsignalVsTrackPt", "h3dNegTPCsignalVsTrackPt;Centrality (%);p_{T} [GeV/c];TPC signal", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisTPCsignal});
      }
      if (doTOFQA) {
        histos.add("AntiLambda/h3dPosNsigmaTOF", "h3dPosNsigmaTOF;Centrality (%);p_{T} [GeV/c];N#sigma_{TOF}", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisNsigmaTOF});
        histos.add("AntiLambda/h3dNegNsigmaTOF", "h3dNegNsigmaTOF;Centrality (%);p_{T} [GeV/c];N#sigma_{TOF}", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisNsigmaTOF});
        histos.add("AntiLambda/h3dPosTOFdeltaT", "h3dPosTOFdeltaT;Centrality (%);p_{T} [GeV/c];TOF #Delta t [ps]", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisTOFdeltaT});
        histos.add("AntiLambda/h3dNegTOFdeltaT", "h3dNegTOFdeltaT;Centrality (%);p_{T} [GeV/c];TOF #Delta t [ps]", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisTOFdeltaT});
        histos.add("AntiLambda/h3dPosNsigmaTOFvsTrackPtot", "h3dPosNsigmaTOFvsTrackPtot;Centrality (%);p_{T} [GeV/c];N#sigma_{TOF}", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisNsigmaTOF});
        histos.add("AntiLambda/h3dNegNsigmaTOFvsTrackPtot", "h3dNegNsigmaTOFvsTrackPtot;Centrality (%);p_{T} [GeV/c];N#sigma_{TOF}", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisNsigmaTOF});
        histos.add("AntiLambda/h3dPosTOFdeltaTvsTrackPtot", "h3dPosTOFdeltaTvsTrackPtot;Centrality (%);p_{T} [GeV/c];TOF #Delta t [ps]", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisTOFdeltaT});
        histos.add("AntiLambda/h3dNegTOFdeltaTvsTrackPtot", "h3dNegTOFdeltaTvsTrackPtot;Centrality (%);p_{T} [GeV/c];TOF #Delta t [ps]", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisTOFdeltaT});
        histos.add("AntiLambda/h3dPosNsigmaTOFvsTrackPt", "h3dPosNsigmaTOFvsTrackPt;Centrality (%);p_{T} [GeV/c];N#sigma_{TOF}", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisNsigmaTOF});
        histos.add("AntiLambda/h3dNegNsigmaTOFvsTrackPt", "h3dNegNsigmaTOFvsTrackPt;Centrality (%);p_{T} [GeV/c];N#sigma_{TOF}", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisNsigmaTOF});
        histos.add("AntiLambda/h3dPosTOFdeltaTvsTrackPt", "h3dPosTOFdeltaTvsTrackPt;Centrality (%);p_{T} [GeV/c];TOF #Delta t [ps]", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisTOFdeltaT});
        histos.add("AntiLambda/h3dNegTOFdeltaTvsTrackPt", "h3dNegTOFdeltaTvsTrackPt;Centrality (%);p_{T} [GeV/c];TOF #Delta t [ps]", kTH3D, {axisConfigurations.axisCentrality, axisConfigurations.axisPtCoarse, axisConfigurations.axisTOFdeltaT});
      }
    }

    if (analyseLambda) {
      histos.add("hMassLambda", "hMassLambda;M(p#pi) [GeV/c];Counts", kTH1D, {axisConfigurations.axisLambdaMass});
      histos.add("Lambda/hLambdasPerEvent", "hLambdasPerEvent;N_{#Lambda} per event;Counts", kTH1D, {{15, 0, 15}});
    }
    if (analyseAntiLambda) {
      histos.add("hMassAntiLambda", "hMassAntiLambda;M(p#pi) [GeV/c];Counts", kTH1D, {axisConfigurations.axisLambdaMass});
      histos.add("AntiLambda/hAntiLambdasPerEvent", "hAntiLambdasPerEvent;N_{#bar{#Lambda}} per event;Counts", kTH1D, {{15, 0, 15}});
    }
    if (analyseLambda && analyseAntiLambda) {
      // histos.add("hAmbiguousLambdaCandidates", "hAmbiguousLambdaCandidates;Integrated counts;Counts", kTH1D, {{1, 0, 1}}); // No longer required: v0 selection flow already considers this
      histos.add("hAmbiguousPerEvent", "hAmbiguousPerEvent;N_{ambiguous} per event;Counts", kTH1D, {{15, 0, 15}});
      histos.add("hNonAmbiguousPerEvent", "hNonAmbiguousPerEvent;N_{non-ambiguous} per event;Counts", kTH1D, {{25, 0, 25}});                               // To understand the population of correlated Lambda-likes per event
      histos.add("hLambdasAndAntiLambdasPerEvent", "hLambdasAndAntiLambdasPerEvent;N_{#Lambda}+N_{#bar{#Lambda}} per event;Counts", kTH1D, {{25, 0, 25}}); // Alternative check that shows how bad is the possibly correlated full population (Ambig+NonAmbig)
    }

    // QA histograms if requested
    if (doV0KinematicQA) {
      if (analyseLambda) {
        // --- Basic kinematics ---
        histos.add("V0KinematicQA/Lambda/hPt", "Lambda p_{T};p_{T} [GeV/c];Counts", kTH1D, {axisConfigurations.axisPt});
        histos.add("V0KinematicQA/Lambda/hY", "Lambda rapidity;y;Counts", kTH1D, {axisConfigurations.axisRapidity});
        histos.add("V0KinematicQA/Lambda/hPhi", "Lambda #varphi;#varphi;Counts", kTH1D, {axisConfigurations.axisPhi});
        // --- Mass correlations ---
        histos.add("V0KinematicQA/Lambda/hMassVsPt", "Lambda mass vs p_{T};p_{T} [GeV/c];M(p#pi) [GeV/c]", kTH2D, {axisConfigurations.axisPt, axisConfigurations.axisLambdaMass});
        histos.add("V0KinematicQA/Lambda/hMassVsY", "Lambda mass vs y;y;M(p#pi) [GeV/c]", kTH2D, {axisConfigurations.axisRapidity, axisConfigurations.axisLambdaMass});
        histos.add("V0KinematicQA/Lambda/hMassVsPhi", "Lambda mass vs #varphi;#varphi;M(p#pi) [GeV/c]", kTH2D, {axisConfigurations.axisPhi, axisConfigurations.axisLambdaMass});
        // --- Kinematic correlations ---
        histos.add("V0KinematicQA/Lambda/hYVsPt", "Lambda y vs p_{T};p_{T} [GeV/c];y", kTH2D, {axisConfigurations.axisPt, axisConfigurations.axisRapidity});
        histos.add("V0KinematicQA/Lambda/hPhiVsPt", "Lambda #varphi vs p_{T};p_{T} [GeV/c];#varphi", kTH2D, {axisConfigurations.axisPt, axisConfigurations.axisPhi});
      }
      if (analyseAntiLambda) {
        // --- Basic kinematics ---
        histos.add("V0KinematicQA/AntiLambda/hPt", "AntiLambda p_{T};p_{T} [GeV/c];Counts", kTH1D, {axisConfigurations.axisPt});
        histos.add("V0KinematicQA/AntiLambda/hY", "AntiLambda rapidity;y;Counts", kTH1D, {axisConfigurations.axisRapidity});
        histos.add("V0KinematicQA/AntiLambda/hPhi", "AntiLambda #varphi;#varphi;Counts", kTH1D, {axisConfigurations.axisPhi});
        // --- Mass correlations ---
        histos.add("V0KinematicQA/AntiLambda/hMassVsPt", "AntiLambda mass vs p_{T};p_{T} [GeV/c];M(p#pi) [GeV/c]", kTH2D, {axisConfigurations.axisPt, axisConfigurations.axisLambdaMass});
        histos.add("V0KinematicQA/AntiLambda/hMassVsY", "AntiLambda mass vs y;y;M(p#pi) [GeV/c]", kTH2D, {axisConfigurations.axisRapidity, axisConfigurations.axisLambdaMass});
        histos.add("V0KinematicQA/AntiLambda/hMassVsPhi", "AntiLambda mass vs #varphi;#varphi;M(p#pi) [GeV/c]", kTH2D, {axisConfigurations.axisPhi, axisConfigurations.axisLambdaMass});
        // --- Kinematic correlations ---
        histos.add("V0KinematicQA/AntiLambda/hYVsPt", "AntiLambda y vs p_{T};p_{T} [GeV/c];y", kTH2D, {axisConfigurations.axisPt, axisConfigurations.axisRapidity});
        histos.add("V0KinematicQA/AntiLambda/hPhiVsPt", "AntiLambda #varphi vs p_{T};p_{T} [GeV/c];#varphi", kTH2D, {axisConfigurations.axisPt, axisConfigurations.axisPhi});
      }
    }

    if (doTopoQA) {
      // For all received candidates:
      histos.add("V0KinematicQA/hPosDCAToPV", "hPosDCAToPV;DCAtoPV [cm];Counts", kTH1D, {axisConfigurations.axisDCAtoPV});
      histos.add("V0KinematicQA/hNegDCAToPV", "hNegDCAToPV;DCAtoPV [cm];Counts", kTH1D, {axisConfigurations.axisDCAtoPV});
      histos.add("V0KinematicQA/hDCADaughters", "hDCADaughters;DCAdau [cm];Counts", kTH1D, {axisConfigurations.axisDCAdau});
      histos.add("V0KinematicQA/hPointingAngle", "hPointingAngle;Pointing angle [rad];Counts", kTH1D, {axisConfigurations.axisPointingAngle});
      histos.add("V0KinematicQA/hV0Radius", "hV0Radius;V0 radius [cm];Counts", kTH1D, {axisConfigurations.axisV0Radius});
      histos.add("V0KinematicQA/h2dPositiveITSvsTPCpts", "h2dPositiveITSvsTPCpts;N TPC crossed rows;N ITS clusters", kTH2D, {axisConfigurations.axisTPCrows, axisConfigurations.axisITSclus});
      histos.add("V0KinematicQA/h2dNegativeITSvsTPCpts", "h2dNegativeITSvsTPCpts;N TPC crossed rows;N ITS clusters", kTH2D, {axisConfigurations.axisTPCrows, axisConfigurations.axisITSclus});
      histos.add("V0KinematicQA/h2dPositivePtVsPhi", "h2dPositivePtVsPhi;p_{T} [GeV/c];#varphi mod TPC sector", kTH2D, {axisConfigurations.axisPtCoarse, axisConfigurations.axisPhiMod});
      histos.add("V0KinematicQA/h2dNegativePtVsPhi", "h2dNegativePtVsPhi;p_{T} [GeV/c];#varphi mod TPC sector", kTH2D, {axisConfigurations.axisPtCoarse, axisConfigurations.axisPhiMod});
      if (analyseLambda) {
        histos.add("Lambda/hPosDCAToPV", "hPosDCAToPV;DCAtoPV [cm];Counts", kTH1D, {axisConfigurations.axisDCAtoPV});
        histos.add("Lambda/hNegDCAToPV", "hNegDCAToPV;DCAtoPV [cm];Counts", kTH1D, {axisConfigurations.axisDCAtoPV});
        histos.add("Lambda/hDCADaughters", "hDCADaughters;DCAdau [cm];Counts", kTH1D, {axisConfigurations.axisDCAdau});
        histos.add("Lambda/hPointingAngle", "hPointingAngle;Pointing angle [rad];Counts", kTH1D, {axisConfigurations.axisPointingAngle});
        histos.add("Lambda/hV0Radius", "hV0Radius;V0 radius [cm];Counts", kTH1D, {axisConfigurations.axisV0Radius});
        histos.add("Lambda/h2dPositiveITSvsTPCpts", "h2dPositiveITSvsTPCpts;N TPC crossed rows;N ITS clusters", kTH2D, {axisConfigurations.axisTPCrows, axisConfigurations.axisITSclus});
        histos.add("Lambda/h2dNegativeITSvsTPCpts", "h2dNegativeITSvsTPCpts;N TPC crossed rows;N ITS clusters", kTH2D, {axisConfigurations.axisTPCrows, axisConfigurations.axisITSclus});
        histos.add("Lambda/h2dPositivePtVsPhi", "h2dPositivePtVsPhi;p_{T} [GeV/c];#varphi mod TPC sector", kTH2D, {axisConfigurations.axisPtCoarse, axisConfigurations.axisPhiMod});
        histos.add("Lambda/h2dNegativePtVsPhi", "h2dNegativePtVsPhi;p_{T} [GeV/c];#varphi mod TPC sector", kTH2D, {axisConfigurations.axisPtCoarse, axisConfigurations.axisPhiMod});
      }
      if (analyseAntiLambda) {
        histos.add("AntiLambda/hPosDCAToPV", "hPosDCAToPV;DCAtoPV [cm];Counts", kTH1D, {axisConfigurations.axisDCAtoPV});
        histos.add("AntiLambda/hNegDCAToPV", "hNegDCAToPV;DCAtoPV [cm];Counts", kTH1D, {axisConfigurations.axisDCAtoPV});
        histos.add("AntiLambda/hDCADaughters", "hDCADaughters;DCAdau [cm];Counts", kTH1D, {axisConfigurations.axisDCAdau});
        histos.add("AntiLambda/hPointingAngle", "hPointingAngle;Pointing angle [rad];Counts", kTH1D, {axisConfigurations.axisPointingAngle});
        histos.add("AntiLambda/hV0Radius", "hV0Radius;V0 radius [cm];Counts", kTH1D, {axisConfigurations.axisV0Radius});
        histos.add("AntiLambda/h2dPositiveITSvsTPCpts", "h2dPositiveITSvsTPCpts;N TPC crossed rows;N ITS clusters", kTH2D, {axisConfigurations.axisTPCrows, axisConfigurations.axisITSclus});
        histos.add("AntiLambda/h2dNegativeITSvsTPCpts", "h2dNegativeITSvsTPCpts;N TPC crossed rows;N ITS clusters", kTH2D, {axisConfigurations.axisTPCrows, axisConfigurations.axisITSclus});
        histos.add("AntiLambda/h2dPositivePtVsPhi", "h2dPositivePtVsPhi;p_{T} [GeV/c];#varphi mod TPC sector", kTH2D, {axisConfigurations.axisPtCoarse, axisConfigurations.axisPhiMod});
        histos.add("AntiLambda/h2dNegativePtVsPhi", "h2dNegativePtVsPhi;p_{T} [GeV/c];#varphi mod TPC sector", kTH2D, {axisConfigurations.axisPtCoarse, axisConfigurations.axisPhiMod});
      }
    }

    // Check ambiguous candidates in AP space:
    histos.add("GeneralQA/h2dArmenterosAll", "h2dArmenterosAll;Armenteros #alpha;Armenteros q_{T} (GeV/c)", kTH2D, {axisConfigurations.axisAPAlpha, axisConfigurations.axisAPQt});
    histos.add("GeneralQA/h2dArmenterosKinematicSelected", "h2dArmenterosKinematicSelected;Armenteros #alpha;Armenteros q_{T} (GeV/c)", kTH2D, {axisConfigurations.axisAPAlpha, axisConfigurations.axisAPQt});
    histos.add("GeneralQA/h2dArmenterosFullSelected", "h2dArmenterosFullSelected;Armenteros #alpha;Armenteros q_{T} (GeV/c)", kTH2D, {axisConfigurations.axisAPAlpha, axisConfigurations.axisAPQt});
    histos.add("GeneralQA/h2dArmenterosFullSelectedLambda", "h2dArmenterosFullSelectedLambda;Armenteros #alpha;Armenteros q_{T} (GeV/c)", kTH2D, {axisConfigurations.axisAPAlpha, axisConfigurations.axisAPQt});
    histos.add("GeneralQA/h2dArmenterosFullSelectedAntiLambda", "h2dArmenterosFullSelectedAntiLambda;Armenteros #alpha;Armenteros q_{T} (GeV/c)", kTH2D, {axisConfigurations.axisAPAlpha, axisConfigurations.axisAPQt});
    histos.add("GeneralQA/h2dArmenterosFullSelectedNonAmbiguous", "h2dArmenterosFullSelectedNonAmbiguous;Armenteros #alpha;Armenteros q_{T} (GeV/c)", kTH2D, {axisConfigurations.axisAPAlpha, axisConfigurations.axisAPQt});
    histos.add("GeneralQA/h2dArmenterosFullSelectedAmbiguous", "h2dArmenterosFullSelectedAmbiguous;Armenteros #alpha;Armenteros q_{T} (GeV/c)", kTH2D, {axisConfigurations.axisAPAlpha, axisConfigurations.axisAPQt});

    // Jets histograms:
    // Histograms that need to be present even out of extensive QA-mode:
    histos.add("hEventsWithJet", "hEventsWithJet;Integrated counts;Counts", kTH1D, {{1, 0, 1}});                      // counter of events with jet (could be interesting to compare with the minimum pT cut or between the background subtraction vs no background subtraction cases)
    histos.add("hJetsPerEvent", "hJetsPerEvent;Jets per event;Counts", kTH1D, {axisConfigurations.axisJetsPerEvent}); // number of jets per event
    if (doJetKinematicsQA) {
      histos.add("JetKinematicsQA/hJetPt", "hJetPt;Jet p_{T} [GeV/c];Counts", kTH1D, {axisConfigurations.axisJetPt});
      histos.add("JetKinematicsQA/hJetEta", "hJetEta;#eta;Counts", kTH1D, {axisConfigurations.axisEta});
      histos.add("JetKinematicsQA/hJetPhi", "hJetPhi;#varphi;Counts", kTH1D, {axisConfigurations.axisPhi});
      histos.add("JetKinematicsQA/h2dJetEtaVsJetPhi", "h2dJetEtaVsJetPhi;#eta;#varphi", kTH2D, {axisConfigurations.axisEta, axisConfigurations.axisPhi}); // An occupancy map of sorts. Checks for detector-dependent jet clustering artifacts

      histos.add("JetKinematicsQA/hCosThetaToLeadingJet", "hCosThetaToLeadingJet;cos(#Delta#theta_{jet});Counts", kTH1D, {axisConfigurations.axisCosTheta});
      histos.add("JetKinematicsQA/hDeltaPhiToLeadingJet", "hDeltaPhiToLeadingJet;#Delta#varphi;Counts", kTH1D, {axisConfigurations.axisDeltaPhi});
      histos.add("JetKinematicsQA/hDeltaEtaToLeadingJet", "hDeltaEtaToLeadingJet;#Delta#eta;Counts", kTH1D, {axisConfigurations.axisDeltaEta});
      // Acceptance-edge QA: same three observables, but filled only for the jets rejected by the |eta| < 0.9 - R cut:
      // (Those jets lose constituents on one side, so this measures the pT biasing)
      histos.add("JetKinematicsQA/hJetEtaOutOfAcceptance", "hJetEtaOutOfAcceptance;#eta;Counts", kTH1D, {axisConfigurations.axisEta});
      histos.add("JetKinematicsQA/hDeltaEtaToLeadingJetOutOfAcceptance", "hDeltaEtaToLeadingJetOutOfAcceptance;#Delta#eta;Counts", kTH1D, {axisConfigurations.axisDeltaEta});
      histos.add("JetKinematicsQA/hDeltaRToLeadingJetOutOfAcceptance", "hDeltaRToLeadingJetOutOfAcceptance;#Delta R;Counts", kTH1D, {axisConfigurations.axisDeltaR});

      histos.add("JetKinematicsQA/hDeltaRToLeadingJet", "hDeltaRToLeadingJet;#Delta R;Counts", kTH1D, {axisConfigurations.axisDeltaR});

      histos.add("JetKinematicsQA/hLeadingJetPt", "hLeadingJetPt;Jet p_{T} [GeV/c];Counts", kTH1D, {axisConfigurations.axisJetPt});
      histos.add("JetKinematicsQA/hLeadingJetEta", "hLeadingJetEta;#eta;Counts", kTH1D, {axisConfigurations.axisEta});
      histos.add("JetKinematicsQA/hLeadingJetPhi", "hLeadingJetPhi;#varphi;Counts", kTH1D, {axisConfigurations.axisPhi});

      // 2D correlations:
      histos.add("JetKinematicsQA/h2dJetsPerEventvsLeadJetPt", "h2dJetsPerEventvsLeadJetPt;Jets per event;Jet p_{T} [GeV/c]", kTH2D, {axisConfigurations.axisJetsPerEvent, axisConfigurations.axisJetPt});
      histos.add("JetKinematicsQA/h2dJetsPerEventvsJetPt", "h2dJetsPerEventvsJetPt;Jets per event;Jet p_{T} [GeV/c]", kTH2D, {axisConfigurations.axisJetsPerEvent, axisConfigurations.axisJetPt});
      histos.add("JetKinematicsQA/h2dCosThetaToLeadvsDeltaPhiToLead", "h2dCosThetaToLeadvsDeltaPhiToLead;cos(#Delta#theta_{jet});#Delta#varphi", kTH2D, {axisConfigurations.axisCosTheta, axisConfigurations.axisDeltaPhi});
      histos.add("JetKinematicsQA/h2dCosThetaToLeadvsDeltaEtaToLead", "h2dCosThetaToLeadvsDeltaEtaToLead;cos(#Delta#theta_{jet});#Delta#eta", kTH2D, {axisConfigurations.axisCosTheta, axisConfigurations.axisDeltaEta});
      histos.add("JetKinematicsQA/h2dCosThetaToLeadvsDeltaRToLead", "h2dCosThetaToLeadvsDeltaRToLead;cos(#Delta#theta_{jet});#Delta R", kTH2D, {axisConfigurations.axisCosTheta, axisConfigurations.axisDeltaR});
      histos.add("JetKinematicsQA/h2dDeltaPhiToLeadvsDeltaEtaToLead", "h2dDeltaPhiToLeadvsDeltaEtaToLead;#Delta#varphi;#Delta#eta", kTH2D, {axisConfigurations.axisDeltaPhi, axisConfigurations.axisDeltaEta}); // to see existence of back-to-back jets, and in which window

      // Comparisons to jet energy:
      histos.add("JetKinematicsQA/h2dJetPtvsDeltaPhiToLead", "h2dJetPtvsDeltaPhiToLead;Jet p_{T} [GeV/c];#Delta#varphi", kTH2D, {axisConfigurations.axisJetPt, axisConfigurations.axisDeltaPhi});
      histos.add("JetKinematicsQA/h2dJetEnergyvsDeltaPhiToLead", "h2dJetEnergyvsDeltaPhiToLead;E_{jet} [GeV];#Delta#varphi", kTH2D, {axisConfigurations.axisEnergy, axisConfigurations.axisDeltaPhi});
      histos.add("JetKinematicsQA/h2dJetEnergyvsCosThetaToLead", "h2dJetEnergyvsCosThetaToLead;E_{jet} [GeV];cos(#Delta#theta_{jet})", kTH2D, {axisConfigurations.axisEnergy, axisConfigurations.axisCosTheta});

      // Jets per event vs correlation to lead jet
      histos.add("JetKinematicsQA/h2dJetsPerEventvsDeltaPhiToLead", "h2dJetsPerEventvsDeltaPhiToLead;Jets per event;#Delta#varphi", kTH2D, {axisConfigurations.axisJetsPerEvent, axisConfigurations.axisDeltaPhi});
      histos.add("JetKinematicsQA/h2dJetsPerEventvsDeltaEtaToLead", "h2dJetsPerEventvsDeltaEtaToLead;Jets per event;#Delta#eta", kTH2D, {axisConfigurations.axisJetsPerEvent, axisConfigurations.axisDeltaEta});
      histos.add("JetKinematicsQA/h2dJetsPerEventvsCosThetaToLead", "h2dJetsPerEventvsCosThetaToLead;Jets per event;cos(#Delta#theta_{jet})", kTH2D, {axisConfigurations.axisJetsPerEvent, axisConfigurations.axisCosTheta});

      // For probing the correlation between number of jet constituents and centrality:
      histos.add("JetKinematicsQA/h2dConstituentsPerJetVsCentrality", "Constituents per Jet Vs Centrality;N constituents;Centrality (%)", kTH2D, {axisConfigurations.axisJetConstituents, axisConfigurations.axisCentrality}); // Not quite kinematics, but kept it under this QAing switch for now
      histos.add("JetKinematicsQA/h2dConstituentsPerJetVsJetPt", "Constituents per Jet Vs Jet Pt;N constituents;Jet p_{T} [GeV/c]", kTH2D, {axisConfigurations.axisJetConstituents, axisConfigurations.axisJetPt});

      // Correlation with PVz:
      histos.add("JetKinematicsQA/h2dJetEtaVsPVz", "Jet #eta Vs Primary Vertex Z;Jet #eta;PVz [cm]", kTH2D, {axisConfigurations.axisEta, axisConfigurations.axisPVzCoarse});
      histos.add("JetKinematicsQA/h2dJetPhiVsPVz", "Jet #phi Vs Primary Vertex Z;Jet #phi;PVz [cm]", kTH2D, {axisConfigurations.axisPhi, axisConfigurations.axisPVzCoarse});

      ////////////////////////////
      // Leading particle 1D QA:
      histos.add("LeadingParticleQA/hLeadingParticlePt", "hLeadingParticlePt;Leading particle p_{T} [GeV/c];Counts", kTH1D, {axisConfigurations.axisLeadingParticlePt});
      histos.add("LeadingParticleQA/hLeadingParticleEta", "hLeadingParticleEta;#eta;Counts", kTH1D, {axisConfigurations.axisEta});
      histos.add("LeadingParticleQA/hLeadingParticlePhi", "hLeadingParticlePhi;#varphi;Counts", kTH1D, {axisConfigurations.axisPhi});

      // 1D correlations to lead jet:
      histos.add("LeadingParticleQA/hCosThetaLeadParticleToJet", "hCosThetaLeadParticleToJet;cos(#Delta#theta_{jet});Counts", kTH1D, {axisConfigurations.axisCosTheta});
      histos.add("LeadingParticleQA/hDeltaPhiLeadParticleToJet", "hDeltaPhiLeadParticleToJet;#Delta#varphi;Counts", kTH1D, {axisConfigurations.axisDeltaPhi});
      histos.add("LeadingParticleQA/hDeltaEtaToLeadParticleToJet", "hDeltaEtaToLeadParticleToJet;#Delta#eta;Counts", kTH1D, {axisConfigurations.axisDeltaEta});

      // Leading particle correlations:
      histos.add("LeadingParticleQA/h2dDeltaPhiParticleToLeadvsDeltaEtaParticleToLead", "h2dDeltaPhiParticleToLeadvsDeltaEtaParticleToLead;#Delta#varphi;#Delta#eta", kTH2D, {axisConfigurations.axisDeltaPhi, axisConfigurations.axisDeltaEta});

      // Jets-per-event vs particle-to-lead correlations:
      histos.add("LeadingParticleQA/h2dJetsPerEventvsDeltaPhiParticleToLead", "h2dJetsPerEventvsDeltaPhiParticleToLead;Jets per event;#Delta#varphi", kTH2D, {axisConfigurations.axisJetsPerEvent, axisConfigurations.axisDeltaPhi});
      histos.add("LeadingParticleQA/h2dJetsPerEventvsDeltaEtaParticleToLead", "h2dJetsPerEventvsDeltaEtaParticleToLead;Jets per event;#Delta#eta", kTH2D, {axisConfigurations.axisJetsPerEvent, axisConfigurations.axisDeltaEta});
      histos.add("LeadingParticleQA/h2dJetsPerEventvsCosThetaParticleToLead", "h2dJetsPerEventvsCosThetaParticleToLead;Jets per event;cos(#Delta#theta_{jet})", kTH2D, {axisConfigurations.axisJetsPerEvent, axisConfigurations.axisCosTheta});

      // Main "Leading jet vs leading particle" correlations:
      histos.add("LeadingParticleQA/h2dJetsPerEventvsLeadParticlePt", "h2dJetsPerEventvsLeadParticlePt;Jets per event;Leading particle p_{T} [GeV/c]", kTH2D, {axisConfigurations.axisJetsPerEvent, axisConfigurations.axisLeadingParticlePt});
      histos.add("LeadingParticleQA/h2dLeadJetPtvsLeadParticlePt", "h2dLeadJetPtvsLeadParticlePt;Jet p_{T} [GeV/c];Leading particle p_{T} [GeV/c]", kTH2D, {axisConfigurations.axisJetPt, axisConfigurations.axisLeadingParticlePt});
      histos.add("LeadingParticleQA/h2dLeadJetPtvsCosThetaParticleToLead", "h2dLeadJetPtvsCosThetaParticleToLead;Jet p_{T} [GeV/c];cos(#Delta#theta_{jet})", kTH2D, {axisConfigurations.axisJetPt, axisConfigurations.axisCosTheta});
      histos.add("LeadingParticleQA/h2dLeadParticlePtvsCosThetaParticleToLead", "h2dLeadParticlePtvsCosThetaParticleToLead;Leading particle p_{T} [GeV/c];cos(#Delta#theta_{jet})", kTH2D, {axisConfigurations.axisLeadingParticlePt, axisConfigurations.axisCosTheta});
      histos.add("LeadingParticleQA/h2dLeadJetPtvsDeltaPhiParticleToLead", "h2dLeadJetPtvsDeltaPhiParticleToLead;Jet p_{T} [GeV/c];#Delta#varphi", kTH2D, {axisConfigurations.axisJetPt, axisConfigurations.axisDeltaPhi});
      histos.add("LeadingParticleQA/h2dLeadParticlePtvsDeltaPhiParticleToLead", "h2dLeadParticlePtvsDeltaPhiParticleToLead;Leading particle p_{T} [GeV/c];#Delta#varphi", kTH2D, {axisConfigurations.axisLeadingParticlePt, axisConfigurations.axisDeltaPhi});

      // Correlation with PVz:
      histos.add("LeadingParticleQA/h2dLeadPEtaVsPVz", "LeadPtc #eta Vs Primary Vertex Z;LeadPtc #eta;PVz [cm]", kTH2D, {axisConfigurations.axisEta, axisConfigurations.axisPVzCoarse});
      histos.add("LeadingParticleQA/h2dLeadPPhiVsPVz", "LeadPtc #phi Vs Primary Vertex Z;LeadPtc #phi;PVz [cm]", kTH2D, {axisConfigurations.axisPhi, axisConfigurations.axisPVzCoarse});
    }

    // inspect histogram sizes, please
    histos.print();
  }

  /// \brief Returns the collision centrality for the configured estimator (FT0M/FT0C/FV0A). Returns -1 if none matched.
  template <typename TCollision>
  auto getCentrality(TCollision const& collision)
  {
    if (centralityEstimatorForQA == kCentFT0M)
      return collision.centFT0M();
    else if (centralityEstimatorForQA == kCentFT0C)
      return collision.centFT0C();
    else if (centralityEstimatorForQA == kCentFV0A)
      return collision.centFV0A();
    return -1.f;
  }

  /// \brief Fetches the magnetic field for the current run from CCDB (or uses customMagField, if set). No-op if already initialized for this run.
  template <typename TBC>
  void initCCDB(TBC const& bc)
  {
    if (mRunNumber == bc.runNumber()) {
      return;
    }

    mRunNumber = bc.runNumber();

    // Fetching magnetic field as requested
    // In case override, don't proceed, please - no CCDB access required
    if (ccdbConfigurations.useCustomMagField) {
      magField = ccdbConfigurations.customMagField;
    } else {
      grpmag = ccdb->getForRun<o2::parameters::GRPMagField>(ccdbConfigurations.grpmagPath, mRunNumber);
      if (!grpmag) {
        LOG(fatal) << "Got nullptr from CCDB for path " << ccdbConfigurations.grpmagPath << " of object GRPMagField and " << ccdbConfigurations.grpPath << " of object GRPObject for run " << mRunNumber;
      }
      // Fetch magnetic field from ccdb for current bc
      magField = std::lround(5.f * grpmag->getL3Current() / 30000.f);
      LOG(info) << "Retrieved GRP for run " << mRunNumber << " with magnetic field of " << magField << " kZG";
    }
  }

  // Minimal helper to fill the hSelectionV0s histogram without having to deal with bins by myself
  // (CAUTION! If you change selection order, change this too!)
  struct V0SelectionFlowCounter {        // Using struct to keep internal bin counter over different functions
    int binValue = -1;                   // Starts at x=-1, which will go to bin 0 (underflow) in the definition of hSelectionV0s
                                         // Made it like this because we use ++binValue when filling, so the first filled
                                         // bin will always be x=0 due to operator precedence.
    HistogramRegistry* histos = nullptr; // Had to pass the histos group to this struct, as it was not visible to the members of the struct
    float mL = -1.f;                     // mLambda for current V0, -1 at initialization
    float mAL = -1.f;                    // mAntiLambda for current V0, -1 at initialization
    void resetForNewV0(float massLambda, float massAntiLambda)
    {
      binValue = -1;
      mL = massLambda;
      mAL = massAntiLambda;
    }
    void advanceTo(int targetBinX) { binValue = targetBinX - 1; } // next fill() lands at targetBin. Needed to deal with early exits at isLambda vs isAntiLambda checks

    void fill()
    {
      histos->fill(HIST("GeneralQA/hSelectionV0s"), ++binValue); // Hardcoded hSelectionV0s histogram, as it will not change. Increments before filling, by default
      histos->fill(HIST("GeneralQA/h2dSelectionLambdaMass"), binValue, mL);
      histos->fill(HIST("GeneralQA/h2dSelectionAntiLambdaMass"), binValue, mAL);
    }
    // Use this for DISABLED cuts within a single hypothesis
    // (shows pass-through count as a flat line, making it visually clear that the stage was not active. Replaces N dummy fill() calls)
    // fillUpTo advances through disabled bins, filling all three histograms uniformly.
    void fillUpTo(int targetBinX)
    {
      while (binValue < targetBinX)
        fill();
    }
  };
  V0SelectionFlowCounter v0SelCounter{.binValue = -1, .histos = &histos}; // Could initialize with any index (resetForNewV0 is always called for a new V0 anyways)
                                                                          // Calculating some bins, for convenience:
  const int nGenericCuts = 31;                                            // x=0 to x=30 (bins 1 and 31, as the lower-edge is inclusive)
  const int nHypoCuts = 11;                                               // per hypothesis (x=31..41 for Lambda)
  const int lambdaHypoEnd = nGenericCuts + nHypoCuts - 1;                 // x=41 (bin 42)
  const int antiLambdaHypoEnd = nGenericCuts + 2 * nHypoCuts - 1;         // x = 52 (bin 53)

  // Minimal helper to fill hSelectionJetTracks, mirroring V0SelectionFlowCounter.
  // Reset once per track candidate, fill once per passed cut stage.
  struct JetTrackSelectionFlowCounter {
    int binValue = -1; // Same convention as V0: starts at -1, first fill goes to bin x=0
    HistogramRegistry* histos = nullptr;
    void resetForNewTrack() { binValue = -1; }
    void fill() { histos->fill(HIST("GeneralQA/hSelectionJetTracks"), ++binValue); }
  };
  JetTrackSelectionFlowCounter jetTrackSelCounter{.binValue = -1, .histos = &histos};

  // Short inlined helper to simplify QA
  inline void fillEventSelectionQA(int bin, float centrality)
  {
    histos.fill(HIST("hEventSelection"), bin);
    histos.fill(HIST("hEventSelectionVsCentrality"), bin, centrality);
  }

  // Fill reconstructed event centrality information
  // Based off fillReconstructedEventProperties, but optimized to avoid re-accessing information already present on isEventAccepted!
  template <typename TCollision>
  void fillCentralityProperties(TCollision const& collision, float centrality)
  {
    // if (qaCentrality) {
    //     auto hRawCentrality = histos.get<TH1>(HIST("Centrality/hRawCentrality"));
    //     centrality = hRawCentrality->GetBinContent(hRawCentrality->FindBin(doPPAnalysis ? collision.multFT0A() + collision.multFT0C() : collision.multFT0C()));
    // }
    histos.fill(HIST("Centrality/hEventCentrality"), centrality);
    histos.fill(HIST("Centrality/hCentralityVsNch"), centrality, collision.multNTracksPVeta1());
    if (doEventQA) {
      histos.fill(HIST("Centrality/hEventCentVsMultFT0M"), collision.centFT0M(), collision.multFT0A() + collision.multFT0C());
      histos.fill(HIST("Centrality/hEventCentVsMultFT0C"), collision.centFT0C(), collision.multFT0C());
      histos.fill(HIST("Centrality/hEventCentVsMultFV0A"), collision.centFV0A(), collision.multFV0A());
      histos.fill(HIST("Centrality/hEventMultFT0CvsMultFV0A"), collision.multFT0C(), collision.multFV0A());
    }
  }

  /////////////////////////////////////////////
  // Computation helper functions:
  /// \brief Folds phi into the repeating ~20-degree TPC sector pattern used by the sector-boundary cut functions below.
  /// \param sign track charge sign (+1 or -1) -- the fold direction depends on charge and field polarity.
  double computePhiMod(double phi, int sign)
  // Compute phi wrt to a TPC sector
  // Calculation taken from CF: https://github.com/AliceO2Group/O2Physics/blob/376392cb87349886a300c75fa2492b50b7f46725/PWGCF/Flow/Tasks/flowAnalysisGF.cxx#L470
  {
    if (magField < 0) // for negative polarity field
      phi = o2::constants::math::TwoPI - phi;
    if (sign < 0) // for negative charge
      phi = o2::constants::math::TwoPI - phi;
    if (phi < 0)
      LOGF(warning, "phi < 0: %g", phi);

    phi += o2::constants::math::PI / 18.0; // to center gap in the middle
    return fmod(phi, o2::constants::math::PI / 9.0);
  }

  /// \brief Checks the track against the TPC sector-boundary cut (see computePhiMod()).
  /// \return true if the track is far enough from the boundary to be kept; false rejects it.
  bool isTrackFarFromTPCBoundary(double trackPt, double trackPhi, int sign)
  // check whether the track passes close to a TPC sector boundary
  {
    double phiModn = computePhiMod(trackPhi, sign);
    if (phiModn > fPhiCutHigh->Eval(trackPt))
      return true; // keep track
    if (phiModn < fPhiCutLow->Eval(trackPt))
      return true; // keep track

    return false; // reject track
  }

  inline float cosThetaJets(const fastjet::PseudoJet& a, const fastjet::PseudoJet& b)
  {
    const double dot = a.px() * b.px() + a.py() * b.py() + a.pz() * b.pz();
    const double magA = std::sqrt(a.px() * a.px() + a.py() * a.py() + a.pz() * a.pz());
    const double magB = std::sqrt(b.px() * b.px() + b.py() * b.py() + b.pz() * b.pz());
    return dot / (magA * magB);
  }

  const float nSigmaScale = 100.f; // The factor for packing the float as an int16_t
  inline int16_t packNSigma(float x)
  {
    return static_cast<int16_t>(std::lround(x * nSigmaScale));
  }

  /////////////////////////////////////////////
  // Helper functions for event and candidate selection:
  /// \brief Runs the full event-selection cutflow. returns false at the first failed cut (in configured order).
  /// \param interactionRate output-only: filled with the fetched IR.
  /// \param fillHists if true, also fills the per-stage QA histograms and the occupancy/IR/vertex histograms.
  template <typename TCollision, typename TBC>
  bool isEventAccepted(TCollision const& collision, TBC const& bc, float centrality, double& interactionRate, bool fillHists)
  {                       // check whether the collision passes our collision selections
    int selectionIdx = 0; // To loop over QA histograms. First bin is already filled: first call will already increment this index (not actually the bin index, but a value in the X axis).
    if (eventSelections.requireSel8 && !collision.sel8())
      return false;
    if (fillHists)
      fillEventSelectionQA(++selectionIdx, centrality);
    if (eventSelections.requireTriggerTVX && !collision.selection_bit(aod::evsel::kIsTriggerTVX))
      return false;
    if (fillHists)
      fillEventSelectionQA(++selectionIdx, centrality);
    if (eventSelections.rejectITSROFBorder && !collision.selection_bit(o2::aod::evsel::kNoITSROFrameBorder))
      return false;
    if (fillHists)
      fillEventSelectionQA(++selectionIdx, centrality);
    if (eventSelections.rejectTFBorder && !collision.selection_bit(o2::aod::evsel::kNoTimeFrameBorder))
      return false;
    if (fillHists)
      fillEventSelectionQA(++selectionIdx, centrality);
    if (eventSelections.requireGoodITSLayersAll && !collision.selection_bit(o2::aod::evsel::kIsGoodITSLayersAll))
      return false;
    if (fillHists)
      fillEventSelectionQA(++selectionIdx, centrality);

    const float collisionPVz = collision.posZ();
    if (std::abs(collisionPVz) > eventSelections.maxZVtxPosition)
      return false;
    if (fillHists)
      fillEventSelectionQA(++selectionIdx, centrality);

    if (eventSelections.requireIsVertexITSTPC && !collision.selection_bit(o2::aod::evsel::kIsVertexITSTPC))
      return false;
    if (fillHists)
      fillEventSelectionQA(++selectionIdx, centrality);
    if (eventSelections.requireIsGoodZvtxFT0VsPV && !collision.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV))
      return false;
    if (fillHists)
      fillEventSelectionQA(++selectionIdx, centrality);
    if (eventSelections.requireIsVertexTOFmatched && !collision.selection_bit(o2::aod::evsel::kIsVertexTOFmatched))
      return false;
    if (fillHists)
      fillEventSelectionQA(++selectionIdx, centrality);
    if (eventSelections.requireIsVertexTRDmatched && !collision.selection_bit(o2::aod::evsel::kIsVertexTRDmatched))
      return false;
    if (fillHists)
      fillEventSelectionQA(++selectionIdx, centrality);
    if (eventSelections.rejectSameBunchPileup && !collision.selection_bit(o2::aod::evsel::kNoSameBunchPileup))
      return false;
    if (fillHists)
      fillEventSelectionQA(++selectionIdx, centrality);
    if (eventSelections.requireNoCollInTimeRangeStd && !collision.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStandard))
      return false;
    if (fillHists)
      fillEventSelectionQA(++selectionIdx, centrality);
    if (eventSelections.requireNoCollInTimeRangeStrict && !collision.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStrict))
      return false;
    if (fillHists)
      fillEventSelectionQA(++selectionIdx, centrality);
    if (eventSelections.requireNoCollInTimeRangeNarrow && !collision.selection_bit(o2::aod::evsel::kNoCollInTimeRangeNarrow))
      return false;
    if (fillHists)
      fillEventSelectionQA(++selectionIdx, centrality);
    if (eventSelections.requireNoCollInROFStd && !collision.selection_bit(o2::aod::evsel::kNoCollInRofStandard))
      return false;
    if (fillHists)
      fillEventSelectionQA(++selectionIdx, centrality);
    if (eventSelections.requireNoCollInROFStrict && !collision.selection_bit(o2::aod::evsel::kNoCollInRofStrict))
      return false;
    if (fillHists)
      fillEventSelectionQA(++selectionIdx, centrality);

    if (doPPAnalysis) { // we are in pp
      if constexpr (requires { collision.multNTracksPVeta1(); }) {
        // Only considers compiling this block when the collision type actually
        // has multNTracksPVeta1(). This is done to reduce collision-table
        // subscriptions in the jet processing function.
        // This is a compile-time check: since the function is templated, it
        // is instantiated separately for Jets and V0s, and this block will be
        // properly compiled for each use case and table subscription automatically!
        if (eventSelections.requireINEL0 && collision.multNTracksPVeta1() < 1)
          return false;
        if (fillHists)
          fillEventSelectionQA(++selectionIdx, centrality);
        if (eventSelections.requireINEL1 && collision.multNTracksPVeta1() < 2)
          return false;
        if (fillHists)
          fillEventSelectionQA(++selectionIdx, centrality);
      }
    } else { // Performing selections as if in Pb-Pb:
      const float collisionOccupancy = eventSelections.useFT0CbasedOccupancy ? collision.ft0cOccupancyInTimeRange() : collision.trackOccupancyInTimeRange();
      if (eventSelections.minOccupancy >= 0 && collisionOccupancy < eventSelections.minOccupancy)
        return false;
      if (fillHists)
        fillEventSelectionQA(++selectionIdx, centrality);
      if (eventSelections.maxOccupancy >= 0 && collisionOccupancy > eventSelections.maxOccupancy)
        return false;
      if (fillHists)
        fillEventSelectionQA(++selectionIdx, centrality);

      // Fetch interaction rate after all inexpensive cuts were performed:
      interactionRate = rateFetcher.fetch(ccdb.service, bc.timestamp(), bc.runNumber(), irSource) * 1.e-3;
      // Optionally, do this only when required by the minIR/maxIR cuts, to further limit ccdb calls:
      // const double interactionRate = (eventSelections.minIR >= 0 || eventSelections.maxIR >= 0) ? rateFetcher.fetch(ccdb.service, bc.timestamp(), bc.runNumber(), irSource) * 1.e-3 : -1;

      if (eventSelections.minIR >= 0 && interactionRate < eventSelections.minIR)
        return false;
      if (fillHists)
        fillEventSelectionQA(++selectionIdx, centrality);
      if (eventSelections.maxIR >= 0 && interactionRate > eventSelections.maxIR)
        return false;
      if (fillHists)
        fillEventSelectionQA(++selectionIdx, centrality);
      if (!rctConfigurations.cfgRCTLabel.value.empty() && !rctFlagsChecker(collision))
        return false;
      if (fillHists) {
        fillEventSelectionQA(++selectionIdx, centrality);

        // Filling histograms previously filled in fillReconstructedEventProperties here, to avoid re-accessing data:
        histos.fill(HIST("hEventOccupancy"), collisionOccupancy);
        histos.fill(HIST("hCentralityVsOccupancy"), centrality, collisionOccupancy);
        histos.fill(HIST("hInteractionRate"), interactionRate);
        histos.fill(HIST("hCentralityVsInteractionRate"), centrality, interactionRate);
        histos.fill(HIST("hInteractionRateVsOccupancy"), interactionRate, collisionOccupancy);
      }
    }

    if (fillHists) {
      histos.fill(HIST("hCentralityVsPVz"), centrality, collisionPVz);
      histos.fill(HIST("hEventPVz"), collisionPVz);
    }
    return true;
  }

  /// \brief Track-level cutflow gate for FastJet pseudojet candidates (quality + kinematics + optional DCA cuts).
  /// \note  Mirrors isEventAccepted()'s early-exit pattern, but for tracks.
  template <typename JetCandidate>
  bool isCandidateForChargedPseudojetAccepted(JetCandidate const& track)
  { // (TODO: add an equivalent for photon jets and Z jets, which don't consider charged particles)
    // if (track.sign() == 0) return false; // Tracks are always either positive or negative, at least in TPC and ITS, which are the ones used (not looking at photon-jets right now)
    // ITS/TPC cuts:
    if (pseudoJetCandidateTrackSelections.forceNoITS) { // reject tracks that have ITS bits (no need to reject hasTPC as we always demand minNCrossedRowsTPC > 70 in all analyses)
      const auto detMap = track.detectorMap();
      if (detMap & o2::aod::track::ITS)
        return false;
    }
    jetTrackSelCounter.fill(); // bin: forceNoITS

    if (pseudoJetCandidateTrackSelections.minITSnCls >= 0) {
      if (track.itsNCls() < pseudoJetCandidateTrackSelections.minITSnCls)
        return false;
    }
    jetTrackSelCounter.fill(); // bin: ITS clusters (min)

    if (track.tpcNClsCrossedRows() < pseudoJetCandidateTrackSelections.minNCrossedRowsTPC)
      return false;
    jetTrackSelCounter.fill();

    if (track.tpcChi2NCl() > pseudoJetCandidateTrackSelections.maxChi2TPC)
      return false;
    jetTrackSelCounter.fill();
    if (track.itsChi2NCl() > pseudoJetCandidateTrackSelections.maxChi2ITS)
      return false;
    jetTrackSelCounter.fill();

    // Kinematics:
    const float pt = track.pt();
    if (pt < pseudoJetCandidateTrackSelections.minCandidatePt)
      return false;
    jetTrackSelCounter.fill();
    if (std::fabs(track.eta()) > pseudoJetCandidateTrackSelections.etaCut)
      return false;
    jetTrackSelCounter.fill();

    // DCA pseudojet candidate selections -- These select primary vertex particles for the jet:
    if (pseudoJetCandidateTrackSelections.doDCAcuts) {
      // if (std::fabs(track.dcaXY()) > pseudoJetCandidateTrackSelections.maxDCAxy) return false;
      if (std::fabs(track.dcaZ()) > pseudoJetCandidateTrackSelections.maxDCAz)
        return false;
      jetTrackSelCounter.fill();
      // Slightly more physics-motivated cut (parametrizes the DCA resolution as function of pt)
      if (std::fabs(track.dcaXY()) > (pseudoJetCandidateTrackSelections.dcaxyMaxTrackPar0 +
                                      pseudoJetCandidateTrackSelections.dcaxyMaxTrackPar1 / std::pow(pt, pseudoJetCandidateTrackSelections.dcaxyMaxTrackPar2)))
        return false;
      jetTrackSelCounter.fill();
    } else { // Should fill counters an equal number of times to advance indices (future-proofing, but could do it by just advancing indices by hand in JetTrackSelectionFlowCounter)
      jetTrackSelCounter.fill();
      jetTrackSelCounter.fill();
    }
    return true;
  }

  // Lambda selections:
  /// \brief Charge-independent V0 cuts (topology, ITS/TPC track quality) shared by both the Lambda and AntiLambda hypotheses.
  /// \param posTrackExtra,negTrackExtra the V0's daughter tracks, cached once at the process function.
  /// \note  See passesLambdaLambdaBarHypothesis() for the hypothesis-specific cuts.
  template <typename TV0, typename TTrack>
  bool passesGenericV0Cuts(TV0 const& v0, TTrack const& posTrackExtra, TTrack const& negTrackExtra)
  {
    // Base topological variables (high rejection, low cost checks)
    if (v0.v0radius() < v0Selections.v0radius)
      return false;
    v0SelCounter.fill();
    if (v0.v0radius() > v0Selections.v0radiusMax)
      return false;
    v0SelCounter.fill();
    if (v0.v0cosPA() < v0Selections.v0cospa)
      return false;
    v0SelCounter.fill();
    if (v0.dcaV0daughters() > v0Selections.dcav0dau)
      return false;
    v0SelCounter.fill();

    // rapidity cuts (this is actually a physics cut, moreso than being an acceptance cut):
    if (std::fabs(v0.yLambda()) > v0Selections.rapidityCut)
      return false;
    v0SelCounter.fill();

    // Actual acceptance cut on daughters:
    if (std::fabs(posTrackExtra.eta()) > v0Selections.daughterEtaCut)
      return false;
    v0SelCounter.fill();
    if (std::fabs(negTrackExtra.eta()) > v0Selections.daughterEtaCut)
      return false;
    v0SelCounter.fill();

    // competing mass rejection (if compMassRejection < 0, this cut does nothing)
    if (std::fabs(v0.mK0Short() - o2::constants::physics::MassK0Short) < v0Selections.compMassRejection)
      return false;
    v0SelCounter.fill();

    // ITS quality cuts
    bool posIsFromAfterburner = posTrackExtra.isITSAfterburner();
    bool negIsFromAfterburner = negTrackExtra.isITSAfterburner();

    // check minimum number of ITS clusters + maximum ITS chi2 per clusters + reject or select ITS afterburner tracks if requested
    if (posTrackExtra.itsNCls() < v0Selections.minITSclusters)
      return false; // check minimum ITS clusters
    v0SelCounter.fill();
    if (posTrackExtra.itsChi2NCl() >= v0Selections.maxITSchi2PerNcls)
      return false; // check maximum ITS chi2 per clusters
    v0SelCounter.fill();
    if (v0Selections.rejectPosITSafterburner && posIsFromAfterburner)
      return false; // reject afterburner track or not
    v0SelCounter.fill();
    if (v0Selections.requirePosITSafterburnerOnly && !posIsFromAfterburner)
      return false; // keep afterburner track or not
    v0SelCounter.fill();

    if (negTrackExtra.itsNCls() < v0Selections.minITSclusters)
      return false; // check minimum ITS clusters
    v0SelCounter.fill();
    if (negTrackExtra.itsChi2NCl() >= v0Selections.maxITSchi2PerNcls)
      return false; // check maximum ITS chi2 per clusters
    v0SelCounter.fill();
    if (v0Selections.rejectNegITSafterburner && negIsFromAfterburner)
      return false; // reject afterburner track or not
    v0SelCounter.fill();
    if (v0Selections.requireNegITSafterburnerOnly && !negIsFromAfterburner)
      return false; // keep afterburner track or not
    v0SelCounter.fill();

    // TPC quality cuts
    if (posTrackExtra.tpcNClsCrossedRows() < v0Selections.minTPCrows)
      return false; // check minimum TPC crossed rows
    v0SelCounter.fill();
    if (posTrackExtra.tpcChi2NCl() >= v0Selections.maxTPCchi2PerNcls)
      return false; // check maximum TPC chi2 per clusters
    v0SelCounter.fill();
    if (posTrackExtra.tpcCrossedRowsOverFindableCls() < v0Selections.minTPCrowsOverFindableClusters)
      return false; // check minimum fraction of TPC rows over findable
    v0SelCounter.fill();
    if (posTrackExtra.tpcFoundOverFindableCls() < v0Selections.minTPCfoundOverFindableClusters)
      return false; // check minimum fraction of found over findable TPC clusters
    v0SelCounter.fill();
    if (posTrackExtra.tpcFractionSharedCls() >= v0Selections.maxFractionTPCSharedClusters)
      return false; // check the maximum fraction of allowed shared TPC clusters
    v0SelCounter.fill();
    if (v0Selections.rejectTPCsectorBoundary && !isTrackFarFromTPCBoundary(v0.positivept(), v0.positivephi(), +1))
      return false; // reject track far from TPC sector boundary or not
    v0SelCounter.fill();

    if (negTrackExtra.tpcNClsCrossedRows() < v0Selections.minTPCrows)
      return false; // check minimum TPC crossed rows
    v0SelCounter.fill();
    if (negTrackExtra.tpcChi2NCl() >= v0Selections.maxTPCchi2PerNcls)
      return false; // check maximum TPC chi2 per clusters
    v0SelCounter.fill();
    if (negTrackExtra.tpcCrossedRowsOverFindableCls() < v0Selections.minTPCrowsOverFindableClusters)
      return false; // check minimum fraction of TPC rows over findable
    v0SelCounter.fill();
    if (negTrackExtra.tpcFoundOverFindableCls() < v0Selections.minTPCfoundOverFindableClusters)
      return false; // check minimum fraction of found over findable TPC clusters
    v0SelCounter.fill();
    if (negTrackExtra.tpcFractionSharedCls() >= v0Selections.maxFractionTPCSharedClusters)
      return false; // check the maximum fraction of allowed shared TPC clusters
    v0SelCounter.fill();
    if (v0Selections.rejectTPCsectorBoundary && !isTrackFarFromTPCBoundary(v0.negativept(), v0.negativephi(), -1))
      return false; // reject track far from TPC sector boundary or not
    v0SelCounter.fill();

    // ITS only tag
    if (v0Selections.requirePosITSonly && posTrackExtra.tpcNClsCrossedRows() > 1)
      return false;
    v0SelCounter.fill();
    if (v0Selections.requireNegITSonly && negTrackExtra.tpcNClsCrossedRows() > 1)
      return false;
    v0SelCounter.fill();

    // TPC only tag
    if (v0Selections.skipTPConly && posTrackExtra.detectorMap() == o2::aod::track::TPC)
      return false;
    v0SelCounter.fill();
    if (v0Selections.skipTPConly && negTrackExtra.detectorMap() == o2::aod::track::TPC)
      return false;
    v0SelCounter.fill();

    return true;
  }

  /// \brief Tests the hypothesis of the V0 being a Lambda or of it being an antiLambda.
  /// \param posTrackExtra,negTrackExtra the V0's daughter tracks, cached once at the process function.
  /// \param lambdaHypothesis "true" tests the Lambda (proton+/pion-) hypothesis. "false" tests AntiLambda.
  template <typename TV0, typename TCollision, typename TTrack>
  bool passesLambdaLambdaBarHypothesis(TV0 const& v0, TCollision const& collision, TTrack const& posTrackExtra, TTrack const& negTrackExtra, bool lambdaHypothesis)
  {
    // Remaining topological cuts that were charge-dependent:
    // (there is no real gain in doing a looser version of these in the passesGenericV0Cuts function.
    //  The DCA check will be done anyways and is very unexpensive)
    // (even though they are high rejection, they demand a Lambda vs AntiLambda hypothesis, so they
    //  only appear here...)
    const float dcaProtonToPV = lambdaHypothesis ? std::abs(v0.dcapostopv()) : std::abs(v0.dcanegtopv());
    if (dcaProtonToPV < v0Selections.dcaProtonToPV)
      return false;
    v0SelCounter.fill();
    const float dcaPionToPV = lambdaHypothesis ? std::abs(v0.dcanegtopv()) : std::abs(v0.dcapostopv()); // Checks lambdaHypothesis twice, but compiler can handle it cleanly.
    if (dcaPionToPV < v0Selections.dcaPionToPV)
      return false;
    v0SelCounter.fill();

    // For the PID cuts to be properly applied while also keeping this function
    // general enough for Lambdas and AntiLambdas, we identify the roles of
    // proton-like and pion-like for the pos and neg tracks accordingly:
    auto const& protonTrack = lambdaHypothesis ? posTrackExtra : negTrackExtra;
    auto const& pionTrack = lambdaHypothesis ? negTrackExtra : posTrackExtra;

    ///// Expensive PID checks come last:
    // TPC PID
    if (std::fabs(protonTrack.tpcNSigmaPr()) > v0Selections.tpcPidNsigmaCut)
      return false;
    v0SelCounter.fill();
    if (std::fabs(pionTrack.tpcNSigmaPi()) > v0Selections.tpcPidNsigmaCut)
      return false;
    v0SelCounter.fill();

    // Only do TOF checks when actually using TOF subscriptions:
    // if (doprocessDataWithTOF) {
    if constexpr (requires { v0.tofNSigmaLaPr(); }) { // Compile-time check is better in hot-loop
      // TOF PID in DeltaT (if TOF is not available, then uses the track. If is available, uses it. In this sense, TOF is optional)
      // const bool posHasTOF = posTrackExtra.hasTOF(); // For the older version, which worked only for Lambdas
      const bool protonHasTOF = protonTrack.hasTOF(); // Should work even without PIDResponseTOF.h, as it is a TracksExtra property
      const bool pionHasTOF = pionTrack.hasTOF();

      // Proton-like track
      if (protonHasTOF && std::abs(lambdaHypothesis ? v0.posTOFDeltaTLaPr() : v0.negTOFDeltaTLaPr()) > v0Selections.maxDeltaTimeProton)
        return false;
      v0SelCounter.fill();
      // Pion-like track
      if (pionHasTOF && std::abs(lambdaHypothesis ? v0.negTOFDeltaTLaPi() : v0.posTOFDeltaTLaPi()) > v0Selections.maxDeltaTimePion)
        return false;
      v0SelCounter.fill();

      // TOF PID in NSigma (TODO: add asymmetric NSigma windows for purity tuning?)
      // Proton-like track (notice usage of tofNSigmaLaPr vs tofNSigmaALaPr)
      if (protonHasTOF && std::fabs(lambdaHypothesis ? v0.tofNSigmaLaPr() : v0.tofNSigmaALaPr()) > v0Selections.tofPidNsigmaCutLaPr)
        return false; // (No need to select which candidate is which with the lambdaHypothesis. Automatically done already!)
      v0SelCounter.fill();
      // Pion-like track
      if (pionHasTOF && std::fabs(lambdaHypothesis ? v0.tofNSigmaLaPi() : v0.tofNSigmaALaPi()) > v0Selections.tofPidNsigmaCutLaPi)
        return false;
      v0SelCounter.fill();

      // (CAUTION!) You cannot use the getter for raw data's PIDResponseTOF.h instead of LFStrangenessPIDTables.h (as below)
      // If you do use, TOF will just try to identify that track as a proton from the PV, instead of using the correct path
      // length from the V0s PV-DCA and the such! In other words, it is a naive estimator of TOF PID, because it does not
      // correct for the V0 mother's travel time and considers all tracks as if they came from the PV!
      // if (protonHasTOF && std::fabs(protonTrack.tofNSigmaPr()) > v0Selections.tofPidNsigmaCutLaPr) return false;
      // To properly use the LFStrangenessPIDTables version, you need to call o2-analysis-lf-strangenesstofpid too.
    } else {                                            // Should fill counters an equal number of times to advance indices
      v0SelCounter.fillUpTo(v0SelCounter.binValue + 4); // Fills the 4 times "v0SelCounter.fill()" would be called
    }

    // proper lifetime
    if (v0.distovertotmom(collision.posX(), collision.posY(), collision.posZ()) * o2::constants::physics::MassLambda0 > v0Selections.lambdaLifetimeCut)
      return false;
    v0SelCounter.fill();

    return true;
  }

  // Function to help distinguish ambiguous candidates (via Armenteros) that pass both
  // the lambdaHypothesis true (i.e., a Lambda) or false (i.e., an AntiLambda) checks
  // (This function is only called in about 1-3% of the Lambda-Like V0s which remain ambiguous after all other cuts)
  // int isCandidateArmenterosLambda(const float alpha, const float qt){
  //     // Remove K0s band
  //     if (std::abs(alpha) < v0Selections.armK0AlphaThreshold && qt < v0Selections.armK0QtThreshold) return kIsArmenterosK0;
  //     // std::abs(alpha) < 0.2 && qt < 0.1
  //     if (std::abs(alpha) < v0Selections.armMinAlpha) return kArmenterosAmbiguous;
  //     // std::abs(alpha) < 0.01f
  //     // Lambda selection
  //     if (alpha > 0) return kIsArmenterosLambda;
  //     else return kIsArmenterosAntiLambda;
  // }

  // TODO: another possible check that could be done (if not implemented already inside mLambda() getters)
  // template <typename TV0>
  // int isCandidateMassLambda(TV0 const& v0) {
  //     float m1 = v0.mLambda();      // proton=positive
  //     float m2 = v0.mAntiLambda();  // proton=negative
  //     float d = std::abs(m1 - mLambdaTrue) - std::abs(m2 - mLambdaTrue);
  //     if (d < 0.f) return +1;   // Lambda
  //     else return -1;   // AntiLambda
  // }

  /// \brief Clusters charged tracks into jets (FastJet, with optional background subtraction), fills the RingJets/RingLeadPs tables for this collision, and fills the jet-kinematics QA.
  template <typename TJetTracks>
  void jetsProcess(TJetTracks const& tracks, const int ringCollIdx, const float centrality, const float collisionPVz)
  {
    // Loop over reconstructed tracks:
    std::vector<fastjet::PseudoJet> fjParticles;
    int leadingParticleIdx = -1; // Initialized as -1, but could leave it unitialized as well. We reject any invalid events where this could pose a problem (e.g., pT<=0)
    float leadingParticlePt = 0;
    for (auto const& track : tracks) {
      jetTrackSelCounter.resetForNewTrack(); // reset bin counter for this candidate
      jetTrackSelCounter.fill();             // bin: "All track candidates"

      // Require that tracks pass selection criteria
      if (!isCandidateForChargedPseudojetAccepted(track))
        continue;

      // Constructing pseudojet candidates vector:
      // Using pion mass as hypothesis for track energy estimate (before PID, all particles treated as if with the same invariant mass)
      // (TODO: study the possibility of using identified PseudoJet candidates for this estimate)
      fastjet::PseudoJet candidate(track.px(), track.py(), track.pz(), track.energy(o2::constants::physics::MassPionCharged));
      fjParticles.emplace_back(candidate);

      // Calculating leading particle
      float pt = candidate.pt();
      if (pt > leadingParticlePt) {
        leadingParticlePt = pt;
        leadingParticleIdx = fjParticles.size() - 1;
      }
    }
    if (fjParticles.size() < 1)
      return;

    auto const& leadingParticle = fjParticles[leadingParticleIdx];
    if (leadingParticle.pt() > jetConfigurations.minLeadParticlePt) { // If not, leading particle is probably a bad proxy
      tableLeadParticles(ringCollIdx, leadingParticle.pt(), leadingParticle.eta(), leadingParticle.phi());
    }

    // Cluster particles with the configured algorithm:
    fastjet::JetDefinition jetDef(mapFJAlgorithm(jetConfigurations.jetAlgorithm), jetConfigurations.radiusJet, mapFJRecombScheme(jetConfigurations.jetRecombScheme));
    if (jetConfigurations.bkgSubtraction == kAreaBased) {
      fastjet::AreaDefinition areaDef(fastjet::active_area, fastjet::GhostedAreaSpec(jetConfigurations.ghostedAreaSpecRapidity));
      fastjet::ClusterSequenceArea clustSeq(fjParticles, jetDef, areaDef);                     // Attributes an area for each pseudojet in the list
      std::vector<fastjet::PseudoJet> jets = fastjet::sorted_by_pt(clustSeq.inclusive_jets()); // No minimum pt before background subtraction
      if (jets.empty())
        return;
      // Perpendicular cone area subtraction, not the traditional subtraction (TODO: include an option for traditional area subtraction)
      auto [rhoPerp, rhoMPerp] = jetutilities::estimateRhoPerpCone(fjParticles, jets[0], jetConfigurations.radiusJet); // This uses a geometric, pi*R^2 area, not exactly a ghost-based area!

      int selectedJets = 0;

      fastjet::PseudoJet leadingJetSub;
      float leadingJetPt = -1.f;
      // Storing the accepted subtracted jets in memory:
      // (the QA loop below uses them, and this is inexpensive enough to store)
      std::vector<fastjet::PseudoJet> subtractedJets;
      if (doJetKinematicsQA)
        subtractedJets.reserve(jets.size());
      for (const auto& jet : jets) {
        // Jet must be fully contained in the acceptance (0.9 for ITS+TPC barrel)
        const float jetEta = jet.eta();
        if (std::fabs(jetEta) > (0.9f - jetConfigurations.radiusJet)) {
          if (doJetKinematicsQA)
            histos.fill(HIST("JetKinematicsQA/hJetEtaOutOfAcceptance"), jetEta);
          continue;
        }

        auto jetForSub = jet;
        // Subtracts same background estimated for highest pt jet, but every jet might have a slightly different area
        // (TODO: check possible problems with OO and physics impacts of this particular cone method and choice of single background estimator based on leading jet)
        // (TODO: improve for Pb-Pb, specially central!)
        fastjet::PseudoJet jetMinusBkg = backgroundSub.doRhoAreaSub(jetForSub, rhoPerp, rhoMPerp);
        // Jet pt must be larger than threshold:
        if (jetMinusBkg.pt() < jetConfigurations.minJetPt)
          continue;
        selectedJets++;
        if (doJetKinematicsQA)
          subtractedJets.emplace_back(jetMinusBkg);

        tableJets(ringCollIdx,
                  jetMinusBkg.pt(),
                  jetMinusBkg.eta(), // Using eta instead of rapidity
                  jetMinusBkg.phi());
        // jetMinusBkg.constituents().size());

        // Finding the leading jet after subtraction (leading jet is NOT known a priori!):
        if (jetMinusBkg.pt() > leadingJetPt) {
          leadingJetPt = jetMinusBkg.pt();
          leadingJetSub = jetMinusBkg;
        }
      }
      histos.fill(HIST("hJetsPerEvent"), selectedJets);
      if (selectedJets == 0)
        return;
      histos.fill(HIST("hEventsWithJet"), 0.5);
      // Another version of this counter, which is already integrated in the Event Selection flow:
      if (doEventQA)
        fillEventSelectionQA(mBinHasRingJet, centrality); // hasRingJet passes

      if (doJetKinematicsQA) {
        histos.fill(HIST("JetKinematicsQA/h2dConstituentsPerJetVsCentrality"), leadingJetSub.constituents().size(), centrality);
        histos.fill(HIST("JetKinematicsQA/h2dConstituentsPerJetVsJetPt"), leadingJetSub.constituents().size(), leadingJetSub.pt());
        histos.fill(HIST("JetKinematicsQA/hLeadingJetPt"), leadingJetSub.pt());
        histos.fill(HIST("JetKinematicsQA/hLeadingJetEta"), leadingJetSub.eta());
        histos.fill(HIST("JetKinematicsQA/hLeadingJetPhi"), leadingJetSub.phi());

        // Now looping through the accepted subtracted jets to calculate the correlations:
        for (const auto& jetMinusBkg : subtractedJets) {
          float cosTheta = cosThetaJets(leadingJetSub, jetMinusBkg);
          float deltaPhi = RecoDecay::constrainAngle(leadingJetSub.phi() - jetMinusBkg.phi(), -o2::constants::math::PI);
          float deltaEta = leadingJetSub.eta() - jetMinusBkg.eta();
          float deltaR = std::sqrt(deltaPhi * deltaPhi + deltaEta * deltaEta);

          histos.fill(HIST("JetKinematicsQA/hCosThetaToLeadingJet"), cosTheta);
          histos.fill(HIST("JetKinematicsQA/hDeltaPhiToLeadingJet"), deltaPhi);
          histos.fill(HIST("JetKinematicsQA/hDeltaEtaToLeadingJet"), deltaEta);
          histos.fill(HIST("JetKinematicsQA/hDeltaRToLeadingJet"), deltaR);

          // 2D correlations:
          histos.fill(HIST("JetKinematicsQA/h2dJetsPerEventvsLeadJetPt"), selectedJets, leadingJetSub.pt());
          histos.fill(HIST("JetKinematicsQA/h2dJetsPerEventvsJetPt"), selectedJets, jetMinusBkg.pt());
          histos.fill(HIST("JetKinematicsQA/h2dCosThetaToLeadvsDeltaPhiToLead"), cosTheta, deltaPhi);
          histos.fill(HIST("JetKinematicsQA/h2dCosThetaToLeadvsDeltaEtaToLead"), cosTheta, deltaEta);
          histos.fill(HIST("JetKinematicsQA/h2dCosThetaToLeadvsDeltaRToLead"), cosTheta, deltaR);
          histos.fill(HIST("JetKinematicsQA/h2dDeltaPhiToLeadvsDeltaEtaToLead"), deltaPhi, deltaEta);

          histos.fill(HIST("JetKinematicsQA/h2dJetPtvsDeltaPhiToLead"), jetMinusBkg.pt(), deltaPhi);    // Can't really get the energy of the jet, just the pt to make this comparison
          histos.fill(HIST("JetKinematicsQA/h2dJetEnergyvsDeltaPhiToLead"), jetMinusBkg.E(), deltaPhi); // Just a different scale
          histos.fill(HIST("JetKinematicsQA/h2dJetEnergyvsCosThetaToLead"), jetMinusBkg.E(), cosTheta);

          histos.fill(HIST("JetKinematicsQA/h2dJetsPerEventvsDeltaPhiToLead"), selectedJets, deltaPhi);
          histos.fill(HIST("JetKinematicsQA/h2dJetsPerEventvsDeltaEtaToLead"), selectedJets, deltaEta);
          histos.fill(HIST("JetKinematicsQA/h2dJetsPerEventvsCosThetaToLead"), selectedJets, cosTheta);

          // Collision PVz:
          histos.fill(HIST("JetKinematicsQA/h2dJetEtaVsPVz"), jetMinusBkg.eta(), collisionPVz);
          histos.fill(HIST("JetKinematicsQA/h2dJetPhiVsPVz"), jetMinusBkg.phi(), collisionPVz);
        }
        // Leading particle comparisons:
        histos.fill(HIST("LeadingParticleQA/hLeadingParticlePt"), leadingParticle.pt());
        histos.fill(HIST("LeadingParticleQA/hLeadingParticleEta"), leadingParticle.eta());
        histos.fill(HIST("LeadingParticleQA/hLeadingParticlePhi"), leadingParticle.phi());

        float deltaPhiParticleToJet = RecoDecay::constrainAngle(leadingJetSub.phi() - leadingParticle.phi(), -o2::constants::math::PI);
        float deltaEtaParticleToJet = leadingJetSub.eta() - leadingParticle.eta();
        float cosThetaParticleToJet = cosThetaJets(leadingJetSub, leadingParticle); // Takes advantage of the fact that this leading particle is a PseudoJet object

        histos.fill(HIST("LeadingParticleQA/hCosThetaLeadParticleToJet"), cosThetaParticleToJet);
        histos.fill(HIST("LeadingParticleQA/hDeltaPhiLeadParticleToJet"), deltaPhiParticleToJet);
        histos.fill(HIST("LeadingParticleQA/hDeltaEtaToLeadParticleToJet"), deltaEtaParticleToJet);

        histos.fill(HIST("LeadingParticleQA/h2dDeltaPhiParticleToLeadvsDeltaEtaParticleToLead"), deltaPhiParticleToJet, deltaEtaParticleToJet);

        histos.fill(HIST("LeadingParticleQA/h2dJetsPerEventvsDeltaPhiParticleToLead"), selectedJets, deltaPhiParticleToJet);
        histos.fill(HIST("LeadingParticleQA/h2dJetsPerEventvsDeltaEtaParticleToLead"), selectedJets, deltaEtaParticleToJet);
        histos.fill(HIST("LeadingParticleQA/h2dJetsPerEventvsCosThetaParticleToLead"), selectedJets, cosThetaParticleToJet);

        histos.fill(HIST("LeadingParticleQA/h2dJetsPerEventvsLeadParticlePt"), selectedJets, leadingParticle.pt());
        histos.fill(HIST("LeadingParticleQA/h2dLeadJetPtvsLeadParticlePt"), leadingJetSub.pt(), leadingParticle.pt());

        histos.fill(HIST("LeadingParticleQA/h2dLeadJetPtvsCosThetaParticleToLead"), leadingJetSub.pt(), cosThetaParticleToJet);
        histos.fill(HIST("LeadingParticleQA/h2dLeadParticlePtvsCosThetaParticleToLead"), leadingParticle.pt(), cosThetaParticleToJet);

        histos.fill(HIST("LeadingParticleQA/h2dLeadJetPtvsDeltaPhiParticleToLead"), leadingJetSub.pt(), deltaPhiParticleToJet); // To see if there is any backgound in phi due to soft jets (or soft particles below)
        histos.fill(HIST("LeadingParticleQA/h2dLeadParticlePtvsDeltaPhiParticleToLead"), leadingParticle.pt(), deltaPhiParticleToJet);

        // Collision PVz -- Leading Particle:
        histos.fill(HIST("LeadingParticleQA/h2dLeadPEtaVsPVz"), leadingParticle.eta(), collisionPVz);
        histos.fill(HIST("LeadingParticleQA/h2dLeadPPhiVsPVz"), leadingParticle.phi(), collisionPVz);
      }
    } else { // Otherwise, simple jet clustering (TODO: this is the fall back for kConstituentBased while not implemented)
      fastjet::ClusterSequence clustSeq(fjParticles, jetDef);
      // Jet pt must be larger than threshold:
      std::vector<fastjet::PseudoJet> jets = fastjet::sorted_by_pt(clustSeq.inclusive_jets(jetConfigurations.minJetPt));

      const int jetsInEvent = jets.size();
      histos.fill(HIST("hJetsPerEvent"), jetsInEvent); // Fills even in empty events, as this is a useful number to know!

      if (jetsInEvent == 0)
        return;
      histos.fill(HIST("hEventsWithJet"), 0.5);
      // Another version of this counter, which is already integrated in the Event Selection flow:
      if (doEventQA)
        fillEventSelectionQA(mBinHasRingJet, centrality); // hasRingJet passes

      const auto& leadingJet = jets[0];
      for (const auto& jet : jets) {
        // Jet must be fully contained in the acceptance (0.9 for ITS+TPC barrel)
        const float jetEta = jet.eta();
        if (std::fabs(jetEta) > (0.9f - jetConfigurations.radiusJet)) {
          if (doJetKinematicsQA) {
            // QA before the acceptance cut:
            const float deltaPhiOut = RecoDecay::constrainAngle(leadingJet.phi() - jet.phi(), -o2::constants::math::PI);
            const float deltaEtaOut = leadingJet.eta() - jetEta;
            histos.fill(HIST("JetKinematicsQA/hJetEtaOutOfAcceptance"), jetEta);
            histos.fill(HIST("JetKinematicsQA/hDeltaEtaToLeadingJetOutOfAcceptance"), deltaEtaOut);
            histos.fill(HIST("JetKinematicsQA/hDeltaRToLeadingJetOutOfAcceptance"), std::sqrt(deltaPhiOut * deltaPhiOut + deltaEtaOut * deltaEtaOut));
          }
          continue;
        }

        tableJets(ringCollIdx,
                  jet.pt(),
                  jetEta, // Using eta instead of rapidity
                  jet.phi());
        // jet.constituents().size()); // Currently removed from datamodel.
        // Other variables can better reveal jet quenching and help identify good selection criteria for quenched jets proxies

        if (doJetKinematicsQA) {
          histos.fill(HIST("JetKinematicsQA/hJetPt"), jet.pt());
          histos.fill(HIST("JetKinematicsQA/hJetEta"), jetEta);
          histos.fill(HIST("JetKinematicsQA/hJetPhi"), jet.phi());
          histos.fill(HIST("JetKinematicsQA/h2dJetEtaVsJetPhi"), jetEta, jet.phi());

          // Calculate angle to leading jet:
          float cosTheta = cosThetaJets(leadingJet, jet);

          // Calculate angular separation in projected angles:
          float deltaPhi = RecoDecay::constrainAngle(leadingJet.phi() - jet.phi(), -o2::constants::math::PI);
          float deltaEta = leadingJet.eta() - jetEta;
          float deltaR = std::sqrt(deltaPhi * deltaPhi + deltaEta * deltaEta); // 2D angular distance in the eta-phi plane

          histos.fill(HIST("JetKinematicsQA/hCosThetaToLeadingJet"), cosTheta); // Measuring the cosine, not angle, because it is faster!
          histos.fill(HIST("JetKinematicsQA/hDeltaPhiToLeadingJet"), deltaPhi);
          histos.fill(HIST("JetKinematicsQA/hDeltaEtaToLeadingJet"), deltaEta);
          histos.fill(HIST("JetKinematicsQA/hDeltaRToLeadingJet"), deltaR);

          // 2D correlations:
          histos.fill(HIST("JetKinematicsQA/h2dJetsPerEventvsLeadJetPt"), jetsInEvent, leadingJet.pt());
          histos.fill(HIST("JetKinematicsQA/h2dJetsPerEventvsJetPt"), jetsInEvent, jet.pt());
          histos.fill(HIST("JetKinematicsQA/h2dCosThetaToLeadvsDeltaPhiToLead"), cosTheta, deltaPhi);
          histos.fill(HIST("JetKinematicsQA/h2dCosThetaToLeadvsDeltaEtaToLead"), cosTheta, deltaEta);
          histos.fill(HIST("JetKinematicsQA/h2dCosThetaToLeadvsDeltaRToLead"), cosTheta, deltaR);
          histos.fill(HIST("JetKinematicsQA/h2dDeltaPhiToLeadvsDeltaEtaToLead"), deltaPhi, deltaEta);

          histos.fill(HIST("JetKinematicsQA/h2dJetPtvsDeltaPhiToLead"), jet.pt(), deltaPhi);    // Can't really get the energy of the jet, just the pt to make this comparison
          histos.fill(HIST("JetKinematicsQA/h2dJetEnergyvsDeltaPhiToLead"), jet.E(), deltaPhi); // Just a different scale
          histos.fill(HIST("JetKinematicsQA/h2dJetEnergyvsCosThetaToLead"), jet.E(), cosTheta);

          histos.fill(HIST("JetKinematicsQA/h2dJetsPerEventvsDeltaPhiToLead"), jetsInEvent, deltaPhi);
          histos.fill(HIST("JetKinematicsQA/h2dJetsPerEventvsDeltaEtaToLead"), jetsInEvent, deltaEta);
          histos.fill(HIST("JetKinematicsQA/h2dJetsPerEventvsCosThetaToLead"), jetsInEvent, cosTheta);

          histos.fill(HIST("JetKinematicsQA/h2dConstituentsPerJetVsCentrality"), jet.constituents().size(), centrality);
          histos.fill(HIST("JetKinematicsQA/h2dConstituentsPerJetVsJetPt"), jet.constituents().size(), jet.pt());

          // Collision PVz:
          histos.fill(HIST("JetKinematicsQA/h2dJetEtaVsPVz"), jet.eta(), collisionPVz);
          histos.fill(HIST("JetKinematicsQA/h2dJetPhiVsPVz"), jet.phi(), collisionPVz);
        }
      }
      if (doJetKinematicsQA) { // Fills even when the leading jet is outside of the (0.9f - jetConfigurations.radiusJet) eta window. Fills at least for the leading jet.
        histos.fill(HIST("JetKinematicsQA/h2dConstituentsPerJetVsCentrality"), leadingJet.constituents().size(), centrality);
        histos.fill(HIST("JetKinematicsQA/h2dConstituentsPerJetVsJetPt"), leadingJet.constituents().size(), leadingJet.pt());
        histos.fill(HIST("JetKinematicsQA/hLeadingJetPt"), leadingJet.pt());
        histos.fill(HIST("JetKinematicsQA/hLeadingJetEta"), leadingJet.eta());
        histos.fill(HIST("JetKinematicsQA/hLeadingJetPhi"), leadingJet.phi());

        // Leading particle comparisons:
        histos.fill(HIST("LeadingParticleQA/hLeadingParticlePt"), leadingParticle.pt());
        histos.fill(HIST("LeadingParticleQA/hLeadingParticleEta"), leadingParticle.eta());
        histos.fill(HIST("LeadingParticleQA/hLeadingParticlePhi"), leadingParticle.phi());

        double deltaPhiParticleToJet = RecoDecay::constrainAngle(leadingJet.phi() - leadingParticle.phi(), -o2::constants::math::PI);
        double deltaEtaParticleToJet = leadingJet.eta() - leadingParticle.eta();
        double cosThetaParticleToJet = cosThetaJets(leadingJet, leadingParticle); // Takes advantage of the fact that this leading particle is a PseudoJet object

        histos.fill(HIST("LeadingParticleQA/hCosThetaLeadParticleToJet"), cosThetaParticleToJet);
        histos.fill(HIST("LeadingParticleQA/hDeltaPhiLeadParticleToJet"), deltaPhiParticleToJet);
        histos.fill(HIST("LeadingParticleQA/hDeltaEtaToLeadParticleToJet"), deltaEtaParticleToJet);

        histos.fill(HIST("LeadingParticleQA/h2dDeltaPhiParticleToLeadvsDeltaEtaParticleToLead"), deltaPhiParticleToJet, deltaEtaParticleToJet);

        histos.fill(HIST("LeadingParticleQA/h2dJetsPerEventvsDeltaPhiParticleToLead"), jetsInEvent, deltaPhiParticleToJet);
        histos.fill(HIST("LeadingParticleQA/h2dJetsPerEventvsDeltaEtaParticleToLead"), jetsInEvent, deltaEtaParticleToJet);
        histos.fill(HIST("LeadingParticleQA/h2dJetsPerEventvsCosThetaParticleToLead"), jetsInEvent, cosThetaParticleToJet);

        histos.fill(HIST("LeadingParticleQA/h2dJetsPerEventvsLeadParticlePt"), jetsInEvent, leadingParticle.pt());
        histos.fill(HIST("LeadingParticleQA/h2dLeadJetPtvsLeadParticlePt"), leadingJet.pt(), leadingParticle.pt());

        histos.fill(HIST("LeadingParticleQA/h2dLeadJetPtvsCosThetaParticleToLead"), leadingJet.pt(), cosThetaParticleToJet);
        histos.fill(HIST("LeadingParticleQA/h2dLeadParticlePtvsCosThetaParticleToLead"), leadingParticle.pt(), cosThetaParticleToJet);

        histos.fill(HIST("LeadingParticleQA/h2dLeadJetPtvsDeltaPhiParticleToLead"), leadingJet.pt(), deltaPhiParticleToJet); // To see if there is any backgound in phi due to soft jets (or soft particles below)
        histos.fill(HIST("LeadingParticleQA/h2dLeadParticlePtvsDeltaPhiParticleToLead"), leadingParticle.pt(), deltaPhiParticleToJet);

        // Collision PVz -- Leading Particle:
        histos.fill(HIST("LeadingParticleQA/h2dLeadPEtaVsPVz"), leadingParticle.eta(), collisionPVz);
        histos.fill(HIST("LeadingParticleQA/h2dLeadPPhiVsPVz"), leadingParticle.phi(), collisionPVz);
      }
    }
  }

  /// \brief Main process function: applies event selection, fills the RingCollisions table, calls jetsProcess(), then tests every V0 against the Lambda/AntiLambda hypotheses and fills RingLaV0s.
  /// \note  No longer use a separate JetTracks joined table -- it was mostly a subset of DauTracks + TracksIU (which was not used)
  template <typename TCollision, typename TV0Candidates, typename TDaughterTracks>
  void dataProcess(TCollision const& collision, TV0Candidates const& V0s, TDaughterTracks const& V0DauTracks, aod::BCsWithTimestamps const& bcs)
  {
    float centrality = getCentrality(collision); // Strictly for QA. We save other types of centrality estimators in the derived data!

    bool validV0AlreadyFound = false;

    histos.fill(HIST("hEventSelection"), 0. /* all collisions */);
    if (doEventQA)
      histos.fill(HIST("hEventSelectionVsCentrality"), 0. /* all collisions */, centrality);

    auto bc = bcs.iteratorAt(collision.bcId());

    // Initialize interactionRate with a sentinel value. It will be stored in the derived data afterwards:
    // (We pass this by reference and update it inside isEventAccepted after all less expensive checks were already done)
    double interactionRate = -1.0;
    if (!isEventAccepted(collision, bc, centrality, interactionRate, doEventQA))
      return; // Uses return instead of continue, as there is no explicit loop here

    if (doEventQA)
      fillCentralityProperties(collision, centrality);
    if (v0Selections.rejectTPCsectorBoundary)
      initCCDB(bc); // Substituted call from collision to bc for raw data

    // If the event passed but skipped the Pb-Pb block (e.g. it was a pp event), fetch the rate before saving in the datamodel:
    if (interactionRate < 0)
      interactionRate = rateFetcher.fetch(ccdb.service, bc.timestamp(), bc.runNumber(), irSource) * 1.e-3;

    const float collisionPVz = collision.posZ();

    tableCollisions(collision.centFT0M(),
                    collision.centFT0C(),
                    collision.centFV0A(),
                    collisionPVz,
                    interactionRate);

    // Get the derived collision row index for this event:
    const int ringCollIdx = tableCollisions.lastIndex();

    jetsProcess(V0DauTracks, ringCollIdx, centrality, collisionPVz); // V0DauTracks takes the place of jetTracks now

    // Counting particles per event:
    uint16_t nLambdas = 0;
    uint16_t nAntiLambdas = 0;
    uint16_t nNonAmbiguous = 0;
    uint16_t nAmbiguous = 0;
    for (auto const& v0 : V0s) {
      v0SelCounter.resetForNewV0(v0.mLambda(), v0.mAntiLambda());
      v0SelCounter.fill(); // Fill for all v0 candidates
      if (doArmenterosQA)
        histos.fill(HIST("GeneralQA/h2dArmenterosAll"), v0.alpha(), v0.qtarm()); // fill AP plot for all V0s

      // Daughter tracks cached once per candidate (needed by both hypothesis tests, by the QA and by the table fill)
      const auto posTrackExtra = v0.template posTrack_as<DauTracks>();
      const auto negTrackExtra = v0.template negTrack_as<DauTracks>();

      if (!passesGenericV0Cuts(v0, posTrackExtra, negTrackExtra))
        continue;

      if (doArmenterosQA)
        histos.fill(HIST("GeneralQA/h2dArmenterosKinematicSelected"), v0.alpha(), v0.qtarm());

      // Else, just continue the loop:
      bool isLambda = false;
      bool isAntiLambda = false;
      if (analyseLambda)
        isLambda = passesLambdaLambdaBarHypothesis(v0, collision, posTrackExtra, negTrackExtra, true);
      if (analyseAntiLambda) {
        if (analyseLambda)                           // We only need to advance when the Lambda hypothesis had an early exit on the counters
          v0SelCounter.advanceTo(lambdaHypoEnd + 1); // sync to bin 43 (x=42 means bin 43, the first #bar{#Lambda} bin)
        isAntiLambda = passesLambdaLambdaBarHypothesis(v0, collision, posTrackExtra, negTrackExtra, false);
      }

      if (!isLambda && !isAntiLambda)
        continue; // Candidate is not considered to be Lambda-like

      if (isLambda)
        nLambdas++;
      if (isAntiLambda)
        nAntiLambdas++;

      if (doArmenterosQA)
        histos.fill(HIST("GeneralQA/h2dArmenterosFullSelected"), v0.alpha(), v0.qtarm()); // cross-check
      if (isLambda && !isAntiLambda)
        histos.fill(HIST("GeneralQA/h2dArmenterosFullSelectedLambda"), v0.alpha(), v0.qtarm());
      if (!isLambda && isAntiLambda)
        histos.fill(HIST("GeneralQA/h2dArmenterosFullSelectedAntiLambda"), v0.alpha(), v0.qtarm());

      // XOR check:
      if (isLambda ^ isAntiLambda) {
        histos.fill(HIST("GeneralQA/h2dArmenterosFullSelectedNonAmbiguous"), v0.alpha(), v0.qtarm());
        nNonAmbiguous++;
      }

      // int lambdaIdx = -1; // No need to pass armenteros
      if (isLambda && isAntiLambda) {
        nAmbiguous++;
        // histos.fill(HIST("hAmbiguousLambdaCandidates"), 0);
        if (doArmenterosQA)
          histos.fill(HIST("GeneralQA/h2dArmenterosFullSelectedAmbiguous"), v0.alpha(), v0.qtarm()); // To know the discerning power of Armenteros in an Ambiguous Lambda vs AntiLambda case

        // Armenteros cut is not worth it! From QA histograms, only about 0.05% of ambiguous candidates are in the regions probable to be Lamda/AntiLambdas!
        // The statistics gain is not worth it.
        // // Third and final check to distinguish between Lambda and AntiLambda ambiguous v0s:
        // // (This check is only performed to recycle AMBIGUOUS candidates! Not a hard cut on all candidates!)
        // lambdaIdx = isCandidateArmenterosLambda(v0.alpha(), v0.qtarm());
      }
      // if (lambdaIdx == kIsArmenterosK0) continue; // Should just skip this step then!

      // // Extra competing mass rejection of Lambdas // (TODO: test competing mass cuts and implement it here)
      // v0.mLambda()

      // Bookkeeping for the candidates that passed eveything until the ambiguity check:
      if (isLambda) {                              // Go back to Lambda bin to fill it as well:
        v0SelCounter.advanceTo(lambdaHypoEnd - 1); // Bin 41: Ambiguous Lambda rejection
        v0SelCounter.fill();
      }
      if (isAntiLambda) {
        v0SelCounter.advanceTo(antiLambdaHypoEnd - 1); // Bin 52: Ambiguous antiLambda rejection
        v0SelCounter.fill();
      }

      // Removing ambiguous Lambda candidates for final storage, AFTER some QAing:
      if (isLambda && isAntiLambda)
        continue;

      // Updating selection counters after ambiguous candidate rejection:
      if (isLambda) {
        v0SelCounter.advanceTo(lambdaHypoEnd); // Bin 42: Final accepted Lambda V0s
        v0SelCounter.fill();
      } else {                                     // i.e., isAntiLambda
        v0SelCounter.advanceTo(antiLambdaHypoEnd); // Bin 53: Final accepted anti-Lambda V0s
        v0SelCounter.fill();
      }

      // Saving the Lambdas into a derived data column:
      auto const v0pt = v0.pt();
      tableV0s(ringCollIdx,
               v0pt, v0.eta(), v0.phi(), // Using eta instead of rapidity
               isLambda,                 // 0: antiLambda, 1: Lambda. No ambiguous candidates (isLambda && isAntiLambda) are stored
               isLambda ? v0.mLambda() : v0.mAntiLambda(),
               v0.positivept(), v0.positiveeta(), v0.positivephi(),
               v0.negativept(), v0.negativeeta(), v0.negativephi(),
               packNSigma(isLambda ? posTrackExtra.tpcNSigmaPr() : negTrackExtra.tpcNSigmaPr()), // Proton-like track, packed into int16_t
               packNSigma(isLambda ? negTrackExtra.tpcNSigmaPi() : posTrackExtra.tpcNSigmaPi()), // Pion-like track
               v0.v0cosPA(), v0.v0radius(), v0.dcaV0daughters(), v0.dcapostopv(), v0.dcanegtopv());

      // Perform extensive QAs for non-ambiguous Lambda/antiLambda candidates only:
      if (doEventQA && !validV0AlreadyFound)
        fillEventSelectionQA(mBinHasRingV0, centrality); // hasRingV0 passes
      validV0AlreadyFound = true;

      if (doV0KinematicQA) {
        // Cache kinematics once
        const float v0y = v0.yLambda();
        const float v0phi = v0.phi();
        const float mLambda = v0.mLambda();
        const float mAntiLambda = v0.mAntiLambda();
        if (analyseLambda && isLambda) {
          // --- Basic kinematics ---
          histos.fill(HIST("V0KinematicQA/Lambda/hPt"), v0pt);
          histos.fill(HIST("V0KinematicQA/Lambda/hY"), v0y);
          histos.fill(HIST("V0KinematicQA/Lambda/hPhi"), v0phi);
          // --- Mass correlations ---
          histos.fill(HIST("V0KinematicQA/Lambda/hMassVsPt"), v0pt, mLambda);
          histos.fill(HIST("V0KinematicQA/Lambda/hMassVsY"), v0y, mLambda);
          histos.fill(HIST("V0KinematicQA/Lambda/hMassVsPhi"), v0phi, mLambda);
          // --- Kinematic correlations ---
          histos.fill(HIST("V0KinematicQA/Lambda/hYVsPt"), v0pt, v0y);
          histos.fill(HIST("V0KinematicQA/Lambda/hPhiVsPt"), v0pt, v0phi);
        }
        if (analyseAntiLambda && isAntiLambda) {
          // --- Basic kinematics ---
          histos.fill(HIST("V0KinematicQA/AntiLambda/hPt"), v0pt);
          histos.fill(HIST("V0KinematicQA/AntiLambda/hY"), v0y);
          histos.fill(HIST("V0KinematicQA/AntiLambda/hPhi"), v0phi);
          // --- Mass correlations ---
          histos.fill(HIST("V0KinematicQA/AntiLambda/hMassVsPt"), v0pt, mAntiLambda);
          histos.fill(HIST("V0KinematicQA/AntiLambda/hMassVsY"), v0y, mAntiLambda);
          histos.fill(HIST("V0KinematicQA/AntiLambda/hMassVsPhi"), v0phi, mAntiLambda);
          // --- Kinematic correlations ---
          histos.fill(HIST("V0KinematicQA/AntiLambda/hYVsPt"), v0pt, v0y);
          histos.fill(HIST("V0KinematicQA/AntiLambda/hPhiVsPt"), v0pt, v0phi);
        }
      }

      // Invariant mass spectra:
      if (analyseLambda && isLambda) {
        histos.fill(HIST("hMassLambda"), v0.mLambda());
        histos.fill(HIST("Lambda/h3dMassLambda"), centrality, v0pt, v0.mLambda());
      }
      if (analyseAntiLambda && isAntiLambda) {
        histos.fill(HIST("hMassAntiLambda"), v0.mAntiLambda());
        histos.fill(HIST("AntiLambda/h3dMassAntiLambda"), centrality, v0pt, v0.mAntiLambda());
      }

      if (doTopoQA) {
        histos.fill(HIST("V0KinematicQA/hPosDCAToPV"), v0.dcapostopv());
        histos.fill(HIST("V0KinematicQA/hNegDCAToPV"), v0.dcanegtopv());
        histos.fill(HIST("V0KinematicQA/hDCADaughters"), v0.dcaV0daughters());
        histos.fill(HIST("V0KinematicQA/hPointingAngle"), std::acos(v0.v0cosPA()));
        histos.fill(HIST("V0KinematicQA/hV0Radius"), v0.v0radius());
        histos.fill(HIST("V0KinematicQA/h2dPositiveITSvsTPCpts"), posTrackExtra.tpcNClsCrossedRows(), posTrackExtra.itsNCls());
        histos.fill(HIST("V0KinematicQA/h2dNegativeITSvsTPCpts"), negTrackExtra.tpcNClsCrossedRows(), negTrackExtra.itsNCls());
        histos.fill(HIST("V0KinematicQA/h2dPositivePtVsPhi"), v0.positivept(), computePhiMod(v0.positivephi(), 1));
        histos.fill(HIST("V0KinematicQA/h2dNegativePtVsPhi"), v0.negativept(), computePhiMod(v0.negativephi(), -1));
        if (analyseLambda && isLambda) {
          histos.fill(HIST("Lambda/hPosDCAToPV"), v0.dcapostopv());
          histos.fill(HIST("Lambda/hNegDCAToPV"), v0.dcanegtopv());
          histos.fill(HIST("Lambda/hDCADaughters"), v0.dcaV0daughters());
          histos.fill(HIST("Lambda/hPointingAngle"), std::acos(v0.v0cosPA()));
          histos.fill(HIST("Lambda/hV0Radius"), v0.v0radius());
          histos.fill(HIST("Lambda/h2dPositiveITSvsTPCpts"), posTrackExtra.tpcNClsCrossedRows(), posTrackExtra.itsNCls());
          histos.fill(HIST("Lambda/h2dNegativeITSvsTPCpts"), negTrackExtra.tpcNClsCrossedRows(), negTrackExtra.itsNCls());
          histos.fill(HIST("Lambda/h2dPositivePtVsPhi"), v0.positivept(), computePhiMod(v0.positivephi(), 1));
          histos.fill(HIST("Lambda/h2dNegativePtVsPhi"), v0.negativept(), computePhiMod(v0.negativephi(), -1));
          if (doTPCQA) {
            histos.fill(HIST("Lambda/h3dPosNsigmaTPC"), centrality, v0pt, posTrackExtra.tpcNSigmaPr());
            histos.fill(HIST("Lambda/h3dNegNsigmaTPC"), centrality, v0pt, negTrackExtra.tpcNSigmaPi());
            histos.fill(HIST("Lambda/h3dPosTPCsignal"), centrality, v0pt, posTrackExtra.tpcSignal());
            histos.fill(HIST("Lambda/h3dNegTPCsignal"), centrality, v0pt, negTrackExtra.tpcSignal());
            histos.fill(HIST("Lambda/h3dPosNsigmaTPCvsTrackPtot"), centrality, v0.pfracpos() * v0.p(), posTrackExtra.tpcNSigmaPr());
            histos.fill(HIST("Lambda/h3dNegNsigmaTPCvsTrackPtot"), centrality, v0.pfracneg() * v0.p(), negTrackExtra.tpcNSigmaPi());
            histos.fill(HIST("Lambda/h3dPosTPCsignalVsTrackPtot"), centrality, v0.pfracpos() * v0.p(), posTrackExtra.tpcSignal());
            histos.fill(HIST("Lambda/h3dNegTPCsignalVsTrackPtot"), centrality, v0.pfracneg() * v0.p(), negTrackExtra.tpcSignal());
            histos.fill(HIST("Lambda/h3dPosNsigmaTPCvsTrackPt"), centrality, v0.positivept(), posTrackExtra.tpcNSigmaPr());
            histos.fill(HIST("Lambda/h3dNegNsigmaTPCvsTrackPt"), centrality, v0.negativept(), negTrackExtra.tpcNSigmaPi());
            histos.fill(HIST("Lambda/h3dPosTPCsignalVsTrackPt"), centrality, v0.positivept(), posTrackExtra.tpcSignal());
            histos.fill(HIST("Lambda/h3dNegTPCsignalVsTrackPt"), centrality, v0.negativept(), negTrackExtra.tpcSignal());
          }
          if constexpr (requires { v0.tofNSigmaLaPr(); }) {
            if (doTOFQA) {
              histos.fill(HIST("Lambda/h3dPosNsigmaTOF"), centrality, v0pt, v0.tofNSigmaLaPr());
              histos.fill(HIST("Lambda/h3dNegNsigmaTOF"), centrality, v0pt, v0.tofNSigmaLaPi());
              histos.fill(HIST("Lambda/h3dPosTOFdeltaT"), centrality, v0pt, v0.posTOFDeltaTLaPr());
              histos.fill(HIST("Lambda/h3dNegTOFdeltaT"), centrality, v0pt, v0.negTOFDeltaTLaPi());
              histos.fill(HIST("Lambda/h3dPosNsigmaTOFvsTrackPtot"), centrality, v0.pfracpos() * v0.p(), v0.tofNSigmaLaPr());
              histos.fill(HIST("Lambda/h3dNegNsigmaTOFvsTrackPtot"), centrality, v0.pfracneg() * v0.p(), v0.tofNSigmaLaPi());
              histos.fill(HIST("Lambda/h3dPosTOFdeltaTvsTrackPtot"), centrality, v0.pfracpos() * v0.p(), v0.posTOFDeltaTLaPr());
              histos.fill(HIST("Lambda/h3dNegTOFdeltaTvsTrackPtot"), centrality, v0.pfracneg() * v0.p(), v0.negTOFDeltaTLaPi());
              histos.fill(HIST("Lambda/h3dPosNsigmaTOFvsTrackPt"), centrality, v0.positivept(), v0.tofNSigmaLaPr());
              histos.fill(HIST("Lambda/h3dNegNsigmaTOFvsTrackPt"), centrality, v0.negativept(), v0.tofNSigmaLaPi());
              histos.fill(HIST("Lambda/h3dPosTOFdeltaTvsTrackPt"), centrality, v0.positivept(), v0.posTOFDeltaTLaPr());
              histos.fill(HIST("Lambda/h3dNegTOFdeltaTvsTrackPt"), centrality, v0.negativept(), v0.negTOFDeltaTLaPi());
            }
          }
        }
        if (analyseAntiLambda && isAntiLambda) {
          histos.fill(HIST("AntiLambda/hPosDCAToPV"), v0.dcapostopv());
          histos.fill(HIST("AntiLambda/hNegDCAToPV"), v0.dcanegtopv());
          histos.fill(HIST("AntiLambda/hDCADaughters"), v0.dcaV0daughters());
          histos.fill(HIST("AntiLambda/hPointingAngle"), std::acos(v0.v0cosPA()));
          histos.fill(HIST("AntiLambda/hV0Radius"), v0.v0radius());
          histos.fill(HIST("AntiLambda/h2dPositiveITSvsTPCpts"), posTrackExtra.tpcNClsCrossedRows(), posTrackExtra.itsNCls());
          histos.fill(HIST("AntiLambda/h2dNegativeITSvsTPCpts"), negTrackExtra.tpcNClsCrossedRows(), negTrackExtra.itsNCls());
          histos.fill(HIST("AntiLambda/h2dPositivePtVsPhi"), v0.positivept(), computePhiMod(v0.positivephi(), 1));
          histos.fill(HIST("AntiLambda/h2dNegativePtVsPhi"), v0.negativept(), computePhiMod(v0.negativephi(), -1));
          if (doTPCQA) {
            histos.fill(HIST("AntiLambda/h3dPosNsigmaTPC"), centrality, v0pt, posTrackExtra.tpcNSigmaPi());
            histos.fill(HIST("AntiLambda/h3dNegNsigmaTPC"), centrality, v0pt, negTrackExtra.tpcNSigmaPr());
            histos.fill(HIST("AntiLambda/h3dPosTPCsignal"), centrality, v0pt, posTrackExtra.tpcSignal());
            histos.fill(HIST("AntiLambda/h3dNegTPCsignal"), centrality, v0pt, negTrackExtra.tpcSignal());
            histos.fill(HIST("AntiLambda/h3dPosNsigmaTPCvsTrackPtot"), centrality, v0.pfracpos() * v0.p(), posTrackExtra.tpcNSigmaPi());
            histos.fill(HIST("AntiLambda/h3dNegNsigmaTPCvsTrackPtot"), centrality, v0.pfracneg() * v0.p(), negTrackExtra.tpcNSigmaPr());
            histos.fill(HIST("AntiLambda/h3dPosTPCsignalVsTrackPtot"), centrality, v0.pfracpos() * v0.p(), posTrackExtra.tpcSignal());
            histos.fill(HIST("AntiLambda/h3dNegTPCsignalVsTrackPtot"), centrality, v0.pfracneg() * v0.p(), negTrackExtra.tpcSignal());
            histos.fill(HIST("AntiLambda/h3dPosNsigmaTPCvsTrackPt"), centrality, v0.positivept(), posTrackExtra.tpcNSigmaPi());
            histos.fill(HIST("AntiLambda/h3dNegNsigmaTPCvsTrackPt"), centrality, v0.negativept(), negTrackExtra.tpcNSigmaPr());
            histos.fill(HIST("AntiLambda/h3dPosTPCsignalVsTrackPt"), centrality, v0.positivept(), posTrackExtra.tpcSignal());
            histos.fill(HIST("AntiLambda/h3dNegTPCsignalVsTrackPt"), centrality, v0.negativept(), negTrackExtra.tpcSignal());
          }
          if constexpr (requires { v0.tofNSigmaLaPr(); }) {
            if (doTOFQA) {
              histos.fill(HIST("AntiLambda/h3dPosNsigmaTOF"), centrality, v0pt, v0.tofNSigmaALaPi());
              histos.fill(HIST("AntiLambda/h3dNegNsigmaTOF"), centrality, v0pt, v0.tofNSigmaALaPr());
              histos.fill(HIST("AntiLambda/h3dPosTOFdeltaT"), centrality, v0pt, v0.posTOFDeltaTLaPi());
              histos.fill(HIST("AntiLambda/h3dNegTOFdeltaT"), centrality, v0pt, v0.negTOFDeltaTLaPr());
              histos.fill(HIST("AntiLambda/h3dPosNsigmaTOFvsTrackPtot"), centrality, v0.pfracpos() * v0.p(), v0.tofNSigmaALaPi());
              histos.fill(HIST("AntiLambda/h3dNegNsigmaTOFvsTrackPtot"), centrality, v0.pfracneg() * v0.p(), v0.tofNSigmaALaPr());
              histos.fill(HIST("AntiLambda/h3dPosTOFdeltaTvsTrackPtot"), centrality, v0.pfracpos() * v0.p(), v0.posTOFDeltaTLaPi());
              histos.fill(HIST("AntiLambda/h3dNegTOFdeltaTvsTrackPtot"), centrality, v0.pfracneg() * v0.p(), v0.negTOFDeltaTLaPr());
              histos.fill(HIST("AntiLambda/h3dPosNsigmaTOFvsTrackPt"), centrality, v0.positivept(), v0.tofNSigmaALaPi());
              histos.fill(HIST("AntiLambda/h3dNegNsigmaTOFvsTrackPt"), centrality, v0.negativept(), v0.tofNSigmaALaPr());
              histos.fill(HIST("AntiLambda/h3dPosTOFdeltaTvsTrackPt"), centrality, v0.positivept(), v0.posTOFDeltaTLaPi());
              histos.fill(HIST("AntiLambda/h3dNegTOFdeltaTvsTrackPt"), centrality, v0.negativept(), v0.negTOFDeltaTLaPr());
            }
          }
        }
      } // end CompleteTopoQA
    } // end V0s loop

    // Fill histograms on a per-event level:
    if (analyseLambda) {
      histos.fill(HIST("Lambda/hLambdasPerEvent"), nLambdas);
      histos.fill(HIST("Lambda/h2dNbrOfLambdaVsCentrality"), centrality, nLambdas);
    }
    if (analyseAntiLambda) {
      histos.fill(HIST("AntiLambda/hAntiLambdasPerEvent"), nAntiLambdas);
      histos.fill(HIST("AntiLambda/h2dNbrOfAntiLambdaVsCentrality"), centrality, nAntiLambdas);
    }
    if (analyseLambda && analyseAntiLambda) {
      histos.fill(HIST("hAmbiguousPerEvent"), nAmbiguous);
      histos.fill(HIST("hNonAmbiguousPerEvent"), nNonAmbiguous);
      histos.fill(HIST("hLambdasAndAntiLambdasPerEvent"), nLambdas + nAntiLambdas);
    }
  }

  void processData(SelCollisions::iterator const& collision, aod::V0Datas const& V0s, DauTracks const& V0DauTracks, aod::BCsWithTimestamps const& bcs)
  {
    dataProcess(collision, V0s, V0DauTracks, bcs); // No longer need "JetTracks const& jetTracks" -- using DauTracks subscription instead
  }

  void processDataWithTOF(SelCollisions::iterator const& collision, V0CandidatesWithTOF const& V0s, DauTracks const& V0DauTracks, aod::BCsWithTimestamps const& bcs)
  {
    dataProcess(collision, V0s, V0DauTracks, bcs);
  }

  PROCESS_SWITCH(lambdajetpolarizationions, processData, "Process jets and V0s, produces derived data in Run 3 Data", true);
  PROCESS_SWITCH(lambdajetpolarizationions, processDataWithTOF, "Process jets and V0s (with TOF), produces derived data in Run 3 Data", false);
  // PROCESS_SWITCH(lambdajetpolarizationions, processMC, "Process jets and V0s, produces derived data in Run 3 MC", true);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{
    adaptAnalysisTask<lambdajetpolarizationions>(cfgc)};
}
