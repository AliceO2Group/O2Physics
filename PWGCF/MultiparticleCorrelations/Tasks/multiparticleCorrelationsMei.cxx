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

/// \file multiparticleCorrelationsMei.cxx
/// \brief Multiparticle correlation in O2 Framework
/// \author yuanjun.mei@cern.ch

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/TrackSelectionTables.h" // needed for aod::TracksDCA table

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/MathConstants.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/InitContext.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <TCollection.h>
#include <TComplex.h>
#include <TF1.h>
#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TIterator.h>
#include <TList.h>
#include <TObject.h>
#include <TParticlePDG.h>
#include <TProfile.h>
#include <TRandom3.h>
#include <TString.h>
#include <TSystem.h>

#include <Rtypes.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <sstream>
#include <string>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::constants;

// Definitions of join tables for Run 3 analysis:
using EventSelection = soa::Join<aod::EvSels, aod::Mults, aod::CentFT0Cs, aod::CentFT0Ms, aod::CentFV0As, aod::CentNTPVs>;
using CollisionRec = soa::Join<aod::Collisions, EventSelection>::iterator; // use in json "isMC": "true" for "event-selection-task"
using CollisionRecSim = soa::Join<aod::Collisions, aod::McCollisionLabels, EventSelection>::iterator;
using CollisionSim = aod::McCollision;
using TracksRec = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection>;
using TrackRec = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection>::iterator;
using TracksRecSim = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection, aod::McTrackLabels>; // + use in json "isMC" : "true"
using TrackRecSim = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection, aod::McTrackLabels>::iterator;
using TracksSim = aod::McParticles;
using TrackSim = aod::McParticles::iterator;

// *) Define enums:
enum ERecSim {
  eRec = 0,
  eSim,
  eRecAndSim,
  eRecSim_N
};

enum EProcess {
  eProcessRec = 0,
  eProcessRecSim,
  eProcessSim,
  eProcess_N
};

enum ERealMC {
  eReal = 0,
  eMC
};

enum ECentralityEstimator {
  eFT0C = 0,
  eFT0M,
  eFV0A,
  eNTPV,
  eCentralityEstimator_N
};

enum EOccupancyEstimator {
  eOccuTrack = 0,
  eOccuFT0C,
  eOccupancyEstimator_N
};

enum EMultiplicityTables {
  eMultTPC = 0,
  eMultFV0M,
  eMultFT0C,
  eMultFT0M,
  eMultNTracksPV,
  eMultiplicityTables_N
};

enum EEventCuts {
  eSel8Cut = 0,
  eIsGoodITSLayersAll,
  eNoCollInTimeRangeStandard,
  eNoCollInRofStandard,
  eIsGoodZvtxFT0vsPV,
  eNoHighMultCollInPrevRof,
  eNoSameBunchPileUp,
  eIsVertexITSTPC,
  eCentCut,
  eVertexZCut,
  eNContribCut,
  eOccupancyCut,
  eCorrCentCut,
  eMultNContribCut,
  eCorrRefMultCut,
  eCentRefMultCut,
  eEventCuts_N
};

enum EParticleCuts {
  ePtCut = 0,
  eEtaCut,
  eChargeCut,
  eTpcNClsFoundCut,
  eDcaXyCut,
  eDcaZCut,
  eItsNClsCut,
  eTpcNClsCrossedRowsCut,
  eTpcChi2NClCut,
  eItsChi2NClCut,
  eParticleCuts_N
};

enum EBeforeAfterCuts {
  eBefore = 0,
  eAfter,
  eBeforeAfterCuts_N
};

enum EUpperLowerBounds {
  eUpper = 0,
  eLower,
  eUpperLowerBounds_N
};

enum EEventHistograms {
  eHistCentrality = 0,
  eHistMult,
  eHistRefMult,
  eHistVertexX,
  eHistVertexY,
  eHistVertexZ,
  eHistImpactParameter,
  eHistNumContrib,
  eHistOccupancy,
  eEventHistograms_N
};

enum EParticleHistograms {
  eHistPt = 0,
  eHistPhi,
  eHistEta,
  eHistCharge,
  eHistTpcNClsFound,
  eHistDcaXy,
  eHistDcaZ,
  eHistItsNCls,
  eHistTpcChi2NCl,
  eHistItsChi2NCl,
  eHistTpcNClsCrossedRows,
  eParticleHistograms_N
};

enum EWeightsHistograms {
  eWPhiRec = 0,
  eWPhiSim,
  eWPt,
  eWeightsHistograms_N
};

enum EMiscHistograms {
  eRunNumber = 0,
  eMiscHistograms_N
};

enum EIntValHarmonics {
  eIntVal2 = 0,
  eIntVal3,
  eIntVal4,
  eIntValHarmonics_N
};

// *) Lists of names:
static constexpr std::array<const char*, eCentralityEstimator_N> CentralityEstimatorNames = {"FT0C", "FT0M", "FV0A", "NTPV"};
static constexpr std::array<const char*, eMultiplicityTables_N> MultiplicityTablesNames = {"multTPC", "multFV0M", "multFT0C", "multFT0M", "multNTracksPV"};
static constexpr std::array<const char*, eOccupancyEstimator_N> OccupancyEstimatorNames = {"collision.trackOccupancyInTimeRange()", "collision.ft0cOccupancyInTimeRange()"};

static constexpr std::array<const char*, eParticleHistograms_N> ParticleHistTitles = {"p_{T}", "#varphi", "#eta", "Particle charge", "track.tpcNClsFound()", "DCA XY (cm)", "DCA Z (cm)", "track.itsNCls()", "TPC #chi^{2}", "ITS #chi^{2}", "track.tpcNClsCrossedRows()"};
static constexpr std::array<const char*, eParticleHistograms_N> ParticleHistNames = {"eHistPt", "eHistPhi", "eHistEta", "eHistCharge", "eHistTpcNClsFound", "eHistDcaXy", "eHistDcaZ", "eHistItsNCls", "eHistTpcChi2NCl", "eHistItsChi2NCl", "eHistTpcNClsCrossedRows"};

static constexpr std::array<const char*, eEventHistograms_N> EventHistTitles = {"Centrality", "Multiplicity (trak.size())", "Reference Multiplicity", "Vertex X", "Vertex Y", "Vertex Z", "Impact Parameter", "Number of Contributor", "Occupancy"};
static constexpr std::array<const char*, eEventHistograms_N> EventHistNames = {"eHistCentrality", "eHistMult", "eHistRefMult", "eHistVertexX", "eHistVertexY", "eHistVertexZ", "eHistImpactParameter", "eHistNumContrib", "eHistOccupancy"};

static constexpr std::array<const char*, eWeightsHistograms_N> WeightsNames = {"eWPhiRec", "eWPhiSim", "eWPt"};

static constexpr std::array<const char*, eBeforeAfterCuts_N> CutsNames = {"eBefore", "eAfter"};
static constexpr std::array<const char*, eBeforeAfterCuts_N> CutsTitles = {"before", "after"};

static constexpr std::array<const char*, eIntValHarmonics_N> IntValNames = {"eIntVal2", "eIntVal3", "eIntVal4"};
static constexpr std::array<const char*, eIntValHarmonics_N> IntValTitles = {"v_{2}^{2}", "v_{3}^{2}", "v_{4}^{2}"};

// *) Main task:
struct MultiparticleCorrelationsMei // this name is used in lower-case format to name the TDirectoryFile in AnalysisResults.root
{
  // *) Base TList to hold all output objects:
  TString sBaseListName = "Default list name"; // yes, I declare it separately, because I need it also later in BailOut() function
  OutputObj<TList> fBaseList{sBaseListName.Data(), OutputObjHandlingPolicy::AnalysisObject, OutputObjSourceType::OutputObjSource};

  // *) CCDB:
  Service<ccdb::BasicCCDBManager> ccdb{}; // support for offline callibration data base
  Service<o2::framework::O2DatabasePDG> pdg{};

  // *) Define configurables:
  Configurable<bool> cfDryRun{"cfDryRun", false, "book all histos and run without filling and calculating anything"};
  Configurable<int> cfCentralityEstimator{"cfCentralityEstimator", 0, "centrality estimator: 0=FT0C, 1=FT0M, 2=FV0A, 3=NTPV"};
  Configurable<int> cfMultiplicityTables{"cfMultiplicityTables", 2, "multiplicity tables: 0=multTPC (broken for pass5), 1=multFV0A, 2=multFT0C, 3=multFT0M, 4=multNTracksPV"};
  Configurable<int> cfOccupancyEstimator{"cfOccupancyEstimator", 0, "occupancy estimator: 0=trackOccupancyInTimeRange, 1=ft0cOccupancyInTimeRange"};

  // *) External root files
  Configurable<bool> cfExternalFileSwitch{"cfExternalFileSwitch", false, "choose to include external root files or not"};
  Configurable<std::string> cfFileWithWeights{"cfFileWithWeights", "/alice-ccdb.cern.ch/Users/m/mei/thesis-", "path to external ROOT file which holds all particle weights"};

  // *) Binnings
  Configurable<std::vector<float>> cfCentBins{"cfCentBins", {100, 0., 100.}, "Centrality bins: nCentBins, centMin, centMax"};
  Configurable<std::vector<float>> cfMultBins{"cfMultBins", {300, 0., 60000.}, "Multiplicity bins: nMultBins, multMin, multMax"};
  Configurable<std::vector<std::string>> cfRefMultBins{"cfRefMultBins", {"300,0.,60000.", "400,0.,180000.", "400,0.,60000.", "400,0.,60000.", "400,0.,60000."}, "Reference mult bins: nMultBins, multMin, multMax for [multTPC, multFV0A, multFT0C, multFT0M, multNTracksPV]"};
  Configurable<std::vector<float>> cfNumContribBins{"cfNumContribBins", {400, 0., 8000.}, "Number of contributors bins: nBinsContrib, contribMin, contribMax"};
  Configurable<std::vector<float>> cfVxBins{"cfVxBins", {500, -0.04, 0.04}, "Vertex X hist: nVxBins, vxMin, vxMax"};
  Configurable<std::vector<float>> cfVyBins{"cfVyBins", {500, -0.015, 0.015}, "Vertex Y hist: nVyBins, vyMin, vyMax"};
  Configurable<std::vector<float>> cfVzBins{"cfVzBins", {500, -20., 20.}, "Vertex Z hist: nVzBins, vzMin, vzMax"};
  Configurable<std::vector<float>> cfIpBins{"cfIpBins", {100, 0., 20.}, "Impact parameters hist (MC only): nIPBins, ipMin, ipMax"};
  Configurable<std::vector<float>> cfOccuBins{"cfOccuBins", {300, 0., 10000.}, "Occupancy hist (Rec only): nOccuBins, occuMin, occuMax"};

  Configurable<std::vector<float>> cfPtBins{"cfPtBins", {4000, 0., 10.}, "nPtBins, ptMin, ptMax"};
  Configurable<std::vector<float>> cfPhiBins{"cfPhiBins", {360, 0., math::TwoPI}, "nPhiBins, phiMin, phiMax"};
  Configurable<std::vector<float>> cfEtaBins{"cfEtaBins", {800, -3., 3.}, "nEtaBins, etaMin, etaMax"};
  Configurable<std::vector<float>> cfTpcNClsFoundBins{"cfTpcNClsFoundBins", {160, 0., 160.}, "nNumClusterBins, numClusterMin, numClusterMax"};
  Configurable<std::vector<float>> cfItsNClsBins{"cfItsNClsBins", {10, 0., 10.}, "nItsNClsBins, ItsNClsMin, ItsNClsMax"};
  Configurable<std::vector<float>> cfDcaXyBins{"cfDcaXyBins", {500, -5., 5.}, "nDcaXyBins, DcaXyMin, DcaXyMax"};
  Configurable<std::vector<float>> cfDcaZBins{"cfDcaZBins", {500, -5., 5.}, "nDcaZBins, DcaZMin, DcaZMax"};
  Configurable<std::vector<float>> cfItsChi2NClBins{"cfItsChi2NClBins", {300, 0., 80.}, "nItsChi2NClBins, ItsChi2NClMin, ItsChi2NClMax"};
  Configurable<std::vector<float>> cfTpcChi2NClBins{"cfTpcChi2NClBins", {300, 0., 80.}, "nTpcChi2NClBins, TpcChi2NClMin, TpcChi2NClMax"};
  Configurable<std::vector<float>> cfTpcNClsCrossedRowsBins{"cfTpcNClsCrossedRowsBins", {160, 0., 160.}, "nTpcNClsCrossedRowsBins, TpcNClsCrossedRowsMin, TpcNClsCrossedRowsMax"};

  Configurable<std::vector<std::string>> cfQaSelTrackBins{"cfQaSelTrackBins", {"500,0.,20000.", "500,0.,1000."}, "bins for hist of selected tracks of QA: {nQASelTrackBinsBefore, minBefore, MaxBefore, nQASelTrackBinsAfter, minAfter, MaxAfter}"};
  Configurable<std::vector<std::string>> cfObsSelTrackBins{"cfObsSelTrackBins", {"500,0.,20000.", "40,0.,3000."}, "Seleted track bins for obs prof: nObsSelTrackBinsBefore, ObsSelTrackMinBefore, ObsSelTrackMaxBefore, nObsSelTrackBinsAfter, ObsSelTrackMinAfter, ObsSelTrackMaxAfter, before is only used for QA, and after is used for obs and QA"};

  // *) Cuts
  Configurable<bool> cfMasterCutSwitch{"cfMasterCutSwitch", true, "switch on or off all cuts"};

  // event level cuts
  Configurable<std::vector<std::string>> cfEventCutSwitch{"cfEventCutSwitch", {"1Sel8", "1IsGoodITSLayersAll", "1NoCollInTimeRangeStandard", "1NoCollInRofStandard", "1NoHighMultCollInPrevRof", "1Centrality", "1VertexZ", "1Occupancy", "1CorrCent", "1MultNContrib", "1IsGoodZvtxFT0vsPV", "1NoSameBunchPileUp", "1IsVertexITSTPC", "1NumContrib", "1CorrRefMult", "1CentRefMult"}, "event cuts switch, on and off by the first number before name. The ordering of the config also controls the ordering of the cuts"};
  Configurable<std::vector<float>> cfVertexZCutRange{"cfVertexZCutRange", {-10., 10.}, "vertex z position range: {min, max}[cm], with convention: min <= Vz <= max"};
  Configurable<std::vector<float>> cfCentCutRange{"cfCentCutRange", {0., 80.}, "centrality range: {min, max}, with convention: min <= cent <= max"};
  Configurable<int> cfNContribCutInf{"cfNContribCutInf", 2, "cuts on number of tracks used for the vertex, only numContrib > cfNContribCutInf survives"};
  Configurable<int> cfOccupancyCutSup{"cfOccupancyCutSup", 6000, "cuts on occupancy, only occupancy < cfOccupancyCutSup survives"};
  Configurable<std::vector<int>> cfCorrCent{"cfCorrCent", {0, 2}, "choose the pair of centrality estimators for cut: 0=FT0C, 1=FT0M, 2=FV0A, 3=NTPV"};
  Configurable<std::vector<int>> cfCorrRefMult{"cfCorrRefMult", {1, 2}, "choose the pair of multiplicity tables for cut: 0=multTPC (broken for pass5), 1=multFV0A, 2=multFT0C, 3=multFT0M, 4=multNTracksPV"};
  Configurable<float> cfCorrCentCutPercentage{"cfCorrCentCutPercentage", 25., "correlation cut on centrality, only |cent1 - cent2| <= cfCorrCentCutPercentage survives"};
  Configurable<std::vector<std::string>> cfMultNContribBound{"cfMultNContribBound", {"0.18*x + 253", "0.07*x - 258"}, "geometric cuts on correlation of mult vs. nContrib switch, convention {upper bound, lower bound}. Default is 8 sigma"};
  Configurable<std::vector<std::string>> cfCorrRefMultBound{"cfCorrRefMultBound", {"0.19*x + 320", "0.056*x - 324"}, "geometric cuts on correlation of ref mult vs. ref mult switch, convention {upper bound, lower bound}"};
  Configurable<std::vector<std::string>> cfCentRefMultBound{"cfCentRefMultBound", {"0.19*x + 320", "0.056*x - 324"}, "geometric cuts on correlation of ref mult vs. centrality switch, convention {upper bound, lower bound}"};
  Configurable<float> cfPeripheralInf{"cfPeripheralInf", 60., "the limit where cent > cfPeripheralInf is considered peripheral"};

  // particle level cuts
  Configurable<std::vector<std::string>> cfParticleCutSwitch{"cfParticleCutSwitch", {"1Pt", "1Eta", "1TpcNClsFound", "1DcaXy", "1DcaZ", "1TpcChi2NCl", "1TpcNClsCrossedRows", "1ItsChi2NCl", "1ItsNCls", "1Charge"}, "particle cuts switch, on and off by the first number before name. The ordering of the config also controls the ordering of the cuts"};
  Configurable<std::vector<float>> cfPtCutRange{"cfPtCutRange", {0.2, 5.}, "pt cut range: {min, max}[GeV/c], with convention: min <= pt <= max"};
  Configurable<std::vector<float>> cfEtaCutRange{"cfEtaCutRange", {-0.8, 0.8}, "eta cut range: {min, max}, with convention: min < eta < max"};
  Configurable<int> cfTpcNClsFoundInf{"cfTpcNClsFoundInf", 60, "inf of cut on the number of found TPC clusters associated with a reconstructed track, with convention: cfTpcNClsFoundInf <= TpcNClsFound"};
  Configurable<int> cfItsNClsInf{"cfItsNClsInf", 4, "inf of cut on the number of found ITS clusters associated with a reconstructed track, with convention: cfItsNClsInf <= itsNCls"};
  Configurable<int> cfTpcNClsCrossedRowsInf{"cfTpcNClsCrossedRowsInf", 70, "inf of cut on the number of crossed TPC Rows associated with a reconstructed track, with convention: cfTpcNClsCrossedRowsInf <= tpcNClsCrossedRows"};
  Configurable<std::vector<float>> cfDcaXyCutRange{"cfDcaXyCutRange", {-2.4, 2.4}, "range of cut on signed transverse distance of closest approach between the reconstructed track and the primary interaction vertex in x-y plane: {min, max}, with convention: min < dcaXY < max"};
  Configurable<std::vector<float>> cfDcaZCutRange{"cfDcaZCutRange", {-3.2, 3.2}, "range of cut on signed transverse distance of closest approach between the reconstructed track and the primary interaction vertex in z direction: {min, max}, with convention: min < dcaZ < max"};
  Configurable<float> cfTpcChi2NClSup{"cfTpcChi2NClSup", 4., "sup of cut on the Chi2 / cluster for the TPC track segment associated with a reconstructed track, with convention: cfTpcChi2NClSup < TpcChi2NCl"};
  Configurable<float> cfItsChi2NClSup{"cfItsChi2NClSup", 36., "sup of cut on the Chi2 / cluster for the ITS track segment associated with a reconstructed track, with convention: cfItsChi2NClSup < ItsChi2NCl"};

  // *) Misc
  Configurable<float> cfEtaGap{"cfEtaGap", 1.0, "eta gap for two particle correlation"};
  Configurable<float> cfSigmaInel{"cfSigmaInel", 7.71, "inelastic cross section in mb"};
  Configurable<bool> cfQualityAssuranceSwitch{"cfQualityAssuranceSwitch", false, "quality assurance switch"};
  Configurable<bool> cfRunMessageSwitch{"cfRunMessageSwitch", false, "run message switch"};
  Configurable<bool> cfInternalValidationSwitch{"cfInternalValidationSwitch", false, "internal validation switch"};
  Configurable<std::vector<float>> cfIvHarmonics{"cfIvHarmonics", {0.06, 0.07, 0.08}, "harmonics for internal validation: {v_2, v_3, v_4, ...}"};
  Configurable<int> cfRngSeed{"cfRngSeed", 0, "seed for random number generator"};
  Configurable<int> cfChooseCharge{"cfChooseCharge", 0, "choose what charge to keep. 0 = +1 and -1, 1 = +1, -1 = -1"};
  Configurable<std::vector<std::string>> cfObsHarmCent{"cfObsHarmCent", {"-2,2", "-2,-2,2,2", "-3,3", "-4,4", "-4,-2,-2,2,2,4", "-4,-2,2,4"}, "harmonics used to compute observables against centrality"};
  Configurable<std::vector<std::string>> cfObsHarmGapCent{"cfObsHarmGapCent", {"-2,2", "-3,3", "-4,4"}, "harmonics used to compute observables against centrality with eta gap"};
  Configurable<std::vector<std::string>> cfObsHarmMult{"cfObsHarmMult", {"-2,2", "-2,-2,2,2", "-3,3", "-3,-3,3,3", "-4,4", "-4,-4,4,4"}, "harmonics used to compute observables against selected tracks (used for non-flow effect)"};

  // *) Define and initialize all data members to be called in the main process* functions:
  // **) Task configuration:
  struct TaskConfiguration {
    float fSigmaInel = 7.71;
    float fEtaGap = 1.0;
    float fCorrCentCutPercentage = 20.;
    float fTpcChi2NClSup = 4.;
    float fItsChi2NClSup = 36.;
    float fPeripheralInf = 60.;

    std::vector<std::vector<float>> fRefMultBins;
    std::vector<std::vector<float>> fObsSelTrackBins;
    std::vector<std::vector<float>> fQASelTrackBins;

    std::vector<std::string> fEventCutSwitch;
    std::vector<int> fEventCutOrdering;
    std::vector<float> fVertexZCutRange = {-10., 10.};
    std::vector<float> fCentCutRange = {0., 80.};
    std::vector<int> fCorrCent = {0, 2};
    std::vector<int> fCorrRefMult = {1, 2};
    std::vector<std::string> fMultNContribBounds;
    std::vector<std::string> fCorrRefMultBounds;
    std::vector<std::string> fCentRefMultBounds;

    std::vector<std::string> fParticleCutSwitch;
    std::vector<int> fParticleCutOrdering;
    std::vector<float> fPtCutRange = {0.2, 5.};
    std::vector<float> fEtaCutRange = {-0.8, 0.8};

    std::vector<float> fDcaXyCutRange = {-3.2, 3.2};
    std::vector<float> fDcaZCutRange = {-2.4, 2.4};

    std::vector<std::string> fObsHarmCentStr;
    std::vector<std::string> fObsHarmGapCentStr;
    std::vector<std::string> fObsHarmMultStr;
    std::vector<std::vector<int>> fObsHarmCentVec;
    std::vector<std::vector<int>> fObsHarmMultVec;
    std::vector<std::vector<int>> fObsHarmGapCentVec;
    std::vector<float> fIvHarmonics;

    std::string fFileWithWeights = "/alice-ccdb.cern.ch/Users/m/mei/thesis-";

    int fCentralityEstimator = 0;
    int fMultiplicityTables = 0;
    int fOccupancyEstimator = 0;
    int fNContribCutInf = 2;
    int fOccupancyCutSup = 6000;
    int fTpcNClsFoundInf = 70;
    int fTpcNClsCrossedRowsInf = 70;
    int fItsNClsInf = 4;
    int fRngSeed = 0;
    int fChooseCharge = 0;
    int nObsHarmCent = 0;
    int nObsHarmGapCent = 0;
    int nObsHarmMult = 0;
    int maxCorrelator = 0;
    int maxHarmSum = 0;

    bool fDryRun = false; // book all histos and run without filling and calculating anything
    bool fExternalFileSwitch = false;
    bool fMasterCutSwitch = true;
    bool fQualityAssuranceSwitch = false;
    bool fRunMessageSwitch = false;
    bool fInternalValidationSwitch = false;

    std::array<bool, eProcess_N> fProcess{false}; // Set what to process. See enum EProcess for full description. Set via implicit variables within a PROCESS_SWITCH clause.
  } tc;

  struct ParticleHistograms {
    TList* fParticleHistList = nullptr;
    std::array<std::array<std::array<TH1F*, eBeforeAfterCuts_N>, 2>, eParticleHistograms_N> fParticleHist{};
  } pc;

  struct EventHistograms {
    TList* fEventHistList = nullptr;
    std::array<std::array<std::array<TH1F*, eBeforeAfterCuts_N>, 2>, eEventHistograms_N> fEventHist{}; //! [ type - see enum EEventHistograms ][reco,sim][before, after event cuts]
  } ec;

  struct ExternalHistograms {
    TList* fExternalHistogramsList = nullptr;
    std::array<TH1F*, eWeightsHistograms_N> fWeights{};
  } ex;

  struct Observables {
    TList* fObservablesCentList = nullptr;
    TList* fObservablesMultList = nullptr;
    std::vector<std::array<TProfile*, 2>> fCent;    //! [type][reco,sim]
    std::vector<std::array<TProfile*, 2>> fCentGap; //! [type][reco,sim]
    std::vector<std::array<TProfile*, 2>> fMult;    //! [type][reco,sim]
  } obs;

  struct QualityAssurance {
    TList* fQualityAssuranceList = nullptr;
    std::array<TH2F*, eBeforeAfterCuts_N> fHistCentralityRecSim{};
    std::array<TH2F*, eBeforeAfterCuts_N> fHistMultNContrib{};
    std::array<TH2F*, eBeforeAfterCuts_N> fHistCorrCent{};
    std::array<TH2F*, eBeforeAfterCuts_N> fHistCorrRefMult{};
    std::array<TH2F*, eBeforeAfterCuts_N> fHistSelTrackHighCent{};
    std::array<TH2F*, eBeforeAfterCuts_N> fHistSelTrackLowCent{};
    std::array<TH2F*, eBeforeAfterCuts_N> fHistCentRefMult{};
    std::array<TH2F*, eBeforeAfterCuts_N> fHistCentPhi{};
    static constexpr float SelTrackCentInf = 50.f;
    static constexpr float SelTrackCentSup = 80.f;
  } qa;

  struct MiscHistograms {
    TList* fMiscHistList = nullptr;
    TProfile* fMiscHistRunNumber = nullptr;
    std::array<TH1D*, 2> fMiscEventCutsCounter{};    //! [reco,sim]
    std::array<TH1D*, 2> fMiscParticleCutsCounter{}; //! [reco,sim]
  } misc;

  struct GeometricCuts { // eUpperLowerBounds_N
    std::array<TF1*, eUpperLowerBounds_N> fMultNContribBounds{};
    std::array<TF1*, eUpperLowerBounds_N> fCorrRefMultBounds{};
    std::array<TF1*, eUpperLowerBounds_N> fCentRefMultBounds{};
  } geoCuts;

  struct InternalValidation {
    TRandom3* fRandGen = nullptr;
    TF1* fIntValFun = nullptr;
    TList* fIntValList = nullptr;
    std::array<TProfile*, eIntValHarmonics_N> fProfIntVal{};
  } intval;

  struct RunTimeInfo {
    bool isFirstCollision = true; // this is used to ensure that weights hist are booked once and only once, otherwise, a crash
    int collisionCounter = 0;
    int thisRunNumber = 0;
    static constexpr int RunMessagePeriod = 100;
  } rti;

  // *) functions and templates
  std::vector<int> strToVecInt(const std::string& input)
  {
    std::vector<int> result;
    std::stringstream ss(input);
    std::string token;
    while (std::getline(ss, token, ',')) {
      result.push_back(std::stoi(token));
    }
    return result;
  }

  std::vector<float> strToVecFloat(const std::string& input)
  {
    std::vector<float> result;
    std::stringstream ss(input);
    std::string token;
    while (std::getline(ss, token, ',')) {
      result.push_back(std::stof(token));
    }
    return result;
  }

  std::vector<std::vector<TComplex>> initQVectorsTable(const int maxCorrelator, const int maxHarmonicSum)
  {
    const int maxHarmonic = maxHarmonicSum + 1; // rows
    const int maxPower = maxCorrelator + 1;     // cols
    return std::vector<std::vector<TComplex>>(maxHarmonic, std::vector<TComplex>(maxPower, TComplex(0., 0.)));
  }

  template <typename T1>
  void updateQVectorsTable(std::vector<std::vector<TComplex>>& QVectorsTable, T1 const& phi, T1 const& weight)
  {
    for (std::size_t h = 0; h < QVectorsTable.size(); ++h) {
      for (std::size_t p = 0; p < QVectorsTable[h].size(); ++p) {
        const auto wp = std::pow(weight, static_cast<int>(p));
        QVectorsTable[h][p] += TComplex(wp * std::cos(h * phi), wp * std::sin(h * phi));
      }
    }
  }

  template <typename T1>
  void updateVecForGap(std::vector<int> const& harmonic, std::vector<TComplex>& qVecAB, std::vector<float>& weightAB, T1 const& phi, T1 const& eta, T1 const& weight)
  {
    if (eta < -tc.fEtaGap / 2.f) {
      qVecAB[0] += TComplex(weight * std::cos(harmonic[0] * phi), weight * std::sin(harmonic[0] * phi));
      weightAB[0] += weight;
    }
    if (eta > tc.fEtaGap / 2.f) {
      qVecAB[1] += TComplex(weight * std::cos(harmonic[1] * phi), weight * std::sin(harmonic[1] * phi));
      weightAB[1] += weight;
    }
  }

  std::vector<TComplex> recursion(int m, const std::vector<std::vector<TComplex>>& qVector, std::vector<int>& harmonic, int mult = 1, int skip = 0)
  {
    // Calculate multi-particle correlators by using recursion (an improved faster version) originally developed by
    // Kristjan Gulbrandsen (gulbrand@nbi.dk).

    auto q = [&](int n, int p) -> TComplex {
      if (n >= 0) {
        return qVector[n][p];
      }
      return TComplex::Conjugate(qVector[-n][p]);
    };
    std::vector<TComplex> c = {q(harmonic[m - 1], mult), q(0, mult)};
    if ((m - 1) == 0) {
      return c;
    }
    std::vector<TComplex> temp = recursion(m - 1, qVector, harmonic);
    c[0] *= temp[0];
    c[1] *= temp[1];
    if ((m - 1) == skip) {
      return c;
    }
    int counter1 = 0;
    int hhold = harmonic[counter1];
    harmonic[counter1] = harmonic[m - 2];
    harmonic[m - 2] = hhold + harmonic[m - 1];
    std::vector<TComplex> c2 = recursion(m - 1, qVector, harmonic, mult + 1, m - 2);
    int counter2 = m - 3;
    while (counter2 >= skip) {
      harmonic[m - 2] = harmonic[counter1];
      harmonic[counter1] = hhold;
      ++counter1;
      hhold = harmonic[counter1];
      harmonic[counter1] = harmonic[m - 2];
      harmonic[m - 2] = hhold + harmonic[m - 1];
      temp = recursion(m - 1, qVector, harmonic, mult + 1, counter2);
      c2[0] += temp[0];
      c2[1] += temp[1];
      --counter2;
    }
    harmonic[m - 2] = harmonic[counter1];
    harmonic[counter1] = hhold;
    if (mult == 1) {
      return {c[0] - c2[0], c[1] - c2[1]};
    }
    return {c[0] - static_cast<double>(mult) * c2[0], c[1] - static_cast<double>(mult) * c2[1]};
  }

  TObject* getObjectFromList(TList* list, const char* objectName)
  {
    // Get TObject pointer from TList, even if it's in some nested TList. Foreseen to be used to fetch histograms or profiles from files directly.
    // Some ideas taken from TCollection::ls()
    // If you have added histograms directly to files (without TList's), then you can fetch them directly with
    // file->Get("hist-name").

    // Usage: TH1F *hist = (TH1F*) getObjectFromList("some-valid-TList-pointer","some-object-name");

    // Insanity checks:
    if (!list) {
      LOGF(fatal, "\033[1;31m%s at line %d\033[0m", __FUNCTION__, __LINE__);
    }
    if (!objectName) {
      LOGF(fatal, "\033[1;31m%s at line %d\033[0m", __FUNCTION__, __LINE__);
    }
    if (0 == list->GetEntries()) {
      return nullptr;
    }

    // The object is in the current base list:
    TObject* objectFinal = list->FindObject(objectName); // the final object I am after
    if (objectFinal) {
      return objectFinal;
    }

    // Otherwise, search for the object recursively in the nested lists:
    TObject* objectIter = nullptr; // iterator object in the loop below
    TIter next(list);
    while ((objectIter = next())) // double round braces are to silence the warnings
    {
      if (auto* subList = dynamic_cast<TList*>(objectIter)) {
        objectFinal = getObjectFromList(subList, objectName);
        if (objectFinal) {
          return objectFinal;
        }
      }
    } // while(objectIter = next())

    return nullptr;
  } // TObject* getObjectFromList(TList *list, char *objectName)

  template <ERecSim rs>
  void getHistogramWithWeights(const char* filePath, const char* runNumber)
  {
    // *) Return value:
    std::array<TH1F*, eWeightsHistograms_N> histW{};
    TList* baseList = nullptr;     // base top-level list in the TFile, e.g. named "ccdb_object"
    TList* listWithRuns = nullptr; // nested list with run-wise TList's holding run-specific weights

    // *) Determine from filePath if the file is on a local machine, or in home dir AliEn, or in CCDB:
    // Algorithm: If filePath begins with "/alice/cern.ch/" then it's in the home dir AliEn; If filePath begins with "/alice-ccdb.cern.ch/" then it's in CCDB. Therefore, files in AliEn and CCDB must be specified with abs path; for local files both abs and relative paths are just fine.
    bool bFileIsInCCDB = false;
    bool bFileIsLocal = false;

    std::string path(filePath);
    if (path.starts_with("/alice-ccdb.cern.ch/")) {
      bFileIsInCCDB = true;
    } else {
      bFileIsLocal = true;
    }

    if (bFileIsInCCDB) {
      // File you want to access is in your home dir in CCDB: Remember that here I do not access the file; instead, I directly access the object in that file.
      ccdb->setURL("https://alice-ccdb.cern.ch");
      baseList = dynamic_cast<TList*>(ccdb->get<TList>(TString(filePath).ReplaceAll("/alice-ccdb.cern.ch/", "").Data()));
    } else if (bFileIsLocal) {
      // this is the local case:
      // Check if the external ROOT file exists at the specified path:
      if (gSystem->AccessPathName(filePath, kFileExists)) {
        LOGF(info, "\033[1;33m if(gSystem->AccessPathName(filePath,kFileExists)), filePath = %s \033[0m", filePath);
        LOGF(fatal, "\033[1;31m%s at line %d\033[0m", __FUNCTION__, __LINE__);
      }
      TFile* weightsFile = TFile::Open(filePath, "READ");
      if (!weightsFile) {
        LOGF(fatal, "\033[1;31m%s at line %d\033[0m can't open file", __FUNCTION__, __LINE__);
      }
      weightsFile->GetObject("ccdb_object", baseList);
    }

    // Here comes the common code for all three cases, where from "listWithRuns" you fetch the desired histogram with efficiency corrections:
    if (!baseList) {
      LOGF(fatal, "\033[1;31m%s at line %d for case %s\033[0m", __FUNCTION__, __LINE__, filePath);
    }
    listWithRuns = dynamic_cast<TList*>(getObjectFromList(baseList, runNumber));
    if (!listWithRuns) {
      TString runNumberWithLeadingZeroes = "000";
      runNumberWithLeadingZeroes += runNumber; // another try, with "000" prepended to run number
      listWithRuns = dynamic_cast<TList*>(getObjectFromList(baseList, runNumberWithLeadingZeroes.Data()));
      if (!listWithRuns) {
        LOGF(warning, "\033[1;31m%s at line %d : this crash can happen if in the output file there is no list with weights for the current run number = %s\033[0m", __FUNCTION__, __LINE__, runNumber);
        return;
      }
    }

    for (int i = 0; i < eWeightsHistograms_N; ++i) {
      if constexpr (rs == eRec) {
        if (i == eWPhiSim) {
          continue;
        }
      }
      histW[i] = dynamic_cast<TH1F*>(listWithRuns->FindObject(Form("[%s]", WeightsNames[i])));
      if (!histW[i]) {
        LOGF(warning, "%s: histogram '%s' not found in run list with run number %s", __FUNCTION__, WeightsNames[i], runNumber);
        continue;
      }
      histW[i]->SetDirectory(nullptr);
      ex.fWeights[i] = dynamic_cast<TH1F*>(histW[i]->Clone());
      if (!ex.fWeights[i]) {
        LOGF(warning, "%s: failed to clone histogram '%s' with run number %s", __FUNCTION__, WeightsNames[i], runNumber);
        continue;
      }
      ex.fWeights[i]->SetStats(false);
      ex.fWeights[i]->SetTitle(filePath);
      ex.fWeights[i]->SetDirectory(nullptr);
      ex.fExternalHistogramsList->Add(ex.fWeights[i]);
    }
  } // end of void getHistogramWithWeights(const char* filePath, const char* runNumber)

  // templates
  template <typename T1>
  float chooseCent(T1 const& collision, int const& whichEstimator)
  {
    switch (whichEstimator) {
      case eFT0C:
        return static_cast<float>(collision.centFT0C());
      case eFT0M:
        return static_cast<float>(collision.centFT0M());
      case eFV0A:
        return static_cast<float>(collision.centFV0A());
      case eNTPV:
        return static_cast<float>(collision.centNTPV());
      default:
        LOG(warning) << "Unknown centrality estimator. Using FT0C as default.";
        return static_cast<float>(collision.centFT0C());
    }
  }

  template <typename T1>
  float chooseMult(T1 const& collision, int const& whichTable)
  {
    switch (whichTable) {
      case eMultTPC:
        return static_cast<float>(collision.multTPC());
      case eMultFV0M:
        return static_cast<float>(collision.multFV0M());
      case eMultFT0C:
        return static_cast<float>(collision.multFT0C());
      case eMultFT0M:
        return static_cast<float>(collision.multFT0M());
      case eMultNTracksPV:
        return static_cast<float>(collision.multNTracksPV());
      default:
        LOG(warning) << "Unknown multiplicity. Using multTPC as default.";
        return static_cast<float>(collision.multTPC());
    }
  }

  template <typename T1>
  float chooseOccu(T1 const& collision, int const& whichEstimator)
  {
    switch (whichEstimator) {
      case eOccuTrack:
        return static_cast<float>(collision.trackOccupancyInTimeRange());
      case eOccuFT0C:
        return static_cast<float>(collision.ft0cOccupancyInTimeRange());
      default:
        LOG(warning) << "Unknown occupancy estimator. Using track as default.";
        return static_cast<float>(collision.trackOccupancyInTimeRange());
    }
  }

  template <ERecSim rs, ERealMC rm, typename T1>
  bool eventCuts(T1 const& collision)
  {
    if constexpr ((rs == eSim || rs == eRecAndSim) && rm == eMC) {
      if (!collision.has_mcCollision()) {
        return false;
      }
    }
    bool doNotPassCut = false;
    for (int i = 0; i < eEventCuts_N; ++i) {
      if (tc.fEventCutSwitch[i].starts_with("1")) {
        switch (tc.fEventCutOrdering[i]) {
          default:
            doNotPassCut = false;
            break;
          case eSel8Cut:
            doNotPassCut = !collision.sel8();
            break;
          case eNoCollInTimeRangeStandard:
            doNotPassCut = !collision.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStandard);
            break;
          case eNoCollInRofStandard:
            doNotPassCut = !collision.selection_bit(o2::aod::evsel::kNoCollInRofStandard);
            break;
          case eNoSameBunchPileUp:
            doNotPassCut = !collision.selection_bit(o2::aod::evsel::kNoSameBunchPileup);
            break;
          case eIsVertexITSTPC:
            doNotPassCut = !collision.selection_bit(o2::aod::evsel::kIsVertexITSTPC);
            break;
          case eIsGoodITSLayersAll:
            doNotPassCut = !collision.selection_bit(o2::aod::evsel::kIsGoodITSLayersAll);
            break;
          case eIsGoodZvtxFT0vsPV: {
            auto thisCent = chooseCent(collision, tc.fCentralityEstimator);
            if (thisCent <= tc.fPeripheralInf) {
              doNotPassCut = !collision.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV);
            } else {
              doNotPassCut = false;
            }
            break;
          }
          case eNoHighMultCollInPrevRof:
            doNotPassCut = !collision.selection_bit(o2::aod::evsel::kNoHighMultCollInPrevRof);
            break;
          case eNContribCut:
            doNotPassCut = (collision.numContrib() < tc.fNContribCutInf);
            break;
          case eOccupancyCut: {
            auto thisOccu = chooseOccu(collision, tc.fOccupancyEstimator);
            doNotPassCut = (thisOccu > tc.fOccupancyCutSup);
            break;
          }
          case eVertexZCut:
            if constexpr ((rs == eRec || rs == eRecAndSim) && rm == eReal) {
              doNotPassCut = (collision.posZ() > tc.fVertexZCutRange[1] || collision.posZ() < tc.fVertexZCutRange[0]);
            }
            if constexpr ((rs == eSim || rs == eRecAndSim) && rm == eMC) {
              doNotPassCut = (collision.mcCollision().posZ() > tc.fVertexZCutRange[1] || collision.mcCollision().posZ() < tc.fVertexZCutRange[0]);
            }
            break;
          case eCentCut:
            if constexpr ((rs == eRec || rs == eRecAndSim) && rm == eReal) {
              auto thisCent = chooseCent(collision, tc.fCentralityEstimator);
              doNotPassCut = (thisCent > tc.fCentCutRange[1] || thisCent < tc.fCentCutRange[0]);
            }
            if constexpr ((rs == eSim || rs == eRecAndSim) && rm == eMC) {
              auto impactParameter = collision.mcCollision().impactParameter();
              auto centralityMC = math::PI * impactParameter * impactParameter / tc.fSigmaInel;
              doNotPassCut = (centralityMC > tc.fCentCutRange[1] || centralityMC < tc.fCentCutRange[0]);
            }
            break;
          case eCorrCentCut: {
            const float cent1 = chooseCent(collision, tc.fCorrCent[0]);
            const float cent2 = chooseCent(collision, tc.fCorrCent[1]);
            doNotPassCut = (std::fabsf(cent1 - cent2) > tc.fCorrCentCutPercentage);
            break;
          }
          case eMultNContribCut: {
            auto thisRefMult = chooseMult(collision, tc.fMultiplicityTables);
            auto thisNContrib = collision.numContrib();
            auto upper = geoCuts.fMultNContribBounds[eUpper]->Eval(thisRefMult);
            auto lower = geoCuts.fMultNContribBounds[eLower]->Eval(thisRefMult);
            doNotPassCut = (thisNContrib < lower || thisNContrib > upper);
            break;
          }
          case eCorrRefMultCut: {
            auto refMult1 = chooseMult(collision, tc.fCorrRefMult[0]);
            auto refMult2 = chooseMult(collision, tc.fCorrRefMult[1]);
            auto upper = geoCuts.fCorrRefMultBounds[eUpper]->Eval(refMult1);
            auto lower = geoCuts.fCorrRefMultBounds[eLower]->Eval(refMult1);
            doNotPassCut = (refMult2 < lower || refMult2 > upper);
            break;
          }
          case eCentRefMultCut: {
            auto thisRefMult = chooseMult(collision, tc.fMultiplicityTables);
            auto thisCent = chooseCent(collision, tc.fCentralityEstimator);
            auto upper = geoCuts.fCentRefMultBounds[eUpper]->Eval(thisRefMult);
            auto lower = geoCuts.fCentRefMultBounds[eLower]->Eval(thisRefMult);
            doNotPassCut = (thisCent < lower || thisCent > upper);
            break;
          }
        } // end of switch (i) {

        if (doNotPassCut) {
          if constexpr (rm == eReal) {
            misc.fMiscEventCutsCounter[eRec]->Fill(i + 0.5, 1);
          }
          if constexpr (rm == eMC) {
            misc.fMiscEventCutsCounter[eSim]->Fill(i + 0.5, 1);
          }
          return false;
        }
      }
    } // end of for (int i = 0; i < eEventCuts_N; ++i) {

    return true;
  } // end of bool eventCuts(T1 const& collision)

  template <ERecSim rs, ERealMC rm, EBeforeAfterCuts cuts, typename T1, typename T2>
  void eventHistFill(T1 const& collision, T2 const& tracks)
  {
    if constexpr ((rs == eRec || rs == eRecAndSim) && rm == eReal) { // Fill reconstructed-level event histograms
      auto thisCent = chooseCent(collision, tc.fCentralityEstimator);
      auto thisRefMult = chooseMult(collision, tc.fMultiplicityTables);
      auto thisOccu = chooseOccu(collision, tc.fOccupancyEstimator);
      int multiplicityRec = static_cast<int>(tracks.size());
      if constexpr (cuts == eBefore) {
        ec.fEventHist[eHistMult][eRec][eBefore]->Fill(multiplicityRec);
        ec.fEventHist[eHistCentrality][eRec][eBefore]->Fill(thisCent);
        ec.fEventHist[eHistRefMult][eRec][eBefore]->Fill(thisRefMult);
        ec.fEventHist[eHistVertexX][eRec][eBefore]->Fill(collision.posX());
        ec.fEventHist[eHistVertexY][eRec][eBefore]->Fill(collision.posY());
        ec.fEventHist[eHistVertexZ][eRec][eBefore]->Fill(collision.posZ());
        ec.fEventHist[eHistNumContrib][eRec][eBefore]->Fill(collision.numContrib());
        ec.fEventHist[eHistOccupancy][eRec][eBefore]->Fill(thisOccu);
      }
      if constexpr (cuts == eAfter) {
        ec.fEventHist[eHistMult][eRec][eAfter]->Fill(multiplicityRec);
        ec.fEventHist[eHistCentrality][eRec][eAfter]->Fill(thisCent);
        ec.fEventHist[eHistRefMult][eRec][eAfter]->Fill(thisRefMult);
        ec.fEventHist[eHistVertexX][eRec][eAfter]->Fill(collision.posX());
        ec.fEventHist[eHistVertexY][eRec][eAfter]->Fill(collision.posY());
        ec.fEventHist[eHistVertexZ][eRec][eAfter]->Fill(collision.posZ());
        ec.fEventHist[eHistNumContrib][eRec][eAfter]->Fill(collision.numContrib());
        ec.fEventHist[eHistOccupancy][eRec][eAfter]->Fill(thisOccu);
      }
    }

    // Fill MC simulated-level event histograms if both reconstructed and simulated data are processed
    if constexpr ((rs == eRecAndSim || rs == eSim) && rm == eMC) {
      if (!collision.has_mcCollision()) {
        return;
      }
      auto thisMCCollision = collision.mcCollision();
      int multiplicitySim = static_cast<int>(tracks.size());
      auto impactParameter = thisMCCollision.impactParameter();
      auto centralityMC = math::PI * impactParameter * impactParameter / tc.fSigmaInel; // centrality for sim derived from impact parameter
      if constexpr (cuts == eBefore) {
        ec.fEventHist[eHistMult][eSim][eBefore]->Fill(multiplicitySim);
        ec.fEventHist[eHistCentrality][eSim][eBefore]->Fill(centralityMC);
        ec.fEventHist[eHistImpactParameter][eSim][eBefore]->Fill(impactParameter);
        ec.fEventHist[eHistVertexX][eSim][eBefore]->Fill(thisMCCollision.posX());
        ec.fEventHist[eHistVertexY][eSim][eBefore]->Fill(thisMCCollision.posY());
        ec.fEventHist[eHistVertexZ][eSim][eBefore]->Fill(thisMCCollision.posZ());
      }
      if constexpr (cuts == eAfter) {
        ec.fEventHist[eHistMult][eSim][eAfter]->Fill(multiplicitySim);
        ec.fEventHist[eHistCentrality][eSim][eAfter]->Fill(centralityMC);
        ec.fEventHist[eHistImpactParameter][eSim][eAfter]->Fill(impactParameter);
        ec.fEventHist[eHistVertexX][eSim][eAfter]->Fill(thisMCCollision.posX());
        ec.fEventHist[eHistVertexY][eSim][eAfter]->Fill(thisMCCollision.posY());
        ec.fEventHist[eHistVertexZ][eSim][eAfter]->Fill(thisMCCollision.posZ());
      }
    } // end of if constexpr (rs == eRecAndSim && rm == eMC) {
  } // end of void eventHistFill(T1 const& collision, T2 const& tracks)

  template <ERecSim rs, ERealMC rm, typename T>
  bool particleCuts(T const& track)
  {
    if constexpr ((rs == eSim || rs == eRecAndSim) && rm == eMC) {
      if (!track.has_mcParticle()) {
        return false;
      }
    }
    bool doNotPassCut = false;
    for (int i = 0; i < eParticleCuts_N; ++i) {
      if (tc.fParticleCutSwitch[i].starts_with("1")) {
        switch (tc.fParticleCutOrdering[i]) {
          default:
            doNotPassCut = false;
            break;
          case ePtCut:
            if constexpr ((rs == eRec || rs == eRecAndSim) && rm == eReal) {
              doNotPassCut = (track.pt() < tc.fPtCutRange[0] || track.pt() > tc.fPtCutRange[1]);
            }
            if constexpr ((rs == eSim || rs == eRecAndSim) && rm == eMC) {
              auto thisMCParticle = track.mcParticle();
              doNotPassCut = (thisMCParticle.pt() < tc.fPtCutRange[0] || thisMCParticle.pt() > tc.fPtCutRange[1]);
            }
            break;
          case eEtaCut:
            if constexpr ((rs == eRec || rs == eRecAndSim) && rm == eReal) {
              doNotPassCut = (track.eta() <= tc.fEtaCutRange[0] || track.eta() >= tc.fEtaCutRange[1]);
            }
            if constexpr ((rs == eSim || rs == eRecAndSim) && rm == eMC) {
              auto thisMCParticle = track.mcParticle();
              doNotPassCut = (thisMCParticle.eta() < tc.fEtaCutRange[0] || thisMCParticle.eta() > tc.fEtaCutRange[1]);
            }
            break;
          case eChargeCut:
            if constexpr ((rs == eRec || rs == eRecAndSim) && rm == eReal) {
              if (tc.fChooseCharge == 0) {
                doNotPassCut = (track.sign() != 1 && track.sign() != -1);
              } else if (tc.fChooseCharge == 1) {
                doNotPassCut = (track.sign() != 1);
              } else if (tc.fChooseCharge == -1) {
                doNotPassCut = (track.sign() != -1);
              }
            }
            if constexpr ((rs == eSim || rs == eRecAndSim) && rm == eMC) {
              auto thisMCParticle = track.mcParticle();
              TParticlePDG* particlePDG = pdg->GetParticle(thisMCParticle.pdgCode());
              if (particlePDG) {
                const int chargeMCUnit = 3;
                auto chargeMC = particlePDG->Charge() / chargeMCUnit;
                if (tc.fChooseCharge == 0) {
                  doNotPassCut = (chargeMC != 1 && chargeMC != -1);
                } else if (tc.fChooseCharge == 1) {
                  doNotPassCut = (chargeMC != 1);
                } else if (tc.fChooseCharge == -1) {
                  doNotPassCut = (chargeMC != -1);
                }
              } else {
                doNotPassCut = true;
              }
            }
            break;
          case eTpcNClsFoundCut:
            doNotPassCut = (track.tpcNClsFound() < tc.fTpcNClsFoundInf);
            break;
          case eDcaXyCut:
            doNotPassCut = (track.dcaXY() <= tc.fDcaXyCutRange[0] || track.dcaXY() >= tc.fDcaXyCutRange[1]);
            break;
          case eDcaZCut:
            doNotPassCut = (track.dcaZ() <= tc.fDcaZCutRange[0] || track.dcaZ() >= tc.fDcaZCutRange[1]);
            break;
          case eItsNClsCut:
            doNotPassCut = (track.itsNCls() < tc.fItsNClsInf);
            break;
          case eTpcNClsCrossedRowsCut:
            doNotPassCut = (track.tpcNClsCrossedRows() < tc.fTpcNClsCrossedRowsInf);
            break;
          case eTpcChi2NClCut:
            doNotPassCut = (track.tpcChi2NCl() >= tc.fTpcChi2NClSup);
            break;
          case eItsChi2NClCut:
            doNotPassCut = (track.itsChi2NCl() >= tc.fItsChi2NClSup);
            break;
        }

        if (doNotPassCut) {
          if constexpr (rm == eReal) {
            misc.fMiscParticleCutsCounter[eRec]->Fill(i + 0.5, 1);
          }
          if constexpr (rm == eMC) {
            misc.fMiscParticleCutsCounter[eSim]->Fill(i + 0.5, 1);
          }
          return false;
        }
      } // end of if (tc.fParticleCutSwitch[i].starts_with("1")) {
    } // end of for (int i = 0; i < eParticleCuts_N; ++i) {

    return true;
  } // end of bool particleCuts(T const& track)

  template <ERecSim rs, ERealMC rm, EBeforeAfterCuts cuts, typename T1>
  void particleHistFill(T1 const& track)
  {
    if constexpr ((rs == eRec || rs == eRecAndSim) && rm == eReal) {
      if constexpr (cuts == eBefore) {
        pc.fParticleHist[eHistPt][eRec][eBefore]->Fill(track.pt());
        pc.fParticleHist[eHistPhi][eRec][eBefore]->Fill(track.phi());
        pc.fParticleHist[eHistEta][eRec][eBefore]->Fill(track.eta());
        pc.fParticleHist[eHistCharge][eRec][eBefore]->Fill(track.sign());
        pc.fParticleHist[eHistTpcNClsFound][eRec][eBefore]->Fill(track.tpcNClsFound());
        pc.fParticleHist[eHistDcaXy][eRec][eBefore]->Fill(track.dcaXY());
        pc.fParticleHist[eHistDcaZ][eRec][eBefore]->Fill(track.dcaZ());
        pc.fParticleHist[eHistItsNCls][eRec][eBefore]->Fill(track.itsNCls());
        pc.fParticleHist[eHistItsChi2NCl][eRec][eBefore]->Fill(track.itsChi2NCl());
        pc.fParticleHist[eHistTpcChi2NCl][eRec][eBefore]->Fill(track.tpcChi2NCl());
        pc.fParticleHist[eHistTpcNClsCrossedRows][eRec][eBefore]->Fill(track.tpcNClsCrossedRows());
      }
      if constexpr (cuts == eAfter) {
        pc.fParticleHist[eHistPt][eRec][eAfter]->Fill(track.pt());
        pc.fParticleHist[eHistPhi][eRec][eAfter]->Fill(track.phi());
        pc.fParticleHist[eHistEta][eRec][eAfter]->Fill(track.eta());
        pc.fParticleHist[eHistCharge][eRec][eAfter]->Fill(track.sign());
        pc.fParticleHist[eHistTpcNClsFound][eRec][eAfter]->Fill(track.tpcNClsFound());
        pc.fParticleHist[eHistDcaXy][eRec][eAfter]->Fill(track.dcaXY());
        pc.fParticleHist[eHistDcaZ][eRec][eAfter]->Fill(track.dcaZ());
        pc.fParticleHist[eHistItsNCls][eRec][eAfter]->Fill(track.itsNCls());
        pc.fParticleHist[eHistItsChi2NCl][eRec][eAfter]->Fill(track.itsChi2NCl());
        pc.fParticleHist[eHistTpcChi2NCl][eRec][eAfter]->Fill(track.tpcChi2NCl());
        pc.fParticleHist[eHistTpcNClsCrossedRows][eRec][eAfter]->Fill(track.tpcNClsCrossedRows());
      }
    }

    if constexpr ((rs == eSim || rs == eRecAndSim) && rm == eMC) {
      if (!track.has_mcParticle()) {
        return;
      }
      auto thisMCParticle = track.mcParticle();
      TParticlePDG* particlePDG = pdg->GetParticle(thisMCParticle.pdgCode());
      float chargeMC = 0.f;
      const int chargeMCUnit = 3;
      if (particlePDG) {
        chargeMC = particlePDG->Charge();
        chargeMC /= chargeMCUnit;
      }
      if constexpr (cuts == eBefore) {
        pc.fParticleHist[eHistPt][eSim][eBefore]->Fill(thisMCParticle.pt());
        pc.fParticleHist[eHistPhi][eSim][eBefore]->Fill(thisMCParticle.phi());
        pc.fParticleHist[eHistEta][eSim][eBefore]->Fill(thisMCParticle.eta());
        if (particlePDG) {
          pc.fParticleHist[eHistCharge][eSim][eBefore]->Fill(chargeMC);
        }
      }
      if constexpr (cuts == eAfter) {
        pc.fParticleHist[eHistPt][eSim][eAfter]->Fill(thisMCParticle.pt());
        pc.fParticleHist[eHistPhi][eSim][eAfter]->Fill(thisMCParticle.phi());
        pc.fParticleHist[eHistEta][eSim][eAfter]->Fill(thisMCParticle.eta());
        if (particlePDG) {
          pc.fParticleHist[eHistCharge][eSim][eAfter]->Fill(chargeMC);
        }
      }
    } // end of if constexpr (rs == eRecAndSim && rm == eMC) {
  } // end of void particleHistFill(T1 const& track)

  template <typename T>
  void obsSafeFill(TProfile* profile, T const& xValue, std::vector<TComplex> const& result)
  {
    const auto denominator = result[1].Re();
    if (denominator > 0.) {
      const auto fillValue = (result[0] / denominator).Re();
      if (fillValue <= 1. && fillValue >= 0.) {
        profile->Fill(xValue, fillValue, denominator);
      }
    }
  }

  template <typename T>
  void obsGapSafeFill(TProfile* profile, T const& xValue, std::vector<float> const& result)
  {
    const auto denominator = result[1];
    if (denominator > 0.) {
      const auto fillValue = result[0] / denominator;
      if (fillValue <= 1. && fillValue >= 0.) {
        profile->Fill(xValue, fillValue, denominator);
      }
    }
  }

  template <ERecSim rs, ERealMC rm, EBeforeAfterCuts cuts, typename T1, typename T2>
  void qaFill(T1 const& collision, T2 const& tracks)
  {
    auto thisCent = chooseCent(collision, tc.fCentralityEstimator);
    auto thisRefMult = chooseMult(collision, tc.fMultiplicityTables);
    if constexpr (rm == eReal) {
      auto cent1 = chooseCent(collision, tc.fCorrCent[0]);
      auto cent2 = chooseCent(collision, tc.fCorrCent[1]);
      if constexpr (cuts == eBefore) {
        qa.fHistMultNContrib[eBefore]->Fill(thisRefMult, collision.numContrib());
        qa.fHistCorrCent[eBefore]->Fill(cent1, cent2);
        if (thisCent >= qa.SelTrackCentInf && thisCent <= qa.SelTrackCentSup) {
          qa.fHistSelTrackHighCent[eBefore]->Fill(tracks.size(), thisCent);
        }
        if (thisCent >= 0. && thisCent <= qa.SelTrackCentInf) {
          qa.fHistSelTrackLowCent[eBefore]->Fill(tracks.size(), thisCent);
        }
        qa.fHistCentRefMult[eBefore]->Fill(thisRefMult, thisCent);
        qa.fHistCorrRefMult[eBefore]->Fill(chooseMult(collision, tc.fCorrRefMult[0]), chooseMult(collision, tc.fCorrRefMult[1]));
      }
      if constexpr (cuts == eAfter) {
        qa.fHistMultNContrib[eAfter]->Fill(thisRefMult, collision.numContrib());
        qa.fHistCorrCent[eAfter]->Fill(cent1, cent2);
        qa.fHistCentRefMult[eAfter]->Fill(thisRefMult, thisCent);
        qa.fHistCorrRefMult[eAfter]->Fill(chooseMult(collision, tc.fCorrRefMult[0]), chooseMult(collision, tc.fCorrRefMult[1]));
      }
    }

    if constexpr (rs == eRecAndSim && rm == eMC) {
      if (!collision.has_mcCollision()) {
        return;
      }
      auto thisMCCollision = collision.mcCollision();
      auto impactParameter = thisMCCollision.impactParameter();
      auto centralityMC = math::PI * impactParameter * impactParameter / tc.fSigmaInel;
      if constexpr (cuts == eBefore) {
        qa.fHistCentralityRecSim[eBefore]->Fill(thisCent, centralityMC);
      }
      if constexpr (cuts == eAfter) {
        qa.fHistCentralityRecSim[eAfter]->Fill(thisCent, centralityMC);
      }
    }
  }

  // *) Define all member functions to be called in the main process* functions:
  template <ERecSim rs, typename T1, typename T2>
  void steer(T1 const& collision, T2 const& tracks)
  {
    // Dry run:
    if (tc.fDryRun) {
      return;
    }
    const auto thisCollCentReal = chooseCent(collision, tc.fCentralityEstimator);

    if (rti.isFirstCollision) {
      rti.thisRunNumber = collision.bc().runNumber();
      misc.fMiscHistRunNumber->SetTitle(Form("%d", rti.thisRunNumber)); // Get run number
      misc.fMiscHistRunNumber->Fill(0.5, rti.thisRunNumber);
      if (tc.fExternalFileSwitch) {
        getHistogramWithWeights<rs>(tc.fFileWithWeights.c_str(), Form("%d", rti.thisRunNumber));
      }
    }

    if (tc.fRunMessageSwitch) {
      if (rti.collisionCounter % rti.RunMessagePeriod == 0) {
        LOGF(info, "Successfully running, run number is %d", rti.thisRunNumber);
        rti.collisionCounter = 0;
      }
      ++rti.collisionCounter;
    }

    // Fill Quality Assurance before cuts
    if (tc.fQualityAssuranceSwitch) {
      qaFill<rs, eReal, eBefore>(collision, tracks);
      qaFill<rs, eMC, eBefore>(collision, tracks);
    }

    // Fill Event Hist before cuts
    eventHistFill<rs, eReal, eBefore>(collision, tracks);
    eventHistFill<rs, eMC, eBefore>(collision, tracks);

    bool passEventCutsReal = eventCuts<rs, eReal>(collision);
    // bool passEventCutsMC = eventCuts<rs, eMC>(collision); // this is currently useless

    // Fill event hist and qa hist after cuts
    if (tc.fMasterCutSwitch && passEventCutsReal) {
      eventHistFill<rs, eReal, eAfter>(collision, tracks);
      eventHistFill<rs, eMC, eAfter>(collision, tracks);
      if (tc.fQualityAssuranceSwitch) {
        qaFill<rs, eReal, eAfter>(collision, tracks);
        qaFill<rs, eMC, eAfter>(collision, tracks);
      }
    }

    auto qVecTableReal = initQVectorsTable(tc.maxCorrelator, tc.maxHarmSum);
    auto qVecTableMC = initQVectorsTable(tc.maxCorrelator, tc.maxHarmSum);
    auto qVecTableIV = initQVectorsTable(tc.maxCorrelator, tc.maxHarmSum);

    std::vector<std::vector<TComplex>> qVecABReal(tc.nObsHarmGapCent, std::vector<TComplex>(2, TComplex(0., 0.)));
    std::vector<std::vector<TComplex>> qVecABMC(tc.nObsHarmGapCent, std::vector<TComplex>(2, TComplex(0., 0.)));
    std::vector<std::vector<float>> weightABReal(tc.nObsHarmGapCent, std::vector<float>(2, 0.f));
    std::vector<std::vector<float>> weightABMC(tc.nObsHarmGapCent, std::vector<float>(2, 0.f));

    if (tc.fInternalValidationSwitch) {
      double psi = intval.fRandGen->Uniform(0, math::TwoPI);
      intval.fIntValFun->SetParameter(0, psi);
    }

    // Main loop over particles:
    int nPassedTrackReal = 0;
    int nPassedTrackMC = 0;
    for (auto const& track : tracks) {
      const float thisPhiRec = track.phi();
      const float thisPt = track.pt();

      if (tc.fInternalValidationSwitch && passEventCutsReal) {
        const float thisPhiIV = intval.fIntValFun->GetRandom();
        updateQVectorsTable(qVecTableIV, thisPhiIV, 1.f);
      }

      std::array<float, eWeightsHistograms_N> thisPhiAndPt = {thisPhiRec, 0.f, thisPt}; // {thisPhiRec, thisPhiSim, thisPt}
      std::array<float, eWeightsHistograms_N> thisWeights = {1.f, 1.f, 1.f};            // {wPhiRec, wPhiSim, wPt}

      bool passesParticleCutsReal = particleCuts<rs, eReal>(track);
      particleHistFill<rs, eReal, eBefore>(track);
      if (tc.fQualityAssuranceSwitch) {
        qa.fHistCentPhi[eBefore]->Fill(thisPhiRec, thisCollCentReal);
      }
      if (tc.fMasterCutSwitch && passEventCutsReal && passesParticleCutsReal) {
        particleHistFill<rs, eReal, eAfter>(track);
        if (tc.fQualityAssuranceSwitch) {
          qa.fHistCentPhi[eAfter]->Fill(thisPhiRec, thisCollCentReal);
        }
        ++nPassedTrackReal;
        if (tc.fExternalFileSwitch) {
          for (int k = 0; k < eWeightsHistograms_N; ++k) {
            if (k != eWPhiSim && ex.fWeights[k]) {
              thisWeights[k] = ex.fWeights[k]->GetBinContent(ex.fWeights[k]->FindBin(thisPhiAndPt[k]));
            }
          }
        }

        const float thisWeightReal = thisWeights[eWPhiRec] * thisWeights[eWPt];
        updateQVectorsTable(qVecTableReal, thisPhiRec, thisWeightReal);
        const auto thisEtaRec = track.eta();
        for (int iCentGap = 0; iCentGap < tc.nObsHarmGapCent; ++iCentGap) {
          updateVecForGap(tc.fObsHarmGapCentVec[iCentGap], qVecABReal[iCentGap], weightABReal[iCentGap], thisPhiRec, thisEtaRec, thisWeightReal);
        }
      }

      if constexpr (rs == eRecAndSim) {
        particleHistFill<rs, eMC, eBefore>(track);
        bool passesParticleCutsMC = particleCuts<rs, eMC>(track);
        if (tc.fMasterCutSwitch && passEventCutsReal && passesParticleCutsMC) {
          particleHistFill<rs, eMC, eAfter>(track);
          ++nPassedTrackMC;

          const auto thisPhiSim = track.mcParticle().phi();
          const auto thisEtaSim = track.mcParticle().eta();
          thisPhiAndPt[eWPhiSim] = thisPhiSim;
          if (tc.fExternalFileSwitch && ex.fWeights[eWPhiSim]) {
            thisWeights[eWPhiSim] = ex.fWeights[eWPhiSim]->GetBinContent(ex.fWeights[eWPhiSim]->FindBin(thisPhiSim));
          }

          const float thisWeightSim = thisWeights[eWPhiSim] * thisWeights[eWPt];
          updateQVectorsTable(qVecTableMC, thisPhiSim, thisWeightSim);
          for (int iCentGap = 0; iCentGap < tc.nObsHarmGapCent; ++iCentGap) {
            updateVecForGap(tc.fObsHarmGapCentVec[iCentGap], qVecABMC[iCentGap], weightABMC[iCentGap], thisPhiSim, thisEtaSim, thisWeightSim);
          }
        }
      } // end of if constexpr (rs == eRecAndSim) {
    } // end of for (auto const& track : tracks) {
    if (tc.fMasterCutSwitch && passEventCutsReal && tc.fQualityAssuranceSwitch) {
      if (thisCollCentReal >= qa.SelTrackCentInf && thisCollCentReal <= qa.SelTrackCentSup) {
        qa.fHistSelTrackHighCent[eAfter]->Fill(nPassedTrackReal, thisCollCentReal);
      }
      if (thisCollCentReal >= 0. && thisCollCentReal <= qa.SelTrackCentInf) {
        qa.fHistSelTrackLowCent[eAfter]->Fill(nPassedTrackReal, thisCollCentReal);
      }
    }

    if (tc.fMasterCutSwitch && passEventCutsReal) {
      std::vector<TComplex> result(2, TComplex(0., 0.));
      std::vector<float> resultGap(2, 0.f);

      if constexpr (rs == eRec || rs == eRecAndSim) {
        for (int i = 0; i < tc.nObsHarmCent; ++i) {
          const int nCorr = static_cast<int>(tc.fObsHarmCentVec[i].size());
          if (nPassedTrackReal >= nCorr) {
            result = recursion(nCorr, qVecTableReal, tc.fObsHarmCentVec[i]);
            obsSafeFill(obs.fCent[i][eRec], thisCollCentReal, result);
          }
        }
        for (int iCentGap = 0; iCentGap < tc.nObsHarmGapCent; ++iCentGap) {
          const int nCorr = 2;
          if (nPassedTrackReal >= nCorr) {
            resultGap = {static_cast<float>((qVecABReal[iCentGap][0] * qVecABReal[iCentGap][1]).Re()), weightABReal[iCentGap][0] * weightABReal[iCentGap][1]};
            obsGapSafeFill(obs.fCentGap[iCentGap][eRec], thisCollCentReal, resultGap);
          }
        }
        if constexpr (rs == eRecAndSim) {
          for (int i = 0; i < tc.nObsHarmMult; ++i) {
            const int nCorr = static_cast<int>(tc.fObsHarmMultVec[i].size());
            if (nPassedTrackReal >= nCorr) {
              result = recursion(nCorr, qVecTableReal, tc.fObsHarmMultVec[i]);
              obsSafeFill(obs.fMult[i][eRec], nPassedTrackReal, result);
            }
          }
        } // end of if constexpr (rs == eRecAndSim) {
      } // end of if constexpr (rs == eRec || rs == eRecAndSim) {

      if constexpr (rs == eSim || rs == eRecAndSim) {
        const auto impactParam = collision.mcCollision().impactParameter();
        const auto thisCollCentMC = math::PI * impactParam * impactParam / tc.fSigmaInel;

        for (int i = 0; i < tc.nObsHarmCent; ++i) {
          const int nCorr = static_cast<int>(tc.fObsHarmCentVec[i].size());
          if (nPassedTrackMC >= nCorr) {
            result = recursion(nCorr, qVecTableMC, tc.fObsHarmCentVec[i]);
            obsSafeFill(obs.fCent[i][eSim], thisCollCentMC, result);
          }
        }
        for (int i = 0; i < tc.nObsHarmMult; ++i) {
          const int nCorr = static_cast<int>(tc.fObsHarmMultVec[i].size());
          if (nPassedTrackMC >= nCorr) {
            result = recursion(nCorr, qVecTableMC, tc.fObsHarmMultVec[i]);
            obsSafeFill(obs.fMult[i][eSim], nPassedTrackMC, result);
          }
        }
        for (int iCentGap = 0; iCentGap < tc.nObsHarmGapCent; ++iCentGap) {
          const int nCorr = 2;
          if (nPassedTrackMC >= nCorr) {
            resultGap = {static_cast<float>((qVecABMC[iCentGap][0] * qVecABMC[iCentGap][1]).Re()), weightABMC[iCentGap][0] * weightABMC[iCentGap][1]};
            obsGapSafeFill(obs.fCentGap[iCentGap][eSim], thisCollCentMC, resultGap);
          }
        }
      } // end of if constexpr (rs == eSim || rs == eRecAndSim) {

      if (tc.fInternalValidationSwitch) {
        std::vector<std::vector<int>> harmonicIV = {{-2, 2}, {-3, 3}, {-4, 4}};
        for (int iv = 0; iv < eIntValHarmonics_N; ++iv) {
          std::vector<TComplex> resultIntVal = recursion(2, qVecTableIV, harmonicIV[iv]);
          obsSafeFill(intval.fProfIntVal[iv], thisCollCentReal, resultIntVal);
        }
      } // end of if (tc.fInternalValidationSwitch) {
    } // end of if (tc.fMasterCutSwitch) {

    rti.isFirstCollision = false; // Now the first collision ends
  } // end of template <ERecSim rs, typename T1, typename T2> void steer(T1 const& collision, T2 const& tracks) {

  // *) Initialize and book all objects:
  void init(InitContext&)
  {
    // *) Set automatically what to process, from an implicit variable "doprocessSomEProcessName" within a PROCESS_SWITCH clause:
    tc.fProcess[eProcessRec] = doprocessRec;
    tc.fProcess[eProcessRecSim] = doprocessRecSim;
    tc.fProcess[eProcessSim] = doprocessSim;

    // *) Set runtime info
    rti.isFirstCollision = true;
    rti.collisionCounter = 0;
    rti.thisRunNumber = 0;

    // *) Set colors
    std::vector<int> fillColor(eBeforeAfterCuts_N);
    fillColor[eBefore] = kRed - 10;
    fillColor[eAfter] = kGreen - 10;

    std::vector<int> lineColor(eBeforeAfterCuts_N);
    lineColor[eBefore] = kRed;
    lineColor[eAfter] = kGreen;

    // *) Configure your task using configurables in the json file:
    tc.fDryRun = cfDryRun;
    tc.fCentralityEstimator = cfCentralityEstimator;
    tc.fMultiplicityTables = cfMultiplicityTables;
    tc.fOccupancyEstimator = cfOccupancyEstimator;

    tc.fExternalFileSwitch = cfExternalFileSwitch;
    tc.fFileWithWeights = cfFileWithWeights;

    tc.fMasterCutSwitch = cfMasterCutSwitch;

    tc.fEventCutSwitch = cfEventCutSwitch.value;
    tc.fVertexZCutRange = cfVertexZCutRange.value;
    tc.fCentCutRange = cfCentCutRange.value;
    tc.fNContribCutInf = cfNContribCutInf;
    tc.fOccupancyCutSup = cfOccupancyCutSup;
    tc.fCorrCent = cfCorrCent.value;
    tc.fCorrRefMult = cfCorrRefMult.value;
    tc.fCorrCentCutPercentage = cfCorrCentCutPercentage;
    tc.fMultNContribBounds = cfMultNContribBound.value;
    tc.fCorrRefMultBounds = cfCorrRefMultBound.value;
    tc.fCentRefMultBounds = cfCentRefMultBound.value;

    tc.fParticleCutSwitch = cfParticleCutSwitch.value;
    tc.fPtCutRange = cfPtCutRange.value;
    tc.fEtaCutRange = cfEtaCutRange.value;
    tc.fTpcNClsFoundInf = cfTpcNClsFoundInf;
    tc.fItsNClsInf = cfItsNClsInf;
    tc.fTpcNClsCrossedRowsInf = cfTpcNClsCrossedRowsInf;
    tc.fDcaXyCutRange = cfDcaXyCutRange.value;
    tc.fDcaZCutRange = cfDcaZCutRange.value;
    tc.fTpcChi2NClSup = cfTpcChi2NClSup;
    tc.fItsChi2NClSup = cfItsChi2NClSup;

    tc.fEtaGap = cfEtaGap;
    tc.fSigmaInel = cfSigmaInel;
    tc.fRngSeed = cfRngSeed;
    tc.fQualityAssuranceSwitch = cfQualityAssuranceSwitch;
    tc.fRunMessageSwitch = cfRunMessageSwitch;
    tc.fInternalValidationSwitch = cfInternalValidationSwitch;
    tc.fIvHarmonics = cfIvHarmonics.value;
    tc.fChooseCharge = cfChooseCharge;
    tc.fObsHarmCentStr = cfObsHarmCent.value;
    tc.fObsHarmMultStr = cfObsHarmMult.value;
    tc.fObsHarmGapCentStr = cfObsHarmGapCent.value;
    tc.fPeripheralInf = cfPeripheralInf;

    for (const auto& cutSwitch : tc.fEventCutSwitch) {
      if (cutSwitch.ends_with("Sel8")) {
        tc.fEventCutOrdering.push_back(static_cast<int>(eSel8Cut));
      } else if (cutSwitch.ends_with("IsGoodITSLayersAll")) {
        tc.fEventCutOrdering.push_back(static_cast<int>(eIsGoodITSLayersAll));
      } else if (cutSwitch.ends_with("NoCollInTimeRangeStandard")) {
        tc.fEventCutOrdering.push_back(static_cast<int>(eNoCollInTimeRangeStandard));
      } else if (cutSwitch.ends_with("NoCollInRofStandard")) {
        tc.fEventCutOrdering.push_back(static_cast<int>(eNoCollInRofStandard));
      } else if (cutSwitch.ends_with("IsGoodZvtxFT0vsPV")) {
        tc.fEventCutOrdering.push_back(static_cast<int>(eIsGoodZvtxFT0vsPV));
      } else if (cutSwitch.ends_with("NoHighMultCollInPrevRof")) {
        tc.fEventCutOrdering.push_back(static_cast<int>(eNoHighMultCollInPrevRof));
      } else if (cutSwitch.ends_with("NoSameBunchPileUp")) {
        tc.fEventCutOrdering.push_back(static_cast<int>(eNoSameBunchPileUp));
      } else if (cutSwitch.ends_with("IsVertexITSTPC")) {
        tc.fEventCutOrdering.push_back(static_cast<int>(eIsVertexITSTPC));
      } else if (cutSwitch.ends_with("Centrality")) {
        tc.fEventCutOrdering.push_back(static_cast<int>(eCentCut));
      } else if (cutSwitch.ends_with("VertexZ")) {
        tc.fEventCutOrdering.push_back(static_cast<int>(eVertexZCut));
      } else if (cutSwitch.ends_with("NumContrib")) {
        tc.fEventCutOrdering.push_back(static_cast<int>(eNContribCut));
      } else if (cutSwitch.ends_with("Occupancy")) {
        tc.fEventCutOrdering.push_back(static_cast<int>(eOccupancyCut));
      } else if (cutSwitch.ends_with("CorrCent")) {
        tc.fEventCutOrdering.push_back(static_cast<int>(eCorrCentCut));
      } else if (cutSwitch.ends_with("MultNContrib")) {
        tc.fEventCutOrdering.push_back(static_cast<int>(eMultNContribCut));
      } else if (cutSwitch.ends_with("CorrRefMult")) {
        tc.fEventCutOrdering.push_back(static_cast<int>(eCorrRefMultCut));
      } else if (cutSwitch.ends_with("CentRefMult")) {
        tc.fEventCutOrdering.push_back(static_cast<int>(eCentRefMultCut));
      }
    }

    for (const auto& cutSwitch : tc.fParticleCutSwitch) {
      if (cutSwitch.ends_with("Pt")) {
        tc.fParticleCutOrdering.push_back(static_cast<int>(ePtCut));
      } else if (cutSwitch.ends_with("Charge")) {
        tc.fParticleCutOrdering.push_back(static_cast<int>(eChargeCut));
      } else if (cutSwitch.ends_with("Eta")) {
        tc.fParticleCutOrdering.push_back(static_cast<int>(eEtaCut));
      } else if (cutSwitch.ends_with("TpcNClsFound")) {
        tc.fParticleCutOrdering.push_back(static_cast<int>(eTpcNClsFoundCut));
      } else if (cutSwitch.ends_with("DcaXy")) {
        tc.fParticleCutOrdering.push_back(static_cast<int>(eDcaXyCut));
      } else if (cutSwitch.ends_with("DcaZ")) {
        tc.fParticleCutOrdering.push_back(static_cast<int>(eDcaZCut));
      } else if (cutSwitch.ends_with("ItsNCls")) {
        tc.fParticleCutOrdering.push_back(static_cast<int>(eItsNClsCut));
      } else if (cutSwitch.ends_with("TpcNClsCrossedRows")) {
        tc.fParticleCutOrdering.push_back(static_cast<int>(eTpcNClsCrossedRowsCut));
      } else if (cutSwitch.ends_with("TpcChi2NCl")) {
        tc.fParticleCutOrdering.push_back(static_cast<int>(eTpcChi2NClCut));
      } else if (cutSwitch.ends_with("ItsChi2NCl")) {
        tc.fParticleCutOrdering.push_back(static_cast<int>(eItsChi2NClCut));
      }
    }

    // *) Book base list:
    auto* temp = new TList();
    temp->SetOwner(true);
    fBaseList.setObject(temp);

    // *) Book and nest all other TLists:
    // *) Book External Hist List
    if (tc.fExternalFileSwitch) {
      ex.fExternalHistogramsList = new TList();
      ex.fExternalHistogramsList->SetName("ExternalHistograms");
      ex.fExternalHistogramsList->SetOwner(true);
      fBaseList->Add(ex.fExternalHistogramsList);
    }

    // *) Book MiscHistograms TLists:
    misc.fMiscHistList = new TList();
    misc.fMiscHistList->SetName("MiscHistograms");
    misc.fMiscHistList->SetOwner(true);
    fBaseList->Add(misc.fMiscHistList);

    misc.fMiscHistRunNumber = new TProfile("[eRunNumber]", "to be set", 1, 0, 1);
    misc.fMiscHistRunNumber->SetStats(false);
    misc.fMiscHistRunNumber->GetXaxis()->SetBinLabel(1, "RunNumber");
    misc.fMiscHistList->Add(misc.fMiscHistRunNumber);

    if (doprocessRec || doprocessRecSim) {
      misc.fMiscEventCutsCounter[eRec] = new TH1D("[eEventCutsCounter][eRec]", "Event Level Cuts Counter for Reconstructed Data (Sequential)", eEventCuts_N, 0, eEventCuts_N);
      misc.fMiscEventCutsCounter[eRec]->SetStats(false);
      for (int i = 1; i <= eEventCuts_N; ++i) {
        misc.fMiscEventCutsCounter[eRec]->GetXaxis()->SetBinLabel(i, tc.fEventCutSwitch[i - 1].c_str());
      }
      misc.fMiscHistList->Add(misc.fMiscEventCutsCounter[eRec]);

      misc.fMiscParticleCutsCounter[eRec] = new TH1D("[eParticleCutsCounter][eRec]", "Particle Level Cuts Counter for Reconstructed Data (Sequential)", eParticleCuts_N, 0, eParticleCuts_N);
      misc.fMiscParticleCutsCounter[eRec]->SetStats(false);
      for (int i = 1; i <= eParticleCuts_N; ++i) {
        misc.fMiscParticleCutsCounter[eRec]->GetXaxis()->SetBinLabel(i, tc.fParticleCutSwitch[i - 1].c_str());
      }
      misc.fMiscHistList->Add(misc.fMiscParticleCutsCounter[eRec]);
    }

    if (doprocessSim || doprocessRecSim) {
      misc.fMiscEventCutsCounter[eSim] = new TH1D("[eEventCutsCounter][eSim]", "Event Level Cuts Counter for Simulated Data (Sequential)", eEventCuts_N, 0, eEventCuts_N);
      misc.fMiscEventCutsCounter[eSim]->SetStats(false);
      for (int i = 1; i <= eEventCuts_N; ++i) {
        misc.fMiscEventCutsCounter[eSim]->GetXaxis()->SetBinLabel(i, tc.fEventCutSwitch[i - 1].c_str());
      }
      misc.fMiscHistList->Add(misc.fMiscEventCutsCounter[eSim]);

      misc.fMiscParticleCutsCounter[eSim] = new TH1D("[eParticleCutsCounter][eSim]", "Particle Level Cuts Counter for Simulated Data (Sequential)", eParticleCuts_N, 0, eParticleCuts_N);
      misc.fMiscParticleCutsCounter[eSim]->SetStats(false);
      for (int i = 1; i <= eParticleCuts_N; ++i) {
        misc.fMiscParticleCutsCounter[eSim]->GetXaxis()->SetBinLabel(i, tc.fParticleCutSwitch[i - 1].c_str());
      }
      misc.fMiscHistList->Add(misc.fMiscParticleCutsCounter[eSim]);
    }

    // *) Book particle TLists:
    pc.fParticleHistList = new TList();
    pc.fParticleHistList->SetName("ParticleHistograms");
    pc.fParticleHistList->SetOwner(true);
    fBaseList->Add(pc.fParticleHistList); // any nested TList in the base TList appears as a subdir in the output ROOT file

    std::vector<std::vector<float>> lParticleHistBins(eParticleHistograms_N);
    lParticleHistBins[eHistPt] = cfPtBins.value;
    lParticleHistBins[eHistPhi] = cfPhiBins.value;
    lParticleHistBins[eHistEta] = cfEtaBins.value;
    lParticleHistBins[eHistCharge] = {5, -2.5, 2.5};
    lParticleHistBins[eHistTpcNClsFound] = cfTpcNClsFoundBins.value;
    lParticleHistBins[eHistDcaXy] = cfDcaXyBins.value;
    lParticleHistBins[eHistDcaZ] = cfDcaZBins.value;
    lParticleHistBins[eHistItsNCls] = cfItsNClsBins.value;
    lParticleHistBins[eHistItsChi2NCl] = cfItsChi2NClBins.value;
    lParticleHistBins[eHistTpcChi2NCl] = cfTpcChi2NClBins.value;
    lParticleHistBins[eHistTpcNClsCrossedRows] = cfTpcNClsCrossedRowsBins.value;

    if (doprocessRec || doprocessRecSim) {
      for (int i = 0; i < eParticleHistograms_N; ++i) {
        const auto& bins = lParticleHistBins[i];
        for (int ba = 0; ba < eBeforeAfterCuts_N; ++ba) {
          if (!tc.fMasterCutSwitch && ba == eAfter) {
            continue;
          }
          pc.fParticleHist[i][eRec][ba] = new TH1F(Form("[%s][eRec][%s]", ParticleHistNames[i], CutsNames[ba]), Form("%s Distribution for Reconstructed Particles %s Cuts", ParticleHistTitles[i], CutsTitles[ba]), static_cast<int>(bins[0]), bins[1], bins[2]);
          pc.fParticleHist[i][eRec][ba]->GetXaxis()->SetTitle(Form("%s", ParticleHistTitles[i]));
          pc.fParticleHist[i][eRec][ba]->SetColors(lineColor[ba], -1, fillColor[ba]);
          pc.fParticleHistList->Add(pc.fParticleHist[i][eRec][ba]);
        } // end of for (int ba = 0; ba < eBeforeAfterCuts_N; ++ba) {
      }
    } // end of if (doprocessRec || doprocessRecSim) {

    if (doprocessSim || doprocessRecSim) {
      for (int i = 0; i < eParticleHistograms_N; ++i) {
        if (i == eHistTpcNClsFound || i == eHistDcaXy || i == eHistDcaZ || i == eHistItsNCls || i == eHistItsChi2NCl || i == eHistTpcChi2NCl || i == eHistTpcNClsCrossedRows) {
          continue;
        }
        const auto& bins = lParticleHistBins[i];
        for (int ba = 0; ba < eBeforeAfterCuts_N; ++ba) {
          if (!tc.fMasterCutSwitch && ba == eAfter) {
            continue;
          }
          pc.fParticleHist[i][eSim][ba] = new TH1F(Form("[%s][eSim][%s]", ParticleHistNames[i], CutsNames[ba]), Form("%s Distribution for Simulated Particles %s Cuts", ParticleHistTitles[i], CutsTitles[ba]), static_cast<int>(bins[0]), bins[1], bins[2]);
          pc.fParticleHist[i][eSim][ba]->GetXaxis()->SetTitle(Form("%s", ParticleHistTitles[i]));
          pc.fParticleHist[i][eSim][ba]->SetColors(lineColor[ba], -1, fillColor[ba]);
          pc.fParticleHistList->Add(pc.fParticleHist[i][eSim][ba]);
        } // end of for (int ba = 0; ba < eBeforeAfterCuts_N; ++ba) {
      }
    } // end of if (doprocessSim || doprocessRecSim) {

    // *) Book event-level histograms
    ec.fEventHistList = new TList();
    ec.fEventHistList->SetName("EventHistograms");
    ec.fEventHistList->SetOwner(true);
    fBaseList->Add(ec.fEventHistList);

    for (auto const& str : cfRefMultBins.value) {
      tc.fRefMultBins.push_back(strToVecFloat(str));
    }

    std::vector<std::vector<float>> lEventHistBins(eEventHistograms_N);
    lEventHistBins[eHistCentrality] = cfCentBins.value;
    lEventHistBins[eHistMult] = cfMultBins.value;
    lEventHistBins[eHistRefMult] = tc.fRefMultBins[tc.fMultiplicityTables];
    lEventHistBins[eHistVertexX] = cfVxBins.value;
    lEventHistBins[eHistVertexY] = cfVyBins.value;
    lEventHistBins[eHistVertexZ] = cfVzBins.value;
    lEventHistBins[eHistImpactParameter] = cfIpBins.value;
    lEventHistBins[eHistNumContrib] = cfNumContribBins.value;
    lEventHistBins[eHistOccupancy] = cfOccuBins.value;

    if (doprocessRec || doprocessRecSim) {
      for (int i = 0; i < eEventHistograms_N; ++i) {
        if (i == eHistImpactParameter) { // no impact parameter for Rec
          continue;
        }
        const auto& bins = lEventHistBins[i];
        for (int ba = 0; ba < eBeforeAfterCuts_N; ++ba) {
          if (!tc.fMasterCutSwitch && ba == eAfter) {
            continue;
          }
          ec.fEventHist[i][eRec][ba] = new TH1F(Form("[%s][eRec][%s]", EventHistNames[i], CutsNames[ba]), Form("%s (Reconstructed) %s Cuts", EventHistTitles[i], CutsTitles[ba]), static_cast<int>(bins[0]), bins[1], bins[2]);
          ec.fEventHist[i][eRec][ba]->GetXaxis()->SetTitle(Form("%s", EventHistTitles[i]));
          ec.fEventHist[i][eRec][ba]->SetColors(lineColor[ba], -1, fillColor[ba]);
          ec.fEventHistList->Add(ec.fEventHist[i][eRec][ba]);
        } // end of for (int ba = 0; ba < eBeforeAfterCuts_N; ++ba) {
      } // end of for (int i = 0; i < eEventHistograms_N; ++i) {
      ec.fEventHist[eHistCentrality][eRec][eBefore]->GetXaxis()->SetTitle(Form("%s (%s)", EventHistTitles[eHistCentrality], CentralityEstimatorNames[tc.fCentralityEstimator]));
      ec.fEventHist[eHistCentrality][eRec][eAfter]->GetXaxis()->SetTitle(Form("%s (%s)", EventHistTitles[eHistCentrality], CentralityEstimatorNames[tc.fCentralityEstimator]));
      ec.fEventHist[eHistRefMult][eRec][eBefore]->GetXaxis()->SetTitle(Form("%s (%s)", EventHistTitles[eHistRefMult], MultiplicityTablesNames[tc.fMultiplicityTables]));
      ec.fEventHist[eHistRefMult][eRec][eAfter]->GetXaxis()->SetTitle(Form("%s (%s)", EventHistTitles[eHistRefMult], MultiplicityTablesNames[tc.fMultiplicityTables]));
      ec.fEventHist[eHistOccupancy][eRec][eBefore]->GetXaxis()->SetTitle(Form("%s (%s)", EventHistTitles[eHistOccupancy], OccupancyEstimatorNames[tc.fOccupancyEstimator]));
      ec.fEventHist[eHistOccupancy][eRec][eAfter]->GetXaxis()->SetTitle(Form("%s (%s)", EventHistTitles[eHistOccupancy], OccupancyEstimatorNames[tc.fOccupancyEstimator]));
    } // end of if (doprocessRec || doprocessRecSim) {

    if (doprocessSim || doprocessRecSim) {
      for (int i = 0; i < eEventHistograms_N; ++i) {
        if (i == eHistRefMult || i == eHistNumContrib || i == eHistOccupancy) { // no RefMult for Sim
          continue;
        }
        const auto& bins = lEventHistBins[i];
        for (int ba = 0; ba < eBeforeAfterCuts_N; ++ba) {
          if (!tc.fMasterCutSwitch && ba == eAfter) {
            continue;
          }
          ec.fEventHist[i][eSim][ba] = new TH1F(Form("[%s][eSim][%s]", EventHistNames[i], CutsNames[ba]), Form("%s (Simulated) %s Cuts", EventHistTitles[i], CutsTitles[ba]), static_cast<int>(bins[0]), bins[1], bins[2]);
          ec.fEventHist[i][eSim][ba]->GetXaxis()->SetTitle(Form("%s", EventHistTitles[i]));
          ec.fEventHist[i][eSim][ba]->SetColors(lineColor[ba], -1, fillColor[ba]);
          ec.fEventHistList->Add(ec.fEventHist[i][eSim][ba]);
        } // end of for (int ba = 0; ba < eBeforeAfterCuts_N; ++ba) {
      } // end of for (int i = 0; i < eEventHistograms_N; ++i) {
      ec.fEventHist[eHistCentrality][eSim][eBefore]->GetXaxis()->SetTitle(Form("%s (calculated from I.P.)", EventHistTitles[eHistCentrality]));
      ec.fEventHist[eHistCentrality][eSim][eAfter]->GetXaxis()->SetTitle(Form("%s (calculated from I.P.)", EventHistTitles[eHistCentrality]));
    } // end of if (doprocessSim || doprocessRecSim) {

    // *) Book observales TLists:
    for (auto const& str : tc.fObsHarmCentStr) {
      tc.fObsHarmCentVec.push_back(strToVecInt(str));
    }
    for (auto const& str : tc.fObsHarmGapCentStr) {
      tc.fObsHarmGapCentVec.push_back(strToVecInt(str));
    }
    for (auto const& str : tc.fObsHarmMultStr) {
      tc.fObsHarmMultVec.push_back(strToVecInt(str));
    }
    tc.nObsHarmCent = static_cast<int>(tc.fObsHarmCentStr.size());
    tc.nObsHarmGapCent = static_cast<int>(tc.fObsHarmGapCentStr.size());
    tc.nObsHarmMult = static_cast<int>(tc.fObsHarmMultStr.size());

    obs.fCent.resize(tc.nObsHarmCent, {nullptr, nullptr});
    obs.fCentGap.resize(tc.nObsHarmGapCent, {nullptr, nullptr});
    obs.fMult.resize(tc.nObsHarmMult, {nullptr, nullptr});

    const std::vector<int> allNCorrelator = {tc.nObsHarmCent, tc.nObsHarmGapCent, tc.nObsHarmMult};
    const std::vector<std::vector<std::vector<int>>> allHarm = {tc.fObsHarmCentVec, tc.fObsHarmGapCentVec, tc.fObsHarmMultVec};
    for (std::size_t i = 0; i < allNCorrelator.size(); ++i) {
      tc.maxCorrelator = std::max(tc.maxCorrelator, allNCorrelator[i]);
      for (std::size_t j = 0; j < allHarm[i].size(); ++j) {
        int sum = 0;
        for (int const& harmonic : allHarm[i][j]) {
          sum += std::abs(harmonic);
        }
        tc.maxHarmSum = std::max(tc.maxHarmSum, sum);
      }
    }

    const std::vector<double> defaultCentBoundaries = {0., 5., 10., 20., 30., 40., 50., 60., 70., 80.};
    const int nDefaultCentBins = defaultCentBoundaries.size() - 1;
    for (auto const& str : cfObsSelTrackBins.value) {
      tc.fObsSelTrackBins.push_back(strToVecFloat(str));
    }

    obs.fObservablesCentList = new TList();
    obs.fObservablesCentList->SetName("ObservablesCent");
    obs.fObservablesCentList->SetOwner(true);
    fBaseList->Add(obs.fObservablesCentList);

    if (doprocessRec || doprocessRecSim) {
      for (int i = 0; i < tc.nObsHarmCent; ++i) {
        obs.fCent[i][eRec] = new TProfile(Form("fCent[%s][eRec]", tc.fObsHarmCentStr[i].c_str()), Form("#LT#LT%d#GT#GT_{%s} for Reconstructed Data after Cuts", static_cast<int>(tc.fObsHarmCentVec[i].size()), tc.fObsHarmCentStr[i].c_str()), nDefaultCentBins, defaultCentBoundaries.data());
        obs.fCent[i][eRec]->GetXaxis()->SetTitle(Form("Centrality (%s)", CentralityEstimatorNames[tc.fCentralityEstimator]));
        obs.fCent[i][eRec]->GetYaxis()->SetTitle(Form("#LT#LT%d#GT#GT_{%s}", static_cast<int>(tc.fObsHarmCentVec[i].size()), tc.fObsHarmCentStr[i].c_str()));
        obs.fCent[i][eRec]->SetStats(false);
        obs.fCent[i][eRec]->Sumw2();
        obs.fObservablesCentList->Add(obs.fCent[i][eRec]);
      }
      for (int i = 0; i < tc.nObsHarmGapCent; ++i) {
        obs.fCentGap[i][eRec] = new TProfile(Form("fCentGap[%s][eRec]", tc.fObsHarmGapCentStr[i].c_str()), Form("#LT#LT2#GT#GT_{%s} |#Delta #eta| > %.2f for Reconstructed Data after Cuts", tc.fObsHarmGapCentStr[i].c_str(), tc.fEtaGap), nDefaultCentBins, defaultCentBoundaries.data());
        obs.fCentGap[i][eRec]->GetXaxis()->SetTitle(Form("Centrality (%s)", CentralityEstimatorNames[tc.fCentralityEstimator]));
        obs.fCentGap[i][eRec]->GetYaxis()->SetTitle(Form("#LT#LT2#GT#GT_{%s}", tc.fObsHarmGapCentStr[i].c_str()));
        obs.fCentGap[i][eRec]->SetStats(false);
        obs.fCentGap[i][eRec]->Sumw2();
        obs.fObservablesCentList->Add(obs.fCentGap[i][eRec]);
      }
    }

    if (doprocessSim || doprocessRecSim) {
      obs.fObservablesMultList = new TList();
      obs.fObservablesMultList->SetName("ObservablesMult");
      obs.fObservablesMultList->SetOwner(true);
      fBaseList->Add(obs.fObservablesMultList);
      for (int i = 0; i < tc.nObsHarmCent; ++i) {
        obs.fCent[i][eSim] = new TProfile(Form("fCent[%s][eSim]", tc.fObsHarmCentStr[i].c_str()), Form("#LT#LT%d#GT#GT_{%s} for Simulated Data after Cuts", static_cast<int>(tc.fObsHarmCentVec[i].size()), tc.fObsHarmCentStr[i].c_str()), nDefaultCentBins, defaultCentBoundaries.data());
        obs.fCent[i][eSim]->GetXaxis()->SetTitle(Form("Centrality (calculated from I.P.)"));
        obs.fCent[i][eSim]->GetYaxis()->SetTitle(Form("#LT#LT%d#GT#GT_{%s}", static_cast<int>(tc.fObsHarmCentVec[i].size()), tc.fObsHarmCentStr[i].c_str()));
        obs.fCent[i][eSim]->SetStats(false);
        obs.fCent[i][eSim]->Sumw2();
        obs.fObservablesCentList->Add(obs.fCent[i][eSim]);
      }
      for (int i = 0; i < tc.nObsHarmGapCent; ++i) {
        obs.fCentGap[i][eSim] = new TProfile(Form("fCentGap[%s][eSim]", tc.fObsHarmGapCentStr[i].c_str()), Form("#LT#LT2#GT#GT_{%s} |#Delta #eta| > %.2f for Simulated Data after Cuts", tc.fObsHarmGapCentStr[i].c_str(), tc.fEtaGap), nDefaultCentBins, defaultCentBoundaries.data());
        obs.fCentGap[i][eSim]->GetXaxis()->SetTitle("Centrality (calculated from I.P.)");
        obs.fCentGap[i][eSim]->GetYaxis()->SetTitle(Form("#LT#LT2#GT#GT_{%s}", tc.fObsHarmGapCentStr[i].c_str()));
        obs.fCentGap[i][eSim]->SetStats(false);
        obs.fCentGap[i][eSim]->Sumw2();
        obs.fObservablesCentList->Add(obs.fCentGap[i][eSim]);
      }
      for (int i = 0; i < tc.nObsHarmMult; ++i) {
        obs.fMult[i][eSim] = new TProfile(Form("fMult[%s][eSim]", tc.fObsHarmMultStr[i].c_str()), Form("#LT#LT%d#GT#GT_{%s} for Simulated Data after Cuts", static_cast<int>(tc.fObsHarmMultVec[i].size()), tc.fObsHarmMultStr[i].c_str()), static_cast<int>(tc.fObsSelTrackBins[1][0]), tc.fObsSelTrackBins[1][1], tc.fObsSelTrackBins[1][2]);
        obs.fMult[i][eSim]->GetXaxis()->SetTitle("Number of selected tracks");
        obs.fMult[i][eSim]->SetStats(false);
        obs.fMult[i][eSim]->GetYaxis()->SetTitle(Form("#LT#LT%d#GT#GT_{%s}", static_cast<int>(tc.fObsHarmMultVec[i].size()), tc.fObsHarmMultStr[i].c_str()));
        obs.fObservablesMultList->Add(obs.fMult[i][eSim]);
        if (doprocessRecSim) {
          obs.fMult[i][eRec] = new TProfile(Form("fMult[%s][eRec]", tc.fObsHarmMultStr[i].c_str()), Form("#LT#LT%d#GT#GT_{%s} for Reconstructed Data after Cuts", static_cast<int>(tc.fObsHarmMultVec[i].size()), tc.fObsHarmMultStr[i].c_str()), static_cast<int>(tc.fObsSelTrackBins[1][0]), tc.fObsSelTrackBins[1][1], tc.fObsSelTrackBins[1][2]);
          obs.fMult[i][eRec]->GetXaxis()->SetTitle("Number of selected tracks");
          obs.fMult[i][eRec]->SetStats(false);
          obs.fMult[i][eRec]->Sumw2();
          obs.fMult[i][eRec]->GetYaxis()->SetTitle(Form("#LT#LT%d#GT#GT_{%s}", static_cast<int>(tc.fObsHarmMultVec[i].size()), tc.fObsHarmMultStr[i].c_str()));
          obs.fObservablesMultList->Add(obs.fMult[i][eRec]);
        }
      }
    }

    // *) Book and QA TLists:
    if (tc.fQualityAssuranceSwitch) {
      qa.fQualityAssuranceList = new TList();
      qa.fQualityAssuranceList->SetName("QualityAssurance");
      qa.fQualityAssuranceList->SetOwner(true);
      fBaseList->Add(qa.fQualityAssuranceList);

      if (doprocessRec || doprocessRecSim) {
        const auto& nContribBins = lEventHistBins[eHistNumContrib];
        const auto& refMultBins = lEventHistBins[eHistRefMult];
        const auto& centBins = lEventHistBins[eHistCentrality];
        const std::vector<double> qaSelTrackHighCentBoundaries = {50.f, 60.f, 70.f, 80.f};
        const std::vector<double> qaSelTrackLowCentBoundaries = {0.f, 5.f, 10.f, 20.f, 30.f, 40.f, 50.f};
        const int nQaSelTrackHighCentBins = qaSelTrackHighCentBoundaries.size() - 1;
        const int nQaSelTrackLowCentBins = qaSelTrackLowCentBoundaries.size() - 1;

        tc.fQASelTrackBins.reserve(cfQaSelTrackBins.value.size());
        for (auto const& str : cfQaSelTrackBins.value) {
          tc.fQASelTrackBins.push_back(strToVecFloat(str));
        }

        for (int i = 0; i < eBeforeAfterCuts_N; ++i) {
          qa.fHistMultNContrib[i] = new TH2F(Form("fHistMultNContrib[%s]", CutsNames[i]), Form("refMult vs. nContributors %s Cuts", CutsNames[i]), static_cast<int>(refMultBins[0]), refMultBins[1], refMultBins[2], static_cast<int>(nContribBins[0]), nContribBins[1], nContribBins[2]);
          qa.fHistMultNContrib[i]->GetXaxis()->SetTitle(Form("Reference Multiplicity (%s)", MultiplicityTablesNames[tc.fMultiplicityTables]));
          qa.fHistMultNContrib[i]->GetYaxis()->SetTitle("Number of contributors");
          qa.fHistMultNContrib[i]->SetStats(false);
          qa.fQualityAssuranceList->Add(qa.fHistMultNContrib[i]);

          qa.fHistCorrCent[i] = new TH2F(Form("fHistCorrCent[%s]", CutsNames[i]), Form("Centrality (%s) vs. Centrality (%s) %s Cuts", CentralityEstimatorNames[tc.fCorrCent[0]], CentralityEstimatorNames[tc.fCorrCent[1]], CutsNames[i]), static_cast<int>(centBins[0]), centBins[1], centBins[2], static_cast<int>(centBins[0]), centBins[1], centBins[2]);
          qa.fHistCorrCent[i]->GetXaxis()->SetTitle(Form("Centrality (%s)", CentralityEstimatorNames[tc.fCorrCent[0]]));
          qa.fHistCorrCent[i]->GetYaxis()->SetTitle(Form("Centrality (%s)", CentralityEstimatorNames[tc.fCorrCent[1]]));
          qa.fHistCorrCent[i]->SetStats(false);
          qa.fQualityAssuranceList->Add(qa.fHistCorrCent[i]);

          qa.fHistSelTrackHighCent[i] = new TH2F(Form("fHistSelTrackHighCent[%s]", CutsNames[i]), Form("Selected Tracks in 50-80%% %s cuts", CutsNames[i]), static_cast<int>(tc.fQASelTrackBins[i][0]), tc.fQASelTrackBins[i][1], tc.fQASelTrackBins[i][2], nQaSelTrackHighCentBins, qaSelTrackHighCentBoundaries.data());
          qa.fHistSelTrackHighCent[i]->GetXaxis()->SetTitle("Number of selected tracks");
          qa.fHistSelTrackHighCent[i]->GetYaxis()->SetTitle(Form("Centrality (%s)", CentralityEstimatorNames[tc.fCentralityEstimator]));
          qa.fHistSelTrackHighCent[i]->SetStats(false);
          qa.fQualityAssuranceList->Add(qa.fHistSelTrackHighCent[i]);

          qa.fHistSelTrackLowCent[i] = new TH2F(Form("fHistSelTrackLowCent[%s]", CutsNames[i]), Form("Selected Tracks in 0-50%% %s cuts", CutsNames[i]), static_cast<int>(tc.fObsSelTrackBins[0][0]), tc.fObsSelTrackBins[i][1], tc.fObsSelTrackBins[i][2], nQaSelTrackLowCentBins, qaSelTrackLowCentBoundaries.data());
          qa.fHistSelTrackLowCent[i]->GetXaxis()->SetTitle("Number of selected tracks");
          qa.fHistSelTrackLowCent[i]->GetYaxis()->SetTitle(Form("Centrality (%s)", CentralityEstimatorNames[tc.fCentralityEstimator]));
          qa.fHistSelTrackLowCent[i]->SetStats(false);
          qa.fQualityAssuranceList->Add(qa.fHistSelTrackLowCent[i]);

          qa.fHistCentRefMult[i] = new TH2F(Form("fHistCentRefMult[%s]", CutsNames[i]), Form("Reference Multiplicity vs. Centrality %s cuts", CutsNames[i]), static_cast<int>(refMultBins[0]), refMultBins[1], refMultBins[2], static_cast<int>(centBins[0]), centBins[1], centBins[2]);
          qa.fHistCentRefMult[i]->GetXaxis()->SetTitle(Form("Reference Multiplicity (%s)", MultiplicityTablesNames[tc.fMultiplicityTables]));
          qa.fHistCentRefMult[i]->GetYaxis()->SetTitle(Form("Centrality (%s)", CentralityEstimatorNames[tc.fCentralityEstimator]));
          qa.fHistCentRefMult[i]->SetStats(false);
          qa.fQualityAssuranceList->Add(qa.fHistCentRefMult[i]);

          qa.fHistCorrRefMult[i] = new TH2F(Form("fHistCorrRefMult[%s]", CutsNames[i]), Form("Reference Multiplicity (%s) vs. Reference Multiplicity (%s) %s cuts", MultiplicityTablesNames[tc.fCorrRefMult[0]], MultiplicityTablesNames[tc.fCorrRefMult[1]], CutsNames[i]), static_cast<int>(tc.fRefMultBins[tc.fCorrRefMult[0]][0]), tc.fRefMultBins[tc.fCorrRefMult[0]][1], tc.fRefMultBins[tc.fCorrRefMult[0]][2], static_cast<int>(tc.fRefMultBins[tc.fCorrRefMult[1]][0]), tc.fRefMultBins[tc.fCorrRefMult[1]][1], tc.fRefMultBins[tc.fCorrRefMult[1]][2]);
          qa.fHistCorrRefMult[i]->GetXaxis()->SetTitle(Form("Reference Multiplicity (%s)", MultiplicityTablesNames[tc.fCorrRefMult[0]]));
          qa.fHistCorrRefMult[i]->GetYaxis()->SetTitle(Form("Reference Multiplicity (%s)", MultiplicityTablesNames[tc.fCorrRefMult[1]]));
          qa.fHistCorrRefMult[i]->SetStats(false);
          qa.fQualityAssuranceList->Add(qa.fHistCorrRefMult[i]);

          qa.fHistCentPhi[i] = new TH2F(Form("fHistCentPhi[%s]", CutsNames[i]), Form("#varphi vs. Centrality (%s) %s cuts", CentralityEstimatorNames[tc.fCentralityEstimator], CutsNames[i]), static_cast<int>(lParticleHistBins[eHistPhi][0]), lParticleHistBins[eHistPhi][1], lParticleHistBins[eHistPhi][2], nDefaultCentBins, defaultCentBoundaries.data());
          qa.fHistCentPhi[i]->GetXaxis()->SetTitle("#varphi");
          qa.fHistCentPhi[i]->GetYaxis()->SetTitle(Form("Centrality (%s)", CentralityEstimatorNames[tc.fCentralityEstimator]));
          qa.fHistCentPhi[i]->SetStats(false);
          qa.fQualityAssuranceList->Add(qa.fHistCentPhi[i]);
        }
      } // end of if (doprocessRec || doprocessRecSim) {

      if (doprocessRecSim) {
        const auto& centBins = lEventHistBins[eHistCentrality];
        for (int i = 0; i < eBeforeAfterCuts_N; ++i) {
          qa.fHistCentralityRecSim[i] = new TH2F(Form("fHistCentralityRecSim[%s]", CutsNames[i]), Form("Centrality Rec vs Sim %s Cuts", CutsNames[i]), static_cast<int>(centBins[0]), centBins[1], centBins[2], static_cast<int>(centBins[0]), centBins[1], centBins[2]);
          qa.fHistCentralityRecSim[i]->GetXaxis()->SetTitle("Centrality (reconstructed)");
          qa.fHistCentralityRecSim[i]->GetYaxis()->SetTitle("Centrality (simulated)");
          qa.fHistCentralityRecSim[i]->SetStats(false);
          qa.fQualityAssuranceList->Add(qa.fHistCentralityRecSim[i]);
        }
      } // end of if (doprocessRecSim) {
    } // end of if (tc.fQualityAssuranceSwitch) {

    // *) Book InternalValidation TLists:
    if (tc.fInternalValidationSwitch) {
      intval.fRandGen = new TRandom3(tc.fRngSeed);
      intval.fIntValFun = new TF1("fIntValFun", "1 + 2*0.04*cos(1*(x - [0])) + 2*[1]*cos(2*(x - [0])) + 2*[2]*cos(3*(x - [0])) + 2*[3]*cos(4*(x - [0]))", 0., math::TwoPI);
      for (std::size_t i = 1; i <= tc.fIvHarmonics.size(); ++i) {
        intval.fIntValFun->SetParameter(i, tc.fIvHarmonics[i - 1]);
      }

      intval.fIntValList = new TList();
      intval.fIntValList->SetName("InternalValidation");
      intval.fIntValList->SetOwner(true);
      fBaseList->Add(intval.fIntValList);

      for (int i = 0; i < eIntValHarmonics_N; ++i) {
        intval.fProfIntVal[i] = new TProfile(Form("[%s]", IntValNames[i]), Form("Internal Validation for %s with True Value %f", IntValTitles[i], std::pow(tc.fIvHarmonics[i], 2)), nDefaultCentBins, defaultCentBoundaries.data());
        intval.fProfIntVal[i]->SetStats(false);
        intval.fProfIntVal[i]->GetXaxis()->SetTitle("Centrality (calculated from I.P.)");
        intval.fProfIntVal[i]->GetYaxis()->SetTitle(IntValTitles[i]);
        intval.fProfIntVal[i]->Sumw2();
        intval.fIntValList->Add(intval.fProfIntVal[i]);
      }
    }

    geoCuts.fMultNContribBounds[eUpper] = new TF1("fMultNContribBounds[eUpper]", tc.fMultNContribBounds[eUpper].c_str(), lEventHistBins[eHistRefMult][1], lEventHistBins[eHistRefMult][2]);
    geoCuts.fMultNContribBounds[eLower] = new TF1("fMultNContribBounds[eLower]", tc.fMultNContribBounds[eLower].c_str(), lEventHistBins[eHistRefMult][1], lEventHistBins[eHistRefMult][2]);

    geoCuts.fCorrRefMultBounds[eUpper] = new TF1("fCorrRefMultBounds[eUpper]", tc.fCorrRefMultBounds[eUpper].c_str(), lEventHistBins[eHistRefMult][1], lEventHistBins[eHistRefMult][2]);
    geoCuts.fCorrRefMultBounds[eLower] = new TF1("fCorrRefMultBounds[eLower]", tc.fCorrRefMultBounds[eLower].c_str(), lEventHistBins[eHistRefMult][1], lEventHistBins[eHistRefMult][2]);

    geoCuts.fCentRefMultBounds[eUpper] = new TF1("fCentRefMultBounds[eUpper]", tc.fCentRefMultBounds[eUpper].c_str(), lEventHistBins[eHistRefMult][1], lEventHistBins[eHistRefMult][2]);
    geoCuts.fCentRefMultBounds[eLower] = new TF1("fCentRefMultBounds[eLower]", tc.fCentRefMultBounds[eLower].c_str(), lEventHistBins[eHistRefMult][1], lEventHistBins[eHistRefMult][2]);
  } // end of void init(InitContext&) {

  // A) Process only reconstructed data:
  void processRec(CollisionRec const& collision, aod::BCs const&, TracksRec const& tracks)
  {
    // *) steer all analysis steps:
    steer<eRec>(collision, tracks);
  }
  PROCESS_SWITCH(MultiparticleCorrelationsMei, processRec, "process only reconstructed data", true); // yes, keep always one process switch "true", so that there is default running version

  // B) Process both reconstructed and corresponding MC truth simulated data:
  void processRecSim(CollisionRecSim const& collision, aod::BCs const&, TracksRecSim const& tracks, aod::McParticles const&, aod::McCollisions const&)
  {
    steer<eRecAndSim>(collision, tracks);
  }
  PROCESS_SWITCH(MultiparticleCorrelationsMei, processRecSim, "process both reconstructed and corresponding MC truth simulated data", false);

  // C) Process only simulated data:
  void processSim(CollisionSim const& /*collision*/, aod::BCs const&, TracksSim const& /*tracks*/)
  {
    // steer<eSim>(collision, tracks); // TBI 20241105 not ready yet, but I do not really need this one urgently, since RecSim is working, and I need that one for efficiencies...
  }
  PROCESS_SWITCH(MultiparticleCorrelationsMei, processSim, "process only simulated data", false);

}; // struct MultiparticleCorrelationsMei {

// *) The final touch:
WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<MultiparticleCorrelationsMei>(cfgc)};
} // WorkflowSpec...
