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
/// \brief This task pre-filters tracks, V0s and cascades to do h-strangeness
///        correlations with an analysis task.
///
/// \file hStrangeCorrelationFilter.cxx
/// \author Kai Cui (kaicui@mails.ccnu.edu.cn)
/// \author Lucia Anna Tarasovicova (lucia.anna.husova@cern.ch)
/// \author David Dobrigkeit Chinellato (david.dobrigkeit.chinellato@cern.ch)
/// \author Zhongbao Yin (Zhong-Bao.Yin@cern.ch)

#include "PWGLF/DataModel/LFHStrangeCorrelationTables.h"
#include "PWGLF/DataModel/LFStrangenessTables.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/Core/Zorro.h"
#include "Common/Core/ZorroSummary.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/CollisionAssociationTables.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/Expressions.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <TF1.h>
#include <TH1.h>
#include <TList.h>
#include <TPDGCode.h>

#include <Rtypes.h>

#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

using namespace o2;
using namespace o2::constants::math;
using namespace o2::framework;
using namespace o2::framework::expressions;

struct HStrangeCorrelationFilter {
  static constexpr float Xictau = 4.91;     // from PDG
  static constexpr float Omegactau = 2.461; // from PDG

  Service<o2::ccdb::BasicCCDBManager> ccdb{};

  HistogramRegistry histos{"Histos", {}, OutputObjHandlingPolicy::AnalysisObject};

  // master analysis switches
  Configurable<bool> doPPAnalysis{"doPPAnalysis", true, "if in pp, set to true"};
  Configurable<bool> useParameterization{"useParameterization", true, "ture for parameterization method, false for hist method"};
  Configurable<float> minPtForParam{"minPtForParam", 0.2f, "min pt for parameterization method"};
  Configurable<float> maxPtForParam{"maxPtForParam", 14.5f, "max pt for parameterization method"};
  // Operational
  Configurable<bool> fillTableOnlyWithCompatible{"fillTableOnlyWithCompatible", true, "pre-apply dE/dx, broad mass window in table filling"};
  Configurable<float> strangedEdxNSigmaLoose{"strangedEdxNSigmaLoose", 5, "Nsigmas for strange decay daughters"};
  Configurable<float> strangedEdxNSigma{"strangedEdxNSigma", 4, "Nsigmas for strange decay daughters"};
  Configurable<float> strangedEdxNSigmaTight{"strangedEdxNSigmaTight", 3, "Nsigmas for strange decay daughters"};
  Configurable<std::string> zorroMask{"zorroMask", "", "zorro trigger class to select on (empty: none)"};
  Configurable<float> nSigmaNearXiMassCenter{"nSigmaNearXiMassCenter", 0, "for Oemga analysis only, to check if candidate mass is around Xi"};
  Configurable<bool> rejectAmbiguousTracks{"rejectAmbiguousTracks", false, "reject tracks compatible with more than one collision (requires track-to-collision-associator with fillTableOfCollIdsPerTrack)"};
  Configurable<bool> rejectAmbiguousAssoc{"rejectAmbiguousAssoc", false, "reject V0/cascade candidates having at least one ambiguous daughter track"};

  // used for event selections in Pb-Pb
  Configurable<int> cfgCutOccupancyHigh{"cfgCutOccupancyHigh", 3000, "High cut on TPC occupancy"};
  Configurable<int> cfgCutOccupancyLow{"cfgCutOccupancyLow", 0, "Low cut on TPC occupancy"};

  struct : ConfigurableGroup {
    std::string prefix = "eventSelections";
    // event filtering
    Configurable<float> zVertexCut{"zVertexCut", 10, "Cut on PV position"};
    Configurable<bool> selectINELgtZERO{"selectINELgtZERO", true, "select INEL>0 events"};
    Configurable<bool> requireAllGoodITSLayers{"requireAllGoodITSLayers", false, " require that in the event all ITS are good"};
    Configurable<bool> requireGoodTriggerTVX{"requireGoodTriggerTVX", false, " require acceptable FT0C-FT0A time difference"};
    Configurable<bool> requireGoodZvtxFT0vsPV{"requireGoodZvtxFT0vsPV", false, " require small difference between z-vertex from PV and from FT0"};
    Configurable<float> minCentPercent{"minCentPercent", 0, "minimum centrality percentage"};
    Configurable<float> maxCentPercent{"maxCentPercent", 100, "maximum centrality percentage"};
  } eventSelections;

  struct : ConfigurableGroup {
    std::string prefix = "generalSelections";

    // Associated particle selections in phase space
    Configurable<float> assocEtaMin{"assocEtaMin", -0.8, "triggeretamin"};
    Configurable<float> assocEtaMax{"assocEtaMax", 0.8, "triggeretamax"};
    Configurable<float> assocPtCutMin{"assocPtCutMin", 0.2, "assocptmin"};
    Configurable<float> assocPtCutMax{"assocPtCutMax", 10, "assocptmax"};

    // Trigger particle selections in phase space
    Configurable<float> triggerEtaMin{"triggerEtaMin", -0.8, "triggeretamin"};
    Configurable<float> triggerEtaMax{"triggerEtaMax", 0.8, "triggeretamax"};
    Configurable<float> triggerPtCutMin{"triggerPtCutMin", 3, "triggerptmin"};
    Configurable<float> triggerPtCutMax{"triggerPtCutMax", 20, "triggerptmax"};
  } generalSelections;

  struct : ConfigurableGroup {
    std::string prefix = "trackSelections";
    // Track quality
    Configurable<int> minTPCNCrossedRows{"minTPCNCrossedRows", 70, "Minimum TPC crossed rows"};
    Configurable<bool> triggerRequireITS{"triggerRequireITS", true, "require ITS signal in trigger tracks"};
    Configurable<bool> assocRequireITS{"assocRequireITS", true, "require ITS signal in assoc tracks"};
    Configurable<int> triggerMaxTPCSharedClusters{"triggerMaxTPCSharedClusters", 200, "maximum number of shared TPC clusters (inclusive)"};
    Configurable<bool> triggerRequireL0{"triggerRequireL0", false, "require ITS L0 cluster for trigger"};
    Configurable<bool> requireClusterInITS{"requireClusterInITS", false, "require cluster in ITS for V0 and cascade daughter tracks"};
    Configurable<int> minITSClustersForDaughterTracks{"minITSClustersForDaughterTracks", 1, "Minimum number of ITS clusters for V0 daughter tracks"};

    // Associated pion identification
    Configurable<float> pionMinBayesProb{"pionMinBayesProb", 0.95, "minimal Bayesian probability for pion ID"};
    Configurable<float> assocPionNSigmaTPCFOF{"assocPionNSigmaTPCFOF", 3, "minimal n sigma in TOF and TPC for Pion ID"};
    Configurable<float> rejectSigma{"rejectSigma", 1, "n sigma for rejecting pion candidates"};

    // primary particle DCAxy selections
    // formula: |DCAxy| <  0.004f + (0.013f / pt)
    Configurable<float> dcaXYconstant{"dcaXYconstant", 0.004, "[0] in |DCAxy| < [0]+[1]/pT"};
    Configurable<float> dcaXYpTdep{"dcaXYpTdep", 0.013, "[1] in |DCAxy| < [0]+[1]/pT"};

    // perform P-Lambda correlation analysis
    Configurable<float> performPLambdacorrelation{"performPLambdacorrelation", 3, "do p-Lambda correlation study"};
    Configurable<float> triggerProtonNSigmaTPCFOF{"triggerProtonNSigmaTPCFOF", 3, "minimal n sigma in TOF and TPC for Proton ID"};
  } trackSelections;
  struct : ConfigurableGroup {
    // V0 selections
    std::string prefix = "v0Selection";
    Configurable<float> v0Cospa{"v0Cospa", 0.97, "V0 CosPA"}; // double -> N.B. dcos(x)/dx = 0 at x=0)
    Configurable<float> dcaV0dau{"dcaV0dau", 1.0, "DCA V0 Daughters"};
    Configurable<float> dcaNegtopv{"dcaNegtopv", 0.06, "DCA Neg To PV"};
    Configurable<float> dcaPostopv{"dcaPostopv", 0.06, "DCA Pos To PV"};
    Configurable<float> dcaBaryonToPV{"dcaBaryonToPV", 0.2, "DCA of baryon daughter track To PV"};
    Configurable<float> dcaMesonToPV{"dcaMesonToPV", 0.05, "DCA of meson daughter track To PV"};
    Configurable<float> dcaDaugToPVForK0s{"dcaDaugToPVForK0s", 0, "DCA of K0s daughter tracks To PV"};
    Configurable<float> v0RadiusMin{"v0RadiusMin", 0.5, "v0radius"};
    Configurable<float> v0RadiusMax{"v0RadiusMax", 200, "v0radius"};

    Configurable<float> lifetimecutK0S{"lifetimecutK0S", 20, "lifetimecutK0S"};
    Configurable<float> lifetimecutLambda{"lifetimecutLambda", 30, "lifetimecutLambda"};
    Configurable<float> armPodCut{"armPodCut", 5.0f, "pT * (cut) > |alpha|, AP cut. Negative: no cut"};
    // specific selections
    Configurable<float> lambdaCospa{"lambdaCospa", 0.995, "Lambda CosPA, if needed to be stricter"}; // allows for tighter selection for Lambda
  } v0Selection;
  struct : ConfigurableGroup {
    // cascade selections
    std::string prefix = "cascSelection";
    Configurable<float> bachBaryonCosPA{"bachBaryonCosPA", 0.9999, "Bachelor baryon CosPA"};
    Configurable<float> bachBaryonDCAxyToPV{"bachBaryonDCAxyToPV", 0.08, "DCA bachelor baryon to PV"};
    Configurable<float> dcaBachToPV{"dcaBachToPV", 0.07, "DCA Bach To PV"};
    Configurable<float> cascDcaBaryonToPV{"cascDcaBaryonToPV", 0.2, "DCA of baryon daughter track To PV"};
    Configurable<float> cascDcaMesonToPV{"cascDcaMesonToPV", 0.05, "DCA of meson daughter track To PV"};
    Configurable<float> cascdcaV0dau{"cascdcaV0dau", 0.5, "DCA V0 Daughters"};
    Configurable<float> dcaCacsDauPar0{"dcaCacsDauPar0", 0.8, " par for pt dep DCA cascade daughter cut, p_T < 1 GeV/c"};
    Configurable<float> dcaCacsDauPar1{"dcaCacsDauPar1", 0.5, " par for pt dep DCA cascade daughter cut, 1< p_T < 4 GeV/c"};
    Configurable<float> dcaCacsDauPar2{"dcaCacsDauPar2", 0.2, " par for pt dep DCA cascade daughter cut, p_T > 4 GeV/c"};
    Configurable<float> cascv0cospa{"cascv0cospa", 0.98, "V0 CosPA"};
    Configurable<float> cascv0RadiusMin{"cascv0RadiusMin", 2.5, "v0radius"};
    Configurable<float> proplifetime{"proplifetime", 3, "ctau/<ctau>"};
    Configurable<float> lambdaMassWin{"lambdaMassWin", 0.005, "V0 Mass window limit"};
    Configurable<float> rejcomp{"rejcomp", 0.008, "Competing Cascade rejection"};
    Configurable<float> rapCut{"rapCut", 0.8, "Rapidity acceptance"};
    Configurable<float> cascCospa{"cascCospa", 0.95, "cascCospa"};
    Configurable<float> cascRadius{"cascRadius", 0.5, "cascRadius"};
    Configurable<float> dcaCascdau{"dcaCascdau", 1.0, "DCA between V0 and bachelor track"};
    Configurable<float> dcaBachtopv{"dcaBachtopv", 0.1, "DCA bachelor track to PV"};
    Configurable<float> cascV0masswindow{"cascV0masswindow", 0.01, "V0 Mass window"};
    Configurable<float> cascMindcav0topv{"cascMindcav0topv", 0.01, "Minimum DCA V0 to PV"};
    // pt Range for pt dep cuts
    Configurable<float> highPtForCascDaugPtDep{"highPtForCascDaugPtDep", 4.0, "high pt range for pt dep cuts"};
    Configurable<float> lowPtForCascDaugPtDep{"lowPtForCascDaugPtDep", 1.0, "low pt range for pt dep cuts"};
  } cascSelection;
  Configurable<std::string> ccdburl{"ccdburl", "http://alice-ccdb.cern.ch", "url of the ccdb repository to use"};
  Configurable<std::string> parameterCCDBPath{"parameterCCDBPath", "Users/k/kcui/LHC25b4a/parameter", "Path of the mean and sigma"};

  // must include windows for background and peak
  Configurable<float> maxMassNSigma{"maxMassNSigma", 12.0f, "max mass region to be considered for further analysis"};

  // For extracting strangeness mass QA plots
  struct : ConfigurableGroup {
    ConfigurableAxis axisPtQA{"axisPtQA", {VARIABLE_WIDTH, 0.0f, 0.1f, 0.2f, 0.3f, 0.4f, 0.5f, 0.6f, 0.7f, 0.8f, 0.9f, 1.0f, 1.1f, 1.2f, 1.3f, 1.4f, 1.5f, 1.6f, 1.7f, 1.8f, 1.9f, 2.0f, 2.2f, 2.4f, 2.6f, 2.8f, 3.0f, 3.2f, 3.4f, 3.6f, 3.8f, 4.0f, 4.4f, 4.8f, 5.2f, 5.6f, 6.0f, 6.5f, 7.0f, 7.5f, 8.0f, 9.0f, 10.0f, 11.0f, 12.0f, 13.0f, 14.0f, 15.0f, 17.0f, 19.0f, 21.0f, 23.0f, 25.0f, 30.0f, 35.0f, 40.0f, 50.0f}, "pt axis for QA histograms"};
    ConfigurableAxis axisK0ShortMass{"axisK0ShortMass", {200, 0.400f, 0.600f}, "Inv. Mass (GeV/c^{2})"};
    ConfigurableAxis axisLambdaMass{"axisLambdaMass", {200, 1.01f, 1.21f}, "Inv. Mass (GeV/c^{2})"};
    ConfigurableAxis axisXiMass{"axisXiMass", {200, 1.22f, 1.42f}, "Inv. Mass (GeV/c^{2})"};
    ConfigurableAxis axisOmegaMass{"axisOmegaMass", {200, 1.57f, 1.77f}, "Inv. Mass (GeV/c^{2})"};
    ConfigurableAxis axisMult{"axisMult", {VARIABLE_WIDTH, 0.0f, 0.01f, 1.0f, 10.0f, 20.0f, 30.0f, 40.0f, 50.0f, 70.0f, 100.0f}, "Centrality percentile bins"};
  } axesConfigurations;

  // QA
  Configurable<bool> doTrueSelectionInMass{"doTrueSelectionInMass", false, "Fill mass histograms only with true primary Particles for MC"};
  // Do declarative selections for DCAs, if possible
  Filter preFilterTracks = nabs(aod::track::dcaXY) < trackSelections.dcaXYconstant + trackSelections.dcaXYpTdep * nabs(aod::track::signed1Pt);
  Filter preFilterV0 = nabs(aod::v0data::dcapostopv) > v0Selection.dcaPostopv&&
                                                         nabs(aod::v0data::dcanegtopv) > v0Selection.dcaNegtopv&& aod::v0data::dcaV0daughters < v0Selection.dcaV0dau;
  Filter preFilterCascade =
    nabs(aod::cascdata::dcapostopv) > v0Selection.dcaPostopv&& nabs(aod::cascdata::dcanegtopv) > v0Selection.dcaNegtopv&& nabs(aod::cascdata::dcabachtopv) > cascSelection.dcaBachtopv&& aod::cascdata::dcaV0daughters < cascSelection.cascdcaV0dau&& aod::cascdata::dcacascdaughters < cascSelection.dcaCascdau;

  // using V0LinkedTagged = soa::Join<aod::V0sLinked, aod::V0Tags>;
  // using CascadesLinkedTagged = soa::Join<aod::CascadesLinked, aod::CascTags>;
  using FullTracks = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::pidTPCFullPr, aod::pidTOFFullPr, aod::TrackCompColls>;
  using FullTracksMC = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::McTrackLabels, aod::pidTPCFullPr, aod::pidTOFFullPr, aod::TrackCompColls>;
  using DauTracks = soa::Join<aod::Tracks, aod::TracksExtra, aod::pidTPCFullPi, aod::pidTPCFullKa, aod::pidTPCFullPr, aod::TracksDCA, aod::TrackCompColls>;
  using DauTracksMC = soa::Join<aod::Tracks, aod::TracksExtra, aod::pidTPCFullPi, aod::pidTPCFullKa, aod::pidTPCFullPr, aod::TracksDCA, aod::McTrackLabels, aod::TrackCompColls>;
  // using IDTracks= soa::Join<aod::Tracks, aod::TracksExtra, aod::pidTPCFullPi, aod::pidTOFFullPi, aod::pidBayesPi, aod::pidBayesKa, aod::pidBayesPr, aod::TOFSignal>; // prepared for Bayesian PID
  using IDTracks = soa::Join<aod::Tracks, aod::TracksExtra, aod::pidTPCFullPi, aod::pidTOFFullPi, aod::pidTPCFullKa, aod::pidTOFFullKa, aod::pidTPCFullPr, aod::pidTOFFullPr, aod::pidTPCFullEl, aod::pidTOFFullEl, aod::TOFSignal, aod::TracksDCA>;
  using IDTracksMC = soa::Join<aod::Tracks, aod::TracksExtra, aod::pidTPCFullPi, aod::pidTOFFullPi, aod::pidTPCFullKa, aod::pidTOFFullKa, aod::pidTPCFullPr, aod::pidTOFFullPr, aod::pidTPCFullEl, aod::pidTOFFullEl, aod::TOFSignal, aod::TracksDCA, aod::McTrackLabels>;
  using V0DatasWithoutTrackX = soa::Join<aod::V0Indices, aod::V0Cores>;
  using V0DatasWithoutTrackXMC = soa::Join<aod::V0Indices, aod::V0Cores, aod::V0MCCores>;
  using CascDatasMC = soa::Join<aod::CascDatas, aod::CascMCCores>;

  Produces<aod::TriggerTracks> triggerTrack;
  Produces<aod::TriggerTrackExtras> triggerTrackExtra;
  Produces<aod::AssocV0s> assocV0;
  Produces<aod::AssocCascades> assocCascades;
  Produces<aod::AssocHadrons> assocHadrons;
  Produces<aod::AssocPID> assocPID;
  struct : ConfigurableGroup {
    // invariant mass parametrizations
    Configurable<std::vector<float>> massParsK0Mean{"massParsK0Mean", {0.495967, 0.000095, 0.001120, 0.800000}, "pars in [0]+[1]*x+[2]*std::exp(-[3]*x)"};
    Configurable<std::vector<float>> massParsK0Width{"massParsK0Width", {0.002324, 0.000600, 0.005076, 1.644687}, "pars in [0]+[1]*x+[2]*std::exp(-[3]*x)"};

    Configurable<std::vector<float>> massParsLambdaMean{"massParsLambdaMean", {1.115554, 0.000002, -0.000311, 1.303969}, "pars in [0]+[1]*x+[2]*std::exp(-[3]*x)"};
    Configurable<std::vector<float>> massParsLambdaWidth{"massParsLambdaWidth", {0.001066, 0.000168, 0.001893, 1.407199}, "pars in [0]+[1]*x+[2]*std::exp(-[3]*x)"};

    Configurable<std::vector<float>> massParsCascadeMean{"massParsCascadeMean", {1.322150, -0.000087, -0.000761, 0.316391}, "pars in [0]+[1]*x+[2]*std::exp(-[3]*x)"};
    Configurable<std::vector<float>> massParsCascadeWidth{"massParsCascadeWidth", {0.001269, 0.000249, 0.002790, 1.128544}, "pars in [0]+[1]*x+[2]*std::exp(-[3]*x)"};

    Configurable<std::vector<float>> massParsOmegaMean{"massParsOmegaMean", {1.671908, -0.000000, 0.001027, 2.263832}, "pars in [0]+[1]*x+[2]*std::exp(-[3]*x)"};
    Configurable<std::vector<float>> massParsOmegaWidth{"massParsOmegaWidth", {0.001223, 0.000300, 0.040718, 2.826750}, "pars in [0]+[1]*x+[2]*std::exp(-[3]*x)"};
  } parameters;
  TF1* fK0Mean = new TF1("fK0Mean", "[0]+[1]*x+[2]*std::exp(-[3]*x)");
  TF1* fK0Width = new TF1("fK0Width", "[0]+[1]*x+[2]*std::exp(-[3]*x)");
  TF1* fLambdaMean = new TF1("fLambdaMean", "[0]+[1]*x+[2]*std::exp(-[3]*x)");
  TF1* fLambdaWidth = new TF1("fLambdaWidth", "[0]+[1]*x+[2]*std::exp(-[3]*x)");
  TF1* fXiMean = new TF1("fXiMean", "[0]+[1]*x+[2]*std::exp(-[3]*x)");
  TF1* fXiWidth = new TF1("fXiWidth", "[0]+[1]*x+[2]*std::exp(-[3]*x)");
  TF1* fOmegaMean = new TF1("fomegaMean", "[0]+[1]*x+[2]*std::exp(-[3]*x)");
  TF1* fOmegaWidth = new TF1("fomegaWidth", "[0]+[1]*x+[2]*std::exp(-[3]*x)");
  TH1F* hK0ShortMean = nullptr;
  TH1F* hK0ShortWidth = nullptr;
  TH1F* hLambdaMean = nullptr;
  TH1F* hLambdaWidth = nullptr;
  TH1F* hXiMean = nullptr;
  TH1F* hXiWidth = nullptr;
  TH1F* hOmegaMean = nullptr;
  TH1F* hOmegaWidth = nullptr;
  Zorro zorro;
  OutputObj<ZorroSummary> zorroSummary{"zorroSummary"};
  int mRunNumberZorro = -1;
  int mRunNumberParameters = -1;

  struct TriggCandidate {
    float pt = 0.f;
    int collisionId = -1;
    int trackId = -1;
    bool isPhysicalPrimary = false;
    float origPt = 0.f;
    uint16_t mcMask = 0;
  };

  std::vector<TriggCandidate> triggerCandidates;

  void init(InitContext const&)
  {
    zorroSummary.setObject(zorro.getZorroSummary());
    if (useParameterization) {
      fK0Mean->SetParameters(parameters.massParsK0Mean->at(0), parameters.massParsK0Mean->at(1), parameters.massParsK0Mean->at(2), parameters.massParsK0Mean->at(3));
      fK0Width->SetParameters(parameters.massParsK0Width->at(0), parameters.massParsK0Width->at(1), parameters.massParsK0Width->at(2), parameters.massParsK0Width->at(3));
      fLambdaMean->SetParameters(parameters.massParsLambdaMean->at(0), parameters.massParsLambdaMean->at(1), parameters.massParsLambdaMean->at(2), parameters.massParsLambdaMean->at(3));
      fLambdaWidth->SetParameters(parameters.massParsLambdaWidth->at(0), parameters.massParsLambdaWidth->at(1), parameters.massParsLambdaWidth->at(2), parameters.massParsLambdaWidth->at(3));
      fXiMean->SetParameters(parameters.massParsCascadeMean->at(0), parameters.massParsCascadeMean->at(1), parameters.massParsCascadeMean->at(2), parameters.massParsCascadeMean->at(3));
      fXiWidth->SetParameters(parameters.massParsCascadeWidth->at(0), parameters.massParsCascadeWidth->at(1), parameters.massParsCascadeWidth->at(2), parameters.massParsCascadeWidth->at(3));
      fOmegaMean->SetParameters(parameters.massParsOmegaMean->at(0), parameters.massParsOmegaMean->at(1), parameters.massParsOmegaMean->at(2), parameters.massParsOmegaMean->at(3));
      fOmegaWidth->SetParameters(parameters.massParsOmegaWidth->at(0), parameters.massParsOmegaWidth->at(1), parameters.massParsOmegaWidth->at(2), parameters.massParsOmegaWidth->at(3));
    } else {
      hK0ShortMean = nullptr;
      hK0ShortWidth = nullptr;
      hLambdaMean = nullptr;
      hLambdaWidth = nullptr;
      hXiMean = nullptr;
      hXiWidth = nullptr;
      hOmegaMean = nullptr;
      hOmegaWidth = nullptr;
    }
    if (doprocessV0s || doprocessV0sMC) {
      histos.add("h3dMassK0Short", "h3dMassK0Short", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisK0ShortMass, axesConfigurations.axisMult});
      histos.add("h3dMassLambda", "h3dMassLambda", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisLambdaMass, axesConfigurations.axisMult});
      histos.add("h3dMassAntiLambda", "h3dMassAntiLambda", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisLambdaMass, axesConfigurations.axisMult});
    }
    if (rejectAmbiguousAssoc && (doprocessV0s || doprocessV0sMC)) {
      histos.add("hAmbiguousV0Pt", "hAmbiguousV0Pt", kTH1F, {axesConfigurations.axisPtQA});
    }
    if (rejectAmbiguousTracks && (doprocessTriggers || doprocessTriggersMC)) {
      histos.add("hAmbiguousTriggerPt", "hAmbiguousTriggerPt", kTH1F, {axesConfigurations.axisPtQA});
    }
    if (doprocessCascades || doprocessCascadesMC) {
      histos.add("h3dMassXiMinus", "h3dMassXiMinus", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisXiMass, axesConfigurations.axisMult});
      histos.add("h3dMassXiPlus", "h3dMassXiPlus", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisXiMass, axesConfigurations.axisMult});
      histos.add("h3dMassOmegaMinus", "h3dMassOmegaMinus", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisOmegaMass, axesConfigurations.axisMult});
      histos.add("h3dMassOmegaPlus", "h3dMassOmegaPlus", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisOmegaMass, axesConfigurations.axisMult});
    }
    if (rejectAmbiguousAssoc && (doprocessCascades || doprocessCascadesMC)) {
      histos.add("hAmbiguousCascadePt", "hAmbiguousCascadePt", kTH1F, {axesConfigurations.axisPtQA});
    }
  }

  void initCCDB(aod::BCsWithTimestamps::iterator const& bc)
  {
    if (mRunNumberZorro == bc.runNumber()) {
      return;
    }

    zorro.initCCDB(ccdb.service, bc.runNumber(), bc.timestamp(), zorroMask.value);
    zorro.populateHistRegistry(histos, bc.runNumber());

    mRunNumberZorro = bc.runNumber();
  }

  void initParametersFromCCDB(aod::BCsWithTimestamps::iterator const& bc)
  {
    if (mRunNumberParameters == bc.runNumber()) {
      return;
    }
    mRunNumberParameters = bc.runNumber();
    LOG(info) << "Loading mean and sigma from CCDB for run " << mRunNumberParameters << " now...";
    auto timeStamp = bc.timestamp();

    auto listParameters = ccdb->getForTimeStamp<TList>(parameterCCDBPath, timeStamp);

    if (!listParameters) {
      LOG(fatal) << "Problem getting TList object with parameters!";
    }
    if (doprocessV0s || doprocessV0sMC) {
      hK0ShortMean = dynamic_cast<TH1F*>(listParameters->FindObject("hK0ShortMean"));
      hK0ShortWidth = dynamic_cast<TH1F*>(listParameters->FindObject("hK0ShortWidth"));
      hLambdaMean = dynamic_cast<TH1F*>(listParameters->FindObject("hLambdaMean"));
      hLambdaWidth = dynamic_cast<TH1F*>(listParameters->FindObject("hLambdaWidth"));
    }
    if (doprocessCascades || doprocessCascadesMC) {
      hXiMean = dynamic_cast<TH1F*>(listParameters->FindObject("hXiMean"));
      hXiWidth = dynamic_cast<TH1F*>(listParameters->FindObject("hXiWidth"));
      hOmegaMean = dynamic_cast<TH1F*>(listParameters->FindObject("hOmegaMean"));
      hOmegaWidth = dynamic_cast<TH1F*>(listParameters->FindObject("hOmegaWidth"));
    }
    LOG(info) << "parameters now loaded for " << mRunNumberParameters;
  }

  // this function allows for all event selections to be done in a modular way
  template <typename TCollision>
  bool isCollisionSelected(TCollision const& collision)
  {
    // ________________________________________________
    // Perform basic event selection
    if (!collision.sel8()) {
      return false;
    }
    if (std::abs(collision.posZ()) > eventSelections.zVertexCut) {
      return false;
    }
    if (collision.centFT0M() > eventSelections.maxCentPercent || collision.centFT0M() < eventSelections.minCentPercent) {
      return false;
    }
    if (!collision.isInelGt0() && eventSelections.selectINELgtZERO) {
      return false;
    }
    if (!collision.selection_bit(aod::evsel::kIsGoodITSLayersAll) && eventSelections.requireAllGoodITSLayers) {
      return false;
    }
    // same occupancy / time frame / ITS ROF border selections as in Pb-Pb
    auto occupancy = collision.trackOccupancyInTimeRange();
    if (occupancy < cfgCutOccupancyLow || occupancy > cfgCutOccupancyHigh) {
      return false;
    }
    if (!collision.selection_bit(o2::aod::evsel::kNoTimeFrameBorder) || !collision.selection_bit(o2::aod::evsel::kNoITSROFrameBorder)) {
      return false;
    }
    if (zorroMask.value != "") {
      auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
      initCCDB(bc);
      bool zorroSelected = zorro.isSelected(collision.template bc_as<aod::BCsWithTimestamps>().globalBC()); /// Just let Zorro do the accounting
      if (!zorroSelected) {
        return false;
      }
    }
    return true;
  }

  // more event selections in Pb-Pb
  template <typename TCollision>
  bool isCollisionSelectedPbPb(TCollision const& collision)
  {
    if (!collision.selection_bit(aod::evsel::kIsTriggerTVX) && eventSelections.requireGoodTriggerTVX) { /* FT0 vertex (acceptable FT0C-FT0A time difference) collisions */
      return false;
    }
    if (!collision.selection_bit(o2::aod::evsel::kIsGoodITSLayersAll) && eventSelections.requireAllGoodITSLayers) { // cut time intervals with dead ITS staves
      return false;
    }
    if (!collision.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV) && eventSelections.requireGoodZvtxFT0vsPV) { // removes collisions with large differences between z of PV by tracks and z of PV from FT0 A-C time difference
      return false;
    }
    auto occupancy = collision.trackOccupancyInTimeRange();
    if (occupancy < cfgCutOccupancyLow || occupancy > cfgCutOccupancyHigh) { /* Below min occupancy and Above max occupancy*/
      return false;
    }
    if (!collision.selection_bit(o2::aod::evsel::kNoTimeFrameBorder)) { // reject collisions close to Time Frame borders
      return false;
    }
    if (!collision.selection_bit(o2::aod::evsel::kNoITSROFrameBorder)) { // reject events affected by the ITS ROF border
      return false;
    }
    if (!collision.selection_bit(o2::aod::evsel::kNoSameBunchPileup)) { // rejects collisions which are associated with the same "found-by-T0" bunch crossing
      return false;
    }
    return true;
  }

  // ambiguous track check: the track is compatible with more than one collision,
  // or with a collision different from the one it is assigned to (see PWGCF/TableProducer/dptDptFilter.cxx)
  template <class TTrack>
  bool isAmbiguousTrack(TTrack const& track)
  {
    if (track.compatibleCollIds().size() == 0) {
      return false; // no collision association information: not ambiguous
    }
    if (track.compatibleCollIds().size() == 1) {
      return track.collisionId() != track.compatibleCollIds()[0];
    }
    return true; // associated to more than one collision
  }

  // reco-level trigger quality checks (N.B.: DCA is filtered, not selected)
  template <class TTrack>
  bool isValidTrigger(TTrack const& track)
  {
    if (track.eta() > generalSelections.triggerEtaMax || track.eta() < generalSelections.triggerEtaMin) {
      return false;
    }
    // if (track.sign()= 1 ) {continue;}
    if (track.pt() > generalSelections.triggerPtCutMax || track.pt() < generalSelections.triggerPtCutMin) {
      return false;
    }
    // hasTPC() is needed: since O2-7038 (Oct 2026) tracks without TPC report 256 crossed rows
    if (!track.hasTPC() || track.tpcNClsCrossedRows() < trackSelections.minTPCNCrossedRows) {
      return false; // crossed rows
    }
    if (!track.hasITS() && trackSelections.triggerRequireITS) {
      return false; // skip, doesn't have ITS signal (skips lots of TPC-only!)
    }
    if (track.tpcNClsShared() > trackSelections.triggerMaxTPCSharedClusters) {
      return false; // skip, has shared clusters
    }
    if (!(TESTBIT(track.itsClusterMap(), 0)) && trackSelections.triggerRequireL0) {
      return false; // skip, doesn't have cluster in ITS L0
    }
    bool isProton = std::sqrt(track.tofNSigmaPr() * track.tofNSigmaPr() + track.tpcNSigmaPr() * track.tpcNSigmaPr()) <= trackSelections.triggerProtonNSigmaTPCFOF;
    if (trackSelections.performPLambdacorrelation <= 1 && !isProton) {
      return false;
    }
    if (trackSelections.performPLambdacorrelation == 2 && isProton) {
      return false;
    }
    return true;
  }
  template <class TTrack>
  bool isValidAssocTrack(TTrack const& assoc)
  {
    if (assoc.eta() > generalSelections.assocEtaMax || assoc.eta() < generalSelections.assocEtaMin) {
      return false;
    }
    if (assoc.pt() > generalSelections.assocPtCutMax || assoc.pt() < generalSelections.assocPtCutMin) {
      return false;
    }
    if (!assoc.hasTPC() || assoc.tpcNClsCrossedRows() < trackSelections.minTPCNCrossedRows) {
      return false; // crossed rows
    }
    if (!assoc.hasITS() && trackSelections.assocRequireITS) {
      return false; // skip, doesn't have ITS signal (skips lots of TPC-only!)
    }

    // do this only if information is available
    std::array<float, 8> nSigmaTPCTOF = {-10, -10, -10, -10, -10, -10, -10, -10};
    if constexpr (requires { assoc.tofSignal(); } && !requires { assoc.mcParticle(); }) {
      if (assoc.tofSignal() > 0) {
        if (std::sqrt(assoc.tofNSigmaPi() * assoc.tofNSigmaPi() + assoc.tpcNSigmaPi() * assoc.tpcNSigmaPi()) > trackSelections.assocPionNSigmaTPCFOF) {
          return false;
        }
        if (assoc.tofNSigmaPr() < trackSelections.rejectSigma) {
          return false;
        }
        if (assoc.tpcNSigmaPr() < trackSelections.rejectSigma) {
          return false;
        }
        if (assoc.tofNSigmaKa() < trackSelections.rejectSigma) {
          return false;
        }
        if (assoc.tpcNSigmaKa() < trackSelections.rejectSigma) {
          return false;
        }
        nSigmaTPCTOF[4] = assoc.tofNSigmaPi();
        nSigmaTPCTOF[5] = assoc.tofNSigmaKa();
        nSigmaTPCTOF[6] = assoc.tofNSigmaPr();
        nSigmaTPCTOF[7] = assoc.tofNSigmaEl();
      } else {
        if (assoc.tpcNSigmaPi() > trackSelections.assocPionNSigmaTPCFOF) {
          return false;
        }
        if (assoc.tpcNSigmaPr() < trackSelections.rejectSigma) {
          return false;
        }
        if (assoc.tpcNSigmaKa() < trackSelections.rejectSigma) {
          return false;
        }
      }
      nSigmaTPCTOF[0] = assoc.tpcNSigmaPi();
      nSigmaTPCTOF[1] = assoc.tpcNSigmaKa();
      nSigmaTPCTOF[2] = assoc.tpcNSigmaPr();
      nSigmaTPCTOF[3] = assoc.tpcNSigmaEl();
    }

    bool physicalPrimary = false;
    float origPt = -1;
    float code = -9999;
    uint16_t mcMask = 0;
    if constexpr (requires { assoc.mcParticle(); }) {
      if (assoc.has_mcParticle()) {
        auto mcParticle = assoc.mcParticle();
        physicalPrimary = mcParticle.isPhysicalPrimary();
        origPt = mcParticle.pt();
        code = mcParticle.pdgCode();
        mcMask = assoc.mcMask();
      }
    }

    assocHadrons(
      assoc.collisionId(),
      physicalPrimary,
      assoc.globalIndex(),
      origPt,
      code,
      mcMask);
    assocPID(
      nSigmaTPCTOF[0],
      nSigmaTPCTOF[1],
      nSigmaTPCTOF[2],
      nSigmaTPCTOF[3],
      nSigmaTPCTOF[4],
      nSigmaTPCTOF[5],
      nSigmaTPCTOF[6],
      nSigmaTPCTOF[7]);
    return true;
  }

  // cascadeselection in PbPb
  template <typename TCascade>
  bool cascadeSelectedPbPb(TCascade const& casc, float pvx, float pvy, float pvz)
  {
    // bachBaryonCosPA
    if (casc.bachBaryonCosPA() < cascSelection.bachBaryonCosPA) {
      return false;
    }
    // bachBaryonDCAxyToPV
    if (std::abs(casc.bachBaryonDCAxyToPV()) > cascSelection.bachBaryonDCAxyToPV) {
      return false;
    }
    // casccosPA
    if (casc.casccosPA(pvx, pvy, pvz) < cascSelection.cascCospa) {
      return false;
    }
    // dcacascdaughters
    float ptDepCut = cascSelection.dcaCacsDauPar0;
    if (casc.pt() > cascSelection.lowPtForCascDaugPtDep && casc.pt() < cascSelection.highPtForCascDaugPtDep) {
      ptDepCut = cascSelection.dcaCacsDauPar1;
    } else if (casc.pt() > cascSelection.highPtForCascDaugPtDep) {
      ptDepCut = cascSelection.dcaCacsDauPar2;
    }
    if (casc.dcacascdaughters() > ptDepCut) {
      return false;
    }
    // dcaV0daughters
    if (casc.dcaV0daughters() > cascSelection.cascdcaV0dau) {
      return false;
    }
    // dcav0topv
    if (std::abs(casc.dcav0topv(pvx, pvy, pvz)) < cascSelection.cascMindcav0topv) {
      return false;
    }
    // cascradius
    if (casc.cascradius() < cascSelection.cascRadius) {
      return false;
    }
    // v0radius
    if (casc.v0radius() < cascSelection.cascv0RadiusMin) {
      return false;
    }
    // v0cosPA
    if (casc.v0cosPA(casc.x(), casc.y(), casc.z()) < cascSelection.cascv0cospa) {
      return false;
    }
    // lambdaMassWin
    if (std::abs(casc.mLambda() - o2::constants::physics::MassLambda0) > cascSelection.lambdaMassWin) {
      return false;
    }
    return true;
  }

  // for real data processing
  void processTriggers(soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Ms, aod::CentFT0Cs, aod::PVMults>::iterator const& collision, soa::Filtered<FullTracks> const& tracks, aod::BCsWithTimestamps const&)
  {
    triggerCandidates.clear();
    if (((doPPAnalysis && !isCollisionSelected(collision))) || (!doPPAnalysis && !isCollisionSelectedPbPb(collision))) {
      return;
    }

    /// _________________________________________________
    /// Step 1: Populate table with trigger tracks
    double leadingPt = -1.;
    int leadingId = -1;
    for (auto const& track : tracks) {
      if (!isValidTrigger(track)) {
        continue;
      }
      if (rejectAmbiguousTracks && isAmbiguousTrack(track)) {
        histos.fill(HIST("hAmbiguousTriggerPt"), track.pt());
        continue;
      }
      TriggCandidate thisTrigg{};
      thisTrigg.pt = track.pt();
      thisTrigg.trackId = track.globalIndex();
      thisTrigg.collisionId = track.collisionId();
      thisTrigg.isPhysicalPrimary = false; // if you decide to check real data for primaries, you'll have a hard time
      thisTrigg.origPt = 0;
      triggerCandidates.push_back(thisTrigg);
      if (track.pt() > leadingPt) {
        leadingPt = track.pt();
        leadingId = track.globalIndex();
      }
    }
    for (auto const& TriggCandidate : triggerCandidates) {
      bool isLeading = (leadingId == TriggCandidate.trackId);
      triggerTrack(
        TriggCandidate.collisionId,
        TriggCandidate.isPhysicalPrimary,
        TriggCandidate.trackId,
        TriggCandidate.origPt,
        isLeading,
        0);
      triggerTrackExtra(1);
    }
  }

  // for MC processing
  void processTriggersMC(soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Ms, aod::CentFT0Cs, aod::PVMults>::iterator const& collision, soa::Filtered<FullTracksMC> const& tracks, aod::McParticles const&, aod::BCsWithTimestamps const&)
  {
    triggerCandidates.clear();
    if (((doPPAnalysis && !isCollisionSelected(collision))) || (!doPPAnalysis && !isCollisionSelectedPbPb(collision))) {
      return;
    }

    /// _________________________________________________
    /// Step 1: Populate table with trigger tracks
    double leadingPt = -1.;
    int leadingId = -1;
    for (auto const& track : tracks) {
      if (!isValidTrigger(track)) {
        continue;
      }
      if (rejectAmbiguousTracks && isAmbiguousTrack(track)) {
        histos.fill(HIST("hAmbiguousTriggerPt"), track.pt());
        continue;
      }
      TriggCandidate thisTrigg{};
      thisTrigg.pt = track.pt();
      thisTrigg.trackId = track.globalIndex();
      thisTrigg.collisionId = track.collisionId();
      if (track.has_mcParticle()) {
        auto mcParticle = track.mcParticle();
        thisTrigg.isPhysicalPrimary = mcParticle.isPhysicalPrimary();
        thisTrigg.origPt = mcParticle.pt();
        thisTrigg.mcMask = track.mcMask();
      }
      triggerCandidates.push_back(thisTrigg);
      if (track.pt() > leadingPt) {
        leadingPt = track.pt();
        leadingId = track.globalIndex();
      }
    }

    for (auto const& TriggCandidate : triggerCandidates) {
      bool isLeading = (leadingId == TriggCandidate.trackId);
      triggerTrack(
        TriggCandidate.collisionId,
        TriggCandidate.isPhysicalPrimary,
        TriggCandidate.trackId,
        TriggCandidate.origPt,
        isLeading,
        TriggCandidate.mcMask);
      triggerTrackExtra(1);
    }
  }

  void processAssocPions(soa::Join<aod::Collisions, aod::EvSels>::iterator const& collision, soa::Filtered<IDTracks> const& tracks, aod::BCsWithTimestamps const&)
  {
    // Load parameters for sideband subtraction
    auto bc = collision.bc_as<aod::BCsWithTimestamps>();
    // Perform basic event selection
    if (!collision.sel8()) {
      return;
    }
    // No need to correlate stuff that's in far collisions
    if (std::abs(collision.posZ()) > eventSelections.zVertexCut) {
      return;
    }
    if (zorroMask.value != "") {
      initCCDB(bc);
      bool zorroSelected = zorro.isSelected(collision.bc_as<aod::BCsWithTimestamps>().globalBC()); /// Just let Zorro do the accounting
      if (!zorroSelected) {
        return;
      }
    }

    /// _________________________________________________
    /// Step 1: Populate table with trigger tracks
    for (auto const& track : tracks) {
      if (!isValidAssocTrack(track)) {
        continue;
      }
    }
  }

  void processAssocPionsMC(soa::Join<aod::Collisions, aod::EvSels>::iterator const& collision, soa::Filtered<IDTracksMC> const& tracks, aod::McParticles const&, aod::BCsWithTimestamps const&)
  {
    // Load parameters for sideband subtraction
    auto bc = collision.bc_as<aod::BCsWithTimestamps>();
    // Perform basic event selection
    if (!collision.sel8()) {
      return;
    }
    // No need to correlate stuff that's in far collisions
    if (std::abs(collision.posZ()) > eventSelections.zVertexCut) {
      return;
    }
    if (zorroMask.value != "") {
      initCCDB(bc);
      bool zorroSelected = zorro.isSelected(collision.bc_as<aod::BCsWithTimestamps>().globalBC()); /// Just let Zorro do the accounting
      if (!zorroSelected) {
        return;
      }
    }

    /// _________________________________________________
    /// Step 1: Populate table with trigger tracks
    for (auto const& track : tracks) {
      if (!isValidAssocTrack(track)) {
        continue;
      }
    }
  }

  void processAssocHadrons(soa::Join<aod::Collisions, aod::EvSels>::iterator const& collision, soa::Filtered<FullTracks> const& tracks, aod::BCsWithTimestamps const&)
  {
    // Load parameters for sideband subtraction
    auto bc = collision.bc_as<aod::BCsWithTimestamps>();
    // Perform basic event selection
    if (!collision.sel8()) {
      return;
    }
    // No need to correlate stuff that's in far collisions
    if (std::abs(collision.posZ()) > eventSelections.zVertexCut) {
      return;
    }
    if (zorroMask.value != "") {
      initCCDB(bc);
      bool zorroSelected = zorro.isSelected(collision.bc_as<aod::BCsWithTimestamps>().globalBC()); /// Just let Zorro do the accounting
      if (!zorroSelected) {
        return;
      }
    }

    /// _________________________________________________
    /// Step 1: Populate table with trigger tracks
    for (auto const& track : tracks) {
      if (!isValidAssocTrack(track)) {
        continue;
      }
    }
  }
  void processAssocHadronsMC(soa::Join<aod::Collisions, aod::EvSels>::iterator const& collision, soa::Filtered<FullTracksMC> const& tracks, aod::McParticles const&, aod::BCsWithTimestamps const&)
  {
    // Load parameters for sideband subtraction
    auto bc = collision.bc_as<aod::BCsWithTimestamps>();
    // Perform basic event selection
    if (!collision.sel8()) {
      return;
    }
    // No need to correlate stuff that's in far collisions
    if (std::abs(collision.posZ()) > eventSelections.zVertexCut) {
      return;
    }
    if (zorroMask.value != "") {
      initCCDB(bc);
      bool zorroSelected = zorro.isSelected(collision.bc_as<aod::BCsWithTimestamps>().globalBC()); /// Just let Zorro do the accounting
      if (!zorroSelected) {
        return;
      }
    }

    /// _________________________________________________
    /// Step 1: Populate table with trigger tracks
    for (auto const& track : tracks) {
      if (!isValidAssocTrack(track)) {
        continue;
      }
    }
  }

  void processV0s(soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Ms, aod::CentFT0Cs, aod::PVMults>::iterator const& collision, DauTracks const&, soa::Filtered<V0DatasWithoutTrackX> const& V0s, aod::BCsWithTimestamps const&)
  {
    auto bc = collision.bc_as<aod::BCsWithTimestamps>();
    double cent = doPPAnalysis ? collision.centFT0M() : collision.centFT0C();
    if (((doPPAnalysis && !isCollisionSelected(collision))) || (!doPPAnalysis && !isCollisionSelectedPbPb(collision))) {
      return;
    }
    /// _________________________________________________
    /// Populate table with associated V0s
    for (auto const& v0 : V0s) {
      if (v0.v0radius() < v0Selection.v0RadiusMin || v0.v0radius() > v0Selection.v0RadiusMax || v0.eta() > generalSelections.assocEtaMax || v0.eta() < generalSelections.assocEtaMin || v0.v0cosPA() < v0Selection.v0Cospa) {
        continue;
      }
      if (v0.pt() > generalSelections.assocPtCutMax || v0.pt() < generalSelections.assocPtCutMin) {
        continue;
      }
      // check dE/dx compatibility
      int compatibleK0Short = 0;
      int compatibleLambda = 0;
      int compatibleAntiLambda = 0;

      auto posdau = v0.posTrack_as<DauTracks>();
      auto negdau = v0.negTrack_as<DauTracks>();

      if (!negdau.hasTPC() || negdau.tpcNClsCrossedRows() < trackSelections.minTPCNCrossedRows) {
        continue;
      }
      if (!posdau.hasTPC() || posdau.tpcNClsCrossedRows() < trackSelections.minTPCNCrossedRows) {
        continue;
      }
      if (trackSelections.requireClusterInITS && (posdau.itsNCls() < trackSelections.minITSClustersForDaughterTracks || negdau.itsNCls() < trackSelections.minITSClustersForDaughterTracks)) {
        continue;
      }
      if (rejectAmbiguousAssoc && (isAmbiguousTrack(posdau) || isAmbiguousTrack(negdau))) {
        histos.fill(HIST("hAmbiguousV0Pt"), v0.pt());
        continue;
      }

      // proper lifetime (c tau): required in both pp and PbPb, DCA and Armenteros below stay PbPb only
      const float v0DistOverTotMom = v0.distovertotmom(collision.posX(), collision.posY(), collision.posZ());
      const bool passesLifetimeK0S = v0DistOverTotMom * o2::constants::physics::MassK0Short < v0Selection.lifetimecutK0S;
      const bool passesLifetimeLambda = v0DistOverTotMom * o2::constants::physics::MassLambda0 < v0Selection.lifetimecutLambda;
      const bool passesLifetimeAntiLambda = v0DistOverTotMom * o2::constants::physics::MassLambda0Bar < v0Selection.lifetimecutLambda;
      float dcaDauCutForK0s = v0Selection.dcaDaugToPVForK0s == 0 ? v0Selection.dcaMesonToPV : v0Selection.dcaDaugToPVForK0s;
      bool isGoodK0Short = (passesLifetimeK0S &&
                            std::abs(v0.dcapostopv()) > dcaDauCutForK0s && std::abs(v0.dcanegtopv()) > dcaDauCutForK0s &&
                            v0.qtarm() * v0Selection.armPodCut > std::abs(v0.alpha()));
      bool isGoodLambda = (passesLifetimeLambda &&
                           std::abs(v0.dcapostopv()) > v0Selection.dcaBaryonToPV && std::abs(v0.dcanegtopv()) > v0Selection.dcaMesonToPV);
      bool isGoodAntiLambda = (passesLifetimeAntiLambda &&
                               std::abs(v0.dcapostopv()) > v0Selection.dcaMesonToPV && std::abs(v0.dcanegtopv()) > v0Selection.dcaBaryonToPV);
      if (std::abs(posdau.tpcNSigmaPi()) < strangedEdxNSigmaLoose && std::abs(negdau.tpcNSigmaPi()) < strangedEdxNSigmaLoose) {
        if (doPPAnalysis ? passesLifetimeK0S : isGoodK0Short) {
          SETBIT(compatibleK0Short, 0);
        }
      }
      if (std::abs(posdau.tpcNSigmaPi()) < strangedEdxNSigma && std::abs(negdau.tpcNSigmaPi()) < strangedEdxNSigma) {
        if (doPPAnalysis ? passesLifetimeK0S : isGoodK0Short) {
          SETBIT(compatibleK0Short, 1);
        }
      }
      if (std::abs(posdau.tpcNSigmaPi()) < strangedEdxNSigmaTight && std::abs(negdau.tpcNSigmaPi()) < strangedEdxNSigmaTight) {
        if (doPPAnalysis ? passesLifetimeK0S : isGoodK0Short) {
          SETBIT(compatibleK0Short, 2);
        }
      }
      if (v0.v0cosPA() > v0Selection.lambdaCospa) {
        if (std::abs(posdau.tpcNSigmaPr()) < strangedEdxNSigmaLoose && std::abs(negdau.tpcNSigmaPi()) < strangedEdxNSigmaLoose) {
          if (doPPAnalysis ? passesLifetimeLambda : isGoodLambda) {
            SETBIT(compatibleLambda, 0);
          }
        }
        if (std::abs(posdau.tpcNSigmaPr()) < strangedEdxNSigma && std::abs(negdau.tpcNSigmaPi()) < strangedEdxNSigma) {
          if (doPPAnalysis ? passesLifetimeLambda : isGoodLambda) {
            SETBIT(compatibleLambda, 1);
          }
        }
        if (std::abs(posdau.tpcNSigmaPr()) < strangedEdxNSigmaTight && std::abs(negdau.tpcNSigmaPi()) < strangedEdxNSigmaTight) {
          if (doPPAnalysis ? passesLifetimeLambda : isGoodLambda) {
            SETBIT(compatibleLambda, 2);
          }
        }
        if (std::abs(posdau.tpcNSigmaPi()) < strangedEdxNSigmaLoose && std::abs(negdau.tpcNSigmaPr()) < strangedEdxNSigmaLoose) {
          if (doPPAnalysis ? passesLifetimeAntiLambda : isGoodAntiLambda) {
            SETBIT(compatibleAntiLambda, 0);
          }
        }
        if (std::abs(posdau.tpcNSigmaPi()) < strangedEdxNSigma && std::abs(negdau.tpcNSigmaPr()) < strangedEdxNSigma) {
          if (doPPAnalysis ? passesLifetimeAntiLambda : isGoodAntiLambda) {
            SETBIT(compatibleAntiLambda, 1);
          }
        }
        if (std::abs(posdau.tpcNSigmaPi()) < strangedEdxNSigmaTight && std::abs(negdau.tpcNSigmaPr()) < strangedEdxNSigmaTight) {
          if (doPPAnalysis ? passesLifetimeAntiLambda : isGoodAntiLambda) {
            SETBIT(compatibleAntiLambda, 2);
          }
        }
      }
      float massNSigmaK0Short = -20.0f;
      float massNSigmaLambda = -20.0f;
      float massNSigmaAntiLambda = -20.0f;
      if (useParameterization) {
        massNSigmaK0Short = (v0.mK0Short() - fK0Mean->Eval(v0.pt())) / (fK0Width->Eval(v0.pt()) + 1e-6);
        massNSigmaLambda = (v0.mLambda() - fLambdaMean->Eval(v0.pt())) / (fLambdaWidth->Eval(v0.pt()) + 1e-6);
        massNSigmaAntiLambda = (v0.mAntiLambda() - fLambdaMean->Eval(v0.pt())) / (fLambdaWidth->Eval(v0.pt()) + 1e-6);
      } else {
        // Load parameters for sideband subtraction
        initParametersFromCCDB(bc);
        // simplified handling: calculate NSigma in mass here
        if (v0.pt() < minPtForParam || v0.pt() > maxPtForParam) {
          massNSigmaK0Short = (v0.mK0Short() - hK0ShortMean->GetBinContent(hK0ShortMean->FindBin(v0.pt()))) / (hK0ShortWidth->GetBinContent(hK0ShortWidth->FindBin(v0.pt())) + 1e-6);
          massNSigmaLambda = (v0.mLambda() - hLambdaMean->GetBinContent(hLambdaMean->FindBin(v0.pt()))) / (hLambdaWidth->GetBinContent(hLambdaMean->FindBin(v0.pt())) + 1e-6);
          massNSigmaAntiLambda = (v0.mAntiLambda() - hLambdaMean->GetBinContent(hLambdaMean->FindBin(v0.pt()))) / (hLambdaWidth->GetBinContent(hLambdaMean->FindBin(v0.pt())) + 1e-6);
        } else {
          massNSigmaK0Short = (v0.mK0Short() - hK0ShortMean->Interpolate(v0.pt())) / (hK0ShortWidth->Interpolate(v0.pt()) + 1e-6);
          massNSigmaLambda = (v0.mLambda() - hLambdaMean->Interpolate(v0.pt())) / (hLambdaWidth->Interpolate(v0.pt()) + 1e-6);
          massNSigmaAntiLambda = (v0.mAntiLambda() - hLambdaMean->Interpolate(v0.pt())) / (hLambdaWidth->Interpolate(v0.pt()) + 1e-6);
        }
      }
      if (compatibleK0Short > 0) {
        histos.fill(HIST("h3dMassK0Short"), v0.pt(), v0.mK0Short(), cent);
      }
      if (compatibleLambda > 0) {
        histos.fill(HIST("h3dMassLambda"), v0.pt(), v0.mLambda(), cent);
      }
      if (compatibleAntiLambda > 0) {
        histos.fill(HIST("h3dMassAntiLambda"), v0.pt(), v0.mAntiLambda(), cent);
      }

      if (!fillTableOnlyWithCompatible ||
          ( // start major condition check
            (compatibleK0Short > 0 && std::abs(massNSigmaK0Short) < maxMassNSigma) ||
            (compatibleLambda > 0 && std::abs(massNSigmaLambda) < maxMassNSigma) ||
            (compatibleAntiLambda > 0 && std::abs(massNSigmaAntiLambda) < maxMassNSigma)) // end major condition check
      ) {
        assocV0(v0.collisionId(), v0.globalIndex(),
                compatibleK0Short, compatibleLambda, compatibleAntiLambda,
                false, false, false, false,
                massNSigmaK0Short, massNSigmaLambda, massNSigmaAntiLambda);
      }
    }
  }

  void processV0sMC(soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Ms, aod::CentFT0Cs, aod::PVMults>::iterator const& collision, DauTracksMC const&, soa::Filtered<V0DatasWithoutTrackXMC> const& V0s, aod::McParticles const&, aod::BCsWithTimestamps const&)
  {
    double cent = doPPAnalysis ? collision.centFT0M() : collision.centFT0C();
    auto bc = collision.bc_as<aod::BCsWithTimestamps>();
    if (((doPPAnalysis && !isCollisionSelected(collision))) || (!doPPAnalysis && !isCollisionSelectedPbPb(collision))) {
      return;
    }
    /// _________________________________________________
    /// Populate table with associated V0s

    for (auto const& v0 : V0s) {
      if (v0.v0radius() < v0Selection.v0RadiusMin || v0.v0radius() > v0Selection.v0RadiusMax || v0.eta() > generalSelections.assocEtaMax || v0.eta() < generalSelections.assocEtaMin || v0.v0cosPA() < v0Selection.v0Cospa) {
        continue;
      }
      if (v0.pt() > generalSelections.assocPtCutMax || v0.pt() < generalSelections.assocPtCutMin) {
        continue;
      }
      // check dE/dx compatibility
      int compatibleK0Short = 0;
      int compatibleLambda = 0;
      int compatibleAntiLambda = 0;

      auto posdau = v0.posTrack_as<DauTracksMC>();
      auto negdau = v0.negTrack_as<DauTracksMC>();

      if (!negdau.hasTPC() || negdau.tpcNClsCrossedRows() < trackSelections.minTPCNCrossedRows) {
        continue;
      }
      if (!posdau.hasTPC() || posdau.tpcNClsCrossedRows() < trackSelections.minTPCNCrossedRows) {
        continue;
      }
      if (trackSelections.requireClusterInITS && (posdau.itsNCls() < trackSelections.minITSClustersForDaughterTracks || negdau.itsNCls() < trackSelections.minITSClustersForDaughterTracks)) {
        continue;
      }
      if (rejectAmbiguousAssoc && (isAmbiguousTrack(posdau) || isAmbiguousTrack(negdau))) {
        histos.fill(HIST("hAmbiguousV0Pt"), v0.pt());
        continue;
      }

      // proper lifetime (c tau): required in both pp and PbPb, DCA and Armenteros below stay PbPb only
      const float v0DistOverTotMom = v0.distovertotmom(collision.posX(), collision.posY(), collision.posZ());
      const bool passesLifetimeK0S = v0DistOverTotMom * o2::constants::physics::MassK0Short < v0Selection.lifetimecutK0S;
      const bool passesLifetimeLambda = v0DistOverTotMom * o2::constants::physics::MassLambda0 < v0Selection.lifetimecutLambda;
      const bool passesLifetimeAntiLambda = v0DistOverTotMom * o2::constants::physics::MassLambda0Bar < v0Selection.lifetimecutLambda;
      float dcaDauCutForK0s = v0Selection.dcaDaugToPVForK0s == 0 ? v0Selection.dcaMesonToPV : v0Selection.dcaDaugToPVForK0s;
      bool isGoodK0Short = passesLifetimeK0S &&
                           std::abs(v0.dcapostopv()) > dcaDauCutForK0s && std::abs(v0.dcanegtopv()) > dcaDauCutForK0s &&
                           v0.qtarm() * v0Selection.armPodCut > std::abs(v0.alpha());
      bool isGoodLambda = passesLifetimeLambda &&
                          std::abs(v0.dcapostopv()) > v0Selection.dcaBaryonToPV && std::abs(v0.dcanegtopv()) > v0Selection.dcaMesonToPV;
      bool isGoodAntiLambda = passesLifetimeAntiLambda &&
                              std::abs(v0.dcapostopv()) > v0Selection.dcaMesonToPV && std::abs(v0.dcanegtopv()) > v0Selection.dcaBaryonToPV;
      if (std::abs(posdau.tpcNSigmaPi()) < strangedEdxNSigmaLoose && std::abs(negdau.tpcNSigmaPi()) < strangedEdxNSigmaLoose) {
        if (doPPAnalysis ? passesLifetimeK0S : isGoodK0Short) {
          SETBIT(compatibleK0Short, 0);
        }
      }
      if (std::abs(posdau.tpcNSigmaPi()) < strangedEdxNSigma && std::abs(negdau.tpcNSigmaPi()) < strangedEdxNSigma) {
        if (doPPAnalysis ? passesLifetimeK0S : isGoodK0Short) {
          SETBIT(compatibleK0Short, 1);
        }
      }
      if (std::abs(posdau.tpcNSigmaPi()) < strangedEdxNSigmaTight && std::abs(negdau.tpcNSigmaPi()) < strangedEdxNSigmaTight) {
        if (doPPAnalysis ? passesLifetimeK0S : isGoodK0Short) {
          SETBIT(compatibleK0Short, 2);
        }
      }
      if (v0.v0cosPA() > v0Selection.lambdaCospa) {
        if (std::abs(posdau.tpcNSigmaPr()) < strangedEdxNSigmaLoose && std::abs(negdau.tpcNSigmaPi()) < strangedEdxNSigmaLoose) {
          if (doPPAnalysis ? passesLifetimeLambda : isGoodLambda) {
            SETBIT(compatibleLambda, 0);
          }
        }
        if (std::abs(posdau.tpcNSigmaPr()) < strangedEdxNSigma && std::abs(negdau.tpcNSigmaPi()) < strangedEdxNSigma) {
          if (doPPAnalysis ? passesLifetimeLambda : isGoodLambda) {
            SETBIT(compatibleLambda, 1);
          }
        }

        if (std::abs(posdau.tpcNSigmaPr()) < strangedEdxNSigmaTight && std::abs(negdau.tpcNSigmaPi()) < strangedEdxNSigmaTight) {
          if (doPPAnalysis ? passesLifetimeLambda : isGoodLambda) {
            SETBIT(compatibleLambda, 2);
          }
        }
        if (std::abs(posdau.tpcNSigmaPi()) < strangedEdxNSigmaLoose && std::abs(negdau.tpcNSigmaPr()) < strangedEdxNSigmaLoose) {
          if (doPPAnalysis ? passesLifetimeAntiLambda : isGoodAntiLambda) {
            SETBIT(compatibleAntiLambda, 0);
          }
        }
        if (std::abs(posdau.tpcNSigmaPi()) < strangedEdxNSigma && std::abs(negdau.tpcNSigmaPr()) < strangedEdxNSigma) {
          if (doPPAnalysis ? passesLifetimeAntiLambda : isGoodAntiLambda) {
            SETBIT(compatibleAntiLambda, 1);
          }
        }
        if (std::abs(posdau.tpcNSigmaPi()) < strangedEdxNSigmaTight && std::abs(negdau.tpcNSigmaPr()) < strangedEdxNSigmaTight) {
          if (doPPAnalysis ? passesLifetimeAntiLambda : isGoodAntiLambda) {
            SETBIT(compatibleAntiLambda, 2);
          }
        }
      }

      float massNSigmaK0Short = -20.0f;
      float massNSigmaLambda = -20.0f;
      float massNSigmaAntiLambda = -20.0f;
      if (useParameterization) {
        massNSigmaK0Short = (v0.mK0Short() - fK0Mean->Eval(v0.pt())) / (fK0Width->Eval(v0.pt()) + 1e-6);
        massNSigmaLambda = (v0.mLambda() - fLambdaMean->Eval(v0.pt())) / (fLambdaWidth->Eval(v0.pt()) + 1e-6);
        massNSigmaAntiLambda = (v0.mAntiLambda() - fLambdaMean->Eval(v0.pt())) / (fLambdaWidth->Eval(v0.pt()) + 1e-6);
      } else {
        // Load parameters for sideband subtraction
        initParametersFromCCDB(bc);
        // simplified handling: calculate NSigma in mass here
        if (v0.pt() < minPtForParam || v0.pt() > maxPtForParam) {
          massNSigmaK0Short = (v0.mK0Short() - hK0ShortMean->GetBinContent(hK0ShortMean->FindBin(v0.pt()))) / (hK0ShortWidth->GetBinContent(hK0ShortWidth->FindBin(v0.pt())) + 1e-6);
          massNSigmaLambda = (v0.mLambda() - hLambdaMean->GetBinContent(hLambdaMean->FindBin(v0.pt()))) / (hLambdaWidth->GetBinContent(hLambdaMean->FindBin(v0.pt())) + 1e-6);
          massNSigmaAntiLambda = (v0.mAntiLambda() - hLambdaMean->GetBinContent(hLambdaMean->FindBin(v0.pt()))) / (hLambdaWidth->GetBinContent(hLambdaMean->FindBin(v0.pt())) + 1e-6);
        } else {
          massNSigmaK0Short = (v0.mK0Short() - hK0ShortMean->Interpolate(v0.pt())) / (hK0ShortWidth->Interpolate(v0.pt()) + 1e-6);
          massNSigmaLambda = (v0.mLambda() - hLambdaMean->Interpolate(v0.pt())) / (hLambdaWidth->Interpolate(v0.pt()) + 1e-6);
          massNSigmaAntiLambda = (v0.mAntiLambda() - hLambdaMean->Interpolate(v0.pt())) / (hLambdaWidth->Interpolate(v0.pt()) + 1e-6);
        }
      }
      bool v0PhysicalPrimary = false;
      bool trueK0Short = false;
      bool trueLambda = false;
      bool trueAntiLambda = false;
      v0PhysicalPrimary = v0.isPhysicalPrimary();
      if (v0.pdgCode() == PDG_t::kK0Short) {
        trueK0Short = true;
      }
      if (v0.pdgCode() == PDG_t::kLambda0) {
        trueLambda = true;
      }
      if (v0.pdgCode() == PDG_t::kLambda0Bar) {
        trueAntiLambda = true;
      }
      if (compatibleK0Short > 0 && (!doTrueSelectionInMass || (trueK0Short && v0PhysicalPrimary))) {
        histos.fill(HIST("h3dMassK0Short"), v0.pt(), v0.mK0Short(), cent);
      }
      if (compatibleLambda > 0 && (!doTrueSelectionInMass || (trueLambda && v0PhysicalPrimary))) {
        histos.fill(HIST("h3dMassLambda"), v0.pt(), v0.mLambda(), cent);
      }
      if (compatibleAntiLambda > 0 && (!doTrueSelectionInMass || (trueAntiLambda && v0PhysicalPrimary))) {
        histos.fill(HIST("h3dMassAntiLambda"), v0.pt(), v0.mAntiLambda(), cent);
      }

      if (!fillTableOnlyWithCompatible ||
          ( // start major condition check
            (compatibleK0Short > 0 && std::abs(massNSigmaK0Short) < maxMassNSigma) ||
            (compatibleLambda > 0 && std::abs(massNSigmaLambda) < maxMassNSigma) ||
            (compatibleAntiLambda > 0 && std::abs(massNSigmaAntiLambda) < maxMassNSigma)) // end major condition check
      ) {
        assocV0(v0.collisionId(), v0.globalIndex(),
                compatibleK0Short, compatibleLambda, compatibleAntiLambda,
                trueK0Short, trueLambda, trueAntiLambda, v0PhysicalPrimary,
                massNSigmaK0Short, massNSigmaLambda, massNSigmaAntiLambda);
      }
    }
  }

  void processCascades(soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Ms, aod::CentFT0Cs, aod::PVMults>::iterator const& collision, DauTracks const&, soa::Filtered<V0DatasWithoutTrackX> const& /*V0s*/, soa::Filtered<aod::CascDatas> const& Cascades, aod::BCsWithTimestamps const&)
  {
    double cent = doPPAnalysis ? collision.centFT0M() : collision.centFT0C();
    auto bc = collision.bc_as<aod::BCsWithTimestamps>();
    if (((doPPAnalysis && !isCollisionSelected(collision))) || (!doPPAnalysis && !isCollisionSelectedPbPb(collision))) {
      return;
    }
    /// _________________________________________________
    /// Step 3: Populate table with associated Cascades
    for (auto const& casc : Cascades) {
      if (casc.eta() > generalSelections.assocEtaMax || casc.eta() < generalSelections.assocEtaMin) {
        continue;
      }
      if (casc.pt() > generalSelections.assocPtCutMax || casc.pt() < generalSelections.assocPtCutMin) {
        continue;
      }
      if (doPPAnalysis && (casc.v0cosPA(collision.posX(), collision.posY(), collision.posZ()) < cascSelection.cascv0cospa ||
                           casc.casccosPA(collision.posX(), collision.posY(), collision.posZ()) < cascSelection.cascCospa ||
                           casc.cascradius() < cascSelection.cascRadius ||
                           std::abs(casc.dcav0topv(collision.posX(), collision.posY(), collision.posZ())) < cascSelection.cascMindcav0topv ||
                           std::abs(casc.mLambda() - o2::constants::physics::MassLambda0) > cascSelection.cascV0masswindow)) {
        continue;
      }
      auto bachTrackCast = casc.bachelor_as<DauTracks>();
      auto posTrackCast = casc.posTrack_as<DauTracks>();
      auto negTrackCast = casc.negTrack_as<DauTracks>();

      // minimum TPC crossed rows
      if (!bachTrackCast.hasTPC() || bachTrackCast.tpcNClsCrossedRows() < trackSelections.minTPCNCrossedRows) {
        continue;
      }
      if (!posTrackCast.hasTPC() || posTrackCast.tpcNClsCrossedRows() < trackSelections.minTPCNCrossedRows) {
        continue;
      }
      if (!negTrackCast.hasTPC() || negTrackCast.tpcNClsCrossedRows() < trackSelections.minTPCNCrossedRows) {
        continue;
      }
      if (rejectAmbiguousAssoc && (isAmbiguousTrack(bachTrackCast) || isAmbiguousTrack(posTrackCast) || isAmbiguousTrack(negTrackCast))) {
        histos.fill(HIST("hAmbiguousCascadePt"), casc.pt());
        continue;
      }
      if (!doPPAnalysis && !cascadeSelectedPbPb(casc, collision.posX(), collision.posY(), collision.posZ())) {
        continue;
      }
      if (trackSelections.requireClusterInITS && (posTrackCast.itsNCls() < trackSelections.minITSClustersForDaughterTracks || negTrackCast.itsNCls() < trackSelections.minITSClustersForDaughterTracks || bachTrackCast.itsNCls() < trackSelections.minITSClustersForDaughterTracks)) {
        continue;
      }

      bool isGoodNegCascadePbPb = std::abs(casc.dcabachtopv()) > cascSelection.dcaBachToPV && std::abs(casc.dcapostopv()) > cascSelection.cascDcaBaryonToPV &&
                                  std::abs(casc.dcanegtopv()) > cascSelection.cascDcaMesonToPV;
      bool isGoodPosCascadePbPb = std::abs(casc.dcabachtopv()) > cascSelection.dcaBachToPV && std::abs(casc.dcapostopv()) > cascSelection.cascDcaMesonToPV &&
                                  std::abs(casc.dcanegtopv()) > cascSelection.cascDcaBaryonToPV;
      // check dE/dx compatibility
      int compatibleXiMinus = 0;
      int compatibleXiPlus = 0;
      int compatibleOmegaMinus = 0;
      int compatibleOmegaPlus = 0;
      float cascpos = std::hypot(casc.x() - collision.posX(), casc.y() - collision.posY(), casc.z() - collision.posZ());
      float cascptotmom = std::hypot(casc.px(), casc.py(), casc.pz());
      float ctauXi = o2::constants::physics::MassXiMinus * cascpos / ((cascptotmom + 1e-13) * Xictau);
      float ctauOmega = o2::constants::physics::MassOmegaMinus * cascpos / ((cascptotmom + 1e-13) * Omegactau);

      bool isGoodXiPbPb = std::abs(casc.mOmega() - o2::constants::physics::MassOmegaMinus) > cascSelection.rejcomp &&
                          ctauXi < cascSelection.proplifetime && std::abs(casc.yXi()) < cascSelection.rapCut;
      bool isGoodOmegaPbPb = std::abs(casc.mXi() - o2::constants::physics::MassXiMinus) > cascSelection.rejcomp &&
                             ctauOmega < cascSelection.proplifetime && std::abs(casc.yOmega()) < cascSelection.rapCut;
      if (std::abs(posTrackCast.tpcNSigmaPr()) < strangedEdxNSigmaLoose && std::abs(negTrackCast.tpcNSigmaPi()) < strangedEdxNSigmaLoose && std::abs(bachTrackCast.tpcNSigmaPi()) < strangedEdxNSigmaLoose && casc.sign() < 0) {
        if (doPPAnalysis || (isGoodNegCascadePbPb && isGoodXiPbPb)) {
          SETBIT(compatibleXiMinus, 0);
        }
      }
      if (std::abs(posTrackCast.tpcNSigmaPr()) < strangedEdxNSigma && std::abs(negTrackCast.tpcNSigmaPi()) < strangedEdxNSigma && std::abs(bachTrackCast.tpcNSigmaPi()) < strangedEdxNSigma && casc.sign() < 0) {
        if (doPPAnalysis || (isGoodNegCascadePbPb && isGoodXiPbPb)) {
          SETBIT(compatibleXiMinus, 1);
        }
      }
      if (std::abs(posTrackCast.tpcNSigmaPr()) < strangedEdxNSigmaTight && std::abs(negTrackCast.tpcNSigmaPi()) < strangedEdxNSigmaTight && std::abs(bachTrackCast.tpcNSigmaPi()) < strangedEdxNSigmaTight && casc.sign() < 0) {
        if (doPPAnalysis || (isGoodNegCascadePbPb && isGoodXiPbPb)) {
          SETBIT(compatibleXiMinus, 2);
        }
      }

      if (std::abs(posTrackCast.tpcNSigmaPi()) < strangedEdxNSigmaLoose && std::abs(negTrackCast.tpcNSigmaPr()) < strangedEdxNSigmaLoose && std::abs(bachTrackCast.tpcNSigmaPi()) < strangedEdxNSigmaLoose && casc.sign() > 0) {
        if (doPPAnalysis || (isGoodPosCascadePbPb && isGoodXiPbPb)) {
          SETBIT(compatibleXiPlus, 0);
        }
      }
      if (std::abs(posTrackCast.tpcNSigmaPi()) < strangedEdxNSigma && std::abs(negTrackCast.tpcNSigmaPr()) < strangedEdxNSigma && std::abs(bachTrackCast.tpcNSigmaPi()) < strangedEdxNSigma && casc.sign() > 0) {
        if (doPPAnalysis || (isGoodPosCascadePbPb && isGoodXiPbPb)) {
          SETBIT(compatibleXiPlus, 1);
        }
      }
      if (std::abs(posTrackCast.tpcNSigmaPi()) < strangedEdxNSigmaTight && std::abs(negTrackCast.tpcNSigmaPr()) < strangedEdxNSigmaTight && std::abs(bachTrackCast.tpcNSigmaPi()) < strangedEdxNSigmaTight && casc.sign() > 0) {
        if (doPPAnalysis || (isGoodPosCascadePbPb && isGoodXiPbPb)) {
          SETBIT(compatibleXiPlus, 2);
        }
      }

      if (std::abs(posTrackCast.tpcNSigmaPr()) < strangedEdxNSigmaLoose && std::abs(negTrackCast.tpcNSigmaPi()) < strangedEdxNSigmaLoose && std::abs(bachTrackCast.tpcNSigmaKa()) < strangedEdxNSigmaLoose && casc.sign() < 0) {
        if (doPPAnalysis || (isGoodNegCascadePbPb && isGoodOmegaPbPb)) {
          SETBIT(compatibleOmegaMinus, 0);
        }
      }
      if (std::abs(posTrackCast.tpcNSigmaPr()) < strangedEdxNSigma && std::abs(negTrackCast.tpcNSigmaPi()) < strangedEdxNSigma && std::abs(bachTrackCast.tpcNSigmaKa()) < strangedEdxNSigma && casc.sign() < 0) {
        if (doPPAnalysis || (isGoodNegCascadePbPb && isGoodOmegaPbPb)) {
          SETBIT(compatibleOmegaMinus, 1);
        }
      }
      if (std::abs(posTrackCast.tpcNSigmaPr()) < strangedEdxNSigmaTight && std::abs(negTrackCast.tpcNSigmaPi()) < strangedEdxNSigmaTight && std::abs(bachTrackCast.tpcNSigmaKa()) < strangedEdxNSigmaTight && casc.sign() < 0) {
        if (doPPAnalysis || (isGoodNegCascadePbPb && isGoodOmegaPbPb)) {
          SETBIT(compatibleOmegaMinus, 2);
        }
      }

      if (std::abs(posTrackCast.tpcNSigmaPi()) < strangedEdxNSigmaLoose && std::abs(negTrackCast.tpcNSigmaPr()) < strangedEdxNSigmaLoose && std::abs(bachTrackCast.tpcNSigmaKa()) < strangedEdxNSigmaLoose && casc.sign() > 0) {
        if (doPPAnalysis || (isGoodPosCascadePbPb && isGoodOmegaPbPb)) {
          SETBIT(compatibleOmegaPlus, 0);
        }
      }
      if (std::abs(posTrackCast.tpcNSigmaPi()) < strangedEdxNSigma && std::abs(negTrackCast.tpcNSigmaPr()) < strangedEdxNSigma && std::abs(bachTrackCast.tpcNSigmaKa()) < strangedEdxNSigma && casc.sign() > 0) {
        if (doPPAnalysis || (isGoodPosCascadePbPb && isGoodOmegaPbPb)) {
          SETBIT(compatibleOmegaPlus, 1);
        }
      }
      if (std::abs(posTrackCast.tpcNSigmaPi()) < strangedEdxNSigmaTight && std::abs(negTrackCast.tpcNSigmaPr()) < strangedEdxNSigmaTight && std::abs(bachTrackCast.tpcNSigmaKa()) < strangedEdxNSigmaTight && casc.sign() > 0) {
        if (doPPAnalysis || (isGoodPosCascadePbPb && isGoodOmegaPbPb)) {
          SETBIT(compatibleOmegaPlus, 2);
        }
      }
      float massNSigmaXi = -20.0f;
      float massNSigmaOmega = -20.0f;
      if (useParameterization) {
        massNSigmaXi = (casc.mXi() - fXiMean->Eval(casc.pt())) / (fXiWidth->Eval(casc.pt()) + 1e-6);
        massNSigmaOmega = (casc.mOmega() - fOmegaMean->Eval(casc.pt())) / (fOmegaWidth->Eval(casc.pt()) + 1e-6);
      } else {
        // Load parameters for sideband subtraction
        initParametersFromCCDB(bc);
        if (casc.pt() < minPtForParam || casc.pt() > maxPtForParam) {
          massNSigmaXi = (casc.mXi() - hXiMean->GetBinContent(hXiMean->FindBin(casc.pt()))) / (hXiWidth->GetBinContent(hXiWidth->FindBin(casc.pt())) + 1e-6);
          massNSigmaOmega = (casc.mOmega() - hOmegaMean->GetBinContent(hOmegaMean->FindBin(casc.pt()))) / (hOmegaWidth->GetBinContent(hOmegaWidth->FindBin(casc.pt())) + 1e-6);
        } else {
          massNSigmaXi = (casc.mXi() - hXiMean->Interpolate(casc.pt())) / (hXiWidth->Interpolate(casc.pt()) + 1e-6);
          massNSigmaOmega = (casc.mOmega() - hOmegaMean->Interpolate(casc.pt())) / (hOmegaWidth->Interpolate(casc.pt()) + 1e-6);
        }
      }
      if (compatibleXiMinus > 0) {
        histos.fill(HIST("h3dMassXiMinus"), casc.pt(), casc.mXi(), cent);
      }
      if (compatibleXiPlus > 0) {
        histos.fill(HIST("h3dMassXiPlus"), casc.pt(), casc.mXi(), cent);
      }
      if (compatibleOmegaMinus > 0 && std::abs(massNSigmaXi) > nSigmaNearXiMassCenter) {
        histos.fill(HIST("h3dMassOmegaMinus"), casc.pt(), casc.mOmega(), cent);
      }
      if (compatibleOmegaPlus > 0 && std::abs(massNSigmaXi) > nSigmaNearXiMassCenter) {
        histos.fill(HIST("h3dMassOmegaPlus"), casc.pt(), casc.mOmega(), cent);
      }

      if (!fillTableOnlyWithCompatible ||
          ( // start major condition check
            ((compatibleXiMinus > 0 || compatibleXiPlus > 0) && std::abs(massNSigmaXi) < maxMassNSigma) ||
            ((compatibleOmegaMinus > 0 || compatibleOmegaPlus > 0) && std::abs(massNSigmaOmega) < maxMassNSigma && std::abs(massNSigmaXi) > nSigmaNearXiMassCenter)) // end major condition check
      ) {
        assocCascades(casc.collisionId(), casc.globalIndex(),
                      compatibleXiMinus, compatibleXiPlus, compatibleOmegaMinus, compatibleOmegaPlus,
                      false, false, false, false, false,
                      massNSigmaXi, massNSigmaOmega);
      }
    }
  }

  void processCascadesMC(soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Ms, aod::CentFT0Cs, aod::PVMults>::iterator const& collision, DauTracks const&, soa::Filtered<V0DatasWithoutTrackXMC> const& /*V0s*/, soa::Filtered<CascDatasMC> const& Cascades, aod::McParticles const&, aod::BCsWithTimestamps const&)
  {
    double cent = doPPAnalysis ? collision.centFT0M() : collision.centFT0C();
    auto bc = collision.bc_as<aod::BCsWithTimestamps>();
    // Perform basic event selection
    if (((doPPAnalysis && !isCollisionSelected(collision))) || (!doPPAnalysis && !isCollisionSelectedPbPb(collision))) {
      return;
    }
    /// _________________________________________________
    /// Step 3: Populate table with associated Cascades
    for (auto const& casc : Cascades) {
      if (casc.eta() > generalSelections.assocEtaMax || casc.eta() < generalSelections.assocEtaMin) {
        continue;
      }
      if (casc.pt() > generalSelections.assocPtCutMax || casc.pt() < generalSelections.assocPtCutMin) {
        continue;
      }
      if (doPPAnalysis && (casc.v0cosPA(collision.posX(), collision.posY(), collision.posZ()) < cascSelection.cascv0cospa ||
                           casc.casccosPA(collision.posX(), collision.posY(), collision.posZ()) < cascSelection.cascCospa ||
                           casc.cascradius() < cascSelection.cascRadius ||
                           std::abs(casc.dcav0topv(collision.posX(), collision.posY(), collision.posZ())) < cascSelection.cascMindcav0topv ||
                           std::abs(casc.mLambda() - o2::constants::physics::MassLambda0) > cascSelection.cascV0masswindow)) {
        continue;
      }

      auto bachTrackCast = casc.bachelor_as<DauTracks>();
      auto posTrackCast = casc.posTrack_as<DauTracks>();
      auto negTrackCast = casc.negTrack_as<DauTracks>();

      // minimum TPC crossed rows
      if (!bachTrackCast.hasTPC() || bachTrackCast.tpcNClsCrossedRows() < trackSelections.minTPCNCrossedRows) {
        continue;
      }
      if (!posTrackCast.hasTPC() || posTrackCast.tpcNClsCrossedRows() < trackSelections.minTPCNCrossedRows) {
        continue;
      }
      if (!negTrackCast.hasTPC() || negTrackCast.tpcNClsCrossedRows() < trackSelections.minTPCNCrossedRows) {
        continue;
      }
      if (rejectAmbiguousAssoc && (isAmbiguousTrack(bachTrackCast) || isAmbiguousTrack(posTrackCast) || isAmbiguousTrack(negTrackCast))) {
        histos.fill(HIST("hAmbiguousCascadePt"), casc.pt());
        continue;
      }
      if (!doPPAnalysis && !cascadeSelectedPbPb(casc, collision.posX(), collision.posY(), collision.posZ())) {
        continue;
      }
      if (trackSelections.requireClusterInITS && (posTrackCast.itsNCls() < trackSelections.minITSClustersForDaughterTracks || negTrackCast.itsNCls() < trackSelections.minITSClustersForDaughterTracks || bachTrackCast.itsNCls() < trackSelections.minITSClustersForDaughterTracks)) {
        continue;
      }
      bool isGoodNegCascadePbPb = (std::abs(casc.dcabachtopv()) > cascSelection.dcaBachToPV && std::abs(casc.dcapostopv()) > cascSelection.cascDcaBaryonToPV &&
                                   std::abs(casc.dcanegtopv()) > cascSelection.cascDcaMesonToPV);
      bool isGoodPosCascadePbPb = (std::abs(casc.dcabachtopv()) > cascSelection.dcaBachToPV && std::abs(casc.dcapostopv()) > cascSelection.cascDcaMesonToPV &&
                                   std::abs(casc.dcanegtopv()) > cascSelection.cascDcaBaryonToPV);
      // check dE/dx compatibility
      int compatibleXiMinus = 0;
      int compatibleXiPlus = 0;
      int compatibleOmegaMinus = 0;
      int compatibleOmegaPlus = 0;
      float cascpos = std::hypot(casc.x() - collision.posX(), casc.y() - collision.posY(), casc.z() - collision.posZ());
      float cascptotmom = std::hypot(casc.px(), casc.py(), casc.pz());
      float ctauXi = o2::constants::physics::MassXiMinus * cascpos / ((cascptotmom + 1e-13) * Xictau);
      float ctauOmega = o2::constants::physics::MassOmegaMinus * cascpos / ((cascptotmom + 1e-13) * Omegactau);

      bool iGoodXiPbPb = std::abs(casc.mOmega() - o2::constants::physics::MassOmegaMinus) > cascSelection.rejcomp &&
                         ctauXi < cascSelection.proplifetime && std::abs(casc.yXi()) < cascSelection.rapCut;
      bool isGoodOmegaPbPb = std::abs(casc.mXi() - o2::constants::physics::MassXiMinus) > cascSelection.rejcomp &&
                             ctauOmega < cascSelection.proplifetime && std::abs(casc.yOmega()) < cascSelection.rapCut;
      if (std::abs(posTrackCast.tpcNSigmaPr()) < strangedEdxNSigmaLoose && std::abs(negTrackCast.tpcNSigmaPi()) < strangedEdxNSigmaLoose && std::abs(bachTrackCast.tpcNSigmaPi()) < strangedEdxNSigmaLoose && casc.sign() < 0) {
        if (doPPAnalysis || (isGoodNegCascadePbPb && iGoodXiPbPb)) {
          SETBIT(compatibleXiMinus, 0);
        }
      }
      if (std::abs(posTrackCast.tpcNSigmaPr()) < strangedEdxNSigma && std::abs(negTrackCast.tpcNSigmaPi()) < strangedEdxNSigma && std::abs(bachTrackCast.tpcNSigmaPi()) < strangedEdxNSigma && casc.sign() < 0) {
        if (doPPAnalysis || (isGoodNegCascadePbPb && iGoodXiPbPb)) {
          SETBIT(compatibleXiMinus, 1);
        }
      }
      if (std::abs(posTrackCast.tpcNSigmaPr()) < strangedEdxNSigmaTight && std::abs(negTrackCast.tpcNSigmaPi()) < strangedEdxNSigmaTight && std::abs(bachTrackCast.tpcNSigmaPi()) < strangedEdxNSigmaTight && casc.sign() < 0) {
        if (doPPAnalysis || (isGoodNegCascadePbPb && iGoodXiPbPb)) {
          SETBIT(compatibleXiMinus, 2);
        }
      }

      if (std::abs(posTrackCast.tpcNSigmaPi()) < strangedEdxNSigmaLoose && std::abs(negTrackCast.tpcNSigmaPr()) < strangedEdxNSigmaLoose && std::abs(bachTrackCast.tpcNSigmaPi()) < strangedEdxNSigmaLoose && casc.sign() > 0) {
        if (doPPAnalysis || (isGoodPosCascadePbPb && iGoodXiPbPb)) {
          SETBIT(compatibleXiPlus, 0);
        }
      }
      if (std::abs(posTrackCast.tpcNSigmaPi()) < strangedEdxNSigma && std::abs(negTrackCast.tpcNSigmaPr()) < strangedEdxNSigma && std::abs(bachTrackCast.tpcNSigmaPi()) < strangedEdxNSigma && casc.sign() > 0) {
        if (doPPAnalysis || (isGoodPosCascadePbPb && iGoodXiPbPb)) {
          SETBIT(compatibleXiPlus, 1);
        }
      }
      if (std::abs(posTrackCast.tpcNSigmaPi()) < strangedEdxNSigmaTight && std::abs(negTrackCast.tpcNSigmaPr()) < strangedEdxNSigmaTight && std::abs(bachTrackCast.tpcNSigmaPi()) < strangedEdxNSigmaTight && casc.sign() > 0) {
        if (doPPAnalysis || (isGoodPosCascadePbPb && iGoodXiPbPb)) {
          SETBIT(compatibleXiPlus, 2);
        }
      }

      if (std::abs(posTrackCast.tpcNSigmaPr()) < strangedEdxNSigmaLoose && std::abs(negTrackCast.tpcNSigmaPi()) < strangedEdxNSigmaLoose && std::abs(bachTrackCast.tpcNSigmaKa()) < strangedEdxNSigmaLoose && casc.sign() < 0) {
        if (doPPAnalysis || (isGoodNegCascadePbPb && isGoodOmegaPbPb)) {
          SETBIT(compatibleOmegaMinus, 0);
        }
      }
      if (std::abs(posTrackCast.tpcNSigmaPr()) < strangedEdxNSigma && std::abs(negTrackCast.tpcNSigmaPi()) < strangedEdxNSigma && std::abs(bachTrackCast.tpcNSigmaKa()) < strangedEdxNSigma && casc.sign() < 0) {
        if (doPPAnalysis || (isGoodNegCascadePbPb && isGoodOmegaPbPb)) {
          SETBIT(compatibleOmegaMinus, 1);
        }
      }
      if (std::abs(posTrackCast.tpcNSigmaPr()) < strangedEdxNSigmaTight && std::abs(negTrackCast.tpcNSigmaPi()) < strangedEdxNSigmaTight && std::abs(bachTrackCast.tpcNSigmaKa()) < strangedEdxNSigmaTight && casc.sign() < 0) {
        if (doPPAnalysis || (isGoodNegCascadePbPb && isGoodOmegaPbPb)) {
          SETBIT(compatibleOmegaMinus, 2);
        }
      }

      if (std::abs(posTrackCast.tpcNSigmaPi()) < strangedEdxNSigmaLoose && std::abs(negTrackCast.tpcNSigmaPr()) < strangedEdxNSigmaLoose && std::abs(bachTrackCast.tpcNSigmaKa()) < strangedEdxNSigmaLoose && casc.sign() > 0) {
        if (doPPAnalysis || (isGoodPosCascadePbPb && isGoodOmegaPbPb)) {
          SETBIT(compatibleOmegaPlus, 0);
        }
      }
      if (std::abs(posTrackCast.tpcNSigmaPi()) < strangedEdxNSigma && std::abs(negTrackCast.tpcNSigmaPr()) < strangedEdxNSigma && std::abs(bachTrackCast.tpcNSigmaKa()) < strangedEdxNSigma && casc.sign() > 0) {
        if (doPPAnalysis || (isGoodPosCascadePbPb && isGoodOmegaPbPb)) {
          SETBIT(compatibleOmegaPlus, 1);
        }
      }
      if (std::abs(posTrackCast.tpcNSigmaPi()) < strangedEdxNSigmaTight && std::abs(negTrackCast.tpcNSigmaPr()) < strangedEdxNSigmaTight && std::abs(bachTrackCast.tpcNSigmaKa()) < strangedEdxNSigmaTight && casc.sign() > 0) {
        if (doPPAnalysis || (isGoodPosCascadePbPb && isGoodOmegaPbPb)) {
          SETBIT(compatibleOmegaPlus, 2);
        }
      }
      float massNSigmaXi = 20.0f;
      float massNSigmaOmega = 20.0f;
      if (useParameterization) {
        massNSigmaXi = (casc.mXi() - fXiMean->Eval(casc.pt())) / (fXiWidth->Eval(casc.pt()) + 1e-6);
        massNSigmaOmega = (casc.mOmega() - fOmegaMean->Eval(casc.pt())) / (fOmegaWidth->Eval(casc.pt()) + 1e-6);
      } else {
        // Load parameters for sideband subtraction
        initParametersFromCCDB(bc);
        if (casc.pt() < minPtForParam || casc.pt() > maxPtForParam) {
          massNSigmaXi = (casc.mXi() - hXiMean->GetBinContent(hXiMean->FindBin(casc.pt()))) / (hXiWidth->GetBinContent(hXiWidth->FindBin(casc.pt())) + 1e-6);
          massNSigmaOmega = (casc.mOmega() - hOmegaMean->GetBinContent(hOmegaMean->FindBin(casc.pt()))) / (hOmegaWidth->GetBinContent(hOmegaWidth->FindBin(casc.pt())) + 1e-6);
        } else {
          massNSigmaXi = (casc.mXi() - hXiMean->Interpolate(casc.pt())) / (hXiWidth->Interpolate(casc.pt()) + 1e-6);
          massNSigmaOmega = (casc.mOmega() - hOmegaMean->Interpolate(casc.pt())) / (hOmegaWidth->Interpolate(casc.pt()) + 1e-6);
        }
      }

      bool cascPhysicalPrimary = false;
      bool trueXiMinus = false;
      bool trueXiPlus = false;
      bool trueOmegaMinus = false;
      bool trueOmegaPlus = false;
      cascPhysicalPrimary = casc.isPhysicalPrimary();
      if (casc.pdgCode() == PDG_t::kXiMinus) {
        trueXiMinus = true;
      }
      if (casc.pdgCode() == PDG_t::kXiPlusBar) {
        trueXiPlus = true;
      }
      if (casc.pdgCode() == PDG_t::kOmegaMinus) {
        trueOmegaMinus = true;
      }
      if (casc.pdgCode() == PDG_t::kOmegaPlusBar) {
        trueOmegaPlus = true;
      }
      if (compatibleXiMinus > 0 && (!doTrueSelectionInMass || (trueXiMinus && cascPhysicalPrimary))) {
        histos.fill(HIST("h3dMassXiMinus"), casc.pt(), casc.mXi(), cent);
      }
      if (compatibleXiPlus > 0 && (!doTrueSelectionInMass || (trueXiPlus && cascPhysicalPrimary))) {
        histos.fill(HIST("h3dMassXiPlus"), casc.pt(), casc.mXi(), cent);
      }
      if (compatibleOmegaMinus > 0 && (!doTrueSelectionInMass || (trueOmegaMinus && cascPhysicalPrimary)) && std::abs(massNSigmaXi) > nSigmaNearXiMassCenter) {
        histos.fill(HIST("h3dMassOmegaMinus"), casc.pt(), casc.mOmega(), cent);
      }
      if (compatibleOmegaPlus > 0 && (!doTrueSelectionInMass || (trueOmegaPlus && cascPhysicalPrimary)) && std::abs(massNSigmaXi) > nSigmaNearXiMassCenter) {
        histos.fill(HIST("h3dMassOmegaPlus"), casc.pt(), casc.mOmega(), cent);
      }

      if (!fillTableOnlyWithCompatible ||
          ( // start major condition check
            ((compatibleXiMinus > 0 || compatibleXiPlus > 0) && std::abs(massNSigmaXi) < maxMassNSigma) ||
            ((compatibleOmegaMinus > 0 || compatibleOmegaPlus > 0) && std::abs(massNSigmaOmega) < maxMassNSigma && std::abs(massNSigmaXi) > nSigmaNearXiMassCenter)) // end major condition check
      ) {
        assocCascades(casc.collisionId(), casc.globalIndex(),
                      compatibleXiMinus, compatibleXiPlus, compatibleOmegaMinus, compatibleOmegaPlus,
                      trueXiMinus, trueXiPlus,
                      trueOmegaMinus, trueOmegaPlus,
                      cascPhysicalPrimary,
                      massNSigmaXi, massNSigmaOmega);
      }
    }
  }
  PROCESS_SWITCH(HStrangeCorrelationFilter, processTriggers, "Produce trigger tables", true);
  PROCESS_SWITCH(HStrangeCorrelationFilter, processTriggersMC, "Produce trigger tables for MC", false);
  PROCESS_SWITCH(HStrangeCorrelationFilter, processV0s, "Produce associated V0 tables", true);
  PROCESS_SWITCH(HStrangeCorrelationFilter, processV0sMC, "Produce associated V0 tables for MC", false);
  PROCESS_SWITCH(HStrangeCorrelationFilter, processAssocPions, "Produce associated Pion tables", false);
  PROCESS_SWITCH(HStrangeCorrelationFilter, processAssocPionsMC, "Produce associated Pion tables for MC", false);
  PROCESS_SWITCH(HStrangeCorrelationFilter, processCascades, "Produce associated cascade tables", true);
  PROCESS_SWITCH(HStrangeCorrelationFilter, processCascadesMC, "Produce associated cascade tables for MC", false);
  PROCESS_SWITCH(HStrangeCorrelationFilter, processAssocHadrons, "Produce associated Hadron tables", true);
  PROCESS_SWITCH(HStrangeCorrelationFilter, processAssocHadronsMC, "Produce associated Hadron tables for MC", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& context)
{
  return WorkflowSpec{
    adaptAnalysisTask<HStrangeCorrelationFilter>(context)};
}
