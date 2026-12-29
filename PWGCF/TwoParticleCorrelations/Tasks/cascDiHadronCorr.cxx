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

/// \file cascDiHadronCorr.cxx
/// \brief This task is to caculate cascades di-hadron correlation
/// \author Fuchun Cui(fcui@cern.ch)
/// \since jun/17/2026

#include "PWGCF/Core/CorrelationContainer.h"
#include "PWGLF/DataModel/LFStrangenessTables.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/Core/RecoDecay.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <DataFormatsParameters/GRPMagField.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/BinningPolicy.h>
#include <Framework/Configurable.h>
#include <Framework/GroupedCombinations.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/StepTHn.h>
#include <Framework/runDataProcessing.h>

#include <TF1.h>
#include <TFile.h>
#include <TH3.h>
#include <TPDGCode.h>
#include <TRandom3.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <string>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace constants::math;

// define the filtered collisions and tracks
#define O2_DEFINE_CONFIGURABLE(NAME, TYPE, DEFAULT, HELP) Configurable<TYPE> NAME{#NAME, (DEFAULT), (HELP)}; // NOLINT(bugprone-macro-parentheses)

struct CascDiHadronCorr {
  Service<ccdb::BasicCCDBManager> ccdb{};

  O2_DEFINE_CONFIGURABLE(cfgCutVtxZ, float, 10.0f, "Accepted z-vertex range")
  O2_DEFINE_CONFIGURABLE(cfgCutPtMin, float, 0.2f, "minimum accepted track pT")
  O2_DEFINE_CONFIGURABLE(cfgCutPtMax, float, 10.0f, "maximum accepted track pT")
  O2_DEFINE_CONFIGURABLE(cfgCutEta, float, 0.8f, "Eta cut")
  O2_DEFINE_CONFIGURABLE(cfgCutChi2prTPCcls, float, 2.5f, "max chi2 per TPC clusters")
  O2_DEFINE_CONFIGURABLE(cfgCutTPCclu, float, 50.0f, "minimum TPC clusters")
  O2_DEFINE_CONFIGURABLE(cfgCutTPCCrossedRows, float, 70.0f, "minimum TPC crossed rows")
  O2_DEFINE_CONFIGURABLE(cfgCutITSclu, float, 5.0f, "minimum ITS clusters")
  O2_DEFINE_CONFIGURABLE(cfgCutDCAz, float, 2.0f, "max DCA to vertex z")
  O2_DEFINE_CONFIGURABLE(cfgCutMerging, float, 0.0, "Merging cut on track merge")
  O2_DEFINE_CONFIGURABLE(cfgSelCollByNch, bool, false, "Select collisions by Nch or centrality")
  O2_DEFINE_CONFIGURABLE(cfgCutMultMin, int, 0, "Minimum multiplicity for collision")
  O2_DEFINE_CONFIGURABLE(cfgCutMultMax, int, 10, "Maximum multiplicity for collision")
  O2_DEFINE_CONFIGURABLE(cfgCutCentMin, float, 0.0f, "Minimum centrality for collision")
  O2_DEFINE_CONFIGURABLE(cfgCutCentMax, float, 100.0f, "Maximum centrality for collision")
  O2_DEFINE_CONFIGURABLE(cfgMixEventNumMin, int, 1, "Minimum number of events to mix")
  O2_DEFINE_CONFIGURABLE(cfgRadiusLow, double, 0.8, "Low radius for merging cut")
  O2_DEFINE_CONFIGURABLE(cfgRadiusHigh, float, 2.5, "High radius for merging cut")
  O2_DEFINE_CONFIGURABLE(cfgSampleSize, double, 10, "Sample size for mixed event")
  O2_DEFINE_CONFIGURABLE(cfgCentEstimator, int, 0, "0:FT0C; 1:FT0CVariant1; 2:FT0M; 3:FT0A")
  O2_DEFINE_CONFIGURABLE(cfgCentTableUnavailable, bool, false, "if a dataset does not provide centrality information")
  O2_DEFINE_CONFIGURABLE(cfgCutOccupancyHigh, int, 2000, "High cut on TPC occupancy")
  O2_DEFINE_CONFIGURABLE(cfgCutOccupancyLow, int, 0, "Low cut on TPC occupancy")
  O2_DEFINE_CONFIGURABLE(cfgEfficiency, std::string, "", "CCDB path to efficiency object")
  O2_DEFINE_CONFIGURABLE(cfgEfficiencyCasc, std::string, "", "CCDB path to efficiency object")
  O2_DEFINE_CONFIGURABLE(cfgCentralityWeight, std::string, "", "CCDB path to centrality weight object")
  O2_DEFINE_CONFIGURABLE(cfgLocalEfficiency, bool, false, "Use local efficiency object")
  O2_DEFINE_CONFIGURABLE(cfgVerbosity, bool, false, "Verbose output")
  O2_DEFINE_CONFIGURABLE(cfgUseEventWeights, bool, false, "Use event weights for mixed event")
  O2_DEFINE_CONFIGURABLE(cfgUsePtOrder, bool, false, "enable trigger pT < associated pT cut")
  O2_DEFINE_CONFIGURABLE(cfgUsePtOrderInMixEvent, bool, true, "enable trigger pT < associated pT cut in mixed event")
  O2_DEFINE_CONFIGURABLE(cfgUseCFStepAll, bool, true, "Filling kCFStepAll")
  O2_DEFINE_CONFIGURABLE(cfgSoloPtTrack, bool, false, "Skip trigger tracks that are alone in their pT bin for same process")
  O2_DEFINE_CONFIGURABLE(cfgSingleSoloPtTrack, bool, false, "Skip associated tracks that are alone in their pT bin for same process, works only if cfgSoloPtTrack is enabled")
  O2_DEFINE_CONFIGURABLE(cfgNSigmapid, std::vector<float>, (std::vector<float>{3, 3, 3}), "tpc NSigma for Pion Proton Kaon")
  O2_DEFINE_CONFIGURABLE(cfgOutputXi, bool, true, "Output Xi-charged correlation")
  O2_DEFINE_CONFIGURABLE(cfgOutputOmega, bool, false, "Output Omega-charged correlation")
  O2_DEFINE_CONFIGURABLE(cfgOutputCascQA, bool, true, "Output QA plots for cascades and daughters")
  struct : ConfigurableGroup {
    std::string prefix = "cfgEvSel";
    O2_DEFINE_CONFIGURABLE(cfgUseAdditionalEventCut, bool, false, "Use additional event cut on mult correlations")
    O2_DEFINE_CONFIGURABLE(cfgEvSelkNoSameBunchPileup, bool, false, "rejects collisions which are associated with the same found-by-T0 bunch crossing")
    O2_DEFINE_CONFIGURABLE(cfgEvSelkNoITSROFrameBorder, bool, false, "reject events at ITS ROF border")
    O2_DEFINE_CONFIGURABLE(cfgEvSelkNoTimeFrameBorder, bool, false, "reject events at TF border")
    O2_DEFINE_CONFIGURABLE(cfgEvSelkIsGoodZvtxFT0vsPV, bool, false, "removes collisions with large differences between z of PV by tracks and z of PV from FT0 A-C time difference, use this cut at low multiplicities with caution")
    O2_DEFINE_CONFIGURABLE(cfgEvSelkNoCollInTimeRangeStandard, bool, false, "no collisions in specified time range")
    O2_DEFINE_CONFIGURABLE(cfgEvSelkIsGoodITSLayersAll, bool, true, "cut time intervals with dead ITS staves")
    O2_DEFINE_CONFIGURABLE(cfgEvSelkNoCollInRofStandard, bool, false, "no other collisions in this Readout Frame with per-collision multiplicity above threshold")
    O2_DEFINE_CONFIGURABLE(cfgEvSelkNoHighMultCollInPrevRof, bool, false, "veto an event if FT0C amplitude in previous ITS ROF is above threshold")
    O2_DEFINE_CONFIGURABLE(cfgEvSelMultCorrelation, bool, true, "Multiplicity correlation cut")
    O2_DEFINE_CONFIGURABLE(cfgEvSelV0AT0ACut, bool, true, "V0A T0A 5 sigma cut")
    O2_DEFINE_CONFIGURABLE(cfgEvSelOccupancy, bool, true, "Occupancy cut")
    O2_DEFINE_CONFIGURABLE(cfgEvSelHaveXi, bool, false, "reject the collisions without any Xi reconstracted")
    O2_DEFINE_CONFIGURABLE(cfgEvSelHaveOmega, bool, false, "reject the collisions without any Omega reconstracted")
    O2_DEFINE_CONFIGURABLE(cfgEvSelHaveCascMixed, bool, false, "Use only cascades event in mixing")
    O2_DEFINE_CONFIGURABLE(cfgUesCascWeight, bool, false, "Use a event weight normalized by trigger number")
    O2_DEFINE_CONFIGURABLE(cfgEvSelBkgRatio, std::string, "", "CCDB path to cascades background ratio object")
  } cfgEvSel;
  struct : ConfigurableGroup {
    O2_DEFINE_CONFIGURABLE(cfgMultCentHighCutFunction, std::string, "[0] + [1]*x + [2]*x*x + [3]*x*x*x + [4]*x*x*x*x + 10.*([5] + [6]*x + [7]*x*x + [8]*x*x*x + [9]*x*x*x*x)", "Functional for multiplicity correlation cut");
    O2_DEFINE_CONFIGURABLE(cfgMultCentLowCutFunction, std::string, "[0] + [1]*x + [2]*x*x + [3]*x*x*x + [4]*x*x*x*x - 3.*([5] + [6]*x + [7]*x*x + [8]*x*x*x + [9]*x*x*x*x)", "Functional for multiplicity correlation cut");
    O2_DEFINE_CONFIGURABLE(cfgMultT0CCutEnabled, bool, false, "Enable Global multiplicity vs T0C centrality cut")
    Configurable<std::vector<double>> cfgMultT0CCutPars{"cfgMultT0CCutPars", std::vector<double>{143.04, -4.58368, 0.0766055, -0.000727796, 2.86153e-06, 23.3108, -0.36304, 0.00437706, -4.717e-05, 1.98332e-07}, "Global multiplicity vs T0C centrality cut parameter values"};
    O2_DEFINE_CONFIGURABLE(cfgMultPVT0CCutEnabled, bool, false, "Enable PV multiplicity vs T0C centrality cut")
    Configurable<std::vector<double>> cfgMultPVT0CCutPars{"cfgMultPVT0CCutPars", std::vector<double>{195.357, -6.15194, 0.101313, -0.000955828, 3.74793e-06, 30.0326, -0.43322, 0.00476265, -5.11206e-05, 2.13613e-07}, "PV multiplicity vs T0C centrality cut parameter values"};
    O2_DEFINE_CONFIGURABLE(cfgMultMultPVHighCutFunction, std::string, "[0]+[1]*x + 5.*([2]+[3]*x)", "Functional for multiplicity correlation cut");
    O2_DEFINE_CONFIGURABLE(cfgMultMultPVLowCutFunction, std::string, "[0]+[1]*x - 5.*([2]+[3]*x)", "Functional for multiplicity correlation cut");
    O2_DEFINE_CONFIGURABLE(cfgMultGlobalPVCutEnabled, bool, false, "Enable global multiplicity vs PV multiplicity cut")
    Configurable<std::vector<double>> cfgMultGlobalPVCutPars{"cfgMultGlobalPVCutPars", std::vector<double>{-0.140809, 0.734344, 2.77495, 0.0165935}, "PV multiplicity vs T0C centrality cut parameter values"};
    O2_DEFINE_CONFIGURABLE(cfgMultMultV0AHighCutFunction, std::string, "[0] + [1]*x + [2]*x*x + [3]*x*x*x + [4]*x*x*x*x + 4.*([5] + [6]*x + [7]*x*x + [8]*x*x*x + [9]*x*x*x*x)", "Functional for multiplicity correlation cut");
    O2_DEFINE_CONFIGURABLE(cfgMultMultV0ALowCutFunction, std::string, "[0] + [1]*x + [2]*x*x + [3]*x*x*x + [4]*x*x*x*x - 3.*([5] + [6]*x + [7]*x*x + [8]*x*x*x + [9]*x*x*x*x)", "Functional for multiplicity correlation cut");
    O2_DEFINE_CONFIGURABLE(cfgMultMultV0ACutEnabled, bool, false, "Enable global multiplicity vs V0A multiplicity cut")
    Configurable<std::vector<double>> cfgMultMultV0ACutPars{"cfgMultMultV0ACutPars", std::vector<double>{534.893, 184.344, 0.423539, -0.00331436, 5.34622e-06, 871.239, 53.3735, -0.203528, 0.000122758, 5.41027e-07}, "Global multiplicity vs V0A multiplicity cut parameter values"};
    std::vector<double> multT0CCutPars;
    std::vector<double> multPVT0CCutPars;
    std::vector<double> multGlobalPVCutPars;
    std::vector<double> multMultV0ACutPars;
    TF1* fMultPVT0CCutLow = nullptr;
    TF1* fMultPVT0CCutHigh = nullptr;
    TF1* fMultT0CCutLow = nullptr;
    TF1* fMultT0CCutHigh = nullptr;
    TF1* fMultGlobalPVCutLow = nullptr;
    TF1* fMultGlobalPVCutHigh = nullptr;
    TF1* fMultMultV0ACutLow = nullptr;
    TF1* fMultMultV0ACutHigh = nullptr;
    TF1* fT0AV0AMean = nullptr;
    TF1* fT0AV0ASigma = nullptr;
  } cfgFuncParas;
  struct : ConfigurableGroup {
    std::string prefix = "cascBuilderOpts";
    // topological cut for cascade
    O2_DEFINE_CONFIGURABLE(cfgcasc_radius, float, 0.5f, "minimum decay radius")
    O2_DEFINE_CONFIGURABLE(cfgcasc_casccospa, float, 0.99f, "minimum cosine of pointing angle")
    O2_DEFINE_CONFIGURABLE(cfgcasc_v0cospa, float, 0.99f, "minimum cosine of pointing angle")
    O2_DEFINE_CONFIGURABLE(cfgcasc_dcav0topv, float, 0.01f, "minimum daughter DCA to PV")
    O2_DEFINE_CONFIGURABLE(cfgcasc_dcabachtopv, float, 0.01f, "minimum bachelor DCA to PV")
    O2_DEFINE_CONFIGURABLE(cfgcasc_dcaLapitopv, float, 0.1f, "minimum pion from casc->Lambda->Pi DCA to PV")
    O2_DEFINE_CONFIGURABLE(cfgcasc_dcaLaprtopv, float, 0.1f, "minimum proton from casc->Lambda->Pr DCA to PV")
    O2_DEFINE_CONFIGURABLE(cfgcasc_dcacascdau, float, 0.3f, "maximum DCA among cascade daughters")
    O2_DEFINE_CONFIGURABLE(cfgcasc_dcav0dau, float, 1.0f, "maximum DCA among V0 daughters")
    O2_DEFINE_CONFIGURABLE(cfgcasc_mlambdawindow, float, 0.04f, "Invariant mass window of lambda")
    O2_DEFINE_CONFIGURABLE(cfgcasc_compmassrej, float, 0.008f, "competing mass rejection of cascades")
  } cascBuilderOpts;
  struct : ConfigurableGroup {
    std::string prefix = "trkQualityOpts";
    O2_DEFINE_CONFIGURABLE(cfgCutEta, float, 0.8f, "Eta range for tracks")
    O2_DEFINE_CONFIGURABLE(cfgCutPtDauMin, float, 0.2f, "Minimal pT for daughter tracks")
    O2_DEFINE_CONFIGURABLE(cfgCutPtDauMax, float, 10.0f, "Maximal pT for daughter tracks")
    // track quality selections for daughter track
    O2_DEFINE_CONFIGURABLE(cfgMaxITSNCls, int, 10, "check maximum number of ITS clusters")
    O2_DEFINE_CONFIGURABLE(cfgMinITSNCls, int, -1, "check minimum number of ITS clusters")
    O2_DEFINE_CONFIGURABLE(cfgTPCNCls, int, 0, "check minimum number of TPC hits")
    O2_DEFINE_CONFIGURABLE(cfgTPCCrossedRows, int, 0, "check minimum number of TPC crossed rows")
    O2_DEFINE_CONFIGURABLE(cfgCutChi2prTPCcls, float, 2.5, "max chi2 per TPC clusters for cascades daughters")
  } trkQualityOpts;

  SliceCache cache;

  ConfigurableAxis axisVertex{"axisVertex", {10, -10, 10}, "vertex axis for histograms"};
  ConfigurableAxis axisMultiplicity{"axisMultiplicity", {VARIABLE_WIDTH, 0, 10, 20, 40, 60, 80, 100, 120, 140, 160, 180, 200, 220, 240, 260}, "multiplicity axis for histograms"};
  ConfigurableAxis axisCentrality{"axisCentrality", {VARIABLE_WIDTH, 0, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100}, "centrality axis for histograms"};
  ConfigurableAxis axisPt{"axisPt", {VARIABLE_WIDTH, 0.2, 0.5, 1, 1.5, 2, 3, 4, 6, 10}, "pt axis for histograms"};
  ConfigurableAxis axisDeltaPhi{"axisDeltaPhi", {72, -PIHalf, PIHalf * 3}, "delta phi axis for histograms"};
  ConfigurableAxis axisDeltaEta{"axisDeltaEta", {48, -2.4, 2.4}, "delta eta axis for histograms"};
  ConfigurableAxis axisPtTrigger{"axisPtTrigger", {VARIABLE_WIDTH, 0.2, 0.5, 1, 1.5, 2, 3, 4, 6, 10}, "pt trigger axis for histograms"};
  ConfigurableAxis axisPtAssoc{"axisPtAssoc", {VARIABLE_WIDTH, 0.2, 0.5, 1, 1.5, 2, 3, 4, 6, 10}, "pt associated axis for histograms"};
  ConfigurableAxis axisVtxMix{"axisVtxMix", {VARIABLE_WIDTH, -10, -9, -8, -7, -6, -5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10}, "vertex axis for mixed event histograms"};
  ConfigurableAxis axisMultMix{"axisMultMix", {VARIABLE_WIDTH, 0, 10, 20, 40, 60, 80, 100, 120, 140, 160, 180, 200, 220, 240, 260}, "multiplicity / centrality axis for mixed event histograms"};
  ConfigurableAxis axisSample{"axisSample", {cfgSampleSize, 0, cfgSampleSize}, "sample axis for histograms"};
  ConfigurableAxis axisInvMass{"axisInvMass", {VARIABLE_WIDTH, 1.7, 1.75, 1.8, 1.85, 1.9, 1.95, 2.0, 5.0}, "invariant mass axis for histograms"};

  ConfigurableAxis axisVertexEfficiency{"axisVertexEfficiency", {10, -10, 10}, "vertex axis for efficiency histograms"};
  ConfigurableAxis axisEtaEfficiency{"axisEtaEfficiency", {20, -1.0, 1.0}, "eta axis for efficiency histograms"};
  ConfigurableAxis axisPtEfficiency{"axisPtEfficiency", {VARIABLE_WIDTH, 0.2, 0.5, 1, 1.5, 2, 3, 4, 6, 10}, "pt axis for efficiency histograms"};

  // make the filters and cuts.
  Filter collisionFilter = (nabs(aod::collision::posZ) < cfgCutVtxZ);
  Filter trackFilter = (nabs(aod::track::eta) < cfgCutEta) && (aod::track::pt > cfgCutPtMin) && (aod::track::pt < cfgCutPtMax) && ((requireGlobalTrackInFilter()) || (aod::track::isGlobalTrackSDD == static_cast<uint8_t>(true))) && (aod::track::tpcChi2NCl < cfgCutChi2prTPCcls) && (nabs(aod::track::dcaZ) < cfgCutDCAz);
  using FilteredCollisions = soa::Filtered<soa::Join<aod::Collisions, aod::EvSel, aod::CentFT0Cs, aod::CentFT0CVariant1s, aod::CentFT0Ms, aod::CentFV0As, aod::Mults>>;
  using FilteredTracks = soa::Filtered<soa::Join<aod::Tracks, aod::TrackSelection, aod::TracksExtra, aod::TracksDCA>>;
  using FilteredTracksWithMCLabels = soa::Filtered<soa::Join<aod::Tracks, aod::TrackSelection, aod::TracksExtra, aod::TracksDCA, aod::McTrackLabels>>;
  using TracksPID = soa::Join<aod::pidTPCPi, aod::pidTPCKa, aod::pidTPCPr>;
  using DaughterTracks = soa::Join<aod::Tracks, aod::TrackSelection, aod::TracksExtra, aod::TracksDCA, TracksPID, o2::aod::TrackSelectionExtension>;

  // Filter for MCParticle
  Filter particleFilter = (nabs(aod::mcparticle::eta) < cfgCutEta) && (aod::mcparticle::pt > cfgCutPtMin) && (aod::mcparticle::pt < cfgCutPtMax);
  using FilteredMcParticles = soa::Filtered<aod::McParticles>;

  // Filter for MCcollisions
  Filter mccollisionFilter = nabs(aod::mccollision::posZ) < cfgCutVtxZ;
  using FilteredMcCollisions = soa::Filtered<aod::McCollisions>;

  using SmallGroupMcCollisions = soa::SmallGroups<soa::Join<aod::McCollisionLabels, aod::Collisions, aod::EvSel, aod::CentFT0Cs, aod::CentFT0CVariant1s, aod::CentFT0Ms, aod::CentFV0As, aod::Mults>>;

  Preslice<aod::CascDatas> perCollision = aod::cascdata::collisionId;
  PresliceUnsorted<aod::McCollisionLabels> collisionPerMCCollision = aod::mccollisionlabel::mcCollisionId;

  // Corrections
  TH3D* mEfficiency = nullptr;
  TH3D* mEfficiencyCasc = nullptr;
  TH1D* mCentralityWeight = nullptr;
  TH3D* mBkgRatio = nullptr;
  bool correctionsLoaded = false;

  // Define the outputs
  OutputObj<CorrelationContainer> same{"sameEvent"};
  OutputObj<CorrelationContainer> mixed{"mixedEvent"};
  HistogramRegistry registry{"registry"};

  // define global variables
  TRandom3* gRandom = new TRandom3();
  enum CentEstimators {
    kCentFT0C = 0,
    kCentFT0CVariant1,
    kCentFT0M,
    kCentFV0A,
    // Count the total number of enum
    kCount_CentEstimators
  };
  enum EventType {
    SameEvent = 1,
    MixedEvent = 3
  };

  // buffer for mixevents
  struct ValidCollision {
    struct ValidParticle {
      float eta;
      float phi;
      float pt;
    };
    float pvz = 0;
    float mult = 0;
    std::vector<ValidParticle> assocParticles;
    void addValidParticle(float eta, float phi, float pt)
    {
      ValidParticle particle{.eta = eta, .phi = phi, .pt = pt};
      assocParticles.push_back(particle);
    }
  };
  using ValidCollisions = std::vector<std::vector<ValidCollision>>;
  ValidCollisions validCollisions;

  double masslow = 0;
  double massup = 0;

  // persistent caches
  std::vector<float> efficiencyAssociatedCache;

  std::vector<float> cfgNSigma;

  void init(InitContext&)
  {
    if (cfgCentTableUnavailable && !cfgSelCollByNch) {
      LOGF(fatal, "Centrality table is unavailable, cannot select collisions by centrality");
    }
    const AxisSpec axisPhi{72, 0.0, constants::math::TwoPI, "#varphi"};
    const AxisSpec axisEta{40, -1., 1., "#eta"};
    o2::framework::AxisSpec axismass = axisInvMass;
    int nMasssBinEdges = axismass.binEdges.size();
    masslow = axismass.binEdges[0];
    massup = axismass.binEdges[nMasssBinEdges - 1];
    cfgNSigma = cfgNSigmapid;

    ccdb->setURL("http://alice-ccdb.cern.ch");
    ccdb->setCaching(true);
    auto now = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
    ccdb->setCreatedNotAfter(now);

    LOGF(info, "Starting init");

    // Event Counter
    if (doprocessSame && cfgEvSel.cfgUseAdditionalEventCut.value) {
      registry.add("hEventCountSpecific", "Number of Event;; Count", {HistType::kTH1D, {{12, 0, 12}}});
      registry.get<TH1>(HIST("hEventCountSpecific"))->GetXaxis()->SetBinLabel(1, "after sel8");
      registry.get<TH1>(HIST("hEventCountSpecific"))->GetXaxis()->SetBinLabel(2, "kNoSameBunchPileup");
      registry.get<TH1>(HIST("hEventCountSpecific"))->GetXaxis()->SetBinLabel(3, "kNoITSROFrameBorder");
      registry.get<TH1>(HIST("hEventCountSpecific"))->GetXaxis()->SetBinLabel(4, "kNoTimeFrameBorder");
      registry.get<TH1>(HIST("hEventCountSpecific"))->GetXaxis()->SetBinLabel(5, "kIsGoodZvtxFT0vsPV");
      registry.get<TH1>(HIST("hEventCountSpecific"))->GetXaxis()->SetBinLabel(6, "kNoCollInTimeRangeStandard");
      registry.get<TH1>(HIST("hEventCountSpecific"))->GetXaxis()->SetBinLabel(7, "kIsGoodITSLayersAll");
      registry.get<TH1>(HIST("hEventCountSpecific"))->GetXaxis()->SetBinLabel(8, "kNoCollInRofStandard");
      registry.get<TH1>(HIST("hEventCountSpecific"))->GetXaxis()->SetBinLabel(9, "kNoHighMultCollInPrevRof");
      registry.get<TH1>(HIST("hEventCountSpecific"))->GetXaxis()->SetBinLabel(10, "occupancy");
      registry.get<TH1>(HIST("hEventCountSpecific"))->GetXaxis()->SetBinLabel(11, "MultCorrelation");
      registry.get<TH1>(HIST("hEventCountSpecific"))->GetXaxis()->SetBinLabel(12, "cfgEvSelV0AT0ACut");
    }

    if (cfgEvSel.cfgEvSelkNoHighMultCollInPrevRof.value) {
      cfgFuncParas.multT0CCutPars = cfgFuncParas.cfgMultT0CCutPars;
      cfgFuncParas.multPVT0CCutPars = cfgFuncParas.cfgMultPVT0CCutPars;
      cfgFuncParas.multGlobalPVCutPars = cfgFuncParas.cfgMultGlobalPVCutPars;
      cfgFuncParas.multMultV0ACutPars = cfgFuncParas.cfgMultMultV0ACutPars;
      cfgFuncParas.fMultPVT0CCutLow = new TF1("fMultPVT0CCutLow", cfgFuncParas.cfgMultCentLowCutFunction->c_str(), 0, 100);
      cfgFuncParas.fMultPVT0CCutLow->SetParameters(cfgFuncParas.multPVT0CCutPars.data());
      cfgFuncParas.fMultPVT0CCutHigh = new TF1("fMultPVT0CCutHigh", cfgFuncParas.cfgMultCentHighCutFunction->c_str(), 0, 100);
      cfgFuncParas.fMultPVT0CCutHigh->SetParameters(cfgFuncParas.multPVT0CCutPars.data());

      cfgFuncParas.fMultT0CCutLow = new TF1("fMultT0CCutLow", cfgFuncParas.cfgMultCentLowCutFunction->c_str(), 0, 100);
      cfgFuncParas.fMultT0CCutLow->SetParameters(cfgFuncParas.multT0CCutPars.data());
      cfgFuncParas.fMultT0CCutHigh = new TF1("fMultT0CCutHigh", cfgFuncParas.cfgMultCentHighCutFunction->c_str(), 0, 100);
      cfgFuncParas.fMultT0CCutHigh->SetParameters(cfgFuncParas.multT0CCutPars.data());

      cfgFuncParas.fMultGlobalPVCutLow = new TF1("fMultGlobalPVCutLow", cfgFuncParas.cfgMultMultPVLowCutFunction->c_str(), 0, 4000);
      cfgFuncParas.fMultGlobalPVCutLow->SetParameters(cfgFuncParas.multGlobalPVCutPars.data());
      cfgFuncParas.fMultGlobalPVCutHigh = new TF1("fMultGlobalPVCutHigh", cfgFuncParas.cfgMultMultPVHighCutFunction->c_str(), 0, 4000);
      cfgFuncParas.fMultGlobalPVCutHigh->SetParameters(cfgFuncParas.multGlobalPVCutPars.data());

      cfgFuncParas.fMultMultV0ACutLow = new TF1("fMultMultV0ACutLow", cfgFuncParas.cfgMultMultV0ALowCutFunction->c_str(), 0, 4000);
      cfgFuncParas.fMultMultV0ACutLow->SetParameters(cfgFuncParas.multMultV0ACutPars.data());
      cfgFuncParas.fMultMultV0ACutHigh = new TF1("fMultMultV0ACutHigh", cfgFuncParas.cfgMultMultV0AHighCutFunction->c_str(), 0, 4000);
      cfgFuncParas.fMultMultV0ACutHigh->SetParameters(cfgFuncParas.multMultV0ACutPars.data());

      cfgFuncParas.fT0AV0AMean = new TF1("fT0AV0AMean", "[0]+[1]*x", 0, 200000);
      cfgFuncParas.fT0AV0AMean->SetParameters(-1601.0581, 9.417652e-01);
      cfgFuncParas.fT0AV0ASigma = new TF1("fT0AV0ASigma", "[0]+[1]*x+[2]*x*x+[3]*x*x*x+[4]*x*x*x*x", 0, 200000);
      cfgFuncParas.fT0AV0ASigma->SetParameters(463.4144, 6.796509e-02, -9.097136e-07, 7.971088e-12, -2.600581e-17);
    }

    std::string hCentTitle = "Centrality distribution, Estimator " + std::to_string(cfgCentEstimator);
    // Make histograms to check the distributions after cuts
    if (doprocessSame) {
      registry.add("deltaEta_deltaPhi_same", "", {HistType::kTH2D, {axisDeltaPhi, axisDeltaEta}}); // check to see the delta eta and delta phi distribution
      registry.add("deltaEta_deltaPhi_mixed", "", {HistType::kTH2D, {axisDeltaPhi, axisDeltaEta}});
      registry.add("Phi", "Phi", {HistType::kTH1D, {axisPhi}});
      registry.add("Eta", "Eta", {HistType::kTH1D, {axisEta}});
      registry.add("EtaCorrected", "EtaCorrected", {HistType::kTH1D, {axisEta}});
      registry.add("pT", "pT", {HistType::kTH1D, {axisPtTrigger}});
      registry.add("pTCorrected", "pTCorrected", {HistType::kTH1D, {axisPtTrigger}});
      registry.add("Nch", "N_{ch}", {HistType::kTH1D, {axisMultiplicity}});
      registry.add("Nch_used", "N_{ch}", {HistType::kTH1D, {axisMultiplicity}}); // histogram to see how many events are in the same and mixed event
      registry.add("Centrality", hCentTitle.c_str(), {HistType::kTH1D, {{100, 0, 100}}});
      registry.add("CentralityWeighted", hCentTitle.c_str(), {HistType::kTH1D, {{100, 0, 100}}});
      registry.add("Centrality_used", hCentTitle.c_str(), {HistType::kTH1D, {{100, 0, 100}}}); // histogram to see how many events are in the same and mixed event
      registry.add("zVtx", "zVtx", {HistType::kTH1D, {axisVertex}});
      registry.add("zVtx_used", "zVtx_used", {HistType::kTH1D, {axisVertex}});
      registry.add("Trig_hist", "", {HistType::kTHnSparseF, {{axisSample, axisVertex, axisPtTrigger}}});
    }
    if (doprocessMixedBuffer || doprocessMixedBufferCasc) {
      registry.add("EventPoolMixed", "", {HistType::kTH2D, {axisMultMix, axisVtxMix}});
    }
    if (cfgSoloPtTrack && doprocessSame) {
      registry.add("Nch_final_pt", "pT", {HistType::kTH1D, {axisPtTrigger}});
      registry.add("Solo_tracks_trigger", "pT", {HistType::kTH1D, {axisPtTrigger}});
      if (!cfgSingleSoloPtTrack) {
        registry.add("Solo_tracks_assoc", "pT", {HistType::kTH1D, {axisPtAssoc}});
      }
    }
    if (cfgOutputXi || cfgOutputOmega) {
      if (!cfgCentTableUnavailable) {
        registry.add("Invmass", "", {HistType::kTHnSparseF, {{axisPtTrigger, axisInvMass, axisEta, axisCentrality}}});
      }
    }

    registry.add("eventcount", "bin", {HistType::kTH1F, {{4, 0, 4, "bin"}}}); // histogram to see how many events are in the same and mixed event
    if (doprocessMCSame && doprocessOntheflySame) {
      LOGF(fatal, "Full simulation and on-the-fly processing of same event not supported");
    }
    if (doprocessMCMixed && doprocessOntheflyMixed) {
      LOGF(fatal, "Full simulation and on-the-fly processing of mixed event not supported");
    }
    if (doprocessMCSame || doprocessMCSameCasc) {
      registry.add("MCTrue/MCeventcount", "MCeventcount", {HistType::kTH1F, {{5, 0, 5, "bin"}}}); // histogram to see how many events are in the same and mixed event
      registry.get<TH1>(HIST("MCTrue/MCeventcount"))->GetXaxis()->SetBinLabel(2, "same all");
      registry.get<TH1>(HIST("MCTrue/MCeventcount"))->GetXaxis()->SetBinLabel(3, "same reco");
      registry.get<TH1>(HIST("MCTrue/MCeventcount"))->GetXaxis()->SetBinLabel(4, "mixed all");
      registry.get<TH1>(HIST("MCTrue/MCeventcount"))->GetXaxis()->SetBinLabel(5, "mixed reco");
      registry.add("MCTrue/MCCentrality", hCentTitle.c_str(), {HistType::kTH1D, {axisCentrality}});
      registry.add("MCTrue/MCNch", "N_{ch}", {HistType::kTH1D, {axisMultiplicity}});
      registry.add("MCTrue/MCzVtx", "MCzVtx", {HistType::kTH1D, {axisVertex}});
      registry.add("MCTrue/MCPhi", "MCPhi", {HistType::kTH1D, {axisPhi}});
      registry.add("MCTrue/MCEta", "MCEta", {HistType::kTH1D, {axisEta}});
      registry.add("MCTrue/MCpT", "MCpT", {HistType::kTH1D, {axisPtTrigger}});
      registry.add("MCTrue/MCTrig_hist", "", {HistType::kTHnSparseF, {{axisSample, axisVertex, axisPtTrigger}}});
      registry.add("MCTrue/MCdeltaEta_deltaPhi_same", "", {HistType::kTH2D, {axisDeltaPhi, axisDeltaEta}}); // check to see the delta eta and delta phi distribution
      registry.add("MCTrue/MCdeltaEta_deltaPhi_mixed", "", {HistType::kTH2D, {axisDeltaPhi, axisDeltaEta}});
    }
    if (doprocessMCEfficiency) {
      registry.add("MCEffeventcount", "bin", {HistType::kTH1F, {{5, 0, 5, "bin"}}});
      registry.get<TH1>(HIST("MCEffeventcount"))->GetXaxis()->SetBinLabel(1, "All");
      registry.get<TH1>(HIST("MCEffeventcount"))->GetXaxis()->SetBinLabel(2, "MC");
      registry.get<TH1>(HIST("MCEffeventcount"))->GetXaxis()->SetBinLabel(3, "Reco Primary");
      registry.get<TH1>(HIST("MCEffeventcount"))->GetXaxis()->SetBinLabel(4, "Reco All");
      registry.get<TH1>(HIST("MCEffeventcount"))->GetXaxis()->SetBinLabel(5, "Fake");
      registry.add("MCGen", "MCGen", {HistType::kTH1D, {axisPtEfficiency}});
      registry.add("MCRec", "MCRec", {HistType::kTH1D, {axisPtEfficiency}});
      registry.add("MCRecPri", "MCRecPri", {HistType::kTH1D, {axisPtEfficiency}});
    }

    if (cfgOutputCascQA) {
      registry.add("QAhisto/hqaTPCNClsbefore", "", {HistType::kTH1D, {{100, 0, 300}}});
      registry.add("QAhisto/hqaTPCCrossedRowsbefore", "", {HistType::kTH1D, {{100, 0, 300}}});
      registry.add("QAhisto/hqaChi2prTPCclsbefore", "", {HistType::kTH1D, {{100, 0, 10}}});
      registry.add("QAhisto/hqaTPCNClsafter", "", {HistType::kTH1D, {{100, 0, 200}}});
      registry.add("QAhisto/hqaTPCCrossedRowsafter", "", {HistType::kTH1D, {{100, 0, 200}}});
      registry.add("QAhisto/hqaChi2prTPCclsafter", "", {HistType::kTH1D, {{100, 0, 10}}});

      registry.add("QAhisto/Xi/hqaCascRadiusbefore", "", {HistType::kTH1D, {{1000, 0, 100}}});
      registry.add("QAhisto/Xi/hqaCascRadiusafter", "", {HistType::kTH1D, {{1000, 0, 100}}});
      registry.add("QAhisto/Xi/hqaCasccosPAbefore", "", {HistType::kTH1D, {{1000, 0.95, 1}}});
      registry.add("QAhisto/Xi/hqaCasccosPAafter", "", {HistType::kTH1D, {{1000, 0.95, 1}}});
      registry.add("QAhisto/Xi/hqaCascV0cosPAbefore", "", {HistType::kTH1D, {{1000, 0.95, 1}}});
      registry.add("QAhisto/Xi/hqaCascV0cosPAafter", "", {HistType::kTH1D, {{1000, 0.95, 1}}});
      registry.add("QAhisto/Xi/hqadcaCascV0toPVbefore", "", {HistType::kTH1D, {{1000, 0, 10}}});
      registry.add("QAhisto/Xi/hqadcaCascV0toPVafter", "", {HistType::kTH1D, {{1000, 0, 10}}});
      registry.add("QAhisto/Xi/hqadcaCascBachtoPVbefore", "", {HistType::kTH1D, {{1000, -10, 10}}});
      registry.add("QAhisto/Xi/hqadcaCascBachtoPVafter", "", {HistType::kTH1D, {{1000, -10, 10}}});
      registry.add("QAhisto/Xi/hqadcaCascLaprtoPVbefore", "", {HistType::kTH1D, {{1000, -10, 10}}});
      registry.add("QAhisto/Xi/hqadcaCascLaprtoPVafter", "", {HistType::kTH1D, {{1000, -10, 10}}});
      registry.add("QAhisto/Xi/hqadcaCascLapitoPVbefore", "", {HistType::kTH1D, {{1000, -10, 10}}});
      registry.add("QAhisto/Xi/hqadcaCascLapitoPVafter", "", {HistType::kTH1D, {{1000, -10, 10}}});
      registry.add("QAhisto/Xi/hqadcaCascdaubefore", "", {HistType::kTH1D, {{100, 0, 1}}});
      registry.add("QAhisto/Xi/hqadcaCascdauafter", "", {HistType::kTH1D, {{100, 0, 1}}});
      registry.add("QAhisto/Xi/hqadcaCascV0daubefore", "", {HistType::kTH1D, {{100, 0, 1}}});
      registry.add("QAhisto/Xi/hqadcaCascV0dauafter", "", {HistType::kTH1D, {{100, 0, 1}}});
      registry.add("QAhisto/Xi/hqaLambdaMassbefore", "", {HistType::kTH1D, {{160, 1.08, 1.16}}});
      registry.add("QAhisto/Xi/hqaLambdaMassafter", "", {HistType::kTH1D, {{160, 1.08, 1.16}}});

      registry.add("QAhisto/Omega/hqaCascRadiusbefore", "", {HistType::kTH1D, {{1000, 0, 100}}});
      registry.add("QAhisto/Omega/hqaCascRadiusafter", "", {HistType::kTH1D, {{1000, 0, 100}}});
      registry.add("QAhisto/Omega/hqaCasccosPAbefore", "", {HistType::kTH1D, {{1000, 0.95, 1}}});
      registry.add("QAhisto/Omega/hqaCasccosPAafter", "", {HistType::kTH1D, {{1000, 0.95, 1}}});
      registry.add("QAhisto/Omega/hqaCascV0cosPAbefore", "", {HistType::kTH1D, {{1000, 0.95, 1}}});
      registry.add("QAhisto/Omega/hqaCascV0cosPAafter", "", {HistType::kTH1D, {{1000, 0.95, 1}}});
      registry.add("QAhisto/Omega/hqadcaCascV0toPVbefore", "", {HistType::kTH1D, {{1000, 0, 10}}});
      registry.add("QAhisto/Omega/hqadcaCascV0toPVafter", "", {HistType::kTH1D, {{1000, 0, 10}}});
      registry.add("QAhisto/Omega/hqadcaCascBachtoPVbefore", "", {HistType::kTH1D, {{1000, -10, 10}}});
      registry.add("QAhisto/Omega/hqadcaCascBachtoPVafter", "", {HistType::kTH1D, {{1000, -10, 10}}});
      registry.add("QAhisto/Omega/hqadcaCascLaprtoPVbefore", "", {HistType::kTH1D, {{1000, -10, 10}}});
      registry.add("QAhisto/Omega/hqadcaCascLaprtoPVafter", "", {HistType::kTH1D, {{1000, -10, 10}}});
      registry.add("QAhisto/Omega/hqadcaCascLapitoPVbefore", "", {HistType::kTH1D, {{1000, -10, 10}}});
      registry.add("QAhisto/Omega/hqadcaCascLapitoPVafter", "", {HistType::kTH1D, {{1000, -10, 10}}});
      registry.add("QAhisto/Omega/hqadcaCascdaubefore", "", {HistType::kTH1D, {{100, 0, 1}}});
      registry.add("QAhisto/Omega/hqadcaCascdauafter", "", {HistType::kTH1D, {{100, 0, 1}}});
      registry.add("QAhisto/Omega/hqadcaCascV0daubefore", "", {HistType::kTH1D, {{100, 0, 1}}});
      registry.add("QAhisto/Omega/hqadcaCascV0dauafter", "", {HistType::kTH1D, {{100, 0, 1}}});
      registry.add("QAhisto/Omega/hqaLambdaMassbefore", "", {HistType::kTH1D, {{160, 1.08, 1.16}}});
      registry.add("QAhisto/Omega/hqaLambdaMassafter", "", {HistType::kTH1D, {{160, 1.08, 1.16}}});
    }
    LOGF(info, "Initializing correlation container");
    std::vector<AxisSpec> corrAxis = {{axisSample, "Sample"},
                                      {axisVertex, "z-vtx (cm)"},
                                      {axisPtTrigger, "p_{T} (GeV/c)"},
                                      {axisPtAssoc, "p_{T} (GeV/c)"},
                                      {axisDeltaPhi, "#Delta#varphi (rad)"},
                                      {axisDeltaEta, "#Delta#eta"}};
    std::vector<AxisSpec> effAxis = {
      {axisEtaEfficiency, "#eta"},
      {axisPtEfficiency, "p_{T} (GeV/c)"},
      {axisVertexEfficiency, "z-vtx (cm)"},
    };
    std::vector<AxisSpec> userAxis;
    if (cfgOutputXi || cfgOutputOmega) {
      userAxis.emplace_back(axisInvMass, "m (GeV/c^2)");
    }

    same.setObject(new CorrelationContainer("sameEvent", "sameEvent", corrAxis, effAxis, userAxis));
    mixed.setObject(new CorrelationContainer("mixedEvent", "mixedEvent", corrAxis, effAxis, userAxis));

    o2::framework::AxisSpec axisMult = axisMultMix;
    o2::framework::AxisSpec axisVtx = axisVtxMix;
    int nMultBins = axisMult.binEdges.size() - 1;
    int nVtxBins = axisVtx.binEdges.size() - 1;
    validCollisions.resize(nMultBins * nVtxBins);

    LOGF(info, "End of init");
  }

  int getMagneticField(uint64_t timestamp)
  {
    // Get the magnetic field
    static o2::parameters::GRPMagField* grpo = nullptr;
    if (grpo == nullptr) {
      grpo = ccdb->getForTimeStamp<o2::parameters::GRPMagField>("/GLO/Config/GRPMagField", timestamp);
      if (grpo == nullptr) {
        LOGF(fatal, "GRP object not found for timestamp %llu", timestamp);
        return 0;
      }
      LOGF(info, "Retrieved GRP for timestamp %llu with magnetic field of %d kG", timestamp, grpo->getNominalL3Field());
    }
    return grpo->getNominalL3Field();
  }

  template <typename TCollision>
  float getCentrality(TCollision const& collision)
  {
    float cent = 0.f;
    switch (cfgCentEstimator) {
      case kCentFT0C:
        cent = collision.centFT0C();
        break;
      case kCentFT0CVariant1:
        cent = collision.centFT0CVariant1();
        break;
      case kCentFT0M:
        cent = collision.centFT0M();
        break;
      case kCentFV0A:
        cent = collision.centFV0A();
        break;
      default:
        cent = collision.centFT0C();
    }
    return cent;
  }

  template <typename TTrack>
  bool trackSelected(const TTrack& track)
  {
    if (std::abs(track.eta()) > cfgCutEta) {
      return false;
    }
    if (std::abs(track.pt()) < cfgCutPtMin || std::abs(track.pt()) > cfgCutPtMax) {
      return false;
    }
    if ((track.tpcNClsFound() < cfgCutTPCclu) || (track.tpcNClsCrossedRows() < cfgCutTPCCrossedRows) || (track.itsNCls() < cfgCutITSclu)) {
      return false;
    }
    return true;
  }

  template <typename TTrackCasc>
  bool cascSelected(const TTrackCasc& casc, float posX, float posY, float posZ)
  {
    if (std::abs(casc.eta()) > cfgCutEta) {
      return false;
    }
    if (std::abs(casc.pt()) < cfgCutPtMin || std::abs(casc.pt()) > cfgCutPtMax) {
      return false;
    }

    auto bachelor = casc.template bachelor_as<DaughterTracks>();
    auto posdau = casc.template posTrack_as<DaughterTracks>();
    auto negdau = casc.template negTrack_as<DaughterTracks>();

    if (bachelor.pt() < trkQualityOpts.cfgCutPtDauMin.value || bachelor.pt() > trkQualityOpts.cfgCutPtDauMax.value) {
      return false;
    }
    if (posdau.pt() < trkQualityOpts.cfgCutPtDauMin.value || posdau.pt() > trkQualityOpts.cfgCutPtDauMax.value) {
      return false;
    }
    if (negdau.pt() < trkQualityOpts.cfgCutPtDauMin.value || negdau.pt() > trkQualityOpts.cfgCutPtDauMax.value) {
      return false;
    }
    if (std::fabs(bachelor.eta()) > trkQualityOpts.cfgCutEta.value) {
      return false;
    }
    if (std::fabs(posdau.eta()) > trkQualityOpts.cfgCutEta.value) {
      return false;
    }
    if (std::fabs(negdau.eta()) > trkQualityOpts.cfgCutEta.value) {
      return false;
    }

    if (cfgOutputCascQA) {
      registry.fill(HIST("QAhisto/hqaTPCNClsbefore"), bachelor.tpcNClsFound());
      registry.fill(HIST("QAhisto/hqaTPCCrossedRowsbefore"), bachelor.tpcNClsCrossedRows());
      registry.fill(HIST("QAhisto/hqaChi2prTPCclsbefore"), bachelor.tpcChi2NCl());
      registry.fill(HIST("QAhisto/hqaTPCNClsbefore"), posdau.tpcNClsFound());
      registry.fill(HIST("QAhisto/hqaTPCCrossedRowsbefore"), posdau.tpcNClsCrossedRows());
      registry.fill(HIST("QAhisto/hqaChi2prTPCclsbefore"), posdau.tpcChi2NCl());
      registry.fill(HIST("QAhisto/hqaTPCNClsbefore"), negdau.tpcNClsFound());
      registry.fill(HIST("QAhisto/hqaTPCCrossedRowsbefore"), negdau.tpcNClsCrossedRows());
      registry.fill(HIST("QAhisto/hqaChi2prTPCclsbefore"), negdau.tpcChi2NCl());
    }

    // track quality check
    if (bachelor.itsNCls() <= trkQualityOpts.cfgMinITSNCls.value) {
      return false;
    }
    if (posdau.itsNCls() <= trkQualityOpts.cfgMinITSNCls.value) {
      return false;
    }
    if (negdau.itsNCls() <= trkQualityOpts.cfgMinITSNCls.value) {
      return false;
    }
    if (bachelor.itsNCls() >= trkQualityOpts.cfgMaxITSNCls.value) {
      return false;
    }
    if (posdau.itsNCls() >= trkQualityOpts.cfgMaxITSNCls.value) {
      return false;
    }
    if (negdau.itsNCls() >= trkQualityOpts.cfgMaxITSNCls.value) {
      return false;
    }

    if (bachelor.tpcNClsFound() <= trkQualityOpts.cfgTPCNCls.value) {
      return false;
    }
    if (posdau.tpcNClsFound() <= trkQualityOpts.cfgTPCNCls.value) {
      return false;
    }
    if (negdau.tpcNClsFound() <= trkQualityOpts.cfgTPCNCls.value) {
      return false;
    }
    if (bachelor.tpcNClsCrossedRows() <= trkQualityOpts.cfgTPCCrossedRows.value) {
      return false;
    }
    if (posdau.tpcNClsCrossedRows() <= trkQualityOpts.cfgTPCCrossedRows.value) {
      return false;
    }
    if (negdau.tpcNClsCrossedRows() <= trkQualityOpts.cfgTPCCrossedRows.value) {
      return false;
    }
    if (bachelor.tpcChi2NCl() >= trkQualityOpts.cfgCutChi2prTPCcls.value) {
      return false;
    }
    if (posdau.tpcChi2NCl() >= trkQualityOpts.cfgCutChi2prTPCcls.value) {
      return false;
    }
    if (negdau.tpcChi2NCl() >= trkQualityOpts.cfgCutChi2prTPCcls.value) {
      return false;
    }

    if (cfgOutputCascQA) {
      registry.fill(HIST("QAhisto/hqaTPCNClsafter"), bachelor.tpcNClsFound());
      registry.fill(HIST("QAhisto/hqaTPCCrossedRowsafter"), bachelor.tpcNClsCrossedRows());
      registry.fill(HIST("QAhisto/hqaChi2prTPCclsafter"), bachelor.tpcChi2NCl());
      registry.fill(HIST("QAhisto/hqaTPCNClsafter"), posdau.tpcNClsFound());
      registry.fill(HIST("QAhisto/hqaTPCCrossedRowsafter"), posdau.tpcNClsCrossedRows());
      registry.fill(HIST("QAhisto/hqaChi2prTPCclsafter"), posdau.tpcChi2NCl());
      registry.fill(HIST("QAhisto/hqaTPCNClsafter"), negdau.tpcNClsFound());
      registry.fill(HIST("QAhisto/hqaTPCCrossedRowsafter"), negdau.tpcNClsCrossedRows());
      registry.fill(HIST("QAhisto/hqaChi2prTPCclsafter"), negdau.tpcChi2NCl());
    }

    if (cfgOutputCascQA) {
      if (cfgOutputXi) {
        registry.fill(HIST("QAhisto/Xi/hqaCascRadiusbefore"), casc.cascradius());
        registry.fill(HIST("QAhisto/Xi/hqaCasccosPAbefore"), casc.casccosPA(posX, posY, posZ));
        registry.fill(HIST("QAhisto/Xi/hqaCascV0cosPAbefore"), casc.v0cosPA(posX, posY, posZ));
        registry.fill(HIST("QAhisto/Xi/hqadcaCascV0toPVbefore"), casc.dcav0topv(posX, posY, posZ));
        registry.fill(HIST("QAhisto/Xi/hqadcaCascBachtoPVbefore"), casc.dcabachtopv());
        registry.fill(HIST("QAhisto/Xi/hqadcaCascdaubefore"), casc.dcacascdaughters());
        registry.fill(HIST("QAhisto/Xi/hqadcaCascV0daubefore"), casc.dcaV0daughters());
        registry.fill(HIST("QAhisto/Xi/hqaLambdaMassbefore"), casc.mLambda());
        if (casc.sign() > 0) {
          registry.fill(HIST("QAhisto/Xi/hqadcaCascLaprtoPVbefore"), casc.dcapostopv());
          registry.fill(HIST("QAhisto/Xi/hqadcaCascLapitoPVbefore"), casc.dcanegtopv());
        } else {
          registry.fill(HIST("QAhisto/Xi/hqadcaCascLaprtoPVbefore"), casc.dcanegtopv());
          registry.fill(HIST("QAhisto/Xi/hqadcaCascLapitoPVbefore"), casc.dcapostopv());
        }
      }
      if (cfgOutputOmega) {
        registry.fill(HIST("QAhisto/Omega/hqaCascRadiusbefore"), casc.cascradius());
        registry.fill(HIST("QAhisto/Omega/hqaCasccosPAbefore"), casc.casccosPA(posX, posY, posZ));
        registry.fill(HIST("QAhisto/Omega/hqaCascV0cosPAbefore"), casc.v0cosPA(posX, posY, posZ));
        registry.fill(HIST("QAhisto/Omega/hqadcaCascV0toPVbefore"), casc.dcav0topv(posX, posY, posZ));
        registry.fill(HIST("QAhisto/Omega/hqadcaCascBachtoPVbefore"), casc.dcabachtopv());
        registry.fill(HIST("QAhisto/Omega/hqadcaCascdaubefore"), casc.dcacascdaughters());
        registry.fill(HIST("QAhisto/Omega/hqadcaCascV0daubefore"), casc.dcaV0daughters());
        registry.fill(HIST("QAhisto/Omega/hqaLambdaMassbefore"), casc.mLambda());
        if (casc.sign() > 0) {
          registry.fill(HIST("QAhisto/Omega/hqadcaCascLaprtoPVbefore"), casc.dcapostopv());
          registry.fill(HIST("QAhisto/Omega/hqadcaCascLapitoPVbefore"), casc.dcanegtopv());
        } else {
          registry.fill(HIST("QAhisto/Omega/hqadcaCascLaprtoPVbefore"), casc.dcanegtopv());
          registry.fill(HIST("QAhisto/Omega/hqadcaCascLapitoPVbefore"), casc.dcapostopv());
        }
      }
    }

    if (cfgOutputXi || cfgEvSel.cfgEvSelHaveXi.value) {
      if (casc.mXi() > massup || casc.mXi() < masslow) {
        return false;
      }
      if (casc.sign() < 0) {
        if (std::fabs(bachelor.tpcNSigmaPi()) > cfgNSigma[0]) {
          return false;
        }
        if (std::fabs(posdau.tpcNSigmaPr()) > cfgNSigma[1]) {
          return false;
        }
        if (std::fabs(negdau.tpcNSigmaPi()) > cfgNSigma[0]) {
          return false;
        }
        if (std::fabs(casc.dcapostopv()) < cascBuilderOpts.cfgcasc_dcaLaprtopv.value) {
          return false;
        }
        if (std::fabs(casc.dcanegtopv()) < cascBuilderOpts.cfgcasc_dcaLapitopv.value) {
          return false;
        }
      } else if (casc.sign() > 0) {
        if (std::fabs(bachelor.tpcNSigmaPi()) > cfgNSigma[0]) {
          return false;
        }
        if (std::fabs(negdau.tpcNSigmaPr()) > cfgNSigma[1]) {
          return false;
        }
        if (std::fabs(posdau.tpcNSigmaPi()) > cfgNSigma[0]) {
          return false;
        }
        if (std::fabs(casc.dcanegtopv()) < cascBuilderOpts.cfgcasc_dcaLaprtopv.value) {
          return false;
        }
        if (std::fabs(casc.dcapostopv()) < cascBuilderOpts.cfgcasc_dcaLapitopv.value) {
          return false;
        }
      }
      if (casc.cascradius() < cascBuilderOpts.cfgcasc_radius.value) {
        return false;
      }
      if (casc.casccosPA(posX, posY, posZ) < cascBuilderOpts.cfgcasc_casccospa.value) {
        return false;
      }
      if (casc.v0cosPA(posX, posY, posZ) < cascBuilderOpts.cfgcasc_v0cospa.value) {
        return false;
      }
      if (std::fabs(casc.dcav0topv(posX, posY, posZ)) < cascBuilderOpts.cfgcasc_dcav0topv.value) {
        return false;
      }
      if (std::fabs(casc.dcabachtopv()) < cascBuilderOpts.cfgcasc_dcabachtopv.value) {
        return false;
      }
      if (casc.dcacascdaughters() > cascBuilderOpts.cfgcasc_dcacascdau.value) {
        return false;
      }
      if (casc.dcaV0daughters() > cascBuilderOpts.cfgcasc_dcav0dau.value) {
        return false;
      }
      if (std::fabs(casc.mLambda() - o2::constants::physics::MassLambda0) > cascBuilderOpts.cfgcasc_mlambdawindow.value) {
        return false;
      }
    }
    if (cfgOutputOmega || cfgEvSel.cfgEvSelHaveOmega.value) {
      if (casc.mOmega() > massup || casc.mOmega() < masslow) {
        return false;
      }
      if (casc.sign() < 0) {
        if (std::fabs(bachelor.tpcNSigmaKa()) > cfgNSigma[2]) {
          return false;
        }
        if (std::fabs(posdau.tpcNSigmaPr()) > cfgNSigma[1]) {
          return false;
        }
        if (std::fabs(negdau.tpcNSigmaPi()) > cfgNSigma[0]) {
          return false;
        }
        if (std::fabs(casc.dcapostopv()) < cascBuilderOpts.cfgcasc_dcaLaprtopv.value) {
          return false;
        }
        if (std::fabs(casc.dcanegtopv()) < cascBuilderOpts.cfgcasc_dcaLapitopv.value) {
          return false;
        }
      } else if (casc.sign() > 0) {
        if (std::fabs(bachelor.tpcNSigmaKa()) > cfgNSigma[2]) {
          return false;
        }
        if (std::fabs(negdau.tpcNSigmaPr()) > cfgNSigma[1]) {
          return false;
        }
        if (std::fabs(posdau.tpcNSigmaPi()) > cfgNSigma[0]) {
          return false;
        }
        if (std::fabs(casc.dcanegtopv()) < cascBuilderOpts.cfgcasc_dcaLaprtopv.value) {
          return false;
        }
        if (std::fabs(casc.dcapostopv()) < cascBuilderOpts.cfgcasc_dcaLapitopv.value) {
          return false;
        }
      }
      if (casc.cascradius() < cascBuilderOpts.cfgcasc_radius.value) {
        return false;
      }
      if (casc.casccosPA(posX, posY, posZ) < cascBuilderOpts.cfgcasc_casccospa.value) {
        return false;
      }
      if (casc.v0cosPA(posX, posY, posZ) < cascBuilderOpts.cfgcasc_v0cospa.value) {
        return false;
      }
      if (std::fabs(casc.dcav0topv(posX, posY, posZ)) < cascBuilderOpts.cfgcasc_dcav0topv.value) {
        return false;
      }
      if (std::fabs(casc.dcabachtopv()) < cascBuilderOpts.cfgcasc_dcabachtopv.value) {
        return false;
      }
      if (casc.dcacascdaughters() > cascBuilderOpts.cfgcasc_dcacascdau.value) {
        return false;
      }
      if (casc.dcaV0daughters() > cascBuilderOpts.cfgcasc_dcav0dau.value) {
        return false;
      }
      if (std::fabs(casc.mLambda() - o2::constants::physics::MassLambda0) > cascBuilderOpts.cfgcasc_mlambdawindow.value) {
        return false;
      }
    }

    if (cfgOutputCascQA) {
      if (cfgOutputXi) {
        registry.fill(HIST("QAhisto/Xi/hqaCascRadiusafter"), casc.cascradius());
        registry.fill(HIST("QAhisto/Xi/hqaCasccosPAafter"), casc.casccosPA(posX, posY, posZ));
        registry.fill(HIST("QAhisto/Xi/hqaCascV0cosPAafter"), casc.v0cosPA(posX, posY, posZ));
        registry.fill(HIST("QAhisto/Xi/hqadcaCascV0toPVafter"), casc.dcav0topv(posX, posY, posZ));
        registry.fill(HIST("QAhisto/Xi/hqadcaCascBachtoPVafter"), casc.dcabachtopv());
        registry.fill(HIST("QAhisto/Xi/hqadcaCascdauafter"), casc.dcacascdaughters());
        registry.fill(HIST("QAhisto/Xi/hqadcaCascV0dauafter"), casc.dcaV0daughters());
        registry.fill(HIST("QAhisto/Xi/hqaLambdaMassafter"), casc.mLambda());
        if (casc.sign() > 0) {
          registry.fill(HIST("QAhisto/Xi/hqadcaCascLaprtoPVafter"), casc.dcapostopv());
          registry.fill(HIST("QAhisto/Xi/hqadcaCascLapitoPVafter"), casc.dcanegtopv());
        } else {
          registry.fill(HIST("QAhisto/Xi/hqadcaCascLaprtoPVafter"), casc.dcanegtopv());
          registry.fill(HIST("QAhisto/Xi/hqadcaCascLapitoPVafter"), casc.dcapostopv());
        }
      }
      if (cfgOutputOmega) {
        registry.fill(HIST("QAhisto/Omega/hqaCascRadiusafter"), casc.cascradius());
        registry.fill(HIST("QAhisto/Omega/hqaCasccosPAafter"), casc.casccosPA(posX, posY, posZ));
        registry.fill(HIST("QAhisto/Omega/hqaCascV0cosPAafter"), casc.v0cosPA(posX, posY, posZ));
        registry.fill(HIST("QAhisto/Omega/hqadcaCascV0toPVafter"), casc.dcav0topv(posX, posY, posZ));
        registry.fill(HIST("QAhisto/Omega/hqadcaCascBachtoPVafter"), casc.dcabachtopv());
        registry.fill(HIST("QAhisto/Omega/hqadcaCascdauafter"), casc.dcacascdaughters());
        registry.fill(HIST("QAhisto/Omega/hqadcaCascV0dauafter"), casc.dcaV0daughters());
        registry.fill(HIST("QAhisto/Omega/hqaLambdaMassafter"), casc.mLambda());
        if (casc.sign() > 0) {
          registry.fill(HIST("QAhisto/Omega/hqadcaCascLaprtoPVafter"), casc.dcapostopv());
          registry.fill(HIST("QAhisto/Omega/hqadcaCascLapitoPVafter"), casc.dcanegtopv());
        } else {
          registry.fill(HIST("QAhisto/Omega/hqadcaCascLaprtoPVafter"), casc.dcanegtopv());
          registry.fill(HIST("QAhisto/Omega/hqadcaCascLapitoPVafter"), casc.dcapostopv());
        }
      }
    }
    return true;
  }

  template <typename TTrack>
  bool genTrackSelected(const TTrack& track)
  {
    if (!track.isPhysicalPrimary()) {
      return false;
    }
    if (!track.producedByGenerator()) {
      return false;
    }
    if (std::abs(track.eta()) > cfgCutEta) {
      return false;
    }
    if (std::abs(track.pt()) < cfgCutPtMin || std::abs(track.pt()) > cfgCutPtMax) {
      return false;
    }
    return true;
  }

  void loadCorrection(uint64_t timestamp)
  {
    if (correctionsLoaded) {
      return;
    }
    if (!cfgEfficiency.value.empty()) {
      if (cfgLocalEfficiency) {
        TFile* fEfficiencyTrigger = TFile::Open(cfgEfficiency.value.c_str(), "READ");
        mEfficiency = dynamic_cast<TH3D*>(fEfficiencyTrigger->Get("ccdb_object"));
      } else {
        mEfficiency = ccdb->getForTimeStamp<TH3D>(cfgEfficiency, timestamp);
      }
      if (mEfficiency == nullptr) {
        LOGF(fatal, "Could not load efficiency histogram for trigger particles from %s", cfgEfficiency.value.c_str());
      }
      LOGF(info, "Loaded efficiency histogram from %s", cfgEfficiency.value.c_str());
    }
    if (!cfgEfficiencyCasc.value.empty()) {
      if (cfgLocalEfficiency) {
        TFile* fEfficiencyTrigger = TFile::Open(cfgEfficiencyCasc.value.c_str(), "READ");
        mEfficiencyCasc = dynamic_cast<TH3D*>(fEfficiencyTrigger->Get("ccdb_object"));
      } else {
        mEfficiencyCasc = ccdb->getForTimeStamp<TH3D>(cfgEfficiencyCasc, timestamp);
      }
      if (mEfficiencyCasc == nullptr) {
        LOGF(fatal, "Could not load efficiency histogram for trigger particles from %s", cfgEfficiencyCasc.value.c_str());
      }
      LOGF(info, "Loaded efficiency histogram from %s", cfgEfficiencyCasc.value.c_str());
    }
    if (!cfgCentralityWeight.value.empty()) {
      mCentralityWeight = ccdb->getForTimeStamp<TH1D>(cfgCentralityWeight, timestamp);
      if (mCentralityWeight == nullptr) {
        LOGF(fatal, "Could not load efficiency histogram for trigger particles from %s", cfgCentralityWeight.value.c_str());
      }
      LOGF(info, "Loaded efficiency histogram from %s", cfgCentralityWeight.value.c_str());
    }
    if (!cfgEvSel.cfgEvSelBkgRatio.value.empty()) {
      mBkgRatio = ccdb->getForTimeStamp<TH3D>(cfgEvSel.cfgEvSelBkgRatio.value, timestamp);
      if (mBkgRatio == nullptr) {
        LOGF(fatal, "Could not load efficiency histogram for trigger particles from %s", cfgEvSel.cfgEvSelBkgRatio.value.c_str());
      }
      LOGF(info, "Loaded efficiency histogram from %s", cfgEvSel.cfgEvSelBkgRatio.value.c_str());
    }
    correctionsLoaded = true;
  }

  bool getEfficiencyCorrection(float& weight_nue, float eta, float pt, float posZ, bool isCh = true)
  {
    if (isCh) {
      float eff = 1.;
      if (mEfficiency != nullptr) {
        int etaBin = mEfficiency->GetXaxis()->FindBin(eta);
        int ptBin = mEfficiency->GetYaxis()->FindBin(pt);
        int zBin = mEfficiency->GetZaxis()->FindBin(posZ);
        eff = mEfficiency->GetBinContent(etaBin, ptBin, zBin);
      } else {
        eff = 1.0;
      }
      if (eff == 0) {
        return false;
      }
      weight_nue = 1. / eff;
      return true;
    }
    float eff = 1.;
    if (mEfficiencyCasc != nullptr) {
      int etaBin = mEfficiencyCasc->GetXaxis()->FindBin(eta);
      int ptBin = mEfficiencyCasc->GetYaxis()->FindBin(pt);
      int zBin = mEfficiencyCasc->GetZaxis()->FindBin(posZ);
      eff = mEfficiencyCasc->GetBinContent(etaBin, ptBin, zBin);
    } else {
      eff = 1.0;
    }
    if (eff == 0) {
      return false;
    }
    weight_nue = 1. / eff;
    return true;
  }

  bool getCentralityWeight(float& weightCent, const float centrality)
  {
    float weight = 1.;
    if (mCentralityWeight != nullptr) {
      weight = mCentralityWeight->GetBinContent(mCentralityWeight->FindBin(centrality));
    } else {
      weight = 1.0;
    }
    if (weight == 0) {
      return false;
    }
    weightCent = weight;
    return true;
  }

  bool getBkgRatio(float& bkgRatio, float invmass, float pt, const float centrality)
  {
    double weight = 0.;
    if (mBkgRatio != nullptr) {
      int massBin = mBkgRatio->GetXaxis()->FindBin(invmass);
      int ptBin = mBkgRatio->GetYaxis()->FindBin(pt);
      int centBin = mBkgRatio->GetZaxis()->FindBin(centrality);
      weight = mBkgRatio->GetBinContent(massBin, ptBin, centBin);
    } else {
      weight = 0.;
    }
    bkgRatio = weight;
    return true;
  }

  // fill multiple histograms
  template <typename TCollision, typename TTracks>
  void fillYield(const TCollision& collision, const TTracks& tracks) // function to fill the yield and etaphi histograms.
  {
    float weff1 = 1;
    float vtxz = collision.posZ();
    for (auto const& track1 : tracks) {
      if (!trackSelected(track1)) {
        continue;
      }
      if (!getEfficiencyCorrection(weff1, track1.eta(), track1.pt(), vtxz)) {
        continue;
      }
      registry.fill(HIST("Phi"), RecoDecay::constrainAngle(track1.phi(), 0.0));
      registry.fill(HIST("Eta"), track1.eta());
      registry.fill(HIST("EtaCorrected"), track1.eta(), weff1);
      registry.fill(HIST("pT"), track1.pt());
      registry.fill(HIST("pTCorrected"), track1.pt(), weff1);
    }
  }

  template <typename TTrack, typename TTrackAssoc>
  float getDPhiStar(TTrack const& track1, TTrackAssoc const& track2, float radius, int magField)
  {
    float charge1 = track1.sign();
    float charge2 = track2.sign();

    float phi1 = track1.phi();
    float phi2 = track2.phi();

    float pt1 = track1.pt();
    float pt2 = track2.pt();

    int fbSign = (magField > 0) ? 1 : -1;

    float dPhiStar = phi1 - phi2 - charge1 * fbSign * std::asin(0.075 * radius / pt1) + charge2 * fbSign * std::asin(0.075 * radius / pt2);

    if (dPhiStar > constants::math::PI) {
      dPhiStar = constants::math::TwoPI - dPhiStar;
    }
    if (dPhiStar < -constants::math::PI) {
      dPhiStar = -constants::math::TwoPI - dPhiStar;
    }

    return dPhiStar;
  }

  template <CorrelationContainer::CFStep step, typename TTracks, typename TCollision>
  void fillCorrelations(const TTracks& tracks1, const TCollision& currentCollision, float posZ, int bin, float eventWeight) // function to fill the Output functions (sparse) and the delta eta and delta phi histograms (use buffer, only for mixevent)
  {
    float triggerWeight = 1.0f;
    float associatedWeight = 1.0f;
    if (currentCollision.assocParticles.size() == 0) {
      return;
    }
    // loop over all  validCollisions in buffer
    for (const auto& collision : validCollisions[bin]) {
      double fSampleIndex = gRandom->Uniform(0, cfgSampleSize);

      // Cache efficiency for particles (too many FindBin lookups)
      if (mEfficiency) {
        efficiencyAssociatedCache.clear();
        efficiencyAssociatedCache.reserve(collision.assocParticles.size());
        for (const auto& track2 : collision.assocParticles) {
          float weff = 1.;
          getEfficiencyCorrection(weff, track2.eta, track2.pt, posZ);
          efficiencyAssociatedCache.push_back(weff);
        }
      }

      // loop over all tracks
      for (const auto& track1 : tracks1) {
        if (!trackSelected(track1)) {
          continue;
        }
        if (!getEfficiencyCorrection(triggerWeight, track1.eta(), track1.pt(), posZ)) {
          continue;
        }

        int index = 0;
        for (const auto& track2 : collision.assocParticles) {
          if (mEfficiency) {
            associatedWeight = efficiencyAssociatedCache[index];
            index++;
          }
          if (cfgUsePtOrder && cfgUsePtOrderInMixEvent && track1.pt() <= track2.pt) {
            continue; // For pt-differential correlations in mixed events, skip if the trigger pt is less than the associate pt
          }

          float deltaPhi = RecoDecay::constrainAngle(track1.phi() - track2.phi, -PIHalf);
          float deltaEta = track1.eta() - track2.eta;

          mixed->getPairHist()->Fill(step, fSampleIndex, posZ, track1.pt(), track2.pt, deltaPhi, deltaEta, eventWeight * triggerWeight * associatedWeight);
          registry.fill(HIST("deltaEta_deltaPhi_mixed"), deltaPhi, deltaEta, eventWeight * triggerWeight * associatedWeight);
        }
      }
    }
  }

  template <CorrelationContainer::CFStep step, typename TTracks, typename TCollision>
  void fillCorrelationsCasc(const TTracks& tracks1, const TCollision& currentCollision, float posX, float posY, float posZ, int bin, float eventWeight) // function to fill the Output functions (sparse) and the delta eta and delta phi histograms (use buffer, only for mixevent)
  {
    float triggerWeight = 1.0f;
    float associatedWeight = 1.0f;
    if (currentCollision.assocParticles.size() == 0) {
      return;
    }
    // loop over all  validCollisions in buffer
    for (const auto& collision : validCollisions[bin]) {
      double fSampleIndex = gRandom->Uniform(0, cfgSampleSize);

      // Cache efficiency for particles (too many FindBin lookups)
      if (mEfficiency) {
        efficiencyAssociatedCache.clear();
        efficiencyAssociatedCache.reserve(collision.assocParticles.size());
        for (const auto& track2 : collision.assocParticles) {
          float weff = 1.;
          getEfficiencyCorrection(weff, track2.eta, track2.pt, posZ);
          efficiencyAssociatedCache.push_back(weff);
        }
      }

      // loop over all tracks
      for (const auto& track1 : tracks1) {
        if (!cascSelected(track1, posX, posY, posZ)) {
          continue;
        }
        if (!getEfficiencyCorrection(triggerWeight, track1.eta(), track1.pt(), posZ, false)) {
          continue;
        }
        if (cfgEvSel.cfgUesCascWeight.value) {
          triggerWeight = triggerWeight * efficiencyAssociatedCache.size();
        }

        int index = 0;
        for (const auto& track2 : collision.assocParticles) {
          if (mEfficiency) {
            associatedWeight = efficiencyAssociatedCache[index];
            index++;
          }
          if (cfgUsePtOrder && cfgUsePtOrderInMixEvent && track1.pt() <= track2.pt) {
            continue; // For pt-differential correlations in mixed events, skip if the trigger pt is less than the associate pt
          }

          float deltaPhi = RecoDecay::constrainAngle(track1.phi() - track2.phi, -PIHalf);
          float deltaEta = track1.eta() - track2.eta;

          if (cfgOutputXi) {
            mixed->getPairHist()->Fill(step, fSampleIndex, posZ, track1.pt(), track2.pt, deltaPhi, deltaEta, track1.mXi(), eventWeight * triggerWeight * associatedWeight);
          }
          if (cfgOutputOmega) {
            mixed->getPairHist()->Fill(step, fSampleIndex, posZ, track1.pt(), track2.pt, deltaPhi, deltaEta, track1.mOmega(), eventWeight * triggerWeight * associatedWeight);
          }
          registry.fill(HIST("deltaEta_deltaPhi_mixed"), deltaPhi, deltaEta, eventWeight * triggerWeight * associatedWeight);
        }
      }
    }
  }

  template <CorrelationContainer::CFStep step, typename TTracks, typename TTracksAssoc>
  void fillCorrelations(const TTracks& tracks1, const TTracksAssoc& tracks2, float posZ, int system, int magneticField, float cent, float eventWeight) // function to fill the Output functions (sparse) and the delta eta and delta phi histograms
  {
    // Cache efficiency for particles (too many FindBin lookups)
    if (mEfficiency) {
      efficiencyAssociatedCache.clear();
      efficiencyAssociatedCache.reserve(tracks2.size());
      for (const auto& track2 : tracks2) {
        if (!trackSelected(track2)) {
          continue;
        }
        float weff = 1.;
        getEfficiencyCorrection(weff, track2.eta(), track2.pt(), posZ);
        efficiencyAssociatedCache.push_back(weff);
      }
    }

    if (!cfgCentTableUnavailable) {
      registry.fill(HIST("Centrality_used"), cent);
    }
    registry.fill(HIST("Nch_used"), tracks1.size());

    double fSampleIndex = gRandom->Uniform(0, cfgSampleSize);

    float triggerWeight = 1.0f;
    float associatedWeight = 1.0f;
    // loop over all tracks
    for (auto const& track1 : tracks1) {

      if (!trackSelected(track1)) {
        continue;
      }
      if (!getEfficiencyCorrection(triggerWeight, track1.eta(), track1.pt(), posZ)) {
        continue;
      }
      if (system == SameEvent) {
        registry.fill(HIST("Trig_hist"), fSampleIndex, posZ, track1.pt(), eventWeight * triggerWeight);
      }

      for (auto const& track2 : tracks2) {

        if (!trackSelected(track2)) {
          continue;
        }
        if (mEfficiency) {
          associatedWeight = efficiencyAssociatedCache[track2.filteredIndex()];
        }

        if (!cfgUsePtOrder && track1.globalIndex() == track2.globalIndex()) {
          continue; // For pt-differential correlations, skip if the trigger and associate are the same track
        }
        if (cfgUsePtOrder && system == SameEvent && track1.pt() <= track2.pt()) {
          continue; // Without pt-differential correlations, skip if the trigger pt is less than the associate pt
        }
        if (cfgUsePtOrder && system == MixedEvent && cfgUsePtOrderInMixEvent && track1.pt() <= track2.pt()) {
          continue; // For pt-differential correlations in mixed events, skip if the trigger pt is less than the associate pt
        }

        float deltaPhi = RecoDecay::constrainAngle(track1.phi() - track2.phi(), -PIHalf);
        float deltaEta = track1.eta() - track2.eta();

        if (std::abs(deltaEta) < cfgCutMerging) {

          double dPhiStarHigh = getDPhiStar(track1, track2, cfgRadiusHigh, magneticField);
          double dPhiStarLow = getDPhiStar(track1, track2, cfgRadiusLow, magneticField);

          const double kLimit = 3.0 * cfgCutMerging;

          bool bIsBelow = false;

          if (std::abs(dPhiStarLow) < kLimit || std::abs(dPhiStarHigh) < kLimit || dPhiStarLow * dPhiStarHigh < 0) {
            const double stepDPhi = 0.01;
            const double low = cfgRadiusLow;
            const double high = cfgRadiusHigh;
            const auto nSteps = static_cast<int>(std::ceil((high - low) / stepDPhi));

            for (int i = 0; i < nSteps; ++i) {
              const double rad = low + i * stepDPhi;
              double dPhiStar = getDPhiStar(track1, track2, rad, magneticField);
              if (std::abs(dPhiStar) < kLimit) {
                bIsBelow = true;
                break;
              }
            }
            if (bIsBelow) {
              continue;
            }
          }
        }

        // fill the right sparse and histograms
        if (system == SameEvent) {
          same->getPairHist()->Fill(step, fSampleIndex, posZ, track1.pt(), track2.pt(), deltaPhi, deltaEta, eventWeight * triggerWeight * associatedWeight);
          registry.fill(HIST("deltaEta_deltaPhi_same"), deltaPhi, deltaEta, eventWeight * triggerWeight * associatedWeight);
        } else if (system == MixedEvent) {
          mixed->getPairHist()->Fill(step, fSampleIndex, posZ, track1.pt(), track2.pt(), deltaPhi, deltaEta, eventWeight * triggerWeight * associatedWeight);
          registry.fill(HIST("deltaEta_deltaPhi_mixed"), deltaPhi, deltaEta, eventWeight * triggerWeight * associatedWeight);
        }
      }
    }
  }

  template <CorrelationContainer::CFStep step, typename TTracks, typename TTracksAssoc>
  void fillCorrelationsCasc(const TTracks& tracks1, const TTracksAssoc& tracks2, float posX, float posY, float posZ, int system, int magneticField, float cent, float eventWeight) // function to fill the Output functions (sparse) and the delta eta and delta phi histograms
  {
    // Cache efficiency for particles (too many FindBin lookups)
    if (mEfficiency) {
      efficiencyAssociatedCache.clear();
      efficiencyAssociatedCache.reserve(tracks2.size());
      for (const auto& track2 : tracks2) {
        if (!trackSelected(track2)) {
          continue;
        }
        float weff = 1.;
        getEfficiencyCorrection(weff, track2.eta(), track2.pt(), posZ);
        efficiencyAssociatedCache.push_back(weff);
      }
    }

    if (system == SameEvent) {
      if (!cfgCentTableUnavailable) {
        registry.fill(HIST("Centrality_used"), cent);
      }
      registry.fill(HIST("Nch_used"), tracks1.size());
    }

    double fSampleIndex = gRandom->Uniform(0, cfgSampleSize);

    float triggerWeight = 1.0f;
    float associatedWeight = 1.0f;
    // loop over all tracks
    for (auto const& track1 : tracks1) {

      if (!cascSelected(track1, posX, posY, posZ)) {
        continue;
      }
      if (!getEfficiencyCorrection(triggerWeight, track1.eta(), track1.pt(), posZ, false)) {
        continue;
      }
      if (cfgEvSel.cfgUesCascWeight.value) {
        triggerWeight = triggerWeight * efficiencyAssociatedCache.size();
      }
      if (system == SameEvent) {
        registry.fill(HIST("Trig_hist"), fSampleIndex, posZ, track1.pt(), eventWeight * triggerWeight);
        if (!cfgCentTableUnavailable && cfgOutputXi) {
          registry.fill(HIST("Invmass"), track1.pt(), track1.mXi(), track1.eta(), cent, eventWeight * triggerWeight);
        }
        if (!cfgCentTableUnavailable && cfgOutputOmega) {
          registry.fill(HIST("Invmass"), track1.pt(), track1.mOmega(), track1.eta(), cent, eventWeight * triggerWeight);
        }
      }

      auto bachelor = track1.template bachelor_as<DaughterTracks>();
      auto posdau = track1.template posTrack_as<DaughterTracks>();
      auto negdau = track1.template negTrack_as<DaughterTracks>();

      for (auto const& track2 : tracks2) {
        if (!trackSelected(track2)) {
          continue;
        }
        if (mEfficiency) {
          associatedWeight = efficiencyAssociatedCache[track2.filteredIndex()];
        }

        if (!cfgUsePtOrder && bachelor.globalIndex() == track2.globalIndex()) {
          continue; // For pt-differential correlations, skip if the trigger bachelor and associate are the same track
        }
        if (!cfgUsePtOrder && posdau.globalIndex() == track2.globalIndex()) {
          continue; // For pt-differential correlations, skip if the trigger posdau and associate are the same track
        }
        if (!cfgUsePtOrder && negdau.globalIndex() == track2.globalIndex()) {
          continue; // For pt-differential correlations, skip if the trigger negdau and associate are the same track
        }
        if (cfgUsePtOrder && system == SameEvent && track1.pt() <= track2.pt()) {
          continue; // Without pt-differential correlations, skip if the trigger pt is less than the associate pt
        }
        if (cfgUsePtOrder && system == MixedEvent && cfgUsePtOrderInMixEvent && track1.pt() <= track2.pt()) {
          continue; // For pt-differential correlations in mixed events, skip if the trigger pt is less than the associate pt
        }

        float deltaPhi = RecoDecay::constrainAngle(track1.phi() - track2.phi(), -PIHalf);
        float deltaEta = track1.eta() - track2.eta();

        if (std::abs(deltaEta) < cfgCutMerging) {

          double dPhiStarHigh = getDPhiStar(track1, track2, cfgRadiusHigh, magneticField);
          double dPhiStarLow = getDPhiStar(track1, track2, cfgRadiusLow, magneticField);

          const double kLimit = 3.0 * cfgCutMerging;

          bool bIsBelow = false;

          if (std::abs(dPhiStarLow) < kLimit || std::abs(dPhiStarHigh) < kLimit || dPhiStarLow * dPhiStarHigh < 0) {
            const double stepDPhi = 0.01;
            const double low = cfgRadiusLow;
            const double high = cfgRadiusHigh;
            const auto nSteps = static_cast<int>(std::ceil((high - low) / stepDPhi));

            for (int i = 0; i < nSteps; ++i) {
              const double rad = low + i * stepDPhi;
              double dPhiStar = getDPhiStar(track1, track2, rad, magneticField);
              if (std::abs(dPhiStar) < kLimit) {
                bIsBelow = true;
                break;
              }
            }
            if (bIsBelow) {
              continue;
            }
          }
        }

        // fill the right sparse and histograms
        if (system == SameEvent) {
          registry.fill(HIST("deltaEta_deltaPhi_same"), deltaPhi, deltaEta, eventWeight * triggerWeight * associatedWeight);
          if (cfgOutputXi) {
            same->getPairHist()->Fill(step, fSampleIndex, posZ, track1.pt(), track2.pt(), deltaPhi, deltaEta, track1.mXi(), eventWeight * triggerWeight * associatedWeight);
          }
          if (cfgOutputOmega) {
            same->getPairHist()->Fill(step, fSampleIndex, posZ, track1.pt(), track2.pt(), deltaPhi, deltaEta, track1.mOmega(), eventWeight * triggerWeight * associatedWeight);
          }
        } else if (system == MixedEvent) {
          registry.fill(HIST("deltaEta_deltaPhi_mixed"), deltaPhi, deltaEta, eventWeight * triggerWeight * associatedWeight);
          if (cfgOutputXi) {
            mixed->getPairHist()->Fill(step, fSampleIndex, posZ, track1.pt(), track2.pt(), deltaPhi, deltaEta, track1.mXi(), eventWeight * triggerWeight * associatedWeight);
          }
          if (cfgOutputOmega) {
            mixed->getPairHist()->Fill(step, fSampleIndex, posZ, track1.pt(), track2.pt(), deltaPhi, deltaEta, track1.mOmega(), eventWeight * triggerWeight * associatedWeight);
          }
        }
      }
    }
  }

  template <CorrelationContainer::CFStep step, typename TTracks, typename TTracksAssoc>
  void fillCorrelationsExcludeSoloTracks(const TTracks& tracks1, const TTracksAssoc& tracks2, float posZ, int magneticField, float cent, float eventWeight) // function to fill the Output functions (sparse) and the delta eta and delta phi histograms
  {
    std::vector<int64_t> tracksSkipIndices;
    std::vector<int64_t> tracks2SkipIndices;

    findBiasedTracks(tracks1, tracksSkipIndices, posZ);
    if (!cfgSingleSoloPtTrack) { // only look for the solo pt tracks if we want to skip both
      findBiasedTracks(tracks2, tracks2SkipIndices, posZ);
    }

    // Cache efficiency for particles (too many FindBin lookups)
    if (mEfficiency) {
      efficiencyAssociatedCache.clear();
      efficiencyAssociatedCache.reserve(tracks2.size());
      for (const auto& track2 : tracks2) {
        float weff = 1.;
        getEfficiencyCorrection(weff, track2.eta(), track2.pt(), posZ);
        efficiencyAssociatedCache.push_back(weff);
      }
    }

    if (!cfgCentTableUnavailable) {
      registry.fill(HIST("Centrality_used"), cent);
    }
    registry.fill(HIST("Nch_used"), tracks1.size());

    double fSampleIndex = gRandom->Uniform(0, cfgSampleSize);

    float triggerWeight = 1.0f;
    float associatedWeight = 1.0f;
    // loop over all tracks
    for (auto const& track1 : tracks1) {

      if (!trackSelected(track1)) {
        continue;
      }
      if (!getEfficiencyCorrection(triggerWeight, track1.eta(), track1.pt(), posZ)) {
        continue;
      }

      registry.fill(HIST("Nch_final_pt"), track1.pt());

      if (std::find(tracksSkipIndices.begin(), tracksSkipIndices.end(), track1.globalIndex()) != tracksSkipIndices.end()) {
        registry.fill(HIST("Solo_tracks_trigger"), track1.pt());
        continue; // Skip the track1 if it is alone in pt bin
      }
      registry.fill(HIST("Trig_hist"), fSampleIndex, posZ, track1.pt(), eventWeight * triggerWeight);

      for (auto const& track2 : tracks2) {

        if (!trackSelected(track2)) {
          continue;
        }
        if (mEfficiency) {
          associatedWeight = efficiencyAssociatedCache[track2.filteredIndex()];
        }
        if (!cfgUsePtOrder && track1.globalIndex() == track2.globalIndex()) {
          continue; // For pt-differential correlations, skip if the trigger and associate are the same track
        }
        if (cfgUsePtOrder && track1.pt() <= track2.pt()) {
          continue; // Without pt-differential correlations, skip if the trigger pt is less than the associate pt
        }
        if (!cfgSingleSoloPtTrack) { // avoid skipping the second track if we only want one
          if (std::find(tracks2SkipIndices.begin(), tracks2SkipIndices.end(), track2.globalIndex()) != tracks2SkipIndices.end()) {
            registry.fill(HIST("Solo_tracks_assoc"), track2.pt());
            continue; // Skip the track2 if it is alone in pt bin
          }
        }

        float deltaPhi = RecoDecay::constrainAngle(track1.phi() - track2.phi(), -PIHalf);
        float deltaEta = track1.eta() - track2.eta();

        if (std::abs(deltaEta) < cfgCutMerging) {

          double dPhiStarHigh = getDPhiStar(track1, track2, cfgRadiusHigh, magneticField);
          double dPhiStarLow = getDPhiStar(track1, track2, cfgRadiusLow, magneticField);

          const double kLimit = 3.0 * cfgCutMerging;

          bool bIsBelow = false;

          if (std::abs(dPhiStarLow) < kLimit || std::abs(dPhiStarHigh) < kLimit || dPhiStarLow * dPhiStarHigh < 0) {
            const double stepDPhi = 0.01;
            const double low = cfgRadiusLow;
            const double high = cfgRadiusHigh;
            const auto nSteps = static_cast<int>(std::ceil((high - low) / stepDPhi));

            for (int i = 0; i < nSteps; ++i) {
              const double rad = low + i * stepDPhi;
              double dPhiStar = getDPhiStar(track1, track2, rad, magneticField);
              if (std::abs(dPhiStar) < kLimit) {
                bIsBelow = true;
                break;
              }
            }
            if (bIsBelow) {
              continue;
            }
          }
        }

        // fill the right sparse and histograms
        same->getPairHist()->Fill(step, fSampleIndex, posZ, track1.pt(), track2.pt(), deltaPhi, deltaEta, eventWeight * triggerWeight * associatedWeight);
        registry.fill(HIST("deltaEta_deltaPhi_same"), deltaPhi, deltaEta, eventWeight * triggerWeight * associatedWeight);
      }
    }
  }

  template <CorrelationContainer::CFStep step, typename TTracks, typename TTracksAssoc>
  void fillMCCorrelations(const TTracks& tracks1, const TTracksAssoc& tracks2, float posZ, int system, float eventWeight) // function to fill the Output functions (sparse) and the delta eta and delta phi histograms
  {
    double fSampleIndex = gRandom->Uniform(0, cfgSampleSize);

    float triggerWeight = 1.0f;
    float associatedWeight = 1.0f;
    // loop over all tracks
    for (auto const& track1 : tracks1) {
      if (step >= CorrelationContainer::kCFStepTrackedOnlyPrim && !track1.isPhysicalPrimary()) {
        continue;
      }
      if (doprocessOntheflySame && !genTrackSelected(track1)) {
        continue;
      }

      if (system == SameEvent && (doprocessMCSame || doprocessOntheflySame)) {
        registry.fill(HIST("MCTrue/MCTrig_hist"), fSampleIndex, posZ, track1.pt(), eventWeight * triggerWeight);
      }

      for (auto const& track2 : tracks2) {

        if (step >= CorrelationContainer::kCFStepTrackedOnlyPrim && !track2.isPhysicalPrimary()) {
          continue;
        }
        if (doprocessOntheflyMixed && !genTrackSelected(track2)) {
          continue;
        }

        if (!cfgUsePtOrder && track1.globalIndex() == track2.globalIndex()) {
          continue; // For pt-differential correlations, skip if the trigger and associate are the same track
        }
        if (cfgUsePtOrder && system == SameEvent && track1.pt() <= track2.pt()) {
          continue; // Without pt-differential correlations, skip if the trigger pt is less than the associate pt
        }
        if (cfgUsePtOrder && system == MixedEvent && cfgUsePtOrderInMixEvent && track1.pt() <= track2.pt()) {
          continue; // For pt-differential correlations in mixed events, skip if the trigger pt is less than the associate pt
        }

        float deltaPhi = RecoDecay::constrainAngle(track1.phi() - track2.phi(), -PIHalf);
        float deltaEta = track1.eta() - track2.eta();

        // fill the right sparse and histograms
        if (system == SameEvent) {
          same->getPairHist()->Fill(step, fSampleIndex, posZ, track1.pt(), track2.pt(), deltaPhi, deltaEta, eventWeight * triggerWeight * associatedWeight);
          if (doprocessMCSame || doprocessOntheflySame) {
            registry.fill(HIST("MCTrue/MCdeltaEta_deltaPhi_same"), deltaPhi, deltaEta, eventWeight * triggerWeight * associatedWeight);
          }
        } else if (system == MixedEvent) {
          mixed->getPairHist()->Fill(step, fSampleIndex, posZ, track1.pt(), track2.pt(), deltaPhi, deltaEta, eventWeight * triggerWeight * associatedWeight);
          if (doprocessMCMixed || doprocessOntheflyMixed) {
            registry.fill(HIST("MCTrue/MCdeltaEta_deltaPhi_mixed"), deltaPhi, deltaEta, eventWeight * triggerWeight * associatedWeight);
          }
        }
      }
    }
  }

  template <CorrelationContainer::CFStep step, typename TTracks, typename TTracksAssoc>
  void fillMCCorrelationsCasc(const TTracks& tracks1, const TTracksAssoc& tracks2, float posZ, int system, float eventWeight) // function to fill the Output functions (sparse) and the delta eta and delta phi histograms
  {
    double fSampleIndex = gRandom->Uniform(0, cfgSampleSize);

    float triggerWeight = 1.0f;
    float associatedWeight = 1.0f;
    // loop over all tracks
    for (auto const& track1 : tracks1) {
      if (step >= CorrelationContainer::kCFStepTrackedOnlyPrim && !track1.isPhysicalPrimary()) {
        continue;
      }

      if (!((cfgOutputXi && getSpecies(track1.pdgCode()) == getSpecies(PDG_t::kXiMinus)) || (cfgOutputOmega && getSpecies(track1.pdgCode()) == getSpecies(PDG_t::kOmegaMinus)))) {
        continue;
      }

      if (system == SameEvent && (doprocessMCSameCasc)) {
        registry.fill(HIST("MCTrue/MCTrig_hist"), fSampleIndex, posZ, track1.pt(), eventWeight * triggerWeight);
      }

      for (auto const& track2 : tracks2) {

        if (step >= CorrelationContainer::kCFStepTrackedOnlyPrim && !track2.isPhysicalPrimary()) {
          continue;
        }

        if (!cfgUsePtOrder && track1.globalIndex() == track2.globalIndex()) {
          continue; // For pt-differential correlations, skip if the trigger and associate are the same track
        }
        if (cfgUsePtOrder && system == SameEvent && track1.pt() <= track2.pt()) {
          continue; // Without pt-differential correlations, skip if the trigger pt is less than the associate pt
        }
        if (cfgUsePtOrder && system == MixedEvent && cfgUsePtOrderInMixEvent && track1.pt() <= track2.pt()) {
          continue; // For pt-differential correlations in mixed events, skip if the trigger pt is less than the associate pt
        }

        float deltaPhi = RecoDecay::constrainAngle(track1.phi() - track2.phi(), -PIHalf);
        float deltaEta = track1.eta() - track2.eta();

        // fill the right sparse and histograms
        if (system == SameEvent) {
          if (doprocessMCSameCasc || doprocessOntheflySame) {
            registry.fill(HIST("MCTrue/MCdeltaEta_deltaPhi_same"), deltaPhi, deltaEta, eventWeight * triggerWeight * associatedWeight);
          }
          if (cfgOutputXi) {
            same->getPairHist()->Fill(step, fSampleIndex, posZ, track1.pt(), track2.pt(), deltaPhi, deltaEta, o2::constants::physics::MassXiMinus, eventWeight * triggerWeight * associatedWeight);
          }
          if (cfgOutputOmega) {
            same->getPairHist()->Fill(step, fSampleIndex, posZ, track1.pt(), track2.pt(), deltaPhi, deltaEta, o2::constants::physics::MassOmegaMinus, eventWeight * triggerWeight * associatedWeight);
          }
        } else if (system == MixedEvent) {
          if (doprocessMCMixedCasc || doprocessOntheflyMixed) {
            registry.fill(HIST("MCTrue/MCdeltaEta_deltaPhi_mixed"), deltaPhi, deltaEta, eventWeight * triggerWeight * associatedWeight);
          }
          if (cfgOutputXi) {
            mixed->getPairHist()->Fill(step, fSampleIndex, posZ, track1.pt(), track2.pt(), deltaPhi, deltaEta, o2::constants::physics::MassXiMinus, eventWeight * triggerWeight * associatedWeight);
          }
          if (cfgOutputOmega) {
            mixed->getPairHist()->Fill(step, fSampleIndex, posZ, track1.pt(), track2.pt(), deltaPhi, deltaEta, o2::constants::physics::MassOmegaMinus, eventWeight * triggerWeight * associatedWeight);
          }
        }
      }
    }
  }

  template <typename TCollision>
  bool eventSelected(const TCollision& collision, const int multTrk, const float centrality, const bool fillCounter)
  {
    registry.fill(HIST("hEventCountSpecific"), 0.5);
    if (cfgEvSel.cfgEvSelkNoSameBunchPileup.value && !collision.selection_bit(o2::aod::evsel::kNoSameBunchPileup)) {
      // rejects collisions which are associated with the same "found-by-T0" bunch crossing
      // https://indico.cern.ch/event/1396220/#1-event-selection-with-its-rof
      return 0;
    }
    if (fillCounter && cfgEvSel.cfgEvSelkNoSameBunchPileup.value) {
      registry.fill(HIST("hEventCountSpecific"), 1.5);
    }
    if (cfgEvSel.cfgEvSelkNoITSROFrameBorder.value && !collision.selection_bit(o2::aod::evsel::kNoITSROFrameBorder)) {
      return 0;
    }
    if (fillCounter && cfgEvSel.cfgEvSelkNoITSROFrameBorder.value) {
      registry.fill(HIST("hEventCountSpecific"), 2.5);
    }
    if (cfgEvSel.cfgEvSelkNoTimeFrameBorder.value && !collision.selection_bit(o2::aod::evsel::kNoTimeFrameBorder)) {
      return 0;
    }
    if (fillCounter && cfgEvSel.cfgEvSelkNoTimeFrameBorder.value) {
      registry.fill(HIST("hEventCountSpecific"), 3.5);
    }
    if (cfgEvSel.cfgEvSelkIsGoodZvtxFT0vsPV.value && !collision.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV)) {
      // removes collisions with large differences between z of PV by tracks and z of PV from FT0 A-C time difference
      // use this cut at low multiplicities with caution
      return 0;
    }
    if (fillCounter && cfgEvSel.cfgEvSelkIsGoodZvtxFT0vsPV.value) {
      registry.fill(HIST("hEventCountSpecific"), 4.5);
    }
    if (cfgEvSel.cfgEvSelkNoCollInTimeRangeStandard.value && !collision.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStandard)) {
      // no collisions in specified time range
      return 0;
    }
    if (fillCounter && cfgEvSel.cfgEvSelkNoCollInTimeRangeStandard.value) {
      registry.fill(HIST("hEventCountSpecific"), 5.5);
    }
    if (cfgEvSel.cfgEvSelkIsGoodITSLayersAll.value && !collision.selection_bit(o2::aod::evsel::kIsGoodITSLayersAll)) {
      // from Jan 9 2025 AOT meeting
      // cut time intervals with dead ITS staves
      return 0;
    }
    if (fillCounter && cfgEvSel.cfgEvSelkIsGoodITSLayersAll.value) {
      registry.fill(HIST("hEventCountSpecific"), 6.5);
    }
    if (cfgEvSel.cfgEvSelkNoCollInRofStandard.value && !collision.selection_bit(o2::aod::evsel::kNoCollInRofStandard)) {
      // no other collisions in this Readout Frame with per-collision multiplicity above threshold
      return 0;
    }
    if (fillCounter && cfgEvSel.cfgEvSelkNoCollInRofStandard.value) {
      registry.fill(HIST("hEventCountSpecific"), 7.5);
    }
    if (cfgEvSel.cfgEvSelkNoHighMultCollInPrevRof.value && !collision.selection_bit(o2::aod::evsel::kNoHighMultCollInPrevRof)) {
      // veto an event if FT0C amplitude in previous ITS ROF is above threshold
      return 0;
    }
    if (fillCounter && cfgEvSel.cfgEvSelkNoHighMultCollInPrevRof.value) {
      registry.fill(HIST("hEventCountSpecific"), 8.5);
    }
    auto occupancy = collision.trackOccupancyInTimeRange();
    if (cfgEvSel.cfgEvSelOccupancy.value && (occupancy < cfgCutOccupancyLow || occupancy > cfgCutOccupancyHigh)) {
      return 0;
    }
    if (fillCounter && cfgEvSel.cfgEvSelOccupancy.value) {
      registry.fill(HIST("hEventCountSpecific"), 9.5);
    }

    auto multNTracksPV = collision.multNTracksPV();
    if (cfgEvSel.cfgEvSelkNoHighMultCollInPrevRof.value) {
      if (cfgFuncParas.cfgMultPVT0CCutEnabled && !cfgCentTableUnavailable) {
        if (multNTracksPV < cfgFuncParas.fMultPVT0CCutLow->Eval(centrality)) {
          return 0;
        }
        if (multNTracksPV > cfgFuncParas.fMultPVT0CCutHigh->Eval(centrality)) {
          return 0;
        }
      }
      if (cfgFuncParas.cfgMultT0CCutEnabled && !cfgCentTableUnavailable) {
        if (multTrk < cfgFuncParas.fMultT0CCutLow->Eval(centrality)) {
          return 0;
        }
        if (multTrk > cfgFuncParas.fMultT0CCutHigh->Eval(centrality)) {
          return 0;
        }
      }
      if (cfgFuncParas.cfgMultGlobalPVCutEnabled) {
        if (multTrk < cfgFuncParas.fMultGlobalPVCutLow->Eval(multNTracksPV)) {
          return 0;
        }
        if (multTrk > cfgFuncParas.fMultGlobalPVCutHigh->Eval(multNTracksPV)) {
          return 0;
        }
      }
      if (cfgFuncParas.cfgMultMultV0ACutEnabled) {
        if (collision.multFV0A() < cfgFuncParas.fMultMultV0ACutLow->Eval(multTrk)) {
          return 0;
        }
        if (collision.multFV0A() > cfgFuncParas.fMultMultV0ACutHigh->Eval(multTrk)) {
          return 0;
        }
      }
    }
    if (fillCounter && cfgEvSel.cfgEvSelkNoHighMultCollInPrevRof.value) {
      registry.fill(HIST("hEventCountSpecific"), 10.5);
    }

    // V0A T0A 5 sigma cut
    float sigma = 5.0;
    if (cfgEvSel.cfgEvSelV0AT0ACut.value && (std::fabs(collision.multFV0A() - cfgFuncParas.fT0AV0AMean->Eval(collision.multFT0A())) > sigma * cfgFuncParas.fT0AV0ASigma->Eval(collision.multFT0A()))) {
      return 0;
    }
    if (fillCounter && cfgEvSel.cfgEvSelV0AT0ACut.value) {
      registry.fill(HIST("hEventCountSpecific"), 11.5);
    }

    return 1;
  }

  void findBiasedTracks(FilteredTracks const& tracks, std::vector<int64_t>& tracksSkipIndices, float posZ)
  {
    // Find the tracks that are alone in their pT bin
    tracksSkipIndices.clear();
    static const std::vector<double>& ptBins = axisPtTrigger.value;
    static const size_t nPtBins = ptBins.size() - 1;

    std::vector<int> numberOfTracksInBin(nPtBins, 0);
    std::vector<int64_t> firstTrackIndex(nPtBins, -1);

    float triggerWeight = 1.0f;

    // Count tracks per bin and remember the first track id in each bin
    for (const auto& track : tracks) {
      if (!trackSelected(track)) {
        continue;
      }
      if (!getEfficiencyCorrection(triggerWeight, track.eta(), track.pt(), posZ)) {
        continue;
      }
      double pt = track.pt();
      auto binEdgeIt = std::upper_bound(ptBins.begin(), ptBins.end(), pt);
      if (binEdgeIt == ptBins.begin() || binEdgeIt == ptBins.end()) {
        continue; // skip pt bins out of range
      }

      auto binIndex = static_cast<size_t>(std::distance(ptBins.begin(), binEdgeIt) - 1);

      if (numberOfTracksInBin[binIndex] == 0) {
        firstTrackIndex[binIndex] = track.globalIndex();
      }
      ++numberOfTracksInBin[binIndex];
    }

    // Collect track ids for bins that have exactly one track
    for (size_t i = 0; i < nPtBins; ++i) {
      if (numberOfTracksInBin[i] == 1) {
        tracksSkipIndices.push_back(firstTrackIndex[i]);
      }
    }
  }

  void processSame(FilteredCollisions::iterator const& collision, FilteredTracks const& tracks, aod::CascDatas const& cascades, aod::BCsWithTimestamps const&, DaughterTracks const&)
  {
    if (!collision.sel8()) {
      return;
    }
    auto bc = collision.bc_as<aod::BCsWithTimestamps>();
    float cent = -1.;
    float weightCent = 1.0f;
    if (!cfgCentTableUnavailable) {
      cent = getCentrality(collision);
    }
    if (cfgEvSel.cfgUseAdditionalEventCut.value && !eventSelected(collision, tracks.size(), cent, true)) {
      return;
    }
    float bkgRatioAll = 0;
    int cascNum = 0;
    loadCorrection(bc.timestamp());
    if (cfgEvSel.cfgEvSelHaveXi.value || cfgEvSel.cfgEvSelHaveOmega.value) {
      bool haveCasc = false;
      bkgRatioAll = 1;
      for (const auto& cascade : cascades) {
        if (cascSelected(cascade, collision.posX(), collision.posY(), collision.posZ())) {
          haveCasc = true;
          cascNum += 1;
          float bkgRatio = 1;
          if (cfgEvSel.cfgEvSelHaveXi.value) {
            getBkgRatio(bkgRatio, cascade.mXi(), cascade.pt(), cent);
          } else {
            getBkgRatio(bkgRatio, cascade.mOmega(), cascade.pt(), cent);
          }
          bkgRatioAll = bkgRatioAll * bkgRatio;
        }
      }
      if (!haveCasc) {
        return;
      }
    }
    if (!cfgEvSel.cfgUesCascWeight.value) {
      cascNum = 1;
    }

    if (!cfgCentTableUnavailable) {
      getCentralityWeight(weightCent, cent);
      if (cfgEvSel.cfgEvSelHaveXi.value || cfgEvSel.cfgEvSelHaveOmega.value) {
        weightCent = weightCent * (1 - bkgRatioAll);
      }
      registry.fill(HIST("Centrality"), cent);
      registry.fill(HIST("CentralityWeighted"), cent, weightCent);
    }
    registry.fill(HIST("Nch"), tracks.size());
    registry.fill(HIST("zVtx"), collision.posZ());

    if (cfgSelCollByNch && (tracks.size() < cfgCutMultMin || tracks.size() >= cfgCutMultMax)) {
      return;
    }
    if (!cfgSelCollByNch && !cfgCentTableUnavailable && (cent < cfgCutCentMin || cent >= cfgCutCentMax)) {
      return;
    }

    registry.fill(HIST("eventcount"), SameEvent); // because its same event i put it in the 1 bin
    fillYield(collision, tracks);

    same->fillEvent(tracks.size(), CorrelationContainer::kCFStepReconstructed);
    if (!cfgSoloPtTrack) {
      if (!cfgOutputOmega && !cfgOutputXi) {
        fillCorrelations<CorrelationContainer::kCFStepReconstructed>(tracks, tracks, collision.posZ(), SameEvent, getMagneticField(bc.timestamp()), cent, weightCent);
      } else {
        fillCorrelationsCasc<CorrelationContainer::kCFStepReconstructed>(cascades, tracks, collision.posX(), collision.posY(), collision.posZ(), SameEvent, getMagneticField(bc.timestamp()), cent, weightCent / cascNum);
      }
    } else {
      fillCorrelationsExcludeSoloTracks<CorrelationContainer::kCFStepReconstructed>(tracks, tracks, collision.posZ(), getMagneticField(bc.timestamp()), cent, weightCent);
    }
  }
  PROCESS_SWITCH(CascDiHadronCorr, processSame, "Process same event", true);

  // the process for filling the mixed events
  void processMixed(FilteredCollisions const& collisions, FilteredTracks const& tracks, aod::BCsWithTimestamps const&)
  {

    auto getTracksSize = [&tracks, this](FilteredCollisions::iterator const& collision) {
      auto associatedTracks = tracks.sliceByCached(o2::aod::track::collisionId, collision.globalIndex(), this->cache);
      auto mult = associatedTracks.size();
      return mult;
    };

    using MixedBinning = FlexibleBinningPolicy<std::tuple<decltype(getTracksSize)>, aod::collision::PosZ, decltype(getTracksSize)>;

    MixedBinning binningOnVtxAndMult{{getTracksSize}, {axisVtxMix, axisMultMix}};

    auto tracksTuple = std::make_tuple(tracks, tracks);
    Pair<FilteredCollisions, FilteredTracks, FilteredTracks, MixedBinning> pairs{binningOnVtxAndMult, cfgMixEventNumMin, -1, collisions, tracksTuple, &cache}; // -1 is the number of the bin to skip
    for (auto it = pairs.begin(); it != pairs.end(); it++) {
      auto& [collision1, tracks1, collision2, tracks2] = *it;
      if (!collision1.sel8() || !collision2.sel8()) {
        continue;
      }

      if (cfgSelCollByNch && (tracks1.size() < cfgCutMultMin || tracks1.size() >= cfgCutMultMax)) {
        continue;
      }

      if (cfgSelCollByNch && (tracks2.size() < cfgCutMultMin || tracks2.size() >= cfgCutMultMax)) {
        continue;
      }

      float cent1 = -1;
      float cent2 = -1;
      if (!cfgCentTableUnavailable) {
        cent1 = getCentrality(collision1);
        cent2 = getCentrality(collision2);
      }
      if (cfgEvSel.cfgUseAdditionalEventCut.value && !eventSelected(collision1, tracks1.size(), cent1, false)) {
        continue;
      }
      if (cfgEvSel.cfgUseAdditionalEventCut.value && !eventSelected(collision2, tracks2.size(), cent2, false)) {
        continue;
      }

      if (!cfgSelCollByNch && !cfgCentTableUnavailable && (cent1 < cfgCutCentMin || cent1 >= cfgCutCentMax)) {
        continue;
      }

      if (!cfgSelCollByNch && !cfgCentTableUnavailable && (cent2 < cfgCutCentMin || cent2 >= cfgCutCentMax)) {
        continue;
      }

      registry.fill(HIST("eventcount"), MixedEvent); // fill the mixed event in the 3 bin
      auto bc = collision1.bc_as<aod::BCsWithTimestamps>();
      loadCorrection(bc.timestamp());
      float eventWeight = 1.0f;
      if (cfgUseEventWeights) {
        eventWeight = 1.0f / it.currentWindowNeighbours();
      }
      float weightCent = 1.0f;
      if (!cfgCentTableUnavailable) {
        getCentralityWeight(weightCent, cent1);
      }

      if (!cfgOutputOmega && !cfgOutputXi) {
        fillCorrelations<CorrelationContainer::kCFStepReconstructed>(tracks1, tracks2, collision1.posZ(), MixedEvent, getMagneticField(bc.timestamp()), cent1, eventWeight * weightCent);
      }
    }
  }

  PROCESS_SWITCH(CascDiHadronCorr, processMixed, "Process mixed events", false);

  void processMixedCasc(FilteredCollisions const& collisions, FilteredTracks const& tracks, aod::CascDatas const& cascades, aod::BCsWithTimestamps const&, DaughterTracks const&)
  {

    auto getTracksSize = [&tracks, this](FilteredCollisions::iterator const& collision) {
      auto associatedTracks = tracks.sliceByCached(o2::aod::track::collisionId, collision.globalIndex(), this->cache);
      auto mult = associatedTracks.size();
      return mult;
    };

    using MixedBinning = FlexibleBinningPolicy<std::tuple<decltype(getTracksSize)>, aod::collision::PosZ, decltype(getTracksSize)>;

    MixedBinning binningOnVtxAndMult{{getTracksSize}, {axisVtxMix, axisMultMix}};

    auto tracksTuple = std::make_tuple(cascades, tracks);
    Pair<FilteredCollisions, aod::CascDatas, FilteredTracks, MixedBinning> pairs{binningOnVtxAndMult, cfgMixEventNumMin, -1, collisions, tracksTuple, &cache}; // -1 is the number of the bin to skip
    for (auto it = pairs.begin(); it != pairs.end(); it++) {
      auto& [collision1, tracks1, collision2, tracks2] = *it;
      if (!collision1.sel8() || !collision2.sel8()) {
        continue;
      }

      if (cfgSelCollByNch && (tracks1.size() < cfgCutMultMin || tracks1.size() >= cfgCutMultMax)) {
        continue;
      }

      if (cfgSelCollByNch && (tracks2.size() < cfgCutMultMin || tracks2.size() >= cfgCutMultMax)) {
        continue;
      }

      float cent1 = -1;
      float cent2 = -1;
      if (!cfgCentTableUnavailable) {
        cent1 = getCentrality(collision1);
        cent2 = getCentrality(collision2);
      }
      if (cfgEvSel.cfgUseAdditionalEventCut.value && !eventSelected(collision1, tracks1.size(), cent1, false)) {
        continue;
      }
      if (cfgEvSel.cfgUseAdditionalEventCut.value && !eventSelected(collision2, tracks2.size(), cent2, false)) {
        continue;
      }

      if (!cfgSelCollByNch && !cfgCentTableUnavailable && (cent1 < cfgCutCentMin || cent1 >= cfgCutCentMax)) {
        continue;
      }

      if (!cfgSelCollByNch && !cfgCentTableUnavailable && (cent2 < cfgCutCentMin || cent2 >= cfgCutCentMax)) {
        continue;
      }

      registry.fill(HIST("eventcount"), MixedEvent); // fill the mixed event in the 3 bin
      auto bc = collision1.bc_as<aod::BCsWithTimestamps>();
      loadCorrection(bc.timestamp());
      float eventWeight = 1.0f;
      if (cfgUseEventWeights) {
        eventWeight = 1.0f / it.currentWindowNeighbours();
      }
      float weightCent = 1.0f;
      if (!cfgCentTableUnavailable) {
        getCentralityWeight(weightCent, cent1);
      }

      fillCorrelationsCasc<CorrelationContainer::kCFStepReconstructed>(tracks1, tracks2, collision1.posX(), collision1.posY(), collision1.posZ(), MixedEvent, getMagneticField(bc.timestamp()), cent1, eventWeight * weightCent);
    }
  }
  PROCESS_SWITCH(CascDiHadronCorr, processMixedCasc, "Process mixed events", true);

  // the process for filling the mixed events by buffer
  void processMixedBuffer(FilteredCollisions::iterator const& collision, FilteredTracks const& tracks, aod::CascDatas const& cascades, aod::BCsWithTimestamps const&, DaughterTracks const&)
  {
    ValidCollision currentCollision;
    int nBinsMult = 0;
    int binMult = 0;
    int nBinsVtxZ = 0;
    int binVtxZ = 0;
    currentCollision.pvz = collision.posZ();
    currentCollision.mult = tracks.size();

    nBinsMult = registry.get<TH2>(HIST("EventPoolMixed"))->GetNbinsX();
    binMult = registry.get<TH2>(HIST("EventPoolMixed"))->GetXaxis()->FindBin(tracks.size()) - 1;
    nBinsVtxZ = registry.get<TH2>(HIST("EventPoolMixed"))->GetNbinsY();
    binVtxZ = registry.get<TH2>(HIST("EventPoolMixed"))->GetYaxis()->FindBin(collision.posZ()) - 1;
    if (binVtxZ < 0 || binVtxZ > nBinsVtxZ - 1 || binMult < 0 || binMult > nBinsMult - 1) {
      return;
    }
    int bin = binMult * nBinsVtxZ + binVtxZ;

    if (!collision.sel8()) {
      return;
    }
    auto bc = collision.bc_as<aod::BCsWithTimestamps>();

    if (cfgSelCollByNch && (tracks.size() < cfgCutMultMin || tracks.size() >= cfgCutMultMax)) {
      return;
    }

    float cent = -1;
    if (!cfgCentTableUnavailable) {
      cent = getCentrality(collision);
    }
    if (cfgEvSel.cfgUseAdditionalEventCut.value && !eventSelected(collision, tracks.size(), cent, false)) {
      return;
    }

    if (!cfgSelCollByNch && !cfgCentTableUnavailable && (cent < cfgCutCentMin || cent >= cfgCutCentMax)) {
      return;
    }

    float weightCent = 1.0f;
    float bkgRatioAll = 0;
    loadCorrection(bc.timestamp());
    if (cfgEvSel.cfgEvSelHaveCascMixed.value && (cfgEvSel.cfgEvSelHaveXi.value || cfgEvSel.cfgEvSelHaveOmega.value)) {
      bool haveCasc = false;
      bkgRatioAll = 1;
      for (const auto& cascade : cascades) {
        if (cascSelected(cascade, collision.posX(), collision.posY(), collision.posZ())) {
          haveCasc = true;
          float bkgRatio = 1;
          if (cfgEvSel.cfgEvSelHaveXi.value) {
            getBkgRatio(bkgRatio, cascade.mXi(), cascade.pt(), cent);
          } else {
            getBkgRatio(bkgRatio, cascade.mOmega(), cascade.pt(), cent);
          }
          bkgRatioAll = bkgRatioAll * bkgRatio;
        }
      }
      if (!haveCasc) {
        return;
      }
    }

    if (!cfgCentTableUnavailable) {
      getCentralityWeight(weightCent, cent);
      if (cfgEvSel.cfgEvSelHaveXi.value || cfgEvSel.cfgEvSelHaveOmega.value) {
        weightCent = weightCent * (1 - bkgRatioAll);
      }
    }

    for (const auto& track : tracks) {
      if (!trackSelected(track)) {
        continue;
      }
      currentCollision.addValidParticle(track.eta(), track.phi(), track.pt());
    }

    fillCorrelations<CorrelationContainer::kCFStepReconstructed>(tracks, currentCollision, collision.posZ(), bin, weightCent);
    if (validCollisions[bin].size() >= static_cast<size_t>(cfgMixEventNumMin)) {
      validCollisions[bin].erase(validCollisions[bin].begin());
    }
    validCollisions[bin].push_back(currentCollision);
  }

  PROCESS_SWITCH(CascDiHadronCorr, processMixedBuffer, "Process mixed events", false);

  void processMixedBufferCasc(FilteredCollisions::iterator const& collision, FilteredTracks const& tracks, aod::CascDatas const& cascades, aod::BCsWithTimestamps const&, DaughterTracks const&)
  {
    ValidCollision currentCollision;
    int nBinsMult = 0;
    int binMult = 0;
    int nBinsVtxZ = 0;
    int binVtxZ = 0;
    currentCollision.pvz = collision.posZ();
    currentCollision.mult = tracks.size();

    nBinsMult = registry.get<TH2>(HIST("EventPoolMixed"))->GetNbinsX();
    binMult = registry.get<TH2>(HIST("EventPoolMixed"))->GetXaxis()->FindBin(tracks.size()) - 1;
    nBinsVtxZ = registry.get<TH2>(HIST("EventPoolMixed"))->GetNbinsY();
    binVtxZ = registry.get<TH2>(HIST("EventPoolMixed"))->GetYaxis()->FindBin(collision.posZ()) - 1;
    if (binVtxZ < 0 || binVtxZ > nBinsVtxZ - 1 || binMult < 0 || binMult > nBinsMult - 1) {
      return;
    }
    int bin = binMult * nBinsVtxZ + binVtxZ;

    if (!collision.sel8()) {
      return;
    }
    auto bc = collision.bc_as<aod::BCsWithTimestamps>();

    if (cfgSelCollByNch && (tracks.size() < cfgCutMultMin || tracks.size() >= cfgCutMultMax)) {
      return;
    }

    float cent = -1;
    if (!cfgCentTableUnavailable) {
      cent = getCentrality(collision);
    }
    if (cfgEvSel.cfgUseAdditionalEventCut.value && !eventSelected(collision, tracks.size(), cent, false)) {
      return;
    }

    if (!cfgSelCollByNch && !cfgCentTableUnavailable && (cent < cfgCutCentMin || cent >= cfgCutCentMax)) {
      return;
    }

    float weightCent = 1.0f;
    float bkgRatioAll = 0;
    int cascNum = 0;
    loadCorrection(bc.timestamp());
    if (cfgEvSel.cfgEvSelHaveCascMixed.value && (cfgEvSel.cfgEvSelHaveXi.value || cfgEvSel.cfgEvSelHaveOmega.value)) {
      bool haveCasc = false;
      bkgRatioAll = 1;
      for (const auto& cascade : cascades) {
        if (cascSelected(cascade, collision.posX(), collision.posY(), collision.posZ())) {
          haveCasc = true;
          float bkgRatio = 1;
          cascNum += 1;
          if (cfgEvSel.cfgEvSelHaveXi.value) {
            getBkgRatio(bkgRatio, cascade.mXi(), cascade.pt(), cent);
          } else {
            getBkgRatio(bkgRatio, cascade.mOmega(), cascade.pt(), cent);
          }
          bkgRatioAll = bkgRatioAll * bkgRatio;
        }
      }
      if (!haveCasc) {
        return;
      }
    }
    if (!cfgEvSel.cfgUesCascWeight.value) {
      cascNum = 1;
    }

    if (!cfgCentTableUnavailable) {
      getCentralityWeight(weightCent, cent);
      if (cfgEvSel.cfgEvSelHaveXi.value || cfgEvSel.cfgEvSelHaveOmega.value) {
        weightCent = weightCent * (1 - bkgRatioAll);
      }
    }

    for (const auto& track : tracks) {
      if (!trackSelected(track)) {
        continue;
      }
      currentCollision.addValidParticle(track.eta(), track.phi(), track.pt());
    }

    fillCorrelationsCasc<CorrelationContainer::kCFStepReconstructed>(cascades, currentCollision, collision.posX(), collision.posY(), collision.posZ(), bin, weightCent / cascNum);
    if (validCollisions[bin].size() >= static_cast<size_t>(cfgMixEventNumMin)) {
      validCollisions[bin].erase(validCollisions[bin].begin());
    }
    validCollisions[bin].push_back(currentCollision);
  }
  PROCESS_SWITCH(CascDiHadronCorr, processMixedBufferCasc, "Process mixed events", true);

  int getSpecies(int pdgCode)
  {
    switch (std::abs(pdgCode)) {
      case PDG_t::kXiMinus: // Xi
        return 1;
      case PDG_t::kOmegaMinus: // Omega
        return 2;
      default: // NOTE. The efficiency histogram is hardcoded to contain 4 species. Anything special will have the last slot.
        return 3;
    }
  }

  void processMCEfficiency(FilteredMcCollisions::iterator const& mcCollision, soa::SmallGroups<soa::Join<aod::McCollisionLabels, aod::Collisions>> const& collisions, soa::Join<aod::CascDatas, aod::McCascLabels> const& Cascades, FilteredMcParticles const& mcParticles, DaughterTracks const&)
  {
    registry.fill(HIST("MCEffeventcount"), 0.5);
    if (cfgSelCollByNch && (mcParticles.size() < cfgCutMultMin || mcParticles.size() >= cfgCutMultMax)) {
      return;
    }
    // Primaries
    for (const auto& mcParticle : mcParticles) {
      if (mcParticle.isPhysicalPrimary()) {
        if ((cfgOutputXi && getSpecies(mcParticle.pdgCode()) == getSpecies(PDG_t::kXiMinus)) || (cfgOutputOmega && getSpecies(mcParticle.pdgCode()) == getSpecies(PDG_t::kOmegaMinus))) {
          registry.fill(HIST("MCEffeventcount"), 1.5);
          registry.fill(HIST("MCGen"), mcParticle.pt());
          same->getTrackHistEfficiency()->Fill(CorrelationContainer::MC, mcParticle.eta(), mcParticle.pt(), getSpecies(mcParticle.pdgCode()), 0., mcCollision.posZ());
        }
      }
    }
    for (const auto& collision : collisions) {
      auto groupedCascades = Cascades.sliceBy(perCollision, collision.globalIndex());
      if (cfgVerbosity) {
        LOGF(info, "  Reconstructed collision at vtx-z = %f", collision.posZ());
        LOGF(info, "  which has %d tracks", groupedCascades.size());
      }

      for (const auto& casc : groupedCascades) {
        if (!cascSelected(casc, collision.posX(), collision.posY(), collision.posZ())) {
          continue;
        }
        if (casc.has_mcParticle()) {
          auto mcParticle = casc.mcParticle_as<FilteredMcParticles>();
          if (mcParticle.isPhysicalPrimary()) {
            registry.fill(HIST("MCEffeventcount"), 2.5);
            if ((cfgOutputXi && getSpecies(mcParticle.pdgCode()) == getSpecies(PDG_t::kXiMinus)) || (cfgOutputOmega && getSpecies(mcParticle.pdgCode()) == getSpecies(PDG_t::kOmegaMinus))) {
              registry.fill(HIST("MCRecPri"), mcParticle.pt());
            }
            same->getTrackHistEfficiency()->Fill(CorrelationContainer::RecoPrimaries, mcParticle.eta(), mcParticle.pt(), getSpecies(mcParticle.pdgCode()), 0., mcCollision.posZ());
          }
          registry.fill(HIST("MCEffeventcount"), 3.5);
          if ((cfgOutputXi && getSpecies(mcParticle.pdgCode()) == getSpecies(PDG_t::kXiMinus)) || (cfgOutputOmega && getSpecies(mcParticle.pdgCode()) == getSpecies(PDG_t::kOmegaMinus))) {
            registry.fill(HIST("MCRec"), mcParticle.pt());
          }
          same->getTrackHistEfficiency()->Fill(CorrelationContainer::RecoAll, mcParticle.eta(), mcParticle.pt(), (static_cast<int>(cfgOutputXi) * getSpecies(PDG_t::kXiMinus) + static_cast<int>(cfgOutputOmega) * getSpecies(PDG_t::kOmegaMinus)), 0., mcCollision.posZ());
        } else {
          // fake casc
          registry.fill(HIST("MCEffeventcount"), 4.5);
          same->getTrackHistEfficiency()->Fill(CorrelationContainer::Fake, casc.eta(), casc.pt(), 0, 0., mcCollision.posZ());
        }
      }
    }
  }
  PROCESS_SWITCH(CascDiHadronCorr, processMCEfficiency, "MC: Extract efficiencies", false);

  void processMCSame(FilteredMcCollisions::iterator const& mcCollision, FilteredMcParticles const& mcParticles, SmallGroupMcCollisions const& collisions)
  {
    if (cfgVerbosity) {
      LOGF(info, "processMCSame. MC collision: %d, particles: %d, collisions: %d", mcCollision.globalIndex(), mcParticles.size(), collisions.size());
    }

    float cent = -1;
    if (!cfgCentTableUnavailable) {
      for (const auto& collision : collisions) {
        cent = getCentrality(collision);
      }
    }

    if (cfgSelCollByNch && (mcParticles.size() < cfgCutMultMin || mcParticles.size() >= cfgCutMultMax)) {
      return;
    }
    if (!cfgSelCollByNch && !cfgCentTableUnavailable && (cent < cfgCutCentMin || cent >= cfgCutCentMax)) {
      return;
    }

    registry.fill(HIST("MCTrue/MCeventcount"), SameEvent); // because its same event i put it in the 1 bin
    if (!cfgCentTableUnavailable) {
      registry.fill(HIST("MCTrue/MCCentrality"), cent);
    }
    registry.fill(HIST("MCTrue/MCNch"), mcParticles.size());
    registry.fill(HIST("MCTrue/MCzVtx"), mcCollision.posZ());
    for (const auto& mcParticle : mcParticles) {
      if (mcParticle.isPhysicalPrimary()) {
        registry.fill(HIST("MCTrue/MCPhi"), mcParticle.phi());
        registry.fill(HIST("MCTrue/MCEta"), mcParticle.eta());
        registry.fill(HIST("MCTrue/MCpT"), mcParticle.pt());
      }
    }

    if (cfgUseCFStepAll) {
      same->fillEvent(mcParticles.size(), CorrelationContainer::kCFStepAll);
      fillMCCorrelations<CorrelationContainer::kCFStepAll>(mcParticles, mcParticles, mcCollision.posZ(), SameEvent, 1.0f);
    }

    if (collisions.size() == 0) {
      return;
    }

    registry.fill(HIST("MCTrue/MCeventcount"), 2.5);
    same->fillEvent(mcParticles.size(), CorrelationContainer::kCFStepTrackedOnlyPrim);
    fillMCCorrelations<CorrelationContainer::kCFStepTrackedOnlyPrim>(mcParticles, mcParticles, mcCollision.posZ(), SameEvent, 1.0f);
  }
  PROCESS_SWITCH(CascDiHadronCorr, processMCSame, "Process MC same event", false);

  void processMCSameCasc(FilteredMcCollisions::iterator const& mcCollision, FilteredMcParticles const& mcParticles, SmallGroupMcCollisions const& collisions)
  {
    if (cfgVerbosity) {
      LOGF(info, "processMCSame. MC collision: %d, particles: %d, collisions: %d", mcCollision.globalIndex(), mcParticles.size(), collisions.size());
    }

    float cent = -1;
    if (!cfgCentTableUnavailable) {
      for (const auto& collision : collisions) {
        cent = getCentrality(collision);
      }
    }

    if (cfgSelCollByNch && (mcParticles.size() < cfgCutMultMin || mcParticles.size() >= cfgCutMultMax)) {
      return;
    }
    if (!cfgSelCollByNch && !cfgCentTableUnavailable && (cent < cfgCutCentMin || cent >= cfgCutCentMax)) {
      return;
    }

    registry.fill(HIST("MCTrue/MCeventcount"), SameEvent); // because its same event i put it in the 1 bin
    if (!cfgCentTableUnavailable) {
      registry.fill(HIST("MCTrue/MCCentrality"), cent);
    }
    registry.fill(HIST("MCTrue/MCNch"), mcParticles.size());
    registry.fill(HIST("MCTrue/MCzVtx"), mcCollision.posZ());
    for (const auto& mcParticle : mcParticles) {
      if (mcParticle.isPhysicalPrimary()) {
        registry.fill(HIST("MCTrue/MCPhi"), mcParticle.phi());
        registry.fill(HIST("MCTrue/MCEta"), mcParticle.eta());
        registry.fill(HIST("MCTrue/MCpT"), mcParticle.pt());
      }
    }

    if (cfgUseCFStepAll) {
      same->fillEvent(mcParticles.size(), CorrelationContainer::kCFStepAll);
      fillMCCorrelationsCasc<CorrelationContainer::kCFStepAll>(mcParticles, mcParticles, mcCollision.posZ(), SameEvent, 1.0f);
    }

    if (collisions.size() == 0) {
      return;
    }

    registry.fill(HIST("MCTrue/MCeventcount"), 2.5);
    same->fillEvent(mcParticles.size(), CorrelationContainer::kCFStepTrackedOnlyPrim);
    fillMCCorrelationsCasc<CorrelationContainer::kCFStepTrackedOnlyPrim>(mcParticles, mcParticles, mcCollision.posZ(), SameEvent, 1.0f);
  }
  PROCESS_SWITCH(CascDiHadronCorr, processMCSameCasc, "Process MC same event", false);

  void processMCMixed(FilteredMcCollisions const& mcCollisions, FilteredMcParticles const& mcParticles, SmallGroupMcCollisions const& collisions)
  {
    auto getTracksSize = [&mcParticles, this](FilteredMcCollisions::iterator const& mcCollision) {
      auto associatedTracks = mcParticles.sliceByCached(o2::aod::mcparticle::mcCollisionId, mcCollision.globalIndex(), this->cache);
      auto mult = associatedTracks.size();
      return mult;
    };

    using MixedBinning = FlexibleBinningPolicy<std::tuple<decltype(getTracksSize)>, o2::aod::mccollision::PosZ, decltype(getTracksSize)>;

    MixedBinning binningOnVtxAndMult{{getTracksSize}, {axisVtxMix, axisMultMix}};

    auto tracksTuple = std::make_tuple(mcParticles, mcParticles);
    Pair<FilteredMcCollisions, FilteredMcParticles, FilteredMcParticles, MixedBinning> pairs{binningOnVtxAndMult, cfgMixEventNumMin, -1, mcCollisions, tracksTuple, &cache}; // -1 is the number of the bin to skip
    for (auto it = pairs.begin(); it != pairs.end(); it++) {
      auto& [collision1, tracks1, collision2, tracks2] = *it;

      if (cfgSelCollByNch && (tracks1.size() < cfgCutMultMin || tracks1.size() >= cfgCutMultMax)) {
        continue;
      }

      if (cfgSelCollByNch && (tracks2.size() < cfgCutMultMin || tracks2.size() >= cfgCutMultMax)) {
        continue;
      }

      auto groupedCollisions = collisions.sliceBy(collisionPerMCCollision, collision1.globalIndex());
      if (cfgVerbosity) {
        LOGF(info, "Found %d related collisions", groupedCollisions.size());
      }
      float cent = -1;
      if (!cfgCentTableUnavailable) {
        for (const auto& collision : groupedCollisions) {
          cent = getCentrality(collision);
        }
      }

      if (!cfgSelCollByNch && !cfgCentTableUnavailable && groupedCollisions.size() != 0 && (cent < cfgCutCentMin || cent >= cfgCutCentMax)) {
        continue;
      }

      registry.fill(HIST("MCTrue/MCeventcount"), MixedEvent); // fill the mixed event in the 3 bin
      float eventWeight = 1.0f;
      if (cfgUseEventWeights) {
        eventWeight = 1.0f / it.currentWindowNeighbours();
      }

      if (cfgUseCFStepAll) {
        fillMCCorrelations<CorrelationContainer::kCFStepAll>(tracks1, tracks2, collision1.posZ(), MixedEvent, eventWeight);
      }

      if (groupedCollisions.size() == 0) {
        continue;
      }

      registry.fill(HIST("MCTrue/MCeventcount"), 4.5);
      fillMCCorrelations<CorrelationContainer::kCFStepTrackedOnlyPrim>(tracks1, tracks2, collision1.posZ(), MixedEvent, eventWeight);
    }
  }
  PROCESS_SWITCH(CascDiHadronCorr, processMCMixed, "Process MC mixed events", false);

  void processMCMixedCasc(FilteredMcCollisions const& mcCollisions, FilteredMcParticles const& mcParticles, SmallGroupMcCollisions const& collisions)
  {
    auto getTracksSize = [&mcParticles, this](FilteredMcCollisions::iterator const& mcCollision) {
      auto associatedTracks = mcParticles.sliceByCached(o2::aod::mcparticle::mcCollisionId, mcCollision.globalIndex(), this->cache);
      auto mult = associatedTracks.size();
      return mult;
    };

    using MixedBinning = FlexibleBinningPolicy<std::tuple<decltype(getTracksSize)>, o2::aod::mccollision::PosZ, decltype(getTracksSize)>;

    MixedBinning binningOnVtxAndMult{{getTracksSize}, {axisVtxMix, axisMultMix}};

    auto tracksTuple = std::make_tuple(mcParticles, mcParticles);
    Pair<FilteredMcCollisions, FilteredMcParticles, FilteredMcParticles, MixedBinning> pairs{binningOnVtxAndMult, cfgMixEventNumMin, -1, mcCollisions, tracksTuple, &cache}; // -1 is the number of the bin to skip
    for (auto it = pairs.begin(); it != pairs.end(); it++) {
      auto& [collision1, tracks1, collision2, tracks2] = *it;

      if (cfgSelCollByNch && (tracks1.size() < cfgCutMultMin || tracks1.size() >= cfgCutMultMax)) {
        continue;
      }

      if (cfgSelCollByNch && (tracks2.size() < cfgCutMultMin || tracks2.size() >= cfgCutMultMax)) {
        continue;
      }

      auto groupedCollisions = collisions.sliceBy(collisionPerMCCollision, collision1.globalIndex());
      if (cfgVerbosity) {
        LOGF(info, "Found %d related collisions", groupedCollisions.size());
      }
      float cent = -1;
      if (!cfgCentTableUnavailable) {
        for (const auto& collision : groupedCollisions) {
          cent = getCentrality(collision);
        }
      }

      if (!cfgSelCollByNch && !cfgCentTableUnavailable && groupedCollisions.size() != 0 && (cent < cfgCutCentMin || cent >= cfgCutCentMax)) {
        continue;
      }

      registry.fill(HIST("MCTrue/MCeventcount"), MixedEvent); // fill the mixed event in the 3 bin
      float eventWeight = 1.0f;
      if (cfgUseEventWeights) {
        eventWeight = 1.0f / it.currentWindowNeighbours();
      }

      if (cfgUseCFStepAll) {
        fillMCCorrelationsCasc<CorrelationContainer::kCFStepAll>(tracks1, tracks2, collision1.posZ(), MixedEvent, eventWeight);
      }

      if (groupedCollisions.size() == 0) {
        continue;
      }

      registry.fill(HIST("MCTrue/MCeventcount"), 4.5);
      fillMCCorrelationsCasc<CorrelationContainer::kCFStepTrackedOnlyPrim>(tracks1, tracks2, collision1.posZ(), MixedEvent, eventWeight);
    }
  }
  PROCESS_SWITCH(CascDiHadronCorr, processMCMixedCasc, "Process MC mixed events", false);

  void processOntheflySame(aod::McCollisions::iterator const& mcCollision, aod::McParticles const& mcParticles)
  {
    if (cfgVerbosity) {
      LOGF(info, "processOntheflySame. MC collision: %d, particles: %d", mcCollision.globalIndex(), mcParticles.size());
    }

    if (cfgSelCollByNch && (mcParticles.size() < cfgCutMultMin || mcParticles.size() >= cfgCutMultMax)) {
      return;
    }

    registry.fill(HIST("MCTrue/MCeventcount"), SameEvent); // because its same event i put it in the 1 bin
    registry.fill(HIST("MCTrue/MCNch"), mcParticles.size());
    registry.fill(HIST("MCTrue/MCzVtx"), mcCollision.posZ());
    for (const auto& mcParticle : mcParticles) {
      if (mcParticle.isPhysicalPrimary()) {
        registry.fill(HIST("MCTrue/MCPhi"), mcParticle.phi());
        registry.fill(HIST("MCTrue/MCEta"), mcParticle.eta());
        registry.fill(HIST("MCTrue/MCpT"), mcParticle.pt());
      }
    }

    if (cfgUseCFStepAll) {
      same->fillEvent(mcParticles.size(), CorrelationContainer::kCFStepAll);
      fillMCCorrelations<CorrelationContainer::kCFStepAll>(mcParticles, mcParticles, mcCollision.posZ(), SameEvent, 1.0f);
    }

    same->fillEvent(mcParticles.size(), CorrelationContainer::kCFStepTrackedOnlyPrim);
    fillMCCorrelations<CorrelationContainer::kCFStepTrackedOnlyPrim>(mcParticles, mcParticles, mcCollision.posZ(), SameEvent, 1.0f);
  }
  PROCESS_SWITCH(CascDiHadronCorr, processOntheflySame, "Process on-the-fly same event", false);

  void processOntheflyMixed(aod::McCollisions const& mcCollisions, aod::McParticles const& mcParticles)
  {
    auto getTracksSize = [&mcParticles, this](aod::McCollisions::iterator const& mcCollision) {
      auto associatedTracks = mcParticles.sliceByCached(o2::aod::mcparticle::mcCollisionId, mcCollision.globalIndex(), this->cache);
      auto mult = associatedTracks.size();
      return mult;
    };

    using MixedBinning = FlexibleBinningPolicy<std::tuple<decltype(getTracksSize)>, o2::aod::mccollision::PosZ, decltype(getTracksSize)>;

    MixedBinning binningOnVtxAndMult{{getTracksSize}, {axisVtxMix, axisMultMix}};

    auto tracksTuple = std::make_tuple(mcParticles, mcParticles);
    Pair<aod::McCollisions, aod::McParticles, aod::McParticles, MixedBinning> pairs{binningOnVtxAndMult, cfgMixEventNumMin, -1, mcCollisions, tracksTuple, &cache}; // -1 is the number of the bin to skip
    for (auto it = pairs.begin(); it != pairs.end(); it++) {
      auto& [collision1, tracks1, collision2, tracks2] = *it;

      if (cfgSelCollByNch && (tracks1.size() < cfgCutMultMin || tracks1.size() >= cfgCutMultMax)) {
        continue;
      }

      if (cfgSelCollByNch && (tracks2.size() < cfgCutMultMin || tracks2.size() >= cfgCutMultMax)) {
        continue;
      }

      registry.fill(HIST("MCTrue/MCeventcount"), MixedEvent); // fill the mixed event in the 3 bin
      float eventWeight = 1.0f;
      if (cfgUseEventWeights) {
        eventWeight = 1.0f / it.currentWindowNeighbours();
      }

      if (cfgUseCFStepAll) {
        fillMCCorrelations<CorrelationContainer::kCFStepAll>(tracks1, tracks2, collision1.posZ(), MixedEvent, eventWeight);
      }

      fillMCCorrelations<CorrelationContainer::kCFStepTrackedOnlyPrim>(tracks1, tracks2, collision1.posZ(), MixedEvent, eventWeight);
    }
  }
  PROCESS_SWITCH(CascDiHadronCorr, processOntheflyMixed, "Process on-the-fly mixed events", false);
};
WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{
    adaptAnalysisTask<CascDiHadronCorr>(cfgc),
  };
}
