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
/// \file strangenessInJetsIons.cxx
///
/// \brief Task for analysis of strangeness in jets in light-ion collisions
/// \author Lorenzo Bernardinis (lorenzo.bernardinis@cern.ch)
///
/// Based on PWGLF/Tasks/Strangeness/strangenessInJets.cxx
/// \since 11/2025
///
/// \note
///   - Minimum Bias (MB) events are events without the requirement of a jet in the event.

#include "PWGJE/Core/JetBkgSubUtils.h"
#include "PWGJE/Core/JetUtilities.h"
#include "PWGLF/DataModel/LFStrangenessTables.h"
#include "PWGLF/DataModel/mcCentrality.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/Core/RecoDecay.h"
#include "Common/Core/Zorro.h"
#include "Common/Core/ZorroSummary.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CCDB/CcdbApi.h>
#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <Math/Vector4D.h> // IWYU pragma: keep (do not replace with Math/Vector4Dfwd.h)
#include <Math/Vector4Dfwd.h>
#include <TF1.h>
#include <TH1.h>
#include <TMath.h>
#include <TPDGCode.h>
#include <TRandom3.h>
#include <TVector2.h>
#include <TVector3.h>

#include <fastjet/AreaDefinition.hh>
#include <fastjet/ClusterSequenceArea.hh>
#include <fastjet/GhostedAreaSpec.hh>
#include <fastjet/JetDefinition.hh>
#include <fastjet/PseudoJet.hh>

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <map>
#include <ostream>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

using namespace std;
using namespace o2;
using namespace o2::soa;
using namespace o2::aod;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::constants::math;

// Define convenient aliases for joined AOD tables
using SelCollisions = soa::Join<aod::Collisions,
                                aod::EvSels,
                                aod::CentFT0Cs,
                                aod::CentFT0Ms>;
using SimCollisions = soa::Join<aod::McCollisionLabels,
                                aod::Collisions,
                                aod::EvSels>;
using DaughterTracks = soa::Join<aod::Tracks, aod::TracksIU, aod::TracksExtra, aod::TracksCovIU, aod::TracksDCA,
                                 aod::pidTPCFullPi, aod::pidTPCFullKa, aod::pidTPCFullPr,
                                 aod::pidTOFFullPi, aod::pidTOFFullKa, aod::pidTOFFullPr>;
using DaughterTracksMC = soa::Join<DaughterTracks, aod::McTrackLabels>;
using DaughterTracksMB = soa::Join<DaughterTracks, aod::TrackSelection>;

struct StrangenessInJetsIons {

  // Instantiate the CCDB service and API interface
  Service<o2::ccdb::BasicCCDBManager> ccdb{};
  o2::ccdb::CcdbApi ccdbApi;

  // Instantiate the Zorro processor for skimmed data and define an output object
  Zorro zorro;
  OutputObj<ZorroSummary> zorroSummary{"zorroSummary"};

  // Define histogram registries
  HistogramRegistry registryData{"registryData", {}, OutputObjHandlingPolicy::AnalysisObject, true, true};
  HistogramRegistry registryDataMB{"registryDataMB", {}, OutputObjHandlingPolicy::AnalysisObject, true, true};
  HistogramRegistry registryMC{"registryMC", {}, OutputObjHandlingPolicy::AnalysisObject, true, true};
  HistogramRegistry registryQA{"registryQA", {}, OutputObjHandlingPolicy::AnalysisObject, true, true};

  // Global analysis parameters
  // List of Particles
  enum ParticleOfInterest { kV0Particles,
                            kCascades,
                            kPions,
                            kKaons,
                            kProtons };
  std::vector<ParticleOfInterest> particleOfInterestKeys = {
    ParticleOfInterest::kV0Particles,
    ParticleOfInterest::kCascades,
    ParticleOfInterest::kPions,
    ParticleOfInterest::kKaons,
    ParticleOfInterest::kProtons};
  std::map<ParticleOfInterest, int> particleOfInterestDict;

  // --- Variables for the thermal toy-model
  struct BkgFitParams {
    float centMin;    // Lower edge centrality bin
    float centMax;    // Upper edge centrality bin
    double mass;      // Levy-Tsallis: mass [GeV/c^2]
    double n;         // Levy-Tsallis: n
    double C;         // Levy-Tsallis: T (temperature)
    double dNch_deta; // for FT0M
  };
  TRandom3 fRng{0};
  TF1* fTsallisToy = nullptr;
  // ---

  Configurable<std::vector<int>> particleOfInterest{"particleOfInterest", {0, 0, 0, 0, 0}, "Particles to study: [K0 and Lambda, Xi and Omega, Pion, Kaon, Proton]"};
  Configurable<double> minJetPt{"minJetPt", 10.0, "Minimum reconstructed pt of the jet (GeV/c)"};
  Configurable<double> rJet{"rJet", 0.4, "Jet resolution parameter (R)"};
  Configurable<double> zVtx{"zVtx", 10.0, "Maximum z-vertex position"};
  Configurable<double> deltaEtaEdge{"deltaEtaEdge", 0.05, "eta gap from detector edge"};
  Configurable<bool> cfgSkimmedProcessing{"cfgSkimmedProcessing", false, "Enable processing of skimmed data"};
  Configurable<std::string> triggerName{"triggerName", "fOmega", "Software trigger name"};
  Configurable<int> centrEstimator{"centrEstimator", 1, "Select centrality estimator. Options: 0 = FT0C, 1 = FT0M. CCDB objects available only for FT0M."};
  Configurable<bool> calculateFeeddownMatrix{"calculateFeeddownMatrix", true, "Fill feeddown matrix for Lambda if MC"};
  Configurable<bool> useV0inJetRec{"useV0inJetRec", true, "Include V0s in jet reconstruction"};
  Configurable<bool> useBuilderMcMatching{"useBuilderMcMatching", true, "MC matching of V0s and cascades. true: labels of the strangeness builder; false: direct mothers of the daughter tracks (old method)"};
  Configurable<bool> doThermalToyModel{"doThermalToyModel", false, "Use the thermal toy model to embed background particles to the jet finder input list"};
  Configurable<bool> doPlotRho{"doPlotRho", false, "Plot rho distributions computed with perpendicular cone and area median method."};
  Configurable<bool> doRandomConeSys{"doRandomConeSys", false, "Study particle contribution outside jets using random cones with same pseudorapidity and phi generated in [pi/3, 2*pi/3]."};
  Configurable<bool> saveChargedParticleMB{"saveChargedParticleMB", false, "Store charged particle information to build inclusive spectra."};
  Configurable<bool> enableQA{"enableQA", false, "Enable QA plots."};

  // Event selection
  Configurable<bool> requireNoSameBunchPileup{"requireNoSameBunchPileup", true, "Require kNoSameBunchPileup selection"};
  Configurable<bool> requireGoodZvtxFT0vsPV{"requireGoodZvtxFT0vsPV", true, "Require kIsGoodZvtxFT0vsPV selection"};

  // Track analysis parameters
  struct : ConfigurableGroup {
    // std::string prefix = "configTracks"; // name in JSON
    Configurable<int> minITSnCls{"minITSnCls", 4, "Minimum number of ITS clusters"};
    Configurable<int> minNCrossedRowsTPC{"minNCrossedRowsTPC", 70, "Minimum number of TPC crossed rows"};
    Configurable<double> maxChi2TPC{"maxChi2TPC", 4.0f, "Maximum chi2 per cluster TPC"};
    Configurable<double> etaMin{"etaMin", -0.8f, "Minimum eta"};
    Configurable<double> etaMax{"etaMax", +0.8f, "Maximum eta"};
    Configurable<double> ptMinV0Proton{"ptMinV0Proton", 0.0f, "Minimum pt of protons from V0"};
    Configurable<double> ptMaxV0Proton{"ptMaxV0Proton", 100.0f, "Maximum pt of protons from V0"};
    Configurable<double> ptMinV0Pion{"ptMinV0Pion", 0.0f, "Minimum pt of pions from V0"};
    Configurable<double> ptMaxV0Pion{"ptMaxV0Pion", 100.0f, "Maximum pt of pions from V0"};
    Configurable<double> ptMinK0Pion{"ptMinK0Pion", 0.0f, "Minimum pt of pions from K0"};
    Configurable<double> ptMaxK0Pion{"ptMaxK0Pion", 100.0f, "Maximum pt of pions from K0"};
    Configurable<double> nsigmaTPCmin{"nsigmaTPCmin", -3.0f, "Minimum nsigma TPC"};
    Configurable<double> nsigmaTPCmax{"nsigmaTPCmax", +3.0f, "Maximum nsigma TPC"};
    Configurable<double> nsigmaTOFmin{"nsigmaTOFmin", -3.0f, "Minimum nsigma TOF"};
    Configurable<double> nsigmaTOFmax{"nsigmaTOFmax", +3.0f, "Maximum nsigma TOF"};
    Configurable<bool> requireITS{"requireITS", false, "Require ITS hit"};
    Configurable<bool> requireTOF{"requireTOF", false, "Require TOF hit"};
  } configTracks;

  // V0 analysis parameters
  struct : ConfigurableGroup {
    // std::string prefix = "configV0"; // name in JSON
    Configurable<double> rapidityMax{"rapidityMax", -1.0f, "Rapidity cut for V0s in minimum bias events. = -1.0 to disable it."};
    Configurable<double> minimumV0Radius{"minimumV0Radius", 1.2f, "Minimum V0 Radius (cm)"};
    // Configurable<double> maximumV0Radius{"maximumV0Radius", 40.0f, "Maximum V0 Radius (cm)"};
    Configurable<double> v0cospaMin{"v0cospaMin", 0.995f, "Minimum V0 cosine of pointing angle"};
    Configurable<double> dcaV0DaughtersMax{"dcaV0DaughtersMax", 1.0f, "Maximum DCA between V0 daughters"};
    // Configurable<bool> requireV0type{"requireV0type", true, "Require V0 type Cut"};
    // Configurable<int> v0type{"v0type", 1, "0: solely for cascades (does not pass standard V0 cuts), 1: standard 2, 3: photon-like with TPC-only use. Regular analysis should always use type 1"};
    // K0S parameters
    Configurable<double> dcaNegToPVminK0s{"dcaNegToPVminK0s", 0.1f, "Minimum DCA of negative track to primary vertex in K0S decays (cm)"};
    Configurable<double> dcaPosToPVminK0s{"dcaPosToPVminK0s", 0.1f, "Minimum DCA of positive track to primary vertex in K0S decays (cm)"};
    Configurable<bool> requireArmenterosCut{"requireArmenterosCut", true, "Require Armenteros Cut"};
    Configurable<float> paramArmenterosCut{"paramArmenterosCut", 0.2f, "Parameter Armenteros Cut (K0S only). This parameters multiplies alphaArm (Check if: qtarm >= this * |alphaArm|)"};
    Configurable<float> ctauK0s{"ctauK0s", 20.0f, "C tau K0S (cm)"};
    Configurable<bool> requireK0sMassCuts{"requireK0sMassCuts", true, "[K0S] Require mass window for K0S selection and for Lambda rejection"};
    Configurable<double> lamRejWindow{"lamRejWindow", 0.005f, "[K0S] Mass window for Lambda rejection"};
    Configurable<double> k0sMassWindow{"k0sMassWindow", 0.1f, "[K0S] Mass window for K0S selection"};
    // Lambda/anti-Lambda paramaters
    Configurable<double> dcaProtonToPVmin{"dcaProtonToPVmin", 0.05f, "Minimum DCA of proton/anti-proton track to primary vertex in Lambda/anti-Lambda decays (cm)"};
    Configurable<double> dcaPionToPVmin{"dcaPionToPVmin", 0.2f, "Minimum DCA of pion-/pion+ track to primary vertex in Lambda/anti-Lambda decays (cm)"};
    Configurable<float> ctauLambda{"ctauLambda", 30.0f, "C tau Lambda (cm)"};
    Configurable<bool> requireLambdaMassCuts{"requireLambdaMassCuts", true, "[Lambda] Require mass window for Lambda selection and for K0S rejection"};
    Configurable<double> k0sRejWindow{"k0sRejWindow", 0.010f, "[Lambda] Mass window for K0S rejection"};
    Configurable<double> lamMassWindow{"lamMassWindow", 0.1f, "[Lambda] Mass window for Lambda selection"};
  } configV0;

  // Cascade analysis parameters
  struct : ConfigurableGroup {
    // std::string prefix = "configCasc"; // name in JSON
    Configurable<float> minimumV0RadiusCasc{"minimumV0RadiusCasc", 1.5f, "Minimum V0 radius (cm) for cascade analysis"};
    Configurable<float> minimumCascRadius{"minimumCascRadius", 1.5f, "Minimum cascade radius (cm)"};
    // Configurable<float> maximumCascRadius{"maximumCascRadius", 40.0f, "Maximum cascade radius"};
    Configurable<float> dcabachtopvMin{"dcabachtopvMin", 0.07f, "Minimum DCA of bachelor to primary vertex (cm)"};
    Configurable<float> dcaV0topvMin{"dcaV0topvMin", 0.02f, "Minimum DCA of V0 to primary vertex (cm)"};
    Configurable<double> dcaV0DaughtersMaxCasc{"dcaV0DaughtersMaxCasc", 0.7f, "Maximum DCA between V0 daughters (cm) for cascade analysis"};
    Configurable<float> dcaCascDaughtersMax{"dcaCascDaughtersMax", 0.8f, "Maximum DCA between daughters (cm)"};
    Configurable<double> dcaPosToPVminV0{"dcaPosToPVminV0", 0.1f, "Minimum DCA of V0 positive track to primary vertex in cascades (cm)"};
    Configurable<double> dcaNegToPVminV0{"dcaNegToPVminV0", 0.1f, "Minimum DCA of V0 negative track to primary vertex in cascades (cm)"};
    Configurable<double> v0cospaMinCasc{"v0cospaMinCasc", 0.99f, "Minimum V0 cosine of pointing angle for cascade analysis"};
    Configurable<float> casccospaMin{"casccospaMin", 0.99f, "Minimum cascade cosine of pointing angle"};
    Configurable<float> bachBaryonCosPA{"bachBaryonCosPA", 0.9999f, "Maximum cosine of pointing angle of the bachelor-baryon pair: candidates above are rejected (Lambda contamination). Values <=0 disable this cut"};
    Configurable<float> bachBaryonDCAxyToPV{"bachBaryonDCAxyToPV", 0.04f, "Minimum DCAxy to PV of the bachelor-baryon pair (cm): candidates below are rejected (Lambda contamination). Values <=0 disable this cut"};
    Configurable<float> ctauXi{"ctauXi", 25.0f, "C tau Xi (cm). Values <=0 disable this cut"};
    Configurable<float> ctauOmega{"ctauOmega", 15.0f, "C tau Omega (cm). Values <=0 disable this cut"};
    Configurable<float> ctauLambdaCasc{"ctauLambdaCasc", 30.0f, "C tau Lambda from cascade decay (cm). Values <=0 disable this cut"};

    Configurable<float> deltaMassXi{"deltaMassXi", 0.008f, "[Omega] Mass window for Xi rejection"};
    Configurable<float> deltaMassOmega{"deltaMassOmega", 0.008f, "[Xi] Mass window for Omega rejection"};
    Configurable<float> deltaMassLambda{"deltaMassLambda", 0.005f, "[Xi, Omega] Mass window for Lambda inclusion"};
  } configCasc;

  // Axes
  ConfigurableAxis multBinning{"multBinning", {VARIABLE_WIDTH, 0, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100}, "Binning of the centrality axis"};

  struct : ConfigurableGroup {
    // std::string prefix = "longLivedOptions"; // name in JSON
    ConfigurableAxis longLivedBinsNsigma{"longLivedBinsNsigma", {200, -10.f, 10.f}, "Binning of nSigma axis"};
    ConfigurableAxis longLivedBinsPt{"longLivedBinsPt", {VARIABLE_WIDTH, -5.0, -4.8, -4.6, -4.4, -4.2, -4.0, -3.8, -3.6, -3.4, -3.2, -3.0, -2.8, -2.6, -2.4, -2.2, -2.0, -1.9, -1.8, -1.7, -1.6, -1.5, -1.4, -1.3, -1.2, -1.1, -1.0, -0.95, -0.9, -0.85, -0.8, -0.75, -0.7, -0.65, -0.6, -0.55, -0.5, -0.45, -0.4, -0.35, -0.3, -0.25, -0.2, -0.18, -0.16, -0.14, -0.12, -0.1, 0.0, 0.1, 0.12, 0.14, 0.16, 0.18, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.2, 3.4, 3.6, 3.8, 4.0, 4.2, 4.4, 4.6, 4.8, 5.0}, "Binning of the pT axis"};
    ConfigurableAxis longLivedBinsDca{"longLivedBinsDca", {VARIABLE_WIDTH, -3.0, -2.95, -2.9, -2.85, -2.8, -2.75, -2.7, -2.65, -2.6, -2.55, -2.5, -2.45, -2.4, -2.35, -2.3, -2.25, -2.2, -2.15, -2.1, -2.05, -2.0, -1.975, -1.95, -1.925, -1.9, -1.875, -1.85, -1.825, -1.8, -1.775, -1.75, -1.725, -1.7, -1.675, -1.65, -1.625, -1.6, -1.575, -1.55, -1.525, -1.5, -1.475, -1.45, -1.425, -1.4, -1.375, -1.35, -1.325, -1.3, -1.275, -1.25, -1.225, -1.2, -1.175, -1.15, -1.125, -1.1, -1.075, -1.05, -1.025, -1.0, -0.99, -0.98, -0.97, -0.96, -0.95, -0.94, -0.93, -0.92, -0.91, -0.9, -0.89, -0.88, -0.87, -0.86, -0.85, -0.84, -0.83, -0.82, -0.81, -0.8, -0.79, -0.78, -0.77, -0.76, -0.75, -0.74, -0.73, -0.72, -0.71, -0.7, -0.69, -0.68, -0.67, -0.66, -0.65, -0.64, -0.63, -0.62, -0.61, -0.6, -0.59, -0.58, -0.57, -0.56, -0.55, -0.54, -0.53, -0.52, -0.51, -0.5, -0.49, -0.48, -0.47, -0.46, -0.45, -0.44, -0.43, -0.42, -0.41, -0.4, -0.396, -0.392, -0.388, -0.384, -0.38, -0.376, -0.372, -0.368, -0.364, -0.36, -0.356, -0.352, -0.348, -0.344, -0.34, -0.336, -0.332, -0.328, -0.324, -0.32, -0.316, -0.312, -0.308, -0.304, -0.3, -0.296, -0.292, -0.288, -0.284, -0.28, -0.276, -0.272, -0.268, -0.264, -0.26, -0.256, -0.252, -0.248, -0.244, -0.24, -0.236, -0.232, -0.228, -0.224, -0.22, -0.216, -0.212, -0.208, -0.204, -0.2, -0.198, -0.196, -0.194, -0.192, -0.19, -0.188, -0.186, -0.184, -0.182, -0.18, -0.178, -0.176, -0.174, -0.172, -0.17, -0.168, -0.166, -0.164, -0.162, -0.16, -0.158, -0.156, -0.154, -0.152, -0.15, -0.148, -0.146, -0.144, -0.142, -0.14, -0.138, -0.136, -0.134, -0.132, -0.13, -0.128, -0.126, -0.124, -0.122, -0.12, -0.118, -0.116, -0.114, -0.112, -0.11, -0.108, -0.106, -0.104, -0.102, -0.1, -0.099, -0.098, -0.097, -0.096, -0.095, -0.094, -0.093, -0.092, -0.091, -0.09, -0.089, -0.088, -0.087, -0.086, -0.085, -0.084, -0.083, -0.082, -0.081, -0.08, -0.079, -0.078, -0.077, -0.076, -0.075, -0.074, -0.073, -0.072, -0.071, -0.07, -0.069, -0.068, -0.067, -0.066, -0.065, -0.064, -0.063, -0.062, -0.061, -0.06, -0.059, -0.058, -0.057, -0.056, -0.055, -0.054, -0.053, -0.052, -0.051, -0.05, -0.049, -0.048, -0.047, -0.046, -0.045, -0.044, -0.043, -0.042, -0.041, -0.04, -0.039, -0.038, -0.037, -0.036, -0.035, -0.034, -0.033, -0.032, -0.031, -0.03, -0.029, -0.028, -0.027, -0.026, -0.025, -0.024, -0.023, -0.022, -0.021, -0.02, -0.019, -0.018, -0.017, -0.016, -0.015, -0.014, -0.013, -0.012, -0.011, -0.01, -0.009, -0.008, -0.007, -0.006, -0.005, -0.004, -0.003, -0.002, -0.001, -0.0, 0.001, 0.002, 0.003, 0.004, 0.005, 0.006, 0.007, 0.008, 0.009, 0.01, 0.011, 0.012, 0.013, 0.014, 0.015, 0.016, 0.017, 0.018, 0.019, 0.02, 0.021, 0.022, 0.023, 0.024, 0.025, 0.026, 0.027, 0.028, 0.029, 0.03, 0.031, 0.032, 0.033, 0.034, 0.035, 0.036, 0.037, 0.038, 0.039, 0.04, 0.041, 0.042, 0.043, 0.044, 0.045, 0.046, 0.047, 0.048, 0.049, 0.05, 0.051, 0.052, 0.053, 0.054, 0.055, 0.056, 0.057, 0.058, 0.059, 0.06, 0.061, 0.062, 0.063, 0.064, 0.065, 0.066, 0.067, 0.068, 0.069, 0.07, 0.071, 0.072, 0.073, 0.074, 0.075, 0.076, 0.077, 0.078, 0.079, 0.08, 0.081, 0.082, 0.083, 0.084, 0.085, 0.086, 0.087, 0.088, 0.089, 0.09, 0.091, 0.092, 0.093, 0.094, 0.095, 0.096, 0.097, 0.098, 0.099, 0.1, 0.102, 0.104, 0.106, 0.108, 0.11, 0.112, 0.114, 0.116, 0.118, 0.12, 0.122, 0.124, 0.126, 0.128, 0.13, 0.132, 0.134, 0.136, 0.138, 0.14, 0.142, 0.144, 0.146, 0.148, 0.15, 0.152, 0.154, 0.156, 0.158, 0.16, 0.162, 0.164, 0.166, 0.168, 0.17, 0.172, 0.174, 0.176, 0.178, 0.18, 0.182, 0.184, 0.186, 0.188, 0.19, 0.192, 0.194, 0.196, 0.198, 0.2, 0.204, 0.208, 0.212, 0.216, 0.22, 0.224, 0.228, 0.232, 0.236, 0.24, 0.244, 0.248, 0.252, 0.256, 0.26, 0.264, 0.268, 0.272, 0.276, 0.28, 0.284, 0.288, 0.292, 0.296, 0.3, 0.304, 0.308, 0.312, 0.316, 0.32, 0.324, 0.328, 0.332, 0.336, 0.34, 0.344, 0.348, 0.352, 0.356, 0.36, 0.364, 0.368, 0.372, 0.376, 0.38, 0.384, 0.388, 0.392, 0.396, 0.4, 0.41, 0.42, 0.43, 0.44, 0.45, 0.46, 0.47, 0.48, 0.49, 0.5, 0.51, 0.52, 0.53, 0.54, 0.55, 0.56, 0.57, 0.58, 0.59, 0.6, 0.61, 0.62, 0.63, 0.64, 0.65, 0.66, 0.67, 0.68, 0.69, 0.7, 0.71, 0.72, 0.73, 0.74, 0.75, 0.76, 0.77, 0.78, 0.79, 0.8, 0.81, 0.82, 0.83, 0.84, 0.85, 0.86, 0.87, 0.88, 0.89, 0.9, 0.91, 0.92, 0.93, 0.94, 0.95, 0.96, 0.97, 0.98, 0.99, 1.0, 1.025, 1.05, 1.075, 1.1, 1.125, 1.15, 1.175, 1.2, 1.225, 1.25, 1.275, 1.3, 1.325, 1.35, 1.375, 1.4, 1.425, 1.45, 1.475, 1.5, 1.525, 1.55, 1.575, 1.6, 1.625, 1.65, 1.675, 1.7, 1.725, 1.75, 1.775, 1.8, 1.825, 1.85, 1.875, 1.9, 1.925, 1.95, 1.975, 2.0, 2.05, 2.1, 2.15, 2.2, 2.25, 2.3, 2.35, 2.4, 2.45, 2.5, 2.55, 2.6, 2.65, 2.7, 2.75, 2.8, 2.85, 2.9, 2.95, 3.0}, "Binning of DCA xy and z axis"};
  } longLivedOptions;

  // Instantiate utility class for jet background subtraction
  JetBkgSubUtils backgroundSub;

  // Initialize CCDB access and histogram registry for Zorro processing
  void initCCDB(aod::BCsWithTimestamps::iterator const& bc)
  {
    if (cfgSkimmedProcessing) {
      zorro.initCCDB(ccdb.service, bc.runNumber(), bc.timestamp(), triggerName.value);
      zorro.populateHistRegistry(registryData, bc.runNumber());
    }
  }

  void init(InitContext const&)
  {
    if (cfgSkimmedProcessing) {
      zorroSummary.setObject(zorro.getZorroSummary());
    }

    // Define binning and axis specifications for multiplicity, eta, pT, PID, and invariant mass histograms
    std::string multAxTitle;
    if (centrEstimator == 0) {
      multAxTitle = "FT0C percentile";
      LOG(warning) << "FT0C ccdb object not available yet." << endl;
    } else if (centrEstimator == 1) {
      multAxTitle = "FT0M percentile";
    } else {
      LOG(fatal) << "Centrality estimator " << centrEstimator << " not available. Exit." << endl;
    }
    AxisSpec multAxis = {multBinning, multAxTitle};

    const AxisSpec ptAxis{500, 0.0, 50.0, "#it{p}_{T} (GeV/#it{c})"};
    const AxisSpec ptJetAxis{100, 0.0, 100.0, "#it{p}_{T,jet} (GeV/#it{c})"};
    const AxisSpec ptJetRecoAxisUnfold{200, 0.0, 200.0, "#it{p}_{T,jet}^{rec} (GeV/#it{c})"};
    const AxisSpec ptJetGenAxisUnfold{200, 0.0, 200.0, "#it{p}_{T,jet}^{gen} (GeV/#it{c})"};
    const AxisSpec ptChargedAxis{10000, 0.0, 100.0, "#it{p}_{T} (GeV/#it{c})"};
    const AxisSpec numJets{21, -0.5, 20.5, "Number of jets per collision"};
    const AxisSpec invMassK0sAxis{200, 0.44, 0.56, "m_{#pi#pi} (GeV/#it{c}^{2})"};
    const AxisSpec invMassLambdaAxis{200, 1.09, 1.14, "m_{p#pi} (GeV/#it{c}^{2})"};
    const AxisSpec invMassXiAxis{200, 1.28, 1.36, "m_{p#pi#pi} (GeV/#it{c}^{2})"};
    const AxisSpec invMassOmegaAxis{200, 1.63, 1.71, "m_{p#piK} (GeV/#it{c}^{2})"};
    const AxisSpec ptAxisLongLived{longLivedOptions.longLivedBinsPt, "#it{p}_{T} (GeV/#it{c})"};
    const AxisSpec nsigmaTOFAxis{longLivedOptions.longLivedBinsNsigma, "n#sigma_{TOF}"};
    const AxisSpec nsigmaTPCAxis{longLivedOptions.longLivedBinsNsigma, "n#sigma_{TPC}"};
    const AxisSpec dcaAxis{longLivedOptions.longLivedBinsDca, "DCA_{xy} (cm)"};
    const AxisSpec alphaArmAxis{1000, -1.0f, 1.0f, "#alpha^{arm}"};
    const AxisSpec qtarmAxis{1000, 0.0f, 0.30f, "q_{T}^{arm}"};
    const AxisSpec numBkgParticles{500, 0.0, 500.0, "Number of particles"};
    const AxisSpec deltaPtAxis{2400, -60.0, 60.0, "#delta #it{p}_{T} (GeV/#it{c})"};
    const AxisSpec rhoAxis{100, 0.0, 50.0, "#it{#rho} (GeV/#it{c})"};

    // Join enum ParticleOfInterest and the configurable vector particlesOfInterest in a map particleOfInterestDict
    const std::vector<int>& particleOnOff = particleOfInterest;
    bool atLeastOneParticle = false;
    for (size_t i = 0; i < particleOfInterestKeys.size(); i++) {
      ParticleOfInterest p = particleOfInterestKeys[i];
      particleOfInterestDict[p] = particleOnOff.at(i);
      if (particleOnOff[i] > 0) {
        atLeastOneParticle = true;
        LOG(info) << "Selecting particle " << p << endl;
      }
    }

    if (!atLeastOneParticle) {
      LOG(fatal) << "No particles selected. Select at least one particle." << endl;
    }

    // --- Distribution for the thermal toy model
    fTsallisToy = new TF1("fTsallisToy", LevyTsallis_Func, 0.0, 50.0, 4);
    fTsallisToy->SetParNames("mass", "n", "C", "norm");
    fTsallisToy->SetNpx(1000);
    // ---

    // Histograms for checks
    if (enableQA && doprocessData) {
      // registryQA.add("V0_type", "V0_type", HistType::kTH1F, {{10, -0.5, 9.5, "V0 type"}});
      const AxisSpec ctauXiAxis{500, 0.0, 100.0, "c#tau_{#Xi} (cm)"};
      const AxisSpec ctauOmegaAxis{500, 0.0, 100.0, "c#tau_{#Omega} (cm)"};
      registryQA.add("Xi_ctau_jet", "Xi_ctau_jet", HistType::kTH2F, {ctauXiAxis, invMassXiAxis});
      registryQA.add("Xi_ctau_ue", "Xi_ctau_ue", HistType::kTH2F, {ctauXiAxis, invMassXiAxis});
      registryQA.add("Omega_ctau_jet", "Omega_ctau_jet", HistType::kTH2F, {ctauOmegaAxis, invMassOmegaAxis});
      registryQA.add("Omega_ctau_ue", "Omega_ctau_ue", HistType::kTH2F, {ctauOmegaAxis, invMassOmegaAxis});
    }

    // Histograms for real data
    if (doprocessData) {

      // Event counters
      registryData.add("number_of_events_data", "number of events in data", HistType::kTH1D, {{20, 0, 20, "Event Cuts"}});
      registryData.add("number_of_events_vsmultiplicity", "number of events in data vs multiplicity", HistType::kTH1D, {{101, 0, 101, "Multiplicity percentile"}});

      // For MB
      // registryData.add("number_of_events_vsmultiplicity_MB", "number of events in data vs multiplicity (MB)", HistType::kTH1D, {{101, 0, 101, "Multiplicity percentile"}});

      registryData.get<TH1>(HIST("number_of_events_data"))->GetXaxis()->SetBinLabel(1, "All collisions");
      registryData.get<TH1>(HIST("number_of_events_data"))->GetXaxis()->SetBinLabel(2, "Zorro selection");
      registryData.get<TH1>(HIST("number_of_events_data"))->GetXaxis()->SetBinLabel(3, "sel8");
      registryData.get<TH1>(HIST("number_of_events_data"))->GetXaxis()->SetBinLabel(4, "posZ cut");
      registryData.get<TH1>(HIST("number_of_events_data"))->GetXaxis()->SetBinLabel(5, "kNoSameBunchPileup");
      registryData.get<TH1>(HIST("number_of_events_data"))->GetXaxis()->SetBinLabel(6, "kIsGoodZvtxFT0vsPV");
      registryData.get<TH1>(HIST("number_of_events_data"))->GetXaxis()->SetBinLabel(7, "No empty events");
      registryData.get<TH1>(HIST("number_of_events_data"))->GetXaxis()->SetBinLabel(8, "At least one jet");

      // Jet counters
      registryData.add("n_jets_vs_mult_pT", "n_jets_vs_mult_pT", HistType::kTH2F, {multAxis, ptJetAxis});
      registryData.add("n_jets_vs_mult", "n_jets_vs_mult", HistType::kTH2F, {multAxis, numJets});

      // Delta pT distribution
      registryData.add("h2_centrality_deltaPt_RandomCone", "h2_centrality_deltaPt_RandomCone", HistType::kTH2F, {multAxis, deltaPtAxis});
      registryData.add("h2_centrality_rhoPerp", "h2_centrality_rhoPerp", HistType::kTH2F, {multAxis, rhoAxis});

      if (doPlotRho) {
        registryData.add("rho_perp", "rho_perp", HistType::kTH2F, {multAxis, rhoAxis});
        registryData.add("rho_median", "rho_median", HistType::kTH2F, {multAxis, rhoAxis});
      }
      // Armenteros-Podolanski plot
      // registryQA.add("ArmenterosPreSel_DATA", "ArmenterosPreSel_DATA", HistType::kTH2F, {alphaArmAxis, qtarmAxis});

      // Histograms for analysis of strange hadrons
      if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
        registryData.add("Lambda_in_jet", "Lambda_in_jet", HistType::kTH3F, {multAxis, ptAxis, invMassLambdaAxis});
        registryData.add("AntiLambda_in_jet", "AntiLambda_in_jet", HistType::kTH3F, {multAxis, ptAxis, invMassLambdaAxis});
        registryData.add("Lambda_in_ue", "Lambda_in_ue", HistType::kTH3F, {multAxis, ptAxis, invMassLambdaAxis});
        registryData.add("AntiLambda_in_ue", "AntiLambda_in_ue", HistType::kTH3F, {multAxis, ptAxis, invMassLambdaAxis});
        registryData.add("K0s_in_jet", "K0s_in_jet", HistType::kTH3F, {multAxis, ptAxis, invMassK0sAxis});
        registryData.add("K0s_in_ue", "K0s_in_ue", HistType::kTH3F, {multAxis, ptAxis, invMassK0sAxis});
        if (doRandomConeSys) {
          registryData.add("Lambda_in_rc", "Lambda_in_rc", HistType::kTH3F, {multAxis, ptAxis, invMassLambdaAxis});
          registryData.add("AntiLambda_in_rc", "AntiLambda_in_rc", HistType::kTH3F, {multAxis, ptAxis, invMassLambdaAxis});
          registryData.add("K0s_in_rc", "K0s_in_rc", HistType::kTH3F, {multAxis, ptAxis, invMassK0sAxis});
        }
      }
      if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
        registryData.add("XiPos_in_jet", "XiPos_in_jet", HistType::kTH3F, {multAxis, ptAxis, invMassXiAxis});
        registryData.add("XiPos_in_ue", "XiPos_in_ue", HistType::kTH3F, {multAxis, ptAxis, invMassXiAxis});
        registryData.add("XiNeg_in_jet", "XiNeg_in_jet", HistType::kTH3F, {multAxis, ptAxis, invMassXiAxis});
        registryData.add("XiNeg_in_ue", "XiNeg_in_ue", HistType::kTH3F, {multAxis, ptAxis, invMassXiAxis});
        registryData.add("OmegaPos_in_jet", "OmegaPos_in_jet", HistType::kTH3F, {multAxis, ptAxis, invMassOmegaAxis});
        registryData.add("OmegaPos_in_ue", "OmegaPos_in_ue", HistType::kTH3F, {multAxis, ptAxis, invMassOmegaAxis});
        registryData.add("OmegaNeg_in_jet", "OmegaNeg_in_jet", HistType::kTH3F, {multAxis, ptAxis, invMassOmegaAxis});
        registryData.add("OmegaNeg_in_ue", "OmegaNeg_in_ue", HistType::kTH3F, {multAxis, ptAxis, invMassOmegaAxis});
        if (doRandomConeSys) {
          registryData.add("XiPos_in_rc", "XiPos_in_rc", HistType::kTH3F, {multAxis, ptAxis, invMassXiAxis});
          registryData.add("XiNeg_in_rc", "XiNeg_in_rc", HistType::kTH3F, {multAxis, ptAxis, invMassXiAxis});
          registryData.add("OmegaPos_in_rc", "OmegaPos_in_rc", HistType::kTH3F, {multAxis, ptAxis, invMassOmegaAxis});
          registryData.add("OmegaNeg_in_rc", "OmegaNeg_in_rc", HistType::kTH3F, {multAxis, ptAxis, invMassOmegaAxis});
        }
      }
      if (particleOfInterestDict[ParticleOfInterest::kPions]) {
        registryData.add("Pion_in_jet", "Pion_in_jet", HistType::kTHnSparseF, {multAxis, ptAxisLongLived, nsigmaTPCAxis, nsigmaTOFAxis, dcaAxis});
        registryData.add("Pion_in_ue", "Pion_in_ue", HistType::kTHnSparseF, {multAxis, ptAxisLongLived, nsigmaTPCAxis, nsigmaTOFAxis, dcaAxis});
      }
      if (particleOfInterestDict[ParticleOfInterest::kKaons]) {
        registryData.add("Kaon_in_jet", "Kaon_in_jet", HistType::kTHnSparseF, {multAxis, ptAxisLongLived, nsigmaTPCAxis, nsigmaTOFAxis, dcaAxis});
        registryData.add("Kaon_in_ue", "Kaon_in_ue", HistType::kTHnSparseF, {multAxis, ptAxisLongLived, nsigmaTPCAxis, nsigmaTOFAxis, dcaAxis});
      }
      if (particleOfInterestDict[ParticleOfInterest::kProtons]) {
        registryData.add("Proton_in_jet", "Proton_in_jet", HistType::kTHnSparseF, {multAxis, ptAxisLongLived, nsigmaTPCAxis, nsigmaTOFAxis, dcaAxis});
        registryData.add("Proton_in_ue", "Proton_in_ue", HistType::kTHnSparseF, {multAxis, ptAxisLongLived, nsigmaTPCAxis, nsigmaTOFAxis, dcaAxis});
      }
    }

    // Histograms for mc generated
    if (doprocessMCgenerated || doprocessMCmodels) {
      if (doprocessMCgenerated && doprocessMCmodels) {
        LOG(fatal) << "processMCgenerated and processMCmodels cannot be selected at the same time. Exit." << endl;
      }

      // Event counter
      registryMC.add("number_of_events_mc_gen", "number of gen events in mc", HistType::kTH1D, {{10, 0, 10, "Event Cuts"}});

      registryMC.get<TH1>(HIST("number_of_events_mc_gen"))->GetXaxis()->SetBinLabel(1, "All collisions");
      registryMC.get<TH1>(HIST("number_of_events_mc_gen"))->GetXaxis()->SetBinLabel(2, "posZ cut");
      registryMC.get<TH1>(HIST("number_of_events_mc_gen"))->GetXaxis()->SetBinLabel(3, "No empty events");
      registryMC.get<TH1>(HIST("number_of_events_mc_gen"))->GetXaxis()->SetBinLabel(4, "jet pT cut");

      // Add histogram to store multiplicity of the event
      registryMC.add("number_of_events_vsmultiplicity_gen", "number of events vs multiplicity", HistType::kTH1D, {{101, 0, 101, "Multiplicity percentile"}});
      registryMC.add("number_of_events_vsmultiplicity_gen_w_reco", "number of events vs multiplicity (gen with reco)", HistType::kTH1D, {{101, 0, 101, "Multiplicity percentile"}});

      // For MB
      registryMC.add("number_of_events_vsmultiplicity_gen_MB", "number of events vs multiplicity (MB)", HistType::kTH1D, {{101, 0, 101, "Multiplicity percentile"}});
      registryMC.add("number_of_events_vsmultiplicity_gen_w_reco_MB", "number of events vs multiplicity (MB gen with reco)", HistType::kTH1D, {{101, 0, 101, "Multiplicity percentile"}});

      // Jet counters
      registryMC.add("n_jets_vs_mult_pT_mc_gen", "n_jets_vs_mult_pT_mc_gen", HistType::kTH2F, {multAxis, ptJetAxis});
      registryMC.add("n_jets_vs_mult_mc_gen", "n_jets_vs_mult_mc_gen", HistType::kTH2F, {multAxis, numJets});

      if (doThermalToyModel) {
        registryMC.add("thermalToy_pT_gen", "thermalToy_pT_gen", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("thermalToy_nBkg_gen", "thermalToy_nBkg_gen", HistType::kTH2F, {multAxis, numBkgParticles});
      }

      registryMC.add("h2_centrality_deltaPt_RandomCone_gen", "h2_centrality_deltaPt_RandomCone_gen", HistType::kTH2F, {multAxis, deltaPtAxis});
      registryMC.add("h2_centrality_rhoPerp_gen", "h2_centrality_rhoPerp_gen", HistType::kTH2F, {multAxis, rhoAxis});

      // Histograms for analysis
      if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
        registryMC.add("K0s_generated_jet", "K0s_generated_jet", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("K0s_generated_ue", "K0s_generated_ue", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("Lambda_generated_jet", "Lambda_generated_jet", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("Lambda_generated_ue", "Lambda_generated_ue", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("AntiLambda_generated_jet", "AntiLambda_generated_jet", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("AntiLambda_generated_ue", "AntiLambda_generated_ue", HistType::kTH2F, {multAxis, ptAxis});
        if (doRandomConeSys) {
          registryMC.add("Lambda_generated_rc", "Lambda_generated_rc", HistType::kTH2F, {multAxis, ptAxis});
          registryMC.add("AntiLambda_generated_rc", "AntiLambda_generated_rc", HistType::kTH2F, {multAxis, ptAxis});
          registryMC.add("K0s_generated_rc", "K0s_generated_rc", HistType::kTH2F, {multAxis, ptAxis});
        }

        // --- Histograms for the full event (without jets)
        registryMC.add("K0s_generated_MB", "K0s_generated_MB", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("Lambda_generated_MB", "Lambda_generated_MB", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("AntiLambda_generated_MB", "AntiLambda_generated_MB", HistType::kTH2F, {multAxis, ptAxis});

        // In generated events with at least one reco collision
        registryMC.add("K0s_generated_w_reco_MB", "K0s_generated_w_reco_MB", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("Lambda_generated_w_reco_MB", "Lambda_generated_w_reco_MB", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("AntiLambda_generated_w_reco_MB", "AntiLambda_generated_w_reco_MB", HistType::kTH2F, {multAxis, ptAxis});
        // -----
      }

      if (particleOfInterestDict[ParticleOfInterest::kCascades] || calculateFeeddownMatrix) {
        registryMC.add("XiPos_generated_MB", "XiPos_generated_MB", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("XiNeg_generated_MB", "XiNeg_generated_MB", HistType::kTH2F, {multAxis, ptAxis});
      }
      if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
        registryMC.add("XiPos_generated_jet", "XiPos_generated_jet", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("XiPos_generated_ue", "XiPos_generated_ue", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("XiNeg_generated_jet", "XiNeg_generated_jet", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("XiNeg_generated_ue", "XiNeg_generated_ue", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("OmegaPos_generated_jet", "OmegaPos_generated_jet", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("OmegaPos_generated_ue", "OmegaPos_generated_ue", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("OmegaNeg_generated_jet", "OmegaNeg_generated_jet", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("OmegaNeg_generated_ue", "OmegaNeg_generated_ue", HistType::kTH2F, {multAxis, ptAxis});
        if (doRandomConeSys) {
          registryMC.add("XiPos_generated_rc", "XiPos_generated_rc", HistType::kTH2F, {multAxis, ptAxis});
          registryMC.add("XiNeg_generated_rc", "XiNeg_generated_rc", HistType::kTH2F, {multAxis, ptAxis});
          registryMC.add("OmegaPos_generated_rc", "OmegaPos_generated_rc", HistType::kTH2F, {multAxis, ptAxis});
          registryMC.add("OmegaNeg_generated_rc", "OmegaNeg_generated_rc", HistType::kTH2F, {multAxis, ptAxis});
        }

        // Histograms for the full event (without jets)
        registryMC.add("OmegaPos_generated_MB", "OmegaPos_generated_MB", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("OmegaNeg_generated_MB", "OmegaNeg_generated_MB", HistType::kTH2F, {multAxis, ptAxis});

        // In generated events with at least one reco collision
        registryMC.add("XiPos_generated_w_reco_MB", "XiPos_generated_w_reco_MB", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("XiNeg_generated_w_reco_MB", "XiNeg_generated_w_reco_MB", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("OmegaPos_generated_w_reco_MB", "OmegaPos_generated_w_reco_MB", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("OmegaNeg_generated_w_reco_MB", "OmegaNeg_generated_w_reco_MB", HistType::kTH2F, {multAxis, ptAxis});
      }

      if (particleOfInterestDict[ParticleOfInterest::kPions]) {
        registryMC.add("PionPos_generated_jet", "PionPos_generated_jet", HistType::kTH2F, {multAxis, ptAxisLongLived});
        registryMC.add("PionNeg_generated_jet", "PionNeg_generated_jet", HistType::kTH2F, {multAxis, ptAxisLongLived});
        registryMC.add("PionPos_generated_ue", "PionPos_generated_ue", HistType::kTH2F, {multAxis, ptAxisLongLived});
        registryMC.add("PionNeg_generated_ue", "PionNeg_generated_ue", HistType::kTH2F, {multAxis, ptAxisLongLived});

        // Histograms for the full event (without jets)
        registryMC.add("PionPos_generated_MB", "PionPos_generated_MB", HistType::kTH2F, {multAxis, ptAxisLongLived});
        registryMC.add("PionNeg_generated_MB", "PionNeg_generated_MB", HistType::kTH2F, {multAxis, ptAxisLongLived});
      }
      if (particleOfInterestDict[ParticleOfInterest::kKaons]) {
        registryMC.add("KaonPos_generated_jet", "KaonPos_generated_jet", HistType::kTH2F, {multAxis, ptAxisLongLived});
        registryMC.add("KaonNeg_generated_jet", "KaonNeg_generated_jet", HistType::kTH2F, {multAxis, ptAxisLongLived});
        registryMC.add("KaonPos_generated_ue", "KaonPos_generated_ue", HistType::kTH2F, {multAxis, ptAxisLongLived});
        registryMC.add("KaonNeg_generated_ue", "KaonNeg_generated_ue", HistType::kTH2F, {multAxis, ptAxisLongLived});

        // Histograms for the full event (without jets)
        registryMC.add("KaonPos_generated_MB", "KaonPos_generated_MB", HistType::kTH2F, {multAxis, ptAxisLongLived});
        registryMC.add("KaonNeg_generated_MB", "KaonNeg_generated_MB", HistType::kTH2F, {multAxis, ptAxisLongLived});
      }
      if (particleOfInterestDict[ParticleOfInterest::kProtons]) {
        registryMC.add("ProtonPos_generated_jet", "ProtonPos_generated_jet", HistType::kTH2F, {multAxis, ptAxisLongLived});
        registryMC.add("ProtonNeg_generated_jet", "ProtonNeg_generated_jet", HistType::kTH2F, {multAxis, ptAxisLongLived});
        registryMC.add("ProtonPos_generated_ue", "ProtonPos_generated_ue", HistType::kTH2F, {multAxis, ptAxisLongLived});
        registryMC.add("ProtonNeg_generated_ue", "ProtonNeg_generated_ue", HistType::kTH2F, {multAxis, ptAxisLongLived});

        // Histograms for the full event (without jets)
        registryMC.add("ProtonPos_generated_MB", "ProtonPos_generated_MB", HistType::kTH2F, {multAxis, ptAxisLongLived});
        registryMC.add("ProtonNeg_generated_MB", "ProtonNeg_generated_MB", HistType::kTH2F, {multAxis, ptAxisLongLived});
      }
    }

    // Histograms for mc reconstructed
    if (doprocessMCreconstructed) {

      // Event counter
      registryMC.add("number_of_events_mc_rec", "number of rec events in mc", HistType::kTH1D, {{10, 0, 10, "Event Cuts"}});

      registryMC.get<TH1>(HIST("number_of_events_mc_rec"))->GetXaxis()->SetBinLabel(1, "All collisions");
      registryMC.get<TH1>(HIST("number_of_events_mc_rec"))->GetXaxis()->SetBinLabel(2, "sel8");
      registryMC.get<TH1>(HIST("number_of_events_mc_rec"))->GetXaxis()->SetBinLabel(3, "posZ cut");
      registryMC.get<TH1>(HIST("number_of_events_mc_rec"))->GetXaxis()->SetBinLabel(4, "kNoSameBunchPileup");
      registryMC.get<TH1>(HIST("number_of_events_mc_rec"))->GetXaxis()->SetBinLabel(5, "kIsGoodZvtxFT0vsPV");
      registryMC.get<TH1>(HIST("number_of_events_mc_rec"))->GetXaxis()->SetBinLabel(6, "No empty events");
      registryMC.get<TH1>(HIST("number_of_events_mc_rec"))->GetXaxis()->SetBinLabel(7, "At least one jet");

      // Add histogram to store multiplicity of the event
      registryMC.add("number_of_events_vsmultiplicity_rec", "number of events vs multiplicity", HistType::kTH1D, {{101, 0, 101, "Multiplicity percentile"}});

      // For MB events
      registryMC.add("number_of_events_vsmultiplicity_rec_MB", "number of events vs multiplicity (MB)", HistType::kTH1D, {{101, 0, 101, "Multiplicity percentile"}});

      // Jet counters
      registryMC.add("n_jets_vs_mult_pT_mc_rec", "n_jets_vs_mult_pT_mc_rec", HistType::kTH2F, {multAxis, ptJetAxis});
      registryMC.add("n_jets_vs_mult_mc_rec", "n_jets_vs_mult_mc_rec", HistType::kTH2F, {multAxis, numJets});

      if (doThermalToyModel) {
        registryMC.add("thermalToy_pT_rec", "thermalToy_pT_rec", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("thermalToy_nBkg_rec", "thermalToy_nBkg_rec", HistType::kTH2F, {multAxis, numBkgParticles});
        registryMC.add("chargedBkg_toy_rec_jet", "chargedBkg_toy_rec_jet", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("chargedBkg_toy_rec_ue", "chargedBkg_toy_rec_ue", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("charged_embedJets_rec_jet", "charged_embedJets_rec_jet", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("charged_embedJets_rec_ue", "charged_embedJets_rec_ue", HistType::kTH2F, {multAxis, ptAxis});
      }

      registryMC.add("h2_centrality_deltaPt_RandomCone_rec", "h2_centrality_deltaPt_RandomCone_rec", HistType::kTH2F, {multAxis, deltaPtAxis});
      registryMC.add("h2_centrality_rhoPerp_rec", "h2_centrality_rhoPerp_rec", HistType::kTH2F, {multAxis, rhoAxis});

      // Armenteros-Podolanski plot
      // registryQA.add("ArmenterosPreSel_REC", "ArmenterosPreSel_REC", HistType::kTH2F, {alphaArmAxis, qtarmAxis});

      // Histograms for analysis
      if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
        registryMC.add("K0s_reconstructed_jet", "K0s_reconstructed_jet", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("K0s_reconstructed_ue", "K0s_reconstructed_ue", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("Lambda_reconstructed_jet", "Lambda_reconstructed_jet", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("Lambda_reconstructed_ue", "Lambda_reconstructed_ue", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("AntiLambda_reconstructed_jet", "AntiLambda_reconstructed_jet", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("AntiLambda_reconstructed_ue", "AntiLambda_reconstructed_ue", HistType::kTH2F, {multAxis, ptAxis});
        if (doRandomConeSys) {
          registryMC.add("Lambda_reconstructed_rc", "Lambda_reconstructed_rc", HistType::kTH2F, {multAxis, ptAxis});
          registryMC.add("AntiLambda_reconstructed_rc", "AntiLambda_reconstructed_rc", HistType::kTH2F, {multAxis, ptAxis});
          registryMC.add("K0s_reconstructed_rc", "K0s_reconstructed_rc", HistType::kTH2F, {multAxis, ptAxis});
        }

        // Histograms for secondary hadrons
        registryMC.add("K0s_reconstructed_jet_incl", "K0s_reconstructed_jet_incl", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("K0s_reconstructed_ue_incl", "K0s_reconstructed_ue_incl", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("Lambda_reconstructed_jet_incl", "Lambda_reconstructed_jet_incl", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("Lambda_reconstructed_ue_incl", "Lambda_reconstructed_ue_incl", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("AntiLambda_reconstructed_jet_incl", "AntiLambda_reconstructed_jet_incl", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("AntiLambda_reconstructed_ue_incl", "AntiLambda_reconstructed_ue_incl", HistType::kTH2F, {multAxis, ptAxis});
        if (doRandomConeSys) {
          registryMC.add("Lambda_reconstructed_rc_incl", "Lambda_reconstructed_rc_incl", HistType::kTH2F, {multAxis, ptAxis});
          registryMC.add("AntiLambda_reconstructed_rc_incl", "AntiLambda_reconstructed_rc_incl", HistType::kTH2F, {multAxis, ptAxis});
          registryMC.add("K0s_reconstructed_rc_incl", "K0s_reconstructed_rc_incl", HistType::kTH2F, {multAxis, ptAxis});
        }

        // Histograms for generated particles in reconstructed events
        registryMC.add("K0s_gen_recoEvent_jet", "K0s_gen_recoEvent_jet", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("K0s_gen_recoEvent_ue", "K0s_gen_recoEvent_ue", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("Lambda_gen_recoEvent_jet", "Lambda_gen_recoEvent_jet", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("Lambda_gen_recoEvent_ue", "Lambda_gen_recoEvent_ue", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("AntiLambda_gen_recoEvent_jet", "AntiLambda_gen_recoEvent_jet", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("AntiLambda_gen_recoEvent_ue", "AntiLambda_gen_recoEvent_ue", HistType::kTH2F, {multAxis, ptAxis});
        if (doRandomConeSys) {
          registryMC.add("Lambda_gen_recoEvent_rc", "Lambda_gen_recoEvent_rc", HistType::kTH2F, {multAxis, ptAxis});
          registryMC.add("AntiLambda_gen_recoEvent_rc", "AntiLambda_gen_recoEvent_rc", HistType::kTH2F, {multAxis, ptAxis});
          registryMC.add("K0s_gen_recoEvent_rc", "K0s_gen_recoEvent_rc", HistType::kTH2F, {multAxis, ptAxis});
        }

        // --- Histograms for the full event (without jets)
        registryMC.add("K0s_reconstructed_MB", "K0s_reconstructed_MB", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("Lambda_reconstructed_MB", "Lambda_reconstructed_MB", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("AntiLambda_reconstructed_MB", "AntiLambda_reconstructed_MB", HistType::kTH2F, {multAxis, ptAxis});

        registryMC.add("K0s_reconstructed_MB_incl", "K0s_reconstructed_MB_incl", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("Lambda_reconstructed_MB_incl", "Lambda_reconstructed_MB_incl", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("AntiLambda_reconstructed_MB_incl", "AntiLambda_reconstructed_MB_incl", HistType::kTH2F, {multAxis, ptAxis});

        registryMC.add("K0s_gen_recoEvent_MB", "K0s_gen_recoEvent__MB", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("Lambda_gen_recoEvent_MB", "Lambda_gen_recoEvent_MB", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("AntiLambda_gen_recoEvent_MB", "AntiLambda_gen_recoEvent_MB", HistType::kTH2F, {multAxis, ptAxis});
        // ---
      }
      if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
        registryMC.add("XiPos_reconstructed_jet", "XiPos_reconstructed_jet", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("XiPos_reconstructed_ue", "XiPos_reconstructed_ue", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("XiNeg_reconstructed_jet", "XiNeg_reconstructed_jet", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("XiNeg_reconstructed_ue", "XiNeg_reconstructed_ue", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("OmegaPos_reconstructed_jet", "OmegaPos_reconstructed_jet", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("OmegaPos_reconstructed_ue", "OmegaPos_reconstructed_ue", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("OmegaNeg_reconstructed_jet", "OmegaNeg_reconstructed_jet", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("OmegaNeg_reconstructed_ue", "OmegaNeg_reconstructed_ue", HistType::kTH2F, {multAxis, ptAxis});
        if (doRandomConeSys) {
          registryMC.add("XiPos_reconstructed_rc", "XiPos_reconstructed_rc", HistType::kTH2F, {multAxis, ptAxis});
          registryMC.add("XiNeg_reconstructed_rc", "XiNeg_reconstructed_rc", HistType::kTH2F, {multAxis, ptAxis});
          registryMC.add("OmegaPos_reconstructed_rc", "OmegaPos_reconstructed_rc", HistType::kTH2F, {multAxis, ptAxis});
          registryMC.add("OmegaNeg_reconstructed_rc", "OmegaNeg_reconstructed_rc", HistType::kTH2F, {multAxis, ptAxis});
        }

        // Histograms for secondary hadrons
        registryMC.add("XiPos_reconstructed_jet_incl", "XiPos_reconstructed_jet_incl", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("XiPos_reconstructed_ue_incl", "XiPos_reconstructed_ue_incl", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("XiNeg_reconstructed_jet_incl", "XiNeg_reconstructed_jet_incl", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("XiNeg_reconstructed_ue_incl", "XiNeg_reconstructed_ue_incl", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("OmegaPos_reconstructed_jet_incl", "OmegaPos_reconstructed_jet_incl", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("OmegaPos_reconstructed_ue_incl", "OmegaPos_reconstructed_ue_incl", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("OmegaNeg_reconstructed_jet_incl", "OmegaNeg_reconstructed_jet_incl", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("OmegaNeg_reconstructed_ue_incl", "OmegaNeg_reconstructed_ue_incl", HistType::kTH2F, {multAxis, ptAxis});
        if (doRandomConeSys) {
          registryMC.add("XiPos_reconstructed_rc_incl", "XiPos_reconstructed_rc_incl", HistType::kTH2F, {multAxis, ptAxis});
          registryMC.add("XiNeg_reconstructed_rc_incl", "XiNeg_reconstructed_rc_incl", HistType::kTH2F, {multAxis, ptAxis});
          registryMC.add("OmegaPos_reconstructed_rc_incl", "OmegaPos_reconstructed_rc_incl", HistType::kTH2F, {multAxis, ptAxis});
          registryMC.add("OmegaNeg_reconstructed_rc_incl", "OmegaNeg_reconstructed_rc_incl", HistType::kTH2F, {multAxis, ptAxis});
        }

        // Histograms for generated particles in reconstructed events
        registryMC.add("XiPos_gen_recoEvent_jet", "XiPos_gen_recoEvent_jet", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("XiPos_gen_recoEvent_ue", "XiPos_gen_recoEvent_ue", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("XiNeg_gen_recoEvent_jet", "XiNeg_gen_recoEvent_jet", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("XiNeg_gen_recoEvent_ue", "XiNeg_gen_recoEvent_ue", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("OmegaPos_gen_recoEvent_jet", "OmegaPos_gen_recoEvent_jet", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("OmegaPos_gen_recoEvent_ue", "OmegaPos_gen_recoEvent_ue", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("OmegaNeg_gen_recoEvent_jet", "OmegaNeg_gen_recoEvent_jet", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("OmegaNeg_gen_recoEvent_ue", "OmegaNeg_gen_recoEvent_ue", HistType::kTH2F, {multAxis, ptAxis});
        if (doRandomConeSys) {
          registryMC.add("XiPos_gen_recoEvent_rc", "XiPos_gen_recoEvent_rc", HistType::kTH2F, {multAxis, ptAxis});
          registryMC.add("XiNeg_gen_recoEvent_rc", "XiNeg_gen_recoEvent_rc", HistType::kTH2F, {multAxis, ptAxis});
          registryMC.add("OmegaPos_gen_recoEvent_rc", "OmegaPos_gen_recoEvent_rc", HistType::kTH2F, {multAxis, ptAxis});
          registryMC.add("OmegaNeg_gen_recoEvent_rc", "OmegaNeg_gen_recoEvent_rc", HistType::kTH2F, {multAxis, ptAxis});
        }

        // Histograms for the full event (without jets)
        registryMC.add("XiPos_reconstructed_MB", "XiPos_reconstructed_MB", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("XiNeg_reconstructed_MB", "XiNeg_reconstructed_MB", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("OmegaPos_reconstructed_MB", "OmegaPos_reconstructed_MB", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("OmegaNeg_reconstructed_MB", "OmegaNeg_reconstructed_MB", HistType::kTH2F, {multAxis, ptAxis});

        registryMC.add("XiPos_reconstructed_MB_incl", "XiPos_reconstructed_MB_incl", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("XiNeg_reconstructed_MB_incl", "XiNeg_reconstructed_MB_incl", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("OmegaPos_reconstructed_MB_incl", "OmegaPos_reconstructed_MB_incl", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("OmegaNeg_reconstructed_MB_incl", "OmegaNeg_reconstructed_MB_incl", HistType::kTH2F, {multAxis, ptAxis});

        registryMC.add("XiPos_gen_recoEvent_MB", "XiPos_gen_recoEvent_MB", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("XiNeg_gen_recoEvent_MB", "XiNeg_gen_recoEvent_MB", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("OmegaPos_gen_recoEvent_MB", "OmegaPos_gen_recoEvent_MB", HistType::kTH2F, {multAxis, ptAxis});
        registryMC.add("OmegaNeg_gen_recoEvent_MB", "OmegaNeg_gen_recoEvent_MB", HistType::kTH2F, {multAxis, ptAxis});
      }

      if (particleOfInterestDict[ParticleOfInterest::kPions]) {
        registryMC.add("Pion_reconstructed_jet", "Pion_reconstructed_jet", HistType::kTH2F, {multAxis, ptAxisLongLived});
        registryMC.add("Pion_reconstructed_ue", "Pion_reconstructed_ue", HistType::kTH2F, {multAxis, ptAxisLongLived});

        // Histograms for the full event (without jets)
        registryMC.add("PionPos_reconstructed_MB", "PionPos_reconstructed_MB", HistType::kTH2F, {multAxis, ptAxisLongLived});
        registryMC.add("PionNeg_reconstructed_MB", "PionNeg_reconstructed_MB", HistType::kTH2F, {multAxis, ptAxisLongLived});
      }
      if (particleOfInterestDict[ParticleOfInterest::kKaons]) {
        registryMC.add("Kaon_reconstructed_jet", "Kaon_reconstructed_jet", HistType::kTH2F, {multAxis, ptAxisLongLived});
        registryMC.add("Kaon_reconstructed_ue", "Kaon_reconstructed_ue", HistType::kTH2F, {multAxis, ptAxisLongLived});

        // Histograms for the full event (without jets)
        registryMC.add("KaonPos_reconstructed_MB", "KaonPos_reconstructed_MB", HistType::kTH2F, {multAxis, ptAxisLongLived});
        registryMC.add("KaonNeg_reconstructed_MB", "KaonNeg_reconstructed_MB", HistType::kTH2F, {multAxis, ptAxisLongLived});
      }
      if (particleOfInterestDict[ParticleOfInterest::kProtons]) {
        registryMC.add("Proton_reconstructed_jet", "Proton_reconstructed_jet", HistType::kTH2F, {multAxis, ptAxisLongLived});
        registryMC.add("Proton_reconstructed_ue", "Proton_reconstructed_ue", HistType::kTH2F, {multAxis, ptAxisLongLived});

        // Histograms for the full event (without jets)
        registryMC.add("ProtonPos_reconstructed_MB", "ProtonPos_reconstructed_MB", HistType::kTH2F, {multAxis, ptAxisLongLived});
        registryMC.add("ProtonNeg_reconstructed_MB", "ProtonNeg_reconstructed_MB", HistType::kTH2F, {multAxis, ptAxisLongLived});
      }

      if (calculateFeeddownMatrix) {
        registryMC.add("h3dLambdaFeeddown", "h3dLambdaFeeddown", kTH3D, {multAxis, ptAxis, ptAxis});
        registryMC.add("h3dLambdaFeeddownFromXi0", "h3dLambdaFeeddownFromXi0", kTH3D, {multAxis, ptAxis, ptAxis});
        registryMC.add("h3dAntiLambdaFeeddown", "h3dAntiLambdaFeeddown", kTH3D, {multAxis, ptAxis, ptAxis});
        registryMC.add("h3dAntiLambdaFeeddownFromXi0", "h3dAntiLambdaFeeddownFromXi0", kTH3D, {multAxis, ptAxis, ptAxis});
      }
    }

    // Histograms for real data in MB events
    if (doprocessDataMB) {

      // Event counters
      registryDataMB.add("number_of_events_data_MB", "number of events in data (MB)", HistType::kTH1D, {{20, 0, 20, "Event Cuts"}});
      registryDataMB.add("number_of_events_vsmultiplicity_MB", "number of events in data vs multiplicity (MB)", HistType::kTH1D, {{101, 0, 101, "Multiplicity percentile"}});

      registryDataMB.get<TH1>(HIST("number_of_events_data_MB"))->GetXaxis()->SetBinLabel(1, "All collisions");
      registryDataMB.get<TH1>(HIST("number_of_events_data_MB"))->GetXaxis()->SetBinLabel(2, "Zorro selection");
      registryDataMB.get<TH1>(HIST("number_of_events_data_MB"))->GetXaxis()->SetBinLabel(3, "sel8");
      registryDataMB.get<TH1>(HIST("number_of_events_data_MB"))->GetXaxis()->SetBinLabel(4, "posZ cut");
      registryDataMB.get<TH1>(HIST("number_of_events_data_MB"))->GetXaxis()->SetBinLabel(5, "kNoSameBunchPileup");
      registryDataMB.get<TH1>(HIST("number_of_events_data_MB"))->GetXaxis()->SetBinLabel(6, "kIsGoodZvtxFT0vsPV");
      registryDataMB.get<TH1>(HIST("number_of_events_data_MB"))->GetXaxis()->SetBinLabel(7, "No empty events");
      registryDataMB.get<TH1>(HIST("number_of_events_data_MB"))->GetXaxis()->SetBinLabel(8, "At least one jet");

      // Histograms for analysis of strange hadrons
      if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
        registryDataMB.add("Lambda_in_MB", "Lambda_in_MB", HistType::kTH3F, {multAxis, ptAxis, invMassLambdaAxis});
        registryDataMB.add("AntiLambda_in_MB", "AntiLambda_in_MB", HistType::kTH3F, {multAxis, ptAxis, invMassLambdaAxis});
        registryDataMB.add("K0s_in_MB", "K0s_in_MB", HistType::kTH3F, {multAxis, ptAxis, invMassK0sAxis});
      }
      if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
        registryDataMB.add("XiPos_in_MB", "XiPos_in_MB", HistType::kTH3F, {multAxis, ptAxis, invMassXiAxis});
        registryDataMB.add("XiNeg_in_MB", "XiNeg_in_MB", HistType::kTH3F, {multAxis, ptAxis, invMassXiAxis});
        registryDataMB.add("OmegaPos_in_MB", "OmegaPos_in_MB", HistType::kTH3F, {multAxis, ptAxis, invMassOmegaAxis});
        registryDataMB.add("OmegaNeg_in_MB", "OmegaNeg_in_MB", HistType::kTH3F, {multAxis, ptAxis, invMassOmegaAxis});
      }
      if (particleOfInterestDict[ParticleOfInterest::kPions]) {
        registryDataMB.add("Pion_in_MB", "Pion_in_MB", HistType::kTHnSparseF, {multAxis, ptAxisLongLived, nsigmaTPCAxis, nsigmaTOFAxis, dcaAxis});
      }
      if (particleOfInterestDict[ParticleOfInterest::kKaons]) {
        registryDataMB.add("Kaon_in_MB", "Kaon_in_MB", HistType::kTHnSparseF, {multAxis, ptAxisLongLived, nsigmaTPCAxis, nsigmaTOFAxis, dcaAxis});
      }
      if (particleOfInterestDict[ParticleOfInterest::kProtons]) {
        registryDataMB.add("Proton_in_MB", "Proton_in_MB", HistType::kTHnSparseF, {multAxis, ptAxisLongLived, nsigmaTPCAxis, nsigmaTOFAxis, dcaAxis});
      }
      if (saveChargedParticleMB) {
        registryDataMB.add("ChargedTrack_in_MB", "ChargedTrack_in_MB", HistType::kTH2F, {multAxis, ptChargedAxis});
      }
    }

    if (doprocessPrepareUnfolding) {
      // Response matrix detector (only mathced)
      // Assi: X = Centrality, Y = pT_gen, Z = pT_reco
      registryMC.add("hDetectorResponse", "hDetectorResponse", HistType::kTH3F, {multAxis, ptJetGenAxisUnfold, ptJetRecoAxisUnfold});

      // Efficiency components (GEN level)
      // Assi: X = Centrality, Y = pT_gen
      registryMC.add("hJetPtGenTotal", "hJetPtGenTotal", HistType::kTH2F, {multAxis, ptJetGenAxisUnfold});
      registryMC.add("hJetPtGenMatched", "hJetPtGenMatched", HistType::kTH2F, {multAxis, ptJetGenAxisUnfold});

      // Purity components (RECO level)
      // Assi: X = Centrality, Y = pT_reco
      registryMC.add("hJetPtRecoTotal", "hJetPtRecoTotal", HistType::kTH2F, {multAxis, ptJetRecoAxisUnfold});
      registryMC.add("hJetPtRecoMatched", "hJetPtRecoMatched", HistType::kTH2F, {multAxis, ptJetRecoAxisUnfold});
    }
  }

  // Delta phi calculation
  double getDeltaPhi(double a1, double a2)
  {
    double deltaPhi(0);
    double phi1 = TVector2::Phi_0_2pi(a1);
    double phi2 = TVector2::Phi_0_2pi(a2);
    double diff = std::fabs(phi1 - phi2);

    if (diff <= PI)
      deltaPhi = diff;
    if (diff > PI)
      deltaPhi = TwoPI - diff;

    return deltaPhi;
  }

  // Compute energy
  double GetEnergy(double px, double py, double pz, double mass)
  {
    return std::sqrt(px * px + py * py + pz * pz + mass * mass);
  }

  // Proper decay length m*L/p of a cascade (cm), with L = distance between PV and cascade decay vertex
  template <typename Casc, typename Coll>
  float cascadeProperDecayLength(const Casc& casc, const Coll& coll, float mass)
  {
    const float decayLength = std::hypot(casc.x() - coll.posX(), casc.y() - coll.posY(), casc.z() - coll.posZ());
    return mass * decayLength / (casc.p() + 1e-10f);
  }

  // Proper decay length m*L/p of the Lambda from a cascade (cm), with L = distance between cascade and Lambda decay vertices
  template <typename Casc>
  float lambdaFromCascadeProperDecayLength(const Casc& casc)
  {
    const float decayLength = std::hypot(casc.xlambda() - casc.x(), casc.ylambda() - casc.y(), casc.zlambda() - casc.z());
    const float lambdaMomentum = std::hypot(casc.pxlambda(), casc.pylambda(), casc.pzlambda());
    return o2::constants::physics::MassLambda0 * decayLength / (lambdaMomentum + 1e-10f);
  }

  // Check if particle is a physical primary or a decay product of a heavy-flavor hadron
  bool isPhysicalPrimaryOrFromHF(aod::McParticle const& particle, aod::McParticles const& mcParticles)
  {
    // Keep only pi, K, p, e, mu
    int pdg = std::abs(particle.pdgCode());
    if (!(pdg == PDG_t::kPiPlus || pdg == PDG_t::kKPlus || pdg == PDG_t::kProton || pdg == PDG_t::kElectron || pdg == PDG_t::kMuonMinus))
      return false;

    // Constants for identifying heavy-flavor (charm and bottom) content from PDG codes
    static constexpr int kCharmQuark = 4;
    static constexpr int kBottomQuark = 5;
    static constexpr int hundreds = 100;
    static constexpr int thousands = 1000;

    // Check if particle is from heavy-flavor decay
    bool fromHF = false;
    if (particle.has_mothers()) {
      auto mother = mcParticles.iteratorAt(particle.mothersIds()[0]);
      int motherPdg = std::abs(mother.pdgCode());
      fromHF = (motherPdg / hundreds == kCharmQuark || motherPdg / hundreds == kBottomQuark || motherPdg / thousands == kCharmQuark || motherPdg / thousands == kBottomQuark);
    }

    // Select only physical primary particles or from heavy-flavor
    return (particle.isPhysicalPrimary() || fromHF);
  }

  // Compute two transverse directions orthogonal to vector p
  void getPerpendicularDirections(const TVector3& p, TVector3& u1, TVector3& u2)
  {
    // Get momentum components
    double px = p.X();
    double py = p.Y();
    double pz = p.Z();

    // Precompute squared terms
    double px2 = px * px;
    double py2 = py * py;
    double pz2 = pz * pz;
    double pz4 = pz2 * pz2;

    // Case 1: vector along z-axis -> undefined perpendiculars
    if (px == 0 && py == 0) {
      u1.SetXYZ(0, 0, 0);
      u2.SetXYZ(0, 0, 0);
      return;
    }

    // Case 2: px = 0 -> avoid division by zero
    if (px == 0 && py != 0) {
      double ux = std::sqrt(py2 - pz4 / py2);
      double uy = -pz2 / py;
      u1.SetXYZ(ux, uy, pz);
      u2.SetXYZ(-ux, uy, pz);
      return;
    }

    // Case 3: py = 0 -> avoid division by zero
    if (py == 0 && px != 0) {
      double ux = -pz2 / px;
      double uy = std::sqrt(px2 - pz4 / px2);
      u1.SetXYZ(ux, uy, pz);
      u2.SetXYZ(ux, -uy, pz);
      return;
    }

    // General case: solve quadratic for perpendicular vectors
    double a = px2 + py2;
    double b = 2.0 * px * pz2;
    double c = pz4 - py2 * py2 - px2 * py2;
    double delta = b * b - 4.0 * a * c;

    // Invalid or degenerate solutions
    if (delta < 0 || a == 0) {
      u1.SetXYZ(0, 0, 0);
      u2.SetXYZ(0, 0, 0);
      return;
    }

    // Solution 1
    double u1x = (-b + std::sqrt(delta)) / (2.0 * a);
    double u1y = (-pz2 - px * u1x) / py;
    u1.SetXYZ(u1x, u1y, pz);

    // Solution 2
    double u2x = (-b - std::sqrt(delta)) / (2.0 * a);
    double u2y = (-pz2 - px * u2x) / py;
    u2.SetXYZ(u2x, u2y, pz);
  }

  // Compute two random directions in phi to vector p
  void getRandomConeDirections(const fastjet::PseudoJet& jet, TVector3& u1, TVector3& u2, double minDeltaPhi, double maxDeltaPhi)
  {
    // Generate random deltaPhi in specified range
    double randomDeltaPhi = fRng.Uniform(minDeltaPhi, maxDeltaPhi);

    u1.SetPtEtaPhi(jet.pt(), jet.eta(), jet.phi() + randomDeltaPhi);
    u2.SetPtEtaPhi(jet.pt(), jet.eta(), jet.phi() - randomDeltaPhi);
  }

  float getDeltaR(double eta1, double phi1, double etaAxis, double phiAxis)
  {
    float deltaEta = eta1 - etaAxis;
    float deltaPhi = getDeltaPhi(phi1, phiAxis);
    return std::sqrt(deltaEta * deltaEta + deltaPhi * deltaPhi);
  }

  // selProcess = 0 (data), = 1 (MC GEN), = 2 (MC REC)
  void computeRandomConeDeltaPt(const std::vector<fastjet::PseudoJet>& fjParticles,
                                const std::vector<fastjet::PseudoJet>& jets,
                                float multiplicity, double rhoPerp,
                                int selProcess = 0)
  {
    // Generate eta and phi for random cone in acceptance region
    double randomConeEta = fRng.Uniform(configTracks.etaMin + rJet, configTracks.etaMax - rJet);
    double randomConePhi = fRng.Uniform(0.0, TMath::TwoPi());

    // Exclude leading jet region
    if (!jets.empty()) {
      float dPhiLeadingJet = getDeltaPhi(jets[0].phi(), randomConePhi);
      float dEtaLeadingJet = jets[0].eta() - randomConeEta;
      float dRLeadingJet = std::sqrt(dEtaLeadingJet * dEtaLeadingJet + dPhiLeadingJet * dPhiLeadingJet);

      int attempts = 0;
      const int maxAttempts = 100;
      // If the random cone overlaps with the leading jet (distance < 1.5), then generate the coordinates again
      while (dRLeadingJet < 1.5 && attempts < maxAttempts) {
        randomConeEta = fRng.Uniform(configTracks.etaMin + rJet, configTracks.etaMax - rJet);
        randomConePhi = fRng.Uniform(0.0, TMath::TwoPi());

        dPhiLeadingJet = getDeltaPhi(jets[0].phi(), randomConePhi);
        dEtaLeadingJet = jets[0].eta() - randomConeEta;
        dRLeadingJet = std::sqrt(dEtaLeadingJet * dEtaLeadingJet + dPhiLeadingJet * dPhiLeadingJet);
        attempts++;
      }
    }

    // Sum pT of all the particles (charged tracks + V0 if included) falling in the random cone
    float randomConePt = 0.0;
    for (auto const& part : fjParticles) {
      float dPhi = getDeltaPhi(part.phi(), randomConePhi);
      float dEta = part.eta() - randomConeEta;
      float dR = std::sqrt(dEta * dEta + dPhi * dPhi);

      if (dR < rJet) {
        randomConePt += part.pt();
      }
    }

    // Compute delta pT: pT_cone - (Area_cone * rho)
    double coneArea = TMath::Pi() * rJet * rJet;
    double deltaPtRandomCone = randomConePt - (coneArea * rhoPerp);

    if (selProcess == 0) {
      registryData.fill(HIST("h2_centrality_deltaPt_RandomCone"), multiplicity, deltaPtRandomCone);
      registryData.fill(HIST("h2_centrality_rhoPerp"), multiplicity, rhoPerp);
    } else if (selProcess == 1) {
      registryMC.fill(HIST("h2_centrality_deltaPt_RandomCone_gen"), multiplicity, deltaPtRandomCone);
      registryMC.fill(HIST("h2_centrality_rhoPerp_gen"), multiplicity, rhoPerp);
    } else if (selProcess == 2) {
      registryMC.fill(HIST("h2_centrality_deltaPt_RandomCone_rec"), multiplicity, deltaPtRandomCone);
      registryMC.fill(HIST("h2_centrality_rhoPerp_rec"), multiplicity, rhoPerp);
    }
  }

  // Find ITS hit
  template <typename TrackIts>
  bool hasITSHitOnLayer(const TrackIts& track, int layer)
  {
    int ibit = layer - 1;
    return (track.itsClusterMap() & (1 << ibit));
  }

  // Single-track selection for particles inside jets
  template <typename JetTrack>
  bool passedTrackSelectionForJetReconstruction(const JetTrack& track)
  {
    const int minTpcCr = 70;
    const double maxChi2Tpc = 4.0;
    const double maxChi2Its = 36.0;
    const double maxPseudorapidity = 0.8;
    const double minPtTrack = 0.1;
    const double dcaxyMaxTrackPar0 = 0.0105;
    const double dcaxyMaxTrackPar1 = 0.035;
    const double dcaxyMaxTrackPar2 = 1.1;
    const double dcazMaxTrack = 2.0;

    if (!track.hasITS())
      return false;
    if ((!hasITSHitOnLayer(track, 1)) && (!hasITSHitOnLayer(track, 2)) && (!hasITSHitOnLayer(track, 3)))
      return false;
    if (!track.hasTPC())
      return false;
    if (track.tpcNClsCrossedRows() < minTpcCr)
      return false;
    if (track.tpcChi2NCl() > maxChi2Tpc)
      return false;
    if (track.itsChi2NCl() > maxChi2Its)
      return false;
    if (std::fabs(track.eta()) > maxPseudorapidity)
      return false;
    if (track.pt() < minPtTrack)
      return false;
    if (std::fabs(track.dcaXY()) > (dcaxyMaxTrackPar0 + dcaxyMaxTrackPar1 / std::pow(track.pt(), dcaxyMaxTrackPar2)))
      return false;
    if (std::fabs(track.dcaZ()) > dcazMaxTrack)
      return false;
    return true;
  }

  // Lambda selections
  template <typename Lambda, typename TrackPos, typename TrackNeg>
  bool passedLambdaSelection(const Lambda& v0, const TrackPos& ptrack, const TrackNeg& ntrack, const TVector3& vtxPos)
  {
    // Single-track selections
    if (!passedSingleTrackSelection(ptrack) || !passedSingleTrackSelection(ntrack))
      return false;

    // Momentum of lambda daughters
    TVector3 proton(v0.pxpos(), v0.pypos(), v0.pzpos());
    TVector3 pion(v0.pxneg(), v0.pyneg(), v0.pzneg());

    // Selection on pt of Lambda daughters
    if (proton.Pt() < configTracks.ptMinV0Proton || proton.Pt() > configTracks.ptMaxV0Proton)
      return false;
    if (pion.Pt() < configTracks.ptMinV0Pion || pion.Pt() > configTracks.ptMaxV0Pion)
      return false;

    // V0 selections
    if (v0.v0cosPA() < configV0.v0cospaMin)
      return false;
    // if (v0.v0radius() < configV0.minimumV0Radius || v0.v0radius() > configV0.maximumV0Radius)
    if (v0.v0radius() < configV0.minimumV0Radius)
      return false;
    if (v0.distovertotmom(vtxPos.X(), vtxPos.Y(), vtxPos.Z()) * o2::constants::physics::MassLambda0 > configV0.ctauLambda)
      return false;
    if (std::fabs(v0.dcaV0daughters()) > configV0.dcaV0DaughtersMax)
      return false;
    if (std::fabs(v0.dcapostopv()) < configV0.dcaProtonToPVmin)
      return false;
    if (std::fabs(v0.dcanegtopv()) < configV0.dcaPionToPVmin)
      return false;
    // if (v0.v0Type() != configV0.v0type && configV0.requireV0type) {
    //   registryQA.fill(HIST("V0_type"), v0.v0Type());
    //   return false;
    // }

    // PID selections (TPC): positive track = proton, negative track = pion
    if (ptrack.tpcNSigmaPr() < configTracks.nsigmaTPCmin || ptrack.tpcNSigmaPr() > configTracks.nsigmaTPCmax)
      return false;
    if (ntrack.tpcNSigmaPi() < configTracks.nsigmaTPCmin || ntrack.tpcNSigmaPi() > configTracks.nsigmaTPCmax)
      return false;

    if (configV0.requireLambdaMassCuts &&
        std::abs(v0.mK0Short() - o2::constants::physics::MassK0Short) < configV0.k0sRejWindow)
      return false;

    if (configV0.requireLambdaMassCuts &&
        std::abs(v0.mLambda() - o2::constants::physics::MassLambda) > configV0.lamMassWindow)
      return false;

    // PID selections (TOF): positive track = proton, negative track = pion
    if (configTracks.requireTOF) {
      if (ptrack.tofNSigmaPr() < configTracks.nsigmaTOFmin || ptrack.tofNSigmaPr() > configTracks.nsigmaTOFmax)
        return false;
      if (ntrack.tofNSigmaPi() < configTracks.nsigmaTOFmin || ntrack.tofNSigmaPi() > configTracks.nsigmaTOFmax)
        return false;
    }
    return true;
  }

  // AntiLambda selections
  template <typename AntiLambda, typename TrackPos, typename TrackNeg>
  bool passedAntiLambdaSelection(const AntiLambda& v0, const TrackPos& ptrack, const TrackNeg& ntrack, const TVector3& vtxPos)
  {
    // Single-track selections
    if (!passedSingleTrackSelection(ptrack) || !passedSingleTrackSelection(ntrack))
      return false;

    // Momentum AntiLambda daughters
    TVector3 pion(v0.pxpos(), v0.pypos(), v0.pzpos());
    TVector3 proton(v0.pxneg(), v0.pyneg(), v0.pzneg());

    // Selections on pt of Antilambda daughters
    if (proton.Pt() < configTracks.ptMinV0Proton || proton.Pt() > configTracks.ptMaxV0Proton)
      return false;
    if (pion.Pt() < configTracks.ptMinV0Pion || pion.Pt() > configTracks.ptMaxV0Pion)
      return false;

    // V0 selections
    if (v0.v0cosPA() < configV0.v0cospaMin)
      return false;
    // if (v0.v0radius() < configV0.minimumV0Radius || v0.v0radius() > configV0.maximumV0Radius)
    if (v0.v0radius() < configV0.minimumV0Radius)
      return false;
    if (v0.distovertotmom(vtxPos.X(), vtxPos.Y(), vtxPos.Z()) * o2::constants::physics::MassLambda0 > configV0.ctauLambda)
      return false;
    if (std::fabs(v0.dcaV0daughters()) > configV0.dcaV0DaughtersMax)
      return false;
    if (std::fabs(v0.dcapostopv()) < configV0.dcaPionToPVmin)
      return false;
    if (std::fabs(v0.dcanegtopv()) < configV0.dcaProtonToPVmin)
      return false;
    // if (v0.v0Type() != configV0.v0type && configV0.requireV0type) {
    //   registryQA.fill(HIST("V0_type"), v0.v0Type());
    //   return false;
    // }

    // PID selections (TPC): negative track = proton, positive track = pion
    if (ptrack.tpcNSigmaPi() < configTracks.nsigmaTPCmin || ptrack.tpcNSigmaPi() > configTracks.nsigmaTPCmax)
      return false;
    if (ntrack.tpcNSigmaPr() < configTracks.nsigmaTPCmin || ntrack.tpcNSigmaPr() > configTracks.nsigmaTPCmax)
      return false;

    if (configV0.requireLambdaMassCuts &&
        std::abs(v0.mK0Short() - o2::constants::physics::MassK0Short) < configV0.k0sRejWindow)
      return false;

    if (configV0.requireLambdaMassCuts &&
        std::abs(v0.mAntiLambda() - o2::constants::physics::MassLambda) > configV0.lamMassWindow)
      return false;

    // PID selections (TOF): negative track = proton, positive track = pion
    if (configTracks.requireTOF) {
      if (ptrack.tofNSigmaPi() < configTracks.nsigmaTOFmin || ptrack.tofNSigmaPi() > configTracks.nsigmaTOFmax)
        return false;
      if (ntrack.tofNSigmaPr() < configTracks.nsigmaTOFmin || ntrack.tofNSigmaPr() > configTracks.nsigmaTOFmax)
        return false;
    }
    return true;
  }

  // K0s selections
  template <typename K0short, typename TrackPos, typename TrackNeg>
  bool passedK0ShortSelection(const K0short& v0, const TrackPos& ptrack, const TrackNeg& ntrack, const TVector3& vtxPos)
  {
    // Single-Track Selections
    if (!passedSingleTrackSelection(ptrack) || !passedSingleTrackSelection(ntrack))
      return false;

    // Momentum of K0s daughters
    TVector3 pionPos(v0.pxpos(), v0.pypos(), v0.pzpos());
    TVector3 pionNeg(v0.pxneg(), v0.pyneg(), v0.pzneg());

    // Selections on pt of K0s daughters
    if (pionPos.Pt() < configTracks.ptMinK0Pion || pionPos.Pt() > configTracks.ptMaxK0Pion)
      return false;
    if (pionNeg.Pt() < configTracks.ptMinK0Pion || pionNeg.Pt() > configTracks.ptMaxK0Pion)
      return false;

    // V0 selections
    if (v0.v0cosPA() < configV0.v0cospaMin)
      return false;
    // if (v0.v0radius() < configV0.minimumV0Radius || v0.v0radius() > configV0.maximumV0Radius)
    if (v0.v0radius() < configV0.minimumV0Radius)
      return false;
    if (v0.distovertotmom(vtxPos.X(), vtxPos.Y(), vtxPos.Z()) * o2::constants::physics::MassK0Short > configV0.ctauK0s)
      return false;
    if (std::fabs(v0.dcaV0daughters()) > configV0.dcaV0DaughtersMax)
      return false;
    if (std::fabs(v0.dcapostopv()) < configV0.dcaPosToPVminK0s)
      return false;
    if (std::fabs(v0.dcanegtopv()) < configV0.dcaNegToPVminK0s)
      return false;

    // Armenteros-Podolanski cut
    if (v0.qtarm() < (configV0.paramArmenterosCut * std::abs(v0.alpha())) && (configV0.requireArmenterosCut))
      return false;

    // if (v0.v0Type() != configV0.v0type && configV0.requireV0type) {
    //   registryQA.fill(HIST("V0_type"), v0.v0Type());
    //   return false;
    // }

    // PID selections (TPC)
    if (ptrack.tpcNSigmaPi() < configTracks.nsigmaTPCmin || ptrack.tpcNSigmaPi() > configTracks.nsigmaTPCmax)
      return false;
    if (ntrack.tpcNSigmaPi() < configTracks.nsigmaTPCmin || ntrack.tpcNSigmaPi() > configTracks.nsigmaTPCmax)
      return false;

    if (configV0.requireK0sMassCuts &&
        (std::abs(v0.mLambda() - o2::constants::physics::MassLambda) < configV0.lamRejWindow ||
         std::abs(v0.mAntiLambda() - o2::constants::physics::MassLambda) < configV0.lamRejWindow))
      return false;

    if (configV0.requireK0sMassCuts &&
        std::abs(v0.mK0Short() - o2::constants::physics::MassK0Short) > configV0.k0sMassWindow)
      return false;

    // PID selections (TOF)
    if (configTracks.requireTOF) {
      if (ptrack.tofNSigmaPi() < configTracks.nsigmaTOFmin || ptrack.tofNSigmaPi() > configTracks.nsigmaTOFmax)
        return false;
      if (ntrack.tofNSigmaPi() < configTracks.nsigmaTOFmin || ntrack.tofNSigmaPi() > configTracks.nsigmaTOFmax)
        return false;
    }
    return true;
  }

  // Xi Selections
  template <typename Xi, typename TrackPos, typename TrackNeg, typename TrackBac, typename Coll>
  bool passedXiSelection(const Xi& casc, const TrackPos& ptrack, const TrackNeg& ntrack, const TrackBac& btrack, const Coll& coll)
  {
    // Single-track selections on cascade daughters
    if (!passedSingleTrackSelection(ptrack))
      return false;
    if (!passedSingleTrackSelection(ntrack))
      return false;
    if (!passedSingleTrackSelection(btrack))
      return false;

    // Xi+ selection (Xi+ -> antiL + pi+)
    if (btrack.sign() > 0) {
      if (ntrack.pt() < configTracks.ptMinV0Proton || ntrack.pt() > configTracks.ptMaxV0Proton)
        return false;
      if (ptrack.pt() < configTracks.ptMinV0Pion || ptrack.pt() > configTracks.ptMaxV0Pion)
        return false;

      // PID selections (TPC)
      if (ntrack.tpcNSigmaPr() < configTracks.nsigmaTPCmin || ntrack.tpcNSigmaPr() > configTracks.nsigmaTPCmax)
        return false;
      if (ptrack.tpcNSigmaPi() < configTracks.nsigmaTPCmin || ptrack.tpcNSigmaPi() > configTracks.nsigmaTPCmax)
        return false;

      // PID selections (TOF)
      if (configTracks.requireTOF) {
        if (ntrack.tofNSigmaPr() < configTracks.nsigmaTOFmin || ntrack.tofNSigmaPr() > configTracks.nsigmaTOFmax)
          return false;
        if (ptrack.tofNSigmaPi() < configTracks.nsigmaTOFmin || ptrack.tofNSigmaPi() > configTracks.nsigmaTOFmax)
          return false;
      }

      // Require that V0 is compatible with Lambda
      ROOT::Math::PxPyPzMVector pProton;
      ROOT::Math::PxPyPzMVector pPion;
      pProton.SetCoordinates(ntrack.px(), ntrack.py(), ntrack.pz(), o2::constants::physics::MassProton);
      pPion.SetCoordinates(ptrack.px(), ptrack.py(), ptrack.pz(), o2::constants::physics::MassPionCharged);
      double mLambda = (pProton + pPion).M();
      if (std::fabs(mLambda - o2::constants::physics::MassLambda0) > configCasc.deltaMassLambda)
        return false;
    }

    // Xi- selection (Xi- -> L + pi-)
    if (btrack.sign() < 0) {
      if (ptrack.pt() < configTracks.ptMinV0Proton || ptrack.pt() > configTracks.ptMaxV0Proton)
        return false;
      if (ntrack.pt() < configTracks.ptMinV0Pion || ntrack.pt() > configTracks.ptMaxV0Pion)
        return false;

      // PID selections (TPC)
      if (ptrack.tpcNSigmaPr() < configTracks.nsigmaTPCmin || ptrack.tpcNSigmaPr() > configTracks.nsigmaTPCmax)
        return false;
      if (ntrack.tpcNSigmaPi() < configTracks.nsigmaTPCmin || ntrack.tpcNSigmaPi() > configTracks.nsigmaTPCmax)
        return false;

      // PID selections (TOF)
      if (configTracks.requireTOF) {
        if (ptrack.tofNSigmaPr() < configTracks.nsigmaTOFmin || ptrack.tofNSigmaPr() > configTracks.nsigmaTOFmax)
          return false;
        if (ntrack.tofNSigmaPi() < configTracks.nsigmaTOFmin || ntrack.tofNSigmaPi() > configTracks.nsigmaTOFmax)
          return false;
      }

      // Require that V0 is compatible with Lambda
      ROOT::Math::PxPyPzMVector pProton;
      ROOT::Math::PxPyPzMVector pPion;
      pProton.SetCoordinates(ptrack.px(), ptrack.py(), ptrack.pz(), o2::constants::physics::MassProton);
      pPion.SetCoordinates(ntrack.px(), ntrack.py(), ntrack.pz(), o2::constants::physics::MassPionCharged);
      const double mLambda = (pProton + pPion).M();
      if (std::fabs(mLambda - o2::constants::physics::MassLambda0) > configCasc.deltaMassLambda)
        return false;
    }

    // V0 selections
    if (casc.v0cosPA(coll.posX(), coll.posY(), coll.posZ()) < configCasc.v0cospaMinCasc)
      return false;
    // if (casc.v0radius() < configV0.minimumV0Radius || casc.v0radius() > configV0.maximumV0Radius)
    if (casc.v0radius() < configCasc.minimumV0RadiusCasc)
      return false;
    if (std::fabs(casc.dcaV0daughters()) > configCasc.dcaV0DaughtersMaxCasc)
      return false;
    if (std::fabs(casc.dcapostopv()) < configCasc.dcaPosToPVminV0)
      return false;
    if (std::fabs(casc.dcanegtopv()) < configCasc.dcaNegToPVminV0)
      return false;
    // ctau selection of the Lambda from the cascade decay
    if (configCasc.ctauLambdaCasc > 0 && lambdaFromCascadeProperDecayLength(casc) > configCasc.ctauLambdaCasc)
      return false;

    // Cascade selections
    // if (casc.cascradius() < configCasc.minimumCascRadius || casc.cascradius() > configCasc.maximumCascRadius)
    if (casc.cascradius() < configCasc.minimumCascRadius)
      return false;
    if (casc.casccosPA(coll.posX(), coll.posY(), coll.posZ()) < configCasc.casccospaMin)
      return false;
    if (std::fabs(casc.dcabachtopv()) < configCasc.dcabachtopvMin)
      return false;
    if (std::fabs(casc.dcav0topv(coll.posX(), coll.posY(), coll.posZ())) < configCasc.dcaV0topvMin)
      return false;
    if (std::fabs(casc.dcacascdaughters()) > configCasc.dcaCascDaughtersMax)
      return false;
    // ctau selection
    if (configCasc.ctauXi > 0) {
      if (cascadeProperDecayLength(casc, coll, o2::constants::physics::MassXiMinus) > configCasc.ctauXi)
        return false;
    }

    // Bachelor-baryon pair compatible with a primary Lambda: reject
    if (configCasc.bachBaryonCosPA > 0 && casc.bachBaryonCosPA() > configCasc.bachBaryonCosPA)
      return false;
    if (configCasc.bachBaryonDCAxyToPV > 0 && std::fabs(casc.bachBaryonDCAxyToPV()) < configCasc.bachBaryonDCAxyToPV)
      return false;

    // PID selection on bachelor
    if (btrack.tpcNSigmaPi() < configTracks.nsigmaTPCmin || btrack.tpcNSigmaPi() > configTracks.nsigmaTPCmax)
      return false;

    // PID selections (TOF)
    if (configTracks.requireTOF) {
      if (btrack.tofNSigmaPi() < configTracks.nsigmaTOFmin || btrack.tofNSigmaPi() > configTracks.nsigmaTOFmax)
        return false;
    }

    // Reject candidates compatible with Omega
    if (std::fabs(casc.mOmega() - o2::constants::physics::MassOmegaMinus) < configCasc.deltaMassOmega)
      return false;
    return true;
  }

  // Omega selections
  template <typename Omega, typename TrackPos, typename TrackNeg, typename TrackBac, typename Coll>
  bool passedOmegaSelection(const Omega& casc, const TrackPos& ptrack, const TrackNeg& ntrack, const TrackBac& btrack, const Coll& coll)
  {
    // Single-track selections on cascade daughters
    if (!passedSingleTrackSelection(ptrack))
      return false;
    if (!passedSingleTrackSelection(ntrack))
      return false;
    if (!passedSingleTrackSelection(btrack))
      return false;

    // Omega+ selection (Omega+ -> antiL + K+)
    if (btrack.sign() > 0) {
      if (ntrack.pt() < configTracks.ptMinV0Proton || ntrack.pt() > configTracks.ptMaxV0Proton)
        return false;
      if (ptrack.pt() < configTracks.ptMinV0Pion || ptrack.pt() > configTracks.ptMaxV0Pion)
        return false;

      // PID selections (TPC)
      if (ntrack.tpcNSigmaPr() < configTracks.nsigmaTPCmin || ntrack.tpcNSigmaPr() > configTracks.nsigmaTPCmax)
        return false;
      if (ptrack.tpcNSigmaPi() < configTracks.nsigmaTPCmin || ptrack.tpcNSigmaPi() > configTracks.nsigmaTPCmax)
        return false;

      // PID selections (TOF)
      if (configTracks.requireTOF) {
        if (ntrack.tofNSigmaPr() < configTracks.nsigmaTOFmin || ntrack.tofNSigmaPr() > configTracks.nsigmaTOFmax)
          return false;
        if (ptrack.tofNSigmaPi() < configTracks.nsigmaTOFmin || ptrack.tofNSigmaPi() > configTracks.nsigmaTOFmax)
          return false;
      }

      // Require that V0 is compatible with Lambda
      ROOT::Math::PxPyPzMVector pProton;
      ROOT::Math::PxPyPzMVector pPion;
      pProton.SetCoordinates(ntrack.px(), ntrack.py(), ntrack.pz(), o2::constants::physics::MassProton);
      pPion.SetCoordinates(ptrack.px(), ptrack.py(), ptrack.pz(), o2::constants::physics::MassPionCharged);
      double mLambda = (pProton + pPion).M();
      if (std::fabs(mLambda - o2::constants::physics::MassLambda0) > configCasc.deltaMassLambda)
        return false;
    }

    // Omega- selection (Omega- -> L + K-)
    if (btrack.sign() < 0) {
      if (ptrack.pt() < configTracks.ptMinV0Proton || ptrack.pt() > configTracks.ptMaxV0Proton)
        return false;
      if (ntrack.pt() < configTracks.ptMinV0Pion || ntrack.pt() > configTracks.ptMaxV0Pion)
        return false;

      // PID selections (TPC)
      if (ptrack.tpcNSigmaPr() < configTracks.nsigmaTPCmin || ptrack.tpcNSigmaPr() > configTracks.nsigmaTPCmax)
        return false;
      if (ntrack.tpcNSigmaPi() < configTracks.nsigmaTPCmin || ntrack.tpcNSigmaPi() > configTracks.nsigmaTPCmax)
        return false;

      // PID selections (TOF)
      if (configTracks.requireTOF) {
        if (ptrack.tofNSigmaPr() < configTracks.nsigmaTOFmin || ptrack.tofNSigmaPr() > configTracks.nsigmaTOFmax)
          return false;
        if (ntrack.tofNSigmaPi() < configTracks.nsigmaTOFmin || ntrack.tofNSigmaPi() > configTracks.nsigmaTOFmax)
          return false;
      }

      // Require that V0 is compatible with Lambda
      ROOT::Math::PxPyPzMVector pProton;
      ROOT::Math::PxPyPzMVector pPion;
      pProton.SetCoordinates(ptrack.px(), ptrack.py(), ptrack.pz(), o2::constants::physics::MassProton);
      pPion.SetCoordinates(ntrack.px(), ntrack.py(), ntrack.pz(), o2::constants::physics::MassPionCharged);
      double mLambda = (pProton + pPion).M();
      if (std::fabs(mLambda - o2::constants::physics::MassLambda0) > configCasc.deltaMassLambda)
        return false;
    }

    // V0 selections
    if (casc.v0cosPA(coll.posX(), coll.posY(), coll.posZ()) < configCasc.v0cospaMinCasc)
      return false;
    // if (casc.v0radius() < configV0.minimumV0Radius || casc.v0radius() > configV0.maximumV0Radius)
    if (casc.v0radius() < configCasc.minimumV0RadiusCasc)
      return false;
    if (std::fabs(casc.dcaV0daughters()) > configCasc.dcaV0DaughtersMaxCasc)
      return false;
    if (std::fabs(casc.dcapostopv()) < configCasc.dcaPosToPVminV0)
      return false;
    if (std::fabs(casc.dcanegtopv()) < configCasc.dcaNegToPVminV0)
      return false;
    // ctau selection of the Lambda from the cascade decay
    if (configCasc.ctauLambdaCasc > 0 && lambdaFromCascadeProperDecayLength(casc) > configCasc.ctauLambdaCasc)
      return false;

    // Cascade selections
    // if (casc.cascradius() < configCasc.minimumCascRadius || casc.cascradius() > configCasc.maximumCascRadius)
    if (casc.cascradius() < configCasc.minimumCascRadius)
      return false;
    if (casc.casccosPA(coll.posX(), coll.posY(), coll.posZ()) < configCasc.casccospaMin)
      return false;
    if (std::fabs(casc.dcabachtopv()) < configCasc.dcabachtopvMin)
      return false;
    if (std::fabs(casc.dcav0topv(coll.posX(), coll.posY(), coll.posZ())) < configCasc.dcaV0topvMin)
      return false;
    if (std::fabs(casc.dcacascdaughters()) > configCasc.dcaCascDaughtersMax)
      return false;
    // ctau selection
    if (configCasc.ctauOmega > 0) {
      if (cascadeProperDecayLength(casc, coll, o2::constants::physics::MassOmegaMinus) > configCasc.ctauOmega)
        return false;
    }

    // Bachelor-baryon pair compatible with a primary Lambda: reject
    if (configCasc.bachBaryonCosPA > 0 && casc.bachBaryonCosPA() > configCasc.bachBaryonCosPA)
      return false;
    if (configCasc.bachBaryonDCAxyToPV > 0 && std::fabs(casc.bachBaryonDCAxyToPV()) < configCasc.bachBaryonDCAxyToPV)
      return false;

    // PID selection on bachelor
    if (btrack.tpcNSigmaKa() < configTracks.nsigmaTPCmin || btrack.tpcNSigmaKa() > configTracks.nsigmaTPCmax)
      return false;

    // PID selections (TOF)
    if (configTracks.requireTOF) {
      if (btrack.tofNSigmaKa() < configTracks.nsigmaTOFmin || btrack.tofNSigmaKa() > configTracks.nsigmaTOFmax)
        return false;
    }

    // Reject candidates compatible with Xi
    if (std::fabs(casc.mXi() - o2::constants::physics::MassXiMinus) < configCasc.deltaMassXi)
      return false;
    return true;
  }

  // Single-track selection
  template <typename Track>
  bool passedSingleTrackSelection(const Track& track)
  {
    if (configTracks.requireITS && (!track.hasITS()))
      return false;
    if (configTracks.requireITS && track.itsNCls() < configTracks.minITSnCls)
      return false;
    if (!track.hasTPC())
      return false;
    if (track.tpcNClsCrossedRows() < configTracks.minNCrossedRowsTPC)
      return false;
    if (track.tpcChi2NCl() > configTracks.maxChi2TPC)
      return false;
    if (track.eta() < configTracks.etaMin || track.eta() > configTracks.etaMax)
      return false;
    if (configTracks.requireTOF && (!track.hasTOF()))
      return false;
    return true;
  }

  // --- MB Selections ------------------------------------
  // The rapidty cut is added, which is not required in jet and UE
  // K0s selections (MB)
  template <typename K0short, typename TrackPos, typename TrackNeg>
  bool passedK0ShortSelectionMB(const K0short& v0, const TrackPos& ptrack, const TrackNeg& ntrack, const TVector3& vtxPos)
  {
    bool passedSel = passedK0ShortSelection(v0, ptrack, ntrack, vtxPos);

    if (!passedRapidityCut(v0.yK0Short(), configV0.rapidityMax))
      return false;
    return passedSel;
  }

  // Lambda selections (MB)
  template <typename Lambda, typename TrackPos, typename TrackNeg>
  bool passedLambdaSelectionMB(const Lambda& v0, const TrackPos& ptrack, const TrackNeg& ntrack, const TVector3& vtxPos)
  {
    bool passedSel = passedLambdaSelection(v0, ptrack, ntrack, vtxPos);

    if (!passedRapidityCut(v0.yLambda(), configV0.rapidityMax))
      return false;
    return passedSel;
  }

  // AntiLambda selections (MB)
  template <typename AntiLambda, typename TrackPos, typename TrackNeg>
  bool passedAntiLambdaSelectionMB(const AntiLambda& v0, const TrackPos& ptrack, const TrackNeg& ntrack, const TVector3& vtxPos)
  {
    bool passedSel = passedAntiLambdaSelection(v0, ptrack, ntrack, vtxPos);

    if (!passedRapidityCut(v0.yLambda(), configV0.rapidityMax))
      return false;
    return passedSel;
  }

  // Xi Selections (MB)
  template <typename Xi, typename TrackPos, typename TrackNeg, typename TrackBac, typename Coll>
  bool passedXiSelectionMB(const Xi& casc, const TrackPos& ptrack, const TrackNeg& ntrack, const TrackBac& btrack, const Coll& coll)
  {
    bool passedSel = passedXiSelection(casc, ptrack, ntrack, btrack, coll);

    if (!passedRapidityCut(casc.yXi(), configV0.rapidityMax))
      return false;
    return passedSel;
  }

  // Omega selections (MB)
  template <typename Omega, typename TrackPos, typename TrackNeg, typename TrackBac, typename Coll>
  bool passedOmegaSelectionMB(const Omega& casc, const TrackPos& ptrack, const TrackNeg& ntrack, const TrackBac& btrack, const Coll& coll)
  {
    bool passedSel = passedOmegaSelection(casc, ptrack, ntrack, btrack, coll);

    if (!passedRapidityCut(casc.yOmega(), configV0.rapidityMax))
      return false;
    return passedSel;
  }
  // ------------------------------------------------------

  // Event selection for MC Reco collision
  template <typename coll>
  bool selectRecoEvent(const coll& recoColl)
  {
    if (!recoColl.sel8())
      return false;

    if (std::fabs(recoColl.posZ()) > zVtx)
      return false;

    if (requireNoSameBunchPileup && !recoColl.selection_bit(o2::aod::evsel::kNoSameBunchPileup))
      return false;

    if (requireGoodZvtxFT0vsPV && !recoColl.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV))
      return false;

    return true;
  }

  // Return true if McCollisions has at least 1 RECO collisions that passed event selections
  template <typename RecoColls>
  bool HasRecoEvent(int mcCollIndex, const RecoColls& recoCollisions)
  {
    for (const auto& recoColl : recoCollisions) {
      if (mcCollIndex == recoColl.mcCollisionId()) {
        if (!recoColl.has_mcCollision()) {
          continue;
        }

        if (!selectRecoEvent(recoColl))
          continue;

        // LOGF(info, "  MC GEN index:  %d", mcCollIndex);
        // LOGF(info, "  MC RECO index: %d", recoColl.mcCollisionId());
        return true;
      }
    }
    return false;
  }

  bool passedRapidityCut(double yParticle, double rapidityCut)
  {
    // true if:
    //   - rapidityMax < 0 [rapidity cut not required]
    //   - rapidityMax > 0 && abs(yParticle) < rapidityMax
    if (rapidityCut < 0) {
      return true;
    }

    // Otherwise, check if the rapidity of the particle is within the limit
    return std::abs(yParticle) < rapidityCut;
  }

  void FillMBEventHistoMCGEN(aod::McParticle const& particle,
                             const double& genMultiplicity,
                             bool hasReco = false)
  {
    if (particle.isPhysicalPrimary() && passedRapidityCut(particle.y(), configV0.rapidityMax)) {
      switch (particle.pdgCode()) {
        case kK0Short:
          if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
            registryMC.fill(HIST("K0s_generated_MB"), genMultiplicity, particle.pt());
            if (hasReco) {
              registryMC.fill(HIST("K0s_generated_w_reco_MB"), genMultiplicity, particle.pt());
            }
          }
          break;
        case kLambda0:
          if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
            registryMC.fill(HIST("Lambda_generated_MB"), genMultiplicity, particle.pt());
            if (hasReco) {
              registryMC.fill(HIST("Lambda_generated_w_reco_MB"), genMultiplicity, particle.pt());
            }
          }
          break;
        case kLambda0Bar:
          if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
            registryMC.fill(HIST("AntiLambda_generated_MB"), genMultiplicity, particle.pt());
            if (hasReco) {
              registryMC.fill(HIST("AntiLambda_generated_w_reco_MB"), genMultiplicity, particle.pt());
            }
          }
          break;
        case kXiMinus:
          if (particleOfInterestDict[ParticleOfInterest::kCascades] || calculateFeeddownMatrix) {
            registryMC.fill(HIST("XiNeg_generated_MB"), genMultiplicity, particle.pt());
          }
          if (particleOfInterestDict[ParticleOfInterest::kCascades] && hasReco) {
            registryMC.fill(HIST("XiNeg_generated_w_reco_MB"), genMultiplicity, particle.pt());
          }
          break;
        case kXiPlusBar:
          if (particleOfInterestDict[ParticleOfInterest::kCascades] || calculateFeeddownMatrix) {
            registryMC.fill(HIST("XiPos_generated_MB"), genMultiplicity, particle.pt());
          }
          if (particleOfInterestDict[ParticleOfInterest::kCascades] && hasReco) {
            registryMC.fill(HIST("XiPos_generated_w_reco_MB"), genMultiplicity, particle.pt());
          }
          break;
        case kOmegaMinus:
          if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
            registryMC.fill(HIST("OmegaNeg_generated_MB"), genMultiplicity, particle.pt());
            if (hasReco) {
              registryMC.fill(HIST("OmegaNeg_generated_w_reco_MB"), genMultiplicity, particle.pt());
            }
          }
          break;
        case kOmegaPlusBar:
          if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
            registryMC.fill(HIST("OmegaPos_generated_MB"), genMultiplicity, particle.pt());
            if (hasReco) {
              registryMC.fill(HIST("OmegaPos_generated_w_reco_MB"), genMultiplicity, particle.pt());
            }
          }
          break;
        case kPiPlus:
          if (particleOfInterestDict[ParticleOfInterest::kPions]) {
            registryMC.fill(HIST("PionPos_generated_MB"), genMultiplicity, particle.pt());
          }
          break;
        case kKPlus:
          if (particleOfInterestDict[ParticleOfInterest::kKaons]) {
            registryMC.fill(HIST("KaonPos_generated_MB"), genMultiplicity, particle.pt());
          }
          break;
        case kProton:
          if (particleOfInterestDict[ParticleOfInterest::kProtons]) {
            registryMC.fill(HIST("ProtonPos_generated_MB"), genMultiplicity, particle.pt());
          }
          break;
        case kPiMinus:
          if (particleOfInterestDict[ParticleOfInterest::kPions]) {
            registryMC.fill(HIST("PionNeg_generated_MB"), genMultiplicity, particle.pt());
          }
          break;
        case kKMinus:
          if (particleOfInterestDict[ParticleOfInterest::kKaons]) {
            registryMC.fill(HIST("KaonNeg_generated_MB"), genMultiplicity, particle.pt());
          }
          break;
        case kProtonBar:
          if (particleOfInterestDict[ParticleOfInterest::kProtons]) {
            registryMC.fill(HIST("ProtonNeg_generated_MB"), genMultiplicity, particle.pt());
          }
          break;
        default:
          break;
      }
    }
  }

  // Fill Minimum Bias histograms
  template <typename MCRecoCollision, typename V0PerColl, typename CascPerColl, typename TracksPerColl>
  void FillMBEventHistoMCREC(const MCRecoCollision& collision,
                             aod::McParticles const& mcParticles,
                             V0PerColl const& v0sPerColl,
                             CascPerColl const& cascPerColl,
                             TracksPerColl const& tracksPerColl,
                             const double& multiplicity)
  {
    // V0 particles
    if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
      for (const auto& v0 : v0sPerColl) {
        const auto& pos = v0.template posTrack_as<DaughterTracksMC>();
        const auto& neg = v0.template negTrack_as<DaughterTracksMC>();
        TVector3 v0dir(v0.px(), v0.py(), v0.pz());

        int mcV0Id = -1;
        if (useBuilderMcMatching) {
          // MC particle associated to the V0 by the strangeness builder (McV0Labels): common origin of the two daughters.
          // If a daughter pion decays to a muon (pi -> mu + nu), the muon is traced back to the V0
          // (builder option v0BuilderOpts.mc_treatPiToMuDecays, on by default)
          if (!v0.has_mcParticle())
            continue;
          mcV0Id = v0.mcParticleId();
        } else {
          // Old method: common direct mother of the two daughters (V0s with a pi -> mu + nu decay are lost)
          // Get MC particles
          if (!pos.has_mcParticle() || !neg.has_mcParticle())
            continue;
          auto posParticle = pos.template mcParticle_as<aod::McParticles>();
          auto negParticle = neg.template mcParticle_as<aod::McParticles>();
          if (!posParticle.has_mothers() || !negParticle.has_mothers())
            continue;

          // Get Mothers
          auto motherPos = mcParticles.iteratorAt(posParticle.mothersIds()[0]);
          auto motherNeg = mcParticles.iteratorAt(negParticle.mothersIds()[0]);
          if (motherPos != motherNeg)
            continue;
          mcV0Id = motherPos.globalIndex();
        }
        const auto& mcV0 = mcParticles.iteratorAt(mcV0Id);
        // Debug: uncomment to compare the two MC matching methods (useBuilderMcMatching)
        // LOG(info) << "[McMatching] V0_MB collision=" << collision.globalIndex() << " candidate=" << v0.globalIndex()
        //           << " mcId=" << mcV0Id << " pdg=" << mcV0.pdgCode()
        //           << " pdgPos=" << pos.template mcParticle_as<aod::McParticles>().pdgCode()
        //           << " pdgNeg=" << neg.template mcParticle_as<aod::McParticles>().pdgCode();

        if (std::abs(mcV0.eta()) > 0.8)
          continue;

        // Vertex position vector
        TVector3 vtxPos(collision.posX(), collision.posY(), collision.posZ());

        bool passedLambda = false;     // true if Lambda selections are passed
        bool passedAntiLambda = false; // true if AntiLambda selections are passed

        // K0s
        if (passedK0ShortSelection(v0, pos, neg, vtxPos) &&
            mcV0.pdgCode() == kK0Short &&
            passedRapidityCut(v0.yK0Short(), configV0.rapidityMax)) {
          registryMC.fill(HIST("K0s_reconstructed_MB_incl"), multiplicity, v0.pt());
        }
        // Lambda
        if (passedLambdaSelection(v0, pos, neg, vtxPos) &&
            mcV0.pdgCode() == kLambda0 &&
            passedRapidityCut(v0.yLambda(), configV0.rapidityMax)) {
          registryMC.fill(HIST("Lambda_reconstructed_MB_incl"), multiplicity, v0.pt());
          passedLambda = true;
        }
        // AntiLambda
        if (passedAntiLambdaSelection(v0, pos, neg, vtxPos) &&
            mcV0.pdgCode() == kLambda0Bar &&
            passedRapidityCut(v0.yLambda(), configV0.rapidityMax)) {
          registryMC.fill(HIST("AntiLambda_reconstructed_MB_incl"), multiplicity, v0.pt());
          passedAntiLambda = true;
        }

        if (calculateFeeddownMatrix) {
          double ptGen = mcV0.pt();
          fillFeeddownMatrix(v0, ptGen, multiplicity, passedLambda, passedAntiLambda);
        }

        if (!mcV0.isPhysicalPrimary())
          continue;

        // Rapidity generated particle
        double yGen = mcV0.y();

        // Histograms below are filled only for PhysicalPrimary particles
        // K0s (primary)
        if (mcV0.pdgCode() == kK0Short) {
          if (passedRapidityCut(yGen, configV0.rapidityMax)) {
            registryMC.fill(HIST("K0s_gen_recoEvent_MB"), multiplicity, v0.pt());
          }
          if (passedK0ShortSelection(v0, pos, neg, vtxPos) && passedRapidityCut(v0.yK0Short(), configV0.rapidityMax)) {
            registryMC.fill(HIST("K0s_reconstructed_MB"), multiplicity, v0.pt());
          }
        }
        // Lambda (primary)
        if (mcV0.pdgCode() == kLambda0) {
          if (passedRapidityCut(yGen, configV0.rapidityMax)) {
            registryMC.fill(HIST("Lambda_gen_recoEvent_MB"), multiplicity, v0.pt());
          }
          if (passedLambdaSelection(v0, pos, neg, vtxPos) && passedRapidityCut(v0.yLambda(), configV0.rapidityMax)) {
            registryMC.fill(HIST("Lambda_reconstructed_MB"), multiplicity, v0.pt());
          }
        }
        // AntiLambda (primary)
        if (mcV0.pdgCode() == kLambda0Bar) {
          if (passedRapidityCut(yGen, configV0.rapidityMax)) {
            registryMC.fill(HIST("AntiLambda_gen_recoEvent_MB"), multiplicity, v0.pt());
          }
          if (passedAntiLambdaSelection(v0, pos, neg, vtxPos) && passedRapidityCut(v0.yLambda(), configV0.rapidityMax)) {
            registryMC.fill(HIST("AntiLambda_reconstructed_MB"), multiplicity, v0.pt());
          }
        }
      }
    }

    // Cascades
    if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
      for (const auto& casc : cascPerColl) {
        auto bach = casc.template bachelor_as<DaughterTracksMC>();
        auto pos = casc.template posTrack_as<DaughterTracksMC>();
        auto neg = casc.template negTrack_as<DaughterTracksMC>();

        int mcCascId = -1;
        if (useBuilderMcMatching) {
          // MC particle associated to the cascade by the strangeness builder (McCascLabels). pi -> mu + nu decays are traced back
          // (builder option cascadeBuilderOpts.mc_treatPiToMuDecays, on by default).
          // It is a Xi or Omega only if the V0 and the bachelor come from the same cascade (otherwise it is the V0 itself)
          if (!casc.has_mcParticle())
            continue;
          mcCascId = casc.mcParticleId();
        } else {
          // Old method: direct mother of the bachelor
          // Get MC particles
          if (!bach.has_mcParticle() || !pos.has_mcParticle() || !neg.has_mcParticle())
            continue;
          auto posParticle = pos.template mcParticle_as<aod::McParticles>();
          auto negParticle = neg.template mcParticle_as<aod::McParticles>();
          auto bachParticle = bach.template mcParticle_as<aod::McParticles>();
          if (!posParticle.has_mothers() || !negParticle.has_mothers() || !bachParticle.has_mothers())
            continue;

          // Select particles originating from the same parent
          auto motherPos = mcParticles.iteratorAt(posParticle.mothersIds()[0]);
          auto motherNeg = mcParticles.iteratorAt(negParticle.mothersIds()[0]);
          auto motherBach = mcParticles.iteratorAt(bachParticle.mothersIds()[0]);
          if (motherPos != motherNeg)
            continue;
          if (std::abs(motherPos.pdgCode()) != kLambda0)
            continue;
          mcCascId = motherBach.globalIndex();
        }
        const auto& mcCasc = mcParticles.iteratorAt(mcCascId);
        // Debug: uncomment to compare the two MC matching methods (useBuilderMcMatching)
        // LOG(info) << "[McMatching] Casc_MB collision=" << collision.globalIndex() << " candidate=" << casc.globalIndex()
        //           << " mcId=" << mcCascId << " pdg=" << mcCasc.pdgCode()
        //           << " pdgPos=" << pos.template mcParticle_as<aod::McParticles>().pdgCode()
        //           << " pdgNeg=" << neg.template mcParticle_as<aod::McParticles>().pdgCode()
        //           << " pdgBach=" << bach.template mcParticle_as<aod::McParticles>().pdgCode();
        if (std::abs(mcCasc.eta()) > 0.8)
          continue;

        // Xi+
        if (passedXiSelection(casc, pos, neg, bach, collision) && bach.sign() > 0 &&
            mcCasc.pdgCode() == kXiPlusBar &&
            passedRapidityCut(casc.yXi(), configV0.rapidityMax)) {
          registryMC.fill(HIST("XiPos_reconstructed_MB_incl"), multiplicity, casc.pt());
        }
        // Xi-
        if (passedXiSelection(casc, pos, neg, bach, collision) && bach.sign() < 0 &&
            mcCasc.pdgCode() == kXiMinus &&
            passedRapidityCut(casc.yXi(), configV0.rapidityMax)) {
          registryMC.fill(HIST("XiNeg_reconstructed_MB_incl"), multiplicity, casc.pt());
        }
        // Omega+
        if (passedOmegaSelection(casc, pos, neg, bach, collision) && bach.sign() > 0 &&
            mcCasc.pdgCode() == kOmegaPlusBar &&
            passedRapidityCut(casc.yOmega(), configV0.rapidityMax)) {
          registryMC.fill(HIST("OmegaPos_reconstructed_MB_incl"), multiplicity, casc.pt());
        }
        // Omega-
        if (passedOmegaSelection(casc, pos, neg, bach, collision) && bach.sign() < 0 &&
            mcCasc.pdgCode() == kOmegaMinus &&
            passedRapidityCut(casc.yOmega(), configV0.rapidityMax)) {
          registryMC.fill(HIST("OmegaNeg_reconstructed_MB_incl"), multiplicity, casc.pt());
        }

        if (!mcCasc.isPhysicalPrimary())
          continue;

        // Rapidity generated particle
        double yGen = mcCasc.y();

        // Histograms below are filled only for PhysicalPrimary particles
        // Xi+ (primary)
        if (mcCasc.pdgCode() == kXiPlusBar) {
          if (passedRapidityCut(yGen, configV0.rapidityMax)) {
            registryMC.fill(HIST("XiPos_gen_recoEvent_MB"), multiplicity, casc.pt());
          }
          if (passedXiSelection(casc, pos, neg, bach, collision) && bach.sign() > 0 &&
              passedRapidityCut(casc.yXi(), configV0.rapidityMax)) {
            registryMC.fill(HIST("XiPos_reconstructed_MB"), multiplicity, casc.pt());
          }
        }
        // Xi- (primary)
        if (mcCasc.pdgCode() == kXiMinus) {
          if (passedRapidityCut(yGen, configV0.rapidityMax)) {
            registryMC.fill(HIST("XiNeg_gen_recoEvent_MB"), multiplicity, casc.pt());
          }
          if (passedXiSelection(casc, pos, neg, bach, collision) && bach.sign() < 0 &&
              passedRapidityCut(casc.yXi(), configV0.rapidityMax)) {
            registryMC.fill(HIST("XiNeg_reconstructed_MB"), multiplicity, casc.pt());
          }
        }
        // Omega+ (primary)
        if (mcCasc.pdgCode() == kOmegaPlusBar) {
          if (passedRapidityCut(yGen, configV0.rapidityMax)) {
            registryMC.fill(HIST("OmegaPos_gen_recoEvent_MB"), multiplicity, casc.pt());
          }
          if (passedOmegaSelection(casc, pos, neg, bach, collision) && bach.sign() > 0 &&
              passedRapidityCut(casc.yOmega(), configV0.rapidityMax)) {
            registryMC.fill(HIST("OmegaPos_reconstructed_MB"), multiplicity, casc.pt());
          }
        }
        // Omega- (primary)
        if (mcCasc.pdgCode() == kOmegaMinus) {
          if (passedRapidityCut(yGen, configV0.rapidityMax)) {
            registryMC.fill(HIST("OmegaNeg_gen_recoEvent_MB"), multiplicity, casc.pt());
          }
          if (passedOmegaSelection(casc, pos, neg, bach, collision) && bach.sign() < 0 &&
              passedRapidityCut(casc.yOmega(), configV0.rapidityMax)) {
            registryMC.fill(HIST("OmegaNeg_reconstructed_MB"), multiplicity, casc.pt());
          }
        }
      }
    }

    if (particleOfInterestDict[ParticleOfInterest::kPions] ||
        particleOfInterestDict[ParticleOfInterest::kKaons] ||
        particleOfInterestDict[ParticleOfInterest::kProtons]) {
      for (const auto& trk : tracksPerColl) {

        if (!trk.has_mcParticle()) {
          continue;
        }
        if (!passedSingleTrackSelection(trk)) {
          continue;
        }
        const auto& mcParticle = trk.template mcParticle_as<aod::McParticles>();
        if (!mcParticle.isPhysicalPrimary()) {
          continue;
        }

        if (std::abs(mcParticle.eta()) > 0.8) {
          continue;
        }

        switch (mcParticle.pdgCode()) {
          case kPiPlus:
            if (particleOfInterestDict[ParticleOfInterest::kPions]) {
              registryMC.fill(HIST("PionPos_reconstructed_MB"), multiplicity, trk.pt());
            }
            break;
          case kPiMinus:
            if (particleOfInterestDict[ParticleOfInterest::kPions]) {
              registryMC.fill(HIST("PionNeg_reconstructed_MB"), multiplicity, trk.pt());
            }
            break;
          case kKPlus:
            if (particleOfInterestDict[ParticleOfInterest::kKaons]) {
              registryMC.fill(HIST("KaonPos_reconstructed_MB"), multiplicity, trk.pt());
            }
            break;
          case kKMinus:
            if (particleOfInterestDict[ParticleOfInterest::kKaons]) {
              registryMC.fill(HIST("KaonNeg_reconstructed_MB"), multiplicity, trk.pt());
            }
            break;
          case kProton:
            if (particleOfInterestDict[ParticleOfInterest::kProtons]) {
              registryMC.fill(HIST("ProtonPos_reconstructed_MB"), multiplicity, trk.pt());
            }
            break;
          case kProtonBar:
            if (particleOfInterestDict[ParticleOfInterest::kProtons]) {
              registryMC.fill(HIST("ProtonNeg_reconstructed_MB"), multiplicity, trk.pt());
            }
            break;
          default:
            break;
        }
      }
    }
  }

  template <typename TV0>
  void fillFeeddownMatrix(const TV0& v0, float pt, float centrality, bool passedLambda, bool passedAntiLambda)
  // Fill feeddown matrix for Lambdas or AntiLambdas
  // Adapted from: PWGLF/Tasks/Strangeness/derivedlambdakzeroanalysis.cxx
  {
    if (!v0.has_mcMotherParticle())
      return; // does not have mother particle in record, skip

    auto v0mother = v0.mcMotherParticle();
    float rapidityXi = 999.;
    if (std::abs(v0mother.pdgCode()) == PDG_t::kXiMinus)
      rapidityXi = RecoDecay::y(std::array{v0mother.px(), v0mother.py(), v0mother.pz()}, o2::constants::physics::MassXiMinus);
    if (std::abs(v0mother.pdgCode()) == o2::constants::physics::Pdg::kXi0)
      rapidityXi = RecoDecay::y(std::array{v0mother.px(), v0mother.py(), v0mother.pz()}, o2::constants::physics::MassXi0);

    if (std::fabs(rapidityXi) > 0.5f)
      return; // not a valid mother rapidity (PDG selection is later)

    // __________________________________________
    if (passedLambda) {
      if (v0mother.isPhysicalPrimary()) {
        if (v0mother.pdgCode() == PDG_t::kXiMinus) {
          registryMC.fill(HIST("h3dLambdaFeeddown"), centrality, pt, std::hypot(v0mother.px(), v0mother.py()));
        }
        if (v0mother.pdgCode() == PDG_t::kXiMinus || v0mother.pdgCode() == o2::constants::physics::Pdg::kXi0) {
          registryMC.fill(HIST("h3dLambdaFeeddownFromXi0"), centrality, pt, std::hypot(v0mother.px(), v0mother.py()));
        }
      }
    }

    if (passedAntiLambda) {
      if (v0mother.isPhysicalPrimary()) {
        if (v0mother.pdgCode() == PDG_t::kXiPlusBar) {
          registryMC.fill(HIST("h3dAntiLambdaFeeddown"), centrality, pt, std::hypot(v0mother.px(), v0mother.py()));
        }
        if (v0mother.pdgCode() == PDG_t::kXiPlusBar || v0mother.pdgCode() == -o2::constants::physics::Pdg::kXi0) {
          registryMC.fill(HIST("h3dAntiLambdaFeeddownFromXi0"), centrality, pt, std::hypot(v0mother.px(), v0mother.py()));
        }
      }
    }
  }

  /**
   * @brief Identifies the index of the common mother for two MC particles.
   *
   * @tparam T Type of the MC particle objects
   * @param posParticle MC particle associated with the positive daughter
   * @param negParticle MC particle associated with the negative daughter
   * @return int The index of the common mother, or -1 if no common mother exists.
   */
  template <typename T>
  int GetCommonMotherId(aod::McParticles const& mcParticles,
                        const T& posParticle, const T& negParticle)
  {
    int motherIdPos = posParticle.mothersIds()[0];
    int motherIdNeg = negParticle.mothersIds()[0];

    const auto& motherPos = mcParticles.iteratorAt(motherIdPos);
    const auto& motherNeg = mcParticles.iteratorAt(motherIdNeg);
    if (motherPos != motherNeg) {
      return -1; // Return -1 if they originate from different parents
    }

    return motherIdPos; // Return mother ID
  }

  /**
   * Returns true if the track is a daughter of the V0 candidate
   * Adapted from: PWGJE/Core/JetV0Utilities.h
   *
   * @param track track that is being checked
   * @param candidate V0 candidate that is being checked
   */
  template <typename T, typename U>
  bool isV0DaughterTrack(T& track, U& candidate)
  {
    if (candidate.posTrackId() == track.globalIndex() || candidate.negTrackId() == track.globalIndex()) {
      return true;
    } else {
      return false;
    }
  }

  /**
   * @brief Add V0s as input for the jet finder algorithm in DATA
   *
   * @tparam Track
   * @tparam V0PerColl The container type holding the sliced V0 candidates for the current collision.
   *
   * @param[in,out] fjInput Vector of FastJet PseudoJets where valid V0s will be appended.
   * @param[in]     fjTracks Vector containing tracks already selected for jet finder input.
   * @param[in]     v0sPerColl V0 candidates belonging to this specific collision.
   * @param[in]     vtxPos TVector3 object representing the vertex position.
   */
  template <typename Track, typename V0PerColl>
  void AddV0sForJetReconstructionData(std::vector<fastjet::PseudoJet>& fjInput,
                                      const std::vector<Track>& fjTracks,
                                      V0PerColl const& v0sPerColl,
                                      const TVector3& vtxPos)
  {
    // Vector of labels: if true remove the element from fjInput
    std::vector<bool> isTrackReplaced(fjTracks.size(), false);
    std::vector<fastjet::PseudoJet> v0PseudoJets; // V0s to use as input for jet finder

    for (const auto& v0 : v0sPerColl) {
      const auto& pos = v0.template posTrack_as<DaughterTracks>();
      const auto& neg = v0.template negTrack_as<DaughterTracks>();

      bool isK0S = false, isLambda = false, isAntiLambda = false;
      // K0s
      if (passedK0ShortSelection(v0, pos, neg, vtxPos)) {
        // LOG(info) << "[AddV0sForJetReconstructionData] Add K0S as input for jet finder.";
        double energy = GetEnergy(v0.px(), v0.py(), v0.pz(), o2::constants::physics::MassK0Short);
        fastjet::PseudoJet fourMomentum(v0.px(), v0.py(), v0.pz(), energy);
        v0PseudoJets.emplace_back(fourMomentum);
        isK0S = true;
      }
      // Lambda
      if (passedLambdaSelection(v0, pos, neg, vtxPos)) {
        // LOG(info) << "[AddV0sForJetReconstructionData] Add Lambda as input for jet finder.";
        double energy = GetEnergy(v0.px(), v0.py(), v0.pz(), o2::constants::physics::MassLambda0);
        fastjet::PseudoJet fourMomentum(v0.px(), v0.py(), v0.pz(), energy);
        v0PseudoJets.emplace_back(fourMomentum);
        isLambda = true;
      }
      // AntiLambda
      if (passedAntiLambdaSelection(v0, pos, neg, vtxPos)) {
        // LOG(info) << "[AddV0sForJetReconstructionData] Add AntiLambda as input for jet finder.";
        double energy = GetEnergy(v0.px(), v0.py(), v0.pz(), o2::constants::physics::MassLambda0Bar);
        fastjet::PseudoJet fourMomentum(v0.px(), v0.py(), v0.pz(), energy);
        v0PseudoJets.emplace_back(fourMomentum);
        isAntiLambda = true;
      }

      // Exclude daughter tracks in case a V0 is found
      bool isV0 = isK0S || isLambda || isAntiLambda;
      if (!isV0)
        continue;
      for (uint64_t i = 0; i < fjTracks.size(); ++i) {
        if (isV0DaughterTrack(fjTracks[i], v0)) {
          // LOG(info) << "[AddV0sForJetReconstructionData] V0 daughter track found in fjTracks.";
          isTrackReplaced[i] = true;
        }
      }
    }

    std::vector<fastjet::PseudoJet> cleanFjInput;
    cleanFjInput.reserve(fjInput.size());
    for (uint64_t i = 0; i < fjInput.size(); ++i) {
      if (!isTrackReplaced[i])
        cleanFjInput.push_back(fjInput[i]);
    }
    for (const auto& v0pj : v0PseudoJets) {
      cleanFjInput.push_back(v0pj);
    }
    // LOG(info) << "[AddV0sForJetReconstructionData] Size fjInput: " << fjInput.size();
    fjInput = std::move(cleanFjInput);
    // LOG(info) << "[AddV0sForJetReconstructionData] Size fjInput dopo move: " << fjInput.size();
  }

  /**
   * @brief Add V0s as input for the jet finder algorithm in MC reco (detector level)
   *
   * @tparam Track
   * @tparam V0PerColl The container type holding the sliced V0 candidates for the current collision.
   *
   * @param[in,out] fjInput Vector of FastJet PseudoJets where valid V0s will be appended.
   * @param[in]     fjTracks Vector containing tracks already selected for jet finder input.
   * @param[in]     v0sPerColl Sliced V0 candidates belonging to this specific collision.
   * @param[in]     mcParticles Global MC particles table used to look up mother particle truth information.
   * @param[in]     vtxPos TVector3 object representing the vertex position.
   */
  template <typename Track, typename V0PerColl>
  void AddV0sForJetReconstructionMCD(std::vector<fastjet::PseudoJet>& fjInput,
                                     const std::vector<Track>& fjTracks,
                                     V0PerColl const& v0sPerColl,
                                     aod::McParticles const& mcParticles,
                                     const TVector3& vtxPos)
  {
    // Vector of labels: if true remove the element from fjInput
    std::vector<bool> isTrackReplaced(fjTracks.size(), false);
    std::vector<fastjet::PseudoJet> v0PseudoJets; // V0s to use as input for jet finder

    for (const auto& v0 : v0sPerColl) {
      const auto& pos = v0.template posTrack_as<DaughterTracksMC>();
      const auto& neg = v0.template negTrack_as<DaughterTracksMC>();

      int mcV0Id = -1;
      if (useBuilderMcMatching) {
        // MC particle associated to the V0 by the strangeness builder (McV0Labels): common origin of the two daughters.
        // If a daughter pion decays to a muon (pi -> mu + nu), the muon is traced back to the V0
        // (builder option v0BuilderOpts.mc_treatPiToMuDecays, on by default)
        if (!v0.has_mcParticle())
          continue;
        mcV0Id = v0.mcParticleId();
      } else {
        // Old method: common direct mother of the two daughters (V0s with a pi -> mu + nu decay are lost)
        // Get MC particles
        if (!pos.has_mcParticle() || !neg.has_mcParticle()) {
          continue;
        }
        const auto& posParticle = pos.template mcParticle_as<aod::McParticles>();
        const auto& negParticle = neg.template mcParticle_as<aod::McParticles>();
        if (!posParticle.has_mothers() || !negParticle.has_mothers()) {
          continue;
        }

        // Select particles originating from the same parent
        mcV0Id = GetCommonMotherId(mcParticles, posParticle, negParticle);
        if (mcV0Id < 0)
          continue; // if mcV0Id is -1, it means no common mother was found
      }
      const auto& mcV0 = mcParticles.iteratorAt(mcV0Id);
      const bool isPhysPrim = mcV0.isPhysicalPrimary();
      int pdgParent = mcV0.pdgCode();
      // Debug: uncomment to compare the two MC matching methods (useBuilderMcMatching)
      // LOG(info) << "[McMatching] V0_jetRec collision=" << v0.collisionId() << " candidate=" << v0.globalIndex()
      //           << " mcId=" << mcV0Id << " pdg=" << pdgParent << " isPhysPrim=" << isPhysPrim
      //           << " pdgPos=" << pos.template mcParticle_as<aod::McParticles>().pdgCode()
      //           << " pdgNeg=" << neg.template mcParticle_as<aod::McParticles>().pdgCode();

      /// NOTE: V0s are required to be primary particles;
      bool isK0S = false, isLambda = false, isAntiLambda = false;
      // K0s
      if (passedK0ShortSelection(v0, pos, neg, vtxPos) && pdgParent == kK0Short && isPhysPrim) {
        // LOG(info) << "[AddV0sForJetReconstructionMCD] Add K0S as input for jet finder.";
        double energy = GetEnergy(v0.px(), v0.py(), v0.pz(), o2::constants::physics::MassK0Short);
        fastjet::PseudoJet fourMomentum(v0.px(), v0.py(), v0.pz(), energy);
        v0PseudoJets.emplace_back(fourMomentum);
        isK0S = true;
      }
      // Lambda
      if (passedLambdaSelection(v0, pos, neg, vtxPos) && pdgParent == kLambda0 && isPhysPrim) {
        // LOG(info) << "[AddV0sForJetReconstructionMCD] Add Lambda as input for jet finder.";
        double energy = GetEnergy(v0.px(), v0.py(), v0.pz(), o2::constants::physics::MassLambda0);
        fastjet::PseudoJet fourMomentum(v0.px(), v0.py(), v0.pz(), energy);
        v0PseudoJets.emplace_back(fourMomentum);
        isLambda = true;
      }
      // AntiLambda
      if (passedAntiLambdaSelection(v0, pos, neg, vtxPos) && pdgParent == kLambda0Bar && isPhysPrim) {
        // LOG(info) << "[AddV0sForJetReconstructionMCD] Add AntiLambda as input for jet finder.";
        double energy = GetEnergy(v0.px(), v0.py(), v0.pz(), o2::constants::physics::MassLambda0Bar);
        fastjet::PseudoJet fourMomentum(v0.px(), v0.py(), v0.pz(), energy);
        v0PseudoJets.emplace_back(fourMomentum);
        isAntiLambda = true;
      }

      // Exclude daughter tracks in case a V0 is found
      bool isV0 = isK0S || isLambda || isAntiLambda;
      if (!isV0)
        continue;
      for (uint64_t i = 0; i < fjTracks.size(); ++i) {
        if (isV0DaughterTrack(fjTracks[i], v0)) {
          // LOG(info) << "[AddV0sForJetReconstructionMCD] V0 daughter track found in fjTracks.";
          isTrackReplaced[i] = true;
        }
      }
    }

    std::vector<fastjet::PseudoJet> cleanFjInput;
    cleanFjInput.reserve(fjInput.size());
    for (uint64_t i = 0; i < fjInput.size(); ++i) {
      if (!isTrackReplaced[i])
        cleanFjInput.push_back(fjInput[i]);
    }
    for (const auto& v0pj : v0PseudoJets) {
      cleanFjInput.push_back(v0pj);
    }
    // LOG(info) << "[AddV0sForJetReconstructionMCD] Size fjInput: " << fjInput.size();
    fjInput = std::move(cleanFjInput);
    // LOG(info) << "[AddV0sForJetReconstructionMCD] Size fjInput dopo move: " << fjInput.size();
  }

  /**
   * @brief Add V0s as input for the jet finder algorithm at Particle Level (MC Generated)
   *
   * @tparam McParticleType
   * @tparam ParticleColl The container type holding the sliced MC particles.
   *
   * @param[in,out] fjInput Vector of FastJet PseudoJets where V0s will be appended.
   * @param[in]     fjParticleObj Vector containing the MC particles already selected for jet finder input.
   * @param[in]     mcParticlesPerColl MC particles belonging to this specific collision.
   * @param[in]     mcParticles Full McParticles.
   */
  template <typename McParticleType, typename ParticleColl>
  void AddV0sForJetReconstructionMCP(std::vector<fastjet::PseudoJet>& fjInput,
                                     const std::vector<McParticleType>& fjParticleObj,
                                     ParticleColl const& mcParticlesPerColl,
                                     aod::McParticles const& mcParticles)
  {
    std::vector<bool> isTrackReplaced(fjParticleObj.size(), false);
    std::vector<fastjet::PseudoJet> v0PseudoJets;

    // Add V0s to the input list for the jet finder and eventually remove their daughter particles
    for (const auto& p : mcParticlesPerColl) {
      int pdgAbs = std::abs(p.pdgCode());
      /// NOTE: p.isPhysicalPrimary() is required
      if (p.isPhysicalPrimary() && (pdgAbs == kK0Short || pdgAbs == kLambda0)) {
        double mass = (pdgAbs == kK0Short) ? o2::constants::physics::MassK0Short : o2::constants::physics::MassLambda0;
        double energy = std::sqrt(p.p() * p.p() + mass * mass);

        fastjet::PseudoJet pj(p.px(), p.py(), p.pz(), energy);
        pj.set_user_index(p.pdgCode());
        v0PseudoJets.push_back(pj);
        // LOG(info) << "[AddV0sForJetReconstructionMCP] Add V0 as input for jet finder.";
      }
    }

    // Remove V0 daughter particles if already in the input list for the jet finder
    for (uint64_t i = 0; i < fjParticleObj.size(); ++i) {
      const auto& mcPart = fjParticleObj[i];
      if (!mcPart.has_mothers())
        continue;
      auto mother = mcParticles.iteratorAt(mcPart.mothersIds()[0]);
      int motherPdg = std::abs(mother.pdgCode());
      // LOG(info) << "[AddV0sForJetReconstructionMCP] Mother pdg code:" << motherPdg;
      if (motherPdg == kK0Short || motherPdg == kLambda0) {
        isTrackReplaced[i] = true;
        // LOG(info) << "[AddV0sForJetReconstructionMCP] V0 daughter particle found in fjParticleObj.";
      }
    }

    std::vector<fastjet::PseudoJet> cleanFjInput;
    cleanFjInput.reserve(fjInput.size());
    for (uint64_t i = 0; i < fjInput.size(); ++i) {
      if (!isTrackReplaced[i])
        cleanFjInput.push_back(fjInput[i]);
    }
    for (const auto& v0pj : v0PseudoJets) {
      cleanFjInput.push_back(v0pj);
    }
    // LOG(info) << "[AddV0sForJetReconstructionMCP] Size fjInput: " << fjInput.size();
    fjInput = std::move(cleanFjInput);
    // LOG(info) << "[AddV0sForJetReconstructionMCP] Size fjInput dopo move: " << fjInput.size();
  }

  // --- LEVY-TSALLIS ---
  // Implementation adapted from: https://github.com/alisw/AliPhysics/blob/master/PWGLF/SPECTRA/UTILS/SpectraUtils.C
  static double LevyTsallis_Func(const double* x, const double* p)
  {
    double pt = x[0];
    double mass = p[0];
    double mt = std::sqrt(pt * pt + mass * mass);
    double n = p[1];
    double C = p[2];
    double norm = p[3];

    double part1 = (n - 1.) * (n - 2.);
    double part2 = n * C * (n * C + mass * (n - 2.));
    double part3 = part1 / part2;
    double part4 = 1. + (mt - mass) / n / C;
    double part5 = TMath::Power(part4, -n);
    return pt * norm * part3 * part5;
  }
  // --------------------

  /**
   * @brief Inject particles of the thermal toy model into the input list for the jet finder
   * @param[in,out] fjInput  Vector of FastJet PseudoJets where thermal background will be appended.
   * @param[in]     centrality
   * @param[in]     isReco   if true (RECO MC), do not store id -999 with set_user_index()
   */
  void InjectThermalBackground(std::vector<fastjet::PseudoJet>& fjInput, std::vector<fastjet::PseudoJet>& toyTracks, float centrality, bool isReco = false)
  {
    // Fit results of charged-particle spectra in MB OO data using Levy-Tsallis
    static const std::vector<BkgFitParams> bkgTable = {
      // centMin, centMax, mass, n, C, dNch_deta
      {.centMin = 0.0, .centMax = 5.0, .mass = 0.50369, .n = 6.496, .C = 0.1778, .dNch_deta = 126.764},
      {.centMin = 5.0, .centMax = 10.0, .mass = 0.51298, .n = 6.346, .C = 0.1724, .dNch_deta = 105.196},
      {.centMin = 10.0, .centMax = 20.0, .mass = 0.51757, .n = 6.221, .C = 0.1685, .dNch_deta = 86.0196},
      {.centMin = 20.0, .centMax = 30.0, .mass = 0.52036, .n = 6.089, .C = 0.1646, .dNch_deta = 66.2334},
      {.centMin = 30.0, .centMax = 50.0, .mass = 0.52361, .n = 5.927, .C = 0.1594, .dNch_deta = 44.3346},
      {.centMin = 50.0, .centMax = 100.0, .mass = 0.56123, .n = 5.570, .C = 0.1432, .dNch_deta = 24.30225}};
    // {0.0, 100.0, 0.52145, 6.072, 0.1635, 37.8073}

    // Extract parameters for this centrality value
    BkgFitParams currentParams = bkgTable.back(); // fallback to last element
    for (const auto& params : bkgTable) {
      if (centrality >= params.centMin && centrality < params.centMax) {
        currentParams = params;
        break;
      }
    }

    fTsallisToy->SetParameters(currentParams.mass, currentParams.n, currentParams.C, 1.0);

    // Compute number of background particles in the event using poissonian fluctuations
    double etaWindow = std::fabs(configTracks.etaMax - configTracks.etaMin);
    double meanMultiplicity = currentParams.dNch_deta * etaWindow;
    int nBkgParticles = fRng.Poisson(meanMultiplicity);
    if (isReco) {
      registryMC.fill(HIST("thermalToy_nBkg_rec"), centrality, nBkgParticles);
    } else {
      registryMC.fill(HIST("thermalToy_nBkg_gen"), centrality, nBkgParticles);
    }
    // Generation and embedding of background particles
    for (int i = 0; i < nBkgParticles; ++i) {
      // Compute pT using Levy-Tsallis + isotropic background
      double pt = fTsallisToy->GetRandom(&fRng);
      double phi = fRng.Uniform(0.0, TMath::TwoPi());
      double eta = fRng.Uniform(configTracks.etaMin, configTracks.etaMax);

      if (pt < 0.1f)
        continue;

      double px = pt * std::cos(phi);
      double py = pt * std::sin(phi);
      double pz = pt * std::sinh(eta);
      double energy = GetEnergy(px, py, pz, currentParams.mass);
      fastjet::PseudoJet bkgParticle(px, py, pz, energy);

      // ID = -999, to identify these background particles
      if (isReco) {
        registryMC.fill(HIST("thermalToy_pT_rec"), centrality, pt);
      } else {
        bkgParticle.set_user_index(-999);
        registryMC.fill(HIST("thermalToy_pT_gen"), centrality, pt);
      }

      fjInput.push_back(bkgParticle);
      toyTracks.emplace_back(bkgParticle);
    }
  }

  void ProcessJetMatchingFactorized(const std::vector<fastjet::PseudoJet>& jetsGen,
                                    const std::vector<fastjet::PseudoJet>& jetsReco,
                                    float centrality)
  {
    const double maxDeltaR = 0.24;
    std::vector<bool> isRecoJetMatched(jetsReco.size(), false);

    for (const auto& jetGen : jetsGen) {
      registryMC.fill(HIST("hJetPtGenTotal"), centrality, jetGen.pt());
    }

    for (const auto& jetReco : jetsReco) {
      registryMC.fill(HIST("hJetPtRecoTotal"), centrality, jetReco.pt());
    }

    // --- Geometrical matching reco <----> gen
    for (const auto& jetGen : jetsGen) {
      int bestRecoIdx = -1;
      double minDeltaR = maxDeltaR;

      // Search closest jet RECO in (eta,phi) space
      for (uint64_t iReco = 0; iReco < jetsReco.size(); ++iReco) {
        if (isRecoJetMatched[iReco])
          continue;

        double dR = jetGen.delta_R(jetsReco[iReco]);
        if (dR < minDeltaR) {
          minDeltaR = dR;
          bestRecoIdx = iReco;
        }
      }

      if (bestRecoIdx != -1) {
        isRecoJetMatched[bestRecoIdx] = true; // RECO matched

        registryMC.fill(HIST("hDetectorResponse"), centrality, jetGen.pt(), jetsReco[bestRecoIdx].pt());
        registryMC.fill(HIST("hJetPtGenMatched"), centrality, jetGen.pt());
        registryMC.fill(HIST("hJetPtRecoMatched"), centrality, jetsReco[bestRecoIdx].pt());
      }
    }
  }

  // Process data
  void processData(SelCollisions::iterator const& collision, aod::V0Datas const& fullV0s,
                   aod::CascDataExt const& Cascades, DaughterTracks const& tracks,
                   aod::BCsWithTimestamps const&)
  {
    // Vertex position vector
    TVector3 vtxPos(collision.posX(), collision.posY(), collision.posZ());

    // Fill event counter before event selection
    registryData.fill(HIST("number_of_events_data"), 0.5);

    // Get the bunch crossing (BC) information associated with the collision
    auto bc = collision.template bc_as<aod::BCsWithTimestamps>();

    // Initialize CCDB objects using the BC info
    initCCDB(bc);

    // If skimmed processing is enabled, skip this event unless it passes Zorro selection
    if (cfgSkimmedProcessing && !zorro.isSelected(collision.template bc_as<aod::BCsWithTimestamps>().globalBC())) {
      return;
    }

    // Fill event counter after zorro selection
    registryData.fill(HIST("number_of_events_data"), 1.5);

    // Event selection
    if (!collision.sel8())
      return;

    // Fill event counter after sel8 selection
    registryData.fill(HIST("number_of_events_data"), 2.5);

    // Require vertex position within the allowed z range
    if (std::fabs(collision.posZ()) > zVtx)
      return;

    // Fill event counter after z vertex selection
    registryData.fill(HIST("number_of_events_data"), 3.5);

    // Reject collisions associated to the same found BC
    if (requireNoSameBunchPileup && !collision.selection_bit(o2::aod::evsel::kNoSameBunchPileup))
      return;

    // Fill event counter after selection kNoSameBunchPileup
    registryData.fill(HIST("number_of_events_data"), 4.5);

    // Compatible z_vtx from FT0 and from PV
    if (requireGoodZvtxFT0vsPV && !collision.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV))
      return;

    // Fill event counter after selection kIsGoodZvtxFT0vsPV
    registryData.fill(HIST("number_of_events_data"), 5.5);

    // Event multiplicity
    // float centrality;
    // if (centrEstimator == 0) {
    //   centrality = collision.centFT0C();
    // } else {
    //   centrality = collision.centFT0M();
    // }
    // registryData.fill(HIST("number_of_events_vsmultiplicity_MB"), centrality);

    // Loop over reconstructed tracks
    std::vector<fastjet::PseudoJet> fjParticles;
    std::vector<std::decay_t<decltype(*tracks.begin())>> fjTracks;
    for (auto const& track : tracks) {

      // Require that tracks pass selection criteria
      if (!passedTrackSelectionForJetReconstruction(track))
        continue;

      // 4-momentum representation of a particle
      fastjet::PseudoJet fourMomentum(track.px(), track.py(), track.pz(), track.energy(o2::constants::physics::MassPionCharged));
      fjParticles.emplace_back(fourMomentum);
      fjTracks.push_back(track);
    }

    // Include V0s as tracks for jet reconstruction
    if (useV0inJetRec && particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
      AddV0sForJetReconstructionData(fjParticles, fjTracks, fullV0s, vtxPos);
    }
    fjTracks.clear();

    // Reject empty events
    if (fjParticles.size() < 1)
      return;
    registryData.fill(HIST("number_of_events_data"), 6.5);

    // Cluster particles using the anti-kt algorithm
    fastjet::JetDefinition jetDef(fastjet::antikt_algorithm, rJet);
    fastjet::AreaDefinition areaDef(fastjet::active_area, fastjet::GhostedAreaSpec(1.0));
    fastjet::ClusterSequenceArea cs(fjParticles, jetDef, areaDef);
    std::vector<fastjet::PseudoJet> jets = fastjet::sorted_by_pt(cs.inclusive_jets());
    auto [rhoPerp, rhoMPerp] = jetutilities::estimateRhoPerpCone(fjParticles, jets[0], rJet);

    // Event multiplicity
    float multiplicity = NAN;
    if (centrEstimator == 0) {
      multiplicity = collision.centFT0C();
    } else {
      multiplicity = collision.centFT0M();
    }

    if (doPlotRho) {
      auto [rhoMedian, rhoMMedian] = backgroundSub.estimateRhoAreaMedian(fjParticles, true);
      registryData.fill(HIST("rho_perp"), multiplicity, rhoPerp);
      registryData.fill(HIST("rho_median"), multiplicity, rhoMedian);
    }

    // Delta pT distributions with random cone technique
    computeRandomConeDeltaPt(fjParticles, jets, multiplicity, rhoPerp);

    // Jet selection
    bool isAtLeastOneJetSelected = false;
    std::vector<TVector3> selectedJet;
    std::vector<TVector3> ue1;
    std::vector<TVector3> ue2;
    std::vector<TVector3> rcSys1; // randomn cone 1
    std::vector<TVector3> rcSys2; // randomn cone 2
    std::vector<double> jetPt;

    // Loop over reconstructed jets
    for (const auto& jet : jets) {

      // Jet must be fully contained in the acceptance
      if ((std::fabs(jet.eta()) + rJet) > (configTracks.etaMax - deltaEtaEdge))
        continue;

      // Jet pt must be larger than threshold
      auto jetForSub = jet;
      fastjet::PseudoJet jetMinusBkg = backgroundSub.doRhoAreaSub(jetForSub, rhoPerp, rhoMPerp);
      if (jetMinusBkg.pt() < minJetPt)
        continue;
      isAtLeastOneJetSelected = true;

      // Calculation of perpendicular cones
      TVector3 jetAxis(jet.px(), jet.py(), jet.pz());
      TVector3 ueAxis1(0, 0, 0), ueAxis2(0, 0, 0);
      getPerpendicularDirections(jetAxis, ueAxis1, ueAxis2);
      if (ueAxis1.Mag() == 0 || ueAxis2.Mag() == 0) {
        continue;
      }

      TVector3 rcSysAxis1(0, 0, 0), rcSysAxis2(0, 0, 0);
      if (doRandomConeSys) {
        getRandomConeDirections(jet, rcSysAxis1, rcSysAxis2, TMath::Pi() / 3.0, 2.0 * TMath::Pi() / 3.0);
        rcSys1.emplace_back(rcSysAxis1);
        rcSys2.emplace_back(rcSysAxis2);
      }

      // Store jet and UE axes
      selectedJet.emplace_back(jetAxis);
      ue1.emplace_back(ueAxis1);
      ue2.emplace_back(ueAxis2);
      jetPt.emplace_back(jetMinusBkg.pt());
    }
    if (!isAtLeastOneJetSelected)
      return;

    // Fill event counter with events with at least one jet
    registryData.fill(HIST("number_of_events_data"), 7.5);

    // Fill event multiplicity
    registryData.fill(HIST("number_of_events_vsmultiplicity"), multiplicity);
    registryData.fill(HIST("n_jets_vs_mult"), multiplicity, static_cast<int>(selectedJet.size()));

    // Loop over selected jets
    for (int i = 0; i < static_cast<int>(selectedJet.size()); i++) {

      // Fill jet counter
      registryData.fill(HIST("n_jets_vs_mult_pT"), multiplicity, jetPt[i]);

      if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) { // V0s
        for (const auto& v0 : fullV0s) {

          // Get V0 daughters
          const auto& pos = v0.posTrack_as<DaughterTracks>();
          const auto& neg = v0.negTrack_as<DaughterTracks>();
          TVector3 v0dir(v0.px(), v0.py(), v0.pz());

          // Calculate distance from jet and UE axes
          const float deltaEtaJet = v0dir.Eta() - selectedJet[i].Eta();
          const float deltaPhiJet = getDeltaPhi(v0dir.Phi(), selectedJet[i].Phi());
          const float deltaRjet = std::sqrt(deltaEtaJet * deltaEtaJet + deltaPhiJet * deltaPhiJet);
          const float deltaEtaUe1 = v0dir.Eta() - ue1[i].Eta();
          const float deltaPhiUe1 = getDeltaPhi(v0dir.Phi(), ue1[i].Phi());
          const float deltaRue1 = std::sqrt(deltaEtaUe1 * deltaEtaUe1 + deltaPhiUe1 * deltaPhiUe1);
          const float deltaEtaUe2 = v0dir.Eta() - ue2[i].Eta();
          const float deltaPhiUe2 = getDeltaPhi(v0dir.Phi(), ue2[i].Phi());
          const float deltaRue2 = std::sqrt(deltaEtaUe2 * deltaEtaUe2 + deltaPhiUe2 * deltaPhiUe2);

          bool isInRC = false;
          if (doRandomConeSys) {
            const float deltaRrc1 = getDeltaR(v0dir.Eta(), v0dir.Phi(), rcSys1[i].Eta(), rcSys1[i].Phi());
            const float deltaRrc2 = getDeltaR(v0dir.Eta(), v0dir.Phi(), rcSys2[i].Eta(), rcSys2[i].Phi());
            isInRC = (deltaRrc1 < rJet) || (deltaRrc2 < rJet);
          }

          // Fill Armenteros-Podolanski TH2
          // registryQA.fill(HIST("ArmenterosPreSel_DATA"), v0.alpha(), v0.qtarm());

          // K0s
          if (passedK0ShortSelection(v0, pos, neg, vtxPos)) {
            if (deltaRjet < rJet) {
              registryData.fill(HIST("K0s_in_jet"), multiplicity, v0.pt(), v0.mK0Short());
            }
            if (deltaRue1 < rJet || deltaRue2 < rJet) {
              registryData.fill(HIST("K0s_in_ue"), multiplicity, v0.pt(), v0.mK0Short());
            }
            if (doRandomConeSys && isInRC) {
              registryData.fill(HIST("K0s_in_rc"), multiplicity, v0.pt(), v0.mK0Short());
            }
          }
          // Lambda
          if (passedLambdaSelection(v0, pos, neg, vtxPos)) {
            if (deltaRjet < rJet) {
              registryData.fill(HIST("Lambda_in_jet"), multiplicity, v0.pt(), v0.mLambda());
            }
            if (deltaRue1 < rJet || deltaRue2 < rJet) {
              registryData.fill(HIST("Lambda_in_ue"), multiplicity, v0.pt(), v0.mLambda());
            }
            if (doRandomConeSys && isInRC) {
              registryData.fill(HIST("Lambda_in_rc"), multiplicity, v0.pt(), v0.mLambda());
            }
          }
          // AntiLambda
          if (passedAntiLambdaSelection(v0, pos, neg, vtxPos)) {
            if (deltaRjet < rJet) {
              registryData.fill(HIST("AntiLambda_in_jet"), multiplicity, v0.pt(), v0.mAntiLambda());
            }
            if (deltaRue1 < rJet || deltaRue2 < rJet) {
              registryData.fill(HIST("AntiLambda_in_ue"), multiplicity, v0.pt(), v0.mAntiLambda());
            }
            if (doRandomConeSys && isInRC) {
              registryData.fill(HIST("AntiLambda_in_rc"), multiplicity, v0.pt(), v0.mAntiLambda());
            }
          }
        }
      }
      if (particleOfInterestDict[ParticleOfInterest::kCascades]) { // Cascades
        for (const auto& casc : Cascades) {
          // Get cascade daughters
          const auto& bach = casc.bachelor_as<DaughterTracks>();
          const auto& pos = casc.posTrack_as<DaughterTracks>();
          const auto& neg = casc.negTrack_as<DaughterTracks>();
          TVector3 cascadeDir(casc.px(), casc.py(), casc.pz());

          // Calculate distance from jet and UE axes
          const double deltaEtaJet = cascadeDir.Eta() - selectedJet[i].Eta();
          const double deltaPhiJet = getDeltaPhi(cascadeDir.Phi(), selectedJet[i].Phi());
          const double deltaRjet = std::sqrt(deltaEtaJet * deltaEtaJet + deltaPhiJet * deltaPhiJet);
          const double deltaEtaUe1 = cascadeDir.Eta() - ue1[i].Eta();
          const double deltaPhiUe1 = getDeltaPhi(cascadeDir.Phi(), ue1[i].Phi());
          const double deltaRue1 = std::sqrt(deltaEtaUe1 * deltaEtaUe1 + deltaPhiUe1 * deltaPhiUe1);
          const double deltaEtaUe2 = cascadeDir.Eta() - ue2[i].Eta();
          const double deltaPhiUe2 = getDeltaPhi(cascadeDir.Phi(), ue2[i].Phi());
          const double deltaRue2 = std::sqrt(deltaEtaUe2 * deltaEtaUe2 + deltaPhiUe2 * deltaPhiUe2);

          bool isInRC = false;
          if (doRandomConeSys) {
            const float deltaRrc1 = getDeltaR(cascadeDir.Eta(), cascadeDir.Phi(), rcSys1[i].Eta(), rcSys1[i].Phi());
            const float deltaRrc2 = getDeltaR(cascadeDir.Eta(), cascadeDir.Phi(), rcSys2[i].Eta(), rcSys2[i].Phi());
            isInRC = (deltaRrc1 < rJet) || (deltaRrc2 < rJet);
          }

          // Xi+
          if (passedXiSelection(casc, pos, neg, bach, collision) && bach.sign() > 0) {
            const float ctauXi = enableQA ? cascadeProperDecayLength(casc, collision, o2::constants::physics::MassXiMinus) : 0.f;
            if (deltaRjet < rJet) {
              registryData.fill(HIST("XiPos_in_jet"), multiplicity, casc.pt(), casc.mXi());
              if (enableQA)
                registryQA.fill(HIST("Xi_ctau_jet"), ctauXi, casc.mXi());
            }
            if (deltaRue1 < rJet || deltaRue2 < rJet) {
              registryData.fill(HIST("XiPos_in_ue"), multiplicity, casc.pt(), casc.mXi());
              if (enableQA)
                registryQA.fill(HIST("Xi_ctau_ue"), ctauXi, casc.mXi());
            }
            if (doRandomConeSys && isInRC) {
              registryData.fill(HIST("XiPos_in_rc"), multiplicity, casc.pt(), casc.mXi());
            }
          }
          // Xi-
          if (passedXiSelection(casc, pos, neg, bach, collision) && bach.sign() < 0) {
            const float ctauXi = enableQA ? cascadeProperDecayLength(casc, collision, o2::constants::physics::MassXiMinus) : 0.f;
            if (deltaRjet < rJet) {
              registryData.fill(HIST("XiNeg_in_jet"), multiplicity, casc.pt(), casc.mXi());
              if (enableQA)
                registryQA.fill(HIST("Xi_ctau_jet"), ctauXi, casc.mXi());
            }
            if (deltaRue1 < rJet || deltaRue2 < rJet) {
              registryData.fill(HIST("XiNeg_in_ue"), multiplicity, casc.pt(), casc.mXi());
              if (enableQA)
                registryQA.fill(HIST("Xi_ctau_ue"), ctauXi, casc.mXi());
            }
            if (doRandomConeSys && isInRC) {
              registryData.fill(HIST("XiNeg_in_rc"), multiplicity, casc.pt(), casc.mXi());
            }
          }
          // Omega+
          if (passedOmegaSelection(casc, pos, neg, bach, collision) && bach.sign() > 0) {
            const float ctauOmega = enableQA ? cascadeProperDecayLength(casc, collision, o2::constants::physics::MassOmegaMinus) : 0.f;
            if (deltaRjet < rJet) {
              registryData.fill(HIST("OmegaPos_in_jet"), multiplicity, casc.pt(), casc.mOmega());
              if (enableQA)
                registryQA.fill(HIST("Omega_ctau_jet"), ctauOmega, casc.mOmega());
            }
            if (deltaRue1 < rJet || deltaRue2 < rJet) {
              registryData.fill(HIST("OmegaPos_in_ue"), multiplicity, casc.pt(), casc.mOmega());
              if (enableQA)
                registryQA.fill(HIST("Omega_ctau_ue"), ctauOmega, casc.mOmega());
            }
            if (doRandomConeSys && isInRC) {
              registryData.fill(HIST("OmegaPos_in_rc"), multiplicity, casc.pt(), casc.mOmega());
            }
          }
          // Omega-
          if (passedOmegaSelection(casc, pos, neg, bach, collision) && bach.sign() < 0) {
            const float ctauOmega = enableQA ? cascadeProperDecayLength(casc, collision, o2::constants::physics::MassOmegaMinus) : 0.f;
            if (deltaRjet < rJet) {
              registryData.fill(HIST("OmegaNeg_in_jet"), multiplicity, casc.pt(), casc.mOmega());
              if (enableQA)
                registryQA.fill(HIST("Omega_ctau_jet"), ctauOmega, casc.mOmega());
            }
            if (deltaRue1 < rJet || deltaRue2 < rJet) {
              registryData.fill(HIST("OmegaNeg_in_ue"), multiplicity, casc.pt(), casc.mOmega());
              if (enableQA)
                registryQA.fill(HIST("Omega_ctau_ue"), ctauOmega, casc.mOmega());
            }
            if (doRandomConeSys && isInRC) {
              registryData.fill(HIST("OmegaNeg_in_rc"), multiplicity, casc.pt(), casc.mOmega());
            }
          }
        }
      }
      if (particleOfInterestDict[ParticleOfInterest::kPions] ||
          particleOfInterestDict[ParticleOfInterest::kKaons] ||
          particleOfInterestDict[ParticleOfInterest::kProtons]) {
        for (const auto& trk : tracks) {

          if (!passedSingleTrackSelection(trk)) {
            continue;
          }

          const double deltaEtaJet = trk.eta() - selectedJet[i].Eta();
          const double deltaPhiJet = getDeltaPhi(trk.phi(), selectedJet[i].Phi());
          const double deltaRjet = std::sqrt(deltaEtaJet * deltaEtaJet + deltaPhiJet * deltaPhiJet);
          const double deltaEtaUe1 = trk.eta() - ue1[i].Eta();
          const double deltaPhiUe1 = getDeltaPhi(trk.phi(), ue1[i].Phi());
          const double deltaRue1 = std::sqrt(deltaEtaUe1 * deltaEtaUe1 + deltaPhiUe1 * deltaPhiUe1);
          const double deltaEtaUe2 = trk.eta() - ue2[i].Eta();
          const double deltaPhiUe2 = getDeltaPhi(trk.phi(), ue2[i].Phi());
          const double deltaRue2 = std::sqrt(deltaEtaUe2 * deltaEtaUe2 + deltaPhiUe2 * deltaPhiUe2);

          float nsigmaTPC = 0.f;
          float nsigmaTOF = 0.f;

          if (particleOfInterestDict[ParticleOfInterest::kPions]) {
            nsigmaTPC = trk.tpcNSigmaPi();
            nsigmaTOF = trk.tofNSigmaPi();
            if (deltaRjet < rJet) {
              registryData.fill(HIST("Pion_in_jet"), multiplicity, trk.pt() * trk.sign(), nsigmaTPC, nsigmaTOF, trk.dcaXY());
            }
            if (deltaRue1 < rJet || deltaRue2 < rJet) {
              registryData.fill(HIST("Pion_in_ue"), multiplicity, trk.pt() * trk.sign(), nsigmaTPC, nsigmaTOF, trk.dcaXY());
            }
          }
          if (particleOfInterestDict[ParticleOfInterest::kKaons]) {
            nsigmaTPC = trk.tpcNSigmaKa();
            nsigmaTOF = trk.tofNSigmaKa();
            if (deltaRjet < rJet) {
              registryData.fill(HIST("Kaon_in_jet"), multiplicity, trk.pt() * trk.sign(), nsigmaTPC, nsigmaTOF, trk.dcaXY());
            }
            if (deltaRue1 < rJet || deltaRue2 < rJet) {
              registryData.fill(HIST("Kaon_in_ue"), multiplicity, trk.pt() * trk.sign(), nsigmaTPC, nsigmaTOF, trk.dcaXY());
            }
          }
          if (particleOfInterestDict[ParticleOfInterest::kProtons]) {
            nsigmaTPC = trk.tpcNSigmaPr();
            nsigmaTOF = trk.tofNSigmaPr();
            if (deltaRjet < rJet) {
              registryData.fill(HIST("Proton_in_jet"), multiplicity, trk.pt() * trk.sign(), nsigmaTPC, nsigmaTOF, trk.dcaXY());
            }
            if (deltaRue1 < rJet || deltaRue2 < rJet) {
              registryData.fill(HIST("Proton_in_ue"), multiplicity, trk.pt() * trk.sign(), nsigmaTPC, nsigmaTOF, trk.dcaXY());
            }
          }
        }
      }
    }
  }
  PROCESS_SWITCH(StrangenessInJetsIons, processData, "Process data", true);

  // Define per-collision preslices for V0s, cascades, MC particles, and daughter tracks
  Preslice<aod::V0Datas> perCollisionV0 = o2::aod::v0data::collisionId;
  Preslice<aod::CascDataExt> perCollisionCasc = o2::aod::cascade::collisionId;
  Preslice<aod::McParticles> perMCCollision = o2::aod::mcparticle::mcCollisionId;
  Preslice<DaughterTracksMC> perCollisionTrk = o2::aod::track::collisionId;

  void processMCgenerated(soa::Join<aod::McCollisions, aod::McCentFT0Ms, aod::McCentFT0Cs> const& collisions,
                          SimCollisions const& recoCollisions,
                          aod::McParticles const& mcParticles)
  {
    // Define per-event particle containers
    std::vector<fastjet::PseudoJet> fjParticles;
    std::vector<fastjet::PseudoJet> toyTracks;
    std::vector<TVector3> strHadronMomentum;
    std::vector<int> pdg;

    // Jet and area definitions
    fastjet::JetDefinition jetDef(fastjet::antikt_algorithm, rJet);
    fastjet::AreaDefinition areaDef(fastjet::active_area, fastjet::GhostedAreaSpec(1.0));

    // Loop over MC collisions
    for (const auto& collision : collisions) {
      bool hasReco = HasRecoEvent(collision.globalIndex(), recoCollisions);
      /* // Get multiplicity from RECO MC
      // Select RECO collisions for which "mcCollisionsID" = collision.globalIndex()
      float multiplicity = -999;

      // Retrieve multiplicity from the corresponding MC RECO collision
      for (const auto& recoColl : mcRecoCollisions) {
        if (collision.globalIndex() == recoColl.mcCollisionId()) {
          if (!recoColl.has_mcCollision()) {
            continue;
          }

          if (!selectRecoEvent(recoColl))
            continue;

          if (centrEstimator == 0) {
            multiplicity = recoColl.centFT0C();
          } else {
            multiplicity = recoColl.centFT0M();
          }
          // LOGF(info, "  MC GEN index:  %d", collision.globalIndex());
          // LOGF(info, "  MC RECO index: %d", recoColl.mcCollisionId());
          // LOGF(info, "  multiplicity:  %f", multiplicity);
          break;
        }
      }

      if (multiplicity == -999)
        continue; */

      // Clear containers at the start of the event loop
      fjParticles.clear();
      toyTracks.clear();
      strHadronMomentum.clear();
      pdg.clear();

      // Fill event counter before any selection
      registryMC.fill(HIST("number_of_events_mc_gen"), 0.5);

      // Require vertex position within the allowed z range
      if (std::fabs(collision.posZ()) > zVtx)
        continue;

      // Fill event counter after selection on z-vertex
      registryMC.fill(HIST("number_of_events_mc_gen"), 1.5);

      // Multiplicity of generated event retrived from corresponding MC RECO collision
      // float genMultiplicity = multiplicity;

      // Multiplicity of generated event
      float genMultiplicity = NAN;
      if (centrEstimator == 0) {
        genMultiplicity = collision.centFT0C();
      } else {
        genMultiplicity = collision.centFT0M();
      }
      registryMC.fill(HIST("number_of_events_vsmultiplicity_gen_MB"), genMultiplicity);
      if (hasReco)
        registryMC.fill(HIST("number_of_events_vsmultiplicity_gen_w_reco_MB"), genMultiplicity);

      // MC particles per collision
      auto mcParticlesPerColl = mcParticles.sliceBy(perMCCollision, collision.globalIndex());

      // Loop over all MC particles and select physical primaries within acceptance
      std::vector<std::decay_t<decltype(*mcParticlesPerColl.begin())>> fjParticleObj;
      for (const auto& particle : mcParticlesPerColl) {
        // Store properties of strange hadrons
        int pdgAbs = std::abs(particle.pdgCode());
        if (particle.isPhysicalPrimary() && (pdgAbs == kK0Short || pdgAbs == kLambda0 || pdgAbs == kXiMinus || pdgAbs == kOmegaMinus)) { // TODO: add protons, kaons, pions
          pdg.emplace_back(particle.pdgCode());
          strHadronMomentum.emplace_back(particle.px(), particle.py(), particle.pz());
        }

        double minPtParticle = 0.1f;
        if (particle.eta() < configTracks.etaMin || particle.eta() > configTracks.etaMax || particle.pt() < minPtParticle)
          continue;

        FillMBEventHistoMCGEN(particle, genMultiplicity, hasReco);

        // Select physical primary particles or HF decay products
        if (!isPhysicalPrimaryOrFromHF(particle, mcParticles))
          continue;

        // Build 4-momentum assuming charged pion mass
        static constexpr float kMassPionChargedSquared = o2::constants::physics::MassPionCharged * o2::constants::physics::MassPionCharged;
        const double energy = std::sqrt(particle.p() * particle.p() + kMassPionChargedSquared);
        fastjet::PseudoJet fourMomentum(particle.px(), particle.py(), particle.pz(), energy);
        fourMomentum.set_user_index(particle.pdgCode());
        fjParticles.emplace_back(fourMomentum);
        fjParticleObj.push_back(particle);
      }

      if (useV0inJetRec && particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
        AddV0sForJetReconstructionMCP(fjParticles, fjParticleObj, mcParticlesPerColl, mcParticles);
      }

      if (doThermalToyModel)
        InjectThermalBackground(fjParticles, toyTracks, genMultiplicity);

      // Skip events with no particles
      if (fjParticles.size() < 1)
        continue;
      registryMC.fill(HIST("number_of_events_mc_gen"), 2.5);

      // Cluster MC particles into jets using anti-kt algorithm
      fastjet::ClusterSequenceArea cs(fjParticles, jetDef, areaDef);
      std::vector<fastjet::PseudoJet> jets = fastjet::sorted_by_pt(cs.inclusive_jets());

      // Estimate background energy density (rho) in perpendicular cone
      auto [rhoPerp, rhoMPerp] = jetutilities::estimateRhoPerpCone(fjParticles, jets[0], rJet);

      // Delta pT distributions with random cone technique
      computeRandomConeDeltaPt(fjParticles, jets, genMultiplicity, rhoPerp, 1);

      // Loop over clustered jets
      int countSelJet = 0; // number of selected jets
      for (const auto& jet : jets) {

        // Jet must be fully contained in acceptance
        if ((std::fabs(jet.eta()) + rJet) > (configTracks.etaMax - deltaEtaEdge))
          continue;

        // Subtract background energy from jet
        auto jetForSub = jet;
        fastjet::PseudoJet jetMinusBkg = backgroundSub.doRhoAreaSub(jetForSub, rhoPerp, rhoMPerp);

        // Apply jet pT threshold
        if (jetMinusBkg.pt() < minJetPt)
          continue;
        countSelJet++;
        registryMC.fill(HIST("number_of_events_mc_gen"), 3.5);
        registryMC.fill(HIST("number_of_events_vsmultiplicity_gen"), genMultiplicity);
        if (hasReco)
          registryMC.fill(HIST("number_of_events_vsmultiplicity_gen_w_reco"), genMultiplicity);

        // Fill jet counter
        registryMC.fill(HIST("n_jets_vs_mult_pT_mc_gen"), genMultiplicity, jetMinusBkg.pt());

        // Set up two perpendicular cone axes for underlying event estimation
        TVector3 jetAxis(jet.px(), jet.py(), jet.pz());
        double coneRadius = std::sqrt(jet.area() / PI); // TODO: replace with rJet (similar results)
        TVector3 ueAxis1(0, 0, 0), ueAxis2(0, 0, 0);
        getPerpendicularDirections(jetAxis, ueAxis1, ueAxis2);
        if (ueAxis1.Mag() == 0 || ueAxis2.Mag() == 0) {
          continue;
        }

        TVector3 rcSysAxis1(0, 0, 0), rcSysAxis2(0, 0, 0);
        if (doRandomConeSys) {
          getRandomConeDirections(jet, rcSysAxis1, rcSysAxis2, TMath::Pi() / 3.0, 2.0 * TMath::Pi() / 3.0);
        }

        // Loop over strange hadrons
        int index = -1;
        for (const auto& hadron : strHadronMomentum) {
          // Particle index
          index++;

          // Compute distance of particles from jet and UE axes
          double deltaEtaJet = hadron.Eta() - jetAxis.Eta();
          double deltaPhiJet = getDeltaPhi(hadron.Phi(), jetAxis.Phi());
          double deltaRJet = std::sqrt(deltaEtaJet * deltaEtaJet + deltaPhiJet * deltaPhiJet);
          double deltaEtaUe1 = hadron.Eta() - ueAxis1.Eta();
          double deltaPhiUe1 = getDeltaPhi(hadron.Phi(), ueAxis1.Phi());
          double deltaRUe1 = std::sqrt(deltaEtaUe1 * deltaEtaUe1 + deltaPhiUe1 * deltaPhiUe1);
          double deltaEtaUe2 = hadron.Eta() - ueAxis2.Eta();
          double deltaPhiUe2 = getDeltaPhi(hadron.Phi(), ueAxis2.Phi());
          double deltaRUe2 = std::sqrt(deltaEtaUe2 * deltaEtaUe2 + deltaPhiUe2 * deltaPhiUe2);

          bool isInRC = false;
          if (doRandomConeSys) {
            const float deltaRrc1 = getDeltaR(hadron.Eta(), hadron.Phi(), rcSysAxis1.Eta(), rcSysAxis1.Phi());
            const float deltaRrc2 = getDeltaR(hadron.Eta(), hadron.Phi(), rcSysAxis2.Eta(), rcSysAxis2.Phi());
            isInRC = (deltaRrc1 < rJet) || (deltaRrc2 < rJet);
          }

          // Select particles inside jet
          if (deltaRJet < coneRadius) {
            switch (pdg[index]) {
              case kK0Short:
                if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
                  registryMC.fill(HIST("K0s_generated_jet"), genMultiplicity, hadron.Pt());
                }
                break;
              case kLambda0:
                if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
                  registryMC.fill(HIST("Lambda_generated_jet"), genMultiplicity, hadron.Pt());
                }
                break;
              case kLambda0Bar:
                if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
                  registryMC.fill(HIST("AntiLambda_generated_jet"), genMultiplicity, hadron.Pt());
                }
                break;
              case kXiMinus:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("XiNeg_generated_jet"), genMultiplicity, hadron.Pt());
                }
                break;
              case kXiPlusBar:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("XiPos_generated_jet"), genMultiplicity, hadron.Pt());
                }
                break;
              case kOmegaMinus:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("OmegaNeg_generated_jet"), genMultiplicity, hadron.Pt());
                }
                break;
              case kOmegaPlusBar:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("OmegaPos_generated_jet"), genMultiplicity, hadron.Pt());
                }
                break;
              case kPiPlus:
                if (particleOfInterestDict[ParticleOfInterest::kPions]) {
                  registryMC.fill(HIST("PionPos_generated_jet"), genMultiplicity, hadron.Pt());
                }
                break;
              case kKPlus:
                if (particleOfInterestDict[ParticleOfInterest::kKaons]) {
                  registryMC.fill(HIST("KaonPos_generated_jet"), genMultiplicity, hadron.Pt());
                }
                break;
              case kProton:
                if (particleOfInterestDict[ParticleOfInterest::kProtons]) {
                  registryMC.fill(HIST("ProtonPos_generated_jet"), genMultiplicity, hadron.Pt());
                }
                break;
              case kPiMinus:
                if (particleOfInterestDict[ParticleOfInterest::kPions]) {
                  registryMC.fill(HIST("PionNeg_generated_jet"), genMultiplicity, hadron.Pt());
                }
                break;
              case kKMinus:
                if (particleOfInterestDict[ParticleOfInterest::kKaons]) {
                  registryMC.fill(HIST("KaonNeg_generated_jet"), genMultiplicity, hadron.Pt());
                }
                break;
              case kProtonBar:
                if (particleOfInterestDict[ParticleOfInterest::kProtons]) {
                  registryMC.fill(HIST("ProtonNeg_generated_jet"), genMultiplicity, hadron.Pt());
                }
                break;
              default:
                break;
            }
          }

          // Select particles inside UE cones
          if (deltaRUe1 < coneRadius || deltaRUe2 < coneRadius) {
            switch (pdg[index]) {
              case kK0Short:
                if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
                  registryMC.fill(HIST("K0s_generated_ue"), genMultiplicity, hadron.Pt());
                }
                break;
              case kLambda0:
                if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
                  registryMC.fill(HIST("Lambda_generated_ue"), genMultiplicity, hadron.Pt());
                }
                break;
              case kLambda0Bar:
                if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
                  registryMC.fill(HIST("AntiLambda_generated_ue"), genMultiplicity, hadron.Pt());
                }
                break;
              case kXiMinus:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("XiNeg_generated_ue"), genMultiplicity, hadron.Pt());
                }
                break;
              case kXiPlusBar:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("XiPos_generated_ue"), genMultiplicity, hadron.Pt());
                }
                break;
              case kOmegaMinus:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("OmegaNeg_generated_ue"), genMultiplicity, hadron.Pt());
                }
                break;
              case kOmegaPlusBar:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("OmegaPos_generated_ue"), genMultiplicity, hadron.Pt());
                }
                break;
              case kPiPlus:
                if (particleOfInterestDict[ParticleOfInterest::kPions]) {
                  registryMC.fill(HIST("PionPos_generated_ue"), genMultiplicity, hadron.Pt());
                }
                break;
              case kKPlus:
                if (particleOfInterestDict[ParticleOfInterest::kKaons]) {
                  registryMC.fill(HIST("KaonPos_generated_ue"), genMultiplicity, hadron.Pt());
                }
                break;
              case kProton:
                if (particleOfInterestDict[ParticleOfInterest::kProtons]) {
                  registryMC.fill(HIST("ProtonPos_generated_ue"), genMultiplicity, hadron.Pt());
                }
                break;
              case kPiMinus:
                if (particleOfInterestDict[ParticleOfInterest::kPions]) {
                  registryMC.fill(HIST("PionNeg_generated_ue"), genMultiplicity, hadron.Pt());
                }
                break;
              case kKMinus:
                if (particleOfInterestDict[ParticleOfInterest::kKaons]) {
                  registryMC.fill(HIST("KaonNeg_generated_ue"), genMultiplicity, hadron.Pt());
                }
                break;
              case kProtonBar:
                if (particleOfInterestDict[ParticleOfInterest::kProtons]) {
                  registryMC.fill(HIST("ProtonNeg_generated_ue"), genMultiplicity, hadron.Pt());
                }
                break;
              default:
                break;
            }
          }

          // Select particles inside random cones (RC)
          if (doRandomConeSys && isInRC) {
            switch (pdg[index]) {
              case kK0Short:
                if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
                  registryMC.fill(HIST("K0s_generated_rc"), genMultiplicity, hadron.Pt());
                }
                break;
              case kLambda0:
                if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
                  registryMC.fill(HIST("Lambda_generated_rc"), genMultiplicity, hadron.Pt());
                }
                break;
              case kLambda0Bar:
                if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
                  registryMC.fill(HIST("AntiLambda_generated_rc"), genMultiplicity, hadron.Pt());
                }
                break;
              case kXiMinus:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("XiNeg_generated_rc"), genMultiplicity, hadron.Pt());
                }
                break;
              case kXiPlusBar:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("XiPos_generated_rc"), genMultiplicity, hadron.Pt());
                }
                break;
              case kOmegaMinus:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("OmegaNeg_generated_rc"), genMultiplicity, hadron.Pt());
                }
                break;
              case kOmegaPlusBar:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("OmegaPos_generated_rc"), genMultiplicity, hadron.Pt());
                }
                break;
              default:
                break;
            }
          }
        }
      }
      // Fill jet counter
      registryMC.fill(HIST("n_jets_vs_mult_mc_gen"), genMultiplicity, countSelJet);
    }
  }
  PROCESS_SWITCH(StrangenessInJetsIons, processMCgenerated, "Process MC generated events", false);

  // Reconstructed MC events
  void processMCreconstructed(SimCollisions const& collisions,
                              soa::Join<aod::McCollisions, aod::McCentFT0Ms, aod::McCentFT0Cs> const&,
                              DaughterTracksMC const& mcTracks, soa::Join<aod::V0Datas, aod::McV0Labels> const& fullV0s,
                              soa::Join<aod::CascDataExt, aod::McCascLabels> const& Cascades, aod::McParticles const& mcParticles)
  {
    // Define per-event containers
    std::vector<fastjet::PseudoJet> fjParticles;
    std::vector<fastjet::PseudoJet> toyTracks;
    std::vector<TVector3> selectedJet;
    std::vector<TVector3> ue1;
    std::vector<TVector3> ue2;
    std::vector<TVector3> rcSys1; // randomn cone 1
    std::vector<TVector3> rcSys2; // randomn cone 2

    // Jet and area definitions
    fastjet::JetDefinition jetDef(fastjet::antikt_algorithm, rJet);
    fastjet::AreaDefinition areaDef(fastjet::active_area, fastjet::GhostedAreaSpec(1.0));

    // Loop over reconstructed collisions
    for (const auto& collision : collisions) {
      if (!collision.has_mcCollision()) {
        continue;
      }

      const auto& mcCollision = collision.mcCollision_as<soa::Join<aod::McCollisions, aod::McCentFT0Ms, aod::McCentFT0Cs>>();

      // Vertex position vector
      TVector3 vtxPos(collision.posX(), collision.posY(), collision.posZ());

      // Clear containers at the start of the event loop
      fjParticles.clear();
      toyTracks.clear();
      selectedJet.clear();
      ue1.clear();
      ue2.clear();
      rcSys1.clear();
      rcSys2.clear();

      // Fill event counter before any selection
      registryMC.fill(HIST("number_of_events_mc_rec"), 0.5);
      if (!collision.sel8())
        continue;

      // Fill event counter after event selection
      registryMC.fill(HIST("number_of_events_mc_rec"), 1.5);
      if (std::fabs(collision.posZ()) > zVtx)
        continue;

      // Fill event counter after selection on z-vertex
      registryMC.fill(HIST("number_of_events_mc_rec"), 2.5);

      // Reject collisions associated to the same found BC
      if (requireNoSameBunchPileup && !collision.selection_bit(o2::aod::evsel::kNoSameBunchPileup))
        continue;

      // Fill event counter after selection kNoSameBunchPileup
      registryMC.fill(HIST("number_of_events_mc_rec"), 3.5);

      // Compatible z_vtx from FT0 and from PV
      if (requireGoodZvtxFT0vsPV && !collision.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV))
        continue;

      // Fill event counter after selection kIsGoodZvtxFT0vsPV
      registryMC.fill(HIST("number_of_events_mc_rec"), 4.5);

      // Event multiplicity
      float multiplicity = NAN;
      if (centrEstimator == 0) {
        multiplicity = mcCollision.centFT0C();
      } else {
        multiplicity = mcCollision.centFT0M();
      }
      registryMC.fill(HIST("number_of_events_vsmultiplicity_rec_MB"), multiplicity);

      // Number of V0 and cascades per collision
      auto v0sPerColl = fullV0s.sliceBy(perCollisionV0, collision.globalIndex());
      auto cascPerColl = Cascades.sliceBy(perCollisionCasc, collision.globalIndex());
      auto tracksPerColl = mcTracks.sliceBy(perCollisionTrk, collision.globalIndex());
      const auto& mcParticlesPerColl = mcParticles.sliceBy(perMCCollision, mcCollision.globalIndex());

      FillMBEventHistoMCREC(collision, mcParticles, v0sPerColl,
                            cascPerColl, tracksPerColl, multiplicity);

      // Loop over reconstructed tracks
      std::vector<std::decay_t<decltype(*tracksPerColl.begin())>> fjTracks;
      for (auto const& track : tracksPerColl) {
        if (!passedTrackSelectionForJetReconstruction(track))
          continue;

        // 4-momentum representation of a particle
        fastjet::PseudoJet fourMomentum(track.px(), track.py(), track.pz(), track.energy(o2::constants::physics::MassPionCharged));
        fjParticles.emplace_back(fourMomentum);
        fjTracks.push_back(track);
      }

      // Include V0s as tracks for jet reconstruction
      if (useV0inJetRec && particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
        AddV0sForJetReconstructionMCD(fjParticles, fjTracks, v0sPerColl, mcParticles, vtxPos);
      }
      fjTracks.clear();

      if (doThermalToyModel)
        InjectThermalBackground(fjParticles, toyTracks, multiplicity, true);

      // Reject empty events
      if (fjParticles.size() < 1)
        continue;
      registryMC.fill(HIST("number_of_events_mc_rec"), 5.5);

      // Cluster particles using the anti-kt algorithm
      fastjet::ClusterSequenceArea cs(fjParticles, jetDef, areaDef);
      std::vector<fastjet::PseudoJet> jets = fastjet::sorted_by_pt(cs.inclusive_jets());
      auto [rhoPerp, rhoMPerp] = jetutilities::estimateRhoPerpCone(fjParticles, jets[0], rJet);

      // Delta pT distributions with random cone technique
      computeRandomConeDeltaPt(fjParticles, jets, multiplicity, rhoPerp, 2);

      // Jet selection
      bool isAtLeastOneJetSelected = false;
      std::vector<double> jetPt;

      // Loop over clustered jets
      for (const auto& jet : jets) {

        // jet must be fully contained in the acceptance
        if ((std::fabs(jet.eta()) + rJet) > (configTracks.etaMax - deltaEtaEdge))
          continue;

        // jet pt must be larger than threshold
        auto jetForSub = jet;
        fastjet::PseudoJet jetMinusBkg = backgroundSub.doRhoAreaSub(jetForSub, rhoPerp, rhoMPerp);
        if (jetMinusBkg.pt() < minJetPt)
          continue;
        isAtLeastOneJetSelected = true;

        // Perpendicular cones
        TVector3 jetAxis(jet.px(), jet.py(), jet.pz());
        TVector3 ueAxis1(0, 0, 0), ueAxis2(0, 0, 0);
        getPerpendicularDirections(jetAxis, ueAxis1, ueAxis2);
        if (ueAxis1.Mag() == 0 || ueAxis2.Mag() == 0) {
          continue;
        }

        TVector3 rcSysAxis1(0, 0, 0), rcSysAxis2(0, 0, 0);
        if (doRandomConeSys) {
          getRandomConeDirections(jet, rcSysAxis1, rcSysAxis2, TMath::Pi() / 3.0, 2.0 * TMath::Pi() / 3.0);
          rcSys1.emplace_back(rcSysAxis1);
          rcSys2.emplace_back(rcSysAxis2);
        }

        // Store selected jet and UE cone axes
        selectedJet.emplace_back(jetAxis);
        ue1.emplace_back(ueAxis1);
        ue2.emplace_back(ueAxis2);
        jetPt.emplace_back(jetMinusBkg.pt());
      }
      if (!isAtLeastOneJetSelected)
        continue;

      // Fill event counter for events with at least one selected jet
      registryMC.fill(HIST("number_of_events_mc_rec"), 6.5);
      registryMC.fill(HIST("number_of_events_vsmultiplicity_rec"), multiplicity);
      registryMC.fill(HIST("n_jets_vs_mult_mc_rec"), multiplicity, static_cast<int>(selectedJet.size()));

      // Loop over selected jets
      for (int i = 0; i < static_cast<int>(selectedJet.size()); i++) {

        // Fill jet counter
        registryMC.fill(HIST("n_jets_vs_mult_pT_mc_rec"), multiplicity, jetPt[i]);

        // ------------------------------------------------
        // --- Generated hadrons in reconstructed jets ----
        for (const auto& particle : mcParticlesPerColl) {
          if (!particle.isPhysicalPrimary() || std::abs(particle.eta()) > 0.8)
            continue;

          int absPdg = std::abs(particle.pdgCode());
          const bool isSelectedV0 = (absPdg == kK0Short || absPdg == kLambda0) && particleOfInterestDict[ParticleOfInterest::kV0Particles];
          const bool isSelectedCascade = (absPdg == kXiMinus || absPdg == kOmegaMinus) && particleOfInterestDict[ParticleOfInterest::kCascades];
          if (!isSelectedV0 && !isSelectedCascade)
            continue;

          TVector3 momVec(particle.px(), particle.py(), particle.pz());

          // Compute distance of particles from jet and UE axes
          const double deltaEtaJet = momVec.Eta() - selectedJet[i].Eta();
          const double deltaPhiJet = getDeltaPhi(momVec.Phi(), selectedJet[i].Phi());
          const double deltaRJet = std::sqrt(deltaEtaJet * deltaEtaJet + deltaPhiJet * deltaPhiJet);
          const double deltaEtaUe1 = momVec.Eta() - ue1[i].Eta();
          const double deltaPhiUe1 = getDeltaPhi(momVec.Phi(), ue1[i].Phi());
          const double deltaRUe1 = std::sqrt(deltaEtaUe1 * deltaEtaUe1 + deltaPhiUe1 * deltaPhiUe1);
          const double deltaEtaUe2 = momVec.Eta() - ue2[i].Eta();
          const double deltaPhiUe2 = getDeltaPhi(momVec.Phi(), ue2[i].Phi());
          const double deltaRUe2 = std::sqrt(deltaEtaUe2 * deltaEtaUe2 + deltaPhiUe2 * deltaPhiUe2);

          bool isInRC = false;
          if (doRandomConeSys) {
            const float deltaRrc1 = getDeltaR(momVec.Eta(), momVec.Phi(), rcSys1[i].Eta(), rcSys1[i].Phi());
            const float deltaRrc2 = getDeltaR(momVec.Eta(), momVec.Phi(), rcSys2[i].Eta(), rcSys2[i].Phi());
            isInRC = (deltaRrc1 < rJet) || (deltaRrc2 < rJet);
          }

          // Select particles inside jet
          if (deltaRJet < rJet) {
            switch (particle.pdgCode()) {
              case kK0Short:
                if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
                  registryMC.fill(HIST("K0s_gen_recoEvent_jet"), multiplicity, momVec.Pt());
                }
                break;
              case kLambda0:
                if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
                  registryMC.fill(HIST("Lambda_gen_recoEvent_jet"), multiplicity, momVec.Pt());
                }
                break;
              case kLambda0Bar:
                if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
                  registryMC.fill(HIST("AntiLambda_gen_recoEvent_jet"), multiplicity, momVec.Pt());
                }
                break;
              case kXiMinus:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("XiNeg_gen_recoEvent_jet"), multiplicity, momVec.Pt());
                }
                break;
              case kXiPlusBar:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("XiPos_gen_recoEvent_jet"), multiplicity, momVec.Pt());
                }
                break;
              case kOmegaMinus:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("OmegaNeg_gen_recoEvent_jet"), multiplicity, momVec.Pt());
                }
                break;
              case kOmegaPlusBar:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("OmegaPos_gen_recoEvent_jet"), multiplicity, momVec.Pt());
                }
                break;
              default:
                break;
            }
          }
          if (deltaRUe1 < rJet || deltaRUe2 < rJet) {
            switch (particle.pdgCode()) {
              case kK0Short:
                if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
                  registryMC.fill(HIST("K0s_gen_recoEvent_ue"), multiplicity, momVec.Pt());
                }
                break;
              case kLambda0:
                if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
                  registryMC.fill(HIST("Lambda_gen_recoEvent_ue"), multiplicity, momVec.Pt());
                }
                break;
              case kLambda0Bar:
                if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
                  registryMC.fill(HIST("AntiLambda_gen_recoEvent_ue"), multiplicity, momVec.Pt());
                }
                break;
              case kXiMinus:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("XiNeg_gen_recoEvent_ue"), multiplicity, momVec.Pt());
                }
                break;
              case kXiPlusBar:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("XiPos_gen_recoEvent_ue"), multiplicity, momVec.Pt());
                }
                break;
              case kOmegaMinus:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("OmegaNeg_gen_recoEvent_ue"), multiplicity, momVec.Pt());
                }
                break;
              case kOmegaPlusBar:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("OmegaPos_gen_recoEvent_ue"), multiplicity, momVec.Pt());
                }
                break;
              default:
                break;
            }
          }
          if (doRandomConeSys && isInRC) {
            switch (particle.pdgCode()) {
              case kK0Short:
                if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
                  registryMC.fill(HIST("K0s_gen_recoEvent_rc"), multiplicity, momVec.Pt());
                }
                break;
              case kLambda0:
                if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
                  registryMC.fill(HIST("Lambda_gen_recoEvent_rc"), multiplicity, momVec.Pt());
                }
                break;
              case kLambda0Bar:
                if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
                  registryMC.fill(HIST("AntiLambda_gen_recoEvent_rc"), multiplicity, momVec.Pt());
                }
                break;
              case kXiMinus:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("XiNeg_gen_recoEvent_rc"), multiplicity, momVec.Pt());
                }
                break;
              case kXiPlusBar:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("XiPos_gen_recoEvent_rc"), multiplicity, momVec.Pt());
                }
                break;
              case kOmegaMinus:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("OmegaNeg_gen_recoEvent_rc"), multiplicity, momVec.Pt());
                }
                break;
              case kOmegaPlusBar:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("OmegaPos_gen_recoEvent_rc"), multiplicity, momVec.Pt());
                }
                break;
              default:
                break;
            }
          }
        }
        // ----------------------------------------

        // V0 particles
        if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
          for (const auto& v0 : v0sPerColl) {
            const auto& pos = v0.posTrack_as<DaughterTracksMC>();
            const auto& neg = v0.negTrack_as<DaughterTracksMC>();
            TVector3 v0dir(v0.px(), v0.py(), v0.pz());

            int pdgParent(0);
            bool isPhysPrim = false;
            if (useBuilderMcMatching) {
              // MC particle associated to the V0 by the strangeness builder (McV0Labels): common origin of the two daughters.
              // If a daughter pion decays to a muon (pi -> mu + nu), the muon is traced back to the V0
              // (builder option v0BuilderOpts.mc_treatPiToMuDecays, on by default)
              if (!v0.has_mcParticle())
                continue;
              const auto& mcV0 = v0.mcParticle_as<aod::McParticles>();
              pdgParent = mcV0.pdgCode();
              isPhysPrim = mcV0.isPhysicalPrimary();
            } else {
              // Old method: common direct mother of the two daughters (V0s with a pi -> mu + nu decay are lost)
              // Get MC particles
              if (!pos.has_mcParticle() || !neg.has_mcParticle())
                continue;
              auto posParticle = pos.mcParticle_as<aod::McParticles>();
              auto negParticle = neg.mcParticle_as<aod::McParticles>();
              if (!posParticle.has_mothers() || !negParticle.has_mothers())
                continue;

              // Select particles originating from the same parent
              for (const auto& particleMotherOfNeg : negParticle.mothers_as<aod::McParticles>()) {
                for (const auto& particleMotherOfPos : posParticle.mothers_as<aod::McParticles>()) {
                  if (particleMotherOfNeg == particleMotherOfPos) {
                    pdgParent = particleMotherOfNeg.pdgCode();
                    isPhysPrim = particleMotherOfNeg.isPhysicalPrimary();
                  }
                }
              }
            }
            if (pdgParent == 0)
              continue;

            // --- alternative method to avoid double for loop
            // int motherId = GetCommonMotherId(mcParticles, posParticle, negParticle);
            // if (motherId < 0)
            //   continue; // if motherId is -1, it means no common mother was found
            // const auto& motherTest = mcParticles.iteratorAt(motherId);
            // // const bool isPhysPrimTest = motherTest.isPhysicalPrimary();
            // int pdgParentTest = motherTest.pdgCode();
            // if (pdgParent != pdgParentTest)
            //   LOG(warning) << "pdgParent != pdgParentTest" << endl;
            // ---

            // Compute distance from jet and UE axes
            double deltaEtaJet = v0dir.Eta() - selectedJet[i].Eta();
            double deltaPhiJet = getDeltaPhi(v0dir.Phi(), selectedJet[i].Phi());
            double deltaRjet = std::sqrt(deltaEtaJet * deltaEtaJet + deltaPhiJet * deltaPhiJet);
            double deltaEtaUe1 = v0dir.Eta() - ue1[i].Eta();
            double deltaPhiUe1 = getDeltaPhi(v0dir.Phi(), ue1[i].Phi());
            double deltaRue1 = std::sqrt(deltaEtaUe1 * deltaEtaUe1 + deltaPhiUe1 * deltaPhiUe1);
            double deltaEtaUe2 = v0dir.Eta() - ue2[i].Eta();
            double deltaPhiUe2 = getDeltaPhi(v0dir.Phi(), ue2[i].Phi());
            double deltaRue2 = std::sqrt(deltaEtaUe2 * deltaEtaUe2 + deltaPhiUe2 * deltaPhiUe2);

            bool isInRC = false;
            if (doRandomConeSys) {
              const float deltaRrc1 = getDeltaR(v0dir.Eta(), v0dir.Phi(), rcSys1[i].Eta(), rcSys1[i].Phi());
              const float deltaRrc2 = getDeltaR(v0dir.Eta(), v0dir.Phi(), rcSys2[i].Eta(), rcSys2[i].Phi());
              isInRC = (deltaRrc1 < rJet) || (deltaRrc2 < rJet);
            }

            // Fill Armenteros-Podolanski TH2
            // registryQA.fill(HIST("ArmenterosPreSel_REC"), v0.alpha(), v0.qtarm());

            // K0s
            if (passedK0ShortSelection(v0, pos, neg, vtxPos) && pdgParent == kK0Short && isPhysPrim) {
              if (deltaRjet < rJet) {
                registryMC.fill(HIST("K0s_reconstructed_jet"), multiplicity, v0.pt());
              }
              if (deltaRue1 < rJet || deltaRue2 < rJet) {
                registryMC.fill(HIST("K0s_reconstructed_ue"), multiplicity, v0.pt());
              }
              if (doRandomConeSys && isInRC) {
                registryMC.fill(HIST("K0s_reconstructed_rc"), multiplicity, v0.pt());
              }
            }
            // Lambda
            if (passedLambdaSelection(v0, pos, neg, vtxPos) && pdgParent == kLambda0 && isPhysPrim) {
              if (deltaRjet < rJet) {
                registryMC.fill(HIST("Lambda_reconstructed_jet"), multiplicity, v0.pt());
              }
              if (deltaRue1 < rJet || deltaRue2 < rJet) {
                registryMC.fill(HIST("Lambda_reconstructed_ue"), multiplicity, v0.pt());
              }
              if (doRandomConeSys && isInRC) {
                registryMC.fill(HIST("Lambda_reconstructed_rc"), multiplicity, v0.pt());
              }
            }
            // AntiLambda
            if (passedAntiLambdaSelection(v0, pos, neg, vtxPos) && pdgParent == kLambda0Bar && isPhysPrim) {
              if (deltaRjet < rJet) {
                registryMC.fill(HIST("AntiLambda_reconstructed_jet"), multiplicity, v0.pt());
              }
              if (deltaRue1 < rJet || deltaRue2 < rJet) {
                registryMC.fill(HIST("AntiLambda_reconstructed_ue"), multiplicity, v0.pt());
              }
              if (doRandomConeSys && isInRC) {
                registryMC.fill(HIST("AntiLambda_reconstructed_rc"), multiplicity, v0.pt());
              }
            }

            // Fill inclusive spectra
            // K0s
            if (passedK0ShortSelection(v0, pos, neg, vtxPos) && pdgParent == kK0Short) {
              if (deltaRjet < rJet) {
                registryMC.fill(HIST("K0s_reconstructed_jet_incl"), multiplicity, v0.pt());
              }
              if (deltaRue1 < rJet || deltaRue2 < rJet) {
                registryMC.fill(HIST("K0s_reconstructed_ue_incl"), multiplicity, v0.pt());
              }
              if (doRandomConeSys && isInRC) {
                registryMC.fill(HIST("K0s_reconstructed_rc_incl"), multiplicity, v0.pt());
              }
            }
            // Lambda
            if (passedLambdaSelection(v0, pos, neg, vtxPos) && pdgParent == kLambda0) {
              if (deltaRjet < rJet) {
                registryMC.fill(HIST("Lambda_reconstructed_jet_incl"), multiplicity, v0.pt());
              }
              if (deltaRue1 < rJet || deltaRue2 < rJet) {
                registryMC.fill(HIST("Lambda_reconstructed_ue_incl"), multiplicity, v0.pt());
              }
              if (doRandomConeSys && isInRC) {
                registryMC.fill(HIST("Lambda_reconstructed_rc_incl"), multiplicity, v0.pt());
              }
            }
            // AntiLambda
            if (passedAntiLambdaSelection(v0, pos, neg, vtxPos) && pdgParent == kLambda0Bar) {
              if (deltaRjet < rJet) {
                registryMC.fill(HIST("AntiLambda_reconstructed_jet_incl"), multiplicity, v0.pt());
              }
              if (deltaRue1 < rJet || deltaRue2 < rJet) {
                registryMC.fill(HIST("AntiLambda_reconstructed_ue_incl"), multiplicity, v0.pt());
              }
              if (doRandomConeSys && isInRC) {
                registryMC.fill(HIST("AntiLambda_reconstructed_rc_incl"), multiplicity, v0.pt());
              }
            }
          }
        }

        // Cascades
        if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
          for (const auto& casc : cascPerColl) {
            auto bach = casc.bachelor_as<DaughterTracksMC>();
            auto pos = casc.posTrack_as<DaughterTracksMC>();
            auto neg = casc.negTrack_as<DaughterTracksMC>();

            int pdgParent(0);
            bool isPhysPrim = false;
            if (useBuilderMcMatching) {
              // MC particle associated to the cascade by the strangeness builder (McCascLabels). pi -> mu + nu decays are traced back
              // (builder option cascadeBuilderOpts.mc_treatPiToMuDecays, on by default).
              // It is a Xi or Omega only if the V0 and the bachelor come from the same cascade (otherwise it is the V0 itself)
              if (!casc.has_mcParticle())
                continue;
              const auto& mcCasc = casc.mcParticle_as<aod::McParticles>();
              pdgParent = mcCasc.pdgCode();
              isPhysPrim = mcCasc.isPhysicalPrimary();
            } else {
              // Old method: direct mother of the bachelor. NOTE: the Lambda is not required to come from the same cascade
              // Get MC particles
              if (!bach.has_mcParticle() || !pos.has_mcParticle() || !neg.has_mcParticle())
                continue;
              auto posParticle = pos.mcParticle_as<aod::McParticles>();
              auto negParticle = neg.mcParticle_as<aod::McParticles>();
              auto bachParticle = bach.mcParticle_as<aod::McParticles>();
              if (!posParticle.has_mothers() || !negParticle.has_mothers() || !bachParticle.has_mothers())
                continue;

              // Select particles originating from the same parent
              for (const auto& particleMotherOfNeg : negParticle.mothers_as<aod::McParticles>()) {
                for (const auto& particleMotherOfPos : posParticle.mothers_as<aod::McParticles>()) {
                  for (const auto& particleMotherOfBach : bachParticle.mothers_as<aod::McParticles>()) {
                    if (particleMotherOfNeg != particleMotherOfPos)
                      continue;
                    if (std::abs(particleMotherOfNeg.pdgCode()) != kLambda0)
                      continue;
                    isPhysPrim = particleMotherOfBach.isPhysicalPrimary();
                    pdgParent = particleMotherOfBach.pdgCode();
                  }
                }
              }
            }
            if (pdgParent == 0)
              continue;
            // if (!isPhysPrim)
            //   continue;

            // Compute distances from jet and UE axes
            TVector3 cascadeDir(casc.px(), casc.py(), casc.pz());
            double deltaEtaJet = cascadeDir.Eta() - selectedJet[i].Eta();
            double deltaPhiJet = getDeltaPhi(cascadeDir.Phi(), selectedJet[i].Phi());
            double deltaRjet = std::sqrt(deltaEtaJet * deltaEtaJet + deltaPhiJet * deltaPhiJet);
            double deltaEtaUe1 = cascadeDir.Eta() - ue1[i].Eta();
            double deltaPhiUe1 = getDeltaPhi(cascadeDir.Phi(), ue1[i].Phi());
            double deltaRue1 = std::sqrt(deltaEtaUe1 * deltaEtaUe1 + deltaPhiUe1 * deltaPhiUe1);
            double deltaEtaUe2 = cascadeDir.Eta() - ue2[i].Eta();
            double deltaPhiUe2 = getDeltaPhi(cascadeDir.Phi(), ue2[i].Phi());
            double deltaRue2 = std::sqrt(deltaEtaUe2 * deltaEtaUe2 + deltaPhiUe2 * deltaPhiUe2);

            bool isInRC = false;
            if (doRandomConeSys) {
              const float deltaRrc1 = getDeltaR(cascadeDir.Eta(), cascadeDir.Phi(), rcSys1[i].Eta(), rcSys1[i].Phi());
              const float deltaRrc2 = getDeltaR(cascadeDir.Eta(), cascadeDir.Phi(), rcSys2[i].Eta(), rcSys2[i].Phi());
              isInRC = (deltaRrc1 < rJet) || (deltaRrc2 < rJet);
            }

            // Xi+
            if (passedXiSelection(casc, pos, neg, bach, collision) && bach.sign() > 0 && pdgParent == kXiPlusBar && isPhysPrim) {
              if (deltaRjet < rJet) {
                registryMC.fill(HIST("XiPos_reconstructed_jet"), multiplicity, casc.pt());
              }
              if (deltaRue1 < rJet || deltaRue2 < rJet) {
                registryMC.fill(HIST("XiPos_reconstructed_ue"), multiplicity, casc.pt());
              }
              if (doRandomConeSys && isInRC) {
                registryMC.fill(HIST("XiPos_reconstructed_rc"), multiplicity, casc.pt());
              }
            }
            // Xi-
            if (passedXiSelection(casc, pos, neg, bach, collision) && bach.sign() < 0 && pdgParent == kXiMinus && isPhysPrim) {
              if (deltaRjet < rJet) {
                registryMC.fill(HIST("XiNeg_reconstructed_jet"), multiplicity, casc.pt());
              }
              if (deltaRue1 < rJet || deltaRue2 < rJet) {
                registryMC.fill(HIST("XiNeg_reconstructed_ue"), multiplicity, casc.pt());
              }
              if (doRandomConeSys && isInRC) {
                registryMC.fill(HIST("XiNeg_reconstructed_rc"), multiplicity, casc.pt());
              }
            }
            // Omega+
            if (passedOmegaSelection(casc, pos, neg, bach, collision) && bach.sign() > 0 && pdgParent == kOmegaPlusBar && isPhysPrim) {
              if (deltaRjet < rJet) {
                registryMC.fill(HIST("OmegaPos_reconstructed_jet"), multiplicity, casc.pt());
              }
              if (deltaRue1 < rJet || deltaRue2 < rJet) {
                registryMC.fill(HIST("OmegaPos_reconstructed_ue"), multiplicity, casc.pt());
              }
              if (doRandomConeSys && isInRC) {
                registryMC.fill(HIST("OmegaPos_reconstructed_rc"), multiplicity, casc.pt());
              }
            }
            // Omega-
            if (passedOmegaSelection(casc, pos, neg, bach, collision) && bach.sign() < 0 && pdgParent == kOmegaMinus && isPhysPrim) {
              if (deltaRjet < rJet) {
                registryMC.fill(HIST("OmegaNeg_reconstructed_jet"), multiplicity, casc.pt());
              }
              if (deltaRue1 < rJet || deltaRue2 < rJet) {
                registryMC.fill(HIST("OmegaNeg_reconstructed_ue"), multiplicity, casc.pt());
              }
              if (doRandomConeSys && isInRC) {
                registryMC.fill(HIST("OmegaNeg_reconstructed_rc"), multiplicity, casc.pt());
              }
            }

            // Fill inclusive histograms
            // Xi+
            if (passedXiSelection(casc, pos, neg, bach, collision) && bach.sign() > 0 && pdgParent == kXiPlusBar) {
              if (deltaRjet < rJet) {
                registryMC.fill(HIST("XiPos_reconstructed_jet_incl"), multiplicity, casc.pt());
              }
              if (deltaRue1 < rJet || deltaRue2 < rJet) {
                registryMC.fill(HIST("XiPos_reconstructed_ue_incl"), multiplicity, casc.pt());
              }
              if (doRandomConeSys && isInRC) {
                registryMC.fill(HIST("XiPos_reconstructed_rc_incl"), multiplicity, casc.pt());
              }
            }
            // Xi-
            if (passedXiSelection(casc, pos, neg, bach, collision) && bach.sign() < 0 && pdgParent == kXiMinus) {
              if (deltaRjet < rJet) {
                registryMC.fill(HIST("XiNeg_reconstructed_jet_incl"), multiplicity, casc.pt());
              }
              if (deltaRue1 < rJet || deltaRue2 < rJet) {
                registryMC.fill(HIST("XiNeg_reconstructed_ue_incl"), multiplicity, casc.pt());
              }
              if (doRandomConeSys && isInRC) {
                registryMC.fill(HIST("XiNeg_reconstructed_rc_incl"), multiplicity, casc.pt());
              }
            }
            // Omega+
            if (passedOmegaSelection(casc, pos, neg, bach, collision) && bach.sign() > 0 && pdgParent == kOmegaPlusBar) {
              if (deltaRjet < rJet) {
                registryMC.fill(HIST("OmegaPos_reconstructed_jet_incl"), multiplicity, casc.pt());
              }
              if (deltaRue1 < rJet || deltaRue2 < rJet) {
                registryMC.fill(HIST("OmegaPos_reconstructed_ue_incl"), multiplicity, casc.pt());
              }
              if (doRandomConeSys && isInRC) {
                registryMC.fill(HIST("OmegaPos_reconstructed_rc_incl"), multiplicity, casc.pt());
              }
            }
            // Omega-
            if (passedOmegaSelection(casc, pos, neg, bach, collision) && bach.sign() < 0 && pdgParent == kOmegaMinus) {
              if (deltaRjet < rJet) {
                registryMC.fill(HIST("OmegaNeg_reconstructed_jet_incl"), multiplicity, casc.pt());
              }
              if (deltaRue1 < rJet || deltaRue2 < rJet) {
                registryMC.fill(HIST("OmegaNeg_reconstructed_ue_incl"), multiplicity, casc.pt());
              }
              if (doRandomConeSys && isInRC) {
                registryMC.fill(HIST("OmegaNeg_reconstructed_rc_incl"), multiplicity, casc.pt());
              }
            }
          }
        }

        // ------------------------------------------------------------------
        // Background toy particles
        if (doThermalToyModel) {
          // Store charged particles reconstructed in embeded jets
          for (auto const& track : tracksPerColl) {
            if (!passedTrackSelectionForJetReconstruction(track))
              continue;

            const double deltaEtaJet = track.eta() - selectedJet[i].Eta();
            const double deltaPhiJet = getDeltaPhi(track.phi(), selectedJet[i].Phi());
            const double deltaRJet = std::sqrt(deltaEtaJet * deltaEtaJet + deltaPhiJet * deltaPhiJet);

            const double deltaEtaUe1 = track.eta() - ue1[i].Eta();
            const double deltaPhiUe1 = getDeltaPhi(track.phi(), ue1[i].Phi());
            const double deltaRUe1 = std::sqrt(deltaEtaUe1 * deltaEtaUe1 + deltaPhiUe1 * deltaPhiUe1);

            const double deltaEtaUe2 = track.eta() - ue2[i].Eta();
            const double deltaPhiUe2 = getDeltaPhi(track.phi(), ue2[i].Phi());
            const double deltaRUe2 = std::sqrt(deltaEtaUe2 * deltaEtaUe2 + deltaPhiUe2 * deltaPhiUe2);

            // Charged track in jet
            if (deltaRJet < rJet) {
              registryMC.fill(HIST("charged_embedJets_rec_jet"), multiplicity, track.pt());
            }

            // Charged track in UE
            if (deltaRUe1 < rJet || deltaRUe2 < rJet) {
              registryMC.fill(HIST("charged_embedJets_rec_ue"), multiplicity, track.pt());
            }
          }

          // Store toy charged particles (background particles)
          for (const auto& toyPart : toyTracks) {
            TVector3 toyMom(toyPart.px(), toyPart.py(), toyPart.pz());

            const double deltaEtaJet = toyMom.Eta() - selectedJet[i].Eta();
            const double deltaPhiJet = getDeltaPhi(toyMom.Phi(), selectedJet[i].Phi());
            const double deltaRJet = std::sqrt(deltaEtaJet * deltaEtaJet + deltaPhiJet * deltaPhiJet);

            const double deltaEtaUe1 = toyMom.Eta() - ue1[i].Eta();
            const double deltaPhiUe1 = getDeltaPhi(toyMom.Phi(), ue1[i].Phi());
            const double deltaRUe1 = std::sqrt(deltaEtaUe1 * deltaEtaUe1 + deltaPhiUe1 * deltaPhiUe1);

            const double deltaEtaUe2 = toyMom.Eta() - ue2[i].Eta();
            const double deltaPhiUe2 = getDeltaPhi(toyMom.Phi(), ue2[i].Phi());
            const double deltaRUe2 = std::sqrt(deltaEtaUe2 * deltaEtaUe2 + deltaPhiUe2 * deltaPhiUe2);

            // Background particles in jet
            if (deltaRJet < rJet) {
              registryMC.fill(HIST("chargedBkg_toy_rec_jet"), multiplicity, toyMom.Pt());
            }
            // Background particles in UE
            if (deltaRUe1 < rJet || deltaRUe2 < rJet) {
              registryMC.fill(HIST("chargedBkg_toy_rec_ue"), multiplicity, toyMom.Pt());
            }
          }
        }
        // ------------------------------------------------------------------
      }
      jetPt.clear();
    }
  }
  PROCESS_SWITCH(StrangenessInJetsIons, processMCreconstructed, "process reconstructed events", false);

  void processMCmodels(soa::Join<aod::McCollisions, aod::McCentFT0Ms, aod::McCentFT0Cs> const& collisions,
                       aod::McParticles const& mcParticles)
  {
    // Define per-event particle containers
    std::vector<fastjet::PseudoJet> fjParticles;
    std::vector<TVector3> strHadronMomentum;
    std::vector<int> pdg;

    // Jet and area definitions
    fastjet::JetDefinition jetDef(fastjet::antikt_algorithm, rJet);
    fastjet::AreaDefinition areaDef(fastjet::active_area, fastjet::GhostedAreaSpec(1.0));

    // Loop over MC collisions
    for (const auto& collision : collisions) {
      // Clear containers at the start of the event loop
      fjParticles.clear();
      strHadronMomentum.clear();
      pdg.clear();

      // Fill event counter before any selection
      registryMC.fill(HIST("number_of_events_mc_gen"), 0.5);

      // Require vertex position within the allowed z range
      // if (std::fabs(collision.posZ()) > zVtx)
      //   continue;

      // Fill event counter after selection on z-vertex
      registryMC.fill(HIST("number_of_events_mc_gen"), 1.5);

      // Multiplicity of generated event
      float genMultiplicity = NAN;
      if (centrEstimator == 0) {
        genMultiplicity = collision.centFT0C();
      } else {
        genMultiplicity = collision.centFT0M();
      }
      registryMC.fill(HIST("number_of_events_vsmultiplicity_gen_MB"), genMultiplicity);

      // MC particles per collision
      auto mcParticlesPerColl = mcParticles.sliceBy(perMCCollision, collision.globalIndex());

      // Loop over all MC particles and select physical primaries within acceptance
      std::vector<std::decay_t<decltype(*mcParticlesPerColl.begin())>> fjParticleObj;
      for (const auto& particle : mcParticlesPerColl) {
        // Store properties of strange hadrons
        int pdgAbs = std::abs(particle.pdgCode());
        if (particle.isPhysicalPrimary() && (pdgAbs == kK0Short || pdgAbs == kLambda0 || pdgAbs == kXiMinus || pdgAbs == kOmegaMinus)) { // TODO: add protons, kaons, pions
          pdg.emplace_back(particle.pdgCode());
          strHadronMomentum.emplace_back(particle.px(), particle.py(), particle.pz());
        }

        double minPtParticle = 0.1f;
        if (particle.eta() < configTracks.etaMin || particle.eta() > configTracks.etaMax || particle.pt() < minPtParticle)
          continue;

        // false --> do not fill histograms with reco events
        FillMBEventHistoMCGEN(particle, genMultiplicity, false);

        // Select physical primary particles or HF decay products
        if (!isPhysicalPrimaryOrFromHF(particle, mcParticles))
          continue;

        // Build 4-momentum assuming charged pion mass
        static constexpr float kMassPionChargedSquared = o2::constants::physics::MassPionCharged * o2::constants::physics::MassPionCharged;
        const double energy = std::sqrt(particle.p() * particle.p() + kMassPionChargedSquared);
        fastjet::PseudoJet fourMomentum(particle.px(), particle.py(), particle.pz(), energy);
        fourMomentum.set_user_index(particle.pdgCode());
        fjParticles.emplace_back(fourMomentum);
        fjParticleObj.push_back(particle);
      }

      if (useV0inJetRec && particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
        AddV0sForJetReconstructionMCP(fjParticles, fjParticleObj, mcParticlesPerColl, mcParticles);
      }

      // Skip events with no particles
      if (fjParticles.size() < 1)
        continue;
      registryMC.fill(HIST("number_of_events_mc_gen"), 2.5);

      // Cluster MC particles into jets using anti-kt algorithm
      fastjet::ClusterSequenceArea cs(fjParticles, jetDef, areaDef);
      std::vector<fastjet::PseudoJet> jets = fastjet::sorted_by_pt(cs.inclusive_jets());

      // Estimate background energy density (rho) in perpendicular cone
      auto [rhoPerp, rhoMPerp] = jetutilities::estimateRhoPerpCone(fjParticles, jets[0], rJet);

      // Loop over clustered jets
      int countSelJet = 0; // number of selected jets
      for (const auto& jet : jets) {

        // Jet must be fully contained in acceptance
        if ((std::fabs(jet.eta()) + rJet) > (configTracks.etaMax - deltaEtaEdge))
          continue;

        // Subtract background energy from jet
        auto jetForSub = jet;
        fastjet::PseudoJet jetMinusBkg = backgroundSub.doRhoAreaSub(jetForSub, rhoPerp, rhoMPerp);

        // Apply jet pT threshold
        if (jetMinusBkg.pt() < minJetPt)
          continue;
        countSelJet++;
        registryMC.fill(HIST("number_of_events_mc_gen"), 3.5);
        registryMC.fill(HIST("number_of_events_vsmultiplicity_gen"), genMultiplicity);

        // Fill jet counter
        registryMC.fill(HIST("n_jets_vs_mult_pT_mc_gen"), genMultiplicity, jetMinusBkg.pt());

        // Set up two perpendicular cone axes for underlying event estimation
        TVector3 jetAxis(jet.px(), jet.py(), jet.pz());
        double coneRadius = std::sqrt(jet.area() / PI);
        TVector3 ueAxis1(0, 0, 0), ueAxis2(0, 0, 0);
        getPerpendicularDirections(jetAxis, ueAxis1, ueAxis2);
        if (ueAxis1.Mag() == 0 || ueAxis2.Mag() == 0) {
          continue;
        }

        // Loop over strange hadrons
        int index = -1;
        for (const auto& hadron : strHadronMomentum) {
          // Particle index
          index++;

          // Compute distance of particles from jet and UE axes
          double deltaEtaJet = hadron.Eta() - jetAxis.Eta();
          double deltaPhiJet = getDeltaPhi(hadron.Phi(), jetAxis.Phi());
          double deltaRJet = std::sqrt(deltaEtaJet * deltaEtaJet + deltaPhiJet * deltaPhiJet);
          double deltaEtaUe1 = hadron.Eta() - ueAxis1.Eta();
          double deltaPhiUe1 = getDeltaPhi(hadron.Phi(), ueAxis1.Phi());
          double deltaRUe1 = std::sqrt(deltaEtaUe1 * deltaEtaUe1 + deltaPhiUe1 * deltaPhiUe1);
          double deltaEtaUe2 = hadron.Eta() - ueAxis2.Eta();
          double deltaPhiUe2 = getDeltaPhi(hadron.Phi(), ueAxis2.Phi());
          double deltaRUe2 = std::sqrt(deltaEtaUe2 * deltaEtaUe2 + deltaPhiUe2 * deltaPhiUe2);

          // Select particles inside jet
          if (deltaRJet < coneRadius) {
            switch (pdg[index]) {
              case kK0Short:
                if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
                  registryMC.fill(HIST("K0s_generated_jet"), genMultiplicity, hadron.Pt());
                }
                break;
              case kLambda0:
                if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
                  registryMC.fill(HIST("Lambda_generated_jet"), genMultiplicity, hadron.Pt());
                }
                break;
              case kLambda0Bar:
                if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
                  registryMC.fill(HIST("AntiLambda_generated_jet"), genMultiplicity, hadron.Pt());
                }
                break;
              case kXiMinus:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("XiNeg_generated_jet"), genMultiplicity, hadron.Pt());
                }
                break;
              case kXiPlusBar:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("XiPos_generated_jet"), genMultiplicity, hadron.Pt());
                }
                break;
              case kOmegaMinus:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("OmegaNeg_generated_jet"), genMultiplicity, hadron.Pt());
                }
                break;
              case kOmegaPlusBar:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("OmegaPos_generated_jet"), genMultiplicity, hadron.Pt());
                }
                break;
              case kPiPlus:
                if (particleOfInterestDict[ParticleOfInterest::kPions]) {
                  registryMC.fill(HIST("PionPos_generated_jet"), genMultiplicity, hadron.Pt());
                }
                break;
              case kKPlus:
                if (particleOfInterestDict[ParticleOfInterest::kKaons]) {
                  registryMC.fill(HIST("KaonPos_generated_jet"), genMultiplicity, hadron.Pt());
                }
                break;
              case kProton:
                if (particleOfInterestDict[ParticleOfInterest::kProtons]) {
                  registryMC.fill(HIST("ProtonPos_generated_jet"), genMultiplicity, hadron.Pt());
                }
                break;
              case kPiMinus:
                if (particleOfInterestDict[ParticleOfInterest::kPions]) {
                  registryMC.fill(HIST("PionNeg_generated_jet"), genMultiplicity, hadron.Pt());
                }
                break;
              case kKMinus:
                if (particleOfInterestDict[ParticleOfInterest::kKaons]) {
                  registryMC.fill(HIST("KaonNeg_generated_jet"), genMultiplicity, hadron.Pt());
                }
                break;
              case kProtonBar:
                if (particleOfInterestDict[ParticleOfInterest::kProtons]) {
                  registryMC.fill(HIST("ProtonNeg_generated_jet"), genMultiplicity, hadron.Pt());
                }
                break;
              default:
                break;
            }
          }

          // Select particles inside UE cones
          if (deltaRUe1 < coneRadius || deltaRUe2 < coneRadius) {
            switch (pdg[index]) {
              case kK0Short:
                if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
                  registryMC.fill(HIST("K0s_generated_ue"), genMultiplicity, hadron.Pt());
                }
                break;
              case kLambda0:
                if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
                  registryMC.fill(HIST("Lambda_generated_ue"), genMultiplicity, hadron.Pt());
                }
                break;
              case kLambda0Bar:
                if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
                  registryMC.fill(HIST("AntiLambda_generated_ue"), genMultiplicity, hadron.Pt());
                }
                break;
              case kXiMinus:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("XiNeg_generated_ue"), genMultiplicity, hadron.Pt());
                }
                break;
              case kXiPlusBar:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("XiPos_generated_ue"), genMultiplicity, hadron.Pt());
                }
                break;
              case kOmegaMinus:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("OmegaNeg_generated_ue"), genMultiplicity, hadron.Pt());
                }
                break;
              case kOmegaPlusBar:
                if (particleOfInterestDict[ParticleOfInterest::kCascades]) {
                  registryMC.fill(HIST("OmegaPos_generated_ue"), genMultiplicity, hadron.Pt());
                }
                break;
              case kPiPlus:
                if (particleOfInterestDict[ParticleOfInterest::kPions]) {
                  registryMC.fill(HIST("PionPos_generated_ue"), genMultiplicity, hadron.Pt());
                }
                break;
              case kKPlus:
                if (particleOfInterestDict[ParticleOfInterest::kKaons]) {
                  registryMC.fill(HIST("KaonPos_generated_ue"), genMultiplicity, hadron.Pt());
                }
                break;
              case kProton:
                if (particleOfInterestDict[ParticleOfInterest::kProtons]) {
                  registryMC.fill(HIST("ProtonPos_generated_ue"), genMultiplicity, hadron.Pt());
                }
                break;
              case kPiMinus:
                if (particleOfInterestDict[ParticleOfInterest::kPions]) {
                  registryMC.fill(HIST("PionNeg_generated_ue"), genMultiplicity, hadron.Pt());
                }
                break;
              case kKMinus:
                if (particleOfInterestDict[ParticleOfInterest::kKaons]) {
                  registryMC.fill(HIST("KaonNeg_generated_ue"), genMultiplicity, hadron.Pt());
                }
                break;
              case kProtonBar:
                if (particleOfInterestDict[ParticleOfInterest::kProtons]) {
                  registryMC.fill(HIST("ProtonNeg_generated_ue"), genMultiplicity, hadron.Pt());
                }
                break;
              default:
                break;
            }
          }
        }
      }
      // Fill jet counter
      registryMC.fill(HIST("n_jets_vs_mult_mc_gen"), genMultiplicity, countSelJet);
    }
  }
  PROCESS_SWITCH(StrangenessInJetsIons, processMCmodels, "Process MC generated events (with models)", false);

  // --- Process Minimum Bias events ---
  // Process data MB
  void processDataMB(SelCollisions::iterator const& collision, aod::V0Datas const& fullV0s,
                     aod::CascDataExt const& Cascades, DaughterTracksMB const& tracks,
                     aod::BCsWithTimestamps const&)
  {
    // Vertex position vector
    TVector3 vtxPos(collision.posX(), collision.posY(), collision.posZ());

    // Fill event counter before event selection
    registryDataMB.fill(HIST("number_of_events_data_MB"), 0.5);

    // Get the bunch crossing (BC) information associated with the collision
    auto bc = collision.template bc_as<aod::BCsWithTimestamps>();

    // Initialize CCDB objects using the BC info
    initCCDB(bc);

    // If skimmed processing is enabled, skip this event unless it passes Zorro selection
    if (cfgSkimmedProcessing && !zorro.isSelected(collision.template bc_as<aod::BCsWithTimestamps>().globalBC())) {
      return;
    }

    // Fill event counter after zorro selection
    registryDataMB.fill(HIST("number_of_events_data_MB"), 1.5);

    // Event selection
    if (!collision.sel8())
      return;

    // Fill event counter after sel8 selection
    registryDataMB.fill(HIST("number_of_events_data_MB"), 2.5);

    // Require vertex position within the allowed z range
    if (std::fabs(collision.posZ()) > zVtx)
      return;

    // Fill event counter after z vertex selection
    registryDataMB.fill(HIST("number_of_events_data_MB"), 3.5);

    // Reject collisions associated to the same found BC
    if (requireNoSameBunchPileup && !collision.selection_bit(o2::aod::evsel::kNoSameBunchPileup))
      return;

    // Fill event counter after selection kNoSameBunchPileup
    registryDataMB.fill(HIST("number_of_events_data_MB"), 4.5);

    // Compatible z_vtx from FT0 and from PV
    if (requireGoodZvtxFT0vsPV && !collision.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV))
      return;

    // Fill event counter after selection kIsGoodZvtxFT0vsPV
    registryDataMB.fill(HIST("number_of_events_data_MB"), 5.5);

    // Event multiplicity
    float centrality = NAN;
    if (centrEstimator == 0) {
      centrality = collision.centFT0C();
    } else {
      centrality = collision.centFT0M();
    }
    registryDataMB.fill(HIST("number_of_events_vsmultiplicity_MB"), centrality);

    if (saveChargedParticleMB) {
      for (const auto& trk : tracks) {
        if (!passedTrackSelectionForJetReconstruction(trk) || !trk.isGlobalTrack()) {
          continue;
        }
        registryDataMB.fill(HIST("ChargedTrack_in_MB"), centrality, trk.pt());
      }
    }

    if (particleOfInterestDict[ParticleOfInterest::kV0Particles]) { // V0s
      for (const auto& v0 : fullV0s) {

        // Get V0 daughters
        const auto& pos = v0.posTrack_as<DaughterTracksMB>();
        const auto& neg = v0.negTrack_as<DaughterTracksMB>();
        TVector3 v0dir(v0.px(), v0.py(), v0.pz());

        // K0s
        if (passedK0ShortSelectionMB(v0, pos, neg, vtxPos)) {
          registryDataMB.fill(HIST("K0s_in_MB"), centrality, v0.pt(), v0.mK0Short());
        }
        // Lambda
        if (passedLambdaSelectionMB(v0, pos, neg, vtxPos)) {
          registryDataMB.fill(HIST("Lambda_in_MB"), centrality, v0.pt(), v0.mLambda());
        }
        // AntiLambda
        if (passedAntiLambdaSelectionMB(v0, pos, neg, vtxPos)) {
          registryDataMB.fill(HIST("AntiLambda_in_MB"), centrality, v0.pt(), v0.mAntiLambda());
        }
      }
    }

    if (particleOfInterestDict[ParticleOfInterest::kCascades]) { // Cascades
      for (const auto& casc : Cascades) {
        // Get cascade daughters
        const auto& bach = casc.bachelor_as<DaughterTracksMB>();
        const auto& pos = casc.posTrack_as<DaughterTracksMB>();
        const auto& neg = casc.negTrack_as<DaughterTracksMB>();
        TVector3 cascadeDir(casc.px(), casc.py(), casc.pz());

        // Xi+
        if (passedXiSelectionMB(casc, pos, neg, bach, collision) && bach.sign() > 0) {
          registryDataMB.fill(HIST("XiPos_in_MB"), centrality, casc.pt(), casc.mXi());
        }
        // Xi-
        if (passedXiSelectionMB(casc, pos, neg, bach, collision) && bach.sign() < 0) {
          registryDataMB.fill(HIST("XiNeg_in_MB"), centrality, casc.pt(), casc.mXi());
        }
        // Omega+
        if (passedOmegaSelectionMB(casc, pos, neg, bach, collision) && bach.sign() > 0) {
          registryDataMB.fill(HIST("OmegaPos_in_MB"), centrality, casc.pt(), casc.mOmega());
        }
        // Omega-
        if (passedOmegaSelectionMB(casc, pos, neg, bach, collision) && bach.sign() < 0) {
          registryDataMB.fill(HIST("OmegaNeg_in_MB"), centrality, casc.pt(), casc.mOmega());
        }
      }
    }
    if (particleOfInterestDict[ParticleOfInterest::kPions] ||
        particleOfInterestDict[ParticleOfInterest::kKaons] ||
        particleOfInterestDict[ParticleOfInterest::kProtons]) {
      for (const auto& trk : tracks) {

        if (!passedSingleTrackSelection(trk)) {
          continue;
        }

        float nsigmaTPC = 0.f;
        float nsigmaTOF = 0.f;

        if (particleOfInterestDict[ParticleOfInterest::kPions]) {
          nsigmaTPC = trk.tpcNSigmaPi();
          nsigmaTOF = trk.tofNSigmaPi();
          registryDataMB.fill(HIST("Pion_in_MB"), centrality, trk.pt() * trk.sign(), nsigmaTPC, nsigmaTOF, trk.dcaXY());
        }
        if (particleOfInterestDict[ParticleOfInterest::kKaons]) {
          nsigmaTPC = trk.tpcNSigmaKa();
          nsigmaTOF = trk.tofNSigmaKa();
          registryDataMB.fill(HIST("Kaon_in_MB"), centrality, trk.pt() * trk.sign(), nsigmaTPC, nsigmaTOF, trk.dcaXY());
        }
        if (particleOfInterestDict[ParticleOfInterest::kProtons]) {
          nsigmaTPC = trk.tpcNSigmaPr();
          nsigmaTOF = trk.tofNSigmaPr();
          registryDataMB.fill(HIST("Proton_in_MB"), centrality, trk.pt() * trk.sign(), nsigmaTPC, nsigmaTOF, trk.dcaXY());
        }
      }
    }
  }
  PROCESS_SWITCH(StrangenessInJetsIons, processDataMB, "Process data in minimum bias events", false);

  void processPrepareUnfolding(SimCollisions const& recoCollisions,
                               soa::Join<aod::McCollisions, aod::McCentFT0Ms, aod::McCentFT0Cs> const&,
                               DaughterTracksMC const& mcTracks, soa::Join<aod::V0Datas, aod::McV0Labels> const& fullV0s,
                               aod::McParticles const& mcParticles)
  {
    fastjet::JetDefinition jetDef(fastjet::antikt_algorithm, rJet);
    fastjet::AreaDefinition areaDef(fastjet::active_area, fastjet::GhostedAreaSpec(1.0));

    // Loop over reco collisions
    for (const auto& recoColl : recoCollisions) {
      if (!recoColl.has_mcCollision()) {
        continue;
      }

      // Event selections
      if (!recoColl.sel8())
        continue;
      if (std::fabs(recoColl.posZ()) > zVtx)
        continue;
      if (requireNoSameBunchPileup && !recoColl.selection_bit(o2::aod::evsel::kNoSameBunchPileup))
        continue;
      if (requireGoodZvtxFT0vsPV && !recoColl.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV))
        continue;

      // Centrality
      const auto& mcCollision = recoColl.mcCollision_as<soa::Join<aod::McCollisions, aod::McCentFT0Ms, aod::McCentFT0Cs>>();
      float centrality = NAN;
      if (centrEstimator == 0) {
        centrality = mcCollision.centFT0C();
      } else {
        centrality = mcCollision.centFT0M();
      }

      std::vector<fastjet::PseudoJet> jetsGenThisEvent;
      std::vector<fastjet::PseudoJet> jetsRecoThisEvent;

      // ---- Extract reconstructed jets ----
      // Number of V0 and cascades per collision
      auto v0sPerColl = fullV0s.sliceBy(perCollisionV0, recoColl.globalIndex());
      auto tracksPerColl = mcTracks.sliceBy(perCollisionTrk, recoColl.globalIndex());
      const auto& mcParticlesPerColl = mcParticles.sliceBy(perMCCollision, mcCollision.globalIndex());

      // Vertex position vector
      TVector3 vtxPos(recoColl.posX(), recoColl.posY(), recoColl.posZ());
      std::vector<fastjet::PseudoJet> fjParticlesReco;
      std::vector<std::decay_t<decltype(*tracksPerColl.begin())>> fjTracks;
      for (auto const& track : tracksPerColl) {
        if (!passedTrackSelectionForJetReconstruction(track))
          continue;

        fastjet::PseudoJet fourMomentum(track.px(), track.py(), track.pz(), track.energy(o2::constants::physics::MassPionCharged));
        fjParticlesReco.emplace_back(fourMomentum);
        fjTracks.push_back(track);
      }

      // Include V0s as tracks for jet reconstruction
      if (useV0inJetRec && particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
        AddV0sForJetReconstructionMCD(fjParticlesReco, fjTracks, v0sPerColl, mcParticles, vtxPos);
      }
      fjTracks.clear();

      if (fjParticlesReco.size() >= 1) { // Reject empty events
        fastjet::ClusterSequenceArea csReco(fjParticlesReco, jetDef, areaDef);
        std::vector<fastjet::PseudoJet> recoJets = fastjet::sorted_by_pt(csReco.inclusive_jets());
        if (recoJets.empty())
          continue;
        auto [rhoPerp, rhoMPerp] = jetutilities::estimateRhoPerpCone(fjParticlesReco, recoJets[0], rJet);

        for (const auto& jet : recoJets) {
          // jet must be fully contained in the acceptance
          if ((std::fabs(jet.eta()) + rJet) > (configTracks.etaMax - deltaEtaEdge))
            continue;

          // jet pt must be larger than threshold
          auto jetForSub = jet;
          fastjet::PseudoJet jetMinusBkg = backgroundSub.doRhoAreaSub(jetForSub, rhoPerp, rhoMPerp);
          if (jetMinusBkg.pt() < minJetPt)
            continue;

          jetsRecoThisEvent.push_back(jetMinusBkg);
        }
      }
      // ----------------------------------------

      // ---- Extract generated jets ----
      // LOG(info) << "recoCollisions.globalIndex()" << recoColl.globalIndex();
      // LOG(info) << "recoColl.mcCollisionId()" << recoColl.mcCollisionId();
      // LOG(info) << "mcCollision.globalIndex()" << mcCollision.globalIndex();
      std::vector<fastjet::PseudoJet> fjParticlesGen;
      std::vector<std::decay_t<decltype(*mcParticlesPerColl.begin())>> fjParticleObj;

      for (const auto& particle : mcParticlesPerColl) {
        double minPtParticle = 0.1f;
        if (particle.eta() < configTracks.etaMin || particle.eta() > configTracks.etaMax || particle.pt() < minPtParticle)
          continue;

        // Select physical primary particles or HF decay products
        if (!isPhysicalPrimaryOrFromHF(particle, mcParticles))
          continue;

        // Build 4-momentum assuming charged pion mass
        static constexpr float kMassPionChargedSquared = o2::constants::physics::MassPionCharged * o2::constants::physics::MassPionCharged;
        const double energy = std::sqrt(particle.p() * particle.p() + kMassPionChargedSquared);
        fastjet::PseudoJet fourMomentum(particle.px(), particle.py(), particle.pz(), energy);
        fourMomentum.set_user_index(particle.pdgCode());
        fjParticlesGen.emplace_back(fourMomentum);
        fjParticleObj.push_back(particle);
      }

      if (useV0inJetRec && particleOfInterestDict[ParticleOfInterest::kV0Particles]) {
        AddV0sForJetReconstructionMCP(fjParticlesGen, fjParticleObj, mcParticlesPerColl, mcParticles);
      }

      if (fjParticlesGen.size() >= 1) { // Skip events with no particles
        fastjet::ClusterSequenceArea csGen(fjParticlesGen, jetDef, areaDef);
        std::vector<fastjet::PseudoJet> genJets = fastjet::sorted_by_pt(csGen.inclusive_jets());
        if (genJets.empty())
          continue;
        auto [rhoPerp, rhoMPerp] = jetutilities::estimateRhoPerpCone(fjParticlesGen, genJets[0], rJet);

        for (const auto& jet : genJets) {
          if ((std::fabs(jet.eta()) + rJet) > (configTracks.etaMax - deltaEtaEdge))
            continue;

          auto jetForSub = jet;
          fastjet::PseudoJet jetMinusBkg = backgroundSub.doRhoAreaSub(jetForSub, rhoPerp, rhoMPerp);
          if (jetMinusBkg.pt() < minJetPt)
            continue;

          jetsGenThisEvent.push_back(jetMinusBkg);
        }
      }
      // ----------------------------------------

      // Fill histograms for unfolding
      ProcessJetMatchingFactorized(jetsGenThisEvent, jetsRecoThisEvent, centrality);
    }
  }
  PROCESS_SWITCH(StrangenessInJetsIons, processPrepareUnfolding, "Process to prepare hsitograms for the unfolding procedure", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<StrangenessInJetsIons>(cfgc)};
}
