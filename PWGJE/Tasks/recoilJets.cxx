// Copyright 2020-2022 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

/// \author Kotliarov Artem <artem.kotliarov@cern.ch>
/// \file recoilJets.cxx
/// \brief hadron-jet correlation analysis

#include "PWGJE/Core/JetDerivedDataUtilities.h"
#include "PWGJE/DataModel/Jet.h"
#include "PWGJE/DataModel/JetReducedData.h"
#include "PWGJE/DataModel/JetSubtraction.h"
#include "PWGLF/DataModel/mcCentrality.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/Core/RecoDecay.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CommonConstants/MathConstants.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/runDataProcessing.h>

#include <TH1.h>
#include <TH2.h>
#include <TH3.h>
#include <TRandom3.h>
#include <TString.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <tuple>
#include <unordered_set>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;

// Shorthand notations

// --- Collisions (+ rho)
using CollDataIt = soa::Filtered<aod::JetCollisions>::iterator;
using CollRhoDataIt = soa::Filtered<soa::Join<aod::JetCollisions, aod::BkgChargedRhos>>::iterator;
using CollRhoOutlierDetIt = soa::Filtered<soa::Join<aod::JetCollisionsMCD, aod::BkgChargedRhos, aod::JCollisionOutliers>>::iterator;
using CollOutlierDetIt = soa::Filtered<soa::Join<aod::JetCollisionsMCD, aod::JCollisionOutliers>>::iterator;
using CollDetIt = soa::Filtered<aod::JetCollisionsMCD>::iterator;
using CollRhoDetIt = soa::Filtered<soa::Join<aod::JetCollisionsMCD, aod::BkgChargedRhos>>::iterator;

using CollPartIt = soa::Filtered<aod::JetMcCollisions>::iterator;
using CollRhoPartTbl = soa::Join<aod::JetMcCollisions, aod::BkgChargedMcRhos>;
using CollRhoPartIt = soa::Filtered<soa::Join<aod::JetMcCollisions, aod::BkgChargedMcRhos>>::iterator;
using CollCentRhoPartIt = soa::Filtered<soa::Join<aod::JetMcCollisions, aod::McCentFT0As, aod::McCentFT0Cs, aod::BkgChargedMcRhos>>::iterator;
using CollRhoOutlierPartIt = soa::Filtered<soa::Join<aod::JetMcCollisions, aod::BkgChargedMcRhos, aod::JMcCollisionOutliers>>::iterator;
using CollCentRhoOutlierPartIt = soa::Filtered<soa::Join<aod::JetMcCollisions, aod::McCentFT0As, aod::McCentFT0Cs, aod::BkgChargedMcRhos, aod::JMcCollisionOutliers>>::iterator;
using CollRhoOutlierPartTbl = soa::Join<aod::JetMcCollisions, aod::BkgChargedMcRhos, aod::JMcCollisionOutliers>;

// --- Event multiplicity (+ ZDC etc.)
using EvMultZDCDataIt = soa::Filtered<soa::Join<aod::JetCollisions, aod::ZDCMults>>::iterator;
using EvMultOutlierZDCDetIt = soa::Filtered<soa::Join<aod::JetCollisionsMCD, aod::JCollisionOutliers, aod::ZDCMults>>::iterator;
using EvMultOutlierPartIt = soa::Filtered<soa::Join<aod::JetMcCollisions, aod::JMcCollisionOutliers>>::iterator;

// --- Tracks / Particles
using TrackTbl = soa::Filtered<aod::JetTracks>;
using OriginalTrackTbl = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection>;
using TrackMCLbsTbl = soa::Filtered<aod::JetTracksMCD>;
using PartTbl = soa::Filtered<aod::JetParticles>;

// --- Jets (with constituents)
using ChJetsDataTbl = soa::Filtered<soa::Join<aod::ChargedJets, aod::ChargedJetConstituents>>;
using ChJetsDetTbl = soa::Filtered<soa::Join<aod::ChargedMCDetectorLevelJets, aod::ChargedMCDetectorLevelJetConstituents>>;
using ChJetsPartTbl = soa::Filtered<soa::Join<aod::ChargedMCParticleLevelJets, aod::ChargedMCParticleLevelJetConstituents>>;

// --- Matched jets (det <-> part)
using MatchedChJetsDetToPartTbl = soa::Filtered<soa::Join<aod::ChargedMCDetectorLevelJets, aod::ChargedMCDetectorLevelJetConstituents, aod::ChargedMCDetectorLevelJetsMatchedToChargedMCParticleLevelJets>>;
using MatchedChJetsPartToDetTbl = soa::Filtered<soa::Join<aod::ChargedMCParticleLevelJets, aod::ChargedMCParticleLevelJetConstituents, aod::ChargedMCParticleLevelJetsMatchedToChargedMCDetectorLevelJets>>;

// --- O2 collisions event selection (not JCollisions)
using CollEvSelExtendedIt = soa::Filtered<soa::Join<aod::Collisions, aod::EvSels, aod::FT0Mults, aod::FT0MultZeqs, aod::MultsExtra, aod::PVMults>>::iterator;
using BCsRun3Tbl = soa::Join<aod::BCsWithTimestamps, aod::BcSels, aod::Run3MatchedToBCSparse>; // aod::Run3MatchedToBCExclusive

struct RecoilJets {

  // List of configurable parameters

  // ---------- Event selection ----------
  struct EvCfg : ConfigurableGroup {
    std::string prefix = "event";
    Configurable<std::string> sel{"sel", "sel8+IsGoodZvtxFT0vsPV+NoSameBunchPileup", "Choose event selection"},
      triggerMasks{"triggerMasks", "", "Relevant trigger masks: fTrackLowPt,fTrackHighPt"};

    Configurable<float> vertexZCut{"vertexZCut", 10., "Accepted z-vertex range"};
    Configurable<bool> skipMBGapEvents{"skipMBGapEvents", true,
                                       "Flag to choose to reject min. bias gap events; jet-level rejection "
                                       "applied at the jet finder level, here rejection is applied for "
                                       "collision and track process functions"};
  } ev;

  // ---------- RCT / flag-based selections ----------
  struct Rct : ConfigurableGroup {
    std::string prefix = "rct";
    Configurable<std::string> label{"label", "CBT_hadronPID", "Apply rct flag"};

    Configurable<bool> enable{"enable", true, "Apply RCT selections"},
      requireZDC{"requireZDC", true, "Require ZDC flag"},
      rejectLimitedAcceptance{"rejectLimitedAcceptance", false, "Reject LimitedAcceptance flag"};
  } rct;

  // ---------- Track selection ----------
  struct Trk : ConfigurableGroup {
    std::string prefix = "track";
    Configurable<std::string> sel{"sel", "globalTracks", "Set track selection"};

    Configurable<float> ptMin{"ptMin", 0.15, "Minimum pT of acceptanced tracks"},
      ptMax{"ptMax", 100., "Maximum pT of acceptanced tracks"},
      etaCut{"etaCut", 0.9, "Eta acceptance of TPC"};
  } trk;

  // ---------- Jet reconstruction ----------
  struct Jets : ConfigurableGroup {
    std::string prefix = "jet";
    Configurable<float> constituentPtMax{"constituentPtMax", 100., "Remove jets with constituent above this pT cut"},
      radius{"radius", 0.4, "Jet cone radius"};
  } jets;

  // ---------- Background tools ----------
  struct Bkgd : ConfigurableGroup {
    std::string prefix = "bkgd";

    // Random cone method
    Configurable<float> randomConeR{"randomConeR", 0.4, "Size of random cone for estimating background fluctuations"},
      minDeltaRToJet{"minDeltaRToJet", 0.0,
                     "Min dR between random cone axis and lead./sublead. jet axis; if 0 -> use R_jet + R_rc"};
  } bkgd;

  // ---------- Normalization FT0 by means ----------
  struct FT0A : ConfigurableGroup {
    std::string prefix = "ft0a";
    Configurable<float> mean{"mean", 3499., "Mean FT0A signal"},
      meanPartLevel{"meanPartLevel", 40.7, "Mean Nch (part level) within FT0A acceptance"},
      meanZeq{"meanZeq", -1., "Mean equalized FT0A signal"};
  } ft0a;

  struct FT0C : ConfigurableGroup {
    std::string prefix = "ft0c";
    Configurable<float> mean{"mean", 844.6, "Mean FT0C signal"},
      meanPartLevel{"meanPartLevel", 43.11, "Mean Nch (part level) within FT0C acceptance"},
      meanZeq{"meanZeq", -1., "Mean equalized FT0C signal"};
  } ft0c;

  // ---------- TT / recoil ----------
  struct TT : ConfigurableGroup {
    std::string prefix = "triggerTrack";
    Configurable<float> fracSig{"fracSig", 0.9, "Fraction of events used for signal TT"};
    Configurable<float> recoilRegion{"recoilRegion", 0.6, "Width of recoil acceptance"};

    Configurable<std::vector<float>> refPtRange{"refPtRange", {5., 7.}, "Reference TT pT range [min,max] (GeV/c)"},
      sigPtRange{"sigPtRange", {10., 18.}, "Signal TT pT range [min,max] (GeV/c)"};

    Configurable<std::vector<float>> phiRestr{"phiRestr", {0., 6.3}, "Phi restriction [min,max] (rad) for TT search"};
  } tt;

  // ---------- Two particle correlations ----------
  struct TwoPartCorrel : ConfigurableGroup {
    std::string prefix = "twoPartCorrel";
    Configurable<std::vector<float>> leadPtRange{"leadPtRange", {4., 6.}, "Leading track pT range [min,max] (GeV/c)"};
    Configurable<float> associatTrackPtMin{"associatTrackPtMin", 2., "Associated track minimum pT (GeV/c)"};
  } twoPartCorrel;

  // ---------- Histogram settings ----------
  struct Hist : ConfigurableGroup {
    std::string prefix = "hist";
    Configurable<bool> sumw2{"sumw2", false, "Enable Sumw2() for histograms"};

    Configurable<uint16_t> jetPtMax{"jetPtMax", 100, "Maximum jet pT stored"},
      multNBins{"multNBins", 600, "Number of bins for scaled FT0M multiplicity"},
      zdcTimeNBins{"zdcTimeNBins", 240, "Number of bins for ZDC timing histograms"};

    ConfigurableAxis multFT0CThresh{"multFT0CThresh", {VARIABLE_WIDTH, 0.0, 0.109421, 0.215022, 0.343214, 0.50515, 0.712277, 0.978245, 1.3189, 1.75744, 2.36001, 3.59696, 25.}, "Percentiles of scaled FT0C: 100%, 90%, 80%, 70%, 60%, 50%, 40%, 30%, 20%, 10%, 1%"};
    ConfigurableAxis multFT0CThreshPartLevel{"multFT0CThreshPartLevel", {VARIABLE_WIDTH, 0.0, 0.0570661, 0.13847, 0.280558, 0.457027, 0.692287, 0.983008, 1.34127, 1.80253, 2.41528, 3.62342, 25.}, "Percentiles of scaled FT0C: 100%, 90%, 80%, 70%, 60%, 50%, 40%, 30%, 20%, 10%, 1%"};

    ConfigurableAxis multFT0MThresh{"multFT0MThresh", {VARIABLE_WIDTH, 0.0, 0.130987, 0.237916, 0.36664, 0.528441, 0.734705, 0.996611, 1.32785, 1.74896, 2.31024, 3.37852, 25.}, "Percentiles of scaled FT0M: 100%, 90%, 80%, 70%, 60%, 50%, 40%, 30%, 20%, 10%, 1%"};
    ConfigurableAxis multFT0MThreshPartLevel{"multFT0MThreshPartLevel", {VARIABLE_WIDTH, 0.0, 0.0682096, 0.160082, 0.302476, 0.480633, 0.699907, 0.986263, 1.34813, 1.80188, 2.39325, 3.49311, 25.}, "Percentiles of scaled FT0M: 100%, 90%, 80%, 70%, 60%, 50%, 40%, 30%, 20%, 10%, 1%"};

    ConfigurableAxis axisPtTrackEff{"axisPtTrackEff", {VARIABLE_WIDTH, 0.0, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 15.0, 20.0, 25.0, 30.0, 40.0, 50.0, 70.0, 100.0}, "#it{p}_{T} (GeV/#it{c})"};

    ConfigurableAxis axisCentrality{"axisCentrality", {VARIABLE_WIDTH, -5.0, 0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0, 55.0, 60.0, 65.0, 70.0, 75.0, 80.0, 85.0, 90.0, 95.0, 100.0, 105.0}, "Centrality (%)"};
  } hist;

  // ---------- Rho-shift settings ----------
  struct RhoShift : ConfigurableGroup {
    std::string prefix = "rhoShiftTTRef";

    // Values from train 747883
    Configurable<float> mb{"mb", 0.286292f, "Rho shift for MB"};
    Configurable<float> ea0To20{"ea0To20", 0.189813f, "Rho shift for EA 0-20%"};
    Configurable<float> ea0To10{"ea0To10", 0.180575f, "Rho shift for EA 0-10%"};
    Configurable<float> ea20To40{"ea20To40", 0.131103f, "Rho shift for EA 20-40%"};
    Configurable<float> ea60To80{"ea60To80", 0.092541f, "Rho shift for EA 60-80%"};
    Configurable<float> ea50To100{"ea50To100", 0.106569f, "Rho shift for EA 50-100%"};
    Configurable<float> ea80To100{"ea80To100", 0.0998433f, "Rho shift for EA 80-100%"};

    Configurable<float> mbPart{"mbPart", 0.0f, "Rho shift for MB part. level MC"};
  } cfgRhoShift;

  // ---------- ITS-TPC matching efficiency settings ----------
  struct ITSTPCMatchingEff : ConfigurableGroup {
    std::string prefix = "ITSTPCMatchingEff";

    Configurable<uint16_t> dcaXYNBins{"dcaXYNBins", 150, "Number of DCAxy bins"};
    Configurable<uint16_t> dcaZNBins{"dcaZNBins", 40, "Number of DCAz bins"};

    ConfigurableAxis axisPtITSTPCMatching{"axisPtITSTPCMatching", {VARIABLE_WIDTH, 0.0, 0.15, 0.2, 0.3, 0.5, 1., 2., 3., 4., 6., 8., 10., 20.}, "pT bin edges for ITS-TPC matching"};

  } cfgITSTPCMatchingEff;

  // Auxiliary variables
  std::unique_ptr<TRandom3> randGen = std::make_unique<TRandom3>(0);

  // Declare filter on collision Z vertex
  Filter jCollisionFilter = nabs(aod::jcollision::posZ) < ev.vertexZCut.node();
  Filter jCollisionFilterMC = nabs(aod::jmccollision::posZ) < ev.vertexZCut.node();
  Filter collisionFilter = nabs(aod::collision::posZ) < ev.vertexZCut.node();

  // Declare filters on accepted tracks and MC particles (settings for jet reco are provided in the jet finder wagon)
  Filter trackFilter = aod::jtrack::pt > trk.ptMin.node() && aod::jtrack::pt < trk.ptMax.node() && nabs(aod::jtrack::eta) < trk.etaCut.node();
  Filter partFilter = nabs(aod::jmcparticle::eta) < trk.etaCut.node();

  // Declare filter on jets
  Filter jetRadiusFilter = aod::jet::r == nround(jets.radius.node() * 100.);
  Filter jetEtaFilter = nabs(aod::jet::eta) < trk.etaCut.node() - jets.radius.node(); // 0.5 in our analysis

  HistogramRegistry spectra;

  std::vector<int> eventSelectionBits;
  int trackSelection = -1;
  std::vector<int> triggerMaskBits;

  Service<o2::framework::O2DatabasePDG> pdg{};
  Preslice<MatchedChJetsPartToDetTbl> partJetsByMcCollision = aod::jet::mcCollisionId;
  Preslice<aod::JetParticles> particlesByMcCollision = aod::jet::mcCollisionId;

  template <typename AxisObject>
  struct AxisDesc {
    AxisDesc(const char* label_, const AxisObject& axis_, const std::string& axisName_ = "")
      : label(label_), axis(axis_), axisName(axisName_) {}

    const char* label;    // "FT0C" / "FT0M"
    AxisObject axis;      // AxisSpec or ConfigurableAxis
    std::string axisName; // Empty for AxisSpec
  };

  struct FT0Metrics {
    float multFT0A = 0.f;
    float multFT0C = 0.f;
    float multFT0M = 0.f;
    float scaledFT0A = 0.f;
    float scaledFT0C = 0.f;
    float scaledFT0M = 0.f;
  };

  // Indices of the FT0 percentile boundaries in the configurable axis
  enum FT0PercentileEdge {
    kEA100 = 0,
    kEA90,
    kEA80,
    kEA70,
    kEA60,
    kEA50,
    kEA40,
    kEA30,
    kEA20,
    kEA10,
    kEA1,
    kEA0
  };

  // EA intervals used for the rho-shift correction
  enum EAInterval {
    kMB = 0,
    kEA0_20,
    kEA0_10,
    kEA20_40,
    kEA60_80,
    kEA50_100,
    kEA80_100
  };

  // Configuration of an EA interval used for the TTRef rho shift
  struct EARhoShift {
    EAInterval interval;
    const char* label;
    float rhoShift;
  };

  std::array<EARhoShift, 7> eaRhoShifts{{{.interval = kMB, .label = "EA_MB", .rhoShift = 0.0f},
                                         {.interval = kEA0_20, .label = "EA_Perc_0_20", .rhoShift = 0.0f},
                                         {.interval = kEA0_10, .label = "EA_Perc_0_10", .rhoShift = 0.0f},
                                         {.interval = kEA20_40, .label = "EA_Perc_20_40", .rhoShift = 0.0f},
                                         {.interval = kEA60_80, .label = "EA_Perc_60_80", .rhoShift = 0.0f},
                                         {.interval = kEA50_100, .label = "EA_Perc_50_100", .rhoShift = 0.0f},
                                         {.interval = kEA80_100, .label = "EA_Perc_80_100", .rhoShift = 0.0f}}};

  void init(InitContext const&)
  {
    // Initialize rho-shift values from configurables
    eaRhoShifts[kMB].rhoShift = cfgRhoShift.mb.value;
    eaRhoShifts[kEA0_20].rhoShift = cfgRhoShift.ea0To20.value;
    eaRhoShifts[kEA0_10].rhoShift = cfgRhoShift.ea0To10.value;
    eaRhoShifts[kEA20_40].rhoShift = cfgRhoShift.ea20To40.value;
    eaRhoShifts[kEA60_80].rhoShift = cfgRhoShift.ea60To80.value;
    eaRhoShifts[kEA50_100].rhoShift = cfgRhoShift.ea50To100.value;
    eaRhoShifts[kEA80_100].rhoShift = cfgRhoShift.ea80To100.value;

    // Initialize histogram axes: configurable
    AxisSpec pT{hist.jetPtMax, 0.0, hist.jetPtMax * 1., "#it{p}_{T} (GeV/#it{c})"};
    AxisSpec jetPTcorr{hist.jetPtMax + 20, -20., hist.jetPtMax * 1.0, "#it{p}_{T, jet}^{ch, corr} (GeV/#it{c})"};
    AxisSpec jetPTcorrFinnerBin{4800, -20., 100., "#it{p}_{T, jet}^{ch, corr} (GeV/#it{c})"};
    AxisSpec scaledFT0A{hist.multNBins, 0.0, 20., "FT0A / #LT FT0A #GT"};
    AxisSpec scaledFT0C{hist.multNBins, 0.0, 20., "FT0C / #LT FT0C #GT"};
    AxisSpec scaledFT0M{hist.multNBins, 0.0, 20., "FT0M^{*}"};
    AxisSpec zdcTiming{hist.zdcTimeNBins, -30., 30., ""};
    AxisSpec dcaXY{cfgITSTPCMatchingEff.dcaXYNBins, -3., 3., "DCA_{xy} (cm)"};
    AxisSpec dcaZ{cfgITSTPCMatchingEff.dcaZNBins, -10., 10., "DCA_{z} (cm)"};

    // Fixed size histo
    AxisSpec unscaledFT0A{2000, 0.0, 40000., "FT0A"};
    AxisSpec unscaledFT0C{2000, 0.0, 40000., "FT0C"};
    AxisSpec unscaledFT0M{3000, 0.0, 60000., "FT0M (FT0A + FT0C)"};

    AxisSpec zdcNeutronA{1000, 0.0, 5000., "ZNA"};
    AxisSpec zdcNeutronC{1000, 0.0, 5000., "ZNC"};
    AxisSpec zdcNeutronM{4000, 0.0, 8000., "ZNM (ZNA + ZNC)"};

    AxisSpec zdcProtonA{1000, 0.0, 5000., "ZPA"};
    AxisSpec zdcProtonC{1000, 0.0, 5000., "ZPC"};
    AxisSpec zdcProtonM{4000, 0.0, 8000., "ZPM (ZPA + ZPC)"};

    AxisSpec phiAngle{40, 0.0, constants::math::TwoPI, "#it{#varphi} (rad)"};
    AxisSpec deltaPhiAngle{52, 0.0, constants::math::PI, "#Delta#it{#varphi} (rad)"};
    AxisSpec pseudorap{40, -1., 1., "#it{#eta}"};
    AxisSpec pseudorapJets{20, -0.5, 0.5, "#it{#eta}_{jet}"};
    AxisSpec jetArea{50, 0.0, 5., "Area_{jet}"};
    AxisSpec rho{100, 0.0, 50., "#it{#rho}"};

    // AxisSpec pseudorapITSTPC{10, -1., 1., "#it{#eta}"};
    // AxisSpec phiAngleITSTPC{18, 0.0, constants::math::TwoPI, "#it{#varphi} (rad)"};
    AxisSpec matchingCategoryTPCITS{2, -0.5, 1.5, "TPC | ITS+TPC"};
    AxisSpec matchingCategoryITSTPC{2, -0.5, 1.5, "ITS | ITS+TPC"};
    AxisSpec primaryFlag{2, -0.5, 1.5, "Primary selection: 0 = fail, 1 = pass"};

    std::string nameFT0Caxis = "FT0C / #LT FT0C #GT";
    std::string nameFT0Maxis = "FT0M^{*}";
    std::string nameCentralityAxis = "Centrality (%)";

    // FIT detector
    std::array<AxisDesc<AxisSpec>, 2> arrAxisSpecScaledEA = {{{"FT0C", scaledFT0C},
                                                              {"FT0M", scaledFT0M}}};

    std::array<AxisDesc<AxisSpec>, 3> arrAxisSpecUnscaledEA = {{{"FT0A", unscaledFT0A},
                                                                {"FT0C", unscaledFT0C},
                                                                {"FT0M", unscaledFT0M}}};

    std::array<AxisDesc<ConfigurableAxis>, 2> arrConfigurableAxisEA = {{{"FT0C", hist.multFT0CThresh, nameFT0Caxis},
                                                                        {"FT0M", hist.multFT0MThresh, nameFT0Maxis}}};

    std::array<AxisDesc<ConfigurableAxis>, 2> arrConfigurableAxisEAPartLevel = {{{"FT0C", hist.multFT0CThreshPartLevel, nameFT0Caxis},
                                                                                 {"FT0M", hist.multFT0MThreshPartLevel, nameFT0Maxis}}};

    std::array<AxisDesc<ConfigurableAxis>, 2> arrConfigurableAxisCentrality = {{{"CentFT0C", hist.axisCentrality, nameCentralityAxis},
                                                                                {"CentFT0M", hist.axisCentrality, nameCentralityAxis}}};

    // Zero-degree calorimeter
    std::array<AxisDesc<AxisSpec>, 3> arrAxisSpecZDCNeutron = {{{"ZNA", zdcNeutronA},
                                                                {"ZNC", zdcNeutronC},
                                                                {"ZNM", zdcNeutronM}}};

    std::array<AxisDesc<AxisSpec>, 3> arrAxisSpecZDCProton = {{{"ZPA", zdcProtonA},
                                                               {"ZPC", zdcProtonC},
                                                               {"ZPM", zdcProtonM}}};

    // Convert configurable strings to std::string
    std::string evSelToString = static_cast<std::string>(ev.sel);
    std::string trkSelToString = static_cast<std::string>(trk.sel);

    eventSelectionBits = jetderiveddatautilities::initialiseEventSelectionBits(evSelToString);
    trackSelection = jetderiveddatautilities::initialiseTrackSelection(trkSelToString);
    triggerMaskBits = jetderiveddatautilities::initialiseTriggerMaskBits(ev.triggerMasks);

    const auto phiMin = tt.phiRestr->at(0);
    const auto phiMax = tt.phiRestr->at(1);

    // List of raw and MC det. distributions
    if (doprocessData || doprocessMCDetLevel || doprocessMCDetLevelWeighted) {
      spectra.add("hEventSelectionCountReco", "Count # of events", kTH1F, {{5, 0.0, 5.}});
      spectra.get<TH1>(HIST("hEventSelectionCountReco"))->GetXaxis()->SetBinLabel(1, "Total # of events");
      spectra.get<TH1>(HIST("hEventSelectionCountReco"))->GetXaxis()->SetBinLabel(2, Form("# of events after sel. %s", evSelToString.data()));
      spectra.get<TH1>(HIST("hEventSelectionCountReco"))->GetXaxis()->SetBinLabel(3, "# of events w. outlier");
      spectra.get<TH1>(HIST("hEventSelectionCountReco"))->GetXaxis()->SetBinLabel(4, "# of events w/o assoc MC.");
      spectra.get<TH1>(HIST("hEventSelectionCountReco"))->GetXaxis()->SetBinLabel(5, "# of selected events");

      spectra.add("hTrackSelectionCount", "Count # of tracks", kTH1F, {{2, 0.0, 2.}});
      spectra.get<TH1>(HIST("hTrackSelectionCount"))->GetXaxis()->SetBinLabel(1, "Total # of tracks");
      spectra.get<TH1>(HIST("hTrackSelectionCount"))->GetXaxis()->SetBinLabel(2, Form("# of tracks after sel. %s", trkSelToString.data()));

      spectra.add("hTTSig_pT", "#it{p}_{T} spectrum of all found TT_{Sig}", kTH1F, {{40, 10., 50.}}); // needed to distinguish merged data from diff. wagons

      spectra.add("hJetPtEtaPhiRhoArea", "Charact. of inclusive jets", kTHnSparseF, {pT, pseudorapJets, phiAngle, rho, jetArea}, hist.sumw2);
      spectra.add("hJetArea_JetPt_Rho_TTRef", "Events w. TT_{Ref}: A_{jet} & jet pT & #rho", kTH3F, {jetArea, pT, rho}, hist.sumw2);
      spectra.add("hJetArea_JetPt_Rho_TTSig", "Events w. TT_{Sig}: A_{jet} & jet pT & #rho", kTH3F, {jetArea, pT, rho}, hist.sumw2);

      for (const auto& eaAxis : arrConfigurableAxisEA) {
        spectra.add(Form("hScaled%s_vertexZ", eaAxis.label),
                    Form("Scaled %s vs. Z vertex of collisions", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, {60, -12., 12., "#it{z}_{vertex}"}}, hist.sumw2);

        spectra.add(Form("hScaled%sTrackPtEtaPhi", eaAxis.label),
                    "Charact. of tracks",
                    kTHnSparseF, {{eaAxis.axis, eaAxis.axisName}, pT, pseudorap, phiAngle}, hist.sumw2);

        auto tmpHistPointer = spectra.add<TH2>(Form("hScaled%s_Ntrig", eaAxis.label),
                                               Form("Scaled %s vs Total number of selected triggers per class", eaAxis.label),
                                               kTH2F, {{eaAxis.axis, eaAxis.axisName}, {2, 0.0, 2.}}, hist.sumw2);
        tmpHistPointer->GetYaxis()->SetBinLabel(1, "TT_{Ref}");
        tmpHistPointer->GetYaxis()->SetBinLabel(2, "TT_{Sig}");

        spectra.add(Form("hScaled%s_TTRef_per_event", eaAxis.label),
                    Form("Scaled %s vs Number of TT_{Ref} per event", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, {15, 0.5, 15.5, "# of TT_{Ref}"}});

        spectra.add(Form("hScaled%s_TTSig_per_event", eaAxis.label),
                    Form("Scaled %s vs Number of TT_{Sig} per event", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, {10, 0.5, 10.5, "# of TT_{Sig}"}});

        spectra.add(Form("hScaled%s_DPhi_JetPt_Corr_TTRef", eaAxis.label),
                    Form("Events w. TT_{Ref}: scaled %s & #Delta#varphi & #it{p}_{T, jet}^{ch}", eaAxis.label),
                    kTH3F, {{eaAxis.axis, eaAxis.axisName}, deltaPhiAngle, jetPTcorr}, hist.sumw2);

        spectra.add(Form("hScaled%s_DPhi_JetPt_Corr_TTSig", eaAxis.label),
                    Form("Events w. TT_{Sig}: scaled %s & #Delta#varphi & #it{p}_{T, jet}^{ch}", eaAxis.label),
                    kTH3F, {{eaAxis.axis, eaAxis.axisName}, deltaPhiAngle, jetPTcorr}, hist.sumw2);

        spectra.add(Form("hScaled%s_DPhi_JetPt_TTRef", eaAxis.label),
                    Form("Events w. TT_{Ref}: scaled %s & #Delta#varphi & #it{p}_{T, jet}^{ch}", eaAxis.label),
                    kTH3F, {{eaAxis.axis, eaAxis.axisName}, deltaPhiAngle, pT}, hist.sumw2);

        spectra.add(Form("hScaled%s_DPhi_JetPt_TTSig", eaAxis.label),
                    Form("Events w. TT_{Sig}: scaled %s & #Delta#varphi & #it{p}_{T, jet}^{ch}", eaAxis.label),
                    kTH3F, {{eaAxis.axis, eaAxis.axisName}, deltaPhiAngle, pT}, hist.sumw2);

        spectra.add(Form("hScaled%s_Recoil_JetPt_Corr_TTRef", eaAxis.label),
                    Form("Events w. TT_{Ref}: scaled %s & #it{p}_{T} of recoil jets", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, jetPTcorrFinnerBin}, hist.sumw2);

        spectra.add(Form("hScaled%s_Recoil_JetPt_Corr_TTSig", eaAxis.label),
                    Form("Events w. TT_{Sig}: scaled %s & #it{p}_{T} of recoil jets", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, jetPTcorrFinnerBin}, hist.sumw2);

        spectra.add(Form("hScaled%s_Recoil_JetPt_TTRef", eaAxis.label),
                    Form("Events w. TT_{Ref}: scaled %s & #it{p}_{T} of recoil jets", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, pT}, hist.sumw2);

        spectra.add(Form("hScaled%s_Recoil_JetPt_TTSig", eaAxis.label),
                    Form("Events w. TT_{Sig}: scaled %s & #it{p}_{T} of recoil jets", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, pT}, hist.sumw2);

        spectra.add(Form("hScaled%s_Rho", eaAxis.label),
                    Form("Scaled %s & #rho", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, rho}, hist.sumw2);

        spectra.add(Form("hScaled%s_Rho_TTRef", eaAxis.label),
                    Form("Events w. TT_{Ref}: scaled %s & #rho", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, rho}, hist.sumw2);

        spectra.add(Form("hScaled%s_Rho_TTSig", eaAxis.label),
                    Form("Events w. TT_{Sig}: scaled %s & #rho", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, rho}, hist.sumw2);

        // Rectricted phi range for TT selection
        spectra.add(Form("hScaled%s_Ntrig_RestrictedPhi", eaAxis.label),
                    Form("Scaled %s vs Total number of selected triggers per class #in #varphi (%.2f, %.2f)", eaAxis.label, phiMin, phiMax),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, {2, 0.0, 2.}}, hist.sumw2);

        spectra.add(Form("hScaled%s_Recoil_JetPt_Corr_TTRef_RestrictedPhi", eaAxis.label),
                    Form("Events w. TT_{Ref}: scaled %s & #it{p}_{T} of recoil jets", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, jetPTcorrFinnerBin}, hist.sumw2);

        spectra.add(Form("hScaled%s_Recoil_JetPt_Corr_TTSig_RestrictedPhi", eaAxis.label),
                    Form("Events w. TT_{Sig}: scaled %s & #it{p}_{T} of recoil jets", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, jetPTcorrFinnerBin}, hist.sumw2);

        spectra.add(Form("hScaled%s_DPhi_JetPt_Corr_TTRef_RestrictedPhi", eaAxis.label),
                    Form("Events w. TT_{Ref} #in #varphi (%.2f, %.2f): scaled %s & #Delta#varphi & #it{p}_{T, jet}^{ch}", phiMin, phiMax, eaAxis.label),
                    kTH3F, {{eaAxis.axis, eaAxis.axisName}, deltaPhiAngle, jetPTcorr}, hist.sumw2);

        spectra.add(Form("hScaled%s_DPhi_JetPt_Corr_TTSig_RestrictedPhi", eaAxis.label),
                    Form("Events w. TT_{Sig} #in #varphi (%.2f, %.2f): scaled %s & #Delta#varphi & #it{p}_{T, jet}^{ch}", phiMin, phiMax, eaAxis.label),
                    kTH3F, {{eaAxis.axis, eaAxis.axisName}, deltaPhiAngle, jetPTcorr}, hist.sumw2);
      }

      for (const auto& eaAxis : arrAxisSpecScaledEA) {
        spectra.add(Form("hScaled%s", eaAxis.label),
                    Form("Scaled %s", eaAxis.label),
                    kTH1F, {eaAxis.axis});

        spectra.add(Form("hScaled%s_TTRef", eaAxis.label),
                    Form("Events w. TT_{Ref}: scaled %s", eaAxis.label),
                    kTH1F, {eaAxis.axis});

        spectra.add(Form("hScaled%s_TTSig", eaAxis.label),
                    Form("Events w. TT_{Sig}: scaled %s", eaAxis.label),
                    kTH1F, {eaAxis.axis});
      }

      // Centrality dependence
      for (const auto& centAxis : arrConfigurableAxisCentrality) {

        // Vertex Z position
        spectra.add(Form("h%s_vertexZ", centAxis.label),
                    Form("%s vs Z vertex of collisions", centAxis.label),
                    kTH2F, {{centAxis.axis, centAxis.axisName}, {60, -12., 12., "#it{z}_{vertex}"}}, hist.sumw2);

        // Distributions of centrality in events w/o and w. TT
        spectra.add(Form("h%s", centAxis.label),
                    Form("%s", centAxis.label),
                    kTH1F, {{centAxis.axis, centAxis.axisName}});

        spectra.add(Form("h%s_TTRef", centAxis.label),
                    Form("%s in events w. TT_{Ref}", centAxis.label),
                    kTH1F, {{centAxis.axis, centAxis.axisName}});

        spectra.add(Form("h%s_TTSig", centAxis.label),
                    Form("%s in events w. TT_{Sig}", centAxis.label),
                    kTH1F, {{centAxis.axis}});

        // Distribution of tracks
        spectra.add(Form("h%sTrackPtEtaPhi", centAxis.label),
                    "Charact. of tracks",
                    kTHnSparseF, {{centAxis.axis, centAxis.axisName}, pT, pseudorap, phiAngle}, hist.sumw2);

        // Rho vs centrality
        spectra.add(Form("h%s_Rho", centAxis.label),
                    Form("%s & #rho", centAxis.label),
                    kTH2F, {{centAxis.axis, centAxis.axisName}, rho}, hist.sumw2);

        spectra.add(Form("h%s_Rho_TTRef", centAxis.label),
                    Form("Events w. TT_{Ref}: %s & #rho", centAxis.label),
                    kTH2F, {{centAxis.axis, centAxis.axisName}, rho}, hist.sumw2);

        spectra.add(Form("h%s_Rho_TTSig", centAxis.label),
                    Form("Events w. TT_{Sig}: %s & #rho", centAxis.label),
                    kTH2F, {{centAxis.axis, centAxis.axisName}, rho}, hist.sumw2);

        // Recoil jets vs centrality
        auto tmpHistPointer = spectra.add<TH2>(Form("h%s_Ntrig", centAxis.label),
                                               Form("%s vs Total number of selected triggers per class", centAxis.label),
                                               kTH2F, {{centAxis.axis, centAxis.axisName}, {2, 0.0, 2.}});
        tmpHistPointer->GetYaxis()->SetBinLabel(1, "TT_{Ref}");
        tmpHistPointer->GetYaxis()->SetBinLabel(2, "TT_{Sig}");

        spectra.add(Form("h%s_DPhi_JetPt_Corr_TTRef", centAxis.label),
                    Form("Events w. TT_{Ref}: %s & #Delta#varphi & #it{p}_{T, jet}^{ch}", centAxis.label),
                    kTH3F, {{centAxis.axis, centAxis.axisName}, deltaPhiAngle, jetPTcorr}, hist.sumw2);

        spectra.add(Form("h%s_DPhi_JetPt_Corr_TTSig", centAxis.label),
                    Form("Events w. TT_{Sig}: %s & #Delta#varphi & #it{p}_{T, jet}^{ch}", centAxis.label),
                    kTH3F, {{centAxis.axis, centAxis.axisName}, deltaPhiAngle, jetPTcorr}, hist.sumw2);

        spectra.add(Form("h%s_Recoil_JetPt_Corr_TTRef", centAxis.label),
                    Form("Events w. TT_{Ref}: %s & #it{p}_{T} of recoil jets", centAxis.label),
                    kTH2F, {{centAxis.axis, centAxis.axisName}, jetPTcorrFinnerBin}, hist.sumw2);

        spectra.add(Form("h%s_Recoil_JetPt_Corr_TTSig", centAxis.label),
                    Form("Events w. TT_{Sig}: %s & #it{p}_{T} of recoil jets", centAxis.label),
                    kTH2F, {{centAxis.axis, centAxis.axisName}, jetPTcorrFinnerBin}, hist.sumw2);

        spectra.add(Form("h%s_FT0MStar", centAxis.label),
                    Form("Correlation of %s vs. FT0M^{*}", centAxis.label),
                    kTH2F, {{centAxis.axis, centAxis.axisName}, scaledFT0M}, hist.sumw2);
      }

      spectra.add("hCentFT0C_ScaledFT0C",
                  "Correlation of CentFT0C vs. scaled FT0C",
                  kTH2F, {{hist.axisCentrality, nameCentralityAxis}, scaledFT0C}, hist.sumw2);

      // Register TTRef recoil spectra with rho-shift correction.
      for (const auto& ea : eaRhoShifts) {
        spectra.add(Form("h%s_Recoil_JetPt_Corr_RhoShifted_TTRef", ea.label),
                    Form("%s: recoil jet p_{T} (#rho shifted)", ea.label),
                    kTH1F, {jetPTcorrFinnerBin}, hist.sumw2);

        spectra.add(Form("h%s_RhoShifted_TTRef", ea.label),
                    Form("%s: #rho shifted in events w. TT_{Ref}", ea.label),
                    kTH1F, {rho}, hist.sumw2);
      }
    }

    // List of MC particle level distributions
    if (doprocessMCPartLevel || doprocessMCPartLevelWeighted) {
      spectra.add("hEventSelectionCountPartLevel", "Count # of events in the part. level analysis", kTH1F, {{4, 0.0, 4.}});
      spectra.get<TH1>(HIST("hEventSelectionCountPartLevel"))->GetXaxis()->SetBinLabel(1, "Total # of events");
      spectra.get<TH1>(HIST("hEventSelectionCountPartLevel"))->GetXaxis()->SetBinLabel(2, Form("# of events after sel. %s", evSelToString.data()));
      spectra.get<TH1>(HIST("hEventSelectionCountPartLevel"))->GetXaxis()->SetBinLabel(3, "# of events w. outlier");
      spectra.get<TH1>(HIST("hEventSelectionCountPartLevel"))->GetXaxis()->SetBinLabel(4, "# of selected events");

      spectra.add("ptHat", "Distribution of pT hat", kTH1F, {{2000, 0.0, 1000.}});

      spectra.add("hJetPtEtaPhiRhoArea_Part", "Charact. of inclusive part. level jets", kTHnSparseF, {pT, pseudorapJets, phiAngle, rho, jetArea}, hist.sumw2);
      spectra.add("hJetArea_JetPt_Rho_TTRef_Part", "Events w. TT_{Ref}: A_{jet} & jet pT & #rho", kTH3F, {jetArea, pT, rho}, hist.sumw2);
      spectra.add("hJetArea_JetPt_Rho_TTSig_Part", "Events w. TT_{Sig}: A_{jet} & jet pT & #rho", kTH3F, {jetArea, pT, rho}, hist.sumw2);

      for (const auto& eaAxis : arrConfigurableAxisEAPartLevel) {
        spectra.add(Form("hScaled%s_vertexZ_Part", eaAxis.label),
                    "Z vertex of MC collision",
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, {60, -12., 12., "#it{z}_{vertex}"}}, hist.sumw2);

        auto tmpHistPointer = spectra.add<TH2>(Form("hScaled%s_Ntrig_Part", eaAxis.label),
                                               Form("Scaled %s vs Total number of selected triggers per class", eaAxis.label),
                                               kTH2F, {{eaAxis.axis, eaAxis.axisName}, {2, 0.0, 2.}});
        tmpHistPointer->GetYaxis()->SetBinLabel(1, "TT_{Ref}");
        tmpHistPointer->GetYaxis()->SetBinLabel(2, "TT_{Sig}");

        spectra.add(Form("hScaled%sTrackPtEtaPhi_Part", eaAxis.label),
                    "Charact. of MC generated particles",
                    kTHnSparseF, {{eaAxis.axis, eaAxis.axisName}, pT, pseudorap, phiAngle}, hist.sumw2);

        spectra.add(Form("hScaled%s_TTRef_per_event_Part", eaAxis.label),
                    Form("Scaled %s vs Number of MC TT_{Ref} per event", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, {15, 0.5, 15.5, "# of TT_{Ref}"}});

        spectra.add(Form("hScaled%s_TTSig_per_event_Part", eaAxis.label),
                    Form("Scaled %s vs Number of MC TT_{Sig} per event", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, {10, 0.5, 10.5, "# of TT_{Sig}"}});

        spectra.add(Form("hScaled%s_DPhi_JetPt_Corr_TTRef_Part", eaAxis.label),
                    Form("MC events w. TT_{Ref}: scaled %s & #Delta#varphi & #it{p}_{T, jet}^{ch}", eaAxis.label),
                    kTH3F, {{eaAxis.axis, eaAxis.axisName}, deltaPhiAngle, jetPTcorr}, hist.sumw2);

        spectra.add(Form("hScaled%s_DPhi_JetPt_Corr_TTSig_Part", eaAxis.label),
                    Form("MC events w. TT_{Sig}: scaled %s & #Delta#varphi & #it{p}_{T, jet}^{ch}", eaAxis.label),
                    kTH3F, {{eaAxis.axis, eaAxis.axisName}, deltaPhiAngle, jetPTcorr}, hist.sumw2);

        spectra.add(Form("hScaled%s_DPhi_JetPt_TTRef_Part", eaAxis.label),
                    Form("MC events w. TT_{Ref}: scaled %s & #Delta#varphi & #it{p}_{T, jet}^{ch}", eaAxis.label),
                    kTH3F, {{eaAxis.axis, eaAxis.axisName}, deltaPhiAngle, pT}, hist.sumw2);

        spectra.add(Form("hScaled%s_DPhi_JetPt_TTSig_Part", eaAxis.label),
                    Form("MC events w. TT_{Sig}: scaled %s & #Delta#varphi & #it{p}_{T, jet}^{ch}", eaAxis.label),
                    kTH3F, {{eaAxis.axis, eaAxis.axisName}, deltaPhiAngle, pT}, hist.sumw2);

        spectra.add(Form("hScaled%s_Recoil_JetPt_Corr_TTRef_Part", eaAxis.label),
                    Form("MC events w. TT_{Ref}: scaled %s & #it{p}_{T} of recoil jets", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, jetPTcorrFinnerBin}, hist.sumw2);

        spectra.add(Form("hScaled%s_Recoil_JetPt_Corr_TTSig_Part", eaAxis.label),
                    Form("MC events w. TT_{Sig}: scaled %s & #it{p}_{T} of recoil jets", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, jetPTcorrFinnerBin}, hist.sumw2);

        spectra.add(Form("hScaled%s_Recoil_JetPt_TTRef_Part", eaAxis.label),
                    Form("MC events w. TT_{Ref}: scaled %s & #it{p}_{T} of recoil jets", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, pT}, hist.sumw2);

        spectra.add(Form("hScaled%s_Recoil_JetPt_TTSig_Part", eaAxis.label),
                    Form("MC events w. TT_{Sig}: scaled %s & #it{p}_{T} of recoil jets", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, pT}, hist.sumw2);

        spectra.add(Form("hScaled%s_Rho_Part", eaAxis.label),
                    Form("MC events %s & #rho", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, rho}, hist.sumw2);

        spectra.add(Form("hScaled%s_Rho_TTRef_Part", eaAxis.label),
                    Form("MC events w. TT_{Ref}: scaled %s & #rho", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, rho}, hist.sumw2);

        spectra.add(Form("hScaled%s_Rho_TTSig_Part", eaAxis.label),
                    Form("MC events w. TT_{Sig}: scaled %s & #rho", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, rho}, hist.sumw2);

        // Rectricted phi range for TT selection
        spectra.add(Form("hScaled%s_Ntrig_RestrictedPhi_Part", eaAxis.label),
                    Form("Scaled %s vs Total number of selected triggers per class #in #varphi (%.2f, %.2f)", eaAxis.label, phiMin, phiMax),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, {2, 0.0, 2.}}, hist.sumw2);

        spectra.add(Form("hScaled%s_Recoil_JetPt_Corr_TTRef_RestrictedPhi_Part", eaAxis.label),
                    Form("Events w. TT_{Ref}: scaled %s & #it{p}_{T} of recoil jets", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, jetPTcorrFinnerBin}, hist.sumw2);

        spectra.add(Form("hScaled%s_Recoil_JetPt_Corr_TTSig_RestrictedPhi_Part", eaAxis.label),
                    Form("Events w. TT_{Sig}: scaled %s & #it{p}_{T} of recoil jets", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, jetPTcorrFinnerBin}, hist.sumw2);

        spectra.add(Form("hScaled%s_DPhi_JetPt_Corr_TTRef_RestrictedPhi_Part", eaAxis.label),
                    Form("MC events w. TT_{Ref} #in #varphi (%.2f, %.2f): scaled %s & #Delta#varphi & #it{p}_{T, jet}^{ch}", phiMin, phiMax, eaAxis.label),
                    kTH3F, {{eaAxis.axis, eaAxis.axisName}, deltaPhiAngle, jetPTcorr}, hist.sumw2);

        spectra.add(Form("hScaled%s_DPhi_JetPt_Corr_TTSig_RestrictedPhi_Part", eaAxis.label),
                    Form("MC events w. TT_{Sig} #in #varphi (%.2f, %.2f): scaled %s & #Delta#varphi & #it{p}_{T, jet}^{ch}", phiMin, phiMax, eaAxis.label),
                    kTH3F, {{eaAxis.axis, eaAxis.axisName}, deltaPhiAngle, jetPTcorr}, hist.sumw2);
      }

      for (const auto& eaAxis : arrAxisSpecScaledEA) {
        spectra.add(Form("hScaled%s_Part", eaAxis.label),
                    "Scaled EA in MC collisions",
                    kTH1F, {eaAxis.axis});

        spectra.add(Form("hScaled%s_TTRef_Part", eaAxis.label),
                    Form("MC events w. TT_{Ref}: scaled %s", eaAxis.label),
                    kTH1F, {eaAxis.axis});

        spectra.add(Form("hScaled%s_TTSig_Part", eaAxis.label),
                    Form("MC events w. TT_{Sig}: scaled %s", eaAxis.label),
                    kTH1F, {eaAxis.axis});
      }

      // Centrality dependence
      for (const auto& centAxis : arrConfigurableAxisCentrality) {

        // Vertex Z position
        spectra.add(Form("h%s_vertexZ_Part", centAxis.label),
                    "Centrality vs Z vertex of MC collisions",
                    kTH2F, {{centAxis.axis, centAxis.axisName}, {60, -12., 12., "#it{z}_{vertex}"}}, hist.sumw2);

        // Distributions of centrality in events w/o and w. TT
        spectra.add(Form("h%s_Part", centAxis.label),
                    "Centrality in MC collisions",
                    kTH1F, {{centAxis.axis, centAxis.axisName}});

        spectra.add(Form("h%s_TTRef_Part", centAxis.label),
                    Form("%s in MC events w. TT_{Ref}", centAxis.label),
                    kTH1F, {{centAxis.axis, centAxis.axisName}});

        spectra.add(Form("h%s_TTSig_Part", centAxis.label),
                    Form("%s in MC events w. TT_{Sig}", centAxis.label),
                    kTH1F, {{centAxis.axis}});

        // Distribution of tracks
        spectra.add(Form("h%sTrackPtEtaPhi_Part", centAxis.label),
                    "Charact. of MC generated particles",
                    kTHnSparseF, {{centAxis.axis, centAxis.axisName}, pT, pseudorap, phiAngle}, hist.sumw2);

        // Rho vs centrality
        spectra.add(Form("h%s_Rho_Part", centAxis.label),
                    Form("MC events %s & #rho", centAxis.label),
                    kTH2F, {{centAxis.axis, centAxis.axisName}, rho}, hist.sumw2);

        spectra.add(Form("h%s_Rho_TTRef_Part", centAxis.label),
                    Form("MC events w. TT_{Ref}: %s & #rho", centAxis.label),
                    kTH2F, {{centAxis.axis, centAxis.axisName}, rho}, hist.sumw2);

        spectra.add(Form("h%s_Rho_TTSig_Part", centAxis.label),
                    Form("MC events w. TT_{Sig}: %s & #rho", centAxis.label),
                    kTH2F, {{centAxis.axis, centAxis.axisName}, rho}, hist.sumw2);

        // Recoil jets vs centrality
        auto tmpHistPointer = spectra.add<TH2>(Form("h%s_Ntrig_Part", centAxis.label),
                                               Form("%s vs Total number of selected MC triggers per class", centAxis.label),
                                               kTH2F, {{centAxis.axis, centAxis.axisName}, {2, 0.0, 2.}});
        tmpHistPointer->GetYaxis()->SetBinLabel(1, "TT_{Ref}");
        tmpHistPointer->GetYaxis()->SetBinLabel(2, "TT_{Sig}");

        spectra.add(Form("h%s_DPhi_JetPt_Corr_TTRef_Part", centAxis.label),
                    Form("MC events w. TT_{Ref}: %s & #Delta#varphi & #it{p}_{T, jet}^{ch}", centAxis.label),
                    kTH3F, {{centAxis.axis, centAxis.axisName}, deltaPhiAngle, jetPTcorr}, hist.sumw2);

        spectra.add(Form("h%s_DPhi_JetPt_Corr_TTSig_Part", centAxis.label),
                    Form("MC events w. TT_{Sig}: %s & #Delta#varphi & #it{p}_{T, jet}^{ch}", centAxis.label),
                    kTH3F, {{centAxis.axis, centAxis.axisName}, deltaPhiAngle, jetPTcorr}, hist.sumw2);

        spectra.add(Form("h%s_Recoil_JetPt_Corr_TTRef_Part", centAxis.label),
                    Form("MC events w. TT_{Ref}: %s & #it{p}_{T} of recoil jets", centAxis.label),
                    kTH2F, {{centAxis.axis, centAxis.axisName}, jetPTcorrFinnerBin}, hist.sumw2);

        spectra.add(Form("h%s_Recoil_JetPt_Corr_TTSig_Part", centAxis.label),
                    Form("MC events w. TT_{Sig}: %s & #it{p}_{T} of recoil jets", centAxis.label),
                    kTH2F, {{centAxis.axis, centAxis.axisName}, jetPTcorrFinnerBin}, hist.sumw2);
      }

      // Register TTRef recoil spectra with rho-shift correction
      spectra.add("hEA_MB_Recoil_JetPt_Corr_RhoShifted_TTRef_Part",
                  "EA_MB: recoil jet #it{p}_{T} (#rho shifted)",
                  kTH1F, {jetPTcorrFinnerBin}, hist.sumw2);

      spectra.add("hEA_MB_RhoShifted_TTRef_Part",
                  "EA_MB: #rho shifted in events w. TT_{Ref}",
                  kTH1F, {rho}, hist.sumw2);
    }

    // Jet matching analysis
    if (doprocessJetsGeoMatching || doprocessJetsGeoMatchingWeighted || doprocessJetsGeoPtMatchingWeighted || doprocessJetsGeoPtMatching) {
      AxisSpec detJetPt{200, 0.0, 200., "#it{p}_{T, det} (GeV/#it{c})"};
      AxisSpec detJetPtCorr{220, -20.0, 200., "#it{p}_{T, det}^{corr.} (GeV/#it{c})"};

      AxisSpec partJetPt{200, 0.0, 200., "#it{p}_{T, part} (GeV/#it{c})"};
      AxisSpec partJetPtCorr{220, -20.0, 200., "#it{p}_{T, part}^{corr.} (GeV/#it{c})"};

      AxisSpec relJetSmearPt{100, -5., 1., "(#it{p}_{T, part} - #it{p}_{T, det}) / #it{p}_{T, part}"};
      AxisSpec jetSmearPhi{100, -0.5, 0.5, "#it{#varphi}_{part} - #it{#varphi}_{det}"};

      AxisSpec numberMatchedDetJets{4, 0.5, 4.5, "# of matched det. level jets"};

      //====================================================================================
      // Part. level jets
      spectra.add("hPartLevelInclusiveJetsPt",
                  "All part. level inclusive jets",
                  kTH1F, {partJetPt}, hist.sumw2);

      spectra.add("hPartLevelRecoilJetsPt",
                  "All part. level recoil jets",
                  kTH1F, {partJetPt}, hist.sumw2);

      spectra.add("hMissedInclusiveJetsPt",
                  "Part. level inclusive jets w/o matched pair",
                  kTH1F, {partJetPt}, hist.sumw2);

      spectra.add("hMissedRecoilJetsPt",
                  "Part. level recoil jets w/o matched pair",
                  kTH1F, {partJetPt}, hist.sumw2);

      //====================================================================================
      // Det. level jets
      spectra.add("hDetLevelInclusiveJetsPt",
                  "All reconstructed inclusive jets",
                  kTH1F, {detJetPt}, hist.sumw2);

      spectra.add("hDetLevelRecoilJetsPt",
                  "All reconstructed recoil jets",
                  kTH1F, {detJetPt}, hist.sumw2);

      spectra.add("hFakeInclusiveJetsPt",
                  "Det. level inclusive jets w/o matched pair",
                  kTH1F, {detJetPt}, hist.sumw2);

      spectra.add("hFakeRecoilJetsPt",
                  "Det. level recoil jets w/o matched pair",
                  kTH1F, {detJetPt}, hist.sumw2);

      //====================================================================================
      // Response matrices with inclusive jets
      spectra.add("hResponseMatrixInclusiveJetsPt",
                  "Correlation inclusive #it{p}_{T, det.} vs. #it{p}_{T, part}",
                  kTH2F, {detJetPt, partJetPt}, hist.sumw2);

      // Response matrices with recoil jets
      spectra.add("hResponseMatrixRecoilJetsPt",
                  "Correlation recoil #it{p}_{T, det.} vs. #it{p}_{T, part}",
                  kTH2F, {detJetPt, partJetPt}, hist.sumw2);

      //====================================================================================
      // Jet energy scale and resolution
      spectra.add("hInclusiveJESPtCorr",
                  "ES of inclusive jets vs. #it{p}_{T, part}^{corr.}",
                  kTH2F, {relJetSmearPt, partJetPtCorr}, hist.sumw2);

      spectra.add("hRecoilJESPtCorr",
                  "ES of recoil jets vs. #it{p}_{T, part}^{corr.}",
                  kTH2F, {relJetSmearPt, partJetPtCorr}, hist.sumw2);

      //====================================================================================
      // Centrality-differential corrected spectra and response QA
      for (const auto& centAxis : arrConfigurableAxisCentrality) {

        spectra.add(Form("h%s_ResponseMatrixInclusiveJetsPtCorr", centAxis.label),
                    Form("%s: correlation inclusive #it{p}_{T, det.}^{corr.} vs. #it{p}_{T, part}^{corr.}", centAxis.label),
                    kTH3F, {{centAxis.axis, centAxis.axisName}, detJetPtCorr, partJetPtCorr}, hist.sumw2);

        spectra.add(Form("h%s_ResponseMatrixRecoilJetsPtCorr", centAxis.label),
                    Form("%s: correlation recoil #it{p}_{T, det.}^{corr.} vs. #it{p}_{T, part}^{corr.}", centAxis.label),
                    kTH3F, {{centAxis.axis, centAxis.axisName}, detJetPtCorr, partJetPtCorr}, hist.sumw2);

        spectra.add(Form("h%s_InclusiveJESPt", centAxis.label),
                    Form("%s: ES of inclusive jets vs. #it{p}_{T, part}", centAxis.label),
                    kTH3F, {{centAxis.axis, centAxis.axisName}, relJetSmearPt, partJetPt}, hist.sumw2);

        spectra.add(Form("h%s_RecoilJESPt", centAxis.label),
                    Form("%s: ES of recoil jets vs. #it{p}_{T, part}", centAxis.label),
                    kTH3F, {{centAxis.axis, centAxis.axisName}, relJetSmearPt, partJetPt}, hist.sumw2);

        spectra.add(Form("h%s_InclusiveJESPhi", centAxis.label),
                    Form("%s: #varphi resolution as a func. of jet #it{p}_{T, part}", centAxis.label),
                    kTH3F, {{centAxis.axis, centAxis.axisName}, jetSmearPhi, partJetPt}, hist.sumw2);

        spectra.add(Form("h%s_RecoilJESPhi", centAxis.label),
                    Form("%s: #varphi resolution as a func. of jet #it{p}_{T, part}", centAxis.label),
                    kTH3F, {{centAxis.axis, centAxis.axisName}, jetSmearPhi, partJetPt}, hist.sumw2);

        spectra.add(Form("h%s_FakeInclusiveJetsPtCorr", centAxis.label),
                    Form("%s: det. level inclusive jets w/o matched pair", centAxis.label),
                    kTH2F, {{centAxis.axis, centAxis.axisName}, detJetPtCorr}, hist.sumw2);

        spectra.add(Form("h%s_FakeRecoilJetsPtCorr", centAxis.label),
                    Form("%s: det. level recoil jets w/o matched pair", centAxis.label), kTH2F,
                    {{centAxis.axis, centAxis.axisName}, detJetPtCorr}, hist.sumw2);

        spectra.add(Form("h%s_DetLevelInclusiveJetsPtCorr", centAxis.label),
                    Form("%s: all reconstructed inclusive jets", centAxis.label),
                    kTH2F, {{centAxis.axis, centAxis.axisName}, detJetPtCorr}, hist.sumw2);

        spectra.add(Form("h%s_DetLevelRecoilJetsPtCorr", centAxis.label),
                    Form("%s: all reconstructed recoil jets", centAxis.label),
                    kTH2F, {{centAxis.axis, centAxis.axisName}, detJetPtCorr}, hist.sumw2);

        spectra.add(Form("h%s_PartLevelInclusiveJetsPtCorr", centAxis.label),
                    Form("%s: all part. level inclusive jets", centAxis.label),
                    kTH2F, {{centAxis.axis, centAxis.axisName}, partJetPtCorr}, hist.sumw2);

        spectra.add(Form("h%s_PartLevelRecoilJetsPtCorr", centAxis.label),
                    Form("%s: all part. level recoil jets", centAxis.label),
                    kTH2F, {{centAxis.axis, centAxis.axisName}, partJetPtCorr}, hist.sumw2);

        spectra.add(Form("h%s_MissedInclusiveJetsPtCorr", centAxis.label),
                    Form("%s: part. level inclusive jets w/o matched pair", centAxis.label),
                    kTH2F, {{centAxis.axis, centAxis.axisName}, partJetPtCorr}, hist.sumw2);

        spectra.add(Form("h%s_MissedRecoilJetsPtCorr", centAxis.label),
                    Form("%s: part. level recoil jets w/o matched pair", centAxis.label),
                    kTH2F, {{centAxis.axis, centAxis.axisName}, partJetPtCorr}, hist.sumw2);
      }

      //====================================================================================
      // EA-differential corrected spectra and response QA
      for (const auto& eaAxis : arrConfigurableAxisEA) {
        spectra.add(Form("hScaled%s_ResponseMatrixInclusiveJetsPtCorr", eaAxis.label),
                    Form("Scaled %s: correlation inclusive #it{p}_{T, det.}^{corr.} vs. #it{p}_{T, part}^{corr.}", eaAxis.label),
                    kTH3F, {{eaAxis.axis, eaAxis.axisName}, detJetPtCorr, partJetPtCorr}, hist.sumw2);

        spectra.add(Form("hScaled%s_ResponseMatrixRecoilJetsPtCorr", eaAxis.label),
                    Form("Scaled %s: correlation recoil #it{p}_{T, det.}^{corr.} vs. #it{p}_{T, part}^{corr.}", eaAxis.label),
                    kTH3F, {{eaAxis.axis, eaAxis.axisName}, detJetPtCorr, partJetPtCorr}, hist.sumw2);

        spectra.add(Form("hScaled%s_InclusiveJESPt", eaAxis.label),
                    Form("Scaled %s: ES of inclusive jets vs. #it{p}_{T, part}", eaAxis.label),
                    kTH3F, {{eaAxis.axis, eaAxis.axisName}, relJetSmearPt, partJetPt}, hist.sumw2);

        spectra.add(Form("hScaled%s_RecoilJESPt", eaAxis.label),
                    Form("Scaled %s: ES of recoil jets vs. #it{p}_{T, part}", eaAxis.label),
                    kTH3F, {{eaAxis.axis, eaAxis.axisName}, relJetSmearPt, partJetPt}, hist.sumw2);

        spectra.add(Form("hScaled%s_InclusiveJESPhi", eaAxis.label),
                    Form("Scaled %s: #varphi resolution as a func. of jet #it{p}_{T, part}", eaAxis.label),
                    kTH3F, {{eaAxis.axis, eaAxis.axisName}, jetSmearPhi, partJetPt}, hist.sumw2);

        spectra.add(Form("hScaled%s_RecoilJESPhi", eaAxis.label),
                    Form("Scaled %s: #varphi resolution as a func. of jet #it{p}_{T, part}", eaAxis.label),
                    kTH3F, {{eaAxis.axis, eaAxis.axisName}, jetSmearPhi, partJetPt}, hist.sumw2);

        spectra.add(Form("hScaled%s_FakeInclusiveJetsPtCorr", eaAxis.label),
                    Form("Scaled %s: det. level inclusive jets w/o matched pair", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, detJetPtCorr}, hist.sumw2);

        spectra.add(Form("hScaled%s_FakeRecoilJetsPtCorr", eaAxis.label),
                    Form("Scaled %s: det. level recoil jets w/o matched pair", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, detJetPtCorr}, hist.sumw2);

        spectra.add(Form("hScaled%s_DetLevelInclusiveJetsPtCorr", eaAxis.label),
                    Form("Scaled %s: all reconstructed inclusive jets", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, detJetPtCorr}, hist.sumw2);

        spectra.add(Form("hScaled%s_DetLevelRecoilJetsPtCorr", eaAxis.label),
                    Form("Scaled %s: all reconstructed recoil jets", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, detJetPtCorr}, hist.sumw2);

        spectra.add(Form("hScaled%s_PartLevelInclusiveJetsPtCorr", eaAxis.label),
                    Form("Scaled %s: all part. level inclusive jets", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, partJetPtCorr}, hist.sumw2);

        spectra.add(Form("hScaled%s_PartLevelRecoilJetsPtCorr", eaAxis.label),
                    Form("Scaled %s: all part. level recoil jets", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, partJetPtCorr}, hist.sumw2);

        spectra.add(Form("hScaled%s_MissedInclusiveJetsPtCorr", eaAxis.label),
                    Form("Scaled %s: part. level inclusive jets w/o matched pair", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, partJetPtCorr}, hist.sumw2);

        spectra.add(Form("hScaled%s_MissedRecoilJetsPtCorr", eaAxis.label),
                    Form("Scaled %s: part. level recoil jets w/o matched pair", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, partJetPtCorr}, hist.sumw2);
      }

      //====================================================================================
      // Utility histograms
      spectra.add("hNumberMatchedInclusiveDetJetsPerOnePartJet",
                  "# of det. level inclusive jets per 1 part. level jet vs. #it{p}_{T, det.} vs. #it{p}_{T, part.}",
                  kTH3F, {{numberMatchedDetJets}, {detJetPt}, {partJetPt}}, hist.sumw2);

      spectra.add("hNumberMatchedRecoilDetJetsPerOnePartJet",
                  "# of det. level recoil jets per 1 part. level jet vs. #it{p}_{T, det.} vs. #it{p}_{T, part.}",
                  kTH3F, {{numberMatchedDetJets}, {detJetPt}, {partJetPt}}, hist.sumw2);
    }

    // Multiplicity for raw data and detector level MC
    if (doprocessEventActivity || doprocessEventActivityMCDetLevelWeighted) {

      //====================================================================================
      // FIT data
      for (const auto& eaAxis : arrAxisSpecUnscaledEA) {
        spectra.add(Form("hMult%s", eaAxis.label),
                    Form("Mult. signal %s", eaAxis.label),
                    kTH1F, {eaAxis.axis}, hist.sumw2);
      }

      spectra.add("hScaledMultFT0A", "Scaled FTOA signal", kTH1F, {scaledFT0A}, hist.sumw2);
      for (const auto& eaAxis : arrAxisSpecScaledEA) {
        spectra.add(Form("hScaledMult%s", eaAxis.label),
                    Form("Scaled %s signal", eaAxis.label),
                    kTH1F, {eaAxis.axis}, hist.sumw2);
      }

      //====================================================================================
      // Zero-degree calorimeter data
      for (size_t i = 0; i < arrAxisSpecZDCNeutron.size(); ++i) {
        spectra.add(Form("hMult%s", arrAxisSpecZDCNeutron[i].label),
                    Form("Mult. signal from %s", arrAxisSpecZDCNeutron[i].label),
                    kTH1F, {arrAxisSpecZDCNeutron[i].axis}, hist.sumw2);

        spectra.add(Form("hMult%s", arrAxisSpecZDCProton[i].label),
                    Form("Mult. signal from %s", arrAxisSpecZDCProton[i].label),
                    kTH1F, {arrAxisSpecZDCProton[i].axis}, hist.sumw2);

        // Correlation
        spectra.add(Form("h%s_vs_%s", arrAxisSpecZDCProton[i].label, arrAxisSpecZDCNeutron[i].label),
                    Form("Correlation of signals %s vs %s", arrAxisSpecZDCProton[i].label, arrAxisSpecZDCNeutron[i].label),
                    kTH2F, {{arrAxisSpecZDCProton[i].axis}, {arrAxisSpecZDCNeutron[i].axis}}, hist.sumw2);
      }

      //====================================================================================
      // FT0 vs. ZDC correlation
      for (size_t i = 0; i < arrAxisSpecUnscaledEA.size(); ++i) {
        spectra.add(Form("hMult%s_vs_%s", arrAxisSpecUnscaledEA[i].label, arrAxisSpecZDCNeutron[i].label),
                    Form("Correlation of signals %s vs %s", arrAxisSpecUnscaledEA[i].label, arrAxisSpecZDCNeutron[i].label),
                    kTH2F, {{arrAxisSpecUnscaledEA[i].axis}, {arrAxisSpecZDCNeutron[i].axis}}, hist.sumw2);

        if (i != 0) {
          spectra.add(Form("hScaledMult%s_vs_%s", arrAxisSpecScaledEA[i - 1].label, arrAxisSpecZDCNeutron[i].label),
                      Form("Correlation of signals scaled %s vs %s", arrAxisSpecScaledEA[i - 1].label, arrAxisSpecZDCNeutron[i].label),
                      kTH2F, {{arrAxisSpecScaledEA[i - 1].axis}, {arrAxisSpecZDCNeutron[i].axis}}, hist.sumw2);

          spectra.add(Form("hScaledMult%s_vs_%s", arrAxisSpecScaledEA[i - 1].label, arrAxisSpecZDCProton[i].label),
                      Form("Correlation of signals scaled %s vs %s", arrAxisSpecScaledEA[i - 1].label, arrAxisSpecZDCProton[i].label),
                      kTH2F, {{arrAxisSpecScaledEA[i - 1].axis}, {arrAxisSpecZDCProton[i].axis}}, hist.sumw2);
        } else {
          spectra.add("hScaledMultFT0A_vs_ZNA", "Correlation of signals scaled FT0A vs ZNA", kTH2F, {{scaledFT0A}, {arrAxisSpecZDCNeutron[i].axis}}, hist.sumw2);
          spectra.add("hScaledMultFT0A_vs_ZPA", "Correlation of signals scaled FT0A vs ZPA", kTH2F, {{scaledFT0A}, {arrAxisSpecZDCProton[i].axis}}, hist.sumw2);
        }
      }

      spectra.add("hScaledMultFT0M_vs_ZNA_vs_ZNC",
                  "Correlation of signals FT0M^{*} vs ZNA vs ZNC",
                  kTH3F, {{scaledFT0M}, {600, 0.0, 3000., "ZNA"}, {600, 0.0, 3000., "ZNC"}}, hist.sumw2);

      spectra.add("hScaledMultFT0M_vs_ZPA_vs_ZPC",
                  "Correlation of signals FT0M^{*} vs ZPA vs ZPC",
                  kTH3F, {{scaledFT0M}, {600, 0.0, 3000., "ZPA"}, {600, 0.0, 3000., "ZPC"}}, hist.sumw2);
    }

    // Multiplicity for particle level MC
    if (doprocessEventActivityMCPartLevel || doprocessEventActivityMCPartLevelWeighted) {
      spectra.add("hMultFT0APartLevel", "# of primary particles within FTOA acceptance", kTH1F, {{2000, 0.0, 1000., "FT0A"}}, hist.sumw2);
      spectra.add("hMultFT0CPartLevel", "# of primary particles within FTOC acceptance", kTH1F, {{2000, 0.0, 1000., "FT0C"}}, hist.sumw2);
      spectra.add("hMultFT0MPartLevel", "Total # of primary particles from FT0A & FTOC", kTH1F, {{4000, 0.0, 2000., "FT0M"}}, hist.sumw2);

      spectra.add("hScaledMultFT0APartLevel", "Scaled # of primary particles within FTOA acceptance", kTH1F, {{scaledFT0A}}, hist.sumw2);
      for (const auto& eaAxis : arrAxisSpecScaledEA) {
        spectra.add(Form("hScaledMult%sPartLevel", eaAxis.label),
                    Form("Scaled # of primary particles within %s acceptance", eaAxis.label),
                    kTH1F, {{eaAxis.axis}}, hist.sumw2);
      }
    }

    if (doprocessEventActivitySelectionQA) {
      spectra.add("hEventSelectionCountQA", "Count # of events in the analysis", kTH1F, {{5, 0.0, 5.}});
      spectra.get<TH1>(HIST("hEventSelectionCountQA"))->GetXaxis()->SetBinLabel(1, "sel8");
      spectra.get<TH1>(HIST("hEventSelectionCountQA"))->GetXaxis()->SetBinLabel(2, "IsGoodZvtxFT0vsPV");
      spectra.get<TH1>(HIST("hEventSelectionCountQA"))->GetXaxis()->SetBinLabel(3, "NoSameBunchPileup");
      spectra.get<TH1>(HIST("hEventSelectionCountQA"))->GetXaxis()->SetBinLabel(4, "NoCollInTimeRangeStandard");
      spectra.get<TH1>(HIST("hEventSelectionCountQA"))->GetXaxis()->SetBinLabel(5, "All flags");

      //====================================================================================
      // ZNA vs. ZNC correlation
      spectra.add("hTimeCorrZnaZnc",
                  "Correlat. #it{t}_{ZNA} - #it{t}_{ZNC} vs. #it{t}_{ZNA} + #it{t}_{ZNC}",
                  kTH2F, {{500, -10., 10., "#it{t}_{ZNA} - #it{t}_{ZNC} (ns)"}, {500, -10., 10., "#it{t}_{ZNA} + #it{t}_{ZNC} (ns)"}}, hist.sumw2);
      for (const auto& eaAxis : arrAxisSpecScaledEA) {

        // ZNA vs. ZNC vs. scaled FIT signal
        spectra.add(Form("hTimeZnaVsZncVs%s", eaAxis.label),
                    Form("Correlat. #it{t}_{ZNA} (ns) vs. #it{t}_{ZNC} (ns) vs. scaled %s", eaAxis.label),
                    kTH3F, {{zdcTiming}, {zdcTiming}, {eaAxis.axis}}, hist.sumw2);

        // Number of tracks from PV within acceptance |eta| < 0.8
        spectra.add(Form("hScaled%s_TracksPV", eaAxis.label),
                    Form("Correlat. scaled %s vs. PV tracks", eaAxis.label),
                    kTH2F, {{eaAxis.axis}, {700, 0., 700.}}, hist.sumw2);

        // ITS-only tracks
        spectra.add(Form("hScaled%s_ITStracks", eaAxis.label),
                    Form("Correlat. scaled %s vs. number of ITS tracks", eaAxis.label),
                    kTH2F, {{eaAxis.axis}, {700, 0., 700.}}, hist.sumw2);
      }

      //====================================================================================
      // EA equalized for the vertex position with FT0 detector
      for (const auto& eaAxis : arrAxisSpecUnscaledEA) {
        spectra.add(Form("hMultZeq%s", eaAxis.label),
                    Form("Equalized mult. %s", eaAxis.label),
                    kTH1F, {{eaAxis.axis}}, hist.sumw2);
      }

      // Scaled EA
      spectra.add("hScaledZeqFT0A", "Equalized scaled FT0A", kTH1F, {{scaledFT0A}}, hist.sumw2);
      for (const auto& eaAxis : arrAxisSpecScaledEA) {
        spectra.add(Form("hScaledZeq%s", eaAxis.label),
                    Form("Equalized scaled %s", eaAxis.label),
                    kTH1F, {{eaAxis.axis}}, hist.sumw2);
      }

      //====================================================================================
      // Run-by-run study of EA
      const std::vector<const char*> runNumbersOO = {
        "564356", "564359", "564373", "564374", "564387", "564400", "564414", "564430", "564445"};
      const int nRunsOO = runNumbersOO.size();

      std::vector<const char*> evSelFlags = {
        "sel8", "sel8 + IsGoodZvtxFT0vsPV", "sel8 + NoSameBunchPileup", "NoCollInTimeRangeStandard", "sel8 && IsGoodZvtxFT0vsPV && NoSameBunchPileup && NoCollInTimeRangeStandard"};
      const int nEvSelFlags = evSelFlags.size();

      // Scaled FT0 signal; Run-by-run QA
      spectra.add("hScaledFT0APerRunPerSetOfFlags",
                  "Scaled FT0A signal per run per set of ev. sel. flags",
                  kTH3F, {{scaledFT0A}, {nRunsOO, 0., nRunsOO * 1.}, {nEvSelFlags, 0., nEvSelFlags * 1.}}, hist.sumw2);
      setBinLabelsYZAxes(spectra.get<TH3>(HIST("hScaledFT0APerRunPerSetOfFlags")), runNumbersOO, evSelFlags);

      for (const auto& eaAxis : arrAxisSpecScaledEA) {
        auto tmpHistPointer = spectra.add<TH3>(Form("hScaled%sPerRunPerSetOfFlags", eaAxis.label),
                                               Form("Scaled %s signal per run per set of ev. sel. flags", eaAxis.label),
                                               kTH3F, {{eaAxis.axis}, {nRunsOO, 0., nRunsOO * 1.}, {nEvSelFlags, 0., nEvSelFlags * 1.}}, hist.sumw2);
        setBinLabelsYZAxes(tmpHistPointer, runNumbersOO, evSelFlags);
      }

      // Unscaled FT0 signal; check whether mean value is the same for all runs
      for (const auto& eaAxis : arrAxisSpecUnscaledEA) {
        auto tmpHistPointer = spectra.add<TH3>(Form("h%sPerRunPerSetOfFlags", eaAxis.label),
                                               Form("%s signal per run per set of ev. sel. flags", eaAxis.label),
                                               kTH3F, {{eaAxis.axis}, {nRunsOO, 0., nRunsOO * 1.}, {nEvSelFlags, 0., nEvSelFlags * 1.}}, hist.sumw2);
        setBinLabelsYZAxes(tmpHistPointer, runNumbersOO, evSelFlags);
      }

      // Check whether each BC has FT0 signal
      spectra.add("hIsFT0SignalComeFromCollPerRun", "", kTH2F, {{4, 0., 4.}, {nRunsOO, 0., nRunsOO * 1.}});
      spectra.get<TH2>(HIST("hIsFT0SignalComeFromCollPerRun"))->GetXaxis()->SetBinLabel(1, "BC has FT0");
      spectra.get<TH2>(HIST("hIsFT0SignalComeFromCollPerRun"))->GetXaxis()->SetBinLabel(2, "BC has not FT0");
      spectra.get<TH2>(HIST("hIsFT0SignalComeFromCollPerRun"))->GetXaxis()->SetBinLabel(3, "Coll. w. BC");
      spectra.get<TH2>(HIST("hIsFT0SignalComeFromCollPerRun"))->GetXaxis()->SetBinLabel(4, "Coll. w/o BC");
      setBinLabelsYZAxes(spectra.get<TH2>(HIST("hIsFT0SignalComeFromCollPerRun")), runNumbersOO, {});

      // FT0 signal for the case when there is no associated BC
      spectra.add("hScaledFT0AsignalWithoutBC", "", kTH2F, {{scaledFT0A}, {nRunsOO, 0., nRunsOO * 1.}});
      setBinLabelsYZAxes(spectra.get<TH2>(HIST("hScaledFT0AsignalWithoutBC")), runNumbersOO, {});

      for (const auto& eaAxis : arrAxisSpecScaledEA) {
        auto tmpHistPointer = spectra.add<TH2>(Form("hScaled%ssignalWithoutBC", eaAxis.label),
                                               "",
                                               kTH2F, {{eaAxis.axis}, {nRunsOO, 0., nRunsOO * 1.}});
        setBinLabelsYZAxes(tmpHistPointer, runNumbersOO, {});
      }
    }

    // Di-hadron correlation
    if (doprocessLeadingAndAssociatedTracksTask) {
      const auto pTLeadTrackMin = twoPartCorrel.leadPtRange->at(0);
      const auto pTLeadTrackMax = twoPartCorrel.leadPtRange->at(1);

      for (const auto& eaAxis : arrAxisSpecScaledEA) {
        spectra.add(Form("hScaled%s_NleadTracks", eaAxis.label),
                    Form("Total number of selected leading tracks vs scaled %s", eaAxis.label),
                    kTH2F, {{eaAxis.axis}, {1, 0.0, 1.}}, hist.sumw2);

        spectra.add(Form("hScaled%s_Correlation_LeadTrack_AssociatTracks", eaAxis.label),
                    Form("Leading track #it{p}_{T} #in (%.2f, %.2f); Associated track #it{p}_{T} #in (%.2f, #it{p}_{T, lead. trk})", pTLeadTrackMin, pTLeadTrackMax, twoPartCorrel.associatTrackPtMin.value),
                    kTH2F, {{eaAxis.axis}, {160, -1.28, 5.0, "#it{#varphi} (rad)"}}, hist.sumw2);
      }
    }

    // Bkgd fluctuations in raw and MC det. level data
    const auto ptTTsigMin = tt.sigPtRange->at(0);
    const auto ptTTsigMax = tt.sigPtRange->at(1);

    if (doprocessBkgdFluctuations || doprocessBkgdFluctuationsMCDetLevel || doprocessBkgdFluctuationsMCDetLevelWeighted) {
      for (const auto& eaAxis : arrAxisSpecScaledEA) {
        spectra.add(Form("hScaled%s_deltaPtRandomCone", eaAxis.label),
                    Form("Bkgd fluctuations RC with #it{R} = %.1f vs. EA", bkgd.randomConeR.value),
                    kTH2F, {{eaAxis.axis}, {400, -40., 60., "#delta#it{p}_{T} (GeV/#it{c})"}}, hist.sumw2);

        spectra.add(Form("hScaled%s_deltaPtRandomConeAvoidLeadJet", eaAxis.label),
                    Form("Bkgd fluctuations RC with #it{R} = %.1f avoid lead jet in vic. %.1f vs. EA", bkgd.randomConeR.value, bkgd.minDeltaRToJet.value),
                    kTH2F, {{eaAxis.axis}, {400, -40., 60., "#delta#it{p}_{T} (GeV/#it{c})"}}, hist.sumw2);

        spectra.add(Form("hScaled%s_deltaPtPerpConeAvoidLeadJet", eaAxis.label),
                    Form("Bkgd fluctuations PC with #it{R} = %.1f avoid lead jet in vic. %.1f vs. EA", bkgd.randomConeR.value, bkgd.minDeltaRToJet.value),
                    kTH2F, {{eaAxis.axis}, {400, -40., 60., "#delta#it{p}_{T} (GeV/#it{c})"}}, hist.sumw2);

        spectra.add(Form("hScaled%s_deltaPtRandomConeAvoidLeadAndSubleadJet", eaAxis.label),
                    Form("Bkgd fluctuations RC with #it{R} = %.1f avoid lead, sublead jet in vic. %.1f vs. EA", bkgd.randomConeR.value, bkgd.minDeltaRToJet.value),
                    kTH2F, {{eaAxis.axis}, {400, -40., 60., "#delta#it{p}_{T} (GeV/#it{c})"}}, hist.sumw2);

        spectra.add(Form("hScaled%s_deltaPtPerpConeTTSig", eaAxis.label),
                    Form("Bkgd fluctuations PC with #it{R} = %.1f in events with TT{%.0f, %.0f} vs. EA", bkgd.randomConeR.value, ptTTsigMin, ptTTsigMax),
                    kTH2F, {{eaAxis.axis}, {400, -40., 60., "#delta#it{p}_{T} (GeV/#it{c})"}}, hist.sumw2);
      }
    }

    // Bkgd fluctuations in MC part. level data
    if (doprocessBkgdFluctuationsMCPartLevel || doprocessBkgdFluctuationsMCPartLevelWeighted) {
      for (const auto& eaAxis : arrAxisSpecScaledEA) {
        spectra.add(Form("hScaled%s_deltaPtRandomCone_PartLevel", eaAxis.label),
                    Form("Bkgd fluctuations RC with #it{R} = %.1f vs. EA", bkgd.randomConeR.value),
                    kTH2F, {{eaAxis.axis}, {400, -40., 60., "#delta#it{p}_{T} (GeV/#it{c})"}}, hist.sumw2);

        spectra.add(Form("hScaled%s_deltaPtRandomConeAvoidLeadJet_PartLevel", eaAxis.label),
                    Form("Bkgd fluctuations RC with #it{R} = %.1f avoid lead jet in vic. %.1f vs. EA", bkgd.randomConeR.value, bkgd.minDeltaRToJet.value),
                    kTH2F, {{eaAxis.axis}, {400, -40., 60., "#delta#it{p}_{T} (GeV/#it{c})"}}, hist.sumw2);

        spectra.add(Form("hScaled%s_deltaPtPerpConeAvoidLeadJet_PartLevel", eaAxis.label),
                    Form("Bkgd fluctuations PC with #it{R} = %.1f avoid lead jet in vic. %.1f vs. EA", bkgd.randomConeR.value, bkgd.minDeltaRToJet.value),
                    kTH2F, {{eaAxis.axis}, {400, -40., 60., "#delta#it{p}_{T} (GeV/#it{c})"}}, hist.sumw2);

        spectra.add(Form("hScaled%s_deltaPtRandomConeAvoidLeadAndSubleadJet_PartLevel", eaAxis.label),
                    Form("Bkgd fluctuations RC with #it{R} = %.1f avoid lead, sublead jet in vic. %.1f vs. EA", bkgd.randomConeR.value, bkgd.minDeltaRToJet.value),
                    kTH2F, {{eaAxis.axis}, {400, -40., 60., "#delta#it{p}_{T} (GeV/#it{c})"}}, hist.sumw2);

        spectra.add(Form("hScaled%s_deltaPtPerpConeTTSig_PartLevel", eaAxis.label),
                    Form("Bkgd fluctuations RC with #it{R} = %.1f in events with TT{%.0f, %.0f} in vic. %.1f vs. EA", bkgd.randomConeR.value, ptTTsigMin, ptTTsigMax, bkgd.minDeltaRToJet.value),
                    kTH2F, {{eaAxis.axis}, {400, -40., 60., "#delta#it{p}_{T} (GeV/#it{c})"}}, hist.sumw2);
      }
    }

    // Smearing of trigger-track parameters
    if (doprocessTTSmearingPtPhi || doprocessTTSmearingPtPhiWeighted) {
      AxisSpec relPtSmearTT{120, -5., 1., "(#it{p}_{T, part} - #it{p}_{T, det}) / #it{p}_{T, part}"};
      AxisSpec smearPhi{80, -0.2, 0.2, "#it{#varphi}_{part} - #it{#varphi}_{det}"};
      AxisSpec smearEta{80, -0.2, 0.2, "#it{#eta}_{part} - #it{#eta}_{det}"};

      int nBinsPtTTSig = static_cast<int>(tt.sigPtRange->at(1) - tt.sigPtRange->at(0)) * 5;
      int nBinsPtTTRef = static_cast<int>(tt.refPtRange->at(1) - tt.refPtRange->at(0)) * 5;
      AxisSpec partPtTTSig{nBinsPtTTSig, tt.sigPtRange->at(0), tt.sigPtRange->at(1), "#it{p}_{T, part}^{TT_{Sig}}"};
      AxisSpec partPtTTRef{nBinsPtTTRef, tt.refPtRange->at(0), tt.refPtRange->at(1), "#it{p}_{T, part}^{TT_{Ref}}"};

      //====================================================================================
      // Signal TT
      for (const auto& eaAxis : arrAxisSpecScaledEA) {
        spectra.add(Form("hScaledMult%s_PtSmearingTTSig", eaAxis.label),
                    Form("#it{p}_{T} smearing of TT_{Sig} vs %s", eaAxis.label),
                    kTH3F, {{eaAxis.axis}, {relPtSmearTT}, {partPtTTSig}}, hist.sumw2);

        spectra.add(Form("hScaledMult%s_PhiSmearingTTSig", eaAxis.label),
                    Form("#it{#varphi} smearing of TT_{Sig} vs %s", eaAxis.label),
                    kTH3F, {{eaAxis.axis}, {smearPhi}, {partPtTTSig}}, hist.sumw2);

        spectra.add(Form("hScaledMult%s_EtaSmearingTTSig", eaAxis.label),
                    Form("#it{#eta} smearing of TT_{Sig} vs %s", eaAxis.label),
                    kTH3F, {{eaAxis.axis}, {smearEta}, {partPtTTSig}}, hist.sumw2);

        auto tmpHistPointer = spectra.add<TH3>(Form("hScaled%s_FractionOfPartTTSigSatisfCond", eaAxis.label),
                                               "Check associat. part. level also satisf. TT_{Sig} conditions",
                                               kTH3F, {{eaAxis.axis}, {2, 0.0, 2.0}, {2, 0.0, 2.0}});
        tmpHistPointer->GetYaxis()->SetBinLabel(1, "#in |#it{#eta}| < 0.9");
        tmpHistPointer->GetYaxis()->SetBinLabel(2, "#notin |#it{#eta}| < 0.9");
        tmpHistPointer->GetZaxis()->SetBinLabel(1, "#it{p}_{T} #in TT_{Sig}");
        tmpHistPointer->GetZaxis()->SetBinLabel(2, "#it{p}_{T} #notin TT_{Sig}");
      }

      // Reference TT
      for (const auto& eaAxis : arrAxisSpecScaledEA) {
        spectra.add(Form("hScaledMult%s_PtSmearingTTRef", eaAxis.label),
                    Form("#it{p}_{T} smearing of TT_{Ref} vs %s", eaAxis.label),
                    kTH3F, {{eaAxis.axis}, {relPtSmearTT}, {partPtTTRef}}, hist.sumw2);

        spectra.add(Form("hScaledMult%s_PhiSmearingTTRef", eaAxis.label),
                    Form("#it{#varphi} smearing of TT_{Ref} vs %s", eaAxis.label),
                    kTH3F, {{eaAxis.axis}, {smearPhi}, {partPtTTRef}}, hist.sumw2);

        spectra.add(Form("hScaledMult%s_EtaSmearingTTRef", eaAxis.label),
                    Form("#it{#eta} smearing of TT_{Ref} vs %s", eaAxis.label),
                    kTH3F, {{eaAxis.axis}, {smearEta}, {partPtTTRef}}, hist.sumw2);
      }
    }

    // Tracking efficiency as a function of EA / Centrality
    if (doprocessTrackingEfficiency || doprocessTrackingEfficiencyWeighted) {
      for (const auto& eaAxis : arrConfigurableAxisEA) {
        // ------------------------------------------------------------------
        // Denominator: all generated particles passing phase-space cuts
        // ------------------------------------------------------------------
        spectra.add(Form("hScaledMult%s_AllGeneratedParticlesPt", eaAxis.label),
                    Form("Generated & selected particles; %s ; #it{p}_{T}^{part} (GeV/#it{c})", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, {hist.axisPtTrackEff, "#it{p}_{T}^{part}"}}, hist.sumw2);

        // ------------------------------------------------------------------
        // Track has an associated MC particle,
        // the particle belongs to the same MC collision,
        // and the particle passes the generated-particle selection.
        // ------------------------------------------------------------------
        spectra.add(Form("hScaledMult%s_ResponseMatrixTrackEff", eaAxis.label),
                    Form("Track eff.; %s; #it{p}_{T}^{rec}; #it{p}_{T}^{part}", eaAxis.label),
                    kTH3F, {{eaAxis.axis, eaAxis.axisName}, {hist.axisPtTrackEff, "#it{p}_{T}^{rec}"}, {hist.axisPtTrackEff, "#it{p}_{T}^{part}"}}, hist.sumw2);

        // ------------------------------------------------------------------
        // Fake reconstructed tracks

        // Case 1: no associated MC particle
        spectra.add(Form("hScaledMult%s_NoMcParticle", eaAxis.label),
                    Form("Tracks without associated MC particle; %s; #it{p}_{T}^{rec} (GeV/#it{c})", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, {hist.axisPtTrackEff, "#it{p}_{T}^{rec}"}}, hist.sumw2);

        // Case 2: MC particle exists, but belongs to another MC collision
        spectra.add(Form("hScaledMult%s_MismatchedMcCollisionTracks", eaAxis.label),
                    Form("Tracks matched to particle from different MC collision; %s; #it{p}_{T}^{rec} (GeV/#it{c})", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, {hist.axisPtTrackEff, "#it{p}_{T}^{rec}"}}, hist.sumw2);

        // Case 3: same MC collision, but particle fails phase-space cuts
        spectra.add(Form("hScaledMult%s_MatchedToRejectedTracks", eaAxis.label),
                    Form("Tracks matched to rejected particle; %s; #it{p}_{T}^{rec} (GeV/#it{c})", eaAxis.label),
                    kTH2F, {{eaAxis.axis, eaAxis.axisName}, {hist.axisPtTrackEff, "#it{p}_{T}^{rec} (GeV/#it{c})"}}, hist.sumw2);
      }
    }

    // ITS-TPC matching efficiency
    if (doprocessITSTPCMatching) {
      spectra.add("hTPCITSMatchingData",
                  "TPC-ITS matching in data",
                  kTHnSparseF, {{hist.multFT0MThresh, nameFT0Maxis}, dcaXY, dcaZ, {cfgITSTPCMatchingEff.axisPtITSTPCMatching, "#it{p}_{T} (GeV/#it{c})"}, matchingCategoryTPCITS, primaryFlag}, hist.sumw2);

      spectra.add("hITSTPCMatchingData",
                  "ITS-TPC matching in data",
                  kTHnSparseF, {{hist.multFT0MThresh, nameFT0Maxis}, dcaXY, dcaZ, {cfgITSTPCMatchingEff.axisPtITSTPCMatching, "#it{p}_{T} (GeV/#it{c})"}, matchingCategoryITSTPC, primaryFlag}, hist.sumw2);
    }

    if (doprocessITSTPCMatchingMC || doprocessITSTPCMatchingMCWeighted) {
      AxisSpec origin{3, -0.5, 2.5, "Origin: 0 = primary, 1 = decay secondary, 2 = other secondary"};

      spectra.add("hTPCITSMatchingMC",
                  "TPC-ITS matching in MC",
                  kTHnSparseF, {{hist.multFT0MThresh, nameFT0Maxis}, dcaXY, dcaZ, {cfgITSTPCMatchingEff.axisPtITSTPCMatching, "#it{p}_{T} (GeV/#it{c})"}, matchingCategoryTPCITS, primaryFlag, origin}, hist.sumw2);

      spectra.add("hITSTPCMatchingMC",
                  "ITS-TPC matching in MC",
                  kTHnSparseF, {{hist.multFT0MThresh, nameFT0Maxis}, dcaXY, dcaZ, {cfgITSTPCMatchingEff.axisPtITSTPCMatching, "#it{p}_{T} (GeV/#it{c})"}, matchingCategoryITSTPC, primaryFlag, origin}, hist.sumw2);
    }
  }

  //=============================================================================
  //  Recoil jet analysis
  //=============================================================================

  // Fill histograms with raw or MC det. level data
  template <typename JCollision, typename ChJets, typename JTracks>
  void fillHistograms(JCollision const& collision,
                      ChJets const& chJets,
                      JTracks const& tracks,
                      float weight = 1.)
  {
    // Get the configured scaled FT0M percentile boundaries
    const std::vector<double> rawFT0MEdges = hist.multFT0MThresh;

    const std::vector<double> ft0mEdges{
      rawFT0MEdges.begin() + 1,
      rawFT0MEdges.end()};

    bool bSigEv = false;
    std::vector<double> vPhiOfTT;
    double phiTT = 0.;
    int nTT = 0;
    const float addCountToTTRef = 0.5;
    const float addCountToTTSig = 1.5;

    const auto vertexZ = collision.posZ();
    const auto rho = collision.rho();

    const auto ft0Metrics = getFT0Metrics(collision, ft0a.mean, ft0c.mean);
    const auto scaledFT0C = ft0Metrics.scaledFT0C;
    const auto scaledFT0M = ft0Metrics.scaledFT0M;

    const auto centFT0C = collision.centFT0C();
    const auto centFT0M = collision.centFT0M();

    const auto dice = randGen->Rndm();
    if (dice < tt.fracSig) {
      bSigEv = true;
    }

    // EA distributions
    spectra.fill(HIST("hScaledFT0C"), scaledFT0C, weight);
    spectra.fill(HIST("hScaledFT0M"), scaledFT0M, weight);

    // Centrality distribution
    spectra.fill(HIST("hCentFT0C"), centFT0C, weight);
    spectra.fill(HIST("hCentFT0M"), centFT0M, weight);

    // Correlation: centrality vs FT0M*
    spectra.fill(HIST("hCentFT0C_FT0MStar"), centFT0C, scaledFT0M, weight);
    spectra.fill(HIST("hCentFT0M_FT0MStar"), centFT0M, scaledFT0M, weight);

    // Correlation: centrality FT0C vs scaled FT0C
    spectra.fill(HIST("hCentFT0C_ScaledFT0C"), centFT0C, scaledFT0C, weight);

    // Z vertex position vs EA / centrality
    spectra.fill(HIST("hScaledFT0C_vertexZ"), scaledFT0C, vertexZ, weight);
    spectra.fill(HIST("hScaledFT0M_vertexZ"), scaledFT0M, vertexZ, weight);

    spectra.fill(HIST("hCentFT0C_vertexZ"), centFT0C, vertexZ, weight);
    spectra.fill(HIST("hCentFT0M_vertexZ"), centFT0M, vertexZ, weight);

    // Rho vs EA / centrality
    spectra.fill(HIST("hScaledFT0C_Rho"), scaledFT0C, rho, weight);
    spectra.fill(HIST("hScaledFT0M_Rho"), scaledFT0M, rho, weight);

    spectra.fill(HIST("hCentFT0C_Rho"), centFT0C, rho, weight);
    spectra.fill(HIST("hCentFT0M_Rho"), centFT0M, rho, weight);

    for (const auto& track : tracks) {
      spectra.fill(HIST("hTrackSelectionCount"), 0.5);

      if (skipTrack(track)) {
        continue;
      }

      const float trackPt = track.pt();
      const float trackPhi = track.phi();
      const float trackEta = track.eta();

      spectra.fill(HIST("hTrackSelectionCount"), 1.5);
      spectra.fill(HIST("hScaledFT0CTrackPtEtaPhi"), scaledFT0C, trackPt, trackEta, trackPhi, weight);
      spectra.fill(HIST("hScaledFT0MTrackPtEtaPhi"), scaledFT0M, trackPt, trackEta, trackPhi, weight);

      spectra.fill(HIST("hCentFT0CTrackPtEtaPhi"), centFT0C, trackPt, trackEta, trackPhi, weight);
      spectra.fill(HIST("hCentFT0MTrackPtEtaPhi"), centFT0M, trackPt, trackEta, trackPhi, weight);

      // Search for TT candidate
      const auto ptTTsigMin = tt.sigPtRange->at(0);
      const auto ptTTsigMax = tt.sigPtRange->at(1);
      if (bSigEv && (trackPt > ptTTsigMin && trackPt < ptTTsigMax)) {
        vPhiOfTT.push_back(trackPhi);
        spectra.fill(HIST("hTTSig_pT"), trackPt, weight);
        ++nTT;
      }

      const auto ptTTrefMin = tt.refPtRange->at(0);
      const auto ptTTrefMax = tt.refPtRange->at(1);
      if (!bSigEv && (trackPt > ptTTrefMin && trackPt < ptTTrefMax)) {
        vPhiOfTT.push_back(trackPhi);
        ++nTT;
      }
    }

    if (nTT > 0) { // at least 1 TT

      phiTT = getPhiTT(vPhiOfTT);

      const auto phiMin = tt.phiRestr->at(0);
      const auto phiMax = tt.phiRestr->at(1);

      if (bSigEv) {
        // EA
        spectra.fill(HIST("hScaledFT0C_Ntrig"), scaledFT0C, addCountToTTSig, weight);
        spectra.fill(HIST("hScaledFT0M_Ntrig"), scaledFT0M, addCountToTTSig, weight);

        if (phiTT > phiMin && phiTT < phiMax) {
          spectra.fill(HIST("hScaledFT0C_Ntrig_RestrictedPhi"), scaledFT0C, addCountToTTSig, weight);
          spectra.fill(HIST("hScaledFT0M_Ntrig_RestrictedPhi"), scaledFT0M, addCountToTTSig, weight);
        }

        spectra.fill(HIST("hScaledFT0C_TTSig_per_event"), scaledFT0C, nTT, weight);
        spectra.fill(HIST("hScaledFT0M_TTSig_per_event"), scaledFT0M, nTT, weight);

        spectra.fill(HIST("hScaledFT0C_TTSig"), scaledFT0C, weight);
        spectra.fill(HIST("hScaledFT0M_TTSig"), scaledFT0M, weight);

        spectra.fill(HIST("hScaledFT0C_Rho_TTSig"), scaledFT0C, rho, weight);
        spectra.fill(HIST("hScaledFT0M_Rho_TTSig"), scaledFT0M, rho, weight);

        //_____________________________________________________
        // Centrality
        spectra.fill(HIST("hCentFT0C_Ntrig"), centFT0C, addCountToTTSig, weight);
        spectra.fill(HIST("hCentFT0M_Ntrig"), centFT0M, addCountToTTSig, weight);

        spectra.fill(HIST("hCentFT0C_TTSig"), centFT0C, weight);
        spectra.fill(HIST("hCentFT0M_TTSig"), centFT0M, weight);

        spectra.fill(HIST("hCentFT0C_Rho_TTSig"), centFT0C, rho, weight);
        spectra.fill(HIST("hCentFT0M_Rho_TTSig"), centFT0M, rho, weight);

      } else {
        spectra.fill(HIST("hScaledFT0C_Ntrig"), scaledFT0C, addCountToTTRef, weight);
        spectra.fill(HIST("hScaledFT0M_Ntrig"), scaledFT0M, addCountToTTRef, weight);

        if (phiTT > phiMin && phiTT < phiMax) {
          spectra.fill(HIST("hScaledFT0C_Ntrig_RestrictedPhi"), scaledFT0C, addCountToTTRef, weight);
          spectra.fill(HIST("hScaledFT0M_Ntrig_RestrictedPhi"), scaledFT0M, addCountToTTRef, weight);
        }

        spectra.fill(HIST("hScaledFT0C_TTRef_per_event"), scaledFT0C, nTT, weight);
        spectra.fill(HIST("hScaledFT0M_TTRef_per_event"), scaledFT0M, nTT, weight);

        spectra.fill(HIST("hScaledFT0C_TTRef"), scaledFT0C, weight);
        spectra.fill(HIST("hScaledFT0M_TTRef"), scaledFT0M, weight);

        spectra.fill(HIST("hScaledFT0C_Rho_TTRef"), scaledFT0C, rho, weight);
        spectra.fill(HIST("hScaledFT0M_Rho_TTRef"), scaledFT0M, rho, weight);

        //_____________________________________________________
        // Centrality
        spectra.fill(HIST("hCentFT0C_Ntrig"), centFT0C, addCountToTTRef, weight);
        spectra.fill(HIST("hCentFT0M_Ntrig"), centFT0M, addCountToTTRef, weight);

        spectra.fill(HIST("hCentFT0C_TTRef"), centFT0C, weight);
        spectra.fill(HIST("hCentFT0M_TTRef"), centFT0M, weight);

        spectra.fill(HIST("hCentFT0C_Rho_TTRef"), centFT0C, rho, weight);
        spectra.fill(HIST("hCentFT0M_Rho_TTRef"), centFT0M, rho, weight);

        //_____________________________________________________
        // Fill EA-dependent rho spectra in events with TTRef with corresponding rho shift
        for (const auto& ea : eaRhoShifts) {

          if (!isInEAInterval(scaledFT0M, ft0mEdges, ea.interval)) {
            continue;
          }

          const float rhoRefShifted = rho + ea.rhoShift;

          switch (ea.interval) {
            case kMB:
              spectra.fill(HIST("hEA_MB_RhoShifted_TTRef"), rhoRefShifted, weight);
              break;

            case kEA0_20:
              spectra.fill(HIST("hEA_Perc_0_20_RhoShifted_TTRef"), rhoRefShifted, weight);
              break;

            case kEA0_10:
              spectra.fill(HIST("hEA_Perc_0_10_RhoShifted_TTRef"), rhoRefShifted, weight);
              break;

            case kEA20_40:
              spectra.fill(HIST("hEA_Perc_20_40_RhoShifted_TTRef"), rhoRefShifted, weight);
              break;

            case kEA60_80:
              spectra.fill(HIST("hEA_Perc_60_80_RhoShifted_TTRef"), rhoRefShifted, weight);
              break;

            case kEA50_100:
              spectra.fill(HIST("hEA_Perc_50_100_RhoShifted_TTRef"), rhoRefShifted, weight);
              break;

            case kEA80_100:
              spectra.fill(HIST("hEA_Perc_80_100_RhoShifted_TTRef"), rhoRefShifted, weight);
              break;
          }
        }
      }
    }

    for (const auto& chJet : chJets) {
      // skip jets which have a constituent with pT above specified cut
      if (isJetWithHighPtConstituent<JTracks>(chJet)) {
        continue;
      }

      const auto jetPt = chJet.pt();
      const auto jetArea = chJet.area();
      const auto jetPtCorr = jetPt - rho * jetArea;

      spectra.fill(HIST("hJetPtEtaPhiRhoArea"), jetPt, chJet.eta(), chJet.phi(), rho, jetArea, weight);

      if (nTT > 0) {
        const auto phiMin = tt.phiRestr->at(0);
        const auto phiMax = tt.phiRestr->at(1);

        auto [dphi, bRecoilJet] = isRecoilJet(chJet, phiTT);

        if (bSigEv) {

          spectra.fill(HIST("hJetArea_JetPt_Rho_TTSig"), jetArea, jetPt, rho, weight);

          // EA dependence
          spectra.fill(HIST("hScaledFT0C_DPhi_JetPt_Corr_TTSig"), scaledFT0C, dphi, jetPtCorr, weight);
          spectra.fill(HIST("hScaledFT0M_DPhi_JetPt_Corr_TTSig"), scaledFT0M, dphi, jetPtCorr, weight);
          spectra.fill(HIST("hScaledFT0C_DPhi_JetPt_TTSig"), scaledFT0C, dphi, jetPt, weight);
          spectra.fill(HIST("hScaledFT0M_DPhi_JetPt_TTSig"), scaledFT0M, dphi, jetPt, weight);

          if (phiTT > phiMin && phiTT < phiMax) {
            spectra.fill(HIST("hScaledFT0C_DPhi_JetPt_Corr_TTSig_RestrictedPhi"), scaledFT0C, dphi, jetPtCorr, weight);
            spectra.fill(HIST("hScaledFT0M_DPhi_JetPt_Corr_TTSig_RestrictedPhi"), scaledFT0M, dphi, jetPtCorr, weight);
          }

          // Centrality dependence
          spectra.fill(HIST("hCentFT0C_DPhi_JetPt_Corr_TTSig"), centFT0C, dphi, jetPtCorr, weight);
          spectra.fill(HIST("hCentFT0M_DPhi_JetPt_Corr_TTSig"), centFT0M, dphi, jetPtCorr, weight);

          if (bRecoilJet) {

            // EA dependence
            spectra.fill(HIST("hScaledFT0C_Recoil_JetPt_Corr_TTSig"), scaledFT0C, jetPtCorr, weight);
            spectra.fill(HIST("hScaledFT0M_Recoil_JetPt_Corr_TTSig"), scaledFT0M, jetPtCorr, weight);
            spectra.fill(HIST("hScaledFT0C_Recoil_JetPt_TTSig"), scaledFT0C, jetPt, weight);
            spectra.fill(HIST("hScaledFT0M_Recoil_JetPt_TTSig"), scaledFT0M, jetPt, weight);

            // Centrality dependence
            spectra.fill(HIST("hCentFT0C_Recoil_JetPt_Corr_TTSig"), centFT0C, jetPtCorr, weight);
            spectra.fill(HIST("hCentFT0M_Recoil_JetPt_Corr_TTSig"), centFT0M, jetPtCorr, weight);

            if (phiTT > phiMin && phiTT < phiMax) {
              spectra.fill(HIST("hScaledFT0C_Recoil_JetPt_Corr_TTSig_RestrictedPhi"), scaledFT0C, jetPtCorr, weight);
              spectra.fill(HIST("hScaledFT0M_Recoil_JetPt_Corr_TTSig_RestrictedPhi"), scaledFT0M, jetPtCorr, weight);
            }
          }
        } else {

          spectra.fill(HIST("hJetArea_JetPt_Rho_TTRef"), jetArea, jetPt, rho, weight);

          // EA dependence
          spectra.fill(HIST("hScaledFT0C_DPhi_JetPt_Corr_TTRef"), scaledFT0C, dphi, jetPtCorr, weight);
          spectra.fill(HIST("hScaledFT0M_DPhi_JetPt_Corr_TTRef"), scaledFT0M, dphi, jetPtCorr, weight);
          spectra.fill(HIST("hScaledFT0C_DPhi_JetPt_TTRef"), scaledFT0C, dphi, jetPt, weight);
          spectra.fill(HIST("hScaledFT0M_DPhi_JetPt_TTRef"), scaledFT0M, dphi, jetPt, weight);

          if (phiTT > phiMin && phiTT < phiMax) {
            spectra.fill(HIST("hScaledFT0C_DPhi_JetPt_Corr_TTRef_RestrictedPhi"), scaledFT0C, dphi, jetPtCorr, weight);
            spectra.fill(HIST("hScaledFT0M_DPhi_JetPt_Corr_TTRef_RestrictedPhi"), scaledFT0M, dphi, jetPtCorr, weight);
          }

          // Centrality dependence
          spectra.fill(HIST("hCentFT0C_DPhi_JetPt_Corr_TTRef"), centFT0C, dphi, jetPtCorr, weight);
          spectra.fill(HIST("hCentFT0M_DPhi_JetPt_Corr_TTRef"), centFT0M, dphi, jetPtCorr, weight);

          if (bRecoilJet) {

            // Fill EA-dependent TTRef recoil spectra using the corresponding rho shift
            for (const auto& ea : eaRhoShifts) {

              if (!isInEAInterval(scaledFT0M, ft0mEdges, ea.interval)) {
                continue;
              }

              const float rhoRefShifted = rho + ea.rhoShift;
              const float jetPtCorrShifted = jetPt - rhoRefShifted * jetArea;

              switch (ea.interval) {
                case kMB:
                  spectra.fill(HIST("hEA_MB_Recoil_JetPt_Corr_RhoShifted_TTRef"), jetPtCorrShifted, weight);
                  break;

                case kEA0_20:
                  spectra.fill(HIST("hEA_Perc_0_20_Recoil_JetPt_Corr_RhoShifted_TTRef"), jetPtCorrShifted, weight);
                  break;

                case kEA0_10:
                  spectra.fill(HIST("hEA_Perc_0_10_Recoil_JetPt_Corr_RhoShifted_TTRef"), jetPtCorrShifted, weight);
                  break;

                case kEA20_40:
                  spectra.fill(HIST("hEA_Perc_20_40_Recoil_JetPt_Corr_RhoShifted_TTRef"), jetPtCorrShifted, weight);
                  break;

                case kEA60_80:
                  spectra.fill(HIST("hEA_Perc_60_80_Recoil_JetPt_Corr_RhoShifted_TTRef"), jetPtCorrShifted, weight);
                  break;

                case kEA50_100:
                  spectra.fill(HIST("hEA_Perc_50_100_Recoil_JetPt_Corr_RhoShifted_TTRef"), jetPtCorrShifted, weight);
                  break;

                case kEA80_100:
                  spectra.fill(HIST("hEA_Perc_80_100_Recoil_JetPt_Corr_RhoShifted_TTRef"), jetPtCorrShifted, weight);
                  break;
              }
            }

            // EA dependence
            spectra.fill(HIST("hScaledFT0C_Recoil_JetPt_Corr_TTRef"), scaledFT0C, jetPtCorr, weight);
            spectra.fill(HIST("hScaledFT0M_Recoil_JetPt_Corr_TTRef"), scaledFT0M, jetPtCorr, weight);
            spectra.fill(HIST("hScaledFT0C_Recoil_JetPt_TTRef"), scaledFT0C, jetPt, weight);
            spectra.fill(HIST("hScaledFT0M_Recoil_JetPt_TTRef"), scaledFT0M, jetPt, weight);

            // Centrality dependence
            spectra.fill(HIST("hCentFT0C_Recoil_JetPt_Corr_TTRef"), centFT0C, jetPtCorr, weight);
            spectra.fill(HIST("hCentFT0M_Recoil_JetPt_Corr_TTRef"), centFT0M, jetPtCorr, weight);

            if (phiTT > phiMin && phiTT < phiMax) {
              spectra.fill(HIST("hScaledFT0C_Recoil_JetPt_Corr_TTRef_RestrictedPhi"), scaledFT0C, jetPtCorr, weight);
              spectra.fill(HIST("hScaledFT0M_Recoil_JetPt_Corr_TTRef_RestrictedPhi"), scaledFT0M, jetPtCorr, weight);
            }
          }
        }
      }
    }
  }

  template <typename JCollision, typename ChJets, typename JParticles>
  void fillHistogramsMCPartLevel(JCollision const& collision,
                                 ChJets const& chJets,
                                 JParticles const& particles,
                                 float weight = 1.)
  {
    bool bSigEv = false;
    std::vector<double> vPhiOfTT;
    double phiTT = 0.;
    int nTT = 0;
    const float addCountToTTRef = 0.5;
    const float addCountToTTSig = 1.5;

    const auto vertexZ = collision.posZ();
    const auto rho = collision.rho();

    const auto ft0Metrics = getFT0Metrics(collision, ft0a.meanPartLevel, ft0c.meanPartLevel);
    const auto scaledFT0C = ft0Metrics.scaledFT0C;
    const auto scaledFT0M = ft0Metrics.scaledFT0M;

    const auto centFT0C = collision.centFT0C();
    const auto centFT0M = collision.centFT0M();

    const auto dice = randGen->Rndm();
    if (dice < tt.fracSig) {
      bSigEv = true;
    }

    // EA distributions
    spectra.fill(HIST("hScaledFT0C_Part"), scaledFT0C, weight);
    spectra.fill(HIST("hScaledFT0M_Part"), scaledFT0M, weight);

    // Centrality distribution
    spectra.fill(HIST("hCentFT0C_Part"), centFT0C, weight);
    spectra.fill(HIST("hCentFT0M_Part"), centFT0M, weight);

    // Z vertex position vs EA / centrality
    spectra.fill(HIST("hScaledFT0C_vertexZ_Part"), scaledFT0C, vertexZ, weight);
    spectra.fill(HIST("hScaledFT0M_vertexZ_Part"), scaledFT0M, vertexZ, weight);

    spectra.fill(HIST("hCentFT0C_vertexZ_Part"), centFT0C, vertexZ, weight);
    spectra.fill(HIST("hCentFT0M_vertexZ_Part"), centFT0M, vertexZ, weight);

    // Rho vs EA / centrality
    spectra.fill(HIST("hScaledFT0C_Rho_Part"), scaledFT0C, rho, weight);
    spectra.fill(HIST("hScaledFT0M_Rho_Part"), scaledFT0M, rho, weight);

    for (const auto& particle : particles) {
      if (skipParticle(particle)) {
        continue;
      }

      const auto particlePt = particle.pt();
      const auto particlePhi = particle.phi();
      const auto particleEta = particle.eta();

      spectra.fill(HIST("hScaledFT0CTrackPtEtaPhi_Part"), scaledFT0C, particlePt, particleEta, particlePhi, weight);
      spectra.fill(HIST("hScaledFT0MTrackPtEtaPhi_Part"), scaledFT0M, particlePt, particleEta, particlePhi, weight);

      spectra.fill(HIST("hCentFT0CTrackPtEtaPhi_Part"), centFT0C, particlePt, particleEta, particlePhi, weight);
      spectra.fill(HIST("hCentFT0MTrackPtEtaPhi_Part"), centFT0M, particlePt, particleEta, particlePhi, weight);

      // Search for TT candidate
      const auto ptTTsigMin = tt.sigPtRange->at(0);
      const auto ptTTsigMax = tt.sigPtRange->at(1);
      if (bSigEv && (particlePt > ptTTsigMin && particlePt < ptTTsigMax)) {
        vPhiOfTT.push_back(particlePhi);
        ++nTT;
      }

      const auto ptTTrefMin = tt.refPtRange->at(0);
      const auto ptTTrefMax = tt.refPtRange->at(1);
      if (!bSigEv && (particlePt > ptTTrefMin && particlePt < ptTTrefMax)) {
        vPhiOfTT.push_back(particlePhi);
        ++nTT;
      }
    }

    if (nTT > 0) {

      phiTT = getPhiTT(vPhiOfTT);

      const auto phiMin = tt.phiRestr->at(0);
      const auto phiMax = tt.phiRestr->at(1);

      if (bSigEv) {

        // EA
        spectra.fill(HIST("hScaledFT0C_Ntrig_Part"), scaledFT0C, addCountToTTSig, weight);
        spectra.fill(HIST("hScaledFT0M_Ntrig_Part"), scaledFT0M, addCountToTTSig, weight);

        if (phiTT > phiMin && phiTT < phiMax) {
          spectra.fill(HIST("hScaledFT0C_Ntrig_RestrictedPhi_Part"), scaledFT0C, addCountToTTSig, weight);
          spectra.fill(HIST("hScaledFT0M_Ntrig_RestrictedPhi_Part"), scaledFT0M, addCountToTTSig, weight);
        }

        spectra.fill(HIST("hScaledFT0C_TTSig_per_event_Part"), scaledFT0C, nTT, weight);
        spectra.fill(HIST("hScaledFT0M_TTSig_per_event_Part"), scaledFT0M, nTT, weight);

        spectra.fill(HIST("hScaledFT0C_TTSig_Part"), scaledFT0C, weight);
        spectra.fill(HIST("hScaledFT0M_TTSig_Part"), scaledFT0M, weight);

        spectra.fill(HIST("hScaledFT0C_Rho_TTSig_Part"), scaledFT0C, rho, weight);
        spectra.fill(HIST("hScaledFT0M_Rho_TTSig_Part"), scaledFT0M, rho, weight);

        //_____________________________________________________
        // Centrality
        spectra.fill(HIST("hCentFT0C_Ntrig_Part"), centFT0C, addCountToTTSig, weight);
        spectra.fill(HIST("hCentFT0M_Ntrig_Part"), centFT0M, addCountToTTSig, weight);

        spectra.fill(HIST("hCentFT0C_TTSig_Part"), centFT0C, weight);
        spectra.fill(HIST("hCentFT0M_TTSig_Part"), centFT0M, weight);

        spectra.fill(HIST("hCentFT0C_Rho_TTSig_Part"), centFT0C, rho, weight);
        spectra.fill(HIST("hCentFT0M_Rho_TTSig_Part"), centFT0M, rho, weight);

      } else {
        spectra.fill(HIST("hScaledFT0C_Ntrig_Part"), scaledFT0C, addCountToTTRef, weight);
        spectra.fill(HIST("hScaledFT0M_Ntrig_Part"), scaledFT0M, addCountToTTRef, weight);

        if (phiTT > phiMin && phiTT < phiMax) {
          spectra.fill(HIST("hScaledFT0C_Ntrig_RestrictedPhi_Part"), scaledFT0C, addCountToTTRef, weight);
          spectra.fill(HIST("hScaledFT0M_Ntrig_RestrictedPhi_Part"), scaledFT0M, addCountToTTRef, weight);
        }

        spectra.fill(HIST("hScaledFT0C_TTRef_per_event_Part"), scaledFT0C, nTT, weight);
        spectra.fill(HIST("hScaledFT0M_TTRef_per_event_Part"), scaledFT0M, nTT, weight);

        spectra.fill(HIST("hScaledFT0C_TTRef_Part"), scaledFT0C, weight);
        spectra.fill(HIST("hScaledFT0M_TTRef_Part"), scaledFT0M, weight);

        spectra.fill(HIST("hScaledFT0C_Rho_TTRef_Part"), scaledFT0C, rho, weight);
        spectra.fill(HIST("hScaledFT0M_Rho_TTRef_Part"), scaledFT0M, rho, weight);

        //_____________________________________________________
        // Centrality
        spectra.fill(HIST("hCentFT0C_Ntrig_Part"), centFT0C, addCountToTTRef, weight);
        spectra.fill(HIST("hCentFT0M_Ntrig_Part"), centFT0M, addCountToTTRef, weight);

        spectra.fill(HIST("hCentFT0C_TTRef_Part"), centFT0C, weight);
        spectra.fill(HIST("hCentFT0M_TTRef_Part"), centFT0M, weight);

        spectra.fill(HIST("hCentFT0C_Rho_TTRef_Part"), centFT0C, rho, weight);
        spectra.fill(HIST("hCentFT0M_Rho_TTRef_Part"), centFT0M, rho, weight);

        //_____________________________________________________
        // Fill EA-dependent rho spectra in events with TTRef with corresponding rho shift
        const float rhoRefShifted = rho + cfgRhoShift.mbPart.value;
        spectra.fill(HIST("hEA_MB_RhoShifted_TTRef_Part"), rhoRefShifted, weight);
      }
    }

    for (const auto& chJet : chJets) {
      const auto jetPt = chJet.pt();
      const auto jetArea = chJet.area();
      const auto jetPtCorr = jetPt - rho * jetArea;

      spectra.fill(HIST("hJetPtEtaPhiRhoArea_Part"), jetPt, chJet.eta(), chJet.phi(), rho, jetArea, weight);

      if (nTT > 0) {
        const auto phiMin = tt.phiRestr->at(0);
        const auto phiMax = tt.phiRestr->at(1);

        auto [dphi, bRecoilJet] = isRecoilJet(chJet, phiTT);

        if (bSigEv) {

          spectra.fill(HIST("hJetArea_JetPt_Rho_TTSig_Part"), jetArea, jetPt, rho, weight);

          // EA dependence
          spectra.fill(HIST("hScaledFT0C_DPhi_JetPt_Corr_TTSig_Part"), scaledFT0C, dphi, jetPtCorr, weight);
          spectra.fill(HIST("hScaledFT0M_DPhi_JetPt_Corr_TTSig_Part"), scaledFT0M, dphi, jetPtCorr, weight);
          spectra.fill(HIST("hScaledFT0C_DPhi_JetPt_TTSig_Part"), scaledFT0C, dphi, jetPt, weight);
          spectra.fill(HIST("hScaledFT0M_DPhi_JetPt_TTSig_Part"), scaledFT0M, dphi, jetPt, weight);

          if (phiTT > phiMin && phiTT < phiMax) {
            spectra.fill(HIST("hScaledFT0C_DPhi_JetPt_Corr_TTSig_RestrictedPhi_Part"), scaledFT0C, dphi, jetPtCorr, weight);
            spectra.fill(HIST("hScaledFT0M_DPhi_JetPt_Corr_TTSig_RestrictedPhi_Part"), scaledFT0M, dphi, jetPtCorr, weight);
          }

          // Centrality dependence
          spectra.fill(HIST("hCentFT0C_DPhi_JetPt_Corr_TTSig_Part"), centFT0C, dphi, jetPtCorr, weight);
          spectra.fill(HIST("hCentFT0M_DPhi_JetPt_Corr_TTSig_Part"), centFT0M, dphi, jetPtCorr, weight);

          if (bRecoilJet) {

            // EA dependence
            spectra.fill(HIST("hScaledFT0C_Recoil_JetPt_Corr_TTSig_Part"), scaledFT0C, jetPtCorr, weight);
            spectra.fill(HIST("hScaledFT0M_Recoil_JetPt_Corr_TTSig_Part"), scaledFT0M, jetPtCorr, weight);
            spectra.fill(HIST("hScaledFT0C_Recoil_JetPt_TTSig_Part"), scaledFT0C, jetPt, weight);
            spectra.fill(HIST("hScaledFT0M_Recoil_JetPt_TTSig_Part"), scaledFT0M, jetPt, weight);

            // Centrality dependence
            spectra.fill(HIST("hCentFT0C_Recoil_JetPt_Corr_TTSig_Part"), centFT0C, jetPtCorr, weight);
            spectra.fill(HIST("hCentFT0M_Recoil_JetPt_Corr_TTSig_Part"), centFT0M, jetPtCorr, weight);

            if (phiTT > phiMin && phiTT < phiMax) {
              spectra.fill(HIST("hScaledFT0C_Recoil_JetPt_Corr_TTSig_RestrictedPhi_Part"), scaledFT0C, jetPtCorr, weight);
              spectra.fill(HIST("hScaledFT0M_Recoil_JetPt_Corr_TTSig_RestrictedPhi_Part"), scaledFT0M, jetPtCorr, weight);
            }
          }
        } else {

          spectra.fill(HIST("hJetArea_JetPt_Rho_TTRef_Part"), jetArea, jetPt, rho, weight);

          // EA dependence
          spectra.fill(HIST("hScaledFT0C_DPhi_JetPt_Corr_TTRef_Part"), scaledFT0C, dphi, jetPtCorr, weight);
          spectra.fill(HIST("hScaledFT0M_DPhi_JetPt_Corr_TTRef_Part"), scaledFT0M, dphi, jetPtCorr, weight);
          spectra.fill(HIST("hScaledFT0C_DPhi_JetPt_TTRef_Part"), scaledFT0C, dphi, jetPt, weight);
          spectra.fill(HIST("hScaledFT0M_DPhi_JetPt_TTRef_Part"), scaledFT0M, dphi, jetPt, weight);

          if (phiTT > phiMin && phiTT < phiMax) {
            spectra.fill(HIST("hScaledFT0C_DPhi_JetPt_Corr_TTRef_RestrictedPhi_Part"), scaledFT0C, dphi, jetPtCorr, weight);
            spectra.fill(HIST("hScaledFT0M_DPhi_JetPt_Corr_TTRef_RestrictedPhi_Part"), scaledFT0M, dphi, jetPtCorr, weight);
          }

          // Centrality dependence
          spectra.fill(HIST("hCentFT0C_DPhi_JetPt_Corr_TTRef_Part"), centFT0C, dphi, jetPtCorr, weight);
          spectra.fill(HIST("hCentFT0M_DPhi_JetPt_Corr_TTRef_Part"), centFT0M, dphi, jetPtCorr, weight);

          if (bRecoilJet) {

            // Fill EA-dependent TTRef recoil spectra using the corresponding rho shift
            const float rhoRefShifted = rho + cfgRhoShift.mbPart.value;
            const float jetPtCorrShifted = jetPt - rhoRefShifted * jetArea;
            spectra.fill(HIST("hEA_MB_Recoil_JetPt_Corr_RhoShifted_TTRef_Part"), jetPtCorrShifted, weight);

            // EA dependence
            spectra.fill(HIST("hScaledFT0C_Recoil_JetPt_Corr_TTRef_Part"), scaledFT0C, jetPtCorr, weight);
            spectra.fill(HIST("hScaledFT0M_Recoil_JetPt_Corr_TTRef_Part"), scaledFT0M, jetPtCorr, weight);
            spectra.fill(HIST("hScaledFT0C_Recoil_JetPt_TTRef_Part"), scaledFT0C, jetPt, weight);
            spectra.fill(HIST("hScaledFT0M_Recoil_JetPt_TTRef_Part"), scaledFT0M, jetPt, weight);

            // Centrality dependence
            spectra.fill(HIST("hCentFT0C_Recoil_JetPt_Corr_TTRef_Part"), centFT0C, jetPtCorr, weight);
            spectra.fill(HIST("hCentFT0M_Recoil_JetPt_Corr_TTRef_Part"), centFT0M, jetPtCorr, weight);

            if (phiTT > phiMin && phiTT < phiMax) {
              spectra.fill(HIST("hScaledFT0C_Recoil_JetPt_Corr_TTRef_RestrictedPhi_Part"), scaledFT0C, jetPtCorr, weight);
              spectra.fill(HIST("hScaledFT0M_Recoil_JetPt_Corr_TTRef_RestrictedPhi_Part"), scaledFT0M, jetPtCorr, weight);
            }
          }
        }
      }
    }
  }

  //=============================================================================
  // Construction of response matrix
  //=============================================================================
  template <typename JCollision, typename JTracks, typename ChJetsPart, typename ChJetsDet>
  void fillMatchedGeoHistograms(JCollision const& collision,
                                ChJetsPart const& chJetsPart,
                                ChJetsDet const& chJetsDet,
                                JTracks const& tracks,
                                const float partLevelCollRho,
                                float weight = 1.)
  {

    //====================================================================================
    // Event properties
    const auto ft0Metrics = getFT0Metrics(collision, ft0a.mean, ft0c.mean);
    const auto scaledFT0C = ft0Metrics.scaledFT0C;
    const auto scaledFT0M = ft0Metrics.scaledFT0M;

    const auto centFT0C = collision.centFT0C();
    const auto centFT0M = collision.centFT0M();

    const auto detLevelCollRho = collision.rho();

    //====================================================================================
    // Trigger-track information
    std::vector<double> vPhiOfTT = getPhiOfAllTTsigCandidates(tracks);
    double phiTTSig = 0.0;
    const bool bIsThereTTSig = !vPhiOfTT.empty();

    if (bIsThereTTSig) {
      phiTTSig = getPhiTT(vPhiOfTT);
    }

    //====================================================================================
    // Particle-level jets
    for (const auto& chJetPart : chJetsPart) {
      const auto partJetPt = chJetPart.pt();
      const auto partJetPtCorr = partJetPt - partLevelCollRho * chJetPart.area();
      const bool bIsPartJetRecoil = bIsThereTTSig && get<1>(isRecoilJet(chJetPart, phiTTSig));

      //==================================================================================
      // All particle-level inclusive jets
      spectra.fill(HIST("hPartLevelInclusiveJetsPt"), partJetPt, weight);
      spectra.fill(HIST("hScaledFT0C_PartLevelInclusiveJetsPtCorr"), scaledFT0C, partJetPtCorr, weight);
      spectra.fill(HIST("hScaledFT0M_PartLevelInclusiveJetsPtCorr"), scaledFT0M, partJetPtCorr, weight);
      spectra.fill(HIST("hCentFT0C_PartLevelInclusiveJetsPtCorr"), centFT0C, partJetPtCorr, weight);
      spectra.fill(HIST("hCentFT0M_PartLevelInclusiveJetsPtCorr"), centFT0M, partJetPtCorr, weight);

      //==================================================================================
      // All particle-level recoil jets
      if (bIsPartJetRecoil) {
        spectra.fill(HIST("hPartLevelRecoilJetsPt"), partJetPt, weight);
        spectra.fill(HIST("hScaledFT0C_PartLevelRecoilJetsPtCorr"), scaledFT0C, partJetPtCorr, weight);
        spectra.fill(HIST("hScaledFT0M_PartLevelRecoilJetsPtCorr"), scaledFT0M, partJetPtCorr, weight);
        spectra.fill(HIST("hCentFT0C_PartLevelRecoilJetsPtCorr"), centFT0C, partJetPtCorr, weight);
        spectra.fill(HIST("hCentFT0M_PartLevelRecoilJetsPtCorr"), centFT0M, partJetPtCorr, weight);
      }

      bool hasAcceptedDetMatch = false;

      //==================================================================================
      // Matched detector-level jets
      if (chJetPart.has_matchedJetGeo()) {
        const auto& jetsDetMatched = chJetPart.template matchedJetGeo_as<ChJetsDet>();

        for (const auto& jetDetMatched : jetsDetMatched) {
          if (isJetWithHighPtConstituent<JTracks>(jetDetMatched)) {
            continue;
          }

          const auto detJetPt = jetDetMatched.pt();
          const auto detJetPtCorr = detJetPt - detLevelCollRho * jetDetMatched.area();
          const auto relJetSmearPt = (partJetPt - detJetPt) / partJetPt;
          const auto relJetSmearPtCorr = (partJetPtCorr - detJetPtCorr) / partJetPtCorr;
          const auto deltaPhi = RecoDecay::constrainAngle(chJetPart.phi() - jetDetMatched.phi(), -constants::math::PI);
          hasAcceptedDetMatch = true;

          //================================================================================
          // QA data
          spectra.fill(HIST("hNumberMatchedInclusiveDetJetsPerOnePartJet"), jetsDetMatched.size(), detJetPt, partJetPt, weight);

          //================================================================================
          // Inclusive response matrix
          spectra.fill(HIST("hResponseMatrixInclusiveJetsPt"), detJetPt, partJetPt, weight);
          spectra.fill(HIST("hScaledFT0C_ResponseMatrixInclusiveJetsPtCorr"), scaledFT0C, detJetPtCorr, partJetPtCorr, weight);
          spectra.fill(HIST("hScaledFT0M_ResponseMatrixInclusiveJetsPtCorr"), scaledFT0M, detJetPtCorr, partJetPtCorr, weight);
          spectra.fill(HIST("hCentFT0C_ResponseMatrixInclusiveJetsPtCorr"), centFT0C, detJetPtCorr, partJetPtCorr, weight);
          spectra.fill(HIST("hCentFT0M_ResponseMatrixInclusiveJetsPtCorr"), centFT0M, detJetPtCorr, partJetPtCorr, weight);

          //================================================================================
          // Inclusive JES and phi resolution
          spectra.fill(HIST("hInclusiveJESPtCorr"), relJetSmearPtCorr, partJetPtCorr, weight);
          spectra.fill(HIST("hScaledFT0C_InclusiveJESPt"), scaledFT0C, relJetSmearPt, partJetPt, weight);
          spectra.fill(HIST("hScaledFT0M_InclusiveJESPt"), scaledFT0M, relJetSmearPt, partJetPt, weight);
          spectra.fill(HIST("hCentFT0C_InclusiveJESPt"), centFT0C, relJetSmearPt, partJetPt, weight);
          spectra.fill(HIST("hCentFT0M_InclusiveJESPt"), centFT0M, relJetSmearPt, partJetPt, weight);

          spectra.fill(HIST("hScaledFT0C_InclusiveJESPhi"), scaledFT0C, deltaPhi, partJetPt, weight);
          spectra.fill(HIST("hScaledFT0M_InclusiveJESPhi"), scaledFT0M, deltaPhi, partJetPt, weight);
          spectra.fill(HIST("hCentFT0C_InclusiveJESPhi"), centFT0C, deltaPhi, partJetPt, weight);
          spectra.fill(HIST("hCentFT0M_InclusiveJESPhi"), centFT0M, deltaPhi, partJetPt, weight);

          //================================================================================
          // Recoil response, JES, phi resolution and QA data
          if (bIsPartJetRecoil) {
            spectra.fill(HIST("hResponseMatrixRecoilJetsPt"), detJetPt, partJetPt, weight);
            spectra.fill(HIST("hScaledFT0C_ResponseMatrixRecoilJetsPtCorr"), scaledFT0C, detJetPtCorr, partJetPtCorr, weight);
            spectra.fill(HIST("hScaledFT0M_ResponseMatrixRecoilJetsPtCorr"), scaledFT0M, detJetPtCorr, partJetPtCorr, weight);
            spectra.fill(HIST("hCentFT0C_ResponseMatrixRecoilJetsPtCorr"), centFT0C, detJetPtCorr, partJetPtCorr, weight);
            spectra.fill(HIST("hCentFT0M_ResponseMatrixRecoilJetsPtCorr"), centFT0M, detJetPtCorr, partJetPtCorr, weight);

            spectra.fill(HIST("hRecoilJESPtCorr"), relJetSmearPtCorr, partJetPtCorr, weight);
            spectra.fill(HIST("hScaledFT0C_RecoilJESPt"), scaledFT0C, relJetSmearPt, partJetPt, weight);
            spectra.fill(HIST("hScaledFT0M_RecoilJESPt"), scaledFT0M, relJetSmearPt, partJetPt, weight);
            spectra.fill(HIST("hCentFT0C_RecoilJESPt"), centFT0C, relJetSmearPt, partJetPt, weight);
            spectra.fill(HIST("hCentFT0M_RecoilJESPt"), centFT0M, relJetSmearPt, partJetPt, weight);

            spectra.fill(HIST("hScaledFT0C_RecoilJESPhi"), scaledFT0C, deltaPhi, partJetPt, weight);
            spectra.fill(HIST("hScaledFT0M_RecoilJESPhi"), scaledFT0M, deltaPhi, partJetPt, weight);
            spectra.fill(HIST("hCentFT0C_RecoilJESPhi"), centFT0C, deltaPhi, partJetPt, weight);
            spectra.fill(HIST("hCentFT0M_RecoilJESPhi"), centFT0M, deltaPhi, partJetPt, weight);

            spectra.fill(HIST("hNumberMatchedRecoilDetJetsPerOnePartJet"), jetsDetMatched.size(), detJetPt, partJetPt, weight);
          }
        }
      }

      //==================================================================================
      // Missed particle-level jets: no matched detector level jet
      if (!hasAcceptedDetMatch) {
        spectra.fill(HIST("hMissedInclusiveJetsPt"), partJetPt, weight);
        spectra.fill(HIST("hScaledFT0C_MissedInclusiveJetsPtCorr"), scaledFT0C, partJetPtCorr, weight);
        spectra.fill(HIST("hScaledFT0M_MissedInclusiveJetsPtCorr"), scaledFT0M, partJetPtCorr, weight);
        spectra.fill(HIST("hCentFT0C_MissedInclusiveJetsPtCorr"), centFT0C, partJetPtCorr, weight);
        spectra.fill(HIST("hCentFT0M_MissedInclusiveJetsPtCorr"), centFT0M, partJetPtCorr, weight);

        if (bIsPartJetRecoil) {
          spectra.fill(HIST("hMissedRecoilJetsPt"), partJetPt, weight);
          spectra.fill(HIST("hScaledFT0C_MissedRecoilJetsPtCorr"), scaledFT0C, partJetPtCorr, weight);
          spectra.fill(HIST("hScaledFT0M_MissedRecoilJetsPtCorr"), scaledFT0M, partJetPtCorr, weight);
          spectra.fill(HIST("hCentFT0C_MissedRecoilJetsPtCorr"), centFT0C, partJetPtCorr, weight);
          spectra.fill(HIST("hCentFT0M_MissedRecoilJetsPtCorr"), centFT0M, partJetPtCorr, weight);
        }
      }
    }

    //====================================================================================
    // Detector-level jets
    for (const auto& chJetDet : chJetsDet) {
      if (isJetWithHighPtConstituent<JTracks>(chJetDet)) {
        continue;
      }

      const auto detJetPt = chJetDet.pt();
      const auto detJetPtCorr = detJetPt - detLevelCollRho * chJetDet.area();

      const bool bIsJetRecoil = bIsThereTTSig && get<1>(isRecoilJet(chJetDet, phiTTSig));

      //==================================================================================
      // All detector-level inclusive jets
      spectra.fill(HIST("hDetLevelInclusiveJetsPt"), detJetPt, weight);
      spectra.fill(HIST("hScaledFT0C_DetLevelInclusiveJetsPtCorr"), scaledFT0C, detJetPtCorr, weight);
      spectra.fill(HIST("hScaledFT0M_DetLevelInclusiveJetsPtCorr"), scaledFT0M, detJetPtCorr, weight);
      spectra.fill(HIST("hCentFT0C_DetLevelInclusiveJetsPtCorr"), centFT0C, detJetPtCorr, weight);
      spectra.fill(HIST("hCentFT0M_DetLevelInclusiveJetsPtCorr"), centFT0M, detJetPtCorr, weight);

      //==================================================================================
      // All detector-level recoil jets
      if (bIsJetRecoil) {
        spectra.fill(HIST("hDetLevelRecoilJetsPt"), detJetPt, weight);
        spectra.fill(HIST("hScaledFT0C_DetLevelRecoilJetsPtCorr"), scaledFT0C, detJetPtCorr, weight);
        spectra.fill(HIST("hScaledFT0M_DetLevelRecoilJetsPtCorr"), scaledFT0M, detJetPtCorr, weight);
        spectra.fill(HIST("hCentFT0C_DetLevelRecoilJetsPtCorr"), centFT0C, detJetPtCorr, weight);
        spectra.fill(HIST("hCentFT0M_DetLevelRecoilJetsPtCorr"), centFT0M, detJetPtCorr, weight);
      }

      //==================================================================================
      // Fake detector-level jets: no matched particle level jet
      if (!chJetDet.has_matchedJetGeo()) {
        spectra.fill(HIST("hFakeInclusiveJetsPt"), detJetPt, weight);
        spectra.fill(HIST("hScaledFT0C_FakeInclusiveJetsPtCorr"), scaledFT0C, detJetPtCorr, weight);
        spectra.fill(HIST("hScaledFT0M_FakeInclusiveJetsPtCorr"), scaledFT0M, detJetPtCorr, weight);
        spectra.fill(HIST("hCentFT0C_FakeInclusiveJetsPtCorr"), centFT0C, detJetPtCorr, weight);
        spectra.fill(HIST("hCentFT0M_FakeInclusiveJetsPtCorr"), centFT0M, detJetPtCorr, weight);

        if (bIsJetRecoil) {
          spectra.fill(HIST("hFakeRecoilJetsPt"), detJetPt, weight);
          spectra.fill(HIST("hScaledFT0C_FakeRecoilJetsPtCorr"), scaledFT0C, detJetPtCorr, weight);
          spectra.fill(HIST("hScaledFT0M_FakeRecoilJetsPtCorr"), scaledFT0M, detJetPtCorr, weight);
          spectra.fill(HIST("hCentFT0C_FakeRecoilJetsPtCorr"), centFT0C, detJetPtCorr, weight);
          spectra.fill(HIST("hCentFT0M_FakeRecoilJetsPtCorr"), centFT0M, detJetPtCorr, weight);
        }
      }
    }
  }

  template <typename JCollision, typename JTracks, typename ChJetsPart, typename ChJetsDet>
  void fillMatchedGeoPtHistograms(JCollision const& collision,
                                  ChJetsPart const& chJetsPart,
                                  ChJetsDet const& chJetsDet,
                                  JTracks const& tracks,
                                  const float partLevelCollRho,
                                  float weight = 1.)
  {
    //====================================================================================
    // Event properties
    const auto ft0Metrics = getFT0Metrics(collision, ft0a.mean, ft0c.mean);
    const auto scaledFT0C = ft0Metrics.scaledFT0C;
    const auto scaledFT0M = ft0Metrics.scaledFT0M;

    const auto centFT0C = collision.centFT0C();
    const auto centFT0M = collision.centFT0M();

    const auto detLevelCollRho = collision.rho();

    //====================================================================================
    // Trigger-track information
    std::vector<double> vPhiOfTT = getPhiOfAllTTsigCandidates(tracks);
    double phiTTSig = 0.0;
    const bool bIsThereTTSig = !vPhiOfTT.empty();

    if (bIsThereTTSig) {
      phiTTSig = getPhiTT(vPhiOfTT);
    }

    //====================================================================================
    // Particle-level jets
    for (const auto& chJetPart : chJetsPart) {
      const auto partJetPt = chJetPart.pt();
      const auto partJetPtCorr = partJetPt - partLevelCollRho * chJetPart.area();
      const bool bIsPartJetRecoil = bIsThereTTSig && get<1>(isRecoilJet(chJetPart, phiTTSig));

      //==================================================================================
      // All particle-level inclusive jets
      spectra.fill(HIST("hPartLevelInclusiveJetsPt"), partJetPt, weight);
      spectra.fill(HIST("hScaledFT0C_PartLevelInclusiveJetsPtCorr"), scaledFT0C, partJetPtCorr, weight);
      spectra.fill(HIST("hScaledFT0M_PartLevelInclusiveJetsPtCorr"), scaledFT0M, partJetPtCorr, weight);
      spectra.fill(HIST("hCentFT0C_PartLevelInclusiveJetsPtCorr"), centFT0C, partJetPtCorr, weight);
      spectra.fill(HIST("hCentFT0M_PartLevelInclusiveJetsPtCorr"), centFT0M, partJetPtCorr, weight);

      //==================================================================================
      // All particle-level recoil jets
      if (bIsPartJetRecoil) {
        spectra.fill(HIST("hPartLevelRecoilJetsPt"), partJetPt, weight);
        spectra.fill(HIST("hScaledFT0C_PartLevelRecoilJetsPtCorr"), scaledFT0C, partJetPtCorr, weight);
        spectra.fill(HIST("hScaledFT0M_PartLevelRecoilJetsPtCorr"), scaledFT0M, partJetPtCorr, weight);
        spectra.fill(HIST("hCentFT0C_PartLevelRecoilJetsPtCorr"), centFT0C, partJetPtCorr, weight);
        spectra.fill(HIST("hCentFT0M_PartLevelRecoilJetsPtCorr"), centFT0M, partJetPtCorr, weight);
      }

      bool hasAcceptedDetMatch = false;

      //==================================================================================
      // Matched detector-level jets: geo + pT matching
      if (chJetPart.has_matchedJetGeo() && chJetPart.has_matchedJetPt()) {
        const auto& jetsDetMatched = chJetPart.template matchedJetGeo_as<ChJetsDet>();
        const auto both = intersectMatchIds(chJetPart.matchedJetGeoIds(), chJetPart.matchedJetPtIds());

        for (const auto& jetDetMatched : jetsDetMatched) {
          if (!both.contains(jetDetMatched.globalIndex())) {
            continue;
          }

          if (isJetWithHighPtConstituent<JTracks>(jetDetMatched)) {
            continue;
          }

          const auto detJetPt = jetDetMatched.pt();
          const auto detJetPtCorr = detJetPt - detLevelCollRho * jetDetMatched.area();
          const auto relJetSmearPt = (partJetPt - detJetPt) / partJetPt;
          const auto relJetSmearPtCorr = (partJetPtCorr - detJetPtCorr) / partJetPtCorr;
          const auto deltaPhi = RecoDecay::constrainAngle(chJetPart.phi() - jetDetMatched.phi(), -constants::math::PI);
          hasAcceptedDetMatch = true;

          //================================================================================
          // QA data
          spectra.fill(HIST("hNumberMatchedInclusiveDetJetsPerOnePartJet"), jetsDetMatched.size(), detJetPt, partJetPt, weight);

          //================================================================================
          // Inclusive response matrix
          spectra.fill(HIST("hResponseMatrixInclusiveJetsPt"), detJetPt, partJetPt, weight);
          spectra.fill(HIST("hScaledFT0C_ResponseMatrixInclusiveJetsPtCorr"), scaledFT0C, detJetPtCorr, partJetPtCorr, weight);
          spectra.fill(HIST("hScaledFT0M_ResponseMatrixInclusiveJetsPtCorr"), scaledFT0M, detJetPtCorr, partJetPtCorr, weight);
          spectra.fill(HIST("hCentFT0C_ResponseMatrixInclusiveJetsPtCorr"), centFT0C, detJetPtCorr, partJetPtCorr, weight);
          spectra.fill(HIST("hCentFT0M_ResponseMatrixInclusiveJetsPtCorr"), centFT0M, detJetPtCorr, partJetPtCorr, weight);

          //================================================================================
          // Inclusive JES and phi resolution
          spectra.fill(HIST("hInclusiveJESPtCorr"), relJetSmearPtCorr, partJetPtCorr, weight);
          spectra.fill(HIST("hScaledFT0C_InclusiveJESPt"), scaledFT0C, relJetSmearPt, partJetPt, weight);
          spectra.fill(HIST("hScaledFT0M_InclusiveJESPt"), scaledFT0M, relJetSmearPt, partJetPt, weight);
          spectra.fill(HIST("hCentFT0C_InclusiveJESPt"), centFT0C, relJetSmearPt, partJetPt, weight);
          spectra.fill(HIST("hCentFT0M_InclusiveJESPt"), centFT0M, relJetSmearPt, partJetPt, weight);

          spectra.fill(HIST("hScaledFT0C_InclusiveJESPhi"), scaledFT0C, deltaPhi, partJetPt, weight);
          spectra.fill(HIST("hScaledFT0M_InclusiveJESPhi"), scaledFT0M, deltaPhi, partJetPt, weight);
          spectra.fill(HIST("hCentFT0C_InclusiveJESPhi"), centFT0C, deltaPhi, partJetPt, weight);
          spectra.fill(HIST("hCentFT0M_InclusiveJESPhi"), centFT0M, deltaPhi, partJetPt, weight);

          //================================================================================
          // Recoil response, JES, phi resolution and QA data
          if (bIsPartJetRecoil) {
            spectra.fill(HIST("hResponseMatrixRecoilJetsPt"), detJetPt, partJetPt, weight);
            spectra.fill(HIST("hScaledFT0C_ResponseMatrixRecoilJetsPtCorr"), scaledFT0C, detJetPtCorr, partJetPtCorr, weight);
            spectra.fill(HIST("hScaledFT0M_ResponseMatrixRecoilJetsPtCorr"), scaledFT0M, detJetPtCorr, partJetPtCorr, weight);
            spectra.fill(HIST("hCentFT0C_ResponseMatrixRecoilJetsPtCorr"), centFT0C, detJetPtCorr, partJetPtCorr, weight);
            spectra.fill(HIST("hCentFT0M_ResponseMatrixRecoilJetsPtCorr"), centFT0M, detJetPtCorr, partJetPtCorr, weight);

            spectra.fill(HIST("hRecoilJESPtCorr"), relJetSmearPtCorr, partJetPtCorr, weight);
            spectra.fill(HIST("hScaledFT0C_RecoilJESPt"), scaledFT0C, relJetSmearPt, partJetPt, weight);
            spectra.fill(HIST("hScaledFT0M_RecoilJESPt"), scaledFT0M, relJetSmearPt, partJetPt, weight);
            spectra.fill(HIST("hCentFT0C_RecoilJESPt"), centFT0C, relJetSmearPt, partJetPt, weight);
            spectra.fill(HIST("hCentFT0M_RecoilJESPt"), centFT0M, relJetSmearPt, partJetPt, weight);

            spectra.fill(HIST("hScaledFT0C_RecoilJESPhi"), scaledFT0C, deltaPhi, partJetPt, weight);
            spectra.fill(HIST("hScaledFT0M_RecoilJESPhi"), scaledFT0M, deltaPhi, partJetPt, weight);
            spectra.fill(HIST("hCentFT0C_RecoilJESPhi"), centFT0C, deltaPhi, partJetPt, weight);
            spectra.fill(HIST("hCentFT0M_RecoilJESPhi"), centFT0M, deltaPhi, partJetPt, weight);

            spectra.fill(HIST("hNumberMatchedRecoilDetJetsPerOnePartJet"), jetsDetMatched.size(), detJetPt, partJetPt, weight);
          }
        }
      }

      //==================================================================================
      // Missed particle-level jets: no detector-level jet accepted by both geo and pT matching
      if (!hasAcceptedDetMatch) {
        spectra.fill(HIST("hMissedInclusiveJetsPt"), partJetPt, weight);
        spectra.fill(HIST("hScaledFT0C_MissedInclusiveJetsPtCorr"), scaledFT0C, partJetPtCorr, weight);
        spectra.fill(HIST("hScaledFT0M_MissedInclusiveJetsPtCorr"), scaledFT0M, partJetPtCorr, weight);
        spectra.fill(HIST("hCentFT0C_MissedInclusiveJetsPtCorr"), centFT0C, partJetPtCorr, weight);
        spectra.fill(HIST("hCentFT0M_MissedInclusiveJetsPtCorr"), centFT0M, partJetPtCorr, weight);

        if (bIsPartJetRecoil) {
          spectra.fill(HIST("hMissedRecoilJetsPt"), partJetPt, weight);
          spectra.fill(HIST("hScaledFT0C_MissedRecoilJetsPtCorr"), scaledFT0C, partJetPtCorr, weight);
          spectra.fill(HIST("hScaledFT0M_MissedRecoilJetsPtCorr"), scaledFT0M, partJetPtCorr, weight);
          spectra.fill(HIST("hCentFT0C_MissedRecoilJetsPtCorr"), centFT0C, partJetPtCorr, weight);
          spectra.fill(HIST("hCentFT0M_MissedRecoilJetsPtCorr"), centFT0M, partJetPtCorr, weight);
        }
      }
    }

    //====================================================================================
    // Detector-level jets
    for (const auto& chJetDet : chJetsDet) {
      if (isJetWithHighPtConstituent<JTracks>(chJetDet)) {
        continue;
      }

      const auto detJetPt = chJetDet.pt();
      const auto detJetPtCorr = detJetPt - detLevelCollRho * chJetDet.area();

      const bool bIsJetRecoil = bIsThereTTSig && get<1>(isRecoilJet(chJetDet, phiTTSig));

      //==================================================================================
      // All detector-level inclusive jets
      spectra.fill(HIST("hDetLevelInclusiveJetsPt"), detJetPt, weight);
      spectra.fill(HIST("hScaledFT0C_DetLevelInclusiveJetsPtCorr"), scaledFT0C, detJetPtCorr, weight);
      spectra.fill(HIST("hScaledFT0M_DetLevelInclusiveJetsPtCorr"), scaledFT0M, detJetPtCorr, weight);
      spectra.fill(HIST("hCentFT0C_DetLevelInclusiveJetsPtCorr"), centFT0C, detJetPtCorr, weight);
      spectra.fill(HIST("hCentFT0M_DetLevelInclusiveJetsPtCorr"), centFT0M, detJetPtCorr, weight);

      //==================================================================================
      // All detector-level recoil jets
      if (bIsJetRecoil) {
        spectra.fill(HIST("hDetLevelRecoilJetsPt"), detJetPt, weight);
        spectra.fill(HIST("hScaledFT0C_DetLevelRecoilJetsPtCorr"), scaledFT0C, detJetPtCorr, weight);
        spectra.fill(HIST("hScaledFT0M_DetLevelRecoilJetsPtCorr"), scaledFT0M, detJetPtCorr, weight);
        spectra.fill(HIST("hCentFT0C_DetLevelRecoilJetsPtCorr"), centFT0C, detJetPtCorr, weight);
        spectra.fill(HIST("hCentFT0M_DetLevelRecoilJetsPtCorr"), centFT0M, detJetPtCorr, weight);
      }

      //==================================================================================
      // Fake detector-level jets: no matched particle-level jet accepted by both geo and pT matching
      bool hasAcceptedPartMatch = false;

      if (chJetDet.has_matchedJetGeo() && chJetDet.has_matchedJetPt()) {
        const auto both = intersectMatchIds(chJetDet.matchedJetGeoIds(), chJetDet.matchedJetPtIds());
        hasAcceptedPartMatch = !both.empty();
      }

      if (!hasAcceptedPartMatch) {
        spectra.fill(HIST("hFakeInclusiveJetsPt"), detJetPt, weight);
        spectra.fill(HIST("hScaledFT0C_FakeInclusiveJetsPtCorr"), scaledFT0C, detJetPtCorr, weight);
        spectra.fill(HIST("hScaledFT0M_FakeInclusiveJetsPtCorr"), scaledFT0M, detJetPtCorr, weight);
        spectra.fill(HIST("hCentFT0C_FakeInclusiveJetsPtCorr"), centFT0C, detJetPtCorr, weight);
        spectra.fill(HIST("hCentFT0M_FakeInclusiveJetsPtCorr"), centFT0M, detJetPtCorr, weight);

        if (bIsJetRecoil) {
          spectra.fill(HIST("hFakeRecoilJetsPt"), detJetPt, weight);
          spectra.fill(HIST("hScaledFT0C_FakeRecoilJetsPtCorr"), scaledFT0C, detJetPtCorr, weight);
          spectra.fill(HIST("hScaledFT0M_FakeRecoilJetsPtCorr"), scaledFT0M, detJetPtCorr, weight);
          spectra.fill(HIST("hCentFT0C_FakeRecoilJetsPtCorr"), centFT0C, detJetPtCorr, weight);
          spectra.fill(HIST("hCentFT0M_FakeRecoilJetsPtCorr"), centFT0M, detJetPtCorr, weight);
        }
      }
    }
  }

  //=============================================================================
  // Event Activity analysis
  //=============================================================================
  template <typename JCollision>
  void fillMultiplicityHistograms(JCollision const& collision,
                                  float weight = 1.)
  {
    const auto ft0Metrics = getFT0Metrics(collision, ft0a.mean, ft0c.mean);
    const auto multFT0A = ft0Metrics.multFT0A;
    const auto multFT0C = ft0Metrics.multFT0C;
    const auto multFT0M = ft0Metrics.multFT0M;
    const auto scaledFT0A = ft0Metrics.scaledFT0A;
    const auto scaledFT0C = ft0Metrics.scaledFT0C;
    const auto scaledFT0M = ft0Metrics.scaledFT0M;

    const auto multZNA = collision.multZNA();
    const auto multZNC = collision.multZNC();
    const auto multZNM = multZNA + multZNC;

    const auto multZPA = collision.multZPA();
    const auto multZPC = collision.multZPC();
    const auto multZPM = multZPA + multZPC;

    // Individual distributions
    spectra.fill(HIST("hMultFT0A"), multFT0A, weight);
    spectra.fill(HIST("hMultFT0C"), multFT0C, weight);
    spectra.fill(HIST("hMultFT0M"), multFT0M, weight);

    spectra.fill(HIST("hScaledMultFT0A"), scaledFT0A, weight);
    spectra.fill(HIST("hScaledMultFT0C"), scaledFT0C, weight);
    spectra.fill(HIST("hScaledMultFT0M"), scaledFT0M, weight);

    spectra.fill(HIST("hMultZNA"), multZNA, weight);
    spectra.fill(HIST("hMultZNC"), multZNC, weight);
    spectra.fill(HIST("hMultZNM"), multZNM, weight);

    spectra.fill(HIST("hMultZPA"), multZPA, weight);
    spectra.fill(HIST("hMultZPC"), multZPC, weight);
    spectra.fill(HIST("hMultZPM"), multZPM, weight);

    // Correlations
    spectra.fill(HIST("hZPA_vs_ZNA"), multZPA, multZNA, weight);
    spectra.fill(HIST("hZPC_vs_ZNC"), multZPC, multZNC, weight);

    spectra.fill(HIST("hMultFT0A_vs_ZNA"), multFT0A, multZNA, weight);
    spectra.fill(HIST("hMultFT0C_vs_ZNC"), multFT0C, multZNC, weight);
    spectra.fill(HIST("hMultFT0M_vs_ZNM"), multFT0M, multZNM, weight);

    spectra.fill(HIST("hScaledMultFT0A_vs_ZNA"), scaledFT0A, multZNA, weight);
    spectra.fill(HIST("hScaledMultFT0C_vs_ZNC"), scaledFT0C, multZNC, weight);
    spectra.fill(HIST("hScaledMultFT0M_vs_ZNM"), scaledFT0M, multZNM, weight);

    spectra.fill(HIST("hScaledMultFT0A_vs_ZPA"), scaledFT0A, multZPA, weight);
    spectra.fill(HIST("hScaledMultFT0C_vs_ZPC"), scaledFT0C, multZPC, weight);
    spectra.fill(HIST("hScaledMultFT0M_vs_ZPM"), scaledFT0M, multZPM, weight);

    spectra.fill(HIST("hScaledMultFT0M_vs_ZNA_vs_ZNC"), scaledFT0M, multZNA, multZNC, weight);
    spectra.fill(HIST("hScaledMultFT0M_vs_ZPA_vs_ZPC"), scaledFT0M, multZPA, multZPC, weight);
  }

  template <typename JCollisionMC>
  void fillMultiplicityHistogramsMCPartLevel(JCollisionMC const& collision,
                                             float weight = 1.)
  {
    const auto ft0Metrics = getFT0Metrics(collision, ft0a.meanPartLevel, ft0c.meanPartLevel);
    spectra.fill(HIST("hMultFT0APartLevel"), ft0Metrics.multFT0A, weight);
    spectra.fill(HIST("hMultFT0CPartLevel"), ft0Metrics.multFT0C, weight);
    spectra.fill(HIST("hMultFT0MPartLevel"), ft0Metrics.multFT0M, weight);

    spectra.fill(HIST("hScaledMultFT0APartLevel"), ft0Metrics.scaledFT0A, weight);
    spectra.fill(HIST("hScaledMultFT0CPartLevel"), ft0Metrics.scaledFT0C, weight);
    spectra.fill(HIST("hScaledMultFT0MPartLevel"), ft0Metrics.scaledFT0M, weight);
  }

  //=============================================================================
  // Event Activity QA analysis in raw OO data
  //=============================================================================
  template <typename BC, typename ZDC, typename Collision>
  void fillEventActivitySelectionQAHistograms(Collision const& collision,
                                              float weight = 1.)
  {
    const auto runNumber = collision.multRunNumber();
    int fillNumber = getBinNumberOnYaxisForGivenRun(spectra.get<TH3>(HIST("hScaledFT0CPerRunPerSetOfFlags")), runNumber) - 0.5; // Same for FT0M distrib.

    // FT0 Signal
    const auto ft0Metrics = getFT0Metrics(collision, ft0a.mean, ft0c.mean);
    const auto multFT0A = ft0Metrics.multFT0A;
    const auto multFT0C = ft0Metrics.multFT0C;
    const auto multFT0M = ft0Metrics.multFT0M;
    const auto scaledFT0A = ft0Metrics.scaledFT0A;
    const auto scaledFT0C = ft0Metrics.scaledFT0C;
    const auto scaledFT0M = ft0Metrics.scaledFT0M;

    // Event with flag Sel8
    spectra.fill(HIST("hFT0APerRunPerSetOfFlags"), multFT0A, fillNumber, 0.5, weight);
    spectra.fill(HIST("hFT0CPerRunPerSetOfFlags"), multFT0C, fillNumber, 0.5, weight);
    spectra.fill(HIST("hFT0MPerRunPerSetOfFlags"), multFT0M, fillNumber, 0.5, weight);

    spectra.fill(HIST("hScaledFT0APerRunPerSetOfFlags"), scaledFT0A, fillNumber, 0.5, weight);
    spectra.fill(HIST("hScaledFT0CPerRunPerSetOfFlags"), scaledFT0C, fillNumber, 0.5, weight);
    spectra.fill(HIST("hScaledFT0MPerRunPerSetOfFlags"), scaledFT0M, fillNumber, 0.5, weight);

    spectra.fill(HIST("hEventSelectionCountQA"), 0.5);

    const auto isGoodZvtxFT0vsPV = collision.selection_bit(aod::evsel::kIsGoodZvtxFT0vsPV);
    if (isGoodZvtxFT0vsPV) {
      spectra.fill(HIST("hFT0APerRunPerSetOfFlags"), multFT0A, fillNumber, 1.5, weight);
      spectra.fill(HIST("hFT0CPerRunPerSetOfFlags"), multFT0C, fillNumber, 1.5, weight);
      spectra.fill(HIST("hFT0MPerRunPerSetOfFlags"), multFT0M, fillNumber, 1.5, weight);

      spectra.fill(HIST("hScaledFT0APerRunPerSetOfFlags"), scaledFT0A, fillNumber, 1.5, weight);
      spectra.fill(HIST("hScaledFT0CPerRunPerSetOfFlags"), scaledFT0C, fillNumber, 1.5, weight);
      spectra.fill(HIST("hScaledFT0MPerRunPerSetOfFlags"), scaledFT0M, fillNumber, 1.5, weight);

      spectra.fill(HIST("hEventSelectionCountQA"), 1.5);
    }

    const auto isNoSameBunchPileup = collision.selection_bit(aod::evsel::kNoSameBunchPileup);
    if (isNoSameBunchPileup) {
      spectra.fill(HIST("hFT0APerRunPerSetOfFlags"), multFT0A, fillNumber, 2.5, weight);
      spectra.fill(HIST("hFT0CPerRunPerSetOfFlags"), multFT0C, fillNumber, 2.5, weight);
      spectra.fill(HIST("hFT0MPerRunPerSetOfFlags"), multFT0M, fillNumber, 2.5, weight);

      spectra.fill(HIST("hScaledFT0APerRunPerSetOfFlags"), scaledFT0A, fillNumber, 2.5, weight);
      spectra.fill(HIST("hScaledFT0CPerRunPerSetOfFlags"), scaledFT0C, fillNumber, 2.5, weight);
      spectra.fill(HIST("hScaledFT0MPerRunPerSetOfFlags"), scaledFT0M, fillNumber, 2.5, weight);

      spectra.fill(HIST("hEventSelectionCountQA"), 2.5);
    }

    const auto isNoCollInTimeRangeStandard = collision.selection_bit(aod::evsel::kNoCollInTimeRangeStandard);
    if (isNoCollInTimeRangeStandard) {

      spectra.fill(HIST("hFT0APerRunPerSetOfFlags"), multFT0A, fillNumber, 3.5, weight);
      spectra.fill(HIST("hFT0CPerRunPerSetOfFlags"), multFT0C, fillNumber, 3.5, weight);
      spectra.fill(HIST("hFT0MPerRunPerSetOfFlags"), multFT0M, fillNumber, 3.5, weight);

      spectra.fill(HIST("hScaledFT0APerRunPerSetOfFlags"), scaledFT0A, fillNumber, 3.5, weight);
      spectra.fill(HIST("hScaledFT0CPerRunPerSetOfFlags"), scaledFT0C, fillNumber, 3.5, weight);
      spectra.fill(HIST("hScaledFT0MPerRunPerSetOfFlags"), scaledFT0M, fillNumber, 3.5, weight);

      spectra.fill(HIST("hEventSelectionCountQA"), 3.5);
    }

    if (!(isGoodZvtxFT0vsPV && isNoSameBunchPileup && isNoCollInTimeRangeStandard)) {
      return;
    }

    spectra.fill(HIST("hEventSelectionCountQA"), 4.5); // All accepted events after 4 flags cut

    spectra.fill(HIST("hFT0APerRunPerSetOfFlags"), multFT0A, fillNumber, 4.5, weight);
    spectra.fill(HIST("hFT0CPerRunPerSetOfFlags"), multFT0C, fillNumber, 4.5, weight);
    spectra.fill(HIST("hFT0MPerRunPerSetOfFlags"), multFT0M, fillNumber, 4.5, weight);

    spectra.fill(HIST("hScaledFT0APerRunPerSetOfFlags"), scaledFT0A, fillNumber, 4.5, weight);
    spectra.fill(HIST("hScaledFT0CPerRunPerSetOfFlags"), scaledFT0C, fillNumber, 4.5, weight);
    spectra.fill(HIST("hScaledFT0MPerRunPerSetOfFlags"), scaledFT0M, fillNumber, 4.5, weight);

    //____________________________________________________________________________________
    // Investigate other EA variables

    // Multiplicity equalized for the vertex position with FT0 detector
    const auto zeqFT0Metrics = makeFT0Metrics(collision.multZeqFT0A(), collision.multZeqFT0C(), ft0a.meanZeq, ft0c.meanZeq);
    const auto multZeqFT0A = zeqFT0Metrics.multFT0A;
    const auto multZeqFT0C = zeqFT0Metrics.multFT0C;
    const auto multZeqFT0M = zeqFT0Metrics.multFT0M;
    const auto scaledZeqFT0A = zeqFT0Metrics.scaledFT0A;
    const auto scaledZeqFT0C = zeqFT0Metrics.scaledFT0C;
    const auto scaledZeqFT0M = zeqFT0Metrics.scaledFT0M;

    spectra.fill(HIST("hMultZeqFT0A"), multZeqFT0A, weight);
    spectra.fill(HIST("hMultZeqFT0C"), multZeqFT0C, weight);
    spectra.fill(HIST("hMultZeqFT0M"), multZeqFT0M, weight);
    spectra.fill(HIST("hScaledZeqFT0A"), scaledZeqFT0A, weight);
    spectra.fill(HIST("hScaledZeqFT0C"), scaledZeqFT0C, weight);
    spectra.fill(HIST("hScaledZeqFT0M"), scaledZeqFT0M, weight);

    // ZDC timing info
    auto const& foundBC = collision.template foundBC_as<BC>();
    float timeZNA = foundBC.has_zdc() ? foundBC.zdc().timeZNA() : -999.f;
    float timeZNC = foundBC.has_zdc() ? foundBC.zdc().timeZNC() : -999.f;
    float timeDiffZDC = timeZNA - timeZNC;
    float timeSumZDC = timeZNA + timeZNC;

    spectra.fill(HIST("hTimeCorrZnaZnc"), timeDiffZDC, timeSumZDC, weight);
    spectra.fill(HIST("hTimeZnaVsZncVsFT0C"), timeZNA, timeZNC, scaledFT0C, weight);
    spectra.fill(HIST("hTimeZnaVsZncVsFT0M"), timeZNA, timeZNC, scaledFT0M, weight);

    // ITS only tracks
    const auto nITSonly = collision.multNTracksITSOnly();

    spectra.fill(HIST("hScaledFT0C_ITStracks"), scaledFT0C, nITSonly, weight);
    spectra.fill(HIST("hScaledFT0M_ITStracks"), scaledFT0M, nITSonly, weight);

    // Global tracks from PV within |eta| < 0.8
    const auto multNContribs = collision.multNTracksPV();

    spectra.fill(HIST("hScaledFT0C_TracksPV"), scaledFT0C, multNContribs, weight);
    spectra.fill(HIST("hScaledFT0M_TracksPV"), scaledFT0M, multNContribs, weight);

    if (foundBC.foundFT0Id() != -1) // -1 if does not
    {
      spectra.fill(HIST("hIsFT0SignalComeFromCollPerRun"), 0.5, fillNumber, weight);
    } else {
      spectra.fill(HIST("hIsFT0SignalComeFromCollPerRun"), 1.5, fillNumber, weight);
      spectra.fill(HIST("hScaledFT0AsignalWithoutBC"), scaledFT0A, fillNumber, weight);
      spectra.fill(HIST("hScaledFT0CsignalWithoutBC"), scaledFT0C, fillNumber, weight);
      spectra.fill(HIST("hScaledFT0MsignalWithoutBC"), scaledFT0M, fillNumber, weight);
    }

    if (collision.foundBCId() != -1) { // -1 if does not
      spectra.fill(HIST("hIsFT0SignalComeFromCollPerRun"), 2.5, fillNumber, weight);
    } else {
      spectra.fill(HIST("hIsFT0SignalComeFromCollPerRun"), 3.5, fillNumber, weight);
    }
  }

  //=============================================================================
  // Di-hadron azimuthal correlation in raw and MC det. level (no weight; MB events) data
  //=============================================================================
  template <typename JCollision, typename JTracks>
  void fillLeadingAndAssociatedTracksTask(JCollision const& collision,
                                          JTracks const& tracks,
                                          float weight = 1.)
  {
    std::vector<double> vPhiOfLeadingTracks;
    std::vector<double> vPtOfLeadingTracks;

    const auto ft0Metrics = getFT0Metrics(collision, ft0a.mean, ft0c.mean);
    const auto scaledFT0C = ft0Metrics.scaledFT0C;
    const auto scaledFT0M = ft0Metrics.scaledFT0M;

    // Search for leading tracks
    for (const auto& track : tracks) {
      if (skipTrack(track)) {
        continue;
      }

      const auto trackPt = track.pt();

      if (trackPt > twoPartCorrel.leadPtRange->at(0) && trackPt < twoPartCorrel.leadPtRange->at(1)) {
        vPhiOfLeadingTracks.push_back(track.phi());
        vPtOfLeadingTracks.push_back(trackPt);
      }
    }

    int nLeadingTracks = vPhiOfLeadingTracks.size();

    if (nLeadingTracks > 0) {
      auto indexLeadTrack = randGen->Integer(nLeadingTracks);

      const auto phiLeadingTrack = vPhiOfLeadingTracks[indexLeadTrack];
      const auto pTLeadingTrack = vPtOfLeadingTracks[indexLeadTrack];

      spectra.fill(HIST("hScaledFT0C_NleadTracks"), scaledFT0C, 0.5, weight);
      spectra.fill(HIST("hScaledFT0M_NleadTracks"), scaledFT0M, 0.5, weight);

      for (const auto& track : tracks) {
        if (skipTrack(track)) {
          continue;
        }

        const auto trackPt = track.pt();
        const auto trackPhi = track.phi();

        // Search for associated tracks
        if (trackPt > twoPartCorrel.associatTrackPtMin && trackPt < pTLeadingTrack) {
          const auto dphi = RecoDecay::constrainAngle(phiLeadingTrack - trackPhi, -1.3);
          spectra.fill(HIST("hScaledFT0C_Correlation_LeadTrack_AssociatTracks"), scaledFT0C, dphi, weight);
          spectra.fill(HIST("hScaledFT0M_Correlation_LeadTrack_AssociatTracks"), scaledFT0M, dphi, weight);
        }
      }
    }
  }

  //=============================================================================
  // Estimation of bkgd fluctuations
  //=============================================================================

  // Background fluctuations in raw data and MC det. level
  template <typename JCollision, typename JTracks, typename ChJets>
  void fillBkgdFluctuations(JCollision const& collision,
                            ChJets const& chJets,
                            JTracks const& tracks,
                            float weight = 1.)
  {
    //----------------------------------------------------------
    const auto rho = collision.rho();
    const auto ft0Metrics = getFT0Metrics(collision, ft0a.mean, ft0c.mean);
    const auto scaledFT0C = ft0Metrics.scaledFT0C;
    const auto scaledFT0M = ft0Metrics.scaledFT0M;

    //----------------------------------------------------------
    // Study bkgd fluctuations in events with TTsig
    std::vector<uint64_t> vCandForTT;

    //----------------------------------------------------------
    // Place absolutely random cone (anywhere in an event)
    float randomConeEta = randGen->Uniform(-trk.etaCut + bkgd.randomConeR, trk.etaCut - bkgd.randomConeR);
    float randomConePhi = randGen->Uniform(0.0, constants::math::TwoPI);
    float radiusRC2 = std::pow(bkgd.randomConeR, 2);
    float areaRC = constants::math::PI * radiusRC2;
    float randomConePt = 0.0;

    uint64_t index = 0;
    for (const auto& track : tracks) {
      ++index;
      if (skipTrack(track)) {
        continue;
      }

      float dEta = std::pow(randomConeEta - track.eta(), 2);
      float dPhi = std::pow(RecoDecay::constrainAngle(randomConePhi - track.phi(), -constants::math::PI), 2);

      if ((dEta + dPhi) < radiusRC2) // inside RC
      {
        randomConePt += track.pt();
      }

      // Search for TT_Sig candidate
      const auto ptTTsigMin = tt.sigPtRange->at(0);
      const auto ptTTsigMax = tt.sigPtRange->at(1);
      if (track.pt() > ptTTsigMin && track.pt() < ptTTsigMax) {
        vCandForTT.emplace_back(index - 1);
      }
    }
    spectra.fill(HIST("hScaledFT0C_deltaPtRandomCone"), scaledFT0C, randomConePt - areaRC * rho, weight);
    spectra.fill(HIST("hScaledFT0M_deltaPtRandomCone"), scaledFT0M, randomConePt - areaRC * rho, weight);

    //----------------------------------------------------------
    // Avoid leading jet (JE jet reconstruction sorts jets by pT)

    // square of distance to accept RC placement in events with leading jet
    float dMinR2 = std::pow(jets.radius + bkgd.randomConeR + bkgd.minDeltaRToJet, 2);

    // max # of attempts to find a place for RC; to avoid possibility with infinite loop in While cycle
    const int maxAttempts = 15000;

    if (chJets.size() > 0) // at least 1 jet
    {
      float leadJetEta = chJets.iteratorAt(0).eta();
      float leadJetPhi = chJets.iteratorAt(0).phi();

      float dEtaLeadJet = std::pow(leadJetEta - randomConeEta, 2);
      float dPhiLeadJet = std::pow(RecoDecay::constrainAngle(leadJetPhi - randomConePhi, -constants::math::PI), 2);

      bool isTherePlaceForRC = false;
      for (int attempt = 0; attempt < maxAttempts; ++attempt) {
        if ((dPhiLeadJet + dEtaLeadJet) > dMinR2) {
          isTherePlaceForRC = true;
          break;
        }

        randomConeEta = randGen->Uniform(-trk.etaCut + bkgd.randomConeR, trk.etaCut - bkgd.randomConeR);
        randomConePhi = randGen->Uniform(0.0, constants::math::TwoPI);

        dEtaLeadJet = std::pow(leadJetEta - randomConeEta, 2);
        dPhiLeadJet = std::pow(RecoDecay::constrainAngle(leadJetPhi - randomConePhi, -constants::math::PI), 2);
      }

      if (isTherePlaceForRC) {
        randomConePt = 0.0;
        for (const auto& track : tracks) {
          if (skipTrack(track)) {
            continue;
          }

          float dEta = std::pow(randomConeEta - track.eta(), 2);
          float dPhi = std::pow(RecoDecay::constrainAngle(randomConePhi - track.phi(), -constants::math::PI), 2);

          if ((dEta + dPhi) < radiusRC2) // inside RC
          {
            randomConePt += track.pt();
          }
        }
        spectra.fill(HIST("hScaledFT0C_deltaPtRandomConeAvoidLeadJet"), scaledFT0C, randomConePt - areaRC * rho, weight);
        spectra.fill(HIST("hScaledFT0M_deltaPtRandomConeAvoidLeadJet"), scaledFT0M, randomConePt - areaRC * rho, weight);
      }

      //----------------------------------------------------------
      // Place cone perpendicular to the leading jet (perpendicular cone)
      float perpConeEta = leadJetEta;
      float perpConePhi = leadJetPhi + constants::math::PIHalf;

      float perpConePt = 0.0;
      for (const auto& track : tracks) {
        if (skipTrack(track)) {
          continue;
        }

        float dEta = std::pow(perpConeEta - track.eta(), 2);
        float dPhi = std::pow(RecoDecay::constrainAngle(perpConePhi - track.phi(), -constants::math::PI), 2);

        if ((dEta + dPhi) < radiusRC2) // inside RC
        {
          perpConePt += track.pt();
        }
      }
      spectra.fill(HIST("hScaledFT0C_deltaPtPerpConeAvoidLeadJet"), scaledFT0C, perpConePt - areaRC * rho, weight);
      spectra.fill(HIST("hScaledFT0M_deltaPtPerpConeAvoidLeadJet"), scaledFT0M, perpConePt - areaRC * rho, weight);
    }

    //----------------------------------------------------------
    // Avoid leading and subleading jets
    if (chJets.size() > 1) // at least 2 jets in an event
    {

      // Leading jet
      float leadJetEta = chJets.iteratorAt(0).eta();
      float leadJetPhi = chJets.iteratorAt(0).phi();
      float dEtaLeadJet = std::pow(leadJetEta - randomConeEta, 2);
      float dPhiLeadJet = std::pow(RecoDecay::constrainAngle(leadJetPhi - randomConePhi, -constants::math::PI), 2);

      // Subleading jet
      float subleadJetEta = chJets.iteratorAt(1).eta();
      float subleadJetPhi = chJets.iteratorAt(1).phi();
      float dEtaSubleadJet = std::pow(subleadJetEta - randomConeEta, 2);
      float dPhiSubleadJet = std::pow(RecoDecay::constrainAngle(subleadJetPhi - randomConePhi, -constants::math::PI), 2);

      //----------------------------------------------------------
      bool isTherePlaceForRC = false;
      for (int attempt = 0; attempt < maxAttempts; ++attempt) {
        if ((dPhiLeadJet + dEtaLeadJet) > dMinR2 && (dEtaSubleadJet + dPhiSubleadJet) > dMinR2) {
          isTherePlaceForRC = true;
          break;
        }

        randomConeEta = randGen->Uniform(-trk.etaCut + bkgd.randomConeR, trk.etaCut - bkgd.randomConeR);
        randomConePhi = randGen->Uniform(0.0, constants::math::TwoPI);

        dEtaLeadJet = std::pow(leadJetEta - randomConeEta, 2);
        dPhiLeadJet = std::pow(RecoDecay::constrainAngle(leadJetPhi - randomConePhi, -constants::math::PI), 2);

        dEtaSubleadJet = std::pow(subleadJetEta - randomConeEta, 2);
        dPhiSubleadJet = std::pow(RecoDecay::constrainAngle(subleadJetPhi - randomConePhi, -constants::math::PI), 2);
      }

      if (isTherePlaceForRC) {
        randomConePt = 0.0;
        for (const auto& track : tracks) {
          if (skipTrack(track)) {
            continue;
          }

          float dEta = std::pow(randomConeEta - track.eta(), 2);
          float dPhi = std::pow(RecoDecay::constrainAngle(randomConePhi - track.phi(), -constants::math::PI), 2);

          if ((dEta + dPhi) < radiusRC2) // inside RC
          {
            randomConePt += track.pt();
          }
        }
        spectra.fill(HIST("hScaledFT0C_deltaPtRandomConeAvoidLeadAndSubleadJet"), scaledFT0C, randomConePt - areaRC * rho, weight);
        spectra.fill(HIST("hScaledFT0M_deltaPtRandomConeAvoidLeadAndSubleadJet"), scaledFT0M, randomConePt - areaRC * rho, weight);
      }
    }

    //----------------------------------------------------------
    // Place cone perpendicular to TTSig candidate
    if (!vCandForTT.empty()) // at least 1 TT
    {
      auto randIndexTrack = randGen->Integer(vCandForTT.size());
      auto objTT = tracks.iteratorAt(vCandForTT[randIndexTrack]);

      float perpTTConeEta = objTT.eta();
      float perpTTConePhi = RecoDecay::constrainAngle(objTT.phi() + constants::math::PIHalf, 0.0f);

      // Keep the full cone inside the track acceptance
      if (std::abs(perpTTConeEta) < (trk.etaCut - bkgd.randomConeR)) {
        float perpTTConePt = 0.0;
        for (const auto& track : tracks) {
          if (skipTrack(track)) {
            continue;
          }

          float dEta = std::pow(perpTTConeEta - track.eta(), 2);
          float dPhi = std::pow(RecoDecay::constrainAngle(perpTTConePhi - track.phi(), -constants::math::PI), 2);

          if ((dEta + dPhi) < radiusRC2) // inside TT perpendicular cone
          {
            perpTTConePt += track.pt();
          }
        }

        spectra.fill(HIST("hScaledFT0C_deltaPtPerpConeTTSig"), scaledFT0C, perpTTConePt - areaRC * rho, weight);
        spectra.fill(HIST("hScaledFT0M_deltaPtPerpConeTTSig"), scaledFT0M, perpTTConePt - areaRC * rho, weight);
      }
    }
  }

  template <typename JCollision, typename JParticles, typename ChJets>
  void fillBkgdFluctuationsMCPartLevel(JCollision const& collision,
                                       ChJets const& chJets,
                                       JParticles const& particles,
                                       float weight = 1.)
  {
    //----------------------------------------------------------
    float rho = collision.rho();
    const auto ft0Metrics = getFT0Metrics(collision, ft0a.meanPartLevel, ft0c.meanPartLevel);
    const auto scaledFT0C = ft0Metrics.scaledFT0C;
    const auto scaledFT0M = ft0Metrics.scaledFT0M;

    //----------------------------------------------------------
    // Study bkgd fluctuations in events with TTsig
    std::vector<uint64_t> vCandForTT;

    //----------------------------------------------------------
    // Place absolutely random cone (anywhere in an event)
    float randomConeEta = randGen->Uniform(-trk.etaCut + bkgd.randomConeR, trk.etaCut - bkgd.randomConeR);
    float randomConePhi = randGen->Uniform(0.0, constants::math::TwoPI);
    float radiusRC2 = std::pow(bkgd.randomConeR, 2);
    float areaRC = constants::math::PI * radiusRC2;
    float randomConePt = 0.0;

    uint64_t index = 0;
    for (const auto& particle : particles) {
      if (skipParticle(particle)) {
        continue;
      }

      float dEta = std::pow(randomConeEta - particle.eta(), 2);
      float dPhi = std::pow(RecoDecay::constrainAngle(randomConePhi - particle.phi(), -constants::math::PI), 2);

      if ((dEta + dPhi) < radiusRC2) // inside RC
      {
        randomConePt += particle.pt();
      }

      // Search for TT_Sig candidate
      const auto ptTTsigMin = tt.sigPtRange->at(0);
      const auto ptTTsigMax = tt.sigPtRange->at(1);
      if (particle.pt() > ptTTsigMin && particle.pt() < ptTTsigMax) {
        vCandForTT.emplace_back(index);
      }
      ++index;
    }
    spectra.fill(HIST("hScaledFT0C_deltaPtRandomCone_PartLevel"), scaledFT0C, randomConePt - areaRC * rho, weight);
    spectra.fill(HIST("hScaledFT0M_deltaPtRandomCone_PartLevel"), scaledFT0M, randomConePt - areaRC * rho, weight);

    //----------------------------------------------------------
    // Avoid leading jet (JE jet reconstruction sorts jets by pT)

    // square of distance to accept RC placement in events with leading jet
    float dMinR2 = std::pow(jets.radius + bkgd.randomConeR + bkgd.minDeltaRToJet, 2);

    // max # of attempts to find a place for RC; to avoid possibility with infinite loop in While cycle
    const int maxAttempts = 15000;

    if (chJets.size() > 0) // at least 1 jet
    {
      float leadJetEta = chJets.iteratorAt(0).eta();
      float leadJetPhi = chJets.iteratorAt(0).phi();

      float dEtaLeadJet = std::pow(leadJetEta - randomConeEta, 2);
      float dPhiLeadJet = std::pow(RecoDecay::constrainAngle(leadJetPhi - randomConePhi, -constants::math::PI), 2);

      bool isTherePlaceForRC = false;
      for (int attempt = 0; attempt < maxAttempts; ++attempt) {
        if ((dPhiLeadJet + dEtaLeadJet) > dMinR2) {
          isTherePlaceForRC = true;
          break;
        }

        randomConeEta = randGen->Uniform(-trk.etaCut + bkgd.randomConeR, trk.etaCut - bkgd.randomConeR);
        randomConePhi = randGen->Uniform(0.0, constants::math::TwoPI);

        dEtaLeadJet = std::pow(leadJetEta - randomConeEta, 2);
        dPhiLeadJet = std::pow(RecoDecay::constrainAngle(leadJetPhi - randomConePhi, -constants::math::PI), 2);
      }

      if (isTherePlaceForRC) {
        randomConePt = 0.0;
        for (const auto& particle : particles) {
          if (skipParticle(particle)) {
            continue;
          }

          float dEta = std::pow(randomConeEta - particle.eta(), 2);
          float dPhi = std::pow(RecoDecay::constrainAngle(randomConePhi - particle.phi(), -constants::math::PI), 2);

          if ((dEta + dPhi) < radiusRC2) { // inside RC
            randomConePt += particle.pt();
          }
        }
        spectra.fill(HIST("hScaledFT0C_deltaPtRandomConeAvoidLeadJet_PartLevel"), scaledFT0C, randomConePt - areaRC * rho, weight);
        spectra.fill(HIST("hScaledFT0M_deltaPtRandomConeAvoidLeadJet_PartLevel"), scaledFT0M, randomConePt - areaRC * rho, weight);
      }

      //----------------------------------------------------------
      // Place cone perpendicular to the leading jet (perpendicular cone)
      float perpConeEta = leadJetEta;
      float perpConePhi = leadJetPhi + constants::math::PIHalf;

      float perpConePt = 0.0;
      for (const auto& particle : particles) {
        if (skipParticle(particle)) {
          continue;
        }

        float dEta = std::pow(perpConeEta - particle.eta(), 2);
        float dPhi = std::pow(RecoDecay::constrainAngle(perpConePhi - particle.phi(), -constants::math::PI), 2);

        if ((dEta + dPhi) < radiusRC2) // inside RC
        {
          perpConePt += particle.pt();
        }
      }
      spectra.fill(HIST("hScaledFT0C_deltaPtPerpConeAvoidLeadJet_PartLevel"), scaledFT0C, perpConePt - areaRC * rho, weight);
      spectra.fill(HIST("hScaledFT0M_deltaPtPerpConeAvoidLeadJet_PartLevel"), scaledFT0M, perpConePt - areaRC * rho, weight);
    }

    //----------------------------------------------------------
    // Avoid leading and subleading jets
    if (chJets.size() > 1) // at least 2 jets in an event
    {

      // Leading jet
      float leadJetEta = chJets.iteratorAt(0).eta();
      float leadJetPhi = chJets.iteratorAt(0).phi();
      float dEtaLeadJet = std::pow(leadJetEta - randomConeEta, 2);
      float dPhiLeadJet = std::pow(RecoDecay::constrainAngle(leadJetPhi - randomConePhi, -constants::math::PI), 2);

      // Subleading jet
      float subleadJetEta = chJets.iteratorAt(1).eta();
      float subleadJetPhi = chJets.iteratorAt(1).phi();
      float dEtaSubleadJet = std::pow(subleadJetEta - randomConeEta, 2);
      float dPhiSubleadJet = std::pow(RecoDecay::constrainAngle(subleadJetPhi - randomConePhi, -constants::math::PI), 2);

      // Try to add events with TTsig
      bool keepEventWithTT = false;
      if (!vCandForTT.empty()) // at least 1 TT
      {
        auto randIndexParticle = randGen->Integer(vCandForTT.size());
        auto objTT = particles.iteratorAt(vCandForTT[randIndexParticle]);

        // Skip events where TT is not a part of leading or subleading jets (mutlijet event, difficult to place RC and avoid hard jets)
        if (isTrackInJet(chJets.iteratorAt(0), objTT) || isTrackInJet(chJets.iteratorAt(1), objTT)) {
          keepEventWithTT = true;
        }
      }

      //----------------------------------------------------------
      bool isTherePlaceForRC = false;
      for (int attempt = 0; attempt < maxAttempts; ++attempt) {
        if ((dPhiLeadJet + dEtaLeadJet) > dMinR2 && (dEtaSubleadJet + dPhiSubleadJet) > dMinR2) {
          isTherePlaceForRC = true;
          break;
        }

        randomConeEta = randGen->Uniform(-trk.etaCut + bkgd.randomConeR, trk.etaCut - bkgd.randomConeR);
        randomConePhi = randGen->Uniform(0.0, constants::math::TwoPI);

        dEtaLeadJet = std::pow(leadJetEta - randomConeEta, 2);
        dPhiLeadJet = std::pow(RecoDecay::constrainAngle(leadJetPhi - randomConePhi, -constants::math::PI), 2);

        dEtaSubleadJet = std::pow(subleadJetEta - randomConeEta, 2);
        dPhiSubleadJet = std::pow(RecoDecay::constrainAngle(subleadJetPhi - randomConePhi, -constants::math::PI), 2);
      }

      if (isTherePlaceForRC) {
        randomConePt = 0.0;
        for (const auto& particle : particles) {
          if (skipParticle(particle)) {
            continue;
          }

          float dEta = std::pow(randomConeEta - particle.eta(), 2);
          float dPhi = std::pow(RecoDecay::constrainAngle(randomConePhi - particle.phi(), -constants::math::PI), 2);

          if ((dEta + dPhi) < radiusRC2) // inside RC
          {
            randomConePt += particle.pt();
          }
        }
        spectra.fill(HIST("hScaledFT0C_deltaPtRandomConeAvoidLeadAndSubleadJet_PartLevel"), scaledFT0C, randomConePt - areaRC * rho, weight);
        spectra.fill(HIST("hScaledFT0M_deltaPtRandomConeAvoidLeadAndSubleadJet_PartLevel"), scaledFT0M, randomConePt - areaRC * rho, weight);

        if (keepEventWithTT) {
          spectra.fill(HIST("hScaledFT0C_deltaPtPerpConeTTSig_PartLevel"), scaledFT0C, randomConePt - areaRC * rho, weight);
          spectra.fill(HIST("hScaledFT0M_deltaPtPerpConeTTSig_PartLevel"), scaledFT0M, randomConePt - areaRC * rho, weight);
        }
      }
    }
  }

  //=============================================================================
  // Pt and Phi smearing of TT
  //=============================================================================
  template <typename JParticles, typename JColl, typename JTracks>
  void fillTTSmearingPtPhi(JColl const& collision,
                           JTracks const& tracks,
                           float weight = 1.)
  {
    const auto ft0Metrics = getFT0Metrics(collision, ft0a.mean, ft0c.mean);
    const auto scaledFT0C = ft0Metrics.scaledFT0C;
    const auto scaledFT0M = ft0Metrics.scaledFT0M;

    bool bSigEv = false;
    auto dice = randGen->Rndm();
    if (dice < tt.fracSig) {
      bSigEv = true;
    }

    float ptTTMin = 0.0, ptTTMax = 0.0;
    if (bSigEv) {
      ptTTMin = tt.sigPtRange->at(0);
      ptTTMax = tt.sigPtRange->at(1);
    } else {
      ptTTMin = tt.refPtRange->at(0);
      ptTTMax = tt.refPtRange->at(1);
    }

    //=============================================================================
    // Search for TT
    int nCand = 0;
    int32_t index = 0;
    int32_t chosenTTPos = -1;

    for (const auto& track : tracks) {
      if (skipTrack(track)) {
        ++index;
        continue;
      }

      // Search for TT candidate
      float trackPt = track.pt();
      if (trackPt > ptTTMin && trackPt < ptTTMax) {

        ++nCand;
        // Random selection of TT
        if (randGen->Integer(nCand) == 0) {
          chosenTTPos = index;
        }
      }
      ++index;
    }

    // Skip if no TT
    if (chosenTTPos < 0) {
      return;
    }

    bool bHasAssocMcPart = tracks.iteratorAt(chosenTTPos).has_mcParticle();
    if (!bHasAssocMcPart) {
      return;
    }

    // No filter on Particles, it can be outside of |eta| acceptance
    auto particle = tracks.iteratorAt(chosenTTPos).template mcParticle_as<JParticles>();
    float particleEta = particle.eta();
    bool bPartWithinEta = std::fabs(particleEta) < trk.etaCut;

    if (bSigEv) {
      float particlePt = particle.pt();
      bool bPartWithinPtOfTT = (particlePt > ptTTMin) && (particlePt < ptTTMax);

      if (bPartWithinEta && bPartWithinPtOfTT) {
        spectra.fill(HIST("hScaledFT0C_FractionOfPartTTSigSatisfCond"), scaledFT0C, 0.5, 0.5);
        spectra.fill(HIST("hScaledFT0M_FractionOfPartTTSigSatisfCond"), scaledFT0M, 0.5, 0.5);
      }

      if (!bPartWithinEta && bPartWithinPtOfTT) {
        spectra.fill(HIST("hScaledFT0C_FractionOfPartTTSigSatisfCond"), scaledFT0C, 1.5, 0.5);
        spectra.fill(HIST("hScaledFT0C_FractionOfPartTTSigSatisfCond"), scaledFT0M, 1.5, 0.5);
      }

      if (bPartWithinEta && !bPartWithinPtOfTT) {
        spectra.fill(HIST("hScaledFT0C_FractionOfPartTTSigSatisfCond"), scaledFT0C, 0.5, 1.5);
        spectra.fill(HIST("hScaledFT0M_FractionOfPartTTSigSatisfCond"), scaledFT0M, 0.5, 1.5);
      }

      if (!bPartWithinEta && !bPartWithinPtOfTT) {
        spectra.fill(HIST("hScaledFT0C_FractionOfPartTTSigSatisfCond"), scaledFT0C, 1.5, 1.5);
        spectra.fill(HIST("hScaledFT0M_FractionOfPartTTSigSatisfCond"), scaledFT0M, 1.5, 1.5);
      }
    }
    if (!bPartWithinEta) {
      return;
    }

    //=============================================================================
    // Fill histograms
    float particlePt = particle.pt();
    float particlePhi = particle.phi();

    float relPtSmearing = (particlePt - tracks.iteratorAt(chosenTTPos).pt()) / particlePt;
    float phiSmearing = particlePhi - tracks.iteratorAt(chosenTTPos).phi();
    float etaSmearing = particleEta - tracks.iteratorAt(chosenTTPos).eta();

    if (bSigEv) {
      spectra.fill(HIST("hScaledMultFT0C_PtSmearingTTSig"), scaledFT0C, relPtSmearing, particlePt, weight);
      spectra.fill(HIST("hScaledMultFT0M_PtSmearingTTSig"), scaledFT0M, relPtSmearing, particlePt, weight);

      spectra.fill(HIST("hScaledMultFT0C_PhiSmearingTTSig"), scaledFT0C, phiSmearing, particlePt, weight);
      spectra.fill(HIST("hScaledMultFT0M_PhiSmearingTTSig"), scaledFT0M, phiSmearing, particlePt, weight);

      spectra.fill(HIST("hScaledMultFT0C_EtaSmearingTTSig"), scaledFT0C, etaSmearing, particlePt, weight);
      spectra.fill(HIST("hScaledMultFT0M_EtaSmearingTTSig"), scaledFT0M, etaSmearing, particlePt, weight);
    } else {
      spectra.fill(HIST("hScaledMultFT0C_PtSmearingTTRef"), scaledFT0C, relPtSmearing, particlePt, weight);
      spectra.fill(HIST("hScaledMultFT0M_PtSmearingTTRef"), scaledFT0M, relPtSmearing, particlePt, weight);

      spectra.fill(HIST("hScaledMultFT0C_PhiSmearingTTRef"), scaledFT0C, phiSmearing, particlePt, weight);
      spectra.fill(HIST("hScaledMultFT0M_PhiSmearingTTRef"), scaledFT0M, phiSmearing, particlePt, weight);

      spectra.fill(HIST("hScaledMultFT0C_EtaSmearingTTRef"), scaledFT0C, etaSmearing, particlePt, weight);
      spectra.fill(HIST("hScaledMultFT0M_EtaSmearingTTRef"), scaledFT0M, etaSmearing, particlePt, weight);
    }
  }

  //=============================================================================
  // Track reconstruction efficiency as a function of EA / Centrality
  //=============================================================================
  template <typename JMcColl, typename JParticles, typename JColl, typename JTracks>
  void fillTrackRecoEff(JColl const& collision,
                        JTracks const& tracks,
                        JParticles const& particles,
                        float weight = 1.)
  {
    const auto ft0Metrics = getFT0Metrics(collision, ft0a.mean, ft0c.mean);
    const auto scaledFT0C = ft0Metrics.scaledFT0C;
    const auto scaledFT0M = ft0Metrics.scaledFT0M;
    const auto mcCollisionId = collision.mcCollisionId();

    // Numerator candidates: reconstructed tracks in this detector collision
    for (const auto& trackPerColl : tracks) {
      if (skipTrack(trackPerColl)) {
        continue;
      }

      auto trackPt = trackPerColl.pt();

      // Case 1: no associated MC particle
      if (!trackPerColl.has_mcParticle()) {
        spectra.fill(HIST("hScaledMultFT0C_NoMcParticle"), scaledFT0C, trackPt, weight);
        spectra.fill(HIST("hScaledMultFT0M_NoMcParticle"), scaledFT0M, trackPt, weight);
        continue;
      }

      // Case 2: MC particle exists, but belongs to another MC collision
      auto particle = trackPerColl.mcParticle();
      if (particle.mcCollisionId() != mcCollisionId) {
        spectra.fill(HIST("hScaledMultFT0C_MismatchedMcCollisionTracks"), scaledFT0C, trackPt, weight);
        spectra.fill(HIST("hScaledMultFT0M_MismatchedMcCollisionTracks"), scaledFT0M, trackPt, weight);
        continue;
      }

      // Case 3: same MC collision, but particle fails phase-space cuts
      float particleEta = particle.eta();
      bool bKeepParticle = std::fabs(particleEta) < trk.etaCut && !skipParticle(particle);

      if (!bKeepParticle) {
        spectra.fill(HIST("hScaledMultFT0C_MatchedToRejectedTracks"), scaledFT0C, trackPt, weight);
        spectra.fill(HIST("hScaledMultFT0M_MatchedToRejectedTracks"), scaledFT0M, trackPt, weight);
        continue;
      }

      // Track has an associated MC particle,
      // the particle belongs to the same MC collision,
      // and the particle passes the generated-particle selection.
      float particlePt = particle.pt();
      spectra.fill(HIST("hScaledMultFT0C_ResponseMatrixTrackEff"), scaledFT0C, trackPt, particlePt, weight);
      spectra.fill(HIST("hScaledMultFT0M_ResponseMatrixTrackEff"), scaledFT0M, trackPt, particlePt, weight);
    }

    // Denominator: generated selected particles from the same MC collision
    auto particlesInMcCollision = particles.sliceBy(particlesByMcCollision, mcCollisionId);

    for (const auto& particleInMcCollision : particlesInMcCollision) {
      float particleEta = particleInMcCollision.eta();
      float particlePt = particleInMcCollision.pt();
      bool bKeepParticle = std::fabs(particleEta) < trk.etaCut && !skipParticle(particleInMcCollision);

      if (!bKeepParticle) {
        continue;
      }

      spectra.fill(HIST("hScaledMultFT0C_AllGeneratedParticlesPt"), scaledFT0C, particlePt, weight);
      spectra.fill(HIST("hScaledMultFT0M_AllGeneratedParticlesPt"), scaledFT0M, particlePt, weight);
    }
  }

  //=============================================================================
  // ITS-TPC matching efficiency vs EA
  //=============================================================================
  template <typename Track>
  void fillITSTPCMatchingData(Track const& track, float scaledFT0M)
  {
    constexpr float kTPC = 0.f;
    constexpr float kITSTPC = 1.f;

    const bool passesTPC = track.hasTPC() && track.isQualityTrackTPC();
    const bool passesITS = track.hasITS() && track.isQualityTrackITS();

    if (!passesTPC && !passesITS) {
      return;
    }

    const float trackPt = track.pt();
    const float dcaXY = track.dcaXY();
    const float dcaZ = track.dcaZ();
    const float primaryFlag = track.isPrimaryTrack() ? 1.f : 0.f;

    if (passesITS) {
      spectra.fill(HIST("hITSTPCMatchingData"), scaledFT0M, dcaXY, dcaZ, trackPt, kTPC, primaryFlag);

      if (passesTPC) {
        spectra.fill(HIST("hITSTPCMatchingData"), scaledFT0M, dcaXY, dcaZ, trackPt, kITSTPC, primaryFlag);
      }
    }

    if (passesTPC) {
      spectra.fill(HIST("hTPCITSMatchingData"), scaledFT0M, dcaXY, dcaZ, trackPt, kTPC, primaryFlag);

      if (passesITS) {
        spectra.fill(HIST("hTPCITSMatchingData"), scaledFT0M, dcaXY, dcaZ, trackPt, kITSTPC, primaryFlag);
      }
    }
  }

  //____________________
  template <typename Track, typename Particle>
  void fillITSTPCMatchingMC(Track const& track, Particle const& particle, float scaledFT0M, float weight = 1.f)
  {
    constexpr float kTPC = 0.f;
    constexpr float kITSTPC = 1.f;
    constexpr float kPrimary = 0.f;
    constexpr float kDecaySecondary = 1.f;
    constexpr float kOtherSecondary = 2.f;

    const bool passesTPC = track.hasTPC() && track.isQualityTrackTPC();
    const bool passesITS = track.hasITS() && track.isQualityTrackITS();

    if (!passesTPC && !passesITS) {
      return;
    }

    float origin = kOtherSecondary;
    if (particle.isPhysicalPrimary()) {
      origin = kPrimary;
    } else if (particle.getProcess() == 4) { // o2-linter: disable=magic-number (code for material particles)
      origin = kDecaySecondary;
    }

    const float trackPt = track.pt();
    const float dcaXY = track.dcaXY();
    const float dcaZ = track.dcaZ();
    const float primaryFlag = track.isPrimaryTrack() ? 1.f : 0.f;

    if (passesITS) {
      spectra.fill(HIST("hITSTPCMatchingMC"), scaledFT0M, dcaXY, dcaZ, trackPt, kTPC, primaryFlag, origin, weight);

      if (passesTPC) {
        spectra.fill(HIST("hITSTPCMatchingMC"), scaledFT0M, dcaXY, dcaZ, trackPt, kITSTPC, primaryFlag, origin, weight);
      }
    }

    if (passesTPC) {
      spectra.fill(HIST("hTPCITSMatchingMC"), scaledFT0M, dcaXY, dcaZ, trackPt, kTPC, primaryFlag, origin, weight);

      if (passesITS) {
        spectra.fill(HIST("hTPCITSMatchingMC"), scaledFT0M, dcaXY, dcaZ, trackPt, kITSTPC, primaryFlag, origin, weight);
      }
    }
  }

  //-----------------------------------------------------------------------------
  // Block of Process Functions

  //=============================================================================
  //  Recoil jet analysis
  //=============================================================================
  void processData(CollRhoDataIt const& collision,
                   TrackTbl const& tracksPerColl,
                   ChJetsDataTbl const& chJetsPerColl)
  {
    spectra.fill(HIST("hEventSelectionCountReco"), 0.5);

    if (skipEvent(collision)) {
      return;
    }

    spectra.fill(HIST("hEventSelectionCountReco"), 1.5); // number of events selected for analysis

    fillHistograms(collision, chJetsPerColl, tracksPerColl);
  }
  PROCESS_SWITCH(RecoilJets, processData, "process raw data", true);

  //____________________
  void processMCDetLevel(CollRhoDataIt const& collision,
                         TrackTbl const& tracksPerColl,
                         ChJetsDetTbl const& chJetsPerColl)
  {
    spectra.fill(HIST("hEventSelectionCountReco"), 0.5);
    if (skipEvent(collision)) {
      return;
    }

    spectra.fill(HIST("hEventSelectionCountReco"), 1.5);

    spectra.fill(HIST("hEventSelectionCountReco"), 4.5); // number of events selected for analysis
    fillHistograms(collision, chJetsPerColl, tracksPerColl);
  }
  PROCESS_SWITCH(RecoilJets, processMCDetLevel, "process MC det. level data (no weight; MB events)", false);

  //____________________________
  void processMCDetLevelWeighted(CollRhoOutlierDetIt const& collision,
                                 aod::JetMcCollisions const&,
                                 TrackTbl const& tracksPerColl,
                                 ChJetsDetTbl const& chJetsPerColl)
  {
    spectra.fill(HIST("hEventSelectionCountReco"), 0.5);
    if (skipEvent(collision)) {
      return;
    }

    spectra.fill(HIST("hEventSelectionCountReco"), 1.5);

    if (collision.isOutlier()) {
      spectra.fill(HIST("hEventSelectionCountReco"), 2.5);
      return;
    }

    if (!collision.has_mcCollision()) {
      spectra.fill(HIST("hEventSelectionCountReco"), 3.5);
      return;
    }

    spectra.fill(HIST("hEventSelectionCountReco"), 4.5); // number of events selected for analysis
    auto weight = collision.mcCollision().weight();
    fillHistograms(collision, chJetsPerColl, tracksPerColl, weight);
  }
  PROCESS_SWITCH(RecoilJets, processMCDetLevelWeighted, "process MC det. level data (weighted JJ)", false);

  //_____________________
  void processMCPartLevel(CollCentRhoPartIt const& collision,
                          PartTbl const& particlesPerColl,
                          ChJetsPartTbl const& chJetsPerColl)
  {
    spectra.fill(HIST("hEventSelectionCountPartLevel"), 0.5);

    if (skipMCEvent(collision)) {
      spectra.fill(HIST("hEventSelectionCountPartLevel"), 1.5);
      return;
    }

    spectra.fill(HIST("hEventSelectionCountPartLevel"), 3.5); // number of events selected for analysis
    fillHistogramsMCPartLevel(collision, chJetsPerColl, particlesPerColl);
  }
  PROCESS_SWITCH(RecoilJets, processMCPartLevel, "process MC part. level data (no weight; MB events)", false);

  //_____________________________
  void processMCPartLevelWeighted(CollCentRhoOutlierPartIt const& collision,
                                  PartTbl const& particlesPerColl,
                                  ChJetsPartTbl const& chJetsPerColl)
  {
    spectra.fill(HIST("hEventSelectionCountPartLevel"), 0.5);

    if (skipMCEvent(collision)) {
      spectra.fill(HIST("hEventSelectionCountPartLevel"), 1.5);
      return;
    }

    if (collision.isOutlier()) {
      spectra.fill(HIST("hEventSelectionCountPartLevel"), 2.5);
      return;
    }

    spectra.fill(HIST("hEventSelectionCountPartLevel"), 3.5); // number of events selected for analysis

    auto weight = collision.weight();
    spectra.fill(HIST("ptHat"), collision.ptHard(), weight);
    fillHistogramsMCPartLevel(collision, chJetsPerColl, particlesPerColl, weight);
  }
  PROCESS_SWITCH(RecoilJets, processMCPartLevelWeighted, "process MC part. level data (weighted JJ)", false);

  //=============================================================================
  // Construction of response matrix
  //=============================================================================
  void processJetsGeoMatching(CollRhoDetIt const& collision,
                              CollRhoPartTbl const&,
                              TrackTbl const& tracksPerColl,
                              MatchedChJetsDetToPartTbl const& mcChJetsDetPerColl,
                              MatchedChJetsPartToDetTbl const& mcChJetsPart)
  {
    if (skipEvent(collision) || !collision.has_mcCollision()) {
      return;
    }

    const auto mcColl = collision.mcCollision_as<CollRhoPartTbl>();

    if (std::fabs(mcColl.posZ()) > ev.vertexZCut) {
      return;
    }

    const auto partLevelCollRho = mcColl.rho();

    // Slice for mc part level jets associated to a given mcCollisionId
    const auto mcCollisionId = collision.mcCollisionId();
    const auto mcChJetsPartPerMcCollision = mcChJetsPart.sliceBy(partJetsByMcCollision, mcCollisionId); // signature: (__column to slice___, __index__)

    fillMatchedGeoHistograms(collision, mcChJetsPartPerMcCollision, mcChJetsDetPerColl, tracksPerColl, partLevelCollRho);
  }
  PROCESS_SWITCH(RecoilJets, processJetsGeoMatching, "process matching of MC jets using Geo criterion (no weight; MB events)", false);

  //___________________________
  void processJetsGeoPtMatching(CollRhoDetIt const& collision,
                                CollRhoPartTbl const&,
                                TrackTbl const& tracksPerColl,
                                MatchedChJetsDetToPartTbl const& mcChJetsDetPerColl,
                                MatchedChJetsPartToDetTbl const& mcChJetsPart)
  {
    // Skip detector level collisions
    if (skipEvent(collision) || !collision.has_mcCollision()) {
      return;
    }

    const auto mcColl = collision.mcCollision_as<CollRhoPartTbl>();
    if (std::fabs(mcColl.posZ()) > ev.vertexZCut) {
      return;
    }

    const auto partLevelCollRho = mcColl.rho();

    // Slice for mc part level jets associated to a given mcCollisionId
    const auto mcCollisionId = collision.mcCollisionId();
    const auto mcChJetsPartPerMcCollision = mcChJetsPart.sliceBy(partJetsByMcCollision, mcCollisionId); // signature: (__column to slice___, __index__)

    fillMatchedGeoPtHistograms(collision, mcChJetsPartPerMcCollision, mcChJetsDetPerColl, tracksPerColl, partLevelCollRho);
  }
  PROCESS_SWITCH(RecoilJets, processJetsGeoPtMatching, "process matching of MC jets using Geo+Pt criteria (no weight; MB events)", false);

  //_________________________________
  void processJetsGeoMatchingWeighted(CollRhoOutlierDetIt const& collision,
                                      CollRhoOutlierPartTbl const&,
                                      TrackTbl const& tracksPerColl,
                                      MatchedChJetsDetToPartTbl const& mcChJetsDetPerColl,
                                      MatchedChJetsPartToDetTbl const& mcChJetsPart)
  {
    // Skip detector level collisions
    if (skipEvent(collision) || collision.isOutlier() || !collision.has_mcCollision()) {
      return;
    }

    const auto mcColl = collision.mcCollision_as<CollRhoOutlierPartTbl>();
    if (std::fabs(mcColl.posZ()) > ev.vertexZCut) {
      return;
    }

    const auto partLevelCollRho = mcColl.rho();
    const auto weight = mcColl.weight();

    // Slice for mc part level jets associated to a given mcCollisionId
    const auto mcCollisionId = collision.mcCollisionId();
    const auto mcChJetsPartPerMcCollision = mcChJetsPart.sliceBy(partJetsByMcCollision, mcCollisionId); // signature: (__column to slice___, __index__)

    fillMatchedGeoHistograms(collision, mcChJetsPartPerMcCollision, mcChJetsDetPerColl, tracksPerColl, partLevelCollRho, weight);
  }
  PROCESS_SWITCH(RecoilJets, processJetsGeoMatchingWeighted, "process matching of MC jets using Geo criterion (weighted JJ)", false);

  //___________________________________
  void processJetsGeoPtMatchingWeighted(CollRhoOutlierDetIt const& collision,
                                        CollRhoOutlierPartTbl const&,
                                        TrackTbl const& tracksPerColl,
                                        MatchedChJetsDetToPartTbl const& mcChJetsDetPerColl,
                                        MatchedChJetsPartToDetTbl const& mcChJetsPart)
  {
    // Skip detector level collisions
    if (skipEvent(collision) || collision.isOutlier() || !collision.has_mcCollision()) {
      return;
    }

    auto mcColl = collision.mcCollision_as<CollRhoOutlierPartTbl>();
    if (std::fabs(mcColl.posZ()) > ev.vertexZCut) {
      return;
    }

    auto partLevelCollRho = mcColl.rho();
    auto weight = mcColl.weight();

    // Slice for mc part level jets associated to a given mcCollisionId
    auto mcCollisionId = collision.mcCollisionId();
    auto mcChJetsPartPerMcCollision = mcChJetsPart.sliceBy(partJetsByMcCollision, mcCollisionId); // signature: (__column to slice___, __index__)

    fillMatchedGeoPtHistograms(collision, mcChJetsPartPerMcCollision, mcChJetsDetPerColl, tracksPerColl, partLevelCollRho, weight);
  }
  PROCESS_SWITCH(RecoilJets, processJetsGeoPtMatchingWeighted, "process matching of MC jets using Geo+Pt criteria (weighted JJ)", false);

  //=============================================================================
  // Event Activity analysis in OO and pp collisions (raw and MC detector level (no weight; MB events))
  //=============================================================================
  void processEventActivity(EvMultZDCDataIt const& collision)
  {
    if (skipEvent(collision)) {
      return;
    }

    fillMultiplicityHistograms(collision);
  }
  PROCESS_SWITCH(RecoilJets, processEventActivity, "process event activity in raw data and MC det. level (no weight; MB events)", false);

  //_________________________________________
  void processEventActivityMCDetLevelWeighted(EvMultOutlierZDCDetIt const& collision,
                                              aod::JetMcCollisions const&)
  {
    if (skipEvent(collision) || collision.isOutlier() || !collision.has_mcCollision()) {
      return;
    }

    auto weight = collision.mcCollision().weight();
    fillMultiplicityHistograms(collision, weight);
  }
  PROCESS_SWITCH(RecoilJets, processEventActivityMCDetLevelWeighted, "process event activity in MC det. level events (weighted JJ)", false);

  //=============================================================================
  // Event Activity analysis in OO and pp collisions at Particle level
  //=============================================================================
  void processEventActivityMCPartLevel(CollPartIt const& collision)
  {
    if (skipMCEvent(collision)) {
      return;
    }

    fillMultiplicityHistogramsMCPartLevel(collision);
  }
  PROCESS_SWITCH(RecoilJets, processEventActivityMCPartLevel, "process event activity in MC part. level events (no weight; MB events)", false);

  //__________________________________________
  void processEventActivityMCPartLevelWeighted(EvMultOutlierPartIt const& collision)
  {
    if (skipMCEvent(collision) || collision.isOutlier()) {
      return;
    }

    auto weight = collision.weight();
    fillMultiplicityHistogramsMCPartLevel(collision, weight);
  }
  PROCESS_SWITCH(RecoilJets, processEventActivityMCPartLevelWeighted, "process event activity in MC part. level events (weighted JJ)", false);

  //=============================================================================
  // Event Activity QA analysis in raw OO
  //=============================================================================
  void processEventActivitySelectionQA(CollEvSelExtendedIt const& collision,
                                       BCsRun3Tbl const&,
                                       aod::Zdcs const&)
  {
    // Base flag for event selection
    if (!collision.sel8()) {
      return;
    }

    fillEventActivitySelectionQAHistograms<BCsRun3Tbl, aod::Zdcs>(collision);
  }
  PROCESS_SWITCH(RecoilJets, processEventActivitySelectionQA, "process function for EA QA purposes in raw OO collisions", false);

  //=============================================================================
  // Di-hadron azimuthal correlation in raw and MC det. level (no weight; MB events) data
  //=============================================================================
  void processLeadingAndAssociatedTracksTask(CollDataIt const& collision,
                                             TrackTbl const& tracksPerColl)
  {
    if (skipEvent(collision)) {
      return;
    }

    fillLeadingAndAssociatedTracksTask(collision, tracksPerColl);
  }
  PROCESS_SWITCH(RecoilJets, processLeadingAndAssociatedTracksTask, "process di-hadron azimuthal correlation in raw and MC det. level (no weight; MB events) data", false);

  //=============================================================================
  // Estimation of bkgd fluctuations
  //=============================================================================
  void processBkgdFluctuations(CollRhoDataIt const& collision,
                               TrackTbl const& tracksPerColl,
                               ChJetsDataTbl const& chJetsPerColl)
  {
    if (skipEvent(collision)) {
      return;
    }

    fillBkgdFluctuations(collision, chJetsPerColl, tracksPerColl);
  }
  PROCESS_SWITCH(RecoilJets, processBkgdFluctuations, "process raw data to estimate bkgd fluctuations", false);

  //____________________________________
  void processBkgdFluctuationsMCDetLevel(CollRhoDataIt const& collision,
                                         TrackTbl const& tracksPerColl,
                                         ChJetsDetTbl const& chJetsPerColl)
  {
    if (skipEvent(collision)) {
      return;
    }

    fillBkgdFluctuations(collision, chJetsPerColl, tracksPerColl);
  }
  PROCESS_SWITCH(RecoilJets, processBkgdFluctuationsMCDetLevel, "process MC det. level (no weight; MB events) data to estimate bkgd fluctuations", false);

  //____________________________________________
  void processBkgdFluctuationsMCDetLevelWeighted(CollRhoOutlierDetIt const& collision,
                                                 aod::JetMcCollisions const&,
                                                 TrackTbl const& tracksPerColl,
                                                 ChJetsDetTbl const& chJetsPerColl)
  {
    if (skipEvent(collision) || collision.isOutlier() || !collision.has_mcCollision()) {
      return;
    }

    auto weight = collision.mcCollision().weight();
    fillBkgdFluctuations(collision, chJetsPerColl, tracksPerColl, weight);
  }
  PROCESS_SWITCH(RecoilJets, processBkgdFluctuationsMCDetLevelWeighted, "process MC det. level (weighted JJ) data to estimate bkgd fluctuations", false);

  //_____________________________________
  void processBkgdFluctuationsMCPartLevel(CollRhoPartIt const& collision,
                                          PartTbl const& particlesPerColl,
                                          ChJetsPartTbl const& chJetsPerColl)
  {
    if (skipMCEvent(collision)) {
      return;
    }

    fillBkgdFluctuationsMCPartLevel(collision, chJetsPerColl, particlesPerColl);
  }
  PROCESS_SWITCH(RecoilJets, processBkgdFluctuationsMCPartLevel, "process MC part. level (no weight; MB events) data to estimate bkgd fluctuations", false);

  //_____________________________________________
  void processBkgdFluctuationsMCPartLevelWeighted(CollRhoOutlierPartIt const& collision,
                                                  PartTbl const& particlesPerColl,
                                                  ChJetsPartTbl const& chJetsPerColl)
  {
    if (skipMCEvent(collision) || collision.isOutlier()) {
      return;
    }

    auto weight = collision.weight();
    fillBkgdFluctuationsMCPartLevel(collision, chJetsPerColl, particlesPerColl, weight);
  }
  PROCESS_SWITCH(RecoilJets, processBkgdFluctuationsMCPartLevelWeighted, "process MC part. level (weighted JJ) data to estimate bkgd fluctuations", false);

  //=============================================================================
  // Pt and Phi smearing of TT
  //=============================================================================
  void processTTSmearingPtPhi(CollDetIt const& collision,
                              TrackMCLbsTbl const& tracksPerColl,
                              aod::JetParticles const&)
  {

    // Skip detector level collisions
    if (skipEvent(collision)) {
      return;
    }

    fillTTSmearingPtPhi<aod::JetParticles>(collision, tracksPerColl);
  }
  PROCESS_SWITCH(RecoilJets, processTTSmearingPtPhi, "process MC data (no weight; MB events) to estimate pT and phi smearing of TT", false);

  //_________________________________
  void processTTSmearingPtPhiWeighted(CollOutlierDetIt const& collision,
                                      aod::JetMcCollisions const&,
                                      TrackMCLbsTbl const& tracksPerColl,
                                      aod::JetParticles const&)
  {

    // Skip detector level collisions
    if (skipEvent(collision) || collision.isOutlier() || !collision.has_mcCollision()) {
      return;
    }

    auto weight = collision.mcCollision().weight();
    fillTTSmearingPtPhi<aod::JetParticles>(collision, tracksPerColl, weight);
  }
  PROCESS_SWITCH(RecoilJets, processTTSmearingPtPhiWeighted, "process MC data (weighted JJ) to estimate pT and phi smearing of TT", false);

  //_________________________________
  void processTrackingEfficiency(CollDetIt const& collision,
                                 aod::JetMcCollisions const&,
                                 TrackMCLbsTbl const& tracksPerColl,
                                 aod::JetParticles const& particles)
  {
    // Skip detector level collision
    if (skipEvent(collision) || !collision.has_mcCollision()) {
      return;
    }

    fillTrackRecoEff<aod::JetMcCollisions>(collision, tracksPerColl, particles);
  }
  PROCESS_SWITCH(RecoilJets, processTrackingEfficiency, "process MC data (no weight; MB events) to estimate track reco eff", false);

  //_________________________________
  void processTrackingEfficiencyWeighted(CollOutlierDetIt const& collision,
                                         aod::JetMcCollisions const&,
                                         TrackMCLbsTbl const& tracksPerColl,
                                         aod::JetParticles const& particles)
  {
    // Skip detector level collision
    if (skipEvent(collision) || !collision.has_mcCollision() || collision.isOutlier()) {
      return;
    }

    const auto weight = collision.mcCollision().weight();
    fillTrackRecoEff<aod::JetMcCollisions>(collision, tracksPerColl, particles, weight);
  }
  PROCESS_SWITCH(RecoilJets, processTrackingEfficiencyWeighted, "process MC data (weighted JJ) to estimate track reco eff", false);

  //=============================================================================
  // Estimate of tracking uncertainty due to ITS-TPC matching efficiency
  //=============================================================================
  void processITSTPCMatching(CollDataIt const& collision,
                             soa::Filtered<soa::Join<aod::JetTracks, aod::JTrackPIs>> const& tracksPerColl,
                             OriginalTrackTbl const&)
  {
    if (skipEvent(collision)) {
      return;
    }

    const auto ft0Metrics = getFT0Metrics(collision, ft0a.mean, ft0c.mean);
    const auto scaledFT0M = ft0Metrics.scaledFT0M;

    for (const auto& track : tracksPerColl) {
      const auto& originalTrack = track.track_as<OriginalTrackTbl>();
      fillITSTPCMatchingData(originalTrack, scaledFT0M);
    }
  }
  PROCESS_SWITCH(RecoilJets, processITSTPCMatching, "process raw data to estimate ITS-TPC matching efficiency", false);

  //_________________________________
  void processITSTPCMatchingMC(CollDataIt const& collision,
                               soa::Filtered<soa::Join<aod::JetTracksMCD, aod::JTrackPIs>> const& tracksPerColl,
                               OriginalTrackTbl const&,
                               aod::JetParticles const&)
  {
    if (skipEvent(collision)) {
      return;
    }

    const auto ft0Metrics = getFT0Metrics(collision, ft0a.mean, ft0c.mean);
    const auto scaledFT0M = ft0Metrics.scaledFT0M;

    for (const auto& track : tracksPerColl) {
      if (!track.has_mcParticle()) {
        continue;
      }

      const auto particle = track.mcParticle();
      auto* pdgParticle = pdg->GetParticle(particle.pdgCode());

      // Exclude neutral particle
      if (!pdgParticle || (static_cast<int8_t>(pdgParticle->Charge()) == 0)) {
        continue;
      }

      const auto& originalTrack = track.track_as<OriginalTrackTbl>();
      fillITSTPCMatchingMC(originalTrack, particle, scaledFT0M);
    }
  }
  PROCESS_SWITCH(RecoilJets, processITSTPCMatchingMC, "process MC data (no weight; MB events) to estimate ITS-TPC matching efficiency", false);

  //_________________________________
  void processITSTPCMatchingMCWeighted(CollOutlierDetIt const& collision,
                                       aod::JetMcCollisions const&,
                                       soa::Filtered<soa::Join<aod::JetTracksMCD, aod::JTrackPIs>> const& tracksPerColl,
                                       OriginalTrackTbl const&,
                                       aod::JetParticles const&)
  {
    if (skipEvent(collision) || !collision.has_mcCollision() || collision.isOutlier()) {
      return;
    }

    const auto weight = collision.mcCollision().weight();
    const auto ft0Metrics = getFT0Metrics(collision, ft0a.mean, ft0c.mean);
    const auto scaledFT0M = ft0Metrics.scaledFT0M;

    for (const auto& track : tracksPerColl) {

      // Require notBadMcTrack without applying global or quality track selection
      if (!jetderiveddatautilities::selectTrack(track, -1) || !track.has_mcParticle()) {
        continue;
      }

      const auto particle = track.mcParticle();
      auto* pdgParticle = pdg->GetParticle(particle.pdgCode());

      if (!pdgParticle || (static_cast<int8_t>(pdgParticle->Charge()) == 0)) {
        continue;
      }

      const auto& originalTrack = track.track_as<OriginalTrackTbl>();
      fillITSTPCMatchingMC(originalTrack, particle, scaledFT0M, weight);
    }
  }
  PROCESS_SWITCH(RecoilJets, processITSTPCMatchingMCWeighted, "process MC data (weighted JJ) to estimate ITS-TPC matching efficiency", false);

  //------------------------------------------------------------------------------
  // Auxiliary functions
  template <typename Collision>
  bool skipEvent(const Collision& coll)
  {
    /// \brief: trigger cut is needed for pp data
    return !jetderiveddatautilities::selectCollision(coll, eventSelectionBits, ev.skipMBGapEvents, rct.enable, rct.label, rct.rejectLimitedAcceptance, rct.requireZDC) || !jetderiveddatautilities::selectTrigger(coll, triggerMaskBits);
  }

  template <typename Collision>
  bool skipMCEvent(const Collision& coll)
  {
    return !jetderiveddatautilities::selectCollision(coll, eventSelectionBits, ev.skipMBGapEvents, rct.enable, rct.label, rct.rejectLimitedAcceptance, rct.requireZDC);
  }

  template <typename Track>
  bool skipTrack(const Track& track)
  {
    return !jetderiveddatautilities::selectTrack(track, trackSelection);
  }

  template <typename Particle>
  bool skipParticle(const Particle& particle)
  {
    auto* pdgParticle = pdg->GetParticle(particle.pdgCode());
    if (!pdgParticle) {
      return true;
    }
    const bool bParticleNeutral = (static_cast<int8_t>(pdgParticle->Charge()) == 0);
    return bParticleNeutral || !particle.isPhysicalPrimary();
  }

  template <typename Jet>
  std::tuple<double, bool> isRecoilJet(const Jet& chJet, double phiTT)
  {
    double dphi = std::fabs(RecoDecay::constrainAngle(chJet.phi() - phiTT, -constants::math::PI));
    return {dphi, (constants::math::PI - tt.recoilRegion) < dphi};
  }

  double getPhiTT(const std::vector<double>& vPhiOfTT)
  {
    auto iTrig = randGen->Integer(vPhiOfTT.size());
    return vPhiOfTT[iTrig];
  }

  FT0Metrics makeFT0Metrics(float multFT0A,
                            float multFT0C,
                            float meanFT0A,
                            float meanFT0C)
  {
    FT0Metrics values;
    values.multFT0A = multFT0A;
    values.multFT0C = multFT0C;
    values.multFT0M = multFT0A + multFT0C;
    values.scaledFT0A = getScaledFT0(values.multFT0A, meanFT0A);
    values.scaledFT0C = getScaledFT0(values.multFT0C, meanFT0C);
    values.scaledFT0M = getScaledFT0M(values.scaledFT0A, values.scaledFT0C);
    return values;
  }

  template <typename Collision>
  FT0Metrics getFT0Metrics(const Collision& collision,
                           float meanFT0A,
                           float meanFT0C)
  {
    return makeFT0Metrics(collision.multFT0A(), collision.multFT0C(), meanFT0A, meanFT0C);
  }

  float getScaledFT0(const float& multFT0, const float& meanFT0)
  {
    if (meanFT0 == 0.f) {
      LOGF(fatal, "FT0 mean is 0. This would cause division by zero. Use a non-zero mean (or keep -1 when scaling is not required).");
    }
    return multFT0 / meanFT0;
  }

  float getScaledFT0M(const float& scaledMultFT0A, const float& scaledMultFT0C)
  {
    return 0.5 * (scaledMultFT0A + scaledMultFT0C);
  }

  template <typename Tracks, typename Jet>
  bool isJetWithHighPtConstituent(Jet const& chJet)
  {
    bool bIsJetWithHighPtConstituent = false;
    for (const auto& chJetConstituent : chJet.template tracks_as<Tracks>()) {
      if (chJetConstituent.pt() > jets.constituentPtMax) {
        bIsJetWithHighPtConstituent = true;
        break;
      }
    }
    return bIsJetWithHighPtConstituent;
  }

  template <typename Jet, typename Track>
  bool isTrackInJet(Jet const& chJet, Track const& track)
  {
    for (auto const& constituentId : chJet.tracksIds()) {
      if (constituentId == track.globalIndex()) {
        return true;
      }
    }
    return false;
  }

  template <typename histo>
  int getBinNumberOnYaxisForGivenRun(const std::shared_ptr<histo>& histogram, int runNumber)
  {
    int nBins = histogram->GetYaxis()->GetNbins();
    int binNumber = -1;

    for (int iBin = 1; iBin <= nBins; ++iBin) {
      const char* binLabel = histogram->GetYaxis()->GetBinLabel(iBin);
      if (std::stoi(binLabel) == runNumber) {
        binNumber = iBin;
        break;
      }
    }

    if (binNumber == -1) { // No bin found
      return 0;
    }

    return binNumber;
  }

  template <typename JTracksTable>
  std::vector<double> getPhiOfAllTTsigCandidates(JTracksTable const& tracks)
  {
    std::vector<double> vPhiOfTT;

    for (const auto& track : tracks) {
      if (skipTrack(track)) {
        continue;
      }

      // Search for TT_Sig candidate
      const auto ptTTsigMin = tt.sigPtRange->at(0);
      const auto ptTTsigMax = tt.sigPtRange->at(1);
      if (track.pt() > ptTTsigMin && track.pt() < ptTTsigMax) {
        vPhiOfTT.emplace_back(track.phi());
      }
    }
    return vPhiOfTT;
  }

  template <typename typeHist>
  void setBinLabelsYZAxes(const std::shared_ptr<typeHist>& histPointer,
                          const std::vector<const char*>& yAxis,
                          const std::vector<const char*>& zAxis)
  {
    const int nRunsOO = yAxis.size();
    const int nEvSelFlags = zAxis.size();
    for (int iRun = 0; iRun < nRunsOO; ++iRun) {
      histPointer->GetYaxis()->SetBinLabel(iRun + 1, yAxis[iRun]);
    }

    const int dimOf2DHist = 2;
    bool isHist2D = histPointer->GetDimension() == dimOf2DHist;
    if (isHist2D) {
      return;
    }

    for (int iFlag = 0; iFlag < nEvSelFlags; ++iFlag) {
      histPointer->GetZaxis()->SetBinLabel(iFlag + 1, zAxis[iFlag]);
    }
  }

  template <typename MassiveA, typename MassiveB>
  std::unordered_set<int32_t> intersectMatchIds(MassiveA const& geoIds, MassiveB const& ptIds)
  {
    std::unordered_set<int32_t> geoSet;
    geoSet.reserve(geoIds.size());
    for (const auto& id : geoIds) {
      if (id >= 0) {
        geoSet.insert(id);
      }
    }

    std::unordered_set<int32_t> bothSet;
    bothSet.reserve(std::min(geoIds.size(), ptIds.size()));
    for (const auto& id : ptIds) {
      if (id >= 0 && geoSet.contains(id)) {
        bothSet.insert(id);
      }
    }
    return bothSet;
  }

  // Check whether scaled FT0 belongs to the requested EA interval
  bool isInEAInterval(float scaledFT0,
                      const std::vector<double>& ft0Edges,
                      EAInterval eaInterval)
  {
    switch (eaInterval) {
      case kMB:
        return true;

      case kEA0_20:
        return scaledFT0 >= ft0Edges[kEA20] &&
               scaledFT0 < ft0Edges[kEA0];

      case kEA0_10:
        return scaledFT0 >= ft0Edges[kEA10] &&
               scaledFT0 < ft0Edges[kEA0];

      case kEA20_40:
        return scaledFT0 >= ft0Edges[kEA40] &&
               scaledFT0 < ft0Edges[kEA20];

      case kEA60_80:
        return scaledFT0 >= ft0Edges[kEA80] &&
               scaledFT0 < ft0Edges[kEA60];

      case kEA50_100:
        return scaledFT0 >= ft0Edges[kEA100] &&
               scaledFT0 < ft0Edges[kEA50];

      case kEA80_100:
        return scaledFT0 >= ft0Edges[kEA100] &&
               scaledFT0 < ft0Edges[kEA80];
    }
    return false;
  }
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<RecoilJets>(cfgc)};
}
