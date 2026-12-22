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
/// \file forwardCorrelationsProducer.cxx
///
/// \brief producer of the forward correlations derived data model (TPC/MFT/FT0A/FT0C)
/// \author Alexian Lejeune <alexian.lejeune@cern.ch>, Czech Technical University in Prague
///
/// This file is split into two tasks:
///   - ForwardCorrelationsCollisionProducer: produces ForwardDerivedCollisions
///   - ForwardCorrelationsTrackProducer:     produces all track/FT0 tables
///
/// DPL guarantees ForwardCorrelationsCollisionProducer completes its full
/// time-frame processing before ForwardCorrelationsTrackProducer starts,
/// because the latter subscribes to ForwardDerivedCollisions produced by the former.
///
/// Within ForwardCorrelationsTrackProducer, processAABuildMap (name starts with 'AA')
/// runs before processCentralTracks/processFt0a/processFt0c/processMftTracks
/// due to alphabetical ordering, and rebuilds collisionIndexMap from
/// the already-complete ForwardDerivedCollisions table.
///
/// processAABuildMap is set to true by default and MUST remain enabled
/// whenever any other process function in ForwardCorrelationsTrackProducer is enabled.
/// =============================================================================

#include "PWGCF/TwoParticleCorrelations/DataModel/forwardCorrelationsDerived.h"
#include "PWGMM/Mult/DataModel/bestCollisionTable.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/Core/RecoDecay.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CCDB/CcdbApi.h>
#include <CommonConstants/MathConstants.h>
#include <DetectorsCommonDataFormats/AlignParam.h>
#include <FT0Base/Geometry.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/runDataProcessing.h>
#include <MathUtils/Utils.h>

#include <TH1.h>

#include <sys/types.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <string>
#include <unordered_map>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::aod::track;
using namespace o2::constants::math;

enum FITIndex {
  isFT0A = 0,
  isFT0C = 1
};

enum FT0InnerOrOuter {
  FT0Error,
  FT0InnerRing,
  FT0OuterRing,
  NFT0InnerOrOuterSteps
};

enum FT0DetectorChannels {
  FT0AInnerRingMin = 0,
  FT0AInnerRingMax = 31,
  FT0AOuterRingMin = 32,
  FT0AOuterRingMax = 95,
  FT0CInnerRingMin = 96,
  FT0CInnerRingMax = 143,
  FT0COuterRingMin = 144,
  FT0COuterRingMax = 207
};

enum MultiplicityEstimators {
  MultNTracksPV = 0,
  MultNumContrib,
  MultFT0C,
  MultFT0M
};

enum CentralityEstimators {
  CentFT0C = 0,
  CentFT0CVariant1,
  CentFT0M
};

auto static constexpr MinFt0cCell = 96;
auto static constexpr TotFt0Channels = 208;

// ============================================================
// Task 1: ForwardCorrelationsCollisionProducer
// Produces ForwardDerivedCollisions, including origGlobalIndex so that
// ForwardCorrelationsTrackProducer can rebuild the collision index map.
// ============================================================
struct ForwardCorrelationsCollisionProducer {

  struct : ConfigurableGroup {
    std::string prefix = "ConfigCcdb_group";
    Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "Address of the CCDB to browse"};
    Configurable<int64_t> noLaterThan{"noLaterThan", std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count(), "Latest acceptable timestamp of creation for the object"};
  } configCcdb;

  struct : ConfigurableGroup {
    std::string prefix = "ConfigTask_group";
    Configurable<bool> removeQa{"removeQa", false, "Remove all QA histograms, keep only the derived tables"};
  } configTask;

  struct : ConfigurableGroup {
    std::string prefix = "ConfigCollision_group";
    Configurable<int> centralityEstimator{"centralityEstimator", 0, "0: centFT0C, 1: CentFT0CVariant1, 2: centFT0M"};
    Configurable<int> multiplicityEstimator{"multiplicityEstimator", 0, "0: multNTracksPV, 1: numContrib, 2: multFT0C, 3: multFT0M"};
    Configurable<bool> useMultiplicityFromTracks{"useMultiplicityFromTracks", false, "Use multiplicity from counting central tracks instead of the chosen estimator"};
    Configurable<bool> useEfficiencyCorrection{"useEfficiencyCorrection", false, "Choose to use or not use Nch efficiency correction for multiplicityCorrected"};
    Configurable<std::string> loadEfficienciesForNch{"loadEfficienciesForNch", "", "Ccdb path to Nch estimation efficiency correction"};
    Configurable<std::string> loadCentralityWeight{"loadCentralityWeight", "", "Ccdb path to centrality weight correction"};
    Configurable<bool> isApplyGoodItsLayersAll{"isApplyGoodItsLayersAll", false, "Enable GoodITSLayersAll"};
    Configurable<bool> isApplyGoodZvtxFT0vsPV{"isApplyGoodZvtxFT0vsPV", false, "Enable GoodZvtxFT0vsPV cut"};
    Configurable<bool> isApplyNoCollInRofStandard{"isApplyNoCollInRofStandard", false, ""};
    Configurable<bool> isApplyNoCollInRofStrict{"isApplyNoCollInRofStrict", false, ""};
    Configurable<bool> isApplyNoCollInTimeRangeStandard{"isApplyNoCollInTimeRangeStandard", false, ""};
    Configurable<bool> isApplyNoCollInTimeRangeStrict{"isApplyNoCollInTimeRangeStrict", false, ""};
    Configurable<bool> isApplyNoHighMultCollInPrevRof{"isApplyNoHighMultCollInPrevRof", false, ""};
    Configurable<bool> isApplySameBunchPileup{"isApplySameBunchPileup", false, "Enable SameBunchPileup cut"};
    Configurable<float> zVertexMax{"zVertexMax", 10.0f, "Accepted z-vertex range"};
  } configCollision;

  struct : ConfigurableGroup {
    std::string prefix = "ConfigCentral_group";
    Configurable<float> etaCentralTrackMax{"etaCentralTrackMax", 0.8f, "max. eta of central tracks"};
    Configurable<float> ptCentralTrackMin{"ptCentralTrackMin", 0.2f, "min. pT of central tracks"};
    Configurable<float> ptCentralTrackMax{"ptCentralTrackMax", 10.0f, "max. pT of central tracks"};
  } configCentral;

  struct : ConfigurableGroup {
    std::string prefix = "ConfigAxis_group";
    ConfigurableAxis axisVertex{"axisVertex", {20, -10, 10}, "vertex axis for histograms"};
    ConfigurableAxis axisMultiplicity{"axisMultiplicity", {VARIABLE_WIDTH, 0, 5, 10, 20, 30, 40, 50, 100.1}, "multiplicity axis for histograms"};
    ConfigurableAxis axisCentrality{"axisCentrality", {VARIABLE_WIDTH, 0, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100}, "centrality axis for histograms"};
    ConfigurableAxis axisRunNumber{"axisRunNumber", {100, 500000, 600000}, "run number axis for QA histograms"};
    ConfigurableAxis axisTimestamp{"axisTimestamp", {100, 1.6e12, 1.8e12}, "timestamp (ms) axis for QA histograms"};
  } configAxis;

  Service<o2::ccdb::BasicCCDBManager> ccdb{};
  TH1D* mEfficiencyNch = nullptr;
  TH1D* mCentralityWeight = nullptr;
  bool areCorrectionsLoaded = false;

  HistogramRegistry registry{"registry"};
  Produces<aod::ForwardDerivedCollisions> forwardDerivedCollision;

  using FilteredCollisionsWSelMult = soa::Filtered<soa::Join<aod::Collisions, aod::EvSels, aod::Mults, aod::CentFT0Cs, aod::CentFT0CVariant1s, aod::CentFT0Ms>>;
  using FilteredTracksWDcaSel = soa::Join<aod::Tracks, aod::TracksDCA, aod::TrackSelection, aod::TracksExtra>;

  Filter collisionVtxZFilter = nabs(aod::collision::posZ) < configCollision.zVertexMax;

  void init(InitContext&)
  {
    ccdb->setURL(configCcdb.ccdbUrl);
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    ccdb->setCreatedNotAfter(std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count());

    if (!configTask.removeQa) {
      registry.add("hVtxZ", "v_{z} (cm)", {HistType::kTH1D, {configAxis.axisVertex}});
      registry.add("hNTracks", "", {HistType::kTH1F, {configAxis.axisMultiplicity}});
      registry.add("hMultiplicity", "", {HistType::kTH1D, {configAxis.axisMultiplicity}});
      registry.add("hMultiplicityCorrected", "", {HistType::kTH1D, {configAxis.axisMultiplicity}});
      registry.add("hCentrality", "", {HistType::kTH1D, {configAxis.axisCentrality}});
      registry.add("hCentralityWeighted", "", {HistType::kTH2D, {configAxis.axisCentrality, {100, 0, 2}}});
      registry.add("hCollisionRunNumber", "", {HistType::kTH1D, {configAxis.axisRunNumber}});
      registry.add("hCollisionTimestamp", "", {HistType::kTH1D, {configAxis.axisTimestamp}});
    }
  }

  // =========================
  //      Helper functions
  // =========================

  template <typename TCollision>
  float getMultiplicityEstimator(TCollision const& collision, bool fillHistograms)
  {
    float multiplicity = 0.f;
    switch (configCollision.multiplicityEstimator) {
      case MultiplicityEstimators::MultNTracksPV:
        multiplicity = collision.multNTracksPV();
        break;
      case MultiplicityEstimators::MultNumContrib:
        multiplicity = collision.numContrib();
        break;
      case MultiplicityEstimators::MultFT0C:
        multiplicity = collision.multFT0C();
        break;
      case MultiplicityEstimators::MultFT0M:
        multiplicity = collision.multFT0M();
        break;
      default:
        multiplicity = collision.multNTracksPV();
        break;
    }
    if (fillHistograms && !configTask.removeQa) {
      registry.fill(HIST("hMultiplicity"), multiplicity);
    }
    return multiplicity;
  }

  template <typename TCollision>
  float getCentralityEstimator(TCollision const& collision, bool fillHistograms)
  {
    float centrality = 0.f;
    switch (configCollision.centralityEstimator) {
      case CentralityEstimators::CentFT0C:
        centrality = collision.centFT0C();
        break;
      case CentralityEstimators::CentFT0CVariant1:
        centrality = collision.centFT0CVariant1();
        break;
      case CentralityEstimators::CentFT0M:
        centrality = collision.centFT0M();
        break;
      default:
        centrality = collision.centFT0C();
        break;
    }
    if (fillHistograms && !configTask.removeQa) {
      registry.fill(HIST("hCentrality"), centrality);
    }
    return centrality;
  }

  template <typename TTracks>
  float getCorrectedMultiplicity(TTracks const& tracks)
  {
    float trackCounter = 0.f;
    for (auto const& track : tracks) {
      if (std::abs(track.eta()) > configCentral.etaCentralTrackMax || track.pt() <= configCentral.ptCentralTrackMin || track.pt() >= configCentral.ptCentralTrackMax) {
        continue;
      }
      auto weightMultiplicity = 1.0f;
      if (configCollision.useEfficiencyCorrection && mEfficiencyNch) {
        int ptBin = mEfficiencyNch->FindBin(track.pt());
        float efficiencyNch = mEfficiencyNch->GetBinContent(ptBin);
        if (efficiencyNch != 0) {
          weightMultiplicity = 1.f / efficiencyNch;
        }
      }
      trackCounter += weightMultiplicity;
    }
    if (!configTask.removeQa) {
      registry.fill(HIST("hMultiplicityCorrected"), trackCounter);
    }
    return trackCounter;
  }

  bool getCentralityWeight(float& weightCent, float centrality)
  {
    float weight = 1.;
    if (mCentralityWeight) {
      weight = mCentralityWeight->GetBinContent(mCentralityWeight->FindBin(centrality));
    }
    if (weight == 0) {
      return false;
    }
    if (!configTask.removeQa) {
      registry.fill(HIST("hCentralityWeighted"), centrality, weight);
    }
    weightCent = weight;
    return true;
  }

  void loadEfficiencyCorrection(uint64_t timestamp)
  {
    if (areCorrectionsLoaded) {
      return;
    }
    if (!configCollision.loadEfficienciesForNch.value.empty()) {
      mEfficiencyNch = ccdb->getForTimeStamp<TH1D>(configCollision.loadEfficienciesForNch, timestamp);
      if (!mEfficiencyNch) {
        LOGF(fatal, "Could not load efficiency histogram for Nch estimator from %s", configCollision.loadEfficienciesForNch.value.c_str());
      }
    }
    if (!configCollision.loadCentralityWeight.value.empty()) {
      mCentralityWeight = ccdb->getForTimeStamp<TH1D>(configCollision.loadCentralityWeight, timestamp);
      if (!mCentralityWeight) {
        LOGF(fatal, "Could not load centrality weight correction from %s", configCollision.loadCentralityWeight.value.c_str());
      }
    }
    areCorrectionsLoaded = true;
  }

  template <typename TCollision>
  bool isAcceptedCollision(TCollision const& collision)
  {
    if (!collision.sel8()) {
      return false;
    }
    if (configCollision.isApplySameBunchPileup && !collision.selection_bit(o2::aod::evsel::kNoSameBunchPileup)) {
      return false;
    }
    if (configCollision.isApplyGoodItsLayersAll && !collision.selection_bit(o2::aod::evsel::kIsGoodITSLayersAll)) {
      return false;
    }
    if (configCollision.isApplyGoodZvtxFT0vsPV && !collision.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV)) {
      return false;
    }
    if (configCollision.isApplyNoCollInRofStandard && !collision.selection_bit(o2::aod::evsel::kNoCollInRofStandard)) {
      return false;
    }
    if (configCollision.isApplyNoCollInRofStrict && !collision.selection_bit(o2::aod::evsel::kNoCollInRofStrict)) {
      return false;
    }
    if (configCollision.isApplyNoCollInTimeRangeStandard && !collision.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStandard)) {
      return false;
    }
    if (configCollision.isApplyNoCollInTimeRangeStrict && !collision.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStrict)) {
      return false;
    }
    if (configCollision.isApplyNoHighMultCollInPrevRof && !collision.selection_bit(o2::aod::evsel::kNoHighMultCollInPrevRof)) {
      return false;
    }
    return true;
  }

  // =========================
  //      Process functions
  // =========================

  void processCollision(FilteredCollisionsWSelMult::iterator const& collision,
                        FilteredTracksWDcaSel const& tracks,
                        aod::BCsWithTimestamps const&)
  {
    if (!isAcceptedCollision(collision)) {
      return;
    }

    auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
    loadEfficiencyCorrection(bc.timestamp());

    if (!configTask.removeQa) {
      registry.fill(HIST("hVtxZ"), collision.posZ());
      registry.fill(HIST("hNTracks"), tracks.size());
      registry.fill(HIST("hCollisionRunNumber"), bc.runNumber());
      registry.fill(HIST("hCollisionTimestamp"), bc.timestamp());
    }

    float multiplicity = configCollision.useMultiplicityFromTracks ? static_cast<float>(tracks.size()) : getMultiplicityEstimator(collision, true);
    float multiplicityCorrected = getCorrectedMultiplicity(tracks);
    float centrality = getCentralityEstimator(collision, true);
    float centralityWeight = 1.f;
    getCentralityWeight(centralityWeight, centrality);

    // collision.globalIndex() is stored as origGlobalIndex so that
    // ForwardCorrelationsTrackProducer::processAABuildMap can rebuild the map.
    forwardDerivedCollision(bc.runNumber(), collision.posZ(), multiplicity, multiplicityCorrected, centrality, centralityWeight, bc.timestamp(), collision.globalIndex());
  }
  PROCESS_SWITCH(ForwardCorrelationsCollisionProducer, processCollision, "Produce the forwardDerivedCollisions table", false);
};

// ============================================================
// Task 2: ForwardCorrelationsTrackProducer
// Produces ForwardDerivedCentralTracks, ForwardDerivedMftTracks,
// ForwardDerivedFt0aPseudoTracks, ForwardDerivedFt0cPseudoTracks.
// ============================================================
struct ForwardCorrelationsTrackProducer {

  struct : ConfigurableGroup {
    std::string prefix = "ConfigCcdb_group";
    Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "Address of the CCDB to browse"};
    Configurable<int64_t> noLaterThan{"noLaterThan", std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count(), "Latest acceptable timestamp of creation for the object"};
  } configCcdb;

  struct : ConfigurableGroup {
    std::string prefix = "ConfigCentral_group";
    Configurable<float> dcaZCentralTrackMax{"dcaZCentralTrackMax", 0.2f, "max dcaZ of central tracks"};
    Configurable<float> etaCentralTrackMax{"etaCentralTrackMax", 0.8f, "max. eta of central tracks"};
    Configurable<float> maxChi2ItsClusters{"maxChi2ItsClusters", 36.f, "max chi2 per ITS clusters"};
    Configurable<float> maxChi2TpcClusters{"maxChi2TpcClusters", 2.5f, "max chi2 per TPC clusters"};
    Configurable<float> minItsClusters{"minItsClusters", 5.0f, "cut for minimum ITS clusters"};
    Configurable<float> minTpcClusters{"minTpcClusters", 50.0f, "cut for minimum TPC clusters"};
    Configurable<float> minTpcCrossedRows{"minTpcCrossedRows", 70.0f, "cut for minimum TOC crossed rows"};
    Configurable<float> ptCentralTrackMin{"ptCentralTrackMin", 0.2f, "min. pT of central tracks"};
    Configurable<float> ptCentralTrackMax{"ptCentralTrackMax", 10.0f, "max. pT of central tracks"};
    Configurable<bool> useGlobalTrack{"useGlobalTrack", true, "if true, use global tracks for central tracks"};
  } configCentral;

  struct : ConfigurableGroup {
    std::string prefix = "ConfigTask_group";
    Configurable<bool> removeQa{"removeQa", false, "Remove all QA histograms, keep only the derived tables"};
  } configTask;

  struct : ConfigurableGroup {
    std::string prefix = "ConfigCollision_group";
    Configurable<bool> isApplyGoodItsLayersAll{"isApplyGoodItsLayersAll", false, "Enable GoodITSLayersAll"};
    Configurable<bool> isApplyGoodZvtxFT0vsPV{"isApplyGoodZvtxFT0vsPV", false, "Enable GoodZvtxFT0vsPV cut"};
    Configurable<bool> isApplyNoCollInRofStandard{"isApplyNoCollInRofStandard", false, ""};
    Configurable<bool> isApplyNoCollInRofStrict{"isApplyNoCollInRofStrict", false, ""};
    Configurable<bool> isApplyNoCollInTimeRangeStandard{"isApplyNoCollInTimeRangeStandard", false, ""};
    Configurable<bool> isApplyNoCollInTimeRangeStrict{"isApplyNoCollInTimeRangeStrict", false, ""};
    Configurable<bool> isApplyNoHighMultCollInPrevRof{"isApplyNoHighMultCollInPrevRof", false, ""};
    Configurable<bool> isApplySameBunchPileup{"isApplySameBunchPileup", false, "Enable SameBunchPileup cut"};
    Configurable<float> zVertexMax{"zVertexMax", 10.0f, "Accepted z-vertex range"};
  } configCollision;

  struct : ConfigurableGroup {
    std::string prefix = "ConfigMft_group";
    Configurable<bool> cutOnDcaXY{"cutOnDcaXY", true, "if true, cut on DCA XY"};
    Configurable<bool> cutOnDcaZ{"cutOnDcaZ", true, "if true, cut on DCA Z"};
    Configurable<float> etaMftTrackMax{"etaMftTrackMax", -2.4f, "Maximum value for the eta of MFT tracks when used in cut function"};
    Configurable<float> etaMftTrackMin{"etaMftTrackMin", -3.4f, "Minimum value for the eta of MFT tracks when used in cut function"};
    Configurable<float> etaMftTrackMaxFilter{"etaMftTrackMaxFilter", -2.0f, "Maximum value for the eta of MFT tracks when used in filter"};
    Configurable<float> etaMftTrackMinFilter{"etaMftTrackMinFilter", -3.9f, "Minimum value for the eta of MFT tracks when used in filter"};
    Configurable<float> maxChi2OverNdf{"maxChi2OverNdf", 50.f, "maximum chi2/ndf for MFT tracks"};
    Configurable<float> mftMaxDCAxy{"mftMaxDCAxy", 2.0f, "Cut on dcaXY for MFT tracks"};
    Configurable<float> mftMaxDCAz{"mftMaxDCAz", 0.2f, "Cut on dcaZ for MFT tracks"};
    Configurable<int> nClustersMftTrack{"nClustersMftTrack", 5, "Minimum number of clusters for the reconstruction of MFT tracks"};
    Configurable<float> phiMftTrackMin{"phiMftTrackMin", 0.1, "Minimum value for the phi of MFT tracks when used in cut function"};
    Configurable<float> ptMftTrackMax{"ptMftTrackMax", 10.0f, "max value of MFT tracks pT when used in cut function"};
    Configurable<float> ptMftTrackMin{"ptMftTrackMin", 0.2f, "min value of MFT tracks pT when used in cut function"};
    Configurable<bool> useMftChi2OverNdfCut{"useMftChi2OverNdfCut", true, "use mft track chi2/ndf cut"};
    Configurable<bool> useMftPtCut{"useMftPtCut", true, "if true, use the Mft pt function cut"};
  } configMft;

  struct : ConfigurableGroup {
    std::string prefix = "ConfigFit_group";
    Configurable<std::string> cfgGainEqPath{"cfgGainEqPath", "Analysis/EventPlane/GainEq", "CCDB path for gain equalization constants"};
    Configurable<int> cfgCorrLevel{"cfgCorrLevel", 1, "calibration step: 0 = no corr, 1 = gain corr"};
  } configFit;

  struct : ConfigurableGroup {
    std::string prefix = "ConfigAxis_group";
    ConfigurableAxis axisMultiplicity{"axisMultiplicity", {VARIABLE_WIDTH, 0, 5, 10, 20, 30, 40, 50, 100.1}, "multiplicity axis for histograms"};
    ConfigurableAxis axisAmplitudeFit{"axisAmplitudeFit", {5000, 0, 1000}, "FT0 amplitude axis"};
    ConfigurableAxis axisChID{"axisChID", {220, 0, 220}, "FIT channel ID"};
    ConfigurableAxis axisPt{"axisPt", {72, 0, 36}, "pT axis for QA histograms"};
    ConfigurableAxis axisEtaCentral{"axisEtaCentral", {100, -1, 1}, "eta axis for central-track QA histograms"};
    ConfigurableAxis axisEtaMft{"axisEtaMft", {100, -4, -2}, "eta axis for MFT-track QA histograms"};
    ConfigurableAxis axisEtaFit{"axisEtaFit", {100, -5, 5}, "eta axis for FT0 pseudo-track QA histograms"};
    ConfigurableAxis axisPhi{"axisPhi", {72, 0, TwoPI}, "phi axis for QA histograms"};
    ConfigurableAxis axisDcaXY{"axisDcaXY", {200, -2, 2}, "dcaXY axis for QA histograms"};
    ConfigurableAxis axisDcaZ{"axisDcaZ", {200, -2, 2}, "dcaZ axis for QA histograms"};
    ConfigurableAxis axisTpcNCls{"axisTpcNCls", {170, 0, 170}, "TPC number-of-clusters axis for QA histograms"};
    ConfigurableAxis axisItsNCls{"axisItsNCls", {10, 0, 10}, "ITS number-of-clusters axis for QA histograms"};
    ConfigurableAxis axisChi2NdfTpcOrIts{"axisChi2NdfTpcOrIts", {10, 0, 10}, "axis for Chi2/ndf for TPC or ITS for QA histograms"};
    ConfigurableAxis axisChi2Mft{"axisChi2Mft", {100, 0, 100}, "chi2 axis for MFT-track QA histograms"};
    ConfigurableAxis axisNClustersMft{"axisNClustersMft", {11, 0, 11}, "number-of-clusters axis for MFT-track QA histograms"};
    ConfigurableAxis axisAmbDegree{"axisAmbDegree", {21, -0.5, 20.5}, "ambiguity-degree axis for MFT-track QA histograms"};
  } configAxis;

  SliceCache cache;
  Service<o2::ccdb::BasicCCDBManager> ccdb{};
  o2::ccdb::CcdbApi ccdbApi;
  o2::ft0::Geometry ft0Det;
  std::vector<o2::detectors::AlignParam>* offsetFT0{};
  std::vector<float> cstFT0RelGain;

  std::unordered_map<int64_t, int64_t> collisionIndexMap;

  HistogramRegistry registry{"registry"};

  Produces<aod::ForwardDerivedCentralTracks> forwardDerivedCentralTrack;
  Produces<aod::ForwardDerivedMftTracks> forwardDerivedMftTrack;
  Produces<aod::ForwardDerivedFt0aPseudoTracks> forwardDerivedFt0aPseudoTrack;
  Produces<aod::ForwardDerivedFt0cPseudoTracks> forwardDerivedFt0cPseudoTrack;

  using FilteredCollisionsWSelMult = soa::Filtered<soa::Join<aod::Collisions, aod::EvSels, aod::Mults, aod::CentFT0Cs, aod::CentFT0CVariant1s, aod::CentFT0Ms>>;
  using FilteredTracksWDcaSel = soa::Join<aod::Tracks, aod::TracksDCA, aod::TrackSelection, aod::TracksExtra>;
  using FilteredMftTracks = soa::Filtered<aod::MFTTracks>;
  using Reassociated3dMftTracks = soa::SmallGroups<aod::BestCollisionsFwd3d>;

  Filter collisionVtxZFilter = nabs(aod::collision::posZ) < configCollision.zVertexMax;
  // Filter trackFilter = requireGlobalTrackInFilter();
  Filter mftTrackEtaFilter = ((aod::fwdtrack::eta < configMft.etaMftTrackMaxFilter) && (aod::fwdtrack::eta > configMft.etaMftTrackMinFilter));

  Preslice<FilteredTracksWDcaSel> perColTracks = aod::track::collisionId;
  PresliceUnsorted<Reassociated3dMftTracks> perColReassociated3dMftTracks = o2::aod::fwdtrack::collisionId;

  void init(InitContext&)
  {
    ccdb->setURL(configCcdb.ccdbUrl);
    ccdbApi.init("http://alice-ccdb.cern.ch");
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    ccdb->setCreatedNotAfter(std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count());
    offsetFT0 = ccdb->getForTimeStamp<std::vector<o2::detectors::AlignParam>>("FT0/Calib/Align", configCcdb.noLaterThan.value);
    LOGF(info, "Offset for FT0A: x = %.3f y = %.3f z = %.3f\n", (*offsetFT0)[0].getX(), (*offsetFT0)[0].getY(), (*offsetFT0)[0].getZ());
    LOGF(info, "Offset for FT0C: x = %.3f y = %.3f z = %.3f\n", (*offsetFT0)[1].getX(), (*offsetFT0)[1].getY(), (*offsetFT0)[1].getZ());

    if (!configTask.removeQa) {
      // QA for the columns of ForwardDerivedCentralTracks
      registry.add("hCentralTrackPt", "", {HistType::kTH1D, {configAxis.axisPt}});
      registry.add("hCentralTrackEta", "", {HistType::kTH1D, {configAxis.axisEtaCentral}});
      registry.add("hCentralTrackPhi", "", {HistType::kTH1D, {configAxis.axisPhi}});
      registry.add("hCentralTrackDcaXY", "", {HistType::kTH1D, {configAxis.axisDcaXY}});
      registry.add("hCentralTrackDcaZ", "", {HistType::kTH1D, {configAxis.axisDcaZ}});
      registry.add("hCentralTrackTPCNClsFound", "", {HistType::kTH1D, {configAxis.axisTpcNCls}});
      registry.add("hCentralTrackTPCNClsCrossedRows", "", {HistType::kTH1D, {configAxis.axisTpcNCls}});
      registry.add("hCentralTrackTPCChi2NCl", "", {HistType::kTH1D, {configAxis.axisChi2NdfTpcOrIts}});
      registry.add("hCentralTrackITSChi2NCl", "", {HistType::kTH1D, {configAxis.axisChi2NdfTpcOrIts}});
      registry.add("hCentralTrackITSNCls", "", {HistType::kTH1D, {configAxis.axisItsNCls}});

      // QA for the columns of ForwardDerivedMftTracks
      registry.add("hNMftTracks", "", {HistType::kTH1F, {configAxis.axisMultiplicity}});
      registry.add("hAmbiguityOfMftTracks", "", {HistType::kTH1D, {{2, -0.5, 1.5}}});
      registry.add("hMftTrackPt", "", {HistType::kTH1D, {configAxis.axisPt}});
      registry.add("hMftTrackEta", "", {HistType::kTH1D, {configAxis.axisEtaMft}});
      registry.add("hMftTrackPhi", "", {HistType::kTH1D, {configAxis.axisPhi}});
      registry.add("hMftTrackNClusters", "", {HistType::kTH1D, {configAxis.axisNClustersMft}});
      registry.add("hMftTrackChi2", "", {HistType::kTH1D, {configAxis.axisChi2Mft}});
      registry.add("hMftTrackIsCA", "", {HistType::kTH1D, {{2, -0.5, 1.5}}});
      registry.add("hMftTrackDcaXY", "", {HistType::kTH1D, {configAxis.axisDcaXY}});
      registry.add("hMftTrackDcaZ", "", {HistType::kTH1D, {configAxis.axisDcaZ}});
      registry.add("hMftTrackAmbDegree", "", {HistType::kTH1D, {configAxis.axisAmbDegree}});

      // QA for the columns of ForwardDerivedFt0aPseudoTracks / ForwardDerivedFt0cPseudoTracks
      registry.add("FT0A_Amp", "", {HistType::kTH2F, {configAxis.axisChID, configAxis.axisAmplitudeFit}});
      registry.add("FT0A_AmpCorr", "", {HistType::kTH2F, {configAxis.axisChID, configAxis.axisAmplitudeFit}});
      registry.add("hFT0AEta", "", {HistType::kTH1D, {configAxis.axisEtaFit}});
      registry.add("hFT0APhi", "", {HistType::kTH1D, {configAxis.axisPhi}});
      registry.add("FT0C_Amp", "", {HistType::kTH2F, {configAxis.axisChID, configAxis.axisAmplitudeFit}});
      registry.add("FT0C_AmpCorr", "", {HistType::kTH2F, {configAxis.axisChID, configAxis.axisAmplitudeFit}});
      registry.add("hFT0CEta", "", {HistType::kTH1D, {configAxis.axisEtaFit}});
      registry.add("hFT0CPhi", "", {HistType::kTH1D, {configAxis.axisPhi}});
    }
  }

  // =========================
  //      Helper functions
  // =========================

  void loadGain(aod::BCsWithTimestamps::iterator const& bc)
  {
    cstFT0RelGain.clear();
    if (configFit.cfgCorrLevel == 0) {
      for (auto i{0u}; i < TotFt0Channels; i++) {
        cstFT0RelGain.push_back(1.);
      }
      return;
    }
    std::string fullPath = configFit.cfgGainEqPath;
    fullPath += "/FT0";
    const auto objft0Gain = ccdb->getForTimeStamp<std::vector<float>>(fullPath, bc.timestamp());
    if (!objft0Gain) {
      for (auto i{0u}; i < TotFt0Channels; i++) {
        cstFT0RelGain.push_back(1.);
      }
    } else {
      cstFT0RelGain = *(objft0Gain);
    }
  }

  template <typename TFT0s>
  void getChannel(TFT0s const& ft0, std::size_t const& iCh, int& id, int fitType, float& amplitude, float& amplitudeCorrected)
  {
    if (fitType == isFT0C) {
      id = ft0.channelC()[iCh] + MinFt0cCell;
      amplitude = ft0.amplitudeC()[iCh];
    } else if (fitType == isFT0A) {
      id = ft0.channelA()[iCh];
      amplitude = ft0.amplitudeA()[iCh];
    } else {
      LOGF(fatal, "Fit type %d out of range", fitType);
    }
    amplitudeCorrected = amplitude / cstFT0RelGain[id];
    if (!configTask.removeQa) {
      if (fitType == isFT0A) {
        registry.fill(HIST("FT0A_Amp"), id, amplitude);
        registry.fill(HIST("FT0A_AmpCorr"), id, amplitudeCorrected);
      } else {
        registry.fill(HIST("FT0C_Amp"), id, amplitude);
        registry.fill(HIST("FT0C_AmpCorr"), id, amplitudeCorrected);
      }
    }
  }

  double getPhiFT0(uint chno, int i)
  {
    ft0Det.calculateChannelCenter();
    auto chPos = ft0Det.getChannelCenter(chno);
    return RecoDecay::phi(chPos.X() + (*offsetFT0)[i].getX(), chPos.Y() + (*offsetFT0)[i].getY());
  }

  double getEtaFT0(uint chno, int i)
  {
    ft0Det.calculateChannelCenter();
    auto chPos = ft0Det.getChannelCenter(chno);
    auto x = chPos.X() + (*offsetFT0)[i].getX();
    auto y = chPos.Y() + (*offsetFT0)[i].getY();
    auto z = chPos.Z() + (*offsetFT0)[i].getZ();
    if (chno >= MinFt0cCell) {
      z = -z;
    }
    auto r = std::sqrt(x * x + y * y);
    auto theta = std::atan2(r, z);
    return -std::log(std::tan(0.5 * theta));
  }

  template <typename TCollision>
  bool isAcceptedCollision(TCollision const& collision)
  {
    if (!collision.sel8()) {
      return false;
    }
    if (configCollision.isApplySameBunchPileup && !collision.selection_bit(o2::aod::evsel::kNoSameBunchPileup)) {
      return false;
    }
    if (configCollision.isApplyGoodItsLayersAll && !collision.selection_bit(o2::aod::evsel::kIsGoodITSLayersAll)) {
      return false;
    }
    if (configCollision.isApplyGoodZvtxFT0vsPV && !collision.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV)) {
      return false;
    }
    if (configCollision.isApplyNoCollInRofStandard && !collision.selection_bit(o2::aod::evsel::kNoCollInRofStandard)) {
      return false;
    }
    if (configCollision.isApplyNoCollInRofStrict && !collision.selection_bit(o2::aod::evsel::kNoCollInRofStrict)) {
      return false;
    }
    if (configCollision.isApplyNoCollInTimeRangeStandard && !collision.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStandard)) {
      return false;
    }
    if (configCollision.isApplyNoCollInTimeRangeStrict && !collision.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStrict)) {
      return false;
    }
    if (configCollision.isApplyNoHighMultCollInPrevRof && !collision.selection_bit(o2::aod::evsel::kNoHighMultCollInPrevRof)) {
      return false;
    }
    return true;
  }

  template <typename TTrack>
  bool isAcceptedCentralTrack(TTrack const& track)
  {
    if (configCentral.useGlobalTrack && !track.isGlobalTrack()) {
      return false;
    }
    if (std::abs(track.eta()) > configCentral.etaCentralTrackMax) {
      return false;
    }
    if (track.pt() < configCentral.ptCentralTrackMin || track.pt() > configCentral.ptCentralTrackMax) {
      return false;
    }
    if (track.tpcNClsFound() < configCentral.minTpcClusters) {
      return false;
    }
    if (track.tpcNClsCrossedRows() < configCentral.minTpcCrossedRows) {
      return false;
    }
    if (track.itsNCls() < configCentral.minItsClusters) {
      return false;
    }
    return true;
  }

  template <typename TTrack>
  bool isAcceptedMftTrack(TTrack const& mftTrack, float dcaXY, float dcaZ)
  {
    // cut on the eta of MFT tracks
    if (mftTrack.eta() > configMft.etaMftTrackMax || mftTrack.eta() < configMft.etaMftTrackMin) {
      return false;
    }

    // cut on the number of clusters of the reconstructed MFT track
    if (mftTrack.nClusters() < configMft.nClustersMftTrack) {
      return false;
    }

    // cut on the pT of MFT tracks (for test purposes)
    if (configMft.useMftPtCut && (mftTrack.pt() > configMft.ptMftTrackMax || mftTrack.pt() < configMft.ptMftTrackMin)) {
      return false;
    }

    if (configMft.cutOnDcaXY && std::abs(dcaXY) > configMft.mftMaxDCAxy) {
      return false;
    }

    if (configMft.cutOnDcaZ && std::abs(dcaZ) > configMft.mftMaxDCAz) {
      return false;
    }

    if (configMft.useMftChi2OverNdfCut) {
      float ndfMftTrack = std::max(2.0f * mftTrack.nClusters() - 5.0f, 1.0f);
      float mftChi2OverNdf = mftTrack.chi2() / ndfMftTrack;
      if (mftChi2OverNdf > configMft.maxChi2OverNdf) {
        return false;
      }
    }

    return true;
  }

  int isInnerOrOuter(int channelId, int fitType)
  {
    if (fitType == isFT0C) {
      if (channelId >= FT0DetectorChannels::FT0CInnerRingMin && channelId <= FT0DetectorChannels::FT0CInnerRingMax) {
        return FT0InnerOrOuter::FT0InnerRing;
      }
      if (channelId >= FT0DetectorChannels::FT0COuterRingMin && channelId <= FT0DetectorChannels::FT0COuterRingMax) {
        return FT0InnerOrOuter::FT0OuterRing;
      }
      LOGF(fatal, "Channel ID %d out of range for FT0C", channelId);
      return FT0InnerOrOuter::FT0Error;
    }
    if (fitType == isFT0A) {
      if (channelId >= FT0DetectorChannels::FT0AInnerRingMin && channelId <= FT0DetectorChannels::FT0AInnerRingMax) {
        return FT0InnerOrOuter::FT0InnerRing;
      }
      if (channelId >= FT0DetectorChannels::FT0AOuterRingMin && channelId <= FT0DetectorChannels::FT0AOuterRingMax) {
        return FT0InnerOrOuter::FT0OuterRing;
      }
      LOGF(fatal, "Channel ID %d out of range for FT0A", channelId);
      return FT0InnerOrOuter::FT0Error;
    }
    LOGF(fatal, "Fit type %d is not valid for FT0", fitType);
    return FT0InnerOrOuter::FT0Error;
  }

  // =========================
  //      Process functions
  // =========================

  void processAABuildMap(aod::ForwardDerivedCollisions const& derivedCollisions)
  {
    collisionIndexMap.clear();
    for (auto const& derivedCollision : derivedCollisions) {
      collisionIndexMap[derivedCollision.origGlobalIndex()] = derivedCollision.globalIndex();
    }
  }
  PROCESS_SWITCH(ForwardCorrelationsTrackProducer, processAABuildMap, "Build the collision index map from ForwardDerivedCollisions must always be true", true);

  void processCentralTracks(FilteredCollisionsWSelMult::iterator const& collision,
                            FilteredTracksWDcaSel const& tracks,
                            aod::BCsWithTimestamps const&)
  {
    if (!isAcceptedCollision(collision)) {
      return;
    }
    auto it = collisionIndexMap.find(collision.globalIndex());
    if (it == collisionIndexMap.end()) {
      return;
    }

    auto tracksPerCollision = tracks.sliceBy(perColTracks,
                                             static_cast<int>(collision.globalIndex()));

    for (auto const& track : tracksPerCollision) {

      if (!isAcceptedCentralTrack(track)) {
        continue;
      }

      forwardDerivedCentralTrack(static_cast<int32_t>(it->second),
                                 track.pt(), track.eta(), track.phi(), track.dcaXY(), track.dcaZ(),
                                 track.tpcNClsFound(), track.tpcNClsCrossedRows(), track.tpcChi2NCl(), track.itsChi2NCl(), track.itsNCls());
      if (!configTask.removeQa) {
        registry.fill(HIST("hCentralTrackPt"), track.pt());
        registry.fill(HIST("hCentralTrackEta"), track.eta());
        registry.fill(HIST("hCentralTrackPhi"), track.phi());
        registry.fill(HIST("hCentralTrackDcaXY"), track.dcaXY());
        registry.fill(HIST("hCentralTrackDcaZ"), track.dcaZ());
        registry.fill(HIST("hCentralTrackTPCNClsFound"), track.tpcNClsFound());
        registry.fill(HIST("hCentralTrackTPCNClsCrossedRows"), track.tpcNClsCrossedRows());
        registry.fill(HIST("hCentralTrackTPCChi2NCl"), track.tpcChi2NCl());
        registry.fill(HIST("hCentralTrackITSChi2NCl"), track.itsChi2NCl());
        registry.fill(HIST("hCentralTrackITSNCls"), track.itsNCls());
      }
    }
  }
  PROCESS_SWITCH(ForwardCorrelationsTrackProducer, processCentralTracks, "Produce the forwardDerivedCentralTracks table", false);

  void processMftTracks(FilteredCollisionsWSelMult::iterator const& collision,
                        Reassociated3dMftTracks const& reassociated3dMftTracks,
                        FilteredMftTracks const&,
                        aod::BCsWithTimestamps const&)
  {
    if (!isAcceptedCollision(collision)) {
      return;
    }
    auto it = collisionIndexMap.find(collision.globalIndex());
    if (it == collisionIndexMap.end()) {
      return;
    }

    if (!configTask.removeQa) {
      registry.fill(HIST("hNMftTracks"), reassociated3dMftTracks.size());
    }

    for (auto const& reassociated3dMftTrack : reassociated3dMftTracks) {
      auto mftTrack = reassociated3dMftTrack.template mfttrack_as<FilteredMftTracks>();
      auto phiMftTrack = mftTrack.phi();
      o2::math_utils::bringTo02Pi(phiMftTrack);

      if (!isAcceptedMftTrack(mftTrack, reassociated3dMftTrack.bestDCAXY(), reassociated3dMftTrack.bestDCAZ())) {
        continue;
      }

      forwardDerivedMftTrack(static_cast<int32_t>(it->second),
                             mftTrack.pt(), mftTrack.eta(), phiMftTrack,
                             mftTrack.nClusters(), mftTrack.chi2(), mftTrack.isCA(),
                             reassociated3dMftTrack.bestDCAXY(), reassociated3dMftTrack.bestDCAZ(),
                             reassociated3dMftTrack.ambDegree());
      if (!configTask.removeQa) {
        registry.fill(HIST("hMftTrackPt"), mftTrack.pt());
        registry.fill(HIST("hMftTrackEta"), mftTrack.eta());
        registry.fill(HIST("hMftTrackPhi"), phiMftTrack);
        registry.fill(HIST("hMftTrackNClusters"), mftTrack.nClusters());
        registry.fill(HIST("hMftTrackChi2"), mftTrack.chi2());
        registry.fill(HIST("hMftTrackIsCA"), mftTrack.isCA());
        registry.fill(HIST("hMftTrackDcaXY"), reassociated3dMftTrack.bestDCAXY());
        registry.fill(HIST("hMftTrackDcaZ"), reassociated3dMftTrack.bestDCAZ());
        registry.fill(HIST("hMftTrackAmbDegree"), reassociated3dMftTrack.ambDegree());
        registry.fill(HIST("hAmbiguityOfMftTracks"), reassociated3dMftTrack.ambDegree() > 1 ? 1 : 0);
      }
    }
  }
  PROCESS_SWITCH(ForwardCorrelationsTrackProducer, processMftTracks, "Produce the forwardDerivedMftTracks table", false);

  void processFt0a(FilteredCollisionsWSelMult::iterator const& collision,
                   aod::FT0s const&,
                   aod::BCsWithTimestamps const&)
  {
    if (!isAcceptedCollision(collision)) {
      return;
    }
    if (!collision.has_foundFT0()) {
      return;
    }
    auto it = collisionIndexMap.find(collision.globalIndex());
    if (it == collisionIndexMap.end()) {
      return;
    }

    auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
    loadGain(bc);
    const auto& ft0 = collision.foundFT0();

    for (std::size_t iCh = 0; iCh < ft0.channelA().size(); iCh++) {
      int channelId = 0;
      float amplitude = 0.f;
      float amplitudeCorrected = 0.f;
      getChannel(ft0, iCh, channelId, isFT0A, amplitude, amplitudeCorrected);
      auto phi = getPhiFT0(channelId, isFT0A);
      auto eta = getEtaFT0(channelId, isFT0A);

      forwardDerivedFt0aPseudoTrack(static_cast<int32_t>(it->second), channelId, eta, phi, amplitude, amplitudeCorrected, isInnerOrOuter(channelId, isFT0A));
      if (!configTask.removeQa) {
        registry.fill(HIST("hFT0AEta"), eta);
        registry.fill(HIST("hFT0APhi"), phi);
      }
    }
  }
  PROCESS_SWITCH(ForwardCorrelationsTrackProducer, processFt0a, "Produce the forwardDerivedFt0aPseudoTracks table", false);

  void processFt0c(FilteredCollisionsWSelMult::iterator const& collision,
                   aod::FT0s const&,
                   aod::BCsWithTimestamps const&)
  {
    if (!isAcceptedCollision(collision)) {
      return;
    }
    if (!collision.has_foundFT0()) {
      return;
    }
    auto it = collisionIndexMap.find(collision.globalIndex());
    if (it == collisionIndexMap.end()) {
      return;
    }

    auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
    loadGain(bc);
    const auto& ft0 = collision.foundFT0();

    for (std::size_t iCh = 0; iCh < ft0.channelC().size(); iCh++) {
      int channelId = 0;
      float amplitude = 0.f;
      float amplitudeCorrected = 0.f;
      getChannel(ft0, iCh, channelId, isFT0C, amplitude, amplitudeCorrected);
      auto phi = getPhiFT0(channelId, isFT0C);
      auto eta = getEtaFT0(channelId, isFT0C);

      forwardDerivedFt0cPseudoTrack(static_cast<int32_t>(it->second), channelId, eta, phi, amplitude, amplitudeCorrected, isInnerOrOuter(channelId, isFT0C));
      if (!configTask.removeQa) {
        registry.fill(HIST("hFT0CEta"), eta);
        registry.fill(HIST("hFT0CPhi"), phi);
      }
    }
  }
  PROCESS_SWITCH(ForwardCorrelationsTrackProducer, processFt0c, "Produce the forwardDerivedFt0cPseudoTracks table", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& context)
{
  return WorkflowSpec{
    adaptAnalysisTask<ForwardCorrelationsCollisionProducer>(context),
    adaptAnalysisTask<ForwardCorrelationsTrackProducer>(context)};
}
