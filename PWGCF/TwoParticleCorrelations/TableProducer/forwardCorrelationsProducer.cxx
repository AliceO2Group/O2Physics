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

#include <TH1.h>
#include <TH3.h>

#include <chrono>
#include <cstdint>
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

struct ForwardCorrelationsProducer {

  struct : ConfigurableGroup {
    std::string prefix = "ConfigCcdb_group";
    Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "Address of the CCDB to browse"};
    Configurable<int64_t> noLaterThan{"noLaterThan", std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count(), "Latest acceptable timestamp of creation for the object"};
  } configCcdb;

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
    std::string prefix = "ConfigMft_group";
    Configurable<float> etaMftTrackMinFilter{"etaMftTrackMinFilter", -3.9f, "Minimum value for the eta of MFT tracks when used in filter"};
    Configurable<float> etaMftTrackMaxFilter{"etaMftTrackMaxFilter", -2.0f, "Maximum value for the eta of MFT tracks when used in filter"};
  } configMft;

  struct : ConfigurableGroup {
    std::string prefix = "ConfigFit_group";
    Configurable<std::string> cfgGainEqPath{"cfgGainEqPath", "Analysis/EventPlane/GainEq", "CCDB path for gain equalization constants"};
    Configurable<int> cfgCorrLevel{"cfgCorrLevel", 1, "calibration step: 0 = no corr, 1 = gain corr"};
  } configFit;

  struct : ConfigurableGroup {
    std::string prefix = "ConfigAxis_group";
    ConfigurableAxis axisVertex{"axisVertex", {20, -10, 10}, "vertex axis for histograms"};
    ConfigurableAxis axisMultiplicity{"axisMultiplicity", {VARIABLE_WIDTH, 0, 5, 10, 20, 30, 40, 50, 100.1}, "multiplicity axis for histograms"};
    ConfigurableAxis axisCentrality{"axisCentrality", {VARIABLE_WIDTH, 0, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100}, "centrality axis for histograms"};
    ConfigurableAxis axisAmplitudeFit{"axisAmplitudeFit", {5000, 0, 1000}, "FT0 amplitude axis"};
    ConfigurableAxis axisChID{"axisChID", {220, 0, 220}, "FIT channel ID"};
  } configAxis;

  SliceCache cache;
  Service<o2::ccdb::BasicCCDBManager> ccdb{};
  o2::ccdb::CcdbApi ccdbApi;
  o2::ft0::Geometry ft0Det;
  std::vector<o2::detectors::AlignParam>* offsetFT0{};
  std::vector<float> cstFT0RelGain;

  TH1D* mEfficiencyNch = nullptr;
  TH1D* mCentralityWeight = nullptr;
  bool areCorrectionsLoaded = false;

  // Each enabled process* function does its own independent pass over FilteredCollisionsWSelMult,
  // so forwardDerivedCollision.lastIndex() is NOT a valid foreign key inside processCentralTracks/
  // processMftTracks/processFt0a/processFt0c: by the time they run, it reflects wherever
  // processCollision's own pass last left off, not the collision currently being processed. This
  // map (original collision.globalIndex() -> row index in ForwardDerivedCollisions), filled by
  // processCollision() and read by the others, is what makes the foreign key correct regardless of
  // the order in which O2 schedules the process functions. It requires processCollision to be
  // among the enabled process switches whenever any of the other four are.
  std::unordered_map<int64_t, int64_t> collisionIndexMap;

  HistogramRegistry registry{"registry"};

  Produces<aod::ForwardDerivedCollisions> forwardDerivedCollision;
  Produces<aod::ForwardDerivedCentralTracks> forwardDerivedCentralTrack;
  Produces<aod::ForwardDerivedMftTracks> forwardDerivedMftTrack;
  Produces<aod::ForwardDerivedFt0aPseudoTracks> forwardDerivedFt0aPseudoTrack;
  Produces<aod::ForwardDerivedFt0cPseudoTracks> forwardDerivedFt0cPseudoTrack;

  using FilteredCollisionsWSelMult = soa::Filtered<soa::Join<aod::Collisions, aod::EvSels, aod::Mults, aod::CentFT0Cs, aod::CentFT0CVariant1s, aod::CentFT0Ms>>;
  using FilteredTracksWDcaSel = soa::Filtered<soa::Join<aod::Tracks, aod::TracksDCA, aod::TrackSelection, aod::TracksExtra>>;
  using FilteredMftTracks = soa::Filtered<aod::MFTTracks>;
  using ReassociatedMftTracks = soa::SmallGroups<aod::BestCollisionsFwd3d>;

  Filter collisionVtxZFilter = nabs(aod::collision::posZ) < configCollision.zVertexMax;
  Filter trackFilter = (nabs(aod::track::eta) < configCentral.etaCentralTrackMax) &&
                       (aod::track::pt > configCentral.ptCentralTrackMin) &&
                       (aod::track::pt < configCentral.ptCentralTrackMax) &&
                       requireGlobalTrackInFilter();
  Filter mftTrackEtaFilter = ((aod::fwdtrack::eta < configMft.etaMftTrackMaxFilter) && (aod::fwdtrack::eta > configMft.etaMftTrackMinFilter));

  PresliceUnsorted<ReassociatedMftTracks> perColReassociatedMftTracks = o2::aod::fwdtrack::collisionId;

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

    registry.add("hVtxZ", "v_{z} (cm)", {HistType::kTH1D, {configAxis.axisVertex}});
    registry.add("hNTracks", "", {HistType::kTH1F, {configAxis.axisMultiplicity}});
    registry.add("hMultiplicity", "", {HistType::kTH1D, {configAxis.axisMultiplicity}});
    registry.add("hMultiplicityCorrected", "", {HistType::kTH1D, {configAxis.axisMultiplicity}});
    registry.add("hCentrality", "", {HistType::kTH1D, {configAxis.axisCentrality}});
    registry.add("hCentralityWeighted", "", {HistType::kTH2D, {configAxis.axisCentrality, {100, 0, 2}}});
    registry.add("hNMftTracks", "", {HistType::kTH1F, {configAxis.axisMultiplicity}});
    registry.add("hAmbiguityOfMftTracks", "", {HistType::kTH1D, {{2, -0.5, 1.5}}});
    registry.add("FT0A_Amp", "", {HistType::kTH2F, {configAxis.axisChID, configAxis.axisAmplitudeFit}});
    registry.add("FT0A_AmpCorr", "", {HistType::kTH2F, {configAxis.axisChID, configAxis.axisAmplitudeFit}});
    registry.add("FT0C_Amp", "", {HistType::kTH2F, {configAxis.axisChID, configAxis.axisAmplitudeFit}});
    registry.add("FT0C_AmpCorr", "", {HistType::kTH2F, {configAxis.axisChID, configAxis.axisAmplitudeFit}});
  }

  // =========================
  //      Helper functions
  //      (also used by forwardCorrelations.cxx on the raw side where noted)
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
    if (fillHistograms) {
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
    if (fillHistograms) {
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
    registry.fill(HIST("hMultiplicityCorrected"), trackCounter);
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
    registry.fill(HIST("hCentralityWeighted"), centrality, weight);
    weightCent = weight;
    return true;
  }

  template <typename TTrack>
  bool isAmbiguousMftTrack(TTrack const& reassociatedMftTrack, bool fillHistograms = false)
  {
    bool ambiguous = reassociatedMftTrack.ambDegree() > 1;
    if (fillHistograms) {
      registry.fill(HIST("hAmbiguityOfMftTracks"), ambiguous ? 1 : 0);
    }
    return ambiguous;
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

  // Same convention as taskFlow.cxx's getChannel(), except it keeps both the raw and the
  // gain-corrected amplitude since the derived table stores both.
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
    if (fitType == isFT0A) {
      registry.fill(HIST("FT0A_Amp"), id, amplitude);
      registry.fill(HIST("FT0A_AmpCorr"), id, amplitudeCorrected);
    } else {
      registry.fill(HIST("FT0C_Amp"), id, amplitude);
      registry.fill(HIST("FT0C_AmpCorr"), id, amplitudeCorrected);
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

  // Event-quality selection: this is the single gate deciding whether a collision gets a row in
  // ForwardDerivedCollisions. Every other process function below re-evaluates this SAME pure
  // function on the SAME (Filter-restricted) collision table, so they always agree, collision by
  // collision, on which rows exist. The actual row index to use as a foreign key still has to come
  // from collisionIndexMap (see above), not from assuming any ordering between process functions.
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

    registry.fill(HIST("hVtxZ"), collision.posZ());
    registry.fill(HIST("hNTracks"), tracks.size());

    float multiplicity = configCollision.useMultiplicityFromTracks ? static_cast<float>(tracks.size()) : getMultiplicityEstimator(collision, true);
    float multiplicityCorrected = getCorrectedMultiplicity(tracks);
    float centrality = getCentralityEstimator(collision, true);
    float centralityWeight = 1.f;
    getCentralityWeight(centralityWeight, centrality);

    forwardDerivedCollision(bc.runNumber(), collision.posZ(), multiplicity, multiplicityCorrected, centrality, centralityWeight, bc.timestamp());
    collisionIndexMap[collision.globalIndex()] = forwardDerivedCollision.lastIndex();
  }
  PROCESS_SWITCH(ForwardCorrelationsProducer, processCollision, "Produce the forwardDerivedCollisions table", false);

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

    for (auto const& track : tracks) {
      forwardDerivedCentralTrack(it->second,
                                 track.pt(), track.eta(), track.phi(), track.dcaZ(),
                                 track.tpcNClsFound(), track.tpcNClsCrossedRows(), track.itsNCls());
    }
  }
  PROCESS_SWITCH(ForwardCorrelationsProducer, processCentralTracks, "Produce the forwardDerivedCentralTracks table", false);

  void processMftTracks(FilteredCollisionsWSelMult::iterator const& collision,
                        ReassociatedMftTracks const& reassociatedMftTracks,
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

    registry.fill(HIST("hNMftTracks"), reassociatedMftTracks.size());

    for (auto const& reassociatedMftTrack : reassociatedMftTracks) {
      auto mftTrack = reassociatedMftTrack.template mfttrack_as<FilteredMftTracks>();
      bool ambiguous = isAmbiguousMftTrack(reassociatedMftTrack, true);

      forwardDerivedMftTrack(it->second,
                             mftTrack.pt(), mftTrack.eta(), mftTrack.phi(),
                             mftTrack.nClusters(), mftTrack.chi2(), mftTrack.isCA(),
                             reassociatedMftTrack.bestDCAXY(), reassociatedMftTrack.bestDCAZ(),
                             reassociatedMftTrack.ambDegree(), ambiguous);
    }
  }
  PROCESS_SWITCH(ForwardCorrelationsProducer, processMftTracks, "Produce the forwardDerivedMftTracks table", false);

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

      forwardDerivedFt0aPseudoTrack(it->second, channelId, eta, phi, amplitude, amplitudeCorrected);
    }
  }
  PROCESS_SWITCH(ForwardCorrelationsProducer, processFt0a, "Produce the forwardDerivedFt0aPseudoTracks table", false);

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

      forwardDerivedFt0cPseudoTrack(it->second, channelId, eta, phi, amplitude, amplitudeCorrected);
    }
  }
  PROCESS_SWITCH(ForwardCorrelationsProducer, processFt0c, "Produce the forwardDerivedFt0cPseudoTracks table", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& context)
{
  return WorkflowSpec{
    adaptAnalysisTask<ForwardCorrelationsProducer>(context)};
}
