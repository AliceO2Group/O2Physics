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

// task to produce a self contained data format for jet analyses from the full AO2D
//
/// \author Nima Zardoshti <nima.zardoshti@cern.ch>

// #include "PWGJE/Core/JetDQUtilities.h"
#include "PWGJE/Core/JetDerivedDataUtilities.h"
// #include "PWGJE/Core/JetV0Utilities.h"
#include "PWGJE/DataModel/EMCALClusters.h"
#include "PWGJE/DataModel/EMCALMatchedCollisions.h"
#include "PWGJE/DataModel/JetReducedData.h"
#include "PWGJE/DataModel/JetReducedDataDQ.h"
#include "PWGJE/DataModel/JetReducedDataHF.h"
#include "PWGJE/DataModel/JetReducedDataV0.h"
//
// #include "PWGDQ/DataModel/ReducedInfoTables.h"
// #include "PWGHF/DataModel/DerivedTables.h"
#include "PWGHF/Utils/utilsBfieldCCDB.h"
// #include "PWGLF/DataModel/LFStrangenessTables.h"
#include "PWGLF/DataModel/mcCentrality.h"
#include "PWGUD/Core/SGCutParHolder.h"
#include "PWGUD/Core/SGSelector.h"
#include "PWGUD/Core/UDHelpers.h"

#include "Common/CCDB/ctpRateFetcher.h"
#include "Common/Core/CollisionTypeHelper.h"
// #include "Common/Core/RecoDecay.h"
#include "Common/Core/Zorro.h"
#include "Common/Core/trackUtilities.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/CollisionAssociationTables.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/MathConstants.h>
#include <DetectorsBase/MatLayerCylSet.h>
#include <DetectorsBase/Propagator.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/InitContext.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/StringHelpers.h>
#include <Framework/runDataProcessing.h>
#include <ReconstructionDataFormats/DCA.h>
#include <ReconstructionDataFormats/Vertex.h>

#include <TRandom3.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <map>
#include <string>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;

namespace o2::aod
{
// O2ORIGIN("EMB");
// template <aod::is_origin_hash O>
// using McCollisionsFrom = McCollisions_001From<O>;
// template <aod::is_origin_hash O>
// using CollisionsFrom = Collisions_001From<O>;
// template <aod::is_origin_hash O>
// using TracksExtraFrom = TracksExtra_002From<O>;
// template <aod::is_origin_hash O>
// using McParticlesFrom = McParticles_001From<O>;
// template <aod::is_origin_hash O>
// using MultsExtraMCFrom = MultMCExtras_001From<O>;
} // namespace o2::aod

struct JetDerivedDataEmbeddingProducerTask {
  struct : ProducesGroup {
    Produces<aod::BCCounts> bcCountsTable;
    Produces<aod::CollisionCounts> collisionCountsTable;
    Produces<aod::JDummys> jDummysTable;
    Produces<aod::JBCs> jBCsTable;
    Produces<aod::JBCPIs> jBCParentIndexTable;
    Produces<aod::JCollisions> jCollisionsTable;
    Produces<aod::JCollisionUPCs> jCollisionUPCsTable;
    Produces<aod::JCollisionMcInfos> jCollisionMcInfosTable;
    Produces<aod::JCollisionPIs> jCollisionsParentIndexTable;
    Produces<aod::JEMCCollisionLbs> jCollisionsEMCalLabelTable;
    Produces<aod::JMcCollisionLbs> jMcCollisionsLabelTable;
    Produces<aod::JMcCollisions> jMcCollisionsTable;
    Produces<aod::JMcCollisionPIs> jMcCollisionsParentIndexTable;
    Produces<aod::JTracks> jTracksTable;
    Produces<aod::JTrackExtras> jTracksExtraTable;
    Produces<aod::JEMCTracks> jTracksEMCalTable;
    Produces<aod::JTrackPIs> jTracksParentIndexTable;
    Produces<aod::JMcTrackLbs> jMcTracksLabelTable;
    Produces<aod::JFwdTracks> jFwdTracksTable;
    Produces<aod::JFwdTrackPIs> jFwdTracksParentIndexTable;
    Produces<aod::JMcFwdTrackLbs> jMcFwdTracksLabelTable;
    Produces<aod::JMcParticles> jMcParticlesTable;
    Produces<aod::JMcParticlePIs> jParticlesParentIndexTable;
    Produces<aod::JClusters> jClustersTable;
    Produces<aod::JClusterPIs> jClustersParentIndexTable;
    Produces<aod::JClusterTracks> jClustersMatchedTracksTable;
    Produces<aod::JMcClusterLbs> jMcClustersLabelTable;
    Produces<aod::JD0CollisionIds> jD0CollisionIdsTable;
    Produces<aod::JD0McCollisionIds> jD0McCollisionIdsTable;
    Produces<aod::JD0Ids> jD0IdsTable;
    Produces<aod::JD0PIds> jD0ParticleIdsTable;
    Produces<aod::JDplusCollisionIds> jDplusCollisionIdsTable;
    Produces<aod::JDplusMcCollisionIds> jDplusMcCollisionIdsTable;
    Produces<aod::JDplusIds> jDplusIdsTable;
    Produces<aod::JDplusPIds> jDplusParticleIdsTable;
    Produces<aod::JDsCollisionIds> jDsCollisionIdsTable;
    Produces<aod::JDsMcCollisionIds> jDsMcCollisionIdsTable;
    Produces<aod::JDsIds> jDsIdsTable;
    Produces<aod::JDsPIds> jDsParticleIdsTable;
    Produces<aod::JDstarCollisionIds> jDstarCollisionIdsTable;
    Produces<aod::JDstarMcCollisionIds> jDstarMcCollisionIdsTable;
    Produces<aod::JDstarIds> jDstarIdsTable;
    Produces<aod::JDstarPIds> jDstarParticleIdsTable;
    Produces<aod::JLcCollisionIds> jLcCollisionIdsTable;
    Produces<aod::JLcMcCollisionIds> jLcMcCollisionIdsTable;
    Produces<aod::JLcIds> jLcIdsTable;
    Produces<aod::JLcPIds> jLcParticleIdsTable;
    Produces<aod::JB0CollisionIds> jB0CollisionIdsTable;
    Produces<aod::JB0McCollisionIds> jB0McCollisionIdsTable;
    Produces<aod::JB0Ids> jB0IdsTable;
    Produces<aod::JB0PIds> jB0ParticleIdsTable;
    Produces<aod::JBplusCollisionIds> jBplusCollisionIdsTable;
    Produces<aod::JBplusMcCollisionIds> jBplusMcCollisionIdsTable;
    Produces<aod::JBplusIds> jBplusIdsTable;
    Produces<aod::JBplusPIds> jBplusParticleIdsTable;
    Produces<aod::JXicToXiPiPiCollisionIds> jXicToXiPiPiCollisionIdsTable;
    Produces<aod::JXicToXiPiPiMcCollisionIds> jXicToXiPiPiMcCollisionIdsTable;
    Produces<aod::JXicToXiPiPiIds> jXicToXiPiPiIdsTable;
    Produces<aod::JXicToXiPiPiPIds> jXicToXiPiPiParticleIdsTable;
    Produces<aod::JV0Ids> jV0IdsTable;
    Produces<aod::JV0McCollisions> jV0McCollisionsTable;
    Produces<aod::JV0McCollisionIds> jV0McCollisionIdsTable;
    Produces<aod::JV0Mcs> jV0McsTable;
    Produces<aod::JV0McIds> jV0McIdsTable;
    Produces<aod::JDielectronCollisionIds> jDielectronCollisionIdsTable;
    Produces<aod::JDielectronIds> jDielectronIdsTable;
    Produces<aod::JDielectronMcCollisions> jDielectronMcCollisionsTable;
    Produces<aod::JDielectronMcCollisionIds> jDielectronMcCollisionIdsTable;
    Produces<aod::JDielectronMcRCollDummys> JDielectronMcRCollDummysTable;
    Produces<aod::JDielectronMcs> jDielectronMcsTable;
    Produces<aod::JDielectronMcIds> jDielectronMcIdsTable;
    Produces<aod::JDimuonCollisionIds> jDimuonCollisionIdsTable;
    Produces<aod::JDimuonIds> jDimuonIdsTable;
    Produces<aod::JDimuonMcCollisions> jDimuonMcCollisionsTable;
    Produces<aod::JDimuonMcCollisionIds> jDimuonMcCollisionIdsTable;
    Produces<aod::JDimuonMcRCollDummys> JDimuonMcRCollDummysTable;
    Produces<aod::JDimuonMcs> jDimuonMcsTable;
    Produces<aod::JDimuonMcIds> jDimuonMcIdsTable;

    Produces<aod::JMcCollisionLbsFrom<o2::aod::Hash<"EMB"_h>>> jMcCollisionsLabelMCDTable;
    Produces<aod::JCollisionMcInfosFrom<o2::aod::Hash<"EMB"_h>>> jCollisionMcInfosMCDTable;
  } products;

  struct : ConfigurableGroup {
    Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "url of the ccdb repository"};
    Configurable<std::string> ccdbPathLut{"ccdbPathLut", "GLO/Param/MatLUT", "Path for LUT parametrization"};
    Configurable<std::string> ccdbPathGrp{"ccdbPathGrp", "GLO/GRP/GRP", "Path of the grp file (Run 2)"};
    Configurable<std::string> ccdbPathGrpMag{"ccdbPathGrpMag", "GLO/Config/GRPMagField", "CCDB path of the GRPMagField object (Run 3)"};
    Configurable<std::string> ccdbPathGrpLhcIf{"ccdbPathGrpMagLhcIf", "GLO/Config/GRPLHCIF", "CCDB path of the GRPLHCIF object"};
    Configurable<float> dcaZMax{"dcaZMax", 0.2, "maximum DCAZ selection for tracks - only applied for reassociation"};
    Configurable<int> upcBCRangeTimeWindow{"upcBCRangeTimeWindow", 1000, "time range in ns for bunch crossing range checking in upc gap determination"};
    Configurable<int> upcMinNBCs{"upcMinNBCs", 7, "minuimum number of bunch crossing to check in upc gap determination"};
    Configurable<int> upcMinNTracks{"upcMinNTracks", 0, "minuimum number of tracks in upc event"};
    Configurable<int> upcMaxNTracks{"upcMaxNTracks", 100, "maximum number of tracks in upc event"};
    Configurable<float> upcMaxFITTime{"upcMaxFITTime", 4.0, "maximum fit time in upc event"};
    Configurable<float> upcMaxFV0AAmplitude{"upcMaxFV0AAmplitude", 100.0, "maximum amplitude for FV0A in upc event"};
    Configurable<float> upcMaxFT0AAmplitude{"upcMaxFT0AAmplitude", 100.0, "maximum amplitude for FT0A in upc event"};
    Configurable<float> upcMaxFT0CAmplitude{"upcMaxFT0CAmplitude", 50.0, "maximum amplitude for FT0C in upc event"};
    Configurable<float> upcMaxFDDAAmplitude{"upcMaxFDDAAmplitude", -1.0, "maximum amplitude for FDDA in upc event"};
    Configurable<float> upcMaxFDDCAmplitude{"upcMaxFDDCAmplitude", -1.0, "maximum amplitude for FDDC in upc event"};

    Configurable<bool> includeTriggers{"includeTriggers", false, "fill the collision information with software trigger decisions"};
    Configurable<bool> includeHadronicRate{"includeHadronicRate", true, "fill the collision information with the hadronic rate"};
    Configurable<std::string> hadronicRateEstimator{"hadronicRateEstimator", "auto", "Estimator of the interaction rate (recommendation: auto for autodetection, T0VTX for pp, ZNC hadronic for Pb-Pb)"};
    Configurable<bool> v0ChargedDecaysOnly{"v0ChargedDecaysOnly", true, "store V0s (at particle-level) only if they decay to charged particles"};
    Configurable<bool> isMCGenOnly{"isMCGenOnly", false, "analysis is run over mcGen only"};

    o2::framework::Configurable<bool> applyTrackingEfficiency{"applyTrackingEfficiency", {false}, "configurable to decide whether to apply artificial tracking efficiency (discarding tracks) in jet finding"};
    o2::framework::Configurable<std::vector<double>> trackingEfficiencyPtBinning{"trackingEfficiencyPtBinning", {0., 10, 999.}, "pt binning of tracking efficiency array if applyTrackingEfficiency is true"};
    o2::framework::Configurable<std::vector<double>> trackingEfficiency{"trackingEfficiency", {1.0, 1.0}, "tracking efficiency array applied to jet finding if applyTrackingEfficiency is true"};
  } config;

  struct : PresliceGroup {
    Preslice<aod::EMCALClusterCells> perClusterCells = aod::emcalclustercell::emcalclusterId;
    Preslice<aod::EMCALMatchedTracks> perClusterTracks = aod::emcalclustercell::emcalclusterId;
    Preslice<aod::TrackAssoc> perCollisionTrackIndices = aod::track_association::collisionId;
    Preslice<aod::Collisions> perBCCollisions = aod::collision::bcId;
    Preslice<aod::CollisionsFrom<o2::aod::Hash<"EMB"_h>>> permcdBCCollisions = aod::collision::bcId;
    Preslice<soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksCov, aod::TracksDCA, aod::TracksDCACov, aod::TrackSelection, aod::TrackSelectionExtension>> perCollisionTracks = aod::track::collisionId;
    Preslice<soa::Join<aod::TracksFrom<o2::aod::Hash<"EMB"_h>>, aod::TracksExtraFrom<o2::aod::Hash<"EMB"_h>>, aod::TracksCovFrom<o2::aod::Hash<"EMB"_h>>, aod::TracksDCAFrom<o2::aod::Hash<"EMB"_h>>, aod::TracksDCACovFrom<o2::aod::Hash<"EMB"_h>>, aod::TrackSelectionFrom<o2::aod::Hash<"EMB"_h>>, aod::TrackSelectionExtensionFrom<o2::aod::Hash<"EMB"_h>>, aod::McTrackLabelsFrom<o2::aod::Hash<"EMB"_h>>>> perCollisionTracksMCD = aod::track::collisionId;
  } preslices;

  std::map<std::pair<int32_t, int32_t>, int32_t> trackCollisionMapping;
  std::map<std::pair<int32_t, int32_t>, int32_t> fwdTrackCollisionMapping;
  std::map<std::pair<int32_t, int32_t>, int32_t> trackCollisionMCDMapping;
  std::vector<int32_t> collisionTomcdCollisionMapping;
  std::vector<int32_t> mcdcollisionToCollisionMapping;
  Service<o2::ccdb::BasicCCDBManager> ccdb;
  o2::base::MatLayerCylSet* lut = nullptr;
  o2::base::Propagator::MatCorrType noMatCorr = o2::base::Propagator::MatCorrType::USEMatCorrNONE;
  Service<o2::framework::O2DatabasePDG> pdgDatabase;
  Zorro triggerDecider;

  SGCutParHolder upcCuts;
  SGSelector upcSelector;
  std::vector<float> amplitudesFV0;
  std::vector<float> amplitudesFT0A;
  std::vector<float> amplitudesFT0C;
  std::vector<float> amplitudesFDDA;
  std::vector<float> amplitudesFDDC;

  std::vector<bool> trackMCSelection;

  std::vector<uint16_t> bcSelMapping;
  std::vector<uint32_t> bcRctMapping;
  std::vector<float> bcHadronicRateMapping;

  ctpRateFetcher rateFetcher;
  bool autodetectHadronicRateEstimator = false;
  std::string hadronicRateEstimator = ""; // set to empty so rate fetches crash if estimator isn't properly configured
  int runNumber = -1;
  float hadronicRate = -1.0;
  bool withCollisionAssociator = false;
  TRandom3 trackingEfficiencyRandomNumber;

  template <soa::is_iterator BC>
  float getHadronicRate(const BC& bc)
  {
    if (config.includeHadronicRate) {
      if (runNumber != bc.runNumber()) {
        // assumes IR is stable across a run
        runNumber = bc.runNumber();
        if (autodetectHadronicRateEstimator) {
          LOGP(info, "Autodetecting IR estimator from collision system for run number {}...", runNumber);
          parameters::GRPLHCIFData* grplhcif = ccdb.service->getSpecificForRun<parameters::GRPLHCIFData>(config.ccdbPathGrpLhcIf.value, runNumber);
          auto collisionSystem = common::core::CollisionSystemType::getCollisionTypeFromGrp(grplhcif);
          LOGP(info, "Collision system identified: {}", common::core::CollisionSystemType::getCollisionSystemName(collisionSystem));
          // if the system->estimator mapping below is changed, also update the log line in init()
          switch (collisionSystem) {
            case common::core::CollisionSystemType::kCollSyspp: // pp
            case common::core::CollisionSystemType::kCollSysOO: // OO
              hadronicRateEstimator = "T0VTX";
              break;
            case common::core::CollisionSystemType::kCollSysPbPb: // PbPb
              hadronicRateEstimator = "ZNC hadronic";
              break;
            default:
              hadronicRateEstimator = "T0VTX";
              LOGP(warn, "Autodetection for {} not setup, defaulting to {}", common::core::CollisionSystemType::getCollisionSystemName(collisionSystem), hadronicRateEstimator);
              break;
          }
          LOGP(info, "IR estimator set to: {}", hadronicRateEstimator);
        }
        hadronicRate = rateFetcher.fetch(ccdb.service, bc.timestamp(), runNumber, hadronicRateEstimator) * 0.001;
      }
    }
    // if includeHadronicRate is false, then hadronicRate never changes value from its original -1.0 and getHadronicRate always returns -1.0
    return hadronicRate;
  }

  void init(InitContext const&)
  {
    hadronicRate = -1.0;
    if (doprocessTracksWithCollisionAssociator || config.includeHadronicRate || config.includeTriggers) {
      ccdb->setURL(config.ccdbUrl);
      ccdb->setCaching(true);
      ccdb->setLocalObjectValidityChecking();
      runNumber = 0;
      if (doprocessTracksWithCollisionAssociator) {
        withCollisionAssociator = true;
        lut = o2::base::MatLayerCylSet::rectifyPtrFromFile(ccdb->get<o2::base::MatLayerCylSet>(config.ccdbPathLut));
      } else {
        withCollisionAssociator = false;
      }
    }

    if (config.includeHadronicRate) {
      hadronicRateEstimator = config.hadronicRateEstimator.value;
      LOGP(info, "IR estimator set in config to: {}", config.hadronicRateEstimator.value);

      autodetectHadronicRateEstimator = false;
      if (config.hadronicRateEstimator.value == "auto") {
        LOGP(info, "IR estimator will be autodetected from collision system via run number; T0VTX for pp and OO, ZNC hadronic for all other systems");
        autodetectHadronicRateEstimator = true;
      }
    }

    upcCuts.SetNDtcoll(config.upcBCRangeTimeWindow);
    upcCuts.SetMinNBCs(config.upcMinNBCs);
    upcCuts.SetNTracks(config.upcMinNTracks, config.upcMaxNTracks);
    upcCuts.SetMaxFITtime(config.upcMaxFITTime);
    upcCuts.SetFITAmpLimits({config.upcMaxFV0AAmplitude, config.upcMaxFT0AAmplitude, config.upcMaxFT0CAmplitude, config.upcMaxFDDAAmplitude, config.upcMaxFDDCAmplitude});

    if (config.applyTrackingEfficiency) {
      trackingEfficiencyRandomNumber.SetSeed(0);
      if (config.trackingEfficiencyPtBinning->size() < 2) {
        LOGP(fatal, "jetFinder workflow: trackingEfficiencyPtBinning configurable should have at least two bin edges");
      }
      if (config.trackingEfficiency->size() + 1 != config.trackingEfficiencyPtBinning->size()) {
        LOGP(fatal, "jetFinder workflow: trackingEfficiency configurable should have exactly one less entry than the number of bin edges set in trackingEfficiencyPtBinning configurable");
      }
    }
  }

  void processClearMaps(aod::Collisions const& collisions, aod::CollisionsFrom<o2::aod::Hash<"EMB"_h>> const& mcdCollisions, aod::BCs const& bcs, aod::BCsFrom<o2::aod::Hash<"EMB"_h>> const& mcdBCs, aod::TracksFrom<o2::aod::Hash<"EMB"_h>> const& mcTracks)
  {
    trackCollisionMapping.clear();
    fwdTrackCollisionMapping.clear();
    trackCollisionMCDMapping.clear();
    trackMCSelection.clear();
    trackMCSelection.resize(mcTracks.size(), true);

    collisionTomcdCollisionMapping.clear();
    collisionTomcdCollisionMapping.resize(collisions.size(), -1);
    for (const auto& collision : collisions) {
      auto const& colisionBC = collision.bc_as<aod::BCs>();
      auto const& globalBC = colisionBC.globalBC();
      for (auto const& mcdBC : mcdBCs) {
        if (mcdBC.globalBC() == globalBC) {
          const auto bcCollisions = mcdCollisions.sliceBy(preslices.permcdBCCollisions, mcdBC.globalIndex());
          for (auto const& bcCollision : bcCollisions) {
            collisionTomcdCollisionMapping[collision.globalIndex()] = bcCollision.globalIndex(); // only takes the first collision. If multiple collisions are associated to the same BC then it skips the next ones
            break;
          }
          break;
        }
      }
    }

    mcdcollisionToCollisionMapping.clear();
    mcdcollisionToCollisionMapping.resize(mcdCollisions.size(), -1);
    for (const auto& mcdCollision : mcdCollisions) {
      auto const& mcdCollisionBC = mcdCollision.bc_as<aod::BCsFrom<o2::aod::Hash<"EMB"_h>>>();
      auto const& mcdGlobalBC = mcdCollisionBC.globalBC();
      for (auto const& bc : bcs) {
        if (bc.globalBC() == mcdGlobalBC) {
          const auto bcCollisions = collisions.sliceBy(preslices.perBCCollisions, bc.globalIndex());
          for (auto const& bcCollision : bcCollisions) {
            mcdcollisionToCollisionMapping[mcdCollision.globalIndex()] = bcCollision.globalIndex();
            break;
          }
          break;
        }
      }
    }

    if (config.applyTrackingEfficiency) {
      std::vector<double> trackingEfficiencyPtBinningVec = config.trackingEfficiencyPtBinning;
      std::vector<double> trackingEfficiencyVec = config.trackingEfficiency;
      for (const auto& mcTrack : mcTracks) {
        auto iter = std::upper_bound(trackingEfficiencyPtBinningVec.begin(), trackingEfficiencyPtBinningVec.end(), mcTrack.pt());
        if (iter != trackingEfficiencyPtBinningVec.begin() && iter != trackingEfficiencyPtBinningVec.end()) {
          std::size_t index = std::distance(trackingEfficiencyPtBinningVec.begin(), iter) - 1;
          if (trackingEfficiencyRandomNumber.Rndm() > trackingEfficiencyVec[index]) {
            trackMCSelection[mcTrack.globalIndex()] = false;
          }
        }
      }
    }
    if (!doprocessEMCalCollisionLabels) {
      for (int i = 0; i < collisions.size(); i++) { // check if this is the correct collision loop
        products.jCollisionsEMCalLabelTable(false, false);
      }
    }
  }
  PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processClearMaps, "clears all maps", true);

  void processBunchCrossings(soa::Join<aod::BCs, aod::Timestamps, aod::BcSels> const& bcs, aod::BCsFrom<o2::aod::Hash<"EMB"_h>> const& mcBCs)
  {
    bcSelMapping.clear();
    bcSelMapping.resize(mcBCs.size(), ~uint16_t{0});
    bcRctMapping.clear();
    bcRctMapping.resize(mcBCs.size(), ~uint32_t{0});
    bcHadronicRateMapping.clear();
    bcHadronicRateMapping.resize(bcs.size(), -1.0);
    for (const auto& bc : bcs) {
      products.jBCsTable(bc.runNumber(), bc.globalBC(), bc.triggerMask(), bc.timestamp(), bc.alias_raw(), bc.selection_raw(), bc.rct_raw());
      products.jBCParentIndexTable(bc.globalIndex());
      for (const auto& mcBC : mcBCs) {
        if (mcBC.globalBC() == bc.globalBC()) {
          bcSelMapping[mcBC.globalIndex()] = jetderiveddatautilities::setMCEventSelectionBit(bc); // note here we are setting the selection on the bc for the MC to the one in data. Is this correct?
          bcRctMapping[mcBC.globalIndex()] = bc.rct_raw();
          bcHadronicRateMapping[mcBC.globalIndex()] = getHadronicRate(bc);
        }
      }
    }
  }
  PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processBunchCrossings, "produces derived bunch crossing table", true);

  void processBunchCrossingsWithoutSels(soa::Join<aod::BCs, aod::Timestamps> const& bcs, aod::BCsFrom<o2::aod::Hash<"EMB"_h>> const& mcBCs)
  {
    bcSelMapping.clear();
    bcSelMapping.resize(mcBCs.size(), ~uint16_t{0});
    bcRctMapping.clear();
    bcRctMapping.resize(mcBCs.size(), ~uint32_t{0});
    bcHadronicRateMapping.clear();
    bcHadronicRateMapping.resize(bcs.size(), -1.0);
    for (const auto& bc : bcs) {
      products.jBCsTable(bc.runNumber(), bc.globalBC(), bc.triggerMask(), bc.timestamp(), ~uint32_t{0}, ~uint64_t{0}, ~uint32_t{0});
      products.jBCParentIndexTable(bc.globalIndex());
      bcHadronicRateMapping[bc.globalIndex()] = getHadronicRate(bc);
    }
  }
  PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processBunchCrossingsWithoutSels, "produces derived bunch crossing table with bunch crossing selections", false);

  void processCollisions(soa::Join<aod::Collisions, aod::EvSels, aod::FV0Mults, aod::FT0Mults, aod::CentFV0As, aod::CentFT0As, aod::CentFT0Cs, aod::CentFT0Ms, aod::CentFT0CVariant1s>::iterator const& collision, soa::Join<aod::BCs, aod::BcSels, aod::Timestamps> const&)
  {
    // shall we skip collisions without an associated detector level collision to embed?
    auto bc = collision.bc_as<soa::Join<aod::BCs, aod::BcSels, aod::Timestamps>>();
    hadronicRate = getHadronicRate(bc);
    uint64_t triggerBit = 0;
    if (config.includeTriggers) {
      triggerDecider.initCCDB(ccdb.service, bc.runNumber(), bc.timestamp(), jetderiveddatautilities::JTriggerMasks);
      triggerBit = jetderiveddatautilities::setTriggerSelectionBit(triggerDecider.getTriggerOfInterestResults(bc.globalBC()));
    }

    int upcGapResult = o2::aod::sgselector::NoGap;

    products.jCollisionsTable(collision.bcId(), collision.posX(), collision.posY(), collision.posZ(), collision.collisionTime(), collision.multFV0A(), collision.multFV0C(), collision.multFT0A(), collision.multFT0C(), collision.centFV0A(), -1.0, collision.centFT0A(), collision.centFT0C(), collision.centFT0M(), collision.centFT0CVariant1(), hadronicRate, collision.trackOccupancyInTimeRange(), collision.alias_raw(), jetderiveddatautilities::setEventSelectionBit(collision, upcGapResult), collision.rct_raw(), triggerBit); // note change multFT0C to multFT0M when problems with multFT0A are fixed
    products.jCollisionsParentIndexTable(collision.globalIndex());
  }
  PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processCollisions, "produces derived collision tables", true);

  void processCollisionsUPC(soa::Join<aod::Collisions, aod::EvSels, aod::FV0Mults, aod::FT0Mults, aod::CentFV0As, aod::CentFT0As, aod::CentFT0Cs, aod::CentFT0Ms, aod::CentFT0CVariant1s>::iterator const& collision, soa::Join<aod::BCs, aod::BcSels, aod::Timestamps, aod::Run3MatchedToBCSparse> const& bcs, aod::FT0s const&, aod::FV0As const&, aod::FDDs const&, aod::Zdcs const&)
  {
    // shall we skip collisions without an associated detector level collision to embed?
    auto bc = collision.bc_as<soa::Join<aod::BCs, aod::BcSels, aod::Timestamps, aod::Run3MatchedToBCSparse>>();
    hadronicRate = getHadronicRate(bc);
    uint64_t triggerBit = 0;
    if (config.includeTriggers) {
      triggerDecider.initCCDB(ccdb.service, bc.runNumber(), bc.timestamp(), jetderiveddatautilities::JTriggerMasks);
      triggerBit = jetderiveddatautilities::setTriggerSelectionBit(triggerDecider.getTriggerOfInterestResults(bc.globalBC()));
    }

    int upcGapResult = o2::aod::sgselector::NoGap;
    amplitudesFV0.clear();
    amplitudesFT0A.clear();
    amplitudesFT0C.clear();
    amplitudesFDDA.clear();
    amplitudesFDDC.clear();
    if (collision.has_foundBC()) {
      auto const upcBC = collision.foundBC_as<soa::Join<aod::BCs, aod::BcSels, aod::Timestamps, aod::Run3MatchedToBCSparse>>();
      auto const upcBCRange = udhelpers::compatibleBCs(collision, upcCuts.NDtcoll(), bcs, upcCuts.minNBCs());
      auto const upcResult = upcSelector.IsSelected(upcCuts, collision, upcBCRange, upcBC, &amplitudesFV0, &amplitudesFT0A, &amplitudesFT0C, &amplitudesFDDA, &amplitudesFDDC);
      upcGapResult = upcResult.value;
      if (upcGapResult != o2::aod::sgselector::SingleGapA && upcGapResult != o2::aod::sgselector::SingleGapC && upcGapResult != o2::aod::sgselector::DoubleGap) {
        amplitudesFV0.clear();
        amplitudesFT0A.clear();
        amplitudesFT0C.clear();
        amplitudesFDDA.clear();
        amplitudesFDDC.clear();
      }
    }
    float energyCommonZNA = -1.0;
    float energyCommonZNC = -1.0;
    float timeZNA = -1.0;
    float timeZNC = -1.0;
    if (bc.has_zdc()) {
      auto const& zdc = bc.zdc_as<aod::Zdcs>();
      energyCommonZNA = zdc.energyCommonZNA();
      energyCommonZNC = zdc.energyCommonZNC();
      timeZNA = zdc.timeZNA();
      timeZNC = zdc.timeZNC();
    }
    products.jCollisionUPCsTable(amplitudesFV0, amplitudesFT0A, amplitudesFT0C, amplitudesFDDA, amplitudesFDDC, energyCommonZNA, energyCommonZNC, timeZNA, timeZNC);

    products.jCollisionsTable(collision.bcId(), collision.posX(), collision.posY(), collision.posZ(), collision.collisionTime(), collision.multFV0A(), collision.multFV0C(), collision.multFT0A(), collision.multFT0C(), collision.centFV0A(), -1.0, collision.centFT0A(), collision.centFT0C(), collision.centFT0M(), collision.centFT0CVariant1(), hadronicRate, collision.trackOccupancyInTimeRange(), collision.alias_raw(), jetderiveddatautilities::setEventSelectionBit(collision, upcGapResult), collision.rct_raw(), triggerBit); // note change multFT0C to multFT0M when problems with multFT0A are fixed
    products.jCollisionsParentIndexTable(collision.globalIndex());
  }
  PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processCollisionsUPC, "produces derived collision tables with UPC information", false);

  void processCollisionsWithoutCentralityAndMultiplicity(soa::Join<aod::Collisions, aod::EvSels>::iterator const& collision, soa::Join<aod::BCs, aod::Timestamps> const&)
  {
    uint64_t triggerBit = 0;
    auto bc = collision.bc_as<soa::Join<aod::BCs, aod::Timestamps>>();
    hadronicRate = getHadronicRate(bc);
    if (config.includeTriggers) {
      triggerDecider.initCCDB(ccdb.service, bc.runNumber(), bc.timestamp(), jetderiveddatautilities::JTriggerMasks);
      triggerBit = jetderiveddatautilities::setTriggerSelectionBit(triggerDecider.getTriggerOfInterestResults(bc.globalBC()));
    }
    products.jCollisionsTable(collision.bcId(), collision.posX(), collision.posY(), collision.posZ(), collision.collisionTime(), -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, hadronicRate, -1, collision.alias_raw(), jetderiveddatautilities::setEventSelectionBit(collision), collision.rct_raw(), triggerBit);
    products.jCollisionsParentIndexTable(collision.globalIndex());
  }
  PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processCollisionsWithoutCentralityAndMultiplicity, "produces derived collision tables without centrality or multiplicity", false);

  void processCollisionsRun2(soa::Join<aod::Collisions, aod::EvSels, aod::FT0Mults, aod::CentRun2V0As, aod::CentRun2V0Ms>::iterator const& collision)
  {
    products.jCollisionsTable(collision.bcId(), collision.posX(), collision.posY(), collision.posZ(), -1.0, -1.0, -1.0, -1.0, -1.0, collision.centRun2V0A(), collision.centRun2V0M(), -1.0, -1.0, -1.0, -1.0, -1.0, -1, collision.alias_raw(), jetderiveddatautilities::setEventSelectionBit(collision), collision.rct_raw(), 0); // note change multFT0C to multFT0M when problems with multFT0A are fixed
    products.jCollisionsParentIndexTable(collision.globalIndex());
  }
  PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processCollisionsRun2, "produces derived collision tables for Run 2 data", false);

  void processCollisionsALICE3(aod::Collision const& collision)
  {
    products.jCollisionsTable(collision.bcId(), collision.posX(), collision.posY(), collision.posZ(), -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1, -1.0, 0, 0, 0);
    products.jCollisionsParentIndexTable(collision.globalIndex());
  }
  PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processCollisionsALICE3, "produces derived collision tables for ALICE 3 simulations", false);

  void processEMCalCollisionLabels(aod::EMCALMatchedCollision const& collision)
  {
    products.jCollisionsEMCalLabelTable(collision.ambiguous(), collision.isemcreadout());
  }
  PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processEMCalCollisionLabels, "produces derived collision labels for EMCal", false);

  void processMcCollisionLabels(soa::Join<aod::CollisionsFrom<o2::aod::Hash<"EMB"_h>>, aod::McCollisionLabelsFrom<o2::aod::Hash<"EMB"_h>>> const& mcdCollisions, aod::Collisions const& collisions, aod::McCollisionsFrom<o2::aod::Hash<"EMB"_h>> const&)
  {
    for (auto const& mcdCollision : mcdCollisions) {
      products.jMcCollisionsLabelMCDTable(mcdCollision.mcCollisionId()); // collision.mcCollisionId() returns -1 if collision has no associated mcCollision
      if (mcdCollision.has_mcCollision()) {
        auto const& mcCollision = mcdCollision.mcCollision_as<aod::McCollisionsFrom<o2::aod::Hash<"EMB"_h>>>();
        products.jCollisionMcInfosMCDTable(mcCollision.weight(), mcCollision.getSubGeneratorId());
      } else {
        products.jCollisionMcInfosMCDTable(0.0, jetderiveddatautilities::JCollisionSubGeneratorId::none);
      }
    }

    for (auto const& collision : collisions) {
      int32_t mcdCollisionId = collisionTomcdCollisionMapping[collision.globalIndex()];
      if (mcdCollisionId >= 0) {
        auto const& mcdCollision = mcdCollisions.iteratorAt(mcdCollisionId); // is this correct????!!!!!
        products.jMcCollisionsLabelTable(mcdCollision.mcCollisionId());      // collision.mcCollisionId() returns -1 if collision has no associated mcCollision
        if (mcdCollision.has_mcCollision()) {
          auto const& mcCollision = mcdCollision.mcCollision_as<aod::McCollisionsFrom<o2::aod::Hash<"EMB"_h>>>();
          products.jCollisionMcInfosTable(mcCollision.weight(), mcCollision.getSubGeneratorId());
        } else {
          products.jCollisionMcInfosTable(0.0, jetderiveddatautilities::JCollisionSubGeneratorId::none);
        }
      } else {
        products.jMcCollisionsLabelTable(-1);
        products.jCollisionMcInfosTable(0.0, jetderiveddatautilities::JCollisionSubGeneratorId::none);
      }
    }
  }
  PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processMcCollisionLabels, "produces derived MC collision labels table", true);

  void processMcCollisions(soa::Join<aod::McCollisionsFrom<o2::aod::Hash<"EMB"_h>>, aod::HepMCXSectionsFrom<o2::aod::Hash<"EMB"_h>>, aod::MultsExtraMCFrom<o2::aod::Hash<"EMB"_h>>, aod::McCentFT0MsFrom<o2::aod::Hash<"EMB"_h>>>::iterator const& mcCollision)
  {
    uint32_t selDecision = ~uint16_t{0};
    uint32_t rctDecision = ~uint32_t{0};
    float mcHadronicRate = -1.0;
    int32_t bcId = -1;
    if (!config.isMCGenOnly) {
      bcId = mcCollision.bcId();
      selDecision = bcSelMapping[bcId];
      rctDecision = bcRctMapping[bcId];
      mcHadronicRate = bcHadronicRateMapping[bcId];
    } else {
      products.jBCsTable(-1, -1, -1, -1, ~uint32_t{0}, ~uint32_t{0}, ~uint32_t{0});
      bcId = products.jBCsTable.lastIndex();
    }
    products.jMcCollisionsTable(bcId, mcCollision.posX(), mcCollision.posY(), mcCollision.posZ(), mcCollision.multMCFV0A(), mcCollision.multMCFT0A(), mcCollision.multMCFT0C(), mcCollision.centFT0M(), mcHadronicRate, mcCollision.weight(), mcCollision.accepted(), mcCollision.attempted(), mcCollision.xsectGen(), mcCollision.xsectErr(), mcCollision.ptHard(), selDecision, rctDecision, mcCollision.getGeneratorId(), mcCollision.getSubGeneratorId(), mcCollision.getSourceId(), mcCollision.impactParameter(), mcCollision.eventPlaneAngle());
    products.jMcCollisionsParentIndexTable(mcCollision.globalIndex());
  }
  PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processMcCollisions, "produces derived MC collision table", true);

  void processMcCollisionsWithoutCentralityAndMultiplicity(soa::Join<aod::McCollisionsFrom<o2::aod::Hash<"EMB"_h>>, aod::HepMCXSectionsFrom<o2::aod::Hash<"EMB"_h>>>::iterator const& mcCollision)
  {

    uint32_t selDecision = ~uint16_t{0};
    uint32_t rctDecision = ~uint32_t{0};
    float mcHadronicRate = -1.0;
    int32_t bcId = -1;
    if (!config.isMCGenOnly) {
      bcId = mcCollision.bcId();
      selDecision = bcSelMapping[bcId];
      rctDecision = bcRctMapping[bcId];
      mcHadronicRate = bcHadronicRateMapping[bcId];
    } else {
      products.jBCsTable(-1, -1, -1, -1, ~uint32_t{0}, ~uint32_t{0}, ~uint32_t{0});
      bcId = products.jBCsTable.lastIndex();
    }
    products.jMcCollisionsTable(bcId, mcCollision.posX(), mcCollision.posY(), mcCollision.posZ(), -1.0, -1.0, -1.0, -1.0, mcHadronicRate, mcCollision.weight(), mcCollision.accepted(), mcCollision.attempted(), mcCollision.xsectGen(), mcCollision.xsectErr(), mcCollision.ptHard(), selDecision, rctDecision, mcCollision.getGeneratorId(), mcCollision.getSubGeneratorId(), mcCollision.getSourceId(), mcCollision.impactParameter(), mcCollision.eventPlaneAngle());
    products.jMcCollisionsParentIndexTable(mcCollision.globalIndex());
  }
  PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processMcCollisionsWithoutCentralityAndMultiplicity, "produces derived MC collision table without centraility and multiplicity", false);

  void processMcCollisionsWithoutXsection(soa::Join<aod::McCollisionsFrom<o2::aod::Hash<"EMB"_h>>, aod::MultsExtraMCFrom<o2::aod::Hash<"EMB"_h>>, aod::McCentFT0MsFrom<o2::aod::Hash<"EMB"_h>>>::iterator const& mcCollision)
  {
    uint32_t selDecision = ~uint16_t{0};
    uint32_t rctDecision = ~uint32_t{0};
    float mcHadronicRate = -1.0;
    int32_t bcId = -1;
    if (!config.isMCGenOnly) {
      bcId = mcCollision.bcId();
      selDecision = bcSelMapping[bcId];
      rctDecision = bcRctMapping[bcId];
      mcHadronicRate = bcHadronicRateMapping[bcId];
    } else {
      products.jBCsTable(-1, -1, -1, -1, ~uint32_t{0}, ~uint32_t{0}, ~uint32_t{0});
      bcId = products.jBCsTable.lastIndex();
    }
    products.jMcCollisionsTable(bcId, mcCollision.posX(), mcCollision.posY(), mcCollision.posZ(), mcCollision.multMCFV0A(), mcCollision.multMCFT0A(), mcCollision.multMCFT0C(), mcCollision.centFT0M(), mcHadronicRate, mcCollision.weight(), 1, 1, 1.0, 1.0, 999.0, selDecision, rctDecision, mcCollision.getGeneratorId(), mcCollision.getSubGeneratorId(), mcCollision.getSourceId(), mcCollision.impactParameter(), mcCollision.eventPlaneAngle());
    products.jMcCollisionsParentIndexTable(mcCollision.globalIndex());
  }
  PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processMcCollisionsWithoutXsection, "produces derived MC collision table without cross section information", false);

  void processMcCollisionsWithoutCentralityAndMultiplicityAndXsection(aod::McCollisionsFrom<o2::aod::Hash<"EMB"_h>>::iterator const& mcCollision)
  {
    uint32_t selDecision = ~uint16_t{0};
    uint32_t rctDecision = ~uint32_t{0};
    float mcHadronicRate = -1.0;
    int32_t bcId = -1;
    if (!config.isMCGenOnly) {
      bcId = mcCollision.bcId();
      selDecision = bcSelMapping[bcId];
      rctDecision = bcRctMapping[bcId];
      mcHadronicRate = bcHadronicRateMapping[bcId];
    } else {
      products.jBCsTable(-1, -1, -1, -1, ~uint32_t{0}, ~uint32_t{0}, ~uint32_t{0});
      bcId = products.jBCsTable.lastIndex();
    }
    products.jMcCollisionsTable(bcId, mcCollision.posX(), mcCollision.posY(), mcCollision.posZ(), -1.0, -1.0, -1.0, -1.0, mcHadronicRate, mcCollision.weight(), 1, 1, 1.0, 1.0, 999.0, selDecision, rctDecision, mcCollision.getGeneratorId(), mcCollision.getSubGeneratorId(), mcCollision.getSourceId(), mcCollision.impactParameter(), mcCollision.eventPlaneAngle());
    products.jMcCollisionsParentIndexTable(mcCollision.globalIndex());
  }
  PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processMcCollisionsWithoutCentralityAndMultiplicityAndXsection, "produces derived MC collision table without centrality, multiplicity and cross section information", false);

  void processTrackSelectionForWeightedMC(soa::Join<aod::TracksFrom<o2::aod::Hash<"EMB"_h>>, aod::McTrackLabelsFrom<o2::aod::Hash<"EMB"_h>>> const& tracks, soa::Join<aod::CollisionsFrom<o2::aod::Hash<"EMB"_h>>, aod::McCollisionLabelsFrom<o2::aod::Hash<"EMB"_h>>> const&, aod::McCollisionsFrom<o2::aod::Hash<"EMB"_h>> const& mcCollisions, aod::McParticlesFrom<o2::aod::Hash<"EMB"_h>> const&)
  {
    bool hasMBGap = false;
    for (auto const& mcCollision : mcCollisions) {
      if (mcCollision.getSubGeneratorId() == jetderiveddatautilities::JCollisionSubGeneratorId::mbGap) {
        hasMBGap = true;
        break;
      }
    }
    if (hasMBGap) {
      for (auto const& track : tracks) {
        if (track.has_collision()) {
          auto const& trackCollision = track.collision_as<soa::Join<aod::CollisionsFrom<o2::aod::Hash<"EMB"_h>>, aod::McCollisionLabelsFrom<o2::aod::Hash<"EMB"_h>>>>();
          if (track.has_mcParticle() && trackCollision.has_mcCollision()) {
            auto const& trackMcCollision = trackCollision.mcCollision_as<aod::McCollisionsFrom<o2::aod::Hash<"EMB"_h>>>();
            auto const& particleMcCollision = track.mcParticle().mcCollision_as<aod::McCollisionsFrom<o2::aod::Hash<"EMB"_h>>>();
            if (trackMcCollision.globalIndex() != particleMcCollision.globalIndex() && trackMcCollision.getSubGeneratorId() != jetderiveddatautilities::JCollisionSubGeneratorId::mbGap && particleMcCollision.getSubGeneratorId() != jetderiveddatautilities::JCollisionSubGeneratorId::mbGap) {
              trackMCSelection[track.globalIndex()] = false;
            }
          }
        }
      }
    }
  }
  PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processTrackSelectionForWeightedMC, "select whether tracks should be dropped in weighted productions", false);

  void processTracks(aod::Collisions const& collisions, soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksCov, aod::TracksDCA, aod::TracksDCACov, aod::TrackSelection, aod::TrackSelectionExtension> const& tracks, soa::Join<aod::TracksFrom<o2::aod::Hash<"EMB"_h>>, aod::TracksExtraFrom<o2::aod::Hash<"EMB"_h>>, aod::TracksCovFrom<o2::aod::Hash<"EMB"_h>>, aod::TracksDCAFrom<o2::aod::Hash<"EMB"_h>>, aod::TracksDCACovFrom<o2::aod::Hash<"EMB"_h>>, aod::TrackSelectionFrom<o2::aod::Hash<"EMB"_h>>, aod::TrackSelectionExtensionFrom<o2::aod::Hash<"EMB"_h>>, aod::McTrackLabelsFrom<o2::aod::Hash<"EMB"_h>>> const& tracksMCD, aod::CollisionsFrom<o2::aod::Hash<"EMB"_h>> const& collisionsMCD) // need to check where in the framework assumes that the JTracks are always indexed the same as tracks
  {

    std::vector<bool> mcCollisionSelected(collisionsMCD.size(), false);
    for (auto const& collision : collisions) {
      auto collisionTracks = tracks.sliceBy(preslices.perCollisionTracks, collision.globalIndex());
      for (auto const& track : collisionTracks) {

        products.jTracksTable(track.collisionId(), track.pt(), track.eta(), track.phi(), jetderiveddatautilities::setTrackSelectionBit(track, track.dcaZ(), config.dcaZMax, true));
        auto trackParCov = getTrackParCov(track);
        auto xyzTrack = trackParCov.getXYZGlo();
        float sigmaDCAXYZ2;
        float dcaXYZ = getDcaXYZ(track, &sigmaDCAXYZ2);
        float dcaX = -99.0;
        float dcaY = -99.0;
        if (track.collisionId() >= 0) {
          auto const& trackCollision = track.collision_as<aod::Collisions>();
          dcaX = xyzTrack.X() - trackCollision.posX();
          dcaY = xyzTrack.Y() - trackCollision.posY();
        }

        products.jTracksExtraTable(dcaX, dcaY, track.dcaZ(), track.dcaXY(), dcaXYZ, std::sqrt(track.sigmaDcaZ2()), std::sqrt(track.sigmaDcaXY2()), std::sqrt(sigmaDCAXYZ2), track.sigma1Pt()); // why is this getSigmaZY
        products.jTracksParentIndexTable(track.globalIndex());
        products.jMcTracksLabelTable(-1);
        trackCollisionMapping[{track.globalIndex(), track.collisionId()}] = products.jTracksTable.lastIndex();
      }

      if (collisionTomcdCollisionMapping[collision.globalIndex()] >= 0) {

        auto collisionMCDTracks = tracksMCD.sliceBy(preslices.perCollisionTracksMCD, collisionTomcdCollisionMapping[collision.globalIndex()]);
        mcCollisionSelected[collisionTomcdCollisionMapping[collision.globalIndex()]] = true;
        for (auto const& track : collisionMCDTracks) {

          products.jTracksTable(collision.globalIndex(), track.pt(), track.eta(), track.phi(), jetderiveddatautilities::setTrackSelectionBit(track, track.dcaZ(), config.dcaZMax, trackMCSelection[track.globalIndex()], true));
          auto trackParCov = getTrackParCov(track);
          auto xyzTrack = trackParCov.getXYZGlo();
          float sigmaDCAXYZ2;
          float dcaXYZ = getDcaXYZ(track, &sigmaDCAXYZ2);
          float dcaX = -99.0;
          float dcaY = -99.0;
          if (track.collisionId() >= 0) {
            auto const& trackCollision = track.collision_as<aod::CollisionsFrom<o2::aod::Hash<"EMB"_h>>>();
            dcaX = xyzTrack.X() - trackCollision.posX();
            dcaY = xyzTrack.Y() - trackCollision.posY();
          }

          products.jTracksExtraTable(dcaX, dcaY, track.dcaZ(), track.dcaXY(), dcaXYZ, std::sqrt(track.sigmaDcaZ2()), std::sqrt(track.sigmaDcaXY2()), std::sqrt(sigmaDCAXYZ2), track.sigma1Pt()); // why is this getSigmaZY
          products.jTracksParentIndexTable(track.globalIndex());
          if (track.has_mcParticle()) {
            products.jMcTracksLabelTable(track.mcParticleId());
          } else {
            products.jMcTracksLabelTable(-1);
          }
          trackCollisionMCDMapping[{track.globalIndex(), track.collisionId()}] = products.jTracksTable.lastIndex();
        }
      }
    }
    /*
        for (int i = 0; i < collisionsMCD.size(); i++) {
          if (!mcCollisionSelected[i]) {
            auto collisionMCDTracks = tracksMCD.sliceBy(preslices.perCollisionTracksMCD, i);
            for (auto const& track : collisionMCDTracks) {
              products.jTracksTable(mcdcollisionToCollisionMapping[i], track.pt(), track.eta(), track.phi(), jetderiveddatautilities::setTrackSelectionBit(track, track.dcaZ(), config.dcaZMax, trackMCSelection[track.globalIndex()], true));
              auto trackParCov = getTrackParCov(track);
              auto xyzTrack = trackParCov.getXYZGlo();
              float sigmaDCAXYZ2;
              float dcaXYZ = getDcaXYZ(track, &sigmaDCAXYZ2);
              float dcaX = -99.0;
              float dcaY = -99.0;
              products.jTracksExtraTable(dcaX, dcaY, track.dcaZ(), track.dcaXY(), dcaXYZ, std::sqrt(track.sigmaDcaZ2()), std::sqrt(track.sigmaDcaXY2()), std::sqrt(sigmaDCAXYZ2), track.sigma1Pt()); // why is this getSigmaZY
              products.jTracksParentIndexTable(track.globalIndex());
              if (track.has_mcParticle()) {
                products.jMcTracksLabelTable(track.mcParticleId());
              } else {
                products.jMcTracksLabelTable(-1);
              }
              trackCollisionMCDMapping[{track.globalIndex(), track.collisionId()}] = products.jTracksTable.lastIndex();
            }
          }
        }

        for (auto const& track : tracks) {
          if (!track.has_collision()) {
            products.jTracksTable(track.collisionId(), track.pt(), track.eta(), track.phi(), jetderiveddatautilities::setTrackSelectionBit(track, track.dcaZ(), config.dcaZMax, trackMCSelection[track.globalIndex()]));
            float sigmaDCAXYZ2;
            float dcaXYZ = getDcaXYZ(track, &sigmaDCAXYZ2);
            float dcaX = -99.0;
            float dcaY = -99.0;
            products.jTracksExtraTable(dcaX, dcaY, track.dcaZ(), track.dcaXY(), dcaXYZ, std::sqrt(track.sigmaDcaZ2()), std::sqrt(track.sigmaDcaXY2()), std::sqrt(sigmaDCAXYZ2), track.sigma1Pt()); // why is this getSigmaZY
            products.jTracksParentIndexTable(track.globalIndex());
            products.jMcTracksLabelTable(-1);
            trackCollisionMapping[{track.globalIndex(), -1}] = products.jTracksTable.lastIndex();
          }
        }

        for (auto const& track : tracksMCD) {
          if (!track.has_collision()) {
            products.jTracksTable(track.collisionId(), track.pt(), track.eta(), track.phi(), jetderiveddatautilities::setTrackSelectionBit(track, track.dcaZ(), config.dcaZMax, trackMCSelection[track.globalIndex()], true));
            float sigmaDCAXYZ2;
            float dcaXYZ = getDcaXYZ(track, &sigmaDCAXYZ2);
            float dcaX = -99.0;
            float dcaY = -99.0;
            products.jTracksExtraTable(dcaX, dcaY, track.dcaZ(), track.dcaXY(), dcaXYZ, std::sqrt(track.sigmaDcaZ2()), std::sqrt(track.sigmaDcaXY2()), std::sqrt(sigmaDCAXYZ2), track.sigma1Pt()); // why is this getSigmaZY
            products.jTracksParentIndexTable(track.globalIndex());
            if (track.has_mcParticle()) {
              products.jMcTracksLabelTable(track.mcParticleId());
            } else {
              products.jMcTracksLabelTable(-1);
            }
            trackCollisionMapping[{track.globalIndex(), -1}] = products.jTracksTable.lastIndex();
          }
        }
          */
  }
  PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processTracks, "produces derived track table", true);

  void processTracksWithCollisionAssociator(aod::Collisions const& collisions, soa::Join<aod::BCs, aod::Timestamps> const&, soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksCov, aod::TracksDCA, aod::TracksDCACov, aod::TrackSelection, aod::TrackSelectionExtension> const&, aod::TrackAssoc const& assocCollisions)
  {
    runNumber = 0;
    for (auto const& collision : collisions) {
      auto collisionTrackIndices = assocCollisions.sliceBy(preslices.perCollisionTrackIndices, collision.globalIndex());
      for (auto const& collisionTrackIndex : collisionTrackIndices) {
        auto track = collisionTrackIndex.track_as<soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksCov, aod::TracksDCA, aod::TracksDCACov, aod::TrackSelection, aod::TrackSelectionExtension>>();
        auto trackParCov = getTrackParCov(track);
        if (track.collisionId() == collision.globalIndex()) {
          products.jTracksTable(collision.globalIndex(), track.pt(), track.eta(), track.phi(), jetderiveddatautilities::setTrackSelectionBit(track, track.dcaZ(), config.dcaZMax, trackMCSelection[track.globalIndex()]));
          products.jTracksParentIndexTable(track.globalIndex());
          auto xyzTrack = trackParCov.getXYZGlo();
          float sigmaDCAXYZ2;
          float dcaXYZ = getDcaXYZ(track, &sigmaDCAXYZ2);
          products.jTracksExtraTable(xyzTrack.X() - collision.posX(), xyzTrack.Y() - collision.posY(), track.dcaZ(), track.dcaXY(), dcaXYZ, std::sqrt(track.sigmaDcaZ2()), std::sqrt(track.sigmaDcaXY2()), std::sqrt(sigmaDCAXYZ2), track.sigma1Pt()); // why is this getSigmaZY
        } else {
          auto bc = collision.bc_as<soa::Join<aod::BCs, aod::Timestamps>>();
          initCCDB(bc, runNumber, ccdb, doprocessCollisionsRun2 ? config.ccdbPathGrp : config.ccdbPathGrpMag, lut, doprocessCollisionsRun2);
          o2::dataformats::DCA dcaCovInfo;
          dcaCovInfo.set(-999., -999., -999., -999., -999.);
          o2::dataformats::VertexBase collisionInfo;
          collisionInfo.setPos({collision.posX(), collision.posY(), collision.posZ()});
          collisionInfo.setCov(collision.covXX(), collision.covXY(), collision.covYY(), collision.covXZ(), collision.covYZ(), collision.covZZ());
          o2::base::Propagator::Instance()->propagateToDCABxByBz(collisionInfo, trackParCov, 2.f, noMatCorr, &dcaCovInfo);
          products.jTracksTable(collision.globalIndex(), trackParCov.getPt(), trackParCov.getEta(), trackParCov.getPhi(), jetderiveddatautilities::setTrackSelectionBit(track, dcaCovInfo.getZ(), config.dcaZMax, trackMCSelection[track.globalIndex()])); // only qualitytracksWDCA are a reliable selection
          products.jTracksParentIndexTable(track.globalIndex());
          auto xyzTrack = trackParCov.getXYZGlo();
          float dcaXY = dcaCovInfo.getY();
          float dcaZ = dcaCovInfo.getZ();
          float dcaXYZ = std::sqrt(dcaXY * dcaXY + dcaZ * dcaZ);
          float covYY = dcaCovInfo.getSigmaY2();
          float covZZ = dcaCovInfo.getSigmaZ2();
          float covYZ = dcaCovInfo.getSigmaYZ();
          float sigmaDCAXYZ;
          if (dcaXYZ < o2::constants::math::Almost0) {
            sigmaDCAXYZ = o2::constants::math::VeryBig; // Protection against division by zero
          } else {
            sigmaDCAXYZ = covYY * (2.f * dcaXY / dcaXYZ) * (2.f * dcaXY / dcaXYZ) + covZZ * (2.f * dcaZ / dcaXYZ) * (2.f * dcaZ / dcaXYZ) + 2.f * covYZ * (2.f * dcaXY / dcaXYZ) * (2.f * dcaZ / dcaXYZ);
          }
          products.jTracksExtraTable(xyzTrack.X() - collision.posX(), xyzTrack.Y() - collision.posY(), dcaZ, dcaXY, dcaXYZ, std::sqrt(covZZ), std::sqrt(covYY), std::sqrt(sigmaDCAXYZ), std::sqrt(trackParCov.getSigma1Pt2()));
        }
        trackCollisionMapping[{track.globalIndex(), collision.globalIndex()}] = products.jTracksTable.lastIndex();
      }
    }
  }
  PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processTracksWithCollisionAssociator, "produces derived track table taking into account track-to-collision associations", false);

  /*

    void processFwdTracks(aod::FwdTrack const& track, aod::Collisions const&) //this is meant just for matching for dimuons. If needed for analysis the table needs to be extended
    {
      products.jFwdTracksTable(track.collisionId(), track.pt(), track.eta(), track.phi());
      products.jFwdTracksParentIndexTable(track.globalIndex());
      fwdTrackCollisionMapping[{track.globalIndex(), track.collisionId()}] = products.jFwdTracksTable.lastIndex();
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processFwdTracks, "produces derived forward track table", false);

  */

  void processTracksRun2(soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksCov, aod::TracksDCA, aod::TrackSelection, aod::TrackSelectionExtension>::iterator const& track)
  {
    // TracksDCACov table is not yet available for Run 2 converted data. Remove this process function and use only processTracks when that becomes available.
    products.jTracksTable(track.collisionId(), track.pt(), track.eta(), track.phi(), jetderiveddatautilities::setTrackSelectionBit(track, track.dcaZ(), config.dcaZMax, trackMCSelection[track.globalIndex()]));
    float sigmaDCAXYZ2 = 0.0;
    float dcaXYZ = getDcaXYZ(track, &sigmaDCAXYZ2);
    float dcaX = -99.0;
    float dcaY = -99.0;

    products.jTracksExtraTable(dcaX, dcaY, track.dcaZ(), track.dcaXY(), dcaXYZ, std::sqrt(1.), std::sqrt(1.), std::sqrt(sigmaDCAXYZ2), track.sigma1Pt()); // dummy values - will be fixed when TracksDCACov table is available for Run 2
    products.jTracksParentIndexTable(track.globalIndex());
    trackCollisionMapping[{track.globalIndex(), track.collisionId()}] = products.jTracksTable.lastIndex();
  }
  PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processTracksRun2, "produces derived track table for Run2 AO2Ds", false);

  void processMcTrackLabelsWithCollisionAssociator(aod::Collisions const& collisions, soa::Join<aod::Tracks, aod::McTrackLabels> const&, aod::TrackAssoc const& assocCollisions)
  {
    for (auto const& collision : collisions) {
      auto collisionTrackIndices = assocCollisions.sliceBy(preslices.perCollisionTrackIndices, collision.globalIndex());
      for (auto const& collisionTrackIndex : collisionTrackIndices) {
        auto track = collisionTrackIndex.track_as<soa::Join<aod::Tracks, aod::McTrackLabels>>();
        if (track.has_mcParticle()) {
          products.jMcTracksLabelTable(track.mcParticleId());
        } else {
          products.jMcTracksLabelTable(-1);
        }
      }
    }
  }
  PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processMcTrackLabelsWithCollisionAssociator, "produces derived track labels table taking into account track-to-collision associations", false);

  void processMcFwdTrackLabels(soa::Join<aod::FwdTracks, aod::McFwdTrackLabels>::iterator const& track)
  {
    if (track.has_mcParticle()) {
      products.jMcFwdTracksLabelTable(track.mcParticleId());
    } else {
      products.jMcFwdTracksLabelTable(-1);
    }
  }
  PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processMcFwdTrackLabels, "produces derived forward track labels table", false);

  void processParticles(aod::McParticlesFrom<o2::aod::Hash<"EMB"_h>>::iterator const& particle)
  {
    std::vector<int32_t> mothersId;
    if (particle.has_mothers()) {
      auto mothersIdTemps = particle.mothersIds();
      for (auto mothersIdTemp : mothersIdTemps) {
        mothersId.push_back(mothersIdTemp);
      }
    }
    int daughtersId[2] = {-1, -1};
    if (particle.has_daughters()) {
      auto i = 0;
      for (auto daughterId : particle.daughtersIds()) {
        if (i > 1) {
          break;
        }
        daughtersId[i] = daughterId;
        i++;
      }
    }
    products.jMcParticlesTable(particle.mcCollisionId(), particle.pt(), particle.eta(), particle.phi(), particle.y(), particle.e(), particle.pdgCode(), particle.statusCode(), particle.flags(), particle.vx(), particle.vy(), particle.vz(), mothersId, daughtersId);
    products.jParticlesParentIndexTable(particle.globalIndex());
  }
  PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processParticles, "produces derived parrticle table", true);

  void processClusters(aod::Collision const&, aod::EMCALClusters const& clusters, aod::EMCALClusterCells const& cells, aod::Calos const&, aod::EMCALMatchedTracks const& matchedTracks, soa::Join<aod::Tracks, aod::TracksExtra> const&)
  {

    for (auto const& cluster : clusters) {

      auto const clusterCells = cells.sliceBy(preslices.perClusterCells, cluster.globalIndex());

      float leadingCellEnergy = -1.0;
      float subleadingCellEnergy = -1.0;
      int leadingCellNumber = -1;
      int subleadingCellNumber = -1;
      for (auto const& clutserCell : clusterCells) {
        float cellAmplitude = clutserCell.calo().amplitude();
        int cellNumber = clutserCell.calo().cellNumber();
        if (cellAmplitude > subleadingCellEnergy) {
          subleadingCellEnergy = cellAmplitude;
          subleadingCellNumber = cellNumber;
        }
        if (subleadingCellEnergy > leadingCellEnergy) {
          std::swap(leadingCellEnergy, subleadingCellEnergy);
          std::swap(leadingCellNumber, subleadingCellNumber);
        }
      }

      products.jClustersTable(cluster.collisionId(), cluster.id(), cluster.energy(), cluster.coreEnergy(), cluster.rawEnergy(), cluster.eta(), cluster.phi(), cluster.m02(), cluster.m20(), cluster.nCells(), cluster.time(), cluster.isExotic(), cluster.distanceToBadChannel(), cluster.nlm(), cluster.definition(), leadingCellEnergy, subleadingCellEnergy, leadingCellNumber, subleadingCellNumber);
      products.jClustersParentIndexTable(cluster.globalIndex());
      const auto jClusterIndex = products.jClustersTable.lastIndex();

      auto const clusterTracks = matchedTracks.sliceBy(preslices.perClusterTracks, cluster.globalIndex());
      std::vector<int32_t> clusterTrackIDs;
      for (const auto& clusterTrack : clusterTracks) {
        auto JClusterID = trackCollisionMapping.find({clusterTrack.trackId(), cluster.collisionId()}); // does EMCal use its own associator?
        if (JClusterID == trackCollisionMapping.end()) {
          LOGP(error, "EMCal-matched track {} has no JTracks entry for collision {}; dropping this cluster-track match", clusterTrack.trackId(), cluster.collisionId());
          continue;
        }
        clusterTrackIDs.push_back(JClusterID->second);
        auto emcTrack = clusterTrack.track_as<soa::Join<aod::Tracks, aod::TracksExtra>>();
        products.jTracksEMCalTable(jClusterIndex, JClusterID->second, emcTrack.trackEtaEmcal(), emcTrack.trackPhiEmcal(), clusterTrack.deltaEta(), clusterTrack.deltaPhi());
      }
      products.jClustersMatchedTracksTable(clusterTrackIDs);
    }
  }
  PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processClusters, "produces derived cluster tables", false);

  void processMcClusterLabels(aod::EMCALMCCluster const& cluster)
  {
    std::vector<int32_t> particleIds;
    for (auto particleId : cluster.mcParticleIds()) {
      particleIds.push_back(particleId);
    }
    std::vector<float> amplitudeA;
    auto amplitudeASpan = cluster.amplitudeA();
    std::copy(amplitudeASpan.begin(), amplitudeASpan.end(), std::back_inserter(amplitudeA));
    products.jMcClustersLabelTable(particleIds, amplitudeA);
  }
  PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processMcClusterLabels, "produces derived cluster particle label table", false);
  /*
    void processD0Collisions(aod::HfD0CollIds::iterator const& D0Collision)
    {
      products.jD0CollisionIdsTable(D0Collision.collisionId());
    }

    void processD0McCollisions(aod::HfD0McCollIdsFrom<o2::aod::Hash<"EMB"_h>>::iterator const& D0McCollision)
    {
      products.jD0McCollisionIdsTable(D0McCollision.mcCollisionId());
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processD0McCollisions, "produces derived index for D0 MC collisions", false);

    void processD0(aod::HfD0Idss const& D0Candidates, aod::Tracks const&, aod::HfD0IdssFrom<o2::aod::Hash<"EMB"_h>> const& D0CandidatesMCD, aod::TracksFrom<o2::aod::Hash<"EMB"_h>> const&)
    {
      for (auto const& D0Candidate : D0Candidates) {
        auto JProng0ID = trackCollisionMapping.find({D0Candidate.prong0Id(), D0Candidate.prong0_as<aod::Tracks>().collisionId()});
        auto JProng1ID = trackCollisionMapping.find({D0Candidate.prong1Id(), D0Candidate.prong1_as<aod::Tracks>().collisionId()});
        if (withCollisionAssociator) {
          JProng0ID = trackCollisionMapping.find({D0Candidate.prong0Id(), D0Candidate.collisionId()});
          JProng1ID = trackCollisionMapping.find({D0Candidate.prong1Id(), D0Candidate.collisionId()});
        }
        products.jD0IdsTable(D0Candidate.collisionId(), JProng0ID->second, JProng1ID->second);
      }
      // need to order them by collision though. Actually no this should be done in the HF
      for (auto const& D0Candidate : D0CandidatesMCD) {
        auto JProng0ID = trackCollisionMCDMapping.find({D0Candidate.prong0Id(), D0Candidate.prong0_as<aod::Tracks>().collisionId()});
        auto JProng1ID = trackCollisionMCDMapping.find({D0Candidate.prong1Id(), D0Candidate.prong1_as<aod::Tracks>().collisionId()});
        if (withCollisionAssociator) {
          JProng0ID = trackCollisionMCDMapping.find({D0Candidate.prong0Id(), D0Candidate.collisionId()});
          JProng1ID = trackCollisionMCDMapping.find({D0Candidate.prong1Id(), D0Candidate.collisionId()});
        }
        products.jD0IdsTable(D0Candidate.collisionId(), JProng0ID->second, JProng1ID->second);
      }
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processD0, "produces derived index for D0 candidates", false);

    void processD0MC(aod::HfD0PIds::iterator const& D0Particle)
    {
      products.jD0ParticleIdsTable(D0Particle.mcCollisionId(), D0Particle.mcParticleId());
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processD0MC, "produces derived index for D0 particles", false);

    void processDplusCollisions(aod::HfDplusCollIds::iterator const& DplusCollision)
    {
      products.jDplusCollisionIdsTable(DplusCollision.collisionId());
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processDplusCollisions, "produces derived index for Dplus collisions", false);

    void processDplusMcCollisions(aod::HfDplusMcCollIds::iterator const& DplusMcCollision)
    {
      products.jDplusMcCollisionIdsTable(DplusMcCollision.mcCollisionId());
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processDplusMcCollisions, "produces derived index for Dplus MC collisions", false);

    void processDplus(aod::HfDplusIds::iterator const& DplusCandidate, aod::Tracks const&)
    {
      auto JProng0ID = trackCollisionMapping.find({DplusCandidate.prong0Id(), DplusCandidate.prong0_as<aod::Tracks>().collisionId()});
      auto JProng1ID = trackCollisionMapping.find({DplusCandidate.prong1Id(), DplusCandidate.prong1_as<aod::Tracks>().collisionId()});
      auto JProng2ID = trackCollisionMapping.find({DplusCandidate.prong2Id(), DplusCandidate.prong2_as<aod::Tracks>().collisionId()});
      if (withCollisionAssociator) {
        JProng0ID = trackCollisionMapping.find({DplusCandidate.prong0Id(), DplusCandidate.collisionId()});
        JProng1ID = trackCollisionMapping.find({DplusCandidate.prong1Id(), DplusCandidate.collisionId()});
        JProng2ID = trackCollisionMapping.find({DplusCandidate.prong2Id(), DplusCandidate.collisionId()});
      }
      products.jDplusIdsTable(DplusCandidate.collisionId(), JProng0ID->second, JProng1ID->second, JProng2ID->second);
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processDplus, "produces derived index for Dplus candidates", false);

    void processDplusMC(aod::HfDplusPIds::iterator const& DplusParticle)
    {
      products.jDplusParticleIdsTable(DplusParticle.mcCollisionId(), DplusParticle.mcParticleId());
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processDplusMC, "produces derived index for Dplus particles", false);

    void processDsCollisions(aod::HfDsCollIds::iterator const& DsCollision)
    {
      products.jDsCollisionIdsTable(DsCollision.collisionId());
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processDsCollisions, "produces derived index for Ds collisions", false);

    void processDsMcCollisions(aod::HfDsMcCollIds::iterator const& DsMcCollision)
    {
      products.jDsMcCollisionIdsTable(DsMcCollision.mcCollisionId());
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processDsMcCollisions, "produces derived index for Ds MC collisions", false);

    void processDs(aod::HfDsIds::iterator const& DsCandidate, aod::Tracks const&)
    {
      auto JProng0ID = trackCollisionMapping.find({DsCandidate.prong0Id(), DsCandidate.prong0_as<aod::Tracks>().collisionId()});
      auto JProng1ID = trackCollisionMapping.find({DsCandidate.prong1Id(), DsCandidate.prong1_as<aod::Tracks>().collisionId()});
      auto JProng2ID = trackCollisionMapping.find({DsCandidate.prong2Id(), DsCandidate.prong2_as<aod::Tracks>().collisionId()});
      if (withCollisionAssociator) {
        JProng0ID = trackCollisionMapping.find({DsCandidate.prong0Id(), DsCandidate.collisionId()});
        JProng1ID = trackCollisionMapping.find({DsCandidate.prong1Id(), DsCandidate.collisionId()});
        JProng2ID = trackCollisionMapping.find({DsCandidate.prong2Id(), DsCandidate.collisionId()});
      }
      products.jDsIdsTable(DsCandidate.collisionId(), JProng0ID->second, JProng1ID->second, JProng2ID->second);
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processDs, "produces derived index for Ds candidates", false);

    void processDsMC(aod::HfDsPIds::iterator const& DsParticle)
    {
      products.jDsParticleIdsTable(DsParticle.mcCollisionId(), DsParticle.mcParticleId());
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processDsMC, "produces derived index for Ds particles", false);

    void processDstarCollisions(aod::HfDstarCollIds::iterator const& DstarCollision)
    {
      products.jDstarCollisionIdsTable(DstarCollision.collisionId());
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processDstarCollisions, "produces derived index for Dstar collisions", false);

    void processDstarMcCollisions(aod::HfDstarMcCollIds::iterator const& DstarMcCollision)
    {
      products.jDstarMcCollisionIdsTable(DstarMcCollision.mcCollisionId());
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processDstarMcCollisions, "produces derived index for Dstar MC collisions", false);

    void processDstar(aod::HfDstarIds::iterator const& DstarCandidate, aod::Tracks const&)
    {
      auto JProng0ID = trackCollisionMapping.find({DstarCandidate.prong0Id(), DstarCandidate.prong0_as<aod::Tracks>().collisionId()});
      auto JProng1ID = trackCollisionMapping.find({DstarCandidate.prong1Id(), DstarCandidate.prong1_as<aod::Tracks>().collisionId()});
      auto JProng2ID = trackCollisionMapping.find({DstarCandidate.prong2Id(), DstarCandidate.prong2_as<aod::Tracks>().collisionId()});
      if (withCollisionAssociator) {
        JProng0ID = trackCollisionMapping.find({DstarCandidate.prong0Id(), DstarCandidate.collisionId()});
        JProng1ID = trackCollisionMapping.find({DstarCandidate.prong1Id(), DstarCandidate.collisionId()});
        JProng2ID = trackCollisionMapping.find({DstarCandidate.prong2Id(), DstarCandidate.collisionId()});
      }
      products.jDstarIdsTable(DstarCandidate.collisionId(), JProng0ID->second, JProng1ID->second, JProng2ID->second);
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processDstar, "produces derived index for Dstar candidates", false);

    void processDstarMC(aod::HfDstarPIds::iterator const& DstarParticle)
    {
      products.jDstarParticleIdsTable(DstarParticle.mcCollisionId(), DstarParticle.mcParticleId());
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processDstarMC, "produces derived index for Dstar particles", false);

    void processLcCollisions(aod::HfLcCollIds::iterator const& LcCollision)
    {
      products.jLcCollisionIdsTable(LcCollision.collisionId());
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processLcCollisions, "produces derived index for Lc collisions", false);

    void processLcMcCollisions(aod::HfLcMcCollIds::iterator const& LcMcCollision)
    {
      products.jLcMcCollisionIdsTable(LcMcCollision.mcCollisionId());
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processLcMcCollisions, "produces derived index for Lc MC collisions", false);

    void processLc(aod::HfLcIds::iterator const& LcCandidate, aod::Tracks const&)
    {
      auto JProng0ID = trackCollisionMapping.find({LcCandidate.prong0Id(), LcCandidate.prong0_as<aod::Tracks>().collisionId()});
      auto JProng1ID = trackCollisionMapping.find({LcCandidate.prong1Id(), LcCandidate.prong1_as<aod::Tracks>().collisionId()});
      auto JProng2ID = trackCollisionMapping.find({LcCandidate.prong2Id(), LcCandidate.prong2_as<aod::Tracks>().collisionId()});
      if (withCollisionAssociator) {
        JProng0ID = trackCollisionMapping.find({LcCandidate.prong0Id(), LcCandidate.collisionId()});
        JProng1ID = trackCollisionMapping.find({LcCandidate.prong1Id(), LcCandidate.collisionId()});
        JProng2ID = trackCollisionMapping.find({LcCandidate.prong2Id(), LcCandidate.collisionId()});
      }
      products.jLcIdsTable(LcCandidate.collisionId(), JProng0ID->second, JProng1ID->second, JProng2ID->second);
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processLc, "produces derived index for Lc candidates", false);

    void processLcMC(aod::HfLcPIds::iterator const& LcParticle)
    {
      products.jLcParticleIdsTable(LcParticle.mcCollisionId(), LcParticle.mcParticleId());
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processLcMC, "produces derived index for Lc particles", false);

    void processB0Collisions(aod::HfB0CollIds::iterator const& B0Collision)
    {
      products.jB0CollisionIdsTable(B0Collision.collisionId());
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processB0Collisions, "produces derived index for B0 collisions", false);

    void processB0McCollisions(aod::HfB0McCollIds::iterator const& B0McCollision)
    {
      products.jB0McCollisionIdsTable(B0McCollision.mcCollisionId());
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processB0McCollisions, "produces derived index for B0 MC collisions", false);

    void processB0(aod::HfB0Ids::iterator const& B0Candidate, aod::Tracks const&)
    {
      auto JProng0ID = trackCollisionMapping.find({B0Candidate.prong0Id(), B0Candidate.prong0_as<aod::Tracks>().collisionId()});
      auto JProng1ID = trackCollisionMapping.find({B0Candidate.prong1Id(), B0Candidate.prong1_as<aod::Tracks>().collisionId()});
      auto JProng2ID = trackCollisionMapping.find({B0Candidate.prong2Id(), B0Candidate.prong2_as<aod::Tracks>().collisionId()});
      auto JProng3ID = trackCollisionMapping.find({B0Candidate.prong3Id(), B0Candidate.prong3_as<aod::Tracks>().collisionId()});
      if (withCollisionAssociator) {
        JProng0ID = trackCollisionMapping.find({B0Candidate.prong0Id(), B0Candidate.collisionId()});
        JProng1ID = trackCollisionMapping.find({B0Candidate.prong1Id(), B0Candidate.collisionId()});
        JProng2ID = trackCollisionMapping.find({B0Candidate.prong2Id(), B0Candidate.collisionId()});
        JProng3ID = trackCollisionMapping.find({B0Candidate.prong3Id(), B0Candidate.collisionId()});
      }
      products.jB0IdsTable(B0Candidate.collisionId(), JProng0ID->second, JProng1ID->second, JProng2ID->second, JProng3ID->second);
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processB0, "produces derived index for B0 candidates", false);

    void processB0MC(aod::HfB0PIds::iterator const& B0Particle)
    {
      products.jB0ParticleIdsTable(B0Particle.mcCollisionId(), B0Particle.mcParticleId());
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processB0MC, "produces derived index for B0 particles", false);

    void processBplusCollisions(aod::HfBplusCollIds::iterator const& BplusCollision)
    {
      products.jBplusCollisionIdsTable(BplusCollision.collisionId());
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processBplusCollisions, "produces derived index for Bplus collisions", false);

    void processBplusMcCollisions(aod::HfBplusMcCollIds::iterator const& BplusMcCollision)
    {
      products.jBplusMcCollisionIdsTable(BplusMcCollision.mcCollisionId());
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processBplusMcCollisions, "produces derived index for Bplus MC collisions", false);

    void processBplus(aod::HfBplusIds::iterator const& BplusCandidate, aod::Tracks const&)
    {
      auto JProng0ID = trackCollisionMapping.find({BplusCandidate.prong0Id(), BplusCandidate.prong0_as<aod::Tracks>().collisionId()});
      auto JProng1ID = trackCollisionMapping.find({BplusCandidate.prong1Id(), BplusCandidate.prong1_as<aod::Tracks>().collisionId()});
      auto JProng2ID = trackCollisionMapping.find({BplusCandidate.prong2Id(), BplusCandidate.prong2_as<aod::Tracks>().collisionId()});
      if (withCollisionAssociator) {
        JProng0ID = trackCollisionMapping.find({BplusCandidate.prong0Id(), BplusCandidate.collisionId()});
        JProng1ID = trackCollisionMapping.find({BplusCandidate.prong1Id(), BplusCandidate.collisionId()});
        JProng2ID = trackCollisionMapping.find({BplusCandidate.prong2Id(), BplusCandidate.collisionId()});
      }
      products.jBplusIdsTable(BplusCandidate.collisionId(), JProng0ID->second, JProng1ID->second, JProng2ID->second);
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processBplus, "produces derived index for Bplus candidates", false);

    void processBplusMC(aod::HfBplusPIds::iterator const& BplusParticle)
    {
      products.jBplusParticleIdsTable(BplusParticle.mcCollisionId(), BplusParticle.mcParticleId());
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processBplusMC, "produces derived index for Bplus particles", false);

    void processXicToXiPiPiCollisions(aod::HfXicToXiPiPiCollIds::iterator const& XicToXiPiPiCollision)
    {
      products.jXicToXiPiPiCollisionIdsTable(XicToXiPiPiCollision.collisionId());
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processXicToXiPiPiCollisions, "produces derived index for XicToXiPiPi collisions", false);

    void processXicToXiPiPiMcCollisions(aod::HfXicToXiPiPiMcCollIds::iterator const& XicToXiPiPiMcCollision)
    {
      products.jXicToXiPiPiMcCollisionIdsTable(XicToXiPiPiMcCollision.mcCollisionId());
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processXicToXiPiPiMcCollisions, "produces derived index for XicToXiPiPi MC collisions", false);

    void processXicToXiPiPi(aod::HfXicToXiPiPiIds::iterator const& XicToXiPiPiCandidate, aod::Tracks const&)
    {
      auto JProng0ID = trackCollisionMapping.find({XicToXiPiPiCandidate.prong0Id(), XicToXiPiPiCandidate.prong0_as<aod::Tracks>().collisionId()});
      auto JProng1ID = trackCollisionMapping.find({XicToXiPiPiCandidate.prong1Id(), XicToXiPiPiCandidate.prong1_as<aod::Tracks>().collisionId()});
      auto JProng2ID = trackCollisionMapping.find({XicToXiPiPiCandidate.prong2Id(), XicToXiPiPiCandidate.prong2_as<aod::Tracks>().collisionId()});
      auto JProng3ID = trackCollisionMapping.find({XicToXiPiPiCandidate.prong3Id(), XicToXiPiPiCandidate.prong3_as<aod::Tracks>().collisionId()});
      auto JProng4ID = trackCollisionMapping.find({XicToXiPiPiCandidate.prong4Id(), XicToXiPiPiCandidate.prong4_as<aod::Tracks>().collisionId()});
      if (withCollisionAssociator) {
        JProng0ID = trackCollisionMapping.find({XicToXiPiPiCandidate.prong0Id(), XicToXiPiPiCandidate.collisionId()});
        JProng1ID = trackCollisionMapping.find({XicToXiPiPiCandidate.prong1Id(), XicToXiPiPiCandidate.collisionId()});
        JProng2ID = trackCollisionMapping.find({XicToXiPiPiCandidate.prong2Id(), XicToXiPiPiCandidate.collisionId()});
        JProng3ID = trackCollisionMapping.find({XicToXiPiPiCandidate.prong3Id(), XicToXiPiPiCandidate.collisionId()});
        JProng4ID = trackCollisionMapping.find({XicToXiPiPiCandidate.prong4Id(), XicToXiPiPiCandidate.collisionId()});
      }
      products.jXicToXiPiPiIdsTable(XicToXiPiPiCandidate.collisionId(), JProng0ID->second, JProng1ID->second, JProng2ID->second, JProng3ID->second, JProng4ID->second);
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processXicToXiPiPi, "produces derived index for XicToXiPiPi candidates", false);

    void processXicToXiPiPiMC(aod::HfXicToXiPiPiPIds::iterator const& XicToXiPiPiParticle)
    {
      products.jXicToXiPiPiParticleIdsTable(XicToXiPiPiParticle.mcCollisionId(), XicToXiPiPiParticle.mcParticleId());
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processXicToXiPiPiMC, "produces derived index for XicToXiPiPi particles", false);

    void processV0(aod::V0Indices::iterator const& V0Candidate, aod::Tracks const&)
    {
      auto JPosTrackID = trackCollisionMapping.find({V0Candidate.posTrackId(), V0Candidate.posTrack_as<aod::Tracks>().collisionId()});
      auto JNegTrackID = trackCollisionMapping.find({V0Candidate.negTrackId(), V0Candidate.negTrack_as<aod::Tracks>().collisionId()});
      if (withCollisionAssociator) {
        JPosTrackID = trackCollisionMapping.find({V0Candidate.posTrackId(), V0Candidate.collisionId()});
        JNegTrackID = trackCollisionMapping.find({V0Candidate.negTrackId(), V0Candidate.collisionId()});
      }
      products.jV0IdsTable(V0Candidate.collisionId(), JPosTrackID->second, JNegTrackID->second);
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processV0, "produces derived index for V0 candidates", false);

    void processV0MC(aod::McCollision const& mcCollision, aod::McParticles const& particles)
    { // can loop over McV0Labels tables if we want to only store matched V0Particles
      bool filledV0McCollisionTable = false;
      for (auto const& particle : particles) {
        if (jetv0utilities::isV0Particle(particles, particle, config.v0ChargedDecaysOnly)) {
          if (!filledV0McCollisionTable) {
            products.jV0McCollisionsTable(mcCollision.posX(), mcCollision.posY(), mcCollision.posZ());
            products.jV0McCollisionIdsTable(mcCollision.globalIndex());
            filledV0McCollisionTable = true;
          }
          std::vector<int32_t> mothersId;
          if (particle.has_mothers()) {
            auto mothersIdTemps = particle.mothersIds();
            for (auto mothersIdTemp : mothersIdTemps) {
              mothersId.push_back(mothersIdTemp);
            }
          }
          int daughtersId[2] = {-1, -1};
          if (particle.has_daughters()) {
            auto i = 0;
            for (auto daughterId : particle.daughtersIds()) {
              if (i > 1) {
                break;
              }
              daughtersId[i] = daughterId;
              i++;
            }
          }
          auto pdgParticle = pdgDatabase->GetParticle(particle.pdgCode());
          products.jV0McsTable(products.jV0McCollisionsTable.lastIndex(), particle.pt(), particle.eta(), particle.phi(), particle.y(), particle.e(), pdgParticle->Mass(), particle.pdgCode(), particle.statusCode(), particle.flags(), jetv0utilities::setV0ParticleDecayBit(particles, particle));
          products.jV0McIdsTable(mcCollision.globalIndex(), particle.globalIndex(), mothersId, daughtersId);
        }
      }
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processV0MC, "produces V0 particles", false);

    void processDielectronCollisions(aod::ReducedEventsInfo::iterator const& DielectronCollision)
    {
      products.jDielectronCollisionIdsTable(DielectronCollision.collisionId());
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processDielectronCollisions, "produces derived index for Dielectron collisions", false);

    void processDielectron(aod::DielectronInfo const& DielectronCandidate, aod::Tracks const&)
    {
      auto JProng0ID = trackCollisionMapping.find({DielectronCandidate.prong0Id(), DielectronCandidate.prong0_as<aod::Tracks>().collisionId()});
      auto JProng1ID = trackCollisionMapping.find({DielectronCandidate.prong1Id(), DielectronCandidate.prong1_as<aod::Tracks>().collisionId()});
      if (withCollisionAssociator) {
        JProng0ID = trackCollisionMapping.find({DielectronCandidate.prong0Id(), DielectronCandidate.collisionId()});
        JProng1ID = trackCollisionMapping.find({DielectronCandidate.prong1Id(), DielectronCandidate.collisionId()});
      }
      products.jDielectronIdsTable(DielectronCandidate.collisionId(), JProng0ID->second, JProng1ID->second);
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processDielectron, "produces derived index for Dielectron candidates", false);

    void processDielectronMc(aod::McCollision const& mcCollision, aod::McParticles const& particles)
    {
      bool filledDielectronMcCollisionTable = false;
      for (auto const& particle : particles) {
        if (jetdqutilities::isDielectronParticle(particles, particle)) {
          if (!filledDielectronMcCollisionTable) {
            products.jDielectronMcCollisionsTable(mcCollision.posX(), mcCollision.posY(), mcCollision.posZ());
            products.jDielectronMcCollisionIdsTable(mcCollision.globalIndex());
            filledDielectronMcCollisionTable = true;
          }
          std::vector<int32_t> mothersId;
          if (particle.has_mothers()) {
            auto mothersIdTemps = particle.mothersIds();
            for (auto mothersIdTemp : mothersIdTemps) {
              mothersId.push_back(mothersIdTemp);
            }
          }
          int daughtersId[2] = {-1, -1};
          if (particle.has_daughters()) {
            auto i = 0;
            for (auto daughterId : particle.daughtersIds()) {
              if (i > 1) {
                break;
              }
              daughtersId[i] = daughterId;
              i++;
            }
          }
          auto pdgParticle = pdgDatabase->GetParticle(particle.pdgCode());
          products.jDielectronMcsTable(products.jDielectronMcCollisionsTable.lastIndex(), particle.pt(), particle.eta(), particle.phi(), particle.y(), particle.e(), pdgParticle->Mass(), particle.vx(), particle.vy(), particle.vz(), particle.vt(), particle.pdgCode(), particle.statusCode(), particle.flags(), jetdqutilities::setDQParticleDecayBit(particles, particle), RecoDecay::getCharmHadronOrigin(particles, particle, false)); // Todo: should the last thing be false?
          products.jDielectronMcIdsTable(mcCollision.globalIndex(), particle.globalIndex(), mothersId, daughtersId);
          products.JDielectronMcRCollDummysTable(false);
        }
      }
    }
    PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processDielectronMc, "produces Dielectron mccollisions and particles", false);

void processDimuonCollisions(aod::ReducedEventsInfo::iterator const& DimuonCollision)
  {
    products.jDimuonCollisionIdsTable(DimuonCollision.collisionId());
  }
  PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processDimuonCollisions, "produces derived index for Dimuon collisions", false);

  void processDimuon(aod::DimuonInfo const& DimuonCandidate, aod::FwdTracks const&)
  {
    auto JProng0ID = fwdTrackCollisionMapping.find({DimuonCandidate.prong0Id(), DimuonCandidate.prong0_as<aod::FwdTracks>().collisionId()});
    auto JProng1ID = fwdTrackCollisionMapping.find({DimuonCandidate.prong1Id(), DimuonCandidate.prong1_as<aod::FwdTracks>().collisionId()});
    if (withCollisionAssociator) {
      JProng0ID = fwdTrackCollisionMapping.find({DimuonCandidate.prong0Id(), DimuonCandidate.collisionId()});
      JProng1ID = fwdTrackCollisionMapping.find({DimuonCandidate.prong1Id(), DimuonCandidate.collisionId()});
    }
    products.jDimuonIdsTable(DimuonCandidate.collisionId(), JProng0ID->second, JProng1ID->second);
  }
  PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processDimuon, "produces derived index for Dimuon candidates", false);

  void processDimuonMc(aod::McCollision const& mcCollision, aod::McParticles const& particles)
  {
    bool filledDimuonMcCollisionTable = false;
    for (auto const& particle : particles) {
      if (jetdqutilities::isDimuonParticle(particles, particle)) {
        if (!filledDimuonMcCollisionTable) {
          products.jDimuonMcCollisionsTable(mcCollision.posX(), mcCollision.posY(), mcCollision.posZ());
          products.jDimuonMcCollisionIdsTable(mcCollision.globalIndex());
          filledDimuonMcCollisionTable = true;
        }
        std::vector<int32_t> mothersId;
        if (particle.has_mothers()) {
          auto mothersIdTemps = particle.mothersIds();
          for (auto mothersIdTemp : mothersIdTemps) {
            mothersId.push_back(mothersIdTemp);
          }
        }
        int daughtersId[2] = {-1, -1};
        if (particle.has_daughters()) {
          auto i = 0;
          for (auto daughterId : particle.daughtersIds()) {
            if (i > 1) {
              break;
            }
            daughtersId[i] = daughterId;
            i++;
          }
        }
        auto pdgParticle = pdgDatabase->GetParticle(particle.pdgCode());
        products.jDimuonMcsTable(products.jDimuonMcCollisionsTable.lastIndex(), particle.pt(), particle.eta(), particle.phi(), particle.y(), particle.e(), pdgParticle->Mass(), particle.vx(), particle.vy(), particle.vz(), particle.vt(), particle.pdgCode(), particle.statusCode(), particle.flags(), jetdqutilities::setDQParticleDecayBit(particles, particle), RecoDecay::getCharmHadronOrigin(particles, particle, false)); // Todo: should the last thing be false?
        products.jDimuonMcIdsTable(mcCollision.globalIndex(), particle.globalIndex(), mothersId, daughtersId);
        products.JDimuonMcRCollDummysTable(false);
      }
    }
  }
  PROCESS_SWITCH(JetDerivedDataEmbeddingProducerTask, processDimuonMc, "produces Dimuon mccollisions and particles", false);
    */
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{
    adaptAnalysisTask<JetDerivedDataEmbeddingProducerTask>(cfgc, TaskName{"jet-deriveddata-embedding-producer"})};
}
