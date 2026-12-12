// Copyright 2019-2025 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

/// \file femtoPairTrackTwoPhotonResonance.cxx
/// \brief Task that computes correlation between tracks and resonances decaying into two photons (pi0, eta)
/// \author Anton Riedel, TU München, anton.riedel@cern.ch

#include "PWGCF/Femto/Core/closePairRejection.h"
#include "PWGCF/Femto/Core/collisionBuilder.h"
#include "PWGCF/Femto/Core/collisionHistManager.h"
#include "PWGCF/Femto/Core/collisionTagger.h"
#include "PWGCF/Femto/Core/dataTypes.h"
#include "PWGCF/Femto/Core/modes.h"
#include "PWGCF/Femto/Core/pairBuilder.h"
#include "PWGCF/Femto/Core/pairCleaner.h"
#include "PWGCF/Femto/Core/pairHistManager.h"
#include "PWGCF/Femto/Core/particleCleaner.h"
#include "PWGCF/Femto/Core/partitions.h"
#include "PWGCF/Femto/Core/photonHistManager.h"
#include "PWGCF/Femto/Core/trackBuilder.h"
#include "PWGCF/Femto/Core/trackHistManager.h"
#include "PWGCF/Femto/Core/twoPhotonResonanceBuilder.h"
#include "PWGCF/Femto/Core/twoPhotonResonanceHistManager.h"
#include "PWGCF/Femto/DataModel/FemtoTables.h"

#include <Framework/ASoA.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/BinningPolicy.h>
#include <Framework/Configurable.h>
#include <Framework/DeviceSpec.h>
#include <Framework/Expressions.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/InitContext.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/RunningWorkflowInfo.h>
#include <Framework/runDataProcessing.h>

#include <string>
#include <vector>

using namespace o2::analysis::femto;

struct FemtoPairTrackTwoPhotonResonance {

  // setup tables
  using Collisions = o2::soa::Join<o2::aod::FCols, o2::aod::FColMasks>;
  using Collision = Collisions::iterator;

  using FilteredCollisions = o2::soa::Filtered<Collisions>;
  using FilteredCollision = FilteredCollisions::iterator;

  using FemtoTracks = o2::soa::Join<o2::aod::FTracks, o2::aod::FTrackMasks>;
  using FemtoPhotons = o2::soa::Join<o2::aod::FPhotons, o2::aod::FPhotonMasks>;
  using FemtoPi0s = o2::soa::Join<o2::aod::FPi0s, o2::aod::FPi0Masks>;
  using FemtoEtas = o2::soa::Join<o2::aod::FEtas, o2::aod::FEtaMasks>;

  // mc
  using CollisionsWithLabel = o2::soa::Join<Collisions, o2::aod::FColLabels>;
  using FilteredCollisionsWithLabel = o2::soa::Filtered<CollisionsWithLabel>;
  using FilteredCollisionWithLabel = FilteredCollisionsWithLabel::iterator;
  using FemtoTracksWithLabel = o2::soa::Join<FemtoTracks, o2::aod::FTrackLabels>;
  using FemtoPhotonsWithLabel = o2::soa::Join<FemtoPhotons, o2::aod::FPhotonLabels>;
  using FemtoPi0sWithLabel = o2::soa::Join<FemtoPi0s, o2::aod::FPi0Labels>;
  using FemtoEtasWithLabel = o2::soa::Join<FemtoEtas, o2::aod::FEtaLabels>;
  using FemtoMcParticlesWithLabel = o2::soa::Join<o2::aod::FMcParticles, o2::aod::FMcMotherLabels>;

  // opt-in: carries FColTags, only needed by the processXxxMixedEventWithTagging functions below.
  using FemtoCollisionsWithTags = o2::soa::Join<Collisions, o2::aod::FColTags>;
  using FilteredFemtoCollisionsWithTags = o2::soa::Filtered<FemtoCollisionsWithTags>;

  o2::framework::SliceCache cache;

  // setup collisions
  collisionbuilder::ConfCollisionSelection collisionSelection;
  o2::framework::expressions::Filter collisionFilter = MAKE_COLLISION_FILTER(collisionSelection);
  colhistmanager::ConfCollisionBinning confCollisionBinning;

  // opt-in, only needed by the processXxxMixedEventWithTagging functions below -- two separate
  // instances since Pi0/Eta are mutually exclusive on one instance, but tagged independently
  // (see init()).
  collisiontagger::ConfTagging<collisiontagger::role::TrackPi0Pair> confTaggingPi0;
  collisiontagger::ConfTagging<collisiontagger::role::TrackEtaPair> confTaggingEta;

  // setup tracks
  trackbuilder::ConfTrackSelection1 trackSelection;
  trackhistmanager::ConfTrackBinning1 confTrackBinning;
  o2::framework::Partition<FemtoTracks> trackPartition = MAKE_TRACK_PARTITION(trackSelection);
  o2::framework::Preslice<FemtoTracks> perColTracks = o2::aod::femtobase::stored::fColId;
  o2::framework::Partition<FemtoTracksWithLabel> trackWithLabelPartition = MAKE_TRACK_PARTITION(trackSelection);
  particlecleaner::ConfTrackCleaner1 confTrackCleaner;

  // setup for photon daughters (shared between pi0 and eta -- unordered, no pos/neg or species asymmetry)
  photonhistmanager::ConfPhotonBinning confPhotonDauBinning;
  photonhistmanager::ConfPhotonQaBinning confPhotonDauQaBinning;

  // setup pi0s
  twophotonresonancebuilder::ConfPi0Selection pi0Selection;
  twophotonresonancehistmanager::ConfPi0Binning confPi0Binning;
  o2::framework::Partition<FemtoPi0s> pi0Partition = MAKE_TWOPHOTONRESONANCE_PARTITION(pi0Selection);
  o2::framework::Preslice<FemtoPi0s> perColPi0s = o2::aod::femtobase::stored::fColId;
  o2::framework::Partition<FemtoPi0sWithLabel> pi0WithLabelPartition = MAKE_TWOPHOTONRESONANCE_PARTITION(pi0Selection);
  particlecleaner::ConfPi0Cleaner1 confPi0Cleaner;

  // setup etas
  twophotonresonancebuilder::ConfEtaSelection etaSelection;
  twophotonresonancehistmanager::ConfEtaBinning confEtaBinning;
  o2::framework::Partition<FemtoEtas> etaPartition = MAKE_TWOPHOTONRESONANCE_PARTITION(etaSelection);
  o2::framework::Preslice<FemtoEtas> perColEtas = o2::aod::femtobase::stored::fColId;
  o2::framework::Partition<FemtoEtasWithLabel> etaWithLabelPartition = MAKE_TWOPHOTONRESONANCE_PARTITION(etaSelection);
  particlecleaner::ConfEtaCleaner1 confEtaCleaner;

  // setup pairs
  pairhistmanager::ConfPairBinning confPairBinning;
  pairhistmanager::ConfPairCuts confPairCuts;
  paircleaner::ConfPairCleanerBinning confPairCleaner;

  // setup for track-pi0 pairs
  pairbuilder::PairTrackTwoPhotonResonanceBuilder<
    trackhistmanager::PrefixTrack1Se,
    twophotonresonancehistmanager::PrefixPi0Se,
    photonhistmanager::PrefixTwoPhotonResonanceDau1Se,
    photonhistmanager::PrefixTwoPhotonResonanceDau2Se,
    trackhistmanager::PrefixTrack1Me,
    twophotonresonancehistmanager::PrefixPi0Me,
    photonhistmanager::PrefixTwoPhotonResonanceDau1Me,
    photonhistmanager::PrefixTwoPhotonResonanceDau2Me,
    pairhistmanager::PrefixTrackPi0Se,
    pairhistmanager::PrefixTrackPi0Me,
    closepairrejection::PrefixTrackTwoPhotonResonanceSe,
    closepairrejection::PrefixTrackTwoPhotonResonanceMe,
    modes::TwoPhotonResonance::kPi0>
    pairTrackPi0Builder;

  // setup for track-eta pairs
  pairbuilder::PairTrackTwoPhotonResonanceBuilder<
    trackhistmanager::PrefixTrack1Se,
    twophotonresonancehistmanager::PrefixEtaSe,
    photonhistmanager::PrefixTwoPhotonResonanceDau1Se,
    photonhistmanager::PrefixTwoPhotonResonanceDau2Se,
    trackhistmanager::PrefixTrack1Me,
    twophotonresonancehistmanager::PrefixEtaMe,
    photonhistmanager::PrefixTwoPhotonResonanceDau1Me,
    photonhistmanager::PrefixTwoPhotonResonanceDau2Me,
    pairhistmanager::PrefixTrackEtaSe,
    pairhistmanager::PrefixTrackEtaMe,
    closepairrejection::PrefixTrackTwoPhotonResonanceSe,
    closepairrejection::PrefixTrackTwoPhotonResonanceMe,
    modes::TwoPhotonResonance::kEta>
    pairTrackEtaBuilder;

  // setup mixing
  std::vector<double> defaultVtxBins{10, -10, 10};
  std::vector<double> defaultMultBins{50, 0, 200};
  std::vector<double> defaultCentBins{10, 0, 100};
  o2::framework::ColumnBinningPolicy<o2::aod::femtocollisions::PosZ, o2::aod::femtocollisions::Mult> mixBinsVtxMult{{defaultVtxBins, defaultMultBins}};
  o2::framework::ColumnBinningPolicy<o2::aod::femtocollisions::PosZ, o2::aod::femtocollisions::Cent> mixBinsVtxCent{{defaultVtxBins, defaultCentBins}};
  o2::framework::ColumnBinningPolicy<o2::aod::femtocollisions::PosZ, o2::aod::femtocollisions::Mult, o2::aod::femtocollisions::Cent> mixBinsVtxMultCent{{defaultVtxBins, defaultMultBins, defaultCentBins}};
  pairhistmanager::ConfMixing confMixing;

  o2::framework::HistogramRegistry hRegistry{"FemtoTrackTwoPhotonResonance", {}, o2::framework::OutputObjHandlingPolicy::AnalysisObject};

  // setup cpr (no-op for two-photon resonances: PCM photon daughters are not indexed into the track
  // table, so there is no trajectory to compare against a track's -- see closePairRejection.h)
  closepairrejection::ConfCprTrackTwoPhotonResonanceDaughter confCpr;

  void init(o2::framework::InitContext& context)
  {

    const bool processPi0 = doprocessPi0SameEvent || doprocessPi0MixedEvent || doprocessPi0MixedEventWithTagging || doprocessPi0SameEventMc || doprocessPi0MixedEventMc;
    const bool processEta = doprocessEtaSameEvent || doprocessEtaMixedEvent || doprocessEtaMixedEventWithTagging || doprocessEtaSameEventMc || doprocessEtaMixedEventMc;
    const bool processMc = doprocessPi0SameEventMc || doprocessPi0MixedEventMc || doprocessEtaSameEventMc || doprocessEtaMixedEventMc;
    const bool processData = doprocessPi0SameEvent || doprocessPi0MixedEvent || doprocessPi0MixedEventWithTagging || doprocessEtaSameEvent || doprocessEtaMixedEvent || doprocessEtaMixedEventWithTagging;
    if (static_cast<int>(processPi0) + static_cast<int>(processEta) > 1) {
      LOG(fatal) << "Can only process SE/ME for pi0-tracks or eta-tracks";
    }
    if (processMc && processData) {
      LOG(fatal) << "Data and mc processing are mutually exclusive";
    }

    // Each species discovers its own tag bit independently (see Core/collisionTagger.h).
    if (doprocessPi0MixedEventWithTagging || doprocessEtaMixedEventWithTagging) {
      auto const& workflows = context.services().get<o2::framework::RunningWorkflowInfo const>();
      auto const& ownDevice = context.services().get<o2::framework::DeviceSpec const>();
      auto roles = collisiontagger::discoverTaggedRoles(workflows);
      if (doprocessPi0MixedEventWithTagging) {
        int bit = collisiontagger::findOwnBit(roles, ownDevice.name, confTaggingPi0.Role);
        if (bit < 0) {
          LOG(fatal) << "processPi0MixedEventWithTagging is enabled, but no femto-collision-tagger device "
                     << "(with processTrackTwoPhotonResonance enabled) tagging this device (" << ownDevice.name << ") was found in this workflow.";
        }
        confTaggingPi0.internalTagMask.value = static_cast<datatypes::CollisionTagType>(1) << bit;
        LOG(info) << "Collision tagger bit for " << ownDevice.name << " (Pi0): " << bit;
      }
      if (doprocessEtaMixedEventWithTagging) {
        int bit = collisiontagger::findOwnBit(roles, ownDevice.name, confTaggingEta.Role);
        if (bit < 0) {
          LOG(fatal) << "processEtaMixedEventWithTagging is enabled, but no femto-collision-tagger device "
                     << "(with processTrackTwoPhotonResonance enabled) tagging this device (" << ownDevice.name << ") was found in this workflow.";
        }
        confTaggingEta.internalTagMask.value = static_cast<datatypes::CollisionTagType>(1) << bit;
        LOG(info) << "Collision tagger bit for " << ownDevice.name << " (Eta): " << bit;
      }
    }

    // setup columnpolicy for binning
    // default values are used during instantiation, so we need to explicity update them here
    mixBinsVtxMult = {{confMixing.vtxBins.value, confMixing.multBins.value}};
    mixBinsVtxCent = {{confMixing.vtxBins.value, confMixing.centBins.value}};
    mixBinsVtxMultCent = {{confMixing.vtxBins.value, confMixing.multBins.value, confMixing.centBins.value}};

    // setup histograms
    auto colHistSpec = processMc ? colhistmanager::makeColMcHistSpecMap(confCollisionBinning) : colhistmanager::makeColHistSpecMap(confCollisionBinning);
    auto trackHistSpec = processMc ? trackhistmanager::makeTrackMcHistSpecMap(confTrackBinning) : trackhistmanager::makeTrackHistSpecMap(confTrackBinning);
    auto dauHistSpec = photonhistmanager::makePhotonHistSpecMap(confPhotonDauBinning);
    auto cprHistSpec = closepairrejection::makeCprHistSpecMap(confCpr);
    auto pairCleanerHistSpec = paircleaner::makePairCleanerHistSpecMap(confPairCleaner);
    auto pairHistSpec = processMc ? pairhistmanager::makePairMcHistSpecMap(confPairBinning, confMixing) : pairhistmanager::makePairHistSpecMap(confPairBinning, confMixing);

    // setup for pi0
    if (processPi0) {
      auto pi0HistSpec = twophotonresonancehistmanager::makeTwoPhotonResonanceHistSpecMap(confPi0Binning);
      if (processMc) {
        pairTrackPi0Builder.init<modes::Mode::kSe_Reco_Mc, modes::Mode::kMe_Reco_Mc>(&hRegistry, confCollisionBinning, trackSelection, confTrackCleaner, pi0Selection, confPi0Cleaner, confCpr, confMixing, confPairBinning, confPairCuts, confPhotonDauQaBinning, colHistSpec, trackHistSpec, pi0HistSpec, dauHistSpec, pairHistSpec, cprHistSpec, pairCleanerHistSpec);
      } else {
        pairTrackPi0Builder.init<modes::Mode::kSe_Reco, modes::Mode::kMe_Reco>(&hRegistry, confCollisionBinning, trackSelection, confTrackCleaner, pi0Selection, confPi0Cleaner, confCpr, confMixing, confPairBinning, confPairCuts, confPhotonDauQaBinning, colHistSpec, trackHistSpec, pi0HistSpec, dauHistSpec, pairHistSpec, cprHistSpec, pairCleanerHistSpec);
      }
    }

    // setup for eta
    if (processEta) {
      auto etaHistSpec = twophotonresonancehistmanager::makeTwoPhotonResonanceHistSpecMap(confEtaBinning);
      if (processMc) {
        pairTrackEtaBuilder.init<modes::Mode::kSe_Reco_Mc, modes::Mode::kMe_Reco_Mc>(&hRegistry, confCollisionBinning, trackSelection, confTrackCleaner, etaSelection, confEtaCleaner, confCpr, confMixing, confPairBinning, confPairCuts, confPhotonDauQaBinning, colHistSpec, trackHistSpec, etaHistSpec, dauHistSpec, pairHistSpec, cprHistSpec, pairCleanerHistSpec);
      } else {
        pairTrackEtaBuilder.init<modes::Mode::kSe_Reco, modes::Mode::kMe_Reco>(&hRegistry, confCollisionBinning, trackSelection, confTrackCleaner, etaSelection, confEtaCleaner, confCpr, confMixing, confPairBinning, confPairCuts, confPhotonDauQaBinning, colHistSpec, trackHistSpec, etaHistSpec, dauHistSpec, pairHistSpec, cprHistSpec, pairCleanerHistSpec);
      }
    }

    hRegistry.print();
  };

  void processPi0SameEvent(FilteredCollision const& col, FemtoTracks const& /*tracks*/, FemtoPi0s const& /*pi0s*/, FemtoPhotons const& photons)
  {
    pairTrackPi0Builder.processSameEvent<modes::Mode::kSe_Reco>(col, trackPartition, pi0Partition, photons, cache);
  }
  PROCESS_SWITCH(FemtoPairTrackTwoPhotonResonance, processPi0SameEvent, "Enable same event processing for tracks and pi0s", true);

  // Opt-in counterpart of processPi0MixedEvent() below -- same "Partition declared and bound
  // inside process()" idiom as femtoPairTrackTrack.cxx's processMixedEventWithTagging.
  void processPi0MixedEventWithTagging(FilteredFemtoCollisionsWithTags const& cols, FemtoTracks const& /*tracks*/, FemtoPi0s const& /*pi0s*/, FemtoPhotons const& photons)
  {
    o2::framework::Partition<FilteredFemtoCollisionsWithTags> taggedCollisions = ncheckbit(o2::aod::femtocollisions::collisionTag, confTaggingPi0.internalTagMask);
    taggedCollisions.bindTable(cols);
    pairTrackPi0Builder.processMixedEvent<modes::Mode::kMe_Reco>(taggedCollisions, trackPartition, pi0Partition, photons, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackTwoPhotonResonance, processPi0MixedEventWithTagging, "Enable mixed event processing for tracks and pi0s, pre-filtered using the collision tagger", false);

  void processPi0MixedEvent(FilteredCollisions const& cols, FemtoTracks const& /*tracks*/, FemtoPi0s const& /*pi0s*/, FemtoPhotons const& photons)
  {
    pairTrackPi0Builder.processMixedEvent<modes::Mode::kMe_Reco>(cols, trackPartition, pi0Partition, photons, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackTwoPhotonResonance, processPi0MixedEvent, "Enable mixed event processing for tracks and pi0s", true);

  void processEtaSameEvent(FilteredCollision const& col, FemtoTracks const& /*tracks*/, FemtoEtas const& /*etas*/, FemtoPhotons const& photons)
  {
    pairTrackEtaBuilder.processSameEvent<modes::Mode::kSe_Reco>(col, trackPartition, etaPartition, photons, cache);
  }
  PROCESS_SWITCH(FemtoPairTrackTwoPhotonResonance, processEtaSameEvent, "Enable same event processing for tracks and etas", false);

  // Opt-in counterpart of processEtaMixedEvent() below -- same idiom as
  // processPi0MixedEventWithTagging above.
  void processEtaMixedEventWithTagging(FilteredFemtoCollisionsWithTags const& cols, FemtoTracks const& /*tracks*/, FemtoEtas const& /*etas*/, FemtoPhotons const& photons)
  {
    o2::framework::Partition<FilteredFemtoCollisionsWithTags> taggedCollisions = ncheckbit(o2::aod::femtocollisions::collisionTag, confTaggingEta.internalTagMask);
    taggedCollisions.bindTable(cols);
    pairTrackEtaBuilder.processMixedEvent<modes::Mode::kMe_Reco>(taggedCollisions, trackPartition, etaPartition, photons, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackTwoPhotonResonance, processEtaMixedEventWithTagging, "Enable mixed event processing for tracks and etas, pre-filtered using the collision tagger", false);

  void processEtaMixedEvent(FilteredCollisions const& cols, FemtoTracks const& /*tracks*/, FemtoEtas const& /*etas*/, FemtoPhotons const& photons)
  {
    pairTrackEtaBuilder.processMixedEvent<modes::Mode::kMe_Reco>(cols, trackPartition, etaPartition, photons, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackTwoPhotonResonance, processEtaMixedEvent, "Enable mixed event processing for tracks and etas", false);

  void processPi0SameEventMc(FilteredCollisionWithLabel const& col, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& /*tracks*/, FemtoPi0sWithLabel const& /*pi0s*/, FemtoPhotonsWithLabel const& photons,
                             FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairTrackPi0Builder.processSameEvent<modes::Mode::kSe_Reco_Mc>(col, mcCols, trackWithLabelPartition, pi0WithLabelPartition, photons, mcParticles, mcMothers, mcPartonicMothers, cache);
  }
  PROCESS_SWITCH(FemtoPairTrackTwoPhotonResonance, processPi0SameEventMc, "Enable same event processing for tracks and pi0s with mc information", false);

  void processPi0MixedEventMc(FilteredCollisionsWithLabel const& cols, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& /*tracks*/, FemtoPi0sWithLabel const& /*pi0s*/, FemtoPhotonsWithLabel const& photons,
                              FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairTrackPi0Builder.processMixedEvent<modes::Mode::kMe_Reco_Mc>(cols, mcCols, trackWithLabelPartition, pi0WithLabelPartition, photons, mcParticles, mcMothers, mcPartonicMothers, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackTwoPhotonResonance, processPi0MixedEventMc, "Enable mixed event processing for tracks and pi0s with mc information", false);

  void processEtaSameEventMc(FilteredCollisionWithLabel const& col, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& /*tracks*/, FemtoEtasWithLabel const& /*etas*/, FemtoPhotonsWithLabel const& photons,
                             FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairTrackEtaBuilder.processSameEvent<modes::Mode::kSe_Reco_Mc>(col, mcCols, trackWithLabelPartition, etaWithLabelPartition, photons, mcParticles, mcMothers, mcPartonicMothers, cache);
  }
  PROCESS_SWITCH(FemtoPairTrackTwoPhotonResonance, processEtaSameEventMc, "Enable same event processing for tracks and etas with mc information", false);

  void processEtaMixedEventMc(FilteredCollisionsWithLabel const& cols, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& /*tracks*/, FemtoEtasWithLabel const& /*etas*/, FemtoPhotonsWithLabel const& photons,
                              FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairTrackEtaBuilder.processMixedEvent<modes::Mode::kMe_Reco_Mc>(cols, mcCols, trackWithLabelPartition, etaWithLabelPartition, photons, mcParticles, mcMothers, mcPartonicMothers, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackTwoPhotonResonance, processEtaMixedEventMc, "Enable mixed event processing for tracks and etas with mc information", false);
};

o2::framework::WorkflowSpec defineDataProcessing(o2::framework::ConfigContext const& context)
{
  o2::framework::WorkflowSpec workflow{
    adaptAnalysisTask<FemtoPairTrackTwoPhotonResonance>(context),
  };
  return workflow;
}
