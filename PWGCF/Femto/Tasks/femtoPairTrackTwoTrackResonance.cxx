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

/// \file femtoPairTrackTwoTrackResonance.cxx
/// \brief Tasks that computes correlation between tracks and resonances decaying into two tracks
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
#include "PWGCF/Femto/Core/trackBuilder.h"
#include "PWGCF/Femto/Core/trackHistManager.h"
#include "PWGCF/Femto/Core/twoTrackResonanceBuilder.h"
#include "PWGCF/Femto/Core/twoTrackResonanceHistManager.h"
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

struct FemtoPairTrackTwoTrackResonance {

  // setup tables
  using Collisions = o2::soa::Join<o2::aod::FCols, o2::aod::FColMasks>;
  using Collision = Collisions::iterator;

  using FilteredCollisions = o2::soa::Filtered<Collisions>;
  using FilteredCollision = FilteredCollisions::iterator;

  using FemtoTracks = o2::soa::Join<o2::aod::FTracks, o2::aod::FTrackMasks>;
  using FemtoPhis = o2::soa::Join<o2::aod::FPhis, o2::aod::FPhiMasks>;
  using FemtoKstar0s = o2::soa::Join<o2::aod::FKstar0s, o2::aod::FKstar0Masks>;
  using FemtoRho0s = o2::soa::Join<o2::aod::FRho0s, o2::aod::FRho0Masks>;

  // mc
  using CollisionsWithLabel = o2::soa::Join<Collisions, o2::aod::FColLabels>;
  using FilteredCollisionsWithLabel = o2::soa::Filtered<CollisionsWithLabel>;
  using FilteredCollisionWithLabel = FilteredCollisionsWithLabel::iterator;
  using FemtoTracksWithLabel = o2::soa::Join<FemtoTracks, o2::aod::FTrackLabels>;
  using FemtoPhisWithLabel = o2::soa::Join<FemtoPhis, o2::aod::FPhiLabels>;
  using FemtoKstar0sWithLabel = o2::soa::Join<FemtoKstar0s, o2::aod::FKstar0Labels>;
  using FemtoRho0sWithLabel = o2::soa::Join<FemtoRho0s, o2::aod::FRho0Labels>;
  using FemtoMcParticlesWithLabel = o2::soa::Join<o2::aod::FMcParticles, o2::aod::FMcMotherLabels>;

  // opt-in: carries FColTags, only needed by the processXxxMixedEventWithTagging functions below.
  using FemtoCollisionsWithTags = o2::soa::Join<Collisions, o2::aod::FColTags>;
  using FilteredFemtoCollisionsWithTags = o2::soa::Filtered<FemtoCollisionsWithTags>;

  o2::framework::SliceCache cache;

  // setup collisions
  collisionbuilder::ConfCollisionSelection collisionSelection;
  o2::framework::expressions::Filter collisionFilter = MAKE_COLLISION_FILTER(collisionSelection);
  colhistmanager::ConfCollisionBinning confCollisionBinning;

  // opt-in, only needed by the processXxxMixedEventWithTagging functions below -- three separate
  // instances since Phi/Kstar0/Rho0 are mutually exclusive on one instance, but tagged
  // independently (see init()).
  collisiontagger::ConfTagging<collisiontagger::role::TrackPhiPair> confTaggingPhi;
  collisiontagger::ConfTagging<collisiontagger::role::TrackKstar0Pair> confTaggingKstar0;
  collisiontagger::ConfTagging<collisiontagger::role::TrackRho0Pair> confTaggingRho0;

  // setup tracks
  trackbuilder::ConfTrackSelection1 trackSelection;
  trackhistmanager::ConfTrackBinning1 confTrackBinning;
  o2::framework::Partition<FemtoTracks> trackPartition = MAKE_TRACK_PARTITION(trackSelection);
  o2::framework::Preslice<FemtoTracks> perColTracks = o2::aod::femtobase::stored::fColId;
  o2::framework::Partition<FemtoTracksWithLabel> trackWithLabelPartition = MAKE_TRACK_PARTITION(trackSelection);
  particlecleaner::ConfTrackCleaner1 confTrackCleaner;
  particlecleaner::ConfTwoTrackResonanceCleaner1 confResonanceCleaner;

  // setup for daughters
  trackhistmanager::ConfResonancePosDauBinning confPosDauBinning;
  trackhistmanager::ConfResonanceNegDauBinning confNegDauBinning;

  // setup phis
  twotrackresonancebuilder::ConfPhiSelection phiSelection;
  twotrackresonancehistmanager::ConfPhiBinning confPhiBinning;
  o2::framework::Partition<FemtoPhis> phiPartition = MAKE_RESONANCE_0_PARTITON(phiSelection);
  o2::framework::Preslice<FemtoPhis> perColPhis = o2::aod::femtobase::stored::fColId;
  o2::framework::Partition<FemtoPhisWithLabel> phiWithLabelPartition = MAKE_RESONANCE_0_PARTITON(phiSelection);

  // setup kstar0
  twotrackresonancebuilder::ConfKstar0Selection kstar0Selection;
  twotrackresonancehistmanager::ConfKstar0Binning confKstar0Binning;
  o2::framework::Partition<FemtoKstar0s> kstar0Partition = MAKE_RESONANCE_1_PARTITON(kstar0Selection);
  o2::framework::Preslice<FemtoKstar0s> perColKstar0s = o2::aod::femtobase::stored::fColId;
  o2::framework::Partition<FemtoKstar0sWithLabel> kstar0WithLabelPartition = MAKE_RESONANCE_1_PARTITON(kstar0Selection);

  // rho0s
  twotrackresonancebuilder::ConfRho0Selection rho0Selection;
  twotrackresonancehistmanager::ConfRho0Binning confRho0Binning;
  o2::framework::Partition<FemtoRho0s> rho0Partition = MAKE_RESONANCE_0_PARTITON(rho0Selection);
  o2::framework::Preslice<FemtoRho0s> perColRho0s = o2::aod::femtobase::stored::fColId;
  o2::framework::Partition<FemtoRho0sWithLabel> rho0WithLabelPartition = MAKE_RESONANCE_0_PARTITON(rho0Selection);

  // setup pairs
  pairhistmanager::ConfPairBinning confPairBinning;
  pairhistmanager::ConfPairCuts confPairCuts;
  paircleaner::ConfPairCleanerBinning confPairCleaner;

  // setup for track-phi pairs
  pairbuilder::PairTrackTwoTrackResonanceBuilder<
    trackhistmanager::PrefixTrack1Se,
    twotrackresonancehistmanager::PrefixPhiSe,
    trackhistmanager::PrefixResonancePosDaughterSe,
    trackhistmanager::PrefixResonanceNegDaughterSe,
    trackhistmanager::PrefixTrack1Me,
    twotrackresonancehistmanager::PrefixPhiMe,
    trackhistmanager::PrefixResonancePosDaughterMe,
    trackhistmanager::PrefixResonanceNegDaughterMe,
    pairhistmanager::PrefixTrackResonanceSe,
    pairhistmanager::PrefixTrackResonanceMe,
    closepairrejection::PrefixTrackTwoTrackResonanceSe,
    closepairrejection::PrefixTrackTwoTrackResonanceMe,
    modes::TwoTrackResonance::kPhi>
    pairTrackPhiBuilder;

  // setup for track-kstar0 pairs
  pairbuilder::PairTrackTwoTrackResonanceBuilder<
    trackhistmanager::PrefixTrack1Se,
    twotrackresonancehistmanager::PrefixKstarSe,
    trackhistmanager::PrefixResonancePosDaughterSe,
    trackhistmanager::PrefixResonanceNegDaughterSe,
    trackhistmanager::PrefixTrack1Me,
    twotrackresonancehistmanager::PrefixKstarMe,
    trackhistmanager::PrefixResonancePosDaughterMe,
    trackhistmanager::PrefixResonanceNegDaughterMe,
    pairhistmanager::PrefixTrackResonanceSe,
    pairhistmanager::PrefixTrackResonanceMe,
    closepairrejection::PrefixTrackTwoTrackResonanceSe,
    closepairrejection::PrefixTrackTwoTrackResonanceMe,
    modes::TwoTrackResonance::kKstar0>
    pairTrackKstar0Builder;

  // setup for track-rho0 pairs
  pairbuilder::PairTrackTwoTrackResonanceBuilder<
    trackhistmanager::PrefixTrack1Se,
    twotrackresonancehistmanager::PrefixRhoSe,
    trackhistmanager::PrefixResonancePosDaughterSe,
    trackhistmanager::PrefixResonanceNegDaughterSe,
    trackhistmanager::PrefixTrack1Me,
    twotrackresonancehistmanager::PrefixRhoMe,
    trackhistmanager::PrefixResonancePosDaughterMe,
    trackhistmanager::PrefixResonanceNegDaughterMe,
    pairhistmanager::PrefixTrackResonanceSe,
    pairhistmanager::PrefixTrackResonanceMe,
    closepairrejection::PrefixTrackTwoTrackResonanceSe,
    closepairrejection::PrefixTrackTwoTrackResonanceMe,
    modes::TwoTrackResonance::kRho0>
    pairTrackRho0Builder;

  // setup mixing
  std::vector<double> defaultVtxBins{10, -10, 10};
  std::vector<double> defaultMultBins{50, 0, 200};
  std::vector<double> defaultCentBins{10, 0, 100};
  o2::framework::ColumnBinningPolicy<o2::aod::femtocollisions::PosZ, o2::aod::femtocollisions::Mult> mixBinsVtxMult{{defaultVtxBins, defaultMultBins}};
  o2::framework::ColumnBinningPolicy<o2::aod::femtocollisions::PosZ, o2::aod::femtocollisions::Cent> mixBinsVtxCent{{defaultVtxBins, defaultCentBins}};
  o2::framework::ColumnBinningPolicy<o2::aod::femtocollisions::PosZ, o2::aod::femtocollisions::Mult, o2::aod::femtocollisions::Cent> mixBinsVtxMultCent{{defaultVtxBins, defaultMultBins, defaultCentBins}};
  pairhistmanager::ConfMixing confMixing;

  o2::framework::HistogramRegistry hRegistry{"FemtoTrackTwoTrackResonance", {}, o2::framework::OutputObjHandlingPolicy::AnalysisObject};

  // setup cpr
  closepairrejection::ConfCprTrackResonanceDaughter confCpr;

  void init(o2::framework::InitContext& context)
  {

    const bool processPhi = doprocessPhiSameEvent || doprocessPhiMixedEvent || doprocessPhiMixedEventWithTagging || doprocessPhiSameEventMc || doprocessPhiMixedEventMc;
    const bool processKstar0 = doprocessKstar0SameEvent || doprocessKstar0MixedEvent || doprocessKstar0MixedEventWithTagging || doprocessKstar0SameEventMc || doprocessKstar0MixedEventMc;
    const bool processRho0 = doprocessRho0SameEvent || doprocessRho0MixedEvent || doprocessRho0MixedEventWithTagging || doprocessRho0SameEventMc || doprocessRho0MixedEventMc;
    const bool processMc = doprocessPhiSameEventMc || doprocessPhiMixedEventMc || doprocessKstar0SameEventMc || doprocessKstar0MixedEventMc || doprocessRho0SameEventMc || doprocessRho0MixedEventMc;
    const bool processData = doprocessPhiSameEvent || doprocessPhiMixedEvent || doprocessPhiMixedEventWithTagging || doprocessKstar0SameEvent || doprocessKstar0MixedEvent || doprocessKstar0MixedEventWithTagging ||
                             doprocessRho0SameEvent || doprocessRho0MixedEvent || doprocessRho0MixedEventWithTagging;
    if (static_cast<int>(processPhi) + static_cast<int>(processKstar0) + static_cast<int>(processRho0) > 1) {
      LOG(fatal) << "Can only process SE/ME for phi-tracks, rho-tracks or k0*-tracks";
    }
    if (processMc && processData) {
      LOG(fatal) << "Data and mc processing are mutually exclusive";
    }

    // Each species discovers its own tag bit independently (see Core/collisionTagger.h).
    if (doprocessPhiMixedEventWithTagging || doprocessKstar0MixedEventWithTagging || doprocessRho0MixedEventWithTagging) {
      auto const& workflows = context.services().get<o2::framework::RunningWorkflowInfo const>();
      auto const& ownDevice = context.services().get<o2::framework::DeviceSpec const>();
      auto roles = collisiontagger::discoverTaggedRoles(workflows);
      if (doprocessPhiMixedEventWithTagging) {
        int bit = collisiontagger::findOwnBit(roles, ownDevice.name, confTaggingPhi.Role);
        if (bit < 0) {
          LOG(fatal) << "processPhiMixedEventWithTagging is enabled, but no femto-collision-tagger device "
                     << "(with processTrackTwoTrackResonance enabled) tagging this device (" << ownDevice.name << ") was found in this workflow.";
        }
        confTaggingPhi.internalTagMask.value = static_cast<datatypes::CollisionTagType>(1) << bit;
        LOG(info) << "Collision tagger bit for " << ownDevice.name << " (Phi): " << bit;
      }
      if (doprocessKstar0MixedEventWithTagging) {
        int bit = collisiontagger::findOwnBit(roles, ownDevice.name, confTaggingKstar0.Role);
        if (bit < 0) {
          LOG(fatal) << "processKstar0MixedEventWithTagging is enabled, but no femto-collision-tagger device "
                     << "(with processTrackTwoTrackResonance enabled) tagging this device (" << ownDevice.name << ") was found in this workflow.";
        }
        confTaggingKstar0.internalTagMask.value = static_cast<datatypes::CollisionTagType>(1) << bit;
        LOG(info) << "Collision tagger bit for " << ownDevice.name << " (Kstar0): " << bit;
      }
      if (doprocessRho0MixedEventWithTagging) {
        int bit = collisiontagger::findOwnBit(roles, ownDevice.name, confTaggingRho0.Role);
        if (bit < 0) {
          LOG(fatal) << "processRho0MixedEventWithTagging is enabled, but no femto-collision-tagger device "
                     << "(with processTrackTwoTrackResonance enabled) tagging this device (" << ownDevice.name << ") was found in this workflow.";
        }
        confTaggingRho0.internalTagMask.value = static_cast<datatypes::CollisionTagType>(1) << bit;
        LOG(info) << "Collision tagger bit for " << ownDevice.name << " (Rho0): " << bit;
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
    auto posDauSpec = processMc ? trackhistmanager::makeTrackMcHistSpecMap(confPosDauBinning) : trackhistmanager::makeTrackHistSpecMap(confPosDauBinning);
    auto negDauSpec = processMc ? trackhistmanager::makeTrackMcHistSpecMap(confNegDauBinning) : trackhistmanager::makeTrackHistSpecMap(confNegDauBinning);
    auto cprHistSpec = closepairrejection::makeCprHistSpecMap(confCpr);
    auto pairCleanerHistSpec = paircleaner::makePairCleanerHistSpecMap(confPairCleaner);
    auto pairHistSpec = processMc ? pairhistmanager::makePairMcHistSpecMap(confPairBinning, confMixing) : pairhistmanager::makePairHistSpecMap(confPairBinning, confMixing);

    // setup for phi
    if (processPhi) {
      auto phiHistSpec = twotrackresonancehistmanager::makeTwoTrackResonanceHistSpecMap(confPhiBinning);
      if (processMc) {
        pairTrackPhiBuilder.init<modes::Mode::kSe_Reco_Mc, modes::Mode::kMe_Reco_Mc>(&hRegistry, confCollisionBinning, trackSelection, confTrackCleaner, phiSelection, confResonanceCleaner, confCpr, confMixing, confPairBinning, confPairCuts, colHistSpec, trackHistSpec, phiHistSpec, posDauSpec, negDauSpec, pairHistSpec, cprHistSpec, pairCleanerHistSpec);
      } else {
        pairTrackPhiBuilder.init<modes::Mode::kSe_Reco, modes::Mode::kMe_Reco>(&hRegistry, confCollisionBinning, trackSelection, confTrackCleaner, phiSelection, confResonanceCleaner, confCpr, confMixing, confPairBinning, confPairCuts, colHistSpec, trackHistSpec, phiHistSpec, posDauSpec, negDauSpec, pairHistSpec, cprHistSpec, pairCleanerHistSpec);
      }
    }

    // setup for kstar0
    if (processKstar0) {
      auto kstar0HistSpec = twotrackresonancehistmanager::makeTwoTrackResonanceHistSpecMap(confKstar0Binning);
      if (processMc) {
        pairTrackKstar0Builder.init<modes::Mode::kSe_Reco_Mc, modes::Mode::kMe_Reco_Mc>(&hRegistry, confCollisionBinning, trackSelection, confTrackCleaner, kstar0Selection, confResonanceCleaner, confCpr, confMixing, confPairBinning, confPairCuts, colHistSpec, trackHistSpec, kstar0HistSpec, posDauSpec, negDauSpec, pairHistSpec, cprHistSpec, pairCleanerHistSpec);
      } else {
        pairTrackKstar0Builder.init<modes::Mode::kSe_Reco, modes::Mode::kMe_Reco>(&hRegistry, confCollisionBinning, trackSelection, confTrackCleaner, kstar0Selection, confResonanceCleaner, confCpr, confMixing, confPairBinning, confPairCuts, colHistSpec, trackHistSpec, kstar0HistSpec, posDauSpec, negDauSpec, pairHistSpec, cprHistSpec, pairCleanerHistSpec);
      }
    }

    // setup for rho0
    if (processRho0) {
      auto rho0HistSpec = twotrackresonancehistmanager::makeTwoTrackResonanceHistSpecMap(confRho0Binning);
      if (processMc) {
        pairTrackRho0Builder.init<modes::Mode::kSe_Reco_Mc, modes::Mode::kMe_Reco_Mc>(&hRegistry, confCollisionBinning, trackSelection, confTrackCleaner, rho0Selection, confResonanceCleaner, confCpr, confMixing, confPairBinning, confPairCuts, colHistSpec, trackHistSpec, rho0HistSpec, posDauSpec, negDauSpec, pairHistSpec, cprHistSpec, pairCleanerHistSpec);
      } else {
        pairTrackRho0Builder.init<modes::Mode::kSe_Reco, modes::Mode::kMe_Reco>(&hRegistry, confCollisionBinning, trackSelection, confTrackCleaner, rho0Selection, confResonanceCleaner, confCpr, confMixing, confPairBinning, confPairCuts, colHistSpec, trackHistSpec, rho0HistSpec, posDauSpec, negDauSpec, pairHistSpec, cprHistSpec, pairCleanerHistSpec);
      }
    }

    hRegistry.print();
  };

  void processPhiSameEvent(FilteredCollision const& col, FemtoTracks const& tracks, FemtoPhis const& phis)
  {
    pairTrackPhiBuilder.processSameEvent<modes::Mode::kSe_Reco>(col, tracks, trackPartition, phis, phiPartition, cache);
  }
  PROCESS_SWITCH(FemtoPairTrackTwoTrackResonance, processPhiSameEvent, "Enable processing same event processing for tracks and phis", true);

  // Opt-in counterpart of processPhiMixedEvent() below -- same "Partition declared and bound
  // inside process()" idiom as femtoPairTrackTrack.cxx's processMixedEventWithTagging.
  void processPhiMixedEventWithTagging(FilteredFemtoCollisionsWithTags const& cols, FemtoTracks const& tracks, FemtoPhis const& /*phis*/)
  {
    o2::framework::Partition<FilteredFemtoCollisionsWithTags> taggedCollisions = ncheckbit(o2::aod::femtocollisions::collisionTag, confTaggingPhi.internalTagMask);
    taggedCollisions.bindTable(cols);
    pairTrackPhiBuilder.processMixedEvent<modes::Mode::kMe_Reco>(taggedCollisions, tracks, trackPartition, phiPartition, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackTwoTrackResonance, processPhiMixedEventWithTagging, "Enable processing mixed event processing for tracks and phis, pre-filtered using the collision tagger", false);

  void processPhiMixedEvent(FilteredCollisions const& cols, FemtoTracks const& tracks, FemtoPhis const& /*phis*/)
  {
    pairTrackPhiBuilder.processMixedEvent<modes::Mode::kMe_Reco>(cols, tracks, trackPartition, phiPartition, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackTwoTrackResonance, processPhiMixedEvent, "Enable processing mixed event processing for tracks and phis", true);

  void processKstar0SameEvent(FilteredCollision const& col, FemtoTracks const& tracks, FemtoKstar0s const& kstar0s)
  {
    pairTrackKstar0Builder.processSameEvent<modes::Mode::kSe_Reco>(col, tracks, trackPartition, kstar0s, kstar0Partition, cache);
  }
  PROCESS_SWITCH(FemtoPairTrackTwoTrackResonance, processKstar0SameEvent, "Enable processing same event processing for tracks and kstar0s", false);

  // Opt-in counterpart of processKstar0MixedEvent() below -- same idiom as
  // processPhiMixedEventWithTagging above.
  void processKstar0MixedEventWithTagging(FilteredFemtoCollisionsWithTags const& cols, FemtoTracks const& tracks, FemtoKstar0s const& /*kstar0s*/)
  {
    o2::framework::Partition<FilteredFemtoCollisionsWithTags> taggedCollisions = ncheckbit(o2::aod::femtocollisions::collisionTag, confTaggingKstar0.internalTagMask);
    taggedCollisions.bindTable(cols);
    pairTrackKstar0Builder.processMixedEvent<modes::Mode::kMe_Reco>(taggedCollisions, tracks, trackPartition, kstar0Partition, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackTwoTrackResonance, processKstar0MixedEventWithTagging, "Enable processing mixed event processing for tracks and kstar0s, pre-filtered using the collision tagger", false);

  void processKstar0MixedEvent(FilteredCollisions const& cols, FemtoTracks const& tracks, FemtoKstar0s const& /*kstar0s*/)
  {
    pairTrackKstar0Builder.processMixedEvent<modes::Mode::kMe_Reco>(cols, tracks, trackPartition, kstar0Partition, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackTwoTrackResonance, processKstar0MixedEvent, "Enable processing mixed event processing for tracks and kstar0s", false);

  void processRho0SameEvent(FilteredCollision const& col, FemtoTracks const& tracks, FemtoRho0s const& rho0s)
  {
    pairTrackRho0Builder.processSameEvent<modes::Mode::kSe_Reco>(col, tracks, trackPartition, rho0s, rho0Partition, cache);
  }
  PROCESS_SWITCH(FemtoPairTrackTwoTrackResonance, processRho0SameEvent, "Enable processing same event processing for tracks and rho0s", false);

  // Opt-in counterpart of processRho0MixedEvent() below -- same idiom as
  // processPhiMixedEventWithTagging above.
  void processRho0MixedEventWithTagging(FilteredFemtoCollisionsWithTags const& cols, FemtoTracks const& tracks, FemtoRho0s const& /*rho0s*/)
  {
    o2::framework::Partition<FilteredFemtoCollisionsWithTags> taggedCollisions = ncheckbit(o2::aod::femtocollisions::collisionTag, confTaggingRho0.internalTagMask);
    taggedCollisions.bindTable(cols);
    pairTrackRho0Builder.processMixedEvent<modes::Mode::kMe_Reco>(taggedCollisions, tracks, trackPartition, rho0Partition, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackTwoTrackResonance, processRho0MixedEventWithTagging, "Enable processing mixed event processing for tracks and rho0s, pre-filtered using the collision tagger", false);

  void processRho0MixedEvent(FilteredCollisions const& cols, FemtoTracks const& tracks, FemtoRho0s const& /*rho0s*/)
  {
    pairTrackRho0Builder.processMixedEvent<modes::Mode::kMe_Reco>(cols, tracks, trackPartition, rho0Partition, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackTwoTrackResonance, processRho0MixedEvent, "Enable processing mixed event processing for tracks and rho0s", false);

  void processPhiSameEventMc(FilteredCollisionWithLabel const& col, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoPhisWithLabel const& /*phis*/,
                             FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairTrackPhiBuilder.processSameEvent<modes::Mode::kSe_Reco_Mc>(col, mcCols, tracks, trackWithLabelPartition, phiWithLabelPartition, mcParticles, mcMothers, mcPartonicMothers, cache);
  }
  PROCESS_SWITCH(FemtoPairTrackTwoTrackResonance, processPhiSameEventMc, "Enable same event processing for tracks and phis with mc information", false);

  void processPhiMixedEventMc(FilteredCollisionsWithLabel const& cols, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoPhisWithLabel const& /*phis*/,
                              FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairTrackPhiBuilder.processMixedEvent<modes::Mode::kMe_Reco_Mc>(cols, mcCols, tracks, trackWithLabelPartition, phiWithLabelPartition, mcParticles, mcMothers, mcPartonicMothers, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackTwoTrackResonance, processPhiMixedEventMc, "Enable mixed event processing for tracks and phis with mc information", false);

  void processKstar0SameEventMc(FilteredCollisionWithLabel const& col, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoKstar0sWithLabel const& /*kstar0s*/,
                                FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairTrackKstar0Builder.processSameEvent<modes::Mode::kSe_Reco_Mc>(col, mcCols, tracks, trackWithLabelPartition, kstar0WithLabelPartition, mcParticles, mcMothers, mcPartonicMothers, cache);
  }
  PROCESS_SWITCH(FemtoPairTrackTwoTrackResonance, processKstar0SameEventMc, "Enable same event processing for tracks and kstar0s with mc information", false);

  void processKstar0MixedEventMc(FilteredCollisionsWithLabel const& cols, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoKstar0sWithLabel const& /*kstar0s*/,
                                 FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairTrackKstar0Builder.processMixedEvent<modes::Mode::kMe_Reco_Mc>(cols, mcCols, tracks, trackWithLabelPartition, kstar0WithLabelPartition, mcParticles, mcMothers, mcPartonicMothers, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackTwoTrackResonance, processKstar0MixedEventMc, "Enable mixed event processing for tracks and kstar0s with mc information", false);

  void processRho0SameEventMc(FilteredCollisionWithLabel const& col, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoRho0sWithLabel const& /*rho0s*/,
                              FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairTrackRho0Builder.processSameEvent<modes::Mode::kSe_Reco_Mc>(col, mcCols, tracks, trackWithLabelPartition, rho0WithLabelPartition, mcParticles, mcMothers, mcPartonicMothers, cache);
  }
  PROCESS_SWITCH(FemtoPairTrackTwoTrackResonance, processRho0SameEventMc, "Enable same event processing for tracks and rho0s with mc information", false);

  void processRho0MixedEventMc(FilteredCollisionsWithLabel const& cols, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoRho0sWithLabel const& /*rho0s*/,
                               FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairTrackRho0Builder.processMixedEvent<modes::Mode::kMe_Reco_Mc>(cols, mcCols, tracks, trackWithLabelPartition, rho0WithLabelPartition, mcParticles, mcMothers, mcPartonicMothers, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackTwoTrackResonance, processRho0MixedEventMc, "Enable mixed event processing for tracks and rho0s with mc information", false);
};

o2::framework::WorkflowSpec defineDataProcessing(o2::framework::ConfigContext const& context)
{
  o2::framework::WorkflowSpec workflow{
    adaptAnalysisTask<FemtoPairTrackTwoTrackResonance>(context),
  };
  return workflow;
}
