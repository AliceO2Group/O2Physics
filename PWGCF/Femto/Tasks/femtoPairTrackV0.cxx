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

/// \file femtoPairTrackV0.cxx
/// \brief Tasks that computes correlation between tracks and v0s
/// \author Anton Riedel, TU München, anton.riedel@cern.ch

#include "PWGCF/Femto/Core/closePairRejection.h"
#include "PWGCF/Femto/Core/collisionBuilder.h"
#include "PWGCF/Femto/Core/collisionHistManager.h"
#include "PWGCF/Femto/Core/collisionTagger.h"
#include "PWGCF/Femto/Core/dataTypes.h"
#include "PWGCF/Femto/Core/daughterHistManager.h"
#include "PWGCF/Femto/Core/modes.h"
#include "PWGCF/Femto/Core/pairBuilder.h"
#include "PWGCF/Femto/Core/pairCleaner.h"
#include "PWGCF/Femto/Core/pairHistManager.h"
#include "PWGCF/Femto/Core/particleCleaner.h"
#include "PWGCF/Femto/Core/partitions.h"
#include "PWGCF/Femto/Core/trackBuilder.h"
#include "PWGCF/Femto/Core/trackHistManager.h"
#include "PWGCF/Femto/Core/v0Builder.h"
#include "PWGCF/Femto/Core/v0HistManager.h"
#include "PWGCF/Femto/DataModel/FemtoTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/BinningPolicy.h>
#include <Framework/Configurable.h>
#include <Framework/DeviceSpec.h>
#include <Framework/Expressions.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/RunningWorkflowInfo.h>
#include <Framework/runDataProcessing.h>

#include <TH1.h>

#include <chrono>
#include <cstdint>
#include <map>
#include <memory>
#include <vector>

using namespace o2::analysis::femto;

struct FemtoPairTrackV0 {

  // setup tables
  using FemtoCollisions = o2::soa::Join<o2::aod::FCols, o2::aod::FColMasks>;
  using FilteredFemtoCollisions = o2::soa::Filtered<FemtoCollisions>;
  using FilteredFemtoCollision = FilteredFemtoCollisions::iterator;

  using FemtoCollisionsWithLabel = o2::soa::Join<FemtoCollisions, o2::aod::FColLabels>;
  using FilteredFemtoCollisionsWithLabel = o2::soa::Filtered<FemtoCollisionsWithLabel>;
  using FilteredFemtoCollisionWithLabel = FilteredFemtoCollisionsWithLabel::iterator;

  // opt-in: carries FColTags (see TableProducer/femtoProducerCollisionTagger.cxx), only needed by
  // processLambdaMixedEventWithTagging/processK0shortMixedEventWithTagging -- same
  // collisionFilter auto-apply reasoning as in femtoPairTrackTrack.cxx.
  using FemtoCollisionsWithTags = o2::soa::Join<FemtoCollisions, o2::aod::FColTags>;
  using FilteredFemtoCollisionsWithTags = o2::soa::Filtered<FemtoCollisionsWithTags>;

  // opt-in: carries both FColLabels and FColTags, for the processXxxMixedEventMcWithTagging
  // functions below -- same collisionFilter auto-apply reasoning as FemtoCollisionsWithTags above.
  using FemtoCollisionsWithLabelAndTags = o2::soa::Join<FemtoCollisionsWithLabel, o2::aod::FColTags>;
  using FilteredFemtoCollisionsWithLabelAndTags = o2::soa::Filtered<FemtoCollisionsWithLabelAndTags>;

  using FemtoTracks = o2::soa::Join<o2::aod::FTracks, o2::aod::FTrackMasks>;
  using FemtoLambdas = o2::soa::Join<o2::aod::FLambdas, o2::aod::FLambdaMasks, o2::aod::FLambdaDecays>;
  using FemtoDaughters = o2::aod::FDaughters;
  using FemtoDaughtersWithLabel = o2::soa::Join<FemtoDaughters, o2::aod::FDaughterLabels>;
  using FemtoK0shorts = o2::soa::Join<o2::aod::FK0shorts, o2::aod::FK0shortMasks, o2::aod::FK0shortDecays>;

  using FemtoTracksWithLabel = o2::soa::Join<FemtoTracks, o2::aod::FTrackLabels, o2::aod::FItsPurity, o2::aod::FTpcPurity, o2::aod::FTofPurity, o2::aod::FTrackDcas>;
  using FemtoLambdasWithLabel = o2::soa::Join<FemtoLambdas, o2::aod::FLambdaLabels, o2::aod::FLambdaFrac>;
  using FemtoK0shortsWithLabel = o2::soa::Join<FemtoK0shorts, o2::aod::FK0shortLabels, o2::aod::FK0shortFrac>;

  // reco-only + FitVars (no MC labels, but carries the opt-in purity/fraction tables)
  using FemtoTracksWithFitVars = o2::soa::Join<FemtoTracks, o2::aod::FItsPurity, o2::aod::FTpcPurity, o2::aod::FTofPurity, o2::aod::FTrackDcas>;
  using FemtoLambdasWithFitVars = o2::soa::Join<FemtoLambdas, o2::aod::FLambdaFrac>;
  using FemtoK0shortsWithFitVars = o2::soa::Join<FemtoK0shorts, o2::aod::FK0shortFrac>;

  using FemtoMcParticlesWithLabel = o2::soa::Join<o2::aod::FMcParticles, o2::aod::FMcMotherLabels>;

  o2::framework::SliceCache cache;

  // setup collisions
  collisionbuilder::ConfCollisionSelection collisionSelection;
  o2::framework::expressions::Filter collisionFilter = MAKE_COLLISION_FILTER(collisionSelection);
  colhistmanager::ConfCollisionBinning confCollisionBinning;

  // opt-in, only needed by processLambdaMixedEventWithTagging/processK0shortMixedEventWithTagging
  // -- two separate instances since Lambda and K0short are tagged independently (see init()) and
  // each gets its own tag bit.
  collisiontagger::ConfTagging<static_cast<char const*>(collisiontagger::role::TrackLambdaPair)> confTaggingLambda;
  collisiontagger::ConfTagging<static_cast<char const*>(collisiontagger::role::TrackK0shortPair)> confTaggingK0short;

  // setup tracks
  trackbuilder::ConfTrackSelection1 confTrackSelection;
  trackhistmanager::ConfTrackBinning1 confTrackBinning;
  particlecleaner::ConfTrackCleaner1 confTrackCleaner;

  o2::framework::Partition<FemtoTracks> trackPartition = MAKE_TRACK_PARTITION(confTrackSelection);
  o2::framework::Preslice<FemtoTracks> perColTracks = o2::aod::femtobase::stored::fColId;

  o2::framework::Partition<FemtoTracksWithLabel> trackWithLabelPartition = MAKE_TRACK_PARTITION(confTrackSelection);
  o2::framework::Preslice<FemtoTracksWithLabel> perColtracksWithLabel = o2::aod::femtobase::stored::fColId;

  o2::framework::Partition<FemtoTracksWithFitVars> trackWithFitVarsPartition = MAKE_TRACK_PARTITION(confTrackSelection);
  o2::framework::Preslice<FemtoTracksWithFitVars> perColTracksWithFitVars = o2::aod::femtobase::stored::fColId;

  // setup for daughters
  daughterhistmanager::ConfV01PosDauBinning confPosDauBinning;
  daughterhistmanager::ConfV01NegDauBinning confNegDauBinning;

  // setup lambdas
  v0builder::ConfLambdaSelection1 lambdaSelection;
  v0histmanager::ConfLambdaBinning1 confLambdaBinning;
  particlecleaner::ConfLambdaCleaner1 confLambdaCleaner;

  o2::framework::Partition<FemtoLambdas> lambdaPartition = MAKE_LAMBDA_PARTITION(lambdaSelection);
  o2::framework::Preslice<FemtoLambdas> perColLambdas = o2::aod::femtobase::stored::fColId;

  o2::framework::Partition<FemtoLambdasWithLabel> lambdaWithLabelPartition = MAKE_LAMBDA_PARTITION(lambdaSelection);
  o2::framework::Preslice<FemtoLambdasWithLabel> perColLambdasWithLabel = o2::aod::femtobase::stored::fColId;

  o2::framework::Partition<FemtoLambdasWithFitVars> lambdaWithFitVarsPartition = MAKE_LAMBDA_PARTITION(lambdaSelection);
  o2::framework::Preslice<FemtoLambdasWithFitVars> perColLambdasWithFitVars = o2::aod::femtobase::stored::fColId;

  // setup k0shorts
  v0builder::ConfK0shortSelection1 k0shortSelection;
  v0histmanager::ConfK0shortBinning1 confK0shortBinning;
  particlecleaner::ConfK0shortCleaner1 confK0shortCleaner;

  o2::framework::Partition<FemtoK0shorts> k0shortPartition = MAKE_K0SHORT_PARTITION(k0shortSelection);
  o2::framework::Preslice<FemtoK0shorts> perColk0shorts = o2::aod::femtobase::stored::fColId;

  o2::framework::Partition<FemtoK0shortsWithLabel> k0shortWithLabelPartition = MAKE_K0SHORT_PARTITION(k0shortSelection);
  o2::framework::Preslice<FemtoK0shortsWithLabel> perColk0shortsWithLabel = o2::aod::femtobase::stored::fColId;

  o2::framework::Partition<FemtoK0shortsWithFitVars> k0shortWithFitVarsPartition = MAKE_K0SHORT_PARTITION(k0shortSelection);
  o2::framework::Preslice<FemtoK0shortsWithFitVars> perColk0shortsWithFitVars = o2::aod::femtobase::stored::fColId;

  // setup pairs
  pairhistmanager::ConfPairBinning confPairBinning;
  pairhistmanager::ConfPairCuts confPairCuts;
  paircleaner::ConfPairCleanerBinning confPairCleaner;

  pairbuilder::PairTrackV0Builder<
    trackhistmanager::PrefixTrack1Se,
    v0histmanager::PrefixLambda1Se,
    trackhistmanager::PrefixV01PosDaughterSe,
    trackhistmanager::PrefixV01NegDaughterSe,
    trackhistmanager::PrefixTrack1Me,
    v0histmanager::PrefixLambda1Me,
    trackhistmanager::PrefixV01PosDaughterMe,
    trackhistmanager::PrefixV01NegDaughterMe,
    pairhistmanager::PrefixTrackV0Se,
    pairhistmanager::PrefixTrackV0Me,
    closepairrejection::PrefixTrackV0DaughterSe,
    closepairrejection::PrefixTrackV0DaughterMe,
    modes::V0::kLambda>
    pairTrackLambdaBuilder;

  pairbuilder::PairTrackV0Builder<
    trackhistmanager::PrefixTrack1Se,
    v0histmanager::PrefixK0short1Se,
    trackhistmanager::PrefixV01PosDaughterSe,
    trackhistmanager::PrefixV01NegDaughterSe,
    trackhistmanager::PrefixTrack1Me,
    v0histmanager::PrefixK0short1Me,
    trackhistmanager::PrefixV01PosDaughterMe,
    trackhistmanager::PrefixV01NegDaughterMe,
    pairhistmanager::PrefixTrackV0Se,
    pairhistmanager::PrefixTrackV0Me,
    closepairrejection::PrefixTrackV0DaughterSe,
    closepairrejection::PrefixTrackV0DaughterMe,
    modes::V0::kK0short>
    pairTrackK0shortBuilder;

  // setup mixing
  std::vector<double> defaultVtxBins{10, -10, 10};
  std::vector<double> defaultMultBins{50, 0, 200};
  std::vector<double> defaultCentBins{10, 0, 100};
  o2::framework::ColumnBinningPolicy<o2::aod::femtocollisions::PosZ, o2::aod::femtocollisions::Mult> mixBinsVtxMult{{defaultVtxBins, defaultMultBins}};
  o2::framework::ColumnBinningPolicy<o2::aod::femtocollisions::PosZ, o2::aod::femtocollisions::Cent> mixBinsVtxCent{{defaultVtxBins, defaultCentBins}};
  o2::framework::ColumnBinningPolicy<o2::aod::femtocollisions::PosZ, o2::aod::femtocollisions::Mult, o2::aod::femtocollisions::Cent> mixBinsVtxMultCent{{defaultVtxBins, defaultMultBins, defaultCentBins}};
  pairhistmanager::ConfMixing confMixing;

  o2::framework::HistogramRegistry hRegistry{"FemtoTrackV0", {}, o2::framework::OutputObjHandlingPolicy::AnalysisObject};

  // setup cpr
  closepairrejection::ConfCprTrackV0Daughter confCpr;

  // opt-in, only needed if AngularPlots.useWeight is enabled -- Lambda/K0short process functions
  // never run at the same time, so one instance is enough (effHistPath1 is the track,
  // effHistPath2 is whichever V0 species this task instance is actually configured to run)
  pairhistmanager::ConfAngularWeightCcdb confAngularWeightCcdb;
  o2::framework::Service<o2::ccdb::BasicCCDBManager> ccdb{};

  void init(o2::framework::InitContext& context)
  {
    bool processData = doprocessLambdaSameEvent || doprocessLambdaMixedEvent || doprocessK0shortSameEvent || doprocessK0shortMixedEvent || doprocessLambdaMixedEventWithTagging || doprocessK0shortMixedEventWithTagging;
    bool processFitVars = doprocessLambdaSameEventWithFitVars || doprocessLambdaMixedEventWithFitVars || doprocessK0shortSameEventWithFitVars || doprocessK0shortMixedEventWithFitVars;
    bool processMc = doprocessLambdaSameEventMc || doprocessLambdaMixedEventMc || doprocessK0shortSameEventMc || doprocessK0shortMixedEventMc || doprocessLambdaMixedEventMcWithTagging || doprocessK0shortMixedEventMcWithTagging;

    if (static_cast<int>(processData) + static_cast<int>(processFitVars) + static_cast<int>(processMc) > 1) {
      LOG(fatal) << "More than one of data, FitVars or mc processing is activated. Breaking...";
    }

    bool processLambda = doprocessLambdaSameEvent || doprocessLambdaSameEventWithFitVars || doprocessLambdaSameEventMc || doprocessLambdaMixedEvent || doprocessLambdaMixedEventWithFitVars || doprocessLambdaMixedEventMc || doprocessLambdaMixedEventWithTagging || doprocessLambdaMixedEventMcWithTagging;
    bool processK0short = doprocessK0shortSameEvent || doprocessK0shortSameEventWithFitVars || doprocessK0shortSameEventMc || doprocessK0shortMixedEvent || doprocessK0shortMixedEventWithFitVars || doprocessK0shortMixedEventMc || doprocessK0shortMixedEventWithTagging || doprocessK0shortMixedEventMcWithTagging;

    if (processLambda && processK0short) {
      LOG(fatal) << "Both lambda-track and k0short-track processing is enabled. Breaking...";
    }

    // Each species discovers its own tag bit independently (see Core/collisionTagger.h):
    // same-event-only for one species and tagged-mixed-event for the other is a legitimate
    // combination, so neither discovery is gated on the other's process switch.
    if (doprocessLambdaMixedEventWithTagging || doprocessK0shortMixedEventWithTagging || doprocessLambdaMixedEventMcWithTagging || doprocessK0shortMixedEventMcWithTagging) {
      auto const& workflows = context.services().get<o2::framework::RunningWorkflowInfo const>();
      auto const& ownDevice = context.services().get<o2::framework::DeviceSpec const>();
      auto roles = collisiontagger::discoverTaggedRoles(workflows);
      if (doprocessLambdaMixedEventWithTagging || doprocessLambdaMixedEventMcWithTagging) {
        int bit = collisiontagger::findOwnBit(roles, ownDevice.name, confTaggingLambda.Role);
        if (bit < 0) {
          LOG(fatal) << "A processLambdaMixedEventWithTagging* function is enabled, but no femto-collision-tagger "
                     << "device (with processTrackV0 enabled) tagging this device (" << ownDevice.name
                     << ") was found in this workflow.";
        }
        confTaggingLambda.internalTagMask.value = static_cast<datatypes::CollisionTagType>(1) << bit;
        LOG(info) << "Collision tagger bit for " << ownDevice.name << " (Lambda): " << bit;
      }
      if (doprocessK0shortMixedEventWithTagging || doprocessK0shortMixedEventMcWithTagging) {
        int bit = collisiontagger::findOwnBit(roles, ownDevice.name, confTaggingK0short.Role);
        if (bit < 0) {
          LOG(fatal) << "A processK0shortMixedEventWithTagging* function is enabled, but no femto-collision-tagger "
                     << "device (with processTrackV0 enabled) tagging this device (" << ownDevice.name
                     << ") was found in this workflow.";
        }
        confTaggingK0short.internalTagMask.value = static_cast<datatypes::CollisionTagType>(1) << bit;
        LOG(info) << "Collision tagger bit for " << ownDevice.name << " (K0short): " << bit;
      }
    }

    // setup columnpolicy for binning
    // default values are used during instantiation, so we need to explicity update them here
    mixBinsVtxMult = {{confMixing.vtxBins.value, confMixing.multBins.value}};
    mixBinsVtxCent = {{confMixing.vtxBins.value, confMixing.centBins.value}};
    mixBinsVtxMultCent = {{confMixing.vtxBins.value, confMixing.multBins.value, confMixing.centBins.value}};

    std::map<colhistmanager::ColHist, std::vector<o2::framework::AxisSpec>> colHistSpec;
    std::map<trackhistmanager::TrackHist, std::vector<o2::framework::AxisSpec>> trackHistSpec;
    std::map<daughterhistmanager::DaughterHist, std::vector<o2::framework::AxisSpec>> posDauSpec;
    std::map<daughterhistmanager::DaughterHist, std::vector<o2::framework::AxisSpec>> negDauSpec;
    std::map<v0histmanager::V0Hist, std::vector<o2::framework::AxisSpec>> lambdaHistSpec;
    std::map<v0histmanager::V0Hist, std::vector<o2::framework::AxisSpec>> k0shortHistSpec;
    std::map<pairhistmanager::PairHist, std::vector<o2::framework::AxisSpec>> pairTrackV0HistSpec;
    std::map<closepairrejection::CprHist, std::vector<o2::framework::AxisSpec>> cprHistSpec = closepairrejection::makeCprHistSpecMap(confCpr);
    std::map<paircleaner::PairCleanerHist, std::vector<o2::framework::AxisSpec>> pairCleanerHistSpec = paircleaner::makePairCleanerHistSpecMap(confPairCleaner);

    if (processFitVars) {
      colHistSpec = colhistmanager::makeColHistSpecMap(confCollisionBinning);
      trackHistSpec = trackhistmanager::makeTrackHistSpecMap(confTrackBinning);
      posDauSpec = daughterhistmanager::makeDaughterHistSpecMap(confPosDauBinning);
      negDauSpec = daughterhistmanager::makeDaughterHistSpecMap(confNegDauBinning);
      pairTrackV0HistSpec = pairhistmanager::makePairHistSpecMap(confPairBinning, confMixing);
      if (processLambda) {
        lambdaHistSpec = v0histmanager::makeV0HistSpecMap(confLambdaBinning);
        pairTrackLambdaBuilder.init<modes::Mode::kSe_Reco_FitVars, modes::Mode::kMe_Reco_FitVars>(&hRegistry, confCollisionBinning, confTrackSelection, confTrackCleaner, lambdaSelection, confLambdaCleaner, confCpr, confMixing, confPairBinning, confPairCuts, colHistSpec, trackHistSpec, lambdaHistSpec, posDauSpec, negDauSpec, pairTrackV0HistSpec, cprHistSpec, pairCleanerHistSpec);
      } else {
        k0shortHistSpec = v0histmanager::makeV0HistSpecMap(confK0shortBinning);
        pairTrackK0shortBuilder.init<modes::Mode::kSe_Reco_FitVars, modes::Mode::kMe_Reco_FitVars>(&hRegistry, confCollisionBinning, confTrackSelection, confTrackCleaner, k0shortSelection, confK0shortCleaner, confCpr, confMixing, confPairBinning, confPairCuts, colHistSpec, trackHistSpec, k0shortHistSpec, posDauSpec, negDauSpec, pairTrackV0HistSpec, cprHistSpec, pairCleanerHistSpec);
      }
    } else if (processData) {
      colHistSpec = colhistmanager::makeColHistSpecMap(confCollisionBinning);
      trackHistSpec = trackhistmanager::makeTrackHistSpecMap(confTrackBinning);
      posDauSpec = daughterhistmanager::makeDaughterHistSpecMap(confPosDauBinning);
      negDauSpec = daughterhistmanager::makeDaughterHistSpecMap(confNegDauBinning);
      pairTrackV0HistSpec = pairhistmanager::makePairHistSpecMap(confPairBinning, confMixing);
      if (processLambda) {
        lambdaHistSpec = v0histmanager::makeV0HistSpecMap(confLambdaBinning);
        pairTrackLambdaBuilder.init<modes::Mode::kSe_Reco, modes::Mode::kMe_Reco>(&hRegistry, confCollisionBinning, confTrackSelection, confTrackCleaner, lambdaSelection, confLambdaCleaner, confCpr, confMixing, confPairBinning, confPairCuts, colHistSpec, trackHistSpec, lambdaHistSpec, posDauSpec, negDauSpec, pairTrackV0HistSpec, cprHistSpec, pairCleanerHistSpec);
      } else {
        k0shortHistSpec = v0histmanager::makeV0HistSpecMap(confK0shortBinning);
        pairTrackK0shortBuilder.init<modes::Mode::kSe_Reco, modes::Mode::kMe_Reco>(&hRegistry, confCollisionBinning, confTrackSelection, confTrackCleaner, k0shortSelection, confK0shortCleaner, confCpr, confMixing, confPairBinning, confPairCuts, colHistSpec, trackHistSpec, k0shortHistSpec, posDauSpec, negDauSpec, pairTrackV0HistSpec, cprHistSpec, pairCleanerHistSpec);
      }
    } else {
      colHistSpec = colhistmanager::makeColMcHistSpecMap(confCollisionBinning);
      trackHistSpec = trackhistmanager::makeTrackMcHistSpecMap(confTrackBinning);
      posDauSpec = daughterhistmanager::makeDaughterHistSpecMap(confPosDauBinning);
      negDauSpec = daughterhistmanager::makeDaughterHistSpecMap(confNegDauBinning);
      pairTrackV0HistSpec = pairhistmanager::makePairMcHistSpecMap(confPairBinning, confMixing);
      if (processLambda) {
        lambdaHistSpec = v0histmanager::makeV0McHistSpecMap(confLambdaBinning);
        pairTrackLambdaBuilder.init<modes::Mode::kSe_Reco_Mc_FitVars, modes::Mode::kMe_Reco_Mc_FitVars>(&hRegistry, confCollisionBinning, confTrackSelection, confTrackCleaner, lambdaSelection, confLambdaCleaner, confCpr, confMixing, confPairBinning, confPairCuts, colHistSpec, trackHistSpec, lambdaHistSpec, posDauSpec, negDauSpec, pairTrackV0HistSpec, cprHistSpec, pairCleanerHistSpec);
      } else {
        k0shortHistSpec = v0histmanager::makeV0McHistSpecMap(confK0shortBinning);
        pairTrackK0shortBuilder.init<modes::Mode::kSe_Reco_Mc_FitVars, modes::Mode::kMe_Reco_Mc_FitVars>(&hRegistry, confCollisionBinning, confTrackSelection, confTrackCleaner, k0shortSelection, confK0shortCleaner, confCpr, confMixing, confPairBinning, confPairCuts, colHistSpec, trackHistSpec, k0shortHistSpec, posDauSpec, negDauSpec, pairTrackV0HistSpec, cprHistSpec, pairCleanerHistSpec);
      }
    }

    // opt-in: only connect to CCDB if the angular-correlation weight is actually enabled --
    // only whichever builder was actually init()'d above (processLambda xor processK0short)
    // can ever report true here
    if (pairTrackLambdaBuilder.angularUseWeight() || pairTrackK0shortBuilder.angularUseWeight()) {
      LOG(info) << "Setting up connection to CCDB with URL: " << confAngularWeightCcdb.ccdbUrl.value;
      ccdb->setURL(confAngularWeightCcdb.ccdbUrl.value);
      ccdb->setCaching(true);
      ccdb->setLocalObjectValidityChecking();
      int64_t now = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
      ccdb->setCreatedNotAfter(now);

      auto* effHist1Raw = ccdb->getForTimeStamp<TH1>(confAngularWeightCcdb.effHistPath1.value, now);
      auto* effHist2Raw = ccdb->getForTimeStamp<TH1>(confAngularWeightCcdb.effHistPath2.value, now);
      if (!effHist1Raw || !effHist2Raw) {
        LOG(fatal) << "AngularWeightCcdb.useWeight is enabled, but the efficiency histogram(s) could not be loaded from CCDB "
                      "(path1=\""
                   << confAngularWeightCcdb.effHistPath1.value << "\", path2=\"" << confAngularWeightCcdb.effHistPath2.value << "\"). Breaking...";
      }
      // clone and detach from CCDB's own object so we own a histogram with a lifetime that
      // outlives this init() call, independent of CCDB's internal cache
      std::shared_ptr<TH1> effHist1(dynamic_cast<TH1*>(effHist1Raw->Clone()));
      effHist1->SetDirectory(nullptr);
      std::shared_ptr<TH1> effHist2(dynamic_cast<TH1*>(effHist2Raw->Clone()));
      effHist2->SetDirectory(nullptr);
      if (processLambda) {
        pairTrackLambdaBuilder.setAngularEfficiencyHistograms(effHist1, effHist2);
      } else {
        pairTrackK0shortBuilder.setAngularEfficiencyHistograms(effHist1, effHist2);
      }
    }

    hRegistry.print();
  };

  void processLambdaSameEvent(FilteredFemtoCollision const& col, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoLambdas const& lambdas)
  {
    pairTrackLambdaBuilder.processSameEvent<modes::Mode::kSe_Reco>(col, tracks, daughters, trackPartition, lambdas, lambdaPartition, cache);
  }
  PROCESS_SWITCH(FemtoPairTrackV0, processLambdaSameEvent, "Enable processing same event processing for tracks and lambdas", true);

  void processLambdaSameEventMc(FilteredFemtoCollisionWithLabel const& col, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoDaughtersWithLabel const& daughters, FemtoLambdasWithLabel const& lambdas, FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairTrackLambdaBuilder.processSameEvent<modes::Mode::kSe_Reco_Mc_FitVars>(col, mcCols, tracks, daughters, trackWithLabelPartition, lambdas, lambdaWithLabelPartition, mcParticles, mcMothers, mcPartonicMothers, cache);
  }
  PROCESS_SWITCH(FemtoPairTrackV0, processLambdaSameEventMc, "Enable processing same event processing for tracks and lambdas with MC information", false);

  // Opt-in counterpart of processLambdaMixedEvent() below -- same "Partition declared and bound
  // inside process()" idiom as femtoPairTrackTrack.cxx's processMixedEventWithTagging. Requires a
  // femto-collision-tagger device (processTrackV0 enabled) in the same workflow -- see init().
  void processLambdaMixedEventWithTagging(FilteredFemtoCollisionsWithTags const& cols, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoLambdas const& /*lambas*/)
  {
    o2::framework::Partition<FilteredFemtoCollisionsWithTags> taggedCollisions = ncheckbit(o2::aod::femtocollisions::collisionTag, confTaggingLambda.internalTagMask);
    taggedCollisions.bindTable(cols);
    pairTrackLambdaBuilder.processMixedEvent<modes::Mode::kMe_Reco>(taggedCollisions, tracks, daughters, trackPartition, lambdaPartition, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackV0, processLambdaMixedEventWithTagging, "Enable processing mixed event processing for tracks and lambdas, pre-filtered using the collision tagger", false);

  void processLambdaMixedEvent(FilteredFemtoCollisions const& cols, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoLambdas const& /*lambas*/)
  {
    pairTrackLambdaBuilder.processMixedEvent<modes::Mode::kMe_Reco>(cols, tracks, daughters, trackPartition, lambdaPartition, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackV0, processLambdaMixedEvent, "Enable processing mixed event processing for tracks and lambdas", true);

  void processLambdaMixedEventMc(FilteredFemtoCollisionsWithLabel const& cols, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoDaughtersWithLabel const& daughters, FemtoLambdasWithLabel const& /*lambas*/, FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairTrackLambdaBuilder.processMixedEvent<modes::Mode::kMe_Reco_Mc_FitVars>(cols, mcCols, tracks, daughters, trackWithLabelPartition, lambdaWithLabelPartition, mcParticles, mcMothers, mcPartonicMothers, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackV0, processLambdaMixedEventMc, "Enable processing mixed event processing for tracks and lambdas with MC information", false);

  void processLambdaSameEventWithFitVars(FilteredFemtoCollision const& col, FemtoTracksWithFitVars const& tracks, FemtoDaughters const& daughters, FemtoLambdasWithFitVars const& lambdas)
  {
    pairTrackLambdaBuilder.processSameEvent<modes::Mode::kSe_Reco_FitVars>(col, tracks, daughters, trackWithFitVarsPartition, lambdas, lambdaWithFitVarsPartition, cache);
  }
  PROCESS_SWITCH(FemtoPairTrackV0, processLambdaSameEventWithFitVars, "Enable processing same event processing for tracks and lambdas, carrying through FitVars tables", false);

  void processLambdaMixedEventWithFitVars(FilteredFemtoCollisions const& cols, FemtoTracksWithFitVars const& tracks, FemtoDaughters const& daughters, FemtoLambdasWithFitVars const& /*lambas*/)
  {
    pairTrackLambdaBuilder.processMixedEvent<modes::Mode::kMe_Reco_FitVars>(cols, tracks, daughters, trackWithFitVarsPartition, lambdaWithFitVarsPartition, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackV0, processLambdaMixedEventWithFitVars, "Enable processing mixed event processing for tracks and lambdas, carrying through FitVars tables", false);

  // Same tagging filter as processLambdaMixedEventWithTagging above, on a collision table that
  // also carries FColLabels, and the MC-aware processMixedEvent overload (same as processLambdaMixedEventMc).
  void processLambdaMixedEventMcWithTagging(FilteredFemtoCollisionsWithLabelAndTags const& cols, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoDaughtersWithLabel const& daughters, FemtoLambdasWithLabel const& /*lambas*/, FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    o2::framework::Partition<FilteredFemtoCollisionsWithLabelAndTags> taggedCollisions = ncheckbit(o2::aod::femtocollisions::collisionTag, confTaggingLambda.internalTagMask);
    taggedCollisions.bindTable(cols);
    taggedCollisions.bindExternalIndices(&mcCols); // filtered copy loses the FMcCols binding that fMcCol_as() needs
    pairTrackLambdaBuilder.processMixedEvent<modes::Mode::kMe_Reco_Mc_FitVars>(taggedCollisions, mcCols, tracks, daughters, trackWithLabelPartition, lambdaWithLabelPartition, mcParticles, mcMothers, mcPartonicMothers, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackV0, processLambdaMixedEventMcWithTagging, "Enable processing mixed event processing for tracks and lambdas, pre-filtered using the collision tagger, with mc information", false);

  void processK0shortSameEvent(FilteredFemtoCollision const& col, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoK0shorts const& k0shorts)
  {
    pairTrackK0shortBuilder.processSameEvent<modes::Mode::kSe_Reco>(col, tracks, daughters, trackPartition, k0shorts, k0shortPartition, cache);
  }
  PROCESS_SWITCH(FemtoPairTrackV0, processK0shortSameEvent, "Enable processing same event processing for tracks and k0shorts", false);

  void processK0shortSameEventMc(FilteredFemtoCollisionWithLabel const& col, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoDaughtersWithLabel const& daughters, FemtoK0shortsWithLabel const& k0shorts, FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairTrackK0shortBuilder.processSameEvent<modes::Mode::kSe_Reco_Mc_FitVars>(col, mcCols, tracks, daughters, trackWithLabelPartition, k0shorts, k0shortWithLabelPartition, mcParticles, mcMothers, mcPartonicMothers, cache);
  }
  PROCESS_SWITCH(FemtoPairTrackV0, processK0shortSameEventMc, "Enable processing same event processing for tracks and k0shorts with MC information", false);

  // Opt-in counterpart of processK0shortMixedEvent() below -- same "Partition declared and bound
  // inside process()" idiom as femtoPairTrackTrack.cxx's processMixedEventWithTagging. Requires a
  // femto-collision-tagger device (processTrackV0 enabled) in the same workflow -- see init().
  void processK0shortMixedEventWithTagging(FilteredFemtoCollisionsWithTags const& cols, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoK0shorts const& /*k0shorts*/)
  {
    o2::framework::Partition<FilteredFemtoCollisionsWithTags> taggedCollisions = ncheckbit(o2::aod::femtocollisions::collisionTag, confTaggingK0short.internalTagMask);
    taggedCollisions.bindTable(cols);
    pairTrackK0shortBuilder.processMixedEvent<modes::Mode::kMe_Reco>(taggedCollisions, tracks, daughters, trackPartition, k0shortPartition, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackV0, processK0shortMixedEventWithTagging, "Enable processing mixed event processing for tracks and k0shorts, pre-filtered using the collision tagger", false);

  void processK0shortMixedEvent(FilteredFemtoCollisions const& cols, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoK0shorts const& /*k0shorts*/)
  {
    pairTrackK0shortBuilder.processMixedEvent<modes::Mode::kMe_Reco>(cols, tracks, daughters, trackPartition, k0shortPartition, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackV0, processK0shortMixedEvent, "Enable processing mixed event processing for tracks and k0shorts", false);

  void processK0shortMixedEventMc(FilteredFemtoCollisionsWithLabel const& cols, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoDaughtersWithLabel const& daughters, FemtoK0shortsWithLabel const& /*k0shorts*/, FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairTrackK0shortBuilder.processMixedEvent<modes::Mode::kMe_Reco_Mc_FitVars>(cols, mcCols, tracks, daughters, trackWithLabelPartition, k0shortWithLabelPartition, mcParticles, mcMothers, mcPartonicMothers, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackV0, processK0shortMixedEventMc, "Enable processing mixed event processing for tracks and k0shorts with mc information", false);

  void processK0shortSameEventWithFitVars(FilteredFemtoCollision const& col, FemtoTracksWithFitVars const& tracks, FemtoDaughters const& daughters, FemtoK0shortsWithFitVars const& k0shorts)
  {
    pairTrackK0shortBuilder.processSameEvent<modes::Mode::kSe_Reco_FitVars>(col, tracks, daughters, trackWithFitVarsPartition, k0shorts, k0shortWithFitVarsPartition, cache);
  }
  PROCESS_SWITCH(FemtoPairTrackV0, processK0shortSameEventWithFitVars, "Enable processing same event processing for tracks and k0shorts, carrying through FitVars tables", false);

  void processK0shortMixedEventWithFitVars(FilteredFemtoCollisions const& cols, FemtoTracksWithFitVars const& tracks, FemtoDaughters const& daughters, FemtoK0shortsWithFitVars const& /*k0shorts*/)
  {
    pairTrackK0shortBuilder.processMixedEvent<modes::Mode::kMe_Reco_FitVars>(cols, tracks, daughters, trackWithFitVarsPartition, k0shortWithFitVarsPartition, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackV0, processK0shortMixedEventWithFitVars, "Enable processing mixed event processing for tracks and k0shorts, carrying through FitVars tables", false);

  // Same tagging filter as processK0shortMixedEventWithTagging above, on a collision table that
  // also carries FColLabels, and the MC-aware processMixedEvent overload (same as processK0shortMixedEventMc).
  void processK0shortMixedEventMcWithTagging(FilteredFemtoCollisionsWithLabelAndTags const& cols, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoDaughtersWithLabel const& daughters, FemtoK0shortsWithLabel const& /*k0shorts*/, FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    o2::framework::Partition<FilteredFemtoCollisionsWithLabelAndTags> taggedCollisions = ncheckbit(o2::aod::femtocollisions::collisionTag, confTaggingK0short.internalTagMask);
    taggedCollisions.bindTable(cols);
    taggedCollisions.bindExternalIndices(&mcCols); // filtered copy loses the FMcCols binding that fMcCol_as() needs
    pairTrackK0shortBuilder.processMixedEvent<modes::Mode::kMe_Reco_Mc_FitVars>(taggedCollisions, mcCols, tracks, daughters, trackWithLabelPartition, k0shortWithLabelPartition, mcParticles, mcMothers, mcPartonicMothers, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackV0, processK0shortMixedEventMcWithTagging, "Enable processing mixed event processing for tracks and k0shorts, pre-filtered using the collision tagger, with mc information", false);
};

o2::framework::WorkflowSpec defineDataProcessing(o2::framework::ConfigContext const& context)
{
  o2::framework::WorkflowSpec workflow{
    adaptAnalysisTask<FemtoPairTrackV0>(context),
  };
  return workflow;
}
