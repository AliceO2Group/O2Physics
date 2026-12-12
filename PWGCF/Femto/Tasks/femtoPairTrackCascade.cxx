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

/// \file femtoPairTrackCascade.cxx
/// \brief Tasks that computes correlation between tracks and cascades
/// \author Anton Riedel, TU München, anton.riedel@cern.ch

#include "PWGCF/Femto/Core/cascadeBuilder.h"
#include "PWGCF/Femto/Core/cascadeHistManager.h"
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

struct FemtoPairTrackCascade {

  // setup tables
  using FemtoCollisions = o2::soa::Join<o2::aod::FCols, o2::aod::FColMasks>;
  using FilteredFemtoCollisions = o2::soa::Filtered<FemtoCollisions>;
  using FilteredFemtoCollision = FilteredFemtoCollisions::iterator;

  using FemtoCollisionsWithLabel = o2::soa::Join<FemtoCollisions, o2::aod::FColLabels>;
  using FilteredFemtoCollisionsWithLabel = o2::soa::Filtered<FemtoCollisionsWithLabel>;
  using FilteredFemtoCollisionWithLabel = FilteredFemtoCollisionsWithLabel::iterator;

  // opt-in FColTags , only needed by processXiMixedEventWithTagging/processOmegaMixedEventWithTagging
  using FemtoCollisionsWithTags = o2::soa::Join<FemtoCollisions, o2::aod::FColTags>;
  using FilteredFemtoCollisionsWithTags = o2::soa::Filtered<FemtoCollisionsWithTags>;

  // opt-in: carries both FColLabels and FColTags, for the processXxxMixedEventMcWithTagging
  // functions below -- same collisionFilter auto-apply reasoning as FemtoCollisionsWithTags above.
  using FemtoCollisionsWithLabelAndTags = o2::soa::Join<FemtoCollisionsWithLabel, o2::aod::FColTags>;
  using FilteredFemtoCollisionsWithLabelAndTags = o2::soa::Filtered<FemtoCollisionsWithLabelAndTags>;

  using FemtoTracks = o2::soa::Join<o2::aod::FTracks, o2::aod::FTrackMasks>;
  using FemtoXis = o2::soa::Join<o2::aod::FXis, o2::aod::FXiMasks, o2::aod::FXiDecays>;
  using FemtoDaughters = o2::aod::FDaughters;
  using FemtoDaughtersWithLabel = o2::soa::Join<FemtoDaughters, o2::aod::FDaughterLabels>;
  using FemtoOmegas = o2::soa::Join<o2::aod::FOmegas, o2::aod::FOmegaMasks, o2::aod::FOmegaDecays>;

  using FemtoTracksWithLabel = o2::soa::Join<FemtoTracks, o2::aod::FTrackLabels, o2::aod::FItsPurity, o2::aod::FTpcPurity, o2::aod::FTofPurity, o2::aod::FTrackDcas>;
  using FemtoXisWithLabel = o2::soa::Join<FemtoXis, o2::aod::FXiLabels, o2::aod::FXiFrac>;
  using FemtoOmegasWithLabel = o2::soa::Join<FemtoOmegas, o2::aod::FOmegaLabels, o2::aod::FOmegaFrac>;

  // reco-only + FitVars (no MC labels, but carries the opt-in purity/fraction tables)
  using FemtoTracksWithFitVars = o2::soa::Join<FemtoTracks, o2::aod::FItsPurity, o2::aod::FTpcPurity, o2::aod::FTofPurity, o2::aod::FTrackDcas>;
  using FemtoXisWithFitVars = o2::soa::Join<FemtoXis, o2::aod::FXiFrac>;
  using FemtoOmegasWithFitVars = o2::soa::Join<FemtoOmegas, o2::aod::FOmegaFrac>;

  using FemtoMcParticlesWithLabel = o2::soa::Join<o2::aod::FMcParticles, o2::aod::FMcMotherLabels>;

  o2::framework::SliceCache cache;

  // setup collisions
  collisionbuilder::ConfCollisionSelection collisionSelection;
  o2::framework::expressions::Filter collisionFilter = MAKE_COLLISION_FILTER(collisionSelection);
  colhistmanager::ConfCollisionBinning confCollisionBinning;

  // opt-in, only needed by processXiMixedEventWithTagging/processOmegaMixedEventWithTagging --
  // two separate instances since Xi and Omega are tagged independently (see init()).
  collisiontagger::ConfTagging<static_cast<char const*>(collisiontagger::role::TrackXiPair)> confTaggingXi;
  collisiontagger::ConfTagging<static_cast<char const*>(collisiontagger::role::TrackOmegaPair)> confTaggingOmega;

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

  // setup for daughters/bachelor
  daughterhistmanager::ConfCascadePosDauBinning confPosDauBinning;
  daughterhistmanager::ConfCascadeNegDauBinning confNegDauBinning;
  daughterhistmanager::ConfCascadeBachelorBinning confBachelorBinning;

  // setup xis
  cascadebuilder::ConfXiSelection confXiSelection;
  cascadehistmanager::ConfXiBinning confXiBinning;
  particlecleaner::ConfXiCleaner1 confXiCleaner;

  o2::framework::Partition<FemtoXis> xiPartition = MAKE_CASCADE_PARTITION(confXiSelection);
  o2::framework::Preslice<FemtoXis> perColXis = o2::aod::femtobase::stored::fColId;

  o2::framework::Partition<FemtoXisWithLabel> xiWithLabelPartition = MAKE_CASCADE_PARTITION(confXiSelection);
  o2::framework::Preslice<FemtoXisWithLabel> perColXisWithLabel = o2::aod::femtobase::stored::fColId;

  o2::framework::Partition<FemtoXisWithFitVars> xiWithFitVarsPartition = MAKE_CASCADE_PARTITION(confXiSelection);
  o2::framework::Preslice<FemtoXisWithFitVars> perColXisWithFitVars = o2::aod::femtobase::stored::fColId;

  // setup omegas
  cascadebuilder::ConfOmegaSelection confOmegaSelection;
  cascadehistmanager::ConfOmegaBinning confOmegaBinning;
  particlecleaner::ConfOmegaCleaner1 confOmegaCleaner;

  o2::framework::Partition<FemtoOmegas> omegaPartition = MAKE_CASCADE_PARTITION(confOmegaSelection);
  o2::framework::Preslice<FemtoOmegas> perColOmegas = o2::aod::femtobase::stored::fColId;

  o2::framework::Partition<FemtoOmegasWithLabel> omegaWithLabelPartition = MAKE_CASCADE_PARTITION(confOmegaSelection);
  o2::framework::Preslice<FemtoOmegasWithLabel> perColOmegasWithLabel = o2::aod::femtobase::stored::fColId;

  o2::framework::Partition<FemtoOmegasWithFitVars> omegaWithFitVarsPartition = MAKE_CASCADE_PARTITION(confOmegaSelection);
  o2::framework::Preslice<FemtoOmegasWithFitVars> perColOmegasWithFitVars = o2::aod::femtobase::stored::fColId;

  // setup pairs
  pairhistmanager::ConfPairBinning confPairBinning;
  pairhistmanager::ConfPairCuts confPairCuts;
  paircleaner::ConfPairCleanerBinning confPairCleaner;

  pairbuilder::PairTrackCascadeBuilder<
    trackhistmanager::PrefixTrack1Se,
    cascadehistmanager::PrefixXiSe,
    trackhistmanager::PrefixCascadeBachelorSe,
    trackhistmanager::PrefixCascadePosDaughterSe,
    trackhistmanager::PrefixCascadeNegDaughterSe,
    trackhistmanager::PrefixTrack1Me,
    cascadehistmanager::PrefixXiMe,
    trackhistmanager::PrefixCascadeBachelorMe,
    trackhistmanager::PrefixCascadePosDaughterMe,
    trackhistmanager::PrefixCascadeNegDaughterMe,
    pairhistmanager::PrefixTrackCascadeSe,
    pairhistmanager::PrefixTrackCascadeMe,
    closepairrejection::PrefixTrackCascadeBachelorSe,
    closepairrejection::PrefixTrackV0DaughterSe,
    closepairrejection::PrefixTrackCascadeBachelorMe,
    closepairrejection::PrefixTrackV0DaughterMe,
    modes::Cascade::kXi>
    pairTrackXiBuilder;

  pairbuilder::PairTrackCascadeBuilder<
    trackhistmanager::PrefixTrack1Se,
    cascadehistmanager::PrefixOmegaSe,
    trackhistmanager::PrefixCascadeBachelorSe,
    trackhistmanager::PrefixCascadePosDaughterSe,
    trackhistmanager::PrefixCascadeNegDaughterSe,
    trackhistmanager::PrefixTrack1Me,
    cascadehistmanager::PrefixOmegaMe,
    trackhistmanager::PrefixCascadeBachelorMe,
    trackhistmanager::PrefixCascadePosDaughterMe,
    trackhistmanager::PrefixCascadeNegDaughterMe,
    pairhistmanager::PrefixTrackCascadeSe,
    pairhistmanager::PrefixTrackCascadeMe,
    closepairrejection::PrefixTrackCascadeBachelorSe,
    closepairrejection::PrefixTrackV0DaughterSe,
    closepairrejection::PrefixTrackCascadeBachelorMe,
    closepairrejection::PrefixTrackV0DaughterMe,
    modes::Cascade::kOmega>
    pairTrackOmegaBuilder;

  // setup mixing
  std::vector<double> defaultVtxBins{10, -10, 10};
  std::vector<double> defaultMultBins{50, 0, 200};
  std::vector<double> defaultCentBins{10, 0, 100};
  o2::framework::ColumnBinningPolicy<o2::aod::femtocollisions::PosZ, o2::aod::femtocollisions::Mult> mixBinsVtxMult{{defaultVtxBins, defaultMultBins}};
  o2::framework::ColumnBinningPolicy<o2::aod::femtocollisions::PosZ, o2::aod::femtocollisions::Cent> mixBinsVtxCent{{defaultVtxBins, defaultCentBins}};
  o2::framework::ColumnBinningPolicy<o2::aod::femtocollisions::PosZ, o2::aod::femtocollisions::Mult, o2::aod::femtocollisions::Cent> mixBinsVtxMultCent{{defaultVtxBins, defaultMultBins, defaultCentBins}};
  pairhistmanager::ConfMixing confMixing;

  o2::framework::HistogramRegistry hRegistry{"FemtoTrackCascade", {}, o2::framework::OutputObjHandlingPolicy::AnalysisObject};

  // setup cpr
  closepairrejection::ConfCprTrackCascadeBachelor confCprBachelor;
  closepairrejection::ConfCprTrackV0Daughter confCprV0Daughter;

  // opt-in, only needed if AngularPlots.useWeight is enabled -- Xi/Omega process functions
  // never run at the same time, so one instance is enough (effHistPath1 is the track,
  // effHistPath2 is whichever cascade species this task instance is actually configured to run)
  pairhistmanager::ConfAngularWeightCcdb confAngularWeightCcdb;
  o2::framework::Service<o2::ccdb::BasicCCDBManager> ccdb{};

  void init(o2::framework::InitContext& context)
  {
    bool processData = doprocessXiSameEvent || doprocessXiMixedEvent || doprocessOmegaSameEvent || doprocessOmegaMixedEvent || doprocessXiMixedEventWithTagging || doprocessOmegaMixedEventWithTagging;
    bool processFitVars = doprocessXiSameEventWithFitVars || doprocessXiMixedEventWithFitVars || doprocessOmegaSameEventWithFitVars || doprocessOmegaMixedEventWithFitVars;
    bool processMc = doprocessXiSameEventMc || doprocessXiMixedEventMc || doprocessOmegaSameEventMc || doprocessOmegaMixedEventMc || doprocessXiMixedEventMcWithTagging || doprocessOmegaMixedEventMcWithTagging;

    if (static_cast<int>(processData) + static_cast<int>(processFitVars) + static_cast<int>(processMc) > 1) {
      LOG(fatal) << "More than one of data, FitVars or mc processing is activated. Breaking...";
    }

    bool processXi = doprocessXiSameEvent || doprocessXiSameEventWithFitVars || doprocessXiSameEventMc || doprocessXiMixedEvent || doprocessXiMixedEventWithFitVars || doprocessXiMixedEventMc || doprocessXiMixedEventWithTagging || doprocessXiMixedEventMcWithTagging;
    bool processOmega = doprocessOmegaSameEvent || doprocessOmegaSameEventWithFitVars || doprocessOmegaSameEventMc || doprocessOmegaMixedEvent || doprocessOmegaMixedEventWithFitVars || doprocessOmegaMixedEventMc || doprocessOmegaMixedEventWithTagging || doprocessOmegaMixedEventMcWithTagging;

    // Each species discovers its own tag bit independently (see Core/collisionTagger.h).
    if (doprocessXiMixedEventWithTagging || doprocessOmegaMixedEventWithTagging || doprocessXiMixedEventMcWithTagging || doprocessOmegaMixedEventMcWithTagging) {
      auto const& workflows = context.services().get<o2::framework::RunningWorkflowInfo const>();
      auto const& ownDevice = context.services().get<o2::framework::DeviceSpec const>();
      auto roles = collisiontagger::discoverTaggedRoles(workflows);
      if (doprocessXiMixedEventWithTagging || doprocessXiMixedEventMcWithTagging) {
        int bit = collisiontagger::findOwnBit(roles, ownDevice.name, confTaggingXi.Role);
        if (bit < 0) {
          LOG(fatal) << "A processXiMixedEventWithTagging* function is enabled, but no femto-collision-tagger device "
                     << "(with processTrackCascade enabled) tagging this device (" << ownDevice.name << ") was found in this workflow.";
        }
        confTaggingXi.internalTagMask.value = static_cast<datatypes::CollisionTagType>(1) << bit;
        LOG(info) << "Collision tagger bit for " << ownDevice.name << " (Xi): " << bit;
      }
      if (doprocessOmegaMixedEventWithTagging || doprocessOmegaMixedEventMcWithTagging) {
        int bit = collisiontagger::findOwnBit(roles, ownDevice.name, confTaggingOmega.Role);
        if (bit < 0) {
          LOG(fatal) << "A processOmegaMixedEventWithTagging* function is enabled, but no femto-collision-tagger device "
                     << "(with processTrackCascade enabled) tagging this device (" << ownDevice.name << ") was found in this workflow.";
        }
        confTaggingOmega.internalTagMask.value = static_cast<datatypes::CollisionTagType>(1) << bit;
        LOG(info) << "Collision tagger bit for " << ownDevice.name << " (Omega): " << bit;
      }
    }

    if (processXi && processOmega) {
      LOG(fatal) << "Both xi-track and omega-track processing is enabled. Breaking...";
    }

    // setup columnpolicy for binning
    // default values are used during instantiation, so we need to explicity update them here
    mixBinsVtxMult = {{confMixing.vtxBins.value, confMixing.multBins.value}};
    mixBinsVtxCent = {{confMixing.vtxBins.value, confMixing.centBins.value}};
    mixBinsVtxMultCent = {{confMixing.vtxBins.value, confMixing.multBins.value, confMixing.centBins.value}};

    std::map<colhistmanager::ColHist, std::vector<o2::framework::AxisSpec>> colHistSpec;
    std::map<trackhistmanager::TrackHist, std::vector<o2::framework::AxisSpec>> trackHistSpec;
    std::map<daughterhistmanager::DaughterHist, std::vector<o2::framework::AxisSpec>> bachelorHistSpec;
    std::map<daughterhistmanager::DaughterHist, std::vector<o2::framework::AxisSpec>> posDauSpec;
    std::map<daughterhistmanager::DaughterHist, std::vector<o2::framework::AxisSpec>> negDauSpec;
    std::map<cascadehistmanager::CascadeHist, std::vector<o2::framework::AxisSpec>> xiHistSpec;
    std::map<cascadehistmanager::CascadeHist, std::vector<o2::framework::AxisSpec>> omegaHistSpec;
    std::map<pairhistmanager::PairHist, std::vector<o2::framework::AxisSpec>> pairTrackCascadeHistSpec;

    std::map<closepairrejection::CprHist, std::vector<o2::framework::AxisSpec>> cprHistSpecBachelor = closepairrejection::makeCprHistSpecMap(confCprBachelor);
    std::map<closepairrejection::CprHist, std::vector<o2::framework::AxisSpec>> cprHistSpecV0Daughter = closepairrejection::makeCprHistSpecMap(confCprV0Daughter);
    std::map<paircleaner::PairCleanerHist, std::vector<o2::framework::AxisSpec>> pairCleanerHistSpec = paircleaner::makePairCleanerHistSpecMap(confPairCleaner);

    if (processFitVars) {
      colHistSpec = colhistmanager::makeColHistSpecMap(confCollisionBinning);
      trackHistSpec = trackhistmanager::makeTrackHistSpecMap(confTrackBinning);
      bachelorHistSpec = daughterhistmanager::makeDaughterHistSpecMap(confBachelorBinning);
      posDauSpec = daughterhistmanager::makeDaughterHistSpecMap(confPosDauBinning);
      negDauSpec = daughterhistmanager::makeDaughterHistSpecMap(confNegDauBinning);
      pairTrackCascadeHistSpec = pairhistmanager::makePairHistSpecMap(confPairBinning, confMixing);
      if (processXi) {
        xiHistSpec = cascadehistmanager::makeCascadeHistSpecMap(confXiBinning);
        pairTrackXiBuilder.init<modes::Mode::kSe_Reco_FitVars, modes::Mode::kMe_Reco_FitVars>(&hRegistry, confCollisionBinning, confTrackSelection, confTrackCleaner, confXiSelection, confXiCleaner, confCprBachelor, confCprV0Daughter, confMixing, confPairBinning, confPairCuts, colHistSpec, trackHistSpec, xiHistSpec, bachelorHistSpec, posDauSpec, negDauSpec, pairTrackCascadeHistSpec, cprHistSpecBachelor, cprHistSpecV0Daughter, pairCleanerHistSpec);
      } else {
        omegaHistSpec = cascadehistmanager::makeCascadeHistSpecMap(confOmegaBinning);
        pairTrackOmegaBuilder.init<modes::Mode::kSe_Reco_FitVars, modes::Mode::kMe_Reco_FitVars>(&hRegistry, confCollisionBinning, confTrackSelection, confTrackCleaner, confOmegaSelection, confOmegaCleaner, confCprBachelor, confCprV0Daughter, confMixing, confPairBinning, confPairCuts, colHistSpec, trackHistSpec, omegaHistSpec, bachelorHistSpec, posDauSpec, negDauSpec, pairTrackCascadeHistSpec, cprHistSpecBachelor, cprHistSpecV0Daughter, pairCleanerHistSpec);
      }
    } else if (processData) {
      colHistSpec = colhistmanager::makeColHistSpecMap(confCollisionBinning);
      trackHistSpec = trackhistmanager::makeTrackHistSpecMap(confTrackBinning);
      bachelorHistSpec = daughterhistmanager::makeDaughterHistSpecMap(confBachelorBinning);
      posDauSpec = daughterhistmanager::makeDaughterHistSpecMap(confPosDauBinning);
      negDauSpec = daughterhistmanager::makeDaughterHistSpecMap(confNegDauBinning);
      pairTrackCascadeHistSpec = pairhistmanager::makePairHistSpecMap(confPairBinning, confMixing);
      if (processXi) {
        xiHistSpec = cascadehistmanager::makeCascadeHistSpecMap(confXiBinning);
        pairTrackXiBuilder.init<modes::Mode::kSe_Reco, modes::Mode::kMe_Reco>(&hRegistry, confCollisionBinning, confTrackSelection, confTrackCleaner, confXiSelection, confXiCleaner, confCprBachelor, confCprV0Daughter, confMixing, confPairBinning, confPairCuts, colHistSpec, trackHistSpec, xiHistSpec, bachelorHistSpec, posDauSpec, negDauSpec, pairTrackCascadeHistSpec, cprHistSpecBachelor, cprHistSpecV0Daughter, pairCleanerHistSpec);
      } else {
        omegaHistSpec = cascadehistmanager::makeCascadeHistSpecMap(confOmegaBinning);
        pairTrackCascadeHistSpec = pairhistmanager::makePairHistSpecMap(confPairBinning, confMixing);
        pairTrackOmegaBuilder.init<modes::Mode::kSe_Reco, modes::Mode::kMe_Reco>(&hRegistry, confCollisionBinning, confTrackSelection, confTrackCleaner, confOmegaSelection, confOmegaCleaner, confCprBachelor, confCprV0Daughter, confMixing, confPairBinning, confPairCuts, colHistSpec, trackHistSpec, omegaHistSpec, bachelorHistSpec, posDauSpec, negDauSpec, pairTrackCascadeHistSpec, cprHistSpecBachelor, cprHistSpecV0Daughter, pairCleanerHistSpec);
      }
    } else {
      colHistSpec = colhistmanager::makeColMcHistSpecMap(confCollisionBinning);
      trackHistSpec = trackhistmanager::makeTrackMcHistSpecMap(confTrackBinning);
      bachelorHistSpec = daughterhistmanager::makeDaughterHistSpecMap(confBachelorBinning);
      posDauSpec = daughterhistmanager::makeDaughterHistSpecMap(confPosDauBinning);
      negDauSpec = daughterhistmanager::makeDaughterHistSpecMap(confNegDauBinning);
      pairTrackCascadeHistSpec = pairhistmanager::makePairMcHistSpecMap(confPairBinning, confMixing);
      if (processXi) {
        xiHistSpec = cascadehistmanager::makeCascadeMcHistSpecMap(confXiBinning);
        pairTrackXiBuilder.init<modes::Mode::kSe_Reco_Mc_FitVars, modes::Mode::kMe_Reco_Mc_FitVars>(&hRegistry, confCollisionBinning, confTrackSelection, confTrackCleaner, confXiSelection, confXiCleaner, confCprBachelor, confCprV0Daughter, confMixing, confPairBinning, confPairCuts, colHistSpec, trackHistSpec, xiHistSpec, bachelorHistSpec, posDauSpec, negDauSpec, pairTrackCascadeHistSpec, cprHistSpecBachelor, cprHistSpecV0Daughter, pairCleanerHistSpec);
      } else {
        omegaHistSpec = cascadehistmanager::makeCascadeMcHistSpecMap(confOmegaBinning);
        pairTrackOmegaBuilder.init<modes::Mode::kSe_Reco_Mc_FitVars, modes::Mode::kMe_Reco_Mc_FitVars>(&hRegistry, confCollisionBinning, confTrackSelection, confTrackCleaner, confOmegaSelection, confOmegaCleaner, confCprBachelor, confCprV0Daughter, confMixing, confPairBinning, confPairCuts, colHistSpec, trackHistSpec, omegaHistSpec, bachelorHistSpec, posDauSpec, negDauSpec, pairTrackCascadeHistSpec, cprHistSpecBachelor, cprHistSpecV0Daughter, pairCleanerHistSpec);
      }
    }

    // opt-in: only connect to CCDB if the angular-correlation weight is actually enabled --
    // only whichever builder was actually init()'d above (processXi xor processOmega) can
    // ever report true here
    if (pairTrackXiBuilder.angularUseWeight() || pairTrackOmegaBuilder.angularUseWeight()) {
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
      if (processXi) {
        pairTrackXiBuilder.setAngularEfficiencyHistograms(effHist1, effHist2);
      } else {
        pairTrackOmegaBuilder.setAngularEfficiencyHistograms(effHist1, effHist2);
      }
    }

    hRegistry.print();
  };

  void processXiSameEvent(FilteredFemtoCollision const& col, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoXis const& xis)
  {
    pairTrackXiBuilder.processSameEvent<modes::Mode::kSe_Reco>(col, tracks, daughters, trackPartition, xis, xiPartition, cache);
  }
  PROCESS_SWITCH(FemtoPairTrackCascade, processXiSameEvent, "Enable processing same event processing for tracks and xis", true);

  void processXiSameEventMc(FilteredFemtoCollisionWithLabel const& col, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoDaughtersWithLabel const& daughters, FemtoXisWithLabel const& xis, FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairTrackXiBuilder.processSameEvent<modes::Mode::kSe_Reco_Mc_FitVars>(col, mcCols, tracks, daughters, trackWithLabelPartition, xis, xiWithLabelPartition, mcParticles, mcMothers, mcPartonicMothers, cache);
  }
  PROCESS_SWITCH(FemtoPairTrackCascade, processXiSameEventMc, "Enable processing same event processing for tracks and xis with mc information", false);

  // Opt-in counterpart of processXiMixedEvent() below -- same "Partition declared and bound
  // inside process()" idiom as femtoPairTrackTrack.cxx's processMixedEventWithTagging. Requires
  // a femto-collision-tagger device (processTrackCascade enabled) in the same workflow -- see init().
  void processXiMixedEventWithTagging(FilteredFemtoCollisionsWithTags const& cols, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoXis const& /*xis*/)
  {
    o2::framework::Partition<FilteredFemtoCollisionsWithTags> taggedCollisions = ncheckbit(o2::aod::femtocollisions::collisionTag, confTaggingXi.internalTagMask);
    taggedCollisions.bindTable(cols);
    pairTrackXiBuilder.processMixedEvent<modes::Mode::kMe_Reco>(taggedCollisions, tracks, daughters, trackPartition, xiPartition, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackCascade, processXiMixedEventWithTagging, "Enable processing mixed event processing for tracks and xis, pre-filtered using the collision tagger", false);

  void processXiMixedEvent(FilteredFemtoCollisions const& cols, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoXis const& /*xis*/)
  {
    pairTrackXiBuilder.processMixedEvent<modes::Mode::kMe_Reco>(cols, tracks, daughters, trackPartition, xiPartition, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackCascade, processXiMixedEvent, "Enable processing mixed event processing for tracks and xis", true);

  void processXiMixedEventMc(FilteredFemtoCollisionsWithLabel const& cols, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoDaughtersWithLabel const& daughters, FemtoXisWithLabel const& /*xis*/, FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairTrackXiBuilder.processMixedEvent<modes::Mode::kMe_Reco_Mc_FitVars>(cols, mcCols, tracks, daughters, trackWithLabelPartition, xiWithLabelPartition, mcParticles, mcMothers, mcPartonicMothers, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackCascade, processXiMixedEventMc, "Enable processing mixed event processing for tracks and xis with mc information", false);

  void processXiSameEventWithFitVars(FilteredFemtoCollision const& col, FemtoTracksWithFitVars const& tracks, FemtoDaughters const& daughters, FemtoXisWithFitVars const& xis)
  {
    pairTrackXiBuilder.processSameEvent<modes::Mode::kSe_Reco_FitVars>(col, tracks, daughters, trackWithFitVarsPartition, xis, xiWithFitVarsPartition, cache);
  }
  PROCESS_SWITCH(FemtoPairTrackCascade, processXiSameEventWithFitVars, "Enable processing same event processing for tracks and xis, carrying through FitVars tables", false);

  void processXiMixedEventWithFitVars(FilteredFemtoCollisions const& cols, FemtoTracksWithFitVars const& tracks, FemtoDaughters const& daughters, FemtoXisWithFitVars const& /*xis*/)
  {
    pairTrackXiBuilder.processMixedEvent<modes::Mode::kMe_Reco_FitVars>(cols, tracks, daughters, trackWithFitVarsPartition, xiWithFitVarsPartition, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackCascade, processXiMixedEventWithFitVars, "Enable processing mixed event processing for tracks and xis, carrying through FitVars tables", false);

  // Same tagging filter as processXiMixedEventWithTagging above, on a collision table that also
  // carries FColLabels, and the MC-aware processMixedEvent overload (same as processXiMixedEventMc).
  void processXiMixedEventMcWithTagging(FilteredFemtoCollisionsWithLabelAndTags const& cols, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoDaughtersWithLabel const& daughters, FemtoXisWithLabel const& /*xis*/, FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    o2::framework::Partition<FilteredFemtoCollisionsWithLabelAndTags> taggedCollisions = ncheckbit(o2::aod::femtocollisions::collisionTag, confTaggingXi.internalTagMask);
    taggedCollisions.bindTable(cols);
    taggedCollisions.bindExternalIndices(&mcCols); // filtered copy loses the FMcCols binding that fMcCol_as() needs
    pairTrackXiBuilder.processMixedEvent<modes::Mode::kMe_Reco_Mc_FitVars>(taggedCollisions, mcCols, tracks, daughters, trackWithLabelPartition, xiWithLabelPartition, mcParticles, mcMothers, mcPartonicMothers, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackCascade, processXiMixedEventMcWithTagging, "Enable processing mixed event processing for tracks and xis, pre-filtered using the collision tagger, with mc information", false);

  void processOmegaSameEvent(FilteredFemtoCollision const& col, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoOmegas const& omegas)
  {
    pairTrackOmegaBuilder.processSameEvent<modes::Mode::kSe_Reco>(col, tracks, daughters, trackPartition, omegas, omegaPartition, cache);
  }
  PROCESS_SWITCH(FemtoPairTrackCascade, processOmegaSameEvent, "Enable processing same event processing for tracks and omegas", false);

  void processOmegaSameEventMc(FilteredFemtoCollisionWithLabel const& col, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoDaughtersWithLabel const& daughters, FemtoOmegasWithLabel const& omegas, FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairTrackOmegaBuilder.processSameEvent<modes::Mode::kSe_Reco_Mc_FitVars>(col, mcCols, tracks, daughters, trackWithLabelPartition, omegas, omegaWithLabelPartition, mcParticles, mcMothers, mcPartonicMothers, cache);
  }
  PROCESS_SWITCH(FemtoPairTrackCascade, processOmegaSameEventMc, "Enable processing same event processing for tracks and omegas with mc information", false);

  // Opt-in counterpart of processOmegaMixedEvent() below -- same idiom as processXiMixedEventWithTagging above.
  void processOmegaMixedEventWithTagging(FilteredFemtoCollisionsWithTags const& cols, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoOmegas const& /*omegas*/)
  {
    o2::framework::Partition<FilteredFemtoCollisionsWithTags> taggedCollisions = ncheckbit(o2::aod::femtocollisions::collisionTag, confTaggingOmega.internalTagMask);
    taggedCollisions.bindTable(cols);
    pairTrackOmegaBuilder.processMixedEvent<modes::Mode::kMe_Reco>(taggedCollisions, tracks, daughters, trackPartition, omegaPartition, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackCascade, processOmegaMixedEventWithTagging, "Enable processing mixed event processing for tracks and omegas, pre-filtered using the collision tagger", false);

  void processOmegaMixedEvent(FilteredFemtoCollisions const& cols, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoOmegas const& /*omegas*/)
  {
    pairTrackOmegaBuilder.processMixedEvent<modes::Mode::kMe_Reco>(cols, tracks, daughters, trackPartition, omegaPartition, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackCascade, processOmegaMixedEvent, "Enable processing mixed event processing for tracks and omegas", false);

  void processOmegaMixedEventMc(FilteredFemtoCollisionsWithLabel const& cols, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoDaughtersWithLabel const& daughters, FemtoOmegasWithLabel const& /*omegas*/, FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairTrackOmegaBuilder.processMixedEvent<modes::Mode::kMe_Reco_Mc_FitVars>(cols, mcCols, tracks, daughters, trackWithLabelPartition, omegaWithLabelPartition, mcParticles, mcMothers, mcPartonicMothers, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackCascade, processOmegaMixedEventMc, "Enable processing mixed event processing for tracks and omegas with mc information", false);

  void processOmegaSameEventWithFitVars(FilteredFemtoCollision const& col, FemtoTracksWithFitVars const& tracks, FemtoDaughters const& daughters, FemtoOmegasWithFitVars const& omegas)
  {
    pairTrackOmegaBuilder.processSameEvent<modes::Mode::kSe_Reco_FitVars>(col, tracks, daughters, trackWithFitVarsPartition, omegas, omegaWithFitVarsPartition, cache);
  }
  PROCESS_SWITCH(FemtoPairTrackCascade, processOmegaSameEventWithFitVars, "Enable processing same event processing for tracks and omegas, carrying through FitVars tables", false);

  void processOmegaMixedEventWithFitVars(FilteredFemtoCollisions const& cols, FemtoTracksWithFitVars const& tracks, FemtoDaughters const& daughters, FemtoOmegasWithFitVars const& /*omegas*/)
  {
    pairTrackOmegaBuilder.processMixedEvent<modes::Mode::kMe_Reco_FitVars>(cols, tracks, daughters, trackWithFitVarsPartition, omegaWithFitVarsPartition, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackCascade, processOmegaMixedEventWithFitVars, "Enable processing mixed event processing for tracks and omegas, carrying through FitVars tables", false);

  // Same tagging filter as processOmegaMixedEventWithTagging above, on a collision table that
  // also carries FColLabels, and the MC-aware processMixedEvent overload (same as processOmegaMixedEventMc).
  void processOmegaMixedEventMcWithTagging(FilteredFemtoCollisionsWithLabelAndTags const& cols, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoDaughtersWithLabel const& daughters, FemtoOmegasWithLabel const& /*omegas*/, FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    o2::framework::Partition<FilteredFemtoCollisionsWithLabelAndTags> taggedCollisions = ncheckbit(o2::aod::femtocollisions::collisionTag, confTaggingOmega.internalTagMask);
    taggedCollisions.bindTable(cols);
    taggedCollisions.bindExternalIndices(&mcCols); // filtered copy loses the FMcCols binding that fMcCol_as() needs
    pairTrackOmegaBuilder.processMixedEvent<modes::Mode::kMe_Reco_Mc_FitVars>(taggedCollisions, mcCols, tracks, daughters, trackWithLabelPartition, omegaWithLabelPartition, mcParticles, mcMothers, mcPartonicMothers, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackCascade, processOmegaMixedEventMcWithTagging, "Enable processing mixed event processing for tracks and omegas, pre-filtered using the collision tagger, with mc information", false);
};

o2::framework::WorkflowSpec defineDataProcessing(o2::framework::ConfigContext const& context)
{
  o2::framework::WorkflowSpec workflow{
    adaptAnalysisTask<FemtoPairTrackCascade>(context),
  };
  return workflow;
}
