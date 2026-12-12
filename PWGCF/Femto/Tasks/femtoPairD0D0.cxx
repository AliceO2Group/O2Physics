// Copyright 2019-2026 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

/// \file femtoPairD0D0.cxx
/// \brief Tasks that computes correlation between two D0 mesons
/// \author Igor Ptak, WUT, igor.tomasz.ptak@cern.ch

#include "PWGCF/Femto/Core/charmHadronBuilder.h"
#include "PWGCF/Femto/Core/charmHadronHistManager.h"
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
#include "PWGCF/Femto/Core/trackHistManager.h"
#include "PWGCF/Femto/DataModel/FemtoTables.h"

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

#include <map>
#include <vector>

using namespace o2::analysis::femto;

// Each pair slot (1 and 2) has its own selection, cleaner, binning and partition.
// The sign of the selection picks the decay hypothesis:
//   d0-d0       : D0Selection1.sign = +1, D0Selection2.sign = +1, Mixing.sameSpecies = true
//   d0bar-d0bar : D0Selection1.sign = -1, D0Selection2.sign = -1, Mixing.sameSpecies = true
//   d0-d0bar    : D0Selection1.sign = +1, D0Selection2.sign = -1, Mixing.sameSpecies = false
struct FemtoPairD0D0 {

  // setup tables
  using FemtoCollisions = o2::soa::Join<o2::aod::FCols, o2::aod::FColMasks>;
  using FilteredFemtoCollisions = o2::soa::Filtered<FemtoCollisions>;
  using FilteredFemtoCollision = FilteredFemtoCollisions::iterator;

  using FemtoCollisionsWithLabel = o2::soa::Join<FemtoCollisions, o2::aod::FColLabels>;
  using FilteredFemtoCollisionsWithLabel = o2::soa::Filtered<FemtoCollisionsWithLabel>;
  using FilteredFemtoCollisionWithLabel = FilteredFemtoCollisionsWithLabel::iterator;

  using FemtoTracks = o2::aod::FTracks;

  using FemtoDaughters = o2::aod::FDaughters;

  using FemtoDaughtersWithLabel = o2::soa::Join<FemtoDaughters, o2::aod::FDaughterLabels>;
  using FemtoD0s = o2::soa::Join<o2::aod::FD0s, o2::aod::FD0Masks, o2::aod::FD0Decays>;

  using FemtoTracksWithLabel = o2::soa::Join<FemtoTracks, o2::aod::FTrackLabels>;
  using FemtoD0sWithLabel = o2::soa::Join<FemtoD0s, o2::aod::FD0Labels>;

  using FemtoMcParticlesWithLabel = o2::soa::Join<o2::aod::FMcParticles, o2::aod::FMcMotherLabels>;

  // opt-in: carries FColTags, only needed by processMixedEventWithTagging.
  using FemtoCollisionsWithTags = o2::soa::Join<FemtoCollisions, o2::aod::FColTags>;
  using FilteredFemtoCollisionsWithTags = o2::soa::Filtered<FemtoCollisionsWithTags>;

  o2::framework::SliceCache cache;

  // setup collisions
  collisionbuilder::ConfCollisionSelection collisionSelection;
  o2::framework::expressions::Filter collisionFilter = MAKE_COLLISION_FILTER(collisionSelection);
  colhistmanager::ConfCollisionBinning confCollisionBinning;

  // opt-in, only needed by processMixedEventWithTagging below.
  collisiontagger::ConfTagging<collisiontagger::role::D0D0Pair> confTaggingD0D0;

  // setup for daughters
  // separate binning per d0 slot, so that both hypotheses can be binned independently
  daughterhistmanager::ConfD01PosDauBinning confD01PosDauBinning;
  daughterhistmanager::ConfD01NegDauBinning confD01NegDauBinning;
  daughterhistmanager::ConfD02PosDauBinning confD02PosDauBinning;
  daughterhistmanager::ConfD02NegDauBinning confD02NegDauBinning;

  // setup d0s
  charmhadronbuilder::ConfD0Selection1 confD0Selection1;
  charmhadronbuilder::ConfD0Selection2 confD0Selection2;
  particlecleaner::ConfD0Cleaner1 confD0Cleaner1;
  particlecleaner::ConfD0Cleaner2 confD0Cleaner2;
  charmhadronhistmanager::ConfD0Binning1 confD0Binning1;
  charmhadronhistmanager::ConfD0Binning2 confD0Binning2;

  o2::framework::Partition<FemtoD0s> d0Partition1 = MAKE_D0_PARTITION(confD0Selection1);
  o2::framework::Partition<FemtoD0s> d0Partition2 = MAKE_D0_PARTITION(confD0Selection2);
  o2::framework::Preslice<FemtoD0s> perColD0s = o2::aod::femtobase::stored::fColId;

  o2::framework::Partition<FemtoD0sWithLabel> d0WithLabelPartition1 = MAKE_D0_PARTITION(confD0Selection1);
  o2::framework::Partition<FemtoD0sWithLabel> d0WithLabelPartition2 = MAKE_D0_PARTITION(confD0Selection2);
  o2::framework::Preslice<FemtoD0sWithLabel> perColD0sWithLabel = o2::aod::femtobase::stored::fColId;

  // setup pairs
  pairhistmanager::ConfPairBinning confPairBinning;
  pairhistmanager::ConfPairCuts confPairCuts;
  paircleaner::ConfPairCleanerBinning confPairCleaner;

  pairbuilder::PairD0D0Builder<
    charmhadronhistmanager::PrefixD01Se,
    trackhistmanager::PrefixD01PosDaughterSe,
    trackhistmanager::PrefixD01NegDaughterSe,
    charmhadronhistmanager::PrefixD02Se,
    trackhistmanager::PrefixD02PosDaughterSe,
    trackhistmanager::PrefixD02NegDaughterSe,
    charmhadronhistmanager::PrefixD01Me,
    trackhistmanager::PrefixD01PosDaughterMe,
    trackhistmanager::PrefixD01NegDaughterMe,
    charmhadronhistmanager::PrefixD02Me,
    trackhistmanager::PrefixD02PosDaughterMe,
    trackhistmanager::PrefixD02NegDaughterMe,
    pairhistmanager::PrefixD0D0Se,
    pairhistmanager::PrefixD0D0Me,
    closepairrejection::PrefixD0D0PosSe,
    closepairrejection::PrefixD0D0NegSe,
    closepairrejection::PrefixD0D0PosMe,
    closepairrejection::PrefixD0D0NegMe,
    modes::CharmHadron::kD0,
    modes::CharmHadron::kD0>
    pairD0D0Builder;

  // setup mixing
  std::vector<double> defaultVtxBins{10, -10, 10};
  std::vector<double> defaultMultBins{50, 0, 200};
  std::vector<double> defaultCentBins{10, 0, 100};
  o2::framework::ColumnBinningPolicy<o2::aod::femtocollisions::PosZ, o2::aod::femtocollisions::Mult> mixBinsVtxMult{{defaultVtxBins, defaultMultBins}};
  o2::framework::ColumnBinningPolicy<o2::aod::femtocollisions::PosZ, o2::aod::femtocollisions::Cent> mixBinsVtxCent{{defaultVtxBins, defaultCentBins}};
  o2::framework::ColumnBinningPolicy<o2::aod::femtocollisions::PosZ, o2::aod::femtocollisions::Mult, o2::aod::femtocollisions::Cent> mixBinsVtxMultCent{{defaultVtxBins, defaultMultBins, defaultCentBins}};
  pairhistmanager::ConfMixing confMixing;

  o2::framework::HistogramRegistry hRegistry{"FemtoD0D0", {}, o2::framework::OutputObjHandlingPolicy::AnalysisObject};

  // setup cpr
  closepairrejection::ConfCprD0DaugherD0DaughterPos confCprPos;
  closepairrejection::ConfCprD0DaugherD0DaughterNeg confCprNeg;

  void init(o2::framework::InitContext& context)
  {
    bool processData = doprocessSameEvent || doprocessMixedEvent || doprocessMixedEventWithTagging;
    bool processMc = doprocessSameEventMc || doprocessMixedEventMc;

    if (processData && processMc) {
      LOG(fatal) << "Both data and mc processing is enabled. Breaking...";
    }
    if (!processData && !processMc) {
      LOG(fatal) << "Neither data nor mc processing is enabled. Breaking...";
    }

    if (doprocessMixedEventWithTagging) {
      auto const& workflows = context.services().get<o2::framework::RunningWorkflowInfo const>();
      auto const& ownDevice = context.services().get<o2::framework::DeviceSpec const>();
      auto roles = collisiontagger::discoverTaggedRoles(workflows);
      int bit = collisiontagger::findOwnBit(roles, ownDevice.name, confTaggingD0D0.Role);
      if (bit < 0) {
        LOG(fatal) << "processMixedEventWithTagging is enabled, but no femto-collision-tagger device "
                   << "(with processD0D0 enabled) tagging this device (" << ownDevice.name << ") was found in this workflow.";
      }
      confTaggingD0D0.internalTagMask.value = static_cast<datatypes::CollisionTagType>(1) << bit;
      LOG(info) << "Collision tagger bit for " << ownDevice.name << " (D0D0): " << bit;
    }

    // setup columnpolicy for binning
    // default values are used during instantiation, so we need to explicity update them here
    mixBinsVtxMult = {{confMixing.vtxBins.value, confMixing.multBins.value}};
    mixBinsVtxCent = {{confMixing.vtxBins.value, confMixing.centBins.value}};
    mixBinsVtxMultCent = {{confMixing.vtxBins.value, confMixing.multBins.value, confMixing.centBins.value}};

    // setup histograms
    std::map<colhistmanager::ColHist, std::vector<o2::framework::AxisSpec>> colHistSpec;
    std::map<daughterhistmanager::DaughterHist, std::vector<o2::framework::AxisSpec>> posDauSpec1;
    std::map<daughterhistmanager::DaughterHist, std::vector<o2::framework::AxisSpec>> negDauSpec1;
    std::map<daughterhistmanager::DaughterHist, std::vector<o2::framework::AxisSpec>> posDauSpec2;
    std::map<daughterhistmanager::DaughterHist, std::vector<o2::framework::AxisSpec>> negDauSpec2;
    std::map<charmhadronhistmanager::CharmHadronHist, std::vector<o2::framework::AxisSpec>> d0HistSpec1;
    std::map<charmhadronhistmanager::CharmHadronHist, std::vector<o2::framework::AxisSpec>> d0HistSpec2;
    std::map<pairhistmanager::PairHist, std::vector<o2::framework::AxisSpec>> pairD0D0HistSpec;
    std::map<closepairrejection::CprHist, std::vector<o2::framework::AxisSpec>> cprHistSpecPos = closepairrejection::makeCprHistSpecMap(confCprPos);
    std::map<closepairrejection::CprHist, std::vector<o2::framework::AxisSpec>> cprHistSpecNeg = closepairrejection::makeCprHistSpecMap(confCprNeg);
    std::map<paircleaner::PairCleanerHist, std::vector<o2::framework::AxisSpec>> pairCleanerHistSpec = paircleaner::makePairCleanerHistSpecMap(confPairCleaner);

    if (processData) {
      colHistSpec = colhistmanager::makeColHistSpecMap(confCollisionBinning);
      posDauSpec1 = daughterhistmanager::makeDaughterHistSpecMap(confD01PosDauBinning);
      negDauSpec1 = daughterhistmanager::makeDaughterHistSpecMap(confD01NegDauBinning);
      posDauSpec2 = daughterhistmanager::makeDaughterHistSpecMap(confD02PosDauBinning);
      negDauSpec2 = daughterhistmanager::makeDaughterHistSpecMap(confD02NegDauBinning);
      d0HistSpec1 = charmhadronhistmanager::makeCharmHadronHistSpecMap(confD0Binning1);
      d0HistSpec2 = charmhadronhistmanager::makeCharmHadronHistSpecMap(confD0Binning2);
      pairD0D0HistSpec = pairhistmanager::makePairHistSpecMap(confPairBinning, confMixing);
      pairD0D0Builder.init<modes::Mode::kSe_Reco, modes::Mode::kMe_Reco>(&hRegistry, confCollisionBinning, confD0Selection1, confD0Selection2, confD0Cleaner1, confD0Cleaner2, confCprPos, confCprNeg, confMixing, confPairBinning, confPairCuts, colHistSpec, d0HistSpec1, d0HistSpec2, posDauSpec1, negDauSpec1, posDauSpec2, negDauSpec2, pairD0D0HistSpec, cprHistSpecPos, cprHistSpecNeg, pairCleanerHistSpec);
    } else {
      colHistSpec = colhistmanager::makeColMcHistSpecMap(confCollisionBinning);
      posDauSpec1 = daughterhistmanager::makeDaughterHistSpecMap(confD01PosDauBinning);
      negDauSpec1 = daughterhistmanager::makeDaughterHistSpecMap(confD01NegDauBinning);
      posDauSpec2 = daughterhistmanager::makeDaughterHistSpecMap(confD02PosDauBinning);
      negDauSpec2 = daughterhistmanager::makeDaughterHistSpecMap(confD02NegDauBinning);
      d0HistSpec1 = charmhadronhistmanager::makeCharmHadronMcHistSpecMap(confD0Binning1);
      d0HistSpec2 = charmhadronhistmanager::makeCharmHadronMcHistSpecMap(confD0Binning2);
      pairD0D0HistSpec = pairhistmanager::makePairMcHistSpecMap(confPairBinning, confMixing);
      pairD0D0Builder.init<modes::Mode::kSe_Reco_Mc, modes::Mode::kMe_Reco_Mc>(&hRegistry, confCollisionBinning, confD0Selection1, confD0Selection2, confD0Cleaner1, confD0Cleaner2, confCprPos, confCprNeg, confMixing, confPairBinning, confPairCuts, colHistSpec, d0HistSpec1, d0HistSpec2, posDauSpec1, negDauSpec1, posDauSpec2, negDauSpec2, pairD0D0HistSpec, cprHistSpecPos, cprHistSpecNeg, pairCleanerHistSpec);
    }
    hRegistry.print();
  }

  void processSameEvent(FilteredFemtoCollision const& col, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoD0s const& d0s)
  {
    pairD0D0Builder.processSameEvent<modes::Mode::kSe_Reco>(col, tracks, daughters, d0s, d0Partition1, d0Partition2, cache);
  }
  PROCESS_SWITCH(FemtoPairD0D0, processSameEvent, "Enable processing same event processing for d0-d0", true);

  void processSameEventMc(FilteredFemtoCollisionWithLabel const& col, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoDaughtersWithLabel const& daughters, FemtoD0sWithLabel const& d0s, FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairD0D0Builder.processSameEvent<modes::Mode::kSe_Reco_Mc>(col, mcCols, tracks, daughters, d0s, d0WithLabelPartition1, d0WithLabelPartition2, mcParticles, mcMothers, mcPartonicMothers, cache);
  }
  PROCESS_SWITCH(FemtoPairD0D0, processSameEventMc, "Enable processing same event processing for d0-d0 with mc information", false);

  // Opt-in counterpart of processMixedEvent() below -- same "Partition declared and bound inside
  // process()" idiom as femtoPairTrackTrack.cxx's processMixedEventWithTagging.
  void processMixedEventWithTagging(FilteredFemtoCollisionsWithTags const& cols, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoD0s const& /*d0s*/)
  {
    o2::framework::Partition<FilteredFemtoCollisionsWithTags> taggedCollisions = ncheckbit(o2::aod::femtocollisions::collisionTag, confTaggingD0D0.internalTagMask);
    taggedCollisions.bindTable(cols);
    pairD0D0Builder.processMixedEvent<modes::Mode::kMe_Reco>(taggedCollisions, tracks, daughters, d0Partition1, d0Partition2, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairD0D0, processMixedEventWithTagging, "Enable processing mixed event processing for d0-d0, pre-filtered using the collision tagger", false);

  void processMixedEvent(FilteredFemtoCollisions const& cols, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoD0s const& /*d0s*/)
  {
    pairD0D0Builder.processMixedEvent<modes::Mode::kMe_Reco>(cols, tracks, daughters, d0Partition1, d0Partition2, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairD0D0, processMixedEvent, "Enable processing mixed event processing for d0-d0", true);

  void processMixedEventMc(FilteredFemtoCollisionsWithLabel const& cols, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoDaughtersWithLabel const& daughters, FemtoD0sWithLabel const& /*d0s*/, FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairD0D0Builder.processMixedEvent<modes::Mode::kMe_Reco_Mc>(cols, mcCols, tracks, daughters, d0WithLabelPartition1, d0WithLabelPartition2, mcParticles, mcMothers, mcPartonicMothers, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairD0D0, processMixedEventMc, "Enable processing mixed event processing for d0-d0 with mc information", false);
};

o2::framework::WorkflowSpec defineDataProcessing(o2::framework::ConfigContext const& context)
{
  o2::framework::WorkflowSpec workflow{
    adaptAnalysisTask<FemtoPairD0D0>(context),
  };
  return workflow;
}
