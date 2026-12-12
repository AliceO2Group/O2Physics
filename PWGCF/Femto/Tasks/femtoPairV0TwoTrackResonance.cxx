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

/// \file femtoPairV0TwoTrackResonance.cxx
/// \brief Tasks that computes correlation between v0s and resonances decaying into two tracks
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
#include "PWGCF/Femto/Core/trackHistManager.h"
#include "PWGCF/Femto/Core/twoTrackResonanceBuilder.h"
#include "PWGCF/Femto/Core/twoTrackResonanceHistManager.h"
#include "PWGCF/Femto/Core/v0Builder.h"
#include "PWGCF/Femto/Core/v0HistManager.h"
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

struct FemtoPairV0TwoTrackResonance {

  // setup tables
  using Collisions = o2::soa::Join<o2::aod::FCols, o2::aod::FColMasks>;
  using Collision = Collisions::iterator;

  using FilteredCollisions = o2::soa::Filtered<Collisions>;
  using FilteredCollision = FilteredCollisions::iterator;

  using FemtoTracks = o2::soa::Join<o2::aod::FTracks, o2::aod::FTrackMasks>;

  using FemtoLambdas = o2::soa::Join<o2::aod::FLambdas, o2::aod::FLambdaMasks, o2::aod::FLambdaDecays>;
  using FemtoDaughters = o2::aod::FDaughters;
  using FemtoK0shorts = o2::soa::Join<o2::aod::FK0shorts, o2::aod::FK0shortMasks, o2::aod::FK0shortDecays>;

  using FemtoPhis = o2::soa::Join<o2::aod::FPhis, o2::aod::FPhiMasks>;
  using FemtoKstar0s = o2::soa::Join<o2::aod::FKstar0s, o2::aod::FKstar0Masks>;
  using FemtoRho0s = o2::soa::Join<o2::aod::FRho0s, o2::aod::FRho0Masks>;

  // mc
  using CollisionsWithLabel = o2::soa::Join<Collisions, o2::aod::FColLabels>;
  using FilteredCollisionsWithLabel = o2::soa::Filtered<CollisionsWithLabel>;
  using FilteredCollisionWithLabel = FilteredCollisionsWithLabel::iterator;
  using FemtoTracksWithLabel = o2::soa::Join<FemtoTracks, o2::aod::FTrackLabels>;
  using FemtoDaughtersWithLabel = o2::soa::Join<FemtoDaughters, o2::aod::FDaughterLabels>;
  using FemtoLambdasWithLabel = o2::soa::Join<FemtoLambdas, o2::aod::FLambdaLabels>;
  using FemtoK0shortsWithLabel = o2::soa::Join<FemtoK0shorts, o2::aod::FK0shortLabels>;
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

  // opt-in, only needed by the processXxxMixedEventWithTagging functions below -- six separate
  // instances since all six v0-resonance combinations are mutually exclusive on one instance, but
  // tagged independently (see init()).
  collisiontagger::ConfTagging<collisiontagger::role::LambdaPhiPair> confTaggingLambdaPhi;
  collisiontagger::ConfTagging<collisiontagger::role::LambdaKstar0Pair> confTaggingLambdaKstar0;
  collisiontagger::ConfTagging<collisiontagger::role::LambdaRho0Pair> confTaggingLambdaRho0;
  collisiontagger::ConfTagging<collisiontagger::role::K0shortPhiPair> confTaggingK0shortPhi;
  collisiontagger::ConfTagging<collisiontagger::role::K0shortKstar0Pair> confTaggingK0shortKstar0;
  collisiontagger::ConfTagging<collisiontagger::role::K0shortRho0Pair> confTaggingK0shortRho0;

  // setup for daughters for v0s
  daughterhistmanager::ConfV01PosDauBinning confV0PosDauBinning;
  daughterhistmanager::ConfV01NegDauBinning confV0NegDauBinning;

  // setup lambdas
  v0builder::ConfLambdaSelection1 lambdaSelection;
  v0histmanager::ConfLambdaBinning1 confLambdaBinning;
  particlecleaner::ConfLambdaCleaner1 confLambdaCleaner;

  o2::framework::Partition<FemtoLambdas> lambdaPartition = MAKE_LAMBDA_PARTITION(lambdaSelection);
  o2::framework::Partition<FemtoLambdasWithLabel> lambdaWithLabelPartition = MAKE_LAMBDA_PARTITION(lambdaSelection);
  o2::framework::Preslice<FemtoLambdas> perColLambdas = o2::aod::femtobase::stored::fColId;

  // setup k0shorts
  v0builder::ConfK0shortSelection1 k0shortSelection;
  v0histmanager::ConfK0shortBinning1 confK0shortBinning;
  particlecleaner::ConfK0shortCleaner1 confK0shortCleaner;

  o2::framework::Partition<FemtoK0shorts> k0shortPartition = MAKE_K0SHORT_PARTITION(k0shortSelection);
  o2::framework::Partition<FemtoK0shortsWithLabel> k0shortWithLabelPartition = MAKE_K0SHORT_PARTITION(k0shortSelection);
  o2::framework::Preslice<FemtoK0shorts> perColK0shorts = o2::aod::femtobase::stored::fColId;

  particlecleaner::ConfTwoTrackResonanceCleaner1 confResonanceCleaner;

  // setup for daughters for resonances
  trackhistmanager::ConfResonancePosDauBinning confResoPosDauBinning;
  trackhistmanager::ConfResonanceNegDauBinning confResoNegDauBinning;

  // setup phis
  twotrackresonancebuilder::ConfPhiSelection phiSelection;
  twotrackresonancehistmanager::ConfPhiBinning confPhiBinning;
  o2::framework::Partition<FemtoPhis> phiPartition = MAKE_RESONANCE_0_PARTITON(phiSelection);
  o2::framework::Partition<FemtoPhisWithLabel> phiWithLabelPartition = MAKE_RESONANCE_0_PARTITON(phiSelection);
  o2::framework::Preslice<FemtoPhis> perColPhis = o2::aod::femtobase::stored::fColId;

  // setup kstar0
  twotrackresonancebuilder::ConfKstar0Selection kstar0Selection;
  twotrackresonancehistmanager::ConfKstar0Binning confKstar0Binning;
  o2::framework::Partition<FemtoKstar0s> kstar0Partition = MAKE_RESONANCE_1_PARTITON(kstar0Selection);
  o2::framework::Partition<FemtoKstar0sWithLabel> kstar0WithLabelPartition = MAKE_RESONANCE_1_PARTITON(kstar0Selection);
  o2::framework::Preslice<FemtoKstar0s> perColKstar0s = o2::aod::femtobase::stored::fColId;

  // setup rho0s
  twotrackresonancebuilder::ConfRho0Selection rho0Selection;
  twotrackresonancehistmanager::ConfRho0Binning confRho0Binning;
  o2::framework::Partition<FemtoRho0s> rho0Partition = MAKE_RESONANCE_0_PARTITON(rho0Selection);
  o2::framework::Partition<FemtoRho0sWithLabel> rho0WithLabelPartition = MAKE_RESONANCE_0_PARTITON(rho0Selection);
  o2::framework::Preslice<FemtoRho0s> perColRho0s = o2::aod::femtobase::stored::fColId;

  // setup pairs
  pairhistmanager::ConfPairBinning confPairBinning;
  pairhistmanager::ConfPairCuts confPairCuts;
  paircleaner::ConfPairCleanerBinning confPairCleaner;

  // setup for lambda-phi pairs
  pairbuilder::PairV0TwoTrackResonanceBuilder<
    v0histmanager::PrefixLambda1Se,
    trackhistmanager::PrefixV01PosDaughterSe,
    trackhistmanager::PrefixV01NegDaughterSe,
    twotrackresonancehistmanager::PrefixPhiSe,
    trackhistmanager::PrefixResonancePosDaughterSe,
    trackhistmanager::PrefixResonanceNegDaughterSe,
    v0histmanager::PrefixLambda1Me,
    trackhistmanager::PrefixV01PosDaughterMe,
    trackhistmanager::PrefixV01NegDaughterMe,
    twotrackresonancehistmanager::PrefixPhiMe,
    trackhistmanager::PrefixResonancePosDaughterMe,
    trackhistmanager::PrefixResonanceNegDaughterMe,
    pairhistmanager::PrefixV0ResonanceSe,
    pairhistmanager::PrefixV0ResonanceMe,
    closepairrejection::PrefixV0TwoTrackResonancePosSe,
    closepairrejection::PrefixV0TwoTrackResonanceNegSe,
    closepairrejection::PrefixV0TwoTrackResonancePosMe,
    closepairrejection::PrefixV0TwoTrackResonanceNegMe,
    modes::V0::kLambda,
    modes::TwoTrackResonance::kPhi>
    pairLambdaPhiBuilder;

  // setup for lambda-kstar0 pairs
  pairbuilder::PairV0TwoTrackResonanceBuilder<
    v0histmanager::PrefixLambda1Se,
    trackhistmanager::PrefixV01PosDaughterSe,
    trackhistmanager::PrefixV01NegDaughterSe,
    twotrackresonancehistmanager::PrefixKstarSe,
    trackhistmanager::PrefixResonancePosDaughterSe,
    trackhistmanager::PrefixResonanceNegDaughterSe,
    v0histmanager::PrefixLambda1Me,
    trackhistmanager::PrefixV01PosDaughterMe,
    trackhistmanager::PrefixV01NegDaughterMe,
    twotrackresonancehistmanager::PrefixKstarMe,
    trackhistmanager::PrefixResonancePosDaughterMe,
    trackhistmanager::PrefixResonanceNegDaughterMe,
    pairhistmanager::PrefixV0ResonanceSe,
    pairhistmanager::PrefixV0ResonanceMe,
    closepairrejection::PrefixV0TwoTrackResonancePosSe,
    closepairrejection::PrefixV0TwoTrackResonanceNegSe,
    closepairrejection::PrefixV0TwoTrackResonancePosMe,
    closepairrejection::PrefixV0TwoTrackResonanceNegMe,
    modes::V0::kLambda,
    modes::TwoTrackResonance::kKstar0>
    pairLambdaKstar0Builder;

  // setup for lambda-rho0 pairs
  pairbuilder::PairV0TwoTrackResonanceBuilder<
    v0histmanager::PrefixLambda1Se,
    trackhistmanager::PrefixV01PosDaughterSe,
    trackhistmanager::PrefixV01NegDaughterSe,
    twotrackresonancehistmanager::PrefixRhoSe,
    trackhistmanager::PrefixResonancePosDaughterSe,
    trackhistmanager::PrefixResonanceNegDaughterSe,
    v0histmanager::PrefixLambda1Me,
    trackhistmanager::PrefixV01PosDaughterMe,
    trackhistmanager::PrefixV01NegDaughterMe,
    twotrackresonancehistmanager::PrefixRhoMe,
    trackhistmanager::PrefixResonancePosDaughterMe,
    trackhistmanager::PrefixResonanceNegDaughterMe,
    pairhistmanager::PrefixV0ResonanceSe,
    pairhistmanager::PrefixV0ResonanceMe,
    closepairrejection::PrefixV0TwoTrackResonancePosSe,
    closepairrejection::PrefixV0TwoTrackResonanceNegSe,
    closepairrejection::PrefixV0TwoTrackResonancePosMe,
    closepairrejection::PrefixV0TwoTrackResonanceNegMe,
    modes::V0::kLambda,
    modes::TwoTrackResonance::kRho0>
    pairLambdaRho0Builder;

  // setup for k0short-phi pairs
  pairbuilder::PairV0TwoTrackResonanceBuilder<
    v0histmanager::PrefixK0short1Se,
    trackhistmanager::PrefixV01PosDaughterSe,
    trackhistmanager::PrefixV01NegDaughterSe,
    twotrackresonancehistmanager::PrefixPhiSe,
    trackhistmanager::PrefixResonancePosDaughterSe,
    trackhistmanager::PrefixResonanceNegDaughterSe,
    v0histmanager::PrefixK0short1Me,
    trackhistmanager::PrefixV01PosDaughterMe,
    trackhistmanager::PrefixV01NegDaughterMe,
    twotrackresonancehistmanager::PrefixPhiMe,
    trackhistmanager::PrefixResonancePosDaughterMe,
    trackhistmanager::PrefixResonanceNegDaughterMe,
    pairhistmanager::PrefixV0ResonanceSe,
    pairhistmanager::PrefixV0ResonanceMe,
    closepairrejection::PrefixV0TwoTrackResonancePosSe,
    closepairrejection::PrefixV0TwoTrackResonanceNegSe,
    closepairrejection::PrefixV0TwoTrackResonancePosMe,
    closepairrejection::PrefixV0TwoTrackResonanceNegMe,
    modes::V0::kK0short,
    modes::TwoTrackResonance::kPhi>
    pairK0shortPhiBuilder;

  // setup for k0short-kstar0 pairs
  pairbuilder::PairV0TwoTrackResonanceBuilder<
    v0histmanager::PrefixK0short1Se,
    trackhistmanager::PrefixV01PosDaughterSe,
    trackhistmanager::PrefixV01NegDaughterSe,
    twotrackresonancehistmanager::PrefixKstarSe,
    trackhistmanager::PrefixResonancePosDaughterSe,
    trackhistmanager::PrefixResonanceNegDaughterSe,
    v0histmanager::PrefixK0short1Me,
    trackhistmanager::PrefixV01PosDaughterMe,
    trackhistmanager::PrefixV01NegDaughterMe,
    twotrackresonancehistmanager::PrefixKstarMe,
    trackhistmanager::PrefixResonancePosDaughterMe,
    trackhistmanager::PrefixResonanceNegDaughterMe,
    pairhistmanager::PrefixV0ResonanceSe,
    pairhistmanager::PrefixV0ResonanceMe,
    closepairrejection::PrefixV0TwoTrackResonancePosSe,
    closepairrejection::PrefixV0TwoTrackResonanceNegSe,
    closepairrejection::PrefixV0TwoTrackResonancePosMe,
    closepairrejection::PrefixV0TwoTrackResonanceNegMe,
    modes::V0::kK0short,
    modes::TwoTrackResonance::kKstar0>
    pairK0shortKstar0Builder;

  // setup for k0short-rho0 pairs
  pairbuilder::PairV0TwoTrackResonanceBuilder<
    v0histmanager::PrefixK0short1Se,
    trackhistmanager::PrefixV01PosDaughterSe,
    trackhistmanager::PrefixV01NegDaughterSe,
    twotrackresonancehistmanager::PrefixRhoSe,
    trackhistmanager::PrefixResonancePosDaughterSe,
    trackhistmanager::PrefixResonanceNegDaughterSe,
    v0histmanager::PrefixK0short1Me,
    trackhistmanager::PrefixV01PosDaughterMe,
    trackhistmanager::PrefixV01NegDaughterMe,
    twotrackresonancehistmanager::PrefixRhoMe,
    trackhistmanager::PrefixResonancePosDaughterMe,
    trackhistmanager::PrefixResonanceNegDaughterMe,
    pairhistmanager::PrefixV0ResonanceSe,
    pairhistmanager::PrefixV0ResonanceMe,
    closepairrejection::PrefixV0TwoTrackResonancePosSe,
    closepairrejection::PrefixV0TwoTrackResonanceNegSe,
    closepairrejection::PrefixV0TwoTrackResonancePosMe,
    closepairrejection::PrefixV0TwoTrackResonanceNegMe,
    modes::V0::kK0short,
    modes::TwoTrackResonance::kRho0>
    pairK0shortRho0Builder;

  // setup mixing
  std::vector<double> defaultVtxBins{10, -10, 10};
  std::vector<double> defaultMultBins{50, 0, 200};
  std::vector<double> defaultCentBins{10, 0, 100};
  o2::framework::ColumnBinningPolicy<o2::aod::femtocollisions::PosZ, o2::aod::femtocollisions::Mult> mixBinsVtxMult{{defaultVtxBins, defaultMultBins}};
  o2::framework::ColumnBinningPolicy<o2::aod::femtocollisions::PosZ, o2::aod::femtocollisions::Cent> mixBinsVtxCent{{defaultVtxBins, defaultCentBins}};
  o2::framework::ColumnBinningPolicy<o2::aod::femtocollisions::PosZ, o2::aod::femtocollisions::Mult, o2::aod::femtocollisions::Cent> mixBinsVtxMultCent{{defaultVtxBins, defaultMultBins, defaultCentBins}};

  pairhistmanager::ConfMixing confMixing;

  // setup cpr
  closepairrejection::ConfCprV0DaughterResoDaughterPos confCprPos;
  closepairrejection::ConfCprV0DaughterResoDaughterNeg confCprNeg;

  o2::framework::HistogramRegistry hRegistry{"FemtoV0TwoTrackResonance", {}, o2::framework::OutputObjHandlingPolicy::AnalysisObject};

  void init(o2::framework::InitContext& context)
  {

    // all pair combinations share the same histogram prefixes, so only one combination can be processed per workflow instance
    if (static_cast<int>(doprocessLambdaPhiSameEvent || doprocessLambdaPhiMixedEvent || doprocessLambdaPhiMixedEventWithTagging || doprocessLambdaPhiSameEventMc || doprocessLambdaPhiMixedEventMc) +
          static_cast<int>(doprocessLambdaKstar0SameEvent || doprocessLambdaKstar0MixedEvent || doprocessLambdaKstar0MixedEventWithTagging || doprocessLambdaKstar0SameEventMc || doprocessLambdaKstar0MixedEventMc) +
          static_cast<int>(doprocessLambdaRho0SameEvent || doprocessLambdaRho0MixedEvent || doprocessLambdaRho0MixedEventWithTagging || doprocessLambdaRho0SameEventMc || doprocessLambdaRho0MixedEventMc) +
          static_cast<int>(doprocessK0shortPhiSameEvent || doprocessK0shortPhiMixedEvent || doprocessK0shortPhiMixedEventWithTagging || doprocessK0shortPhiSameEventMc || doprocessK0shortPhiMixedEventMc) +
          static_cast<int>(doprocessK0shortKstar0SameEvent || doprocessK0shortKstar0MixedEvent || doprocessK0shortKstar0MixedEventWithTagging || doprocessK0shortKstar0SameEventMc || doprocessK0shortKstar0MixedEventMc) +
          static_cast<int>(doprocessK0shortRho0SameEvent || doprocessK0shortRho0MixedEvent || doprocessK0shortRho0MixedEventWithTagging || doprocessK0shortRho0SameEventMc || doprocessK0shortRho0MixedEventMc) >
        1) {
      LOG(fatal) << "Can only process one v0-resonance combination (lambda/k0short x phi/kstar0/rho0)";
    }
    const bool processMc = doprocessLambdaPhiSameEventMc || doprocessLambdaPhiMixedEventMc || doprocessLambdaKstar0SameEventMc || doprocessLambdaKstar0MixedEventMc || doprocessLambdaRho0SameEventMc || doprocessLambdaRho0MixedEventMc || doprocessK0shortPhiSameEventMc || doprocessK0shortPhiMixedEventMc || doprocessK0shortKstar0SameEventMc || doprocessK0shortKstar0MixedEventMc || doprocessK0shortRho0SameEventMc || doprocessK0shortRho0MixedEventMc;
    const bool processData = doprocessLambdaPhiSameEvent || doprocessLambdaPhiMixedEvent || doprocessLambdaPhiMixedEventWithTagging || doprocessLambdaKstar0SameEvent || doprocessLambdaKstar0MixedEvent || doprocessLambdaKstar0MixedEventWithTagging || doprocessLambdaRho0SameEvent || doprocessLambdaRho0MixedEvent || doprocessLambdaRho0MixedEventWithTagging || doprocessK0shortPhiSameEvent || doprocessK0shortPhiMixedEvent || doprocessK0shortPhiMixedEventWithTagging || doprocessK0shortKstar0SameEvent || doprocessK0shortKstar0MixedEvent || doprocessK0shortKstar0MixedEventWithTagging || doprocessK0shortRho0SameEvent || doprocessK0shortRho0MixedEvent || doprocessK0shortRho0MixedEventWithTagging;
    if (processMc && processData) {
      LOG(fatal) << "Data and mc processing are mutually exclusive";
    }

    // Each combination discovers its own tag bit independently (see Core/collisionTagger.h).
    if (doprocessLambdaPhiMixedEventWithTagging || doprocessLambdaKstar0MixedEventWithTagging || doprocessLambdaRho0MixedEventWithTagging ||
        doprocessK0shortPhiMixedEventWithTagging || doprocessK0shortKstar0MixedEventWithTagging || doprocessK0shortRho0MixedEventWithTagging) {
      auto const& workflows = context.services().get<o2::framework::RunningWorkflowInfo const>();
      auto const& ownDevice = context.services().get<o2::framework::DeviceSpec const>();
      auto roles = collisiontagger::discoverTaggedRoles(workflows);
      if (doprocessLambdaPhiMixedEventWithTagging) {
        int bit = collisiontagger::findOwnBit(roles, ownDevice.name, confTaggingLambdaPhi.Role);
        if (bit < 0) {
          LOG(fatal) << "processLambdaPhiMixedEventWithTagging is enabled, but no femto-collision-tagger device "
                     << "(with processV0TwoTrackResonance enabled) tagging this device (" << ownDevice.name << ") was found in this workflow.";
        }
        confTaggingLambdaPhi.internalTagMask.value = static_cast<datatypes::CollisionTagType>(1) << bit;
        LOG(info) << "Collision tagger bit for " << ownDevice.name << " (LambdaPhi): " << bit;
      }
      if (doprocessLambdaKstar0MixedEventWithTagging) {
        int bit = collisiontagger::findOwnBit(roles, ownDevice.name, confTaggingLambdaKstar0.Role);
        if (bit < 0) {
          LOG(fatal) << "processLambdaKstar0MixedEventWithTagging is enabled, but no femto-collision-tagger device "
                     << "(with processV0TwoTrackResonance enabled) tagging this device (" << ownDevice.name << ") was found in this workflow.";
        }
        confTaggingLambdaKstar0.internalTagMask.value = static_cast<datatypes::CollisionTagType>(1) << bit;
        LOG(info) << "Collision tagger bit for " << ownDevice.name << " (LambdaKstar0): " << bit;
      }
      if (doprocessLambdaRho0MixedEventWithTagging) {
        int bit = collisiontagger::findOwnBit(roles, ownDevice.name, confTaggingLambdaRho0.Role);
        if (bit < 0) {
          LOG(fatal) << "processLambdaRho0MixedEventWithTagging is enabled, but no femto-collision-tagger device "
                     << "(with processV0TwoTrackResonance enabled) tagging this device (" << ownDevice.name << ") was found in this workflow.";
        }
        confTaggingLambdaRho0.internalTagMask.value = static_cast<datatypes::CollisionTagType>(1) << bit;
        LOG(info) << "Collision tagger bit for " << ownDevice.name << " (LambdaRho0): " << bit;
      }
      if (doprocessK0shortPhiMixedEventWithTagging) {
        int bit = collisiontagger::findOwnBit(roles, ownDevice.name, confTaggingK0shortPhi.Role);
        if (bit < 0) {
          LOG(fatal) << "processK0shortPhiMixedEventWithTagging is enabled, but no femto-collision-tagger device "
                     << "(with processV0TwoTrackResonance enabled) tagging this device (" << ownDevice.name << ") was found in this workflow.";
        }
        confTaggingK0shortPhi.internalTagMask.value = static_cast<datatypes::CollisionTagType>(1) << bit;
        LOG(info) << "Collision tagger bit for " << ownDevice.name << " (K0shortPhi): " << bit;
      }
      if (doprocessK0shortKstar0MixedEventWithTagging) {
        int bit = collisiontagger::findOwnBit(roles, ownDevice.name, confTaggingK0shortKstar0.Role);
        if (bit < 0) {
          LOG(fatal) << "processK0shortKstar0MixedEventWithTagging is enabled, but no femto-collision-tagger device "
                     << "(with processV0TwoTrackResonance enabled) tagging this device (" << ownDevice.name << ") was found in this workflow.";
        }
        confTaggingK0shortKstar0.internalTagMask.value = static_cast<datatypes::CollisionTagType>(1) << bit;
        LOG(info) << "Collision tagger bit for " << ownDevice.name << " (K0shortKstar0): " << bit;
      }
      if (doprocessK0shortRho0MixedEventWithTagging) {
        int bit = collisiontagger::findOwnBit(roles, ownDevice.name, confTaggingK0shortRho0.Role);
        if (bit < 0) {
          LOG(fatal) << "processK0shortRho0MixedEventWithTagging is enabled, but no femto-collision-tagger device "
                     << "(with processV0TwoTrackResonance enabled) tagging this device (" << ownDevice.name << ") was found in this workflow.";
        }
        confTaggingK0shortRho0.internalTagMask.value = static_cast<datatypes::CollisionTagType>(1) << bit;
        LOG(info) << "Collision tagger bit for " << ownDevice.name << " (K0shortRho0): " << bit;
      }
    }

    // setup columnpolicy for binning
    // default values are used during instantiation, so we need to explicity update them here
    mixBinsVtxMult = {{confMixing.vtxBins.value, confMixing.multBins.value}};
    mixBinsVtxCent = {{confMixing.vtxBins.value, confMixing.centBins.value}};
    mixBinsVtxMultCent = {{confMixing.vtxBins.value, confMixing.multBins.value, confMixing.centBins.value}};

    // setup histograms
    auto colHistSpec = processMc ? colhistmanager::makeColMcHistSpecMap(confCollisionBinning) : colhistmanager::makeColHistSpecMap(confCollisionBinning);

    auto v0PosDauSpec = daughterhistmanager::makeDaughterHistSpecMap(confV0PosDauBinning);
    auto v0NegDauSpec = daughterhistmanager::makeDaughterHistSpecMap(confV0NegDauBinning);

    auto resoPosDauSpec = processMc ? trackhistmanager::makeTrackMcHistSpecMap(confResoPosDauBinning) : trackhistmanager::makeTrackHistSpecMap(confResoPosDauBinning);
    auto resoNegDauSpec = processMc ? trackhistmanager::makeTrackMcHistSpecMap(confResoNegDauBinning) : trackhistmanager::makeTrackHistSpecMap(confResoNegDauBinning);

    auto cprHistSpecPos = closepairrejection::makeCprHistSpecMap(confCprPos);
    auto cprHistSpecNeg = closepairrejection::makeCprHistSpecMap(confCprNeg);

    auto pairV0TwoTrackResonanceHistSpec = processMc ? pairhistmanager::makePairMcHistSpecMap(confPairBinning, confMixing) : pairhistmanager::makePairHistSpecMap(confPairBinning, confMixing);

    auto pairCleanerHistSpec = paircleaner::makePairCleanerHistSpecMap(confPairCleaner);

    // setup for lambda-phi
    if (doprocessLambdaPhiSameEvent || doprocessLambdaPhiMixedEvent || doprocessLambdaPhiMixedEventWithTagging || doprocessLambdaPhiSameEventMc || doprocessLambdaPhiMixedEventMc) {
      auto phiHistSpec = twotrackresonancehistmanager::makeTwoTrackResonanceHistSpecMap(confPhiBinning);
      if (processMc) {
        auto lambdaHistSpec = v0histmanager::makeV0McHistSpecMap(confLambdaBinning);
        pairLambdaPhiBuilder.init<modes::Mode::kSe_Reco_Mc, modes::Mode::kMe_Reco_Mc>(&hRegistry, confCollisionBinning, lambdaSelection, confLambdaCleaner, phiSelection, confResonanceCleaner, confCprPos, confCprNeg, confMixing, confPairBinning, confPairCuts, colHistSpec, lambdaHistSpec, v0PosDauSpec, v0NegDauSpec, phiHistSpec, resoPosDauSpec, resoNegDauSpec, pairV0TwoTrackResonanceHistSpec, cprHistSpecPos, cprHistSpecNeg, pairCleanerHistSpec);
      } else {
        auto lambdaHistSpec = v0histmanager::makeV0HistSpecMap(confLambdaBinning);
        pairLambdaPhiBuilder.init<modes::Mode::kSe_Reco, modes::Mode::kMe_Reco>(&hRegistry, confCollisionBinning, lambdaSelection, confLambdaCleaner, phiSelection, confResonanceCleaner, confCprPos, confCprNeg, confMixing, confPairBinning, confPairCuts, colHistSpec, lambdaHistSpec, v0PosDauSpec, v0NegDauSpec, phiHistSpec, resoPosDauSpec, resoNegDauSpec, pairV0TwoTrackResonanceHistSpec, cprHistSpecPos, cprHistSpecNeg, pairCleanerHistSpec);
      }
    }

    // setup for lambda-kstar0
    if (doprocessLambdaKstar0SameEvent || doprocessLambdaKstar0MixedEvent || doprocessLambdaKstar0MixedEventWithTagging || doprocessLambdaKstar0SameEventMc || doprocessLambdaKstar0MixedEventMc) {
      auto kstar0HistSpec = twotrackresonancehistmanager::makeTwoTrackResonanceHistSpecMap(confKstar0Binning);
      if (processMc) {
        auto lambdaHistSpec = v0histmanager::makeV0McHistSpecMap(confLambdaBinning);
        pairLambdaKstar0Builder.init<modes::Mode::kSe_Reco_Mc, modes::Mode::kMe_Reco_Mc>(&hRegistry, confCollisionBinning, lambdaSelection, confLambdaCleaner, kstar0Selection, confResonanceCleaner, confCprPos, confCprNeg, confMixing, confPairBinning, confPairCuts, colHistSpec, lambdaHistSpec, v0PosDauSpec, v0NegDauSpec, kstar0HistSpec, resoPosDauSpec, resoNegDauSpec, pairV0TwoTrackResonanceHistSpec, cprHistSpecPos, cprHistSpecNeg, pairCleanerHistSpec);
      } else {
        auto lambdaHistSpec = v0histmanager::makeV0HistSpecMap(confLambdaBinning);
        pairLambdaKstar0Builder.init<modes::Mode::kSe_Reco, modes::Mode::kMe_Reco>(&hRegistry, confCollisionBinning, lambdaSelection, confLambdaCleaner, kstar0Selection, confResonanceCleaner, confCprPos, confCprNeg, confMixing, confPairBinning, confPairCuts, colHistSpec, lambdaHistSpec, v0PosDauSpec, v0NegDauSpec, kstar0HistSpec, resoPosDauSpec, resoNegDauSpec, pairV0TwoTrackResonanceHistSpec, cprHistSpecPos, cprHistSpecNeg, pairCleanerHistSpec);
      }
    }

    // setup for lambda-rho0
    if (doprocessLambdaRho0SameEvent || doprocessLambdaRho0MixedEvent || doprocessLambdaRho0MixedEventWithTagging || doprocessLambdaRho0SameEventMc || doprocessLambdaRho0MixedEventMc) {
      auto rho0HistSpec = twotrackresonancehistmanager::makeTwoTrackResonanceHistSpecMap(confRho0Binning);
      if (processMc) {
        auto lambdaHistSpec = v0histmanager::makeV0McHistSpecMap(confLambdaBinning);
        pairLambdaRho0Builder.init<modes::Mode::kSe_Reco_Mc, modes::Mode::kMe_Reco_Mc>(&hRegistry, confCollisionBinning, lambdaSelection, confLambdaCleaner, rho0Selection, confResonanceCleaner, confCprPos, confCprNeg, confMixing, confPairBinning, confPairCuts, colHistSpec, lambdaHistSpec, v0PosDauSpec, v0NegDauSpec, rho0HistSpec, resoPosDauSpec, resoNegDauSpec, pairV0TwoTrackResonanceHistSpec, cprHistSpecPos, cprHistSpecNeg, pairCleanerHistSpec);
      } else {
        auto lambdaHistSpec = v0histmanager::makeV0HistSpecMap(confLambdaBinning);
        pairLambdaRho0Builder.init<modes::Mode::kSe_Reco, modes::Mode::kMe_Reco>(&hRegistry, confCollisionBinning, lambdaSelection, confLambdaCleaner, rho0Selection, confResonanceCleaner, confCprPos, confCprNeg, confMixing, confPairBinning, confPairCuts, colHistSpec, lambdaHistSpec, v0PosDauSpec, v0NegDauSpec, rho0HistSpec, resoPosDauSpec, resoNegDauSpec, pairV0TwoTrackResonanceHistSpec, cprHistSpecPos, cprHistSpecNeg, pairCleanerHistSpec);
      }
    }

    // setup for k0short-phi
    if (doprocessK0shortPhiSameEvent || doprocessK0shortPhiMixedEvent || doprocessK0shortPhiMixedEventWithTagging || doprocessK0shortPhiSameEventMc || doprocessK0shortPhiMixedEventMc) {
      auto phiHistSpec = twotrackresonancehistmanager::makeTwoTrackResonanceHistSpecMap(confPhiBinning);
      if (processMc) {
        auto k0shortHistSpec = v0histmanager::makeV0McHistSpecMap(confK0shortBinning);
        pairK0shortPhiBuilder.init<modes::Mode::kSe_Reco_Mc, modes::Mode::kMe_Reco_Mc>(&hRegistry, confCollisionBinning, k0shortSelection, confK0shortCleaner, phiSelection, confResonanceCleaner, confCprPos, confCprNeg, confMixing, confPairBinning, confPairCuts, colHistSpec, k0shortHistSpec, v0PosDauSpec, v0NegDauSpec, phiHistSpec, resoPosDauSpec, resoNegDauSpec, pairV0TwoTrackResonanceHistSpec, cprHistSpecPos, cprHistSpecNeg, pairCleanerHistSpec);
      } else {
        auto k0shortHistSpec = v0histmanager::makeV0HistSpecMap(confK0shortBinning);
        pairK0shortPhiBuilder.init<modes::Mode::kSe_Reco, modes::Mode::kMe_Reco>(&hRegistry, confCollisionBinning, k0shortSelection, confK0shortCleaner, phiSelection, confResonanceCleaner, confCprPos, confCprNeg, confMixing, confPairBinning, confPairCuts, colHistSpec, k0shortHistSpec, v0PosDauSpec, v0NegDauSpec, phiHistSpec, resoPosDauSpec, resoNegDauSpec, pairV0TwoTrackResonanceHistSpec, cprHistSpecPos, cprHistSpecNeg, pairCleanerHistSpec);
      }
    }

    // setup for k0short-kstar0
    if (doprocessK0shortKstar0SameEvent || doprocessK0shortKstar0MixedEvent || doprocessK0shortKstar0MixedEventWithTagging || doprocessK0shortKstar0SameEventMc || doprocessK0shortKstar0MixedEventMc) {
      auto kstar0HistSpec = twotrackresonancehistmanager::makeTwoTrackResonanceHistSpecMap(confKstar0Binning);
      if (processMc) {
        auto k0shortHistSpec = v0histmanager::makeV0McHistSpecMap(confK0shortBinning);
        pairK0shortKstar0Builder.init<modes::Mode::kSe_Reco_Mc, modes::Mode::kMe_Reco_Mc>(&hRegistry, confCollisionBinning, k0shortSelection, confK0shortCleaner, kstar0Selection, confResonanceCleaner, confCprPos, confCprNeg, confMixing, confPairBinning, confPairCuts, colHistSpec, k0shortHistSpec, v0PosDauSpec, v0NegDauSpec, kstar0HistSpec, resoPosDauSpec, resoNegDauSpec, pairV0TwoTrackResonanceHistSpec, cprHistSpecPos, cprHistSpecNeg, pairCleanerHistSpec);
      } else {
        auto k0shortHistSpec = v0histmanager::makeV0HistSpecMap(confK0shortBinning);
        pairK0shortKstar0Builder.init<modes::Mode::kSe_Reco, modes::Mode::kMe_Reco>(&hRegistry, confCollisionBinning, k0shortSelection, confK0shortCleaner, kstar0Selection, confResonanceCleaner, confCprPos, confCprNeg, confMixing, confPairBinning, confPairCuts, colHistSpec, k0shortHistSpec, v0PosDauSpec, v0NegDauSpec, kstar0HistSpec, resoPosDauSpec, resoNegDauSpec, pairV0TwoTrackResonanceHistSpec, cprHistSpecPos, cprHistSpecNeg, pairCleanerHistSpec);
      }
    }

    // setup for k0short-rho0
    if (doprocessK0shortRho0SameEvent || doprocessK0shortRho0MixedEvent || doprocessK0shortRho0MixedEventWithTagging || doprocessK0shortRho0SameEventMc || doprocessK0shortRho0MixedEventMc) {
      auto rho0HistSpec = twotrackresonancehistmanager::makeTwoTrackResonanceHistSpecMap(confRho0Binning);
      if (processMc) {
        auto k0shortHistSpec = v0histmanager::makeV0McHistSpecMap(confK0shortBinning);
        pairK0shortRho0Builder.init<modes::Mode::kSe_Reco_Mc, modes::Mode::kMe_Reco_Mc>(&hRegistry, confCollisionBinning, k0shortSelection, confK0shortCleaner, rho0Selection, confResonanceCleaner, confCprPos, confCprNeg, confMixing, confPairBinning, confPairCuts, colHistSpec, k0shortHistSpec, v0PosDauSpec, v0NegDauSpec, rho0HistSpec, resoPosDauSpec, resoNegDauSpec, pairV0TwoTrackResonanceHistSpec, cprHistSpecPos, cprHistSpecNeg, pairCleanerHistSpec);
      } else {
        auto k0shortHistSpec = v0histmanager::makeV0HistSpecMap(confK0shortBinning);
        pairK0shortRho0Builder.init<modes::Mode::kSe_Reco, modes::Mode::kMe_Reco>(&hRegistry, confCollisionBinning, k0shortSelection, confK0shortCleaner, rho0Selection, confResonanceCleaner, confCprPos, confCprNeg, confMixing, confPairBinning, confPairCuts, colHistSpec, k0shortHistSpec, v0PosDauSpec, v0NegDauSpec, rho0HistSpec, resoPosDauSpec, resoNegDauSpec, pairV0TwoTrackResonanceHistSpec, cprHistSpecPos, cprHistSpecNeg, pairCleanerHistSpec);
      }
    }

    hRegistry.print();
  }

  // lambda-phi
  void processLambdaPhiSameEvent(FilteredCollision const& col, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoLambdas const& /*lambdas*/, FemtoPhis const& /*phis*/)
  {
    pairLambdaPhiBuilder.processSameEvent<modes::Mode::kSe_Reco>(col, tracks, daughters, lambdaPartition, phiPartition, cache);
  }
  PROCESS_SWITCH(FemtoPairV0TwoTrackResonance, processLambdaPhiSameEvent, "Enable processing same event processing for lambdas and phis", true);

  // Opt-in counterpart of processLambdaPhiMixedEvent() below -- same "Partition declared and
  // bound inside process()" idiom as femtoPairTrackTrack.cxx's processMixedEventWithTagging.
  void processLambdaPhiMixedEventWithTagging(FilteredFemtoCollisionsWithTags const& cols, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoLambdas const& /*lambdas*/, FemtoPhis const& /*phis*/)
  {
    o2::framework::Partition<FilteredFemtoCollisionsWithTags> taggedCollisions = ncheckbit(o2::aod::femtocollisions::collisionTag, confTaggingLambdaPhi.internalTagMask);
    taggedCollisions.bindTable(cols);
    pairLambdaPhiBuilder.processMixedEvent<modes::Mode::kMe_Reco>(taggedCollisions, tracks, daughters, lambdaPartition, phiPartition, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairV0TwoTrackResonance, processLambdaPhiMixedEventWithTagging, "Enable processing mixed event processing for lambdas and phis, pre-filtered using the collision tagger", false);

  void processLambdaPhiMixedEvent(FilteredCollisions const& cols, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoLambdas const& /*lambdas*/, FemtoPhis const& /*phis*/)
  {
    pairLambdaPhiBuilder.processMixedEvent<modes::Mode::kMe_Reco>(cols, tracks, daughters, lambdaPartition, phiPartition, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairV0TwoTrackResonance, processLambdaPhiMixedEvent, "Enable processing mixed event processing for lambdas and phis", true);

  // lambda-kstar0
  void processLambdaKstar0SameEvent(FilteredCollision const& col, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoLambdas const& /*lambdas*/, FemtoKstar0s const& /*kstar0s*/)
  {
    pairLambdaKstar0Builder.processSameEvent<modes::Mode::kSe_Reco>(col, tracks, daughters, lambdaPartition, kstar0Partition, cache);
  }
  PROCESS_SWITCH(FemtoPairV0TwoTrackResonance, processLambdaKstar0SameEvent, "Enable processing same event processing for lambdas and kstar0s", false);

  // Opt-in counterpart of processLambdaKstar0MixedEvent() below -- same idiom as
  // processLambdaPhiMixedEventWithTagging above.
  void processLambdaKstar0MixedEventWithTagging(FilteredFemtoCollisionsWithTags const& cols, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoLambdas const& /*lambdas*/, FemtoKstar0s const& /*kstar0s*/)
  {
    o2::framework::Partition<FilteredFemtoCollisionsWithTags> taggedCollisions = ncheckbit(o2::aod::femtocollisions::collisionTag, confTaggingLambdaKstar0.internalTagMask);
    taggedCollisions.bindTable(cols);
    pairLambdaKstar0Builder.processMixedEvent<modes::Mode::kMe_Reco>(taggedCollisions, tracks, daughters, lambdaPartition, kstar0Partition, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairV0TwoTrackResonance, processLambdaKstar0MixedEventWithTagging, "Enable processing mixed event processing for lambdas and kstar0s, pre-filtered using the collision tagger", false);

  void processLambdaKstar0MixedEvent(FilteredCollisions const& cols, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoLambdas const& /*lambdas*/, FemtoKstar0s const& /*kstar0s*/)
  {
    pairLambdaKstar0Builder.processMixedEvent<modes::Mode::kMe_Reco>(cols, tracks, daughters, lambdaPartition, kstar0Partition, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairV0TwoTrackResonance, processLambdaKstar0MixedEvent, "Enable processing mixed event processing for lambdas and kstar0s", false);

  // lambda-rho0
  void processLambdaRho0SameEvent(FilteredCollision const& col, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoLambdas const& /*lambdas*/, FemtoRho0s const& /*rho0s*/)
  {
    pairLambdaRho0Builder.processSameEvent<modes::Mode::kSe_Reco>(col, tracks, daughters, lambdaPartition, rho0Partition, cache);
  }
  PROCESS_SWITCH(FemtoPairV0TwoTrackResonance, processLambdaRho0SameEvent, "Enable processing same event processing for lambdas and rho0s", false);

  // Opt-in counterpart of processLambdaRho0MixedEvent() below -- same idiom as
  // processLambdaPhiMixedEventWithTagging above.
  void processLambdaRho0MixedEventWithTagging(FilteredFemtoCollisionsWithTags const& cols, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoLambdas const& /*lambdas*/, FemtoRho0s const& /*rho0s*/)
  {
    o2::framework::Partition<FilteredFemtoCollisionsWithTags> taggedCollisions = ncheckbit(o2::aod::femtocollisions::collisionTag, confTaggingLambdaRho0.internalTagMask);
    taggedCollisions.bindTable(cols);
    pairLambdaRho0Builder.processMixedEvent<modes::Mode::kMe_Reco>(taggedCollisions, tracks, daughters, lambdaPartition, rho0Partition, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairV0TwoTrackResonance, processLambdaRho0MixedEventWithTagging, "Enable processing mixed event processing for lambdas and rho0s, pre-filtered using the collision tagger", false);

  void processLambdaRho0MixedEvent(FilteredCollisions const& cols, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoLambdas const& /*lambdas*/, FemtoRho0s const& /*rho0s*/)
  {
    pairLambdaRho0Builder.processMixedEvent<modes::Mode::kMe_Reco>(cols, tracks, daughters, lambdaPartition, rho0Partition, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairV0TwoTrackResonance, processLambdaRho0MixedEvent, "Enable processing mixed event processing for lambdas and rho0s", false);

  // k0short-phi
  void processK0shortPhiSameEvent(FilteredCollision const& col, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoK0shorts const& /*k0shorts*/, FemtoPhis const& /*phis*/)
  {
    pairK0shortPhiBuilder.processSameEvent<modes::Mode::kSe_Reco>(col, tracks, daughters, k0shortPartition, phiPartition, cache);
  }
  PROCESS_SWITCH(FemtoPairV0TwoTrackResonance, processK0shortPhiSameEvent, "Enable processing same event processing for k0shorts and phis", false);

  // Opt-in counterpart of processK0shortPhiMixedEvent() below -- same idiom as
  // processLambdaPhiMixedEventWithTagging above.
  void processK0shortPhiMixedEventWithTagging(FilteredFemtoCollisionsWithTags const& cols, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoK0shorts const& /*k0shorts*/, FemtoPhis const& /*phis*/)
  {
    o2::framework::Partition<FilteredFemtoCollisionsWithTags> taggedCollisions = ncheckbit(o2::aod::femtocollisions::collisionTag, confTaggingK0shortPhi.internalTagMask);
    taggedCollisions.bindTable(cols);
    pairK0shortPhiBuilder.processMixedEvent<modes::Mode::kMe_Reco>(taggedCollisions, tracks, daughters, k0shortPartition, phiPartition, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairV0TwoTrackResonance, processK0shortPhiMixedEventWithTagging, "Enable processing mixed event processing for k0shorts and phis, pre-filtered using the collision tagger", false);

  void processK0shortPhiMixedEvent(FilteredCollisions const& cols, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoK0shorts const& /*k0shorts*/, FemtoPhis const& /*phis*/)
  {
    pairK0shortPhiBuilder.processMixedEvent<modes::Mode::kMe_Reco>(cols, tracks, daughters, k0shortPartition, phiPartition, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairV0TwoTrackResonance, processK0shortPhiMixedEvent, "Enable processing mixed event processing for k0shorts and phis", false);

  // k0short-kstar0
  void processK0shortKstar0SameEvent(FilteredCollision const& col, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoK0shorts const& /*k0shorts*/, FemtoKstar0s const& /*kstar0s*/)
  {
    pairK0shortKstar0Builder.processSameEvent<modes::Mode::kSe_Reco>(col, tracks, daughters, k0shortPartition, kstar0Partition, cache);
  }
  PROCESS_SWITCH(FemtoPairV0TwoTrackResonance, processK0shortKstar0SameEvent, "Enable processing same event processing for k0shorts and kstar0s", false);

  // Opt-in counterpart of processK0shortKstar0MixedEvent() below -- same idiom as
  // processLambdaPhiMixedEventWithTagging above.
  void processK0shortKstar0MixedEventWithTagging(FilteredFemtoCollisionsWithTags const& cols, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoK0shorts const& /*k0shorts*/, FemtoKstar0s const& /*kstar0s*/)
  {
    o2::framework::Partition<FilteredFemtoCollisionsWithTags> taggedCollisions = ncheckbit(o2::aod::femtocollisions::collisionTag, confTaggingK0shortKstar0.internalTagMask);
    taggedCollisions.bindTable(cols);
    pairK0shortKstar0Builder.processMixedEvent<modes::Mode::kMe_Reco>(taggedCollisions, tracks, daughters, k0shortPartition, kstar0Partition, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairV0TwoTrackResonance, processK0shortKstar0MixedEventWithTagging, "Enable processing mixed event processing for k0shorts and kstar0s, pre-filtered using the collision tagger", false);

  void processK0shortKstar0MixedEvent(FilteredCollisions const& cols, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoK0shorts const& /*k0shorts*/, FemtoKstar0s const& /*kstar0s*/)
  {
    pairK0shortKstar0Builder.processMixedEvent<modes::Mode::kMe_Reco>(cols, tracks, daughters, k0shortPartition, kstar0Partition, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairV0TwoTrackResonance, processK0shortKstar0MixedEvent, "Enable processing mixed event processing for k0shorts and kstar0s", false);

  // k0short-rho0
  void processK0shortRho0SameEvent(FilteredCollision const& col, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoK0shorts const& /*k0shorts*/, FemtoRho0s const& /*rho0s*/)
  {
    pairK0shortRho0Builder.processSameEvent<modes::Mode::kSe_Reco>(col, tracks, daughters, k0shortPartition, rho0Partition, cache);
  }
  PROCESS_SWITCH(FemtoPairV0TwoTrackResonance, processK0shortRho0SameEvent, "Enable processing same event processing for k0shorts and rho0s", false);

  // Opt-in counterpart of processK0shortRho0MixedEvent() below -- same idiom as
  // processLambdaPhiMixedEventWithTagging above.
  void processK0shortRho0MixedEventWithTagging(FilteredFemtoCollisionsWithTags const& cols, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoK0shorts const& /*k0shorts*/, FemtoRho0s const& /*rho0s*/)
  {
    o2::framework::Partition<FilteredFemtoCollisionsWithTags> taggedCollisions = ncheckbit(o2::aod::femtocollisions::collisionTag, confTaggingK0shortRho0.internalTagMask);
    taggedCollisions.bindTable(cols);
    pairK0shortRho0Builder.processMixedEvent<modes::Mode::kMe_Reco>(taggedCollisions, tracks, daughters, k0shortPartition, rho0Partition, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairV0TwoTrackResonance, processK0shortRho0MixedEventWithTagging, "Enable processing mixed event processing for k0shorts and rho0s, pre-filtered using the collision tagger", false);

  void processK0shortRho0MixedEvent(FilteredCollisions const& cols, FemtoTracks const& tracks, FemtoDaughters const& daughters, FemtoK0shorts const& /*k0shorts*/, FemtoRho0s const& /*rho0s*/)
  {
    pairK0shortRho0Builder.processMixedEvent<modes::Mode::kMe_Reco>(cols, tracks, daughters, k0shortPartition, rho0Partition, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairV0TwoTrackResonance, processK0shortRho0MixedEvent, "Enable processing mixed event processing for k0shorts and rho0s", false);

  void processLambdaPhiSameEventMc(FilteredCollisionWithLabel const& col, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoDaughtersWithLabel const& daughters, FemtoLambdasWithLabel const& /*lambdas*/, FemtoPhisWithLabel const& /*phis*/,
                                   FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairLambdaPhiBuilder.processSameEvent<modes::Mode::kSe_Reco_Mc>(col, mcCols, tracks, daughters, lambdaWithLabelPartition, phiWithLabelPartition, mcParticles, mcMothers, mcPartonicMothers, cache);
  }
  PROCESS_SWITCH(FemtoPairV0TwoTrackResonance, processLambdaPhiSameEventMc, "Enable same event processing for lambdas and phis with mc information", false);

  void processLambdaPhiMixedEventMc(FilteredCollisionsWithLabel const& cols, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoDaughtersWithLabel const& daughters, FemtoLambdasWithLabel const& /*lambdas*/, FemtoPhisWithLabel const& /*phis*/,
                                    FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairLambdaPhiBuilder.processMixedEvent<modes::Mode::kMe_Reco_Mc>(cols, mcCols, tracks, daughters, lambdaWithLabelPartition, phiWithLabelPartition, mcParticles, mcMothers, mcPartonicMothers, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairV0TwoTrackResonance, processLambdaPhiMixedEventMc, "Enable mixed event processing for lambdas and phis with mc information", false);

  void processLambdaKstar0SameEventMc(FilteredCollisionWithLabel const& col, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoDaughtersWithLabel const& daughters, FemtoLambdasWithLabel const& /*lambdas*/, FemtoKstar0sWithLabel const& /*kstar0s*/,
                                      FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairLambdaKstar0Builder.processSameEvent<modes::Mode::kSe_Reco_Mc>(col, mcCols, tracks, daughters, lambdaWithLabelPartition, kstar0WithLabelPartition, mcParticles, mcMothers, mcPartonicMothers, cache);
  }
  PROCESS_SWITCH(FemtoPairV0TwoTrackResonance, processLambdaKstar0SameEventMc, "Enable same event processing for lambdas and kstar0s with mc information", false);

  void processLambdaKstar0MixedEventMc(FilteredCollisionsWithLabel const& cols, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoDaughtersWithLabel const& daughters, FemtoLambdasWithLabel const& /*lambdas*/, FemtoKstar0sWithLabel const& /*kstar0s*/,
                                       FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairLambdaKstar0Builder.processMixedEvent<modes::Mode::kMe_Reco_Mc>(cols, mcCols, tracks, daughters, lambdaWithLabelPartition, kstar0WithLabelPartition, mcParticles, mcMothers, mcPartonicMothers, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairV0TwoTrackResonance, processLambdaKstar0MixedEventMc, "Enable mixed event processing for lambdas and kstar0s with mc information", false);

  void processLambdaRho0SameEventMc(FilteredCollisionWithLabel const& col, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoDaughtersWithLabel const& daughters, FemtoLambdasWithLabel const& /*lambdas*/, FemtoRho0sWithLabel const& /*rho0s*/,
                                    FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairLambdaRho0Builder.processSameEvent<modes::Mode::kSe_Reco_Mc>(col, mcCols, tracks, daughters, lambdaWithLabelPartition, rho0WithLabelPartition, mcParticles, mcMothers, mcPartonicMothers, cache);
  }
  PROCESS_SWITCH(FemtoPairV0TwoTrackResonance, processLambdaRho0SameEventMc, "Enable same event processing for lambdas and rho0s with mc information", false);

  void processLambdaRho0MixedEventMc(FilteredCollisionsWithLabel const& cols, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoDaughtersWithLabel const& daughters, FemtoLambdasWithLabel const& /*lambdas*/, FemtoRho0sWithLabel const& /*rho0s*/,
                                     FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairLambdaRho0Builder.processMixedEvent<modes::Mode::kMe_Reco_Mc>(cols, mcCols, tracks, daughters, lambdaWithLabelPartition, rho0WithLabelPartition, mcParticles, mcMothers, mcPartonicMothers, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairV0TwoTrackResonance, processLambdaRho0MixedEventMc, "Enable mixed event processing for lambdas and rho0s with mc information", false);

  void processK0shortPhiSameEventMc(FilteredCollisionWithLabel const& col, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoDaughtersWithLabel const& daughters, FemtoK0shortsWithLabel const& /*k0shorts*/, FemtoPhisWithLabel const& /*phis*/,
                                    FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairK0shortPhiBuilder.processSameEvent<modes::Mode::kSe_Reco_Mc>(col, mcCols, tracks, daughters, k0shortWithLabelPartition, phiWithLabelPartition, mcParticles, mcMothers, mcPartonicMothers, cache);
  }
  PROCESS_SWITCH(FemtoPairV0TwoTrackResonance, processK0shortPhiSameEventMc, "Enable same event processing for k0shorts and phis with mc information", false);

  void processK0shortPhiMixedEventMc(FilteredCollisionsWithLabel const& cols, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoDaughtersWithLabel const& daughters, FemtoK0shortsWithLabel const& /*k0shorts*/, FemtoPhisWithLabel const& /*phis*/,
                                     FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairK0shortPhiBuilder.processMixedEvent<modes::Mode::kMe_Reco_Mc>(cols, mcCols, tracks, daughters, k0shortWithLabelPartition, phiWithLabelPartition, mcParticles, mcMothers, mcPartonicMothers, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairV0TwoTrackResonance, processK0shortPhiMixedEventMc, "Enable mixed event processing for k0shorts and phis with mc information", false);

  void processK0shortKstar0SameEventMc(FilteredCollisionWithLabel const& col, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoDaughtersWithLabel const& daughters, FemtoK0shortsWithLabel const& /*k0shorts*/, FemtoKstar0sWithLabel const& /*kstar0s*/,
                                       FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairK0shortKstar0Builder.processSameEvent<modes::Mode::kSe_Reco_Mc>(col, mcCols, tracks, daughters, k0shortWithLabelPartition, kstar0WithLabelPartition, mcParticles, mcMothers, mcPartonicMothers, cache);
  }
  PROCESS_SWITCH(FemtoPairV0TwoTrackResonance, processK0shortKstar0SameEventMc, "Enable same event processing for k0shorts and kstar0s with mc information", false);

  void processK0shortKstar0MixedEventMc(FilteredCollisionsWithLabel const& cols, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoDaughtersWithLabel const& daughters, FemtoK0shortsWithLabel const& /*k0shorts*/, FemtoKstar0sWithLabel const& /*kstar0s*/,
                                        FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairK0shortKstar0Builder.processMixedEvent<modes::Mode::kMe_Reco_Mc>(cols, mcCols, tracks, daughters, k0shortWithLabelPartition, kstar0WithLabelPartition, mcParticles, mcMothers, mcPartonicMothers, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairV0TwoTrackResonance, processK0shortKstar0MixedEventMc, "Enable mixed event processing for k0shorts and kstar0s with mc information", false);

  void processK0shortRho0SameEventMc(FilteredCollisionWithLabel const& col, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoDaughtersWithLabel const& daughters, FemtoK0shortsWithLabel const& /*k0shorts*/, FemtoRho0sWithLabel const& /*rho0s*/,
                                     FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairK0shortRho0Builder.processSameEvent<modes::Mode::kSe_Reco_Mc>(col, mcCols, tracks, daughters, k0shortWithLabelPartition, rho0WithLabelPartition, mcParticles, mcMothers, mcPartonicMothers, cache);
  }
  PROCESS_SWITCH(FemtoPairV0TwoTrackResonance, processK0shortRho0SameEventMc, "Enable same event processing for k0shorts and rho0s with mc information", false);

  void processK0shortRho0MixedEventMc(FilteredCollisionsWithLabel const& cols, o2::aod::FMcCols const& mcCols, FemtoTracksWithLabel const& tracks, FemtoDaughtersWithLabel const& daughters, FemtoK0shortsWithLabel const& /*k0shorts*/, FemtoRho0sWithLabel const& /*rho0s*/,
                                      FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    pairK0shortRho0Builder.processMixedEvent<modes::Mode::kMe_Reco_Mc>(cols, mcCols, tracks, daughters, k0shortWithLabelPartition, rho0WithLabelPartition, mcParticles, mcMothers, mcPartonicMothers, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairV0TwoTrackResonance, processK0shortRho0MixedEventMc, "Enable mixed event processing for k0shorts and rho0s with mc information", false);
};

o2::framework::WorkflowSpec defineDataProcessing(o2::framework::ConfigContext const& context)
{
  o2::framework::WorkflowSpec workflow{
    adaptAnalysisTask<FemtoPairV0TwoTrackResonance>(context),
  };
  return workflow;
}
