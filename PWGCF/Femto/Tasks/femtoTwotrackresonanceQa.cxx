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

/// \file femtoTwotrackresonanceQa.cxx
/// \brief Qa task for two track resonances
/// \author Anton Riedel, TU München, anton.riedel@cern.ch

#include "PWGCF/Femto/Core/collisionBuilder.h"
#include "PWGCF/Femto/Core/collisionHistManager.h"
#include "PWGCF/Femto/Core/modes.h"
#include "PWGCF/Femto/Core/partitions.h"
#include "PWGCF/Femto/Core/trackHistManager.h"
#include "PWGCF/Femto/Core/twoTrackResonanceBuilder.h"
#include "PWGCF/Femto/Core/twoTrackResonanceHistManager.h"
#include "PWGCF/Femto/DataModel/FemtoTables.h"

#include <Framework/ASoA.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/Expressions.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/InitContext.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <string>
#include <vector>

using namespace o2::analysis::femto;

struct FemtoTwotrackresonanceQa {

  // setup tables
  using FemtoCollisions = o2::soa::Join<o2::aod::FCols, o2::aod::FColMasks, o2::aod::FColPos, o2::aod::FColSphericities, o2::aod::FColMults, o2::aod::FColCents>;
  using FemtoCollision = FemtoCollisions::iterator;

  using FilteredFemtoCollisions = o2::soa::Filtered<FemtoCollisions>;
  using FilteredFemtoCollision = FilteredFemtoCollisions::iterator;

  using FemtoPhis = o2::soa::Join<o2::aod::FPhis, o2::aod::FPhiMasks>;
  using FemtoRho0s = o2::soa::Join<o2::aod::FRho0s, o2::aod::FRho0Masks>;
  using FemtoKstar0s = o2::soa::Join<o2::aod::FKstar0s, o2::aod::FKstar0Masks>;
  using FemtoTracks = o2::soa::Join<o2::aod::FTracks, o2::aod::FTrackMass, o2::aod::FTrackDcas, o2::aod::FTrackExtras, o2::aod::FTrackPids>;

  // mc
  using FemtoCollisionsWithLabel = o2::soa::Join<FemtoCollisions, o2::aod::FColLabels>;
  using FilteredFemtoCollisionsWithLabel = o2::soa::Filtered<FemtoCollisionsWithLabel>;
  using FilteredFemtoCollisionWithLabel = FilteredFemtoCollisionsWithLabel::iterator;
  using FemtoPhisWithLabel = o2::soa::Join<FemtoPhis, o2::aod::FPhiLabels>;
  using FemtoRho0sWithLabel = o2::soa::Join<FemtoRho0s, o2::aod::FRho0Labels>;
  using FemtoKstar0sWithLabel = o2::soa::Join<FemtoKstar0s, o2::aod::FKstar0Labels>;
  using FemtoTracksWithLabel = o2::soa::Join<FemtoTracks, o2::aod::FTrackLabels>;
  using FemtoMcParticlesWithLabel = o2::soa::Join<o2::aod::FMcParticles, o2::aod::FMcMotherLabels>;

  o2::framework::SliceCache cache;

  // setup for collisions
  collisionbuilder::ConfCollisionSelection collisionSelection;
  o2::framework::expressions::Filter collisionFilter = MAKE_COLLISION_FILTER(collisionSelection);
  colhistmanager::CollisionHistManager<colhistmanager::PrefixQa> colHistManager;
  colhistmanager::ConfCollisionBinning confCollisionBinning;
  colhistmanager::ConfCollisionQaBinning confCollisionQaBinning;

  // setup for phis
  twotrackresonancebuilder::ConfPhiSelection confPhiSelection;
  o2::framework::Partition<FemtoPhis> phiPartition = MAKE_RESONANCE_0_PARTITON(confPhiSelection);
  o2::framework::Preslice<FemtoPhis> perColPhis = o2::aod::femtobase::stored::fColId;
  o2::framework::Partition<FemtoPhisWithLabel> phiWithLabelPartition = MAKE_RESONANCE_0_PARTITON(confPhiSelection);

  twotrackresonancehistmanager::ConfPhiBinning confPhiBinning;
  twotrackresonancehistmanager::TwoTrackResonanceHistManager<
    twotrackresonancehistmanager::PrefixPhi,
    trackhistmanager::PrefixResonancePosDaughterQa,
    trackhistmanager::PrefixResonanceNegDaughterQa,
    modes::TwoTrackResonance::kPhi>
    phiHistManager;

  // setup for rho0s
  twotrackresonancebuilder::ConfRho0Selection confRho0Selection;
  o2::framework::Partition<FemtoRho0s> rho0Partition = MAKE_RESONANCE_0_PARTITON(confRho0Selection);
  o2::framework::Preslice<FemtoRho0s> perColRhos = o2::aod::femtobase::stored::fColId;
  o2::framework::Partition<FemtoRho0sWithLabel> rho0WithLabelPartition = MAKE_RESONANCE_0_PARTITON(confRho0Selection);

  twotrackresonancehistmanager::ConfRho0Binning confRho0Binning;
  twotrackresonancehistmanager::TwoTrackResonanceHistManager<
    twotrackresonancehistmanager::PrefixRho,
    trackhistmanager::PrefixResonancePosDaughterQa,
    trackhistmanager::PrefixResonanceNegDaughterQa,
    modes::TwoTrackResonance::kRho0>
    rho0HistManager;

  //  setup for kstar0s
  twotrackresonancebuilder::ConfKstar0Selection confKstar0Selection;
  o2::framework::Partition<FemtoKstar0s> kstar0Partition = MAKE_RESONANCE_1_PARTITON(confKstar0Selection);
  o2::framework::Preslice<FemtoKstar0s> perColKstars = o2::aod::femtobase::stored::fColId;
  o2::framework::Partition<FemtoKstar0sWithLabel> kstar0WithLabelPartition = MAKE_RESONANCE_1_PARTITON(confKstar0Selection);

  twotrackresonancehistmanager::ConfKstar0Binning confKstar0Binning;
  twotrackresonancehistmanager::TwoTrackResonanceHistManager<
    twotrackresonancehistmanager::PrefixKstar,
    trackhistmanager::PrefixResonancePosDaughterQa,
    trackhistmanager::PrefixResonanceNegDaughterQa,
    modes::TwoTrackResonance::kKstar0>
    kstar0HistManager;

  // setup for daughters
  trackhistmanager::ConfResonancePosDauBinning confPosDaughterBinning;
  trackhistmanager::ConfResonancePosDauQaBinning confPosDaughterQaBinning;
  trackhistmanager::ConfResonanceNegDauBinning confNegDaughterBinning;
  trackhistmanager::ConfResonanceNegDauQaBinning confNegDaughterQaBinning;

  o2::framework::HistogramRegistry hRegistry{"ResonanceQA", {}, o2::framework::OutputObjHandlingPolicy::AnalysisObject};

  void init(o2::framework::InitContext&)
  {
    if ((static_cast<int>(doprocessPhis) + static_cast<int>(doprocessRho0s) + static_cast<int>(doprocessKstar0s) +
         static_cast<int>(doprocessPhisMc) + static_cast<int>(doprocessRho0sMc) + static_cast<int>(doprocessKstar0sMc)) > 1) {
      LOG(fatal) << "Only one process can be activated";
    }
    const bool processMc = doprocessPhisMc || doprocessRho0sMc || doprocessKstar0sMc;

    // create a map for histogram specs
    auto colHistSpec = processMc ? colhistmanager::makeColMcQaHistSpecMap(confCollisionBinning, confCollisionQaBinning) : colhistmanager::makeColQaHistSpecMap(confCollisionBinning, confCollisionQaBinning);
    auto posDaughterHistSpec = processMc ? trackhistmanager::makeTrackMcQaHistSpecMap(confPosDaughterBinning, confPosDaughterQaBinning) : trackhistmanager::makeTrackQaHistSpecMap(confPosDaughterBinning, confPosDaughterQaBinning);
    auto negDaughterHistSpec = processMc ? trackhistmanager::makeTrackMcQaHistSpecMap(confNegDaughterBinning, confNegDaughterQaBinning) : trackhistmanager::makeTrackQaHistSpecMap(confNegDaughterBinning, confNegDaughterQaBinning);
    auto phiHistSpec = twotrackresonancehistmanager::makeTwoTrackResonanceQaHistSpecMap(confPhiBinning);
    auto rho0HistSpec = twotrackresonancehistmanager::makeTwoTrackResonanceQaHistSpecMap(confRho0Binning);
    auto kstar0HistSpec = twotrackresonancehistmanager::makeTwoTrackResonanceQaHistSpecMap(confKstar0Binning);

    if (processMc) {
      colHistManager.init<modes::Mode::kReco_Qa_Mc>(&hRegistry, colHistSpec, confCollisionBinning, confCollisionQaBinning);
    } else {
      colHistManager.init<modes::Mode::kReco_Qa>(&hRegistry, colHistSpec, confCollisionBinning, confCollisionQaBinning);
    }
    if (doprocessPhis) {
      phiHistManager.init<modes::Mode::kReco_Qa>(&hRegistry, phiHistSpec, confPhiSelection, posDaughterHistSpec, confPosDaughterQaBinning, negDaughterHistSpec, confNegDaughterQaBinning);
    }
    if (doprocessPhisMc) {
      phiHistManager.init<modes::Mode::kReco_Qa_Mc>(&hRegistry, phiHistSpec, confPhiSelection, posDaughterHistSpec, confPosDaughterQaBinning, negDaughterHistSpec, confNegDaughterQaBinning);
    }
    if (doprocessRho0s) {
      rho0HistManager.init<modes::Mode::kReco_Qa>(&hRegistry, rho0HistSpec, confRho0Selection, posDaughterHistSpec, confPosDaughterQaBinning, negDaughterHistSpec, confNegDaughterQaBinning);
    }
    if (doprocessRho0sMc) {
      rho0HistManager.init<modes::Mode::kReco_Qa_Mc>(&hRegistry, rho0HistSpec, confRho0Selection, posDaughterHistSpec, confPosDaughterQaBinning, negDaughterHistSpec, confNegDaughterQaBinning);
    }
    if (doprocessKstar0s) {
      kstar0HistManager.init<modes::Mode::kReco_Qa>(&hRegistry, kstar0HistSpec, confKstar0Selection, posDaughterHistSpec, confPosDaughterQaBinning, negDaughterHistSpec, confNegDaughterQaBinning);
    }
    if (doprocessKstar0sMc) {
      kstar0HistManager.init<modes::Mode::kReco_Qa_Mc>(&hRegistry, kstar0HistSpec, confKstar0Selection, posDaughterHistSpec, confPosDaughterQaBinning, negDaughterHistSpec, confNegDaughterQaBinning);
    }
  };

  void processPhis(FilteredFemtoCollision const& col, FemtoPhis const& /*phis*/, FemtoTracks const& tracks)
  {
    auto phiSlice = phiPartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (phiSlice.size() == 0) {
      return;
    }
    colHistManager.fill<modes::Mode::kReco_Qa>(col);
    for (auto const& phi : phiSlice) {
      phiHistManager.fill<modes::Mode::kReco_Qa>(phi, tracks);
    }
  };
  PROCESS_SWITCH(FemtoTwotrackresonanceQa, processPhis, "Process Phis", true);

  void processRho0s(FilteredFemtoCollision const& col, FemtoRho0s const& /*rho0s*/, FemtoTracks const& tracks)
  {
    auto rho0Slice = rho0Partition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (rho0Slice.size() == 0) {
      return;
    }
    colHistManager.fill<modes::Mode::kReco_Qa>(col);
    for (auto const& rho0 : rho0Slice) {
      rho0HistManager.fill<modes::Mode::kReco_Qa>(rho0, tracks);
    }
  };
  PROCESS_SWITCH(FemtoTwotrackresonanceQa, processRho0s, "Process Rho0s", false);

  void processKstar0s(FilteredFemtoCollision const& col, FemtoKstar0s const& /*kstar0s*/, FemtoTracks const& tracks)
  {
    auto kstar0Slice = kstar0Partition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (kstar0Slice.size() == 0) {
      return;
    }
    colHistManager.fill<modes::Mode::kReco_Qa>(col);
    for (auto const& kstar0 : kstar0Slice) {
      kstar0HistManager.fill<modes::Mode::kReco_Qa>(kstar0, tracks);
    }
  };
  PROCESS_SWITCH(FemtoTwotrackresonanceQa, processKstar0s, "Process Kstar0s", false);

  void processPhisMc(FilteredFemtoCollisionWithLabel const& col, o2::aod::FMcCols const& mcCols, FemtoPhisWithLabel const& /*phis*/, FemtoTracksWithLabel const& tracks,
                     FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    auto phiSlice = phiWithLabelPartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (phiSlice.size() == 0) {
      return;
    }
    colHistManager.fill<modes::Mode::kReco_Qa_Mc>(col, mcCols);
    for (auto const& phi : phiSlice) {
      phiHistManager.fill<modes::Mode::kReco_Qa_Mc>(phi, tracks, col, mcParticles, mcMothers, mcPartonicMothers);
    }
  };
  PROCESS_SWITCH(FemtoTwotrackresonanceQa, processPhisMc, "Process Phis with MC information", false);

  void processRho0sMc(FilteredFemtoCollisionWithLabel const& col, o2::aod::FMcCols const& mcCols, FemtoRho0sWithLabel const& /*rho0s*/, FemtoTracksWithLabel const& tracks,
                      FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    auto rho0Slice = rho0WithLabelPartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (rho0Slice.size() == 0) {
      return;
    }
    colHistManager.fill<modes::Mode::kReco_Qa_Mc>(col, mcCols);
    for (auto const& rho0 : rho0Slice) {
      rho0HistManager.fill<modes::Mode::kReco_Qa_Mc>(rho0, tracks, col, mcParticles, mcMothers, mcPartonicMothers);
    }
  };
  PROCESS_SWITCH(FemtoTwotrackresonanceQa, processRho0sMc, "Process Rho0s with MC information", false);

  void processKstar0sMc(FilteredFemtoCollisionWithLabel const& col, o2::aod::FMcCols const& mcCols, FemtoKstar0sWithLabel const& /*kstar0s*/, FemtoTracksWithLabel const& tracks,
                        FemtoMcParticlesWithLabel const& mcParticles, o2::aod::FMcMothers const& mcMothers, o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    auto kstar0Slice = kstar0WithLabelPartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (kstar0Slice.size() == 0) {
      return;
    }
    colHistManager.fill<modes::Mode::kReco_Qa_Mc>(col, mcCols);
    for (auto const& kstar0 : kstar0Slice) {
      kstar0HistManager.fill<modes::Mode::kReco_Qa_Mc>(kstar0, tracks, col, mcParticles, mcMothers, mcPartonicMothers);
    }
  };
  PROCESS_SWITCH(FemtoTwotrackresonanceQa, processKstar0sMc, "Process Kstar0s with MC information", false);
};

o2::framework::WorkflowSpec defineDataProcessing(o2::framework::ConfigContext const& context)
{
  o2::framework::WorkflowSpec workflow{
    adaptAnalysisTask<FemtoTwotrackresonanceQa>(context),
  };
  return workflow;
}
