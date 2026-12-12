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

/// \file femtoProducerResonances.cxx
/// \brief Tasks that produces femto tables for all resonances
/// \author Anton Riedel, TU München, anton.riedel@tum.de

#include "PWGCF/Femto/Core/collisionBuilder.h"
#include "PWGCF/Femto/Core/collisionHistManager.h"
#include "PWGCF/Femto/Core/modes.h"
#include "PWGCF/Femto/Core/partitions.h"
#include "PWGCF/Femto/Core/trackBuilder.h"
#include "PWGCF/Femto/Core/twoTrackResonanceBuilder.h"
#include "PWGCF/Femto/DataModel/FemtoTables.h"

#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/runDataProcessing.h>

using namespace o2::analysis::femto;

struct FemtoProducerResonances {

  using FemtoCollisions = o2::soa::Join<o2::aod::FCols, o2::aod::FColMasks>;
  using FilteredFemtoCollisions = o2::soa::Filtered<FemtoCollisions>;
  using FilteredFemtoCollision = FilteredFemtoCollisions::iterator;

  using FemtoTracks = o2::soa::Join<o2::aod::FTracks, o2::aod::FTrackMasks>;
  using FemtoTracksWithLabel = o2::soa::Join<FemtoTracks, o2::aod::FTrackLabels>;
  using FemtoMcParticlesWithLabel = o2::soa::Join<o2::aod::FMcParticles, o2::aod::FMcMotherLabels>;

  o2::framework::SliceCache cache;

  // setup collisions
  collisionbuilder::ConfCollisionSelection collisionSelection;
  o2::framework::expressions::Filter collisionFilter = MAKE_COLLISION_FILTER(collisionSelection);
  colhistmanager::ConfCollisionBinning confCollisionBinning;

  // setup for resonance daughter tracks
  trackbuilder::ConfPionPlusSelection confPionPlusSelection;
  o2::framework::Partition<FemtoTracks> pionPlusPartition = MAKE_RESONANCE_DAUGHTER_PARTITION(confPionPlusSelection);

  trackbuilder::ConfPionMinusSelection confPionMinusSelection;
  o2::framework::Partition<FemtoTracks> pionMinusPartition = MAKE_RESONANCE_DAUGHTER_PARTITION(confPionMinusSelection);

  trackbuilder::ConfKaonPlusSelection confKaonPlusSelection;
  o2::framework::Partition<FemtoTracks> kaonPlusPartition = MAKE_RESONANCE_DAUGHTER_PARTITION(confKaonPlusSelection);

  trackbuilder::ConfKaonMinusSelection confKaonMinusSelection;
  o2::framework::Partition<FemtoTracks> kaonMinusPartition = MAKE_RESONANCE_DAUGHTER_PARTITION(confKaonMinusSelection);

  o2::framework::Preslice<FemtoTracks> perColtracks = o2::aod::femtobase::stored::fColId;

  // same daughter selections on the labelled tracks, for mc processing
  o2::framework::Partition<FemtoTracksWithLabel> pionPlusWithLabelPartition = MAKE_RESONANCE_DAUGHTER_PARTITION(confPionPlusSelection);
  o2::framework::Partition<FemtoTracksWithLabel> pionMinusWithLabelPartition = MAKE_RESONANCE_DAUGHTER_PARTITION(confPionMinusSelection);
  o2::framework::Partition<FemtoTracksWithLabel> kaonPlusWithLabelPartition = MAKE_RESONANCE_DAUGHTER_PARTITION(confKaonPlusSelection);
  o2::framework::Partition<FemtoTracksWithLabel> kaonMinusWithLabelPartition = MAKE_RESONANCE_DAUGHTER_PARTITION(confKaonMinusSelection);

  // resonance filters
  twotrackresonancebuilder::ConfRhoFilters confRhoFilter;
  twotrackresonancebuilder::ConfPhiFilters confPhiFilter;
  twotrackresonancebuilder::ConfKstarFilters confKstarFilter;

  // resonance builders
  twotrackresonancebuilder::ConfTwoTrackResonanceTables confTwoTrackResonanceTables;
  twotrackresonancebuilder::TwoTrackResonanceBuilderProducts twoTrackResonanceBuilderProducts;
  twotrackresonancebuilder::TwoTrackResonanceBuilder<modes::TwoTrackResonance::kRho0> rho0Builder;
  twotrackresonancebuilder::TwoTrackResonanceBuilder<modes::TwoTrackResonance::kPhi> phiBuilder;
  twotrackresonancebuilder::TwoTrackResonanceBuilder<modes::TwoTrackResonance::kKstar0> kstar0Builder;
  twotrackresonancebuilder::TwoTrackResonanceBuilder<modes::TwoTrackResonance::kKstar0Bar> kstar0BarBuilder;

  void init(o2::framework::InitContext& context)
  {
    // the data and the mc process of a species write the same tables, so only one of them can run
    if ((doprocessRho0 && doprocessRho0Mc) || (doprocessPhi && doprocessPhiMc) || (doprocessKstar0 && doprocessKstar0Mc)) {
      LOG(fatal) << "The data and the mc process of a resonance are mutually exclusive. Disable the data process when processing mc. Breaking...";
    }
    // init builders
    rho0Builder.init(confRhoFilter, confPionPlusSelection, confPionMinusSelection, confTwoTrackResonanceTables, context);
    phiBuilder.init(confPhiFilter, confKaonPlusSelection, confKaonMinusSelection, confTwoTrackResonanceTables, context);
    kstar0Builder.init(confKstarFilter, confKaonPlusSelection, confPionMinusSelection, confTwoTrackResonanceTables, context);
    kstar0BarBuilder.init(confKstarFilter, confPionPlusSelection, confKaonMinusSelection, confTwoTrackResonanceTables, context);
  }

  // proccess functions
  void processRho0(FilteredFemtoCollision const& col, FemtoTracks const& tracks)
  {
    rho0Builder.fillResonances(col, twoTrackResonanceBuilderProducts, pionPlusPartition, pionMinusPartition, tracks, cache);
  }
  PROCESS_SWITCH(FemtoProducerResonances, processRho0, "Build Rho0 candidates", true);

  void processPhi(FilteredFemtoCollision const& col, FemtoTracks const& tracks)
  {
    phiBuilder.fillResonances(col, twoTrackResonanceBuilderProducts, kaonPlusPartition, kaonMinusPartition, tracks, cache);
  }
  PROCESS_SWITCH(FemtoProducerResonances, processPhi, "Build Phi candidates", true);

  void processKstar0(FilteredFemtoCollision const& col, FemtoTracks const& tracks)
  {
    kstar0Builder.fillResonances(col, twoTrackResonanceBuilderProducts, kaonPlusPartition, pionMinusPartition, tracks, cache);
    kstar0BarBuilder.fillResonances(col, twoTrackResonanceBuilderProducts, pionPlusPartition, kaonMinusPartition, tracks, cache);
  }
  PROCESS_SWITCH(FemtoProducerResonances, processKstar0, "Build Kstar0/Kstar0bar candidates", true);

  // mc: also write the labels, pointing to the common mc mother of the daughters
  void processRho0Mc(FilteredFemtoCollision const& col, FemtoTracksWithLabel const& tracks, FemtoMcParticlesWithLabel const& mcParticles)
  {
    rho0Builder.fillMcResonances(col, twoTrackResonanceBuilderProducts, pionPlusWithLabelPartition, pionMinusWithLabelPartition, tracks, mcParticles, cache);
  }
  PROCESS_SWITCH(FemtoProducerResonances, processRho0Mc, "Build Rho0 candidates with mc labels", false);

  void processPhiMc(FilteredFemtoCollision const& col, FemtoTracksWithLabel const& tracks, FemtoMcParticlesWithLabel const& mcParticles)
  {
    phiBuilder.fillMcResonances(col, twoTrackResonanceBuilderProducts, kaonPlusWithLabelPartition, kaonMinusWithLabelPartition, tracks, mcParticles, cache);
  }
  PROCESS_SWITCH(FemtoProducerResonances, processPhiMc, "Build Phi candidates with mc labels", false);

  void processKstar0Mc(FilteredFemtoCollision const& col, FemtoTracksWithLabel const& tracks, FemtoMcParticlesWithLabel const& mcParticles)
  {
    kstar0Builder.fillMcResonances(col, twoTrackResonanceBuilderProducts, kaonPlusWithLabelPartition, pionMinusWithLabelPartition, tracks, mcParticles, cache);
    kstar0BarBuilder.fillMcResonances(col, twoTrackResonanceBuilderProducts, pionPlusWithLabelPartition, kaonMinusWithLabelPartition, tracks, mcParticles, cache);
  }
  PROCESS_SWITCH(FemtoProducerResonances, processKstar0Mc, "Build Kstar0/Kstar0bar candidates with mc labels", false);
};

o2::framework::WorkflowSpec defineDataProcessing(o2::framework::ConfigContext const& context)
{
  o2::framework::WorkflowSpec workflow{adaptAnalysisTask<FemtoProducerResonances>(context)};
  return workflow;
}
