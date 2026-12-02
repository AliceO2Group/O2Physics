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

/// \file femtoPairTrackTwoTrackTwoPhotonResonance.cxx
/// \brief Task that computes correlation between tracks and resonances decaying into two tracks and a two photon resonance (omega)
/// \author Anton Riedel, TU München, anton.riedel@cern.ch
/// \author Nils Konert, TU München, nils.fabian.konert@cern.ch

#include "PWGCF/Femto/Core/closePairRejection.h"
#include "PWGCF/Femto/Core/collisionBuilder.h"
#include "PWGCF/Femto/Core/collisionHistManager.h"
#include "PWGCF/Femto/Core/modes.h"
#include "PWGCF/Femto/Core/pairBuilder.h"
#include "PWGCF/Femto/Core/pairCleaner.h"
#include "PWGCF/Femto/Core/pairHistManager.h"
#include "PWGCF/Femto/Core/partitions.h"
#include "PWGCF/Femto/Core/photonHistManager.h"
#include "PWGCF/Femto/Core/trackBuilder.h"
#include "PWGCF/Femto/Core/trackHistManager.h"
#include "PWGCF/Femto/Core/twoPhotonResonanceHistManager.h"
#include "PWGCF/Femto/Core/twoTrackTwoPhotonResonanceBuilder.h"
#include "PWGCF/Femto/Core/twoTrackTwoPhotonResonanceHistManager.h"
#include "PWGCF/Femto/DataModel/FemtoTables.h"

#include <Framework/ASoA.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/BinningPolicy.h>
#include <Framework/Configurable.h>
#include <Framework/Expressions.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/InitContext.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <string>
#include <vector>

using namespace o2::analysis::femto;

struct FemtoPairTrackTwoTrackTwoPhotonResonance {

  // setup tables
  using Collisions = o2::soa::Join<o2::aod::FCols, o2::aod::FColMasks>;
  using Collision = Collisions::iterator;

  using FilteredCollisions = o2::soa::Filtered<Collisions>;
  using FilteredCollision = FilteredCollisions::iterator;

  using FemtoOmegaMesons = o2::soa::Join<o2::aod::FOmegaMesons, o2::aod::FOmegaMesonMasks>;
  using FemtoTracks = o2::soa::Join<o2::aod::FTracks, o2::aod::FTrackMasks>;
  using FemtoPi0s = o2::soa::Join<o2::aod::FPi0s, o2::aod::FPi0Masks>;
  using FemtoPhotons = o2::soa::Join<o2::aod::FPhotons, o2::aod::FPhotonMasks>;

  o2::framework::SliceCache cache;

  // setup collisions
  collisionbuilder::ConfCollisionSelection collisionSelection;
  o2::framework::expressions::Filter collisionFilter = MAKE_COLLISION_FILTER(collisionSelection);
  colhistmanager::ConfCollisionBinning confCollisionBinning;

  // setup tracks
  trackbuilder::ConfTrackSelection1 trackSelection;
  trackhistmanager::ConfTrackBinning1 confTrackBinning;
  o2::framework::Partition<FemtoTracks> trackPartition = MAKE_TRACK_PARTITION(trackSelection);
  o2::framework::Preslice<FemtoTracks> perColTracks = o2::aod::femtobase::stored::fColId;

  // setup Resonance (for now just omega meson)
  twotracktwophotonresonancebuilder::ConfOmegaMesonSelection1 confOmegaMesonSelection;
  twotracktwophotonresonancehistmanager::ConfOmegaMesonBinning confOmegaMesonBinning;
  o2::framework::Partition<FemtoOmegaMesons> omegaMesonPartition = MAKE_TWOTRACKTWOPHOTONRESONANCE_PARTITION(confOmegaMesonSelection);
  o2::framework::Preslice<FemtoOmegaMesons> perColOmegaMesons = o2::aod::femtobase::stored::fColId;

  // setup for charged daughters of Resonance
  trackhistmanager::ConfResonancePosDauBinning confPosDauBinning;
  trackhistmanager::ConfResonanceNegDauBinning confNegDauBinning;
  trackhistmanager::ConfResonancePosDauQaBinning confPosDauQaBinning;
  trackhistmanager::ConfResonanceNegDauQaBinning confNegDauQaBinning;

  // setup for photon daughters of neutral daughter (unordered, no pos/neg or species asymmetry)
  photonhistmanager::ConfPhotonBinning confPhotonDauBinning;
  photonhistmanager::ConfPhotonQaBinning confPhotonDauQaBinning;

  // setup for neutral daughter of resonance (for omega meson: pi0)
  twophotonresonancehistmanager::ConfPi0Binning confPi0Binning;
  // twophotonresonancebuilder::ConfPi0Selection pi0Selection;
  // o2::framework::Partition<FemtoPi0s> pi0Partition = MAKE_TWOPHOTONRESONANCE_PARTITION(confPi0Selection);
  // o2::framework::Preslice<FemtoPi0s> perColPi0s = o2::aod::femtobase::stored::fColId;

  // setup pairs
  pairhistmanager::ConfPairBinning confPairBinning;
  pairhistmanager::ConfPairCuts confPairCuts;
  paircleaner::ConfPairCleanerBinning confPairCleaner;

  // setup for track-omega pairs
  pairbuilder::PairTrackTwoTrackTwoPhotonResonanceBuilder<
    trackhistmanager::PrefixTrack1Se,
    twotracktwophotonresonancehistmanager::PrefixOmegaMesonSe,
    trackhistmanager::PrefixResonancePosDaughterSe,
    trackhistmanager::PrefixResonanceNegDaughterSe,
    twotracktwophotonresonancehistmanager::PrefixOmegaMesonNeutralDauSe,
    twotracktwophotonresonancehistmanager::PrefixOmegaMesonNeutralDauPhotonDau1Se,
    twotracktwophotonresonancehistmanager::PrefixOmegaMesonNeutralDauPhotonDau2Se,
    trackhistmanager::PrefixTrack1Me,
    twotracktwophotonresonancehistmanager::PrefixOmegaMesonMe,
    trackhistmanager::PrefixResonancePosDaughterMe,
    trackhistmanager::PrefixResonanceNegDaughterMe,
    twotracktwophotonresonancehistmanager::PrefixOmegaMesonNeutralDauMe,
    twotracktwophotonresonancehistmanager::PrefixOmegaMesonNeutralDauPhotonDau1Me,
    twotracktwophotonresonancehistmanager::PrefixOmegaMesonNeutralDauPhotonDau2Me,
    pairhistmanager::PrefixTrackOmegaMesonSe,
    pairhistmanager::PrefixTrackOmegaMesonMe,
    closepairrejection::PrefixTrackTwoTrackTwoPhotonResonanceSe,
    closepairrejection::PrefixTrackTwoTrackTwoPhotonResonanceMe,
    modes::TwoTrackTwoPhotonResonance::kOmegaMeson,
    modes::TwoPhotonResonance::kPi0>
    pairTrackOmegaMesonBuilder;

  // setup mixing
  std::vector<double> defaultVtxBins{10, -10, 10};
  std::vector<double> defaultMultBins{50, 0, 200};
  std::vector<double> defaultCentBins{10, 0, 100};
  o2::framework::ColumnBinningPolicy<o2::aod::femtocollisions::PosZ, o2::aod::femtocollisions::Mult> mixBinsVtxMult{{defaultVtxBins, defaultMultBins}};
  o2::framework::ColumnBinningPolicy<o2::aod::femtocollisions::PosZ, o2::aod::femtocollisions::Cent> mixBinsVtxCent{{defaultVtxBins, defaultCentBins}};
  o2::framework::ColumnBinningPolicy<o2::aod::femtocollisions::PosZ, o2::aod::femtocollisions::Mult, o2::aod::femtocollisions::Cent> mixBinsVtxMultCent{{defaultVtxBins, defaultMultBins, defaultCentBins}};
  pairhistmanager::ConfMixing confMixing;

  o2::framework::HistogramRegistry hRegistry{"FemtoTrackTwoTrackTwoPhotonResonance", {}, o2::framework::OutputObjHandlingPolicy::AnalysisObject};

  // setup cpr (no-op for two-photon resonances: PCM photon daughters are not indexed into the track
  // table, so there is no trajectory to compare against a track's -- see closePairRejection.h)
  closepairrejection::ConfCprTrackTwoTrackTwoPhotonResonanceDaughter confCpr;

  void init(o2::framework::InitContext&)
  {
    // setup columnpolicy for binning
    // default values are used during instantiation, so we need to explicity update them here
    mixBinsVtxMult = {{confMixing.vtxBins.value, confMixing.multBins.value}};
    mixBinsVtxCent = {{confMixing.vtxBins.value, confMixing.centBins.value}};
    mixBinsVtxMultCent = {{confMixing.vtxBins.value, confMixing.multBins.value, confMixing.centBins.value}};

    // setup histograms
    auto colHistSpec = colhistmanager::makeColHistSpecMap(confCollisionBinning);
    auto trackHistSpec = trackhistmanager::makeTrackHistSpecMap(confTrackBinning);
    auto posDauSpec = trackhistmanager::makeTrackHistSpecMap(confPosDauBinning);
    auto negDauSpec = trackhistmanager::makeTrackHistSpecMap(confNegDauBinning);
    auto photonHistSpec = photonhistmanager::makePhotonHistSpecMap(confPhotonDauBinning);
    auto cprHistSpec = closepairrejection::makeCprHistSpecMap(confCpr);
    auto pairCleanerHistSpec = paircleaner::makePairCleanerHistSpecMap(confPairCleaner);

    // setup for omega meson
    if (doprocessOmegaMesonSameEvent || doprocessOmegaMesonMixedEvent) {
      auto omegaMesonHistSpec = twotracktwophotonresonancehistmanager::makeTwoTrackTwoPhotonResonanceHistSpecMap(confOmegaMesonBinning);
      auto pi0HistSpec = twophotonresonancehistmanager::makeTwoPhotonResonanceHistSpecMap(confPi0Binning);
      auto pairTrackOmegaMesonHistSpec = pairhistmanager::makePairHistSpecMap(confPairBinning, confMixing);

      // Noch nicht angepasst:
      pairTrackOmegaMesonBuilder.init<modes::Mode::kSe_Reco,
                                      modes::Mode::kMe_Reco>(&hRegistry,
                                                             confCollisionBinning,
                                                             trackSelection,
                                                             confOmegaMesonSelection,
                                                             confCpr,
                                                             confMixing,
                                                             confPairBinning,
                                                             confPairCuts,
                                                             confPhotonDauQaBinning,
                                                             confNegDauQaBinning,
                                                             confPosDauQaBinning,
                                                             posDauSpec,
                                                             negDauSpec,
                                                             photonHistSpec,
                                                             pi0HistSpec,
                                                             colHistSpec,
                                                             trackHistSpec,
                                                             omegaMesonHistSpec,
                                                             pairTrackOmegaMesonHistSpec,
                                                             cprHistSpec,
                                                             pairCleanerHistSpec);
    }

    hRegistry.print();
  };

  void processOmegaMesonSameEvent(FilteredCollision const& col, FemtoTracks const& tracks, FemtoOmegaMesons const& /*omegaMesons*/, FemtoPi0s const& pi0s, FemtoPhotons const& photons)
  {
    pairTrackOmegaMesonBuilder.processSameEvent<modes::Mode::kSe_Reco>(col, trackPartition, omegaMesonPartition, tracks, pi0s, photons, cache);
  }
  PROCESS_SWITCH(FemtoPairTrackTwoTrackTwoPhotonResonance, processOmegaMesonSameEvent, "Enable same event processing for tracks and omega mesons", true);

  void processOmegaMesonMixedEvent(FilteredCollisions const& cols, FemtoTracks const& tracks, FemtoOmegaMesons const& /*omegaMesons*/, FemtoPi0s const& pi0s, FemtoPhotons const& photons)
  {
    pairTrackOmegaMesonBuilder.processMixedEvent<modes::Mode::kMe_Reco>(cols, tracks, trackPartition, omegaMesonPartition, pi0s, photons, cache, mixBinsVtxMult, mixBinsVtxCent, mixBinsVtxMultCent);
  }
  PROCESS_SWITCH(FemtoPairTrackTwoTrackTwoPhotonResonance, processOmegaMesonMixedEvent, "Enable mixed event processing for tracks and omega mesons", true);
};

o2::framework::WorkflowSpec defineDataProcessing(o2::framework::ConfigContext const& context)
{
  o2::framework::WorkflowSpec workflow{
    adaptAnalysisTask<FemtoPairTrackTwoTrackTwoPhotonResonance>(context),
  };
  return workflow;
}
