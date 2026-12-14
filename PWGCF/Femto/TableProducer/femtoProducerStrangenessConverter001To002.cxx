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

/// \file femtoProducerStrangenessConverter001To002.cxx
/// \brief Converts derived data with daughters stored in the track table (FLambdas_001, FK0shorts_001, FXis_001, FOmegas_001)
///        to the layout with a dedicated daughter table and decay tables
/// \author Anton Riedel, TU München, anton.riedel@tum.de
///
/// The old tables only store the indices of the daughter tracks, so the decay tables are rebuilt from the daughter tracks:
/// - FDaughters gets one row per track of the dataframe, pointing to that track, so FDaughters row i is track row i and the
///   old daughter indices can be used directly. Every daughter is therefore stored once, as required by the pair cleaning.
/// - the rest frame angles are computed from the daughter momenta stored in the track table (momenta at the primary vertex)
/// - the decay vertices are not stored in the old tables and are set to the primary vertex, so the close pair rejection
///   propagates the daughters from the primary vertex, as it did with the old tables
/// - FDaughterExtras and the daughter PID tables can not be rebuilt, so daughter QA is not available for converted data
/// - for mc, FDaughterLabels is a copy of FTrackLabels (daughter row i is track row i)

#include "PWGCF/Femto/Core/decayKinematics.h"
#include "PWGCF/Femto/DataModel/FemtoTables.h"

#include <CommonConstants/PhysicsConstants.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/runDataProcessing.h>

#include <cstdint>

using namespace o2::analysis::femto;

struct FemtoProducerStrangenessConverter001To002 {
  o2::framework::Produces<o2::aod::FDaughters_001> producedDaughters;
  o2::framework::Produces<o2::aod::FDaughterLabels_001> producedDaughterLabels;
  o2::framework::Produces<o2::aod::FLambdas_002> producedLambdas;
  o2::framework::Produces<o2::aod::FLambdaDecays_001> producedLambdaDecays;
  o2::framework::Produces<o2::aod::FK0shorts_002> producedK0shorts;
  o2::framework::Produces<o2::aod::FK0shortDecays_001> producedK0shortDecays;
  o2::framework::Produces<o2::aod::FXis_002> producedXis;
  o2::framework::Produces<o2::aod::FXiDecays_001> producedXiDecays;
  o2::framework::Produces<o2::aod::FOmegas_002> producedOmegas;
  o2::framework::Produces<o2::aod::FOmegaDecays_001> producedOmegaDecays;

  template <typename T>
  static decaykinematics::Vec3 momentum(T const& track)
  {
    return {track.px(), track.py(), track.pz()};
  }

  // one daughter row per track, so the daughter row of a track has the same index as the track
  void processDaughters(o2::aod::FTracks const& tracks)
  {
    for (const auto& track : tracks) {
      producedDaughters(static_cast<int32_t>(track.index()));
    }
  }
  PROCESS_SWITCH(FemtoProducerStrangenessConverter001To002, processDaughters, "Produce FDaughters (needed by all other process functions)", true);

  // mc: daughter row i is track row i, so the labels of the tracks are the labels of the daughters
  void processDaughterLabels(o2::aod::FTrackLabels::iterator const& trackLabel)
  {
    producedDaughterLabels(trackLabel.fMcParticleId());
  }
  PROCESS_SWITCH(FemtoProducerStrangenessConverter001To002, processDaughterLabels, "Produce FDaughterLabels from FTrackLabels (mc)", false);

  void processLambdas(o2::aod::FLambdas_001 const& lambdas, o2::aod::FTracks const& tracks)
  {
    for (const auto& lambda : lambdas) {
      const auto posDaughter = tracks.rawIteratorAt(lambda.posDauId() - tracks.offset());
      const auto negDaughter = tracks.rawIteratorAt(lambda.negDauId() - tracks.offset());
      // Lambda -> p pi-, AntiLambda -> pi+ antiproton
      const bool isMatter = lambda.signedPt() > 0.f;
      const double mPos = isMatter ? o2::constants::physics::MassProton : o2::constants::physics::MassPionCharged;
      const double mNeg = isMatter ? o2::constants::physics::MassPionCharged : o2::constants::physics::MassProton;
      const auto angles = decaykinematics::computeRestFrameAngles(momentum(posDaughter), momentum(negDaughter), mPos, mNeg);
      producedLambdas(lambda.fColId(), lambda.signedPt(), lambda.eta(), lambda.phi(), lambda.mass());
      producedLambdaDecays(angles.thetaStar, angles.psiStar, 0.f, 0.f, 0.f, lambda.posDauId(), lambda.negDauId());
    }
  }
  PROCESS_SWITCH(FemtoProducerStrangenessConverter001To002, processLambdas, "Convert FLambdas_001", false);

  void processK0shorts(o2::aod::FK0shorts_001 const& k0shorts, o2::aod::FTracks const& tracks)
  {
    for (const auto& k0short : k0shorts) {
      const auto posDaughter = tracks.rawIteratorAt(k0short.posDauId() - tracks.offset());
      const auto negDaughter = tracks.rawIteratorAt(k0short.negDauId() - tracks.offset());
      const auto angles = decaykinematics::computeRestFrameAngles(momentum(posDaughter), momentum(negDaughter),
                                                                  o2::constants::physics::MassPionCharged, o2::constants::physics::MassPionCharged);
      producedK0shorts(k0short.fColId(), k0short.pt(), k0short.eta(), k0short.phi(), k0short.mass());
      producedK0shortDecays(angles.thetaStar, angles.psiStar, 0.f, 0.f, 0.f, k0short.posDauId(), k0short.negDauId());
    }
  }
  PROCESS_SWITCH(FemtoProducerStrangenessConverter001To002, processK0shorts, "Convert FK0shorts_001", false);

  /// same conventions as the cascade builder: bachelor angles in the cascade rest frame (with the PDG Lambda mass),
  /// Lambda mass and angles of the positive Lambda daughter in the Lambda rest frame
  template <typename T1, typename T2, typename T3>
  void fillCascadeDecay(T1 const& cascade, T2 const& tracks, double mBachelor, T3& decayTable)
  {
    const auto bachelor = tracks.rawIteratorAt(cascade.bachelorId() - tracks.offset());
    const auto posDaughter = tracks.rawIteratorAt(cascade.posDauId() - tracks.offset());
    const auto negDaughter = tracks.rawIteratorAt(cascade.negDauId() - tracks.offset());
    // Xi-/Omega- -> Lambda (p pi-), Xi+/Omega+ -> AntiLambda (pi+ antiproton)
    const bool isMatter = cascade.signedPt() < 0.f;
    const double mPos = isMatter ? o2::constants::physics::MassProton : o2::constants::physics::MassPionCharged;
    const double mNeg = isMatter ? o2::constants::physics::MassPionCharged : o2::constants::physics::MassProton;
    const auto pPos = momentum(posDaughter);
    const auto pNeg = momentum(negDaughter);
    const decaykinematics::Vec3 pLambda = {pPos[0] + pNeg[0], pPos[1] + pNeg[1], pPos[2] + pNeg[2]};
    const auto angles = decaykinematics::computeRestFrameAngles(momentum(bachelor), pLambda, mBachelor, o2::constants::physics::MassLambda);
    const auto v0Angles = decaykinematics::computeRestFrameAngles(pPos, pNeg, mPos, mNeg);
    const auto v0Mass = static_cast<float>(decaykinematics::invariantMass(pPos, pNeg, mPos, mNeg));
    decayTable(angles.thetaStar, angles.psiStar, 0.f, 0.f, 0.f,
               v0Mass, v0Angles.thetaStar, v0Angles.psiStar, 0.f, 0.f, 0.f,
               cascade.bachelorId(), cascade.posDauId(), cascade.negDauId());
  }

  void processXis(o2::aod::FXis_001 const& xis, o2::aod::FTracks const& tracks)
  {
    for (const auto& xi : xis) {
      producedXis(xi.fColId(), xi.signedPt(), xi.eta(), xi.phi(), xi.mass());
      fillCascadeDecay(xi, tracks, o2::constants::physics::MassPionCharged, producedXiDecays);
    }
  }
  PROCESS_SWITCH(FemtoProducerStrangenessConverter001To002, processXis, "Convert FXis_001", false);

  void processOmegas(o2::aod::FOmegas_001 const& omegas, o2::aod::FTracks const& tracks)
  {
    for (const auto& omega : omegas) {
      producedOmegas(omega.fColId(), omega.signedPt(), omega.eta(), omega.phi(), omega.mass());
      fillCascadeDecay(omega, tracks, o2::constants::physics::MassKaonCharged, producedOmegaDecays);
    }
  }
  PROCESS_SWITCH(FemtoProducerStrangenessConverter001To002, processOmegas, "Convert FOmegas_001", false);
};

o2::framework::WorkflowSpec defineDataProcessing(o2::framework::ConfigContext const& context)
{
  o2::framework::WorkflowSpec workflow{adaptAnalysisTask<FemtoProducerStrangenessConverter001To002>(context)};
  return workflow;
}
