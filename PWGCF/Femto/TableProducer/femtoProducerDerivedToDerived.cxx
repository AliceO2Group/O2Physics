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

/// \file femtoProducerDerivedToDerived.cxx
/// \brief Tasks that produces the femto tables from derived data
/// \author Anton Riedel, TU München, anton.riedel@tum.de

#include "PWGCF/Femto/Core/cascadeBuilder.h"
#include "PWGCF/Femto/Core/collisionBuilder.h"
#include "PWGCF/Femto/Core/kinkBuilder.h"
#include "PWGCF/Femto/Core/mcBuilder.h"
#include "PWGCF/Femto/Core/partitions.h"
#include "PWGCF/Femto/Core/trackBuilder.h"
#include "PWGCF/Femto/Core/twoTrackResonanceBuilder.h"
#include "PWGCF/Femto/Core/v0Builder.h"
#include "PWGCF/Femto/DataModel/FemtoTables.h"

#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/Expressions.h>
#include <Framework/InitContext.h>
#include <Framework/runDataProcessing.h>

using namespace o2::analysis::femto;

// kept outside the task struct on purpose: the struct is reflected via a brace-decomposition
// mechanism capped at 100 direct data members (see o2::framework::PresliceGroup for the same
// concern applied to Preslice members below); type aliases don't need to live inside the struct
// at all, so moving them here keeps that budget free for actual data members.
namespace femtotables
{
using FemtoCollisions = o2::soa::Join<o2::aod::FCols, o2::aod::FColMasks>;

using FilteredFemtoCollisions = o2::soa::Filtered<FemtoCollisions>;
using FilteredFemtoCollision = FilteredFemtoCollisions::iterator;

// opt-in: carries the collision's event-shape columns (Qvec/EventPlaneAngle) through to the
// re-written output -- needs the upstream producer's CollisionTables.produceShapes enabled
using FemtoCollisionsWithEventShape = o2::soa::Join<FemtoCollisions, o2::aod::FColShapes>;
using FilteredFemtoCollisionsWithEventShape = o2::soa::Filtered<FemtoCollisionsWithEventShape>;
using FilteredFemtoCollisionWithEventShape = FilteredFemtoCollisionsWithEventShape::iterator;

using FemtoMcCollisions = o2::soa::Join<FemtoCollisions, o2::aod::FColLabels>;
using FilteredFemtoMcCollisions = o2::soa::Filtered<FemtoMcCollisions>;

using FemtoTracks = o2::soa::Join<o2::aod::FTracks, o2::aod::FTrackMasks>;
using FemtoTracksWithMass = o2::soa::Join<FemtoTracks, o2::aod::FTrackMass>;
// opt-in: carries the packed purity tables and FTrackDcas through to the re-written output --
// needs the upstream producer's TrackTables.produceItsPurity/produceTpcPurity/produceTofPurity/produceTrackDcas enabled
using FemtoTracksWithFitVars = o2::soa::Join<FemtoTracks, o2::aod::FItsPurity, o2::aod::FTpcPurity, o2::aod::FTofPurity, o2::aod::FTrackDcas>;
using FemtoLambdas = o2::soa::Join<o2::aod::FLambdas, o2::aod::FLambdaMasks, o2::aod::FLambdaDecays>;
// opt-in: carries the lambda's own fraction table through to the re-written output --
// needs the upstream producer's V0Tables.produceLambdaFrac enabled
using FemtoLambdasWithFitVars = o2::soa::Join<FemtoLambdas, o2::aod::FLambdaFrac>;
using FemtoK0shorts = o2::soa::Join<o2::aod::FK0shorts, o2::aod::FK0shortMasks, o2::aod::FK0shortDecays>;
using FemtoRho0s = o2::soa::Join<o2::aod::FRho0s, o2::aod::FRho0Masks>;
using FemtoPhis = o2::soa::Join<o2::aod::FPhis, o2::aod::FPhiMasks>;
using FemtoXis = o2::soa::Join<o2::aod::FXis, o2::aod::FXiMasks, o2::aod::FXiDecays>;
// opt-in: carries the xi's own fraction table through to the re-written output --
// needs the upstream producer's CascadeTables.produceXiFrac enabled
using FemtoXisWithFitVars = o2::soa::Join<FemtoXis, o2::aod::FXiFrac>;
using FemtoOmegas = o2::soa::Join<o2::aod::FOmegas, o2::aod::FOmegaMasks, o2::aod::FOmegaDecays>;
// opt-in: carries the omega's own fraction table through to the re-written output --
// needs the upstream producer's CascadeTables.produceOmegaFrac enabled
using FemtoOmegasWithFitVars = o2::soa::Join<FemtoOmegas, o2::aod::FOmegaFrac>;
using FemtoSigma = o2::soa::Join<o2::aod::FSigmas, o2::aod::FSigmaMasks, o2::aod::FSigmaDecays>;
using FemtoSigmaPlus = o2::soa::Join<o2::aod::FSigmaPlus, o2::aod::FSigmaPlusMasks, o2::aod::FSigmaPlusDecays>;
using FemtoSigmaPlusExtended = o2::soa::Join<FemtoSigmaPlus, o2::aod::FSigmaPlusExtras>;
using FemtoSigmaExtendedWithTof = o2::soa::Join<FemtoSigma, o2::aod::FSigmaExtras, o2::aod::FSigmaTofPids>;
using FemtoSigmaPlusExtendedWithTof = o2::soa::Join<FemtoSigmaPlusExtended, o2::aod::FSigmaPlusTofPids>;
using FemtoSigmaPlusPcm = o2::soa::Join<o2::aod::FSigmaPlusPcm, o2::aod::FSigmaPlusPcmMasks, o2::aod::FSigmaPlusPcmMlScores, o2::aod::FSigmaPlusPcmDecays>;
using FemtoSigmaPlusPcmExtended = o2::soa::Join<FemtoSigmaPlusPcm, o2::aod::FSigmaPlusPcmExtras>;

using FemtoMcTracks = o2::soa::Join<FemtoTracks, o2::aod::FTrackLabels>;
// opt-in: carries the packed purity tables and FTrackDcas through to the re-written MC output --
// needs the upstream producer's TrackTables.produceItsPurity/produceTpcPurity/produceTofPurity/produceTrackDcas enabled
using FemtoMcTracksWithFitVars = o2::soa::Join<FemtoTracksWithFitVars, o2::aod::FTrackLabels>;
// daughters with their mc labels, copied in the mc processes
using FemtoMcDaughters = o2::soa::Join<o2::aod::FDaughters, o2::aod::FDaughterLabels>;
using FemtoMcLambdas = o2::soa::Join<FemtoLambdasWithFitVars, o2::aod::FLambdaLabels>;
using FemtoMcXis = o2::soa::Join<FemtoXisWithFitVars, o2::aod::FXiLabels>;
using FemtoMcSigma = o2::soa::Join<FemtoSigma, o2::aod::FSigmaLabels>;
using FemtoMcSigmaPlus = o2::soa::Join<FemtoSigmaPlus, o2::aod::FSigmaPlusLabels>;
using FemtoMcSigmaPlusExtended = o2::soa::Join<FemtoSigmaPlusExtended, o2::aod::FSigmaPlusLabels>;
using FemtoMcSigmaExtendedWithTof = o2::soa::Join<FemtoSigmaExtendedWithTof, o2::aod::FSigmaLabels>;
using FemtoMcSigmaPlusExtendedWithTof = o2::soa::Join<FemtoSigmaPlusExtendedWithTof, o2::aod::FSigmaPlusLabels>;
using FemtoMcSigmaPlusPcm = o2::soa::Join<FemtoSigmaPlusPcm, o2::aod::FSigmaPlusPcmLabels>;
using FemtoMcSigmaPlusPcmExtended = o2::soa::Join<FemtoSigmaPlusPcmExtended, o2::aod::FSigmaPlusPcmLabels>;
using FemtoMcParticles = o2::soa::Join<o2::aod::FMcParticles, o2::aod::FMcMotherLabels>;
} // namespace femtotables

struct FemtoProducerDerivedToDerived {

  o2::framework::SliceCache cache;

  // all fColId Preslice declarations, grouped into a single data member
  struct : public o2::framework::PresliceGroup {
    o2::framework::Preslice<femtotables::FemtoTracks> perColTracks = o2::aod::femtobase::stored::fColId;
    o2::framework::Preslice<femtotables::FemtoTracksWithMass> perColTracksWithMass = o2::aod::femtobase::stored::fColId;
    o2::framework::Preslice<femtotables::FemtoTracksWithFitVars> perColTracksWithFitVars = o2::aod::femtobase::stored::fColId;
    o2::framework::Preslice<femtotables::FemtoLambdas> perColLambdas = o2::aod::femtobase::stored::fColId;
    o2::framework::Preslice<femtotables::FemtoLambdasWithFitVars> perColLambdasWithFitVars = o2::aod::femtobase::stored::fColId;
    o2::framework::Preslice<femtotables::FemtoK0shorts> perColK0shorts = o2::aod::femtobase::stored::fColId;
    o2::framework::Preslice<femtotables::FemtoRho0s> perColRho0s = o2::aod::femtobase::stored::fColId;
    o2::framework::Preslice<femtotables::FemtoPhis> perColPhis = o2::aod::femtobase::stored::fColId;
    o2::framework::Preslice<femtotables::FemtoSigma> perColSigma = o2::aod::femtobase::stored::fColId;
    o2::framework::Preslice<femtotables::FemtoSigmaPlus> perColSigmaPlus = o2::aod::femtobase::stored::fColId;
    o2::framework::Preslice<femtotables::FemtoSigmaPlusPcm> perColSigmaPlusPcm = o2::aod::femtobase::stored::fColId;
    o2::framework::Preslice<femtotables::FemtoSigmaPlusPcmExtended> perColSigmaPlusPcmExtended = o2::aod::femtobase::stored::fColId;
    o2::framework::Preslice<femtotables::FemtoXis> perColXis = o2::aod::femtobase::stored::fColId;
    o2::framework::Preslice<femtotables::FemtoXisWithFitVars> perColXisWithFitVars = o2::aod::femtobase::stored::fColId;
    o2::framework::Preslice<femtotables::FemtoOmegas> perColOmegas = o2::aod::femtobase::stored::fColId;
    o2::framework::Preslice<femtotables::FemtoOmegasWithFitVars> perColOmegasWithFitVars = o2::aod::femtobase::stored::fColId;
    o2::framework::Preslice<femtotables::FemtoMcTracks> perColMcTracks = o2::aod::femtobase::stored::fColId;
    o2::framework::Preslice<femtotables::FemtoMcTracksWithFitVars> perColMcTracksWithFitVars = o2::aod::femtobase::stored::fColId;
    o2::framework::Preslice<femtotables::FemtoMcLambdas> perColMcLambdas = o2::aod::femtobase::stored::fColId;
    o2::framework::Preslice<femtotables::FemtoMcXis> perColMcXis = o2::aod::femtobase::stored::fColId;
    o2::framework::Preslice<femtotables::FemtoMcSigma> perColMcSigma = o2::aod::femtobase::stored::fColId;
    o2::framework::Preslice<femtotables::FemtoMcSigmaPlus> perColMcSigmaPlus = o2::aod::femtobase::stored::fColId;
    o2::framework::Preslice<femtotables::FemtoMcSigmaPlusPcm> perColMcSigmaPlusPcm = o2::aod::femtobase::stored::fColId;
    o2::framework::Preslice<femtotables::FemtoMcSigmaPlusPcmExtended> perColMcSigmaPlusPcmExtended = o2::aod::femtobase::stored::fColId;
  } preslices;

  // plain builder helper objects, grouped into a single data member (not Configurable/Partition/
  // Preslice/Produces, so the framework never needs to discover them individually -- free to nest)
  struct {
    collisionbuilder::CollisionBuilderDerivedToDerived collisionBuilder;
    trackbuilder::TrackBuilderDerivedToDerived trackBuilder;
    v0builder::V0BuilderDerivedToDerived v0Builder;
    twotrackresonancebuilder::TwoTrackResonanceBuilderDerivedToDerived resonanceBuilder;
    kinkbuilder::KinkBuilderDerivedToDerived kinkBuilder;
    cascadebuilder::CascadeBuilderDerivedToDerived cascadeBuilder;
    mcbuilder::McBuilderDerivedToDerived mcBuilder;
  } builders;

  // all configurable groups, grouped into a single data member (no prefix: option names are unchanged)
  struct : o2::framework::ConfigurableGroup {
    collisionbuilder::ConfCollisionSelection collisionSelection;
    collisionbuilder::ConfCollisionDownsampling confCollisionDownsampling;
    trackbuilder::ConfTrackTablesDerivedToDerived confTrackBuilder;
    trackbuilder::ConfTrackSelection1 trackSelections1;
    trackbuilder::ConfTrackSelection2 trackSelections2;
    v0builder::ConfV0TablesDerivedToDerived confV0Builder;
    v0builder::ConfLambdaSelection1 lambdaSelection1;
    v0builder::ConfK0shortSelection1 k0shortSelection1;
    twotrackresonancebuilder::ConfTwoTrackResonanceTablesDerivedToDerived confResonanceBuilder;
    twotrackresonancebuilder::ConfRho0Selection rho0Selection;
    twotrackresonancebuilder::ConfPhiSelection phiSelection;
    kinkbuilder::ConfKinkTablesDerivedToDerived confKinkBuilder;
    kinkbuilder::ConfSigmaSelection1 sigmaSelection1;
    kinkbuilder::ConfSigmaPlusSelection1 sigmaPlusSelection1;
    kinkbuilder::ConfSigmaPlusPcmSelection1 sigmaPlusPcmSelection1;
    cascadebuilder::ConfCascadeTablesDerivedToDerived confCascadeBuilder;
    cascadebuilder::ConfXiSelection xiSelection;
    cascadebuilder::ConfOmegaSelection omegaSelection;
    mcbuilder::ConfMcTablesDerivedToDerived confMcBuilder;
  } confs;

  // all Produces groups, grouped into a single data member
  struct : o2::framework::ProducesGroup {
    collisionbuilder::CollisionBuilderDerivedToDerivedProducts collisionBuilderProducts;
    trackbuilder::TrackBuilderDerivedToDerivedProducts trackBuilderProducts;
    v0builder::V0BuilderDerivedToDerivedProducts v0BuilderProducts;
    twotrackresonancebuilder::TwoTrackResonanceBuilderDerivedToDerivedProducts resonanceBuilderProducts;
    kinkbuilder::KinkBuilderDerivedToDerivedProducts kinkBuilderProducts;
    cascadebuilder::CascadeBuilderDerivedToDerivedProducts cascadeBuilderProducts;
    mcbuilder::McBuilderDerivedToDerivedProducts mcBuilderProducts;
  } products;

  o2::framework::expressions::Filter collisionFilter = MAKE_COLLISION_FILTER(confs.collisionSelection);

  o2::framework::Partition<femtotables::FemtoTracks> trackPartition1 = MAKE_TRACK_PARTITION(confs.trackSelections1);
  o2::framework::Partition<femtotables::FemtoTracks> trackPartition2 = MAKE_TRACK_PARTITION(confs.trackSelections2);

  o2::framework::Partition<femtotables::FemtoTracksWithMass> trackWithMassPartition1 = MAKE_TRACK_PARTITION_WITH_MASS(confs.trackSelections1);
  o2::framework::Partition<femtotables::FemtoTracksWithMass> trackWithMassPartition2 = MAKE_TRACK_PARTITION_WITH_MASS(confs.trackSelections2);

  o2::framework::Partition<femtotables::FemtoTracksWithFitVars> trackWithFitVarsPartition1 = MAKE_TRACK_PARTITION(confs.trackSelections1);
  o2::framework::Partition<femtotables::FemtoTracksWithFitVars> trackWithFitVarsPartition2 = MAKE_TRACK_PARTITION(confs.trackSelections2);

  o2::framework::Partition<femtotables::FemtoLambdas> lambdaPartition = MAKE_LAMBDA_PARTITION(confs.lambdaSelection1);
  o2::framework::Partition<femtotables::FemtoLambdasWithFitVars> lambdaWithFitVarsPartition = MAKE_LAMBDA_PARTITION(confs.lambdaSelection1);

  o2::framework::Partition<femtotables::FemtoK0shorts> k0shortPartition = MAKE_K0SHORT_PARTITION(confs.k0shortSelection1);

  o2::framework::Partition<femtotables::FemtoRho0s> rho0Partition = MAKE_RESONANCE_0_PARTITON(confs.rho0Selection);

  o2::framework::Partition<femtotables::FemtoPhis> phiPartition = MAKE_RESONANCE_0_PARTITON(confs.phiSelection);

  o2::framework::Partition<femtotables::FemtoSigma> sigmaPartition = MAKE_SIGMA_PARTITION(confs.sigmaSelection1);
  o2::framework::Partition<femtotables::FemtoSigmaExtendedWithTof> sigmaExtendedWithTofPartition = MAKE_SIGMA_PARTITION(confs.sigmaSelection1);

  o2::framework::Partition<femtotables::FemtoSigmaPlus> sigmaPlusPartition = MAKE_SIGMAPLUS_PARTITION(confs.sigmaPlusSelection1);
  o2::framework::Partition<femtotables::FemtoSigmaPlusExtendedWithTof> sigmaPlusExtendedWithTofPartition = MAKE_SIGMAPLUS_PARTITION(confs.sigmaPlusSelection1);

  o2::framework::Partition<femtotables::FemtoSigmaPlusPcm> sigmaPlusPcmPartition = MAKE_SIGMAPLUSPCM_PARTITION(confs.sigmaPlusPcmSelection1);
  o2::framework::Partition<femtotables::FemtoSigmaPlusPcmExtended> sigmaPlusPcmExtendedPartition = MAKE_SIGMAPLUSPCM_PARTITION(confs.sigmaPlusPcmSelection1);

  o2::framework::Partition<femtotables::FemtoXis> xiPartition = MAKE_CASCADE_PARTITION(confs.xiSelection);
  o2::framework::Partition<femtotables::FemtoXisWithFitVars> xiWithFitVarsPartition = MAKE_CASCADE_PARTITION(confs.xiSelection);

  o2::framework::Partition<femtotables::FemtoOmegas> omegaPartition = MAKE_CASCADE_PARTITION(confs.omegaSelection);
  o2::framework::Partition<femtotables::FemtoOmegasWithFitVars> omegaWithFitVarsPartition = MAKE_CASCADE_PARTITION(confs.omegaSelection);

  o2::framework::Partition<femtotables::FemtoMcTracks> mcTrackPartition1 = MAKE_TRACK_PARTITION(confs.trackSelections1);
  o2::framework::Partition<femtotables::FemtoMcTracks> mcTrackPartition2 = MAKE_TRACK_PARTITION(confs.trackSelections2);

  o2::framework::Partition<femtotables::FemtoMcTracksWithFitVars> mcTrackWithFitVarsPartition1 = MAKE_TRACK_PARTITION(confs.trackSelections1);
  o2::framework::Partition<femtotables::FemtoMcTracksWithFitVars> mcTrackWithFitVarsPartition2 = MAKE_TRACK_PARTITION(confs.trackSelections2);

  o2::framework::Partition<femtotables::FemtoMcLambdas> mcLambdaPartition = MAKE_LAMBDA_PARTITION(confs.lambdaSelection1);
  o2::framework::Partition<femtotables::FemtoMcXis> mcXiPartition = MAKE_CASCADE_PARTITION(confs.xiSelection);

  o2::framework::Partition<femtotables::FemtoMcSigma> mcSigmaPartition = MAKE_SIGMA_PARTITION(confs.sigmaSelection1);
  o2::framework::Partition<femtotables::FemtoMcSigmaExtendedWithTof> mcSigmaExtendedWithTofPartition = MAKE_SIGMA_PARTITION(confs.sigmaSelection1);

  o2::framework::Partition<femtotables::FemtoMcSigmaPlus> mcSigmaPlusPartition = MAKE_SIGMAPLUS_PARTITION(confs.sigmaPlusSelection1);
  o2::framework::Partition<femtotables::FemtoMcSigmaPlusExtendedWithTof> mcSigmaPlusExtendedWithTofPartition = MAKE_SIGMAPLUS_PARTITION(confs.sigmaPlusSelection1);

  o2::framework::Partition<femtotables::FemtoMcSigmaPlusPcm> mcSigmaPlusPcmPartition = MAKE_SIGMAPLUSPCM_PARTITION(confs.sigmaPlusPcmSelection1);
  o2::framework::Partition<femtotables::FemtoMcSigmaPlusPcmExtended> mcSigmaPlusPcmExtendedPartition = MAKE_SIGMAPLUSPCM_PARTITION(confs.sigmaPlusPcmSelection1);

  void init(o2::framework::InitContext& /*context*/)
  {
    const int activeProcesses =
      static_cast<int>(doprocessTracks) + static_cast<int>(doprocessTracksWithEventShape) + static_cast<int>(doprocessTracksWithMass) + static_cast<int>(doprocessTracksWithFitVars) +
      static_cast<int>(doprocessTracksLambdas) + static_cast<int>(doprocessTracksWithMassLambdas) + static_cast<int>(doprocessTracksLambdasWithFitVars) +
      static_cast<int>(doprocessLambdas) +
      static_cast<int>(doprocessTracksXis) + static_cast<int>(doprocessTracksXisWithFitVars) +
      static_cast<int>(doprocessTracksOmegas) + static_cast<int>(doprocessTracksOmegasWithFitVars) +
      static_cast<int>(doprocessTracksK0shorts) + static_cast<int>(doprocessTracksK0shortsWithFitVars) + static_cast<int>(doprocessTracksSigma) +
      static_cast<int>(doprocessTracksSigmaPlus) +
      static_cast<int>(doprocessTracksSigmaExtendedWithTof) + static_cast<int>(doprocessTracksSigmaPlusExtendedWithTof) +
      static_cast<int>(doprocessTracksSigmaPlusPcm) + static_cast<int>(doprocessTracksSigmaPlusPcmExtended) +
      static_cast<int>(doprocessTracksRho0) + static_cast<int>(doprocessTracksPhi) +
      static_cast<int>(doprocessLambdasXis) + static_cast<int>(doprocessLambdasXisWithFitVars) +
      static_cast<int>(doprocessTracksMcWithFitVars) + static_cast<int>(doprocessTracksSigmaMc) +
      static_cast<int>(doprocessTracksSigmaPlusMc) +
      static_cast<int>(doprocessTracksSigmaExtendedWithTofMc) + static_cast<int>(doprocessTracksSigmaPlusExtendedWithTofMc) +
      static_cast<int>(doprocessTracksSigmaPlusPcmMc) + static_cast<int>(doprocessTracksSigmaPlusPcmExtendedMc) +
      static_cast<int>(doprocessLambdasMcWithFitVars) + static_cast<int>(doprocessTracksLambdasMcWithFitVars) +
      static_cast<int>(doprocessTracksXisMcWithFitVars) + static_cast<int>(doprocessLambdasXisMcWithFitVars);
    if (activeProcesses != 1) {
      LOG(fatal) << "Exactly one process function must be activated (got " << activeProcesses << ").";
    }

    // which builders the currently active process function actually exercises --
    // only those need their limit configuration validated (see e.g. TrackBuilderDerivedToDerived::init());
    // an unused builder is free to keep its (possibly all-zero) default limits
    const bool needsTrackBuilder =
      doprocessTracks || doprocessTracksWithEventShape || doprocessTracksWithMass || doprocessTracksWithFitVars ||
      doprocessTracksLambdas || doprocessTracksWithMassLambdas || doprocessTracksLambdasWithFitVars ||
      doprocessTracksXis || doprocessTracksXisWithFitVars ||
      doprocessTracksOmegas || doprocessTracksOmegasWithFitVars ||
      doprocessTracksK0shorts || doprocessTracksK0shortsWithFitVars ||
      doprocessTracksSigma || doprocessTracksSigmaPlus ||
      doprocessTracksSigmaPlusPcm || doprocessTracksSigmaPlusPcmExtended ||
      doprocessTracksRho0 || doprocessTracksPhi ||
      doprocessTracksMcWithFitVars || doprocessTracksSigmaMc || doprocessTracksSigmaPlusMc ||
      doprocessTracksSigmaPlusPcmMc || doprocessTracksSigmaPlusPcmExtendedMc ||
      doprocessTracksSigmaExtendedWithTof || doprocessTracksSigmaPlusExtendedWithTof ||
      doprocessTracksSigmaExtendedWithTofMc || doprocessTracksSigmaPlusExtendedWithTofMc ||
      doprocessTracksLambdasMcWithFitVars || doprocessTracksXisMcWithFitVars;

    const bool needsV0Builder =
      doprocessTracksLambdas || doprocessTracksWithMassLambdas || doprocessTracksLambdasWithFitVars ||
      doprocessLambdas ||
      doprocessTracksK0shorts || doprocessTracksK0shortsWithFitVars ||
      doprocessLambdasXis || doprocessLambdasXisWithFitVars ||
      doprocessLambdasMcWithFitVars || doprocessTracksLambdasMcWithFitVars || doprocessLambdasXisMcWithFitVars;

    const bool needsCascadeBuilder =
      doprocessTracksXis || doprocessTracksXisWithFitVars ||
      doprocessTracksOmegas || doprocessTracksOmegasWithFitVars ||
      doprocessLambdasXis || doprocessLambdasXisWithFitVars ||
      doprocessTracksXisMcWithFitVars || doprocessLambdasXisMcWithFitVars;

    const bool needsKinkBuilder =
      doprocessTracksSigma || doprocessTracksSigmaPlus ||
      doprocessTracksSigmaPlusPcm || doprocessTracksSigmaPlusPcmExtended ||
      doprocessTracksSigmaMc || doprocessTracksSigmaPlusMc ||
      doprocessTracksSigmaPlusPcmMc || doprocessTracksSigmaPlusPcmExtendedMc ||
      doprocessTracksSigmaExtendedWithTof || doprocessTracksSigmaPlusExtendedWithTof ||
      doprocessTracksSigmaExtendedWithTofMc || doprocessTracksSigmaPlusExtendedWithTofMc;

    const bool needsResonanceBuilder = doprocessTracksRho0 || doprocessTracksPhi;

    const bool needsMcBuilder =
      doprocessTracksMcWithFitVars || doprocessTracksSigmaMc || doprocessTracksSigmaPlusMc ||
      doprocessTracksSigmaPlusPcmMc || doprocessTracksSigmaPlusPcmExtendedMc ||
      doprocessTracksSigmaExtendedWithTofMc || doprocessTracksSigmaPlusExtendedWithTofMc ||
      doprocessLambdasMcWithFitVars || doprocessTracksLambdasMcWithFitVars || doprocessTracksXisMcWithFitVars || doprocessLambdasXisMcWithFitVars;

    // skip init() entirely for builders the active process doesn't touch: their limit
    // members default to 0 and are only ever read by the collisionHasTooFew*/process*
    // methods that the active process also doesn't call, so leaving them uninitialized
    // (i.e. at their 0 default) is harmless -- this also sidesteps each builder's "all
    // limits are 0" fatal check, which would otherwise fire for an unrelated species
    if (needsTrackBuilder) {
      builders.trackBuilder.init(confs.confTrackBuilder);
    }
    if (needsV0Builder) {
      builders.v0Builder.init(confs.confV0Builder);
    }
    if (needsCascadeBuilder) {
      builders.cascadeBuilder.init(confs.confCascadeBuilder);
    }
    if (needsKinkBuilder) {
      builders.kinkBuilder.init(confs.confKinkBuilder);
    }
    if (needsResonanceBuilder) {
      builders.resonanceBuilder.init(confs.confResonanceBuilder);
    }
    if (needsMcBuilder) {
      builders.mcBuilder.init(confs.confMcBuilder);
    }
    builders.collisionBuilder.init(confs.confCollisionDownsampling);
  }

  // process functions
  void processTracks(femtotables::FilteredFemtoCollisions const& cols, femtotables::FemtoTracks const& tracks)
  {
    builders.trackBuilder.reset(tracks);
    for (auto const& col : cols) {
      if (builders.trackBuilder.collisionHasTooFewTracks(col, tracks, trackPartition1, trackPartition2, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.trackBuilder.processTracks(col, tracks, trackPartition1, trackPartition2, cache, products.trackBuilderProducts, products.collisionBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processTracks, "Process tracks", true);

  void processTracksWithEventShape(femtotables::FilteredFemtoCollisionsWithEventShape const& cols, femtotables::FemtoTracks const& tracks)
  {
    builders.trackBuilder.reset(tracks);
    for (auto const& col : cols) {
      if (builders.trackBuilder.collisionHasTooFewTracks(col, tracks, trackPartition1, trackPartition2, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.trackBuilder.processTracks(col, tracks, trackPartition1, trackPartition2, cache, products.trackBuilderProducts, products.collisionBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processTracksWithEventShape, "Process tracks, carrying through the collision's event-shape information (Qvec/EventPlaneAngle)", false);

  void processTracksWithMass(femtotables::FilteredFemtoCollisions const& cols, femtotables::FemtoTracksWithMass const& tracks)
  {
    builders.trackBuilder.reset(tracks);
    for (auto const& col : cols) {
      if (builders.trackBuilder.collisionHasTooFewTracks(col, tracks, trackWithMassPartition1, trackWithMassPartition2, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.trackBuilder.processTracks(col, tracks, trackWithMassPartition1, trackWithMassPartition2, cache, products.trackBuilderProducts, products.collisionBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processTracksWithMass, "Process tracks with mass", false);

  void processTracksWithFitVars(femtotables::FilteredFemtoCollisions const& cols, femtotables::FemtoTracksWithFitVars const& tracks)
  {
    builders.trackBuilder.reset(tracks);
    for (auto const& col : cols) {
      if (builders.trackBuilder.collisionHasTooFewTracks(col, tracks, trackWithFitVarsPartition1, trackWithFitVarsPartition2, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.trackBuilder.processTracks(col, tracks, trackWithFitVarsPartition1, trackWithFitVarsPartition2, cache, products.trackBuilderProducts, products.collisionBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processTracksWithFitVars, "Process tracks, carrying through their purity and DCA (fraction-extraction) tables", false);

  void processTracksLambdas(femtotables::FilteredFemtoCollisions const& cols, femtotables::FemtoTracks const& tracks, o2::aod::FDaughters const& daughters, femtotables::FemtoLambdas const& lambdas)
  {
    builders.trackBuilder.reset(tracks, daughters);
    for (auto const& col : cols) {
      if (builders.trackBuilder.collisionHasTooFewTracks(col, tracks, trackPartition1, trackPartition2, cache) || builders.v0Builder.collisionHasTooFewLambdas(col, lambdas, lambdaPartition, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.trackBuilder.processTracks(col, tracks, trackPartition1, trackPartition2, cache, products.trackBuilderProducts, products.collisionBuilderProducts);
      builders.v0Builder.processLambdas(col, lambdas, daughters, lambdaPartition, builders.trackBuilder, cache, products.v0BuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processTracksLambdas, "Process lambdas and tracks", false);

  void processTracksWithMassLambdas(femtotables::FilteredFemtoCollisions const& cols, femtotables::FemtoTracksWithMass const& tracks, o2::aod::FDaughters const& daughters, femtotables::FemtoLambdas const& lambdas)
  {
    builders.trackBuilder.reset(tracks, daughters);
    for (auto const& col : cols) {
      if (builders.trackBuilder.collisionHasTooFewTracks(col, tracks, trackWithMassPartition1, trackWithMassPartition2, cache) || builders.v0Builder.collisionHasTooFewLambdas(col, lambdas, lambdaPartition, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.trackBuilder.processTracks(col, tracks, trackWithMassPartition1, trackWithMassPartition2, cache, products.trackBuilderProducts, products.collisionBuilderProducts);
      builders.v0Builder.processLambdas(col, lambdas, daughters, lambdaPartition, builders.trackBuilder, cache, products.v0BuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processTracksWithMassLambdas, "Process lambdas and tracks with mass", false);

  void processTracksLambdasWithFitVars(femtotables::FilteredFemtoCollisions const& cols, femtotables::FemtoTracksWithFitVars const& tracks, o2::aod::FDaughters const& daughters, femtotables::FemtoLambdasWithFitVars const& lambdas)
  {
    builders.trackBuilder.reset(tracks, daughters);
    for (auto const& col : cols) {
      if (builders.trackBuilder.collisionHasTooFewTracks(col, tracks, trackWithFitVarsPartition1, trackWithFitVarsPartition2, cache) || builders.v0Builder.collisionHasTooFewLambdas(col, lambdas, lambdaWithFitVarsPartition, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.trackBuilder.processTracks(col, tracks, trackWithFitVarsPartition1, trackWithFitVarsPartition2, cache, products.trackBuilderProducts, products.collisionBuilderProducts);
      builders.v0Builder.processLambdas(col, lambdas, daughters, lambdaWithFitVarsPartition, builders.trackBuilder, cache, products.v0BuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processTracksLambdasWithFitVars, "Process lambdas and tracks, carrying through the tracks' purity/DCA tables and the lambdas' fraction-extraction table", false);

  void processLambdas(femtotables::FilteredFemtoCollisions const& cols, femtotables::FemtoTracks const& tracks, o2::aod::FDaughters const& daughters, femtotables::FemtoLambdas const& lambdas)
  {
    builders.trackBuilder.reset(tracks, daughters);
    for (auto const& col : cols) {
      if (builders.v0Builder.collisionHasTooFewLambdas(col, lambdas, lambdaPartition, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.v0Builder.processLambdas(col, lambdas, daughters, lambdaPartition, builders.trackBuilder, cache, products.v0BuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processLambdas, "Process lambdas only (no tracks are written, the daughters go to the daughter table)", false);

  void processTracksXis(femtotables::FilteredFemtoCollisions const& cols, femtotables::FemtoTracks const& tracks, o2::aod::FDaughters const& daughters, femtotables::FemtoXis const& xis)
  {
    builders.trackBuilder.reset(tracks, daughters);
    for (auto const& col : cols) {
      if (builders.trackBuilder.collisionHasTooFewTracks(col, tracks, trackPartition1, trackPartition2, cache) || builders.cascadeBuilder.collisionHasTooFewXis(col, xis, xiPartition, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.trackBuilder.processTracks(col, tracks, trackPartition1, trackPartition2, cache, products.trackBuilderProducts, products.collisionBuilderProducts);
      builders.cascadeBuilder.processXis(col, xis, daughters, xiPartition, builders.trackBuilder, cache, products.cascadeBuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processTracksXis, "Process tracks and xis", false);

  void processTracksXisWithFitVars(femtotables::FilteredFemtoCollisions const& cols, femtotables::FemtoTracksWithFitVars const& tracks, o2::aod::FDaughters const& daughters, femtotables::FemtoXisWithFitVars const& xis)
  {
    builders.trackBuilder.reset(tracks, daughters);
    for (auto const& col : cols) {
      if (builders.trackBuilder.collisionHasTooFewTracks(col, tracks, trackWithFitVarsPartition1, trackWithFitVarsPartition2, cache) || builders.cascadeBuilder.collisionHasTooFewXis(col, xis, xiWithFitVarsPartition, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.trackBuilder.processTracks(col, tracks, trackWithFitVarsPartition1, trackWithFitVarsPartition2, cache, products.trackBuilderProducts, products.collisionBuilderProducts);
      builders.cascadeBuilder.processXis(col, xis, daughters, xiWithFitVarsPartition, builders.trackBuilder, cache, products.cascadeBuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processTracksXisWithFitVars, "Process tracks and xis, carrying through the tracks' purity/DCA tables and the xis' fraction-extraction table", false);

  void processTracksOmegas(femtotables::FilteredFemtoCollisions const& cols, femtotables::FemtoTracks const& tracks, o2::aod::FDaughters const& daughters, femtotables::FemtoOmegas const& omegas)
  {
    builders.trackBuilder.reset(tracks, daughters);
    for (auto const& col : cols) {
      if (builders.trackBuilder.collisionHasTooFewTracks(col, tracks, trackPartition1, trackPartition2, cache) || builders.cascadeBuilder.collisionHasTooFewOmegas(col, omegas, omegaPartition, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.trackBuilder.processTracks(col, tracks, trackPartition1, trackPartition2, cache, products.trackBuilderProducts, products.collisionBuilderProducts);
      builders.cascadeBuilder.processOmegas(col, omegas, daughters, omegaPartition, builders.trackBuilder, cache, products.cascadeBuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processTracksOmegas, "Process tracks and omegas", false);

  void processTracksOmegasWithFitVars(femtotables::FilteredFemtoCollisions const& cols, femtotables::FemtoTracksWithFitVars const& tracks, o2::aod::FDaughters const& daughters, femtotables::FemtoOmegasWithFitVars const& omegas)
  {
    builders.trackBuilder.reset(tracks, daughters);
    for (auto const& col : cols) {
      if (builders.trackBuilder.collisionHasTooFewTracks(col, tracks, trackWithFitVarsPartition1, trackWithFitVarsPartition2, cache) || builders.cascadeBuilder.collisionHasTooFewOmegas(col, omegas, omegaWithFitVarsPartition, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.trackBuilder.processTracks(col, tracks, trackWithFitVarsPartition1, trackWithFitVarsPartition2, cache, products.trackBuilderProducts, products.collisionBuilderProducts);
      builders.cascadeBuilder.processOmegas(col, omegas, daughters, omegaWithFitVarsPartition, builders.trackBuilder, cache, products.cascadeBuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processTracksOmegasWithFitVars, "Process tracks and omegas, carrying through the tracks' purity/DCA tables and the omegas' fraction-extraction table", false);

  void processTracksK0shorts(femtotables::FilteredFemtoCollisions const& cols, femtotables::FemtoTracks const& tracks, o2::aod::FDaughters const& daughters, femtotables::FemtoK0shorts const& k0shorts)
  {
    builders.trackBuilder.reset(tracks, daughters);
    for (auto const& col : cols) {
      if (builders.trackBuilder.collisionHasTooFewTracks(col, tracks, trackPartition1, trackPartition2, cache) || builders.v0Builder.collisionHasTooFewK0shorts(col, k0shorts, k0shortPartition, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.trackBuilder.processTracks(col, tracks, trackPartition1, trackPartition2, cache, products.trackBuilderProducts, products.collisionBuilderProducts);
      builders.v0Builder.processK0shorts(col, k0shorts, daughters, k0shortPartition, builders.trackBuilder, cache, products.v0BuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processTracksK0shorts, "Process k0short and tracks", false);

  void processTracksK0shortsWithFitVars(femtotables::FilteredFemtoCollisions const& cols, femtotables::FemtoTracksWithFitVars const& tracks, o2::aod::FDaughters const& daughters, femtotables::FemtoK0shorts const& k0shorts)
  {
    builders.trackBuilder.reset(tracks, daughters);
    for (auto const& col : cols) {
      if (builders.trackBuilder.collisionHasTooFewTracks(col, tracks, trackWithFitVarsPartition1, trackWithFitVarsPartition2, cache) || builders.v0Builder.collisionHasTooFewK0shorts(col, k0shorts, k0shortPartition, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.trackBuilder.processTracks(col, tracks, trackWithFitVarsPartition1, trackWithFitVarsPartition2, cache, products.trackBuilderProducts, products.collisionBuilderProducts);
      builders.v0Builder.processK0shorts(col, k0shorts, daughters, k0shortPartition, builders.trackBuilder, cache, products.v0BuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processTracksK0shortsWithFitVars, "Process k0short and tracks, carrying through the tracks' purity and DCA (fraction-extraction) tables", false);

  void processTracksSigma(femtotables::FilteredFemtoCollisions const& cols, femtotables::FemtoTracks const& tracks, o2::aod::FDaughters const& daughters, femtotables::FemtoSigma const& sigma)
  {
    builders.trackBuilder.reset(tracks, daughters);
    for (auto const& col : cols) {
      if (builders.trackBuilder.collisionHasTooFewTracks(col, tracks, trackPartition1, trackPartition2, cache) || builders.kinkBuilder.collisionHasTooFewSigma(col, sigma, sigmaPartition, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.trackBuilder.processTracks(col, tracks, trackPartition1, trackPartition2, cache, products.trackBuilderProducts, products.collisionBuilderProducts);
      builders.kinkBuilder.processSigma(col, sigma, daughters, sigmaPartition, builders.trackBuilder, cache, products.kinkBuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processTracksSigma, "Process sigma and tracks", false);

  void processTracksSigmaExtendedWithTof(femtotables::FilteredFemtoCollisions const& cols, femtotables::FemtoTracks const& tracks, o2::aod::FDaughters const& daughters, femtotables::FemtoSigmaExtendedWithTof const& sigma)
  {
    builders.trackBuilder.reset(tracks, daughters);
    for (auto const& col : cols) {
      if (builders.trackBuilder.collisionHasTooFewTracks(col, tracks, trackPartition1, trackPartition2, cache) || builders.kinkBuilder.collisionHasTooFewSigma(col, sigma, sigmaExtendedWithTofPartition, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.trackBuilder.processTracks(col, tracks, trackPartition1, trackPartition2, cache, products.trackBuilderProducts, products.collisionBuilderProducts);
      builders.kinkBuilder.processSigma(col, sigma, daughters, sigmaExtendedWithTofPartition, builders.trackBuilder, cache, products.kinkBuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processTracksSigmaExtendedWithTof, "Process sigma (with SigmaExtras and SigmaTofPids) and tracks", false);

  void processTracksSigmaPlus(femtotables::FilteredFemtoCollisions const& cols, femtotables::FemtoTracks const& tracks, o2::aod::FDaughters const& daughters, femtotables::FemtoSigmaPlus const& sigmaplus)
  {
    builders.trackBuilder.reset(tracks, daughters);
    for (auto const& col : cols) {
      if (builders.trackBuilder.collisionHasTooFewTracks(col, tracks, trackPartition1, trackPartition2, cache) || builders.kinkBuilder.collisionHasTooFewSigmaPlus(col, sigmaplus, sigmaPlusPartition, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.trackBuilder.processTracks(col, tracks, trackPartition1, trackPartition2, cache, products.trackBuilderProducts, products.collisionBuilderProducts);
      builders.kinkBuilder.processSigmaPlus(col, sigmaplus, daughters, sigmaPlusPartition, builders.trackBuilder, cache, products.kinkBuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processTracksSigmaPlus, "Process sigmaPlus and tracks", false);

  void processTracksSigmaPlusExtendedWithTof(femtotables::FilteredFemtoCollisions const& cols, femtotables::FemtoTracks const& tracks, o2::aod::FDaughters const& daughters, femtotables::FemtoSigmaPlusExtendedWithTof const& sigmaplus)
  {
    builders.trackBuilder.reset(tracks, daughters);
    for (auto const& col : cols) {
      if (builders.trackBuilder.collisionHasTooFewTracks(col, tracks, trackPartition1, trackPartition2, cache) || builders.kinkBuilder.collisionHasTooFewSigmaPlus(col, sigmaplus, sigmaPlusExtendedWithTofPartition, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.trackBuilder.processTracks(col, tracks, trackPartition1, trackPartition2, cache, products.trackBuilderProducts, products.collisionBuilderProducts);
      builders.kinkBuilder.processSigmaPlus(col, sigmaplus, daughters, sigmaPlusExtendedWithTofPartition, builders.trackBuilder, cache, products.kinkBuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processTracksSigmaPlusExtendedWithTof, "Process sigmaPlus (with SigmaPlusExtras and SigmaPlusTofPids) and tracks", false);

  void processTracksSigmaPlusPcm(femtotables::FilteredFemtoCollisions const& cols, femtotables::FemtoTracks const& tracks, o2::aod::FDaughters const& daughters, femtotables::FemtoSigmaPlusPcm const& sigmapluspcm)
  {
    builders.trackBuilder.reset(tracks, daughters);
    for (auto const& col : cols) {
      if (builders.trackBuilder.collisionHasTooFewTracks(col, tracks, trackPartition1, trackPartition2, cache) || builders.kinkBuilder.collisionHasTooFewSigmaPlusPcm(col, sigmapluspcm, sigmaPlusPcmPartition, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.trackBuilder.processTracks(col, tracks, trackPartition1, trackPartition2, cache, products.trackBuilderProducts, products.collisionBuilderProducts);
      builders.kinkBuilder.processSigmaPlusPcm(col, sigmapluspcm, daughters, sigmaPlusPcmPartition, builders.trackBuilder, cache, products.kinkBuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processTracksSigmaPlusPcm, "Process sigmaPlusPcm (with SigmaPlusPcmMlScores, selected on the BDT score) and tracks", false);

  void processTracksSigmaPlusPcmExtended(femtotables::FilteredFemtoCollisions const& cols, femtotables::FemtoTracks const& tracks, o2::aod::FDaughters const& daughters, femtotables::FemtoSigmaPlusPcmExtended const& sigmapluspcm)
  {
    builders.trackBuilder.reset(tracks, daughters);
    for (auto const& col : cols) {
      if (builders.trackBuilder.collisionHasTooFewTracks(col, tracks, trackPartition1, trackPartition2, cache) || builders.kinkBuilder.collisionHasTooFewSigmaPlusPcm(col, sigmapluspcm, sigmaPlusPcmExtendedPartition, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.trackBuilder.processTracks(col, tracks, trackPartition1, trackPartition2, cache, products.trackBuilderProducts, products.collisionBuilderProducts);
      builders.kinkBuilder.processSigmaPlusPcm(col, sigmapluspcm, daughters, sigmaPlusPcmExtendedPartition, builders.trackBuilder, cache, products.kinkBuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processTracksSigmaPlusPcmExtended, "Process sigmaPlusPcm (with SigmaPlusPcmMlScores and SigmaPlusPcmExtras, selected on the BDT score) and tracks", false);

  void processTracksRho0(femtotables::FilteredFemtoCollisions const& cols, femtotables::FemtoTracks const& tracks, femtotables::FemtoRho0s const& rho0s)
  {
    builders.trackBuilder.reset(tracks);
    for (auto const& col : cols) {
      if (builders.trackBuilder.collisionHasTooFewTracks(col, tracks, trackPartition1, trackPartition2, cache) || builders.resonanceBuilder.collisionHasTooFewRho0s(col, rho0s, rho0Partition, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.trackBuilder.processTracks(col, tracks, trackPartition1, trackPartition2, cache, products.trackBuilderProducts, products.collisionBuilderProducts);
      builders.resonanceBuilder.processRho0s(col, rho0s, tracks, rho0Partition, builders.trackBuilder, cache, products.resonanceBuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processTracksRho0, "Process rho0 and tracks", false);

  void processTracksPhi(femtotables::FilteredFemtoCollisions const& cols, femtotables::FemtoTracks const& tracks, femtotables::FemtoPhis const& phis)
  {
    builders.trackBuilder.reset(tracks);
    for (auto const& col : cols) {
      if (builders.trackBuilder.collisionHasTooFewTracks(col, tracks, trackPartition1, trackPartition2, cache) || builders.resonanceBuilder.collisionHasTooFewPhis(col, phis, phiPartition, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.trackBuilder.processTracks(col, tracks, trackPartition1, trackPartition2, cache, products.trackBuilderProducts, products.collisionBuilderProducts);
      builders.resonanceBuilder.processPhis(col, phis, tracks, phiPartition, builders.trackBuilder, cache, products.resonanceBuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processTracksPhi, "Process phi and tracks", false);

  void processLambdasXis(femtotables::FilteredFemtoCollisions const& cols, femtotables::FemtoTracks const& tracks, o2::aod::FDaughters const& daughters, femtotables::FemtoLambdas const& lambdas, femtotables::FemtoXis const& xis)
  {
    builders.trackBuilder.reset(tracks, daughters);
    for (auto const& col : cols) {
      if (builders.v0Builder.collisionHasTooFewLambdas(col, lambdas, lambdaPartition, cache) || builders.cascadeBuilder.collisionHasTooFewXis(col, xis, xiPartition, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.v0Builder.processLambdas(col, lambdas, daughters, lambdaPartition, builders.trackBuilder, cache, products.v0BuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts);
      builders.cascadeBuilder.processXis(col, xis, daughters, xiPartition, builders.trackBuilder, cache, products.cascadeBuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processLambdasXis, "Process lambdas and xis", false);

  void processLambdasXisWithFitVars(femtotables::FilteredFemtoCollisions const& cols, femtotables::FemtoTracks const& tracks, o2::aod::FDaughters const& daughters, femtotables::FemtoLambdasWithFitVars const& lambdas, femtotables::FemtoXisWithFitVars const& xis)
  {
    builders.trackBuilder.reset(tracks, daughters);
    for (auto const& col : cols) {
      if (builders.v0Builder.collisionHasTooFewLambdas(col, lambdas, lambdaWithFitVarsPartition, cache) || builders.cascadeBuilder.collisionHasTooFewXis(col, xis, xiWithFitVarsPartition, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.v0Builder.processLambdas(col, lambdas, daughters, lambdaWithFitVarsPartition, builders.trackBuilder, cache, products.v0BuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts);
      builders.cascadeBuilder.processXis(col, xis, daughters, xiWithFitVarsPartition, builders.trackBuilder, cache, products.cascadeBuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processLambdasXisWithFitVars, "Process lambdas and xis, carrying through their fraction-extraction tables", false);

  // mc processing
  void processTracksMcWithFitVars(femtotables::FilteredFemtoMcCollisions const& cols,
                                  femtotables::FemtoMcTracksWithFitVars const& tracks,
                                  o2::aod::FMcCols const& mcCols,
                                  femtotables::FemtoMcParticles const& mcParticles,
                                  o2::aod::FMcMothers const& mcMothers,
                                  o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    // once per dataframe
    builders.mcBuilder.reset(mcCols, mcParticles);
    builders.trackBuilder.reset(tracks);

    for (auto const& col : cols) {
      if (builders.trackBuilder.collisionHasTooFewTracks(col, tracks, mcTrackWithFitVarsPartition1, mcTrackWithFitVarsPartition2, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.mcBuilder.fillCollisionWithLabel(col, mcCols, products.mcBuilderProducts);
      builders.trackBuilder.processTracksWithMc(col, tracks, mcTrackWithFitVarsPartition1, mcTrackWithFitVarsPartition2, cache,
                                                products.trackBuilderProducts, products.collisionBuilderProducts,
                                                builders.mcBuilder, mcCols, mcParticles, mcMothers, mcPartonicMothers, products.mcBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processTracksMcWithFitVars, "Process tracks with MC information, carrying through their purity and DCA (fraction-extraction) tables", false);

  void processLambdasMcWithFitVars(femtotables::FilteredFemtoMcCollisions const& cols,
                                   femtotables::FemtoMcTracks const& tracks, femtotables::FemtoMcDaughters const& daughters,
                                   femtotables::FemtoMcLambdas const& lambdas,
                                   o2::aod::FMcCols const& mcCols,
                                   femtotables::FemtoMcParticles const& mcParticles,
                                   o2::aod::FMcMothers const& mcMothers,
                                   o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    builders.mcBuilder.reset(mcCols, mcParticles);
    builders.trackBuilder.reset(tracks, daughters);
    for (auto const& col : cols) {
      if (builders.v0Builder.collisionHasTooFewLambdas(col, lambdas, mcLambdaPartition, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.mcBuilder.fillCollisionWithLabel(col, mcCols, products.mcBuilderProducts);
      builders.v0Builder.processLambdasWithMc(col, lambdas, daughters, mcLambdaPartition, builders.trackBuilder, cache, products.v0BuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts,
                                              builders.mcBuilder, mcCols, mcParticles, mcMothers, mcPartonicMothers, products.mcBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processLambdasMcWithFitVars, "Process lambdas only with MC information, carrying through their fraction-extraction table (no tracks are written, the daughters go to the daughter table)", false);

  void processTracksLambdasMcWithFitVars(femtotables::FilteredFemtoMcCollisions const& cols,
                                         femtotables::FemtoMcTracksWithFitVars const& tracks, femtotables::FemtoMcDaughters const& daughters,
                                         femtotables::FemtoMcLambdas const& lambdas,
                                         o2::aod::FMcCols const& mcCols,
                                         femtotables::FemtoMcParticles const& mcParticles,
                                         o2::aod::FMcMothers const& mcMothers,
                                         o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    builders.mcBuilder.reset(mcCols, mcParticles);
    builders.trackBuilder.reset(tracks, daughters);
    for (auto const& col : cols) {
      if (builders.trackBuilder.collisionHasTooFewTracks(col, tracks, mcTrackWithFitVarsPartition1, mcTrackWithFitVarsPartition2, cache) ||
          builders.v0Builder.collisionHasTooFewLambdas(col, lambdas, mcLambdaPartition, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.mcBuilder.fillCollisionWithLabel(col, mcCols, products.mcBuilderProducts);
      builders.trackBuilder.processTracksWithMc(col, tracks, mcTrackWithFitVarsPartition1, mcTrackWithFitVarsPartition2, cache,
                                                products.trackBuilderProducts, products.collisionBuilderProducts,
                                                builders.mcBuilder, mcCols, mcParticles, mcMothers, mcPartonicMothers, products.mcBuilderProducts);
      builders.v0Builder.processLambdasWithMc(col, lambdas, daughters, mcLambdaPartition, builders.trackBuilder, cache, products.v0BuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts,
                                              builders.mcBuilder, mcCols, mcParticles, mcMothers, mcPartonicMothers, products.mcBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processTracksLambdasMcWithFitVars, "Process lambdas and tracks with MC information, carrying through the tracks' purity/DCA tables and the lambdas' fraction-extraction table", false);

  void processTracksXisMcWithFitVars(femtotables::FilteredFemtoMcCollisions const& cols,
                                     femtotables::FemtoMcTracksWithFitVars const& tracks, femtotables::FemtoMcDaughters const& daughters,
                                     femtotables::FemtoMcXis const& xis,
                                     o2::aod::FMcCols const& mcCols,
                                     femtotables::FemtoMcParticles const& mcParticles,
                                     o2::aod::FMcMothers const& mcMothers,
                                     o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    builders.mcBuilder.reset(mcCols, mcParticles);
    builders.trackBuilder.reset(tracks, daughters);
    for (auto const& col : cols) {
      if (builders.trackBuilder.collisionHasTooFewTracks(col, tracks, mcTrackWithFitVarsPartition1, mcTrackWithFitVarsPartition2, cache) ||
          builders.cascadeBuilder.collisionHasTooFewXis(col, xis, mcXiPartition, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.mcBuilder.fillCollisionWithLabel(col, mcCols, products.mcBuilderProducts);
      builders.trackBuilder.processTracksWithMc(col, tracks, mcTrackWithFitVarsPartition1, mcTrackWithFitVarsPartition2, cache,
                                                products.trackBuilderProducts, products.collisionBuilderProducts,
                                                builders.mcBuilder, mcCols, mcParticles, mcMothers, mcPartonicMothers, products.mcBuilderProducts);
      builders.cascadeBuilder.processXisWithMc(col, xis, daughters, mcXiPartition, builders.trackBuilder, cache, products.cascadeBuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts,
                                               builders.mcBuilder, mcCols, mcParticles, mcMothers, mcPartonicMothers, products.mcBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processTracksXisMcWithFitVars, "Process tracks and xis with MC information, carrying through the tracks' purity/DCA tables and the xis' fraction-extraction table", false);

  void processLambdasXisMcWithFitVars(femtotables::FilteredFemtoMcCollisions const& cols,
                                      femtotables::FemtoMcTracks const& tracks, femtotables::FemtoMcDaughters const& daughters,
                                      femtotables::FemtoMcLambdas const& lambdas,
                                      femtotables::FemtoMcXis const& xis,
                                      o2::aod::FMcCols const& mcCols,
                                      femtotables::FemtoMcParticles const& mcParticles,
                                      o2::aod::FMcMothers const& mcMothers,
                                      o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    builders.mcBuilder.reset(mcCols, mcParticles);
    builders.trackBuilder.reset(tracks, daughters);
    for (auto const& col : cols) {
      if (builders.v0Builder.collisionHasTooFewLambdas(col, lambdas, mcLambdaPartition, cache) ||
          builders.cascadeBuilder.collisionHasTooFewXis(col, xis, mcXiPartition, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.mcBuilder.fillCollisionWithLabel(col, mcCols, products.mcBuilderProducts);
      builders.v0Builder.processLambdasWithMc(col, lambdas, daughters, mcLambdaPartition, builders.trackBuilder, cache, products.v0BuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts,
                                              builders.mcBuilder, mcCols, mcParticles, mcMothers, mcPartonicMothers, products.mcBuilderProducts);
      builders.cascadeBuilder.processXisWithMc(col, xis, daughters, mcXiPartition, builders.trackBuilder, cache, products.cascadeBuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts,
                                               builders.mcBuilder, mcCols, mcParticles, mcMothers, mcPartonicMothers, products.mcBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processLambdasXisMcWithFitVars, "Process lambdas and xis with MC information, carrying through their fraction-extraction tables", false);

  void processTracksSigmaMc(femtotables::FilteredFemtoMcCollisions const& cols,
                            femtotables::FemtoMcTracks const& tracks, femtotables::FemtoMcDaughters const& daughters,
                            femtotables::FemtoMcSigma const& sigma,
                            o2::aod::FMcCols const& mcCols,
                            femtotables::FemtoMcParticles const& mcParticles,
                            o2::aod::FMcMothers const& mcMothers,
                            o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    // once per dataframe
    builders.mcBuilder.reset(mcCols, mcParticles);
    builders.trackBuilder.reset(tracks, daughters);

    for (auto const& col : cols) {
      if (builders.trackBuilder.collisionHasTooFewTracks(col, tracks, mcTrackPartition1, mcTrackPartition2, cache) || builders.kinkBuilder.collisionHasTooFewSigma(col, sigma, mcSigmaPartition, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.mcBuilder.fillCollisionWithLabel(col, mcCols, products.mcBuilderProducts);
      builders.trackBuilder.processTracksWithMc(col, tracks, mcTrackPartition1, mcTrackPartition2, cache,
                                                products.trackBuilderProducts, products.collisionBuilderProducts,
                                                builders.mcBuilder, mcCols, mcParticles, mcMothers, mcPartonicMothers, products.mcBuilderProducts);
      builders.kinkBuilder.processSigmaWithMc(col, sigma, daughters, mcSigmaPartition, builders.trackBuilder, cache, products.kinkBuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts,
                                              builders.mcBuilder, mcCols, mcParticles, mcMothers, mcPartonicMothers, products.mcBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processTracksSigmaMc, "Process sigma and tracks with MC information", false);

  void processTracksSigmaExtendedWithTofMc(femtotables::FilteredFemtoMcCollisions const& cols,
                                           femtotables::FemtoMcTracks const& tracks, femtotables::FemtoMcDaughters const& daughters,
                                           femtotables::FemtoMcSigmaExtendedWithTof const& sigma,
                                           o2::aod::FMcCols const& mcCols,
                                           femtotables::FemtoMcParticles const& mcParticles,
                                           o2::aod::FMcMothers const& mcMothers,
                                           o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    // once per dataframe
    builders.mcBuilder.reset(mcCols, mcParticles);
    builders.trackBuilder.reset(tracks, daughters);

    for (auto const& col : cols) {
      if (builders.trackBuilder.collisionHasTooFewTracks(col, tracks, mcTrackPartition1, mcTrackPartition2, cache) || builders.kinkBuilder.collisionHasTooFewSigma(col, sigma, mcSigmaExtendedWithTofPartition, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.mcBuilder.fillCollisionWithLabel(col, mcCols, products.mcBuilderProducts);
      builders.trackBuilder.processTracksWithMc(col, tracks, mcTrackPartition1, mcTrackPartition2, cache,
                                                products.trackBuilderProducts, products.collisionBuilderProducts,
                                                builders.mcBuilder, mcCols, mcParticles, mcMothers, mcPartonicMothers, products.mcBuilderProducts);
      builders.kinkBuilder.processSigmaWithMc(col, sigma, daughters, mcSigmaExtendedWithTofPartition, builders.trackBuilder, cache, products.kinkBuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts,
                                              builders.mcBuilder, mcCols, mcParticles, mcMothers, mcPartonicMothers, products.mcBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processTracksSigmaExtendedWithTofMc, "Process sigma (with SigmaExtras and SigmaTofPids) and tracks with MC information", false);

  void processTracksSigmaPlusMc(femtotables::FilteredFemtoMcCollisions const& cols,
                                femtotables::FemtoMcTracks const& tracks, femtotables::FemtoMcDaughters const& daughters,
                                femtotables::FemtoMcSigmaPlus const& sigmaplus,
                                o2::aod::FMcCols const& mcCols,
                                femtotables::FemtoMcParticles const& mcParticles,
                                o2::aod::FMcMothers const& mcMothers,
                                o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    // once per dataframe
    builders.mcBuilder.reset(mcCols, mcParticles);
    builders.trackBuilder.reset(tracks, daughters);

    for (auto const& col : cols) {
      if (builders.trackBuilder.collisionHasTooFewTracks(col, tracks, mcTrackPartition1, mcTrackPartition2, cache) || builders.kinkBuilder.collisionHasTooFewSigmaPlus(col, sigmaplus, mcSigmaPlusPartition, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.mcBuilder.fillCollisionWithLabel(col, mcCols, products.mcBuilderProducts);
      builders.trackBuilder.processTracksWithMc(col, tracks, mcTrackPartition1, mcTrackPartition2, cache,
                                                products.trackBuilderProducts, products.collisionBuilderProducts,
                                                builders.mcBuilder, mcCols, mcParticles, mcMothers, mcPartonicMothers, products.mcBuilderProducts);
      builders.kinkBuilder.processSigmaPlusWithMc(col, sigmaplus, daughters, mcSigmaPlusPartition, builders.trackBuilder, cache, products.kinkBuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts,
                                                  builders.mcBuilder, mcCols, mcParticles, mcMothers, mcPartonicMothers, products.mcBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processTracksSigmaPlusMc, "Process sigmaPlus and tracks with MC information", false);

  void processTracksSigmaPlusExtendedWithTofMc(femtotables::FilteredFemtoMcCollisions const& cols,
                                               femtotables::FemtoMcTracks const& tracks, femtotables::FemtoMcDaughters const& daughters,
                                               femtotables::FemtoMcSigmaPlusExtendedWithTof const& sigmaplus,
                                               o2::aod::FMcCols const& mcCols,
                                               femtotables::FemtoMcParticles const& mcParticles,
                                               o2::aod::FMcMothers const& mcMothers,
                                               o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    // once per dataframe
    builders.mcBuilder.reset(mcCols, mcParticles);
    builders.trackBuilder.reset(tracks, daughters);

    for (auto const& col : cols) {
      if (builders.trackBuilder.collisionHasTooFewTracks(col, tracks, mcTrackPartition1, mcTrackPartition2, cache) || builders.kinkBuilder.collisionHasTooFewSigmaPlus(col, sigmaplus, mcSigmaPlusExtendedWithTofPartition, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.mcBuilder.fillCollisionWithLabel(col, mcCols, products.mcBuilderProducts);
      builders.trackBuilder.processTracksWithMc(col, tracks, mcTrackPartition1, mcTrackPartition2, cache,
                                                products.trackBuilderProducts, products.collisionBuilderProducts,
                                                builders.mcBuilder, mcCols, mcParticles, mcMothers, mcPartonicMothers, products.mcBuilderProducts);
      builders.kinkBuilder.processSigmaPlusWithMc(col, sigmaplus, daughters, mcSigmaPlusExtendedWithTofPartition, builders.trackBuilder, cache, products.kinkBuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts,
                                                  builders.mcBuilder, mcCols, mcParticles, mcMothers, mcPartonicMothers, products.mcBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processTracksSigmaPlusExtendedWithTofMc, "Process sigmaPlus (with SigmaPlusExtras and SigmaPlusTofPids) and tracks with MC information", false);

  void processTracksSigmaPlusPcmMc(femtotables::FilteredFemtoMcCollisions const& cols,
                                   femtotables::FemtoMcTracks const& tracks, femtotables::FemtoMcDaughters const& daughters,
                                   femtotables::FemtoMcSigmaPlusPcm const& sigmapluspcm,
                                   o2::aod::FMcCols const& mcCols,
                                   femtotables::FemtoMcParticles const& mcParticles,
                                   o2::aod::FMcMothers const& mcMothers,
                                   o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    // once per dataframe
    builders.mcBuilder.reset(mcCols, mcParticles);
    builders.trackBuilder.reset(tracks, daughters);

    for (auto const& col : cols) {
      if (builders.trackBuilder.collisionHasTooFewTracks(col, tracks, mcTrackPartition1, mcTrackPartition2, cache) || builders.kinkBuilder.collisionHasTooFewSigmaPlusPcm(col, sigmapluspcm, mcSigmaPlusPcmPartition, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.mcBuilder.fillCollisionWithLabel(col, mcCols, products.mcBuilderProducts);
      builders.trackBuilder.processTracksWithMc(col, tracks, mcTrackPartition1, mcTrackPartition2, cache,
                                                products.trackBuilderProducts, products.collisionBuilderProducts,
                                                builders.mcBuilder, mcCols, mcParticles, mcMothers, mcPartonicMothers, products.mcBuilderProducts);
      builders.kinkBuilder.processSigmaPlusPcmWithMc(col, sigmapluspcm, daughters, mcSigmaPlusPcmPartition, builders.trackBuilder, cache, products.kinkBuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts,
                                                     builders.mcBuilder, mcCols, mcParticles, mcMothers, mcPartonicMothers, products.mcBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processTracksSigmaPlusPcmMc, "Process sigmaPlusPcm (with SigmaPlusPcmMlScores, selected on the BDT score) and tracks with MC information", false);

  void processTracksSigmaPlusPcmExtendedMc(femtotables::FilteredFemtoMcCollisions const& cols,
                                           femtotables::FemtoMcTracks const& tracks, femtotables::FemtoMcDaughters const& daughters,
                                           femtotables::FemtoMcSigmaPlusPcmExtended const& sigmapluspcm,
                                           o2::aod::FMcCols const& mcCols,
                                           femtotables::FemtoMcParticles const& mcParticles,
                                           o2::aod::FMcMothers const& mcMothers,
                                           o2::aod::FMcPartMoths const& mcPartonicMothers)
  {
    // once per dataframe
    builders.mcBuilder.reset(mcCols, mcParticles);
    builders.trackBuilder.reset(tracks, daughters);

    for (auto const& col : cols) {
      if (builders.trackBuilder.collisionHasTooFewTracks(col, tracks, mcTrackPartition1, mcTrackPartition2, cache) || builders.kinkBuilder.collisionHasTooFewSigmaPlusPcm(col, sigmapluspcm, mcSigmaPlusPcmExtendedPartition, cache)) {
        continue;
      }
      if (builders.collisionBuilder.collisionFailsDownsampling()) {
        continue;
      }
      builders.collisionBuilder.processCollision(col, products.collisionBuilderProducts);
      builders.mcBuilder.fillCollisionWithLabel(col, mcCols, products.mcBuilderProducts);
      builders.trackBuilder.processTracksWithMc(col, tracks, mcTrackPartition1, mcTrackPartition2, cache,
                                                products.trackBuilderProducts, products.collisionBuilderProducts,
                                                builders.mcBuilder, mcCols, mcParticles, mcMothers, mcPartonicMothers, products.mcBuilderProducts);
      builders.kinkBuilder.processSigmaPlusPcmWithMc(col, sigmapluspcm, daughters, mcSigmaPlusPcmExtendedPartition, builders.trackBuilder, cache, products.kinkBuilderProducts, products.trackBuilderProducts, products.collisionBuilderProducts,
                                                     builders.mcBuilder, mcCols, mcParticles, mcMothers, mcPartonicMothers, products.mcBuilderProducts);
    }
  }
  PROCESS_SWITCH(FemtoProducerDerivedToDerived, processTracksSigmaPlusPcmExtendedMc, "Process sigmaPlusPcm (with SigmaPlusPcmMlScores and SigmaPlusPcmExtras, selected on the BDT score) and tracks with MC information", false);
};

o2::framework::WorkflowSpec defineDataProcessing(o2::framework::ConfigContext const& context)
{
  o2::framework::WorkflowSpec workflow{adaptAnalysisTask<FemtoProducerDerivedToDerived>(context)};
  return workflow;
}
