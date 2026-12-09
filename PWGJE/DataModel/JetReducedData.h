// Copyright 2019-2020 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

///
/// \brief Table definitions for reduced data model for jets
///
/// \author Nima Zardoshti <nima.zardoshti@cern.ch>

#ifndef PWGJE_DATAMODEL_JETREDUCEDDATA_H_
#define PWGJE_DATAMODEL_JETREDUCEDDATA_H_

#include "PWGJE/Core/JetDerivedDataUtilities.h"

#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/DataTypes.h>
#include <SimulationDataFormat/MCGenProperties.h>

#include <cmath>
#include <cstdint>
#include <vector>

namespace o2::aod
{

namespace jbc
{
DECLARE_SOA_INDEX_COLUMN(BC, bc);
DECLARE_SOA_COLUMN(RunNumber, runNumber, int);
DECLARE_SOA_COLUMN(GlobalBC, globalBC, uint64_t);
DECLARE_SOA_COLUMN(Timestamp, timestamp, uint64_t);
DECLARE_SOA_COLUMN(TriggerMask, triggerMask, uint64_t);
DECLARE_SOA_BITMAP_COLUMN(Alias, alias, 32);
DECLARE_SOA_BITMAP_COLUMN(Selection, selection, 64);
DECLARE_SOA_BITMAP_COLUMN(Rct, rct, 32);
DECLARE_SOA_COLUMN(Counts, counts, int);
DECLARE_SOA_COLUMN(CountsWithTVX, countsWithTVX, int);
DECLARE_SOA_COLUMN(CountsWithTVXAndNoTFB, countsWithTVXAndNoTFB, int);
DECLARE_SOA_COLUMN(CountsWithTVXAndNoTFBAndNoITSROFB, countsWithTVXAndNoTFBAndNoITSROFB, int);
} // namespace jbc

DECLARE_SOA_TABLE_STAGED(JBCs, "JBC",
                         o2::soa::Index<>,
                         jbc::RunNumber,
                         jbc::GlobalBC,
                         jbc::TriggerMask,
                         jbc::Timestamp,
                         jbc::Alias,
                         jbc::Selection,
                         jbc::Rct);

using JBC = JBCs::iterator;
using StoredJBC = StoredJBCs::iterator;

DECLARE_SOA_TABLE_STAGED(JBCPIs, "JBCPI",
                         jbc::BCId);

DECLARE_SOA_TABLE_STAGED(BCCounts, "BCCOUNT",
                         jbc::Counts,
                         jbc::CountsWithTVX,
                         jbc::CountsWithTVXAndNoTFB,
                         jbc::CountsWithTVXAndNoTFBAndNoITSROFB);

namespace jcollision
{
DECLARE_SOA_INDEX_COLUMN(Collision, collision);
DECLARE_SOA_INDEX_COLUMN(JBC, bc);
DECLARE_SOA_COLUMN(PosX, posX, float);
DECLARE_SOA_COLUMN(PosY, posY, float);
DECLARE_SOA_COLUMN(PosZ, posZ, float);
DECLARE_SOA_COLUMN(CollisionTime, collisionTime, float);
DECLARE_SOA_COLUMN(MultFV0A, multFV0A, float);
DECLARE_SOA_COLUMN(MultFV0C, multFV0C, float);
DECLARE_SOA_DYNAMIC_COLUMN(MultFV0M, multFV0M,
                           [](float multFV0A, float multFV0C) -> float { return multFV0A + multFV0C; });
DECLARE_SOA_COLUMN(MultFT0A, multFT0A, float);
DECLARE_SOA_COLUMN(MultFT0C, multFT0C, float);
DECLARE_SOA_DYNAMIC_COLUMN(MultFT0M, multFT0M,
                           [](float multFT0A, float multFT0C) -> float { return multFT0A + multFT0C; });
DECLARE_SOA_COLUMN(CentFV0A, centFV0A, float);
DECLARE_SOA_COLUMN(CentFV0M, centFV0M, float); // only Run 2
DECLARE_SOA_COLUMN(CentFT0A, centFT0A, float);
DECLARE_SOA_COLUMN(CentFT0C, centFT0C, float);
DECLARE_SOA_COLUMN(CentFT0M, centFT0M, float);
DECLARE_SOA_COLUMN(CentFT0CVariant1, centFT0CVariant1, float);
DECLARE_SOA_COLUMN(CentralityVariant1, centralityVariant1, float);
DECLARE_SOA_COLUMN(AmplitudesFV0, amplitudesFV0, std::vector<float>);
DECLARE_SOA_COLUMN(AmplitudesFT0A, amplitudesFT0A, std::vector<float>);
DECLARE_SOA_COLUMN(AmplitudesFT0C, amplitudesFT0C, std::vector<float>);
DECLARE_SOA_COLUMN(AmplitudesFDDA, amplitudesFDDA, std::vector<float>);
DECLARE_SOA_COLUMN(AmplitudesFDDC, amplitudesFDDC, std::vector<float>);
DECLARE_SOA_COLUMN(EnergyCommonZNA, energyCommonZNA, float);
DECLARE_SOA_COLUMN(EnergyCommonZNC, energyCommonZNC, float);
DECLARE_SOA_COLUMN(TimeZNA, timeZNA, float);
DECLARE_SOA_COLUMN(TimeZNC, timeZNC, float);
DECLARE_SOA_COLUMN(HadronicRate, hadronicRate, float);
DECLARE_SOA_COLUMN(Weight, weight, float);
DECLARE_SOA_COLUMN(GetSubGeneratorId, getSubGeneratorId, int);
DECLARE_SOA_COLUMN(EventSel, eventSel, uint16_t); // if the type is changed it also needs to be changed in derived data utilities and the writer
DECLARE_SOA_BITMAP_COLUMN(Alias, alias, 32);
DECLARE_SOA_BITMAP_COLUMN(Rct, rct, 32);
DECLARE_SOA_COLUMN(TrackOccupancyInTimeRange, trackOccupancyInTimeRange, int);
DECLARE_SOA_COLUMN(TriggerSel, triggerSel, uint64_t);
DECLARE_SOA_COLUMN(ChargedTriggerSel, chargedTriggerSel, uint8_t);
DECLARE_SOA_COLUMN(FullTriggerSel, fullTriggerSel, uint32_t);
DECLARE_SOA_COLUMN(ChargedHFTriggerSel, chargedHFTriggerSel, uint8_t);
DECLARE_SOA_COLUMN(Counts, counts, int);
DECLARE_SOA_COLUMN(CountsWithTVX, countsWithTVX, int);
DECLARE_SOA_COLUMN(CountsWithTVXAndZVertexAndSel8, countsWithTVXAndZVertexAndSel8, int);
DECLARE_SOA_COLUMN(CountsWithTVXAndZVertexAndSel8Full, countsWithTVXAndZVertexAndSel8Full, int);
DECLARE_SOA_COLUMN(CountsWithTVXAndZVertexAndSel8FullPbPb, countsWithTVXAndZVertexAndSel8FullPbPb, int);
DECLARE_SOA_COLUMN(CountsWithTVXAndZVertexAndSelMC, countsWithTVXAndZVertexAndSelMC, int);
DECLARE_SOA_COLUMN(CountsWithTVXAndZVertexAndSelMCFull, countsWithTVXAndZVertexAndSelMCFull, int);
DECLARE_SOA_COLUMN(CountsWithTVXAndZVertexAndSelMCFullPbPb, countsWithTVXAndZVertexAndSelMCFullPbPb, int);
DECLARE_SOA_COLUMN(CountsWithTVXAndZVertexAndSelUnanchoredMC, countsWithTVXAndZVertexAndSelUnanchoredMC, int);
DECLARE_SOA_COLUMN(CountsWithTVXAndZVertexAndSelTVX, countsWithTVXAndZVertexAndSelTVX, int);
DECLARE_SOA_COLUMN(CountsWithTVXAndZVertexAndSel7, countsWithTVXAndZVertexAndSel7, int);
DECLARE_SOA_COLUMN(CountsWithTVXAndZVertexAndSel7KINT7, countsWithTVXAndZVertexAndSel7KINT7, int);
DECLARE_SOA_COLUMN(CountsWithCustomSelection, countsWithCustomSelection, int);
DECLARE_SOA_COLUMN(IsAmbiguous, isAmbiguous, bool);
DECLARE_SOA_COLUMN(IsEMCALReadout, isEmcalReadout, bool);
DECLARE_SOA_COLUMN(IsOutlier, isOutlier, bool);
} // namespace jcollision

DECLARE_SOA_TABLE_STAGED(JCollisions, "JCOLLISION",
                         o2::soa::Index<>,
                         jcollision::JBCId,
                         jcollision::PosX,
                         jcollision::PosY,
                         jcollision::PosZ,
                         jcollision::CollisionTime,
                         jcollision::MultFV0A,
                         jcollision::MultFV0C,
                         jcollision::MultFV0M<jcollision::MultFV0A, jcollision::MultFV0C>,
                         jcollision::MultFT0A,
                         jcollision::MultFT0C,
                         jcollision::MultFT0M<jcollision::MultFT0A, jcollision::MultFT0C>,
                         jcollision::CentFV0A,
                         jcollision::CentFV0M,
                         jcollision::CentFT0A,
                         jcollision::CentFT0C,
                         jcollision::CentFT0M,
                         jcollision::CentFT0CVariant1,
                         jcollision::HadronicRate,
                         jcollision::TrackOccupancyInTimeRange,
                         jcollision::Alias,
                         jcollision::EventSel,
                         jcollision::Rct,
                         jcollision::TriggerSel);

using JCollision = JCollisions::iterator;
using StoredJCollision = StoredJCollisions::iterator;

DECLARE_SOA_TABLE_STAGED(JCollisionUPCs, "JCOLLISIONUPC",
                         jcollision::AmplitudesFV0,
                         jcollision::AmplitudesFT0A,
                         jcollision::AmplitudesFT0C,
                         jcollision::AmplitudesFDDA,
                         jcollision::AmplitudesFDDC,
                         jcollision::EnergyCommonZNA,
                         jcollision::EnergyCommonZNC,
                         jcollision::TimeZNA,
                         jcollision::TimeZNC);

DECLARE_SOA_TABLE_STAGED(JCollisionMcInfos, "JCOLLISIONMCINFO",
                         jcollision::Weight,
                         jcollision::GetSubGeneratorId);

DECLARE_SOA_TABLE_STAGED(JCollisionOutliers, "JCOLLISIONOUTLR",
                         jcollision::IsOutlier);

DECLARE_SOA_TABLE_STAGED(JEMCCollisionLbs, "JEMCCOLLISIONLB",
                         jcollision::IsAmbiguous,
                         jcollision::IsEMCALReadout);
using JEMCCollisionLb = JEMCCollisionLbs::iterator;
using StoredJEMCCollisionLb = StoredJEMCCollisionLbs::iterator;

DECLARE_SOA_TABLE_STAGED(JCollisionPIs, "JCOLLISIONPI",
                         jcollision::CollisionId);

DECLARE_SOA_TABLE(JChTrigSels, "AOD", "JCHTRIGSEL",
                  jcollision::ChargedTriggerSel);

DECLARE_SOA_TABLE(JFullTrigSels, "AOD", "JFULLTRIGSEL",
                  jcollision::FullTriggerSel);

DECLARE_SOA_TABLE(JChHFTrigSels, "AOD", "JCHHFTRIGSEL",
                  jcollision::ChargedHFTriggerSel);

DECLARE_SOA_TABLE_STAGED(CollisionCounts, "COLLCOUNT",
                         jcollision::Counts,
                         jcollision::CountsWithTVX,
                         jcollision::CountsWithTVXAndZVertexAndSel8,
                         jcollision::CountsWithTVXAndZVertexAndSel8Full,
                         jcollision::CountsWithTVXAndZVertexAndSel8FullPbPb,
                         jcollision::CountsWithTVXAndZVertexAndSelMC,
                         jcollision::CountsWithTVXAndZVertexAndSelMCFull,
                         jcollision::CountsWithTVXAndZVertexAndSelMCFullPbPb,
                         jcollision::CountsWithTVXAndZVertexAndSelUnanchoredMC,
                         jcollision::CountsWithTVXAndZVertexAndSelTVX,
                         jcollision::CountsWithTVXAndZVertexAndSel7,
                         jcollision::CountsWithTVXAndZVertexAndSel7KINT7,
                         jcollision::CountsWithCustomSelection);

namespace jmccollision
{
DECLARE_SOA_INDEX_COLUMN(McCollision, mcCollision);
DECLARE_SOA_INDEX_COLUMN(JBC, bc);
DECLARE_SOA_COLUMN(PosX, posX, float);
DECLARE_SOA_COLUMN(PosY, posY, float);
DECLARE_SOA_COLUMN(PosZ, posZ, float);
DECLARE_SOA_COLUMN(MultFV0A, multFV0A, float);
DECLARE_SOA_COLUMN(MultFT0A, multFT0A, float);
DECLARE_SOA_COLUMN(MultFT0C, multFT0C, float);
DECLARE_SOA_COLUMN(CentFT0M, centFT0M, float);
DECLARE_SOA_COLUMN(HadronicRate, hadronicRate, float);
DECLARE_SOA_COLUMN(Weight, weight, float);
DECLARE_SOA_COLUMN(Accepted, accepted, uint64_t);
DECLARE_SOA_COLUMN(Attempted, attempted, uint64_t);
DECLARE_SOA_COLUMN(XsectGen, xsectGen, float);
DECLARE_SOA_COLUMN(XsectErr, xsectErr, float);
DECLARE_SOA_COLUMN(PtHard, ptHard, float);
DECLARE_SOA_COLUMN(IsOutlier, isOutlier, bool);
DECLARE_SOA_COLUMN(EventSel, eventSel, uint16_t);
DECLARE_SOA_BITMAP_COLUMN(Rct, rct, 32);
DECLARE_SOA_COLUMN(GetGeneratorId, getGeneratorId, int);
DECLARE_SOA_COLUMN(GetSubGeneratorId, getSubGeneratorId, int);
DECLARE_SOA_COLUMN(GetSourceId, getSourceId, int);
DECLARE_SOA_COLUMN(ImpactParameter, impactParameter, float);
DECLARE_SOA_COLUMN(EventPlaneAngle, eventPlaneAngle, float);

} // namespace jmccollision
DECLARE_SOA_TABLE_STAGED(JMcCollisions, "JMCCOLLISION",
                         o2::soa::Index<>,
                         jmccollision::JBCId,
                         jmccollision::PosX,
                         jmccollision::PosY,
                         jmccollision::PosZ,
                         jmccollision::MultFV0A,
                         jmccollision::MultFT0A,
                         jmccollision::MultFT0C,
                         jmccollision::CentFT0M,
                         jmccollision::HadronicRate,
                         jmccollision::Weight,
                         jmccollision::Accepted,
                         jmccollision::Attempted,
                         jmccollision::XsectGen,
                         jmccollision::XsectErr,
                         jmccollision::PtHard,
                         jmccollision::EventSel,
                         jmccollision::Rct,
                         jmccollision::GetGeneratorId,
                         jmccollision::GetSubGeneratorId,
                         jmccollision::GetSourceId,
                         jmccollision::ImpactParameter,
                         jmccollision::EventPlaneAngle);

using JMcCollision = JMcCollisions::iterator;
using StoredJMcCollision = StoredJMcCollisions::iterator;

DECLARE_SOA_TABLE_STAGED(JMcCollisionPIs, "JMCCOLLISIONPI",
                         jmccollision::McCollisionId);

namespace jmccollisionlb
{
DECLARE_SOA_INDEX_COLUMN(JMcCollision, mcCollision);
}

DECLARE_SOA_TABLE_STAGED(JMcCollisionLbs, "JMCCOLLISIONLB",
                         jmccollisionlb::JMcCollisionId);

DECLARE_SOA_TABLE_STAGED(JMcCollisionOutliers, "JMCCOLLISIONOUTLR",
                         jmccollision::IsOutlier);

namespace jtrack
{
DECLARE_SOA_INDEX_COLUMN(JCollision, collision);
DECLARE_SOA_INDEX_COLUMN(Track, track);
DECLARE_SOA_COLUMN(Pt, pt, float);
DECLARE_SOA_COLUMN(Eta, eta, float);
DECLARE_SOA_COLUMN(Phi, phi, float);
DECLARE_SOA_COLUMN(DCAX, dcaX, float);
DECLARE_SOA_COLUMN(DCAY, dcaY, float);
DECLARE_SOA_COLUMN(DCAZ, dcaZ, float);
DECLARE_SOA_COLUMN(DCAXY, dcaXY, float);
DECLARE_SOA_COLUMN(DCAXYZ, dcaXYZ, float);
DECLARE_SOA_COLUMN(SigmaDCAZ, sigmadcaZ, float);
DECLARE_SOA_COLUMN(SigmaDCAXY, sigmadcaXY, float);
DECLARE_SOA_COLUMN(SigmaDCAXYZ, sigmadcaXYZ, float);
DECLARE_SOA_COLUMN(Sigma1Pt, sigma1Pt, float);
DECLARE_SOA_COLUMN(TrackSel, trackSel, uint8_t);
DECLARE_SOA_DYNAMIC_COLUMN(Px, px,
                           [](float pt, float phi) -> float { return pt * std::cos(phi); });
DECLARE_SOA_DYNAMIC_COLUMN(Py, py,
                           [](float pt, float phi) -> float { return pt * std::sin(phi); });
DECLARE_SOA_DYNAMIC_COLUMN(Pz, pz,
                           [](float pt, float eta) -> float { return pt * std::sinh(eta); });
DECLARE_SOA_DYNAMIC_COLUMN(P, p,
                           [](float pt, float eta) -> float { return pt * std::cosh(eta); });
DECLARE_SOA_DYNAMIC_COLUMN(Energy, energy,
                           [](float pt, float eta) -> float { return std::sqrt((pt * std::cosh(eta) * pt * std::cosh(eta)) + (jetderiveddatautilities::mPion * jetderiveddatautilities::mPion)); });
DECLARE_SOA_DYNAMIC_COLUMN(Sign, sign,
                           [](uint8_t trackSel) -> int {
                             if (trackSel & (1 << jetderiveddatautilities::JTrackSel::trackSign)) {
                               return 1;
                             } else {
                               return -1;
                             }
                           });
} // namespace jtrack

namespace jfwdtrack
{
DECLARE_SOA_INDEX_COLUMN(FwdTrack, track);
}

DECLARE_SOA_TABLE_STAGED(JTracks, "JTRACK",
                         o2::soa::Index<>,
                         jtrack::JCollisionId,
                         jtrack::Pt,
                         jtrack::Eta,
                         jtrack::Phi,
                         jtrack::TrackSel,
                         jtrack::Px<jtrack::Pt, jtrack::Phi>,
                         jtrack::Py<jtrack::Pt, jtrack::Phi>,
                         jtrack::Pz<jtrack::Pt, jtrack::Eta>,
                         jtrack::P<jtrack::Pt, jtrack::Eta>,
                         jtrack::Energy<jtrack::Pt, jtrack::Eta>,
                         jtrack::Sign<jtrack::TrackSel>);

using JTrack = JTracks::iterator;
using StoredJTrack = StoredJTracks::iterator;

DECLARE_SOA_TABLE_STAGED(JTrackExtras, "JTRACKEXTRA",
                         jtrack::DCAX,
                         jtrack::DCAY,
                         jtrack::DCAZ,
                         jtrack::DCAXY,
                         jtrack::DCAXYZ,
                         jtrack::SigmaDCAZ,
                         jtrack::SigmaDCAXY,
                         jtrack::SigmaDCAXYZ,
                         jtrack::Sigma1Pt);

DECLARE_SOA_TABLE_STAGED(JTrackPIs, "JTRACKPI",
                         jtrack::TrackId);

DECLARE_SOA_TABLE_STAGED(JFwdTracks, "JFWDTRACK",
                         o2::soa::Index<>,
                         jtrack::JCollisionId,
                         jtrack::Pt,
                         jtrack::Eta,
                         jtrack::Phi);

using JFwdTrack = JFwdTracks::iterator;
using StoredJFwdTrack = StoredJFwdTracks::iterator;

DECLARE_SOA_TABLE_STAGED(JFwdTrackPIs, "JFWDTRACKPI",
                         jfwdtrack::FwdTrackId);

namespace jmcparticle
{
DECLARE_SOA_INDEX_COLUMN(JMcCollision, mcCollision);
DECLARE_SOA_INDEX_COLUMN(McParticle, mcParticle);
DECLARE_SOA_COLUMN(Pt, pt, float);
DECLARE_SOA_COLUMN(Eta, eta, float);
DECLARE_SOA_COLUMN(Phi, phi, float);
DECLARE_SOA_COLUMN(Y, y, float);
DECLARE_SOA_COLUMN(E, e, float);
DECLARE_SOA_COLUMN(PdgCode, pdgCode, int);
DECLARE_SOA_COLUMN(StatusCode, statusCode, int);
DECLARE_SOA_COLUMN(Flags, flags, uint8_t);
DECLARE_SOA_COLUMN(Vx, vx, float);
DECLARE_SOA_COLUMN(Vy, vy, float);
DECLARE_SOA_COLUMN(Vz, vz, float);

DECLARE_SOA_SELF_ARRAY_INDEX_COLUMN(Mothers, mothers);
DECLARE_SOA_SELF_SLICE_INDEX_COLUMN(Daughters, daughters);

DECLARE_SOA_DYNAMIC_COLUMN(Px, px,
                           [](float pt, float phi) -> float { return pt * std::cos(phi); });
DECLARE_SOA_DYNAMIC_COLUMN(Py, py,
                           [](float pt, float phi) -> float { return pt * std::sin(phi); });
DECLARE_SOA_DYNAMIC_COLUMN(Pz, pz,
                           [](float pt, float eta) -> float { return pt * std::sinh(eta); });
DECLARE_SOA_DYNAMIC_COLUMN(P, p,
                           [](float pt, float eta) -> float { return pt * std::cosh(eta); });
DECLARE_SOA_DYNAMIC_COLUMN(Energy, energy,
                           [](float e) -> float { return e; });

DECLARE_SOA_DYNAMIC_COLUMN(ProducedByGenerator, producedByGenerator, //! True if particle produced by the generator (==TMCProcess::kPrimary); False if by the transport code
                           [](uint8_t flags) -> bool { return (flags & o2::aod::mcparticle::enums::ProducedByTransport) == 0x0; });
DECLARE_SOA_DYNAMIC_COLUMN(FromBackgroundEvent, fromBackgroundEvent, //! Particle from background event
                           [](uint8_t flags) -> bool { return (flags & o2::aod::mcparticle::enums::FromBackgroundEvent) == o2::aod::mcparticle::enums::FromBackgroundEvent; });
DECLARE_SOA_DYNAMIC_COLUMN(GetProcess, getProcess, //! The VMC physics code (as int) that generated this particle (see header TMCProcess.h in ROOT)
                           [](uint8_t flags, int statusCode) -> int { if ((flags & o2::aod::mcparticle::enums::ProducedByTransport) == 0x0) { return 0 /*TMCProcess::kPrimary*/; } else { return statusCode; } });
DECLARE_SOA_DYNAMIC_COLUMN(GetGenStatusCode, getGenStatusCode, //! The native status code put by the generator, or -1 if a particle produced during transport
                           [](uint8_t flags, int statusCode) -> int { if ((flags & o2::aod::mcparticle::enums::ProducedByTransport) == 0x0) { return o2::mcgenstatus::getGenStatusCode(statusCode); } else { return -1; } });
DECLARE_SOA_DYNAMIC_COLUMN(GetHepMCStatusCode, getHepMCStatusCode, //! The HepMC status code put by the generator, or -1 if a particle produced during transport
                           [](uint8_t flags, int statusCode) -> int { if ((flags & o2::aod::mcparticle::enums::ProducedByTransport) == 0x0) { return o2::mcgenstatus::getHepMCStatusCode(statusCode); } else { return -1; } });
DECLARE_SOA_DYNAMIC_COLUMN(IsPhysicalPrimary, isPhysicalPrimary, //! True if particle is considered a physical primary according to the ALICE definition
                           [](uint8_t flags) -> bool { return (flags & o2::aod::mcparticle::enums::PhysicalPrimary) == o2::aod::mcparticle::enums::PhysicalPrimary; });

} // namespace jmcparticle

DECLARE_SOA_TABLE_STAGED(JMcParticles, "JMCPARTICLE",
                         o2::soa::Index<>,
                         jmcparticle::JMcCollisionId,
                         jmcparticle::Pt,
                         jmcparticle::Eta,
                         jmcparticle::Phi,
                         jmcparticle::Y,
                         jmcparticle::E,
                         jmcparticle::PdgCode,
                         jmcparticle::StatusCode,
                         jmcparticle::Flags,
                         jmcparticle::Vx,
                         jmcparticle::Vy,
                         jmcparticle::Vz,
                         jmcparticle::MothersIds,
                         jmcparticle::DaughtersIdSlice,
                         jmcparticle::Px<jmcparticle::Pt, jmcparticle::Phi>,
                         jmcparticle::Py<jmcparticle::Pt, jmcparticle::Phi>,
                         jmcparticle::Pz<jmcparticle::Pt, jmcparticle::Eta>,
                         jmcparticle::P<jmcparticle::Pt, jmcparticle::Eta>,
                         jmcparticle::Energy<jmcparticle::E>,
                         jmcparticle::ProducedByGenerator<jmcparticle::Flags>,
                         jmcparticle::FromBackgroundEvent<jmcparticle::Flags>,
                         jmcparticle::GetProcess<jmcparticle::Flags, jmcparticle::StatusCode>,
                         jmcparticle::GetGenStatusCode<jmcparticle::Flags, jmcparticle::StatusCode>,
                         jmcparticle::GetHepMCStatusCode<jmcparticle::Flags, jmcparticle::StatusCode>,
                         jmcparticle::IsPhysicalPrimary<jmcparticle::Flags>);

using JMcParticle = JMcParticles::iterator;
using StoredJMcParticle = StoredJMcParticles::iterator;

DECLARE_SOA_TABLE_STAGED(JMcParticlePIs, "JMCPARTICLEPI",
                         jmcparticle::McParticleId);

namespace jmctracklb
{
DECLARE_SOA_INDEX_COLUMN(JMcParticle, mcParticle);
}

namespace jmcfwdtracklb
{
DECLARE_SOA_INDEX_COLUMN(JMcParticle, mcParticle);
}

DECLARE_SOA_TABLE_STAGED(JMcTrackLbs, "JMCTRACKLB", //! Table joined to the track table containing the MC index
                         jmctracklb::JMcParticleId);

DECLARE_SOA_TABLE_STAGED(JMcFwdTrackLbs, "JMCFWDTRACKLB", //! Table joined to the track table containing the MC index
                         jmcfwdtracklb::JMcParticleId);

namespace jcluster
{
DECLARE_SOA_INDEX_COLUMN(JCollision, collision);                       //! collisionID used as index for matched clusters
DECLARE_SOA_INDEX_COLUMN(EMCALCluster, cluster);                       //! cluster ID of original cluster
DECLARE_SOA_ARRAY_INDEX_COLUMN(JTrack, matchedTracks);                 // ! array of indices to tracks matched to the cluster
DECLARE_SOA_COLUMN(ID, id, int);                                       //! cluster ID identifying cluster in event
DECLARE_SOA_COLUMN(Energy, energy, float);                             //! cluster energy (GeV)
DECLARE_SOA_COLUMN(CoreEnergy, coreEnergy, float);                     //! cluster core energy (GeV)
DECLARE_SOA_COLUMN(RawEnergy, rawEnergy, float);                       //! raw cluster energy (GeV)
DECLARE_SOA_COLUMN(Eta, eta, float);                                   //! cluster pseudorapidity (calculated using vertex)
DECLARE_SOA_COLUMN(Phi, phi, float);                                   //! cluster azimuthal angle (calculated using vertex)
DECLARE_SOA_COLUMN(M02, m02, float);                                   //! shower shape long axis
DECLARE_SOA_COLUMN(M20, m20, float);                                   //! shower shape short axis
DECLARE_SOA_COLUMN(NCells, nCells, int);                               //! number of cells in cluster
DECLARE_SOA_COLUMN(Time, time, float);                                 //! cluster time (ns)
DECLARE_SOA_COLUMN(IsExotic, isExotic, bool);                          //! flag to mark cluster as exotic
DECLARE_SOA_COLUMN(DistanceToBadChannel, distanceToBadChannel, float); //! distance to bad channel
DECLARE_SOA_COLUMN(NLM, nlm, int);                                     //! number of local maxima
DECLARE_SOA_COLUMN(Definition, definition, int);                       //! cluster definition, see EMCALClusterDefinition.h
DECLARE_SOA_COLUMN(LeadingCellEnergy, leadingCellEnergy, float);       //! energy of leading cell in the cluster
DECLARE_SOA_COLUMN(SubleadingCellEnergy, subleadingCellEnergy, float); //! energy of leading cell in the cluster
DECLARE_SOA_COLUMN(LeadingCellNumber, leadingCellNumber, int);         //! energy of leading cell in the cluster
DECLARE_SOA_COLUMN(SubleadingCellNumber, subleadingCellNumber, int);   //! energy of leading cell in the cluster

} // namespace jcluster

DECLARE_SOA_TABLE_STAGED(JClusters, "JCLUSTER", //!
                         o2::soa::Index<>, jcluster::JCollisionId, jcluster::ID, jcluster::Energy,
                         jcluster::CoreEnergy, jcluster::RawEnergy, jcluster::Eta, jcluster::Phi,
                         jcluster::M02, jcluster::M20, jcluster::NCells, jcluster::Time,
                         jcluster::IsExotic, jcluster::DistanceToBadChannel, jcluster::NLM, jcluster::Definition,
                         jcluster::LeadingCellEnergy, jcluster::SubleadingCellEnergy, jcluster::LeadingCellNumber, jcluster::SubleadingCellNumber);

using JCluster = JClusters::iterator;
using StoredJCluster = StoredJClusters::iterator;

DECLARE_SOA_TABLE_STAGED(JClusterPIs, "JCLUSTERPI",
                         jcluster::EMCALClusterId);

DECLARE_SOA_TABLE_STAGED(JClusterTracks, "JCLUSTERTRACK", //!
                         jcluster::JTrackIds);

namespace jemctrack
{
DECLARE_SOA_INDEX_COLUMN(JCluster, cluster);
DECLARE_SOA_INDEX_COLUMN(JTrack, track);
DECLARE_SOA_COLUMN(EtaEMCAL, etaEmcal, float);
DECLARE_SOA_COLUMN(PhiEMCAL, phiEmcal, float);
DECLARE_SOA_COLUMN(EtaDiff, etaDiff, float);
DECLARE_SOA_COLUMN(PhiDiff, phiDiff, float);
} // namespace jemctrack

DECLARE_SOA_TABLE_STAGED(JEMCTracks, "JEMCTrack",
                         jemctrack::JClusterId,
                         jemctrack::JTrackId,
                         jemctrack::EtaEMCAL,
                         jemctrack::PhiEMCAL,
                         jemctrack::EtaDiff,
                         jemctrack::PhiDiff);

namespace jclusterhadroniccorrection
{
DECLARE_SOA_COLUMN(EnergyCorrectedOneTrack1, energyCorrectedOneTrack1, float);   //! with hadronic correction fraction (100%) for one matched track
DECLARE_SOA_COLUMN(EnergyCorrectedOneTrack2, energyCorrectedOneTrack2, float);   //! with hadronic correction fraction (70%) for one matched track - systematic studies
DECLARE_SOA_COLUMN(EnergyCorrectedAllTracks1, energyCorrectedAllTracks1, float); //! with hadronic correction fraction (100%) for all matched tracks
DECLARE_SOA_COLUMN(EnergyCorrectedAllTracks2, energyCorrectedAllTracks2, float); //! with hadronic correction fraction (70%) for all matched tracks - for systematic studies
} // namespace jclusterhadroniccorrection

DECLARE_SOA_TABLE_STAGED(JClustersCorrectedEnergies, "JCLUSTERCORRE",            //! if this table changes it needs to be reflected in FastJetUtilities.h!!
                         jclusterhadroniccorrection::EnergyCorrectedOneTrack1,   // corrected cluster energy for 1 matched track (f = 100%)
                         jclusterhadroniccorrection::EnergyCorrectedOneTrack2,   // corrected cluster energy for 1 matched track (f = 70%)
                         jclusterhadroniccorrection::EnergyCorrectedAllTracks1,  // corrected cluster energy for all matched tracks (f = 100%)
                         jclusterhadroniccorrection::EnergyCorrectedAllTracks2); // corrected cluster energy for all matched tracks (f = 70%)

namespace jmcclusterlb
{
DECLARE_SOA_ARRAY_INDEX_COLUMN(JMcParticle, mcParticles);
DECLARE_SOA_COLUMN(AmplitudeA, amplitudeA, std::vector<float>);
} // namespace jmcclusterlb

DECLARE_SOA_TABLE_STAGED(JMcClusterLbs, "JMCCLUSTERLB", //!
                         jmcclusterlb::JMcParticleIds, jmcclusterlb::AmplitudeA);

namespace jdummy
{

DECLARE_SOA_COLUMN(Dummy, dummy, bool);

} // namespace jdummy
DECLARE_SOA_TABLE_STAGED(JDummys, "JDUMMY",
                         o2::soa::Index<>,
                         jdummy::Dummy);

} // namespace o2::aod

#endif // PWGJE_DATAMODEL_JETREDUCEDDATA_H_
