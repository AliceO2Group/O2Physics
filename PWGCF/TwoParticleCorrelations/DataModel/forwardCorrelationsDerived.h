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
/// \file forwardCorrelationsDerived.h
///
/// \brief derived table definitions for TPC-MFT / TPC-FT0 / MFT-FT0 / FT0A-FT0C forward correlations
/// \author Alexian Lejeune <alexian.lejeune@cern.ch>, Czech Technical University in Prague

#ifndef PWGCF_TWOPARTICLECORRELATIONS_DATAMODEL_FORWARDCORRELATIONSDERIVED_H_
#define PWGCF_TWOPARTICLECORRELATIONS_DATAMODEL_FORWARDCORRELATIONSDERIVED_H_

#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>

#include <cstdint>

namespace o2::aod
{
// =========================================================
//   Collisions
// =========================================================
namespace fwdcorrderivedcoll
{
DECLARE_SOA_COLUMN(Multiplicity, multiplicity, float);                   //! multiplicity estimator chosen at production time
DECLARE_SOA_COLUMN(MultiplicityCorrected, multiplicityCorrected, float); //! efficiency-corrected multiplicity (counting tracks)
DECLARE_SOA_COLUMN(Centrality, centrality, float);                       //! centrality estimator chosen at production time
DECLARE_SOA_COLUMN(CentralityWeighted, centralityWeighted, float);       //! centrality after applying the centrality-weight correction
DECLARE_SOA_COLUMN(OrigGlobalIndex, origGlobalIndex, int64_t);           //! >>> ADDED: original collision globalIndex(), used by ForwardCorrelationsTrackProducer::processAABuildMap to rebuild collisionIndexMap
} // namespace fwdcorrderivedcoll

DECLARE_SOA_TABLE(ForwardDerivedCollisions, "AOD", "FWDCOLLISION",
                  o2::soa::Index<>,
                  bc::RunNumber,
                  collision::PosZ,
                  fwdcorrderivedcoll::Multiplicity,
                  fwdcorrderivedcoll::MultiplicityCorrected,
                  fwdcorrderivedcoll::Centrality,
                  fwdcorrderivedcoll::CentralityWeighted,
                  timestamp::Timestamp,
                  fwdcorrderivedcoll::OrigGlobalIndex); // >>> ADDED
using ForwardDerivedCollision = ForwardDerivedCollisions::iterator;

// =========================================================
//   Central barrel (TPC) tracks
// =========================================================
namespace fwdcorrderivedcentraltrk
{
DECLARE_SOA_COLUMN(CollisionId, collisionId, int32_t);
DECLARE_SOA_COLUMN(Pt, pt, float);
DECLARE_SOA_COLUMN(Eta, eta, float);
DECLARE_SOA_COLUMN(Phi, phi, float);
DECLARE_SOA_COLUMN(DcaXY, dcaXY, float);
DECLARE_SOA_COLUMN(DcaZ, dcaZ, float);
DECLARE_SOA_COLUMN(TPCNClsFound, tpcNClsFound, uint8_t);
DECLARE_SOA_COLUMN(TPCNClsCrossedRows, tpcNClsCrossedRows, uint8_t);
DECLARE_SOA_COLUMN(Chi2TpcClusters, chi2TpcClusters, uint8_t);
DECLARE_SOA_COLUMN(Chi2ItsClusters, chi2ItsClusters, uint8_t);
DECLARE_SOA_COLUMN(ITSNCls, itsNCls, uint8_t);
} // namespace fwdcorrderivedcentraltrk

DECLARE_SOA_TABLE(ForwardDerivedCentralTracks, "AOD", "FWDCENTRALTRK",
                  o2::soa::Index<>,
                  fwdcorrderivedcentraltrk::CollisionId,
                  fwdcorrderivedcentraltrk::Pt,
                  fwdcorrderivedcentraltrk::Eta,
                  fwdcorrderivedcentraltrk::Phi,
                  fwdcorrderivedcentraltrk::DcaXY,
                  fwdcorrderivedcentraltrk::DcaZ,
                  fwdcorrderivedcentraltrk::TPCNClsFound,
                  fwdcorrderivedcentraltrk::TPCNClsCrossedRows,
                  fwdcorrderivedcentraltrk::Chi2TpcClusters,
                  fwdcorrderivedcentraltrk::Chi2ItsClusters,
                  fwdcorrderivedcentraltrk::ITSNCls);
using ForwardDerivedCentralTrack = ForwardDerivedCentralTracks::iterator;

// =========================================================
//   MFT tracks (already reassociated to their best collision, see BestCollisionsFwd3d)
// =========================================================
namespace fwdcorrderivedmfttrk
{
DECLARE_SOA_COLUMN(CollisionId, collisionId, int32_t);
DECLARE_SOA_COLUMN(Pt, pt, float);
DECLARE_SOA_COLUMN(Eta, eta, float);
DECLARE_SOA_COLUMN(Phi, phi, float);
DECLARE_SOA_COLUMN(NClusters, nClusters, uint8_t);
DECLARE_SOA_COLUMN(Chi2, chi2, float);
DECLARE_SOA_COLUMN(IsCA, isCA, bool);
DECLARE_SOA_COLUMN(DcaXY, dcaXY, float); //! bestDCAXY from the collision-association (BestCollisionsFwd3d)
DECLARE_SOA_COLUMN(DcaZ, dcaZ, float);   //! bestDCAZ from the collision-association (BestCollisionsFwd3d)
DECLARE_SOA_COLUMN(AmbDegree, ambDegree, int);
} // namespace fwdcorrderivedmfttrk

DECLARE_SOA_TABLE(ForwardDerivedMftTracks, "AOD", "FWDMFTTRK",
                  o2::soa::Index<>,
                  fwdcorrderivedmfttrk::CollisionId,
                  fwdcorrderivedmfttrk::Pt,
                  fwdcorrderivedmfttrk::Eta,
                  fwdcorrderivedmfttrk::Phi,
                  fwdcorrderivedmfttrk::NClusters,
                  fwdcorrderivedmfttrk::Chi2,
                  fwdcorrderivedmfttrk::IsCA,
                  fwdcorrderivedmfttrk::DcaXY,
                  fwdcorrderivedmfttrk::DcaZ,
                  fwdcorrderivedmfttrk::AmbDegree);
using ForwardDerivedMftTrack = ForwardDerivedMftTracks::iterator;

// =========================================================
//   FT0A / FT0C "pseudo-tracks" (one row per fired channel, eta/phi already computed, gain-corrected amplitude included)
// =========================================================
namespace fwdcorrderivedfit
{
DECLARE_SOA_COLUMN(CollisionId, collisionId, int32_t);
DECLARE_SOA_COLUMN(ChannelId, channelId, uint8_t);
DECLARE_SOA_COLUMN(Eta, eta, float);
DECLARE_SOA_COLUMN(Phi, phi, float);
DECLARE_SOA_COLUMN(Amplitude, amplitude, float);                   //! raw amplitude
DECLARE_SOA_COLUMN(AmplitudeCorrected, amplitudeCorrected, float); //! gain-equalized amplitude (see loadGain() in taskFlow.cxx)
DECLARE_SOA_COLUMN(IsInnerOrOuter, isInnerOrOuter, int);           // 1 = inner, 2 = outer
} // namespace fwdcorrderivedfit

DECLARE_SOA_TABLE(ForwardDerivedFt0aPseudoTracks, "AOD", "FWDFT0APTRK",
                  o2::soa::Index<>,
                  fwdcorrderivedfit::CollisionId,
                  fwdcorrderivedfit::ChannelId,
                  fwdcorrderivedfit::Eta,
                  fwdcorrderivedfit::Phi,
                  fwdcorrderivedfit::Amplitude,
                  fwdcorrderivedfit::AmplitudeCorrected,
                  fwdcorrderivedfit::IsInnerOrOuter);
using ForwardDerivedFt0aPseudoTrack = ForwardDerivedFt0aPseudoTracks::iterator;

DECLARE_SOA_TABLE(ForwardDerivedFt0cPseudoTracks, "AOD", "FWDFT0CPTRK",
                  o2::soa::Index<>,
                  fwdcorrderivedfit::CollisionId,
                  fwdcorrderivedfit::ChannelId,
                  fwdcorrderivedfit::Eta,
                  fwdcorrderivedfit::Phi,
                  fwdcorrderivedfit::Amplitude,
                  fwdcorrderivedfit::AmplitudeCorrected,
                  fwdcorrderivedfit::IsInnerOrOuter);
using ForwardDerivedFt0cPseudoTrack = ForwardDerivedFt0cPseudoTracks::iterator;

} // namespace o2::aod

#endif // PWGCF_TWOPARTICLECORRELATIONS_DATAMODEL_FORWARDCORRELATIONSDERIVED_H_
