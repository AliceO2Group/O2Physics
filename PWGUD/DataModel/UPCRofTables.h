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

/// \file UPCRofTables.h
/// \brief ITS-ROF-based tables for UPC analyses (exclusive and inclusive photoproduction) with offline luminosity bookkeeping.
///
/// The unit is the ITS readout frame (ROF): the vertexer and the UPC luminosity work ROF by ROF, so every quantity is stored per ROF.
///   UPCRofs       one row per ITS ROF of the stored TFs (all ROFs, whatever their content): content summary and FIT / ZDC maxima,
///                 so that any ROF classification (e.g. a hadronic tag) can be redone offline
///   UPCLumiBunches one row per (TF, colliding bunch): colliding crossings and ZN / TVX / TCE counts, from which mu_ZN(bunch, time) and the
///                 luminosity of any set of ROFs are computed offline
///   UPCRofBCs     BC-level FT0, FV0 and ZDC information in [ROF start - W, ROF end + W] of the stored ROFs (BC selection: rofBCMode;
///                 FDD only through the ROF maxima of UPCRofs)
///   UPCVtxs       reconstructed vertices of the stored ROFs
///   UPCTracks*    tracks of the stored ROFs with ITS (TPC-only tracks only counted in UPCRofs::nTPCOnly, unless storeTPCOnlyTracks or storeTPCOnlyNoVtxRof):
///                 tracks associated to their vertices and tracks without a vertex (orphans) whose time falls in the ROF; parameters and covariance at the innermost update point, extra information, TPC PID
///                 (DCAs are not stored: they follow from the parameters, the covariance and the mean vertex)
///   UPCMc*        MC truth (generated collisions, particles) and labels
/// Table names: an index column to table <X>s is stored as fIndex<X>s, and the AO2D merger (DF merging of derived data) shifts it by the
/// size of tree O2<x>, x = lowercase X. An indexed table is therefore named as its descriptor + "s" (UPCVtxs <-> UPCVTX); otherwise its
/// indices are not shifted and point to the wrong rows after merging.
/// \author Minjung Kim (CERN)

#ifndef PWGUD_DATAMODEL_UPCROFTABLES_H_
#define PWGUD_DATAMODEL_UPCROFTABLES_H_

#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>

#include <cstdint>
#include <vector>

namespace o2::aod
{

// ---------------------------------------------------------------- ROFs
namespace upcrof
{
DECLARE_SOA_COLUMN(RunNumber, runNumber, int32_t);
DECLARE_SOA_COLUMN(TfId, tfId, uint32_t);                   //! TF number in the run: (globalBC - bcSOR) / nBCsPerTF
DECLARE_SOA_COLUMN(RofBC, rofBC, uint64_t);                 //! global BC of the first BC of the ROF
DECLARE_SOA_COLUMN(RofFlags, rofFlags, uint8_t);            //! bit 0: TF passes RCT, bit 1: ROF fully inside the TF border margins, bit 2: content stored
DECLARE_SOA_COLUMN(NVtxStd, nVtxStd, uint8_t);              //! standard-mode vertices in the ROF
DECLARE_SOA_COLUMN(NVtxUpc, nVtxUpc, uint8_t);              //! UPC-mode vertices in the ROF
DECLARE_SOA_COLUMN(MaxContrib, maxContrib, uint16_t);       //! contributors of the largest vertex
DECLARE_SOA_COLUMN(Ft0AMax, ft0AMax, float);                //! largest FT0A sum amplitude in [ROF start - W, ROF end + W] (time < 30 ns)
DECLARE_SOA_COLUMN(Ft0CMax, ft0CMax, float);                //! same for FT0C
DECLARE_SOA_COLUMN(Fv0AMax, fv0AMax, float);                //! same for FV0A
DECLARE_SOA_COLUMN(FddAMax, fddAMax, float);                //! same for FDDA
DECLARE_SOA_COLUMN(FddCMax, fddCMax, float);                //! same for FDDC
DECLARE_SOA_COLUMN(NZNA, nZNA, uint16_t);                   //! colliding crossings of the ROF with ZNA (kIsBBZNA)
DECLARE_SOA_COLUMN(NZNC, nZNC, uint16_t);                   //! colliding crossings of the ROF with ZNC (kIsBBZNC)
DECLARE_SOA_COLUMN(VetoBCs, vetoBCs, std::vector<int16_t>); //! colliding BCs of the ROF (offset from rofBC) with FT0 activity above the veto thresholds
DECLARE_SOA_COLUMN(NOrphans, nOrphans, uint16_t);           //! tracks without a vertex whose time falls in the ROF (TPC-only ones excluded unless storeTPCOnlyTracks)
DECLARE_SOA_COLUMN(NTPCOnly, nTPCOnly, uint16_t);           //! TPC-only tracks associated to the vertices of the ROF (not stored in UPCTracks by default)
/// bit masks of rofFlags
enum RofFlagBits : uint8_t {
  kRofRct = 0x1,      // TF passes RCT
  kRofInsideTf = 0x2, // ROF fully inside the TF border margins
  kRofStored = 0x4,   // content stored
  kRofGood = kRofRct | kRofInsideTf | kRofStored
};
} // namespace upcrof

DECLARE_SOA_TABLE(UPCRofs, "AOD", "UPCROF", //! one row per ITS ROF
                  o2::soa::Index<>,
                  upcrof::RunNumber, upcrof::TfId, upcrof::RofBC, upcrof::RofFlags,
                  upcrof::NVtxStd, upcrof::NVtxUpc, upcrof::MaxContrib,
                  upcrof::Ft0AMax, upcrof::Ft0CMax, upcrof::Fv0AMax, upcrof::FddAMax, upcrof::FddCMax,
                  upcrof::NZNA, upcrof::NZNC, upcrof::VetoBCs, upcrof::NOrphans, upcrof::NTPCOnly);
using UPCRof = UPCRofs::iterator;

// ---------------------------------------------------------------- luminosity
namespace upclumi
{
DECLARE_SOA_COLUMN(RunNumber, runNumber, int32_t);
DECLARE_SOA_COLUMN(TfId, tfId, uint32_t);
DECLARE_SOA_COLUMN(BcInOrbit, bcInOrbit, int16_t); //! BC in orbit of the colliding bunch
DECLARE_SOA_COLUMN(LumiFlags, lumiFlags, uint8_t); //! bit 0: TF passes RCT
DECLARE_SOA_COLUMN(NCross, nCross, uint8_t);       //! colliding crossings of the bunch in the TF, outside the TF border margins
DECLARE_SOA_COLUMN(NZNAorC, nZNAorC, uint8_t);     //! ... with ZNA or ZNC (kIsBBZNA || kIsBBZNC): mu_ZN = -ln(1 - NZNAorC / NCross)
DECLARE_SOA_COLUMN(NZNA, nZNA, uint8_t);           //! ... with ZNA
DECLARE_SOA_COLUMN(NZNC, nZNC, uint8_t);           //! ... with ZNC
DECLARE_SOA_COLUMN(NTVX, nTVX, uint8_t);           //! ... with TVX
DECLARE_SOA_COLUMN(NTCE, nTCE, uint8_t);           //! ... with TVX and FT0 central
/// bit masks of lumiFlags
enum LumiFlagBits : uint8_t {
  kLumiRct = 0x1 // TF passes RCT
};
} // namespace upclumi

DECLARE_SOA_TABLE(UPCLumiBunches, "AOD", "UPCLUMIBUNCH", //! one row per (TF, colliding bunch)
                  upclumi::RunNumber, upclumi::TfId, upclumi::BcInOrbit, upclumi::LumiFlags,
                  upclumi::NCross, upclumi::NZNAorC, upclumi::NZNA, upclumi::NZNC, upclumi::NTVX, upclumi::NTCE);

// ---------------------------------------------------------------- BC-level FIT / ZDC in the ROF window
namespace upcrofbc
{
DECLARE_SOA_INDEX_COLUMN_FULL(UpcRof, upcRof, int32_t, UPCRofs, "");
DECLARE_SOA_COLUMN(BcInRof, bcInRof, int16_t); //! BC offset from rofBC (negative: before the ROF)
DECLARE_SOA_COLUMN(Ft0AAmp, ft0AAmp, float);   //! FT0A sum amplitude (-1: no FT0 entry)
DECLARE_SOA_COLUMN(Ft0CAmp, ft0CAmp, float);
DECLARE_SOA_COLUMN(Ft0ATime, ft0ATime, float);
DECLARE_SOA_COLUMN(Ft0CTime, ft0CTime, float);
DECLARE_SOA_COLUMN(Ft0TriggerMask, ft0TriggerMask, uint8_t);
DECLARE_SOA_COLUMN(Fv0AAmp, fv0AAmp, float); //! FV0A sum amplitude (-1: no FV0 entry)
DECLARE_SOA_COLUMN(Fv0ATime, fv0ATime, float);
DECLARE_SOA_COLUMN(ZnaEnergy, znaEnergy, float); //! ZNA common energy (-999: no ZDC entry or no signal)
DECLARE_SOA_COLUMN(ZncEnergy, zncEnergy, float);
DECLARE_SOA_COLUMN(ZnaTime, znaTime, float);
DECLARE_SOA_COLUMN(ZncTime, zncTime, float);
DECLARE_SOA_COLUMN(BcFlags, bcFlags, uint8_t); //! bit 0: colliding BC, bit 1: kIsBBZNA, bit 2: kIsBBZNC, bit 3: kIsTriggerTVX
/// bit masks of bcFlags
enum BcFlagBits : uint8_t {
  kBcColliding = 0x1,
  kBcZNA = 0x2, // kIsBBZNA
  kBcZNC = 0x4, // kIsBBZNC
  kBcTVX = 0x8  // kIsTriggerTVX
};
} // namespace upcrofbc

DECLARE_SOA_TABLE(UPCRofBCs, "AOD", "UPCROFBC", //! FIT / ZDC information of the BCs with activity around the stored ROFs
                  upcrofbc::UpcRofId, upcrofbc::BcInRof,
                  upcrofbc::Ft0AAmp, upcrofbc::Ft0CAmp, upcrofbc::Ft0ATime, upcrofbc::Ft0CTime, upcrofbc::Ft0TriggerMask,
                  upcrofbc::Fv0AAmp, upcrofbc::Fv0ATime,
                  upcrofbc::ZnaEnergy, upcrofbc::ZncEnergy, upcrofbc::ZnaTime, upcrofbc::ZncTime, upcrofbc::BcFlags);

// ---------------------------------------------------------------- vertices
namespace upcvtx
{
DECLARE_SOA_INDEX_COLUMN_FULL(UpcRof, upcRof, int32_t, UPCRofs, "");
DECLARE_SOA_COLUMN(PosX, posX, float);
DECLARE_SOA_COLUMN(PosY, posY, float);
DECLARE_SOA_COLUMN(PosZ, posZ, float);
DECLARE_SOA_COLUMN(CovXX, covXX, float);
DECLARE_SOA_COLUMN(CovXY, covXY, float);
DECLARE_SOA_COLUMN(CovYY, covYY, float);
DECLARE_SOA_COLUMN(CovXZ, covXZ, float);
DECLARE_SOA_COLUMN(CovYZ, covYZ, float);
DECLARE_SOA_COLUMN(CovZZ, covZZ, float);
DECLARE_SOA_COLUMN(VtxFlags, vtxFlags, uint16_t); //! Vertex::Flags (UPCMode = 2)
DECLARE_SOA_COLUMN(NumContrib, numContrib, uint16_t);
DECLARE_SOA_COLUMN(Chi2, chi2, float);
DECLARE_SOA_COLUMN(BcInRof, bcInRof, int16_t);                 //! collision.bc() - rofBC
DECLARE_SOA_COLUMN(CollisionTime, collisionTime, float);       //! vertex time w.r.t. collision.bc() (ns)
DECLARE_SOA_COLUMN(CollisionTimeRes, collisionTimeRes, float); //! its resolution (ns)
DECLARE_SOA_COLUMN(TofBcOffset, tofBcOffset, int16_t);         //! BC offset given by the TOF-matched PV contributors (majority), 0 if none
DECLARE_SOA_COLUMN(NTofContrib, nTofContrib, uint8_t);         //! number of TOF-matched PV contributors giving tofBcOffset
/// bit masks of vtxFlags (as o2::dataformats::Vertex<>::Flags)
enum VtxFlagBits : uint16_t {
  kVtxTimeValidated = 0x1,
  kVtxUPCMode = 0x2
};
} // namespace upcvtx

DECLARE_SOA_TABLE(UPCVtxs, "AOD", "UPCVTX", //! reconstructed vertices of the stored ROFs
                  o2::soa::Index<>, upcvtx::UpcRofId,
                  upcvtx::PosX, upcvtx::PosY, upcvtx::PosZ,
                  upcvtx::CovXX, upcvtx::CovXY, upcvtx::CovYY, upcvtx::CovXZ, upcvtx::CovYZ, upcvtx::CovZZ,
                  upcvtx::VtxFlags, upcvtx::NumContrib, upcvtx::Chi2, upcvtx::BcInRof,
                  upcvtx::CollisionTime, upcvtx::CollisionTimeRes, upcvtx::TofBcOffset, upcvtx::NTofContrib);
using UPCVtx = UPCVtxs::iterator;

// ---------------------------------------------------------------- tracks
namespace upctrk
{
DECLARE_SOA_INDEX_COLUMN_FULL(UpcRof, upcRof, int32_t, UPCRofs, "");
DECLARE_SOA_INDEX_COLUMN_FULL(UpcVertex, upcVertex, int32_t, UPCVtxs, ""); //! -1: track without a vertex (orphan)
DECLARE_SOA_COLUMN(TrkFlags, trkFlags, uint8_t);                           //! bit 0: PV contributor, bit 1: orphan, bit 2: time error is a range (not gaussian), bit 3: TPC-only asymmetric range, bit 4: time = TPC time0
DECLARE_SOA_COLUMN(TimeInRof, timeInRof, float);                           //! centre of the track time (bit 4 of trkFlags: TPC time0) w.r.t. the start of the ROF (ns)
DECLARE_SOA_COLUMN(TimeRes, timeRes, float);                               //! its error (ns): sigma, or half of the time range (bit 2); TPC-only tracks: the range
                                                                           //! [time0 - deltaBwd, time0 + deltaFwd] is stored as centre and half width
// parameters at the innermost update point (as aod::track)
DECLARE_SOA_COLUMN(X, x, float);
DECLARE_SOA_COLUMN(Alpha, alpha, float);
DECLARE_SOA_COLUMN(Y, y, float);
DECLARE_SOA_COLUMN(Z, z, float);
DECLARE_SOA_COLUMN(Snp, snp, float);
DECLARE_SOA_COLUMN(Tgl, tgl, float);
DECLARE_SOA_COLUMN(Signed1Pt, signed1Pt, float);
// covariance in the AO2D form (sigmas as float, correlations as int8 in units of 1/128): no precision is lost w.r.t. the AO2D, and
// getTrackParCov() of Common/Core/trackUtilities.h works on Join<UPCTracks, UPCTracksCov>
DECLARE_SOA_COLUMN(SigmaY, sigmaY, float);
DECLARE_SOA_COLUMN(SigmaZ, sigmaZ, float);
DECLARE_SOA_COLUMN(SigmaSnp, sigmaSnp, float);
DECLARE_SOA_COLUMN(SigmaTgl, sigmaTgl, float);
DECLARE_SOA_COLUMN(Sigma1Pt, sigma1Pt, float);
DECLARE_SOA_COLUMN(RhoZY, rhoZY, int8_t);
DECLARE_SOA_COLUMN(RhoSnpY, rhoSnpY, int8_t);
DECLARE_SOA_COLUMN(RhoSnpZ, rhoSnpZ, int8_t);
DECLARE_SOA_COLUMN(RhoTglY, rhoTglY, int8_t);
DECLARE_SOA_COLUMN(RhoTglZ, rhoTglZ, int8_t);
DECLARE_SOA_COLUMN(RhoTglSnp, rhoTglSnp, int8_t);
DECLARE_SOA_COLUMN(Rho1PtY, rho1PtY, int8_t);
DECLARE_SOA_COLUMN(Rho1PtZ, rho1PtZ, int8_t);
DECLARE_SOA_COLUMN(Rho1PtSnp, rho1PtSnp, int8_t);
DECLARE_SOA_COLUMN(Rho1PtTgl, rho1PtTgl, int8_t);
// extra
DECLARE_SOA_COLUMN(DetectorMap, detectorMap, uint8_t); //! bit 0 ITS, 1 TPC, 2 TRD, 3 TOF
DECLARE_SOA_COLUMN(ItsClusterSizes, itsClusterSizes, uint32_t);
DECLARE_SOA_COLUMN(TpcNClsFindable, tpcNClsFindable, uint8_t);
DECLARE_SOA_COLUMN(TpcNClsFound, tpcNClsFound, int16_t);
DECLARE_SOA_COLUMN(TpcNClsCrossedRows, tpcNClsCrossedRows, int16_t);
DECLARE_SOA_COLUMN(TpcNClsShared, tpcNClsShared, uint8_t);
DECLARE_SOA_COLUMN(ItsChi2NCl, itsChi2NCl, float);
DECLARE_SOA_COLUMN(TpcChi2NCl, tpcChi2NCl, float);
DECLARE_SOA_COLUMN(TpcInnerParam, tpcInnerParam, float);
DECLARE_SOA_COLUMN(Length, length, float);
DECLARE_SOA_COLUMN(TofExpMom, tofExpMom, float);
// PID
DECLARE_SOA_COLUMN(TpcSignal, tpcSignal, float);
DECLARE_SOA_COLUMN(TpcNSigmaEl, tpcNSigmaEl, float);
DECLARE_SOA_COLUMN(TpcNSigmaMu, tpcNSigmaMu, float);
DECLARE_SOA_COLUMN(TpcNSigmaPi, tpcNSigmaPi, float);
DECLARE_SOA_COLUMN(TpcNSigmaKa, tpcNSigmaKa, float);
DECLARE_SOA_COLUMN(TpcNSigmaPr, tpcNSigmaPr, float);
/// bit masks of trkFlags
enum TrkFlagBits : uint8_t {
  kTrkPVContributor = 0x1,
  kTrkOrphan = 0x2,
  kTrkTimeRange = 0x4,    // time error is a range (not gaussian)
  kTrkTpcOnlyRange = 0x8, // TPC-only asymmetric range
  kTrkTpcTime0 = 0x10     // TPC-only track, time = TPC time0 instead of the centre of the range (storeTPCOnlyNoVtxRof)
};
} // namespace upctrk

DECLARE_SOA_TABLE(UPCTracks, "AOD", "UPCTRK", //! tracks of the stored ROFs: parameters at the innermost update point and time
                  o2::soa::Index<>, upctrk::UpcRofId, upctrk::UpcVertexId, upctrk::TrkFlags, upctrk::TimeInRof, upctrk::TimeRes,
                  upctrk::X, upctrk::Alpha, upctrk::Y, upctrk::Z, upctrk::Snp, upctrk::Tgl, upctrk::Signed1Pt);
DECLARE_SOA_TABLE(UPCTracksCov, "AOD", "UPCTRKCOV", //! covariance (AO2D form), joinable with UPCTracks
                  upctrk::SigmaY, upctrk::SigmaZ, upctrk::SigmaSnp, upctrk::SigmaTgl, upctrk::Sigma1Pt,
                  upctrk::RhoZY, upctrk::RhoSnpY, upctrk::RhoSnpZ, upctrk::RhoTglY, upctrk::RhoTglZ, upctrk::RhoTglSnp,
                  upctrk::Rho1PtY, upctrk::Rho1PtZ, upctrk::Rho1PtSnp, upctrk::Rho1PtTgl);
DECLARE_SOA_TABLE(UPCTracksExtra, "AOD", "UPCTRKEXTRA", //! detector and quality information, joinable with UPCTracks
                  upctrk::DetectorMap, upctrk::ItsClusterSizes, upctrk::TpcNClsFindable, upctrk::TpcNClsFound, upctrk::TpcNClsCrossedRows,
                  upctrk::TpcNClsShared, upctrk::ItsChi2NCl, upctrk::TpcChi2NCl, upctrk::TpcInnerParam, upctrk::Length, upctrk::TofExpMom);
DECLARE_SOA_TABLE(UPCTracksPID, "AOD", "UPCTRKPID", //! TPC PID, joinable with UPCTracks (TOF matching: UPCTracksExtra::detectorMap bit 3)
                  upctrk::TpcSignal, upctrk::TpcNSigmaEl, upctrk::TpcNSigmaMu, upctrk::TpcNSigmaPi, upctrk::TpcNSigmaKa, upctrk::TpcNSigmaPr);

// ---------------------------------------------------------------- MC
namespace upcmccoll
{
DECLARE_SOA_INDEX_COLUMN_FULL(UpcRof, upcRof, int32_t, UPCRofs, ""); //! ROF of the generated collision (-1: not in a stored-TF ROF)
DECLARE_SOA_COLUMN(GlobalBC, globalBC, uint64_t);
DECLARE_SOA_COLUMN(GeneratorsID, generatorsID, int16_t);
DECLARE_SOA_COLUMN(PosZ, posZ, float);
DECLARE_SOA_COLUMN(ImpactParameter, impactParameter, float);
DECLARE_SOA_COLUMN(Mult, mult, int32_t); //! physical primaries
} // namespace upcmccoll

DECLARE_SOA_TABLE(UPCMcColls, "AOD", "UPCMCCOLL", //! generated collisions
                  o2::soa::Index<>, upcmccoll::UpcRofId, upcmccoll::GlobalBC, upcmccoll::GeneratorsID, upcmccoll::PosZ,
                  upcmccoll::ImpactParameter, upcmccoll::Mult);
using UPCMcColl = UPCMcColls::iterator;

namespace upcmcpart
{
DECLARE_SOA_INDEX_COLUMN_FULL(UpcMcCollision, upcMcCollision, int32_t, UPCMcColls, "");
DECLARE_SOA_COLUMN(PdgCode, pdgCode, int32_t);
DECLARE_SOA_COLUMN(StatusCode, statusCode, int32_t);
DECLARE_SOA_COLUMN(McFlags, mcFlags, uint8_t); //! as aod::mcparticle::Flags
DECLARE_SOA_SELF_ARRAY_INDEX_COLUMN(Mothers, mothers);
DECLARE_SOA_COLUMN(Px, px, float);
DECLARE_SOA_COLUMN(Py, py, float);
DECLARE_SOA_COLUMN(Pz, pz, float);
DECLARE_SOA_COLUMN(E, e, float);
} // namespace upcmcpart

DECLARE_SOA_TABLE(UPCMcParts, "AOD", "UPCMCPART", //! generated particles (physical primaries and their mothers)
                  o2::soa::Index<>, upcmcpart::UpcMcCollisionId, upcmcpart::PdgCode, upcmcpart::StatusCode, upcmcpart::McFlags,
                  upcmcpart::MothersIds, upcmcpart::Px, upcmcpart::Py, upcmcpart::Pz, upcmcpart::E);
using UPCMcPart = UPCMcParts::iterator;

namespace upcmclabel
{
DECLARE_SOA_INDEX_COLUMN_FULL(UpcMcParticle, upcMcParticle, int32_t, UPCMcParts, "");
DECLARE_SOA_INDEX_COLUMN_FULL(UpcMcCollision, upcMcCollision, int32_t, UPCMcColls, "");
DECLARE_SOA_COLUMN(McMask, mcMask, uint16_t);
} // namespace upcmclabel

DECLARE_SOA_TABLE(UPCMcTrackLabels, "AOD", "UPCMCTRKLABEL", //! MC labels of UPCTracks (joinable)
                  upcmclabel::UpcMcParticleId, upcmclabel::McMask);
DECLARE_SOA_TABLE(UPCMcVtxLabels, "AOD", "UPCMCVTXLABEL", //! MC labels of UPCVtxs (joinable)
                  upcmclabel::UpcMcCollisionId, upcmclabel::McMask);

} // namespace o2::aod

#endif // PWGUD_DATAMODEL_UPCROFTABLES_H_
