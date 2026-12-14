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

/// \file FemtoTables.h
/// \brief Datamodel for femto analysis
/// \author Anton Riedel, TU München, anton.riedel@cern.ch

#ifndef PWGCF_FEMTO_DATAMODEL_FEMTOTABLES_H_
#define PWGCF_FEMTO_DATAMODEL_FEMTOTABLES_H_

#include "PWGCF/Femto/Core/dataTypes.h"
#include "PWGCF/Femto/Core/femtoUtils.h"
#include "PWGCF/Femto/Core/modes.h"

#include "Common/Core/RecoDecay.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"

#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/DataTypes.h>

#include <bit>
#include <cmath>
#include <cstdint>

namespace o2::aod
{
namespace femtocollisions
{
DECLARE_SOA_COLUMN(Mask, mask, o2::analysis::femto::datatypes::CollisionMaskType);                //! Bitmask for collision selections
DECLARE_SOA_COLUMN(CollisionTag, collisionTag, o2::analysis::femto::datatypes::CollisionTagType); //! Bitmask for collision selections

DECLARE_SOA_COLUMN(PosX, posX, float);                       //! x coordinate of vertex
DECLARE_SOA_COLUMN(PosY, posY, float);                       //! y coordinate of vertex
DECLARE_SOA_COLUMN(PosZ, posZ, float);                       //! z coordinate of vertex
DECLARE_SOA_COLUMN(Mult, mult, float);                       //! Multiplicity estimator set by producer
DECLARE_SOA_COLUMN(Cent, cent, float);                       //! Centrality (~= multiplicity percentile) estimator set by producer
DECLARE_SOA_COLUMN(MagField, magField, int8_t);              //! Magnetic field in kG (5 kG at normal configuration and 2kG in low B field configuration)
DECLARE_SOA_COLUMN(Sphericity, sphericity, float);           //! Sphericity of the event
DECLARE_SOA_COLUMN(Qvec, qvec, float);                       //! qvector
DECLARE_SOA_COLUMN(EventPlaneAngle, eventPlaneAngle, float); //! event plane angle (for corresponding q vector)

namespace lite
{
constexpr float PosZMin = -20.f;
constexpr float PosZMax = 20.f;
constexpr float PosZStep = 0.5f; // bin vtz in 0.5cm steps

constexpr float CentMin = 0.f;
constexpr float CentMax = 100.f;
constexpr float CentStep = 0.5f; // bin centrality in 0.5% steps

constexpr float MultStep = 1.f; // round multiplicity to nearest integer

constexpr float QvecMin = 1e-3f; // close to 0, but not 0 due to log
constexpr float QvecMax = 1e3f;  // usual range for qvector

constexpr float EventPlaneAngleMin = 0.f;
constexpr float EventPlaneAngleMax = o2::constants::math::TwoPI; // angle bound in [0,2pi)
constexpr float EventPlaneAngleStep = (EventPlaneAngleMax - EventPlaneAngleMin) / 65536.f;

inline uint8_t binPosZ(float posZ) { return o2::analysis::femto::utils::binLinear<uint8_t>(posZ, PosZMin, PosZMax, PosZStep); }
inline float unBinPosZ(uint8_t binned) { return o2::analysis::femto::utils::unBinLinear<uint8_t>(binned, PosZMin, PosZStep); }

inline uint8_t binCent(float cent) { return o2::analysis::femto::utils::binLinear<uint8_t>(cent, CentMin, CentMax, CentStep); }
inline float unBinCent(uint8_t binned) { return o2::analysis::femto::utils::unBinLinear<uint8_t>(binned, CentMin, CentStep); }

inline uint16_t binMult(float mult) { return o2::analysis::femto::utils::binLinear<uint16_t>(mult, 0.f, 65535.f, MultStep); } // use full range of uint16_t
inline float unBinMult(uint16_t binned) { return o2::analysis::femto::utils::unBinLinear<uint16_t>(binned, 0.f, MultStep); }

inline uint16_t binQvec(float qvec) { return o2::analysis::femto::utils::binLogUnsigned<uint16_t>(qvec, QvecMin, QvecMax); }
inline float unBinQvec(uint16_t binned) { return o2::analysis::femto::utils::unBinLogUnsigned<uint16_t>(binned, QvecMin, QvecMax); }

inline uint16_t binEventPlaneAngle(float eventPlaneAngle) { return o2::analysis::femto::utils::binLinear<uint16_t>(eventPlaneAngle, EventPlaneAngleMin, EventPlaneAngleMax, EventPlaneAngleStep); }
inline float unBinEventPlaneAngle(uint16_t binned) { return o2::analysis::femto::utils::unBinLinear<uint16_t>(binned, EventPlaneAngleMin, EventPlaneAngleStep); }

DECLARE_SOA_COLUMN(BinnedPosZ, binnedPosZ, uint8_t);
DECLARE_SOA_COLUMN(BinnedMult, binnedMult, uint16_t);
DECLARE_SOA_COLUMN(BinnedCent, binnedCent, uint8_t);
DECLARE_SOA_COLUMN(BinnedQvec, binnedQvec, uint16_t);
DECLARE_SOA_COLUMN(BinnedEventPlaneAngle, binnedEventPlaneAngle, uint16_t);

DECLARE_SOA_DYNAMIC_COLUMN(PosZ, posZ,
                           [](uint8_t binnedPosZ) -> float {
                             return unBinPosZ(binnedPosZ);
                           });
DECLARE_SOA_DYNAMIC_COLUMN(Mult, mult,
                           [](uint16_t binnedMult) -> float {
                             return unBinMult(binnedMult);
                           });
DECLARE_SOA_DYNAMIC_COLUMN(Cent, cent,
                           [](uint8_t binnedCent) -> float {
                             return unBinCent(binnedCent);
                           });
DECLARE_SOA_DYNAMIC_COLUMN(Qvec, qvec,
                           [](uint16_t binnedQvec) -> float {
                             return unBinQvec(binnedQvec);
                           });
DECLARE_SOA_DYNAMIC_COLUMN(EventPlaneAngle, eventPlaneAngle,
                           [](uint16_t binnedEventPlaneAngle) -> float {
                             return unBinEventPlaneAngle(binnedEventPlaneAngle);
                           });
} // namespace lite
} // namespace femtocollisions

// table for basic collision information
DECLARE_SOA_TABLE_STAGED_VERSIONED(FCols_001, "FCOL", 1, //! femto collisions
                                   o2::soa::Index<>,
                                   femtocollisions::PosZ,
                                   femtocollisions::Mult,
                                   femtocollisions::Cent,
                                   femtocollisions::MagField);
using FCols = FCols_001;
using FCol = FCols::iterator;
using StoredFCols = StoredFCols_001;

// table for basic collision information, compressed/binned information
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLiteCols_001, "FLITECOL", 1, //! femto collisions, binned information
                                   o2::soa::Index<>,
                                   femtocollisions::lite::BinnedPosZ,
                                   femtocollisions::lite::BinnedMult,
                                   femtocollisions::lite::BinnedCent,
                                   femtocollisions::MagField,
                                   femtocollisions::lite::PosZ<femtocollisions::lite::BinnedPosZ>,
                                   femtocollisions::lite::Mult<femtocollisions::lite::BinnedMult>,
                                   femtocollisions::lite::Cent<femtocollisions::lite::BinnedCent>);
using FLiteCols = FLiteCols_001;
using FLiteCol = FLiteCols::iterator;
using StoredFLiteCols = StoredFLiteCols_001;

// table for collisions selections
DECLARE_SOA_TABLE_STAGED_VERSIONED(FColMasks_001, "FCOLMASK", 1, //! collision masks
                                   femtocollisions::Mask);
using FColMasks = FColMasks_001;
using StoredFColMasks = StoredFColMasks_001;

// table for collision tags: one bit per (wagon, pair type) combination the collision tagger was
// self-configured to check, set if the collision has what it takes to form at least one pair of
// that type (both particle-1-role and particle-2-role candidates present, or, for a same-species
// pair, at least 2 distinct candidates passing the one shared selection). Used to pre-filter the
// mixed-event pool instead of discovering empty collisions only after slicing. Which bit means
// what is assigned at self-configuration time and logged by the tagger; see
// PWGCF/Femto/TableProducer/femtoProducerCollisionTagger.cxx.
DECLARE_SOA_TABLE_STAGED_VERSIONED(FColTags_001, "FCOLTAG", 1, //! collision tags
                                   femtocollisions::CollisionTag);
using FColTags = FColTags_001;
using StoredFColTags = StoredFColTags_001;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FColSphericities_001, "FCOLSPHERICITY", 1, //! sphericity
                                   femtocollisions::Sphericity);
using FColSphericities = FColSphericities_001;

// table for event shape analysis
DECLARE_SOA_TABLE_STAGED_VERSIONED(FColShapes_001, "FCOLSHAPE", 1, //! event shape
                                   femtocollisions::Qvec,
                                   femtocollisions::EventPlaneAngle);
using FColShapes = FColShapes_001;
using StoredFColShapes = StoredFColShapes_001;

// lite table for event shape analysis
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLiteColShapes_001, "FLITECOLSHAPE", 1, //! event shape
                                   femtocollisions::lite::BinnedQvec,
                                   femtocollisions::lite::BinnedEventPlaneAngle,
                                   femtocollisions::lite::Qvec<femtocollisions::lite::BinnedQvec>,
                                   femtocollisions::lite::EventPlaneAngle<femtocollisions::lite::BinnedEventPlaneAngle>);
using FLiteColShapes = FLiteColShapes_001;
using StoredFLiteColShapes = StoredFLiteColShapes_001;

// table for primary vertex location
DECLARE_SOA_TABLE_STAGED_VERSIONED(FColPos_001, "FCOLPOS", 1, //! full vertex position
                                   femtocollisions::PosX,
                                   femtocollisions::PosY);
using FColPos = FColPos_001;

// table for different multiplicity estimators
DECLARE_SOA_TABLE_STAGED_VERSIONED(FColMults_001, "FCOLMULT", 1,  //! multiplicities
                                   mult::MultFT0A,                //! FT0A detectors
                                   mult::MultFT0C,                //! FT0C detectors
                                   collision::NumContrib,         //! number of tracks used tto find PV
                                   mult::MultNTracksPVeta1,       //! number of PV contribs total
                                   mult::MultNTracksPVetaHalf,    //! global track multiplicities
                                   evsel::NumTracksInTimeRange,   //! occupancy (number of tracks from different collisions in time range)
                                   evsel::SumAmpFT0CInTimeRange); //! occupancy (FT0C amplitude in time range)
using FColMults = FColMults_001;

// table for different centrality (multiplicity percentile) estimators
DECLARE_SOA_TABLE_STAGED_VERSIONED(FColCents_001, "FCOLCENT", 1, //! centralities
                                   cent::CentFT0A,               //! centrality from FT0A
                                   cent::CentFT0C,               //! centrality from FT0C
                                   cent::CentFT0M);              //! centrality from FT0M
using FColCents = FColCents_001;

namespace femtobase
// all "basic" information to perform femto analysis, i.e. collision index and kinematics
// split kinematics in stored, i.e. stored in derived data, and dynamic, i.e. can be computed on the fly
{
namespace stored
{
// static columns
DECLARE_SOA_INDEX_COLUMN(FCol, fCol);          //! collision index of femto collision table
DECLARE_SOA_INDEX_COLUMN(FLiteCol, fLiteCol);  //! collision index of femto collision table
DECLARE_SOA_COLUMN(SignedPt, signedPt, float); //! signed pt
DECLARE_SOA_COLUMN(Pt, pt, float);             //! pt
DECLARE_SOA_COLUMN(Eta, eta, float);           //! eta
DECLARE_SOA_COLUMN(Phi, phi, float);           //! phi
DECLARE_SOA_COLUMN(Mass, mass, float);         //! mass of particle
} // namespace stored

namespace dynamic
{
// dynamic columns
DECLARE_SOA_DYNAMIC_COLUMN(Sign, sign, //! sign of the track
                           [](float signedPt) -> int {
                             return signedPt > 0.f ? 1 : -1;
                           });
DECLARE_SOA_DYNAMIC_COLUMN(Pt, pt, //! transverse momentum
                           [](float signedPt) -> float {
                             return std::fabs(signedPt);
                           });
DECLARE_SOA_DYNAMIC_COLUMN(Px, px, //! momentum in x
                           [](float pt, float phi) -> float {
                             return std::fabs(pt) * std::cos(phi);
                           });
DECLARE_SOA_DYNAMIC_COLUMN(Py, py, //! momentum in y
                           [](float pt, float phi) -> float {
                             return std::fabs(pt) * std::sin(phi);
                           });
DECLARE_SOA_DYNAMIC_COLUMN(Pz, pz, //! momentum in z
                           [](float pt, float eta) -> float {
                             return std::fabs(pt) * std::sinh(eta);
                           });
DECLARE_SOA_DYNAMIC_COLUMN(P, p, //! momentum
                           [](float pt, float eta) -> float {
                             return std::fabs(pt) * std::cosh(eta);
                           });
DECLARE_SOA_DYNAMIC_COLUMN(Theta, theta, //! theta
                           [](float eta) -> float {
                             return 2.f * std::atan(std::exp(-eta));
                           });
DECLARE_SOA_DYNAMIC_COLUMN(Y, y, //! rapidity -- mass is not a stored column, so it is passed in as an
                                 //! extra free argument at the call site, e.g. mother.y(mass)
                           [](float signedPt, float eta, float mass) -> float {
                             return RecoDecayPtEtaPhi::y(std::fabs(signedPt), eta, mass);
                           });
} // namespace dynamic

namespace lite
{

constexpr float EtaMin = -1.5f;
constexpr float EtaMax = 1.5f;
constexpr float EtaStep = (EtaMax - EtaMin) / 65536.f;

constexpr float PhiMin = 0.f;
constexpr float PhiMax = constants::math::TwoPI; // phi is bound on [0,2pi)
constexpr float PhiStep = (PhiMax - PhiMin) / 65536.f;

constexpr float PtMagMin = 0.1f; // lowest pt cut for pions is usually 0.12-0.14 GeV/c
constexpr float PtMagMax = 6.f;  // sensible upper limit for pt

inline uint16_t binEta(float eta) { return o2::analysis::femto::utils::binLinear<uint16_t>(eta, EtaMin, EtaMax, EtaStep); }
inline float unBinEta(uint16_t binned) { return o2::analysis::femto::utils::unBinLinear<uint16_t>(binned, EtaMin, EtaStep); }

inline uint16_t binPhi(float phi) { return o2::analysis::femto::utils::binLinear<uint16_t>(phi, PhiMin, PhiMax, PhiStep); }
inline float unBinPhi(uint16_t binned) { return o2::analysis::femto::utils::unBinLinear<uint16_t>(binned, PhiMin, PhiStep); }

inline uint16_t binSignedPt(float signedPt) { return o2::analysis::femto::utils::binLogSigned<uint16_t>(signedPt, PtMagMin, PtMagMax); }
inline float unBinSignedPt(uint16_t binned) { return o2::analysis::femto::utils::unBinLogSigned<uint16_t>(binned, PtMagMin, PtMagMax); }

inline uint16_t binUnsignedPt(float unsignedPt) { return o2::analysis::femto::utils::binLogUnsigned<uint16_t>(unsignedPt, PtMagMin, PtMagMax); }
inline float unBinUnsignedPt(uint16_t binned) { return o2::analysis::femto::utils::unBinLogUnsigned<uint16_t>(binned, PtMagMin, PtMagMax); }

DECLARE_SOA_COLUMN(SignedBinnedPt, signedBinnedPt, uint16_t);
DECLARE_SOA_COLUMN(UnsignedBinnedPt, unsignedBinnedPt, uint16_t);
DECLARE_SOA_COLUMN(BinnedEta, binnedEta, uint16_t);
DECLARE_SOA_COLUMN(BinnedPhi, binnedPhi, uint16_t);

DECLARE_SOA_DYNAMIC_COLUMN(Sign, sign,
                           [](uint16_t signedBinnedPt) -> int {
                             return o2::analysis::femto::utils::unBinSign(signedBinnedPt);
                           });
DECLARE_SOA_DYNAMIC_COLUMN(SignedPt, signedPt,
                           [](uint16_t signedBinnedPt) -> float {
                             return unBinSignedPt(signedBinnedPt);
                           });
DECLARE_SOA_DYNAMIC_COLUMN(Eta, eta,
                           [](uint16_t binnedEta) -> float {
                             return unBinEta(binnedEta);
                           });
DECLARE_SOA_DYNAMIC_COLUMN(Phi, phi,
                           [](uint16_t binnedPhi) -> float {
                             return unBinPhi(binnedPhi);
                           });

namespace signedpt
{
DECLARE_SOA_DYNAMIC_COLUMN(Pt, pt,
                           [](uint16_t signedBinnedPt) -> float {
                             return std::fabs(unBinSignedPt(signedBinnedPt));
                           });
} // namespace signedpt

namespace unsignedpt
{
DECLARE_SOA_DYNAMIC_COLUMN(Pt, pt,
                           [](uint16_t unsignedBinnedPt) -> float {
                             return unBinUnsignedPt(unsignedBinnedPt);
                           });
} // namespace unsignedpt

} // namespace lite
} // namespace femtobase

namespace femtotracks
{
// columns for track selections
DECLARE_SOA_COLUMN(Mask, mask, o2::analysis::femto::datatypes::TrackMaskType); //! Bitmask for track selections

// columns for DCA
DECLARE_SOA_COLUMN(DcaXY, dcaXY, float);                                                                        //! Dca in XY plane
DECLARE_SOA_COLUMN(DcaZ, dcaZ, float);                                                                          //! Dca in Z direction
DECLARE_SOA_DYNAMIC_COLUMN(Dca, dca, [](float dcaXY, float dcaZ) -> float { return std::hypot(dcaXY, dcaZ); }); //! Dca

// its related information
DECLARE_SOA_COLUMN(IsPVContributor, isPVContributor, bool);          //! True if track is PV contributer
DECLARE_SOA_COLUMN(ItsNCls, itsNCls, uint8_t);                       //! Number of Its clusters (max 7)
DECLARE_SOA_COLUMN(ItsNClsInnerBarrel, itsNClsInnerBarrel, uint8_t); //! Number of Its clusters in the inner barrel (max 3)
DECLARE_SOA_COLUMN(ItsChi2NCl, itsChi2NCl, float);                   //! Its chi2 / cluster
DECLARE_SOA_COLUMN(ItsClusterSizes, itsClusterSizes, uint32_t);      //! Its cluster sizes (4 bits per layer)

// tpc related information
DECLARE_SOA_COLUMN(TpcSignal, tpcSignal, float);                             //! Tpc signal
DECLARE_SOA_COLUMN(TpcInnerParam, tpcInnerParam, float);                     //! Momentum at inner wall of Tpc
DECLARE_SOA_COLUMN(TpcNClsFound, tpcNClsFound, uint8_t);                     //! Number of Tpc clusters
DECLARE_SOA_COLUMN(TpcNClsCrossedRows, tpcNClsCrossedRows, uint8_t);         //! Number of Tpc crossed rows
DECLARE_SOA_DYNAMIC_COLUMN(TpcCrossedRowsOverFound, tpcCrossedRowsOverFound, //! Number of crossed rows over found Tpc clusters
                           [](uint8_t tpcNClsFound, uint8_t tpcNClsCrossedRows) -> float { return tpcNClsFound > 0 ? static_cast<float>(tpcNClsCrossedRows) / static_cast<float>(tpcNClsFound) : 0.f; });
DECLARE_SOA_COLUMN(TpcNClsShared, tpcNClsShared, uint8_t);         //! Number of shared Tpc clusters
DECLARE_SOA_DYNAMIC_COLUMN(TpcSharedOverFound, tpcSharedOverFound, //! Number of shared over found Tpc clusters
                           [](uint8_t tpcNClsFound, uint8_t tpcNClsShared) -> float { return tpcNClsFound > 0 ? static_cast<float>(tpcNClsShared) / static_cast<float>(tpcNClsFound) : 0.f; });
DECLARE_SOA_COLUMN(TpcChi2NCl, tpcChi2NCl, float); //! Tpc chi2

// detector map and row type
DECLARE_SOA_COLUMN(DetectorMap, detectorMap, uint8_t);                                                                     //! Detector map of the track (same bit layout as o2::aod::track::DetectorMap)
DECLARE_SOA_DYNAMIC_COLUMN(HasIts, hasIts, [](uint8_t detectorMap) -> bool { return detectorMap & o2::aod::track::ITS; }); //! Track has ITS
DECLARE_SOA_DYNAMIC_COLUMN(HasTpc, hasTpc, [](uint8_t detectorMap) -> bool { return detectorMap & o2::aod::track::TPC; }); //! Track has TPC
DECLARE_SOA_DYNAMIC_COLUMN(HasTof, hasTof, [](uint8_t detectorMap) -> bool { return detectorMap & o2::aod::track::TOF; }); //! Track has TOF
DECLARE_SOA_COLUMN(FillType, fillType, o2::analysis::femto::datatypes::TrackType);                                         //! modes::Track this row was written as (kTrack = selected track, otherwise daughter-only row)
DECLARE_SOA_DYNAMIC_COLUMN(IsDaughterOnly, isDaughterOnly,                                                                 //! True if the row was only written to resolve a daughter index (not a selected track)
                           [](o2::analysis::femto::datatypes::TrackType fillType) -> bool {
                             return fillType != static_cast<o2::analysis::femto::datatypes::TrackType>(o2::analysis::femto::modes::Track::kTrack);
                           });

// tof related information
DECLARE_SOA_COLUMN(TofBeta, tofBeta, float); //! Tof beta
// tof mass will be stored in mass column

// PID information
// ITS PID information
DECLARE_SOA_COLUMN(ItsNSigmaEl, itsNSigmaEl, float); //! Nsigma separation with the Its for electron
DECLARE_SOA_COLUMN(ItsNSigmaPi, itsNSigmaPi, float); //! Nsigma separation with the Its for pion
DECLARE_SOA_COLUMN(ItsNSigmaKa, itsNSigmaKa, float); //! Nsigma separation with the Its for kaon
DECLARE_SOA_COLUMN(ItsNSigmaPr, itsNSigmaPr, float); //! Nsigma separation with the Its for proton
DECLARE_SOA_COLUMN(ItsNSigmaDe, itsNSigmaDe, float); //! Nsigma separation with the Its for deuteron
DECLARE_SOA_COLUMN(ItsNSigmaTr, itsNSigmaTr, float); //! Nsigma separation with the Its for triton
DECLARE_SOA_COLUMN(ItsNSigmaHe, itsNSigmaHe, float); //! Nsigma separation with the Its for helium3

// TPC PID information
DECLARE_SOA_COLUMN(TpcNSigmaEl, tpcNSigmaEl, float); //! Nsigma separation with the Tpc for electron
DECLARE_SOA_COLUMN(TpcNSigmaPi, tpcNSigmaPi, float); //! Nsigma separation with the Tpc for pion
DECLARE_SOA_COLUMN(TpcNSigmaKa, tpcNSigmaKa, float); //! Nsigma separation with the Tpc for kaon
DECLARE_SOA_COLUMN(TpcNSigmaPr, tpcNSigmaPr, float); //! Nsigma separation with the Tpc for proton
DECLARE_SOA_COLUMN(TpcNSigmaDe, tpcNSigmaDe, float); //! Nsigma separation with the Tpc for deuteron
DECLARE_SOA_COLUMN(TpcNSigmaTr, tpcNSigmaTr, float); //! Nsigma separation with the Tpc for triton
DECLARE_SOA_COLUMN(TpcNSigmaHe, tpcNSigmaHe, float); //! Nsigma separation with the Tpc for helium3

// TOF PID information
DECLARE_SOA_COLUMN(TofNSigmaEl, tofNSigmaEl, float); //! Nsigma separation with the Tof for electron
DECLARE_SOA_COLUMN(TofNSigmaPi, tofNSigmaPi, float); //! Nsigma separation with the Tof for pion
DECLARE_SOA_COLUMN(TofNSigmaKa, tofNSigmaKa, float); //! Nsigma separation with the Tof for kaon
DECLARE_SOA_COLUMN(TofNSigmaPr, tofNSigmaPr, float); //! Nsigma separation with the Tof for proton
DECLARE_SOA_COLUMN(TofNSigmaDe, tofNSigmaDe, float); //! Nsigma separation with the Tof for deuteron
DECLARE_SOA_COLUMN(TofNSigmaTr, tofNSigmaTr, float); //! Nsigma separation with the Tof for triton
DECLARE_SOA_COLUMN(TofNSigmaHe, tofNSigmaHe, float); //! Nsigma separation with the Tof for helium3

DECLARE_SOA_DYNAMIC_COLUMN(TpcitsNSigmaEl, tpcitsNSigmaEl, [](float tpc, float its) -> float { return std::hypot(tpc, its); }); //! Combined Nsigma separation with Tpc and Its for electon
DECLARE_SOA_DYNAMIC_COLUMN(TpcitsNSigmaPi, tpcitsNSigmaPi, [](float tpc, float its) -> float { return std::hypot(tpc, its); }); //! Combined Nsigma separation with Tpc and Its for pion
DECLARE_SOA_DYNAMIC_COLUMN(TpcitsNSigmaKa, tpcitsNSigmaKa, [](float tpc, float its) -> float { return std::hypot(tpc, its); }); //! Combined Nsigma separation with Tpc and Its for kaon
DECLARE_SOA_DYNAMIC_COLUMN(TpcitsNSigmaPr, tpcitsNSigmaPr, [](float tpc, float its) -> float { return std::hypot(tpc, its); }); //! Combined Nsigma separation with Tpc and Its for proton
DECLARE_SOA_DYNAMIC_COLUMN(TpcitsNSigmaDe, tpcitsNSigmaDe, [](float tpc, float its) -> float { return std::hypot(tpc, its); }); //! Combined Nsigma separation with Tpc and Its for deuteron
DECLARE_SOA_DYNAMIC_COLUMN(TpcitsNSigmaTr, tpcitsNSigmaTr, [](float tpc, float its) -> float { return std::hypot(tpc, its); }); //! Combined Nsigma separation with Tpc and Its for trition
DECLARE_SOA_DYNAMIC_COLUMN(TpcitsNSigmaHe, tpcitsNSigmaHe, [](float tpc, float its) -> float { return std::hypot(tpc, its); }); //! Combined Nsigma separation with Tpc and Its for helium3

DECLARE_SOA_DYNAMIC_COLUMN(TpctofNSigmaEl, tpctofNSigmaEl, [](float tpc, float tof) -> float { return std::hypot(tpc, tof); }); //! Combined Nsigma separation with Tpc and Tof for electons
DECLARE_SOA_DYNAMIC_COLUMN(TpctofNSigmaPi, tpctofNSigmaPi, [](float tpc, float tof) -> float { return std::hypot(tpc, tof); }); //! Combined Nsigma separation with Tpc and Tof for pion
DECLARE_SOA_DYNAMIC_COLUMN(TpctofNSigmaKa, tpctofNSigmaKa, [](float tpc, float tof) -> float { return std::hypot(tpc, tof); }); //! Combined Nsigma separation with Tpc and Tof for kaon
DECLARE_SOA_DYNAMIC_COLUMN(TpctofNSigmaPr, tpctofNSigmaPr, [](float tpc, float tof) -> float { return std::hypot(tpc, tof); }); //! Combined Nsigma separation with Tpc and Tof for proton
DECLARE_SOA_DYNAMIC_COLUMN(TpctofNSigmaDe, tpctofNSigmaDe, [](float tpc, float tof) -> float { return std::hypot(tpc, tof); }); //! Combined Nsigma separation with Tpc and Tof for deuteron
DECLARE_SOA_DYNAMIC_COLUMN(TpctofNSigmaTr, tpctofNSigmaTr, [](float tpc, float tof) -> float { return std::hypot(tpc, tof); }); //! Combined Nsigma separation with Tpc and Tof for triton
DECLARE_SOA_DYNAMIC_COLUMN(TpctofNSigmaHe, tpctofNSigmaHe, [](float tpc, float tof) -> float { return std::hypot(tpc, tof); }); //! Combined Nsigma separation with Tpc and Tof for helium3

// ---------------------------------------------------------------------------
// purity: up to 4 species' nSigma (per detector: Its, Tpc, Tof) packed into a
// single int64_t column each, see utils::packPurity4/unpackPurity4. Which
// species occupies which of the 4 slots is decided at producer init time
// (from the active requirePidXxx flags, in canonical species order) and
// exposed via a self-documenting histogram -- it is not stored per-row.
// ---------------------------------------------------------------------------
constexpr float NSigmaPurityMagMin = 1e-3f; // resolution floor near the signal peak
constexpr float NSigmaPurityMagMax = 50.f;  // clamp for the tails

DECLARE_SOA_COLUMN(ItsPackedNSigma, itsPackedNSigma, int64_t); //! 4 species' Its nSigma, log-binned and packed
DECLARE_SOA_COLUMN(TpcPackedNSigma, tpcPackedNSigma, int64_t); //! 4 species' Tpc nSigma, log-binned and packed
DECLARE_SOA_COLUMN(TofPackedNSigma, tofPackedNSigma, int64_t); //! 4 species' Tof nSigma, log-binned and packed
// if false, all 4 Tof slots are meaningless placeholders (producer writes 0 to all of them) --
// check this flag before reading any TofNSigmaSlotN; never infer missingness from the slot value
DECLARE_SOA_COLUMN(PurityHasTof, purityHasTof, bool); //! whether the Tof slots are meaningful for this track (species-independent)

// NOLINTBEGIN(cppcoreguidelines-macro-usage)
// each dynamic column below is bound to its PackedNSigma column at the table-declaration
// site, e.g. femtotracks::ItsNSigmaSlot0<femtotracks::ItsPackedNSigma>
#define FEMTO_PURITY_SLOT_COLUMN(Detector, detector)                                                                                                                                                                    \
  DECLARE_SOA_DYNAMIC_COLUMN(Detector##NSigmaSlot0, detector##NSigmaSlot0, [](int64_t packed) -> float { return o2::analysis::femto::utils::unpackPurityNSigma4(packed, 0, NSigmaPurityMagMin, NSigmaPurityMagMax); }); \
  DECLARE_SOA_DYNAMIC_COLUMN(Detector##NSigmaSlot1, detector##NSigmaSlot1, [](int64_t packed) -> float { return o2::analysis::femto::utils::unpackPurityNSigma4(packed, 1, NSigmaPurityMagMin, NSigmaPurityMagMax); }); \
  DECLARE_SOA_DYNAMIC_COLUMN(Detector##NSigmaSlot2, detector##NSigmaSlot2, [](int64_t packed) -> float { return o2::analysis::femto::utils::unpackPurityNSigma4(packed, 2, NSigmaPurityMagMin, NSigmaPurityMagMax); }); \
  DECLARE_SOA_DYNAMIC_COLUMN(Detector##NSigmaSlot3, detector##NSigmaSlot3, [](int64_t packed) -> float { return o2::analysis::femto::utils::unpackPurityNSigma4(packed, 3, NSigmaPurityMagMin, NSigmaPurityMagMax); });

FEMTO_PURITY_SLOT_COLUMN(Its, its)
FEMTO_PURITY_SLOT_COLUMN(Tpc, tpc)
FEMTO_PURITY_SLOT_COLUMN(Tof, tof)
#undef FEMTO_PURITY_SLOT_COLUMN
// NOLINTEND(cppcoreguidelines-macro-usage)

} // namespace femtotracks

// table for basic track information
DECLARE_SOA_TABLE_STAGED_VERSIONED(FTracks_001, "FTRACK", 1, //! femto tracks
                                   o2::soa::Index<>,
                                   femtobase::stored::FColId,
                                   femtobase::stored::SignedPt,
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtobase::dynamic::Sign<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::Pt<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::P<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>);
using FTracks = FTracks_001;
using FTrack = FTracks::iterator;
using StoredFTracks = StoredFTracks_001;

// table for basic track information, compressed/binned kinematics
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLiteTracks_001, "FLITETRACK", 1, //! femto tracks, binned kinematics
                                   o2::soa::Index<>,
                                   femtobase::stored::FLiteColId,
                                   femtobase::lite::SignedBinnedPt,
                                   femtobase::lite::BinnedEta,
                                   femtobase::lite::BinnedPhi,
                                   femtobase::lite::Sign<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::SignedPt<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::signedpt::Pt<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::Eta<femtobase::lite::BinnedEta>,
                                   femtobase::lite::Phi<femtobase::lite::BinnedPhi>);
using FLiteTracks = FLiteTracks_001;
using FLiteTrack = FLiteTracks::iterator;
using StoredFLiteTracks = StoredFLiteTracks_001;

namespace femtodaughters
{
// index into the track table, -1 if the daughter is not stored there as a track itself
DECLARE_SOA_INDEX_COLUMN_FULL(Track, track, int32_t, FTracks, "_Track"); //! index column for the track table
namespace lite
{
DECLARE_SOA_INDEX_COLUMN_FULL(Track, track, int32_t, FLiteTracks, "_Track"); //! index column for the lite track table
} // namespace lite
} // namespace femtodaughters

// table of daughter tracks of composite particles (V0s, ...)
// one row per unique track and dataframe: candidates sharing a daughter point to the same row,
// so pair cleaning can compare daughter indices directly
DECLARE_SOA_TABLE_STAGED_VERSIONED(FDaughters_001, "FDAUGHTER", 1, //! femto daughters
                                   o2::soa::Index<>,
                                   femtodaughters::TrackId);
using FDaughters = FDaughters_001;
using FDaughter = FDaughters::iterator;
using StoredFDaughters = StoredFDaughters_001;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FLiteDaughters_001, "FLITEDAUGHTER", 1, //! femto daughters, pointing into the lite track table
                                   o2::soa::Index<>,
                                   femtodaughters::lite::TrackId);
using FLiteDaughters = FLiteDaughters_001;
using FLiteDaughter = FLiteDaughters::iterator;
using StoredFLiteDaughters = StoredFLiteDaughters_001;

// table for track selections and PID selections
DECLARE_SOA_TABLE_STAGED_VERSIONED(FTrackMasks_001, "FTRACKMASK", 1, //! track masks
                                   femtotracks::Mask);
using FTrackMasks = FTrackMasks_001;
using StoredFTrackMasks = StoredFTrackMasks_001;

// table for track mass (using tof mass
DECLARE_SOA_TABLE_STAGED_VERSIONED(FTrackMass_001, "FTRACKMASS", 1, //! track mass
                                   femtobase::stored::Mass);
using FTrackMass = FTrackMass_001;
using StoredFTrackMass = StoredFTrackMass_001;

// table for track DCA
DECLARE_SOA_TABLE_STAGED_VERSIONED(FTrackDcas_001, "FTRACKDCAS", 1, //! track dcas
                                   femtotracks::DcaXY,
                                   femtotracks::DcaZ,
                                   femtotracks::Dca<femtotracks::DcaXY, femtotracks::DcaZ>);
using FTrackDcas = FTrackDcas_001;
using StoredFTrackDcas = StoredFTrackDcas_001;

// table for extra track information
DECLARE_SOA_TABLE_STAGED_VERSIONED(FTrackExtras_001, "FTRACKEXTRA", 1, //! track extra information
                                   femtotracks::IsPVContributor,
                                   femtotracks::ItsNCls,
                                   femtotracks::ItsNClsInnerBarrel,
                                   femtotracks::ItsChi2NCl,
                                   femtotracks::ItsClusterSizes,
                                   femtotracks::TpcSignal,
                                   femtotracks::TpcInnerParam,
                                   femtotracks::TpcNClsFound,
                                   femtotracks::TpcNClsCrossedRows,
                                   femtotracks::TpcNClsShared,
                                   femtotracks::TofBeta,
                                   femtotracks::TpcChi2NCl,
                                   femtotracks::DetectorMap,
                                   femtotracks::FillType,
                                   femtotracks::TpcCrossedRowsOverFound<femtotracks::TpcNClsFound, femtotracks::TpcNClsCrossedRows>,
                                   femtotracks::TpcSharedOverFound<femtotracks::TpcNClsFound, femtotracks::TpcNClsShared>,
                                   femtotracks::HasIts<femtotracks::DetectorMap>,
                                   femtotracks::HasTpc<femtotracks::DetectorMap>,
                                   femtotracks::HasTof<femtotracks::DetectorMap>,
                                   femtotracks::IsDaughterOnly<femtotracks::FillType>);
using FTrackExtras = FTrackExtras_001;

// table for extra information of daughters, joinable row by row with FDaughters or FLiteDaughters
// same columns as FTrackExtras, except the fill type (every row of the daughter table is a daughter)
DECLARE_SOA_TABLE_STAGED_VERSIONED(FDaughterExtras_001, "FDAUGHTEREXTRA", 1, //! daughter extra information
                                   femtotracks::IsPVContributor,
                                   femtotracks::ItsNCls,
                                   femtotracks::ItsNClsInnerBarrel,
                                   femtotracks::ItsChi2NCl,
                                   femtotracks::ItsClusterSizes,
                                   femtotracks::TpcSignal,
                                   femtotracks::TpcInnerParam,
                                   femtotracks::TpcNClsFound,
                                   femtotracks::TpcNClsCrossedRows,
                                   femtotracks::TpcNClsShared,
                                   femtotracks::TpcChi2NCl,
                                   femtotracks::DetectorMap,
                                   femtotracks::TpcCrossedRowsOverFound<femtotracks::TpcNClsFound, femtotracks::TpcNClsCrossedRows>,
                                   femtotracks::TpcSharedOverFound<femtotracks::TpcNClsFound, femtotracks::TpcNClsShared>,
                                   femtotracks::HasIts<femtotracks::DetectorMap>,
                                   femtotracks::HasTpc<femtotracks::DetectorMap>,
                                   femtotracks::HasTof<femtotracks::DetectorMap>);
using FDaughterExtras = FDaughterExtras_001;
using StoredFDaughterExtras = StoredFDaughterExtras_001;

// table for extra PID information
DECLARE_SOA_TABLE_STAGED_VERSIONED(FElectronPids_001, "FELECTRONPID", 1, //! full electron pid
                                   femtotracks::ItsNSigmaEl,
                                   femtotracks::TpcNSigmaEl,
                                   femtotracks::TofNSigmaEl,
                                   femtotracks::TpcitsNSigmaEl<femtotracks::TpcNSigmaEl, femtotracks::ItsNSigmaEl>,
                                   femtotracks::TpctofNSigmaEl<femtotracks::TpcNSigmaEl, femtotracks::TofNSigmaEl>);
using FElectronPids = FElectronPids_001;
DECLARE_SOA_TABLE_STAGED_VERSIONED(FPionPids_001, "FPIONPID", 1, //! full pion pid
                                   femtotracks::ItsNSigmaPi,
                                   femtotracks::TpcNSigmaPi,
                                   femtotracks::TofNSigmaPi,
                                   femtotracks::TpcitsNSigmaPi<femtotracks::TpcNSigmaPi, femtotracks::ItsNSigmaPi>,
                                   femtotracks::TpctofNSigmaPi<femtotracks::TpcNSigmaPi, femtotracks::TofNSigmaPi>);
using FPionPids = FPionPids_001;
DECLARE_SOA_TABLE_STAGED_VERSIONED(FKaonPids_001, "FKAONPID", 1, //! full kaon pid
                                   femtotracks::ItsNSigmaKa,
                                   femtotracks::TpcNSigmaKa,
                                   femtotracks::TofNSigmaKa,
                                   femtotracks::TpcitsNSigmaKa<femtotracks::TpcNSigmaKa, femtotracks::ItsNSigmaKa>,
                                   femtotracks::TpctofNSigmaKa<femtotracks::TpcNSigmaKa, femtotracks::TofNSigmaKa>);
using FKaonPids = FKaonPids_001;
DECLARE_SOA_TABLE_STAGED_VERSIONED(FProtonPids_001, "FPROTONPID", 1, //! full proton pid
                                   femtotracks::ItsNSigmaPr,
                                   femtotracks::TpcNSigmaPr,
                                   femtotracks::TofNSigmaPr,
                                   femtotracks::TpcitsNSigmaPr<femtotracks::TpcNSigmaPr, femtotracks::ItsNSigmaPr>,
                                   femtotracks::TpctofNSigmaPr<femtotracks::TpcNSigmaPr, femtotracks::TofNSigmaPr>);
using FProtonPids = FProtonPids_001;
DECLARE_SOA_TABLE_STAGED_VERSIONED(FDeuteronPids_001, "FDEUTERONPID", 1, //! full deuteron pid
                                   femtotracks::ItsNSigmaDe,
                                   femtotracks::TpcNSigmaDe,
                                   femtotracks::TofNSigmaDe,
                                   femtotracks::TpcitsNSigmaDe<femtotracks::TpcNSigmaDe, femtotracks::ItsNSigmaDe>,
                                   femtotracks::TpctofNSigmaDe<femtotracks::TpcNSigmaDe, femtotracks::TofNSigmaDe>);
using FDeuteronPids = FDeuteronPids_001;
DECLARE_SOA_TABLE_STAGED_VERSIONED(FTritonPids_001, "FTRITONPID", 1, //! full triton pid
                                   femtotracks::ItsNSigmaTr,
                                   femtotracks::TpcNSigmaTr,
                                   femtotracks::TofNSigmaTr,
                                   femtotracks::TpcitsNSigmaTr<femtotracks::TpcNSigmaTr, femtotracks::ItsNSigmaTr>,
                                   femtotracks::TpctofNSigmaTr<femtotracks::TpcNSigmaTr, femtotracks::TofNSigmaTr>);
using FTritonPids = FTritonPids_001;
DECLARE_SOA_TABLE_STAGED_VERSIONED(FHeliumPids_001, "FHELIUMPID", 1, //! full helium3 pid
                                   femtotracks::ItsNSigmaHe,
                                   femtotracks::TpcNSigmaHe,
                                   femtotracks::TofNSigmaHe,
                                   femtotracks::TpcitsNSigmaHe<femtotracks::TpcNSigmaHe, femtotracks::ItsNSigmaHe>,
                                   femtotracks::TpctofNSigmaHe<femtotracks::TpcNSigmaHe, femtotracks::TofNSigmaHe>);
using FHeliumPids = FHeliumPids_001;

using FTrackPids = soa::Join<FElectronPids, FPionPids, FKaonPids, FProtonPids, FDeuteronPids, FTritonPids, FHeliumPids>;

// PID of daughters, one table per species, each joinable row by row with FDaughters or FLiteDaughters
// (the daughter table is shared by all composite particles, so a daughter row can be e.g. a proton for one
// candidate and a pion for another; enable the species needed by any of them)
// no ITS PID: daughters of weak decays usually have too few ITS hits for it
DECLARE_SOA_TABLE_STAGED_VERSIONED(FDaughterPionPids_001, "FDAUPIONPID", 1, //! daughter pion pid
                                   femtotracks::TpcNSigmaPi);
using FDaughterPionPids = FDaughterPionPids_001;
DECLARE_SOA_TABLE_STAGED_VERSIONED(FDaughterKaonPids_001, "FDAUKAONPID", 1, //! daughter kaon pid
                                   femtotracks::TpcNSigmaKa);
using FDaughterKaonPids = FDaughterKaonPids_001;
DECLARE_SOA_TABLE_STAGED_VERSIONED(FDaughterProtonPids_001, "FDAUPROTONPID", 1, //! daughter proton pid
                                   femtotracks::TpcNSigmaPr);
using FDaughterProtonPids = FDaughterProtonPids_001;

// tables for track purity extraction: up to 4 species' nSigma packed per detector (see
// femtotracks::PurityNSlots / utils::packPurity4). Slot assignment is not stored here --
// it is exposed separately via a self-documenting histogram at producer init time.
DECLARE_SOA_TABLE_STAGED_VERSIONED(FItsPurity_001, "FITSPURITY", 1, //! up to 4 species' Its nSigma, packed
                                   femtotracks::ItsPackedNSigma,
                                   femtotracks::ItsNSigmaSlot0<femtotracks::ItsPackedNSigma>,
                                   femtotracks::ItsNSigmaSlot1<femtotracks::ItsPackedNSigma>,
                                   femtotracks::ItsNSigmaSlot2<femtotracks::ItsPackedNSigma>,
                                   femtotracks::ItsNSigmaSlot3<femtotracks::ItsPackedNSigma>);
using FItsPurity = FItsPurity_001;
using StoredFItsPurity = StoredFItsPurity_001;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FTpcPurity_001, "FTPCPURITY", 1, //! up to 4 species' Tpc nSigma, packed
                                   femtotracks::TpcPackedNSigma,
                                   femtotracks::TpcNSigmaSlot0<femtotracks::TpcPackedNSigma>,
                                   femtotracks::TpcNSigmaSlot1<femtotracks::TpcPackedNSigma>,
                                   femtotracks::TpcNSigmaSlot2<femtotracks::TpcPackedNSigma>,
                                   femtotracks::TpcNSigmaSlot3<femtotracks::TpcPackedNSigma>);
using FTpcPurity = FTpcPurity_001;
using StoredFTpcPurity = StoredFTpcPurity_001;

// also carries PurityHasTof (species-independent: whether this track reached Tof at all) --
// the most natural home for it, since it only matters for interpreting the Tof slots
DECLARE_SOA_TABLE_STAGED_VERSIONED(FTofPurity_001, "FTOFPURITY", 1, //! up to 4 species' Tof nSigma, packed
                                   femtotracks::TofPackedNSigma,
                                   femtotracks::PurityHasTof,
                                   femtotracks::TofNSigmaSlot0<femtotracks::TofPackedNSigma>,
                                   femtotracks::TofNSigmaSlot1<femtotracks::TofPackedNSigma>,
                                   femtotracks::TofNSigmaSlot2<femtotracks::TofPackedNSigma>,
                                   femtotracks::TofNSigmaSlot3<femtotracks::TofPackedNSigma>);
using FTofPurity = FTofPurity_001;
using StoredFTofPurity = StoredFTofPurity_001;

namespace femtotwotrackresonances
{
// columns for resonance bit masks
// DECLARE_SOA_COLUMN(Mask, mask, o2::analysis::femto::datatypes::TwoTrackResonanceMaskType); //! Bitmask for resonance selections
DECLARE_SOA_COLUMN(MaskPosDau, maskPosDau, o2::analysis::femto::datatypes::TrackMaskType); //! Bitmask for positive daughter
DECLARE_SOA_COLUMN(PosDauHasHighMomentum, posDauHasHighMomentum, bool);                    //! switch for pid threshold
DECLARE_SOA_COLUMN(MaskNegDau, maskNegDau, o2::analysis::femto::datatypes::TrackMaskType); //! Bitmask for negative daughter
DECLARE_SOA_COLUMN(NegDauHasHighMomentum, negDauHasHighMomentum, bool);                    //! switch for pid threshold

// id columns for resonance daughter tracks
DECLARE_SOA_INDEX_COLUMN_FULL(PosDau, posDau, int32_t, FTracks, "_PosDau"); //! index column for positive daughter track
DECLARE_SOA_INDEX_COLUMN_FULL(NegDau, negDau, int32_t, FTracks, "_NegDau"); //! index column for negative daughter track
} // namespace femtotwotrackresonances
// table for phis
DECLARE_SOA_TABLE_STAGED_VERSIONED(FPhis_001, "FPHI", 1, //! femto phis
                                   o2::soa::Index<>,
                                   femtobase::stored::FColId,
                                   femtobase::stored::Pt,
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtobase::stored::Mass,
                                   femtotwotrackresonances::PosDauId,
                                   femtotwotrackresonances::NegDauId,
                                   femtobase::dynamic::P<femtobase::stored::Pt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::Pt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::Pt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::Pt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>);
using FPhis = FPhis_001;
using StoredFPhis = StoredFPhis_001;
DECLARE_SOA_TABLE_STAGED_VERSIONED(FPhiMasks_001, "FPHIMASK", 1, //! mask for phis
                                   femtotwotrackresonances::MaskPosDau,
                                   femtotwotrackresonances::PosDauHasHighMomentum,
                                   femtotwotrackresonances::MaskNegDau,
                                   femtotwotrackresonances::NegDauHasHighMomentum);
using FPhiMasks = FPhiMasks_001;
using StoredFPhiMasks = StoredFPhiMasks_001;

// table for kstars
DECLARE_SOA_TABLE_STAGED_VERSIONED(FKstar0s_001, "FKSTAR0", 1, //! femto k0star
                                   o2::soa::Index<>,
                                   femtobase::stored::FColId,
                                   femtobase::stored::SignedPt, //! +1 for k0star and -1 for k0starbar
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtobase::stored::Mass,
                                   femtotwotrackresonances::PosDauId,
                                   femtotwotrackresonances::NegDauId,
                                   femtobase::dynamic::Sign<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::Pt<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::P<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>);
using FKstar0s = FKstar0s_001;
DECLARE_SOA_TABLE_STAGED_VERSIONED(FKstar0Masks_001, "FKSTAR0MASK", 1, //! k0star masks
                                   femtotwotrackresonances::MaskPosDau,
                                   femtotwotrackresonances::PosDauHasHighMomentum,
                                   femtotwotrackresonances::MaskNegDau,
                                   femtotwotrackresonances::NegDauHasHighMomentum);
using FKstar0Masks = FKstar0Masks_001;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FRho0s_001, "FRHO0", 1, //! femto rho0s
                                   o2::soa::Index<>,
                                   femtobase::stored::FColId,
                                   femtobase::stored::Pt,
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtobase::stored::Mass,
                                   femtotwotrackresonances::PosDauId,
                                   femtotwotrackresonances::NegDauId,
                                   femtobase::dynamic::P<femtobase::stored::Pt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::Pt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::Pt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::Pt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>);
using FRho0s = FRho0s_001;
using StoredFRho0s = StoredFRho0s_001;
DECLARE_SOA_TABLE_STAGED_VERSIONED(FRho0Masks_001, "FRHO0MASK", 1, //! rho0s masks
                                   femtotwotrackresonances::MaskPosDau,
                                   femtotwotrackresonances::PosDauHasHighMomentum,
                                   femtotwotrackresonances::MaskNegDau,
                                   femtotwotrackresonances::NegDauHasHighMomentum);
using FRho0Masks = FRho0Masks_001;
using StoredFRho0Masks = StoredFRho0Masks_001;

namespace femtov0s
{
// columns for bit masks
DECLARE_SOA_COLUMN(Mask, mask, o2::analysis::femto::datatypes::V0MaskType); //! Bitmask for v0 selections
//
namespace legacy001
{
DECLARE_SOA_COLUMN(Mask, mask, o2::analysis::femto::datatypes::V0MaskType001); //! Bitmask for v0 selections
}

// columns for debug information
DECLARE_SOA_COLUMN(MassAnti, massAnti, float);             //! mass of particle using antiparticle hypothesis (for Lambda/AntiLambda extra table)
DECLARE_SOA_COLUMN(MassLambda, massLambda, float);         //! Mass of Lambda (for k0short table)
DECLARE_SOA_COLUMN(MassAntiLambda, massAntiLambda, float); //! Mass of AntiLambda (for k0short table)
DECLARE_SOA_COLUMN(MassK0short, massK0short, float);       //! Mass of K0short (for lambda/antitlambda table)
DECLARE_SOA_COLUMN(CosPa, cosPa, float);                   //! Cosine of poiting angle
DECLARE_SOA_DYNAMIC_COLUMN(Pa, pa,                         //! pointing angle
                           [](float cosPa) -> float {
                             return std::acos(cosPa);
                           });
DECLARE_SOA_COLUMN(DauDca, dauDca, float);                     //! Lambda daughter DCA at decay vertex
DECLARE_SOA_COLUMN(StrangeTofPosDau, strangeTofPosDau, float); //! TOF Strangeness for positive daughter
DECLARE_SOA_COLUMN(StrangeTofNegDau, strangeTofNegDau, float); //! TOF Strangeness for negative daughter
DECLARE_SOA_COLUMN(TransRadius, transRadius, float);           //! Lambda transvers radius
DECLARE_SOA_COLUMN(DecayVtxX, decayVtxX, float);               //! x coordinate of Lambda decay vertex
DECLARE_SOA_COLUMN(DecayVtxY, decayVtxY, float);               //! y coordinate of Lambda decay vertex
DECLARE_SOA_COLUMN(DecayVtxZ, decayVtxZ, float);               //! z coordinate of Lambda decay vertex
DECLARE_SOA_DYNAMIC_COLUMN(DecayVtx, decayVtx,                 //! distance of decay vertex from nominal interaction point
                           [](float vtxX, float vtxY, float vtxZ) -> float {
                             return std::hypot(vtxX, vtxY, vtxZ);
                           });
DECLARE_SOA_COLUMN(Alpha, alpha, float); //! Armenteros-Podolanski alpha
DECLARE_SOA_COLUMN(QtArm, qtArm, float); //! Armenteros-Podolanski qt

// id columns for Lambda daughter tracks
DECLARE_SOA_INDEX_COLUMN_FULL(PosDau, posDau, int32_t, FTracks, "_PosDau"); //! index column for positive daughter track
DECLARE_SOA_INDEX_COLUMN_FULL(NegDau, negDau, int32_t, FTracks, "_NegDau"); //! index column for negative daughter track

namespace lite
{

constexpr float LambdaMassMin = 1.05f; // Kinematic lower limit
constexpr float LambdaMassMax = 1.30f;
constexpr float LambdaMassStep = (LambdaMassMax - LambdaMassMin) / 65536.f;

// K0short: PDG mass 0.497611 GeV roughly ±100 MeV window
constexpr float K0shortMassMin = 0.4f;
constexpr float K0shortMassMax = 0.6f;
constexpr float K0shortMassStep = (K0shortMassMax - K0shortMassMin) / 65536.f;

inline uint16_t binLambdaMass(float lambdaMass) { return o2::analysis::femto::utils::binLinear<uint16_t>(lambdaMass, LambdaMassMin, LambdaMassMax, LambdaMassStep); }
inline float unBinLambdaMass(uint16_t binned) { return o2::analysis::femto::utils::unBinLinear<uint16_t>(binned, LambdaMassMin, LambdaMassStep); }

inline uint16_t binK0shortMass(float lambdaMass) { return o2::analysis::femto::utils::binLinear<uint16_t>(lambdaMass, K0shortMassMin, K0shortMassMax, K0shortMassStep); }
inline float unBinK0shortMass(uint16_t binned) { return o2::analysis::femto::utils::unBinLinear<uint16_t>(binned, K0shortMassMin, K0shortMassStep); }

DECLARE_SOA_COLUMN(BinnedLambdaMass, binnedLambdaMass, uint16_t);
DECLARE_SOA_COLUMN(BinnedK0shortMass, binnedK0shortMass, uint16_t);

DECLARE_SOA_DYNAMIC_COLUMN(LambdaMass, lambdaMass,
                           [](uint16_t binnedLambdaMass) -> float {
                             return unBinLambdaMass(binnedLambdaMass);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(K0shortMass, k0shortMass,
                           [](uint16_t binnedK0shortMass) -> float {
                             return unBinK0shortMass(binnedK0shortMass);
                           });

// index for lite track table
DECLARE_SOA_INDEX_COLUMN_FULL(PosDau, posDau, int32_t, FLiteTracks, "_PosDau"); //! index column for positive daughter track
DECLARE_SOA_INDEX_COLUMN_FULL(NegDau, negDau, int32_t, FLiteTracks, "_NegDau"); //! index column for negative daughter track

} // namespace lite
} // namespace femtov0s

// table for basic lambda information
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLambdas_001, "FLAMBDA", 1, //! femto lambdas
                                   o2::soa::Index<>,
                                   femtobase::stored::FColId,
                                   femtobase::stored::SignedPt, // use sign to differentiate between lambda (+1) and antilambda (-1)
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtobase::stored::Mass, // mass of the lambda/antilambda depending on the sign of the pt
                                   femtov0s::PosDauId,
                                   femtov0s::NegDauId,
                                   femtobase::dynamic::Sign<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::Pt<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::P<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>);
// version 2: daughters are reached through the decay table (decay angles, vertex and FDaughters rows), not the track table
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLambdas_002, "FLAMBDA", 2, //! femto lambdas
                                   o2::soa::Index<>,
                                   femtobase::stored::FColId,
                                   femtobase::stored::SignedPt, // use sign to differentiate between lambda (+1) and antilambda (-1)
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtobase::stored::Mass, // mass of the lambda/antilambda depending on the sign of the pt
                                   femtobase::dynamic::Sign<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::Pt<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::P<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>);
using FLambdas = FLambdas_002;
using StoredFLambdas = StoredFLambdas_002;

// table for basic lambda information with compressed/binned kinematics
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLiteLambdas_001, "FLITELAMBDA", 1,
                                   o2::soa::Index<>,
                                   femtobase::stored::FLiteColId,
                                   femtobase::lite::SignedBinnedPt,
                                   femtobase::lite::BinnedEta,
                                   femtobase::lite::BinnedPhi,
                                   femtov0s::lite::BinnedLambdaMass,
                                   femtov0s::lite::PosDauId,
                                   femtov0s::lite::NegDauId,
                                   femtobase::lite::Sign<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::SignedPt<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::signedpt::Pt<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::Eta<femtobase::lite::BinnedEta>,
                                   femtobase::lite::Phi<femtobase::lite::BinnedPhi>,
                                   femtov0s::lite::LambdaMass<femtov0s::lite::BinnedLambdaMass>);
// version 2: daughters are reached through the decay table (decay angles, vertex and FDaughters rows), not the track table
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLiteLambdas_002, "FLITELAMBDA", 2,
                                   o2::soa::Index<>,
                                   femtobase::stored::FLiteColId,
                                   femtobase::lite::SignedBinnedPt,
                                   femtobase::lite::BinnedEta,
                                   femtobase::lite::BinnedPhi,
                                   femtov0s::lite::BinnedLambdaMass,
                                   femtobase::lite::Sign<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::SignedPt<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::signedpt::Pt<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::Eta<femtobase::lite::BinnedEta>,
                                   femtobase::lite::Phi<femtobase::lite::BinnedPhi>,
                                   femtov0s::lite::LambdaMass<femtov0s::lite::BinnedLambdaMass>);
using FLiteLambdas = FLiteLambdas_002;
using FLiteLambda = FLiteLambdas::iterator;
using StoredFLiteLambdas = StoredFLiteLambdas_002;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FLambdaMasks_001, "FLAMBDAMASK", 1, //! legacy lambda mask
                                   femtov0s::legacy001::Mask);

DECLARE_SOA_TABLE_STAGED_VERSIONED(FLambdaMasks_002, "FLAMBDAMASK", 2, //! lambda mask
                                   femtov0s::Mask);

using FLambdaMasks = FLambdaMasks_002;
using StoredFLambdaMasks = StoredFLambdaMasks_002;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FLambdaExtras_001, "FLAMBDAEXTRA", 1, //! lambda extra information
                                   femtov0s::MassAnti,                   // put mass of antiparticle, i.e. antilambda mass for lambdas and vice versa
                                   femtov0s::MassK0short,
                                   femtov0s::CosPa,
                                   femtov0s::DauDca,
                                   femtov0s::StrangeTofPosDau,
                                   femtov0s::StrangeTofNegDau,
                                   femtov0s::TransRadius,
                                   femtov0s::DecayVtxX,
                                   femtov0s::DecayVtxY,
                                   femtov0s::DecayVtxZ,
                                   femtov0s::Alpha,
                                   femtov0s::QtArm,
                                   femtov0s::DecayVtx<femtov0s::DecayVtxX, femtov0s::DecayVtxY, femtov0s::DecayVtxZ>,
                                   femtov0s::Pa<femtov0s::CosPa>);

using FLambdaExtras = FLambdaExtras_001;

// table for lambda fraction extraction (cpa only -- mass is already in FLambdas, no need to duplicate it)
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLambdaFrac_001, "FLAMBDAFRAC", 1, //! lambda cpa for fraction extraction
                                   femtov0s::CosPa);
using FLambdaFrac = FLambdaFrac_001;
using StoredFLambdaFrac = StoredFLambdaFrac_001;

// table for basic k0short information
DECLARE_SOA_TABLE_STAGED_VERSIONED(FK0shorts_001, "FK0SHORT", 1, //! femto k0shorts
                                   o2::soa::Index<>,
                                   femtobase::stored::FColId,
                                   femtobase::stored::Pt,
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtobase::stored::Mass,
                                   femtov0s::PosDauId,
                                   femtov0s::NegDauId,
                                   femtobase::dynamic::P<femtobase::stored::Pt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::Pt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::Pt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::Pt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>);
// version 2: daughters are reached through the decay table (decay angles, vertex and FDaughters rows), not the track table
DECLARE_SOA_TABLE_STAGED_VERSIONED(FK0shorts_002, "FK0SHORT", 2, //! femto k0shorts
                                   o2::soa::Index<>,
                                   femtobase::stored::FColId,
                                   femtobase::stored::Pt,
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtobase::stored::Mass,
                                   femtobase::dynamic::P<femtobase::stored::Pt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::Pt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::Pt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::Pt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>);
using FK0shorts = FK0shorts_002;
using StoredFK0shorts = StoredFK0shorts_002;

// table for basic lambda information with compressed/binned kinematics
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLiteK0shorts_001, "FLITEK0SHORT", 1,
                                   o2::soa::Index<>,
                                   femtobase::stored::FLiteColId,
                                   femtobase::lite::UnsignedBinnedPt,
                                   femtobase::lite::BinnedEta,
                                   femtobase::lite::BinnedPhi,
                                   femtov0s::lite::BinnedK0shortMass,
                                   femtov0s::lite::PosDauId,
                                   femtov0s::lite::NegDauId,
                                   femtobase::lite::unsignedpt::Pt<femtobase::lite::UnsignedBinnedPt>,
                                   femtobase::lite::Eta<femtobase::lite::BinnedEta>,
                                   femtobase::lite::Phi<femtobase::lite::BinnedPhi>,
                                   femtov0s::lite::K0shortMass<femtov0s::lite::BinnedK0shortMass>);
// version 2: daughters are reached through the decay table (decay angles, vertex and FDaughters rows), not the track table
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLiteK0shorts_002, "FLITEK0SHORT", 2,
                                   o2::soa::Index<>,
                                   femtobase::stored::FLiteColId,
                                   femtobase::lite::UnsignedBinnedPt,
                                   femtobase::lite::BinnedEta,
                                   femtobase::lite::BinnedPhi,
                                   femtov0s::lite::BinnedK0shortMass,
                                   femtobase::lite::unsignedpt::Pt<femtobase::lite::UnsignedBinnedPt>,
                                   femtobase::lite::Eta<femtobase::lite::BinnedEta>,
                                   femtobase::lite::Phi<femtobase::lite::BinnedPhi>,
                                   femtov0s::lite::K0shortMass<femtov0s::lite::BinnedK0shortMass>);
using FLiteK0shorts = FLiteK0shorts_002;
using FLiteK0short = FLiteK0shorts::iterator;
using StoredFLiteK0shorts = StoredFLiteK0shorts_002;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FK0shortMasks_001, "FK0SHORTMASK", 1, //! legacy k0short masks
                                   femtov0s::legacy001::Mask);

DECLARE_SOA_TABLE_STAGED_VERSIONED(FK0shortMasks_002, "FK0SHORTMASK", 2, //! k0short masks
                                   femtov0s::Mask);
using FK0shortMasks = FK0shortMasks_002;
using StoredFK0shortMasks = StoredFK0shortMasks_002;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FK0shortExtras_001, "FK0SHORTEXTRA", 1, //! k0short extra information
                                   femtov0s::MassLambda,
                                   femtov0s::MassAntiLambda,
                                   femtov0s::CosPa,
                                   femtov0s::DauDca,
                                   femtov0s::StrangeTofPosDau,
                                   femtov0s::StrangeTofNegDau,
                                   femtov0s::TransRadius,
                                   femtov0s::DecayVtxX,
                                   femtov0s::DecayVtxY,
                                   femtov0s::DecayVtxZ,
                                   femtov0s::Alpha,
                                   femtov0s::QtArm,
                                   femtov0s::DecayVtx<femtov0s::DecayVtxX, femtov0s::DecayVtxY, femtov0s::DecayVtxZ>,
                                   femtov0s::Pa<femtov0s::CosPa>);

using FK0shortExtras = FK0shortExtras_001;

// table for k0short fraction extraction (cpa only -- mass is already in FK0shorts, no need to duplicate it)
DECLARE_SOA_TABLE_STAGED_VERSIONED(FK0shortFrac_001, "FK0SHORTFRAC", 1, //! k0short cpa for fraction extraction
                                   femtov0s::CosPa);
using FK0shortFrac = FK0shortFrac_001;

// two-body decay kinematics of V0s (see PWGCF/Femto/Core/decayKinematics.h)
// together with the V0 kinematics, the rest frame angles of the positive daughter determine both daughter
// momenta at the decay vertex; the decay vertex is the starting point of the daughter helices.
// The decay vertex is stored relative to the primary vertex, so that primary tracks start at the origin
// and close pair rejection needs no further information on the primary vertex
namespace femtov0decays
{
DECLARE_SOA_COLUMN(ThetaStar, thetaStar, float); //! polar angle of the positive daughter in the V0 rest frame
DECLARE_SOA_COLUMN(PsiStar, psiStar, float);     //! azimuthal angle of the positive daughter in the V0 rest frame
DECLARE_SOA_COLUMN(VtxX, vtxX, float);           //! x coordinate of the decay vertex relative to the primary vertex (cm)
DECLARE_SOA_COLUMN(VtxY, vtxY, float);           //! y coordinate of the decay vertex relative to the primary vertex (cm)
DECLARE_SOA_COLUMN(VtxZ, vtxZ, float);           //! z coordinate of the decay vertex relative to the primary vertex (cm)

DECLARE_SOA_INDEX_COLUMN_FULL(PosDaughter, posDaughter, int32_t, FDaughters, "_PosDaughter"); //! index column for positive daughter
DECLARE_SOA_INDEX_COLUMN_FULL(NegDaughter, negDaughter, int32_t, FDaughters, "_NegDaughter"); //! index column for negative daughter

namespace lite
{
constexpr float ThetaStarMin = 0.f;
constexpr float ThetaStarMax = constants::math::PI;
constexpr float ThetaStarStep = (ThetaStarMax - ThetaStarMin) / 65536.f;

constexpr float PsiStarMin = 0.f;
constexpr float PsiStarMax = constants::math::TwoPI;
constexpr float PsiStarStep = (PsiStarMax - PsiStarMin) / 65536.f;

// 0.05 cm steps are well below the precision needed for close pair rejection at the TPC radii
constexpr float VtxStep = 0.05f;
constexpr float VtxMin = -VtxStep * 32768.f;
constexpr float VtxMax = VtxStep * 32767.f;

inline uint16_t binThetaStar(float thetaStar) { return o2::analysis::femto::utils::binLinear<uint16_t>(thetaStar, ThetaStarMin, ThetaStarMax, ThetaStarStep); }
inline float unBinThetaStar(uint16_t binned) { return o2::analysis::femto::utils::unBinLinear<uint16_t>(binned, ThetaStarMin, ThetaStarStep); }

inline uint16_t binPsiStar(float psiStar) { return o2::analysis::femto::utils::binLinear<uint16_t>(psiStar, PsiStarMin, PsiStarMax, PsiStarStep); }
inline float unBinPsiStar(uint16_t binned) { return o2::analysis::femto::utils::unBinLinear<uint16_t>(binned, PsiStarMin, PsiStarStep); }

inline uint16_t binVtx(float vtx) { return o2::analysis::femto::utils::binLinear<uint16_t>(vtx, VtxMin, VtxMax, VtxStep); }
inline float unBinVtx(uint16_t binned) { return o2::analysis::femto::utils::unBinLinear<uint16_t>(binned, VtxMin, VtxStep); }

DECLARE_SOA_COLUMN(BinnedThetaStar, binnedThetaStar, uint16_t);
DECLARE_SOA_COLUMN(BinnedPsiStar, binnedPsiStar, uint16_t);
DECLARE_SOA_COLUMN(BinnedVtxX, binnedVtxX, uint16_t);
DECLARE_SOA_COLUMN(BinnedVtxY, binnedVtxY, uint16_t);
DECLARE_SOA_COLUMN(BinnedVtxZ, binnedVtxZ, uint16_t);

DECLARE_SOA_DYNAMIC_COLUMN(ThetaStar, thetaStar, [](uint16_t binned) -> float { return unBinThetaStar(binned); });
DECLARE_SOA_DYNAMIC_COLUMN(PsiStar, psiStar, [](uint16_t binned) -> float { return unBinPsiStar(binned); });
DECLARE_SOA_DYNAMIC_COLUMN(VtxX, vtxX, [](uint16_t binned) -> float { return unBinVtx(binned); });
DECLARE_SOA_DYNAMIC_COLUMN(VtxY, vtxY, [](uint16_t binned) -> float { return unBinVtx(binned); });
DECLARE_SOA_DYNAMIC_COLUMN(VtxZ, vtxZ, [](uint16_t binned) -> float { return unBinVtx(binned); });

DECLARE_SOA_INDEX_COLUMN_FULL(PosDaughter, posDaughter, int32_t, FLiteDaughters, "_PosDaughter"); //! index column for positive daughter
DECLARE_SOA_INDEX_COLUMN_FULL(NegDaughter, negDaughter, int32_t, FLiteDaughters, "_NegDaughter"); //! index column for negative daughter
} // namespace lite
} // namespace femtov0decays

// lambda decay kinematics, joinable row by row with FLambdas
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLambdaDecays_001, "FLAMBDADECAY", 1, //! lambda decay angles, vertex and daughter indices
                                   femtov0decays::ThetaStar,
                                   femtov0decays::PsiStar,
                                   femtov0decays::VtxX,
                                   femtov0decays::VtxY,
                                   femtov0decays::VtxZ,
                                   femtov0decays::PosDaughterId,
                                   femtov0decays::NegDaughterId);
using FLambdaDecays = FLambdaDecays_001;
using StoredFLambdaDecays = StoredFLambdaDecays_001;

// lambda decay kinematics with binned values, joinable row by row with FLiteLambdas
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLiteLambdaDecays_001, "FLITELAMBDADECAY", 1, //! lambda decay angles, vertex and daughter indices, binned
                                   femtov0decays::lite::BinnedThetaStar,
                                   femtov0decays::lite::BinnedPsiStar,
                                   femtov0decays::lite::BinnedVtxX,
                                   femtov0decays::lite::BinnedVtxY,
                                   femtov0decays::lite::BinnedVtxZ,
                                   femtov0decays::lite::PosDaughterId,
                                   femtov0decays::lite::NegDaughterId,
                                   femtov0decays::lite::ThetaStar<femtov0decays::lite::BinnedThetaStar>,
                                   femtov0decays::lite::PsiStar<femtov0decays::lite::BinnedPsiStar>,
                                   femtov0decays::lite::VtxX<femtov0decays::lite::BinnedVtxX>,
                                   femtov0decays::lite::VtxY<femtov0decays::lite::BinnedVtxY>,
                                   femtov0decays::lite::VtxZ<femtov0decays::lite::BinnedVtxZ>);
using FLiteLambdaDecays = FLiteLambdaDecays_001;
using StoredFLiteLambdaDecays = StoredFLiteLambdaDecays_001;

// k0short decay kinematics, joinable row by row with FK0shorts
DECLARE_SOA_TABLE_STAGED_VERSIONED(FK0shortDecays_001, "FK0SHORTDECAY", 1, //! k0short decay angles, vertex and daughter indices
                                   femtov0decays::ThetaStar,
                                   femtov0decays::PsiStar,
                                   femtov0decays::VtxX,
                                   femtov0decays::VtxY,
                                   femtov0decays::VtxZ,
                                   femtov0decays::PosDaughterId,
                                   femtov0decays::NegDaughterId);
using FK0shortDecays = FK0shortDecays_001;
using StoredFK0shortDecays = StoredFK0shortDecays_001;

// k0short decay kinematics with binned values, joinable row by row with FLiteK0shorts
// (data descriptions are limited to 16 characters, hence the shortened name)
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLiteK0shortDecays_001, "FLITEK0SDECAY", 1, //! k0short decay angles, vertex and daughter indices, binned
                                   femtov0decays::lite::BinnedThetaStar,
                                   femtov0decays::lite::BinnedPsiStar,
                                   femtov0decays::lite::BinnedVtxX,
                                   femtov0decays::lite::BinnedVtxY,
                                   femtov0decays::lite::BinnedVtxZ,
                                   femtov0decays::lite::PosDaughterId,
                                   femtov0decays::lite::NegDaughterId,
                                   femtov0decays::lite::ThetaStar<femtov0decays::lite::BinnedThetaStar>,
                                   femtov0decays::lite::PsiStar<femtov0decays::lite::BinnedPsiStar>,
                                   femtov0decays::lite::VtxX<femtov0decays::lite::BinnedVtxX>,
                                   femtov0decays::lite::VtxY<femtov0decays::lite::BinnedVtxY>,
                                   femtov0decays::lite::VtxZ<femtov0decays::lite::BinnedVtxZ>);
using FLiteK0shortDecays = FLiteK0shortDecays_001;
using StoredFLiteK0shortDecays = StoredFLiteK0shortDecays_001;

namespace femtophotons
{
// columns for bit masks
DECLARE_SOA_COLUMN(Mask, mask, o2::analysis::femto::datatypes::PhotonMaskType); //! Bitmask for photon (PCM) selections

// columns for debug information
DECLARE_SOA_COLUMN(CosPa, cosPa, float); //! Cosine of pointing angle of the V0 (conversion) to the primary vertex
DECLARE_SOA_DYNAMIC_COLUMN(Pa, pa,       //! pointing angle
                           [](float cosPa) -> float {
                             return std::acos(cosPa);
                           });
DECLARE_SOA_COLUMN(DcaToPvXY, dcaToPvXY, float);                     //! DCAxy of the photon (V0) to the primary vertex
DECLARE_SOA_COLUMN(DcaToPvZ, dcaToPvZ, float);                       //! DCAz of the photon (V0) to the primary vertex
DECLARE_SOA_COLUMN(Chi2Ndf, chi2Ndf, float);                         //! Chi2 / NDF of the reconstructed conversion vertex (KF)
DECLARE_SOA_COLUMN(V0Radius, v0Radius, float);                       //! Transverse radius of the conversion point
DECLARE_SOA_COLUMN(PosDauTpcNSigmaEl, posDauTpcNSigmaEl, float);     //! TPC electron nSigma of the positive daughter
DECLARE_SOA_COLUMN(NegDauTpcNSigmaEl, negDauTpcNSigmaEl, float);     //! TPC electron nSigma of the negative daughter
DECLARE_SOA_COLUMN(PosDauPt, posDauPt, float);                       //! pT of the positive daughter (at the conversion point)
DECLARE_SOA_COLUMN(NegDauPt, negDauPt, float);                       //! pT of the negative daughter (at the conversion point)
DECLARE_SOA_COLUMN(PosDauTpcInnerParam, posDauTpcInnerParam, float); //! momentum of the positive daughter at the inner wall of the TPC
DECLARE_SOA_COLUMN(NegDauTpcInnerParam, negDauTpcInnerParam, float); //! momentum of the negative daughter at the inner wall of the TPC
DECLARE_SOA_COLUMN(PosDauTpcSignal, posDauTpcSignal, float);         //! TPC dE/dx of the positive daughter
DECLARE_SOA_COLUMN(NegDauTpcSignal, negDauTpcSignal, float);         //! TPC dE/dx of the negative daughter
DECLARE_SOA_COLUMN(DecayVtxX, decayVtxX, float);                     //! x coordinate of conversion point
DECLARE_SOA_COLUMN(DecayVtxY, decayVtxY, float);                     //! y coordinate of conversion point
DECLARE_SOA_COLUMN(DecayVtxZ, decayVtxZ, float);                     //! z coordinate of conversion point
DECLARE_SOA_DYNAMIC_COLUMN(DecayVtx, decayVtx,                       //! distance of conversion point from nominal interaction point
                           [](float vtxX, float vtxY, float vtxZ) -> float {
                             return std::hypot(vtxX, vtxY, vtxZ);
                           });
DECLARE_SOA_COLUMN(Alpha, alpha, float);                                 //! Armenteros-Podolanski alpha
DECLARE_SOA_COLUMN(QtArm, qtArm, float);                                 //! Armenteros-Podolanski qT
DECLARE_SOA_COLUMN(Pca, pca, float);                                     //! distance of closest approach between the two legs
DECLARE_SOA_COLUMN(PosDauTpcCrossedRows, posDauTpcCrossedRows, int16_t); //! TPC crossed rows of the positive daughter (0 without TPC)
DECLARE_SOA_COLUMN(NegDauTpcCrossedRows, negDauTpcCrossedRows, int16_t); //! TPC crossed rows of the negative daughter (0 without TPC)
DECLARE_SOA_COLUMN(PosDauTpcNCls, posDauTpcNCls, int16_t);               //! TPC found clusters of the positive daughter (0 without TPC)
DECLARE_SOA_COLUMN(NegDauTpcNCls, negDauTpcNCls, int16_t);               //! TPC found clusters of the negative daughter (0 without TPC)
DECLARE_SOA_COLUMN(PosDauTpcChi2NCl, posDauTpcChi2NCl, float);           //! TPC chi2/cluster of the positive daughter
DECLARE_SOA_COLUMN(NegDauTpcChi2NCl, negDauTpcChi2NCl, float);           //! TPC chi2/cluster of the negative daughter
DECLARE_SOA_COLUMN(PosDauItsClusterMap, posDauItsClusterMap, uint8_t);   //! ITS cluster map (bit i = hit on layer i) of the positive daughter
DECLARE_SOA_COLUMN(NegDauItsClusterMap, negDauItsClusterMap, uint8_t);   //! ITS cluster map (bit i = hit on layer i) of the negative daughter
DECLARE_SOA_DYNAMIC_COLUMN(PosDauItsNCls, posDauItsNCls,                 //! number of ITS clusters of the positive daughter
                           [](uint8_t itsClusterMap) -> int { return std::popcount(itsClusterMap); });
DECLARE_SOA_DYNAMIC_COLUMN(NegDauItsNCls, negDauItsNCls, //! number of ITS clusters of the negative daughter
                           [](uint8_t itsClusterMap) -> int { return std::popcount(itsClusterMap); });
} // namespace femtophotons

// table for basic PCM photon information (mass is fixed to 0 by construction, not stored)
DECLARE_SOA_TABLE_STAGED_VERSIONED(FPhotons_001, "FPHOTON", 1, //! femto PCM photons
                                   o2::soa::Index<>,
                                   femtobase::stored::FColId,
                                   femtobase::stored::Pt,
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtobase::dynamic::P<femtobase::stored::Pt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::Pt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::Pt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::Pt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>);
using FPhotons = FPhotons_001;
using StoredFPhotons = StoredFPhotons_001;

// table for basic PCM photon information with compressed/binned kinematics
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLitePhotons_001, "FLITEPHOTON", 1,
                                   o2::soa::Index<>,
                                   femtobase::stored::FLiteColId,
                                   femtobase::lite::UnsignedBinnedPt,
                                   femtobase::lite::BinnedEta,
                                   femtobase::lite::BinnedPhi,
                                   femtobase::lite::unsignedpt::Pt<femtobase::lite::UnsignedBinnedPt>,
                                   femtobase::lite::Eta<femtobase::lite::BinnedEta>,
                                   femtobase::lite::Phi<femtobase::lite::BinnedPhi>);
using FLitePhotons = FLitePhotons_001;
using FLitePhoton = FLitePhotons::iterator;
using StoredFLitePhotons = StoredFLitePhotons_001;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FPhotonMasks_001, "FPHOTONMASK", 1, //! photon (PCM) masks
                                   femtophotons::Mask);
using FPhotonMasks = FPhotonMasks_001;
using StoredFPhotonMasks = StoredFPhotonMasks_001;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FPhotonExtras_001, "FPHOTONEXTRA", 1, //! photon (PCM) extra information
                                   femtophotons::CosPa,
                                   femtophotons::DcaToPvXY,
                                   femtophotons::DcaToPvZ,
                                   femtophotons::Chi2Ndf,
                                   femtophotons::V0Radius,
                                   femtophotons::PosDauPt,
                                   femtophotons::NegDauPt,
                                   femtophotons::PosDauTpcInnerParam,
                                   femtophotons::NegDauTpcInnerParam,
                                   femtophotons::PosDauTpcSignal,
                                   femtophotons::NegDauTpcSignal,
                                   femtophotons::PosDauTpcNSigmaEl,
                                   femtophotons::NegDauTpcNSigmaEl,
                                   femtophotons::DecayVtxX,
                                   femtophotons::DecayVtxY,
                                   femtophotons::DecayVtxZ,
                                   femtophotons::Alpha,
                                   femtophotons::QtArm,
                                   femtophotons::Pca,
                                   femtophotons::PosDauTpcCrossedRows,
                                   femtophotons::NegDauTpcCrossedRows,
                                   femtophotons::PosDauTpcNCls,
                                   femtophotons::NegDauTpcNCls,
                                   femtophotons::PosDauTpcChi2NCl,
                                   femtophotons::NegDauTpcChi2NCl,
                                   femtophotons::PosDauItsClusterMap,
                                   femtophotons::NegDauItsClusterMap,
                                   femtophotons::PosDauItsNCls<femtophotons::PosDauItsClusterMap>,
                                   femtophotons::NegDauItsNCls<femtophotons::NegDauItsClusterMap>,
                                   femtophotons::DecayVtx<femtophotons::DecayVtxX, femtophotons::DecayVtxY, femtophotons::DecayVtxZ>,
                                   femtophotons::Pa<femtophotons::CosPa>);
using FPhotonExtras = FPhotonExtras_001;
using StoredFPhotonExtras = StoredFPhotonExtras_001;

namespace femtotwophotonresonances
{
// column for the daughter (photon) bit mask -- no momentum-threshold bit: photon daughters have no
// momentum-dependent PID switch the way charged-track daughters do in femtotwotrackresonances. Both
// legs are plain photons with the same selection requirement, so only the AND of both legs' own
// masks is stored (not one column per leg): requiring a set of bits in the AND is equivalent to
// requiring that same set of bits in both legs individually.
DECLARE_SOA_COLUMN(MaskDau, maskDau, o2::analysis::femto::datatypes::PhotonMaskType); //! Bitmask for the photon daughters (AND of both legs' own masks)

// id columns for the two photon daughters (unordered, no pos/neg distinction)
DECLARE_SOA_INDEX_COLUMN_FULL(Dau1, dau1, int32_t, FPhotons, "_Dau1"); //! index column for first photon daughter
DECLARE_SOA_INDEX_COLUMN_FULL(Dau2, dau2, int32_t, FPhotons, "_Dau2"); //! index column for second photon daughter
} // namespace femtotwophotonresonances

// table for pi0s (-> gamma gamma)
DECLARE_SOA_TABLE_STAGED_VERSIONED(FPi0s_001, "FPI0", 1, //! femto pi0s
                                   o2::soa::Index<>,
                                   femtobase::stored::FColId,
                                   femtobase::stored::Pt,
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtobase::stored::Mass,
                                   femtotwophotonresonances::Dau1Id,
                                   femtotwophotonresonances::Dau2Id,
                                   femtobase::dynamic::P<femtobase::stored::Pt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::Pt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::Pt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::Pt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>);
using FPi0s = FPi0s_001;
DECLARE_SOA_TABLE_STAGED_VERSIONED(FPi0Masks_001, "FPI0MASK", 1, //! mask for pi0s
                                   femtotwophotonresonances::MaskDau);
using FPi0Masks = FPi0Masks_001;

// table for etas (-> gamma gamma)
DECLARE_SOA_TABLE_STAGED_VERSIONED(FEtas_001, "FETA", 1, //! femto etas
                                   o2::soa::Index<>,
                                   femtobase::stored::FColId,
                                   femtobase::stored::Pt,
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtobase::stored::Mass,
                                   femtotwophotonresonances::Dau1Id,
                                   femtotwophotonresonances::Dau2Id,
                                   femtobase::dynamic::P<femtobase::stored::Pt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::Pt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::Pt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::Pt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>);
using FEtas = FEtas_001;
DECLARE_SOA_TABLE_STAGED_VERSIONED(FEtaMasks_001, "FETAMASK", 1, //! mask for etas
                                   femtotwophotonresonances::MaskDau);
using FEtaMasks = FEtaMasks_001;

namespace femtotwotracktwophotonresonances
{
// columns for daughter bit masks, copied onto the candidate at build time -- same pattern as
// femtotwotrackresonances: systematic reselection happens on the candidate itself, not by rejoining
// the daughter tables. The two charged daughters keep their own momentum-threshold PID switch; the
// neutral (pi0/eta) daughter has no such switch and no dedicated mask of its own -- it is a direct
// copy of its FPi0Masks/FEtaMasks maskDau (itself already the AND of its two photon legs).
DECLARE_SOA_COLUMN(MaskPosDau, maskPosDau, o2::analysis::femto::datatypes::TrackMaskType);          //! Bitmask for positive charged-track daughter
DECLARE_SOA_COLUMN(PosDauHasHighMomentum, posDauHasHighMomentum, bool);                             //! switch for pid threshold
DECLARE_SOA_COLUMN(MaskNegDau, maskNegDau, o2::analysis::femto::datatypes::TrackMaskType);          //! Bitmask for negative charged-track daughter
DECLARE_SOA_COLUMN(NegDauHasHighMomentum, negDauHasHighMomentum, bool);                             //! switch for pid threshold
DECLARE_SOA_COLUMN(MaskNeutralDau, maskNeutralDau, o2::analysis::femto::datatypes::PhotonMaskType); //! Bitmask for the two-photon-resonance daughter (copy of its own maskDau)

// id columns for the two charged-track daughters and the two-photon-resonance daughter
DECLARE_SOA_INDEX_COLUMN_FULL(PosDau, posDau, int32_t, FTracks, "_PosDau");           //! index column for the positive charged-track daughter
DECLARE_SOA_INDEX_COLUMN_FULL(NegDau, negDau, int32_t, FTracks, "_NegDau");           //! index column for the negative charged-track daughter
DECLARE_SOA_INDEX_COLUMN_FULL(NeutralDau, neutralDau, int32_t, FPi0s, "_NeutralDau"); //! index column for the two-photon-resonance daughter
} // namespace femtotwotracktwophotonresonances

// table for resonances built from two tracks and a two-photon resonance (e.g. omega(782) -> pi+ pi- pi0)
DECLARE_SOA_TABLE_STAGED_VERSIONED(FOmegaMesons_001, "FOMEMES", 1, //! femto omega mesons
                                   o2::soa::Index<>,
                                   femtobase::stored::FColId,
                                   femtobase::stored::Pt,
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtobase::stored::Mass,
                                   femtotwotracktwophotonresonances::PosDauId,
                                   femtotwotracktwophotonresonances::NegDauId,
                                   femtotwotracktwophotonresonances::NeutralDauId,
                                   femtobase::dynamic::P<femtobase::stored::Pt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::Pt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::Pt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::Pt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>);
using FOmegaMesons = FOmegaMesons_001;
DECLARE_SOA_TABLE_STAGED_VERSIONED(FOmegaMesonMasks_001, "FOMEMESMASK", 1, //! mask for omega mesons
                                   femtotwotracktwophotonresonances::MaskPosDau,
                                   femtotwotracktwophotonresonances::PosDauHasHighMomentum,
                                   femtotwotracktwophotonresonances::MaskNegDau,
                                   femtotwotracktwophotonresonances::NegDauHasHighMomentum,
                                   femtotwotracktwophotonresonances::MaskNeutralDau);
using FOmegaMesonMasks = FOmegaMesonMasks_001;

namespace femtokinks
{
// columns for bit masks
DECLARE_SOA_COLUMN(Mask, mask, o2::analysis::femto::datatypes::KinkMaskType); //! Bitmask for kink selections

// columns for debug information
DECLARE_SOA_COLUMN(KinkAngle, kinkAngle, float);     //! Kink angle between mother and charged daughter at decay vertex
DECLARE_SOA_COLUMN(DcaMothToPV, dcaMothToPV, float); //! DCA of the mother track to the primary vertex
DECLARE_SOA_COLUMN(DcaDaugToPV, dcaDaugToPV, float); //! DCA of the charged daughter track to the primary vertex
DECLARE_SOA_COLUMN(DecayVtxX, decayVtxX, float);     //! x coordinate of decay vertex (relative to PV)
DECLARE_SOA_COLUMN(DecayVtxY, decayVtxY, float);     //! y coordinate of decay vertex (relative to PV)
DECLARE_SOA_COLUMN(DecayVtxZ, decayVtxZ, float);     //! z coordinate of decay vertex (relative to PV)
DECLARE_SOA_COLUMN(TransRadius, transRadius, float); //! Transverse decay radius from PV
DECLARE_SOA_COLUMN(DcaKinkTopo, dcaKinkTopo, float);
DECLARE_SOA_COLUMN(DauTpcNSigmaPr, dauTpcNSigmaPr, float);
DECLARE_SOA_COLUMN(DauTpcNSigmaPi, dauTpcNSigmaPi, float);
DECLARE_SOA_COLUMN(DauTofNSigmaPr, dauTofNSigmaPr, float);
DECLARE_SOA_COLUMN(PtOriginal, ptOriginal, float);

// columns for the TOF time of the full kink decay chain, the time difference for any
// mother -> daughter mass hypothesis follows from them (dynamic column tofDeltaT(massMoth, massDau), ps), 0 for the right
// hypothesis. Charged daughter without TOF signal: tofMinusEvTime = -999 and lengths 0.
DECLARE_SOA_COLUMN(TofMinusEvTime, tofMinusEvTime, float);   //! measured TOF signal of the charged daughter minus event time (ps)
DECLARE_SOA_COLUMN(TofLengthMoth, tofLengthMoth, float);     //! mother flight length PV -> kink vertex (cm)
DECLARE_SOA_COLUMN(TofPMoth, tofPMoth, float);               //! measured mother momentum (GeV/c)
DECLARE_SOA_COLUMN(TofLengthDau, tofLengthDau, float);       //! daughter flight length kink vertex -> TOF (cm)
DECLARE_SOA_COLUMN(TofExpMomDau, tofExpMomDau, float);       //! daughter momentum used for the TOF expected time (GeV/c)
DECLARE_SOA_COLUMN(DauTofEvTimeErr, dauTofEvTimeErr, float); //! event time resolution used for the daughter (ps)
DECLARE_SOA_COLUMN(TofDauDeltaBc, tofDauDeltaBc, int16_t);   //! BC of the daughter's collision minus BC of the kink collision (0: same BC, TOF signal shifted to the kink BC)
DECLARE_SOA_DYNAMIC_COLUMN(TofDeltaT, tofDeltaT,             //! (t_TOF - t_event) - (t_mother + t_daughter) for the given masses (ps), -999 without TOF
                           [](float tofMinusEvTime, float lengthMoth, float pMoth, float lengthDau, float expMomDau, float massMoth, float massDau) -> float {
                             if (lengthDau <= 0.f || pMoth <= 0.f || expMomDau <= 0.f) {
                               return -999.f;
                             }
                             constexpr float C = o2::constants::physics::LightSpeedCm2PS;
                             return tofMinusEvTime - lengthMoth * std::hypot(pMoth, massMoth) / (C * pMoth) - lengthDau * std::hypot(expMomDau, massDau) / (C * expMomDau);
                           });

// columns for sigma plus reconstructed with a PCM photon
DECLARE_SOA_COLUMN(MlScore, mlScore, float); //! BDT score of the candidate
// BDT inputs of the sigmaplusbuilder (sigmaPt and flightDistance follow from the momenta and the decay vertex below)
DECLARE_SOA_COLUMN(FlightDirTilt, flightDirTilt, float);                   //! Tilt of the flight direction needed for a real solution of the missing photon (rad)
DECLARE_SOA_COLUMN(DauDcaXY, dauDcaXY, float);                             //! DCAxy of the charged daughter to the primary vertex (cm)
DECLARE_SOA_COLUMN(DauDcaZ, dauDcaZ, float);                               //! DCAz of the charged daughter to the primary vertex (cm)
DECLARE_SOA_COLUMN(DauItsNCls, dauItsNCls, uint8_t);                       //! Number of ITS clusters of the charged daughter
DECLARE_SOA_COLUMN(DauItsChi2NCl, dauItsChi2NCl, float);                   //! ITS chi2 per cluster of the charged daughter
DECLARE_SOA_COLUMN(KfDevDauPhoton, kfDevDauPhoton, float);                 //! Charged daughter-photon distance in units of its uncertainty (KFParticle)
DECLARE_SOA_COLUMN(KfDcaDauPhoton, kfDcaDauPhoton, float);                 //! Charged daughter-photon distance (KFParticle, cm)
DECLARE_SOA_COLUMN(KfSigmaXYDecVtx, kfSigmaXYDecVtx, float);               //! Transverse uncertainty of the KFParticle decay vertex (cm)
DECLARE_SOA_COLUMN(KfSigmaZDecVtx, kfSigmaZDecVtx, float);                 //! Longitudinal uncertainty of the KFParticle decay vertex (cm)
DECLARE_SOA_COLUMN(PhotonDcaZToPV, photonDcaZToPV, float);                 //! Longitudinal DCA of the photon flight line to the primary vertex (cm)
DECLARE_SOA_COLUMN(PhotonDcaToPV, photonDcaToPV, float);                   //! 3D DCA of the photon flight line to the primary vertex (cm)
DECLARE_SOA_COLUMN(PhotonLegMinDcaXY, photonLegMinDcaXY, float);           //! Smaller |DCAxy| of the two photon legs (cm)
DECLARE_SOA_COLUMN(PhotonLegMinDcaZ, photonLegMinDcaZ, float);             //! Smaller |DCAz| of the two photon legs (cm)
DECLARE_SOA_COLUMN(PhotonMinItsNCls, photonMinItsNCls, uint8_t);           //! Smaller number of ITS clusters of the two photon legs
DECLARE_SOA_COLUMN(AntiSigmaPointingAngle, antiSigmaPointingAngle, float); //! Angle between the unbent proton momentum and the flight direction (rad)
// momentum and mass resolution studies
DECLARE_SOA_COLUMN(PxDau, pxDau, float);                           //! Px of the charged daughter at the decay vertex (GeV/c)
DECLARE_SOA_COLUMN(PyDau, pyDau, float);                           //! Py of the charged daughter at the decay vertex (GeV/c)
DECLARE_SOA_COLUMN(PzDau, pzDau, float);                           //! Pz of the charged daughter at the decay vertex (GeV/c)
DECLARE_SOA_COLUMN(PxPhoton, pxPhoton, float);                     //! Px of the measured (PCM) photon (GeV/c)
DECLARE_SOA_COLUMN(PyPhoton, pyPhoton, float);                     //! Py of the measured (PCM) photon (GeV/c)
DECLARE_SOA_COLUMN(PzPhoton, pzPhoton, float);                     //! Pz of the measured (PCM) photon (GeV/c)
DECLARE_SOA_COLUMN(PxMissPhoton, pxMissPhoton, float);             //! Px of the reconstructed (missing) photon (GeV/c)
DECLARE_SOA_COLUMN(PyMissPhoton, pyMissPhoton, float);             //! Py of the reconstructed (missing) photon (GeV/c)
DECLARE_SOA_COLUMN(PzMissPhoton, pzMissPhoton, float);             //! Pz of the reconstructed (missing) photon (GeV/c)
DECLARE_SOA_COLUMN(PvX, pvX, float);                               //! Primary vertex used by the builder (x direction, cm)
DECLARE_SOA_COLUMN(PvY, pvY, float);                               //! Primary vertex used by the builder (y direction, cm)
DECLARE_SOA_COLUMN(PhotonConvX, photonConvX, float);               //! Photon conversion point (x direction, relative to PV, cm)
DECLARE_SOA_COLUMN(PhotonConvY, photonConvY, float);               //! Photon conversion point (y direction, relative to PV, cm)
DECLARE_SOA_COLUMN(PhotonConvZ, photonConvZ, float);               //! Photon conversion point (z direction, relative to PV, cm)
DECLARE_SOA_COLUMN(FlightDirTheta, flightDirTheta, float);         //! Polar angle of the used flight direction (rad)
DECLARE_SOA_COLUMN(FlightDirPhi, flightDirPhi, float);             //! Azimuth of the used flight direction (rad)
DECLARE_SOA_COLUMN(FlightDirCorrAngle, flightDirCorrAngle, float); //! Angle between the corrected and the used flight direction (rad)
DECLARE_SOA_COLUMN(MassCorr, massCorr, float);                     //! Mass with the corrected flight direction (GeV/c^2, -999 if not computed)
DECLARE_SOA_DYNAMIC_COLUMN(PtUncorr, ptUncorr,                     //! pT from the daughter momenta (uncorrected; BDT input sigmaPt)
                           [](float pxDau, float pyDau, float pxPhoton, float pyPhoton, float pxMissPhoton, float pyMissPhoton) -> float {
                             return std::hypot(pxDau + pxPhoton + pxMissPhoton, pyDau + pyPhoton + pyMissPhoton);
                           });
DECLARE_SOA_DYNAMIC_COLUMN(FlightDistance, flightDistance, //! 3D distance from the PV to the decay vertex (BDT input flightDistance, cm)
                           [](float decayVtxX, float decayVtxY, float decayVtxZ) -> float {
                             return std::sqrt(decayVtxX * decayVtxX + decayVtxY * decayVtxY + decayVtxZ * decayVtxZ);
                           });

// id column for charged daughter track
DECLARE_SOA_INDEX_COLUMN_FULL(ChaDau, chaDau, int32_t, FTracks, "_ChaDau"); //!

namespace lite
{
// Sigma (using a shared window covering both Sigma- 1.19745 and Sigma+ 1.18937) with roughly +-100 MeV
constexpr float SigmaMassMin = 1.0f;
constexpr float SigmaMassMax = 1.5f;
constexpr float SigmaMassStep = (SigmaMassMax - SigmaMassMin) / 65536.f;

inline uint16_t binSigmaMass(float mass) { return o2::analysis::femto::utils::binLinear<uint16_t>(mass, SigmaMassMin, SigmaMassMax, SigmaMassStep); }
inline float unBinSigmaMass(uint16_t binned) { return o2::analysis::femto::utils::unBinLinear<uint16_t>(binned, SigmaMassMin, SigmaMassStep); }

DECLARE_SOA_COLUMN(BinnedSigmaMass, binnedSigmaMass, uint16_t);

DECLARE_SOA_DYNAMIC_COLUMN(SigmaMass, sigmaMass,
                           [](uint16_t binnedSigmaMass) -> float {
                             return unBinSigmaMass(binnedSigmaMass);
                           });

// index for lite track table
DECLARE_SOA_INDEX_COLUMN_FULL(ChaDau, chaDau, int32_t, FLiteTracks, "_ChaDau"); //! charged daughter index, into FLiteTracks
} // namespace lite

} // namespace femtokinks

// table for basic sigma information
DECLARE_SOA_TABLE_STAGED_VERSIONED(FSigmas_001, "FSIGMA", 1,
                                   o2::soa::Index<>,
                                   femtobase::stored::FColId,
                                   femtobase::stored::SignedPt, // use sign to differentiate between sigma minus (-1) and anti sigma minus (+1)
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtobase::stored::Mass,
                                   femtokinks::ChaDauId,
                                   femtobase::dynamic::Sign<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::Pt<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::P<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>);

// table for basic sigma information
DECLARE_SOA_TABLE_STAGED_VERSIONED(FSigmas_002, "FSIGMA", 2,
                                   o2::soa::Index<>,
                                   femtobase::stored::FColId,
                                   femtobase::stored::SignedPt, // use sign to differentiate between sigma minus (-1) and anti sigma minus (+1)
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtobase::stored::Mass,
                                   femtokinks::ChaDauId,
                                   femtobase::dynamic::Sign<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::Pt<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::P<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>);
// version 3: daughters are reached through the decay table (decay angles, vertex and FDaughters rows), not the track table
DECLARE_SOA_TABLE_STAGED_VERSIONED(FSigmas_003, "FSIGMA", 3,
                                   o2::soa::Index<>,
                                   femtobase::stored::FColId,
                                   femtobase::stored::SignedPt, // use sign to differentiate between sigma minus (-1) and anti sigma minus (+1)
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtobase::stored::Mass,
                                   femtobase::dynamic::Sign<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::Pt<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::P<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>);
using FSigmas = FSigmas_003;
using FSigma = FSigmas::iterator;
using StoredFSigmas = StoredFSigmas_003;

// table for basic sigma information, compressed/binned kinematics
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLiteSigmas_001, "FLITESIGMA", 1,
                                   o2::soa::Index<>,
                                   femtobase::stored::FLiteColId,
                                   femtobase::lite::SignedBinnedPt,
                                   femtobase::lite::BinnedEta,
                                   femtobase::lite::BinnedPhi,
                                   femtokinks::lite::BinnedSigmaMass,
                                   femtokinks::lite::ChaDauId,
                                   femtobase::lite::Sign<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::SignedPt<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::signedpt::Pt<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::Eta<femtobase::lite::BinnedEta>,
                                   femtobase::lite::Phi<femtobase::lite::BinnedPhi>,
                                   femtokinks::lite::SigmaMass<femtokinks::lite::BinnedSigmaMass>);
// version 2: daughters are reached through the decay table (decay angles, vertex and FDaughters rows), not the track table
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLiteSigmas_002, "FLITESIGMA", 2,
                                   o2::soa::Index<>,
                                   femtobase::stored::FLiteColId,
                                   femtobase::lite::SignedBinnedPt,
                                   femtobase::lite::BinnedEta,
                                   femtobase::lite::BinnedPhi,
                                   femtokinks::lite::BinnedSigmaMass,
                                   femtobase::lite::Sign<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::SignedPt<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::signedpt::Pt<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::Eta<femtobase::lite::BinnedEta>,
                                   femtobase::lite::Phi<femtobase::lite::BinnedPhi>,
                                   femtokinks::lite::SigmaMass<femtokinks::lite::BinnedSigmaMass>);
using FLiteSigmas = FLiteSigmas_002;
using FLiteSigma = FLiteSigmas::iterator;
using StoredFLiteSigmas = StoredFLiteSigmas_002;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FSigmaMasks_001, "FSIGMAMASKS", 1,
                                   femtokinks::Mask);
using FSigmaMasks = FSigmaMasks_001;
using FSigmamask = FSigmaMasks::iterator;
using StoredFSigmaMasks = StoredFSigmaMasks_001;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FSigmaExtras_001, "FSIGMAEXTRAS", 1,
                                   femtokinks::KinkAngle,
                                   femtokinks::DcaDaugToPV,
                                   femtokinks::DcaMothToPV,
                                   femtokinks::DecayVtxX,
                                   femtokinks::DecayVtxY,
                                   femtokinks::DecayVtxZ,
                                   femtokinks::TransRadius);

using FSigmaExtras = FSigmaExtras_001;
using StoredFSigmaExtras = StoredFSigmaExtras_001;

// TOF time of the full decay chain for sigma minus kinks
DECLARE_SOA_TABLE_STAGED_VERSIONED(FSigmaTofPids_001, "FSIGMATOFPID", 1,
                                   femtokinks::TofMinusEvTime,
                                   femtokinks::TofLengthMoth,
                                   femtokinks::TofPMoth,
                                   femtokinks::TofLengthDau,
                                   femtokinks::TofExpMomDau,
                                   femtokinks::DauTofEvTimeErr,
                                   femtokinks::TofDauDeltaBc,
                                   femtokinks::TofDeltaT<femtokinks::TofMinusEvTime, femtokinks::TofLengthMoth, femtokinks::TofPMoth, femtokinks::TofLengthDau, femtokinks::TofExpMomDau>);
using FSigmaTofPids = FSigmaTofPids_001;
using StoredFSigmaTofPids = StoredFSigmaTofPids_001;

// table for basic sigma plus information
DECLARE_SOA_TABLE_STAGED_VERSIONED(FSigmaPlus_001, "FSIGMAPLUS", 1,
                                   o2::soa::Index<>,
                                   femtobase::stored::FColId,
                                   femtobase::stored::SignedPt, // use sign to differentiate between sigma minus (-1) and anti sigma minus (+1)
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtobase::stored::Mass,
                                   femtokinks::ChaDauId,
                                   femtobase::dynamic::Sign<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::Pt<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::P<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>);
// version 2: daughters are reached through the decay table (decay angles, vertex and FDaughters rows), not the track table
DECLARE_SOA_TABLE_STAGED_VERSIONED(FSigmaPlus_002, "FSIGMAPLUS", 2,
                                   o2::soa::Index<>,
                                   femtobase::stored::FColId,
                                   femtobase::stored::SignedPt, // use sign to differentiate between sigma minus (-1) and anti sigma minus (+1)
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtobase::stored::Mass,
                                   femtobase::dynamic::Sign<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::Pt<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::P<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>);
using FSigmaPlus = FSigmaPlus_002;
using FSigmaPlusRow = FSigmaPlus::iterator;
using StoredFSigmaPlus = StoredFSigmaPlus_002;

// table for basic sigma plus information, compressed/binned kinematics
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLiteSigmaPlus_001, "FLITESIGMAPLUS", 1,
                                   o2::soa::Index<>,
                                   femtobase::stored::FLiteColId,
                                   femtobase::lite::SignedBinnedPt,
                                   femtobase::lite::BinnedEta,
                                   femtobase::lite::BinnedPhi,
                                   femtokinks::lite::BinnedSigmaMass,
                                   femtokinks::lite::ChaDauId,
                                   femtobase::lite::Sign<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::SignedPt<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::signedpt::Pt<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::Eta<femtobase::lite::BinnedEta>,
                                   femtobase::lite::Phi<femtobase::lite::BinnedPhi>,
                                   femtokinks::lite::SigmaMass<femtokinks::lite::BinnedSigmaMass>);
// version 2: daughters are reached through the decay table (decay angles, vertex and FDaughters rows), not the track table
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLiteSigmaPlus_002, "FLITESIGMAPLUS", 2,
                                   o2::soa::Index<>,
                                   femtobase::stored::FLiteColId,
                                   femtobase::lite::SignedBinnedPt,
                                   femtobase::lite::BinnedEta,
                                   femtobase::lite::BinnedPhi,
                                   femtokinks::lite::BinnedSigmaMass,
                                   femtobase::lite::Sign<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::SignedPt<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::signedpt::Pt<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::Eta<femtobase::lite::BinnedEta>,
                                   femtobase::lite::Phi<femtobase::lite::BinnedPhi>,
                                   femtokinks::lite::SigmaMass<femtokinks::lite::BinnedSigmaMass>);
using FLiteSigmaPlus = FLiteSigmaPlus_002;
using FLiteSigmaPlusRow = FLiteSigmaPlus::iterator;
using StoredFLiteSigmaPlus = StoredFLiteSigmaPlus_002;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FSigmaPlusMasks_001, "FSIGMAPLUSMASKS", 1,
                                   femtokinks::Mask);
using FSigmaPlusMasks = FSigmaPlusMasks_001;
using StoredFSigmaPlusMasks = StoredFSigmaPlusMasks_001;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FSigmaPlusExtras_001, "FSIGMAPLUSEXTRAS", 1,
                                   femtokinks::KinkAngle,
                                   femtokinks::DcaDaugToPV,
                                   femtokinks::DcaMothToPV,
                                   femtokinks::DecayVtxX,
                                   femtokinks::DecayVtxY,
                                   femtokinks::DecayVtxZ,
                                   femtokinks::TransRadius);

DECLARE_SOA_TABLE_STAGED_VERSIONED(FSigmaPlusExtras_002, "FSIGMAPLUSEXTRAS", 2,
                                   femtokinks::KinkAngle,
                                   femtokinks::DcaDaugToPV,
                                   femtokinks::DcaMothToPV,
                                   femtokinks::DecayVtxX,
                                   femtokinks::DecayVtxY,
                                   femtokinks::DecayVtxZ,
                                   femtokinks::TransRadius,
                                   femtokinks::DcaKinkTopo,
                                   femtokinks::DauTpcNSigmaPr,
                                   femtokinks::DauTpcNSigmaPi,
                                   femtokinks::DauTofNSigmaPr,
                                   femtokinks::PtOriginal,
                                   femtotracks::ItsClusterSizes);

using FSigmaPlusExtras = FSigmaPlusExtras_002;
using StoredFSigmaPlusExtras = StoredFSigmaPlusExtras_002;

// TOF time of the full decay chain for sigma plus kinks
DECLARE_SOA_TABLE_STAGED_VERSIONED(FSigmaPlusTofPids_001, "FSIGPLUSTOFPID", 1,
                                   femtokinks::TofMinusEvTime,
                                   femtokinks::TofLengthMoth,
                                   femtokinks::TofPMoth,
                                   femtokinks::TofLengthDau,
                                   femtokinks::TofExpMomDau,
                                   femtokinks::DauTofEvTimeErr,
                                   femtokinks::TofDauDeltaBc,
                                   femtokinks::TofDeltaT<femtokinks::TofMinusEvTime, femtokinks::TofLengthMoth, femtokinks::TofPMoth, femtokinks::TofLengthDau, femtokinks::TofExpMomDau>);
using FSigmaPlusTofPids = FSigmaPlusTofPids_001;
using StoredFSigmaPlusTofPids = StoredFSigmaPlusTofPids_001;

// two-body decay kinematics of charged Sigma kinks (Sigma- -> pi- n, Sigma+ -> p pi0), see PWGCF/Femto/Core/decayKinematics.h
// The Sigma kinematics (pt recalculated with the decay kinematics, phi rotated to the primary vertex) together with the rest
// frame angles of the charged daughter determine the charged daughter momentum at the kink vertex: the recalculated pt
// fixes the invariant mass of charged and neutral daughter to the PDG Sigma mass, which has to be used for the reconstruction
// (not the stored mass, which is computed with the original momentum).
// The kink vertex is stored relative to the primary vertex, as for V0s (see femtov0decays)
namespace femtokinkdecays
{
DECLARE_SOA_COLUMN(ThetaStar, thetaStar, float);                                              //! polar angle of the charged daughter in the Sigma rest frame
DECLARE_SOA_COLUMN(PsiStar, psiStar, float);                                                  //! azimuthal angle of the charged daughter in the Sigma rest frame
DECLARE_SOA_INDEX_COLUMN_FULL(ChaDaughter, chaDaughter, int32_t, FDaughters, "_ChaDaughter"); //! index column for the charged daughter
// for sigma plus reconstructed with a PCM photon the stored momentum (flight-direction corrected) is not the sum of the
// daughter momenta, so the reconstruction needs the invariant mass of the proton and (Sigma - proton) with the pi0 mass
DECLARE_SOA_COLUMN(DecayMass, decayMass, float); //! invariant mass the decay angles are defined with

namespace lite
{
DECLARE_SOA_COLUMN(BinnedDecayMass, binnedDecayMass, uint16_t);
DECLARE_SOA_DYNAMIC_COLUMN(DecayMass, decayMass, [](uint16_t binned) -> float { return femtokinks::lite::unBinSigmaMass(binned); });
DECLARE_SOA_COLUMN(BinnedThetaStar, binnedThetaStar, uint16_t);
DECLARE_SOA_COLUMN(BinnedPsiStar, binnedPsiStar, uint16_t);
DECLARE_SOA_DYNAMIC_COLUMN(ThetaStar, thetaStar, [](uint16_t binned) -> float { return femtov0decays::lite::unBinThetaStar(binned); });
DECLARE_SOA_DYNAMIC_COLUMN(PsiStar, psiStar, [](uint16_t binned) -> float { return femtov0decays::lite::unBinPsiStar(binned); });
DECLARE_SOA_INDEX_COLUMN_FULL(ChaDaughter, chaDaughter, int32_t, FLiteDaughters, "_ChaDaughter"); //! index column for the charged daughter
} // namespace lite
} // namespace femtokinkdecays

// sigma decay kinematics, joinable row by row with FSigmas
DECLARE_SOA_TABLE_STAGED_VERSIONED(FSigmaDecays_001, "FSIGMADECAY", 1, //! sigma decay angles, kink vertex and charged daughter index
                                   femtokinkdecays::ThetaStar,
                                   femtokinkdecays::PsiStar,
                                   femtov0decays::VtxX,
                                   femtov0decays::VtxY,
                                   femtov0decays::VtxZ,
                                   femtokinkdecays::ChaDaughterId);
using FSigmaDecays = FSigmaDecays_001;
using StoredFSigmaDecays = StoredFSigmaDecays_001;

// sigma decay kinematics with binned values, joinable row by row with FLiteSigmas
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLiteSigmaDecays_001, "FLITESIGMADECAY", 1, //! sigma decay angles, kink vertex and charged daughter index, binned
                                   femtokinkdecays::lite::BinnedThetaStar,
                                   femtokinkdecays::lite::BinnedPsiStar,
                                   femtov0decays::lite::BinnedVtxX,
                                   femtov0decays::lite::BinnedVtxY,
                                   femtov0decays::lite::BinnedVtxZ,
                                   femtokinkdecays::lite::ChaDaughterId,
                                   femtokinkdecays::lite::ThetaStar<femtokinkdecays::lite::BinnedThetaStar>,
                                   femtokinkdecays::lite::PsiStar<femtokinkdecays::lite::BinnedPsiStar>,
                                   femtov0decays::lite::VtxX<femtov0decays::lite::BinnedVtxX>,
                                   femtov0decays::lite::VtxY<femtov0decays::lite::BinnedVtxY>,
                                   femtov0decays::lite::VtxZ<femtov0decays::lite::BinnedVtxZ>);
using FLiteSigmaDecays = FLiteSigmaDecays_001;
using StoredFLiteSigmaDecays = StoredFLiteSigmaDecays_001;

// sigma plus decay kinematics, joinable row by row with FSigmaPlus
DECLARE_SOA_TABLE_STAGED_VERSIONED(FSigmaPlusDecays_001, "FSIGMAPLUSDECAY", 1, //! sigma plus decay angles, kink vertex and charged daughter index
                                   femtokinkdecays::ThetaStar,
                                   femtokinkdecays::PsiStar,
                                   femtov0decays::VtxX,
                                   femtov0decays::VtxY,
                                   femtov0decays::VtxZ,
                                   femtokinkdecays::ChaDaughterId);
using FSigmaPlusDecays = FSigmaPlusDecays_001;
using StoredFSigmaPlusDecays = StoredFSigmaPlusDecays_001;

// sigma plus decay kinematics with binned values, joinable row by row with FLiteSigmaPlus
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLiteSigmaPlusDecays_001, "FLITESIGPDECAY", 1, //! sigma plus decay angles, kink vertex and charged daughter index, binned
                                   femtokinkdecays::lite::BinnedThetaStar,
                                   femtokinkdecays::lite::BinnedPsiStar,
                                   femtov0decays::lite::BinnedVtxX,
                                   femtov0decays::lite::BinnedVtxY,
                                   femtov0decays::lite::BinnedVtxZ,
                                   femtokinkdecays::lite::ChaDaughterId,
                                   femtokinkdecays::lite::ThetaStar<femtokinkdecays::lite::BinnedThetaStar>,
                                   femtokinkdecays::lite::PsiStar<femtokinkdecays::lite::BinnedPsiStar>,
                                   femtov0decays::lite::VtxX<femtov0decays::lite::BinnedVtxX>,
                                   femtov0decays::lite::VtxY<femtov0decays::lite::BinnedVtxY>,
                                   femtov0decays::lite::VtxZ<femtov0decays::lite::BinnedVtxZ>);
using FLiteSigmaPlusDecays = FLiteSigmaPlusDecays_001;
using StoredFLiteSigmaPlusDecays = StoredFLiteSigmaPlusDecays_001;

// sigma plus (PCM) decay kinematics, joinable row by row with FSigmaPlusPcm
DECLARE_SOA_TABLE_STAGED_VERSIONED(FSigmaPlusPcmDecays_001, "FSIGPCMDECAY", 1, //! sigma plus (PCM) decay angles, decay mass, decay vertex and proton index
                                   femtokinkdecays::ThetaStar,
                                   femtokinkdecays::PsiStar,
                                   femtokinkdecays::DecayMass,
                                   femtov0decays::VtxX,
                                   femtov0decays::VtxY,
                                   femtov0decays::VtxZ,
                                   femtokinkdecays::ChaDaughterId);
using FSigmaPlusPcmDecays = FSigmaPlusPcmDecays_001;
using StoredFSigmaPlusPcmDecays = StoredFSigmaPlusPcmDecays_001;

// sigma plus (PCM) decay kinematics with binned values, joinable row by row with FLiteSigmaPlusPcm
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLiteSigmaPlusPcmDecays_001, "FLITESIGPCMDECAY", 1, //! sigma plus (PCM) decay angles, decay mass, decay vertex and proton index, binned
                                   femtokinkdecays::lite::BinnedThetaStar,
                                   femtokinkdecays::lite::BinnedPsiStar,
                                   femtokinkdecays::lite::BinnedDecayMass,
                                   femtov0decays::lite::BinnedVtxX,
                                   femtov0decays::lite::BinnedVtxY,
                                   femtov0decays::lite::BinnedVtxZ,
                                   femtokinkdecays::lite::ChaDaughterId,
                                   femtokinkdecays::lite::ThetaStar<femtokinkdecays::lite::BinnedThetaStar>,
                                   femtokinkdecays::lite::PsiStar<femtokinkdecays::lite::BinnedPsiStar>,
                                   femtokinkdecays::lite::DecayMass<femtokinkdecays::lite::BinnedDecayMass>,
                                   femtov0decays::lite::VtxX<femtov0decays::lite::BinnedVtxX>,
                                   femtov0decays::lite::VtxY<femtov0decays::lite::BinnedVtxY>,
                                   femtov0decays::lite::VtxZ<femtov0decays::lite::BinnedVtxZ>);
using FLiteSigmaPlusPcmDecays = FLiteSigmaPlusPcmDecays_001;
using StoredFLiteSigmaPlusPcmDecays = StoredFLiteSigmaPlusPcmDecays_001;

// table for basic sigma plus information, sigma plus reconstructed with a PCM photon
DECLARE_SOA_TABLE_STAGED_VERSIONED(FSigmaPlusPcm_001, "FSIGMAPLUSPCM", 1,
                                   o2::soa::Index<>,
                                   femtobase::stored::FColId,
                                   femtobase::stored::SignedPt, // use sign to differentiate between sigma plus (+1) and anti sigma plus (-1)
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtobase::stored::Mass,
                                   femtokinks::ChaDauId,
                                   femtobase::dynamic::Sign<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::Pt<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::P<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>);
// version 2: daughters are reached through the decay table (decay angles, vertex and FDaughters rows), not the track table
DECLARE_SOA_TABLE_STAGED_VERSIONED(FSigmaPlusPcm_002, "FSIGMAPLUSPCM", 2,
                                   o2::soa::Index<>,
                                   femtobase::stored::FColId,
                                   femtobase::stored::SignedPt, // use sign to differentiate between sigma plus (+1) and anti sigma plus (-1)
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtobase::stored::Mass,
                                   femtobase::dynamic::Sign<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::Pt<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::P<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>);
using FSigmaPlusPcm = FSigmaPlusPcm_002;
using FSigmaPlusPcmRow = FSigmaPlusPcm::iterator;
using StoredFSigmaPlusPcm = StoredFSigmaPlusPcm_002;

// table for basic sigma plus information, sigma plus reconstructed with a PCM photon, compressed/binned kinematics
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLiteSigmaPlusPcm_001, "FLITESIGMAPCM", 1,
                                   o2::soa::Index<>,
                                   femtobase::stored::FLiteColId,
                                   femtobase::lite::SignedBinnedPt,
                                   femtobase::lite::BinnedEta,
                                   femtobase::lite::BinnedPhi,
                                   femtokinks::lite::BinnedSigmaMass,
                                   femtokinks::lite::ChaDauId,
                                   femtobase::lite::Sign<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::SignedPt<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::signedpt::Pt<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::Eta<femtobase::lite::BinnedEta>,
                                   femtobase::lite::Phi<femtobase::lite::BinnedPhi>,
                                   femtokinks::lite::SigmaMass<femtokinks::lite::BinnedSigmaMass>);
// version 2: daughters are reached through the decay table (decay angles, vertex and FDaughters rows), not the track table
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLiteSigmaPlusPcm_002, "FLITESIGMAPCM", 2,
                                   o2::soa::Index<>,
                                   femtobase::stored::FLiteColId,
                                   femtobase::lite::SignedBinnedPt,
                                   femtobase::lite::BinnedEta,
                                   femtobase::lite::BinnedPhi,
                                   femtokinks::lite::BinnedSigmaMass,
                                   femtobase::lite::Sign<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::SignedPt<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::signedpt::Pt<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::Eta<femtobase::lite::BinnedEta>,
                                   femtobase::lite::Phi<femtobase::lite::BinnedPhi>,
                                   femtokinks::lite::SigmaMass<femtokinks::lite::BinnedSigmaMass>);
using FLiteSigmaPlusPcm = FLiteSigmaPlusPcm_002;
using FLiteSigmaPlusPcmRow = FLiteSigmaPlusPcm::iterator;
using StoredFLiteSigmaPlusPcm = StoredFLiteSigmaPlusPcm_002;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FSigmaPlusPcmMasks_001, "FSIGMAPCMMASKS", 1,
                                   femtokinks::Mask);
using FSigmaPlusPcmMasks = FSigmaPlusPcmMasks_001;
using StoredFSigmaPlusPcmMasks = StoredFSigmaPlusPcmMasks_001;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FSigmaPlusPcmMlScores_001, "FSIGMAPCMML", 1,
                                   femtokinks::MlScore);
using FSigmaPlusPcmMlScores = FSigmaPlusPcmMlScores_001;
using StoredFSigmaPlusPcmMlScores = StoredFSigmaPlusPcmMlScores_001;

// BDT inputs of the sigmaplusbuilder and the variables for momentum and mass resolution studies
DECLARE_SOA_TABLE_STAGED_VERSIONED(FSigmaPlusPcmExtras_001, "FSIGMAPCMEXTRA", 1,
                                   femtokinks::FlightDirTilt,
                                   femtokinks::DcaMothToPV,
                                   femtokinks::DauDcaXY,
                                   femtokinks::DauDcaZ,
                                   femtokinks::DauTpcNSigmaPr,
                                   femtokinks::DauTofNSigmaPr,
                                   femtokinks::DauItsNCls,
                                   femtokinks::DauItsChi2NCl,
                                   femtokinks::KfDevDauPhoton,
                                   femtokinks::KfDcaDauPhoton,
                                   femtokinks::KfSigmaXYDecVtx,
                                   femtokinks::KfSigmaZDecVtx,
                                   femtokinks::PhotonDcaZToPV,
                                   femtokinks::PhotonDcaToPV,
                                   femtokinks::PhotonLegMinDcaXY,
                                   femtokinks::PhotonLegMinDcaZ,
                                   femtokinks::PhotonMinItsNCls,
                                   femtokinks::AntiSigmaPointingAngle,
                                   femtokinks::PxDau,
                                   femtokinks::PyDau,
                                   femtokinks::PzDau,
                                   femtokinks::PxPhoton,
                                   femtokinks::PyPhoton,
                                   femtokinks::PzPhoton,
                                   femtokinks::PxMissPhoton,
                                   femtokinks::PyMissPhoton,
                                   femtokinks::PzMissPhoton,
                                   femtokinks::DecayVtxX,
                                   femtokinks::DecayVtxY,
                                   femtokinks::DecayVtxZ,
                                   femtokinks::PvX,
                                   femtokinks::PvY,
                                   femtokinks::PhotonConvX,
                                   femtokinks::PhotonConvY,
                                   femtokinks::PhotonConvZ,
                                   femtokinks::FlightDirTheta,
                                   femtokinks::FlightDirPhi,
                                   femtokinks::FlightDirCorrAngle,
                                   femtokinks::MassCorr,
                                   femtokinks::PtUncorr<femtokinks::PxDau, femtokinks::PyDau, femtokinks::PxPhoton, femtokinks::PyPhoton, femtokinks::PxMissPhoton, femtokinks::PyMissPhoton>,
                                   femtokinks::FlightDistance<femtokinks::DecayVtxX, femtokinks::DecayVtxY, femtokinks::DecayVtxZ>);
using FSigmaPlusPcmExtras = FSigmaPlusPcmExtras_001;
using StoredFSigmaPlusPcmExtras = StoredFSigmaPlusPcmExtras_001;

namespace femtosigma0s
{
// columns for daughter bit masks, copied at build time
DECLARE_SOA_COLUMN(MaskLambda, maskLambda, o2::analysis::femto::datatypes::V0MaskType);     //! Bitmask of the Lambda daughter
DECLARE_SOA_COLUMN(MaskPhoton, maskPhoton, o2::analysis::femto::datatypes::PhotonMaskType); //! Bitmask of the photon daughter

// columns for QA on dau info
DECLARE_SOA_COLUMN(LambdaMass, lambdaMass, float);               //! Invariant mass of the Lambda daughter
DECLARE_SOA_COLUMN(LambdaPt, lambdaPt, float);                   //! pT of the Lambda daughter
DECLARE_SOA_COLUMN(LambdaCosPa, lambdaCosPa, float);             //! Cosine of the pointing angle of the Lambda daughter
DECLARE_SOA_COLUMN(LambdaDauDca, lambdaDauDca, float);           //! DCA between the Lambda daughter tracks at the decay vertex
DECLARE_SOA_COLUMN(LambdaTransRadius, lambdaTransRadius, float); //! Transverse radius of the Lambda decay vertex
DECLARE_SOA_COLUMN(PhotonPt, photonPt, float);                   //! pT of the photon daughter
DECLARE_SOA_COLUMN(PhotonCosPa, photonCosPa, float);             //! Cosine of the pointing angle of the photon daughter
DECLARE_SOA_COLUMN(PhotonTransRadius, photonTransRadius, float); //! Transverse radius of the photon conversion point
DECLARE_SOA_COLUMN(PhotonChi2Ndf, photonChi2Ndf, float);         //! Chi2 / NDF of the photon conversion vertex
DECLARE_SOA_COLUMN(OpeningAngle, openingAngle, float);           //! 3D opening angle between Lambda and photon
DECLARE_SOA_DYNAMIC_COLUMN(LambdaPa, lambdaPa,                   //! pointing angle of the Lambda daughter
                           [](float cosPa) -> float {
                             return std::acos(cosPa);
                           });
DECLARE_SOA_DYNAMIC_COLUMN(PhotonPa, photonPa, //! pointing angle of the photon daughter
                           [](float cosPa) -> float {
                             return std::acos(cosPa);
                           });

// id columns for the Lambda and photon daughters
// the Sigma0 decays electromagnetically, i.e. at the primary vertex: everything about its daughters (the Lambda
// daughters for close pair rejection, ...) is reached through the Lambda (FLambdas + FLambdaDecays) and photon rows
DECLARE_SOA_INDEX_COLUMN_FULL(Lambda, lambda, int32_t, FLambdas, "_Lambda"); //! index column for the Lambda daughter
DECLARE_SOA_INDEX_COLUMN_FULL(Photon, photon, int32_t, FPhotons, "_Photon"); //! index column for the photon daughter

namespace lite
{
// Sigma0: PDG mass 1.192642 GeV, roughly +-100 MeV window
constexpr float Sigma0MassMin = 1.1f;
constexpr float Sigma0MassMax = 1.3f;
constexpr float Sigma0MassStep = (Sigma0MassMax - Sigma0MassMin) / 65536.f;

inline uint16_t binSigma0Mass(float mass) { return o2::analysis::femto::utils::binLinear<uint16_t>(mass, Sigma0MassMin, Sigma0MassMax, Sigma0MassStep); }
inline float unBinSigma0Mass(uint16_t binned) { return o2::analysis::femto::utils::unBinLinear<uint16_t>(binned, Sigma0MassMin, Sigma0MassStep); }

DECLARE_SOA_COLUMN(BinnedSigma0Mass, binnedSigma0Mass, uint16_t);

DECLARE_SOA_DYNAMIC_COLUMN(Sigma0Mass, sigma0Mass,
                           [](uint16_t binnedSigma0Mass) -> float {
                             return unBinSigma0Mass(binnedSigma0Mass);
                           });

// index for lite lambda and photon tables
DECLARE_SOA_INDEX_COLUMN_FULL(Lambda, lambda, int32_t, FLiteLambdas, "_Lambda"); //! Lambda daughter index, into FLiteLambdas
DECLARE_SOA_INDEX_COLUMN_FULL(Photon, photon, int32_t, FLitePhotons, "_Photon"); //! photon daughter index, into FLitePhotons
} // namespace lite
} // namespace femtosigma0s

// table for basic sigma0 information
DECLARE_SOA_TABLE_STAGED_VERSIONED(FSigma0s_001, "FSIGMA0", 1, //! femto sigma0s
                                   o2::soa::Index<>,
                                   femtobase::stored::FColId,
                                   femtobase::stored::SignedPt, // use sign to differentiate between sigma0 (+1) and anti sigma0 (-1)
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtobase::stored::Mass,
                                   femtosigma0s::LambdaId,
                                   femtosigma0s::PhotonId,
                                   femtobase::dynamic::Sign<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::Pt<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::P<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>);
using FSigma0s = FSigma0s_001;
using FSigma0 = FSigma0s::iterator;
using StoredFSigma0s = StoredFSigma0s_001;

// table for basic sigma0 information, compressed/binned kinematics
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLiteSigma0s_001, "FLITESIGMA0", 1, //! femto sigma0s, binned kinematics
                                   o2::soa::Index<>,
                                   femtobase::stored::FLiteColId,
                                   femtobase::lite::SignedBinnedPt,
                                   femtobase::lite::BinnedEta,
                                   femtobase::lite::BinnedPhi,
                                   femtosigma0s::lite::BinnedSigma0Mass,
                                   femtosigma0s::lite::LambdaId,
                                   femtosigma0s::lite::PhotonId,
                                   femtobase::lite::Sign<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::SignedPt<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::signedpt::Pt<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::Eta<femtobase::lite::BinnedEta>,
                                   femtobase::lite::Phi<femtobase::lite::BinnedPhi>,
                                   femtosigma0s::lite::Sigma0Mass<femtosigma0s::lite::BinnedSigma0Mass>);
using FLiteSigma0s = FLiteSigma0s_001;
using FLiteSigma0 = FLiteSigma0s::iterator;
using StoredFLiteSigma0s = StoredFLiteSigma0s_001;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FSigma0Masks_001, "FSIGMA0MASK", 1, //! sigma0 masks (masks of the Lambda and photon daughters)
                                   femtosigma0s::MaskLambda,
                                   femtosigma0s::MaskPhoton);
using FSigma0Masks = FSigma0Masks_001;
using StoredFSigma0Masks = StoredFSigma0Masks_001;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FSigma0Extras_001, "FSIGMA0EXTRA", 1, //! sigma0 extra information (daughter QA)
                                   femtosigma0s::LambdaMass,
                                   femtosigma0s::LambdaPt,
                                   femtosigma0s::LambdaCosPa,
                                   femtosigma0s::LambdaDauDca,
                                   femtosigma0s::LambdaTransRadius,
                                   femtosigma0s::PhotonPt,
                                   femtosigma0s::PhotonCosPa,
                                   femtosigma0s::PhotonTransRadius,
                                   femtosigma0s::PhotonChi2Ndf,
                                   femtosigma0s::OpeningAngle,
                                   femtosigma0s::LambdaPa<femtosigma0s::LambdaCosPa>,
                                   femtosigma0s::PhotonPa<femtosigma0s::PhotonCosPa>);
using FSigma0Extras = FSigma0Extras_001;
using StoredFSigma0Extras = StoredFSigma0Extras_001;

namespace femtocascades
{
// columns for cascade bit masks
DECLARE_SOA_COLUMN(Mask, mask, o2::analysis::femto::datatypes::CascadeMaskType); //! Bitmask for cascade selections

namespace legacy001
{
DECLARE_SOA_COLUMN(Mask, mask, o2::analysis::femto::datatypes::CascadeMaskType001); //! Bitmask for cascade selections
}

// columns for cascad debug information
DECLARE_SOA_COLUMN(MassXi, massXi, float);             //! Mass of xi
DECLARE_SOA_COLUMN(MassOmega, massOmega, float);       //! Mass of omega
DECLARE_SOA_COLUMN(CascadeCosPa, cascadeCosPa, float); //! cosine of the poiting angle at decay vertex
DECLARE_SOA_DYNAMIC_COLUMN(CascadePa, cascadePa,       //! pointing angle
                           [](float cosPa) -> float {
                             return std::acos(cosPa);
                           });
DECLARE_SOA_COLUMN(CascadeDauDca, cascadeDauDca, float);           //! Lambda daughter DCA at decay vertex
DECLARE_SOA_COLUMN(CascadeTransRadius, cascadeTransRadius, float); //! Lambda transvers radius
DECLARE_SOA_COLUMN(LambdaMass, lambdaMass, float);                 //! Lambda daughter mass
DECLARE_SOA_COLUMN(LambdaCosPa, lambdaCosPa, float);               //! cosine of the poiting angle at decay vertex
DECLARE_SOA_COLUMN(LambdaDauDca, lambdaDauDca, float);             //! Lambda daughter DCA at decay vertex
DECLARE_SOA_COLUMN(LambdaTransRadius, lambdaTransRadius, float);   //! Lambda transvers radius
DECLARE_SOA_COLUMN(LambdaDcaToPv, lambdaDcaToPv, float);           //! Lambda transvers radius
DECLARE_SOA_COLUMN(StrangeTofBachelor, strangeTofBachelor, float); //! Lambda transvers radius

// id columns for bachelor
// following same style as strangeness tables were we do not store the id of the lambda, but its daughters
DECLARE_SOA_INDEX_COLUMN_FULL(Bachelor, bachelor, int32_t, FTracks, "_Bachelor"); //! bachelor id

namespace lite
{

// Xi-: PDG mass 1.32171 GeV, roughly ±100 MeV window
constexpr float XiMassMin = 1.22f;
constexpr float XiMassMax = 1.42f;
constexpr float XiMassStep = (XiMassMax - XiMassMin) / 65536.f;

// Omega-: PDG mass 1.67245 GeV, roughly ±100 MeV window
constexpr float OmegaMassMin = 1.57f;
constexpr float OmegaMassMax = 1.77f;
constexpr float OmegaMassStep = (OmegaMassMax - OmegaMassMin) / 65536.f;

inline uint16_t binXiMass(float mass) { return o2::analysis::femto::utils::binLinear<uint16_t>(mass, XiMassMin, XiMassMax, XiMassStep); }
inline float unBinXiMass(uint16_t binned) { return o2::analysis::femto::utils::unBinLinear<uint16_t>(binned, XiMassMin, XiMassStep); }

inline uint16_t binOmegaMass(float mass) { return o2::analysis::femto::utils::binLinear<uint16_t>(mass, OmegaMassMin, OmegaMassMax, OmegaMassStep); }
inline float unBinOmegaMass(uint16_t binned) { return o2::analysis::femto::utils::unBinLinear<uint16_t>(binned, OmegaMassMin, OmegaMassStep); }

DECLARE_SOA_COLUMN(BinnedXiMass, binnedXiMass, uint16_t);
DECLARE_SOA_COLUMN(BinnedOmegaMass, binnedOmegaMass, uint16_t);

DECLARE_SOA_DYNAMIC_COLUMN(XiMass, xiMass,
                           [](uint16_t binnedXiMass) -> float {
                             return unBinXiMass(binnedXiMass);
                           });
DECLARE_SOA_DYNAMIC_COLUMN(OmegaMass, omegaMass,
                           [](uint16_t binnedOmegaMass) -> float {
                             return unBinOmegaMass(binnedOmegaMass);
                           });

// index for lite track table
DECLARE_SOA_INDEX_COLUMN_FULL(Bachelor, bachelor, int32_t, FLiteTracks, "_Bachelor"); //! bachelor index, into FLiteTracks
} // namespace lite
} // namespace femtocascades

DECLARE_SOA_TABLE_STAGED_VERSIONED(FXis_001, "FXI", 1, //! femto xis
                                   o2::soa::Index<>,
                                   femtobase::stored::FColId,
                                   femtobase::stored::SignedPt,
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtobase::stored::Mass,
                                   femtocascades::BachelorId,
                                   femtov0s::PosDauId,
                                   femtov0s::NegDauId,
                                   femtobase::dynamic::Sign<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::Pt<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::P<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>);
// version 2: daughters are reached through the decay table (decay angles, vertex and FDaughters rows), not the track table
DECLARE_SOA_TABLE_STAGED_VERSIONED(FXis_002, "FXI", 2, //! femto xis
                                   o2::soa::Index<>,
                                   femtobase::stored::FColId,
                                   femtobase::stored::SignedPt,
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtobase::stored::Mass,
                                   femtobase::dynamic::Sign<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::Pt<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::P<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>);
using FXis = FXis_002;
using FXi = FXis::iterator;
using StoredFXis = StoredFXis_002;

// table for basic xi information, compressed/binned kinematics
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLiteXis_001, "FLITEXI", 1,
                                   o2::soa::Index<>,
                                   femtobase::stored::FLiteColId,
                                   femtobase::lite::SignedBinnedPt,
                                   femtobase::lite::BinnedEta,
                                   femtobase::lite::BinnedPhi,
                                   femtocascades::lite::BinnedXiMass,
                                   femtocascades::lite::BachelorId,
                                   femtov0s::lite::PosDauId,
                                   femtov0s::lite::NegDauId,
                                   femtobase::lite::Sign<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::SignedPt<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::signedpt::Pt<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::Eta<femtobase::lite::BinnedEta>,
                                   femtobase::lite::Phi<femtobase::lite::BinnedPhi>,
                                   femtocascades::lite::XiMass<femtocascades::lite::BinnedXiMass>);
// version 2: daughters are reached through the decay table (decay angles, vertex and FDaughters rows), not the track table
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLiteXis_002, "FLITEXI", 2,
                                   o2::soa::Index<>,
                                   femtobase::stored::FLiteColId,
                                   femtobase::lite::SignedBinnedPt,
                                   femtobase::lite::BinnedEta,
                                   femtobase::lite::BinnedPhi,
                                   femtocascades::lite::BinnedXiMass,
                                   femtobase::lite::Sign<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::SignedPt<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::signedpt::Pt<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::Eta<femtobase::lite::BinnedEta>,
                                   femtobase::lite::Phi<femtobase::lite::BinnedPhi>,
                                   femtocascades::lite::XiMass<femtocascades::lite::BinnedXiMass>);
using FLiteXis = FLiteXis_002;
using FLiteXi = FLiteXis::iterator;
using StoredFLiteXis = StoredFLiteXis_002;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FXiMasks_001, "FXIMASK", 1, //! legacy xi masks
                                   femtocascades::legacy001::Mask);

DECLARE_SOA_TABLE_STAGED_VERSIONED(FXiMasks_002, "FXIMASK", 2, //! xi masks
                                   femtocascades::Mask);
using FXiMasks = FXiMasks_002;
using StoredFXiMasks = StoredFXiMasks_002;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FXiExtras_001, "FXIEXTRA", 1, //! xi extra information
                                   femtocascades::MassOmega,
                                   femtocascades::CascadeCosPa,
                                   femtocascades::CascadeDauDca,
                                   femtocascades::CascadeTransRadius,
                                   femtocascades::LambdaMass,
                                   femtocascades::LambdaCosPa,
                                   femtocascades::LambdaDauDca,
                                   femtocascades::LambdaTransRadius,
                                   femtocascades::LambdaDcaToPv,
                                   femtocascades::StrangeTofBachelor,
                                   femtov0s::StrangeTofPosDau,
                                   femtov0s::StrangeTofNegDau,
                                   femtocascades::CascadePa<femtocascades::CascadeCosPa>);
using FXiExtras = FXiExtras_001;

// table for xi fraction extraction (cascade cpa only -- mass is already in FXis, and the daughter
// lambda's own cpa is not needed here)
DECLARE_SOA_TABLE_STAGED_VERSIONED(FXiFrac_001, "FXIFRAC", 1, //! xi cpa for fraction extraction
                                   femtocascades::CascadeCosPa);
using FXiFrac = FXiFrac_001;
using StoredFXiFrac = StoredFXiFrac_001;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FOmegas_001, "FOMEGA", 1, //! femto omegas
                                   o2::soa::Index<>,
                                   femtobase::stored::FColId,
                                   femtobase::stored::SignedPt,
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtobase::stored::Mass,
                                   femtocascades::BachelorId,
                                   femtov0s::PosDauId,
                                   femtov0s::NegDauId,
                                   femtobase::dynamic::Sign<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::Pt<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::P<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>);
// version 2: daughters are reached through the decay table (decay angles, vertex and FDaughters rows), not the track table
DECLARE_SOA_TABLE_STAGED_VERSIONED(FOmegas_002, "FOMEGA", 2, //! femto omegas
                                   o2::soa::Index<>,
                                   femtobase::stored::FColId,
                                   femtobase::stored::SignedPt,
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtobase::stored::Mass,
                                   femtobase::dynamic::Sign<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::Pt<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::P<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>);
using FOmegas = FOmegas_002;
using FOmega = FOmegas::iterator;
using StoredFOmegas = StoredFOmegas_002;

// table for basic omega information, compressed/binned kinematics
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLiteOmegas_001, "FLITEOMEGA", 1,
                                   o2::soa::Index<>,
                                   femtobase::stored::FLiteColId,
                                   femtobase::lite::SignedBinnedPt,
                                   femtobase::lite::BinnedEta,
                                   femtobase::lite::BinnedPhi,
                                   femtocascades::lite::BinnedOmegaMass,
                                   femtocascades::lite::BachelorId,
                                   femtov0s::lite::PosDauId,
                                   femtov0s::lite::NegDauId,
                                   femtobase::lite::Sign<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::SignedPt<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::signedpt::Pt<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::Eta<femtobase::lite::BinnedEta>,
                                   femtobase::lite::Phi<femtobase::lite::BinnedPhi>,
                                   femtocascades::lite::OmegaMass<femtocascades::lite::BinnedOmegaMass>);
// version 2: daughters are reached through the decay table (decay angles, vertex and FDaughters rows), not the track table
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLiteOmegas_002, "FLITEOMEGA", 2,
                                   o2::soa::Index<>,
                                   femtobase::stored::FLiteColId,
                                   femtobase::lite::SignedBinnedPt,
                                   femtobase::lite::BinnedEta,
                                   femtobase::lite::BinnedPhi,
                                   femtocascades::lite::BinnedOmegaMass,
                                   femtobase::lite::Sign<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::SignedPt<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::signedpt::Pt<femtobase::lite::SignedBinnedPt>,
                                   femtobase::lite::Eta<femtobase::lite::BinnedEta>,
                                   femtobase::lite::Phi<femtobase::lite::BinnedPhi>,
                                   femtocascades::lite::OmegaMass<femtocascades::lite::BinnedOmegaMass>);
using FLiteOmegas = FLiteOmegas_002;
using FLiteOmega = FLiteOmegas::iterator;
using StoredFLiteOmegas = StoredFLiteOmegas_002;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FOmegaMasks_001, "FOMEGAMASK", 1, //! legacy omega masks
                                   femtocascades::legacy001::Mask);

DECLARE_SOA_TABLE_STAGED_VERSIONED(FOmegaMasks_002, "FOMEGAMASK", 2, //! omega masks
                                   femtocascades::Mask);
using FOmegaMasks = FOmegaMasks_002;
using StoredFOmegaMasks = StoredFOmegaMasks_002;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FOmegaExtras_001, "FOMEGAEXTRA", 1, //! omega extra information
                                   femtocascades::MassXi,
                                   femtocascades::CascadeCosPa,
                                   femtocascades::CascadeDauDca,
                                   femtocascades::CascadeTransRadius,
                                   femtocascades::LambdaMass,
                                   femtocascades::LambdaCosPa,
                                   femtocascades::LambdaDauDca,
                                   femtocascades::LambdaTransRadius,
                                   femtocascades::LambdaDcaToPv,
                                   femtocascades::StrangeTofBachelor,
                                   femtov0s::StrangeTofPosDau,
                                   femtov0s::StrangeTofNegDau,
                                   femtocascades::CascadePa<femtocascades::CascadeCosPa>);
using FOmegaExtras = FOmegaExtras_001;

// table for omega fraction extraction (cascade cpa only -- mass is already in FOmegas, and the daughter
// lambda's own cpa is not needed here)
DECLARE_SOA_TABLE_STAGED_VERSIONED(FOmegaFrac_001, "FOMEGAFRAC", 1, //! omega cpa for fraction extraction
                                   femtocascades::CascadeCosPa);
using FOmegaFrac = FOmegaFrac_001;
using StoredFOmegaFrac = StoredFOmegaFrac_001;

// two-step decay kinematics of cascades (Xi/Omega -> Lambda bachelor, Lambda -> p pi), see PWGCF/Femto/Core/decayKinematics.h
// together with the cascade kinematics, the rest frame angles of the bachelor determine the bachelor and Lambda momenta at
// the cascade decay vertex (the cascade mass is computed with the PDG Lambda mass); the Lambda mass and the rest frame angles
// of its positive daughter then determine the Lambda daughter momenta at the V0 decay vertex.
// Decay vertices are stored relative to the primary vertex, as for V0s (see femtov0decays)
namespace femtocascadedecays
{
DECLARE_SOA_COLUMN(ThetaStar, thetaStar, float);                                                             //! polar angle of the bachelor in the cascade rest frame
DECLARE_SOA_COLUMN(PsiStar, psiStar, float);                                                                 //! azimuthal angle of the bachelor in the cascade rest frame
DECLARE_SOA_COLUMN(V0Mass, v0Mass, float);                                                                   //! invariant mass of the Lambda daughter (p pi hypothesis matching the cascade charge)
DECLARE_SOA_COLUMN(V0ThetaStar, v0ThetaStar, float);                                                         //! polar angle of the positive Lambda daughter in the Lambda rest frame
DECLARE_SOA_COLUMN(V0PsiStar, v0PsiStar, float);                                                             //! azimuthal angle of the positive Lambda daughter in the Lambda rest frame
DECLARE_SOA_COLUMN(V0VtxX, v0VtxX, float);                                                                   //! x coordinate of the V0 decay vertex relative to the primary vertex (cm)
DECLARE_SOA_COLUMN(V0VtxY, v0VtxY, float);                                                                   //! y coordinate of the V0 decay vertex relative to the primary vertex (cm)
DECLARE_SOA_COLUMN(V0VtxZ, v0VtxZ, float);                                                                   //! z coordinate of the V0 decay vertex relative to the primary vertex (cm)
DECLARE_SOA_INDEX_COLUMN_FULL(BachelorDaughter, bachelorDaughter, int32_t, FDaughters, "_BachelorDaughter"); //! index column for the bachelor

namespace lite
{
DECLARE_SOA_COLUMN(BinnedThetaStar, binnedThetaStar, uint16_t);
DECLARE_SOA_COLUMN(BinnedPsiStar, binnedPsiStar, uint16_t);
DECLARE_SOA_COLUMN(BinnedV0Mass, binnedV0Mass, uint16_t);
DECLARE_SOA_COLUMN(BinnedV0ThetaStar, binnedV0ThetaStar, uint16_t);
DECLARE_SOA_COLUMN(BinnedV0PsiStar, binnedV0PsiStar, uint16_t);
DECLARE_SOA_COLUMN(BinnedV0VtxX, binnedV0VtxX, uint16_t);
DECLARE_SOA_COLUMN(BinnedV0VtxY, binnedV0VtxY, uint16_t);
DECLARE_SOA_COLUMN(BinnedV0VtxZ, binnedV0VtxZ, uint16_t);

DECLARE_SOA_DYNAMIC_COLUMN(ThetaStar, thetaStar, [](uint16_t binned) -> float { return femtov0decays::lite::unBinThetaStar(binned); });
DECLARE_SOA_DYNAMIC_COLUMN(PsiStar, psiStar, [](uint16_t binned) -> float { return femtov0decays::lite::unBinPsiStar(binned); });
DECLARE_SOA_DYNAMIC_COLUMN(V0Mass, v0Mass, [](uint16_t binned) -> float { return femtov0s::lite::unBinLambdaMass(binned); });
DECLARE_SOA_DYNAMIC_COLUMN(V0ThetaStar, v0ThetaStar, [](uint16_t binned) -> float { return femtov0decays::lite::unBinThetaStar(binned); });
DECLARE_SOA_DYNAMIC_COLUMN(V0PsiStar, v0PsiStar, [](uint16_t binned) -> float { return femtov0decays::lite::unBinPsiStar(binned); });
DECLARE_SOA_DYNAMIC_COLUMN(V0VtxX, v0VtxX, [](uint16_t binned) -> float { return femtov0decays::lite::unBinVtx(binned); });
DECLARE_SOA_DYNAMIC_COLUMN(V0VtxY, v0VtxY, [](uint16_t binned) -> float { return femtov0decays::lite::unBinVtx(binned); });
DECLARE_SOA_DYNAMIC_COLUMN(V0VtxZ, v0VtxZ, [](uint16_t binned) -> float { return femtov0decays::lite::unBinVtx(binned); });

DECLARE_SOA_INDEX_COLUMN_FULL(BachelorDaughter, bachelorDaughter, int32_t, FLiteDaughters, "_BachelorDaughter"); //! index column for the bachelor
} // namespace lite
} // namespace femtocascadedecays

// xi decay kinematics, joinable row by row with FXis
DECLARE_SOA_TABLE_STAGED_VERSIONED(FXiDecays_001, "FXIDECAY", 1, //! xi decay angles, vertices, lambda mass and daughter indices
                                   femtocascadedecays::ThetaStar,
                                   femtocascadedecays::PsiStar,
                                   femtov0decays::VtxX,
                                   femtov0decays::VtxY,
                                   femtov0decays::VtxZ,
                                   femtocascadedecays::V0Mass,
                                   femtocascadedecays::V0ThetaStar,
                                   femtocascadedecays::V0PsiStar,
                                   femtocascadedecays::V0VtxX,
                                   femtocascadedecays::V0VtxY,
                                   femtocascadedecays::V0VtxZ,
                                   femtocascadedecays::BachelorDaughterId,
                                   femtov0decays::PosDaughterId,
                                   femtov0decays::NegDaughterId);
using FXiDecays = FXiDecays_001;
using StoredFXiDecays = StoredFXiDecays_001;

// xi decay kinematics with binned values, joinable row by row with FLiteXis
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLiteXiDecays_001, "FLITEXIDECAY", 1, //! xi decay angles, vertices, lambda mass and daughter indices, binned
                                   femtocascadedecays::lite::BinnedThetaStar,
                                   femtocascadedecays::lite::BinnedPsiStar,
                                   femtov0decays::lite::BinnedVtxX,
                                   femtov0decays::lite::BinnedVtxY,
                                   femtov0decays::lite::BinnedVtxZ,
                                   femtocascadedecays::lite::BinnedV0Mass,
                                   femtocascadedecays::lite::BinnedV0ThetaStar,
                                   femtocascadedecays::lite::BinnedV0PsiStar,
                                   femtocascadedecays::lite::BinnedV0VtxX,
                                   femtocascadedecays::lite::BinnedV0VtxY,
                                   femtocascadedecays::lite::BinnedV0VtxZ,
                                   femtocascadedecays::lite::BachelorDaughterId,
                                   femtov0decays::lite::PosDaughterId,
                                   femtov0decays::lite::NegDaughterId,
                                   femtocascadedecays::lite::ThetaStar<femtocascadedecays::lite::BinnedThetaStar>,
                                   femtocascadedecays::lite::PsiStar<femtocascadedecays::lite::BinnedPsiStar>,
                                   femtov0decays::lite::VtxX<femtov0decays::lite::BinnedVtxX>,
                                   femtov0decays::lite::VtxY<femtov0decays::lite::BinnedVtxY>,
                                   femtov0decays::lite::VtxZ<femtov0decays::lite::BinnedVtxZ>,
                                   femtocascadedecays::lite::V0Mass<femtocascadedecays::lite::BinnedV0Mass>,
                                   femtocascadedecays::lite::V0ThetaStar<femtocascadedecays::lite::BinnedV0ThetaStar>,
                                   femtocascadedecays::lite::V0PsiStar<femtocascadedecays::lite::BinnedV0PsiStar>,
                                   femtocascadedecays::lite::V0VtxX<femtocascadedecays::lite::BinnedV0VtxX>,
                                   femtocascadedecays::lite::V0VtxY<femtocascadedecays::lite::BinnedV0VtxY>,
                                   femtocascadedecays::lite::V0VtxZ<femtocascadedecays::lite::BinnedV0VtxZ>);
using FLiteXiDecays = FLiteXiDecays_001;
using StoredFLiteXiDecays = StoredFLiteXiDecays_001;

// omega decay kinematics, joinable row by row with FOmegas
DECLARE_SOA_TABLE_STAGED_VERSIONED(FOmegaDecays_001, "FOMEGADECAY", 1, //! omega decay angles, vertices, lambda mass and daughter indices
                                   femtocascadedecays::ThetaStar,
                                   femtocascadedecays::PsiStar,
                                   femtov0decays::VtxX,
                                   femtov0decays::VtxY,
                                   femtov0decays::VtxZ,
                                   femtocascadedecays::V0Mass,
                                   femtocascadedecays::V0ThetaStar,
                                   femtocascadedecays::V0PsiStar,
                                   femtocascadedecays::V0VtxX,
                                   femtocascadedecays::V0VtxY,
                                   femtocascadedecays::V0VtxZ,
                                   femtocascadedecays::BachelorDaughterId,
                                   femtov0decays::PosDaughterId,
                                   femtov0decays::NegDaughterId);
using FOmegaDecays = FOmegaDecays_001;
using StoredFOmegaDecays = StoredFOmegaDecays_001;

// omega decay kinematics with binned values, joinable row by row with FLiteOmegas
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLiteOmegaDecays_001, "FLITEOMEGADECAY", 1, //! omega decay angles, vertices, lambda mass and daughter indices, binned
                                   femtocascadedecays::lite::BinnedThetaStar,
                                   femtocascadedecays::lite::BinnedPsiStar,
                                   femtov0decays::lite::BinnedVtxX,
                                   femtov0decays::lite::BinnedVtxY,
                                   femtov0decays::lite::BinnedVtxZ,
                                   femtocascadedecays::lite::BinnedV0Mass,
                                   femtocascadedecays::lite::BinnedV0ThetaStar,
                                   femtocascadedecays::lite::BinnedV0PsiStar,
                                   femtocascadedecays::lite::BinnedV0VtxX,
                                   femtocascadedecays::lite::BinnedV0VtxY,
                                   femtocascadedecays::lite::BinnedV0VtxZ,
                                   femtocascadedecays::lite::BachelorDaughterId,
                                   femtov0decays::lite::PosDaughterId,
                                   femtov0decays::lite::NegDaughterId,
                                   femtocascadedecays::lite::ThetaStar<femtocascadedecays::lite::BinnedThetaStar>,
                                   femtocascadedecays::lite::PsiStar<femtocascadedecays::lite::BinnedPsiStar>,
                                   femtov0decays::lite::VtxX<femtov0decays::lite::BinnedVtxX>,
                                   femtov0decays::lite::VtxY<femtov0decays::lite::BinnedVtxY>,
                                   femtov0decays::lite::VtxZ<femtov0decays::lite::BinnedVtxZ>,
                                   femtocascadedecays::lite::V0Mass<femtocascadedecays::lite::BinnedV0Mass>,
                                   femtocascadedecays::lite::V0ThetaStar<femtocascadedecays::lite::BinnedV0ThetaStar>,
                                   femtocascadedecays::lite::V0PsiStar<femtocascadedecays::lite::BinnedV0PsiStar>,
                                   femtocascadedecays::lite::V0VtxX<femtocascadedecays::lite::BinnedV0VtxX>,
                                   femtocascadedecays::lite::V0VtxY<femtocascadedecays::lite::BinnedV0VtxY>,
                                   femtocascadedecays::lite::V0VtxZ<femtocascadedecays::lite::BinnedV0VtxZ>);
using FLiteOmegaDecays = FLiteOmegaDecays_001;
using StoredFLiteOmegaDecays = StoredFLiteOmegaDecays_001;

namespace femtocharmhadrons
{
// bitmask column
DECLARE_SOA_COLUMN(Mask, mask, o2::analysis::femto::datatypes::CharmHadronMaskType); //! selection bitmask

// legacy daughter links (version 1 of the charm tables): row indices into the femto track table
DECLARE_SOA_INDEX_COLUMN_FULL(PosDau, posDau, int32_t, FTracks, "_PosDau");          //! + prong (pion in D0)
DECLARE_SOA_INDEX_COLUMN_FULL(NegDau, negDau, int32_t, FTracks, "_NegDau");          //! - prong (kaon in D0)
DECLARE_SOA_INDEX_COLUMN_FULL(Prong0Dau, prong0Dau, int32_t, FTracks, "_Prong0Dau"); //! prong 0 (proton in Lc -> p K pi)
DECLARE_SOA_INDEX_COLUMN_FULL(Prong1Dau, prong1Dau, int32_t, FTracks, "_Prong1Dau"); //! prong 1 (kaon, opposite sign to the mother)
DECLARE_SOA_INDEX_COLUMN_FULL(Prong2Dau, prong2Dau, int32_t, FTracks, "_Prong2Dau"); //! prong 2 (pion in Lc -> p K pi)

// QA/debug columns
DECLARE_SOA_COLUMN(Cpa, cpa, float);
DECLARE_SOA_COLUMN(CpaXY, cpaXY, float);
DECLARE_SOA_COLUMN(DecayLength, decayLength, float);
DECLARE_SOA_COLUMN(DecayLengthXY, decayLengthXY, float);
DECLARE_SOA_COLUMN(ImpactParameterProduct, impactParameterProduct, float); //! d0*d0 of the two prongs
DECLARE_SOA_COLUMN(CosThetaStar, cosThetaStar, float);
// QA/debug columns, 3-prong only
DECLARE_SOA_COLUMN(Chi2PCA, chi2PCA, float);                                     //! sum of distances of the secondary vertex to its prongs
DECLARE_SOA_COLUMN(ImpactParameterProngSqSum, impactParameterProngSqSum, float); //! sum of squared prong impact parameters, 3-prong analogue of d0*d0
DECLARE_SOA_COLUMN(ImpactParameter0, impactParameter0, float);                   //! impact parameter of prong 0
DECLARE_SOA_COLUMN(ImpactParameter1, impactParameter1, float);                   //! impact parameter of prong 1
DECLARE_SOA_COLUMN(ImpactParameter2, impactParameter2, float);                   //! impact parameter of prong 2
// ML BDT scores: [0] background, [1] prompt (D0 from c), [2] non-prompt (D0 from b decay)
DECLARE_SOA_COLUMN(MlProbD0Bkg, mlProbD0Bkg, float);                   //! D0 hypothesis: background score
DECLARE_SOA_COLUMN(MlProbD0Prompt, mlProbD0Prompt, float);             //! D0 hypothesis: prompt score
DECLARE_SOA_COLUMN(MlProbD0NonPrompt, mlProbD0NonPrompt, float);       //! D0 hypothesis: non-prompt score
DECLARE_SOA_COLUMN(MlProbD0barBkg, mlProbD0barBkg, float);             //! D0bar hypothesis: background
DECLARE_SOA_COLUMN(MlProbD0barPrompt, mlProbD0barPrompt, float);       //! D0bar hypothesis: prompt
DECLARE_SOA_COLUMN(MlProbD0barNonPrompt, mlProbD0barNonPrompt, float); //! D0bar hypothesis: non-prompt
DECLARE_SOA_COLUMN(IsSelD0, isSelD0, int8_t);                          //! PWGHF selection flag
DECLARE_SOA_COLUMN(IsSelD0bar, isSelD0bar, int8_t);                    //! PWGHF selection flag
// ML BDT scores for Lc, both mass hypotheses: [0] background, [1] prompt, [2] non-prompt
DECLARE_SOA_COLUMN(MlProbLcToPKPiBkg, mlProbLcToPKPiBkg, float);             //! Lc -> p K pi hypothesis: background score
DECLARE_SOA_COLUMN(MlProbLcToPKPiPrompt, mlProbLcToPKPiPrompt, float);       //! Lc -> p K pi hypothesis: prompt score
DECLARE_SOA_COLUMN(MlProbLcToPKPiNonPrompt, mlProbLcToPKPiNonPrompt, float); //! Lc -> p K pi hypothesis: non-prompt score
DECLARE_SOA_COLUMN(MlProbLcToPiKPBkg, mlProbLcToPiKPBkg, float);             //! Lc -> pi K p hypothesis: background score
DECLARE_SOA_COLUMN(MlProbLcToPiKPPrompt, mlProbLcToPiKPPrompt, float);       //! Lc -> pi K p hypothesis: prompt score
DECLARE_SOA_COLUMN(MlProbLcToPiKPNonPrompt, mlProbLcToPiKPNonPrompt, float); //! Lc -> pi K p hypothesis: non-prompt score
DECLARE_SOA_COLUMN(IsSelLcToPKPi, isSelLcToPKPi, int8_t);                    //! PWGHF selection flag
DECLARE_SOA_COLUMN(IsSelLcToPiKP, isSelLcToPiKP, int8_t);                    //! PWGHF selection flag
// mass under the competing hypothesis, following the MassK0short-in-lambda-table pattern
DECLARE_SOA_COLUMN(MassCompetingHypothesis, massCompetingHypothesis, float); //! Lc mass under the hypothesis that was not accepted
} // namespace femtocharmhadrons

DECLARE_SOA_TABLE_STAGED_VERSIONED(FD0s_001, "FD0", 1, //! femto D0/D0bar (kinematics only)
                                   o2::soa::Index<>,
                                   femtobase::stored::FColId,
                                   femtobase::stored::SignedPt, //! sign encodes D0(+)/D0bar(-)
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtobase::stored::Mass, //! mass of the accepted hypothesis
                                   femtocharmhadrons::PosDauId,
                                   femtocharmhadrons::NegDauId,
                                   femtobase::dynamic::Sign<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::Pt<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::P<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>);
// version 2: prongs are reached through the decay table (decay angles and FDaughters rows), not the track table
DECLARE_SOA_TABLE_STAGED_VERSIONED(FD0s_002, "FD0", 2, //! femto D0/D0bar (kinematics only)
                                   o2::soa::Index<>,
                                   femtobase::stored::FColId,
                                   femtobase::stored::SignedPt, //! sign encodes D0(+)/D0bar(-)
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtobase::stored::Mass, //! mass of the accepted hypothesis
                                   femtobase::dynamic::Sign<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::Pt<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::P<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>);
using FD0s = FD0s_002;
using StoredFD0s = StoredFD0s_002;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FD0Masks_001, "FD0MASK", 1, //! femto D0 selection bitmask
                                   femtocharmhadrons::Mask);
using FD0Masks = FD0Masks_001;
using StoredFD0Masks = StoredFD0Masks_001;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FD0Extras_001, "FD0EXTRA", 1, //! femto D0 QA / debug
                                   femtocharmhadrons::Cpa,
                                   femtocharmhadrons::CpaXY,
                                   femtocharmhadrons::DecayLength,
                                   femtocharmhadrons::DecayLengthXY,
                                   femtocharmhadrons::ImpactParameterProduct,
                                   femtocharmhadrons::CosThetaStar,
                                   femtocharmhadrons::MlProbD0Bkg,
                                   femtocharmhadrons::MlProbD0Prompt,
                                   femtocharmhadrons::MlProbD0NonPrompt,
                                   femtocharmhadrons::MlProbD0barBkg,
                                   femtocharmhadrons::MlProbD0barPrompt,
                                   femtocharmhadrons::MlProbD0barNonPrompt,
                                   femtocharmhadrons::IsSelD0, // raw PWGHF selection flags
                                   femtocharmhadrons::IsSelD0bar);
using FD0Extras = FD0Extras_001;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FLcs_001, "FLC", 1, //! femto Lc/Lcbar (kinematics only)
                                   o2::soa::Index<>,
                                   femtobase::stored::FColId,
                                   femtobase::stored::SignedPt, //! sign encodes Lc(+)/Lcbar(-)
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtobase::stored::Mass, //! mass of the accepted hypothesis
                                   femtocharmhadrons::Prong0DauId,
                                   femtocharmhadrons::Prong1DauId,
                                   femtocharmhadrons::Prong2DauId,
                                   femtobase::dynamic::Sign<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::Pt<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::P<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>);
// version 2: prongs are reached through the decay table (decay kinematics and FDaughters rows), not the track table
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLcs_002, "FLC", 2, //! femto Lc/Lcbar (kinematics only)
                                   o2::soa::Index<>,
                                   femtobase::stored::FColId,
                                   femtobase::stored::SignedPt, //! sign encodes Lc(+)/Lcbar(-)
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtobase::stored::Mass, //! mass of the accepted hypothesis
                                   femtobase::dynamic::Sign<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::Pt<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::P<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>);
using FLcs = FLcs_002;
using StoredFLcs = StoredFLcs_002;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FLcMasks_001, "FLCMASK", 1, //! femto Lc selection bitmask
                                   femtocharmhadrons::Mask);
using FLcMasks = FLcMasks_001;
using StoredFLcMasks = StoredFLcMasks_001;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FLcExtras_001, "FLCEXTRA", 1, //! femto Lc QA / debug
                                   femtocharmhadrons::Cpa,
                                   femtocharmhadrons::CpaXY,
                                   femtocharmhadrons::DecayLength,
                                   femtocharmhadrons::DecayLengthXY,
                                   femtocharmhadrons::Chi2PCA,
                                   femtocharmhadrons::ImpactParameterProngSqSum,
                                   femtocharmhadrons::ImpactParameter0,
                                   femtocharmhadrons::ImpactParameter1,
                                   femtocharmhadrons::ImpactParameter2,
                                   femtocharmhadrons::MassCompetingHypothesis,
                                   femtocharmhadrons::MlProbLcToPKPiBkg,
                                   femtocharmhadrons::MlProbLcToPKPiPrompt,
                                   femtocharmhadrons::MlProbLcToPKPiNonPrompt,
                                   femtocharmhadrons::MlProbLcToPiKPBkg,
                                   femtocharmhadrons::MlProbLcToPiKPPrompt,
                                   femtocharmhadrons::MlProbLcToPiKPNonPrompt,
                                   femtocharmhadrons::IsSelLcToPKPi, // raw PWGHF selection flags
                                   femtocharmhadrons::IsSelLcToPiKP);
using FLcExtras = FLcExtras_001;

// decay kinematics of charm hadrons (see PWGCF/Femto/Core/decayKinematics.h)
// Charm hadrons decay O(100 um) from the primary vertex, which is negligible for close pair rejection,
// so no decay vertex is stored and the prongs start at the primary vertex.
// Together with the charm hadron kinematics and mass (of the accepted hypothesis), the decay table
// reproduces the prong momenta at the secondary vertex exactly.
namespace femtocharmdecays
{
// two-body (D0): rest frame angles of the positive prong (pion for D0, kaon for D0bar)
DECLARE_SOA_COLUMN(ThetaStar, thetaStar, float);                                              //! polar angle of the positive prong in the D0 rest frame
DECLARE_SOA_COLUMN(PsiStar, psiStar, float);                                                  //! azimuthal angle of the positive prong in the D0 rest frame
DECLARE_SOA_INDEX_COLUMN_FULL(PosDaughter, posDaughter, int32_t, FDaughters, "_PosDaughter"); //! index column for the positive prong
DECLARE_SOA_INDEX_COLUMN_FULL(NegDaughter, negDaughter, int32_t, FDaughters, "_NegDaughter"); //! index column for the negative prong

// three-body (Lc -> p K pi): Dalitz variables and orientation of the decay plane in the Lc rest frame
DECLARE_SOA_COLUMN(M2ProtonKaon, m2ProtonKaon, float);                                                 //! squared invariant mass of the proton-kaon system
DECLARE_SOA_COLUMN(M2KaonPion, m2KaonPion, float);                                                     //! squared invariant mass of the kaon-pion system
DECLARE_SOA_COLUMN(ChiStar, chiStar, float);                                                           //! rotation of the decay plane around the proton direction in the Lc rest frame
DECLARE_SOA_INDEX_COLUMN_FULL(ProtonDaughter, protonDaughter, int32_t, FDaughters, "_ProtonDaughter"); //! index column for the proton prong
DECLARE_SOA_INDEX_COLUMN_FULL(KaonDaughter, kaonDaughter, int32_t, FDaughters, "_KaonDaughter");       //! index column for the kaon prong
DECLARE_SOA_INDEX_COLUMN_FULL(PionDaughter, pionDaughter, int32_t, FDaughters, "_PionDaughter");       //! index column for the pion prong
} // namespace femtocharmdecays

// D0 decay kinematics, joinable row by row with FD0s
DECLARE_SOA_TABLE_STAGED_VERSIONED(FD0Decays_001, "FD0DECAY", 1, //! D0 decay angles and prong indices
                                   femtocharmdecays::ThetaStar,
                                   femtocharmdecays::PsiStar,
                                   femtocharmdecays::PosDaughterId,
                                   femtocharmdecays::NegDaughterId);
using FD0Decays = FD0Decays_001;
using StoredFD0Decays = StoredFD0Decays_001;

// Lc decay kinematics, joinable row by row with FLcs
// thetaStar/psiStar: direction of the proton in the Lc rest frame
DECLARE_SOA_TABLE_STAGED_VERSIONED(FLcDecays_001, "FLCDECAY", 1, //! Lc Dalitz variables, decay plane orientation and prong indices
                                   femtocharmdecays::M2ProtonKaon,
                                   femtocharmdecays::M2KaonPion,
                                   femtocharmdecays::ThetaStar,
                                   femtocharmdecays::PsiStar,
                                   femtocharmdecays::ChiStar,
                                   femtocharmdecays::ProtonDaughterId,
                                   femtocharmdecays::KaonDaughterId,
                                   femtocharmdecays::PionDaughterId);
using FLcDecays = FLcDecays_001;
using StoredFLcDecays = StoredFLcDecays_001;

// tables for monte carlo
namespace femtomccollisions
{
// DECLARE_SOA_COLUMN(Mult, mult, int);   //! Multiplicity of the event as given by the generator in |eta|<0.8
// DECLARE_SOA_COLUMN(Cent, cent, float);
//
} // namespace femtomccollisions

DECLARE_SOA_TABLE_STAGED_VERSIONED(FMcCols_001, "FMCCOL", 1, //! femto mc collisions
                                   o2::soa::Index<>,
                                   femtocollisions::PosZ,
                                   femtocollisions::Mult,
                                   femtocollisions::Cent);
using FMcCols = FMcCols_001;
using FMcCol = FMcCols_001::iterator;
using StoredFMcCols = StoredFMcCols_001;
using StoredFMcCol = StoredFMcCols_001::iterator;

namespace femtomcparticle
{
DECLARE_SOA_COLUMN(Origin, origin, o2::analysis::femto::datatypes::McOriginType);                 //! origin of the particle (see modes::McOrigin)
DECLARE_SOA_COLUMN(PdgCode, pdgCode, int);                                                        //! pdg code of the particle
DECLARE_SOA_INDEX_COLUMN(FMcCol, fMcCol);                                                         //!
DECLARE_SOA_SELF_INDEX_COLUMN_FULL(FMcMother, fMcMother, int, "FMcParticles_Mother");             //! mother of the particle in this table (-1 if none or not stored), the label is the stored column name, it has to be unique
DECLARE_SOA_SELF_INDEX_COLUMN_FULL(FMcPartMoth, fMcPartMoth, int, "FMcParticles_PartonicMother"); //! partonic mother of the particle in this table (-1 if none or not stored)
} // namespace femtomcparticle

// legacy mc particle table without ancestry, the ancestry was stored in FMcMothers_001/FMcPartMoths_001 and linked
// with FMcMotherLabels_001 (see femtoProducerMcParticleConverter001To002)
DECLARE_SOA_TABLE_STAGED_VERSIONED(FMcParticles_001, "FMCPARTICLE", 1, //! legacy femto mc particles
                                   o2::soa::Index<>,
                                   femtomcparticle::FMcColId,
                                   femtomcparticle::Origin,
                                   femtomcparticle::PdgCode,
                                   femtobase::stored::SignedPt,
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtobase::dynamic::Sign<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::Pt<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::P<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>);

// generated particles, the targets of the reconstructed particle labels and their ancestors. The mother and the partonic
// mother are rows of this table themselves, so the ancestry is followed with fMcMother_as<FMcParticles>() and
// fMcPartMoth_as<FMcParticles>(). The producer stores the ancestors of labelled particles up to a configurable depth;
// -1 means that the particle has no mother (or partonic mother), or that it is not stored.
DECLARE_SOA_TABLE_STAGED_VERSIONED(FMcParticles_002, "FMCPARTICLE", 2, //! femto mc particles
                                   o2::soa::Index<>,
                                   femtomcparticle::FMcColId,
                                   femtomcparticle::Origin,
                                   femtomcparticle::PdgCode,
                                   femtobase::stored::SignedPt,
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtomcparticle::FMcMotherId,
                                   femtomcparticle::FMcPartMothId,
                                   femtobase::dynamic::Sign<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::Pt<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::P<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>,
                                   femtobase::dynamic::Y<femtobase::stored::SignedPt, femtobase::stored::Eta>); // mass is a free argument, e.g. particle.y(mass)
using FMcParticles = FMcParticles_002;
using FMcParticle = FMcParticles::iterator;
using StoredFMcParticles = StoredFMcParticles_002;
using StoredFMcParticle = StoredFMcParticles::iterator;

// legacy ancestry tables, only kept as input of femtoProducerMcParticleConverter001To002
DECLARE_SOA_TABLE_STAGED_VERSIONED(FMcMothers_001, "FMCMOTHER", 1, //! legacy first direct mother of the monte carlo particle
                                   o2::soa::Index<>,
                                   femtomcparticle::Origin,
                                   femtomcparticle::PdgCode,
                                   femtobase::stored::SignedPt,
                                   femtobase::stored::Eta,
                                   femtobase::stored::Phi,
                                   femtobase::dynamic::Sign<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::Pt<femtobase::stored::SignedPt>,
                                   femtobase::dynamic::P<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Px<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Py<femtobase::stored::SignedPt, femtobase::stored::Phi>,
                                   femtobase::dynamic::Pz<femtobase::stored::SignedPt, femtobase::stored::Eta>,
                                   femtobase::dynamic::Theta<femtobase::stored::Eta>,
                                   femtobase::dynamic::Y<femtobase::stored::SignedPt, femtobase::stored::Eta>);

DECLARE_SOA_TABLE_STAGED_VERSIONED(FMcPartMoths_001, "FMCPARTMOTH", 1, //! legacy first partonic mother of the monte carlo particle after hadronization
                                   o2::soa::Index<>,
                                   femtomcparticle::PdgCode);
// TODO: temporary, remove together with PWGCF/FemtoWorld/Tasks/femtoPairLambdaAntilambda.cxx (the only user).
// Unversioned names of legacy tables, kept so that this not yet migrated task still compiles.
using FMcMothers = FMcMothers_001;
using FMcPartMoths = FMcPartMoths_001;

namespace femtolabels
{
DECLARE_SOA_INDEX_COLUMN(FMcCol, fMcCol);           //!
DECLARE_SOA_INDEX_COLUMN(FMcParticle, fMcParticle); //!

// legacy (FMcMotherLabels_001): index columns into FMcMothers_001 and FMcPartMoths_001, stored with the same column names
// as before; the getters differ from the ones of the FMcParticles_002 self-index columns
DECLARE_SOA_INDEX_COLUMN_FULL(LegacyFMcMother, legacyFMcMother, int32_t, FMcMothers, "");       //!
DECLARE_SOA_INDEX_COLUMN_FULL(LegacyFMcPartMoth, legacyFMcPartMoth, int32_t, FMcPartMoths, ""); //!
} // namespace femtolabels

// Labels are staged like the tables they point into: the derived-to-derived
// producer writes the Stored* variant, so MC information survives a second
// derived-data pass.
DECLARE_SOA_TABLE_STAGED_VERSIONED(FColLabels_001, "FCOLMCLABEL", 1, //! label from femto collision to femto mc collision
                                   femtolabels::FMcColId);
using FColLabels = FColLabels_001;
using FColLabel = FColLabels::iterator;
using StoredFColLabels = StoredFColLabels_001;
using StoredFColLabel = StoredFColLabels::iterator;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FTrackLabels_001, "FTRACKLABEL", 1, //! label from femto track to femto mc particle
                                   femtolabels::FMcParticleId);
using FTrackLabels = FTrackLabels_001;
using FTrackLabel = FTrackLabels::iterator;
using StoredFTrackLabels = StoredFTrackLabels_001;
using StoredFTrackLabel = StoredFTrackLabels::iterator;

// joinable row by row with FDaughters (or FLiteDaughters): the mc particle of the daughter track
DECLARE_SOA_TABLE_STAGED_VERSIONED(FDaughterLabels_001, "FDAUGHTERLABEL", 1, //! label from femto daughter to femto mc particle
                                   femtolabels::FMcParticleId);
using FDaughterLabels = FDaughterLabels_001;
using FDaughterLabel = FDaughterLabels::iterator;
using StoredFDaughterLabels = StoredFDaughterLabels_001;
using StoredFDaughterLabel = StoredFDaughterLabels::iterator;

// the mc particle of a PCM photon is the common mother of its two legs (-1 if the legs have no common mother)
DECLARE_SOA_TABLE_STAGED_VERSIONED(FPhotonLabels_001, "FPHOTONLABEL", 1, //! label from femto photon to femto mc particle
                                   femtolabels::FMcParticleId);
using FPhotonLabels = FPhotonLabels_001;
using FPhotonLabel = FPhotonLabels::iterator;
using StoredFPhotonLabels = StoredFPhotonLabels_001;
using StoredFPhotonLabel = StoredFPhotonLabels::iterator;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FLambdaLabels_001, "FLAMBDALABEL", 1, //! label from femto lambda to femto mc particle
                                   femtolabels::FMcParticleId);
using FLambdaLabels = FLambdaLabels_001;
using FLambdaLabel = FLambdaLabels::iterator;
using StoredFLambdaLabels = StoredFLambdaLabels_001;
using StoredFLambdaLabel = StoredFLambdaLabels::iterator;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FK0shortLabels_001, "FK0SHORTLABEL", 1, //! label from femto k0short to femto mc particle
                                   femtolabels::FMcParticleId);
using FK0shortLabels = FK0shortLabels_001;
using FK0shortLabel = FK0shortLabels::iterator;
using StoredFK0shortLabels = StoredFK0shortLabels_001;
using StoredFK0shortLabel = StoredFK0shortLabels::iterator;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FD0Labels_001, "FD0LABEL", 1, //! label from femto d0 to femto mc particle
                                   femtolabels::FMcParticleId);
using FD0Labels = FD0Labels_001;
using FD0Label = FD0Labels::iterator;
using StoredFD0Labels = StoredFD0Labels_001;
using StoredFD0Label = StoredFD0Labels::iterator;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FLcLabels_001, "FLCLABEL", 1, //! label from femto lc to femto mc particle
                                   femtolabels::FMcParticleId);
using FLcLabels = FLcLabels_001;
using FLcLabel = FLcLabels::iterator;
using StoredFLcLabels = StoredFLcLabels_001;
using StoredFLcLabel = StoredFLcLabels::iterator;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FSigmaLabels_001, "FSIGMALABEL", 1, //! label from femto sigma to femto mc particle
                                   femtolabels::FMcParticleId);
using FSigmaLabels = FSigmaLabels_001;
using FSigmaLabel = FSigmaLabels::iterator;
using StoredFSigmaLabels = StoredFSigmaLabels_001;
using StoredFSigmaLabel = StoredFSigmaLabels::iterator;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FSigmaPlusLabels_001, "FSIGMAPLUSLABEL", 1, //! label from femto sigma plus to femto mc particle
                                   femtolabels::FMcParticleId);
using FSigmaPlusLabels = FSigmaPlusLabels_001;
using FSigmaPlusLabel = FSigmaPlusLabels::iterator;
using StoredFSigmaPlusLabels = StoredFSigmaPlusLabels_001;
using StoredFSigmaPlusLabel = StoredFSigmaPlusLabels::iterator;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FSigma0Labels_001, "FSIGMA0LABEL", 1, //! label from femto sigma0 to femto mc particle
                                   femtolabels::FMcParticleId);
using FSigma0Labels = FSigma0Labels_001;
using FSigma0Label = FSigma0Labels::iterator;
using StoredFSigma0Labels = StoredFSigma0Labels_001;
using StoredFSigma0Label = StoredFSigma0Labels::iterator;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FSigmaPlusPcmLabels_001, "FSIGMAPCMLABEL", 1, //! label from femto sigma plus (PCM) to femto mc particle
                                   femtolabels::FMcParticleId);
using FSigmaPlusPcmLabels = FSigmaPlusPcmLabels_001;
using FSigmaPlusPcmLabel = FSigmaPlusPcmLabels::iterator;
using StoredFSigmaPlusPcmLabels = StoredFSigmaPlusPcmLabels_001;
using StoredFSigmaPlusPcmLabel = StoredFSigmaPlusPcmLabels::iterator;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FXiLabels_001, "FXILABEL", 1, //! label from femto xi to femto mc particle
                                   femtolabels::FMcParticleId);
using FXiLabels = FXiLabels_001;
using FXiLabel = FXiLabels::iterator;
using StoredFXiLabels = StoredFXiLabels_001;
using StoredFXiLabel = StoredFXiLabels::iterator;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FOmegaLabels_001, "FOMEGALABEL", 1, //! label from femto omega to femto mc particle
                                   femtolabels::FMcParticleId);
using FOmegaLabels = FOmegaLabels_001;
using FOmegaLabel = FOmegaLabels::iterator;
using StoredFOmegaLabels = StoredFOmegaLabels_001;
using StoredFOmegaLabel = StoredFOmegaLabels::iterator;

// resonances reconstructed from two labelled daughters are labelled with the common mother of the daughters (-1 if they
// have none), which is stored in FMcParticles as an ancestor of the daughters
DECLARE_SOA_TABLE_STAGED_VERSIONED(FPi0Labels_001, "FPI0LABEL", 1, //! label from femto pi0 to femto mc particle
                                   femtolabels::FMcParticleId);
using FPi0Labels = FPi0Labels_001;
using FPi0Label = FPi0Labels::iterator;
using StoredFPi0Labels = StoredFPi0Labels_001;
using StoredFPi0Label = StoredFPi0Labels::iterator;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FEtaLabels_001, "FETALABEL", 1, //! label from femto eta to femto mc particle
                                   femtolabels::FMcParticleId);
using FEtaLabels = FEtaLabels_001;
using FEtaLabel = FEtaLabels::iterator;
using StoredFEtaLabels = StoredFEtaLabels_001;
using StoredFEtaLabel = StoredFEtaLabels::iterator;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FRho0Labels_001, "FRHO0LABEL", 1, //! label from femto rho0 to femto mc particle
                                   femtolabels::FMcParticleId);
using FRho0Labels = FRho0Labels_001;
using FRho0Label = FRho0Labels::iterator;
using StoredFRho0Labels = StoredFRho0Labels_001;
using StoredFRho0Label = StoredFRho0Labels::iterator;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FPhiLabels_001, "FPHILABEL", 1, //! label from femto phi to femto mc particle
                                   femtolabels::FMcParticleId);
using FPhiLabels = FPhiLabels_001;
using FPhiLabel = FPhiLabels::iterator;
using StoredFPhiLabels = StoredFPhiLabels_001;
using StoredFPhiLabel = StoredFPhiLabels::iterator;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FKstar0Labels_001, "FKSTAR0LABEL", 1, //! label from femto k0star (and k0starbar) to femto mc particle
                                   femtolabels::FMcParticleId);
using FKstar0Labels = FKstar0Labels_001;
using FKstar0Label = FKstar0Labels::iterator;
using StoredFKstar0Labels = StoredFKstar0Labels_001;
using StoredFKstar0Label = StoredFKstar0Labels::iterator;

DECLARE_SOA_TABLE_STAGED_VERSIONED(FMcMotherLabels_001, "FMCMOTHERLABEL", 1, //! legacy labels from femto mc particle to its mother and partonic mother (see FMcParticles_002)
                                   femtolabels::LegacyFMcMotherId,
                                   femtolabels::LegacyFMcPartMothId);
// TODO: temporary, remove together with PWGCF/FemtoWorld/Tasks/femtoPairLambdaAntilambda.cxx (the only user).
// Unversioned name of a legacy table, kept so that this not yet migrated task still compiles; the table is not produced
// any more, so its mc processing does not work.
using FMcMotherLabels = FMcMotherLabels_001;

} // namespace o2::aod
#endif // PWGCF_FEMTO_DATAMODEL_FEMTOTABLES_H_
