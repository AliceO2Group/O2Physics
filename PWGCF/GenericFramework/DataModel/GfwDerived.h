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

/// \file GfwDerived.h
/// \brief Derived collision, track, and selected V0 tables for the GFW v02/v0 flow analysis.
///
/// Selection columns are bit masks. A later analysis keeps a row when every bit
/// set in its mask is also set on the row (`ncheckbit` / `(value & mask) == mask`).
/// PID is stored only as bits. The nominal, tight, and loose windows are fixed
/// at production.
/// Selected K0Short, Lambda, and AntiLambda hypotheses store only their
/// kinematics, invariant mass, daughter acceptance, and producer-side selection
/// bits.
///
/// \author Maxim Virta, AU, maxim.virta@cern.ch

#ifndef PWGCF_GENERICFRAMEWORK_DATAMODEL_GFWDERIVED_H_
#define PWGCF_GENERICFRAMEWORK_DATAMODEL_GFWDERIVED_H_

#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>

#include <Rtypes.h>

#include <cstdint>

namespace o2::aod
{
namespace gfwcollision
{
DECLARE_SOA_COLUMN(Centrality, centrality, float);     //! Centrality estimator chosen at production
DECLARE_SOA_COLUMN(Multiplicity, multiplicity, float); //! Global-track multiplicity, multNTracksGlobal
DECLARE_SOA_COLUMN(EventSel, eventSel, uint16_t);      //! Event-selection bitmask, see EventSelection

/// One bit per event-level decision. Bits record that the decision passed.
/// sel8 is required by the producer and is not stored here.
enum EventSelection : uint16_t {
  kNoSameBunchPileup = 1 << 0,
  kIsGoodZvtxFT0vsPV = 1 << 1,
  kNoCollInTimeRangeStandard = 1 << 2,
  kNoCollInRofStandard = 1 << 3,
  kNoHighMultCollInPrevRof = 1 << 4,
  kIsVertexITSTPC = 1 << 5,
  kIsGoodITSLayersAll = 1 << 6,
  kNoTimeFrameBorder = 1 << 7,
  kNoITSROFrameBorder = 1 << 8,
  kOccupancy = 1 << 9,    //! track occupancy is within the production threshold
  kNotTVXinTRD = 1 << 10, //! collision is not a TRD-triggered TVX event
  kGoodVertex = 1 << 11,  //! PV contributor and z-resolution quality
  kMultCorr = 1 << 12,    //! multiplicity-correlation cut
  kVtxZ = 1 << 13,        // Vertex selection
  kVtxZTight = 1 << 14,
  kVtxZTighter = 1 << 15
};

inline constexpr uint16_t DefaultEventMask = 0;
} // namespace gfwcollision

DECLARE_SOA_TABLE(GfwCollisions, "AOD", "GFWCOLLISION", //!
                  o2::soa::Index<>,
                  bc::RunNumber,
                  collision::PosZ,
                  gfwcollision::Centrality,
                  gfwcollision::Multiplicity,
                  timestamp::Timestamp,
                  gfwcollision::EventSel);
using GfwCollision = GfwCollisions::iterator;

namespace gfwv0candidate
{
DECLARE_SOA_INDEX_COLUMN(GfwCollision, gfwCollision);        //! Parent derived collision
DECLARE_SOA_COLUMN(Pt, pt, float);                           //! Candidate pT (GeV/c)
DECLARE_SOA_COLUMN(Eta, eta, float);                         //! Candidate pseudorapidity
DECLARE_SOA_COLUMN(Phi, phi, float);                         //! Candidate azimuthal angle
DECLARE_SOA_COLUMN(Mass, mass, float);                       //! Invariant mass for the stored hypothesis (GeV/c^2)
DECLARE_SOA_COLUMN(Species, species, uint8_t);               //! Stored V0Species value
DECLARE_SOA_COLUMN(AcceptanceMask, acceptanceMask, uint8_t); //! Daughter-eta acceptance bits
DECLARE_SOA_COLUMN(SelectionMask, selectionMask, uint16_t);  //! Nominal/systematic selection bits

enum V0Species : uint8_t {
  K0Short = 0,
  Lambda = 1,
  AntiLambda = 2
};

enum Acceptance : uint8_t {
  kV02PT = BIT(0),
  kV0PT = BIT(1)
};

enum Selection : uint16_t {
  kNominal = 1 << 0,
  kDaughterPID = 1 << 1, //! Nominal GFW-track PID for both daughters
  kLifetimeTight = 1 << 2,
  kLifetimeLoose = 1 << 3,
  kArmPodTight = 1 << 4,        //! K0 only
  kArmPodLoose = 1 << 5,        //! K0 only
  kMassRejectionTight = 1 << 6, //! Lambda and anti-Lambda only
  kMassRejectionLoose = 1 << 7, //! Lambda and anti-Lambda only
  kCosPATight = 1 << 8,
  kCosPALoose = 1 << 9
};
} // namespace gfwv0candidate

DECLARE_SOA_TABLE(GfwV0Candidates, "AOD", "GFWV0CAND", //!
                  o2::soa::Index<>,
                  gfwv0candidate::GfwCollisionId,
                  gfwv0candidate::Pt, gfwv0candidate::Eta, gfwv0candidate::Phi,
                  gfwv0candidate::Mass, gfwv0candidate::Species,
                  gfwv0candidate::AcceptanceMask, gfwv0candidate::SelectionMask);
using GfwV0Candidate = GfwV0Candidates::iterator;

namespace gfwtrack
{
DECLARE_SOA_INDEX_COLUMN(GfwCollision, gfwCollision); //! Parent derived collision
DECLARE_SOA_COLUMN(Pt, pt, float);                    //! pT (GeV/c)
DECLARE_SOA_COLUMN(Eta, eta, float);                  //! Pseudorapidity
DECLARE_SOA_COLUMN(Phi, phi, float);                  //! Azimuthal angle
DECLARE_SOA_COLUMN(HasTOF, hasTOF, bool);             //! Track has a TOF match
DECLARE_SOA_COLUMN(TrackSel, trackSel, uint64_t);     //! Track and PID bitmask, see TrackSelection

/// Track-quality bits occupy 0-13. TPC PID bits occupy 14-22 and TOF PID bits occupy 23-31.
/// Global-track, ITS-cluster, and ITS-chi2 requirements are applied by the producer and are not stored.
/// DCA bits are |DCA| <= nSigma times a pT-dependent shape.
/// A PID bit is set when low * scale < nSigma < up * scale.
/// Above the TOF pT cut, every PID bit stays unset when the track has no TOF match.
/// Within each detector, PidWindowBits covers π/K/p, followed by the tight window and then the loose window.
enum TrackSelection : uint64_t {
  kDCAxy = 1ULL << 0, //! |DCAxy| within the nominal nSigma times f_xy(pT)
  kDCAxyTight = 1ULL << 1,
  kDCAxyTighter = 1ULL << 2,
  kDCAz = 1ULL << 3, //! Const DCAz selection
  kDCAzTight = 1ULL << 4,
  kDCAzPtDep = 1ULL << 5, // |DCAz| within the nominal nSigma times f_z(pT)

  kTPCXrows = 1ULL << 6,
  kTPCXrowsTight = 1ULL << 7,
  kTPCXrowsLoose = 1ULL << 8,
  kTPCCls = 1ULL << 9,
  kTPCClsTight = 1ULL << 10,
  kTPCClsLoose = 1ULL << 11,
  kChi2TPC = 1ULL << 12,
  kChi2TPCLoose = 1ULL << 13,
  kChi2ITS = 1ULL << 14,
  kChi2ITSTight = 1ULL << 15,
  kITSCls = 1ULL << 16,
  kITSClsLoose = 1ULL << 17,

  // TPC PID selections: nominal, tight, then loose
  kTpcPi = 1ULL << 18,
  kTpcKa = 1ULL << 19,
  kTpcPr = 1ULL << 20,
  kTpcPiTight = 1ULL << 21,
  kTpcKaTight = 1ULL << 22,
  kTpcPrTight = 1ULL << 23,
  kTpcPiLoose = 1ULL << 24,
  kTpcKaLoose = 1ULL << 25,
  kTpcPrLoose = 1ULL << 26,
  // TOF PID selections: nominal, tight, then loose
  kTofPi = 1ULL << 27,
  kTofKa = 1ULL << 28,
  kTofPr = 1ULL << 29,
  kTofPiTight = 1ULL << 30,
  kTofKaTight = 1ULL << 31,
  kTofPrTight = 1ULL << 32,
  kTofPiLoose = 1ULL << 33,
  kTofKaLoose = 1ULL << 34,
  kTofPrLoose = 1ULL << 35
};

/// Quality bits corresponding to the default flowGfwV02 track filter plus trackSelected().
inline constexpr uint32_t NominalMask = static_cast<uint32_t>(kDCAxy | kDCAz | kTPCXrows | kTPCCls | kChi2TPC | kChi2ITS | kITSCls);
/// Loosest quality bits. Production can optionally require these while still leaving the nominal cuts free.
inline constexpr uint32_t LooseSkimMask = static_cast<uint32_t>(kTPCXrowsLoose | kTPCClsLoose | kChi2TPCLoose | kITSClsLoose);
/// Tracks that enter the multiplicity-correlation count. Global track is already required by the producer.
inline constexpr uint32_t MultCorrTrackMask = static_cast<uint32_t>(kDCAz | kChi2TPC | kChi2ITS | kITSCls);

inline constexpr int PidWindowBits = 3;
inline constexpr int PidWindowNominal = 0;
inline constexpr int PidWindowTight = 1;
inline constexpr int PidWindowLoose = 2;
} // namespace gfwtrack

DECLARE_SOA_TABLE(GfwTracks, "AOD", "GFWTRACK", //!
                  o2::soa::Index<>,
                  gfwtrack::GfwCollisionId,
                  gfwtrack::Pt, gfwtrack::Eta, gfwtrack::Phi,
                  gfwtrack::HasTOF, gfwtrack::TrackSel);
using GfwTrack = GfwTracks::iterator;

namespace gfwft0channel
{
DECLARE_SOA_INDEX_COLUMN(GfwCollision, gfwCollision); //! Parent derived collision
DECLARE_SOA_COLUMN(Side, side, uint8_t);              //! FT0 side: FT0C or FT0A
DECLARE_SOA_COLUMN(Channel, channel, uint16_t);       //! FT0 channel identifier
DECLARE_SOA_COLUMN(Amplitude, amplitude, float);      //! Channel amplitude used for correlations
DECLARE_SOA_COLUMN(Eta, eta, float);                  //! Channel pseudorapidity
DECLARE_SOA_COLUMN(Phi, phi, float);                  //! Channel azimuthal angle

enum DetectorSide : uint8_t {
  FT0C = 0,
  FT0A = 1
};
} // namespace gfwft0channel

DECLARE_SOA_TABLE(GfwFT0Channels, "AOD", "GFWFT0CH", //!
                  o2::soa::Index<>,
                  gfwft0channel::GfwCollisionId,
                  gfwft0channel::Side, gfwft0channel::Channel,
                  gfwft0channel::Amplitude, gfwft0channel::Eta,
                  gfwft0channel::Phi);
using GfwFT0Channel = GfwFT0Channels::iterator;

} // namespace o2::aod

#endif // PWGCF_GENERICFRAMEWORK_DATAMODEL_GFWDERIVED_H_
