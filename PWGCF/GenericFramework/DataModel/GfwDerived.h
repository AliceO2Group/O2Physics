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
  kNoSameBunchPileup = BIT(0),
  kIsGoodZvtxFT0vsPV = BIT(1),
  kNoCollInTimeRangeStandard = BIT(2),
  kNoCollInRofStandard = BIT(3),
  kNoHighMultCollInPrevRof = BIT(4),
  kIsVertexITSTPC = BIT(5),
  kIsGoodITSLayersAll = BIT(6),
  kNoTimeFrameBorder = BIT(7),
  kNoITSROFrameBorder = BIT(8),
  kOccupancy = BIT(9),    //! track occupancy is within the production threshold
  kNotTVXinTRD = BIT(10), //! collision is not a TRD-triggered TVX event
  kGoodVertex = BIT(11),  //! PV contributor and z-resolution quality
  kMultCorr = BIT(12),    //! multiplicity-correlation cut
  kVtxZ = BIT(13),        // Vertex selection
  kVtxZTight = BIT(14),
  kVtxZTighter = BIT(15)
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
  kNominal = BIT(0),
  kDaughterPID = BIT(1), //! Nominal GFW-track PID for both daughters
  kLifetimeTight = BIT(2),
  kLifetimeLoose = BIT(3),
  kArmPodTight = BIT(4),        //! K0 only
  kArmPodLoose = BIT(5),        //! K0 only
  kMassRejectionTight = BIT(6), //! Lambda and anti-Lambda only
  kMassRejectionLoose = BIT(7), //! Lambda and anti-Lambda only
  kCosPATight = BIT(8),
  kCosPALoose = BIT(9)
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
  kDCAxy = BIT(0), //! |DCAxy| within the nominal nSigma times f_xy(pT)
  kDCAxyTight = BIT(1),
  kDCAxyTighter = BIT(2),
  kDCAz = BIT(3), //! Const DCAz selection
  kDCAzTight = BIT(4),
  kDCAzPtDep = BIT(5), // |DCAz| within the nominal nSigma times f_z(pT)

  kTPCXrows = BIT(6),
  kTPCXrowsTight = BIT(7),
  kTPCXrowsLoose = BIT(8),
  kTPCCls = BIT(9),
  kTPCClsTight = BIT(10),
  kTPCClsLoose = BIT(11),
  kChi2TPC = BIT(12),
  kChi2TPCLoose = BIT(13),
  kChi2ITS = BIT(14),
  kChi2ITSTight = BIT(15),
  kITSCls = BIT(16),
  kITSClsLoose = BIT(17),

  // TPC PID selections: nominal, tight, then loose
  kTpcPi = BIT(18),
  kTpcKa = BIT(19),
  kTpcPr = BIT(20),
  kTpcPiTight = BIT(21),
  kTpcKaTight = BIT(22),
  kTpcPrTight = BIT(23),
  kTpcPiLoose = BIT(24),
  kTpcKaLoose = BIT(25),
  kTpcPrLoose = BIT(26),
  // TOF PID selections: nominal, tight, then loose
  kTofPi = BIT(27),
  kTofKa = BIT(28),
  kTofPr = BIT(29),
  kTofPiTight = BIT(30),
  kTofKaTight = BIT(31),
  kTofPrTight = BIT(32),
  kTofPiLoose = BIT(33),
  kTofKaLoose = BIT(34),
  kTofPrLoose = BIT(35)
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

} // namespace o2::aod

#endif // PWGCF_GENERICFRAMEWORK_DATAMODEL_GFWDERIVED_H_
