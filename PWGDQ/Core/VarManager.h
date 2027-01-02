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
//
/// \author Ionut Cristian Arsene  <iarsene@cern.ch, i.c.arsene@fys.uio.no>, Oslo
/// \brief Class to handle analysis variables
/// \file VarManager.h

#ifndef PWGDQ_CORE_VARMANAGER_H_
#define PWGDQ_CORE_VARMANAGER_H_

#ifndef HomogeneousField
#define HomogeneousField // o2-linter: disable=name/macro (name coming from KFParticle, not us, needed for KFParticle::SetField)
#endif

#include "PWGDQ/Core/DQConstants.h"
#include "PWGHF/Core/HfHelper.h"
#include "PWGUD/Core/UDHelpers.h"
#include "PWGUD/Core/UPCHelpers.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/CCDB/TriggerAliases.h"
#include "Common/Core/EventPlaneHelper.h"
#include "Common/Core/RecoDecay.h"
#include "Common/Core/fwdtrackUtilities.h"
#include "Common/Core/trackUtilities.h"

#include <CommonConstants/LHCConstants.h>
#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <DCAFitter/DCAFitterN.h>
#include <DCAFitter/FwdDCAFitterN.h>
#include <DataFormatsFIT/Triggers.h>
#include <DataFormatsParameters/GRPLHCIFData.h>
#include <DetectorsBase/MatLayerCylSet.h>
#include <DetectorsBase/Propagator.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/DataTypes.h>
#include <Framework/Logger.h>
#include <GPU/GPUROOTCartesianFwd.h>
#include <GlobalTracking/MatchGlobalFwd.h>
#include <MCHTracking/TrackExtrap.h>
#include <ReconstructionDataFormats/DCA.h>
#include <ReconstructionDataFormats/GlobalFwdTrack.h>
#include <ReconstructionDataFormats/Track.h>
#include <ReconstructionDataFormats/TrackFwd.h>
#include <ReconstructionDataFormats/TrackParametrizationWithError.h>
#include <ReconstructionDataFormats/Vertex.h>

#include <Math/GenVector/Boost.h>
#include <Math/GenVector/VectorUtil.h>
#include <Math/MatrixRepresentationsStatic.h>
#include <Math/SMatrix.h>
#include <Math/Vector3Dfwd.h>
#include <Math/Vector4D.h> // IWYU pragma: keep (do not replace with Math/Vector4Dfwd.h)
#include <Math/Vector4Dfwd.h>
#include <TObject.h>
#include <TPDGCode.h>
#include <TRandom.h>
#include <TString.h>

#include <KFPTrack.h>
#include <KFPVertex.h>
#include <KFParticle.h>

#include <Rtypes.h>
#include <RtypesCore.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <limits>
#include <map>
#include <tuple>
#include <utility>
#include <vector>

using SMatrix55 = ROOT::Math::SMatrix<double, o2::dqconstants::defaults::NumTrkCovParsNoX,
                                      o2::dqconstants::defaults::NumTrkCovParsNoX,
                                      ROOT::Math::MatRepSym<double, o2::dqconstants::defaults::NumTrkCovParsNoX>>;
using SMatrix5 = ROOT::Math::SVector<double, o2::dqconstants::defaults::NumTrkCovParsNoX>;
using Vec3D = ROOT::Math::SVector<double, o2::dqconstants::defaults::NumTrkComponents>;

//_________________________________________________________________________
class VarManager : public TObject
{
 public:
  // map the information contained in the objects passed to the Fill functions
  enum ObjTypes {
    // NOTE: Elements containing "Reduced" in their name refer strictly to skimmed data tables
    //       and the ones that don't refer to tables from the Framework data model or both models
    BC = BIT(0),
    Collision = BIT(1),
    CollisionCentRun2 = BIT(2),
    CollisionTimestamp = BIT(3),
    ReducedEvent = BIT(4),
    ReducedEventExtended = BIT(5),
    ReducedEventVtxCov = BIT(6),
    CollisionMC = BIT(7),
    ReducedEventMC = BIT(8),
    ReducedEventQvector = BIT(9),
    CollisionCent = BIT(10),
    CollisionMult = BIT(11),
    EventFilter = BIT(12),
    CollisionQvect = BIT(13),
    ReducedEventQvectorExtra = BIT(14),
    ReducedEventRefFlow = BIT(15),
    Zdc = BIT(16),
    ReducedZdc = BIT(17),
    CollisionMultExtra = BIT(18),
    ReducedEventMultExtra = BIT(19),
    CollisionQvectCentr = BIT(20),
    RapidityGapFilter = BIT(21),
    Fit = BIT(22),
    ReducedFit = BIT(23),
    Track = BIT(0),
    TrackCov = BIT(1),
    TrackExtra = BIT(2),
    TrackPID = BIT(3),      // used for basic PID properties (needed such that we can subscribe to a minimal set of PID tables): e,pi,K,p for TPC and TOF
    TrackPIDExtra = BIT(4), // extra PID information
    TrackDCA = BIT(5),
    TrackSelection = BIT(6),
    TrackV0Bits = BIT(7),
    ReducedTrack = BIT(8),
    ReducedTrackBarrel = BIT(9),
    ReducedTrackBarrelCov = BIT(10),
    ReducedTrackBarrelPID = BIT(11),
    Muon = BIT(12),
    MuonCov = BIT(13),
    ReducedMuon = BIT(14),
    ReducedMuonExtra = BIT(15),
    ReducedMuonCov = BIT(16),
    Pair = BIT(17), // TODO: check whether we really need the Pair member here
    AmbiTrack = BIT(18),
    AmbiMuon = BIT(19),
    DalitzBits = BIT(20),
    TrackTPCPID = BIT(21),
    TrackMFT = BIT(22),
    ReducedTrackCollInfo = BIT(23), // TODO: remove it once new reduced data tables are produced for dielectron with ReducedTracksBarrelInfo
    ReducedMuonCollInfo = BIT(24),  // TODO: remove it once new reduced data tables are produced for dielectron with ReducedTracksBarrelInfo
    MuonRealign = BIT(25),
    MuonCovRealign = BIT(26),
    MFTCov = BIT(27),
    TrackTOFService = BIT(28),
    ParticleMC = BIT(29),
    MuonDca = BIT(30),
    TrackEMCal = BIT(31) // NOTE: last free bit of the uint32 track fill maps; used both for aod::EMCALClusters and ReducedEMCals
  };

  enum PairCandidateType {
    // TODO: need to agree on a scheme to incorporate all various hypotheses (e.g. e - mu, jpsi - K+, Jpsi - pipi,...)
    kDecayToEE = 0,             // e.g. J/psi        -> e+ e-
    kDecayToMuMu,               // e.g. J/psi        -> mu+ mu-
    kDecayToPiPi,               // decay channel to pi+ pi-
    kDecayToKchKch,             // decay channel to K+ K-
    kDecayToPrAPr,              // decay channel to p+ p-
    kElectronMuon,              // e.g. Electron - muon correlations
    kBcToThreeMuons,            // e.g. Bc           -> mu+ mu- mu+
    kBtoJpsiEEK,                // e.g. B+           -> e+ e- K+
    kJpsiEEProton,              // e.g. Jpsi-proton correlation, Jpsi to e+e-
    kXtoJpsiPiPi,               // e.g. X(3872)      -> J/psi pi+ pi-
    kPsi2StoJpsiPiPi,           // e.g. Psi(2S)      -> J/psi pi+ pi-
    kChictoJpsiEE,              // e.g. Chi_c1      -> J/psi e+ e-
    kNonResonantToKpKmPiPi,     // e.g. J/psi -> K+ K- pi+ pi+
    kDstarToD0KPiPi,            // e.g. D*+ -> D0 pi+ -> K- pi+ pi+
    kTripleCandidateToEEPhoton, // e.g. chi_c   -> e+ e- photon or pi0 -> e+ e- photon
    kDecayToKPi,                // e.g. D0           -> K+ pi- or cc.
    kTripleCandidateToKPiPi,    // e.g. D+ -> K- pi+ pi+
    kTripleCandidateToPKPi,     // e.g. Lambda_c -> p K- pi+
    kJpsiHadronMass,            // using the real hadron mass
    kJpsiPionMass,              // treat the hadron as pion
    kDsToKKPi,                  // e.g. Ds+ -> K+ K- pi+ or cc.
    kDecayToPrPi,
    kNMaxCandidateTypes
  };

  enum BarrelTrackFilteringBits {
    kIsConversionLeg = 0,     // electron from conversions
    kIsK0sLeg = 1,            // pion from K0s
    kIsLambdaLeg = 2,         // proton or pion from Lambda
    kIsALambdaLeg = 3,        // proton or pion from anti-Lambda
    kIsOmegaLeg = 4,          // kaon from Omega baryon decay
    kDalitzBits = 5,          // first bit for Dalitz tagged tracks
    kBarrelUserCutsBits = 13, // first bit for user track cuts
    kIsTPCPostcalibrated = 63 // tracks were postcalibrated for the TPC PID
  };

  enum MuonTrackFilteringBits {
    kMuonUserCutsBits = 0, // first bit for user muon cuts
    kMuonIsPropagated = 7  // whether the muon was propagated already
  };

  enum EMCalClusterFilteringBits {
    kEMCalClusterIsMatched = 0,   // cluster has at least one matched track (from EMCALMatchedTracks)
    kEMCalClusterUserCutsBits = 1 // first bit for the user EMCal cluster selections
  };

  // NOLINTNEXTLINE(readability-enum-initial-value)
  enum Variables {
    kNothing = -1,
    // Run wise variables
    kRunNo = 0,
    kNRunWiseVariables,

    // Timeframe wise variables
    kTFNBCs = kNRunWiseVariables,
    kTFNCollisions,
    kTFNMCCollisions,
    kTFNTracks,
    kTFNMuons,
    kTFNMFTs,
    kNTFWiseVariables,

    // Event wise variables
    kTimestamp = kNTFWiseVariables,
    kTimeFromSOR, // Time since Start of Run (SOR) in minutes
    kCollisionTime,
    kCollisionTimeRes,
    kBC,
    kBCOrbit,
    kCollisionRandom, // random number generated per collision (if required, can be used to perform random selections at the collision level)
    kIsPhysicsSelection,
    kIsRCTSelected,
    kIsTVXTriggered,             // Is trigger TVX
    kIsNoTFBorder,               // No time frame border
    kIsNoITSROFBorder,           // No ITS read out frame border (from event selection)
    kIsNoITSROFBorderRecomputed, // No ITS read out frame border, computed here
    kIsNoSameBunch,              // No collisions with same T0 BC
    kIsGoodZvtxFT0vsPV,          // No collisions w/ difference between z_ {PV, tracks} and z_{PV FT0A-C}
    kIsVertexITSTPC,             // At least one ITS-TPC track
    kIsVertexTOFmatched,         // At least one TOF-matched track
    kIsSel8,                     // TVX in Run3 && No time frame border && No ITS read out frame border (from event selection)
    kIsGoodITSLayer3,            // number of inactive chips on ITS layer 3 is below maximum allowed value
    kIsGoodITSLayer0123,         // numbers of inactive chips on ITS layers 0-3 are below maximum allowed values
    kIsGoodITSLayersAll,         // numbers of inactive chips on all ITS layers are below maximum allowed values
    kIsTriggerZNAZNC,            // trigger ZNA && ZNC
    kIsINT7,
    kIsEMC7,
    kIsINT7inMUON,
    kIsMuonSingleLowPt7,
    kIsMuonSingleHighPt7,
    kIsMuonUnlikeLowPt7,
    kIsMuonLikeLowPt7,
    kIsCUP8,
    kIsCUP9,
    kIsMUP10,
    kIsMUP11,
    kVtxX,
    kVtxY,
    kVtxZ,
    kVtxNcontrib,
    kVtxNcontribReal,
    kMultNtrkGlobal,
    kMultCorrelationSigma,
    kVtxCovXX,
    kVtxCovXY,
    kVtxCovXZ,
    kVtxCovYY,
    kVtxCovYZ,
    kVtxCovZZ,
    kVtxChi2,
    kCentVZERO,
    kCentFT0C,
    kCentFT0A,
    kCentFT0M,
    kMultTPC,
    kMultFV0A,
    kMultFV0C,
    kMultFT0A,
    kMultFT0C,
    kMultFDDA,
    kMultFDDC,
    kMultZNA,
    kMultZNC,
    kMultTracklets,
    kMultDimuons,
    kMultAntiMuons,
    kMultMuons,
    kMultSingleMuons,
    kMultNTracksHasITS,
    kMultNTracksHasTPC,
    kMultNTracksHasTOF,
    kMultNTracksHasTRD,
    kMultNTracksITSOnly,
    kMultNTracksTPCOnly,
    kMultNTracksITSTPC,
    kMultNTracksPVeta1,
    kMultNTracksPVetaHalf,
    kTrackOccupancyInTimeRange,
    kFT0COccupancyInTimeRange,
    kNoCollInTimeRangeStandard,
    kMultAllTracksTPCOnly,
    kMultAllTracksITSTPC,
    kNTPCpileupContribA,
    kNTPCpileupContribC,
    kNTPCpileupZA,
    kNTPCpileupZC,
    kNTPCtracksInPast,
    kNTPCtracksInFuture,
    kNTPCcontribLongA,
    kNTPCcontribLongC,
    kNTPCmeanTimeLongA,
    kNTPCmeanTimeLongC,
    kNTPCmedianTimeLongA,
    kNTPCmedianTimeLongC,
    kNTPCcontribShortA,
    kNTPCcontribShortC,
    kNTPCmeanTimeShortA,
    kNTPCmeanTimeShortC,
    kNTPCmedianTimeShortA,
    kNTPCmedianTimeShortC,
    kTagHasCollisionInITSROF,
    kTagHasCollisionInPreviousITSROF,
    kTagHasCollisionInNextITSROF,
    kTagHasHadronicCollisionInITSROF,
    kTagHasHadronicCollisionInPreviousITSROF,
    kTagHasHadronicCollisionInNextITSROF,
    kDCAzBimodalityCoefficient,
    kDCAzMean,
    kDCAzRMS,
    kDCAzSkewness,
    kDCAzKurtosis,
    kDCAzBimodalityCoefficientBinned,
    kDCAzBimodalityCoefficientBinnedTrimmed1,
    kDCAzBimodalityCoefficientBinnedTrimmed2,
    kDCAzBimodalityCoefficientBinnedTrimmed3,
    kDCAzMeanBinnedTrimmed1,
    kDCAzMeanBinnedTrimmed2,
    kDCAzMeanBinnedTrimmed3,
    kDCAzRMSBinnedTrimmed1,
    kDCAzRMSBinnedTrimmed2,
    kDCAzRMSBinnedTrimmed3,
    kDCAzFracAbove100um,
    kDCAzFracAbove200um,
    kDCAzFracAbove500um,
    kDCAzFracAbove1mm,
    kDCAzFracAbove2mm,
    kDCAzFracAbove5mm,
    kDCAzFracAbove10mm,
    kDCAzNPeaks,
    kDCAzNPeaksTrimmed1,
    kDCAzNPeaksTrimmed2,
    kDCAzNPeaksTrimmed3,
    kMCEventGeneratorId,
    kMCEventSubGeneratorId,
    kMCVtxX,
    kMCVtxY,
    kMCVtxZ,
    kVtxDeltaX,
    kVtxDeltaY,
    kVtxDeltaZ,
    kVtxDeltaXYZ,
    kVtxMatchChi2,
    kMCEventTime,
    kMCEventWeight,
    kMCEventImpParam,
    kMCEventCentrFT0C,
    kMCEventPlaneAngle,
    kMultMCNParticlesEta10,
    kMultMCNParticlesEta08,
    kMultMCNParticlesEta05,
    kMultMCGlobalParticles,
    kQ1ZNAX,
    kQ1ZNAY,
    kQ1ZNCX,
    kQ1ZNCY,
    KIntercalibZNA,
    KIntercalibZNC,
    kQ1ZNACXX,
    kQ1ZNACYY,
    kQ1ZNACYX,
    kQ1ZNACXY,
    kQ1X0A, // q-vector (e.g. from TPC) with x component (harmonic 1 and power 0), sub-event A
    kQ1Y0A, // q-vector (e.g. from TPC) with y component (harmonic 1 and power 0), sub-event A
    kQ1X0B,
    kQ1Y0B,
    kQ1X0C,
    kQ1Y0C,
    kQ2X0A,    // q-vector (e.g. from TPC) with x component (harmonic 2 and power 0), sub-event A
    kQ2Y0A,    // q-vector (e.g. from TPC) with y component (harmonic 2 and power 0), sub-event A
    kQ2X0APOS, // q-vector (e.g. from TPC) with x component (harmonic 2 and power 1), Pos. TPC
    kQ2Y0APOS, // q-vector (e.g. from TPC) with y component (harmonic 2 and power 1), Pos. TPC
    kQ2X0ANEG, // q-vector (e.g. from TPC) with x component (harmonic 2 and power 1), Neg. TPC
    kQ2Y0ANEG, // q-vector (e.g. from TPC) with y component (harmonic 2 and power 1), Neg. TPC
    kQ2X0B,
    kQ2Y0B,
    kQ2X0C,
    kQ2Y0C,
    kQ2YYAB,
    kQ2XXAB,
    kQ2XYAB,
    kQ2YXAB,
    kQ2YYAC,
    kQ2XXAC,
    kQ2XYAC,
    kQ2YXAC,
    kQ2YYBC,
    kQ2XXBC,
    kQ2XYBC,
    kQ2YXBC,
    kMultA,    // Multiplicity of the sub-event A
    kMultAPOS, // Multiplicity of the sub-event A
    kMultANEG, // Multiplicity of the sub-event A
    kMultA1,
    kMultA2,
    kNnorm,
    kMultB,
    kMultC,
    kQ3X0A, // q-vector (e.g. from TPC) with x component (harmonic 3 and power 0), sub-event A
    kQ3Y0A, // q-vector (e.g. from TPC) with y component (harmonic 3 and power 0), sub-event A
    kQ3X0B,
    kQ3Y0B,
    kQ3X0C,
    kQ3Y0C,
    kQ4X0A, // q-vector (e.g. from TPC) with x component (harmonic 4 and power 0), sub-event A
    kQ4Y0A, // q-vector (e.g. from TPC) with y component (harmonic 4 and power 0), sub-event A
    kQ4X0B,
    kQ4Y0B,
    kQ4X0C,
    kQ4Y0C,
    kR2SP_AB,
    kR2SP_AC,
    kR2SP_BC,
    kWR2SP_AB,
    kWR2SP_AC,
    kWR2SP_BC,
    kR2SP_AB_Im,
    kR2SP_AC_Im,
    kR2SP_BC_Im,
    kWR2SP_AB_Im,
    kWR2SP_AC_Im,
    kWR2SP_BC_Im,
    kR2SP_FT0CTPCPOS,
    kR2SP_FT0CTPCNEG,
    kR2SP_FT0ATPCPOS,
    kR2SP_FT0ATPCNEG,
    kR2SP_FT0MTPCPOS,
    kR2SP_FT0MTPCNEG,
    kR2SP_FV0ATPCPOS,
    kR2SP_FV0ATPCNEG,
    kR3SP,
    kR2EP_AB,
    kR2EP_AC,
    kR2EP_BC,
    kWR2EP_AB,
    kWR2EP_AC,
    kWR2EP_BC,
    kR2EP_AB_Im,
    kR2EP_AC_Im,
    kR2EP_BC_Im,
    kWR2EP_AB_Im,
    kWR2EP_AC_Im,
    kWR2EP_BC_Im,
    kR2EP_FT0CTPCPOS,
    kR2EP_FT0CTPCNEG,
    kR2EP_FT0ATPCPOS,
    kR2EP_FT0ATPCNEG,
    kR2EP_FT0MTPCPOS,
    kR2EP_FT0MTPCNEG,
    kR2EP_FV0ATPCPOS,
    kR2EP_FV0ATPCNEG,
    kR3EP,
    kIsDoubleGap,  // Double rapidity gap
    kIsSingleGapA, // Rapidity gap on side A
    kIsSingleGapC, // Rapidity gap on side C
    kIsSingleGap,  // Rapidity gap on either side
    kIsNoGap,      // No rapidity gap
    kIsITSUPCMode, // UPC mode used for event
    kTwoEvPosZ1,   // vtx-z for collision 1 in two events correlations
    kTwoEvPosZ2,   // vtx-z for collision 2 in two events correlations
    kTwoEvPosR1,   // vtx-R for collision 1 in two events correlations
    kTwoEvPosR2,
    kTwoEvCentFT0C1,
    kTwoEvCentFT0C2,
    kTwoEvPVcontrib1, // n-contributors for collision 1 in two events correlations
    kTwoEvPVcontrib2,
    kTwoEvDeltaZ, // distance in z between collisions
    kTwoEvDeltaX, // distance in x between collisions
    kTwoEvDeltaY, // distance in y between collisions
    kTwoEvDeltaR, // distance in (x,y) plane between collisions
    kEnergyCommonZNA,
    kEnergyCommonZNC,
    kEnergyCommonZPA,
    kEnergyCommonZPC,
    kEnergyZNA1,
    kEnergyZNA2,
    kEnergyZNA3,
    kEnergyZNA4,
    kEnergyZNC1,
    kEnergyZNC2,
    kEnergyZNC3,
    kEnergyZNC4,
    kTimeZNA,
    kTimeZNC,
    kTimeZPA,
    kTimeZPC,
    kQ2X0A1,
    kQ2X0A2,
    kQ2Y0A1,
    kQ2Y0A2,
    kQ2X0B1,
    kQ2X0B2,
    kQ2Y0B1,
    kQ2Y0B2,
    kQ2X0C1,
    kQ2X0C2,
    kQ2Y0C1,
    kQ2Y0C2,
    kU2Q2Ev1,
    kU2Q2Ev2,
    kCos2DeltaPhiEv1,
    kCos2DeltaPhiEv2,
    kV2SP1,
    kV2SP2,
    kV2EP1,
    kV2EP2,
    kV2ME_SP,
    kV2ME_EP,
    kWV2ME_SP,
    kWV2ME_EP,
    kTwoR2SP1,             // Scalar product resolution of event1 for ME technique
    kTwoR2SP2,             // Scalar product resolution of event2 for ME technique
    kTwoR2EP1,             // Event plane resolution of event2 for ME technique
    kTwoR2EP2,             // Event plane resolution of event2 for ME technique
    kDeltaPhiME_TPC,       // Delta phi of VM to TPC event plane for ME technique
    kDeltaPhiME_FT0C,      // Delta phi of VM to FT0C event plane for ME technique
    kDeltaPhiME_FT0A,      // Delta phi of VM to FT0A event plane for ME technique
    kCos2DeltaPhiME_TPC,   // Cos(2*Delta phi) of VM to TPC event plane for ME technique
    kCos2DeltaPhiME_FT0C,  // Cos(2*Delta phi) of VM to FT0C event plane for ME technique
    kCos2DeltaPhiME_FT0A,  // Cos(2*Delta phi) of VM to FT0A event plane for ME technique
    kA2EPME_TPC,           // A2 of VM to TPC event plane for ME technique
    kA2EPME_FT0C,          // A2 of VM to FT0C event plane for ME technique
    kA2EPME_FT0A,          // A2 of VM to FT0A event plane for ME technique
    kNPairsPerEvent,       // number of pairs per event in same-event or mixed-event pairing
    kNSelTracksForPairing, // number of tracks in the event passing the pairing track filter (barrel); in ME = that of the first event
    kInteractionRate,
    kMuPerBc,

    // Variables for event mixing with cumulant
    kV22m,
    kV24m,
    kV22p,
    kV24p,
    kV22ME,
    kV24ME,
    kWV22ME,
    kWV24ME,
    kNEventWiseVariables,

    // Basic track/muon/pair wise variables
    kX = kNEventWiseVariables,
    kY,
    kZ,
    kPt,
    kSignedPt,
    kInvPt,
    kEta,
    kTgl,
    kPhi,
    kP,
    kPx,
    kPy,
    kPz,
    kRap,
    kMass,
    kCharge,
    kNBasicTrackVariables,
    kUsedKF,
    kKFMass,
    kKFMassGeoTop,

    kPt1,
    kP1,
    kEta1,
    kPhi1,
    kCharge1,
    kDCAxy1,
    kDCAz1,
    kDCAxyOverSig1,
    kDCAzOverSig1,
    kITSclusterMap1,
    kTPCnSigmaEl1,
    kPin_leg1,
    kTPCnSigmaKa_leg1,
    kPin_leg2,
    kPt2,
    kP2,
    kEta2,
    kPhi2,
    kCharge2,
    kDCAxy2,
    kDCAz2,
    kDCAxyOverSig2,
    kDCAzOverSig2,
    kITSclusterMap2,
    kTPCnSigmaEl2,
    kPt3,
    kP3,
    kEta3,
    kPhi3,
    kCharge3,
    kDCAxy3,
    kDCAz3,

    // Barrel track variables
    kPin,
    kSignedPin,
    kLocalSectorPhi,
    kTOFExpMom,
    kTrackTime,
    kTrackTimeRes,
    kTrackTimeResRelative,
    kTrackAssocDeltaTime,     // track time - time of the associated collision (BC offset included), ns
    kTrackAssocTimeThreshold, // time-compatibility threshold of the track-to-collision associator (margin included), ns
    kTrackAssocDeltaTimeNorm, // |kTrackAssocDeltaTime| / kTrackAssocTimeThreshold; < 1 means the association is time compatible
    kDetectorMap,
    kHasITS,
    kHasTRD,
    kHasTOF,
    kHasTPC,
    kIsGlobalTrack,
    kIsGlobalTrackSDD,
    kIsITSrefit,
    kIsSPDany,
    kIsSPDfirst,
    kIsSPDboth,
    kIsITSibAny,
    kIsITSibFirst,
    kIsITSibAll,
    kITSncls,
    kITSchi2,
    kITSlayerHit,
    kITSmeanClsSize,
    kIsTPCrefit,
    kTPCncls,
    kITSClusterMap,
    kTPCnclsCR,
    kTPCnCRoverFindCls,
    kTPCchi2,
    kTPCFractionSharedCls,
    kTPCsignal,
    kPhiTPCOuter,
    kTrackIsInsideTPCModule,
    kTRDsignal,
    kTRDPattern,
    kTOFbeta,
    kTrackLength,
    kTrackDCAxy,
    kTrackDCAxyProng1,
    kTrackDCAxyProng2,
    kTrackDCAz,
    kTrackDCAzProng1,
    kTrackDCAzProng2,
    kTrackDCAsigXY,
    kTrackDCAsigZ,
    kTrackDCAresXY,
    kTrackDCAresZ,
    kIsGoldenChi2,
    kTrackCYY,
    kTrackCZZ,
    kTrackCSnpSnp,
    kTrackCTglTgl,
    kTrackC1Pt21Pt2,
    kTPCnSigmaEl,
    kTPCnSigmaMu,
    kTPCnSigmaPi,
    kTPCnSigmaKa,
    kTPCnSigmaPr,
    kTPCnSigmaEl_Corr,
    kTPCnSigmaPi_Corr,
    kTPCnSigmaKa_Corr,
    kTPCnSigmaPr_Corr,
    kTOFnSigmaEl,
    kTOFnSigmaMu,
    kTOFnSigmaPi,
    kTOFnSigmaKa,
    kTOFnSigmaPr,
    kTrackTimeResIsRange, // Gaussian or range (see Framework/DataTypes)
    kPVContributor,
    kOrphanTrack,
    kIsAmbiguous,
    kIsLegFromGamma,
    kIsLegFromK0S,
    kIsLegFromLambda,
    kIsLegFromAntiLambda,
    kIsLegFromOmega,
    kIsProtonFromLambdaAndAntiLambda,
    kIsDalitzLeg,
    kBarrelNAssocsInBunch = kIsDalitzLeg + o2::dqconstants::defaults::NumDalitzSelections,
    kBarrelNAssocsOutOfBunch,
    kEMCalEnergy,
    kEMCalCoreEnergy,
    kEMCalRawEnergy,
    kEMCalEta,
    kEMCalPhi,
    kEMCalM02,
    kEMCalM20,
    kEMCalNCells,
    kEMCalTime,
    kEMCalIsExotic,
    kEMCalDistanceToBadChannel,
    kEMCalNLM, // number of local maxima of the EMCal cluster
    kEMCalDefinition,
    kEMCalEoverP,
    kEMCalMatchDeltaEta, // eta residual of the matched EMCal cluster w.r.t. the track
    kEMCalMatchDeltaPhi, // phi residual of the matched EMCal cluster w.r.t. the track
    kNBarrelTrackVariables,

    // Muon track variables
    kMuonNClusters = kNBarrelTrackVariables,
    kMuonPDca,
    kMuonRAtAbsorberEnd,
    kMCHBitMap,
    kMuonChi2,
    kMuonChi2MatchMCHMID,
    kMuonChi2MatchMCHMFT,
    kMuonMatchScoreMCHMFT,
    kMuonCXX,
    kMuonCXY,
    kMuonCYY,
    kMuonCPhiX,
    kMuonCPhiY,
    kMuonCPhiPhi,
    kMuonCTglX,
    kMuonCTglY,
    kMuonCTglPhi,
    kMuonCTglTgl,
    kMuonC1Pt2X,
    kMuonC1Pt2Y,
    kMuonC1Pt2Phi,
    kMuonC1Pt2Tgl,
    kMuonC1Pt21Pt2,
    kMuonTrackType,
    kMuonDCAx,
    kMuonDCAy,
    kMuonTime,
    kMuonTimeRes,
    kMftNClusters,
    kMftClusterSize,
    kMftMeanClusterSize,
    kMuonNAssocsInBunch,
    kMuonNAssocsOutOfBunch,
    kNMuonTrackVariables,

    // MC particle variables
    kMCPdgCode,
    kMCParticleWeight,
    kMCPx,
    kMCPy,
    kMCPz,
    kMCMass,
    kMCE,
    kMCVx,
    kMCVy,
    kMCVz,
    kMCPt,
    kMCPhi,
    kMCEta,
    kMCY,
    kMCParticleGeneratorId,
    kNMCParticleVariables,
    kMCHadronPdgCode,
    kMCCosTheta,
    kMCJpsiPt,
    kMCAccweight,
    kMCCosChi,
    kMCdeltaphi,
    kMCdeltaeta,
    kMCHadronPt,
    kMCHadronEta,
    kMCHadronPhi,
    kMCWeight,
    kMCCosChi_randomPhi_toward,
    kMCWeight_randomPhi_toward,
    kMCCosChi_randomPhi_away,
    kMCWeight_randomPhi_away,
    kMCCosChi_randomPhi_trans,
    kMCWeight_randomPhi_trans,
    kMCdeltaphi_randomPhi_toward,
    kMCdeltaphi_randomPhi_away,
    kMCdeltaphi_randomPhi_trans,
    kMCHadronpt_randomPhi_trans,
    kMCWeight_before,
    kMCEWeight_before,
    kMCCosChi_gen,
    kMCWeight_gen,
    kMCdeltaeta_gen,
    kMCCosChi_rec,
    kMCWeight_rec,
    kMCdeltaeta_rec,
    kMCCosChi_randomPhi_trans_rec,
    kMCWeight_randomPhi_trans_rec,
    kMCCosChi_randomPhi_trans_gen,
    kMCWeight_randomPhi_trans_gen,

    // MC mother particle variables
    kMCMotherPdgCode,

    // MC pair variables
    kMCPt1,
    kMCEta1,
    kMCP1,
    kMCPt2,
    kMCEta2,
    kMCP2,
    kMCCosThetaHE,
    kMCPhiHE,
    kMCPhiTildeHE,
    kMCCosThetaCS,
    kMCPhiCS,
    kMCPhiTildeCS,
    kMCCosThetaGJB1,
    kMCPhiGJB1,
    kMCPhiTildeGJB1,
    kMCCosThetaGJB2,
    kMCPhiGJB2,
    kMCPhiTildeGJB2,
    kMCCosThetaPP,
    kMCPhiPP,
    kMCPhiTildePP,
    kMCCosThetaRM,
    kMCCosThetaStar,

    // Pair variables
    kCandidateId,
    kPairType,
    kVertexingLxy,
    kVertexingLxyErr,
    kVertexingPseudoCTau,
    kVertexingLxyz,
    kVertexingLxyzErr,
    kMCVertexingLxy,
    kMCVertexingLxyz,
    kMCLxyExpected,
    kMCLxyzExpected,
    kVertexingLz,
    kVertexingLzErr,
    kMCVertexingLz,
    kVertexingTauxy,
    kVertexingTauxyErr,
    kMCVertexingTauxy,
    kVertexingLzProjected,
    kVertexingLxyProjected,
    kVertexingLxyProjectedRecalculatePV,
    kVertexingLxyzProjected,
    kMCVertexingLzProjected,
    kMCVertexingLxyProjected,
    kMCVertexingLxyzProjected,
    kVertexingTauzProjected,
    kVertexingTauxyProjected,
    kVertexingTauxyProjectedPoleJPsiMass,
    kVertexingTauxyProjectedPoleJPsiMassRecalculatePV,
    kVertexingTauxyProjectedNs,
    kVertexingTauxyzProjected,
    kMCVertexingTauzProjected,
    kMCVertexingTauxyProjected,
    kMCVertexingTauxyProjectedNs,
    kMCVertexingTauxyzProjected,
    kMCCosPointingAngle,
    kVertexingTauz,
    kMCVertexingTauz,
    kVertexingTauzErr,
    kVertexingPz,
    kVertexingSV,
    kVertexingProcCode,
    kVertexingChi2PCA,
    kCosThetaHE,
    kPhiHE,
    kPhiTildeHE,
    kCosThetaCS,
    kPhiCS,
    kPhiTildeCS,
    kCosThetaGJB1,
    kPhiGJB1,
    kPhiTildeGJB1,
    kCosThetaGJB2,
    kPhiGJB2,
    kPhiTildeGJB2,
    kCosThetaPP,
    kPhiPP,
    kPhiTildePP,
    kCosThetaRM,
    kCosThetaStarTPC,
    kCosThetaStarFT0A,
    kCosThetaStarFT0C,
    kAbsCosThetaStarFT0C,
    kCos2ThetaStarFT0C,
    kDeltaPhiPairFT0C,
    kCosThetaStarRandom,
    kAbsCosThetaStarRandom,
    kCos2ThetaStarRandom,
    kDeltaPhiPairRandom,
    kCosPhiVP,
    kPhiVP,
    kDeltaPhiPair2,
    kDeltaEtaPair2,
    kPsiPair,
    kDeltaPhi_TPC,
    kDeltaPhi_FT0A,
    kDeltaPhi_FT0C,
    kCos2DeltaPhi_TPC,
    kCos2DeltaPhi_FT0A,
    kCos2DeltaPhi_FT0C,
    kDeltaPhi_Random,
    kDeltaPhi_MC,
    kCos2DeltaPhi_Random,
    kCos2DeltaPhi_MC,
    kDeltaPhiPP_Random,
    kDeltaPhiPP_MC,
    kCos2DeltaPhiPP_Random,
    kCos2DeltaPhiPP_MC,
    kNullA2,
    kInfA2,
    kSel1, // if track1 is used in TPC Q vector calculation
    kSel2, // if track2 is used in TPC Q vector calculation
    kDeltaPhiPair,
    kOpeningAngle,
    kQuadDCAabsXY,
    kQuadDCAsigXY,
    kQuadDCAabsZ,
    kQuadDCAsigZ,
    kQuadDCAsigXYZ,
    kSignQuadDCAsigXY,
    kCosPointingAngle,
    kVertexingImpactParameter,
    kDCADaughters,
    kDCAResolution,
    kDCASignificance,
    kLxySignificance,
    kImpParXYJpsi,
    kImpParXYK,
    kDCATrackProd,
    kDCATrackVtxProd,
    kV2SP,
    kV2EP, // Psi2A
    kV2EP_FT0C,
    kV2EP_FT0A,
    kA2EP_TPC,
    kA2EP_FT0A,
    kA2EP_FT0C,
    kWV2SP,
    kWV2EP,
    kU2Q2,
    kU2Q2POS,
    kU2Q2NEG,
    kU2Q2FT0A, // New U2Q2-variable for FT0A
    kU2Q2FT0C, // New U2Q2-variable for FT0C
    kU3Q3,
    kQ42XA,
    kQ42YA,
    kQ23XA,
    kQ23YA,
    kS11A,
    kS12A,
    kS13A,
    kS31A,
    kM11REF,
    kM11REFetagap,
    kM01POI,
    kM1111REF,
    kM11M1111REF,
    kM11M1111REFoverMp,
    kM01M0111POIoverMp,
    kM0111POI,
    kCORR2REF,
    kCORR2REFbydimuons,
    kCORR2REFbysinglemu,
    kCORR2REFetagap,
    kCORR2POI,
    kCORR2POICORR4POI,
    kCORR2REFCORR4POI,
    kCORR2REFCORR2POI,
    kM01M0111overMp,
    kM11M0111overMp,
    kM11M01overMp,
    kCORR2CORR4REF,
    kCORR4REF,
    kCORR4REFbydimuons,
    kCORR4REFbysinglemu,
    kCORR4POI,
    kM11REFoverMp,
    kM01POIoverMp,
    kM1111REFoverMp,
    kM0111POIoverMp,
    kCORR2POIMp,
    kCORR4POIMp,
    kM01POIplus,
    kM0111POIplus,
    kM01POIminus,
    kM0111POIminus,
    kM01POIsingle,
    kM0111POIsingle,
    kM01POIoverMpminus,
    kM01POIoverMpplus,
    kM01POIoverMpsingle,
    kM01POIoverMpmoins,
    kM0111POIoverMpminus,
    kM0111POIoverMpplus,
    kM0111POIoverMpsingle,
    kCORR2POIplus,
    kCORR2POIminus,
    kCORR2POIsingle,
    kCORR4POIplus,
    kCORR4POIminus,
    kCORR4POIsingle,
    kM11REFoverMpplus,
    kM1111REFoverMpplus,
    kM11REFoverMpminus,
    kM1111REFoverMpminus,
    kM11REFoverMpsingle,
    kM1111REFoverMpsingle,
    kM01POIME,
    kMultDimuonsME,
    kM0111POIME,
    kCORR2POIME,
    kCORR4POIME,
    kM01POIoverMpME,
    kM0111POIoverMpME,
    kM11REFoverMpME,
    kM1111REFoverMpME,
    kCORR2REFbydimuonsME,
    kCORR4REFbydimuonsME,
    kR2SP,
    kR2EP,
    kPsi2A,
    kPsi2APOS,
    kPsi2ANEG,
    kPsi2B,
    kPsi2C,
    kRandomPsi2,
    kCos2DeltaPhi,
    kCos2DeltaPhiPOS,
    kCos2DeltaPhiNEG,
    kCos2DeltaPhiMu1, // cos(phi - phi1) for muon1
    kCos2DeltaPhiMu2, ////cos(phi - phi2) for muon2
    kCos3DeltaPhi,
    kDeltaPtotTracks,
    kVertexingLxyOverErr,
    kVertexingLzOverErr,
    kVertexingLxyzOverErr,
    kKFTrack0DCAxyz,
    kKFTrack1DCAxyz,
    kKFTracksDCAxyzMax,
    kKFDCAxyzBetweenProngs,
    kKFTrack0DCAxy,
    kKFTrack1DCAxy,
    kKFTracksDCAxyMax,
    kKFDCAxyBetweenProngs,
    kKFTrack0DeviationFromPV,
    kKFTrack1DeviationFromPV,
    kKFTrack0DeviationxyFromPV,
    kKFTrack1DeviationxyFromPV,
    kKFChi2OverNDFGeo,
    kKFNContributorsPV,
    kKFCosPA,
    kKFChi2OverNDFGeoTop,
    kKFJpsiDCAxyz,
    kKFJpsiDCAxy,
    kKFPairDeviationFromPV,
    kKFPairDeviationxyFromPV,
    kS12,
    kS13,
    kS23,
    kPairEfficiency,
    kPairWeight,
    kNPairVariables,

    // Candidate-track correlation variables
    kPairMass,
    kPairMassDau,
    kMassDau,
    kPairPt,
    kPairPtDau,
    kPairEta,
    kPairRap,
    kPairPhi,
    kPairPhiv,
    kDeltaEta,
    kDeltaPhi,
    kDeltaPhiSym,
    kNCorrelationVariables,
    kDileptonHadronKstar,
    kCosChi,
    kEtaDau,
    kPhiDau,
    kWeight,
    kECWeight,
    kPtDau,
    kCosTheta,
    kEWeight_before,
    kWeight_before,
    kCosChi_randomPhi_trans,
    kCosChi_randomPhi_toward,
    kCosChi_randomPhi_away,
    kWeight_randomPhi_trans,
    kWeight_randomPhi_toward,
    kWeight_randomPhi_away,
    kdeltaphi_randomPhi_trans,
    kdeltaphi_randomPhi_toward,
    kdeltaphi_randomPhi_away,
    kdileptonmass,
    kPtDau_randomPhi_trans,

    // Dilepton-track-track variables
    kQuadMass,
    kQuadDefaultDileptonMass,
    kQuadPt,
    kQuadEta,
    kQuadPhi,
    kCosthetaDileptonDitrack,
    kDitrackMass,
    kDitrackPt,
    kQ,
    kDeltaR1,
    kDeltaR2,
    kDeltaR,
    kVertexingQuadProcCode,
    kDeltaRLeptonTrackMin,
    kDeltaRLeptonTrackMax,
    kDeltaPhiDileptonDitrack,
    kPtBalanceDileptonDitrack,
    kCosThetaDileptonQuadHelicity,
    kCosThetaTrackDitrackHelicity,
    kPhiDecayPlanes,
    kCosOpenDileptonTrackMax,
    kCosOpenDileptonTrackMin,
    kCosOpenTracksQuadRest,

    // DQ-HF correlation variables
    kMassCharmHadron,
    kPtCharmHadron,
    kRapCharmHadron,
    kPhiCharmHadron,
    kBdtCharmHadron,

    // Resolution variables
    kDeltaPt,
    kPtResolution,
    kEtaResolution,

    // Index used to scan bit maps
    kBitMapIndex,

    // deltaMass = kPairMass - kPairMassDau
    kDeltaMass,
    // deltaMass_jpsi = kPairMass - kPairMassDau +3.096900
    kDeltaMass_jpsi,

    // BDT score
    kBdtBackground,
    kBdtPrompt,
    kBdtNonprompt,

    // FIT detector variables
    kAmplitudeFT0A,
    kAmplitudeFT0C,
    kAmplitudeFT0M,
    kTimeFT0A,
    kTimeFT0C,
    kTriggerMaskFT0,
    kFT0OrA,
    kFT0OrC,
    kAmplitudeFDDA,
    kAmplitudeFDDC,
    kTimeFDDA,
    kTimeFDDC,
    kTriggerMaskFDD,
    kAmplitudeFV0A,
    kTimeFV0A,
    kTriggerMaskFV0A,
    kBBFT0Apf,
    kBGFT0Apf,
    kBBFT0Cpf,
    kBGFT0Cpf,
    kBBFV0Apf,
    kBGFV0Apf,
    kBBFDDApf,
    kBGFDDApf,
    kBBFDDCpf,
    kBGFDDCpf,
    kNFiredChannelsFT0A,
    kNFiredChannelsFT0C,
    kNFiredChannelsFV0A,

    // ALICE 3 Variables
    kMultDensity,
    kCent,
    kMultPV,
    kMultPVeta1,
    kMultPVetaHalf,
    kMultGlobalTracks,
    kMultGlobalTracksPV,
    kMultMCNParticlesAll,
    kMultMCNParticlesEta25,
    kMultMCNParticlesEta125,
    kMultMCNParticlesEta09,
    kIsReconstructed,
    kNSiliconHits,
    kNTPCHits,
    kOTTOTSignal,
    kOTnSigmaEl,
    kOTnSigmaMu,
    kOTnSigmaPi,
    kOTnSigmaKa,
    kOTnSigmaPr,
    kOTnSigmaDe,
    kOTnSigmaTr,
    kOTnSigmaHe3,
    kOTnSigmaAl,
    kHasRICHSig,
    kHasRICHSigInGas,
    kHasRICHSigEl,
    kHasRICHSigMu,
    kHasRICHSigPi,
    kHasRICHSigKa,
    kHasRICHSigPr,
    kHasRICHSigDe,
    kHasRICHSigTr,
    kHasRICHSigHe3,
    kHasRICHSigAl,
    kRICHnSigmaEl,
    kRICHnSigmaMu,
    kRICHnSigmaPi,
    kRICHnSigmaKa,
    kRICHnSigmaPr,
    kRICHnSigmaDe,
    kRICHnSigmaTr,
    kRICHnSigmaHe3,
    kRICHnSigmaAl,
    kTOFEventTime,
    kTOFEventTimeErr,
    kiTOFBeta,
    koTOFBeta,
    kOuterTOFnSigmaEl,
    kOuterTOFnSigmaMu,
    kOuterTOFnSigmaPi,
    kOuterTOFnSigmaKa,
    kOuterTOFnSigmaPr,
    kOuterTOFnSigmaDe,
    kOuterTOFnSigmaTr,
    kOuterTOFnSigmaHe3,
    kOuterTOFnSigmaAl,
    kInnerTOFnSigmaEl,
    kInnerTOFnSigmaMu,
    kInnerTOFnSigmaPi,
    kInnerTOFnSigmaKa,
    kInnerTOFnSigmaPr,
    kInnerTOFnSigmaDe,
    kInnerTOFnSigmaTr,
    kInnerTOFnSigmaHe3,
    kInnerTOFnSigmaAl,
    kRICHSeparationKPi,
    kRICHSeparationKPr,
    kRICHSeparationKEl,
    kRICHSeparationPiPr,
    kRICHSeparationPiEl,
    kRICHSeparationPrEl,
    kInnerTOFSeparationKPi,
    kInnerTOFSeparationKPr,
    kInnerTOFSeparationKEl,
    kInnerTOFSeparationPiPr,
    kInnerTOFSeparationPiEl,
    kInnerTOFSeparationPrEl,
    kOuterTOFSeparationKPi,
    kOuterTOFSeparationKPr,
    kOuterTOFSeparationKEl,
    kOuterTOFSeparationPiPr,
    kOuterTOFSeparationPiEl,
    kOuterTOFSeparationPrEl,
    kA3Variables,

    kNVars
  }; // end of Variables enumeration

  enum CalibObjects {
    kTPCElectronMean = 0,
    kTPCElectronSigma,
    kTPCElectronStatus,
    kTPCPionMean,
    kTPCPionSigma,
    kTPCPionStatus,
    kTPCKaonMean,
    kTPCKaonSigma,
    kTPCKaonStatus,
    kTPCProtonMean,
    kTPCProtonSigma,
    kTPCProtonStatus,
    kNCalibObjects
  };

  enum EfficiencyType {
    kNone = 0,
    kPairPtCentFT0cCosThetaStarFT0c,
    kPairPtCentFT0cCosThetaStarRandom,
    // A2 efficiency types
    kLegEtaCentFT0C,
    // Add more efficiency types as needed
    kNEfficiencyTypes
  };

  enum DileptonCharmHadronTypes {
    kJPsi = 0,
    kD0ToPiK,
    kD0barToKPi,
    kDplusToPiKPi
  };

  enum EventFilters {
    kDoubleGap = 0,
    kSingleGapA,
    kSingleGapC,
    kITSUPCMode
  };

  enum MuonExtrapolation {
    // Index used to set different options for Muon propagation
    kToVertex = 0, // propagtion to vertex by default
    kToDCA,
    kToRabs,
    kToMatching
  };

  enum EventTagBits {
    kDifferentBCFound = 0,
    kZorroSelected,
    kHasCollisionInITSROF,
    kHasCollisionInPreviousITSROF,
    kHasCollisionInNextITSROF,
    kHasHadronicCollisionInITSROF,
    kHasHadronicCollisionInPreviousITSROF,
    kHasHadronicCollisionInNextITSROF,
    kUPCDoubleGap = 56,
    kUPCSingleGapA,
    kUPCSingleGapC,
    kUPCITSUPCMode,
    kNEventTagBits
  };

  struct OccupancyEstimators {
    std::map<int32_t, float> oMeanTimeShortA;
    std::map<int32_t, float> oMeanTimeShortC;
    std::map<int32_t, float> oMeanTimeLongA;
    std::map<int32_t, float> oMeanTimeLongC;
    std::map<int32_t, float> oMedianTimeShortA;
    std::map<int32_t, float> oMedianTimeShortC;
    std::map<int32_t, float> oMedianTimeLongA;
    std::map<int32_t, float> oMedianTimeLongC;
    std::map<int32_t, int> oContribShortA;
    std::map<int32_t, int> oContribShortC;
    std::map<int32_t, int> oContribLongA;
    std::map<int32_t, int> oContribLongC;
    std::map<int32_t, uint64_t> oITSROFinTF;
    int nOrbitsPerTF = 0;
  };

  struct CollisionMergingTag {
    std::map<int32_t, float> bimodalityCoeffDCAz;               // Bimodality coefficient of the DCAz distribution of tracks associated to a collision
    std::map<int32_t, float> bimodalityCoeffDCAzBinned;         // Bimodality coefficient of the DCAz distribution of tracks associated to a collision, binned
    std::map<int32_t, float> bimodalityCoeffDCAzBinnedTrimmed1; // Bimodality coefficient of the DCAz distribution of tracks associated to a collision, binned and trimmed 1
    std::map<int32_t, float> bimodalityCoeffDCAzBinnedTrimmed2; // Bimodality coefficient of the DCAz distribution of tracks associated to a collision, binned and trimmed 2
    std::map<int32_t, float> bimodalityCoeffDCAzBinnedTrimmed3; // Bimodality coefficient of the DCAz distribution of tracks associated to a collision, binned and trimmed 3
    std::map<int32_t, float> meanDCAz;
    std::map<int32_t, float> meanDCAzBinnedTrimmed1;
    std::map<int32_t, float> meanDCAzBinnedTrimmed2;
    std::map<int32_t, float> meanDCAzBinnedTrimmed3;
    std::map<int32_t, float> rmsDCAz;
    std::map<int32_t, float> rmsDCAzBinnedTrimmed1;
    std::map<int32_t, float> rmsDCAzBinnedTrimmed2;
    std::map<int32_t, float> rmsDCAzBinnedTrimmed3;
    std::map<int32_t, float> skewnessDCAz;
    std::map<int32_t, float> kurtosisDCAz;
    std::map<int32_t, float> fraction100umDCAz; // fraction of tracks with |DCAz|>100um
    std::map<int32_t, float> fraction200umDCAz; // fraction of tracks with |DCAz|>200um
    std::map<int32_t, float> fraction500umDCAz; // fraction of tracks with |DCAz|>500um
    std::map<int32_t, float> fraction1mmDCAz;   // fraction of tracks with |DCAz|>1mm
    std::map<int32_t, float> fraction2mmDCAz;   // fraction of tracks with |DCAz|>2mm
    std::map<int32_t, float> fraction5mmDCAz;   // fraction of tracks with |DCAz|>5mm
    std::map<int32_t, float> fraction10mmDCAz;  // fraction of tracks with |DCAz|>10mm
    std::map<int32_t, int> nPeaksDCAz;          // number of peaks in the DCAz distribution of tracks associated to a collision
    std::map<int32_t, int> nPeaksDCAzTrimmed1;  // number of peaks in the binned DCAz distribution (trimmed 1)
    std::map<int32_t, int> nPeaksDCAzTrimmed2;  // number of peaks in the binned DCAz distribution (trimmed 2)
    std::map<int32_t, int> nPeaksDCAzTrimmed3;  // number of peaks in the binned DCAz distribution (trimmed 3)
  };

  struct EstimatorCollision {
    int32_t index = -1;
    int64_t globalBC = -1;
    float posZ = -999.0;
    bool hadronic = false;
    int32_t multPos = 0;
    int32_t multNeg = 0;
  };

  static void ComputeITSROFTags(std::vector<EstimatorCollision> const& collisions, int64_t firstBC, int64_t lastBC, std::map<int32_t, uint64_t>& tags);
  static void ComputeOccupancyEstimators(std::vector<EstimatorCollision> const& collisions, float shortPast, float shortFuture, float longPast, float longFuture, bool excludeShort, OccupancyEstimators& result);
  static void ComputeCollMergingTag(std::vector<int32_t> const& collisionIndices, std::function<void(int32_t)> const& fillTracks, CollisionMergingTag& result);

  // The small adapters below translate the different SOA joins into inputs for the non-template calculations.
  template <typename TEvents, typename TBCs>
  static void ComputeITSROFTags(TEvents const& collisions, TBCs const& bcs, std::map<int32_t, uint64_t>& tags)
  {
    tags.clear();
    if (bcs.size() == 0) {
      return;
    }
    std::vector<EstimatorCollision> input;
    input.reserve(collisions.size());
    for (const auto& collision : collisions) {
      input.push_back({static_cast<int32_t>(collision.globalIndex()), static_cast<int64_t>(collision.template foundBC_as<TBCs>().globalBC()), collision.posZ(), collision.selection_bit(o2::aod::evsel::kIsTriggerTVX)});
    }
    ComputeITSROFTags(input, static_cast<int64_t>(bcs.begin().globalBC()), static_cast<int64_t>(bcs.iteratorAt(bcs.size() - 1).globalBC()), tags);
  }

  template <typename TEvents, typename TTracks, typename TPreslice, typename TBCs>
  static void ComputeOccupancyEstimators(TEvents const& collisions, TTracks const& tracksPos, TTracks const& tracksNeg, TPreslice& preslice, TBCs const&, float shortPast, float shortFuture, float longPast, float longFuture, bool excludeShort, OccupancyEstimators& result)
  {
    std::vector<EstimatorCollision> input;
    input.reserve(collisions.size());
    for (const auto& collision : collisions) {
      auto pos = tracksPos.sliceBy(preslice, collision.globalIndex());
      auto neg = tracksNeg.sliceBy(preslice, collision.globalIndex());
      input.push_back({static_cast<int32_t>(collision.globalIndex()), static_cast<int64_t>(collision.template foundBC_as<TBCs>().globalBC()), collision.posZ(), false, static_cast<int32_t>(pos.size()), static_cast<int32_t>(neg.size())});
    }
    ComputeOccupancyEstimators(input, shortPast, shortFuture, longPast, longFuture, excludeShort, result);
  }

  template <typename TEvents, typename TTracks, typename TPreslice>
  static void ComputeCollMergingTag(TEvents const& collisions, TTracks const& tracks, TPreslice& preslice, CollisionMergingTag& result)
  {
    std::vector<int32_t> indices;
    indices.reserve(collisions.size());
    for (const auto& collision : collisions) {
      indices.push_back(collision.globalIndex());
    }
    ComputeCollMergingTag(indices, [&](int32_t index) { FillEventTracks(tracks.sliceBy(preslice, index)); }, result);
  }

  static TString fgVariableNames[kNVars];      // variable names
  static TString fgVariableUnits[kNVars];      // variable units
  static std::map<TString, int> fgVarNamesMap; // key: variables short name, value: order in the Variables enum
  static void SetDefaultVarNames();

  static void SetUseVariable(int var)
  {
    if (var >= 0 && var < kNVars) {
      fgUsedVars[var] = kTRUE;
    }
    SetVariableDependencies();
  }
  static void SetUseVars(const bool* usedVars)
  {
    for (int i = 0; i < kNVars; ++i) {
      if (usedVars[i]) {
        fgUsedVars[i] = true; // overwrite only the variables that are being used since there are more channels to modify the used variables array, independently
      }
    }
    SetVariableDependencies();
  }
  static void SetUseVars(const std::vector<int>& usedVars)
  {
    for (auto const& var : usedVars) {
      fgUsedVars[var] = true;
    }
  }
  static bool GetUsedVar(int var)
  {
    if (var >= 0 && var < kNVars) {
      return fgUsedVars[var];
    }
    return false;
  }

  // Flag to  set PV recalculation via KF
  static void SetPVrecalculationKF(const bool pvRecalKF)
  {
    fgPVrecalKF = pvRecalKF;
  }

  // Setup the collision system
  static void SetCollisionSystem(const TString& system, float energy);
  static void SetCollisionSystem(o2::parameters::GRPLHCIFData* grplhcif);

  static void SetMagneticField(float magField)
  {
    fgMagField = magField;
  }

  // Setup plane position for MFT-MCH matching
  static void SetMatchingPlane(float z)
  {
    fgzMatching = z;
  }

  static float GetMatchingPlane()
  {
    return fgzMatching;
  }

  // Set z shift for forward tracks
  static void SetZShift(float z)
  {
    fgzShiftFwd = z;
    fgUseTopBottomShift = false;
  }

  // Set x, y and z shifts for forward tracks
  static void Set3DShift(float x, float y, float z)
  {
    fgxShiftFwd = x;
    fgyShiftFwd = y;
    fgzShiftFwd = z;
    fgUseTopBottomShift = false;
  }

  // Set separate x, y, z shifts for top (y >= 0) and bottom (y < 0) forward tracks
  // Top shifts are stored in fgx/y/zShiftFwd; bottom shifts in fgx/y/zShiftFwdBottom
  static void SetTopBottom3DShift(float xTop, float yTop, float zTop, float xBottom, float yBottom, float zBottom)
  {
    fgxShiftFwd = xTop;
    fgyShiftFwd = yTop;
    fgzShiftFwd = zTop;
    fgxShiftFwdBottom = xBottom;
    fgyShiftFwdBottom = yBottom;
    fgzShiftFwdBottom = zBottom;
    fgUseTopBottomShift = true;
  }

  static void GetFwdShiftForY(float y, float& xShift, float& yShift, float& zShift)
  {
    if (fgUseTopBottomShift && o2::dqconstants::IsCoordinateValid(y)) {
      xShift = fgxShiftFwdBottom;
      yShift = fgyShiftFwdBottom;
      zShift = fgzShiftFwdBottom;
    } else {
      xShift = fgxShiftFwd;
      yShift = fgyShiftFwd;
      zShift = fgzShiftFwd;
    }
  }

  // Setup the 2 prong KFParticle
  static void SetupTwoProngKFParticle(float magField)
  {
    KFParticle::SetField(magField);
    fgUsedKF = true;
  }
  // Setup magnetic field for muon propagation
  static void SetupMuonMagField()
  {
    o2::mch::TrackExtrap::setField();
  }

  // Setup the 2 prong DCAFitterN
  static void SetupTwoProngDCAFitter(float magField, bool propagateToPCA, float maxR, float maxDZIni, float minParamChange, float minRelChi2Change, bool useAbsDCA)
  {
    fgFitterTwoProngBarrel.setBz(magField);
    fgFitterTwoProngBarrel.setPropagateToPCA(propagateToPCA);
    fgFitterTwoProngBarrel.setMaxR(maxR);
    fgFitterTwoProngBarrel.setMaxDZIni(maxDZIni);
    fgFitterTwoProngBarrel.setMinParamChange(minParamChange);
    fgFitterTwoProngBarrel.setMinRelChi2Change(minRelChi2Change);
    fgFitterTwoProngBarrel.setUseAbsDCA(useAbsDCA);
    fgUsedKF = false;
  }

  // Setup the 2 prong FwdDCAFitterN
  static void SetupTwoProngFwdDCAFitter(float magField, bool propagateToPCA, float maxR, float minParamChange, float minRelChi2Change, bool useAbsDCA)
  {
    fgFitterTwoProngFwd.setBz(magField);
    fgFitterTwoProngFwd.setPropagateToPCA(propagateToPCA);
    fgFitterTwoProngFwd.setMaxR(maxR);
    fgFitterTwoProngFwd.setMinParamChange(minParamChange);
    fgFitterTwoProngFwd.setMinRelChi2Change(minRelChi2Change);
    fgFitterTwoProngFwd.setUseAbsDCA(useAbsDCA);
    fgUsedKF = false;
  }
  // Use MatLayerCylSet to correct MCS in fwdtrack propagation
  static void SetupMatLUTFwdDCAFitter(o2::base::MatLayerCylSet* m)
  {
    fgFitterTwoProngFwd.setTGeoMat(false);
    fgFitterTwoProngFwd.setMatLUT(m);
  }
  // Use GeometryManager to correct MCS in fwdtrack propagation
  static void SetupTGeoFwdDCAFitter()
  {
    fgFitterTwoProngFwd.setTGeoMat(true);
  }
  // No material budget in fwdtrack propagation
  static void SetupFwdDCAFitterNoCorr()
  {
    fgFitterTwoProngFwd.setTGeoMat(false);
  }
  // Setup the 3 prong KFParticle
  static void SetupThreeProngKFParticle(float magField)
  {
    KFParticle::SetField(magField);
    fgUsedKF = true;
  }

  // Setup the 3 prong DCAFitterN
  static void SetupThreeProngDCAFitter(float magField, bool propagateToPCA, float maxR, float /*maxDZIni*/, float minParamChange, float minRelChi2Change, bool useAbsDCA)
  {
    fgFitterThreeProngBarrel.setBz(magField);
    fgFitterThreeProngBarrel.setPropagateToPCA(propagateToPCA);
    fgFitterThreeProngBarrel.setMaxR(maxR);
    fgFitterThreeProngBarrel.setMinParamChange(minParamChange);
    fgFitterThreeProngBarrel.setMinRelChi2Change(minRelChi2Change);
    fgFitterThreeProngBarrel.setUseAbsDCA(useAbsDCA);
    fgUsedKF = false;
  }

  // Setup the 4 prong KFParticle
  static void SetupFourProngKFParticle(float magField)
  {
    KFParticle::SetField(magField);
    fgUsedKF = true;
  }

  // Setup the 4 prong DCAFitterN
  static void SetupFourProngDCAFitter(float magField, bool propagateToPCA, float maxR, float /*maxDZIni*/, float minParamChange, float minRelChi2Change, bool useAbsDCA)
  {
    fgFitterFourProngBarrel.setBz(magField);
    fgFitterFourProngBarrel.setPropagateToPCA(propagateToPCA);
    fgFitterFourProngBarrel.setMaxR(maxR);
    fgFitterFourProngBarrel.setMinParamChange(minParamChange);
    fgFitterFourProngBarrel.setMinRelChi2Change(minRelChi2Change);
    fgFitterFourProngBarrel.setUseAbsDCA(useAbsDCA);
    fgUsedKF = false;
  }

  static auto getEventPlane(int harm, float qnxa, float qnya)
  {
    // Compute event plane angle from qn vector components for the sub-event A
    return (1.0 / harm) * std::atan2(qnya, qnxa);
  };

  static float getDeltaPsiInRange(float psi1, float psi2, unsigned int harmonic)
  {
    return RecoDecay::constrainAngle(psi1 - psi2, -o2::constants::math::PI / harmonic, harmonic);
  }
  template <typename T, typename T1>
  static o2::dataformats::VertexBase RecalculatePrimaryVertex(T const& track0, T const& track1, const T1& collision);

  static std::tuple<float, float, float, float, float> BimodalityCoefficientUnbinned(const std::vector<float>& data);
  static std::tuple<float, float, float, float, float, int> BimodalityCoefficientAndNPeaks(const std::vector<float>& data, float binWidth, int trim = 0, float min = -15.0, float max = 15.0);

  template <typename T, typename C>
  static o2::track::TrackParCovFwd FwdToTrackPar(const T& track, const C& cov);
  template <typename T, typename C>
  static o2::dataformats::GlobalFwdTrack PropagateMuon(const T& muon, const C& collision, int endPoint = kToVertex);
  template <typename T, typename C>
  static o2::track::TrackParCovFwd PropagateFwd(const T& track, const C& cov, float z);
  template <uint32_t fillMap, typename T, typename C>
  static void FillPropagateMuon(const T& muon, const C& collision, float* values = nullptr);
  template <typename T>
  static void FillBC(T const& bc, float* values = nullptr);
  template <uint32_t fillMap, typename T>
  static void FillEvent(T const& event, float* values = nullptr);
  template <typename T1, typename T2>
  static void FillEventMCMatch(T1 const& collision, T2 const& mcCollision, float* values = nullptr);
  template <typename T>
  static void FillEventTracks(T const& tracks, float* values = nullptr);
  template <typename T>
  static void FillTimeFrame(T const& tfTable, float* values = nullptr);
  template <typename T>
  static void FillEventFlowResoFactor(T const& hs_sp, T const& hs_ep, float* values = nullptr);
  template <typename T>
  static void FillTwoEvents(T const& ev1, T const& ev2, float* values = nullptr);
  template <uint32_t fillMap, typename T1>
  static void FillTwoMixEvents(T1 const& ev1, T1 const& ev2, float* values = nullptr);
  template <typename T>
  static void FillTwoMixEventsFlowResoFactor(T const& hs_sp, T const& hs_ep, float* values = nullptr);
  template <typename T, typename T1, typename T2>
  static void FillTwoMixEventsCumulants(T const& h_v22ev1, T const& h_v24ev1, T const& h_v22ev2, T const& h_v24ev2, T1 const& t1, T2 const& t2, float* values = nullptr);
  template <uint32_t fillMap, typename T>
  static void FillTrack(T const& track, float* values = nullptr);
  template <uint32_t fillMap, typename T>
  static void FillPhoton(T const& track, float* values = nullptr);
  template <typename T>
  static void FillTrackEMCal(T const& cluster, float trackP = o2::dqconstants::InvalidValueF, float deltaEta = o2::dqconstants::InvalidValueF, float deltaPhi = o2::dqconstants::InvalidValueF, float* values = nullptr);
  template <uint32_t fillMap, typename T, typename C>
  static void FillTrackCollision(T const& track, C const& collision, float* values = nullptr);
  // Re-evaluation of the time compatibility of a (barrel track, collision) association, mirroring
  //   Common/Core/CollisionAssociation.h::runAssocWithTime. Fills kTrackAssocDeltaTime, kTrackAssocTimeThreshold, kTrackAssocDeltaTimeNorm.
  //   orig* : collision originally assigned to the track in the AO2D (reference of trackTime)
  //   coll* : collision of the association under test
  //   The last 5 parameters must match the configuration of track-to-collision-associator used at skimming time
  //   (timeMargin and nSigma may be smaller in order to tighten the association at analysis level).
  static bool computeBarrelAssocTimeCompat(float trackTime, float trackTimeRes, bool timeResIsRange, bool isPVContributor,
                                           int64_t origBC, float origCollTime, int origNumContrib,
                                           int64_t collBC, float collTime, float collTimeRes,
                                           float nSigma, float timeMargin, int bcWindowForOneSigma,
                                           int usePVAssociation, int maxPvContribLowMult, float* values = nullptr);
  // Same as above for DQ skimmed tables: track = ReducedTracks+ReducedTracksBarrel, collision/origCollision = ReducedEvents+ReducedEventsExtended
  template <typename T, typename C>
  static bool isBarrelAssocTimeCompatible(T const& track, C const& collision, C const& origCollision,
                                          float nSigma, float timeMargin, int bcWindowForOneSigma,
                                          int usePVAssociation, int maxPvContribLowMult, float* values = nullptr);
  template <int candidateType, uint32_t fillMap, typename T1, typename T2, typename C>
  static void FillTrackCollisionMC(T1 const& track, T2 const& MotherTrack, C const& collision, float* values = nullptr);
  template <int candidateType, typename T1>
  static void FillTrackCollisionMC(T1 const& track, const std::array<double, o2::dqconstants::defaults::NumTrkComponents>& collPos, float massHyp = -1., float* values = nullptr);
  template <uint32_t fillMap, typename T, typename C, typename M, typename P>
  static void FillTrackCollisionMatCorr(T const& track, C const& collision, M const& materialCorr, P const& propagator, float* values = nullptr);
  template <typename U, typename T>
  static void FillTrackMC(const U& mcStack, T const& track, float* values = nullptr);
  template <int pairType, typename T, typename T1>
  static void FillEnergyCorrelatorsMC(T const& track, T1 const& t1, float* values = nullptr, float Translow = 1. / 3, float Transhigh = 2. / 3, float Accweight = 1.0f);
  template <uint32_t fillMap, typename T1, typename T2, typename C>
  static void FillPairPropagateMuon(T1 const& muon1, T2 const& muon2, const C& collision, float* values = nullptr);
  template <uint32_t fillMap, typename T1, typename T2, typename C>
  static void FillGlobalMuonRefit(T1 const& muontrack, T2 const& mfttrack, const C& collision, float* values = nullptr);
  template <uint32_t MuonfillMap, uint32_t MFTfillMap, typename T1, typename T2, typename C, typename C2>
  static void FillGlobalMuonRefitCov(T1 const& muontrack, T2 const& mfttrack, const C& collision, C2 const& mftcov, float* values = nullptr);
  template <int pairType, uint32_t fillMap, typename T1, typename T2>
  static void FillPair(T1 const& t1, T2 const& t2, float* values = nullptr);
  template <int pairType, uint32_t fillMap, typename T1, typename T2>
  static void FillPairRotation(T1 const& t1, T2 const& t2, int rotation, float* values = nullptr);
  template <typename T>
  static void FillPairRotation_ME(T const& t1, T const& t2, int rotation, float* values = nullptr);
  template <int pairType, uint32_t fillMap, typename C, typename T1, typename T2>
  static void FillPairCollision(C const& collision, T1 const& t1, T2 const& t2, float* values = nullptr);
  template <int pairType, uint32_t fillMap, typename C, typename T1, typename T2, typename M, typename P>
  static void FillPairCollisionMatCorr(C const& collision, T1 const& t1, T2 const& t2, M const& materialCorr, P const& propagator, float* values = nullptr);
  template <typename T1, typename T2, typename T3>
  static void FillTriple(T1 const& t1, T2 const& t2, T3 const& t3, float* values = nullptr, PairCandidateType pairType = kTripleCandidateToEEPhoton);
  template <uint32_t fillMap, int pairType, typename T1, typename T2>
  static void FillPairME(T1 const& t1, T2 const& t2, float* values = nullptr);
  template <typename T>
  static void FillPairMEAcrossTFs(T const& t1, T const& t2, float* values = nullptr);
  template <int pairType, typename T1, typename T2>
  static void FillPairMC(T1 const& t1, T2 const& t2, float* values = nullptr);
  template <int candidateType, typename T1, typename T2, typename T3>
  static void FillTripleMC(T1 const& t1, T2 const& t2, T3 const& t3, float* values = nullptr);
  template <int candidateType, typename T1, typename T2>
  static void FillQuadMC(T1 const& dilepton, T2 const& track1, T2 const& track2, float* values = nullptr);
  template <int pairType, uint32_t collFillMap, uint32_t fillMap, typename C, typename T>
  static void FillPairVertexing(C const& collision, T const& t1, T const& t2, float* values = nullptr);
  template <int pairType, uint32_t collFillMap, uint32_t fillMap, typename C, typename T>
  static void FillPairVertexingRecomputePV(C const& /*collision*/, T const& t1, T const& t2, const o2::dataformats::VertexBase& pvRefitted, float* values = nullptr);
  template <uint32_t collFillMap, uint32_t fillMap, typename C, typename T>
  static void FillTripletVertexing(C const& collision, T const& t1, T const& t2, T const& t3, PairCandidateType tripletType, float* values = nullptr);
  template <int candidateType, uint32_t collFillMap, uint32_t fillMap, typename C, typename T1>
  static void FillDileptonTrackVertexing(C const& collision, T1 const& lepton1, T1 const& lepton2, T1 const& track, float* values);
  template <typename T1, typename T2>
  static void FillDileptonHadron(T1 const& dilepton, T2 const& hadron, float* values = nullptr, float hadronMass = o2::dqconstants::defaults::InitialHadronMass);
  template <int pairType, uint32_t collFillMap, uint32_t fillMap, typename C, typename T1, typename T2, typename T3>
  static void FillEnergyCorrelatorTriple(C const& collision, T1 const& lepton1, T2 const& lepton2, T3 const& hadron, float* values = nullptr, float Translow = 1. / 3, float Transhigh = 2. / 3, bool applyFitMass = false, float sidebandMass = 0.0f, float weight = 1.0f);
  template <int pairType, typename T1, typename T2, typename T3, typename T4, typename T5>
  static void FillEnergyCorrelatorsUnfoldingTriple(T1 const& lepton1, T2 const& lepton2, T3 const& hadron, T4 const& track, T5 const& t1, float* values = nullptr, bool applyFitMass = false, float Effweight_rec = 1.f, float Accweight_gen = 1.f, float Translow = 1. / 3, float Transhigh = 2. / 3);
  template <typename T1, typename T2>
  static void FillDileptonPhoton(T1 const& dilepton, T2 const& photon, float* values = nullptr);
  template <typename T>
  static void FillHadron(T const& hadron, float* values = nullptr, float hadronMass = o2::dqconstants::defaults::InitialHadronMass);
  template <int partType, typename Cand, typename T>
  static void FillSingleDileptonCharmHadron(Cand const& candidate, T& bdtScoreCharmHad, float* values = nullptr);
  template <int partTypeCharmHad, typename DQ, typename HF, typename T>
  static void FillDileptonCharmHadron(DQ const& dilepton, HF const& charmHadron, T& bdtScoreCharmHad, float* values = nullptr);
  template <typename C, typename A>
  static void FillQVectorFromGFW(C const& collision, A const& compA11, A const& compB11, A const& compC11, A const& compA21, A const& compB21, A const& compC21, A const& compA31, A const& compB31, A const& compC31, A const& compA41, A const& compB41, A const& compC41, A const& compA23, A const& compA42, float S10A = 1.0, float S10B = 1.0, float S10C = 1.0, float S11A = 1.0, float S11B = 1.0, float S11C = 1.0, float S12A = 1.0, float S13A = 1.0, float S14A = 1.0, float S21A = 1.0, float S22A = 1.0, float S31A = 1.0, float S41A = 1.0, float* values = nullptr);
  template <typename C>
  static void FillQVectorFromCentralFW(C const& collision, float* values = nullptr);
  template <typename C>
  static void FillNewQVectorFromCentralFW(C const& collision, float* values = nullptr);
  template <typename C>
  static void FillSpectatorPlane(C const& collision, float* values = nullptr);
  template <uint32_t fillMap, int pairType, typename T1, typename T2>
  static void FillPairVn(T1 const& t1, T2 const& t2, float* values = nullptr);
  template <int candidateType, typename T1, typename T2, typename T3>
  static void FillDileptonTrackTrack(T1 const& dilepton, T2 const& hadron1, T3 const& hadron2, float* values = nullptr);
  template <int candidateType, typename T1>
  static void FillDileptonTrackTrackTopology(T1 const& lepton1, T1 const& lepton2, T1 const& track1, T1 const& track2, float* values = nullptr);
  template <int candidateType, uint32_t collFillMap, uint32_t fillMap, typename C, typename T1>
  static void FillDileptonTrackTrackVertexing(C const& collision, T1 const& lepton1, T1 const& lepton2, T1 const& track1, T1 const& track2, float* values);
  template <typename T>
  static void FillZDC(const T& zdc, float* values = nullptr);
  template <typename T>
  static void FillBdtScore(const T& bdtScore, float* values = nullptr);
  template <typename T1, typename T2, typename T3, typename T4, typename T5>
  static void FillFIT(const T1& bc, const T2& bcs, const T3& ft0s, const T4& fv0as, const T5& fdds, float* values = nullptr);
  template <int pairType, uint32_t fillMap, typename T1, typename T2>
  static void FillPairAlice3(T1 const& t1, T2 const& t2, float* values = nullptr);
  template <uint32_t fillMap, typename T>
  static void FillEventAlice3(T const& event, float* values = nullptr);
  template <uint32_t fillMap, typename T>
  static void FillTrackAlice3(T const& track, float* values = nullptr);
  template <typename M, typename T>
  static void FillResolutions(M const& mcTrack, T const& track, float* values = nullptr);
  template <int pairType, uint32_t collFillMap, uint32_t fillMap, typename C, typename T>
  static void FillPairVertexingAlice3(C const& collision, T const& t1, T const& t2, bool propToSV = false, float* values = nullptr);
  template <uint32_t collFillMap, uint32_t fillMap, typename C, typename T>
  static void FillTripletVertexingALICE3(C const& collision, T const& t1, T const& t2, T const& t3, VarManager::PairCandidateType tripletType, float* values = nullptr);

  static void SetCalibrationObject(CalibObjects calib, TObject* obj)
  {
    fgCalibs[calib] = obj;
    // Check whether all the needed objects for TPC postcalibration are available
    if (fgCalibs.contains(kTPCElectronMean) && fgCalibs.contains(kTPCElectronSigma)) {
      fgRunTPCPostCalibration[o2::dqconstants::defaults::PostCalibElectron] = true;
      fgUsedVars[kTPCnSigmaEl_Corr] = true;
    }
    if (fgCalibs.contains(kTPCPionMean) && fgCalibs.contains(kTPCPionSigma)) {
      fgRunTPCPostCalibration[o2::dqconstants::defaults::PostCalibPion] = true;
      fgUsedVars[kTPCnSigmaPi_Corr] = true;
    }
    if (fgCalibs.contains(kTPCKaonMean) && fgCalibs.contains(kTPCKaonSigma)) {
      fgRunTPCPostCalibration[o2::dqconstants::defaults::PostCalibKaon] = true;
      fgUsedVars[kTPCnSigmaKa_Corr] = true;
    }
    if (fgCalibs.contains(kTPCProtonMean) && fgCalibs.contains(kTPCProtonSigma)) {
      fgRunTPCPostCalibration[o2::dqconstants::defaults::PostCalibProton] = true;
      fgUsedVars[kTPCnSigmaPr_Corr] = true;
    }
  }

  static void SetCalibrationType(int type, bool useInterpolation = true)
  {
    if (o2::dqconstants::CheckCalibrationTypeInvalid(type)) {
      LOG(fatal) << "Invalid calibration type. Must be 0, 1, or 2.";
    }
    fgCalibrationType = type;
    fgUseInterpolatedCalibration = useInterpolation;
  }
  static double ComputePIDcalibration(int species, double nSigmaValue);

  static void SetEfficiencyObject(int type, TObject* obj);
  static void FillEfficiency(float* values = nullptr);
  static void SetPhiMap(TObject* h1, TObject* h2, bool option);
  static double SampleRotationPhi(double pT, double eta, int charge);
  static TObject* GetCalibrationObject(CalibObjects calib)
  {
    auto obj = fgCalibs.find(calib);
    if (obj == fgCalibs.end()) {
      return nullptr;
    }
    return obj->second;
  }
  static void SetTPCInterSectorBoundary(float boundarySize)
  {
    fgTPCInterSectorBoundary = boundarySize;
  }
  static void SetITSROFBorderselection(int bias, int length, int marginLow, int marginHigh)
  {
    fgITSROFbias = bias;
    fgITSROFlength = length;
    fgITSROFBorderMarginLow = marginLow;
    fgITSROFBorderMarginHigh = marginHigh;
  }

  static std::tuple<int, int, int, int> GetITSROFBorderselection()
  {
    return std::make_tuple(fgITSROFbias, fgITSROFlength, fgITSROFBorderMarginLow, fgITSROFBorderMarginHigh);
  }

  static void SetSORandEOR(uint64_t sor, uint64_t eor)
  {
    fgSOR = sor;
    fgEOR = eor;
  }

  VarManager();
  ~VarManager() override;

  static float fgValues[kNVars]; // array holding all variables computed during analysis
  static void ResetValues(int startValue = 0, int endValue = kNVars, float* values = nullptr);

 private:
  static bool fgUsedVars[kNVars]; // holds flags for when the corresponding variable is needed (e.g., in the histogram manager, in cuts, mixing handler, etc.)
  static bool fgUsedKF;
  static bool fgPVrecalKF;
  static void SetVariableDependencies(); // toggle those variables on which other used variables might depend

  static float fgMagField; // magnetic field, in kGaus
  static float fgzMatching;
  static float fgxShiftFwd;
  static float fgyShiftFwd;
  static float fgzShiftFwd;
  static bool fgUseTopBottomShift;
  static float fgxShiftFwdBottom;
  static float fgyShiftFwdBottom;
  static float fgzShiftFwdBottom;
  static float fgCenterOfMassEnergy;        // collision energy
  static float fgMassofCollidingParticle;   // mass of the colliding particle
  static float fgTPCInterSectorBoundary;    // TPC inter-sector border size at the TPC outer radius, in cm
  static int fgITSROFbias;                  // ITS ROF bias (from ALPIDE parameters)
  static int fgITSROFlength;                // ITS ROF length (from ALPIDE parameters)
  static int fgITSROFBorderMarginLow;       // ITS ROF border low margin
  static int fgITSROFBorderMarginHigh;      // ITS ROF border high margin
  static uint64_t fgSOR;                    // Timestamp for start of run
  static uint64_t fgEOR;                    // Timestamp for end of run
  static ROOT::Math::PxPyPzEVector fgBeamA; // beam from A-side 4-momentum vector
  static ROOT::Math::PxPyPzEVector fgBeamC; // beam from C-side 4-momentum vector

  // static void FillEventDerived(float* values = nullptr);
  static void FillTrackDerived(float* values = nullptr);
  template <typename T, typename U, typename V>
  static auto getRotatedCovMatrixXX(const T& matrix, U phi, V theta);
  template <typename T>
  static KFPTrack createKFPTrackFromTrack(const T& track);
  template <typename T>
  static KFPTrack createKFPFwdTrackFromFwdTrack(const T& muon);
  template <typename T>
  static KFPVertex createKFPVertexFromCollision(const T& collision);
  static float calculateCosPA(const KFParticle& kfp, const KFParticle& PV);
  template <int pairType, typename T1, typename T2>
  static float calculatePhiV(const T1& t1, const T2& t2);
  template <typename T1, typename T2>
  static float LorentzTransformJpsihadroncosChi(const TString& Option, const T1& v1, const T2& v2);

  static o2::vertexing::DCAFitterN<o2::dqconstants::TwoProng> fgFitterTwoProngBarrel;
  static o2::vertexing::DCAFitterN<o2::dqconstants::ThreeProng> fgFitterThreeProngBarrel;
  static o2::vertexing::DCAFitterN<o2::dqconstants::FourProng> fgFitterFourProngBarrel;
  static o2::vertexing::FwdDCAFitterN<o2::dqconstants::TwoProng> fgFitterTwoProngFwd;
  static o2::vertexing::FwdDCAFitterN<o2::dqconstants::ThreeProng> fgFitterThreeProngFwd;
  static o2::globaltracking::MatchGlobalFwd mMatching;

  static std::map<CalibObjects, TObject*> fgCalibs;                                                       // map of calibration histograms
  static std::array<bool, o2::dqconstants::defaults::NumTPCPostCalibrationTypes> fgRunTPCPostCalibration; // 0-electron, 1-pion, 2-kaon, 3-proton
  static int fgCalibrationType;                                                                           // 0 - no calibration, 1 - calibration vs (TPCncls,pIN,eta) typically for pp, 2 - calibration vs (eta,nPV,nLong,tLong) typically for PbPb
  static bool fgUseInterpolatedCalibration;                                                               // use interpolated calibration histograms (default: true)

  static int fgEfficiencyType;      // type of efficiency correction to apply
  static TObject* fgEfficiencyHist; // histogram for efficiency correction

  static TObject* fgPosiPhiMap; // phi map to correct track rotation
  static TObject* fgNegaPhiMap;
  static bool fgUsePhiCorrection;

  VarManager& operator=(const VarManager& c);
  VarManager(const VarManager& c);
};

template <typename T, typename C>
o2::track::TrackParCovFwd VarManager::FwdToTrackPar(const T& track, const C& cov)
{
  double chi2 = track.chi2();
  SMatrix5 tpars(track.x(), track.y(), track.phi(), track.tgl(), track.signed1Pt());
  std::vector<double> v1{cov.cXX(), cov.cXY(), cov.cYY(), cov.cPhiX(), cov.cPhiY(),
                         cov.cPhiPhi(), cov.cTglX(), cov.cTglY(), cov.cTglPhi(), cov.cTglTgl(),
                         cov.c1PtX(), cov.c1PtY(), cov.c1PtPhi(), cov.c1PtTgl(), cov.c1Pt21Pt2()};
  SMatrix55 tcovs(v1.begin(), v1.end());
  o2::track::TrackParCovFwd trackparCov{track.z(), tpars, tcovs, chi2};
  return trackparCov;
}

template <typename T, typename U, typename V>
auto VarManager::getRotatedCovMatrixXX(const T& matrix, U phi, V theta)
{
  //
  auto cp = std::cos(phi);
  auto sp = std::sin(phi);
  auto ct = std::cos(theta);
  auto st = std::sin(theta);
  return matrix[0] * cp * cp * ct * ct        // covXX
         + matrix[1] * 2. * cp * sp * ct * ct // covXY
         + matrix[2] * sp * sp * ct * ct      // covYY
         + matrix[3] * 2. * cp * ct * st      // covXZ
         + matrix[4] * 2. * sp * ct * st      // covYZ
         + matrix[5] * st * st;               // covZZ
}

template <typename T>
KFPTrack VarManager::createKFPTrackFromTrack(const T& track)
{
  std::array<float, o2::dqconstants::defaults::NumTrkCovParsNoX> trackpars = {track.y(), track.z(), track.snp(), track.tgl(), track.signed1Pt()};
  std::array<float, o2::dqconstants::defaults::TrkCovEntriesNoX> trackcovs = {track.cYY(), track.cZY(), track.cZZ(), track.cSnpY(), track.cSnpZ(),
                                                                              track.cSnpSnp(), track.cTglY(), track.cTglZ(), track.cTglSnp(), track.cTglTgl(),
                                                                              track.c1PtY(), track.c1PtZ(), track.c1PtSnp(), track.c1PtTgl(), track.c1Pt21Pt2()};
  o2::track::TrackParametrizationWithError trackparCov{track.x(), track.alpha(), std::move(trackpars), std::move(trackcovs)};
  std::array<float, o2::dqconstants::defaults::NumTrkComponents> trkpos_par{};
  std::array<float, o2::dqconstants::defaults::NumTrkComponents> trkmom_par{};
  std::array<float, o2::dqconstants::defaults::TrkCovEntries> trk_cov{};
  trackparCov.getXYZGlo(trkpos_par);
  trackparCov.getPxPyPzGlo(trkmom_par);
  trackparCov.getCovXYZPxPyPzGlo(trk_cov);
  std::array<float, o2::dqconstants::defaults::NumTrkCovPars> trkpar_KF = {trkpos_par[0], trkpos_par[1], trkpos_par[2],
                                                                           trkmom_par[0], trkmom_par[1], trkmom_par[2]};
  std::array<float, o2::dqconstants::defaults::TrkCovEntries> trkcov_KF = trk_cov;
  KFPTrack kfpTrack;
  kfpTrack.SetParameters(trkpar_KF.data());
  kfpTrack.SetCovarianceMatrix(trkcov_KF.data());
  kfpTrack.SetCharge(track.sign());
  kfpTrack.SetNDF(track.tpcNClsFound() - o2::dqconstants::defaults::NumTrkCovParsNoX);
  kfpTrack.SetChi2(track.tpcChi2NCl() * track.tpcNClsFound());
  return kfpTrack;
}

template <typename T>
KFPTrack VarManager::createKFPFwdTrackFromFwdTrack(const T& muon)
{
  o2::track::TrackParCovFwd trackparCov = FwdToTrackPar(muon, muon);

  std::array<float, o2::dqconstants::defaults::TrkCovEntries> trk_cov{};
  trackparCov.getCovXYZPxPyPzGlo(trk_cov);
  std::array<double, o2::dqconstants::defaults::NumTrkCovPars> trkpar_KF = {trackparCov.getX(), trackparCov.getY(), trackparCov.getZ(),
                                                                            trackparCov.getPx(), trackparCov.getPy(), trackparCov.getPz()};
  std::array<float, o2::dqconstants::defaults::TrkCovEntries> trkcov_KF = trk_cov;
  KFPTrack kfpTrack;
  kfpTrack.SetParameters(trkpar_KF.data());
  kfpTrack.SetCovarianceMatrix(trkcov_KF.data());
  kfpTrack.SetCharge(muon.sign());
  kfpTrack.SetNDF(muon.nClusters() - o2::dqconstants::defaults::NumTrkCovParsNoX);
  kfpTrack.SetChi2(muon.chi2());
  return kfpTrack;
}

template <typename T>
KFPVertex VarManager::createKFPVertexFromCollision(const T& collision)
{
  KFPVertex kfpVertex;
  kfpVertex.SetXYZ(collision.posX(), collision.posY(), collision.posZ());
  kfpVertex.SetCovarianceMatrix(collision.covXX(), collision.covXY(), collision.covYY(), collision.covXZ(), collision.covYZ(), collision.covZZ());
  kfpVertex.SetChi2(collision.chi2());
  kfpVertex.SetNDF(o2::dqconstants::GetNumDegreesOfFreedom(collision.numContrib()));
  kfpVertex.SetNContributors(collision.numContrib());
  return kfpVertex;
}

template <typename T, typename T1>
o2::dataformats::VertexBase VarManager::RecalculatePrimaryVertex(T const& track0, T const& track1, const T1& collision)
{
  KFParticle trk0KF;
  KFPTrack kfpTrack0 = createKFPTrackFromTrack(track0);
  trk0KF = KFParticle(kfpTrack0, PDG_t::kPositron * track0.sign());
  KFParticle trk1KF;
  KFPTrack kfpTrack1 = createKFPTrackFromTrack(track1);
  trk1KF = KFParticle(kfpTrack1, PDG_t::kPositron * track1.sign());

  KFParticle kVtx;
  kVtx.Initialize();
  kVtx.Parameter(0) = collision.posX();
  kVtx.Parameter(1) = collision.posY();
  kVtx.Parameter(2) = collision.posZ();
  kVtx.Covariance(0) = collision.covXX();
  kVtx.Covariance(1) = collision.covXY();
  kVtx.Covariance(2) = collision.covYY();
  kVtx.Covariance(3) = collision.covXZ();
  kVtx.Covariance(4) = collision.covYZ();
  kVtx.Covariance(5) = collision.covZZ();
  kVtx.Chi2() = collision.chi2(); // FIX THIS! to be added in AliReducedEventInfo
  kVtx.NDF() = o2::dqconstants::GetNumDegreesOfFreedom(collision.multNTracksPV());

  if ((track0.flags() & o2::aod::track::PVContributor) > 0) {
    trk0KF.SubtractFromVertex(kVtx);
  }
  if ((track1.flags() & o2::aod::track::PVContributor) > 0) {
    trk1KF.SubtractFromVertex(kVtx);
  }

  o2::math_utils::Point3D<float> vtxXYZ(kVtx.Parameter(0), kVtx.Parameter(1), kVtx.Parameter(2));
  std::array<float, o2::dqconstants::defaults::NumTrkCovPars> vtxCov{kVtx.Covariance(0), kVtx.Covariance(1), kVtx.Covariance(2), kVtx.Covariance(3), kVtx.Covariance(4), kVtx.Covariance(5)};
  o2::dataformats::VertexBase primaryVertexRec = {vtxXYZ, vtxCov};
  return primaryVertexRec;
}

template <typename T, typename C>
o2::dataformats::GlobalFwdTrack VarManager::PropagateMuon(const T& muon, const C& collision, const int endPoint)
{
  float xShift = o2::dqconstants::defaults::InitialShift;
  float yShift = o2::dqconstants::defaults::InitialShift;
  float zShift = o2::dqconstants::defaults::InitialShift;
  GetFwdShiftForY(muon.y(), xShift, yShift, zShift);
  o2::track::TrackParCovFwd fwdtrack = o2::aod::fwdtrackutils::getTrackParCovFwd3DShift(muon, xShift, yShift, zShift, muon);
  o2::dataformats::GlobalFwdTrack propmuon;
  if (static_cast<int>(muon.trackType()) > o2::aod::fwdtrack::ForwardTrackTypeEnum::GlobalForwardTrack) {
    auto mchTrack = mMatching.FwdtoMCH(fwdtrack);

    if (endPoint == kToVertex) {
      o2::mch::TrackExtrap::extrapToVertex(mchTrack, collision.posX(), collision.posY(), collision.posZ(), collision.covXX(), collision.covYY());
    }
    if (endPoint == kToDCA) {
      o2::mch::TrackExtrap::extrapToVertexWithoutBranson(mchTrack, collision.posZ());
    }
    if (endPoint == kToRabs) {
      o2::mch::TrackExtrap::extrapToZ(mchTrack, o2::dqconstants::defaults::MuonAbsorberExitZ);
    }
    if (endPoint == kToMatching) {
      o2::mch::TrackExtrap::extrapToVertexWithoutBranson(mchTrack, fgzMatching);
    }

    propmuon = mMatching.MCHtoFwd(mchTrack);

  } else if (static_cast<int>(muon.trackType()) < o2::aod::fwdtrack::ForwardTrackTypeEnum::GlobalForwardTrack) {
    std::array<double, o2::dqconstants::defaults::NumTrkComponents> dcaInfOrig{o2::dqconstants::InvalidValueF, o2::dqconstants::InvalidValueF, o2::dqconstants::InvalidValueF};
    fwdtrack.propagateToDCAhelix(fgMagField, {collision.posX(), collision.posY(), collision.posZ()}, dcaInfOrig);
    propmuon = fwdtrack;
  }
  return propmuon;
}

template <typename T, typename C>
o2::track::TrackParCovFwd VarManager::PropagateFwd(const T& track, const C& cov, float z)
{
  o2::track::TrackParCovFwd fwdtrack = FwdToTrackPar(track, cov);
  fwdtrack.propagateToZhelix(z, fgMagField);
  return fwdtrack;
}

template <uint32_t fillMap, typename T, typename C>
void VarManager::FillPropagateMuon(const T& muon, const C& collision, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  if constexpr ((fillMap & ReducedMuonCov) > 0) {
    if (muon.filteringFlags() & (static_cast<uint8_t>(1) << VarManager::kMuonIsPropagated)) { // the muon is already propagated, so nothing to do
      return;
    }
  }

  if constexpr ((fillMap & MuonCov) > 0 || (fillMap & ReducedMuonCov) > 0 || (fillMap & MuonCovRealign) > 0) {
    o2::dataformats::GlobalFwdTrack propmuon = PropagateMuon(muon, collision);
    values[kPt] = propmuon.getPt();
    values[kX] = propmuon.getX();
    values[kY] = propmuon.getY();
    values[kZ] = propmuon.getZ();
    values[kEta] = propmuon.getEta();
    values[kTgl] = propmuon.getTgl();
    values[kPhi] = propmuon.getPhi();

    const SMatrix55& cov = propmuon.getCovariances();
    values[kMuonCXX] = cov(0, 0);
    values[kMuonCXY] = cov(1, 0);
    values[kMuonCYY] = cov(1, 1);
    values[kMuonCPhiX] = cov(2, 0);
    values[kMuonCPhiY] = cov(2, 1);
    values[kMuonCPhiPhi] = cov(2, 2);
    values[kMuonCTglX] = cov(3, 0);
    values[kMuonCTglY] = cov(3, 1);
    values[kMuonCTglPhi] = cov(3, 2);
    values[kMuonCTglTgl] = cov(3, 3);
    values[kMuonC1Pt2X] = cov(4, 0);
    values[kMuonC1Pt2Y] = cov(4, 1);
    values[kMuonC1Pt2Phi] = cov(4, 2);
    values[kMuonC1Pt2Tgl] = cov(4, 3);
    values[kMuonC1Pt21Pt2] = cov(4, 4);
  }
}

template <uint32_t fillMap, typename T1, typename T2, typename C>
void VarManager::FillGlobalMuonRefit(T1 const& muontrack, T2 const& mfttrack, const C& collision, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }
  if constexpr ((fillMap & MuonCov) > 0 || (fillMap & ReducedMuonCov) > 0) {
    float xShift = o2::dqconstants::defaults::InitialShift;
    float yShift = o2::dqconstants::defaults::InitialShift;
    float zShift = o2::dqconstants::defaults::InitialShift;
    GetFwdShiftForY(mfttrack.y(), xShift, yShift, zShift);
    o2::dataformats::GlobalFwdTrack propmuon = PropagateMuon(muontrack, collision, kToVertex);
    double px = propmuon.getP() * std::sin(o2::constants::math::PIHalf - std::atan(mfttrack.tgl())) * std::cos(mfttrack.phi());
    double py = propmuon.getP() * std::sin(o2::constants::math::PIHalf - std::atan(mfttrack.tgl())) * std::sin(mfttrack.phi());
    double pz = propmuon.getP() * std::cos(o2::constants::math::PIHalf - std::atan(mfttrack.tgl()));
    double pt = std::sqrt(std::pow(px, 2) + std::pow(py, 2));
    auto mftprop = o2::aod::fwdtrackutils::getTrackParCovFwd3DShift(mfttrack, xShift, yShift, zShift);
    mftprop.setInvQPt(static_cast<double>(muontrack.sign()) / pt);
    values[kX] = mftprop.getX();
    values[kY] = mftprop.getY();
    values[kZ] = mftprop.getZ();
    values[kTgl] = mftprop.getTgl();
    values[kPt] = pt;
    values[kPz] = pz;
    values[kEta] = mftprop.getEta();
    values[kPhi] = mftprop.getPhi();

    // Helix DCA of the refitted global track w.r.t. the associated collision
    std::array<double, o2::dqconstants::defaults::NumTrkComponents> dca{o2::dqconstants::InvalidValueF, o2::dqconstants::InvalidValueF, o2::dqconstants::InvalidValueF};
    mftprop.propagateToDCAhelix(fgMagField, {collision.posX(), collision.posY(), collision.posZ()}, dca);
    values[kMuonDCAx] = static_cast<float>(dca[o2::dqconstants::defaults::IndexDCAxy]);
    values[kMuonDCAy] = static_cast<float>(dca[o2::dqconstants::defaults::IndexDCAz]);
  }
}

template <uint32_t MuonfillMap, uint32_t MFTfillMap, typename T1, typename T2, typename C, typename C2>
void VarManager::FillGlobalMuonRefitCov(T1 const& muontrack, T2 const& mfttrack, const C& collision, C2 const& mftcov, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }
  if constexpr ((MuonfillMap & MuonCov) > 0) {
    if constexpr ((MFTfillMap & MFTCov) > 0) {
      float xShift = o2::dqconstants::defaults::InitialShift;
      float yShift = o2::dqconstants::defaults::InitialShift;
      float zShift = o2::dqconstants::defaults::InitialShift;
      GetFwdShiftForY(mfttrack.y(), xShift, yShift, zShift);
      o2::dataformats::GlobalFwdTrack propmuon = PropagateMuon(muontrack, collision, kToVertex);
      auto mft = o2::aod::fwdtrackutils::getTrackParCovFwd3DShift(mfttrack, xShift, yShift, zShift, mftcov);

      o2::dataformats::GlobalFwdTrack globalRefit = o2::aod::fwdtrackutils::refitGlobalMuonCov(propmuon, mft);
      values[kX] = globalRefit.getX();
      values[kY] = globalRefit.getY();
      values[kZ] = globalRefit.getZ();
      values[kTgl] = globalRefit.getTgl();
      values[kPt] = globalRefit.getPt();
      values[kPz] = globalRefit.getPz();
      values[kEta] = globalRefit.getEta();
      values[kPhi] = globalRefit.getPhi();

      // Helix DCA of the covariance-refitted global track w.r.t. the associated collision
      std::array<double, o2::dqconstants::defaults::NumTrkComponents> dca{o2::dqconstants::InvalidValueF, o2::dqconstants::InvalidValueF, o2::dqconstants::InvalidValueF};
      globalRefit.propagateToDCAhelix(fgMagField, {collision.posX(), collision.posY(), collision.posZ()}, dca);
      values[kMuonDCAx] = static_cast<float>(dca[o2::dqconstants::defaults::IndexDCAxy]);
      values[kMuonDCAy] = static_cast<float>(dca[o2::dqconstants::defaults::IndexDCAz]);
    }
  }
}

template <typename T>
void VarManager::FillTimeFrame(T const& tf, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }
  if constexpr (T::template contains<o2::aod::BCs>()) {
    values[kTFNBCs] = tf.size();
  }
  if constexpr (T::template contains<o2::aod::Collisions>()) {
    values[kTFNCollisions] = tf.size();
  }
  if constexpr (T::template contains<o2::aod::McCollisions>()) {
    values[kTFNMCCollisions] = tf.size();
  }
  if constexpr (T::template contains<o2::aod::Tracks>()) {
    values[kTFNTracks] = tf.size();
  }
  if constexpr (T::template contains<o2::aod::FwdTracks>()) {
    values[kTFNMuons] = tf.size();
  }
  if constexpr (T::template contains<o2::aod::MFTTracks>()) {
    values[kTFNMFTs] = tf.size();
  }
}

template <typename T>
void VarManager::FillBC(T const& bc, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }
  values[kRunNo] = bc.runNumber();
  values[kBC] = bc.globalBC();
  values[kBCOrbit] = bc.globalBC() % o2::constants::lhc::LHCMaxBunches;
  values[kTimestamp] = bc.timestamp();
  values[kTimeFromSOR] = (fgSOR > 0 ? (bc.timestamp() - fgSOR) / o2::dqconstants::MillisecondsPerMinute : o2::dqconstants::InvalidValueF);
}

template <uint32_t fillMap, typename T>
void VarManager::FillEvent(T const& event, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  if constexpr ((fillMap & CollisionTimestamp) > 0) {
    values[kTimestamp] = event.timestamp();
  }

  if (fgUsedVars[kCollisionRandom]) {
    values[kCollisionRandom] = gRandom->Rndm();
  }

  if (fgUsedVars[kRandomPsi2] || fgUsedVars[kDeltaPhiPairRandom] || fgUsedVars[kDeltaPhi_Random] || fgUsedVars[kCos2DeltaPhi_Random]) {
    values[kRandomPsi2] = gRandom->Uniform(-o2::constants::math::PIHalf, o2::constants::math::PIHalf);
  }

  if constexpr ((fillMap & Collision) > 0) {
    // TODO: trigger info from the event selection requires a separate flag
    //       so that it can be switched off independently of the rest of Collision variables (e.g. if event selection is not available)

    if (fgUsedVars[kIsNoITSROFBorder]) {
      values[kIsNoITSROFBorder] = event.selection_bit(o2::aod::evsel::kNoITSROFrameBorder);
    }
    if (fgUsedVars[kTrackOccupancyInTimeRange]) {
      values[kTrackOccupancyInTimeRange] = event.trackOccupancyInTimeRange();
    }
    if (fgUsedVars[kFT0COccupancyInTimeRange]) {
      values[kFT0COccupancyInTimeRange] = event.ft0cOccupancyInTimeRange();
    }
    if (fgUsedVars[kNoCollInTimeRangeStandard]) {
      values[kNoCollInTimeRangeStandard] = event.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStandard);
    }
    if (fgUsedVars[kIsTVXTriggered]) {
      values[kIsTVXTriggered] = event.selection_bit(o2::aod::evsel::kIsTriggerTVX);
    }
    if (fgUsedVars[kIsNoTFBorder]) {
      values[kIsNoTFBorder] = event.selection_bit(o2::aod::evsel::kNoTimeFrameBorder);
    }
    if (fgUsedVars[kIsTriggerZNAZNC]) {
      values[kIsTriggerZNAZNC] = static_cast<float>(event.selection_bit(o2::aod::evsel::kIsBBZNA) && event.selection_bit(o2::aod::evsel::kIsBBZNC));
    }
    if (fgUsedVars[kIsNoSameBunch]) {
      values[kIsNoSameBunch] = event.selection_bit(o2::aod::evsel::kNoSameBunchPileup);
    }
    if (fgUsedVars[kIsGoodZvtxFT0vsPV]) {
      values[kIsGoodZvtxFT0vsPV] = event.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV);
    }
    if (fgUsedVars[kIsVertexITSTPC]) {
      values[kIsVertexITSTPC] = event.selection_bit(o2::aod::evsel::kIsVertexITSTPC);
    }
    if (fgUsedVars[kIsVertexTOFmatched]) {
      values[kIsVertexTOFmatched] = event.selection_bit(o2::aod::evsel::kIsVertexTOFmatched);
    }
    if (fgUsedVars[kIsSel8]) {
      values[kIsSel8] = static_cast<float>(event.selection_bit(o2::aod::evsel::kIsTriggerTVX) && event.selection_bit(o2::aod::evsel::kNoITSROFrameBorder) && event.selection_bit(o2::aod::evsel::kNoTimeFrameBorder));
    }
    if (fgUsedVars[kIsGoodITSLayer3]) {
      values[kIsGoodITSLayer3] = event.selection_bit(o2::aod::evsel::kIsGoodITSLayer3);
    }
    if (fgUsedVars[kIsGoodITSLayer0123]) {
      values[kIsGoodITSLayer0123] = event.selection_bit(o2::aod::evsel::kIsGoodITSLayer0123);
    }
    if (fgUsedVars[kIsGoodITSLayersAll]) {
      values[kIsGoodITSLayersAll] = event.selection_bit(o2::aod::evsel::kIsGoodITSLayersAll);
    }
    if (fgUsedVars[kIsINT7]) {
      values[kIsINT7] = static_cast<float>(event.alias_bit(kINT7) > 0);
    }
    if (fgUsedVars[kIsEMC7]) {
      values[kIsEMC7] = static_cast<float>(event.alias_bit(kEMC7) > 0);
    }
    if (fgUsedVars[kIsINT7inMUON]) {
      values[kIsINT7inMUON] = static_cast<float>(event.alias_bit(kINT7inMUON) > 0);
    }
    if (fgUsedVars[kIsMuonSingleLowPt7]) {
      values[kIsMuonSingleLowPt7] = static_cast<float>(event.alias_bit(kMuonSingleLowPt7) > 0);
    }
    if (fgUsedVars[kIsMuonSingleHighPt7]) {
      values[kIsMuonSingleHighPt7] = static_cast<float>(event.alias_bit(kMuonSingleHighPt7) > 0);
    }
    if (fgUsedVars[kIsMuonUnlikeLowPt7]) {
      values[kIsMuonUnlikeLowPt7] = static_cast<float>(event.alias_bit(kMuonUnlikeLowPt7) > 0);
    }
    if (fgUsedVars[kIsMuonLikeLowPt7]) {
      values[kIsMuonLikeLowPt7] = static_cast<float>(event.alias_bit(kMuonLikeLowPt7) > 0);
    }
    if (fgUsedVars[kIsCUP8]) {
      values[kIsCUP8] = static_cast<float>(event.alias_bit(kCUP8) > 0);
    }
    if (fgUsedVars[kIsCUP9]) {
      values[kIsCUP9] = static_cast<float>(event.alias_bit(kCUP9) > 0);
    }
    if (fgUsedVars[kIsMUP10]) {
      values[kIsMUP10] = static_cast<float>(event.alias_bit(kMUP10) > 0);
    }
    if (fgUsedVars[kIsMUP11]) {
      values[kIsMUP11] = static_cast<float>(event.alias_bit(kMUP11) > 0);
    }
    values[kVtxX] = event.posX();
    values[kVtxY] = event.posY();
    values[kVtxZ] = event.posZ();
    values[kVtxNcontrib] = event.numContrib();
    values[kVtxCovXX] = event.covXX();
    values[kVtxCovXY] = event.covXY();
    values[kVtxCovXZ] = event.covXZ();
    values[kVtxCovYY] = event.covYY();
    values[kVtxCovYZ] = event.covYZ();
    values[kVtxCovZZ] = event.covZZ();
    values[kVtxChi2] = event.chi2();
    values[kCollisionTime] = event.collisionTime();
    values[kCollisionTimeRes] = event.collisionTimeRes();
  }

  if constexpr ((fillMap & CollisionCentRun2) > 0) {
    values[kCentVZERO] = event.centRun2V0M();
  }

  if constexpr ((fillMap & CollisionCent) > 0 || (fillMap & ReducedEventExtended) > 0) {
    if constexpr ((fillMap & CollisionMC) == 0) {
      values[kCentFT0C] = event.centFT0C();
      values[kCentFT0A] = event.centFT0A();
      values[kCentFT0M] = event.centFT0M();
    }
  }

  if constexpr ((fillMap & CollisionMult) > 0 || (fillMap & ReducedEventExtended) > 0) {
    values[kMultFV0A] = event.multFV0A();
    values[kMultFT0A] = event.multFT0A();
    values[kMultFT0C] = event.multFT0C();
    values[kMultFDDA] = event.multFDDA();
    values[kMultFDDC] = event.multFDDC();
    values[kMultTPC] = event.multTPC();
    values[kMultFV0C] = event.multFV0C();
    values[kMultZNA] = event.multZNA();
    values[kMultZNC] = event.multZNC();
    values[kMultTracklets] = event.multTracklets();
    values[kVtxNcontribReal] = event.multNTracksPV();
  }

  if constexpr ((fillMap & CollisionMultExtra) > 0 || (fillMap & ReducedEventMultExtra) > 0) {
    values[kMultNTracksHasITS] = event.multNTracksHasITS();
    values[kMultNTracksHasTPC] = event.multNTracksHasTPC();
    values[kMultNTracksHasTOF] = event.multNTracksHasTOF();
    values[kMultNTracksHasTRD] = event.multNTracksHasTRD();
    values[kMultNTracksITSOnly] = event.multNTracksITSOnly();
    values[kMultNTracksTPCOnly] = event.multNTracksTPCOnly();
    values[kMultNTracksITSTPC] = event.multNTracksITSTPC();
    values[kMultNTracksPVeta1] = event.multNTracksPVeta1();
    values[kMultNTracksPVetaHalf] = event.multNTracksPVetaHalf();
    values[kMultAllTracksTPCOnly] = event.multAllTracksTPCOnly();
    values[kMultAllTracksITSTPC] = event.multAllTracksITSTPC();
    values[kTrackOccupancyInTimeRange] = event.trackOccupancyInTimeRange();
    values[kFT0COccupancyInTimeRange] = event.ft0cOccupancyInTimeRange();
    if constexpr ((fillMap & ReducedEventMultExtra) > 0) {
      values[kNTPCcontribLongA] = event.nTPCoccupContribLongA();
      values[kNTPCcontribLongC] = event.nTPCoccupContribLongC();
      values[kNTPCcontribShortA] = event.nTPCoccupContribShortA();
      values[kNTPCcontribShortC] = event.nTPCoccupContribShortC();
      values[kNTPCmeanTimeLongA] = event.nTPCoccupMeanTimeLongA();
      values[kNTPCmeanTimeLongC] = event.nTPCoccupMeanTimeLongC();
      values[kNTPCmeanTimeShortA] = event.nTPCoccupMeanTimeShortA();
      values[kNTPCmeanTimeShortC] = event.nTPCoccupMedianTimeShortC();
      values[kNTPCmedianTimeLongA] = event.nTPCoccupMedianTimeLongA();
      values[kNTPCmedianTimeLongC] = event.nTPCoccupMedianTimeLongC();
      values[kNTPCmedianTimeShortA] = event.nTPCoccupMedianTimeShortA();
      values[kNTPCmedianTimeShortC] = event.nTPCoccupMedianTimeShortC();
    }
  }
  // TODO: need to add EvSels and Cents tables, etc. in case of the central data model

  if constexpr ((fillMap & ReducedEvent) > 0) {
    values[kRunNo] = event.runNumber();
    values[kVtxX] = event.posX();
    values[kVtxY] = event.posY();
    values[kVtxZ] = event.posZ();
    values[kVtxNcontrib] = event.numContrib();
    if (fgUsedVars[kIsDoubleGap] || fgUsedVars[kIsSingleGap] || fgUsedVars[kIsSingleGapA] || fgUsedVars[kIsSingleGapC] || fgUsedVars[kIsNoGap]) {
      values[kIsDoubleGap] = static_cast<float>(event.tag_bit(EventTagBits::kUPCDoubleGap) > 0);
      values[kIsSingleGapA] = static_cast<float>(event.tag_bit(EventTagBits::kUPCSingleGapA) > 0);
      values[kIsSingleGapC] = static_cast<float>(event.tag_bit(EventTagBits::kUPCSingleGapC) > 0);
      values[kIsSingleGap] = static_cast<float>(values[kIsSingleGapA] != 0.0 || values[kIsSingleGapC] != 0.0);
      values[kIsNoGap] = static_cast<float>(values[kIsDoubleGap] == 0.0 && values[kIsSingleGap] == 0.0);
    }
    if (fgUsedVars[kIsITSUPCMode]) {
      values[kIsITSUPCMode] = static_cast<float>(event.tag_bit(EventTagBits::kUPCITSUPCMode) > 0);
    }
    if (fgUsedVars[kTagHasCollisionInITSROF] || fgUsedVars[kTagHasCollisionInPreviousITSROF] || fgUsedVars[kTagHasCollisionInNextITSROF] || fgUsedVars[kTagHasHadronicCollisionInITSROF] || fgUsedVars[kTagHasHadronicCollisionInPreviousITSROF] || fgUsedVars[kTagHasHadronicCollisionInNextITSROF]) {
      values[kTagHasCollisionInITSROF] = static_cast<float>(event.tag_bit(EventTagBits::kHasCollisionInITSROF) > 0);
      values[kTagHasCollisionInPreviousITSROF] = static_cast<float>(event.tag_bit(EventTagBits::kHasCollisionInPreviousITSROF) > 0);
      values[kTagHasCollisionInNextITSROF] = static_cast<float>(event.tag_bit(EventTagBits::kHasCollisionInNextITSROF) > 0);
      values[kTagHasHadronicCollisionInITSROF] = static_cast<float>(event.tag_bit(EventTagBits::kHasHadronicCollisionInITSROF) > 0);
      values[kTagHasHadronicCollisionInPreviousITSROF] = static_cast<float>(event.tag_bit(EventTagBits::kHasHadronicCollisionInPreviousITSROF) > 0);
      values[kTagHasHadronicCollisionInNextITSROF] = static_cast<float>(event.tag_bit(EventTagBits::kHasHadronicCollisionInNextITSROF) > 0);
    }
    values[kCollisionTime] = event.collisionTime();
    values[kCollisionTimeRes] = event.collisionTimeRes();
  }

  if constexpr ((fillMap & ReducedEventExtended) > 0) {
    values[kBC] = event.globalBC();
    values[kBCOrbit] = event.globalBC() % o2::constants::lhc::LHCMaxBunches;
    values[kTimestamp] = event.timestamp();
    values[kTimeFromSOR] = (fgSOR > 0 ? (event.timestamp() - fgSOR) / o2::dqconstants::MillisecondsPerMinute : o2::dqconstants::InvalidValueF);
    values[kCentVZERO] = event.centRun2V0M();
    values[kCentFT0C] = event.centFT0C();
    if (fgUsedVars[kIsNoITSROFBorderRecomputed]) {
      uint16_t bcInITSROF = (event.globalBC() + o2::constants::lhc::LHCMaxBunches - fgITSROFbias) % fgITSROFlength;
      values[kIsNoITSROFBorderRecomputed] = bcInITSROF > fgITSROFBorderMarginLow && bcInITSROF < fgITSROFlength - fgITSROFBorderMarginHigh ? 1.0 : 0.0;
    }
    if (fgUsedVars[kIsNoITSROFBorder]) {
      values[kIsNoITSROFBorder] = static_cast<float>(event.selection_bit(o2::aod::evsel::kNoITSROFrameBorder) > 0);
    }
    if (fgUsedVars[kIsTVXTriggered]) {
      values[kIsTVXTriggered] = static_cast<float>(event.selection_bit(o2::aod::evsel::kIsTriggerTVX) > 0);
    }
    if (fgUsedVars[kIsNoTFBorder]) {
      values[kIsNoTFBorder] = static_cast<float>(event.selection_bit(o2::aod::evsel::kNoTimeFrameBorder) > 0);
    }
    if (fgUsedVars[kNoCollInTimeRangeStandard]) {
      values[kNoCollInTimeRangeStandard] = static_cast<float>(event.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStandard) > 0);
    }
    if (fgUsedVars[kIsNoSameBunch]) {
      values[kIsNoSameBunch] = static_cast<float>(event.selection_bit(o2::aod::evsel::kNoSameBunchPileup) > 0);
    }
    if (fgUsedVars[kIsTriggerZNAZNC]) {
      values[kIsTriggerZNAZNC] = static_cast<float>(event.selection_bit(o2::aod::evsel::kIsBBZNA) && event.selection_bit(o2::aod::evsel::kIsBBZNC));
    }
    if (fgUsedVars[kIsGoodZvtxFT0vsPV]) {
      values[kIsGoodZvtxFT0vsPV] = static_cast<float>(event.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV) > 0);
    }
    if (fgUsedVars[kIsVertexITSTPC]) {
      values[kIsVertexITSTPC] = static_cast<float>(event.selection_bit(o2::aod::evsel::kIsVertexITSTPC) > 0);
    }
    if (fgUsedVars[kIsVertexTOFmatched]) {
      values[kIsVertexTOFmatched] = static_cast<float>(event.selection_bit(o2::aod::evsel::kIsVertexTOFmatched) > 0);
    }
    if (fgUsedVars[kIsSel8]) {
      values[kIsSel8] = static_cast<float>(event.selection_bit(o2::aod::evsel::kIsTriggerTVX) && event.selection_bit(o2::aod::evsel::kNoTimeFrameBorder) && event.selection_bit(o2::aod::evsel::kNoITSROFrameBorder));
    }
    if (fgUsedVars[kIsGoodITSLayer3]) {
      values[kIsGoodITSLayer3] = event.selection_bit(o2::aod::evsel::kIsGoodITSLayer3);
    }
    if (fgUsedVars[kIsGoodITSLayer0123]) {
      values[kIsGoodITSLayer0123] = event.selection_bit(o2::aod::evsel::kIsGoodITSLayer0123);
    }
    if (fgUsedVars[kIsGoodITSLayersAll]) {
      values[kIsGoodITSLayersAll] = event.selection_bit(o2::aod::evsel::kIsGoodITSLayersAll);
    }
    if (fgUsedVars[kIsINT7]) {
      values[kIsINT7] = static_cast<float>(event.alias_bit(kINT7) > 0);
    }
    if (fgUsedVars[kIsEMC7]) {
      values[kIsEMC7] = static_cast<float>(event.alias_bit(kEMC7) > 0);
    }
    if (fgUsedVars[kIsINT7inMUON]) {
      values[kIsINT7inMUON] = static_cast<float>(event.alias_bit(kINT7inMUON) > 0);
    }
    if (fgUsedVars[kIsMuonSingleLowPt7]) {
      values[kIsMuonSingleLowPt7] = static_cast<float>(event.alias_bit(kMuonSingleLowPt7) > 0);
    }
    if (fgUsedVars[kIsMuonSingleHighPt7]) {
      values[kIsMuonSingleHighPt7] = static_cast<float>(event.alias_bit(kMuonSingleHighPt7) > 0);
    }
    if (fgUsedVars[kIsMuonUnlikeLowPt7]) {
      values[kIsMuonUnlikeLowPt7] = static_cast<float>(event.alias_bit(kMuonUnlikeLowPt7) > 0);
    }
    if (fgUsedVars[kIsMuonLikeLowPt7]) {
      values[kIsMuonLikeLowPt7] = static_cast<float>(event.alias_bit(kMuonLikeLowPt7) > 0);
    }
    if (fgUsedVars[kIsCUP8]) {
      values[kIsCUP8] = static_cast<float>(event.alias_bit(kCUP8) > 0);
    }
    if (fgUsedVars[kIsCUP9]) {
      values[kIsCUP9] = static_cast<float>(event.alias_bit(kCUP9) > 0);
    }
    if (fgUsedVars[kIsMUP10]) {
      values[kIsMUP10] = static_cast<float>(event.alias_bit(kMUP10) > 0);
    }
    if (fgUsedVars[kIsMUP11]) {
      values[kIsMUP11] = static_cast<float>(event.alias_bit(kMUP11) > 0);
    }
  }

  if constexpr ((fillMap & ReducedEventVtxCov) > 0) {
    values[kVtxCovXX] = event.covXX();
    values[kVtxCovXY] = event.covXY();
    values[kVtxCovXZ] = event.covXZ();
    values[kVtxCovYY] = event.covYY();
    values[kVtxCovYZ] = event.covYZ();
    values[kVtxCovZZ] = event.covZZ();
    values[kVtxChi2] = event.chi2();
  }

  if constexpr ((fillMap & ReducedEventQvector) > 0) {
    values[kQ1X0A] = event.q1x0a();
    values[kQ1Y0A] = event.q1y0a();
    values[kQ1X0B] = event.q1x0b();
    values[kQ1Y0B] = event.q1y0b();
    values[kQ1X0C] = event.q1x0c();
    values[kQ1Y0C] = event.q1y0c();
    values[kQ2X0A] = event.q2x0a();
    values[kQ2Y0A] = event.q2y0a();
    values[kQ2X0B] = event.q2x0b();
    values[kQ2Y0B] = event.q2y0b();
    values[kQ2X0C] = event.q2x0c();
    values[kQ2Y0C] = event.q2y0c();
    values[kMultA] = event.multa();
    values[kMultB] = event.multb();
    values[kMultC] = event.multc();
    values[kQ3X0A] = event.q3x0a();
    values[kQ3Y0A] = event.q3y0a();
    values[kQ3X0B] = event.q3x0b();
    values[kQ3Y0B] = event.q3y0b();
    values[kQ3X0C] = event.q3x0c();
    values[kQ3Y0C] = event.q3y0c();
    values[kQ4X0A] = event.q4x0a();
    values[kQ4Y0A] = event.q4y0a();
    values[kQ4X0B] = event.q4x0b();
    values[kQ4Y0B] = event.q4y0b();
    values[kQ4X0C] = event.q4x0c();
    values[kQ4Y0C] = event.q4y0c();

    EventPlaneHelper epHelper;
    float Psi2A = epHelper.GetEventPlane(values[kQ2X0A], values[kQ2Y0A], 2);
    float Psi2B = epHelper.GetEventPlane(values[kQ2X0B], values[kQ2Y0B], 2);
    float Psi2C = epHelper.GetEventPlane(values[kQ2X0C], values[kQ2Y0C], 2);

    values[VarManager::kPsi2A] = Psi2A;
    values[VarManager::kPsi2B] = Psi2B;
    values[VarManager::kPsi2C] = Psi2C;

    if constexpr ((fillMap & ReducedEventQvectorExtra) > 0) {
      values[kQ42XA] = event.q42xa();
      values[kQ42YA] = event.q42ya();
      values[kQ23XA] = event.q23xa();
      values[kQ23YA] = event.q23ya();
      values[kS11A] = event.s11a();
      values[kS12A] = event.s12a();
      values[kS13A] = event.s13a();
      values[kS31A] = event.s31a();
    }

    if constexpr ((fillMap & ReducedEventRefFlow) > 0) {
      values[kMultA] = event.multa();
      values[kCORR2REFetagap] = event.corr2refetagap();
      values[kM11REFetagap] = event.m11refetagap();
      values[kCORR2REF] = std::isnan(values[kM11REF]) || std::isinf(values[kM11REF]) || std::isnan(values[kCORR2REF]) || std::isinf(values[kCORR2REF]) || std::isnan(values[kM1111REF]) || std::isinf(values[kM1111REF]) || std::isnan(values[kCORR4REF]) || std::isinf(values[kCORR4REF]) ? 0 : event.corr2ref();
      values[kCORR4REF] = std::isnan(values[kM1111REF]) || std::isinf(values[kM1111REF]) || std::isnan(values[kCORR4REF]) || std::isinf(values[kCORR4REF]) || std::isnan(values[kM11REF]) || std::isinf(values[kM11REF]) || std::isnan(values[kCORR2REF]) || std::isinf(values[kCORR2REF]) ? 0 : event.corr4ref();
      values[kCORR2CORR4REF] = std::isnan(values[kM11M1111REF]) || std::isinf(values[kM11M1111REF]) || std::isnan(values[kCORR2CORR4REF]) || std::isinf(values[kCORR2CORR4REF]) ? 0 : event.corr2ref() * event.corr4ref();
      values[kM11REF] = !(std::isnan(values[kM11REF]) || std::isinf(values[kM11REF]) || std::isnan(values[kCORR2REF]) || std::isinf(values[kCORR2REF]) || std::isnan(values[kM1111REF]) || std::isinf(values[kM1111REF]) || std::isnan(values[kCORR4REF]) || std::isinf(values[kCORR4REF])) ? event.m11ref() : 0;
      values[kM1111REF] = !(std::isnan(values[kM1111REF]) || std::isinf(values[kM1111REF]) || std::isnan(values[kCORR4REF]) || std::isinf(values[kCORR4REF]) || std::isnan(values[kM11REF]) || std::isinf(values[kM11REF]) || std::isnan(values[kCORR2REF]) || std::isinf(values[kCORR2REF])) ? event.m1111ref() : 0;
      values[kM11M1111REF] = !(std::isnan(values[kM11M1111REF]) || std::isinf(values[kM11M1111REF]) || std::isnan(values[kCORR2CORR4REF]) || std::isinf(values[kCORR2CORR4REF])) ? event.m11ref() * event.m1111ref() : 0;
    }
  }

  if constexpr ((fillMap & CollisionQvect) > 0) {
    values[kQ1X0A] = o2::dqconstants::InvalidValueF;
    values[kQ1Y0A] = o2::dqconstants::InvalidValueF;
    values[kQ1X0B] = o2::dqconstants::InvalidValueF;
    values[kQ1Y0B] = o2::dqconstants::InvalidValueF;
    values[kQ1X0C] = o2::dqconstants::InvalidValueF;
    values[kQ1Y0C] = o2::dqconstants::InvalidValueF;
    // values[kQ2X0A] = (event.qvecBPosRe() * event.nTrkBPos() + event.qvecBNegRe() * event.nTrkBNeg()) / (event.nTrkBPos() + event.nTrkBNeg());
    // values[kQ2Y0A] = (event.qvecBPosIm() * event.nTrkBPos() + event.qvecBNegIm() * event.nTrkBNeg()) / (event.nTrkBPos() + event.nTrkBNeg());
    values[kQ2X0A] = event.qvecBAllRe();
    values[kQ2Y0A] = event.qvecBAllIm();
    values[kQ2X0APOS] = event.qvecBPosRe();
    values[kQ2Y0APOS] = event.qvecBPosIm();
    values[kQ2X0ANEG] = event.qvecBNegRe();
    values[kQ2Y0ANEG] = event.qvecBNegIm();
    values[kQ2X0B] = event.qvecFT0ARe();
    values[kQ2Y0B] = event.qvecFT0AIm();
    values[kQ2X0C] = event.qvecFT0CRe();
    values[kQ2Y0C] = event.qvecFT0CIm();
    values[kMultA] = event.nTrkBPos() + event.nTrkBNeg();
    values[kMultAPOS] = event.nTrkBPos();
    values[kMultANEG] = event.nTrkBNeg();
    values[kMultB] = event.sumAmplFT0A();
    values[kMultC] = event.sumAmplFT0C();
    values[kQ3X0A] = o2::dqconstants::InvalidValueF;
    values[kQ3Y0A] = o2::dqconstants::InvalidValueF;
    values[kQ3X0B] = o2::dqconstants::InvalidValueF;
    values[kQ3Y0B] = o2::dqconstants::InvalidValueF;
    values[kQ3X0C] = o2::dqconstants::InvalidValueF;
    values[kQ3Y0C] = o2::dqconstants::InvalidValueF;
    values[kQ4X0A] = o2::dqconstants::InvalidValueF;
    values[kQ4Y0A] = o2::dqconstants::InvalidValueF;
    values[kQ4X0B] = o2::dqconstants::InvalidValueF;
    values[kQ4Y0B] = o2::dqconstants::InvalidValueF;
    values[kQ4X0C] = o2::dqconstants::InvalidValueF;
    values[kQ4Y0C] = o2::dqconstants::InvalidValueF;

    values[kQ2YYAB] = values[kQ2Y0A] * values[kQ2Y0B];
    values[kQ2XXAB] = values[kQ2X0A] * values[kQ2X0B];
    values[kQ2XYAB] = values[kQ2X0A] * values[kQ2Y0B];
    values[kQ2YXAB] = values[kQ2Y0A] * values[kQ2X0B];
    values[kQ2YYAC] = values[kQ2Y0A] * values[kQ2Y0C];
    values[kQ2XXAC] = values[kQ2X0A] * values[kQ2X0C];
    values[kQ2XYAC] = values[kQ2X0A] * values[kQ2Y0C];
    values[kQ2YXAC] = values[kQ2Y0A] * values[kQ2X0C];
    values[kQ2YYBC] = values[kQ2Y0B] * values[kQ2Y0C];
    values[kQ2XXBC] = values[kQ2X0B] * values[kQ2X0C];
    values[kQ2XYBC] = values[kQ2X0B] * values[kQ2Y0C];
    values[kQ2YXBC] = values[kQ2Y0B] * values[kQ2X0C];

    EventPlaneHelper epHelper;
    float Psi2A = epHelper.GetEventPlane(values[kQ2X0A], values[kQ2Y0A], 2);
    float Psi2APOS = epHelper.GetEventPlane(values[kQ2X0APOS], values[kQ2Y0APOS], 2);
    float Psi2ANEG = epHelper.GetEventPlane(values[kQ2X0ANEG], values[kQ2Y0ANEG], 2);
    float Psi2B = epHelper.GetEventPlane(values[kQ2X0B], values[kQ2Y0B], 2);
    float Psi2C = epHelper.GetEventPlane(values[kQ2X0C], values[kQ2Y0C], 2);

    values[kPsi2A] = Psi2A;
    values[kPsi2APOS] = Psi2APOS;
    values[kPsi2ANEG] = Psi2ANEG;
    values[kPsi2B] = Psi2B;
    values[kPsi2C] = Psi2C;

    float R2SP_AB = (values[kQ2X0A] * values[kQ2X0B] + values[kQ2Y0A] * values[kQ2Y0B]);
    float R2SP_APOSB = (values[kQ2X0APOS] * values[kQ2X0B] + values[kQ2Y0APOS] * values[kQ2Y0B]);
    float R2SP_ANEGB = (values[kQ2X0ANEG] * values[kQ2X0B] + values[kQ2Y0ANEG] * values[kQ2Y0B]);
    float R2SP_AC = (values[kQ2X0A] * values[kQ2X0C] + values[kQ2Y0A] * values[kQ2Y0C]);
    float R2SP_APOSC = (values[kQ2X0APOS] * values[kQ2X0C] + values[kQ2Y0APOS] * values[kQ2Y0C]);
    float R2SP_ANEGC = (values[kQ2X0ANEG] * values[kQ2X0C] + values[kQ2Y0ANEG] * values[kQ2Y0C]);
    float R2SP_BC = (values[kQ2X0B] * values[kQ2X0C] + values[kQ2Y0B] * values[kQ2Y0C]);
    float R2SP_AB_Im = (values[kQ2Y0A] * values[kQ2X0B] - values[kQ2X0A] * values[kQ2Y0B]);
    float R2SP_AC_Im = (values[kQ2Y0A] * values[kQ2X0C] - values[kQ2X0A] * values[kQ2Y0C]);
    float R2SP_BC_Im = (values[kQ2Y0B] * values[kQ2X0C] - values[kQ2X0B] * values[kQ2Y0C]);
    values[kR2SP_AB] = std::isnan(R2SP_AB) || std::isinf(R2SP_AB) ? 0. : R2SP_AB;
    values[kR2SP_FT0CTPCPOS] = std::isnan(R2SP_APOSB) || std::isinf(R2SP_APOSB) ? 0. : R2SP_APOSB;
    values[kR2SP_FT0CTPCNEG] = std::isnan(R2SP_ANEGB) || std::isinf(R2SP_ANEGB) ? 0. : R2SP_ANEGB;
    values[kWR2SP_AB] = std::isnan(R2SP_AB) || std::isinf(R2SP_AB) ? 0. : 1.0;
    values[kR2SP_AC] = std::isnan(R2SP_AC) || std::isinf(R2SP_AC) ? 0. : R2SP_AC;
    values[kR2SP_FT0ATPCPOS] = std::isnan(R2SP_APOSC) || std::isinf(R2SP_APOSC) ? 0. : R2SP_APOSC;
    values[kR2SP_FT0ATPCNEG] = std::isnan(R2SP_ANEGC) || std::isinf(R2SP_ANEGC) ? 0. : R2SP_ANEGC;
    values[kWR2SP_AC] = std::isnan(R2SP_AC) || std::isinf(R2SP_AC) ? 0. : 1.0;
    values[kR2SP_BC] = std::isnan(R2SP_BC) || std::isinf(R2SP_BC) ? 0. : R2SP_BC;
    values[kWR2SP_BC] = std::isnan(R2SP_BC) || std::isinf(R2SP_BC) ? 0. : 1.0;
    values[kR2SP_AB_Im] = std::isnan(R2SP_AB_Im) || std::isinf(R2SP_AB_Im) ? 0. : R2SP_AB_Im;
    values[kWR2SP_AB_Im] = std::isnan(R2SP_AB_Im) || std::isinf(R2SP_AB_Im) ? 0. : 1.0;
    values[kR2SP_AC_Im] = std::isnan(R2SP_AC_Im) || std::isinf(R2SP_AC_Im) ? 0. : R2SP_AC_Im;
    values[kWR2SP_AC_Im] = std::isnan(R2SP_AC_Im) || std::isinf(R2SP_AC_Im) ? 0. : 1.0;
    values[kR2SP_BC_Im] = std::isnan(R2SP_BC_Im) || std::isinf(R2SP_BC_Im) ? 0. : R2SP_BC_Im;
    values[kWR2SP_BC_Im] = std::isnan(R2SP_BC_Im) || std::isinf(R2SP_BC_Im) ? 0. : 1.0;

    float R2EP_AB = std::isnan(Psi2A) || std::isinf(Psi2A) || std::isnan(Psi2B) || std::isinf(Psi2B) ? 0. : std::cos(2 * (Psi2A - Psi2B));
    float R2EP_AC = std::isnan(Psi2A) || std::isinf(Psi2A) || std::isnan(Psi2C) || std::isinf(Psi2C) ? 0. : std::cos(2 * (Psi2A - Psi2C));
    float R2EP_BC = std::isnan(Psi2B) || std::isinf(Psi2B) || std::isnan(Psi2C) || std::isinf(Psi2C) ? 0. : std::cos(2 * (Psi2B - Psi2C));
    float R2EP_AB_Im = std::isnan(Psi2A) || std::isinf(Psi2A) || std::isnan(Psi2B) || std::isinf(Psi2B) ? 0. : std::sin(2 * (Psi2A - Psi2B));
    float R2EP_AC_Im = std::isnan(Psi2A) || std::isinf(Psi2A) || std::isnan(Psi2C) || std::isinf(Psi2C) ? 0. : std::sin(2 * (Psi2A - Psi2C));
    float R2EP_BC_Im = std::isnan(Psi2B) || std::isinf(Psi2B) || std::isnan(Psi2C) || std::isinf(Psi2C) ? 0. : std::sin(2 * (Psi2B - Psi2C));
    values[kR2EP_AB] = std::isnan(R2EP_AB) || std::isinf(R2EP_AB) ? 0. : R2EP_AB;
    values[kWR2EP_AB] = std::isnan(R2EP_AB) || std::isinf(R2EP_AB) ? 0. : 1.0;
    values[kR2EP_AC] = std::isnan(R2EP_AC) || std::isinf(R2EP_AC) ? 0. : R2EP_AC;
    values[kWR2EP_AC] = std::isnan(R2EP_AC) || std::isinf(R2EP_AC) ? 0. : 1.0;
    values[kR2EP_BC] = std::isnan(R2EP_BC) || std::isinf(R2EP_BC) ? 0. : R2EP_BC;
    values[kWR2EP_BC] = std::isnan(R2EP_BC) || std::isinf(R2EP_BC) ? 0. : 1.0;
    values[kR2EP_AB_Im] = std::isnan(R2EP_AB_Im) || std::isinf(R2EP_AB_Im) ? 0. : R2EP_AB_Im;
    values[kWR2EP_AB_Im] = std::isnan(R2EP_AB_Im) || std::isinf(R2EP_AB_Im) ? 0. : 1.0;
    values[kR2EP_AC_Im] = std::isnan(R2EP_AC_Im) || std::isinf(R2EP_AC_Im) ? 0. : R2EP_AC_Im;
    values[kWR2EP_AC_Im] = std::isnan(R2EP_AC_Im) || std::isinf(R2EP_AC_Im) ? 0. : 1.0;
    values[kR2EP_BC_Im] = std::isnan(R2EP_BC_Im) || std::isinf(R2EP_BC_Im) ? 0. : R2EP_BC_Im;
    values[kWR2EP_BC_Im] = std::isnan(R2EP_BC_Im) || std::isinf(R2EP_BC_Im) ? 0. : 1.0;
  }

  if constexpr ((fillMap & CollisionQvectCentr) > 0) {
    values[kQ1X0A] = o2::dqconstants::InvalidValueF;
    values[kQ1Y0A] = o2::dqconstants::InvalidValueF;
    values[kQ1X0B] = o2::dqconstants::InvalidValueF;
    values[kQ1Y0B] = o2::dqconstants::InvalidValueF;
    values[kQ1X0C] = o2::dqconstants::InvalidValueF;
    values[kQ1Y0C] = o2::dqconstants::InvalidValueF;
    values[kQ2X0A] = event.qvecTPCallRe() / event.nTrkTPCall();
    values[kQ2Y0A] = event.qvecTPCallIm() / event.nTrkTPCall();
    values[kQ2X0APOS] = event.qvecTPCposRe();
    values[kQ2Y0APOS] = event.qvecTPCposIm();
    values[kQ2X0ANEG] = event.qvecTPCnegRe();
    values[kQ2Y0ANEG] = event.qvecTPCnegIm();
    values[kQ2X0B] = event.qvecFT0ARe();
    values[kQ2Y0B] = event.qvecFT0AIm();
    values[kQ2X0C] = event.qvecFT0CRe();
    values[kQ2Y0C] = event.qvecFT0CIm();
    values[kMultA] = event.nTrkTPCall();
    values[kMultAPOS] = event.nTrkTPCpos();
    values[kMultANEG] = event.nTrkTPCneg();
    values[kMultB] = event.sumAmplFT0A();
    values[kMultC] = event.sumAmplFT0C();
    values[kQ3X0A] = o2::dqconstants::InvalidValueF;
    values[kQ3Y0A] = o2::dqconstants::InvalidValueF;
    values[kQ3X0B] = o2::dqconstants::InvalidValueF;
    values[kQ3Y0B] = o2::dqconstants::InvalidValueF;
    values[kQ3X0C] = o2::dqconstants::InvalidValueF;
    values[kQ3Y0C] = o2::dqconstants::InvalidValueF;
    values[kQ4X0A] = o2::dqconstants::InvalidValueF;
    values[kQ4Y0A] = o2::dqconstants::InvalidValueF;
    values[kQ4X0B] = o2::dqconstants::InvalidValueF;
    values[kQ4Y0B] = o2::dqconstants::InvalidValueF;
    values[kQ4X0C] = o2::dqconstants::InvalidValueF;
    values[kQ4Y0C] = o2::dqconstants::InvalidValueF;

    EventPlaneHelper epHelper;
    float Psi2A = epHelper.GetEventPlane(values[kQ2X0A], values[kQ2Y0A], 2);
    float Psi2APOS = epHelper.GetEventPlane(values[kQ2X0APOS], values[kQ2Y0APOS], 2);
    float Psi2ANEG = epHelper.GetEventPlane(values[kQ2X0ANEG], values[kQ2Y0ANEG], 2);
    float Psi2B = epHelper.GetEventPlane(values[kQ2X0B], values[kQ2Y0B], 2);
    float Psi2C = epHelper.GetEventPlane(values[kQ2X0C], values[kQ2Y0C], 2);

    values[kPsi2A] = Psi2A;
    values[kPsi2APOS] = Psi2APOS;
    values[kPsi2ANEG] = Psi2ANEG;
    values[kPsi2B] = Psi2B;
    values[kPsi2C] = Psi2C;

    float R2SP_AB = (values[kQ2X0A] * values[kQ2X0B] + values[kQ2Y0A] * values[kQ2Y0B]);
    float R2SP_APOSB = (values[kQ2X0APOS] * values[kQ2X0B] + values[kQ2Y0APOS] * values[kQ2Y0B]);
    float R2SP_ANEGB = (values[kQ2X0ANEG] * values[kQ2X0B] + values[kQ2Y0ANEG] * values[kQ2Y0B]);
    float R2SP_AC = (values[kQ2X0A] * values[kQ2X0C] + values[kQ2Y0A] * values[kQ2Y0C]);
    float R2SP_APOSC = (values[kQ2X0APOS] * values[kQ2X0C] + values[kQ2Y0APOS] * values[kQ2Y0C]);
    float R2SP_ANEGC = (values[kQ2X0ANEG] * values[kQ2X0C] + values[kQ2Y0ANEG] * values[kQ2Y0C]);
    float R2SP_BC = (values[kQ2X0B] * values[kQ2X0C] + values[kQ2Y0B] * values[kQ2Y0C]);
    float R2SP_AB_Im = (values[kQ2Y0A] * values[kQ2X0B] - values[kQ2X0A] * values[kQ2Y0B]);
    float R2SP_AC_Im = (values[kQ2Y0A] * values[kQ2X0C] - values[kQ2X0A] * values[kQ2Y0C]);
    float R2SP_BC_Im = (values[kQ2Y0B] * values[kQ2X0C] - values[kQ2X0B] * values[kQ2Y0C]);
    values[kR2SP_AB] = std::isnan(R2SP_AB) || std::isinf(R2SP_AB) ? 0. : R2SP_AB;
    values[kR2SP_FT0CTPCPOS] = std::isnan(R2SP_APOSB) || std::isinf(R2SP_APOSB) ? 0. : R2SP_APOSB;
    values[kR2SP_FT0CTPCNEG] = std::isnan(R2SP_ANEGB) || std::isinf(R2SP_ANEGB) ? 0. : R2SP_ANEGB;
    values[kWR2SP_AB] = std::isnan(R2SP_AB) || std::isinf(R2SP_AB) ? 0. : 1.0;
    values[kR2SP_AC] = std::isnan(R2SP_AC) || std::isinf(R2SP_AC) ? 0. : R2SP_AC;
    values[kR2SP_FT0ATPCPOS] = std::isnan(R2SP_APOSC) || std::isinf(R2SP_APOSC) ? 0. : R2SP_APOSC;
    values[kR2SP_FT0ATPCNEG] = std::isnan(R2SP_ANEGC) || std::isinf(R2SP_ANEGC) ? 0. : R2SP_ANEGC;
    values[kWR2SP_AC] = std::isnan(R2SP_AC) || std::isinf(R2SP_AC) ? 0. : 1.0;
    values[kR2SP_BC] = std::isnan(R2SP_BC) || std::isinf(R2SP_BC) ? 0. : R2SP_BC;
    values[kWR2SP_BC] = std::isnan(R2SP_BC) || std::isinf(R2SP_BC) ? 0. : 1.0;
    values[kR2SP_AB_Im] = std::isnan(R2SP_AB_Im) || std::isinf(R2SP_AB_Im) ? 0. : R2SP_AB_Im;
    values[kWR2SP_AB_Im] = std::isnan(R2SP_AB_Im) || std::isinf(R2SP_AB_Im) ? 0. : 1.0;
    values[kR2SP_AC_Im] = std::isnan(R2SP_AC_Im) || std::isinf(R2SP_AC_Im) ? 0. : R2SP_AC_Im;
    values[kWR2SP_AC_Im] = std::isnan(R2SP_AC_Im) || std::isinf(R2SP_AC_Im) ? 0. : 1.0;
    values[kR2SP_BC_Im] = std::isnan(R2SP_BC_Im) || std::isinf(R2SP_BC_Im) ? 0. : R2SP_BC_Im;
    values[kWR2SP_BC_Im] = std::isnan(R2SP_BC_Im) || std::isinf(R2SP_BC_Im) ? 0. : 1.0;

    float R2EP_AB = std::isnan(Psi2A) || std::isinf(Psi2A) || std::isnan(Psi2B) || std::isinf(Psi2B) ? 0. : std::cos(2 * (Psi2A - Psi2B));
    float R2EP_AC = std::isnan(Psi2A) || std::isinf(Psi2A) || std::isnan(Psi2C) || std::isinf(Psi2C) ? 0. : std::cos(2 * (Psi2A - Psi2C));
    float R2EP_BC = std::isnan(Psi2B) || std::isinf(Psi2B) || std::isnan(Psi2C) || std::isinf(Psi2C) ? 0. : std::cos(2 * (Psi2B - Psi2C));
    float R2EP_AB_Im = std::isnan(Psi2A) || std::isinf(Psi2A) || std::isnan(Psi2B) || std::isinf(Psi2B) ? 0. : std::sin(2 * (Psi2A - Psi2B));
    float R2EP_AC_Im = std::isnan(Psi2A) || std::isinf(Psi2A) || std::isnan(Psi2C) || std::isinf(Psi2C) ? 0. : std::sin(2 * (Psi2A - Psi2C));
    float R2EP_BC_Im = std::isnan(Psi2B) || std::isinf(Psi2B) || std::isnan(Psi2C) || std::isinf(Psi2C) ? 0. : std::sin(2 * (Psi2B - Psi2C));
    values[kR2EP_AB] = std::isnan(R2EP_AB) || std::isinf(R2EP_AB) ? 0. : R2EP_AB;
    values[kWR2EP_AB] = std::isnan(R2EP_AB) || std::isinf(R2EP_AB) ? 0. : 1.0;
    values[kR2EP_AC] = std::isnan(R2EP_AC) || std::isinf(R2EP_AC) ? 0. : R2EP_AC;
    values[kWR2EP_AC] = std::isnan(R2EP_AC) || std::isinf(R2EP_AC) ? 0. : 1.0;
    values[kR2EP_BC] = std::isnan(R2EP_BC) || std::isinf(R2EP_BC) ? 0. : R2EP_BC;
    values[kWR2EP_BC] = std::isnan(R2EP_BC) || std::isinf(R2EP_BC) ? 0. : 1.0;
    values[kR2EP_AB_Im] = std::isnan(R2EP_AB_Im) || std::isinf(R2EP_AB_Im) ? 0. : R2EP_AB_Im;
    values[kWR2EP_AB_Im] = std::isnan(R2EP_AB_Im) || std::isinf(R2EP_AB_Im) ? 0. : 1.0;
    values[kR2EP_AC_Im] = std::isnan(R2EP_AC_Im) || std::isinf(R2EP_AC_Im) ? 0. : R2EP_AC_Im;
    values[kWR2EP_AC_Im] = std::isnan(R2EP_AC_Im) || std::isinf(R2EP_AC_Im) ? 0. : 1.0;
    values[kR2EP_BC_Im] = std::isnan(R2EP_BC_Im) || std::isinf(R2EP_BC_Im) ? 0. : R2EP_BC_Im;
    values[kWR2EP_BC_Im] = std::isnan(R2EP_BC_Im) || std::isinf(R2EP_BC_Im) ? 0. : 1.0;
  }

  if constexpr ((fillMap & CollisionMC) > 0) {
    values[kMCEventGeneratorId] = event.generatorsID();
    values[kMCEventSubGeneratorId] = event.getSubGeneratorId();
    values[kMCVtxX] = event.posX();
    values[kMCVtxY] = event.posY();
    values[kMCVtxZ] = event.posZ();
    values[kMCEventTime] = event.t();
    values[kMCEventWeight] = event.weight();
    values[kMCEventImpParam] = event.impactParameter();
    values[kMCEventPlaneAngle] = event.eventPlaneAngle();

    if constexpr (requires { event.bestCollisionCentFT0C(); }) {
      // WARNING: temporary solution, ongoing work to provide proper MC gen. centrality
      values[kMCEventCentrFT0C] = event.bestCollisionCentFT0C();
    }

    if constexpr (requires { event.multMCNParticlesEta05(); event.multMCNParticlesEta08(); event.multMCNParticlesEta10(); }) {
      values[kMultMCNParticlesEta05] = event.multMCNParticlesEta05();
      values[kMultMCNParticlesEta08] = event.multMCNParticlesEta08();
      values[kMultMCNParticlesEta10] = event.multMCNParticlesEta10();
    }
  }

  if constexpr ((fillMap & ReducedEventMC) > 0) {
    values[kMCEventGeneratorId] = event.generatorsID();
    values[kMCEventGeneratorId] = o2::dqconstants::InvalidValueF; // to be added in reduced events
    values[kMCVtxX] = event.mcPosX();
    values[kMCVtxY] = event.mcPosY();
    values[kMCVtxZ] = event.mcPosZ();
    values[kMCEventTime] = event.t();
    values[kMCEventWeight] = event.weight();
    values[kMCEventImpParam] = event.impactParameter();
    values[kMCEventCentrFT0C] = event.centFT0C();
    values[kMultMCNParticlesEta05] = event.multMCNParticlesEta05();
    values[kMultMCNParticlesEta08] = event.multMCNParticlesEta08();
    values[kMultMCNParticlesEta10] = event.multMCNParticlesEta10();
  }

  if constexpr ((fillMap & EventFilter) > 0 || (fillMap & RapidityGapFilter) > 0) {
    values[kIsDoubleGap] = static_cast<float>((event.eventFilter() & (static_cast<uint64_t>(1) << kDoubleGap)) > 0);
    values[kIsSingleGapA] = static_cast<float>((event.eventFilter() & (static_cast<uint64_t>(1) << kSingleGapA)) > 0);
    values[kIsSingleGapC] = static_cast<float>((event.eventFilter() & (static_cast<uint64_t>(1) << kSingleGapC)) > 0);
    values[kIsSingleGap] = static_cast<float>(values[kIsSingleGapA] != 0.0 || values[kIsSingleGapC] != 0.0);
    values[kIsNoGap] = static_cast<float>(values[kIsDoubleGap] == 0.0 && values[kIsSingleGap] == 0.0);
    values[kIsITSUPCMode] = static_cast<float>((event.eventFilter() & (static_cast<uint64_t>(1) << kITSUPCMode)) > 0);
  }

  if constexpr ((fillMap & ReducedZdc) > 0) {
    FillZDC(event, values);
  }

  if constexpr ((fillMap & ReducedFit) > 0) {
    values[kAmplitudeFT0A] = event.amplitudeFT0A();
    values[kAmplitudeFT0C] = event.amplitudeFT0C();
    values[kAmplitudeFT0M] = values[kAmplitudeFT0A] + values[kAmplitudeFT0C];
    values[kTimeFT0A] = event.timeFT0A();
    values[kTimeFT0C] = event.timeFT0C();
    values[kTriggerMaskFT0] = event.triggerMaskFT0();
    values[kFT0OrA] = TESTBIT(event.triggerMaskFT0(), o2::fit::Triggers::bitA);
    values[kFT0OrC] = TESTBIT(event.triggerMaskFT0(), o2::fit::Triggers::bitC);
    values[kNFiredChannelsFT0A] = event.nFiredChannelsFT0A();
    values[kNFiredChannelsFT0C] = event.nFiredChannelsFT0C();
    values[kAmplitudeFDDA] = event.amplitudeFDDA();
    values[kAmplitudeFDDC] = event.amplitudeFDDC();
    values[kTimeFDDA] = event.timeFDDA();
    values[kTimeFDDC] = event.timeFDDC();
    values[kTriggerMaskFDD] = event.triggerMaskFDD();
    values[kAmplitudeFV0A] = event.amplitudeFV0A();
    values[kTimeFV0A] = event.timeFV0A();
    values[kTriggerMaskFV0A] = event.triggerMaskFV0A();
    values[kNFiredChannelsFV0A] = event.nFiredChannelsFV0A();
    values[kBBFT0Apf] = event.bbFT0Apf();
    values[kBGFT0Apf] = event.bgFT0Apf();
    values[kBBFT0Cpf] = event.bbFT0Cpf();
    values[kBGFT0Cpf] = event.bgFT0Cpf();
    values[kBBFV0Apf] = event.bbFV0Apf();
    values[kBGFV0Apf] = event.bgFV0Apf();
    values[kBBFDDApf] = event.bbFDDApf();
    values[kBGFDDApf] = event.bgFDDApf();
    values[kBBFDDCpf] = event.bbFDDCpf();
    values[kBGFDDCpf] = event.bgFDDCpf();
  }

  // check if the template T type includes the O2remerge table and if so, fill the corresponding variables
  if constexpr (requires { event.dcazBimodalityCoefficient(); }) {
    values[kDCAzBimodalityCoefficient] = event.dcazBimodalityCoefficient();
    values[kDCAzBimodalityCoefficientBinned] = event.dcazBimodalityCoefficientBinned();
    values[kDCAzBimodalityCoefficientBinnedTrimmed1] = event.dcazBimodalityCoefficientBinnedTrimmed1();
    values[kDCAzBimodalityCoefficientBinnedTrimmed2] = event.dcazBimodalityCoefficientBinnedTrimmed2();
    values[kDCAzBimodalityCoefficientBinnedTrimmed3] = event.dcazBimodalityCoefficientBinnedTrimmed3();
    values[kDCAzMean] = event.dcazMean();
    values[kDCAzMeanBinnedTrimmed1] = event.dcazMeanBinnedTrimmed1();
    values[kDCAzMeanBinnedTrimmed2] = event.dcazMeanBinnedTrimmed2();
    values[kDCAzMeanBinnedTrimmed3] = event.dcazMeanBinnedTrimmed3();
    values[kDCAzRMS] = event.dcazRMS();
    values[kDCAzRMSBinnedTrimmed1] = event.dcazRMSBinnedTrimmed1();
    values[kDCAzRMSBinnedTrimmed2] = event.dcazRMSBinnedTrimmed2();
    values[kDCAzRMSBinnedTrimmed3] = event.dcazRMSBinnedTrimmed3();
    values[kDCAzSkewness] = event.dcazSkewness();
    values[kDCAzKurtosis] = event.dcazKurtosis();
    values[kDCAzNPeaks] = event.dcazNPeaks();
    values[kDCAzNPeaksTrimmed1] = event.dcazNPeaksTrimmed1();
    values[kDCAzNPeaksTrimmed2] = event.dcazNPeaksTrimmed2();
    values[kDCAzNPeaksTrimmed3] = event.dcazNPeaksTrimmed3();
    values[kDCAzFracAbove100um] = event.dcazFracAbove100um();
    values[kDCAzFracAbove200um] = event.dcazFracAbove200um();
    values[kDCAzFracAbove500um] = event.dcazFracAbove500um();
    values[kDCAzFracAbove1mm] = event.dcazFracAbove1mm();
    values[kDCAzFracAbove2mm] = event.dcazFracAbove2mm();
    values[kDCAzFracAbove5mm] = event.dcazFracAbove5mm();
    values[kDCAzFracAbove10mm] = event.dcazFracAbove10mm();
  }

  if constexpr (requires { event.multNtrkGlobal(); }) {
    values[kMultNtrkGlobal] = event.multNtrkGlobal();
  }

  if constexpr (requires { event.multMCGlobalParticles(); }) {
    values[kMultMCGlobalParticles] = event.multMCGlobalParticles();
  }

  if constexpr (requires { event.multNTracksPV(); event.multNtrkGlobal(); }) {
    // TODO: Find meaningful parameterization for that correlation
    // Parameters obtained from fit to data LHC 25 MB
    const double sigmaNpv = 1.247 + 0.11 * std::pow(values[kVtxNcontribReal], 0.789);
    const double meanNpv = 0.042 + 0.745 * values[kVtxNcontribReal];
    values[kMultCorrelationSigma] = (values[kMultNtrkGlobal] - meanNpv) / sigmaNpv;
  }

  // FillEventDerived(values);
}

template <typename T1, typename T2>
void VarManager::FillEventMCMatch(T1 const& collision, T2 const& mcCollision, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  if constexpr (requires { mcCollision.mcPosX(); mcCollision.mcPosY(); mcCollision.mcPosZ(); }) {
    values[kVtxDeltaX] = mcCollision.mcPosX() - collision.posX();
    values[kVtxDeltaY] = mcCollision.mcPosY() - collision.posY();
    values[kVtxDeltaZ] = mcCollision.mcPosZ() - collision.posZ();
  } else if constexpr (requires {mcCollision.posX(); mcCollision.posY(); mcCollision.posZ(); }) {
    values[kVtxDeltaX] = mcCollision.posX() - collision.posX();
    values[kVtxDeltaY] = mcCollision.posY() - collision.posY();
    values[kVtxDeltaZ] = mcCollision.posZ() - collision.posZ();
  } else {
    values[kVtxDeltaX] = o2::dqconstants::InvalidValueF;
    values[kVtxDeltaY] = o2::dqconstants::InvalidValueF;
    values[kVtxDeltaZ] = o2::dqconstants::InvalidValueF;
    values[kVtxDeltaXYZ] = o2::dqconstants::InvalidValueF;
    values[kVtxMatchChi2] = o2::dqconstants::InvalidValueF;
    return;
  }

  if (fgUsedVars[kVtxDeltaXYZ]) {
    values[kVtxDeltaXYZ] = std::sqrt(values[kVtxDeltaX] * values[kVtxDeltaX] + values[kVtxDeltaY] * values[kVtxDeltaY] + values[kVtxDeltaZ] * values[kVtxDeltaZ]);
  }

  if (fgUsedVars[kVtxMatchChi2]) {
    values[kVtxMatchChi2] = o2::dqconstants::InvalidValueF;

    if constexpr (requires {collision.covXX(); collision.covXY(); collision.covXZ(); collision.covYY(); collision.covYZ(); collision.covZZ(); }) {
      const double l11 = std::sqrt(collision.covXX());
      const double l21 = collision.covXY() / l11;
      const double l31 = collision.covXZ() / l11;

      const double d22 = collision.covYY() - l21 * l21;
      if (d22 <= 0.0) {
        return;
      }

      const double l22 = std::sqrt(d22);
      const double l32 = (collision.covYZ() - l31 * l21) / l22;

      const double d33 = collision.covZZ() - l31 * l31 - l32 * l32;
      if (d33 <= 0.) {
        return;
      }

      const double l33 = std::sqrt(d33);

      const double ux = values[kVtxDeltaX] / l11;
      const double uy = (values[kVtxDeltaY] - l21 * ux) / l22;
      const double uz = (values[kVtxDeltaZ] - l31 * ux - l32 * uy) / l33;

      const double chi2 = ux * ux + uy * uy + uz * uz;

      if (std::isfinite(chi2)) {
        values[kVtxMatchChi2] = static_cast<float>(chi2);
      }
    }
  }
}

template <typename T>
void VarManager::FillEventTracks(T const& tracks, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  // compute event properties based on DCAz of the tracks
  std::vector<float> dcazValues;
  for (const auto& track : tracks) {
    if (!track.hasITS()) {
      continue; // skip tracks without ITS information
    }
    if (!track.hasTPC()) {
      continue; // skip tracks without TPC information
    }
    if (o2::dqconstants::IsDCAInvalid(track.dcaZ())) {
      continue; // skip tracks without valid DCAz
    }
    dcazValues.push_back(track.dcaZ());
  }

  if (dcazValues.empty()) {
    return;
  }

  // compute the unbinned bimodality coefficient and related statistics
  auto [bimodalityCoefficient, mean, stddev, skewness, kurtosis, nPeaks] = BimodalityCoefficientAndNPeaks(dcazValues, o2::dqconstants::defaults::BimodalityInvalidBinWidth);
  if (o2::dqconstants::IsStdDevValid(stddev)) {
    values[kDCAzBimodalityCoefficient] = bimodalityCoefficient;
    values[kDCAzMean] = mean;
    values[kDCAzRMS] = stddev;
    values[kDCAzSkewness] = skewness;
    values[kDCAzKurtosis] = kurtosis;
    values[kDCAzNPeaks] = nPeaks;
  } else {
    values[kDCAzBimodalityCoefficient] = o2::dqconstants::InvalidValueF;
    values[kDCAzMean] = o2::dqconstants::InvalidValueF;
    values[kDCAzRMS] = o2::dqconstants::InvalidValueF;
    values[kDCAzSkewness] = o2::dqconstants::InvalidValueF;
    values[kDCAzKurtosis] = o2::dqconstants::InvalidValueF;
    values[kDCAzNPeaks] = o2::dqconstants::InvalidValueF;
  }
  // compute the binned bimodality coefficient and related statistics with a bin width of 50um
  auto [bimodalityCoefficientBin, meanBin, stddevBin, skewnessBin, kurtosisBin, nPeaksBin] = BimodalityCoefficientAndNPeaks(dcazValues, o2::dqconstants::defaults::BimodalityBinWidth);
  if (o2::dqconstants::IsStdDevValid(stddevBin)) {
    values[kDCAzBimodalityCoefficientBinned] = bimodalityCoefficientBin;
  } else {
    values[kDCAzBimodalityCoefficientBinned] = o2::dqconstants::InvalidValueF;
  }
  values[kDCAzNPeaks] = nPeaksBin;
  // cout << "Bimodality coefficient binned: " << bimodalityCoefficientBin << ", mean: " << mean << ", stddev: " << stddev << ", skewness: " << skewness << ", kurtosis: " << kurtosis << ", nPeaks: " << nPeaksBin << endl;
  // compute the binned bimodality coefficient and related statistics with a bin width of 50um and different trimming versions
  // more then 3 counts per bin
  auto [bimodalityCoefficientBinTrimmed1, meanBinTrimmed1, stddevBinTrimmed1, skewnessBinTrimmed1, kurtosisBinTrimmed1, nPeaksBinTrimmed1] = BimodalityCoefficientAndNPeaks(dcazValues, o2::dqconstants::defaults::BimodalityBinWidth, 4);
  if (o2::dqconstants::IsStdDevValid(stddevBinTrimmed1)) {
    values[kDCAzBimodalityCoefficientBinnedTrimmed1] = bimodalityCoefficientBinTrimmed1;
    values[kDCAzMeanBinnedTrimmed1] = meanBinTrimmed1;
    values[kDCAzRMSBinnedTrimmed1] = stddevBinTrimmed1;
  } else {
    values[kDCAzBimodalityCoefficientBinnedTrimmed1] = o2::dqconstants::InvalidValueF;
    values[kDCAzMeanBinnedTrimmed1] = o2::dqconstants::InvalidValueF;
    values[kDCAzRMSBinnedTrimmed1] = o2::dqconstants::InvalidValueF;
  }
  values[kDCAzNPeaksTrimmed1] = nPeaksBinTrimmed1;
  // cout << "Bimodality coefficient (trimmed 1): " << bimodalityCoefficientBinTrimmed1 << ", mean: " << meanBinTrimmed1 << ", stddev: " << stddevBinTrimmed1 << ", skewness: " << skewnessBinTrimmed1 << ", kurtosis: " << kurtosisBinTrimmed1 << ", nPeaks: " << nPeaksBinTrimmed1 << endl;
  // more than 3% of the entries per peak
  auto [bimodalityCoefficientBinTrimmed2, meanBinTrimmed2, stddevBinTrimmed2, skewnessBinTrimmed2, kurtosisBinTrimmed2, nPeaksBinTrimmed2] = BimodalityCoefficientAndNPeaks(dcazValues, o2::dqconstants::defaults::BimodalityBinWidth, -100);
  if (o2::dqconstants::IsStdDevValid(stddevBinTrimmed2)) {
    values[kDCAzBimodalityCoefficientBinnedTrimmed2] = bimodalityCoefficientBinTrimmed2;
    values[kDCAzMeanBinnedTrimmed2] = meanBinTrimmed2;
    values[kDCAzRMSBinnedTrimmed2] = stddevBinTrimmed2;
  } else {
    values[kDCAzBimodalityCoefficientBinnedTrimmed2] = o2::dqconstants::InvalidValueF;
    values[kDCAzMeanBinnedTrimmed2] = o2::dqconstants::InvalidValueF;
    values[kDCAzRMSBinnedTrimmed2] = o2::dqconstants::InvalidValueF;
  }
  values[kDCAzNPeaksTrimmed2] = nPeaksBinTrimmed2;
  // cout << "Bimodality coefficient (trimmed 2): " << bimodalityCoefficientBinTrimmed2 << ", mean: " << meanBinTrimmed2 << ", stddev: " << stddevBinTrimmed2 << ", skewness: " << skewnessBinTrimmed2 << ", kurtosis: " << kurtosisBinTrimmed2 << ", nPeaks: " << nPeaksBinTrimmed2 << endl;
  // more than 5% of the entries per peak
  auto [bimodalityCoefficientBinTrimmed3, meanBinTrimmed3, stddevBinTrimmed3, skewnessBinTrimmed3, kurtosisBinTrimmed3, nPeaksBinTrimmed3] = BimodalityCoefficientAndNPeaks(dcazValues, o2::dqconstants::defaults::BimodalityBinWidth, -20);
  if (o2::dqconstants::IsStdDevValid(stddevBinTrimmed3)) {
    values[kDCAzBimodalityCoefficientBinnedTrimmed3] = bimodalityCoefficientBinTrimmed3;
    values[kDCAzMeanBinnedTrimmed3] = meanBinTrimmed3;
    values[kDCAzRMSBinnedTrimmed3] = stddevBinTrimmed3;
  } else {
    values[kDCAzBimodalityCoefficientBinnedTrimmed3] = o2::dqconstants::InvalidValueF;
    values[kDCAzMeanBinnedTrimmed3] = o2::dqconstants::InvalidValueF;
    values[kDCAzRMSBinnedTrimmed3] = o2::dqconstants::InvalidValueF;
  }
  values[kDCAzNPeaksTrimmed3] = nPeaksBinTrimmed3;
  // cout << "Bimodality coefficient (trimmed 3): " << bimodalityCoefficientBinTrimmed3 << ", mean: " << meanBinTrimmed3 << ", stddev: " << stddevBinTrimmed3 << ", skewness: " << skewnessBinTrimmed3 << ", kurtosis: " << kurtosisBinTrimmed3 << ", nPeaks: " << nPeaksBinTrimmed3 << endl;

  // compute fraction of tracks with |DCAz| > 100um, 200um, 500um, 1mm, 2mm, 5mm, 10mm
  // make a loop over the DCAz values and count how many are above each threshold
  // DCA thresholds: 100 µm, 200 µm, 500 µm, 1 mm, 2 mm, 5 mm, 10 mm
  constexpr auto& thresholds = o2::dqconstants::defaults::BimodalityDCAThresholdsCm;

  constexpr std::array<int, thresholds.size()> variableIndices{
    kDCAzFracAbove100um, kDCAzFracAbove200um, kDCAzFracAbove500um, kDCAzFracAbove1mm,
    kDCAzFracAbove2mm, kDCAzFracAbove5mm, kDCAzFracAbove10mm};

  std::array<int, thresholds.size()> counters{};

  for (const auto& d : dcazValues) {
    const double absD = std::abs(d);

    for (std::size_t i = 0; i < thresholds.size(); ++i) {
      if (absD > thresholds[i]) {
        ++counters[i];
      }
    }
  }

  const float inverseTotalTracks = 1.0f / static_cast<float>(dcazValues.size());

  for (std::size_t i = 0; i < thresholds.size(); ++i) {
    values[variableIndices[i]] = static_cast<float>(counters[i]) * inverseTotalTracks;
  }
}

template <typename T>
void VarManager::FillEventFlowResoFactor(T const& hs_sp, T const& hs_ep, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  if (values[kCentFT0C] >= 0.) {
    int idx_sp = hs_sp->FindBin(values[kCentFT0C]);
    int idx_ep = hs_ep->FindBin(values[kCentFT0C]);

    values[kR2SP] = hs_sp->GetBinContent(idx_sp);
    values[kR2EP] = hs_ep->GetBinContent(idx_ep);
  }
}

template <typename T>
void VarManager::FillTwoMixEventsFlowResoFactor(T const& hs_sp, T const& hs_ep, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  if (values[kTwoEvCentFT0C1] >= 0.) {
    int idx_sp1 = hs_sp->FindBin(values[kTwoEvCentFT0C1]);
    int idx_ep1 = hs_ep->FindBin(values[kTwoEvCentFT0C1]);

    values[kTwoR2SP1] = hs_sp->GetBinContent(idx_sp1);
    values[kTwoR2EP1] = hs_ep->GetBinContent(idx_ep1);
  }

  if (values[kTwoEvCentFT0C2] >= 0.) {
    int idx_sp2 = hs_sp->FindBin(values[kTwoEvCentFT0C2]);
    int idx_ep2 = hs_ep->FindBin(values[kTwoEvCentFT0C2]);

    values[kTwoR2SP2] = hs_sp->GetBinContent(idx_sp2);
    values[kTwoR2EP2] = hs_ep->GetBinContent(idx_ep2);
  }
}

template <typename T, typename T1, typename T2>
void VarManager::FillTwoMixEventsCumulants(T const& h_v22ev1, T const& h_v24ev1, T const& h_v22ev2, T const& h_v24ev2, T1 const& t1, T2 const& t2, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  int idx_v22ev1 = 0;
  int idx_v24ev1 = 0;
  int idx_v22ev2 = 0;
  int idx_v24ev2 = 0;

  if (values[kTwoEvCentFT0C1] >= 0.) {
    if (t1.sign() < 0) {

      idx_v22ev1 = h_v22ev1->FindBin(values[kTwoEvCentFT0C1], t1.pt());
      idx_v24ev1 = h_v24ev1->FindBin(values[kTwoEvCentFT0C1], t1.pt());
      values[kV22m] = h_v22ev1->GetBinContent(idx_v22ev1);
      values[kV24m] = h_v24ev1->GetBinContent(idx_v24ev1);

    } else {

      idx_v22ev1 = h_v22ev2->FindBin(values[kTwoEvCentFT0C1], t1.pt());
      idx_v24ev1 = h_v24ev2->FindBin(values[kTwoEvCentFT0C1], t1.pt());
      values[kV22m] = h_v22ev2->GetBinContent(idx_v22ev1);
      values[kV24m] = h_v24ev2->GetBinContent(idx_v24ev1);
    }
  }
  if (values[kTwoEvCentFT0C2] >= 0.) {
    if (t2.sign() < 0) {

      idx_v22ev2 = h_v22ev1->FindBin(values[kTwoEvCentFT0C2], t2.pt());
      idx_v24ev2 = h_v24ev1->FindBin(values[kTwoEvCentFT0C2], t2.pt());
      values[kV22p] = h_v22ev1->GetBinContent(idx_v22ev2);
      values[kV24p] = h_v24ev1->GetBinContent(idx_v24ev2);

    } else {

      idx_v22ev2 = h_v22ev2->FindBin(values[kTwoEvCentFT0C2], t2.pt());
      idx_v24ev2 = h_v24ev2->FindBin(values[kTwoEvCentFT0C2], t2.pt());
      values[kV22p] = h_v22ev2->GetBinContent(idx_v22ev2);
      values[kV24p] = h_v24ev2->GetBinContent(idx_v24ev2);
    }
  }
}

template <typename T>
void VarManager::FillTwoEvents(T const& ev1, T const& ev2, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }
  // if constexpr (T::template contains<o2::aod::Collision>()) {
  values[kTwoEvPosZ1] = ev1.posZ();
  values[kTwoEvPosZ2] = ev2.posZ();
  values[kTwoEvPosR1] = std::sqrt(ev1.posX() * ev1.posX() + ev1.posY() * ev1.posY());
  values[kTwoEvPosR2] = std::sqrt(ev2.posX() * ev2.posX() + ev2.posY() * ev2.posY());
  values[kTwoEvDeltaZ] = ev1.posZ() - ev2.posZ();
  values[kTwoEvDeltaX] = ev1.posX() - ev2.posX();
  values[kTwoEvDeltaY] = ev1.posY() - ev2.posY();
  //}
  values[kTwoEvPVcontrib1] = ev1.numContrib();
  values[kTwoEvPVcontrib2] = ev2.numContrib();
  values[kTwoEvDeltaR] = std::sqrt(values[kTwoEvDeltaX] * values[kTwoEvDeltaX] + values[kTwoEvDeltaY] * values[kTwoEvDeltaY]);
}

template <uint32_t fillMap, typename T1>
void VarManager::FillTwoMixEvents(T1 const& ev1, T1 const& ev2, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  if constexpr (requires { ev1.qVector(); }) {
    values[kQ2X0C1] = ev1.qVector()[0];
    values[kQ2Y0C1] = ev1.qVector()[1];
    values[kQ2X0C2] = ev2.qVector()[0];
    values[kQ2Y0C2] = ev2.qVector()[1];
  }

  if constexpr (requires { ev1.posZ(); }) {
    values[kTwoEvPosZ1] = ev1.posZ();
    values[kTwoEvPosZ2] = ev2.posZ();
    values[kTwoEvPosR1] = std::sqrt(ev1.posX() * ev1.posX() + ev1.posY() * ev1.posY());
    values[kTwoEvPosR2] = std::sqrt(ev2.posX() * ev2.posX() + ev2.posY() * ev2.posY());
    values[kTwoEvPVcontrib1] = ev1.numContrib();
    values[kTwoEvPVcontrib2] = ev2.numContrib();
  }
  /*
   uint32_t Track1Filter = 0;
   uint32_t Track2Filter = 0;
    for (auto const& track1 : tracks1) { Track1Filter = uint32_t(track1.isMuonSelected());}
    for (auto const& track2 : tracks2) { Track2Filter = uint32_t(track2.isMuonSelected());}
   */
  if constexpr ((fillMap & CollisionCent) > 0 || (fillMap & ReducedEventExtended) > 0) {
    values[kTwoEvCentFT0C1] = ev1.centFT0C();
    values[kTwoEvCentFT0C2] = ev2.centFT0C();
  }
  if constexpr ((fillMap & ReducedEventQvector) > 0) {
    // Tobe used for the calculation of u1q1 and u2q2
    values[kQ2X0A1] = ev1.q2x0a();
    values[kQ2X0A2] = ev2.q2x0a();
    values[kQ2Y0A1] = ev1.q2y0a();
    values[kQ2Y0A2] = ev2.q2y0a();

    values[kQ2X0B1] = ev1.q2x0b();
    values[kQ2X0B2] = ev2.q2x0b();
    values[kQ2Y0B1] = ev1.q2y0b();
    values[kQ2Y0B2] = ev2.q2y0b();

    values[kQ2X0C1] = ev1.q2x0c();
    values[kQ2X0C2] = ev2.q2x0c();
    values[kQ2Y0C1] = ev1.q2y0c();
    values[kQ2Y0C2] = ev2.q2y0c();
  }
  if constexpr ((fillMap & CollisionQvect) > 0) {
    // Tobe used for the calculation of u1q1 and u2q2
    values[kQ2X0A1] = (ev1.qvecBPosRe() * ev1.nTrkBPos() + ev1.qvecBNegRe() * ev1.nTrkBNeg()) / (ev1.nTrkBPos() + ev1.nTrkBNeg());
    values[kQ2X0A2] = (ev2.qvecBPosRe() * ev2.nTrkBPos() + ev2.qvecBNegRe() * ev2.nTrkBNeg()) / (ev2.nTrkBPos() + ev2.nTrkBNeg());
    values[kQ2Y0A1] = (ev1.qvecBPosIm() * ev1.nTrkBPos() + ev1.qvecBNegIm() * ev1.nTrkBNeg()) / (ev1.nTrkBPos() + ev1.nTrkBNeg());
    values[kQ2Y0A2] = (ev2.qvecBPosIm() * ev2.nTrkBPos() + ev2.qvecBNegIm() * ev2.nTrkBNeg()) / (ev2.nTrkBPos() + ev2.nTrkBNeg());

    values[kQ2X0B1] = ev1.qvecFT0ARe();
    values[kQ2X0B2] = ev2.qvecFT0ARe();
    values[kQ2Y0B1] = ev1.qvecFT0AIm();
    values[kQ2Y0B2] = ev2.qvecFT0AIm();

    values[kQ2X0C1] = ev1.qvecFT0CRe();
    values[kQ2X0C2] = ev2.qvecFT0CRe();
    values[kQ2Y0C1] = ev1.qvecFT0CIm();
    values[kQ2Y0C2] = ev2.qvecFT0CIm();
  }
}

template <uint32_t fillMap, typename T>
void VarManager::FillTrack(T const& track, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  if constexpr ((fillMap & TrackMFT) > 0) {
    values[kPt] = track.pt();
    values[kEta] = track.eta();
    values[kPhi] = track.phi();
    values[kMftNClusters] = track.nClusters();

    uint64_t mftClsAndFlgs = track.mftClusterSizesAndTrackFlags();
    double meanClusterSize = 0;
    for (int i = 0; i < o2::dqconstants::defaults::NumMFTLayers; ++i) {
      double size = (mftClsAndFlgs >> static_cast<uint32_t>(i * 6)) & 0x3fULL;
      values[kMftClusterSize + i] = (mftClsAndFlgs >> static_cast<uint32_t>(i * 6)) & 0x3fULL;
      if (size > 0) {
        meanClusterSize += size;
      }
    }
    meanClusterSize /= track.nClusters();
    values[kMftMeanClusterSize] = meanClusterSize;
  }

  // Quantities based on the basic table (contains just kine information and filter bits)
  if constexpr ((fillMap & Track) > 0 || (fillMap & Muon) > 0 || (fillMap & MuonRealign) > 0 || (fillMap & ReducedTrack) > 0 || (fillMap & ReducedMuon) > 0) {
    values[kPt] = track.pt();
    values[kSignedPt] = track.pt() * track.sign();
    if (fgUsedVars[kP]) {
      values[kP] = track.p();
    }
    if (fgUsedVars[kPx]) {
      values[kPx] = track.px();
    }
    if (fgUsedVars[kPy]) {
      values[kPy] = track.py();
    }
    if (fgUsedVars[kPz]) {
      values[kPz] = track.pz();
    }
    if (fgUsedVars[kInvPt]) {
      values[kInvPt] = 1. / track.pt();
    }
    values[kEta] = track.eta();
    values[kPhi] = track.phi();
    values[kCharge] = track.sign();
    if (fgUsedVars[kPhiTPCOuter]) {
      if (track.pt() > o2::dqconstants::defaults::minPtOuterTPCReferenceR * fgMagField) {
        values[kPhiTPCOuter] = RecoDecay::constrainAngle(track.phi() - track.sign() * (o2::constants::math::PIHalf - std::acos(o2::dqconstants::defaults::minPtOuterTPCReferenceR * fgMagField / track.pt())));
      } else {
        values[kPhiTPCOuter] = o2::dqconstants::InvalidValueF;
      }
    }
    if (fgUsedVars[kLocalSectorPhi]) {
      values[kLocalSectorPhi] = values[kPhiTPCOuter] - std::floor(18.0 * values[kPhiTPCOuter] / o2::constants::math::TwoPI) * (o2::constants::math::TwoPI / 18.0);
    }
    if (fgUsedVars[kTrackIsInsideTPCModule]) {
      float edge = fgTPCInterSectorBoundary / 2.0 / 246.6; // minimal inter-sector boundary as angle
      float curvature = 3.0 * 3.33 * track.pt() / fgMagField * (1.0 - std::sin(std::acos(0.22 * fgMagField / track.pt())));
      if (curvature / o2::dqconstants::defaults::CurvatureNormalizationFactor > edge) {
        edge = curvature / o2::dqconstants::defaults::CurvatureNormalizationFactor;
      }
      double min = edge;
      double max = o2::constants::math::TwoPI / 18.0 - edge;
      values[kTrackIsInsideTPCModule] = (values[kLocalSectorPhi] > min && values[kLocalSectorPhi] < max ? 1.0 : 0.0);
    }

    if constexpr ((fillMap & ReducedTrack) > 0 && !((fillMap & Pair) > 0)) {
      // values[kIsGlobalTrack] = track.filteringFlags_bit(0);
      // values[kIsGlobalTrackSDD] = track.filteringFlags_bit(1);
      values[kIsAmbiguous] = track.isAmbiguous();

      values[kIsLegFromGamma] = track.filteringFlags_bit(VarManager::kIsConversionLeg);
      values[kIsLegFromK0S] = track.filteringFlags_bit(VarManager::kIsK0sLeg);
      values[kIsLegFromLambda] = track.filteringFlags_bit(VarManager::kIsLambdaLeg);
      values[kIsLegFromAntiLambda] = track.filteringFlags_bit(VarManager::kIsALambdaLeg);
      values[kIsLegFromOmega] = track.filteringFlags_bit(VarManager::kIsOmegaLeg);

      values[kIsProtonFromLambdaAndAntiLambda] = static_cast<float>((values[kIsLegFromLambda] * track.sign() > 0) || (values[kIsLegFromAntiLambda] * (-track.sign()) > 0));

      for (int i = 0; i < o2::dqconstants::defaults::NumDalitzSelections; i++) {
        values[kIsDalitzLeg + i] = track.filteringFlags_bit(VarManager::kDalitzBits + i);
      }
    }

    if (fgUsedVars[kM11REFoverMpsingle]) {
      float m = o2::constants::physics::MassMuon;
      ROOT::Math::PtEtaPhiMVector v(track.pt(), track.eta(), track.phi(), m);
      std::complex<double> Q21(values[kQ2X0A] * values[kS11A], values[kQ2Y0A] * values[kS11A]);
      std::complex<double> Q42(values[kQ42XA], values[kQ42YA]);
      std::complex<double> Q23(values[kQ23XA], values[kQ23YA]);
      std::complex<double> P2(std::cos(2 * v.Phi()), std::sin(2 * v.Phi()));
      values[kM11REFoverMpsingle] = values[kMultSingleMuons] > 0 && !(std::isnan(values[kM11REF]) || std::isinf(values[kM11REF]) || std::isnan(values[kCORR2REF]) || std::isinf(values[kCORR2REF]) || std::isnan(values[kM1111REF]) || std::isinf(values[kM1111REF]) || std::isnan(values[kCORR4REF]) || std::isinf(values[kCORR4REF])) ? values[kM11REF] / values[kMultSingleMuons] : 0;
      values[kM1111REFoverMpsingle] = values[kMultSingleMuons] > 0 && !(std::isnan(values[kM1111REF]) || std::isinf(values[kM1111REF]) || std::isnan(values[kCORR4REF]) || std::isinf(values[kCORR4REF]) || std::isnan(values[kM11REF]) || std::isinf(values[kM11REF]) || std::isnan(values[kCORR2REF]) || std::isinf(values[kCORR2REF])) ? values[kM1111REF] / values[kMultSingleMuons] : 0;
      values[kCORR2REFbysinglemu] = std::isnan(values[kM11REFoverMpsingle]) || std::isinf(values[kM11REFoverMpsingle]) || std::isnan(values[kCORR2REF]) || std::isinf(values[kCORR2REF]) || std::isnan(values[kM1111REFoverMpsingle]) || std::isinf(values[kM1111REFoverMpsingle]) || std::isnan(values[kCORR4REF]) || std::isinf(values[kCORR4REF]) ? 0 : values[kCORR2REF];
      values[kCORR4REFbysinglemu] = std::isnan(values[kM1111REFoverMpsingle]) || std::isinf(values[kM1111REFoverMpsingle]) || std::isnan(values[kCORR4REF]) || std::isinf(values[kCORR4REF]) || std::isnan(values[kM11REFoverMpsingle]) || std::isinf(values[kM11REFoverMpsingle]) || std::isnan(values[kCORR2REF]) || std::isinf(values[kCORR2REF]) ? 0 : values[kCORR4REF];
      values[kCORR2POIsingle] = (P2 * conj(Q21)).real() / values[kM01POI];
      values[kM01POIsingle] = values[kMultSingleMuons] * values[kS11A];
      values[kM0111POIsingle] = values[kMultSingleMuons] * (values[kS31A] - 3. * values[kS11A] * values[kS12A] + 2. * values[kS13A]);
      values[kCORR2POIsingle] = (P2 * conj(Q21)).real() / values[kM01POIsingle];
      values[kCORR4POIsingle] = (P2 * Q21 * conj(Q21) * conj(Q21) - P2 * Q21 * conj(Q42) - 2. * values[kS12A] * P2 * conj(Q21) + 2. * P2 * conj(Q23)).real() / values[kM0111POIsingle];
      values[kM01POIsingle] = std::isnan(values[kM01POIsingle]) || std::isinf(values[kM01POIsingle]) || std::isnan(values[kM0111POIsingle]) || std::isinf(values[kM0111POIsingle]) || std::isnan(values[kCORR2POIsingle]) || std::isinf(values[kCORR2POIsingle]) || std::isnan(values[kCORR4POIsingle]) || std::isinf(values[kCORR4POIsingle]) ? 0 : values[kM01POIsingle];
      values[kM0111POIsingle] = std::isnan(values[kM0111POIsingle]) || std::isinf(values[kM0111POIsingle]) || std::isnan(values[kCORR2POIsingle]) || std::isinf(values[kCORR2POIsingle]) || std::isnan(values[kCORR4POIsingle]) || std::isinf(values[kCORR4POIsingle]) ? 0 : values[kM0111POIsingle];
      values[kCORR2POIsingle] = std::isnan(values[kM01POIsingle]) || std::isinf(values[kM01POIsingle]) || std::isnan(values[kM0111POIsingle]) || std::isinf(values[kM0111POIsingle]) || std::isnan(values[kCORR2POIsingle]) || std::isinf(values[kCORR2POIsingle]) || std::isnan(values[kCORR4POIsingle]) || std::isinf(values[kCORR4POIsingle]) ? 0 : values[kCORR2POIsingle];
      values[kCORR4POIsingle] = std::isnan(values[kM01POIsingle]) || std::isinf(values[kM01POIsingle]) || std::isnan(values[kM0111POIsingle]) || std::isinf(values[kM0111POIsingle]) || std::isnan(values[kCORR2POIsingle]) || std::isinf(values[kCORR2POIsingle]) || std::isnan(values[kCORR4POIsingle]) || std::isinf(values[kCORR4POIsingle]) ? 0 : values[kCORR4POIsingle];
      values[kM01POIoverMpsingle] = values[kMultSingleMuons] > 0 && !(std::isnan(values[kM0111POIsingle]) || std::isinf(values[kM0111POIsingle]) || std::isnan(values[kCORR4POIsingle]) || std::isinf(values[kCORR4POIsingle]) || std::isnan(values[kM01POIsingle]) || std::isinf(values[kM01POIsingle]) || std::isnan(values[kCORR2POIsingle]) || std::isinf(values[kCORR2POIsingle])) ? values[kM01POIsingle] / values[kMultSingleMuons] : 0;
      values[kM0111POIoverMpsingle] = values[kMultSingleMuons] > 0 && !(std::isnan(values[kM0111POIsingle]) || std::isinf(values[kM0111POIsingle]) || std::isnan(values[kCORR4POIsingle]) || std::isinf(values[kCORR4POIsingle]) || std::isnan(values[kM01POIsingle]) || std::isinf(values[kM01POIsingle]) || std::isnan(values[kCORR2POIsingle]) || std::isinf(values[kCORR2POIsingle])) ? values[kM0111POIsingle] / values[kMultSingleMuons] : 0;
    }
  }

  // Quantities based on the barrel tables
  if constexpr ((fillMap & TrackExtra) > 0 || (fillMap & ReducedTrackBarrel) > 0) {
    values[kPin] = track.tpcInnerParam();
    values[kSignedPin] = track.tpcInnerParam() * track.sign();
    if (fgUsedVars[kIsITSrefit]) {
      values[kIsITSrefit] = static_cast<float>((track.flags() & o2::aod::track::ITSrefit) > 0); // NOTE: This is just for Run-2
    }
    if (fgUsedVars[kTrackTimeResIsRange]) {
      values[kTrackTimeResIsRange] = static_cast<float>((track.flags() & o2::aod::track::TrackTimeResIsRange) > 0); // NOTE: This is NOT for Run-2
    }
    if (fgUsedVars[kIsTPCrefit]) {
      values[kIsTPCrefit] = static_cast<float>((track.flags() & o2::aod::track::TPCrefit) > 0); // NOTE: This is just for Run-2
    }
    if (fgUsedVars[kPVContributor]) {
      values[kPVContributor] = static_cast<float>((track.flags() & o2::aod::track::PVContributor) > 0); // NOTE: This is NOT for Run-2
    }
    if (fgUsedVars[kIsGoldenChi2]) {
      values[kIsGoldenChi2] = static_cast<float>((track.flags() & o2::aod::track::GoldenChi2) > 0); // NOTE: This is just for Run-2
    }
    if (fgUsedVars[kOrphanTrack]) {
      values[kOrphanTrack] = static_cast<float>((track.flags() & o2::aod::track::OrphanTrack) > 0); // NOTE: This is NOT for Run-2
    }
    if (fgUsedVars[kIsSPDfirst]) {
      values[kIsSPDfirst] = static_cast<float>((track.itsClusterMap() & static_cast<uint8_t>(1)) > 0);
    }
    if (fgUsedVars[kIsSPDboth]) {
      values[kIsSPDboth] = static_cast<float>((track.itsClusterMap() & static_cast<uint8_t>(3)) > 0);
    }
    if (fgUsedVars[kIsSPDany]) {
      values[kIsSPDany] = static_cast<float>((track.itsClusterMap() & static_cast<uint8_t>(1)) || (track.itsClusterMap() & static_cast<uint8_t>(2)));
    }
    if (fgUsedVars[kITSClusterMap]) {
      values[kITSClusterMap] = track.itsClusterMap();
    }

    if (fgUsedVars[kIsITSibFirst]) {
      values[kIsITSibFirst] = static_cast<float>((track.itsClusterMap() & static_cast<uint8_t>(1)) > 0);
    }
    if (fgUsedVars[kIsITSibAny]) {
      values[kIsITSibAny] = static_cast<float>((track.itsClusterMap() & (1u << static_cast<uint8_t>(0))) > 0 || (track.itsClusterMap() & (1u << static_cast<uint8_t>(1))) > 0 || (track.itsClusterMap() & (1u << static_cast<uint8_t>(2))) > 0);
    }
    if (fgUsedVars[kIsITSibAll]) {
      values[kIsITSibAll] = static_cast<float>((track.itsClusterMap() & (1u << static_cast<uint8_t>(0))) > 0 && (track.itsClusterMap() & (1u << static_cast<uint8_t>(1))) > 0 && (track.itsClusterMap() & (1u << static_cast<uint8_t>(2))) > 0);
    }

    values[kTrackTime] = track.trackTime();
    values[kTrackTimeRes] = track.trackTimeRes();
    values[kTrackTimeResRelative] = track.trackTimeRes() / track.trackTime();
    values[kTOFExpMom] = track.tofExpMom();
    values[kITSchi2] = track.itsChi2NCl();
    values[kTPCncls] = track.tpcNClsFound();
    values[kTPCchi2] = track.tpcChi2NCl();
    values[kTPCFractionSharedCls] = track.tpcFractionSharedCls();
    values[kTrackLength] = track.length();
    values[kTPCnclsCR] = track.tpcNClsCrossedRows();
    values[kTRDPattern] = track.trdPattern();

    values[kTPCsignal] = track.tpcSignal();
    values[kTRDsignal] = track.trdSignal();

    values[kDetectorMap] = track.detectorMap();
    values[kHasITS] = track.hasITS();
    values[kHasTRD] = track.hasTRD();
    values[kHasTOF] = track.hasTOF();
    values[kHasTPC] = track.hasTPC();

    if constexpr ((fillMap & TrackExtra) > 0) {
      if (fgUsedVars[kTPCnCRoverFindCls]) {
        values[kTPCnCRoverFindCls] = track.tpcCrossedRowsOverFindableCls();
      }
      if (fgUsedVars[kITSncls]) {
        values[kITSncls] = track.itsNCls(); // dynamic column
      }
      if (fgUsedVars[kITSmeanClsSize]) {
        values[kITSmeanClsSize] = 0.0;
        uint32_t clsizeflag = track.itsClusterSizes();
        float mcls = 0.;
        for (unsigned int layer = 0; layer < o2::dqconstants::defaults::NumITSLayers; layer++) {
          mcls += (clsizeflag >> (layer * 4u)) & 0xFu;
        }
        if (track.itsNCls() > 0) {
          values[kITSmeanClsSize] = mcls / track.itsNCls();
        }
      }
    }
    if constexpr ((fillMap & ReducedTrackBarrel) > 0) {
      if (fgUsedVars[kITSncls]) {
        values[kITSncls] = 0.0;
        for (int i = 0; i < o2::dqconstants::defaults::NumITSLayers; ++i) {
          values[kITSncls] += ((track.itsClusterMap() & (1u << static_cast<uint32_t>(i))) ? 1 : 0);
        }
      }
      if (fgUsedVars[kTPCnCRoverFindCls]) {
        values[kTPCnCRoverFindCls] = values[kTPCnclsCR] / values[kTPCncls];
      }
      values[kTrackDCAxy] = track.dcaXY();
      values[kTrackDCAz] = track.dcaZ();
      if constexpr ((fillMap & ReducedTrackBarrelCov) > 0) {
        if (fgUsedVars[kTrackDCAsigXY]) {
          values[kTrackDCAsigXY] = track.dcaXY() / std::sqrt(track.cYY());
        }
        if (fgUsedVars[kTrackDCAsigZ]) {
          values[kTrackDCAsigZ] = track.dcaZ() / std::sqrt(track.cZZ());
        }
        if (fgUsedVars[kTrackDCAresXY]) {
          values[kTrackDCAresXY] = std::sqrt(track.cYY());
        }
        if (fgUsedVars[kTrackDCAresZ]) {
          values[kTrackDCAresZ] = std::sqrt(track.cZZ());
        }
      }
    }
  }

  // Quantities based on the barrel track selection table
  if constexpr ((fillMap & TrackDCA) > 0) {
    values[kTrackDCAxy] = track.dcaXY();
    values[kTrackDCAz] = track.dcaZ();
    if constexpr ((fillMap & TrackCov) > 0) {
      if (fgUsedVars[kTrackDCAsigXY]) {
        values[kTrackDCAsigXY] = track.dcaXY() / std::sqrt(track.cYY());
      }
      if (fgUsedVars[kTrackDCAsigZ]) {
        values[kTrackDCAsigZ] = track.dcaZ() / std::sqrt(track.cZZ());
      }
      if (fgUsedVars[kTrackDCAresXY]) {
        values[kTrackDCAresXY] = std::sqrt(track.cYY());
      }
      if (fgUsedVars[kTrackDCAresZ]) {
        values[kTrackDCAresZ] = std::sqrt(track.cZZ());
      }
    }
  }

  // Quantities based on the barrel track selection table
  if constexpr ((fillMap & TrackSelection) > 0) {
    values[kIsGlobalTrack] = track.isGlobalTrack();
    values[kIsGlobalTrackSDD] = track.isGlobalTrackSDD();
  }

  // Quantities based on the barrel covariance tables
  if constexpr ((fillMap & TrackCov) > 0 || (fillMap & ReducedTrackBarrelCov) > 0) {
    values[kTrackCYY] = track.cYY();
    values[kTrackCZZ] = track.cZZ();
    values[kTrackCSnpSnp] = track.cSnpSnp();
    values[kTrackCTglTgl] = track.cTglTgl();
    values[kTrackC1Pt21Pt2] = track.c1Pt21Pt2();
  }

  // Quantities based on the dalitz selections
  if constexpr ((fillMap & DalitzBits) > 0) {
    for (int i = 0; i < o2::dqconstants::defaults::NumDalitzSelections; i++) {
      values[kIsDalitzLeg + i] = static_cast<float>(track.dalitzBits() & (static_cast<uint8_t>(1) << static_cast<uint32_t>(i)));
    }
  }

  // Quantities based on the V0 selections
  if constexpr ((fillMap & TrackV0Bits) > 0) {
    values[kIsLegFromGamma] = static_cast<float>(track.pidbit() & (static_cast<uint8_t>(1) << VarManager::kIsConversionLeg));
    values[kIsLegFromK0S] = static_cast<float>(track.pidbit() & (static_cast<uint8_t>(1) << VarManager::kIsK0sLeg));
    values[kIsLegFromLambda] = static_cast<float>(track.pidbit() & (static_cast<uint8_t>(1) << VarManager::kIsLambdaLeg));
    values[kIsLegFromAntiLambda] = static_cast<float>(track.pidbit() & (static_cast<uint8_t>(1) << VarManager::kIsALambdaLeg));
    values[kIsLegFromOmega] = static_cast<float>(track.pidbit() & (static_cast<uint8_t>(1) << VarManager::kIsOmegaLeg));
    values[kIsProtonFromLambdaAndAntiLambda] = static_cast<float>((values[kIsLegFromLambda] * track.sign() > 0) || (values[kIsLegFromAntiLambda] * (-track.sign()) > 0));
  }

  // Quantities based on the barrel PID tables
  if constexpr ((fillMap & TrackPID) > 0 || (fillMap & TrackTPCPID) > 0 || (fillMap & ReducedTrackBarrelPID) > 0) {
    values[kTPCnSigmaEl] = track.tpcNSigmaEl();
    values[kTPCnSigmaPi] = track.tpcNSigmaPi();
    values[kTPCnSigmaKa] = track.tpcNSigmaKa();
    values[kTPCnSigmaPr] = track.tpcNSigmaPr();

    bool isTPCCalibrated = false;
    if constexpr ((fillMap & ReducedTrackBarrelPID) > 0) {
      if (track.filteringFlags_bit(kIsTPCPostcalibrated)) {
        isTPCCalibrated = true;
      }
    }
    // compute TPC postcalibrated electron nsigma based on calibration histograms from CCDB
    if (fgUsedVars[kTPCnSigmaEl_Corr] && fgRunTPCPostCalibration[o2::dqconstants::defaults::PostCalibElectron]) {
      if (!isTPCCalibrated) {
        values[kTPCnSigmaEl_Corr] = ComputePIDcalibration(o2::dqconstants::defaults::PostCalibElectron, values[kTPCnSigmaEl]);
      } else {
        LOG(fatal) << "TPC PID postcalibration is configured but the tracks are already postcalibrated. This is not allowed. Please check your configuration.";
        values[kTPCnSigmaEl_Corr] = track.tpcNSigmaEl();
      }
    }

    // compute TPC postcalibrated pion nsigma if required
    if (fgUsedVars[kTPCnSigmaPi_Corr] && fgRunTPCPostCalibration[o2::dqconstants::defaults::PostCalibPion]) {
      if (!isTPCCalibrated) {
        values[kTPCnSigmaPi_Corr] = ComputePIDcalibration(o2::dqconstants::defaults::PostCalibPion, values[kTPCnSigmaPi]);
      } else {
        LOG(fatal) << "TPC PID postcalibration is configured but the tracks are already postcalibrated. This is not allowed. Please check your configuration.";
        values[kTPCnSigmaPi_Corr] = track.tpcNSigmaPi();
      }
    }
    if (fgUsedVars[kTPCnSigmaKa_Corr] && fgRunTPCPostCalibration[o2::dqconstants::defaults::PostCalibKaon]) {
      // compute TPC postcalibrated kaon nsigma if required
      if (!isTPCCalibrated) {
        values[kTPCnSigmaKa_Corr] = ComputePIDcalibration(o2::dqconstants::defaults::PostCalibKaon, values[kTPCnSigmaKa]);
      } else {
        LOG(fatal) << "TPC PID postcalibration is configured but the tracks are already postcalibrated. This is not allowed. Please check your configuration.";
        values[kTPCnSigmaKa_Corr] = track.tpcNSigmaKa();
      }
    }
    // compute TPC postcalibrated proton nsigma if required
    if (fgUsedVars[kTPCnSigmaPr_Corr] && fgRunTPCPostCalibration[o2::dqconstants::defaults::PostCalibProton]) {
      if (!isTPCCalibrated) {
        values[kTPCnSigmaPr_Corr] = ComputePIDcalibration(o2::dqconstants::defaults::PostCalibProton, values[kTPCnSigmaPr]);
      } else {
        LOG(fatal) << "TPC PID postcalibration is configured but the tracks are already postcalibrated. This is not allowed. Please check your configuration.";
        values[kTPCnSigmaPr_Corr] = track.tpcNSigmaPr();
      }
    }

    if constexpr ((fillMap & TrackPID) > 0 || (fillMap & ReducedTrackBarrelPID) > 0) {
      values[kTOFnSigmaEl] = track.tofNSigmaEl();
      values[kTOFnSigmaPi] = track.tofNSigmaPi();
      values[kTOFnSigmaKa] = track.tofNSigmaKa();
      values[kTOFnSigmaPr] = track.tofNSigmaPr();
    }

    if constexpr ((fillMap & ReducedTrackBarrelPID) > 0) {
      values[kTPCnSigmaMu] = track.tpcNSigmaMu();
      values[kTOFnSigmaMu] = track.tofNSigmaMu();
      values[kTPCsignal] = track.tpcSignal();
      values[kTRDsignal] = track.trdSignal();
      values[kTOFbeta] = track.beta();
    }
  }
  if constexpr ((fillMap & TrackTOFService) > 0) {
    values[kTOFnSigmaEl] = track.tofNSigmaDynEl();
    values[kTOFnSigmaEl] = track.tofNSigmaDynPi();
    values[kTOFnSigmaEl] = track.tofNSigmaDynKa();
    values[kTOFnSigmaEl] = track.tofNSigmaDynPr();
  }
  if constexpr ((fillMap & TrackTPCPID) > 0) {
    values[kTPCnSigmaEl] = track.tpcNSigmaEl();
    values[kTPCnSigmaPi] = track.tpcNSigmaPi();
    values[kTPCnSigmaKa] = track.tpcNSigmaKa();
    values[kTPCnSigmaPr] = track.tpcNSigmaPr();
  }
  if constexpr ((fillMap & TrackPIDExtra) > 0) {
    values[kTPCnSigmaMu] = track.tpcNSigmaMu();
    values[kTOFnSigmaMu] = track.tofNSigmaMu();
    values[kTOFbeta] = track.beta();
  }

  // Quantities based on the muon extra table
  if constexpr ((fillMap & ReducedMuonExtra) > 0 || (fillMap & Muon) > 0 || (fillMap & MuonRealign) > 0) {
    values[kMuonNClusters] = track.nClusters();
    values[kMuonPDca] = track.pDca();
    values[kMCHBitMap] = track.mchBitMap();
    values[kMuonRAtAbsorberEnd] = track.rAtAbsorberEnd();
    values[kMuonChi2] = track.chi2();
    values[kMuonChi2MatchMCHMID] = track.chi2MatchMCHMID();
    values[kMuonChi2MatchMCHMFT] = track.chi2MatchMCHMFT();
    values[kMuonMatchScoreMCHMFT] = track.matchScoreMCHMFT();
    values[kMuonTrackType] = track.trackType();
    if constexpr ((fillMap & ReducedMuonExtra) > 0) {
      values[kMuonDCAx] = track.fwdDcaX();
      values[kMuonDCAy] = track.fwdDcaY();
    }
    values[kMuonTime] = track.trackTime();
    values[kMuonTimeRes] = track.trackTimeRes();
  }
  // Quantities based on the muon covariance table
  if constexpr ((fillMap & ReducedMuonCov) > 0) {
    values[kX] = track.x();
    values[kY] = track.y();
    values[kZ] = track.z();
    values[kTgl] = track.tgl();
    values[kMuonCXX] = track.cXX();
    values[kMuonCXY] = track.cXY();
    values[kMuonCYY] = track.cYY();
    values[kMuonCPhiX] = track.cPhiX();
    values[kMuonCPhiY] = track.cPhiY();
    values[kMuonCPhiPhi] = track.cPhiPhi();
    values[kMuonCTglX] = track.cTglX();
    values[kMuonCTglY] = track.cTglY();
    values[kMuonCTglPhi] = track.cTglPhi();
    values[kMuonCTglTgl] = track.cTglTgl();
    values[kMuonC1Pt2X] = track.c1PtX();
    values[kMuonC1Pt2Y] = track.c1PtY();
    values[kMuonC1Pt2Phi] = track.c1PtPhi();
    values[kMuonC1Pt2Tgl] = track.c1PtTgl();
    values[kMuonC1Pt21Pt2] = track.c1Pt21Pt2();
  }
  if constexpr ((fillMap & MuonCov) > 0 || (fillMap & MuonCovRealign) > 0) {
    float xShift = o2::dqconstants::defaults::InitialShift;
    float yShift = o2::dqconstants::defaults::InitialShift;
    float zShift = o2::dqconstants::defaults::InitialShift;
    GetFwdShiftForY(track.y(), xShift, yShift, zShift);
    auto muonTrack = o2::aod::fwdtrackutils::getTrackParCovFwd3DShift(track, xShift, yShift, zShift, track);
    auto muonCov = muonTrack.getCovariances();
    values[kX] = muonTrack.getX();
    values[kY] = muonTrack.getY();
    values[kZ] = muonTrack.getZ();
    values[kTgl] = muonTrack.getTgl();
    values[kMuonCXX] = muonCov(0, 0);
    values[kMuonCXY] = muonCov(0, 1);
    values[kMuonCYY] = muonCov(1, 1);
    values[kMuonCPhiX] = muonCov(2, 0);
    values[kMuonCPhiY] = muonCov(2, 1);
    values[kMuonCPhiPhi] = muonCov(2, 2);
    values[kMuonCTglX] = muonCov(3, 0);
    values[kMuonCTglY] = muonCov(3, 1);
    values[kMuonCTglPhi] = muonCov(3, 2);
    values[kMuonCTglTgl] = muonCov(3, 3);
    values[kMuonC1Pt2X] = muonCov(4, 0);
    values[kMuonC1Pt2Y] = muonCov(4, 1);
    values[kMuonC1Pt2Phi] = muonCov(4, 2);
    values[kMuonC1Pt2Tgl] = muonCov(4, 3);
    values[kMuonC1Pt21Pt2] = muonCov(4, 4);
  }

  // Quantities based on the pair table(s)
  if constexpr ((fillMap & Pair) > 0) {
    values[kMass] = track.mass();
    ROOT::Math::PtEtaPhiMVector vpair(track.pt(), track.eta(), track.phi(), track.mass());
    values[kRap] = vpair.Rapidity();
  }

  // Derived quantities which can be computed based on already filled variables
  FillTrackDerived(values);
}

template <uint32_t fillMap, typename T, typename C>
void VarManager::FillTrackCollision(T const& track, C const& collision, float* values)
{

  if (!values) {
    values = static_cast<float*>(fgValues);
  }
  if constexpr ((fillMap & ReducedTrackBarrel) > 0 || (fillMap & TrackDCA) > 0) {
    auto trackPar = getTrackPar(track);
    std::array<float, o2::dqconstants::defaults::NumDCAPars> dca{o2::dqconstants::defaults::InitialDCA, o2::dqconstants::defaults::InitialDCA};
    trackPar.propagateParamToDCA({collision.posX(), collision.posY(), collision.posZ()}, fgMagField, &dca);

    values[kTrackDCAxy] = dca[o2::dqconstants::defaults::IndexDCAxy];
    values[kTrackDCAz] = dca[o2::dqconstants::defaults::IndexDCAz];

    if constexpr ((fillMap & ReducedTrackBarrelCov) > 0 || (fillMap & TrackCov) > 0) {
      if (fgUsedVars[kTrackDCAsigXY]) {
        values[kTrackDCAsigXY] = dca[o2::dqconstants::defaults::IndexDCAxy] / std::sqrt(track.cYY());
      }
      if (fgUsedVars[kTrackDCAsigZ]) {
        values[kTrackDCAsigZ] = dca[o2::dqconstants::defaults::IndexDCAz] / std::sqrt(track.cZZ());
      }
    }
  }
  if constexpr ((fillMap & MuonCov) > 0 || (fillMap & MuonCovRealign) > 0 || (fillMap & ReducedMuonCov) > 0) {
    float dcaX = NAN;
    float dcaY = NAN;
    if (static_cast<int>(track.trackType()) <= o2::aod::fwdtrack::ForwardTrackTypeEnum::GlobalForwardTrack) {
      // Global / MCH-MID: helix DCA only (for globals, kMuonPDca is filled from the matched MCH in skimMuons)
      float xShift = o2::dqconstants::defaults::InitialShift;
      float yShift = o2::dqconstants::defaults::InitialShift;
      float zShift = o2::dqconstants::defaults::InitialShift;
      GetFwdShiftForY(track.y(), xShift, yShift, zShift);
      o2::track::TrackParCovFwd fwdtrack = o2::aod::fwdtrackutils::getTrackParCovFwd3DShift(track, xShift, yShift, zShift, track);
      std::array<double, o2::dqconstants::defaults::NumTrkComponents> dca{o2::dqconstants::InvalidValueF, o2::dqconstants::InvalidValueF, o2::dqconstants::InvalidValueF};
      fwdtrack.propagateToDCAhelix(fgMagField, {collision.posX(), collision.posY(), collision.posZ()}, dca);
      dcaX = static_cast<float>(dca[o2::dqconstants::defaults::IndexDCAxy]);
      dcaY = static_cast<float>(dca[o2::dqconstants::defaults::IndexDCAz]);
    } else {
      // MCH standalone: DCA and pDCA from MCH extrapolation
      o2::dataformats::GlobalFwdTrack propmuonAtDCA = PropagateMuon(track, collision, kToDCA);
      dcaX = propmuonAtDCA.getX() - collision.posX();
      dcaY = propmuonAtDCA.getY() - collision.posY();
      float dcaXY = std::sqrt(dcaX * dcaX + dcaY * dcaY);
      values[kMuonPDca] = track.p() * dcaXY;
    }

    values[kMuonDCAx] = dcaX;
    values[kMuonDCAy] = dcaY;
  }
}

template <typename T, typename C>
bool VarManager::isBarrelAssocTimeCompatible(T const& track, C const& collision, C const& origCollision,
                                             float nSigma, float timeMargin, int bcWindowForOneSigma,
                                             int usePVAssociation, int maxPvContribLowMult, float* values)
{
  return computeBarrelAssocTimeCompat(track.trackTime(), track.trackTimeRes(),
                                      (track.flags() & o2::aod::track::TrackTimeResIsRange) > 0, track.isPVContributor(),
                                      static_cast<int64_t>(origCollision.globalBC()), origCollision.collisionTime(), origCollision.numContrib(),
                                      static_cast<int64_t>(collision.globalBC()), collision.collisionTime(), collision.collisionTimeRes(),
                                      nSigma, timeMargin, bcWindowForOneSigma, usePVAssociation, maxPvContribLowMult, values);
}

template <uint32_t fillMap, typename T, typename C, typename M, typename P>
void VarManager::FillTrackCollisionMatCorr(T const& track, C const& collision, M const& materialCorr, P const& propagator, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }
  if constexpr ((fillMap & ReducedTrackBarrel) > 0 || (fillMap & TrackDCA) > 0) {
    auto trackPar = getTrackPar(track);
    std::array<float, o2::dqconstants::defaults::NumDCAPars> dca{o2::dqconstants::defaults::InitialDCA, o2::dqconstants::defaults::InitialDCA};
    std::array<float, o2::dqconstants::defaults::NumTrkComponents> pVec = {track.px(), track.py(), track.pz()};
    // trackPar.propagateParamToDCA({collision.posX(), collision.posY(), collision.posZ()}, fgMagField, &dca);
    propagator->propagateToDCABxByBz({collision.posX(), collision.posY(), collision.posZ()}, trackPar, 2.f, materialCorr, &dca);
    getPxPyPz(trackPar, pVec);

    values[kTrackDCAxy] = dca[o2::dqconstants::defaults::IndexDCAxy];
    values[kTrackDCAz] = dca[o2::dqconstants::defaults::IndexDCAz];

    if constexpr ((fillMap & ReducedTrackBarrelCov) > 0 || (fillMap & TrackCov) > 0) {
      if (fgUsedVars[kTrackDCAsigXY]) {
        values[kTrackDCAsigXY] = dca[o2::dqconstants::defaults::IndexDCAxy] / std::sqrt(track.cYY());
      }
      if (fgUsedVars[kTrackDCAsigZ]) {
        values[kTrackDCAsigZ] = dca[o2::dqconstants::defaults::IndexDCAz] / std::sqrt(track.cZZ());
      }
    }
  }
}

template <uint32_t fillMap, typename T>
void VarManager::FillPhoton(T const& track, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  // Quantities based on the basic table (contains just kine information and filter bits)
  if constexpr ((fillMap & Track) > 0 || (fillMap & ReducedTrack) > 0) {
    values[kPt] = track.pt();
    if (fgUsedVars[kP]) {
      values[kP] = track.p();
    }
    if (fgUsedVars[kPx]) {
      values[kPx] = track.px();
    }
    if (fgUsedVars[kPy]) {
      values[kPy] = track.py();
    }
    if (fgUsedVars[kPz]) {
      values[kPz] = track.pz();
    }
    if (fgUsedVars[kInvPt]) {
      values[kInvPt] = 1. / track.pt();
    }
    values[kEta] = track.eta();
    values[kPhi] = track.phi();
    values[kRap] = track.eta(); // photon does not know rapidity .y()
    values[kMassDau] = track.mGamma();
  }
}

template <typename T>
void VarManager::FillTrackEMCal(T const& cluster, float trackP, float deltaEta, float deltaPhi, float* values)
{
  // Fill the EMCal cluster quantities; the cluster can be either an aod::EMCALCluster (skimming)
  //   or an aod::ReducedEMCal (analysis on skimmed data), the column schemas are identical.
  // trackP: momentum of the matched track, used to compute E/p when called in a track-cluster matching context;
  //   the default (negative) value leaves E/p at the -999 sentinel, as for tracks without a matched cluster.
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  values[kEMCalEnergy] = cluster.energy();
  values[kEMCalCoreEnergy] = cluster.coreEnergy();
  values[kEMCalRawEnergy] = cluster.rawEnergy();
  values[kEMCalEta] = cluster.eta();
  values[kEMCalPhi] = cluster.phi();
  values[kEMCalM02] = cluster.m02();
  values[kEMCalM20] = cluster.m20();
  values[kEMCalNCells] = cluster.nCells();
  values[kEMCalTime] = cluster.time();
  values[kEMCalIsExotic] = cluster.isExotic();
  values[kEMCalDistanceToBadChannel] = cluster.distanceToBadChannel();
  values[kEMCalNLM] = cluster.nlm();
  values[kEMCalDefinition] = cluster.definition();
  values[kEMCalEoverP] = (trackP > 0.0f ? cluster.energy() / trackP : o2::dqconstants::InvalidValueF);
  values[kEMCalMatchDeltaEta] = deltaEta;
  values[kEMCalMatchDeltaPhi] = deltaPhi;
}

template <typename U, typename T>
void VarManager::FillTrackMC(const U& mcStack, T const& track, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  // Quantities based on the mc particle table
  values[kMCPdgCode] = track.pdgCode();
  values[kMCParticleWeight] = track.weight();
  values[kMCPx] = track.px();
  values[kMCPy] = track.py();
  values[kMCPz] = track.pz();
  values[kMCE] = track.e();
  values[kMCVx] = track.vx();
  values[kMCVy] = track.vy();
  values[kMCVz] = track.vz();
  values[kMCPt] = track.pt();
  values[kMCPhi] = track.phi();
  values[kMCEta] = track.eta();
  values[kMCY] = -track.y();
  values[kMCParticleGeneratorId] = track.producedByGenerator();
  if (fgUsedVars[kMCMotherPdgCode]) {
    if (track.has_mothers()) {
      auto motherId = track.mothersIds()[0];
      auto mother = mcStack.rawIteratorAt(motherId);
      values[kMCMotherPdgCode] = mother.pdgCode();
    }
  }

  FillTrackDerived(values);
}

template <int candidateType, uint32_t fillMap, typename T1, typename T2, typename C>
void VarManager::FillTrackCollisionMC(T1 const& track, T2 const& MotherTrack, C const& collision, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  float m = o2::constants::physics::MassBPlus;
  float pdgLifetime = o2::dqconstants::defaults::LifetimeBPlus;
  if (std::abs(MotherTrack.pdgCode()) == o2::constants::physics::Pdg::kB0) {
    m = o2::constants::physics::MassB0;
    pdgLifetime = o2::dqconstants::defaults::LifetimeB0;
  }

  // Extract the collision primary vertex position using constexpr, since the collision type may be CollisionMC or ReducedMCEvent
  std::array<double, o2::dqconstants::defaults::NumTrkComponents> collPos = {0.0, 0.0, 0.0};
  if constexpr (fillMap & ObjTypes::CollisionMC) {
    collPos[0] = collision.posX();
    collPos[1] = collision.posY();
    collPos[2] = collision.posZ();
  } else if constexpr (fillMap & ObjTypes::ReducedEventMC) {
    collPos[0] = collision.mcPosX();
    collPos[1] = collision.mcPosY();
    collPos[2] = collision.mcPosZ();
  }

  // displaced vertex is compued with decay product (track) and momentum of mother particle (MotherTrack)
  values[kMCVertexingLxy] = (collPos[0] - track.vx()) * (collPos[0] - track.vx()) +
                            (collPos[1] - track.vy()) * (collPos[1] - track.vy());
  values[kMCVertexingLz] = (collPos[2] - track.vz()) * (collPos[2] - track.vz());
  values[kMCVertexingLxyz] = values[kMCVertexingLxy] + values[kMCVertexingLz];
  values[kMCVertexingLxy] = std::sqrt(values[kMCVertexingLxy]);
  values[kMCVertexingLz] = std::sqrt(values[kMCVertexingLz]);
  values[kMCVertexingLxyz] = std::sqrt(values[kMCVertexingLxyz]);
  values[kMCVertexingTauz] = (collPos[2] - track.vz()) * m / (std::abs(MotherTrack.pz()) * o2::constants::physics::LightSpeedCm2NS);
  values[kMCVertexingTauxy] = values[kMCVertexingLxy] * m / (MotherTrack.pt() * o2::constants::physics::LightSpeedCm2NS);

  values[kMCCosPointingAngle] = ((collPos[0] - track.vx()) * MotherTrack.px() +
                                 (collPos[1] - track.vy()) * MotherTrack.py() +
                                 (collPos[2] - track.vz()) * MotherTrack.pz()) /
                                (MotherTrack.p() * values[VarManager::kMCVertexingLxyz]);

  values[kMCLxyExpected] = (MotherTrack.pt() / m) * (pdgLifetime * o2::constants::physics::LightSpeedCm2S);
  values[kMCLxyzExpected] = (MotherTrack.p() / m) * (pdgLifetime * o2::constants::physics::LightSpeedCm2S);

  values[kMCVertexingLzProjected] = ((track.vz() - collPos[2]) * MotherTrack.pz()) / std::abs(MotherTrack.pz());
  values[kMCVertexingLxyProjected] = (((track.vx() - collPos[0]) * MotherTrack.px()) + ((track.vy() - collPos[1]) * MotherTrack.py())) / std::abs(MotherTrack.pt());
  values[kMCVertexingLxyzProjected] = (((track.vx() - collPos[1]) * MotherTrack.px()) + ((track.vy() - collPos[1]) * MotherTrack.py()) + ((track.vz() - collPos[2]) * MotherTrack.pz())) / MotherTrack.p();
  values[kMCVertexingTauxyProjected] = values[kMCVertexingLxyProjected] * m / (MotherTrack.pt());
  values[kMCVertexingTauzProjected] = values[kMCVertexingLzProjected] * m / std::abs(MotherTrack.pz());
  values[kMCVertexingTauxyzProjected] = values[kMCVertexingLxyzProjected] * m / (MotherTrack.p());
}

template <int candidateType, typename T1>
void VarManager::FillTrackCollisionMC(T1 const& track, const std::array<double, o2::dqconstants::defaults::NumTrkComponents>& collPos, float massHyp, float* values)
{

  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  float m = o2::constants::physics::MassJPsi;
  if (massHyp != o2::dqconstants::EmptyVariable) {
    m = massHyp;
  }

  // displaced vertex is computed with decay product (track) and vertex collPos
  values[kMCVertexingLxy] = (collPos[0] - track.vx()) * (collPos[0] - track.vx()) +
                            (collPos[1] - track.vy()) * (collPos[1] - track.vy());
  values[kMCVertexingLz] = (collPos[2] - track.vz()) * (collPos[2] - track.vz());
  values[kMCVertexingLxyz] = values[kMCVertexingLxy] + values[kMCVertexingLz];
  values[kMCVertexingLxy] = std::sqrt(values[kMCVertexingLxy]);
  values[kMCVertexingLz] = std::sqrt(values[kMCVertexingLz]);
  values[kMCVertexingLxyz] = std::sqrt(values[kMCVertexingLxyz]);
  values[kMCVertexingTauz] = (collPos[2] - track.vz()) * m / (std::abs(track.pz()) * o2::constants::physics::LightSpeedCm2NS);
  values[kMCVertexingTauxy] = values[kMCVertexingLxy] * m / (track.pt() * o2::constants::physics::LightSpeedCm2NS);

  values[kMCVertexingLzProjected] = ((track.vz() - collPos[2]) * track.pz()) / std::abs(track.pz());
  values[kMCVertexingLxyProjected] = (((track.vx() - collPos[0]) * track.px()) + ((track.vy() - collPos[1]) * track.py())) / std::abs(track.pt());
  values[kMCVertexingLxyzProjected] = (((track.vx() - collPos[0]) * track.px()) + ((track.vy() - collPos[1]) * track.py()) + ((track.vz() - collPos[2]) * track.pz())) / track.p();
  values[kMCVertexingTauxyProjected] = values[kMCVertexingLxyProjected] * m / (track.pt());
  values[kMCVertexingTauzProjected] = values[kMCVertexingLzProjected] * m / std::abs(track.pz());
  values[kMCVertexingTauxyzProjected] = values[kMCVertexingLxyzProjected] * m / (track.p());
}

template <int pairType, typename T, typename T1>
void VarManager::FillEnergyCorrelatorsMC(T const& track, T1 const& t1, float* values, float Translow, float Transhigh, float Accweight)
{
  // energy correlators
  float MassHadron = o2::constants::physics::MassPionCharged;
  if constexpr (pairType == kJpsiHadronMass) {
    MassHadron = std::sqrt(t1.e() * t1.e() - t1.p() * t1.p());
  }
  ROOT::Math::PtEtaPhiMVector v1(track.pt(), track.eta(), track.phi(), o2::constants::physics::MassJPsi);
  float deltaphi = RecoDecay::constrainAngle(track.phi() - t1.phi(), -o2::constants::math::PIHalf);
  float deltaeta = t1.eta() - track.eta();
  ROOT::Math::PtEtaPhiMVector v2(t1.pt(), t1.eta(), t1.phi(), MassHadron);
  float E_boost = LorentzTransformJpsihadroncosChi("weight_boost", v1, v2);
  float CosChi = LorentzTransformJpsihadroncosChi("coschi", v1, v2);
  float CosTheta = LorentzTransformJpsihadroncosChi("costheta", v1, v2);
  values[kMCAccweight] = Accweight;
  values[kMCCosChi] = CosChi;
  values[kMCWeight_before] = t1.pt() / o2::constants::physics::MassJPsi * Accweight;
  values[kMCEWeight_before] = t1.e() / o2::constants::physics::MassJPsi * Accweight;
  values[kMCCosTheta] = CosTheta;
  values[kMCdeltaphi] = deltaphi;
  values[kMCdeltaeta] = deltaeta;
  values[kMCHadronPt] = t1.pt();
  values[kMCHadronEta] = t1.eta();
  values[kMCHadronPhi] = RecoDecay::constrainAngle(t1.phi(), -o2::constants::math::PIHalf);
  values[kMCHadronPdgCode] = t1.pdgCode();
  values[kMCWeight] = E_boost / o2::constants::physics::MassJPsi * Accweight;

  values[kMCCosChi_randomPhi_trans] = o2::dqconstants::InvalidValueF;
  values[kMCCosChi_randomPhi_toward] = o2::dqconstants::InvalidValueF;
  values[kMCCosChi_randomPhi_away] = o2::dqconstants::InvalidValueF;

  values[kMCdeltaphi_randomPhi_trans] = o2::dqconstants::InvalidValueF;
  values[kMCdeltaphi_randomPhi_toward] = o2::dqconstants::InvalidValueF;
  values[kMCdeltaphi_randomPhi_away] = o2::dqconstants::InvalidValueF;

  float randomPhi_trans = o2::constants::math::PIHalf;
  float randomPhi_toward = o2::constants::math::PIHalf;
  float randomPhi_away = o2::constants::math::PIHalf;

  float deltaphitrans = RecoDecay::constrainAngle(track.phi() - t1.phi(), -o2::constants::math::PI);
  if ((deltaphitrans > -Transhigh * o2::constants::math::PI && deltaphitrans < -Translow * o2::constants::math::PI) || (deltaphitrans > Translow * o2::constants::math::PI && deltaphitrans < Transhigh * o2::constants::math::PI)) {
    randomPhi_trans = gRandom->Uniform(-o2::constants::math::PIHalf, 3. * o2::constants::math::PIHalf);
    randomPhi_toward = gRandom->Uniform(-o2::constants::math::PIHalf, 3. * o2::constants::math::PIHalf);
    randomPhi_away = gRandom->Uniform(-o2::constants::math::PIHalf, 3. * o2::constants::math::PIHalf);

    values[kMCHadronpt_randomPhi_trans] = v2.pt();
    ROOT::Math::PtEtaPhiMVector v2_randomPhi_trans(v2.pt(), v2.eta(), randomPhi_trans, MassHadron);
    values[kMCCosChi_randomPhi_trans] = LorentzTransformJpsihadroncosChi("coschi", v1, v2_randomPhi_trans);
    values[kMCWeight_randomPhi_trans] = LorentzTransformJpsihadroncosChi("weight_boost", v1, v2_randomPhi_trans) / v1.M() * Accweight;

    ROOT::Math::PtEtaPhiMVector v2_randomPhi_toward(v2.pt(), v2.eta(), randomPhi_toward, MassHadron);
    values[kMCCosChi_randomPhi_toward] = LorentzTransformJpsihadroncosChi("coschi", v1, v2_randomPhi_toward);
    values[kMCWeight_randomPhi_toward] = LorentzTransformJpsihadroncosChi("weight_boost", v1, v2_randomPhi_toward) / v1.M() * Accweight;

    ROOT::Math::PtEtaPhiMVector v2_randomPhi_away(v2.pt(), v2.eta(), randomPhi_away, MassHadron);
    values[kMCCosChi_randomPhi_away] = LorentzTransformJpsihadroncosChi("coschi", v1, v2_randomPhi_away);
    values[kMCWeight_randomPhi_away] = LorentzTransformJpsihadroncosChi("weight_boost", v1, v2_randomPhi_away) / v1.M() * Accweight;

    values[kMCdeltaphi_randomPhi_trans] = RecoDecay::constrainAngle(v1.phi() - randomPhi_trans, -o2::constants::math::PIHalf);
    values[kMCdeltaphi_randomPhi_toward] = RecoDecay::constrainAngle(v1.phi() - randomPhi_toward, -o2::constants::math::PIHalf);
    values[kMCdeltaphi_randomPhi_away] = RecoDecay::constrainAngle(v1.phi() - randomPhi_away, -o2::constants::math::PIHalf);
  }
}

template <uint32_t fillMap, typename T1, typename T2, typename C>
void VarManager::FillPairPropagateMuon(T1 const& muon1, T2 const& muon2, const C& collision, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }
  o2::dataformats::GlobalFwdTrack propmuon1 = PropagateMuon(muon1, collision);
  o2::dataformats::GlobalFwdTrack propmuon2 = PropagateMuon(muon2, collision);

  float m = o2::constants::physics::MassMuon;

  ROOT::Math::PtEtaPhiMVector v1(propmuon1.getPt(), propmuon1.getEta(), propmuon1.getPhi(), m);
  ROOT::Math::PtEtaPhiMVector v2(propmuon2.getPt(), propmuon2.getEta(), propmuon2.getPhi(), m);
  ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;
  values[kMass] = v12.M();
  values[kPt] = v12.Pt();
  values[kEta] = v12.Eta();
  values[kPhi] = v12.Phi();
  values[kRap] = -v12.Rapidity();

  double Ptot1 = std::sqrt(v1.Px() * v1.Px() + v1.Py() * v1.Py() + v1.Pz() * v1.Pz());
  double Ptot2 = std::sqrt(v2.Px() * v2.Px() + v2.Py() * v2.Py() + v2.Pz() * v2.Pz());
  values[kDeltaPtotTracks] = Ptot1 - Ptot2;
}

template <int pairType, uint32_t fillMap, typename T1, typename T2>
void VarManager::FillPair(T1 const& t1, T2 const& t2, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  float m1 = o2::constants::physics::MassElectron;
  float m2 = o2::constants::physics::MassElectron;
  if constexpr (pairType == kDecayToMuMu) {
    m1 = o2::constants::physics::MassMuon;
    m2 = o2::constants::physics::MassMuon;
  }

  if constexpr (pairType == kDecayToPiPi) {
    m1 = o2::constants::physics::MassPionCharged;
    m2 = o2::constants::physics::MassPionCharged;
  }

  if constexpr (pairType == kDecayToPrPi) {
    m1 = o2::constants::physics::MassProton;
    m2 = o2::constants::physics::MassPionCharged;
  }

  if constexpr (pairType == kDecayToKchKch) {
    m1 = o2::constants::physics::MassKaonCharged;
    m2 = o2::constants::physics::MassKaonCharged;
  }

  if constexpr (pairType == kDecayToPrAPr) {
    m1 = o2::constants::physics::MassProton;
    m2 = o2::constants::physics::MassProton;
  }

  if constexpr (pairType == kDecayToKPi) {
    m1 = o2::constants::physics::MassKaonCharged;
    m2 = o2::constants::physics::MassPionCharged;
    // Make the TPC information of the kaon available for pair histograms
    values[kPin_leg1] = t1.tpcInnerParam();
    values[kTPCnSigmaKa_leg1] = t1.tpcNSigmaKa();
  }

  if constexpr (pairType == kElectronMuon) {
    m2 = o2::constants::physics::MassMuon;
  }

  values[kCharge] = t1.sign() + t2.sign();
  values[kCharge1] = t1.sign();
  values[kCharge2] = t2.sign();
  ROOT::Math::PtEtaPhiMVector v1(t1.pt(), t1.eta(), t1.phi(), m1);
  ROOT::Math::PtEtaPhiMVector v2(t2.pt(), t2.eta(), t2.phi(), m2);
  ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;
  values[kMass] = v12.M();
  values[kPt] = v12.Pt();
  values[kEta] = v12.Eta();
  // values[kPhi] = v12.Phi();
  values[kPhi] = RecoDecay::constrainAngle(v12.Phi());
  values[kRap] = -v12.Rapidity();
  double Ptot1 = std::sqrt(v1.Px() * v1.Px() + v1.Py() * v1.Py() + v1.Pz() * v1.Pz());
  double Ptot2 = std::sqrt(v2.Px() * v2.Px() + v2.Py() * v2.Py() + v2.Pz() * v2.Pz());
  values[kDeltaPtotTracks] = Ptot1 - Ptot2;

  values[kPt1] = t1.pt();
  values[kEta1] = t1.eta();
  values[kPhi1] = t1.phi();
  values[kPt2] = t2.pt();
  values[kEta2] = t2.eta();
  values[kPhi2] = t2.phi();

  if (fgUsedVars[kDeltaPhi_Random] || fgUsedVars[kCos2DeltaPhi_Random]) {
    ROOT::Math::Boost boostv12{v12.BoostToCM()};
    ROOT::Math::PtEtaPhiMVector v_daughter = boostv12(t1.sign() > 0 ? v1 : v2);
    float phi = RecoDecay::constrainAngle(v_daughter.Phi(), -o2::constants::math::PI);
    values[kPhiDau] = phi;
    values[kDeltaPhi_Random] = phi > values[kRandomPsi2] ? phi - values[kRandomPsi2] : values[kRandomPsi2] - phi;
    values[kDeltaPhi_Random] = values[kDeltaPhi_Random] > o2::constants::math::PI ? o2::constants::math::TwoPI - values[kDeltaPhi_Random] : values[kDeltaPhi_Random];
    values[kDeltaPhi_Random] = values[kDeltaPhi_Random] > o2::constants::math::PIHalf ? o2::constants::math::PI - values[kDeltaPhi_Random] : values[kDeltaPhi_Random];
    values[kCos2DeltaPhi_Random] = std::cos(2. * (phi - values[kRandomPsi2]));
  }

  if (fgUsedVars[kDeltaPhiPair2]) {
    values[kDeltaPhiPair2] = RecoDecay::constrainAngle(v1.Phi() - v2.Phi(), -o2::constants::math::PIHalf);
  }

  if (fgUsedVars[kDeltaEtaPair2]) {
    values[kDeltaEtaPair2] = v1.Eta() - v2.Eta();
  }

  if (fgUsedVars[kPsiPair]) {
    values[kDeltaPhiPair] = (t1.sign() * fgMagField > 0.) ? (v1.Phi() - v2.Phi()) : (v2.Phi() - v1.Phi());
    double xipair = std::acos((v1.Px() * v2.Px() + v1.Py() * v2.Py() + v1.Pz() * v2.Pz()) / v1.P() / v2.P());
    values[kPsiPair] = (t1.sign() * fgMagField > 0.) ? std::asin((v1.Theta() - v2.Theta()) / xipair) : std::asin((v2.Theta() - v1.Theta()) / xipair);
  }

  if (fgUsedVars[kOpeningAngle]) {
    double scalar = v1.Px() * v2.Px() + v1.Py() * v2.Py() + v1.Pz() * v2.Pz();
    double Ptot12 = Ptot1 * Ptot2;
    if (Ptot12 <= 0) {
      values[kOpeningAngle] = 0.;
    } else {
      double arg = scalar / Ptot12;
      if (arg > 1.) {
        arg = 1.;
      }
      if (arg < o2::dqconstants::InvalidIndex) {
        arg = o2::dqconstants::InvalidIndex;
      }
      values[kOpeningAngle] = std::acos(arg);
    }
  }

  // polarization parameters
  bool useHE = fgUsedVars[kCosThetaHE] || fgUsedVars[kPhiHE];       // helicity frame
  bool useCS = fgUsedVars[kCosThetaCS] || fgUsedVars[kPhiCS];       // Collins-Soper frame
  bool useGJB1 = fgUsedVars[kCosThetaGJB1] || fgUsedVars[kPhiGJB1]; // Gottfried-Jackson frame, beam 1 (+z)
  bool useGJB2 = fgUsedVars[kCosThetaGJB2] || fgUsedVars[kPhiGJB2]; // Gottfried-Jackson frame, beam 2 (-z)
  bool usePP = fgUsedVars[kCosThetaPP];                             // production plane frame
  bool useRM = fgUsedVars[kCosThetaRM];                             // Random frame

  if (useHE || useCS || useGJB1 || useGJB2 || usePP || useRM) {
    ROOT::Math::Boost boostv12{v12.BoostToCM()};
    ROOT::Math::XYZVectorF v1_CM{(boostv12(v1).Vect()).Unit()};
    ROOT::Math::XYZVectorF v2_CM{(boostv12(v2).Vect()).Unit()};
    ROOT::Math::XYZVectorF Beam1_CM{(boostv12(fgBeamA).Vect()).Unit()};
    ROOT::Math::XYZVectorF Beam2_CM{(boostv12(fgBeamC).Vect()).Unit()};

    // using positive sign convention for the first track
    ROOT::Math::XYZVectorF v_CM = (t1.sign() > 0 ? v1_CM : v2_CM);

    if (useHE) {
      ROOT::Math::XYZVectorF zaxis_HE{(v12.Vect()).Unit()};
      ROOT::Math::XYZVectorF yaxis_HE{(Beam1_CM.Cross(Beam2_CM)).Unit()};
      ROOT::Math::XYZVectorF xaxis_HE{(yaxis_HE.Cross(zaxis_HE)).Unit()};
      if (fgUsedVars[kCosThetaHE]) {
        values[kCosThetaHE] = zaxis_HE.Dot(v_CM);
      }
      if (fgUsedVars[kPhiHE]) {
        values[kPhiHE] = RecoDecay::constrainAngle(std::atan2(yaxis_HE.Dot(v_CM), xaxis_HE.Dot(v_CM)));
      }
      if (fgUsedVars[kPhiTildeHE]) {
        if (fgUsedVars[kCosThetaHE] && fgUsedVars[kPhiHE]) {
          if (values[kCosThetaHE] > 0) {
            values[kPhiTildeHE] = RecoDecay::constrainAngle(values[kPhiHE] - o2::constants::math::PIQuarter); // phi_tilde = phi - pi/4
          } else {
            values[kPhiTildeHE] = RecoDecay::constrainAngle(values[kPhiHE] - 3. * o2::constants::math::PIQuarter); // phi_tilde = phi - 3pi/4
          }
        } else {
          values[kPhiTildeHE] = o2::dqconstants::InvalidValueF; // not computable
        }
      }
    }

    if (useCS) {
      ROOT::Math::XYZVectorF zaxis_CS{(Beam1_CM - Beam2_CM).Unit()};
      ROOT::Math::XYZVectorF yaxis_CS{(Beam1_CM.Cross(Beam2_CM)).Unit()};
      ROOT::Math::XYZVectorF xaxis_CS{(yaxis_CS.Cross(zaxis_CS)).Unit()};
      if (fgUsedVars[kCosThetaCS]) {
        values[kCosThetaCS] = zaxis_CS.Dot(v_CM);
      }
      if (fgUsedVars[kPhiCS]) {
        values[kPhiCS] = RecoDecay::constrainAngle(std::atan2(yaxis_CS.Dot(v_CM), xaxis_CS.Dot(v_CM)));
      }
      if (fgUsedVars[kPhiTildeCS]) {
        if (fgUsedVars[kCosThetaCS] && fgUsedVars[kPhiCS]) {
          if (values[kCosThetaCS] > 0) {
            values[kPhiTildeCS] = RecoDecay::constrainAngle(values[kPhiCS] - o2::constants::math::PIQuarter); // phi_tilde = phi - pi/4
          } else {
            values[kPhiTildeCS] = RecoDecay::constrainAngle(values[kPhiCS] - 3. * o2::constants::math::PIQuarter); // phi_tilde = phi - 3pi/4
          }
        } else {
          values[kPhiTildeCS] = o2::dqconstants::InvalidValueF; // not computable
        }
      }
    }

    if (useGJB1) {
      // z-axis: beam direction in the mother rest frame
      ROOT::Math::XYZVectorF zaxis_GJB1{Beam1_CM.Unit()};
      // mother momentum in LAB (defines the production plane)
      ROOT::Math::XYZVectorF motherLab_GJB1{(ROOT::Math::XYZVectorF(v12.Vect())).Unit()};
      // y-axis: normal to the production plane (fallback to (0,1,0) if degenerate)
      ROOT::Math::XYZVectorF yaxis_GJB1{zaxis_GJB1.Cross(motherLab_GJB1)};
      if (yaxis_GJB1.Mag2() > o2::dqconstants::defaults::GJMinMagnitude) {
        yaxis_GJB1 = yaxis_GJB1.Unit();
      } else {
        yaxis_GJB1 = ROOT::Math::XYZVectorF(0.f, 1.f, 0.f);
      }
      ROOT::Math::XYZVectorF xaxis_GJB1{(yaxis_GJB1.Cross(zaxis_GJB1)).Unit()};
      if (fgUsedVars[kCosThetaGJB1]) {
        values[kCosThetaGJB1] = zaxis_GJB1.Dot(v_CM);
      }
      if (fgUsedVars[kPhiGJB1]) {
        values[kPhiGJB1] = RecoDecay::constrainAngle(std::atan2(yaxis_GJB1.Dot(v_CM), xaxis_GJB1.Dot(v_CM)));
      }
      if (fgUsedVars[kPhiTildeGJB1]) {
        if (fgUsedVars[kCosThetaGJB1] && fgUsedVars[kPhiGJB1]) {
          if (values[kCosThetaGJB1] > 0) {
            values[kPhiTildeGJB1] = RecoDecay::constrainAngle(values[kPhiGJB1] - o2::constants::math::PIQuarter); // phi_tilde = phi - pi/4
          } else {
            values[kPhiTildeGJB1] = RecoDecay::constrainAngle(values[kPhiGJB1] - 3. * o2::constants::math::PIQuarter); // phi_tilde = phi - 3pi/4
          }
        } else {
          values[kPhiTildeGJB1] = o2::dqconstants::InvalidValueF; // not computable
        }
      }
    }

    if (useGJB2) {
      // z-axis: beam direction in the mother rest frame
      ROOT::Math::XYZVectorF zaxis_GJB2{Beam2_CM.Unit()};
      // mother momentum in LAB (defines the production plane)
      ROOT::Math::XYZVectorF motherLab_GJB2{(ROOT::Math::XYZVectorF(v12.Vect())).Unit()};
      // y-axis: normal to the production plane (fallback to (0,1,0) if degenerate)
      ROOT::Math::XYZVectorF yaxis_GJB2{zaxis_GJB2.Cross(motherLab_GJB2)};
      if (yaxis_GJB2.Mag2() > o2::dqconstants::defaults::GJMinMagnitude) {
        yaxis_GJB2 = yaxis_GJB2.Unit();
      } else {
        yaxis_GJB2 = ROOT::Math::XYZVectorF(0.f, 1.f, 0.f);
      }
      ROOT::Math::XYZVectorF xaxis_GJB2{(yaxis_GJB2.Cross(zaxis_GJB2)).Unit()};
      if (fgUsedVars[kCosThetaGJB2]) {
        values[kCosThetaGJB2] = zaxis_GJB2.Dot(v_CM);
      }
      if (fgUsedVars[kPhiGJB2]) {
        values[kPhiGJB2] = RecoDecay::constrainAngle(std::atan2(yaxis_GJB2.Dot(v_CM), xaxis_GJB2.Dot(v_CM)));
      }
      if (fgUsedVars[kPhiTildeGJB2]) {
        if (fgUsedVars[kCosThetaGJB2] && fgUsedVars[kPhiGJB2]) {
          if (values[kCosThetaGJB2] > 0) {
            values[kPhiTildeGJB2] = RecoDecay::constrainAngle(values[kPhiGJB2] - o2::constants::math::PIQuarter); // phi_tilde = phi - pi/4
          } else {
            values[kPhiTildeGJB2] = RecoDecay::constrainAngle(values[kPhiGJB2] - 3. * o2::constants::math::PIQuarter); // phi_tilde = phi - 3pi/4
          }
        } else {
          values[kPhiTildeGJB2] = o2::dqconstants::InvalidValueF; // not computable
        }
      }
    }

    if (usePP) {
      ROOT::Math::XYZVector zaxis_PP = ROOT::Math::XYZVector(v12.Py(), -v12.Px(), 0.f);
      ROOT::Math::XYZVector yaxis_PP{(v12.Vect()).Unit()};
      ROOT::Math::XYZVector xaxis_PP{(yaxis_PP.Cross(zaxis_PP)).Unit()};
      if (fgUsedVars[kCosThetaPP]) {
        values[kCosThetaPP] = zaxis_PP.Dot(v_CM) / std::sqrt(zaxis_PP.Mag2());
      }
      if (fgUsedVars[kPhiPP]) {
        values[kPhiPP] = RecoDecay::constrainAngle(std::atan2(yaxis_PP.Dot(v_CM), xaxis_PP.Dot(v_CM)));
      }
      if (fgUsedVars[kPhiTildePP]) {
        if (fgUsedVars[kCosThetaPP] && fgUsedVars[kPhiPP]) {
          if (values[kCosThetaPP] > 0) {
            values[kPhiTildePP] = RecoDecay::constrainAngle(values[kPhiPP] - o2::constants::math::PIQuarter); // phi_tilde = phi - pi/4
          } else {
            values[kPhiTildePP] = RecoDecay::constrainAngle(values[kPhiPP] - 3. * o2::constants::math::PIQuarter); // phi_tilde = phi - 3pi/4
          }
        } else {
          values[kPhiTildePP] = o2::dqconstants::InvalidValueF; // not computable
        }
      }
    }

    if (useRM) {
      double randomCostheta = gRandom->Uniform(-1., 1.);
      double randomPhi = gRandom->Uniform(0., o2::constants::math::TwoPI);
      ROOT::Math::XYZVectorF zaxis_RM(randomCostheta, std::sqrt(1 - randomCostheta * randomCostheta) * std::cos(randomPhi), std::sqrt(1 - randomCostheta * randomCostheta) * std::sin(randomPhi));
      if (fgUsedVars[kCosThetaRM]) {
        values[kCosThetaRM] = zaxis_RM.Dot(v_CM);
      }
    }
  }

  if (fgUsedVars[kCosThetaStarRandom]) {
    ROOT::Math::Boost boostv12{v12.BoostToCM()};
    ROOT::Math::XYZVectorF v1_CM{(boostv12(v1).Vect()).Unit()};
    ROOT::Math::XYZVectorF v2_CM{(boostv12(v2).Vect()).Unit()};

    // using positive sign convention for the first track
    ROOT::Math::XYZVectorF v_CM = (t1.sign() > 0 ? v1_CM : v2_CM);

    // Randomize the event plane angle to check the unpolarized contribution
    ROOT::Math::XYZVector zaxisRandom = ROOT::Math::XYZVector(-std::sin(values[kRandomPsi2]), std::cos(values[kRandomPsi2]), 0).Unit();
    values[kCosThetaStarRandom] = v_CM.Dot(zaxisRandom);
    values[kAbsCosThetaStarRandom] = std::abs(values[kCosThetaStarRandom]);
    values[kCos2ThetaStarRandom] = values[kCosThetaStarRandom] * values[kCosThetaStarRandom];

    // if the truth event plane angle is available, calculate the cos(theta*) with respect to the true event plane angle for comparison
    if (fgUsedVars[kMCCosThetaStar] && fgUsedVars[kMCEventPlaneAngle]) {
      // truth event plane angle
      ROOT::Math::XYZVector zaxisTrue = ROOT::Math::XYZVector(-std::sin(values[kMCEventPlaneAngle]), std::cos(values[kMCEventPlaneAngle]), 0).Unit();
      values[kMCCosThetaStar] = v_CM.Dot(zaxisTrue);
    }
  }
  if (fgUsedVars[kDeltaPhiPairRandom]) {
    values[kDeltaPhiPairRandom] = std::abs(std::remainder(v12.Phi() - values[kRandomPsi2], o2::constants::math::PI));
  }

  if constexpr ((pairType == kDecayToEE)) {
    if constexpr ((fillMap & ReducedTrackBarrel) > 0) {
      values[kITSclusterMap1] = t1.itsClusterMap();
      values[kITSclusterMap2] = t2.itsClusterMap();
    }
    if constexpr ((fillMap & TrackExtra) > 0 || (fillMap & ReducedTrackBarrel) > 0) {
      values[kPin_leg1] = t1.tpcInnerParam();
      values[kPin_leg2] = t2.tpcInnerParam();
    }

    if constexpr ((fillMap & ReducedTrackBarrelPID) > 0) {
      values[kTPCnSigmaEl1] = t1.tpcNSigmaEl();
      values[kTPCnSigmaEl2] = t2.tpcNSigmaEl();
    }

    if constexpr (((fillMap & TrackCov) > 0 || (fillMap & ReducedTrackBarrelCov) > 0)) {
      double dca1XY = t1.dcaXY();
      double dca2XY = t2.dcaXY();
      double dca1Z = t1.dcaZ();
      double dca2Z = t2.dcaZ();

      values[kDCAxy1] = dca1XY;
      values[kDCAz1] = dca1Z;
      values[kDCAxy2] = dca2XY;
      values[kDCAz2] = dca2Z;

      double dca1sigXY = dca1XY / std::sqrt(t1.cYY());
      double dca2sigXY = dca2XY / std::sqrt(t2.cYY());
      double dca1sigZ = dca1Z / std::sqrt(t1.cZZ());
      double dca2sigZ = dca2Z / std::sqrt(t2.cZZ());

      values[kDCAxyOverSig1] = dca1sigXY;
      values[kDCAzOverSig1] = dca1sigZ;
      values[kDCAxyOverSig2] = dca2sigXY;
      values[kDCAzOverSig2] = dca2sigZ;

      if (fgUsedVars[kQuadDCAabsXY] || fgUsedVars[kQuadDCAsigXY] || fgUsedVars[kQuadDCAabsZ] || fgUsedVars[kQuadDCAsigZ] || fgUsedVars[kQuadDCAsigXYZ] || fgUsedVars[kSignQuadDCAsigXY]) {
        // Quantities based on the barrel tables
        values[kQuadDCAabsXY] = std::sqrt((dca1XY * dca1XY + dca2XY * dca2XY) / 2);
        values[kQuadDCAsigXY] = std::sqrt((dca1sigXY * dca1sigXY + dca2sigXY * dca2sigXY) / 2);
        values[kQuadDCAabsZ] = std::sqrt((dca1Z * dca1Z + dca2Z * dca2Z) / 2);
        values[kQuadDCAsigZ] = std::sqrt((dca1sigZ * dca1sigZ + dca2sigZ * dca2sigZ) / 2);
        values[kSignQuadDCAsigXY] = t1.sign() * t2.sign() * std::copysign(1., dca1sigXY) * std::copysign(1., dca2sigXY) * std::sqrt((dca1sigXY * dca1sigXY + dca2sigXY * dca2sigXY) / 2);

        double det1 = t1.cYY() * t1.cZZ() - t1.cZY() * t1.cZY();
        double det2 = t2.cYY() * t2.cZZ() - t2.cZY() * t2.cZY();
        if ((det1 < 0) || (det2 < 0)) {
          values[kQuadDCAsigXYZ] = o2::dqconstants::InvalidValueF;
        } else {
          double chi2t1 = (dca1XY * dca1XY * t1.cZZ() + dca1Z * dca1Z * t1.cYY() - 2. * dca1XY * dca1Z * t1.cZY()) / det1;
          double chi2t2 = (dca2XY * dca2XY * t2.cZZ() + dca2Z * dca2Z * t2.cYY() - 2. * dca2XY * dca2Z * t2.cZY()) / det2;

          double dca1sigXYZ = std::sqrt(std::abs(chi2t1) / 2.);
          double dca2sigXYZ = std::sqrt(std::abs(chi2t2) / 2.);

          values[kQuadDCAsigXYZ] = std::sqrt((dca1sigXYZ * dca1sigXYZ + dca2sigXYZ * dca2sigXYZ) / 2);
        }
      }
    }
  }
  if constexpr ((pairType == kDecayToMuMu) && ((fillMap & ReducedMuonExtra) > 0)) {
    if (fgUsedVars[kQuadDCAabsXY]) {
      double dca1X = t1.fwdDcaX();
      double dca1Y = t1.fwdDcaY();
      double dca1XY = std::sqrt(dca1X * dca1X + dca1Y * dca1Y);
      double dca2X = t2.fwdDcaX();
      double dca2Y = t2.fwdDcaY();
      double dca2XY = std::sqrt(dca2X * dca2X + dca2Y * dca2Y);
      values[kQuadDCAabsXY] = std::sqrt((dca1XY * dca1XY + dca2XY * dca2XY) / 2.);
    }
  }
  if constexpr ((pairType == kElectronMuon) && ((fillMap & ReducedTrackBarrel) > 0)) {
    // DCA of the barrel (electron) leg; not filled in FillPairME since the mixed-event barrel track type has no DCA columns
    values[kDCAxy1] = t1.dcaXY();
    values[kDCAz1] = t1.dcaZ();
  }
  if (fgUsedVars[kPairPhiv]) {
    values[kPairPhiv] = calculatePhiV<pairType>(t1, t2);
  }
}

// change_start: rotation pair
template <int pairType, uint32_t fillMap, typename T1, typename T2>
void VarManager::FillPairRotation(T1 const& t1, T2 const& t2, int rotation, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  float m1 = o2::constants::physics::MassElectron;
  float m2 = o2::constants::physics::MassElectron;
  if constexpr (pairType == kDecayToMuMu) {
    m1 = o2::constants::physics::MassMuon;
    m2 = o2::constants::physics::MassMuon;
  }

  if constexpr (pairType == kDecayToPiPi) {
    m1 = o2::constants::physics::MassPionCharged;
    m2 = o2::constants::physics::MassPionCharged;
  }

  if constexpr (pairType == kDecayToPrPi) {
    m1 = o2::constants::physics::MassProton;
    m2 = o2::constants::physics::MassPionCharged;
  }

  if constexpr (pairType == kDecayToKPi) {
    m1 = o2::constants::physics::MassKaonCharged;
    m2 = o2::constants::physics::MassPionCharged;
    // Make the TPC information of the kaon available for pair histograms
    values[kPin_leg1] = t1.tpcInnerParam();
    values[kTPCnSigmaKa_leg1] = t1.tpcNSigmaKa();
  }

  if constexpr (pairType == kElectronMuon) {
    m2 = o2::constants::physics::MassMuon;
  }

  double rotationphi2 = t2.phi();

  if (rotation == o2::dqconstants::defaults::RotationType1) {
    rotationphi2 = t2.phi() + o2::constants::math::PI;
  } else if (rotation == o2::dqconstants::defaults::RotationType2) {
    rotationphi2 = 2 * values[kPsi2A] - t2.phi();
  } else if (rotation == o2::dqconstants::defaults::RotationType3) {
    rotationphi2 = 2 * values[kPsi2A] - t2.phi() + o2::constants::math::PI;
  }

  rotationphi2 = RecoDecay::constrainAngle(rotationphi2, 0.f);

  values[kCharge] = t1.sign() + t2.sign();
  values[kCharge1] = t1.sign();
  values[kCharge2] = t2.sign();
  ROOT::Math::PtEtaPhiMVector v1(t1.pt(), t1.eta(), t1.phi(), m1);
  ROOT::Math::PtEtaPhiMVector v2(t2.pt(), t2.eta(), rotationphi2, m2);
  ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;
  values[kMass] = v12.M();
  values[kPt] = v12.Pt();
  values[kEta] = v12.Eta();
  // values[kPhi] = v12.Phi();
  values[kPhi] = RecoDecay::constrainAngle(v12.Phi());
  values[kRap] = -v12.Rapidity();
  double Ptot1 = std::sqrt(v1.Px() * v1.Px() + v1.Py() * v1.Py() + v1.Pz() * v1.Pz());
  double Ptot2 = std::sqrt(v2.Px() * v2.Px() + v2.Py() * v2.Py() + v2.Pz() * v2.Pz());
  values[kDeltaPtotTracks] = Ptot1 - Ptot2;

  values[kPt1] = t1.pt();
  values[kEta1] = t1.eta();
  values[kPhi1] = t1.phi();
  values[kPt2] = t2.pt();
  values[kEta2] = t2.eta();
  values[kPhi2] = rotationphi2;
}

template <int pairType, uint32_t fillMap, typename C, typename T1, typename T2>
void VarManager::FillPairCollision(const C& collision, T1 const& t1, T2 const& t2, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  if constexpr ((pairType == kDecayToEE) && ((fillMap & TrackCov) > 0 || (fillMap & ReducedTrackBarrelCov) > 0)) {

    if (fgUsedVars[kQuadDCAabsXY] || fgUsedVars[kQuadDCAsigXY] || fgUsedVars[kQuadDCAabsZ] || fgUsedVars[kQuadDCAsigZ] || fgUsedVars[kQuadDCAsigXYZ] || fgUsedVars[kSignQuadDCAsigXY]) {

      auto trackPart1 = getTrackPar(t1);
      std::array<float, o2::dqconstants::defaults::NumDCAPars> dca1{o2::dqconstants::defaults::InitialDCA, o2::dqconstants::defaults::InitialDCA};
      trackPart1.propagateParamToDCA({collision.posX(), collision.posY(), collision.posZ()}, fgMagField, &dca1);

      auto trackPart2 = getTrackPar(t2);
      std::array<float, o2::dqconstants::defaults::NumDCAPars> dca2{o2::dqconstants::defaults::InitialDCA, o2::dqconstants::defaults::InitialDCA};
      trackPart2.propagateParamToDCA({collision.posX(), collision.posY(), collision.posZ()}, fgMagField, &dca2);

      // Recalculated quantities
      double dca1XY = dca1[0];
      double dca2XY = dca2[0];
      double dca1Z = dca1[1];
      double dca2Z = dca2[1];
      double dca1sigXY = dca1XY / std::sqrt(t1.cYY());
      double dca2sigXY = dca2XY / std::sqrt(t2.cYY());
      double dca1sigZ = dca1Z / std::sqrt(t1.cZZ());
      double dca2sigZ = dca2Z / std::sqrt(t2.cZZ());

      values[kQuadDCAabsXY] = std::sqrt((dca1XY * dca1XY + dca2XY * dca2XY) / 2);
      values[kQuadDCAsigXY] = std::sqrt((dca1sigXY * dca1sigXY + dca2sigXY * dca2sigXY) / 2);
      values[kQuadDCAabsZ] = std::sqrt((dca1Z * dca1Z + dca2Z * dca2Z) / 2);
      values[kQuadDCAsigZ] = std::sqrt((dca1sigZ * dca1sigZ + dca2sigZ * dca2sigZ) / 2);
      values[kSignQuadDCAsigXY] = t1.sign() * t2.sign() * std::copysign(1., dca1sigXY) * std::copysign(1., dca2sigXY) * std::sqrt((dca1sigXY * dca1sigXY + dca2sigXY * dca2sigXY) / 2);

      double det1 = t1.cYY() * t1.cZZ() - t1.cZY() * t1.cZY();
      double det2 = t2.cYY() * t2.cZZ() - t2.cZY() * t2.cZY();
      if ((det1 < 0) || (det2 < 0)) {
        values[kQuadDCAsigXYZ] = o2::dqconstants::InvalidValueF;
      } else {
        double chi2t1 = (dca1XY * dca1XY * t1.cZZ() + dca1Z * dca1Z * t1.cYY() - 2. * dca1XY * dca1Z * t1.cZY()) / det1;
        double chi2t2 = (dca2XY * dca2XY * t2.cZZ() + dca2Z * dca2Z * t2.cYY() - 2. * dca2XY * dca2Z * t2.cZY()) / det2;

        double dca1sigXYZ = std::sqrt(std::abs(chi2t1) / 2.);
        double dca2sigXYZ = std::sqrt(std::abs(chi2t2) / 2.);

        values[kQuadDCAsigXYZ] = std::sqrt((dca1sigXYZ * dca1sigXYZ + dca2sigXYZ * dca2sigXYZ) / 2);
      }
    }
  }
}

template <int pairType, uint32_t fillMap, typename C, typename T1, typename T2, typename M, typename P>
void VarManager::FillPairCollisionMatCorr(C const& collision, T1 const& t1, T2 const& t2, M const& materialCorr, P const& propagator, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  if constexpr ((pairType == kDecayToEE) && ((fillMap & TrackCov) > 0 || (fillMap & ReducedTrackBarrelCov) > 0)) {

    if (fgUsedVars[kQuadDCAabsXY] || fgUsedVars[kQuadDCAsigXY] || fgUsedVars[kQuadDCAabsZ] || fgUsedVars[kQuadDCAsigZ] || fgUsedVars[kQuadDCAsigXYZ] || fgUsedVars[kSignQuadDCAsigXY]) {

      auto trackPart1 = getTrackPar(t1);
      std::array<float, o2::dqconstants::defaults::NumDCAPars> dca1{o2::dqconstants::defaults::InitialDCA, o2::dqconstants::defaults::InitialDCA};
      std::array<float, o2::dqconstants::defaults::NumTrkComponents> pVect1 = {t1.px(), t1.py(), t1.pz()};
      // trackPar.propagateParamToDCA({collision.posX(), collision.posY(), collision.posZ()}, fgMagField, &dca);
      propagator->propagateToDCABxByBz({collision.posX(), collision.posY(), collision.posZ()}, trackPart1, 2.f, materialCorr, &dca1);
      getPxPyPz(trackPart1, pVect1);

      auto trackPart2 = getTrackPar(t2);
      std::array<float, o2::dqconstants::defaults::NumDCAPars> dca2{o2::dqconstants::defaults::InitialDCA, o2::dqconstants::defaults::InitialDCA};
      std::array<float, o2::dqconstants::defaults::NumTrkComponents> pVect2 = {t2.px(), t2.py(), t2.pz()};
      // trackPar.propagateParamToDCA({collision.posX(), collision.posY(), collision.posZ()}, fgMagField, &dca);
      propagator->propagateToDCABxByBz({collision.posX(), collision.posY(), collision.posZ()}, trackPart2, 2.f, materialCorr, &dca2);
      getPxPyPz(trackPart2, pVect2);

      // Recalculated quantities
      double dca1XY = dca1[0];
      double dca2XY = dca2[0];
      double dca1Z = dca1[1];
      double dca2Z = dca2[1];
      double dca1sigXY = dca1XY / std::sqrt(t1.cYY());
      double dca2sigXY = dca2XY / std::sqrt(t2.cYY());
      double dca1sigZ = dca1Z / std::sqrt(t1.cZZ());
      double dca2sigZ = dca2Z / std::sqrt(t2.cZZ());

      values[kQuadDCAabsXY] = std::sqrt((dca1XY * dca1XY + dca2XY * dca2XY) / 2);
      values[kQuadDCAsigXY] = std::sqrt((dca1sigXY * dca1sigXY + dca2sigXY * dca2sigXY) / 2);
      values[kQuadDCAabsZ] = std::sqrt((dca1Z * dca1Z + dca2Z * dca2Z) / 2);
      values[kQuadDCAsigZ] = std::sqrt((dca1sigZ * dca1sigZ + dca2sigZ * dca2sigZ) / 2);
      values[kSignQuadDCAsigXY] = t1.sign() * t2.sign() * std::copysign(1., dca1sigXY) * std::copysign(1., dca2sigXY) * std::sqrt((dca1sigXY * dca1sigXY + dca2sigXY * dca2sigXY) / 2);

      double det1 = t1.cYY() * t1.cZZ() - t1.cZY() * t1.cZY();
      double det2 = t2.cYY() * t2.cZZ() - t2.cZY() * t2.cZY();
      if ((det1 < 0) || (det2 < 0)) {
        values[kQuadDCAsigXYZ] = o2::dqconstants::InvalidValueF;
      } else {
        double chi2t1 = (dca1XY * dca1XY * t1.cZZ() + dca1Z * dca1Z * t1.cYY() - 2. * dca1XY * dca1Z * t1.cZY()) / det1;
        double chi2t2 = (dca2XY * dca2XY * t2.cZZ() + dca2Z * dca2Z * t2.cYY() - 2. * dca2XY * dca2Z * t2.cZY()) / det2;

        double dca1sigXYZ = std::sqrt(std::abs(chi2t1) / 2.);
        double dca2sigXYZ = std::sqrt(std::abs(chi2t2) / 2.);

        values[kQuadDCAsigXYZ] = std::sqrt((dca1sigXYZ * dca1sigXYZ + dca2sigXYZ * dca2sigXYZ) / 2);
      }
    }
  }
}

template <typename T1, typename T2, typename T3>
void VarManager::FillTriple(T1 const& t1, T2 const& t2, T3 const& t3, float* values, PairCandidateType pairType)
{

  if (!values) {
    values = static_cast<float*>(fgValues);
  }
  if (pairType == kTripleCandidateToEEPhoton) {
    float m1 = o2::constants::physics::MassElectron;
    float m3 = o2::constants::physics::MassPhoton;
    float m4 = o2::constants::physics::MassJPsi;

    ROOT::Math::PtEtaPhiMVector v1(t1.pt(), t1.eta(), t1.phi(), m1);
    ROOT::Math::PtEtaPhiMVector v2(t2.pt(), t2.eta(), t2.phi(), m1);
    ROOT::Math::PtEtaPhiMVector v3(t3.pt(), t3.eta(), t3.phi(), m3);
    ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;
    ROOT::Math::PtEtaPhiMVector v123 = v12 + v3;
    values[kPairMass] = v123.M();
    values[kPairPt] = v123.Pt();
    values[kPairEta] = v123.Eta();
    values[kPairPhi] = v123.Phi();
    values[kPairMassDau] = v12.M();
    values[kMassDau] = m3;
    values[kPairPtDau] = v12.Pt();
    values[kPt] = t3.pt();
    values[kEta] = t3.eta();
    values[kEta1] = t1.eta();
    values[kEta2] = t2.eta();
    values[kDeltaEta] = v12.Eta();
    values[VarManager::kDeltaMass] = v123.M() - v12.M();
    values[VarManager::kDeltaMass_jpsi] = v123.M() - v12.M() + m4;
    values[kRap] = v123.Rapidity();
    values[kPt1] = t1.pt();
    values[kPt2] = t2.pt();
  }

  if (pairType == kTripleCandidateToKPiPi) {
    float m1 = o2::constants::physics::MassKaonCharged;
    float m2 = o2::constants::physics::MassPionCharged;

    ROOT::Math::PtEtaPhiMVector v1(t1.pt(), t1.eta(), t1.phi(), m1);
    ROOT::Math::PtEtaPhiMVector v2(t2.pt(), t2.eta(), t2.phi(), m2);
    ROOT::Math::PtEtaPhiMVector v3(t3.pt(), t3.eta(), t3.phi(), m2);
    ROOT::Math::PtEtaPhiMVector v123 = v1 + v2 + v3;
    values[kMass] = v123.M();
    values[kPt] = v123.Pt();
    values[kEta] = v123.Eta();
    values[kPhi] = v123.Phi();
    values[kRap] = -v123.Rapidity();
    values[kCharge] = t1.sign() + t2.sign() + t3.sign();
    values[kS12] = (v1 + v2).M2();
    values[kS13] = (v1 + v3).M2();
    values[kS23] = (v2 + v3).M2();
  }

  if (pairType == kTripleCandidateToPKPi) {
    float m1 = o2::constants::physics::MassProton;
    float m2 = o2::constants::physics::MassKaonCharged;
    float m3 = o2::constants::physics::MassPionCharged;

    ROOT::Math::PtEtaPhiMVector v1(t1.pt(), t1.eta(), t1.phi(), m1);
    ROOT::Math::PtEtaPhiMVector v2(t2.pt(), t2.eta(), t2.phi(), m2);
    ROOT::Math::PtEtaPhiMVector v3(t3.pt(), t3.eta(), t3.phi(), m3);
    ROOT::Math::PtEtaPhiMVector v123 = v1 + v2 + v3;
    values[kMass] = v123.M();
    values[kPt] = v123.Pt();
    values[kEta] = v123.Eta();
    values[kPhi] = v123.Phi();
    values[kRap] = -v123.Rapidity();

    values[kPt1] = t1.pt();
    values[kPt2] = t2.pt();
    values[kPt3] = t3.pt();

    values[kEta1] = t1.eta();
    values[kEta2] = t2.eta();
    values[kEta3] = t3.eta();

    values[kPhi1] = t1.phi();
    values[kPhi2] = t2.phi();
    values[kPhi3] = t3.phi();

    values[kCharge1] = t1.sign();
    values[kCharge2] = t2.sign();
    values[kCharge3] = t3.sign();

    values[kDCAxy1] = t1.dcaXY();
    values[kDCAxy2] = t2.dcaXY();
    values[kDCAxy3] = t3.dcaXY();

    values[kDCAz1] = t1.dcaZ();
    values[kDCAz2] = t2.dcaZ();
    values[kDCAz3] = t3.dcaZ();
  }
}

template <uint32_t fillMap, int pairType, typename T1, typename T2>
void VarManager::FillPairME(T1 const& t1, T2 const& t2, float* values)
{
  //
  // Lightweight fill function called from the innermost event mixing loop
  //
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  float m1 = o2::constants::physics::MassElectron;
  float m2 = o2::constants::physics::MassElectron;
  if constexpr (pairType == kDecayToMuMu) {
    m1 = o2::constants::physics::MassMuon;
    m2 = o2::constants::physics::MassMuon;
  }

  if constexpr (pairType == kDecayToPiPi) {
    m1 = o2::constants::physics::MassPionCharged;
    m2 = o2::constants::physics::MassPionCharged;
  }

  if constexpr (pairType == kDecayToPrPi) {
    m1 = o2::constants::physics::MassProton;
    m2 = o2::constants::physics::MassPionCharged;
  }

  if constexpr (pairType == kElectronMuon) {
    m2 = o2::constants::physics::MassMuon;
  }

  ROOT::Math::PtEtaPhiMVector v1(t1.pt(), t1.eta(), t1.phi(), m1);
  ROOT::Math::PtEtaPhiMVector v2(t2.pt(), t2.eta(), t2.phi(), m2);
  ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;
  values[kMass] = v12.M();
  values[kPt] = v12.Pt();
  values[kEta] = v12.Eta();
  // values[kPhi] = v12.Phi();
  values[kPhi] = RecoDecay::constrainAngle(v12.Phi());
  values[kRap] = -v12.Rapidity();

  // Per-track quantities so ME histograms can use kPt1/kPt2/kEta1/kEta2/kPhi1/kPhi2 just like SE FillPair does.
  values[kPt1] = t1.pt();
  values[kEta1] = t1.eta();
  values[kPhi1] = t1.phi();
  values[kPt2] = t2.pt();
  values[kEta2] = t2.eta();
  values[kPhi2] = t2.phi();

  if (fgUsedVars[kDeltaPhiPair2]) {
    values[kDeltaPhiPair2] = RecoDecay::constrainAngle(v1.Phi() - v2.Phi(), -o2::constants::math::PIHalf);
  }

  if (fgUsedVars[kDeltaEtaPair2]) {
    values[kDeltaEtaPair2] = v1.Eta() - v2.Eta();
  }

  // polarization parameters
  bool useHE = fgUsedVars[kCosThetaHE] || fgUsedVars[kPhiHE];       // helicity frame
  bool useCS = fgUsedVars[kCosThetaCS] || fgUsedVars[kPhiCS];       // Collins-Soper frame
  bool useGJB1 = fgUsedVars[kCosThetaGJB1] || fgUsedVars[kPhiGJB1]; // Gottfried-Jackson frame, beam 1 (+z)
  bool useGJB2 = fgUsedVars[kCosThetaGJB2] || fgUsedVars[kPhiGJB2]; // Gottfried-Jackson frame, beam 2 (-z)
  bool usePP = fgUsedVars[kCosThetaPP];                             // production plane frame
  bool useRM = fgUsedVars[kCosThetaRM];                             // Random frame

  if (useHE || useCS || useGJB1 || useGJB2 || usePP || useRM) {
    ROOT::Math::Boost boostv12{v12.BoostToCM()};
    ROOT::Math::XYZVectorF v1_CM{(boostv12(v1).Vect()).Unit()};
    ROOT::Math::XYZVectorF v2_CM{(boostv12(v2).Vect()).Unit()};
    ROOT::Math::XYZVectorF Beam1_CM{(boostv12(fgBeamA).Vect()).Unit()};
    ROOT::Math::XYZVectorF Beam2_CM{(boostv12(fgBeamC).Vect()).Unit()};

    // using positive sign convention for the first track
    ROOT::Math::XYZVectorF v_CM = (t1.sign() > 0 ? v1_CM : v2_CM);

    if (useHE) {
      ROOT::Math::XYZVectorF zaxis_HE{(v12.Vect()).Unit()};
      ROOT::Math::XYZVectorF yaxis_HE{(Beam1_CM.Cross(Beam2_CM)).Unit()};
      ROOT::Math::XYZVectorF xaxis_HE{(yaxis_HE.Cross(zaxis_HE)).Unit()};
      if (fgUsedVars[kCosThetaHE]) {
        values[kCosThetaHE] = zaxis_HE.Dot(v_CM);
      }
      if (fgUsedVars[kPhiHE]) {
        values[kPhiHE] = RecoDecay::constrainAngle(std::atan2(yaxis_HE.Dot(v_CM), xaxis_HE.Dot(v_CM)));
      }
      if (fgUsedVars[kPhiTildeHE]) {
        if (fgUsedVars[kCosThetaHE] && fgUsedVars[kPhiHE]) {
          if (values[kCosThetaHE] > 0) {
            values[kPhiTildeHE] = RecoDecay::constrainAngle(values[kPhiHE] - o2::constants::math::PIQuarter); // phi_tilde = phi - pi/4
          } else {
            values[kPhiTildeHE] = RecoDecay::constrainAngle(values[kPhiHE] - 3. * o2::constants::math::PIQuarter); // phi_tilde = phi - 3pi/4
          }
        } else {
          values[kPhiTildeHE] = o2::dqconstants::InvalidValueF; // not computable
        }
      }
    }

    if (useCS) {
      ROOT::Math::XYZVectorF zaxis_CS{(Beam1_CM - Beam2_CM).Unit()};
      ROOT::Math::XYZVectorF yaxis_CS{(Beam1_CM.Cross(Beam2_CM)).Unit()};
      ROOT::Math::XYZVectorF xaxis_CS{(yaxis_CS.Cross(zaxis_CS)).Unit()};
      if (fgUsedVars[kCosThetaCS]) {
        values[kCosThetaCS] = zaxis_CS.Dot(v_CM);
      }
      if (fgUsedVars[kPhiCS]) {
        values[kPhiCS] = RecoDecay::constrainAngle(std::atan2(yaxis_CS.Dot(v_CM), xaxis_CS.Dot(v_CM)));
      }
      if (fgUsedVars[kPhiTildeCS]) {
        if (fgUsedVars[kCosThetaCS] && fgUsedVars[kPhiCS]) {
          if (values[kCosThetaCS] > 0) {
            values[kPhiTildeCS] = RecoDecay::constrainAngle(values[kPhiCS] - o2::constants::math::PIQuarter); // phi_tilde = phi - pi/4
          } else {
            values[kPhiTildeCS] = RecoDecay::constrainAngle(values[kPhiCS] - 3. * o2::constants::math::PIQuarter); // phi_tilde = phi - 3pi/4
          }
        } else {
          values[kPhiTildeCS] = o2::dqconstants::InvalidValueF; // not computable
        }
      }
    }

    if (useGJB1) {
      // z-axis: beam direction in the mother rest frame
      ROOT::Math::XYZVectorF zaxis_GJB1{Beam1_CM.Unit()};
      // mother momentum in LAB (defines the production plane)
      ROOT::Math::XYZVectorF motherLab_GJB1{(ROOT::Math::XYZVectorF(v12.Vect())).Unit()};
      // y-axis: normal to the production plane
      ROOT::Math::XYZVectorF yaxis_GJB1{zaxis_GJB1.Cross(motherLab_GJB1)};
      if (yaxis_GJB1.Mag2() > o2::dqconstants::defaults::GJMinMagnitude) {
        yaxis_GJB1 = yaxis_GJB1.Unit();
      } else {
        yaxis_GJB1 = ROOT::Math::XYZVectorF(0.f, 1.f, 0.f);
      }
      ROOT::Math::XYZVectorF xaxis_GJB1{(yaxis_GJB1.Cross(zaxis_GJB1)).Unit()};
      if (fgUsedVars[kCosThetaGJB1]) {
        values[kCosThetaGJB1] = zaxis_GJB1.Dot(v_CM);
      }
      if (fgUsedVars[kPhiGJB1]) {
        values[kPhiGJB1] = RecoDecay::constrainAngle(std::atan2(yaxis_GJB1.Dot(v_CM), xaxis_GJB1.Dot(v_CM)));
      }
      if (fgUsedVars[kPhiTildeGJB1]) {
        if (fgUsedVars[kCosThetaGJB1] && fgUsedVars[kPhiGJB1]) {
          if (values[kCosThetaGJB1] > 0) {
            values[kPhiTildeGJB1] = RecoDecay::constrainAngle(values[kPhiGJB1] - o2::constants::math::PIQuarter); // phi_tilde = phi - pi/4
          } else {
            values[kPhiTildeGJB1] = RecoDecay::constrainAngle(values[kPhiGJB1] - 3. * o2::constants::math::PIQuarter); // phi_tilde = phi - 3pi/4
          }
        } else {
          values[kPhiTildeGJB1] = o2::dqconstants::InvalidValueF; // not computable
        }
      }
    }

    if (useGJB2) {
      // z-axis: beam direction in the mother rest frame
      ROOT::Math::XYZVectorF zaxis_GJB2{Beam2_CM.Unit()};
      // mother momentum in LAB (defines the production plane)
      ROOT::Math::XYZVectorF motherLab_GJB2{(ROOT::Math::XYZVectorF(v12.Vect())).Unit()};
      // y-axis: normal to the production plane (fallback to (0,1,0) if degenerate)
      ROOT::Math::XYZVectorF yaxis_GJB2{zaxis_GJB2.Cross(motherLab_GJB2)};
      if (yaxis_GJB2.Mag2() > o2::dqconstants::defaults::GJMinMagnitude) {
        yaxis_GJB2 = yaxis_GJB2.Unit();
      } else {
        yaxis_GJB2 = ROOT::Math::XYZVectorF(0.f, 1.f, 0.f);
      }
      ROOT::Math::XYZVectorF xaxis_GJB2{(yaxis_GJB2.Cross(zaxis_GJB2)).Unit()};
      if (fgUsedVars[kCosThetaGJB2]) {
        values[kCosThetaGJB2] = zaxis_GJB2.Dot(v_CM);
      }
      if (fgUsedVars[kPhiGJB2]) {
        values[kPhiGJB2] = RecoDecay::constrainAngle(std::atan2(yaxis_GJB2.Dot(v_CM), xaxis_GJB2.Dot(v_CM)));
      }
      if (fgUsedVars[kPhiTildeGJB2]) {
        if (fgUsedVars[kCosThetaGJB2] && fgUsedVars[kPhiGJB2]) {
          if (values[kCosThetaGJB2] > 0) {
            values[kPhiTildeGJB2] = RecoDecay::constrainAngle(values[kPhiGJB2] - o2::constants::math::PIQuarter); // phi_tilde = phi - pi/4
          } else {
            values[kPhiTildeGJB2] = RecoDecay::constrainAngle(values[kPhiGJB2] - 3. * o2::constants::math::PIQuarter); // phi_tilde = phi - 3pi/4
          }
        } else {
          values[kPhiTildeGJB2] = o2::dqconstants::InvalidValueF;
        }
      }
    }

    if (usePP) {
      ROOT::Math::XYZVector zaxis_PP = ROOT::Math::XYZVector(v12.Py(), -v12.Px(), 0.f);
      ROOT::Math::XYZVector yaxis_PP{(v12.Vect()).Unit()};
      ROOT::Math::XYZVector xaxis_PP{(yaxis_PP.Cross(zaxis_PP)).Unit()};
      if (fgUsedVars[kCosThetaPP]) {
        values[kCosThetaPP] = zaxis_PP.Dot(v_CM) / std::sqrt(zaxis_PP.Mag2());
      }
      if (fgUsedVars[kPhiPP]) {
        values[kPhiPP] = RecoDecay::constrainAngle(std::atan2(yaxis_PP.Dot(v_CM), xaxis_PP.Dot(v_CM)));
      }
      if (fgUsedVars[kPhiTildePP]) {
        if (fgUsedVars[kCosThetaPP] && fgUsedVars[kPhiPP]) {
          if (values[kCosThetaPP] > 0) {
            values[kPhiTildePP] = RecoDecay::constrainAngle(values[kPhiPP] - o2::constants::math::PIQuarter); // phi_tilde = phi - pi/4
          } else {
            values[kPhiTildePP] = RecoDecay::constrainAngle(values[kPhiPP] - 3. * o2::constants::math::PIQuarter); // phi_tilde = phi - 3pi/4
          }
        } else {
          values[kPhiTildePP] = o2::dqconstants::InvalidValueF;
        }
      }
    }

    if (useRM) {
      double randomCostheta = gRandom->Uniform(-1., 1.);
      double randomPhi = gRandom->Uniform(0., o2::constants::math::TwoPI);
      ROOT::Math::XYZVectorF zaxis_RM(randomCostheta, std::sqrt(1 - randomCostheta * randomCostheta) * std::cos(randomPhi), std::sqrt(1 - randomCostheta * randomCostheta) * std::sin(randomPhi));
      if (fgUsedVars[kCosThetaRM]) {
        values[kCosThetaRM] = zaxis_RM.Dot(v_CM);
      }
    }
  }

  if constexpr ((fillMap & ReducedEventQvector) > 0 || (fillMap & CollisionQvect) > 0) {
    // TODO: provide different computations for vn
    // Compute the scalar product UQ for two muon from different event using Q-vector from A, for second and third harmonic
    float Psi2A1 = getEventPlane(2, values[kQ2X0A1], values[kQ2Y0A1]);
    float Psi2A2 = getEventPlane(2, values[kQ2X0A2], values[kQ2Y0A2]);
    float Psi2B1 = getEventPlane(2, values[kQ2X0B1], values[kQ2Y0B1]);
    float Psi2B2 = getEventPlane(2, values[kQ2X0B2], values[kQ2Y0B2]);
    float Psi2C1 = getEventPlane(2, values[kQ2X0C1], values[kQ2Y0C1]);
    float Psi2C2 = getEventPlane(2, values[kQ2X0C2], values[kQ2Y0C2]);
    values[kCos2DeltaPhi] = std::cos(2 * (v12.Phi() - Psi2A1)); // WARNING: using the first event EP
    values[kCos2DeltaPhiEv1] = std::cos(2 * (v1.Phi() - Psi2A1));
    values[kCos2DeltaPhiEv2] = std::cos(2 * (v2.Phi() - Psi2A2));
    values[kU2Q2] = values[kQ2X0A1] * std::cos(2 * v12.Phi()) + values[kQ2Y0A1] * std::sin(2 * v12.Phi()); // WARNING: using the first event EP
    values[kU2Q2Ev1] = values[kQ2X0A1] * std::cos(2 * v1.Phi()) + values[kQ2Y0A1] * std::sin(2 * v1.Phi());
    values[kU2Q2Ev2] = values[kQ2X0A2] * std::cos(2 * v2.Phi()) + values[kQ2Y0A2] * std::sin(2 * v2.Phi());

    values[kCos2DeltaPhiMu1] = std::cos(2 * (v1.Phi() - v12.Phi()));
    values[kCos2DeltaPhiMu2] = std::cos(2 * (v2.Phi() - v12.Phi()));

    values[kV2SP1] = values[kU2Q2Ev1] / values[kTwoR2SP1];
    values[kV2SP2] = values[kU2Q2Ev2] / values[kTwoR2SP2];
    values[kV2EP1] = values[kCos2DeltaPhiEv1] / values[kTwoR2EP1];
    values[kV2EP2] = values[kCos2DeltaPhiEv2] / values[kTwoR2EP2];

    float V2ME_SP = values[kV2SP1] * values[kCos2DeltaPhiMu1] + values[kV2SP2] * values[kCos2DeltaPhiMu2];
    float V2ME_EP = values[kV2EP1] * values[kCos2DeltaPhiMu1] + values[kV2EP2] * values[kCos2DeltaPhiMu2];
    values[kV2ME_SP] = std::isnan(V2ME_SP) || std::isinf(V2ME_SP) ? 0. : V2ME_SP;
    values[kWV2ME_SP] = std::isnan(V2ME_SP) || std::isinf(V2ME_SP) ? 0. : 1.0;
    values[kV2ME_EP] = std::isnan(V2ME_EP) || std::isinf(V2ME_EP) ? 0. : V2ME_EP;
    values[kWV2ME_EP] = std::isnan(V2ME_EP) || std::isinf(V2ME_EP) ? 0. : 1.0;

    // Cumulant part
    float V22ME = values[kV22m] * values[kCos2DeltaPhiMu1] + values[kV22p] * values[kCos2DeltaPhiMu2];
    float V24ME = values[kV24m] * values[kCos2DeltaPhiMu1] + values[kV24p] * values[kCos2DeltaPhiMu2];
    values[kV22ME] = (std::isnan(V22ME) || std::isinf(V22ME) || std::isnan(V24ME) || std::isinf(V24ME)) ? 0. : V22ME;
    values[kWV22ME] = (std::isnan(V22ME) || std::isinf(V22ME) || std::isnan(V24ME) || std::isinf(V24ME)) ? 0. : 1.0;
    values[kV24ME] = (std::isnan(V22ME) || std::isinf(V22ME) || std::isnan(V24ME) || std::isinf(V24ME)) ? 0. : V24ME;
    values[kWV24ME] = (std::isnan(V22ME) || std::isinf(V22ME) || std::isnan(V24ME) || std::isinf(V24ME)) ? 0. : 1.0;

    // coherent Jpsi A2
    bool useA2TPC = fgUsedVars[kDeltaPhiME_TPC] || fgUsedVars[kCos2DeltaPhiME_TPC] || fgUsedVars[kA2EPME_TPC];
    bool useA2FT0C = fgUsedVars[kDeltaPhiME_FT0C] || fgUsedVars[kCos2DeltaPhiME_FT0C] || fgUsedVars[kA2EPME_FT0C];
    bool useA2FT0A = fgUsedVars[kDeltaPhiME_FT0A] || fgUsedVars[kCos2DeltaPhiME_FT0A] || fgUsedVars[kA2EPME_FT0A];
    bool useCoherentJpsiA2 = useA2TPC || useA2FT0C || useA2FT0A;
    if (useCoherentJpsiA2) {
      ROOT::Math::Boost boostv12{v12.BoostToCM()};
      ROOT::Math::PtEtaPhiMVector v_daughter = boostv12(t1.sign() > 0 ? v1 : v2);
      float Psi2A = t1.sign() > 0 ? Psi2A1 : Psi2A2;
      float Psi2B = t1.sign() > 0 ? Psi2B1 : Psi2B2;
      float Psi2C = t1.sign() > 0 ? Psi2C1 : Psi2C2;
      float R2EP = t1.sign() > 0 ? values[kTwoR2EP1] : values[kTwoR2EP2];

      // reaction plane
      float phi = RecoDecay::constrainAngle(v_daughter.Phi(), -o2::constants::math::PI);
      values[kDeltaPhiME_TPC] = phi > Psi2A ? phi - Psi2A : Psi2A - phi;
      values[kDeltaPhiME_TPC] = values[kDeltaPhiME_TPC] > o2::constants::math::PI ? o2::constants::math::TwoPI - values[kDeltaPhiME_TPC] : values[kDeltaPhiME_TPC];
      values[kDeltaPhiME_FT0A] = phi > Psi2B ? phi - Psi2B : Psi2B - phi;
      values[kDeltaPhiME_FT0A] = values[kDeltaPhiME_FT0A] > o2::constants::math::PI ? o2::constants::math::TwoPI - values[kDeltaPhiME_FT0A] : values[kDeltaPhiME_FT0A];
      values[kDeltaPhiME_FT0C] = phi > Psi2C ? phi - Psi2C : Psi2C - phi;
      values[kDeltaPhiME_FT0C] = values[kDeltaPhiME_FT0C] > o2::constants::math::PI ? o2::constants::math::TwoPI - values[kDeltaPhiME_FT0C] : values[kDeltaPhiME_FT0C];
      // fold delta phMEi to [0, pi/2]
      values[kDeltaPhiME_TPC] = values[kDeltaPhiME_TPC] > o2::constants::math::PIHalf ? o2::constants::math::PI - values[kDeltaPhiME_TPC] : values[kDeltaPhiME_TPC];
      values[kDeltaPhiME_FT0A] = values[kDeltaPhiME_FT0A] > o2::constants::math::PIHalf ? o2::constants::math::PI - values[kDeltaPhiME_FT0A] : values[kDeltaPhiME_FT0A];
      values[kDeltaPhiME_FT0C] = values[kDeltaPhiME_FT0C] > o2::constants::math::PIHalf ? o2::constants::math::PI - values[kDeltaPhiME_FT0C] : values[kDeltaPhiME_FT0C];
      values[kCos2DeltaPhiME_TPC] = std::cos(2. * (phi - Psi2A));
      values[kCos2DeltaPhiME_FT0A] = std::cos(2. * (phi - Psi2B));
      values[kCos2DeltaPhiME_FT0C] = std::cos(2. * (phi - Psi2C));

      float A2_TPC = values[kCos2DeltaPhiME_TPC] / R2EP;
      float A2_FT0A = values[kCos2DeltaPhiME_FT0A] / R2EP;
      float A2_FT0C = values[kCos2DeltaPhiME_FT0C] / R2EP;
      values[kA2EPME_TPC] = std::isnan(A2_TPC) || std::isinf(A2_TPC) ? o2::dqconstants::InvalidValueF : A2_TPC;
      values[kA2EPME_FT0A] = std::isnan(A2_FT0A) || std::isinf(A2_FT0A) ? o2::dqconstants::InvalidValueF : A2_FT0A;
      values[kA2EPME_FT0C] = std::isnan(A2_FT0C) || std::isinf(A2_FT0C) ? o2::dqconstants::InvalidValueF : A2_FT0C;
    }

    if constexpr ((fillMap & ReducedEventQvectorExtra) > 0) {
      std::complex<double> Q21(values[kQ2X0A] * values[kS11A], values[kQ2Y0A] * values[kS11A]);
      std::complex<double> Q42(values[kQ42XA], values[kQ42YA]);
      std::complex<double> Q23(values[kQ23XA], values[kQ23YA]);
      std::complex<double> P2(std::cos(2 * v12.Phi()), std::sin(2 * v12.Phi()));
      values[kM01POIME] = values[kMultDimuonsME] * values[kS11A];
      values[kM0111POIME] = values[kMultDimuonsME] * (values[kS31A] - 3. * values[kS11A] * values[kS12A] + 2. * values[kS13A]);
      values[kCORR2POIME] = (P2 * conj(Q21)).real() / values[kM01POIME];
      values[kCORR4POIME] = (P2 * Q21 * conj(Q21) * conj(Q21) - P2 * Q21 * conj(Q42) - 2. * values[kS12A] * P2 * conj(Q21) + 2. * P2 * conj(Q23)).real() / values[kM0111POIME];
      values[kM01POIoverMpME] = values[kMultDimuonsME] > 0 && !(std::isnan(values[kM01POIME]) || std::isinf(values[kM01POIME]) || std::isnan(values[kCORR2POIME]) || std::isinf(values[kCORR2POIME]) || std::isnan(values[kM0111POIME]) || std::isinf(values[kM0111POIME]) || std::isnan(values[kCORR4POIME]) || std::isinf(values[kCORR4POIME])) ? values[kM01POIME] / values[kMultDimuonsME] : 0;
      values[kM0111POIoverMpME] = values[kMultDimuonsME] > 0 && !(std::isnan(values[kM0111POIME]) || std::isinf(values[kM0111POIME]) || std::isnan(values[kCORR4POIME]) || std::isinf(values[kCORR4POIME]) || std::isnan(values[kM01POIME]) || std::isinf(values[kM01POIME]) || std::isnan(values[kCORR2POIME]) || std::isinf(values[kCORR2POIME])) ? values[kM0111POIME] / values[kMultDimuonsME] : 0;
      values[kM11REFoverMpME] = values[kMultDimuonsME] > 0 && !(std::isnan(values[kM11REF]) || std::isinf(values[kM11REF]) || std::isnan(values[kCORR2REF]) || std::isinf(values[kCORR2REF]) || std::isnan(values[kM1111REF]) || std::isinf(values[kM1111REF]) || std::isnan(values[kCORR4REF]) || std::isinf(values[kCORR4REF])) ? values[kM11REF] / values[kMultDimuonsME] : 0;
      values[kM1111REFoverMpME] = values[kMultDimuonsME] > 0 && !(std::isnan(values[kM1111REF]) || std::isinf(values[kM1111REF]) || std::isnan(values[kCORR4REF]) || std::isinf(values[kCORR4REF]) || std::isnan(values[kM11REF]) || std::isinf(values[kM11REF]) || std::isnan(values[kCORR2REF]) || std::isinf(values[kCORR2REF])) ? values[kM1111REF] / values[kMultDimuonsME] : 0;
      values[kCORR2REFbydimuonsME] = std::isnan(values[kM11REFoverMpME]) || std::isinf(values[kM11REFoverMpME]) || std::isnan(values[kCORR2REF]) || std::isinf(values[kCORR2REF]) || std::isnan(values[kM1111REFoverMpME]) || std::isinf(values[kM1111REFoverMpME]) || std::isnan(values[kCORR4REF]) || std::isinf(values[kCORR4REF]) ? 0 : values[kCORR2REF];
      values[kCORR4REFbydimuonsME] = std::isnan(values[kM1111REFoverMpME]) || std::isinf(values[kM1111REFoverMpME]) || std::isnan(values[kCORR4REF]) || std::isinf(values[kCORR4REF]) || std::isnan(values[kM11REFoverMpME]) || std::isinf(values[kM11REFoverMpME]) || std::isnan(values[kCORR2REF]) || std::isinf(values[kCORR2REF]) ? 0 : values[kCORR4REF];
      values[kCORR2POIME] = std::isnan(values[kCORR2POIME]) || std::isinf(values[kCORR2POIME]) || std::isnan(values[kM01POIME]) || std::isinf(values[kM01POIME]) || std::isnan(values[kCORR4POIME]) || std::isinf(values[kCORR4POIME]) || std::isnan(values[kM0111POIME]) || std::isinf(values[kM0111POIME]) ? 0 : values[kCORR2POIME];
      values[kCORR4POIME] = std::isnan(values[kCORR4POIME]) || std::isinf(values[kCORR4POIME]) || std::isnan(values[kM0111POIME]) || std::isinf(values[kM0111POIME]) || std::isnan(values[kCORR2POIME]) || std::isinf(values[kCORR2POIME]) || std::isnan(values[kM01POIME]) || std::isinf(values[kM01POIME]) ? 0 : values[kCORR4POIME];
    }
  }
  if constexpr (pairType == kDecayToMuMu) {
    if (fgUsedVars[kQuadDCAabsXY]) {
      double dca1X = t1.fwdDcaX();
      double dca1Y = t1.fwdDcaY();
      double dca1XY = std::sqrt(dca1X * dca1X + dca1Y * dca1Y);
      double dca2X = t2.fwdDcaX();
      double dca2Y = t2.fwdDcaY();
      double dca2XY = std::sqrt(dca2X * dca2X + dca2Y * dca2Y);
      values[kQuadDCAabsXY] = std::sqrt((dca1XY * dca1XY + dca2XY * dca2XY) / 2.);
    }
  }
  if (fgUsedVars[kPairPhiv]) {
    values[kPairPhiv] = calculatePhiV<pairType>(t1, t2);
  }
}

template <typename T>
void VarManager::FillPairRotation_ME(T const& t1, T const& t2, int rotation, float* values)
{
  if (!values) {
    values = fgValues;
  }

  float m1 = o2::constants::physics::MassElectron;
  double rotationphi2 = t2.phi;

  if (rotation == o2::dqconstants::defaults::RotationType1) {
    rotationphi2 = t2.phi + o2::constants::math::PI;
  } else if (rotation == o2::dqconstants::defaults::RotationType2) {
    rotationphi2 = 2 * values[kPsi2A] - t2.phi;
  } else if (rotation == o2::dqconstants::defaults::RotationType3) {
    rotationphi2 = 2 * values[kPsi2A] - t2.phi + o2::constants::math::PI;
  }

  rotationphi2 = RecoDecay::constrainAngle(rotationphi2, 0.f);

  ROOT::Math::PtEtaPhiMVector v1(t1.pt, t1.eta, t1.phi, m1);
  ROOT::Math::PtEtaPhiMVector v2(t2.pt, t2.eta, rotationphi2, m1);
  ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;
  values[kMass] = v12.M();
  values[kPt] = v12.Pt();
  values[kEta] = v12.Eta();
  // values[kPhi] = v12.Phi();
  values[kPhi] = RecoDecay::constrainAngle(v12.Phi());
  values[kRap] = -v12.Rapidity();
  double Ptot1 = std::sqrt(v1.Px() * v1.Px() + v1.Py() * v1.Py() + v1.Pz() * v1.Pz());
  double Ptot2 = std::sqrt(v2.Px() * v2.Px() + v2.Py() * v2.Py() + v2.Pz() * v2.Pz());
  values[kDeltaPtotTracks] = Ptot1 - Ptot2;

  values[kPt1] = t1.pt;
  values[kEta1] = t1.eta;
  values[kPhi1] = t1.phi;
  values[kPt2] = t2.pt;
  values[kEta2] = t2.eta;
  values[kPhi2] = rotationphi2;
}

template <typename T>
void VarManager::FillPairMEAcrossTFs(T const& t1, T const& t2, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  float m1 = o2::constants::physics::MassElectron;
  ROOT::Math::PtEtaPhiMVector v1(t1.pt, t1.eta, t1.phi, m1);
  ROOT::Math::PtEtaPhiMVector v2(t2.pt, t2.eta, t2.phi, m1);
  ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;
  values[kMass] = v12.M();
  values[kPt] = v12.Pt();
  values[kEta] = v12.Eta();
  values[kPhi] = RecoDecay::constrainAngle(v12.Phi());
  values[kRap] = -v12.Rapidity();
  values[kPt1] = t1.pt;
  values[kEta1] = t1.eta;
  values[kPhi1] = t1.phi;
  values[kPt2] = t2.pt;
  values[kEta2] = t2.eta;
  values[kPhi2] = t2.phi;
  // Compute the two-track flow for mixed-event across TFs
  if (fgUsedVars[kV2ME_SP]) {
    // Note: here we use the Q-vector from the FT0C. Add more variables if you need it for a different reference detector
    double u2q2_t1 = std::cos(2.0 * (t1.phi - values[kPhi])) * (std::cos(2.0 * t1.phi) * values[kQ2X0C1] + std::sin(2.0 * t1.phi) * values[kQ2Y0C1]);
    double u2q2_t2 = std::cos(2.0 * (t2.phi - values[kPhi])) * (std::cos(2.0 * t2.phi) * values[kQ2X0C2] + std::sin(2.0 * t2.phi) * values[kQ2Y0C2]);
    values[kV2ME_SP] = u2q2_t1 + u2q2_t2;
    values[kWV2ME_SP] = 1.0 + u2q2_t1 * u2q2_t2 * std::cos(2.0 * (t1.phi - t2.phi));
  }
  if (fgUsedVars[kDeltaPhiPair2]) {
    values[kDeltaPhiPair2] = RecoDecay::constrainAngle(v1.Phi() - v2.Phi(), -o2::constants::math::PIHalf);
  }

  if (fgUsedVars[kCosThetaStarRandom] || fgUsedVars[kCosThetaStarFT0C]) {
    ROOT::Math::Boost boostv12{v12.BoostToCM()};
    ROOT::Math::XYZVectorF v_CM{(boostv12(v1).Vect()).Unit()};

    if (fgUsedVars[kCosThetaStarRandom]) {
      // Randomize the event plane angle to check the unpolarized contribution
      ROOT::Math::XYZVector zaxisRandom = ROOT::Math::XYZVector(-std::sin(values[kRandomPsi2]), std::cos(values[kRandomPsi2]), 0).Unit();
      values[kCosThetaStarRandom] = v_CM.Dot(zaxisRandom);
      values[kAbsCosThetaStarRandom] = std::abs(values[kCosThetaStarRandom]);
      values[kCos2ThetaStarRandom] = values[kCosThetaStarRandom] * values[kCosThetaStarRandom];
    }

    if (fgUsedVars[kCosThetaStarFT0C]) {
      // event plane angle from FT0C
      ROOT::Math::XYZVector zaxisFT0C = ROOT::Math::XYZVector(-std::sin(values[kPsi2C]), std::cos(values[kPsi2C]), 0).Unit();
      values[kCosThetaStarFT0C] = v_CM.Dot(zaxisFT0C);
      values[kAbsCosThetaStarFT0C] = std::abs(values[kCosThetaStarFT0C]);
      values[kCos2ThetaStarFT0C] = values[kCosThetaStarFT0C] * values[kCosThetaStarFT0C];
    }
  }
  if (fgUsedVars[kDeltaPhiPairRandom]) {
    values[kDeltaPhiPairRandom] = std::abs(std::remainder(v12.Phi() - values[kRandomPsi2], o2::constants::math::PI));
  }
  if (fgUsedVars[kDeltaPhiPairFT0C]) {
    values[kDeltaPhiPairFT0C] = std::abs(std::remainder(v12.Phi() - values[kPsi2C], o2::constants::math::PI));
  }

  bool useA2TPC = fgUsedVars[kDeltaPhi_TPC] || fgUsedVars[kCos2DeltaPhi_TPC] || fgUsedVars[kA2EP_TPC];
  bool useA2FT0C = fgUsedVars[kDeltaPhi_FT0C] || fgUsedVars[kCos2DeltaPhi_FT0C] || fgUsedVars[kA2EP_FT0C];
  bool useA2FT0A = fgUsedVars[kDeltaPhi_FT0A] || fgUsedVars[kCos2DeltaPhi_FT0A] || fgUsedVars[kA2EP_FT0A];
  bool useCoherentJpsiA2 = useA2TPC || useA2FT0C || useA2FT0A;
  if (useCoherentJpsiA2) {
    ROOT::Math::Boost boostv12{v12.BoostToCM()};
    ROOT::Math::PtEtaPhiMVector v_daughter = boostv12(v1);
    float Psi2A = values[kPsi2A];
    float Psi2B = values[kPsi2B];
    float Psi2C = values[kPsi2C];

    // reaction plane
    float phi = RecoDecay::constrainAngle(v_daughter.Phi(), -o2::constants::math::PI);
    values[kPhiDau] = phi;
    values[kDeltaPhi_TPC] = phi > Psi2A ? phi - Psi2A : Psi2A - phi;
    values[kDeltaPhi_TPC] = values[kDeltaPhi_TPC] > o2::constants::math::PI ? o2::constants::math::TwoPI - values[kDeltaPhi_TPC] : values[kDeltaPhi_TPC];
    values[kDeltaPhi_FT0A] = phi > Psi2B ? phi - Psi2B : Psi2B - phi;
    values[kDeltaPhi_FT0A] = values[kDeltaPhi_FT0A] > o2::constants::math::PI ? o2::constants::math::TwoPI - values[kDeltaPhi_FT0A] : values[kDeltaPhi_FT0A];
    values[kDeltaPhi_FT0C] = phi > Psi2C ? phi - Psi2C : Psi2C - phi;
    values[kDeltaPhi_FT0C] = values[kDeltaPhi_FT0C] > o2::constants::math::PI ? o2::constants::math::TwoPI - values[kDeltaPhi_FT0C] : values[kDeltaPhi_FT0C];
    // fold delta phi to [0, pi/2]
    values[kDeltaPhi_TPC] = values[kDeltaPhi_TPC] > o2::constants::math::PIHalf ? o2::constants::math::PI - values[kDeltaPhi_TPC] : values[kDeltaPhi_TPC];
    values[kDeltaPhi_FT0A] = values[kDeltaPhi_FT0A] > o2::constants::math::PIHalf ? o2::constants::math::PI - values[kDeltaPhi_FT0A] : values[kDeltaPhi_FT0A];
    values[kDeltaPhi_FT0C] = values[kDeltaPhi_FT0C] > o2::constants::math::PIHalf ? o2::constants::math::PI - values[kDeltaPhi_FT0C] : values[kDeltaPhi_FT0C];
    values[kCos2DeltaPhi_TPC] = std::cos(2. * (phi - Psi2A));
    values[kCos2DeltaPhi_FT0A] = std::cos(2. * (phi - Psi2B));
    values[kCos2DeltaPhi_FT0C] = std::cos(2. * (phi - Psi2C));

    float A2RP_TPC = values[kCos2DeltaPhi_TPC] / values[kR2EP];
    float A2RP_FT0A = values[kCos2DeltaPhi_FT0A] / values[kR2EP];
    float A2RP_FT0C = values[kCos2DeltaPhi_FT0C] / values[kR2EP];
    values[kA2EP_TPC] = std::isnan(A2RP_TPC) || std::isinf(A2RP_TPC) ? o2::dqconstants::InvalidValueF : A2RP_TPC;
    values[kA2EP_FT0A] = std::isnan(A2RP_FT0A) || std::isinf(A2RP_FT0A) ? o2::dqconstants::InvalidValueF : A2RP_FT0A;
    values[kA2EP_FT0C] = std::isnan(A2RP_FT0C) || std::isinf(A2RP_FT0C) ? o2::dqconstants::InvalidValueF : A2RP_FT0C;
  }
}

template <int pairType, typename T1, typename T2>
void VarManager::FillPairMC(T1 const& t1, T2 const& t2, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  float m1 = o2::constants::physics::MassElectron;
  float m2 = o2::constants::physics::MassElectron;
  if (pairType == kDecayToMuMu) {
    m1 = o2::constants::physics::MassMuon;
    m2 = o2::constants::physics::MassMuon;
  }

  if (pairType == kDecayToPiPi) {
    m1 = o2::constants::physics::MassPionCharged;
    m2 = o2::constants::physics::MassPionCharged;
  }

  if constexpr (pairType == kDecayToPrPi) {
    m1 = o2::constants::physics::MassProton;
    m2 = o2::constants::physics::MassPionCharged;
  }

  if (pairType == kDecayToKPi) {
    m1 = o2::constants::physics::MassKaonCharged;
    m2 = o2::constants::physics::MassPionCharged;
  }

  if (pairType == kElectronMuon) {
    m2 = o2::constants::physics::MassMuon;
  }

  // TODO : implement resolution smearing.
  ROOT::Math::PtEtaPhiMVector v1(t1.pt(), t1.eta(), t1.phi(), m1);
  ROOT::Math::PtEtaPhiMVector v2(t2.pt(), t2.eta(), t2.phi(), m2);
  ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;
  values[kMCMass] = v12.M();
  values[kMCPt] = v12.Pt();
  values[kMCEta] = v12.Eta();
  values[kMCPhi] = v12.Phi();
  values[kMCY] = -v12.Rapidity();
  values[kMCPt1] = t1.pt();
  values[kMCPt2] = t2.pt();
  values[kMCEta1] = t1.eta();
  values[kMCEta2] = t2.eta();
  values[kMCP1] = t1.p();
  values[kMCP2] = t2.p();

  // polarization parameters
  bool useHE = fgUsedVars[kMCCosThetaHE] || fgUsedVars[kMCPhiHE];       // helicity frame
  bool useCS = fgUsedVars[kMCCosThetaCS] || fgUsedVars[kMCPhiCS];       // Collins-Soper frame
  bool useGJB1 = fgUsedVars[kMCCosThetaGJB1] || fgUsedVars[kMCPhiGJB1]; // Gottfried-Jackson frame, beam 1 (+z)
  bool useGJB2 = fgUsedVars[kMCCosThetaGJB2] || fgUsedVars[kMCPhiGJB2]; // Gottfried-Jackson frame, beam 2 (-z)
  bool usePP = fgUsedVars[kMCCosThetaPP];                               // production plane frame
  bool useRM = fgUsedVars[kMCCosThetaRM];                               // Random frame

  if (useHE || useCS || useGJB1 || useGJB2 || usePP || useRM) {
    ROOT::Math::Boost boostv12{v12.BoostToCM()};
    ROOT::Math::XYZVectorF v1_CM{(boostv12(v1).Vect()).Unit()};
    ROOT::Math::XYZVectorF v2_CM{(boostv12(v2).Vect()).Unit()};
    ROOT::Math::XYZVectorF Beam1_CM{(boostv12(fgBeamA).Vect()).Unit()};
    ROOT::Math::XYZVectorF Beam2_CM{(boostv12(fgBeamC).Vect()).Unit()};

    // using positive sign convention for the first track
    ROOT::Math::XYZVectorF v_CM = (t1.pdgCode() > 0 ? v1_CM : v2_CM);

    if (useHE) {
      ROOT::Math::XYZVectorF zaxis_HE{(v12.Vect()).Unit()};
      ROOT::Math::XYZVectorF yaxis_HE{(Beam1_CM.Cross(Beam2_CM)).Unit()};
      ROOT::Math::XYZVectorF xaxis_HE{(yaxis_HE.Cross(zaxis_HE)).Unit()};
      if (fgUsedVars[kMCCosThetaHE]) {
        values[kMCCosThetaHE] = zaxis_HE.Dot(v_CM);
      }
      if (fgUsedVars[kMCPhiHE]) {
        values[kMCPhiHE] = RecoDecay::constrainAngle(std::atan2(yaxis_HE.Dot(v_CM), xaxis_HE.Dot(v_CM)));
      }
      if (fgUsedVars[kMCPhiTildeHE]) {
        if (fgUsedVars[kMCCosThetaHE] && fgUsedVars[kMCPhiHE]) {
          if (values[kMCCosThetaHE] > 0) {
            values[kMCPhiTildeHE] = RecoDecay::constrainAngle(values[kMCPhiHE] - o2::constants::math::PIQuarter); // phi_tilde = phi - pi/4
          } else {
            values[kMCPhiTildeHE] = RecoDecay::constrainAngle(values[kMCPhiHE] - 3. * o2::constants::math::PIQuarter); // phi_tilde = phi - 3pi/4
          }
        } else {
          values[kMCPhiTildeHE] = o2::dqconstants::InvalidValueF; // not computable
        }
      }
    }

    if (useCS) {
      ROOT::Math::XYZVectorF zaxis_CS{(Beam1_CM - Beam2_CM).Unit()};
      ROOT::Math::XYZVectorF yaxis_CS{(Beam1_CM.Cross(Beam2_CM)).Unit()};
      ROOT::Math::XYZVectorF xaxis_CS{(yaxis_CS.Cross(zaxis_CS)).Unit()};
      if (fgUsedVars[kMCCosThetaCS]) {
        values[kMCCosThetaCS] = zaxis_CS.Dot(v_CM);
      }
      if (fgUsedVars[kMCPhiCS]) {
        values[kMCPhiCS] = RecoDecay::constrainAngle(std::atan2(yaxis_CS.Dot(v_CM), xaxis_CS.Dot(v_CM)));
      }
      if (fgUsedVars[kMCPhiTildeCS]) {
        if (fgUsedVars[kMCCosThetaCS] && fgUsedVars[kMCPhiCS]) {
          if (values[kMCCosThetaCS] > 0) {
            values[kMCPhiTildeCS] = RecoDecay::constrainAngle(values[kMCPhiCS] - o2::constants::math::PIQuarter); // phi_tilde = phi - pi/4
          } else {
            values[kMCPhiTildeCS] = RecoDecay::constrainAngle(values[kMCPhiCS] - 3. * o2::constants::math::PIQuarter); // phi_tilde = phi - 3pi/4
          }
        } else {
          values[kMCPhiTildeCS] = o2::dqconstants::InvalidValueF; // not computable
        }
      }
    }

    if (useGJB1) {
      // z-axis: beam direction in the mother rest frame
      ROOT::Math::XYZVectorF zaxis_GJB1{Beam1_CM.Unit()};
      // mother momentum in LAB (defines the production plane)
      ROOT::Math::XYZVectorF motherLab_GJB1{(ROOT::Math::XYZVectorF(v12.Vect())).Unit()};
      // y-axis: normal to the production plane (fallback to (0,1,0) if degenerate)
      ROOT::Math::XYZVectorF yaxis_GJB1{zaxis_GJB1.Cross(motherLab_GJB1)};
      if (yaxis_GJB1.Mag2() > o2::dqconstants::defaults::GJMinMagnitude) {
        yaxis_GJB1 = yaxis_GJB1.Unit();
      } else {
        yaxis_GJB1 = ROOT::Math::XYZVectorF(0.f, 1.f, 0.f);
      }
      ROOT::Math::XYZVectorF xaxis_GJB1{(yaxis_GJB1.Cross(zaxis_GJB1)).Unit()};
      if (fgUsedVars[kMCCosThetaGJB1]) {
        values[kMCCosThetaGJB1] = zaxis_GJB1.Dot(v_CM);
      }
      if (fgUsedVars[kMCPhiGJB1]) {
        values[kMCPhiGJB1] = RecoDecay::constrainAngle(std::atan2(yaxis_GJB1.Dot(v_CM), xaxis_GJB1.Dot(v_CM)));
      }
      if (fgUsedVars[kMCPhiTildeGJB1]) {
        if (fgUsedVars[kMCCosThetaGJB1] && fgUsedVars[kMCPhiGJB1]) {
          if (values[kMCCosThetaGJB1] > 0) {
            values[kMCPhiTildeGJB1] = RecoDecay::constrainAngle(values[kMCPhiGJB1] - o2::constants::math::PIQuarter); // phi_tilde = phi - pi/4
          } else {
            values[kMCPhiTildeGJB1] = RecoDecay::constrainAngle(values[kMCPhiGJB1] - 3. * o2::constants::math::PIQuarter); // phi_tilde = phi - 3pi/4
          }
        } else {
          values[kMCPhiTildeGJB1] = o2::dqconstants::InvalidValueF; // not computable
        }
      }
    }

    if (useGJB2) {
      // z-axis: beam direction in the mother rest frame
      ROOT::Math::XYZVectorF zaxis_GJB2{Beam2_CM.Unit()};
      // mother momentum in LAB (defines the production plane)
      ROOT::Math::XYZVectorF motherLab_GJB2{(ROOT::Math::XYZVectorF(v12.Vect())).Unit()};
      // y-axis: normal to the production plane (fallback to (0,1,0) if degenerate)
      ROOT::Math::XYZVectorF yaxis_GJB2{zaxis_GJB2.Cross(motherLab_GJB2)};
      if (yaxis_GJB2.Mag2() > o2::dqconstants::defaults::GJMinMagnitude) {
        yaxis_GJB2 = yaxis_GJB2.Unit();
      } else {
        yaxis_GJB2 = ROOT::Math::XYZVectorF(0.f, 1.f, 0.f);
      }
      ROOT::Math::XYZVectorF xaxis_GJB2{(yaxis_GJB2.Cross(zaxis_GJB2)).Unit()};
      if (fgUsedVars[kMCCosThetaGJB2]) {
        values[kMCCosThetaGJB2] = zaxis_GJB2.Dot(v_CM);
      }
      if (fgUsedVars[kMCPhiGJB2]) {
        values[kMCPhiGJB2] = RecoDecay::constrainAngle(std::atan2(yaxis_GJB2.Dot(v_CM), xaxis_GJB2.Dot(v_CM)));
      }
      if (fgUsedVars[kMCPhiTildeGJB2]) {
        if (fgUsedVars[kMCCosThetaGJB2] && fgUsedVars[kMCPhiGJB2]) {
          if (values[kMCCosThetaGJB2] > 0) {
            values[kMCPhiTildeGJB2] = RecoDecay::constrainAngle(values[kMCPhiGJB2] - o2::constants::math::PIQuarter); // phi_tilde = phi - pi/4
          } else {
            values[kMCPhiTildeGJB2] = RecoDecay::constrainAngle(values[kMCPhiGJB2] - 3. * o2::constants::math::PIQuarter); // phi_tilde = phi - 3pi/4
          }
        } else {
          values[kMCPhiTildeGJB2] = o2::dqconstants::InvalidValueF; // not computable
        }
      }
    }

    if (usePP) {
      ROOT::Math::XYZVector zaxis_PP = ROOT::Math::XYZVector(v12.Py(), -v12.Px(), 0.f);
      ROOT::Math::XYZVector yaxis_PP{v12.Vect().Unit()};
      ROOT::Math::XYZVector xaxis_PP{(yaxis_PP.Cross(zaxis_PP)).Unit()};
      if (fgUsedVars[kMCCosThetaPP]) {
        values[kMCCosThetaPP] = zaxis_PP.Dot(v_CM);
      }
      if (fgUsedVars[kMCPhiPP]) {
        values[kMCPhiPP] = RecoDecay::constrainAngle(std::atan2(yaxis_PP.Dot(v_CM), xaxis_PP.Dot(v_CM)));
      }
      if (fgUsedVars[kMCPhiTildePP]) {
        if (fgUsedVars[kMCCosThetaPP] && fgUsedVars[kMCPhiPP]) {
          if (values[kMCCosThetaPP] > 0) {
            values[kMCPhiTildePP] = RecoDecay::constrainAngle(values[kMCPhiPP] - o2::constants::math::PIQuarter); // phi_tilde = phi - pi/4
          } else {
            values[kMCPhiTildePP] = RecoDecay::constrainAngle(values[kMCPhiPP] - 3. * o2::constants::math::PIQuarter); // phi_tilde = phi - 3pi/4
          }
        } else {
          values[kMCPhiTildePP] = o2::dqconstants::InvalidValueF; // not computable
        }
      }
    }

    if (useRM) {
      double randomCostheta = gRandom->Uniform(-1., 1.);
      double randomPhi = gRandom->Uniform(0., o2::constants::math::TwoPI);
      ROOT::Math::XYZVectorF zaxis_RM(randomCostheta, std::sqrt(1 - randomCostheta * randomCostheta) * std::cos(randomPhi), std::sqrt(1 - randomCostheta * randomCostheta) * std::sin(randomPhi));
      if (fgUsedVars[kMCCosThetaRM]) {
        values[kMCCosThetaRM] = zaxis_RM.Dot(v_CM);
      }
    }
  }

  if (fgUsedVars[kCosThetaStarRandom] || fgUsedVars[kMCCosThetaStar]) {
    ROOT::Math::Boost boostv12{v12.BoostToCM()};
    ROOT::Math::XYZVectorF v1_CM{(boostv12(v1).Vect()).Unit()};
    ROOT::Math::XYZVectorF v2_CM{(boostv12(v2).Vect()).Unit()};

    // using positive sign convention for the first track
    ROOT::Math::XYZVectorF v_CM = (t1.pdgCode() > 0 ? v1_CM : v2_CM);

    // Randomize the event plane angle to check the unpolarized contribution
    ROOT::Math::XYZVector zaxisRandom = ROOT::Math::XYZVector(-std::sin(values[kRandomPsi2]), std::cos(values[kRandomPsi2]), 0).Unit();
    values[kCosThetaStarRandom] = v_CM.Dot(zaxisRandom);
    values[kAbsCosThetaStarRandom] = std::abs(values[kCosThetaStarRandom]);
    values[kCos2ThetaStarRandom] = values[kCosThetaStarRandom] * values[kCosThetaStarRandom];

    // truth event plane angle
    ROOT::Math::XYZVector zaxisTrue = ROOT::Math::XYZVector(-std::sin(values[kMCEventPlaneAngle]), std::cos(values[kMCEventPlaneAngle]), 0).Unit();
    values[kMCCosThetaStar] = v_CM.Dot(zaxisTrue);
  }
  if (fgUsedVars[kDeltaPhiPairRandom]) {
    values[kDeltaPhiPairRandom] = std::abs(std::remainder(v12.Phi() - values[kRandomPsi2], o2::constants::math::PI));
  }

  if (fgUsedVars[kCos2DeltaPhi_Random] || fgUsedVars[kCos2DeltaPhiPP_Random] || fgUsedVars[kCos2DeltaPhi_MC] || fgUsedVars[kCos2DeltaPhiPP_MC]) {
    ROOT::Math::Boost boostv12{v12.BoostToCM()};
    ROOT::Math::PtEtaPhiMVector v_daughter = boostv12(t1.pdgCode() > 0 ? v1 : v2);

    // reaction plane
    float phi = RecoDecay::constrainAngle(v_daughter.Phi(), -o2::constants::math::PI);
    values[kDeltaPhi_Random] = phi - values[kRandomPsi2];
    values[kDeltaPhi_Random] = values[kDeltaPhi_Random] > o2::constants::math::PI ? o2::constants::math::TwoPI - values[kDeltaPhi_Random] : values[kDeltaPhi_Random];
    values[kDeltaPhi_MC] = phi - values[kMCEventPlaneAngle];
    values[kDeltaPhi_MC] = values[kDeltaPhi_MC] > o2::constants::math::PI ? o2::constants::math::TwoPI - values[kDeltaPhi_MC] : values[kDeltaPhi_MC];
    // fold delta phi into [-pi/2, pi/2]
    values[kDeltaPhi_Random] = values[kDeltaPhi_Random] > o2::constants::math::PIHalf ? o2::constants::math::PI - values[kDeltaPhi_Random] : values[kDeltaPhi_Random];
    values[kDeltaPhi_MC] = values[kDeltaPhi_MC] > o2::constants::math::PIHalf ? o2::constants::math::PI - values[kDeltaPhi_MC] : values[kDeltaPhi_MC];
    values[kCos2DeltaPhi_Random] = std::cos(2. * (phi - values[kRandomPsi2]));
    values[kCos2DeltaPhi_MC] = std::cos(2. * (phi - values[kMCEventPlaneAngle]));
  }
}

template <int candidateType, typename T1, typename T2, typename T3>
void VarManager::FillTripleMC(T1 const& t1, T2 const& t2, T3 const& t3, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  if constexpr (candidateType == kTripleCandidateToEEPhoton) {
    float m1 = o2::constants::physics::MassElectron;
    float m2 = o2::constants::physics::MassElectron;
    float m3 = o2::constants::physics::MassPhoton;
    float m4 = o2::constants::physics::MassJPsi;
    ROOT::Math::PtEtaPhiMVector v1(t1.pt(), t1.eta(), t1.phi(), m1);
    ROOT::Math::PtEtaPhiMVector v2(t2.pt(), t2.eta(), t2.phi(), m2);
    ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;
    ROOT::Math::PtEtaPhiMVector v3(t3.pt(), t3.eta(), t3.phi(), m3);
    ROOT::Math::PtEtaPhiMVector v123 = v12 + v3;
    values[kPairMass] = v123.M();
    values[kPairPt] = v123.Pt();
    values[kPairEta] = v123.Eta();
    values[kPhi] = v123.Phi();
    values[kPairMassDau] = v12.M();
    values[kMassDau] = m3;
    values[kPairPtDau] = v12.Pt();
    values[kPt] = t3.pt();
    values[kEta] = t3.eta();
    values[kEta1] = t1.eta();
    values[kEta2] = t2.eta();
    values[kDeltaEta] = v12.Eta();
    values[VarManager::kDeltaMass] = v123.M() - v12.M();
    values[VarManager::kDeltaMass_jpsi] = v123.M() - v12.M() + m4;
    values[kRap] = -v123.Rapidity();
    values[kPt1] = t1.pt();
    values[kPt2] = t2.pt();
  }

  if constexpr (candidateType == kTripleCandidateToKPiPi) {
    float m1 = o2::constants::physics::MassKaonCharged;
    float m2 = o2::constants::physics::MassPionCharged;

    ROOT::Math::PtEtaPhiMVector v1(t1.pt(), t1.eta(), t1.phi(), m1);
    ROOT::Math::PtEtaPhiMVector v2(t2.pt(), t2.eta(), t2.phi(), m2);
    ROOT::Math::PtEtaPhiMVector v3(t3.pt(), t3.eta(), t3.phi(), m2);
    ROOT::Math::PtEtaPhiMVector v123 = v1 + v2 + v3;
    values[kMass] = v123.M();
    values[kPt] = v123.Pt();
    values[kEta] = v123.Eta();
    values[kPhi] = v123.Phi();
    values[kRap] = -v123.Rapidity();
    values[kCharge] = t1.sign() + t2.sign() + t3.sign();
    values[kS12] = (v1 + v2).M2();
    values[kS13] = (v1 + v3).M2();
    values[kS23] = (v2 + v3).M2();
  }
  if constexpr (candidateType == kBtoJpsiEEK) {
    float m1 = o2::constants::physics::MassElectron;
    float m2 = o2::constants::physics::MassElectron;
    float m3 = o2::constants::physics::MassKaonCharged;
    float m4 = o2::constants::physics::MassJPsi;
    ROOT::Math::PtEtaPhiMVector v1(t1.pt(), t1.eta(), t1.phi(), m1);
    ROOT::Math::PtEtaPhiMVector v2(t2.pt(), t2.eta(), t2.phi(), m2);
    ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;
    ROOT::Math::PtEtaPhiMVector v3(t3.pt(), t3.eta(), t3.phi(), m3);
    ROOT::Math::PtEtaPhiMVector v123 = v12 + v3;
    values[kPairMass] = v123.M();
    values[kPairPt] = v123.Pt();
    values[kPairEta] = v123.Eta();
    values[kPhi] = v123.Phi();
    values[kMCY] = -v123.Rapidity();
    values[kPairMassDau] = v12.M();
    values[kPairPtDau] = v12.Pt();
    values[kRap] = -v123.Rapidity();
    values[kMassDau] = m3;
    values[VarManager::kDeltaMass] = v123.M() - v12.M();
    values[VarManager::kDeltaMass_jpsi] = v123.M() - v12.M() + m4;
    values[kPt] = t3.pt();
    values[kEta] = t3.eta();
    values[kEta1] = t1.eta();
    values[kEta2] = t2.eta();
    values[kDeltaEta] = v12.Eta();
    values[kPt1] = t1.pt();
    values[kPt2] = t2.pt();
  }
}

template <int pairType, uint32_t collFillMap, uint32_t fillMap, typename C, typename T>
void VarManager::FillPairVertexing(C const& collision, T const& t1, T const& t2, float* values)
{
  // check at compile time that the event and cov matrix have the cov matrix
  constexpr bool EventHasVtxCov = ((collFillMap & Collision) > 0 || (collFillMap & ReducedEventVtxCov) > 0);
  constexpr bool TrackHasCov = ((fillMap & TrackCov) > 0 || (fillMap & ReducedTrackBarrelCov) > 0);
  constexpr bool MuonHasCov = ((fillMap & MuonCov) > 0 || (fillMap & ReducedMuonCov) > 0);

  if (!values) {
    values = static_cast<float*>(fgValues);
  }
  float m1 = o2::constants::physics::MassElectron;
  float m2 = o2::constants::physics::MassElectron;
  if constexpr (pairType == kDecayToKPi) {
    m1 = o2::constants::physics::MassKaonCharged;
    m2 = o2::constants::physics::MassPionCharged;
  }
  if constexpr (pairType == kDecayToMuMu) {
    m1 = o2::constants::physics::MassMuon;
    m2 = o2::constants::physics::MassMuon;
  }
  ROOT::Math::PtEtaPhiMVector v1(t1.pt(), t1.eta(), t1.phi(), m1);
  ROOT::Math::PtEtaPhiMVector v2(t2.pt(), t2.eta(), t2.phi(), m2);
  ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;

  values[kUsedKF] = static_cast<float>(fgUsedKF);
  if (!fgUsedKF) {
    int procCode = 0;

    // TODO: use trackUtilities functions to initialize the various matrices to avoid code duplication
    // auto pars1 = getTrackParCov(t1);
    // auto pars2 = getTrackParCov(t2);
    // We need to hide the cov data members from the cases when no cov table is provided
    if constexpr ((pairType == kDecayToEE || pairType == kDecayToKPi) && TrackHasCov) {
      std::array<float, o2::dqconstants::defaults::NumTrkCovParsNoX> t1pars = {t1.y(), t1.z(), t1.snp(), t1.tgl(), t1.signed1Pt()};
      std::array<float, o2::dqconstants::defaults::TrkCovEntriesNoX> t1covs = {t1.cYY(), t1.cZY(), t1.cZZ(), t1.cSnpY(), t1.cSnpZ(),
                                                                               t1.cSnpSnp(), t1.cTglY(), t1.cTglZ(), t1.cTglSnp(), t1.cTglTgl(),
                                                                               t1.c1PtY(), t1.c1PtZ(), t1.c1PtSnp(), t1.c1PtTgl(), t1.c1Pt21Pt2()};
      o2::track::TrackParCov pars1{t1.x(), t1.alpha(), t1pars, t1covs};
      std::array<float, o2::dqconstants::defaults::NumTrkCovParsNoX> t2pars = {t2.y(), t2.z(), t2.snp(), t2.tgl(), t2.signed1Pt()};
      std::array<float, o2::dqconstants::defaults::TrkCovEntriesNoX> t2covs = {t2.cYY(), t2.cZY(), t2.cZZ(), t2.cSnpY(), t2.cSnpZ(),
                                                                               t2.cSnpSnp(), t2.cTglY(), t2.cTglZ(), t2.cTglSnp(), t2.cTglTgl(),
                                                                               t2.c1PtY(), t2.c1PtZ(), t2.c1PtSnp(), t2.c1PtTgl(), t2.c1Pt21Pt2()};
      o2::track::TrackParCov pars2{t2.x(), t2.alpha(), t2pars, t2covs};
      procCode = fgFitterTwoProngBarrel.process(pars1, pars2);
    } else if constexpr ((pairType == kDecayToMuMu) && MuonHasCov) {
      // Initialize track parameters for forward
      o2::track::TrackParCovFwd pars1 = FwdToTrackPar(t1, t1);
      o2::track::TrackParCovFwd pars2 = FwdToTrackPar(t2, t2);
      procCode = fgFitterTwoProngFwd.process(pars1, pars2);
    } else {
      return;
    }

    values[kVertexingProcCode] = procCode;
    if (o2::dqconstants::IsProcCodeInvalid(procCode)) {
      // TODO: set the other variables to appropriate values and return
      values[kVertexingChi2PCA] = o2::dqconstants::InvalidValueF;
      values[kVertexingLxy] = o2::dqconstants::InvalidValueF;
      values[kVertexingLxyz] = o2::dqconstants::InvalidValueF;
      values[kVertexingLz] = o2::dqconstants::InvalidValueF;
      values[kVertexingLxyErr] = o2::dqconstants::InvalidValueF;
      values[kVertexingLxyzErr] = o2::dqconstants::InvalidValueF;
      values[kVertexingLzErr] = o2::dqconstants::InvalidValueF;
      values[kVertexingLxyOverErr] = o2::dqconstants::InvalidValueF;
      values[kVertexingLzOverErr] = o2::dqconstants::InvalidValueF;
      values[kVertexingLxyzOverErr] = o2::dqconstants::InvalidValueF;

      values[kVertexingTauxy] = o2::dqconstants::InvalidValueF;
      values[kVertexingTauz] = o2::dqconstants::InvalidValueF;
      values[kVertexingTauxyErr] = o2::dqconstants::InvalidValueF;
      values[kVertexingTauzErr] = o2::dqconstants::InvalidValueF;
      values[kVertexingPz] = o2::dqconstants::InvalidValueF;
      values[kVertexingSV] = o2::dqconstants::InvalidValueF;
      return;
    }

    Vec3D secondaryVertex;
    o2::dataformats::VertexBase primaryVertexNew;

    if constexpr (EventHasVtxCov) {

      std::array<float, o2::dqconstants::defaults::NumTrkCovPars> covMatrixPCA{};
      // get track impact parameters
      // This modifies track momenta!
      // auto primaryVertex = getPrimaryVertex(collision);
      std::array<float, o2::dqconstants::defaults::NumTrkCovPars> covMatrixPV{collision.covXX(), collision.covXY(), collision.covYY(), collision.covXZ(), collision.covYZ(), collision.covZZ()};

      if constexpr ((pairType == kDecayToEE || pairType == kDecayToKPi) && TrackHasCov) {
        secondaryVertex = fgFitterTwoProngBarrel.getPCACandidate();
        // printf("secVtx (first) %f %f  %f \n",secondaryVertex[0],secondaryVertex[1],secondaryVertex[2]);
        covMatrixPCA = fgFitterTwoProngBarrel.calcPCACovMatrixFlat();
        values[kVertexingChi2PCA] = fgFitterTwoProngBarrel.getChi2AtPCACandidate();
        v1 = {fgFitterTwoProngBarrel.getTrack(0).getPt(), fgFitterTwoProngBarrel.getTrack(0).getEta(), fgFitterTwoProngBarrel.getTrack(0).getPhi(), m1};
        v2 = {fgFitterTwoProngBarrel.getTrack(1).getPt(), fgFitterTwoProngBarrel.getTrack(1).getEta(), fgFitterTwoProngBarrel.getTrack(1).getPhi(), m2};
        v12 = v1 + v2;
        if (fgPVrecalKF) {
          primaryVertexNew = RecalculatePrimaryVertex(t1, t2, collision);
        }

      } else if constexpr (pairType == kDecayToMuMu && MuonHasCov) {
        // Get pca candidate from forward DCA fitter
        secondaryVertex = fgFitterTwoProngFwd.getPCACandidate();
        covMatrixPCA = fgFitterTwoProngFwd.calcPCACovMatrixFlat();
        values[kVertexingChi2PCA] = fgFitterTwoProngFwd.getChi2AtPCACandidate();
        v1 = {fgFitterTwoProngFwd.getTrack(0).getPt(), fgFitterTwoProngFwd.getTrack(0).getEta(), fgFitterTwoProngFwd.getTrack(0).getPhi(), m1};
        v2 = {fgFitterTwoProngFwd.getTrack(1).getPt(), fgFitterTwoProngFwd.getTrack(1).getEta(), fgFitterTwoProngFwd.getTrack(1).getPhi(), m2};
        v12 = v1 + v2;
      }
      const double dx = secondaryVertex[0] - collision.posX();
      const double dy = secondaryVertex[1] - collision.posY();
      const double dz = secondaryVertex[2] - collision.posZ();
      double phi = std::atan2(dy, dx);
      double theta = std::atan2(dz, std::sqrt(dx * dx + dy * dy));

      values[kVertexingLxyzErr] = std::sqrt(getRotatedCovMatrixXX(covMatrixPV, phi, theta) + getRotatedCovMatrixXX(covMatrixPCA, phi, theta));
      values[kVertexingLxyErr] = std::sqrt(getRotatedCovMatrixXX(covMatrixPV, phi, 0.) + getRotatedCovMatrixXX(covMatrixPCA, phi, 0.));
      values[kVertexingLzErr] = std::sqrt(getRotatedCovMatrixXX(covMatrixPV, 0, theta) + getRotatedCovMatrixXX(covMatrixPCA, 0, theta));

      values[kVertexingLxy] = dx * dx + dy * dy;
      values[kVertexingLz] = dz * dz;
      values[kVertexingLxyz] = values[kVertexingLxy] + values[kVertexingLz];
      values[kVertexingLxy] = std::sqrt(values[kVertexingLxy]);
      values[kVertexingLz] = std::sqrt(values[kVertexingLz]);
      values[kVertexingLxyz] = std::sqrt(values[kVertexingLxyz]);

      values[kVertexingTauz] = -dz * v12.M() / (std::abs(v12.Pz()) * o2::constants::physics::LightSpeedCm2NS);
      values[kVertexingTauxy] = values[kVertexingLxy] * v12.M() / (v12.Pt() * o2::constants::physics::LightSpeedCm2NS);

      values[kVertexingPz] = std::abs(v12.Pz());
      values[kVertexingSV] = secondaryVertex[2];

      values[kVertexingTauzErr] = values[kVertexingLzErr] * v12.M() / (std::abs(v12.Pz()) * o2::constants::physics::LightSpeedCm2NS);
      values[kVertexingTauxyErr] = values[kVertexingLxyErr] * v12.M() / (v12.Pt() * o2::constants::physics::LightSpeedCm2NS);

      values[kCosPointingAngle] = (dx * v12.Px() + dy * v12.Py() + dz * v12.Pz()) /
                                  (v12.P() * values[VarManager::kVertexingLxyz]);
      values[kVertexingImpactParameter] = values[VarManager::kVertexingLxyz] * std::sqrt(1 - values[VarManager::kCosPointingAngle] * values[VarManager::kCosPointingAngle]);
      // Decay length defined as in Run 2
      values[kVertexingLzProjected] = (dz * v12.Pz()) / std::sqrt(v12.Pz() * v12.Pz());
      values[kVertexingLxyProjected] = (dx * v12.Px()) + (dy * v12.Py());
      values[kVertexingLxyProjected] = values[kVertexingLxyProjected] / std::sqrt((v12.Px() * v12.Px()) + (v12.Py() * v12.Py()));
      values[kVertexingLxyzProjected] = (dx * v12.Px()) + (dy * v12.Py()) + (dz * v12.Pz());
      values[kVertexingLxyzProjected] = values[kVertexingLxyzProjected] / std::sqrt((v12.Px() * v12.Px()) + (v12.Py() * v12.Py()) + (v12.Pz() * v12.Pz()));
      values[kVertexingTauxyProjected] = values[kVertexingLxyProjected] * v12.M() / (v12.Pt());
      values[kVertexingTauxyProjectedPoleJPsiMass] = values[kVertexingLxyProjected] * o2::constants::physics::MassJPsi / (v12.Pt());
      values[kVertexingTauxyProjectedNs] = values[kVertexingTauxyProjected] / o2::constants::physics::LightSpeedCm2NS;
      if (fgPVrecalKF) {
        values[kVertexingLxyProjectedRecalculatePV] = (secondaryVertex[0] - primaryVertexNew.getX()) * v12.Px() + (secondaryVertex[1] - primaryVertexNew.getY()) * v12.Py();
        values[kVertexingLxyProjectedRecalculatePV] = values[kVertexingLxyProjectedRecalculatePV] / v12.Pt();
        values[kVertexingTauxyProjectedPoleJPsiMassRecalculatePV] = values[kVertexingLxyProjectedRecalculatePV] * o2::constants::physics::MassJPsi / (v12.Pt());
      }
      values[kVertexingTauzProjected] = values[kVertexingLzProjected] * v12.M() / std::abs(v12.Pz());
      values[kVertexingTauxyzProjected] = values[kVertexingLxyzProjected] * v12.M() / (v12.P());
    }
  } else if constexpr (((pairType == kDecayToEE || pairType == kDecayToKPi) && TrackHasCov) || ((pairType == kDecayToMuMu) && MuonHasCov)) {
    KFParticle trk0KF;
    KFParticle trk1KF;
    KFParticle KFGeoTwoProng;
    if constexpr (pairType == kDecayToEE) {
      trk0KF = KFParticle(createKFPTrackFromTrack(t1), PDG_t::kPositron * t1.sign());
      trk1KF = KFParticle(createKFPTrackFromTrack(t2), PDG_t::kPositron * t2.sign());
    } else if constexpr (pairType == kDecayToMuMu) {
      trk0KF = KFParticle(createKFPFwdTrackFromFwdTrack(t1), PDG_t::kMuonPlus * t1.sign());
      trk1KF = KFParticle(createKFPFwdTrackFromFwdTrack(t2), PDG_t::kMuonPlus * t2.sign());
    } else if constexpr (pairType == kDecayToKPi) {
      trk0KF = KFParticle(createKFPTrackFromTrack(t1), PDG_t::kKPlus * t1.sign());
      trk1KF = KFParticle(createKFPTrackFromTrack(t2), PDG_t::kPiPlus * t2.sign());
    }
    KFGeoTwoProng.SetConstructMethod(o2::dqconstants::defaults::KFParticleMassConstrainedConstruction);
    KFGeoTwoProng.AddDaughter(trk0KF);
    KFGeoTwoProng.AddDaughter(trk1KF);

    if (fgUsedVars[kKFMass]) {
      float mass = 0., massErr = 0.;
      if (!KFGeoTwoProng.GetMass(mass, massErr)) {
        values[kKFMass] = mass;
      } else {
        values[kKFMass] = o2::dqconstants::InvalidValueF;
        ;
      }
    }

    if constexpr (EventHasVtxCov) {
      KFPVertex kfpVertex = createKFPVertexFromCollision(collision);
      values[kKFNContributorsPV] = kfpVertex.GetNContributors();
      KFParticle KFPV(kfpVertex);
      double dxPair2PV = KFGeoTwoProng.GetX() - KFPV.GetX();
      double dyPair2PV = KFGeoTwoProng.GetY() - KFPV.GetY();
      double dzPair2PV = KFGeoTwoProng.GetZ() - KFPV.GetZ();
      if (fgUsedVars[kVertexingLxy] || fgUsedVars[kVertexingLz] || fgUsedVars[kVertexingLxyz] || fgUsedVars[kVertexingLxyErr] || fgUsedVars[kVertexingLzErr] || fgUsedVars[kVertexingTauxy] || fgUsedVars[kVertexingLxyOverErr] || fgUsedVars[kVertexingLzOverErr] || fgUsedVars[kVertexingLxyzOverErr] || fgUsedVars[kCosPointingAngle]) {
        values[kVertexingLxy] = std::sqrt(dxPair2PV * dxPair2PV + dyPair2PV * dyPair2PV);
        values[kVertexingLz] = std::sqrt(dzPair2PV * dzPair2PV);
        values[kVertexingLxyz] = std::sqrt(dxPair2PV * dxPair2PV + dyPair2PV * dyPair2PV + dzPair2PV * dzPair2PV);
        values[kVertexingLxyErr] = (KFPV.GetCovariance(0) + KFGeoTwoProng.GetCovariance(0)) * dxPair2PV * dxPair2PV + (KFPV.GetCovariance(2) + KFGeoTwoProng.GetCovariance(2)) * dyPair2PV * dyPair2PV + 2 * ((KFPV.GetCovariance(1) + KFGeoTwoProng.GetCovariance(1)) * dxPair2PV * dyPair2PV);
        values[kVertexingLzErr] = (KFPV.GetCovariance(5) + KFGeoTwoProng.GetCovariance(5)) * dzPair2PV * dzPair2PV;
        values[kVertexingLxyzErr] = (KFPV.GetCovariance(0) + KFGeoTwoProng.GetCovariance(0)) * dxPair2PV * dxPair2PV + (KFPV.GetCovariance(2) + KFGeoTwoProng.GetCovariance(2)) * dyPair2PV * dyPair2PV + (KFPV.GetCovariance(5) + KFGeoTwoProng.GetCovariance(5)) * dzPair2PV * dzPair2PV + 2 * ((KFPV.GetCovariance(1) + KFGeoTwoProng.GetCovariance(1)) * dxPair2PV * dyPair2PV + (KFPV.GetCovariance(3) + KFGeoTwoProng.GetCovariance(3)) * dxPair2PV * dzPair2PV + (KFPV.GetCovariance(4) + KFGeoTwoProng.GetCovariance(4)) * dyPair2PV * dzPair2PV);
        if (std::fabs(values[kVertexingLxy]) < o2::dqconstants::defaults::VertexingLxyzTolerance) {
          values[kVertexingLxy] = o2::dqconstants::defaults::VertexingLxyzTolerance;
        }
        values[kVertexingLxyErr] = values[kVertexingLxyErr] < 0. ? o2::dqconstants::defaults::InvalidVertexingError : std::sqrt(values[kVertexingLxyErr]) / values[kVertexingLxy];
        if (std::fabs(values[kVertexingLz]) < o2::dqconstants::defaults::VertexingLxyzTolerance) {
          values[kVertexingLz] = o2::dqconstants::defaults::VertexingLxyzTolerance;
        }
        values[kVertexingLzErr] = values[kVertexingLzErr] < 0. ? o2::dqconstants::defaults::InvalidVertexingError : std::sqrt(values[kVertexingLzErr]) / values[kVertexingLz];
        if (std::fabs(values[kVertexingLxyz]) < o2::dqconstants::defaults::VertexingLxyzTolerance) {
          values[kVertexingLxyz] = o2::dqconstants::defaults::VertexingLxyzTolerance;
        }
        values[kVertexingLxyzErr] = values[kVertexingLxyzErr] < 0. ? o2::dqconstants::defaults::InvalidVertexingError : std::sqrt(values[kVertexingLxyzErr]) / values[kVertexingLxyz];
        values[kVertexingTauxy] = KFGeoTwoProng.GetPseudoProperDecayTime(KFPV, KFGeoTwoProng.GetMass()) / (o2::constants::physics::LightSpeedCm2NS);
        values[kVertexingTauz] = -1 * dzPair2PV * KFGeoTwoProng.GetMass() / (std::abs(KFGeoTwoProng.GetPz()) * o2::constants::physics::LightSpeedCm2NS);
        values[kVertexingPz] = std::abs(KFGeoTwoProng.GetPz());
        values[kVertexingSV] = KFGeoTwoProng.GetZ();
        values[kVertexingTauxyErr] = values[kVertexingLxyErr] * KFGeoTwoProng.GetMass() / (KFGeoTwoProng.GetPt() * o2::constants::physics::LightSpeedCm2NS);
        values[kVertexingTauzErr] = values[kVertexingLzErr] * KFGeoTwoProng.GetMass() / (std::abs(KFGeoTwoProng.GetPz()) * o2::constants::physics::LightSpeedCm2NS);
        values[kCosPointingAngle] = (std::sqrt(dxPair2PV * dxPair2PV) * v12.Px() +
                                     std::sqrt(dyPair2PV * dyPair2PV) * v12.Py() +
                                     std::sqrt(dzPair2PV * dzPair2PV) * v12.Pz()) /
                                    (v12.P() * values[VarManager::kVertexingLxyz]);
        values[kVertexingImpactParameter] = values[VarManager::kVertexingLxyz] * std::sqrt(1 - values[VarManager::kCosPointingAngle] * values[VarManager::kCosPointingAngle]);
      }
      // As defined in Run 2 (projected onto momentum)
      if (fgUsedVars[kVertexingLxyProjected] || fgUsedVars[kVertexingLxyzProjected] || fgUsedVars[kVertexingLzProjected]) {
        values[kVertexingLzProjected] = (dzPair2PV * KFGeoTwoProng.GetPz()) / std::sqrt(KFGeoTwoProng.GetPz() * KFGeoTwoProng.GetPz());
        values[kVertexingLxyProjected] = (dxPair2PV * KFGeoTwoProng.GetPx()) + (dyPair2PV * KFGeoTwoProng.GetPy());
        values[kVertexingLxyProjected] = values[kVertexingLxyProjected] / std::sqrt((KFGeoTwoProng.GetPx() * KFGeoTwoProng.GetPx()) + (KFGeoTwoProng.GetPy() * KFGeoTwoProng.GetPy()));
        values[kVertexingLxyzProjected] = (dxPair2PV * KFGeoTwoProng.GetPx()) + (dyPair2PV * KFGeoTwoProng.GetPy()) + (dzPair2PV * KFGeoTwoProng.GetPz());
        values[kVertexingLxyzProjected] = values[kVertexingLxyzProjected] / std::sqrt((KFGeoTwoProng.GetPx() * KFGeoTwoProng.GetPx()) + (KFGeoTwoProng.GetPy() * KFGeoTwoProng.GetPy()) + (KFGeoTwoProng.GetPz() * KFGeoTwoProng.GetPz()));
        values[kVertexingTauxyProjected] = values[kVertexingLxyProjected] * KFGeoTwoProng.GetMass() / (KFGeoTwoProng.GetPt());
        values[kVertexingTauxyProjectedPoleJPsiMass] = values[kVertexingLxyProjected] * o2::constants::physics::MassJPsi / (KFGeoTwoProng.GetPt());
        values[kVertexingTauxyProjectedNs] = values[kVertexingTauxyProjected] / o2::constants::physics::LightSpeedCm2NS;
        values[kVertexingTauzProjected] = values[kVertexingLzProjected] * KFGeoTwoProng.GetMass() / std::abs(KFGeoTwoProng.GetPz());
      }

      if (fgUsedVars[kVertexingLxyOverErr] || fgUsedVars[kVertexingLzOverErr] || fgUsedVars[kVertexingLxyzOverErr]) {
        values[kVertexingLxyOverErr] = values[kVertexingLxy] / values[kVertexingLxyErr];
        values[kVertexingLzOverErr] = values[kVertexingLz] / values[kVertexingLzErr];
        values[kVertexingLxyzOverErr] = values[kVertexingLxyz] / values[kVertexingLxyzErr];
      }

      if (fgUsedVars[kKFChi2OverNDFGeo]) {
        values[kKFChi2OverNDFGeo] = KFGeoTwoProng.GetChi2() / KFGeoTwoProng.GetNDF();
      }
      if (fgUsedVars[kKFCosPA]) {
        values[kKFCosPA] = calculateCosPA(KFGeoTwoProng, KFPV);
      }

      // in principle, they should be in FillTrack
      if (fgUsedVars[kKFTrack0DCAxyz] || fgUsedVars[kKFTrack1DCAxyz]) {
        values[kKFTrack0DCAxyz] = trk0KF.GetDistanceFromVertex(KFPV);
        values[kKFTrack1DCAxyz] = trk1KF.GetDistanceFromVertex(KFPV);
      }
      if (fgUsedVars[kKFTrack0DCAxy] || fgUsedVars[kKFTrack1DCAxy]) {
        values[kKFTrack0DCAxy] = trk0KF.GetDistanceFromVertexXY(KFPV);
        values[kKFTrack1DCAxy] = trk1KF.GetDistanceFromVertexXY(KFPV);
      }
      if (fgUsedVars[kKFDCAxyzBetweenProngs]) {
        values[kKFDCAxyzBetweenProngs] = trk0KF.GetDistanceFromParticle(trk1KF);
      }
      if (fgUsedVars[kKFDCAxyBetweenProngs]) {
        values[kKFDCAxyBetweenProngs] = trk0KF.GetDistanceFromParticleXY(trk1KF);
      }

      if (fgUsedVars[kKFTracksDCAxyzMax]) {
        values[kKFTracksDCAxyzMax] = values[kKFTrack0DCAxyz] > values[kKFTrack1DCAxyz] ? values[kKFTrack0DCAxyz] : values[kKFTrack1DCAxyz];
      }
      if (fgUsedVars[kKFTracksDCAxyMax]) {
        values[kKFTracksDCAxyMax] = std::abs(values[kKFTrack0DCAxy]) > std::abs(values[kKFTrack1DCAxy]) ? values[kKFTrack0DCAxy] : values[kKFTrack1DCAxy];
      }
      if (fgUsedVars[kKFTrack0DeviationFromPV] || fgUsedVars[kKFTrack1DeviationFromPV]) {
        values[kKFTrack0DeviationFromPV] = trk0KF.GetDeviationFromVertex(KFPV);
        values[kKFTrack1DeviationFromPV] = trk1KF.GetDeviationFromVertex(KFPV);
      }
      if (fgUsedVars[kKFTrack0DeviationxyFromPV] || fgUsedVars[kKFTrack1DeviationxyFromPV]) {
        values[kKFTrack0DeviationxyFromPV] = trk0KF.GetDeviationFromVertexXY(KFPV);
        values[kKFTrack1DeviationxyFromPV] = trk1KF.GetDeviationFromVertexXY(KFPV);
      }
      if (fgUsedVars[kKFJpsiDCAxyz]) {
        values[kKFJpsiDCAxyz] = KFGeoTwoProng.GetDistanceFromVertex(KFPV);
      }
      if (fgUsedVars[kKFJpsiDCAxy]) {
        values[kKFJpsiDCAxy] = KFGeoTwoProng.GetDistanceFromVertexXY(KFPV);
      }
      if (fgUsedVars[kKFPairDeviationFromPV] || fgUsedVars[kKFPairDeviationxyFromPV]) {
        values[kKFPairDeviationFromPV] = KFGeoTwoProng.GetDeviationFromVertex(KFPV);
        values[kKFPairDeviationxyFromPV] = KFGeoTwoProng.GetDeviationFromVertexXY(KFPV);
      }
      if (fgUsedVars[kKFChi2OverNDFGeoTop] || fgUsedVars[kKFMassGeoTop]) {
        KFParticle KFGeoTopTwoProngBarrel = KFGeoTwoProng;
        KFGeoTopTwoProngBarrel.SetProductionVertex(KFPV);
        values[kKFChi2OverNDFGeoTop] = KFGeoTopTwoProngBarrel.GetChi2() / KFGeoTopTwoProngBarrel.GetNDF();
        float mass = 0., massErr = 0.;
        if (!KFGeoTopTwoProngBarrel.GetMass(mass, massErr)) {
          values[kKFMassGeoTop] = mass;
        } else {
          values[kKFMassGeoTop] = o2::dqconstants::InvalidValueF;
          ;
        }
      }

      float sv[3] = {KFGeoTwoProng.GetX(), KFGeoTwoProng.GetY(), KFGeoTwoProng.GetZ()};
      KFParticle trk0AtSV = trk0KF;
      KFParticle trk1AtSV = trk1KF;
      trk0AtSV.TransportToPoint(sv);
      trk1AtSV.TransportToPoint(sv);

      v1 = {trk0AtSV.GetPt(), trk0AtSV.GetEta(), trk0AtSV.GetPhi(), m1};
      v2 = {trk1AtSV.GetPt(), trk1AtSV.GetEta(), trk1AtSV.GetPhi(), m2};
      v12 = v1 + v2;
    }
  }
  values[kMass] = v12.M();
  values[kPt] = v12.Pt();
  values[kEta] = v12.Eta();
  values[kPhi] = RecoDecay::constrainAngle(v12.Phi());
  values[kPt1] = v1.Pt();
  values[kEta1] = v1.Eta();
  values[kPhi1] = v1.Phi();
  values[kPt2] = v2.Pt();
  values[kEta2] = v2.Eta();
  values[kPhi2] = v2.Phi();
}

template <int pairType, uint32_t collFillMap, uint32_t fillMap, typename C, typename T>
void VarManager::FillPairVertexingRecomputePV(C const& /*collision*/, T const& t1, T const& t2, const o2::dataformats::VertexBase& pvRefitted, float* values)
{
  // recompute decay lenght variables using updated primary vertex

  // check at compile time that the event and cov matrix have the cov matrix
  constexpr bool EventHasVtxCov = ((collFillMap & Collision) > 0 || (collFillMap & ReducedEventVtxCov) > 0);
  constexpr bool TrackHasCov = ((fillMap & TrackCov) > 0 || (fillMap & ReducedTrackBarrelCov) > 0);
  constexpr bool MuonHasCov = ((fillMap & MuonCov) > 0 || (fillMap & ReducedMuonCov) > 0);

  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  float m1 = o2::constants::physics::MassElectron;
  float m2 = o2::constants::physics::MassElectron;
  if constexpr (pairType == kDecayToKPi) {
    m1 = o2::constants::physics::MassKaonCharged;
    m2 = o2::constants::physics::MassPionCharged;
  }
  if constexpr (pairType == kDecayToMuMu && MuonHasCov) {
    m1 = o2::constants::physics::MassMuon;
    m2 = o2::constants::physics::MassMuon;
  }
  ROOT::Math::PtEtaPhiMVector v1(t1.pt(), t1.eta(), t1.phi(), m1);
  ROOT::Math::PtEtaPhiMVector v2(t2.pt(), t2.eta(), t2.phi(), m2);
  ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;

  if (fgFitterTwoProngBarrel.getNCandidates() == 0) {
    return;
  }
  Vec3D secondaryVertex;

  if (!fgUsedKF) { // to be updated when seconday vertex is computed with KF
    if constexpr (EventHasVtxCov) {

      if constexpr ((pairType == kDecayToEE || pairType == kDecayToKPi) && TrackHasCov) {
        // Get pca candidate from forward DCA fitter
        // no need to re-compute secondary vertex (done already in FillPairVertexing)
        secondaryVertex = fgFitterTwoProngBarrel.getPCACandidate();
        auto trackParVar0 = fgFitterTwoProngBarrel.getTrack(0);
        auto trackParVar1 = fgFitterTwoProngBarrel.getTrack(1);
        v1 = {trackParVar0.getPt(), trackParVar0.getEta(), trackParVar0.getPhi(), m1};
        v2 = {trackParVar1.getPt(), trackParVar1.getEta(), trackParVar1.getPhi(), m2};
        v12 = v1 + v2;

      } else if constexpr (pairType == kDecayToMuMu && MuonHasCov) {
        // Get pca candidate from forward DCA fitter
        // no need to re-compute secondary vertex (done already in FillPairVertexing)
        secondaryVertex = fgFitterTwoProngFwd.getPCACandidate();
        auto trackParVar0 = fgFitterTwoProngFwd.getTrack(0);
        auto trackParVar1 = fgFitterTwoProngFwd.getTrack(1);
        v1 = {trackParVar0.getPt(), trackParVar0.getEta(), trackParVar0.getPhi(), m1};
        v2 = {trackParVar1.getPt(), trackParVar1.getEta(), trackParVar1.getPhi(), m2};
        v12 = v1 + v2;
      }

      values[kVertexingLxyProjectedRecalculatePV] = (secondaryVertex[0] - pvRefitted.getX()) * v12.Px() + (secondaryVertex[1] - pvRefitted.getY()) * v12.Py();
      values[kVertexingLxyProjectedRecalculatePV] = values[kVertexingLxyProjectedRecalculatePV] / v12.Pt();
      values[kVertexingTauxyProjectedPoleJPsiMassRecalculatePV] = values[kVertexingLxyProjectedRecalculatePV] * o2::constants::physics::MassJPsi / (v12.Pt());
    }
  }
}

template <uint32_t collFillMap, uint32_t fillMap, typename C, typename T>
void VarManager::FillTripletVertexing(C const& collision, T const& t1, T const& t2, T const& t3, VarManager::PairCandidateType tripletType, float* values)
{
  // TODO: Vertexing error variables
  constexpr bool EventHasVtxCov = ((collFillMap & Collision) > 0 || (collFillMap & ReducedEventVtxCov) > 0);
  bool TrackHasCov = ((fillMap & ReducedTrackBarrelCov) > 0);

  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  float m1 = o2::constants::physics::MassKaonCharged;
  float m2 = o2::constants::physics::MassPionCharged;
  float m3 = o2::constants::physics::MassPionCharged;

  if (tripletType == kTripleCandidateToPKPi) {
    m1 = o2::constants::physics::MassProton;
    m2 = o2::constants::physics::MassKaonCharged;
    m3 = o2::constants::physics::MassPionCharged;
  }
  ROOT::Math::PtEtaPhiMVector v1(t1.pt(), t1.eta(), t1.phi(), m1);
  ROOT::Math::PtEtaPhiMVector v2(t2.pt(), t2.eta(), t2.phi(), m2);
  ROOT::Math::PtEtaPhiMVector v3(t3.pt(), t3.eta(), t3.phi(), m3);
  ROOT::Math::PtEtaPhiMVector v123 = v1 + v2 + v3;

  values[kUsedKF] = static_cast<float>(fgUsedKF);
  if (!fgUsedKF) {
    int procCode = 0;

    if (TrackHasCov) {
      std::array<float, o2::dqconstants::defaults::NumTrkCovParsNoX> t1pars = {t1.y(), t1.z(), t1.snp(), t1.tgl(), t1.signed1Pt()};
      std::array<float, o2::dqconstants::defaults::TrkCovEntriesNoX> t1covs = {t1.cYY(), t1.cZY(), t1.cZZ(), t1.cSnpY(), t1.cSnpZ(),
                                                                               t1.cSnpSnp(), t1.cTglY(), t1.cTglZ(), t1.cTglSnp(), t1.cTglTgl(),
                                                                               t1.c1PtY(), t1.c1PtZ(), t1.c1PtSnp(), t1.c1PtTgl(), t1.c1Pt21Pt2()};
      o2::track::TrackParCov pars1{t1.x(), t1.alpha(), t1pars, t1covs};
      std::array<float, o2::dqconstants::defaults::NumTrkCovParsNoX> t2pars = {t2.y(), t2.z(), t2.snp(), t2.tgl(), t2.signed1Pt()};
      std::array<float, o2::dqconstants::defaults::TrkCovEntriesNoX> t2covs = {t2.cYY(), t2.cZY(), t2.cZZ(), t2.cSnpY(), t2.cSnpZ(),
                                                                               t2.cSnpSnp(), t2.cTglY(), t2.cTglZ(), t2.cTglSnp(), t2.cTglTgl(),
                                                                               t2.c1PtY(), t2.c1PtZ(), t2.c1PtSnp(), t2.c1PtTgl(), t2.c1Pt21Pt2()};
      o2::track::TrackParCov pars2{t2.x(), t2.alpha(), t2pars, t2covs};
      std::array<float, o2::dqconstants::defaults::NumTrkCovParsNoX> t3pars = {t3.y(), t3.z(), t3.snp(), t3.tgl(), t3.signed1Pt()};
      std::array<float, o2::dqconstants::defaults::TrkCovEntriesNoX> t3covs = {t3.cYY(), t3.cZY(), t3.cZZ(), t3.cSnpY(), t3.cSnpZ(),
                                                                               t3.cSnpSnp(), t3.cTglY(), t3.cTglZ(), t3.cTglSnp(), t3.cTglTgl(),
                                                                               t3.c1PtY(), t3.c1PtZ(), t3.c1PtSnp(), t3.c1PtTgl(), t3.c1Pt21Pt2()};
      o2::track::TrackParCov pars3{t3.x(), t3.alpha(), t3pars, t3covs};
      procCode = VarManager::fgFitterThreeProngBarrel.process(pars1, pars2, pars3);
    } else {
      return;
    }

    values[VarManager::kVertexingProcCode] = procCode;
    if (o2::dqconstants::IsProcCodeInvalid(procCode)) {
      // TODO: set the other variables to appropriate values and return
      values[kVertexingChi2PCA] = o2::dqconstants::InvalidValueF;
      values[kVertexingLxy] = o2::dqconstants::InvalidValueF;
      values[kVertexingLxyz] = o2::dqconstants::InvalidValueF;
      values[kVertexingLz] = o2::dqconstants::InvalidValueF;
      values[kVertexingLxyErr] = o2::dqconstants::InvalidValueF;
      values[kVertexingLxyzErr] = o2::dqconstants::InvalidValueF;
      values[kVertexingLzErr] = o2::dqconstants::InvalidValueF;

      values[kVertexingTauxy] = o2::dqconstants::InvalidValueF;
      values[kVertexingTauz] = o2::dqconstants::InvalidValueF;
      values[kVertexingTauxyErr] = o2::dqconstants::InvalidValueF;
      values[kVertexingTauzErr] = o2::dqconstants::InvalidValueF;

      values[kVertexingLzProjected] = o2::dqconstants::InvalidValueF;
      values[kVertexingLxyProjected] = o2::dqconstants::InvalidValueF;
      values[kVertexingLxyzProjected] = o2::dqconstants::InvalidValueF;
      values[kVertexingTauzProjected] = o2::dqconstants::InvalidValueF;
      values[kVertexingTauxyProjected] = o2::dqconstants::InvalidValueF;
      values[kVertexingTauxyzProjected] = o2::dqconstants::InvalidValueF;

      return;
    }

    Vec3D secondaryVertex;

    if constexpr (EventHasVtxCov) {
      secondaryVertex = fgFitterThreeProngBarrel.getPCACandidate();

      std::array<float, o2::dqconstants::defaults::NumTrkCovPars> covMatrixPCA = fgFitterThreeProngBarrel.calcPCACovMatrixFlat();

      o2::math_utils::Point3D<float> vtxXYZ(collision.posX(), collision.posY(), collision.posZ());
      std::array<float, o2::dqconstants::defaults::NumTrkCovPars> vtxCov{collision.covXX(), collision.covXY(), collision.covYY(), collision.covXZ(), collision.covYZ(), collision.covZZ()};
      o2::dataformats::VertexBase primaryVertex = {vtxXYZ, vtxCov};
      auto covMatrixPV = primaryVertex.getCov();

      if (fgUsedVars[kVertexingChi2PCA]) {
        auto chi2PCA = fgFitterThreeProngBarrel.getChi2AtPCACandidate();
        values[VarManager::kVertexingChi2PCA] = chi2PCA;
      }

      double phi = std::atan2(secondaryVertex[1] - collision.posY(), secondaryVertex[0] - collision.posX());
      double theta = std::atan2(secondaryVertex[2] - collision.posZ(),
                                std::sqrt((secondaryVertex[0] - collision.posX()) * (secondaryVertex[0] - collision.posX()) +
                                          (secondaryVertex[1] - collision.posY()) * (secondaryVertex[1] - collision.posY())));

      values[kVertexingLxy] = (collision.posX() - secondaryVertex[0]) * (collision.posX() - secondaryVertex[0]) +
                              (collision.posY() - secondaryVertex[1]) * (collision.posY() - secondaryVertex[1]);
      values[kVertexingLz] = (collision.posZ() - secondaryVertex[2]) * (collision.posZ() - secondaryVertex[2]);
      values[kVertexingLxyz] = values[kVertexingLxy] + values[kVertexingLz];
      values[kVertexingLxy] = std::sqrt(values[kVertexingLxy]);
      values[kVertexingLz] = std::sqrt(values[kVertexingLz]);
      values[kVertexingLxyz] = std::sqrt(values[kVertexingLxyz]);

      values[kVertexingLxyzErr] = std::sqrt(getRotatedCovMatrixXX(covMatrixPV, phi, theta) + getRotatedCovMatrixXX(covMatrixPCA, phi, theta));
      values[kVertexingLxyErr] = std::sqrt(getRotatedCovMatrixXX(covMatrixPV, phi, 0.) + getRotatedCovMatrixXX(covMatrixPCA, phi, 0.));
      values[kVertexingLzErr] = std::sqrt(getRotatedCovMatrixXX(covMatrixPV, 0, theta) + getRotatedCovMatrixXX(covMatrixPCA, 0, theta));

      values[kVertexingTauz] = (collision.posZ() - secondaryVertex[2]) * v123.M() / (std::abs(v123.Pz()) * o2::constants::physics::LightSpeedCm2NS);
      values[kVertexingTauxy] = values[kVertexingLxy] * v123.M() / (v123.Pt() * o2::constants::physics::LightSpeedCm2NS);

      values[kVertexingTauzErr] = values[kVertexingLzErr] * v123.M() / (std::abs(v123.Pz()) * o2::constants::physics::LightSpeedCm2NS);
      values[kVertexingTauxyErr] = values[kVertexingLxyErr] * v123.M() / (v123.Pt() * o2::constants::physics::LightSpeedCm2NS);

      values[kCosPointingAngle] = ((secondaryVertex[0] - collision.posX()) * v123.Px() +
                                   (secondaryVertex[1] - collision.posY()) * v123.Py() +
                                   (secondaryVertex[2] - collision.posZ()) * v123.Pz()) /
                                  (v123.P() * values[VarManager::kVertexingLxyz]);
      // run 2 definitions: Decay length projected onto the momentum vector of the candidate
      values[kVertexingLzProjected] = (secondaryVertex[2] - collision.posZ()) * v123.Pz();
      values[kVertexingLzProjected] = values[kVertexingLzProjected] / std::sqrt(v123.Pz() * v123.Pz());
      values[kVertexingLxyProjected] = ((secondaryVertex[0] - collision.posX()) * v123.Px()) + ((secondaryVertex[1] - collision.posY()) * v123.Py());
      values[kVertexingLxyProjected] = values[kVertexingLxyProjected] / std::sqrt((v123.Px() * v123.Px()) + (v123.Py() * v123.Py()));
      values[kVertexingLxyzProjected] = ((secondaryVertex[0] - collision.posX()) * v123.Px()) + ((secondaryVertex[1] - collision.posY()) * v123.Py()) + ((secondaryVertex[2] - collision.posZ()) * v123.Pz());
      values[kVertexingLxyzProjected] = values[kVertexingLxyzProjected] / std::sqrt((v123.Px() * v123.Px()) + (v123.Py() * v123.Py()) + (v123.Pz() * v123.Pz()));

      values[kVertexingTauzProjected] = values[kVertexingLzProjected] * v123.M() / std::abs(v123.Pz());
      values[kVertexingTauxyProjected] = values[kVertexingLxyProjected] * v123.M() / (v123.Pt());
      values[kVertexingTauxyzProjected] = values[kVertexingLxyzProjected] * v123.M() / (v123.P());
    }
  } else {
    KFParticle trk0KF;
    KFParticle trk1KF;
    KFParticle trk2KF;
    KFParticle KFGeoThreeProng;
    if ((tripletType == kTripleCandidateToKPiPi) && TrackHasCov) {
      KFPTrack kfpTrack0 = createKFPTrackFromTrack(t1);
      trk0KF = KFParticle(kfpTrack0, PDG_t::kKPlus * t1.sign());
      KFPTrack kfpTrack1 = createKFPTrackFromTrack(t2);
      trk1KF = KFParticle(kfpTrack1, PDG_t::kPiPlus * t2.sign());
      KFPTrack kfpTrack2 = createKFPTrackFromTrack(t3);
      trk2KF = KFParticle(kfpTrack2, PDG_t::kPiPlus * t3.sign());

      KFGeoThreeProng.SetConstructMethod(o2::dqconstants::defaults::KFParticleLegacyConstructionMethod);
      KFGeoThreeProng.AddDaughter(trk0KF);
      KFGeoThreeProng.AddDaughter(trk1KF);
      KFGeoThreeProng.AddDaughter(trk2KF);

    } else if ((tripletType == kTripleCandidateToPKPi) && TrackHasCov) {
      KFPTrack kfpTrack0 = createKFPTrackFromTrack(t1);
      trk0KF = KFParticle(kfpTrack0, PDG_t::kProton * t1.sign());
      KFPTrack kfpTrack1 = createKFPTrackFromTrack(t2);
      trk1KF = KFParticle(kfpTrack1, PDG_t::kKPlus * t2.sign());
      KFPTrack kfpTrack2 = createKFPTrackFromTrack(t3);
      trk2KF = KFParticle(kfpTrack2, PDG_t::kPiPlus * t3.sign());

      KFGeoThreeProng.SetConstructMethod(o2::dqconstants::defaults::KFParticleLegacyConstructionMethod);
      KFGeoThreeProng.AddDaughter(trk0KF);
      KFGeoThreeProng.AddDaughter(trk1KF);
      KFGeoThreeProng.AddDaughter(trk2KF);
    }
    if (fgUsedVars[kKFMass]) {
      float mass = 0., massErr = 0.;
      if (!KFGeoThreeProng.GetMass(mass, massErr)) {
        values[kKFMass] = mass;
      } else {
        values[kKFMass] = o2::dqconstants::InvalidValueF;
        ;
      }
    }

    if constexpr (EventHasVtxCov) {
      KFPVertex kfpVertex = createKFPVertexFromCollision(collision);
      values[kKFNContributorsPV] = kfpVertex.GetNContributors();
      KFParticle KFPV(kfpVertex);
      double dxTriplet2PV = KFGeoThreeProng.GetX() - KFPV.GetX();
      double dyTriplet2PV = KFGeoThreeProng.GetY() - KFPV.GetY();
      double dzTriplet2PV = KFGeoThreeProng.GetZ() - KFPV.GetZ();

      values[kVertexingLxy] = std::sqrt(dxTriplet2PV * dxTriplet2PV + dyTriplet2PV * dyTriplet2PV);
      values[kVertexingLz] = std::sqrt(dzTriplet2PV * dzTriplet2PV);
      values[kVertexingLxyz] = std::sqrt(dxTriplet2PV * dxTriplet2PV + dyTriplet2PV * dyTriplet2PV + dzTriplet2PV * dzTriplet2PV);

      values[kVertexingLxyErr] = (KFPV.GetCovariance(0) + KFGeoThreeProng.GetCovariance(0)) * dxTriplet2PV * dxTriplet2PV + (KFPV.GetCovariance(2) + KFGeoThreeProng.GetCovariance(2)) * dyTriplet2PV * dyTriplet2PV + 2 * ((KFPV.GetCovariance(1) + KFGeoThreeProng.GetCovariance(1)) * dxTriplet2PV * dyTriplet2PV);
      values[kVertexingLzErr] = (KFPV.GetCovariance(5) + KFGeoThreeProng.GetCovariance(5)) * dzTriplet2PV * dzTriplet2PV;
      values[kVertexingLxyzErr] = (KFPV.GetCovariance(0) + KFGeoThreeProng.GetCovariance(0)) * dxTriplet2PV * dxTriplet2PV + (KFPV.GetCovariance(2) + KFGeoThreeProng.GetCovariance(2)) * dyTriplet2PV * dyTriplet2PV + (KFPV.GetCovariance(5) + KFGeoThreeProng.GetCovariance(5)) * dzTriplet2PV * dzTriplet2PV + 2 * ((KFPV.GetCovariance(1) + KFGeoThreeProng.GetCovariance(1)) * dxTriplet2PV * dyTriplet2PV + (KFPV.GetCovariance(3) + KFGeoThreeProng.GetCovariance(3)) * dxTriplet2PV * dzTriplet2PV + (KFPV.GetCovariance(4) + KFGeoThreeProng.GetCovariance(4)) * dyTriplet2PV * dzTriplet2PV);
      if (std::fabs(values[kVertexingLxy]) < o2::dqconstants::defaults::VertexingLxyzTolerance) {
        values[kVertexingLxy] = o2::dqconstants::defaults::VertexingLxyzTolerance;
      }
      values[kVertexingLxyErr] = values[kVertexingLxyErr] < 0. ? o2::dqconstants::defaults::InvalidVertexingError : std::sqrt(values[kVertexingLxyErr]) / values[kVertexingLxy];
      if (std::fabs(values[kVertexingLz]) < o2::dqconstants::defaults::VertexingLxyzTolerance) {
        values[kVertexingLz] = o2::dqconstants::defaults::VertexingLxyzTolerance;
      }
      values[kVertexingLzErr] = values[kVertexingLzErr] < 0. ? o2::dqconstants::defaults::InvalidVertexingError : std::sqrt(values[kVertexingLzErr]) / values[kVertexingLz];
      if (std::fabs(values[kVertexingLxyz]) < o2::dqconstants::defaults::VertexingLxyzTolerance) {
        values[kVertexingLxyz] = o2::dqconstants::defaults::VertexingLxyzTolerance;
      }
      values[kVertexingLxyzErr] = values[kVertexingLxyzErr] < 0. ? o2::dqconstants::defaults::InvalidVertexingError : std::sqrt(values[kVertexingLxyzErr]) / values[kVertexingLxyz];

      values[kVertexingTauxy] = KFGeoThreeProng.GetPseudoProperDecayTime(KFPV, KFGeoThreeProng.GetMass()) / (o2::constants::physics::LightSpeedCm2NS);
      values[kVertexingTauz] = -1 * dzTriplet2PV * KFGeoThreeProng.GetMass() / (std::abs(KFGeoThreeProng.GetPz()) * o2::constants::physics::LightSpeedCm2NS);
      values[kVertexingPz] = std::abs(KFGeoThreeProng.GetPz());
      values[kVertexingSV] = KFGeoThreeProng.GetZ();
      values[kVertexingTauxyErr] = values[kVertexingLxyErr] * KFGeoThreeProng.GetMass() / (KFGeoThreeProng.GetPt() * o2::constants::physics::LightSpeedCm2NS);
      values[kVertexingTauzErr] = values[kVertexingLzErr] * KFGeoThreeProng.GetMass() / (std::abs(KFGeoThreeProng.GetPz()) * o2::constants::physics::LightSpeedCm2NS);
      values[kCosPointingAngle] = (std::sqrt(dxTriplet2PV * dxTriplet2PV) * v123.Px() +
                                   std::sqrt(dyTriplet2PV * dyTriplet2PV) * v123.Py() +
                                   std::sqrt(dzTriplet2PV * dzTriplet2PV) * v123.Pz()) /
                                  (v123.P() * values[VarManager::kVertexingLxyz]);

      values[kVertexingLzProjected] = (dzTriplet2PV * KFGeoThreeProng.GetPz()) / std::sqrt(KFGeoThreeProng.GetPz() * KFGeoThreeProng.GetPz());
      values[kVertexingLxyProjected] = (dxTriplet2PV * KFGeoThreeProng.GetPx()) + (dyTriplet2PV * KFGeoThreeProng.GetPy());
      values[kVertexingLxyProjected] = values[kVertexingLxyProjected] / std::sqrt((KFGeoThreeProng.GetPx() * KFGeoThreeProng.GetPx()) + (KFGeoThreeProng.GetPy() * KFGeoThreeProng.GetPy()));
      values[kVertexingLxyzProjected] = (dxTriplet2PV * KFGeoThreeProng.GetPx()) + (dyTriplet2PV * KFGeoThreeProng.GetPy()) + (dzTriplet2PV * KFGeoThreeProng.GetPz());
      values[kVertexingLxyzProjected] = values[kVertexingLxyzProjected] / std::sqrt((KFGeoThreeProng.GetPx() * KFGeoThreeProng.GetPx()) + (KFGeoThreeProng.GetPy() * KFGeoThreeProng.GetPy()) + (KFGeoThreeProng.GetPz() * KFGeoThreeProng.GetPz()));
      values[kVertexingTauxyProjected] = values[kVertexingLxyProjected] * KFGeoThreeProng.GetMass() / (KFGeoThreeProng.GetPt());
      values[kVertexingTauxyProjectedNs] = values[kVertexingTauxyProjected] / o2::constants::physics::LightSpeedCm2NS;
      values[kVertexingTauzProjected] = values[kVertexingLzProjected] * KFGeoThreeProng.GetMass() / std::abs(KFGeoThreeProng.GetPz());
    }
  }
}

template <int candidateType, uint32_t collFillMap, uint32_t fillMap, typename C, typename T1>
void VarManager::FillDileptonTrackVertexing(C const& collision, T1 const& lepton1, T1 const& lepton2, T1 const& track, float* values)
{

  constexpr bool EventHasVtxCov = ((collFillMap & Collision) > 0 || (collFillMap & ReducedEventVtxCov) > 0);
  constexpr bool TrackHasCov = ((fillMap & TrackCov) > 0 || (fillMap & ReducedTrackBarrelCov) > 0);
  constexpr bool MuonHasCov = ((fillMap & MuonCov) > 0 || (fillMap & ReducedMuonCov) > 0);
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  float mtrack = o2::constants::physics::MassMuon;
  float mlepton1 = o2::constants::physics::MassMuon;
  float mlepton2 = o2::constants::physics::MassMuon;

  int procCode = 0;
  int procCodeJpsi = 0;

  values[kUsedKF] = static_cast<float>(fgUsedKF);
  if (!fgUsedKF) {
    if constexpr ((candidateType == kBcToThreeMuons) && MuonHasCov) {

      o2::track::TrackParCovFwd pars1 = FwdToTrackPar(lepton1, lepton1);
      o2::track::TrackParCovFwd pars2 = FwdToTrackPar(lepton2, lepton2);
      o2::track::TrackParCovFwd pars3 = FwdToTrackPar(track, track);

      procCode = VarManager::fgFitterThreeProngFwd.process(pars1, pars2, pars3);
      procCodeJpsi = VarManager::fgFitterTwoProngFwd.process(pars1, pars2);
    } else if constexpr ((candidateType == kBtoJpsiEEK || candidateType == kDstarToD0KPiPi || candidateType == kDsToKKPi) && TrackHasCov) {
      if constexpr (candidateType == kBtoJpsiEEK) {
        mlepton1 = o2::constants::physics::MassElectron;
        mlepton2 = o2::constants::physics::MassElectron;
        mtrack = o2::constants::physics::MassKaonCharged;
      } else if constexpr (candidateType == kDstarToD0KPiPi) {
        mlepton1 = o2::constants::physics::MassKaonCharged;
        mlepton2 = o2::constants::physics::MassPionCharged;
        mtrack = o2::constants::physics::MassPionCharged;
      } else if constexpr (candidateType == kDsToKKPi) {
        mlepton1 = o2::constants::physics::MassKaonCharged;
        mlepton2 = o2::constants::physics::MassKaonCharged;
        mtrack = o2::constants::physics::MassPionCharged;
      }
      std::array<float, o2::dqconstants::defaults::NumTrkCovParsNoX> lepton1pars = {lepton1.y(), lepton1.z(), lepton1.snp(), lepton1.tgl(), lepton1.signed1Pt()};
      std::array<float, o2::dqconstants::defaults::TrkCovEntriesNoX> lepton1covs = {lepton1.cYY(), lepton1.cZY(), lepton1.cZZ(), lepton1.cSnpY(), lepton1.cSnpZ(),
                                                                                    lepton1.cSnpSnp(), lepton1.cTglY(), lepton1.cTglZ(), lepton1.cTglSnp(), lepton1.cTglTgl(),
                                                                                    lepton1.c1PtY(), lepton1.c1PtZ(), lepton1.c1PtSnp(), lepton1.c1PtTgl(), lepton1.c1Pt21Pt2()};
      o2::track::TrackParCov pars1{lepton1.x(), lepton1.alpha(), lepton1pars, lepton1covs};
      std::array<float, o2::dqconstants::defaults::NumTrkCovParsNoX> lepton2pars = {lepton2.y(), lepton2.z(), lepton2.snp(), lepton2.tgl(), lepton2.signed1Pt()};
      std::array<float, o2::dqconstants::defaults::TrkCovEntriesNoX> lepton2covs = {lepton2.cYY(), lepton2.cZY(), lepton2.cZZ(), lepton2.cSnpY(), lepton2.cSnpZ(),
                                                                                    lepton2.cSnpSnp(), lepton2.cTglY(), lepton2.cTglZ(), lepton2.cTglSnp(), lepton2.cTglTgl(),
                                                                                    lepton2.c1PtY(), lepton2.c1PtZ(), lepton2.c1PtSnp(), lepton2.c1PtTgl(), lepton2.c1Pt21Pt2()};
      o2::track::TrackParCov pars2{lepton2.x(), lepton2.alpha(), lepton2pars, lepton2covs};
      std::array<float, o2::dqconstants::defaults::NumTrkCovParsNoX> lepton3pars = {track.y(), track.z(), track.snp(), track.tgl(), track.signed1Pt()};
      std::array<float, o2::dqconstants::defaults::TrkCovEntriesNoX> lepton3covs = {track.cYY(), track.cZY(), track.cZZ(), track.cSnpY(), track.cSnpZ(),
                                                                                    track.cSnpSnp(), track.cTglY(), track.cTglZ(), track.cTglSnp(), track.cTglTgl(),
                                                                                    track.c1PtY(), track.c1PtZ(), track.c1PtSnp(), track.c1PtTgl(), track.c1Pt21Pt2()};
      o2::track::TrackParCov pars3{track.x(), track.alpha(), lepton3pars, lepton3covs};
      procCode = VarManager::fgFitterThreeProngBarrel.process(pars1, pars2, pars3);
      procCodeJpsi = VarManager::fgFitterTwoProngBarrel.process(pars1, pars2);
    } else {
      return;
    }

    ROOT::Math::PtEtaPhiMVector v1(lepton1.pt(), lepton1.eta(), lepton1.phi(), mlepton1);
    ROOT::Math::PtEtaPhiMVector v2(lepton2.pt(), lepton2.eta(), lepton2.phi(), mlepton2);
    ROOT::Math::PtEtaPhiMVector v3(track.pt(), track.eta(), track.phi(), mtrack);
    ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;
    ROOT::Math::PtEtaPhiMVector vdilepton(v12.pt(), v12.eta(), v12.phi(), v12.M());
    ROOT::Math::PtEtaPhiMVector v123 = vdilepton + v3;
    values[VarManager::kPairMass] = v123.M();
    values[VarManager::kMassDau] = mtrack;
    values[VarManager::kDeltaMass] = v123.M() - v12.M();
    values[VarManager::kPairPt] = v123.Pt();
    values[VarManager::kPairRap] = -v123.Rapidity();
    values[VarManager::kPairEta] = v123.Eta();
    if (fgUsedVars[kPairMassDau] || fgUsedVars[kPairPtDau]) {
      values[VarManager::kPairMassDau] = v12.M();
      values[VarManager::kPairPtDau] = v12.Pt();
    }
    values[VarManager::kPt] = track.pt();
    values[kS12] = (v1 + v2).M2();
    values[kS13] = (v1 + v3).M2();
    values[kS23] = (v2 + v3).M2();

    values[VarManager::kVertexingProcCode] = procCode;
    if (o2::dqconstants::IsProcCodeInvalid(procCode) || o2::dqconstants::IsProcCodeInvalid(procCodeJpsi)) {
      // TODO: set the other variables to appropriate values and return
      values[VarManager::kVertexingChi2PCA] = o2::dqconstants::InvalidValueF;
      values[VarManager::kVertexingLxy] = o2::dqconstants::InvalidValueF;
      values[VarManager::kVertexingLxyz] = o2::dqconstants::InvalidValueF;
      values[VarManager::kVertexingLz] = o2::dqconstants::InvalidValueF;
      values[VarManager::kVertexingLxyErr] = o2::dqconstants::InvalidValueF;
      values[VarManager::kVertexingLxyzErr] = o2::dqconstants::InvalidValueF;
      values[VarManager::kVertexingLzErr] = o2::dqconstants::InvalidValueF;

      values[VarManager::kVertexingTauxy] = o2::dqconstants::InvalidValueF;
      values[VarManager::kVertexingTauz] = o2::dqconstants::InvalidValueF;
      values[VarManager::kVertexingTauxyErr] = o2::dqconstants::InvalidValueF;
      values[VarManager::kVertexingTauzErr] = o2::dqconstants::InvalidValueF;
      values[VarManager::kVertexingPz] = o2::dqconstants::InvalidValueF;
      values[VarManager::kVertexingSV] = o2::dqconstants::InvalidValueF;
      return;
    }

    Vec3D secondaryVertex;

    if constexpr (EventHasVtxCov) {
      std::array<float, o2::dqconstants::defaults::NumTrkCovPars> covMatrixPCA{};
      o2::dataformats::DCA impactParameter0;
      o2::dataformats::DCA impactParameter1;

      o2::math_utils::Point3D<float> vtxXYZ(collision.posX(), collision.posY(), collision.posZ());
      std::array<float, o2::dqconstants::defaults::NumTrkCovPars> vtxCov{collision.covXX(), collision.covXY(), collision.covYY(), collision.covXZ(), collision.covYZ(), collision.covZZ()};
      o2::dataformats::VertexBase primaryVertex = {vtxXYZ, vtxCov};
      auto covMatrixPV = primaryVertex.getCov();

      if constexpr ((candidateType == kBtoJpsiEEK || candidateType == kDstarToD0KPiPi || candidateType == kDsToKKPi) && TrackHasCov) {
        secondaryVertex = fgFitterThreeProngBarrel.getPCACandidate();
        covMatrixPCA = fgFitterThreeProngBarrel.calcPCACovMatrixFlat();
      } else if constexpr (candidateType == kBcToThreeMuons && MuonHasCov) {
        secondaryVertex = fgFitterThreeProngFwd.getPCACandidate();
        covMatrixPCA = fgFitterThreeProngFwd.calcPCACovMatrixFlat();
      }

      if (fgUsedVars[kVertexingChi2PCA]) {
        auto chi2PCA = fgFitterThreeProngBarrel.getChi2AtPCACandidate();
        values[VarManager::kVertexingChi2PCA] = chi2PCA;
      }

      double phi = std::atan2(secondaryVertex[1] - collision.posY(), secondaryVertex[0] - collision.posX());
      double theta = std::atan2(secondaryVertex[2] - collision.posZ(),
                                std::sqrt((secondaryVertex[0] - collision.posX()) * (secondaryVertex[0] - collision.posX()) +
                                          (secondaryVertex[1] - collision.posY()) * (secondaryVertex[1] - collision.posY())));
      if (fgUsedVars[kVertexingLxy] || fgUsedVars[kVertexingLz] || fgUsedVars[kVertexingLxyz]) {

        values[VarManager::kVertexingLxy] = (collision.posX() - secondaryVertex[0]) * (collision.posX() - secondaryVertex[0]) +
                                            (collision.posY() - secondaryVertex[1]) * (collision.posY() - secondaryVertex[1]);
        values[VarManager::kVertexingLz] = (collision.posZ() - secondaryVertex[2]) * (collision.posZ() - secondaryVertex[2]);
        values[VarManager::kVertexingLxyz] = values[VarManager::kVertexingLxy] + values[VarManager::kVertexingLz];
        values[VarManager::kVertexingLxy] = std::sqrt(values[VarManager::kVertexingLxy]);
        values[VarManager::kVertexingLz] = std::sqrt(values[VarManager::kVertexingLz]);
        values[VarManager::kVertexingLxyz] = std::sqrt(values[VarManager::kVertexingLxyz]);
      }

      if (fgUsedVars[kVertexingLxyzErr] || fgUsedVars[kVertexingLxyErr] || fgUsedVars[kVertexingLzErr]) {
        values[kVertexingLxyzErr] = std::sqrt(getRotatedCovMatrixXX(covMatrixPV, phi, theta) + getRotatedCovMatrixXX(covMatrixPCA, phi, theta));
        values[kVertexingLxyErr] = std::sqrt(getRotatedCovMatrixXX(covMatrixPV, phi, 0.) + getRotatedCovMatrixXX(covMatrixPCA, phi, 0.));
        values[kVertexingLzErr] = std::sqrt(getRotatedCovMatrixXX(covMatrixPV, 0, theta) + getRotatedCovMatrixXX(covMatrixPCA, 0, theta));
      }

      values[kVertexingTauz] = (collision.posZ() - secondaryVertex[2]) * v123.M() / (std::abs(v123.Pz()) * o2::constants::physics::LightSpeedCm2NS);
      values[kVertexingTauxy] = values[kVertexingLxy] * v123.M() / (v123.Pt() * o2::constants::physics::LightSpeedCm2NS);

      values[kVertexingPz] = std::abs(v123.Pz());
      values[kVertexingSV] = secondaryVertex[2];

      values[kVertexingTauzErr] = values[kVertexingLzErr] * v123.M() / (std::abs(v123.Pz()) * o2::constants::physics::LightSpeedCm2NS);
      values[kVertexingTauxyErr] = values[kVertexingLxyErr] * v123.M() / (v123.Pt() * o2::constants::physics::LightSpeedCm2NS);

      if (fgUsedVars[kCosPointingAngle] && fgUsedVars[kVertexingLxyz]) {
        values[VarManager::kCosPointingAngle] = ((secondaryVertex[0] - collision.posX()) * v123.Px() +
                                                 (secondaryVertex[1] - collision.posY()) * v123.Py() +
                                                 (secondaryVertex[2] - collision.posZ()) * v123.Pz()) /
                                                (v123.P() * values[VarManager::kVertexingLxyz]);
      }
      // run 2 definitions: Lxy projected onto the momentum vector of the candidate
      if (fgUsedVars[kVertexingLxyProjected] || fgUsedVars[kVertexingLxyzProjected] || fgUsedVars[kVertexingTauxyProjected]) {
        values[kVertexingLzProjected] = (secondaryVertex[2] - collision.posZ()) * v123.Pz();
        values[kVertexingLzProjected] = values[kVertexingLzProjected] / std::sqrt(v123.Pz() * v123.Pz());
        values[kVertexingLxyProjected] = ((secondaryVertex[0] - collision.posX()) * v123.Px()) + ((secondaryVertex[1] - collision.posY()) * v123.Py());
        values[kVertexingLxyProjected] = values[kVertexingLxyProjected] / std::sqrt((v123.Px() * v123.Px()) + (v123.Py() * v123.Py()));
        values[kVertexingLxyzProjected] = ((secondaryVertex[0] - collision.posX()) * v123.Px()) + ((secondaryVertex[1] - collision.posY()) * v123.Py()) + ((secondaryVertex[2] - collision.posZ()) * v123.Pz());
        values[kVertexingLxyzProjected] = values[kVertexingLxyzProjected] / std::sqrt((v123.Px() * v123.Px()) + (v123.Py() * v123.Py()) + (v123.Pz() * v123.Pz()));
        values[kVertexingTauzProjected] = values[kVertexingLzProjected] * v123.M() / std::abs(v123.Pz());
        values[kVertexingTauxyProjected] = values[kVertexingLxyProjected] * v123.M() / v123.Pt();
      }
    }
  } else {
    KFParticle lepton1KF;
    KFParticle lepton2KF;
    KFParticle hadronKF;
    KFParticle KFGeoTwoLeptons;
    KFParticle KFGeoThreeProng;

    if constexpr ((candidateType == kBtoJpsiEEK) && TrackHasCov) {
      KFPTrack kfpTrack0 = createKFPTrackFromTrack(lepton1);
      lepton1KF = KFParticle(kfpTrack0, PDG_t::kPositron * lepton1.sign());
      KFPTrack kfpTrack1 = createKFPTrackFromTrack(lepton2);
      lepton2KF = KFParticle(kfpTrack1, PDG_t::kPositron * lepton2.sign());
      KFPTrack kfpTrack2 = createKFPTrackFromTrack(track);
      hadronKF = KFParticle(kfpTrack2, PDG_t::kKPlus * track.sign()); // kaon mass

      KFGeoTwoLeptons.SetConstructMethod(o2::dqconstants::defaults::KFParticleMassConstrainedConstruction);
      KFGeoTwoLeptons.AddDaughter(lepton1KF);
      KFGeoTwoLeptons.AddDaughter(lepton2KF);

      if (fgUsedVars[kPairMassDau] || fgUsedVars[kPairPtDau]) {
        values[VarManager::kPairMassDau] = KFGeoTwoLeptons.GetMass();
        values[VarManager::kPairPtDau] = KFGeoTwoLeptons.GetPt();
      }

      // Quantities between 3rd prong and candidate
      if (fgUsedVars[kKFDCAxyzBetweenProngs]) {
        values[kKFDCAxyzBetweenProngs] = KFGeoTwoLeptons.GetDistanceFromParticle(hadronKF);
      }

      KFGeoThreeProng.SetConstructMethod(o2::dqconstants::defaults::KFParticleMassConstrainedConstruction);
      KFGeoThreeProng.AddDaughter(KFGeoTwoLeptons);
      KFGeoThreeProng.AddDaughter(hadronKF);

      if (fgUsedVars[kKFMass]) {
        values[kKFMass] = KFGeoThreeProng.GetMass();
      }

      if constexpr (EventHasVtxCov) {
        KFPVertex kfpVertex = createKFPVertexFromCollision(collision);
        KFParticle KFPV(kfpVertex);
        double dxTriplet3PV = KFGeoThreeProng.GetX() - KFPV.GetX();
        double dyTriplet3PV = KFGeoThreeProng.GetY() - KFPV.GetY();
        double dzTriplet3PV = KFGeoThreeProng.GetZ() - KFPV.GetZ();

        if (fgUsedVars[kVertexingLxy] || fgUsedVars[kVertexingLz] || fgUsedVars[kVertexingLxyz] || fgUsedVars[kVertexingLxyErr] || fgUsedVars[kVertexingLzErr] || fgUsedVars[kVertexingTauxy] || fgUsedVars[kVertexingLxyOverErr] || fgUsedVars[kVertexingLzOverErr] || fgUsedVars[kVertexingLxyzOverErr] || fgUsedVars[kCosPointingAngle]) {
          values[kVertexingLxy] = std::sqrt(dxTriplet3PV * dxTriplet3PV + dyTriplet3PV * dyTriplet3PV);
          values[kVertexingLz] = std::sqrt(dzTriplet3PV * dzTriplet3PV);
          values[kVertexingLxyz] = std::sqrt(dxTriplet3PV * dxTriplet3PV + dyTriplet3PV * dyTriplet3PV + dzTriplet3PV * dzTriplet3PV);
          values[kVertexingLxyErr] = (KFPV.GetCovariance(0) + KFGeoThreeProng.GetCovariance(0)) * dxTriplet3PV * dxTriplet3PV + (KFPV.GetCovariance(2) + KFGeoThreeProng.GetCovariance(2)) * dyTriplet3PV * dyTriplet3PV + 2 * ((KFPV.GetCovariance(1) + KFGeoThreeProng.GetCovariance(1)) * dxTriplet3PV * dyTriplet3PV);
          values[kVertexingLzErr] = (KFPV.GetCovariance(5) + KFGeoThreeProng.GetCovariance(5)) * dzTriplet3PV * dzTriplet3PV;
          values[kVertexingLxyzErr] = (KFPV.GetCovariance(0) + KFGeoThreeProng.GetCovariance(0)) * dxTriplet3PV * dxTriplet3PV + (KFPV.GetCovariance(2) + KFGeoThreeProng.GetCovariance(2)) * dyTriplet3PV * dyTriplet3PV + (KFPV.GetCovariance(5) + KFGeoThreeProng.GetCovariance(5)) * dzTriplet3PV * dzTriplet3PV + 2 * ((KFPV.GetCovariance(1) + KFGeoThreeProng.GetCovariance(1)) * dxTriplet3PV * dyTriplet3PV + (KFPV.GetCovariance(3) + KFGeoThreeProng.GetCovariance(3)) * dxTriplet3PV * dzTriplet3PV + (KFPV.GetCovariance(4) + KFGeoThreeProng.GetCovariance(4)) * dyTriplet3PV * dzTriplet3PV);
          if (std::fabs(values[kVertexingLxy]) < o2::dqconstants::defaults::VertexingLxyzTolerance) {
            values[kVertexingLxy] = o2::dqconstants::defaults::VertexingLxyzTolerance;
          }
          values[kVertexingLxyErr] = values[kVertexingLxyErr] < 0. ? o2::dqconstants::defaults::InvalidVertexingError : std::sqrt(values[kVertexingLxyErr]) / values[kVertexingLxy];
          if (std::fabs(values[kVertexingLz]) < o2::dqconstants::defaults::VertexingLxyzTolerance) {
            values[kVertexingLz] = o2::dqconstants::defaults::VertexingLxyzTolerance;
          }
          values[kVertexingLzErr] = values[kVertexingLzErr] < 0. ? o2::dqconstants::defaults::InvalidVertexingError : std::sqrt(values[kVertexingLzErr]) / values[kVertexingLz];
          if (std::fabs(values[kVertexingLxyz]) < o2::dqconstants::defaults::VertexingLxyzTolerance) {
            values[kVertexingLxyz] = o2::dqconstants::defaults::VertexingLxyzTolerance;
          }
          values[kVertexingLxyzErr] = values[kVertexingLxyzErr] < 0. ? o2::dqconstants::defaults::InvalidVertexingError : std::sqrt(values[kVertexingLxyzErr]) / values[kVertexingLxyz];

          if (fgUsedVars[kVertexingTauxy]) {
            values[kVertexingTauxy] = KFGeoThreeProng.GetPseudoProperDecayTime(KFPV, KFGeoThreeProng.GetMass()) / (o2::constants::physics::LightSpeedCm2NS);
          }
          if (fgUsedVars[kVertexingTauxyErr]) {
            values[kVertexingTauxyErr] = values[kVertexingLxyErr] * KFGeoThreeProng.GetMass() / (KFGeoThreeProng.GetPt() * o2::constants::physics::LightSpeedCm2NS);
          }

          if (fgUsedVars[kCosPointingAngle]) {
            values[VarManager::kCosPointingAngle] = (dxTriplet3PV * KFGeoThreeProng.GetPx() +
                                                     dyTriplet3PV * KFGeoThreeProng.GetPy() +
                                                     dzTriplet3PV * KFGeoThreeProng.GetPz()) /
                                                    (KFGeoThreeProng.GetP() * values[VarManager::kVertexingLxyz]);
          }
        } // end calculate vertex variables

        // As defined in Run 2 (projected onto momentum)
        if (fgUsedVars[kVertexingLxyProjected] || fgUsedVars[kVertexingLxyzProjected] || fgUsedVars[kVertexingLzProjected]) {
          values[kVertexingLzProjected] = (dzTriplet3PV * KFGeoThreeProng.GetPz()) / std::sqrt(KFGeoThreeProng.GetPz() * KFGeoThreeProng.GetPz());
          values[kVertexingLxyProjected] = (dxTriplet3PV * KFGeoThreeProng.GetPx()) + (dyTriplet3PV * KFGeoThreeProng.GetPy());
          values[kVertexingLxyProjected] = values[kVertexingLxyProjected] / std::sqrt((KFGeoThreeProng.GetPx() * KFGeoThreeProng.GetPx()) + (KFGeoThreeProng.GetPy() * KFGeoThreeProng.GetPy()));
          values[kVertexingLxyzProjected] = (dxTriplet3PV * KFGeoThreeProng.GetPx()) + (dyTriplet3PV * KFGeoThreeProng.GetPy()) + (dzTriplet3PV * KFGeoThreeProng.GetPz());
          values[kVertexingLxyzProjected] = values[kVertexingLxyzProjected] / std::sqrt((KFGeoThreeProng.GetPx() * KFGeoThreeProng.GetPx()) + (KFGeoThreeProng.GetPy() * KFGeoThreeProng.GetPy()) + (KFGeoThreeProng.GetPz() * KFGeoThreeProng.GetPz()));
          values[kVertexingTauxyProjected] = (values[kVertexingLxyProjected] * KFGeoThreeProng.GetMass()) / (KFGeoThreeProng.GetPt());
          values[kVertexingTauxyProjectedNs] = values[kVertexingTauxyProjected] / o2::constants::physics::LightSpeedCm2NS;
          values[kVertexingTauzProjected] = (values[kVertexingLzProjected] * KFGeoThreeProng.GetMass()) / std::abs(KFGeoThreeProng.GetPz());
        } // end Run 2 quantities
      } // end EventHasVtxCov
    } // end (candidateType == kBtoJpsiEEK) && TrackHasCov
  } // end KF
}

template <typename C, typename A>
void VarManager::FillQVectorFromGFW(C const& /*collision*/, A const& compA11, A const& compB11, A const& compC11, A const& compA21, A const& compB21, A const& compC21, A const& compA31, A const& compB31, A const& compC31, A const& compA41, A const& compB41, A const& compC41, A const& compA23, A const& compA42, float S10A, float S10B, float S10C, float S11A, float S11B, float S11C, float S12A, float S13A, float S14A, float S21A, float S22A, float S31A, float S41A, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  // Fill Qn vectors from generic flow framework for different eta gap A, B, C (n=1,2,3,4) with proper normalisation
  // Use normalized Q-vectors for SP and EP
  values[kQ1X0A] = compA11.real() / S11A;
  values[kQ1Y0A] = compA11.imag() / S11A;
  values[kQ1X0B] = compB11.real() / S11B;
  values[kQ1Y0B] = compB11.imag() / S11B;
  values[kQ1X0C] = compC11.real() / S11C;
  values[kQ1Y0C] = compC11.imag() / S11C;
  values[kQ2X0A] = compA21.real() / S11A;
  values[kQ2Y0A] = compA21.imag() / S11A;
  values[kQ2X0B] = compB21.real() / S11B;
  values[kQ2Y0B] = compB21.imag() / S11B;
  values[kQ2X0C] = compC21.real() / S11C;
  values[kQ2Y0C] = compC21.imag() / S11C;
  values[kQ3X0A] = compA31.real() / S11A;
  values[kQ3Y0A] = compA31.imag() / S11A;
  values[kQ3X0B] = compB31.real() / S11B;
  values[kQ3Y0B] = compB31.imag() / S11B;
  values[kQ3X0C] = compC31.real() / S11C;
  values[kQ3Y0C] = compC31.imag() / S11C;
  values[kQ4X0A] = compA41.real() / S11A;
  values[kQ4Y0A] = compA41.imag() / S11A;
  values[kQ4X0B] = compB41.real() / S11B;
  values[kQ4Y0B] = compB41.imag() / S11B;
  values[kQ4X0C] = compC41.real() / S11C;
  values[kQ4Y0C] = compC41.imag() / S11C;
  values[kQ42XA] = compA42.real(); // Only being used by cumulants, no need for normalization
  values[kQ42YA] = compA42.imag(); // Only being used by cumulants, no need for normalization
  values[kQ23XA] = compA23.real(); // Only being used by cumulants, no need for normalization
  values[kQ23YA] = compA23.imag(); // Only being used by cumulants, no need for normalization
  values[kS11A] = S11A;
  values[kS12A] = S12A;
  values[kS13A] = S13A;
  values[kS31A] = S31A;

  // Q-vectors components correlation (A, B, C)
  values[kQ2YYAB] = values[kQ2Y0A] * values[kQ2Y0B];
  values[kQ2XXAB] = values[kQ2X0A] * values[kQ2X0B];
  values[kQ2XYAB] = values[kQ2X0A] * values[kQ2Y0B];
  values[kQ2YXAB] = values[kQ2Y0A] * values[kQ2X0B];
  values[kQ2YYAC] = values[kQ2Y0A] * values[kQ2Y0C];
  values[kQ2XXAC] = values[kQ2X0A] * values[kQ2X0C];
  values[kQ2XYAC] = values[kQ2X0A] * values[kQ2Y0C];
  values[kQ2YXAC] = values[kQ2Y0A] * values[kQ2X0C];
  values[kQ2YYBC] = values[kQ2Y0B] * values[kQ2Y0C];
  values[kQ2XXBC] = values[kQ2X0B] * values[kQ2X0C];
  values[kQ2XYBC] = values[kQ2X0B] * values[kQ2Y0C];
  values[kQ2YXBC] = values[kQ2Y0B] * values[kQ2X0C];

  // Fill event multiplicities
  values[kMultA] = S10A;
  values[kMultB] = S10B;
  values[kMultC] = S10C;

  // Fill necessary quantities for cumulant calculations with weighted Q-vectors
  values[kM11REF] = S21A - S12A;
  values[kM1111REF] = S41A - 6. * S12A * S21A + 8. * S13A * S11A + 3. * S22A - 6. * S14A;
  values[kCORR2REF] = (norm(compA21) - S12A) / values[kM11REF];
  values[kCORR4REF] = (std::pow(norm(compA21), 2) + norm(compA42) - 2. * (compA42 * conj(compA21) * conj(compA21)).real() + 8. * (compA23 * conj(compA21)).real() - 4. * S12A * norm(compA21) - 6. * S14A + 2. * S22A) / values[kM1111REF];
  values[kCORR2REF] = std::isnan(values[kM11REF]) || std::isinf(values[kM11REF]) || std::isnan(values[kCORR2REF]) || std::isinf(values[kCORR2REF]) ? 0 : values[kCORR2REF];
  values[kM11REF] = std::isnan(values[kM11REF]) || std::isinf(values[kM11REF]) || std::isnan(values[kCORR2REF]) || std::isinf(values[kCORR2REF]) ? 0 : values[kM11REF];
  values[kCORR4REF] = std::isnan(values[kM1111REF]) || std::isinf(values[kM1111REF]) || std::isnan(values[kCORR4REF]) || std::isinf(values[kCORR4REF]) ? 0 : values[kCORR4REF];
  values[kM1111REF] = std::isnan(values[kM1111REF]) || std::isinf(values[kM1111REF]) || std::isnan(values[kCORR4REF]) || std::isinf(values[kCORR4REF]) ? 0 : values[kM1111REF];
  values[kCORR2CORR4REF] = values[kCORR2REF] * values[kCORR4REF];
  values[kM11M1111REF] = values[kM11REF] * values[kM1111REF];

  // For cumulants: A = Full TPC, B = Negative TPC, C = Positive TPC
  std::complex<double> QA(values[kQ2X0A] * values[kS11A], values[kQ2Y0A] * values[kS11A]);
  std::complex<double> QB(values[kQ2X0B] * S11B, values[kQ2Y0B] * S11B);
  std::complex<double> QC(values[kQ2X0C] * S11C, values[kQ2Y0C] * S11C);
  values[kM11REFetagap] = S11B * S11C;
  values[kCORR2REFetagap] = ((QB * conj(QC)).real()) / values[kM11REFetagap];
  values[kCORR2REFetagap] = std::isnan(values[kM11REFetagap]) || std::isinf(values[kM11REFetagap]) || std::isnan(values[kCORR2REFetagap]) || std::isinf(values[kCORR2REFetagap]) ? 0 : values[kCORR2REFetagap];
  values[kM11REFetagap] = std::isnan(values[kM11REFetagap]) || std::isinf(values[kM11REFetagap]) || std::isnan(values[kCORR2REFetagap]) || std::isinf(values[kCORR2REFetagap]) ? 0 : values[kM11REFetagap];

  // TODO: provide different computations for R
  // Compute the R factor using the 2 sub-events technique for second and third harmonic
  // Compute event planes
  auto Psi2A = getEventPlane(2, values[kQ2X0A], values[kQ2Y0A]);
  auto Psi2B = getEventPlane(2, values[kQ2X0B], values[kQ2Y0B]);
  auto Psi3B = getEventPlane(3, values[kQ3X0B], values[kQ3Y0B]);
  auto Psi2C = getEventPlane(2, values[kQ2X0C], values[kQ2Y0C]);
  auto Psi3C = getEventPlane(3, values[kQ3X0C], values[kQ3Y0C]);
  values[kPsi2A] = Psi2A;
  values[kPsi2B] = Psi2B;
  values[kPsi2C] = Psi2C;

  values[kR2SP_AB] = (values[kQ2X0A] * values[kQ2X0B] + values[kQ2Y0A] * values[kQ2Y0B]);
  values[kR2SP_AC] = (values[kQ2X0A] * values[kQ2X0C] + values[kQ2Y0A] * values[kQ2Y0C]);
  values[kR2SP_BC] = (values[kQ2X0B] * values[kQ2X0C] + values[kQ2Y0B] * values[kQ2Y0C]);
  values[kR3SP] = (values[kQ3X0B] * values[kQ3X0C] + values[kQ3Y0B] * values[kQ3Y0C]);

  values[kR2EP_AB] = std::cos(2 * (Psi2A - Psi2B));
  values[kR2EP_AC] = std::cos(2 * (Psi2A - Psi2C));
  values[kR2EP_BC] = std::cos(2 * (Psi2B - Psi2C));
  values[kR3EP] = std::cos(3 * (Psi3B - Psi3C));
}

template <typename C>
void VarManager::FillQVectorFromCentralFW(C const& collision, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  float xQVecFT0a = collision.qvecFT0ARe();   // already normalised
  float yQVecFT0a = collision.qvecFT0AIm();   // already normalised
  float xQVecFT0c = collision.qvecFT0CRe();   // already normalised
  float yQVecFT0c = collision.qvecFT0CIm();   // already normalised
  float xQVecFT0m = collision.qvecFT0MRe();   // already normalised
  float yQVecFT0m = collision.qvecFT0MIm();   // already normalised
  float xQVecFV0a = collision.qvecFV0ARe();   // already normalised
  float yQVecFV0a = collision.qvecFV0AIm();   // already normalised
  float xQVecBPos = collision.qvecTPCposRe(); // already normalised
  float yQVecBPos = collision.qvecTPCposIm(); // already normalised
  float xQVecBNeg = collision.qvecTPCnegRe(); // already normalised
  float yQVecBNeg = collision.qvecTPCnegIm(); // already normalised

  values[kQ2X0A] = collision.qvecTPCallRe();
  values[kQ2Y0A] = collision.qvecTPCallIm();
  values[kQ2X0APOS] = xQVecBPos;
  values[kQ2Y0APOS] = yQVecBPos;
  values[kQ2X0ANEG] = xQVecBNeg;
  values[kQ2Y0ANEG] = yQVecBNeg;
  values[kQ2X0B] = xQVecFT0a;
  values[kQ2Y0B] = yQVecFT0a;
  values[kQ2X0C] = xQVecFT0c;
  values[kQ2Y0C] = yQVecFT0c;
  values[kMultA] = collision.nTrkTPCpos() + collision.nTrkTPCneg();
  values[kMultAPOS] = collision.nTrkTPCpos();
  values[kMultANEG] = collision.nTrkTPCneg();
  values[kMultB] = collision.sumAmplFT0A(); // Be careful, this is weighted sum of multiplicity
  values[kMultC] = collision.sumAmplFT0C(); // Be careful, this is weighted sum of multiplicity

  // Q-vectors components correlation (A, B, C)
  values[kQ2YYAB] = values[kQ2Y0A] * values[kQ2Y0B];
  values[kQ2XXAB] = values[kQ2X0A] * values[kQ2X0B];
  values[kQ2XYAB] = values[kQ2X0A] * values[kQ2Y0B];
  values[kQ2YXAB] = values[kQ2Y0A] * values[kQ2X0B];
  values[kQ2YYAC] = values[kQ2Y0A] * values[kQ2Y0C];
  values[kQ2XXAC] = values[kQ2X0A] * values[kQ2X0C];
  values[kQ2XYAC] = values[kQ2X0A] * values[kQ2Y0C];
  values[kQ2YXAC] = values[kQ2Y0A] * values[kQ2X0C];
  values[kQ2YYBC] = values[kQ2Y0B] * values[kQ2Y0C];
  values[kQ2XXBC] = values[kQ2X0B] * values[kQ2X0C];
  values[kQ2XYBC] = values[kQ2X0B] * values[kQ2Y0C];
  values[kQ2YXBC] = values[kQ2Y0B] * values[kQ2X0C];

  EventPlaneHelper epHelper;
  float Psi2A = epHelper.GetEventPlane(values[kQ2X0A], values[kQ2Y0A], 2);
  float Psi2APOS = epHelper.GetEventPlane(values[kQ2X0APOS], values[kQ2Y0APOS], 2);
  float Psi2ANEG = epHelper.GetEventPlane(values[kQ2X0ANEG], values[kQ2Y0ANEG], 2);
  float Psi2B = epHelper.GetEventPlane(values[kQ2X0B], values[kQ2Y0B], 2);
  float Psi2C = epHelper.GetEventPlane(values[kQ2X0C], values[kQ2Y0C], 2);

  values[kPsi2A] = Psi2A;
  values[kPsi2APOS] = Psi2APOS;
  values[kPsi2ANEG] = Psi2ANEG;
  values[kPsi2B] = Psi2B;
  values[kPsi2C] = Psi2C;

  values[kR2SP_AB] = (values[kQ2X0A] * values[kQ2X0B] + values[kQ2Y0A] * values[kQ2Y0B]);
  values[kR2SP_AC] = (values[kQ2X0A] * values[kQ2X0C] + values[kQ2Y0A] * values[kQ2Y0C]);
  values[kR2SP_BC] = (values[kQ2X0B] * values[kQ2X0C] + values[kQ2Y0B] * values[kQ2Y0C]);
  values[kR2SP_FT0CTPCPOS] = (xQVecFT0c * xQVecBPos + yQVecFT0c * yQVecBPos);
  values[kR2SP_FT0CTPCNEG] = (xQVecFT0c * xQVecBNeg + yQVecFT0c * yQVecBNeg);
  values[kR2SP_FT0ATPCPOS] = (xQVecFT0a * xQVecBPos + yQVecFT0a * yQVecBPos);
  values[kR2SP_FT0ATPCNEG] = (xQVecFT0a * xQVecBNeg + yQVecFT0a * yQVecBNeg);
  values[kR2SP_FT0MTPCPOS] = (xQVecFT0m * xQVecBPos + yQVecFT0m * yQVecBPos);
  values[kR2SP_FT0MTPCNEG] = (xQVecFT0m * xQVecBNeg + yQVecFT0m * yQVecBNeg);
  values[kR2SP_FV0ATPCPOS] = (xQVecFV0a * xQVecBPos + yQVecFV0a * yQVecBPos);
  values[kR2SP_FV0ATPCNEG] = (xQVecFV0a * xQVecBNeg + yQVecFV0a * yQVecBNeg);

  float epFT0a = epHelper.GetEventPlane(xQVecFT0a, yQVecFT0a, 2);
  float epFT0c = epHelper.GetEventPlane(xQVecFT0c, yQVecFT0c, 2);
  float epFT0m = epHelper.GetEventPlane(xQVecFT0m, yQVecFT0m, 2);
  float epFV0a = epHelper.GetEventPlane(xQVecFV0a, yQVecFV0a, 2);
  float epBPoss = epHelper.GetEventPlane(xQVecBPos, yQVecBPos, 2);
  float epBNegs = epHelper.GetEventPlane(xQVecBNeg, yQVecBNeg, 2);
  float epTPCFull = epHelper.GetEventPlane(values[kQ2X0A], values[kQ2Y0A], 2);

  values[kR2EP_AB] = std::cos(2 * getDeltaPsiInRange(epTPCFull, epFT0a, 2));
  values[kR2EP_AC] = std::cos(2 * getDeltaPsiInRange(epTPCFull, epFT0c, 2));
  values[kR2EP_BC] = std::cos(2 * getDeltaPsiInRange(epFT0a, epFT0c, 2));
  values[kR2EP_FT0CTPCPOS] = std::cos(2 * getDeltaPsiInRange(epFT0c, epBPoss, 2));
  values[kR2EP_FT0CTPCNEG] = std::cos(2 * getDeltaPsiInRange(epFT0c, epBNegs, 2));
  values[kR2EP_FT0ATPCPOS] = std::cos(2 * getDeltaPsiInRange(epFT0a, epBPoss, 2));
  values[kR2EP_FT0ATPCNEG] = std::cos(2 * getDeltaPsiInRange(epFT0a, epBNegs, 2));
  values[kR2EP_FT0MTPCPOS] = std::cos(2 * getDeltaPsiInRange(epFT0m, epBPoss, 2));
  values[kR2EP_FT0MTPCNEG] = std::cos(2 * getDeltaPsiInRange(epFT0m, epBNegs, 2));
  values[kR2EP_FV0ATPCPOS] = std::cos(2 * getDeltaPsiInRange(epFV0a, epBPoss, 2));
  values[kR2EP_FV0ATPCNEG] = std::cos(2 * getDeltaPsiInRange(epFV0a, epBNegs, 2));
}

template <typename C>
void VarManager::FillSpectatorPlane(C const& collision, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  auto zncEnergy = collision.energySectorZNC();
  auto znaEnergy = collision.energySectorZNA();
  for (int i = 0; i < o2::dqconstants::defaults::ZDCNeutronNTowers; i++) { // avoid std::numeric_limits<float>::infinity() in the table
    if (zncEnergy[i] < o2::dqconstants::defaults::InvalidZnEnergy) {
      zncEnergy[i] = o2::dqconstants::InvalidValueF;
    }
    if (znaEnergy[i] < o2::dqconstants::defaults::InvalidZnEnergy) {
      znaEnergy[i] = o2::dqconstants::InvalidValueF;
    }
  }
  float znaCommon = collision.energyCommonZNA() < 0 ? o2::dqconstants::InvalidValueF : collision.energyCommonZNA();
  float zncCommon = collision.energyCommonZNC() < 0 ? o2::dqconstants::InvalidValueF : collision.energyCommonZNC();
  float zpaCommon = collision.energyCommonZPA() < 0 ? o2::dqconstants::InvalidValueF : collision.energyCommonZPA();
  float zpcCommon = collision.energyCommonZPC() < 0 ? o2::dqconstants::InvalidValueF : collision.energyCommonZPC();

  // Store ZNA and ZNC energies for calibrations
  values[kEnergyCommonZNA] = znaCommon;
  values[kEnergyCommonZNC] = zncCommon;
  values[kEnergyCommonZPA] = zpaCommon;
  values[kEnergyCommonZPC] = zpcCommon;
  values[kEnergyZNA1] = znaEnergy[0];
  values[kEnergyZNA2] = znaEnergy[1];
  values[kEnergyZNA3] = znaEnergy[2];
  values[kEnergyZNA4] = znaEnergy[3];
  values[kEnergyZNC1] = zncEnergy[0];
  values[kEnergyZNC2] = zncEnergy[1];
  values[kEnergyZNC3] = zncEnergy[2];
  values[kEnergyZNC4] = zncEnergy[3];
  values[kTimeZNA] = collision.timeZNA();
  values[kTimeZNC] = collision.timeZNC();
  values[kTimeZPA] = collision.timeZPA();
  values[kTimeZPC] = collision.timeZPC();

  // constexpr float beamEne = 5.36 * 0.5;
  constexpr std::array<float, o2::dqconstants::defaults::ZDCNeutronNTowers> X = {-1.75f, 1.75f, -1.75f, 1.75f};
  constexpr std::array<float, o2::dqconstants::defaults::ZDCNeutronNTowers> Y = {-1.75f, -1.75f, 1.75f, 1.75f};
  // constexpr float intcalibZNA[4] = {0.7997028, 0.8453715, 0.7879917, 0.7695486};
  // constexpr float intcalibZNC[4] = {0.7631577, 0.8408003, 0.7083920, 0.7731769};
  // constexpr float alpha = 0.395; // WARNING: Run 2 coorection, to be checked
  constexpr float Alpha = 1.;
  float numXZNC = 0., numYZNC = 0., denZNC = 0.;
  float numXZNA = 0., numYZNA = 0., denZNA = 0.;

  float sumZNA = 0;
  float sumZNC = 0;

  for (int i = 0; i < o2::dqconstants::defaults::ZDCNeutronNTowers; i++) {
    if (zncEnergy[i] > 0.) {
      float wZNC = std::pow(zncEnergy[i], Alpha);
      // sumZNC += intcalibZNC[i] * wZNC;
      sumZNC += wZNC;
      numXZNC -= X[i] * wZNC;
      numYZNC += Y[i] * wZNC;
      denZNC += wZNC;
    }
    if (znaEnergy[i] > 0.) {
      float wZNA = std::pow(znaEnergy[i], Alpha);
      // sumZNA += intcalibZNA[i] * wZNA;
      sumZNA += wZNA;
      numXZNA += X[i] * wZNA;
      numYZNA += Y[i] * wZNA;
      denZNA += wZNA;
    }
  }

  if (denZNC != 0.) {
    // float nSpecnC = zncCommon / beamEne;                  // WARNING: Run 2 correction, to be checked
    // float cZNC = 1.89358 - 0.71262 / (nSpecnC + 0.71789); // WARNING: Run 2 correction, to be checked
    float cZNC = 1.;
    values[kQ1ZNCX] = cZNC * numXZNC / denZNC;
    values[kQ1ZNCY] = cZNC * numYZNC / denZNC;
  } else {
    values[kQ1ZNCX] = values[kQ1ZNCY] = o2::dqconstants::InvalidValueF;
  }

  if (denZNA != 0.) {
    // float nSpecnA = znaCommon / beamEne;                  // WARNING: Run 2 correction, to be checked
    // float cZNA = 1.89358 - 0.71262 / (nSpecnA + 0.71789); // WARNING: Run 2 correction, to be checked
    float cZNA = 1.;
    values[kQ1ZNAX] = cZNA * numXZNA / denZNA;
    values[kQ1ZNAY] = cZNA * numYZNA / denZNA;
  } else {
    values[kQ1ZNAX] = values[kQ1ZNAY] = o2::dqconstants::InvalidValueF;
  }

  if (denZNA != 0. && denZNC != 0.) {
    values[kQ1ZNACXX] = values[kQ1ZNAX] * values[kQ1ZNCX];
    values[kQ1ZNACYY] = values[kQ1ZNAY] * values[kQ1ZNCY];
    values[kQ1ZNACYX] = values[kQ1ZNAY] * values[kQ1ZNCX];
    values[kQ1ZNACXY] = values[kQ1ZNAX] * values[kQ1ZNCY];
  } else {
    values[kQ1ZNACXX] = values[kQ1ZNACYY] = values[kQ1ZNACYX] = values[kQ1ZNACXY] = o2::dqconstants::InvalidValueF;
  }

  if (znaCommon != 0 && sumZNA != 0 && zncCommon != 0 && sumZNC != 0) {
    values[KIntercalibZNA] = znaCommon - sumZNA;
    values[KIntercalibZNC] = zncCommon - sumZNC;
  }
}

template <uint32_t fillMap, int pairType, typename T1, typename T2>
void VarManager::FillPairVn(T1 const& t1, T2 const& t2, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  float m1 = o2::constants::physics::MassElectron;
  float m2 = o2::constants::physics::MassElectron;
  if constexpr (pairType == kDecayToMuMu) {
    m1 = o2::constants::physics::MassMuon;
    m2 = o2::constants::physics::MassMuon;
  }

  if constexpr (pairType == kDecayToPiPi) {
    m1 = o2::constants::physics::MassPionCharged;
    m2 = o2::constants::physics::MassPionCharged;
  }

  if constexpr (pairType == kDecayToPrPi) {
    m1 = o2::constants::physics::MassProton;
    m2 = o2::constants::physics::MassPionCharged;
  }

  if constexpr (pairType == kElectronMuon) {
    m2 = o2::constants::physics::MassMuon;
  }

  // Fill dilepton information
  ROOT::Math::PtEtaPhiMVector v1(t1.pt(), t1.eta(), t1.phi(), m1);
  ROOT::Math::PtEtaPhiMVector v2(t2.pt(), t2.eta(), t2.phi(), m2);
  ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;
  values[kPt1] = t1.pt();
  values[kPt2] = t2.pt();

  // TODO: provide different computations for vn
  // Compute the scalar product UQ using Q-vector from A, for second and third harmonic
  // Dilepton vn could be accessible after dividing this product with the R factor
  values[kU2Q2] = values[kQ2X0A] * std::cos(2 * v12.Phi()) + values[kQ2Y0A] * std::sin(2 * v12.Phi());
  values[kU2Q2POS] = values[kQ2X0APOS] * std::cos(2 * v12.Phi()) + values[kQ2Y0APOS] * std::sin(2 * v12.Phi());
  values[kU2Q2NEG] = values[kQ2X0ANEG] * std::cos(2 * v12.Phi()) + values[kQ2Y0ANEG] * std::sin(2 * v12.Phi());
  values[kU2Q2FT0A] = values[kQ2X0B] * std::cos(2 * v12.Phi()) + values[kQ2Y0B] * std::sin(2 * v12.Phi());
  values[kU2Q2FT0C] = values[kQ2X0C] * std::cos(2 * v12.Phi()) + values[kQ2Y0C] * std::sin(2 * v12.Phi());
  values[kU3Q3] = values[kQ3X0A] * std::cos(3 * v12.Phi()) + values[kQ3Y0A] * std::sin(3 * v12.Phi());
  values[kR2SP_AB] = (values[kQ2X0A] * values[kQ2X0B] + values[kQ2Y0A] * values[kQ2Y0B]);
  values[kR2SP_AC] = (values[kQ2X0A] * values[kQ2X0C] + values[kQ2Y0A] * values[kQ2Y0C]);
  values[kR2SP_BC] = (values[kQ2X0B] * values[kQ2X0C] + values[kQ2Y0B] * values[kQ2Y0C]);
  values[kR3SP] = (values[kQ3X0B] * values[kQ3X0C] + values[kQ3Y0B] * values[kQ3Y0C]);

  float Psi2A = getEventPlane(2, values[kQ2X0A], values[kQ2Y0A]);
  float Psi2APOS = getEventPlane(2, values[kQ2X0APOS], values[kQ2Y0APOS]);
  float Psi2ANEG = getEventPlane(2, values[kQ2X0ANEG], values[kQ2Y0ANEG]);
  float Psi3A = getEventPlane(3, values[kQ3X0A], values[kQ3Y0A]);
  float Psi2B = getEventPlane(2, values[kQ2X0B], values[kQ2Y0B]);
  float Psi3B = getEventPlane(3, values[kQ3X0B], values[kQ3Y0B]);
  float Psi2C = getEventPlane(2, values[kQ2X0C], values[kQ2Y0C]);
  float Psi3C = getEventPlane(3, values[kQ3X0C], values[kQ3Y0C]);
  values[kCos2DeltaPhi] = std::cos(2 * (v12.Phi() - Psi2A));
  values[kCos2DeltaPhiPOS] = std::cos(2 * (v12.Phi() - Psi2APOS));
  values[kCos2DeltaPhiNEG] = std::cos(2 * (v12.Phi() - Psi2ANEG));
  values[kCos3DeltaPhi] = std::cos(3 * (v12.Phi() - Psi3A));
  values[kCos2DeltaPhi_FT0C] = std::cos(2 * (v12.Phi() - Psi2C));
  values[kR2EP_AB] = std::cos(2 * (Psi2A - Psi2B));
  values[kR2EP_AC] = std::cos(2 * (Psi2A - Psi2C));
  values[kR2EP_BC] = std::cos(2 * (Psi2B - Psi2C));
  values[kR3EP] = std::cos(3 * (Psi3B - Psi3C));

  float V2SP = values[kU2Q2] / values[kR2SP];
  float V2EP = values[kCos2DeltaPhi] / values[kR2EP];
  float V2EP_FT0C = values[kCos2DeltaPhi_FT0C] / values[kR2EP];
  values[kV2SP] = std::isnan(V2SP) || std::isinf(V2SP) ? 0. : V2SP;
  values[kWV2SP] = std::isnan(V2SP) || std::isinf(V2SP) ? 0. : 1.0;
  values[kV2EP] = std::isnan(V2EP) || std::isinf(V2EP) ? 0. : V2EP;
  values[kV2EP_FT0C] = std::isnan(V2EP_FT0C) || std::isinf(V2EP_FT0C) ? 0. : V2EP_FT0C;
  values[kWV2EP] = std::isnan(V2EP) || std::isinf(V2EP) ? 0. : 1.0;

  if (std::isnan(VarManager::fgValues[VarManager::kU2Q2])) {
    values[kU2Q2] = o2::dqconstants::InvalidValueF;
    values[kR2SP_AB] = o2::dqconstants::InvalidValueF;
    values[kR2SP_AC] = o2::dqconstants::InvalidValueF;
    values[kR2SP_BC] = o2::dqconstants::InvalidValueF;
  }
  if (std::isnan(VarManager::fgValues[VarManager::kU3Q3])) {
    values[kU3Q3] = o2::dqconstants::InvalidValueF;
    values[kR3SP] = o2::dqconstants::InvalidValueF;
  }
  if (std::isnan(VarManager::fgValues[VarManager::kCos2DeltaPhi])) {
    values[kCos2DeltaPhi] = o2::dqconstants::InvalidValueF;
    values[kR2EP_AB] = o2::dqconstants::InvalidValueF;
    values[kR2EP_AC] = o2::dqconstants::InvalidValueF;
    values[kR2EP_BC] = o2::dqconstants::InvalidValueF;
  }
  if (std::isnan(VarManager::fgValues[VarManager::kCos3DeltaPhi])) {
    values[kCos3DeltaPhi] = o2::dqconstants::InvalidValueF;
    values[kR3EP] = o2::dqconstants::InvalidValueF;
  }

  // global polarization parameters
  bool useGlobalPolarizatiobSpinOne = fgUsedVars[kCosThetaStarTPC] || fgUsedVars[kCosThetaStarFT0A] || fgUsedVars[kCosThetaStarFT0C];
  if (useGlobalPolarizatiobSpinOne) {
    ROOT::Math::Boost boostv12{v12.BoostToCM()};
    ROOT::Math::XYZVectorF v1_CM{(boostv12(v1).Vect()).Unit()};
    ROOT::Math::XYZVectorF v2_CM{(boostv12(v2).Vect()).Unit()};

    // using positive sign convention for the first track
    ROOT::Math::XYZVectorF v_CM = (t1.sign() > 0 ? v1_CM : v2_CM);

    ROOT::Math::XYZVector zaxisTPC = ROOT::Math::XYZVector(-std::sin(Psi2A), std::cos(Psi2A), 0).Unit();
    values[kCosThetaStarTPC] = v_CM.Dot(zaxisTPC);

    ROOT::Math::XYZVector zaxisFT0A = ROOT::Math::XYZVector(-std::sin(Psi2B), std::cos(Psi2B), 0).Unit();
    values[kCosThetaStarFT0A] = v_CM.Dot(zaxisFT0A);

    ROOT::Math::XYZVector zaxisFT0C = ROOT::Math::XYZVector(-std::sin(Psi2C), std::cos(Psi2C), 0).Unit();
    values[kCosThetaStarFT0C] = v_CM.Dot(zaxisFT0C);
    values[kAbsCosThetaStarFT0C] = std::abs(values[kCosThetaStarFT0C]);
    values[kCos2ThetaStarFT0C] = values[kCosThetaStarFT0C] * values[kCosThetaStarFT0C];
  }
  if (fgUsedVars[kDeltaPhiPairFT0C]) {
    values[kDeltaPhiPairFT0C] = std::abs(std::remainder(v12.Phi() - Psi2C, o2::constants::math::PI));
  }

  // Coherent Jpsi A2
  bool useA2TPC = fgUsedVars[kDeltaPhi_TPC] || fgUsedVars[kCos2DeltaPhi_TPC] || fgUsedVars[kA2EP_TPC];
  bool useA2FT0C = fgUsedVars[kDeltaPhi_FT0C] || fgUsedVars[kCos2DeltaPhi_FT0C] || fgUsedVars[kA2EP_FT0C];
  bool useA2FT0A = fgUsedVars[kDeltaPhi_FT0A] || fgUsedVars[kCos2DeltaPhi_FT0A] || fgUsedVars[kA2EP_FT0A];
  bool useCoherentJpsiA2 = useA2TPC || useA2FT0C || useA2FT0A;
  float Psi2ATPC = Psi2A;
  if (useA2TPC) {
    // remove daughter from TPC Q-vector
    // TODO: remove based on track cut in qVectorTable
    float Q2X0A = values[kQ2X0A] * values[kMultA];
    float Q2Y0A = values[kQ2Y0A] * values[kMultA];
    float nNorm = values[kMultA];

    // checkTrack(t1);
    if (values[kSel1] > 0) {
      float qx1 = t1.pt() * std::cos(2. * t1.phi());
      float qy1 = t1.pt() * std::sin(2. * t1.phi());
      Q2X0A = Q2X0A - qx1;
      Q2Y0A = Q2Y0A - qy1;
      nNorm = nNorm - 1.;
    }
    // checkTrack(t2);
    if (values[kSel2] > 0) {
      float qx2 = t2.pt() * std::cos(2. * t2.phi());
      float qy2 = t2.pt() * std::sin(2. * t2.phi());
      Q2X0A = Q2X0A - qx2;
      Q2Y0A = Q2Y0A - qy2;
      nNorm = nNorm - 1.;
    }
    values[kNnorm] = nNorm;
    if (nNorm > 0) {
      Psi2ATPC = getEventPlane(2, Q2X0A / nNorm, Q2Y0A / nNorm);
    } else {
      Psi2ATPC = NAN;
    }
    values[kPsi2A] = std::isfinite(Psi2ATPC) ? Psi2ATPC : o2::dqconstants::InvalidValueF;
  }

  if (useCoherentJpsiA2) {
    // pT ~ 0.2, non-relativistic
    // ROOT::Math::PtEtaPhiMVector v_daughter = t1.sign() > 0 ? v1 - v2 : v2 - v1;
    // boost to Jpsi rest frame, then calculate the angle with respect to the event plane
    ROOT::Math::Boost boostv12{v12.BoostToCM()};
    ROOT::Math::PtEtaPhiMVector v_daughter = boostv12(t1.sign() > 0 ? v1 : v2);

    // reaction plane
    float phi = RecoDecay::constrainAngle(v_daughter.Phi(), -o2::constants::math::PI);
    values[kPhiDau] = phi;
    values[kDeltaPhi_TPC] = phi > Psi2ATPC ? phi - Psi2ATPC : Psi2ATPC - phi;
    values[kDeltaPhi_TPC] = values[kDeltaPhi_TPC] > o2::constants::math::PI ? o2::constants::math::TwoPI - values[kDeltaPhi_TPC] : values[kDeltaPhi_TPC];
    values[kDeltaPhi_FT0A] = phi > Psi2B ? phi - Psi2B : Psi2B - phi;
    values[kDeltaPhi_FT0A] = values[kDeltaPhi_FT0A] > o2::constants::math::PI ? o2::constants::math::TwoPI - values[kDeltaPhi_FT0A] : values[kDeltaPhi_FT0A];
    values[kDeltaPhi_FT0C] = phi > Psi2C ? phi - Psi2C : Psi2C - phi;
    values[kDeltaPhi_FT0C] = values[kDeltaPhi_FT0C] > o2::constants::math::PI ? o2::constants::math::TwoPI - values[kDeltaPhi_FT0C] : values[kDeltaPhi_FT0C];
    values[kDeltaPhi_Random] = phi > values[kRandomPsi2] ? phi - values[kRandomPsi2] : values[kRandomPsi2] - phi;
    values[kDeltaPhi_Random] = values[kDeltaPhi_Random] > o2::constants::math::PI ? o2::constants::math::TwoPI - values[kDeltaPhi_Random] : values[kDeltaPhi_Random];
    // fold delta phi to [0, pi/2]
    values[kDeltaPhi_TPC] = values[kDeltaPhi_TPC] > o2::constants::math::PIHalf ? o2::constants::math::PI - values[kDeltaPhi_TPC] : values[kDeltaPhi_TPC];
    values[kDeltaPhi_FT0A] = values[kDeltaPhi_FT0A] > o2::constants::math::PIHalf ? o2::constants::math::PI - values[kDeltaPhi_FT0A] : values[kDeltaPhi_FT0A];
    values[kDeltaPhi_FT0C] = values[kDeltaPhi_FT0C] > o2::constants::math::PIHalf ? o2::constants::math::PI - values[kDeltaPhi_FT0C] : values[kDeltaPhi_FT0C];
    values[kDeltaPhi_Random] = values[kDeltaPhi_Random] > o2::constants::math::PIHalf ? o2::constants::math::PI - values[kDeltaPhi_Random] : values[kDeltaPhi_Random];
    values[kCos2DeltaPhi_TPC] = std::cos(2. * (phi - Psi2ATPC));
    values[kCos2DeltaPhi_FT0A] = std::cos(2. * (phi - Psi2B));
    values[kCos2DeltaPhi_FT0C] = std::cos(2. * (phi - Psi2C));
    values[kCos2DeltaPhi_Random] = std::cos(2. * (phi - values[kRandomPsi2]));

    float A2RP_TPC = values[kCos2DeltaPhi_TPC] / values[kR2EP];
    float A2RP_FT0A = values[kCos2DeltaPhi_FT0A] / values[kR2EP];
    float A2RP_FT0C = values[kCos2DeltaPhi_FT0C] / values[kR2EP];
    values[kA2EP_TPC] = std::isnan(A2RP_TPC) || std::isinf(A2RP_TPC) ? o2::dqconstants::InvalidValueF : A2RP_TPC;
    values[kA2EP_FT0A] = std::isnan(A2RP_FT0A) || std::isinf(A2RP_FT0A) ? o2::dqconstants::InvalidValueF : A2RP_FT0A;
    values[kA2EP_FT0C] = std::isnan(A2RP_FT0C) || std::isinf(A2RP_FT0C) ? o2::dqconstants::InvalidValueF : A2RP_FT0C;

    if (!std::isfinite(Psi2ATPC)) {
      values[kDeltaPhi_TPC] = o2::dqconstants::InvalidValueF;
      values[kCos2DeltaPhi_TPC] = o2::dqconstants::InvalidValueF;
    }
  }

  //  kV4, kC4POI, kC4REF etc.
  if constexpr ((fillMap & ReducedEventQvectorExtra) > 0) {
    std::complex<double> Q21(values[kQ2X0A] * values[kS11A], values[kQ2Y0A] * values[kS11A]);
    std::complex<double> Q42(values[kQ42XA], values[kQ42YA]);
    std::complex<double> Q23(values[kQ23XA], values[kQ23YA]);
    std::complex<double> P2(std::cos(2 * v12.Phi()), std::sin(2 * v12.Phi()));
    values[kM01POI] = values[kMultDimuons] * values[kS11A];
    values[kM0111POI] = values[kMultDimuons] * (values[kS31A] - 3. * values[kS11A] * values[kS12A] + 2. * values[kS13A]);
    values[kCORR2POI] = (P2 * conj(Q21)).real() / values[kM01POI];
    values[kCORR4POI] = (P2 * Q21 * conj(Q21) * conj(Q21) - P2 * Q21 * conj(Q42) - 2. * values[kS12A] * P2 * conj(Q21) + 2. * P2 * conj(Q23)).real() / values[kM0111POI];
    values[kM01POIoverMp] = values[kMultDimuons] > 0 && !(std::isnan(values[kM01POI]) || std::isinf(values[kM01POI]) || std::isnan(values[kCORR2POI]) || std::isinf(values[kCORR2POI]) || std::isnan(values[kM0111POI]) || std::isinf(values[kM0111POI]) || std::isnan(values[kCORR4POI]) || std::isinf(values[kCORR4POI])) ? values[kM01POI] / values[kMultDimuons] : 0;
    values[kM0111POIoverMp] = values[kMultDimuons] > 0 && !(std::isnan(values[kM0111POI]) || std::isinf(values[kM0111POI]) || std::isnan(values[kCORR4POI]) || std::isinf(values[kCORR4POI]) || std::isnan(values[kM01POI]) || std::isinf(values[kM01POI]) || std::isnan(values[kCORR2POI]) || std::isinf(values[kCORR2POI])) ? values[kM0111POI] / values[kMultDimuons] : 0;
    values[kM11REFoverMp] = values[kMultDimuons] > 0 && !(std::isnan(values[kM11REF]) || std::isinf(values[kM11REF]) || std::isnan(values[kCORR2REF]) || std::isinf(values[kCORR2REF]) || std::isnan(values[kM1111REF]) || std::isinf(values[kM1111REF]) || std::isnan(values[kCORR4REF]) || std::isinf(values[kCORR4REF])) ? values[kM11REF] / values[kMultDimuons] : 0;
    values[kM1111REFoverMp] = values[kMultDimuons] > 0 && !(std::isnan(values[kM1111REF]) || std::isinf(values[kM1111REF]) || std::isnan(values[kCORR4REF]) || std::isinf(values[kCORR4REF]) || std::isnan(values[kM11REF]) || std::isinf(values[kM11REF]) || std::isnan(values[kCORR2REF]) || std::isinf(values[kCORR2REF])) ? values[kM1111REF] / values[kMultDimuons] : 0;
    values[kCORR2REFbydimuons] = std::isnan(values[kM11REFoverMp]) || std::isinf(values[kM11REFoverMp]) || std::isnan(values[kCORR2REF]) || std::isinf(values[kCORR2REF]) || std::isnan(values[kM1111REFoverMp]) || std::isinf(values[kM1111REFoverMp]) || std::isnan(values[kCORR4REF]) || std::isinf(values[kCORR4REF]) ? 0 : values[kCORR2REF];
    values[kCORR4REFbydimuons] = std::isnan(values[kM1111REFoverMp]) || std::isinf(values[kM1111REFoverMp]) || std::isnan(values[kCORR4REF]) || std::isinf(values[kCORR4REF]) || std::isnan(values[kM11REFoverMp]) || std::isinf(values[kM11REFoverMp]) || std::isnan(values[kCORR2REF]) || std::isinf(values[kCORR2REF]) ? 0 : values[kCORR4REF];
    values[kCORR2POI] = std::isnan(values[kCORR2POI]) || std::isinf(values[kCORR2POI]) || std::isnan(values[kM01POI]) || std::isinf(values[kM01POI]) || std::isnan(values[kCORR4POI]) || std::isinf(values[kCORR4POI]) || std::isnan(values[kM0111POI]) || std::isinf(values[kM0111POI]) ? 0 : values[kCORR2POI];
    values[kCORR4POI] = std::isnan(values[kCORR4POI]) || std::isinf(values[kCORR4POI]) || std::isnan(values[kM0111POI]) || std::isinf(values[kM0111POI]) || std::isnan(values[kCORR2POI]) || std::isinf(values[kCORR2POI]) || std::isnan(values[kM01POI]) || std::isinf(values[kM01POI]) ? 0 : values[kCORR4POI];
    values[kCORR2CORR4REF] = std::isnan(values[kM11M1111REFoverMp]) || std::isinf(values[kM11M1111REFoverMp]) || std::isnan(values[kCORR2CORR4REF]) || std::isinf(values[kCORR2CORR4REF]) ? 0 : values[kCORR2CORR4REF];
    values[kCORR2POICORR4POI] = std::isnan(values[kCORR2POI]) || std::isinf(values[kCORR2POI]) || std::isnan(values[kCORR4POI]) || std::isinf(values[kCORR4POI]) || std::isnan(values[kM01POI]) || std::isinf(values[kM01POI]) || std::isnan(values[kM0111POI]) || std::isinf(values[kM0111POI]) ? 0 : values[kCORR2POI] * values[kCORR4POI];
    values[kCORR2REFCORR4POI] = std::isnan(values[kCORR2REF]) || std::isinf(values[kCORR2REF]) || std::isnan(values[kCORR4POI]) || std::isinf(values[kCORR4POI]) || std::isnan(values[kM11REF]) || std::isinf(values[kM11REF]) || std::isnan(values[kM0111POI]) || std::isinf(values[kM0111POI]) ? 0 : values[kCORR2REF] * values[kCORR4POI];
    values[kCORR2REFCORR2POI] = std::isnan(values[kCORR2REF]) || std::isinf(values[kCORR2REF]) || std::isnan(values[kCORR2POI]) || std::isinf(values[kCORR2POI]) || std::isnan(values[kM11REF]) || std::isinf(values[kM11REF]) || std::isnan(values[kM01POI]) || std::isinf(values[kM01POI]) ? 0 : values[kCORR2REF] * values[kCORR2POI];
    values[kM11M1111REFoverMp] = values[kMultDimuons] > 0 && !(std::isnan(values[kM11M1111REF]) || std::isinf(values[kM11M1111REF]) || std::isnan(values[kCORR2CORR4REF]) || std::isinf(values[kCORR2CORR4REF])) ? values[kM11M1111REF] / values[kMultDimuons] : 0;
    values[kM01M0111overMp] = values[kMultDimuons] > 0 && !(std::isnan(values[kM01POI]) || std::isinf(values[kM01POI]) || std::isnan(values[kM0111POI]) || std::isinf(values[kM0111POI]) || std::isnan(values[kCORR2POI]) || std::isinf(values[kCORR2POI]) || std::isnan(values[kCORR4POI]) || std::isinf(values[kCORR4POI])) ? (values[kM01POI] * values[kM0111POI]) / values[kMultDimuons] : 0;
    values[kM11M0111overMp] = values[kMultDimuons] > 0 && !(std::isnan(values[kM11REF]) || std::isinf(values[kM11REF]) || std::isnan(values[kM0111POI]) || std::isinf(values[kM0111POI]) || std::isnan(values[kCORR2REF]) || std::isinf(values[kCORR2REF]) || std::isnan(values[kCORR4POI]) || std::isinf(values[kCORR4POI])) ? (values[kM11REF] * values[kM0111POI]) / values[kMultDimuons] : 0;
    values[kM11M01overMp] = values[kMultDimuons] > 0 && !(std::isnan(values[kM11REF]) || std::isinf(values[kM11REF]) || std::isnan(values[kM01POI]) || std::isinf(values[kM01POI]) || std::isnan(values[kCORR2REF]) || std::isinf(values[kCORR2REF]) || std::isnan(values[kCORR2POI]) || std::isinf(values[kCORR2POI])) ? (values[kM11REF] * values[kM01POI]) / values[kMultDimuons] : 0;

    std::complex<double> P2plus(std::cos(2 * v1.Phi()), std::sin(2 * v1.Phi()));
    std::complex<double> P2minus(std::cos(2 * v2.Phi()), std::sin(2 * v2.Phi()));
    values[kM11REFoverMpplus] = values[kMultAntiMuons] > 0 && !(std::isnan(values[kM11REF]) || std::isinf(values[kM11REF]) || std::isnan(values[kCORR2REF]) || std::isinf(values[kCORR2REF]) || std::isnan(values[kM1111REF]) || std::isinf(values[kM1111REF]) || std::isnan(values[kCORR4REF]) || std::isinf(values[kCORR4REF])) ? values[kM11REF] / values[kMultAntiMuons] : 0;
    values[kM1111REFoverMpplus] = values[kMultAntiMuons] > 0 && !(std::isnan(values[kM11REF]) || std::isinf(values[kM11REF]) || std::isnan(values[kCORR2REF]) || std::isinf(values[kCORR2REF]) || std::isnan(values[kM1111REF]) || std::isinf(values[kM1111REF]) || std::isnan(values[kCORR4REF]) || std::isinf(values[kCORR4REF])) ? values[kM1111REF] / values[kMultAntiMuons] : 0;
    values[kM11REFoverMpminus] = values[kMultMuons] > 0 && !(std::isnan(values[kM11REF]) || std::isinf(values[kM11REF]) || std::isnan(values[kCORR2REF]) || std::isinf(values[kCORR2REF]) || std::isnan(values[kM1111REF]) || std::isinf(values[kM1111REF]) || std::isnan(values[kCORR4REF]) || std::isinf(values[kCORR4REF])) ? values[kM11REF] / values[kMultMuons] : 0;
    values[kM1111REFoverMpminus] = values[kMultMuons] > 0 && !(std::isnan(values[kM11REF]) || std::isinf(values[kM11REF]) || std::isnan(values[kCORR2REF]) || std::isinf(values[kCORR2REF]) || std::isnan(values[kM1111REF]) || std::isinf(values[kM1111REF]) || std::isnan(values[kCORR4REF]) || std::isinf(values[kCORR4REF])) ? values[kM1111REF] / values[kMultMuons] : 0;
    values[kCORR2POIplus] = (P2plus * conj(Q21)).real() / values[kM01POI];
    values[kCORR2POIminus] = (P2minus * conj(Q21)).real() / values[kM01POI];
    values[kM01POIplus] = values[kMultAntiMuons] * values[kS11A];
    values[kM0111POIplus] = values[kMultAntiMuons] * (values[kS31A] - 3. * values[kS11A] * values[kS12A] + 2. * values[kS13A]);
    values[kCORR2POIplus] = (P2plus * conj(Q21)).real() / values[kM01POIplus];
    values[kCORR4POIplus] = (P2plus * Q21 * conj(Q21) * conj(Q21) - P2plus * Q21 * conj(Q42) - 2. * values[kS12A] * P2plus * conj(Q21) + 2. * P2plus * conj(Q23)).real() / values[kM0111POIplus];
    values[kM01POIminus] = values[kMultMuons] * values[kS11A];
    values[kM0111POIminus] = values[kMultMuons] * (values[kS31A] - 3. * values[kS11A] * values[kS12A] + 2. * values[kS13A]);
    values[kCORR2POIminus] = (P2minus * conj(Q21)).real() / values[kM01POIminus];
    values[kCORR4POIminus] = (P2minus * Q21 * conj(Q21) * conj(Q21) - P2minus * Q21 * conj(Q42) - 2. * values[kS12A] * P2minus * conj(Q21) + 2. * P2minus * conj(Q23)).real() / values[kM0111POIminus];
    values[kM01POIplus] = std::isnan(values[kM01POIplus]) || std::isinf(values[kM01POIplus]) || std::isnan(values[kM0111POIplus]) || std::isinf(values[kM0111POIplus]) || std::isnan(values[kCORR2POIplus]) || std::isinf(values[kCORR2POIplus]) || std::isnan(values[kCORR4POIplus]) || std::isinf(values[kCORR4POIplus]) ? 0 : values[kM01POIplus];
    values[kM0111POIplus] = std::isnan(values[kM0111POIplus]) || std::isinf(values[kM0111POIplus]) || std::isnan(values[kCORR2POIplus]) || std::isinf(values[kCORR2POIplus]) || std::isnan(values[kCORR4POIplus]) || std::isinf(values[kCORR4POIplus]) ? 0 : values[kM0111POIplus];
    values[kCORR2POIplus] = std::isnan(values[kM01POIplus]) || std::isinf(values[kM01POIplus]) || std::isnan(values[kM0111POIplus]) || std::isinf(values[kM0111POIplus]) || std::isnan(values[kCORR2POIplus]) || std::isinf(values[kCORR2POIplus]) || std::isnan(values[kCORR4POIplus]) || std::isinf(values[kCORR4POIplus]) ? 0 : values[kCORR2POIplus];
    values[kCORR4POIplus] = std::isnan(values[kM01POIplus]) || std::isinf(values[kM01POIplus]) || std::isnan(values[kM0111POIplus]) || std::isinf(values[kM0111POIplus]) || std::isnan(values[kCORR2POIplus]) || std::isinf(values[kCORR2POIplus]) || std::isnan(values[kCORR4POIplus]) || std::isinf(values[kCORR4POIplus]) ? 0 : values[kCORR4POIplus];
    values[kM01POIminus] = std::isnan(values[kM01POIminus]) || std::isinf(values[kM01POIminus]) || std::isnan(values[kM0111POIminus]) || std::isinf(values[kM0111POIminus]) || std::isnan(values[kCORR2POIminus]) || std::isinf(values[kCORR2POIminus]) || std::isnan(values[kCORR4POIminus]) || std::isinf(values[kCORR4POIminus]) ? 0 : values[kM01POIminus];
    values[kM0111POIminus] = std::isnan(values[kM01POIminus]) || std::isinf(values[kM01POIminus]) || std::isnan(values[kM0111POIminus]) || std::isinf(values[kM0111POIminus]) || std::isnan(values[kCORR2POIminus]) || std::isinf(values[kCORR2POIminus]) || std::isnan(values[kCORR4POIminus]) || std::isinf(values[kCORR4POIminus]) ? 0 : values[kM0111POIminus];
    values[kCORR2POIminus] = std::isnan(values[kM01POIminus]) || std::isinf(values[kM01POIminus]) || std::isnan(values[kM0111POIminus]) || std::isinf(values[kM0111POIminus]) || std::isnan(values[kCORR2POIminus]) || std::isinf(values[kCORR2POIminus]) || std::isnan(values[kCORR4POIminus]) || std::isinf(values[kCORR4POIminus]) ? 0 : values[kCORR2POIminus];
    values[kCORR4POIminus] = std::isnan(values[kM01POIminus]) || std::isinf(values[kM01POIminus]) || std::isnan(values[kM0111POIminus]) || std::isinf(values[kM0111POIminus]) || std::isnan(values[kCORR2POIminus]) || std::isinf(values[kCORR2POIminus]) || std::isnan(values[kCORR4POIminus]) || std::isinf(values[kCORR4POIminus]) ? 0 : values[kCORR4POIminus];
    values[kM01POIoverMpminus] = values[kMultMuons] > 0 && !(std::isnan(values[kM0111POIminus]) || std::isinf(values[kM0111POIminus]) || std::isnan(values[kCORR4POIminus]) || std::isinf(values[kCORR4POIminus]) || std::isnan(values[kM01POIminus]) || std::isinf(values[kM01POIminus]) || std::isnan(values[kCORR2POIminus]) || std::isinf(values[kCORR2POIminus])) ? values[kM01POIminus] / values[kMultMuons] : 0;
    values[kM0111POIoverMpminus] = values[kMultMuons] > 0 && !(std::isnan(values[kM0111POIminus]) || std::isinf(values[kM0111POIminus]) || std::isnan(values[kCORR4POIminus]) || std::isinf(values[kCORR4POIminus]) || std::isnan(values[kM01POIminus]) || std::isinf(values[kM01POIminus]) || std::isnan(values[kCORR2POIminus]) || std::isinf(values[kCORR2POIminus])) ? values[kM0111POIminus] / values[kMultMuons] : 0;
    values[kM01POIoverMpplus] = values[kMultAntiMuons] > 0 && !(std::isnan(values[kM0111POIplus]) || std::isinf(values[kM0111POIplus]) || std::isnan(values[kCORR4POIplus]) || std::isinf(values[kCORR4POIplus]) || std::isnan(values[kM01POIplus]) || std::isinf(values[kM01POIplus]) || std::isnan(values[kCORR2POIplus]) || std::isinf(values[kCORR2POIplus])) ? values[kM01POIplus] / values[kMultAntiMuons] : 0;
    values[kM0111POIoverMpplus] = values[kMultMuons] > 0 && !(std::isnan(values[kM0111POIplus]) || std::isinf(values[kM0111POIplus]) || std::isnan(values[kCORR4POIplus]) || std::isinf(values[kCORR4POIplus]) || std::isnan(values[kM01POIplus]) || std::isinf(values[kM01POIplus]) || std::isnan(values[kCORR2POIplus]) || std::isinf(values[kCORR2POIplus])) ? values[kM0111POIplus] / values[kMultAntiMuons] : 0;
  }

  ROOT::Math::PtEtaPhiMVector v1_vp(v1.Pt(), v1.Eta(), v1.Phi() - Psi2B, v1.M());
  ROOT::Math::PtEtaPhiMVector v2_vp(v2.Pt(), v2.Eta(), v2.Phi() - Psi2B, v2.M());
  ROOT::Math::PtEtaPhiMVector v12_vp = v1_vp + v2_vp;
  auto p12_vp = ROOT::Math::XYZVectorF(v12_vp.Px(), v12_vp.Py(), v12_vp.Pz());
  auto p12_vp_projXZ = ROOT::Math::XYZVectorF(p12_vp.X(), 0, p12_vp.Z());
  auto vDimu = (t1.sign() > 0 ? ROOT::Math::XYZVectorF(v1_vp.Px(), v1_vp.Py(), v1_vp.Pz()).Cross(ROOT::Math::XYZVectorF(v2_vp.Px(), v2_vp.Py(), v2_vp.Pz()))
                              : ROOT::Math::XYZVectorF(v2_vp.Px(), v2_vp.Py(), v2_vp.Pz()).Cross(ROOT::Math::XYZVectorF(v1_vp.Px(), v1_vp.Py(), v1_vp.Pz())));
  auto vRef = p12_vp.Cross(p12_vp_projXZ);
  values[kCosPhiVP] = vDimu.Dot(vRef) / (vRef.R() * vDimu.R());
  values[kPhiVP] = std::acos(vDimu.Dot(vRef) / (vRef.R() * vDimu.R()));
}

template <typename T>
void VarManager::FillZDC(T const& zdc, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  values[kEnergyCommonZNA] = (zdc.energyCommonZNA() > 0) ? zdc.energyCommonZNA() : o2::dqconstants::InvalidValueF;
  values[kEnergyCommonZNC] = (zdc.energyCommonZNC() > 0) ? zdc.energyCommonZNC() : o2::dqconstants::InvalidValueF;
  values[kEnergyCommonZPA] = (zdc.energyCommonZPA() > 0) ? zdc.energyCommonZPA() : o2::dqconstants::InvalidValueF;
  values[kEnergyCommonZPC] = (zdc.energyCommonZPC() > 0) ? zdc.energyCommonZPC() : o2::dqconstants::InvalidValueF;
  values[kTimeZNA] = zdc.timeZNA();
  values[kTimeZNC] = zdc.timeZNC();
  values[kTimeZPA] = zdc.timeZPA();
  values[kTimeZPC] = zdc.timeZPC();
}

template <typename T1, typename T2>
void VarManager::FillDileptonHadron(T1 const& dilepton, T2 const& hadron, float* values, float hadronMass)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  if (fgUsedVars[kPairMass] || fgUsedVars[kPairPt] || fgUsedVars[kPairEta] || fgUsedVars[kPairPhi] || fgUsedVars[kPairMassDau] || fgUsedVars[kPairPtDau] || fgUsedVars[kDileptonHadronKstar]) {
    ROOT::Math::PtEtaPhiMVector v1(dilepton.pt(), dilepton.eta(), dilepton.phi(), dilepton.mass());
    ROOT::Math::PtEtaPhiMVector v2(hadron.pt(), hadron.eta(), hadron.phi(), hadronMass);
    ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;
    values[kPairMass] = v12.M();
    values[kPairPt] = v12.Pt();
    values[kPairEta] = v12.Eta();
    values[kPairPhi] = v12.Phi();
    values[kPairMassDau] = dilepton.mass();
    values[kPairPtDau] = dilepton.pt();
    values[kMassDau] = hadronMass;
    values[kDeltaMass] = v12.M() - dilepton.mass();
    // Calculate kstar of Dilepton and hadron pair
    ROOT::Math::PtEtaPhiMVector v12_Qvect = v1 - v2;
    double Pinv = v12.M();
    double Q1 = (dilepton.mass() * dilepton.mass() - hadronMass * hadronMass) / Pinv;
    values[kDileptonHadronKstar] = std::sqrt(Q1 * Q1 - v12_Qvect.M2()) / 2.0;
  }

  if (fgUsedVars[kDeltaPhi]) {
    values[kDeltaPhi] = RecoDecay::constrainAngle(dilepton.phi() - hadron.phi(), -o2::constants::math::PIHalf);
  }
  if (fgUsedVars[kDeltaPhiSym]) {
    double delta = std::abs(dilepton.phi() - hadron.phi());
    if (delta > o2::constants::math::PI) {
      delta = o2::constants::math::TwoPI - delta;
    }
    values[kDeltaPhiSym] = delta;
  }
  if (fgUsedVars[kDeltaEta]) {
    values[kDeltaEta] = dilepton.eta() - hadron.eta();
  }
}

template <int pairType, uint32_t collFillMap, uint32_t fillMap, typename C, typename T1, typename T2, typename T3>
void VarManager::FillEnergyCorrelatorTriple(C const& collision, T1 const& lepton1, T2 const& lepton2, T3 const& hadron, float* values, float Translow, float Transhigh, bool applyFitMass, float sidebandMass, float weight)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }
  if (fgUsedVars[kVertexingTauxyProjectedPoleJPsiMass] || fgUsedVars[kVertexingLxyProjected]) {
    FillPairVertexing<pairType, collFillMap, fillMap>(collision, lepton1, lepton2, values);
  }
  float m1 = o2::constants::physics::MassElectron;
  float m2 = o2::constants::physics::MassElectron;

  ROOT::Math::PtEtaPhiMVector v_lepton1(lepton1.pt(), lepton1.eta(), lepton1.phi(), m1);
  ROOT::Math::PtEtaPhiMVector v_lepton2(lepton2.pt(), lepton2.eta(), lepton2.phi(), m2);
  ROOT::Math::PtEtaPhiMVector dilepton = v_lepton1 + v_lepton2;

  float dileptonmass = o2::constants::physics::MassJPsi;
  if (applyFitMass) {
    dileptonmass = dilepton.mass();
  }
  if (applyFitMass && sidebandMass > 0) {
    dileptonmass = sidebandMass;
  }

  if (fgUsedVars[kPairMassDau] || fgUsedVars[kCosChi] || fgUsedVars[kECWeight] || fgUsedVars[kCosTheta] || fgUsedVars[kEWeight_before] || fgUsedVars[kPtDau] || fgUsedVars[kEtaDau] || fgUsedVars[kPhiDau] || fgUsedVars[kCosChi_randomPhi_trans] || fgUsedVars[kCosChi_randomPhi_toward] || fgUsedVars[kCosChi_randomPhi_away]) {
    values[kPairMassDau] = dilepton.mass();
    values[kdileptonmass] = dileptonmass;
    ROOT::Math::PtEtaPhiMVector v1(dilepton.pt(), dilepton.eta(), dilepton.phi(), dileptonmass);
    ROOT::Math::PtEtaPhiMVector v2(hadron.pt(), hadron.eta(), hadron.phi(), o2::constants::physics::MassPionCharged);
    values[kCosChi] = LorentzTransformJpsihadroncosChi("coschi", v1, v2);
    float E_boost = LorentzTransformJpsihadroncosChi("weight_boost", v1, v2);
    values[kWeight] = weight;
    values[kECWeight] = E_boost / v1.M() * weight;
    values[kCosTheta] = LorentzTransformJpsihadroncosChi("costheta", v1, v2);
    values[kEWeight_before] = v2.E() / v1.M() * weight;
    values[kWeight_before] = v2.Pt() / v1.M() * weight;
    values[kPtDau] = v2.pt();
    values[kEtaDau] = v2.eta();
    values[kPhiDau] = RecoDecay::constrainAngle(v2.phi(), -o2::constants::math::PIHalf);

    float deltaphi = RecoDecay::constrainAngle(v1.phi() - v2.phi(), -o2::constants::math::PI);
    values[kDeltaPhi] = RecoDecay::constrainAngle(v1.phi() - v2.phi(), -o2::constants::math::PIHalf);
    values[kDeltaEta] = v1.eta() - v2.eta();
    values[kCosChi_randomPhi_trans] = o2::dqconstants::InvalidValueF;
    values[kCosChi_randomPhi_toward] = o2::dqconstants::InvalidValueF;
    values[kCosChi_randomPhi_away] = o2::dqconstants::InvalidValueF;

    values[kdeltaphi_randomPhi_trans] = o2::dqconstants::InvalidValueF;
    values[kdeltaphi_randomPhi_toward] = o2::dqconstants::InvalidValueF;
    values[kdeltaphi_randomPhi_away] = o2::dqconstants::InvalidValueF;

    float randomPhi_trans = o2::constants::math::PIHalf;
    float randomPhi_toward = o2::constants::math::PIHalf;
    float randomPhi_away = o2::constants::math::PIHalf;

    if ((deltaphi > -Transhigh * o2::constants::math::PI && deltaphi < -Translow * o2::constants::math::PI) || (deltaphi > Translow * o2::constants::math::PI && deltaphi < Transhigh * o2::constants::math::PI)) {
      randomPhi_trans = gRandom->Uniform(-o2::constants::math::PIHalf, 3. * o2::constants::math::PIHalf);
      randomPhi_toward = gRandom->Uniform(-o2::constants::math::PIHalf, 3. * o2::constants::math::PIHalf);
      randomPhi_away = gRandom->Uniform(-o2::constants::math::PIHalf, 3. * o2::constants::math::PIHalf);
      values[kPtDau_randomPhi_trans] = v2.pt();
      ROOT::Math::PtEtaPhiMVector v2_randomPhi_trans(v2.pt(), v2.eta(), randomPhi_trans, o2::constants::physics::MassPionCharged);
      values[kCosChi_randomPhi_trans] = LorentzTransformJpsihadroncosChi("coschi", v1, v2_randomPhi_trans);
      values[kWeight_randomPhi_trans] = LorentzTransformJpsihadroncosChi("weight_boost", v1, v2_randomPhi_trans) / v1.M() * weight;

      ROOT::Math::PtEtaPhiMVector v2_randomPhi_toward(v2.pt(), v2.eta(), randomPhi_toward, o2::constants::physics::MassPionCharged);
      values[kCosChi_randomPhi_toward] = LorentzTransformJpsihadroncosChi("coschi", v1, v2_randomPhi_toward);
      values[kWeight_randomPhi_toward] = LorentzTransformJpsihadroncosChi("weight_boost", v1, v2_randomPhi_toward) / v1.M() * weight;
      ROOT::Math::PtEtaPhiMVector v2_randomPhi_away(v2.pt(), v2.eta(), randomPhi_away, o2::constants::physics::MassPionCharged);
      values[kCosChi_randomPhi_away] = LorentzTransformJpsihadroncosChi("coschi", v1, v2_randomPhi_away);
      values[kWeight_randomPhi_away] = LorentzTransformJpsihadroncosChi("weight_boost", v1, v2_randomPhi_away) / v1.M() * weight;

      values[kdeltaphi_randomPhi_trans] = RecoDecay::constrainAngle(v1.phi() - randomPhi_trans, -o2::constants::math::PIHalf);
      values[kdeltaphi_randomPhi_toward] = RecoDecay::constrainAngle(v1.phi() - randomPhi_toward, -o2::constants::math::PIHalf);
      values[kdeltaphi_randomPhi_away] = RecoDecay::constrainAngle(v1.phi() - randomPhi_away, -o2::constants::math::PIHalf);
    }
  }
}

template <int pairType, typename T1, typename T2, typename T3, typename T4, typename T5>
void VarManager::FillEnergyCorrelatorsUnfoldingTriple(T1 const& lepton1, T2 const& lepton2, T3 const& hadron, T4 const& track, T5 const& t1, float* values, bool applyFitMass, float Effweight_rec, float Accweight_gen, float Translow, float Transhigh)
{
  if (fgUsedVars[kMCCosChi_gen] || fgUsedVars[kMCWeight_gen] || fgUsedVars[kMCdeltaeta_gen] || fgUsedVars[kMCCosChi_rec] || fgUsedVars[kMCWeight_rec] || fgUsedVars[kMCdeltaeta_rec]) {
    float m1 = o2::constants::physics::MassElectron;
    float m2 = o2::constants::physics::MassElectron;

    ROOT::Math::PtEtaPhiMVector v_lepton1(lepton1.pt(), lepton1.eta(), lepton1.phi(), m1);
    ROOT::Math::PtEtaPhiMVector v_lepton2(lepton2.pt(), lepton2.eta(), lepton2.phi(), m2);
    ROOT::Math::PtEtaPhiMVector dilepton = v_lepton1 + v_lepton2;

    float dileptonmass = o2::constants::physics::MassJPsi;
    if (applyFitMass) {
      dileptonmass = dilepton.mass();
    }

    float MassHadron = o2::constants::physics::MassPionCharged;
    if constexpr (pairType == kJpsiHadronMass) {
      MassHadron = std::sqrt(t1.e() * t1.e() - t1.p() * t1.p());
    }
    ROOT::Math::PtEtaPhiMVector v1_gen(track.pt(), track.eta(), track.phi(), o2::constants::physics::MassJPsi);
    ROOT::Math::PtEtaPhiMVector v2_gen(t1.pt(), t1.eta(), t1.phi(), MassHadron);
    float E_boost_gen = LorentzTransformJpsihadroncosChi("weight_boost", v1_gen, v2_gen);
    float CosChi_gen = LorentzTransformJpsihadroncosChi("coschi", v1_gen, v2_gen);
    values[kMCCosChi_gen] = CosChi_gen;
    values[kMCWeight_gen] = E_boost_gen / o2::constants::physics::MassJPsi * Accweight_gen;
    values[kMCdeltaeta_gen] = track.eta() - t1.eta();

    ROOT::Math::PtEtaPhiMVector v1_rec(dilepton.pt(), dilepton.eta(), dilepton.phi(), dileptonmass);
    ROOT::Math::PtEtaPhiMVector v2_rec(hadron.pt(), hadron.eta(), hadron.phi(), o2::constants::physics::MassPionCharged);
    values[kMCCosChi_rec] = LorentzTransformJpsihadroncosChi("coschi", v1_rec, v2_rec);
    float E_boost_rec = LorentzTransformJpsihadroncosChi("weight_boost", v1_rec, v2_rec);
    values[kMCWeight_rec] = E_boost_rec / v1_rec.M() * Effweight_rec;
    values[kMCdeltaeta_rec] = dilepton.eta() - hadron.eta();

    values[kMCCosChi_randomPhi_trans_rec] = o2::dqconstants::InvalidValueF;
    values[kMCCosChi_randomPhi_trans_gen] = o2::dqconstants::InvalidValueF;
    float deltaphi_rec = RecoDecay::constrainAngle(dilepton.phi() - hadron.phi(), -o2::constants::math::PIHalf);

    if ((deltaphi_rec > -Transhigh * o2::constants::math::PI && deltaphi_rec < -Translow * o2::constants::math::PI) || (deltaphi_rec > Translow * o2::constants::math::PI && deltaphi_rec < Transhigh * o2::constants::math::PI)) {
      float randomPhi_trans_rec = gRandom->Uniform(-o2::constants::math::PIHalf, 3. * o2::constants::math::PIHalf);
      ROOT::Math::PtEtaPhiMVector v2_randomPhi_trans_rec(v2_rec.pt(), v2_rec.eta(), randomPhi_trans_rec, o2::constants::physics::MassPionCharged);
      values[kMCCosChi_randomPhi_trans_rec] = LorentzTransformJpsihadroncosChi("coschi", v1_rec, v2_randomPhi_trans_rec);
      values[kMCWeight_randomPhi_trans_rec] = LorentzTransformJpsihadroncosChi("weight_boost", v1_rec, v2_randomPhi_trans_rec) / v1_rec.M() * Effweight_rec;
      ROOT::Math::PtEtaPhiMVector v2_randomPhi_trans_gen(v2_gen.pt(), v2_gen.eta(), randomPhi_trans_rec, MassHadron);
      values[kMCCosChi_randomPhi_trans_gen] = LorentzTransformJpsihadroncosChi("coschi", v1_gen, v2_randomPhi_trans_gen);
      values[kMCWeight_randomPhi_trans_gen] = LorentzTransformJpsihadroncosChi("weight_boost", v1_gen, v2_randomPhi_trans_gen) / v1_gen.M() * Accweight_gen;
    }
  }
}

template <typename T1, typename T2>
void VarManager::FillDileptonPhoton(T1 const& dilepton, T2 const& photon, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }
  if (fgUsedVars[kPairMass] || fgUsedVars[kPairPt] || fgUsedVars[kPairEta] || fgUsedVars[kPairPhi]) {
    ROOT::Math::PtEtaPhiMVector v1(dilepton.pt(), dilepton.eta(), dilepton.phi(), dilepton.mass());
    ROOT::Math::PtEtaPhiMVector v2(photon.pt(), photon.eta(), photon.phi(), photon.mGamma());
    ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;
    values[kPairMass] = v12.M();
    values[kPairPt] = v12.Pt();
    values[kPairEta] = v12.Eta();
    values[kPairPhi] = v12.Phi();
    values[kPairMassDau] = dilepton.mass();
    values[kMassDau] = photon.mGamma();
    values[kPairPtDau] = dilepton.pt();
    values[kPt] = photon.pt();
    values[kDeltaEta] = dilepton.eta();
    values[kEta] = photon.eta();
    values[VarManager::kDeltaMass] = v12.M() - dilepton.mass();
    float m4 = o2::constants::physics::MassJPsi;
    values[VarManager::kDeltaMass_jpsi] = v12.M() - dilepton.mass() + m4;
    values[kRap] = v12.Rapidity();
  }
}

template <typename T>
void VarManager::FillHadron(T const& hadron, float* values, float hadronMass)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  ROOT::Math::PtEtaPhiMVector vhadron(hadron.pt(), hadron.eta(), hadron.phi(), hadronMass);
  values[kMass] = hadronMass;
  values[kPt] = hadron.pt();
  values[kEta] = hadron.eta();
  values[kPhi] = hadron.phi();
  values[kRap] = vhadron.Rapidity();
}

template <int partType, typename Cand, typename T>
void VarManager::FillSingleDileptonCharmHadron(Cand const& candidate, T& bdtScoreCharmHad, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  if constexpr (partType == kJPsi) {
    values[kMass] = candidate.mass();
    values[kPt] = candidate.pt();
    values[kPhi] = candidate.phi();
    values[kRap] = candidate.rap();
  }
  if constexpr (partType == kD0ToPiK) {
    values[kMassCharmHadron] = HfHelper::invMassD0ToPiK(candidate);
    values[kPtCharmHadron] = candidate.pt();
    values[kPhiCharmHadron] = candidate.phi();
    values[kRapCharmHadron] = HfHelper::yD0(candidate);
    values[kBdtCharmHadron] = static_cast<float>(bdtScoreCharmHad);
  }
  if constexpr (partType == kD0barToKPi) {
    values[kMassCharmHadron] = HfHelper::invMassD0barToKPi(candidate);
    values[kPtCharmHadron] = candidate.pt();
    values[kPhiCharmHadron] = candidate.phi();
    values[kRapCharmHadron] = HfHelper::yD0(candidate);
    values[kBdtCharmHadron] = static_cast<float>(bdtScoreCharmHad);
  }
  if constexpr (partType == kDplusToPiKPi) {
    values[kMassCharmHadron] = HfHelper::invMassDplusToPiKPi(candidate);
    values[kPtCharmHadron] = candidate.pt();
    values[kPhiCharmHadron] = candidate.phi();
    values[kRapCharmHadron] = HfHelper::yDplus(candidate);
    values[kBdtCharmHadron] = static_cast<float>(bdtScoreCharmHad);
  }
}

template <int partTypeCharmHad, typename DQ, typename HF, typename T>
void VarManager::FillDileptonCharmHadron(DQ const& dilepton, HF const& charmHadron, T& bdtScoreCharmHad, float* values)
{
  FillSingleDileptonCharmHadron<kJPsi>(dilepton, bdtScoreCharmHad, values);
  FillSingleDileptonCharmHadron<partTypeCharmHad>(charmHadron, bdtScoreCharmHad, values);
}

template <int candidateType, typename T1, typename T2, typename T3>
void VarManager::FillDileptonTrackTrack(T1 const& dilepton, T2 const& hadron1, T3 const& hadron2, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  double defaultDileptonMass = o2::constants::physics::MassJPsi;
  double hadronMass1 = o2::constants::physics::MassPionCharged;
  double hadronMass2 = o2::constants::physics::MassPionCharged;
  if (candidateType == kXtoJpsiPiPi) {
    defaultDileptonMass = o2::constants::physics::MassJPsi;
    hadronMass1 = o2::constants::physics::MassPionCharged;
    hadronMass2 = o2::constants::physics::MassPionCharged;
  }
  if (candidateType == kChictoJpsiEE) {
    defaultDileptonMass = o2::constants::physics::MassJPsi;
    hadronMass1 = o2::constants::physics::MassElectron;
    hadronMass2 = o2::constants::physics::MassElectron;
  }
  if (candidateType == kNonResonantToKpKmPiPi) {
    defaultDileptonMass = dilepton.mass();
    hadronMass1 = o2::constants::physics::MassPionCharged;
    hadronMass2 = o2::constants::physics::MassPionCharged;
  }

  ROOT::Math::PtEtaPhiMVector v1(dilepton.pt(), dilepton.eta(), dilepton.phi(), dilepton.mass());
  ROOT::Math::PtEtaPhiMVector v2(hadron1.pt(), hadron1.eta(), hadron1.phi(), hadronMass1);
  ROOT::Math::PtEtaPhiMVector v3(hadron2.pt(), hadron2.eta(), hadron2.phi(), hadronMass2);
  ROOT::Math::PtEtaPhiMVector v123 = v1 + v2 + v3;
  values[kQuadMass] = v123.M();
  values[kQuadDefaultDileptonMass] = v123.M() - v1.M() + defaultDileptonMass;
  values[kQuadPt] = v123.Pt();
  values[kQuadEta] = v123.Eta();
  values[kQuadPhi] = v123.Phi();

  values[kTrackDCAxyProng1] = hadron1.dcaXY();
  values[kTrackDCAzProng1] = hadron1.dcaZ();
  values[kPt1] = hadron1.pt();

  values[kTrackDCAxyProng2] = hadron2.dcaXY();
  values[kTrackDCAzProng2] = hadron2.dcaZ();
  values[kPt2] = hadron2.pt();

  if (fgUsedVars[kCosthetaDileptonDitrack] || fgUsedVars[kPairMass] || fgUsedVars[kPairPt] || fgUsedVars[kDitrackPt] || fgUsedVars[kDitrackMass] || fgUsedVars[kQ] || fgUsedVars[kDeltaR1] || fgUsedVars[kDeltaR2] || fgUsedVars[kRap]) {
    ROOT::Math::PtEtaPhiMVector v23 = v2 + v3;
    values[kPairMass] = v1.M();
    values[kPairPt] = v1.Pt();
    values[kDitrackMass] = v23.M();
    values[kDitrackPt] = v23.Pt();
    values[kCosthetaDileptonDitrack] = (v1.Px() * v123.Px() + v1.Py() * v123.Py() + v1.Pz() * v123.Pz()) / (v1.P() * v123.P());
    values[kQ] = v123.M() - defaultDileptonMass - v23.M();
    values[kDeltaR1] = ROOT::Math::VectorUtil::DeltaR(v1, v2);
    values[kDeltaR2] = ROOT::Math::VectorUtil::DeltaR(v1, v3);
    values[kDeltaR] = std::sqrt(std::pow(values[kDeltaR1], 2) + std::pow(values[kDeltaR2], 2));
    values[kRap] = v123.Rapidity();
  }
}

//__________________________________________________________________
template <int candidateType, typename T1>
void VarManager::FillDileptonTrackTrackTopology(T1 const& lepton1, T1 const& lepton2, T1 const& track1, T1 const& track2, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  if (fgUsedVars[kDeltaRLeptonTrackMin] || fgUsedVars[kDeltaRLeptonTrackMax] || fgUsedVars[kDeltaPhiDileptonDitrack] || fgUsedVars[kPtBalanceDileptonDitrack] || fgUsedVars[kCosThetaDileptonQuadHelicity] || fgUsedVars[kCosThetaTrackDitrackHelicity] || fgUsedVars[kPhiDecayPlanes] || fgUsedVars[kCosOpenDileptonTrackMax] || fgUsedVars[kCosOpenDileptonTrackMin] || fgUsedVars[kCosOpenTracksQuadRest]) {
    double leptonMass = o2::constants::physics::MassElectron;
    double hadronMass = o2::constants::physics::MassPionCharged;
    if (candidateType == kChictoJpsiEE) {
      hadronMass = o2::constants::physics::MassElectron;
    }
    if (candidateType == kNonResonantToKpKmPiPi) {
      leptonMass = o2::constants::physics::MassKaonCharged;
    }

    ROOT::Math::PtEtaPhiMVector v1(lepton1.pt(), lepton1.eta(), lepton1.phi(), leptonMass);
    ROOT::Math::PtEtaPhiMVector v2(lepton2.pt(), lepton2.eta(), lepton2.phi(), leptonMass);
    ROOT::Math::PtEtaPhiMVector v3(track1.pt(), track1.eta(), track1.phi(), hadronMass);
    ROOT::Math::PtEtaPhiMVector v4(track2.pt(), track2.eta(), track2.phi(), hadronMass);
    // using negative sign convention for the first track
    if (lepton1.sign() > 0 && lepton2.sign() < 0) {
      std::swap(v1, v2);
    }
    if (track1.sign() > 0 && track2.sign() < 0) {
      std::swap(v3, v4);
    }
    ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;
    ROOT::Math::PtEtaPhiMVector v34 = v3 + v4;
    ROOT::Math::PtEtaPhiMVector v1234 = v12 + v34;

    float deltaR13 = ROOT::Math::VectorUtil::DeltaR(v1, v3);
    float deltaR14 = ROOT::Math::VectorUtil::DeltaR(v1, v4);
    float deltaR23 = ROOT::Math::VectorUtil::DeltaR(v2, v3);
    float deltaR24 = ROOT::Math::VectorUtil::DeltaR(v2, v4);
    values[kDeltaRLeptonTrackMin] = std::min(std::min(deltaR13, deltaR14), std::min(deltaR23, deltaR24));
    values[kDeltaRLeptonTrackMax] = std::max(std::max(deltaR13, deltaR14), std::max(deltaR23, deltaR24));
    values[kDeltaPhiDileptonDitrack] = std::abs(ROOT::Math::VectorUtil::DeltaPhi(v12, v34));
    values[kPtBalanceDileptonDitrack] = (v12.Pt() - v34.Pt()) / (v12.Pt() + v34.Pt());

    // quadruplet rest frame
    ROOT::Math::Boost boostv1234{v1234.BoostToCM()};
    ROOT::Math::XYZVector v1_CM{boostv1234(v1).Vect()};
    ROOT::Math::XYZVector v2_CM{boostv1234(v2).Vect()};
    ROOT::Math::XYZVector v3_CM{boostv1234(v3).Vect()};
    ROOT::Math::XYZVector v4_CM{boostv1234(v4).Vect()};
    ROOT::Math::XYZVector v12_CM{boostv1234(v12).Vect()};
    float cosOpen3 = ROOT::Math::VectorUtil::CosTheta(v12_CM, v3_CM);
    float cosOpen4 = ROOT::Math::VectorUtil::CosTheta(v12_CM, v4_CM);
    values[kCosOpenDileptonTrackMax] = std::max(cosOpen3, cosOpen4);
    values[kCosOpenDileptonTrackMin] = std::min(cosOpen3, cosOpen4);
    values[kCosOpenTracksQuadRest] = ROOT::Math::VectorUtil::CosTheta(v3_CM, v4_CM);
    values[kCosThetaDileptonQuadHelicity] = ROOT::Math::VectorUtil::CosTheta(v12_CM, v1234.Vect());
    values[kPhiDecayPlanes] = ROOT::Math::VectorUtil::Angle(v1_CM.Cross(v2_CM), v3_CM.Cross(v4_CM));

    // ditrack rest frame, positive track
    ROOT::Math::Boost boostv34{v34.BoostToCM()};
    ROOT::Math::XYZVector v4_CM34{boostv34(v4).Vect()};
    ROOT::Math::XYZVector v1234_CM34{boostv34(v1234).Vect()};
    values[kCosThetaTrackDitrackHelicity] = ROOT::Math::VectorUtil::CosTheta(v4_CM34, -v1234_CM34);
  }
}

//__________________________________________________________________
template <int candidateType, uint32_t collFillMap, uint32_t fillMap, typename C, typename T1>
void VarManager::FillDileptonTrackTrackVertexing(C const& collision, T1 const& lepton1, T1 const& lepton2, T1 const& track1, T1 const& track2, float* values)
{
  constexpr bool EventHasVtxCov = ((collFillMap & Collision) > 0 || (collFillMap & ReducedEventVtxCov) > 0);
  constexpr bool TrackHasCov = ((fillMap & TrackCov) > 0 || (fillMap & ReducedTrackBarrelCov) > 0);

  if (!EventHasVtxCov || !TrackHasCov) {
    return;
  }

  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  float mlepton1 = o2::constants::physics::MassElectron;
  float mlepton2 = o2::constants::physics::MassElectron;
  float mtrack1 = o2::constants::physics::MassPionCharged;
  float mtrack2 = o2::constants::physics::MassPionCharged;
  float mMother = 3.686;

  if constexpr (candidateType == kXtoJpsiPiPi) {
    mMother = o2::constants::physics::MassX3872;
  }

  ROOT::Math::PtEtaPhiMVector v1(lepton1.pt(), lepton1.eta(), lepton1.phi(), mlepton1);
  ROOT::Math::PtEtaPhiMVector v2(lepton2.pt(), lepton2.eta(), lepton2.phi(), mlepton2);
  ROOT::Math::PtEtaPhiMVector v3(track1.pt(), track1.eta(), track1.phi(), mtrack1);
  ROOT::Math::PtEtaPhiMVector v4(track2.pt(), track2.eta(), track2.phi(), mtrack2);
  ROOT::Math::PtEtaPhiMVector v1234 = v1 + v2 + v3 + v4;

  int procCodeDilepton = 0;
  int procCodeDileptonTrackTrack = 0;

  values[kUsedKF] = static_cast<float>(fgUsedKF);
  if (!fgUsedKF) {
    // create covariance matrix
    o2::track::TrackParCov pars1 = getTrackParCov(lepton1);
    o2::track::TrackParCov pars2 = getTrackParCov(lepton2);
    o2::track::TrackParCov pars3 = getTrackParCov(track1);
    o2::track::TrackParCov pars4 = getTrackParCov(track2);
    // std::array<float, o2::dqconstants::defaults::NumTrkCovParsNoX> lepton1pars = {lepton1.y(), lepton1.z(), lepton1.snp(), lepton1.tgl(), lepton1.signed1Pt()};
    // std::array<float, o2::dqconstants::defaults::TrkCovEntriesNoX> lepton1covs = {lepton1.cYY(), lepton1.cZY(), lepton1.cZZ(), lepton1.cSnpY(), lepton1.cSnpZ(),
    //                                      lepton1.cSnpSnp(), lepton1.cTglY(), lepton1.cTglZ(), lepton1.cTglSnp(), lepton1.cTglTgl(),
    //                                      lepton1.c1PtY(), lepton1.c1PtZ(), lepton1.c1PtSnp(), lepton1.c1PtTgl(), lepton1.c1Pt21Pt2()};
    // o2::track::TrackParCov pars1{lepton1.x(), lepton1.alpha(), lepton1pars, lepton1covs};
    // std::array<float, o2::dqconstants::defaults::NumTrkCovParsNoX> lepton2pars = {lepton2.y(), lepton2.z(), lepton2.snp(), lepton2.tgl(), lepton2.signed1Pt()};
    // std::array<float, o2::dqconstants::defaults::TrkCovEntriesNoX> lepton2covs = {lepton2.cYY(), lepton2.cZY(), lepton2.cZZ(), lepton2.cSnpY(), lepton2.cSnpZ(),
    //                                      lepton2.cSnpSnp(), lepton2.cTglY(), lepton2.cTglZ(), lepton2.cTglSnp(), lepton2.cTglTgl(),
    //                                      lepton2.c1PtY(), lepton2.c1PtZ(), lepton2.c1PtSnp(), lepton2.c1PtTgl(), lepton2.c1Pt21Pt2()};
    // o2::track::TrackParCov pars2{lepton2.x(), lepton2.alpha(), lepton2pars, lepton2covs};
    // std::array<float, o2::dqconstants::defaults::NumTrkCovParsNoX> track1pars = {track1.y(), track1.z(), track1.snp(), track1.tgl(), track1.signed1Pt()};
    // std::array<float, o2::dqconstants::defaults::TrkCovEntriesNoX> track1covs = {track1.cYY(), track1.cZY(), track1.cZZ(), track1.cSnpY(), track1.cSnpZ(),
    //                                     track1.cSnpSnp(), track1.cTglY(), track1.cTglZ(), track1.cTglSnp(), track1.cTglTgl(),
    //                                     track1.c1PtY(), track1.c1PtZ(), track1.c1PtSnp(), track1.c1PtTgl(), track1.c1Pt21Pt2()};
    // o2::track::TrackParCov pars3{track1.x(), track1.alpha(), track1pars, track1covs};
    // std::array<float, o2::dqconstants::defaults::NumTrkCovParsNoX> track2pars = {track2.y(), track2.z(), track2.snp(), track2.tgl(), track2.signed1Pt()};
    // std::array<float, o2::dqconstants::defaults::TrkCovEntriesNoX> track2covs = {track2.cYY(), track2.cZY(), track2.cZZ(), track2.cSnpY(), track2.cSnpZ(),
    //                                     track2.cSnpSnp(), track2.cTglY(), track2.cTglZ(), track2.cTglSnp(), track2.cTglTgl(),
    //                                     track2.c1PtY(), track2.c1PtZ(), track2.c1PtSnp(), track2.c1PtTgl(), track2.c1Pt21Pt2()};
    // o2::track::TrackParCov pars4{track2.x(), track2.alpha(), track2pars, track2covs};

    procCodeDilepton = VarManager::fgFitterTwoProngBarrel.process(pars1, pars2);
    // create dilepton track
    // o2::track::TrackParCov parsDilepton = VarManager::fgFitterTwoProngBarrel.createParentTrackParCov(0);
    // procCodeDileptonTrackTrack = VarManager::fgFitterThreeProngBarrel.process(parsDilepton, pars3, pars4);
    procCodeDileptonTrackTrack = VarManager::fgFitterFourProngBarrel.process(pars1, pars2, pars3, pars4);
    values[kVertexingProcCode] = procCodeDilepton;
    values[kVertexingQuadProcCode] = procCodeDileptonTrackTrack;

    // fill values
    if (o2::dqconstants::IsProcCodeInvalid(procCodeDilepton) || o2::dqconstants::IsProcCodeInvalid(procCodeDileptonTrackTrack)) {
      // TODO: set the other variables to appropriate values and return
      values[kVertexingLxy] = o2::dqconstants::InvalidValueF;
      values[kVertexingLxyz] = o2::dqconstants::InvalidValueF;
      values[kVertexingLz] = o2::dqconstants::InvalidValueF;
      values[kVertexingLxyErr] = o2::dqconstants::InvalidValueF;
      values[kVertexingLxyzErr] = o2::dqconstants::InvalidValueF;
      values[kVertexingLzErr] = o2::dqconstants::InvalidValueF;
      values[kVertexingTauxy] = o2::dqconstants::InvalidValueF;
      values[kVertexingTauxyErr] = o2::dqconstants::InvalidValueF;
      values[kVertexingTauz] = o2::dqconstants::InvalidValueF;
      values[kVertexingTauzErr] = o2::dqconstants::InvalidValueF;
      values[kVertexingLzProjected] = o2::dqconstants::InvalidValueF;
      values[kVertexingLxyProjected] = o2::dqconstants::InvalidValueF;
      values[kVertexingLxyzProjected] = o2::dqconstants::InvalidValueF;
      values[kVertexingTauzProjected] = o2::dqconstants::InvalidValueF;
      values[kVertexingTauxyProjected] = o2::dqconstants::InvalidValueF;
      values[kVertexingTauxyzProjected] = o2::dqconstants::InvalidValueF;
      values[kVertexingChi2PCA] = o2::dqconstants::InvalidValueF;
      values[kCosPointingAngle] = o2::dqconstants::InvalidValueF;
      return;
    }

    Vec3D secondaryVertex;
    std::array<float, o2::dqconstants::defaults::NumTrkCovPars> covMatrixPCA{};
    secondaryVertex = fgFitterFourProngBarrel.getPCACandidate();
    covMatrixPCA = fgFitterFourProngBarrel.calcPCACovMatrixFlat();

    o2::math_utils::Point3D<float> vtxXYZ(collision.posX(), collision.posY(), collision.posZ());
    std::array<float, o2::dqconstants::defaults::NumTrkCovPars> vtxCov{collision.covXX(), collision.covXY(), collision.covYY(), collision.covXZ(), collision.covYZ(), collision.covZZ()};
    o2::dataformats::VertexBase primaryVertex = {vtxXYZ, vtxCov};
    auto covMatrixPV = primaryVertex.getCov();

    double phi = std::atan2(secondaryVertex[1] - collision.posY(), secondaryVertex[0] - collision.posX());
    double theta = std::atan2(secondaryVertex[2] - collision.posZ(),
                              std::sqrt((secondaryVertex[0] - collision.posX()) * (secondaryVertex[0] - collision.posX()) +
                                        (secondaryVertex[1] - collision.posY()) * (secondaryVertex[1] - collision.posY())));

    values[kVertexingChi2PCA] = fgFitterFourProngBarrel.getChi2AtPCACandidate();
    values[kVertexingLxy] = (collision.posX() - secondaryVertex[0]) * (collision.posX() - secondaryVertex[0]) +
                            (collision.posY() - secondaryVertex[1]) * (collision.posY() - secondaryVertex[1]);
    values[kVertexingLz] = (collision.posZ() - secondaryVertex[2]) * (collision.posZ() - secondaryVertex[2]);
    values[kVertexingLxyz] = values[kVertexingLxy] + values[kVertexingLz];
    values[kVertexingLxy] = std::sqrt(values[kVertexingLxy]);
    values[kVertexingLz] = std::sqrt(values[kVertexingLz]);
    values[kVertexingLxyz] = std::sqrt(values[kVertexingLxyz]);

    values[kVertexingLxyzErr] = std::sqrt(getRotatedCovMatrixXX(covMatrixPV, phi, theta) + getRotatedCovMatrixXX(covMatrixPCA, phi, theta));
    values[kVertexingLxyErr] = std::sqrt(getRotatedCovMatrixXX(covMatrixPV, phi, 0.) + getRotatedCovMatrixXX(covMatrixPCA, phi, 0.));
    values[kVertexingLzErr] = std::sqrt(getRotatedCovMatrixXX(covMatrixPV, 0, theta) + getRotatedCovMatrixXX(covMatrixPCA, 0, theta));

    values[kVertexingTauz] = (collision.posZ() - secondaryVertex[2]) * mMother / (std::abs(v1234.Pz()) * o2::constants::physics::LightSpeedCm2NS);
    values[kVertexingTauxy] = values[kVertexingLxy] * mMother / (v1234.Pt() * o2::constants::physics::LightSpeedCm2NS);

    values[kVertexingTauzErr] = values[kVertexingLzErr] * mMother / (std::abs(v1234.Pz()) * o2::constants::physics::LightSpeedCm2NS);
    values[kVertexingTauxyErr] = values[kVertexingLxyErr] * mMother / (v1234.Pt() * o2::constants::physics::LightSpeedCm2NS);

    values[kCosPointingAngle] = ((secondaryVertex[0] - collision.posX()) * v1234.Px() +
                                 (secondaryVertex[1] - collision.posY()) * v1234.Py() +
                                 (secondaryVertex[2] - collision.posZ()) * v1234.Pz()) /
                                (v1234.P() * values[VarManager::kVertexingLxyz]);
    // // run 2 definitions: Decay length projected onto the momentum vector of the candidate
    values[kVertexingLzProjected] = (secondaryVertex[2] - collision.posZ()) * v1234.Pz();
    values[kVertexingLzProjected] = values[kVertexingLzProjected] / std::sqrt(v1234.Pz() * v1234.Pz());
    values[kVertexingLxyProjected] = ((secondaryVertex[0] - collision.posX()) * v1234.Px()) + ((secondaryVertex[1] - collision.posY()) * v1234.Py());
    values[kVertexingLxyProjected] = values[kVertexingLxyProjected] / std::sqrt((v1234.Px() * v1234.Px()) + (v1234.Py() * v1234.Py()));
    values[kVertexingLxyzProjected] = ((secondaryVertex[0] - collision.posX()) * v1234.Px()) + ((secondaryVertex[1] - collision.posY()) * v1234.Py()) + ((secondaryVertex[2] - collision.posZ()) * v1234.Pz());
    values[kVertexingLxyzProjected] = values[kVertexingLxyzProjected] / std::sqrt((v1234.Px() * v1234.Px()) + (v1234.Py() * v1234.Py()) + (v1234.Pz() * v1234.Pz()));

    values[kVertexingTauzProjected] = values[kVertexingLzProjected] * mMother / std::abs(v1234.Pz());
    values[kVertexingTauxyProjected] = values[kVertexingLxyProjected] * mMother / (v1234.Pt());
    values[kVertexingTauxyzProjected] = values[kVertexingLxyzProjected] * mMother / (v1234.P());
  } else {
    KFParticle lepton1KF; // lepton1
    KFParticle lepton2KF; // lepton2
    KFParticle KFGeoTwoLeptons;
    KFParticle trk1KF; // track1
    KFParticle trk2KF; // track2
    KFParticle KFGeoTwoTracks;
    KFParticle KFGeoFourProng;
    if constexpr (candidateType == kXtoJpsiPiPi) {
      KFPTrack kfpTrack0 = createKFPTrackFromTrack(lepton1);
      lepton1KF = KFParticle(kfpTrack0, PDG_t::kPositron * lepton1.sign());
      KFPTrack kfpTrack1 = createKFPTrackFromTrack(lepton2);
      lepton2KF = KFParticle(kfpTrack1, PDG_t::kPositron * lepton2.sign());
      KFPTrack kfpTrack2 = createKFPTrackFromTrack(track1);
      trk1KF = KFParticle(kfpTrack2, PDG_t::kPiPlus * track1.sign());
      KFPTrack kfpTrack3 = createKFPTrackFromTrack(track2);
      trk2KF = KFParticle(kfpTrack3, PDG_t::kPiPlus * track2.sign());

      KFGeoTwoLeptons.SetConstructMethod(o2::dqconstants::defaults::KFParticleMassConstrainedConstruction);
      KFGeoTwoLeptons.AddDaughter(lepton1KF);
      KFGeoTwoLeptons.AddDaughter(lepton2KF);

      if (fgUsedVars[kPairMass] || fgUsedVars[kPairPt]) {
        values[VarManager::kPairMass] = KFGeoTwoLeptons.GetMass();
        values[VarManager::kPairPt] = KFGeoTwoLeptons.GetPt();
      }

      KFGeoTwoTracks.SetConstructMethod(o2::dqconstants::defaults::KFParticleMassConstrainedConstruction);
      KFGeoTwoTracks.AddDaughter(trk1KF);
      KFGeoTwoTracks.AddDaughter(trk2KF);

      if (fgUsedVars[kDitrackMass] || fgUsedVars[kDitrackPt]) {
        values[VarManager::kDitrackMass] = KFGeoTwoTracks.GetMass();
        values[VarManager::kDitrackPt] = KFGeoTwoTracks.GetPt();
      }

      KFGeoFourProng.SetConstructMethod(o2::dqconstants::defaults::KFParticleMassConstrainedConstruction);
      KFGeoFourProng.AddDaughter(KFGeoTwoLeptons);
      KFGeoFourProng.AddDaughter(KFGeoTwoTracks);
    }

    if constexpr (candidateType == kPsi2StoJpsiPiPi) {
      KFPTrack kfpTrack0 = createKFPTrackFromTrack(lepton1);
      lepton1KF = KFParticle(kfpTrack0, PDG_t::kPositron * lepton1.sign());
      KFPTrack kfpTrack1 = createKFPTrackFromTrack(lepton2);
      lepton2KF = KFParticle(kfpTrack1, PDG_t::kPositron * lepton2.sign());
      KFPTrack kfpTrack2 = createKFPTrackFromTrack(track1);
      trk1KF = KFParticle(kfpTrack2, PDG_t::kPiPlus * track1.sign());
      KFPTrack kfpTrack3 = createKFPTrackFromTrack(track2);
      trk2KF = KFParticle(kfpTrack3, PDG_t::kPiPlus * track2.sign());

      KFGeoTwoLeptons.SetConstructMethod(o2::dqconstants::defaults::KFParticleMassConstrainedConstruction);
      KFGeoTwoLeptons.AddDaughter(lepton1KF);
      KFGeoTwoLeptons.AddDaughter(lepton2KF);

      if (fgUsedVars[kPairMass] || fgUsedVars[kPairPt]) {
        values[VarManager::kPairMass] = KFGeoTwoLeptons.GetMass();
        values[VarManager::kPairPt] = KFGeoTwoLeptons.GetPt();
      }

      KFGeoFourProng.SetConstructMethod(o2::dqconstants::defaults::KFParticleMassConstrainedConstruction);
      KFGeoFourProng.AddDaughter(KFGeoTwoLeptons);
      KFGeoFourProng.AddDaughter(trk1KF);
      KFGeoFourProng.AddDaughter(trk2KF);
    }

    if (fgUsedVars[kKFMass]) {
      float mass = 0., massErr = 0.;
      if (!KFGeoFourProng.GetMass(mass, massErr)) {
        values[kKFMass] = mass;
      } else {
        values[kKFMass] = o2::dqconstants::InvalidValueF;
      }
    }

    KFPVertex kfpVertex = createKFPVertexFromCollision(collision);
    values[kKFNContributorsPV] = kfpVertex.GetNContributors();
    KFParticle KFPV(kfpVertex);
    double dxQuadlet2PV = KFGeoFourProng.GetX() - KFPV.GetX();
    double dyQuadlet2PV = KFGeoFourProng.GetY() - KFPV.GetY();
    double dzQuadlet2PV = KFGeoFourProng.GetZ() - KFPV.GetZ();

    values[kVertexingLxy] = std::sqrt(dxQuadlet2PV * dxQuadlet2PV + dyQuadlet2PV * dyQuadlet2PV);
    values[kVertexingLz] = std::sqrt(dzQuadlet2PV * dzQuadlet2PV);
    values[kVertexingLxyz] = std::sqrt(dxQuadlet2PV * dxQuadlet2PV + dyQuadlet2PV * dyQuadlet2PV + dzQuadlet2PV * dzQuadlet2PV);

    values[kVertexingLxyErr] = (KFPV.GetCovariance(0) + KFGeoFourProng.GetCovariance(0)) * dxQuadlet2PV * dxQuadlet2PV + (KFPV.GetCovariance(2) + KFGeoFourProng.GetCovariance(2)) * dyQuadlet2PV * dyQuadlet2PV + 2 * ((KFPV.GetCovariance(1) + KFGeoFourProng.GetCovariance(1)) * dxQuadlet2PV * dyQuadlet2PV);
    values[kVertexingLzErr] = (KFPV.GetCovariance(5) + KFGeoFourProng.GetCovariance(5)) * dzQuadlet2PV * dzQuadlet2PV;
    values[kVertexingLxyzErr] = (KFPV.GetCovariance(0) + KFGeoFourProng.GetCovariance(0)) * dxQuadlet2PV * dxQuadlet2PV + (KFPV.GetCovariance(2) + KFGeoFourProng.GetCovariance(2)) * dyQuadlet2PV * dyQuadlet2PV + (KFPV.GetCovariance(5) + KFGeoFourProng.GetCovariance(5)) * dzQuadlet2PV * dzQuadlet2PV + 2 * ((KFPV.GetCovariance(1) + KFGeoFourProng.GetCovariance(1)) * dxQuadlet2PV * dyQuadlet2PV + (KFPV.GetCovariance(3) + KFGeoFourProng.GetCovariance(3)) * dxQuadlet2PV * dzQuadlet2PV + (KFPV.GetCovariance(4) + KFGeoFourProng.GetCovariance(4)) * dyQuadlet2PV * dzQuadlet2PV);

    if (std::fabs(values[kVertexingLxy]) < o2::dqconstants::defaults::VertexingLxyzTolerance) {
      values[kVertexingLxy] = o2::dqconstants::defaults::VertexingLxyzTolerance;
    }
    values[kVertexingLxyErr] = values[kVertexingLxyErr] < 0. ? o2::dqconstants::defaults::InvalidVertexingError : std::sqrt(values[kVertexingLxyErr]) / values[kVertexingLxy];
    if (std::fabs(values[kVertexingLz]) < o2::dqconstants::defaults::VertexingLxyzTolerance) {
      values[kVertexingLz] = o2::dqconstants::defaults::VertexingLxyzTolerance;
    }
    values[kVertexingLzErr] = values[kVertexingLzErr] < 0. ? o2::dqconstants::defaults::InvalidVertexingError : std::sqrt(values[kVertexingLzErr]) / values[kVertexingLz];
    if (std::fabs(values[kVertexingLxyz]) < o2::dqconstants::defaults::VertexingLxyzTolerance) {
      values[kVertexingLxyz] = o2::dqconstants::defaults::VertexingLxyzTolerance;
    }
    values[kVertexingLxyzErr] = values[kVertexingLxyzErr] < 0. ? o2::dqconstants::defaults::InvalidVertexingError : std::sqrt(values[kVertexingLxyzErr]) / values[kVertexingLxyz];

    values[kVertexingTauxy] = KFGeoFourProng.GetPseudoProperDecayTime(KFPV, KFGeoFourProng.GetMass()) / (o2::constants::physics::LightSpeedCm2NS);
    values[kVertexingTauz] = -1 * dzQuadlet2PV * KFGeoFourProng.GetMass() / (std::abs(KFGeoFourProng.GetPz()) * o2::constants::physics::LightSpeedCm2NS);
    values[kVertexingPz] = std::abs(KFGeoFourProng.GetPz());
    values[kVertexingSV] = KFGeoFourProng.GetZ();

    values[kVertexingTauxyErr] = values[kVertexingLxyErr] * KFGeoFourProng.GetMass() / (KFGeoFourProng.GetPt() * o2::constants::physics::LightSpeedCm2NS);
    values[kVertexingTauzErr] = values[kVertexingLzErr] * KFGeoFourProng.GetMass() / (std::abs(KFGeoFourProng.GetPz()) * o2::constants::physics::LightSpeedCm2NS);
    values[kVertexingChi2PCA] = KFGeoFourProng.GetChi2();
    values[kCosPointingAngle] = (dxQuadlet2PV * KFGeoFourProng.GetPx() +
                                 dyQuadlet2PV * KFGeoFourProng.GetPy() +
                                 dzQuadlet2PV * KFGeoFourProng.GetPz()) /
                                (KFGeoFourProng.GetP() * values[VarManager::kVertexingLxyz]);
    // // run 2 definitions: Decay length projected onto the momentum vector of the candidate
    values[kVertexingLzProjected] = (dzQuadlet2PV * KFGeoFourProng.GetPz()) / std::sqrt(KFGeoFourProng.GetPz() * KFGeoFourProng.GetPz());
    values[kVertexingLxyProjected] = (dxQuadlet2PV * KFGeoFourProng.GetPx()) + (dyQuadlet2PV * KFGeoFourProng.GetPy());
    values[kVertexingLxyProjected] = values[kVertexingLxyProjected] / std::sqrt((KFGeoFourProng.GetPx() * KFGeoFourProng.GetPx()) + (KFGeoFourProng.GetPy() * KFGeoFourProng.GetPy()));
    values[kVertexingLxyzProjected] = (dxQuadlet2PV * KFGeoFourProng.GetPx()) + (dyQuadlet2PV * KFGeoFourProng.GetPy()) + (dzQuadlet2PV * KFGeoFourProng.GetPz());
    values[kVertexingLxyzProjected] = values[kVertexingLxyzProjected] / std::sqrt((KFGeoFourProng.GetPx() * KFGeoFourProng.GetPx()) + (KFGeoFourProng.GetPy() * KFGeoFourProng.GetPy()) + (KFGeoFourProng.GetPz() * KFGeoFourProng.GetPz()));
    values[kVertexingTauxyProjected] = values[kVertexingLxyProjected] * KFGeoFourProng.GetMass() / (KFGeoFourProng.GetPt());
    values[kVertexingTauxyProjectedNs] = values[kVertexingTauxyProjected] / o2::constants::physics::LightSpeedCm2NS;
    values[kVertexingTauzProjected] = values[kVertexingLzProjected] * KFGeoFourProng.GetMass() / std::abs(KFGeoFourProng.GetPz());
    values[kKFChi2OverNDFGeo] = KFGeoFourProng.GetChi2() / KFGeoFourProng.GetNDF();
  }
}

//__________________________________________________________________
template <int candidateType, typename T1, typename T2>
void VarManager::FillQuadMC(T1 const& dilepton, T2 const& track1, T2 const& track2, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  double defaultDileptonMass = o2::constants::physics::MassJPsi;
  double hadronMass1 = o2::constants::physics::MassPionCharged;
  double hadronMass2 = o2::constants::physics::MassPionCharged;
  if (candidateType == kXtoJpsiPiPi || candidateType == kPsi2StoJpsiPiPi) {
    defaultDileptonMass = o2::constants::physics::MassJPsi;
    hadronMass1 = o2::constants::physics::MassPionCharged;
    hadronMass2 = o2::constants::physics::MassPionCharged;
  }

  ROOT::Math::PtEtaPhiMVector v1(dilepton.pt(), dilepton.eta(), dilepton.phi(), defaultDileptonMass);
  ROOT::Math::PtEtaPhiMVector v2(track1.pt(), track1.eta(), track1.phi(), hadronMass1);
  ROOT::Math::PtEtaPhiMVector v3(track2.pt(), track2.eta(), track2.phi(), hadronMass2);
  ROOT::Math::PtEtaPhiMVector v123 = v1 + v2 + v3;
  ROOT::Math::PtEtaPhiMVector v23 = v2 + v3;
  values[kQuadMass] = v123.M();
  values[kQuadDefaultDileptonMass] = v123.M();
  values[kQuadPt] = v123.Pt();
  values[kQuadEta] = v123.Eta();
  values[kQuadPhi] = v123.Phi();
  values[kQ] = v123.M() - defaultDileptonMass - v23.M();
  values[kDeltaR1] = ROOT::Math::VectorUtil::DeltaR(v1, v2);
  values[kDeltaR2] = ROOT::Math::VectorUtil::DeltaR(v1, v3);
  values[kDeltaR] = std::sqrt(std::pow(values[kDeltaR1], 2) + std::pow(values[kDeltaR2], 2));
  values[kDitrackMass] = v23.M();
  values[kDitrackPt] = v23.Pt();
}

//__________________________________________________________________
template <int pairType, typename T1, typename T2>
float VarManager::calculatePhiV(T1 const& t1, T2 const& t2)
{
  // cos(phiv) = w*a /|w||a|
  // with w = u x v
  // and  a = u x z / |u x z|   , unit vector perpendicular to v12 and z-direction (magnetic field)
  // u = v12 / |v12|            , the unit vector of v12
  // v = v1 x v2 / |v1 x v2|    , unit vector perpendicular to v1 and v2

  float m1 = o2::constants::physics::MassElectron;
  float m2 = o2::constants::physics::MassElectron;
  if constexpr (pairType == kDecayToMuMu) {
    m1 = o2::constants::physics::MassMuon;
    m2 = o2::constants::physics::MassMuon;
  }

  if constexpr (pairType == kDecayToPiPi) {
    m1 = o2::constants::physics::MassPionCharged;
    m2 = o2::constants::physics::MassPionCharged;
  }

  if constexpr (pairType == kDecayToPrPi) {
    m1 = o2::constants::physics::MassProton;
    m2 = o2::constants::physics::MassPionCharged;
  }

  if constexpr (pairType == kElectronMuon) {
    m2 = o2::constants::physics::MassMuon;
  }

  ROOT::Math::PtEtaPhiMVector v1(t1.pt(), t1.eta(), t1.phi(), m1);
  ROOT::Math::PtEtaPhiMVector v2(t2.pt(), t2.eta(), t2.phi(), m2);
  ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;

  float pairPhiV = NAN;
  float bz = fgMagField;

  bool swapTracks = false;
  if (v1.Pt() < v2.Pt()) { // ordering of track, pt1 > pt2
    ROOT::Math::PtEtaPhiMVector v3 = v1;
    v1 = v2;
    v2 = v3;
    swapTracks = true;
  }

  // momentum of e+ and e- in (ax,ay,az) axis. Note that az=0 by definition.
  // vector product of pep X pem
  float vpx = 0, vpy = 0, vpz = 0;
  if (t1.sign() * t2.sign() > 0) { // Like Sign
    if (!swapTracks) {
      if (bz * t1.sign() < 0) {
        vpx = v1.Py() * v2.Pz() - v1.Pz() * v2.Py();
        vpy = v1.Pz() * v2.Px() - v1.Px() * v2.Pz();
        vpz = v1.Px() * v2.Py() - v1.Py() * v2.Px();
      } else {
        vpx = v2.Py() * v1.Pz() - v2.Pz() * v1.Py();
        vpy = v2.Pz() * v1.Px() - v2.Px() * v1.Pz();
        vpz = v2.Px() * v1.Py() - v2.Py() * v1.Px();
      }
    } else { // swaped tracks
      if (bz * t2.sign() < 0) {
        vpx = v1.Py() * v2.Pz() - v1.Pz() * v2.Py();
        vpy = v1.Pz() * v2.Px() - v1.Px() * v2.Pz();
        vpz = v1.Px() * v2.Py() - v1.Py() * v2.Px();
      } else {
        vpx = v2.Py() * v1.Pz() - v2.Pz() * v1.Py();
        vpy = v2.Pz() * v1.Px() - v2.Px() * v1.Pz();
        vpz = v2.Px() * v1.Py() - v2.Py() * v1.Px();
      }
    }
  } else { // Unlike Sign
    if (!swapTracks) {
      if (bz * t1.sign() > 0) {
        vpx = v1.Py() * v2.Pz() - v1.Pz() * v2.Py();
        vpy = v1.Pz() * v2.Px() - v1.Px() * v2.Pz();
        vpz = v1.Px() * v2.Py() - v1.Py() * v2.Px();
      } else {
        vpx = v2.Py() * v1.Pz() - v2.Pz() * v1.Py();
        vpy = v2.Pz() * v1.Px() - v2.Px() * v1.Pz();
        vpz = v2.Px() * v1.Py() - v2.Py() * v1.Px();
      }
    } else { // swaped tracks
      if (bz * t2.sign() > 0) {
        vpx = v1.Py() * v2.Pz() - v1.Pz() * v2.Py();
        vpy = v1.Pz() * v2.Px() - v1.Px() * v2.Pz();
        vpz = v1.Px() * v2.Py() - v1.Py() * v2.Px();
      } else {
        vpx = v2.Py() * v1.Pz() - v2.Pz() * v1.Py();
        vpy = v2.Pz() * v1.Px() - v2.Px() * v1.Pz();
        vpz = v2.Px() * v1.Py() - v2.Py() * v1.Px();
      }
    }
  }

  // unit vector of pep X pem
  float vx = vpx / std::sqrt(vpx * vpx + vpy * vpy + vpz * vpz);
  float vy = vpy / std::sqrt(vpx * vpx + vpy * vpy + vpz * vpz);
  float vz = vpz / std::sqrt(vpx * vpx + vpy * vpy + vpz * vpz);

  float px = v12.Px();
  float py = v12.Py();
  float pz = v12.Pz();

  // unit vector of (pep+pem)
  float ux = px / std::sqrt(px * px + py * py + pz * pz);
  float uy = py / std::sqrt(px * px + py * py + pz * pz);
  float uz = pz / std::sqrt(px * px + py * py + pz * pz);
  float ax = uy / std::sqrt(ux * ux + uy * uy);
  float ay = -ux / std::sqrt(ux * ux + uy * uy);

  // The third axis defined by vector product (ux,uy,uz)X(vx,vy,vz)
  float wx = uy * vz - uz * vy;
  float wy = uz * vx - ux * vz;
  // by construction, (wx,wy,wz) must be a unit vector. Measure angle between (wx,wy,wz) and (ax,ay,0).
  // The angle between them should be small if the pair is conversion. This function then returns values close to pi!
  pairPhiV = std::acos(wx * ax + wy * ay); // phiv in [0,pi] //cosPhiV = wx * ax + wy * ay;
  return pairPhiV;
}

/// Fill BDT score values.
/// Supports binary (1 output) and multiclass (3 outputs) models.
template <typename T1>
void VarManager::FillBdtScore(T1 const& bdtScore, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  if (bdtScore.size() == o2::dqconstants::defaults::BdtSingleClassOutput) {
    values[kBdtBackground] = bdtScore[0];
  } else if (bdtScore.size() == o2::dqconstants::defaults::BdtMultiClassOutput) {
    values[kBdtBackground] = bdtScore[0];
    values[kBdtPrompt] = bdtScore[1];
    values[kBdtNonprompt] = bdtScore[2];
  } else {
    LOG(warning) << "Unexpected number of BDT outputs: " << bdtScore.size();
  }
}
//__________________________________________________________________
template <typename T1, typename T2>
float VarManager::LorentzTransformJpsihadroncosChi(const TString& Option, T1 const& v1, T2 const& v2)
{
  float value = o2::dqconstants::InvalidValueF;
  auto beta_v1 = v1.BoostToCM();
  ROOT::Math::Boost boostv1{beta_v1};
  auto v2_boost = boostv1(v2);
  auto p_v1_lab = v1.Vect();
  float p1_lab = p_v1_lab.R();
  if (Option == "coschi") {
    auto p_v2_boost = v2_boost.Vect();
    float p_boost = p_v2_boost.R();
    value = p_v2_boost.Dot(p_v1_lab) / (p1_lab * p_boost);
  } else if (Option == "costheta") {
    auto p_v2_lab = v2.Vect();
    float p2_lab = p_v2_lab.R();
    value = p_v1_lab.Dot(p_v2_lab) / (p1_lab * p2_lab);
  } else if (Option == "weight_boost") {
    value = v2_boost.E();
  }
  return value;
}

template <typename T1, typename T2, typename T3, typename T4, typename T5>
void VarManager::FillFIT(T1 const& bc, T2 const& bcs, T3 const& ft0s, T4 const& fv0as, T5 const& fdds, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  // Initialize FIT info structure
  upchelpers::FITInfo fitInfo{};
  udhelpers::getFITinfo(fitInfo, bc, bcs, ft0s, fv0as, fdds);

  // Fill FT0 information
  values[kAmplitudeFT0A] = fitInfo.ampFT0A;
  values[kAmplitudeFT0C] = fitInfo.ampFT0C;
  values[kAmplitudeFT0M] = values[kAmplitudeFT0A] + values[kAmplitudeFT0C];
  values[kTimeFT0A] = fitInfo.timeFT0A;
  values[kTimeFT0C] = fitInfo.timeFT0C;
  values[kTriggerMaskFT0] = static_cast<float>(fitInfo.triggerMaskFT0);
  values[kFT0OrA] = TESTBIT(fitInfo.triggerMaskFT0, o2::fit::Triggers::bitA);
  values[kFT0OrC] = TESTBIT(fitInfo.triggerMaskFT0, o2::fit::Triggers::bitC);
  const auto ft0Index = bc.ft0Id();
  if (ft0Index < 0 || ft0Index >= ft0s.size()) {
    values[kNFiredChannelsFT0A] = o2::dqconstants::InvalidIndex;
    values[kNFiredChannelsFT0C] = o2::dqconstants::InvalidIndex;
  } else {
    const auto ft0 = ft0s.iteratorAt(ft0Index);
    values[kNFiredChannelsFT0A] = ft0.channelA().size();
    values[kNFiredChannelsFT0C] = ft0.channelC().size();
  }
  // Fill FDD information
  values[kAmplitudeFDDA] = fitInfo.ampFDDA;
  values[kAmplitudeFDDC] = fitInfo.ampFDDC;
  values[kTimeFDDA] = fitInfo.timeFDDA;
  values[kTimeFDDC] = fitInfo.timeFDDC;
  values[kTriggerMaskFDD] = static_cast<float>(fitInfo.triggerMaskFDD);

  // Fill FV0A information
  values[kAmplitudeFV0A] = fitInfo.ampFV0A;
  values[kTimeFV0A] = fitInfo.timeFV0A;
  values[kTriggerMaskFV0A] = static_cast<float>(fitInfo.triggerMaskFV0A);
  const auto fv0aIndex = bc.fv0aId();
  if (fv0aIndex < 0 || fv0aIndex >= fv0as.size()) {
    values[kNFiredChannelsFV0A] = o2::dqconstants::InvalidIndex;
  } else {
    const auto fv0a = fv0as.iteratorAt(fv0aIndex);
    values[kNFiredChannelsFV0A] = fv0a.channel().size();
  }
  // Fill pileup flags
  values[kBBFT0Apf] = static_cast<float>(fitInfo.BBFT0Apf);
  values[kBGFT0Apf] = static_cast<float>(fitInfo.BGFT0Apf);
  values[kBBFT0Cpf] = static_cast<float>(fitInfo.BBFT0Cpf);
  values[kBGFT0Cpf] = static_cast<float>(fitInfo.BGFT0Cpf);
  values[kBBFV0Apf] = static_cast<float>(fitInfo.BBFV0Apf);
  values[kBGFV0Apf] = static_cast<float>(fitInfo.BGFV0Apf);
  values[kBBFDDApf] = static_cast<float>(fitInfo.BBFDDApf);
  values[kBGFDDApf] = static_cast<float>(fitInfo.BGFDDApf);
  values[kBBFDDCpf] = static_cast<float>(fitInfo.BBFDDCpf);
  values[kBGFDDCpf] = static_cast<float>(fitInfo.BGFDDCpf);
}

template <uint32_t fillMap, typename T>
void VarManager::FillEventAlice3(T const& event, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }
  if constexpr ((fillMap & CollisionTimestamp) > 0) {
    values[kTimestamp] = event.timestamp();
  }

  if constexpr ((fillMap & Collision) > 0) {
    values[kVtxX] = event.posX();
    values[kVtxY] = event.posY();
    values[kVtxZ] = event.posZ();
    values[kVtxNcontrib] = event.numContrib();
    values[kVtxCovXX] = event.covXX();
    values[kVtxCovXY] = event.covXY();
    values[kVtxCovXZ] = event.covXZ();
    values[kVtxCovYY] = event.covYY();
    values[kVtxCovYZ] = event.covYZ();
    values[kVtxCovZZ] = event.covZZ();
    values[kVtxChi2] = event.chi2();
    values[kCollisionTime] = event.collisionTime();
    values[kCollisionTimeRes] = event.collisionTimeRes();
    values[kCent] = event.centRun2V0M();
    values[kMultPV] = event.multNTracksPV();
    values[kMultPVeta1] = event.multNTracksPVeta1();
    values[kMultPVetaHalf] = event.multNTracksPVetaHalf();
    values[kMultGlobalTracks] = event.multNTracksGlobal();
    values[kMultGlobalTracksPV] = event.multNGlobalTracksPV();
  }

  if constexpr ((fillMap & ReducedEvent) > 0) {
    values[kRunNo] = o2::dqconstants::InvalidIndex;
    values[kVtxX] = event.posX();
    values[kVtxY] = event.posY();
    values[kVtxZ] = event.posZ();
    values[kVtxNcontrib] = event.numContrib();
    values[kCollisionTime] = event.collisionTime();
    values[kCollisionTimeRes] = event.collisionTimeRes();
    values[kCent] = event.centRun2V0M();
    values[kMultPV] = event.multNTracksPV();
    values[kMultPVeta1] = event.multNTracksPVeta1();
    values[kMultPVetaHalf] = event.multNTracksPVetaHalf();
    values[kMultGlobalTracks] = event.multNTracksGlobal();
    values[kMultGlobalTracksPV] = event.multNGlobalTracksPV();
  }
  if constexpr ((fillMap & ReducedEventVtxCov) > 0) {
    values[kVtxCovXX] = event.covXX();
    values[kVtxCovXY] = event.covXY();
    values[kVtxCovXZ] = event.covXZ();
    values[kVtxCovYY] = event.covYY();
    values[kVtxCovYZ] = event.covYZ();
    values[kVtxCovZZ] = event.covZZ();
    values[kVtxChi2] = event.chi2();
  }

  if constexpr ((fillMap & CollisionMC) > 0) {
    values[kMCEventGeneratorId] = event.generatorsID();
    values[kMCEventSubGeneratorId] = event.getSubGeneratorId();
    values[kMCVtxX] = event.posX();
    values[kMCVtxY] = event.posY();
    values[kMCVtxZ] = event.posZ();
    values[kMCEventTime] = event.t();
    values[kMCEventWeight] = event.weight();
    values[kMCEventImpParam] = event.impactParameter();
    values[kMultMCNParticlesAll] = event.multMC();
    values[kMultMCNParticlesEta25] = event.multMC25();
    values[kMultMCNParticlesEta125] = event.multMC125();
    values[kMultMCNParticlesEta09] = event.multMC09();
  }

  if constexpr ((fillMap & ReducedEventMC) > 0) {
    values[kMCEventGeneratorId] = event.generatorsID();
    values[kMCEventGeneratorId] = o2::dqconstants::InvalidValueF; // to be added in reduced events
    values[kMCVtxX] = event.mcPosX();
    values[kMCVtxY] = event.mcPosY();
    values[kMCVtxZ] = event.mcPosZ();
    values[kMCEventTime] = event.t();
    values[kMCEventWeight] = event.weight();
    values[kMCEventImpParam] = event.impactParameter();
    values[kMultMCNParticlesAll] = event.multMC();
    values[kMultMCNParticlesEta25] = event.multMC25();
    values[kMultMCNParticlesEta125] = event.multMC125();
    values[kMultMCNParticlesEta09] = event.multMC09();
  }
}

template <uint32_t fillMap, typename T>
void VarManager::FillTrackAlice3(T const& track, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  if constexpr ((fillMap & Track) > 0 || (fillMap & ReducedTrack) > 0) {
    values[kPt] = track.pt();
    values[kSignedPt] = track.pt() * track.sign();
    if (fgUsedVars[kP]) {
      values[kP] = track.p();
    }
    if (fgUsedVars[kPx]) {
      values[kPx] = track.px();
    }
    if (fgUsedVars[kPy]) {
      values[kPy] = track.py();
    }
    if (fgUsedVars[kPz]) {
      values[kPz] = track.pz();
    }
    if (fgUsedVars[kInvPt]) {
      values[kInvPt] = 1. / track.pt();
    }
    values[kEta] = track.eta();
    values[kPhi] = track.phi();
    values[kCharge] = track.sign();

    if (fgUsedVars[kPVContributor]) {
      values[kPVContributor] = static_cast<float>((track.flags() & o2::aod::track::PVContributor) > 0);
    }

    if (fgUsedVars[kITSClusterMap]) {
      values[kITSClusterMap] = track.itsClusterMap();
    }

    values[kIsReconstructed] = track.isReconstructed();
    values[kNSiliconHits] = track.nSiliconHits();
    values[kITSchi2] = track.itsChi2NCl();
  }

  // Quantities based on the barrel tables
  if constexpr ((fillMap & TrackExtra) > 0 || (fillMap & ReducedTrackBarrel) > 0) {

    values[kTrackLength] = track.length();

    if constexpr ((fillMap & ReducedTrackBarrel) > 0) {
      values[kTrackDCAxy] = track.dcaXY();
      values[kTrackDCAz] = track.dcaZ();
      if constexpr ((fillMap & ReducedTrackBarrelCov) > 0) {
        if (fgUsedVars[kTrackDCAsigXY]) {
          values[kTrackDCAsigXY] = track.dcaXY() / std::sqrt(track.cYY());
        }
        if (fgUsedVars[kTrackDCAsigZ]) {
          values[kTrackDCAsigZ] = track.dcaZ() / std::sqrt(track.cZZ());
        }
        if (fgUsedVars[kTrackDCAresXY]) {
          values[kTrackDCAresXY] = std::sqrt(track.cYY());
        }
        if (fgUsedVars[kTrackDCAresZ]) {
          values[kTrackDCAresZ] = std::sqrt(track.cZZ());
        }
      }
    }
  }

  // Quantities based on the barrel track selection table
  if constexpr ((fillMap & TrackDCA) > 0) {
    values[kTrackDCAxy] = track.dcaXY();
    values[kTrackDCAz] = track.dcaZ();
    if constexpr ((fillMap & TrackCov) > 0) {
      if (fgUsedVars[kTrackDCAsigXY]) {
        values[kTrackDCAsigXY] = track.dcaXY() / std::sqrt(track.cYY());
      }
      if (fgUsedVars[kTrackDCAsigZ]) {
        values[kTrackDCAsigZ] = track.dcaZ() / std::sqrt(track.cZZ());
      }
      if (fgUsedVars[kTrackDCAresXY]) {
        values[kTrackDCAresXY] = std::sqrt(track.cYY());
      }
      if (fgUsedVars[kTrackDCAresZ]) {
        values[kTrackDCAresZ] = std::sqrt(track.cZZ());
      }
    }
  }

  // Quantities based on the barrel covariance tables
  if constexpr ((fillMap & TrackCov) > 0 || (fillMap & ReducedTrackBarrelCov) > 0) {
    values[kTrackCYY] = track.cYY();
    values[kTrackCZZ] = track.cZZ();
    values[kTrackCSnpSnp] = track.cSnpSnp();
    values[kTrackCTglTgl] = track.cTglTgl();
    values[kTrackC1Pt21Pt2] = track.c1Pt21Pt2();
  }

  if constexpr ((fillMap & TrackPID) > 0 || (fillMap & ReducedTrackBarrelPID) > 0) {

    values[kHasRICHSig] = track.hasSig();
    values[kHasRICHSigInGas] = track.hasSigInGas();
    values[kHasRICHSigEl] = track.hasSigEl();
    values[kHasRICHSigMu] = track.hasSigMu();
    values[kHasRICHSigPi] = track.hasSigPi();
    values[kHasRICHSigKa] = track.hasSigKa();
    values[kHasRICHSigPr] = track.hasSigPr();
    values[kHasRICHSigDe] = track.hasSigDe();
    values[kHasRICHSigTr] = track.hasSigTr();
    values[kHasRICHSigHe3] = track.hasSigHe3();
    values[kHasRICHSigAl] = track.hasSigAl();
    values[kRICHnSigmaEl] = track.nSigmaElectronRich();
    values[kRICHnSigmaMu] = track.nSigmaMuonRich();
    values[kRICHnSigmaPi] = track.nSigmaPionRich();
    values[kRICHnSigmaKa] = track.nSigmaKaonRich();
    values[kRICHnSigmaPr] = track.nSigmaProtonRich();
    values[kRICHnSigmaDe] = track.nSigmaDeuteronRich();
    values[kRICHnSigmaTr] = track.nSigmaTritonRich();
    values[kRICHnSigmaHe3] = track.nSigmaHelium3Rich();
    values[kRICHnSigmaAl] = track.nSigmaAlphaRich();
    values[kTOFEventTime] = track.tofEventTime();
    values[kTOFEventTimeErr] = track.tofEventTimeErr();
    values[kiTOFBeta] = track.innerTOFTrackLengthReco() / (track.innerTOFTrackTimeReco() - track.tofEventTime()) * o2::constants::physics::invLightSpeedCm2PS;
    values[koTOFBeta] = track.outerTOFTrackLengthReco() / (track.outerTOFTrackTimeReco() - track.tofEventTime()) * o2::constants::physics::invLightSpeedCm2PS;
    values[kOuterTOFnSigmaEl] = track.nSigmaElectronOuterTOF();
    values[kOuterTOFnSigmaMu] = track.nSigmaMuonOuterTOF();
    values[kOuterTOFnSigmaPi] = track.nSigmaPionOuterTOF();
    values[kOuterTOFnSigmaKa] = track.nSigmaKaonOuterTOF();
    values[kOuterTOFnSigmaPr] = track.nSigmaProtonOuterTOF();
    values[kOuterTOFnSigmaDe] = track.nSigmaDeuteronOuterTOF();
    values[kOuterTOFnSigmaTr] = track.nSigmaTritonOuterTOF();
    values[kOuterTOFnSigmaHe3] = track.nSigmaHelium3OuterTOF();
    values[kOuterTOFnSigmaAl] = track.nSigmaAlphaOuterTOF();
    values[kInnerTOFnSigmaEl] = track.nSigmaElectronInnerTOF();
    values[kInnerTOFnSigmaMu] = track.nSigmaMuonInnerTOF();
    values[kInnerTOFnSigmaPi] = track.nSigmaPionInnerTOF();
    values[kInnerTOFnSigmaKa] = track.nSigmaKaonInnerTOF();
    values[kInnerTOFnSigmaPr] = track.nSigmaProtonInnerTOF();
    values[kInnerTOFnSigmaDe] = track.nSigmaDeuteronInnerTOF();
    values[kInnerTOFnSigmaTr] = track.nSigmaTritonInnerTOF();
    values[kInnerTOFnSigmaHe3] = track.nSigmaHelium3InnerTOF();
    values[kInnerTOFnSigmaAl] = track.nSigmaAlphaInnerTOF();

    auto GetPIDSeparation = [](float meanA, float sigmaA, float meanB, float sigmaB) {
      if (!std::isfinite(meanA) || !std::isfinite(meanB) || !std::isfinite(sigmaA) || !std::isfinite(sigmaB) || sigmaA <= 0.f || sigmaB <= 0.f) {
        return -1.f;
      }
      return std::abs(meanA - meanB) / std::max(sigmaA, sigmaB);
    };

    enum Species : std::size_t { El,
                                 Pi,
                                 Ka,
                                 Pr,
                                 NSpecies };
    constexpr std::array<double, NSpecies> Masses{o2::constants::physics::MassElectron, o2::constants::physics::MassPionCharged, o2::constants::physics::MassKaonCharged, o2::constants::physics::MassProton};

    const double momentum = track.p();
    const double innerLengthCm = track.innerTOFTrackLengthReco();
    const double outerLengthCm = track.outerTOFTrackLengthReco();

    const std::array<bool, NSpecies> richHypothesisValid{track.hasSigEl(), track.hasSigPi(), track.hasSigKa(), track.hasSigPr()};

    constexpr double InvalidMean = std::numeric_limits<double>::quiet_NaN();
    std::array<double, NSpecies> innerMeanPs, outerMeanPs, richMeanRad;
    innerMeanPs.fill(InvalidMean);
    outerMeanPs.fill(InvalidMean);
    richMeanRad.fill(InvalidMean);

    const float eventTimeErrPs = track.tofEventTimeErr();

    const auto tofSigmaPs = [eventTimeErrPs](float detectorResolutionPs) {
      if (!std::isfinite(eventTimeErrPs) || eventTimeErrPs < 0.f) {
        return std::numeric_limits<float>::quiet_NaN();
      }
      return std::hypot(detectorResolutionPs, eventTimeErrPs);
    };

    const float innerSigmaPs = tofSigmaPs(o2::dqconstants::defaults::TOFResolutionPs);
    const float outerSigmaPs = tofSigmaPs(o2::dqconstants::defaults::TOFResolutionPs);

    if (std::isfinite(momentum) && momentum > 0.) {
      for (std::size_t h = 0; h < NSpecies; ++h) {
        const double invBeta = std::hypot(1., Masses[h] / momentum);

        if (std::isfinite(innerLengthCm) && innerLengthCm > 0.) {
          innerMeanPs[h] = innerLengthCm * o2::constants::physics::invLightSpeedCm2PS * invBeta;
        }
        if (std::isfinite(outerLengthCm) && outerLengthCm > 0.) {
          outerMeanPs[h] = outerLengthCm * o2::constants::physics::invLightSpeedCm2PS * invBeta;
        }

        if (track.hasSig() && richHypothesisValid[h] && std::isfinite(o2::dqconstants::defaults::AerogelIndex) && o2::dqconstants::defaults::AerogelIndex > invBeta) {
          richMeanRad[h] = std::acos(invBeta / o2::dqconstants::defaults::AerogelIndex);
        }
      }
    }

    const auto fillSeparation = [&](Species a, Species b, int innerVar, int outerVar, int richVar) {
      values[innerVar] = GetPIDSeparation(innerMeanPs[a], innerSigmaPs, innerMeanPs[b], innerSigmaPs);
      values[outerVar] = GetPIDSeparation(outerMeanPs[a], outerSigmaPs, outerMeanPs[b], outerSigmaPs);
      values[richVar] = GetPIDSeparation(richMeanRad[a], o2::dqconstants::defaults::RichSigmaRad, richMeanRad[b], o2::dqconstants::defaults::RichSigmaRad);
    };

    fillSeparation(Ka, Pi, kInnerTOFSeparationKPi, kOuterTOFSeparationKPi, kRICHSeparationKPi);
    fillSeparation(Ka, Pr, kInnerTOFSeparationKPr, kOuterTOFSeparationKPr, kRICHSeparationKPr);
    fillSeparation(Ka, El, kInnerTOFSeparationKEl, kOuterTOFSeparationKEl, kRICHSeparationKEl);
    fillSeparation(Pi, Pr, kInnerTOFSeparationPiPr, kOuterTOFSeparationPiPr, kRICHSeparationPiPr);
    fillSeparation(Pi, El, kInnerTOFSeparationPiEl, kOuterTOFSeparationPiEl, kRICHSeparationPiEl);
    fillSeparation(Pr, El, kInnerTOFSeparationPrEl, kOuterTOFSeparationPrEl, kRICHSeparationPrEl);
  }

  // Quantities based on the pair table(s)
  if constexpr ((fillMap & Pair) > 0) {
    values[kMass] = track.mass();
    ROOT::Math::PtEtaPhiMVector vpair(track.pt(), track.eta(), track.phi(), track.mass());
    values[kRap] = vpair.Rapidity();
  }

  // Derived quantities which can be computed based on already filled variables
  FillTrackDerived(values);
}

template <int pairType, uint32_t fillMap, typename T1, typename T2>
void VarManager::FillPairAlice3(T1 const& t1, T2 const& t2, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  float m1 = o2::constants::physics::MassElectron;
  float m2 = o2::constants::physics::MassElectron;

  if constexpr (pairType == kDecayToPiPi) {
    m1 = o2::constants::physics::MassPionCharged;
    m2 = o2::constants::physics::MassPionCharged;
  }

if constexpr (pairType == kDecayToPrPi) {
    m1 = o2::constants::physics::MassProton;
    m2 = o2::constants::physics::MassPionCharged;
  }

  if constexpr (pairType == kDecayToKPi) {
    m1 = o2::constants::physics::MassKaonCharged;
    m2 = o2::constants::physics::MassPionCharged;
  }

  values[kCharge] = t1.sign() + t2.sign();
  values[kCharge1] = t1.sign();
  values[kCharge2] = t2.sign();
  ROOT::Math::PtEtaPhiMVector v1(t1.pt(), t1.eta(), t1.phi(), m1);
  ROOT::Math::PtEtaPhiMVector v2(t2.pt(), t2.eta(), t2.phi(), m2);
  ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;
  values[kMass] = v12.M();
  values[kPt] = v12.Pt();
  values[kEta] = v12.Eta();
  values[kPhi] = RecoDecay::constrainAngle(v12.Phi());
  values[kRap] = -v12.Rapidity();
  double Ptot1 = std::sqrt(v1.Px() * v1.Px() + v1.Py() * v1.Py() + v1.Pz() * v1.Pz());
  double Ptot2 = std::sqrt(v2.Px() * v2.Px() + v2.Py() * v2.Py() + v2.Pz() * v2.Pz());
  values[kDeltaPtotTracks] = Ptot1 - Ptot2;

  values[kPt1] = t1.pt();
  values[kP1] = t1.p();
  values[kEta1] = t1.eta();
  values[kPhi1] = t1.phi();
  values[kPt2] = t2.pt();
  values[kP2] = t2.p();
  values[kEta2] = t2.eta();
  values[kPhi2] = t2.phi();

  if (fgUsedVars[kOpeningAngle]) {
    double scalar = v1.Px() * v2.Px() + v1.Py() * v2.Py() + v1.Pz() * v2.Pz();
    double Ptot12 = Ptot1 * Ptot2;
    if (Ptot12 <= 0) {
      values[kOpeningAngle] = 0.;
    } else {
      double arg = scalar / Ptot12;
      if (arg > 1.) {
        arg = 1.;
      }
      if (arg < o2::dqconstants::InvalidIndex) {
        arg = o2::dqconstants::InvalidIndex;
      }
      values[kOpeningAngle] = std::acos(arg);
    }
  }

  ROOT::Math::Boost boostv12{v12.BoostToCM()};
  ROOT::Math::XYZVectorF v1_CM{(boostv12(v1).Vect()).Unit()};
  ROOT::Math::XYZVectorF v2_CM{(boostv12(v2).Vect()).Unit()};
  // using positive sign convention for the first track
  ROOT::Math::XYZVectorF v_CM = (t1.sign() > 0 ? v1_CM : v2_CM);

  ROOT::Math::XYZVectorF zaxis_HE{(v12.Vect()).Unit()};
  values[kCosThetaHE] = zaxis_HE.Dot(v_CM);

  if constexpr (pairType == kDecayToKPi) {
    if constexpr ((fillMap & TrackDCA) > 0 || (fillMap & ReducedTrackBarrel) > 0) {
      values[kDCAxy1] = t1.dcaXY();
      values[kDCAxy2] = t2.dcaXY();
      values[kDCATrackProd] = (t1.dcaXY() * 1e4) * (t2.dcaXY() * 1e4); // convert to mu m^2
    }
  }
}

template <typename M, typename T>
void VarManager::FillResolutions(M const& mcTrack, T const& track, float* values)
{
  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  values[kDeltaPt] = track.pt() - mcTrack.pt();
  values[kPtResolution] = (track.pt() - mcTrack.pt()) / mcTrack.pt();

  values[kEtaResolution] = track.eta() - mcTrack.eta();
}

template <int pairType, uint32_t collFillMap, uint32_t fillMap, typename C, typename T>
void VarManager::FillPairVertexingAlice3(C const& collision, T const& t1, T const& t2, bool propToSV, float* values)
{
  // check at compile time that the event and cov matrix have the cov matrix
  constexpr bool EventHasVtxCov = ((collFillMap & Collision) > 0 || (collFillMap & ReducedEventVtxCov) > 0);
  constexpr bool TrackHasCov = ((fillMap & TrackCov) > 0 || (fillMap & ReducedTrackBarrelCov) > 0);

  if (!values) {
    values = static_cast<float*>(fgValues);
  }
  float m1 = o2::constants::physics::MassElectron;
  float m2 = o2::constants::physics::MassElectron;
  if constexpr (pairType == kDecayToKPi) {
    m1 = o2::constants::physics::MassKaonCharged;
    m2 = o2::constants::physics::MassPionCharged;
  }
  ROOT::Math::PtEtaPhiMVector v1(t1.pt(), t1.eta(), t1.phi(), m1);
  ROOT::Math::PtEtaPhiMVector v2(t2.pt(), t2.eta(), t2.phi(), m2);
  ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;

  values[kUsedKF] = static_cast<float>(fgUsedKF);
  if (!fgUsedKF) {
    int procCode = 0;

    // TODO: use trackUtilities functions to initialize the various matrices to avoid code duplication
    // auto pars1 = getTrackParCov(t1);
    // auto pars2 = getTrackParCov(t2);
    // We need to hide the cov data members from the cases when no cov table is provided
    if constexpr ((pairType == kDecayToEE || pairType == kDecayToKPi) && TrackHasCov) {
      std::array<float, o2::dqconstants::defaults::NumTrkCovParsNoX> t1pars = {t1.y(), t1.z(), t1.snp(), t1.tgl(), t1.signed1Pt()};
      std::array<float, o2::dqconstants::defaults::TrkCovEntriesNoX> t1covs = {t1.cYY(), t1.cZY(), t1.cZZ(), t1.cSnpY(), t1.cSnpZ(),
                                                                               t1.cSnpSnp(), t1.cTglY(), t1.cTglZ(), t1.cTglSnp(), t1.cTglTgl(),
                                                                               t1.c1PtY(), t1.c1PtZ(), t1.c1PtSnp(), t1.c1PtTgl(), t1.c1Pt21Pt2()};
      o2::track::TrackParCov pars1{t1.x(), t1.alpha(), t1pars, t1covs};
      std::array<float, o2::dqconstants::defaults::NumTrkCovParsNoX> t2pars = {t2.y(), t2.z(), t2.snp(), t2.tgl(), t2.signed1Pt()};
      std::array<float, o2::dqconstants::defaults::TrkCovEntriesNoX> t2covs = {t2.cYY(), t2.cZY(), t2.cZZ(), t2.cSnpY(), t2.cSnpZ(),
                                                                               t2.cSnpSnp(), t2.cTglY(), t2.cTglZ(), t2.cTglSnp(), t2.cTglTgl(),
                                                                               t2.c1PtY(), t2.c1PtZ(), t2.c1PtSnp(), t2.c1PtTgl(), t2.c1Pt21Pt2()};
      o2::track::TrackParCov pars2{t2.x(), t2.alpha(), t2pars, t2covs};
      procCode = fgFitterTwoProngBarrel.process(pars1, pars2);
    } else {
      return;
    }

    values[kVertexingProcCode] = procCode;
    if (o2::dqconstants::IsProcCodeInvalid(procCode)) {
      // TODO: set the other variables to appropriate values and return
      values[kVertexingChi2PCA] = o2::dqconstants::InvalidValueF;
      values[kVertexingLxy] = o2::dqconstants::InvalidValueF;
      values[kVertexingLxyz] = o2::dqconstants::InvalidValueF;
      values[kVertexingLz] = o2::dqconstants::InvalidValueF;
      values[kVertexingLxyErr] = o2::dqconstants::InvalidValueF;
      values[kVertexingLxyzErr] = o2::dqconstants::InvalidValueF;
      values[kVertexingLzErr] = o2::dqconstants::InvalidValueF;

      values[kVertexingTauxy] = o2::dqconstants::InvalidValueF;
      values[kVertexingTauz] = o2::dqconstants::InvalidValueF;
      values[kVertexingTauxyErr] = o2::dqconstants::InvalidValueF;
      values[kVertexingTauzErr] = o2::dqconstants::InvalidValueF;
      values[kVertexingPz] = o2::dqconstants::InvalidValueF;
      values[kVertexingSV] = o2::dqconstants::InvalidValueF;

      return;
    }

    Vec3D secondaryVertex;
    o2::dataformats::VertexBase primaryVertexNew;

    if constexpr (EventHasVtxCov) {

      std::array<float, o2::dqconstants::defaults::NumTrkCovPars> covMatrixPCA{};
      // get track impact parameters
      // This modifies track momenta!
      o2::math_utils::Point3D<float> vtxXYZ(collision.posX(), collision.posY(), collision.posZ());
      std::array<float, o2::dqconstants::defaults::NumTrkCovPars> vtxCov{collision.covXX(), collision.covXY(), collision.covYY(), collision.covXZ(), collision.covYZ(), collision.covZZ()};
      o2::dataformats::VertexBase primaryVertex = {vtxXYZ, vtxCov};
      // auto primaryVertex = getPrimaryVertex(collision);
      auto covMatrixPV = primaryVertex.getCov();

      if constexpr ((pairType == kDecayToEE || pairType == kDecayToKPi) && TrackHasCov) {
        secondaryVertex = fgFitterTwoProngBarrel.getPCACandidate();
        // printf("secVtx (first) %f %f  %f \n",secondaryVertex[0],secondaryVertex[1],secondaryVertex[2]);
        covMatrixPCA = fgFitterTwoProngBarrel.calcPCACovMatrixFlat();
        auto chi2PCA = fgFitterTwoProngBarrel.getChi2AtPCACandidate();
        auto trackParVar0 = fgFitterTwoProngBarrel.getTrack(0);
        auto trackParVar1 = fgFitterTwoProngBarrel.getTrack(1);
        values[kVertexingChi2PCA] = chi2PCA;
        v1 = {trackParVar0.getPt(), trackParVar0.getEta(), trackParVar0.getPhi(), m1};
        v2 = {trackParVar1.getPt(), trackParVar1.getEta(), trackParVar1.getPhi(), m2};
        v12 = v1 + v2;

        const auto pos1 = trackParVar0.getXYZGlo();
        const auto pos2 = trackParVar1.getXYZGlo();

        const double dx = pos1.X() - pos2.X();
        const double dy = pos1.Y() - pos2.Y();
        const double dz = pos1.Z() - pos2.Z();

        values[kDCADaughters] = std::sqrt(dx * dx + dy * dy + dz * dz);
      }

      double phi = std::atan2(secondaryVertex[1] - collision.posY(), secondaryVertex[0] - collision.posX());
      double theta = std::atan2(secondaryVertex[2] - collision.posZ(),
                                std::sqrt((secondaryVertex[0] - collision.posX()) * (secondaryVertex[0] - collision.posX()) +
                                          (secondaryVertex[1] - collision.posY()) * (secondaryVertex[1] - collision.posY())));

      values[kVertexingLxyzErr] = std::sqrt(getRotatedCovMatrixXX(covMatrixPV, phi, theta) + getRotatedCovMatrixXX(covMatrixPCA, phi, theta));
      values[kVertexingLxyErr] = std::sqrt(getRotatedCovMatrixXX(covMatrixPV, phi, 0.) + getRotatedCovMatrixXX(covMatrixPCA, phi, 0.));
      values[kVertexingLzErr] = std::sqrt(getRotatedCovMatrixXX(covMatrixPV, 0, theta) + getRotatedCovMatrixXX(covMatrixPCA, 0, theta));

      values[kVertexingLxy] = (collision.posX() - secondaryVertex[0]) * (collision.posX() - secondaryVertex[0]) +
                              (collision.posY() - secondaryVertex[1]) * (collision.posY() - secondaryVertex[1]);
      values[kVertexingLz] = (collision.posZ() - secondaryVertex[2]) * (collision.posZ() - secondaryVertex[2]);
      values[kVertexingLxyz] = values[kVertexingLxy] + values[kVertexingLz];
      values[kVertexingLxy] = std::sqrt(values[kVertexingLxy]);
      values[kVertexingLz] = std::sqrt(values[kVertexingLz]);
      values[kVertexingLxyz] = std::sqrt(values[kVertexingLxyz]);

      values[kVertexingTauz] = (collision.posZ() - secondaryVertex[2]) * v12.M() / (std::abs(v12.Pz()) * o2::constants::physics::LightSpeedCm2NS);
      values[kVertexingTauxy] = values[kVertexingLxy] * v12.M() / (v12.Pt() * o2::constants::physics::LightSpeedCm2NS);

      values[kVertexingPz] = std::abs(v12.Pz());
      values[kVertexingSV] = secondaryVertex[2];

      values[kVertexingTauzErr] = values[kVertexingLzErr] * v12.M() / (std::abs(v12.Pz()) * o2::constants::physics::LightSpeedCm2NS);
      values[kVertexingTauxyErr] = values[kVertexingLxyErr] * v12.M() / (v12.Pt() * o2::constants::physics::LightSpeedCm2NS);

      values[kCosPointingAngle] = ((secondaryVertex[0] - collision.posX()) * v12.Px() +
                                   (secondaryVertex[1] - collision.posY()) * v12.Py() +
                                   (secondaryVertex[2] - collision.posZ()) * v12.Pz()) /
                                  (v12.P() * values[VarManager::kVertexingLxyz]);

      values[kVertexingImpactParameter] = values[kVertexingLxyz] * std::sqrt(std::max(0.0f, 1.0f - values[kCosPointingAngle] * values[kCosPointingAngle]));

      double t1Component = 1.0 / (1.0 + std::pow(m1 / t1.p(), 2));
      double t2Component = 1.0 / (1.0 + std::pow(m2 / t2.p(), 2));

      double multipleScatteringContribution = 2 * std::pow(o2::dqconstants::defaults::multipleScatteringResLimit, 2);
      double trackResContribution = 2 * std::pow(o2::dqconstants::defaults::trackResolutionResLimit / v12.Pt(), 2) * (1.0 / (t1Component + t2Component));

      values[kDCAResolution] = 1.e-4 * std::sqrt(multipleScatteringContribution + trackResContribution);
      values[kDCASignificance] = values[kVertexingImpactParameter] / values[kDCAResolution];

      // Decay length defined as in Run 2
      values[kVertexingLzProjected] = ((secondaryVertex[2] - collision.posZ()) * v12.Pz()) / std::sqrt(v12.Pz() * v12.Pz());
      values[kVertexingLxyProjected] = ((secondaryVertex[0] - collision.posX()) * v12.Px()) + ((secondaryVertex[1] - collision.posY()) * v12.Py());
      values[kVertexingLxyProjected] = values[kVertexingLxyProjected] / std::sqrt((v12.Px() * v12.Px()) + (v12.Py() * v12.Py()));
      values[kVertexingLxyzProjected] = ((secondaryVertex[0] - collision.posX()) * v12.Px()) + ((secondaryVertex[1] - collision.posY()) * v12.Py()) + ((secondaryVertex[2] - collision.posZ()) * v12.Pz());
      values[kVertexingLxyzProjected] = values[kVertexingLxyzProjected] / std::sqrt((v12.Px() * v12.Px()) + (v12.Py() * v12.Py()) + (v12.Pz() * v12.Pz()));
      if (fgPVrecalKF) {
        values[kVertexingLxyProjectedRecalculatePV] = (secondaryVertex[0] - primaryVertexNew.getX()) * v12.Px() + (secondaryVertex[1] - primaryVertexNew.getY()) * v12.Py();
        values[kVertexingLxyProjectedRecalculatePV] = values[kVertexingLxyProjectedRecalculatePV] / v12.Pt();
      }
      values[kVertexingTauxyProjected] = values[kVertexingLxyProjected] * v12.M() / (v12.Pt());
      values[kVertexingTauxyProjectedPoleJPsiMass] = values[kVertexingLxyProjected] * o2::constants::physics::MassJPsi / (v12.Pt());
      values[kVertexingTauxyProjectedNs] = values[kVertexingTauxyProjected] / o2::constants::physics::LightSpeedCm2NS;
      if (fgPVrecalKF) {
        values[kVertexingTauxyProjectedPoleJPsiMassRecalculatePV] = values[kVertexingLxyProjectedRecalculatePV] * o2::constants::physics::MassJPsi / (v12.Pt());
      }
      values[kVertexingTauzProjected] = values[kVertexingLzProjected] * v12.M() / std::abs(v12.Pz());
      values[kVertexingTauxyzProjected] = values[kVertexingLxyzProjected] * v12.M() / (v12.P());
    }
  }
  if (propToSV) {
    values[kMass] = v12.M();
    values[kPt] = v12.Pt();
    values[kEta] = v12.Eta();
    values[kPhi] = RecoDecay::constrainAngle(v12.Phi());
  } else {
    values[kPt1] = t1.pt();
    values[kEta1] = t1.eta();
    values[kPhi1] = t1.phi();

    values[kPt2] = t2.pt();
    values[kEta2] = t2.eta();
    values[kPhi2] = t2.phi();
  }
}

template <uint32_t collFillMap, uint32_t fillMap, typename C, typename T>
void VarManager::FillTripletVertexingALICE3(C const& collision, T const& t1, T const& t2, T const& t3, VarManager::PairCandidateType tripletType, float* values)
{
  // TODO: Vertexing error variables
  constexpr bool EventHasVtxCov = ((collFillMap & Collision) > 0 || (collFillMap & ReducedEventVtxCov) > 0);
  constexpr bool TrackHasCov = ((fillMap & ReducedTrackBarrelCov) > 0);

  if (!values) {
    values = static_cast<float*>(fgValues);
  }

  float m1 = o2::constants::physics::MassKaonCharged;
  float m2 = o2::constants::physics::MassPionCharged;
  float m3 = o2::constants::physics::MassPionCharged;

  if (tripletType == kTripleCandidateToKPiPi) {
    m1 = o2::constants::physics::MassKaonCharged;
    m2 = o2::constants::physics::MassPionCharged;
    m3 = o2::constants::physics::MassPionCharged;
  }
  if (tripletType == kTripleCandidateToPKPi) {
    m1 = o2::constants::physics::MassProton;
    m2 = o2::constants::physics::MassKaonCharged;
    m3 = o2::constants::physics::MassPionCharged;
  }
  ROOT::Math::PtEtaPhiMVector v1(t1.pt(), t1.eta(), t1.phi(), m1);
  ROOT::Math::PtEtaPhiMVector v2(t2.pt(), t2.eta(), t2.phi(), m2);
  ROOT::Math::PtEtaPhiMVector v3(t3.pt(), t3.eta(), t3.phi(), m3);
  ROOT::Math::PtEtaPhiMVector v123 = v1 + v2 + v3;

  int procCode = 0;

  if (TrackHasCov) {
    std::array<float, o2::dqconstants::defaults::NumTrkCovParsNoX> t1pars = {t1.y(), t1.z(), t1.snp(), t1.tgl(), t1.signed1Pt()};
    std::array<float, o2::dqconstants::defaults::TrkCovEntriesNoX> t1covs = {t1.cYY(), t1.cZY(), t1.cZZ(), t1.cSnpY(), t1.cSnpZ(),
                                                                             t1.cSnpSnp(), t1.cTglY(), t1.cTglZ(), t1.cTglSnp(), t1.cTglTgl(),
                                                                             t1.c1PtY(), t1.c1PtZ(), t1.c1PtSnp(), t1.c1PtTgl(), t1.c1Pt21Pt2()};
    o2::track::TrackParCov pars1{t1.x(), t1.alpha(), t1pars, t1covs};
    std::array<float, o2::dqconstants::defaults::NumTrkCovParsNoX> t2pars = {t2.y(), t2.z(), t2.snp(), t2.tgl(), t2.signed1Pt()};
    std::array<float, o2::dqconstants::defaults::TrkCovEntriesNoX> t2covs = {t2.cYY(), t2.cZY(), t2.cZZ(), t2.cSnpY(), t2.cSnpZ(),
                                                                             t2.cSnpSnp(), t2.cTglY(), t2.cTglZ(), t2.cTglSnp(), t2.cTglTgl(),
                                                                             t2.c1PtY(), t2.c1PtZ(), t2.c1PtSnp(), t2.c1PtTgl(), t2.c1Pt21Pt2()};
    o2::track::TrackParCov pars2{t2.x(), t2.alpha(), t2pars, t2covs};
    std::array<float, o2::dqconstants::defaults::NumTrkCovParsNoX> t3pars = {t3.y(), t3.z(), t3.snp(), t3.tgl(), t3.signed1Pt()};
    std::array<float, o2::dqconstants::defaults::TrkCovEntriesNoX> t3covs = {t3.cYY(), t3.cZY(), t3.cZZ(), t3.cSnpY(), t3.cSnpZ(),
                                                                             t3.cSnpSnp(), t3.cTglY(), t3.cTglZ(), t3.cTglSnp(), t3.cTglTgl(),
                                                                             t3.c1PtY(), t3.c1PtZ(), t3.c1PtSnp(), t3.c1PtTgl(), t3.c1Pt21Pt2()};
    o2::track::TrackParCov pars3{t3.x(), t3.alpha(), t3pars, t3covs};
    procCode = VarManager::fgFitterThreeProngBarrel.process(pars1, pars2, pars3);
  } else {
    return;
  }

  values[VarManager::kVertexingProcCode] = procCode;
  if (o2::dqconstants::IsProcCodeInvalid(procCode)) {
    // TODO: set the other variables to appropriate values and return
    values[kVertexingChi2PCA] = o2::dqconstants::InvalidValueF;
    values[kVertexingLxy] = o2::dqconstants::InvalidValueF;
    values[kVertexingLxyz] = o2::dqconstants::InvalidValueF;
    values[kVertexingLz] = o2::dqconstants::InvalidValueF;
    values[kVertexingLxyErr] = o2::dqconstants::InvalidValueF;
    values[kVertexingLxyzErr] = o2::dqconstants::InvalidValueF;
    values[kVertexingLzErr] = o2::dqconstants::InvalidValueF;

    values[kVertexingTauxy] = o2::dqconstants::InvalidValueF;
    values[kVertexingTauz] = o2::dqconstants::InvalidValueF;
    values[kVertexingTauxyErr] = o2::dqconstants::InvalidValueF;
    values[kVertexingTauzErr] = o2::dqconstants::InvalidValueF;

    values[kVertexingLzProjected] = o2::dqconstants::InvalidValueF;
    values[kVertexingLxyProjected] = o2::dqconstants::InvalidValueF;
    values[kVertexingLxyzProjected] = o2::dqconstants::InvalidValueF;
    values[kVertexingTauzProjected] = o2::dqconstants::InvalidValueF;
    values[kVertexingTauxyProjected] = o2::dqconstants::InvalidValueF;
    values[kVertexingTauxyzProjected] = o2::dqconstants::InvalidValueF;

    return;
  }

  Vec3D secondaryVertex;

  if constexpr (EventHasVtxCov) {
    secondaryVertex = fgFitterThreeProngBarrel.getPCACandidate();

    std::array<float, o2::dqconstants::defaults::NumTrkCovPars> covMatrixPCA = fgFitterThreeProngBarrel.calcPCACovMatrixFlat();

    o2::math_utils::Point3D<float> vtxXYZ(collision.posX(), collision.posY(), collision.posZ());
    std::array<float, o2::dqconstants::defaults::NumTrkCovPars> vtxCov{collision.covXX(), collision.covXY(), collision.covYY(), collision.covXZ(), collision.covYZ(), collision.covZZ()};
    o2::dataformats::VertexBase primaryVertex = {vtxXYZ, vtxCov};
    auto covMatrixPV = primaryVertex.getCov();

    if (fgUsedVars[kVertexingChi2PCA]) {
      auto chi2PCA = fgFitterThreeProngBarrel.getChi2AtPCACandidate();
      values[VarManager::kVertexingChi2PCA] = chi2PCA;
    }

    double phi = std::atan2(secondaryVertex[1] - collision.posY(), secondaryVertex[0] - collision.posX());
    double theta = std::atan2(secondaryVertex[2] - collision.posZ(),
                              std::sqrt((secondaryVertex[0] - collision.posX()) * (secondaryVertex[0] - collision.posX()) +
                                        (secondaryVertex[1] - collision.posY()) * (secondaryVertex[1] - collision.posY())));

    values[kVertexingLxy] = (collision.posX() - secondaryVertex[0]) * (collision.posX() - secondaryVertex[0]) +
                            (collision.posY() - secondaryVertex[1]) * (collision.posY() - secondaryVertex[1]);
    values[kVertexingLz] = (collision.posZ() - secondaryVertex[2]) * (collision.posZ() - secondaryVertex[2]);
    values[kVertexingLxyz] = values[kVertexingLxy] + values[kVertexingLz];
    values[kVertexingLxy] = std::sqrt(values[kVertexingLxy]);
    values[kVertexingLz] = std::sqrt(values[kVertexingLz]);
    values[kVertexingLxyz] = std::sqrt(values[kVertexingLxyz]);

    values[kVertexingLxyzErr] = std::sqrt(getRotatedCovMatrixXX(covMatrixPV, phi, theta) + getRotatedCovMatrixXX(covMatrixPCA, phi, theta));
    values[kVertexingLxyErr] = std::sqrt(getRotatedCovMatrixXX(covMatrixPV, phi, 0.) + getRotatedCovMatrixXX(covMatrixPCA, phi, 0.));
    values[kVertexingLzErr] = std::sqrt(getRotatedCovMatrixXX(covMatrixPV, 0, theta) + getRotatedCovMatrixXX(covMatrixPCA, 0, theta));

    values[kVertexingTauz] = (collision.posZ() - secondaryVertex[2]) * v123.M() / (std::abs(v123.Pz()) * o2::constants::physics::LightSpeedCm2NS);
    values[kVertexingTauxy] = values[kVertexingLxy] * v123.M() / (v123.Pt() * o2::constants::physics::LightSpeedCm2NS);

    values[kVertexingTauzErr] = values[kVertexingLzErr] * v123.M() / (std::abs(v123.Pz()) * o2::constants::physics::LightSpeedCm2NS);
    values[kVertexingTauxyErr] = values[kVertexingLxyErr] * v123.M() / (v123.Pt() * o2::constants::physics::LightSpeedCm2NS);

    values[kCosPointingAngle] = ((secondaryVertex[0] - collision.posX()) * v123.Px() +
                                 (secondaryVertex[1] - collision.posY()) * v123.Py() +
                                 (secondaryVertex[2] - collision.posZ()) * v123.Pz()) /
                                (v123.P() * values[VarManager::kVertexingLxyz]);

    values[kVertexingImpactParameter] = values[kVertexingLxyz] * std::sqrt(std::max(0.0f, 1.0f - values[kCosPointingAngle] * values[kCosPointingAngle]));

    double t1Component = 1.0 / (1.0 + std::pow(m1 / t1.p(), 2));
    double t2Component = 1.0 / (1.0 + std::pow(m2 / t2.p(), 2));
    double t3Component = 1.0 / (1.0 + std::pow(m3 / t3.p(), 2));

    double multipleScatteringContribution = 2 * std::pow(o2::dqconstants::defaults::multipleScatteringResLimit, 2);
    double trackResContribution = 2 * std::pow(o2::dqconstants::defaults::trackResolutionResLimit / v123.Pt(), 2) * (1.0 / (t1Component + t2Component + t3Component));

    values[kDCAResolution] = 1.e-4 * std::sqrt(multipleScatteringContribution + trackResContribution);
    values[kDCASignificance] = values[kVertexingImpactParameter] / values[kDCAResolution];

    // run 2 definitions: Decay length projected onto the momentum vector of the candidate
    values[kVertexingLzProjected] = (secondaryVertex[2] - collision.posZ()) * v123.Pz();
    values[kVertexingLzProjected] = values[kVertexingLzProjected] / std::sqrt(v123.Pz() * v123.Pz());
    values[kVertexingLxyProjected] = ((secondaryVertex[0] - collision.posX()) * v123.Px()) + ((secondaryVertex[1] - collision.posY()) * v123.Py());
    values[kVertexingLxyProjected] = values[kVertexingLxyProjected] / std::sqrt((v123.Px() * v123.Px()) + (v123.Py() * v123.Py()));
    values[kVertexingLxyzProjected] = ((secondaryVertex[0] - collision.posX()) * v123.Px()) + ((secondaryVertex[1] - collision.posY()) * v123.Py()) + ((secondaryVertex[2] - collision.posZ()) * v123.Pz());
    values[kVertexingLxyzProjected] = values[kVertexingLxyzProjected] / std::sqrt((v123.Px() * v123.Px()) + (v123.Py() * v123.Py()) + (v123.Pz() * v123.Pz()));

    values[kVertexingTauzProjected] = values[kVertexingLzProjected] * v123.M() / std::abs(v123.Pz());
    values[kVertexingTauxyProjected] = values[kVertexingLxyProjected] * v123.M() / (v123.Pt());
    values[kVertexingTauxyzProjected] = values[kVertexingLxyzProjected] * v123.M() / (v123.P());
  }
}

#endif // PWGDQ_CORE_VARMANAGER_H_
