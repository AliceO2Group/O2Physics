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
/// \file LFKinkDecayTables.h
/// \brief Slim tables for kinks
/// \author Francesco Mazzaschi <francesco.mazzaschi@cern.ch>
///

#ifndef PWGLF_DATAMODEL_LFKINKDECAYTABLES_H_
#define PWGLF_DATAMODEL_LFKINKDECAYTABLES_H_

#include "Common/Core/RecoDecay.h"

#include <CommonConstants/PhysicsConstants.h>
#include <Framework/AnalysisDataModel.h>

#include <array>
#include <cmath>
#include <cstdint>

namespace o2::aod
{

namespace kinkcand
{

DECLARE_SOA_INDEX_COLUMN_FULL(TrackMoth, trackMoth, int, TracksIU, "_Moth"); //!
DECLARE_SOA_INDEX_COLUMN_FULL(TrackDaug, trackDaug, int, TracksIU, "_Daug"); //!
DECLARE_SOA_INDEX_COLUMN(Collision, collision);                              //!

DECLARE_SOA_COLUMN(XDecVtx, xDecVtx, float);         //! Decay vertex of the candidate (x direction)
DECLARE_SOA_COLUMN(YDecVtx, yDecVtx, float);         //! Decay vertex of the candidate (y direction)
DECLARE_SOA_COLUMN(ZDecVtx, zDecVtx, float);         //! Decay vertex of the candidate (z direction)
DECLARE_SOA_COLUMN(PxMoth, pxMoth, float);           //! Px of the mother kink
DECLARE_SOA_COLUMN(PyMoth, pyMoth, float);           //! Py of the mother kink
DECLARE_SOA_COLUMN(PzMoth, pzMoth, float);           //! Pz of the mother kink
DECLARE_SOA_COLUMN(PxDaug, pxDaug, float);           //! Px of the daughter kink
DECLARE_SOA_COLUMN(PyDaug, pyDaug, float);           //! Py of the daughter kink
DECLARE_SOA_COLUMN(PzDaug, pzDaug, float);           //! Pz of the daughter kink
DECLARE_SOA_COLUMN(MothSign, mothSign, int);         //! Sign of the mother kink
DECLARE_SOA_COLUMN(DcaMothPv, dcaMothPv, float);     //! DCA of the mother to the primary vertex
DECLARE_SOA_COLUMN(DcaDaugPv, dcaDaugPv, float);     //! DCA of the daughter kink to the primary vertex
DECLARE_SOA_COLUMN(DcaKinkTopo, dcaKinkTopo, float); //! DCA of the kink topology

DECLARE_SOA_COLUMN(NSigmaTPCPi, nSigmaTPCPi, float); //! Number of sigmas for the pion candidate from Sigma kink in TPC
DECLARE_SOA_COLUMN(NSigmaTPCPr, nSigmaTPCPr, float); //! Number of sigmas for the proton candidate from Sigma kink in TPC
DECLARE_SOA_COLUMN(NSigmaTPCKa, nSigmaTPCKa, float); //! Number of sigmas for the kaon candidate from Sigma kink in TPC
DECLARE_SOA_COLUMN(NSigmaTOFPi, nSigmaTOFPi, float); //! Number of sigmas for the pion candidate from Sigma kink in TOF
DECLARE_SOA_COLUMN(NSigmaTOFPr, nSigmaTOFPr, float); //! Number of sigmas for the proton candidate from Sigma kink in TOF
DECLARE_SOA_COLUMN(NSigmaTOFKa, nSigmaTOFKa, float); //! Number of sigmas for the kaon candidate from Sigma kink in TOF

// MC Columns
DECLARE_SOA_COLUMN(MothPdgCode, mothPdgCode, int);            //! PDG code of the Sigma daughter
DECLARE_SOA_COLUMN(DaugPdgCode, daugPdgCode, int);            //! PDG code of the kink daughter
DECLARE_SOA_COLUMN(PtMC, ptMC, float);                        //! pT of the candidate in MC
DECLARE_SOA_COLUMN(PzMC, pzMC, float);                        //! pZ of the candidate in MC
DECLARE_SOA_COLUMN(MassMC, massMC, float);                    //! Invariant mass of the candidate in MC
DECLARE_SOA_COLUMN(DecayRadiusMC, decayRadiusMC, float);      //! Decay radius of the candidate in MC
DECLARE_SOA_COLUMN(CollisionIdCheck, collisionIdCheck, bool); //! Check if mcDaughter collision ID matches the reconstructed collision ID

// DYNAMIC COLUMNS

DECLARE_SOA_DYNAMIC_COLUMN(PxDaugNeut, pxDaugNeut, //! Px of the daughter neutral particle
                           [](float pxmoth, float pxdau) -> float { return pxmoth - pxdau; });

DECLARE_SOA_DYNAMIC_COLUMN(PyDaugNeut, pyDaugNeut, //! Py of the daughter neutral particle
                           [](float pymoth, float pydau) -> float { return pymoth - pydau; });

DECLARE_SOA_DYNAMIC_COLUMN(PzDaugNeut, pzDaugNeut, //! Pz of the daughter neutral particle
                           [](float pzmoth, float pzdau) -> float { return pzmoth - pzdau; });

DECLARE_SOA_DYNAMIC_COLUMN(PtMoth, ptMoth, //! pT of the mother kink
                           [](float pxmoth, float pymoth) -> float { return std::hypot(pxmoth, pymoth); });

DECLARE_SOA_DYNAMIC_COLUMN(PtDaug, ptDaug, //!
                           [](float pxdaug, float pydaug) -> float { return std::hypot(pxdaug, pydaug); });

DECLARE_SOA_DYNAMIC_COLUMN(MSigmaMinus, mSigmaMinus, //! mass under sigma minus hypothesis
                           [](float pxmoth, float pymoth, float pzmoth, float pxch, float pych, float pzch) -> float {
                            float pxneut = pxmoth - pxch;
                            float pyneut = pymoth - pych;
                            float pzneut = pzmoth - pzch;
                            return RecoDecay::m(std::array{std::array{pxch, pych, pzch}, std::array{pxneut, pyneut, pzneut}}, std::array{o2::constants::physics::MassPionCharged, o2::constants::physics::MassNeutron}); });

DECLARE_SOA_DYNAMIC_COLUMN(MSigmaPlus, mSigmaPlus, //! mass under sigma plus hypothesis
                           [](float pxmoth, float pymoth, float pzmoth, float pxch, float pych, float pzch) -> float {
                            float pxneut = pxmoth - pxch;
                            float pyneut = pymoth - pych;
                            float pzneut = pzmoth - pzch;
                            return RecoDecay::m(std::array{std::array{pxch, pych, pzch}, std::array{pxneut, pyneut, pzneut}}, std::array{o2::constants::physics::MassProton, o2::constants::physics::MassPionNeutral}); });

DECLARE_SOA_DYNAMIC_COLUMN(MXiMinus, mXiMinus, //! mass under Xi minus hypothesis
                           [](float pxmoth, float pymoth, float pzmoth, float pxch, float pych, float pzch) -> float {
                            float pxneut = pxmoth - pxch;
                            float pyneut = pymoth - pych;
                            float pzneut = pzmoth - pzch;
                            return RecoDecay::m(std::array{std::array{pxch, pych, pzch}, std::array{pxneut, pyneut, pzneut}}, std::array{o2::constants::physics::MassPionCharged, o2::constants::physics::MassLambda}); });

} // namespace kinkcand

DECLARE_SOA_TABLE(KinkCands, "AOD", "KINKCANDS",
                  o2::soa::Index<>, kinkcand::CollisionId, kinkcand::TrackMothId, kinkcand::TrackDaugId,
                  kinkcand::XDecVtx, kinkcand::YDecVtx, kinkcand::ZDecVtx,
                  kinkcand::MothSign, kinkcand::PxMoth, kinkcand::PyMoth, kinkcand::PzMoth,
                  kinkcand::PxDaug, kinkcand::PyDaug, kinkcand::PzDaug,
                  kinkcand::DcaMothPv, kinkcand::DcaDaugPv, kinkcand::DcaKinkTopo,

                  // dynamic columns
                  kinkcand::PxDaugNeut<kinkcand::PxMoth, kinkcand::PxDaug>,
                  kinkcand::PyDaugNeut<kinkcand::PyMoth, kinkcand::PyDaug>,
                  kinkcand::PzDaugNeut<kinkcand::PzMoth, kinkcand::PzDaug>,
                  kinkcand::PtMoth<kinkcand::PxMoth, kinkcand::PyMoth>,
                  kinkcand::PtDaug<kinkcand::PxDaug, kinkcand::PyDaug>,
                  kinkcand::MSigmaMinus<kinkcand::PxMoth, kinkcand::PyMoth, kinkcand::PzMoth, kinkcand::PxDaug, kinkcand::PyDaug, kinkcand::PzDaug>,
                  kinkcand::MSigmaPlus<kinkcand::PxMoth, kinkcand::PyMoth, kinkcand::PzMoth, kinkcand::PxDaug, kinkcand::PyDaug, kinkcand::PzDaug>,
                  kinkcand::MXiMinus<kinkcand::PxMoth, kinkcand::PyMoth, kinkcand::PzMoth, kinkcand::PxDaug, kinkcand::PyDaug, kinkcand::PzDaug>);

DECLARE_SOA_TABLE(KinkCandsUnbound, "AOD", "UBKINKCANDS",
                  o2::soa::Index<>, kinkcand::XDecVtx, kinkcand::YDecVtx, kinkcand::ZDecVtx,
                  kinkcand::MothSign, kinkcand::PxMoth, kinkcand::PyMoth, kinkcand::PzMoth,
                  kinkcand::PxDaug, kinkcand::PyDaug, kinkcand::PzDaug,
                  kinkcand::DcaMothPv, kinkcand::DcaDaugPv, kinkcand::DcaKinkTopo,

                  // dynamic columns
                  kinkcand::PxDaugNeut<kinkcand::PxMoth, kinkcand::PxDaug>,
                  kinkcand::PyDaugNeut<kinkcand::PyMoth, kinkcand::PyDaug>,
                  kinkcand::PzDaugNeut<kinkcand::PzMoth, kinkcand::PzDaug>,
                  kinkcand::PtMoth<kinkcand::PxMoth, kinkcand::PyMoth>,
                  kinkcand::PtDaug<kinkcand::PxDaug, kinkcand::PyDaug>,
                  kinkcand::MSigmaMinus<kinkcand::PxMoth, kinkcand::PyMoth, kinkcand::PzMoth, kinkcand::PxDaug, kinkcand::PyDaug, kinkcand::PzDaug>,
                  kinkcand::MSigmaPlus<kinkcand::PxMoth, kinkcand::PyMoth, kinkcand::PzMoth, kinkcand::PxDaug, kinkcand::PyDaug, kinkcand::PzDaug>,
                  kinkcand::MXiMinus<kinkcand::PxMoth, kinkcand::PyMoth, kinkcand::PzMoth, kinkcand::PxDaug, kinkcand::PyDaug, kinkcand::PzDaug>);

DECLARE_SOA_TABLE(SlimKinkCands, "AOD", "SLIMKINKCANDS",
                  kinkcand::XDecVtx, kinkcand::YDecVtx, kinkcand::ZDecVtx,
                  kinkcand::PxMoth, kinkcand::PyMoth, kinkcand::PzMoth,
                  kinkcand::PxDaug, kinkcand::PyDaug, kinkcand::PzDaug,
                  kinkcand::DcaMothPv, kinkcand::DcaDaugPv, kinkcand::DcaKinkTopo,
                  kinkcand::MothSign,
                  kinkcand::NSigmaTPCPi, kinkcand::NSigmaTPCPr, kinkcand::NSigmaTPCKa,
                  kinkcand::NSigmaTOFPi, kinkcand::NSigmaTOFPr, kinkcand::NSigmaTOFKa);

DECLARE_SOA_TABLE(SlimKinkCandsMC, "AOD", "SLIMKINKCANDSMC",
                  kinkcand::XDecVtx, kinkcand::YDecVtx, kinkcand::ZDecVtx,
                  kinkcand::PxMoth, kinkcand::PyMoth, kinkcand::PzMoth,
                  kinkcand::PxDaug, kinkcand::PyDaug, kinkcand::PzDaug,
                  kinkcand::DcaMothPv, kinkcand::DcaDaugPv, kinkcand::DcaKinkTopo,
                  kinkcand::MothSign,
                  kinkcand::NSigmaTPCPi, kinkcand::NSigmaTPCPr, kinkcand::NSigmaTPCKa,
                  kinkcand::NSigmaTOFPi, kinkcand::NSigmaTOFPr, kinkcand::NSigmaTOFKa,
                  kinkcand::MothPdgCode, kinkcand::DaugPdgCode,
                  kinkcand::PtMC, kinkcand::PzMC, kinkcand::MassMC, kinkcand::DecayRadiusMC, kinkcand::CollisionIdCheck);

namespace sigmapluscand
{

DECLARE_SOA_INDEX_COLUMN(Collision, collision);                                          //! Collision of the candidate (the proton's collision), -1 for generated-only MC rows
DECLARE_SOA_INDEX_COLUMN_FULL(ProtonTrack, protonTrack, int, TracksIU, "_Proton");       //! Proton track
DECLARE_SOA_INDEX_COLUMN_FULL(PhotonPosTrack, photonPosTrack, int, TracksIU, "_PosDau"); //! Positive daughter track of the measured photon
DECLARE_SOA_INDEX_COLUMN_FULL(PhotonNegTrack, photonNegTrack, int, TracksIU, "_NegDau"); //! Negative daughter track of the measured photon
DECLARE_SOA_INDEX_COLUMN(McParticle, mcParticle);                                        //! MC particle of the true Sigma+ if proton and photon come from it, -1 otherwise

DECLARE_SOA_COLUMN(XDecVtx, xDecVtx, float);                   //! Decay vertex of the candidate (x direction)
DECLARE_SOA_COLUMN(YDecVtx, yDecVtx, float);                   //! Decay vertex of the candidate (y direction)
DECLARE_SOA_COLUMN(ZDecVtx, zDecVtx, float);                   //! Decay vertex of the candidate (z direction)
DECLARE_SOA_COLUMN(FlightDistance, flightDistance, float);     //! 3D distance from the PV to the decay vertex (cm)
DECLARE_SOA_COLUMN(TransDecayRadius, transDecayRadius, float); //! Transverse decay radius of the candidate (cm), stored directly in the slim tables (no XDecVtx/YDecVtx there)
DECLARE_SOA_COLUMN(DcaProtonGamma, dcaProtonGamma, float);     //! DCA between proton and photon at the fitted vertex (cm)

DECLARE_SOA_COLUMN(PxProton, pxProton, float); //! Px of the proton
DECLARE_SOA_COLUMN(PyProton, pyProton, float); //! Py of the proton
DECLARE_SOA_COLUMN(PzProton, pzProton, float); //! Pz of the proton
DECLARE_SOA_COLUMN(PxGamma1, pxGamma1, float); //! Px of the measured (PCM) photon
DECLARE_SOA_COLUMN(PyGamma1, pyGamma1, float); //! Py of the measured (PCM) photon
DECLARE_SOA_COLUMN(PzGamma1, pzGamma1, float); //! Pz of the measured (PCM) photon
DECLARE_SOA_COLUMN(PxGamma2, pxGamma2, float); //! Px of the reconstructed (missing) photon
DECLARE_SOA_COLUMN(PyGamma2, pyGamma2, float); //! Py of the reconstructed (missing) photon
DECLARE_SOA_COLUMN(PzGamma2, pzGamma2, float); //! Pz of the reconstructed (missing) photon

DECLARE_SOA_COLUMN(NSigmaTPCProton, nSigmaTPCProton, float); //! TPC nSigma of the proton track
DECLARE_SOA_COLUMN(NSigmaTOFProton, nSigmaTOFProton, float); //! TOF nSigma of the proton track
DECLARE_SOA_COLUMN(NSigmaTPCElPos, nSigmaTPCElPos, float);   //! TPC nSigma_el of the photon's positive daughter
DECLARE_SOA_COLUMN(NSigmaTPCElNeg, nSigmaTPCElNeg, float);   //! TPC nSigma_el of the photon's negative daughter

DECLARE_SOA_COLUMN(PhotonMass, photonMass, float);                   //! Invariant mass of the measured photon (V0) candidate (GeV/c^2)
DECLARE_SOA_COLUMN(PhotonAlpha, photonAlpha, float);                 //! Armenteros-Podolanski alpha of the measured photon
DECLARE_SOA_COLUMN(PhotonQt, photonQt, float);                       //! Armenteros-Podolanski qT of the measured photon (GeV/c)
DECLARE_SOA_COLUMN(PhotonConvRadius, photonConvRadius, float);       //! Conversion radius of the measured photon (cm)
DECLARE_SOA_COLUMN(PhotonOpeningAngle, photonOpeningAngle, float);   //! Opening angle between the photon's e+e- daughters (rad)
DECLARE_SOA_COLUMN(PhotonPointingAngle, photonPointingAngle, float); //! Angle between the photon momentum and the line from its conversion point to the candidate decay vertex (rad)

DECLARE_SOA_COLUMN(RootCenter, rootCenter, float);                         //! -coefB/(2*coefA) of the missing-photon quadratic solve: negative flags an unphysical phase-space point
DECLARE_SOA_COLUMN(AntiSigmaPointingAngle, antiSigmaPointingAngle, float); //! Angle between the field-unbent proton momentum (from its original reference point) and the PV->decay-vertex direction
DECLARE_SOA_COLUMN(CandDcaToPV, candDcaToPV, float);                       //! DCA of the candidate's total reconstructed momentum line to the PV (cm)
DECLARE_SOA_COLUMN(FlightDirTilt, flightDirTilt, float);                   //! Tilt of the PV->decay-vertex direction needed for the missing photon to have a real solution (rad), 0 if none needed

DECLARE_SOA_COLUMN(ProtonSign, protonSign, int);           //! Charge sign of the proton track (= sign of the whole candidate, since the photon is neutral)
DECLARE_SOA_COLUMN(ProtonItsNCls, protonItsNCls, uint8_t); //! Number of ITS clusters of the proton track
DECLARE_SOA_COLUMN(ProtonTpcNCls, protonTpcNCls, int16_t); //! Number of found TPC clusters of the proton track
DECLARE_SOA_COLUMN(ProtonDcaXY, protonDcaXY, float);       //! DCA of the proton track to the primary vertex, xy (cm)
DECLARE_SOA_COLUMN(ProtonDcaZ, protonDcaZ, float);         //! DCA of the proton track to the primary vertex, z (cm)

DECLARE_SOA_COLUMN(PhotonPosItsNCls, photonPosItsNCls, uint8_t); //! Number of ITS clusters of the photon's positive daughter
DECLARE_SOA_COLUMN(PhotonPosTpcNCls, photonPosTpcNCls, int16_t); //! Number of found TPC clusters of the photon's positive daughter
DECLARE_SOA_COLUMN(PhotonNegItsNCls, photonNegItsNCls, uint8_t); //! Number of ITS clusters of the photon's negative daughter
DECLARE_SOA_COLUMN(PhotonNegTpcNCls, photonNegTpcNCls, int16_t); //! Number of found TPC clusters of the photon's negative daughter

DECLARE_SOA_COLUMN(PhotonDcaDau, photonDcaDau, float);                           //! DCA between the photon's e+e- daughters at the conversion point (cm)
DECLARE_SOA_COLUMN(PhotonCosPAToPV, photonCosPAToPV, float);                     //! Cosine of the angle between the photon momentum and the PV->conversion-point direction
DECLARE_SOA_COLUMN(PhotonDcaXYToPV, photonDcaXYToPV, float);                     //! Transverse DCA of the photon's flight line to the PV (cm)
DECLARE_SOA_COLUMN(PhotonDcaZToPV, photonDcaZToPV, float);                       //! Longitudinal distance of the photon's flight line to the PV at its transverse DCA (cm)
DECLARE_SOA_COLUMN(PhotonPsiPair, photonPsiPair, float);                         //! psi_pair of the e+e- legs, evaluated after propagating them outward, 999 if the propagation failed
DECLARE_SOA_COLUMN(PhotonPosDcaXY, photonPosDcaXY, float);                       //! DCAxy of the photon's positive daughter to the PV of its own collision (cm)
DECLARE_SOA_COLUMN(PhotonPosDcaZ, photonPosDcaZ, float);                         //! DCAz of the photon's positive daughter to the PV of its own collision (cm)
DECLARE_SOA_COLUMN(PhotonNegDcaXY, photonNegDcaXY, float);                       //! DCAxy of the photon's negative daughter to the PV of its own collision (cm)
DECLARE_SOA_COLUMN(PhotonNegDcaZ, photonNegDcaZ, float);                         //! DCAz of the photon's negative daughter to the PV of its own collision (cm)
DECLARE_SOA_COLUMN(PhotonPosTpcNClsFindable, photonPosTpcNClsFindable, int16_t); //! Number of findable TPC clusters of the photon's positive daughter
DECLARE_SOA_COLUMN(PhotonNegTpcNClsFindable, photonNegTpcNClsFindable, int16_t); //! Number of findable TPC clusters of the photon's negative daughter
DECLARE_SOA_COLUMN(PhotonPosTpcChi2NCl, photonPosTpcChi2NCl, float);             //! TPC chi2 per cluster of the photon's positive daughter
DECLARE_SOA_COLUMN(PhotonNegTpcChi2NCl, photonNegTpcChi2NCl, float);             //! TPC chi2 per cluster of the photon's negative daughter
DECLARE_SOA_COLUMN(MlScore, mlScore, float);                                     //! BDT score of the candidate (signal probability), -1 if not computed

// unbound tables (no index columns)
DECLARE_SOA_COLUMN(CollisionIndex, collisionIndex, int); //! Collision index in the timeframe
DECLARE_SOA_COLUMN(RunNumber, runNumber, int);           //! Run number

// KFParticle proton-photon vertex (-999 if not computed or failed)
DECLARE_SOA_COLUMN(KfChi2Ndf, kfChi2Ndf, float);                   //! chi2/NDF of the KFParticle proton-photon vertex
DECLARE_SOA_COLUMN(KfDevProtonGamma, kfDevProtonGamma, float);     //! Proton-photon distance in units of its uncertainty (KFParticle)
DECLARE_SOA_COLUMN(KfDcaProtonGamma, kfDcaProtonGamma, float);     //! Proton-photon distance (KFParticle, cm)
DECLARE_SOA_COLUMN(KfPhotonChi2Ndf, kfPhotonChi2Ndf, float);       //! chi2/NDF of the KFParticle photon (e+e-) vertex
DECLARE_SOA_COLUMN(KfSigmaXYDecVtx, kfSigmaXYDecVtx, float);       //! Transverse uncertainty of the KFParticle vertex, sqrt(Cxx + Cyy) (cm)
DECLARE_SOA_COLUMN(KfSigmaZDecVtx, kfSigmaZDecVtx, float);         //! Longitudinal uncertainty of the KFParticle vertex, sqrt(Czz) (cm)
DECLARE_SOA_COLUMN(SigmaFlightDirT, sigmaFlightDirT, float);       //! Flight-direction uncertainty in the xy plane (rad), -999 if not positive definite
DECLARE_SOA_COLUMN(SigmaFlightDirL, sigmaFlightDirL, float);       //! Flight-direction uncertainty perpendicular to it (rad), -999 if not positive definite
DECLARE_SOA_COLUMN(SigmaMassSigmaPlus, sigmaMassSigmaPlus, float); //! Mass uncertainty from the flight-direction uncertainties (GeV/c^2)

// primary vertex
DECLARE_SOA_COLUMN(PvX, pvX, float);         //! Primary vertex (x direction, cm)
DECLARE_SOA_COLUMN(PvY, pvY, float);         //! Primary vertex (y direction, cm)
DECLARE_SOA_COLUMN(PvZ, pvZ, float);         //! Primary vertex (z direction, cm)

// momentum correction (-999 if not computed), the mass columns stay uncorrected
DECLARE_SOA_COLUMN(PxSigmaPlusCorr, pxSigmaPlusCorr, float);       //! Corrected Sigma+ momentum (x direction, GeV/c)
DECLARE_SOA_COLUMN(PySigmaPlusCorr, pySigmaPlusCorr, float);       //! Corrected Sigma+ momentum (y direction, GeV/c)
DECLARE_SOA_COLUMN(PzSigmaPlusCorr, pzSigmaPlusCorr, float);       //! Corrected Sigma+ momentum (z direction, GeV/c)
DECLARE_SOA_COLUMN(MassSigmaPlusCorr, massSigmaPlusCorr, float);   //! Mass with the corrected flight direction (GeV/c^2)
DECLARE_SOA_COLUMN(FlightDirCorrAngle, flightDirCorrAngle, float); //! Angle between the corrected and the used flight direction (rad)
// flight direction used for the missing photon
DECLARE_SOA_COLUMN(FlightDirTheta, flightDirTheta, float); //! Polar angle of the used flight direction (rad)
DECLARE_SOA_COLUMN(FlightDirPhi, flightDirPhi, float);     //! Azimuth of the used flight direction (rad)

// further proton and photon variables
DECLARE_SOA_COLUMN(ProtonTpcChi2NCl, protonTpcChi2NCl, float);           //! TPC chi2 per cluster of the proton track
DECLARE_SOA_COLUMN(ProtonItsChi2NCl, protonItsChi2NCl, float);           //! ITS chi2 per cluster of the proton track
DECLARE_SOA_COLUMN(PhotonConvX, photonConvX, float);                     //! Photon conversion point (x direction, cm)
DECLARE_SOA_COLUMN(PhotonConvY, photonConvY, float);                     //! Photon conversion point (y direction, cm)
DECLARE_SOA_COLUMN(PhotonConvZ, photonConvZ, float);                     //! Photon conversion point (z direction, cm)
DECLARE_SOA_COLUMN(PhotonDcaToPV, photonDcaToPV, float);                 //! 3D distance of the photon's flight line to the PV (cm)
DECLARE_SOA_COLUMN(PhotonOpeningAngleVtx, photonOpeningAngleVtx, float); //! e+e- opening angle at the conversion point (rad)
DECLARE_SOA_COLUMN(PhotonDeltaTheta, photonDeltaTheta, float);           //! theta(e+) - theta(e-) of the daughter tracks (rad)
DECLARE_SOA_COLUMN(PhotonDauMaxAbsEta, photonDauMaxAbsEta, float);       //! Larger |eta| of the two photon daughter tracks
DECLARE_SOA_COLUMN(PhotonPosPt, photonPosPt, float);                     //! pT of the photon's positive daughter track (GeV/c)
DECLARE_SOA_COLUMN(PhotonNegPt, photonNegPt, float);                     //! pT of the photon's negative daughter track (GeV/c)
// track identities (plain integers)
DECLARE_SOA_COLUMN(ProtonTrackIndex, protonTrackIndex, int);       //! Global index of the proton track
DECLARE_SOA_COLUMN(PhotonPosTrackIndex, photonPosTrackIndex, int); //! Global index of the photon's positive daughter track
DECLARE_SOA_COLUMN(PhotonNegTrackIndex, photonNegTrackIndex, int); //! Global index of the photon's negative daughter track
// proton PID for other species (TOF: -999 without TOF)

// MC columns
DECLARE_SOA_COLUMN(CollisionIdCheck, collisionIdCheck, bool); //! True if the proton's collision ID matches the reconstructed collision ID

DECLARE_SOA_COLUMN(IsSignal, isSignal, bool);                   //! True if the proton and photon share the same true Sigma+ mother
DECLARE_SOA_COLUMN(IsProtonFromSigma, isProtonFromSigma, bool); //! True if the proton is the daughter of a true Sigma+ -> p pi0
DECLARE_SOA_COLUMN(IsPhotonFromSigma, isPhotonFromSigma, bool); //! True if the photon is from the pi0 of a true Sigma+ -> p pi0

DECLARE_SOA_COLUMN(XDecVtxMC, xDecVtxMC, float);               //! MC-truth Sigma+ decay vertex (x direction)
DECLARE_SOA_COLUMN(YDecVtxMC, yDecVtxMC, float);               //! MC-truth Sigma+ decay vertex (y direction)
DECLARE_SOA_COLUMN(ZDecVtxMC, zDecVtxMC, float);               //! MC-truth Sigma+ decay vertex (z direction)
DECLARE_SOA_COLUMN(DecayRadiusMC, decayRadiusMC, float);       //! MC-truth Sigma+ decay radius
DECLARE_SOA_COLUMN(MassMC, massMC, float);                     //! MC-truth invariant mass of the Sigma+ mother
DECLARE_SOA_COLUMN(McParticleIndex, mcParticleIndex, int);     //! MC particle of the true Sigma+ (plain integer, not an index column), -1 otherwise
DECLARE_SOA_COLUMN(ProtonPdgMC, protonPdgMC, int);             //! PDG code of the MC particle of the proton track (0 if none)
DECLARE_SOA_COLUMN(ProtonMotherPdgMC, protonMotherPdgMC, int); //! PDG code of the first mother of that MC particle (0 if none)
DECLARE_SOA_COLUMN(PhotonPdgMC, photonPdgMC, int);             //! PDG code of the first mother of the positive photon daughter (22 for a conversion, 0 if none)
DECLARE_SOA_COLUMN(PhotonMotherPdgMC, photonMotherPdgMC, int); //! PDG code of the first mother of that particle (0 if none)
DECLARE_SOA_COLUMN(PxSigmaPlusMC, pxSigmaPlusMC, float);       //! MC-truth Sigma+ mother Px
DECLARE_SOA_COLUMN(PySigmaPlusMC, pySigmaPlusMC, float);       //! MC-truth Sigma+ mother Py
DECLARE_SOA_COLUMN(PzSigmaPlusMC, pzSigmaPlusMC, float);       //! MC-truth Sigma+ mother Pz
DECLARE_SOA_COLUMN(PxProtonMC, pxProtonMC, float);             //! MC-truth proton Px
DECLARE_SOA_COLUMN(PyProtonMC, pyProtonMC, float);             //! MC-truth proton Py
DECLARE_SOA_COLUMN(PzProtonMC, pzProtonMC, float);             //! MC-truth proton Pz
DECLARE_SOA_COLUMN(PxGammaMC, pxGammaMC, float);               //! MC-truth momentum of the measured photon (Px)
DECLARE_SOA_COLUMN(PyGammaMC, pyGammaMC, float);               //! MC-truth momentum of the measured photon (Py)
DECLARE_SOA_COLUMN(PzGammaMC, pzGammaMC, float);               //! MC-truth momentum of the measured photon (Pz)

// DYNAMIC COLUMNS

DECLARE_SOA_DYNAMIC_COLUMN(Radius, radius, //! Transverse decay radius of the candidate (cm), from the beam axis
                           [](float xDecVtx, float yDecVtx) -> float { return std::hypot(xDecVtx, yDecVtx); });

DECLARE_SOA_DYNAMIC_COLUMN(Chi2, chi2, //! chi2 of the proton-photon vertex fit; dcaProtonGamma = sqrt(chi2) by construction in the builder
                           [](float dcaProtonGamma) -> float { return dcaProtonGamma * dcaProtonGamma; });

DECLARE_SOA_DYNAMIC_COLUMN(PxSigmaPlus, pxSigmaPlus, //! Px of the Sigma+ candidate
                           [](float pxProton, float pxGamma1, float pxGamma2) -> float { return pxProton + pxGamma1 + pxGamma2; });

DECLARE_SOA_DYNAMIC_COLUMN(PySigmaPlus, pySigmaPlus, //! Py of the Sigma+ candidate
                           [](float pyProton, float pyGamma1, float pyGamma2) -> float { return pyProton + pyGamma1 + pyGamma2; });

DECLARE_SOA_DYNAMIC_COLUMN(PzSigmaPlus, pzSigmaPlus, //! Pz of the Sigma+ candidate
                           [](float pzProton, float pzGamma1, float pzGamma2) -> float { return pzProton + pzGamma1 + pzGamma2; });

DECLARE_SOA_DYNAMIC_COLUMN(PtSigmaPlus, ptSigmaPlus, //! pT of the Sigma+ candidate
                           [](float pxProton, float pxGamma1, float pxGamma2, float pyProton, float pyGamma1, float pyGamma2) -> float { return std::hypot(pxProton + pxGamma1 + pxGamma2, pyProton + pyGamma1 + pyGamma2); });

DECLARE_SOA_DYNAMIC_COLUMN(MassSigmaPlus, massSigmaPlus, //! Invariant mass of the Sigma+ candidate (p + gamma1 + gamma2)
                           [](float pxProton, float pyProton, float pzProton,
                              float pxGamma1, float pyGamma1, float pzGamma1,
                              float pxGamma2, float pyGamma2, float pzGamma2) -> float { return RecoDecay::m(std::array{std::array{pxProton, pyProton, pzProton},
                                                                                                                        std::array{pxGamma1, pyGamma1, pzGamma1},
                                                                                                                        std::array{pxGamma2, pyGamma2, pzGamma2}},
                                                                                                             std::array{o2::constants::physics::MassProton, o2::constants::physics::MassGamma, o2::constants::physics::MassGamma}); });

DECLARE_SOA_DYNAMIC_COLUMN(PtSigmaPlusMC, ptSigmaPlusMC, //! True pT of the Sigma+ mother
                           [](float pxSigmaPlusMC, float pySigmaPlusMC) -> float { return std::hypot(pxSigmaPlusMC, pySigmaPlusMC); });

DECLARE_SOA_DYNAMIC_COLUMN(YSigmaPlusMC, ySigmaPlusMC, //! True rapidity of the Sigma+ mother
                           [](float pxSigmaPlusMC, float pySigmaPlusMC, float pzSigmaPlusMC) -> float { return RecoDecay::y(std::array{pxSigmaPlusMC, pySigmaPlusMC, pzSigmaPlusMC}, o2::constants::physics::MassSigmaPlus); });

} // namespace sigmapluscand

DECLARE_SOA_TABLE(SigmaPlusCands, "AOD", "SIGMAPLUSCANDS",
                  sigmapluscand::CollisionId, sigmapluscand::ProtonTrackId, sigmapluscand::PhotonPosTrackId, sigmapluscand::PhotonNegTrackId,
                  sigmapluscand::XDecVtx, sigmapluscand::YDecVtx, sigmapluscand::ZDecVtx, sigmapluscand::FlightDistance,
                  sigmapluscand::DcaProtonGamma,
                  sigmapluscand::PxProton, sigmapluscand::PyProton, sigmapluscand::PzProton,
                  sigmapluscand::PxGamma1, sigmapluscand::PyGamma1, sigmapluscand::PzGamma1,
                  sigmapluscand::PxGamma2, sigmapluscand::PyGamma2, sigmapluscand::PzGamma2,
                  sigmapluscand::NSigmaTPCProton, sigmapluscand::NSigmaTOFProton,
                  sigmapluscand::NSigmaTPCElPos, sigmapluscand::NSigmaTPCElNeg,
                  sigmapluscand::PhotonMass, sigmapluscand::PhotonAlpha, sigmapluscand::PhotonQt, sigmapluscand::PhotonConvRadius,
                  sigmapluscand::PhotonOpeningAngle, sigmapluscand::PhotonPointingAngle,
                  sigmapluscand::RootCenter, sigmapluscand::AntiSigmaPointingAngle, sigmapluscand::CandDcaToPV, sigmapluscand::FlightDirTilt,
                  sigmapluscand::ProtonSign,
                  sigmapluscand::ProtonItsNCls, sigmapluscand::ProtonTpcNCls, sigmapluscand::ProtonDcaXY, sigmapluscand::ProtonDcaZ,
                  sigmapluscand::PhotonPosItsNCls, sigmapluscand::PhotonPosTpcNCls, sigmapluscand::PhotonNegItsNCls, sigmapluscand::PhotonNegTpcNCls,
                  sigmapluscand::PhotonDcaDau, sigmapluscand::PhotonCosPAToPV, sigmapluscand::PhotonDcaXYToPV, sigmapluscand::PhotonDcaZToPV, sigmapluscand::PhotonPsiPair,
                  sigmapluscand::PhotonPosDcaXY, sigmapluscand::PhotonPosDcaZ, sigmapluscand::PhotonNegDcaXY, sigmapluscand::PhotonNegDcaZ,
                  sigmapluscand::PhotonPosTpcNClsFindable, sigmapluscand::PhotonNegTpcNClsFindable, sigmapluscand::PhotonPosTpcChi2NCl, sigmapluscand::PhotonNegTpcChi2NCl,
                  sigmapluscand::MlScore,
                  sigmapluscand::PxSigmaPlusCorr, sigmapluscand::PySigmaPlusCorr, sigmapluscand::PzSigmaPlusCorr,

                  // dynamic columns
                  sigmapluscand::Radius<sigmapluscand::XDecVtx, sigmapluscand::YDecVtx>,
                  sigmapluscand::Chi2<sigmapluscand::DcaProtonGamma>,
                  sigmapluscand::PxSigmaPlus<sigmapluscand::PxProton, sigmapluscand::PxGamma1, sigmapluscand::PxGamma2>,
                  sigmapluscand::PySigmaPlus<sigmapluscand::PyProton, sigmapluscand::PyGamma1, sigmapluscand::PyGamma2>,
                  sigmapluscand::PzSigmaPlus<sigmapluscand::PzProton, sigmapluscand::PzGamma1, sigmapluscand::PzGamma2>,
                  sigmapluscand::PtSigmaPlus<sigmapluscand::PxProton, sigmapluscand::PxGamma1, sigmapluscand::PxGamma2, sigmapluscand::PyProton, sigmapluscand::PyGamma1, sigmapluscand::PyGamma2>,
                  sigmapluscand::MassSigmaPlus<sigmapluscand::PxProton, sigmapluscand::PyProton, sigmapluscand::PzProton, sigmapluscand::PxGamma1, sigmapluscand::PyGamma1, sigmapluscand::PzGamma1, sigmapluscand::PxGamma2, sigmapluscand::PyGamma2, sigmapluscand::PzGamma2>);

DECLARE_SOA_TABLE(SigmaPlusCandsMC, "AOD", "SIGMAPLUSMC",
                  sigmapluscand::CollisionId, sigmapluscand::ProtonTrackId, sigmapluscand::PhotonPosTrackId, sigmapluscand::PhotonNegTrackId,
                  sigmapluscand::McParticleId,
                  sigmapluscand::XDecVtx, sigmapluscand::YDecVtx, sigmapluscand::ZDecVtx, sigmapluscand::FlightDistance,
                  sigmapluscand::DcaProtonGamma,
                  sigmapluscand::PxProton, sigmapluscand::PyProton, sigmapluscand::PzProton,
                  sigmapluscand::PxGamma1, sigmapluscand::PyGamma1, sigmapluscand::PzGamma1,
                  sigmapluscand::PxGamma2, sigmapluscand::PyGamma2, sigmapluscand::PzGamma2,
                  sigmapluscand::NSigmaTPCProton, sigmapluscand::NSigmaTOFProton,
                  sigmapluscand::NSigmaTPCElPos, sigmapluscand::NSigmaTPCElNeg,
                  sigmapluscand::PhotonMass, sigmapluscand::PhotonAlpha, sigmapluscand::PhotonQt, sigmapluscand::PhotonConvRadius,
                  sigmapluscand::PhotonOpeningAngle, sigmapluscand::PhotonPointingAngle,
                  sigmapluscand::RootCenter, sigmapluscand::AntiSigmaPointingAngle, sigmapluscand::CandDcaToPV, sigmapluscand::FlightDirTilt,
                  sigmapluscand::ProtonSign,
                  sigmapluscand::ProtonItsNCls, sigmapluscand::ProtonTpcNCls, sigmapluscand::ProtonDcaXY, sigmapluscand::ProtonDcaZ,
                  sigmapluscand::PhotonPosItsNCls, sigmapluscand::PhotonPosTpcNCls, sigmapluscand::PhotonNegItsNCls, sigmapluscand::PhotonNegTpcNCls,
                  sigmapluscand::PhotonDcaDau, sigmapluscand::PhotonCosPAToPV, sigmapluscand::PhotonDcaXYToPV, sigmapluscand::PhotonDcaZToPV, sigmapluscand::PhotonPsiPair,
                  sigmapluscand::PhotonPosDcaXY, sigmapluscand::PhotonPosDcaZ, sigmapluscand::PhotonNegDcaXY, sigmapluscand::PhotonNegDcaZ,
                  sigmapluscand::PhotonPosTpcNClsFindable, sigmapluscand::PhotonNegTpcNClsFindable, sigmapluscand::PhotonPosTpcChi2NCl, sigmapluscand::PhotonNegTpcChi2NCl,
                  sigmapluscand::MlScore,
                  sigmapluscand::PxSigmaPlusCorr, sigmapluscand::PySigmaPlusCorr, sigmapluscand::PzSigmaPlusCorr,
                  sigmapluscand::CollisionIdCheck,
                  sigmapluscand::IsSignal, sigmapluscand::IsProtonFromSigma, sigmapluscand::IsPhotonFromSigma,
                  sigmapluscand::XDecVtxMC, sigmapluscand::YDecVtxMC, sigmapluscand::ZDecVtxMC,
                  sigmapluscand::PxProtonMC, sigmapluscand::PyProtonMC, sigmapluscand::PzProtonMC,
                  sigmapluscand::PxGammaMC, sigmapluscand::PyGammaMC, sigmapluscand::PzGammaMC,
                  sigmapluscand::PxSigmaPlusMC, sigmapluscand::PySigmaPlusMC, sigmapluscand::PzSigmaPlusMC,
                  sigmapluscand::DecayRadiusMC, sigmapluscand::MassMC,

                  // dynamic columns
                  sigmapluscand::Radius<sigmapluscand::XDecVtx, sigmapluscand::YDecVtx>,
                  sigmapluscand::Chi2<sigmapluscand::DcaProtonGamma>,
                  sigmapluscand::PxSigmaPlus<sigmapluscand::PxProton, sigmapluscand::PxGamma1, sigmapluscand::PxGamma2>,
                  sigmapluscand::PySigmaPlus<sigmapluscand::PyProton, sigmapluscand::PyGamma1, sigmapluscand::PyGamma2>,
                  sigmapluscand::PzSigmaPlus<sigmapluscand::PzProton, sigmapluscand::PzGamma1, sigmapluscand::PzGamma2>,
                  sigmapluscand::PtSigmaPlus<sigmapluscand::PxProton, sigmapluscand::PxGamma1, sigmapluscand::PxGamma2, sigmapluscand::PyProton, sigmapluscand::PyGamma1, sigmapluscand::PyGamma2>,
                  sigmapluscand::MassSigmaPlus<sigmapluscand::PxProton, sigmapluscand::PyProton, sigmapluscand::PzProton, sigmapluscand::PxGamma1, sigmapluscand::PyGamma1, sigmapluscand::PzGamma1, sigmapluscand::PxGamma2, sigmapluscand::PyGamma2, sigmapluscand::PzGamma2>,
                  sigmapluscand::PtSigmaPlusMC<sigmapluscand::PxSigmaPlusMC, sigmapluscand::PySigmaPlusMC>,
                  sigmapluscand::YSigmaPlusMC<sigmapluscand::PxSigmaPlusMC, sigmapluscand::PySigmaPlusMC, sigmapluscand::PzSigmaPlusMC>);

DECLARE_SOA_TABLE(SlimSigmaPlusCands, "AOD", "SLIMSIGMAPLUS",
                  sigmapluscand::CollisionId, sigmapluscand::ProtonTrackId, sigmapluscand::PhotonPosTrackId, sigmapluscand::PhotonNegTrackId,
                  sigmapluscand::TransDecayRadius,
                  sigmapluscand::CandDcaToPV, sigmapluscand::FlightDirTilt,
                  sigmapluscand::DcaProtonGamma,
                  sigmapluscand::ProtonSign,
                  sigmapluscand::ProtonDcaXY, sigmapluscand::ProtonDcaZ,
                  sigmapluscand::PxProton, sigmapluscand::PyProton, sigmapluscand::PzProton,
                  sigmapluscand::PxGamma1, sigmapluscand::PyGamma1, sigmapluscand::PzGamma1,
                  sigmapluscand::PxGamma2, sigmapluscand::PyGamma2, sigmapluscand::PzGamma2,
                  sigmapluscand::NSigmaTPCProton, sigmapluscand::NSigmaTOFProton,
                  sigmapluscand::NSigmaTPCElPos, sigmapluscand::NSigmaTPCElNeg,
                  sigmapluscand::PhotonMass,
                  sigmapluscand::PhotonDcaDau, sigmapluscand::PhotonCosPAToPV, sigmapluscand::PhotonDcaXYToPV, sigmapluscand::PhotonDcaZToPV, sigmapluscand::PhotonPsiPair,
                  sigmapluscand::PhotonPosDcaXY, sigmapluscand::PhotonPosDcaZ, sigmapluscand::PhotonNegDcaXY, sigmapluscand::PhotonNegDcaZ,
                  sigmapluscand::PhotonPosTpcNClsFindable, sigmapluscand::PhotonNegTpcNClsFindable, sigmapluscand::PhotonPosTpcChi2NCl, sigmapluscand::PhotonNegTpcChi2NCl,
                  sigmapluscand::MlScore,

                  // dynamic columns
                  sigmapluscand::PxSigmaPlus<sigmapluscand::PxProton, sigmapluscand::PxGamma1, sigmapluscand::PxGamma2>,
                  sigmapluscand::PySigmaPlus<sigmapluscand::PyProton, sigmapluscand::PyGamma1, sigmapluscand::PyGamma2>,
                  sigmapluscand::PzSigmaPlus<sigmapluscand::PzProton, sigmapluscand::PzGamma1, sigmapluscand::PzGamma2>,
                  sigmapluscand::PtSigmaPlus<sigmapluscand::PxProton, sigmapluscand::PxGamma1, sigmapluscand::PxGamma2, sigmapluscand::PyProton, sigmapluscand::PyGamma1, sigmapluscand::PyGamma2>,
                  sigmapluscand::MassSigmaPlus<sigmapluscand::PxProton, sigmapluscand::PyProton, sigmapluscand::PzProton, sigmapluscand::PxGamma1, sigmapluscand::PyGamma1, sigmapluscand::PzGamma1, sigmapluscand::PxGamma2, sigmapluscand::PyGamma2, sigmapluscand::PzGamma2>);

DECLARE_SOA_TABLE(SlimSigmaPlusCandsMC, "AOD", "SLIMSIGMAPLUSMC",
                  sigmapluscand::CollisionId, sigmapluscand::ProtonTrackId, sigmapluscand::PhotonPosTrackId, sigmapluscand::PhotonNegTrackId,
                  sigmapluscand::McParticleId,
                  sigmapluscand::TransDecayRadius,
                  sigmapluscand::CandDcaToPV, sigmapluscand::FlightDirTilt,
                  sigmapluscand::DcaProtonGamma,
                  sigmapluscand::ProtonSign,
                  sigmapluscand::ProtonDcaXY, sigmapluscand::ProtonDcaZ,
                  sigmapluscand::PxProton, sigmapluscand::PyProton, sigmapluscand::PzProton,
                  sigmapluscand::PxGamma1, sigmapluscand::PyGamma1, sigmapluscand::PzGamma1,
                  sigmapluscand::PxGamma2, sigmapluscand::PyGamma2, sigmapluscand::PzGamma2,
                  sigmapluscand::NSigmaTPCProton, sigmapluscand::NSigmaTOFProton,
                  sigmapluscand::NSigmaTPCElPos, sigmapluscand::NSigmaTPCElNeg,
                  sigmapluscand::PhotonMass,
                  sigmapluscand::PhotonDcaDau, sigmapluscand::PhotonCosPAToPV, sigmapluscand::PhotonDcaXYToPV, sigmapluscand::PhotonDcaZToPV, sigmapluscand::PhotonPsiPair,
                  sigmapluscand::PhotonPosDcaXY, sigmapluscand::PhotonPosDcaZ, sigmapluscand::PhotonNegDcaXY, sigmapluscand::PhotonNegDcaZ,
                  sigmapluscand::PhotonPosTpcNClsFindable, sigmapluscand::PhotonNegTpcNClsFindable, sigmapluscand::PhotonPosTpcChi2NCl, sigmapluscand::PhotonNegTpcChi2NCl,
                  sigmapluscand::MlScore,
                  sigmapluscand::CollisionIdCheck,
                  sigmapluscand::IsSignal, sigmapluscand::IsProtonFromSigma, sigmapluscand::IsPhotonFromSigma,
                  sigmapluscand::DecayRadiusMC, sigmapluscand::MassMC,
                  sigmapluscand::PxSigmaPlusMC, sigmapluscand::PySigmaPlusMC, sigmapluscand::PzSigmaPlusMC,

                  // dynamic columns
                  sigmapluscand::PxSigmaPlus<sigmapluscand::PxProton, sigmapluscand::PxGamma1, sigmapluscand::PxGamma2>,
                  sigmapluscand::PySigmaPlus<sigmapluscand::PyProton, sigmapluscand::PyGamma1, sigmapluscand::PyGamma2>,
                  sigmapluscand::PzSigmaPlus<sigmapluscand::PzProton, sigmapluscand::PzGamma1, sigmapluscand::PzGamma2>,
                  sigmapluscand::PtSigmaPlus<sigmapluscand::PxProton, sigmapluscand::PxGamma1, sigmapluscand::PxGamma2, sigmapluscand::PyProton, sigmapluscand::PyGamma1, sigmapluscand::PyGamma2>,
                  sigmapluscand::MassSigmaPlus<sigmapluscand::PxProton, sigmapluscand::PyProton, sigmapluscand::PzProton, sigmapluscand::PxGamma1, sigmapluscand::PyGamma1, sigmapluscand::PzGamma1, sigmapluscand::PxGamma2, sigmapluscand::PyGamma2, sigmapluscand::PzGamma2>,
                  sigmapluscand::PtSigmaPlusMC<sigmapluscand::PxSigmaPlusMC, sigmapluscand::PySigmaPlusMC>,
                  sigmapluscand::YSigmaPlusMC<sigmapluscand::PxSigmaPlusMC, sigmapluscand::PySigmaPlusMC, sigmapluscand::PzSigmaPlusMC>);

// unbound candidate tables: no index columns, readable without the parent tables
DECLARE_SOA_TABLE(SigmaPlusCandsUnbound, "AOD", "UBSIGMAPLUS",
                  sigmapluscand::CollisionIndex, sigmapluscand::RunNumber,
                  sigmapluscand::XDecVtx, sigmapluscand::YDecVtx, sigmapluscand::ZDecVtx, sigmapluscand::FlightDistance,
                  sigmapluscand::DcaProtonGamma,
                  sigmapluscand::PxProton, sigmapluscand::PyProton, sigmapluscand::PzProton,
                  sigmapluscand::PxGamma1, sigmapluscand::PyGamma1, sigmapluscand::PzGamma1,
                  sigmapluscand::PxGamma2, sigmapluscand::PyGamma2, sigmapluscand::PzGamma2,
                  sigmapluscand::NSigmaTPCProton, sigmapluscand::NSigmaTOFProton,
                  sigmapluscand::NSigmaTPCElPos, sigmapluscand::NSigmaTPCElNeg,
                  sigmapluscand::PhotonMass, sigmapluscand::PhotonAlpha, sigmapluscand::PhotonQt, sigmapluscand::PhotonConvRadius,
                  sigmapluscand::PhotonOpeningAngle, sigmapluscand::PhotonPointingAngle,
                  sigmapluscand::RootCenter, sigmapluscand::AntiSigmaPointingAngle, sigmapluscand::CandDcaToPV, sigmapluscand::FlightDirTilt,
                  sigmapluscand::ProtonSign,
                  sigmapluscand::ProtonItsNCls, sigmapluscand::ProtonTpcNCls, sigmapluscand::ProtonDcaXY, sigmapluscand::ProtonDcaZ,
                  sigmapluscand::PhotonPosItsNCls, sigmapluscand::PhotonPosTpcNCls, sigmapluscand::PhotonNegItsNCls, sigmapluscand::PhotonNegTpcNCls,
                  sigmapluscand::PhotonDcaDau, sigmapluscand::PhotonCosPAToPV, sigmapluscand::PhotonDcaXYToPV, sigmapluscand::PhotonDcaZToPV, sigmapluscand::PhotonPsiPair,
                  sigmapluscand::PhotonPosDcaXY, sigmapluscand::PhotonPosDcaZ, sigmapluscand::PhotonNegDcaXY, sigmapluscand::PhotonNegDcaZ,
                  sigmapluscand::PhotonPosTpcNClsFindable, sigmapluscand::PhotonNegTpcNClsFindable, sigmapluscand::PhotonPosTpcChi2NCl, sigmapluscand::PhotonNegTpcChi2NCl,
                  sigmapluscand::MlScore,
                  sigmapluscand::KfChi2Ndf, sigmapluscand::KfDevProtonGamma, sigmapluscand::KfDcaProtonGamma, sigmapluscand::KfPhotonChi2Ndf,
                  sigmapluscand::KfSigmaXYDecVtx, sigmapluscand::KfSigmaZDecVtx,
                  sigmapluscand::SigmaFlightDirT, sigmapluscand::SigmaFlightDirL, sigmapluscand::SigmaMassSigmaPlus,
                  sigmapluscand::PvX, sigmapluscand::PvY, sigmapluscand::PvZ,
                  sigmapluscand::PxSigmaPlusCorr, sigmapluscand::PySigmaPlusCorr, sigmapluscand::PzSigmaPlusCorr, sigmapluscand::MassSigmaPlusCorr, sigmapluscand::FlightDirCorrAngle,
                  sigmapluscand::FlightDirTheta, sigmapluscand::FlightDirPhi,
                  sigmapluscand::ProtonTpcChi2NCl, sigmapluscand::ProtonItsChi2NCl,
                  sigmapluscand::PhotonConvX, sigmapluscand::PhotonConvY, sigmapluscand::PhotonConvZ, sigmapluscand::PhotonDcaToPV,
                  sigmapluscand::PhotonOpeningAngleVtx, sigmapluscand::PhotonDeltaTheta, sigmapluscand::PhotonDauMaxAbsEta,
                  sigmapluscand::PhotonPosPt, sigmapluscand::PhotonNegPt,
                  sigmapluscand::ProtonTrackIndex, sigmapluscand::PhotonPosTrackIndex, sigmapluscand::PhotonNegTrackIndex,

                  // dynamic columns
                  sigmapluscand::Radius<sigmapluscand::XDecVtx, sigmapluscand::YDecVtx>,
                  sigmapluscand::PxSigmaPlus<sigmapluscand::PxProton, sigmapluscand::PxGamma1, sigmapluscand::PxGamma2>,
                  sigmapluscand::PySigmaPlus<sigmapluscand::PyProton, sigmapluscand::PyGamma1, sigmapluscand::PyGamma2>,
                  sigmapluscand::PzSigmaPlus<sigmapluscand::PzProton, sigmapluscand::PzGamma1, sigmapluscand::PzGamma2>,
                  sigmapluscand::PtSigmaPlus<sigmapluscand::PxProton, sigmapluscand::PxGamma1, sigmapluscand::PxGamma2, sigmapluscand::PyProton, sigmapluscand::PyGamma1, sigmapluscand::PyGamma2>,
                  sigmapluscand::MassSigmaPlus<sigmapluscand::PxProton, sigmapluscand::PyProton, sigmapluscand::PzProton, sigmapluscand::PxGamma1, sigmapluscand::PyGamma1, sigmapluscand::PzGamma1, sigmapluscand::PxGamma2, sigmapluscand::PyGamma2, sigmapluscand::PzGamma2>);

DECLARE_SOA_TABLE(SigmaPlusCandsUnboundMC, "AOD", "UBSIGMAPLUSMC",
                  sigmapluscand::CollisionIndex, sigmapluscand::RunNumber,
                  sigmapluscand::XDecVtx, sigmapluscand::YDecVtx, sigmapluscand::ZDecVtx, sigmapluscand::FlightDistance,
                  sigmapluscand::DcaProtonGamma,
                  sigmapluscand::PxProton, sigmapluscand::PyProton, sigmapluscand::PzProton,
                  sigmapluscand::PxGamma1, sigmapluscand::PyGamma1, sigmapluscand::PzGamma1,
                  sigmapluscand::PxGamma2, sigmapluscand::PyGamma2, sigmapluscand::PzGamma2,
                  sigmapluscand::NSigmaTPCProton, sigmapluscand::NSigmaTOFProton,
                  sigmapluscand::NSigmaTPCElPos, sigmapluscand::NSigmaTPCElNeg,
                  sigmapluscand::PhotonMass, sigmapluscand::PhotonAlpha, sigmapluscand::PhotonQt, sigmapluscand::PhotonConvRadius,
                  sigmapluscand::PhotonOpeningAngle, sigmapluscand::PhotonPointingAngle,
                  sigmapluscand::RootCenter, sigmapluscand::AntiSigmaPointingAngle, sigmapluscand::CandDcaToPV, sigmapluscand::FlightDirTilt,
                  sigmapluscand::ProtonSign,
                  sigmapluscand::ProtonItsNCls, sigmapluscand::ProtonTpcNCls, sigmapluscand::ProtonDcaXY, sigmapluscand::ProtonDcaZ,
                  sigmapluscand::PhotonPosItsNCls, sigmapluscand::PhotonPosTpcNCls, sigmapluscand::PhotonNegItsNCls, sigmapluscand::PhotonNegTpcNCls,
                  sigmapluscand::PhotonDcaDau, sigmapluscand::PhotonCosPAToPV, sigmapluscand::PhotonDcaXYToPV, sigmapluscand::PhotonDcaZToPV, sigmapluscand::PhotonPsiPair,
                  sigmapluscand::PhotonPosDcaXY, sigmapluscand::PhotonPosDcaZ, sigmapluscand::PhotonNegDcaXY, sigmapluscand::PhotonNegDcaZ,
                  sigmapluscand::PhotonPosTpcNClsFindable, sigmapluscand::PhotonNegTpcNClsFindable, sigmapluscand::PhotonPosTpcChi2NCl, sigmapluscand::PhotonNegTpcChi2NCl,
                  sigmapluscand::MlScore,
                  sigmapluscand::KfChi2Ndf, sigmapluscand::KfDevProtonGamma, sigmapluscand::KfDcaProtonGamma, sigmapluscand::KfPhotonChi2Ndf,
                  sigmapluscand::KfSigmaXYDecVtx, sigmapluscand::KfSigmaZDecVtx,
                  sigmapluscand::SigmaFlightDirT, sigmapluscand::SigmaFlightDirL, sigmapluscand::SigmaMassSigmaPlus,
                  sigmapluscand::PvX, sigmapluscand::PvY, sigmapluscand::PvZ,
                  sigmapluscand::PxSigmaPlusCorr, sigmapluscand::PySigmaPlusCorr, sigmapluscand::PzSigmaPlusCorr, sigmapluscand::MassSigmaPlusCorr, sigmapluscand::FlightDirCorrAngle,
                  sigmapluscand::FlightDirTheta, sigmapluscand::FlightDirPhi,
                  sigmapluscand::ProtonTpcChi2NCl, sigmapluscand::ProtonItsChi2NCl,
                  sigmapluscand::PhotonConvX, sigmapluscand::PhotonConvY, sigmapluscand::PhotonConvZ, sigmapluscand::PhotonDcaToPV,
                  sigmapluscand::PhotonOpeningAngleVtx, sigmapluscand::PhotonDeltaTheta, sigmapluscand::PhotonDauMaxAbsEta,
                  sigmapluscand::PhotonPosPt, sigmapluscand::PhotonNegPt,
                  sigmapluscand::ProtonTrackIndex, sigmapluscand::PhotonPosTrackIndex, sigmapluscand::PhotonNegTrackIndex,
                  sigmapluscand::McParticleIndex,
                  sigmapluscand::CollisionIdCheck,
                  sigmapluscand::IsSignal, sigmapluscand::IsProtonFromSigma, sigmapluscand::IsPhotonFromSigma,
                  sigmapluscand::ProtonPdgMC, sigmapluscand::ProtonMotherPdgMC, sigmapluscand::PhotonPdgMC, sigmapluscand::PhotonMotherPdgMC,
                  sigmapluscand::XDecVtxMC, sigmapluscand::YDecVtxMC, sigmapluscand::ZDecVtxMC,
                  sigmapluscand::PxProtonMC, sigmapluscand::PyProtonMC, sigmapluscand::PzProtonMC,
                  sigmapluscand::PxGammaMC, sigmapluscand::PyGammaMC, sigmapluscand::PzGammaMC,
                  sigmapluscand::PxSigmaPlusMC, sigmapluscand::PySigmaPlusMC, sigmapluscand::PzSigmaPlusMC,
                  sigmapluscand::DecayRadiusMC, sigmapluscand::MassMC,

                  // dynamic columns
                  sigmapluscand::Radius<sigmapluscand::XDecVtx, sigmapluscand::YDecVtx>,
                  sigmapluscand::PxSigmaPlus<sigmapluscand::PxProton, sigmapluscand::PxGamma1, sigmapluscand::PxGamma2>,
                  sigmapluscand::PySigmaPlus<sigmapluscand::PyProton, sigmapluscand::PyGamma1, sigmapluscand::PyGamma2>,
                  sigmapluscand::PzSigmaPlus<sigmapluscand::PzProton, sigmapluscand::PzGamma1, sigmapluscand::PzGamma2>,
                  sigmapluscand::PtSigmaPlus<sigmapluscand::PxProton, sigmapluscand::PxGamma1, sigmapluscand::PxGamma2, sigmapluscand::PyProton, sigmapluscand::PyGamma1, sigmapluscand::PyGamma2>,
                  sigmapluscand::MassSigmaPlus<sigmapluscand::PxProton, sigmapluscand::PyProton, sigmapluscand::PzProton, sigmapluscand::PxGamma1, sigmapluscand::PyGamma1, sigmapluscand::PzGamma1, sigmapluscand::PxGamma2, sigmapluscand::PyGamma2, sigmapluscand::PzGamma2>,
                  sigmapluscand::PtSigmaPlusMC<sigmapluscand::PxSigmaPlusMC, sigmapluscand::PySigmaPlusMC>,
                  sigmapluscand::YSigmaPlusMC<sigmapluscand::PxSigmaPlusMC, sigmapluscand::PySigmaPlusMC, sigmapluscand::PzSigmaPlusMC>);

} // namespace o2::aod

#endif // PWGLF_DATAMODEL_LFKINKDECAYTABLES_H_
