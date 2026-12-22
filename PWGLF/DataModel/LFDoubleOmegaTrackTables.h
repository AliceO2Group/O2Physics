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

/// \file LFDoubleOmegaTrackTables.h
/// \brief Tables of doubleOmegaTrackTreeCreator: the training sample of the double-Omega track selection
///        (DOmegaTrackTrain) and the V0 and cascade candidates built from the tracks selected by the track
///        BDT (DOmegaV0s, DOmegaCascades), analogous to aod::V0s and aod::Cascades (same index getters:
///        collision, posTrack, negTrack, v0, bachelor).

#ifndef PWGLF_DATAMODEL_LFDOUBLEOMEGATRACKTABLES_H_
#define PWGLF_DATAMODEL_LFDOUBLEOMEGATRACKTABLES_H_

#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>

#include <cstdint>

namespace o2::aod
{
namespace domegatrack
{
DECLARE_SOA_COLUMN(Pt, pt, float);
DECLARE_SOA_COLUMN(Eta, eta, float);
DECLARE_SOA_COLUMN(Phi, phi, float);
DECLARE_SOA_COLUMN(Sign, sign, int8_t);
DECLARE_SOA_COLUMN(TpcInnerParam, tpcInnerParam, float); //! Momentum at the TPC inner wall (PID)
DECLARE_SOA_COLUMN(TpcSignal, tpcSignal, float);
DECLARE_SOA_COLUMN(TpcNSigmaPr, tpcNSigmaPr, float); //! -999 without TPC
DECLARE_SOA_COLUMN(TpcNSigmaPi, tpcNSigmaPi, float); //! -999 without TPC
DECLARE_SOA_COLUMN(TpcNSigmaKa, tpcNSigmaKa, float); //! -999 without TPC
DECLARE_SOA_COLUMN(TofNSigmaPr, tofNSigmaPr, float); //! -999 without TOF
DECLARE_SOA_COLUMN(TofNSigmaPi, tofNSigmaPi, float); //! -999 without TOF
DECLARE_SOA_COLUMN(TofNSigmaKa, tofNSigmaKa, float); //! -999 without TOF
DECLARE_SOA_COLUMN(DcaXY, dcaXY, float);             //! Signed transverse DCA to the primary vertex (cm), -999 if the propagation failed
DECLARE_SOA_COLUMN(DcaZ, dcaZ, float);               //! Longitudinal DCA to the primary vertex (cm)
DECLARE_SOA_COLUMN(SigmaDcaXY, sigmaDcaXY, float);   //! Uncertainty of DcaXY, track and vertex (cm)
DECLARE_SOA_COLUMN(SigmaDcaZ, sigmaDcaZ, float);     //! Uncertainty of DcaZ, track and vertex (cm)
DECLARE_SOA_COLUMN(ItsClusterMap, itsClusterMap, uint8_t);
DECLARE_SOA_COLUMN(ItsClusterSizes, itsClusterSizes, uint32_t);
DECLARE_SOA_COLUMN(ItsChi2NCl, itsChi2NCl, float);
DECLARE_SOA_COLUMN(TpcNClsFound, tpcNClsFound, int16_t);
DECLARE_SOA_COLUMN(TpcNClsCrossedRows, tpcNClsCrossedRows, int16_t);
DECLARE_SOA_COLUMN(TpcNClsShared, tpcNClsShared, uint8_t);
DECLARE_SOA_COLUMN(TpcChi2NCl, tpcChi2NCl, float);
DECLARE_SOA_COLUMN(DetectorMap, detectorMap, uint8_t); //! ITS, TPC, TRD, TOF bits
DECLARE_SOA_COLUMN(IsPVContributor, isPVContributor, bool);
DECLARE_SOA_COLUMN(NumContrib, numContrib, uint16_t); //! Primary-vertex contributors of the collision (multiplicity proxy)
DECLARE_SOA_COLUMN(PosZ, posZ, float);                //! Primary-vertex z of the collision (cm)
DECLARE_SOA_COLUMN(Role, role, int8_t);               //! See doubleOmegaTrackTreeCreator.cxx
DECLARE_SOA_COLUMN(PdgCode, pdgCode, int);            //! Of the MC particle, 0 without MC particle
DECLARE_SOA_COLUMN(MotherPdgCode, motherPdgCode, int);
DECLARE_SOA_COLUMN(IsPhysicalPrimary, isPhysicalPrimary, bool);
DECLARE_SOA_COLUMN(PtMC, ptMC, float);
DECLARE_SOA_COLUMN(ProductionRadius, productionRadius, float); //! Transverse radius of the MC production vertex (cm)
DECLARE_SOA_COLUMN(McKey, mcKey, int64_t);                     //! MC particle, unique across dataframes (dataframe << 32 | index), -1 without MC particle
DECLARE_SOA_COLUMN(AncestorPdgCode, ancestorPdgCode, int);     //! First particle of the decay chain (see doubleOmegaTrackTreeCreator.cxx), 0 without MC particle
DECLARE_SOA_COLUMN(AncestorPtMC, ancestorPtMC, float);         //! Its generated pT (GeV/c), -999 without MC particle
} // namespace domegatrack

DECLARE_SOA_TABLE(DOmegaTrackTrain, "AOD", "DOMEGATRKTRAIN", //! Tracks for the training of the double-Omega track selection
                  domegatrack::Pt, domegatrack::Eta, domegatrack::Phi, domegatrack::Sign,
                  domegatrack::TpcInnerParam, domegatrack::TpcSignal,
                  domegatrack::TpcNSigmaPr, domegatrack::TpcNSigmaPi, domegatrack::TpcNSigmaKa,
                  domegatrack::TofNSigmaPr, domegatrack::TofNSigmaPi, domegatrack::TofNSigmaKa,
                  domegatrack::DcaXY, domegatrack::DcaZ, domegatrack::SigmaDcaXY, domegatrack::SigmaDcaZ,
                  domegatrack::ItsClusterMap, domegatrack::ItsClusterSizes, domegatrack::ItsChi2NCl,
                  domegatrack::TpcNClsFound, domegatrack::TpcNClsCrossedRows,
                  domegatrack::TpcNClsShared, domegatrack::TpcChi2NCl,
                  domegatrack::DetectorMap, domegatrack::IsPVContributor,
                  domegatrack::NumContrib, domegatrack::PosZ,
                  domegatrack::Role, domegatrack::PdgCode, domegatrack::MotherPdgCode,
                  domegatrack::IsPhysicalPrimary, domegatrack::PtMC, domegatrack::ProductionRadius, domegatrack::McKey,
                  domegatrack::AncestorPdgCode, domegatrack::AncestorPtMC);

// V0 and cascade candidates from the tracks selected by the track BDT. The track indices point to the Tracks
// of the AO2D the candidates were built from: like aod::V0s and aod::Cascades, the tables are used together
// with it.
namespace domegav0
{
DECLARE_SOA_INDEX_COLUMN(Collision, collision);                         //! Collision index
DECLARE_SOA_INDEX_COLUMN_FULL(PosTrack, posTrack, int, Tracks, "_Pos"); //! Positive track (proton of a Lambda, pion of an anti-Lambda)
DECLARE_SOA_INDEX_COLUMN_FULL(NegTrack, negTrack, int, Tracks, "_Neg"); //! Negative track (pion of a Lambda, antiproton of an anti-Lambda)
DECLARE_SOA_COLUMN(Sign, sign, int8_t);                                 //! +1 Lambda, -1 anti-Lambda
} // namespace domegav0

DECLARE_SOA_TABLE(DOmegaV0s, "AOD", "DOMEGAV0", //! Lambda candidates, analogous to aod::V0s
                  o2::soa::Index<>, domegav0::CollisionId, domegav0::PosTrackId, domegav0::NegTrackId, domegav0::Sign);

namespace domegacascade
{
DECLARE_SOA_INDEX_COLUMN(Collision, collision);                     //! Collision index
DECLARE_SOA_INDEX_COLUMN_FULL(V0, v0, int, DOmegaV0s, "");          //! Lambda candidate
DECLARE_SOA_INDEX_COLUMN_FULL(Bachelor, bachelor, int, Tracks, ""); //! Bachelor kaon
DECLARE_SOA_COLUMN(Sign, sign, int8_t);                             //! Charge of the Omega: -1 Omega-, +1 Omega+
} // namespace domegacascade

DECLARE_SOA_TABLE(DOmegaCascades, "AOD", "DOMEGACASCADE", //! Omega candidates, analogous to aod::Cascades
                  o2::soa::Index<>, domegacascade::CollisionId, domegacascade::V0Id, domegacascade::BachelorId, domegacascade::Sign);

// Scores of the V0 and cascade selection (second-level BDTs, candMlOpts of doubleOmegaTrackIndexSkimCreator), one
// row per DOmegaV0s / DOmegaCascades row (joinable): raw score, logit of the probability; -999 if not evaluated.
namespace domegacandml
{
DECLARE_SOA_COLUMN(BdtScore, bdtScore, float); //! Raw BDT score (logit of the probability); -999: not evaluated
} // namespace domegacandml

DECLARE_SOA_TABLE(DOmegaV0Mls, "AOD", "DOMEGAV0ML", //! Lambda BDT score of the DOmegaV0s (joinable)
                  domegacandml::BdtScore);
DECLARE_SOA_TABLE(DOmegaCascadeMls, "AOD", "DOMEGACASCML", //! Omega BDT score of the DOmegaCascades (joinable)
                  domegacandml::BdtScore);

using DOmegaV0sWithMl = soa::Join<DOmegaV0s, DOmegaV0Mls>;                //! V0 candidates with the Lambda BDT score
using DOmegaCascadesWithMl = soa::Join<DOmegaCascades, DOmegaCascadeMls>; //! Cascade candidates with the Omega BDT score

// Check of the mass pre-selection of doubleOmegaTrackIndexSkimCreator (MC): for each DOmegaV0s / DOmegaCascades
// row, the invariant mass from the momenta at the innermost update (as in the skim) and after the DCA fitter
// at the decay vertex, with the MC truth
namespace domegaprefilter
{
DECLARE_SOA_COLUMN(IsOmega, isOmega, bool);                             //! false: DOmegaV0s row, true: DOmegaCascades row
DECLARE_SOA_COLUMN(Sign, sign, int8_t);                                 //! As the input row (V0: +1 Lambda, -1 anti-Lambda; cascade: charge of the Omega)
DECLARE_SOA_COLUMN(PtIU, ptIU, float);                                  //! pT from the daughter momenta at the innermost update
DECLARE_SOA_COLUMN(MassIU, massIU, float);                              //! Mass as in the skim, at the innermost update
DECLARE_SOA_COLUMN(MassV0IU, massV0IU, float);                          //! Mass of the V0 at the innermost update (cascade: of its Lambda; V0: = MassIU)
DECLARE_SOA_COLUMN(MassFit, massFit, float);                            //! Mass at the decay vertex (DCA fitter, no mass/PID/DCA selection), -999 if the fit failed
DECLARE_SOA_COLUMN(DecayRadius, decayRadius, float);                    //! Transverse radius of the fitted decay vertex (cm), -999 if the fit failed
DECLARE_SOA_COLUMN(NDaughtersITS, nDaughtersITS, uint8_t);              //! Daughter tracks with ITS (of 2 or 3)
DECLARE_SOA_COLUMN(DaughterDetectorMap, daughterDetectorMap, uint16_t); //! ITS, TPC, TOF bits of each daughter (3 per track, as doubleOmegaBuilderHelper.h): V0 proton, pion; cascade kaon, proton, pion
DECLARE_SOA_COLUMN(IsTrue, isTrue, bool);                               //! Daughters of the same MC Lambda (V0) or Omega (cascade)
DECLARE_SOA_COLUMN(MotherPdgCode, motherPdgCode, int);                  //! PDG code of the mother of the true Lambda/Omega, 0 if not true
} // namespace domegaprefilter

DECLARE_SOA_TABLE(DOmegaPrefilter, "AOD", "DOMEGAPREFILT", //! Mass pre-selection check of the skim candidates
                  domegaprefilter::IsOmega, domegaprefilter::Sign, domegaprefilter::PtIU,
                  domegaprefilter::MassIU, domegaprefilter::MassV0IU, domegaprefilter::MassFit, domegaprefilter::DecayRadius,
                  domegaprefilter::NDaughtersITS, domegaprefilter::DaughterDetectorMap, domegaprefilter::IsTrue, domegaprefilter::MotherPdgCode);
// Training sample of the V0 and cascade selection (second-level BDT) of doubleOmegaTrackIndexSkimCreator (MC):
// the candidates of the pairing of the tracks selected by the track BDT, fitted at the decay vertex, with
// the MC truth. One table for V0s and cascades: on the V0 rows the cascade columns are -999.
// Prong columns: proton and pion of the Lambda, bachelor kaon of the Omega.
// The PV-pointing quantities of the candidate (CosPA, DcaToPV) and the absolute decay radii are stored for the
// decorrelation studies: they bias the selection towards the primary Lambdas and Omegas (and towards the
// double-Omega ctau of the simulation) and are not meant as training features. The invariant masses (of the
// candidate and in the other hypotheses: Xi, K0s) are not training features either: with pT they sculpt the mass.
namespace domegav0casctrain
{
DECLARE_SOA_COLUMN(IsCascade, isCascade, bool);
DECLARE_SOA_COLUMN(Sign, sign, int8_t); //! V0: +1 Lambda, -1 anti-Lambda; cascade: charge of the Omega
DECLARE_SOA_COLUMN(Pt, pt, float);      //! At the decay vertex (V0 rows: of the Lambda, cascade rows: of the Omega)
DECLARE_SOA_COLUMN(Eta, eta, float);
DECLARE_SOA_COLUMN(MassIU, massIU, float); //! Mass from the momenta at the innermost update (pairing window)
DECLARE_SOA_COLUMN(Mass, mass, float);     //! Mass at the decay vertex (not a training feature)
DECLARE_SOA_COLUMN(MassXi, massXi, float); //! Cascades: Lambda-pion hypothesis
DECLARE_SOA_COLUMN(NumContrib, numContrib, uint16_t);
// Lambda (V0 fit)
DECLARE_SOA_COLUMN(V0Radius, v0Radius, float);             //! Transverse radius of the V0 vertex (cm). Not a training feature: it depends on the flight of the ancestors (double-Omega ctau)
DECLARE_SOA_COLUMN(V0DcaDaughters, v0DcaDaughters, float); //! DCA between the V0 daughters (cm)
DECLARE_SOA_COLUMN(V0Pt, v0Pt, float);
DECLARE_SOA_COLUMN(V0MassFit, v0MassFit, float); //! Cascades: Lambda mass of the V0
DECLARE_SOA_COLUMN(V0MassK0s, v0MassK0s, float); //! K0s hypothesis of the V0 (pi+ pi- from its two daughters): Lambda background
DECLARE_SOA_COLUMN(V0CosPA, v0CosPA, float);     //! To the PV (not a training feature)
DECLARE_SOA_COLUMN(V0DcaToPV, v0DcaToPV, float); //! Transverse, to the PV (not a training feature)
// Omega (cascade fit)
DECLARE_SOA_COLUMN(CascRadius, cascRadius, float);                       //! Transverse radius of the cascade vertex (cm), -999 for V0s. Not a training feature (as V0Radius)
DECLARE_SOA_COLUMN(CascDcaDaughters, cascDcaDaughters, float);           //! DCA between the Lambda and the bachelor (cm)
DECLARE_SOA_COLUMN(V0CosPAToCasc, v0CosPAToCasc, float);                 //! Cosine of the pointing angle of the Lambda to the cascade vertex
DECLARE_SOA_COLUMN(V0DcaToCasc, v0DcaToCasc, float);                     //! Distance of the Lambda line of flight to the cascade vertex (cm)
DECLARE_SOA_COLUMN(V0DecayLengthFromCasc, v0DecayLengthFromCasc, float); //! 3D distance of the V0 vertex from the cascade vertex (cm): flight of the Lambda
DECLARE_SOA_COLUMN(V0CtFromCasc, v0CtFromCasc, float);                   //! Its proper decay length L m / p (cm), Lambda ctau only
DECLARE_SOA_COLUMN(CascCosPA, cascCosPA, float);                         //! To the PV (not a training feature)
DECLARE_SOA_COLUMN(CascDcaToPV, cascDcaToPV, float);                     //! Transverse, to the PV (not a training feature)
// Prongs: DCA to the PV with the track and vertex uncertainties (as the track BDT), radius at the innermost
// update (causality: it should be larger than the decay radius), ITS clusters, TPC and TOF nSigma of the p, pi, K
// hypotheses (the TOF nSigma assumes a track from the PV: biased for displaced prongs), score of the track-BDT
// class of the prong
DECLARE_SOA_COLUMN(ProtonDcaXY, protonDcaXY, float);
DECLARE_SOA_COLUMN(ProtonDcaZ, protonDcaZ, float);
DECLARE_SOA_COLUMN(ProtonDcaXYSig, protonDcaXYSig, float);
DECLARE_SOA_COLUMN(ProtonDcaZSig, protonDcaZSig, float);
DECLARE_SOA_COLUMN(ProtonRadiusIU, protonRadiusIU, float);
DECLARE_SOA_COLUMN(ProtonItsClusterMap, protonItsClusterMap, uint8_t);
DECLARE_SOA_COLUMN(ProtonTpcNClsCrossedRows, protonTpcNClsCrossedRows, int16_t);
DECLARE_SOA_COLUMN(ProtonTpcNSigmaPr, protonTpcNSigmaPr, float); //! NaN without TPC (TOF)
DECLARE_SOA_COLUMN(ProtonTpcNSigmaPi, protonTpcNSigmaPi, float);
DECLARE_SOA_COLUMN(ProtonTpcNSigmaKa, protonTpcNSigmaKa, float);
DECLARE_SOA_COLUMN(ProtonTofNSigmaPr, protonTofNSigmaPr, float);
DECLARE_SOA_COLUMN(ProtonTofNSigmaPi, protonTofNSigmaPi, float);
DECLARE_SOA_COLUMN(ProtonTofNSigmaKa, protonTofNSigmaKa, float);
DECLARE_SOA_COLUMN(ProtonBdtScore, protonBdtScore, float);
DECLARE_SOA_COLUMN(PionDcaXY, pionDcaXY, float);
DECLARE_SOA_COLUMN(PionDcaZ, pionDcaZ, float);
DECLARE_SOA_COLUMN(PionDcaXYSig, pionDcaXYSig, float);
DECLARE_SOA_COLUMN(PionDcaZSig, pionDcaZSig, float);
DECLARE_SOA_COLUMN(PionRadiusIU, pionRadiusIU, float);
DECLARE_SOA_COLUMN(PionItsClusterMap, pionItsClusterMap, uint8_t);
DECLARE_SOA_COLUMN(PionTpcNClsCrossedRows, pionTpcNClsCrossedRows, int16_t);
DECLARE_SOA_COLUMN(PionTpcNSigmaPr, pionTpcNSigmaPr, float); //! NaN without TPC (TOF)
DECLARE_SOA_COLUMN(PionTpcNSigmaPi, pionTpcNSigmaPi, float);
DECLARE_SOA_COLUMN(PionTpcNSigmaKa, pionTpcNSigmaKa, float);
DECLARE_SOA_COLUMN(PionTofNSigmaPr, pionTofNSigmaPr, float);
DECLARE_SOA_COLUMN(PionTofNSigmaPi, pionTofNSigmaPi, float);
DECLARE_SOA_COLUMN(PionTofNSigmaKa, pionTofNSigmaKa, float);
DECLARE_SOA_COLUMN(PionBdtScore, pionBdtScore, float);
DECLARE_SOA_COLUMN(KaonDcaXY, kaonDcaXY, float); //! -999 for V0s
DECLARE_SOA_COLUMN(KaonDcaZ, kaonDcaZ, float);
DECLARE_SOA_COLUMN(KaonDcaXYSig, kaonDcaXYSig, float);
DECLARE_SOA_COLUMN(KaonDcaZSig, kaonDcaZSig, float);
DECLARE_SOA_COLUMN(KaonRadiusIU, kaonRadiusIU, float);
DECLARE_SOA_COLUMN(KaonItsClusterMap, kaonItsClusterMap, uint8_t);
DECLARE_SOA_COLUMN(KaonTpcNClsCrossedRows, kaonTpcNClsCrossedRows, int16_t);
DECLARE_SOA_COLUMN(KaonTpcNSigmaPr, kaonTpcNSigmaPr, float); //! NaN without TPC (TOF)
DECLARE_SOA_COLUMN(KaonTpcNSigmaPi, kaonTpcNSigmaPi, float);
DECLARE_SOA_COLUMN(KaonTpcNSigmaKa, kaonTpcNSigmaKa, float);
DECLARE_SOA_COLUMN(KaonTofNSigmaPr, kaonTofNSigmaPr, float);
DECLARE_SOA_COLUMN(KaonTofNSigmaPi, kaonTofNSigmaPi, float);
DECLARE_SOA_COLUMN(KaonTofNSigmaKa, kaonTofNSigmaKa, float);
DECLARE_SOA_COLUMN(KaonBdtScore, kaonBdtScore, float);
DECLARE_SOA_COLUMN(DaughterDetectorMap, daughterDetectorMap, uint16_t); //! As DOmegaPrefilter: V0 proton, pion; cascade kaon, proton, pion
// MC truth
DECLARE_SOA_COLUMN(IsTrueV0, isTrueV0, bool);                                      //! The V0 (cascade rows: the V0 of the cascade) is a true Lambda of the sign
DECLARE_SOA_COLUMN(IsTrue, isTrue, bool);                                          //! The candidate is a true Lambda (V0 rows) or Omega (cascade rows)
DECLARE_SOA_COLUMN(OriginV0, originV0, uint8_t);                                   //! Origin of the true Lambda (CandidateOrigin of doubleOmegaTrackIndexSkimCreator.cxx)
DECLARE_SOA_COLUMN(Origin, origin, uint8_t);                                       //! Origin of the true candidate
DECLARE_SOA_COLUMN(MotherPdgCode, motherPdgCode, int);                             //! Of the mother of the true candidate, 0 if not true
DECLARE_SOA_COLUMN(PtMC, ptMC, float);                                             //! Of the true candidate, -999 if not true
DECLARE_SOA_COLUMN(DecayRadiusMC, decayRadiusMC, float);                           //! Of the true candidate (production radius of its daughters), -999 if not true
DECLARE_SOA_COLUMN(DoubleOmegaDecayLength, doubleOmegaDecayLength, float);         //! 3D decay length of the double-Omega ancestor (cm), -999 if none
DECLARE_SOA_COLUMN(DoubleOmegaCt, doubleOmegaCt, float);                           //! Its proper decay length L m / p (cm), -999 if none
DECLARE_SOA_COLUMN(DoubleOmegaPt, doubleOmegaPt, float);                           //! Its generated pT (GeV/c), -999 if none
DECLARE_SOA_COLUMN(NDaughtersFromDoubleOmega, nDaughtersFromDoubleOmega, uint8_t); //! Prongs (of 2 or 3) with a double Omega among their ancestors, true or not
DECLARE_SOA_COLUMN(NDoubleOmegas, nDoubleOmegas, uint8_t);                         //! Different double Omegas among the ancestors of the prongs (>= 2: combination of two double Omegas, absent in data)
DECLARE_SOA_COLUMN(McKey, mcKey, int64_t);                                         //! Of the true candidate, as DOmegaTrackTrain, -1 if not true
} // namespace domegav0casctrain

DECLARE_SOA_TABLE(DOmegaV0CascTrain, "AOD", "DOMEGAV0CASCTRN", //! Training sample of the V0 and cascade selection
                  domegav0casctrain::IsCascade, domegav0casctrain::Sign, domegav0casctrain::Pt, domegav0casctrain::Eta,
                  domegav0casctrain::MassIU, domegav0casctrain::Mass, domegav0casctrain::MassXi, domegav0casctrain::NumContrib,
                  domegav0casctrain::V0Radius, domegav0casctrain::V0DcaDaughters, domegav0casctrain::V0Pt, domegav0casctrain::V0MassFit, domegav0casctrain::V0MassK0s,
                  domegav0casctrain::V0CosPA, domegav0casctrain::V0DcaToPV,
                  domegav0casctrain::CascRadius, domegav0casctrain::CascDcaDaughters, domegav0casctrain::V0CosPAToCasc, domegav0casctrain::V0DcaToCasc,
                  domegav0casctrain::V0DecayLengthFromCasc, domegav0casctrain::V0CtFromCasc,
                  domegav0casctrain::CascCosPA, domegav0casctrain::CascDcaToPV,
                  domegav0casctrain::ProtonDcaXY, domegav0casctrain::ProtonDcaZ, domegav0casctrain::ProtonDcaXYSig, domegav0casctrain::ProtonDcaZSig,
                  domegav0casctrain::ProtonRadiusIU, domegav0casctrain::ProtonItsClusterMap, domegav0casctrain::ProtonTpcNClsCrossedRows,
                  domegav0casctrain::ProtonTpcNSigmaPr, domegav0casctrain::ProtonTpcNSigmaPi, domegav0casctrain::ProtonTpcNSigmaKa, domegav0casctrain::ProtonTofNSigmaPr, domegav0casctrain::ProtonTofNSigmaPi, domegav0casctrain::ProtonTofNSigmaKa,
                  domegav0casctrain::ProtonBdtScore,
                  domegav0casctrain::PionDcaXY, domegav0casctrain::PionDcaZ, domegav0casctrain::PionDcaXYSig, domegav0casctrain::PionDcaZSig,
                  domegav0casctrain::PionRadiusIU, domegav0casctrain::PionItsClusterMap, domegav0casctrain::PionTpcNClsCrossedRows,
                  domegav0casctrain::PionTpcNSigmaPr, domegav0casctrain::PionTpcNSigmaPi, domegav0casctrain::PionTpcNSigmaKa, domegav0casctrain::PionTofNSigmaPr, domegav0casctrain::PionTofNSigmaPi, domegav0casctrain::PionTofNSigmaKa,
                  domegav0casctrain::PionBdtScore,
                  domegav0casctrain::KaonDcaXY, domegav0casctrain::KaonDcaZ, domegav0casctrain::KaonDcaXYSig, domegav0casctrain::KaonDcaZSig,
                  domegav0casctrain::KaonRadiusIU, domegav0casctrain::KaonItsClusterMap, domegav0casctrain::KaonTpcNClsCrossedRows,
                  domegav0casctrain::KaonTpcNSigmaPr, domegav0casctrain::KaonTpcNSigmaPi, domegav0casctrain::KaonTpcNSigmaKa, domegav0casctrain::KaonTofNSigmaPr, domegav0casctrain::KaonTofNSigmaPi, domegav0casctrain::KaonTofNSigmaKa,
                  domegav0casctrain::KaonBdtScore,
                  domegav0casctrain::DaughterDetectorMap,
                  domegav0casctrain::IsTrueV0, domegav0casctrain::IsTrue, domegav0casctrain::OriginV0, domegav0casctrain::Origin,
                  domegav0casctrain::MotherPdgCode, domegav0casctrain::PtMC, domegav0casctrain::DecayRadiusMC,
                  domegav0casctrain::DoubleOmegaDecayLength, domegav0casctrain::DoubleOmegaCt, domegav0casctrain::DoubleOmegaPt,
                  domegav0casctrain::NDaughtersFromDoubleOmega, domegav0casctrain::NDoubleOmegas, domegav0casctrain::McKey);
} // namespace o2::aod

#endif // PWGLF_DATAMODEL_LFDOUBLEOMEGATRACKTABLES_H_
