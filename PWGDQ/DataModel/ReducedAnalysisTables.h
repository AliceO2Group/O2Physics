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
/// \author Alexander Tiekoetter <alexander.tiekoetter@cern.ch>
/// \file ReducedAnalysisTables.h
/// \brief Columns and tables for DQ reader workflows

#ifndef PWGDQ_DATAMODEL_REDUCEDANALYSISTABLES_H_
#define PWGDQ_DATAMODEL_REDUCEDANALYSISTABLES_H_

#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/DataTypes.h>

#include <cstdint>

namespace o2::aod
{
namespace dqanalysisflags
{

// Event and track selection
DECLARE_SOA_COLUMN(MixingHash, mixingHash, int);                                     //! Hash used in event mixing
DECLARE_SOA_BITMAP_COLUMN(IsEventSelected, isEventSelected, 32);                     //! Event-selection bitmap
DECLARE_SOA_BITMAP_COLUMN(IsBarrelSelected, isBarrelSelected, 32);                   //! Barrel-track selection bitmap
DECLARE_SOA_COLUMN(BarrelAmbiguityInBunch, barrelAmbiguityInBunch, int8_t);          //! Barrel-track in-bunch ambiguity
DECLARE_SOA_COLUMN(BarrelAmbiguityOutOfBunch, barrelAmbiguityOutOfBunch, int8_t);    //! Barrel-track out-of-bunch ambiguity
DECLARE_SOA_BITMAP_COLUMN(IsBarrelSelectedPrefilter, isBarrelSelectedPrefilter, 32); //! Barrel-track prefilter bitmap
DECLARE_SOA_BITMAP_COLUMN(IsMuonSelected, isMuonSelected, 32);                       //! Muon-track selection bitmap
DECLARE_SOA_COLUMN(MuonAmbiguityInBunch, muonAmbiguityInBunch, int8_t);              //! Muon-track in-bunch ambiguity
DECLARE_SOA_COLUMN(MuonAmbiguityOutOfBunch, muonAmbiguityOutOfBunch, int8_t);        //! Muon-track out-of-bunch ambiguity

// B-meson candidate: event information, kinematics and vertexing
DECLARE_SOA_COLUMN(RunNumber, runNumber, uint64_t);
DECLARE_SOA_COLUMN(EventIdx, eventIdx, uint64_t);
DECLARE_SOA_COLUMN(EventTimestamp, eventTimestamp, uint64_t);
DECLARE_SOA_COLUMN(MassBcandidate, massBcandidate, float);
DECLARE_SOA_COLUMN(MassDileptonCandidate, massDileptonCandidate, float);
DECLARE_SOA_COLUMN(DeltaMassBcandidate, deltaMassBcandidate, float);
DECLARE_SOA_COLUMN(PtBCandidate, ptBCandidate, float);
DECLARE_SOA_COLUMN(EtaBcandidate, etaBcandidate, float);
DECLARE_SOA_COLUMN(PhiBcandidate, phiBcandidate, float);
DECLARE_SOA_COLUMN(RapBcandidate, rapBcandidate, float);
DECLARE_SOA_COLUMN(LxyBcandidate, lxyBcandidate, float);
DECLARE_SOA_COLUMN(LxyBcandidateErr, lxyBcandidateErr, float);
DECLARE_SOA_COLUMN(LxyzBcandidate, lxyzBcandidate, float);
DECLARE_SOA_COLUMN(LxyzBcandidateErr, lxyzBcandidateErr, float);
DECLARE_SOA_COLUMN(LzBcandidate, lzBcandidate, float);
DECLARE_SOA_COLUMN(LzBcandidateErr, lzBcandidateErr, float);
DECLARE_SOA_COLUMN(TauxyBcandidate, tauxyBcandidate, float);
DECLARE_SOA_COLUMN(TauxyBcandidateErr, tauxyBcandidateErr, float);
DECLARE_SOA_COLUMN(TauzBcandidate, tauzBcandidate, float);
DECLARE_SOA_COLUMN(TauzBcandidateErr, tauzBcandidateErr, float);
DECLARE_SOA_COLUMN(CosPBcandidate, cosPBcandidate, float);
DECLARE_SOA_COLUMN(Chi2Bcandidate, chi2Bcandidate, float);

// Constituent track indices and kinematics
DECLARE_SOA_COLUMN(GlobalIndexassoc, globalIndexassoc, uint64_t);
DECLARE_SOA_COLUMN(GlobalIndexleg1, globalIndexleg1, uint64_t);
DECLARE_SOA_COLUMN(GlobalIndexleg2, globalIndexleg2, uint64_t);
DECLARE_SOA_COLUMN(Ptassoc, ptassoc, float);
DECLARE_SOA_COLUMN(PINassoc, pINassoc, float);
DECLARE_SOA_COLUMN(Etaassoc, etaassoc, float);
DECLARE_SOA_COLUMN(Phiassoc, phiassoc, float);
DECLARE_SOA_COLUMN(Ptpair, ptpair, float);
DECLARE_SOA_COLUMN(Etapair, etapair, float);
DECLARE_SOA_COLUMN(Ptleg1, ptleg1, float);
DECLARE_SOA_COLUMN(PINleg1, pINleg1, float);
DECLARE_SOA_COLUMN(Etaleg1, etaleg1, float);
DECLARE_SOA_COLUMN(Phileg1, phileg1, float);
DECLARE_SOA_COLUMN(Ptleg2, ptleg2, float);
DECLARE_SOA_COLUMN(PINleg2, pINleg2, float);
DECLARE_SOA_COLUMN(Etaleg2, etaleg2, float);
DECLARE_SOA_COLUMN(Phileg2, phileg2, float);

// Constituent PID
DECLARE_SOA_COLUMN(TpcNSigmaKaAssoc, tpcNSigmaKaAssoc, float);
DECLARE_SOA_COLUMN(TpcNSigmaPiAssoc, tpcNSigmaPiAssoc, float);
DECLARE_SOA_COLUMN(TpcNSigmaPrAssoc, tpcNSigmaPrAssoc, float);
DECLARE_SOA_COLUMN(TofNSigmaKaAssoc, tofNSigmaKaAssoc, float);
DECLARE_SOA_COLUMN(TpcNSigmaElLeg1, tpcNSigmaElLeg1, float);
DECLARE_SOA_COLUMN(TpcNSigmaPiLeg1, tpcNSigmaPiLeg1, float);
DECLARE_SOA_COLUMN(TpcNSigmaPrLeg1, tpcNSigmaPrLeg1, float);
DECLARE_SOA_COLUMN(TpcNSigmaElLeg2, tpcNSigmaElLeg2, float);
DECLARE_SOA_COLUMN(TpcNSigmaPiLeg2, tpcNSigmaPiLeg2, float);
DECLARE_SOA_COLUMN(TpcNSigmaPrLeg2, tpcNSigmaPrLeg2, float);

// Constituent track quality and selection
DECLARE_SOA_COLUMN(ItsClusterMapAssoc, itsClusterMapAssoc, uint8_t);
DECLARE_SOA_COLUMN(ItsClusterMapLeg1, itsClusterMapLeg1, uint8_t);
DECLARE_SOA_COLUMN(ItsClusterMapLeg2, itsClusterMapLeg2, uint8_t);
DECLARE_SOA_COLUMN(ItsChi2Assoc, itsChi2Assoc, float);
DECLARE_SOA_COLUMN(ItsChi2Leg1, itsChi2Leg1, float);
DECLARE_SOA_COLUMN(ItsChi2Leg2, itsChi2Leg2, float);
DECLARE_SOA_COLUMN(TpcNclsAssoc, tpcNclsAssoc, float);
DECLARE_SOA_COLUMN(TpcNclsLeg1, tpcNclsLeg1, float);
DECLARE_SOA_COLUMN(TpcNclsLeg2, tpcNclsLeg2, float);
DECLARE_SOA_COLUMN(TpcChi2Assoc, tpcChi2Assoc, float);
DECLARE_SOA_COLUMN(TpcChi2Leg1, tpcChi2Leg1, float);
DECLARE_SOA_COLUMN(TpcChi2Leg2, tpcChi2Leg2, float);
DECLARE_SOA_BITMAP_COLUMN(IsJpsiFromBSelected, isJpsiFromBSelected, 32);

// Dielectron candidate kinematics, decay lengths and primary vertex
DECLARE_SOA_COLUMN(Massee, massee, float);
DECLARE_SOA_COLUMN(Ptee, ptee, float);
DECLARE_SOA_COLUMN(Etaee, etaee, float);
DECLARE_SOA_COLUMN(Rapee, rapee, float);
DECLARE_SOA_COLUMN(Phiee, phiee, float);
DECLARE_SOA_COLUMN(Lxyee, lxyee, float); //! Projected transverse pseudo-proper decay time (existing convention)
DECLARE_SOA_COLUMN(LxyeePoleMass, lxyeePoleMass, float);
DECLARE_SOA_COLUMN(LRecalxyeePoleMass, lRecalxyeePoleMass, float); //! Retained legacy column declaration
DECLARE_SOA_COLUMN(Lzee, lzee, float);                             //! Projected longitudinal pseudo-proper decay time (existing convention)
DECLARE_SOA_COLUMN(LxyeePoleMassPVrecomputed, lxyeePoleMassPVrecomputed, float);
DECLARE_SOA_COLUMN(Vx, vx, float);
DECLARE_SOA_COLUMN(Vy, vy, float);
DECLARE_SOA_COLUMN(Vz, vz, float);
DECLARE_SOA_COLUMN(DcaXY1, dcaXY1, float);
DECLARE_SOA_COLUMN(DcaZ1, dcaZ1, float);
DECLARE_SOA_COLUMN(DcaXY2, dcaXY2, float);
DECLARE_SOA_COLUMN(DcaZ2, dcaZ2, float);

// Additional dielectron ML and association information
DECLARE_SOA_COLUMN(PairSign, pairSign, int8_t);            //! Sum of the two leg charges
DECLARE_SOA_COLUMN(PairFilter, pairFilter, uint32_t);      //! Pair-selection bits and ambiguity bits 28-31
DECLARE_SOA_COLUMN(McDecision, mcDecision, uint32_t);      //! MC signal bitmap; zero in data
DECLARE_SOA_COLUMN(CorrAssoc, corrAssoc, bool);            //! Correct collision association (MC); true in extended data table
DECLARE_SOA_COLUMN(TauxyeeErr, tauxyeeErr, float);         //! kVertexingTauxyErr (ns, reconstructed mass)
DECLARE_SOA_COLUMN(TauzeeErr, tauzeeErr, float);           //! kVertexingTauzErr (ns, reconstructed mass)
DECLARE_SOA_COLUMN(LxyeeProjected, lxyeeProjected, float); //! kVertexingLxyProjected
DECLARE_SOA_COLUMN(LxyeeOverErr, lxyeeOverErr, float);     //! kVertexingLxyOverErr
DECLARE_SOA_COLUMN(Lxyzee, lxyzee, float);                 //! kVertexingLxyz
DECLARE_SOA_COLUMN(LxyzeeOverErr, lxyzeeOverErr, float);   //! kVertexingLxyzOverErr
DECLARE_SOA_COLUMN(Chi2PCAee, chi2PCAee, float);           //! kVertexingChi2PCA
DECLARE_SOA_COLUMN(CosPAee, cosPAee, float);               //! kCosPointingAngle
DECLARE_SOA_COLUMN(DcaXYOverSig1, dcaXYOverSig1, float);
DECLARE_SOA_COLUMN(DcaZOverSig1, dcaZOverSig1, float);
DECLARE_SOA_COLUMN(DcaXYOverSig2, dcaXYOverSig2, float);
DECLARE_SOA_COLUMN(DcaZOverSig2, dcaZOverSig2, float);
DECLARE_SOA_COLUMN(AmbiguousInBunchPairs, ambiguousInBunchPairs, bool);
DECLARE_SOA_COLUMN(AmbiguousOutOfBunchPairs, ambiguousOutOfBunchPairs, bool);

// Event multiplicity and centrality
DECLARE_SOA_COLUMN(MultiplicityFT0A, multiplicityFT0A, float);
DECLARE_SOA_COLUMN(MultiplicityFT0C, multiplicityFT0C, float);
DECLARE_SOA_COLUMN(PercentileFT0M, percentileFT0M, float);
DECLARE_SOA_COLUMN(PercentileFT0C, percentileFT0C, float);
DECLARE_SOA_COLUMN(MultiplicityNContrib, multiplicityNContrib, float);

// Dilepton-hadron correlations
DECLARE_SOA_COLUMN(DeltaEta, deltaEta, float);
DECLARE_SOA_COLUMN(DeltaPhi, deltaPhi, float);

// MC-specific B-meson quantities
DECLARE_SOA_COLUMN(McLxyBCandidate, mcLxyBCandidate, float);
DECLARE_SOA_COLUMN(McLxyzBCandidate, mcLxyzBCandidate, float);
DECLARE_SOA_COLUMN(McLzBCandidate, mcLzBCandidate, float);
DECLARE_SOA_COLUMN(McTauxyBCandidate, mcTauxyBCandidate, float);
DECLARE_SOA_COLUMN(McTauzBCandidate, mcTauzBCandidate, float);
DECLARE_SOA_COLUMN(McCosPBCandidate, mcCosPBCandidate, float);
DECLARE_SOA_COLUMN(McFlag, mcFlag, int8_t);

// Generated onia
DECLARE_SOA_COLUMN(OniaPt, oniaPt, float);
DECLARE_SOA_COLUMN(OniaY, oniaY, float);
DECLARE_SOA_COLUMN(OniaEta, oniaEta, float);
DECLARE_SOA_COLUMN(OniaPhi, oniaPhi, float);
DECLARE_SOA_COLUMN(OniaVz, oniaVz, float);
DECLARE_SOA_COLUMN(OniaVtxZ, oniaVtxZ, float);

} // namespace dqanalysisflags

// Selection and ambiguity tables

DECLARE_SOA_TABLE(EventCuts, "AOD", "DQANAEVCUTS", dqanalysisflags::IsEventSelected);
DECLARE_SOA_TABLE(BarrelTrackCuts, "AOD", "DQANATRKCUTS", dqanalysisflags::IsBarrelSelected);
DECLARE_SOA_TABLE(BarrelAmbiguities, "AOD", "DQBARRELAMB", dqanalysisflags::BarrelAmbiguityInBunch, dqanalysisflags::BarrelAmbiguityOutOfBunch);
DECLARE_SOA_TABLE(MuonTrackCuts, "AOD", "DQANAMUONCUTS", dqanalysisflags::IsMuonSelected);
DECLARE_SOA_TABLE(MuonAmbiguities, "AOD", "DQMUONAMB", dqanalysisflags::MuonAmbiguityInBunch, dqanalysisflags::MuonAmbiguityOutOfBunch);
DECLARE_SOA_TABLE(Prefilter, "AOD", "DQPREFILTER", dqanalysisflags::IsBarrelSelectedPrefilter);
DECLARE_SOA_TABLE(MixingHashes, "AOD", "DQANAMIXHASHA", dqanalysisflags::MixingHash);

// Candidate tables

// Direct data: original 57-column layout, including vertexing uncertainties.
DECLARE_SOA_TABLE(BmesonCandidates, "AOD", "DQBMESONS",
                  dqanalysisflags::RunNumber, dqanalysisflags::EventIdx, dqanalysisflags::EventTimestamp,
                  dqanalysisflags::MassBcandidate, dqanalysisflags::MassDileptonCandidate, dqanalysisflags::DeltaMassBcandidate,
                  dqanalysisflags::PtBCandidate, dqanalysisflags::EtaBcandidate, dqanalysisflags::PhiBcandidate, dqanalysisflags::RapBcandidate,
                  dqanalysisflags::LxyBcandidate, dqanalysisflags::LxyBcandidateErr, dqanalysisflags::LxyzBcandidate,
                  dqanalysisflags::LxyzBcandidateErr, dqanalysisflags::LzBcandidate, dqanalysisflags::LzBcandidateErr,
                  dqanalysisflags::TauxyBcandidate, dqanalysisflags::TauxyBcandidateErr, dqanalysisflags::TauzBcandidate,
                  dqanalysisflags::TauzBcandidateErr, dqanalysisflags::CosPBcandidate, dqanalysisflags::Chi2Bcandidate,
                  dqanalysisflags::GlobalIndexassoc, dqanalysisflags::GlobalIndexleg1, dqanalysisflags::GlobalIndexleg2,
                  dqanalysisflags::PINassoc, dqanalysisflags::Etaassoc, dqanalysisflags::Ptpair, dqanalysisflags::Etapair, dqanalysisflags::PINleg1,
                  dqanalysisflags::Etaleg1, dqanalysisflags::PINleg2, dqanalysisflags::Etaleg2,
                  dqanalysisflags::TpcNSigmaKaAssoc, dqanalysisflags::TpcNSigmaPiAssoc, dqanalysisflags::TpcNSigmaPrAssoc,
                  dqanalysisflags::TofNSigmaKaAssoc,
                  dqanalysisflags::TpcNSigmaElLeg1, dqanalysisflags::TpcNSigmaPiLeg1, dqanalysisflags::TpcNSigmaPrLeg1,
                  dqanalysisflags::TpcNSigmaElLeg2, dqanalysisflags::TpcNSigmaPiLeg2, dqanalysisflags::TpcNSigmaPrLeg2,
                  dqanalysisflags::ItsClusterMapAssoc, dqanalysisflags::ItsClusterMapLeg1, dqanalysisflags::ItsClusterMapLeg2,
                  dqanalysisflags::ItsChi2Assoc, dqanalysisflags::ItsChi2Leg1, dqanalysisflags::ItsChi2Leg2,
                  dqanalysisflags::TpcNclsAssoc, dqanalysisflags::TpcNclsLeg1, dqanalysisflags::TpcNclsLeg2,
                  dqanalysisflags::TpcChi2Assoc, dqanalysisflags::TpcChi2Leg1, dqanalysisflags::TpcChi2Leg2,
                  dqanalysisflags::IsJpsiFromBSelected, dqanalysisflags::IsBarrelSelected);

// Skimmed and direct MC: original 64-column layout. New description avoids collision with the 57-column data table.
DECLARE_SOA_TABLE(BmesonCandidatesMC, "AOD", "DQBMESONSMC",
                  dqanalysisflags::RunNumber, dqanalysisflags::EventIdx, dqanalysisflags::EventTimestamp,
                  dqanalysisflags::MassBcandidate, dqanalysisflags::MassDileptonCandidate, dqanalysisflags::DeltaMassBcandidate,
                  dqanalysisflags::PtBCandidate, dqanalysisflags::EtaBcandidate, dqanalysisflags::PhiBcandidate, dqanalysisflags::RapBcandidate,
                  dqanalysisflags::LxyBcandidate, dqanalysisflags::LxyBcandidateErr, dqanalysisflags::LxyzBcandidate,
                  dqanalysisflags::LxyzBcandidateErr, dqanalysisflags::LzBcandidate, dqanalysisflags::LzBcandidateErr,
                  dqanalysisflags::TauxyBcandidate, dqanalysisflags::TauxyBcandidateErr, dqanalysisflags::TauzBcandidate,
                  dqanalysisflags::TauzBcandidateErr, dqanalysisflags::CosPBcandidate, dqanalysisflags::Chi2Bcandidate,
                  dqanalysisflags::GlobalIndexassoc, dqanalysisflags::GlobalIndexleg1, dqanalysisflags::GlobalIndexleg2,
                  dqanalysisflags::PINassoc, dqanalysisflags::Etaassoc, dqanalysisflags::Ptpair, dqanalysisflags::Etapair, dqanalysisflags::PINleg1,
                  dqanalysisflags::Etaleg1, dqanalysisflags::PINleg2, dqanalysisflags::Etaleg2,
                  dqanalysisflags::TpcNSigmaKaAssoc, dqanalysisflags::TpcNSigmaPiAssoc, dqanalysisflags::TpcNSigmaPrAssoc,
                  dqanalysisflags::TofNSigmaKaAssoc,
                  dqanalysisflags::TpcNSigmaElLeg1, dqanalysisflags::TpcNSigmaPiLeg1, dqanalysisflags::TpcNSigmaPrLeg1,
                  dqanalysisflags::TpcNSigmaElLeg2, dqanalysisflags::TpcNSigmaPiLeg2, dqanalysisflags::TpcNSigmaPrLeg2,
                  dqanalysisflags::ItsClusterMapAssoc, dqanalysisflags::ItsClusterMapLeg1, dqanalysisflags::ItsClusterMapLeg2,
                  dqanalysisflags::ItsChi2Assoc, dqanalysisflags::ItsChi2Leg1, dqanalysisflags::ItsChi2Leg2,
                  dqanalysisflags::TpcNclsAssoc, dqanalysisflags::TpcNclsLeg1, dqanalysisflags::TpcNclsLeg2,
                  dqanalysisflags::TpcChi2Assoc, dqanalysisflags::TpcChi2Leg1, dqanalysisflags::TpcChi2Leg2,
                  dqanalysisflags::IsJpsiFromBSelected, dqanalysisflags::IsBarrelSelected,
                  dqanalysisflags::McLxyBCandidate, dqanalysisflags::McLxyzBCandidate, dqanalysisflags::McLzBCandidate,
                  dqanalysisflags::McTauxyBCandidate, dqanalysisflags::McTauzBCandidate, dqanalysisflags::McCosPBCandidate, dqanalysisflags::McFlag);

// Skimmed data: extended 44-column prompt/non-prompt separation table. Can also be used for MC after adapting the filling.
DECLARE_SOA_TABLE(JPsieeCandidates, "AOD", "DQPSEUDOPROPER",
                  dqanalysisflags::PairFilter, dqanalysisflags::McDecision,
                  dqanalysisflags::Massee, dqanalysisflags::Ptee, dqanalysisflags::Etaee, dqanalysisflags::Rapee, dqanalysisflags::Phiee,
                  dqanalysisflags::Lxyee, dqanalysisflags::LxyeePoleMass, dqanalysisflags::Lzee, dqanalysisflags::LxyeePoleMassPVrecomputed,
                  dqanalysisflags::TauxyeeErr, dqanalysisflags::TauzeeErr,
                  dqanalysisflags::LxyeeProjected, dqanalysisflags::LxyeeOverErr, dqanalysisflags::Lxyzee, dqanalysisflags::LxyzeeOverErr,
                  dqanalysisflags::Chi2PCAee, dqanalysisflags::CosPAee,
                  dqanalysisflags::Vx, dqanalysisflags::Vy, dqanalysisflags::Vz,
                  dqanalysisflags::Ptleg1, dqanalysisflags::Etaleg1, dqanalysisflags::DcaXY1, dqanalysisflags::DcaZ1, dqanalysisflags::DcaXYOverSig1,
                  dqanalysisflags::DcaZOverSig1,
                  dqanalysisflags::ItsClusterMapLeg1, dqanalysisflags::ItsChi2Leg1,
                  dqanalysisflags::Ptleg2, dqanalysisflags::Etaleg2, dqanalysisflags::DcaXY2, dqanalysisflags::DcaZ2, dqanalysisflags::DcaXYOverSig2,
                  dqanalysisflags::DcaZOverSig2,
                  dqanalysisflags::ItsClusterMapLeg2, dqanalysisflags::ItsChi2Leg2,
                  dqanalysisflags::AmbiguousInBunchPairs, dqanalysisflags::AmbiguousOutOfBunchPairs, dqanalysisflags::CorrAssoc,
                  dqanalysisflags::MultiplicityFT0C, dqanalysisflags::PercentileFT0C, dqanalysisflags::MultiplicityNContrib,
                  dqanalysisflags::TpcNSigmaElLeg1, dqanalysisflags::TpcNSigmaElLeg2, dqanalysisflags::MultiplicityFT0A, dqanalysisflags::PercentileFT0M);

// Skimmed data: J/psi-muon correlation table, 14 columns.
DECLARE_SOA_TABLE(JPsiMuonCandidates, "AOD", "DQJPSIMUONA",
                  dqanalysisflags::DeltaEta, dqanalysisflags::DeltaPhi,
                  dqanalysisflags::MassDileptonCandidate, dqanalysisflags::Ptpair, dqanalysisflags::Etapair, dqanalysisflags::Ptassoc,
                  dqanalysisflags::Etaassoc, dqanalysisflags::Phiassoc,
                  dqanalysisflags::Ptleg1, dqanalysisflags::Etaleg1, dqanalysisflags::Phileg1, dqanalysisflags::Ptleg2, dqanalysisflags::Etaleg2,
                  dqanalysisflags::Phileg2);

// Skimmed MC: J/psi-muon correlation table, 15 columns; separate description.
DECLARE_SOA_TABLE(JPsiMuonCandidatesMC, "AOD", "DQJPSIMUONMC",
                  dqanalysisflags::DeltaEta, dqanalysisflags::DeltaPhi,
                  dqanalysisflags::MassDileptonCandidate, dqanalysisflags::Ptpair, dqanalysisflags::Etapair, dqanalysisflags::Ptassoc,
                  dqanalysisflags::Etaassoc, dqanalysisflags::Phiassoc,
                  dqanalysisflags::Ptleg1, dqanalysisflags::Etaleg1, dqanalysisflags::Phileg1, dqanalysisflags::Ptleg2, dqanalysisflags::Etaleg2,
                  dqanalysisflags::Phileg2,
                  dqanalysisflags::McFlag);

// Generated onia: shared by both MC efficiency readers.
DECLARE_SOA_TABLE(OniaMCTruth, "AOD", "MCTRUTHONIA",
                  dqanalysisflags::OniaPt, dqanalysisflags::OniaEta, dqanalysisflags::OniaY, dqanalysisflags::OniaPhi, dqanalysisflags::OniaVz,
                  dqanalysisflags::OniaVtxZ,
                  dqanalysisflags::MultiplicityFT0A, dqanalysisflags::MultiplicityFT0C, dqanalysisflags::PercentileFT0M,
                  dqanalysisflags::MultiplicityNContrib);

} // namespace o2::aod

#endif // PWGDQ_DATAMODEL_REDUCEDANALYSISTABLES_H_
