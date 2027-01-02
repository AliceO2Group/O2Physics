// Copyright 2019-2026 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

/// \file CharmHadronsTrackFemtoTables.h
/// \brief Tables of the charm hadron-track femtoscopy tasks: MC truth of the paired particles and additional information for the offline analysis of the pairs
///
/// \author Ruiqi Yin <ruiqi.yin@cern.ch>, Fudan University

#ifndef PWGHF_HFC_DATAMODEL_CHARMHADRONSTRACKFEMTOTABLES_H_
#define PWGHF_HFC_DATAMODEL_CHARMHADRONSTRACKFEMTOTABLES_H_

#include "PWGCF/DataModel/FemtoDerived.h"

#include "Common/DataModel/TrackSelectionTables.h"

#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>

namespace o2::aod
{
// Generated particle matched to a charm-hadron candidate or to a track, and its history.
// The indices refer to the MC particle table of the input and can only be compared within a collision.
namespace hf_femto_truth
{
DECLARE_SOA_COLUMN(PdgCode, pdgCode, int);                 //! PDG code, 0 without a matched MC particle
DECLARE_SOA_COLUMN(PtGen, ptGen, float);                   //! Generated transverse momentum (GeV/c)
DECLARE_SOA_COLUMN(EtaGen, etaGen, float);                 //! Generated pseudorapidity
DECLARE_SOA_COLUMN(PhiGen, phiGen, float);                 //! Generated azimuthal angle
DECLARE_SOA_COLUMN(PdgCodeMother, pdgCodeMother, int);     //! PDG code of the direct mother, 0 for particles from the hadronisation
DECLARE_SOA_COLUMN(PdgCodeAncestor, pdgCodeAncestor, int); //! PDG code of the first particle of the decay chain after the hadronisation (the particle itself if it has no mother)
DECLARE_SOA_COLUMN(IdAncestor, idAncestor, int);           //! Index of the ancestor, -1 without a matched MC particle; the same for all particles from one decay chain
DECLARE_SOA_COLUMN(IdCharmHadron, idCharmHadron, int);     //! Index of the last charm hadron in the decay chain (the particle itself if it is a charm hadron), -1 if there is none
DECLARE_SOA_COLUMN(IdParton, idParton, int);               //! Index of the first parton after the initial collision in the history of the particle, -1 if there is none
DECLARE_SOA_COLUMN(AbsEtaMaxDau, absEtaMaxDau, float);     //! Largest |eta| of the final daughters (p, K, pi) of a generated charm hadron, -1 for other particles
DECLARE_SOA_COLUMN(PtMinDau, ptMinDau, float);             //! Smallest pT of the final daughters (p, K, pi) of a generated charm hadron, -1 for other particles (GeV/c)
} // namespace hf_femto_truth

// Common columns of the MC-truth tables
#define HF_FEMTO_TRUTH_COLUMNS       \
  hf_femto_truth::PdgCode,           \
    hf_femto_truth::PtGen,           \
    hf_femto_truth::EtaGen,          \
    hf_femto_truth::PhiGen,          \
    hf_femto_truth::PdgCodeMother,   \
    hf_femto_truth::PdgCodeAncestor, \
    hf_femto_truth::IdAncestor,      \
    hf_femto_truth::IdCharmHadron,   \
    hf_femto_truth::IdParton

// MC truth for the Λc± and Ξc± channels, filled by the producer
DECLARE_SOA_TABLE(FDHfCandTruths, "AOD", "FDHFCANDTRUTH", //! Truth of the charm-hadron candidates, joinable with FDHfCand3Prong (Λc±) or FDHfCand3ProngXic (Ξc±)
                  o2::soa::Marker<1>,
                  HF_FEMTO_TRUTH_COLUMNS);
DECLARE_SOA_TABLE(FDHfPartTruths, "AOD", "FDHFPARTTRUTH", //! Truth of the tracks, joinable with FDParticles
                  o2::soa::Marker<2>,
                  HF_FEMTO_TRUTH_COLUMNS);
DECLARE_SOA_TABLE(FDHfGenTruths, "AOD", "FDHFGENTRUTH", //! Truth of the generated particles, joinable with FDHfCandMCGen
                  HF_FEMTO_TRUTH_COLUMNS,
                  hf_femto_truth::AbsEtaMaxDau,
                  hf_femto_truth::PtMinDau);

// MC truth for the Λc± and Ξc± channels, filled by the pairing task
DECLARE_SOA_TABLE(FDHfCharmTruths, "AOD", "FDHFCHARMTRUTH", //! Truth of the charm hadrons, joinable with FDHfCharm3Prong
                  o2::soa::Marker<3>,
                  HF_FEMTO_TRUTH_COLUMNS);
DECLARE_SOA_TABLE(FDHfTrkTruths, "AOD", "FDHFTRKTRUTH", //! Truth of the tracks, joinable with FDHfTrk
                  o2::soa::Marker<4>,
                  HF_FEMTO_TRUTH_COLUMNS);

// Additional information for the offline analysis of the pairs in data and MC, filled by the pairing task
DECLARE_SOA_TABLE(FDHfCharmProngs, "AOD", "FDHFCHARMPRONG", //! Prongs of the charm hadrons, joinable with FDHfCharm3Prong
                  fdhf::CandidateSelFlag,
                  fdhf::Prong0Pt,
                  fdhf::Prong1Pt,
                  fdhf::Prong2Pt,
                  fdhf::Prong0Eta,
                  fdhf::Prong1Eta,
                  fdhf::Prong2Eta,
                  fdhf::Prong0Phi,
                  fdhf::Prong1Phi,
                  fdhf::Prong2Phi);
DECLARE_SOA_TABLE(FDHfCharmXiDaus, "AOD", "FDHFCHARMXIDAU", //! Daughters of the Ξ± (prong 0) of the Ξc±, joinable with FDHfCharm3Prong in the Ξc± channel
                  fdhf::CascBachelorTrackId,
                  fdhf::CascPosTrackId,
                  fdhf::CascNegTrackId,
                  fdhf::CascBachelorPt,
                  fdhf::CascPosPt,
                  fdhf::CascNegPt,
                  fdhf::CascBachelorEta,
                  fdhf::CascPosEta,
                  fdhf::CascNegEta,
                  fdhf::CascBachelorPhi,
                  fdhf::CascPosPhi,
                  fdhf::CascNegPhi);
DECLARE_SOA_TABLE(FDHfTrkExtras, "AOD", "FDHFTRKEXTRA", //! Quality and PID of the tracks, joinable with FDHfTrk
                  track::DcaZ,
                  track::TPCNClsShared,
                  track::TPCInnerParam,
                  femtodreamparticle::ITSNCls,
                  femtodreamparticle::ITSNClsInnerBarrel,
                  femtodreamparticle::TPCNSigmaEl,
                  femtodreamparticle::TPCNSigmaPi,
                  femtodreamparticle::TPCNSigmaKa,
                  femtodreamparticle::TPCNSigmaPr,
                  femtodreamparticle::TOFNSigmaPi,
                  femtodreamparticle::TOFNSigmaKa,
                  femtodreamparticle::TOFNSigmaPr);
DECLARE_SOA_TABLE(FDHfCollExtras, "AOD", "FDHFCOLLEXTRA", //! Multiplicity percentile, transverse sphericity and magnetic field (T) of the collisions, joinable with FDHfColl
                  femtodreamcollision::MultV0M,
                  femtodreamcollision::Sphericity,
                  femtodreamcollision::MagField);
} // namespace o2::aod

#endif // PWGHF_HFC_DATAMODEL_CHARMHADRONSTRACKFEMTOTABLES_H_
