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
/// \brief Tables of the charm hadron-track femtoscopy tasks with the MC truth of the paired particles
///
/// \author Ruiqi Yin <ruiqi.yin@cern.ch>, Fudan University

#ifndef PWGHF_HFC_DATAMODEL_CHARMHADRONSTRACKFEMTOTABLES_H_
#define PWGHF_HFC_DATAMODEL_CHARMHADRONSTRACKFEMTOTABLES_H_

#include <Framework/ASoA.h>

namespace o2::aod
{
// Generated particle matched to a charm-hadron candidate or to a track, and the decay chain it comes from
namespace hf_femto_truth
{
DECLARE_SOA_COLUMN(PdgCode, pdgCode, int);                 //! PDG code, 0 without a matched MC particle
DECLARE_SOA_COLUMN(PtGen, ptGen, float);                   //! Generated transverse momentum (GeV/c)
DECLARE_SOA_COLUMN(EtaGen, etaGen, float);                 //! Generated pseudorapidity
DECLARE_SOA_COLUMN(PhiGen, phiGen, float);                 //! Generated azimuthal angle
DECLARE_SOA_COLUMN(PdgCodeMother, pdgCodeMother, int);     //! PDG code of the direct mother, 0 for particles from the hadronisation
DECLARE_SOA_COLUMN(PdgCodeAncestor, pdgCodeAncestor, int); //! PDG code of the first particle of the decay chain after the hadronisation (the particle itself if it has no mother)
DECLARE_SOA_COLUMN(IdAncestor, idAncestor, int);           //! Index of the ancestor in the MC particle table, -1 without a matched MC particle; the same for all particles from one decay chain
} // namespace hf_femto_truth

// Definition of the MC-truth tables. They have the same columns and one row per row of the table given in the description.
// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define DECLARE_FEMTO_TRUTH_TABLE(_table_type_, _marker_value_, _description_)           \
  DECLARE_SOA_TABLE(_table_type_, "AOD", _description_, o2::soa::Marker<_marker_value_>, \
                    hf_femto_truth::PdgCode,                                             \
                    hf_femto_truth::PtGen,                                               \
                    hf_femto_truth::EtaGen,                                              \
                    hf_femto_truth::PhiGen,                                              \
                    hf_femto_truth::PdgCodeMother,                                       \
                    hf_femto_truth::PdgCodeAncestor,                                     \
                    hf_femto_truth::IdAncestor);

// Filled by the producer
DECLARE_FEMTO_TRUTH_TABLE(FDHfXicTruths, 1, "FDHFXICTRUTH");   //! Truth of the Ξc± candidates, joinable with FDHfCand3ProngXic
DECLARE_FEMTO_TRUTH_TABLE(FDHfPartTruths, 2, "FDHFPARTTRUTH"); //! Truth of the tracks, joinable with FDParticles
DECLARE_FEMTO_TRUTH_TABLE(FDHfGenTruths, 3, "FDHFGENTRUTH");   //! Truth of the generated particles, joinable with FDHfCandMCGen
// Filled by the pairing task
DECLARE_FEMTO_TRUTH_TABLE(FDHfCharmTruths, 4, "FDHFCHARMTRUTH"); //! Truth of the charm hadrons, joinable with FDHfCharm3Prong
DECLARE_FEMTO_TRUTH_TABLE(FDHfTrkTruths, 5, "FDHFTRKTRUTH");     //! Truth of the tracks, joinable with FDHfTrk
} // namespace o2::aod

#endif // PWGHF_HFC_DATAMODEL_CHARMHADRONSTRACKFEMTOTABLES_H_
