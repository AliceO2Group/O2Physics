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
#ifndef PWGLF_DATAMODEL_LFHYPERONPAIRS_H_
#define PWGLF_DATAMODEL_LFHYPERONPAIRS_H_

#include <Framework/AnalysisDataModel.h>

#include <cstdint>

namespace o2::aod
{
namespace hyp
{
DECLARE_SOA_COLUMN(Centrality, centrality, float);            // FT0C, -1 if absent
DECLARE_SOA_COLUMN(Sel8Flag, sel8Flag, int);                  // -1 if absent
DECLARE_SOA_COLUMN(FirstInEvent, firstInEvent, std::uint8_t); // first stored row, before local cuts
DECLARE_SOA_COLUMN(BaryonSign, baryonSign, int);
DECLARE_SOA_COLUMN(LambdaMass, lambdaMass, float);
DECLARE_SOA_COLUMN(LambdaPiMass, lambdaPiMass, float); // zero for standalone V0
DECLARE_SOA_COLUMN(Px, px, float);
DECLARE_SOA_COLUMN(Py, py, float);
DECLARE_SOA_COLUMN(Pz, pz, float);
// Opaque daughter keys within an event, not references to stored tracks.
DECLARE_SOA_COLUMN(PosKey, posKey, int);
DECLARE_SOA_COLUMN(NegKey, negKey, int);
DECLARE_SOA_COLUMN(BachKey, bachKey, int); // -1 for standalone V0
DECLARE_SOA_COLUMN(Radius, radius, float);
DECLARE_SOA_COLUMN(CosPA, cosPA, float);
DECLARE_SOA_COLUMN(V0Dca, v0Dca, float);
DECLARE_SOA_COLUMN(CascDca, cascDca, float);
} // namespace hyp
DECLARE_SOA_TABLE(HypCandidates, "AOD", "HYPCAND", hyp::FirstInEvent, collision::PosZ, hyp::Centrality, hyp::Sel8Flag, hyp::BaryonSign,
                  hyp::LambdaMass, hyp::LambdaPiMass, hyp::Px, hyp::Py, hyp::Pz,
                  hyp::PosKey, hyp::NegKey, hyp::BachKey, hyp::Radius, hyp::CosPA,
                  hyp::V0Dca, hyp::CascDca);
} // namespace o2::aod
#endif // PWGLF_DATAMODEL_LFHYPERONPAIRS_H_
