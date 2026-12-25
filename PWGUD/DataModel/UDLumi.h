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

#ifndef PWGUD_DATAMODEL_UDLUMI_H_
#define PWGUD_DATAMODEL_UDLUMI_H_

#include <Framework/ASoA.h>

#include <cstdint>

namespace o2::aod
{
namespace udtf
{
DECLARE_SOA_COLUMN(RunNumber, runNumber, int);
DECLARE_SOA_COLUMN(TfId, tfId, uint32_t);
DECLARE_SOA_COLUMN(FirstBC, firstBC, uint64_t);
DECLARE_SOA_COLUMN(RofLength, rofLength, int16_t); //! ITS ROF length in BCs
DECLARE_SOA_COLUMN(RofOffset, rofOffset, int16_t); //! ITS ROF offset in BCs
DECLARE_SOA_COLUMN(RctMask, rctMask, uint32_t);
} // namespace udtf

DECLARE_SOA_TABLE(UDTFs, "AOD", "UDTF", //! One row per recorded TF
                  o2::soa::Index<>, udtf::RunNumber, udtf::TfId, udtf::FirstBC, udtf::RofLength, udtf::RofOffset, udtf::RctMask);

namespace udbc
{
enum SelFlag : uint32_t {
  NoSelFlags = 0u,
  UPCMode = 1u << 0u,             //! ROF reconstructed with UPCMode
  NoCollInRofStrict = 1u << 1u,   //! Collisions in ROF strict pileup selection
  NoCollInRofStandard = 1u << 2u, //! Collisions in ROF standard pileup selection
  IsGoodITSLayer3 = 1u << 3u,     //! This BC passes the ITS layer 3 selection
  IsGoodITSLayer0123 = 1u << 4u,  //! This BC passes the ITS layers 0–3 selection
  IsGoodITSLayersAll = 1u << 5u,  //! This BC passes the all-ITS-layers selection
};

enum TriggerFlag : uint32_t {
  NoTriggerFlags = 0u,
  TVX = 1u << 0u,
  TCE = 1u << 1u,
  VCH = 1u << 2u,
  ZNA = 1u << 3u,
  ZNC = 1u << 4u,
};

DECLARE_SOA_INDEX_COLUMN_FULL(UDTF, udTF, int32_t, UDTFs, "");
DECLARE_SOA_COLUMN(BCInTF, bcInTF, uint32_t); //! Offset from the linked TF start, in BCs
DECLARE_SOA_COLUMN(TriggerFlags, triggerFlags, uint8_t);
DECLARE_SOA_COLUMN(SelFlags, selFlags, uint8_t); //! ROF UPC and pileup bits, plus ITS quality bits for this BC
DECLARE_SOA_COLUMN(SumAmpFT0A, sumAmpFT0A, float);
DECLARE_SOA_COLUMN(SumAmpFT0C, sumAmpFT0C, float);
DECLARE_SOA_COLUMN(SumAmpFV0A, sumAmpFV0A, float);
DECLARE_SOA_COLUMN(NProxyTracks, nProxyTracks, uint16_t); //! Sum of per-collision track occupancy proxies at the matched BC
} // namespace udbc

DECLARE_SOA_TABLE(UDBCs, "AOD", "UDBC", //! Sparse BC activity and selections linked to its TF
                  udbc::UDTFId, udbc::BCInTF, udbc::TriggerFlags, udbc::SelFlags, udbc::SumAmpFT0A, udbc::SumAmpFT0C,
                  udbc::SumAmpFV0A, udbc::NProxyTracks);
} // namespace o2::aod

#endif // PWGUD_DATAMODEL_UDLUMI_H_
