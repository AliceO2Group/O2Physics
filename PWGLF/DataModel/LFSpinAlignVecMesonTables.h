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

/// \file LFSpinAlignVecMesonTables.h
/// \brief Derived-data tables for K*0 and phi spin-alignment studies (tracks only: the K*0 and phi pairs are built in the analysis)

#ifndef PWGLF_DATAMODEL_LFSPINALIGNVECMESONTABLES_H_
#define PWGLF_DATAMODEL_LFSPINALIGNVECMESONTABLES_H_

#include "PWGLF/DataModel/EPCalibrationTables.h"

#include "Common/DataModel/Centrality.h"

#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>

#include <bit>
#include <cmath>
#include <cstdint>

namespace o2::aod
{
DECLARE_SOA_TABLE(SpinAlignEvents, "AOD", "SPINALIGNEVENT",
                  o2::soa::Index<>,
                  bc::RunNumber,
                  collision::PosZ,
                  cent::CentFT0M,
                  cent::CentFT0C,
                  epcalibrationtable::PsiFT0C,
                  epcalibrationtable::PsiFT0A,
                  epcalibrationtable::PsiTPC,
                  epcalibrationtable::QFT0C,
                  epcalibrationtable::QFT0A,
                  epcalibrationtable::QTPC);
using SpinAlignEvent = SpinAlignEvents::iterator;

namespace savmtrack
{
DECLARE_SOA_INDEX_COLUMN(SpinAlignEvent, spinAlignEvent);
// Compact storage (the table is the bulk of the derived data):
// - momentum components keep MomentumMantissaBits of the 23 float mantissa bits (relative precision 6e-5, far below
//   the tracking resolution), which makes them compress much better;
// - n-sigma values are stored as int8 in steps of 0.1, rounded away from zero, so that |stored| <= cut is the same
//   as |n-sigma| <= cut for every cut on the 0.1 grid (2.0, 2.5, 3.0, ...). Range +-12.7.
constexpr int MomentumMantissaBits = 14;

inline float truncateMomentum(float value)
{
  constexpr uint32_t Mask = ~((1u << (23 - MomentumMantissaBits)) - 1u);
  return std::bit_cast<float>(std::bit_cast<uint32_t>(value) & Mask);
}

inline int8_t packNSigma(float nSigma)
{
  constexpr float Steps = 10.f;
  constexpr float MaxSteps = 127.f;
  const float steps = std::ceil(std::abs(nSigma) * Steps);
  if (!(steps < MaxSteps)) { // also catches NaN and infinity
    return static_cast<int8_t>(nSigma < 0.f ? -MaxSteps : MaxSteps);
  }
  return static_cast<int8_t>(nSigma < 0.f ? -steps : steps);
}

DECLARE_SOA_COLUMN(Px, px, float); //! truncated to MomentumMantissaBits
DECLARE_SOA_COLUMN(Py, py, float); //! truncated to MomentumMantissaBits
DECLARE_SOA_COLUMN(Pz, pz, float); //! truncated to MomentumMantissaBits
DECLARE_SOA_COLUMN(Sign, sign, int8_t);
DECLARE_SOA_COLUMN(TPCNSigmaKa10, tpcNSigmaKa10, int8_t); //! TPC n-sigma (kaon) x 10, see packNSigma
DECLARE_SOA_COLUMN(TPCNSigmaPi10, tpcNSigmaPi10, int8_t); //! TPC n-sigma (pion) x 10
DECLARE_SOA_COLUMN(TOFNSigmaKa10, tofNSigmaKa10, int8_t); //! TOF n-sigma (kaon) x 10
DECLARE_SOA_COLUMN(TOFNSigmaPi10, tofNSigmaPi10, int8_t); //! TOF n-sigma (pion) x 10
DECLARE_SOA_COLUMN(HasTOF, hasTOF, bool);
DECLARE_SOA_COLUMN(IsKaon, isKaon, bool);
DECLARE_SOA_COLUMN(IsPion, isPion, bool);
DECLARE_SOA_DYNAMIC_COLUMN(TPCNSigmaKa, tpcNSigmaKa, //! TPC n-sigma (kaon)
                           [](int8_t tpcNSigmaKa10) { return static_cast<float>(tpcNSigmaKa10) / 10.f; });
DECLARE_SOA_DYNAMIC_COLUMN(TPCNSigmaPi, tpcNSigmaPi, //! TPC n-sigma (pion)
                           [](int8_t tpcNSigmaPi10) { return static_cast<float>(tpcNSigmaPi10) / 10.f; });
DECLARE_SOA_DYNAMIC_COLUMN(TOFNSigmaKa, tofNSigmaKa, //! TOF n-sigma (kaon)
                           [](int8_t tofNSigmaKa10) { return static_cast<float>(tofNSigmaKa10) / 10.f; });
DECLARE_SOA_DYNAMIC_COLUMN(TOFNSigmaPi, tofNSigmaPi, //! TOF n-sigma (pion)
                           [](int8_t tofNSigmaPi10) { return static_cast<float>(tofNSigmaPi10) / 10.f; });
} // namespace savmtrack

DECLARE_SOA_TABLE(SAVMTracks, "AOD", "SAVMTRACK",
                  o2::soa::Index<>,
                  savmtrack::SpinAlignEventId,
                  savmtrack::Px,
                  savmtrack::Py,
                  savmtrack::Pz,
                  savmtrack::Sign,
                  savmtrack::TPCNSigmaKa10,
                  savmtrack::TPCNSigmaPi10,
                  savmtrack::TOFNSigmaKa10,
                  savmtrack::TOFNSigmaPi10,
                  savmtrack::HasTOF,
                  savmtrack::IsKaon,
                  savmtrack::IsPion,
                  savmtrack::TPCNSigmaKa<savmtrack::TPCNSigmaKa10>,
                  savmtrack::TPCNSigmaPi<savmtrack::TPCNSigmaPi10>,
                  savmtrack::TOFNSigmaKa<savmtrack::TOFNSigmaKa10>,
                  savmtrack::TOFNSigmaPi<savmtrack::TOFNSigmaPi10>);
using SAVMTrack = SAVMTracks::iterator;
} // namespace o2::aod

#endif // PWGLF_DATAMODEL_LFSPINALIGNVECMESONTABLES_H_
