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

/// \file LFSpinAlignFlowBaryonTables.h
/// \brief Derived-data tables for baryon spin studies, one set of tables per species: Lambda(1520), Delta(1232), Xi(1530), Xi(1820), Sigma(1385), Lambda(1115)
/// \author dukhishyam Mallick, dukhishyam.mallick@cern.ch

#ifndef PWGLF_DATAMODEL_LFSPINALIGNFLOWBARYONTABLES_H_
#define PWGLF_DATAMODEL_LFSPINALIGNFLOWBARYONTABLES_H_

#include "PWGLF/DataModel/EPCalibrationTables.h"

#include "Common/DataModel/Centrality.h"

#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>

#include <bit>
#include <cmath>
#include <cstdint>

namespace o2::aod
{
DECLARE_SOA_TABLE(L1520Events, "AOD", "SAL1520EVT",
                  o2::soa::Index<>, bc::RunNumber, collision::PosZ, cent::CentFT0M, cent::CentFT0C,
                  epcalibrationtable::PsiFT0C, epcalibrationtable::PsiFT0A, epcalibrationtable::PsiTPC,
                  epcalibrationtable::QFT0C, epcalibrationtable::QFT0A, epcalibrationtable::QTPC);
using L1520Event = L1520Events::iterator;

DECLARE_SOA_TABLE(DeltaEvents, "AOD", "SADELTAEVT",
                  o2::soa::Index<>, bc::RunNumber, collision::PosZ, cent::CentFT0M, cent::CentFT0C,
                  epcalibrationtable::PsiFT0C, epcalibrationtable::PsiFT0A, epcalibrationtable::PsiTPC,
                  epcalibrationtable::QFT0C, epcalibrationtable::QFT0A, epcalibrationtable::QTPC);
using DeltaEvent = DeltaEvents::iterator;

DECLARE_SOA_TABLE(X1530Events, "AOD", "SAX1530EVT",
                  o2::soa::Index<>, bc::RunNumber, collision::PosZ, cent::CentFT0M, cent::CentFT0C,
                  epcalibrationtable::PsiFT0C, epcalibrationtable::PsiFT0A, epcalibrationtable::PsiTPC,
                  epcalibrationtable::QFT0C, epcalibrationtable::QFT0A, epcalibrationtable::QTPC);
using X1530Event = X1530Events::iterator;

DECLARE_SOA_TABLE(X1820Events, "AOD", "SAX1820EVT",
                  o2::soa::Index<>, bc::RunNumber, collision::PosZ, cent::CentFT0M, cent::CentFT0C,
                  epcalibrationtable::PsiFT0C, epcalibrationtable::PsiFT0A, epcalibrationtable::PsiTPC,
                  epcalibrationtable::QFT0C, epcalibrationtable::QFT0A, epcalibrationtable::QTPC);
using X1820Event = X1820Events::iterator;

DECLARE_SOA_TABLE(LamEvents, "AOD", "SALAMEVT",
                  o2::soa::Index<>, bc::RunNumber, collision::PosZ, cent::CentFT0M, cent::CentFT0C,
                  epcalibrationtable::PsiFT0C, epcalibrationtable::PsiFT0A, epcalibrationtable::PsiTPC,
                  epcalibrationtable::QFT0C, epcalibrationtable::QFT0A, epcalibrationtable::QTPC);
using LamEvent = LamEvents::iterator;

DECLARE_SOA_TABLE(S1385Events, "AOD", "SAS1385EVT",
                  o2::soa::Index<>, bc::RunNumber, collision::PosZ, cent::CentFT0M, cent::CentFT0C,
                  epcalibrationtable::PsiFT0C, epcalibrationtable::PsiFT0A, epcalibrationtable::PsiTPC,
                  epcalibrationtable::QFT0C, epcalibrationtable::QFT0A, epcalibrationtable::QTPC);
using S1385Event = S1385Events::iterator;

namespace sabr
{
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

DECLARE_SOA_INDEX_COLUMN(L1520Event, l1520Event);
DECLARE_SOA_INDEX_COLUMN(DeltaEvent, deltaEvent);
DECLARE_SOA_INDEX_COLUMN(X1530Event, x1530Event);
DECLARE_SOA_INDEX_COLUMN(X1820Event, x1820Event);
DECLARE_SOA_INDEX_COLUMN(S1385Event, s1385Event);
DECLARE_SOA_INDEX_COLUMN(LamEvent, lamEvent);
DECLARE_SOA_COLUMN(Px, px, float);
DECLARE_SOA_COLUMN(Py, py, float);
DECLARE_SOA_COLUMN(Pz, pz, float);
DECLARE_SOA_COLUMN(Sign, sign, int8_t);
DECLARE_SOA_COLUMN(PxPos, pxPos, float);                  //! daughter momentum at the decay vertex
DECLARE_SOA_COLUMN(PyPos, pyPos, float);                  //! daughter momentum at the decay vertex
DECLARE_SOA_COLUMN(PzPos, pzPos, float);                  //! daughter momentum at the decay vertex
DECLARE_SOA_COLUMN(PxNeg, pxNeg, float);                  //! daughter momentum at the decay vertex
DECLARE_SOA_COLUMN(PyNeg, pyNeg, float);                  //! daughter momentum at the decay vertex
DECLARE_SOA_COLUMN(PzNeg, pzNeg, float);                  //! daughter momentum at the decay vertex
DECLARE_SOA_COLUMN(TPCNSigmaPr10, tpcNSigmaPr10, int8_t); //! n-sigma x 10
DECLARE_SOA_DYNAMIC_COLUMN(TPCNSigmaPr, tpcNSigmaPr,
                           [](int8_t value) { return static_cast<float>(value) / 10.f; });
DECLARE_SOA_COLUMN(TPCNSigmaKa10, tpcNSigmaKa10, int8_t); //! n-sigma x 10
DECLARE_SOA_DYNAMIC_COLUMN(TPCNSigmaKa, tpcNSigmaKa,
                           [](int8_t value) { return static_cast<float>(value) / 10.f; });
DECLARE_SOA_COLUMN(TPCNSigmaPi10, tpcNSigmaPi10, int8_t); //! n-sigma x 10
DECLARE_SOA_DYNAMIC_COLUMN(TPCNSigmaPi, tpcNSigmaPi,
                           [](int8_t value) { return static_cast<float>(value) / 10.f; });
DECLARE_SOA_COLUMN(TOFNSigmaPr10, tofNSigmaPr10, int8_t); //! n-sigma x 10
DECLARE_SOA_DYNAMIC_COLUMN(TOFNSigmaPr, tofNSigmaPr,
                           [](int8_t value) { return static_cast<float>(value) / 10.f; });
DECLARE_SOA_COLUMN(TOFNSigmaKa10, tofNSigmaKa10, int8_t); //! n-sigma x 10
DECLARE_SOA_DYNAMIC_COLUMN(TOFNSigmaKa, tofNSigmaKa,
                           [](int8_t value) { return static_cast<float>(value) / 10.f; });
DECLARE_SOA_COLUMN(TOFNSigmaPi10, tofNSigmaPi10, int8_t); //! n-sigma x 10
DECLARE_SOA_DYNAMIC_COLUMN(TOFNSigmaPi, tofNSigmaPi,
                           [](int8_t value) { return static_cast<float>(value) / 10.f; });
DECLARE_SOA_COLUMN(HasTOF, hasTOF, bool);
DECLARE_SOA_COLUMN(IsProton, isProton, bool);
DECLARE_SOA_COLUMN(IsKaon, isKaon, bool);
DECLARE_SOA_COLUMN(IsPion, isPion, bool);
DECLARE_SOA_COLUMN(IsLambda, isLambda, bool);
DECLARE_SOA_COLUMN(IsAntiLambda, isAntiLambda, bool);
DECLARE_SOA_COLUMN(MLambda, mLambda, float);
DECLARE_SOA_COLUMN(MAntiLambda, mAntiLambda, float);
DECLARE_SOA_COLUMN(MXi, mXi, float);
DECLARE_SOA_COLUMN(TrackId, trackId, int);
DECLARE_SOA_COLUMN(PosId, posId, int);
DECLARE_SOA_COLUMN(NegId, negId, int);
DECLARE_SOA_COLUMN(BachId, bachId, int);
} // namespace sabr

DECLARE_SOA_TABLE(L1520Tracks, "AOD", "SAL1520TRK",
                  o2::soa::Index<>, sabr::L1520EventId,
                  sabr::Px, sabr::Py, sabr::Pz, sabr::Sign, sabr::HasTOF, sabr::IsProton, sabr::IsKaon,
                  sabr::TPCNSigmaPr10, sabr::TOFNSigmaPr10, sabr::TPCNSigmaPr<sabr::TPCNSigmaPr10>, sabr::TOFNSigmaPr<sabr::TOFNSigmaPr10>,
                  sabr::TPCNSigmaKa10, sabr::TOFNSigmaKa10, sabr::TPCNSigmaKa<sabr::TPCNSigmaKa10>, sabr::TOFNSigmaKa<sabr::TOFNSigmaKa10>);

DECLARE_SOA_TABLE(DeltaTracks, "AOD", "SADELTATRK",
                  o2::soa::Index<>, sabr::DeltaEventId,
                  sabr::Px, sabr::Py, sabr::Pz, sabr::Sign, sabr::HasTOF, sabr::IsProton, sabr::IsPion,
                  sabr::TPCNSigmaPr10, sabr::TOFNSigmaPr10, sabr::TPCNSigmaPr<sabr::TPCNSigmaPr10>, sabr::TOFNSigmaPr<sabr::TOFNSigmaPr10>,
                  sabr::TPCNSigmaPi10, sabr::TOFNSigmaPi10, sabr::TPCNSigmaPi<sabr::TPCNSigmaPi10>, sabr::TOFNSigmaPi<sabr::TOFNSigmaPi10>);

DECLARE_SOA_TABLE(X1530Pions, "AOD", "SAX1530PI",
                  o2::soa::Index<>, sabr::X1530EventId,
                  sabr::Px, sabr::Py, sabr::Pz, sabr::Sign, sabr::HasTOF, sabr::TrackId,
                  sabr::TPCNSigmaPi10, sabr::TOFNSigmaPi10, sabr::TPCNSigmaPi<sabr::TPCNSigmaPi10>, sabr::TOFNSigmaPi<sabr::TOFNSigmaPi10>);

DECLARE_SOA_TABLE(X1530Xis, "AOD", "SAX1530XI",
                  o2::soa::Index<>, sabr::X1530EventId,
                  sabr::Px, sabr::Py, sabr::Pz, sabr::Sign, sabr::MXi, sabr::PosId, sabr::NegId, sabr::BachId);

DECLARE_SOA_TABLE(X1820Kaons, "AOD", "SAX1820KA",
                  o2::soa::Index<>, sabr::X1820EventId,
                  sabr::Px, sabr::Py, sabr::Pz, sabr::Sign, sabr::HasTOF, sabr::TrackId,
                  sabr::TPCNSigmaKa10, sabr::TOFNSigmaKa10, sabr::TPCNSigmaKa<sabr::TPCNSigmaKa10>, sabr::TOFNSigmaKa<sabr::TOFNSigmaKa10>);

DECLARE_SOA_TABLE(X1820Lambdas, "AOD", "SAX1820LAM",
                  o2::soa::Index<>, sabr::X1820EventId,
                  sabr::Px, sabr::Py, sabr::Pz, sabr::MLambda, sabr::MAntiLambda, sabr::IsLambda, sabr::IsAntiLambda, sabr::PosId, sabr::NegId);

DECLARE_SOA_TABLE(LamV0s, "AOD", "SALAMV0",
                  o2::soa::Index<>, sabr::LamEventId,
                  sabr::PxPos, sabr::PyPos, sabr::PzPos, sabr::PxNeg, sabr::PyNeg, sabr::PzNeg,
                  sabr::MLambda, sabr::MAntiLambda, sabr::IsLambda, sabr::IsAntiLambda);

DECLARE_SOA_TABLE(S1385Pions, "AOD", "SAS1385PI",
                  o2::soa::Index<>, sabr::S1385EventId,
                  sabr::Px, sabr::Py, sabr::Pz, sabr::Sign, sabr::HasTOF, sabr::TrackId,
                  sabr::TPCNSigmaPi10, sabr::TOFNSigmaPi10, sabr::TPCNSigmaPi<sabr::TPCNSigmaPi10>, sabr::TOFNSigmaPi<sabr::TOFNSigmaPi10>);

DECLARE_SOA_TABLE(S1385Lambdas, "AOD", "SAS1385LAM",
                  o2::soa::Index<>, sabr::S1385EventId,
                  sabr::Px, sabr::Py, sabr::Pz, sabr::MLambda, sabr::MAntiLambda, sabr::IsLambda, sabr::IsAntiLambda, sabr::PosId, sabr::NegId);

} // namespace o2::aod

#endif // PWGLF_DATAMODEL_LFSPINALIGNFLOWBARYONTABLES_H_
