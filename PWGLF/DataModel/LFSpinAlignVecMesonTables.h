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
// Compact storage (the table is the bulk of the derived data). px(), py(), pz(), sign(), isKaon(), isPion() and the n-sigma
// columns are dynamic, so the analysis code reads them as if they were stored directly.
// - momentum components keep 14 of the 23 float mantissa bits (relative precision 6e-5, far below the tracking
//   resolution). The bits that are kept are stored without any further loss, in a 16-bit word (mantissa, sign, lowest
//   exponent bit), which does not compress, and an 8-bit word (rest of the exponent), which compresses well;
// - the free bit of the three 8-bit words holds the charge (px), the kaon flag (py) and the pion flag (pz);
// - n-sigma values are stored as int8 in steps of 0.5, rounded away from zero, so that |stored| <= cut is the same as
//   |n-sigma| <= cut for every cut that is a multiple of 0.5 (1, 1.5, 2, ...). Other cuts must not be used;
// - n-sigma values of a species the track is not flagged as (isKaon/isPion), and TOF values without a TOF hit, are not
//   stored: they are set to NSigmaNotStored, which compresses to nothing and fails every PID cut.
// 16-bit word: mantissa (bits 0-13), sign of the component (bit 14), lowest exponent bit (bit 15)
constexpr uint32_t MantissaMask = 0x3FFF;
constexpr uint32_t ComponentSignBit = 1u << 14;
constexpr uint32_t ExponentLowBit = 1u << 15;
// 8-bit word: upper 7 exponent bits (bits 0-6), flag (bit 7)
constexpr uint32_t ExponentHighMask = 0x7F;
constexpr uint8_t FlagBit = 1 << 7;
// position of these bits in the float: value >> shift gives the bits of the word, and word << shift the bits of the float
constexpr int MantissaShift = 9;
constexpr int ComponentSignShift = 17;
constexpr int ExponentLowShift = 8;
constexpr int ExponentHighShift = 24;

constexpr float NSigmaStep = 0.5f;
constexpr int8_t NSigmaNotStored = 127;

inline uint16_t packMantissa(float value)
{
  const auto bits = std::bit_cast<uint32_t>(value);
  return static_cast<uint16_t>(((bits >> MantissaShift) & MantissaMask) | ((bits >> ComponentSignShift) & ComponentSignBit) | ((bits >> ExponentLowShift) & ExponentLowBit));
}

inline uint8_t packExponent(float value, bool flag)
{
  const auto bits = std::bit_cast<uint32_t>(value);
  return static_cast<uint8_t>(((bits >> ExponentHighShift) & ExponentHighMask) | (flag ? FlagBit : 0));
}

inline float unpackMomentum(uint16_t mantissa, uint8_t exponent)
{
  const uint32_t low = mantissa;
  const uint32_t high = exponent;
  return std::bit_cast<float>(((low & MantissaMask) << MantissaShift) | ((low & ComponentSignBit) << ComponentSignShift) | ((low & ExponentLowBit) << ExponentLowShift) | ((high & ExponentHighMask) << ExponentHighShift));
}

inline bool unpackFlag(uint8_t exponent) { return (exponent & FlagBit) != 0; }

inline int8_t packNSigma(float nSigma)
{
  constexpr float MaxSteps = 126.f;
  const float steps = std::ceil(std::abs(nSigma) / NSigmaStep);
  if (!(steps <= MaxSteps)) { // also catches NaN and infinity
    return NSigmaNotStored;
  }
  return static_cast<int8_t>(nSigma < 0.f ? -steps : steps);
}

inline float unpackNSigma(int8_t steps) { return static_cast<float>(steps) * NSigmaStep; }

DECLARE_SOA_COLUMN(PxMantissa, pxMantissa, uint16_t);           //! px: mantissa, sign and lowest exponent bit, see packMantissa
DECLARE_SOA_COLUMN(PyMantissa, pyMantissa, uint16_t);           //! py: mantissa, sign and lowest exponent bit
DECLARE_SOA_COLUMN(PzMantissa, pzMantissa, uint16_t);           //! pz: mantissa, sign and lowest exponent bit
DECLARE_SOA_COLUMN(PxExponent, pxExponent, uint8_t);            //! px: rest of the exponent; flag: positive charge, see packExponent
DECLARE_SOA_COLUMN(PyExponent, pyExponent, uint8_t);            //! py: rest of the exponent; flag: kaon
DECLARE_SOA_COLUMN(PzExponent, pzExponent, uint8_t);            //! pz: rest of the exponent; flag: pion
DECLARE_SOA_COLUMN(TPCNSigmaKaSteps, tpcNSigmaKaSteps, int8_t); //! TPC n-sigma (kaon) in steps of 0.5, see packNSigma
DECLARE_SOA_COLUMN(TPCNSigmaPiSteps, tpcNSigmaPiSteps, int8_t); //! TPC n-sigma (pion) in steps of 0.5
DECLARE_SOA_COLUMN(TOFNSigmaKaSteps, tofNSigmaKaSteps, int8_t); //! TOF n-sigma (kaon) in steps of 0.5
DECLARE_SOA_COLUMN(TOFNSigmaPiSteps, tofNSigmaPiSteps, int8_t); //! TOF n-sigma (pion) in steps of 0.5
DECLARE_SOA_COLUMN(HasTOF, hasTOF, bool);
DECLARE_SOA_DYNAMIC_COLUMN(Px, px, //! px (GeV/c)
                           [](uint16_t pxMantissa, uint8_t pxExponent) { return unpackMomentum(pxMantissa, pxExponent); });
DECLARE_SOA_DYNAMIC_COLUMN(Py, py, //! py (GeV/c)
                           [](uint16_t pyMantissa, uint8_t pyExponent) { return unpackMomentum(pyMantissa, pyExponent); });
DECLARE_SOA_DYNAMIC_COLUMN(Pz, pz, //! pz (GeV/c)
                           [](uint16_t pzMantissa, uint8_t pzExponent) { return unpackMomentum(pzMantissa, pzExponent); });
DECLARE_SOA_DYNAMIC_COLUMN(Sign, sign, //! charge sign
                           [](uint8_t pxExponent) { return static_cast<int8_t>(unpackFlag(pxExponent) ? 1 : -1); });
DECLARE_SOA_DYNAMIC_COLUMN(IsKaon, isKaon, //! track passes the kaon PID of the producer
                           [](uint8_t pyExponent) { return unpackFlag(pyExponent); });
DECLARE_SOA_DYNAMIC_COLUMN(IsPion, isPion, //! track passes the pion PID of the producer
                           [](uint8_t pzExponent) { return unpackFlag(pzExponent); });
DECLARE_SOA_DYNAMIC_COLUMN(TPCNSigmaKa, tpcNSigmaKa, //! TPC n-sigma (kaon)
                           [](int8_t tpcNSigmaKaSteps) { return unpackNSigma(tpcNSigmaKaSteps); });
DECLARE_SOA_DYNAMIC_COLUMN(TPCNSigmaPi, tpcNSigmaPi, //! TPC n-sigma (pion)
                           [](int8_t tpcNSigmaPiSteps) { return unpackNSigma(tpcNSigmaPiSteps); });
DECLARE_SOA_DYNAMIC_COLUMN(TOFNSigmaKa, tofNSigmaKa, //! TOF n-sigma (kaon)
                           [](int8_t tofNSigmaKaSteps) { return unpackNSigma(tofNSigmaKaSteps); });
DECLARE_SOA_DYNAMIC_COLUMN(TOFNSigmaPi, tofNSigmaPi, //! TOF n-sigma (pion)
                           [](int8_t tofNSigmaPiSteps) { return unpackNSigma(tofNSigmaPiSteps); });
} // namespace savmtrack

DECLARE_SOA_TABLE(SAVMTracks, "AOD", "SAVMTRACK",
                  o2::soa::Index<>,
                  savmtrack::SpinAlignEventId,
                  savmtrack::PxMantissa,
                  savmtrack::PyMantissa,
                  savmtrack::PzMantissa,
                  savmtrack::PxExponent,
                  savmtrack::PyExponent,
                  savmtrack::PzExponent,
                  savmtrack::TPCNSigmaKaSteps,
                  savmtrack::TPCNSigmaPiSteps,
                  savmtrack::TOFNSigmaKaSteps,
                  savmtrack::TOFNSigmaPiSteps,
                  savmtrack::HasTOF,
                  savmtrack::Px<savmtrack::PxMantissa, savmtrack::PxExponent>,
                  savmtrack::Py<savmtrack::PyMantissa, savmtrack::PyExponent>,
                  savmtrack::Pz<savmtrack::PzMantissa, savmtrack::PzExponent>,
                  savmtrack::Sign<savmtrack::PxExponent>,
                  savmtrack::IsKaon<savmtrack::PyExponent>,
                  savmtrack::IsPion<savmtrack::PzExponent>,
                  savmtrack::TPCNSigmaKa<savmtrack::TPCNSigmaKaSteps>,
                  savmtrack::TPCNSigmaPi<savmtrack::TPCNSigmaPiSteps>,
                  savmtrack::TOFNSigmaKa<savmtrack::TOFNSigmaKaSteps>,
                  savmtrack::TOFNSigmaPi<savmtrack::TOFNSigmaPiSteps>);
using SAVMTrack = SAVMTracks::iterator;
} // namespace o2::aod

#endif // PWGLF_DATAMODEL_LFSPINALIGNVECMESONTABLES_H_
