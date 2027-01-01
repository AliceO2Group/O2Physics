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
/// \file LFHighPtTrackTables.h
/// \brief Packed tables of events and their high-pT tracks
/// \author Bong-Hwi Lim <bong-hwi.lim@cern.ch>
///

#ifndef PWGLF_DATAMODEL_LFHIGHPTTRACKTABLES_H_
#define PWGLF_DATAMODEL_LFHIGHPTTRACKTABLES_H_

#include <CommonConstants/MathConstants.h>
#include <Framework/AnalysisDataModel.h>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace o2::aod
{
namespace lfhighpt
{
// Codes count bins of the original value. Signed quantities count bins of |value| and store negative values as -magnitude - 1,
// so that no sign is lost and a cut on |value| at a bin edge gives the same decision on the stored value
inline int signedCode(bool negative, int magnitude) { return negative ? -magnitude - 1 : magnitude; }
inline int magnitudeOf(int code) { return code >= 0 ? code : -code - 1; }
inline float withSign(int code, float magnitude) { return code >= 0 ? magnitude : -magnitude; }
inline int binNumber(double value, int maxBin)
{
  if (!(value < maxBin)) {
    return maxBin;
  }
  return value > 0 ? static_cast<int>(value) : 0;
}

// |q/pT|: linear up to 0.2 (GeV/c)^-1, logarithmic up to 2
constexpr int QPtInvStep = 160000;
constexpr float QPtSplit = 0.2f;
constexpr float QPtMax = 2.f;
constexpr int QPtLinearCodes = 32000;
constexpr int QPtLogCodes = 768;
constexpr float QPtLogStep = 2.302585093f / QPtLogCodes; // ln(QPtMax / QPtSplit) / QPtLogCodes

inline int16_t packQPt(float qPt, bool negative)
{
  const float absQPt = std::abs(qPt);
  const int magnitude = absQPt <= QPtSplit ? binNumber(static_cast<double>(absQPt) * QPtInvStep, QPtLinearCodes - 1)
                                           : QPtLinearCodes + binNumber(std::log(absQPt / QPtSplit) / QPtLogStep, QPtLogCodes - 1);
  return static_cast<int16_t>(signedCode(negative, magnitude));
}
inline float unpackQPt(int16_t code)
{
  const int magnitude = magnitudeOf(code);
  return withSign(code, magnitude < QPtLinearCodes ? (magnitude + 0.5f) / QPtInvStep : QPtSplit * std::exp((magnitude - QPtLinearCodes + 0.5f) * QPtLogStep));
}

// Uniform bins of width 1 / invStep in |value|
inline int packUniform(float value, int invStep, int maxBin)
{
  return signedCode(std::signbit(value), binNumber(std::abs(static_cast<double>(value)) * invStep, maxBin));
}
inline float unpackUniform(int code, int invStep) { return withSign(code, (magnitudeOf(code) + 0.5f) / invStep); }

constexpr int EtaInvStep = 100;
constexpr int ZVtxInvStep = 2;
constexpr int TpcDeltaInvStep = 3200;
constexpr int8_t TpcDeltaMissing = std::numeric_limits<int8_t>::min();
constexpr int TpcDeltaMaxBin = std::numeric_limits<int8_t>::max() - 1;

// DCA: widening bins, limits and widths in units of 1 um
struct Segment {
  int upper;
  int width;
};
constexpr std::array<Segment, 6> DcaXYBins{{{.upper = 100, .width = 2}, {.upper = 200, .width = 5}, {.upper = 500, .width = 10}, {.upper = 1000, .width = 50}, {.upper = 5000, .width = 250}, {.upper = 5250, .width = 250}}};
constexpr std::array<Segment, 5> DcaZBins{{{.upper = 200, .width = 4}, {.upper = 1000, .width = 20}, {.upper = 4000, .width = 200}, {.upper = 10000, .width = 500}, {.upper = 32000, .width = 2000}}};
constexpr double MicrometerPerCm = 10000.;

template <std::size_t N>
int8_t packDca(float dca, std::array<Segment, N> const& segments)
{
  const double value = std::abs(static_cast<double>(dca)) * MicrometerPerCm;
  int lower = 0;
  int first = 0;
  for (const auto& segment : segments) {
    if (value < segment.upper) {
      return static_cast<int8_t>(signedCode(std::signbit(dca), first + static_cast<int>((value - lower) / segment.width)));
    }
    first += (segment.upper - lower) / segment.width;
    lower = segment.upper;
  }
  return static_cast<int8_t>(signedCode(std::signbit(dca), first - 1));
}
template <std::size_t N>
float unpackDca(int8_t code, std::array<Segment, N> const& segments)
{
  const int magnitude = magnitudeOf(code);
  int lower = 0;
  int first = 0;
  for (const auto& segment : segments) {
    const int n = (segment.upper - lower) / segment.width;
    if (magnitude < first + n) {
      return withSign(code, static_cast<float>((lower + (magnitude - first + 0.5) * segment.width) / MicrometerPerCm));
    }
    first += n;
    lower = segment.upper;
  }
  return withSign(code, static_cast<float>(lower / MicrometerPerCm));
}

// Lower bin edges
constexpr std::array<float, 16> TpcChi2Edges{0.f, 0.5f, 0.75f, 1.f, 1.25f, 1.5f, 1.75f, 2.f, 2.25f, 2.5f, 2.75f, 3.f, 3.25f, 3.5f, 3.75f, 4.f};
constexpr std::array<float, 16> ItsChi2Edges{0.f, 0.5f, 1.f, 1.5f, 2.f, 2.5f, 3.f, 4.f, 5.f, 6.f, 8.f, 10.f, 12.f, 15.f, 20.f, 25.f};

inline int packEdges(float value, std::array<float, 16> const& edges)
{
  return static_cast<int>(std::upper_bound(edges.begin() + 1, edges.end(), value) - edges.begin()) - 1;
}
inline float unpackEdges(int code, std::array<float, 16> const& edges)
{
  const int last = edges.size() - 1;
  return code < last ? 0.5f * (edges[code] + edges[code + 1]) : edges[last] + 0.5f * (edges[last] - edges[last - 1]);
}
inline uint8_t packChi2(float tpcChi2, float itsChi2) { return static_cast<uint8_t>(static_cast<unsigned>(packEdges(tpcChi2, TpcChi2Edges)) << 4U | static_cast<unsigned>(packEdges(itsChi2, ItsChi2Edges))); }

constexpr int PhiBins = 360;
constexpr double PhiBinsPerRadian = PhiBins / o2::constants::math::TwoPI;

constexpr float SigmaMin = 1e-4f;
constexpr int SigmaCodes = 64;
constexpr float SigmaLogStep = 6.907755279f / SigmaCodes; // ln(0.1 / SigmaMin) / SigmaCodes

// Occupancy is an integer: each edge has its own (even) code, the odd codes are the open intervals above them
constexpr std::array<int, 16> OccupancyEdges{0, 100, 250, 500, 750, 1000, 1500, 2000, 3000, 4000, 5000, 6000, 8000, 10000, 15000, 20000};
constexpr uint8_t OccupancyMissing = 255;
constexpr int CodesPerOccupancyEdge = 2;

inline uint8_t packOccupancy(int occupancy)
{
  if (occupancy < 0) {
    return OccupancyMissing;
  }
  const int edge = static_cast<int>(std::upper_bound(OccupancyEdges.begin(), OccupancyEdges.end(), occupancy) - OccupancyEdges.begin()) - 1;
  return static_cast<uint8_t>(CodesPerOccupancyEdge * edge + static_cast<int>(occupancy > OccupancyEdges[edge]));
}
inline float unpackOccupancy(uint8_t code)
{
  if (code == OccupancyMissing) {
    return -1.f;
  }
  const int edge = code / CodesPerOccupancyEdge;
  if (code % CodesPerOccupancyEdge == 0) {
    return OccupancyEdges[edge];
  }
  const int last = OccupancyEdges.size() - 1;
  return edge < last ? 0.5f * (OccupancyEdges[edge] + OccupancyEdges[edge + 1]) : 1.25f * OccupancyEdges[last];
}

enum TrackBit : uint8_t {
  kGlobalTrack = 1U << 0U,
  kTightDCAxy = 1U << 1U,
  kPVContributor = 1U << 2U,
  kTOF = 1U << 3U,
  kTRD = 1U << 4U
};

enum EventBit : uint8_t {
  kGoodITSLayersAll = 1U << 0U,
  kNoCollInTimeRangeStandard = 1U << 1U,
  kRCT = 1U << 2U,
  kGoodZvtxFT0vsPV = 1U << 3U
};

enum McFlag : uint8_t {
  kRecoAboveThreshold = 1U << 0U,
  kGenAboveThreshold = 1U << 1U,
  kPhysicalPrimary = 1U << 2U,
  kHasChargedParticle = 1U << 3U
};

inline uint32_t bitIf(bool condition, uint8_t bit) { return condition ? bit : 0U; }

DECLARE_SOA_COLUMN(QPtCode, qPtCode, int16_t);                       //! Packed q/pT
DECLARE_SOA_COLUMN(EtaCode, etaCode, int8_t);                        //! Packed eta, steps of 0.01
DECLARE_SOA_COLUMN(PhiCode, phiCode, uint16_t);                      //! phi in whole degrees
DECLARE_SOA_COLUMN(SigmaCode, sigmaCode, uint8_t);                   //! Packed sigma(1/pT), logarithmic
DECLARE_SOA_COLUMN(TpcDeltaCode, tpcDeltaCode, int8_t);              //! Packed TPC-only 1/pT minus 1/pT of the track
DECLARE_SOA_COLUMN(DcaXYCode, dcaXYCode, int8_t);                    //! Packed DCAxy
DECLARE_SOA_COLUMN(DcaZCode, dcaZCode, int8_t);                      //! Packed DCAz
DECLARE_SOA_COLUMN(ItsClusterMap, itsClusterMap, uint8_t);           //! ITS cluster map
DECLARE_SOA_COLUMN(TpcNClsFound, tpcNClsFound, uint8_t);             //! TPC clusters found
DECLARE_SOA_COLUMN(TpcNClsCrossedRows, tpcNClsCrossedRows, uint8_t); //! TPC crossed rows
DECLARE_SOA_COLUMN(Chi2Code, chi2Code, uint8_t);                     //! chi2 per cluster, TPC (upper 4 bits) and ITS
DECLARE_SOA_COLUMN(TrackBits, trackBits, uint8_t);                   //! Bits of TrackBit
DECLARE_SOA_COLUMN(CentCode, centCode, uint8_t);                     //! FT0C centrality in whole per cent
DECLARE_SOA_COLUMN(ZVtxCode, zVtxCode, int8_t);                      //! Packed z of the primary vertex
DECLARE_SOA_COLUMN(OccupancyCode, occupancyCode, uint8_t);           //! Packed track occupancy in the time range
DECLARE_SOA_COLUMN(EventBits, eventBits, uint8_t);                   //! Bits of EventBit
DECLARE_SOA_COLUMN(Weight, weight, uint8_t);                         //! Inverse of the prescale fraction
DECLARE_SOA_COLUMN(GenQPtCode, genQPtCode, int16_t);                 //! Packed generated q/pT
DECLARE_SOA_COLUMN(McFlags, mcFlags, uint8_t);                       //! Bits of McFlag

DECLARE_SOA_DYNAMIC_COLUMN(Signed1Pt, signed1Pt, [](int16_t code) -> float { return unpackQPt(code); });
DECLARE_SOA_DYNAMIC_COLUMN(Pt, pt, [](int16_t code) -> float { return 1.f / std::abs(unpackQPt(code)); });
DECLARE_SOA_DYNAMIC_COLUMN(Sign, sign, [](int16_t code) -> int { return code >= 0 ? 1 : -1; });
DECLARE_SOA_DYNAMIC_COLUMN(Eta, eta, [](int8_t code) -> float { return unpackUniform(code, EtaInvStep); });
DECLARE_SOA_DYNAMIC_COLUMN(Phi, phi, [](uint16_t code) -> float { return static_cast<float>((code + 0.5) / PhiBinsPerRadian); });
DECLARE_SOA_DYNAMIC_COLUMN(Sigma1Pt, sigma1Pt, [](uint8_t code) -> float { return SigmaMin * std::exp((code + 0.5f) * SigmaLogStep); });
DECLARE_SOA_DYNAMIC_COLUMN(TpcDelta, tpcDelta, [](int8_t code) -> float { return code == TpcDeltaMissing ? std::numeric_limits<float>::quiet_NaN() : unpackUniform(code, TpcDeltaInvStep); });
DECLARE_SOA_DYNAMIC_COLUMN(DcaXY, dcaXY, [](int8_t code) -> float { return unpackDca(code, DcaXYBins); });
DECLARE_SOA_DYNAMIC_COLUMN(DcaZ, dcaZ, [](int8_t code) -> float { return unpackDca(code, DcaZBins); });
DECLARE_SOA_DYNAMIC_COLUMN(TpcChi2NCl, tpcChi2NCl, [](uint8_t code) -> float { return unpackEdges(code >> 4U, TpcChi2Edges); });
DECLARE_SOA_DYNAMIC_COLUMN(ItsChi2NCl, itsChi2NCl, [](uint8_t code) -> float { return unpackEdges(code & 0xfU, ItsChi2Edges); });
DECLARE_SOA_DYNAMIC_COLUMN(IsGlobalTrack, isGlobalTrack, [](uint8_t bits) -> bool { return bits & kGlobalTrack; });
DECLARE_SOA_DYNAMIC_COLUMN(PassedTightDCAxy, passedTightDCAxy, [](uint8_t bits) -> bool { return bits & kTightDCAxy; });
DECLARE_SOA_DYNAMIC_COLUMN(IsPVContributor, isPVContributor, [](uint8_t bits) -> bool { return bits & kPVContributor; });
DECLARE_SOA_DYNAMIC_COLUMN(HasTOF, hasTOF, [](uint8_t bits) -> bool { return bits & kTOF; });
DECLARE_SOA_DYNAMIC_COLUMN(HasTRD, hasTRD, [](uint8_t bits) -> bool { return bits & kTRD; });
DECLARE_SOA_DYNAMIC_COLUMN(CentFT0C, centFT0C, [](uint8_t code) -> float { return code + 0.5f; });
DECLARE_SOA_DYNAMIC_COLUMN(PosZ, posZ, [](int8_t code) -> float { return unpackUniform(code, ZVtxInvStep); });
DECLARE_SOA_DYNAMIC_COLUMN(TrackOccupancyInTimeRange, trackOccupancyInTimeRange, [](uint8_t code) -> float { return unpackOccupancy(code); });
DECLARE_SOA_DYNAMIC_COLUMN(ItsNCls, itsNCls, [](uint8_t map) -> uint8_t { return std::popcount(map); });
DECLARE_SOA_DYNAMIC_COLUMN(GenQOverPt, genQOverPt, [](int16_t code) -> float { return unpackQPt(code); });
DECLARE_SOA_DYNAMIC_COLUMN(GenPt, genPt, [](int16_t code) -> float { return 1.f / std::abs(unpackQPt(code)); });
} // namespace lfhighpt

// One row per accepted event. The AO2D merger and the grouping find the index through the table name: keep both in step
DECLARE_SOA_TABLE(LfHighPtColls, "AOD", "LFHIGHPTCOLL",
                  o2::soa::Index<>,
                  lfhighpt::CentCode,
                  lfhighpt::ZVtxCode,
                  lfhighpt::OccupancyCode,
                  lfhighpt::EventBits,
                  bc::RunNumber,
                  // Dynamic columns
                  lfhighpt::CentFT0C<lfhighpt::CentCode>,
                  lfhighpt::PosZ<lfhighpt::ZVtxCode>,
                  lfhighpt::TrackOccupancyInTimeRange<lfhighpt::OccupancyCode>);
using LfHighPtColl = LfHighPtColls::iterator;

namespace lfhighpt
{
DECLARE_SOA_INDEX_COLUMN(LfHighPtColl, lfHighPtColl); //! Event of the track or particle
} // namespace lfhighpt

DECLARE_SOA_TABLE(LfHighPtTracks, "AOD", "HIGHPTTRACK",
                  lfhighpt::LfHighPtCollId,
                  lfhighpt::QPtCode,
                  lfhighpt::EtaCode,
                  lfhighpt::PhiCode,
                  lfhighpt::SigmaCode,
                  lfhighpt::TpcDeltaCode,
                  lfhighpt::DcaXYCode,
                  lfhighpt::DcaZCode,
                  lfhighpt::ItsClusterMap,
                  lfhighpt::TpcNClsFound,
                  lfhighpt::TpcNClsCrossedRows,
                  lfhighpt::Chi2Code,
                  lfhighpt::TrackBits,
                  lfhighpt::Weight,
                  // Dynamic columns
                  lfhighpt::Signed1Pt<lfhighpt::QPtCode>,
                  lfhighpt::Pt<lfhighpt::QPtCode>,
                  lfhighpt::Sign<lfhighpt::QPtCode>,
                  lfhighpt::Eta<lfhighpt::EtaCode>,
                  lfhighpt::Phi<lfhighpt::PhiCode>,
                  lfhighpt::Sigma1Pt<lfhighpt::SigmaCode>,
                  lfhighpt::TpcDelta<lfhighpt::TpcDeltaCode>,
                  lfhighpt::DcaXY<lfhighpt::DcaXYCode>,
                  lfhighpt::DcaZ<lfhighpt::DcaZCode>,
                  lfhighpt::ItsNCls<lfhighpt::ItsClusterMap>,
                  lfhighpt::TpcChi2NCl<lfhighpt::Chi2Code>,
                  lfhighpt::ItsChi2NCl<lfhighpt::Chi2Code>,
                  lfhighpt::IsGlobalTrack<lfhighpt::TrackBits>,
                  lfhighpt::PassedTightDCAxy<lfhighpt::TrackBits>,
                  lfhighpt::IsPVContributor<lfhighpt::TrackBits>,
                  lfhighpt::HasTOF<lfhighpt::TrackBits>,
                  lfhighpt::HasTRD<lfhighpt::TrackBits>);

// Positional MC extension of LfHighPtTracks
DECLARE_SOA_TABLE(LfHighPtMcTracks, "AOD", "HIGHPTMCTRACK",
                  lfhighpt::GenQPtCode,
                  lfhighpt::McFlags,
                  lfhighpt::GenQOverPt<lfhighpt::GenQPtCode>,
                  lfhighpt::GenPt<lfhighpt::GenQPtCode>);

// Generated charged primaries above the threshold in accepted events
DECLARE_SOA_TABLE(LfHighPtMcParts, "AOD", "HIGHPTMCPART",
                  lfhighpt::LfHighPtCollId,
                  lfhighpt::GenQPtCode,
                  lfhighpt::EtaCode,
                  lfhighpt::PhiCode,
                  lfhighpt::GenQOverPt<lfhighpt::GenQPtCode>,
                  lfhighpt::GenPt<lfhighpt::GenQPtCode>,
                  lfhighpt::Eta<lfhighpt::EtaCode>,
                  lfhighpt::Phi<lfhighpt::PhiCode>);
} // namespace o2::aod

#endif // PWGLF_DATAMODEL_LFHIGHPTTRACKTABLES_H_
