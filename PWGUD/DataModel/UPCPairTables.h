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

/// \file UPCPairTables.h
/// \brief Two-track candidates of coherent photoproduction (ee, mumu, pipi, KK, ppbar, ee tag-and-probe) built ROF by ROF from the
///        upc-rof-skim derived data (UPCRofTables.h), without any vertex requirement, with their ROF context and the normalisation sample.
///
///   UPCPairRofs   one row per ROF that is stored for any reason (sampleFlags): it holds a stored pair, and/or it belongs to the
///                 zero-bias normalisation samples (random fractions of the stored ROFs). Columns of UPCRofs plus the good-track count.
///   UPCPairRofBCs the UPCRofBCs rows of the UPCPairRofs with sampleFlags bit kRofBCs (ROFs with an ee or mumu pair, and the 1% zero-bias
///                 sample)
///   UPCPairs      one row per pair: hypothesis mask, prescale weight, pair quantities (two-track DCA, time, quiet test), FIT / ZN at the pair
///                 BC, and both legs (kinematics, DCA to the beam line, time, TPC PID, quality, vertex association)
/// Index naming follows the AO2D-merger rule of UPCRofTables.h: UPCPairRofs <-> descriptor UPCPAIRROF.
/// \author Minjung Kim (CERN)

#ifndef PWGUD_DATAMODEL_UPCPAIRTABLES_H_
#define PWGUD_DATAMODEL_UPCPAIRTABLES_H_

#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>

#include <cstdint>
#include <vector>

namespace o2::aod
{
namespace upcpair
{
/// hypothesis bits of UPCPairs::hypMask (both legs |TPC nsigma| < cut for the species unless stated)
enum Hypothesis : uint8_t {
  kEE = 0,       // M_ee > 1.0
  kMuMu = 1,     // M_mumu > 1.98
  kPiPi = 2,     // M_pipi < 2.0
  kKK = 3,       // M_KK < 2.5
  kPPbar = 4,    // no mass window
  kEEProbe = 5,  // ee tag-and-probe: one leg |nsigma_e| < 3 and |nsigma_pi| > 3, the other free; M_ee > 1.0; unprescaled class only
  kNHypotheses = 6
};
/// bits of UPCPairRofs::sampleFlags
enum RofSample : uint8_t {
  kHasPair = 0, // the ROF holds at least one stored pair
  kZB = 1,      // zero-bias summary sample (fraction zbFraction of the stored ROFs)
  kZBBCs = 2,   // zero-bias sample with BC rows (fraction zbBCFraction)
  kRofBCs = 3   // the UPCRofBCs rows of the ROF are stored in UPCPairRofBCs
};
/// bits of the leg flags
enum LegFlag : uint8_t {
  kPV = 0,        // PV contributor
  kOrphan = 1,    // no vertex
  kTimeRange = 2, // time error is a range
  kTOF = 3,       // TOF match
  kPositive = 4   // positive charge
};
/// bits of UPCPairs::quietFlags (quiet test of the pair BC, window clipped to the ROF +-1 BC)
enum QuietRule : uint8_t {
  kQuiet3Sigma = 0, // TOF pair: +-1 BC around the TOF BC; otherwise +-max(3, 3 sigma) around the pair time
  kQuiet4Sigma = 1  // same with 4 sigma
};
} // namespace upcpair

// ---------------------------------------------------------------- ROFs
namespace upcpairrof
{
DECLARE_SOA_COLUMN(RunNumber, runNumber, int32_t);
DECLARE_SOA_COLUMN(TfId, tfId, uint32_t);
DECLARE_SOA_COLUMN(RofBC, rofBC, uint64_t);
DECLARE_SOA_COLUMN(RofFlags, rofFlags, uint8_t);       //! as UPCRofs::rofFlags
DECLARE_SOA_COLUMN(SampleFlags, sampleFlags, uint8_t); //! upcpair::RofSample bits
DECLARE_SOA_COLUMN(NVtxStd, nVtxStd, uint8_t);
DECLARE_SOA_COLUMN(NVtxUpc, nVtxUpc, uint8_t);
DECLARE_SOA_COLUMN(MaxContrib, maxContrib, uint16_t);
DECLARE_SOA_COLUMN(Ft0AMax, ft0AMax, float);
DECLARE_SOA_COLUMN(Ft0CMax, ft0CMax, float);
DECLARE_SOA_COLUMN(Fv0AMax, fv0AMax, float);
DECLARE_SOA_COLUMN(FddAMax, fddAMax, float);
DECLARE_SOA_COLUMN(FddCMax, fddCMax, float);
DECLARE_SOA_COLUMN(NZNA, nZNA, uint16_t);
DECLARE_SOA_COLUMN(NZNC, nZNC, uint16_t);
DECLARE_SOA_COLUMN(VetoBCs, vetoBCs, std::vector<int16_t>); //! as UPCRofs::vetoBCs
DECLARE_SOA_COLUMN(NOrphans, nOrphans, uint16_t);
DECLARE_SOA_COLUMN(NTPCOnly, nTPCOnly, uint16_t);
DECLARE_SOA_COLUMN(NTracks, nTracks, uint16_t);   //! stored tracks of the ROF
DECLARE_SOA_COLUMN(NGood, nGood, uint16_t);       //! good tracks (common leg quality cuts, any pT) of the ROF; the prescale class uses it
DECLARE_SOA_COLUMN(NFitZero, nFitZero, uint16_t); //! FIT zero-amplitude colliding BCs of the ROF outside the ITS ROF border
} // namespace upcpairrof

DECLARE_SOA_TABLE(UPCPairRofs, "AOD", "UPCPAIRROF", //! ROFs with a stored pair and the zero-bias normalisation samples
                  o2::soa::Index<>,
                  upcpairrof::RunNumber, upcpairrof::TfId, upcpairrof::RofBC, upcpairrof::RofFlags, upcpairrof::SampleFlags,
                  upcpairrof::NVtxStd, upcpairrof::NVtxUpc, upcpairrof::MaxContrib,
                  upcpairrof::Ft0AMax, upcpairrof::Ft0CMax, upcpairrof::Fv0AMax, upcpairrof::FddAMax, upcpairrof::FddCMax,
                  upcpairrof::NZNA, upcpairrof::NZNC, upcpairrof::VetoBCs, upcpairrof::NOrphans, upcpairrof::NTPCOnly,
                  upcpairrof::NTracks, upcpairrof::NGood, upcpairrof::NFitZero);
using UPCPairRof = UPCPairRofs::iterator;

// ---------------------------------------------------------------- BC rows of selected ROFs
namespace upcpairrofbc
{
DECLARE_SOA_INDEX_COLUMN_FULL(UpcPairRof, upcPairRof, int32_t, UPCPairRofs, "");
DECLARE_SOA_COLUMN(BcInRof, bcInRof, int16_t);
DECLARE_SOA_COLUMN(Ft0AAmp, ft0AAmp, float);
DECLARE_SOA_COLUMN(Ft0CAmp, ft0CAmp, float);
DECLARE_SOA_COLUMN(Ft0ATime, ft0ATime, float);
DECLARE_SOA_COLUMN(Ft0CTime, ft0CTime, float);
DECLARE_SOA_COLUMN(Ft0TriggerMask, ft0TriggerMask, uint8_t);
DECLARE_SOA_COLUMN(Fv0AAmp, fv0AAmp, float);
DECLARE_SOA_COLUMN(Fv0ATime, fv0ATime, float);
DECLARE_SOA_COLUMN(ZnaEnergy, znaEnergy, float);
DECLARE_SOA_COLUMN(ZncEnergy, zncEnergy, float);
DECLARE_SOA_COLUMN(ZnaTime, znaTime, float);
DECLARE_SOA_COLUMN(ZncTime, zncTime, float);
DECLARE_SOA_COLUMN(BcFlags, bcFlags, uint8_t);
} // namespace upcpairrofbc

DECLARE_SOA_TABLE(UPCPairRofBCs, "AOD", "UPCPAIRROFBC", //! UPCRofBCs rows of the UPCPairRofs with sampleFlags bit kRofBCs
                  upcpairrofbc::UpcPairRofId, upcpairrofbc::BcInRof,
                  upcpairrofbc::Ft0AAmp, upcpairrofbc::Ft0CAmp, upcpairrofbc::Ft0ATime, upcpairrofbc::Ft0CTime, upcpairrofbc::Ft0TriggerMask,
                  upcpairrofbc::Fv0AAmp, upcpairrofbc::Fv0ATime,
                  upcpairrofbc::ZnaEnergy, upcpairrofbc::ZncEnergy, upcpairrofbc::ZnaTime, upcpairrofbc::ZncTime, upcpairrofbc::BcFlags);

// ---------------------------------------------------------------- pairs
// Leg columns are declared twice (suffix 1, 2). Precision: floats other than times keep 14 mantissa bits (10 for signals, errors,
// amplitudes); TPC nsigma are int8 in units of 0.1 (|n| <= 12.7, saturated); times are full floats (TOF resolution).
#define UPC_PAIR_LEG_COLUMNS(N)                                                                                         \
  DECLARE_SOA_COLUMN(Pt##N, pt##N, float);                         /*! pT at the beam-line DCA point (GeV/c) */        \
  DECLARE_SOA_COLUMN(Eta##N, eta##N, float);                                                                            \
  DECLARE_SOA_COLUMN(Phi##N, phi##N, float);                                                                            \
  DECLARE_SOA_COLUMN(DcaXY##N, dcaXY##N, float);                   /*! signed DCA to the beam line in xy (cm) */        \
  DECLARE_SOA_COLUMN(DcaXYErr##N, dcaXYErr##N, float);                                                                  \
  DECLARE_SOA_COLUMN(ZDca##N, zDca##N, float);                     /*! z at the beam-line DCA point (cm) */             \
  DECLARE_SOA_COLUMN(Time##N, time##N, float);                     /*! ns from the ROF start (full float) */            \
  DECLARE_SOA_COLUMN(TimeRes##N, timeRes##N, float);                                                                    \
  DECLARE_SOA_COLUMN(LegFlags##N, legFlags##N, uint8_t);           /*! upcpair::LegFlag bits */                         \
  DECLARE_SOA_COLUMN(TpcSignal##N, tpcSignal##N, float);                                                                \
  DECLARE_SOA_COLUMN(TpcInnerParam##N, tpcInnerParam##N, float);                                                        \
  DECLARE_SOA_COLUMN(TpcNSigmaEl##N, tpcNSigmaEl##N, int8_t);      /*! x 0.1 */                                         \
  DECLARE_SOA_COLUMN(TpcNSigmaMu##N, tpcNSigmaMu##N, int8_t);                                                           \
  DECLARE_SOA_COLUMN(TpcNSigmaPi##N, tpcNSigmaPi##N, int8_t);                                                           \
  DECLARE_SOA_COLUMN(TpcNSigmaKa##N, tpcNSigmaKa##N, int8_t);                                                           \
  DECLARE_SOA_COLUMN(TpcNSigmaPr##N, tpcNSigmaPr##N, int8_t);                                                           \
  DECLARE_SOA_COLUMN(ItsClusterSizes##N, itsClusterSizes##N, uint32_t);                                                 \
  DECLARE_SOA_COLUMN(TpcNClsFound##N, tpcNClsFound##N, int16_t);                                                        \
  DECLARE_SOA_COLUMN(TpcNClsCrossedRows##N, tpcNClsCrossedRows##N, int16_t);                                            \
  DECLARE_SOA_COLUMN(TpcNClsFindable##N, tpcNClsFindable##N, uint8_t);                                                  \
  DECLARE_SOA_COLUMN(TpcNClsShared##N, tpcNClsShared##N, uint8_t);                                                      \
  DECLARE_SOA_COLUMN(ItsChi2NCl##N, itsChi2NCl##N, float);                                                              \
  DECLARE_SOA_COLUMN(TpcChi2NCl##N, tpcChi2NCl##N, float);                                                              \
  DECLARE_SOA_COLUMN(VtxMode##N, vtxMode##N, int8_t);              /*! -1 orphan, 0 standard, 1 UPC */                  \
  DECLARE_SOA_COLUMN(VtxNContrib##N, vtxNContrib##N, uint16_t);                                                         \
  DECLARE_SOA_COLUMN(VtxNTof##N, vtxNTof##N, uint8_t);                                                                  \
  DECLARE_SOA_COLUMN(VtxZ##N, vtxZ##N, float);                                                                          \
  DECLARE_SOA_COLUMN(VtxBcInRof##N, vtxBcInRof##N, int16_t);       /*! TOF-corrected vertex BC */

namespace upcpaircand
{
DECLARE_SOA_INDEX_COLUMN_FULL(UpcPairRof, upcPairRof, int32_t, UPCPairRofs, "");
DECLARE_SOA_COLUMN(HypMask, hypMask, uint8_t);         //! upcpair::Hypothesis bits
DECLARE_SOA_COLUMN(Weight, weight, float);             //! 1 / prescale probability (1 in the unprescaled class)
DECLARE_SOA_COLUMN(Topo, topo, uint8_t);               //! vertex topology: 0 both PV of one vertex with 2 contributors, 1 same with > 2,
                                                       //! 2 same vertex not both PV, 3 different vertices, 4 one orphan, 5 both orphans
DECLARE_SOA_COLUMN(DcaPair, dcaPair, float);           //! two-track DCA (cm, DCAFitterN)
DECLARE_SOA_COLUMN(DcaPairNorm, dcaPairNorm, float);   //! normalised by its error
DECLARE_SOA_COLUMN(Chi2Pair, chi2Pair, float);         //! DCAFitterN chi2 at the PCA
DECLARE_SOA_COLUMN(FitStatus, fitStatus, uint8_t);     //! 0 converged, 1 no candidate, 2 propagation failure
DECLARE_SOA_COLUMN(Dz, dz, float);                     //! z1 - z2 at the beam-line DCA points (cm)
DECLARE_SOA_COLUMN(DtPull, dtPull, float);             //! (t1 - t2) / sqrt(s1^2 + s2^2)
DECLARE_SOA_COLUMN(PairTime, pairTime, float);         //! ns from the ROF start (TOF leg if any, else error-weighted mean; full float)
DECLARE_SOA_COLUMN(PairTimeErr, pairTimeErr, float);
DECLARE_SOA_COLUMN(PairBC, pairBC, int16_t);           //! BC in ROF of the pair: TOF BC of the TOF leg (both TOF: the one with the
                                                       //! smaller time error; their difference stays in dtPull), else the rounded pair time
DECLARE_SOA_COLUMN(QuietFlags, quietFlags, uint8_t);   //! upcpair::QuietRule bits
DECLARE_SOA_COLUMN(QuietW3, quietW3, float);           //! accidental weight of the 3 sigma rule (0 if not quiet)
DECLARE_SOA_COLUMN(QuietW4, quietW4, float);           //! accidental weight of the 4 sigma rule (0 if not quiet)
DECLARE_SOA_COLUMN(Ft0AAmpBC, ft0AAmpBC, float);       //! FIT / ZN at the pair BC (-1 / -999: no entry)
DECLARE_SOA_COLUMN(Ft0CAmpBC, ft0CAmpBC, float);
DECLARE_SOA_COLUMN(Fv0AAmpBC, fv0AAmpBC, float);
DECLARE_SOA_COLUMN(ZnaEnergyBC, znaEnergyBC, float);
DECLARE_SOA_COLUMN(ZncEnergyBC, zncEnergyBC, float);
DECLARE_SOA_COLUMN(NActive3, nActive3, uint8_t);       //! FT0-active BCs within +-3 BC of the pair BC
DECLARE_SOA_COLUMN(NVtxOther, nVtxOther, uint8_t);     //! vertices of the ROF other than those of the legs (environment without the pair)
DECLARE_SOA_COLUMN(MaxContribOther, maxContribOther, uint16_t); //! largest contributor count among them (0 if none)
UPC_PAIR_LEG_COLUMNS(1)
UPC_PAIR_LEG_COLUMNS(2)
} // namespace upcpaircand

#define UPC_PAIR_LEG_LIST(N)                                                                                                   \
  upcpaircand::Pt##N, upcpaircand::Eta##N, upcpaircand::Phi##N, upcpaircand::DcaXY##N, upcpaircand::DcaXYErr##N,             \
    upcpaircand::ZDca##N, upcpaircand::Time##N, upcpaircand::TimeRes##N, upcpaircand::LegFlags##N, upcpaircand::TpcSignal##N, \
    upcpaircand::TpcInnerParam##N, upcpaircand::TpcNSigmaEl##N, upcpaircand::TpcNSigmaMu##N, upcpaircand::TpcNSigmaPi##N,     \
    upcpaircand::TpcNSigmaKa##N, upcpaircand::TpcNSigmaPr##N, upcpaircand::ItsClusterSizes##N, upcpaircand::TpcNClsFound##N,  \
    upcpaircand::TpcNClsCrossedRows##N, upcpaircand::TpcNClsFindable##N, upcpaircand::TpcNClsShared##N,                       \
    upcpaircand::ItsChi2NCl##N, upcpaircand::TpcChi2NCl##N, upcpaircand::VtxMode##N, upcpaircand::VtxNContrib##N,             \
    upcpaircand::VtxNTof##N, upcpaircand::VtxZ##N, upcpaircand::VtxBcInRof##N

DECLARE_SOA_TABLE(UPCPairs, "AOD", "UPCPAIR", //! two-track candidates (OS and LS), one row per pair
                  upcpaircand::UpcPairRofId, upcpaircand::HypMask, upcpaircand::Weight, upcpaircand::Topo,
                  upcpaircand::DcaPair, upcpaircand::DcaPairNorm, upcpaircand::Chi2Pair, upcpaircand::FitStatus,
                  upcpaircand::Dz, upcpaircand::DtPull, upcpaircand::PairTime, upcpaircand::PairTimeErr, upcpaircand::PairBC,
                  upcpaircand::QuietFlags, upcpaircand::QuietW3, upcpaircand::QuietW4,
                  upcpaircand::Ft0AAmpBC, upcpaircand::Ft0CAmpBC, upcpaircand::Fv0AAmpBC, upcpaircand::ZnaEnergyBC,
                  upcpaircand::ZncEnergyBC, upcpaircand::NActive3, upcpaircand::NVtxOther, upcpaircand::MaxContribOther,
                  UPC_PAIR_LEG_LIST(1), UPC_PAIR_LEG_LIST(2));
using UPCPair = UPCPairs::iterator;

#undef UPC_PAIR_LEG_COLUMNS
#undef UPC_PAIR_LEG_LIST
} // namespace o2::aod

#endif // PWGUD_DATAMODEL_UPCPAIRTABLES_H_
