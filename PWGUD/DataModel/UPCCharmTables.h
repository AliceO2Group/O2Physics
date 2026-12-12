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

/// \file UPCCharmTables.h
/// \brief Charm-hadron candidates of photonuclear production (D0 -> K pi, D*+ -> D0 pi+, D+ -> K pi pi, D+/Ds+ -> K K pi,
///        Lc+ -> p K pi) built ROF by ROF from the upc-rof-skim derived data (UPCRofTables.h), with their ROF context.
///
///   UPCCharmRofs    one row per ROF holding a stored candidate; same columns as UPCPairRofs (UPCPairTables.h)
///   UPCCharmRofBCs  the UPCRofBCs rows of these ROFs (sampleFlags bit kRofBCs); same columns as UPCPairRofBCs
///   UPCD0Cands      2-prong candidates (prong 0 positive, prong 1 negative)
///   UPCDstarCands   D*: index of the D0 candidate, the soft pion and Delta M
///   UPCKPiPiCands   3-prong candidates of the K pi pi final state (D+ -> K- pi+ pi+)
///   UPCKKPiCands    3-prong candidates of the K K pi final state (D+, Ds+ -> K+ K- pi+)
///   UPCPKPiCands    3-prong candidates of the p K pi final state (Lc+ -> p K- pi+)
///   In the 3-prong tables prongs 0 and 2 have the charge of the candidate, prong 1 the opposite one. A triplet compatible with
///   several final states (overlapping TPC bands) is stored in each of their tables; hypMask holds only the bits of the table.
/// The producer fills only the channels switched on (doD0, doDstar, doKPiPi, doKKPi, doPKPi); the other tables stay empty.
/// Prong kinematics are taken at the secondary vertex (DCAFitterN), so the invariant mass of any hypothesis is computed offline from them;
/// the impact parameters and times are those of the tracks at the beam line. The topology is given w.r.t. three primary vertices:
/// the beam line (x, y of the mean vertex, z of the secondary vertex), the reconstructed vertex of the prongs (PV), and that vertex
/// refitted without the prongs (PVertexer).
/// Index naming follows the AO2D-merger rule of UPCRofTables.h (table name = descriptor + "s").
/// \author Minjung Kim (CERN)

#ifndef PWGUD_DATAMODEL_UPCCHARMTABLES_H_
#define PWGUD_DATAMODEL_UPCCHARMTABLES_H_

#include "PWGUD/DataModel/UPCPairTables.h"

#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>

#include <cstdint>

namespace o2::aod
{
namespace upccharm
{
/// bits of UPCD0Cands::hypMask (|TPC nsigma| < cut of the assigned species, mass window)
enum D0Hypothesis : uint8_t {
  kD0ToKPi = 0,    // prong 1 (negative) K, prong 0 pi: D0 -> K- pi+
  kD0barToKPi = 1, // prong 0 (positive) K, prong 1 pi: D0bar -> K+ pi-
  kND0Hypotheses = 2
};
/// bits of hypMask of the 3-prong tables (UPCKPiPiCands: kKPiPi; UPCKKPiCands: kKKPi0, kKKPi2; UPCPKPiCands: kPKPi, kPiKP)
enum ThreeProngHypothesis : uint8_t {
  kKPiPi = 0, // prong 1 K, prongs 0, 2 pi: D+ -> K- pi+ pi+
  kKKPi0 = 1, // prongs 0, 1 K, prong 2 pi: D+, Ds+ -> K+ K- pi+
  kKKPi2 = 2, // prongs 2, 1 K, prong 0 pi
  kPKPi = 3,  // prong 0 p, prong 1 K, prong 2 pi: Lc+ -> p K- pi+
  kPiKP = 4,  // prong 0 pi, prong 1 K, prong 2 p
  kN3ProngHypotheses = 5
};
/// bits of the candidate flags
enum CandFlag : uint8_t {
  kPrescaleKept = 0, // kept by the prescale of the busy ROFs (use these rows, with the weight, for the inclusive analysis)
  kForDstar = 1,     // D0 only: stored because a D* candidate points to it (the D0 analysis skips rows without kPrescaleKept;
                     // with doD0 off, no D0 row has kPrescaleKept)
  kHasPV = 2,        // a prong belongs to a reconstructed vertex (the PV columns are filled)
  kRefitOK = 3,      // the PV refitted without the prongs converged
  kSameVertex = 4    // all prongs belong to the same vertex
};
/// bits of the quiet flags (FT0 quiet test of the candidate BC, per side, window clipped to the ROF +-1 BC)
enum CharmQuiet : uint8_t {
  kQuietA = 0, // no FT0A activity (TOF candidate: +-1 BC around the TOF BC; otherwise +-max(3, 3 sigma) around the candidate time)
  kQuietC = 1  // no FT0C activity
};
/// bits of UPCCharmRofs::sampleFlags
enum CharmRofSample : uint8_t {
  kHasCand = 0,
  kRofBCs = 3 // as upcpair::kRofBCs
};
} // namespace upccharm

// ---------------------------------------------------------------- ROFs and their BC rows (same columns as the pair tables)
DECLARE_SOA_TABLE(UPCCharmRofs, "AOD", "UPCCHARMROF", //! ROFs with a stored charm candidate
                  o2::soa::Index<>,
                  upcpairrof::RunNumber, upcpairrof::TfId, upcpairrof::RofBC, upcpairrof::RofFlags, upcpairrof::SampleFlags,
                  upcpairrof::NVtxStd, upcpairrof::NVtxUpc, upcpairrof::MaxContrib,
                  upcpairrof::Ft0AMax, upcpairrof::Ft0CMax, upcpairrof::Fv0AMax, upcpairrof::FddAMax, upcpairrof::FddCMax,
                  upcpairrof::NZNA, upcpairrof::NZNC, upcpairrof::VetoBCs, upcpairrof::NOrphans, upcpairrof::NTPCOnly,
                  upcpairrof::NTracks, upcpairrof::NGood, upcpairrof::NFitZero);
using UPCCharmRof = UPCCharmRofs::iterator;

namespace upccharmrofbc
{
DECLARE_SOA_INDEX_COLUMN_FULL(UpcCharmRof, upcCharmRof, int32_t, UPCCharmRofs, "");
} // namespace upccharmrofbc

DECLARE_SOA_TABLE(UPCCharmRofBCs, "AOD", "UPCCHARMROFBC", //! UPCRofBCs rows of the UPCCharmRofs with sampleFlags bit kRofBCs
                  upccharmrofbc::UpcCharmRofId, upcpairrofbc::BcInRof,
                  upcpairrofbc::Ft0AAmp, upcpairrofbc::Ft0CAmp, upcpairrofbc::Ft0ATime, upcpairrofbc::Ft0CTime, upcpairrofbc::Ft0TriggerMask,
                  upcpairrofbc::Fv0AAmp, upcpairrofbc::Fv0ATime,
                  upcpairrofbc::ZnaEnergy, upcpairrofbc::ZncEnergy, upcpairrofbc::ZnaTime, upcpairrofbc::ZncTime, upcpairrofbc::BcFlags);

// ---------------------------------------------------------------- candidate columns
// Precision as UPCPairs: floats keep 14 mantissa bits (10 for signals, errors, amplitudes), TPC nsigma int8 x 0.1, times full floats.
#define UPC_CHARM_PRONG_COLUMNS(N)                                                             \
  DECLARE_SOA_COLUMN(Pt##N, pt##N, float); /*! at the secondary vertex (GeV/c) */              \
  DECLARE_SOA_COLUMN(Eta##N, eta##N, float);                                                   \
  DECLARE_SOA_COLUMN(Phi##N, phi##N, float);                                                   \
  DECLARE_SOA_COLUMN(DcaXY##N, dcaXY##N, float); /*! signed DCA to the beam line in xy (cm) */ \
  DECLARE_SOA_COLUMN(DcaXYErr##N, dcaXYErr##N, float);                                         \
  DECLARE_SOA_COLUMN(Time##N, time##N, float); /*! ns from the ROF start (full float) */       \
  DECLARE_SOA_COLUMN(TimeRes##N, timeRes##N, float);                                           \
  DECLARE_SOA_COLUMN(ProngFlags##N, prongFlags##N, uint8_t); /*! upcpair::LegFlag bits */      \
  DECLARE_SOA_COLUMN(TpcSignal##N, tpcSignal##N, float);                                       \
  DECLARE_SOA_COLUMN(TpcInnerParam##N, tpcInnerParam##N, float);                               \
  DECLARE_SOA_COLUMN(TpcNSigmaPi##N, tpcNSigmaPi##N, int8_t); /*! x 0.1 */                     \
  DECLARE_SOA_COLUMN(TpcNSigmaKa##N, tpcNSigmaKa##N, int8_t);                                  \
  DECLARE_SOA_COLUMN(TpcNSigmaPr##N, tpcNSigmaPr##N, int8_t);                                  \
  DECLARE_SOA_COLUMN(ItsClusterSizes##N, itsClusterSizes##N, uint32_t);                        \
  DECLARE_SOA_COLUMN(TpcNClsFound##N, tpcNClsFound##N, int16_t);                               \
  DECLARE_SOA_COLUMN(TpcNClsCrossedRows##N, tpcNClsCrossedRows##N, int16_t);                   \
  DECLARE_SOA_COLUMN(ItsChi2NCl##N, itsChi2NCl##N, float);                                     \
  DECLARE_SOA_COLUMN(TpcChi2NCl##N, tpcChi2NCl##N, float);

#define UPC_CHARM_PRONG_LIST(NS, N)                                                                                 \
  NS::Pt##N, NS::Eta##N, NS::Phi##N, NS::DcaXY##N, NS::DcaXYErr##N, NS::Time##N, NS::TimeRes##N, NS::ProngFlags##N, \
    NS::TpcSignal##N, NS::TpcInnerParam##N, NS::TpcNSigmaPi##N, NS::TpcNSigmaKa##N, NS::TpcNSigmaPr##N,             \
    NS::ItsClusterSizes##N, NS::TpcNClsFound##N, NS::TpcNClsCrossedRows##N, NS::ItsChi2NCl##N, NS::TpcChi2NCl##N

// common columns of the 2- and 3-prong candidates
#define UPC_CHARM_CAND_COLUMNS                                                                                                    \
  DECLARE_SOA_COLUMN(HypMask, hypMask, uint8_t);     /*! upccharm::D0Hypothesis / ThreeProngHypothesis bits */                    \
  DECLARE_SOA_COLUMN(CandFlags, candFlags, uint8_t); /*! upccharm::CandFlag bits */                                               \
  DECLARE_SOA_COLUMN(Weight, weight, float);         /*! 1 / prescale probability */                                              \
  DECLARE_SOA_COLUMN(XSv, xSv, float);               /*! secondary vertex (cm) */                                                 \
  DECLARE_SOA_COLUMN(YSv, ySv, float);                                                                                            \
  DECLARE_SOA_COLUMN(ZSv, zSv, float);                                                                                            \
  DECLARE_SOA_COLUMN(Chi2PCA, chi2PCA, float);                                                                                    \
  DECLARE_SOA_COLUMN(DecLenXYBeam, decLenXYBeam, float); /*! w.r.t. the beam line */                                              \
  DECLARE_SOA_COLUMN(DecLenXYBeamErr, decLenXYBeamErr, float);                                                                    \
  DECLARE_SOA_COLUMN(CosPAXYBeam, cosPAXYBeam, float);                                                                            \
  DECLARE_SOA_COLUMN(DecLenPV, decLenPV, float); /*! w.r.t. the PV of the prongs (kHasPV) */                                      \
  DECLARE_SOA_COLUMN(DecLenPVErr, decLenPVErr, float);                                                                            \
  DECLARE_SOA_COLUMN(DecLenXYPV, decLenXYPV, float);                                                                              \
  DECLARE_SOA_COLUMN(CosPAPV, cosPAPV, float);                                                                                    \
  DECLARE_SOA_COLUMN(CosPAXYPV, cosPAXYPV, float);                                                                                \
  DECLARE_SOA_COLUMN(PvNContrib, pvNContrib, uint16_t);                                                                           \
  DECLARE_SOA_COLUMN(PvMode, pvMode, int8_t);    /*! -1 none, 0 standard, 1 UPC */                                                \
  DECLARE_SOA_COLUMN(DecLenRf, decLenRf, float); /*! w.r.t. the PV refitted without the prongs (kRefitOK) */                      \
  DECLARE_SOA_COLUMN(DecLenRfErr, decLenRfErr, float);                                                                            \
  DECLARE_SOA_COLUMN(DecLenXYRf, decLenXYRf, float);                                                                              \
  DECLARE_SOA_COLUMN(CosPARf, cosPARf, float);                                                                                    \
  DECLARE_SOA_COLUMN(CosPAXYRf, cosPAXYRf, float);                                                                                \
  DECLARE_SOA_COLUMN(RfNContrib, rfNContrib, uint16_t); /*! contributors of the refitted PV */                                    \
  DECLARE_SOA_COLUMN(CandTime, candTime, float);        /*! ns from the ROF start (TOF prong if any, else error-weighted mean) */ \
  DECLARE_SOA_COLUMN(CandTimeErr, candTimeErr, float);                                                                            \
  DECLARE_SOA_COLUMN(CandBC, candBC, int16_t);                                                                                    \
  DECLARE_SOA_COLUMN(QuietFlags, quietFlags, uint8_t); /*! upccharm::CharmQuiet bits */                                           \
  DECLARE_SOA_COLUMN(Ft0AAmpBC, ft0AAmpBC, float);     /*! FIT / ZN at the candidate BC (-1 / -999: no entry) */                  \
  DECLARE_SOA_COLUMN(Ft0CAmpBC, ft0CAmpBC, float);                                                                                \
  DECLARE_SOA_COLUMN(Fv0AAmpBC, fv0AAmpBC, float);                                                                                \
  DECLARE_SOA_COLUMN(ZnaEnergyBC, znaEnergyBC, float);                                                                            \
  DECLARE_SOA_COLUMN(ZncEnergyBC, zncEnergyBC, float);                                                                            \
  DECLARE_SOA_COLUMN(NVtxOther, nVtxOther, uint8_t); /*! vertices of the ROF other than those of the prongs */                    \
  DECLARE_SOA_COLUMN(MaxContribOther, maxContribOther, uint16_t);

// NOLINTNEXTLINE(cppcoreguidelines-macro-usage): expands to a column type list of DECLARE_SOA_TABLE
#define UPC_CHARM_CAND_LIST(NS)                                                                                               \
  NS::HypMask, NS::CandFlags, NS::Weight, NS::XSv, NS::YSv, NS::ZSv, NS::Chi2PCA, NS::DecLenXYBeam, NS::DecLenXYBeamErr,      \
    NS::CosPAXYBeam, NS::DecLenPV, NS::DecLenPVErr, NS::DecLenXYPV, NS::CosPAPV, NS::CosPAXYPV, NS::PvNContrib, NS::PvMode,   \
    NS::DecLenRf, NS::DecLenRfErr, NS::DecLenXYRf, NS::CosPARf, NS::CosPAXYRf, NS::RfNContrib, NS::CandTime, NS::CandTimeErr, \
    NS::CandBC, NS::QuietFlags, NS::Ft0AAmpBC, NS::Ft0CAmpBC, NS::Fv0AAmpBC, NS::ZnaEnergyBC, NS::ZncEnergyBC, NS::NVtxOther, \
    NS::MaxContribOther

// ---------------------------------------------------------------- D0
namespace upcd0cand
{
DECLARE_SOA_INDEX_COLUMN_FULL(UpcCharmRof, upcCharmRof, int32_t, UPCCharmRofs, "");
UPC_CHARM_CAND_COLUMNS
UPC_CHARM_PRONG_COLUMNS(0)
UPC_CHARM_PRONG_COLUMNS(1)
} // namespace upcd0cand

DECLARE_SOA_TABLE(UPCD0Cands, "AOD", "UPCD0CAND", //! 2-prong candidates (D0 -> K pi)
                  o2::soa::Index<>, upcd0cand::UpcCharmRofId, UPC_CHARM_CAND_LIST(upcd0cand),
                  UPC_CHARM_PRONG_LIST(upcd0cand, 0), UPC_CHARM_PRONG_LIST(upcd0cand, 1));
using UPCD0Cand = UPCD0Cands::iterator;

// ---------------------------------------------------------------- D*
namespace upcdstarcand
{
DECLARE_SOA_INDEX_COLUMN_FULL(UpcD0Cand, upcD0Cand, int32_t, UPCD0Cands, "");
DECLARE_SOA_COLUMN(DeltaM, deltaM, float); //! M(K pi pi_s) - M(K pi), K: the D0 prong of charge opposite to the soft pion
DECLARE_SOA_COLUMN(PtSoft, ptSoft, float); //! soft pion at the beam-line DCA point
DECLARE_SOA_COLUMN(EtaSoft, etaSoft, float);
DECLARE_SOA_COLUMN(PhiSoft, phiSoft, float);
DECLARE_SOA_COLUMN(DcaXYSoft, dcaXYSoft, float);
DECLARE_SOA_COLUMN(DcaXYErrSoft, dcaXYErrSoft, float);
DECLARE_SOA_COLUMN(FlagsSoft, flagsSoft, uint8_t);            //! upcpair::LegFlag bits (kPositive: D*+)
DECLARE_SOA_COLUMN(TpcNSigmaPiSoft, tpcNSigmaPiSoft, int8_t); //! x 0.1; -128 without TPC
DECLARE_SOA_COLUMN(ItsClusterSizesSoft, itsClusterSizesSoft, uint32_t);
DECLARE_SOA_COLUMN(TpcNClsFoundSoft, tpcNClsFoundSoft, int16_t);
DECLARE_SOA_COLUMN(ItsChi2NClSoft, itsChi2NClSoft, float);
} // namespace upcdstarcand

DECLARE_SOA_TABLE(UPCDstarCands, "AOD", "UPCDSTARCAND", //! D*+ -> D0 pi+ candidates (and charge conjugate)
                  upcdstarcand::UpcD0CandId, upcdstarcand::DeltaM, upcdstarcand::PtSoft, upcdstarcand::EtaSoft, upcdstarcand::PhiSoft,
                  upcdstarcand::DcaXYSoft, upcdstarcand::DcaXYErrSoft, upcdstarcand::FlagsSoft, upcdstarcand::TpcNSigmaPiSoft,
                  upcdstarcand::ItsClusterSizesSoft, upcdstarcand::TpcNClsFoundSoft, upcdstarcand::ItsChi2NClSoft);
using UPCDstarCand = UPCDstarCands::iterator;

// ---------------------------------------------------------------- 3-prong: K pi pi (D+ -> K- pi+ pi+)
namespace upckpipicand
{
DECLARE_SOA_INDEX_COLUMN_FULL(UpcCharmRof, upcCharmRof, int32_t, UPCCharmRofs, "");
UPC_CHARM_CAND_COLUMNS
UPC_CHARM_PRONG_COLUMNS(0)
UPC_CHARM_PRONG_COLUMNS(1)
UPC_CHARM_PRONG_COLUMNS(2)
} // namespace upckpipicand

DECLARE_SOA_TABLE(UPCKPiPiCands, "AOD", "UPCKPIPICAND", //! 3-prong candidates, K pi pi (D+ -> K- pi+ pi+)
                  upckpipicand::UpcCharmRofId, UPC_CHARM_CAND_LIST(upckpipicand),
                  UPC_CHARM_PRONG_LIST(upckpipicand, 0), UPC_CHARM_PRONG_LIST(upckpipicand, 1),
                  UPC_CHARM_PRONG_LIST(upckpipicand, 2));
using UPCKPiPiCand = UPCKPiPiCands::iterator;

// ---------------------------------------------------------------- 3-prong: K K pi (D+, Ds+ -> K+ K- pi+)
namespace upckkpicand
{
DECLARE_SOA_INDEX_COLUMN_FULL(UpcCharmRof, upcCharmRof, int32_t, UPCCharmRofs, "");
UPC_CHARM_CAND_COLUMNS
UPC_CHARM_PRONG_COLUMNS(0)
UPC_CHARM_PRONG_COLUMNS(1)
UPC_CHARM_PRONG_COLUMNS(2)
} // namespace upckkpicand

DECLARE_SOA_TABLE(UPCKKPiCands, "AOD", "UPCKKPICAND", //! 3-prong candidates, K K pi (D+, Ds+ -> K+ K- pi+)
                  upckkpicand::UpcCharmRofId, UPC_CHARM_CAND_LIST(upckkpicand),
                  UPC_CHARM_PRONG_LIST(upckkpicand, 0), UPC_CHARM_PRONG_LIST(upckkpicand, 1),
                  UPC_CHARM_PRONG_LIST(upckkpicand, 2));
using UPCKKPiCand = UPCKKPiCands::iterator;

// ---------------------------------------------------------------- 3-prong: p K pi (Lc+ -> p K- pi+)
namespace upcpkpicand
{
DECLARE_SOA_INDEX_COLUMN_FULL(UpcCharmRof, upcCharmRof, int32_t, UPCCharmRofs, "");
UPC_CHARM_CAND_COLUMNS
UPC_CHARM_PRONG_COLUMNS(0)
UPC_CHARM_PRONG_COLUMNS(1)
UPC_CHARM_PRONG_COLUMNS(2)
} // namespace upcpkpicand

DECLARE_SOA_TABLE(UPCPKPiCands, "AOD", "UPCPKPICAND", //! 3-prong candidates, p K pi (Lc+ -> p K- pi+)
                  upcpkpicand::UpcCharmRofId, UPC_CHARM_CAND_LIST(upcpkpicand),
                  UPC_CHARM_PRONG_LIST(upcpkpicand, 0), UPC_CHARM_PRONG_LIST(upcpkpicand, 1),
                  UPC_CHARM_PRONG_LIST(upcpkpicand, 2));
using UPCPKPiCand = UPCPKPiCands::iterator;

#undef UPC_CHARM_PRONG_COLUMNS
#undef UPC_CHARM_PRONG_LIST
#undef UPC_CHARM_CAND_COLUMNS
#undef UPC_CHARM_CAND_LIST
} // namespace o2::aod

#endif // PWGUD_DATAMODEL_UPCCHARMTABLES_H_
