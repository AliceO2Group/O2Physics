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

/// \file tpcSkimsTableCreator.h
/// \author Annalena Kalteyer <annalena.sophie.kalteyer@cern.ch>
/// \author Christian Sonnabend <christian.sonnabend@cern.ch>
/// \author Jeremy Wilkinson <jeremy.wilkinson@cern.ch>
/// \author Ana Marin <ana.marin@cern.ch>
/// \author Oleksii Lubynets <oleksii.lubynets@cern.ch>
/// \brief  Creates clean samples of particles for PID fits

#ifndef DPG_TASKS_TPC_TPCSKIMSTABLECREATOR_H_
#define DPG_TASKS_TPC_TPCSKIMSTABLECREATOR_H_

#include "Common/DataModel/OccupancyTables.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <ReconstructionDataFormats/PID.h>

#include <array>
#include <cstdint>
#include <string_view>

namespace o2::aod
{
namespace tpcskims
{
DECLARE_SOA_COLUMN(IsGoodRct, isGoodRct, bool);
DECLARE_SOA_COLUMN(InvDeDxExpTPC, invDeDxExpTPC, float);
DECLARE_SOA_COLUMN(Mass, mass, float);
DECLARE_SOA_COLUMN(BetaGamma, betaGamma, float);
DECLARE_SOA_COLUMN(NormMultTPC, normMultTPC, float);
DECLARE_SOA_COLUMN(NormNClustersTPC, normNClustersTPC, float);
DECLARE_SOA_COLUMN(NormNClustersTPCPID, normNClustersTPCPID, float);
DECLARE_SOA_COLUMN(NormNClustersShared, normNClustersShared, float);
DECLARE_SOA_COLUMN(PidIndex, pidIndex, uint8_t);
DECLARE_SOA_COLUMN(NSigTPC, nSigTPC, float);
DECLARE_SOA_COLUMN(NSigTOF, nSigTOF, float);
DECLARE_SOA_COLUMN(NSigITS, nSigITS, float);
DECLARE_SOA_COLUMN(AlphaV0, alphaV0, float);
DECLARE_SOA_COLUMN(QtV0, qtV0, float);
DECLARE_SOA_COLUMN(CosPAV0, cosPAV0, float);
DECLARE_SOA_COLUMN(PtV0, ptV0, float);
DECLARE_SOA_COLUMN(RadiusV0, radiusV0, float);
DECLARE_SOA_COLUMN(GammaPsiPair, gammaPsiPair, float);
DECLARE_SOA_COLUMN(RunNumber, runNumber, int);
DECLARE_SOA_COLUMN(TrackOcc, trackOcc, float);
DECLARE_SOA_COLUMN(Ft0Occ, ft0Occ, float);
DECLARE_SOA_COLUMN(OccMedianTime, occMedianTime, float);
DECLARE_SOA_COLUMN(HadronicRate, hadronicRate, float);
DECLARE_SOA_COLUMN(BcGlobalIndex, bcGlobalIndex, int);
DECLARE_SOA_COLUMN(BcTimeFrameId, bcTimeFrameId, int);
DECLARE_SOA_COLUMN(BcBcInTimeFrame, bcBcInTimeFrame, int);
DECLARE_SOA_COLUMN(NClustersITS, nClustersITS, uint8_t); //! number of ITS clusters of the track
// MC-only columns
DECLARE_SOA_COLUMN(McTunedTPCSignal, mcTunedTPCSignal, float);      //! TPC dE/dx after Tune-on-Data (MC only)
DECLARE_SOA_COLUMN(McPdgCode, mcPdgCode, int);                      //! PDG code of the associated MC particle (0 if no MC match)
DECLARE_SOA_COLUMN(McMotherPdgCode, mcMotherPdgCode, int);          //! PDG code of the first mother of the associated MC particle (0 if none)
DECLARE_SOA_COLUMN(McIsPhysicalPrimary, mcIsPhysicalPrimary, bool); //! Physical-primary flag of the associated MC particle
DECLARE_SOA_COLUMN(McPidIndex, mcPidIndex, int8_t);                 //! True species as o2::track::PID index (-1 if not e/mu/pi/K/p/d/t/He3/alpha or no MC match)
} // namespace tpcskims

#define TPCSKIMS_COLUMNS_BASE      \
  tpcskims::IsGoodRct,             \
    o2::aod::track::TPCSignal,     \
    tpcskims::InvDeDxExpTPC,       \
    o2::aod::track::TPCInnerParam, \
    o2::aod::track::Tgl,           \
    o2::aod::track::Signed1Pt,     \
    o2::aod::track::Eta,           \
    o2::aod::track::Phi,           \
    o2::aod::track::Y,             \
    tpcskims::Mass,                \
    tpcskims::BetaGamma,           \
    tpcskims::NormMultTPC,         \
    tpcskims::NormNClustersTPC,    \
    tpcskims::NormNClustersTPCPID, \
    tpcskims::NormNClustersShared, \
    tpcskims::PidIndex,            \
    tpcskims::NSigTPC,             \
    tpcskims::NSigTOF,             \
    tpcskims::NSigITS,             \
    tpcskims::RunNumber,           \
    tpcskims::TrackOcc,            \
    tpcskims::Ft0Occ,              \
    tpcskims::OccMedianTime,       \
    tpcskims::HadronicRate,        \
    o2::aod::trackqa::TPCdEdxNorm

#define TPCSKIMS_COLUMNS_V0 \
  TPCSKIMS_COLUMNS_BASE,    \
    tpcskims::AlphaV0,      \
    tpcskims::QtV0,         \
    tpcskims::CosPAV0,      \
    tpcskims::PtV0,         \
    tpcskims::RadiusV0,     \
    tpcskims::GammaPsiPair

#define TPCSKIMS_COLUMNS_TOF \
  TPCSKIMS_COLUMNS_BASE,     \
    tpcskims::NClustersITS,  \
    o2::aod::track::DcaXY,   \
    o2::aod::track::DcaZ

#define TPCSKIMS_COLUMNS_MC        \
  tpcskims::McTunedTPCSignal,      \
    tpcskims::McPdgCode,           \
    tpcskims::McMotherPdgCode,     \
    tpcskims::McIsPhysicalPrimary, \
    tpcskims::McPidIndex

#define TPCSKIMS_COLUMNS_TRACK_QA                   \
  tpcskims::BcGlobalIndex,                          \
    tpcskims::BcTimeFrameId,                        \
    tpcskims::BcBcInTimeFrame,                      \
    o2::aod::trackqa::TPCClusterByteMask,           \
    o2::aod::trackqa::TPCdEdxMax0R,                 \
    o2::aod::trackqa::TPCdEdxMax1R,                 \
    o2::aod::trackqa::TPCdEdxMax2R,                 \
    o2::aod::trackqa::TPCdEdxMax3R,                 \
    o2::aod::trackqa::TPCdEdxTot0R,                 \
    o2::aod::trackqa::TPCdEdxTot1R,                 \
    o2::aod::trackqa::TPCdEdxTot2R,                 \
    o2::aod::trackqa::TPCdEdxTot3R,                 \
    o2::aod::trackmeanocc::TmoPrimUnfm80,           \
    o2::aod::trackmeanocc::TmoFV0AUnfm80,           \
    o2::aod::trackmeanocc::TmoFT0AUnfm80,           \
    o2::aod::trackmeanocc::TmoFT0CUnfm80,           \
    o2::aod::trackmeanocc::TmoRobustT0V0PrimUnfm80, \
    o2::aod::trackmeanocc::TwmoPrimUnfm80,          \
    o2::aod::trackmeanocc::TwmoFV0AUnfm80,          \
    o2::aod::trackmeanocc::TwmoFT0AUnfm80,          \
    o2::aod::trackmeanocc::TwmoFT0CUnfm80,          \
    o2::aod::trackmeanocc::TwmoRobustT0V0PrimUnfm80

DECLARE_SOA_TABLE(SkimmedTPCV0Tree, "AOD", "TPCSKIMV0TREE",
                  TPCSKIMS_COLUMNS_V0);

DECLARE_SOA_TABLE(SkimmedTPCV0TreeWithTrkQA, "AOD", "TPCSKIMV0WQA",
                  TPCSKIMS_COLUMNS_V0,
                  TPCSKIMS_COLUMNS_TRACK_QA);

DECLARE_SOA_TABLE(SkimmedTPCTOFTree, "AOD", "TPCTOFSKIMTREE",
                  TPCSKIMS_COLUMNS_TOF);

DECLARE_SOA_TABLE(SkimmedTPCTOFTreeWithTrkQA, "AOD", "TPCTOFSKIMWQA",
                  TPCSKIMS_COLUMNS_TOF,
                  TPCSKIMS_COLUMNS_TRACK_QA);

// MC companion tables: filled only by the *Mc process functions, one row for each row of
// SkimmedTPCV0Tree(WithTrkQA) / SkimmedTPCTOFTree(WithTrkQA), in the same order (row-aligned, joinable)
DECLARE_SOA_TABLE(SkimmedTPCV0TreeMc, "AOD", "TPCSKIMV0MC",
                  TPCSKIMS_COLUMNS_MC);

DECLARE_SOA_TABLE(SkimmedTPCTOFTreeMc, "AOD", "TPCTOFSKIMMC",
                  TPCSKIMS_COLUMNS_MC);

#undef TPCSKIMS_COLUMNS_MC
#undef TPCSKIMS_COLUMNS_TRACK_QA
#undef TPCSKIMS_COLUMNS_TOF
#undef TPCSKIMS_COLUMNS_V0
#undef TPCSKIMS_COLUMNS_BASE
} // namespace o2::aod

namespace o2::dpg_tpcskimstablecreator
{
enum {
  ModeStandard = 0,
  ModeWithdEdxTrkQA,
  ModeWithTrkQA
};

constexpr o2::track::PID::ID PidElectron{o2::track::PID::Electron};
constexpr o2::track::PID::ID PidPion{o2::track::PID::Pion};
constexpr o2::track::PID::ID PidKaon{o2::track::PID::Kaon};
constexpr o2::track::PID::ID PidProton{o2::track::PID::Proton};
constexpr o2::track::PID::ID PidDeuteron{o2::track::PID::Deuteron};
constexpr o2::track::PID::ID PidTriton{o2::track::PID::Triton};

constexpr int UndefValueInt{-999};
constexpr float UndefValueFloat{-999.f};
constexpr double UndefValueDouble{-999.};

// an arbitrary big value to convert multiplicity into a value between 0 and 1
constexpr double MultiplicityNorm{11000.};

constexpr float OneToKilo{1e-3f};

constexpr std::array<std::string_view, o2::track::PID::NIDs> ParticleNames{"e", "#mu", "#pi", "K", "p", "d", "t", "{}^{3}He", "#alpha"};
} // namespace o2::dpg_tpcskimstablecreator
#endif // DPG_TASKS_TPC_TPCSKIMSTABLECREATOR_H_
