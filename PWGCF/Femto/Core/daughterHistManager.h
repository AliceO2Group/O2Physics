// Copyright 2019-2025 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

/// \file daughterHistManager.h
/// \brief histogram manager for daughters of composite particles (V0s, cascades, photons, ...)
/// \author Anton Riedel, TU München, anton.riedel@tum.de
///
/// Daughters are not stored as tracks, their kinematics at the decay vertex are reconstructed from the
/// mother kinematics and the decay tables (see decayKinematics.h). This manager takes the daughter
/// kinematics as numbers and the daughter row (FDaughters, joined with FDaughterExtras and the
/// FDaughterXxxPids tables for QA, and FDaughterLabels for MC), so it can be reused for any kind of daughter.
/// The QA mirrors the one of the track histogram manager, except for the DCA, the TOF mass, the ITS PID and the combined PID
/// (daughters of weak decays usually have too few ITS hits for ITS PID).

#ifndef PWGCF_FEMTO_CORE_DAUGHTERHISTMANAGER_H_
#define PWGCF_FEMTO_CORE_DAUGHTERHISTMANAGER_H_

#include "PWGCF/Femto/Core/histManager.h"
#include "PWGCF/Femto/Core/modes.h"

#include <CommonConstants/MathConstants.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/Logger.h>

#include <TH1.h>

#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <string>
#include <string_view>
#include <vector>

namespace o2::analysis::femto::daughterhistmanager
{
enum DaughterHist {
  // analysis
  kPt,
  kEta,
  kPhi,
  // qa
  kIsTrack,
  kPTpc,
  kItsCluster,
  kItsClusterIb,
  kItsLayerHits,
  kTpcCrossedRows,
  kTpcCluster,
  kTpcClusterOverCrossedRows,
  kTpcClusterShared,
  kTpcClusterFractionShared,
  kItsChi2,
  kTpcChi2,
  // 2d qa
  kPtVsEta,
  kPtVsPhi,
  kPhiVsEta,
  kPtVsItsCluster,
  kPtVsTpcCluster,
  kPtVsTpcCrossedRows,
  kPVsPTpc,
  // pid
  kTpcSignal,
  kTpcPion,
  kTpcKaon,
  kTpcProton,
  // mc
  kOrigin,
  kPdg,
  kPdgMother,
  kTruePtVsPt,
  kTrueEtaVsEta,
  kTruePhiVsPhi,
  kDaughterHistLast
};

// NOLINTBEGIN(cppcoreguidelines-macro-usage)
#define DAUGHTER_DEFAULT_BINNING                                                                                                                                                                         \
  o2::framework::Configurable<int> momentumType{"momentumType", static_cast<int>(modes::MomentumType::kPAtPv), "Momentum on x-axis of PID plots (0->Pt, 1->P at decay vertex, 2->P at TPC inner wall)"}; \
  o2::framework::ConfigurableAxis pt{"pt", {{600, 0, 6}}, "Pt"};                                                                                                                                         \
  o2::framework::ConfigurableAxis eta{"eta", {{300, -1.5, 1.5}}, "Eta"};                                                                                                                                 \
  o2::framework::ConfigurableAxis phi{"phi", {{720, 0, 1.f * o2::constants::math::TwoPI}}, "Phi"};                                                                                                       \
  o2::framework::ConfigurableAxis p{"p", {{300, 0, 6}}, "Momentum axis, used for all PID histograms and the momentum correlation histogram"};                                                            \
  o2::framework::ConfigurableAxis pTpc{"pTpc", {{300, 0, 6}}, "Momentum at the inner wall of the TPC"};                                                                                                  \
  o2::framework::ConfigurableAxis itsCluster{"itsCluster", {{8, -0.5, 7.5}}, "ITS cluster"};                                                                                                             \
  o2::framework::ConfigurableAxis itsClusterIb{"itsClusterIb", {{4, -0.5, 3.5}}, "ITS cluster in inner barrel"};                                                                                         \
  o2::framework::ConfigurableAxis tpcCrossedRows{"tpcCrossedRows", {{161, -0.5, 160.5}}, "TPC crossed rows"};                                                                                            \
  o2::framework::ConfigurableAxis tpcCluster{"tpcCluster", {{161, -0.5, 160.5}}, "TPC cluster"};                                                                                                         \
  o2::framework::ConfigurableAxis tpcClusterOverCrossedRows{"tpcClusterOverCrossedRows", {{75, 0, 1.5}}, "TPC cluster over TPC crossed rows"};                                                           \
  o2::framework::ConfigurableAxis tpcClusterShared{"tpcClusterShared", {{161, -0.5, 160.5}}, "TPC cluster shared"};                                                                                      \
  o2::framework::ConfigurableAxis tpcClusterFractionShared{"tpcClusterFractionShared", {{60, 0, 1.2}}, "TPC cluster fraction shared"};                                                                   \
  o2::framework::ConfigurableAxis itsChi2{"itsChi2", {{100, 0, 50}}, "ITS chi2 / cluster"};                                                                                                              \
  o2::framework::ConfigurableAxis tpcChi2{"tpcChi2", {{100, 0, 10}}, "TPC chi2 / cluster"};                                                                                                              \
  o2::framework::ConfigurableAxis tpcSignal{"tpcSignal", {{150, 0, 150}}, "TPC signal"};                                                                                                                 \
  o2::framework::ConfigurableAxis tpcPion{"tpcPion", {{200, -5, 5}}, "TPC PID for pion"};                                                                                                                \
  o2::framework::ConfigurableAxis tpcKaon{"tpcKaon", {{200, -5, 5}}, "TPC PID for kaon"};                                                                                                                \
  o2::framework::ConfigurableAxis tpcProton{"tpcProton", {{200, -5, 5}}, "TPC PID for proton"};                                                                                                          \
  o2::framework::ConfigurableAxis pdgCodes{"pdgCodes", {{8001, -4000.5, 4000.5}}, "MC ONLY: PDG codes of the daughter and its mother"};

template <auto& Prefix>
struct ConfDaughterBinning : o2::framework::ConfigurableGroup {
  std::string prefix = Prefix;
  DAUGHTER_DEFAULT_BINNING
};
#undef DAUGHTER_DEFAULT_BINNING

// same prefixes as the binning of the daughters stored as tracks before, so existing configurations keep working
inline constexpr const char PrefixV01PosDauBinning[] = "V01PosDauBinning";
inline constexpr const char PrefixV01NegDauBinning[] = "V01NegDauBinning";
inline constexpr const char PrefixV02PosDauBinning[] = "V02PosDauBinning";
inline constexpr const char PrefixV02NegDauBinning[] = "V02NegDauBinning";
inline constexpr const char PrefixCascadePosDauBinning[] = "CascadePosDauBinning";
inline constexpr const char PrefixCascadeNegDauBinning[] = "CascadeNegDauBinning";
inline constexpr const char PrefixCascadeBachelorBinning[] = "CascadeBachelorBinning";
inline constexpr const char PrefixSigma0PosDauBinning[] = "Sigma0PosDauBinning";
inline constexpr const char PrefixSigma0NegDauBinning[] = "Sigma0NegDauBinning";
inline constexpr const char PrefixKinkChaDauBinning[] = "KinkChaDauBinning";
inline constexpr const char PrefixD01PosDauBinning[] = "D01PosDauBinning";
inline constexpr const char PrefixD01NegDauBinning[] = "D01NegDauBinning";
inline constexpr const char PrefixD02PosDauBinning[] = "D02PosDauBinning";
inline constexpr const char PrefixD02NegDauBinning[] = "D02NegDauBinning";
inline constexpr const char PrefixLc1ProtonDauBinning[] = "Lc1ProtonDauBinning";
inline constexpr const char PrefixLc1KaonDauBinning[] = "Lc1KaonDauBinning";
inline constexpr const char PrefixLc1PionDauBinning[] = "Lc1PionDauBinning";

using ConfV01PosDauBinning = ConfDaughterBinning<PrefixV01PosDauBinning>;
using ConfV01NegDauBinning = ConfDaughterBinning<PrefixV01NegDauBinning>;
using ConfV02PosDauBinning = ConfDaughterBinning<PrefixV02PosDauBinning>;
using ConfV02NegDauBinning = ConfDaughterBinning<PrefixV02NegDauBinning>;
using ConfCascadePosDauBinning = ConfDaughterBinning<PrefixCascadePosDauBinning>;
using ConfCascadeNegDauBinning = ConfDaughterBinning<PrefixCascadeNegDauBinning>;
using ConfCascadeBachelorBinning = ConfDaughterBinning<PrefixCascadeBachelorBinning>;
using ConfSigma0PosDauBinning = ConfDaughterBinning<PrefixSigma0PosDauBinning>;
using ConfSigma0NegDauBinning = ConfDaughterBinning<PrefixSigma0NegDauBinning>;
using ConfKinkChaDauBinning = ConfDaughterBinning<PrefixKinkChaDauBinning>;
using ConfD01PosDauBinning = ConfDaughterBinning<PrefixD01PosDauBinning>;
using ConfD01NegDauBinning = ConfDaughterBinning<PrefixD01NegDauBinning>;
using ConfD02PosDauBinning = ConfDaughterBinning<PrefixD02PosDauBinning>;
using ConfD02NegDauBinning = ConfDaughterBinning<PrefixD02NegDauBinning>;
using ConfLc1ProtonDauBinning = ConfDaughterBinning<PrefixLc1ProtonDauBinning>;
using ConfLc1KaonDauBinning = ConfDaughterBinning<PrefixLc1KaonDauBinning>;
using ConfLc1PionDauBinning = ConfDaughterBinning<PrefixLc1PionDauBinning>;
// NOLINTEND(cppcoreguidelines-macro-usage)

constexpr std::array<histmanager::HistInfo<DaughterHist>, kDaughterHistLast> HistTable = {
  {{kPt, o2::framework::HistType::kTH1F, "hPt", "Transverse momentum at the decay vertex; p_{T} (GeV/#it{c}); Entries"},
   {kEta, o2::framework::HistType::kTH1F, "hEta", "Pseudorapidity; #eta; Entries"},
   {kPhi, o2::framework::HistType::kTH1F, "hPhi", "Azimuthal angle at the decay vertex; #varphi; Entries"},
   {kIsTrack, o2::framework::HistType::kTH1F, "hIsTrack", "Daughter also stored as track; stored as track; Entries"},
   {kPTpc, o2::framework::HistType::kTH1F, "hPTpc", "Momentum at inner wall of TPC; p_{TPC} (GeV/#it{c}); Entries"},
   {kItsCluster, o2::framework::HistType::kTH1F, "hItsCluster", "ITS cluster; ITS cluster; Entries"},
   {kItsClusterIb, o2::framework::HistType::kTH1F, "hItsClusterIb", "ITS cluster in inner barrel; ITS IB cluster; Entries"},
   {kItsLayerHits, o2::framework::HistType::kTH1F, "hItsLayerHits", "ITS layer hits; ITS layer; Entries"},
   {kTpcCrossedRows, o2::framework::HistType::kTH1F, "hTpcCrossedRows", "TPC crossed rows; TPC crossed rows; Entries"},
   {kTpcCluster, o2::framework::HistType::kTH1F, "hTpcCluster", "TPC cluster found; TPC cluster found; Entries"},
   {kTpcClusterOverCrossedRows, o2::framework::HistType::kTH1F, "hTpcClusterOverCrossedRows", "TPC cluster found over crossed rows; TPC cluster found / TPC crossed rows; Entries"},
   {kTpcClusterShared, o2::framework::HistType::kTH1F, "hTpcClusterShared", "TPC cluster shared; TPC cluster shared; Entries"},
   {kTpcClusterFractionShared, o2::framework::HistType::kTH1F, "hTpcClusterFractionShared", "TPC cluster fraction shared; TPC cluster shared / TPC cluster found; Entries"},
   {kItsChi2, o2::framework::HistType::kTH1F, "hItsChi2", "ITS #chi^{2}/cluster; ITS #chi^{2}/cluster; Entries"},
   {kTpcChi2, o2::framework::HistType::kTH1F, "hTpcChi2", "TPC #chi^{2}/cluster; TPC #chi^{2}/cluster; Entries"},
   {kPtVsEta, o2::framework::HistType::kTH2F, "hPtVsEta", "p_{T} vs #eta; p_{T} (GeV/#it{c}); #eta"},
   {kPtVsPhi, o2::framework::HistType::kTH2F, "hPtVsPhi", "p_{T} vs #varphi; p_{T} (GeV/#it{c}); #varphi"},
   {kPhiVsEta, o2::framework::HistType::kTH2F, "hPhiVsEta", "#varphi vs #eta; #varphi; #eta"},
   {kPtVsItsCluster, o2::framework::HistType::kTH2F, "hPtVsItsCluster", "p_{T} vs ITS cluster; p_{T} (GeV/#it{c}); ITS cluster"},
   {kPtVsTpcCluster, o2::framework::HistType::kTH2F, "hPtVsTpcCluster", "p_{T} vs TPC cluster found; p_{T} (GeV/#it{c}); TPC cluster found"},
   {kPtVsTpcCrossedRows, o2::framework::HistType::kTH2F, "hPtVsTpcCrossedRows", "p_{T} vs TPC crossed rows; p_{T} (GeV/#it{c}); TPC crossed rows"},
   {kPVsPTpc, o2::framework::HistType::kTH2F, "hPVsPTpc", "p at decay vertex vs p at inner wall of TPC; p (GeV/#it{c}); p_{TPC} (GeV/#it{c})"},
   {kTpcSignal, o2::framework::HistType::kTH2F, "hTpcSignal", "TPC Signal; p (GeV/#it{c}) ; TPC Signal"},
   {kTpcPion, o2::framework::HistType::kTH2F, "hTpcPidPion", "TPC PID Pion; p (GeV/#it{c}) ; n#sigma_{TPC,pi}"},
   {kTpcKaon, o2::framework::HistType::kTH2F, "hTpcPidKaon", "TPC PID Kaon; p (GeV/#it{c}) ; n#sigma_{TPC,K}"},
   {kTpcProton, o2::framework::HistType::kTH2F, "hTpcPidProton", "TPC PID Proton; p (GeV/#it{c}) ; n#sigma_{TPC,p}"},
   {kOrigin, o2::framework::HistType::kTH1F, "hOrigin", "Status Codes (=Origin); Status Code; Entries"},
   {kPdg, o2::framework::HistType::kTH1F, "hPdg", "PDG Codes of the daughter; PDG Code; Entries"},
   {kPdgMother, o2::framework::HistType::kTH1F, "hPdgMother", "PDG Codes of the mother of the daughter; PDG Code; Entries"},
   {kTruePtVsPt, o2::framework::HistType::kTH2F, "hTruePtVsPt", "True transverse momentum vs transverse momentum at the decay vertex; p_{T,True} (GeV/#it{c}); p_{T} (GeV/#it{c})"},
   {kTrueEtaVsEta, o2::framework::HistType::kTH2F, "hTrueEtaVsEta", "True pseudorapidity vs pseudorapidity at the decay vertex; #eta_{True}; #eta"},
   {kTruePhiVsPhi, o2::framework::HistType::kTH2F, "hTruePhiVsPhi", "True azimuthal angle vs azimuthal angle at the decay vertex; #varphi_{True}; #varphi"}},
};

// NOLINTBEGIN(cppcoreguidelines-macro-usage)
#define DAUGHTER_HIST_ANALYSIS_MAP(conf) \
  {kPt, {(conf).pt}},                    \
    {kEta, {(conf).eta}},                \
    {kPhi, {(conf).phi}},

// the mc histograms are only booked in mc processing (mode with kMc), so they are always part of the spec maps
#define DAUGHTER_HIST_MC_MAP(conf)             \
  {kTruePtVsPt, {(conf).pt, (conf).pt}},       \
    {kTrueEtaVsEta, {(conf).eta, (conf).eta}}, \
    {kTruePhiVsPhi, {(conf).phi, (conf).phi}}, \
    {kPdg, {(conf).pdgCodes}},                 \
    {kPdgMother, {(conf).pdgCodes}},

#define DAUGHTER_HIST_QA_MAP(conf)                                    \
  {kIsTrack, {{2, -0.5, 1.5}}},                                       \
    {kPTpc, {(conf).pTpc}},                                           \
    {kItsCluster, {(conf).itsCluster}},                               \
    {kItsClusterIb, {(conf).itsClusterIb}},                           \
    {kItsLayerHits, {{7, -0.5, 6.5}}},                                \
    {kTpcCrossedRows, {(conf).tpcCrossedRows}},                       \
    {kTpcCluster, {(conf).tpcCluster}},                               \
    {kTpcClusterOverCrossedRows, {(conf).tpcClusterOverCrossedRows}}, \
    {kTpcClusterShared, {(conf).tpcClusterShared}},                   \
    {kTpcClusterFractionShared, {(conf).tpcClusterFractionShared}},   \
    {kItsChi2, {(conf).itsChi2}},                                     \
    {kTpcChi2, {(conf).tpcChi2}},                                     \
    {kPtVsEta, {(conf).pt, (conf).eta}},                              \
    {kPtVsPhi, {(conf).pt, (conf).phi}},                              \
    {kPhiVsEta, {(conf).phi, (conf).eta}},                            \
    {kPtVsItsCluster, {(conf).pt, (conf).itsCluster}},                \
    {kPtVsTpcCluster, {(conf).pt, (conf).tpcCluster}},                \
    {kPtVsTpcCrossedRows, {(conf).pt, (conf).tpcCrossedRows}},        \
    {kPVsPTpc, {(conf).p, (conf).pTpc}},                              \
    {kTpcSignal, {(conf).p, (conf).tpcSignal}},                       \
    {kTpcPion, {(conf).p, (conf).tpcPion}},                           \
    {kTpcKaon, {(conf).p, (conf).tpcKaon}},                           \
    {kTpcProton, {(conf).p, (conf).tpcProton}}, // NOLINTEND(cppcoreguidelines-macro-usage)

template <typename T>
std::map<DaughterHist, std::vector<o2::framework::AxisSpec>> makeDaughterHistSpecMap(const T& confBinning)
{
  return std::map<DaughterHist, std::vector<o2::framework::AxisSpec>>{
    DAUGHTER_HIST_ANALYSIS_MAP(confBinning)
      DAUGHTER_HIST_MC_MAP(confBinning)};
}

template <typename T>
std::map<DaughterHist, std::vector<o2::framework::AxisSpec>> makeDaughterQaHistSpecMap(const T& confBinning)
{
  return std::map<DaughterHist, std::vector<o2::framework::AxisSpec>>{
    DAUGHTER_HIST_ANALYSIS_MAP(confBinning)
      DAUGHTER_HIST_QA_MAP(confBinning)
        DAUGHTER_HIST_MC_MAP(confBinning)};
}

#undef DAUGHTER_HIST_ANALYSIS_MAP
#undef DAUGHTER_HIST_QA_MAP
#undef DAUGHTER_HIST_MC_MAP

constexpr std::string_view AnalysisDir = "Kinematics/";
constexpr std::string_view QaDir = "QA/";
constexpr std::string_view PidDir = "PID/";
constexpr std::string_view McDir = "MC/";

/// \class DaughterHistManager
/// \brief Histograms of a daughter of a composite particle
/// Kinematics are the ones at the decay vertex (reconstructed from the decay tables).
/// QA histograms need the daughter row joined with FDaughterExtras, FDaughterPionPids, FDaughterKaonPids
/// and FDaughterProtonPids: the PID of all three species is always filled, independent of the mother.
/// \tparam prefix directory of the histograms in the registry, e.g. "Lambda/PosDaughter/"
template <auto& prefix>
class DaughterHistManager
{
 public:
  DaughterHistManager() = default;
  ~DaughterHistManager() = default;

  /// init without QA histograms (e.g. for pair tasks)
  template <modes::Mode mode>
  void init(o2::framework::HistogramRegistry* registry, std::map<DaughterHist, std::vector<o2::framework::AxisSpec>> const& specs)
  {
    mHistogramRegistry = registry;
    if constexpr (modes::isFlagSet(mode, modes::Mode::kReco)) {
      std::string analysisDir = std::string(prefix) + std::string(AnalysisDir);
      for (auto const& hist : {kPt, kEta, kPhi}) {
        this->add(analysisDir, hist, specs);
      }
    }
    if constexpr (modes::isFlagSet(mode, modes::Mode::kMc)) {
      this->initMc(specs);
    }
  }

  /// \param confBinning binning group of this daughter (ConfPosDaughterBinning, ...), sets the momentum type of the PID histograms
  template <modes::Mode mode, typename T>
  void init(o2::framework::HistogramRegistry* registry, std::map<DaughterHist, std::vector<o2::framework::AxisSpec>> const& specs, T const& confBinning)
  {
    mHistogramRegistry = registry;
    if constexpr (modes::isFlagSet(mode, modes::Mode::kReco)) {
      std::string analysisDir = std::string(prefix) + std::string(AnalysisDir);
      for (auto const& hist : {kPt, kEta, kPhi}) {
        this->add(analysisDir, hist, specs);
      }
    }
    if constexpr (modes::isFlagSet(mode, modes::Mode::kQa)) {
      mMomentumType = static_cast<modes::MomentumType>(confBinning.momentumType.value);

      std::string qaDir = std::string(prefix) + std::string(QaDir);
      for (int hist = kIsTrack; hist <= kPVsPTpc; hist++) {
        this->add(qaDir, static_cast<DaughterHist>(hist), specs);
      }
      std::string pidDir = std::string(prefix) + std::string(PidDir);
      for (auto const& hist : {kTpcSignal, kTpcPion, kTpcKaon, kTpcProton}) {
        this->addPid(pidDir, hist, specs);
      }
    }
    if constexpr (modes::isFlagSet(mode, modes::Mode::kMc)) {
      this->initMc(specs);
    }
  }

  /// fill the histograms of one daughter
  /// pt, eta, phi: kinematics of the daughter at the decay vertex
  /// daughter: row of the daughter table, joined with FDaughterExtras and FDaughterPion/Kaon/ProtonPids for QA
  template <modes::Mode mode, typename T>
  void fill(float pt, float eta, float phi, T const& daughter)
  {
    if constexpr (modes::isFlagSet(mode, modes::Mode::kReco)) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kPt, HistTable)), pt);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kEta, HistTable)), eta);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kPhi, HistTable)), phi);
    }
    if constexpr (modes::isFlagSet(mode, modes::Mode::kQa)) {
      this->fillQa(pt, eta, phi, daughter);
    }
  }

  /// fill the histograms of one daughter in mc processing
  /// daughter: additionally joined with FDaughterLabels
  /// expectedPdgCode: pdg code of the daughter under the decay hypothesis of the mother (e.g. -211 for the negative
  /// daughter of a Lambda); a daughter with a different pdg code is counted as misidentified
  template <modes::Mode mode, typename T1, typename T2, typename T3>
  void fill(float pt, float eta, float phi, T1 const& daughter, int expectedPdgCode, T2 const& col, T3 const& /*mcParticles*/)
  {
    this->template fill<mode>(pt, eta, phi, daughter);
    if constexpr (modes::isFlagSet(mode, modes::Mode::kMc)) {
      this->template fillMc<T3>(pt, eta, phi, daughter, expectedPdgCode, col);
    }
  }

 private:
  void initMc(std::map<DaughterHist, std::vector<o2::framework::AxisSpec>> const& specs)
  {
    std::string mcDir = std::string(prefix) + std::string(McDir);
    for (auto const& hist : {kTruePtVsPt, kTrueEtaVsEta, kTruePhiVsPhi, kPdg, kPdgMother}) {
      this->add(mcDir, hist, specs);
    }
    const o2::framework::AxisSpec axisOrigin = {static_cast<int>(modes::McOrigin::kMcOriginLast), -0.5, static_cast<double>(modes::McOrigin::kMcOriginLast) - 0.5};
    mHistogramRegistry->add(mcDir + getHistNameV2(kOrigin, HistTable), getHistDesc(kOrigin, HistTable), getHistType(kOrigin, HistTable), {axisOrigin});
    auto* axis = mHistogramRegistry->get<TH1>(HIST(prefix) + HIST(McDir) + HIST(histmanager::getHistName(kOrigin, HistTable)))->GetXaxis();
    for (auto const& origin : {modes::McOrigin::kNoMcParticle, modes::McOrigin::kFromWrongCollision, modes::McOrigin::kPhysicalPrimary,
                               modes::McOrigin::kFromSecondaryDecay, modes::McOrigin::kFromMaterial, modes::McOrigin::kMissidentified}) {
      axis->SetBinLabel(1 + static_cast<int>(origin), modes::mcOriginToString(origin));
    }
  }

  template <typename T1, typename T2, typename T3>
  void fillMc(float pt, float eta, float phi, T2 const& daughter, int expectedPdgCode, T3 const& col)
  {
    if (!daughter.has_fMcParticle()) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kPdg, HistTable)), 0);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kOrigin, HistTable)), static_cast<float>(modes::McOrigin::kNoMcParticle));
      return;
    }
    auto mcParticle = daughter.template fMcParticle_as<T1>();

    // same classification as for tracks: wrong collision first, then misidentification, then the origin
    if (mcParticle.fMcColId() != col.fMcColId()) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kOrigin, HistTable)), static_cast<float>(modes::McOrigin::kFromWrongCollision));
    } else if (mcParticle.pdgCode() != expectedPdgCode) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kOrigin, HistTable)), static_cast<float>(modes::McOrigin::kMissidentified));
    } else {
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kOrigin, HistTable)), mcParticle.origin());
    }
    mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kPdg, HistTable)), mcParticle.pdgCode());

    // the true kinematics of a daughter are the ones at its production, i.e. at the decay vertex, so these test the
    // reconstruction of the daughter kinematics from the decay tables
    mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTruePtVsPt, HistTable)), mcParticle.pt(), pt);
    mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueEtaVsEta, HistTable)), mcParticle.eta(), eta);
    mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTruePhiVsPhi, HistTable)), mcParticle.phi(), phi);

    if (mcParticle.has_fMcMother()) {
      auto mother = mcParticle.template fMcMother_as<T1>();
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kPdgMother, HistTable)), mother.pdgCode());
    } else {
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kPdgMother, HistTable)), 0);
    }
  }

  void add(std::string const& dir, DaughterHist hist, std::map<DaughterHist, std::vector<o2::framework::AxisSpec>> const& specs)
  {
    mHistogramRegistry->add(dir + getHistNameV2(hist, HistTable), getHistDesc(hist, HistTable), getHistType(hist, HistTable), {specs.at(hist)});
  }

  /// add a PID histogram, with the x-axis title matching the configured momentum type
  void addPid(std::string const& dir, DaughterHist hist, std::map<DaughterHist, std::vector<o2::framework::AxisSpec>> const& specs)
  {
    std::string desc = histmanager::replaceFirstAxisTitle(getHistDesc(hist, HistTable), modes::momentumTypeToAxisTitle(mMomentumType));
    mHistogramRegistry->add(dir + getHistNameV2(hist, HistTable), desc.c_str(), getHistType(hist, HistTable), {specs.at(hist)});
  }

  template <typename T>
  void fillQa(float pt, float eta, float phi, T const& daughter)
  {

    const float p = pt * std::cosh(eta); // momentum at the decay vertex

    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kIsTrack, HistTable)), daughter.has_track() ? 1.f : 0.f);
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kPTpc, HistTable)), daughter.tpcInnerParam());
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kItsCluster, HistTable)), static_cast<float>(daughter.itsNCls()));
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kItsClusterIb, HistTable)), static_cast<float>(daughter.itsNClsInnerBarrel()));
    // a layer has a hit if its cluster size (4 bits per layer) is non-zero
    for (int layer = 0; layer < NItsLayers; layer++) {
      if (((daughter.itsClusterSizes() >> static_cast<unsigned>(ItsClusterSizeBits * layer)) & ItsClusterSizeMask) != 0U) {
        mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kItsLayerHits, HistTable)), layer);
      }
    }
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kTpcCrossedRows, HistTable)), static_cast<float>(daughter.tpcNClsCrossedRows()));
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kTpcCluster, HistTable)), static_cast<float>(daughter.tpcNClsFound()));
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kTpcClusterOverCrossedRows, HistTable)), daughter.tpcNClsCrossedRows() > 0 ? static_cast<float>(daughter.tpcNClsFound()) / static_cast<float>(daughter.tpcNClsCrossedRows()) : 0.f);
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kTpcClusterShared, HistTable)), static_cast<float>(daughter.tpcNClsShared()));
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kTpcClusterFractionShared, HistTable)), daughter.tpcSharedOverFound());
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kItsChi2, HistTable)), daughter.itsChi2NCl());
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kTpcChi2, HistTable)), daughter.tpcChi2NCl());

    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kPtVsEta, HistTable)), pt, eta);
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kPtVsPhi, HistTable)), pt, phi);
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kPhiVsEta, HistTable)), phi, eta);
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kPtVsItsCluster, HistTable)), pt, static_cast<float>(daughter.itsNCls()));
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kPtVsTpcCluster, HistTable)), pt, static_cast<float>(daughter.tpcNClsFound()));
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kPtVsTpcCrossedRows, HistTable)), pt, static_cast<float>(daughter.tpcNClsCrossedRows()));
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kPVsPTpc, HistTable)), p, daughter.tpcInnerParam());

    float momentum = 0.f;
    if (mMomentumType == modes::MomentumType::kPt) {
      momentum = pt;
    } else if (mMomentumType == modes::MomentumType::kPAtPv) {
      momentum = p;
    } else if (mMomentumType == modes::MomentumType::kPTpc) {
      momentum = daughter.tpcInnerParam();
    } else {
      LOG(warn) << "Invalid momentum type for PID plots";
    }

    mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcSignal, HistTable)), momentum, daughter.tpcSignal());
    mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcPion, HistTable)), momentum, daughter.tpcNSigmaPi());
    mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcKaon, HistTable)), momentum, daughter.tpcNSigmaKa());
    mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcProton, HistTable)), momentum, daughter.tpcNSigmaPr());
  }

  static constexpr int NItsLayers = 7;
  static constexpr int ItsClusterSizeBits = 4; // ITS cluster size stored with 4 bits per layer
  static constexpr uint32_t ItsClusterSizeMask = 0xf;

  o2::framework::HistogramRegistry* mHistogramRegistry = nullptr;
  modes::MomentumType mMomentumType = modes::MomentumType::kPAtPv;
};
} // namespace o2::analysis::femto::daughterhistmanager
#endif // PWGCF_FEMTO_CORE_DAUGHTERHISTMANAGER_H_
