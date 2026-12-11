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

/// \file trackHistManager.h
/// \brief histogram manager for track histograms
/// \author Anton Riedel, TU München, anton.riedel@cern.ch

#ifndef PWGCF_FEMTO_CORE_TRACKHISTMANAGER_H_
#define PWGCF_FEMTO_CORE_TRACKHISTMANAGER_H_

#include "PWGCF/Femto/Core/femtoUtils.h"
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
#include <cstddef>
#include <cstdint>
#include <map>
#include <string>
#include <string_view>
#include <vector>

namespace o2::analysis::femto::trackhistmanager
{
// enum for track histograms
enum TrackHist {
  // kinemtics
  kPt,
  kEta,
  kPhi,
  kSign,
  kMass,
  // qa variables
  kPAtPv,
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
  kTrackType,
  // 2d qa
  kPtVsEta,
  kPtVsPhi,
  kPhiVsEta,
  kPtVsItsCluster,
  kPtVsTpcCluster,
  kPtVsTpcCrossedRows,
  kPtVsTpcClusterOverCrossedRows,
  kPtVsTpcClusterShared,
  kPtVsTpcClusterFractionShared,
  kPtVsItsChi2,
  kPtVsTpcChi2,
  kTpcClusterVsTpcCrossedRows,
  kTpcClusterVsTpcClusterShared,
  kPtVsDcaxy,
  kPtVsDcaz,
  kPtVsDca,
  kPVsPTpc,
  // its pid
  kItsSignal,
  kItsElectron,
  kItsPion,
  kItsKaon,
  kItsProton,
  kItsDeuteron,
  kItsTriton,
  kItsHelium,
  // tpc pid
  kTpcSignal,
  kTpcElectron,
  kTpcPion,
  kTpcKaon,
  kTpcProton,
  kTpcDeuteron,
  kTpcTriton,
  kTpcHelium,
  // tof pid
  kTofBeta,
  kTofMass,
  kTofElectron,
  kTofPion,
  kTofKaon,
  kTofProton,
  kTofDeuteron,
  kTofTriton,
  kTofHelium,
  // tpc+its pid
  kTpcitsElectron,
  kTpcitsPion,
  kTpcitsKaon,
  kTpcitsProton,
  kTpcitsDeuteron,
  kTpcitsTriton,
  kTpcitsHelium,
  // tpc+tof pid
  kTpctofElectron,
  kTpctofPion,
  kTpctofKaon,
  kTpctofProton,
  kTpctofDeuteron,
  kTpctofTriton,
  kTpctofHelium,
  // momentum vs tpc vs its pid (uncombined, orthogonal nSigma axes -- lets one cut on both at once)
  kTpcVsItsElectron,
  kTpcVsItsPion,
  kTpcVsItsKaon,
  kTpcVsItsProton,
  kTpcVsItsDeuteron,
  kTpcVsItsTriton,
  kTpcVsItsHelium,
  // momentum vs tpc vs tof pid (uncombined, orthogonal nSigma axes -- lets one cut on both at once)
  kTpcVsTofElectron,
  kTpcVsTofPion,
  kTpcVsTofKaon,
  kTpcVsTofProton,
  kTpcVsTofDeuteron,
  kTpcVsTofTriton,
  kTpcVsTofHelium,
  // purity (species picked at runtime via puritySlotMask, see hPuritySlotAssignment)
  kItsPurity,
  kTpcPurity,
  kTofPurity,
  kTpcitsPurity,
  kTpctofPurity,
  kFractionDca,
  // mc
  kOrigin,
  kPdg,
  kPdgMother,
  kPdgPartonicMother,
  kTruePtVsPt,
  kTrueEtaVsEta,
  kTruePhiVsPhi,
  // histograms for fraction estimation of tracks
  kNoMcParticle,
  kPrimary,
  kFromWrongCollision,
  kFromMaterial,
  kMissidentified,
  kSecondary1,
  kSecondary2,
  kSecondary3,
  kSecondaryOther,

  kTrackHistLast
};

constexpr std::size_t MaxSecondary = 3;

template <auto& Prefix>
struct ConfTrackBinning : o2::framework::ConfigurableGroup {
  std::string prefix = Prefix;
  o2::framework::ConfigurableAxis pt{"pt", {{600, 0, 6}}, "Pt"};
  o2::framework::ConfigurableAxis eta{"eta", {{300, -1.5, 1.5}}, "Eta"};
  o2::framework::ConfigurableAxis phi{"phi", {{720, 0, 1.f * o2::constants::math::TwoPI}}, "Phi"};
  o2::framework::ConfigurableAxis sign{"sign", {{3, -1.5, 1.5}}, "Sign"};
  o2::framework::ConfigurableAxis mass{"mass", {{200, 0.f, 2.f}}, "Mass (if enabled, plot TOF mass, otherwise PDG mass)"};
  o2::framework::ConfigurableAxis pdgCodes{"pdgCodes", {{8001, -4000.5, 4000.5}}, "MC ONLY: PDG codes of selected tracks"};
  o2::framework::ConfigurableAxis purityNSigma{"purityNSigma", {{3000, -15, 15}}, "nSigma decoded from the packed purity tables (species picked via puritySlotMask); signed, for the raw Its/Tpc/Tof values"};
  o2::framework::ConfigurableAxis purityNSigmaComb{"purityNSigmaComb", {{2000, 0, 20}}, "Combined nSigma (hypot of two raw values); always non-negative, for Tpc+Its/Tpc+Tof"};
  o2::framework::ConfigurableAxis fractionDcaXy{"fractionDcaXy", {{300, -0.3, 0.3}}, "DCA_xy (fraction estimation, needs FTrackDcas joined)"};
  o2::framework::ConfigurableAxis fractionDcaZ{"fractionDcaZ", {{300, -0.3, 0.3}}, "DCA_z (fraction estimation, needs FTrackDcas joined)"};
};

constexpr const char PrefixTrackBinning1[] = "TrackBinning1";
constexpr const char PrefixTrackBinning2[] = "TrackBinning2";
constexpr const char PrefixTrackBinning3[] = "TrackBinning3";
constexpr const char PrefixV01PosDauBinning[] = "V01PosDauBinning";
constexpr const char PrefixV01NegDauBinning[] = "V01NegDauBinning";
constexpr const char PrefixV02PosDauBinning[] = "V02PosDauBinning";
constexpr const char PrefixV02NegDauBinning[] = "V02NegDauBinning";
constexpr const char PrefixD01PosDauBinning[] = "D01PosDauBinning";
constexpr const char PrefixD01NegDauBinning[] = "D01NegDauBinning";
constexpr const char PrefixD02PosDauBinning[] = "D02PosDauBinning";
constexpr const char PrefixD02NegDauBinning[] = "D02NegDauBinning";
constexpr const char PrefixLc1ProtonDauBinning[] = "Lc1ProtonDauBinning";
constexpr const char PrefixLc1KaonDauBinning[] = "Lc1KaonDauBinning";
constexpr const char PrefixLc1PionDauBinning[] = "Lc1PionDauBinning";
constexpr const char PrefixCascadePosDauBinning[] = "CascadePosDauBinning";
constexpr const char PrefixCascadeNegDauBinning[] = "CascadeNegDauBinning";
constexpr const char PrefixCascadeBachelorBinning[] = "CascadeBachelorBinning";
constexpr const char PrefixSigma0PosDauBinning[] = "Sigma0PosDauBinning";
constexpr const char PrefixSigma0NegDauBinning[] = "Sigma0NegDauBinning";
constexpr const char PrefixKinkChaDauBinning[] = "KinkChaDauBinning";
constexpr const char PrefixResonancePosDauBinning[] = "ResonancePosDauBinning";
constexpr const char PrefixResonanceNegDauBinning[] = "ResonanceNegDauBinning";
constexpr const char PrefixPionPlusBinning[] = "PionPlusBinning";
constexpr const char PrefixPionMinusBinning[] = "PionMinusBinning";
constexpr const char PrefixKaonPlusBinning[] = "KaonPlusBinning";
constexpr const char PrefixKaonMinusBinning[] = "KaonMinusBinning";

using ConfTrackBinning1 = ConfTrackBinning<PrefixTrackBinning1>;
using ConfTrackBinning2 = ConfTrackBinning<PrefixTrackBinning2>;
using ConfTrackBinning3 = ConfTrackBinning<PrefixTrackBinning3>;
using ConfV01PosDauBinning = ConfTrackBinning<PrefixV01PosDauBinning>;
using ConfV01NegDauBinning = ConfTrackBinning<PrefixV01NegDauBinning>;
using ConfV02PosDauBinning = ConfTrackBinning<PrefixV02PosDauBinning>;
using ConfV02NegDauBinning = ConfTrackBinning<PrefixV02NegDauBinning>;
using ConfD01PosDauBinning = ConfTrackBinning<PrefixD01PosDauBinning>;
using ConfD01NegDauBinning = ConfTrackBinning<PrefixD01NegDauBinning>;
using ConfD02PosDauBinning = ConfTrackBinning<PrefixD02PosDauBinning>;
using ConfD02NegDauBinning = ConfTrackBinning<PrefixD02NegDauBinning>;
using ConfLc1ProtonDauBinning = ConfTrackBinning<PrefixLc1ProtonDauBinning>;
using ConfLc1KaonDauBinning = ConfTrackBinning<PrefixLc1KaonDauBinning>;
using ConfLc1PionDauBinning = ConfTrackBinning<PrefixLc1PionDauBinning>;
using ConfCascadePosDauBinning = ConfTrackBinning<PrefixCascadePosDauBinning>;
using ConfCascadeNegDauBinning = ConfTrackBinning<PrefixCascadeNegDauBinning>;
using ConfCascadeBachelorBinning = ConfTrackBinning<PrefixCascadeBachelorBinning>;
using ConfSigma0PosDauBinning = ConfTrackBinning<PrefixSigma0PosDauBinning>;
using ConfSigma0NegDauBinning = ConfTrackBinning<PrefixSigma0NegDauBinning>;
// for dN/deta tracks
constexpr const char PrefixDndetaTrackGlobalBinning[] = "DndetaTrackGlobalBinning";
constexpr const char PrefixDndetaTrackItsOnlyBinning[] = "DndetaTrackItsOnlyBinning";
using ConfDndetaTrackGlobalBinning = ConfTrackBinning<PrefixDndetaTrackGlobalBinning>;
using ConfDndetaTrackItsOnlyBinning = ConfTrackBinning<PrefixDndetaTrackItsOnlyBinning>;
using ConfKinkChaDauBinning = ConfTrackBinning<PrefixKinkChaDauBinning>;
// for resonance daughters
using ConfResonancePosDauBinning = ConfTrackBinning<PrefixResonancePosDauBinning>;
using ConfResonanceNegDauBinning = ConfTrackBinning<PrefixResonanceNegDauBinning>;
using ConfPionPlusBinning = ConfTrackBinning<PrefixPionPlusBinning>;
using ConfPionMinusBinning = ConfTrackBinning<PrefixPionMinusBinning>;
using ConfKaonPlusBinning = ConfTrackBinning<PrefixKaonPlusBinning>;
using ConfKaonMinusBinning = ConfTrackBinning<PrefixKaonMinusBinning>;

template <auto& Prefix>
struct ConfTrackQaBinning : o2::framework::ConfigurableGroup {
  std::string prefix = Prefix;
  o2::framework::Configurable<int> momentumType{"momentumType", static_cast<int>(modes::MomentumType::kPAtPv), "Momentum on x-axis (0->Pt, 1->P at PV, 2->P at TPC inner wall)"};
  o2::framework::Configurable<bool> plot2d{"plot2d", true, "Generate various 2D QA plots"};
  o2::framework::Configurable<bool> plotElectronPid{"plotElectronPid", false, "Generate plots for Electron PID"};
  o2::framework::Configurable<bool> plotPionPid{"plotPionPid", false, "Generate plots for Pion PID"};
  o2::framework::Configurable<bool> plotKaonPid{"plotKaonPid", false, "Generate plots for Kaon PID"};
  o2::framework::Configurable<bool> plotProtonPid{"plotProtonPid", true, "Generate plots for Proton PID"};
  o2::framework::Configurable<bool> plotDeuteronPid{"plotDeuteronPid", false, "Generate plots for Deuteron PID"};
  o2::framework::Configurable<bool> plotTritonPid{"plotTritonPid", false, "Generate plots for Triton PID"};
  o2::framework::Configurable<bool> plotHeliumPid{"plotHeliumPid", false, "Generate plots for Helium PID"};
  o2::framework::Configurable<bool> plotOrigins{"plotOrigins", true, "MC ONLY: Plot pt vs DCAxy vs DCAz for different particle origins"};
  o2::framework::Configurable<std::vector<int>> pdgCodesForMothersOfSecondary{"pdgCodesForMothersOfSecondary", {3122}, "MC ONLY: PDG codes of mothers of secondaries (Max 3 will be considered)"};
  o2::framework::ConfigurableAxis itsCluster{"itsCluster", {{8, -0.5, 7.5}}, "ITS cluster"};
  o2::framework::ConfigurableAxis itsClusterIb{"itsClusterIb", {{4, -0.5, 3.5}}, "ITS cluster in inner barrel"};
  o2::framework::ConfigurableAxis tpcCrossedRows{"tpcCrossedRows", {{161, -0.5, 160.5}}, "TPC cluster"};
  o2::framework::ConfigurableAxis tpcCluster{"tpcCluster", {{161, -0.5, 160.5}}, "TPC cluster"};
  o2::framework::ConfigurableAxis tpcClusterOverCrossedRows{"tpcClusterOverCrossedRows", {{75, 0, 1.5}}, "TPC cluster over TPC crossed rows"};
  o2::framework::ConfigurableAxis tpcClusterShared{"tpcClusterShared", {{161, -0.5, 160.5}}, "TPC cluster shared"};
  o2::framework::ConfigurableAxis tpcClusterFractionShared{"tpcClusterFractionShared", {{60, 0, 1.2}}, "TPC cluster fraction shared"};
  o2::framework::ConfigurableAxis itsChi2{"itsChi2", {{100, 0, 50}}, "ITS chi2 / cluster"};
  o2::framework::ConfigurableAxis tpcChi2{"tpcChi2", {{100, 0, 10}}, "TPC chi2 / cluster"};
  o2::framework::ConfigurableAxis dcaXy{"dcaXy", {{300, -0.3, 0.3}}, "DCA_xy"};
  o2::framework::ConfigurableAxis dcaZ{"dcaZ", {{300, -0.3, 0.3}}, "DCA_Z"};
  o2::framework::ConfigurableAxis dca{"dca", {{300, 0, 0.3}}, "DCA"};
  o2::framework::ConfigurableAxis p{"p", {{300, 0, 6}}, "Momentum axis. Used for all PID histograms and momentum correlation histogram"};
  o2::framework::ConfigurableAxis itsSignal{"itsSignal", {{150, 0, 15}}, "ITS Signal"};
  o2::framework::ConfigurableAxis itsElectron{"itsElectron", {{300, -3, 3}}, "ITS PID for electron"};
  o2::framework::ConfigurableAxis itsPion{"itsPion", {{300, -3, 3}}, "ITS PID for pion"};
  o2::framework::ConfigurableAxis itsKaon{"itsKaon", {{300, -3, 3}}, "ITS PID for kaon"};
  o2::framework::ConfigurableAxis itsProton{"itsProton", {{300, -3, 3}}, "ITS PID for proton"};
  o2::framework::ConfigurableAxis itsDeuteron{"itsDeuteron", {{300, -3, 3}}, "ITS PID for deuteron"};
  o2::framework::ConfigurableAxis itsTriton{"itsTriton", {{300, -3, 3}}, "ITS PID for triton"};
  o2::framework::ConfigurableAxis itsHelium{"itsHelium", {{300, -3, 3}}, "ITS PID for helium"};
  o2::framework::ConfigurableAxis tpcSignal{"tpcSignal", {{150, 0, 150}}, "TPC Signal"};
  o2::framework::ConfigurableAxis tpcElectron{"tpcElectron", {{300, -3, 3}}, "TPC PID for electron"};
  o2::framework::ConfigurableAxis tpcPion{"tpcPion", {{300, -3, 3}}, "TPC PID for pion"};
  o2::framework::ConfigurableAxis tpcKaon{"tpcKaon", {{300, -3, 3}}, "TPC PID for kaon"};
  o2::framework::ConfigurableAxis tpcProton{"tpcProton", {{300, -3, 3}}, "TPC PID for proton"};
  o2::framework::ConfigurableAxis tpcDeuteron{"tpcDeuteron", {{300, -3, 3}}, "TPC PID for deuteron"};
  o2::framework::ConfigurableAxis tpcTriton{"tpcTriton", {{300, -3, 3}}, "TPC PID for triton"};
  o2::framework::ConfigurableAxis tpcHelium{"tpcHelium", {{300, -3, 3}}, "TPC PID for helium"};
  o2::framework::ConfigurableAxis tofBeta{"tofBeta", {{150, 0, 1.5}}, "TOF Signal"};
  o2::framework::ConfigurableAxis tofMass{"tofMass", {{150, 0, 1.5}}, "TOF Mass"};
  o2::framework::ConfigurableAxis tofElectron{"tofElectron", {{300, -3, 3}}, "TOF PID for electron"};
  o2::framework::ConfigurableAxis tofPion{"tofPion", {{300, -3, 3}}, "TOF PID for pion"};
  o2::framework::ConfigurableAxis tofKaon{"tofKaon", {{300, -3, 3}}, "TOF PID for kaon"};
  o2::framework::ConfigurableAxis tofProton{"tofProton", {{300, -3, 3}}, "TOF PID for proton"};
  o2::framework::ConfigurableAxis tofDeuteron{"tofDeuteron", {{300, -3, 3}}, "TOF PID for deuteron"};
  o2::framework::ConfigurableAxis tofTriton{"tofTriton", {{300, -3, 3}}, "TOF PID for triton"};
  o2::framework::ConfigurableAxis tofHelium{"tofHelium", {{300, -3, 3}}, "TOF PID for helium"};
  o2::framework::ConfigurableAxis tpcitsElectron{"tpcitsElectron", {{300, 0, 3}}, "tpcits PID for electron"};
  o2::framework::ConfigurableAxis tpcitsPion{"tpcitsPion", {{300, 0, 3}}, "TPCITS PID for pion"};
  o2::framework::ConfigurableAxis tpcitsKaon{"tpcitsKaon", {{300, 0, 3}}, "TPCITS PID for kaon"};
  o2::framework::ConfigurableAxis tpcitsProton{"tpcitsProton", {{300, 0, 3}}, "TPCITS PID for proton"};
  o2::framework::ConfigurableAxis tpcitsDeuteron{"tpcitsDeuteron", {{300, 0, 3}}, "TPCITS PID for deuteron"};
  o2::framework::ConfigurableAxis tpcitsTriton{"tpcitsTriton", {{300, 0, 3}}, "TPCITS PID for triton"};
  o2::framework::ConfigurableAxis tpcitsHelium{"tpcitsHelium", {{300, 0, 3}}, "TPCITS PID for helium"};
  o2::framework::ConfigurableAxis tpctofElectron{"tpctofElectron", {{300, 0, 3}}, "TPCTOF PID for electron"};
  o2::framework::ConfigurableAxis tpctofPion{"tpctofPion", {{300, 0, 3}}, "TPCTOF PID for pion"};
  o2::framework::ConfigurableAxis tpctofKaon{"tpctofKaon", {{300, 0, 3}}, "TPCTOF PID for kaon"};
  o2::framework::ConfigurableAxis tpctofProton{"tpctofProton", {{300, 0, 3}}, "TPCTOF PID for proton"};
  o2::framework::ConfigurableAxis tpctofDeuteron{"tpctofDeuteron", {{300, 0, 3}}, "TPCTOF PID for deuteron"};
  o2::framework::ConfigurableAxis tpctofTriton{"tpctofTriton", {{300, 0, 3}}, "TPCTOF PID for triton"};
  o2::framework::ConfigurableAxis tpctofHelium{"tpctofHelium", {{300, 0, 3}}, "TPCTOF PID for helium"};
};

constexpr const char PrefixTrackQaBinning1[] = "TrackQaBinning1";
constexpr const char PrefixTrackQaBinning2[] = "TrackQaBinning2";
constexpr const char PrefixResonancePosDauQaBinning[] = "ResonancePosDauQaBinning";
constexpr const char PrefixResonanceNegDauQaBinning[] = "ResonanceNegDauQaBinning";
constexpr const char PrefixV01PosDauQaBinning[] = "V01PosDauQaBinning";
constexpr const char PrefixV01NegDauQaBinning[] = "V01NegDauQaBinning";
constexpr const char PrefixV02PosDauQaBinning[] = "V02PosDauQaBinning";
constexpr const char PrefixV02NegDauQaBinning[] = "V02NegDauQaBinning";
constexpr const char PrefixD01PosDauQaBinning[] = "D01PosDauQaBinning";
constexpr const char PrefixD01NegDauQaBinning[] = "D01NegDauQaBinning";
constexpr const char PrefixLc1ProtonDauQaBinning[] = "Lc1ProtonDauQaBinning";
constexpr const char PrefixLc1KaonDauQaBinning[] = "Lc1KaonDauQaBinning";
constexpr const char PrefixLc1PionDauQaBinning[] = "Lc1PionDauQaBinning";
constexpr const char PrefixCascadePosDauQaBinning[] = "CascadePosDauQaBinning";
constexpr const char PrefixCascadeNegDauQaBinning[] = "CascadeNegDauQaBinning";
constexpr const char PrefixCascadeBachelorQaBinning[] = "CascadeBachelorQaBinning";
constexpr const char PrefixKinkChaDauQaBinning[] = "KinkChaDauQaBinning";

using ConfTrackQaBinning1 = ConfTrackQaBinning<PrefixTrackQaBinning1>;
using ConfTrackQaBinning2 = ConfTrackQaBinning<PrefixTrackQaBinning2>;
// for dN/deta tracks
constexpr const char PrefixDndetaTrackGlobalQaBinning[] = "DndetaTrackGlobalQaBinning";
constexpr const char PrefixDndetaTrackItsOnlyQaBinning[] = "DndetaTrackItsOnlyQaBinning";
using ConfDndetaTrackGlobalQaBinning = ConfTrackQaBinning<PrefixDndetaTrackGlobalQaBinning>;
using ConfDndetaTrackItsOnlyQaBinning = ConfTrackQaBinning<PrefixDndetaTrackItsOnlyQaBinning>;
using ConfResonancePosDauQaBinning = ConfTrackQaBinning<PrefixResonancePosDauQaBinning>;
using ConfResonanceNegDauQaBinning = ConfTrackQaBinning<PrefixResonanceNegDauQaBinning>;
using ConfV01PosDauQaBinning = ConfTrackQaBinning<PrefixV01PosDauQaBinning>;
using ConfV01NegDauQaBinning = ConfTrackQaBinning<PrefixV01NegDauQaBinning>;
using ConfV02PosDauQaBinning = ConfTrackQaBinning<PrefixV02PosDauQaBinning>;
using ConfV02NegDauQaBinning = ConfTrackQaBinning<PrefixV02NegDauQaBinning>;
using ConfD01PosDauQaBinning = ConfTrackQaBinning<PrefixD01PosDauQaBinning>;
using ConfD01NegDauQaBinning = ConfTrackQaBinning<PrefixD01NegDauQaBinning>;
using ConfLc1ProtonDauQaBinning = ConfTrackQaBinning<PrefixLc1ProtonDauQaBinning>;
using ConfLc1KaonDauQaBinning = ConfTrackQaBinning<PrefixLc1KaonDauQaBinning>;
using ConfLc1PionDauQaBinning = ConfTrackQaBinning<PrefixLc1PionDauQaBinning>;
using ConfCascadePosDauQaBinning = ConfTrackQaBinning<PrefixCascadePosDauQaBinning>;
using ConfCascadeNegDauQaBinning = ConfTrackQaBinning<PrefixCascadeNegDauQaBinning>;
using ConfCascadeBachelorQaBinning = ConfTrackQaBinning<PrefixCascadeBachelorQaBinning>;
using ConfKinkChaDauQaBinning = ConfTrackQaBinning<PrefixKinkChaDauQaBinning>;

// must be in sync with enum TrackVariables
// the enum gives the correct index in the array
constexpr std::array<histmanager::HistInfo<TrackHist>, kTrackHistLast>
  HistTable = {
    {
      {kPt, o2::framework::HistType::kTH1F, "hPt", "Transverse Momentum; p_{T} (GeV/#it{c}); Entries"},
      {kEta, o2::framework::HistType::kTH1F, "hEta", "Pseudorapidity; #eta; Entries"},
      {kPhi, o2::framework::HistType::kTH1F, "hPhi", "Azimuthal angle; #varphi; Entries"},
      {kSign, o2::framework::HistType::kTH1F, "hSign", "Sign of charge; Sign; Entries"},
      {kMass, o2::framework::HistType::kTH1F, "hMass", "Mass; m (GeV/#it{c}^{2}); Entries"},
      {kPAtPv, o2::framework::HistType::kTH1F, "hPAtPv", "Momentum at Primary vertex; p_{vertex}; Entries"},
      {kPTpc, o2::framework::HistType::kTH1F, "hPTpc", "Momentum at inner wall of TPC; p_{TPC}; Entries"},
      {kItsCluster, o2::framework::HistType::kTH1F, "hItsCluster", "ITS cluster; ITS cluster; Entries"},
      {kItsClusterIb, o2::framework::HistType::kTH1F, "hItsClusterIb", "ITS cluster in inner barrel; ITS IB cluster; Entries"},
      {kItsLayerHits, o2::framework::HistType::kTH1F, "hItsLayerHits", "ITS hits per layer; ITS layer; Entries"},
      {kTpcCrossedRows, o2::framework::HistType::kTH1F, "hTpcCrossedRows", "TPC crossed rows; TPC crossed rows; Entries"},
      {kTpcCluster, o2::framework::HistType::kTH1F, "hTpcCluster", "TPC cluster found; TPC cluster found; Entries"},
      {kTpcClusterOverCrossedRows, o2::framework::HistType::kTH1F, "hTpcClusterOverCrossedRows", "TPC cluster found over TPC crossed rows; TPC cluster found / TPC crossed rows; Entries"},
      {kTpcClusterShared, o2::framework::HistType::kTH1F, "hTpcClusterShared", "TPC cluster shared; TPC cluster shared; Entries"},
      {kTpcClusterFractionShared, o2::framework::HistType::kTH1F, "hTpcClusterFractionShared", "TPC cluster fraction shared; TPC cluster shared / TPC cluster found; Entries"},
      {kItsChi2, o2::framework::HistType::kTH1F, "hItsChi2", "ITS #chi^{2} / cluster; #chi^{2}_{ITS} / N_{cls}; Entries"},
      {kTpcChi2, o2::framework::HistType::kTH1F, "hTpcChi2", "TPC #chi^{2} / cluster; #chi^{2}_{TPC} / N_{cls}; Entries"},
      {kTrackType, o2::framework::HistType::kTH1F, "hTrackType", "Type the track row was stored as; Track type; Entries"},
      {kPtVsEta, o2::framework::HistType::kTH2F, "hPtVsEta", "p_{T} vs #eta; p_{T} (GeV/#it{c}) ; #eta"},
      {kPtVsPhi, o2::framework::HistType::kTH2F, "hPtVsPhi", "p_{T} vs #varphi; p_{T} (GeV/#it{c}) ; #varphi"},
      {kPhiVsEta, o2::framework::HistType::kTH2F, "hPhiVsEta", "#varphi vs #eta; #varphi ; #eta"},
      {kPtVsItsCluster, o2::framework::HistType::kTH2F, "hPtVsItsCluster", "p_{T} vs ITS cluster; p_{T} (GeV/#it{c}) ; ITS cluster"},
      {kPtVsTpcCluster, o2::framework::HistType::kTH2F, "hPtVsTpcCluster", "p_{T} vs TPC cluster found; p_{T} (GeV/#it{c}) ; TPC cluster found"},
      {kPtVsTpcCrossedRows, o2::framework::HistType::kTH2F, "hPtVsTpcCrossedRows", "p_{T} vs TPC crossed rows; p_{T} (GeV/#it{c}) ; TPC crossed rows"},
      {kPtVsTpcClusterOverCrossedRows, o2::framework::HistType::kTH2F, "hPtVsTpcClusterOverCrossedRows", "p_{T} vs TPC cluster found over crossed rows; p_{T} (GeV/#it{c}) ; TPC cluster found / TPC crossed rows"},
      {kPtVsTpcClusterShared, o2::framework::HistType::kTH2F, "hPtVsTpcClusterShared", "p_{T} vs TPC cluster shared; p_{T} (GeV/#it{c}) ; TPC cluster shared"},
      {kPtVsTpcClusterFractionShared, o2::framework::HistType::kTH2F, "hPtVsTpcClusterSharedFraction", "p_{T} vs TPC cluster shared over TPC cluster found; p_{T} (GeV/#it{c}) ; TPC cluster shared / TPC cluster found"},
      {kPtVsItsChi2, o2::framework::HistType::kTH2F, "hPtVsItsChi2", "p_{T} vs ITS #chi^{2} / cluster; p_{T} (GeV/#it{c}) ; #chi^{2}_{ITS} / N_{cls}"},
      {kPtVsTpcChi2, o2::framework::HistType::kTH2F, "hPtVsTpcChi2", "p_{T} vs TPC #chi^{2} / cluster; p_{T} (GeV/#it{c}) ; #chi^{2}_{TPC} / N_{cls}"},
      {kTpcClusterVsTpcCrossedRows, o2::framework::HistType::kTH2F, "hTpcClusterVsTpcCrossedRows", "TPC cluster found vs TPC crossed rows; TPC cluster found; TPC crossed rows"},
      {kTpcClusterVsTpcClusterShared, o2::framework::HistType::kTH2F, "hTpcClusterVsTpcClusterShared", "TPC cluster found vs TPC cluster shared; TPC cluster found; TPC cluster shared"},
      {kPtVsDcaxy, o2::framework::HistType::kTH2F, "hPtVsDcaxy", "p_{T} vs DCA_{XY}; p_{T} (GeV/#it{c}); DCA_{XY} (cm)"},
      {kPtVsDcaz, o2::framework::HistType::kTH2F, "hPtVsDcaz", "p_{T} vs DCA_{Z}; p_{T} (GeV/#it{c}); DCA_{Z} (cm)"},
      {kPtVsDca, o2::framework::HistType::kTH2F, "hPtVsDca", "p_{T} vs DCA; p_{T} (GeV/#it{c}); DCA (cm)"},
      {kPVsPTpc, o2::framework::HistType::kTH2F, "hPVsPTpc", "Correlation p_{global} and p_{TPC}; p_{global} (GeV/#it{c}); p_{tpc} (GeV/#it{c})"},
      {kItsSignal, o2::framework::HistType::kTH2F, "hItsSignal", "ITS Signal; p (GeV/#it{c}) ; <ITS Cluster Size> x <cos #lambda>"},
      {kItsElectron, o2::framework::HistType::kTH2F, "hItsPidElectron", "ITS PID Electron; p (GeV/#it{c}) ; n#sigma_{ITS,el}"},
      {kItsPion, o2::framework::HistType::kTH2F, "hItsPidPion", "ITS PID Pion; p (GeV/#it{c}) ; n#sigma_{ITS,pi}"},
      {kItsKaon, o2::framework::HistType::kTH2F, "hItsPidKaon", "ITS PID Kaon; p (GeV/#it{c}) ; n#sigma_{ITS,ka}"},
      {kItsProton, o2::framework::HistType::kTH2F, "hItsPidProton", "ITS PID Proton; p (GeV/#it{c}) ; n#sigma_{ITS,pr}"},
      {kItsDeuteron, o2::framework::HistType::kTH2F, "hItsPidDeuteron", "ITS PID Deuteron; p (GeV/#it{c}) ; n#sigma_{ITS,de}"},
      {kItsTriton, o2::framework::HistType::kTH2F, "hItsPidTriton", "ITS PID Triton; p (GeV/#it{c}) ; n#sigma_{ITS,tr}"},
      {kItsHelium, o2::framework::HistType::kTH2F, "hItsPidHelium", "ITS PID Helium; p (GeV/#it{c}) ; n#sigma_{ITS,he}"},
      {kTpcSignal, o2::framework::HistType::kTH2F, "hTpcSignal", "TPC Signal; p (GeV/#it{c}) ; TPC Signal"},
      {kTpcElectron, o2::framework::HistType::kTH2F, "hTpcPidElectron", "TPC PID Electron; p (GeV/#it{c}) ; n#sigma_{TPC,el}"},
      {kTpcPion, o2::framework::HistType::kTH2F, "hTpcPidPion", "TPC PID Pion; p (GeV/#it{c}) ; n#sigma_{TPC,pi}"},
      {kTpcKaon, o2::framework::HistType::kTH2F, "hTpcPidKaon", "TPC PID Kaon; p (GeV/#it{c}) ; n#sigma_{TPC,ka}"},
      {kTpcProton, o2::framework::HistType::kTH2F, "hTpcPidProton", "TPC PID Proton; p (GeV/#it{c}) ; n#sigma_{TPC,pr}"},
      {kTpcDeuteron, o2::framework::HistType::kTH2F, "hTpcPidDeuteron", "TPC PID Deuteron; p (GeV/#it{c}) ; n#sigma_{TPC,de}"},
      {kTpcTriton, o2::framework::HistType::kTH2F, "hTpcPidTriton", "TPC PID Triton; p (GeV/#it{c}) ; n#sigma_{TPC,tr}"},
      {kTpcHelium, o2::framework::HistType::kTH2F, "hTpcPidHelium", "TPC PID Helium; p (GeV/#it{c}) ; n#sigma_{TPC,he}"},
      {kTofBeta, o2::framework::HistType::kTH2F, "hTofBeta", "TOF #beta; p (GeV/#it{c}) ; TOF #beta"},
      {kTofMass, o2::framework::HistType::kTH2F, "hTofMass", "TOF mass; p (GeV/#it{c}) ; m_{TOF} (GeV/#it{c}^{2})"},
      {kTofElectron, o2::framework::HistType::kTH2F, "hTofPidElectron", "TOF PID Electron; p (GeV/#it{c}) ; n#sigma_{TOF,el}"},
      {kTofPion, o2::framework::HistType::kTH2F, "hTofPidPion", "TOF PID Pion; p (GeV/#it{c}) ; n#sigma_{TOF,pi}"},
      {kTofKaon, o2::framework::HistType::kTH2F, "hTofPidKaon", "TOF PID Kaon; p (GeV/#it{c}) ; n#sigma_{TOF,ka}"},
      {kTofProton, o2::framework::HistType::kTH2F, "hTofPidProton", "TOF PID Proton; p (GeV/#it{c}) ; n#sigma_{TOF,pr}"},
      {kTofDeuteron, o2::framework::HistType::kTH2F, "hTofPidDeuteron", "TOF PID Deuteron; p (GeV/#it{c}) ; n#sigma_{TOF,de}"},
      {kTofTriton, o2::framework::HistType::kTH2F, "hTofPidTriton", "TOF PID Triton; p (GeV/#it{c}) ; n#sigma_{TOF,tr}"},
      {kTofHelium, o2::framework::HistType::kTH2F, "hTofPidHelium", "TOF PID Helium; p (GeV/#it{c}) ; n#sigma_{TOF,he}"},
      {kTpcitsElectron, o2::framework::HistType::kTH2F, "hTpcitsPidElectron", "TPC+ITS PID Electron; p (GeV/#it{c}) ; #sqrt{n#sigma_{TPC,el}^{2}+n#sigma_{its,el}^{2}}"},
      {kTpcitsPion, o2::framework::HistType::kTH2F, "hTpcitsPidPion", "TPC+ITS PID Pion; p (GeV/#it{c}) ; #sqrt{n#sigma_{TPC,pi}^{2}+n#sigma_{its,pi}^{2}}"},
      {kTpcitsKaon, o2::framework::HistType::kTH2F, "hTpcitsPidKaon", "TPC+ITS PID Kaon; p (GeV/#it{c}) ; #sqrt{n#sigma_{TPC,ka}^{2}+n#sigma_{its,ka}^{2}}"},
      {kTpcitsProton, o2::framework::HistType::kTH2F, "hTpcitsPidProton", "TPC+ITS PID Proton; p (GeV/#it{c}) ; #sqrt{n#sigma_{TPC,pr}^{2}+n#sigma_{its,pr}^{2}}"},
      {kTpcitsDeuteron, o2::framework::HistType::kTH2F, "hTpcitsPidDeuteron", "TPC+ITS PID Deuteron; p (GeV/#it{c}) ; #sqrt{n#sigma_{TPC,de}^{2}+n#sigma_{its,de}^{2}}"},
      {kTpcitsTriton, o2::framework::HistType::kTH2F, "hTpcitsPidTriton", "TPC+ITS PID Triton; p (GeV/#it{c}) ; #sqrt{n#sigma_{TPC,tr}^{2}+n#sigma_{its,tr}^{2}}"},
      {kTpcitsHelium, o2::framework::HistType::kTH2F, "hTpcitsPidHelium", "TPC+ITS PID Helium; p (GeV/#it{c}) ; #sqrt{n#sigma_{TPC,he}^{2}+n#sigma_{its,he}^{2}}"},
      {kTpctofElectron, o2::framework::HistType::kTH2F, "hTpctofPidElectron", "TPC+TOF PID Electron; p (GeV/#it{c}) ; #sqrt{n#sigma_{TPC,el}^{2}+n#sigma_{TOF,el}^{2}}"},
      {kTpctofPion, o2::framework::HistType::kTH2F, "hTpctofPidPion", "TPC+TOF PID Pion; p (GeV/#it{c}) ; #sqrt{n#sigma_{TPC,pi}^{2}+n#sigma_{TOF,pi}^{2}}"},
      {kTpctofKaon, o2::framework::HistType::kTH2F, "hTpctofPidKaon", "TPC+TOF PID Kaon; p (GeV/#it{c}) ; #sqrt{n#sigma_{TPC,ka}^{2}+n#sigma_{TOF,ka}^{2}}"},
      {kTpctofProton, o2::framework::HistType::kTH2F, "hTpctofPidProton", "TPC+TOF PID Proton; p (GeV/#it{c}) ; #sqrt{n#sigma_{TPC,pr}^{2}+n#sigma_{TOF,pr}^{2}}"},
      {kTpctofDeuteron, o2::framework::HistType::kTH2F, "hTpctofPidDeuteron", "TPC+TOF PID Deuteron; p (GeV/#it{c}) ; #sqrt{n#sigma_{TPC,de}^{2}+n#sigma_{TOF,de}^{2}}"},
      {kTpctofTriton, o2::framework::HistType::kTH2F, "hTpctofPidTriton", "TPC+TOF PID Triton; p (GeV/#it{c}) ; #sqrt{n#sigma_{TPC,tr}^{2}+n#sigma_{TOF,tr}^{2}}"},
      {kTpctofHelium, o2::framework::HistType::kTH2F, "hTpctofPidHelium", "TPC+TOF PID Helium; p (GeV/#it{c}) ; #sqrt{n#sigma_{TPC,he}^{2}+n#sigma_{TOF,he}^{2}}"},
      {kTpcVsItsElectron, o2::framework::HistType::kCompactTHnSparseF, "hTpcVsItsPidElectron", "TPC vs ITS PID Electron; p (GeV/#it{c}) ; n#sigma_{TPC,el} ; n#sigma_{ITS,el};"},
      {kTpcVsItsPion, o2::framework::HistType::kCompactTHnSparseF, "hTpcVsItsPidPion", "TPC vs ITS PID Pion; p (GeV/#it{c}) ; n#sigma_{TPC,pi} ; n#sigma_{ITS,pi};"},
      {kTpcVsItsKaon, o2::framework::HistType::kCompactTHnSparseF, "hTpcVsItsPidKaon", "TPC vs ITS PID Kaon; p (GeV/#it{c}) ; n#sigma_{TPC,ka} ; n#sigma_{ITS,ka};"},
      {kTpcVsItsProton, o2::framework::HistType::kCompactTHnSparseF, "hTpcVsItsPidProton", "TPC vs ITS PID Proton; p (GeV/#it{c}) ; n#sigma_{TPC,pr} ; n#sigma_{ITS,pr};"},
      {kTpcVsItsDeuteron, o2::framework::HistType::kCompactTHnSparseF, "hTpcVsItsPidDeuteron", "TPC vs ITS PID Deuteron; p (GeV/#it{c}) ; n#sigma_{TPC,de} ; n#sigma_{ITS,de};"},
      {kTpcVsItsTriton, o2::framework::HistType::kCompactTHnSparseF, "hTpcVsItsPidTriton", "TPC vs ITS PID Triton; p (GeV/#it{c}) ; n#sigma_{TPC,tr} ; n#sigma_{ITS,tr};"},
      {kTpcVsItsHelium, o2::framework::HistType::kCompactTHnSparseF, "hTpcVsItsPidHelium", "TPC vs ITS PID Helium; p (GeV/#it{c}) ; n#sigma_{TPC,he} ; n#sigma_{ITS,he};"},
      {kTpcVsTofElectron, o2::framework::HistType::kCompactTHnSparseF, "hTpcVsTofPidElectron", "TPC vs TOF PID Electron; p (GeV/#it{c}) ; n#sigma_{TPC,el} ; n#sigma_{TOF,el};"},
      {kTpcVsTofPion, o2::framework::HistType::kCompactTHnSparseF, "hTpcVsTofPidPion", "TPC vs TOF PID Pion; p (GeV/#it{c}) ; n#sigma_{TPC,pi} ; n#sigma_{TOF,pi};"},
      {kTpcVsTofKaon, o2::framework::HistType::kCompactTHnSparseF, "hTpcVsTofPidKaon", "TPC vs TOF PID Kaon; p (GeV/#it{c}) ; n#sigma_{TPC,ka} ; n#sigma_{TOF,ka};"},
      {kTpcVsTofProton, o2::framework::HistType::kCompactTHnSparseF, "hTpcVsTofPidProton", "TPC vs TOF PID Proton; p (GeV/#it{c}) ; n#sigma_{TPC,pr} ; n#sigma_{TOF,pr};"},
      {kTpcVsTofDeuteron, o2::framework::HistType::kCompactTHnSparseF, "hTpcVsTofPidDeuteron", "TPC vs TOF PID Deuteron; p (GeV/#it{c}) ; n#sigma_{TPC,de} ; n#sigma_{TOF,de};"},
      {kTpcVsTofTriton, o2::framework::HistType::kCompactTHnSparseF, "hTpcVsTofPidTriton", "TPC vs TOF PID Triton; p (GeV/#it{c}) ; n#sigma_{TPC,tr} ; n#sigma_{TOF,tr};"},
      {kTpcVsTofHelium, o2::framework::HistType::kCompactTHnSparseF, "hTpcVsTofPidHelium", "TPC vs TOF PID Helium; p (GeV/#it{c}) ; n#sigma_{TPC,he} ; n#sigma_{TOF,he};"},
      {kItsPurity, o2::framework::HistType::kTH2F, "hItsPurity", "ITS purity nSigma (species picked via puritySlotMask); p_{T} (GeV/#it{c}) ; n#sigma_{ITS}"},
      {kTpcPurity, o2::framework::HistType::kTH2F, "hTpcPurity", "TPC purity nSigma (species picked via puritySlotMask); p_{T} (GeV/#it{c}) ; n#sigma_{TPC}"},
      {kTofPurity, o2::framework::HistType::kTH2F, "hTofPurity", "TOF purity nSigma (species picked via puritySlotMask); p_{T} (GeV/#it{c}) ; n#sigma_{TOF}"},
      {kTpcitsPurity, o2::framework::HistType::kTH2F, "hTpcitsPurity", "TPC+ITS combined purity nSigma (species picked via puritySlotMask); p_{T} (GeV/#it{c}) ; #sqrt{n#sigma_{TPC}^{2}+n#sigma_{ITS}^{2}}"},
      {kTpctofPurity, o2::framework::HistType::kTH2F, "hTpctofPurity", "TPC+TOF combined purity nSigma (species picked via puritySlotMask); p_{T} (GeV/#it{c}) ; #sqrt{n#sigma_{TPC}^{2}+n#sigma_{TOF}^{2}}"},
      {kFractionDca, o2::framework::HistType::kCompactTHnSparseF, "hFractionDca", "DCA for fraction extraction; p_{T} (GeV/#it{c}) ; DCA_{xy} (cm) ; DCA_{z} (cm);"},
      {kOrigin, o2::framework::HistType::kTH1F, "hOrigin", "Status Codes (=Origin); Status Code; Entries"},
      {kPdg, o2::framework::HistType::kTH1F, "hPdg", "PDG Codes of selected tracks; PDG Code; Entries"},
      {kPdgMother, o2::framework::HistType::kTH1F, "hPdgMother", "PDG Codes of mother of selected tracks; PDG Code; Entries"},
      {kPdgPartonicMother, o2::framework::HistType::kTH1F, "hPdgPartonicMother", "PDG Codes of partonic mother selected tracks; PDG Code; Entries"},
      {kTruePtVsPt, o2::framework::HistType::kTH2F, "hTruePtVsPt", "True transverse momentum vs transverse momentum; p_{T,True} (GeV/#it{c}); p_{T} (GeV/#it{c})"},
      {kTrueEtaVsEta, o2::framework::HistType::kTH2F, "hTrueEtaVsEta", "True pseudorapdity vs pseudorapdity; #eta_{True}; #eta"},
      {kTruePhiVsPhi, o2::framework::HistType::kTH2F, "hTruePhiVsPhi", "True azimuthal angle vs azimuthal angle; #varphi_{True}; #varphi"},
      {kNoMcParticle, o2::framework::HistType::kCompactTHnSparseF, "hNoMcParticle", "Wrongly reconstructed particles; p_{T} (GeV/#it{c}); DCA_{xy} (cm); DCA_{z} (cm);"},
      {kPrimary, o2::framework::HistType::kCompactTHnSparseF, "hPrimary", "Primary particles; p_{T} (GeV/#it{c}); DCA_{xy} (cm); DCA_{z} (cm);"},
      {kFromWrongCollision, o2::framework::HistType::kCompactTHnSparseF, "hFromWrongCollision", "Particles associated to wrong collision; p_{T} (GeV/#it{c}); DCA_{xy} (cm); DCA_{z} (cm);"},
      {kFromMaterial, o2::framework::HistType::kCompactTHnSparseF, "hFromMaterial", "Particles from material; p_{T} (GeV/#it{c}); DCA_{xy} (cm); DCA_{z} (cm);"},
      {kMissidentified, o2::framework::HistType::kCompactTHnSparseF, "hMissidentified", "Missidentified particles (fake/wrong PDG code); p_{T} (GeV/#it{c}); DCA_{xy} (cm); DCA_{z} (cm);"},
      {kSecondary1, o2::framework::HistType::kCompactTHnSparseF, "hFromSecondary1", "Particles from secondary decay; p_{T} (GeV/#it{c}); DCA_{xy} (cm); DCA_{z} (cm);"},
      {kSecondary2, o2::framework::HistType::kCompactTHnSparseF, "hFromSecondary2", "Particles from secondary decay; p_{T} (GeV/#it{c}); DCA_{xy} (cm); DCA_{z} (cm);"},
      {kSecondary3, o2::framework::HistType::kCompactTHnSparseF, "hFromSecondary3", "Particles from secondary decay; p_{T} (GeV/#it{c}); DCA_{xy} (cm); DCA_{z} (cm);"},
      {kSecondaryOther, o2::framework::HistType::kCompactTHnSparseF, "hFromSecondaryOther", "Particles from every other secondary decay; p_{T} (GeV/#it{c}); DCA_{xy} (cm); DCA_{z} (cm);"},
    }};

// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define TRACK_HIST_ANALYSIS_MAP(conf)                      \
  {kPt, {(conf).pt}},                                      \
    {kEta, {(conf).eta}},                                  \
    {kPhi, {(conf).phi}},                                  \
    {kSign, {(conf).sign}},                                \
    {kMass, {(conf).mass}},                                \
    {kItsPurity, {(conf).pt, (conf).purityNSigma}},        \
    {kTpcPurity, {(conf).pt, (conf).purityNSigma}},        \
    {kTofPurity, {(conf).pt, (conf).purityNSigma}},        \
    {kTpcitsPurity, {(conf).pt, (conf).purityNSigmaComb}}, \
    {kTpctofPurity, {(conf).pt, (conf).purityNSigmaComb}}, \
    {kFractionDca, {(conf).pt, (conf).fractionDcaXy, (conf).fractionDcaZ}},

// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define TRACK_HIST_QA_MAP(confAnalysis, confQa)                                                \
  {kPAtPv, {(confQa).p}},                                                                      \
    {kPTpc, {(confQa).p}},                                                                     \
    {kItsCluster, {(confQa).itsCluster}},                                                      \
    {kItsClusterIb, {(confQa).itsClusterIb}},                                                  \
    {kItsLayerHits, {{7, -0.5, 6.5}}},                                                         \
    {kPtVsEta, {(confAnalysis).pt, (confAnalysis).eta}},                                       \
    {kPtVsPhi, {(confAnalysis).pt, (confAnalysis).phi}},                                       \
    {kPhiVsEta, {(confAnalysis).phi, (confAnalysis).eta}},                                     \
    {kPtVsItsCluster, {(confAnalysis).pt, (confQa).itsCluster}},                               \
    {kPtVsTpcCluster, {(confAnalysis).pt, (confQa).tpcCluster}},                               \
    {kPtVsTpcCrossedRows, {(confAnalysis).pt, (confQa).tpcCrossedRows}},                       \
    {kPtVsTpcClusterOverCrossedRows, {(confAnalysis).pt, (confQa).tpcClusterOverCrossedRows}}, \
    {kPtVsTpcClusterShared, {(confAnalysis).pt, (confQa).tpcClusterShared}},                   \
    {kPtVsTpcClusterFractionShared, {(confAnalysis).pt, (confQa).tpcClusterFractionShared}},   \
    {kPtVsItsChi2, {(confAnalysis).pt, (confQa).itsChi2}},                                     \
    {kPtVsTpcChi2, {(confAnalysis).pt, (confQa).tpcChi2}},                                     \
    {kTpcClusterVsTpcCrossedRows, {(confQa).tpcCluster, (confQa).tpcCrossedRows}},             \
    {kTpcClusterVsTpcClusterShared, {(confQa).tpcCluster, (confQa).tpcClusterShared}},         \
    {kTpcCrossedRows, {(confQa).tpcCrossedRows}},                                              \
    {kTpcCluster, {(confQa).tpcCluster}},                                                      \
    {kTpcClusterOverCrossedRows, {(confQa).tpcClusterOverCrossedRows}},                        \
    {kTpcClusterShared, {(confQa).tpcClusterShared}},                                          \
    {kTpcClusterFractionShared, {(confQa).tpcClusterFractionShared}},                          \
    {kItsChi2, {(confQa).itsChi2}},                                                            \
    {kTpcChi2, {(confQa).tpcChi2}},                                                            \
    {kPtVsDcaxy, {(confAnalysis).pt, (confQa).dcaXy}},                                         \
    {kPtVsDcaz, {(confAnalysis).pt, (confQa).dcaZ}},                                           \
    {kPtVsDca, {(confAnalysis).pt, (confQa).dca}},                                             \
    {kPVsPTpc, {(confQa).p, (confQa).p}},                                                      \
    {kItsSignal, {(confQa).p, (confQa).itsSignal}},                                            \
    {kItsElectron, {(confQa).p, (confQa).itsElectron}},                                        \
    {kItsPion, {(confQa).p, (confQa).itsPion}},                                                \
    {kItsKaon, {(confQa).p, (confQa).itsKaon}},                                                \
    {kItsProton, {(confQa).p, (confQa).itsProton}},                                            \
    {kItsDeuteron, {(confQa).p, (confQa).itsDeuteron}},                                        \
    {kItsTriton, {(confQa).p, (confQa).itsTriton}},                                            \
    {kItsHelium, {(confQa).p, (confQa).itsHelium}},                                            \
    {kTpcSignal, {(confQa).p, (confQa).tpcSignal}},                                            \
    {kTpcElectron, {(confQa).p, (confQa).tpcElectron}},                                        \
    {kTpcPion, {(confQa).p, (confQa).tpcPion}},                                                \
    {kTpcKaon, {(confQa).p, (confQa).tpcKaon}},                                                \
    {kTpcProton, {(confQa).p, (confQa).tpcProton}},                                            \
    {kTpcDeuteron, {(confQa).p, (confQa).tpcDeuteron}},                                        \
    {kTpcTriton, {(confQa).p, (confQa).tpcTriton}},                                            \
    {kTpcHelium, {(confQa).p, (confQa).tpcHelium}},                                            \
    {kTofBeta, {(confQa).p, (confQa).tofBeta}},                                                \
    {kTofMass, {(confQa).p, (confQa).tofMass}},                                                \
    {kTofElectron, {(confQa).p, (confQa).tofElectron}},                                        \
    {kTofPion, {(confQa).p, (confQa).tofPion}},                                                \
    {kTofKaon, {(confQa).p, (confQa).tofKaon}},                                                \
    {kTofProton, {(confQa).p, (confQa).tofProton}},                                            \
    {kTofDeuteron, {(confQa).p, (confQa).tofDeuteron}},                                        \
    {kTofTriton, {(confQa).p, (confQa).tofTriton}},                                            \
    {kTofHelium, {(confQa).p, (confQa).tofHelium}},                                            \
    {kTpcitsElectron, {(confQa).p, (confQa).tpcitsElectron}},                                  \
    {kTpcitsPion, {(confQa).p, (confQa).tpcitsPion}},                                          \
    {kTpcitsKaon, {(confQa).p, (confQa).tpcitsKaon}},                                          \
    {kTpcitsProton, {(confQa).p, (confQa).tpcitsProton}},                                      \
    {kTpcitsDeuteron, {(confQa).p, (confQa).tpcitsDeuteron}},                                  \
    {kTpcitsTriton, {(confQa).p, (confQa).tpcitsTriton}},                                      \
    {kTpcitsHelium, {(confQa).p, (confQa).tpcitsHelium}},                                      \
    {kTpctofElectron, {(confQa).p, (confQa).tpctofElectron}},                                  \
    {kTpctofPion, {(confQa).p, (confQa).tpctofPion}},                                          \
    {kTpctofKaon, {(confQa).p, (confQa).tpctofKaon}},                                          \
    {kTpctofProton, {(confQa).p, (confQa).tpctofProton}},                                      \
    {kTpctofDeuteron, {(confQa).p, (confQa).tpctofDeuteron}},                                  \
    {kTpctofTriton, {(confQa).p, (confQa).tpctofTriton}},                                      \
    {kTpctofHelium, {(confQa).p, (confQa).tpctofHelium}},                                      \
    {kTpcVsItsElectron, {(confQa).p, (confQa).tpcElectron, (confQa).itsElectron}},             \
    {kTpcVsItsPion, {(confQa).p, (confQa).tpcPion, (confQa).itsPion}},                         \
    {kTpcVsItsKaon, {(confQa).p, (confQa).tpcKaon, (confQa).itsKaon}},                         \
    {kTpcVsItsProton, {(confQa).p, (confQa).tpcProton, (confQa).itsProton}},                   \
    {kTpcVsItsDeuteron, {(confQa).p, (confQa).tpcDeuteron, (confQa).itsDeuteron}},             \
    {kTpcVsItsTriton, {(confQa).p, (confQa).tpcTriton, (confQa).itsTriton}},                   \
    {kTpcVsItsHelium, {(confQa).p, (confQa).tpcHelium, (confQa).itsHelium}},                   \
    {kTpcVsTofElectron, {(confQa).p, (confQa).tpcElectron, (confQa).tofElectron}},             \
    {kTpcVsTofPion, {(confQa).p, (confQa).tpcPion, (confQa).tofPion}},                         \
    {kTpcVsTofKaon, {(confQa).p, (confQa).tpcKaon, (confQa).tofKaon}},                         \
    {kTpcVsTofProton, {(confQa).p, (confQa).tpcProton, (confQa).tofProton}},                   \
    {kTpcVsTofDeuteron, {(confQa).p, (confQa).tpcDeuteron, (confQa).tofDeuteron}},             \
    {kTpcVsTofTriton, {(confQa).p, (confQa).tpcTriton, (confQa).tofTriton}},                   \
    {kTpcVsTofHelium, {(confQa).p, (confQa).tpcHelium, (confQa).tofHelium}},

// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define TRACK_HIST_MC_MAP(conf)                \
  {kTruePtVsPt, {(conf).pt, (conf).pt}},       \
    {kTrueEtaVsEta, {(conf).eta, (conf).eta}}, \
    {kTruePhiVsPhi, {(conf).phi, (conf).phi}}, \
    {kPdg, {(conf).pdgCodes}},                 \
    {kPdgMother, {(conf).pdgCodes}},           \
    {kPdgPartonicMother, {(conf).pdgCodes}},

// per-origin truth-split variants of the FitVars fraction-estimation DCA histogram; binned on
// fractionDcaXy/fractionDcaZ (not the QA-only dcaXy/dcaZ) so they are available wherever FitVars
// is, including the pair task where no QA binning config exists
// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define TRACK_HIST_FITVARS_MC_MAP(conf)                                            \
  {kNoMcParticle, {(conf).pt, (conf).fractionDcaXy, (conf).fractionDcaZ}},         \
    {kPrimary, {(conf).pt, (conf).fractionDcaXy, (conf).fractionDcaZ}},            \
    {kFromWrongCollision, {(conf).pt, (conf).fractionDcaXy, (conf).fractionDcaZ}}, \
    {kFromMaterial, {(conf).pt, (conf).fractionDcaXy, (conf).fractionDcaZ}},       \
    {kMissidentified, {(conf).pt, (conf).fractionDcaXy, (conf).fractionDcaZ}},     \
    {kSecondary1, {(conf).pt, (conf).fractionDcaXy, (conf).fractionDcaZ}},         \
    {kSecondary2, {(conf).pt, (conf).fractionDcaXy, (conf).fractionDcaZ}},         \
    {kSecondary3, {(conf).pt, (conf).fractionDcaXy, (conf).fractionDcaZ}},         \
    {kSecondaryOther, {(conf).pt, (conf).fractionDcaXy, (conf).fractionDcaZ}},

template <typename T>
auto makeTrackHistSpecMap(const T& confBinningAnalysis)
{
  return std::map<TrackHist, std::vector<o2::framework::AxisSpec>>{
    TRACK_HIST_ANALYSIS_MAP(confBinningAnalysis)};
}

template <typename T>
auto makeTrackMcHistSpecMap(T const& confBinningAnalysis)
{
  return std::map<TrackHist, std::vector<o2::framework::AxisSpec>>{
    TRACK_HIST_ANALYSIS_MAP(confBinningAnalysis)
      TRACK_HIST_MC_MAP(confBinningAnalysis)
        TRACK_HIST_FITVARS_MC_MAP(confBinningAnalysis)};
};

template <typename T1, typename T2>
auto makeTrackQaHistSpecMap(T1 const& confBinningAnalysis, T2 const& confBinningQa)
{
  return std::map<TrackHist, std::vector<o2::framework::AxisSpec>>{
    TRACK_HIST_ANALYSIS_MAP(confBinningAnalysis)
      TRACK_HIST_QA_MAP(confBinningAnalysis, confBinningQa)};
}

template <typename T1, typename T2>
auto makeTrackMcQaHistSpecMap(T1 const& confBinningAnalysis, T2 const& confBinningQa)
{
  return std::map<TrackHist, std::vector<o2::framework::AxisSpec>>{
    TRACK_HIST_ANALYSIS_MAP(confBinningAnalysis)
      TRACK_HIST_QA_MAP(confBinningAnalysis, confBinningQa)
        TRACK_HIST_MC_MAP(confBinningAnalysis)
          TRACK_HIST_FITVARS_MC_MAP(confBinningAnalysis)};
};

#undef TRACK_HIST_ANALYSIS_MAP
#undef TRACK_HIST_QA_MAP
#undef TRACK_HIST_MC_MAP
#undef TRACK_HIST_FITVARS_MC_MAP

constexpr char PrefixTrackQa[] = "TrackQA/";
// same-event / mixed-event siblings: single-particle histograms for a given track slot, split by
// whether the particle came from a same-event or mixed-event pair
constexpr char PrefixTrack1Se[] = "Track1/SE/";
constexpr char PrefixTrack2Se[] = "Track2/SE/";
constexpr char PrefixTrack3Se[] = "Track3/SE/";
constexpr char PrefixTrack1Me[] = "Track1/ME/";
constexpr char PrefixTrack2Me[] = "Track2/ME/";
constexpr char PrefixTrack3Me[] = "Track3/ME/";
// for dN/deta tracks
constexpr char PrefixDndetaTrackGlobal[] = "DndetaTrackGlobal/";
constexpr char PrefixDndetaTrackItsOnly[] = "DndetaTrackItsOnly/";

// daughter-track prefixes below: Se/Me siblings for pair-builder single-particle histograms
// (split by whether the daughter came from a same-event or mixed-event candidate), plus the
// original, unsplit Qa variants used by standalone QA tasks (left untouched).
constexpr char PrefixResonancePosDaughterSe[] = "ResonancePosDau/SE/";
constexpr char PrefixResonanceNegDaughterSe[] = "ResonanceNegDau/SE/";
constexpr char PrefixResonancePosDaughterMe[] = "ResonancePosDau/ME/";
constexpr char PrefixResonanceNegDaughterMe[] = "ResonanceNegDau/ME/";
constexpr char PrefixResonancePosDaughterQa[] = "ResonancePosDauQa/";
constexpr char PrefixResonanceNegDaughterQa[] = "ResonanceNegDauQa/";

constexpr char PrefixD01PosDaughterSe[] = "D01PosDau/SE/";
constexpr char PrefixD01NegDaughterSe[] = "D01NegDau/SE/";
constexpr char PrefixD02PosDaughterSe[] = "D02PosDau/SE/";
constexpr char PrefixD02NegDaughterSe[] = "D02NegDau/SE/";
constexpr char PrefixD01PosDaughterMe[] = "D01PosDau/ME/";
constexpr char PrefixD01NegDaughterMe[] = "D01NegDau/ME/";
constexpr char PrefixD02PosDaughterMe[] = "D02PosDau/ME/";
constexpr char PrefixD02NegDaughterMe[] = "D02NegDau/ME/";
constexpr char PrefixD01PosDaughterQa[] = "D01PosDauQa/";
constexpr char PrefixD01NegDaughterQa[] = "D01NegDauQa/";

constexpr char PrefixLc1ProtonDaughterSe[] = "Lc1ProtonDau/SE/";
constexpr char PrefixLc1KaonDaughterSe[] = "Lc1KaonDau/SE/";
constexpr char PrefixLc1PionDaughterSe[] = "Lc1PionDau/SE/";
constexpr char PrefixLc1ProtonDaughterMe[] = "Lc1ProtonDau/ME/";
constexpr char PrefixLc1KaonDaughterMe[] = "Lc1KaonDau/ME/";
constexpr char PrefixLc1PionDaughterMe[] = "Lc1PionDau/ME/";
constexpr char PrefixLc1ProtonDaughterQa[] = "Lc1ProtonDauQa/";
constexpr char PrefixLc1KaonDaughterQa[] = "Lc1KaonDauQa/";
constexpr char PrefixLc1PionDaughterQa[] = "Lc1PionDauQa/";

constexpr char PrefixV01PosDaughterSe[] = "V01PosDau/SE/";
constexpr char PrefixV01NegDaughterSe[] = "V01NegDau/SE/";
constexpr char PrefixV02PosDaughterSe[] = "V02PosDau/SE/";
constexpr char PrefixV02NegDaughterSe[] = "V02NegDau/SE/";
constexpr char PrefixV01PosDaughterMe[] = "V01PosDau/ME/";
constexpr char PrefixV01NegDaughterMe[] = "V01NegDau/ME/";
constexpr char PrefixV02PosDaughterMe[] = "V02PosDau/ME/";
constexpr char PrefixV02NegDaughterMe[] = "V02NegDau/ME/";
constexpr char PrefixV0PosDaughterQa[] = "V0PosDauQa/";
constexpr char PrefixV0NegDaughterQa[] = "V0NegDauQa/";

constexpr char PrefixCascadePosDaughterSe[] = "CascadePosDau/SE/";
constexpr char PrefixCascadeNegDaughterSe[] = "CascadeNegDau/SE/";
constexpr char PrefixCascadeBachelorSe[] = "CascadeBachelor/SE/";
constexpr char PrefixCascadePosDaughterMe[] = "CascadePosDau/ME/";
constexpr char PrefixCascadeNegDaughterMe[] = "CascadeNegDau/ME/";
constexpr char PrefixCascadeBachelorMe[] = "CascadeBachelor/ME/";
constexpr char PrefixCascadePosDaughterQa[] = "CascadePosDauQa/";
constexpr char PrefixCascadeNegDaughterQa[] = "CascadeNegDauQa/";
constexpr char PrefixCascadeBachelorQa[] = "CascadeBachelorQa/";

constexpr char PrefixSigma0PosDaughterSe[] = "Sigma0PosDau/SE/";
constexpr char PrefixSigma0NegDaughterSe[] = "Sigma0NegDau/SE/";
constexpr char PrefixSigma0PosDaughterMe[] = "Sigma0PosDau/ME/";
constexpr char PrefixSigma0NegDaughterMe[] = "Sigma0NegDau/ME/";
constexpr char PrefixSigma0PosDaughterQa[] = "Sigma0PosDauQa/";
constexpr char PrefixSigma0NegDaughterQa[] = "Sigma0NegDauQa/";

constexpr char PrefixKinkChaDaughterSe[] = "KinkChaDau/SE/";
constexpr char PrefixKinkChaDaughterMe[] = "KinkChaDau/ME/";
constexpr char PrefixKinkChaDaughterQa[] = "KinkChaDauQa/";

constexpr std::string_view AnalysisDir = "Analysis/";
constexpr std::string_view QaDir = "QA/";
constexpr std::string_view PidDir = "PID/";
constexpr std::string_view McDir = "MC/";
constexpr std::string_view FitVarsDir = "FitVars/";

template <auto& prefix>
class TrackHistManager
{
 public:
  TrackHistManager() = default;
  ~TrackHistManager() = default;

  // init for analysis, qa, mc and fitvars -- from a selection config object (track-track pairs,
  // triplets, standalone QA task's own species). puritySlotMask lives on ConfTrackSelection
  // itself (it picks which species slot in the packed purity tables this selection corresponds
  // to), so it travels along with the selection object instead of needing its own parameter at
  // every layer between the task and here.
  template <modes::Mode mode, typename T>
  void init(o2::framework::HistogramRegistry* registry,
            std::map<TrackHist, std::vector<o2::framework::AxisSpec>> const& Specs,
            T const& ConfTrackSelection)
  {
    this->template initCommon<mode>(registry, Specs,
                                    std::abs(ConfTrackSelection.chargeAbs.value),
                                    std::abs(ConfTrackSelection.pdgCodeAbs.value) * ConfTrackSelection.chargeSign.value,
                                    ConfTrackSelection.puritySlotMask.value);
  }

  // same, from raw charge/pdg ints (V0/cascade/resonance daughter sub-managers, which have no
  // selection config object of their own -- the parent builder already applied the selection)
  template <modes::Mode mode>
  void init(o2::framework::HistogramRegistry* registry,
            std::map<TrackHist, std::vector<o2::framework::AxisSpec>> const& Specs,
            int ChargeAbs,
            int ChargeSign,
            int PdgCodeAbs)
  {
    this->template initCommon<mode>(registry, Specs, std::abs(ChargeAbs), std::abs(PdgCodeAbs) * ChargeSign, 1);
  }

  // same as above, but also configure the QA-only optional histograms (species PID toggles, plot2d, ...)
  template <modes::Mode mode, typename T1, typename T2>
  void init(o2::framework::HistogramRegistry* registry,
            std::map<TrackHist, std::vector<o2::framework::AxisSpec>> const& Specs,
            T1 const& ConfTrackSelection,
            T2 const& ConfBinningQa)
  {
    this->template enableOptionalHistograms<T2>(ConfBinningQa);
    this->template init<mode>(registry, Specs, ConfTrackSelection);
  }

  template <modes::Mode mode, typename T>
  void init(o2::framework::HistogramRegistry* registry,
            std::map<TrackHist, std::vector<o2::framework::AxisSpec>> const& Specs,
            int ChargeAbs,
            int ChargeSign,
            int PdgCodeAbs,
            T const& ConfBinningQa)
  {
    this->template enableOptionalHistograms<T>(ConfBinningQa);
    this->template init<mode>(registry, Specs, ChargeAbs, ChargeSign, PdgCodeAbs);
  }

  // a plain track is a leaf (no daughters to resolve), so unlike V0/Cascade/etc. it needs no
  // table argument at all; pairProcessHelpers.h/tripletProcessHelpers.h detect this at compile
  // time (via a requires-expression) and call accordingly
  template <modes::Mode mode, typename T1>
  void fill(T1 const& track)
  {
    if constexpr (isFlagSet(mode, modes::Mode::kReco)) {
      this->fillAnalysis(track);
    }
    if constexpr (isFlagSet(mode, modes::Mode::kQa)) {
      this->fillQa(track);
    }
    if constexpr (isFlagSet(mode, modes::Mode::kFitVars)) {
      this->template fillFitVars<mode>(track);
    }
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5>
  void fill(T1 const& track, T2 const& col, T3 const& mcParticles, T4 const& mcMothers, T5 const& mcPartonicMothers)
  {
    if constexpr (isFlagSet(mode, modes::Mode::kReco)) {
      this->fillAnalysis(track);
    }
    if constexpr (isFlagSet(mode, modes::Mode::kQa)) {
      this->fillQa(track);
    }
    if constexpr (isFlagSet(mode, modes::Mode::kMc)) {
      this->template fillMc<mode>(track, col, mcParticles, mcMothers, mcPartonicMothers);
    }
    if constexpr (isFlagSet(mode, modes::Mode::kFitVars)) {
      this->template fillFitVars<mode>(track);
    }
  }

 private:
  static constexpr int NItsLayers = 7;
  static constexpr int ItsClusterSizeBits = 4; // ITS cluster size stored with 4 bits per layer
  static constexpr uint32_t ItsClusterSizeMask = 0xf;

  // shared dispatch for all init() overloads above -- the only thing that differs between them
  // is how mAbsCharge/mPdgCode/mPuritySlotMask get computed
  template <modes::Mode mode>
  void initCommon(o2::framework::HistogramRegistry* registry,
                  std::map<TrackHist, std::vector<o2::framework::AxisSpec>> const& Specs,
                  int absCharge, int pdgCode, int puritySlotMask)
  {
    mHistogramRegistry = registry;
    mAbsCharge = absCharge;
    mPdgCode = pdgCode;
    mPuritySlotMask = puritySlotMask;
    if constexpr (isFlagSet(mode, modes::Mode::kReco)) {
      this->initAnalysis(Specs);
    }
    if constexpr (isFlagSet(mode, modes::Mode::kQa)) {
      this->initQa(Specs);
    }
    if constexpr (isFlagSet(mode, modes::Mode::kMc)) {
      this->initMc(Specs);
    }
    if constexpr (isFlagSet(mode, modes::Mode::kFitVars)) {
      this->template initFitVars<mode>(Specs);
    }
  }

  template <typename T>
  void enableOptionalHistograms(T const& ConfBinningQa)
  {
    mPlot2d = ConfBinningQa.plot2d.value;
    mPlotElectronPid = ConfBinningQa.plotElectronPid.value;
    mPlotPionPid = ConfBinningQa.plotPionPid.value;
    mPlotKaonPid = ConfBinningQa.plotKaonPid.value;
    mPlotProtonPid = ConfBinningQa.plotProtonPid.value;
    mPlotDeuteronPid = ConfBinningQa.plotDeuteronPid.value;
    mPlotTritonPid = ConfBinningQa.plotTritonPid.value;
    mPlotHeliumPid = ConfBinningQa.plotHeliumPid.value;
    mMomentumType = static_cast<modes::MomentumType>(ConfBinningQa.momentumType.value);

    mPlotOrigins = ConfBinningQa.plotOrigins.value;
    mPlotNSecondaries = ConfBinningQa.pdgCodesForMothersOfSecondary.value.size();

    for (std::size_t i = 0; i < MaxSecondary; i++) {
      if (i < ConfBinningQa.pdgCodesForMothersOfSecondary.value.size()) {
        mPdgCodesSecondaryMother.at(i) = std::abs(ConfBinningQa.pdgCodesForMothersOfSecondary.value.at(i));
      } else {
        mPdgCodesSecondaryMother.at(i) = 0;
      }
    }
  }

  void initAnalysis(std::map<TrackHist, std::vector<o2::framework::AxisSpec>> const& Specs)
  {
    std::string analysisDir = std::string(prefix) + std::string(AnalysisDir);
    mHistogramRegistry->add(analysisDir + getHistNameV2(kPt, HistTable), getHistDesc(kPt, HistTable), getHistType(kPt, HistTable), {Specs.at(kPt)});
    mHistogramRegistry->add(analysisDir + getHistNameV2(kEta, HistTable), getHistDesc(kEta, HistTable), getHistType(kEta, HistTable), {Specs.at(kEta)});
    mHistogramRegistry->add(analysisDir + getHistNameV2(kPhi, HistTable), getHistDesc(kPhi, HistTable), getHistType(kPhi, HistTable), {Specs.at(kPhi)});
    mHistogramRegistry->add(analysisDir + getHistNameV2(kSign, HistTable), getHistDesc(kSign, HistTable), getHistType(kSign, HistTable), {Specs.at(kSign)});
    mHistogramRegistry->add(analysisDir + getHistNameV2(kMass, HistTable), getHistDesc(kMass, HistTable), getHistType(kMass, HistTable), {Specs.at(kMass)});
  }

  // purity (packed nSigma tables) and fraction (DCA) -- only called when mode carries kFitVars,
  // which also implies the track type actually has the relevant tables joined.
  // Purity itself is skipped in QA mode: the QA task already has full per-species PID
  // (Its/Tpc/Tof/Tpcits/Tpctof/TpcVsIts/TpcVsTof in PID/), so the puritySlotMask-selected,
  // single-species Purity histograms would be pure redundancy there -- they only earn their
  // keep in the pair task, where there is no per-species breakdown to fall back on.
  template <modes::Mode mode>
  void initFitVars(std::map<TrackHist, std::vector<o2::framework::AxisSpec>> const& Specs)
  {
    std::string fitVarsDir = std::string(prefix) + std::string(FitVarsDir);
    if constexpr (!isFlagSet(mode, modes::Mode::kQa)) {
      mHistogramRegistry->add(fitVarsDir + getHistNameV2(kItsPurity, HistTable), getHistDesc(kItsPurity, HistTable), getHistType(kItsPurity, HistTable), {Specs.at(kItsPurity)});
      mHistogramRegistry->add(fitVarsDir + getHistNameV2(kTpcPurity, HistTable), getHistDesc(kTpcPurity, HistTable), getHistType(kTpcPurity, HistTable), {Specs.at(kTpcPurity)});
      mHistogramRegistry->add(fitVarsDir + getHistNameV2(kTofPurity, HistTable), getHistDesc(kTofPurity, HistTable), getHistType(kTofPurity, HistTable), {Specs.at(kTofPurity)});
      mHistogramRegistry->add(fitVarsDir + getHistNameV2(kTpcitsPurity, HistTable), getHistDesc(kTpcitsPurity, HistTable), getHistType(kTpcitsPurity, HistTable), {Specs.at(kTpcitsPurity)});
      mHistogramRegistry->add(fitVarsDir + getHistNameV2(kTpctofPurity, HistTable), getHistDesc(kTpctofPurity, HistTable), getHistType(kTpctofPurity, HistTable), {Specs.at(kTpctofPurity)});
    }
    mHistogramRegistry->add(fitVarsDir + getHistNameV2(kFractionDca, HistTable), getHistDesc(kFractionDca, HistTable), getHistType(kFractionDca, HistTable), {Specs.at(kFractionDca)});

    // per-origin truth-split fraction-DCA templates; need MC truth, so only booked when the mode
    // also carries kMc (available in the QA task and in the pair task's SE/ME, consistently, since
    // they use the same fractionDcaXy/fractionDcaZ binning as hFractionDca above)
    if constexpr (modes::isFlagSet(mode, modes::Mode::kMc)) {
      if (mPlotOrigins) {
        mHistogramRegistry->add(fitVarsDir + getHistNameV2(kNoMcParticle, HistTable), getHistDesc(kNoMcParticle, HistTable), getHistType(kNoMcParticle, HistTable), {Specs.at(kNoMcParticle)});
        mHistogramRegistry->add(fitVarsDir + getHistNameV2(kPrimary, HistTable), getHistDesc(kPrimary, HistTable), getHistType(kPrimary, HistTable), {Specs.at(kPrimary)});
        mHistogramRegistry->add(fitVarsDir + getHistNameV2(kFromWrongCollision, HistTable), getHistDesc(kFromWrongCollision, HistTable), getHistType(kFromWrongCollision, HistTable), {Specs.at(kFromWrongCollision)});
        mHistogramRegistry->add(fitVarsDir + getHistNameV2(kFromMaterial, HistTable), getHistDesc(kFromMaterial, HistTable), getHistType(kFromMaterial, HistTable), {Specs.at(kFromMaterial)});
        mHistogramRegistry->add(fitVarsDir + getHistNameV2(kMissidentified, HistTable), getHistDesc(kMissidentified, HistTable), getHistType(kMissidentified, HistTable), {Specs.at(kMissidentified)});

        if (mPlotNSecondaries >= histmanager::kSecondaryPlotLevel1) {
          mHistogramRegistry->add(fitVarsDir + getHistNameV2(kSecondary1, HistTable), getHistDesc(kSecondary1, HistTable), getHistType(kSecondary1, HistTable), {Specs.at(kSecondary1)});
        }
        if (mPlotNSecondaries >= histmanager::kSecondaryPlotLevel2) {
          mHistogramRegistry->add(fitVarsDir + getHistNameV2(kSecondary2, HistTable), getHistDesc(kSecondary2, HistTable), getHistType(kSecondary2, HistTable), {Specs.at(kSecondary2)});
        }
        if (mPlotNSecondaries >= histmanager::kSecondaryPlotLevel3) {
          mHistogramRegistry->add(fitVarsDir + getHistNameV2(kSecondary3, HistTable), getHistDesc(kSecondary3, HistTable), getHistType(kSecondary3, HistTable), {Specs.at(kSecondary3)});
        }
        mHistogramRegistry->add(fitVarsDir + getHistNameV2(kSecondaryOther, HistTable), getHistDesc(kSecondaryOther, HistTable), getHistType(kSecondaryOther, HistTable), {Specs.at(kSecondaryOther)});
      }
    }
  }

  void initQa(std::map<TrackHist, std::vector<o2::framework::AxisSpec>> const& Specs)
  {
    std::string qaDir = std::string(prefix) + std::string(QaDir);

    mHistogramRegistry->add(qaDir + getHistNameV2(kPAtPv, HistTable), getHistDesc(kPAtPv, HistTable), getHistType(kPAtPv, HistTable), {Specs.at(kPAtPv)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kPTpc, HistTable), getHistDesc(kPTpc, HistTable), getHistType(kPTpc, HistTable), {Specs.at(kPTpc)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kItsCluster, HistTable), getHistDesc(kItsCluster, HistTable), getHistType(kItsCluster, HistTable), {Specs.at(kItsCluster)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kItsClusterIb, HistTable), getHistDesc(kItsClusterIb, HistTable), getHistType(kItsClusterIb, HistTable), {Specs.at(kItsClusterIb)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kItsLayerHits, HistTable), getHistDesc(kItsLayerHits, HistTable), getHistType(kItsLayerHits, HistTable), {Specs.at(kItsLayerHits)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kTpcCrossedRows, HistTable), getHistDesc(kTpcCrossedRows, HistTable), getHistType(kTpcCrossedRows, HistTable), {Specs.at(kTpcCrossedRows)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kTpcCluster, HistTable), getHistDesc(kTpcCluster, HistTable), getHistType(kTpcCluster, HistTable), {Specs.at(kTpcCluster)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kTpcClusterOverCrossedRows, HistTable), getHistDesc(kTpcClusterOverCrossedRows, HistTable), getHistType(kTpcClusterOverCrossedRows, HistTable), {Specs.at(kTpcClusterOverCrossedRows)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kTpcClusterShared, HistTable), getHistDesc(kTpcClusterShared, HistTable), getHistType(kTpcClusterShared, HistTable), {Specs.at(kTpcClusterShared)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kTpcClusterFractionShared, HistTable), getHistDesc(kTpcClusterFractionShared, HistTable), getHistType(kTpcClusterFractionShared, HistTable), {Specs.at(kTpcClusterFractionShared)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kItsChi2, HistTable), getHistDesc(kItsChi2, HistTable), getHistType(kItsChi2, HistTable), {Specs.at(kItsChi2)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kTpcChi2, HistTable), getHistDesc(kTpcChi2, HistTable), getHistType(kTpcChi2, HistTable), {Specs.at(kTpcChi2)});

    // track type: shows e.g. whether rows were only stored as daughters of a candidate
    const int nTrackTypes = static_cast<int>(modes::Track::kTrackTypeLast);
    const o2::framework::AxisSpec axisTrackType = {nTrackTypes, -0.5, static_cast<double>(nTrackTypes) - 0.5};
    mHistogramRegistry->add(qaDir + getHistNameV2(kTrackType, HistTable), getHistDesc(kTrackType, HistTable), getHistType(kTrackType, HistTable), {axisTrackType});
    for (int i = 0; i < nTrackTypes; i++) {
      mHistogramRegistry->get<TH1>(HIST(prefix) + HIST(QaDir) + HIST(histmanager::getHistName(kTrackType, HistTable)))->GetXaxis()->SetBinLabel(1 + i, modes::trackTypeToString(static_cast<modes::Track>(i)));
    }

    // qa 2d
    if (mPlot2d) {
      mHistogramRegistry->add(qaDir + getHistNameV2(kPtVsEta, HistTable), getHistDesc(kPtVsEta, HistTable), getHistType(kPtVsEta, HistTable), {Specs.at(kPtVsEta)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kPtVsPhi, HistTable), getHistDesc(kPtVsPhi, HistTable), getHistType(kPtVsPhi, HistTable), {Specs.at(kPtVsPhi)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kPhiVsEta, HistTable), getHistDesc(kPhiVsEta, HistTable), getHistType(kPhiVsEta, HistTable), {Specs.at(kPhiVsEta)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kPtVsItsCluster, HistTable), getHistDesc(kPtVsItsCluster, HistTable), getHistType(kPtVsItsCluster, HistTable), {Specs.at(kPtVsItsCluster)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kPtVsTpcCluster, HistTable), getHistDesc(kPtVsTpcCluster, HistTable), getHistType(kPtVsTpcCluster, HistTable), {Specs.at(kPtVsTpcCluster)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kPtVsTpcCrossedRows, HistTable), getHistDesc(kPtVsTpcCrossedRows, HistTable), getHistType(kPtVsTpcCrossedRows, HistTable), {Specs.at(kPtVsTpcCrossedRows)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kPtVsTpcClusterOverCrossedRows, HistTable), getHistDesc(kPtVsTpcClusterOverCrossedRows, HistTable), getHistType(kPtVsTpcClusterOverCrossedRows, HistTable), {Specs.at(kPtVsTpcClusterOverCrossedRows)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kPtVsTpcClusterShared, HistTable), getHistDesc(kPtVsTpcClusterShared, HistTable), getHistType(kPtVsTpcClusterShared, HistTable), {Specs.at(kPtVsTpcClusterShared)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kPtVsTpcClusterFractionShared, HistTable), getHistDesc(kPtVsTpcClusterFractionShared, HistTable), getHistType(kPtVsTpcClusterFractionShared, HistTable), {Specs.at(kPtVsTpcClusterFractionShared)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kPtVsItsChi2, HistTable), getHistDesc(kPtVsItsChi2, HistTable), getHistType(kPtVsItsChi2, HistTable), {Specs.at(kPtVsItsChi2)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kPtVsTpcChi2, HistTable), getHistDesc(kPtVsTpcChi2, HistTable), getHistType(kPtVsTpcChi2, HistTable), {Specs.at(kPtVsTpcChi2)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kTpcClusterVsTpcCrossedRows, HistTable), getHistDesc(kTpcClusterVsTpcCrossedRows, HistTable), getHistType(kTpcClusterVsTpcCrossedRows, HistTable), {Specs.at(kTpcClusterVsTpcCrossedRows)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kTpcClusterVsTpcClusterShared, HistTable), getHistDesc(kTpcClusterVsTpcClusterShared, HistTable), getHistType(kTpcClusterVsTpcClusterShared, HistTable), {Specs.at(kTpcClusterVsTpcClusterShared)});
      // dca
      mHistogramRegistry->add(qaDir + getHistNameV2(kPtVsDcaxy, HistTable), getHistDesc(kPtVsDcaxy, HistTable), getHistType(kPtVsDcaxy, HistTable), {Specs.at(kPtVsDcaxy)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kPtVsDcaz, HistTable), getHistDesc(kPtVsDcaz, HistTable), getHistType(kPtVsDcaz, HistTable), {Specs.at(kPtVsDcaz)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kPtVsDca, HistTable), getHistDesc(kPtVsDca, HistTable), getHistType(kPtVsDca, HistTable), {Specs.at(kPtVsDca)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kPVsPTpc, HistTable), getHistDesc(kPVsPTpc, HistTable), getHistType(kPVsPTpc, HistTable), {Specs.at(kPVsPTpc)});
    }

    std::string pidDir = std::string(prefix) + std::string(PidDir);

    this->addPidHistogram(pidDir, kItsSignal, Specs);
    this->addPidHistogram(pidDir, kTpcSignal, Specs);
    this->addPidHistogram(pidDir, kTofBeta, Specs);
    this->addPidHistogram(pidDir, kTofMass, Specs);

    if (mPlotElectronPid) {
      this->addPidHistogram(pidDir, kItsElectron, Specs);
      this->addPidHistogram(pidDir, kTpcElectron, Specs);
      this->addPidHistogram(pidDir, kTofElectron, Specs);
      this->addPidHistogram(pidDir, kTpcitsElectron, Specs);
      this->addPidHistogram(pidDir, kTpctofElectron, Specs);
      this->addPidHistogram(pidDir, kTpcVsItsElectron, Specs);
      this->addPidHistogram(pidDir, kTpcVsTofElectron, Specs);
    }

    if (mPlotPionPid) {
      this->addPidHistogram(pidDir, kItsPion, Specs);
      this->addPidHistogram(pidDir, kTpcPion, Specs);
      this->addPidHistogram(pidDir, kTofPion, Specs);
      this->addPidHistogram(pidDir, kTpcitsPion, Specs);
      this->addPidHistogram(pidDir, kTpctofPion, Specs);
      this->addPidHistogram(pidDir, kTpcVsItsPion, Specs);
      this->addPidHistogram(pidDir, kTpcVsTofPion, Specs);
    }

    if (mPlotKaonPid) {
      this->addPidHistogram(pidDir, kItsKaon, Specs);
      this->addPidHistogram(pidDir, kTpcKaon, Specs);
      this->addPidHistogram(pidDir, kTofKaon, Specs);
      this->addPidHistogram(pidDir, kTpcitsKaon, Specs);
      this->addPidHistogram(pidDir, kTpctofKaon, Specs);
      this->addPidHistogram(pidDir, kTpcVsItsKaon, Specs);
      this->addPidHistogram(pidDir, kTpcVsTofKaon, Specs);
    }

    if (mPlotProtonPid) {
      this->addPidHistogram(pidDir, kItsProton, Specs);
      this->addPidHistogram(pidDir, kTpcProton, Specs);
      this->addPidHistogram(pidDir, kTofProton, Specs);
      this->addPidHistogram(pidDir, kTpcitsProton, Specs);
      this->addPidHistogram(pidDir, kTpctofProton, Specs);
      this->addPidHistogram(pidDir, kTpcVsItsProton, Specs);
      this->addPidHistogram(pidDir, kTpcVsTofProton, Specs);
    }

    if (mPlotDeuteronPid) {
      this->addPidHistogram(pidDir, kItsDeuteron, Specs);
      this->addPidHistogram(pidDir, kTpcDeuteron, Specs);
      this->addPidHistogram(pidDir, kTofDeuteron, Specs);
      this->addPidHistogram(pidDir, kTpcitsDeuteron, Specs);
      this->addPidHistogram(pidDir, kTpctofDeuteron, Specs);
      this->addPidHistogram(pidDir, kTpcVsItsDeuteron, Specs);
      this->addPidHistogram(pidDir, kTpcVsTofDeuteron, Specs);
    }

    if (mPlotTritonPid) {
      this->addPidHistogram(pidDir, kItsTriton, Specs);
      this->addPidHistogram(pidDir, kTpcTriton, Specs);
      this->addPidHistogram(pidDir, kTofTriton, Specs);
      this->addPidHistogram(pidDir, kTpcitsTriton, Specs);
      this->addPidHistogram(pidDir, kTpctofTriton, Specs);
      this->addPidHistogram(pidDir, kTpcVsItsTriton, Specs);
      this->addPidHistogram(pidDir, kTpcVsTofTriton, Specs);
    }

    if (mPlotHeliumPid) {
      this->addPidHistogram(pidDir, kItsHelium, Specs);
      this->addPidHistogram(pidDir, kTpcHelium, Specs);
      this->addPidHistogram(pidDir, kTofHelium, Specs);
      this->addPidHistogram(pidDir, kTpcitsHelium, Specs);
      this->addPidHistogram(pidDir, kTpctofHelium, Specs);
      this->addPidHistogram(pidDir, kTpcVsItsHelium, Specs);
      this->addPidHistogram(pidDir, kTpcVsTofHelium, Specs);
    }
  }

  /// add a PID histogram, replacing the x-axis title of the table description
  /// with the one matching the configured momentum type
  void addPidHistogram(std::string const& pidDir, TrackHist hist, std::map<TrackHist, std::vector<o2::framework::AxisSpec>> const& Specs)
  {
    std::string desc = histmanager::replaceFirstAxisTitle(getHistDesc(hist, HistTable), modes::momentumTypeToAxisTitle(mMomentumType));
    mHistogramRegistry->add(pidDir + getHistNameV2(hist, HistTable), desc.c_str(), getHistType(hist, HistTable), {Specs.at(hist)});
  }

  void initMc(std::map<TrackHist, std::vector<o2::framework::AxisSpec>> const& Specs)
  {
    std::string mcDir = std::string(prefix) + std::string(McDir);
    mHistogramRegistry->add(mcDir + getHistNameV2(kTruePtVsPt, HistTable), getHistDesc(kTruePtVsPt, HistTable), getHistType(kTruePtVsPt, HistTable), {Specs.at(kTruePtVsPt)});
    mHistogramRegistry->add(mcDir + getHistNameV2(kTrueEtaVsEta, HistTable), getHistDesc(kTrueEtaVsEta, HistTable), getHistType(kTrueEtaVsEta, HistTable), {Specs.at(kTrueEtaVsEta)});
    mHistogramRegistry->add(mcDir + getHistNameV2(kTruePhiVsPhi, HistTable), getHistDesc(kTruePhiVsPhi, HistTable), getHistType(kTruePhiVsPhi, HistTable), {Specs.at(kTruePhiVsPhi)});

    // mc origin can be configured here
    const o2::framework::AxisSpec axisOrigin = {static_cast<int>(modes::McOrigin::kMcOriginLast), -0.5, static_cast<double>(modes::McOrigin::kMcOriginLast) - 0.5};
    mHistogramRegistry->add(mcDir + getHistNameV2(kOrigin, HistTable), getHistDesc(kOrigin, HistTable), getHistType(kOrigin, HistTable), {axisOrigin});
    mHistogramRegistry->get<TH1>(HIST(prefix) + HIST(McDir) + HIST(histmanager::getHistName(kOrigin, HistTable)))->GetXaxis()->SetBinLabel(1 + static_cast<int>(modes::McOrigin::kNoMcParticle), modes::mcOriginToString(modes::McOrigin::kNoMcParticle));
    mHistogramRegistry->get<TH1>(HIST(prefix) + HIST(McDir) + HIST(histmanager::getHistName(kOrigin, HistTable)))->GetXaxis()->SetBinLabel(1 + static_cast<int>(modes::McOrigin::kFromWrongCollision), modes::mcOriginToString(modes::McOrigin::kFromWrongCollision));
    mHistogramRegistry->get<TH1>(HIST(prefix) + HIST(McDir) + HIST(histmanager::getHistName(kOrigin, HistTable)))->GetXaxis()->SetBinLabel(1 + static_cast<int>(modes::McOrigin::kPhysicalPrimary), modes::mcOriginToString(modes::McOrigin::kPhysicalPrimary));
    mHistogramRegistry->get<TH1>(HIST(prefix) + HIST(McDir) + HIST(histmanager::getHistName(kOrigin, HistTable)))->GetXaxis()->SetBinLabel(1 + static_cast<int>(modes::McOrigin::kFromSecondaryDecay), modes::mcOriginToString(modes::McOrigin::kFromSecondaryDecay));
    mHistogramRegistry->get<TH1>(HIST(prefix) + HIST(McDir) + HIST(histmanager::getHistName(kOrigin, HistTable)))->GetXaxis()->SetBinLabel(1 + static_cast<int>(modes::McOrigin::kFromMaterial), modes::mcOriginToString(modes::McOrigin::kFromMaterial));
    mHistogramRegistry->get<TH1>(HIST(prefix) + HIST(McDir) + HIST(histmanager::getHistName(kOrigin, HistTable)))->GetXaxis()->SetBinLabel(1 + static_cast<int>(modes::McOrigin::kMissidentified), modes::mcOriginToString(modes::McOrigin::kMissidentified));

    mHistogramRegistry->add(mcDir + getHistNameV2(kPdg, HistTable), getHistDesc(kPdg, HistTable), getHistType(kPdg, HistTable), {Specs.at(kPdg)});
    mHistogramRegistry->add(mcDir + getHistNameV2(kPdgMother, HistTable), getHistDesc(kPdgMother, HistTable), getHistType(kPdgMother, HistTable), {Specs.at(kPdgMother)});
    mHistogramRegistry->add(mcDir + getHistNameV2(kPdgPartonicMother, HistTable), getHistDesc(kPdgPartonicMother, HistTable), getHistType(kPdgPartonicMother, HistTable), {Specs.at(kPdgPartonicMother)});
  }

  template <typename T>
  void fillAnalysis(T const& track)
  {
    mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kPt, HistTable)), mAbsCharge * track.pt());
    mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kEta, HistTable)), track.eta());
    mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kPhi, HistTable)), track.phi());
    mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kSign, HistTable)), track.sign());
    if constexpr (utils::HasMass<T>) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kMass, HistTable)), track.mass());
    } else {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kMass, HistTable)), utils::getPdgMass(mPdgCode));
    }
  }

  // purity (packed nSigma tables) and fraction (DCA) -- fills whichever of the two is actually
  // joined on T, independently of the other; mPuritySlotMask picks the species slot (one bit set,
  // e.g. from cutculator reading hPuritySlotAssignment), everything is filled unconditionally
  // once that slot is decoded -- no momentum-regime selection, the analyst picks the right
  // combination/range downstream. Purity itself is skipped in QA mode, mirroring initFitVars.
  template <modes::Mode mode, typename T>
  void fillFitVars(T const& track)
  {
    if constexpr (!isFlagSet(mode, modes::Mode::kQa) && requires(T t) { t.itsNSigmaSlot0(); }) {
      float itsNSigma = 0.f;
      float tpcNSigma = 0.f;
      float tofNSigma = 0.f;
      switch (mPuritySlotMask) {
        case 1:
          itsNSigma = track.itsNSigmaSlot0();
          tpcNSigma = track.tpcNSigmaSlot0();
          tofNSigma = track.tofNSigmaSlot0();
          break;
        case 2:
          itsNSigma = track.itsNSigmaSlot1();
          tpcNSigma = track.tpcNSigmaSlot1();
          tofNSigma = track.tofNSigmaSlot1();
          break;
        case 4:
          itsNSigma = track.itsNSigmaSlot2();
          tpcNSigma = track.tpcNSigmaSlot2();
          tofNSigma = track.tofNSigmaSlot2();
          break;
        case 8:
          itsNSigma = track.itsNSigmaSlot3();
          tpcNSigma = track.tpcNSigmaSlot3();
          tofNSigma = track.tofNSigmaSlot3();
          break;
        default:
          LOG(fatal) << "puritySlotMask must have exactly one bit set (1, 2, 4 or 8), got " << mPuritySlotMask << ". Breaking...";
      }
      mHistogramRegistry->fill(HIST(prefix) + HIST(FitVarsDir) + HIST(getHistName(kItsPurity, HistTable)), mAbsCharge * track.pt(), itsNSigma);
      mHistogramRegistry->fill(HIST(prefix) + HIST(FitVarsDir) + HIST(getHistName(kTpcPurity, HistTable)), mAbsCharge * track.pt(), tpcNSigma);
      mHistogramRegistry->fill(HIST(prefix) + HIST(FitVarsDir) + HIST(getHistName(kTpcitsPurity, HistTable)), mAbsCharge * track.pt(), std::hypot(tpcNSigma, itsNSigma));
      if (track.purityHasTof()) {
        mHistogramRegistry->fill(HIST(prefix) + HIST(FitVarsDir) + HIST(getHistName(kTofPurity, HistTable)), mAbsCharge * track.pt(), tofNSigma);
        mHistogramRegistry->fill(HIST(prefix) + HIST(FitVarsDir) + HIST(getHistName(kTpctofPurity, HistTable)), mAbsCharge * track.pt(), std::hypot(tpcNSigma, tofNSigma));
      }
    }
    if constexpr (utils::HasDca<T>) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(FitVarsDir) + HIST(getHistName(kFractionDca, HistTable)), mAbsCharge * track.pt(), track.dcaXY(), track.dcaZ());
    }
  }

  template <typename T>
  void fillQa(T const& track)
  {
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kPAtPv, HistTable)), track.p());
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kPTpc, HistTable)), track.tpcInnerParam());
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kItsCluster, HistTable)), static_cast<float>(track.itsNCls()));
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kItsClusterIb, HistTable)), static_cast<float>(track.itsNClsInnerBarrel()));
    // a layer has a hit if its cluster size (4 bits per layer) is non-zero
    for (int layer = 0; layer < NItsLayers; layer++) {
      if ((track.itsClusterSizes() >> (ItsClusterSizeBits * layer)) & ItsClusterSizeMask) {
        mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kItsLayerHits, HistTable)), layer);
      }
    }
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kTpcCrossedRows, HistTable)), static_cast<float>(track.tpcNClsCrossedRows()));
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kTpcCluster, HistTable)), static_cast<float>(track.tpcNClsFound()));
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kTpcClusterOverCrossedRows, HistTable)), static_cast<float>(track.tpcNClsFound()) / static_cast<float>(track.tpcNClsCrossedRows()));
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kTpcClusterShared, HistTable)), static_cast<float>(track.tpcNClsShared()));
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kTpcClusterFractionShared, HistTable)), track.tpcSharedOverFound());
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kItsChi2, HistTable)), track.itsChi2NCl());
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kTpcChi2, HistTable)), track.tpcChi2NCl());
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kTrackType, HistTable)), static_cast<float>(track.fillType()));

    if (mPlot2d) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kPtVsEta, HistTable)), mAbsCharge * track.pt(), track.eta());
      mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kPtVsPhi, HistTable)), mAbsCharge * track.pt(), track.phi());
      mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kPhiVsEta, HistTable)), track.phi(), track.eta());
      mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kPtVsItsCluster, HistTable)), mAbsCharge * track.pt(), static_cast<float>(track.itsNCls()));
      mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kPtVsTpcCluster, HistTable)), mAbsCharge * track.pt(), static_cast<float>(track.tpcNClsFound()));
      mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kPtVsTpcCrossedRows, HistTable)), mAbsCharge * track.pt(), static_cast<float>(track.tpcNClsCrossedRows()));
      mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kPtVsTpcClusterOverCrossedRows, HistTable)), mAbsCharge * track.pt(), static_cast<float>(track.tpcNClsFound()) / static_cast<float>(track.tpcNClsCrossedRows()));
      mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kPtVsTpcClusterShared, HistTable)), mAbsCharge * track.pt(), static_cast<float>(track.tpcNClsShared()));
      mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kPtVsTpcClusterFractionShared, HistTable)), mAbsCharge * track.pt(), static_cast<float>(track.tpcNClsShared()) / static_cast<float>(track.tpcNClsFound()));
      mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kPtVsItsChi2, HistTable)), mAbsCharge * track.pt(), track.itsChi2NCl());
      mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kPtVsTpcChi2, HistTable)), mAbsCharge * track.pt(), track.tpcChi2NCl());
      mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kTpcClusterVsTpcCrossedRows, HistTable)), static_cast<float>(track.tpcNClsFound()), static_cast<float>(track.tpcNClsCrossedRows()));
      mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kTpcClusterVsTpcClusterShared, HistTable)), static_cast<float>(track.tpcNClsFound()), static_cast<float>(track.tpcNClsShared()));
      mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kPtVsDcaxy, HistTable)), mAbsCharge * track.pt(), track.dcaXY());
      mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kPtVsDcaz, HistTable)), mAbsCharge * track.pt(), track.dcaZ());
      mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kPtVsDca, HistTable)), mAbsCharge * track.pt(), track.dca());
      mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kPVsPTpc, HistTable)), track.p(), track.tpcInnerParam());
    }

    float momentum = 0.f;
    if (mMomentumType == modes::MomentumType::kPt) {
      momentum = mAbsCharge * track.pt();
    } else if (mMomentumType == modes::MomentumType::kPAtPv) {
      momentum = mAbsCharge * track.p();
    } else if (mMomentumType == modes::MomentumType::kPTpc) {
      momentum = track.tpcInnerParam();
    } else {
      LOG(warn) << "Invalid momentum type for PID plots";
      momentum = 0;
    }

    mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kItsSignal, HistTable)), momentum, o2::analysis::femto::utils::itsSignal(track));
    mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcSignal, HistTable)), momentum, track.tpcSignal());
    mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTofBeta, HistTable)), momentum, track.tofBeta());
    mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTofMass, HistTable)), momentum, track.mass());

    if (mPlotElectronPid) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kItsElectron, HistTable)), momentum, track.itsNSigmaEl());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcElectron, HistTable)), momentum, track.tpcNSigmaEl());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTofElectron, HistTable)), momentum, track.tofNSigmaEl());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcitsElectron, HistTable)), momentum, track.tpcitsNSigmaEl());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpctofElectron, HistTable)), momentum, track.tpctofNSigmaEl());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcVsItsElectron, HistTable)), momentum, track.tpcNSigmaEl(), track.itsNSigmaEl());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcVsTofElectron, HistTable)), momentum, track.tpcNSigmaEl(), track.tofNSigmaEl());
    }

    if (mPlotPionPid) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kItsPion, HistTable)), momentum, track.itsNSigmaPi());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcPion, HistTable)), momentum, track.tpcNSigmaPi());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTofPion, HistTable)), momentum, track.tofNSigmaPi());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcitsPion, HistTable)), momentum, track.tpcitsNSigmaPi());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpctofPion, HistTable)), momentum, track.tpctofNSigmaPi());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcVsItsPion, HistTable)), momentum, track.tpcNSigmaPi(), track.itsNSigmaPi());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcVsTofPion, HistTable)), momentum, track.tpcNSigmaPi(), track.tofNSigmaPi());
    }

    if (mPlotKaonPid) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kItsKaon, HistTable)), momentum, track.itsNSigmaKa());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcKaon, HistTable)), momentum, track.tpcNSigmaKa());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTofKaon, HistTable)), momentum, track.tofNSigmaKa());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcitsKaon, HistTable)), momentum, track.tpcitsNSigmaKa());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpctofKaon, HistTable)), momentum, track.tpctofNSigmaKa());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcVsItsKaon, HistTable)), momentum, track.tpcNSigmaKa(), track.itsNSigmaKa());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcVsTofKaon, HistTable)), momentum, track.tpcNSigmaKa(), track.tofNSigmaKa());
    }

    if (mPlotProtonPid) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kItsProton, HistTable)), momentum, track.itsNSigmaPr());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcProton, HistTable)), momentum, track.tpcNSigmaPr());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTofProton, HistTable)), momentum, track.tofNSigmaPr());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcitsProton, HistTable)), momentum, track.tpcitsNSigmaPr());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpctofProton, HistTable)), momentum, track.tpctofNSigmaPr());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcVsItsProton, HistTable)), momentum, track.tpcNSigmaPr(), track.itsNSigmaPr());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcVsTofProton, HistTable)), momentum, track.tpcNSigmaPr(), track.tofNSigmaPr());
    }

    if (mPlotDeuteronPid) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kItsDeuteron, HistTable)), momentum, track.itsNSigmaDe());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcDeuteron, HistTable)), momentum, track.tpcNSigmaDe());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTofDeuteron, HistTable)), momentum, track.tofNSigmaDe());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcitsDeuteron, HistTable)), momentum, track.tpcitsNSigmaDe());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpctofDeuteron, HistTable)), momentum, track.tpctofNSigmaDe());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcVsItsDeuteron, HistTable)), momentum, track.tpcNSigmaDe(), track.itsNSigmaDe());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcVsTofDeuteron, HistTable)), momentum, track.tpcNSigmaDe(), track.tofNSigmaDe());
    }

    if (mPlotTritonPid) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kItsTriton, HistTable)), momentum, track.itsNSigmaTr());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcTriton, HistTable)), momentum, track.tpcNSigmaTr());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTofTriton, HistTable)), momentum, track.tofNSigmaTr());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcitsTriton, HistTable)), momentum, track.tpcitsNSigmaTr());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpctofTriton, HistTable)), momentum, track.tpctofNSigmaTr());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcVsItsTriton, HistTable)), momentum, track.tpcNSigmaTr(), track.itsNSigmaTr());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcVsTofTriton, HistTable)), momentum, track.tpcNSigmaTr(), track.tofNSigmaTr());
    }

    if (mPlotHeliumPid) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kItsHelium, HistTable)), momentum, track.itsNSigmaHe());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcHelium, HistTable)), momentum, track.tpcNSigmaHe());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTofHelium, HistTable)), momentum, track.tofNSigmaHe());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcitsHelium, HistTable)), momentum, track.tpcitsNSigmaHe());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpctofHelium, HistTable)), momentum, track.tpctofNSigmaHe());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcVsItsHelium, HistTable)), momentum, track.tpcNSigmaHe(), track.itsNSigmaHe());
      mHistogramRegistry->fill(HIST(prefix) + HIST(PidDir) + HIST(getHistName(kTpcVsTofHelium, HistTable)), momentum, track.tpcNSigmaHe(), track.tofNSigmaHe());
    }
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5>
  void fillMc(T1 const& track, T2 const& col, T3 const& /*mcParticles*/, T4 const& /*mcMothers*/, T5 const& /*mcPartonicMothers*/)
  {
    // No MC Particle
    if (!track.has_fMcParticle()) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kPdg, HistTable)), 0);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kOrigin, HistTable)), static_cast<float>(modes::McOrigin::kNoMcParticle));
      if constexpr (modes::isFlagSet(mode, modes::Mode::kFitVars)) {
        if (mPlotOrigins) {
          mHistogramRegistry->fill(HIST(prefix) + HIST(FitVarsDir) + HIST(getHistName(kNoMcParticle, HistTable)), track.pt(), track.dcaXY(), track.dcaZ());
        }
      }
      return;
    }

    // Retrieve MC particle
    auto mcParticle = track.template fMcParticle_as<T3>();

    // particles associcated to wrong collision
    // whether a particle is associated to a wrong collision or not cannot be known by the producer so we check it here
    bool fromWrongCollision = mcParticle.fMcColId() != col.fMcColId();

    // missidentifed particles are special case
    // whether a particle is missidentfied or not cannot be known by the producer so we check it here
    bool isMissidentified = mcParticle.pdgCode() != mPdgCode;

    mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTruePtVsPt, HistTable)), mcParticle.pt(), track.pt());
    mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueEtaVsEta, HistTable)), mcParticle.eta(), track.eta());
    mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTruePhiVsPhi, HistTable)), mcParticle.phi(), track.phi());
    if (fromWrongCollision) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kOrigin, HistTable)), static_cast<float>(modes::McOrigin::kFromWrongCollision));
    } else if (isMissidentified) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kOrigin, HistTable)), static_cast<float>(modes::McOrigin::kMissidentified));
    } else {
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kOrigin, HistTable)), mcParticle.origin());
    }
    mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kPdg, HistTable)), mcParticle.pdgCode());

    // get mother
    if (mcParticle.has_fMcMother()) {
      auto mother = mcParticle.template fMcMother_as<T4>();
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kPdgMother, HistTable)), mother.pdgCode());
    } else {
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kPdgMother, HistTable)), 0);
    }

    // get partonic mother
    if (mcParticle.has_fMcPartMoth()) {
      auto partonicMother = mcParticle.template fMcPartMoth_as<T5>();
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kPdgPartonicMother, HistTable)), partonicMother.pdgCode());
    } else {
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kPdgPartonicMother, HistTable)), 0);
    }

    if constexpr (modes::isFlagSet(mode, modes::Mode::kFitVars)) {
      if (mPlotOrigins) {
        // check first if particle is from a wrong collision
        if (fromWrongCollision) {
          mHistogramRegistry->fill(HIST(prefix) + HIST(FitVarsDir) + HIST(getHistName(kFromWrongCollision, HistTable)), track.pt(), track.dcaXY(), track.dcaZ());
        } else if (isMissidentified) {
          // if it is, we fill it as such
          mHistogramRegistry->fill(HIST(prefix) + HIST(FitVarsDir) + HIST(getHistName(kMissidentified, HistTable)), track.pt(), track.dcaXY(), track.dcaZ());
        } else {
          // if not, we fill it acccoridng to its origin
          switch (static_cast<modes::McOrigin>(mcParticle.origin())) {
            case modes::McOrigin::kPhysicalPrimary:
              mHistogramRegistry->fill(HIST(prefix) + HIST(FitVarsDir) + HIST(getHistName(kPrimary, HistTable)), track.pt(), track.dcaXY(), track.dcaZ());
              break;
            case modes::McOrigin::kFromMaterial:
              mHistogramRegistry->fill(HIST(prefix) + HIST(FitVarsDir) + HIST(getHistName(kFromMaterial, HistTable)), track.pt(), track.dcaXY(), track.dcaZ());
              break;
            case modes::McOrigin::kFromSecondaryDecay:
              if (mcParticle.has_fMcMother()) {
                auto mother = mcParticle.template fMcMother_as<T4>();
                int motherPdgCode = std::abs(mother.pdgCode());
                // Switch on PDG of the mother
                if (mPlotNSecondaries >= histmanager::kSecondaryPlotLevel1 && motherPdgCode == mPdgCodesSecondaryMother[0]) {
                  mHistogramRegistry->fill(HIST(prefix) + HIST(FitVarsDir) + HIST(getHistName(kSecondary1, HistTable)), track.pt(), track.dcaXY(), track.dcaZ());
                } else if (mPlotNSecondaries >= histmanager::kSecondaryPlotLevel2 && motherPdgCode == mPdgCodesSecondaryMother[1]) {
                  mHistogramRegistry->fill(HIST(prefix) + HIST(FitVarsDir) + HIST(getHistName(kSecondary2, HistTable)), track.pt(), track.dcaXY(), track.dcaZ());
                } else if (mPlotNSecondaries >= histmanager::kSecondaryPlotLevel3 && motherPdgCode == mPdgCodesSecondaryMother[2]) {
                  mHistogramRegistry->fill(HIST(prefix) + HIST(FitVarsDir) + HIST(getHistName(kSecondary3, HistTable)), track.pt(), track.dcaXY(), track.dcaZ());
                } else {
                  mHistogramRegistry->fill(HIST(prefix) + HIST(FitVarsDir) + HIST(getHistName(kSecondaryOther, HistTable)), track.pt(), track.dcaXY(), track.dcaZ());
                }
              }
              break;
            default:
              LOG(warn) << "Encountered particle with unknown origin!";
              break;
          }
        }
      }
    }
  }

  o2::framework::HistogramRegistry* mHistogramRegistry = nullptr;
  int mAbsCharge = 1;
  int mPdgCode = 0;
  int mPuritySlotMask = 1;
  bool mPlot2d = false;
  bool mPlotElectronPid = false;
  bool mPlotPionPid = false;
  bool mPlotKaonPid = false;
  bool mPlotProtonPid = false;
  bool mPlotDeuteronPid = false;
  bool mPlotTritonPid = false;
  bool mPlotHeliumPid = false;
  // true by default so the per-origin FitVars templates are booked/filled even where
  // enableOptionalHistograms() is never called (e.g. the pair task, which has no QA-binning
  // config); the QA task can still opt out via its plotOrigins Configurable
  bool mPlotOrigins = true;
  int mPlotNSecondaries = 0;
  std::array<int, MaxSecondary> mPdgCodesSecondaryMother = {0};
  modes::MomentumType mMomentumType = modes::MomentumType::kPAtPv;
};
} // namespace o2::analysis::femto::trackhistmanager
#endif // PWGCF_FEMTO_CORE_TRACKHISTMANAGER_H_
