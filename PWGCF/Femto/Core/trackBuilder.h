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

/// \file trackBuilder.h
/// \brief track builder
/// \author Anton Riedel, TU München, anton.riedel@cern.ch

#ifndef PWGCF_FEMTO_CORE_TRACKBUILDER_H_
#define PWGCF_FEMTO_CORE_TRACKBUILDER_H_

#include "PWGCF/Femto/Core/baseSelection.h"
#include "PWGCF/Femto/Core/dataTypes.h"
#include "PWGCF/Femto/Core/femtoUtils.h"
#include "PWGCF/Femto/Core/modes.h"
#include "PWGCF/Femto/Core/selectionContainer.h"
#include "PWGCF/Femto/DataModel/FemtoTables.h"

#include <CommonConstants/MathConstants.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/Logger.h>

#include <TH1.h>

#include <array>
#include <cmath>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

namespace o2::analysis::femto::trackbuilder
{
struct ConfTrackFilters : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("TrackFilters");
  // kinematic cuts for filtering tracks
  o2::framework::Configurable<float> ptMin{"ptMin", 0.2f, "Minimum pT"};
  o2::framework::Configurable<float> ptMax{"ptMax", 6.f, "Maximum pT"};
  o2::framework::Configurable<float> etaMin{"etaMin", -0.9f, "Minimum eta"};
  o2::framework::Configurable<float> etaMax{"etaMax", 0.9f, "Maximum eta"};
  o2::framework::Configurable<float> phiMin{"phiMin", 0.f, "Minimum phi"};
  o2::framework::Configurable<float> phiMax{"phiMax", 1.f * o2::constants::math::TwoPI, "Maximum phi"};
};

struct ConfTrackBits : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("TrackBits");
  // track quality cuts
  o2::framework::Configurable<bool> passThrough{"passThrough", false, "If true, all tracks are passed through. Bits for all selections are stored."};
  o2::framework::Configurable<std::vector<float>> tpcClustersMin{"tpcClustersMin", {90.f}, "Minimum number of clusters in TPC"};
  o2::framework::Configurable<std::vector<float>> tpcCrossedRowsMin{"tpcCrossedRowsMin", {80.f}, "Minimum number of crossed rows in TPC"};
  o2::framework::Configurable<std::vector<float>> tpcClustersOverCrossedRows{"tpcClustersOverCrossedRows", {0.0f}, "Minimum fraction of clusters over crossed rows in TPC"};
  o2::framework::Configurable<std::vector<float>> tpcSharedClustersMax{"tpcSharedClustersMax", {160.f}, "Maximum number of shared clusters in TPC"};
  o2::framework::Configurable<std::vector<float>> tpcSharedClusterFractionMax{"tpcSharedClusterFractionMax", {1.f}, "Maximum fraction of shared clusters in TPC"};
  o2::framework::Configurable<std::vector<float>> itsClustersMin{"itsClustersMin", {5.f}, "Minimum number of clusters in ITS"};
  o2::framework::Configurable<std::vector<float>> itsIbClustersMin{"itsIbClustersMin", {3.f}, "Minimum number of clusters in inner barrel (max 3) of ITS"};
  o2::framework::Configurable<std::vector<std::string>> dcaxyMax{"dcaxyMax", {"0.004 + 0.013*pow(x, -1)"}, "Maximum |dca_xy| as a function of pT. Has to be a valid TFormula, where x=pt"};
  o2::framework::Configurable<std::vector<std::string>> dcazMax{"dcazMax", {"0.004 + 0.013*pow(x, -1)"}, "Maximum |dca_z| as a function of pT. Has to be a valid TFormula, where x=pt"};
  o2::framework::Configurable<std::vector<float>> itsChi2Max{"itsChi2Max", {}, "Maximum ITS chi2 per cluster"};
  o2::framework::Configurable<std::vector<float>> tpcChi2Max{"tpcChi2Max", {}, "Maximum TPC chi2 per cluster"};

  // Electron PID cuts
  o2::framework::Configurable<bool> requirePidElectron{"requirePidElectron", false, "Make electron PID optional"};
  o2::framework::Configurable<float> minMomTofElectron{"minMomTofElectron", 0.3, "Minimum momentum to required TOF PID for Electron"};
  o2::framework::Configurable<std::vector<std::string>> itsElectron{"itsElectron", {}, "Ranges LowerLimit;UpperLimit for nsigma_ITS for Electron PID"};
  o2::framework::Configurable<std::vector<std::string>> tpcElectron{"tpcElectron", {}, "Ranges LowerLimit;UpperLimit for nsigma_TPC for Electron PID"};
  o2::framework::Configurable<std::vector<std::string>> tofElectron{"tofElectron", {}, "Ranges LowerLimit;UpperLimit for nsigma_TOF for Electron PID. Momentum threshold above which TOF is required: minMomTofElectron"};
  o2::framework::Configurable<std::vector<float>> tpcitsElectron{"tpcitsElectron", {}, "Maximum nsigma_TPCITS for Electron PID"};
  o2::framework::Configurable<std::vector<float>> tpctofElectron{"tpctofElectron", {}, "Maximum nsigma_TPCTOF for Electron PID. Momentum threshold above which TOF is required: minMomTofElectron"};

  // Pion PID cuts
  o2::framework::Configurable<bool> requirePidPion{"requirePidPion", false, "Make pion PID optional"};
  o2::framework::Configurable<float> minMomTofPion{"minMomTofPion", 0.5, "Minimum momentum to required TOF PID for Pion"};
  o2::framework::Configurable<std::vector<std::string>> itsPion{"itsPion", {}, "Ranges LowerLimit;UpperLimit for nsigma_ITS for Pion PID"};
  o2::framework::Configurable<std::vector<std::string>> tpcPion{"tpcPion", {}, "Ranges LowerLimit;UpperLimit for nsigma_TPC for Pion PID"};
  o2::framework::Configurable<std::vector<std::string>> tofPion{"tofPion", {}, "Ranges LowerLimit;UpperLimit for nsigma_TOF for Pion PID. Momentum threshold above which TOF is required: minMomTofPion"};
  o2::framework::Configurable<std::vector<float>> tpcitsPion{"tpcitsPion", {}, "Maximum nsigma_TPCITS for Pion PID"};
  o2::framework::Configurable<std::vector<float>> tpctofPion{"tpctofPion", {}, "Maximum nsigma_TPCTOF for Pion PID. Momentum threshold above which TOF is required: minMomTofPion"};

  // Kaon PID cuts
  o2::framework::Configurable<bool> requirePidKaon{"requirePidKaon", false, "Make kaon PID optional"};
  o2::framework::Configurable<float> minMomTofKaon{"minMomTofKaon", 0.4, "Minimum momentum to required TOF PID for Kaon"};
  o2::framework::Configurable<std::vector<std::string>> itsKaon{"itsKaon", {}, "Ranges LowerLimit;UpperLimit for nsigma_ITS for Kaon PID"};
  o2::framework::Configurable<std::vector<std::string>> tpcKaon{"tpcKaon", {}, "Ranges LowerLimit;UpperLimit for nsigma_TPC for Kaon PID"};
  o2::framework::Configurable<std::vector<std::string>> tofKaon{"tofKaon", {}, "Ranges LowerLimit;UpperLimit for nsigma_TOF for Kaon PID. Momentum threshold above which TOF is required: minMomTofKaon"};
  o2::framework::Configurable<std::vector<float>> tpcitsKaon{"tpcitsKaon", {}, "Maximum nsigma_TPCITS for Kaon PID"};
  o2::framework::Configurable<std::vector<float>> tpctofKaon{"tpctofKaon", {}, "Maximum nsigma_TPCTOF for Kaon PID. Momentum threshold above which TOF is required: minMomTofKaon"};

  // Proton PID cuts
  o2::framework::Configurable<bool> requirePidProton{"requirePidProton", true, "Make proton PID optional"};
  o2::framework::Configurable<float> minMomTofProton{"minMomTofProton", 0.75, "Minimum momentum to required TOF PID for Proton"};
  o2::framework::Configurable<std::vector<std::string>> itsProton{"itsProton", {}, "Ranges LowerLimit;UpperLimit for nsigma_ITS for Proton PID"};
  o2::framework::Configurable<std::vector<std::string>> tpcProton{"tpcProton", {}, "Ranges LowerLimit;UpperLimit for nsigma_TPC for Proton PID"};
  o2::framework::Configurable<std::vector<std::string>> tofProton{"tofProton", {}, "Ranges LowerLimit;UpperLimit for nsigma_TOF for Proton PID. Momentum threshold above which TOF is required: minMomTofProton"};
  o2::framework::Configurable<std::vector<float>> tpcitsProton{"tpcitsProton", {}, "Maximum nsigma_TPCITS for Proton PID"};
  o2::framework::Configurable<std::vector<float>> tpctofProton{"tpctofProton", {}, "Maximum nsigma_TPCTOF for Proton PID. Momentum threshold above which TOF is required: minMomTofProton"};

  // Deuteron PID cuts
  o2::framework::Configurable<bool> requirePidDeuteron{"requirePidDeuteron", false, "Make deuteron PID optional"};
  o2::framework::Configurable<float> minMomTofDeuteron{"minMomTofDeuteron", 1.2, "Minimum momentum to required TOF PID for Deuteron"};
  o2::framework::Configurable<std::vector<std::string>> itsDeuteron{"itsDeuteron", {}, "Ranges LowerLimit;UpperLimit for nsigma_ITS for Deuteron PID"};
  o2::framework::Configurable<std::vector<std::string>> tpcDeuteron{"tpcDeuteron", {}, "Ranges LowerLimit;UpperLimit for nsigma_TPC for Deuteron PID"};
  o2::framework::Configurable<std::vector<std::string>> tofDeuteron{"tofDeuteron", {}, "Ranges LowerLimit;UpperLimit for nsigma_TOF for Deuteron PID. Momentum threshold above which TOF is required: minMomTofDeuteron"};
  o2::framework::Configurable<std::vector<float>> tpcitsDeuteron{"tpcitsDeuteron", {}, "Maximum nsigma_TPCITS for Deuteron PID"};
  o2::framework::Configurable<std::vector<float>> tpctofDeuteron{"tpctofDeuteron", {}, "Maximum nsigma_TPCTOF for Deuteron PID. Momentum threshold above which TOF is required: minMomTofDeuteron"};

  // Triton PID cuts
  o2::framework::Configurable<bool> requirePidTriton{"requirePidTriton", false, "Make triton PID optional"};
  o2::framework::Configurable<float> minMomTofTriton{"minMomTofTriton", 1.4, "Minimum momentum to required TOF PID for Triton"};
  o2::framework::Configurable<std::vector<std::string>> itsTriton{"itsTriton", {}, "Ranges LowerLimit;UpperLimit for nsigma_ITS for Triton PID"};
  o2::framework::Configurable<std::vector<std::string>> tpcTriton{"tpcTriton", {}, "Ranges LowerLimit;UpperLimit for nsigma_TPC for Triton PID"};
  o2::framework::Configurable<std::vector<std::string>> tofTriton{"tofTriton", {}, "Ranges LowerLimit;UpperLimit for nsigma_TOF for Triton PID. Momentum threshold above which TOF is required: minMomTofTriton"};
  o2::framework::Configurable<std::vector<float>> tpcitsTriton{"tpcitsTriton", {}, "Maximum nsigma_TPCITS for Triton PID"};
  o2::framework::Configurable<std::vector<float>> tpctofTriton{"tpctofTriton", {}, "Maximum nsigma_TPCTOF for Triton PID. Momentum threshold above which TOF is required: minMomTofTriton"};

  // Helium PID cuts
  o2::framework::Configurable<bool> requirePidHelium{"requirePidHelium", false, "Make helium PID optional"};
  o2::framework::Configurable<float> minMomTofHelium{"minMomTofHelium", 1.6, "Minimum momentum to required TOF PID for Helium"};
  o2::framework::Configurable<std::vector<std::string>> itsHelium{"itsHelium", {}, "Ranges LowerLimit;UpperLimit for nsigma_ITS for Helium PID"};
  o2::framework::Configurable<std::vector<std::string>> tpcHelium{"tpcHelium", {}, "Ranges LowerLimit;UpperLimit for nsigma_TPC for Helium PID"};
  o2::framework::Configurable<std::vector<std::string>> tofHelium{"tofHelium", {}, "Ranges LowerLimit;UpperLimit for nsigma_TOF for Helium PID. Momentum threshold above which TOF is required: minMomTofHelium"};
  o2::framework::Configurable<std::vector<float>> tpcitsHelium{"tpcitsHelium", {}, "Maximum nsigma_TPCITS for Helium PID"};
  o2::framework::Configurable<std::vector<float>> tpctofHelium{"tpctofHelium", {}, "Maximum nsigma_TPCTOF for Helium PID. Momentum threshold above which TOF is required: minMomTofHelium"};
};

// define the template structure for TrackSelection
template <auto& Prefix, int DefaultChargeSign = 1>
struct ConfTrackSelection : public o2::framework::ConfigurableGroup {
  std::string prefix = Prefix; // Unique prefix based on the template argument
  // configuration parameters
  o2::framework::Configurable<int> pdgCodeAbs{"pdgCodeAbs", 2212, "Absolute value of PDG code. Set sign of charge to -1 for antiparticle."};
  o2::framework::Configurable<int> chargeAbs{"chargeAbs", 1, "Absolute value of charge (e.g. 1 for most tracks, 2 for He3)"};
  o2::framework::Configurable<int> chargeSign{"chargeSign", DefaultChargeSign, "Track charge sign: +1 for positive, -1 for negative, 0 for both"};
  // filters for kinematics
  o2::framework::Configurable<float> ptMin{"ptMin", 0.0f, "Minimum pT (GeV/c)"};
  o2::framework::Configurable<float> ptMax{"ptMax", 6.f, "Maximum pT (GeV/c)"};
  o2::framework::Configurable<float> etaMin{"etaMin", -0.9f, "Minimum eta"};
  o2::framework::Configurable<float> etaMax{"etaMax", 0.9f, "Maximum eta"};
  o2::framework::Configurable<float> phiMin{"phiMin", 0.f, "Minimum phi"};
  o2::framework::Configurable<float> phiMax{"phiMax", 1.f * o2::constants::math::TwoPI, "Maximum phi"};
  o2::framework::Configurable<float> massMin{"massMin", 0.f, "Minimum TOF mass (only used if enabled)"};
  o2::framework::Configurable<float> massMax{"massMax", 99.f, "Maximum TOF mass (only used if enabled)"};
  // track selection masks
  o2::framework::Configurable<datatypes::TrackMaskType> maskLowMomentum{"maskLowMomentum", 1ul, "Bitmask for selections below momentum threshold"};
  o2::framework::Configurable<datatypes::TrackMaskType> maskHighMomentum{"maskHighMomentum", 2ul, "Bitmask for selections above momentum threshold"};
  // track rejection masks
  o2::framework::Configurable<datatypes::TrackMaskType> rejectionMaskLowMomentum{"rejectionMaskLowMomentum", 0ul, "Bitmask for rejections below momentum threshold"};
  o2::framework::Configurable<datatypes::TrackMaskType> rejectionMaskHighMomentum{"rejectionMaskHighMomentum", 0ul, "Bitmask for rejections above momentum threshold"};
  // momentum threshold for PID usage
  o2::framework::Configurable<float> pidThres{"pidThres", 1.2f, "Momentum threshold for using TPCTOF/TOF pid for tracks with large momentum (GeV/c)"};
  // which species slot this selection corresponds to in the packed purity tables (FitVars only)
  o2::framework::Configurable<int> puritySlotMask{"puritySlotMask", 1, "Bitmask (bit N = slot N) selecting which purity slot to plot, read off hPuritySlotAssignment in the producer output."};
};

// Define unique prefixes as constexpr string literals
inline constexpr const char PrefixTrackSelection1[] = "TrackSelection1";
inline constexpr const char PrefixTrackSelection2[] = "TrackSelection2";
inline constexpr const char PrefixTrackSelection3[] = "TrackSelection3";

// for dN/deta: tracks with TPC (ITS + TPC quality bits) and tracks without TPC (ITS quality bits only)
// set maskLowMomentum = maskHighMomentum (quality bits only), chargeSign = 0 and the eta/pT range of the measurement
inline constexpr const char PrefixTrackSelectionDndetaGlobal[] = "TrackSelectionDndetaGlobal";   // Global = ITS + TPC
inline constexpr const char PrefixTrackSelectionDndetaItsOnly[] = "TrackSelectionDndetaItsOnly"; // ITS only

// Instantiate different instances with unique prefixes
using ConfTrackSelection1 = ConfTrackSelection<PrefixTrackSelection1>;
using ConfTrackSelection2 = ConfTrackSelection<PrefixTrackSelection2>;
using ConfTrackSelection3 = ConfTrackSelection<PrefixTrackSelection3>;

using ConfTrackSelectionDndetaGlobal = ConfTrackSelection<PrefixTrackSelectionDndetaGlobal, 0>;
using ConfTrackSelectionDndetaItsOnly = ConfTrackSelection<PrefixTrackSelectionDndetaItsOnly, 0>;

// Track selection for resonance daughters (pion+/-, kaon+/-). Charge sign and abs charge are fixed
// by the species itself, so they are compile-time constants rather than configurables. No pdg code
// here at all: the daughter mass used to reconstruct the resonance is set directly in the resonance
// builder (e.g. MassPiPlus/MassKMinus), never read from this selection. Used exclusively by the
// resonance builders via MAKE_RESONANCE_DAUGHTER_PARTITION.
template <auto& Prefix, int ChargeSign, float PidThresDefault>
struct ConfResonanceDaughterSelection : public o2::framework::ConfigurableGroup {
  std::string prefix = Prefix;
  static const int chargeAbs = 1;
  static const int chargeSign = ChargeSign;
  // filters for kinematics
  o2::framework::Configurable<float> ptMin{"ptMin", 0.0f, "Minimum pT (GeV/c)"};
  o2::framework::Configurable<float> ptMax{"ptMax", 6.f, "Maximum pT (GeV/c)"};
  o2::framework::Configurable<float> etaMin{"etaMin", -0.9f, "Minimum eta"};
  o2::framework::Configurable<float> etaMax{"etaMax", 0.9f, "Maximum eta"};
  o2::framework::Configurable<float> phiMin{"phiMin", 0.f, "Minimum phi"};
  o2::framework::Configurable<float> phiMax{"phiMax", 1.f * o2::constants::math::TwoPI, "Maximum phi"};
  // track selection masks
  o2::framework::Configurable<datatypes::TrackMaskType> maskLowMomentum{"maskLowMomentum", 1ul, "Bitmask for selections below momentum threshold"};
  o2::framework::Configurable<datatypes::TrackMaskType> maskHighMomentum{"maskHighMomentum", 2ul, "Bitmask for selections above momentum threshold"};
  // track rejection masks
  o2::framework::Configurable<datatypes::TrackMaskType> rejectionMaskLowMomentum{"rejectionMaskLowMomentum", 0ul, "Bitmask for rejections below momentum threshold"};
  o2::framework::Configurable<datatypes::TrackMaskType> rejectionMaskHighMomentum{"rejectionMaskHighMomentum", 0ul, "Bitmask for rejections above momentum threshold"};
  // momentum threshold for PID usage
  o2::framework::Configurable<float> pidThres{"pidThres", PidThresDefault, "Momentum threshold for using TPCTOF/TOF pid for tracks with large momentum (GeV/c)"};
};

inline constexpr const char PrefixPionPlus[] = "PionPlusSelection";
inline constexpr const char PrefixPionMinus[] = "PionMinusSelection";
inline constexpr const char PrefixKaonPlus[] = "KaonPlusSelection";
inline constexpr const char PrefixKaonMinus[] = "KaonMinusSelection";

using ConfPionPlusSelection = ConfResonanceDaughterSelection<PrefixPionPlus, 1, 0.5f>;
using ConfPionMinusSelection = ConfResonanceDaughterSelection<PrefixPionMinus, -1, 0.5f>;
using ConfKaonPlusSelection = ConfResonanceDaughterSelection<PrefixKaonPlus, 1, 0.4f>;
using ConfKaonMinusSelection = ConfResonanceDaughterSelection<PrefixKaonMinus, -1, 0.4f>;

/// enum for all track selections
enum TrackSels {
  // track quality cuts
  kTPCnClsMin,          ///< Min. number of TPC clusters
  kTPCcRowsMin,         ///< Min. number of crossed TPC rows
  kTPCnClsOvercRowsMin, ///< Min. fraction of TPC clusters of TPC crossed rows
  kTPCsClsMax,          ///< Max. number of shared TPC clusters
  kTPCsClsFracMax,      ///< Max. fractions of shared TPC clusters
  kITSnClsMin,          ///< Min. number of ITS clusters
  kITSnClsIbMin,        ///< Min. number of ITS clusters in the inner barrel
  kDCAxyMax,            ///< Max. |DCA_xy| (cm) as a function of pT
  kDCAzMax,             ///< Max. |DCA_z| (cm) as a function of pT
  kITSchi2Max,          ///< Max. ITS chi2 per cluster
  kTPCchi2Max,          ///< Max. TPC chi2 per cluster

  /// track pid cuts
  kItsElectron, ///< ITS Electron PID
  kItsPion,     ///< ITS Pion PID
  kItsKaon,     ///< ITS Kaon PID
  kItsProton,   ///< ITS Proton PID
  kItsDeuteron, ///< ITS Deuteron PID
  kItsTriton,   ///< ITS Triton PID
  kItsHelium,   ///< ITS He3 PID

  kTpcElectron, ///< TPC Electron PID
  kTpcPion,     ///< TPC Pion PID
  kTpcKaon,     ///< TPC Kaon PID
  kTpcProton,   ///< TPC Proton PID
  kTpcDeuteron, ///< TPC Deuteron PID
  kTpcTriton,   ///< TPC Triton PID
  kTpcHelium,   ///< TPC He3 PID

  kTofElectron, ///< TOF Electron PID
  kTofPion,     ///< TOF Pion PID
  kTofKaon,     ///< TOF Kaon PID
  kTofProton,   ///< TOF Proton PID
  kTofDeuteron, ///< TOF Deuteron PID
  kTofTriton,   ///< TOF Triton PID
  kTofHelium,   ///< TOF He3 PID

  kTpcitsElectron, ///< TPC+ITS Electron PID
  kTpcitsPion,     ///< TPC+ITS Pion PID
  kTpcitsKaon,     ///< TPC+ITS Kaon PID
  kTpcitsProton,   ///< TPC+ITS Proton PID
  kTpcitsDeuteron, ///< TPC+ITS Deuteron PID
  kTpcitsTriton,   ///< TPC+ITS Triton PID
  kTpcitsHelium,   ///< TPC+ITS He3 PID

  kTpctofElectron, ///< TPC+TOF Electron PID
  kTpctofPion,     ///< TPC+TOF Pion PID
  kTpctofKaon,     ///< TPC+TOF Kaon PID
  kTpctofProton,   ///< TPC+TOF Proton PID
  kTpctofDeuteron, ///< TPC+TOF Deuteron PID
  kTpctofTriton,   ///< TPC+TOF Triton PID
  kTpctofHelium,   ///< TPC+TOF He3 PID

  kTrackSelsMax
};

inline constexpr char TrackSelHistName[] = "hTrackSelection";
inline constexpr char TrackSelsName[] = "Track Selection Object";
const std::unordered_map<TrackSels, std::string> trackSelectionNames = {
  {kTPCnClsMin, "Min. number of TPC clusters"},
  {kTPCcRowsMin, "Min. number of crossed TPC rows"},
  {kTPCnClsOvercRowsMin, "Min. fraction of TPC clusters over TPC crossed rows"},
  {kTPCsClsMax, "Max. number of shared TPC clusters"},
  // NOTE: removed duplicate {kTPCsClsMax, ...} entry that was here (harmless but dead duplicate key).
  {kTPCsClsFracMax, "Max. fractions of shared TPC clusters"},
  {kITSnClsMin, "Min. number of ITS clusters"},
  {kITSnClsIbMin, "Min. number of ITS clusters in the inner barrel"},
  {kDCAxyMax, "Max. |DCA_xy| (cm) as a function of pT"},
  {kDCAzMax, "Max. |DCA_z| (cm) as a function of pT"},
  {kITSchi2Max, "Max. ITS chi2 per cluster"},
  {kTPCchi2Max, "Max. TPC chi2 per cluster"},

  {kItsElectron, "ITS Electron PID"},
  {kItsPion, "ITS Pion PID"},
  {kItsKaon, "ITS Kaon PID"},
  {kItsProton, "ITS Proton PID"},
  {kItsDeuteron, "ITS Deuteron PID"},
  {kItsTriton, "ITS Triton PID"},
  {kItsHelium, "ITS He3 PID"},

  {kTpcElectron, "TPC Electron PID"},
  {kTpcPion, "TPC Pion PID"},
  {kTpcKaon, "TPC Kaon PID"},
  {kTpcProton, "TPC Proton PID"},
  {kTpcDeuteron, "TPC Deuteron PID"},
  {kTpcTriton, "TPC Triton PID"},
  {kTpcHelium, "TPC He3 PID"},

  {kTofElectron, "TOF Electron PID"},
  {kTofPion, "TOF Pion PID"},
  {kTofKaon, "TOF Kaon PID"},
  {kTofProton, "TOF Proton PID"},
  {kTofDeuteron, "TOF Deuteron PID"},
  {kTofTriton, "TOF Triton PID"},
  {kTofHelium, "TOF He3 PID"},

  {kTpcitsElectron, "TPC+ITS Electron PID"},
  {kTpcitsPion, "TPC+ITS Pion PID"},
  {kTpcitsKaon, "TPC+ITS Kaon PID"},
  {kTpcitsProton, "TPC+ITS Proton PID"},
  {kTpcitsDeuteron, "TPC+ITS Deuteron PID"},
  {kTpcitsTriton, "TPC+ITS Triton PID"},
  {kTpcitsHelium, "TPC+ITS He3 PID"},

  {kTpctofElectron, "TPC+TOF Electron PID"},
  {kTpctofPion, "TPC+TOF Pion PID"},
  {kTpctofKaon, "TPC+TOF Kaon PID"},
  {kTpctofProton, "TPC+TOF Proton PID"},
  {kTpctofDeuteron, "TPC+TOF Deuteron PID"},
  {kTpctofTriton, "TPC+TOF Triton PID"},
  {kTpctofHelium, "TPC+TOF He3 PID"}};

// enum for all track filters (loose pre-selection, applied before quality/PID cuts)
enum TrackFilters {
  kPtMin,
  kPtMax,
  kEtaMin,
  kEtaMax,
  kPhiMin,
  kPhiMax,
  kTrackFiltersMax
};

inline constexpr char TrackFilterHistName[] = "hTrackFilters";
const std::unordered_map<TrackFilters, std::string> trackFilterNames = {
  {kPtMin, "ptMin"},
  {kPtMax, "ptMax"},
  {kEtaMin, "etaMin"},
  {kEtaMax, "etaMax"},
  {kPhiMin, "phiMin"},
  {kPhiMax, "phiMax"}};

/// \class TrackSelecion
/// \brief Cut class to contain and execute all cuts applied to tracks
template <auto& HistName, auto& FilterHistName>
class TrackSelection : public baseselection::BaseSelection<float, datatypes::TrackMaskType, kTrackSelsMax>
{
 public:
  TrackSelection() = default;
  ~TrackSelection() override = default;

  template <typename T1, typename T2>
  void configure(o2::framework::HistogramRegistry* registry, T1& config, T2& filter)
  {
    this->init(config.passThrough.value);

    // filters
    mPtMin = filter.ptMin.value;
    mPtMax = filter.ptMax.value;
    mEtaMin = filter.etaMin.value;
    mEtaMax = filter.etaMax.value;
    mPhiMin = filter.phiMin.value;
    mPhiMax = filter.phiMax.value;

    // add selections for track quality
    this->addSelection(kTPCnClsMin, trackSelectionNames.at(kTPCnClsMin), config.tpcClustersMin.value, limits::kLowerLimit, true, true, false);
    this->addSelection(kTPCcRowsMin, trackSelectionNames.at(kTPCcRowsMin), config.tpcCrossedRowsMin.value, limits::kLowerLimit, true, true, false);
    this->addSelection(kTPCnClsOvercRowsMin, trackSelectionNames.at(kTPCnClsOvercRowsMin), config.tpcClustersOverCrossedRows.value, limits::kLowerLimit, true, true, false);
    this->addSelection(kTPCsClsMax, trackSelectionNames.at(kTPCsClsMax), config.tpcSharedClustersMax.value, limits::kUpperLimit, true, true, false);
    this->addSelection(kTPCsClsFracMax, trackSelectionNames.at(kTPCsClsFracMax), config.tpcSharedClusterFractionMax.value, limits::kUpperLimit, true, true, false);
    this->addSelection(kITSnClsMin, trackSelectionNames.at(kITSnClsMin), config.itsClustersMin.value, limits::kLowerLimit, true, true, false);
    this->addSelection(kITSnClsIbMin, trackSelectionNames.at(kITSnClsIbMin), config.itsIbClustersMin.value, limits::kLowerLimit, true, true, false);
    this->addSelection(kDCAxyMax, trackSelectionNames.at(kDCAxyMax), filter.ptMin.value, filter.ptMax.value, config.dcaxyMax.value, limits::kAbsUpperFunctionLimit, true, true, false);
    this->addSelection(kDCAzMax, trackSelectionNames.at(kDCAzMax), filter.ptMin.value, filter.ptMax.value, config.dcazMax.value, limits::kAbsUpperFunctionLimit, true, true, false);
    this->addSelection(kITSchi2Max, trackSelectionNames.at(kITSchi2Max), config.itsChi2Max.value, limits::kUpperLimit, true, true, false);
    this->addSelection(kTPCchi2Max, trackSelectionNames.at(kTPCchi2Max), config.tpcChi2Max.value, limits::kUpperLimit, true, true, false);

    // add selections for Electron pid
    this->addSelection(kItsElectron, trackSelectionNames.at(kItsElectron), config.itsElectron.value, false, false, config.requirePidElectron);
    this->addSelection(kTpcElectron, trackSelectionNames.at(kTpcElectron), config.tpcElectron.value, false, false, config.requirePidElectron);
    this->addSelection(kTofElectron, trackSelectionNames.at(kTofElectron), config.tofElectron.value, false, false, config.requirePidElectron);
    this->addComments(kTofElectron, "minMomTofElectron = " + std::to_string(config.minMomTofElectron.value));
    this->addSelection(kTpcitsElectron, trackSelectionNames.at(kTpcitsElectron), config.tpcitsElectron.value, limits::kUpperLimit, false, false, config.requirePidElectron);
    this->addSelection(kTpctofElectron, trackSelectionNames.at(kTpctofElectron), config.tpctofElectron.value, limits::kUpperLimit, false, false, config.requirePidElectron);
    this->addComments(kTpctofElectron, "minMomTofElectron = " + std::to_string(config.minMomTofElectron.value));
    mElectronTofThres = config.minMomTofElectron.value;

    // add selections for Pion pid
    this->addSelection(kItsPion, trackSelectionNames.at(kItsPion), config.itsPion.value, false, false, config.requirePidPion);
    this->addSelection(kTpcPion, trackSelectionNames.at(kTpcPion), config.tpcPion.value, false, false, config.requirePidPion);
    this->addSelection(kTofPion, trackSelectionNames.at(kTofPion), config.tofPion.value, false, false, config.requirePidPion);
    this->addComments(kTofPion, "minMomTofPion = " + std::to_string(config.minMomTofPion.value));
    this->addSelection(kTpcitsPion, trackSelectionNames.at(kTpcitsPion), config.tpcitsPion.value, limits::kUpperLimit, false, false, config.requirePidPion);
    this->addSelection(kTpctofPion, trackSelectionNames.at(kTpctofPion), config.tpctofPion.value, limits::kUpperLimit, false, false, config.requirePidPion);
    this->addComments(kTpctofPion, "minMomTofPion = " + std::to_string(config.minMomTofPion.value));
    mPionTofThres = config.minMomTofPion.value;

    // add selections for Kaon pid
    this->addSelection(kItsKaon, trackSelectionNames.at(kItsKaon), config.itsKaon.value, false, false, config.requirePidKaon);
    this->addSelection(kTpcKaon, trackSelectionNames.at(kTpcKaon), config.tpcKaon.value, false, false, config.requirePidKaon);
    this->addSelection(kTofKaon, trackSelectionNames.at(kTofKaon), config.tofKaon.value, false, false, config.requirePidKaon);
    this->addComments(kTofKaon, "minMomTofKaon = " + std::to_string(config.minMomTofKaon.value));
    this->addSelection(kTpcitsKaon, trackSelectionNames.at(kTpcitsKaon), config.tpcitsKaon.value, limits::kUpperLimit, false, false, config.requirePidKaon);
    this->addSelection(kTpctofKaon, trackSelectionNames.at(kTpctofKaon), config.tpctofKaon.value, limits::kUpperLimit, false, false, config.requirePidKaon);
    this->addComments(kTpctofKaon, "minMomTofKaon = " + std::to_string(config.minMomTofKaon.value));
    mKaonTofThres = config.minMomTofKaon.value;

    // add selections for Proton pid
    this->addSelection(kItsProton, trackSelectionNames.at(kItsProton), config.itsProton.value, false, false, config.requirePidProton);
    this->addSelection(kTpcProton, trackSelectionNames.at(kTpcProton), config.tpcProton.value, false, false, config.requirePidProton);
    this->addSelection(kTofProton, trackSelectionNames.at(kTofProton), config.tofProton.value, false, false, config.requirePidProton);
    this->addComments(kTofProton, "minMomTofProton = " + std::to_string(config.minMomTofProton.value));
    this->addSelection(kTpcitsProton, trackSelectionNames.at(kTpcitsProton), config.tpcitsProton.value, limits::kUpperLimit, false, false, config.requirePidProton);
    this->addSelection(kTpctofProton, trackSelectionNames.at(kTpctofProton), config.tpctofProton.value, limits::kUpperLimit, false, false, config.requirePidProton);
    this->addComments(kTpctofProton, "minMomTofProton = " + std::to_string(config.minMomTofProton.value));
    mProtonTofThres = config.minMomTofProton.value;

    // add selections for Deuteron pid
    this->addSelection(kItsDeuteron, trackSelectionNames.at(kItsDeuteron), config.itsDeuteron.value, false, false, config.requirePidDeuteron);
    this->addSelection(kTpcDeuteron, trackSelectionNames.at(kTpcDeuteron), config.tpcDeuteron.value, false, false, config.requirePidDeuteron);
    this->addSelection(kTofDeuteron, trackSelectionNames.at(kTofDeuteron), config.tofDeuteron.value, false, false, config.requirePidDeuteron);
    this->addComments(kTofDeuteron, "minMomTofDeuteron = " + std::to_string(config.minMomTofDeuteron.value));
    this->addSelection(kTpcitsDeuteron, trackSelectionNames.at(kTpcitsDeuteron), config.tpcitsDeuteron.value, limits::kUpperLimit, false, false, config.requirePidDeuteron);
    this->addSelection(kTpctofDeuteron, trackSelectionNames.at(kTpctofDeuteron), config.tpctofDeuteron.value, limits::kUpperLimit, false, false, config.requirePidDeuteron);
    this->addComments(kTpctofDeuteron, "minMomTofDeuteron = " + std::to_string(config.minMomTofDeuteron.value));
    mDeuteronTofThres = config.minMomTofDeuteron.value;

    // add selections for Triton pid
    this->addSelection(kItsTriton, trackSelectionNames.at(kItsTriton), config.itsTriton.value, false, false, config.requirePidTriton);
    this->addSelection(kTpcTriton, trackSelectionNames.at(kTpcTriton), config.tpcTriton.value, false, false, config.requirePidTriton);
    this->addSelection(kTofTriton, trackSelectionNames.at(kTofTriton), config.tofTriton.value, false, false, config.requirePidTriton);
    this->addComments(kTofTriton, "minMomTofTriton = " + std::to_string(config.minMomTofTriton.value));
    this->addSelection(kTpcitsTriton, trackSelectionNames.at(kTpcitsTriton), config.tpcitsTriton.value, limits::kUpperLimit, false, false, config.requirePidTriton);
    this->addSelection(kTpctofTriton, trackSelectionNames.at(kTpctofTriton), config.tpctofTriton.value, limits::kUpperLimit, false, false, config.requirePidTriton);
    this->addComments(kTpctofTriton, "minMomTofTriton = " + std::to_string(config.minMomTofTriton.value));
    mTritonTofThres = config.minMomTofTriton.value;

    // add selections for Helium pid
    this->addSelection(kItsHelium, trackSelectionNames.at(kItsHelium), config.itsHelium.value, false, false, config.requirePidHelium);
    this->addSelection(kTpcHelium, trackSelectionNames.at(kTpcHelium), config.tpcHelium.value, false, false, config.requirePidHelium);
    this->addSelection(kTofHelium, trackSelectionNames.at(kTofHelium), config.tofHelium.value, false, false, config.requirePidHelium);
    this->addComments(kTofHelium, "minMomTofHelium = " + std::to_string(config.minMomTofHelium.value));
    this->addSelection(kTpcitsHelium, trackSelectionNames.at(kTpcitsHelium), config.tpcitsHelium.value, limits::kUpperLimit, false, false, config.requirePidHelium);
    this->addSelection(kTpctofHelium, trackSelectionNames.at(kTpctofHelium), config.tpctofHelium.value, limits::kUpperLimit, false, false, config.requirePidHelium);
    this->addComments(kTpctofHelium, "minMomTofHelium = " + std::to_string(config.minMomTofHelium.value));
    mHeliumTofThres = config.minMomTofHelium.value;

    this->setupSelectionHistogram<HistName>(registry);
    this->template setupFilterHistogram<FilterHistName>(
      registry,
      {{trackFilterNames.at(kPtMin), mPtMin},
       {trackFilterNames.at(kPtMax), mPtMax},
       {trackFilterNames.at(kEtaMin), mEtaMin},
       {trackFilterNames.at(kEtaMax), mEtaMax},
       {trackFilterNames.at(kPhiMin), mPhiMin},
       {trackFilterNames.at(kPhiMax), mPhiMax}});
  }

  template <typename T>
  bool checkFilters(T const& track) const
  {
    bool pass = true;
    bool p = false;

    p = track.pt() > mPtMin;
    this->template fillFilter<FilterHistName>(kPtMin, p);
    pass &= p;

    p = track.pt() < mPtMax;
    this->template fillFilter<FilterHistName>(kPtMax, p);
    pass &= p;

    p = track.eta() > mEtaMin;
    this->template fillFilter<FilterHistName>(kEtaMin, p);
    pass &= p;

    p = track.eta() < mEtaMax;
    this->template fillFilter<FilterHistName>(kEtaMax, p);
    pass &= p;

    p = track.phi() > mPhiMin;
    this->template fillFilter<FilterHistName>(kPhiMin, p);
    pass &= p;

    p = track.phi() < mPhiMax;
    this->template fillFilter<FilterHistName>(kPhiMax, p);
    pass &= p;

    this->template fillFilterSummary<FilterHistName>(pass);

    return this->isPassThrough() || pass;
  }

  template <typename T1>
  void evaluatePid(T1 const& Track,
                   float tofThreshold,
                   float nsigmaIts,
                   float nsigmaTpc,
                   float nsigmaTof,
                   TrackSels its,
                   TrackSels tpc,
                   TrackSels tof,
                   TrackSels tpcits,
                   TrackSels tpctof,
                   bool ignoreThreshold = false)
  {
    // above threshold without TOF: skip entirely unless forced
    // forced evaluation is used in the second pass to populate rejection bits
    if (!ignoreThreshold && Track.p() >= tofThreshold && !Track.hasTOF()) {
      return;
    }
    this->evaluateObservable(its, nsigmaIts);
    this->evaluateObservable(tpc, nsigmaTpc);
    this->evaluateObservable(tpcits, std::hypot(nsigmaTpc, nsigmaIts));
    if (Track.hasTOF()) {
      this->evaluateObservable(tof, nsigmaTof);
      this->evaluateObservable(tpctof, std::hypot(nsigmaTpc, nsigmaTof));
    }
  }

  template <typename T>
  void applySelections(T const& Track)
  {
    this->reset();
    this->evaluateObservable(kTPCnClsMin, Track.tpcNClsFound());
    this->evaluateObservable(kTPCcRowsMin, Track.tpcNClsCrossedRows());
    this->evaluateObservable(kTPCnClsOvercRowsMin, static_cast<float>(Track.tpcNClsFound()) / static_cast<float>(Track.tpcNClsCrossedRows()));
    this->evaluateObservable(kTPCsClsMax, Track.tpcNClsShared());
    this->evaluateObservable(kTPCsClsFracMax, static_cast<float>(Track.tpcNClsShared()) / static_cast<float>(Track.tpcNClsFound()));
    this->evaluateObservable(kITSnClsMin, Track.itsNCls());
    this->evaluateObservable(kITSnClsIbMin, Track.itsNClsInnerBarrel());
    this->updateLimits(kDCAxyMax, Track.pt());
    this->evaluateObservable(kDCAxyMax, Track.dcaXY());
    this->updateLimits(kDCAzMax, Track.pt());
    this->evaluateObservable(kDCAzMax, Track.dcaZ());
    this->evaluateObservable(kITSchi2Max, Track.itsChi2NCl());
    this->evaluateObservable(kTPCchi2Max, Track.tpcChi2NCl());

    // first pass: threshold-aware PID evaluation
    // determines if the track passes any optional selection and if should be stored in the first place
    this->evaluatePid(Track, mElectronTofThres, Track.itsNSigmaEl(), Track.tpcNSigmaEl(), Track.tofNSigmaEl(), kItsElectron, kTpcElectron, kTofElectron, kTpcitsElectron, kTpctofElectron);
    this->evaluatePid(Track, mPionTofThres, Track.itsNSigmaPi(), Track.tpcNSigmaPi(), Track.tofNSigmaPi(), kItsPion, kTpcPion, kTofPion, kTpcitsPion, kTpctofPion);
    this->evaluatePid(Track, mKaonTofThres, Track.itsNSigmaKa(), Track.tpcNSigmaKa(), Track.tofNSigmaKa(), kItsKaon, kTpcKaon, kTofKaon, kTpcitsKaon, kTpctofKaon);
    this->evaluatePid(Track, mProtonTofThres, Track.itsNSigmaPr(), Track.tpcNSigmaPr(), Track.tofNSigmaPr(), kItsProton, kTpcProton, kTofProton, kTpcitsProton, kTpctofProton);
    this->evaluatePid(Track, mDeuteronTofThres, Track.itsNSigmaDe(), Track.tpcNSigmaDe(), Track.tofNSigmaDe(), kItsDeuteron, kTpcDeuteron, kTofDeuteron, kTpcitsDeuteron, kTpctofDeuteron);
    this->evaluatePid(Track, mTritonTofThres, Track.itsNSigmaTr(), Track.tpcNSigmaTr(), Track.tofNSigmaTr(), kItsTriton, kTpcTriton, kTofTriton, kTpcitsTriton, kTpctofTriton);
    this->evaluatePid(Track, mHeliumTofThres, Track.itsNSigmaHe(), Track.tpcNSigmaHe(), Track.tofNSigmaHe(), kItsHelium, kTpcHelium, kTofHelium, kTpcitsHelium, kTpctofHelium);

    // second pass: if the track passes minimal and any optional selection,
    // re-evaluate all species ignoring thresholds so rejection bits are fully
    // populated for all competing hypotheses
    if (this->passesAllRequiredSelections()) {
      this->evaluatePid(Track, mElectronTofThres, Track.itsNSigmaEl(), Track.tpcNSigmaEl(), Track.tofNSigmaEl(), kItsElectron, kTpcElectron, kTofElectron, kTpcitsElectron, kTpctofElectron, true);
      this->evaluatePid(Track, mPionTofThres, Track.itsNSigmaPi(), Track.tpcNSigmaPi(), Track.tofNSigmaPi(), kItsPion, kTpcPion, kTofPion, kTpcitsPion, kTpctofPion, true);
      this->evaluatePid(Track, mKaonTofThres, Track.itsNSigmaKa(), Track.tpcNSigmaKa(), Track.tofNSigmaKa(), kItsKaon, kTpcKaon, kTofKaon, kTpcitsKaon, kTpctofKaon, true);
      this->evaluatePid(Track, mProtonTofThres, Track.itsNSigmaPr(), Track.tpcNSigmaPr(), Track.tofNSigmaPr(), kItsProton, kTpcProton, kTofProton, kTpcitsProton, kTpctofProton, true);
      this->evaluatePid(Track, mDeuteronTofThres, Track.itsNSigmaDe(), Track.tpcNSigmaDe(), Track.tofNSigmaDe(), kItsDeuteron, kTpcDeuteron, kTofDeuteron, kTpcitsDeuteron, kTpctofDeuteron, true);
      this->evaluatePid(Track, mTritonTofThres, Track.itsNSigmaTr(), Track.tpcNSigmaTr(), Track.tofNSigmaTr(), kItsTriton, kTpcTriton, kTofTriton, kTpcitsTriton, kTpctofTriton, true);
      this->evaluatePid(Track, mHeliumTofThres, Track.itsNSigmaHe(), Track.tpcNSigmaHe(), Track.tofNSigmaHe(), kItsHelium, kTpcHelium, kTofHelium, kTpcitsHelium, kTpctofHelium, true);
    }

    this->assembleBitmask<HistName>();
  }

 protected:
  float mElectronTofThres = 99.f;
  float mPionTofThres = 99.f;
  float mKaonTofThres = 99.f;
  float mProtonTofThres = 99.f;
  float mDeuteronTofThres = 99.f;
  float mTritonTofThres = 99.f;
  float mHeliumTofThres = 99.f;

  float mPtMin = 0.f;
  float mPtMax = 99.f;
  float mEtaMin = -0.9;
  float mEtaMax = 0.9;
  float mPhiMin = 0;
  float mPhiMax = o2::constants::math::TwoPI;
};

struct TrackBuilderProducts : o2::framework::ProducesGroup {
  o2::framework::Produces<o2::aod::FTracks> producedTracks;
  o2::framework::Produces<o2::aod::FLiteTracks> producedLiteTracks;
  o2::framework::Produces<o2::aod::FTrackMass> producedTrackMass;
  o2::framework::Produces<o2::aod::FTrackMasks> producedTrackMasks;
  o2::framework::Produces<o2::aod::FTrackDcas> producedTrackDcas;
  o2::framework::Produces<o2::aod::FTrackExtras> producedTrackExtras;
  o2::framework::Produces<o2::aod::FElectronPids> producedElectronPids;
  o2::framework::Produces<o2::aod::FPionPids> producedPionPids;
  o2::framework::Produces<o2::aod::FKaonPids> producedKaonPids;
  o2::framework::Produces<o2::aod::FProtonPids> producedProtonPids;
  o2::framework::Produces<o2::aod::FDeuteronPids> producedDeuteronPids;
  o2::framework::Produces<o2::aod::FTritonPids> producedTritonPids;
  o2::framework::Produces<o2::aod::FHeliumPids> producedHeliumPids;
  o2::framework::Produces<o2::aod::FItsPurity> producedItsPurity;
  o2::framework::Produces<o2::aod::FTpcPurity> producedTpcPurity;
  o2::framework::Produces<o2::aod::FTofPurity> producedTofPurity;
  o2::framework::Produces<o2::aod::FDaughters> producedDaughters;
  o2::framework::Produces<o2::aod::FLiteDaughters> producedLiteDaughters;
  o2::framework::Produces<o2::aod::FDaughterExtras> producedDaughterExtras;
  o2::framework::Produces<o2::aod::FDaughterPionPids> producedDaughterPionPids;
  o2::framework::Produces<o2::aod::FDaughterKaonPids> producedDaughterKaonPids;
  o2::framework::Produces<o2::aod::FDaughterProtonPids> producedDaughterProtonPids;
};

struct ConfTrackTables : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("TrackTables");
  o2::framework::Configurable<int> produceTracks{"produceTracks", -1, "Produce Tracks (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceLiteTracks{"produceLiteTracks", -1, "Produce LiteTracks (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceTrackMasks{"produceTrackMasks", -1, "Produce TrackMasks (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceTrackMass{"produceTrackMass", -1, "Produce TrackMass (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceTrackDcas{"produceTrackDcas", -1, "Produce TrackDcas (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceTrackExtras{"produceTrackExtras", -1, "Produce TrackExtras (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceElectronPids{"produceElectronPids", -1, "Produce ElectronPids (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> producePionPids{"producePionPids", -1, "Produce PionPids (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceKaonPids{"produceKaonPids", -1, "Produce KaonPids (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceProtonPids{"produceProtonPids", -1, "Produce ProtonPids (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceDeuteronPids{"produceDeuteronPids", -1, "Produce DeuteronPids (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceTritonPids{"produceTritonPids", -1, "Produce TritonPids (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceHeliumPids{"produceHeliumPids", -1, "Produce HeliumPids (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceItsPurity{"produceItsPurity", -1, "Produce ItsPurity (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceTpcPurity{"produceTpcPurity", -1, "Produce TpcPurity (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceTofPurity{"produceTofPurity", -1, "Produce TofPurity (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceDaughters{"produceDaughters", -1, "Produce Daughters (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceLiteDaughters{"produceLiteDaughters", -1, "Produce LiteDaughters (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceDaughterExtras{"produceDaughterExtras", -1, "Produce DaughterExtras (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceDaughterPionPids{"produceDaughterPionPids", -1, "Produce DaughterPionPids (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceDaughterKaonPids{"produceDaughterKaonPids", -1, "Produce DaughterKaonPids (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceDaughterProtonPids{"produceDaughterProtonPids", -1, "Produce DaughterProtonPids (-1: auto; 0 off; 1 on)"};
};

template <auto& SelectionHistName, auto& FilterHistName>
class TrackBuilder
{
 public:
  TrackBuilder() = default;
  ~TrackBuilder() = default;

  template <typename T1, typename T2, typename T3, typename T4, typename T5>
  void init(o2::framework::HistogramRegistry* registry, T1& config, T2& filter, T3& table, T4& initContext, T5& collisionBuilder)
  {
    LOG(info) << "Initialize femto track builder...";

    mProduceTracks = utils::enableTable("FTracks_001", table.produceTracks.value, initContext);
    mProduceLiteTracks = utils::enableTable("FLiteTracks_001", table.produceLiteTracks.value, initContext); // new
    mProduceTrackMasks = utils::enableTable("FTrackMasks_001", table.produceTrackMasks.value, initContext);
    mProduceTrackMass = utils::enableTable("FTrackMass_001", table.produceTrackMass.value, initContext);
    mProduceTrackDcas = utils::enableTable("FTrackDcas_001", table.produceTrackDcas.value, initContext);
    mProduceTrackExtras = utils::enableTable("FTrackExtras_001", table.produceTrackExtras.value, initContext);
    mProduceElectronPids = utils::enableTable("FElectronPids_001", table.produceElectronPids.value, initContext);
    mProducePionPids = utils::enableTable("FPionPids_001", table.producePionPids.value, initContext);
    mProduceKaonPids = utils::enableTable("FKaonPids_001", table.produceKaonPids.value, initContext);
    mProduceProtonPids = utils::enableTable("FProtonPids_001", table.produceProtonPids.value, initContext);
    mProduceDeuteronPids = utils::enableTable("FDeuteronPids_001", table.produceDeuteronPids.value, initContext);
    mProduceTritonPids = utils::enableTable("FTritonPids_001", table.produceTritonPids.value, initContext);
    mProduceHeliumPids = utils::enableTable("FHeliumPids_001", table.produceHeliumPids.value, initContext);
    mProduceItsPurity = utils::enableTable("FItsPurity_001", table.produceItsPurity.value, initContext);
    mProduceTpcPurity = utils::enableTable("FTpcPurity_001", table.produceTpcPurity.value, initContext);
    mProduceTofPurity = utils::enableTable("FTofPurity_001", table.produceTofPurity.value, initContext);
    mProduceDaughters = utils::enableTable("FDaughters_001", table.produceDaughters.value, initContext);
    mProduceLiteDaughters = utils::enableTable("FLiteDaughters_001", table.produceLiteDaughters.value, initContext);
    mProduceDaughterExtras = utils::enableTable("FDaughterExtras_001", table.produceDaughterExtras.value, initContext);
    mProduceDaughterPionPids = utils::enableTable("FDaughterPionPids_001", table.produceDaughterPionPids.value, initContext);
    mProduceDaughterKaonPids = utils::enableTable("FDaughterKaonPids_001", table.produceDaughterKaonPids.value, initContext);
    mProduceDaughterProtonPids = utils::enableTable("FDaughterProtonPids_001", table.produceDaughterProtonPids.value, initContext);

    if (mProduceItsPurity || mProduceTpcPurity || mProduceTofPurity) {
      // assign each active species (requirePidXxx == true) to the next free slot (0-3), in
      // canonical order (PuritySpeciesName); species with requirePidXxx == false get no slot.
      const std::array<bool, PuritySpeciesLast> requirePid = {
        config.requirePidElectron.value, config.requirePidPion.value, config.requirePidKaon.value,
        config.requirePidProton.value, config.requirePidDeuteron.value, config.requirePidTriton.value, config.requirePidHelium.value};

      int nextSlot = 0;
      for (int i = 0; i < PuritySpeciesLast; i++) {
        if (!requirePid[i]) {
          continue;
        }
        if (nextSlot >= utils::PurityNSlots) {
          LOG(fatal) << "More than " << utils::PurityNSlots << " species have requirePidXxx enabled, "
                     << "but the purity tables only have " << utils::PurityNSlots << " slots. "
                     << "Disable requirePidXxx for species you don't need purity info for. Breaking...";
        }
        mPuritySlot[i] = nextSlot;
        nextSlot++;
      }

      // one bin per species (own SelectionName -> own cutculator group), plus the usual
      // trailing "All analyzed"/"All passed" pair that cutculator always skips by position.
      // BitPosition___X (unassigned species) is deliberately excluded from cutculator's
      // "neutral" category, so nothing is selectable for a species that isn't configured here.
      // Picking the one assigned bit for a species gives exactly 1<<slot -- the one-hot
      // puritySlotMask value to paste into the downstream TrackSelection, with no changes
      // needed in cutculator.py itself.
      registry->add("hPuritySlotAssignment", "Purity slot assignment", o2::framework::HistType::kTH1F, {{PuritySpeciesLast + 2, -0.5, PuritySpeciesLast + 2 - 0.5}});
      auto hSlotAssignment = registry->get<TH1>(HIST("hPuritySlotAssignment"));
      for (int i = 0; i < PuritySpeciesLast; i++) {
        std::string bitPosition = mPuritySlot[i] >= 0 ? std::to_string(mPuritySlot[i]) : "X";
        std::string value = "Not configured";
        if (mPuritySlot[i] >= 0) {
          value = "Slot ";
          value += std::to_string(mPuritySlot[i]);
        }
        std::string label = "SelectionName___";
        label += PuritySpeciesName[i];
        label += ":::MinimalCut___0:::OptionalCut___0:::BitPosition___";
        label += bitPosition;
        label += ":::Value___";
        label += value;
        hSlotAssignment->GetXaxis()->SetBinLabel(i + 1, label.c_str());
        hSlotAssignment->Fill(i, 1);
      }
      hSlotAssignment->GetXaxis()->SetBinLabel(PuritySpeciesLast + 1, "All analyzed");
      hSlotAssignment->GetXaxis()->SetBinLabel(PuritySpeciesLast + 2, "All passed");
    }

    if (mProduceTracks && mProduceLiteTracks) {
      LOG(fatal) << "FTracks and FLiteTracks are mutually exclusive -- enable only one. "
                 << "FLiteTracks is meant to replace FTracks at the producer stage (for better compression in derived data); "
                 << "use the dedicated converter task to reconstruct FTracks from FLiteTracks downstream.";
    }

    if (mProduceDaughters && !mProduceTracks) {
      LOG(fatal) << "FDaughters is enabled, but FTracks is not. FDaughters stores indices into FTracks -- enable TrackTables.produceTracks, "
                 << "or switch to FLiteDaughters if TrackTables.produceLiteTracks is enabled instead.";
    }
    if (mProduceLiteDaughters && !mProduceLiteTracks) {
      LOG(fatal) << "FLiteDaughters is enabled, but FLiteTracks is not. FLiteDaughters stores indices into FLiteTracks -- enable TrackTables.produceLiteTracks, "
                 << "or switch to FDaughters if TrackTables.produceTracks is enabled instead.";
    }
    if ((mProduceDaughterExtras || mProduceDaughterPionPids || mProduceDaughterKaonPids || mProduceDaughterProtonPids) && !mProduceDaughters && !mProduceLiteDaughters) {
      LOG(fatal) << "FDaughterExtras or FDaughterXxxPids is enabled, but neither FDaughters nor FLiteDaughters is. These tables are joined row by row with the daughter table -- "
                 << "enable TrackTables.produceDaughters or TrackTables.produceLiteDaughters.";
    }

    if (mProduceTracks && !collisionBuilder.producingCollisions()) {
      LOG(fatal) << "FTracks is enabled, but the collision builder is not producing FCols (full precision). "
                 << "FTracks stores the collision index into FCols -- enable CollisionTables.produceCollisions, "
                 << "or switch to FLiteTracks if CollisionTables.produceLiteCollisions is enabled instead.";
    }
    if (mProduceLiteTracks && !collisionBuilder.producingLiteCollisions()) {
      LOG(fatal) << "FLiteTracks is enabled, but the collision builder is not producing FLiteCols. "
                 << "FLiteTracks stores the collision index into FLiteCols -- enable CollisionTables.produceLiteCollisions, "
                 << "or switch to FTracks if CollisionTables.produceCollisions is enabled instead.";
    }

    if (mProduceTracks || mProduceLiteTracks || mProduceTrackMasks || mProduceTrackMass || mProduceTrackDcas || mProduceTrackExtras || mProduceElectronPids || mProducePionPids || mProduceKaonPids || mProduceProtonPids || mProduceDeuteronPids || mProduceTritonPids || mProduceHeliumPids || mProduceItsPurity || mProduceTpcPurity || mProduceTofPurity || mProduceDaughters || mProduceLiteDaughters || mProduceDaughterExtras || mProduceDaughterPionPids || mProduceDaughterKaonPids || mProduceDaughterProtonPids) {
      mFillAnyTable = true;
    } else {
      LOG(info) << "No tables configured, Selection object will not be configured...";
      LOG(info) << "Initialization done...";
      return;
    }
    mTrackSelection.configure(registry, config, filter);
    mTrackSelection.printSelections(static_cast<const char*>(TrackSelsName));
    LOG(info) << "Initialization done...";
  }

  template <modes::System system, typename T1, typename T2, typename T3, typename T4, typename T5>
  void fillTracks(T1 const& col, T2& collisionBuilder, T3& collisionProducts, T4 const& tracks, T5& trackProducts)
  {
    if (!mFillAnyTable) {
      return;
    }
    for (const auto& track : tracks) {
      if (!mTrackSelection.checkFilters(track)) {
        continue;
      }
      mTrackSelection.applySelections(track);
      if (!mTrackSelection.passesAllRequiredSelections()) {
        continue;
      }

      collisionBuilder.template fillCollision<system>(collisionProducts, col);
      this->fillTrack<modes::Track::kTrack>(track, trackProducts, collisionBuilder);
    }
  }

  template <modes::Track type, typename T1, typename T2, typename T3>
  bool fillTrack(T1 const& track, T2& trackProducts, T3& collisionBuilder)
  {
    return this->template fillTrack<type>(track, trackProducts, collisionBuilder, [] {});
  }

  /// onNewTrack() is called exactly once for every new track row, e.g. to write the matching FTrackLabels row in mc
  /// processing, which keeps the label table joinable with the track table
  template <modes::Track type, typename T1, typename T2, typename T3, typename F>
  bool fillTrack(T1 const& track, T2& trackProducts, T3& collisionBuilder, F const& onNewTrack)
  {
    if (!mProduceTracks && !mProduceLiteTracks) {
      return false;
    }
    // daughters of composite particles go to the daughter table, so an existing entry here means the
    // track is associated with more than one collision and was already filled for an earlier one.
    // Keep the earlier row rather than writing a duplicate; its mask reflects the collision that filled it first.
    if (utils::getIndex(track.globalIndex(), indexMap)) {
      LOG(warn) << "Track " << track.globalIndex() << " was already filled under another collision it is associated with; "
                << "skipping the duplicate fill. Its mask reflects whichever fill happened first, not necessarily this collision's selection.";
      return false;
    }
    int64_t lastIndex = 0;
    if (mProduceTracks) {
      trackProducts.producedTracks(collisionBuilder.collisionIndex(),
                                   track.pt() * track.sign(),
                                   track.eta(),
                                   track.phi());
      lastIndex = trackProducts.producedTracks.lastIndex();
    }

    if (mProduceLiteTracks) {
      trackProducts.producedLiteTracks(collisionBuilder.collisionIndex(),
                                       o2::aod::femtobase::lite::binSignedPt(track.pt() * track.sign()),
                                       o2::aod::femtobase::lite::binEta(track.eta()),
                                       o2::aod::femtobase::lite::binPhi(track.phi()));
      lastIndex = trackProducts.producedLiteTracks.lastIndex();
    }
    indexMap.emplace(track.globalIndex(), lastIndex);
    onNewTrack();

    if (mProduceTrackMasks) {
      trackProducts.producedTrackMasks(mTrackSelection.getBitmask());
    }
    if (mProduceTrackMass) {
      trackProducts.producedTrackMass(track.mass()); // default value if track has no TOF signal is -999
    }
    if (mProduceTrackDcas) {
      trackProducts.producedTrackDcas(track.dcaXY(), track.dcaZ());
    }
    if (mProduceTrackExtras) {
      trackProducts.producedTrackExtras(track.isPVContributor(),
                                        track.itsNCls(),
                                        track.itsNClsInnerBarrel(),
                                        track.itsChi2NCl(),
                                        track.itsClusterSizes(),
                                        track.tpcSignal(),
                                        track.tpcInnerParam(),
                                        track.tpcNClsFound(),
                                        track.tpcNClsCrossedRows(),
                                        track.tpcNClsShared(),
                                        track.beta(),
                                        track.tpcChi2NCl(),
                                        track.detectorMap(),
                                        // daughters of composite particles are stored in FDaughters, so the track table only has selected tracks (kTrack).
                                        // fillType is kept for derived data from before, where daughter-only rows exist (see isDaughterOnly()).
                                        static_cast<datatypes::TrackType>(type));
    }
    if (mProduceElectronPids) {
      float itsEl = 0.f;
      if constexpr (utils::HasItsNSigma<T1>) {
        itsEl = track.itsNSigmaEl();
      }
      trackProducts.producedElectronPids(itsEl, track.tpcNSigmaEl(), track.tofNSigmaEl());
    }
    if (mProducePionPids) {
      float itsPi = 0.f;
      if constexpr (utils::HasItsNSigma<T1>) {
        itsPi = track.itsNSigmaPi();
      }
      trackProducts.producedPionPids(itsPi, track.tpcNSigmaPi(), track.tofNSigmaPi());
    }
    if (mProduceKaonPids) {
      float itsKa = 0.f;
      if constexpr (utils::HasItsNSigma<T1>) {
        itsKa = track.itsNSigmaKa();
      }
      trackProducts.producedKaonPids(itsKa, track.tpcNSigmaKa(), track.tofNSigmaKa());
    }
    if (mProduceProtonPids) {
      float itsPr = 0.f;
      if constexpr (utils::HasItsNSigma<T1>) {
        itsPr = track.itsNSigmaPr();
      }
      trackProducts.producedProtonPids(itsPr, track.tpcNSigmaPr(), track.tofNSigmaPr());
    }
    if (mProduceDeuteronPids) {
      float itsDe = 0.f;
      if constexpr (utils::HasItsNSigma<T1>) {
        itsDe = track.itsNSigmaDe();
      }
      trackProducts.producedDeuteronPids(itsDe, track.tpcNSigmaDe(), track.tofNSigmaDe());
    }
    if (mProduceTritonPids) {
      float itsTr = 0.f;
      if constexpr (utils::HasItsNSigma<T1>) {
        itsTr = track.itsNSigmaTr();
      }
      trackProducts.producedTritonPids(itsTr, track.tpcNSigmaTr(), track.tofNSigmaTr());
    }
    if (mProduceHeliumPids) {
      float itsHe = 0.f;
      if constexpr (utils::HasItsNSigma<T1>) {
        itsHe = track.itsNSigmaHe();
      }
      trackProducts.producedHeliumPids(itsHe, track.tpcNSigmaHe(), track.tofNSigmaHe());
    }
    if (mProduceItsPurity || mProduceTpcPurity || mProduceTofPurity) {
      // raw nSigma per species, same values already used for the FXxxPids blocks above --
      // unused slots (species without a requirePidXxx flag, or not covered by this track
      // type) stay at the 0 placeholder, same contract as the missing-Tof case
      std::array<float, PuritySpeciesLast> itsNSigma = {0.f, 0.f, 0.f, 0.f, 0.f, 0.f, 0.f};
      std::array<float, PuritySpeciesLast> tpcNSigma = {track.tpcNSigmaEl(), track.tpcNSigmaPi(), track.tpcNSigmaKa(), track.tpcNSigmaPr(), track.tpcNSigmaDe(), track.tpcNSigmaTr(), track.tpcNSigmaHe()};
      std::array<float, PuritySpeciesLast> tofNSigma = {track.tofNSigmaEl(), track.tofNSigmaPi(), track.tofNSigmaKa(), track.tofNSigmaPr(), track.tofNSigmaDe(), track.tofNSigmaTr(), track.tofNSigmaHe()};

      if constexpr (utils::HasItsNSigma<T1>) {
        itsNSigma = {track.itsNSigmaEl(), track.itsNSigmaPi(), track.itsNSigmaKa(), track.itsNSigmaPr(), track.itsNSigmaDe(), track.itsNSigmaTr(), track.itsNSigmaHe()};
      }

      std::array<float, utils::PurityNSlots> itsSlots = {0.f, 0.f, 0.f, 0.f};
      std::array<float, utils::PurityNSlots> tpcSlots = {0.f, 0.f, 0.f, 0.f};
      std::array<float, utils::PurityNSlots> tofSlots = {0.f, 0.f, 0.f, 0.f};
      bool hasTof = track.hasTOF();
      for (int i = 0; i < PuritySpeciesLast; i++) {
        if (mPuritySlot[i] < 0) {
          continue;
        }
        itsSlots[mPuritySlot[i]] = itsNSigma[i];
        tpcSlots[mPuritySlot[i]] = tpcNSigma[i];
        tofSlots[mPuritySlot[i]] = hasTof ? tofNSigma[i] : 0.f; // PurityHasTof is the gate; 0 here is just a placeholder
      }

      if (mProduceItsPurity) {
        trackProducts.producedItsPurity(utils::packPurityNSigma4(itsSlots[0], itsSlots[1], itsSlots[2], itsSlots[3], o2::aod::femtotracks::NSigmaPurityMagMin, o2::aod::femtotracks::NSigmaPurityMagMax));
      }
      if (mProduceTpcPurity) {
        trackProducts.producedTpcPurity(utils::packPurityNSigma4(tpcSlots[0], tpcSlots[1], tpcSlots[2], tpcSlots[3], o2::aod::femtotracks::NSigmaPurityMagMin, o2::aod::femtotracks::NSigmaPurityMagMax));
      }
      if (mProduceTofPurity) {
        trackProducts.producedTofPurity(utils::packPurityNSigma4(tofSlots[0], tofSlots[1], tofSlots[2], tofSlots[3], o2::aod::femtotracks::NSigmaPurityMagMin, o2::aod::femtotracks::NSigmaPurityMagMax), hasTof);
      }
    }
    return true;
  }

  template <modes::System system, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10>
  void fillMcTracks(T1 const& col, T2& collisionBuilder, T3& collisionProducts, T4 const& mcCols, T5 const& tracks, T6 const& tracksWithItsPid, T7& trackProducts, T8 const& mcParticles, T9& mcBuilder, T10& mcProducts)
  {
    if (!mFillAnyTable) {
      return;
    }
    for (const auto& trackWithItsPid : tracksWithItsPid) {
      if (!mTrackSelection.checkFilters(trackWithItsPid)) {
        continue;
      }
      mTrackSelection.applySelections(trackWithItsPid);
      if (!mTrackSelection.passesAllRequiredSelections()) {
        continue;
      }
      collisionBuilder.template fillMcCollision<system>(collisionProducts, col, mcCols, mcProducts, mcBuilder);
      // get track from the track table so we can dereference mc particle properly
      auto track = tracks.iteratorAt(trackWithItsPid.index());
      this->template fillMcTrack<system, modes::Track::kTrack>(track, trackWithItsPid, trackProducts, mcCols, collisionBuilder, mcParticles, mcBuilder, mcProducts);
    }
  }

  template <modes::System system, modes::Track trackType, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8>
  bool fillMcTrack(T1 const& track, T2 const& trackWithItsPid, T3& trackProducts, T4 const& mcCols, T5& collisionBuilder, T6 const& mcParticles, T7& mcBuilder, T8& mcProducts)
  {
    // the label is written together with the track row, so FTrackLabels stays joinable with the track table
    return this->template fillTrack<trackType>(trackWithItsPid, trackProducts, collisionBuilder,
                                               [&] { mcBuilder.template fillMcTrackWithLabel<system>(track, mcParticles, mcCols, mcProducts); });
  }

  /// register a daughter of a composite particle in the daughter table and return its row
  /// each track is stored only once per dataframe, so candidates sharing a daughter point to the same row.
  /// The row stores the index of the track in the track table if the track was stored there as a
  /// (primary) track before, otherwise -1.
  /// onNewDaughter(daughter) is called exactly once for every new daughter row, e.g. to write the matching
  /// FDaughterLabels row in mc processing, which keeps the label table joinable with the daughter table
  template <typename T1, typename T2>
  int64_t getDaughterRow(T1 const& daughter, T2& trackProducts)
  {
    return this->getDaughterRow(daughter, trackProducts, [](auto const& /*dau*/) {});
  }

  template <typename T1, typename T2, typename F>
  int64_t getDaughterRow(T1 const& daughter, T2& trackProducts, F const& onNewDaughter)
  {
    auto result = utils::getIndex(daughter.globalIndex(), mDaughterIndexMap);
    if (result) {
      return result.value();
    }
    // the index of the daughter in the track table is only known once all tracks of the dataframe are stored (a track
    // can be stored in a collision processed after the one of the candidate, e.g. for candidates assigned to several
    // collisions), so the row is only reserved here and written in flushDaughters()
    int64_t row = -1;
    if (mProduceDaughters || mProduceLiteDaughters) {
      row = static_cast<int64_t>(mPendingDaughterTracks.size());
      mPendingDaughterTracks.push_back(daughter.globalIndex());
    }
    if (mProduceDaughterExtras) {
      trackProducts.producedDaughterExtras(daughter.isPVContributor(),
                                           daughter.itsNCls(),
                                           daughter.itsNClsInnerBarrel(),
                                           daughter.itsChi2NCl(),
                                           daughter.itsClusterSizes(),
                                           daughter.tpcSignal(),
                                           daughter.tpcInnerParam(),
                                           daughter.tpcNClsFound(),
                                           daughter.tpcNClsCrossedRows(),
                                           daughter.tpcNClsShared(),
                                           daughter.tpcChi2NCl(),
                                           daughter.detectorMap());
    }
    if (mProduceDaughterPionPids) {
      trackProducts.producedDaughterPionPids(daughter.tpcNSigmaPi());
    }
    if (mProduceDaughterKaonPids) {
      trackProducts.producedDaughterKaonPids(daughter.tpcNSigmaKa());
    }
    if (mProduceDaughterProtonPids) {
      trackProducts.producedDaughterProtonPids(daughter.tpcNSigmaPr());
    }
    if (mProduceDaughters || mProduceLiteDaughters) {
      onNewDaughter(daughter);
    }
    mDaughterIndexMap.emplace(daughter.globalIndex(), row);
    return row;
  }

  /// write the daughter rows of the dataframe, call once at the end of every process function (after all tracks are
  /// stored). The rows are written in the order they were reserved in getDaughterRow(), the daughter extras and pids
  /// written there are in the same order, so the tables stay joinable
  template <typename T>
  void flushDaughters(T& trackProducts)
  {
    for (auto const& globalIndex : mPendingDaughterTracks) {
      const int64_t trackIndex = utils::getIndex(globalIndex, indexMap).value_or(-1);
      if (mProduceDaughters) {
        trackProducts.producedDaughters(trackIndex);
      }
      if (mProduceLiteDaughters) {
        trackProducts.producedLiteDaughters(trackIndex);
      }
    }
    mPendingDaughterTracks.clear();
  }

  [[nodiscard]] bool fillAnyTable() const { return mFillAnyTable; }
  [[nodiscard]] bool isPassThrough() const { return mTrackSelection.isPassThrough(); }
  [[nodiscard]] bool producingDaughters() const { return mProduceDaughters; }
  [[nodiscard]] bool producingLiteDaughters() const { return mProduceLiteDaughters; }
  [[nodiscard]] bool producingDaughterExtras() const { return mProduceDaughterExtras; }
  [[nodiscard]] bool producingTracks() const { return mProduceTracks; }
  [[nodiscard]] bool producingLiteTracks() const { return mProduceLiteTracks; }
  [[nodiscard]] bool producingTrackExtras() const { return mProduceTrackExtras; }

  template <typename T>
  void reset(T const& tracks)
  {
    if (!mPendingDaughterTracks.empty()) {
      LOG(fatal) << "The daughters of the previous dataframe were not written, flushDaughters() has to be called at the end of every process function. Breaking...";
    }
    indexMap.clear();
    indexMap.reserve(tracks.size());
    // daughters are a subset of all tracks of the dataframe
    mDaughterIndexMap.clear();
    mDaughterIndexMap.reserve(tracks.size());
    if (mProduceDaughters || mProduceLiteDaughters) {
      mPendingDaughterTracks.reserve(tracks.size()); // emptied by flushDaughters(), keeps its capacity
    }
  };

 private:
  TrackSelection<SelectionHistName, FilterHistName> mTrackSelection;
  bool mFillAnyTable = false;
  bool mProduceTracks = false;
  bool mProduceLiteTracks = false;
  bool mProduceTrackMasks = false;
  bool mProduceTrackMass = false;
  bool mProduceTrackDcas = false;
  bool mProduceTrackExtras = false;
  bool mProduceElectronPids = false;
  bool mProducePionPids = false;
  bool mProduceKaonPids = false;
  bool mProduceProtonPids = false;
  bool mProduceDeuteronPids = false;
  bool mProduceTritonPids = false;
  bool mProduceHeliumPids = false;
  bool mProduceItsPurity = false;
  bool mProduceTpcPurity = false;
  bool mProduceTofPurity = false;
  bool mProduceDaughters = false;
  bool mProduceLiteDaughters = false;
  bool mProduceDaughterExtras = false;
  bool mProduceDaughterPionPids = false;
  bool mProduceDaughterKaonPids = false;
  bool mProduceDaughterProtonPids = false;

  // canonical species order for purity slot assignment -- fixed, not configurable (see
  // init() for how requirePidXxx flags map onto slots 0-3)
  static constexpr int PuritySpeciesLast = 7;
  static constexpr std::array<const char*, PuritySpeciesLast> PuritySpeciesName = {"Electron", "Pion", "Kaon", "Proton", "Deuteron", "Triton", "Helium"};
  // mPuritySlot[i] = assigned slot (0-3) for species i (PuritySpeciesName order), or -1 if not assigned
  std::array<int, PuritySpeciesLast> mPuritySlot = {-1, -1, -1, -1, -1, -1, -1};

  std::unordered_map<int64_t, int64_t> indexMap;          // track table rows of tracks stored as tracks
  std::unordered_map<int64_t, int64_t> mDaughterIndexMap; // daughter table rows of tracks stored as daughters
  std::vector<int64_t> mPendingDaughterTracks;            // global track index of every reserved daughter row, see flushDaughters()
};

struct TrackBuilderDerivedToDerivedProducts : o2::framework::ProducesGroup {
  o2::framework::Produces<o2::aod::StoredFTracks> producedTracks;
  o2::framework::Produces<o2::aod::StoredFTrackMasks> producedTrackMasks;
  o2::framework::Produces<o2::aod::StoredFTrackMass> producedTrackMass;
  // purity/fraction, copied through if the input track type has them joined (same
  // compile-time-detected, opt-in-by-type pattern as producedTrackMass above)
  o2::framework::Produces<o2::aod::StoredFItsPurity> producedItsPurity;
  o2::framework::Produces<o2::aod::StoredFTpcPurity> producedTpcPurity;
  o2::framework::Produces<o2::aod::StoredFTofPurity> producedTofPurity;
  o2::framework::Produces<o2::aod::StoredFTrackDcas> producedTrackDcas;
  o2::framework::Produces<o2::aod::StoredFDaughters> producedDaughters;
};

struct ConfTrackTablesDerivedToDerived : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("TrackTables");
  o2::framework::Configurable<int> limitTrack1{"limitTrack1", 1, "Require at least this many tracks of type 1 in the collision. Set to 0 to skip this track species entirely (not written to output)."};
  o2::framework::Configurable<int> limitTrack2{"limitTrack2", 1, "Require at least this many tracks of type 2 in the collision. Set to 0 to skip this track species entirely (not written to output)."};
};

class TrackBuilderDerivedToDerived
{
 public:
  template <typename T>
  void init(T& config)
  {
    mLimitTrack1 = config.limitTrack1.value;
    mLimitTrack2 = config.limitTrack2.value;

    if (mLimitTrack1 < 0 || mLimitTrack2 < 0) {
      LOG(fatal) << "Track limits must be non-negative (got " << mLimitTrack1 << " and " << mLimitTrack2 << "). Breaking...";
    }
    if (mLimitTrack1 == 0 && mLimitTrack2 == 0) {
      LOG(fatal) << "Both track limits are 0. Breaking...";
    }
  }

  template <typename T1, typename T2, typename T3, typename T4, typename T5>
  bool collisionHasTooFewTracks(T1 const& col, T2 const& /*tracks*/, T3& partitionTrack1, T4& partitionTrack2, T5& cache) const
  {
    bool tooFew1 = false;
    if (mLimitTrack1 > 0) {
      auto slice1 = partitionTrack1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
      tooFew1 = slice1.size() < static_cast<int64_t>(mLimitTrack1);
    }
    bool tooFew2 = false;
    if (mLimitTrack2 > 0) {
      auto slice2 = partitionTrack2->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
      tooFew2 = slice2.size() < static_cast<int64_t>(mLimitTrack2);
    }
    return tooFew1 || tooFew2;
  }

  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7>
  void processTracks(T1& col, T2& /*trackTable*/, T3& partitionTrack1, T4& partitionTrack2, T5& cache, T6& newTrackTable, T7& newCollisionTable)
  {
    if (mLimitTrack1 > 0) {
      auto trackSlice1 = partitionTrack1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
      for (auto const& track : trackSlice1) {
        this->fillTrack(track, newTrackTable, newCollisionTable);
      }
    }

    if (mLimitTrack2 > 0) {
      auto trackSlice2 = partitionTrack2->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
      for (auto const& track : trackSlice2) {
        this->fillTrack(track, newTrackTable, newCollisionTable);
      }
    }
  }

  /// Fill a track into the output table, or return its index if it was already filled.
  /// \return index of the track in the produced track table
  template <typename T1, typename T2, typename T3>
  int64_t fillTrack(T1 const& track, T2& trackProducts, T3& collisionProducts)
  {
    return this->fillTrack(track, trackProducts, collisionProducts, [] {});
  }

  /// onNewTrack() is called exactly once for every new track row, e.g. to copy its FTrackLabels row in mc processing
  template <typename T1, typename T2, typename T3, typename F>
  int64_t fillTrack(T1 const& track, T2& trackProducts, T3& collisionProducts, F const& onNewTrack)
  {
    auto index = utils::getIndex(track.globalIndex(), indexMap);
    if (index) { // protect against double filling
      return index.value();
    }

    trackProducts.producedTracks(collisionProducts.producedCollision.lastIndex(),
                                 track.signedPt(),
                                 track.eta(),
                                 track.phi());
    trackProducts.producedTrackMasks(track.mask());
    if constexpr (utils::HasMass<T1>) {
      trackProducts.producedTrackMass(track.mass());
    }
    if constexpr (requires(T1 t) { t.itsPackedNSigma(); }) {
      trackProducts.producedItsPurity(track.itsPackedNSigma());
      trackProducts.producedTpcPurity(track.tpcPackedNSigma());
      trackProducts.producedTofPurity(track.tofPackedNSigma(), track.purityHasTof());
    }
    if constexpr (utils::HasDca<T1>) {
      trackProducts.producedTrackDcas(track.dcaXY(), track.dcaZ());
    }

    const int64_t idx = trackProducts.producedTracks.lastIndex();
    indexMap.emplace(track.globalIndex(), idx);
    onNewTrack();
    return idx;
  }

  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10>
  void processTracksWithMc(T1& col, T2& /*trackTable*/, T3& partitionTrack1, T4& partitionTrack2, T5& cache,
                           T6& newTrackTable, T7& newCollisionTable,
                           T8& mcBuilder, T9 const& mcCols, T10 const& mcParticles, auto& mcProducts)
  {
    if (mLimitTrack1 > 0) {
      auto trackSlice1 = partitionTrack1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
      for (auto const& track : trackSlice1) {
        this->fillTrackWithMcLabel(track, newTrackTable, newCollisionTable, mcBuilder, mcCols, mcParticles, mcProducts);
      }
    }
    if (mLimitTrack2 > 0) {
      auto trackSlice2 = partitionTrack2->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
      for (auto const& track : trackSlice2) {
        this->fillTrackWithMcLabel(track, newTrackTable, newCollisionTable, mcBuilder, mcCols, mcParticles, mcProducts);
      }
    }
  }

  /// Same as fillTrack, but writes the matching FTrackLabels row together with every new track row, so a track
  /// selected by both partitions produces exactly one track row and exactly one label row.
  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7>
  int64_t fillTrackWithMcLabel(T1 const& track, T2& trackProducts, T3& collisionProducts,
                               T4& mcBuilder, T5 const& mcCols, T6 const& mcParticles, T7& mcProducts)
  {
    return this->fillTrack(track, trackProducts, collisionProducts, [&] { mcBuilder.fillTrackWithLabel(track, mcCols, mcParticles, mcProducts); });
  }

  template <typename T1, typename T2, typename T3>
  int64_t getDaughterIndex(const T1& daughter, T2& trackProducts, T3& collisionProducts)
  {
    return this->fillTrack(daughter, trackProducts, collisionProducts);
  }

  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7>
  int64_t getDaughterIndex(const T1& daughter, T2& trackProducts, T3& collisionProducts,
                           T4& mcBuilder, T5 const& mcCols, T6 const& mcParticles, T7& mcProducts)
  {
    return this->fillTrackWithMcLabel(daughter, trackProducts, collisionProducts, mcBuilder, mcCols, mcParticles, mcProducts);
  }

  /// copy a daughter of a composite particle to the new daughter table, once per daughter row.
  /// The index into the track table is translated to the new track table (-1 if the track is not copied as a track).
  /// The track can be copied in a collision processed after the one of the candidate, so the row is only reserved here
  /// and written in flushDaughters(), once all tracks of the dataframe are copied.
  /// onNewDaughter(daughter) is called exactly once for every new daughter row with the old daughter row,
  /// e.g. to copy its FDaughterLabels row in mc processing (in the order of the daughter rows)
  template <typename T1, typename T2>
  int64_t getDaughterRow(int64_t daughterId, T1 const& daughterTable, T2& trackProducts)
  {
    return this->getDaughterRow(daughterId, daughterTable, trackProducts, [](auto const& /*dau*/) {});
  }

  template <typename T1, typename T2, typename F>
  int64_t getDaughterRow(int64_t daughterId, T1 const& daughterTable, T2& /*trackProducts*/, F const& onNewDaughter)
  {
    auto result = utils::getIndex(daughterId, mDaughterIndexMap);
    if (result) {
      return result.value();
    }
    auto daughter = daughterTable.rawIteratorAt(daughterId - daughterTable.offset());
    const auto row = static_cast<int64_t>(mPendingDaughterTracks.size());
    mPendingDaughterTracks.push_back(daughter.has_track() ? daughter.trackId() : -1);
    onNewDaughter(daughter);
    mDaughterIndexMap.emplace(daughterId, row);
    return row;
  }

  /// write the daughter rows of the dataframe, call once at the end of every process function (after all tracks are
  /// copied). The rows are written in the order they were reserved in getDaughterRow()
  template <typename T>
  void flushDaughters(T& trackProducts)
  {
    for (auto const& oldTrackIndex : mPendingDaughterTracks) {
      const int64_t trackIndex = oldTrackIndex >= 0 ? utils::getIndex(oldTrackIndex, indexMap).value_or(-1) : -1;
      trackProducts.producedDaughters(trackIndex);
    }
    mPendingDaughterTracks.clear();
  }

  template <typename T>
  void reset(T const& tracks)
  {
    if (!mPendingDaughterTracks.empty()) {
      LOG(fatal) << "The daughters of the previous dataframe were not written, flushDaughters() has to be called at the end of every process function. Breaking...";
    }
    indexMap.clear();
    indexMap.reserve(tracks.size());
    mDaughterIndexMap.clear();
  }

  /// reset for dataframes with composite particles: the daughter map holds at most one entry per daughter row
  template <typename T1, typename T2>
  void reset(T1 const& tracks, T2 const& daughters)
  {
    this->reset(tracks);
    mDaughterIndexMap.reserve(daughters.size());
    mPendingDaughterTracks.reserve(daughters.size()); // emptied by flushDaughters(), keeps its capacity
  }

 private:
  int mLimitTrack1 = 0;
  int mLimitTrack2 = 0;

  std::unordered_map<int64_t, int64_t> indexMap;          // old track index -> new track index (tracks and resonance daughters)
  std::unordered_map<int64_t, int64_t> mDaughterIndexMap; // old daughter row -> new daughter row
  std::vector<int64_t> mPendingDaughterTracks;            // old track index of every reserved daughter row (-1: none), see flushDaughters()
};
} // namespace o2::analysis::femto::trackbuilder

#endif // PWGCF_FEMTO_CORE_TRACKBUILDER_H_
