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

/// \file kinkBuilder.h
/// \brief kink builder
/// \author Anton Riedel, TU München, anton.riedel@cern.ch
/// \author Henrik Fribert, TU München, henrik.fribert@cern.ch

#ifndef PWGCF_FEMTO_CORE_KINKBUILDER_H_
#define PWGCF_FEMTO_CORE_KINKBUILDER_H_

#include "PWGCF/Femto/Core/baseSelection.h"
#include "PWGCF/Femto/Core/dataTypes.h"
#include "PWGCF/Femto/Core/decayKinematics.h"
#include "PWGCF/Femto/Core/femtoUtils.h"
#include "PWGCF/Femto/Core/modes.h"
#include "PWGCF/Femto/Core/selectionContainer.h"
#include "PWGCF/Femto/DataModel/FemtoTables.h"

#include "Common/Core/RecoDecay.h"

#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/Logger.h>
#include <GPU/GPUROOTCartesianFwd.h>
#include <ReconstructionDataFormats/Track.h>

#include <TH1.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

namespace o2::analysis::femto::kinkbuilder
{
// filters applied in the producer task
struct ConfKinkFilters : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("KinkFilters");
  o2::framework::Configurable<float> ptMin{"ptMin", 0.f, "Minimum pT"};
  o2::framework::Configurable<float> ptMax{"ptMax", 99.f, "Maximum pT"};
  o2::framework::Configurable<float> etaMin{"etaMin", -10.f, "Minimum eta"};
  o2::framework::Configurable<float> etaMax{"etaMax", 10.f, "Maximum eta"};
  o2::framework::Configurable<float> phiMin{"phiMin", 0.f, "Minimum phi"};
  o2::framework::Configurable<float> phiMax{"phiMax", 1.f * o2::constants::math::TwoPI, "Maximum phi"};
  o2::framework::Configurable<float> massMinSigma{"massMinSigma", 1.1f, "Minimum mass for Sigma hypothesis"};
  o2::framework::Configurable<float> massMaxSigma{"massMaxSigma", 1.3f, "Maximum mass for Sigma hypothesis"};
  o2::framework::Configurable<float> massMinSigmaPlus{"massMinSigmaPlus", 1.1f, "Minimum mass for SigmaPlus hypothesis"};
  o2::framework::Configurable<float> massMaxSigmaPlus{"massMaxSigmaPlus", 1.3f, "Maximum mass for SigmaPlus hypothesis"};
  o2::framework::Configurable<float> massMinSigmaPlusPcm{"massMinSigmaPlusPcm", 1.1f, "Minimum mass for SigmaPlus (PCM) hypothesis"};
  o2::framework::Configurable<float> massMaxSigmaPlusPcm{"massMaxSigmaPlusPcm", 1.3f, "Maximum mass for SigmaPlus (PCM) hypothesis"};
  o2::framework::Configurable<float> mlScoreMinSigmaPlusPcm{"mlScoreMinSigmaPlusPcm", -1.f, "Minimum BDT score for SigmaPlus (PCM) (-1: no cut)"};
  o2::framework::Configurable<bool> sigmaPlusPcmMomCorr{"sigmaPlusPcmMomCorr", true, "PCM SigmaPlus: pT, eta, phi from the corrected momentum of the sigmaplusbuilder (PxSigmaPlusCorr...) where available; the mass stays the one with only the pi0 constraint"};
};

// selections bits for all kinks
// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define KINK_DEFAULT_BITS                                                                                                                                 \
  o2::framework::Configurable<bool> passThrough{"passThrough", false, "If true, all Kinks are passed through. Bits for all selections are stored."};      \
  o2::framework::Configurable<std::vector<float>> kinkTopoDcaMax{"kinkTopoDcaMax", {2.0f}, "Maximum kink topological DCA"};                               \
  o2::framework::Configurable<std::vector<float>> transRadMin{"transRadMin", {19.6f}, "Minimum transverse radius (cm)"};                                  \
  o2::framework::Configurable<std::vector<float>> transRadMax{"transRadMax", {100.f}, "Maximum transverse radius (cm)"};                                  \
  o2::framework::Configurable<std::vector<float>> dauAbsEtaMax{"dauAbsEtaMax", {1.0f}, "Maximum absolute pseudorapidity for daughter track"};             \
  o2::framework::Configurable<std::vector<float>> dauDcaPvMin{"dauDcaPvMin", {0.1f}, "Minimum DCA of daughter from primary vertex (cm)"};                 \
  o2::framework::Configurable<std::vector<float>> mothDcaPvMax{"mothDcaPvMax", {1.0f}, "Maximum DCA of mother from primary vertex (cm)"};                 \
  o2::framework::Configurable<std::vector<float>> qtAPMin{"qtAPMin", {0.15f}, "Minimum qT_AP for Sigma candidates"};                                      \
  o2::framework::Configurable<std::vector<float>> qtAPMax{"qtAPMax", {0.2f}, "Maximum qT_AP for Sigma candidates"};                                       \
  o2::framework::Configurable<std::vector<float>> cosPointingAngleMin{"cosPointingAngleMin", {0.0f}, "Minimum cosine of pointing angle"};                 \
  o2::framework::Configurable<std::vector<float>> ptOriginalMin{"ptOriginalMin", {1.2f}, "Minimum original (not recalculated) pT of the mother (GeV/c)"}; \
  o2::framework::Configurable<std::vector<float>> ptOriginalMax{"ptOriginalMax", {10.f}, "Maximum original (not recalculated) pT of the mother (GeV/c)"};

// derived selection bits for sigma
struct ConfSigmaBits : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("SigmaBits");
  KINK_DEFAULT_BITS
  o2::framework::Configurable<std::vector<float>> alphaAPMin{"alphaAPMin", {-1.0f}, "Minimum Alpha_AP for Sigma candidates"};
  o2::framework::Configurable<std::vector<float>> alphaAPMax{"alphaAPMax", {0.0f}, "Maximum Alpha_AP for Sigma candidates"};
  o2::framework::Configurable<std::vector<float>> chaDauTpcPion{"chaDauTpcPion", {5.f}, "Maximum |nsigma_Pion| TPC for charged daughter tracks"};
};

// derived selection bits for sigma plus
struct ConfSigmaPlusBits : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("SigmaPlusBits");
  KINK_DEFAULT_BITS
  o2::framework::Configurable<std::vector<float>> alphaAPMin{"alphaAPMin", {0.0f}, "Minimum Alpha_AP for SigmaPlus candidates"};
  o2::framework::Configurable<std::vector<float>> alphaAPMax{"alphaAPMax", {1.0f}, "Maximum Alpha_AP for SigmaPlus candidates"};
  o2::framework::Configurable<std::vector<float>> chaDauTpcProton{"chaDauTpcProton", {5.f}, "Maximum |nsigma_Proton| TPC for charged daughter tracks"};
  o2::framework::Configurable<std::vector<float>> chaDauTofProton{"chaDauTofProton", {}, "Maximum |nsigma_Proton| TOF for charged daughter tracks"};
  o2::framework::Configurable<bool> requireTof{"requireTof", false, "If true, the TOF PID cut is mandatory. For daughters with a TOF signal, the candidate is rejected on failure. For daughters without a TOF signal, the candidate is rejected unless keepTracksWithoutTof is true"};
  o2::framework::Configurable<bool> keepTracksWithoutTof{"keepTracksWithoutTof", true, "If true, daughters without a TOF signal pass the TOF PID cut unconditionally, overriding requireTof. If false, daughters without a TOF signal fail the TOF cut (and are rejected if requireTof is true)"};
};

#undef KINK_DEFAULT_BITS

// selection bits for sigma plus reconstructed with a PCM photon
struct ConfSigmaPlusPcmBits : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("SigmaPlusPcmBits");
  o2::framework::Configurable<bool> passThrough{"passThrough", false, "If true, all SigmaPlusPcm are passed through. Bits for all selections are stored."};
  o2::framework::Configurable<std::vector<float>> flightDirTiltMax{"flightDirTiltMax", {0.05f, 0.02f, 0.01f, 0.001f}, "Maximum tilt of the flight direction (rad); the builder tilts in 5 mrad steps, 0.001: measured direction, no tilt"};
  o2::framework::Configurable<std::vector<float>> chaDauTpcProton{"chaDauTpcProton", {3.f}, "Maximum |nsigma_Proton| TPC for charged daughter tracks"};
  o2::framework::Configurable<std::vector<float>> chaDauTofProton{"chaDauTofProton", {}, "Maximum |nsigma_Proton| TOF for charged daughter tracks"};
  o2::framework::Configurable<bool> requireTof{"requireTof", false, "If true, the TOF PID cut is mandatory. For daughters with a TOF signal, the candidate is rejected on failure. For daughters without a TOF signal, the candidate is rejected unless keepTracksWithoutTof is true"};
  o2::framework::Configurable<bool> keepTracksWithoutTof{"keepTracksWithoutTof", true, "If true, daughters without a TOF signal pass the TOF PID cut unconditionally, overriding requireTof. If false, daughters without a TOF signal fail the TOF cut (and are rejected if requireTof is true)"};
};

// base selection for analysis task for kinks
// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define KINK_DEFAULT_SELECTIONS(defaultMassMin, defaultMassMax, defaultPdgCode)                                          \
  o2::framework::Configurable<int> pdgCodeAbs{"pdgCodeAbs", (defaultPdgCode), "PDG code. Select antiparticle via sign"}; \
  o2::framework::Configurable<float> ptMin{"ptMin", 0.f, "Minimum pT"};                                                  \
  o2::framework::Configurable<float> ptMax{"ptMax", 999.f, "Maximum pT"};                                                \
  o2::framework::Configurable<float> etaMin{"etaMin", -10.f, "Minimum eta"};                                             \
  o2::framework::Configurable<float> etaMax{"etaMax", 10.f, "Maximum eta"};                                              \
  o2::framework::Configurable<float> phiMin{"phiMin", 0.f, "Minimum phi"};                                               \
  o2::framework::Configurable<float> phiMax{"phiMax", 1.f * o2::constants::math::TwoPI, "Maximum phi"};                  \
  o2::framework::Configurable<float> massMin{"massMin", (defaultMassMin), "Minimum invariant mass"};                     \
  o2::framework::Configurable<float> massMax{"massMax", (defaultMassMax), "Maximum invariant mass"};                     \
  o2::framework::Configurable<o2::analysis::femto::datatypes::KinkMaskType> mask{"mask", 0x0, "Bitmask for kink selection"};

// base selection for analysis task for sigmas
template <auto& Prefix>
struct ConfSigmaSelection : o2::framework::ConfigurableGroup {
  std::string prefix = Prefix;
  KINK_DEFAULT_SELECTIONS(1.1, 1.3, 3112)
  o2::framework::Configurable<int> sign{"sign", -1, "Sign of the Sigma mother track (e.g. -1 for Sigma- or +1 for AntiSigma-)"};
};

// base selection for analysis task for sigma plus
template <auto& Prefix>
struct ConfSigmaPlusSelection : o2::framework::ConfigurableGroup {
  std::string prefix = Prefix;
  KINK_DEFAULT_SELECTIONS(1.1, 1.3, 3222)
  o2::framework::Configurable<int> sign{"sign", 1, "Sign of the Sigma mother track (e.g. +1 for Sigma+ or -1 for AntiSigma+)"};
};

// base selection for analysis task for sigma plus reconstructed with a PCM photon
template <auto& Prefix>
struct ConfSigmaPlusPcmSelection : o2::framework::ConfigurableGroup {
  std::string prefix = Prefix;
  KINK_DEFAULT_SELECTIONS(1.1, 1.3, 3222)
  o2::framework::Configurable<int> sign{"sign", 1, "Sign of the Sigma candidate (e.g. +1 for Sigma+ or -1 for AntiSigma+)"};
  o2::framework::Configurable<float> mlScoreMin{"mlScoreMin", -1.f, "Minimum BDT score (-1: no cut)"};
};

#undef KINK_DEFAULT_SELECTIONS

constexpr const char PrefixSigmaSelection1[] = "SigmaSelection1";
constexpr const char PrefixSigmaSelection2[] = "SigmaSelection2";
using ConfSigmaSelection1 = ConfSigmaSelection<PrefixSigmaSelection1>;
using ConfSigmaSelection2 = ConfSigmaSelection<PrefixSigmaSelection2>;
constexpr const char PrefixSigmaPlusSelection1[] = "SigmaPlusSelection1";
constexpr const char PrefixSigmaPlusSelection2[] = "SigmaPlusSelection2";
using ConfSigmaPlusSelection1 = ConfSigmaPlusSelection<PrefixSigmaPlusSelection1>;
using ConfSigmaPlusSelection2 = ConfSigmaPlusSelection<PrefixSigmaPlusSelection2>;
constexpr const char PrefixSigmaPlusPcmSelection1[] = "SigmaPlusPcmSelection1";
constexpr const char PrefixSigmaPlusPcmSelection2[] = "SigmaPlusPcmSelection2";
using ConfSigmaPlusPcmSelection1 = ConfSigmaPlusPcmSelection<PrefixSigmaPlusPcmSelection1>;
using ConfSigmaPlusPcmSelection2 = ConfSigmaPlusPcmSelection<PrefixSigmaPlusPcmSelection2>;

/// The different selections for kinks
enum KinkSeles {
  kKinkTopoDcaMax,
  kTransRadMin,
  kTransRadMax,

  kDauAbsEtaMax,
  kDauDcaPvMin,
  kMothDcaPvMax,

  kChaDaughTpcPion,
  kChaDaughTpcProton,
  kChaDaughTofProton,

  kAlphaAPMin,
  kAlphaAPMax,
  kQtAPMin,
  kQtAPMax,
  kCosPointingAngleMin,

  kPtOriginalMin,
  kPtOriginalMax,

  kFlightDirTiltMax,

  kKinkSelsMax
};

constexpr char SigmaSelHistName[] = "hSigmaSelection";
constexpr char SigmaPlusSelHistName[] = "hSigmaPlusSelection";
constexpr char SigmaPlusPcmSelHistName[] = "hSigmaPlusPcmSelection";
const char kinkSelsName[] = "Kink selection object";
const std::unordered_map<KinkSeles, std::string> kinkSelectionNames = {
  {kKinkTopoDcaMax, "kinkTopoDcaMax"},
  {kTransRadMin, "transRadMin"},
  {kTransRadMax, "transRadMax"},
  {kDauAbsEtaMax, "dauAbsEtaMax"},
  {kDauDcaPvMin, "dauDcaPvMin"},
  {kMothDcaPvMax, "mothDcaPvMax"},
  {kChaDaughTpcPion, "chaDauTpcPion"},
  {kChaDaughTpcProton, "chaDauTpcProton"},
  {kChaDaughTofProton, "chaDauTofProton"},
  {kAlphaAPMin, "alphaAPMin"},
  {kAlphaAPMax, "alphaAPMax"},
  {kQtAPMin, "qtAPMin"},
  {kQtAPMax, "qtAPMax"},
  {kCosPointingAngleMin, "cosPointingAngleMin"},
  {kPtOriginalMin, "ptOriginalMin"},
  {kPtOriginalMax, "ptOriginalMax"},
  {kFlightDirTiltMax, "flightDirTiltMax"}};

/// enum for all kink pre-filters (evaluated in checkFilters, before the selection bitmask)
enum KinkFilters {
  kPtMin,
  kPtMax,
  kEtaMin,
  kEtaMax,
  kPhiMin,
  kPhiMax,
  kMassMin,
  kMassMax,
  kMlScoreMin,
  kMomCorr,
  kKinkFiltersMax
};

constexpr char SigmaFilterHistName[] = "hSigmaFilters";
constexpr char SigmaPtRecalculationHistName[] = "hSigmaPtRecalculation";
constexpr char SigmaPlusPtRecalculationHistName[] = "hSigmaPlusPtRecalculation";
constexpr char SigmaPlusFilterHistName[] = "hSigmaPlusFilters";
constexpr char SigmaPlusPcmFilterHistName[] = "hSigmaPlusPcmFilters";
const std::unordered_map<KinkFilters, std::string> kinkFilterNames = {
  {kPtMin, "ptMin"},
  {kPtMax, "ptMax"},
  {kEtaMin, "etaMin"},
  {kEtaMax, "etaMax"},
  {kPhiMin, "phiMin"},
  {kPhiMax, "phiMax"},
  {kMassMin, "massMin"},
  {kMassMax, "massMax"},
  {kMlScoreMin, "mlScoreMin"},
  {kMomCorr, "sigmaPlusPcmMomCorr"}};

/// \class KinkCuts
/// \brief Cut class to contain and execute all cuts applied to kinks
template <modes::Kink kinkType, auto& SelectionHistName, auto& FilterHistName>
class KinkSelection : public baseselection::BaseSelection<float, o2::analysis::femto::datatypes::KinkMaskType, kKinkSelsMax>
{
 public:
  KinkSelection() = default;
  ~KinkSelection() override = default;

  template <typename T1, typename T2>
  void configure(o2::framework::HistogramRegistry* registry, T1& config, T2& filter)
  {
    this->init(config.passThrough.value);

    mPtMin = filter.ptMin.value;
    mPtMax = filter.ptMax.value;
    mEtaMin = filter.etaMin.value;
    mEtaMax = filter.etaMax.value;
    mPhiMin = filter.phiMin.value;
    mPhiMax = filter.phiMax.value;

    if constexpr (modes::isEqual(kinkType, modes::Kink::kSigma)) {
      mMassSigmaLowerLimit = filter.massMinSigma.value;
      mMassSigmaUpperLimit = filter.massMaxSigma.value;
      // Only add PID selection if we need it - will be checked at runtime
      this->addSelection(kChaDaughTpcPion, kinkSelectionNames.at(kChaDaughTpcPion), config.chaDauTpcPion.value, limits::kAbsUpperLimit, true, true, false);
    }

    if constexpr (modes::isEqual(kinkType, modes::Kink::kSigmaPlus)) {
      mMassSigmaPlusLowerLimit = filter.massMinSigmaPlus.value;
      mMassSigmaPlusUpperLimit = filter.massMaxSigmaPlus.value;
      mRequireTof = config.requireTof.value;
      mKeepTracksWithoutTof = config.keepTracksWithoutTof.value;
      this->addSelection(kChaDaughTpcProton, kinkSelectionNames.at(kChaDaughTpcProton), config.chaDauTpcProton.value, limits::kAbsUpperLimit, true, true, false);
      this->addSelection(kChaDaughTofProton, kinkSelectionNames.at(kChaDaughTofProton), config.chaDauTofProton.value, limits::kAbsUpperLimit, mRequireTof, mRequireTof, false);
      this->addComments(kChaDaughTofProton, "requireTof = " + std::to_string(mRequireTof) + "; keepTracksWithoutTof = " + std::to_string(mKeepTracksWithoutTof));
    }

    this->addSelection(kKinkTopoDcaMax, kinkSelectionNames.at(kKinkTopoDcaMax), config.kinkTopoDcaMax.value, limits::kUpperLimit, true, true, false);
    this->addSelection(kTransRadMin, kinkSelectionNames.at(kTransRadMin), config.transRadMin.value, limits::kLowerLimit, true, true, false);
    this->addSelection(kTransRadMax, kinkSelectionNames.at(kTransRadMax), config.transRadMax.value, limits::kUpperLimit, true, true, false);
    this->addSelection(kDauAbsEtaMax, kinkSelectionNames.at(kDauAbsEtaMax), config.dauAbsEtaMax.value, limits::kAbsUpperLimit, true, true, false);
    this->addSelection(kDauDcaPvMin, kinkSelectionNames.at(kDauDcaPvMin), config.dauDcaPvMin.value, limits::kLowerLimit, true, true, false);
    this->addSelection(kMothDcaPvMax, kinkSelectionNames.at(kMothDcaPvMax), config.mothDcaPvMax.value, limits::kUpperLimit, true, true, false);
    this->addSelection(kAlphaAPMin, kinkSelectionNames.at(kAlphaAPMin), config.alphaAPMin.value, limits::kLowerLimit, true, true, false);
    this->addSelection(kAlphaAPMax, kinkSelectionNames.at(kAlphaAPMax), config.alphaAPMax.value, limits::kUpperLimit, true, true, false);
    this->addSelection(kQtAPMin, kinkSelectionNames.at(kQtAPMin), config.qtAPMin.value, limits::kLowerLimit, true, true, false);
    this->addSelection(kQtAPMax, kinkSelectionNames.at(kQtAPMax), config.qtAPMax.value, limits::kUpperLimit, true, true, false);
    this->addSelection(kCosPointingAngleMin, kinkSelectionNames.at(kCosPointingAngleMin), config.cosPointingAngleMin.value, limits::kLowerLimit, true, true, false);
    this->addSelection(kPtOriginalMin, kinkSelectionNames.at(kPtOriginalMin), config.ptOriginalMin.value, limits::kLowerLimit, true, true, false);
    this->addSelection(kPtOriginalMax, kinkSelectionNames.at(kPtOriginalMax), config.ptOriginalMax.value, limits::kUpperLimit, true, true, false);

    this->setupSelectionHistogram<SelectionHistName>(registry);

    if constexpr (modes::isEqual(kinkType, modes::Kink::kSigma)) {
      this->template setupFilterHistogram<FilterHistName>(
        registry,
        {
          {kinkFilterNames.at(kPtMin), mPtMin},
          {kinkFilterNames.at(kPtMax), mPtMax},
          {kinkFilterNames.at(kEtaMin), mEtaMin},
          {kinkFilterNames.at(kEtaMax), mEtaMax},
          {kinkFilterNames.at(kPhiMin), mPhiMin},
          {kinkFilterNames.at(kPhiMax), mPhiMax},
          {kinkFilterNames.at(kMassMin), mMassSigmaLowerLimit},
          {kinkFilterNames.at(kMassMax), mMassSigmaUpperLimit},
        });
    }
    if constexpr (modes::isEqual(kinkType, modes::Kink::kSigmaPlus)) {
      this->template setupFilterHistogram<FilterHistName>(
        registry,
        {
          {kinkFilterNames.at(kPtMin), mPtMin},
          {kinkFilterNames.at(kPtMax), mPtMax},
          {kinkFilterNames.at(kEtaMin), mEtaMin},
          {kinkFilterNames.at(kEtaMax), mEtaMax},
          {kinkFilterNames.at(kPhiMin), mPhiMin},
          {kinkFilterNames.at(kPhiMax), mPhiMax},
          {kinkFilterNames.at(kMassMin), mMassSigmaPlusLowerLimit},
          {kinkFilterNames.at(kMassMax), mMassSigmaPlusUpperLimit},
        });
    }
  };

  template <typename T1, typename T2, typename T3>
  void computeKinkKinematics(T1 const& kinkCand, T2 const& /*tracks*/, T3 const& /*col*/)
  {
    std::array<float, 3> momMother = {kinkCand.pxMoth(), kinkCand.pyMoth(), kinkCand.pzMoth()};
    float kinkMomP = RecoDecay::p(momMother);
    std::array<float, 3> momDaughter = {kinkCand.pxDaug(), kinkCand.pyDaug(), kinkCand.pzDaug()};
    float kinkDauP = RecoDecay::p(momDaughter);

    // Alpha_AP
    std::array<float, 3> momMissing = {momMother[0] - momDaughter[0], momMother[1] - momDaughter[1], momMother[2] - momDaughter[2]};
    float lQlP = std::inner_product(momMother.begin(), momMother.end(), momDaughter.begin(), 0.f);
    float lQlN = std::inner_product(momMother.begin(), momMother.end(), momMissing.begin(), 0.f);
    mAlphaAp = (lQlP + lQlN != 0.f) ? (lQlP - lQlN) / (lQlP + lQlN) : 0.f;

    // qT_AP
    float dp = lQlP;
    float p2V0 = kinkMomP * kinkMomP;
    float p2A = kinkDauP * kinkDauP;
    mQtAp = (p2V0 > 0.f) ? std::sqrt(std::max(0.f, p2A - dp * dp / p2V0)) : 0.f;

    std::array<float, 3> vMother = {kinkCand.xDecVtx(), kinkCand.yDecVtx(), kinkCand.zDecVtx()};
    float vMotherNorm = std::sqrt(std::inner_product(vMother.begin(), vMother.end(), vMother.begin(), 0.f));
    mCosPointingAngle = (vMotherNorm > 0.f && kinkMomP > 0.f) ? (std::inner_product(momMother.begin(), momMother.end(), vMother.begin(), 0.f)) / (kinkMomP * vMotherNorm) : 0.f;
    mTransRadius = std::hypot(kinkCand.xDecVtx(), kinkCand.yDecVtx());

    mKinkDauEta = RecoDecay::eta(momDaughter);

    mKinkAngle = 0.f;
    if (kinkMomP > 0.f && kinkDauP > 0.f) {
      float dotProduct = lQlP;
      float cosAngle = dotProduct / (kinkMomP * kinkDauP);
      cosAngle = std::max(-1.0f, std::min(1.0f, cosAngle)); // Clamp
      mKinkAngle = std::acos(cosAngle);
    }
  }

  template <typename T1, typename T2>
  void applySelections(T1 const& kinkCand, T2 const& /*tracks*/)
  {
    this->reset();
    // kink selections
    this->evaluateObservable(kAlphaAPMin, mAlphaAp);
    this->evaluateObservable(kAlphaAPMax, mAlphaAp);
    this->evaluateObservable(kQtAPMin, mQtAp);
    this->evaluateObservable(kQtAPMax, mQtAp);
    this->evaluateObservable(kCosPointingAngleMin, mCosPointingAngle);
    // the stored pT is the recalculated one, the original pT is only available as selection bits
    this->evaluateObservable(kPtOriginalMin, mKinkMotherPtOriginal);
    this->evaluateObservable(kPtOriginalMax, mKinkMotherPtOriginal);
    this->evaluateObservable(kKinkTopoDcaMax, kinkCand.dcaKinkTopo());

    // Compute transRadius
    this->evaluateObservable(kTransRadMin, mTransRadius);
    this->evaluateObservable(kTransRadMax, mTransRadius);

    // Compute daughter eta
    this->evaluateObservable(kDauAbsEtaMax, std::fabs(mKinkDauEta));

    this->evaluateObservable(kDauDcaPvMin, std::abs(kinkCand.dcaDaugPv()));
    this->evaluateObservable(kMothDcaPvMax, std::abs(kinkCand.dcaMothPv()));

    auto chaDaughter = kinkCand.template trackDaug_as<T2>();

    if constexpr (modes::isEqual(kinkType, modes::Kink::kSigma)) {
      this->evaluateObservable(kChaDaughTpcPion, chaDaughter.tpcNSigmaPi());
    }
    if constexpr (modes::isEqual(kinkType, modes::Kink::kSigmaPlus)) {
      this->evaluateObservable(kChaDaughTpcProton, chaDaughter.tpcNSigmaPr());
      if (chaDaughter.hasTOF()) {
        this->evaluateObservable(kChaDaughTofProton, chaDaughter.tofNSigmaPr());
      } else {
        this->evaluateObservable(kChaDaughTofProton, mKeepTracksWithoutTof ? 0.f : std::numeric_limits<float>::max());
      }
    }

    this->assembleBitmask<SelectionHistName>();
  };

  template <typename T>
  void computeKinkMotherKinematics(const T& kinkCand)
  {
    std::array<float, 3> momMother = {kinkCand.pxMoth(), kinkCand.pyMoth(), kinkCand.pzMoth()};
    std::array<float, 3> momDaughter = {kinkCand.pxDaug(), kinkCand.pyDaug(), kinkCand.pzDaug()};

    mKinkMotherEta = RecoDecay::eta(momMother);
    // azimuth at the primary vertex (the decay vertex is relative to the primary vertex)
    mKinkMotherPhi = utils::phiAtPrimaryVertex(RecoDecay::phi(momMother), kinkCand.xDecVtx(), kinkCand.yDecVtx());

    // Recalculate pT using kinematic constraints of the decay channel
    float ptRecalc = -999.f;
    if constexpr (modes::isEqual(kinkType, modes::Kink::kSigma)) {
      // Sigma- -> pi- n
      ptRecalc = utils::calcPtnew(momMother[0], momMother[1], momMother[2], momDaughter[0], momDaughter[1], momDaughter[2],
                                  o2::constants::physics::MassSigmaMinus, o2::constants::physics::MassPionCharged, o2::constants::physics::MassNeutron);
    }
    if constexpr (modes::isEqual(kinkType, modes::Kink::kSigmaPlus)) {
      // Sigma+ -> p pi0
      ptRecalc = utils::calcPtnew(momMother[0], momMother[1], momMother[2], momDaughter[0], momDaughter[1], momDaughter[2],
                                  o2::constants::physics::MassSigmaPlus, o2::constants::physics::MassProton, o2::constants::physics::MassPionNeutral);
    }
    mKinkMotherPtOriginal = std::hypot(momMother[0], momMother[1]);
    mKinkMotherPtRecalculated = ptRecalc > 0.f;
    mKinkMotherPt = mKinkMotherPtRecalculated ? ptRecalc : mKinkMotherPtOriginal;
  }

  template <typename T>
  bool checkFilters(const T& kinkCand) const
  {
    bool pass = true;
    bool p = false;

    p = mKinkMotherPt > mPtMin;
    this->template fillFilter<FilterHistName>(kPtMin, p);
    pass &= p;

    p = mKinkMotherPt < mPtMax;
    this->template fillFilter<FilterHistName>(kPtMax, p);
    pass &= p;

    p = mKinkMotherEta > mEtaMin;
    this->template fillFilter<FilterHistName>(kEtaMin, p);
    pass &= p;

    p = mKinkMotherEta < mEtaMax;
    this->template fillFilter<FilterHistName>(kEtaMax, p);
    pass &= p;

    p = mKinkMotherPhi > mPhiMin;
    this->template fillFilter<FilterHistName>(kPhiMin, p);
    pass &= p;

    p = mKinkMotherPhi < mPhiMax;
    this->template fillFilter<FilterHistName>(kPhiMax, p);
    pass &= p;

    if constexpr (modes::isEqual(kinkType, modes::Kink::kSigma)) {
      float sigmaMass = kinkCand.mSigmaMinus();

      p = sigmaMass > mMassSigmaLowerLimit;
      this->template fillFilter<FilterHistName>(kMassMin, p);
      pass &= p;

      p = sigmaMass < mMassSigmaUpperLimit;
      this->template fillFilter<FilterHistName>(kMassMax, p);
      pass &= p;
    }

    if constexpr (modes::isEqual(kinkType, modes::Kink::kSigmaPlus)) {
      float sigmaMass = kinkCand.mSigmaPlus();

      p = sigmaMass > mMassSigmaPlusLowerLimit;
      this->template fillFilter<FilterHistName>(kMassMin, p);
      pass &= p;

      p = sigmaMass < mMassSigmaPlusUpperLimit;
      this->template fillFilter<FilterHistName>(kMassMax, p);
      pass &= p;
    }

    this->template fillFilterSummary<FilterHistName>(pass);

    return this->isPassThrough() || pass;
  }

  [[nodiscard]] float getKinkMotherPt() const { return mKinkMotherPt; }
  [[nodiscard]] float getKinkMotherPtOriginal() const { return mKinkMotherPtOriginal; }
  [[nodiscard]] bool isKinkMotherPtRecalculated() const { return mKinkMotherPtRecalculated; }
  [[nodiscard]] float getKinkMotherEta() const { return mKinkMotherEta; }
  [[nodiscard]] float getKinkMotherPhi() const { return mKinkMotherPhi; }
  [[nodiscard]] float getKinkTransRadius() const { return mTransRadius; }
  [[nodiscard]] float getKinkAngle() const { return mKinkAngle; }

 private:
  float mMassSigmaLowerLimit = 1.15f;
  float mMassSigmaUpperLimit = 1.25f;
  float mMassSigmaPlusLowerLimit = 1.15f;
  float mMassSigmaPlusUpperLimit = 1.25f;
  bool mRequireTof = false;
  bool mKeepTracksWithoutTof = true;

  // kinematic filters
  float mPtMin = 0.f;
  float mPtMax = 6.f;
  float mEtaMin = -1.f;
  float mEtaMax = 1.f;
  float mPhiMin = 0.f;
  float mPhiMax = o2::constants::math::TwoPI;

  // mother kinematic
  float mKinkMotherPt = 0.f; // recalculated pT (falls back to the original pT if the recalculation fails)
  bool mKinkMotherPtRecalculated = false;
  float mKinkMotherPtOriginal = 0.f; // pT of the mother track as reconstructed
  float mKinkMotherEta = 0.f;
  float mKinkMotherPhi = 0.f;

  // qa variables
  float mAlphaAp = 0.f;
  float mQtAp = 0.f;
  float mCosPointingAngle = 0.f;
  float mTransRadius = 0.f;
  float mKinkDauEta = 0.f;
  float mKinkAngle = 0.f;
};

/// TOF time of the full kink decay chain, similar to strangenesstofpid:
/// deltaT = (t_TOF - t_event) - (L_moth / v_moth + MassToExpTime(tofExpMom, L_dau, m_dau^2))
/// L_moth: PV -> kink vertex along the mother helix, v_moth from the measured mother momentum and the mother mass hypothesis.
/// L_dau: daughter track length to TOF (integrated from its point of closest approach to the PV) minus the helix length between
/// that point and the kink vertex.
struct KinkTofChain {
  static constexpr float NoTofValue = -999.f;
  bool valid = false;
  float tofMinusEvTime = NoTofValue; // ps
  float evTimeErr = NoTofValue;      // ps
  float lengthMoth = 0.f;            // cm
  float pMoth = 0.f;                 // GeV/c
  float lengthDau = 0.f;             // cm
  float tofExpMom = 0.f;             // GeV/c
  int16_t deltaBc = 0;               // BC(daughter collision) - BC(kink collision)
};

/// event time of a collision as strangenesstofpid (reassociateTracks): average tofEvTime and tofEvTimeErr of its tracks with TOF
/// (tracks sliced to the collision in the process function)
template <typename T>
std::pair<float, float> collisionTofEventTime(T const& tracksThisCol)
{
  double sum = 0., sumErr = 0.;
  int n = 0;
  for (const auto& track : tracksThisCol) {
    if (track.hasTOF()) {
      sum += track.tofEvTime();
      sumErr += track.tofEvTimeErr();
      n++;
    }
  }
  if (n == 0) {
    return {KinkTofChain::NoTofValue, KinkTofChain::NoTofValue};
  }
  return {static_cast<float>(sum / n), static_cast<float>(sumErr / n)};
}

/// TOF chain of one kink, following strangenesstofpid:
/// - TOF signal of a daughter assigned to another collision than the kink: shifted to the kink BC (tofSignalInAnotherBC)
/// - event time: average over the TOF tracks of the kink collision (evTime = {time, error}, from collisionTofEventTime)
/// - daughter length: stored length (integrated from the daughter's own collision PV) minus the helix from the kink vertex back
///   to the point of closest approach to that PV
template <typename T1, typename T2, typename T3>
KinkTofChain computeKinkTofChain(T1 const& col, T2 const& kink, T3 const& daughter, std::pair<float, float> const& evTime, float bz)
{
  KinkTofChain chain;
  constexpr float MinEvTime = -1e5f;          // strangenesstofpid: no valid event time below
  constexpr float UndefinedTofSignal = 1e-3f; // strangenesstofpid rejectUndefinedTof: TOF signal 0
  // evTime.second <= 0: no event time (kink collision without TOF tracks, NoTofValue from collisionTofEventTime)
  if (!daughter.hasTOF() || !daughter.has_collision() || std::abs(daughter.tofSignal()) < UndefinedTofSignal ||
      daughter.length() <= 0.f || daughter.tofExpMom() <= 0.f || evTime.first < MinEvTime || evTime.second <= 0.f) {
    return chain;
  }
  // the collisions are bound as the joined table the kink collision comes from (plain collision() would assume aod::Collisions)
  const auto dauCol = daughter.template collision_as<typename std::decay_t<T1>::parent_t>();
  float tofSignal = daughter.tofSignal();
  if (daughter.collisionId() != col.globalIndex()) {
    const int64_t bcDau = dauCol.template bc_as<o2::aod::BCsWithTimestamps>().globalBC();
    const int64_t bcKink = col.template bc_as<o2::aod::BCsWithTimestamps>().globalBC();
    tofSignal = daughter.tofSignalInAnotherBC(bcDau, bcKink);
    chain.deltaBc = static_cast<int16_t>(std::clamp<int64_t>(bcDau - bcKink, std::numeric_limits<int16_t>::min(), std::numeric_limits<int16_t>::max()));
  }
  chain.pMoth = std::sqrt(kink.pxMoth() * kink.pxMoth() + kink.pyMoth() * kink.pyMoth() + kink.pzMoth() * kink.pzMoth());
  // mother: charged -> helix arc PV -> kink vertex, as strangenesstofpid for the charged cascade (2 R asin(chord / 2R) in xy);
  {
    const float chordXY = std::hypot(kink.xDecVtx(), kink.yDecVtx()); // vertex is relative to the PV
    const float ptMoth = std::hypot(kink.pxMoth(), kink.pyMoth());
    const float radius = std::abs(bz) > 0.f && ptMoth > 0.f ? ptMoth / (std::abs(bz) * o2::constants::math::B2C * -1.f) : 0.f; // cm (bz in kG)
    const float arcXY = radius > 0.f ? 2.f * radius * std::asin(std::min(1.f, 0.5f * chordXY / radius)) : chordXY;
    chain.lengthMoth = std::hypot(arcXY, kink.zDecVtx());
  }
  if (chain.pMoth <= 0.f) {
    return KinkTofChain{};
  }
  // daughter helix from the kink vertex back to its point of closest approach to the PV of its own collision (no material, nominal field)
  const std::array<float, 3> vtx{col.posX() + kink.xDecVtx(), col.posY() + kink.yDecVtx(), col.posZ() + kink.zDecVtx()};
  o2::track::TrackPar dauPar(vtx, {kink.pxDaug(), kink.pyDaug(), kink.pzDaug()}, daughter.sign(), false);
  const float curvature = std::abs(dauPar.getCurvature(bz)); // 1/cm
  if (!dauPar.propagateParamToDCA(o2::math_utils::Point3D<float>{dauCol.posX(), dauCol.posY(), dauCol.posZ()}, bz)) {
    return KinkTofChain{};
  }
  const auto dca = dauPar.getXYZGlo();
  const float chordXY = std::hypot(dca.X() - vtx[0], dca.Y() - vtx[1]);
  const float arcXY = curvature > 0.f ? 2.f / curvature * std::asin(std::min(1.f, 0.5f * chordXY * curvature)) : chordXY;
  chain.lengthDau = daughter.length() - std::hypot(arcXY, dca.Z() - vtx[2]);
  if (chain.lengthDau <= 0.f) {
    return KinkTofChain{};
  }
  chain.tofExpMom = daughter.tofExpMom();
  chain.tofMinusEvTime = tofSignal - evTime.first;
  chain.evTimeErr = evTime.second;
  chain.valid = true;
  return chain;
}

struct KinkBuilderProducts : o2::framework::ProducesGroup {
  o2::framework::Produces<o2::aod::FSigmas> producedSigmas;
  o2::framework::Produces<o2::aod::FLiteSigmas> producedLiteSigmas;
  o2::framework::Produces<o2::aod::FSigmaMasks> producedSigmaMasks;
  o2::framework::Produces<o2::aod::FSigmaExtras> producedSigmaExtras;
  o2::framework::Produces<o2::aod::FSigmaTofPids> producedSigmaTofPids;
  o2::framework::Produces<o2::aod::FSigmaPlus> producedSigmaPlus;
  o2::framework::Produces<o2::aod::FLiteSigmaPlus> producedLiteSigmaPlus;
  o2::framework::Produces<o2::aod::FSigmaPlusMasks> producedSigmaPlusMasks;
  o2::framework::Produces<o2::aod::FSigmaPlusExtras> producedSigmaPlusExtras;
  o2::framework::Produces<o2::aod::FSigmaPlusTofPids> producedSigmaPlusTofPids;
  o2::framework::Produces<o2::aod::FSigmaDecays> producedSigmaDecays;
  o2::framework::Produces<o2::aod::FLiteSigmaDecays> producedLiteSigmaDecays;
  o2::framework::Produces<o2::aod::FSigmaPlusDecays> producedSigmaPlusDecays;
  o2::framework::Produces<o2::aod::FLiteSigmaPlusDecays> producedLiteSigmaPlusDecays;
  o2::framework::Produces<o2::aod::FSigmaPlusPcm> producedSigmaPlusPcm;
  o2::framework::Produces<o2::aod::FLiteSigmaPlusPcm> producedLiteSigmaPlusPcm;
  o2::framework::Produces<o2::aod::FSigmaPlusPcmMasks> producedSigmaPlusPcmMasks;
  o2::framework::Produces<o2::aod::FSigmaPlusPcmMlScores> producedSigmaPlusPcmMlScores;
  o2::framework::Produces<o2::aod::FSigmaPlusPcmExtras> producedSigmaPlusPcmExtras;
  o2::framework::Produces<o2::aod::FSigmaPlusPcmDecays> producedSigmaPlusPcmDecays;
  o2::framework::Produces<o2::aod::FLiteSigmaPlusPcmDecays> producedLiteSigmaPlusPcmDecays;
};

struct ConfKinkTables : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("KinkTables");
  o2::framework::Configurable<int> produceSigmas{"produceSigmas", -1, "Produce Sigmas (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceLiteSigmas{"produceLiteSigmas", -1, "Produce LiteSigmas (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceSigmaMasks{"produceSigmaMasks", -1, "Produce SigmaMasks (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceSigmaExtras{"produceSigmaExtras", -1, "Produce SigmaExtras (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceSigmaTofPids{"produceSigmaTofPids", -1, "Produce SigmaTofPids: TOF time of the full decay chain (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceSigmaPlus{"produceSigmaPlus", -1, "Produce SigmaPlus (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceLiteSigmaPlus{"produceLiteSigmaPlus", -1, "Produce LiteSigmaPlus (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceSigmaPlusMasks{"produceSigmaPlusMasks", -1, "Produce SigmaPlusMasks (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceSigmaPlusExtras{"produceSigmaPlusExtras", -1, "Produce SigmaPlusExtras (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceSigmaPlusTofPids{"produceSigmaPlusTofPids", -1, "Produce SigmaPlusTofPids: TOF time of the full decay chain (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceSigmaDecays{"produceSigmaDecays", -1, "Produce SigmaDecays (decay angles, kink vertex and daughter index) (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceLiteSigmaDecays{"produceLiteSigmaDecays", -1, "Produce LiteSigmaDecays (decay angles, kink vertex and daughter index) (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceSigmaPlusDecays{"produceSigmaPlusDecays", -1, "Produce SigmaPlusDecays (decay angles, kink vertex and daughter index) (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceLiteSigmaPlusDecays{"produceLiteSigmaPlusDecays", -1, "Produce LiteSigmaPlusDecays (decay angles, kink vertex and daughter index) (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceSigmaPlusPcm{"produceSigmaPlusPcm", -1, "Produce SigmaPlusPcm (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceLiteSigmaPlusPcm{"produceLiteSigmaPlusPcm", -1, "Produce LiteSigmaPlusPcm (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceSigmaPlusPcmMasks{"produceSigmaPlusPcmMasks", -1, "Produce SigmaPlusPcmMasks (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceSigmaPlusPcmMlScores{"produceSigmaPlusPcmMlScores", -1, "Produce SigmaPlusPcmMlScores (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceSigmaPlusPcmExtras{"produceSigmaPlusPcmExtras", -1, "Produce SigmaPlusPcmExtras (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceSigmaPlusPcmDecays{"produceSigmaPlusPcmDecays", -1, "Produce SigmaPlusPcmDecays (decay angles, decay mass, decay vertex and proton index) (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceLiteSigmaPlusPcmDecays{"produceLiteSigmaPlusPcmDecays", -1, "Produce LiteSigmaPlusPcmDecays (decay angles, decay mass, decay vertex and proton index) (-1: auto; 0 off; 1 on)"};
};

template <modes::Kink kinkType, auto& SelectionHistName, auto& FilterHistName>
class KinkBuilder
{
 public:
  KinkBuilder() = default;
  ~KinkBuilder() = default;

  template <typename T1, typename T2, typename T3, typename T4, typename T5>
  void init(o2::framework::HistogramRegistry* registry, T1& config, T2& filter, T3& table, T4& initContext, T5& trackBuilder)
  {
    if constexpr (modes::isEqual(kinkType, modes::Kink::kSigma)) {
      LOG(info) << "Initialize femto Sigma builder...";
      mProduceSigmas = utils::enableTable("FSigmas_003", table.produceSigmas.value, initContext);
      mProduceLiteSigmas = utils::enableTable("FLiteSigmas_002", table.produceLiteSigmas.value, initContext);
      mProduceSigmaMasks = utils::enableTable("FSigmaMasks_001", table.produceSigmaMasks.value, initContext);
      mProduceSigmaExtras = utils::enableTable("FSigmaExtras_001", table.produceSigmaExtras.value, initContext);
      mProduceSigmaTofPids = utils::enableTable("FSigmaTofPids_001", table.produceSigmaTofPids.value, initContext);
      mProduceDecays = utils::enableTable("FSigmaDecays_001", table.produceSigmaDecays.value, initContext);
      mProduceLiteDecays = utils::enableTable("FLiteSigmaDecays_001", table.produceLiteSigmaDecays.value, initContext);
      checkDecayTables("FSigmaDecays", "FLiteSigmaDecays", mProduceSigmas, mProduceLiteSigmas, trackBuilder);

      if (mProduceSigmas && mProduceLiteSigmas) {
        LOG(fatal) << "FSigmas and FLiteSigmas are mutually exclusive -- enable only one. "
                   << "FLiteSigmas is meant to replace FSigmas at the producer stage (for better compression in derived data); "
                   << "use the dedicated converter task to reconstruct FSigmas from FLiteSigmas downstream.";
      }
    }

    if constexpr (modes::isEqual(kinkType, modes::Kink::kSigmaPlus)) {
      LOG(info) << "Initialize femto SigmaPlus builder...";
      mProduceSigmaPlus = utils::enableTable("FSigmaPlus_002", table.produceSigmaPlus.value, initContext);
      mProduceLiteSigmaPlus = utils::enableTable("FLiteSigmaPlus_002", table.produceLiteSigmaPlus.value, initContext);
      mProduceSigmaPlusMasks = utils::enableTable("FSigmaPlusMasks_001", table.produceSigmaPlusMasks.value, initContext);
      mProduceSigmaPlusExtras = utils::enableTable("FSigmaPlusExtras_002", table.produceSigmaPlusExtras.value, initContext);
      mProduceSigmaPlusTofPids = utils::enableTable("FSigmaPlusTofPids_001", table.produceSigmaPlusTofPids.value, initContext);
      mProduceDecays = utils::enableTable("FSigmaPlusDecays_001", table.produceSigmaPlusDecays.value, initContext);
      mProduceLiteDecays = utils::enableTable("FLiteSigmaPlusDecays_001", table.produceLiteSigmaPlusDecays.value, initContext);
      checkDecayTables("FSigmaPlusDecays", "FLiteSigmaPlusDecays", mProduceSigmaPlus, mProduceLiteSigmaPlus, trackBuilder);

      if (mProduceSigmaPlus && mProduceLiteSigmaPlus) {
        LOG(fatal) << "FSigmaPlus and FLiteSigmaPlus are mutually exclusive -- enable only one. "
                   << "FLiteSigmaPlus is meant to replace FSigmaPlus at the producer stage (for better compression in derived data); "
                   << "use the dedicated converter task to reconstruct FSigmaPlus from FLiteSigmaPlus downstream.";
      }
    }

    if (mProduceSigmas || mProduceLiteSigmas || mProduceSigmaMasks || mProduceSigmaExtras || mProduceSigmaTofPids ||
        mProduceSigmaPlus || mProduceLiteSigmaPlus || mProduceSigmaPlusMasks || mProduceSigmaPlusExtras || mProduceSigmaPlusTofPids ||
        mProduceDecays || mProduceLiteDecays) {
      mFillAnyTable = true;
    } else {
      LOG(info) << "No tables configured, Selection object will not be configured...";
      LOG(info) << "Initialization done...";
      return;
    }
    mKinkSelection.configure(registry, config, filter);
    mKinkSelection.printSelections(kinkSelsName);
    if (mProduceDecays || mProduceLiteDecays) {
      // the decay tables are exact only if the pt of the mother could be recalculated with the decay kinematics
      mRegistry = registry;
      const char* name = modes::isEqual(kinkType, modes::Kink::kSigma) ? SigmaPtRecalculationHistName : SigmaPlusPtRecalculationHistName;
      auto hist = registry->add<TH1>(name, "pT recalculation of the kink mother;;Entries", o2::framework::HistType::kTH1F, {{2, -0.5, 1.5}});
      hist->GetXaxis()->SetBinLabel(1, "recalculated");
      hist->GetXaxis()->SetBinLabel(2, "original pT kept");
    }
    LOG(info) << "Initialization done...";
  }

  /// TOF event time of the current collision for the kink TOF tables, from the tracks sliced to the collision
  template <typename T>
  void setCollisionTofEventTime(T const& tracksThisCol)
  {
    if (mProduceSigmaTofPids || mProduceSigmaPlusTofPids) {
      mCollisionTofEventTime = collisionTofEventTime(tracksThisCol);
    }
  }

  template <modes::System system, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8>
  void fillKinks(T1 const& col, T2& collisionBuilder, T3& collisionProducts, T4& trackProducts, T5& kinkProducts, T6 const& kinks, T7 const& tracks, T8& trackBuilder)
  {
    if (!mFillAnyTable) {
      return;
    }

    for (const auto& kink : kinks) {
      // compute mother kinematics before checking filters
      mKinkSelection.computeKinkMotherKinematics(kink);
      if (!mKinkSelection.checkFilters(kink)) {
        continue;
      }
      // compute qa variables before applying selections
      mKinkSelection.computeKinkKinematics(kink, tracks, col);
      mKinkSelection.applySelections(kink, tracks);
      if (!mKinkSelection.passesAllRequiredSelections()) {
        continue;
      }

      collisionBuilder.template fillCollision<system>(collisionProducts, col);

      auto daughter = kink.template trackDaug_as<T7>();
      fillDaughterRow(daughter, trackProducts, trackBuilder, [](auto const& /*dau*/) {});
      if constexpr (modes::isEqual(kinkType, modes::Kink::kSigma)) {
        fillSigma(col, collisionBuilder, kinkProducts, kink, daughter);
      }
      if constexpr (modes::isEqual(kinkType, modes::Kink::kSigmaPlus)) {
        auto mother = kink.template trackMoth_as<T7>();
        fillSigmaPlus(col, collisionBuilder, kinkProducts, kink, daughter, mother);
      }
    }
  }

  template <modes::System system, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11, typename T12>
  void fillMcKinks(T1 const& col, T2& collisionBuilder, T3& collisionProducts, T4 const& mcCols, T5& trackProducts, T6& kinkProducts, T7 const& kinks, T8 const& tracks, T9& trackBuilder, T10 const& mcParticles, T11& mcBuilder, T12& mcProducts)
  {

    if (!mFillAnyTable) {
      return;
    }
    for (const auto& kink : kinks) {
      // compute mother kinematics before checking filters
      mKinkSelection.computeKinkMotherKinematics(kink);
      if (!mKinkSelection.checkFilters(kink)) {
        continue;
      }
      // compute qa variables before applying selections
      mKinkSelection.computeKinkKinematics(kink, tracks, col);
      mKinkSelection.applySelections(kink, tracks);
      if (!mKinkSelection.passesAllRequiredSelections()) {
        continue;
      }

      collisionBuilder.template fillMcCollision<system>(collisionProducts, col, mcCols, mcProducts, mcBuilder);

      auto daughter = kink.template trackDaug_as<T8>();
      fillDaughterRow(daughter, trackProducts, trackBuilder, [&](auto const& dau) { mcBuilder.template fillMcDaughterWithLabel<system>(dau, mcParticles, mcCols, mcProducts); });

      if constexpr (modes::isEqual(kinkType, modes::Kink::kSigma)) {
        fillSigma(col, collisionBuilder, kinkProducts, kink, daughter);
        mcBuilder.template fillMcSigmaWithLabel<system>(daughter, mcParticles, mcCols, mcProducts);
      }
      if constexpr (modes::isEqual(kinkType, modes::Kink::kSigmaPlus)) {
        auto mother = kink.template trackMoth_as<T8>();
        fillSigmaPlus(col, collisionBuilder, kinkProducts, kink, daughter, mother);
        mcBuilder.template fillMcSigmaPlusWithLabel<system>(daughter, mcParticles, mcCols, mcProducts);
      }
    }
  }

  template <typename T0, typename T1, typename T2, typename T3, typename T4>
  void fillSigma(T0 const& col, T1& collisionBuilder, T2& kinkProducts, T3 const& kink, T4 const& daughter)
  {
    // Mass is calculated from original momentum components stored in kink table
    float mass = kink.mSigmaMinus();
    float signedPt = kink.mothSign() * mKinkSelection.getKinkMotherPt(); // Recalculated pT

    if (mProduceSigmas) {
      kinkProducts.producedSigmas(collisionBuilder.collisionIndex(),
                                  signedPt,
                                  mKinkSelection.getKinkMotherEta(),
                                  mKinkSelection.getKinkMotherPhi(),
                                  mass);
    }
    if (mProduceLiteSigmas) {
      kinkProducts.producedLiteSigmas(collisionBuilder.collisionIndex(),
                                      o2::aod::femtobase::lite::binSignedPt(signedPt),
                                      o2::aod::femtobase::lite::binEta(mKinkSelection.getKinkMotherEta()),
                                      o2::aod::femtobase::lite::binPhi(mKinkSelection.getKinkMotherPhi()),
                                      o2::aod::femtokinks::lite::binSigmaMass(mass));
    }
    if (mProduceSigmaMasks) {
      kinkProducts.producedSigmaMasks(mKinkSelection.getBitmask());
    }
    if (mProduceSigmaExtras) {
      kinkProducts.producedSigmaExtras(
        mKinkSelection.getKinkAngle(),
        kink.dcaDaugPv(),
        kink.dcaMothPv(),
        kink.xDecVtx(),
        kink.yDecVtx(),
        kink.zDecVtx(),
        mKinkSelection.getKinkTransRadius());
    }
    // Sigma- -> pi- n (anti: pi+ antineutron)
    fillDecay(kink, o2::constants::physics::MassPionCharged, o2::constants::physics::MassNeutron, kinkProducts.producedSigmaDecays, kinkProducts.producedLiteSigmaDecays);
    if (mProduceSigmaTofPids) {
      const auto evTime = daughter.hasTOF() ? mCollisionTofEventTime : std::pair<float, float>{KinkTofChain::NoTofValue, KinkTofChain::NoTofValue};
      const auto chain = computeKinkTofChain(col, kink, daughter, evTime, collisionBuilder.magneticField());
      kinkProducts.producedSigmaTofPids(chain.tofMinusEvTime, chain.lengthMoth, chain.pMoth, chain.lengthDau, chain.tofExpMom, chain.evTimeErr, chain.deltaBc);
    }
  }

  template <typename T0, typename T1, typename T2, typename T3, typename T4, typename T5>
  void fillSigmaPlus(T0 const& col, T1& collisionBuilder, T2& kinkProducts, T3 const& kink, T4 const& daughter, T5 const& mother)
  {
    // Mass is calculated from original momentum components stored in kink table
    float mass = kink.mSigmaPlus();
    float signedPt = kink.mothSign() * mKinkSelection.getKinkMotherPt(); // Recalculated pT
    if (mProduceSigmaPlus) {
      kinkProducts.producedSigmaPlus(collisionBuilder.collisionIndex(),
                                     signedPt,
                                     mKinkSelection.getKinkMotherEta(),
                                     mKinkSelection.getKinkMotherPhi(),
                                     mass);
    }
    if (mProduceLiteSigmaPlus) {
      kinkProducts.producedLiteSigmaPlus(collisionBuilder.collisionIndex(),
                                         o2::aod::femtobase::lite::binSignedPt(signedPt),
                                         o2::aod::femtobase::lite::binEta(mKinkSelection.getKinkMotherEta()),
                                         o2::aod::femtobase::lite::binPhi(mKinkSelection.getKinkMotherPhi()),
                                         o2::aod::femtokinks::lite::binSigmaMass(mass));
    }
    if (mProduceSigmaPlusMasks) {
      kinkProducts.producedSigmaPlusMasks(mKinkSelection.getBitmask());
    }
    if (mProduceSigmaPlusExtras) {
      kinkProducts.producedSigmaPlusExtras(
        mKinkSelection.getKinkAngle(),
        kink.dcaDaugPv(),
        kink.dcaMothPv(),
        kink.xDecVtx(),
        kink.yDecVtx(),
        kink.zDecVtx(),
        mKinkSelection.getKinkTransRadius(),
        kink.dcaKinkTopo(),
        daughter.tpcNSigmaPr(),
        daughter.tpcNSigmaPi(),
        daughter.tofNSigmaPr(),
        kink.ptMoth(),
        mother.itsClusterSizes());
    }
    // Sigma+ -> p pi0 (anti: antiproton pi0)
    fillDecay(kink, o2::constants::physics::MassProton, o2::constants::physics::MassPionNeutral, kinkProducts.producedSigmaPlusDecays, kinkProducts.producedLiteSigmaPlusDecays);
    if (mProduceSigmaPlusTofPids) {
      const auto evTime = daughter.hasTOF() ? mCollisionTofEventTime : std::pair<float, float>{KinkTofChain::NoTofValue, KinkTofChain::NoTofValue};
      const auto chain = computeKinkTofChain(col, kink, daughter, evTime, collisionBuilder.magneticField());
      kinkProducts.producedSigmaPlusTofPids(chain.tofMinusEvTime, chain.lengthMoth, chain.pMoth, chain.lengthDau, chain.tofExpMom, chain.evTimeErr, chain.deltaBc);
    }
  }

  [[nodiscard]] bool fillAnyTable() const { return mFillAnyTable; }
  [[nodiscard]] bool isPassThrough() const { return mKinkSelection.isPassThrough(); }

 private:
  template <typename T>
  void checkDecayTables(const char* name, const char* liteName, bool produceKinks, bool produceLiteKinks, T const& trackBuilder)
  {
    if (mProduceDecays && mProduceLiteDecays) {
      LOG(fatal) << name << " and " << liteName << " are mutually exclusive -- enable only one.";
    }
    // the decay tables are joined row by row with the kink table of the same precision
    if (mProduceDecays && !produceKinks) {
      LOG(fatal) << name << " is enabled, but the corresponding full precision kink table is not. Decay tables are joined row by row with the kink table.";
    }
    if (mProduceLiteDecays && !produceLiteKinks) {
      LOG(fatal) << liteName << " is enabled, but the corresponding lite kink table is not. Decay tables are joined row by row with the kink table.";
    }
    if (mProduceDecays && !trackBuilder.producingDaughters()) {
      LOG(fatal) << name << " is enabled, but FDaughters is not. " << name << " stores the daughter index into FDaughters -- enable TrackTables.produceDaughters.";
    }
    if (mProduceLiteDecays && !trackBuilder.producingLiteDaughters()) {
      LOG(fatal) << liteName << " is enabled, but FLiteDaughters is not. " << liteName << " stores the daughter index into FLiteDaughters -- enable TrackTables.produceLiteDaughters.";
    }
  }

  /// onNewDaughter: see TrackBuilder::getDaughterRow (writes the daughter label in mc processing)
  template <typename T1, typename T2, typename T3, typename F>
  void fillDaughterRow(T1 const& daughter, T2& trackProducts, T3& trackBuilder, F&& onNewDaughter)
  {
    if (!mProduceDecays && !mProduceLiteDecays) {
      return;
    }
    mDaughterRow = trackBuilder.getDaughterRow(daughter, trackProducts, onNewDaughter);
  }

  /// fill the decay table: rest frame angles of the charged daughter (mass massCharged) in the Sigma rest frame and the kink
  /// vertex relative to the primary vertex. The Sigma momentum is the one stored in the Sigma table: direction of the mother
  /// track at the kink, magnitude rescaled to the recalculated pt, so that charged and neutral daughter (P - p_charged with
  /// massNeutral) have exactly the PDG Sigma mass (if the recalculation succeeded)
  template <typename T1, typename T2, typename T3>
  void fillDecay(T1 const& kink, double massCharged, double massNeutral, T2& decayTable, T3& liteDecayTable)
  {
    if (!mProduceDecays && !mProduceLiteDecays) {
      return;
    }
    const bool recalculated = mKinkSelection.isKinkMotherPtRecalculated();
    if constexpr (modes::isEqual(kinkType, modes::Kink::kSigma)) {
      mRegistry->fill(HIST(SigmaPtRecalculationHistName), recalculated ? 0.f : 1.f);
    } else {
      mRegistry->fill(HIST(SigmaPlusPtRecalculationHistName), recalculated ? 0.f : 1.f);
    }
    const float scale = mKinkSelection.getKinkMotherPt() / mKinkSelection.getKinkMotherPtOriginal();
    const decaykinematics::Vec3 pCharged = {kink.pxDaug(), kink.pyDaug(), kink.pzDaug()};
    const decaykinematics::Vec3 pNeutral = {scale * kink.pxMoth() - pCharged[0], scale * kink.pyMoth() - pCharged[1], scale * kink.pzMoth() - pCharged[2]};
    const auto angles = decaykinematics::computeRestFrameAngles(pCharged, pNeutral, massCharged, massNeutral);
    if (mProduceDecays) {
      decayTable(angles.thetaStar, angles.psiStar, kink.xDecVtx(), kink.yDecVtx(), kink.zDecVtx(), mDaughterRow);
    }
    if (mProduceLiteDecays) {
      namespace lite = o2::aod::femtov0decays::lite;
      liteDecayTable(lite::binThetaStar(angles.thetaStar), lite::binPsiStar(angles.psiStar),
                     lite::binVtx(kink.xDecVtx()), lite::binVtx(kink.yDecVtx()), lite::binVtx(kink.zDecVtx()),
                     mDaughterRow);
    }
  }

  KinkSelection<kinkType, SelectionHistName, FilterHistName> mKinkSelection;
  bool mFillAnyTable = false;
  std::pair<float, float> mCollisionTofEventTime{KinkTofChain::NoTofValue, KinkTofChain::NoTofValue}; // of the current collision
  bool mProduceSigmas = false;
  bool mProduceLiteSigmas = false;
  bool mProduceSigmaMasks = false;
  bool mProduceSigmaExtras = false;
  bool mProduceSigmaTofPids = false;
  bool mProduceSigmaPlus = false;
  bool mProduceLiteSigmaPlus = false;
  bool mProduceSigmaPlusMasks = false;
  bool mProduceSigmaPlusExtras = false;
  bool mProduceSigmaPlusTofPids = false;
  bool mProduceDecays = false;
  bool mProduceLiteDecays = false;
  int64_t mDaughterRow = -1;
  o2::framework::HistogramRegistry* mRegistry = nullptr;
};

/// \class SigmaPlusPcmSelection
/// \brief Cut class to contain and execute all cuts applied to sigma plus reconstructed with a PCM photon
template <auto& SelectionHistName, auto& FilterHistName>
class SigmaPlusPcmSelection : public baseselection::BaseSelection<float, o2::analysis::femto::datatypes::KinkMaskType, kKinkSelsMax>
{
 public:
  SigmaPlusPcmSelection() = default;
  ~SigmaPlusPcmSelection() override = default;

  template <typename T1, typename T2>
  void configure(o2::framework::HistogramRegistry* registry, T1& config, T2& filter)
  {
    this->init(config.passThrough.value);

    mPtMin = filter.ptMin.value;
    mPtMax = filter.ptMax.value;
    mEtaMin = filter.etaMin.value;
    mEtaMax = filter.etaMax.value;
    mPhiMin = filter.phiMin.value;
    mPhiMax = filter.phiMax.value;
    mMassLowerLimit = filter.massMinSigmaPlusPcm.value;
    mMassUpperLimit = filter.massMaxSigmaPlusPcm.value;
    mMlScoreMin = filter.mlScoreMinSigmaPlusPcm.value;
    mUseMomCorr = filter.sigmaPlusPcmMomCorr.value;
    mRequireTof = config.requireTof.value;
    mKeepTracksWithoutTof = config.keepTracksWithoutTof.value;

    this->addSelection(kFlightDirTiltMax, kinkSelectionNames.at(kFlightDirTiltMax), config.flightDirTiltMax.value, limits::kUpperLimit, true, true, false);
    this->addSelection(kChaDaughTpcProton, kinkSelectionNames.at(kChaDaughTpcProton), config.chaDauTpcProton.value, limits::kAbsUpperLimit, true, true, false);
    this->addSelection(kChaDaughTofProton, kinkSelectionNames.at(kChaDaughTofProton), config.chaDauTofProton.value, limits::kAbsUpperLimit, mRequireTof, mRequireTof, false);
    this->addComments(kChaDaughTofProton, "requireTof = " + std::to_string(mRequireTof) + "; keepTracksWithoutTof = " + std::to_string(mKeepTracksWithoutTof));

    this->setupSelectionHistogram<SelectionHistName>(registry);
    this->template setupFilterHistogram<FilterHistName>(
      registry,
      {
        {kinkFilterNames.at(kPtMin), mPtMin},
        {kinkFilterNames.at(kPtMax), mPtMax},
        {kinkFilterNames.at(kEtaMin), mEtaMin},
        {kinkFilterNames.at(kEtaMax), mEtaMax},
        {kinkFilterNames.at(kPhiMin), mPhiMin},
        {kinkFilterNames.at(kPhiMax), mPhiMax},
        {kinkFilterNames.at(kMassMin), mMassLowerLimit},
        {kinkFilterNames.at(kMassMax), mMassUpperLimit},
        {kinkFilterNames.at(kMlScoreMin), mMlScoreMin},
        {kinkFilterNames.at(kMomCorr), static_cast<float>(mUseMomCorr)},
      });
  };

  template <typename T1, typename T2>
  void computeKinematics(T1 const& sigmaPlusPcmCand, T2 const& col)
  {
    std::array<float, 3> momMother = {sigmaPlusPcmCand.pxSigmaPlus(), sigmaPlusPcmCand.pySigmaPlus(), sigmaPlusPcmCand.pzSigmaPlus()};
    constexpr float NoCorrection = -900.f; // -999 in the builder if the correction was not computed
    if (mUseMomCorr && sigmaPlusPcmCand.pxSigmaPlusCorr() > NoCorrection) {
      momMother = {sigmaPlusPcmCand.pxSigmaPlusCorr(), sigmaPlusPcmCand.pySigmaPlusCorr(), sigmaPlusPcmCand.pzSigmaPlusCorr()};
    }
    mMomentum = momMother;
    mDecayVtx = {sigmaPlusPcmCand.xDecVtx() - col.posX(), sigmaPlusPcmCand.yDecVtx() - col.posY(), sigmaPlusPcmCand.zDecVtx() - col.posZ()};
    mPt = RecoDecay::pt(momMother);
    mEta = RecoDecay::eta(momMother);
    // azimuth at the primary vertex
    mPhi = utils::phiAtPrimaryVertex(RecoDecay::phi(momMother), sigmaPlusPcmCand.xDecVtx() - col.posX(), sigmaPlusPcmCand.yDecVtx() - col.posY());
    mMass = sigmaPlusPcmCand.massSigmaPlus();
    mMlScore = sigmaPlusPcmCand.mlScore();
  }

  template <typename T>
  bool checkFilters(T const& /*sigmaPlusPcmCand*/) const
  {
    bool pass = true;
    bool p = false;

    p = mPt > mPtMin;
    this->template fillFilter<FilterHistName>(kPtMin, p);
    pass &= p;

    p = mPt < mPtMax;
    this->template fillFilter<FilterHistName>(kPtMax, p);
    pass &= p;

    p = mEta > mEtaMin;
    this->template fillFilter<FilterHistName>(kEtaMin, p);
    pass &= p;

    p = mEta < mEtaMax;
    this->template fillFilter<FilterHistName>(kEtaMax, p);
    pass &= p;

    p = mPhi > mPhiMin;
    this->template fillFilter<FilterHistName>(kPhiMin, p);
    pass &= p;

    p = mPhi < mPhiMax;
    this->template fillFilter<FilterHistName>(kPhiMax, p);
    pass &= p;
    this->template fillFilter<FilterHistName>(kMomCorr, mUseMomCorr);

    p = mMass > mMassLowerLimit;
    this->template fillFilter<FilterHistName>(kMassMin, p);
    pass &= p;

    p = mMass < mMassUpperLimit;
    this->template fillFilter<FilterHistName>(kMassMax, p);
    pass &= p;

    p = mMlScore >= mMlScoreMin;
    this->template fillFilter<FilterHistName>(kMlScoreMin, p);
    pass &= p;

    this->template fillFilterSummary<FilterHistName>(pass);

    return this->isPassThrough() || pass;
  }

  template <typename T1, typename T2>
  void applySelections(T1 const& sigmaPlusPcmCand, T2 const& /*tracks*/)
  {
    this->reset();
    this->evaluateObservable(kFlightDirTiltMax, sigmaPlusPcmCand.flightDirTilt());

    auto chaDaughter = sigmaPlusPcmCand.template protonTrack_as<T2>();
    this->evaluateObservable(kChaDaughTpcProton, chaDaughter.tpcNSigmaPr());
    if (chaDaughter.hasTOF()) {
      this->evaluateObservable(kChaDaughTofProton, chaDaughter.tofNSigmaPr());
    } else {
      this->evaluateObservable(kChaDaughTofProton, mKeepTracksWithoutTof ? 0.f : std::numeric_limits<float>::max());
    }

    this->assembleBitmask<SelectionHistName>();
  };

  [[nodiscard]] float getPt() const { return mPt; }
  [[nodiscard]] float getEta() const { return mEta; }
  [[nodiscard]] float getPhi() const { return mPhi; }
  [[nodiscard]] float getMass() const { return mMass; }
  /// stored momentum at the decay vertex (corrected or not) and decay vertex relative to the primary vertex
  [[nodiscard]] std::array<float, 3> const& getMomentum() const { return mMomentum; }
  [[nodiscard]] std::array<float, 3> const& getDecayVtx() const { return mDecayVtx; }

 private:
  float mMassLowerLimit = 1.1f;
  float mMassUpperLimit = 1.3f;
  float mMlScoreMin = -1.f;
  bool mRequireTof = false;
  bool mKeepTracksWithoutTof = true;

  // kinematic filters
  float mPtMin = 0.f;
  float mPtMax = 6.f;
  float mEtaMin = -1.f;
  float mEtaMax = 1.f;
  float mPhiMin = 0.f;
  bool mUseMomCorr = true;
  float mPhiMax = o2::constants::math::TwoPI;

  // mother kinematic
  float mPt = 0.f;
  float mEta = 0.f;
  float mPhi = 0.f;
  float mMass = 0.f;
  std::array<float, 3> mMomentum = {0.f, 0.f, 0.f};
  std::array<float, 3> mDecayVtx = {0.f, 0.f, 0.f};
  float mMlScore = 0.f;
};

template <auto& SelectionHistName, auto& FilterHistName>
class SigmaPlusPcmBuilder
{
 public:
  SigmaPlusPcmBuilder() = default;
  ~SigmaPlusPcmBuilder() = default;

  template <typename T1, typename T2, typename T3, typename T4, typename T5>
  void init(o2::framework::HistogramRegistry* registry, T1& config, T2& filter, T3& table, T4& initContext, T5& trackBuilder)
  {
    LOG(info) << "Initialize femto SigmaPlusPcm builder...";
    mProduceSigmaPlusPcm = utils::enableTable("FSigmaPlusPcm_002", table.produceSigmaPlusPcm.value, initContext);
    mProduceLiteSigmaPlusPcm = utils::enableTable("FLiteSigmaPlusPcm_002", table.produceLiteSigmaPlusPcm.value, initContext);
    mProduceSigmaPlusPcmMasks = utils::enableTable("FSigmaPlusPcmMasks_001", table.produceSigmaPlusPcmMasks.value, initContext);
    mProduceSigmaPlusPcmMlScores = utils::enableTable("FSigmaPlusPcmMlScores_001", table.produceSigmaPlusPcmMlScores.value, initContext);
    mProduceSigmaPlusPcmExtras = utils::enableTable("FSigmaPlusPcmExtras_001", table.produceSigmaPlusPcmExtras.value, initContext);
    mProduceDecays = utils::enableTable("FSigmaPlusPcmDecays_001", table.produceSigmaPlusPcmDecays.value, initContext);
    mProduceLiteDecays = utils::enableTable("FLiteSigmaPlusPcmDecays_001", table.produceLiteSigmaPlusPcmDecays.value, initContext);
    if (mProduceDecays && mProduceLiteDecays) {
      LOG(fatal) << "FSigmaPlusPcmDecays and FLiteSigmaPlusPcmDecays are mutually exclusive -- enable only one.";
    }
    if (mProduceDecays && !mProduceSigmaPlusPcm) {
      LOG(fatal) << "FSigmaPlusPcmDecays is enabled, but FSigmaPlusPcm is not. Decay tables are joined row by row with the Sigma table.";
    }
    if (mProduceLiteDecays && !mProduceLiteSigmaPlusPcm) {
      LOG(fatal) << "FLiteSigmaPlusPcmDecays is enabled, but FLiteSigmaPlusPcm is not. Decay tables are joined row by row with the Sigma table.";
    }
    if (mProduceDecays && !trackBuilder.producingDaughters()) {
      LOG(fatal) << "FSigmaPlusPcmDecays is enabled, but FDaughters is not. It stores the proton index into FDaughters -- enable TrackTables.produceDaughters.";
    }
    if (mProduceLiteDecays && !trackBuilder.producingLiteDaughters()) {
      LOG(fatal) << "FLiteSigmaPlusPcmDecays is enabled, but FLiteDaughters is not. It stores the proton index into FLiteDaughters -- enable TrackTables.produceLiteDaughters.";
    }

    if (mProduceSigmaPlusPcm && mProduceLiteSigmaPlusPcm) {
      LOG(fatal) << "FSigmaPlusPcm and FLiteSigmaPlusPcm are mutually exclusive -- enable only one. "
                 << "FLiteSigmaPlusPcm is meant to replace FSigmaPlusPcm at the producer stage (for better compression in derived data); "
                 << "use the dedicated converter task to reconstruct FSigmaPlusPcm from FLiteSigmaPlusPcm downstream.";
    }

    if (mProduceSigmaPlusPcm || mProduceLiteSigmaPlusPcm || mProduceSigmaPlusPcmMasks || mProduceSigmaPlusPcmMlScores || mProduceSigmaPlusPcmExtras ||
        mProduceDecays || mProduceLiteDecays) {
      mFillAnyTable = true;
    } else {
      LOG(info) << "No tables configured, Selection object will not be configured...";
      LOG(info) << "Initialization done...";
      return;
    }
    mSigmaPlusPcmSelection.configure(registry, config, filter);
    mSigmaPlusPcmSelection.printSelections(kinkSelsName);
    LOG(info) << "Initialization done...";
  }

  template <modes::System system, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8>
  void fillSigmaPlusPcms(T1 const& col, T2& collisionBuilder, T3& collisionProducts, T4& trackProducts, T5& kinkProducts, T6 const& sigmaPlusPcms, T7 const& tracks, T8& trackBuilder)
  {
    if (!mFillAnyTable) {
      return;
    }

    for (const auto& sigmaPlusPcm : sigmaPlusPcms) {
      mSigmaPlusPcmSelection.computeKinematics(sigmaPlusPcm, col);
      if (!mSigmaPlusPcmSelection.checkFilters(sigmaPlusPcm)) {
        continue;
      }
      mSigmaPlusPcmSelection.applySelections(sigmaPlusPcm, tracks);
      if (!mSigmaPlusPcmSelection.passesAllRequiredSelections()) {
        continue;
      }

      collisionBuilder.template fillCollision<system>(collisionProducts, col);

      auto daughter = sigmaPlusPcm.template protonTrack_as<T7>();
      if (mProduceDecays || mProduceLiteDecays) {
        mDaughterRow = trackBuilder.getDaughterRow(daughter, trackProducts);
      }
      fillSigmaPlusPcm(collisionBuilder, kinkProducts, sigmaPlusPcm);
    }
  }

  template <modes::System system, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11, typename T12>
  void fillMcSigmaPlusPcms(T1 const& col, T2& collisionBuilder, T3& collisionProducts, T4 const& mcCols, T5& trackProducts, T6& kinkProducts, T7 const& sigmaPlusPcms, T8 const& tracks, T9& trackBuilder, T10 const& mcParticles, T11& mcBuilder, T12& mcProducts)
  {
    if (!mFillAnyTable) {
      return;
    }

    for (const auto& sigmaPlusPcm : sigmaPlusPcms) {
      mSigmaPlusPcmSelection.computeKinematics(sigmaPlusPcm, col);
      if (!mSigmaPlusPcmSelection.checkFilters(sigmaPlusPcm)) {
        continue;
      }
      mSigmaPlusPcmSelection.applySelections(sigmaPlusPcm, tracks);
      if (!mSigmaPlusPcmSelection.passesAllRequiredSelections()) {
        continue;
      }

      collisionBuilder.template fillMcCollision<system>(collisionProducts, col, mcCols, mcProducts, mcBuilder);

      auto daughter = sigmaPlusPcm.template protonTrack_as<T8>();
      if (mProduceDecays || mProduceLiteDecays) {
        mDaughterRow = trackBuilder.getDaughterRow(daughter, trackProducts, [&](auto const& dau) { mcBuilder.template fillMcDaughterWithLabel<system>(dau, mcParticles, mcCols, mcProducts); });
      }
      fillSigmaPlusPcm(collisionBuilder, kinkProducts, sigmaPlusPcm);
      mcBuilder.template fillMcSigmaPlusPcmWithLabel<system>(sigmaPlusPcm, daughter, mcParticles, mcCols, mcProducts);
    }
  }

  template <typename T1, typename T2, typename T3>
  void fillSigmaPlusPcm(T1& collisionBuilder, T2& kinkProducts, T3 const& sigmaPlusPcm)
  {
    float signedPt = sigmaPlusPcm.protonSign() * mSigmaPlusPcmSelection.getPt();
    if (mProduceSigmaPlusPcm) {
      kinkProducts.producedSigmaPlusPcm(collisionBuilder.collisionIndex(),
                                        signedPt,
                                        mSigmaPlusPcmSelection.getEta(),
                                        mSigmaPlusPcmSelection.getPhi(),
                                        mSigmaPlusPcmSelection.getMass());
    }
    if (mProduceLiteSigmaPlusPcm) {
      kinkProducts.producedLiteSigmaPlusPcm(collisionBuilder.collisionIndex(),
                                            o2::aod::femtobase::lite::binSignedPt(signedPt),
                                            o2::aod::femtobase::lite::binEta(mSigmaPlusPcmSelection.getEta()),
                                            o2::aod::femtobase::lite::binPhi(mSigmaPlusPcmSelection.getPhi()),
                                            o2::aod::femtokinks::lite::binSigmaMass(mSigmaPlusPcmSelection.getMass()));
    }
    if (mProduceSigmaPlusPcmMasks) {
      kinkProducts.producedSigmaPlusPcmMasks(mSigmaPlusPcmSelection.getBitmask());
    }
    fillDecay(sigmaPlusPcm, kinkProducts);
    if (mProduceSigmaPlusPcmMlScores) {
      kinkProducts.producedSigmaPlusPcmMlScores(sigmaPlusPcm.mlScore());
    }
    if (mProduceSigmaPlusPcmExtras) {
      kinkProducts.producedSigmaPlusPcmExtras(
        sigmaPlusPcm.flightDirTilt(),
        sigmaPlusPcm.candDcaToPV(),
        sigmaPlusPcm.protonDcaXY(),
        sigmaPlusPcm.protonDcaZ(),
        sigmaPlusPcm.nSigmaTPCProton(),
        sigmaPlusPcm.nSigmaTOFProton(),
        sigmaPlusPcm.protonItsNCls(),
        sigmaPlusPcm.protonItsChi2NCl(),
        sigmaPlusPcm.kfDevProtonGamma(),
        sigmaPlusPcm.kfDcaProtonGamma(),
        sigmaPlusPcm.kfSigmaXYDecVtx(),
        sigmaPlusPcm.kfSigmaZDecVtx(),
        sigmaPlusPcm.photonDcaZToPV(),
        sigmaPlusPcm.photonDcaToPV(),
        std::min(std::abs(sigmaPlusPcm.photonPosDcaXY()), std::abs(sigmaPlusPcm.photonNegDcaXY())),
        std::min(std::abs(sigmaPlusPcm.photonPosDcaZ()), std::abs(sigmaPlusPcm.photonNegDcaZ())),
        std::min(sigmaPlusPcm.photonPosItsNCls(), sigmaPlusPcm.photonNegItsNCls()),
        sigmaPlusPcm.antiSigmaPointingAngle(),
        sigmaPlusPcm.pxProton(),
        sigmaPlusPcm.pyProton(),
        sigmaPlusPcm.pzProton(),
        sigmaPlusPcm.pxGamma1(),
        sigmaPlusPcm.pyGamma1(),
        sigmaPlusPcm.pzGamma1(),
        sigmaPlusPcm.pxGamma2(),
        sigmaPlusPcm.pyGamma2(),
        sigmaPlusPcm.pzGamma2(),
        sigmaPlusPcm.xDecVtx() - sigmaPlusPcm.pvX(),
        sigmaPlusPcm.yDecVtx() - sigmaPlusPcm.pvY(),
        sigmaPlusPcm.zDecVtx() - sigmaPlusPcm.pvZ(),
        sigmaPlusPcm.pvX(),
        sigmaPlusPcm.pvY(),
        sigmaPlusPcm.photonConvX() - sigmaPlusPcm.pvX(),
        sigmaPlusPcm.photonConvY() - sigmaPlusPcm.pvY(),
        sigmaPlusPcm.photonConvZ() - sigmaPlusPcm.pvZ(),
        sigmaPlusPcm.flightDirTheta(),
        sigmaPlusPcm.flightDirPhi(),
        sigmaPlusPcm.flightDirCorrAngle(),
        sigmaPlusPcm.massSigmaPlusCorr());
    }
  }

  [[nodiscard]] bool fillAnyTable() const { return mFillAnyTable; }
  [[nodiscard]] bool isPassThrough() const { return mSigmaPlusPcmSelection.isPassThrough(); }

 private:
  /// fill the decay table: rest frame angles of the proton in the Sigma rest frame, defined with the stored Sigma momentum
  /// (flight-direction corrected or not) and the pi0 mass for (Sigma - proton), the resulting invariant mass and the decay
  /// vertex relative to the primary vertex
  template <typename T1, typename T2>
  void fillDecay(T1 const& sigmaPlusPcm, T2& kinkProducts)
  {
    if (!mProduceDecays && !mProduceLiteDecays) {
      return;
    }
    const auto& pSigma = mSigmaPlusPcmSelection.getMomentum();
    const auto& vtx = mSigmaPlusPcmSelection.getDecayVtx();
    const decaykinematics::Vec3 pProton = {sigmaPlusPcm.pxProton(), sigmaPlusPcm.pyProton(), sigmaPlusPcm.pzProton()};
    const decaykinematics::Vec3 pPi0 = {pSigma[0] - pProton[0], pSigma[1] - pProton[1], pSigma[2] - pProton[2]};
    const auto angles = decaykinematics::computeRestFrameAngles(pProton, pPi0, o2::constants::physics::MassProton, o2::constants::physics::MassPionNeutral);
    const auto decayMass = static_cast<float>(decaykinematics::invariantMass(pProton, pPi0, o2::constants::physics::MassProton, o2::constants::physics::MassPionNeutral));
    if (mProduceDecays) {
      kinkProducts.producedSigmaPlusPcmDecays(angles.thetaStar, angles.psiStar, decayMass, vtx[0], vtx[1], vtx[2], mDaughterRow);
    }
    if (mProduceLiteDecays) {
      namespace lite = o2::aod::femtov0decays::lite;
      kinkProducts.producedLiteSigmaPlusPcmDecays(lite::binThetaStar(angles.thetaStar), lite::binPsiStar(angles.psiStar),
                                                  o2::aod::femtokinks::lite::binSigmaMass(decayMass),
                                                  lite::binVtx(vtx[0]), lite::binVtx(vtx[1]), lite::binVtx(vtx[2]),
                                                  mDaughterRow);
    }
  }

  SigmaPlusPcmSelection<SelectionHistName, FilterHistName> mSigmaPlusPcmSelection;
  bool mFillAnyTable = false;
  bool mProduceSigmaPlusPcm = false;
  bool mProduceLiteSigmaPlusPcm = false;
  bool mProduceSigmaPlusPcmMasks = false;
  bool mProduceSigmaPlusPcmMlScores = false;
  bool mProduceSigmaPlusPcmExtras = false;
  bool mProduceDecays = false;
  bool mProduceLiteDecays = false;
  int64_t mDaughterRow = -1;
};

struct ConfKinkTablesDerivedToDerived : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("KinkTables");
  o2::framework::Configurable<int> limitSigma{"limitSigma", 1, "Require at least this many Sigmas in the collision. Set to 0 to skip Sigmas entirely (not written to output)."};
  o2::framework::Configurable<int> limitSigmaPlus{"limitSigmaPlus", 0, "Require at least this many SigmaPlus in the collision. Set to 0 to skip SigmaPlus entirely (not written to output)."};
  o2::framework::Configurable<int> limitSigmaPlusPcm{"limitSigmaPlusPcm", 0, "Require at least this many SigmaPlusPcm in the collision. Set to 0 to skip SigmaPlusPcm entirely (not written to output)."};
};

struct KinkBuilderDerivedToDerivedProducts : o2::framework::ProducesGroup {
  o2::framework::Produces<o2::aod::StoredFSigmas> producedSigmas;
  o2::framework::Produces<o2::aod::StoredFSigmaMasks> producedSigmaMasks;
  o2::framework::Produces<o2::aod::StoredFSigmaExtras> producedSigmaExtras;
  o2::framework::Produces<o2::aod::StoredFSigmaTofPids> producedSigmaTofPids;
  o2::framework::Produces<o2::aod::StoredFSigmaPlus> producedSigmaPluses;
  o2::framework::Produces<o2::aod::StoredFSigmaPlusMasks> producedSigmaPlusMasks;
  o2::framework::Produces<o2::aod::StoredFSigmaPlusExtras> producedSigmaPlusExtras;
  o2::framework::Produces<o2::aod::StoredFSigmaPlusTofPids> producedSigmaPlusTofPids;
  o2::framework::Produces<o2::aod::StoredFSigmaPlusPcm> producedSigmaPlusPcms;
  o2::framework::Produces<o2::aod::StoredFSigmaPlusPcmMasks> producedSigmaPlusPcmMasks;
  o2::framework::Produces<o2::aod::StoredFSigmaPlusPcmMlScores> producedSigmaPlusPcmMlScores;
  o2::framework::Produces<o2::aod::StoredFSigmaPlusPcmExtras> producedSigmaPlusPcmExtras;
  o2::framework::Produces<o2::aod::StoredFSigmaDecays> producedSigmaDecays;
  o2::framework::Produces<o2::aod::StoredFSigmaPlusDecays> producedSigmaPlusDecays;
  o2::framework::Produces<o2::aod::StoredFSigmaPlusPcmDecays> producedSigmaPlusPcmDecays;
};

class KinkBuilderDerivedToDerived
{
 public:
  template <typename T>
  void init(T& config)
  {
    mLimitSigma = config.limitSigma.value;
    mLimitSigmaPlus = config.limitSigmaPlus.value;
    mLimitSigmaPlusPcm = config.limitSigmaPlusPcm.value;

    if (mLimitSigma < 0 || mLimitSigmaPlus < 0 || mLimitSigmaPlusPcm < 0) {
      LOG(fatal) << "Kink limits must be non-negative (got " << mLimitSigma << ", " << mLimitSigmaPlus << " and " << mLimitSigmaPlusPcm << "). Breaking...";
    }
    if (mLimitSigma == 0 && mLimitSigmaPlus == 0 && mLimitSigmaPlusPcm == 0) {
      LOG(fatal) << "Sigma, sigmaplus and sigmapluspcm limits are all 0. Breaking...";
    }
  }

  template <typename T1, typename T2, typename T3, typename T4>
  bool collisionHasTooFewSigma(T1 const& col, T2 const& /*sigmaTable*/, T3& partitionSigma, T4& cache)
  {
    if (mLimitSigma == 0) { // sigmas disabled, cannot reject on them
      return false;
    }
    auto sigmaSlice = partitionSigma->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    return sigmaSlice.size() < static_cast<int64_t>(mLimitSigma);
  }

  template <typename T1, typename T2, typename T3, typename T4>
  bool collisionHasTooFewSigmaPlus(T1 const& col, T2 const& /*sigmaPlusTable*/, T3& partitionSigmaPlus, T4& cache)
  {
    if (mLimitSigmaPlus == 0) { // sigma pluses disabled, cannot reject on them
      return false;
    }
    auto sigmaPlusSlice = partitionSigmaPlus->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    return sigmaPlusSlice.size() < static_cast<int64_t>(mLimitSigmaPlus);
  }

  template <typename T1, typename T2, typename T3, typename T4>
  bool collisionHasTooFewSigmaPlusPcm(T1 const& col, T2 const& /*sigmaPlusPcmTable*/, T3& partitionSigmaPlusPcm, T4& cache)
  {
    if (mLimitSigmaPlusPcm == 0) { // sigma pluses (PCM) disabled, cannot reject on them
      return false;
    }
    auto sigmaPlusPcmSlice = partitionSigmaPlusPcm->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    return sigmaPlusPcmSlice.size() < static_cast<int64_t>(mLimitSigmaPlusPcm);
  }

  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9>
  void processSigma(T1 const& col, T2 const& /*sigmaTable*/, T3 const& oldDaughterTable, T4& partitionSigma, T5& trackBuilder, T6& cache, T7& newSigmaTable, T8& newTrackTable, T9& newCollisionTable)
  {
    if (mLimitSigma == 0) { // sigmas disabled
      return;
    }

    auto sigmaSlice = partitionSigma->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);

    for (auto const& sigma : sigmaSlice) {
      int64_t chaDaughterRow = trackBuilder.getDaughterRow(sigma.chaDaughterId(), oldDaughterTable, newTrackTable);

      newSigmaTable.producedSigmas(newCollisionTable.producedCollision.lastIndex(),
                                   sigma.signedPt(),
                                   sigma.eta(),
                                   sigma.phi(),
                                   sigma.mass());
      newSigmaTable.producedSigmaMasks(sigma.mask());
      newSigmaTable.producedSigmaDecays(sigma.thetaStar(), sigma.psiStar(), sigma.vtxX(), sigma.vtxY(), sigma.vtxZ(), chaDaughterRow);
      fillSigmaExtensions(sigma, newSigmaTable);
    }
  }

  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9>
  void processSigmaPlus(T1 const& col, T2 const& /*sigmaPlusTable*/, T3 const& oldDaughterTable, T4& partitionSigmaPlus, T5& trackBuilder, T6& cache, T7& newSigmaPlusTable, T8& newTrackTable, T9& newCollisionTable)
  {
    if (mLimitSigmaPlus == 0) { // sigma pluses disabled
      return;
    }

    auto sigmaPlusSlice = partitionSigmaPlus->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);

    for (auto const& sigmaPlus : sigmaPlusSlice) {
      int64_t chaDaughterRow = trackBuilder.getDaughterRow(sigmaPlus.chaDaughterId(), oldDaughterTable, newTrackTable);

      newSigmaPlusTable.producedSigmaPluses(newCollisionTable.producedCollision.lastIndex(),
                                            sigmaPlus.signedPt(),
                                            sigmaPlus.eta(),
                                            sigmaPlus.phi(),
                                            sigmaPlus.mass());
      newSigmaPlusTable.producedSigmaPlusMasks(sigmaPlus.mask());
      newSigmaPlusTable.producedSigmaPlusDecays(sigmaPlus.thetaStar(), sigmaPlus.psiStar(), sigmaPlus.vtxX(), sigmaPlus.vtxY(), sigmaPlus.vtxZ(), chaDaughterRow);
      fillSigmaPlusExtensions(sigmaPlus, newSigmaPlusTable);
    }
  }

  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11, typename T12, typename T13, typename T14, typename T15>
  void processSigmaWithMc(T1 const& col, T2 const& /*sigmaTable*/, T3 const& oldDaughterTable, T4& partitionSigma, T5& trackBuilder, T6& cache, T7& newSigmaTable, T8& newTrackTable, T9& newCollisionTable,
                          T10& mcBuilder, T11 const& mcCols, T12 const& mcParticles, T13 const& mcMothers, T14 const& mcPartonicMothers, T15& mcProducts)
  {
    if (mLimitSigma == 0) {
      return;
    }

    auto sigmaSlice = partitionSigma->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);

    // copy the mc label of every new daughter row, so FDaughterLabels stays joinable with FDaughters
    auto copyDaughterLabel = [&](auto const& dau) { mcBuilder.fillDaughterWithLabel(dau, mcCols, mcParticles, mcMothers, mcPartonicMothers, mcProducts); };

    for (auto const& sigma : sigmaSlice) {
      int64_t chaDaughterRow = trackBuilder.getDaughterRow(sigma.chaDaughterId(), oldDaughterTable, newTrackTable, copyDaughterLabel);

      newSigmaTable.producedSigmas(newCollisionTable.producedCollision.lastIndex(),
                                   sigma.signedPt(),
                                   sigma.eta(),
                                   sigma.phi(),
                                   sigma.mass());
      newSigmaTable.producedSigmaMasks(sigma.mask());
      newSigmaTable.producedSigmaDecays(sigma.thetaStar(), sigma.psiStar(), sigma.vtxX(), sigma.vtxY(), sigma.vtxZ(), chaDaughterRow);
      fillSigmaExtensions(sigma, newSigmaTable);
      mcBuilder.fillSigmaWithLabel(sigma, mcCols, mcParticles, mcMothers, mcPartonicMothers, mcProducts);
    }
  }

  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11, typename T12, typename T13, typename T14, typename T15>
  void processSigmaPlusWithMc(T1 const& col, T2 const& /*sigmaPlusTable*/, T3 const& oldDaughterTable, T4& partitionSigmaPlus, T5& trackBuilder, T6& cache, T7& newSigmaPlusTable, T8& newTrackTable, T9& newCollisionTable,
                              T10& mcBuilder, T11 const& mcCols, T12 const& mcParticles, T13 const& mcMothers, T14 const& mcPartonicMothers, T15& mcProducts)
  {
    if (mLimitSigmaPlus == 0) {
      return;
    }

    auto sigmaPlusSlice = partitionSigmaPlus->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);

    // copy the mc label of every new daughter row, so FDaughterLabels stays joinable with FDaughters
    auto copyDaughterLabel = [&](auto const& dau) { mcBuilder.fillDaughterWithLabel(dau, mcCols, mcParticles, mcMothers, mcPartonicMothers, mcProducts); };

    for (auto const& sigmaPlus : sigmaPlusSlice) {
      int64_t chaDaughterRow = trackBuilder.getDaughterRow(sigmaPlus.chaDaughterId(), oldDaughterTable, newTrackTable, copyDaughterLabel);

      newSigmaPlusTable.producedSigmaPluses(newCollisionTable.producedCollision.lastIndex(),
                                            sigmaPlus.signedPt(),
                                            sigmaPlus.eta(),
                                            sigmaPlus.phi(),
                                            sigmaPlus.mass());
      newSigmaPlusTable.producedSigmaPlusMasks(sigmaPlus.mask());
      newSigmaPlusTable.producedSigmaPlusDecays(sigmaPlus.thetaStar(), sigmaPlus.psiStar(), sigmaPlus.vtxX(), sigmaPlus.vtxY(), sigmaPlus.vtxZ(), chaDaughterRow);
      fillSigmaPlusExtensions(sigmaPlus, newSigmaPlusTable);
      mcBuilder.fillSigmaPlusWithLabel(sigmaPlus, mcCols, mcParticles, mcMothers, mcPartonicMothers, mcProducts);
    }
  }

  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9>
  void processSigmaPlusPcm(T1 const& col, T2 const& /*sigmaPlusPcmTable*/, T3 const& oldDaughterTable, T4& partitionSigmaPlusPcm, T5& trackBuilder, T6& cache, T7& newSigmaPlusPcmTable, T8& newTrackTable, T9& newCollisionTable)
  {
    if (mLimitSigmaPlusPcm == 0) { // sigma pluses (PCM) disabled
      return;
    }

    auto sigmaPlusPcmSlice = partitionSigmaPlusPcm->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);

    for (auto const& sigmaPlusPcm : sigmaPlusPcmSlice) {
      int64_t chaDaughterRow = trackBuilder.getDaughterRow(sigmaPlusPcm.chaDaughterId(), oldDaughterTable, newTrackTable);

      newSigmaPlusPcmTable.producedSigmaPlusPcms(newCollisionTable.producedCollision.lastIndex(),
                                                 sigmaPlusPcm.signedPt(),
                                                 sigmaPlusPcm.eta(),
                                                 sigmaPlusPcm.phi(),
                                                 sigmaPlusPcm.mass());
      newSigmaPlusPcmTable.producedSigmaPlusPcmMasks(sigmaPlusPcm.mask());
      newSigmaPlusPcmTable.producedSigmaPlusPcmDecays(sigmaPlusPcm.thetaStar(), sigmaPlusPcm.psiStar(), sigmaPlusPcm.decayMass(), sigmaPlusPcm.vtxX(), sigmaPlusPcm.vtxY(), sigmaPlusPcm.vtxZ(), chaDaughterRow);
      fillSigmaPlusPcmExtensions(sigmaPlusPcm, newSigmaPlusPcmTable);
    }
  }

  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11, typename T12, typename T13, typename T14, typename T15>
  void processSigmaPlusPcmWithMc(T1 const& col, T2 const& /*sigmaPlusPcmTable*/, T3 const& oldDaughterTable, T4& partitionSigmaPlusPcm, T5& trackBuilder, T6& cache, T7& newSigmaPlusPcmTable, T8& newTrackTable, T9& newCollisionTable,
                                 T10& mcBuilder, T11 const& mcCols, T12 const& mcParticles, T13 const& mcMothers, T14 const& mcPartonicMothers, T15& mcProducts)
  {
    if (mLimitSigmaPlusPcm == 0) {
      return;
    }

    auto sigmaPlusPcmSlice = partitionSigmaPlusPcm->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);

    // copy the mc label of every new daughter row, so FDaughterLabels stays joinable with FDaughters
    auto copyDaughterLabel = [&](auto const& dau) { mcBuilder.fillDaughterWithLabel(dau, mcCols, mcParticles, mcMothers, mcPartonicMothers, mcProducts); };

    for (auto const& sigmaPlusPcm : sigmaPlusPcmSlice) {
      int64_t chaDaughterRow = trackBuilder.getDaughterRow(sigmaPlusPcm.chaDaughterId(), oldDaughterTable, newTrackTable, copyDaughterLabel);

      newSigmaPlusPcmTable.producedSigmaPlusPcms(newCollisionTable.producedCollision.lastIndex(),
                                                 sigmaPlusPcm.signedPt(),
                                                 sigmaPlusPcm.eta(),
                                                 sigmaPlusPcm.phi(),
                                                 sigmaPlusPcm.mass());
      newSigmaPlusPcmTable.producedSigmaPlusPcmMasks(sigmaPlusPcm.mask());
      newSigmaPlusPcmTable.producedSigmaPlusPcmDecays(sigmaPlusPcm.thetaStar(), sigmaPlusPcm.psiStar(), sigmaPlusPcm.decayMass(), sigmaPlusPcm.vtxX(), sigmaPlusPcm.vtxY(), sigmaPlusPcm.vtxZ(), chaDaughterRow);
      fillSigmaPlusPcmExtensions(sigmaPlusPcm, newSigmaPlusPcmTable);
      mcBuilder.fillSigmaPlusPcmWithLabel(sigmaPlusPcm, mcCols, mcParticles, mcMothers, mcPartonicMothers, mcProducts);
    }
  }

 private:
  template <typename T1, typename T2>
  void fillSigmaPlusExtensions(T1 const& sigmaPlus, T2& newSigmaPlusTable)
  {
    if constexpr (requires(T1 t) { t.transRadius(); }) {
      newSigmaPlusTable.producedSigmaPlusExtras(sigmaPlus.kinkAngle(),
                                                sigmaPlus.dcaDaugToPV(),
                                                sigmaPlus.dcaMothToPV(),
                                                sigmaPlus.decayVtxX(),
                                                sigmaPlus.decayVtxY(),
                                                sigmaPlus.decayVtxZ(),
                                                sigmaPlus.transRadius(),
                                                sigmaPlus.dcaKinkTopo(),
                                                sigmaPlus.dauTpcNSigmaPr(),
                                                sigmaPlus.dauTpcNSigmaPi(),
                                                sigmaPlus.dauTofNSigmaPr(),
                                                sigmaPlus.ptOriginal(),
                                                sigmaPlus.itsClusterSizes());
    }
    if constexpr (requires(T1 t) { t.tofLengthDau(); }) {
      newSigmaPlusTable.producedSigmaPlusTofPids(sigmaPlus.tofMinusEvTime(), sigmaPlus.tofLengthMoth(), sigmaPlus.tofPMoth(), sigmaPlus.tofLengthDau(),
                                                 sigmaPlus.tofExpMomDau(), sigmaPlus.dauTofEvTimeErr(), sigmaPlus.tofDauDeltaBc());
    }
  }

  // extras and TOF decay chain (FSigmaExtras / FSigmaTofPids), only when the input sigma table is joined with them
  template <typename T1, typename T2>
  void fillSigmaExtensions(T1 const& sigma, T2& newSigmaTable)
  {
    if constexpr (requires(T1 t) { t.transRadius(); }) {
      newSigmaTable.producedSigmaExtras(sigma.kinkAngle(), sigma.dcaDaugToPV(), sigma.dcaMothToPV(), sigma.decayVtxX(), sigma.decayVtxY(),
                                        sigma.decayVtxZ(), sigma.transRadius());
    }
    if constexpr (requires(T1 t) { t.tofLengthDau(); }) {
      newSigmaTable.producedSigmaTofPids(sigma.tofMinusEvTime(), sigma.tofLengthMoth(), sigma.tofPMoth(), sigma.tofLengthDau(),
                                         sigma.tofExpMomDau(), sigma.dauTofEvTimeErr(), sigma.tofDauDeltaBc());
    }
  }

  template <typename T1, typename T2>
  void fillSigmaPlusPcmExtensions(T1 const& sigmaPlusPcm, T2& newSigmaPlusPcmTable)
  {
    if constexpr (requires(T1 t) { t.mlScore(); }) {
      newSigmaPlusPcmTable.producedSigmaPlusPcmMlScores(sigmaPlusPcm.mlScore());
    }
    if constexpr (requires(T1 t) { t.pxMissPhoton(); }) {
      newSigmaPlusPcmTable.producedSigmaPlusPcmExtras(sigmaPlusPcm.flightDirTilt(),
                                                      sigmaPlusPcm.dcaMothToPV(),
                                                      sigmaPlusPcm.dauDcaXY(),
                                                      sigmaPlusPcm.dauDcaZ(),
                                                      sigmaPlusPcm.dauTpcNSigmaPr(),
                                                      sigmaPlusPcm.dauTofNSigmaPr(),
                                                      sigmaPlusPcm.dauItsNCls(),
                                                      sigmaPlusPcm.dauItsChi2NCl(),
                                                      sigmaPlusPcm.kfDevDauPhoton(),
                                                      sigmaPlusPcm.kfDcaDauPhoton(),
                                                      sigmaPlusPcm.kfSigmaXYDecVtx(),
                                                      sigmaPlusPcm.kfSigmaZDecVtx(),
                                                      sigmaPlusPcm.photonDcaZToPV(),
                                                      sigmaPlusPcm.photonDcaToPV(),
                                                      sigmaPlusPcm.photonLegMinDcaXY(),
                                                      sigmaPlusPcm.photonLegMinDcaZ(),
                                                      sigmaPlusPcm.photonMinItsNCls(),
                                                      sigmaPlusPcm.antiSigmaPointingAngle(),
                                                      sigmaPlusPcm.pxDau(),
                                                      sigmaPlusPcm.pyDau(),
                                                      sigmaPlusPcm.pzDau(),
                                                      sigmaPlusPcm.pxPhoton(),
                                                      sigmaPlusPcm.pyPhoton(),
                                                      sigmaPlusPcm.pzPhoton(),
                                                      sigmaPlusPcm.pxMissPhoton(),
                                                      sigmaPlusPcm.pyMissPhoton(),
                                                      sigmaPlusPcm.pzMissPhoton(),
                                                      sigmaPlusPcm.decayVtxX(),
                                                      sigmaPlusPcm.decayVtxY(),
                                                      sigmaPlusPcm.decayVtxZ(),
                                                      sigmaPlusPcm.pvX(),
                                                      sigmaPlusPcm.pvY(),
                                                      sigmaPlusPcm.photonConvX(),
                                                      sigmaPlusPcm.photonConvY(),
                                                      sigmaPlusPcm.photonConvZ(),
                                                      sigmaPlusPcm.flightDirTheta(),
                                                      sigmaPlusPcm.flightDirPhi(),
                                                      sigmaPlusPcm.flightDirCorrAngle(),
                                                      sigmaPlusPcm.massCorr());
    }
  }

  int mLimitSigma = 0;
  int mLimitSigmaPlus = 0;
  int mLimitSigmaPlusPcm = 0;
};
} // namespace o2::analysis::femto::kinkbuilder
#endif // PWGCF_FEMTO_CORE_KINKBUILDER_H_
