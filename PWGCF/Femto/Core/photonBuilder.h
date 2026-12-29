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

/// \file photonBuilder.h
/// \brief photon (PCM) builder
///
/// Default selection values: the loosest (mandatory) value of each cut matches the default
/// PWGEM photon-conversion-builder cuts, which are applied before this builder anyway; the tighter
/// values, stored as bits, cover the PWGEM analysis cuts (V0PhotonCut defaults in pcmQC), e.g.
/// cosPA 0.99 -> 0.999, TPC nSigma_e 4 -> 3, TPC chi2 5 -> 4. Exception: the minimum conversion
/// radius is 16 cm. A daughter without TPC is not rejected by the TPC cuts (keepDaughtersWithoutTpc,
/// as in EMPhotonFilter). The Armenteros-Podolanski cut defaults to qT_max = 0.01 GeV/c at
/// alpha = 0 with |alpha| < 0.95, as in PWGEM V0PhotonCut. The RZ-line cut uses eta 0.8 (the photon eta
/// filter) with margins 10 / 7 / 4 cm (PWGEM default 7 cm).
/// \author Anton Riedel, TU München, anton.riedel@tum.de

#ifndef PWGCF_FEMTO_CORE_PHOTONBUILDER_H_
#define PWGCF_FEMTO_CORE_PHOTONBUILDER_H_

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
#include <Framework/Logger.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <unordered_map>
#include <vector>

namespace o2::analysis::femto::photonbuilder
{

// filters applied in the producer task (loose pre-selection, applied before quality/PID cuts)
struct ConfPhotonFilters : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("PhotonFilters");
  o2::framework::Configurable<float> ptMin{"ptMin", 0.1f, "Minimum pT (photon-conversion-builder min_pt_v0)"};
  o2::framework::Configurable<float> ptMax{"ptMax", 99.f, "Maximum pT"};
  o2::framework::Configurable<float> etaMin{"etaMin", -0.8f, "Minimum eta"};
  o2::framework::Configurable<float> etaMax{"etaMax", 0.8f, "Maximum eta"};
  o2::framework::Configurable<float> phiMin{"phiMin", 0.f, "Minimum phi"};
  o2::framework::Configurable<float> phiMax{"phiMax", 1.f * o2::constants::math::TwoPI, "Maximum phi"};
  o2::framework::Configurable<float> mGammaAbsMax{"mGammaAbsMax", 1e10f, "Maximum |m_ee| of the conversion (KF) at the secondary vertex"};
};

// selection bits for photons (PCM)
// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define PHOTON_DEFAULT_BITS                                                                                                                                                                                                                                                                                                                                                             \
  o2::framework::Configurable<bool> passThrough{"passThrough", false, "If true, all photons are passed through. Bits for all selections are stored."};                                                                                                                                                                                                                                  \
  o2::framework::Configurable<std::vector<float>> cosPaMin{"cosPaMin", {0.99f, 0.995f, 0.999f}, "Minimum cosine of pointing angle (photon-conversion-builder 0.99, PWGEM analysis 0.999)"};                                                                                                                                                                                             \
  o2::framework::Configurable<std::vector<float>> dcaToPvXYAbsMax{"dcaToPvXYAbsMax", {1e10f}, "Maximum |DCAxy| of the photon (V0) to the PV (cm)"};                                                                                                                                                                                                                                     \
  o2::framework::Configurable<std::vector<float>> dcaToPvZAbsMax{"dcaToPvZAbsMax", {1e10f}, "Maximum |DCAz| of the photon (V0) to the PV (cm)"};                                                                                                                                                                                                                                        \
  o2::framework::Configurable<std::vector<float>> chi2NdfMax{"chi2NdfMax", {1e10f}, "Maximum chi2/NDF of the KF conversion vertex"};                                                                                                                                                                                                                                                    \
  o2::framework::Configurable<std::vector<float>> v0RadiusMin{"v0RadiusMin", {16.f}, "Minimum transverse radius of the conversion point (cm)"};                                                                                                                                                                                                                                         \
  o2::framework::Configurable<std::vector<float>> v0RadiusMax{"v0RadiusMax", {90.f}, "Maximum transverse radius of the conversion point (cm) (photon-conversion-builder 90)"};                                                                                                                                                                                                          \
  o2::framework::Configurable<std::vector<float>> dauAbsEtaMax{"dauAbsEtaMax", {0.9f}, "Maximum |eta| for daughter tracks (matches EMPhotonFilter maxeta_v0, though unused there)"};                                                                                                                                                                                                    \
  o2::framework::Configurable<std::vector<std::string>> dauTpcNSigmaEl{"dauTpcNSigmaEl", {"-4;4", "-3.5;3.5", "-3;3"}, "Ranges LowerLimit;UpperLimit for TPC nSigma_e of V0 daughters, required for both; either bound may be omitted (photon-conversion-builder 4, EMPhotonFilter 3.5, PWGEM analysis 3)"};                                                                            \
  o2::framework::Configurable<bool> keepDaughtersWithoutTpc{"keepDaughtersWithoutTpc", true, "If true, a daughter without a TPC signal is not rejected by the TPC electron PID cut (matches EMPhotonFilter behaviour)"};                                                                                                                                                                \
  o2::framework::Configurable<std::vector<float>> armenterosQtMax{"armenterosQtMax", {0.01f}, "Armenteros-Podolanski ellipse (alpha/armenterosAlphaMax)^2 + (qT/armenterosQtMax)^2 < 1: maximum qT (GeV/c) at alpha = 0, one bit per value (PWGEM V0PhotonCut kAP, default 0.01). Empty: cut off"};                                                                                     \
  o2::framework::Configurable<float> armenterosAlphaMax{"armenterosAlphaMax", 0.95f, "Armenteros-Podolanski ellipse: maximum |alpha| (PWGEM default 0.95), only used if armenterosQtMax is set"};                                                                                                                                                                                       \
  o2::framework::Configurable<std::vector<float>> pcaMax{"pcaMax", {3.f, 1.5f, 0.5f}, "Maximum distance of closest approach between the two legs (cm) (photon-conversion-builder 3 TPC-only / 0.5 with ITS, PWGEM V0PhotonCut kPCA 1.5). Empty: cut off"};                                                                                                                              \
  o2::framework::Configurable<std::vector<float>> rzLineMarginMax{"rzLineMarginMax", {10.f, 7.f, 4.f}, "RZ-line cut: reject conversions with |vz|*tan(theta(rzLineEtaMax)) - R_xy above this margin (cm), i.e. outside the eta acceptance in the RZ plane (PWGEM V0PhotonCut kRZLine, margin 7 cm there; photon-conversion-builder applies it with eta 0.9 and 7 cm). Empty: cut off"}; \
  o2::framework::Configurable<float> rzLineEtaMax{"rzLineEtaMax", 0.8f, "RZ-line cut: pseudorapidity defining the acceptance line (PWGEM uses the photon eta max, default 0.8), only used if rzLineMarginMax is set"};                                                                                                                                                                  \
  o2::framework::Configurable<std::vector<float>> dauTpcClsMin{"dauTpcClsMin", {}, "Minimum TPC found clusters of the V0 daughters, applied to daughters with TPC only. Empty: cut off"};                                                                                                                                                                                               \
  o2::framework::Configurable<std::vector<float>> dauTpcCrossedRowsMin{"dauTpcCrossedRowsMin", {40.f}, "Minimum TPC crossed rows of the V0 daughters, applied to daughters with TPC only (PWGEM default 40). Empty: cut off"};                                                                                                                                                          \
  o2::framework::Configurable<std::vector<float>> dauTpcChi2Max{"dauTpcChi2Max", {5.f, 4.f}, "Maximum TPC chi2/cluster of the V0 daughters, applied to daughters with TPC only (photon-conversion-builder 5, PWGEM analysis 4). Empty: cut off"};

struct ConfPhotonBits : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("PhotonBits");
  PHOTON_DEFAULT_BITS
};

#undef PHOTON_DEFAULT_BITS

// base selection for QA/analysis tasks, used to re-select already produced photons by mask
// (analogous to ConfLambdaSelection/ConfK0shortSelection in spirit, but photons have neither
// a PDG hypothesis nor a mass window)
template <auto& Prefix>
struct ConfPhotonSelection : o2::framework::ConfigurableGroup {
  std::string prefix = Prefix;
  o2::framework::Configurable<float> ptMin{"ptMin", 0.f, "Minimum pT"};
  o2::framework::Configurable<float> ptMax{"ptMax", 999.f, "Maximum pT"};
  o2::framework::Configurable<float> etaMin{"etaMin", -10.f, "Minimum eta"};
  o2::framework::Configurable<float> etaMax{"etaMax", 10.f, "Maximum eta"};
  o2::framework::Configurable<float> phiMin{"phiMin", 0.f, "Minimum phi"};
  o2::framework::Configurable<float> phiMax{"phiMax", 1.f * o2::constants::math::TwoPI, "Maximum phi"};
  o2::framework::Configurable<datatypes::PhotonMaskType> mask{"mask", 0, "Bitmask for photon selection"};
};

inline constexpr const char PrefixPhotonSelection1[] = "PhotonSelection1";
using ConfPhotonSelection1 = ConfPhotonSelection<PrefixPhotonSelection1>;

/// The different selections for photons (PCM)
enum PhotonSels {
  kCosPaMin,             ///< Min. CPA (cosine pointing angle) of the conversion to the PV
  kDcaToPvXYAbsMax,      ///< Max. |DCAxy| of the photon to the PV
  kDcaToPvZAbsMax,       ///< Max. |DCAz| of the photon to the PV
  kChi2NdfMax,           ///< Max. chi2/NDF of the KF conversion vertex
  kV0RadiusMin,          ///< Min. transverse radius of the conversion point
  kV0RadiusMax,          ///< Max. transverse radius of the conversion point
  kDauAbsEtaMax,         ///< Max. absolute pseudorapidity of the daughters
  kDauTpcNSigmaEl,       ///< TPC electron PID, required for both daughters
  kArmenterosQtMax,      ///< Armenteros-Podolanski ellipse (qT limit scaled by alpha)
  kPcaMax,               ///< Max. distance of closest approach between the legs
  kRzLineMarginMax,      ///< Conversion point inside the eta acceptance in the RZ plane
  kDauTpcCrossedRowsMin, ///< Min. TPC crossed rows of the daughters (with TPC)
  kDauTpcChi2Max,        ///< Max. TPC chi2/cluster of the daughters (with TPC)
  kDauTpcClsMin,         ///< Min. TPC found clusters of the daughters (with TPC)
  kPhotonSelsMax
};

inline constexpr char PhotonSelHistName[] = "hPhotonSelection";
inline constexpr char PhotonSelsName[] = "Photon selection object";
const std::unordered_map<PhotonSels, std::string> photonSelectionNames = {
  {kCosPaMin, "Min. CPA (cosine pointing angle)"},
  {kDcaToPvXYAbsMax, "Max. |DCAxy| to PV"},
  {kDcaToPvZAbsMax, "Max. |DCAz| to PV"},
  {kChi2NdfMax, "Max. chi2/NDF of conversion vertex"},
  {kV0RadiusMin, "Min. transverse radius"},
  {kV0RadiusMax, "Max. transverse radius"},
  {kDauAbsEtaMax, "Max. absolute pseudorapidity of daughters"},
  {kDauTpcNSigmaEl, "TPC electron PID for both daughters"},
  {kArmenterosQtMax, "Armenteros-Podolanski ellipse (max. qT)"},
  {kPcaMax, "Max. DCA between legs"},
  {kRzLineMarginMax, "RZ-line margin"},
  {kDauTpcCrossedRowsMin, "Min. TPC crossed rows of daughters"},
  {kDauTpcChi2Max, "Max. TPC chi2/cluster of daughters"},
  {kDauTpcClsMin, "Min. TPC found clusters of daughters"},
};

// enum for all photon (pre)filters (loose pre-selection, applied before quality/PID cuts)
enum PhotonFilters {
  kPtMin,
  kPtMax,
  kEtaMin,
  kEtaMax,
  kPhiMin,
  kPhiMax,
  kMGammaAbsMax,
  kPhotonFiltersMax
};

inline constexpr char PhotonFilterHistName[] = "hPhotonFilters";
const std::unordered_map<PhotonFilters, std::string> photonFilterNames = {
  {kPtMin, "ptMin"},
  {kPtMax, "ptMax"},
  {kEtaMin, "etaMin"},
  {kEtaMax, "etaMax"},
  {kPhiMin, "phiMin"},
  {kPhiMax, "phiMax"},
  {kMGammaAbsMax, "mGammaAbsMax"},
};

/// \brief Cut class to contain and execute all cuts applied to PCM photons (V0PhotonsKF)
template <auto& SelectionHistName, auto& FilterHistName>
class PhotonSelection : public baseselection::BaseSelection<float, datatypes::PhotonMaskType, kPhotonSelsMax>
{
 public:
  PhotonSelection() = default;
  ~PhotonSelection() override = default;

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
    mMGammaAbsMax = filter.mGammaAbsMax.value;
    mKeepDaughtersWithoutTpc = config.keepDaughtersWithoutTpc.value;

    this->addSelection(kCosPaMin, photonSelectionNames.at(kCosPaMin), config.cosPaMin.value, limits::kLowerLimit, true, true, false);
    this->addSelection(kDcaToPvXYAbsMax, photonSelectionNames.at(kDcaToPvXYAbsMax), config.dcaToPvXYAbsMax.value, limits::kAbsUpperLimit, true, true, false);
    this->addSelection(kDcaToPvZAbsMax, photonSelectionNames.at(kDcaToPvZAbsMax), config.dcaToPvZAbsMax.value, limits::kAbsUpperLimit, true, true, false);
    this->addSelection(kChi2NdfMax, photonSelectionNames.at(kChi2NdfMax), config.chi2NdfMax.value, limits::kUpperLimit, true, true, false);
    this->addSelection(kV0RadiusMin, photonSelectionNames.at(kV0RadiusMin), config.v0RadiusMin.value, limits::kLowerLimit, true, true, false);
    this->addSelection(kV0RadiusMax, photonSelectionNames.at(kV0RadiusMax), config.v0RadiusMax.value, limits::kUpperLimit, true, true, false);
    this->addSelection(kDauAbsEtaMax, photonSelectionNames.at(kDauAbsEtaMax), config.dauAbsEtaMax.value, limits::kAbsUpperLimit, true, true, false);
    this->addSelection(kDauTpcNSigmaEl, photonSelectionNames.at(kDauTpcNSigmaEl), config.dauTpcNSigmaEl.value, true, true, false, limits::kInsideRange);
    const std::string tpcComment = mKeepDaughtersWithoutTpc ? "keepDaughtersWithoutTpc = 1, TPC not required, a daughter without TPC passes"
                                                            : "keepDaughtersWithoutTpc = 0, TPC required for both daughters";
    this->addComments(kDauTpcNSigmaEl, tpcComment);

    mArmenterosAlphaMax = config.armenterosAlphaMax.value;
    if (!config.armenterosQtMax.value.empty() && mArmenterosAlphaMax <= 0.f) {
      LOG(fatal) << "armenterosAlphaMax has to be > 0, got " << mArmenterosAlphaMax;
    }
    this->addSelection(kArmenterosQtMax, photonSelectionNames.at(kArmenterosQtMax), config.armenterosQtMax.value, limits::kUpperLimit, true, true, false);
    this->addComments(kArmenterosQtMax, "ellipse (alpha/armenterosAlphaMax)^2 + (qT/qTmax)^2 < 1, armenterosAlphaMax = " + std::to_string(mArmenterosAlphaMax));
    this->addSelection(kPcaMax, photonSelectionNames.at(kPcaMax), config.pcaMax.value, limits::kUpperLimit, true, true, false);
    mRzLineTanTheta = std::tan(2.f * std::atan(std::exp(-config.rzLineEtaMax.value)));
    this->addSelection(kRzLineMarginMax, photonSelectionNames.at(kRzLineMarginMax), config.rzLineMarginMax.value, limits::kUpperLimit, true, true, false);
    this->addComments(kRzLineMarginMax, "rzLineEtaMax = " + std::to_string(config.rzLineEtaMax.value));
    this->addSelection(kDauTpcCrossedRowsMin, photonSelectionNames.at(kDauTpcCrossedRowsMin), config.dauTpcCrossedRowsMin.value, limits::kLowerLimit, true, true, false);
    this->addComments(kDauTpcCrossedRowsMin, tpcComment);
    this->addSelection(kDauTpcChi2Max, photonSelectionNames.at(kDauTpcChi2Max), config.dauTpcChi2Max.value, limits::kUpperLimit, true, true, false);
    this->addComments(kDauTpcChi2Max, tpcComment);
    this->addSelection(kDauTpcClsMin, photonSelectionNames.at(kDauTpcClsMin), config.dauTpcClsMin.value, limits::kLowerLimit, true, true, false);
    this->addComments(kDauTpcClsMin, tpcComment);

    this->setupSelectionHistogram<SelectionHistName>(registry);
    this->template setupFilterHistogram<FilterHistName>(
      registry,
      {
        {photonFilterNames.at(kPtMin), mPtMin},
        {photonFilterNames.at(kPtMax), mPtMax},
        {photonFilterNames.at(kEtaMin), mEtaMin},
        {photonFilterNames.at(kEtaMax), mEtaMax},
        {photonFilterNames.at(kPhiMin), mPhiMin},
        {photonFilterNames.at(kPhiMax), mPhiMax},
        {photonFilterNames.at(kMGammaAbsMax), mMGammaAbsMax},
      });
  }

  template <typename T1, typename T2>
  void applySelections(T1 const& photon, T2 const& /*v0legs*/)
  {
    this->reset();
    this->evaluateObservable(kCosPaMin, photon.cospa());
    this->evaluateObservable(kDcaToPvXYAbsMax, photon.dcaXYtopv());
    this->evaluateObservable(kDcaToPvZAbsMax, photon.dcaZtopv());
    this->evaluateObservable(kChi2NdfMax, photon.chiSquareNDF());
    this->evaluateObservable(kV0RadiusMin, photon.v0radius());
    this->evaluateObservable(kV0RadiusMax, photon.v0radius());

    auto posDaughter = photon.template posTrack_as<T2>();
    auto negDaughter = photon.template negTrack_as<T2>();

    std::array<float, 2> etaAbsDaughters = {std::fabs(posDaughter.eta()), std::fabs(negDaughter.eta())};
    this->evaluateObservable(kDauAbsEtaMax, *std::max_element(etaAbsDaughters.begin(), etaAbsDaughters.end()));

    // TPC electron PID: evaluate only when a TPC signal is available, matching
    // EMPhotonFilter::isSelectedSecondary(), which never rejects a daughter without TPC.
    // Without TPC, feed a value that passes (keepDaughtersWithoutTpc) or fails every range instead
    // of skipping evaluation entirely, so this (always mandatory) cut cannot silently let the
    // candidate through. Pass: a value inside all ranges (0 is not, for an asymmetric range such
    // as "0.5;4"). Fail: NaN, since any comparison with NaN is false -- unlike max(), it also
    // fails a range with an open upper bound (e.g. "-3;")
    // Both legs use the same ranges, so a single bit is stored: a range is passed only if both legs pass it
    auto daughterTpcEl = [this](bool hasTpc, float tpcNSigmaEl) -> float {
      if (hasTpc) {
        return tpcNSigmaEl;
      }
      return mKeepDaughtersWithoutTpc ? this->getValueInsideAllRanges(kDauTpcNSigmaEl) : std::numeric_limits<float>::quiet_NaN();
    };
    this->evaluateObservable(kDauTpcNSigmaEl,
                             daughterTpcEl(posDaughter.hasTPC(), posDaughter.tpcNSigmaEl()),
                             daughterTpcEl(negDaughter.hasTPC(), negDaughter.tpcNSigmaEl()));

    // Armenteros-Podolanski ellipse (alpha/alphaMax)^2 + (qT/qTMax)^2 < 1, rewritten as a single
    // observable compared against the configured qTMax values: qT / sqrt(1 - (alpha/alphaMax)^2) < qTMax.
    // Outside |alpha| < alphaMax no qTMax can pass, so feed max() (fails every finite upper limit)
    const float alphaRatio = photon.alpha() / mArmenterosAlphaMax;
    const float apScale = 1.f - alphaRatio * alphaRatio;
    this->evaluateObservable(kArmenterosQtMax, apScale > 0.f ? photon.qtarm() / std::sqrt(apScale) : std::numeric_limits<float>::max());

    this->evaluateObservable(kPcaMax, photon.pca());

    // PWGEM kRZLine passes if R_xy > |vz| * tan(theta) - margin, i.e. if |vz| * tan(theta) - R_xy < margin
    this->evaluateObservable(kRzLineMarginMax, std::fabs(photon.vz()) * mRzLineTanTheta - photon.v0radius());

    // leg TPC track-quality cuts, as in PWGEM V0PhotonCut: applied to the worst leg among those with TPC
    // (legs can be ITS-only). A leg without TPC is skipped only if keepDaughtersWithoutTpc is set;
    // otherwise feed NaN, which fails every limit -- same convention as the TPC electron PID above.
    // If no leg has TPC (and they are kept), feed a value that passes: max() for the lower limits on
    // crossed rows and found clusters, lowest() for the upper limit on chi2
    float tpcCrossedRowsMin = std::numeric_limits<float>::max();
    float tpcChi2Max = std::numeric_limits<float>::lowest();
    float tpcClsMin = std::numeric_limits<float>::max();
    for (auto const& daughter : {posDaughter, negDaughter}) {
      if (daughter.hasTPC()) {
        tpcCrossedRowsMin = std::min(tpcCrossedRowsMin, static_cast<float>(daughter.tpcNClsCrossedRows()));
        tpcChi2Max = std::max(tpcChi2Max, daughter.tpcChi2NCl());
        tpcClsMin = std::min(tpcClsMin, static_cast<float>(daughter.tpcNClsFound()));
      } else if (!mKeepDaughtersWithoutTpc) {
        tpcCrossedRowsMin = std::numeric_limits<float>::quiet_NaN();
        tpcChi2Max = std::numeric_limits<float>::quiet_NaN();
        tpcClsMin = std::numeric_limits<float>::quiet_NaN();
        break;
      }
    }
    this->evaluateObservable(kDauTpcCrossedRowsMin, tpcCrossedRowsMin);
    this->evaluateObservable(kDauTpcChi2Max, tpcChi2Max);
    this->evaluateObservable(kDauTpcClsMin, tpcClsMin);

    this->assembleBitmask<SelectionHistName>();
  }

  template <typename T>
  bool checkFilters(const T& photon) const
  {
    bool pass = true;
    bool p = false;

    p = photon.pt() > mPtMin;
    this->template fillFilter<FilterHistName>(kPtMin, p);
    pass &= p;

    p = photon.pt() < mPtMax;
    this->template fillFilter<FilterHistName>(kPtMax, p);
    pass &= p;

    p = photon.eta() > mEtaMin;
    this->template fillFilter<FilterHistName>(kEtaMin, p);
    pass &= p;

    p = photon.eta() < mEtaMax;
    this->template fillFilter<FilterHistName>(kEtaMax, p);
    pass &= p;

    p = photon.phi() > mPhiMin;
    this->template fillFilter<FilterHistName>(kPhiMin, p);
    pass &= p;

    p = photon.phi() < mPhiMax;
    this->template fillFilter<FilterHistName>(kPhiMax, p);
    pass &= p;

    p = std::fabs(photon.mGamma()) < mMGammaAbsMax;
    this->template fillFilter<FilterHistName>(kMGammaAbsMax, p);
    pass &= p;

    this->template fillFilterSummary<FilterHistName>(pass);

    return this->isPassThrough() || pass;
  }

 protected:
  // kinematic filters
  float mPtMin = 0.f;
  float mPtMax = 99.f;
  float mEtaMin = -10.f;
  float mEtaMax = 10.f;
  float mPhiMin = 0.f;
  float mPhiMax = o2::constants::math::TwoPI;
  float mMGammaAbsMax = 1e10f;

  bool mKeepDaughtersWithoutTpc = true;
  float mArmenterosAlphaMax = 0.95f;
  float mRzLineTanTheta = 1.f;
};

struct PhotonBuilderProducts : o2::framework::ProducesGroup {
  o2::framework::Produces<o2::aod::FPhotons> producedPhotons;
  o2::framework::Produces<o2::aod::FLitePhotons> producedLitePhotons;
  o2::framework::Produces<o2::aod::FPhotonMasks> producedPhotonMasks;
  o2::framework::Produces<o2::aod::FPhotonExtras> producedPhotonExtras;
};

struct ConfPhotonTables : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("PhotonTables");
  o2::framework::Configurable<int> producePhotons{"producePhotons", -1, "Produce Photons (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceLitePhotons{"produceLitePhotons", -1, "Produce LitePhotons (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> producePhotonMasks{"producePhotonMasks", -1, "Produce PhotonMasks (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> producePhotonExtras{"producePhotonExtras", -1, "Produce PhotonExtras (-1: auto; 0 off; 1 on)"};
};

/// \brief Builder for PCM photons (V0PhotonsKF + V0Legs, from PWGEM/PhotonMeson)
///
/// Unlike the strangeness V0 builder, daughter (conversion electron) tracks are, for now, not
/// indexed into FTracks: the legs (V0Legs) are TPC-only tracks, so they cannot be confused for
/// (i.e. share hits with/be the same reconstructed object as) a global track the way two V0
/// daughters or a track and a V0 daughter can -- there is no detector-overlap effect for close
/// pair rejection to correct for. Only photon-level kinematics plus daughter PID/quality
/// diagnostics (FPhotonExtras) are stored.
class PhotonBuilder
{
 public:
  PhotonBuilder() = default;
  ~PhotonBuilder() = default;

  template <typename T1, typename T2, typename T3, typename T4>
  void init(o2::framework::HistogramRegistry* registry, T1& config, T2& filter, T3& table, T4& initContext)
  {
    LOG(info) << "Initialize femto photon (PCM) builder...";
    mProducePhotons = utils::enableTable("FPhotons_001", table.producePhotons.value, initContext);
    mProduceLitePhotons = utils::enableTable("FLitePhotons_001", table.produceLitePhotons.value, initContext);
    mProducePhotonMasks = utils::enableTable("FPhotonMasks_001", table.producePhotonMasks.value, initContext);
    mProducePhotonExtras = utils::enableTable("FPhotonExtras_001", table.producePhotonExtras.value, initContext);

    if (mProducePhotons && mProduceLitePhotons) {
      LOG(fatal) << "FPhotons and FLitePhotons are mutually exclusive -- enable only one. "
                 << "FLitePhotons is meant to replace FPhotons at the producer stage (for better compression in derived data).";
    }
    if (mProducePhotons || mProduceLitePhotons || mProducePhotonMasks || mProducePhotonExtras) {
      mFillAnyTable = true;
    } else {
      LOG(info) << "No tables configured, Selection object will not be configured...";
      LOG(info) << "Initialization done...";
      return;
    }
    mPhotonSelection.configure(registry, config, filter);
    mPhotonSelection.printSelections(static_cast<const char*>(PhotonSelsName));
    LOG(info) << "Initialization done...";
  }

  template <modes::System system, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6>
  void fillPhotons(T1 const& col, T2& collisionBuilder, T3& collisionProducts, T4& photonProducts, T5 const& photons, T6 const& v0legs)
  {
    if (!mFillAnyTable) {
      return;
    }
    for (const auto& photon : photons) {
      if (!mPhotonSelection.checkFilters(photon)) {
        continue;
      }
      mPhotonSelection.applySelections(photon, v0legs);
      if (!mPhotonSelection.passesAllRequiredSelections()) {
        continue;
      }
      collisionBuilder.template fillCollision<system>(collisionProducts, col);
      this->fillPhoton(collisionBuilder, photonProducts, photon, v0legs);
    }
  }

  /// tracks: the full (not sliced) track table joined with McTrackLabels, the legs are matched to the generated
  /// particles through the track they were built from
  template <modes::System system, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10>
  void fillMcPhotons(T1 const& col, T2& collisionBuilder, T3& collisionProducts, T4 const& mcCols, T5& photonProducts, T6 const& photons, T7 const& v0legs,
                     T8 const& tracks, T9 const& mcParticles, auto& mcBuilder, T10& mcProducts)
  {
    if (!mFillAnyTable) {
      return;
    }
    for (const auto& photon : photons) {
      if (!mPhotonSelection.checkFilters(photon)) {
        continue;
      }
      mPhotonSelection.applySelections(photon, v0legs);
      if (!mPhotonSelection.passesAllRequiredSelections()) {
        continue;
      }
      collisionBuilder.template fillMcCollision<system>(collisionProducts, col, mcCols, mcProducts, mcBuilder);
      this->fillPhoton(collisionBuilder, photonProducts, photon, v0legs);
      mcBuilder.template fillMcPhotonWithLabel<system>(photon, v0legs, tracks, mcParticles, mcCols, mcProducts);
    }
  }

  [[nodiscard]] bool fillAnyTable() const { return mFillAnyTable; }
  [[nodiscard]] bool isPassThrough() const { return mPhotonSelection.isPassThrough(); }

 private:
  template <typename T1, typename T2, typename T3, typename T4>
  void fillPhoton(T1& collisionBuilder, T2& photonProducts, T3 const& photon, T4 const& /*v0legs*/)
  {
    if (mProducePhotons) {
      photonProducts.producedPhotons(collisionBuilder.collisionIndex(),
                                     photon.pt(),
                                     photon.eta(),
                                     photon.phi());
    }
    if (mProduceLitePhotons) {
      photonProducts.producedLitePhotons(collisionBuilder.collisionIndex(),
                                         o2::aod::femtobase::lite::binUnsignedPt(photon.pt()),
                                         o2::aod::femtobase::lite::binEta(photon.eta()),
                                         o2::aod::femtobase::lite::binPhi(photon.phi()));
    }
    if (mProducePhotonMasks) {
      photonProducts.producedPhotonMasks(mPhotonSelection.getBitmask());
    }
    if (mProducePhotonExtras) {
      auto posDaughter = photon.template posTrack_as<T4>();
      auto negDaughter = photon.template negTrack_as<T4>();
      photonProducts.producedPhotonExtras(
        photon.cospa(),
        photon.dcaXYtopv(),
        photon.dcaZtopv(),
        photon.chiSquareNDF(),
        photon.v0radius(),
        posDaughter.pt(),
        negDaughter.pt(),
        posDaughter.tpcInnerParam(),
        negDaughter.tpcInnerParam(),
        posDaughter.tpcSignal(),
        negDaughter.tpcSignal(),
        posDaughter.tpcNSigmaEl(),
        negDaughter.tpcNSigmaEl(),
        photon.vx(),
        photon.vy(),
        photon.vz(),
        photon.alpha(),
        photon.qtarm(),
        photon.pca(),
        static_cast<int16_t>(posDaughter.tpcNClsCrossedRows()),
        static_cast<int16_t>(negDaughter.tpcNClsCrossedRows()),
        static_cast<int16_t>(posDaughter.tpcNClsFound()),
        static_cast<int16_t>(negDaughter.tpcNClsFound()),
        posDaughter.tpcChi2NCl(),
        negDaughter.tpcChi2NCl(),
        posDaughter.itsClusterMap(),
        negDaughter.itsClusterMap());
    }
  }

  PhotonSelection<PhotonSelHistName, PhotonFilterHistName> mPhotonSelection;
  bool mFillAnyTable = false;
  bool mProducePhotons = false;
  bool mProduceLitePhotons = false;
  bool mProducePhotonMasks = false;
  bool mProducePhotonExtras = false;
};

} // namespace o2::analysis::femto::photonbuilder
#endif // PWGCF_FEMTO_CORE_PHOTONBUILDER_H_
