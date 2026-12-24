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

/// \file cascadeBuilder.h
/// \brief cascade builder
/// \author anton.riedel@tum.de, TU München, anton.riedel@tum.de

#ifndef PWGCF_FEMTO_CORE_CASCADEBUILDER_H_
#define PWGCF_FEMTO_CORE_CASCADEBUILDER_H_

#include "PWGCF/Femto/Core/baseSelection.h"
#include "PWGCF/Femto/Core/dataTypes.h"
#include "PWGCF/Femto/Core/decayKinematics.h"
#include "PWGCF/Femto/Core/femtoUtils.h"
#include "PWGCF/Femto/Core/modes.h"
#include "PWGCF/Femto/Core/selectionContainer.h"
#include "PWGCF/Femto/DataModel/FemtoTables.h"

#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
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

namespace o2::analysis::femto::cascadebuilder
{
struct ConfCascadeFilters : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("CascadeFilters");
  o2::framework::Configurable<float> ptMin{"ptMin", 0.f, "Minimum pT"};
  o2::framework::Configurable<float> ptMax{"ptMax", 99.f, "Maximum pT"};
  o2::framework::Configurable<float> etaMin{"etaMin", -10.f, "Minimum eta"};
  o2::framework::Configurable<float> etaMax{"etaMax", 10.f, "Maximum eta"};
  o2::framework::Configurable<float> phiMin{"phiMin", 0.f, "Minimum phi"};
  o2::framework::Configurable<float> phiMax{"phiMax", 1.f * o2::constants::math::TwoPI, "Maximum phi"};
  o2::framework::Configurable<float> massXiMin{"massXiMin", 1.2f, "Minimum Xi mass"};
  o2::framework::Configurable<float> massXiMax{"massXiMax", 1.4f, "Maximum Xi mass"};

  o2::framework::Configurable<float> massOmegaMin{"massOmegaMin", 1.5f, "Minimum Omega mass"};
  o2::framework::Configurable<float> massOmegaMax{"massOmegaMax", 1.9f, "Maximum Omega mass"};
};

// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define CASCADE_DEFAULT_BITS                                                                                                                                                                                                                                                            \
  o2::framework::Configurable<bool> passThrough{"passThrough", false, "If true, all Cascades are passed through. Bits for all selections are stored."};                                                                                                                                 \
  o2::framework::Configurable<std::vector<std::string>> cascadeCpaMin{"cascadeCpaMin", {"0.95"}, "Minimum CPA as TFormula, x=pt"};                                                                                                                                                      \
  o2::framework::Configurable<std::vector<std::string>> cascadePaMax{"cascadePaMax", {}, "Maximum pointing angle (rad) as TFormula, x=pt. Empty to disable"};                                                                                                                           \
  o2::framework::Configurable<std::vector<float>> cascadeTransRadMin{"cascadeTransRadMin", {0.9f}, "Minimum transverse radius (cm)"};                                                                                                                                                   \
  o2::framework::Configurable<std::vector<float>> cascadeDcaDauMax{"cascadeDcaDauMax", {0.25f}, "Maximum DCA between the daughters at decay vertex (cm)"};                                                                                                                              \
  o2::framework::Configurable<std::vector<float>> lambdaCpaMin{"lambdaCpaMin", {0.78f}, "Minimum cosine of pointing angle"};                                                                                                                                                            \
  o2::framework::Configurable<std::vector<float>> lambdaTransRadMin{"lambdaTransRadMin", {0.9f}, "Minimum transverse radius (cm)"};                                                                                                                                                     \
  o2::framework::Configurable<std::vector<float>> lambdaDcaDauMax{"lambdaDcaDauMax", {0.5f}, "Maximum DCA between the daughters at decay vertex (cm)"};                                                                                                                                 \
  o2::framework::Configurable<std::vector<float>> lambdaDcaToPvMin{"lambdaDcaToPvMin", {0.3f}, "Minimum DCA between the lambda and primary vertex"};                                                                                                                                    \
  o2::framework::Configurable<std::vector<std::string>> lambdaMassRanges{"lambdaMassRanges", {"1.0;1.2"}, "Lambda daughter mass ranges (lower;upper) to accept -- bit is set if the cascade's mLambda falls inside the range"};                                                         \
  o2::framework::Configurable<std::vector<float>> dauAbsEtaMax{"dauAbsEtaMax", {0.8f}, "Maximum |eta| of all daughters"};                                                                                                                                                               \
  o2::framework::Configurable<std::vector<float>> dauAbsDcaxyMin{"dauAbsDcaxyMin", {0.05f}, "Minimum |DCAxy| of the daughters and bachelor from primary vertex (cm)"};                                                                                                                  \
  o2::framework::Configurable<std::vector<float>> dauTpcClustersMin{"dauTpcClustersMin", {80.f}, "Minimum number of TPC clusters for daughter tracks"};                                                                                                                                 \
  o2::framework::Configurable<std::vector<float>> protonDauPtMin{"protonDauPtMin", {0.f}, "Minimum pT of the (anti)proton Lambda daughter (GeV/c); negative daughter for antimatter"};                                                                                                  \
  o2::framework::Configurable<std::vector<float>> pionDauPtMin{"pionDauPtMin", {0.f}, "Minimum pT of the pion Lambda daughter (GeV/c); positive daughter for antimatter"};                                                                                                              \
  o2::framework::Configurable<std::vector<float>> bachelorPtMin{"bachelorPtMin", {0.f}, "Minimum pT of the bachelor (GeV/c)"};                                                                                                                                                          \
  o2::framework::Configurable<std::vector<float>> protonDauTpc{"protonDauTpc", {5.f}, "Maximum |nsigma_Proton| TPC for the (anti)proton Lambda daughter"};                                                                                                                              \
  o2::framework::Configurable<std::vector<float>> pionDauTpc{"pionDauTpc", {5.f}, "Maximum |nsigma_Pion| TPC for the pion Lambda daughter"};                                                                                                                                            \
  o2::framework::Configurable<std::vector<float>> protonDauTof{"protonDauTof", {}, "Maximum |nsigma_Proton| TOF for the (anti)proton Lambda daughter"};                                                                                                                                 \
  o2::framework::Configurable<std::vector<float>> pionDauTof{"pionDauTof", {}, "Maximum |nsigma_Pion| TOF for the pion Lambda daughter"};                                                                                                                                               \
  o2::framework::Configurable<bool> requireTof{"requireTof", false, "If true, the TOF PID cut is mandatory. For daughters with a TOF signal, the candidate is rejected on failure. For daughters without a TOF signal, the candidate is rejected unless keepTracksWithoutTof is true"}; \
  o2::framework::Configurable<bool> keepTracksWithoutTof{"keepTracksWithoutTof", true, "If true, daughters without a TOF signal pass the TOF PID cut unconditionally, overriding requireTof. If false, daughters without a TOF signal fail the TOF cut (and are rejected if requireTof is true)"};

struct ConfXiBits : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("XiBits");
  CASCADE_DEFAULT_BITS
  o2::framework::Configurable<std::vector<float>> bachelorTpcPion{"bachelorTpcPion", {5.f}, "Maximum |nsigma_Pion| TPC for bachelor tracks"};
  o2::framework::Configurable<std::vector<float>> bachelorTofPion{"bachelorTofPion", {}, "Maximum |nsigma_Pion| TOF for bachelor tracks"};
  o2::framework::Configurable<std::vector<std::string>> rejectOmegaMassRanges{"rejectOmegaMassRanges", {"1.668;1.676"}, "Omega mass ranges (lower;upper) to reject -- bit is set if the candidate's mOmega falls outside the range"};
};

struct ConfOmegaBits : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("OmegaBits");
  CASCADE_DEFAULT_BITS
  o2::framework::Configurable<std::vector<float>> bachelorTpcKaon{"bachelorTpcKaon", {5.f}, "Maximum |nsigma_Kaon| TPC for bachelor tracks"};
  o2::framework::Configurable<std::vector<float>> bachelorTofKaon{"bachelorTofKaon", {}, "Maximum |nsigma_Kaon| TOF for bachelor tracks"};
  o2::framework::Configurable<std::vector<std::string>> rejectXiMassRanges{"rejectXiMassRanges", {"1.317;1.325"}, "Xi mass ranges (lower;upper) to reject -- bit is set if the candidate's mXi falls outside the range"};
};

#undef CASCADE_DEFAULT_BITS

// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define CASCADE_DEFAULT_SELECTION(defaultMassMin, defaultMassMax, defaultPdgCode)                                                         \
  o2::framework::Configurable<int> pdgCodeAbs{"pdgCodeAbs", (defaultPdgCode), "Cascade PDG code. Set sign to +1 to select antiparticle"}; \
  o2::framework::Configurable<int> sign{"sign", -1, "Sign of the charge of the Cascade"};                                                 \
  o2::framework::Configurable<float> ptMin{"ptMin", 0.f, "Minimum pT"};                                                                   \
  o2::framework::Configurable<float> ptMax{"ptMax", 999.f, "Maximum pT"};                                                                 \
  o2::framework::Configurable<float> etaMin{"etaMin", -10.f, "Minimum eta"};                                                              \
  o2::framework::Configurable<float> etaMax{"etaMax", 10.f, "Maximum eta"};                                                               \
  o2::framework::Configurable<float> phiMin{"phiMin", 0.f, "Minimum phi"};                                                                \
  o2::framework::Configurable<float> phiMax{"phiMax", 1.f * o2::constants::math::TwoPI, "Maximum phi"};                                   \
  o2::framework::Configurable<float> massMin{"massMin", (defaultMassMin), "Minimum invariant mass for Cascade"};                          \
  o2::framework::Configurable<float> massMax{"massMax", (defaultMassMax), "Maximum invariant mass for Cascade"};                          \
  o2::framework::Configurable<o2::analysis::femto::datatypes::CascadeMaskType> mask{"mask", 0x0, "Bitmask for cascade selection"};

struct ConfXiSelection : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("XiSelection");
  CASCADE_DEFAULT_SELECTION(1.22, 1.42, 3312)
};

struct ConfOmegaSelection : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("OmegaSelection");
  CASCADE_DEFAULT_SELECTION(1.57, 1.77, 3334)
};

#undef CASCADE_DEFAULT_SELECTION

/// The different selections this task is capable of doing
enum CascadeSels {
  // selections for cascades
  kCascadeCpaMin,      ///< Min. CPA (cosine pointing angle)
  kCascadePaMax,       ///< Max. PA (pointing angle in rad); disabled by default
  kCascadeDcaDaughMax, ///< Max. DCA of the daughters at decay vertex
  kCascadeTransRadMin, ///< max. transverse radius

  // selection for lambda daughter
  kLambdaCpaMin,      ///< Min. CPA of the lambda
  kLambdaDcaDauMax,   ///< Max. DCA between the lambda daughters at lambda decay vertex
  kLambdaTransRadMin, ///< Min. transverse radius of the lambda
  kLambdaDcaToPvMin,  ///< Min. DCA of the lambda to the primary vertex
  kLambdaMassRange,   ///< Lambda daughter mass must fall inside the configured range(s)

  // rejection of competing mass hypotheses (range-based: bit is set if the candidate is outside the range)
  kRejectOmegaMass, ///< Xi: reject Omega mass hypothesis
  kRejectXiMass,    ///< Omega: reject Xi mass hypothesis

  // selection for bachelor/daughters
  kDauAbsEtaMax,   ///< Max. |eta| of daughter tracks
  kDauTpcClsMin,   ///< Min. number of TPC clusters of daughters/bachelor
  kDauAbsDcaxyMin, ///< Min. |DCAxy| of the daughters and bachelor from primary vertex
  kProtonDauPtMin, ///< Min. pT of the (anti)proton Lambda daughter
  kPionDauPtMin,   ///< Min. pT of the pion Lambda daughter
  kBachelorPtMin,  ///< Min. pT of the bachelor

  // PID selection for cascade bachelor
  kBachelorTpcPion, ///< TPC Pion PID for bachelor
  kBachelorTpcKaon, ///< TPC Kaon PID for bachelor
  kBachelorTofPion, ///< TOF Pion PID for bachelor
  kBachelorTofKaon, ///< TOF Kaon PID for bachelor
                    ///
  // PID selection for lambda daughters
  kProtonDauTpc, ///< TPC PID for the (anti)proton Lambda daughter
  kPionDauTpc,   ///< TPC PID for the pion Lambda daughter
  kProtonDauTof, ///< TOF PID for the (anti)proton Lambda daughter
  kPionDauTof,   ///< TOF PID for the pion Lambda daughter

  kCascadeSelsMax
};

inline constexpr char XiSelHistName[] = "hXiSelection";
inline constexpr char OmegaSelHistName[] = "hOmegaSelection";
inline constexpr char CascadeSelsName[] = "Cascade Selection Object";
const std::unordered_map<CascadeSels, std::string> cascadeSelectionNames = {
  {kCascadeCpaMin, "Cascade CPA Min"},
  {kCascadePaMax, "Cascade PA Max"},
  {kCascadeDcaDaughMax, "Cascade DCA Daughters Max"},
  {kCascadeTransRadMin, "Cascade Transverse Radius Min"},

  {kLambdaCpaMin, "Lambda CPA Min"},
  {kLambdaDcaDauMax, "Lambda DCA Daughter Max"},
  {kLambdaTransRadMin, "Lambda Transverse Radius Min"},
  {kLambdaDcaToPvMin, "Lambda DCA to PV Min"},
  {kLambdaMassRange, "Lambda Daughter Mass Range"},

  {kRejectOmegaMass, "Reject Omega mass hypothesis"},
  {kRejectXiMass, "Reject Xi mass hypothesis"},

  {kDauAbsEtaMax, "Daughter Abs Eta Max"},
  {kDauTpcClsMin, "Daughter TPC Clusters Min"},
  {kDauAbsDcaxyMin, "Daughter |DCAxy| Min"},
  {kProtonDauPtMin, "Proton Daughter pT Min"},
  {kPionDauPtMin, "Pion Daughter pT Min"},
  {kBachelorPtMin, "Bachelor pT Min"},

  {kBachelorTpcPion, "Bachelor TPC Pion PID"},
  {kBachelorTpcKaon, "Bachelor TPC Kaon PID"},
  {kBachelorTofPion, "Bachelor TOF Pion PID"},
  {kBachelorTofKaon, "Bachelor TOF Kaon PID"},
  {kProtonDauTpc, "Proton Daughter TPC PID"},
  {kPionDauTpc, "Pion Daughter TPC PID"},
  {kProtonDauTof, "Proton Daughter TOF PID"},
  {kPionDauTof, "Pion Daughter TOF PID"}};

/// enum for all cascade pre-filters (evaluated in checkFilters, before the selection bitmask)
enum CascadeFilters {
  kPtMin,
  kPtMax,
  kEtaMin,
  kEtaMax,
  kPhiMin,
  kPhiMax,
  kMassMin, ///< signal mass window lower bound, for this cascadeType's own mass hypothesis
  kMassMax, ///< signal mass window upper bound, for this cascadeType's own mass hypothesis
  kCascadeFiltersMax
};

inline constexpr char XiFilterHistName[] = "hXiFilters";
inline constexpr char OmegaFilterHistName[] = "hOmegaFilters";
const std::unordered_map<CascadeFilters, std::string> cascadeFilterNames = {
  {kPtMin, "ptMin"},
  {kPtMax, "ptMax"},
  {kEtaMin, "etaMin"},
  {kEtaMax, "etaMax"},
  {kPhiMin, "phiMin"},
  {kPhiMax, "phiMax"},
  {kMassMin, "massMin"},
  {kMassMax, "massMax"},
};

/// \class FemtoDreamTrackCuts
/// \brief Cut class to contain and execute all cuts applied to tracks
template <modes::Cascade cascadeType, auto& SelectionHistName, auto& FilterHistName>
class CascadeSelection : public baseselection::BaseSelection<float, o2::analysis::femto::datatypes::CascadeMaskType, kCascadeSelsMax>
{
 public:
  CascadeSelection() = default;
  ~CascadeSelection() override = default;

  template <typename T1, typename T2>
  void configure(o2::framework::HistogramRegistry* registry, T1 const& config, T2 const& filter)
  {
    this->init(config.passThrough.value);

    mPtMin = filter.ptMin.value;
    mPtMax = filter.ptMax.value;
    mEtaMin = filter.etaMin.value;
    mEtaMax = filter.etaMax.value;
    mPhiMin = filter.phiMin.value;
    mPhiMax = filter.phiMax.value;
    mRequireTof = config.requireTof.value;
    mKeepTracksWithoutTof = config.keepTracksWithoutTof.value;
    const std::string tofComment = "requireTof = " + std::to_string(mRequireTof) + "; keepTracksWithoutTof = " + std::to_string(mKeepTracksWithoutTof);

    if constexpr (modes::isEqual(cascadeType, modes::Cascade::kXi)) {
      mXiMassLowerLimit = filter.massXiMin.value;
      mXiMassUpperLimit = filter.massXiMax.value;
      this->addSelection(kRejectOmegaMass, cascadeSelectionNames.at(kRejectOmegaMass), config.rejectOmegaMassRanges.value, true, true, false, limits::kOutsideRange);
      this->addSelection(kBachelorTpcPion, cascadeSelectionNames.at(kBachelorTpcPion), config.bachelorTpcPion.value, limits::kAbsUpperLimit, true, true, false);
      this->addSelection(kBachelorTofPion, cascadeSelectionNames.at(kBachelorTofPion), config.bachelorTofPion.value, limits::kAbsUpperLimit, mRequireTof, mRequireTof, false);
      this->addComments(kBachelorTofPion, tofComment);
    }
    if constexpr (modes::isEqual(cascadeType, modes::Cascade::kOmega)) {
      mOmegaMassLowerLimit = filter.massOmegaMin.value;
      mOmegaMassUpperLimit = filter.massOmegaMax.value;
      this->addSelection(kRejectXiMass, cascadeSelectionNames.at(kRejectXiMass), config.rejectXiMassRanges.value, true, true, false, limits::kOutsideRange);
      this->addSelection(kBachelorTpcKaon, cascadeSelectionNames.at(kBachelorTpcKaon), config.bachelorTpcKaon.value, limits::kAbsUpperLimit, true, true, false);
      this->addSelection(kBachelorTofKaon, cascadeSelectionNames.at(kBachelorTofKaon), config.bachelorTofKaon.value, limits::kAbsUpperLimit, mRequireTof, mRequireTof, false);
      this->addComments(kBachelorTofKaon, tofComment);
    }

    this->addSelection(kProtonDauTpc, cascadeSelectionNames.at(kProtonDauTpc), config.protonDauTpc.value, limits::kAbsUpperLimit, true, true, false);
    this->addSelection(kPionDauTpc, cascadeSelectionNames.at(kPionDauTpc), config.pionDauTpc.value, limits::kAbsUpperLimit, true, true, false);
    this->addSelection(kProtonDauTof, cascadeSelectionNames.at(kProtonDauTof), config.protonDauTof.value, limits::kAbsUpperLimit, mRequireTof, mRequireTof, false);
    this->addSelection(kPionDauTof, cascadeSelectionNames.at(kPionDauTof), config.pionDauTof.value, limits::kAbsUpperLimit, mRequireTof, mRequireTof, false);
    this->addComments(kProtonDauTof, tofComment);
    this->addComments(kPionDauTof, tofComment);

    this->addSelection(kCascadeCpaMin, cascadeSelectionNames.at(kCascadeCpaMin), filter.ptMin.value, filter.ptMax.value, config.cascadeCpaMin.value, limits::kLowerFunctionLimit, true, true, false);
    this->addSelection(kCascadePaMax, cascadeSelectionNames.at(kCascadePaMax), filter.ptMin.value, filter.ptMax.value, config.cascadePaMax.value, limits::kUpperFunctionLimit, true, true, false);
    this->addSelection(kCascadeTransRadMin, cascadeSelectionNames.at(kCascadeTransRadMin), config.cascadeTransRadMin.value, limits::kLowerLimit, true, true, false);
    this->addSelection(kCascadeDcaDaughMax, cascadeSelectionNames.at(kCascadeDcaDaughMax), config.cascadeDcaDauMax.value, limits::kUpperLimit, true, true, false);
    this->addSelection(kLambdaCpaMin, cascadeSelectionNames.at(kLambdaCpaMin), config.lambdaCpaMin.value, limits::kLowerLimit, true, true, false);
    this->addSelection(kLambdaTransRadMin, cascadeSelectionNames.at(kLambdaTransRadMin), config.lambdaTransRadMin.value, limits::kLowerLimit, true, true, false);
    this->addSelection(kLambdaDcaDauMax, cascadeSelectionNames.at(kLambdaDcaDauMax), config.lambdaDcaDauMax.value, limits::kUpperLimit, true, true, false);
    this->addSelection(kLambdaDcaToPvMin, cascadeSelectionNames.at(kLambdaDcaToPvMin), config.lambdaDcaToPvMin.value, limits::kLowerLimit, true, true, false);
    this->addSelection(kLambdaMassRange, cascadeSelectionNames.at(kLambdaMassRange), config.lambdaMassRanges.value, true, true, false, limits::kInsideRange);
    this->addSelection(kDauAbsEtaMax, cascadeSelectionNames.at(kDauAbsEtaMax), config.dauAbsEtaMax.value, limits::kAbsUpperLimit, true, true, false);
    this->addSelection(kDauAbsDcaxyMin, cascadeSelectionNames.at(kDauAbsDcaxyMin), config.dauAbsDcaxyMin.value, limits::kAbsLowerLimit, true, true, false);
    this->addSelection(kDauTpcClsMin, cascadeSelectionNames.at(kDauTpcClsMin), config.dauTpcClustersMin.value, limits::kLowerLimit, true, true, false);
    this->addSelection(kProtonDauPtMin, cascadeSelectionNames.at(kProtonDauPtMin), config.protonDauPtMin.value, limits::kLowerLimit, true, true, false);
    this->addSelection(kPionDauPtMin, cascadeSelectionNames.at(kPionDauPtMin), config.pionDauPtMin.value, limits::kLowerLimit, true, true, false);
    this->addSelection(kBachelorPtMin, cascadeSelectionNames.at(kBachelorPtMin), config.bachelorPtMin.value, limits::kLowerLimit, true, true, false);

    this->setupSelectionHistogram<SelectionHistName>(registry);
    // signal mass window bins carry this cascadeType's own mass hypothesis only -- otherwise e.g.
    // the Xi filter histogram would also show Omega's (irrelevant, default-valued) mass window
    float const massLowerLimit = modes::isEqual(cascadeType, modes::Cascade::kOmega) ? mOmegaMassLowerLimit : mXiMassLowerLimit;
    float const massUpperLimit = modes::isEqual(cascadeType, modes::Cascade::kOmega) ? mOmegaMassUpperLimit : mXiMassUpperLimit;
    this->template setupFilterHistogram<FilterHistName>(
      registry,
      {
        {cascadeFilterNames.at(kPtMin), mPtMin},
        {cascadeFilterNames.at(kPtMax), mPtMax},
        {cascadeFilterNames.at(kEtaMin), mEtaMin},
        {cascadeFilterNames.at(kEtaMax), mEtaMax},
        {cascadeFilterNames.at(kPhiMin), mPhiMin},
        {cascadeFilterNames.at(kPhiMax), mPhiMax},
        {cascadeFilterNames.at(kMassMin), massLowerLimit},
        {cascadeFilterNames.at(kMassMax), massUpperLimit},
      });
  };

  template <typename T1, typename T2, typename T3>
  void applySelections(T1 const& cascade, T2 const& /*tracks*/, T3 const& col)
  {
    this->reset();
    // cascade selections
    const float cpa = cascade.casccosPA(col.posX(), col.posY(), col.posZ());
    this->updateLimits(kCascadeCpaMin, cascade.pt());
    this->evaluateObservable(kCascadeCpaMin, cpa);
    this->updateLimits(kCascadePaMax, cascade.pt());
    this->evaluateObservable(kCascadePaMax, std::acos(cpa));
    this->evaluateObservable(kCascadeDcaDaughMax, cascade.dcacascdaughters());
    this->evaluateObservable(kCascadeTransRadMin, cascade.cascradius());

    // lambda selection
    this->evaluateObservable(kLambdaCpaMin, cascade.v0cosPA(col.posX(), col.posY(), col.posZ()));
    this->evaluateObservable(kLambdaDcaDauMax, cascade.dcaV0daughters());
    this->evaluateObservable(kLambdaTransRadMin, cascade.v0radius());
    this->evaluateObservable(kLambdaDcaToPvMin, cascade.dcav0topv(col.posX(), col.posY(), col.posZ()));
    this->evaluateObservable(kLambdaMassRange, cascade.mLambda());

    auto bachelor = cascade.template bachelor_as<T2>();
    auto posDaughter = cascade.template posTrack_as<T2>();
    auto negDaughter = cascade.template negTrack_as<T2>();

    // daughter selections
    std::array<float, 3> etaDaughters = {std::fabs(cascade.bacheloreta()), std::fabs(cascade.positiveeta()), std::fabs(cascade.negativeeta())};
    this->evaluateObservable(kDauAbsEtaMax, *std::max_element(etaDaughters.begin(), etaDaughters.end()));

    std::array<float, 3> dcaDaughters = {std::fabs(cascade.dcabachtopv()), std::fabs(cascade.dcapostopv()), std::fabs(cascade.dcanegtopv())};
    this->evaluateObservable(kDauAbsDcaxyMin, *std::min_element(dcaDaughters.begin(), dcaDaughters.end()));

    // the charge of the cascade fixes the Lambda vs. AntiLambda hypothesis of the v0 daughters
    // sign < 0: Xi-/Omega- -> Lambda     -> p pi-    (pos = proton, neg = pion)
    // sign > 0: Xi+/Omega+ -> AntiLambda -> pbar pi+ (pos = pion,   neg = antiproton)
    // the daughter cuts are defined per species, so pick the proton/pion daughter according to the charge
    const bool isMatter = cascade.sign() < 0;

    this->evaluateObservable(kProtonDauPtMin, isMatter ? cascade.positivept() : cascade.negativept());
    this->evaluateObservable(kPionDauPtMin, isMatter ? cascade.negativept() : cascade.positivept());
    this->evaluateObservable(kBachelorPtMin, cascade.bachelorpt());

    std::array<float, 3> clustersDaughters = {1.f * bachelor.tpcNClsFound(), 1.f * posDaughter.tpcNClsFound(), 1.f * negDaughter.tpcNClsFound()};
    this->evaluateObservable(kDauTpcClsMin, *std::min_element(clustersDaughters.begin(), clustersDaughters.end()));

    // pid selections
    // TPC nSigma comes from the daughter track, TOF nSigma and the has-TOF flags from the cascade candidate
    // if a daughter has no TOF signal: feed 0 so the bit passes any limit if keepTracksWithoutTof is set,
    // overriding requireTof; otherwise feed a value that fails every limit, so that if requireTof is also
    // true, the mandatory TOF cut correctly rejects the candidate instead of silently letting it through
    auto evaluatePid = [this](CascadeSels tpcBit, float tpcNSigma,
                              CascadeSels tofBit, float tofNSigma, bool hasTof) {
      this->evaluateObservable(tpcBit, tpcNSigma);
      if (hasTof) {
        this->evaluateObservable(tofBit, tofNSigma);
      } else if (mKeepTracksWithoutTof) {
        this->evaluateObservable(tofBit, 0.f);
      } else {
        this->evaluateObservable(tofBit, std::numeric_limits<float>::max());
      }
    };

    const bool bachHasTof = cascade.bachelorHasTOF();
    const bool posHasTof = cascade.positiveHasTOF();
    const bool negHasTof = cascade.negativeHasTOF();

    // bachelor: pion for Xi, kaon for Omega
    if constexpr (modes::isEqual(cascadeType, modes::Cascade::kXi)) {
      evaluatePid(kBachelorTpcPion, bachelor.tpcNSigmaPi(),
                  kBachelorTofPion, cascade.tofNSigmaXiPi(), bachHasTof);
    } else if constexpr (modes::isEqual(cascadeType, modes::Cascade::kOmega)) {
      evaluatePid(kBachelorTpcKaon, bachelor.tpcNSigmaKa(),
                  kBachelorTofKaon, cascade.tofNSigmaOmKa(), bachHasTof);
    }

    // v0 daughters (see isMatter above)
    const float tpcProtonDau = isMatter ? posDaughter.tpcNSigmaPr() : negDaughter.tpcNSigmaPr();
    const float tpcPionDau = isMatter ? negDaughter.tpcNSigmaPi() : posDaughter.tpcNSigmaPi();
    const bool protonDauHasTof = isMatter ? posHasTof : negHasTof;
    const bool pionDauHasTof = isMatter ? negHasTof : posHasTof;

    // the strangeness TOF columns are named by species (LaPr/LaPi), the LF builder picks the right track per charge
    float tofProtonDau = 0.f;
    float tofPionDau = 0.f;
    if constexpr (modes::isEqual(cascadeType, modes::Cascade::kXi)) {
      tofProtonDau = cascade.tofNSigmaXiLaPr();
      tofPionDau = cascade.tofNSigmaXiLaPi();
    } else if constexpr (modes::isEqual(cascadeType, modes::Cascade::kOmega)) {
      tofProtonDau = cascade.tofNSigmaOmLaPr();
      tofPionDau = cascade.tofNSigmaOmLaPi();
    }

    evaluatePid(kProtonDauTpc, tpcProtonDau, kProtonDauTof, tofProtonDau, protonDauHasTof);
    evaluatePid(kPionDauTpc, tpcPionDau, kPionDauTof, tofPionDau, pionDauHasTof);

    // rejection of competing mass hypotheses: bit is set if the candidate falls outside the
    // configured range(s) -- see kOutsideRange in selectionContainer.h
    if constexpr (modes::isEqual(cascadeType, modes::Cascade::kXi)) {
      this->evaluateObservable(kRejectOmegaMass, cascade.mOmega());
    }
    if constexpr (modes::isEqual(cascadeType, modes::Cascade::kOmega)) {
      this->evaluateObservable(kRejectXiMass, cascade.mXi());
    }

    this->assembleBitmask<SelectionHistName>();
  };

  template <typename T>
  bool checkFilters(const T& cascade) const
  {
    bool pass = true;
    bool p = false;

    // kinematics
    p = cascade.pt() > mPtMin;
    this->template fillFilter<FilterHistName>(kPtMin, p);
    pass &= p;

    p = cascade.pt() < mPtMax;
    this->template fillFilter<FilterHistName>(kPtMax, p);
    pass &= p;

    p = cascade.eta() > mEtaMin;
    this->template fillFilter<FilterHistName>(kEtaMin, p);
    pass &= p;

    p = cascade.eta() < mEtaMax;
    this->template fillFilter<FilterHistName>(kEtaMax, p);
    pass &= p;

    p = cascade.phi() > mPhiMin;
    this->template fillFilter<FilterHistName>(kPhiMin, p);
    pass &= p;

    p = cascade.phi() < mPhiMax;
    this->template fillFilter<FilterHistName>(kPhiMax, p);
    pass &= p;

    // signal mass window: gating AND-cut (both bounds must pass). The competing hypothesis is no
    // longer rejected here -- it's a stored bit instead (see kRejectOmegaMass/kRejectXiMass in
    // applySelections()), so it doesn't gate `pass` or fill a filter bin. The Lambda daughter's
    // own mass is likewise no longer a hard filter -- see kLambdaMassRange in applySelections().
    if constexpr (modes::isEqual(cascadeType, modes::Cascade::kXi)) {
      p = cascade.mXi() > mXiMassLowerLimit;
      this->template fillFilter<FilterHistName>(kMassMin, p);
      pass &= p;

      p = cascade.mXi() < mXiMassUpperLimit;
      this->template fillFilter<FilterHistName>(kMassMax, p);
      pass &= p;
    }

    if constexpr (modes::isEqual(cascadeType, modes::Cascade::kOmega)) {
      p = cascade.mOmega() > mOmegaMassLowerLimit;
      this->template fillFilter<FilterHistName>(kMassMin, p);
      pass &= p;

      p = cascade.mOmega() < mOmegaMassUpperLimit;
      this->template fillFilter<FilterHistName>(kMassMax, p);
      pass &= p;
    }

    this->template fillFilterSummary<FilterHistName>(pass);

    return this->isPassThrough() || pass;
  }

 protected:
  float mOmegaMassLowerLimit = 0.f;
  float mOmegaMassUpperLimit = 999.f;

  float mXiMassLowerLimit = 0.f;
  float mXiMassUpperLimit = 999.f;

  // kinematic filters
  float mPtMin = 0.f;
  float mPtMax = 6.f;
  float mEtaMin = -0.9f;
  float mEtaMax = 0.9f;
  float mPhiMin = 0.f;
  float mPhiMax = o2::constants::math::TwoPI;
  bool mRequireTof = false;
  bool mKeepTracksWithoutTof = false;
};

struct CascadeBuilderProducts : o2::framework::ProducesGroup {
  o2::framework::Produces<o2::aod::FXis> producedXis;
  o2::framework::Produces<o2::aod::FLiteXis> producedLiteXis;
  o2::framework::Produces<o2::aod::FXiMasks> producedXiMasks;
  o2::framework::Produces<o2::aod::FXiExtras> producedXiExtras;
  o2::framework::Produces<o2::aod::FXiFrac> producedXiFrac;
  o2::framework::Produces<o2::aod::FOmegas> producedOmegas;
  o2::framework::Produces<o2::aod::FLiteOmegas> producedLiteOmegas;
  o2::framework::Produces<o2::aod::FOmegaMasks> producedOmegaMasks;
  o2::framework::Produces<o2::aod::FOmegaExtras> producedOmegaExtras;
  o2::framework::Produces<o2::aod::FOmegaFrac> producedOmegaFrac;
  o2::framework::Produces<o2::aod::FXiDecays> producedXiDecays;
  o2::framework::Produces<o2::aod::FLiteXiDecays> producedLiteXiDecays;
  o2::framework::Produces<o2::aod::FOmegaDecays> producedOmegaDecays;
  o2::framework::Produces<o2::aod::FLiteOmegaDecays> producedLiteOmegaDecays;
};

struct ConfCascadeTables : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("CascadeTables");
  o2::framework::Configurable<int> produceXis{"produceXis", -1, "Produce Xis (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceLiteXis{"produceLiteXis", -1, "Produce LiteXis (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceXiMasks{"produceXiMasks", -1, "Produce XiMasks (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceXiExtras{"produceXiExtras", -1, "Produce XiExtras (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceXiFrac{"produceXiFrac", -1, "Produce XiFrac (cpa for fraction extraction) (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceOmegas{"produceOmegas", -1, "Produce Omegas (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceLiteOmegas{"produceLiteOmegas", -1, "Produce LiteOmegas (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceOmegaMasks{"produceOmegaMasks", -1, "Produce OmegaMasks (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceOmegaExtras{"produceOmegaExtras", -1, "Produce OmegaExtras (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceOmegaFrac{"produceOmegaFrac", -1, "Produce OmegaFrac (cpa for fraction extraction) (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceXiDecays{"produceXiDecays", -1, "Produce XiDecays (decay angles, vertices and daughter indices) (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceLiteXiDecays{"produceLiteXiDecays", -1, "Produce LiteXiDecays (decay angles, vertices and daughter indices) (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceOmegaDecays{"produceOmegaDecays", -1, "Produce OmegaDecays (decay angles, vertices and daughter indices) (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceLiteOmegaDecays{"produceLiteOmegaDecays", -1, "Produce LiteOmegaDecays (decay angles, vertices and daughter indices) (-1: auto; 0 off; 1 on)"};
};

template <modes::Cascade cascadeType, auto& SelectionHistName, auto& FilterHistName>
class CascadeBuilder
{
 public:
  CascadeBuilder() = default;
  ~CascadeBuilder() = default;

  template <typename T1, typename T2, typename T3, typename T4, typename T5>
  void init(o2::framework::HistogramRegistry* registry, T1& config, T2& filter, T3& table, T4& initContext, T5& trackBuilder)
  {
    if constexpr (modes::isEqual(cascadeType, modes::Cascade::kXi)) {
      LOG(info) << "Initialize femto Xi builder...";
      mProduceLiteXis = utils::enableTable("FLiteXis_002", table.produceLiteXis.value, initContext);
      mProduceXis = utils::enableTable("FXis_002", table.produceXis.value, initContext);
      mProduceXiMasks = utils::enableTable("FXiMasks_002", table.produceXiMasks.value, initContext);
      mProduceXiExtras = utils::enableTable("FXiExtras_001", table.produceXiExtras.value, initContext);
      mProduceXiFrac = utils::enableTable("FXiFrac_001", table.produceXiFrac.value, initContext);
      mProduceDecays = utils::enableTable("FXiDecays_001", table.produceXiDecays.value, initContext);
      mProduceLiteDecays = utils::enableTable("FLiteXiDecays_001", table.produceLiteXiDecays.value, initContext);
      checkDecayTables("FXiDecays", "FLiteXiDecays", mProduceXis, mProduceLiteXis, trackBuilder);

      if (mProduceXis && mProduceLiteXis) {
        LOG(fatal) << "FXis and FLiteXis are mutually exclusive -- enable only one. "
                   << "FLiteXis is meant to replace FXis at the producer stage (for better compression in derived data); "
                   << "use the dedicated converter task to reconstruct FXis from FLiteXis downstream.";
      }
    }
    if constexpr (modes::isEqual(cascadeType, modes::Cascade::kOmega)) {
      LOG(info) << "Initialize femto Omega builder...";
      mProduceOmegas = utils::enableTable("FOmegas_002", table.produceOmegas.value, initContext);
      mProduceLiteOmegas = utils::enableTable("FLiteOmegas_002", table.produceLiteOmegas.value, initContext);
      mProduceOmegaMasks = utils::enableTable("FOmegaMasks_002", table.produceOmegaMasks.value, initContext);
      mProduceOmegaExtras = utils::enableTable("FOmegaExtras_001", table.produceOmegaExtras.value, initContext);
      mProduceOmegaFrac = utils::enableTable("FOmegaFrac_001", table.produceOmegaFrac.value, initContext);
      mProduceDecays = utils::enableTable("FOmegaDecays_001", table.produceOmegaDecays.value, initContext);
      mProduceLiteDecays = utils::enableTable("FLiteOmegaDecays_001", table.produceLiteOmegaDecays.value, initContext);
      checkDecayTables("FOmegaDecays", "FLiteOmegaDecays", mProduceOmegas, mProduceLiteOmegas, trackBuilder);

      if (mProduceOmegas && mProduceLiteOmegas) {
        LOG(fatal) << "FOmegas and FLiteOmegas are mutually exclusive -- enable only one. "
                   << "FLiteOmegas is meant to replace FOmegas at the producer stage (for better compression in derived data); "
                   << "use the dedicated converter task to reconstruct FOmegas from FLiteOmegas downstream.";
      }
    }

    if (mProduceXis || mProduceLiteXis || mProduceXiExtras || mProduceXiFrac || mProduceXiMasks ||
        mProduceOmegas || mProduceLiteOmegas || mProduceOmegaMasks || mProduceOmegaExtras || mProduceOmegaFrac ||
        mProduceDecays || mProduceLiteDecays) {
      mFillAnyTable = true;
    } else {
      LOG(info) << "No tables configured, Selection object will not be configured...";
      LOG(info) << "Initialization done...";
      return;
    }
    mCascadeSelection.configure(registry, config, filter);
    mCascadeSelection.printSelections(static_cast<const char*>(CascadeSelsName));
    LOG(info) << "Initialization done...";
  }

  template <modes::System system, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8>
  void fillCascades(T1 const& col, T2& collisionBuilder, T3& collisionProducts, T4& trackProducts, T5& cascadeProducts, T6 const& cascades, T7 const& tracks, T8& trackBuilder)
  {
    if (!mFillAnyTable) {
      return;
    }

    for (const auto& cascade : cascades) {
      if (!mCascadeSelection.checkFilters(cascade)) {
        continue;
      }
      mCascadeSelection.applySelections(cascade, tracks, col);
      if (!mCascadeSelection.passesAllRequiredSelections()) {
        continue;
      }

      collisionBuilder.template fillCollision<system>(collisionProducts, col);

      auto bachelor = cascade.template bachelor_as<T7>();

      auto posDaughter = cascade.template posTrack_as<T7>();

      auto negDaughter = cascade.template negTrack_as<T7>();
      fillDaughterRows(bachelor, posDaughter, negDaughter, trackProducts, trackBuilder, [](auto const& /*dau*/) {});

      fillCascade(collisionBuilder, cascadeProducts, cascade, col);
    }
  }

  template <modes::System system, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11, typename T12>
  void fillMcCascades(T1 const& col, T2& collisionBuilder, T3& collisionProducts, T4 const& mcCols, T5& trackProducts, T6& cascadeProducts, T7 const& cascades, T8 const& tracks, T9& trackBuilder, T10 const& mcParticles, T11& mcBuilder, T12& mcProducts)
  {
    if (!mFillAnyTable) {
      return;
    }

    for (const auto& cascade : cascades) {
      if (!mCascadeSelection.checkFilters(cascade)) {
        continue;
      }
      mCascadeSelection.applySelections(cascade, tracks, col);
      if (!mCascadeSelection.passesAllRequiredSelections()) {
        continue;
      }

      collisionBuilder.template fillMcCollision<system>(collisionProducts, col, mcCols, mcProducts, mcBuilder);

      auto bachelor = cascade.template bachelor_as<T8>();

      auto posDaughter = cascade.template posTrack_as<T8>();

      auto negDaughter = cascade.template negTrack_as<T8>();
      fillDaughterRows(bachelor, posDaughter, negDaughter, trackProducts, trackBuilder, [&](auto const& dau) { mcBuilder.template fillMcDaughterWithLabel<system>(dau, mcParticles, mcCols, mcProducts); });

      fillCascade(collisionBuilder, cascadeProducts, cascade, col);
      if constexpr (modes::isEqual(cascadeType, modes::Cascade::kXi)) {
        mcBuilder.template fillMcXiWithLabel<system>(cascade, mcParticles, mcCols, mcProducts);
      }
      if constexpr (modes::isEqual(cascadeType, modes::Cascade::kOmega)) {
        mcBuilder.template fillMcOmegaWithLabel<system>(cascade, mcParticles, mcCols, mcProducts);
      }
    }
  }

  template <typename T1, typename T2, typename T3, typename T4>
  void fillCascade(T1& collisionBuilder, T2& cascadeProducts, T3 const& cascade, T4 const& col)
  {
    float strangeTofBachelor = 0.f;
    float strangeTofPosDau = 0.f;
    float strangeTofNegDau = 0.f;
    const bool isMatter = cascade.sign() < 0; // Xi-/Omega- -> Lambda -> p pi- (pos=proton, neg=pion)
    const auto kinematics = kinematicsAtPrimaryVertex(cascade, col);

    if constexpr (modes::isEqual(cascadeType, modes::Cascade::kXi)) {
      strangeTofBachelor = cascade.tofNSigmaXiPi();
      strangeTofPosDau = isMatter ? cascade.tofNSigmaXiLaPr() : cascade.tofNSigmaXiLaPi();
      strangeTofNegDau = isMatter ? cascade.tofNSigmaXiLaPi() : cascade.tofNSigmaXiLaPr();
    }
    if constexpr (modes::isEqual(cascadeType, modes::Cascade::kOmega)) {
      strangeTofBachelor = cascade.tofNSigmaOmKa();
      strangeTofPosDau = isMatter ? cascade.tofNSigmaOmLaPr() : cascade.tofNSigmaOmLaPi();
      strangeTofNegDau = isMatter ? cascade.tofNSigmaOmLaPi() : cascade.tofNSigmaOmLaPr();
    }

    if constexpr (modes::isEqual(cascadeType, modes::Cascade::kXi)) {
      if (mProduceXis) {
        cascadeProducts.producedXis(collisionBuilder.collisionIndex(),
                                    cascade.sign() * kinematics.pt,
                                    kinematics.eta,
                                    kinematics.phi,
                                    cascade.mXi());
      }
      if (mProduceLiteXis) {
        cascadeProducts.producedLiteXis(collisionBuilder.collisionIndex(),
                                        o2::aod::femtobase::lite::binSignedPt(cascade.sign() * kinematics.pt),
                                        o2::aod::femtobase::lite::binEta(kinematics.eta),
                                        o2::aod::femtobase::lite::binPhi(kinematics.phi),
                                        o2::aod::femtocascades::lite::binXiMass(cascade.mXi()));
      }
      if (mProduceXiMasks) {
        cascadeProducts.producedXiMasks(mCascadeSelection.getBitmask());
      }
      if (mProduceXiExtras) {
        cascadeProducts.producedXiExtras(
          cascade.mOmega(),
          cascade.casccosPA(col.posX(), col.posY(), col.posZ()),
          cascade.dcacascdaughters(),
          cascade.cascradius(),
          cascade.mLambda(),
          cascade.v0cosPA(col.posX(), col.posY(), col.posZ()),
          cascade.dcaV0daughters(),
          cascade.v0radius(),
          cascade.dcav0topv(col.posX(), col.posY(), col.posZ()),
          strangeTofBachelor,
          strangeTofPosDau,
          strangeTofNegDau);
      }
      if (mProduceXiFrac) {
        cascadeProducts.producedXiFrac(cascade.casccosPA(col.posX(), col.posY(), col.posZ()));
      }
      fillDecay(cascade, col, o2::constants::physics::MassPionCharged, cascadeProducts.producedXiDecays, cascadeProducts.producedLiteXiDecays);
    }
    if constexpr (modes::isEqual(cascadeType, modes::Cascade::kOmega)) {
      if (mProduceOmegas) {
        cascadeProducts.producedOmegas(collisionBuilder.collisionIndex(),
                                       cascade.sign() * kinematics.pt,
                                       kinematics.eta,
                                       kinematics.phi,
                                       cascade.mOmega());
      }
      if (mProduceLiteOmegas) {
        cascadeProducts.producedLiteOmegas(collisionBuilder.collisionIndex(),
                                           o2::aod::femtobase::lite::binSignedPt(cascade.sign() * kinematics.pt),
                                           o2::aod::femtobase::lite::binEta(kinematics.eta),
                                           o2::aod::femtobase::lite::binPhi(kinematics.phi),
                                           o2::aod::femtocascades::lite::binOmegaMass(cascade.mOmega()));
      }
      if (mProduceOmegaMasks) {
        cascadeProducts.producedOmegaMasks(mCascadeSelection.getBitmask());
      }
      if (mProduceOmegaExtras) {
        cascadeProducts.producedOmegaExtras(
          cascade.mXi(),
          cascade.casccosPA(col.posX(), col.posY(), col.posZ()),
          cascade.dcacascdaughters(),
          cascade.cascradius(),
          cascade.mLambda(),
          cascade.v0cosPA(col.posX(), col.posY(), col.posZ()),
          cascade.dcaV0daughters(),
          cascade.v0radius(),
          cascade.dcav0topv(col.posX(), col.posY(), col.posZ()),
          strangeTofBachelor,
          strangeTofPosDau,
          strangeTofNegDau);
      }
      if (mProduceOmegaFrac) {
        cascadeProducts.producedOmegaFrac(cascade.casccosPA(col.posX(), col.posY(), col.posZ()));
      }
      fillDecay(cascade, col, o2::constants::physics::MassKaonCharged, cascadeProducts.producedOmegaDecays, cascadeProducts.producedLiteOmegaDecays);
    }
  }

  [[nodiscard]] bool fillAnyTable() const { return mFillAnyTable; }
  [[nodiscard]] bool isPassThrough() const { return mCascadeSelection.isPassThrough(); }

 private:
  /// kinematics of the cascade at the primary vertex
  /// the momentum at the decay vertex is the sum of the daughter momenta (independent of the momentum stored by the
  /// strangeness builder, which depends on cascadeBuilderOpts.useCascadeMomentumAtPrimVtx); pt and eta are kept along
  /// the helix, phi is rotated to the primary vertex assuming the helix passes through it (see utils::phiAtPrimaryVertex,
  /// which is its own inverse, so the analysis recovers phi at the decay vertex exactly)
  template <typename T1, typename T2>
  decaykinematics::PtEtaPhi kinematicsAtPrimaryVertex(T1 const& cascade, T2 const& col)
  {
    const decaykinematics::Vec3 p = {cascade.pxbach() + cascade.pxpos() + cascade.pxneg(),
                                     cascade.pybach() + cascade.pypos() + cascade.pyneg(),
                                     cascade.pzbach() + cascade.pzpos() + cascade.pzneg()};
    auto kinematics = decaykinematics::toPtEtaPhi(p);
    kinematics.phi = utils::phiAtPrimaryVertex(kinematics.phi, cascade.x() - col.posX(), cascade.y() - col.posY());
    return kinematics;
  }

  template <typename T>
  void checkDecayTables(const char* name, const char* liteName, bool produceCascades, bool produceLiteCascades, T const& trackBuilder)
  {
    if (mProduceDecays && mProduceLiteDecays) {
      LOG(fatal) << name << " and " << liteName << " are mutually exclusive -- enable only one.";
    }
    // the decay tables are joined row by row with the cascade table of the same precision
    if (mProduceDecays && !produceCascades) {
      LOG(fatal) << name << " is enabled, but the corresponding full precision cascade table is not. Decay tables are joined row by row with the cascade table.";
    }
    if (mProduceLiteDecays && !produceLiteCascades) {
      LOG(fatal) << liteName << " is enabled, but the corresponding lite cascade table is not. Decay tables are joined row by row with the cascade table.";
    }
    if (mProduceDecays && !trackBuilder.producingDaughters()) {
      LOG(fatal) << name << " is enabled, but FDaughters is not. " << name << " stores daughter indices into FDaughters -- enable TrackTables.produceDaughters.";
    }
    if (mProduceLiteDecays && !trackBuilder.producingLiteDaughters()) {
      LOG(fatal) << liteName << " is enabled, but FLiteDaughters is not. " << liteName << " stores daughter indices into FLiteDaughters -- enable TrackTables.produceLiteDaughters.";
    }
  }

  /// onNewDaughter: see TrackBuilder::getDaughterRow (writes the daughter labels in mc processing)
  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename F>
  void fillDaughterRows(T1 const& bachelor, T2 const& posDaughter, T3 const& negDaughter, T4& trackProducts, T5& trackBuilder, F const& onNewDaughter)
  {
    if (!mProduceDecays && !mProduceLiteDecays) {
      return;
    }
    mBachelorRow = trackBuilder.getDaughterRow(bachelor, trackProducts, onNewDaughter);
    mPosDaughterRow = trackBuilder.getDaughterRow(posDaughter, trackProducts, onNewDaughter);
    mNegDaughterRow = trackBuilder.getDaughterRow(negDaughter, trackProducts, onNewDaughter);
  }

  /// fill the decay table: rest frame angles of the bachelor (mass mBachelor) in the cascade rest frame, Lambda mass and
  /// rest frame angles of the positive Lambda daughter in the Lambda rest frame, both decay vertices relative to the primary vertex
  template <typename T1, typename T2, typename T3, typename T4>
  void fillDecay(T1 const& cascade, T2 const& col, double mBachelor, T3& decayTable, T4& liteDecayTable)
  {
    if (!mProduceDecays && !mProduceLiteDecays) {
      return;
    }
    // Xi-/Omega- -> Lambda (p pi-), Xi+/Omega+ -> AntiLambda (pi+ antiproton)
    const bool isMatter = cascade.sign() < 0;
    const double mPos = isMatter ? o2::constants::physics::MassProton : o2::constants::physics::MassPionCharged;
    const double mNeg = isMatter ? o2::constants::physics::MassPionCharged : o2::constants::physics::MassProton;

    const decaykinematics::Vec3 pBachelor = {cascade.pxbach(), cascade.pybach(), cascade.pzbach()};
    const decaykinematics::Vec3 pPos = {cascade.pxpos(), cascade.pypos(), cascade.pzpos()};
    const decaykinematics::Vec3 pNeg = {cascade.pxneg(), cascade.pyneg(), cascade.pzneg()};
    const decaykinematics::Vec3 pLambda = {pPos[0] + pNeg[0], pPos[1] + pNeg[1], pPos[2] + pNeg[2]};

    // the cascade mass is computed with the PDG Lambda mass, so use it here as well
    const auto angles = decaykinematics::computeRestFrameAngles(pBachelor, pLambda, mBachelor, o2::constants::physics::MassLambda);
    const auto v0Angles = decaykinematics::computeRestFrameAngles(pPos, pNeg, mPos, mNeg);
    const auto v0Mass = static_cast<float>(decaykinematics::invariantMass(pPos, pNeg, mPos, mNeg));

    const float vtxX = cascade.x() - col.posX();
    const float vtxY = cascade.y() - col.posY();
    const float vtxZ = cascade.z() - col.posZ();
    const float v0VtxX = cascade.xlambda() - col.posX();
    const float v0VtxY = cascade.ylambda() - col.posY();
    const float v0VtxZ = cascade.zlambda() - col.posZ();

    if (mProduceDecays) {
      decayTable(angles.thetaStar, angles.psiStar, vtxX, vtxY, vtxZ,
                 v0Mass, v0Angles.thetaStar, v0Angles.psiStar, v0VtxX, v0VtxY, v0VtxZ,
                 mBachelorRow, mPosDaughterRow, mNegDaughterRow);
    }
    if (mProduceLiteDecays) {
      namespace lite = o2::aod::femtov0decays::lite;
      liteDecayTable(lite::binThetaStar(angles.thetaStar), lite::binPsiStar(angles.psiStar), lite::binVtx(vtxX), lite::binVtx(vtxY), lite::binVtx(vtxZ),
                     o2::aod::femtov0s::lite::binLambdaMass(v0Mass), lite::binThetaStar(v0Angles.thetaStar), lite::binPsiStar(v0Angles.psiStar),
                     lite::binVtx(v0VtxX), lite::binVtx(v0VtxY), lite::binVtx(v0VtxZ),
                     mBachelorRow, mPosDaughterRow, mNegDaughterRow);
    }
  }

  CascadeSelection<cascadeType, SelectionHistName, FilterHistName> mCascadeSelection;
  bool mFillAnyTable = false;
  bool mProduceXis = false;
  bool mProduceLiteXis = false;
  bool mProduceXiMasks = false;
  bool mProduceXiExtras = false;
  bool mProduceXiFrac = false;
  bool mProduceOmegas = false;
  bool mProduceLiteOmegas = false;
  bool mProduceOmegaMasks = false;
  bool mProduceOmegaExtras = false;
  bool mProduceOmegaFrac = false;
  bool mProduceDecays = false;
  bool mProduceLiteDecays = false;
  int64_t mBachelorRow = -1;
  int64_t mPosDaughterRow = -1;
  int64_t mNegDaughterRow = -1;
};

struct ConfCascadeTablesDerivedToDerived : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("CascadeTables");
  o2::framework::Configurable<int> limitXi{"limitXi", 1, "Require at least this many Xis in the collision. Set to 0 to skip Xis entirely (not written to output)."};
  o2::framework::Configurable<int> limitOmega{"limitOmega", 0, "Require at least this many Omegas in the collision. Set to 0 to skip Omegas entirely (not written to output)."};
};

struct CascadeBuilderDerivedToDerivedProducts : o2::framework::ProducesGroup {
  o2::framework::Produces<o2::aod::StoredFXis> producedXis;
  o2::framework::Produces<o2::aod::StoredFXiMasks> producedXiMasks;
  // only actually filled when the input xi row carries FXiFrac (i.e. the WithFitVars process
  // function) -- see the if constexpr guard in processXis() below
  o2::framework::Produces<o2::aod::StoredFXiFrac> producedXiFrac;
  o2::framework::Produces<o2::aod::StoredFOmegas> producedOmegas;
  o2::framework::Produces<o2::aod::StoredFOmegaMasks> producedOmegaMasks;
  // only actually filled when the input omega row carries FOmegaFrac (i.e. the WithFitVars
  // process function) -- see the if constexpr guard in processOmegas() below
  o2::framework::Produces<o2::aod::StoredFOmegaFrac> producedOmegaFrac;
  o2::framework::Produces<o2::aod::StoredFXiDecays> producedXiDecays;
  o2::framework::Produces<o2::aod::StoredFOmegaDecays> producedOmegaDecays;
};

class CascadeBuilderDerivedToDerived
{
 public:
  template <typename T>
  void init(T& config)
  {
    mLimitXi = config.limitXi.value;
    mLimitOmega = config.limitOmega.value;

    if (mLimitXi < 0 || mLimitOmega < 0) {
      LOG(fatal) << "Cascade limits must be non-negative (got " << mLimitXi << " and " << mLimitOmega << "). Breaking...";
    }
    if (mLimitXi == 0 && mLimitOmega == 0) {
      LOG(fatal) << "Both xi limit and omega limit are 0. Breaking...";
    }
  }

  template <typename T1, typename T2, typename T3, typename T4>
  bool collisionHasTooFewXis(T1 const& col, T2 const& /*xiTable*/, T3& partitionXi, T4& cache)
  {
    if (mLimitXi == 0) { // xis disabled, cannot reject on them
      return false;
    }
    auto xiSlice = partitionXi->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    return xiSlice.size() < static_cast<int64_t>(mLimitXi);
  }

  template <typename T1, typename T2, typename T3, typename T4>
  bool collisionHasTooFewOmegas(T1 const& col, T2 const& /*omegaTable*/, T3& partitionOmega, T4& cache)
  {
    if (mLimitOmega == 0) { // omegas disabled, cannot reject on them
      return false;
    }
    auto omegaSlice = partitionOmega->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    return omegaSlice.size() < static_cast<int64_t>(mLimitOmega);
  }

  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9>
  void processXis(T1 const& col, T2 const& /*xiTable*/, T3 const& oldDaughterTable, T4& partitionXi, T5& trackBuilder, T6& cache, T7& newXiTable, T8& newTrackTable, T9& newCollisionTable)
  {
    if (mLimitXi == 0) { // xis disabled
      return;
    }

    auto xiSlice = partitionXi->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);

    for (auto const& xi : xiSlice) {
      int64_t bachelorRow = trackBuilder.getDaughterRow(xi.bachelorDaughterId(), oldDaughterTable, newTrackTable);
      int64_t posDaughterRow = trackBuilder.getDaughterRow(xi.posDaughterId(), oldDaughterTable, newTrackTable);
      int64_t negDaughterRow = trackBuilder.getDaughterRow(xi.negDaughterId(), oldDaughterTable, newTrackTable);

      newXiTable.producedXis(newCollisionTable.producedCollision.lastIndex(),
                             xi.signedPt(),
                             xi.eta(),
                             xi.phi(),
                             xi.mass());
      newXiTable.producedXiMasks(xi.mask());
      newXiTable.producedXiDecays(xi.thetaStar(), xi.psiStar(), xi.vtxX(), xi.vtxY(), xi.vtxZ(), xi.v0Mass(), xi.v0ThetaStar(), xi.v0PsiStar(), xi.v0VtxX(), xi.v0VtxY(), xi.v0VtxZ(), bachelorRow, posDaughterRow, negDaughterRow);
      if constexpr (utils::HasCascadeCosPa<decltype(xi)>) {
        newXiTable.producedXiFrac(xi.cascadeCosPa());
      }
    }
  }

  /// Same as processXis, but also writes the xi's own FXiLabels row
  /// (the daughters are copied together with their mc labels). xiTable must be joined with FXiLabels upstream.
  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11, typename T12>
  void processXisWithMc(T1 const& col, T2 const& /*xiTable*/, T3 const& oldDaughterTable, T4& partitionXi, T5& trackBuilder, T6& cache, T7& newXiTable, T8& newTrackTable, T9& newCollisionTable,
                        T10& mcBuilder, T11 const& mcCols, T12 const& mcParticles, auto& mcProducts)
  {
    if (mLimitXi == 0) { // xis disabled
      return;
    }

    auto xiSlice = partitionXi->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);

    // copy the mc label of every new daughter row, so FDaughterLabels stays joinable with FDaughters
    auto copyDaughterLabel = [&](auto const& dau) { mcBuilder.fillDaughterWithLabel(dau, mcCols, mcParticles, mcProducts); };

    for (auto const& xi : xiSlice) {
      int64_t bachelorRow = trackBuilder.getDaughterRow(xi.bachelorDaughterId(), oldDaughterTable, newTrackTable, copyDaughterLabel);
      int64_t posDaughterRow = trackBuilder.getDaughterRow(xi.posDaughterId(), oldDaughterTable, newTrackTable, copyDaughterLabel);
      int64_t negDaughterRow = trackBuilder.getDaughterRow(xi.negDaughterId(), oldDaughterTable, newTrackTable, copyDaughterLabel);

      newXiTable.producedXis(newCollisionTable.producedCollision.lastIndex(),
                             xi.signedPt(),
                             xi.eta(),
                             xi.phi(),
                             xi.mass());
      newXiTable.producedXiMasks(xi.mask());
      newXiTable.producedXiDecays(xi.thetaStar(), xi.psiStar(), xi.vtxX(), xi.vtxY(), xi.vtxZ(), xi.v0Mass(), xi.v0ThetaStar(), xi.v0PsiStar(), xi.v0VtxX(), xi.v0VtxY(), xi.v0VtxZ(), bachelorRow, posDaughterRow, negDaughterRow);
      if constexpr (utils::HasCascadeCosPa<decltype(xi)>) {
        newXiTable.producedXiFrac(xi.cascadeCosPa());
      }
      mcBuilder.fillXiWithLabel(xi, mcCols, mcParticles, mcProducts);
    }
  }

  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9>
  void processOmegas(T1 const& col, T2 const& /*omegaTable*/, T3 const& oldDaughterTable, T4& partitionOmega, T5& trackBuilder, T6& cache, T7& newOmegaTable, T8& newTrackTable, T9& newCollisionTable)
  {
    if (mLimitOmega == 0) { // omegas disabled
      return;
    }

    auto omegaSlice = partitionOmega->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);

    for (auto const& omega : omegaSlice) {
      int64_t bachelorRow = trackBuilder.getDaughterRow(omega.bachelorDaughterId(), oldDaughterTable, newTrackTable);
      int64_t posDaughterRow = trackBuilder.getDaughterRow(omega.posDaughterId(), oldDaughterTable, newTrackTable);
      int64_t negDaughterRow = trackBuilder.getDaughterRow(omega.negDaughterId(), oldDaughterTable, newTrackTable);

      newOmegaTable.producedOmegas(newCollisionTable.producedCollision.lastIndex(),
                                   omega.signedPt(),
                                   omega.eta(),
                                   omega.phi(),
                                   omega.mass());
      newOmegaTable.producedOmegaMasks(omega.mask());
      newOmegaTable.producedOmegaDecays(omega.thetaStar(), omega.psiStar(), omega.vtxX(), omega.vtxY(), omega.vtxZ(), omega.v0Mass(), omega.v0ThetaStar(), omega.v0PsiStar(), omega.v0VtxX(), omega.v0VtxY(), omega.v0VtxZ(), bachelorRow, posDaughterRow, negDaughterRow);
      if constexpr (utils::HasCascadeCosPa<decltype(omega)>) {
        newOmegaTable.producedOmegaFrac(omega.cascadeCosPa());
      }
    }
  }

 private:
  int mLimitXi = 0;
  int mLimitOmega = 0;
};

} // namespace o2::analysis::femto::cascadebuilder
#endif // PWGCF_FEMTO_CORE_CASCADEBUILDER_H_
