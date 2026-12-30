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

/// \file partNumFluc.cxx
/// \brief Task for particle number fluctuation analysis
/// \author Fan Si <fsi@physi.uni-heidelberg.de>

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/CCDB/RCTSelectionFlags.h"
#include "Common/Core/RecoDecay.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/McCollisionExtra.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Array2D.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <TAxis.h>
#include <TFormula.h>
#include <TGraph.h>
#include <TH3.h>
#include <THnBase.h>
#include <TList.h>
#include <TPDGCode.h>
#include <TParticlePDG.h>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <exception>
#include <format>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <optional>
#include <random>
#include <ranges>
#include <span>
#include <string>
#include <string_view>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;

namespace o2::aod
{
using JoinedMcCollisions = soa::Join<McCollisions, McCollsExtra, MultMCExtras>;
using JoinedCollisions = soa::Join<Collisions, EvSels, PVMults, FT0MultZeqs, CentNTPVs, CentFT0As, CentFT0Cs, CentFT0Ms>;
using JoinedCollisionsWithMc = soa::Join<McCollisionLabels, JoinedCollisions>;
using JoinedTracks = soa::Join<Tracks, TracksExtra, TracksDCA, TrackSelection, pidTPCFullPi, pidTPCFullKa, pidTPCFullPr, pidTOFbeta, pidTOFFullPi, pidTOFFullKa, pidTOFFullPr>;
using JoinedTracksWithMc = soa::Join<McTrackLabels, JoinedTracks>;

namespace track
{
constexpr TrackSelectionFlags::flagtype TrackSelectionMask{(std::uint32_t{TrackSelectionFlags::kQualityTracks} & ~std::uint32_t{TrackSelectionFlags::kTPCCrossedRowsOverNCls}) | std::uint32_t{TrackSelectionFlags::kGoldenChi2}};
}

namespace mini_collision
{
DECLARE_SOA_COLUMN(Code, code, std::uint16_t);
} // namespace mini_collision

DECLARE_SOA_TABLE(MiniCollisions, "AOD", "MINICOLLISION", soa::Index<>, mini_collision::Code);
using MiniCollision = MiniCollisions::iterator;

namespace mini_mc_particle
{
DECLARE_SOA_INDEX_COLUMN(MiniCollision, miniCollision);
DECLARE_SOA_COLUMN(Code, code, std::uint16_t);
} // namespace mini_mc_particle

DECLARE_SOA_TABLE(MiniMcParticles, "AOD", "MINIMCPARTICLE", soa::Index<>, mini_mc_particle::MiniCollisionId, mini_mc_particle::Code);
using MiniMcParticle = MiniMcParticles::iterator;

namespace mini_track
{
DECLARE_SOA_INDEX_COLUMN(MiniCollision, miniCollision);
DECLARE_SOA_COLUMN(CodeLow, codeLow, std::uint16_t);
DECLARE_SOA_COLUMN(CodeHigh, codeHigh, std::uint8_t);
} // namespace mini_track

DECLARE_SOA_TABLE(MiniTracks, "AOD", "MINITRACK", soa::Index<>, mini_track::MiniCollisionId, mini_track::CodeLow, mini_track::CodeHigh);
using MiniTrack = MiniTracks::iterator;

namespace tiny_mc_collision
{
DECLARE_SOA_COLUMN(CodeLow, codeLow, std::uint16_t);
DECLARE_SOA_COLUMN(CodeHigh, codeHigh, std::uint8_t);
} // namespace tiny_mc_collision

DECLARE_SOA_TABLE(TinyMcCollisions, "AOD", "TINYMCCOLLISION", soa::Index<>, tiny_mc_collision::CodeLow, tiny_mc_collision::CodeHigh);
using TinyMcCollision = TinyMcCollisions::iterator;

namespace tiny_collision
{
DECLARE_SOA_COLUMN(CodeLow, codeLow, std::uint32_t);
DECLARE_SOA_COLUMN(CodeHigh, codeHigh, std::uint8_t);
} // namespace tiny_collision

DECLARE_SOA_TABLE(TinyCollisions, "AOD", "TINYCOLLISION", soa::Index<>, tiny_collision::CodeLow, tiny_collision::CodeHigh);
using TinyCollision = TinyCollisions::iterator;

namespace tiny_mc_particle
{
DECLARE_SOA_INDEX_COLUMN(TinyMcCollision, tinyMcCollision);
DECLARE_SOA_COLUMN(Code, code, mini_mc_particle::Code::type);
} // namespace tiny_mc_particle

DECLARE_SOA_TABLE(TinyMcParticles, "AOD", "TINYMCPARTICLE", soa::Index<>, tiny_mc_particle::TinyMcCollisionId, tiny_mc_particle::Code);
using TinyMcParticle = TinyMcParticles::iterator;

namespace tiny_track
{
DECLARE_SOA_INDEX_COLUMN(TinyCollision, tinyCollision);
DECLARE_SOA_COLUMN(Code, code, mini_mc_particle::Code::type);
} // namespace tiny_track

DECLARE_SOA_TABLE(TinyTracks, "AOD", "TINYTRACK", soa::Index<>, tiny_track::TinyCollisionId, tiny_track::Code);
using TinyTrack = TinyTracks::iterator;
} // namespace o2::aod

namespace
{
namespace fluctuation_calculator_base
{
constexpr std::int8_t OrderMax{8};

constexpr std::int32_t NExponentKeys{OrderMax * (OrderMax + 1) / 2};
constexpr std::array<std::int8_t, NExponentKeys> ChargeExponents{[]() consteval noexcept -> std::array<std::int8_t, NExponentKeys> {
  std::array<std::int8_t, NExponentKeys> output{};
  std::int32_t indexExponentKey{};
  for (std::int32_t const& exponentCharge : std::views::iota(1, OrderMax + 1)) {
    std::ranges::fill_n(output.begin() + indexExponentKey, exponentCharge, static_cast<std::int8_t>(exponentCharge));
    indexExponentKey += exponentCharge;
  }
  if (std::cmp_not_equal(indexExponentKey, NExponentKeys)) {
    std::terminate();
  }
  return output;
}()};
static_assert(std::ranges::all_of(std::views::iota(1, OrderMax + 1), [](const std::int32_t exponentCharge) constexpr noexcept -> bool {
  const std::int32_t indexExponentKey{exponentCharge * (exponentCharge - 1) / 2};
  return std::cmp_equal(std::ranges::count(std::span{ChargeExponents}.subspan(indexExponentKey, exponentCharge), exponentCharge), exponentCharge);
}));

constexpr std::int32_t NOrderKeys{[]() consteval noexcept -> std::int32_t {
  std::array<std::int32_t, OrderMax + 1> counts{1};
  for (std::int8_t const& exponentCharge : ChargeExponents) {
    const std::int32_t weight{exponentCharge};
    for (std::int32_t const& sum : std::views::iota(weight, OrderMax + 1)) {
      counts[sum] += counts[sum - weight];
    }
  }
  return std::accumulate(counts.begin(), counts.end(), 0);
}()};
constexpr std::array<std::array<std::int8_t, NExponentKeys>, NOrderKeys> OrderKeys{[]() consteval noexcept -> std::array<std::array<std::int8_t, NExponentKeys>, NOrderKeys> {
  constexpr auto FillOrderKeys{[](const auto& self, const std::span<std::int8_t, NExponentKeys>& current, std::int32_t& indexOrderKey, const std::span<std::array<std::int8_t, NExponentKeys>, NOrderKeys>& output, const std::int32_t indexExponentKey, const std::int32_t sum, const std::int32_t target) consteval noexcept -> void {
    if (std::cmp_equal(sum, target)) {
      std::ranges::fill(std::views::drop(current, indexExponentKey), 0);
      std::ranges::copy(current, output[indexOrderKey++].begin());
      return;
    }
    if (std::cmp_equal(indexExponentKey, NExponentKeys)) {
      return;
    }

    const std::int32_t weight{ChargeExponents[indexExponentKey]};
    if (std::cmp_greater(weight, target - sum)) {
      return;
    }
    for (std::int32_t const& power : std::views::iota(0, (target - sum) / weight + 1)) {
      current[indexExponentKey] = static_cast<std::int8_t>(power);
      self(self, current, indexOrderKey, output, indexExponentKey + 1, sum + power * weight, target);
    }
  }};

  std::array<std::array<std::int8_t, NExponentKeys>, NOrderKeys> output{};
  std::array<std::int8_t, NExponentKeys> current{};
  std::int32_t indexOrderKey{};
  for (std::int32_t const& target : std::views::iota(0, OrderMax + 1)) {
    FillOrderKeys(FillOrderKeys, current, indexOrderKey, output, {}, {}, target);
  }
  if (std::cmp_not_equal(indexOrderKey, NOrderKeys)) {
    std::terminate();
  }
  return output;
}()};
static_assert(OrderKeys.front() == std::array<std::int8_t, NExponentKeys>{});
constexpr std::array<std::pair<std::int32_t, std::int32_t>, NOrderKeys> OrderKeyProductLinks{[]() consteval noexcept -> std::array<std::pair<std::int32_t, std::int32_t>, NOrderKeys> {
  std::array<std::pair<std::int32_t, std::int32_t>, NOrderKeys> output{};
  for (std::int32_t const& iOrderKey : std::views::iota(1, NOrderKeys)) {
    output[iOrderKey].first = std::inner_product(OrderKeys[iOrderKey].begin(), OrderKeys[iOrderKey].end(), ChargeExponents.begin(), 0);
  }
  for (std::int32_t const& iOrderKey : std::views::iota(1, NOrderKeys) | std::views::reverse) {
    std::array<std::int8_t, NExponentKeys> orderKeyParent{OrderKeys[iOrderKey]};
    const std::int32_t indexExponentKey{NExponentKeys - 1 - static_cast<std::int32_t>(std::ranges::find_if_not(orderKeyParent.rbegin(), orderKeyParent.rend(), std::logical_not{}) - orderKeyParent.rbegin())};
    --orderKeyParent[indexExponentKey];
    const std::int32_t order{output[iOrderKey].first - ChargeExponents[indexExponentKey]};
    const std::ranges::subrange<std::array<std::pair<std::int32_t, std::int32_t>, NOrderKeys>::iterator> orderKeyParents{std::ranges::equal_range(output.begin(), output.begin() + iOrderKey, order, {}, &std::pair<std::int32_t, std::int32_t>::first)};
    output[iOrderKey] = {static_cast<std::int32_t>(std::ranges::lower_bound(OrderKeys.begin() + (orderKeyParents.begin() - output.begin()), OrderKeys.begin() + (orderKeyParents.end() - output.begin()), orderKeyParent) - OrderKeys.begin()), indexExponentKey};
  }
  return output;
}()};
static_assert([]() consteval noexcept -> bool {
  for (std::int32_t const& iOrderKey : std::views::iota(1, NOrderKeys)) {
    const auto& [indexOrderKeyParent, indexExponentKey]{OrderKeyProductLinks[iOrderKey]};
    if (std::cmp_greater(0, indexOrderKeyParent) || std::cmp_greater_equal(indexOrderKeyParent, iOrderKey) || std::cmp_greater(0, indexExponentKey) || std::cmp_greater_equal(indexExponentKey, NExponentKeys)) {
      return {};
    }
    if (std::ranges::any_of(std::span{OrderKeys[iOrderKey]}.subspan(indexExponentKey + 1), [](const std::int8_t power) constexpr noexcept -> bool { return std::cmp_not_equal(power, 0); })) {
      return {};
    }
    std::array<std::int8_t, NExponentKeys> orderKeyReconstructed{OrderKeys[indexOrderKeyParent]};
    ++orderKeyReconstructed[indexExponentKey];
    if (orderKeyReconstructed != OrderKeys[iOrderKey]) {
      return {};
    }
  }
  return true;
}());
} // namespace fluctuation_calculator_base

class FluctuationCalculatorTrack
{
 public:
  template <bool IsNegativeCharge>
  static void fill(const double efficiency, FluctuationCalculatorTrack& calculatorSameCharge, FluctuationCalculatorTrack& calculatorTotal, FluctuationCalculatorTrack& calculatorNet) noexcept
  {
    if (!std::isfinite(efficiency) || efficiency <= 0.) {
      const FloatExpansion invalid{std::numeric_limits<double>::quiet_NaN()};
      calculatorSameCharge.mQs.fill(invalid);
      calculatorTotal.mQs.fill(invalid);
      calculatorNet.mQs.fill(invalid);
      return;
    }

    const FloatExpansion efficiencyInverse{efficiency == 1. ? FloatExpansion{1.} : FloatExpansion::getInverse(efficiency)};
    std::array<FloatExpansion, fluctuation_calculator_base::OrderMax> powersEfficiencyInverse{efficiencyInverse};
    for (std::int32_t const& iPower : std::views::iota(1, static_cast<std::int32_t>(fluctuation_calculator_base::OrderMax))) {
      powersEfficiencyInverse[iPower] = powersEfficiencyInverse[iPower - 1] * efficiencyInverse;
    }

    std::int32_t indexExponentKey{};
    for (std::int32_t const& exponentCharge : std::views::iota(1, fluctuation_calculator_base::OrderMax + 1)) {
      const bool doNegateNet{IsNegativeCharge && std::cmp_not_equal(exponentCharge % 2, 0)};
      for (std::int32_t const& iPower : std::views::iota(0, exponentCharge)) {
        const FloatExpansion& contributionQ{powersEfficiencyInverse[iPower]};
        calculatorSameCharge.mQs[indexExponentKey] += contributionQ;
        calculatorTotal.mQs[indexExponentKey] += contributionQ;
        calculatorNet.mQs[indexExponentKey] += doNegateNet ? -contributionQ : contributionQ;
        ++indexExponentKey;
      }
    }
  }

  constexpr void clear() noexcept { mQs.fill({}); }

  [[nodiscard]] std::array<double, fluctuation_calculator_base::NOrderKeys> getProducts() const noexcept
  {
    std::array<FloatExpansion, fluctuation_calculator_base::NExponentKeys> qs{};
    std::ranges::transform(mQs, qs.begin(), [](const FloatExpansion& q) noexcept -> FloatExpansion { return q.isFinite() ? q : FloatExpansion{std::numeric_limits<double>::quiet_NaN()}; });

    std::array<FloatExpansion, fluctuation_calculator_base::NOrderKeys> products{FloatExpansion{1.}};
    std::array<double, fluctuation_calculator_base::NOrderKeys> output{1.};
    for (std::int32_t const& iOrderKey : std::views::iota(1, fluctuation_calculator_base::NOrderKeys)) {
      const auto& [indexOrderKeyParent, indexExponentKey]{fluctuation_calculator_base::OrderKeyProductLinks[iOrderKey]};
      const FloatExpansion& productParent{products[indexOrderKeyParent]};
      const FloatExpansion& q{qs[indexExponentKey]};
      if (!productParent.isZero() && !q.isZero()) {
        products[iOrderKey] = productParent * q;
        output[iOrderKey] = products[iOrderKey].getValue();
      }
    }
    return output;
  }

 private:
  class FloatExpansion final
  {
   public:
    static FloatExpansion getInverse(const double value) noexcept
    {
      const double high{1. / value};
      if (!std::isfinite(high)) {
        return FloatExpansion{high};
      }
      return getSumParts(high, std::fma(-high, value, 1.) / value);
    }

    constexpr FloatExpansion() noexcept = default;
    constexpr explicit FloatExpansion(const double value) noexcept : mHigh{value} {}

    [[nodiscard]] constexpr double getValue() const noexcept { return mHigh + mLow; }
    [[nodiscard]] bool isFinite() const noexcept { return std::isfinite(mHigh); }
    [[nodiscard]] constexpr bool isZero() const noexcept { return mHigh == 0. && mLow == 0.; }

    FloatExpansion& operator+=(const FloatExpansion& value) noexcept
    {
      const FloatExpansion high{getSumParts(mHigh, value.mHigh)};
      if (!high.isFinite()) {
        *this = high;
        return *this;
      }
      const FloatExpansion low{getSumParts(mLow, value.mLow)};
      const FloatExpansion sum{getSumParts(high.mHigh, high.mLow + low.mHigh)};
      *this = getSumParts(sum.mHigh, sum.mLow + low.mLow);
      return *this;
    }
    FloatExpansion operator*(const FloatExpansion& value) const noexcept
    {
      const double product{mHigh * value.mHigh};
      if (!std::isfinite(product)) {
        return FloatExpansion{product};
      }
      const double residual{std::fma(mHigh, value.mLow, std::fma(mLow, value.mHigh, std::fma(mHigh, value.mHigh, -product)))};
      return getSumParts(product, residual);
    }
    constexpr FloatExpansion operator-() const noexcept { return {-mHigh, -mLow}; }

   private:
    static FloatExpansion getSumParts(const double left, const double right) noexcept
    {
      const double high{left + right};
      if (!std::isfinite(high)) {
        return FloatExpansion{high};
      }
      const double low{std::abs(left) >= std::abs(right) ? right - (high - left) : left - (high - right)};
      return {high, low};
    }

    double mHigh{};
    double mLow{};

    constexpr FloatExpansion(const double high, const double low) noexcept : mHigh{high}, mLow{low} {}
  };

  std::array<FloatExpansion, fluctuation_calculator_base::NExponentKeys> mQs{};
};

template <typename... Es>
concept IsValidEnum = ((std::is_enum_v<std::remove_cvref_t<Es>> && requires { std::remove_cvref_t<Es>::N; }) && ...);
template <typename E>
  requires IsValidEnum<E>
constexpr std::int32_t toI(const E e) noexcept
{
  return static_cast<std::int32_t>(e);
}
template <typename E>
  requires IsValidEnum<E>
constexpr std::int32_t NEs{toI(E::N)};
template <auto... EValues>
concept IsValidEnumValue = IsValidEnum<decltype(EValues)...> && ((std::cmp_less_equal(0, toI(EValues)) && std::cmp_less(toI(EValues), toI(decltype(EValues)::N))) && ...);

enum class NameKind : std::int8_t {
  Default = 0,
  Lower,
  Display,
  DisplayLower,
  N
};
enum class DataMode : std::int8_t {
  McMcParticle = 0,
  McTrack,
  RawTrack,
  N
};
enum class Selection : std::int8_t {
  Tight = 0,
  Default,
  Loose,
  N
};
enum class RangeEdge : std::int8_t {
  Min = 0,
  Max,
  N
};
enum class CollisionFlagMc : std::int8_t {
  Single = 0,
  Best,
  First,
  N
};
enum class TrackFlagMc : std::int8_t {
  Single = 0,
  First,
  N
};
enum class RctFlag : std::int8_t {
  Zdc = 0,
  Acceptance,
  Table,
  N
};
enum class McEventSelection : std::int8_t {
  All = 0,
  Good,
  Inel,
  Vz,
  NRecoCollisions,
  N
};
enum class EventSelection : std::int8_t {
  All = 0,
  Good,
  Run,
  Rct,
  Inel,
  Bits,
  Centrality,
  Vz,
  Occupancy,
  NPvContributors,
  N
};
enum class CentralityDefinition : std::int8_t {
  Ft0a = 0,
  Ft0c,
  Ft0m,
  N
};
enum class DcaMeasure : std::int8_t {
  Mean = 0,
  Sigma,
  N
};
enum class DcaAxis : std::int8_t {
  Xy = 0,
  Z,
  N
};
enum class Detector : std::int8_t {
  Tpc = 0,
  Tof,
  N
};
enum class PidStrategy : std::int8_t {
  Tpc = 0,
  TpcTof,
  N
};
enum class PidStrategyAll : std::int8_t {
  Tpc = 0,
  Tof,
  TpcTofSeparated,
  TpcTofCombined,
  N
};
enum class ParticleSpecies : std::int8_t {
  Pion = 0,
  Kaon,
  Proton,
  N
};
enum class ParticleSpeciesAll : std::int8_t {
  Pion = 0,
  Kaon,
  Proton,
  All,
  N
};
enum class ChargeSpecies : std::int8_t {
  Plus = 0,
  Minus,
  N
};
enum class ParticleNumber : std::int8_t {
  Charge = 0,
  Kaon,
  Proton,
  N
};
enum class ChargeNumber : std::int8_t {
  Plus = 0,
  Minus,
  Total,
  Net,
  N
};

template <typename E>
  requires IsValidEnum<E>
struct EnumInfo;
template <>
struct EnumInfo<Selection> {
  static constexpr std::array<std::string_view, NEs<Selection>> Names{"Tight", "Default", "Loose"};
};
template <>
struct EnumInfo<RangeEdge> {
  static constexpr std::array<std::string_view, NEs<RangeEdge>> Names{"Min", "Max"};
};
template <>
struct EnumInfo<CollisionFlagMc> {
  static constexpr std::array<std::string_view, NEs<CollisionFlagMc>> Names{"Single", "Best", "First"};
};
template <>
struct EnumInfo<TrackFlagMc> {
  static constexpr std::array<std::string_view, NEs<TrackFlagMc>> Names{"Single", "First"};
};
template <>
struct EnumInfo<RctFlag> {
  static constexpr std::array<std::string_view, NEs<RctFlag>> DisplayNames{"ZDC", "Acceptance", "Table"};
  static constexpr std::array<std::string_view, NEs<RctFlag>> DisplayNamesLower{"ZDC", "acceptance", "table"};
};
template <>
struct EnumInfo<DcaMeasure> {
  static constexpr std::array<std::string_view, NEs<DcaMeasure>> Names{"Mean", "Sigma"};
};
template <>
struct EnumInfo<DcaAxis> {
  static constexpr std::array<std::string_view, NEs<DcaAxis>> Names{"Xy", "Z"};
};
template <>
struct EnumInfo<Detector> {
  static constexpr std::array<std::string_view, NEs<Detector>> Names{"Tpc", "Tof"};
  static constexpr std::array<std::string_view, NEs<Detector>> NamesLower{"tpc", "tof"};
  static constexpr std::array<std::string_view, NEs<Detector>> DisplayNames{"TPC", "TOF"};
};
template <>
struct EnumInfo<PidStrategy> {
  static constexpr std::array<std::string_view, NEs<PidStrategy>> Names{"Tpc", "TpcTof"};
  static constexpr std::array<std::string_view, NEs<PidStrategy>> NamesLower{"tpc", "tpcTof"};
  static constexpr std::array<std::string_view, NEs<PidStrategy>> DisplayNames{"TPC", "TPC#font[122]{-}TOF"};
  static constexpr std::array<PidStrategyAll, NEs<PidStrategy>> PidStrategyAllValues{PidStrategyAll::Tpc, PidStrategyAll::TpcTofCombined};
};
template <>
struct EnumInfo<PidStrategyAll> {
  static constexpr std::array<Detector, NEs<PidStrategyAll>> DetectorValues{Detector::Tpc, Detector::Tof, Detector::N, Detector::N};
};
template <>
struct EnumInfo<ParticleSpecies> {
  static constexpr std::array<std::string_view, NEs<ParticleSpecies>> Names{"Pi", "Ka", "Pr"};
  static constexpr std::array<std::string_view, NEs<ParticleSpecies>> DisplayNames{"Pion", "Kaon", "Proton"};
  static constexpr std::array<std::string_view, NEs<ParticleSpecies>> DisplayNamesLower{"pion", "kaon", "proton"};
  static constexpr std::array<ParticleSpeciesAll, NEs<ParticleSpecies>> ParticleSpeciesAllValues{ParticleSpeciesAll::Pion, ParticleSpeciesAll::Kaon, ParticleSpeciesAll::Proton};
  static constexpr std::array<std::array<std::int32_t, NEs<ChargeSpecies>>, NEs<ParticleSpecies>> PdgCodes{{{PDG_t::kPiPlus, PDG_t::kPiMinus}, {PDG_t::kKPlus, PDG_t::kKMinus}, {PDG_t::kProton, PDG_t::kProtonBar}}};
  static constexpr std::array<double, NEs<ParticleSpecies>> Masses{constants::physics::MassPiPlus, constants::physics::MassKPlus, constants::physics::MassProton};
};
template <>
struct EnumInfo<ParticleSpeciesAll> {
  static constexpr std::array<std::string_view, NEs<ParticleSpeciesAll>> Names{"Pi", "Ka", "Pr", ""};
  static constexpr std::array<std::string_view, NEs<ParticleSpeciesAll>> DisplayNames{"Pion", "Kaon", "Proton", "All"};
  static constexpr std::array<std::string_view, NEs<ParticleSpeciesAll>> DisplayNamesLower{"pion", "kaon", "proton", "all"};
  static constexpr std::array<std::string_view, NEs<ParticleSpeciesAll>> Titles{"#pi", "K", "p", ""};
  static constexpr std::array<ParticleSpecies, NEs<ParticleSpeciesAll>> ParticleSpeciesValues{ParticleSpecies::Pion, ParticleSpecies::Kaon, ParticleSpecies::Proton, ParticleSpecies::N};
};
template <>
struct EnumInfo<ChargeSpecies> {
  static constexpr std::array<std::string_view, NEs<ChargeSpecies>> Names{"P", "M"};
  static constexpr std::array<std::string_view, NEs<ChargeSpecies>> NamesLower{"p", "m"};
  static constexpr std::array<std::string_view, NEs<ChargeSpecies>> Titles{"+", "#minus"};
};
template <>
struct EnumInfo<ParticleNumber> {
  static constexpr std::array<std::string_view, NEs<ParticleNumber>> Names{"Ch", "Ka", "Pr"};
  static constexpr std::array<std::string_view, NEs<ParticleNumber>> DisplayNames{"Charge", "Kaon", "Proton"};
  static constexpr std::array<std::string_view, NEs<ParticleNumber>> DisplayNamesLower{"charge", "kaon", "proton"};
  static constexpr std::array<std::string_view, NEs<ParticleNumber>> Titles{"h", "K", "p"};
  static constexpr std::array<ParticleSpeciesAll, NEs<ParticleNumber>> ParticleSpeciesAllValues{ParticleSpeciesAll::All, ParticleSpeciesAll::Kaon, ParticleSpeciesAll::Proton};
};
template <>
struct EnumInfo<ChargeNumber> {
  static constexpr std::array<std::string_view, NEs<ChargeNumber>> Names{"P", "M", "T", "N"};
};

template <typename E, NameKind NameKindValue = NameKind::Default>
  requires IsValidEnum<E>
constexpr std::string_view getName(const std::int32_t index)
{
  if constexpr (NameKindValue == NameKind::Lower) {
    return EnumInfo<std::remove_cvref_t<E>>::NamesLower.at(index);
  } else if constexpr (NameKindValue == NameKind::Display) {
    return EnumInfo<std::remove_cvref_t<E>>::DisplayNames.at(index);
  } else if constexpr (NameKindValue == NameKind::DisplayLower) {
    return EnumInfo<std::remove_cvref_t<E>>::DisplayNamesLower.at(index);
  } else { // NameKindValue == NameKind::Default
    return EnumInfo<std::remove_cvref_t<E>>::Names.at(index);
  }
}
template <NameKind NameKindValue = NameKind::Default, typename E>
  requires IsValidEnum<E>
constexpr std::string_view getName(const E e)
{
  return getName<E, NameKindValue>(toI(e));
}
template <typename E>
  requires IsValidEnum<E>
constexpr std::vector<std::string> getDisplayNames()
{
  if constexpr (requires { EnumInfo<std::remove_cvref_t<E>>::DisplayNames; }) {
    return {EnumInfo<std::remove_cvref_t<E>>::DisplayNames.begin(), EnumInfo<std::remove_cvref_t<E>>::DisplayNames.end()};
  } else {
    return {EnumInfo<std::remove_cvref_t<E>>::Names.begin(), EnumInfo<std::remove_cvref_t<E>>::Names.end()};
  }
}
template <typename E>
  requires IsValidEnum<E>
constexpr std::string_view getTitle(const std::int32_t index)
{
  return EnumInfo<std::remove_cvref_t<E>>::Titles.at(index);
}
template <typename To, typename E>
  requires IsValidEnum<To, E>
constexpr To getValue(const E e) noexcept
{
  if constexpr (std::is_same_v<std::remove_cvref_t<To>, Detector>) {
    return EnumInfo<E>::DetectorValues[toI(e)];
  } else if constexpr (std::is_same_v<std::remove_cvref_t<To>, PidStrategyAll>) {
    return EnumInfo<E>::PidStrategyAllValues[toI(e)];
  } else if constexpr (std::is_same_v<std::remove_cvref_t<To>, ParticleSpecies>) {
    return EnumInfo<E>::ParticleSpeciesValues[toI(e)];
  } else if constexpr (std::is_same_v<std::remove_cvref_t<To>, ParticleSpeciesAll>) {
    return EnumInfo<E>::ParticleSpeciesAllValues[toI(e)];
  } else {
    return To::N;
  }
}
constexpr std::int32_t getPdgCode(const ParticleSpecies particleSpecies, const ChargeSpecies chargeSpecies) noexcept
{
  return EnumInfo<ParticleSpecies>::PdgCodes[toI(particleSpecies)][toI(chargeSpecies)];
}
constexpr double getMass(const ParticleSpecies particleSpecies) noexcept
{
  return EnumInfo<ParticleSpecies>::Masses[toI(particleSpecies)];
}

constexpr double NSigmaInvalid{-999.};
bool isValidNSigma(const double nSigma) noexcept { return std::abs(nSigma) < std::abs(NSigmaInvalid); }

struct ConfigSelection {
  std::array<std::int32_t, NEs<Selection>> cutsMaxNNotPvContributors{};
  std::array<double, NEs<Selection>> cutsMinItsNCls{};
  std::array<double, NEs<Selection>> cutsMaxItsChi2NCls{};
  std::array<double, NEs<Selection>> cutsMaxTpcChi2NCls{};
  std::array<double, NEs<Selection>> cutsMaxTpcNClsSharedRatio{};
  std::array<double, NEs<Selection>> cutsMinTpcNCrossedRows{};
  std::array<std::array<double, NEs<Selection>>, NEs<DcaAxis>> cutsMaxAbsNSigmaDca{};
  std::array<std::array<double, NEs<Selection>>, NEs<ParticleSpecies>> cutsMaxAbsNSigmaPid{};
};

namespace mini_collision_codec
{
constexpr std::int32_t NBinsVz{20};
constexpr std::array<double, NEs<RangeEdge>> RangeVz{-10., 10.};
constexpr std::int32_t NBinsCentrality{370};
constexpr std::array<double, NBinsCentrality + 1> BinEdgesCentrality{[]() consteval noexcept -> std::array<double, NBinsCentrality + 1> {
  constexpr std::array<double, 5> EdgesSelection{{{}, 0.1, 1., 10., 100.}};
  static_assert(std::ranges::adjacent_find(EdgesSelection, std::greater_equal{}) == EdgesSelection.end());
  constexpr std::array<std::int32_t, EdgesSelection.size() - 1> NBinsPerSection{100, 90, 90, 90};
  static_assert(std::cmp_equal(std::accumulate(NBinsPerSection.begin(), NBinsPerSection.end(), 0), NBinsCentrality));

  std::array<double, NBinsCentrality + 1> edges{};
  std::int32_t index{};
  edges[index++] = EdgesSelection.front();
  for (std::int32_t const& iSection : std::views::iota(0, static_cast<std::int32_t>(NBinsPerSection.size()))) {
    const double width{(EdgesSelection[iSection + 1] - EdgesSelection[iSection]) / NBinsPerSection[iSection]};
    for (std::int32_t const& iBin : std::views::iota(1, NBinsPerSection[iSection] + 1)) {
      edges[index++] = EdgesSelection[iSection] + iBin * width;
    }
  }
  return edges;
}()};
constexpr std::int32_t NStatesNoSameBunchPileup{2};
static_assert(std::cmp_less_equal(static_cast<std::uint64_t>(NBinsVz) * NBinsCentrality * NStatesNoSameBunchPileup * (NEs<Selection> + 1), static_cast<std::uint64_t>(std::numeric_limits<aod::mini_collision::Code::type>::max()) + 1));

std::optional<aod::mini_collision::Code::type> encode(const ConfigSelection& configSelection, const double vz, const double centrality, const bool flagNoSameBunchPileup, const std::int32_t nNotPvContributors) noexcept
{
  if (!(RangeVz[toI(RangeEdge::Min)] <= vz) || !(vz < RangeVz[toI(RangeEdge::Max)]) || !(BinEdgesCentrality.front() <= centrality) || !(centrality < BinEdgesCentrality.back())) {
    return std::nullopt;
  }

  const std::int32_t indexBinVz{static_cast<std::int32_t>(std::floor((NBinsVz / (RangeVz[toI(RangeEdge::Max)] - RangeVz[toI(RangeEdge::Min)])) * (vz - RangeVz[toI(RangeEdge::Min)])))};
  if (std::cmp_less(indexBinVz, 0) || std::cmp_greater_equal(indexBinVz, NBinsVz)) {
    return std::nullopt;
  }

  aod::mini_collision::Code::type code{static_cast<aod::mini_collision::Code::type>(indexBinVz)};
  code = code * NBinsCentrality + static_cast<std::int32_t>(std::ranges::upper_bound(BinEdgesCentrality, centrality) - BinEdgesCentrality.begin()) - 1;
  code = code * NStatesNoSameBunchPileup + static_cast<aod::mini_collision::Code::type>(flagNoSameBunchPileup);
  std::int32_t stateNNotPvContributors{toI(Selection::N)};
  for (std::int32_t const& iSelection : std::views::iota(0, NEs<Selection>)) {
    if (std::cmp_less(nNotPvContributors, configSelection.cutsMaxNNotPvContributors[iSelection])) {
      stateNNotPvContributors = iSelection;
      break;
    }
  }
  code = code * (NEs<Selection> + 1) + stateNNotPvContributors;
  return code;
}
} // namespace mini_collision_codec

namespace tiny_collision_codec
{
constexpr std::int32_t NStatesNTracks{4096};
constexpr std::array<std::uint32_t, 2> NsBitsCode{std::numeric_limits<aod::tiny_collision::CodeLow::type>::digits, std::numeric_limits<aod::tiny_collision::CodeHigh::type>::digits};
static_assert(std::cmp_less_equal(std::bit_width(static_cast<std::uint64_t>(mini_collision_codec::NBinsVz) * mini_collision_codec::NBinsCentrality * NStatesNTracks * NStatesNTracks - 1), std::accumulate(NsBitsCode.begin(), NsBitsCode.end(), std::uint32_t{})));

std::optional<std::tuple<aod::tiny_collision::CodeLow::type, aod::tiny_collision::CodeHigh::type>> encode(const double vz, const double centrality, const std::span<const std::uint16_t, NEs<ChargeSpecies>>& nsTracks) noexcept
{
  if (!(mini_collision_codec::RangeVz[toI(RangeEdge::Min)] <= vz) || !(vz < mini_collision_codec::RangeVz[toI(RangeEdge::Max)]) || !(mini_collision_codec::BinEdgesCentrality.front() <= centrality) || !(centrality < mini_collision_codec::BinEdgesCentrality.back())) {
    return std::nullopt;
  }

  const std::int32_t indexBinVz{static_cast<std::int32_t>(std::floor((mini_collision_codec::NBinsVz / (mini_collision_codec::RangeVz[toI(RangeEdge::Max)] - mini_collision_codec::RangeVz[toI(RangeEdge::Min)])) * (vz - mini_collision_codec::RangeVz[toI(RangeEdge::Min)])))};
  if (std::cmp_less(indexBinVz, 0) || std::cmp_greater_equal(indexBinVz, mini_collision_codec::NBinsVz)) {
    return std::nullopt;
  }

  std::uint64_t code{static_cast<std::uint64_t>(indexBinVz)};
  code = code * mini_collision_codec::NBinsCentrality + static_cast<std::int32_t>(std::ranges::upper_bound(mini_collision_codec::BinEdgesCentrality, centrality) - mini_collision_codec::BinEdgesCentrality.begin()) - 1;
  for (std::uint16_t const& nTracks : nsTracks) {
    if (std::cmp_greater_equal(nTracks, NStatesNTracks)) {
      LOG(fatal) << "Invalid number of tracks " << nTracks << ": must be less than " << NStatesNTracks << "!";
    }

    code = code * NStatesNTracks + nTracks;
  }
  return std::tuple{static_cast<aod::tiny_collision::CodeLow::type>(code), static_cast<aod::tiny_collision::CodeHigh::type>(code >> NsBitsCode[0])};
}
} // namespace tiny_collision_codec

namespace tiny_mc_collision_codec
{
constexpr std::array<std::uint32_t, 2> NsBitsCode{std::numeric_limits<aod::tiny_mc_collision::CodeLow::type>::digits, std::numeric_limits<aod::tiny_mc_collision::CodeHigh::type>::digits};
static_assert(std::cmp_less_equal(std::bit_width(static_cast<std::uint64_t>(tiny_collision_codec::NStatesNTracks) * tiny_collision_codec::NStatesNTracks - 1), std::accumulate(NsBitsCode.begin(), NsBitsCode.end(), std::uint32_t{})));

std::tuple<aod::tiny_mc_collision::CodeLow::type, aod::tiny_mc_collision::CodeHigh::type> encode(const std::span<const std::uint16_t, NEs<ChargeSpecies>>& nsMcParticles) noexcept
{
  std::uint64_t code{};
  for (std::uint16_t const& nMcParticles : nsMcParticles) {
    if (std::cmp_greater_equal(nMcParticles, tiny_collision_codec::NStatesNTracks)) {
      LOG(fatal) << "Invalid number of MC particles " << nMcParticles << ": must be less than " << tiny_collision_codec::NStatesNTracks << "!";
    }

    code = code * tiny_collision_codec::NStatesNTracks + nMcParticles;
  }
  return std::tuple{static_cast<aod::tiny_mc_collision::CodeLow::type>(code), static_cast<aod::tiny_mc_collision::CodeHigh::type>(code >> NsBitsCode[0])};
}
} // namespace tiny_mc_collision_codec

namespace mini_track_codec
{
constexpr std::int32_t NStatesPvContributor{2};
constexpr std::int32_t NBinsPt{18};
constexpr std::int32_t NBinsEta{16};
constexpr std::array<double, NEs<RangeEdge>> RangePt{0.2, 2.};
constexpr std::array<double, NEs<RangeEdge>> RangeEta{-0.8, 0.8};
constexpr std::array<std::uint32_t, 2> NsBitsCode{std::numeric_limits<aod::mini_track::CodeLow::type>::digits, std::numeric_limits<aod::mini_track::CodeHigh::type>::digits};
static_assert(std::cmp_less_equal(std::bit_width(static_cast<std::uint64_t>(NStatesPvContributor) * NEs<Selection> * NEs<Selection> * NEs<Selection> * NEs<Selection> * NEs<Selection> * NEs<Selection> * NBinsPt * NBinsEta * NEs<ChargeSpecies> * NEs<ParticleSpeciesAll> * NEs<Selection> - 1), std::accumulate(NsBitsCode.begin(), NsBitsCode.end(), std::uint32_t{})));

template <ParticleSpeciesAll ParticleSpeciesAllValue>
  requires IsValidEnumValue<ParticleSpeciesAllValue>
std::optional<std::tuple<aod::mini_track::CodeLow::type, aod::mini_track::CodeHigh::type>> encode(const ConfigSelection& configSelection, const bool isPvContributor, const double itsNCls, const double itsChi2NCls, const double tpcChi2NCls, const double tpcNClsSharedRatio, const double tpcNCrossedRows, const std::span<const double, NEs<DcaAxis>>& nsSigmaDca, const double pt, const double eta, const std::int32_t sign, const double absNSigmaPid) noexcept
{
  if (!(RangePt[toI(RangeEdge::Min)] <= pt) || !(pt < RangePt[toI(RangeEdge::Max)]) || !(RangeEta[toI(RangeEdge::Min)] <= eta) || !(eta < RangeEta[toI(RangeEdge::Max)])) {
    return std::nullopt;
  }

  const std::int32_t indexBinPt{static_cast<std::int32_t>(std::floor((NBinsPt / (RangePt[toI(RangeEdge::Max)] - RangePt[toI(RangeEdge::Min)])) * (pt - RangePt[toI(RangeEdge::Min)])))};
  if (std::cmp_less(indexBinPt, 0) || std::cmp_greater_equal(indexBinPt, NBinsPt)) {
    return std::nullopt;
  }

  const std::int32_t indexBinEta{static_cast<std::int32_t>(std::floor((NBinsEta / (RangeEta[toI(RangeEdge::Max)] - RangeEta[toI(RangeEdge::Min)])) * (eta - RangeEta[toI(RangeEdge::Min)])))};
  if (std::cmp_less(indexBinEta, 0) || std::cmp_greater_equal(indexBinEta, NBinsEta)) {
    return std::nullopt;
  }

  if (!std::isfinite(itsChi2NCls) || !std::ranges::all_of(nsSigmaDca, isValidNSigma)) {
    return std::nullopt;
  }

  static constexpr auto GetState{
    []<RangeEdge RangeEdgeValue>
      requires IsValidEnumValue<RangeEdgeValue>
    (const double input, const std::span<const double, NEs<Selection>>& cuts) constexpr noexcept -> Selection {
      for (std::int32_t const& iSelection : std::views::iota(0, NEs<Selection>)) {
        if constexpr (RangeEdgeValue == RangeEdge::Min) {
          if (input > cuts[iSelection]) {
            return static_cast<Selection>(iSelection);
          }
        } else { // RangeEdgeValue == RangeEdge::Max
          if (input < cuts[iSelection]) {
            return static_cast<Selection>(iSelection);
          }
        }
      }
      return Selection::N;
    }};

  std::uint64_t code{static_cast<std::uint64_t>(isPvContributor)};
  for (Selection const& state : std::to_array<Selection>(
         // cppcheck-suppress internalAstError
         {GetState.template operator()<RangeEdge::Min>(itsNCls, configSelection.cutsMinItsNCls),
          GetState.template operator()<RangeEdge::Max>(itsChi2NCls, configSelection.cutsMaxItsChi2NCls),
          GetState.template operator()<RangeEdge::Max>(tpcChi2NCls, configSelection.cutsMaxTpcChi2NCls),
          GetState.template operator()<RangeEdge::Max>(tpcNClsSharedRatio, configSelection.cutsMaxTpcNClsSharedRatio),
          GetState.template operator()<RangeEdge::Min>(tpcNCrossedRows, configSelection.cutsMinTpcNCrossedRows),
          std::ranges::max(std::views::iota(0, NEs<DcaAxis>) | std::views::transform([&configSelection, &nsSigmaDca](const std::int32_t indexDcaAxis) constexpr noexcept -> Selection { return GetState.template operator()<RangeEdge::Max>(std::abs(nsSigmaDca[indexDcaAxis]), configSelection.cutsMaxAbsNSigmaDca[indexDcaAxis]); }))})) {
    if (state == Selection::N) {
      return std::nullopt;
    }

    code = code * NEs<Selection> + toI(state);
  }
  code = code * NBinsPt + indexBinPt;
  code = code * NBinsEta + indexBinEta;
  code = code * NEs<ChargeSpecies> + (std::cmp_greater(sign, 0) ? toI(ChargeSpecies::Plus) : toI(ChargeSpecies::Minus));
  code = code * NEs<ParticleSpeciesAll> + toI(ParticleSpeciesAllValue);
  if constexpr (ParticleSpeciesAllValue != ParticleSpeciesAll::All) {
    const Selection statePid = GetState.template operator()<RangeEdge::Max>(absNSigmaPid, configSelection.cutsMaxAbsNSigmaPid[toI(getValue<ParticleSpecies>(ParticleSpeciesAllValue))]);
    if (statePid == Selection::N) {
      return std::nullopt;
    }

    code = code * NEs<Selection> + toI(statePid);
  } else { // ParticleSpeciesAllValue == ParticleSpeciesAll::All
    code = code * NEs<Selection> + toI(Selection::Default);
  }
  return std::tuple{static_cast<aod::mini_track::CodeLow::type>(code), static_cast<aod::mini_track::CodeHigh::type>(code >> NsBitsCode[0])};
}
} // namespace mini_track_codec

namespace particle_codec
{
static_assert(std::cmp_less_equal(static_cast<std::uint64_t>(mini_track_codec::NBinsPt) * mini_track_codec::NBinsEta * NEs<ChargeSpecies> * NEs<ParticleSpecies>, static_cast<std::uint64_t>(std::numeric_limits<aod::mini_mc_particle::Code::type>::max()) + 1));

template <ParticleSpecies ParticleSpeciesValue>
  requires IsValidEnumValue<ParticleSpeciesValue>
std::optional<aod::mini_mc_particle::Code::type> encode(const double pt, const double eta, const std::int32_t sign) noexcept
{
  if (!(mini_track_codec::RangePt[toI(RangeEdge::Min)] <= pt) || !(pt < mini_track_codec::RangePt[toI(RangeEdge::Max)]) || !(mini_track_codec::RangeEta[toI(RangeEdge::Min)] <= eta) || !(eta < mini_track_codec::RangeEta[toI(RangeEdge::Max)])) {
    return std::nullopt;
  }

  const std::int32_t indexBinPt{static_cast<std::int32_t>(std::floor((mini_track_codec::NBinsPt / (mini_track_codec::RangePt[toI(RangeEdge::Max)] - mini_track_codec::RangePt[toI(RangeEdge::Min)])) * (pt - mini_track_codec::RangePt[toI(RangeEdge::Min)])))};
  if (std::cmp_less(indexBinPt, 0) || std::cmp_greater_equal(indexBinPt, mini_track_codec::NBinsPt)) {
    return std::nullopt;
  }

  const std::int32_t indexBinEta{static_cast<std::int32_t>(std::floor((mini_track_codec::NBinsEta / (mini_track_codec::RangeEta[toI(RangeEdge::Max)] - mini_track_codec::RangeEta[toI(RangeEdge::Min)])) * (eta - mini_track_codec::RangeEta[toI(RangeEdge::Min)])))};
  if (std::cmp_less(indexBinEta, 0) || std::cmp_greater_equal(indexBinEta, mini_track_codec::NBinsEta)) {
    return std::nullopt;
  }

  aod::mini_mc_particle::Code::type code{static_cast<aod::mini_mc_particle::Code::type>(indexBinPt)};
  code = code * mini_track_codec::NBinsEta + indexBinEta;
  code = code * NEs<ChargeSpecies> + (std::cmp_greater(sign, 0) ? toI(ChargeSpecies::Plus) : toI(ChargeSpecies::Minus));
  code = code * NEs<ParticleSpecies> + toI(ParticleSpeciesValue);
  return code;
}
} // namespace particle_codec

double interpolate(const TH3* const h, const double x, const double y, const double z)
{
  if (h == nullptr) {
    return std::numeric_limits<double>::quiet_NaN();
  }

  static constexpr auto GetBinIndicesWeights{[](const TAxis* const a, const double position) -> std::array<std::pair<std::int32_t, double>, NEs<RangeEdge>> {
    if (!a) {
      return {};
    }

    const std::int32_t nBins{a->GetNbins()};
    if (std::cmp_equal(nBins, 1) || position <= a->GetBinCenter(1)) {
      return {{{1, 1.}, {1, {}}}};
    }
    if (position >= a->GetBinCenter(nBins)) {
      return {{{nBins, 1.}, {nBins, {}}}};
    }

    const std::int32_t indexBin{a->FindFixBin(position)};
    const std::int32_t indexBinLower{position < a->GetBinCenter(indexBin) ? indexBin - 1 : indexBin};
    const std::int32_t indexBinUpper{indexBinLower + 1};
    const double fraction{(position - a->GetBinCenter(indexBinLower)) / (a->GetBinCenter(indexBinUpper) - a->GetBinCenter(indexBinLower))};

    return {{{indexBinLower, 1. - fraction}, {indexBinUpper, fraction}}};
  }};

  const std::array<std::pair<std::int32_t, double>, NEs<RangeEdge>> indicesAndWeightsBinX{GetBinIndicesWeights(h->GetXaxis(), x)};
  const std::array<std::pair<std::int32_t, double>, NEs<RangeEdge>> indicesAndWeightsBinY{GetBinIndicesWeights(h->GetYaxis(), y)};
  const std::array<std::pair<std::int32_t, double>, NEs<RangeEdge>> indicesAndWeightsBinZ{GetBinIndicesWeights(h->GetZaxis(), z)};

  double result{};
  for (const auto& [iBinX, weightX] : indicesAndWeightsBinX) {
    for (const auto& [iBinY, weightY] : indicesAndWeightsBinY) {
      for (const auto& [iBinZ, weightZ] : indicesAndWeightsBinZ) {
        const double weight{weightX * weightY * weightZ};
        if (weight != 0.) {
          result += weight * h->GetBinContent(iBinX, iBinY, iBinZ);
        }
      }
    }
  }
  return result;
}
} // namespace

struct PartNumFluc {
  template <typename T>
    requires std::is_arithmetic_v<T>
  static constexpr std::int32_t nEnabled(const Configurable<LabeledArray<T>>& cfg) noexcept
  {
    const LabeledArray<T>& la{cfg.value};
    return std::ranges::count_if(std::span<const T>{la[0], static_cast<std::uint64_t>(la.rows()) * static_cast<std::uint64_t>(la.cols())}, [](const T input) constexpr noexcept -> bool { return input != 0; });
  }
  template <typename T>
    requires std::is_arithmetic_v<T>
  static constexpr bool isEnabled(const Configurable<LabeledArray<T>>& cfg) noexcept
  {
    return std::cmp_greater(nEnabled(cfg), 0);
  }

  template <typename Ts>
  static std::int64_t countTracksInCollision(const Ts& tracks, const std::int64_t globalIndexCollision)
  {
    std::int64_t nTracks{};
    for (const auto& track : tracks) {
      if (std::cmp_equal(track.collisionId(), globalIndexCollision)) {
        ++nTracks;
      }
    }
    return nTracks;
  }

  struct HolderCcdb {
    static constexpr std::int32_t NDimensionsEfficiency{4};

    const TList* lCcdb{};
    std::map<std::int32_t, std::pair<std::int32_t, std::int32_t>> runNumbersToIndicesRunAndGroup;
    std::int32_t indexRunGroupCurrent{};
    std::array<std::array<std::array<std::pair<const TFormula*, const TH3*>, NEs<ChargeSpecies>>, NEs<DcaAxis>>, NEs<DcaMeasure>> calibrationsPtMeasureDca{};
    std::array<std::array<std::array<const TH3*, NEs<ChargeSpecies>>, NEs<ParticleSpecies>>, NEs<Detector>> hsCentralityPtEtaShiftNSigmaPid{};
    std::array<std::array<std::array<const THnBase*, NEs<ChargeSpecies>>, NEs<ParticleSpecies>>, NEs<PidStrategy>> hsVzCentralityPtEtaEfficiency{};
  } holderCcdb{};

  struct HolderMcEvent {
    double vz{};
    std::array<std::array<std::int32_t, NEs<ChargeSpecies>>, NEs<ParticleNumber>> numbers{};
    std::array<std::array<std::int32_t, NEs<ChargeSpecies>>, NEs<ParticleNumber>> numbersEff{};

    constexpr void clear() noexcept { *this = {}; }
  } holderMcEvent{};

  struct HolderEvent {
    static constexpr std::array<double, NEs<RangeEdge>> RangeCentrality{{{}, 100.}};

    static constexpr bool isValidCentrality(const double centrality) noexcept { return RangeCentrality[toI(RangeEdge::Min)] <= centrality && centrality < RangeCentrality[toI(RangeEdge::Max)]; }

    std::int32_t runNumber{};
    std::int32_t indexRun{};
    std::int32_t indexRunGroup{};
    double vz{};
    std::array<std::int32_t, NEs<ChargeSpecies>> nsGlobalTracks{};
    std::array<std::int32_t, NEs<ChargeSpecies>> nsPvContributors{};
    std::array<std::array<std::array<double, NEs<ChargeSpecies>>, NEs<DcaAxis>>, NEs<DcaMeasure>> measuresDca{};
    std::array<std::int32_t, NEs<ChargeSpecies>> nsTofBeta{};
    double centralityCalibration{};
    double centrality{};
    std::int32_t indexSubgroup{};
    std::array<std::array<std::int32_t, NEs<ChargeSpecies>>, NEs<ParticleNumber>> numbers{};

    constexpr void clear() noexcept { *this = {}; }

    [[nodiscard]] constexpr std::int32_t getNGlobalTracks() const noexcept { return std::accumulate(nsGlobalTracks.begin(), nsGlobalTracks.end(), 0); }
    [[nodiscard]] constexpr std::int32_t getNPvContributors() const noexcept { return std::accumulate(nsPvContributors.begin(), nsPvContributors.end(), 0); }
    template <DcaMeasure DcaMeasureValue, DcaAxis DcaAxisValue>
      requires IsValidEnumValue<DcaMeasureValue, DcaAxisValue>
    [[nodiscard]] double getMeasureDca() const noexcept
    {
      const std::int32_t sumNGlobalTracks{getNGlobalTracks()};
      if (std::cmp_equal(sumNGlobalTracks, 0)) {
        return std::numeric_limits<double>::quiet_NaN();
      }

      double sumDca{};
      if constexpr (DcaMeasureValue == DcaMeasure::Sigma) {
        const double meanDca{getMeasureDca<DcaMeasure::Mean, DcaAxisValue>()};
        for (std::int32_t const& iChargeSpecies : std::views::iota(0, NEs<ChargeSpecies>)) {
          sumDca += (std::pow(measuresDca[toI(DcaMeasure::Sigma)][toI(DcaAxisValue)][iChargeSpecies], 2.) + std::pow(measuresDca[toI(DcaMeasure::Mean)][toI(DcaAxisValue)][iChargeSpecies] - meanDca, 2.)) * nsGlobalTracks[iChargeSpecies];
        }
        return std::sqrt(sumDca / sumNGlobalTracks);
      } else { // DcaMeasureValue == DcaMeasure::Mean
        for (std::int32_t const& iChargeSpecies : std::views::iota(0, NEs<ChargeSpecies>)) {
          sumDca += measuresDca[toI(DcaMeasure::Mean)][toI(DcaAxisValue)][iChargeSpecies] * nsGlobalTracks[iChargeSpecies];
        }
        return sumDca / sumNGlobalTracks;
      }
    }
    [[nodiscard]] constexpr std::int32_t getNTofBeta() const noexcept { return std::accumulate(nsTofBeta.begin(), nsTofBeta.end(), 0); }
  } holderEvent{};

  struct HolderMcParticle {
    std::int32_t pdgCode{};
    std::int32_t charge{};
    double pt{};
    double eta{};

    constexpr void clear() noexcept { *this = {}; }
  } holderMcParticle{};

  struct HolderTrack {
    static double truncateNSigma(const double nSigma, const double shift = {}) noexcept
    {
      const double nSigmaShifted{nSigma - shift};
      return isValidNSigma(nSigma) && isValidNSigma(nSigmaShifted) ? nSigmaShifted : NSigmaInvalid;
    }

    std::array<double, NEs<DcaAxis>> dcas{};
    std::int32_t sign{};
    double pt{};
    double eta{};
    double phi{};
    std::array<bool, NEs<Detector>> flagsPid{};
    std::array<std::array<double, NEs<ParticleSpecies>>, NEs<Detector>> nsSigmaPid{[]() consteval noexcept -> std::array<std::array<double, NEs<ParticleSpecies>>, NEs<Detector>> {
      std::array<std::array<double, NEs<ParticleSpecies>>, NEs<Detector>> result{};
      std::array<double, NEs<ParticleSpecies>> source{};
      source.fill(NSigmaInvalid);
      result.fill(source);
      return result;
    }()};

    [[nodiscard]] double getNSigmaPidCombined(const std::int32_t indexParticleSpecies) const noexcept
    {
      return truncateNSigma(std::copysign(std::hypot(nsSigmaPid[toI(Detector::Tpc)][indexParticleSpecies], nsSigmaPid[toI(Detector::Tof)][indexParticleSpecies]), nsSigmaPid[toI(Detector::Tpc)][indexParticleSpecies] + nsSigmaPid[toI(Detector::Tof)][indexParticleSpecies]));
    }

    constexpr void clear() noexcept { *this = {}; }
  } holderTrack{};

  struct HolderDerivedData {
    std::array<std::uint16_t, NEs<ChargeSpecies>> nsMcParticles{};
    std::array<std::uint16_t, NEs<ChargeSpecies>> nsTracks{};
    std::vector<aod::tiny_mc_particle::Code::type> codesMcParticle;
    std::vector<aod::tiny_track::Code::type> codesTrack;

    constexpr void clear() noexcept
    {
      nsMcParticles = {};
      nsTracks = {};
      codesMcParticle.clear();
      codesTrack.clear();
    }
  } holderDerivedData{};

  struct HolderMember {
    bool doQaAcceptance{};
    bool doQaPhi{};
    bool doQaPid{};
    bool doCalculationYield{};
    bool doCalculationPurity{};
    bool doCalculationFractionPrimary{};
    bool doCalculationFluctuation{};
    bool doStorageTinyTable{};
    bool doStorageMiniTable{};
    std::array<double, NEs<RangeEdge>> rangePtAll{std::numeric_limits<double>::max(), std::numeric_limits<double>::lowest()};
    std::optional<ConfigSelection> configSelection;
    std::mt19937_64 engineRandom{std::random_device{}()};
    std::array<std::array<std::unique_ptr<FluctuationCalculatorTrack>, NEs<ChargeNumber>>, NEs<ParticleNumber>> fluctuationCalculatorsTrackMcParticle{};
    std::array<std::array<std::unique_ptr<FluctuationCalculatorTrack>, NEs<ChargeNumber>>, NEs<ParticleNumber>> fluctuationCalculatorsTrackTrack{};
  } holderMember{};

  struct : ConfigurableGroup {
    std::string prefix{"cgCcdb"};
    Configurable<std::string> cfgUrl{"cfgUrl", "https://alice-ccdb.cern.ch", "Url of CCDB"};
    Configurable<std::string> cfgPath{"cfgPath", "Users/f/fasi/test", "Path in CCDB"};
    Configurable<std::int64_t> cfgTimestampLatest{"cfgTimestampLatest", -1, "Latest timestamp in CCDB"};
  } cgCcdb{};

  struct : ConfigurableGroup {
    std::string prefix{"cgAnalysis"};
    Configurable<bool> cfgFlagQaRun{"cfgFlagQaRun", {}, "Run QA flag"};
    Configurable<bool> cfgFlagQaEvent{"cfgFlagQaEvent", {}, "Event QA flag"};
    Configurable<bool> cfgFlagQaCentrality{"cfgFlagQaCentrality", {}, "Centrality QA flag"};
    Configurable<bool> cfgFlagQaTrack{"cfgFlagQaTrack", {}, "Track QA flag"};
    Configurable<bool> cfgFlagQaDca{"cfgFlagQaDca", {}, "DCA QA flag"};
    Configurable<LabeledArray<std::int32_t>> cfgFlagsQaAcceptance{"cfgFlagsQaAcceptance", {std::array<std::int32_t, NEs<ParticleSpeciesAll>>{}.data(), NEs<ParticleSpeciesAll>, getDisplayNames<ParticleSpeciesAll>()}, "Acceptance QA flags"};
    Configurable<LabeledArray<std::int32_t>> cfgFlagsQaPhi{"cfgFlagsQaPhi", {std::array<std::int32_t, NEs<ParticleSpeciesAll>>{}.data(), NEs<ParticleSpeciesAll>, getDisplayNames<ParticleSpeciesAll>()}, "Phi QA flags"};
    Configurable<LabeledArray<std::int32_t>> cfgFlagsQaPid{"cfgFlagsQaPid", {std::array<std::int32_t, NEs<ParticleSpeciesAll>>{}.data(), NEs<ParticleSpeciesAll>, getDisplayNames<ParticleSpeciesAll>()}, "PID QA flags"};
    Configurable<bool> cfgFlagQaMc{"cfgFlagQaMc", {}, "MC QA flag"};
    Configurable<LabeledArray<std::int32_t>> cfgFlagsCalculationYield{"cfgFlagsCalculationYield", {std::array<std::int32_t, NEs<ParticleSpecies>>{}.data(), NEs<ParticleSpecies>, getDisplayNames<ParticleSpecies>()}, "Yield calculation flags"};
    Configurable<LabeledArray<std::int32_t>> cfgFlagsCalculationPurity{"cfgFlagsCalculationPurity", {std::array<std::int32_t, NEs<ParticleSpecies>>{}.data(), NEs<ParticleSpecies>, getDisplayNames<ParticleSpecies>()}, "Purity calculation flags"};
    Configurable<LabeledArray<std::int32_t>> cfgFlagsCalculationFractionPrimary{"cfgFlagsCalculationFractionPrimary", {std::array<std::int32_t, NEs<ParticleSpecies>>{}.data(), NEs<ParticleSpecies>, getDisplayNames<ParticleSpecies>()}, "Primary fraction calculation flags"};
    Configurable<LabeledArray<std::int32_t>> cfgFlagsCalculationFluctuation{"cfgFlagsCalculationFluctuation", {std::array<std::int32_t, NEs<ParticleNumber>>{}.data(), NEs<ParticleNumber>, getDisplayNames<ParticleNumber>()}, "Fluctuation calculation flags"};
    Configurable<LabeledArray<std::int32_t>> cfgFlagsStorageTinyTable{"cfgFlagsStorageTinyTable", {std::array<std::int32_t, NEs<ParticleNumber>>{}.data(), NEs<ParticleNumber>, getDisplayNames<ParticleNumber>()}, "Tiny table storage flags"};
    Configurable<LabeledArray<std::int32_t>> cfgFlagsStorageMiniTable{"cfgFlagsStorageMiniTable", {std::array<std::int32_t, NEs<ParticleNumber>>{}.data(), NEs<ParticleNumber>, getDisplayNames<ParticleNumber>()}, "Mini table storage flags"};
  } cgAnalysis{};

  struct : ConfigurableGroup {
    std::string prefix{"cgEvent"};
    Configurable<bool> cfgFlagRejectionRunBad{"cfgFlagRejectionRunBad", {}, "Bad run rejection flag"};
    Configurable<bool> cfgFlagRejectionRunBadMc{"cfgFlagRejectionRunBadMc", {}, "MC bad run rejection flag"};
    Configurable<std::string> cfgLabelFlagsRct{"cfgLabelFlagsRct", "CBT_hadronPID", "RCT flags label"};
    Configurable<LabeledArray<std::int32_t>> cfgFlagsRct{"cfgFlagsRct", {std::array<std::int32_t, NEs<RctFlag>>{{{}, 1, 1}}.data(), NEs<RctFlag>, getDisplayNames<RctFlag>()}, "RCT flags"};
    Configurable<std::uint64_t> cfgBitsSelection{"cfgBitsSelection", std::uint64_t{0b01000000000001000000000000000000000000000000000000}, "Event selection bits"};
    Configurable<bool> cfgFlagInel{"cfgFlagInel", true, "Flag of requiring INEL > 0"};
    Configurable<bool> cfgFlagInelMc{"cfgFlagInelMc", true, "Flag of requiring MC INEL > 0"};
    Configurable<double> cfgCutMaxAbsVz{"cfgCutMaxAbsVz", 8., "Maximum absolute z-vertex position (cm)"};
    Configurable<double> cfgCutMaxAbsVzMc{"cfgCutMaxAbsVzMc", 8., "Maximum absolute MC z-vertex position (cm)"};
    Configurable<std::int32_t> cfgCutMaxOccupancy{"cfgCutMaxOccupancy", -1, "Maximum occupancy"};
    Configurable<LabeledArray<std::int32_t>> cfgCutsMaxNNotPvContributors{"cfgCutsMaxNNotPvContributors", {std::array<std::int32_t, NEs<Selection>>{3, 4, 5}.data(), NEs<Selection>, getDisplayNames<Selection>()}, "Maximum differences between nGlobalTracks and nPvContributors"};
    Configurable<std::int32_t> cfgIndexDefinitionCentrality{"cfgIndexDefinitionCentrality", 2, "Centrality definition index"};
    Configurable<bool> cfgFlagDefinitionCentralitySameQa{"cfgFlagDefinitionCentralitySameQa", {}, "Flag of using the same centrality definition for QA"};
    Configurable<std::int32_t> cfgNMultiplicityBinsAxis{"cfgNMultiplicityBinsAxis", 200, "Number of multiplicity bins for axis"};
    ConfigurableAxis cfgAxisCentralityCalibration{"cfgAxisCentralityCalibration", {VARIABLE_WIDTH, {}, 5., 10., 20., 30., 40., 50., 60., 70., 80., 100.}, "Centrality axis in calibration"};
    ConfigurableAxis cfgAxisCentrality{"cfgAxisCentrality", {20, {}, 100.}, "Centrality axis in fluctuation calculation"};
    Configurable<std::int32_t> cfgNSubgroups{"cfgNSubgroups", 30, "Number of subgroups in fluctuation calculation"};
    Configurable<double> cfgFactorStorageMiniTable{"cfgFactorStorageMiniTable", 1., "Mini table storage inverse probability factor"};
    Configurable<LabeledArray<std::int32_t>> cfgFlagsCollisionMc{"cfgFlagsCollisionMc", {std::array<std::int32_t, NEs<CollisionFlagMc>>{}.data(), NEs<CollisionFlagMc>, getDisplayNames<CollisionFlagMc>()}, "Collision flags in MC"};
    Configurable<bool> cfgFlagMcCollisionVz{"cfgFlagMcCollisionVz", true, "Flag of using z-vertex position of MC collision"};
  } cgEvent{};

  struct : ConfigurableGroup {
    std::string prefix{"cgTrack"};
    Configurable<bool> cfgFlagPvContributor{"cfgFlagPvContributor", true, "Flag of requiring PV contributor"};
    Configurable<LabeledArray<std::int32_t>> cfgCutsMinItsNCls{"cfgCutsMinItsNCls", {std::array<std::int32_t, NEs<Selection>>{6, 5, 4}.data(), NEs<Selection>, getDisplayNames<Selection>()}, "Minimum numbers of clusters ITS"};
    Configurable<LabeledArray<double>> cfgCutsMaxItsChi2NCls{"cfgCutsMaxItsChi2NCls", {std::array<double, NEs<Selection>>{25., 30., 35.}.data(), NEs<Selection>, getDisplayNames<Selection>()}, "Maximum chi2 per cluster ITS"};
    Configurable<std::int32_t> cfgCutMinTpcNCls{"cfgCutMinTpcNCls", 60, "Minimum number of found TPC clusters"};
    Configurable<double> cfgCutMinTpcChi2NCls{"cfgCutMinTpcChi2NCls", -1., "Minimum chi2 per cluster TPC"};
    Configurable<LabeledArray<double>> cfgCutsMaxTpcChi2NCls{"cfgCutsMaxTpcChi2NCls", {std::array<double, NEs<Selection>>{3., 3.5, 4.}.data(), NEs<Selection>, getDisplayNames<Selection>()}, "Maximum chi2 per cluster TPC"};
    Configurable<LabeledArray<double>> cfgCutsMaxTpcNClsSharedRatio{"cfgCutsMaxTpcNClsSharedRatio", {std::array<double, NEs<Selection>>{0.3, 0.4, 0.5}.data(), NEs<Selection>, getDisplayNames<Selection>()}, "Maximum ratios of shared clusters over clusters TPC"};
    Configurable<double> cfgCutMinTpcNClsRatio{"cfgCutMinTpcNClsRatio", -1., "Minimum ratio of clusters over findable clusters TPC"};
    Configurable<LabeledArray<std::int32_t>> cfgCutsMinTpcNCrossedRows{"cfgCutsMinTpcNCrossedRows", {std::array<std::int32_t, NEs<Selection>>{100, 90, 80}.data(), NEs<Selection>, getDisplayNames<Selection>()}, "Minimum numbers of crossed rows TPC"};
    Configurable<double> cfgCutMinTpcNCrossedRowsRatio{"cfgCutMinTpcNCrossedRowsRatio", -1., "Minimum ratio of crossed rows over findable clusters TPC"};
    Configurable<bool> cfgFlagRecalibrationDca{"cfgFlagRecalibrationDca", {}, "DCA recalibration flag"};
    Configurable<LabeledArray<double>> cfgCutsMaxAbsNSigmaDca{"cfgCutsMaxAbsNSigmaDca", {std::array<double, static_cast<std::uint64_t>(NEs<DcaAxis>) * static_cast<std::uint64_t>(NEs<Selection>)>{1.5, 2., 2.5, 1.5, 2., 2.5}.data(), NEs<DcaAxis>, NEs<Selection>, getDisplayNames<DcaAxis>(), getDisplayNames<Selection>()}, "Maximum absolute nSigma values of DCA (cm)"};
    Configurable<LabeledArray<double>> cfgCutsRangePt{"cfgCutsRangePt", {std::array<double, static_cast<std::uint64_t>(NEs<ParticleSpecies>) * static_cast<std::uint64_t>(NEs<RangeEdge>)>{0.2, 2., 0.3, 2., 0.4, 2.}.data(), NEs<ParticleSpecies>, NEs<RangeEdge>, getDisplayNames<ParticleSpecies>(), getDisplayNames<RangeEdge>()}, "pT ranges (GeV/c)"};
    Configurable<double> cfgCutMaxAbsEta{"cfgCutMaxAbsEta", 0.8, "Maximum absolute eta"};
    Configurable<LabeledArray<double>> cfgThresholdsPtTofPid{"cfgThresholdsPtTofPid", {std::array<double, NEs<ParticleSpecies>>{0.4, 0.4, 0.8}.data(), NEs<ParticleSpecies>, getDisplayNames<ParticleSpecies>()}, "pT (GeV/c) thresholds for TOF PID"};
    Configurable<LabeledArray<std::int32_t>> cfgFlagsRecalibrationNSigmaPid{"cfgFlagsRecalibrationNSigmaPid", {std::array<std::int32_t, NEs<ParticleSpecies>>{}.data(), NEs<ParticleSpecies>, getDisplayNames<ParticleSpecies>()}, "nSigma PID recalibration flags"};
    Configurable<bool> cfgFlagRejectionOthers{"cfgFlagRejectionOthers", {}, "Other particle species rejection flag"};
    Configurable<LabeledArray<double>> cfgCutsMaxAbsNSigmaPid{"cfgCutsMaxAbsNSigmaPid", {std::array<double, static_cast<std::uint64_t>(NEs<ParticleSpecies>) * static_cast<std::uint64_t>(NEs<Selection>)>{1.5, 2., 2.5, 1.5, 2., 2.5, 1.5, 2., 2.5}.data(), NEs<ParticleSpecies>, NEs<Selection>, getDisplayNames<ParticleSpecies>(), getDisplayNames<Selection>()}, "Maximum absolute nSigma values for PID"};
    Configurable<bool> cfgFlagMcParticlePhysicalPrimary{"cfgFlagMcParticlePhysicalPrimary", true, "Flag of requiring physical primary MC particle"};
    Configurable<bool> cfgFlagMcParticleMomentum{"cfgFlagMcParticleMomentum", true, "Flag of using momentum of MC particle"};
    Configurable<LabeledArray<std::int32_t>> cfgFlagsTrackMc{"cfgFlagsTrackMc", {std::array<std::int32_t, NEs<TrackFlagMc>>{}.data(), NEs<TrackFlagMc>, getDisplayNames<TrackFlagMc>()}, "Track flags in MC"};
  } cgTrack{};

  Service<framework::O2DatabasePDG> pdg{};
  Service<ccdb::BasicCCDBManager> ccdb{};

  aod::rctsel::RCTFlagsChecker rctFlagsChecker;

  Filter filterCollision{aod::evsel::sel8 == true};
  Filter filterTrack{requireTrackCutInFilter(TrackSelectionMask)};
  Filter filterMcCollision{aod::mccollisionprop::numRecoCollision > 0};

  struct : PresliceGroup {
    PresliceUnsorted<aod::McCollisions> mcCollisionsPerBc{aod::mccollision::bcId};
    Preslice<aod::JoinedTracksWithMc> tracksPerCollision{aod::track::collisionId};
    PresliceUnsorted<aod::JoinedTracksWithMc> tracksPerMcParticle{aod::mctracklabel::mcParticleId};
  } psg{};

  struct : ProducesGroup {
    Produces<aod::MiniCollisions> miniCollision{};
    Produces<aod::MiniMcParticles> miniMcParticle{};
    Produces<aod::MiniTracks> miniTrack{};
    Produces<aod::TinyMcCollisions> tinyMcCollision{};
    Produces<aod::TinyCollisions> tinyCollision{};
    Produces<aod::TinyMcParticles> tinyMcParticle{};
    Produces<aod::TinyTracks> tinyTrack{};
  } pg{};

  HistogramRegistry hrCalculationFluctuation{"hrCalculationFluctuation", {}, OutputObjHandlingPolicy::AnalysisObject, {}, true};
  HistogramRegistry hrCalculationFractionPrimary{"hrCalculationFractionPrimary", {}, OutputObjHandlingPolicy::AnalysisObject, {}, true};
  HistogramRegistry hrCalculationPurity{"hrCalculationPurity", {}, OutputObjHandlingPolicy::AnalysisObject, {}, true};
  HistogramRegistry hrCalculationYield{"hrCalculationYield", {}, OutputObjHandlingPolicy::AnalysisObject, {}, true};
  HistogramRegistry hrQaMc{"hrQaMc", {}, OutputObjHandlingPolicy::AnalysisObject, {}, true};
  HistogramRegistry hrQaPid{"hrQaPid", {}, OutputObjHandlingPolicy::AnalysisObject, {}, true};
  HistogramRegistry hrQaPhi{"hrQaPhi", {}, OutputObjHandlingPolicy::AnalysisObject, {}, true};
  HistogramRegistry hrQaAcceptance{"hrQaAcceptance", {}, OutputObjHandlingPolicy::AnalysisObject, {}, true};
  HistogramRegistry hrQaDca{"hrQaDca", {}, OutputObjHandlingPolicy::AnalysisObject, {}, true};
  HistogramRegistry hrQaTrack{"hrQaTrack", {}, OutputObjHandlingPolicy::AnalysisObject, {}, true};
  HistogramRegistry hrQaCentrality{"hrQaCentrality", {}, OutputObjHandlingPolicy::AnalysisObject, {}, true};
  HistogramRegistry hrQaEvent{"hrQaEvent", {}, OutputObjHandlingPolicy::AnalysisObject, {}, true};
  HistogramRegistry hrQaRun{"hrQaRun", {}, OutputObjHandlingPolicy::AnalysisObject, {}, true};
  HistogramRegistry hrCounter{"hrCounter", {}, OutputObjHandlingPolicy::AnalysisObject, {}, {}};

  void init(const InitContext&)
  {
    static constexpr auto ValidateLabeledArrayDimensions{[]<typename T>(const Configurable<LabeledArray<T>>& cfg, const std::int32_t nRowsExpected, const std::int32_t nColumnsExpected) -> void {
      const std::uint32_t nRows{cfg.value.rows()};
      const std::uint32_t nColumns{cfg.value.cols()};
      if (std::cmp_not_equal(nRows, nRowsExpected) || std::cmp_not_equal(nColumns, nColumnsExpected)) {
        LOG(fatal) << "Invalid dimensions for " << cfg.name << " (expected " << nRowsExpected << "x" << nColumnsExpected << ", got " << nRows << "x" << nColumns << ")!";
      }
    }};
    ValidateLabeledArrayDimensions(cgAnalysis.cfgFlagsQaAcceptance, 1, NEs<ParticleSpeciesAll>);
    ValidateLabeledArrayDimensions(cgAnalysis.cfgFlagsQaPhi, 1, NEs<ParticleSpeciesAll>);
    ValidateLabeledArrayDimensions(cgAnalysis.cfgFlagsQaPid, 1, NEs<ParticleSpeciesAll>);
    ValidateLabeledArrayDimensions(cgAnalysis.cfgFlagsCalculationYield, 1, NEs<ParticleSpecies>);
    ValidateLabeledArrayDimensions(cgAnalysis.cfgFlagsCalculationPurity, 1, NEs<ParticleSpecies>);
    ValidateLabeledArrayDimensions(cgAnalysis.cfgFlagsCalculationFractionPrimary, 1, NEs<ParticleSpecies>);
    ValidateLabeledArrayDimensions(cgAnalysis.cfgFlagsCalculationFluctuation, 1, NEs<ParticleNumber>);
    ValidateLabeledArrayDimensions(cgAnalysis.cfgFlagsStorageTinyTable, 1, NEs<ParticleNumber>);
    ValidateLabeledArrayDimensions(cgAnalysis.cfgFlagsStorageMiniTable, 1, NEs<ParticleNumber>);
    ValidateLabeledArrayDimensions(cgEvent.cfgFlagsRct, 1, NEs<RctFlag>);
    ValidateLabeledArrayDimensions(cgEvent.cfgCutsMaxNNotPvContributors, 1, NEs<Selection>);
    ValidateLabeledArrayDimensions(cgEvent.cfgFlagsCollisionMc, 1, NEs<CollisionFlagMc>);
    ValidateLabeledArrayDimensions(cgTrack.cfgCutsMinItsNCls, 1, NEs<Selection>);
    ValidateLabeledArrayDimensions(cgTrack.cfgCutsMaxItsChi2NCls, 1, NEs<Selection>);
    ValidateLabeledArrayDimensions(cgTrack.cfgCutsMaxTpcChi2NCls, 1, NEs<Selection>);
    ValidateLabeledArrayDimensions(cgTrack.cfgCutsMaxTpcNClsSharedRatio, 1, NEs<Selection>);
    ValidateLabeledArrayDimensions(cgTrack.cfgCutsMinTpcNCrossedRows, 1, NEs<Selection>);
    ValidateLabeledArrayDimensions(cgTrack.cfgCutsMaxAbsNSigmaDca, NEs<DcaAxis>, NEs<Selection>);
    ValidateLabeledArrayDimensions(cgTrack.cfgCutsRangePt, NEs<ParticleSpecies>, NEs<RangeEdge>);
    ValidateLabeledArrayDimensions(cgTrack.cfgThresholdsPtTofPid, 1, NEs<ParticleSpecies>);
    ValidateLabeledArrayDimensions(cgTrack.cfgFlagsRecalibrationNSigmaPid, 1, NEs<ParticleSpecies>);
    ValidateLabeledArrayDimensions(cgTrack.cfgCutsMaxAbsNSigmaPid, NEs<ParticleSpecies>, NEs<Selection>);
    ValidateLabeledArrayDimensions(cgTrack.cfgFlagsTrackMc, 1, NEs<TrackFlagMc>);

    holderMember.doQaAcceptance = isEnabled(cgAnalysis.cfgFlagsQaAcceptance);
    holderMember.doQaPhi = isEnabled(cgAnalysis.cfgFlagsQaPhi);
    holderMember.doQaPid = isEnabled(cgAnalysis.cfgFlagsQaPid);
    holderMember.doCalculationYield = isEnabled(cgAnalysis.cfgFlagsCalculationYield);
    holderMember.doCalculationPurity = isEnabled(cgAnalysis.cfgFlagsCalculationPurity);
    holderMember.doCalculationFractionPrimary = isEnabled(cgAnalysis.cfgFlagsCalculationFractionPrimary);
    holderMember.doCalculationFluctuation = isEnabled(cgAnalysis.cfgFlagsCalculationFluctuation);
    holderMember.doStorageTinyTable = isEnabled(cgAnalysis.cfgFlagsStorageTinyTable);
    holderMember.doStorageMiniTable = isEnabled(cgAnalysis.cfgFlagsStorageMiniTable);
    if (holderMember.doStorageMiniTable || isParticleNumberSelected<ParticleNumber::Charge>()) {
      for (std::int32_t const& iParticleSpecies : std::views::iota(0, NEs<ParticleSpecies>)) {
        holderMember.rangePtAll[toI(RangeEdge::Min)] = std::min(holderMember.rangePtAll[toI(RangeEdge::Min)], cgTrack.cfgCutsRangePt.value.get(iParticleSpecies, toI(RangeEdge::Min)));
        holderMember.rangePtAll[toI(RangeEdge::Max)] = std::max(holderMember.rangePtAll[toI(RangeEdge::Max)], cgTrack.cfgCutsRangePt.value.get(iParticleSpecies, toI(RangeEdge::Max)));
      }
    }

    if (doProcessRaw.value == doProcessMc.value) {
      LOG(fatal) << "Identical values of doProcessRaw and doProcessMc!";
    }
    if (doProcessMc.value) {
      LOG(info) << "Enabling MC data process.";
    } else {
      LOG(info) << "Enabling raw data process.";
    }
    if (std::cmp_greater(nEnabled(cgAnalysis.cfgFlagsCalculationFluctuation), 1)) {
      LOG(fatal) << "Invalid " << cgAnalysis.cfgFlagsCalculationFluctuation.name << "!";
    }
    if (std::cmp_greater(nEnabled(cgAnalysis.cfgFlagsStorageTinyTable), 1)) {
      LOG(fatal) << "Invalid " << cgAnalysis.cfgFlagsStorageTinyTable.name << "!";
    }
    if (std::cmp_greater(nEnabled(cgAnalysis.cfgFlagsStorageMiniTable), 1)) {
      LOG(fatal) << "Invalid " << cgAnalysis.cfgFlagsStorageMiniTable.name << "!";
    }
    if ((cgAnalysis.cfgFlagQaEvent.value || cgAnalysis.cfgFlagQaCentrality.value || (doProcessMc.value && cgAnalysis.cfgFlagQaMc.value) || holderMember.doCalculationFluctuation) && std::cmp_less_equal(cgEvent.cfgNMultiplicityBinsAxis.value, 0)) {
      LOG(fatal) << "Invalid " << cgEvent.cfgNMultiplicityBinsAxis.name << "!";
    }
    if (holderMember.doCalculationFluctuation && std::cmp_less_equal(cgEvent.cfgNSubgroups.value, 0)) {
      LOG(fatal) << "Invalid " << cgEvent.cfgNSubgroups.name << "!";
    }
    const Configurable<double>& cfgCutMaxAbsVz{doProcessMc.value && cgEvent.cfgFlagMcCollisionVz.value ? cgEvent.cfgCutMaxAbsVzMc : cgEvent.cfgCutMaxAbsVz};
    if ((holderMember.doQaAcceptance || holderMember.doCalculationYield) && !(cfgCutMaxAbsVz.value > 0.)) {
      LOG(fatal) << "Invalid " << cfgCutMaxAbsVz.name << "!";
    }
    if (doProcessMc.value && cgAnalysis.cfgFlagQaMc.value && !(cgEvent.cfgCutMaxAbsVzMc.value > 0.)) {
      LOG(fatal) << "Invalid " << cgEvent.cfgCutMaxAbsVzMc.name << "!";
    }

    static constexpr auto ValidateNSigmaCuts{[](const Configurable<LabeledArray<double>>& cfg) -> void {
      const LabeledArray<double>& cuts{cfg.value};
      if (std::ranges::any_of(std::span<const double>{cuts[0], static_cast<std::uint64_t>(cuts.rows()) * static_cast<std::uint64_t>(cuts.cols())}, [](const double cut) noexcept -> bool { return !(std::abs(cut) <= std::abs(NSigmaInvalid)); })) {
        LOG(fatal) << "Invalid " << cfg.name << "!";
      }
    }};
    ValidateNSigmaCuts(cgTrack.cfgCutsMaxAbsNSigmaDca);
    ValidateNSigmaCuts(cgTrack.cfgCutsMaxAbsNSigmaPid);

    if (holderMember.doStorageMiniTable) {
      holderMember.configSelection.emplace();
      for (std::int32_t const& iSelection : std::views::iota(0, NEs<Selection>)) {
        holderMember.configSelection->cutsMaxNNotPvContributors[iSelection] = cgEvent.cfgCutsMaxNNotPvContributors.value.get(iSelection);
        holderMember.configSelection->cutsMinItsNCls[iSelection] = cgTrack.cfgCutsMinItsNCls.value.get(iSelection);
        holderMember.configSelection->cutsMaxItsChi2NCls[iSelection] = cgTrack.cfgCutsMaxItsChi2NCls.value.get(iSelection);
        holderMember.configSelection->cutsMaxTpcChi2NCls[iSelection] = cgTrack.cfgCutsMaxTpcChi2NCls.value.get(iSelection);
        holderMember.configSelection->cutsMaxTpcNClsSharedRatio[iSelection] = cgTrack.cfgCutsMaxTpcNClsSharedRatio.value.get(iSelection);
        holderMember.configSelection->cutsMinTpcNCrossedRows[iSelection] = cgTrack.cfgCutsMinTpcNCrossedRows.value.get(iSelection);
      }
      for (std::int32_t const& iDcaAxis : std::views::iota(0, NEs<DcaAxis>)) {
        for (std::int32_t const& iSelection : std::views::iota(0, NEs<Selection>)) {
          holderMember.configSelection->cutsMaxAbsNSigmaDca[iDcaAxis][iSelection] = cgTrack.cfgCutsMaxAbsNSigmaDca.value.get(std::string{getName<DcaAxis>(iDcaAxis)}.c_str(), std::string{getName<Selection>(iSelection)}.c_str());
        }
      }
      for (std::int32_t const& iParticleSpecies : std::views::iota(0, NEs<ParticleSpecies>)) {
        for (std::int32_t const& iSelection : std::views::iota(0, NEs<Selection>)) {
          holderMember.configSelection->cutsMaxAbsNSigmaPid[iParticleSpecies][iSelection] = cgTrack.cfgCutsMaxAbsNSigmaPid.value.get(std::string{getName<ParticleSpecies, NameKind::Display>(iParticleSpecies)}.c_str(), std::string{getName<Selection>(iSelection)}.c_str());
        }
      }

      static constexpr auto ValidateCuts{
        []<RangeEdge RangeEdgeValue, typename T>
          requires IsValidEnumValue<RangeEdgeValue> && std::is_arithmetic_v<T>
        (const std::array<T, NEs<Selection>>& cuts, const std::string_view& name) constexpr -> void {
          for (std::int32_t const& iSelection : std::views::iota(0, NEs<Selection>)) {
            if (std::cmp_equal(iSelection, 0)) {
              continue;
            }

            if constexpr (RangeEdgeValue == RangeEdge::Min) {
              if (!(cuts[iSelection - 1] > cuts[iSelection])) {
                LOG(fatal) << "Values in " << name << " must satisfy " << getName(Selection::Tight) << " > " << getName(Selection::Default) << " > " << getName(Selection::Loose) << "!";
              }
            } else { // RangeEdgeValue == RangeEdge::Max
              if (!(cuts[iSelection - 1] < cuts[iSelection])) {
                LOG(fatal) << "Values in " << name << " must satisfy " << getName(Selection::Tight) << " < " << getName(Selection::Default) << " < " << getName(Selection::Loose) << "!";
              }
            }
          }
        }};
      ValidateCuts.template operator()<RangeEdge::Max>(holderMember.configSelection->cutsMaxNNotPvContributors, cgEvent.cfgCutsMaxNNotPvContributors.name);
      ValidateCuts.template operator()<RangeEdge::Min>(holderMember.configSelection->cutsMinItsNCls, cgTrack.cfgCutsMinItsNCls.name);
      ValidateCuts.template operator()<RangeEdge::Max>(holderMember.configSelection->cutsMaxItsChi2NCls, cgTrack.cfgCutsMaxItsChi2NCls.name);
      ValidateCuts.template operator()<RangeEdge::Max>(holderMember.configSelection->cutsMaxTpcChi2NCls, cgTrack.cfgCutsMaxTpcChi2NCls.name);
      ValidateCuts.template operator()<RangeEdge::Max>(holderMember.configSelection->cutsMaxTpcNClsSharedRatio, cgTrack.cfgCutsMaxTpcNClsSharedRatio.name);
      ValidateCuts.template operator()<RangeEdge::Min>(holderMember.configSelection->cutsMinTpcNCrossedRows, cgTrack.cfgCutsMinTpcNCrossedRows.name);
      for (std::int32_t const& iDcaAxis : std::views::iota(0, NEs<DcaAxis>)) {
        ValidateCuts.template operator()<RangeEdge::Max>(holderMember.configSelection->cutsMaxAbsNSigmaDca[iDcaAxis], cgTrack.cfgCutsMaxAbsNSigmaDca.name);
      }
      for (std::int32_t const& iParticleSpecies : std::views::iota(0, NEs<ParticleSpecies>)) {
        ValidateCuts.template operator()<RangeEdge::Max>(holderMember.configSelection->cutsMaxAbsNSigmaPid[iParticleSpecies], cgTrack.cfgCutsMaxAbsNSigmaPid.name);
      }
    }
    if (holderMember.doStorageMiniTable || holderMember.doStorageTinyTable) {
      if (constexpr double MaxAbsVzTable{std::min(-mini_collision_codec::RangeVz[toI(RangeEdge::Min)], mini_collision_codec::RangeVz[toI(RangeEdge::Max)])}; !(0. <= cfgCutMaxAbsVz.value) || !(cfgCutMaxAbsVz.value <= MaxAbsVzTable)) {
        LOG(fatal) << "Invalid " << cfgCutMaxAbsVz.name << "!";
      }

      if (constexpr double MaxAbsEtaTable{std::min(-mini_track_codec::RangeEta[toI(RangeEdge::Min)], mini_track_codec::RangeEta[toI(RangeEdge::Max)])}; !(0. <= cgTrack.cfgCutMaxAbsEta.value) || !(cgTrack.cfgCutMaxAbsEta.value <= MaxAbsEtaTable)) {
        LOG(fatal) << "Invalid " << cgTrack.cfgCutMaxAbsEta.name << "!";
      }

      constexpr double MinPtTable{mini_track_codec::RangePt[toI(RangeEdge::Min)]};
      constexpr double MaxPtTable{mini_track_codec::RangePt[toI(RangeEdge::Max)]};
      constexpr double InverseBinWidthPtTable{mini_track_codec::NBinsPt / (MaxPtTable - MinPtTable)};
      for (std::int32_t const& iParticleNumber : std::views::iota(0, NEs<ParticleNumber>)) {
        if (!static_cast<bool>(cgAnalysis.cfgFlagsStorageMiniTable.value.get(iParticleNumber)) && !static_cast<bool>(cgAnalysis.cfgFlagsStorageTinyTable.value.get(iParticleNumber))) {
          continue;
        }

        const ParticleSpeciesAll particleSpeciesAll{getValue<ParticleSpeciesAll>(static_cast<ParticleNumber>(iParticleNumber))};
        for (std::int32_t const& iParticleSpecies : std::views::iota(0, NEs<ParticleSpecies>)) {
          if (particleSpeciesAll != ParticleSpeciesAll::All && particleSpeciesAll != getValue<ParticleSpeciesAll>(static_cast<ParticleSpecies>(iParticleSpecies))) {
            continue;
          }

          const double ptMin{cgTrack.cfgCutsRangePt.value.get(iParticleSpecies, toI(RangeEdge::Min))};
          const double ptMax{cgTrack.cfgCutsRangePt.value.get(iParticleSpecies, toI(RangeEdge::Max))};
          if (!(MinPtTable <= ptMin) || !(ptMin <= ptMax) || !(ptMax <= MaxPtTable)) {
            LOG(fatal) << "Invalid " << cgTrack.cfgCutsRangePt.name << "!";
          }

          const double thresholdPtTofPid{cgTrack.cfgThresholdsPtTofPid.value.get(iParticleSpecies)};
          if (thresholdPtTofPid <= ptMin || ptMax <= thresholdPtTofPid) {
            continue;
          }

          const double positionBinPt{(thresholdPtTofPid - MinPtTable) * InverseBinWidthPtTable};
          if (!(std::abs(positionBinPt - std::round(positionBinPt)) <= 0x1.p-20)) {
            LOG(fatal) << "Invalid " << cgTrack.cfgThresholdsPtTofPid.name << "!";
          }
        }
      }
    }

    rctFlagsChecker.init(cgEvent.cfgLabelFlagsRct.value, static_cast<bool>(cgEvent.cfgFlagsRct.value.get(toI(RctFlag::Zdc))), static_cast<bool>(cgEvent.cfgFlagsRct.value.get(toI(RctFlag::Acceptance))), static_cast<bool>(cgEvent.cfgFlagsRct.value.get(toI(RctFlag::Table))));

    ccdb->setURL(cgCcdb.cfgUrl.value);
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    ccdb->setFatalWhenNull(true);
    if (std::cmp_greater_equal(cgCcdb.cfgTimestampLatest.value, 0)) {
      ccdb->setCreatedNotAfter(cgCcdb.cfgTimestampLatest.value);
    }

    readCcdb<true>();
    std::int32_t nRunsBad{};
    for (const auto& [runNumber, indexRunAndGroup] : holderCcdb.runNumbersToIndicesRunAndGroup) {
      const std::int32_t indexRunGroup{indexRunAndGroup.second};
      if (std::cmp_equal(indexRunGroup, 0) || (cgEvent.cfgFlagRejectionRunBad.value && std::cmp_less(indexRunGroup, 0))) {
        ++nRunsBad;
      }
    }

    if (holderCcdb.runNumbersToIndicesRunAndGroup.empty()) {
      LOG(info) << "No run process enabled.";
    } else {
      LOG(info) << "Number of runs: " << holderCcdb.runNumbersToIndicesRunAndGroup.size();
      if (std::cmp_less_equal(nRunsBad, 0)) {
        LOG(info) << "No run rejection enabled.";
      } else {
        LOG(info) << "Number of bad runs: " << nRunsBad;
      }
      for (const auto& [runNumber, indexRunAndGroup] : holderCcdb.runNumbersToIndicesRunAndGroup) {
        if (std::cmp_equal(indexRunAndGroup.second, 0) || (cgEvent.cfgFlagRejectionRunBad.value && std::cmp_less(indexRunAndGroup.second, 0))) {
          LOG(info) << "Enabling rejecting run: " << runNumber << " (" << indexRunAndGroup.second << ")";
        } else {
          LOG(info) << "Enabling processing run: " << runNumber << " (" << std::abs(indexRunAndGroup.second) << ")";
        }
      }
    }

    if (cgEvent.cfgLabelFlagsRct.value.empty()) {
      LOG(info) << "No RCT flags label enabled.";
    } else {
      LOG(info) << "Enabling RCT flags label: " << cgEvent.cfgLabelFlagsRct.value;
    }
    for (std::int32_t const& iFlag : std::views::iota(0, NEs<RctFlag>)) {
      if (static_cast<bool>(cgEvent.cfgFlagsRct.value.get(iFlag))) {
        LOG(info) << "Enabling RCT flag: " << getName<RctFlag, NameKind::DisplayLower>(iFlag);
      }
    }

    if (std::cmp_equal(cgEvent.cfgBitsSelection.value & ((std::uint64_t{1} << static_cast<std::uint32_t>(aod::evsel::EventSelectionFlags::kNsel)) - 1), 0)) {
      LOG(info) << "No event selection bit enabled.";
    } else {
      for (std::int32_t const& iBit : std::views::iota(0, aod::evsel::EventSelectionFlags::kNsel)) {
        if (static_cast<bool>((cgEvent.cfgBitsSelection.value >> static_cast<std::uint32_t>(iBit)) & std::uint64_t{1})) {
          LOG(info) << "Enabling event selection bit: " << aod::evsel::selectionLabels[iBit];
        }
      }
    }

    switch (cgEvent.cfgIndexDefinitionCentrality.value) {
      case toI(CentralityDefinition::Ft0a):
        LOG(info) << "Enabling centrality definition: FT0A";
        break;
      case toI(CentralityDefinition::Ft0c):
        LOG(info) << "Enabling centrality definition: FT0C";
        break;
      default:
        LOG(info) << "Enabling centrality definition: FT0M";
        break;
    }

    hrCounter.add("hNEvents", ";;No. of Events", {HistType::kTH1D, {{NEs<EventSelection> + aod::evsel::EventSelectionFlags::kNsel, -0.5, static_cast<double>(NEs<EventSelection> + aod::evsel::EventSelectionFlags::kNsel) - 0.5, "Selection"}}});
    if (doProcessMc.value) {
      hrCounter.add("hNEventsMc", ";;No. of MC Events", {HistType::kTH1D, {{NEs<McEventSelection>, -0.5, static_cast<double>(NEs<McEventSelection>) - 0.5, "Selection"}}});
    }

    if (cgAnalysis.cfgFlagQaRun.value) {
      LOG(info) << "Enabling run QA.";

      const HistogramConfigSpec hcsQaRun{HistType::kTProfile, {{static_cast<std::int32_t>(holderCcdb.runNumbersToIndicesRunAndGroup.size()), -0.5, static_cast<double>(holderCcdb.runNumbersToIndicesRunAndGroup.size()) - 0.5, "Run Index"}}};

      for (const auto& [name, title, isChargeSpeciesSeparated] : std::to_array<std::tuple<std::string, std::string, bool>>(
             {{"Vx", "#LT#it{V}_{#it{x}}#GT (cm)", false},
              {"Vy", "#LT#it{V}_{#it{y}}#GT (cm)", false},
              {"Vz", "#LT#it{V}_{#it{z}}#GT (cm)", false},
              {"MultiplicityFt0a", "FT0A #LTMultiplicity#GT", false},
              {"MultiplicityFt0c", "FT0C #LTMultiplicity#GT", false},
              {"CentralityNtpv", "NTPV #LTCentrality#GT", false},
              {"CentralityFt0a", "FT0A #LTCentrality#GT", false},
              {"CentralityFt0c", "FT0C #LTCentrality#GT", false},
              {"CentralityFt0m", "FT0M #LTCentrality#GT", false},
              {"NGlobalTracks", "#LTnGlobalTracks#GT", true},
              {"NPvContributors", "#LTnPvContributors#GT", true},
              {std::format("{}Dca{}", getName(DcaMeasure::Mean), getName(DcaAxis::Xy)), "#LT#LTDCA_{#it{xy}}#GT_{event}#GT (cm)", true},
              {std::format("{}Dca{}", getName(DcaMeasure::Sigma), getName(DcaAxis::Xy)), "#LT#it{#sigma}_{event}(DCA_{#it{xy}})#GT (cm)", true},
              {std::format("{}Dca{}", getName(DcaMeasure::Mean), getName(DcaAxis::Z)), "#LT#LTDCA_{#it{z}}#GT_{event}#GT (cm)", true},
              {std::format("{}Dca{}", getName(DcaMeasure::Sigma), getName(DcaAxis::Z)), "#LT#it{#sigma}_{event}(DCA_{#it{z}})#GT (cm)", true},
              {"NTofBeta", "#LTnTofBeta#GT", true},
              {"ItsNCls", "ITS #LTnClusters#GT", true},
              {"ItsChi2NCls", "ITS #LT#it{#chi}^{2}/nClusters#GT", true},
              {"TpcNCls", "TPC #LTnClusters#GT", true},
              {"TpcChi2NCls", "TPC #LT#it{#chi}^{2}/nClusters#GT", true},
              {"TpcNClsSharedRatio", "TPC #LTnSharedClusters/nClusters#GT", true},
              {"TpcNClsRatio", "TPC #LTnClusters/nFindableClusters#GT", true},
              {"TpcNCrossedRows", "TPC #LTnCrossedRows#GT", true},
              {"TpcNCrossedRowsRatio", "TPC #LTnCrossedRows/nFindableClusters#GT", true},
              {"Pt", "#LT#it{p}_{T}#GT (GeV/#it{c})", true},
              {"Eta", "#LT#it{#eta}#GT", true},
              {"Phi", "#LT#it{#varphi}#GT", true},
              {"TpcDeDx", "TPC #LTd#it{E}/d#it{x}#GT (a.u.)", true},
              {std::format("{}NSigma{}", getName(Detector::Tpc), getName(ParticleSpecies::Pion)), std::format("{} #LT#it{{n}}#it{{#sigma}}_{{#pi}}#GT", getName<NameKind::Display>(Detector::Tpc)), true},
              {std::format("{}NSigma{}", getName(Detector::Tpc), getName(ParticleSpecies::Kaon)), std::format("{} #LT#it{{n}}#it{{#sigma}}_{{K}}#GT", getName<NameKind::Display>(Detector::Tpc)), true},
              {std::format("{}NSigma{}", getName(Detector::Tpc), getName(ParticleSpecies::Proton)), std::format("{} #LT#it{{n}}#it{{#sigma}}_{{p}}#GT", getName<NameKind::Display>(Detector::Tpc)), true},
              {"TofInverseBeta", "TOF #LT1/#it{#beta}#GT", true},
              {std::format("{}NSigma{}", getName(Detector::Tof), getName(ParticleSpecies::Pion)), std::format("{} #LT#it{{n}}#it{{#sigma}}_{{#pi}}#GT", getName<NameKind::Display>(Detector::Tof)), true},
              {std::format("{}NSigma{}", getName(Detector::Tof), getName(ParticleSpecies::Kaon)), std::format("{} #LT#it{{n}}#it{{#sigma}}_{{K}}#GT", getName<NameKind::Display>(Detector::Tof)), true},
              {std::format("{}NSigma{}", getName(Detector::Tof), getName(ParticleSpecies::Proton)), std::format("{} #LT#it{{n}}#it{{#sigma}}_{{p}}#GT", getName<NameKind::Display>(Detector::Tof)), true}})) {
        if (!isChargeSpeciesSeparated) {
          hrQaRun.add(std::format("pRunIndex{}", name).c_str(), std::format(";;{}", title).c_str(), hcsQaRun);
        } else {
          hrQaRun.add(std::format("pRunIndex{}_{}", name, getName<NameKind::Lower>(ChargeSpecies::Plus)).c_str(), std::format(";;{} (#it{{q}}>0)", title).c_str(), hcsQaRun);
          hrQaRun.add(std::format("pRunIndex{}_{}", name, getName<NameKind::Lower>(ChargeSpecies::Minus)).c_str(), std::format(";;{} (#it{{q}}<0)", title).c_str(), hcsQaRun);
        }
      }
    }

    if (cgAnalysis.cfgFlagQaEvent.value) {
      LOG(info) << "Enabling event QA.";

      const AxisSpec asMultiplicity{cgEvent.cfgNMultiplicityBinsAxis.value, -0.5, cgEvent.cfgNMultiplicityBinsAxis.value - 0.5};
      const HistogramConfigSpec hcsQaEvent{HistType::kTHnSparseD, {asMultiplicity, asMultiplicity}};

      hrQaEvent.add("hVxVy", "", {HistType::kTHnSparseD, {{150, -0.15, 0.15, "#it{V}_{#it{x}} (cm)"}, {150, -0.15, 0.15, "#it{V}_{#it{y}} (cm)"}}});
      hrQaEvent.add("hVz", "", {HistType::kTH1D, {{300, -15., 15., "#it{V}_{#it{z}} (cm)"}}});
      hrQaEvent.add("hNPvContributorsNGlobalTracks", ";nPvContributors;nGlobalTracks;", hcsQaEvent);
      hrQaEvent.add(std::format("hNGlobalTracks{}Dca{}", getName(DcaMeasure::Mean), getName(DcaAxis::Xy)).c_str(), ";nGlobalTracks;", {HistType::kTHnSparseD, {asMultiplicity, {250, -0.25, 0.25, "#LTDCA_{#it{xy}}#GT_{event} (cm)"}}});
      hrQaEvent.add(std::format("hNGlobalTracks{}Dca{}_nPvContributorsCut", getName(DcaMeasure::Mean), getName(DcaAxis::Xy)).c_str(), ";nGlobalTracks;", {HistType::kTHnSparseD, {asMultiplicity, {250, -0.25, 0.25, "#LTDCA_{#it{xy}}#GT_{event} (cm)"}}});
      hrQaEvent.add(std::format("hNGlobalTracks{}Dca{}", getName(DcaMeasure::Mean), getName(DcaAxis::Z)).c_str(), ";nGlobalTracks;", {HistType::kTHnSparseD, {asMultiplicity, {200, -2., 2., "#LTDCA_{#it{z}}#GT_{event} (cm)"}}});
      hrQaEvent.add(std::format("hNGlobalTracks{}Dca{}_nPvContributorsCut", getName(DcaMeasure::Mean), getName(DcaAxis::Z)).c_str(), ";nGlobalTracks;", {HistType::kTHnSparseD, {asMultiplicity, {200, -2., 2., "#LTDCA_{#it{z}}#GT_{event} (cm)"}}});
      hrQaEvent.add("hNTofBetaNGlobalTracks", ";nTofBeta;nGlobalTracks;", hcsQaEvent);
      hrQaEvent.add("hNTofBetaNGlobalTracks_nPvContributorsCut", ";nTofBeta;nGlobalTracks;", hcsQaEvent);
    }

    if (cgAnalysis.cfgFlagQaCentrality.value) {
      LOG(info) << "Enabling centrality QA.";

      hrQaCentrality.add("hCentralitySelection", "", {HistType::kTHnSparseD, {{100, {}, 100., "Centrality (%)"}, {NEs<EventSelection> + aod::evsel::EventSelectionFlags::kNsel, -0.5, static_cast<double>(NEs<EventSelection> + aod::evsel::EventSelectionFlags::kNsel) - 0.5, "Selection"}}});
      hrQaCentrality.add("hCentralityMultiplicity", "", {HistType::kTHnSparseD, {{100, {}, 100., "Centrality (%)"}, {cgEvent.cfgNMultiplicityBinsAxis.value, -0.5, cgEvent.cfgNMultiplicityBinsAxis.value - 0.5, "Multiplicity"}}});
    }

    if (cgAnalysis.cfgFlagQaTrack.value) {
      LOG(info) << "Enabling track QA.";

      for (const auto& [name, hcs] : std::to_array<std::pair<std::string_view, HistogramConfigSpec>>(
             {{"ItsNClsChi2NCls", {HistType::kTHnSparseD, {{10, -0.5, 9.5, "ITS nClusters"}, {80, {}, 40., "ITS #it{#chi}^{2}/nClusters"}}}},
              {"TpcNClsChi2NCls", {HistType::kTHnSparseD, {{180, -0.5, 179.5, "TPC nClusters"}, {100, {}, 5., "TPC #it{#chi}^{2}/nClusters"}}}},
              {"TpcNClsNClsShared", {HistType::kTHnSparseD, {{180, -0.5, 179.5, "TPC nClusters"}, {180, -0.5, 179.5, "TPC nSharedClusters"}}}},
              {"TpcNClsNClsFindableNCrossedRows", {HistType::kTHnSparseD, {{180, -0.5, 179.5, "TPC nClusters"}, {180, -0.5, 179.5, "TPC nFindableClusters"}, {180, -0.5, 179.5, "TPC nCrossedRows"}}}}})) {
        for (std::int32_t const& iChargeSpecies : std::views::iota(0, NEs<ChargeSpecies>)) {
          hrQaTrack.add(std::format("h{}_{}", name, getName<ChargeSpecies, NameKind::Lower>(iChargeSpecies)).c_str(), "", hcs);
        }
      }
    }

    if (cgAnalysis.cfgFlagQaDca.value) {
      LOG(info) << "Enabling DCA QA.";

      const AxisSpec asCentrality{cgEvent.cfgAxisCentralityCalibration, "Centrality (%)"};
      const AxisSpec asPt{40, {}, 2., "#it{p}_{T} (GeV/#it{c})"};
      const AxisSpec asEta{24, -1.2, 1.2, "#it{#eta}"};
      const HistogramConfigSpec hcsQaDcaProfile{HistType::kTProfile3D, {asCentrality, asPt, asEta}};

      for (const auto& [name, title, hcs] : std::to_array<std::tuple<std::string, std::string_view, HistogramConfigSpec>>(
             {{std::format("hCentralityPtEtaDca{}", getName(DcaAxis::Xy)), "", {HistType::kTHnSparseD, {asCentrality, asPt, asEta, {100, -0.25, 0.25, "DCA_{#it{xy}} (cm)"}}}},
              {std::format("pCentralityPtEtaDca{}", getName(DcaAxis::Xy)), ";;#LTDCA_{#it{xy}}#GT (cm)", hcsQaDcaProfile},
              {std::format("hCentralityPtEtaDca{}", getName(DcaAxis::Z)), "", {HistType::kTHnSparseD, {asCentrality, asPt, asEta, {100, -0.5, 0.5, "DCA_{#it{z}} (cm)"}}}},
              {std::format("pCentralityPtEtaDca{}", getName(DcaAxis::Z)), ";;#LTDCA_{#it{z}}#GT (cm)", hcsQaDcaProfile}})) {
        for (std::int32_t const& iChargeSpecies : std::views::iota(0, NEs<ChargeSpecies>)) {
          hrQaDca.add(std::format("{}_{}", name, getName<ChargeSpecies, NameKind::Lower>(iChargeSpecies)).c_str(), std::string{title}.c_str(), hcs);
        }
      }
    }

    for (std::int32_t const& iParticleSpeciesAll : std::views::iota(0, NEs<ParticleSpeciesAll>)) {
      if (!static_cast<bool>(cgAnalysis.cfgFlagsQaAcceptance.value.get(iParticleSpeciesAll))) {
        continue;
      }

      LOG(info) << "Enabling " << getName<ParticleSpeciesAll, NameKind::DisplayLower>(iParticleSpeciesAll) << " acceptance QA.";

      for (std::int32_t const& iPidStrategy : std::views::iota(0, NEs<PidStrategy>)) {
        for (std::int32_t const& iChargeSpecies : std::views::iota(0, NEs<ChargeSpecies>)) {
          hrQaAcceptance.add(std::format("hEta{}Pt{}_{}Edge{}{}", doProcessMc.value ? "Mc" : "", doProcessMc.value ? "Mc" : "", getName<PidStrategy, NameKind::Lower>(iPidStrategy), getName<ParticleSpeciesAll>(iParticleSpeciesAll), getName<ChargeSpecies>(iChargeSpecies)).c_str(), "", {HistType::kTHnSparseD, {{300, -1.5, 1.5, "#it{#eta}"}, {250, {}, 2.5, "#it{p}_{T} (GeV/#it{c})"}}});
          if (!std::cmp_equal(iParticleSpeciesAll, toI(ParticleSpeciesAll::All))) {
            hrQaAcceptance.add(std::format("hRapidity{}Pt{}_{}Edge{}{}", doProcessMc.value ? "Mc" : "", doProcessMc.value ? "Mc" : "", getName<PidStrategy, NameKind::Lower>(iPidStrategy), getName<ParticleSpeciesAll>(iParticleSpeciesAll), getName<ChargeSpecies>(iChargeSpecies)).c_str(), "", {HistType::kTHnSparseD, {{300, -1.5, 1.5, "#it{y}"}, {250, {}, 2.5, "#it{p}_{T} (GeV/#it{c})"}}});
          }
        }
      }
    }

    for (std::int32_t const& iParticleSpeciesAll : std::views::iota(0, NEs<ParticleSpeciesAll>)) {
      if (!static_cast<bool>(cgAnalysis.cfgFlagsQaPhi.value.get(iParticleSpeciesAll))) {
        continue;
      }

      LOG(info) << "Enabling " << getName<ParticleSpeciesAll, NameKind::DisplayLower>(iParticleSpeciesAll) << " phi QA.";

      const HistogramConfigSpec hcsQaPhi{HistType::kTHnSparseF, {{cgEvent.cfgAxisCentralityCalibration, "Centrality (%)"}, {20, {}, 2., "#it{p}_{T} (GeV/#it{c})"}, {24, -1.2, 1.2, "#it{#eta}"}, {360, {}, constants::math::TwoPI, "#it{#varphi} (rad)"}}};

      for (std::int32_t const& iPidStrategy : std::views::iota(0, NEs<PidStrategy>)) {
        for (std::int32_t const& iChargeSpecies : std::views::iota(0, NEs<ChargeSpecies>)) {
          hrQaPhi.add(std::format("hCentralityPtEtaPhi_{}{}{}{}", doProcessMc.value ? "mc" : "", doProcessMc.value ? getName<PidStrategy>(iPidStrategy) : getName<PidStrategy, NameKind::Lower>(iPidStrategy), getName<ParticleSpeciesAll>(iParticleSpeciesAll), getName<ChargeSpecies>(iChargeSpecies)).c_str(), "", hcsQaPhi);
        }
      }
    }

    for (std::int32_t const& iParticleSpeciesAll : std::views::iota(0, NEs<ParticleSpeciesAll>)) {
      if (!static_cast<bool>(cgAnalysis.cfgFlagsQaPid.value.get(iParticleSpeciesAll))) {
        continue;
      }

      LOG(info) << "Enabling " << getName<ParticleSpeciesAll, NameKind::DisplayLower>(iParticleSpeciesAll) << " PID QA.";

      const AxisSpec asCentrality{cgEvent.cfgAxisCentralityCalibration, "Centrality (%)"};

      if (std::cmp_equal(iParticleSpeciesAll, toI(ParticleSpeciesAll::All))) {
        const AxisSpec asPOverQ{350, -3.5, 3.5, "#it{p}/#it{q} (GeV/#it{c})"};
        const AxisSpec asEta{48, -1.2, 1.2, "#it{#eta}"};

        hrQaPid.add("hCentralityPOverQEtaTpcLnDeDx", "", {HistType::kTHnSparseF, {asCentrality, asPOverQ, asEta, {240, 3., 9., "TPC ln(d#it{E}/d#it{x} (a.u.))"}}});
        hrQaPid.add("hCentralityPOverQEtaTofInverseBeta", "", {HistType::kTHnSparseF, {asCentrality, asPOverQ, asEta, {120, 0.5, 3.5, "TOF 1/#it{#beta}"}}});
      } else {
        const HistogramConfigSpec hcsQaPid{HistType::kTHnSparseF, {asCentrality, {40, {}, 2., "#it{p}_{T} (GeV/#it{c})"}, {32, -0.8, 0.8, "#it{#eta}"}, {300, -30., 30.}}};

        if (doProcessMc.value) {
          for (std::int32_t const& iDetector : std::views::iota(0, NEs<Detector>)) {
            for (std::int32_t const& iChargeSpecies : std::views::iota(0, NEs<ChargeSpecies>)) {
              hrQaPid.add(std::format("hCentralityPtEta{}NSigma{}_mc{}{}", getName<Detector>(iDetector), getName<ParticleSpeciesAll>(iParticleSpeciesAll), getName<ParticleSpeciesAll>(iParticleSpeciesAll), getName<ChargeSpecies>(iChargeSpecies)).c_str(), std::format(";;;;{} #it{{n}}#it{{#sigma}}_{{{}}};", getName<Detector, NameKind::Display>(iDetector), getTitle<ParticleSpeciesAll>(iParticleSpeciesAll)).c_str(), hcsQaPid);
            }
          }
        } else {
          for (std::int32_t const& iChargeSpecies : std::views::iota(0, NEs<ChargeSpecies>)) {
            hrQaPid.add(std::format("hCentralityPtEta{}NSigma{}_{}", getName(Detector::Tpc), getName<ParticleSpeciesAll>(iParticleSpeciesAll), getName<ChargeSpecies, NameKind::Lower>(iChargeSpecies)).c_str(), std::format(";;;;{} #it{{n}}#it{{#sigma}}_{{{}}};", getName<NameKind::Display>(Detector::Tpc), getTitle<ParticleSpeciesAll>(iParticleSpeciesAll)).c_str(), hcsQaPid);
          }
          for (std::int32_t const& iChargeSpecies : std::views::iota(0, NEs<ChargeSpecies>)) {
            hrQaPid.add(std::format("hCentralityPtEta{}NSigma{}_{}{}{}", getName(Detector::Tpc), getName<ParticleSpeciesAll>(iParticleSpeciesAll), getName<NameKind::Lower>(Detector::Tof), getName<ParticleSpeciesAll>(iParticleSpeciesAll), getName<ChargeSpecies>(iChargeSpecies)).c_str(), std::format(";;;;{} #it{{n}}#it{{#sigma}}_{{{}}};", getName<NameKind::Display>(Detector::Tpc), getTitle<ParticleSpeciesAll>(iParticleSpeciesAll)).c_str(), hcsQaPid);
          }
          for (std::int32_t const& iChargeSpecies : std::views::iota(0, NEs<ChargeSpecies>)) {
            hrQaPid.add(std::format("hCentralityPtEta{}NSigma{}_{}{}{}", getName(Detector::Tof), getName<ParticleSpeciesAll>(iParticleSpeciesAll), getName<NameKind::Lower>(Detector::Tpc), getName<ParticleSpeciesAll>(iParticleSpeciesAll), getName<ChargeSpecies>(iChargeSpecies)).c_str(), std::format(";;;;{} #it{{n}}#it{{#sigma}}_{{{}}};", getName<NameKind::Display>(Detector::Tof), getTitle<ParticleSpeciesAll>(iParticleSpeciesAll)).c_str(), hcsQaPid);
          }
          for (std::int32_t const& iChargeSpecies : std::views::iota(0, NEs<ChargeSpecies>)) {
            hrQaPid.add(std::format("hCentralityPtEta{}NSigma{}_{}", getName(PidStrategy::TpcTof), getName<ParticleSpeciesAll>(iParticleSpeciesAll), getName<ChargeSpecies, NameKind::Lower>(iChargeSpecies)).c_str(), std::format(";;;;{} #it{{n}}#it{{#sigma}}_{{{}}};", getName<NameKind::Display>(PidStrategy::TpcTof), getTitle<ParticleSpeciesAll>(iParticleSpeciesAll)).c_str(), hcsQaPid);
          }
        }
      }
    }

    if (doProcessMc.value && cgAnalysis.cfgFlagQaMc.value) {
      LOG(info) << "Enabling MC QA.";

      const double maxAbsVz{std::ceil(std::min(cgEvent.cfgCutMaxAbsVzMc.value, 10.))};
      const std::int32_t nBinsTracksPerMcParticle{std::max(cgEvent.cfgNMultiplicityBinsAxis.value / 10, 1)};
      const AxisSpec asCentrality{cgEvent.cfgAxisCentrality, "Centrality (%)"};

      hrQaMc.add("hNCollisionsPerMcCollision", "", {HistType::kTH1D, {{20, -0.5, 19.5, "No. of Collisions per MC Collision"}}});
      hrQaMc.add("hCentralityVzMcDeltaVz", "", {HistType::kTHnSparseF, {asCentrality, {static_cast<std::int32_t>(maxAbsVz) * 20, -maxAbsVz, maxAbsVz, "#it{V}_{#it{z}}^{gen} (cm)"}, {200, -0.2, 0.2, "#it{V}_{#it{z}}^{rec}#minus#it{V}_{#it{z}}^{gen} (cm)"}}});
      hrQaMc.add("hCentralityPileup", "", {HistType::kTHnSparseF, {asCentrality, {2, -0.5, 1.5, aod::evsel::selectionLabels[aod::evsel::kNoSameBunchPileup]}, {10, -0.5, 9.5, "nGlobalTracks#minusnPvContributors"}, {2, -0.5, 1.5, "In-Bunch Pileup"}, {cgEvent.cfgNMultiplicityBinsAxis.value, -0.5, cgEvent.cfgNMultiplicityBinsAxis.value - 0.5, "No. of Out-of-Bunch PV Contributors"}, {cgEvent.cfgNMultiplicityBinsAxis.value, -0.5, cgEvent.cfgNMultiplicityBinsAxis.value - 0.5, "No. of Out-of-Bunch Non-PV Global Tracks"}}});
      hrQaMc.add("hCentralityNTracksPerMcParticle", "", {HistType::kTHnSparseD, {asCentrality, {nBinsTracksPerMcParticle, -0.5, nBinsTracksPerMcParticle - 0.5, "No. of Tracks per MC Particle"}}});
      hrQaMc.add("hCentralityPtMcEtaMcDeltaPt", "", {HistType::kTHnSparseF, {asCentrality, {200, {}, 2., "#it{p}_{T}^{gen} (GeV/#it{c})"}, {24, -1.2, 1.2, "#it{#eta}_{gen}"}, {320, -0.8, 0.8, "#it{p}_{T}^{rec}#minus#it{p}_{T}^{gen} (GeV/#it{c})"}}});
      hrQaMc.add("hCentralityPtMcEtaMcDeltaEta", "", {HistType::kTHnSparseF, {asCentrality, {20, {}, 2., "#it{p}_{T}^{gen} (GeV/#it{c})"}, {240, -1.2, 1.2, "#it{#eta}_{gen}"}, {160, -0.4, 0.4, "#it{#eta}_{rec}#minus#it{#eta}_{gen}"}}});
    }

    for (std::int32_t const& iParticleSpecies : std::views::iota(0, NEs<ParticleSpecies>)) {
      if (!static_cast<bool>(cgAnalysis.cfgFlagsCalculationYield.value.get(iParticleSpecies))) {
        continue;
      }
      LOG(info) << "Enabling " << getName<ParticleSpecies, NameKind::DisplayLower>(iParticleSpecies) << " yield calculation.";

      const double maxAbsVz{std::ceil(std::min(cfgCutMaxAbsVz.value, 10.))};
      const HistogramConfigSpec hcsCalculationYield{HistType::kTHnSparseF, {{static_cast<std::int32_t>(maxAbsVz) * 2, -maxAbsVz, maxAbsVz, "#it{V}_{#it{z}} (cm)"}, {cgEvent.cfgAxisCentralityCalibration, "Centrality (%)"}, {40, {}, 2., "#it{p}_{T} (GeV/#it{c})"}, {32, -0.8, 0.8, "#it{#eta}"}}};

      if (doProcessMc.value) {
        for (std::int32_t const& iChargeSpecies : std::views::iota(0, NEs<ChargeSpecies>)) {
          hrCalculationYield.add(std::format("hVzCentralityPtMcEtaMc_mc{}{}", getName<ParticleSpecies>(iParticleSpecies), getName<ChargeSpecies>(iChargeSpecies)).c_str(), "", hcsCalculationYield);
        }
        for (std::int32_t const& iPidStrategy : std::views::iota(0, NEs<PidStrategy>)) {
          for (std::int32_t const& iChargeSpecies : std::views::iota(0, NEs<ChargeSpecies>)) {
            if (cgTrack.cfgFlagMcParticleMomentum.value) {
              hrCalculationYield.add(std::format("hVzCentralityPtMcEtaMc_mc{}{}{}", getName<PidStrategy>(iPidStrategy), getName<ParticleSpecies>(iParticleSpecies), getName<ChargeSpecies>(iChargeSpecies)).c_str(), "", hcsCalculationYield);
            } else {
              hrCalculationYield.add(std::format("hVzCentralityPtEta_mc{}{}{}", getName<PidStrategy>(iPidStrategy), getName<ParticleSpecies>(iParticleSpecies), getName<ChargeSpecies>(iChargeSpecies)).c_str(), "", hcsCalculationYield);
            }
          }
        }
      } else {
        for (std::int32_t const& iPidStrategy : std::views::iota(0, NEs<PidStrategy>)) {
          for (std::int32_t const& iChargeSpecies : std::views::iota(0, NEs<ChargeSpecies>)) {
            hrCalculationYield.add(std::format("hVzCentralityPtEta_{}{}{}", getName<PidStrategy, NameKind::Lower>(iPidStrategy), getName<ParticleSpecies>(iParticleSpecies), getName<ChargeSpecies>(iChargeSpecies)).c_str(), "", hcsCalculationYield);
          }
        }
      }
    }

    if (doProcessMc.value) {
      for (std::int32_t const& iParticleSpecies : std::views::iota(0, NEs<ParticleSpecies>)) {
        if (!static_cast<bool>(cgAnalysis.cfgFlagsCalculationPurity.value.get(iParticleSpecies))) {
          continue;
        }

        LOG(info) << "Enabling " << getName<ParticleSpecies, NameKind::DisplayLower>(iParticleSpecies) << " purity calculation.";

        const HistogramConfigSpec hcsCalculationPurity{HistType::kTProfile3D, {{cgEvent.cfgAxisCentralityCalibration, "Centrality (%)"}, {20, {}, 2., "#it{p}_{T} (GeV/#it{c})"}, {16, -0.8, 0.8, "#it{#eta}"}}};

        for (std::int32_t const& iPidStrategy : std::views::iota(0, NEs<PidStrategy>)) {
          for (std::int32_t const& iChargeSpecies : std::views::iota(0, NEs<ChargeSpecies>)) {
            hrCalculationPurity.add(std::format("pCentralityPtEtaPurity{}{}{}", getName<PidStrategy>(iPidStrategy), getName<ParticleSpecies>(iParticleSpecies), getName<ChargeSpecies>(iChargeSpecies)).c_str(), "", hcsCalculationPurity);
          }
        }
      }
    }

    if (doProcessMc.value) {
      for (std::int32_t const& iParticleSpecies : std::views::iota(0, NEs<ParticleSpecies>)) {
        if (!static_cast<bool>(cgAnalysis.cfgFlagsCalculationFractionPrimary.value.get(iParticleSpecies))) {
          continue;
        }

        LOG(info) << "Enabling " << getName<ParticleSpecies, NameKind::DisplayLower>(iParticleSpecies) << " primary fraction calculation.";

        const HistogramConfigSpec hcsCalculationFractionPrimary{HistType::kTProfile3D, {{cgEvent.cfgAxisCentralityCalibration, "Centrality (%)"}, {20, {}, 2., "#it{p}_{T} (GeV/#it{c})"}, {16, -0.8, 0.8, "#it{#eta}"}}};

        for (std::int32_t const& iPidStrategy : std::views::iota(0, NEs<PidStrategy>)) {
          for (std::int32_t const& iChargeSpecies : std::views::iota(0, NEs<ChargeSpecies>)) {
            hrCalculationFractionPrimary.add(std::format("pCentralityPtEtaFractionPrimary{}{}{}", getName<PidStrategy>(iPidStrategy), getName<ParticleSpecies>(iParticleSpecies), getName<ChargeSpecies>(iChargeSpecies)).c_str(), "", hcsCalculationFractionPrimary);
          }
        }
      }
    }

    for (std::int32_t const& iParticleNumber : std::views::iota(0, NEs<ParticleNumber>)) {
      if (!static_cast<bool>(cgAnalysis.cfgFlagsCalculationFluctuation.value.get(iParticleNumber))) {
        continue;
      }

      LOG(info) << "Enabling " << getName<ParticleNumber, NameKind::DisplayLower>(iParticleNumber) << " number fluctuation calculation.";

      const AxisSpec asCentrality{cgEvent.cfgAxisCentrality, "Centrality (%)"};
      const AxisSpec asMultiplicity{cgEvent.cfgNMultiplicityBinsAxis.value, -0.5, cgEvent.cfgNMultiplicityBinsAxis.value - 0.5};
      const HistogramConfigSpec hcsDistribution{HistType::kTHnSparseD, {asCentrality, asMultiplicity, asMultiplicity}};
      const HistogramConfigSpec hcsFluctuationCalculator{HistType::kTH3D, {asCentrality, {cgEvent.cfgNSubgroups.value, -0.5, cgEvent.cfgNSubgroups.value - 0.5, "Subgroup Index"}, {fluctuation_calculator_base::NOrderKeys, -0.5, fluctuation_calculator_base::NOrderKeys - 0.5, "Order Key Index"}}};

      for (std::int32_t const& iChargeNumber : std::views::iota(0, NEs<ChargeNumber>)) {
        if (doProcessMc.value) {
          holderMember.fluctuationCalculatorsTrackMcParticle[iParticleNumber][iChargeNumber] = std::make_unique<FluctuationCalculatorTrack>();
        }
        holderMember.fluctuationCalculatorsTrackTrack[iParticleNumber][iChargeNumber] = std::make_unique<FluctuationCalculatorTrack>();
      }

      if (doProcessMc.value) {
        hrCalculationFluctuation.add(std::format("hCentralityN{}{}N{}{}_mc", getName<ParticleNumber>(iParticleNumber), getName(ChargeSpecies::Plus), getName<ParticleNumber>(iParticleNumber), getName(ChargeSpecies::Minus)).c_str(), std::format(";;#it{{N}}({}^{{{}}});#it{{N}}({}^{{{}}});", getTitle<ParticleNumber>(iParticleNumber), getTitle<ChargeSpecies>(toI(ChargeSpecies::Plus)), getTitle<ParticleNumber>(iParticleNumber), getTitle<ChargeSpecies>(toI(ChargeSpecies::Minus))).c_str(), hcsDistribution);
        hrCalculationFluctuation.add(std::format("hCentralityN{}{}N{}{}_mcEff", getName<ParticleNumber>(iParticleNumber), getName(ChargeSpecies::Plus), getName<ParticleNumber>(iParticleNumber), getName(ChargeSpecies::Minus)).c_str(), std::format(";;#it{{N}}({}^{{{}}});#it{{N}}({}^{{{}}});", getTitle<ParticleNumber>(iParticleNumber), getTitle<ChargeSpecies>(toI(ChargeSpecies::Plus)), getTitle<ParticleNumber>(iParticleNumber), getTitle<ChargeSpecies>(toI(ChargeSpecies::Minus))).c_str(), hcsDistribution);
        for (std::int32_t const& iChargeNumber : std::views::iota(0, NEs<ChargeNumber>)) {
          const std::shared_ptr<TH3> hFluctuationCalculator{hrCalculationFluctuation.add<TH3>(std::format("hFluctuationCalculator{}{}_mc", getName<ParticleNumber>(iParticleNumber), getName<ChargeNumber>(iChargeNumber)).c_str(), "", hcsFluctuationCalculator)};
          hFluctuationCalculator->SetBit(TH3::kIsNotW);
          hFluctuationCalculator->Sumw2({});
        }
      }
      hrCalculationFluctuation.add(std::format("hCentralityN{}{}N{}{}", getName<ParticleNumber>(iParticleNumber), getName(ChargeSpecies::Plus), getName<ParticleNumber>(iParticleNumber), getName(ChargeSpecies::Minus)).c_str(), std::format(";;#it{{N}}({}^{{{}}});#it{{N}}({}^{{{}}});", getTitle<ParticleNumber>(iParticleNumber), getTitle<ChargeSpecies>(toI(ChargeSpecies::Plus)), getTitle<ParticleNumber>(iParticleNumber), getTitle<ChargeSpecies>(toI(ChargeSpecies::Minus))).c_str(), hcsDistribution);
      for (std::int32_t const& iChargeNumber : std::views::iota(0, NEs<ChargeNumber>)) {
        const std::shared_ptr<TH3> hFluctuationCalculator{hrCalculationFluctuation.add<TH3>(std::format("hFluctuationCalculator{}{}", getName<ParticleNumber>(iParticleNumber), getName<ChargeNumber>(iChargeNumber)).c_str(), "", hcsFluctuationCalculator)};
        hFluctuationCalculator->SetBit(TH3::kIsNotW);
        hFluctuationCalculator->Sumw2({});
      }
    }

    if (holderMember.doStorageTinyTable) {
      const std::uint32_t capacityCodes{static_cast<std::uint32_t>(std::max(cgEvent.cfgNMultiplicityBinsAxis.value, {}))};
      holderDerivedData.codesTrack.reserve(capacityCodes);
      if (doProcessMc.value) {
        holderDerivedData.codesMcParticle.reserve(capacityCodes);
      }
      for (std::int32_t const& iParticleNumber : std::views::iota(0, NEs<ParticleNumber>)) {
        if (static_cast<bool>(cgAnalysis.cfgFlagsStorageTinyTable.value.get(iParticleNumber))) {
          LOG(info) << "Enabling " << getName<ParticleNumber, NameKind::DisplayLower>(iParticleNumber) << " tiny table storage.";
        }
      }
    }

    for (std::int32_t const& iParticleNumber : std::views::iota(0, NEs<ParticleNumber>)) {
      if (static_cast<bool>(cgAnalysis.cfgFlagsStorageMiniTable.value.get(iParticleNumber))) {
        LOG(info) << "Enabling " << getName<ParticleNumber, NameKind::DisplayLower>(iParticleNumber) << " mini table storage.";
      }
    }
  }

  template <bool DoInit>
  void readCcdb()
  {
    if constexpr (DoInit) {
      static constexpr auto ReadPointRun{[](const TGraph& graph, const std::int32_t indexPoint) -> std::pair<std::int32_t, std::int32_t> {
        const double runNumber{graph.GetPointX(indexPoint)};
        const double indexRunGroup{graph.GetPointY(indexPoint)};
        if (constexpr double IndexMax{std::numeric_limits<std::int32_t>::max()}; runNumber <= 0. || runNumber > IndexMax || indexRunGroup < -IndexMax || indexRunGroup > IndexMax || std::trunc(runNumber) != runNumber || std::trunc(indexRunGroup) != indexRunGroup) {
          LOG(fatal) << "Invalid point " << indexPoint << " in " << graph.GetName() << ": run number " << runNumber << ", run group " << indexRunGroup;
        }

        return {static_cast<std::int32_t>(runNumber), static_cast<std::int32_t>(indexRunGroup)};
      }};

      holderCcdb.lCcdb = ccdb->get<TList>(cgCcdb.cfgPath.value);
      if (!holderCcdb.lCcdb || holderCcdb.lCcdb->IsA() != TList::Class()) {
        LOG(fatal) << "Invalid CCDB object!";
      }

      const TGraph* const gRunNumberGroupIndex{dynamic_cast<const TGraph*>(holderCcdb.lCcdb->FindObject("gRunNumberGroupIndex"))};
      if (!gRunNumberGroupIndex || gRunNumberGroupIndex->IsA() != TGraph::Class()) {
        LOG(fatal) << "Invalid gRunNumberGroupIndex!";
      }
      for (std::int32_t const& iRun : std::views::iota(0, gRunNumberGroupIndex->GetN())) {
        const auto [runNumber, indexRunGroup]{ReadPointRun(*gRunNumberGroupIndex, iRun)};
        if (!holderCcdb.runNumbersToIndicesRunAndGroup.emplace(runNumber, std::pair{iRun, indexRunGroup}).second) {
          LOG(fatal) << "Duplicate run number " << runNumber << " in " << gRunNumberGroupIndex->GetName() << "!";
        }
      }

      if (cgEvent.cfgFlagRejectionRunBadMc.value) {
        const TGraph* const gRunNumberGroupIndexMc{dynamic_cast<const TGraph*>(holderCcdb.lCcdb->FindObject("gRunNumberGroupIndex_mc"))};
        if (!gRunNumberGroupIndexMc || gRunNumberGroupIndexMc->IsA() != TGraph::Class()) {
          LOG(fatal) << "Invalid gRunNumberGroupIndex_mc!";
        }
        for (std::int32_t const& iRun : std::views::iota(0, gRunNumberGroupIndexMc->GetN())) {
          const auto [runNumber, indexRunGroup]{ReadPointRun(*gRunNumberGroupIndexMc, iRun)};
          if (std::cmp_less_equal(indexRunGroup, 0)) {
            if (const auto iter{holderCcdb.runNumbersToIndicesRunAndGroup.find(runNumber)}; iter != holderCcdb.runNumbersToIndicesRunAndGroup.end() && std::cmp_greater(iter->second.second, 0)) {
              iter->second.second = -iter->second.second;
            }
          }
        }
      }
    } else {
      const std::int32_t indexRunGroup{std::abs(holderEvent.indexRunGroup)};
      if (std::cmp_equal(holderCcdb.indexRunGroupCurrent, indexRunGroup)) {
        return;
      }

      holderCcdb.indexRunGroupCurrent = indexRunGroup;
      holderCcdb.calibrationsPtMeasureDca = {};
      holderCcdb.hsCentralityPtEtaShiftNSigmaPid = {};
      holderCcdb.hsVzCentralityPtEtaEfficiency = {};
      if (!cgTrack.cfgFlagRecalibrationDca.value && !isEnabled(cgTrack.cfgFlagsRecalibrationNSigmaPid) && !holderMember.doCalculationFluctuation) {
        return;
      }

      const std::string nameList{std::format("lRunGroup_{}", indexRunGroup)};
      const TList* const lRunGroup{dynamic_cast<const TList*>(holderCcdb.lCcdb->FindObject(nameList.c_str()))};
      if (!lRunGroup) {
        LOG(fatal) << "Invalid " << nameList << "!";
      }

      static constexpr auto ValidateCalibrationHistogram{[](const TH3& h, const std::string_view& name, const bool doAllowNaN) -> void {
        for (std::int32_t const& iBinX : std::views::iota(0, h.GetNbinsX())) {
          for (std::int32_t const& iBinY : std::views::iota(0, h.GetNbinsY())) {
            for (std::int32_t const& iBinZ : std::views::iota(0, h.GetNbinsZ())) {
              const double value{h.GetBinContent(iBinX + 1, iBinY + 1, iBinZ + 1)};
              if (doAllowNaN ? std::isinf(value) : !std::isfinite(value)) {
                LOG(fatal) << "Invalid bin (" << iBinX + 1 << ", " << iBinY + 1 << ", " << iBinZ + 1 << ") in " << name << ": " << value << "!";
              }
            }
          }
        }
      }};

      if (cgTrack.cfgFlagRecalibrationDca.value) {
        for (std::int32_t const& iDcaMeasure : std::views::iota(0, NEs<DcaMeasure>)) {
          for (std::int32_t const& iDcaAxis : std::views::iota(0, NEs<DcaAxis>)) {
            for (std::int32_t const& iChargeSpecies : std::views::iota(0, NEs<ChargeSpecies>)) {
              std::pair<const TFormula*, const TH3*>& calibration{holderCcdb.calibrationsPtMeasureDca[iDcaMeasure][iDcaAxis][iChargeSpecies]};
              const std::string nameFormula{std::format("fPt{}Dca{}{}{}_runGroup{}", getName<DcaMeasure>(iDcaMeasure), getName<DcaAxis>(iDcaAxis), getName<ChargeSpecies>(iChargeSpecies), doProcessMc.value ? "_mc" : "", indexRunGroup)};
              calibration.first = dynamic_cast<const TFormula*>(lRunGroup->FindObject(nameFormula.c_str()));
              if (!calibration.first || std::cmp_not_equal(calibration.first->GetNdim(), 1) || std::cmp_less_equal(calibration.first->GetNpar(), 0)) {
                LOG(fatal) << "Invalid " << nameFormula << "!";
              }
              LOG(info) << "Reading from CCDB: " << nameFormula << " \"" << calibration.first->GetExpFormula() << "\"";
              const std::string nameHistogram{std::format("hCentralityEtaParameterPt{}Dca{}{}{}_runGroup{}", getName<DcaMeasure>(iDcaMeasure), getName<DcaAxis>(iDcaAxis), getName<ChargeSpecies>(iChargeSpecies), doProcessMc.value ? "_mc" : "", indexRunGroup)};
              calibration.second = dynamic_cast<const TH3*>(lRunGroup->FindObject(nameHistogram.c_str()));
              if (!calibration.second) {
                LOG(fatal) << "Invalid " << nameHistogram << "!";
              }
              if (const std::int32_t nParameters{calibration.first->GetNpar()}; std::cmp_not_equal(calibration.second->GetNbinsZ(), nParameters) || std::ranges::any_of(std::views::iota(0, nParameters), [aZ = calibration.second->GetZaxis()](const std::int32_t indexBin) -> bool { return aZ->GetBinCenter(indexBin + 1) != indexBin; })) {
                LOG(fatal) << "Invalid parameter axis in " << nameHistogram << "!";
              }
              ValidateCalibrationHistogram(*calibration.second, nameHistogram, {});
              LOG(info) << "Reading from CCDB: " << nameHistogram;
            }
          }
        }
      }

      for (std::int32_t const& iParticleSpecies : std::views::iota(0, NEs<ParticleSpecies>)) {
        if (!static_cast<bool>(cgTrack.cfgFlagsRecalibrationNSigmaPid.value.get(iParticleSpecies))) {
          continue;
        }

        for (std::int32_t const& iDetector : std::views::iota(0, NEs<Detector>)) {
          for (std::int32_t const& iChargeSpecies : std::views::iota(0, NEs<ChargeSpecies>)) {
            const std::string name{std::format("hCentralityPtEtaShift{}NSigma{}{}{}_runGroup{}", getName<Detector>(iDetector), getName<ParticleSpecies>(iParticleSpecies), getName<ChargeSpecies>(iChargeSpecies), doProcessMc.value ? "_mc" : "", indexRunGroup)};
            const TH3*& h{holderCcdb.hsCentralityPtEtaShiftNSigmaPid[iDetector][iParticleSpecies][iChargeSpecies]};
            h = dynamic_cast<const TH3*>(lRunGroup->FindObject(name.c_str()));
            if (!h) {
              LOG(fatal) << "Invalid " << name << "!";
            }
            ValidateCalibrationHistogram(*h, name, true);
            LOG(info) << "Reading from CCDB: " << name;
          }
        }
      }

      for (std::int32_t const& iParticleSpecies : std::views::iota(0, NEs<ParticleSpecies>)) {
        if (!static_cast<bool>(cgAnalysis.cfgFlagsCalculationFluctuation.value.get(toI(ParticleNumber::Charge))) && (std::cmp_not_equal(iParticleSpecies, toI(ParticleSpecies::Kaon)) || !static_cast<bool>(cgAnalysis.cfgFlagsCalculationFluctuation.value.get(toI(ParticleNumber::Kaon)))) && (std::cmp_not_equal(iParticleSpecies, toI(ParticleSpecies::Proton)) || !static_cast<bool>(cgAnalysis.cfgFlagsCalculationFluctuation.value.get(toI(ParticleNumber::Proton))))) {
          continue;
        }

        for (std::int32_t const& iPidStrategy : std::views::iota(0, NEs<PidStrategy>)) {
          for (std::int32_t const& iChargeSpecies : std::views::iota(0, NEs<ChargeSpecies>)) {
            const std::string name{std::format("hVzCentralityPtEtaEfficiency{}{}{}_runGroup{}", getName<PidStrategy>(iPidStrategy), getName<ParticleSpecies>(iParticleSpecies), getName<ChargeSpecies>(iChargeSpecies), indexRunGroup)};
            const THnBase*& h{holderCcdb.hsVzCentralityPtEtaEfficiency[iPidStrategy][iParticleSpecies][iChargeSpecies]};
            h = dynamic_cast<const THnBase*>(lRunGroup->FindObject(name.c_str()));
            if (!h || std::cmp_not_equal(h->GetNdimensions(), HolderCcdb::NDimensionsEfficiency)) {
              LOG(fatal) << "Invalid " << name << "!";
            }
            for (std::int64_t const& iBin : std::views::iota(std::int64_t{}, static_cast<std::int64_t>(h->GetNbins()))) {
              const double efficiency{h->GetBinContent(iBin)};
              if (!std::isfinite(efficiency) || efficiency < 0.) {
                LOG(fatal) << "Invalid efficiency in bin " << iBin << " of " << name << ": " << efficiency << "!";
              }
            }
            LOG(info) << "Reading from CCDB: " << name;
          }
        }
      }
    }
  }

  template <ParticleNumber ParticleNumberValue = ParticleNumber::N>
  bool isParticleNumberSelected() const
  {
    if constexpr (ParticleNumberValue != ParticleNumber::N) {
      return static_cast<bool>(cgAnalysis.cfgFlagsCalculationFluctuation.value.get(toI(ParticleNumberValue))) || static_cast<bool>(cgAnalysis.cfgFlagsStorageTinyTable.value.get(toI(ParticleNumberValue)));
    } else { // ParticleNumberValue == ParticleNumber::N
      return holderMember.doCalculationFluctuation || holderMember.doStorageTinyTable;
    }
  }

  double getMeasureDca(const std::pair<const TFormula*, const TH3*>& calibration) const
  {
    static thread_local std::vector<double> parametersPtMeasureDcaScratch{};

    const TFormula* const fPtMeasureDca{calibration.first};
    const TH3* const hCentralityEtaParameterPtMeasureDca{calibration.second};
    const std::int32_t nParameters{fPtMeasureDca->GetNpar()};
    if (std::cmp_less(parametersPtMeasureDcaScratch.size(), nParameters)) {
      parametersPtMeasureDcaScratch.resize(nParameters);
    }
    const std::int32_t indexBinCentrality{std::clamp(hCentralityEtaParameterPtMeasureDca->GetXaxis()->FindFixBin(holderEvent.centralityCalibration), 1, hCentralityEtaParameterPtMeasureDca->GetNbinsX())};
    const std::int32_t indexBinEta{std::clamp(hCentralityEtaParameterPtMeasureDca->GetYaxis()->FindFixBin(holderTrack.eta), 1, hCentralityEtaParameterPtMeasureDca->GetNbinsY())};
    for (std::int32_t const& iParameter : std::views::iota(0, nParameters)) {
      parametersPtMeasureDcaScratch[iParameter] = hCentralityEtaParameterPtMeasureDca->GetBinContent(indexBinCentrality, indexBinEta, iParameter + 1);
    }
    return fPtMeasureDca->EvalPar(&holderTrack.pt, parametersPtMeasureDcaScratch.data());
  }

  template <DcaAxis DcaAxisValue>
    requires IsValidEnumValue<DcaAxisValue>
  double getNSigmaDca() const
  {
    const double dca{holderTrack.dcas[toI(DcaAxisValue)]};
    if (!isValidNSigma(dca)) {
      return NSigmaInvalid;
    }
    if (!cgTrack.cfgFlagRecalibrationDca.value) {
      return dca;
    }

    const std::int32_t indexChargeSpecies{std::cmp_greater(holderTrack.sign, 0) ? toI(ChargeSpecies::Plus) : toI(ChargeSpecies::Minus)};
    const double sigma{getMeasureDca(holderCcdb.calibrationsPtMeasureDca[toI(DcaMeasure::Sigma)][toI(DcaAxisValue)][indexChargeSpecies])};
    return std::isfinite(sigma) && sigma > 0. ? HolderTrack::truncateNSigma((dca - getMeasureDca(holderCcdb.calibrationsPtMeasureDca[toI(DcaMeasure::Mean)][toI(DcaAxisValue)][indexChargeSpecies])) / sigma) : NSigmaInvalid;
  }

  template <bool DoRecalibrate, Detector DetectorValue, ParticleSpecies ParticleSpeciesValue>
    requires IsValidEnumValue<ParticleSpeciesValue, DetectorValue>
  double getShiftNSigmaPid() const
  {
    if constexpr (DoRecalibrate) {
      if (cgTrack.cfgFlagsRecalibrationNSigmaPid.value.get(toI(ParticleSpeciesValue))) {
        return interpolate(holderCcdb.hsCentralityPtEtaShiftNSigmaPid[toI(DetectorValue)][toI(ParticleSpeciesValue)][std::cmp_greater(holderTrack.sign, 0) ? toI(ChargeSpecies::Plus) : toI(ChargeSpecies::Minus)], holderEvent.centralityCalibration, holderTrack.pt, holderTrack.eta);
      }
    }
    return {};
  }

  template <PidStrategy PidStrategyValue, ParticleSpecies ParticleSpeciesValue, ChargeSpecies ChargeSpeciesValue>
    requires IsValidEnumValue<PidStrategyValue, ParticleSpeciesValue, ChargeSpeciesValue>
  double getEfficiency(const bool doUseMcParticleMomentum) const
  {
    const THnBase* const hVzCentralityPtEtaEfficiency{holderCcdb.hsVzCentralityPtEtaEfficiency[toI(PidStrategyValue)][toI(ParticleSpeciesValue)][toI(ChargeSpeciesValue)]};
    return hVzCentralityPtEtaEfficiency ? hVzCentralityPtEtaEfficiency->GetBinContent(hVzCentralityPtEtaEfficiency->GetBin(std::array<double, HolderCcdb::NDimensionsEfficiency>{doProcessMc.value && cgEvent.cfgFlagMcCollisionVz.value ? holderMcEvent.vz : holderEvent.vz, holderEvent.centrality, doUseMcParticleMomentum ? holderMcParticle.pt : holderTrack.pt, doUseMcParticleMomentum ? holderMcParticle.eta : holderTrack.eta}.data())) : std::numeric_limits<double>::quiet_NaN();
  }

  template <typename T>
  bool isGoodTrack(const T& track) const
  {
    if (cgTrack.cfgFlagPvContributor.value && !track.isPVContributor()) {
      return {};
    }
    if (!std::cmp_greater(track.itsNCls(), cgTrack.cfgCutsMinItsNCls.value.get(toI(Selection::Default)))) {
      return {};
    }
    if (const double chi2NClsIts{track.itsChi2NCl()}; !std::isfinite(chi2NClsIts) || !(chi2NClsIts < cgTrack.cfgCutsMaxItsChi2NCls.value.get(toI(Selection::Default)))) {
      return {};
    }
    if (!std::cmp_greater(track.tpcNClsFound(), cgTrack.cfgCutMinTpcNCls.value)) {
      return {};
    }
    if (!(cgTrack.cfgCutMinTpcChi2NCls.value < track.tpcChi2NCl()) || !(track.tpcChi2NCl() < cgTrack.cfgCutsMaxTpcChi2NCls.value.get(toI(Selection::Default)))) {
      return {};
    }
    if (!(track.tpcFractionSharedCls() < cgTrack.cfgCutsMaxTpcNClsSharedRatio.value.get(toI(Selection::Default)))) {
      return {};
    }
    if (cgTrack.cfgCutMinTpcNClsRatio.value >= 0.) {
      const double ratio{track.tpcFoundOverFindableCls()};
      if (!std::isfinite(ratio) || !(ratio > cgTrack.cfgCutMinTpcNClsRatio.value)) {
        return {};
      }
    }
    if (!std::cmp_greater(track.tpcNClsCrossedRows(), cgTrack.cfgCutsMinTpcNCrossedRows.value.get(toI(Selection::Default)))) {
      return {};
    }
    if (cgTrack.cfgCutMinTpcNCrossedRowsRatio.value >= 0.) {
      const double ratio{track.tpcCrossedRowsOverFindableCls()};
      if (!std::isfinite(ratio) || !(ratio > cgTrack.cfgCutMinTpcNCrossedRowsRatio.value)) {
        return {};
      }
    }
    return true;
  }

  bool isGoodDca() const
  {
    const auto isGoodDcaByAxis{
      [this]<DcaAxis DcaAxisValue>
        requires IsValidEnumValue<DcaAxisValue>
      () -> bool {
        const double nSigmaDca{getNSigmaDca<DcaAxisValue>()};
        return isValidNSigma(nSigmaDca) && std::abs(nSigmaDca) < cgTrack.cfgCutsMaxAbsNSigmaDca.value.get(toI(DcaAxisValue), toI(Selection::Default));
      }};
    return isGoodDcaByAxis.template operator()<DcaAxis::Xy>() && isGoodDcaByAxis.template operator()<DcaAxis::Z>();
  }

  template <ParticleSpeciesAll ParticleSpeciesAllValue>
    requires IsValidEnumValue<ParticleSpeciesAllValue>
  bool isGoodMomentum(const bool doUseMcParticleMomentum) const
  {
    if constexpr (const double pt{doUseMcParticleMomentum ? holderMcParticle.pt : holderTrack.pt}; ParticleSpeciesAllValue == ParticleSpeciesAll::All) {
      if (!(holderMember.rangePtAll[toI(RangeEdge::Min)] < pt) || !(pt < holderMember.rangePtAll[toI(RangeEdge::Max)])) {
        return {};
      }
    } else {
      const std::int32_t indexParticleSpecies{toI(getValue<ParticleSpecies>(ParticleSpeciesAllValue))};
      if (!(cgTrack.cfgCutsRangePt.value.get(indexParticleSpecies, toI(RangeEdge::Min)) < pt) || !(pt < cgTrack.cfgCutsRangePt.value.get(indexParticleSpecies, toI(RangeEdge::Max)))) {
        return {};
      }
    }
    return std::abs(doUseMcParticleMomentum ? holderMcParticle.eta : holderTrack.eta) < cgTrack.cfgCutMaxAbsEta.value;
  }

  template <ParticleSpeciesAll ParticleSpeciesAllValue, ChargeSpecies ChargeSpeciesValue>
    requires IsValidEnumValue<ParticleSpeciesAllValue, ChargeSpeciesValue>
  constexpr bool isPid() const noexcept
  {
    if constexpr (ParticleSpeciesAllValue == ParticleSpeciesAll::All) {
      return ChargeSpeciesValue == ChargeSpecies::Plus ? std::cmp_greater(holderMcParticle.charge, 0) : std::cmp_less(holderMcParticle.charge, 0);
    } else {
      return std::cmp_equal(holderMcParticle.pdgCode, getPdgCode(getValue<ParticleSpecies>(ParticleSpeciesAllValue), ChargeSpeciesValue));
    }
  }

  template <PidStrategyAll PidStrategyAllValue, ParticleSpeciesAll ParticleSpeciesAllValue, Selection SelectionValue = Selection::Default>
    requires IsValidEnumValue<ParticleSpeciesAllValue, PidStrategyAllValue, SelectionValue>
  bool isPid(const bool doRejectOthers) const
  {
    if constexpr (ParticleSpeciesAllValue == ParticleSpeciesAll::All) {
      if constexpr (PidStrategyAllValue == PidStrategyAll::Tpc) {
        if (!holderTrack.flagsPid[toI(Detector::Tpc)]) {
          return {};
        }
      } else if constexpr (PidStrategyAllValue == PidStrategyAll::Tof) {
        if (!holderTrack.flagsPid[toI(Detector::Tof)]) {
          return {};
        }
      } else {
        if (!holderTrack.flagsPid[toI(Detector::Tpc)] || !holderTrack.flagsPid[toI(Detector::Tof)]) {
          return {};
        }
      }
    } else {
      constexpr std::int32_t IndexParticleSpecies{toI(getValue<ParticleSpecies>(ParticleSpeciesAllValue))};
      if constexpr (PidStrategyAllValue == PidStrategyAll::TpcTofSeparated) {
        if (!(std::abs(holderTrack.nsSigmaPid[toI(Detector::Tpc)][IndexParticleSpecies]) < cgTrack.cfgCutsMaxAbsNSigmaPid.value.get(IndexParticleSpecies, toI(SelectionValue)))) {
          return {};
        }
        if (!(std::abs(holderTrack.nsSigmaPid[toI(Detector::Tof)][IndexParticleSpecies]) < cgTrack.cfgCutsMaxAbsNSigmaPid.value.get(IndexParticleSpecies, toI(SelectionValue)))) {
          return {};
        }
        if (doRejectOthers && !(std::abs(holderTrack.nsSigmaPid[toI(Detector::Tof)][IndexParticleSpecies]) < std::min(std::abs(holderTrack.nsSigmaPid[toI(Detector::Tof)][(IndexParticleSpecies + 1) % NEs<ParticleSpecies>]), std::abs(holderTrack.nsSigmaPid[toI(Detector::Tof)][(IndexParticleSpecies + 2) % NEs<ParticleSpecies>])))) {
          return {};
        }
      } else if constexpr (PidStrategyAllValue == PidStrategyAll::TpcTofCombined) {
        const double absNSigmaPidCombined{std::abs(holderTrack.getNSigmaPidCombined(IndexParticleSpecies))};
        if (!(absNSigmaPidCombined < cgTrack.cfgCutsMaxAbsNSigmaPid.value.get(IndexParticleSpecies, toI(SelectionValue)))) {
          return {};
        }
        if (doRejectOthers && !(absNSigmaPidCombined < std::min(std::abs(holderTrack.getNSigmaPidCombined((IndexParticleSpecies + 1) % NEs<ParticleSpecies>)), std::abs(holderTrack.getNSigmaPidCombined((IndexParticleSpecies + 2) % NEs<ParticleSpecies>))))) {
          return {};
        }
      } else {
        constexpr std::int32_t IndexDetector{toI(getValue<Detector>(PidStrategyAllValue))};
        if (!(std::abs(holderTrack.nsSigmaPid[IndexDetector][IndexParticleSpecies]) < cgTrack.cfgCutsMaxAbsNSigmaPid.value.get(IndexParticleSpecies, toI(SelectionValue)))) {
          return {};
        }
        if (doRejectOthers && !(std::abs(holderTrack.nsSigmaPid[IndexDetector][IndexParticleSpecies]) < std::min(std::abs(holderTrack.nsSigmaPid[IndexDetector][(IndexParticleSpecies + 1) % NEs<ParticleSpecies>]), std::abs(holderTrack.nsSigmaPid[IndexDetector][(IndexParticleSpecies + 2) % NEs<ParticleSpecies>])))) {
          return {};
        }
      }
    }
    return true;
  }

  template <ChargeSpecies ChargeSpeciesValue, typename T>
    requires IsValidEnumValue<ChargeSpeciesValue>
  void fillQaRunByTrackByChargeSpecies(const T& track)
  {
    const auto fill{[this](const auto& name, const auto input) -> void {
      hrQaRun.fill(HIST("pRunIndex") + name + HIST("_") + HIST(getName<NameKind::Lower>(ChargeSpeciesValue)), holderEvent.indexRun, input);
    }};
    const auto fillFinite{[&fill](const auto& name, const double input) -> void {
      if (std::isfinite(input)) {
        fill(name, input);
      }
    }};
    const auto fillNSigmaPidByDetectorParticleSpecies{
      [this, &fill]<Detector DetectorValue, ParticleSpecies ParticleSpeciesValue>
        requires IsValidEnumValue<DetectorValue, ParticleSpeciesValue>
      () -> void {
        const double nSigmaPid{holderTrack.nsSigmaPid[toI(DetectorValue)][toI(ParticleSpeciesValue)]};
        if (isValidNSigma(nSigmaPid)) {
          fill(HIST(getName(DetectorValue)) + HIST("NSigma") + HIST(getName(ParticleSpeciesValue)), nSigmaPid);
        }
      }};

    fill(HIST("ItsNCls"), track.itsNCls());
    fillFinite(HIST("ItsChi2NCls"), track.itsChi2NCl());
    fill(HIST("TpcNCls"), track.tpcNClsFound());
    fillFinite(HIST("TpcChi2NCls"), track.tpcChi2NCl());
    fillFinite(HIST("TpcNClsSharedRatio"), track.tpcFractionSharedCls());
    fillFinite(HIST("TpcNClsRatio"), track.tpcFoundOverFindableCls());
    fill(HIST("TpcNCrossedRows"), track.tpcNClsCrossedRows());
    fillFinite(HIST("TpcNCrossedRowsRatio"), track.tpcCrossedRowsOverFindableCls());
    fill(HIST("Pt"), holderTrack.pt);
    fill(HIST("Eta"), holderTrack.eta);
    fillFinite(HIST("Phi"), holderTrack.phi);
    if (holderTrack.flagsPid[toI(Detector::Tpc)]) {
      fill(HIST(getName(Detector::Tpc)) + HIST("DeDx"), track.tpcSignal());
      fillNSigmaPidByDetectorParticleSpecies.template operator()<Detector::Tpc, ParticleSpecies::Pion>();
      fillNSigmaPidByDetectorParticleSpecies.template operator()<Detector::Tpc, ParticleSpecies::Kaon>();
      fillNSigmaPidByDetectorParticleSpecies.template operator()<Detector::Tpc, ParticleSpecies::Proton>();
    }
    if (holderTrack.flagsPid[toI(Detector::Tof)]) {
      fill(HIST(getName(Detector::Tof)) + HIST("InverseBeta"), 1. / track.beta());
      fillNSigmaPidByDetectorParticleSpecies.template operator()<Detector::Tof, ParticleSpecies::Pion>();
      fillNSigmaPidByDetectorParticleSpecies.template operator()<Detector::Tof, ParticleSpecies::Kaon>();
      fillNSigmaPidByDetectorParticleSpecies.template operator()<Detector::Tof, ParticleSpecies::Proton>();
    }
  }

  template <ChargeSpecies ChargeSpeciesValue>
    requires IsValidEnumValue<ChargeSpeciesValue>
  void fillQaRunByEventByChargeSpecies()
  {
    const auto fill{[this](const auto& name, const auto input) -> void {
      if constexpr (std::is_floating_point_v<decltype(input)>) {
        if (!std::isfinite(input)) {
          return;
        }
      }

      hrQaRun.fill(HIST("pRunIndex") + name + HIST("_") + HIST(getName<NameKind::Lower>(ChargeSpeciesValue)), holderEvent.indexRun, input);
    }};

    fill(HIST("NGlobalTracks"), holderEvent.nsGlobalTracks[toI(ChargeSpeciesValue)]);
    fill(HIST("NPvContributors"), holderEvent.nsPvContributors[toI(ChargeSpeciesValue)]);
    if (std::cmp_greater(holderEvent.nsGlobalTracks[toI(ChargeSpeciesValue)], 0)) {
      fill(HIST(getName(DcaMeasure::Mean)) + HIST("Dca") + HIST(getName(DcaAxis::Xy)), holderEvent.measuresDca[toI(DcaMeasure::Mean)][toI(DcaAxis::Xy)][toI(ChargeSpeciesValue)]);
      fill(HIST(getName(DcaMeasure::Sigma)) + HIST("Dca") + HIST(getName(DcaAxis::Xy)), holderEvent.measuresDca[toI(DcaMeasure::Sigma)][toI(DcaAxis::Xy)][toI(ChargeSpeciesValue)]);
      fill(HIST(getName(DcaMeasure::Mean)) + HIST("Dca") + HIST(getName(DcaAxis::Z)), holderEvent.measuresDca[toI(DcaMeasure::Mean)][toI(DcaAxis::Z)][toI(ChargeSpeciesValue)]);
      fill(HIST(getName(DcaMeasure::Sigma)) + HIST("Dca") + HIST(getName(DcaAxis::Z)), holderEvent.measuresDca[toI(DcaMeasure::Sigma)][toI(DcaAxis::Z)][toI(ChargeSpeciesValue)]);
    }
    fill(HIST("NTofBeta"), holderEvent.nsTofBeta[toI(ChargeSpeciesValue)]);
  }

  template <ChargeSpecies ChargeSpeciesValue, typename T>
    requires IsValidEnumValue<ChargeSpeciesValue>
  void fillQaTrackByChargeSpecies(const T& track)
  {
    const auto fill{[this](const auto& name, const auto... positionAndWeight) -> void {
      hrQaTrack.fill(HIST("h") + name + HIST("_") + HIST(getName<NameKind::Lower>(ChargeSpeciesValue)), positionAndWeight...);
    }};

    if (const double chi2NClsIts{track.itsChi2NCl()}; std::isfinite(chi2NClsIts)) {
      fill(HIST("ItsNClsChi2NCls"), track.itsNCls(), chi2NClsIts);
    }
    if (const double chi2NClsTpc{track.tpcChi2NCl()}; std::isfinite(chi2NClsTpc)) {
      fill(HIST("TpcNClsChi2NCls"), track.tpcNClsFound(), chi2NClsTpc);
    }
    fill(HIST("TpcNClsNClsShared"), track.tpcNClsFound(), track.tpcNClsShared());
    fill(HIST("TpcNClsNClsFindableNCrossedRows"), track.tpcNClsFound(), track.tpcNClsFindable(), track.tpcNClsCrossedRows());
  }

  template <ChargeSpecies ChargeSpeciesValue>
    requires IsValidEnumValue<ChargeSpeciesValue>
  void fillQaDcaByChargeSpecies()
  {
    const auto fillByDcaAxis{
      [this]<DcaAxis DcaAxisValue>
        requires IsValidEnumValue<DcaAxisValue>
      () -> void {
        const double dca{holderTrack.dcas[toI(DcaAxisValue)]};
        if (!isValidNSigma(dca)) {
          return;
        }

        hrQaDca.fill(HIST("hCentralityPtEtaDca") + HIST(getName(DcaAxisValue)) + HIST("_") + HIST(getName<NameKind::Lower>(ChargeSpeciesValue)), holderEvent.centralityCalibration, holderTrack.pt, holderTrack.eta, dca);
        hrQaDca.fill(HIST("pCentralityPtEtaDca") + HIST(getName(DcaAxisValue)) + HIST("_") + HIST(getName<NameKind::Lower>(ChargeSpeciesValue)), holderEvent.centralityCalibration, holderTrack.pt, holderTrack.eta, dca);
      }};

    fillByDcaAxis.template operator()<DcaAxis::Xy>();
    fillByDcaAxis.template operator()<DcaAxis::Z>();
  }

  template <DataMode DataModeValue, ParticleSpeciesAll ParticleSpeciesAllValue>
    requires IsValidEnumValue<DataModeValue, ParticleSpeciesAllValue> && (DataModeValue == DataMode::McMcParticle || DataModeValue == DataMode::RawTrack)
  void fillQaAcceptanceByParticleSpeciesAll(const std::span<const bool, NEs<PidStrategy>>& flagsPidStrategy = std::array<bool, NEs<PidStrategy>>{true, true})
  {
    if (!cgAnalysis.cfgFlagsQaAcceptance.value.get(toI(ParticleSpeciesAllValue))) {
      return;
    }

    const auto fillByChargeSpecies{
      [this, &flagsPidStrategy]<ChargeSpecies ChargeSpeciesValue>
        requires IsValidEnumValue<ChargeSpeciesValue>
      () -> void {
        const auto fillByPidStrategy{
          [this, &flagsPidStrategy]<PidStrategy PidStrategyValue>
            requires IsValidEnumValue<PidStrategyValue>
          () -> void {
            if (!flagsPidStrategy[toI(PidStrategyValue)]) {
              return;
            }

            if constexpr (DataModeValue == DataMode::McMcParticle) {
              if (!isPid<ParticleSpeciesAllValue, ChargeSpeciesValue>()) {
                return;
              }

              hrQaAcceptance.fill(HIST("hEtaMcPtMc_") + HIST(getName<NameKind::Lower>(PidStrategyValue)) + HIST("Edge") + HIST(getName(ParticleSpeciesAllValue)) + HIST(getName(ChargeSpeciesValue)), holderMcParticle.eta, holderMcParticle.pt);
              if constexpr (ParticleSpeciesAllValue != ParticleSpeciesAll::All) {
                if (const double rapidity{RecoDecayPtEtaPhi::y(holderMcParticle.pt, holderMcParticle.eta, getMass(getValue<ParticleSpecies>(ParticleSpeciesAllValue)))}; std::isfinite(rapidity)) {
                  hrQaAcceptance.fill(HIST("hRapidityMcPtMc_") + HIST(getName<NameKind::Lower>(PidStrategyValue)) + HIST("Edge") + HIST(getName(ParticleSpeciesAllValue)) + HIST(getName(ChargeSpeciesValue)), rapidity, holderMcParticle.pt);
                }
              }
            } else { // DataModeValue == DataMode::RawTrack
              if (!isPid<getValue<PidStrategyAll>(PidStrategyValue), ParticleSpeciesAllValue>({})) {
                return;
              }

              hrQaAcceptance.fill(HIST("hEtaPt_") + HIST(getName<NameKind::Lower>(PidStrategyValue)) + HIST("Edge") + HIST(getName(ParticleSpeciesAllValue)) + HIST(getName(ChargeSpeciesValue)), holderTrack.eta, holderTrack.pt);
              if constexpr (ParticleSpeciesAllValue != ParticleSpeciesAll::All) {
                if (const double rapidity{RecoDecayPtEtaPhi::y(holderTrack.pt, holderTrack.eta, getMass(getValue<ParticleSpecies>(ParticleSpeciesAllValue)))}; std::isfinite(rapidity)) {
                  hrQaAcceptance.fill(HIST("hRapidityPt_") + HIST(getName<NameKind::Lower>(PidStrategyValue)) + HIST("Edge") + HIST(getName(ParticleSpeciesAllValue)) + HIST(getName(ChargeSpeciesValue)), rapidity, holderTrack.pt);
                }
              }
            }
          }};

        fillByPidStrategy.template operator()<PidStrategy::Tpc>();
        fillByPidStrategy.template operator()<PidStrategy::TpcTof>();
      }};

    if (std::cmp_greater(DataModeValue == DataMode::McMcParticle ? holderMcParticle.charge : holderTrack.sign, 0)) {
      fillByChargeSpecies.template operator()<ChargeSpecies::Plus>();
    } else {
      fillByChargeSpecies.template operator()<ChargeSpecies::Minus>();
    }
  }

  template <DataMode DataModeValue, ParticleSpeciesAll ParticleSpeciesAllValue>
    requires IsValidEnumValue<DataModeValue, ParticleSpeciesAllValue> && (DataModeValue != DataMode::McMcParticle)
  void fillQaPhiByParticleSpeciesAll()
  {
    if (!cgAnalysis.cfgFlagsQaPhi.value.get(toI(ParticleSpeciesAllValue))) {
      return;
    }

    const auto fillByChargeSpecies{
      [this]<ChargeSpecies ChargeSpeciesValue>
        requires IsValidEnumValue<ChargeSpeciesValue>
      () -> void {
        const auto fillByPidStrategy{
          [this]<PidStrategy PidStrategyValue>
            requires IsValidEnumValue<PidStrategyValue>
          () -> void {
            if constexpr (DataModeValue == DataMode::McTrack) {
              if (isPid<ParticleSpeciesAllValue, ChargeSpeciesValue>() && isPid<getValue<PidStrategyAll>(PidStrategyValue), ParticleSpeciesAllValue>({})) {
                hrQaPhi.fill(HIST("hCentralityPtEtaPhi_mc") + HIST(getName(PidStrategyValue)) + HIST(getName(ParticleSpeciesAllValue)) + HIST(getName(ChargeSpeciesValue)), holderEvent.centralityCalibration, holderTrack.pt, holderTrack.eta, holderTrack.phi);
              }
            } else { // DataModeValue == DataMode::RawTrack
              if (isPid<getValue<PidStrategyAll>(PidStrategyValue), ParticleSpeciesAllValue>({})) {
                hrQaPhi.fill(HIST("hCentralityPtEtaPhi_") + HIST(getName<NameKind::Lower>(PidStrategyValue)) + HIST(getName(ParticleSpeciesAllValue)) + HIST(getName(ChargeSpeciesValue)), holderEvent.centralityCalibration, holderTrack.pt, holderTrack.eta, holderTrack.phi);
              }
            }
          }};

        fillByPidStrategy.template operator()<PidStrategy::Tpc>();
        fillByPidStrategy.template operator()<PidStrategy::TpcTof>();
      }};

    if (std::cmp_greater(holderTrack.sign, 0)) {
      fillByChargeSpecies.template operator()<ChargeSpecies::Plus>();
    } else {
      fillByChargeSpecies.template operator()<ChargeSpecies::Minus>();
    }
  }

  template <DataMode DataModeValue, ParticleSpeciesAll ParticleSpeciesAllValue, typename T>
    requires IsValidEnumValue<DataModeValue, ParticleSpeciesAllValue> && (DataModeValue != DataMode::McMcParticle)
  void fillQaPidByParticleSpeciesAll(const T& track)
  {
    if (!cgAnalysis.cfgFlagsQaPid.value.get(toI(ParticleSpeciesAllValue))) {
      return;
    }

    if constexpr (ParticleSpeciesAllValue == ParticleSpeciesAll::All) {
      if (!isPid<getValue<PidStrategyAll>(PidStrategy::Tpc), ParticleSpeciesAll::All>({})) {
        return;
      }

      const double pOverQ{static_cast<double>(track.p()) / holderTrack.sign};
      if (!std::isfinite(pOverQ)) {
        return;
      }

      hrQaPid.fill(HIST("hCentralityPOverQEtaTpcLnDeDx"), holderEvent.centralityCalibration, pOverQ, holderTrack.eta, std::log(track.tpcSignal()));
      if (isPid<getValue<PidStrategyAll>(PidStrategy::TpcTof), ParticleSpeciesAll::All>({})) {
        hrQaPid.fill(HIST("hCentralityPOverQEtaTofInverseBeta"), holderEvent.centralityCalibration, pOverQ, holderTrack.eta, 1. / track.beta());
      }
    } else {
      constexpr std::int32_t IndexParticleSpecies{toI(getValue<ParticleSpecies>(ParticleSpeciesAllValue))};
      const auto fillByChargeSpecies{
        [this]<ChargeSpecies ChargeSpeciesValue>
          requires IsValidEnumValue<ChargeSpeciesValue>
        () -> void {
          if constexpr (DataModeValue == DataMode::McTrack) {
            if (isPid<ParticleSpeciesAllValue, ChargeSpeciesValue>()) {
              hrQaPid.fill(HIST("hCentralityPtEta") + HIST(getName(Detector::Tpc)) + HIST("NSigma") + HIST(getName(ParticleSpeciesAllValue)) + HIST("_mc") + HIST(getName(ParticleSpeciesAllValue)) + HIST(getName(ChargeSpeciesValue)), holderEvent.centralityCalibration, holderTrack.pt, holderTrack.eta, holderTrack.nsSigmaPid[toI(Detector::Tpc)][IndexParticleSpecies]);
              hrQaPid.fill(HIST("hCentralityPtEta") + HIST(getName(Detector::Tof)) + HIST("NSigma") + HIST(getName(ParticleSpeciesAllValue)) + HIST("_mc") + HIST(getName(ParticleSpeciesAllValue)) + HIST(getName(ChargeSpeciesValue)), holderEvent.centralityCalibration, holderTrack.pt, holderTrack.eta, holderTrack.nsSigmaPid[toI(Detector::Tof)][IndexParticleSpecies]);
            }
          } else { // DataModeValue == DataMode::RawTrack
            hrQaPid.fill(HIST("hCentralityPtEta") + HIST(getName(Detector::Tpc)) + HIST("NSigma") + HIST(getName(ParticleSpeciesAllValue)) + HIST("_") + HIST(getName<NameKind::Lower>(ChargeSpeciesValue)), holderEvent.centralityCalibration, holderTrack.pt, holderTrack.eta, holderTrack.nsSigmaPid[toI(Detector::Tpc)][IndexParticleSpecies]);
            if (isPid<PidStrategyAll::Tof, ParticleSpeciesAllValue>({})) {
              hrQaPid.fill(HIST("hCentralityPtEta") + HIST(getName(Detector::Tpc)) + HIST("NSigma") + HIST(getName(ParticleSpeciesAllValue)) + HIST("_") + HIST(getName<NameKind::Lower>(Detector::Tof)) + HIST(getName(ParticleSpeciesAllValue)) + HIST(getName(ChargeSpeciesValue)), holderEvent.centralityCalibration, holderTrack.pt, holderTrack.eta, holderTrack.nsSigmaPid[toI(Detector::Tpc)][IndexParticleSpecies]);
            }
            if (isPid<PidStrategyAll::Tpc, ParticleSpeciesAllValue>({})) {
              hrQaPid.fill(HIST("hCentralityPtEta") + HIST(getName(Detector::Tof)) + HIST("NSigma") + HIST(getName(ParticleSpeciesAllValue)) + HIST("_") + HIST(getName<NameKind::Lower>(Detector::Tpc)) + HIST(getName(ParticleSpeciesAllValue)) + HIST(getName(ChargeSpeciesValue)), holderEvent.centralityCalibration, holderTrack.pt, holderTrack.eta, holderTrack.nsSigmaPid[toI(Detector::Tof)][IndexParticleSpecies]);
            }
            hrQaPid.fill(HIST("hCentralityPtEta") + HIST(getName(PidStrategy::TpcTof)) + HIST("NSigma") + HIST(getName(ParticleSpeciesAllValue)) + HIST("_") + HIST(getName<NameKind::Lower>(ChargeSpeciesValue)), holderEvent.centralityCalibration, holderTrack.pt, holderTrack.eta, holderTrack.getNSigmaPidCombined(IndexParticleSpecies));
          }
        }};

      if (std::cmp_greater(holderTrack.sign, 0)) {
        fillByChargeSpecies.template operator()<ChargeSpecies::Plus>();
      } else {
        fillByChargeSpecies.template operator()<ChargeSpecies::Minus>();
      }
    }
  }

  template <DataMode DataModeValue, ParticleSpecies ParticleSpeciesValue>
    requires IsValidEnumValue<DataModeValue, ParticleSpeciesValue>
  void fillCalculationYieldByParticleSpecies()
  {
    if (!cgAnalysis.cfgFlagsCalculationYield.value.get(toI(ParticleSpeciesValue))) {
      return;
    }

    const std::int32_t chargeSign{[](const std::int32_t chargeMcParticle, const std::int32_t signTrack) constexpr noexcept -> std::int32_t {
      if constexpr (DataModeValue == DataMode::McMcParticle) {
        return chargeMcParticle;
      } else {
        return signTrack;
      }
    }(holderMcParticle.charge, holderTrack.sign)};

    const auto fillByChargeSpecies{
      [this]<ChargeSpecies ChargeSpeciesValue>
        requires IsValidEnumValue<ChargeSpeciesValue>
      () -> void {
        if constexpr (DataModeValue == DataMode::McMcParticle) {
          if (isPid<getValue<ParticleSpeciesAll>(ParticleSpeciesValue), ChargeSpeciesValue>()) {
            hrCalculationYield.fill(HIST("hVzCentralityPtMcEtaMc_mc") + HIST(getName(ParticleSpeciesValue)) + HIST(getName(ChargeSpeciesValue)), cgEvent.cfgFlagMcCollisionVz.value ? holderMcEvent.vz : holderEvent.vz, holderEvent.centrality, holderMcParticle.pt, holderMcParticle.eta);
          }
        } else {
          const auto fillByPidStrategy{
            [this]<PidStrategy PidStrategyValue>
              requires IsValidEnumValue<PidStrategyValue>
            () -> void {
              if constexpr (DataModeValue == DataMode::McTrack) {
                if (isPid<getValue<ParticleSpeciesAll>(ParticleSpeciesValue), ChargeSpeciesValue>() && isPid<getValue<PidStrategyAll>(PidStrategyValue), getValue<ParticleSpeciesAll>(ParticleSpeciesValue)>(cgTrack.cfgFlagRejectionOthers.value)) {
                  if (cgTrack.cfgFlagMcParticleMomentum.value) {
                    hrCalculationYield.fill(HIST("hVzCentralityPtMcEtaMc_mc") + HIST(getName(PidStrategyValue)) + HIST(getName(ParticleSpeciesValue)) + HIST(getName(ChargeSpeciesValue)), cgEvent.cfgFlagMcCollisionVz.value ? holderMcEvent.vz : holderEvent.vz, holderEvent.centrality, holderMcParticle.pt, holderMcParticle.eta);
                  } else {
                    hrCalculationYield.fill(HIST("hVzCentralityPtEta_mc") + HIST(getName(PidStrategyValue)) + HIST(getName(ParticleSpeciesValue)) + HIST(getName(ChargeSpeciesValue)), cgEvent.cfgFlagMcCollisionVz.value ? holderMcEvent.vz : holderEvent.vz, holderEvent.centrality, holderTrack.pt, holderTrack.eta);
                  }
                }
              } else { // DataModeValue == DataMode::RawTrack
                if (isPid<getValue<PidStrategyAll>(PidStrategyValue), getValue<ParticleSpeciesAll>(ParticleSpeciesValue)>(cgTrack.cfgFlagRejectionOthers.value)) {
                  hrCalculationYield.fill(HIST("hVzCentralityPtEta_") + HIST(getName<NameKind::Lower>(PidStrategyValue)) + HIST(getName(ParticleSpeciesValue)) + HIST(getName(ChargeSpeciesValue)), holderEvent.vz, holderEvent.centrality, holderTrack.pt, holderTrack.eta);
                }
              }
            }};

          fillByPidStrategy.template operator()<PidStrategy::Tpc>();
          fillByPidStrategy.template operator()<PidStrategy::TpcTof>();
        }
      }};

    if (std::cmp_greater(chargeSign, 0)) {
      fillByChargeSpecies.template operator()<ChargeSpecies::Plus>();
    } else {
      fillByChargeSpecies.template operator()<ChargeSpecies::Minus>();
    }
  }

  template <ParticleSpecies ParticleSpeciesValue>
    requires IsValidEnumValue<ParticleSpeciesValue>
  void fillCalculationPurityByParticleSpecies()
  {
    if (!cgAnalysis.cfgFlagsCalculationPurity.value.get(toI(ParticleSpeciesValue))) {
      return;
    }

    const auto fillByChargeSpecies{
      [this]<ChargeSpecies ChargeSpeciesValue>
        requires IsValidEnumValue<ChargeSpeciesValue>
      () -> void {
        const auto fillByPidStrategy{
          [this]<PidStrategy PidStrategyValue>
            requires IsValidEnumValue<PidStrategyValue>
          () -> void {
            if (isPid<getValue<PidStrategyAll>(PidStrategyValue), getValue<ParticleSpeciesAll>(ParticleSpeciesValue)>(cgTrack.cfgFlagRejectionOthers.value)) {
              hrCalculationPurity.fill(HIST("pCentralityPtEtaPurity") + HIST(getName(PidStrategyValue)) + HIST(getName(ParticleSpeciesValue)) + HIST(getName(ChargeSpeciesValue)), holderEvent.centrality, holderTrack.pt, holderTrack.eta, isPid<getValue<ParticleSpeciesAll>(ParticleSpeciesValue), ChargeSpeciesValue>() ? 1. : 0.);
            }
          }};

        fillByPidStrategy.template operator()<PidStrategy::Tpc>();
        fillByPidStrategy.template operator()<PidStrategy::TpcTof>();
      }};

    if (std::cmp_greater(holderTrack.sign, 0)) {
      fillByChargeSpecies.template operator()<ChargeSpecies::Plus>();
    } else {
      fillByChargeSpecies.template operator()<ChargeSpecies::Minus>();
    }
  }

  template <ParticleSpecies ParticleSpeciesValue, typename MP>
    requires IsValidEnumValue<ParticleSpeciesValue>
  void fillCalculationFractionPrimaryByParticleSpecies(const MP& mcParticle)
  {
    if (!cgAnalysis.cfgFlagsCalculationFractionPrimary.value.get(toI(ParticleSpeciesValue))) {
      return;
    }

    const auto fillByChargeSpecies{
      [this, &mcParticle]<ChargeSpecies ChargeSpeciesValue>
        requires IsValidEnumValue<ChargeSpeciesValue>
      () -> void {
        const auto fillByPidStrategy{
          [this, &mcParticle]<PidStrategy PidStrategyValue>
            requires IsValidEnumValue<PidStrategyValue>
          () -> void {
            if (isPid<getValue<ParticleSpeciesAll>(ParticleSpeciesValue), ChargeSpeciesValue>() && isPid<getValue<PidStrategyAll>(PidStrategyValue), getValue<ParticleSpeciesAll>(ParticleSpeciesValue)>(cgTrack.cfgFlagRejectionOthers.value)) {
              hrCalculationFractionPrimary.fill(HIST("pCentralityPtEtaFractionPrimary") + HIST(getName(PidStrategyValue)) + HIST(getName(ParticleSpeciesValue)) + HIST(getName(ChargeSpeciesValue)), holderEvent.centrality, holderTrack.pt, holderTrack.eta, mcParticle.isPhysicalPrimary() ? 1. : 0.);
            }
          }};

        fillByPidStrategy.template operator()<PidStrategy::Tpc>();
        fillByPidStrategy.template operator()<PidStrategy::TpcTof>();
      }};

    if (std::cmp_greater(holderTrack.sign, 0)) {
      fillByChargeSpecies.template operator()<ChargeSpecies::Plus>();
    } else {
      fillByChargeSpecies.template operator()<ChargeSpecies::Minus>();
    }
  }

  void initCalculationFluctuation()
  {
    for (std::int32_t const& iParticleNumber : std::views::iota(0, NEs<ParticleNumber>)) {
      if (static_cast<bool>(cgAnalysis.cfgFlagsCalculationFluctuation.value.get(iParticleNumber))) {
        for (std::int32_t const& iChargeNumber : std::views::iota(0, NEs<ChargeNumber>)) {
          if (doProcessMc.value) {
            holderMember.fluctuationCalculatorsTrackMcParticle[iParticleNumber][iChargeNumber]->clear();
          }
          holderMember.fluctuationCalculatorsTrackTrack[iParticleNumber][iChargeNumber]->clear();
        }
      }
    }
  }

  template <DataMode DataModeValue, ParticleNumber ParticleNumberValue>
    requires IsValidEnumValue<DataModeValue, ParticleNumberValue>
  void calculateFluctuationByParticleNumber()
  {
    if (!isParticleNumberSelected<ParticleNumberValue>()) {
      return;
    }

    const std::int32_t chargeSign{[](const std::int32_t chargeMcParticle, const std::int32_t signTrack) constexpr noexcept -> std::int32_t {
      if constexpr (DataModeValue == DataMode::McMcParticle) {
        return chargeMcParticle;
      } else {
        return signTrack;
      }
    }(holderMcParticle.charge, holderTrack.sign)};

    const bool doUseMcParticleMomentum{[](const bool flagMcParticleMomentum) constexpr noexcept -> bool {
      if constexpr (DataModeValue == DataMode::McMcParticle) {
        return true;
      } else if constexpr (DataModeValue == DataMode::McTrack) {
        return flagMcParticleMomentum;
      } else { // DataModeValue == DataMode::RawTrack
        return {};
      }
    }(cgTrack.cfgFlagMcParticleMomentum.value)};
    if (static_cast<bool>(cgAnalysis.cfgFlagsStorageTinyTable.value.get(toI(ParticleNumberValue))) && isGoodMomentum<getValue<ParticleSpeciesAll>(ParticleNumberValue)>(doUseMcParticleMomentum)) {
      const ChargeSpecies chargeSpecies{std::cmp_greater(chargeSign, 0) ? ChargeSpecies::Plus : ChargeSpecies::Minus};
      if constexpr (DataModeValue == DataMode::McMcParticle) {
        ++holderDerivedData.nsMcParticles[toI(chargeSpecies)];
      } else {
        ++holderDerivedData.nsTracks[toI(chargeSpecies)];
      }
    }

    const auto calculateByParticleSpecies{
      [this, chargeSign, doUseMcParticleMomentum]<ParticleSpecies ParticleSpeciesValue>
        requires IsValidEnumValue<ParticleSpeciesValue> && (getValue<ParticleSpeciesAll>(ParticleNumberValue) == ParticleSpeciesAll::All || getValue<ParticleSpeciesAll>(ParticleNumberValue) == getValue<ParticleSpeciesAll>(ParticleSpeciesValue))
      () -> bool {
        if (!isGoodMomentum<getValue<ParticleSpeciesAll>(ParticleSpeciesValue)>(doUseMcParticleMomentum) || (DataModeValue != DataMode::RawTrack && (std::cmp_greater(chargeSign, 0) ? !isPid<getValue<ParticleSpeciesAll>(ParticleSpeciesValue), ChargeSpecies::Plus>() : !isPid<getValue<ParticleSpeciesAll>(ParticleSpeciesValue), ChargeSpecies::Minus>()))) {
          return {};
        }

        const double pt{doUseMcParticleMomentum ? holderMcParticle.pt : holderTrack.pt};
        const bool doUseTofPid{pt >= cgTrack.cfgThresholdsPtTofPid.value.get(toI(ParticleSpeciesValue))};
        if constexpr (DataModeValue != DataMode::McMcParticle) {
          if (!(doUseTofPid ? isPid<getValue<PidStrategyAll>(PidStrategy::TpcTof), getValue<ParticleSpeciesAll>(ParticleSpeciesValue)>(cgTrack.cfgFlagRejectionOthers.value) : isPid<getValue<PidStrategyAll>(PidStrategy::Tpc), getValue<ParticleSpeciesAll>(ParticleSpeciesValue)>(cgTrack.cfgFlagRejectionOthers.value))) {
            return {};
          }
        }

        if (static_cast<bool>(cgAnalysis.cfgFlagsCalculationFluctuation.value.get(toI(ParticleNumberValue)))) {
          const auto calculateByChargeSpecies{
            [this, doUseMcParticleMomentum, doUseTofPid]<ChargeSpecies ChargeSpeciesValue>
              requires IsValidEnumValue<ChargeSpeciesValue>
            () -> void {
              const double efficiency{doUseTofPid ? getEfficiency<PidStrategy::TpcTof, ParticleSpeciesValue, ChargeSpeciesValue>(doUseMcParticleMomentum) : getEfficiency<PidStrategy::Tpc, ParticleSpeciesValue, ChargeSpeciesValue>(doUseMcParticleMomentum)};
              const auto fill{
                [this, efficiency]() -> void {
                  const std::array<std::unique_ptr<FluctuationCalculatorTrack>, NEs<ChargeNumber>>& calculatorsTrack{(DataModeValue == DataMode::McMcParticle ? holderMember.fluctuationCalculatorsTrackMcParticle : holderMember.fluctuationCalculatorsTrackTrack)[toI(ParticleNumberValue)]};
                  constexpr ChargeNumber ChargeNumberSame{ChargeSpeciesValue == ChargeSpecies::Plus ? ChargeNumber::Plus : ChargeNumber::Minus};
                  FluctuationCalculatorTrack::fill<ChargeSpeciesValue == ChargeSpecies::Minus>(efficiency, *calculatorsTrack[toI(ChargeNumberSame)], *calculatorsTrack[toI(ChargeNumber::Total)], *calculatorsTrack[toI(ChargeNumber::Net)]);
                }};
              if constexpr (DataModeValue == DataMode::McMcParticle) {
                ++holderMcEvent.numbers[toI(ParticleNumberValue)][toI(ChargeSpeciesValue)];
                if (std::uniform_real_distribution<double>{}(holderMember.engineRandom) < efficiency) {
                  ++holderMcEvent.numbersEff[toI(ParticleNumberValue)][toI(ChargeSpeciesValue)];
                  fill();
                }
              } else {
                ++holderEvent.numbers[toI(ParticleNumberValue)][toI(ChargeSpeciesValue)];
                fill();
              }
            }};

          if (std::cmp_greater(chargeSign, 0)) {
            calculateByChargeSpecies.template operator()<ChargeSpecies::Plus>();
          } else {
            calculateByChargeSpecies.template operator()<ChargeSpecies::Minus>();
          }
        }
        if (static_cast<bool>(cgAnalysis.cfgFlagsStorageTinyTable.value.get(toI(ParticleNumberValue)))) {
          const double eta{doUseMcParticleMomentum ? holderMcParticle.eta : holderTrack.eta};
          const std::optional<aod::mini_mc_particle::Code::type> code{particle_codec::encode<ParticleSpeciesValue>(pt, eta, chargeSign)};
          if (!code.has_value()) {
            LOG(fatal) << "Cannot encode selected particle in tiny table with pT " << pt << " and eta " << eta << "!";
            std::terminate();
          }

          if constexpr (DataModeValue == DataMode::McMcParticle) {
            holderDerivedData.codesMcParticle.push_back(*code);
          } else {
            holderDerivedData.codesTrack.push_back(*code);
          }
        }
        return true;
      }};

    if constexpr (getValue<ParticleSpeciesAll>(ParticleNumberValue) == ParticleSpeciesAll::All) {
      if (!calculateByParticleSpecies.template operator()<ParticleSpecies::Pion>() && !calculateByParticleSpecies.template operator()<ParticleSpecies::Kaon>()) {
        calculateByParticleSpecies.template operator()<ParticleSpecies::Proton>();
      }
    } else {
      calculateByParticleSpecies.template operator()<getValue<ParticleSpecies>(getValue<ParticleSpeciesAll>(ParticleNumberValue))>();
    }
  }

  template <ParticleNumber ParticleNumberValue>
    requires IsValidEnumValue<ParticleNumberValue>
  void fillCalculationFluctuationByParticleNumber()
  {
    if (static_cast<bool>(cgAnalysis.cfgFlagsCalculationFluctuation.value.get(toI(ParticleNumberValue)))) {
      if (doProcessMc.value) {
        hrCalculationFluctuation.fill(HIST("hCentralityN") + HIST(getName(ParticleNumberValue)) + HIST(getName(ChargeSpecies::Plus)) + HIST("N") + HIST(getName(ParticleNumberValue)) + HIST(getName(ChargeSpecies::Minus)) + HIST("_mc"), holderEvent.centrality, holderMcEvent.numbers[toI(ParticleNumberValue)][toI(ChargeSpecies::Plus)], holderMcEvent.numbers[toI(ParticleNumberValue)][toI(ChargeSpecies::Minus)]);
        hrCalculationFluctuation.fill(HIST("hCentralityN") + HIST(getName(ParticleNumberValue)) + HIST(getName(ChargeSpecies::Plus)) + HIST("N") + HIST(getName(ParticleNumberValue)) + HIST(getName(ChargeSpecies::Minus)) + HIST("_mcEff"), holderEvent.centrality, holderMcEvent.numbersEff[toI(ParticleNumberValue)][toI(ChargeSpecies::Plus)], holderMcEvent.numbersEff[toI(ParticleNumberValue)][toI(ChargeSpecies::Minus)]);
      }
      hrCalculationFluctuation.fill(HIST("hCentralityN") + HIST(getName(ParticleNumberValue)) + HIST(getName(ChargeSpecies::Plus)) + HIST("N") + HIST(getName(ParticleNumberValue)) + HIST(getName(ChargeSpecies::Minus)), holderEvent.centrality, holderEvent.numbers[toI(ParticleNumberValue)][toI(ChargeSpecies::Plus)], holderEvent.numbers[toI(ParticleNumberValue)][toI(ChargeSpecies::Minus)]);

      const auto fillByChargeNumber{
        [this]<ChargeNumber ChargeNumberValue>
          requires IsValidEnumValue<ChargeNumberValue>
        () -> void {
          if (doProcessMc.value) {
            const std::array<double, fluctuation_calculator_base::NOrderKeys> products{holderMember.fluctuationCalculatorsTrackMcParticle[toI(ParticleNumberValue)][toI(ChargeNumberValue)]->getProducts()};
            for (std::int32_t const& iOrderKey : std::views::iota(0, fluctuation_calculator_base::NOrderKeys)) {
              hrCalculationFluctuation.fill(HIST("hFluctuationCalculator") + HIST(getName(ParticleNumberValue)) + HIST(getName(ChargeNumberValue)) + HIST("_mc"), holderEvent.centrality, holderEvent.indexSubgroup, iOrderKey, products[iOrderKey]);
            }
          }

          const std::array<double, fluctuation_calculator_base::NOrderKeys> products{holderMember.fluctuationCalculatorsTrackTrack[toI(ParticleNumberValue)][toI(ChargeNumberValue)]->getProducts()};
          for (std::int32_t const& iOrderKey : std::views::iota(0, fluctuation_calculator_base::NOrderKeys)) {
            hrCalculationFluctuation.fill(HIST("hFluctuationCalculator") + HIST(getName(ParticleNumberValue)) + HIST(getName(ChargeNumberValue)), holderEvent.centrality, holderEvent.indexSubgroup, iOrderKey, products[iOrderKey]);
          }
        }};

      fillByChargeNumber.template operator()<ChargeNumber::Plus>();
      fillByChargeNumber.template operator()<ChargeNumber::Minus>();
      fillByChargeNumber.template operator()<ChargeNumber::Total>();
      fillByChargeNumber.template operator()<ChargeNumber::Net>();
    }

    if (!cgAnalysis.cfgFlagsStorageTinyTable.value.get(toI(ParticleNumberValue))) {
      return;
    }

    const double vz{doProcessMc.value && cgEvent.cfgFlagMcCollisionVz.value ? holderMcEvent.vz : holderEvent.vz};
    const std::optional<std::tuple<aod::tiny_collision::CodeLow::type, aod::tiny_collision::CodeHigh::type>> codeCollision{tiny_collision_codec::encode(vz, holderEvent.centrality, holderDerivedData.nsTracks)};
    if (!codeCollision.has_value()) {
      LOG(fatal) << "Cannot encode selected collision in tiny table with vz " << vz << " and centrality " << holderEvent.centrality << "!";
      std::terminate();
    }

    if (doProcessMc.value) {
      const std::tuple<aod::tiny_mc_collision::CodeLow::type, aod::tiny_mc_collision::CodeHigh::type> codeMcCollision{tiny_mc_collision_codec::encode(holderDerivedData.nsMcParticles)};
      pg.tinyMcCollision(std::get<0>(codeMcCollision), std::get<1>(codeMcCollision));
    }
    pg.tinyCollision(std::get<0>(*codeCollision), std::get<1>(*codeCollision));
    if (doProcessMc.value) {
      for (aod::tiny_mc_particle::Code::type const& code : holderDerivedData.codesMcParticle) {
        pg.tinyMcParticle(pg.tinyMcCollision.lastIndex(), code);
      }
    }
    for (aod::tiny_track::Code::type const& code : holderDerivedData.codesTrack) {
      pg.tinyTrack(pg.tinyCollision.lastIndex(), code);
    }
  }

  template <typename MP>
  bool initMcParticle(const MP& mcParticle)
  {
    const double pt{mcParticle.pt()};
    const double eta{mcParticle.eta()};
    if (!std::isfinite(pt) || !std::isfinite(eta)) {
      return {};
    }

    holderMcParticle.clear();
    holderMcParticle.pdgCode = mcParticle.pdgCode();
    if (const TParticlePDG* const particlePdg{pdg->GetParticle(mcParticle.pdgCode())}; particlePdg) {
      const double charge{particlePdg->Charge()};
      if (!(std::numeric_limits<std::int32_t>::min() <= charge) || !(charge <= std::numeric_limits<std::int32_t>::max()) || std::trunc(charge) != charge) {
        return {};
      }
      holderMcParticle.charge = static_cast<std::int32_t>(charge);
    } else {
      switch (std::abs(holderMcParticle.pdgCode / 100000000)) {
        case 10:
          holderMcParticle.charge = holderMcParticle.pdgCode / 10000 % 1000;
          break;
        default:
          break;
      }
    }

    if (std::cmp_equal(holderMcParticle.charge, 0)) {
      return {};
    }

    holderMcParticle.pt = pt;
    holderMcParticle.eta = eta;

    return true;
  }

  template <bool DoRecalibrate, typename T>
  bool setTrack(const T& track)
  {
    if (!aod::track::TrackSelectionFlags::checkFlag(track.trackCutFlag(), aod::track::TrackSelectionMask) || std::cmp_not_equal(std::abs(track.sign()), 1)) {
      return {};
    }

    const double pt{track.pt()};
    const double eta{track.eta()};
    if (!std::isfinite(pt) || !std::isfinite(eta)) {
      return {};
    }

    holderTrack.clear();
    holderTrack.dcas[toI(DcaAxis::Xy)] = track.dcaXY();
    holderTrack.dcas[toI(DcaAxis::Z)] = track.dcaZ();
    holderTrack.sign = track.sign();
    holderTrack.pt = pt;
    holderTrack.eta = eta;
    holderTrack.phi = track.phi();
    const double signalTpc{track.hasTPC() ? track.tpcSignal() : 0.};
    const double betaTof{track.hasTOF() ? track.beta() : 0.};
    holderTrack.flagsPid[toI(Detector::Tpc)] = std::isfinite(signalTpc) && signalTpc > 0.;
    holderTrack.flagsPid[toI(Detector::Tof)] = std::isfinite(betaTof) && betaTof > 0.;
    if (holderTrack.flagsPid[toI(Detector::Tpc)]) {
      holderTrack.nsSigmaPid[toI(Detector::Tpc)][toI(ParticleSpecies::Pion)] = HolderTrack::truncateNSigma(track.tpcNSigmaPi(), getShiftNSigmaPid<DoRecalibrate, Detector::Tpc, ParticleSpecies::Pion>());
      holderTrack.nsSigmaPid[toI(Detector::Tpc)][toI(ParticleSpecies::Kaon)] = HolderTrack::truncateNSigma(track.tpcNSigmaKa(), getShiftNSigmaPid<DoRecalibrate, Detector::Tpc, ParticleSpecies::Kaon>());
      holderTrack.nsSigmaPid[toI(Detector::Tpc)][toI(ParticleSpecies::Proton)] = HolderTrack::truncateNSigma(track.tpcNSigmaPr(), getShiftNSigmaPid<DoRecalibrate, Detector::Tpc, ParticleSpecies::Proton>());
    }
    if (holderTrack.flagsPid[toI(Detector::Tof)]) {
      holderTrack.nsSigmaPid[toI(Detector::Tof)][toI(ParticleSpecies::Pion)] = HolderTrack::truncateNSigma(track.tofNSigmaPi(), getShiftNSigmaPid<DoRecalibrate, Detector::Tof, ParticleSpecies::Pion>());
      holderTrack.nsSigmaPid[toI(Detector::Tof)][toI(ParticleSpecies::Kaon)] = HolderTrack::truncateNSigma(track.tofNSigmaKa(), getShiftNSigmaPid<DoRecalibrate, Detector::Tof, ParticleSpecies::Kaon>());
      holderTrack.nsSigmaPid[toI(Detector::Tof)][toI(ParticleSpecies::Proton)] = HolderTrack::truncateNSigma(track.tofNSigmaPr(), getShiftNSigmaPid<DoRecalibrate, Detector::Tof, ParticleSpecies::Proton>());
    }

    return true;
  }

  template <bool DoInitEvent, bool DoQaRun, typename T>
  bool initTrack(const T& track)
  {
    if (!setTrack<!DoInitEvent>(track)) {
      return {};
    }

    if constexpr (DoInitEvent) {
      if (track.isPrimaryTrack()) {
        const std::int32_t indexChargeSpecies{toI(std::cmp_greater(holderTrack.sign, 0) ? ChargeSpecies::Plus : ChargeSpecies::Minus)};
        ++holderEvent.nsGlobalTracks[indexChargeSpecies];
        if (track.isPVContributor()) {
          ++holderEvent.nsPvContributors[indexChargeSpecies];
        }
        for (std::int32_t const& iDcaAxis : std::views::iota(0, NEs<DcaAxis>)) {
          holderEvent.measuresDca[toI(DcaMeasure::Mean)][iDcaAxis][indexChargeSpecies] += holderTrack.dcas[iDcaAxis];
          holderEvent.measuresDca[toI(DcaMeasure::Sigma)][iDcaAxis][indexChargeSpecies] += std::pow(holderTrack.dcas[iDcaAxis], 2.);
        }
        if (holderTrack.flagsPid[toI(Detector::Tof)]) {
          ++holderEvent.nsTofBeta[indexChargeSpecies];
        }
      }

      if constexpr (DoQaRun) {
        if (cgAnalysis.cfgFlagQaRun.value && track.isPrimaryTrack()) {
          if (std::cmp_greater(holderTrack.sign, 0)) {
            fillQaRunByTrackByChargeSpecies<ChargeSpecies::Plus>(track);
          } else {
            fillQaRunByTrackByChargeSpecies<ChargeSpecies::Minus>(track);
          }
        }
      }
    } else { // !DoInitEvent
      if (cgAnalysis.cfgFlagQaTrack.value && track.isPrimaryTrack()) {
        if (std::cmp_greater(holderTrack.sign, 0)) {
          fillQaTrackByChargeSpecies<ChargeSpecies::Plus>(track);
        } else {
          fillQaTrackByChargeSpecies<ChargeSpecies::Minus>(track);
        }
      }

      if (!isGoodTrack(track)) {
        return {};
      }

      if (cgAnalysis.cfgFlagQaDca.value) {
        if (std::cmp_greater(holderTrack.sign, 0)) {
          fillQaDcaByChargeSpecies<ChargeSpecies::Plus>();
        } else {
          fillQaDcaByChargeSpecies<ChargeSpecies::Minus>();
        }
      }

      if (!isGoodDca()) {
        return {};
      }
    }

    return true;
  }

  template <typename MC, typename C, typename Ts, typename MCs>
  void fillQaMcPileup(const MC& mcCollision, const C& collision, const Ts& tracks, const MCs& mcCollisionsUngrouped)
  {
    if (!mcCollision.has_bc() || std::cmp_not_equal(collision.mcMask(), 0)) {
      return;
    }

    const auto& mcCollisionsSameBc{mcCollisionsUngrouped.sliceBy(psg.mcCollisionsPerBc, mcCollision.bcId())};

    if (std::cmp_equal(mcCollisionsSameBc.size(), 0)) {
      return;
    }

    const bool hasPileupInBunch{std::cmp_greater(mcCollisionsSameBc.size(), 1)};
    std::int32_t nPvContributorsOutOfBunch{};
    std::int32_t nNotPvContributorsOutOfBunch{};

    for (const auto& track : tracks) {
      if (!initTrack<true, false>(track) || !track.isPrimaryTrack() || !track.has_mcParticle() || std::cmp_not_equal(std::uint32_t{track.mcMask()} & ((std::uint32_t{1} << std::uint32_t{14}) | (std::uint32_t{1} << std::uint32_t{15})), 0)) {
        continue;
      }

      const auto& mcParticle{track.mcParticle()};
      if (!mcParticle.has_mcCollision()) {
        continue;
      }

      const auto& mcCollisionOfParticle{mcParticle.mcCollision()};
      if (mcCollisionOfParticle.has_bc() && std::cmp_not_equal(mcCollisionOfParticle.bcId(), mcCollision.bcId())) {
        ++(track.isPVContributor() ? nPvContributorsOutOfBunch : nNotPvContributorsOutOfBunch);
      }
    }

    hrQaMc.fill(HIST("hCentralityPileup"), holderEvent.centralityCalibration, collision.selection_bit(aod::evsel::kNoSameBunchPileup), holderEvent.getNGlobalTracks() - holderEvent.getNPvContributors(), hasPileupInBunch, nPvContributorsOutOfBunch, nNotPvContributorsOutOfBunch);
  }

  template <ParticleNumber ParticleNumberValue, typename MPs, typename Ts>
    requires IsValidEnumValue<ParticleNumberValue>
  void fillMiniTableMc(const MPs& mcParticles, const Ts& tracksUngrouped, const std::int64_t globalIndexCollision, const bool flagNoSameBunchPileup)
  {
    if (!static_cast<bool>(cgAnalysis.cfgFlagsStorageMiniTable.value.get(toI(ParticleNumberValue)))) {
      return;
    }

    if (!holderMember.configSelection.has_value()) {
      LOG(fatal) << "Missing mini table selection configuration!";
      std::terminate();
    }

    const double vz{cgEvent.cfgFlagMcCollisionVz.value ? holderMcEvent.vz : holderEvent.vz};
    const std::optional<aod::mini_collision::Code::type> codeCollision{mini_collision_codec::encode(*holderMember.configSelection, vz, holderEvent.centrality, flagNoSameBunchPileup, holderEvent.getNGlobalTracks() - holderEvent.getNPvContributors())};
    if (!codeCollision.has_value()) {
      LOG(fatal) << "Cannot encode selected collision in mini table with vz " << vz << " and centrality " << holderEvent.centrality << "!";
      std::terminate();
    }

    pg.miniCollision(*codeCollision);

    for (const auto& mcParticle : mcParticles) {
      if (!initMcParticle(mcParticle)) {
        continue;
      }

      if (mcParticle.isPhysicalPrimary()) {
        const auto fillByParticleSpecies{
          [this]<ParticleSpecies ParticleSpeciesValue>
            requires IsValidEnumValue<ParticleSpeciesValue> && (getValue<ParticleSpeciesAll>(ParticleNumberValue) == ParticleSpeciesAll::All || getValue<ParticleSpeciesAll>(ParticleNumberValue) == getValue<ParticleSpeciesAll>(ParticleSpeciesValue))
          () -> bool {
            if (!isGoodMomentum<getValue<ParticleSpeciesAll>(ParticleSpeciesValue)>(true) || (std::cmp_greater(holderMcParticle.charge, 0) ? !isPid<getValue<ParticleSpeciesAll>(ParticleSpeciesValue), ChargeSpecies::Plus>() : !isPid<getValue<ParticleSpeciesAll>(ParticleSpeciesValue), ChargeSpecies::Minus>())) {
              return {};
            }

            if (const std::optional<aod::mini_mc_particle::Code::type> codeMcParticle{particle_codec::encode<ParticleSpeciesValue>(holderMcParticle.pt, holderMcParticle.eta, holderMcParticle.charge)}; codeMcParticle.has_value()) {
              pg.miniMcParticle(pg.miniCollision.lastIndex(), *codeMcParticle);
            }
            return true;
          }};

        if constexpr (ParticleNumberValue == ParticleNumber::Charge) {
          if (!fillByParticleSpecies.template operator()<ParticleSpecies::Pion>() && !fillByParticleSpecies.template operator()<ParticleSpecies::Kaon>()) {
            fillByParticleSpecies.template operator()<ParticleSpecies::Proton>();
          }
        } else {
          fillByParticleSpecies.template operator()<getValue<ParticleSpecies>(getValue<ParticleSpeciesAll>(ParticleNumberValue))>();
        }
      }

      if (!cgTrack.cfgFlagMcParticlePhysicalPrimary.value || mcParticle.isPhysicalPrimary()) {
        const auto& tracksMatched{tracksUngrouped.sliceBy(psg.tracksPerMcParticle, mcParticle.globalIndex())};

        if (static_cast<bool>(cgTrack.cfgFlagsTrackMc.value.get(toI(TrackFlagMc::Single))) && std::cmp_not_equal(countTracksInCollision(tracksMatched, globalIndexCollision), 1)) {
          continue;
        }

        for (const auto& track : tracksMatched) {
          if (std::cmp_not_equal(track.collisionId(), globalIndexCollision) || !setTrack<true>(track) || !std::cmp_greater(track.tpcNClsFound(), cgTrack.cfgCutMinTpcNCls.value) || !(track.tpcChi2NCl() > cgTrack.cfgCutMinTpcChi2NCls.value)) {
            continue;
          }
          if (cgTrack.cfgCutMinTpcNClsRatio.value >= 0.) {
            const double ratio{track.tpcFoundOverFindableCls()};
            if (!std::isfinite(ratio) || !(ratio > cgTrack.cfgCutMinTpcNClsRatio.value)) {
              continue;
            }
          }
          if (cgTrack.cfgCutMinTpcNCrossedRowsRatio.value >= 0.) {
            const double ratio{track.tpcCrossedRowsOverFindableCls()};
            if (!std::isfinite(ratio) || !(ratio > cgTrack.cfgCutMinTpcNCrossedRowsRatio.value)) {
              continue;
            }
          }

          const auto fillByParticleSpeciesAll{
            [this, &track]<ParticleSpeciesAll ParticleSpeciesAllValue>
              requires IsValidEnumValue<ParticleSpeciesAllValue> && (ParticleSpeciesAllValue != ParticleSpeciesAll::All)
            () -> bool {
              const bool doUseMcParticleMomentum{cgTrack.cfgFlagMcParticleMomentum.value};
              if (!isGoodMomentum<ParticleSpeciesAllValue>(doUseMcParticleMomentum) || (std::cmp_greater(holderTrack.sign, 0) ? !isPid<ParticleSpeciesAllValue, ChargeSpecies::Plus>() : !isPid<ParticleSpeciesAllValue, ChargeSpecies::Minus>())) {
                return {};
              }

              constexpr std::int32_t IndexParticleSpecies{toI(getValue<ParticleSpecies>(ParticleSpeciesAllValue))};
              const double pt{doUseMcParticleMomentum ? holderMcParticle.pt : holderTrack.pt};
              const bool doUseTofPid{pt >= cgTrack.cfgThresholdsPtTofPid.value.get(IndexParticleSpecies)};
              if (!(doUseTofPid ? isPid<getValue<PidStrategyAll>(PidStrategy::TpcTof), ParticleSpeciesAllValue, Selection::Loose>(cgTrack.cfgFlagRejectionOthers.value) : isPid<getValue<PidStrategyAll>(PidStrategy::Tpc), ParticleSpeciesAllValue, Selection::Loose>(cgTrack.cfgFlagRejectionOthers.value))) {
                return {};
              }

              if (const std::optional<std::tuple<aod::mini_track::CodeLow::type, aod::mini_track::CodeHigh::type>> codeTrack{mini_track_codec::encode<ParticleSpeciesAllValue>(*holderMember.configSelection, track.isPVContributor(), track.itsNCls(), track.itsChi2NCl(), track.tpcChi2NCl(), track.tpcFractionSharedCls(), track.tpcNClsCrossedRows(), std::array<double, NEs<DcaAxis>>{getNSigmaDca<DcaAxis::Xy>(), getNSigmaDca<DcaAxis::Z>()}, pt, doUseMcParticleMomentum ? holderMcParticle.eta : holderTrack.eta, holderTrack.sign, doUseTofPid ? std::abs(holderTrack.getNSigmaPidCombined(IndexParticleSpecies)) : std::abs(holderTrack.nsSigmaPid[toI(Detector::Tpc)][IndexParticleSpecies]))}; codeTrack.has_value()) {
                pg.miniTrack(pg.miniCollision.lastIndex(), std::get<0>(*codeTrack), std::get<1>(*codeTrack));
              }
              return true;
            }};

          if constexpr (ParticleNumberValue == ParticleNumber::Charge) {
            if (!fillByParticleSpeciesAll.template operator()<ParticleSpeciesAll::Pion>() && !fillByParticleSpeciesAll.template operator()<ParticleSpeciesAll::Kaon>()) {
              fillByParticleSpeciesAll.template operator()<ParticleSpeciesAll::Proton>();
            }
          } else {
            fillByParticleSpeciesAll.template operator()<getValue<ParticleSpeciesAll>(ParticleNumberValue)>();
          }

          if (static_cast<bool>(cgTrack.cfgFlagsTrackMc.value.get(toI(TrackFlagMc::First))) && isGoodTrack(track) && isGoodDca()) {
            break;
          }
        }
      }
    }
  }

  template <ParticleNumber ParticleNumberValue, typename Ts>
    requires IsValidEnumValue<ParticleNumberValue>
  void fillMiniTableRaw(const Ts& tracks, const bool flagNoSameBunchPileup)
  {
    if (!static_cast<bool>(cgAnalysis.cfgFlagsStorageMiniTable.value.get(toI(ParticleNumberValue)))) {
      return;
    }

    if (!holderMember.configSelection.has_value()) {
      LOG(fatal) << "Missing selection configuration!";
      std::terminate();
    }

    const std::optional<aod::mini_collision::Code::type> codeCollision{mini_collision_codec::encode(*holderMember.configSelection, holderEvent.vz, holderEvent.centrality, flagNoSameBunchPileup, holderEvent.getNGlobalTracks() - holderEvent.getNPvContributors())};
    if (!codeCollision.has_value()) {
      LOG(fatal) << "Cannot encode selected collision in mini table with vz " << holderEvent.vz << " and centrality " << holderEvent.centrality << "!";
      std::terminate();
    }

    pg.miniCollision(*codeCollision);

    for (const auto& track : tracks) {
      if (!setTrack<true>(track) || !std::cmp_greater(track.tpcNClsFound(), cgTrack.cfgCutMinTpcNCls.value) || !(track.tpcChi2NCl() > cgTrack.cfgCutMinTpcChi2NCls.value)) {
        continue;
      }
      if (cgTrack.cfgCutMinTpcNClsRatio.value >= 0.) {
        const double ratio{track.tpcFoundOverFindableCls()};
        if (!std::isfinite(ratio) || !(ratio > cgTrack.cfgCutMinTpcNClsRatio.value)) {
          continue;
        }
      }
      if (cgTrack.cfgCutMinTpcNCrossedRowsRatio.value >= 0.) {
        const double ratio{track.tpcCrossedRowsOverFindableCls()};
        if (!std::isfinite(ratio) || !(ratio > cgTrack.cfgCutMinTpcNCrossedRowsRatio.value)) {
          continue;
        }
      }

      const auto fill{
        [this, &track]<ParticleSpeciesAll ParticleSpeciesAllValue>
          requires IsValidEnumValue<ParticleSpeciesAllValue>
        (const double absNSigmaPid) -> void {
          const std::optional<std::tuple<aod::mini_track::CodeLow::type, aod::mini_track::CodeHigh::type>> codeTrack{mini_track_codec::encode<ParticleSpeciesAllValue>(*holderMember.configSelection, track.isPVContributor(), track.itsNCls(), track.itsChi2NCl(), track.tpcChi2NCl(), track.tpcFractionSharedCls(), track.tpcNClsCrossedRows(), std::array<double, NEs<DcaAxis>>{getNSigmaDca<DcaAxis::Xy>(), getNSigmaDca<DcaAxis::Z>()}, holderTrack.pt, holderTrack.eta, holderTrack.sign, absNSigmaPid)};
          if (codeTrack.has_value()) {
            pg.miniTrack(pg.miniCollision.lastIndex(), std::get<0>(*codeTrack), std::get<1>(*codeTrack));
          }
        }};
      const auto fillByParticleSpeciesAll{
        [this, &fill]<ParticleSpeciesAll ParticleSpeciesAllValue>
          requires IsValidEnumValue<ParticleSpeciesAllValue>
        () -> bool {
          if constexpr (ParticleSpeciesAllValue == ParticleSpeciesAll::All) {
            if (!isGoodMomentum<getValue<ParticleSpeciesAll>(ParticleNumberValue)>({})) {
              return {};
            }

            fill.template operator()<ParticleSpeciesAll::All>({});
          } else {
            if (!isGoodMomentum<ParticleSpeciesAllValue>({})) {
              return {};
            }

            constexpr std::int32_t IndexParticleSpecies{toI(getValue<ParticleSpecies>(ParticleSpeciesAllValue))};
            const bool doUseTofPid{holderTrack.pt >= cgTrack.cfgThresholdsPtTofPid.value.get(IndexParticleSpecies)};
            if (!(doUseTofPid ? isPid<getValue<PidStrategyAll>(PidStrategy::TpcTof), ParticleSpeciesAllValue, Selection::Loose>(cgTrack.cfgFlagRejectionOthers.value) : isPid<getValue<PidStrategyAll>(PidStrategy::Tpc), ParticleSpeciesAllValue, Selection::Loose>(cgTrack.cfgFlagRejectionOthers.value))) {
              return {};
            }

            fill.template operator()<ParticleSpeciesAllValue>(doUseTofPid ? std::abs(holderTrack.getNSigmaPidCombined(IndexParticleSpecies)) : std::abs(holderTrack.nsSigmaPid[toI(Detector::Tpc)][IndexParticleSpecies]));
          }
          return true;
        }};

      if constexpr (ParticleNumberValue == ParticleNumber::Charge) {
        if (!fillByParticleSpeciesAll.template operator()<ParticleSpeciesAll::Pion>() && !fillByParticleSpeciesAll.template operator()<ParticleSpeciesAll::Kaon>() && !fillByParticleSpeciesAll.template operator()<ParticleSpeciesAll::Proton>()) {
          fillByParticleSpeciesAll.template operator()<ParticleSpeciesAll::All>();
        }
      } else {
        if (!fillByParticleSpeciesAll.template operator()<getValue<ParticleSpeciesAll>(ParticleNumberValue)>()) {
          fillByParticleSpeciesAll.template operator()<ParticleSpeciesAll::All>();
        }
      }
    }
  }

  template <typename MC>
  McEventSelection initMcEvent(const MC& mcCollision)
  {
    holderMcEvent.clear();
    holderMcEvent.vz = mcCollision.posZ();

    const auto fillMcEventSelection{
      [this](const McEventSelection selection) -> McEventSelection {
        hrCounter.fill(HIST("hNEventsMc"), toI(selection));
        return selection;
      }};

    fillMcEventSelection(McEventSelection::All);

    if (cgEvent.cfgFlagInelMc.value && !mcCollision.isInelGt0()) {
      return fillMcEventSelection(McEventSelection::Inel);
    }

    if (!std::isfinite(holderMcEvent.vz) || (cgEvent.cfgCutMaxAbsVzMc.value >= 0. && !(std::abs(holderMcEvent.vz) < cgEvent.cfgCutMaxAbsVzMc.value))) {
      return fillMcEventSelection(McEventSelection::Vz);
    }

    if (cgAnalysis.cfgFlagQaMc.value) {
      hrQaMc.fill(HIST("hNCollisionsPerMcCollision"), mcCollision.numRecoCollision());
    }

    if (static_cast<bool>(cgEvent.cfgFlagsCollisionMc.value.get(toI(CollisionFlagMc::Single))) && std::cmp_not_equal(mcCollision.numRecoCollision(), 1)) {
      return fillMcEventSelection(McEventSelection::NRecoCollisions);
    }

    return fillMcEventSelection(McEventSelection::Good);
  }

  template <bool DoFill, typename... Ts>
    requires(std::is_arithmetic_v<Ts> && ...)
  EventSelection fillEventSelection(const EventSelection selection, const Ts... selectionsAdditional)
  {
    if constexpr (DoFill) {
      hrCounter.fill(HIST("hNEvents"), toI(selection));
      (hrCounter.fill(HIST("hNEvents"), selectionsAdditional), ...);
      if (cgAnalysis.cfgFlagQaCentrality.value && std::isfinite(holderEvent.centrality)) {
        hrQaCentrality.fill(HIST("hCentralitySelection"), holderEvent.centrality, toI(selection));
        (hrQaCentrality.fill(HIST("hCentralitySelection"), holderEvent.centrality, selectionsAdditional), ...);
      }
    }
    return selection;
  }

  template <bool DoSkipPileupCuts, bool DoInitTracks, typename C, typename Ts>
    requires(DoSkipPileupCuts || DoInitTracks)
  EventSelection initEvent(const C& collision, const Ts& tracks)
  {
    holderEvent.clear();
    holderEvent.vz = collision.posZ();
    switch (cgEvent.cfgIndexDefinitionCentrality.value) {
      case toI(CentralityDefinition::Ft0a):
        holderEvent.centrality = collision.centFT0A();
        break;
      case toI(CentralityDefinition::Ft0c):
        holderEvent.centrality = collision.centFT0C();
        break;
      default:
        holderEvent.centrality = collision.centFT0M();
        break;
    }
    holderEvent.centralityCalibration = (cgEvent.cfgFlagDefinitionCentralitySameQa.value ? holderEvent.centrality : collision.centNTPV());

    fillEventSelection<!DoSkipPileupCuts>(EventSelection::All);

    if (!collision.has_foundBC()) {
      return fillEventSelection<!DoSkipPileupCuts>(EventSelection::Run);
    }

    const auto& foundBc{collision.template foundBC_as<aod::BCsWithTimestamps>()};
    holderEvent.runNumber = foundBc.runNumber();

    {
      const auto iter{holderCcdb.runNumbersToIndicesRunAndGroup.find(holderEvent.runNumber)};
      if (iter == holderCcdb.runNumbersToIndicesRunAndGroup.end()) {
        return fillEventSelection<!DoSkipPileupCuts>(EventSelection::Run);
      }
      std::tie(holderEvent.indexRun, holderEvent.indexRunGroup) = iter->second;
    }

    if (std::cmp_equal(holderEvent.indexRunGroup, 0) || (cgEvent.cfgFlagRejectionRunBad.value && std::cmp_less(holderEvent.indexRunGroup, 0))) {
      return fillEventSelection<!DoSkipPileupCuts>(EventSelection::Run);
    }

    if (rctFlagsChecker.any() && !rctFlagsChecker.checkTable(collision)) {
      return fillEventSelection<!DoSkipPileupCuts>(EventSelection::Rct);
    }

    if (cgEvent.cfgFlagInel.value && !collision.isInelGt0()) {
      return fillEventSelection<!DoSkipPileupCuts>(EventSelection::Inel);
    }

    for (std::int32_t const& iBit : std::views::iota(0, aod::evsel::EventSelectionFlags::kNsel)) {
      if constexpr (DoSkipPileupCuts) {
        if (std::cmp_equal(iBit, static_cast<std::int32_t>(aod::evsel::kNoSameBunchPileup))) {
          continue;
        }
      }
      if (((cgEvent.cfgBitsSelection.value >> static_cast<std::uint32_t>(iBit)) & std::uint64_t{1}) && !collision.selection_bit(iBit)) {
        return fillEventSelection<!DoSkipPileupCuts>(EventSelection::Bits, NEs<EventSelection> + iBit);
      }
    }

    if (!HolderEvent::isValidCentrality(holderEvent.centrality) || !HolderEvent::isValidCentrality(holderEvent.centralityCalibration)) {
      return fillEventSelection<!DoSkipPileupCuts>(EventSelection::Centrality);
    }

    const bool hasFiniteVz{std::isfinite(holderEvent.vz)};
    if constexpr (!DoSkipPileupCuts) {
      if (cgAnalysis.cfgFlagQaEvent.value) {
        const double vx{collision.posX()};
        const double vy{collision.posY()};
        if (std::isfinite(vx) && std::isfinite(vy)) {
          hrQaEvent.fill(HIST("hVxVy"), vx, vy);
        }
        if (hasFiniteVz) {
          hrQaEvent.fill(HIST("hVz"), holderEvent.vz);
        }
      }
    }

    if (!hasFiniteVz || (cgEvent.cfgCutMaxAbsVz.value >= 0. && !(std::abs(holderEvent.vz) < cgEvent.cfgCutMaxAbsVz.value))) {
      return fillEventSelection<!DoSkipPileupCuts>(EventSelection::Vz);
    }

    if (std::cmp_greater_equal(cgEvent.cfgCutMaxOccupancy.value, 0)) {
      const std::int32_t occupancy{collision.trackOccupancyInTimeRange()};
      if (std::cmp_less(occupancy, 0) || std::cmp_greater_equal(occupancy, cgEvent.cfgCutMaxOccupancy.value)) {
        return fillEventSelection<!DoSkipPileupCuts>(EventSelection::Occupancy);
      }
    }

    if constexpr (!DoSkipPileupCuts) {
      if (cgAnalysis.cfgFlagQaRun.value) {
        if (const double vx{collision.posX()}; std::isfinite(vx)) {
          hrQaRun.fill(HIST("pRunIndexVx"), holderEvent.indexRun, vx);
        }
        if (const double vy{collision.posY()}; std::isfinite(vy)) {
          hrQaRun.fill(HIST("pRunIndexVy"), holderEvent.indexRun, vy);
        }
        hrQaRun.fill(HIST("pRunIndexVz"), holderEvent.indexRun, holderEvent.vz);
        if (const double multiplicity{collision.multZeqFT0A()}; std::isfinite(multiplicity)) {
          hrQaRun.fill(HIST("pRunIndexMultiplicityFt0a"), holderEvent.indexRun, multiplicity);
        }
        if (const double multiplicity{collision.multZeqFT0C()}; std::isfinite(multiplicity)) {
          hrQaRun.fill(HIST("pRunIndexMultiplicityFt0c"), holderEvent.indexRun, multiplicity);
        }
        if (const double centrality{collision.centNTPV()}; HolderEvent::isValidCentrality(centrality)) {
          hrQaRun.fill(HIST("pRunIndexCentralityNtpv"), holderEvent.indexRun, centrality);
        }
        if (const double centrality{collision.centFT0A()}; HolderEvent::isValidCentrality(centrality)) {
          hrQaRun.fill(HIST("pRunIndexCentralityFt0a"), holderEvent.indexRun, centrality);
        }
        if (const double centrality{collision.centFT0C()}; HolderEvent::isValidCentrality(centrality)) {
          hrQaRun.fill(HIST("pRunIndexCentralityFt0c"), holderEvent.indexRun, centrality);
        }
        if (const double centrality{collision.centFT0M()}; HolderEvent::isValidCentrality(centrality)) {
          hrQaRun.fill(HIST("pRunIndexCentralityFt0m"), holderEvent.indexRun, centrality);
        }
      }
    }

    if constexpr (DoInitTracks) {
      for (const auto& track : tracks) {
        initTrack<true, !DoSkipPileupCuts>(track);
      }
    }

    if constexpr (!DoSkipPileupCuts) {
      for (std::int32_t const& iChargeSpecies : std::views::iota(0, NEs<ChargeSpecies>)) {
        if (std::cmp_greater(holderEvent.nsGlobalTracks[iChargeSpecies], 0)) {
          for (std::int32_t const& iDcaAxis : std::views::iota(0, NEs<DcaAxis>)) {
            holderEvent.measuresDca[toI(DcaMeasure::Mean)][iDcaAxis][iChargeSpecies] /= holderEvent.nsGlobalTracks[iChargeSpecies];
            holderEvent.measuresDca[toI(DcaMeasure::Sigma)][iDcaAxis][iChargeSpecies] = std::sqrt(std::max({}, holderEvent.measuresDca[toI(DcaMeasure::Sigma)][iDcaAxis][iChargeSpecies] / holderEvent.nsGlobalTracks[iChargeSpecies] - std::pow(holderEvent.measuresDca[toI(DcaMeasure::Mean)][iDcaAxis][iChargeSpecies], 2.)));
          }
        }
      }

      if (cgAnalysis.cfgFlagQaRun.value) {
        fillQaRunByEventByChargeSpecies<ChargeSpecies::Plus>();
        fillQaRunByEventByChargeSpecies<ChargeSpecies::Minus>();
      }

      if (cgAnalysis.cfgFlagQaEvent.value) {
        hrQaEvent.fill(HIST("hNPvContributorsNGlobalTracks"), holderEvent.getNPvContributors(), holderEvent.getNGlobalTracks());
        if (std::cmp_greater(holderEvent.getNGlobalTracks(), 0)) {
          hrQaEvent.fill(HIST("hNGlobalTracks") + HIST(getName(DcaMeasure::Mean)) + HIST("Dca") + HIST(getName(DcaAxis::Xy)), holderEvent.getNGlobalTracks(), holderEvent.getMeasureDca<DcaMeasure::Mean, DcaAxis::Xy>());
          hrQaEvent.fill(HIST("hNGlobalTracks") + HIST(getName(DcaMeasure::Mean)) + HIST("Dca") + HIST(getName(DcaAxis::Z)), holderEvent.getNGlobalTracks(), holderEvent.getMeasureDca<DcaMeasure::Mean, DcaAxis::Z>());
        }
        hrQaEvent.fill(HIST("hNTofBetaNGlobalTracks"), holderEvent.getNTofBeta(), holderEvent.getNGlobalTracks());
      }

      if (!std::cmp_less(holderEvent.getNGlobalTracks() - holderEvent.getNPvContributors(), cgEvent.cfgCutsMaxNNotPvContributors.value.get(toI(Selection::Default)))) {
        return fillEventSelection<!DoSkipPileupCuts>(EventSelection::NPvContributors);
      }

      readCcdb<false>();

      if (cgAnalysis.cfgFlagQaEvent.value) {
        if (std::cmp_greater(holderEvent.getNGlobalTracks(), 0)) {
          hrQaEvent.fill(HIST("hNGlobalTracks") + HIST(getName(DcaMeasure::Mean)) + HIST("Dca") + HIST(getName(DcaAxis::Xy)) + HIST("_nPvContributorsCut"), holderEvent.getNGlobalTracks(), holderEvent.getMeasureDca<DcaMeasure::Mean, DcaAxis::Xy>());
          hrQaEvent.fill(HIST("hNGlobalTracks") + HIST(getName(DcaMeasure::Mean)) + HIST("Dca") + HIST(getName(DcaAxis::Z)) + HIST("_nPvContributorsCut"), holderEvent.getNGlobalTracks(), holderEvent.getMeasureDca<DcaMeasure::Mean, DcaAxis::Z>());
        }
        hrQaEvent.fill(HIST("hNTofBetaNGlobalTracks_nPvContributorsCut"), holderEvent.getNTofBeta(), holderEvent.getNGlobalTracks());
      }

      if (cgAnalysis.cfgFlagQaCentrality.value) {
        hrQaCentrality.fill(HIST("hCentralityMultiplicity"), holderEvent.centrality, collision.multNTracksPVetaHalf());
      }
    }

    return fillEventSelection<!DoSkipPileupCuts>(EventSelection::Good);
  }

  void processMc(const soa::Filtered<aod::JoinedMcCollisions>::iterator& mcCollision, const aod::McParticles& mcParticles, const soa::SmallGroups<aod::JoinedCollisionsWithMc>& collisions, const soa::Filtered<aod::JoinedTracksWithMc>& tracksUngrouped, const aod::McCollisions& mcCollisionsUngrouped, const aod::BCsWithTimestamps&)
  {
    if (std::cmp_less_equal(mcCollision.numRecoCollision(), 0)) {
      return;
    }

    const McEventSelection mcEventSelection{initMcEvent(mcCollision)};
    if (cgAnalysis.cfgFlagQaMc.value && (mcEventSelection == McEventSelection::Good || mcEventSelection == McEventSelection::NRecoCollisions)) {
      for (const auto& collision : collisions) {
        if (!collision.sel8()) {
          continue;
        }

        const auto& tracks{tracksUngrouped.sliceBy(psg.tracksPerCollision, collision.globalIndex())};

        if (initEvent<true, false>(collision, tracks) != EventSelection::Good) {
          continue;
        }

        fillQaMcPileup(mcCollision, collision, tracks, mcCollisionsUngrouped);
      }
    }

    if (mcEventSelection != McEventSelection::Good) {
      return;
    }

    for (const auto& collision : collisions) {
      if (!collision.sel8() || (static_cast<bool>(cgEvent.cfgFlagsCollisionMc.value.get(toI(CollisionFlagMc::Best))) && std::cmp_not_equal(collision.globalIndex(), mcCollision.bestCollisionIndex()))) {
        continue;
      }

      const std::int64_t globalIndexCollision{collision.globalIndex()};
      const auto& tracks{tracksUngrouped.sliceBy(psg.tracksPerCollision, globalIndexCollision)};

      const EventSelection eventSelection{initEvent<false, true>(collision, tracks)};
      if (holderMember.doStorageMiniTable && (eventSelection == EventSelection::Good || eventSelection == EventSelection::NPvContributors || (eventSelection == EventSelection::Bits && std::cmp_not_equal((cgEvent.cfgBitsSelection.value >> static_cast<std::uint32_t>(aod::evsel::kNoSameBunchPileup)) & std::uint64_t{1}, 0) && !collision.selection_bit(aod::evsel::kNoSameBunchPileup) && initEvent<true, true>(collision, tracks) == EventSelection::Good)) && (std::uniform_real_distribution<double>{}(holderMember.engineRandom)) * cgEvent.cfgFactorStorageMiniTable.value < 1.) {
        const bool flagNoSameBunchPileup{collision.selection_bit(aod::evsel::kNoSameBunchPileup)};
        readCcdb<false>();
        fillMiniTableMc<ParticleNumber::Charge>(mcParticles, tracksUngrouped, globalIndexCollision, flagNoSameBunchPileup);
        fillMiniTableMc<ParticleNumber::Kaon>(mcParticles, tracksUngrouped, globalIndexCollision, flagNoSameBunchPileup);
        fillMiniTableMc<ParticleNumber::Proton>(mcParticles, tracksUngrouped, globalIndexCollision, flagNoSameBunchPileup);
      }
      if (eventSelection != EventSelection::Good) {
        continue;
      }

      if (cgAnalysis.cfgFlagQaMc.value) {
        hrQaMc.fill(HIST("hCentralityVzMcDeltaVz"), holderEvent.centralityCalibration, holderMcEvent.vz, holderEvent.vz - holderMcEvent.vz);
      }

      if (cgAnalysis.cfgFlagQaTrack.value || cgAnalysis.cfgFlagQaDca.value || holderMember.doQaAcceptance || holderMember.doQaPhi || holderMember.doQaPid || cgAnalysis.cfgFlagQaMc.value || holderMember.doCalculationYield || holderMember.doCalculationPurity || holderMember.doCalculationFractionPrimary || isParticleNumberSelected()) {
        if (holderMember.doCalculationFluctuation) {
          holderMcEvent.numbers = {};
          holderMcEvent.numbersEff = {};
          holderEvent.indexSubgroup = std::uniform_int_distribution<std::int32_t>{{}, cgEvent.cfgNSubgroups.value - 1}(holderMember.engineRandom);
          initCalculationFluctuation();
        }
        if (holderMember.doStorageTinyTable) {
          holderDerivedData.clear();
        }

        for (const auto& mcParticle : mcParticles) {
          if (!initMcParticle(mcParticle)) {
            continue;
          }

          const auto& tracksMatched{tracksUngrouped.sliceBy(psg.tracksPerMcParticle, mcParticle.globalIndex())};

          if (holderMember.doQaAcceptance && mcParticle.isPhysicalPrimary()) {
            const double vz{cgEvent.cfgFlagMcCollisionVz.value ? holderMcEvent.vz : holderEvent.vz};
            if (holderMcParticle.eta * vz > 0. && std::abs(vz) > (cgEvent.cfgFlagMcCollisionVz.value ? cgEvent.cfgCutMaxAbsVzMc.value : cgEvent.cfgCutMaxAbsVz.value) - 1.) {
              std::array<bool, NEs<PidStrategy>> flagsPidStrategy{};
              for (const auto& track : tracksMatched) {
                if (std::cmp_not_equal(track.collisionId(), globalIndexCollision) || !setTrack<false>(track)) {
                  continue;
                }

                flagsPidStrategy[toI(PidStrategy::Tpc)] |= holderTrack.flagsPid[toI(Detector::Tpc)];
                flagsPidStrategy[toI(PidStrategy::TpcTof)] |= holderTrack.flagsPid[toI(Detector::Tpc)] && holderTrack.flagsPid[toI(Detector::Tof)];
              }

              fillQaAcceptanceByParticleSpeciesAll<DataMode::McMcParticle, ParticleSpeciesAll::Pion>(flagsPidStrategy);
              fillQaAcceptanceByParticleSpeciesAll<DataMode::McMcParticle, ParticleSpeciesAll::Kaon>(flagsPidStrategy);
              fillQaAcceptanceByParticleSpeciesAll<DataMode::McMcParticle, ParticleSpeciesAll::Proton>(flagsPidStrategy);
              fillQaAcceptanceByParticleSpeciesAll<DataMode::McMcParticle, ParticleSpeciesAll::All>(flagsPidStrategy);
            }
          }

          const std::int64_t nTracksMatched{cgAnalysis.cfgFlagQaMc.value || static_cast<bool>(cgTrack.cfgFlagsTrackMc.value.get(toI(TrackFlagMc::Single))) ? countTracksInCollision(tracksMatched, globalIndexCollision) : 0};
          if (cgAnalysis.cfgFlagQaMc.value && (!cgTrack.cfgFlagMcParticlePhysicalPrimary.value || mcParticle.isPhysicalPrimary())) {
            hrQaMc.fill(HIST("hCentralityNTracksPerMcParticle"), holderEvent.centralityCalibration, nTracksMatched);
          }

          if (mcParticle.isPhysicalPrimary()) {
            if (holderMember.doCalculationYield) {
              fillCalculationYieldByParticleSpecies<DataMode::McMcParticle, ParticleSpecies::Pion>();
              fillCalculationYieldByParticleSpecies<DataMode::McMcParticle, ParticleSpecies::Kaon>();
              fillCalculationYieldByParticleSpecies<DataMode::McMcParticle, ParticleSpecies::Proton>();
            }

            if (isParticleNumberSelected()) {
              calculateFluctuationByParticleNumber<DataMode::McMcParticle, ParticleNumber::Charge>();
              calculateFluctuationByParticleNumber<DataMode::McMcParticle, ParticleNumber::Kaon>();
              calculateFluctuationByParticleNumber<DataMode::McMcParticle, ParticleNumber::Proton>();
            }
          }

          if (static_cast<bool>(cgTrack.cfgFlagsTrackMc.value.get(toI(TrackFlagMc::Single))) && std::cmp_not_equal(nTracksMatched, 1)) {
            continue;
          }

          for (const auto& track : tracksMatched) {
            if (std::cmp_not_equal(track.collisionId(), globalIndexCollision) || !initTrack<false, false>(track)) {
              continue;
            }

            if (holderMember.doQaPhi && std::isfinite(holderTrack.phi)) {
              fillQaPhiByParticleSpeciesAll<DataMode::McTrack, ParticleSpeciesAll::Pion>();
              fillQaPhiByParticleSpeciesAll<DataMode::McTrack, ParticleSpeciesAll::Kaon>();
              fillQaPhiByParticleSpeciesAll<DataMode::McTrack, ParticleSpeciesAll::Proton>();
              fillQaPhiByParticleSpeciesAll<DataMode::McTrack, ParticleSpeciesAll::All>();
            }

            if (holderMember.doQaPid) {
              fillQaPidByParticleSpeciesAll<DataMode::McTrack, ParticleSpeciesAll::Pion>(track);
              fillQaPidByParticleSpeciesAll<DataMode::McTrack, ParticleSpeciesAll::Kaon>(track);
              fillQaPidByParticleSpeciesAll<DataMode::McTrack, ParticleSpeciesAll::Proton>(track);
              fillQaPidByParticleSpeciesAll<DataMode::McTrack, ParticleSpeciesAll::All>(track);
            }

            if (cgAnalysis.cfgFlagQaMc.value && (!cgTrack.cfgFlagMcParticlePhysicalPrimary.value || mcParticle.isPhysicalPrimary())) {
              hrQaMc.fill(HIST("hCentralityPtMcEtaMcDeltaPt"), holderEvent.centralityCalibration, holderMcParticle.pt, holderMcParticle.eta, holderTrack.pt - holderMcParticle.pt);
              hrQaMc.fill(HIST("hCentralityPtMcEtaMcDeltaEta"), holderEvent.centralityCalibration, holderMcParticle.pt, holderMcParticle.eta, holderTrack.eta - holderMcParticle.eta);
            }

            if (holderMember.doCalculationYield && (!cgTrack.cfgFlagMcParticlePhysicalPrimary.value || mcParticle.isPhysicalPrimary())) {
              fillCalculationYieldByParticleSpecies<DataMode::McTrack, ParticleSpecies::Pion>();
              fillCalculationYieldByParticleSpecies<DataMode::McTrack, ParticleSpecies::Kaon>();
              fillCalculationYieldByParticleSpecies<DataMode::McTrack, ParticleSpecies::Proton>();
            }

            if (holderMember.doCalculationPurity && (!cgTrack.cfgFlagMcParticlePhysicalPrimary.value || mcParticle.isPhysicalPrimary())) {
              fillCalculationPurityByParticleSpecies<ParticleSpecies::Pion>();
              fillCalculationPurityByParticleSpecies<ParticleSpecies::Kaon>();
              fillCalculationPurityByParticleSpecies<ParticleSpecies::Proton>();
            }

            if (holderMember.doCalculationFractionPrimary) {
              fillCalculationFractionPrimaryByParticleSpecies<ParticleSpecies::Pion>(mcParticle);
              fillCalculationFractionPrimaryByParticleSpecies<ParticleSpecies::Kaon>(mcParticle);
              fillCalculationFractionPrimaryByParticleSpecies<ParticleSpecies::Proton>(mcParticle);
            }

            if (isParticleNumberSelected() && (!cgTrack.cfgFlagMcParticlePhysicalPrimary.value || mcParticle.isPhysicalPrimary())) {
              calculateFluctuationByParticleNumber<DataMode::McTrack, ParticleNumber::Charge>();
              calculateFluctuationByParticleNumber<DataMode::McTrack, ParticleNumber::Kaon>();
              calculateFluctuationByParticleNumber<DataMode::McTrack, ParticleNumber::Proton>();
            }

            if (static_cast<bool>(cgTrack.cfgFlagsTrackMc.value.get(toI(TrackFlagMc::First)))) {
              break;
            }
          }
        }

        if (isParticleNumberSelected()) {
          fillCalculationFluctuationByParticleNumber<ParticleNumber::Charge>();
          fillCalculationFluctuationByParticleNumber<ParticleNumber::Kaon>();
          fillCalculationFluctuationByParticleNumber<ParticleNumber::Proton>();
        }
      }

      if (static_cast<bool>(cgEvent.cfgFlagsCollisionMc.value.get(toI(CollisionFlagMc::First)))) {
        break;
      }
    }
  }

  void processRaw(const soa::Filtered<aod::JoinedCollisions>::iterator& collision, const soa::Filtered<aod::JoinedTracks>& tracks, const aod::BCsWithTimestamps&)
  {
    if (!collision.sel8()) {
      return;
    }

    const EventSelection eventSelection{initEvent<false, true>(collision, tracks)};
    if (holderMember.doStorageMiniTable && (eventSelection == EventSelection::Good || eventSelection == EventSelection::NPvContributors || (eventSelection == EventSelection::Bits && std::cmp_not_equal((cgEvent.cfgBitsSelection.value >> static_cast<std::uint32_t>(aod::evsel::kNoSameBunchPileup)) & std::uint64_t{1}, 0) && !collision.selection_bit(aod::evsel::kNoSameBunchPileup) && initEvent<true, true>(collision, tracks) == EventSelection::Good)) && (std::uniform_real_distribution<double>{}(holderMember.engineRandom)) * cgEvent.cfgFactorStorageMiniTable.value < 1.) {
      const bool flagNoSameBunchPileup{collision.selection_bit(aod::evsel::kNoSameBunchPileup)};
      readCcdb<false>();
      fillMiniTableRaw<ParticleNumber::Charge>(tracks, flagNoSameBunchPileup);
      fillMiniTableRaw<ParticleNumber::Kaon>(tracks, flagNoSameBunchPileup);
      fillMiniTableRaw<ParticleNumber::Proton>(tracks, flagNoSameBunchPileup);
    }
    if (eventSelection != EventSelection::Good) {
      return;
    }

    if (!cgAnalysis.cfgFlagQaTrack.value && !cgAnalysis.cfgFlagQaDca.value && !holderMember.doQaAcceptance && !holderMember.doQaPhi && !holderMember.doQaPid && !holderMember.doCalculationYield && !isParticleNumberSelected()) {
      return;
    }

    if (holderMember.doCalculationFluctuation) {
      holderEvent.indexSubgroup = std::uniform_int_distribution<std::int32_t>{{}, cgEvent.cfgNSubgroups.value - 1}(holderMember.engineRandom);
      initCalculationFluctuation();
    }
    if (holderMember.doStorageTinyTable) {
      holderDerivedData.clear();
    }

    for (const auto& track : tracks) {
      if (!initTrack<false, false>(track)) {
        continue;
      }

      if (holderMember.doQaAcceptance && holderTrack.eta * holderEvent.vz > 0. && std::abs(holderEvent.vz) > cgEvent.cfgCutMaxAbsVz.value - 1.) {
        fillQaAcceptanceByParticleSpeciesAll<DataMode::RawTrack, ParticleSpeciesAll::Pion>();
        fillQaAcceptanceByParticleSpeciesAll<DataMode::RawTrack, ParticleSpeciesAll::Kaon>();
        fillQaAcceptanceByParticleSpeciesAll<DataMode::RawTrack, ParticleSpeciesAll::Proton>();
        fillQaAcceptanceByParticleSpeciesAll<DataMode::RawTrack, ParticleSpeciesAll::All>();
      }

      if (holderMember.doQaPhi && std::isfinite(holderTrack.phi)) {
        fillQaPhiByParticleSpeciesAll<DataMode::RawTrack, ParticleSpeciesAll::Pion>();
        fillQaPhiByParticleSpeciesAll<DataMode::RawTrack, ParticleSpeciesAll::Kaon>();
        fillQaPhiByParticleSpeciesAll<DataMode::RawTrack, ParticleSpeciesAll::Proton>();
        fillQaPhiByParticleSpeciesAll<DataMode::RawTrack, ParticleSpeciesAll::All>();
      }

      if (holderMember.doQaPid) {
        fillQaPidByParticleSpeciesAll<DataMode::RawTrack, ParticleSpeciesAll::Pion>(track);
        fillQaPidByParticleSpeciesAll<DataMode::RawTrack, ParticleSpeciesAll::Kaon>(track);
        fillQaPidByParticleSpeciesAll<DataMode::RawTrack, ParticleSpeciesAll::Proton>(track);
        fillQaPidByParticleSpeciesAll<DataMode::RawTrack, ParticleSpeciesAll::All>(track);
      }

      if (holderMember.doCalculationYield) {
        fillCalculationYieldByParticleSpecies<DataMode::RawTrack, ParticleSpecies::Pion>();
        fillCalculationYieldByParticleSpecies<DataMode::RawTrack, ParticleSpecies::Kaon>();
        fillCalculationYieldByParticleSpecies<DataMode::RawTrack, ParticleSpecies::Proton>();
      }

      if (isParticleNumberSelected()) {
        calculateFluctuationByParticleNumber<DataMode::RawTrack, ParticleNumber::Charge>();
        calculateFluctuationByParticleNumber<DataMode::RawTrack, ParticleNumber::Kaon>();
        calculateFluctuationByParticleNumber<DataMode::RawTrack, ParticleNumber::Proton>();
      }
    }

    if (isParticleNumberSelected()) {
      fillCalculationFluctuationByParticleNumber<ParticleNumber::Charge>();
      fillCalculationFluctuationByParticleNumber<ParticleNumber::Kaon>();
      fillCalculationFluctuationByParticleNumber<ParticleNumber::Proton>();
    }
  }

  PROCESS_SWITCH_FULL(PartNumFluc, processMc, ProcessMc, "Flag of processing MC data", {});
  PROCESS_SWITCH_FULL(PartNumFluc, processRaw, ProcessRaw, "Flag of processing raw data", true);
};

WorkflowSpec defineDataProcessing(const ConfigContext& configContext)
{
  return WorkflowSpec{adaptAnalysisTask<PartNumFluc>(configContext)};
}
