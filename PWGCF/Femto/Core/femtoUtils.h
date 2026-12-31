// Copyright 2019-2022 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

/// \file femtoUtils.h
/// \brief Collision selection
/// \author Anton Riedel, TU München, anton.riedel@cern.ch

#ifndef PWGCF_FEMTO_CORE_FEMTOUTILS_H_
#define PWGCF_FEMTO_CORE_FEMTOUTILS_H_

#include "PWGCF/Femto/Core/modes.h"

#include "Common/Core/RecoDecay.h"
#include "Common/Core/TableHelper.h"

#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>

#include <TPDGCode.h>

#include <algorithm>
#include <cmath>
#include <concepts>
#include <cstdint>
#include <limits>
#include <optional>
#include <tuple>
#include <type_traits>
#include <unordered_map>
#include <utility>

namespace o2::analysis::femto
{
namespace utils
{

/// the key type is taken from the map only, so e.g. an int32_t index column can be looked up in a map with int64_t keys
template <typename T1, typename T2>
inline std::optional<T2> getIndex(const std::type_identity_t<T1>& index, const std::unordered_map<T1, T2>& map)
{
  auto it = map.find(index);
  if (it != map.end()) {
    return it->second;
  }
  return std::nullopt;
}

/// Fill a per-particle histogram manager's fill<mode>(part, args...). args is forwarded via std::apply
/// need for uniform interface in the pair and triplet process helpers
template <modes::Mode mode, typename Manager, typename Part, typename Tuple = std::tuple<>>
void fillParticleHist(Manager& manager, Part const& part, Tuple const& args = {})
{
  std::apply([&](auto const&... a) { manager.template fill<mode>(part, a...); }, args);
}

/// require a V0 (lambda/k0short) row with a CosPa column -- used to gate derived-to-derived
/// re-writes of the fraction-extraction tables (FLambdaFrac/FK0shortFrac) to only the input
/// variants that actually carry them (e.g. the WithFitVars task-level process functions)
template <typename T>
concept HasCosPa = requires(T t) { t.cosPa(); };

/// require a cascade (xi/omega) row with a CascadeCosPa column -- same purpose as HasCosPa
/// above, but for the FXiFrac/FOmegaFrac re-writes
template <typename T>
concept HasCascadeCosPa = requires(T t) { t.cascadeCosPa(); };

/// require a track row with DCA (xy and z) columns -- i.e. joined with FTrackDcas
template <typename T>
concept HasDca = requires(T t) { t.dcaXY(); t.dcaZ(); };

/// require a track row with ITS PID columns -- checking one species (pion) is enough
/// since all seven (El/Pi/Ka/Pr/De/Tr/He) always come from the same upstream join
template <typename T>
concept HasItsNSigma = requires(T t) { t.itsNSigmaPi(); };

/// Translate a global daughter index into a row of the current track table frame.
/// Aborts if the index does not fall inside the frame, which would otherwise
/// silently produce an out-of-range iterator.
template <typename T>
int64_t daughterRow(int64_t daughterId, T const& trackTable)
{
  const int64_t row = daughterId - trackTable.offset();
  if (daughterId < 0 || row < 0 || row >= static_cast<int64_t>(trackTable.size())) {
    LOG(fatal) << "Daughter index " << daughterId << " out of range for track table (offset "
               << trackTable.offset() << ", size " << trackTable.size() << "). Breaking...";
  }
  return row;
}

/// require a two-body particle joined with its decay table (V0s, D0s): rest frame angles of the
/// positive daughter and the indices of both daughters in the daughter table. The three-body decay
/// table of the Lc has no positive/negative daughter and does not qualify
template <typename T>
concept HasTwoBodyDecay = requires(T t) { t.thetaStar(); t.posDaughterId(); t.negDaughterId(); };

/// require a two-body particle with its daughters stored as tracks (two-track resonances): indices
/// of both daughters in the track table
template <typename T>
concept HasDaughterTracks = requires(T t) { t.posDauId(); t.negDauId(); };

/// require a row joined with its mc label
template <typename T>
concept HasMcLabel = requires(T t) { t.has_fMcParticle(); t.fMcParticleId(); };

/// positive and negative daughter rows of a two-body particle, looked up in daughterTable: the
/// daughter table for particles with a decay table (HasTwoBodyDecay), the track table for particles
/// with daughter tracks (HasDaughterTracks)
template <typename T1, typename T2>
  requires(HasTwoBodyDecay<T1> || HasDaughterTracks<T1>)
auto twoBodyDaughters(T1 const& particle, T2 const& daughterTable)
{
  if constexpr (HasTwoBodyDecay<T1>) {
    return std::pair{daughterTable.rawIteratorAt(daughterRow(particle.posDaughterId(), daughterTable)),
                     daughterTable.rawIteratorAt(daughterRow(particle.negDaughterId(), daughterTable))};
  } else {
    return std::pair{daughterTable.rawIteratorAt(daughterRow(particle.posDauId(), daughterTable)),
                     daughterTable.rawIteratorAt(daughterRow(particle.negDauId(), daughterTable))};
  }
}

template <typename T>
float itsSignal(T const& track)
{
  // ITS cluster sizes are stored with 4 bits per layer
  constexpr unsigned NumLayers = 7U;
  constexpr unsigned BitsPerLayer = 4U;
  constexpr uint32_t LayerMask = 0xFU;
  const uint32_t clsizeflag = track.itsClusterSizes();
  uint32_t sumClusterSizes = 0U;
  for (unsigned layer = 0U; layer < NumLayers; layer++) {
    sumClusterSizes += (clsizeflag >> (layer * BitsPerLayer)) & LayerMask;
  }
  double cosLambda = 1. / std::cosh(track.eta());
  double signal = (static_cast<double>(sumClusterSizes) / NumLayers) * cosLambda;
  return static_cast<float>(signal);
};

// Delta(1232) baryons: no kXxx enum entry exists for these in TPDGCode.h (only the raw codes used
// internally by TDatabasePDG's particle-table construction) and no mass constant exists in
// PhysicsConstants.h either, so both the codes and the mass are hardcoded here, same as kRho770_0/
// kRho770Plus below.
constexpr int DeltaMinus1232 = 1114;
constexpr int Delta01232 = 2114;
constexpr int DeltaPlus1232 = 2214;
constexpr int DeltaPlusPlus1232 = 2224;

// Xi(1530) baryons: same situation as Delta(1232) above -- no enum entry and no mass constant
// exists anywhere in O2, so both are hardcoded here.
constexpr int Xi01530 = 3324;
constexpr int XiMinus1530 = 3314;

// Sigma(1385) baryons: same situation as Delta(1232)/Xi(1530) above -- no enum entry and no
// mass constant exists anywhere in O2, so both are hardcoded here.
constexpr int SigmaMinus1385 = 3114;
constexpr int Sigma01385 = 3214;
constexpr int SigmaPlus1385 = 3224;

inline double getPdgMass(int pdgCode)
{
  // use this function instead of TDatabasePDG to return masses defined in the PhysicsConstants.h header
  // this approach saves a lot of memory and important partilces like deuteron are missing in TDatabasePDG anyway
  double mass = 0.;
  // add new particles if necessary here
  switch (std::abs(pdgCode)) {
    case kPiPlus:
      mass = o2::constants::physics::MassPiPlus;
      break;
    case kKPlus:
      mass = o2::constants::physics::MassKPlus;
      break;
    case kK0Short:
      mass = o2::constants::physics::MassK0Short;
      break;
    case kProton:
      mass = o2::constants::physics::MassProton;
      break;
    case kLambda0:
      mass = o2::constants::physics::MassLambda;
      break;
    case o2::constants::physics::Pdg::kPhi:
      mass = o2::constants::physics::MassPhi;
      break;
    case kRho770_0:
      mass = 0.77526; // not defined in O2?
      break;
    case kRho770Plus:
      mass = 0.77511; // not defined in O2?
      break;
    case o2::constants::physics::Pdg::kK0Star892:
      mass = o2::constants::physics::MassK0Star892;
      break;
    case o2::constants::physics::Pdg::kKPlusStar892:
      mass = o2::constants::physics::MassKPlusStar892;
      break;
    case o2::constants::physics::Pdg::kOmega:
      mass = o2::constants::physics::MassOmega;
      break;
    case o2::constants::physics::Pdg::kLambdaCPlus:
      mass = o2::constants::physics::MassLambdaCPlus;
      break;
    case o2::constants::physics::Pdg::kD0:
      mass = o2::constants::physics::MassD0;
      break;
    case o2::constants::physics::Pdg::kDeuteron:
      mass = o2::constants::physics::MassDeuteron;
      break;
    case o2::constants::physics::Pdg::kTriton:
      mass = o2::constants::physics::MassTriton;
      break;
    case o2::constants::physics::Pdg::kHelium3:
      mass = o2::constants::physics::MassHelium3;
      break;
    case kSigmaMinus:
      mass = o2::constants::physics::MassSigmaMinus;
      break;
    case kSigmaPlus:
      mass = o2::constants::physics::MassSigmaPlus;
      break;
    case kSigma0:
      mass = o2::constants::physics::MassSigma0;
      break;
    case kXiMinus:
      mass = o2::constants::physics::MassXiMinus;
      break;
    case o2::constants::physics::Pdg::kXi0:
      mass = o2::constants::physics::MassXi0;
      break;
    case kOmegaMinus:
      mass = o2::constants::physics::MassOmegaMinus;
      break;
    case kPi0:
      mass = o2::constants::physics::MassPi0;
      break;
    case o2::constants::physics::kEta:
      mass = o2::constants::physics::MassEta;
      break;
    case kNeutron:
      mass = o2::constants::physics::MassNeutron;
      break;
    case kK0:
      mass = o2::constants::physics::MassK0;
      break;
    case kLambda1520:
      mass = o2::constants::physics::MassLambda1520;
      break;
    case kDown:
      mass = o2::constants::physics::MassDown;
      break;
    case kUp:
      mass = o2::constants::physics::MassUp;
      break;
    case kStrange:
      mass = o2::constants::physics::MassStrange;
      break;
    case kCharm:
      mass = o2::constants::physics::MassCharm;
      break;
    case kBottom:
      mass = o2::constants::physics::MassBottom;
      break;
    case kTop:
      mass = o2::constants::physics::MassTop;
      break;
    case kGluon:
      mass = o2::constants::physics::MassGluon;
      break;
    case kElectron:
      mass = o2::constants::physics::MassElectron;
      break;
    case DeltaMinus1232:
    case Delta01232:
    case DeltaPlus1232:
    case DeltaPlusPlus1232:
      mass = 1.232; // not defined in O2?
      break;
    case Xi01530:
    case XiMinus1530:
      mass = 1.532; // not defined in O2?
      break;
    case SigmaMinus1385:
    case Sigma01385:
    case SigmaPlus1385:
      mass = 1.3837; // not defined in O2?
      break;
    default:
      LOG(warn) << "PDG code " << pdgCode << " is not suppored. Return 0... ";
  }
  return mass;
}

template <typename T>
concept HasQvectors = requires(T col) {
  col.qvecFT0CReVec();
  col.qvecFT0CImVec();
  col.sumAmplFT0C();
  col.qvecFT0AReVec();
  col.qvecFT0AImVec();
  col.sumAmplFT0A();
};

template <typename T>
concept HasEventShapeRow = requires(T row) {
  row.qvec();
  row.eventPlaneAngle();
};

/// accepts either a row/iterator or a table (Filtered<Join<...>> etc.)
template <typename T>
concept HasEventShape = HasEventShapeRow<std::decay_t<T>> || (requires { typename std::decay_t<T>::iterator; } && HasEventShapeRow<typename std::decay_t<T>::iterator>);

/// mc label of a particle reconstructed from two labelled particles (e.g. the daughters of a resonance): the row in
/// FMcParticles of their common mother, -1 if they have none. Every generated particle has a single row, so the same
/// row means the same mother.
/// TMcParticles: FMcParticles
template <typename T1, typename T2, typename T3>
int64_t commonMcMother(T2 const& particle1, T3 const& particle2)
{
  if (!particle1.has_fMcParticle() || !particle2.has_fMcParticle()) {
    return -1;
  }
  auto mcParticle1 = particle1.template fMcParticle_as<T1>();
  auto mcParticle2 = particle2.template fMcParticle_as<T1>();
  if (!mcParticle1.has_fMcMother() || !mcParticle2.has_fMcMother() || mcParticle1.fMcMotherId() != mcParticle2.fMcMotherId()) {
    return -1;
  }
  return mcParticle1.fMcMotherId();
}

/// Azimuth of the momentum of a charged particle at the primary vertex, from its azimuth at the decay vertex.
/// The decay vertex (xDecay, yDecay) has to be given relative to the primary vertex. In a solenoidal field the transverse
/// trajectory is a circle through both points, and the tangents at the two ends of a chord make the same angle with it:
/// phiPV = 2*phiChord - phiDecay (independent of polarity).
inline float phiAtPrimaryVertex(float phiDecay, float xDecay, float yDecay)
{
  if (std::abs(xDecay) < o2::constants::math::Epsilon && std::abs(yDecay) < o2::constants::math::Epsilon) {
    return phiDecay;
  }
  return RecoDecay::constrainAngle(2.f * std::atan2(yDecay, xDecay) - phiDecay);
}

/// Azimuth of the momentum at the decay vertex, from the azimuth at the primary vertex stored in the femto tables.
/// The chord relation of phiAtPrimaryVertex is its own inverse, so this is the same transformation; it is used to
/// recover the direction of the mother at its decay vertex, in which the decay angles of the daughters are defined.
inline float phiAtDecayVertex(float phiPrimary, float xDecay, float yDecay)
{
  return phiAtPrimaryVertex(phiPrimary, xDecay, yDecay);
}

/// Recalculate the pT of a kink mother from its direction and the charged daughter momentum
inline float calcPtnew(float pxMother, float pyMother, float pzMother, float pxDaughter, float pyDaughter, float pzDaughter,
                       float massMother, float massChargedDaughter, float massNeutralDaughter)
{
  float almost0 = 1e-6f;
  const float massPion = massChargedDaughter;
  const float massNeutron = massNeutralDaughter;
  const float massSigmaMinus = massMother;

  // Calculate mother momentum and direction versor
  float pMother = std::sqrt(pxMother * pxMother + pyMother * pyMother + pzMother * pzMother);
  if (pMother < almost0) {
    return -999.f;
  }

  float versorX = pxMother / pMother;
  float versorY = pyMother / pMother;
  float versorZ = pzMother / pMother;

  // Calculate daughter energy
  float ePi = std::sqrt(massPion * massPion + pxDaughter * pxDaughter + pyDaughter * pyDaughter + pzDaughter * pzDaughter);

  // Scalar product of versor with daughter momentum
  float scalarProduct = versorX * pxDaughter + versorY * pyDaughter + versorZ * pzDaughter;

  // Solve quadratic equation for momentum magnitude
  float k = massSigmaMinus * massSigmaMinus + massPion * massPion - massNeutron * massNeutron;
  float a = 4.f * (ePi * ePi - scalarProduct * scalarProduct);
  float b = -4.f * scalarProduct * k;
  float c = 4.f * ePi * ePi * massSigmaMinus * massSigmaMinus - k * k;

  if (std::abs(a) < almost0) {
    return -999.f;
  }

  float d = b * b - 4.f * a * c;
  if (d < 0.f) {
    return -999.f;
  }

  float sqrtD = std::sqrt(d);
  float p1 = (-b + sqrtD) / (2.f * a);
  float p2 = (-b - sqrtD) / (2.f * a);

  // Pick physical solution: prefer P2 if positive, otherwise P1
  if (p2 < 0.f && p1 < 0.f) {
    return -999.f;
  }
  if (p2 < 0.f) {
    return p1;
  }

  // Choose solution closest to original momentum
  float p1Diff = std::abs(p1 - pMother);
  float p2Diff = std::abs(p2 - pMother);
  float p = (p1Diff < p2Diff) ? p1 : p2;

  // Calculate pT from recalibrated momentum
  float pxS = versorX * p;
  float pyS = versorY * p;
  return std::sqrt(pxS * pxS + pyS * pyS);
}

inline bool enableTable(const char* tableName, int userSetting, o2::framework::InitContext& initContext)
{
  if (userSetting == 1) {
    LOG(info) << "Enabled femto table (forced on): " << tableName;
    return true;
  }
  if (userSetting == 0) {
    LOG(info) << "Disabled femto table (forced off): " << tableName;
    return false;
  }
  bool required = o2::common::core::isTableRequiredInWorkflow(initContext, tableName);
  if (required) {
    LOG(info) << "Enabled femto table (auto): " << tableName;
  }
  return required;
}

// template <typename T>
// using HasMass = decltype(std::declval<T&>().mass());
//
// template <typename T>
// using HasSign = decltype(std::declval<T&>().sign());

template <typename T>
concept HasMass = requires(T t) {
  { t.mass() } -> std::convertible_to<float>; // or double, whatever mass() returns
};

template <typename T>
inline int signum(T x)
{
  return (T(0) < x) - (x < T(0));
}

template <typename T>
T binLinear(float value, float lo, float hi, float step)
{
  float v = std::clamp(value, lo, hi);
  auto idx = static_cast<int64_t>(std::round((v - lo) / step));
  auto maxIdx = static_cast<int64_t>(std::numeric_limits<T>::max()) - static_cast<int64_t>(std::numeric_limits<T>::min());
  idx = std::clamp(idx, static_cast<int64_t>(0), maxIdx);
  return static_cast<T>(idx + std::numeric_limits<T>::min());
}

template <typename T>
float unBinLinear(T binned, float lo, float step)
{
  auto idx = static_cast<int64_t>(binned) - static_cast<int64_t>(std::numeric_limits<T>::min());
  return lo + static_cast<float>(idx) * step;
}

template <typename T>
T binLogSigned(float signedValue, float magMin, float magMax)
{
  static_assert(std::is_unsigned_v<T>, "binLogSigned requires an unsigned storage type");
  constexpr uint64_t TotalBits = sizeof(T) * 8;
  constexpr uint64_t HalfLevels = uint64_t{1} << (TotalBits - 1);
  const uint64_t sign = (signedValue < 0.f) ? uint64_t{1} : uint64_t{0};
  const float mag = std::clamp(std::fabs(signedValue), magMin, magMax);
  const float logLo = std::log(magMin);
  const float logHi = std::log(magMax);
  const float step = (logHi - logLo) / static_cast<float>(HalfLevels - 1);
  auto idx = static_cast<int64_t>(std::round((std::log(mag) - logLo) / step));
  idx = std::clamp(idx, int64_t{0}, static_cast<int64_t>(HalfLevels - 1));
  return static_cast<T>((sign << (TotalBits - 1)) | static_cast<uint64_t>(idx));
}

template <typename T>
float unBinLogSigned(T binned, float magMin, float magMax)
{
  static_assert(std::is_unsigned_v<T>, "unBinLogSigned requires an unsigned storage type");
  constexpr uint64_t TotalBits = sizeof(T) * 8;
  constexpr uint64_t HalfLevels = uint64_t{1} << (TotalBits - 1);
  constexpr T SignMask = static_cast<T>(uint64_t{1} << (TotalBits - 1));
  constexpr T MagMask = static_cast<T>(SignMask - 1);
  const float sign = (binned & SignMask) ? -1.f : 1.f;
  const auto idx = static_cast<uint64_t>(binned & MagMask);
  const float logLo = std::log(magMin);
  const float logHi = std::log(magMax);
  const float step = (logHi - logLo) / static_cast<float>(HalfLevels - 1);
  return sign * std::exp(logLo + static_cast<float>(idx) * step);
}

template <typename T>
int unBinSign(T binned)
{
  static_assert(std::is_unsigned_v<T>, "unBinSign requires an unsigned storage type");
  constexpr uint64_t TotalBits = sizeof(T) * 8;
  constexpr T SignMask = static_cast<T>(uint64_t{1} << (TotalBits - 1));
  return (binned & SignMask) ? -1 : 1;
}

template <typename T>
T binLogUnsigned(float value, float magMin, float magMax)
{
  static_assert(std::is_unsigned_v<T>, "binLogUnsigned requires an unsigned storage type");
  constexpr uint64_t TotalBits = sizeof(T) * 8;
  constexpr uint64_t Levels = uint64_t{1} << TotalBits; // number of representable values, e.g. 65536 for uint16_t
  float mag = std::clamp(value, magMin, magMax);
  float logLo = std::log(magMin);
  float logHi = std::log(magMax);
  float step = (logHi - logLo) / static_cast<float>(Levels - 1);
  auto idx = static_cast<uint64_t>(std::round((std::log(mag) - logLo) / step));
  idx = std::clamp(idx, uint64_t{0}, Levels - 1);
  return static_cast<T>(idx);
}

template <typename T>
float unBinLogUnsigned(T binned, float magMin, float magMax)
{
  constexpr uint64_t TotalBits = sizeof(T) * 8;
  constexpr uint64_t Levels = uint64_t{1} << TotalBits;
  uint64_t idx = binned;
  float logLo = std::log(magMin);
  float logHi = std::log(magMax);
  float step = (logHi - logLo) / static_cast<float>(Levels - 1);
  float mag = std::exp(logLo + static_cast<float>(idx) * step);
  return mag;
}

// ---------------------------------------------------------------------------
// purity/fraction packing: up to 4 species' log-binned nSigma values (see
// binLogSigned<uint16_t>) packed bitwise into a single int64_t column. Slot
// assignment (which species occupies which of the 4 slots) is decided at
// producer init time from which requirePidXxx flags are active, and exposed
// via a self-documenting histogram -- these functions only do the fixed-slot
// bit shifting, nothing species-specific.
// ---------------------------------------------------------------------------

constexpr int PurityNSlots = 4;

/// pack 4 already-binned uint16_t codes (one per slot) into a single int64_t
inline int64_t packPurity4(uint16_t slot0, uint16_t slot1, uint16_t slot2, uint16_t slot3)
{
  // pack in unsigned arithmetic, then reinterpret as the int64_t column type
  return static_cast<int64_t>((static_cast<uint64_t>(slot0) << 48U) |
                              (static_cast<uint64_t>(slot1) << 32U) |
                              (static_cast<uint64_t>(slot2) << 16U) |
                              static_cast<uint64_t>(slot3));
}

/// extract the raw uint16_t code of one of the 4 slots (0..3) from a packed int64_t
inline uint16_t unpackPurity4(int64_t packed, int slot)
{
  const auto bits = static_cast<uint64_t>(packed);
  switch (slot) {
    case 0:
      return static_cast<uint16_t>((bits >> 48U) & 0xFFFFU);
    case 1:
      return static_cast<uint16_t>((bits >> 32U) & 0xFFFFU);
    case 2:
      return static_cast<uint16_t>((bits >> 16U) & 0xFFFFU);
    case 3:
      return static_cast<uint16_t>(bits & 0xFFFFU);
    default:
      LOG(fatal) << "unpackPurity4: invalid slot " << slot << " (must be 0-3). Breaking...";
      return 0;
  }
}

/// pack 4 raw signed nSigma values (one per slot, unused slots pass 0) directly into a packed int64_t
inline int64_t packPurityNSigma4(float nSigma0, float nSigma1, float nSigma2, float nSigma3, float magMin, float magMax)
{
  return packPurity4(binLogSigned<uint16_t>(nSigma0, magMin, magMax),
                     binLogSigned<uint16_t>(nSigma1, magMin, magMax),
                     binLogSigned<uint16_t>(nSigma2, magMin, magMax),
                     binLogSigned<uint16_t>(nSigma3, magMin, magMax));
}

/// unpack the nSigma value of one of the 4 slots (0..3) from a packed int64_t
inline float unpackPurityNSigma4(int64_t packed, int slot, float magMin, float magMax)
{
  return unBinLogSigned<uint16_t>(unpackPurity4(packed, slot), magMin, magMax);
}

}; // namespace utils
}; // namespace o2::analysis::femto
//
#endif // PWGCF_FEMTO_CORE_FEMTOUTILS_H_
