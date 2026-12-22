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

/// \file modes.h
/// \brief common modes
/// \author anton.riedel@tum.de, TU München, anton.riedel@tum.de

#ifndef PWGCF_FEMTO_CORE_MODES_H_
#define PWGCF_FEMTO_CORE_MODES_H_

#include "PWGCF/Femto/Core/dataTypes.h"

#include <cstdint>
#include <type_traits>

namespace o2::analysis::femto::modes
{

template <typename Enum>
constexpr std::underlying_type_t<Enum> bit(uint64_t n)
{
  using U = std::underlying_type_t<Enum>;
  return static_cast<U>(U{1} << n);
}

// check if flag is set
template <typename T>
constexpr bool isFlagSet(T value, T flag)
{
  using U = std::underlying_type_t<T>;
  return (static_cast<U>(value) & static_cast<U>(flag)) != 0;
}

// check if flag is equal
template <typename T>
constexpr bool isEqual(T lhs, T rhs)
{
  using U = std::underlying_type_t<T>;
  return static_cast<U>(lhs) == static_cast<U>(rhs);
}

enum class Mode : uint32_t {
  kReco = bit<Mode>(0),
  kQa = bit<Mode>(1),
  kMc = bit<Mode>(2),
  kSe = bit<Mode>(3),
  kMe = bit<Mode>(4),
  kFitVars = bit<Mode>(5), // purity/fraction histograms (tracks: packed nSigma tables; V0s: cpa) -- gates booking at init time
  kReco_Qa = kReco | kQa,
  kReco_Mc = kReco | kMc,
  kReco_Qa_Mc = kReco | kQa | kMc,
  kReco_Qa_FitVars = kReco | kQa | kFitVars,
  kReco_Qa_Mc_FitVars = kReco | kQa | kMc | kFitVars,
  kSe_Reco = kSe | kReco,
  kMe_Reco = kMe | kReco,
  kSe_Reco_Mc = kSe | kReco | kMc,
  kMe_Reco_Mc = kMe | kReco | kMc,
  kSe_Mc = kSe | kMc,
  kMe_Mc = kMe | kMc,
  kSe_Reco_FitVars = kSe | kReco | kFitVars,
  kMe_Reco_FitVars = kMe | kReco | kFitVars,
  kSe_Reco_Mc_FitVars = kSe | kReco | kMc | kFitVars,
  kMe_Reco_Mc_FitVars = kMe | kReco | kMc | kFitVars,
};

enum class System : uint32_t {
  kPP = bit<System>(0),
  kPbPb = bit<System>(1),
  kMC = bit<System>(2),
  kRun3 = bit<System>(3),
  kRun2 = bit<System>(4),
  kPP_Run3 = kPP | kRun3,
  kPP_Run3_MC = kPP | kRun3 | kMC,
  kPP_Run2 = kPP | kRun2,
  kPbPb_Run3 = kPbPb | kRun3,
  kPbPb_Run3_MC = kPbPb | kRun3 | kMC,
  kPbPb_Run2 = kPbPb | kRun2,
};

enum class MomentumType : o2::analysis::femto::datatypes::MomentumType {
  kPt = 0,    // transverse momentum
  kPAtPv = 1, // momentum at primary vertex
  kPTpc = 2,  // momentum at inner wall of tpc
};

/// axis title for the momentum used on the x axis of PID histograms
constexpr const char* momentumTypeToAxisTitle(MomentumType type)
{
  switch (type) {
    case MomentumType::kPt:
      return "p_{T} (GeV/#it{c})";
    case MomentumType::kPAtPv:
      return "p (GeV/#it{c})";
    case MomentumType::kPTpc:
      return "p_{TPC} (GeV/#it{c})";
    default:
      return "p (GeV/#it{c})";
  }
}

enum class TransverseMassType : o2::analysis::femto::datatypes::TransverseMassType {
  kAveragePdgMass = 0,
  kReducedPdgMass = 1,
  kMt4Vector = 2
};

enum class Particle : o2::analysis::femto::datatypes::ParticleType {
  mcParticle = 0,
  kTrack = 1,
  kTwoTrackResonance = 2,
  kV0 = 3,
  kKink = 4,
  kCascade = 5,
  kCharmHadron = 6,
  kTwoPhotonResonance = 7,
  kTwoTrackTwoPhotonResonance = 8,
  kSigma0 = 9,
};

enum class McOrigin : o2::analysis::femto::datatypes::McOriginType {
  kNoMcParticle = 0,       // no associated mc particle, normally indicated by wrongly reconstructed particle
  kFromWrongCollision = 1, // particle originates from the wrong collision or a collision which was wrongly reconstructed (like a split vertex)
  kPhysicalPrimary = 2,    // primary particle
  kFromSecondaryDecay = 3, // particle from secondary decay
  kFromMaterial = 4,       // particle originates from material
  kMissidentified = 5,     // particle was kMissidentified (also know as fake)
  kPrompt = 6,             // charm hadron produced promptly (from a c quark), or a short-lived resonance not from a weak decay
  kNonPrompt = 7,          // charm hadron from a beauty decay, or a short-lived resonance from a charm or beauty decay
  kMcOriginLast = 8
  // kFromFakeRecoCollision,
  // kFromUnkown
};

constexpr const char* mcOriginToString(McOrigin origin)
{
  switch (origin) {
    case McOrigin::kNoMcParticle:
      return "NoMcParticle";
    case McOrigin::kFromWrongCollision:
      return "FromWrongCollision";
    case McOrigin::kPhysicalPrimary:
      return "PhysicalPrimary";
    case McOrigin::kFromSecondaryDecay:
      return "FromSecondaryDecay";
    case McOrigin::kFromMaterial:
      return "FromMaterial";
    case McOrigin::kMissidentified:
      return "Missidentified";
    case McOrigin::kPrompt:
      return "Prompt";
    case McOrigin::kNonPrompt:
      return "NonPrompt";
    default:
      return "UnknownMcOrigin";
  }
}

enum class Track : o2::analysis::femto::datatypes::TrackType {
  kTrack,
  kV0Daughter,
  kCascadeBachelor,
  kResonanceDaughter,
  kKinkDaughter,
  kCharmDaughter,
  kTrackTypeLast
};

constexpr const char* trackTypeToString(Track type)
{
  switch (type) {
    case Track::kTrack:
      return "Track";
    case Track::kV0Daughter:
      return "V0Daughter";
    case Track::kCascadeBachelor:
      return "CascadeBachelor";
    case Track::kResonanceDaughter:
      return "ResonanceDaughter";
    case Track::kKinkDaughter:
      return "KinkDaughter";
    case Track::kCharmDaughter:
      return "CharmDaughter";
    default:
      return "UnknownTrackType";
  }
}

enum class Trigger : uint8_t {
  kMinimumBias,
  kTrackTrack,
  kTrackV0,
  kTrackTrackTrack,
  kTrackTrackV0,
  kTriggerLast
};

constexpr const char* triggerToString(Trigger trigger)
{
  switch (trigger) {
    case Trigger::kMinimumBias:
      return "MinimumBias";
    case Trigger::kTrackTrack:
      return "TrackTrack";
    case Trigger::kTrackV0:
      return "TrackV0";
    case Trigger::kTrackTrackTrack:
      return "TrackTrackTrack";
    case Trigger::kTrackTrackV0:
      return "TrackTrackV0";
    default:
      return "UnknownTrigger";
  }
}

enum class V0 : o2::analysis::femto::datatypes::V0Type {
  kLambda,
  kAntiLambda,
  kK0short
};

enum class Kink : o2::analysis::femto::datatypes::KinkType {
  kSigma,
  kSigmaPlus,
  kSigmaPlusPcm
};

enum class Cascade : o2::analysis::femto::datatypes::CascadeType {
  kXi,
  kOmega
};

// enum of supported resonances
enum class TwoTrackResonance : o2::analysis::femto::datatypes::TwoTrackResonanceType {
  kRho0,
  kPhi,
  kKstar0,
  kKstar0Bar
};

// resonances reconstructed from two photons (PCM), e.g. pi0 -> gamma gamma, eta -> gamma gamma
enum class TwoPhotonResonance : o2::analysis::femto::datatypes::TwoPhotonResonanceType {
  kPi0,
  kEta
};

// resonances reconstructed from two tracks and a two-photon resonance, e.g. omega(782) -> pi+ pi- pi0.
// Named kOmegaMeson (not kOmega) to not collide with Cascade::kOmega, the Omega- baryon.
enum class TwoTrackTwoPhotonResonance : o2::analysis::femto::datatypes::TwoTrackTwoPhotonResonanceType {
  kOmegaMeson
};

enum class CharmHadron : o2::analysis::femto::datatypes::CharmHadronType {
  kD0,
  kD0Bar,
  kLc,
  kLcBar
};

enum class EventShapeDetector : o2::analysis::femto::datatypes::EventShapeDetectorType {
  kFT0C = 0,
  kFT0A = 1,
  kEventShapeDetectorLast = 2
};

enum class QvecHarmonic : o2::analysis::femto::datatypes::QvecHarmonicType {
  kN2 = 2,
  kN3 = 3,
  kQvecHarmonicLast = 4
};

enum class KinematicVariable : o2::analysis::femto::datatypes::KinematicVariableType {
  kKstar = 0,
  kKt = 1,
  kMt = 2,
  kQ3 = 3,
  kKinematicVariableLast = 4
};

/// axis title for the kinematic variable plotted by CPR / pair- and triplet-cleaner QA histograms
constexpr const char* kinematicVariableToAxisTitle(KinematicVariable type)
{
  switch (type) {
    case KinematicVariable::kKstar:
      return "k* (GeV/#it{c})";
    case KinematicVariable::kKt:
      return "k_{T} (GeV/#it{c})";
    case KinematicVariable::kMt:
      return "m_{T} (GeV/#it{c}^{2})";
    case KinematicVariable::kQ3:
      return "Q_{3} (GeV/#it{c})";
    default:
      return "kinematic variable (GeV/#it{c})";
  }
}

}; // namespace o2::analysis::femto::modes
#endif // PWGCF_FEMTO_CORE_MODES_H_
