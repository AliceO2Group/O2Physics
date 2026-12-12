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

/// \file particleCleaner.h
/// \brief particle cleaner class
/// \author anton.riedel@tum.de, TU München, anton.riedel@tum.de

#ifndef PWGCF_FEMTO_CORE_PARTICLECLEANER_H_
#define PWGCF_FEMTO_CORE_PARTICLECLEANER_H_

#include "PWGCF/Femto/Core/femtoUtils.h"

#include <CommonConstants/MathConstants.h>
#include <Framework/Configurable.h>

#include <algorithm>
#include <string>
#include <vector>

namespace o2::analysis::femto::particlecleaner
{
template <auto& Prefix>
struct ConfParticleCleaner : o2::framework::ConfigurableGroup {
  std::string prefix = std::string(Prefix);
  o2::framework::Configurable<bool> activate{"activate", false, "Activate particle cleaner"};
  o2::framework::Configurable<std::vector<int>> requiredPdgCodes{"requiredPdgCodes", {}, "Only consider particles with this exact pdg code (including the sign!)"};
  o2::framework::Configurable<std::vector<int>> rejectedPdgCodes{"rejectedPdgCodes", {}, "Reject particles with this exact pdg code (including the sign!)"};
  o2::framework::Configurable<bool> rejectParticleWithoutMcParticle{"rejectParticleWithoutMcParticle", false, "If true, particles which have no associated MC information, are rejected"};
  o2::framework::Configurable<bool> rejectParticleWithoutMcMother{"rejectParticleWithoutMcMother", false, "If true, particles which have no associated mother are rejected"};
  o2::framework::Configurable<bool> rejectParticleWithoutMcPartonicMother{"rejectParticleWithoutMcPartonicMother", false, "If true, particles which have no associated partonic mother are rejected"};
  o2::framework::Configurable<std::vector<int>> requiredMotherPdgCodes{"requiredMotherPdgCodes", {}, "Only consider particles whose mothers have one of the supplied pdg codes (including the sign!)"};
  o2::framework::Configurable<std::vector<int>> rejectMotherPdgCodes{"rejectMotherPdgCodes", {}, "Only consider particles whose mothers do not have one of the supplied pdg codes (including the sign!)"};
  // Kinematic window on the mother itself (e.g. to select on the Delta++'s own pt/eta/phi, not
  // just its pdg code). There is only ONE window here, not one per entry in
  // requiredMotherPdgCodes/rejectMotherPdgCodes above: whichever mother pdg code ends up being
  // allowed by those two lists, this same pt/eta/phi range is what its kinematics are checked
  // against -- the window does not vary per pdg code. Defaults are wide open (no-op) like every
  // other kinematic window in this codebase, so setting these has no effect unless narrowed.
  // activateMotherKinematics gates the whole check (default off), so it has zero cost -- no
  // mass lookup, no rapidity computation -- unless explicitly turned on.
  o2::framework::Configurable<bool> activateMotherKinematics{"activateMotherKinematics", false, "Activate the pt/eta/phi/rapidity kinematic cut on the mother"};
  o2::framework::Configurable<float> motherPtMin{"motherPtMin", 0.f, "Minimum pT of the mother. One shared window applies regardless of which requiredMotherPdgCodes/rejectMotherPdgCodes entry the mother's own pdg code matched"};
  o2::framework::Configurable<float> motherPtMax{"motherPtMax", 1e6f, "Maximum pT of the mother. One shared window applies regardless of which requiredMotherPdgCodes/rejectMotherPdgCodes entry the mother's own pdg code matched"};
  o2::framework::Configurable<float> motherEtaMin{"motherEtaMin", -1e6f, "Minimum eta of the mother. One shared window applies regardless of which requiredMotherPdgCodes/rejectMotherPdgCodes entry the mother's own pdg code matched"};
  o2::framework::Configurable<float> motherEtaMax{"motherEtaMax", 1e6f, "Maximum eta of the mother. One shared window applies regardless of which requiredMotherPdgCodes/rejectMotherPdgCodes entry the mother's own pdg code matched"};
  o2::framework::Configurable<float> motherRapidityMin{"motherRapidityMin", -1e6f, "Minimum rapidity of the mother. One shared window applies regardless of which requiredMotherPdgCodes/rejectMotherPdgCodes entry the mother's own pdg code matched"};
  o2::framework::Configurable<float> motherRapidityMax{"motherRapidityMax", 1e6f, "Maximum rapidity of the mother. One shared window applies regardless of which requiredMotherPdgCodes/rejectMotherPdgCodes entry the mother's own pdg code matched"};
  o2::framework::Configurable<float> motherPhiMin{"motherPhiMin", 0.f, "Minimum phi of the mother. One shared window applies regardless of which requiredMotherPdgCodes/rejectMotherPdgCodes entry the mother's own pdg code matched"};
  o2::framework::Configurable<float> motherPhiMax{"motherPhiMax", 1.f * o2::constants::math::TwoPI, "Maximum phi of the mother. One shared window applies regardless of which requiredMotherPdgCodes/rejectMotherPdgCodes entry the mother's own pdg code matched -- not one window per pdg code."};
  o2::framework::Configurable<std::vector<int>> requiredPartonicMotherPdgCodes{"requiredPartonicMotherPdgCodes", {}, "Only consider particles whose partonic mothers have one of the supplied pdg codes (including the sign!)"};
  o2::framework::Configurable<std::vector<int>> rejectPartonicMotherPdgCodes{"rejectPartonicMotherPdgCodes", {}, "Only consider particles whose partonic mothers do not have one of the supplied pdg codes (including the sign!)"};
};

constexpr const char PrefixTrackCleaner1[] = "TrackCleaner1";
constexpr const char PrefixTrackCleaner2[] = "TrackCleaner2";
constexpr const char PrefixTrackCleaner3[] = "TrackCleaner3";
using ConfTrackCleaner1 = ConfParticleCleaner<PrefixTrackCleaner1>;
using ConfTrackCleaner2 = ConfParticleCleaner<PrefixTrackCleaner2>;
using ConfTrackCleaner3 = ConfParticleCleaner<PrefixTrackCleaner3>;

constexpr const char PrefixLambdaCleaner1[] = "LambdaCleaner1";
constexpr const char PrefixLambdaCleaner2[] = "LambdaCleaner2";
using ConfLambdaCleaner1 = ConfParticleCleaner<PrefixLambdaCleaner1>;
using ConfLambdaCleaner2 = ConfParticleCleaner<PrefixLambdaCleaner2>;

constexpr const char PrefixD0Cleaner1[] = "D0Cleaner1";
constexpr const char PrefixD0Cleaner2[] = "D0Cleaner2";
using ConfD0Cleaner1 = ConfParticleCleaner<PrefixD0Cleaner1>;
using ConfD0Cleaner2 = ConfParticleCleaner<PrefixD0Cleaner2>;

constexpr const char PrefixLcCleaner1[] = "LcCleaner1";
using ConfLcCleaner1 = ConfParticleCleaner<PrefixLcCleaner1>;

constexpr const char PrefixPi0Cleaner1[] = "Pi0Cleaner1";
using ConfPi0Cleaner1 = ConfParticleCleaner<PrefixPi0Cleaner1>;

constexpr const char PrefixEtaCleaner1[] = "EtaCleaner1";
using ConfEtaCleaner1 = ConfParticleCleaner<PrefixEtaCleaner1>;

constexpr const char PrefixTwoTrackResonanceCleaner1[] = "TwoTrackResonanceCleaner1";
using ConfTwoTrackResonanceCleaner1 = ConfParticleCleaner<PrefixTwoTrackResonanceCleaner1>;

constexpr const char PrefixK0shortCleaner1[] = "K0shortCleaner1";
constexpr const char PrefixK0shortCleaner2[] = "K0shortCleaner2";
using ConfK0shortCleaner1 = ConfParticleCleaner<PrefixK0shortCleaner1>;
using ConfK0shortCleaner2 = ConfParticleCleaner<PrefixK0shortCleaner2>;

constexpr const char PrefixSigmaCleaner1[] = "SigmaCleaner1";
constexpr const char PrefixSigmaCleaner2[] = "SigmaCleaner2";
using ConfSigmaCleaner1 = ConfParticleCleaner<PrefixSigmaCleaner1>;
using ConfSigmaCleaner2 = ConfParticleCleaner<PrefixSigmaCleaner2>;

constexpr const char PrefixSigmaPlusCleaner1[] = "SigmaPlusCleaner1";
constexpr const char PrefixSigmaPlusCleaner2[] = "SigmaPlusCleaner2";
using ConfSigmaPlusCleaner1 = ConfParticleCleaner<PrefixSigmaPlusCleaner1>;
using ConfSigmaPlusCleaner2 = ConfParticleCleaner<PrefixSigmaPlusCleaner2>;

constexpr const char PrefixSigmaPlusPcmCleaner1[] = "SigmaPlusPcmCleaner1";
constexpr const char PrefixSigmaPlusPcmCleaner2[] = "SigmaPlusPcmCleaner2";
using ConfSigmaPlusPcmCleaner1 = ConfParticleCleaner<PrefixSigmaPlusPcmCleaner1>;
using ConfSigmaPlusPcmCleaner2 = ConfParticleCleaner<PrefixSigmaPlusPcmCleaner2>;

constexpr const char PrefixSigma0Cleaner[] = "Sigma0Cleaner";
using ConfSigma0Cleaner = ConfParticleCleaner<PrefixSigma0Cleaner>;

constexpr const char PrefixXiCleaner1[] = "XiCleaner1";
constexpr const char PrefixXiCleaner2[] = "XiCleaner2";
using ConfXiCleaner1 = ConfParticleCleaner<PrefixXiCleaner1>;
using ConfXiCleaner2 = ConfParticleCleaner<PrefixXiCleaner2>;

constexpr const char PrefixOmegaCleaner1[] = "OmegaCleaner1";
constexpr const char PrefixOmegaCleaner2[] = "OmegaCleaner2";
using ConfOmegaCleaner1 = ConfParticleCleaner<PrefixOmegaCleaner1>;
using ConfOmegaCleaner2 = ConfParticleCleaner<PrefixOmegaCleaner2>;

constexpr const char PrefixMcParticleCleaner1[] = "McParticleCleaner1";
constexpr const char PrefixMcParticleCleaner2[] = "McParticleCleaner2";
constexpr const char PrefixMcParticleCleaner3[] = "McParticleCleaner3";
using ConfMcParticleCleaner1 = ConfParticleCleaner<PrefixMcParticleCleaner1>;
using ConfMcParticleCleaner2 = ConfParticleCleaner<PrefixMcParticleCleaner2>;
using ConfMcParticleCleaner3 = ConfParticleCleaner<PrefixMcParticleCleaner3>;

class ParticleCleaner
{
 public:
  ParticleCleaner() = default;
  ~ParticleCleaner() = default;

  template <typename T>
  void init(T const& confMpc)
  {
    mActivate = confMpc.activate.value;

    mRejectParticleWithoutMcParticle = confMpc.rejectParticleWithoutMcParticle.value;
    mRejectParticleWithoutMcMother = confMpc.rejectParticleWithoutMcMother.value;
    mRejectParticleWithoutMcPartonicMother = confMpc.rejectParticleWithoutMcPartonicMother.value;

    mRequiredPdgCodes = confMpc.requiredPdgCodes.value;
    mRejectedPdgCodes = confMpc.rejectedPdgCodes.value;

    mRequiredMotherPdgCodes = confMpc.requiredMotherPdgCodes.value;
    mRejectedMotherPdgCodes = confMpc.rejectMotherPdgCodes.value;

    mActivateMotherKinematics = confMpc.activateMotherKinematics.value;
    mMotherPtMin = confMpc.motherPtMin.value;
    mMotherPtMax = confMpc.motherPtMax.value;
    mMotherEtaMin = confMpc.motherEtaMin.value;
    mMotherEtaMax = confMpc.motherEtaMax.value;
    mMotherPhiMin = confMpc.motherPhiMin.value;
    mMotherPhiMax = confMpc.motherPhiMax.value;
    mMotherRapidityMin = confMpc.motherRapidityMin.value;
    mMotherRapidityMax = confMpc.motherRapidityMax.value;

    mRequiredPartonicMotherPdgCodes = confMpc.requiredPartonicMotherPdgCodes.value;
    mRejectedPartonicMotherPdgCodes = confMpc.rejectPartonicMotherPdgCodes.value;
  }

  /// mc + reco
  template <typename T1, typename T2, typename T3, typename T4>
  bool isClean(T1 const& particle,
               T2 const& /*mcParticles*/,
               T3 const& mcMothers,
               T4 const& mcPartonicMothers)
  {
    if (!mActivate) {
      return true;
    }

    // resonances reconstructed from two labelled daughters are labelled with the common mother of the daughters
    // (FMcMothers), which is their truth: its pdg code is checked, and the pdg code of its own mother is stored with
    // it (grandMotherPdgCode, 0 if none), so the mother requirements are checked on that. There is no partonic
    // mother and no mother kinematics for them.
    if constexpr (!requires { particle.has_fMcParticle(); }) {
      if (!particle.has_fMcMother()) {
        return !mRejectParticleWithoutMcParticle && mRequiredPdgCodes.empty() &&
               !mRejectParticleWithoutMcMother && mRequiredMotherPdgCodes.empty() &&
               !mRejectParticleWithoutMcPartonicMother && mRequiredPartonicMotherPdgCodes.empty();
      }
      if (mRejectParticleWithoutMcPartonicMother || !mRequiredPartonicMotherPdgCodes.empty()) {
        return false;
      }
      auto truth = particle.template fMcMother_as<T3>();
      auto contains = [](std::vector<int> const& pdgCodes, int pdgCode) { return std::find(pdgCodes.begin(), pdgCodes.end(), pdgCode) != pdgCodes.end(); };
      const bool hasRequiredPdgCode = mRequiredPdgCodes.empty() || contains(mRequiredPdgCodes, truth.pdgCode());
      const bool hasRejectedPdgCode = contains(mRejectedPdgCodes, truth.pdgCode());
      const int motherPdgCode = truth.grandMotherPdgCode();
      if (motherPdgCode == 0 && (mRejectParticleWithoutMcMother || !mRequiredMotherPdgCodes.empty())) {
        return false;
      }
      const bool hasMotherWithRequiredPdgCode = mRequiredMotherPdgCodes.empty() || contains(mRequiredMotherPdgCodes, motherPdgCode);
      const bool hasMotherWithRejectedPdgCode = motherPdgCode != 0 && contains(mRejectedMotherPdgCodes, motherPdgCode);
      return hasRequiredPdgCode && !hasRejectedPdgCode && hasMotherWithRequiredPdgCode && !hasMotherWithRejectedPdgCode;
    } else {
      // No MC particle at all → no mother/partonic-mother info is reachable either,
      // since that lookup now goes through the mc particle row.
      if (!particle.has_fMcParticle()) {
        return !mRejectParticleWithoutMcParticle && mRequiredPdgCodes.empty() &&
               !mRejectParticleWithoutMcMother && mRequiredMotherPdgCodes.empty() &&
               !mRejectParticleWithoutMcPartonicMother && mRequiredPartonicMotherPdgCodes.empty();
      }
      auto mcParticle = particle.template fMcParticle_as<T2>();
      return this->isClean(mcParticle, mcMothers, mcPartonicMothers);
    }
  }

  // mc only
  template <typename T1, typename T2, typename T3>
  bool isClean(T1 const& mcParticle,
               T2 const& /*mcMothers*/,
               T3 const& /*mcPartonicMothers*/)
  {

    if (!mActivate) {
      return true;
    }

    bool hasRequiredPdgCode = true;
    bool hasRejectedPdgCode = false;

    bool hasMotherWithRequiredPdgCode = true;
    bool hasMotherWithRejectedPdgCode = false;
    bool motherKinematicsOk = true;

    bool hasPartonicMotherWithRequiredPdgCode = true;
    bool hasPartonicMotherWithRejectedPdgCode = false;

    // MC particle
    if (!mRequiredPdgCodes.empty()) {
      hasRequiredPdgCode = false;
      for (int const& pdgCode : mRequiredPdgCodes) {
        if (pdgCode == mcParticle.pdgCode()) {
          hasRequiredPdgCode = true;
          break;
        }
      }
    }

    if (!mRejectedPdgCodes.empty()) {
      for (int const& pdgCode : mRejectedPdgCodes) {
        if (pdgCode == mcParticle.pdgCode()) {
          hasRejectedPdgCode = true;
          break;
        }
      }
    }

    // MC mother — looked up via mcParticle (T2 must be Join<FMcParticles, FMcMotherLabels>)
    if (!mcParticle.has_fMcMother()) {
      if (mRejectParticleWithoutMcMother || !mRequiredMotherPdgCodes.empty()) {
        return false;
      }
    } else {
      auto mother = mcParticle.template fMcMother_as<T2>();

      if (!mRequiredMotherPdgCodes.empty()) {
        hasMotherWithRequiredPdgCode = false;
        for (int const& pdgCode : mRequiredMotherPdgCodes) {
          if (pdgCode == mother.pdgCode()) {
            hasMotherWithRequiredPdgCode = true;
            break;
          }
        }
      }

      if (!mRejectedMotherPdgCodes.empty()) {
        for (int const& pdgCode : mRejectedMotherPdgCodes) {
          if (pdgCode == mother.pdgCode()) {
            hasMotherWithRejectedPdgCode = true;
            break;
          }
        }
      }

      // One shared pt/eta/phi/rapidity window, applied to the mother regardless of which (if
      // any) requiredMotherPdgCodes/rejectMotherPdgCodes entry it matched above. Gated behind
      // activateMotherKinematics so it costs nothing (no mass lookup, no rapidity computation)
      // unless explicitly turned on.
      if (mActivateMotherKinematics) {
        double motherRapidity = mother.y(utils::getPdgMass(mother.pdgCode()));
        if (!(mother.pt() > mMotherPtMin && mother.pt() < mMotherPtMax &&
              mother.eta() > mMotherEtaMin && mother.eta() < mMotherEtaMax &&
              motherRapidity > mMotherRapidityMin && motherRapidity < mMotherRapidityMax &&
              mother.phi() > mMotherPhiMin && mother.phi() < mMotherPhiMax)) {
          motherKinematicsOk = false;
        }
      }
    }

    // MC partonic mother — same idea, via mcParticle
    if (!mcParticle.has_fMcPartMoth()) {
      if (mRejectParticleWithoutMcPartonicMother ||
          !mRequiredPartonicMotherPdgCodes.empty()) {
        return false;
      }
    } else {
      auto partonicMother = mcParticle.template fMcPartMoth_as<T3>();

      if (!mRequiredPartonicMotherPdgCodes.empty()) {
        hasPartonicMotherWithRequiredPdgCode = false;
        for (int const& pdgCode : mRequiredPartonicMotherPdgCodes) {
          if (pdgCode == partonicMother.pdgCode()) {
            hasPartonicMotherWithRequiredPdgCode = true;
            break;
          }
        }
      }

      if (!mRejectedPartonicMotherPdgCodes.empty()) {
        for (int const& pdgCode : mRejectedPartonicMotherPdgCodes) {
          if (pdgCode == partonicMother.pdgCode()) {
            hasPartonicMotherWithRejectedPdgCode = true;
            break;
          }
        }
      }
    }

    return motherKinematicsOk &&
           hasRequiredPdgCode && !hasRejectedPdgCode &&
           hasMotherWithRequiredPdgCode && !hasMotherWithRejectedPdgCode &&
           hasPartonicMotherWithRequiredPdgCode && !hasPartonicMotherWithRejectedPdgCode;
  }

 private:
  bool mActivate = false;
  bool mRejectParticleWithoutMcParticle = false;
  bool mRejectParticleWithoutMcMother = false;
  bool mRejectParticleWithoutMcPartonicMother = false;
  std::vector<int> mRequiredPdgCodes;
  std::vector<int> mRejectedPdgCodes;
  std::vector<int> mRequiredMotherPdgCodes;
  std::vector<int> mRejectedMotherPdgCodes;
  bool mActivateMotherKinematics = false;
  float mMotherPtMin = 0.f;
  float mMotherPtMax = 1e6f;
  float mMotherEtaMin = -1e6f;
  float mMotherEtaMax = 1e6f;
  float mMotherPhiMin = 0.f;
  float mMotherPhiMax = 1.f * o2::constants::math::TwoPI;
  float mMotherRapidityMin = -1e6f;
  float mMotherRapidityMax = 1e6f;
  std::vector<int> mRequiredPartonicMotherPdgCodes;
  std::vector<int> mRejectedPartonicMotherPdgCodes;
};

} // namespace o2::analysis::femto::particlecleaner

#endif // PWGCF_FEMTO_CORE_PARTICLECLEANER_H_
