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

/// \file JetFindingUtilities.h
/// \brief Jet Finding related utilities
///
/// \author Nima Zardoshti <nima.zardoshti@cern.ch>

#ifndef PWGJE_CORE_JETFINDINGUTILITIES_H_
#define PWGJE_CORE_JETFINDINGUTILITIES_H_

#include "PWGJE/Core/FastJetUtilities.h"
#include "PWGJE/Core/JetCandidateUtilities.h"
#include "PWGJE/Core/JetDerivedDataUtilities.h"
#include "PWGJE/Core/JetFinder.h"
#include "PWGJE/DataModel/Jet.h"
#include "PWGJE/DataModel/JetReducedData.h"

#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/O2DatabasePDGPlugin.h>

#include <THn.h>
#include <TParticlePDG.h>

#include <fastjet/ClusterSequenceArea.hh>
#include <fastjet/PseudoJet.hh>

#include <cmath>
#include <memory>
#include <string>
#include <type_traits>
#include <vector>

namespace jetfindingutilities
{

/**
 * returns true if the object is from the JDummys table
 */
template <typename T>
constexpr bool isDummy()
{
  return std::is_same_v<std::decay_t<T>, o2::aod::JDummys::iterator> || std::is_same_v<std::decay_t<T>, o2::aod::JDummys::filtered_iterator>;
}

/**
 * returns true if the table is a JDummys table
 */
template <typename T>
constexpr bool isDummyTable()
{
  return isDummy<typename T::iterator>() || isDummy<typename T::filtered_iterator>();
}

/**
 * returns true if the cluster is from an EMCAL table
 */
template <typename T>
constexpr bool isEMCALCluster()
{
  return std::is_same_v<std::decay_t<T>, o2::aod::JetClusters::iterator> || std::is_same_v<std::decay_t<T>, o2::aod::JetClusters::filtered_iterator> || std::is_same_v<std::decay_t<T>, o2::aod::JetClustersMCD::iterator> || std::is_same_v<std::decay_t<T>, o2::aod::JetClustersMCD::filtered_iterator>;
}

/**
 * returns true if the table is an EMCAL table
 */
template <typename T>
constexpr bool isEMCALClusterTable()
{
  return isEMCALCluster<typename T::iterator>() || isEMCALCluster<typename T::filtered_iterator>();
}

/**
 * performs all track selections
 *
 * @param track track to be checked
 * @param trackSelection track selection to be applied to tracks
 * @param candidate optional HF candidiate
 */

template <typename T, typename U>
bool isTrackSelected(T const& track, int trackSelection, bool rejectNonEmbedded = false, const U* candidate = nullptr)
{

  if (!jetderiveddatautilities::selectTrack(track, trackSelection, rejectNonEmbedded)) {
    return false;
  }
  if (candidate != nullptr) {
    if (jetcandidateutilities::isDaughterTrack(track, *candidate)) {
      return false;
    }
  }
  return true;
}

/**
 * Adds tracks to a fastjet inputParticles list
 *
 * @param inputParticles fastjet container
 * @param tracks track table to be added
 * @param trackSelection track selection to be applied to tracks
 * @param candidate optional HF candidiate
 */

template <typename T, typename U>
void analyseTracks(std::vector<fastjet::PseudoJet>& inputParticles, T const& tracks, int trackSelection, bool rejectNonEmbedded = false, const U* candidate = nullptr)
{
  for (auto& track : tracks) {
    if (isTrackSelected(track, trackSelection, rejectNonEmbedded, candidate)) {
      fastjetutilities::fillTracks(track, inputParticles, track.globalIndex());
    }
  }
}

/**
 * Adds tracks to a fastjet inputParticles list for the case where there are multiple candidates per event
 *
 * @param inputParticles fastjet container
 * @param tracks track table to be added
 * @param trackSelection track selection to be applied to tracks
 * @param candidates candidiates
 */

template <typename T, typename U>
void analyseTracksMultipleCandidates(std::vector<fastjet::PseudoJet>& inputParticles, T const& tracks, int trackSelection, bool rejectNonEmbedded, U const& candidates, float v0PtMin, float v0PtMax, float v0YMin, float v0YMax, int v0Index, bool useV0SignalFlags)
{
  for (auto& track : tracks) {
    bool isSelected = true;
    if (!jetderiveddatautilities::selectTrack(track, trackSelection, rejectNonEmbedded)) {
      continue;
    }
    for (auto& candidate : candidates) {
      if (!jetv0utilities::v0SelectionForJetFinding(candidate, v0PtMin, v0PtMax, v0YMin, v0YMax, v0Index, useV0SignalFlags)) {
        continue;
      }
      if (jetcandidateutilities::isDaughterTrack(track, candidate)) {
        isSelected = false;
        break;
      }
    }
    if (!isSelected) {
      continue;
    }
    fastjetutilities::fillTracks(track, inputParticles, track.globalIndex());
  }
}

/**
 * Adds clusters to a fastjet inputParticles list
 *
 * @param inputParticles fastjet container
 * @param clusters track table to be added
 */
template <typename T>
void analyseClusters(std::vector<fastjet::PseudoJet>& inputParticles, T const& clusters, int clusterDefinition, int hadronicCorrectionType)
{
  for (auto const& cluster : clusters) {
    // add cluster selections
    if (cluster.definition() != clusterDefinition) {
      continue;
    }
    fastjetutilities::fillClusters(cluster, inputParticles, cluster.globalIndex(), hadronicCorrectionType);
  }
}

/**
 * Adds hf candidates to a fastjet inputParticles list (for data)
 *
 * @param inputParticles fastjet container
 * @param candPtMin minimum pT of hf candidate
 * @param candPtMax maximum pT of hf candidate
 * @param candYMin minimum Y of hf candidate
 * @param candYMax maximum Y of hf candidate
 * @param candidate hf candidate
 */
template <typename T>
bool analyseCandidate(std::vector<fastjet::PseudoJet>& inputParticles, T const& candidate, float candPtMin, float candPtMax, float candYMin, float candYMax)
{
  auto candMass = jetcandidateutilities::getCandidatePDGMass(candidate);
  if (std::isnan(candidate.y())) {
    return false;
  }
  if (candidate.y() < candYMin || candidate.y() > candYMax) {
    return false;
  }
  if (candidate.pt() < candPtMin || candidate.pt() >= candPtMax) {
    return false;
  }
  fastjetutilities::fillTracks(candidate, inputParticles, candidate.globalIndex(), JetConstituentStatus::candidate, candMass);
  return true;
}

/**
 * Adds hf candidates to a fastjet inputParticles list (for MC det)
 *
 * @param inputParticles fastjet container
 * @param candPtMin minimum pT of hf candidate
 * @param candPtMax maximum pT of hf candidate
 * @param candYMin minimum Y of hf candidate
 * @param candYMax maximum Y of hf candidate
 * @param candidate hf candidate
 * @param rejectBackgroundMCCandidates choose whether to accept background hf candidates as defined by the selection flag
 */
template <typename T>
bool analyseCandidateMC(std::vector<fastjet::PseudoJet>& inputParticles, T const& candidate, float candPtMin, float candPtMax, float candYMin, float candYMax, bool rejectBackgroundMCCandidates)
{
  if (rejectBackgroundMCCandidates && !jetcandidateutilities::isMatchedCandidate(candidate)) {
    return false;
  }
  return analyseCandidate(inputParticles, candidate, candPtMin, candPtMax, candYMin, candYMax);
}

/**
 * Adds hf candidates to a fastjet inputParticles list (for data)
 *
 * @param inputParticles fastjet container
 * @param v0Mass pdg mass of v0 candidate
 * @param v0PtMin minimum pT of v0 candidate
 * @param v0PtMax maximum pT of v candidate
 * @param v0EtaMin minimum eta of v0 candidate
 * @param v0EtaMax maximum eta of v0 candidate
 * @param v0s V0 candidates
 */
template <typename T>
bool analyseV0s(std::vector<fastjet::PseudoJet>& inputParticles, T const& v0s, float v0PtMin, float v0PtMax, float v0YMin, float v0YMax, int v0Index, bool useV0SignalFlags)
{
  float v0Mass = 0;

  int nSelectedV0s = 0;
  for (auto const& v0 : v0s) {

    if (!jetv0utilities::v0SelectionForJetFinding(v0, v0PtMin, v0PtMax, v0YMin, v0YMax, v0Index, useV0SignalFlags)) {
      continue;
    }

    if constexpr (jetv0utilities::isV0McTable<T>()) {
      v0Mass = v0.m();
    } else {
      if (v0Index == 0) {
        v0Mass = o2::constants::physics::MassKaonNeutral;
      }
      if (v0Index == 1) {
        v0Mass = o2::constants::physics::MassLambda0;
      }
    }
    fastjetutilities::fillTracks(v0, inputParticles, v0.globalIndex(), JetConstituentStatus::candidate, v0Mass);
    nSelectedV0s++;
  }
  if (nSelectedV0s > 0) {
    return true;
  } else {
    return false;
  }
}

/**
 * Performs jet finding and fills jet tables
 *
 * @param jetFinder JetFinder object which carries jet finding parameters
 * @param inputParticles fastjet container
 * @param jetRadius jet finding radii
 * @param collision the collision within which jets are being found
 * @param jetsTable output table of jets
 * @param constituentsTable output table of jet constituents
 * @param doHFJetFinding set whether only jets containing a HF candidate are saved
 */
template <typename T, typename U, typename V>
void findJets(JetFinder& jetFinder, std::vector<fastjet::PseudoJet> const& inputParticles, float jetPtMin, float jetPtMax, std::vector<double> const& jetRadius, float jetAreaFractionMin, T const& collision, U& jetsTable, V& constituentsTable, const std::shared_ptr<THn>& thnSparseJet, bool fillThnSparse, bool doCandidateJetFinding = false)
{
  jetFinder.jetPtMin = jetPtMin;
  jetFinder.jetPtMax = jetPtMax;
  for (auto R : jetRadius) {
    jetFinder.jetR = R;
    std::vector<fastjet::PseudoJet> jets;
    fastjet::ClusterSequenceArea clusterSeq(jetFinder.findJets(inputParticles, jets));
    for (const auto& jet : jets) {
      if (jet.has_area() && jet.area() < jetAreaFractionMin * o2::constants::math::PI * R * R) {
        continue;
      }
      if (fillThnSparse) {
        thnSparseJet->Fill(R, jet.pt(), jet.eta(), jet.phi()); // important for normalisation in V0Jet analyses to store all jets, including those that aren't V0s
      }
      if (doCandidateJetFinding) {
        bool isCandidateJet = false;
        for (const auto& constituent : jet.constituents()) {
          JetConstituentStatus constituentStatus = constituent.template user_info<fastjetutilities::fastjet_user_info>().getStatus();
          if (constituentStatus == JetConstituentStatus::candidate) { // note currently we cannot run V0 and HF in the same jet. If we ever need to we can seperate the loops
            isCandidateJet = true;
            break;
          }
        }
        if (!isCandidateJet) {
          continue;
        }
      }
      std::vector<int> tracks;
      std::vector<int> cands;
      std::vector<int> clusters;
      jetsTable(collision.globalIndex(), jet.pt(), jet.eta(), jet.phi(),
                jet.E(), jet.rapidity(), jet.m(), jet.has_area() ? jet.area() : 0., std::round(R * 100));
      for (const auto& constituent : sorted_by_pt(jet.constituents())) {
        if (constituent.template user_info<fastjetutilities::fastjet_user_info>().getStatus() == JetConstituentStatus::track) {
          tracks.push_back(constituent.template user_info<fastjetutilities::fastjet_user_info>().getIndex());
        }
        if (constituent.template user_info<fastjetutilities::fastjet_user_info>().getStatus() == JetConstituentStatus::cluster) {
          clusters.push_back(constituent.template user_info<fastjetutilities::fastjet_user_info>().getIndex());
        }
        if (constituent.template user_info<fastjetutilities::fastjet_user_info>().getStatus() == JetConstituentStatus::candidate) {
          cands.push_back(constituent.template user_info<fastjetutilities::fastjet_user_info>().getIndex());
        }
      }
      constituentsTable(jetsTable.lastIndex(), tracks, clusters, cands);
    }
  }
}

/**
 * Applies the particle status and charge selections shared by jet finding and background QA.
 * Kinematic acceptance cuts are applied to the input particle table separately.
 */
template <typename T, typename U>
bool isParticleSelected(T const& particle, const std::string& particleSelection, int jetTypeParticleLevel, U const& pdgDatabase, TParticlePDG const*& pdgParticle)
{
  if (particleSelection == "PhysicalPrimary" && !particle.isPhysicalPrimary()) {
    return false;
  } else if (particleSelection == "HepMCStatus" && particle.getHepMCStatusCode() != 1) {
    return false;
  } else if (particleSelection == "GenStatus" && particle.getGenStatusCode() != 1) {
    return false;
  } else if (particleSelection == "PhysicalPrimaryAndHepMCStatus" && (!particle.isPhysicalPrimary() || particle.getHepMCStatusCode() != 1)) {
    return false;
  }
  if (std::isinf(particle.eta())) {
    return false;
  }
  pdgParticle = pdgDatabase->GetParticle(particle.pdgCode());
  if (pdgParticle == nullptr) {
    return false;
  }
  auto pdgCharge = std::abs(pdgParticle->Charge());
  if (jetTypeParticleLevel == static_cast<int>(JetType::charged) && pdgCharge < 3.0) {
    return false;
  }
  if (jetTypeParticleLevel == static_cast<int>(JetType::neutral) && pdgCharge != 0.0) {
    return false;
  }
  return true;
}

/**
 * Overload of isParticleSelected without the pdgParticle output parameter.
 */
template <typename T, typename U>
bool isParticleSelected(T const& particle, const std::string& particleSelection, int jetTypeParticleLevel, U const& pdgDatabase)
{
  TParticlePDG const* pdgParticle = nullptr;
  return isParticleSelected(particle, particleSelection, jetTypeParticleLevel, pdgDatabase, pdgParticle);
}

/**
 * Adds particles to a fastjet inputParticles list
 *
 * @param inputParticles fastjet container
 * @param particleSelection particle selection to be applied to particles
 * @param jetTypeParticleLevel set whether charged particles, neutral particles or both are accepted
 * @param particles particle table to be added
 * @param pdgDatabase database of pdg codes
 * @param candidate optional hf candidiate
 */
template <bool checkIsDaughter, typename T, typename U>
void analyseParticles(std::vector<fastjet::PseudoJet>& inputParticles, const std::string& particleSelection, int jetTypeParticleLevel, T const& particles, o2::framework::Service<o2::framework::O2DatabasePDG> pdgDatabase, const U* candidate = nullptr, float v0PtMin = 0.0, float v0PtMax = 1000.0, float v0YMin = -0.9, float v0YMax = 0.9, int v0Index = -1, bool useV0SignalFlags = false)
{
  for (auto& particle : particles) {
    TParticlePDG const* pdgParticle = nullptr;
    if (!isParticleSelected(particle, particleSelection, jetTypeParticleLevel, pdgDatabase, pdgParticle)) {
      continue;
    }
    if constexpr (jetcandidateutilities::isMcCandidate<U>() && !jetv0utilities::isV0McCandidate<U>()) {
      if (candidate != nullptr) {
        if ((*candidate).mcParticleId() == particle.globalIndex()) {
          continue;
        }
        if constexpr (checkIsDaughter) {
          auto hfParticle = (*candidate).template mcParticle_as<T>();
          if (jetcandidateutilities::isDaughterParticle(hfParticle, particle.globalIndex())) {
            continue;
          }
        }
      }
    }
    bool isSelected = true;
    if constexpr (jetv0utilities::isV0McTable<U>()) { // note that for V0s the candidate table is given to this function, not a single candidate
      if (candidate != nullptr) {
        for (auto const& cand : (*candidate)) {
          if (cand.mcParticleId() == particle.globalIndex()) {
            isSelected = false;
            break;
          }
          if (!jetv0utilities::v0SelectionForJetFinding(cand, v0PtMin, v0PtMax, v0YMin, v0YMax, v0Index, useV0SignalFlags)) {
            continue;
          }
          auto v0Particle = cand.template mcParticle_as<T>();
          if (jetcandidateutilities::isDaughterParticle(v0Particle, particle.globalIndex())) {
            isSelected = false;
            break;
          }
        }
      }
    }
    if (!isSelected) {
      continue;
    }
    fastjetutilities::fillTracks(particle, inputParticles, particle.globalIndex(), JetConstituentStatus::track, pdgParticle->Mass());
  }
}

template <typename T>
bool isInEtaAcceptance(T const& jet, float jetEtaMin, float jetEtaMax, float etaMin = -0.9, float etaMax = 0.9)
{
  if (jetEtaMin < -98.0) {
    return (jet.eta() >= etaMin + (jet.r() / 100.0) && jet.eta() <= etaMax - (jet.r() / 100.0));
  } else {
    return (jet.eta() >= jetEtaMin && jet.eta() <= jetEtaMax);
  }
}

}; // namespace jetfindingutilities

#endif // PWGJE_CORE_JETFINDINGUTILITIES_H_
