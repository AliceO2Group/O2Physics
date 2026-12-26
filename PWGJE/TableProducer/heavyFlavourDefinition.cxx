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

/// \file heavyFlavourDefinition.cxx
/// \brief Task to produce a table joinable to the jet tables for a flavour definition on MC
/// \author Hanseo Park <hanseo.park@cern.ch>

#include "PWGJE/Core/JetTaggingUtilities.h"
#include "PWGJE/Core/JetUtilities.h"
#include "PWGJE/DataModel/Jet.h"
#include "PWGJE/DataModel/JetReducedData.h"
#include "PWGJE/DataModel/JetTagging.h"

#ifdef PWGJE_BJET_EWCS
#include "PWGJE/TableProducer/Matching/jetMatchingMC.h"
#endif

#include <Framework/ASoA.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/runDataProcessing.h>

#include <cmath>
#include <cstdint>
#include <optional>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;

template <typename JetTableMCD, typename JetTableMCP, typename JetFlavourDefMCD, typename JetFlavourDefMCP,
          typename JetFlavourDefMultipleBMCD, typename JetFlavourDefMultipleBMCP, typename JetBeautyHadronIdsMCP>
struct HeavyFlavourDefinitionTask {

  Produces<JetFlavourDefMCD> flavourTableMCD;
  Produces<JetFlavourDefMCP> flavourTableMCP;
  Produces<JetFlavourDefMultipleBMCD> flavourTableMultipleBMCD;
  Produces<JetFlavourDefMultipleBMCP> flavourTableMultipleBMCP;
  Produces<aod::ChargedMCDetectorLevelJetBeautyHadronIds> beautyHadronIdsTableMCD;
  Produces<JetBeautyHadronIdsMCP> beautyHadronIdsTableMCP;

  Configurable<float> maxDeltaR{"maxDeltaR", 0.25, "maximum distance of jet axis from flavour initiating parton"};
  Configurable<float> hfHadronMatchRadius{"hfHadronMatchRadius", -1.f, "Maximum hadron-jet delta R in MultipleB modes (-1 uses each jet radius)"};
  Configurable<bool> nOpenBFromConstituents{"nOpenBFromConstituents", false, "Count independent open-beauty chains represented by MCP constituents instead of matching B hadrons by distance"};
  Configurable<bool> searchUpToQuark{"searchUpToQuark", true, "Finding first mother in particles to quark"};

  using JetTracksMCD = soa::Join<aod::JetTracksMCD, aod::JTrackPIs>;
  using MatchedMCPJets = soa::Join<JetTableMCP, aod::BJetMCPMatches>;
  Preslice<aod::JetParticles> particlesPerCollision = aod::jmcparticle::mcCollisionId;
  Preslice<soa::Join<aod::JMcParticles, aod::JMcParticlePIs>> particlesPerMcCollision = aod::jmcparticle::mcCollisionId;

  void init(InitContext const&)
  {
    if (hfHadronMatchRadius.value != -1.f && (!std::isfinite(hfHadronMatchRadius.value) || hfHadronMatchRadius.value <= 0.f)) {
      LOGF(fatal, "hfHadronMatchRadius must be -1 (jet radius) or a finite positive delta R");
    }
    if (doprocessMCDByDistanceMultipleB && (doprocessMCDByConstituents || doprocessMCDByDistance)) {
      LOGF(fatal, "processMCDByDistanceMultipleB requires disabling the other MCD flavour processes");
    }
    if (doprocessMCPByDistanceMultipleB && (doprocessMCPByConstituents || doprocessMCPByDistance)) {
      LOGF(fatal, "processMCPByDistanceMultipleB requires disabling the other MCP flavour processes");
    }
  }

  void processDummy(aod::JetCollisions const&)
  {
  }
  PROCESS_SWITCH(HeavyFlavourDefinitionTask, processDummy, "Dummy process", true);

  void processMCDByConstituents(aod::JetCollision const& /*collision*/, JetTableMCD const& mcdjets, JetTracksMCD const& tracks, aod::JetParticles const& particles)
  {
    for (auto const& mcdjet : mcdjets) {
      int8_t origin = jettaggingutilities::mcdJetFromHFShower(mcdjet, tracks, particles, maxDeltaR, searchUpToQuark);
      flavourTableMCD(origin);
    }
  }
  PROCESS_SWITCH(HeavyFlavourDefinitionTask, processMCDByConstituents, "Fill definition of flavour for mcd jets using constituents", false);

  void processMCDByDistance(soa::Join<aod::JCollisions, aod::JCollisionPIs, aod::JMcCollisionLbs>::iterator const& collision, soa::Join<JetTableMCD, aod::BJetMCDMatches> const& mcdjets, soa::Join<JetTableMCP, aod::BJetMCPMatches> const& /*mcpjets*/, aod::JetParticles const& particles) // it used only for charged jets now
  {
    for (auto const& mcdjet : mcdjets) {
      auto const particlesPerColl = particles.sliceBy(particlesPerCollision, collision.mcCollisionId());
      int8_t origin = -1;
      if (mcdjet.has_matchedJetGeo()) {
        for (auto const& mcpjet : mcdjet.template matchedJetGeo_as<soa::Join<JetTableMCP, aod::BJetMCPMatches>>()) {
          if (searchUpToQuark) {
            origin = jettaggingutilities::getJetFlavor(mcpjet, particlesPerColl);
          } else {
            origin = jettaggingutilities::getJetFlavorHadron(mcpjet, particlesPerColl);
          }
        }
      } else {
        origin = JetTaggingSpecies::none;
      }
      flavourTableMCD(origin);
    }
  }
  PROCESS_SWITCH(HeavyFlavourDefinitionTask, processMCDByDistance, "Fill definition of flavour for mcd jets using distance of jet with particles", false);

  auto multipleBFlavour(auto const& jet, aod::JetParticles const& particles) const
  {
    return jettaggingutilities::getJetFlavorHadronMultipleB(jet, particles, hfHadronMatchRadius.value, nOpenBFromConstituents.value);
  }

  void processMCDByDistanceMultipleB(soa::Join<aod::JCollisions, aod::JCollisionPIs, aod::JMcCollisionLbs>::iterator const& collision, soa::Join<JetTableMCD, aod::BJetMCDMatches> const& mcdjets, MatchedMCPJets const& /*mcpjets*/, aod::JetParticles const& particles) // it used only for charged jets now
  {
    for (auto const& mcdjet : mcdjets) {
      jettaggingutilities::JetFlavourMultipleB flavour{.origin = JetTaggingSpecies::none, .nOpenB = -1, .beautyHadronIds = {}};
      int8_t origin = JetTaggingSpecies::none;
      std::optional<typename MatchedMCPJets::iterator> match;
      float bestDistance = 0.f;
      if (collision.has_mcCollision() && mcdjet.has_matchedJetGeo()) {
        for (auto const& mcpjet : mcdjet.template matchedJetGeo_as<MatchedMCPJets>()) {
          if (mcpjet.mcCollisionId() != collision.mcCollisionId() || mcpjet.r() != mcdjet.r()) {
            continue;
          }
          const float distance = jetutilities::deltaR(mcdjet, mcpjet);
          if (std::isfinite(distance) && (!match || distance < bestDistance || (distance == bestDistance && mcpjet.globalIndex() < match->globalIndex()))) {
            match.emplace(mcpjet);
            bestDistance = distance;
          }
        }
      }
      if (match) {
        // Use the same particle-level definition as processMCPByDistanceMultipleB.
        const auto particlesPerColl = particles.sliceBy(particlesPerCollision, match->mcCollisionId());
        flavour = multipleBFlavour(*match, particlesPerColl);
        origin = searchUpToQuark ? jettaggingutilities::getJetFlavor(*match, particlesPerColl) : flavour.origin;
      }
      flavourTableMCD(origin);
      beautyHadronIdsTableMCD(match ? match->globalIndex() : -1, flavour.beautyHadronIds);
      flavourTableMultipleBMCD(flavour.nOpenB, flavour.hasClosedB, flavour.hasOpenBFromClosedB, static_cast<int8_t>(flavour.leadingBPairOrigin), nOpenBFromConstituents.value);
    }
  }
  PROCESS_SWITCH(HeavyFlavourDefinitionTask, processMCDByDistanceMultipleB, "Assign the matched particle jet flavour and open-beauty multiplicity", false);

  void processMCPByConstituents(JetTableMCP const& mcpjets, aod::JetParticles const& particles)
  {
    for (auto const& mcpjet : mcpjets) {
      int8_t origin = jettaggingutilities::mcpJetFromHFShower(mcpjet, particles, maxDeltaR, searchUpToQuark);
      flavourTableMCP(origin);
    }
  }
  PROCESS_SWITCH(HeavyFlavourDefinitionTask, processMCPByConstituents, "Fill definition of flavour for mcp jets using constituents", false);

  void processMCPByDistance(aod::JetMcCollision const& /*mcCollision*/, JetTableMCP const& mcpjets, aod::JetParticles const& particles)
  {
    for (auto const& mcpjet : mcpjets) {
      int8_t origin = -1;
      if (searchUpToQuark) {
        origin = jettaggingutilities::getJetFlavor(mcpjet, particles);
      } else {
        origin = jettaggingutilities::getJetFlavorHadron(mcpjet, particles);
      }
      flavourTableMCP(origin);
    }
  }
  PROCESS_SWITCH(HeavyFlavourDefinitionTask, processMCPByDistance, "Fill definition of flavour for mcp jets using distance of jet with particles", false);

  void processMCPByDistanceMultipleB(aod::JetMcCollision const& /*mcCollision*/, JetTableMCP const& mcpjets, aod::JetParticles const& particles)
  {
    for (auto const& mcpjet : mcpjets) {
      const auto flavour = multipleBFlavour(mcpjet, particles);
      const int8_t origin = searchUpToQuark ? jettaggingutilities::getJetFlavor(mcpjet, particles) : flavour.origin;
      flavourTableMCP(origin);
      flavourTableMultipleBMCP(flavour.nOpenB, flavour.hasClosedB, flavour.hasOpenBFromClosedB, static_cast<int8_t>(flavour.leadingBPairOrigin), nOpenBFromConstituents.value);
      beautyHadronIdsTableMCP(flavour.beautyHadronIds);
    }
  }
  PROCESS_SWITCH(HeavyFlavourDefinitionTask, processMCPByDistanceMultipleB, "Assign particle jet flavour and open-beauty multiplicity", false);
};

#ifdef PWGJE_BJET_EWCS
// Run the standard matching algorithm on the two native EWCS collections.
using EwcsJetMatching = JetMatchingMc<soa::Join<aod::BJetMCDJets, aod::BJetMCDConstituents>,
                                      soa::Join<aod::BJetMCPJets, aod::BJetMCPConstituents>,
                                      aod::BJetMCDMatches, aod::BJetMCPMatches,
                                      aod::JCollisions, aod::JMcCollisions, aod::JDummys>;
#endif

using JetHfDefinitionCharged = HeavyFlavourDefinitionTask<
  soa::Join<aod::BJetMCDJets, aod::BJetMCDConstituents>,
  soa::Join<aod::BJetMCPJets, aod::BJetMCPConstituents>,
  aod::ChargedMCDetectorLevelJetFlavourDef, aod::ChargedMCParticleLevelJetFlavourDef,
  aod::ChargedMCDetectorLevelJetFlavourDefMultipleB, aod::ChargedMCParticleLevelJetFlavourDefMultipleB,
  aod::ChargedMCParticleLevelJetBeautyHadronIds>;

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{
#ifdef PWGJE_BJET_EWCS
    adaptAnalysisTask<EwcsJetMatching>(cfgc, TaskName{"jet-matching-mc-ch-ewcs"}),
#endif
    adaptAnalysisTask<JetHfDefinitionCharged>(cfgc, TaskName{"jet-hf-definition-charged"})}; // o2-linter: disable=name/o2-task
}
