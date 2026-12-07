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
//
/// \file jetDsSpecSubs.cxx
/// \brief Ds-tagged jet analysis with substructure histogram outputs
/// \author Monalisa Melo <monalisa.melo@cern.ch>, Universidade de São Paulo

#include "PWGJE/Core/JetDerivedDataUtilities.h"
#include "PWGJE/Core/JetUtilities.h"
#include "PWGJE/DataModel/Jet.h"
#include "PWGJE/DataModel/JetReducedData.h"

#include "Common/Core/RecoDecay.h"

#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/ConfigContext.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/runDataProcessing.h>

#include <TH1.h>
#include <THnSparse.h>
#include <TVector3.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;

consteval float getValFromBin(int bin)
{
  return static_cast<float>(bin) - 0.5f;
}

enum BinExpColCntr { AllCollisions = 1,
                     Sel8ZCut = 2 };

enum BinMCColCntr {
  AllMCCollisions = 1,
  EventSelection = 2,
  VertexZCut = 3,
  HasMCPDsJet = 4
};

enum BinMCJetCntr {
  MCPJets = 1,
  MCPJetsWithMCDMatch = 2,
  MCDJets = 3,
  MCDJetsWithMCPMatch = 4,
  MatchedPairs = 5
};
// AOD tables for Ds-tagged jet observables
namespace o2::aod
{
namespace jet_ds_output
{
// Jet observables
DECLARE_SOA_COLUMN(JetPt, jetPt, float);
DECLARE_SOA_COLUMN(JetEta, jetEta, float);
DECLARE_SOA_COLUMN(JetPhi, jetPhi, float);
DECLARE_SOA_COLUMN(JetNConst, jetNConst, int);
// Ds observables
DECLARE_SOA_COLUMN(DsPt, dsPt, float);
DECLARE_SOA_COLUMN(DsEta, dsEta, float);
DECLARE_SOA_COLUMN(DsPhi, dsPhi, float);
DECLARE_SOA_COLUMN(DsMass, dsMass, float);
// Ds-jet observables
DECLARE_SOA_COLUMN(ZParallel, zParallel, float);
DECLARE_SOA_COLUMN(DeltaR, deltaR, float);
// MC information
DECLARE_SOA_COLUMN(DsOrigin, dsOrigin, int);
DECLARE_SOA_COLUMN(IsMatched, isMatched, bool);
// Matched MCP <-> MCD observables
// Particle level
DECLARE_SOA_COLUMN(McpJetPt, mcpJetPt, float);
DECLARE_SOA_COLUMN(McpJetEta, mcpJetEta, float);
DECLARE_SOA_COLUMN(McpJetPhi, mcpJetPhi, float);
DECLARE_SOA_COLUMN(McpJetNConst, mcpJetNConst, int);
DECLARE_SOA_COLUMN(McpDsPt, mcpDsPt, float);
DECLARE_SOA_COLUMN(McpDsEta, mcpDsEta, float);
DECLARE_SOA_COLUMN(McpDsPhi, mcpDsPhi, float);
DECLARE_SOA_COLUMN(McpZParallel, mcpZParallel, float);
DECLARE_SOA_COLUMN(McpDeltaR, mcpDeltaR, float);
// Detector level
DECLARE_SOA_COLUMN(McdJetPt, mcdJetPt, float);
DECLARE_SOA_COLUMN(McdJetEta, mcdJetEta, float);
DECLARE_SOA_COLUMN(McdJetPhi, mcdJetPhi, float);
DECLARE_SOA_COLUMN(McdJetNConst, mcdJetNConst, int);
DECLARE_SOA_COLUMN(McdDsPt, mcdDsPt, float);
DECLARE_SOA_COLUMN(McdDsEta, mcdDsEta, float);
DECLARE_SOA_COLUMN(McdDsPhi, mcdDsPhi, float);
DECLARE_SOA_COLUMN(McdDsMass, mcdDsMass, float);
DECLARE_SOA_COLUMN(McdZParallel, mcdZParallel, float);
DECLARE_SOA_COLUMN(McdDeltaR, mcdDeltaR, float);
// MC truth matching information
DECLARE_SOA_COLUMN(DsFlagMcMatchRec, dsFlagMcMatchRec, int);
DECLARE_SOA_COLUMN(DsFlagMcMatchGen, dsFlagMcMatchGen, int);
// MC truth information
DECLARE_SOA_COLUMN(MatchedDsOrigin, matchedDsOrigin, int);
} // namespace jet_ds_output
// Detector-level Ds-tagged jets
DECLARE_SOA_TABLE(DsMCDJetTable, "AOD", "DSMCDJET",
                  jet_ds_output::JetPt,
                  jet_ds_output::JetEta,
                  jet_ds_output::JetPhi,
                  jet_ds_output::JetNConst,
                  jet_ds_output::DsPt,
                  jet_ds_output::DsEta,
                  jet_ds_output::DsPhi,
                  jet_ds_output::DsMass,
                  jet_ds_output::ZParallel,
                  jet_ds_output::DeltaR,
                  jet_ds_output::DsOrigin,
                  jet_ds_output::DsFlagMcMatchRec,
                  jet_ds_output::IsMatched);
// Particle-level Ds-tagged jets
DECLARE_SOA_TABLE(DsMCPJetTable, "AOD", "DSMCPJET",
                  jet_ds_output::JetPt,
                  jet_ds_output::JetEta,
                  jet_ds_output::JetPhi,
                  jet_ds_output::JetNConst,
                  jet_ds_output::DsPt,
                  jet_ds_output::DsEta,
                  jet_ds_output::DsPhi,
                  jet_ds_output::ZParallel,
                  jet_ds_output::DeltaR,
                  jet_ds_output::DsOrigin,
                  jet_ds_output::DsFlagMcMatchGen,
                  jet_ds_output::IsMatched);
// Matched particle-level <-> detector-level Ds-tagged jet pairs
DECLARE_SOA_TABLE(DsMatchedJetTable, "AOD", "DSMATCHJET",
                  // Particle level
                  jet_ds_output::McpJetPt,
                  jet_ds_output::McpJetEta,
                  jet_ds_output::McpJetPhi,
                  jet_ds_output::McpJetNConst,
                  jet_ds_output::McpDsPt,
                  jet_ds_output::McpDsEta,
                  jet_ds_output::McpDsPhi,
                  jet_ds_output::McpZParallel,
                  jet_ds_output::McpDeltaR,
                  // Detector level
                  jet_ds_output::McdJetPt,
                  jet_ds_output::McdJetEta,
                  jet_ds_output::McdJetPhi,
                  jet_ds_output::McdJetNConst,
                  jet_ds_output::McdDsPt,
                  jet_ds_output::McdDsEta,
                  jet_ds_output::McdDsPhi,
                  jet_ds_output::McdDsMass,
                  jet_ds_output::McdZParallel,
                  jet_ds_output::McdDeltaR,
                  // Truth
                  jet_ds_output::MatchedDsOrigin);
// Flat, one-row-per-selected-association outputs for offline analysis.
// IDs are local to the input timeframe; keep the DF/file context when merging.
namespace ds_jet_flat
{
DECLARE_SOA_COLUMN(CollisionIndex, collisionIndex, int64_t);
DECLARE_SOA_COLUMN(JetIndex, jetIndex, int64_t);
DECLARE_SOA_COLUMN(CandidateIndex, candidateIndex, int64_t);
DECLARE_SOA_COLUMN(CollisionZ, collisionZ, float);
DECLARE_SOA_COLUMN(EventWiseSubtracted, eventWiseSubtracted, bool);
DECLARE_SOA_COLUMN(JetPt, jetPt, float);
DECLARE_SOA_COLUMN(JetEta, jetEta, float);
DECLARE_SOA_COLUMN(JetPhi, jetPhi, float);
DECLARE_SOA_COLUMN(JetR, jetR, float);
DECLARE_SOA_COLUMN(JetNConst, jetNConst, int);
DECLARE_SOA_COLUMN(JetMass, jetMass, float);
DECLARE_SOA_COLUMN(Lambda11Tracks, lambda11Tracks, float);
DECLARE_SOA_COLUMN(Lambda21Tracks, lambda21Tracks, float);
DECLARE_SOA_COLUMN(Lambda11PlusDs, lambda11PlusDs, float);
DECLARE_SOA_COLUMN(Lambda21PlusDs, lambda21PlusDs, float);
DECLARE_SOA_COLUMN(DsMass, dsMass, float);
DECLARE_SOA_COLUMN(DsPt, dsPt, float);
DECLARE_SOA_COLUMN(DsEta, dsEta, float);
DECLARE_SOA_COLUMN(DsPhi, dsPhi, float);
DECLARE_SOA_COLUMN(DsY, dsY, float);
DECLARE_SOA_COLUMN(ZParallel, zParallel, float);
DECLARE_SOA_COLUMN(DeltaR, deltaR, float);
DECLARE_SOA_COLUMN(MlScores, mlScores, std::vector<float>);
DECLARE_SOA_COLUMN(MlScore0, mlScore0, float);
DECLARE_SOA_COLUMN(MlScore1, mlScore1, float);
DECLARE_SOA_COLUMN(MlScore2, mlScore2, float);
DECLARE_SOA_COLUMN(MlScoresValid, mlScoresValid, bool);
DECLARE_SOA_COLUMN(DsOrigin, dsOrigin, int);
DECLARE_SOA_COLUMN(FlagMcMatchRec, flagMcMatchRec, int);
DECLARE_SOA_COLUMN(HasMatchedJet, hasMatchedJet, bool);
DECLARE_SOA_COLUMN(McCollisionIndex, mcCollisionIndex, int64_t);
DECLARE_SOA_COLUMN(EventWeight, eventWeight, double);
} // namespace ds_jet_flat
DECLARE_SOA_TABLE(DsDataFlatTable, "AOD", "DSDATAFLAT",
                  ds_jet_flat::CollisionIndex,
                  ds_jet_flat::JetIndex,
                  ds_jet_flat::CandidateIndex,
                  ds_jet_flat::CollisionZ,
                  ds_jet_flat::EventWiseSubtracted,
                  ds_jet_flat::JetPt,
                  ds_jet_flat::JetEta,
                  ds_jet_flat::JetPhi,
                  ds_jet_flat::JetR,
                  ds_jet_flat::JetNConst,
                  ds_jet_flat::JetMass,
                  ds_jet_flat::Lambda11Tracks,
                  ds_jet_flat::Lambda21Tracks,
                  ds_jet_flat::Lambda11PlusDs,
                  ds_jet_flat::Lambda21PlusDs,
                  ds_jet_flat::DsMass,
                  ds_jet_flat::DsPt,
                  ds_jet_flat::DsEta,
                  ds_jet_flat::DsPhi,
                  ds_jet_flat::DsY,
                  ds_jet_flat::ZParallel,
                  ds_jet_flat::DeltaR,
                  ds_jet_flat::MlScores,
                  ds_jet_flat::MlScore0,
                  ds_jet_flat::MlScore1,
                  ds_jet_flat::MlScore2,
                  ds_jet_flat::MlScoresValid,
                  ds_jet_flat::DsOrigin,
                  ds_jet_flat::FlagMcMatchRec,
                  ds_jet_flat::HasMatchedJet,
                  ds_jet_flat::McCollisionIndex,
                  ds_jet_flat::EventWeight);
DECLARE_SOA_TABLE(DsMCDFlatTable, "AOD", "DSMCDMLFLAT",
                  ds_jet_flat::CollisionIndex,
                  ds_jet_flat::JetIndex,
                  ds_jet_flat::CandidateIndex,
                  ds_jet_flat::CollisionZ,
                  ds_jet_flat::EventWiseSubtracted,
                  ds_jet_flat::JetPt,
                  ds_jet_flat::JetEta,
                  ds_jet_flat::JetPhi,
                  ds_jet_flat::JetR,
                  ds_jet_flat::JetNConst,
                  ds_jet_flat::JetMass,
                  ds_jet_flat::Lambda11Tracks,
                  ds_jet_flat::Lambda21Tracks,
                  ds_jet_flat::Lambda11PlusDs,
                  ds_jet_flat::Lambda21PlusDs,
                  ds_jet_flat::DsMass,
                  ds_jet_flat::DsPt,
                  ds_jet_flat::DsEta,
                  ds_jet_flat::DsPhi,
                  ds_jet_flat::DsY,
                  ds_jet_flat::ZParallel,
                  ds_jet_flat::DeltaR,
                  ds_jet_flat::MlScores,
                  ds_jet_flat::MlScore0,
                  ds_jet_flat::MlScore1,
                  ds_jet_flat::MlScore2,
                  ds_jet_flat::MlScoresValid,
                  ds_jet_flat::DsOrigin,
                  ds_jet_flat::FlagMcMatchRec,
                  ds_jet_flat::HasMatchedJet,
                  ds_jet_flat::McCollisionIndex,
                  ds_jet_flat::EventWeight);

namespace ds_jet_generated
{
DECLARE_SOA_COLUMN(Source, source, int);
DECLARE_SOA_COLUMN(McCollisionIndex, mcCollisionIndex, int64_t);
DECLARE_SOA_COLUMN(JetIndex, jetIndex, int64_t);
DECLARE_SOA_COLUMN(CandidateIndex, candidateIndex, int64_t);
DECLARE_SOA_COLUMN(CollisionZ, collisionZ, float);
DECLARE_SOA_COLUMN(EventWeight, eventWeight, double);
DECLARE_SOA_COLUMN(JetPt, jetPt, float);
DECLARE_SOA_COLUMN(JetEta, jetEta, float);
DECLARE_SOA_COLUMN(JetPhi, jetPhi, float);
DECLARE_SOA_COLUMN(JetR, jetR, float);
DECLARE_SOA_COLUMN(JetNConst, jetNConst, int);
DECLARE_SOA_COLUMN(JetMass, jetMass, float);
DECLARE_SOA_COLUMN(Lambda11Tracks, lambda11Tracks, float);
DECLARE_SOA_COLUMN(Lambda21Tracks, lambda21Tracks, float);
DECLARE_SOA_COLUMN(Lambda11PlusDs, lambda11PlusDs, float);
DECLARE_SOA_COLUMN(Lambda21PlusDs, lambda21PlusDs, float);
DECLARE_SOA_COLUMN(DsPt, dsPt, float);
DECLARE_SOA_COLUMN(DsEta, dsEta, float);
DECLARE_SOA_COLUMN(DsPhi, dsPhi, float);
DECLARE_SOA_COLUMN(DsY, dsY, float);
DECLARE_SOA_COLUMN(ZParallel, zParallel, float);
DECLARE_SOA_COLUMN(DeltaR, deltaR, float);
DECLARE_SOA_COLUMN(DsOrigin, dsOrigin, int);
DECLARE_SOA_COLUMN(FlagMcMatchGen, flagMcMatchGen, int);
DECLARE_SOA_COLUMN(HasMatchedJet, hasMatchedJet, bool);
} // namespace ds_jet_generated
DECLARE_SOA_TABLE(DsMCPFlatTable, "AOD", "DSMCPFLAT",
                  ds_jet_generated::Source,
                  ds_jet_generated::McCollisionIndex,
                  ds_jet_generated::JetIndex,
                  ds_jet_generated::CandidateIndex,
                  ds_jet_generated::CollisionZ,
                  ds_jet_generated::EventWeight,
                  ds_jet_generated::JetPt,
                  ds_jet_generated::JetEta,
                  ds_jet_generated::JetPhi,
                  ds_jet_generated::JetR,
                  ds_jet_generated::JetNConst,
                  ds_jet_generated::JetMass,
                  ds_jet_generated::Lambda11Tracks,
                  ds_jet_generated::Lambda21Tracks,
                  ds_jet_generated::Lambda11PlusDs,
                  ds_jet_generated::Lambda21PlusDs,
                  ds_jet_generated::DsPt,
                  ds_jet_generated::DsEta,
                  ds_jet_generated::DsPhi,
                  ds_jet_generated::DsY,
                  ds_jet_generated::ZParallel,
                  ds_jet_generated::DeltaR,
                  ds_jet_generated::DsOrigin,
                  ds_jet_generated::FlagMcMatchGen,
                  ds_jet_generated::HasMatchedJet);
namespace ds_jet_mc_event
{
DECLARE_SOA_COLUMN(Source, source, int);
DECLARE_SOA_COLUMN(McCollisionIndex, mcCollisionIndex, int64_t);
DECLARE_SOA_COLUMN(CollisionZ, collisionZ, float);
DECLARE_SOA_COLUMN(EventWeight, eventWeight, double);
DECLARE_SOA_COLUMN(PassEventSelection, passEventSelection, bool);
DECLARE_SOA_COLUMN(PassVertex, passVertex, bool);
}
DECLARE_SOA_TABLE(DsMCEventTable, "AOD", "DSMCEVENT",
                  ds_jet_mc_event::Source,
                  ds_jet_mc_event::McCollisionIndex,
                  ds_jet_mc_event::CollisionZ,
                  ds_jet_mc_event::EventWeight,
                  ds_jet_mc_event::PassEventSelection,
                  ds_jet_mc_event::PassVertex);
namespace ds_jet_match_link
{
DECLARE_SOA_COLUMN(McCollisionIndex, mcCollisionIndex, int64_t);
DECLARE_SOA_COLUMN(RecoCollisionIndex, recoCollisionIndex, int64_t);
DECLARE_SOA_COLUMN(McpJetIndex, mcpJetIndex, int64_t);
DECLARE_SOA_COLUMN(McpCandidateIndex, mcpCandidateIndex, int64_t);
DECLARE_SOA_COLUMN(McdJetIndex, mcdJetIndex, int64_t);
DECLARE_SOA_COLUMN(McdCandidateIndex, mcdCandidateIndex, int64_t);
DECLARE_SOA_COLUMN(EventWeight, eventWeight, double);
DECLARE_SOA_COLUMN(McpJetMass, mcpJetMass, float);
DECLARE_SOA_COLUMN(McpLambda11Tracks, mcpLambda11Tracks, float);
DECLARE_SOA_COLUMN(McpLambda21Tracks, mcpLambda21Tracks, float);
DECLARE_SOA_COLUMN(McpLambda11PlusDs, mcpLambda11PlusDs, float);
DECLARE_SOA_COLUMN(McpLambda21PlusDs, mcpLambda21PlusDs, float);
DECLARE_SOA_COLUMN(McdJetMass, mcdJetMass, float);
DECLARE_SOA_COLUMN(McdLambda11Tracks, mcdLambda11Tracks, float);
DECLARE_SOA_COLUMN(McdLambda21Tracks, mcdLambda21Tracks, float);
DECLARE_SOA_COLUMN(McdLambda11PlusDs, mcdLambda11PlusDs, float);
DECLARE_SOA_COLUMN(McdLambda21PlusDs, mcdLambda21PlusDs, float);
}
DECLARE_SOA_TABLE(DsMatchLinkTable, "AOD", "DSMATCHLINK",
                  ds_jet_match_link::McCollisionIndex,
                  ds_jet_match_link::RecoCollisionIndex,
                  ds_jet_match_link::McpJetIndex,
                  ds_jet_match_link::McpCandidateIndex,
                  ds_jet_match_link::McdJetIndex,
                  ds_jet_match_link::McdCandidateIndex,
                  ds_jet_match_link::EventWeight,
                  ds_jet_match_link::McpJetMass,
                  ds_jet_match_link::McpLambda11Tracks,
                  ds_jet_match_link::McpLambda21Tracks,

                  ds_jet_match_link::McpLambda11PlusDs,
                  ds_jet_match_link::McpLambda21PlusDs,
                  ds_jet_match_link::McdJetMass,
                  ds_jet_match_link::McdLambda11Tracks,
                  ds_jet_match_link::McdLambda21Tracks,

                  ds_jet_match_link::McdLambda11PlusDs,
                  ds_jet_match_link::McdLambda21PlusDs);
} // namespace o2::aod

struct JetDsSpecSubs {

  // Type definitions
  Produces<aod::DsMCPFlatTable> outputMCPFlat;
  Produces<aod::DsMCEventTable> outputMCEvents;
  Produces<aod::DsMatchLinkTable> outputMatchLinks;
  Produces<aod::DsDataFlatTable> outputDataFlat;
  Produces<aod::DsMCDFlatTable> outputMCDFlat;
  Produces<aod::DsMCDJetTable> outputMCDJets;
  Produces<aod::DsMCPJetTable> outputMCPJets;
  Produces<aod::DsMatchedJetTable> outputMatchedJets;

  using DsCandidatesData = aod::CandidatesDsData;
  using DsCandidatesMCD = aod::CandidatesDsMCD;
  using DsCandidatesMCP = aod::CandidatesDsMCP;

  using DsDataJets = soa::Join<aod::DsChargedJets, aod::DsChargedJetConstituents>;
  using DsMCDJets = soa::Join<aod::DsChargedMCDetectorLevelJets, aod::DsChargedMCDetectorLevelJetConstituents, aod::DsChargedMCDetectorLevelJetsMatchedToDsChargedMCParticleLevelJets>;
  using DsMCPJets = soa::Join<aod::DsChargedMCParticleLevelJets, aod::DsChargedMCParticleLevelJetConstituents, aod::DsChargedMCParticleLevelJetsMatchedToDsChargedMCDetectorLevelJets>;

  using DsMCPJetsOnTheFly = soa::Join<aod::DsChargedMCParticleLevelJets, aod::DsChargedMCParticleLevelJetConstituents>;

  using DsDataJetsEWS = soa::Join<
    aod::DsChargedEventWiseSubtractedJets,
    aod::DsChargedEventWiseSubtractedJetConstituents>;

  // Inclusive charged jets
  using ChargedJets = soa::Join<aod::ChargedJets, aod::ChargedJetConstituents>;
  using ChargedJetsEWS = soa::Join<aod::ChargedEventWiseSubtractedJets, aod::ChargedEventWiseSubtractedJetConstituents>;

  // Slices for access to proper HF MCD jet collision that is associated to MCCollision
  PresliceUnsorted<aod::JetCollisionsMCD> collisionsPerMCCollisionPreslice = aod::jmccollisionlb::mcCollisionId;
  Preslice<DsMCDJets> dsMCDJetsPerEXPCollisionPreslice = aod::jet::collisionId;
  // Preslice<DsMCDJetsEWS> dsMCDJetsEWSPerEXPCollisionPreslice = aod::jet::collisionId;
  Preslice<DsMCPJets> dsMCPJetsPerMCCollisionPreslice = aod::jet::mcCollisionId;
  // Preslice<DsMCPJetsEWS> dsMCPJetsEWSPerMCCollisionPreslice = aod::jet::mcCollisionId;

  // Event configurables
  Configurable<float> vertexZCut{"vertexZCut", 10.0f, "Accepted z-vertex range"};
  Configurable<float> jetPtMin{"jetPtMin", 3.0, "minimum jet pT cut"};
  // Configurable<float> jetR{"jetR", 0.4, "jet resolution parameter"};

  Configurable<std::string> eventSelections{"eventSelections", "sel8", "choose event selection"};
  Configurable<std::string> trackSelections{"trackSelections", "globalTracks", "set track selections"};

  // Event-wise constituent subtraction jet tables
  // Configurable<float> centralityMin{"centralityMin", -999.f, "Minimum FT0M centrality"};
  // Configurable<float> centralityMax{"centralityMax", 999.f, "Maximum FT0M centrality"};

  // Optional ML study: class indices must be checked in the model configuration.
  // Disabled by default so that existing productions keep the same behaviour.
  Configurable<bool> fillMlHistograms{"fillMlHistograms", false, "Store joint mass, kinematics and ML scores"};
  Configurable<int> mlBackgroundIndex{"mlBackgroundIndex", -1, "Index of the background score in mlScores"};
  Configurable<int> mlNonPromptIndex{"mlNonPromptIndex", -1, "Index of the non-prompt score in mlScores"};

  Configurable<bool> fillFlatTables{"fillFlatTables", true, "Write candidate-jet flat tables with all available ML scores"};

  // internals
  std::vector<int> eventSelectionBits;
  int trackSelection = -1;

  // Filters
  // Filter jetCuts = aod::jet::pt > jetPtMin&& aod::jet::r == nround(jetR.node() * 100.0f);
  Filter jetCuts = aod::jet::pt > jetPtMin;

  // Filtered jet tables
  using FilteredDsDataJets = soa::Filtered<DsDataJets>;
  using FilteredDsMCDJets = soa::Filtered<DsMCDJets>;
  using FilteredDsMCPJets = soa::Filtered<DsMCPJets>;

  using FilteredDsDataJetsEWS = soa::Filtered<DsDataJetsEWS>;
  // using FilteredDsMCDJetsEWS = soa::Filtered<DsMCDJetsEWS>;
  // using FilteredDsMCPJetsEWS = soa::Filtered<DsMCPJetsEWS>;

  // Filtered inclusive charged jets
  using FilteredChargedJets = soa::Filtered<ChargedJets>;
  using FilteredChargedJetsEWS = soa::Filtered<ChargedJetsEWS>;

  using FilteredDsMCPJetsOnTheFly = soa::Filtered<DsMCPJetsOnTheFly>;

  //=======================
  // Histogram definitions
  //=======================
  HistogramRegistry registry;

  // Check the two requested scores before filling the optional ML histograms.
  // Status: 1 = stored, 2 = empty vector, 3 = missing index, 4 = invalid value.
  template <typename TCandidate>
  int readMlScores(TCandidate const& candidate, float& background, float& nonPrompt)
  {
    const auto scores = candidate.mlScores();

    if (scores.size() == 0) {
      return 2;
    }

    const int backgroundIndex = mlBackgroundIndex;
    const int nonPromptIndex = mlNonPromptIndex;

    if (backgroundIndex < 0 || nonPromptIndex < 0 ||
        static_cast<size_t>(backgroundIndex) >= scores.size() ||
        static_cast<size_t>(nonPromptIndex) >= scores.size()) {
      return 3;
    }

    background = scores[backgroundIndex];
    nonPrompt = scores[nonPromptIndex];

    if (!std::isfinite(background) || !std::isfinite(nonPrompt) ||
        background < 0.f || background > 1.f ||
        nonPrompt < 0.f || nonPrompt > 1.f) {
      return 4;
    }

    // ROOT puts the upper edge in overflow: retain scores equal to 1
    // in the last regular bin, without changing any selection.
    if (background == 1.f) {
      background = std::nextafter(1.f, 0.f);
    }
    if (nonPrompt == 1.f) {
      nonPrompt = std::nextafter(1.f, 0.f);
    }

    return 1;
  }

  // Missing scores must not reject an otherwise accepted candidate.
  // Preserve all score values and their order; class names require model metadata.
  template <typename TOutput, typename TCollision, typename TJet, typename TCandidate>
  void fillRecoFlat(TOutput& output, TCollision const& collision, TJet const& jet,
                    TCandidate const& candidate, float z, float dr,
                    float angularity11, float angularity21, bool eventWise,
                    int origin, int flag, bool matched, int64_t mcCollisionIndex = -1, double eventWeight = 1.)
  {
    if (!fillFlatTables) {
      return;
    }
    std::vector<float> scores;
    for (const auto score : candidate.mlScores()) {
      scores.push_back(score);
    }
    bool valid = !scores.empty();
    for (const auto score : scores) {
      valid = valid && std::isfinite(score) && score >= 0.f && score <= 1.f;
    }
    const float missing = std::numeric_limits<float>::quiet_NaN();

    const float s0 = scores.size() > 0 ? scores[0] : missing;
    const float s1 = scores.size() > 1 ? scores[1] : missing;
    const float s2 = scores.size() > 2 ? scores[2] : missing;

    output(collision.globalIndex(), jet.globalIndex(), candidate.globalIndex(),
           collision.posZ(), eventWise, jet.pt(), jet.eta(), jet.phi(), jet.r() / 100.f,
           static_cast<int>(jet.template tracks_as<aod::JetTracks>().size() + jet.candidatesIds().size()),
           jet.mass(), angularity11, angularity21,
           lambdaPlusDs(jet, jet.template tracks_as<aod::JetTracks>(), candidate, 1.f),
           lambdaPlusDs(jet, jet.template tracks_as<aod::JetTracks>(), candidate, 2.f),
           candidate.m(), candidate.pt(), candidate.eta(), candidate.phi(), candidate.y(),
           z, dr, scores, s0, s1, s2, valid, origin, flag, matched, mcCollisionIndex, eventWeight);
  }

  // Angularities 
  template <typename TJet, typename TTracks, typename TCandidate>
  float lambdaPlusDs(TJet const& jet, TTracks const& tracks, TCandidate const& cand, float alpha)
  {
    const float legacy = computeLambda(jet, tracks, alpha, 1.f);
    const float radius = jet.r() / 100.f;
    if (legacy < 0.f || jet.pt() <= 0.f || radius <= 0.f) {
      return -1.f;
    }
    return legacy + cand.pt() / jet.pt() * std::pow(jetutilities::deltaR(jet, cand) / radius, alpha);
  }

  template <typename TCollision, typename TJet, typename TCandidate>
  void fillGeneratedFlat(TCollision const& collision, TJet const& jet, TCandidate const& candidate,
                         float z, float dr, int source, bool matched)
  {
    if (!fillFlatTables) {
      return;
    }
    const auto particles = jet.template tracks_as<aod::JetParticles>();

    outputMCPFlat(source, collision.globalIndex(), jet.globalIndex(), candidate.globalIndex(),
                  collision.posZ(), static_cast<double>(collision.weight()),
                  jet.pt(), jet.eta(), jet.phi(), jet.r() / 100.f,
                  static_cast<int>(particles.size() + jet.candidatesIds().size()),
                  jet.mass(), computeLambda(jet, particles, 1.f, 1.f),
                  computeLambda(jet, particles, 2.f, 1.f),
                  lambdaPlusDs(jet, particles, candidate, 1.f), lambdaPlusDs(jet, particles, candidate, 2.f),
                  candidate.pt(), candidate.eta(), candidate.phi(), candidate.y(), z, dr,
                  static_cast<int>(candidate.originMcGen()), static_cast<int>(candidate.flagMcMatchGen()), matched);
  }

  void addInclusiveQAHistograms()
  {
    registry.add("h_collisions", "event status;event status;entries", {HistType::kTH1F, {{10, 0., 10.}}});

    // Track QA
    registry.add("h_track_pt", ";#it{p}_{T,track};entries", {HistType::kTH1F, {{200, 0., 200.}}});
    registry.add("h_track_eta", ";#eta_{track};entries", {HistType::kTH1F, {{100, -1., 1.}}});
    registry.add("h_track_phi", ";#varphi_{track};entries", {HistType::kTH1F, {{80, -1., 7.}}});

    // Inclusive charged-jet QA
    registry.add("h_njets_inclusive", ";Number of charged jets per event;Events", {HistType::kTH1F, {{100, 0., 100.}}});
    registry.add("h_jet_pt_inclusive", ";#it{p}_{T,jet} (GeV/#it{c});Entries", {HistType::kTH1F, {{200, 0., 200.}}});
    registry.add("h_jet_eta_inclusive", ";#eta_{jet};Entries", {HistType::kTH1F, {{100, -1., 1.}}});
    registry.add("h_jet_phi_inclusive", ";#varphi_{jet} (rad);Entries", {HistType::kTH1F, {{80, -1., 7.}}});
    registry.add("h_jet_mass_inclusive", ";#it{m}_{jet} (GeV/#it{c}^{2});Entries", {HistType::kTH1F, {{120, 0., 60.}}});
    registry.add("h_jet_nconst_inclusive", ";Jet constituents;Entries", {HistType::kTH1F, {{100, 0., 100.}}});
    registry.add("h_lambda11_inclusive", ";#lambda_{1}^{1};Entries", {HistType::kTH1F, {{100, 0., 1.}}});
    registry.add("h_lambda21_inclusive", ";#lambda_{2}^{1};Entries", {HistType::kTH1F, {{100, 0., 1.}}});
  }

  void addDataHistograms()
  {
    registry.add("h_event_counter_data", ";Selection step;Events", {HistType::kTH1F, {{3, 0.5, 3.5}}});
    // Jet QA
    registry.add("h_jet_pt_data", "jet pT;#it{p}_{T,jet} (GeV/#it{c});entries", {HistType::kTH1F, {{200, 0., 200.}}});
    registry.add("h_jet_eta_data", "jet #eta;#eta_{jet};entries", {HistType::kTH1F, {{100, -1., 1.}}});
    registry.add("h_jet_phi_data", "jet #phi;#varphi_{jet};entries", {HistType::kTH1F, {{80, -1., 7.}}});
    // Ds QA
    registry.add("h_ds_mass_data", ";m_{D_{S}} (GeV/#it{c}^{2});entries", {HistType::kTH1F, {{350, 1.6, 2.3}}});
    registry.add("h_ds_pt_data", ";#it{p}_{T,D_{S}} (GeV/#it{c});entries", {HistType::kTH1F, {{100, 0., 50.}}});
    registry.add("h_ds_eta_data", ";#eta_{D_{S}};entries", {HistType::kTH1F, {{100, -1., 1.}}});
    registry.add("h_ds_phi_data", ";#varphi_{D_{S}};entries", {HistType::kTH1F, {{80, -1., 7.}}});
    // Ds-tagged jet observables
    registry.add("h_ds_jet_projection_data", ";z^{D_{S},jet}_{||};entries", {HistType::kTH1F, {{200, 0., 1.}}});
    registry.add("h_ds_jet_distance_data", ";#DeltaR_{D_{S},jet};entries", {HistType::kTH1F, {{200, 0., 1.}}});
    registry.add("h_ds_jet_mass_data", ";m_{jet}^{ch} (GeV/#it{c}^{2});entries", {HistType::kTH1F, {{300, 0., 25.}}});
    registry.add("h_ds_jet_lambda11_data", ";#lambda_{1}^{1};entries", {HistType::kTH1F, {{200, 0., 1.}}});
    registry.add("h_ds_jet_lambda21_data", ";#lambda_{2}^{1};entries", {HistType::kTH1F, {{200, 0., 1.}}});
    // Main data sparse
    registry.add("hSparse_ds_data", ";m_{D_{S}};#it{p}_{T,D_{S}};#it{p}_{T,jet};z^{D_{S},jet}_{||};#DeltaR_{D_{S},jet}", {HistType::kTHnSparseF, {{350, 1.6, 2.3}, {100, 0., 50.}, {100, 0., 100.}, {200, 0., 1.}, {200, 0., 1.}}});

    auto hEventCounter = registry.get<TH1>(HIST("h_event_counter_data"));
    hEventCounter->GetXaxis()->SetBinLabel(1, "Input collisions");
    hEventCounter->GetXaxis()->SetBinLabel(2, "Event selection");
    hEventCounter->GetXaxis()->SetBinLabel(3, "|z| < 10 cm");

    if (fillMlHistograms) {
      // Joint axes allow a mass fit for each ML selection and kinematic bin.
      registry.add(
        "hSparse_ds_data_ml",
        ";m_{D_{s}};p_{T,D_{s}};p_{T,jet};z_{||};ML background;ML non-prompt",
        {HistType::kTHnSparseD,
         {{350, 1.6, 2.3},
          {100, 0., 50.},
          {100, 0., 100.},
          {200, 0., 1.},
          {100, 0., 1.},
          {100, 0., 1.}}},
        true);

      registry.add("h_ml_status_data", ";ML score status;Candidates in jets", {HistType::kTH1D, {{4, 0.5, 4.5}}});
      auto status = registry.get<TH1>(HIST("h_ml_status_data"));
      status->GetXaxis()->SetBinLabel(1, "Stored");
      status->GetXaxis()->SetBinLabel(2, "Empty scores");
      status->GetXaxis()->SetBinLabel(3, "Missing index");
      status->GetXaxis()->SetBinLabel(4, "Invalid score");
    }
  }

  void addMCEfficiencyHistograms()
  {
    // General MC counters
    registry.add("hMCJetCounter", "N_{jet};", {HistType::kTH1F, {{5, 0., 5.}}});
    registry.add("hMCColCounter", "N_{collisions};", {HistType::kTH1F, {{4, 0., 4.}}});
    // Detector-level: all MCD Ds-tagged jets
    // Detector-level jet QA
    registry.add("h_jet_pt_mcd", "detector-level jet pT;#it{p}_{T,jet}^{det} (GeV/#it{c});entries", {HistType::kTH1F, {{100, 0., 100.}}});
    registry.add("h_jet_eta_mcd", "detector-level jet #eta;#eta_{jet}^{det};entries", {HistType::kTH1F, {{100, -1., 1.}}});
    registry.add("h_jet_phi_mcd", "detector-level jet #varphi;#varphi_{jet}^{det};entries", {HistType::kTH1F, {{80, -1., 7.}}});
    // Detector-level Ds QA
    registry.add("h_ds_pt_mcd", ";#it{p}_{T,D_{S}}^{det} (GeV/#it{c});entries", {HistType::kTH1F, {{100, 0., 50.}}});
    registry.add("h_ds_eta_mcd", ";#eta_{D_{S}}^{det};entries", {HistType::kTH1F, {{60, -1., 1.}}});
    registry.add("h_ds_phi_mcd", ";#varphi_{D_{S}}^{det};entries", {HistType::kTH1F, {{80, -1., 7.}}});
    registry.add("h_ds_mass_mcd", ";m_{D_{S}}^{det} (GeV/#it{c}^{2});entries", {HistType::kTH1F, {{350, 1.6, 2.3}}});
    // Detector-level sparse histograms
    registry.add(
      "hSparse_ds_mcd1",
      ";m_{D_{S}}^{rec};"
      "#it{p}_{T,D_{S}}^{det};"
      "#it{p}_{T,jet}^{det};"
      "z^{D_{S},jet}_{||,det};"
      "Origin(D_{S});"
      "flagMcMatchRec;"
      "Jet matching status",
      {HistType::kTHnSparseF,
       {{350, 1.6, 2.3},
        {100, 0., 50.},
        {100, 0., 100.},
        {200, 0., 1.},
        {3, -0.5, 2.5},
        {21, -10.5, 10.5},
        {2, -0.5, 1.5}}});

    registry.add(
      "hSparse_ds_mcd2",
      ";#it{p}_{T,D_{S}}^{det};#it{p}_{T,jet}^{det};#DeltaR_{D_{S},jet}^{det}",
      {HistType::kTHnSparseF,
       {{100, 0., 50.},
        {100, 0., 100.},
        {200, 0., 1.}}});

    registry.add(
      "hSparse_ds_mcd3",
      ";#it{p}_{T,jet}^{det};z^{D_{S},jet}_{||,det};#DeltaR_{D_{S},jet}^{det}",
      {HistType::kTHnSparseF,
       {{100, 0., 100.},
        {200, 0., 1.},
        {200, 0., 1.}}});

    // Particle-level: all MCP Ds-tagged jets
    // Particle-level jet QA
    registry.add("h_jet_pt_mcp", "particle-level jet pT;#it{p}_{T,jet}^{part} (GeV/#it{c});entries", {HistType::kTH1F, {{100, 0., 100.}}});
    registry.add("h_jet_eta_mcp", "particle-level jet #eta;#eta_{jet}^{part};entries", {HistType::kTH1F, {{100, -1., 1.}}});
    registry.add("h_jet_phi_mcp", "particle-level jet #varphi;#varphi_{jet}^{part};entries", {HistType::kTH1F, {{80, -1., 7.}}});
    // Particle-level Ds QA
    registry.add("h_ds_pt_mcp", ";#it{p}_{T,D_{S}}^{part} (GeV/#it{c});entries", {HistType::kTH1F, {{100, 0., 50.}}});
    registry.add("h_ds_eta_mcp", ";#eta_{D_{S}}^{part};entries", {HistType::kTH1F, {{60, -1., 1.}}});
    registry.add("h_ds_phi_mcp", ";#varphi_{D_{S}}^{part};entries", {HistType::kTH1F, {{80, -1., 7.}}});

    // Particle-level sparse with origin and matching status
    registry.add(
      "hSparse_ds_mcp",
      ";#it{p}_{T,D_{S}}^{part};"
      "#it{p}_{T,jet}^{part};"
      "z^{D_{S},jet}_{||,part};"
      "#DeltaR_{D_{S},jet}^{part};"
      "Origin(D_{S});"
      "flagMcMatchGen;"
      "Jet matching status",
      {HistType::kTHnSparseF,
       {{100, 0., 50.},
        {100, 0., 100.},
        {200, 0., 1.},
        {200, 0., 1.},
        {3, -0.5, 2.5},
        {21, -10.5, 10.5},
        {2, -0.5, 1.5}}});

    // Matched detector-level Ds-tagged jets
    // Matched detector-level jet QA
    registry.add("h_jet_pt_mcd_matched", "matched detector-level jet pT;#it{p}_{T,jet}^{det} (GeV/#it{c});entries", {HistType::kTH1F, {{100, 0., 100.}}});
    registry.add("h_jet_eta_mcd_matched", "matched detector-level jet #eta;#eta_{jet}^{det};entries", {HistType::kTH1F, {{100, -1., 1.}}});
    registry.add("h_jet_phi_mcd_matched", "matched detector-level jet #varphi;#varphi_{jet}^{det};entries", {HistType::kTH1F, {{80, -1., 7.}}});
    // Matched detector-level Ds QA
    registry.add("h_ds_pt_mcd_matched", ";#it{p}_{T,D_{S}}^{det} (GeV/#it{c});entries", {HistType::kTH1F, {{100, 0., 50.}}});
    registry.add("h_ds_eta_mcd_matched", ";#eta_{D_{S}}^{det};entries", {HistType::kTH1F, {{60, -1., 1.}}});
    registry.add("h_ds_phi_mcd_matched", ";#varphi_{D_{S}}^{det};entries", {HistType::kTH1F, {{80, -1., 7.}}});
    registry.add("h_ds_mass_mcd_matched", ";m_{D_{S}}^{det} (GeV/#it{c}^{2});entries", {HistType::kTH1F, {{350, 1.6, 2.3}}});
    // Matched detector-level sparse histograms
    registry.add(
      "hSparse_ds_mcd_matched1",
      ";m_{D_{S}}^{rec};#it{p}_{T,D_{S}}^{det};#it{p}_{T,jet}^{det};z^{D_{S},jet}_{||,det};Origin(D_{S})",
      {HistType::kTHnSparseF,
       {{350, 1.6, 2.3},
        {100, 0., 50.},
        {100, 0., 100.},
        {200, 0., 1.},
        {3, -0.5, 2.5}}});

    registry.add(
      "hSparse_ds_mcd_matched2",
      ";#it{p}_{T,D_{S}}^{det};#it{p}_{T,jet}^{det};#DeltaR_{D_{S},jet}^{det}",
      {HistType::kTHnSparseF,
       {{100, 0., 50.},
        {100, 0., 100.},
        {200, 0., 1.}}});

    registry.add(
      "hSparse_ds_mcd_matched3",
      ";#it{p}_{T,jet}^{det};z^{D_{S},jet}_{||,det};#DeltaR_{D_{S},jet}^{det}",
      {HistType::kTHnSparseF,
       {{100, 0., 100.},
        {200, 0., 1.},
        {200, 0., 1.}}});

    // MCP <-> MCD matched response
    registry.add(
      "hSparseMatchedJets",
      "Matched Ds-tagged jets;#it{p}_{T,jet}^{part};#it{p}_{T,jet}^{det};#it{p}_{T,D_{S}}^{part};#it{p}_{T,D_{S}}^{det};z_{||}^{part};z_{||}^{det};Origin(D_{S});flagMcMatchRec",
      {HistType::kTHnSparseF,
       {{100, 0., 100.},
        {100, 0., 100.},
        {100, 0., 50.},
        {100, 0., 50.},
        {200, 0., 1.},
        {200, 0., 1.},
        {3, -0.5, 2.5},
        {21, -10.5, 10.5}}});

    // Counter labels
    auto mcCollisionCounter = registry.get<TH1>(HIST("hMCColCounter"));
    mcCollisionCounter->GetXaxis()->SetBinLabel(BinMCColCntr::AllMCCollisions, "All MC collisions");
    mcCollisionCounter->GetXaxis()->SetBinLabel(BinMCColCntr::EventSelection, "Event selection");
    mcCollisionCounter->GetXaxis()->SetBinLabel(BinMCColCntr::VertexZCut, "|z_{vtx}| < cut");
    mcCollisionCounter->GetXaxis()->SetBinLabel(BinMCColCntr::HasMCPDsJet, "Has MCP D_{s}-jet");

    auto jetCounter = registry.get<TH1>(HIST("hMCJetCounter"));
    jetCounter->GetXaxis()->SetBinLabel(BinMCJetCntr::MCPJets, "MCP Ds-jets");
    jetCounter->GetXaxis()->SetBinLabel(BinMCJetCntr::MCPJetsWithMCDMatch, "MCP jets w/ MCD match");
    jetCounter->GetXaxis()->SetBinLabel(BinMCJetCntr::MCDJets, "MCD Ds-jets");
    jetCounter->GetXaxis()->SetBinLabel(BinMCJetCntr::MCDJetsWithMCPMatch, "MCD jets w/ MCP match");
    jetCounter->GetXaxis()->SetBinLabel(BinMCJetCntr::MatchedPairs, "MCP-MCD pairs");

    // Matching-status labels
    auto hSparseMCD = registry.get<THnSparse>(HIST("hSparse_ds_mcd1"));
    hSparseMCD->GetAxis(6)->SetBinLabel(1, "Unmatched");
    hSparseMCD->GetAxis(6)->SetBinLabel(2, "Matched");

    auto hSparseMCP = registry.get<THnSparse>(HIST("hSparse_ds_mcp"));
    hSparseMCP->GetAxis(6)->SetBinLabel(1, "Unmatched");
    hSparseMCP->GetAxis(6)->SetBinLabel(2, "Matched");

    if (fillMlHistograms) {
      // All reconstructed jets from the existing loop, without requiring a matched jet.
      // Origin: 0 = other, 1 = prompt, 2 = non-prompt. Keep the decay-match flag too.
      registry.add(
        "hSparse_ds_mcd_ml",
        ";m_{D_{s}};p_{T,D_{s}};p_{T,jet};z_{||};ML background;ML non-prompt;Origin;flagMcMatchRec",
        {HistType::kTHnSparseD,
         {{350, 1.6, 2.3},
          {100, 0., 50.},
          {100, 0., 100.},
          {200, 0., 1.},
          {100, 0., 1.},
          {100, 0., 1.},
          {3, -0.5, 2.5},
          {21, -10.5, 10.5}}},
        true);

      registry.add("h_ml_status_mcd", ";ML score status;Candidates in jets", {HistType::kTH1D, {{4, 0.5, 4.5}}});
      auto status = registry.get<TH1>(HIST("h_ml_status_mcd"));
      status->GetXaxis()->SetBinLabel(1, "Stored");
      status->GetXaxis()->SetBinLabel(2, "Empty scores");
      status->GetXaxis()->SetBinLabel(3, "Missing index");
      status->GetXaxis()->SetBinLabel(4, "Invalid score");
    }
  }

  void addMCPOnTheFlyHistograms()
  {
    // Event counter
    registry.add("h_event_counter_mcp_on_the_fly", ";Selection step;MC collisions", {HistType::kTH1F, {{2, 0.5, 2.5}}});

    auto hCounter = registry.get<TH1>(HIST("h_event_counter_mcp_on_the_fly"));
    hCounter->GetXaxis()->SetBinLabel(1, "Generated collisions");
    hCounter->GetXaxis()->SetBinLabel(2, "|z_{vtx}^{gen}| < cut");

    // Particle-level jet QA
    registry.add("h_jet_pt_mcp_on_the_fly", ";#it{p}_{T,jet}^{part} (GeV/#it{c});entries", {HistType::kTH1F, {{100, 0., 100.}}});
    registry.add("h_jet_eta_mcp_on_the_fly", ";#eta_{jet}^{part};entries", {HistType::kTH1F, {{100, -1., 1.}}});
    registry.add("h_jet_phi_mcp_on_the_fly", ";#varphi_{jet}^{part};entries", {HistType::kTH1F, {{80, -1., 7.}}});

    // Particle-level Ds QA
    registry.add("h_ds_pt_mcp_on_the_fly", ";#it{p}_{T,D_{S}}^{part} (GeV/#it{c});entries", {HistType::kTH1F, {{100, 0., 50.}}});
    registry.add("h_ds_eta_mcp_on_the_fly", ";#eta_{D_{S}}^{part};entries", {HistType::kTH1F, {{60, -1., 1.}}});
    registry.add("h_ds_phi_mcp_on_the_fly", ";#varphi_{D_{S}}^{part};entries", {HistType::kTH1F, {{80, -1., 7.}}});

    // Original sparse: unweighted counts
    registry.add(
      "hSparse_ds_mcp_on_the_fly",
      ";#it{p}_{T,D_{S}}^{part};#it{p}_{T,jet}^{part};"
      "z^{D_{S},jet}_{||,part};#DeltaR_{D_{S},jet}^{part};Origin(D_{S})",
      {
        HistType::kTHnSparseF,
        {
          {100, 0., 50.},
          {100, 0., 100.},
          {200, 0., 1.},
          {200, 0., 1.},
          {2, -0.5, 1.5}
        }
      });

    auto hSparse = registry.get<THnSparse>(HIST("hSparse_ds_mcp_on_the_fly"));
    hSparse->GetAxis(4)->SetBinLabel(1, "Prompt");
    hSparse->GetAxis(4)->SetBinLabel(2, "Non-prompt");

    // Weighted sparse: double precision and sum of squared weights
    registry.add(
      "hSparse_ds_mcp_on_the_fly_weighted",
      ";#it{p}_{T,D_{S}}^{part};#it{p}_{T,jet}^{part};"
      "z^{D_{S},jet}_{||,part};#DeltaR_{D_{S},jet}^{part};Origin(D_{S})",
      {
        HistType::kTHnSparseD,
        {
          {100, 0., 50.},
          {100, 0., 100.},
          {200, 0., 1.},
          {200, 0., 1.},
          {2, -0.5, 1.5}
        }
      },
      true);

    auto hWeighted = registry.get<THnSparse>(HIST("hSparse_ds_mcp_on_the_fly_weighted"));
    hWeighted->GetAxis(4)->SetBinLabel(1, "Prompt");
    hWeighted->GetAxis(4)->SetBinLabel(2, "Non-prompt");

    // Event-weight bookkeeping
    registry.add("h_event_weight_summary", ";Quantity;Accumulated value", {HistType::kTH1D, {{5, 0.5, 5.5}}}, true);

    auto summary = registry.get<TH1>(HIST("h_event_weight_summary"));

    summary->GetXaxis()->SetBinLabel(1, "Events");
    summary->GetXaxis()->SetBinLabel(2, "Sum weights");
    summary->GetXaxis()->SetBinLabel(3, "Sum absolute weights");
    summary->GetXaxis()->SetBinLabel(4, "Negative-weight events");
    summary->GetXaxis()->SetBinLabel(5, "Zero-weight events");

    // Diagnostic weight distribution
    registry.add("h_event_weight_distribution", ";MC event weight;Events", {HistType::kTH1D, {{400, -1.e9, 1.e9}}});
  }

  //========
  // INIT
  //========

  void init(InitContext const&)
  {
    // Initialise event and track selection criteria
    eventSelectionBits = jetderiveddatautilities::initialiseEventSelectionBits(eventSelections);
    trackSelection = jetderiveddatautilities::initialiseTrackSelection(trackSelections);

    // Prevent simultaneous execution of processes using alternative jet collections
    if (doprocessCollisions && doprocessCollisionsEWS) {
      throw std::runtime_error("Enable either processCollisions or processCollisionsEWS, not both simultaneously");
    }

    if (doprocessDataChargedSubstructure && doprocessDataChargedSubstructureEWS) {
      throw std::runtime_error("Enable either processDataChargedSubstructure or processDataChargedSubstructureEWS, not both simultaneously");
    }
    // Do not guess the class order: require explicit, distinct indices.
    if (fillMlHistograms &&
        (mlBackgroundIndex < 0 || mlNonPromptIndex < 0 || mlBackgroundIndex == mlNonPromptIndex)) {
      throw std::runtime_error("Set distinct non-negative mlBackgroundIndex and mlNonPromptIndex before enabling fillMlHistograms");
    }

    // Determine which histogram groups are required
    const bool doInclusiveQA = doprocessCollisions || doprocessCollisionsEWS;
    const bool doData = doprocessDataChargedSubstructure || doprocessDataChargedSubstructureEWS;
    const bool doMCEfficiency = doprocessMonteCarloEfficiencyDs;
    const bool doMCPOnTheFly = doprocessMCPOnTheFly;

    // Register histograms only if the corresponding process is enabled
    if (doInclusiveQA) {
      addInclusiveQAHistograms();
    }

    if (doData) {
      addDataHistograms();
    }

    if (doMCEfficiency) {
      addMCEfficiencyHistograms();
    }

    if (doMCPOnTheFly) {
      addMCPOnTheFlyHistograms();
    }
  }
  //===============
  // Lambda compute
  //===============

  template <typename JET, typename TRACKS>
  float computeLambda(JET const& jet, TRACKS const& tracks, float alpha, float kappa)
  {
    if (jet.pt() <= 0.f) {
      return -1.f;
    }

    float sum = 0.f;

    for (auto const& trk : tracks) {

      const float dr = jetutilities::deltaR(jet, trk);

      sum += std::pow(trk.pt(), kappa) * std::pow(dr, alpha);
    }
    const float jetRadius = jet.r() / 100.f;

    const float denom = std::pow(jet.pt(), kappa) * std::pow(jetRadius, alpha);
    if (denom <= 0.f) {
      return -1.f;
    }
    return sum / denom;
  }

  //==============
  // Collision QA
  //==============

  // This function is shared by the pp and Pb–Pb (event-wise subtraction)
  template <typename JetTable>
  void fillInclusiveJetQA(aod::JetCollision const& collision,
                          aod::JetTracks const& tracks,
                          JetTable const& jets)
  {
    // Collision counter
    registry.fill(HIST("h_collisions"), getValFromBin(AllCollisions));

    if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits)) {
      return;
    }
    registry.fill(HIST("h_collisions"), getValFromBin(Sel8ZCut));

    // Track QA
    for (auto const& track : tracks) {
      if (!jetderiveddatautilities::selectTrack(track, trackSelection)) {
        continue;
      }

      registry.fill(HIST("h_track_pt"), track.pt());
      registry.fill(HIST("h_track_eta"), track.eta());
      registry.fill(HIST("h_track_phi"), track.phi());
    }

    // Inclusive charged-jet QA
    registry.fill(HIST("h_njets_inclusive"), jets.size());

    for (auto const& jet : jets) {

      registry.fill(HIST("h_jet_pt_inclusive"), jet.pt());
      registry.fill(HIST("h_jet_eta_inclusive"), jet.eta());
      registry.fill(HIST("h_jet_phi_inclusive"), jet.phi());

      auto constituents = jet.template tracks_as<aod::JetTracks>();

      registry.fill(HIST("h_jet_nconst_inclusive"), constituents.size());

      registry.fill(HIST("h_jet_mass_inclusive"), jet.mass()); // jet mass
      // Angularities
      registry.fill(HIST("h_lambda11_inclusive"), computeLambda(jet, constituents, 1.f, 1.f));
      registry.fill(HIST("h_lambda21_inclusive"), computeLambda(jet, constituents, 2.f, 1.f));
    }
  }
  // Inclusive charged-jet QA for pp collisions
  void processCollisions(aod::JetCollision const& collision,
                         aod::JetTracks const& tracks,
                         FilteredChargedJets const& jets)
  {
    fillInclusiveJetQA(collision, tracks, jets);
  }
  PROCESS_SWITCH(JetDsSpecSubs, processCollisions, "collision QA", false);

  // Inclusive charged-jet QA for Pb–Pb collisions using
  // event-wise constituent-subtracted jets
  void processCollisionsEWS(aod::JetCollision const& collision,
                            aod::JetTracks const& tracks,
                            FilteredChargedJetsEWS const& jets)
  {
    fillInclusiveJetQA(collision, tracks, jets);
  }
  PROCESS_SWITCH(JetDsSpecSubs, processCollisionsEWS, "collision QA EWS", false);

  //================
  // DATA function
  //================

  // Common implementation of the Ds-in-jet analysis for data
  template <typename JetTable>
  void analyseDataDsJet(aod::JetCollision const& collision,
                        JetTable const& jets, bool eventWise = false)
  {
    registry.fill(HIST("h_event_counter_data"), 1);

    if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits)) {
      return;
    }
    registry.fill(HIST("h_event_counter_data"), 2);

    if (std::abs(collision.posZ()) >= vertexZCut) {
      return;
    }
    registry.fill(HIST("h_event_counter_data"), 3);

    for (const auto& jet : jets) {

      registry.fill(HIST("h_jet_pt_data"), jet.pt());
      registry.fill(HIST("h_jet_eta_data"), jet.eta());
      registry.fill(HIST("h_jet_phi_data"), jet.phi());

      auto jetTracks = jet.template tracks_as<aod::JetTracks>();

      const float lambda11 = computeLambda(jet, jetTracks, 1.f, 1.f);
      const float lambda21 = computeLambda(jet, jetTracks, 2.f, 1.f);

      const float mjet = jet.mass();

      const TVector3 jetVector(jet.px(), jet.py(), jet.pz());

      // Loop over Ds candidates
      for (const auto& dsCandidate : jet.template candidates_as<aod::CandidatesDsData>()) {

        const TVector3 dsVector(dsCandidate.px(), dsCandidate.py(), dsCandidate.pz());

        // Axis distance Delta_R
        const float deltaR = jetutilities::deltaR(jet, dsCandidate);
        // zParallel defined as longitudinal momentum fraction along the jet axis
        const float zParallel = (jetVector * dsVector) / (jetVector * jetVector);

        fillRecoFlat(outputDataFlat, collision, jet, dsCandidate,
                     zParallel, deltaR, lambda11, lambda21,
                     eventWise, -1, 0, false);

        // Ds-level observables 
        registry.fill(HIST("h_ds_mass_data"), dsCandidate.m());
        registry.fill(HIST("h_ds_pt_data"), dsCandidate.pt());
        registry.fill(HIST("h_ds_eta_data"), dsCandidate.eta());
        registry.fill(HIST("h_ds_phi_data"), dsCandidate.phi());

        registry.fill(HIST("h_ds_jet_projection_data"), zParallel);
        registry.fill(HIST("h_ds_jet_distance_data"), deltaR);

        // Main THnSparse: invariant mass, pT, z, and DeltaR
        registry.fill(HIST("hSparse_ds_data"),
                      dsCandidate.m(),
                      dsCandidate.pt(),
                      jet.pt(),
                      zParallel,
                      deltaR);
        
        // ML scores              
        if (fillMlHistograms) {
          float scoreBackground = 0.f;
          float scoreNonPrompt = 0.f;
          const int status = readMlScores(dsCandidate, scoreBackground, scoreNonPrompt);

          registry.fill(HIST("h_ml_status_data"), status);

          if (status == 1) {
            registry.fill(
              HIST("hSparse_ds_data_ml"),
              dsCandidate.m(),
              dsCandidate.pt(),
              jet.pt(),
              zParallel,
              scoreBackground,
              scoreNonPrompt);
          }
        }
      }

      if (!jet.template candidates_as<aod::CandidatesDsData>().empty()) {
        // Jet Mass
        registry.fill(HIST("h_ds_jet_mass_data"), mjet);
        // Jet angularity
        if (lambda11 >= 0.f) {
          registry.fill(HIST("h_ds_jet_lambda11_data"), lambda11);
        }
        if (lambda21 >= 0.f) {
          registry.fill(HIST("h_ds_jet_lambda21_data"), lambda21);
        }
      }
    }
  }

  //================
  // DATA process
  //================

  // Data analysis using standard charged jets (pp)
  void processDataChargedSubstructure(aod::JetCollision const& collision,
                                      FilteredDsDataJets const& jets,
                                      aod::CandidatesDsData const&,
                                      aod::JetTracks const&)
  {
    analyseDataDsJet(collision, jets);
  }
  PROCESS_SWITCH(JetDsSpecSubs, processDataChargedSubstructure, "Data charged jets", false);

  // Data analysis using event-wise constituent-subtracted charged jets (Pb–Pb)
  void processDataChargedSubstructureEWS(aod::JetCollision const& collision,
                                         FilteredDsDataJetsEWS const& jets,
                                         aod::CandidatesDsData const&,
                                         aod::JetTracks const&)
  {
    analyseDataDsJet(collision, jets, true);
  }
  PROCESS_SWITCH(JetDsSpecSubs, processDataChargedSubstructureEWS, "Data charged jets EWS", false);

  //==================
  // MC function
  //==================

  template <typename TMCPJetsPerMCCollisionPreslice,
            typename TJetsMCD,
            typename TJetsMCP,
            typename TCandidatesMCD,
            typename TCandidatesMCP>
  void analyseMonteCarloEfficiency(
    TMCPJetsPerMCCollisionPreslice const& MCPJetsPerMCCollisionPreslice,
    aod::JetMcCollisions const& mccollisions,
    aod::JetCollisionsMCD const& collisions,
    TJetsMCD const& mcdjets,
    TJetsMCP const& mcpjets,
    TCandidatesMCD const&,
    TCandidatesMCP const&,
    aod::JetTracks const&,
    aod::JetParticles const&)
  {
    // MC collisions and particle-level Ds-tagged jets
    for (const auto& mccollision : mccollisions) {
      if (fillFlatTables) {
        outputMCEvents(0, mccollision.globalIndex(), mccollision.posZ(), static_cast<double>(mccollision.weight()),
                       jetderiveddatautilities::selectCollision(mccollision, eventSelectionBits),
                       std::abs(mccollision.posZ()) < vertexZCut);
      }
      // All MC collisions
      registry.fill(HIST("hMCColCounter"), getValFromBin(BinMCColCntr::AllMCCollisions));

      // Event selection
      if (!jetderiveddatautilities::selectCollision(mccollision, eventSelectionBits)) {
        continue;
      }

      registry.fill(HIST("hMCColCounter"), getValFromBin(BinMCColCntr::EventSelection));

      // Vertex-z selection
      if (std::abs(mccollision.posZ()) >= vertexZCut) {
        continue;
      }

      registry.fill(HIST("hMCColCounter"), getValFromBin(BinMCColCntr::VertexZCut));

      // Particle-level jets belonging to the current MC collision
      const auto mcpJetsPerMCCollision = mcpjets.sliceBy(MCPJetsPerMCCollisionPreslice, mccollision.globalIndex());

      if (mcpJetsPerMCCollision.size() > 0) {
        registry.fill(HIST("hMCColCounter"), getValFromBin(BinMCColCntr::HasMCPDsJet));
      }

      // Particle-level Ds-tagged jets
      for (const auto& mcpjet : mcpJetsPerMCCollision) {

        registry.fill(HIST("hMCJetCounter"), getValFromBin(BinMCJetCntr::MCPJets));

        // Obtain the Ds particle associated with the particle-level jet
        auto mcpcand = mcpjet.template candidates_first_as<TCandidatesMCP>();

        // Particle-level Ds-jet observables
        TVector3 jetVecMCP;
        jetVecMCP.SetPtEtaPhi(mcpjet.pt(), mcpjet.eta(), mcpjet.phi());

        TVector3 dsVecMCP;
        dsVecMCP.SetPtEtaPhi(mcpcand.pt(), mcpcand.eta(), mcpcand.phi());

        const float zParallelMCP = dsVecMCP.Dot(jetVecMCP) / jetVecMCP.Mag2();
        const float deltaRMCP = jetutilities::deltaR(mcpjet, mcpcand);

        const int originMCP = static_cast<int>(mcpcand.originMcGen());
        const int flagMcMatchGen = static_cast<int>(mcpcand.flagMcMatchGen());
        const bool isMatchedMCP = mcpjet.has_matchedJetCand();

        // Particle-level jet QA
        registry.fill(HIST("h_jet_pt_mcp"), mcpjet.pt());
        registry.fill(HIST("h_jet_eta_mcp"), mcpjet.eta());
        registry.fill(HIST("h_jet_phi_mcp"), mcpjet.phi());

        // Particle-level Ds QA
        registry.fill(HIST("h_ds_pt_mcp"), mcpcand.pt());
        registry.fill(HIST("h_ds_eta_mcp"), mcpcand.eta());
        registry.fill(HIST("h_ds_phi_mcp"), mcpcand.phi());

        // Particle-level sparse
        registry.fill(
          HIST("hSparse_ds_mcp"),
          mcpcand.pt(),
          mcpjet.pt(),
          zParallelMCP,
          deltaRMCP,
          originMCP,
          flagMcMatchGen,
          static_cast<float>(isMatchedMCP));

        fillGeneratedFlat(mccollision, mcpjet, mcpcand, zParallelMCP, deltaRMCP, 0, isMatchedMCP);

        // Store all particle-level Ds-tagged jets
        outputMCPJets(
          mcpjet.pt(),
          mcpjet.eta(),
          mcpjet.phi(),
          mcpjet.template tracks_as<aod::JetParticles>().size() +
            mcpjet.template candidates_as<TCandidatesMCP>().size(),
          mcpcand.pt(),
          mcpcand.eta(),
          mcpcand.phi(),
          zParallelMCP,
          deltaRMCP,
          originMCP,
          flagMcMatchGen,
          isMatchedMCP);

        // MCP -> MCD matched pairs
        if (isMatchedMCP) {

          registry.fill(HIST("hMCJetCounter"), getValFromBin(BinMCJetCntr::MCPJetsWithMCDMatch));

          for (const auto& mcdjet : mcpjet.template matchedJetCand_as<TJetsMCD>()) {

            const auto& collision = collisions.iteratorAt(mcdjet.collisionId());

            // Detector-level collision selection
            if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits) ||
                !(std::abs(collision.posZ()) < vertexZCut)) {
              continue;
            }

            // Obtain the reconstructed Ds candidate
            auto mcdcand = mcdjet.template candidates_first_as<TCandidatesMCD>();

            // Detector-level Ds-jet observables
            TVector3 jetVecMCD;
            jetVecMCD.SetPtEtaPhi(mcdjet.pt(), mcdjet.eta(), mcdjet.phi());

            TVector3 dsVecMCD;
            dsVecMCD.SetPtEtaPhi(mcdcand.pt(), mcdcand.eta(), mcdcand.phi());

            const float zParallelMCD = dsVecMCD.Dot(jetVecMCD) / jetVecMCD.Mag2();
            const float deltaRMCD = jetutilities::deltaR(mcdjet, mcdcand);

            const int originMCD = static_cast<int>(mcdcand.originMcRec());
            const int flagMcMatchRec = static_cast<int>(mcdcand.flagMcMatchRec());

            // Matched detector-level jet QA
            registry.fill(HIST("h_jet_pt_mcd_matched"), mcdjet.pt());
            registry.fill(HIST("h_jet_eta_mcd_matched"), mcdjet.eta());
            registry.fill(HIST("h_jet_phi_mcd_matched"), mcdjet.phi());

            // Matched detector-level Ds QA
            registry.fill(HIST("h_ds_pt_mcd_matched"), mcdcand.pt());
            registry.fill(HIST("h_ds_eta_mcd_matched"), mcdcand.eta());
            registry.fill(HIST("h_ds_phi_mcd_matched"), mcdcand.phi());
            registry.fill(HIST("h_ds_mass_mcd_matched"), mcdcand.m());

            // Matched detector-level sparse: mass, pT Ds, pT jet, z_parallel, origin
            registry.fill(
              HIST("hSparse_ds_mcd_matched1"),
              mcdcand.m(),
              mcdcand.pt(),
              mcdjet.pt(),
              zParallelMCD,
              originMCD);

            // Matched detector-level sparse: pT Ds, pT jet, DeltaR
            registry.fill(
              HIST("hSparse_ds_mcd_matched2"),
              mcdcand.pt(),
              mcdjet.pt(),
              deltaRMCD);

            // Matched detector-level sparse: pT jet, z_parallel, DeltaR
            registry.fill(
              HIST("hSparse_ds_mcd_matched3"),
              mcdjet.pt(),
              zParallelMCD,
              deltaRMCD);

            // MCP <-> MCD response
            registry.fill(
              HIST("hSparseMatchedJets"),
              mcpjet.pt(),
              mcdjet.pt(),
              mcpcand.pt(),
              mcdcand.pt(),
              zParallelMCP,
              zParallelMCD,
              originMCP,
              flagMcMatchRec);

            // One accepted MCP-MCD pair
            registry.fill(HIST("hMCJetCounter"), getValFromBin(BinMCJetCntr::MatchedPairs));

            // Link row follows the same pair selection/order as DsMatchedJetTable.
            if (fillFlatTables) {
              const auto genTracks = mcpjet.template tracks_as<aod::JetParticles>();
              const auto recTracks = mcdjet.template tracks_as<aod::JetTracks>();
              outputMatchLinks(mccollision.globalIndex(), collision.globalIndex(),
                               mcpjet.globalIndex(), mcpcand.globalIndex(),
                               mcdjet.globalIndex(), mcdcand.globalIndex(), static_cast<double>(mccollision.weight()),
                               mcpjet.mass(), computeLambda(mcpjet, genTracks, 1.f, 1.f),
                               computeLambda(mcpjet, genTracks, 2.f, 1.f),
                               lambdaPlusDs(mcpjet, genTracks, mcpcand, 1.f), lambdaPlusDs(mcpjet, genTracks, mcpcand, 2.f),
                               mcdjet.mass(), computeLambda(mcdjet, recTracks, 1.f, 1.f),
                               computeLambda(mcdjet, recTracks, 2.f, 1.f),
                               lambdaPlusDs(mcdjet, recTracks, mcdcand, 1.f), lambdaPlusDs(mcdjet, recTracks, mcdcand, 2.f));
            }

            // Store matched MCP <-> MCD pair
            outputMatchedJets(
              // Particle level
              mcpjet.pt(),
              mcpjet.eta(),
              mcpjet.phi(),
              mcpjet.template tracks_as<aod::JetParticles>().size() +
                mcpjet.template candidates_as<TCandidatesMCP>().size(),
              mcpcand.pt(),
              mcpcand.eta(),
              mcpcand.phi(),
              zParallelMCP,
              deltaRMCP,

              // Detector level
              mcdjet.pt(),
              mcdjet.eta(),
              mcdjet.phi(),
              mcdjet.template tracks_as<aod::JetTracks>().size() +
                mcdjet.template candidates_as<TCandidatesMCD>().size(),
              mcdcand.pt(),
              mcdcand.eta(),
              mcdcand.phi(),
              mcdcand.m(),
              zParallelMCD,
              deltaRMCD,

              // MC truth
              originMCP);

          } // end of matched MCD jets
        } // end of isMatchedMCP
      } // end of MCP jets
    } // end of MC collisions

    // Detector-level Ds-tagged jets
    // This loop is outside the MC-collision loop so that each
    // detector-level jet is processed only once.
    for (const auto& mcdjet : mcdjets) {

      const auto& collision = collisions.iteratorAt(mcdjet.collisionId());

      // Detector-level collision selection
      if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits) ||
          !(std::abs(collision.posZ()) < vertexZCut)) {
        continue;
      }
      registry.fill(HIST("hMCJetCounter"), getValFromBin(BinMCJetCntr::MCDJets));

      // Obtain the reconstructed Ds candidate
      auto mcdcand = mcdjet.template candidates_first_as<TCandidatesMCD>();

      // Detector-level Ds-jet observables
      TVector3 jetVecMCD;
      jetVecMCD.SetPtEtaPhi(mcdjet.pt(), mcdjet.eta(), mcdjet.phi());

      TVector3 dsVecMCD;
      dsVecMCD.SetPtEtaPhi(mcdcand.pt(), mcdcand.eta(), mcdcand.phi());

      const float zParallelMCD = dsVecMCD.Dot(jetVecMCD) / jetVecMCD.Mag2();
      const float deltaRMCD = jetutilities::deltaR(mcdjet, mcdcand);
      const int originMCD = static_cast<int>(mcdcand.originMcRec());
      const int flagMcMatchRec = static_cast<int>(mcdcand.flagMcMatchRec());
      const bool isMatchedMCD = mcdjet.has_matchedJetCand();

      if (isMatchedMCD) {
        registry.fill(HIST("hMCJetCounter"), getValFromBin(BinMCJetCntr::MCDJetsWithMCPMatch));
      }

      // Detector-level jet QA
      registry.fill(HIST("h_jet_pt_mcd"), mcdjet.pt());
      registry.fill(HIST("h_jet_eta_mcd"), mcdjet.eta());
      registry.fill(HIST("h_jet_phi_mcd"), mcdjet.phi());

      // Detector-level Ds QA
      registry.fill(HIST("h_ds_pt_mcd"), mcdcand.pt());
      registry.fill(HIST("h_ds_eta_mcd"), mcdcand.eta());
      registry.fill(HIST("h_ds_phi_mcd"), mcdcand.phi());
      registry.fill(HIST("h_ds_mass_mcd"), mcdcand.m());

      // Detector-level sparse: mass, pT Ds, pT jet, z_parallel, origin, flagMcMatchRec, matching status
      registry.fill(
        HIST("hSparse_ds_mcd1"),
        mcdcand.m(),
        mcdcand.pt(),
        mcdjet.pt(),
        zParallelMCD,
        originMCD,
        flagMcMatchRec,
        static_cast<float>(isMatchedMCD));

      // Detector-level sparse: pT Ds, pT jet, DeltaR
      registry.fill(
        HIST("hSparse_ds_mcd2"),
        mcdcand.pt(),
        mcdjet.pt(),
        deltaRMCD);

      // Detector-level sparse: pT jet, z_parallel, DeltaR
      registry.fill(
        HIST("hSparse_ds_mcd3"),
        mcdjet.pt(),
        zParallelMCD,
        deltaRMCD);

      if (fillMlHistograms) {
        float scoreBackground = 0.f;
        float scoreNonPrompt = 0.f;
        const int status = readMlScores(mcdcand, scoreBackground, scoreNonPrompt);
        registry.fill(HIST("h_ml_status_mcd"), status);

        if (status == 1) {
          registry.fill(
            HIST("hSparse_ds_mcd_ml"),
            mcdcand.m(),
            mcdcand.pt(),
            mcdjet.pt(),
            zParallelMCD,
            scoreBackground,
            scoreNonPrompt,
            originMCD,
            flagMcMatchRec);
        }
      }

      // Flat table includes unmatched jets too, following the original MCD loop.
      const auto mcdTracks = mcdjet.template tracks_as<aod::JetTracks>();
      fillRecoFlat(outputMCDFlat, collision, mcdjet, mcdcand,
                   zParallelMCD, deltaRMCD,
                   computeLambda(mcdjet, mcdTracks, 1.f, 1.f),
                   computeLambda(mcdjet, mcdTracks, 2.f, 1.f),
                   false, originMCD, flagMcMatchRec, isMatchedMCD, collision.mcCollisionId(),
                   collision.mcCollisionId() >= 0 ? static_cast<double>(mccollisions.iteratorAt(collision.mcCollisionId()).weight())
                                                  : std::numeric_limits<double>::quiet_NaN());

      // Store all detector-level Ds-tagged jets
      outputMCDJets(
        mcdjet.pt(),
        mcdjet.eta(),
        mcdjet.phi(),
        mcdjet.template tracks_as<aod::JetTracks>().size() + mcdjet.template candidates_as<TCandidatesMCD>().size(),
        mcdcand.pt(),
        mcdcand.eta(),
        mcdcand.phi(),
        mcdcand.m(),
        zParallelMCD,
        deltaRMCD,
        originMCD,
        flagMcMatchRec,
        isMatchedMCD);

    } // end of MCD jets
  } // end of analyseMonteCarloEfficiency

  void processMonteCarloEfficiencyDs(aod::JetMcCollisions const& mccollisions,
                                     aod::JetCollisionsMCD const& collisions,
                                     DsMCDJets const& mcdjets,
                                     DsMCPJets const& mcpjets,
                                     DsCandidatesMCD const& mcdDscand,
                                     DsCandidatesMCP const& mcpDscand,
                                     aod::JetTracks const& tracks,
                                     aod::JetParticles const& particles)
  {
    analyseMonteCarloEfficiency<Preslice<DsMCPJets>,
                                DsMCDJets,
                                DsMCPJets,
                                DsCandidatesMCD,
                                DsCandidatesMCP>(
      dsMCPJetsPerMCCollisionPreslice,
      mccollisions,
      collisions,
      mcdjets,
      mcpjets,
      mcdDscand,
      mcpDscand,
      tracks,
      particles);
  }
  PROCESS_SWITCH(JetDsSpecSubs, processMonteCarloEfficiencyDs, "Non-matched and matched MC Ds and jets", false);

  //========================================================
  // MC particle-level process for on-the-fly simulations
  //========================================================

  void processMCPOnTheFly(aod::JetMcCollision const& mccollision,
                          FilteredDsMCPJetsOnTheFly const& mcpjets,
                          DsCandidatesMCP const&,
                          aod::JetParticles const&)
  {
    // Read the MC event weight.
    const double eventWeight = mccollision.weight();
    const double absoluteWeight = std::abs(eventWeight);
    if (fillFlatTables) {
      // No reco event-selection cut is used in this process.
      outputMCEvents(1, mccollision.globalIndex(), mccollision.posZ(), eventWeight,
                     true, std::abs(mccollision.posZ()) < vertexZCut);
    }
    
    // Count every collision once, before the vertex selection.
    // Include collisions without selected Ds-tagged jets.
    registry.fill(HIST("h_event_counter_mcp_on_the_fly"), 1);

    registry.fill(HIST("h_event_weight_summary"), 1., 1.);
    registry.fill(HIST("h_event_weight_summary"), 2., eventWeight);
    registry.fill(HIST("h_event_weight_summary"), 3., absoluteWeight);

    if (eventWeight < 0.) {
      registry.fill(HIST("h_event_weight_summary"), 4., 1.);
    }

    if (eventWeight == 0.) {
      registry.fill(HIST("h_event_weight_summary"), 5., 1.);
    }

    registry.fill(HIST("h_event_weight_distribution"), eventWeight);

    // Apply the generated-vertex selection
    if (std::abs(mccollision.posZ()) >= vertexZCut) {
      return;
    }

    // Count generated MC collisions passing the vertex selection
    registry.fill(HIST("h_event_counter_mcp_on_the_fly"), 2);

    // Loop over particle-level Ds-tagged charged jets in the current MC collision
    for (const auto& mcpjet : mcpjets) {

      // Retrieve the leading generated Ds candidate associated with the jet
      const auto mcpCandidate = mcpjet.template candidates_first_as<DsCandidatesMCP>();

      // Classify the generated Ds origin: 0 = prompt, 1 = non-prompt
      const auto origin = mcpCandidate.originMcGen();

      // Keep only prompt and non-prompt generated Ds candidates.
      if (origin != RecoDecay::OriginType::Prompt && origin != RecoDecay::OriginType::NonPrompt) {
        continue;
      }
      // Encode prompt and non-prompt origins as 0 and 1, respectively.
      const int originMCP = origin == RecoDecay::OriginType::Prompt ? 0 : 1;

      // Build the particle-level jet and Ds momentum vectors
      const TVector3 jetVector(mcpjet.px(), mcpjet.py(), mcpjet.pz());
      const TVector3 candidateVector(mcpCandidate.px(), mcpCandidate.py(), mcpCandidate.pz());

      // Compute the longitudinal momentum fraction of the Ds along the jet axis
      const float zParallel = jetVector.Dot(candidateVector) / jetVector.Mag2();

      // Compute the angular distance between the Ds candidate and the jet axis
      const float deltaR = jetutilities::deltaR(mcpjet, mcpCandidate);

      fillGeneratedFlat(mccollision, mcpjet, mcpCandidate, zParallel, deltaR, 1, false);

      // Original QA histograms: unweighted counts
      // Fill particle-level jet distributions
      registry.fill(HIST("h_jet_pt_mcp_on_the_fly"), mcpjet.pt());
      registry.fill(HIST("h_jet_eta_mcp_on_the_fly"), mcpjet.eta());
      registry.fill(HIST("h_jet_phi_mcp_on_the_fly"), mcpjet.phi());

      // Fill particle-level Ds-candidate distributions
      registry.fill(HIST("h_ds_pt_mcp_on_the_fly"), mcpCandidate.pt());
      registry.fill(HIST("h_ds_eta_mcp_on_the_fly"), mcpCandidate.eta());
      registry.fill(HIST("h_ds_phi_mcp_on_the_fly"), mcpCandidate.phi());

      // Original sparse: one entry with unit weight per selected jet
      registry.fill(HIST("hSparse_ds_mcp_on_the_fly"),
                    mcpCandidate.pt(),
                    mcpjet.pt(),
                    zParallel,
                    deltaR,
                    originMCP);
      // New sparse: same observables, using the signed event weight.
      registry.fill(HIST("hSparse_ds_mcp_on_the_fly_weighted"),
                    mcpCandidate.pt(),
                    mcpjet.pt(),
                    zParallel,
                    deltaR,
                    originMCP,
                    eventWeight);
    }
  }
  PROCESS_SWITCH(JetDsSpecSubs, processMCPOnTheFly, "Process on-the-fly MC particle-level Ds-tagged jets", false);
};
WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<JetDsSpecSubs>(cfgc)};
}