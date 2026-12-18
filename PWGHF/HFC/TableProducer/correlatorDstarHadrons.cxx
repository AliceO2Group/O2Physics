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

/// \file correlatorDstarHadrons.cxx
/// \author Deependra Sharma <deependra.sharma@cern.ch>, IITB
/// \author Fabrizio Grosa <fabrizio.grosa@cern.ch>, CERN

/// \brief Correlator for D* and hadrons. This task is used to produce table for D* and hadron pairs.

#include "PWGHF/Core/DecayChannels.h"
#include "PWGHF/DataModel/AliasTables.h"
#include "PWGHF/DataModel/CandidateReconstructionTables.h"
#include "PWGHF/DataModel/CandidateSelectionTables.h"
#include "PWGHF/HFC/DataModel/CorrelationTables.h"
#include "PWGHF/Utils/utilsAnalysis.h"

#include "Common/Core/RecoDecay.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/ASoA.h>
#include <Framework/ASoAHelpers.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/BinningPolicy.h>
#include <Framework/Configurable.h>
#include <Framework/GroupedCombinations.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/runDataProcessing.h>

#include <array>
#include <cstdlib>
#include <numeric>
#include <tuple>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;

const int nBinsPtCorrelation = 8;

const std::array<double, nBinsPtCorrelation + 1> binsPtCorrelationsDefault = {0., 2., 4., 6., 8., 12., 16., 24., 100.};
const auto vecBinsPtCorrelationsDefault = std::vector<double>{binsPtCorrelationsDefault.begin(), binsPtCorrelationsDefault.end()};

const std::array<double, nBinsPtCorrelation> signalRegionLefBoundDefault = {0.144, 0.144, 0.144, 0.144, 0.144, 0.144, 0.144, 0.144};
const auto vecSignalRegionLefBoundDefault = std::vector<double>{signalRegionLefBoundDefault.begin(), signalRegionLefBoundDefault.end()};

const std::array<double, nBinsPtCorrelation> signalRegionRightBoundDefault = {0.146, 0.146, 0.146, 0.146, 0.146, 0.146, 0.146, 0.146};
const auto vecSignalRegionRightBoundDefault = std::vector<double>{signalRegionRightBoundDefault.begin(), signalRegionRightBoundDefault.end()};

const std::array<double, nBinsPtCorrelation> sidebandRightInnerDefault = {0.147, 0.147, 0.147, 0.147, 0.147, 0.147, 0.147, 0.147};
const auto vecSidebandRightInnerDefault = std::vector<double>{sidebandRightInnerDefault.begin(), sidebandRightInnerDefault.end()};

const std::array<double, nBinsPtCorrelation> sidebandRightOuterDefault = {0.154, 0.154, 0.154, 0.154, 0.154, 0.154, 0.154, 0.154};
const auto vecSidebandRightOuterDefault = std::vector<double>{sidebandRightOuterDefault.begin(), sidebandRightOuterDefault.end()};

// flaging a collision if D* meson is found.
struct HfCorrelatorDstarHadronsCollisionSelector {
  Produces<aod::DmesonSelection> collisionWDstar;

  Configurable<bool> selectionFlagDstar{"selectionFlagDstar", true, "selection flag for Dstar"};
  Configurable<float> yCandMax{"yCandMax", 0.8, "max. cand. rapidity"};
  Configurable<float> ptCandMin{"ptCandMin", 1., "min. cand. pT"};

  SliceCache cache;

  using DstarCandidates = soa::Join<aod::HfCandDstars, aod::HfSelDstarToD0Pi>;
  using FilteredCandidates = soa::Filtered<DstarCandidates>;

  // candidates who passed the slection criteria defined in "CandidateSelectionTables.h"
  Filter candidateFilter = aod::hf_sel_candidate_dstar::isSelDstarToD0Pi == selectionFlagDstar;

  Preslice<DstarCandidates> perColDstarCand = aod::hf_cand::collisionId;

  void processCollisionSelWDstar(aod::Collisions const& collisions,
                                 FilteredCandidates const& candidates)
  {
    for (const auto& collision : collisions) {
      bool isDstarFound = false;
      auto candidatesPerCol = candidates.sliceByCached(aod::hf_cand::collisionId, collision.globalIndex(), cache);
      if (!(candidatesPerCol.size() > 0)) {
        collisionWDstar(isDstarFound); // compatible with collision table (filled collision by collision)
        continue;
      }
      for (const auto& candidate : candidatesPerCol) {
        auto yDstar = candidate.y(constants::physics::MassDStar);
        auto ptDstar = candidate.pt();
        if (yCandMax >= 0 && std::abs(yDstar) > yCandMax) {
          continue;
        }
        if (ptCandMin >= 0 && ptDstar < ptCandMin) {
          continue;
        }
        isDstarFound = true;
        break;
      } // candidate loop
      // LOG(info) << "processCollisionSelWDstar: isDstarFound = " << isDstarFound;
      collisionWDstar(isDstarFound); // compatible with collision table (filled collision by collision)
    } // collision loop
  }
  PROCESS_SWITCH(HfCorrelatorDstarHadronsCollisionSelector, processCollisionSelWDstar, "process only data for dstar hadron correlation", true);
};

struct HfCorrelatorDstarHadrons {
  Produces<aod::DstarHadronPair> rowsDstarHadronPair;
  Produces<aod::DstarHadronPairMcRec> rowsDstarHadronPairMcRec;
  Produces<aod::Dstar> rowsDstar;
  Produces<aod::DstarMcRec> rowsDstarMcRec;
  Produces<aod::Hadron> rowsAssoTrack;

  // Enable separate tables for Dstar and Track for offline Event mixing
  Configurable<bool> enableSeparateTables{"enableSeparateTables", false, "Enable separate tables for Dstar and Track for offline Event mixing"};

  // Dstar candidate related configurable
  Configurable<bool> selectOnlyCollisionWDstar{"selectOnlyCollisionWDstar", true, " select on collisions which have atleast a Dstar candidate"};
  Configurable<bool> selectionFlagDstar{"selectionFlagDstar", true, "selection flag for Dstar"};
  Configurable<float> ptDstarMin{"ptDstarMin", 1.5, "min pT of dstar candidate"};
  Configurable<float> ptDstarMax{"ptDstarMax", 50, "max pT of dstar Candidate"};
  // Configurable<float> etaAbsDstarMax{"etaAbsDstarMax",1.0,"max Abs(eta) cut on Dstar candidate"};
  Configurable<float> yAbsDstarMax{"yAbsDstarMax", 0.8, "max. cand. rapidity"};
  // track related configurable
  Configurable<float> etaAbsAssoTrackMax{"etaAbsAssoTrackMax", 0.8, "max Abs(eta) cut on Associated Track"};
  Configurable<float> dcaxyAssoTrackMin{"dcaxyAssoTrackMin", 0.0, "min DCAxy of Associated Track"};
  Configurable<float> dcaxyAssoTrackMax{"dcaxyAssoTrackMax", 10.0, "max DCAxy of Associated Track"};
  Configurable<float> dcazAssoTrackMin{"dcazAssoTrackMin", 0.0, "min DCAz of Associated Track"};
  Configurable<float> dcazAssoTrackMax{"dcazAssoTrackMax", 10.0, "max DCAz of Associated Track"};
  Configurable<float> ptAssoTrackMin{"ptAssoTrackMin", 0.5, "min Pt of Associated Track"};
  Configurable<float> ptAssoTrackMax{"ptAssoTrackMax", 50.0, "max pT of Associated Track"};

  Configurable<std::vector<double>> binsPtCorrelations{"binsPtCorrelations", std::vector<double>{vecBinsPtCorrelationsDefault}, "pT bin limits for correlation plots"};
  Configurable<std::vector<double>> signalRegionLefBound{"signalRegionLefBound", std::vector<double>{vecSignalRegionLefBoundDefault}, "left boundary of signal region vs pT"};
  Configurable<std::vector<double>> signalRegionRightBound{"signalRegionRightBound", std::vector<double>{vecSignalRegionRightBoundDefault}, "right boundary of signal region vs pT"};
  Configurable<std::vector<double>> rightSidebandOuterBoundary{"rightSidebandOuterBoundary", std::vector<double>{vecSidebandRightOuterDefault}, "right sideband outer baoundary vs pT"};
  Configurable<std::vector<double>> rightSidebandInnerBoundary{"rightSidebandInnerBoundary", std::vector<double>{vecSidebandRightInnerDefault}, "right sideband inner boundary"};

  // Inv Mass of Dstar and D0 Candidate
  float invMassDstarParticle{};
  float invMassD0Particle{};
  int binNumber{};
  SliceCache cache;

  // using BinningType = ColumnBinningPolicy<aod::collision::PosZ, aod::mult::MultFV0M<aod::mult::MultFV0A, aod::mult::MultFV0C>>;
  using BinningType = ColumnBinningPolicy<aod::collision::PosZ, aod::mult::MultFT0M<aod::mult::MultFT0A, aod::mult::MultFT0C>>;

  // Collision Table
  using CollisionsWDstar = soa::Join<aod::Collisions, aod::Mults, aod::DmesonSelection>;
  using FilteredCollisions = soa::Filtered<CollisionsWDstar>;

  // candidate table
  using DstarCandidates = soa::Join<aod::HfCandDstars, aod::HfSelDstarToD0Pi>; // Added extra cloumns in HfCandDstar (Prong0Id, Prong1Id), so no need to add table HfCandD0Fromdstar
  using FilteredCandidates = soa::Filtered<DstarCandidates>;

  using DstarCandidatesMcRec = soa::Join<aod::HfCandDstars, aod::HfSelDstarToD0Pi, aod::HfCandDstarMcRec>;
  using FilteredCandidatesMcRec = soa::Filtered<DstarCandidatesMcRec>;

  using FilteredTracks = soa::Filtered<aod::TracksWDca>;

  // collision table filter
  Filter collisionFilter = aod::hf_selection_dmeson_collision::dmesonSel == selectOnlyCollisionWDstar;
  // candidate filter
  Filter candidateFilter = aod::hf_sel_candidate_dstar::isSelDstarToD0Pi == selectionFlagDstar;
  // track table filter
  Filter trackFilter = nabs(aod::track::eta) <= etaAbsAssoTrackMax && aod::track::pt >= ptAssoTrackMin && aod::track::pt <= ptAssoTrackMax &&
                       aod::track::dcaXY >= dcaxyAssoTrackMin && aod::track::dcaXY <= dcaxyAssoTrackMax &&
                       aod::track::dcaZ >= dcazAssoTrackMin && aod::track::dcaZ <= dcazAssoTrackMax;

  // Preslice<DstarCandidates> perColCandidates = aod::hf_cand::collisionId;
  Preslice<FilteredCandidates> perColCandidates = aod::hf_cand::collisionId;
  // Preslice<aod::TracksWDca> perColTracks = aod::track::collisionId;
  Preslice<FilteredTracks> perColTracks = aod::track::collisionId;

  ConfigurableAxis binsMultiplicity{"binsMultiplicity", {VARIABLE_WIDTH, 0.0f, 2000.0f, 6000.0f, 100000.0f}, "Mixing bins - multiplicity"};
  ConfigurableAxis binsZVtx{"binsZVtx", {VARIABLE_WIDTH, -10.0f, -2.5f, 2.5f, 10.0f}, "Mixing bins - z-vertex"};
  BinningType binningScheme{{binsZVtx, binsMultiplicity}};
  // Eta Phi Axes
  ConfigurableAxis axisEta{"axisEta", {16, -1.0, 1.0}, "Eta Axis"};
  ConfigurableAxis axisPhi{"axisPhi", {64, 0.0, 3.14}, "Phi Axis"};
  ConfigurableAxis axisDeltaEta{"axisDeltaEta", {31, -2.0, 2.0}, "Delta Eta Axis"};
  ConfigurableAxis axisDeltaPhi{"axisDeltaPhi", {64, -o2::constants::math::PIHalf, 3.0 * o2::constants::math::PIHalf}, "Delta Phi Axis"};

  HistogramRegistry registry{
    "registry",
    {{"hTriggerColCandPairCounts", "Counts of Trigger Collision, Trigger Candidates and Pair Counts", {HistType::kTH1F, {{3, 0.0, 3.0}}}}}};

  void init(InitContext&)
  {

    if (doprocessDataSameEvent && doprocessMCRecSameEvent) {
      LOGP(fatal, "Both data same event and MC Rec same event processing cannot be enabled simultaneously.");
    }

    std::array<bool, 3> processes = {doprocessDataSameEvent, doprocessDataWithMixedEvent, doprocessMCRecSameEvent};
    if (std::accumulate(processes.begin(), processes.end(), 0) != 1) {
      LOGP(fatal, "One and only one process function must be enabled at a time.");
    }

    AxisSpec const axisSpecMultFT0M{binsMultiplicity, "Multiplicity in FT0M", "multFT0M"};

    invMassDstarParticle = -999.0;
    invMassD0Particle = -999.0;
    binNumber = -2;

    binningScheme = {{binsZVtx, binsMultiplicity}};

    registry.add("QA/hMultFT0M", "Multiplicity distribution in FT0M", {HistType::kTH1D, {axisSpecMultFT0M}});
    registry.add("QA/hCandsPerCol", "Candidates per Collision", {HistType::kTH1D, {{100, 0.0, 100.0}}});
    registry.add("QA/hAssoTracksPerCol", "Tracks per Collision", {HistType::kTH1D, {{1000, 0.0, 1000.0}}});
    registry.add("QA/hCandsVsTracksPerCol", "Candidates vs Tracks per Collision", {HistType::kTHnSparseF, {{100, 0.0, 100.0}, {1000, 0.0, 1000.0}}});
    registry.add("QA/hCandsSignalVsTracksPerCol", "Candidates vs Tracks per Collision", {HistType::kTHnSparseF, {{100, 0.0, 100.0}, {1000, 0.0, 1000.0}}});
    registry.add("QA/hCandsSideBandVsTracksPerCol", "Candidates vs Tracks per Collision", {HistType::kTHnSparseF, {{100, 0.0, 100.0}, {1000, 0.0, 1000.0}}});
    // eta phi single particle distribution
    registry.add("QA/hPhiDstarSignal", "Phi distribution of Dstar from signal region", {HistType::kTH1D, {axisPhi}});
    registry.add("QA/hEtaDstarSignal", "Eta distribution of Dstar from signal region", {HistType::kTH1D, {axisEta}});
    registry.add("QA/hPhiDstarSideBand", "Phi distribution of Dstar from side band region", {HistType::kTH1D, {axisPhi}});
    registry.add("QA/hEtaDstarSideBand", "Eta distribution of Dstar from side band region", {HistType::kTH1D, {axisEta}});
    registry.add("QA/hPhiAssoTrack", "Phi distribution of Associated Track", {HistType::kTH1D, {axisPhi}});
    registry.add("QA/hEtaAssoTrack", "Eta distribution of Associated Track", {HistType::kTH1D, {axisEta}});
    // delta eta phi distribution
    registry.add("QA/hDPhiDstarAssoTrack", "Delta Phi distribution between Dstar and Associated Track", {HistType::kTH1D, {axisDeltaPhi}});
    registry.add("QA/hDEtaDstarAssoTrack", "Delta Eta distribution between Dstar and Associated Track", {HistType::kTH1D, {axisDeltaEta}});
    registry.add("QA/hDPhiDEtaDstarAssoTrack", "Delta Phi vs Delta Eta distribution between Dstar and Associated Track", {HistType::kTH2D, {axisDeltaPhi, axisDeltaEta}});
  }

  /// @brief Run the correlator for same event analysis
  /// @tparam isMC Boolean indicating if the analysis is for MC reconstructed data
  /// @tparam collisionsType Type of the collisions Table
  /// @tparam tracksType Type of the tracks Table
  /// @tparam candidatesType Type of the candidates Table
  /// @param collisions The collisions Table
  /// @param tracks The tracks Table
  /// @param candidates The candidates Table
  /// @return None
  template <bool isMC, typename collisionsType, typename tracksType, typename candidatesType>
  void runCorrelatorSameEvent(const collisionsType& collisions,
                              const tracksType& tracks,
                              const candidatesType& candidates
                              /*, aod::BCsWithTimestamps const&*/)
  {
    for (const auto& collision : collisions) {
      registry.fill(HIST("hTriggerColCandPairCounts"), 0); // counting trigger collision
      auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
      auto timestamp = bc.timestamp();
      binNumber = binningScheme.getBin(std::make_tuple(collision.posZ(), collision.multFT0M()));
      auto candidatesPerCol = candidates.sliceByCached(aod::hf_cand::collisionId, collision.globalIndex(), cache);
      auto tracksPerCol = tracks.sliceByCached(aod::track::collisionId, collision.globalIndex(), cache);

      if ((candidatesPerCol.size() != 0) && tracksPerCol.size() == 0) {
        continue;
      } // endif

      registry.fill(HIST("hTriggerColCandPairCounts"), 1); // counting number of trigger particle
      registry.fill(HIST("QA/hMultFT0M"), collision.multFT0M());
      registry.fill(HIST("QA/hCandsPerCol"), candidatesPerCol.size());
      registry.fill(HIST("QA/hAssoTracksPerCol"), tracksPerCol.size());
      registry.fill(HIST("QA/hCandsVsTracksPerCol"), candidatesPerCol.size(), tracksPerCol.size());

      int nCandsSignal = 0;
      int nCandsSideBand = 0;
      // Single particle distribution for canfdidates
      for (const auto& cand : candidatesPerCol) {
        if constexpr (isMC) {
          // Handle MC-specific logic here
          auto yCand = cand.y(constants::physics::MassDStar);
          if (std::abs(yCand) > yAbsDstarMax) {
            continue;
          }
          if (std::abs(cand.flagMcMatchRec()) == hf_decay::hf_cand_dstar::DecayChannelMain::DstarToPiKPi) { // if MC matching is successful at Reconstruction Level
            // auto ptMother = cand.ptBhadMotherPart();
            int const pdgBhadMother = cand.pdgBhadMotherPart();
            // For unknown reasons there are charm hadrons coming directly from beauty diquarks without an intermediate B-hadron which have an unreasonable correlation between the pT of the charm hadron and the beauty mother. We also remove charm hadrons from quarkonia.
            if (cand.originMcRec() == RecoDecay::OriginType::NonPrompt && (pdgBhadMother == 5101 || pdgBhadMother == 5103 || pdgBhadMother == 5201 || pdgBhadMother == 5203 || pdgBhadMother == 5301 || pdgBhadMother == 5303 || pdgBhadMother == 5401 || pdgBhadMother == 5403 || pdgBhadMother == 5503 || pdgBhadMother == 553 || pdgBhadMother == 555 || pdgBhadMother == 557)) { // o2-linter: disable=pdg/explicit-code, magic-number (constants not in the PDG header)
              continue;
            }
          } else {
            continue; // Skip candidates that are not successfully MC matched at Reconstruction Level
          }
        }
        auto gItriggerParticle = cand.globalIndex();
        if (cand.signSoftPi() > 0) {
          invMassDstarParticle = cand.invMassDstar();
          invMassD0Particle = cand.invMassD0();
        } else {
          invMassDstarParticle = cand.invMassAntiDstar();
          invMassD0Particle = cand.invMassD0Bar();
        }
        auto ptDstar = cand.pt();
        int const corrBinPtDstar = o2::analysis::findBin(binsPtCorrelations, ptDstar);
        auto deltaM = cand.invMassDstar() - cand.invMassD0();
        if (deltaM > signalRegionLefBound->at(corrBinPtDstar) && deltaM < signalRegionRightBound->at(corrBinPtDstar)) {
          // Signal Region
          registry.fill(HIST("QA/hPhiDstarSignal"), cand.phi());
          registry.fill(HIST("QA/hEtaDstarSignal"), cand.eta());
          nCandsSignal++;
        } else if (deltaM > rightSidebandInnerBoundary->at(corrBinPtDstar) && deltaM < rightSidebandOuterBoundary->at(corrBinPtDstar)) {
          // Side Band Region
          registry.fill(HIST("QA/hPhiDstarSideBand"), cand.phi());
          registry.fill(HIST("QA/hEtaDstarSideBand"), cand.eta());
          nCandsSideBand++;
        }
        // Fill correlation histograms for signal and sideband candidates versus number of associated tracks
        registry.fill(HIST("QA/hCandsSignalVsTracksPerCol"), nCandsSignal, tracksPerCol.size());
        registry.fill(HIST("QA/hCandsSideBandVsTracksPerCol"), nCandsSideBand, tracksPerCol.size());

        if (enableSeparateTables) {
          rowsDstar(collision.globalIndex(),
                    gItriggerParticle,
                    cand.phi(),
                    cand.eta(),
                    cand.pt(),
                    invMassDstarParticle,
                    invMassD0Particle,
                    timestamp,
                    binNumber);
        }
        if constexpr (isMC) {
          rowsDstarMcRec(cand.originMcRec(),
                         cand.pdgBhadMotherPart(),
                         cand.ptBhadMotherPart());
        }
      } // canidate loop

      // Single particle distribution for tracks
      for (const auto& track : tracksPerCol) {
        registry.fill(HIST("QA/hPhiAssoTrack"), track.phi());
        registry.fill(HIST("QA/hEtaAssoTrack"), track.eta());
        if (enableSeparateTables) {
          rowsAssoTrack(track.phi(),
                        track.eta(),
                        track.pt(),
                        binNumber,
                        collision.globalIndex(),
                        timestamp);
        }
      } // Track loop

      // Pair creation
      for (const auto& [triggerParticle, assocParticle] : soa::combinations(soa::CombinationsFullIndexPolicy(candidatesPerCol, tracksPerCol))) {
        auto gItriggerParticle = triggerParticle.globalIndex();
        auto gIassocParticle = assocParticle.globalIndex();

        // Track rejection based on daughter index
        if ((triggerParticle.prong0Id() == gIassocParticle) || (triggerParticle.prong1Id() == gIassocParticle) || (triggerParticle.prongPiId() == gIassocParticle)) {
          continue; // rejected pair if associated particle is same as any of daughter particle
        } // endif

        // Trigger Particle Rejection
        if (triggerParticle.pt() > ptDstarMax || triggerParticle.pt() < ptDstarMin) {
          continue;
        } // endif
        auto yDstar = triggerParticle.y(constants::physics::MassDStar);
        if (std::abs(yDstar) > yAbsDstarMax) {
          continue;
        } // endif

        registry.fill(HIST("hTriggerColCandPairCounts"), 2); // counting number of pairs
        registry.fill(HIST("QA/hDPhiDstarAssoTrack"), triggerParticle.phi() - assocParticle.phi());
        registry.fill(HIST("QA/hDEtaDstarAssoTrack"), triggerParticle.eta() - assocParticle.eta());
        registry.fill(HIST("QA/hDPhiDEtaDstarAssoTrack"), triggerParticle.phi() - assocParticle.phi(), triggerParticle.eta() - assocParticle.eta());

        if (triggerParticle.signSoftPi() > 0) {
          invMassDstarParticle = triggerParticle.invMassDstar();
          invMassD0Particle = triggerParticle.invMassD0();
        } else {
          invMassDstarParticle = triggerParticle.invMassAntiDstar();
          invMassD0Particle = triggerParticle.invMassD0Bar();
        }

        if constexpr (isMC) {
          // if MC matching is successful at Reconstruction Level
          if (std::abs(triggerParticle.flagMcMatchRec()) == hf_decay::hf_cand_dstar::DecayChannelMain::DstarToPiKPi) {
            int const pdgBhadMother = triggerParticle.pdgBhadMotherPart();
            if (triggerParticle.originMcRec() == RecoDecay::OriginType::NonPrompt && (pdgBhadMother == 5101 || pdgBhadMother == 5103 || pdgBhadMother == 5201 || pdgBhadMother == 5203 || pdgBhadMother == 5301 || pdgBhadMother == 5303 || pdgBhadMother == 5401 || pdgBhadMother == 5403 || pdgBhadMother == 5503 || pdgBhadMother == 553 || pdgBhadMother == 555 || pdgBhadMother == 557)) { // o2-linter: disable=pdg/explicit-code, magic-number (constants not in the PDG header)
              continue;
            }
          } else {
            continue; // Skip pair that are not successfully MC matched at Reconstruction Level
          }

          rowsDstarHadronPairMcRec(triggerParticle.originMcRec(),
                                   triggerParticle.pdgBhadMotherPart(),
                                   triggerParticle.ptBhadMotherPart());
        }

        // Fill Tables
        rowsDstarHadronPair(collision.globalIndex(),
                            gItriggerParticle,
                            triggerParticle.phi(),
                            triggerParticle.eta(),
                            triggerParticle.pt(),
                            invMassDstarParticle,
                            invMassD0Particle,
                            gIassocParticle,
                            assocParticle.phi(),
                            assocParticle.eta(),
                            assocParticle.pt(),
                            timestamp,
                            binNumber);

      } // D-H pair loop
    } // collision loop

  } // runCorrelatorSameEvent template function

  void processDataSameEvent(FilteredCollisions const& collisions, // only collisions who have altleast one D*
                            FilteredTracks const& tracks,
                            FilteredCandidates const& candidates,
                            aod::BCsWithTimestamps const&)
  {
    runCorrelatorSameEvent<false>(collisions, tracks, candidates);
  } // processDataSameEvent
  PROCESS_SWITCH(HfCorrelatorDstarHadrons, processDataSameEvent, "process only same event data", true);

  void processDataWithMixedEvent(FilteredCollisions const& collisions, // only collisions who have altleast one D*
                                 FilteredTracks const& tracks,
                                 FilteredCandidates const& candidates,
                                 aod::BCsWithTimestamps const&)
  {

    auto dstarHadronTuple = std::make_tuple(candidates, tracks);
    Pair<FilteredCollisions, FilteredCandidates, FilteredTracks, BinningType> const pairData{binningScheme, 5, -1, collisions, dstarHadronTuple, &cache};

    for (const auto& [c1, candidatesPerCol, c2, tracksPerCol] : pairData) {
      auto bc = c2.bc_as<aod::BCsWithTimestamps>();
      auto timestamp = bc.timestamp();
      for (const auto& [triggerParticle, assocParticle] : soa::combinations(soa::CombinationsFullIndexPolicy(candidatesPerCol, tracksPerCol))) {
        auto gItriggerParticle = triggerParticle.globalIndex();
        auto gIassocParticle = assocParticle.globalIndex();
        auto yDstar = triggerParticle.y(constants::physics::MassDStar);
        if (std::abs(yDstar) > yAbsDstarMax) {
          continue;
        } // endif

        binNumber = binningScheme.getBin(std::make_tuple(c2.posZ(), c2.multFT0M()));

        if (triggerParticle.signSoftPi() > 0) {
          invMassDstarParticle = triggerParticle.invMassDstar();
          invMassD0Particle = triggerParticle.invMassD0();
        } else {
          invMassDstarParticle = triggerParticle.invMassAntiDstar();
          invMassD0Particle = triggerParticle.invMassD0Bar();
        }

        // Fill Table
        rowsDstarHadronPair(c2.globalIndex(), // taking c2, why not c1?
                            gItriggerParticle,
                            triggerParticle.phi(),
                            triggerParticle.eta(),
                            triggerParticle.pt(),
                            invMassDstarParticle,
                            invMassD0Particle,
                            gIassocParticle,
                            assocParticle.phi(),
                            assocParticle.eta(),
                            assocParticle.pt(),
                            timestamp,
                            binNumber);

      } // D-H loop

    } // Event Mixing loop

  } // processDataWithMixedEvent
  PROCESS_SWITCH(HfCorrelatorDstarHadrons, processDataWithMixedEvent, "process only mixed events data", false);

  void processMCRecSameEvent(FilteredCollisions const& collisions,
                             FilteredTracks const& tracks,
                             FilteredCandidatesMcRec const& candidates,
                             aod::BCsWithTimestamps const&)
  {
    // Implementation for processing MC reconstructed same event data goes here
    runCorrelatorSameEvent<true>(collisions, tracks, candidates);
  }
  PROCESS_SWITCH(HfCorrelatorDstarHadrons, processMCRecSameEvent, "process only MC reconstructed same event data", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& context)
{
  return WorkflowSpec{adaptAnalysisTask<HfCorrelatorDstarHadronsCollisionSelector>(context),
                      adaptAnalysisTask<HfCorrelatorDstarHadrons>(context)};
}
