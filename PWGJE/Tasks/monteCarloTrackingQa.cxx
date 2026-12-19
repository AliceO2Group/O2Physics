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

/// \file   monteCarloTrackingQa.cxx
/// \author Tucker Hwang <mhwang@cern.ch>
/// \brief  QA of JJ, GJ, and MB MC track and event reconstruction performance

#include "PWGJE/Core/JetDerivedDataUtilities.h"
#include "PWGJE/DataModel/Jet.h"
#include "PWGJE/DataModel/JetReducedData.h"

#include "Common/CCDB/ctpRateFetcher.h"
#include "Common/Core/TrackSelection.h"
#include "Common/Core/TrackSelectionDefaults.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/runDataProcessing.h>

#include <TH1.h>
#include <TMCProcess.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <ranges>
#include <string>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;

enum EventSelectionStatus {
  failNch = 1,
  failReco = 2,
  failVtxZ = 3,
  failEventSel = 4,
  passAll = 5
};

struct MonteCarloTrackingQa {
  Service<o2::framework::O2DatabasePDG> pdg;

  HistogramRegistry registry;

  Configurable<std::string> eventSelections{"eventSelections", "sel8", "event selection"};
  Configurable<std::string> trackSelections{"trackSelections", "globalTracks", "track selection"};
  Configurable<bool> skipMBGapEvents{"skipMBGapEvents", false, "reject MB gap events"};
  Configurable<bool> applyRCTSelections{"applyRCTSelections", true, "apply RCT selections"};
  Configurable<std::string> rctSelection{"rctSelection", "CBT", "RCT selection to apply if applyRCTSelections is set to true"};
  Configurable<float> vtxZCut{"vtxZCut", 10.0f, "Vertex z-position cut"};

  // Tracking configurables
  Configurable<float> trackEtaRange{"trackEtaRange", 0.9, "eta acceptance for tracks"};
  Configurable<float> trackPtMin{"trackPtMin", 0.15, "minimum track pT"};
  Configurable<float> trackPtMax{"trackPtMax", 100.0, "maximum track pT"};
  Configurable<bool> doPtResolution{"doPtResolution", false, "fill pT resolution histograms in tracking processing"};
  Configurable<bool> doTrackingWrtIr{"doTrackingWrtIr", false, "measure tracking performance as a function of IR"};

  // Tracking histogram binnings
  ConfigurableAxis ptBinning{"ptBinning", {200, 0.15, 10.}, "pT axis binning in GeV/c"};
  ConfigurableAxis phiBinning{"phiBinning", {200, 0, o2::constants::math::TwoPI}, "phi axis binning"};
  ConfigurableAxis etaBinning{"etaBinning", {200, -0.9, 0.9}, "eta axis binning"};
  ConfigurableAxis rsnBinning{"rsnBinning", {100, -5., 5.}, "pT resolution binning"};
  ConfigurableAxis trackIrBinning{"trackIrBinning", {50, 0., 2000.0}, "Track IR axis binning in kHz"};

  // Collision configurables
  ConfigurableAxis nchBinning{"nchBinning", {51, -0.5, 50.5}, "Nch axis binning"};
  ConfigurableAxis collIrBinning{"collIrBinning", {50, 0., 50000.0}, "Collision IR axis binning"};
  Configurable<int> collNchMin{"collNchMin", -1, "minimum Nch for MC collisions; set to negative value to remove this check"};
  Configurable<bool> doCollisionsWrtIr{"doCollisionsWrtIr", false, "measure collision properties as a function of IR"};

  std::vector<int> eventSelectionBits;
  int trackSelection = -1;
  float intRateCurrentCollision = -1.;

  // filters for processTracks QA functions only:
  Filter trackCuts = (aod::jtrack::pt >= trackPtMin && aod::jtrack::pt < trackPtMax && nabs(aod::jtrack::eta) < trackEtaRange);
  Filter particleCuts = (aod::jmcparticle::pt >= trackPtMin && nabs(aod::jmcparticle::eta) < trackEtaRange);
  Filter eventMCDCuts = (nabs(aod::jcollision::posZ) < vtxZCut);
  Filter eventMCPCuts = (nabs(aod::jmccollision::posZ) < vtxZCut);

  using JetParticlesWithOriginal = soa::Join<aod::JetParticles, aod::JMcParticlePIs>;
  // using CollisionsFiltered = soa::Filtered<aod::JCollisions>;
  using CollisionsMCDFiltered = soa::Filtered<aod::JetCollisions>;
  using CollisionsMCPFiltered = soa::Filtered<aod::JetMcCollisions>;
  using TracksFiltered = soa::Filtered<aod::JetTracks>;
  using ParticlesFiltered = soa::Filtered<aod::JetParticles>;

  Preslice<aod::JetTracksMCD> tracksPerCollision = o2::aod::jtrack::collisionId;
  PresliceUnsorted<aod::JetTracksMCD> tracksPerMcParticle = o2::aod::jmctracklb::mcParticleId;

  template <soa::is_iterator Particle>
  bool isChargedPrimary(Particle const& particle)
  {
    if (!particle.isPhysicalPrimary())
      return false;
    constexpr float chargeUnit = 3.;
    auto p = pdg->GetParticle(particle.pdgCode());
    auto charge = 0.;
    if (p != nullptr) {
      charge = p->Charge();
    }
    return std::abs(charge) >= chargeUnit;
  }

  template <soa::is_iterator McCollision, soa::is_table RecoCollisions>
  EventSelectionStatus checkMcCollision(McCollision const& col, RecoCollisions const& recoCols, int nCh)
  {
    if ((collNchMin > 0) && (nCh < collNchMin))
      return EventSelectionStatus::failNch;
    if (recoCols.size() < 1.)
      return EventSelectionStatus::failReco;
    if (!(std::abs(col.posZ()) < vtxZCut))
      return EventSelectionStatus::failVtxZ;
    // don't do MB gap rejection here, do it outside
    if (!jetderiveddatautilities::selectCollision(recoCols.begin(), eventSelectionBits, false, applyRCTSelections, rctSelection))
      return EventSelectionStatus::failEventSel;
    return passAll;
  }

  template <typename T>
  int countNch(const T& particles)
  {
    int nch = 0;
    for (auto const& particle : particles) {
      if (!isChargedPrimary(particle)) {
        ++nch;
      }
    }
    return nch;
  }

  template <auto hist, soa::is_table Tracks>
  void fillSpectraHistograms(const Tracks& tracks, float weight)
  {
    for (auto const& track : tracks) {
      // apply track selection if MC tracks or data were passed, but not on MC particles
      if constexpr (requires { track.mcParticle(); }) {
        if (!jetderiveddatautilities::selectTrack(track, trackSelection))
          continue;
      }
      if constexpr (requires { track.isPhysicalPrimary(); }) {
        if (!isChargedPrimary(track))
          continue;
      }
      registry.fill(hist, track.pt(), track.eta(), track.phi(), weight);
    }
  }

  template <auto hist>
  void fillTrackingHistograms(float value, float weight)
  {
    if (doTrackingWrtIr)
      registry.fill(hist, value, intRateCurrentCollision, weight);
    else
      registry.fill(hist, value, weight);
  }

  static bool containsId(std::vector<int64_t> const& ids, int64_t id)
  {
    return std::find(ids.begin(), ids.end(), id) != ids.end();
  }

  void init(o2::framework::InitContext&)
  {
    eventSelectionBits = jetderiveddatautilities::initialiseEventSelectionBits(eventSelections);
    trackSelection = jetderiveddatautilities::initialiseTrackSelection(trackSelections);
    intRateCurrentCollision = -1.;

    AxisSpec ptAxis = {ptBinning, "#it{p}_{T} (GeV/#it{c})"};
    AxisSpec etaAxis = {etaBinning, "#eta"};
    AxisSpec phiAxis = {phiBinning, "#phi"};
    AxisSpec trackIrAxis = {trackIrBinning, "int. rate (kHz)"};
    AxisSpec collIrAxis = {collIrBinning, "int. rate (kHz)"};
    AxisSpec nchAxis = {nchBinning, "#it{N}_{ch}"};
    AxisSpec collStatusAxis = {5, 0.5, 5.5, "int. rate (kHz)"};

    if (doprocessCollisions) {
      // TAxis* axis;
      if (doCollisionsWrtIr)
        registry.add("coll_reco_eff", "collision status;status;IR (kHz)", {HistType::kTH2F, {collStatusAxis, collIrAxis}}, true);
      else
        registry.add("coll_reco_eff", "collision status;status;entries", HistType::kTH1F, {collStatusAxis}, true);
      auto axis = doCollisionsWrtIr ? registry.get<TH2>(HIST("coll_reco_eff"))->GetXaxis()
                                    : registry.get<TH1>(HIST("coll_reco_eff"))->GetXaxis();
      axis->SetBinLabel(1, "all");
      axis->SetBinLabel(2, "nch");
      axis->SetBinLabel(3, "reco");
      axis->SetBinLabel(4, "pass vtx z");
      axis->SetBinLabel(5, "pass event sel");
      // if (checkPtHard) {
      //   registry.add("pthat_corr", "ptHat from weight vs .ptHard();via weight;via ptHard()", {HistType::kTH2F, {{200, 0.0, 200.0}, {200, 0.0, 200.0}}});
      // }
    }

    if (doprocessTrackingNew) {
      if (doCollisionsWrtIr) {
        registry.add("pt_mcp", "Particle #it{p}_{T} spectrum;#it{p}_{T, gen} (GeV/#it{c});IR (kHz)", HistType::kTH2F, {ptAxis, trackIrAxis}, true);
        registry.add("pt_mcp_assoc", "Associated particle #it{p}_{T} spectrum;#it{p}_{T,gen} (GeV/#it{c});IR (kHz)", HistType::kTH2F, {ptAxis, trackIrAxis}, true);
        // purity histograms
        registry.add("pt_mcd", "Track #it{p}_{T} spectrum;#it{p}_{T, det} (GeV/#it{c});IR (kHz)", HistType::kTH2F, {ptAxis, trackIrAxis}, true);
        registry.add("pt_mcd_assoc", "Associated track #it{p}_{T} spectrum;#it{p}_{T,det} (GeV/#it{c});IR (kHz)", HistType::kTH2F, {ptAxis, trackIrAxis}, true);
      } else {
        // efficiency histograms
        registry.add("pt_mcp", "Particle #it{p}_{T} spectrum;#it{p}_{T, gen} (GeV/#it{c})", HistType::kTH1F, {ptAxis}, true);
        registry.add("pt_mcp_assoc", "Associated particle #it{p}_{T} spectrum;#it{p}_{T,gen} (GeV/#it{c})", HistType::kTH1F, {ptAxis}, true);
        // purity histograms
        registry.add("pt_mcd", "Track #it{p}_{T} spectrum;#it{p}_{T, det} (GeV/#it{c})", HistType::kTH1F, {ptAxis}, true);
        registry.add("pt_mcd_assoc", "Associated track #it{p}_{T} spectrum;#it{p}_{T,det} (GeV/#it{c})", HistType::kTH1F, {ptAxis}, true);
      }

      if (doPtResolution) {
        // pT resolution histograms
        registry.add("pt_rsn_residual", "#it{p}_{T} resolution (via residual) ;#it{p}_{T,gen} (GeV/#it{c});#frac{#it{p}_{T,gen} - #it{p}_{T,det}}{#it{p}_{T,gen}} (%)", {HistType::kTH2F, {ptAxis, rsnBinning}}, true);
        registry.add("pt_rsn_covmat", "#it{p}_{T} resolution (via cov. matrix);#it{p}_{T,det} (GeV/#it{c});#delta #it{p}_{T} / #it{p}_{T} (%)", {HistType::kTH2F, {ptAxis, rsnBinning}}, true);
      }
    }

    if (doprocessTrackingNew2) {
      const char* ptAxisName = "#it{p}_{T,gen} (GeV/#it{c})";
      const char* irAxisName = "IR (kHz)";
      for (const auto& [name, title] : {
             std::pair<std::string, std::string>{"pt_mcp", "Particle #it{p}_{T} spectrum"},
             {"pt_mcp_reco", "Associated particle #it{p}_{T} spectrum"},
             {"pt_mcp_reco_sel", "Associated particle #it{p}_{T} spectrum (collision selected)"},
             {"pt_mcp_reco_rej", "Associated particle #it{p}_{T} spectrum (collision rejected)"},
             {"pt_mcp_reco_mig", "Associated particle #it{p}_{T} spectrum (wrong/no collision)"}}) {
        if (doCollisionsWrtIr)
          registry.add(name.c_str(), Form("%s;%s;%s", title.c_str(), ptAxisName, irAxisName), HistType::kTH2F, {ptAxis, trackIrAxis}, true);
        else
          registry.add(name.c_str(), Form("%s;%s", title.c_str(), ptAxisName), HistType::kTH1F, {ptAxis}, true);
      }
    }

    if (doprocessSpectraData || doprocessSpectraMCD) {
      registry.add("track_pt_eta_phi", "Track spectra;#it{p}_{T} (GeV/#it{c});#eta;#phi", {HistType::kTH3F, {ptBinning, etaBinning, phiBinning}}, true);
    }
    if (doprocessSpectraMCP) {
      registry.add("part_pt_eta_phi", "Particle spectra;#it{p}_{T} (GeV/#it{c});#eta;#phi", {HistType::kTH3F, {ptBinning, etaBinning, phiBinning}}, true);
    }
  }

  void processCollisions(aod::JetMcCollision const& mcCollision,
                         soa::SmallGroups<aod::JetCollisionsMCD> const& collisions,
                         ParticlesFiltered const& particles)
  {
    int nch = countNch(particles);
    if (skipMBGapEvents && mcCollision.getSubGeneratorId() == jetderiveddatautilities::JCollisionSubGeneratorId::mbGap)
      return;
    auto status = checkMcCollision(mcCollision, collisions, nch);
    for (int i = 1; i <= status; ++i) {
      if (doCollisionsWrtIr)
        registry.fill(HIST("coll_reco_eff"), i, mcCollision.hadronicRate(), mcCollision.weight());
      else
        registry.fill(HIST("coll_reco_eff"), i, mcCollision.weight());
    }
  }
  PROCESS_SWITCH(MonteCarloTrackingQa, processCollisions, "Measure collision reconstruction performance", true);

  void processTracking(aod::JetMcCollision const& mcCollision,
                       soa::SmallGroups<aod::JetCollisionsMCD> const& collisions,
                       soa::Join<aod::JetTracksMCD, aod::JTrackExtras, aod::JTrackPIs> const& tracks,
                       soa::Filtered<JetParticlesWithOriginal> const& particles)
  {
    if (skipMBGapEvents && mcCollision.getSubGeneratorId() == jetderiveddatautilities::JCollisionSubGeneratorId::mbGap)
      return;
    int nch = countNch(particles);
    if (checkMcCollision(mcCollision, collisions, nch) != EventSelectionStatus::passAll)
      return;

    intRateCurrentCollision = mcCollision.hadronicRate();
    for (auto const& particle : particles) {
      if (!isChargedPrimary(particle)) {
        continue;
      }
      fillTrackingHistograms<HIST("pt_mcp")>(particle.pt(), mcCollision.weight());
    }

    for (auto const& collision : collisions) {
      if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection) || !(std::abs(collision.posZ()) < vtxZCut)) {
        continue;
      }

      auto collTracks = tracks.sliceBy(tracksPerCollision, collision.globalIndex());
      for (auto const& collTrack : collTracks) {

        if (!jetderiveddatautilities::selectTrack(collTrack, trackSelection))
          continue;
        fillTrackingHistograms<HIST("pt_mcd")>(collTrack.pt(), mcCollision.weight());

        if (collTrack.has_mcParticle()) {
          fillTrackingHistograms<HIST("pt_mcd_assoc")>(collTrack.pt(), mcCollision.weight());
          const auto particle = collTrack.mcParticle_as<JetParticlesWithOriginal>();
          fillTrackingHistograms<HIST("pt_mcp_assoc")>(particle.pt(), mcCollision.weight());

          if (doPtResolution) {
            auto ptResidual = (collTrack.pt() - particle.pt()) / particle.pt();
            registry.fill(HIST("pt_rsn_residual"), particle.pt(), ptResidual, mcCollision.weight());
          }
        }
        if (doPtResolution) {
          registry.fill(HIST("pt_rsn_covmat"), collTrack.pt(), collTrack.sigma1Pt() * collTrack.pt(), mcCollision.weight());
        }
      }
    }
  }
  PROCESS_SWITCH(MonteCarloTrackingQa, processTracking, "Measure tracking performance: efficiency, purity, pT resolution", false);

  void processTrackingNew(soa::Filtered<aod::JetMcCollisions>::iterator const& mcCollision,
                          soa::SmallGroups<aod::JetCollisionsMCD> const& collisions,
                          soa::Filtered<aod::JetParticles> const& particles,
                          soa::Filtered<soa::Join<aod::JetTracksMCD, aod::JTrackExtras>> const& tracks)
  {
    int nch = countNch(particles);
    if (checkMcCollision(mcCollision, collisions, nch) != EventSelectionStatus::passAll)
      return;

    bool hasRecoCollision = false;
    for (auto const& collision : collisions) {
      if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection))
        continue;
      if (std::abs(collision.posZ()) > vtxZCut) {
        continue;
      }
      hasRecoCollision = true;
      intRateCurrentCollision = mcCollision.hadronicRate();
      break;
    }

    if (!hasRecoCollision)
      return;
    // only process particles from MC collisions with at least one accepted reco collision
    // to decouple the event selection efficiency from the tracking efficiency
    for (auto const& particle : particles) {
      // pT minimum and eta cut already all applied by Filter
      if (!isChargedPrimary(particle)) {
        continue;
      }
      fillTrackingHistograms<HIST("pt_mcp")>(particle.pt(), mcCollision.weight());
      auto partTracks = tracks.sliceBy(tracksPerMcParticle, particle.globalIndex());
      for (auto const& partTrack : partTracks) {
        if (!jetderiveddatautilities::selectTrack(partTrack, trackSelection))
          continue;
        fillTrackingHistograms<HIST("pt_mcp_assoc")>(particle.pt(), mcCollision.weight());
        break; // count each particle once
      }
      for (auto const& track : partTracks) {
        if (track.pt() < trackPtMin || track.pt() > trackPtMax) {
          LOGP(fatal, "slice returned a track that fails the filter");
        }
      }
    }
  }
  PROCESS_SWITCH(MonteCarloTrackingQa, processTrackingNew, "Measure tracking performance: efficiency, purity, pT resolution", false);

  void processTrackingNew2(soa::Filtered<aod::JetMcCollisions>::iterator const& mcCollision,
                           soa::SmallGroups<aod::JetCollisionsMCD> const& collisions,
                           soa::Filtered<aod::JetParticles> const& particles,
                           aod::JetTracksMCD const& tracks)
  {
    int nch = countNch(particles);
    if (checkMcCollision(mcCollision, collisions, nch) != EventSelectionStatus::passAll) {
      return;
    }

    // reco collisions of this MC collision: all of them, and the subset passing event selection
    std::vector<int64_t> ownCollisionIds, selectedCollisionIds;
    for (auto const& collision : collisions) {
      ownCollisionIds.push_back(collision.globalIndex());
      if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection))
        continue;
      if (std::abs(collision.posZ()) > vtxZCut) {
        continue;
      }
      selectedCollisionIds.push_back(collision.globalIndex());
      intRateCurrentCollision = mcCollision.hadronicRate();
    }
    // decouple event selection: only MC collisions with at least one selected reco collision
    if (selectedCollisionIds.empty()) {
      return;
    }
    const float w = mcCollision.weight();
    // registry.fill(HIST("assoc/nSelectedCollisions"), selectedCollisionIds.size(), w);

    for (auto const& particle : particles) {
      // pT minimum and eta cut already applied by Filter
      if (!isChargedPrimary(particle)) {
        continue;
      }
      fillTrackingHistograms<HIST("pt_mcp")>(particle.pt(), w);

      bool isReco = false, isRecoSelectedColl = false, isRecoRejectedColl = false;
      for (auto const& track : tracks.sliceBy(tracksPerMcParticle, particle.globalIndex())) {
        if (!jetderiveddatautilities::selectTrack(track, trackSelection) || track.pt() < trackPtMin || std::abs(track.eta()) > trackEtaRange) {
          continue;
        }
        // loosest check: particle is reconstructed, but no checks on its associated reco collision;
        // could be associated to any reco collision (not necessarily one associated to this MC collision)
        // or even be associated to no collision at all (an orphan track)
        isReco = true;

        if (containsId(selectedCollisionIds, track.collisionId())) {
          // best case: particle is reconstructed, AND is associated with one of the reco collisions
          // associated with this MC collision, AND the reco collision passed event selections
          isRecoSelectedColl = true;
          // break since this is the best case: we found one "best case" associated track and don't need to check the others
          break;
        }
        if (containsId(ownCollisionIds, track.collisionId())) {
          // second best case: particle is reconstructed, AND is associated with one of the reco collisions
          // associated with this MC collision, BUT the reco collision did not pass event selections
          isRecoRejectedColl = true;
          // no break yet since a different associated track might have its reco collision pass the event selections
        }
      }
      if (isReco) {
        // at least one associated tracks passed track selections (its reco collision ignored)
        fillTrackingHistograms<HIST("pt_mcp_reco")>(particle.pt(), w);
      }
      // all exclusive outcomes: isRecoSelectedColl, isRecoRejectedColl, migrated;
      // to get particles not reconstructed at all, do pt_mcp - pt_mcp_reco
      if (isRecoSelectedColl) {
        fillTrackingHistograms<HIST("pt_mcp_reco_sel")>(particle.pt(), w);
      } else if (isRecoRejectedColl) {
        fillTrackingHistograms<HIST("pt_mcp_reco_rej")>(particle.pt(), w);
      } else if (isReco) {
        // couldn't find a track in any of the reco collisions associated to this MC collision, so it must have migrated
        fillTrackingHistograms<HIST("pt_mcp_reco_mig")>(particle.pt(), w);
      }
    }
  }
  PROCESS_SWITCH(MonteCarloTrackingQa, processTrackingNew2, "Tracking efficiency split by vertex association", false);

  void processSpectraData(CollisionsMCDFiltered::iterator const& collision,
                          const TracksFiltered& tracks)
  {
    if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits, false, applyRCTSelections, rctSelection))
      return;
    fillSpectraHistograms<HIST("track_pt_eta_phi")>(tracks, 1.0);
  }
  PROCESS_SWITCH(MonteCarloTrackingQa, processSpectraData, "Measure track spectra in data", false);

  void processSpectraMCD(CollisionsMCDFiltered::iterator const& collision,
                         const TracksFiltered& tracks)
  {
    if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection))
      return;
    fillSpectraHistograms<HIST("track_pt_eta_phi")>(tracks, collision.weight());
  }
  PROCESS_SWITCH(MonteCarloTrackingQa, processSpectraMCD, "Measure detector-level track spectra in MC", false);

  void processSpectraMCP(CollisionsMCPFiltered::iterator const& mcCollision,
                         const ParticlesFiltered& particles)
  {
    // only apply Z cut and MB gap skipping selections
    if (skipMBGapEvents && mcCollision.getSubGeneratorId() == jetderiveddatautilities::JCollisionSubGeneratorId::mbGap)
      return;
    // for (auto const& track : particles) {
    //   // apply track selection if MC tracks or data were passed, but not on MC particles
    //   if constexpr (requires { track.mcParticle(); }) {
    //     if (!jetderiveddatautilities::selectTrack(track, trackSelection))
    //       continue;
    //   }
    //   registry.fill(hist, track.pt(), track.eta(), track.phi(), weight);
    // }
    fillSpectraHistograms<HIST("part_pt_eta_phi")>(particles, mcCollision.weight());
  }
  PROCESS_SWITCH(MonteCarloTrackingQa, processSpectraMCP, "Measure generator-level particle spectra in MC", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<MonteCarloTrackingQa>(cfgc)};
}
