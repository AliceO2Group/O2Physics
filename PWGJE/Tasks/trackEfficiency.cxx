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

/// \file   trackEfficiency.cxx
/// \author Aimeric Landou <aimeric.landou@cern.ch>
/// \brief task that creates the histograms necessary for computation of efficiency and purity functions in offline postprocess macros; also can make mcparticle and track QC histograms

#include "PWGJE/Core/JetDerivedDataUtilities.h"
#include "PWGJE/DataModel/Jet.h"
#include "PWGJE/DataModel/JetReducedData.h"

#include "Common/Core/TrackSelection.h"
#include "Common/Core/TrackSelectionDefaults.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CommonConstants/MathConstants.h>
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
#include <TH2.h>
#include <TMCProcess.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <ranges>
#include <string>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;

struct TrackEfficiency {
  Service<o2::framework::O2DatabasePDG> pdg{};

  using JetParticlesWithOriginal = soa::Join<aod::JetParticles, aod::JMcParticlePIs>;

  HistogramRegistry registry;

  Configurable<std::string> eventSelections{"eventSelections", "sel8", "choose event selection"};
  Configurable<std::string> trackSelections{"trackSelections", "globalTracks", "set track selections; other option: uniformTracks"};
  Configurable<bool> skipMBGapEvents{"skipMBGapEvents", false, "flag to choose to reject min. bias gap events"};
  Configurable<bool> applyRCTSelections{"applyRCTSelections", true, "decide to apply RCT selections"};
  Configurable<std::string> rctSelection{"rctSelection", "CBT", "RCT selection to apply if applyRCTSelections is set to true"};

  // Tracking efficiency process function configurables:
  Configurable<bool> checkPrimaryPart{"checkPrimaryPart", true, "0: doesn't check mcparticle.isPhysicalPrimary() - 1: checks particle.isPhysicalPrimary()"};
  Configurable<bool> cutCentrality{"cutCentrality", false, ""};
  Configurable<bool> checkCentFT0M{"checkCentFT0M", false, "0: centFT0C as default, 1: use centFT0M estimator"};
  Configurable<bool> checkOccupancy{"checkOccupancy", false, "check occupancy only in general purpose Pb-Pb MC, default as false"};
  Configurable<int> acceptSplitCollisions{"acceptSplitCollisions", 0, "0: only look at mcCollisions that are not split; 1: accept split mcCollisions, 2: accept split mcCollisions but only look at the first reco collision associated with it"};
  Configurable<float> trackEtaAcceptanceCountQA{"trackEtaAcceptanceCountQA", 0.9, "eta acceptance"}; // removed from actual cuts for now because all the histograms have an eta axis
  Configurable<float> centralityMin{"centralityMin", -999, ""};
  Configurable<float> centralityMax{"centralityMax", 999, ""};
  Configurable<float> etaMin{"etaMin", -0.9, "minimum eta for reconstructed tracks"};
  Configurable<float> etaMax{"etaMax", 0.9, "maximum eta for reconstructed tracks"};
  Configurable<float> pTmin{"pTMin", 0.15, "minimum pT for reconstructed tracks"};
  Configurable<float> vertexZCut{"vertexZCut", 10.0f, "Accepted z-vertex range"};
  Configurable<float> trackDcaZmax{"trackDcaZmax", 99, "additional cut on dcaZ to PV for tracks; uniformTracks in particular don't cut on this at all"};
  Configurable<float> ptHighEffMax{"ptHighEffMax", 100., "maximum pT in efficiency histograms for high pT (minimum is set by upper limit of ptLowEffBinning parameter)"};
  Configurable<int> ptHighEffNBins{"ptHighEffNBins", 18, "number of pt bins in efficiency histograms for high pT"};
  ConfigurableAxis ptLowEffBinning{"ptLowEffBinning", {200, 0., 10.}, "binning of low pT axis in efficiency histograms"};

  // Track QA process function configurables:
  Configurable<float> trackQAEtaMin{"trackQAEtaMin", -0.9, "minimum eta acceptance for tracks in the processTracks QA"};
  Configurable<float> trackQAEtaMax{"trackQAEtaMax", 0.9, "maximum eta acceptance for tracks in the processTracks QA"};
  Configurable<float> trackQAPtMin{"trackQAPtMin", 0.15, "minimum pT acceptance for tracks in the processTracks QA"};
  Configurable<float> trackQAPtMax{"trackQAPtMax", 100.0, "maximum pT acceptance for tracks in the processTracks QA"};
  Configurable<int> trackOccupancyInTimeRangeMax{"trackOccupancyInTimeRangeMax", 999999, "maximum occupancy of tracks in neighbouring collisions in a given time range; only applied for reconstructed tracks, not mc particles"};
  Configurable<int> trackOccupancyInTimeRangeMin{"trackOccupancyInTimeRangeMin", 0, "minimum occupancy of tracks in neighbouring collisions in a given time range; only applied for reconstructed tracks, not mc particles"};

  ConfigurableAxis centralityBinning{"centralityBinning", {VARIABLE_WIDTH, 0., 10., 50., 70., 100}, "binning of centrality histograms"};
  ConfigurableAxis intRateBinning{"intRateBinning", {100, 0., 10000.0}, "binning for interaction rate axis"};
  ConfigurableAxis phiEffBinning{"phiEffBinning", {200, -1., 7.}, "binning for phi axis in efficiency histograms"};
  ConfigurableAxis etaEffBinning{"etaEffBinning", {200, -1., 1.}, "binning for eta axis in efficiency histograms"};

  Configurable<float> ptHatMin{"ptHatMin", -999, "min pT hat of collisions"};
  Configurable<float> ptHatMax{"ptHatMax", 999, "max pT hat of collisions"};
  Configurable<float> pTHatExponent{"pTHatExponent", 4.0, "exponent of the event weight for the calculation of pTHat"};
  Configurable<float> simPtRef{"simPtRef", 10.0, "reference pT for the back-calculation of pTHat from the event weight"};
  Configurable<float> pTHatMaxFractionMCD{"pTHatMaxFractionMCD", 999.0, "maximum fraction of hard scattering for reconstructed track acceptance in MC"};
  Configurable<float> pTHatMaxFractionMCP{"pTHatMaxFractionMCP", 999.0, "maximum fraction of hard scattering for particle acceptance in MC"};

  Configurable<bool> useTrueTrackWeight{"useTrueTrackWeight", true, "test configurable, should be set to 1 then config removed once well tested"};

  // Normalization FT0 by means
  struct FT0A : ConfigurableGroup {
    std::string prefix = "ft0a";
    Configurable<float> mean{"mean", 3499., "Mean FT0A signal"};
    Configurable<float> meanMCDetLevel{"meanMCDetLevel", 2640., "Mean FT0A signal at MC detector level"};
  } ft0a;

  struct FT0C : ConfigurableGroup {
    std::string prefix = "ft0c";
    Configurable<float> mean{"mean", 844.6, "Mean FT0C signal"};
    Configurable<float> meanMCDetLevel{"meanMCDetLevel", 802.9, "Mean FT0C signal at MC detector level"};
  } ft0c;

  // FT0C event activity thresholds
  struct Hist : ConfigurableGroup {
    std::string prefix = "hist";

    // Raw data
    ConfigurableAxis multFT0CThresh{"multFT0CThresh", {VARIABLE_WIDTH, 0.0, 0.109421, 0.215022, 0.343214, 0.50515, 0.712277, 0.978245, 1.3189, 1.75744, 2.36001, 3.59696, 25.}, "Percentiles of scaled FT0C: 100%, 90%, 80%, 70%, 60%, 50%, 40%, 30%, 20%, 10%, 1%"};
    ConfigurableAxis multFT0MThresh{"multFT0MThresh", {VARIABLE_WIDTH, 0.0, 0.130987, 0.237916, 0.36664, 0.528441, 0.734705, 0.996611, 1.32785, 1.74896, 2.31024, 3.37852, 25.}, "Percentiles of scaled FT0M: 100%, 90%, 80%, 70%, 60%, 50%, 40%, 30%, 20%, 10%, 1%"};

    // MC detector-level data
    ConfigurableAxis multFT0CThreshMCDetLevel{"multFT0CThreshMCDetLevel", {VARIABLE_WIDTH, 0.0, 0.124992, 0.243769, 0.380291, 0.543998, 0.748078, 1.00424, 1.3237, 1.72648, 2.27373, 3.43144, 25.}, "Percentiles of scaled FT0C: 100%, 90%, 80%, 70%, 60%, 50%, 40%, 30%, 20%, 10%, 1%"};
    ConfigurableAxis multFT0MThreshMCDetLevel{"multFT0MThreshMCDetLevel", {VARIABLE_WIDTH, 0.0, 0.142622, 0.262095, 0.397069, 0.558622, 0.762008, 1.01685, 1.33219, 1.72377, 2.24008, 3.26309, 25.}, "Percentiles of scaled FT0M: 100%, 90%, 80%, 70%, 60%, 50%, 40%, 30%, 20%, 10%, 1%"};
  } hist;

  struct cfgVertexSplitting : ConfigurableGroup {
    std::string prefix = "cfgVertexSplitting";
    ConfigurableAxis ptHardBinning{"ptHardBinning", {VARIABLE_WIDTH, 0., 5., 7., 10., 15., 20., 30., 50., 80., 120., 200., 600.}, "pThard axis binning"};
    Configurable<bool> applyMcVertexZCut{"applyMcVertexZCut", true, "apply vertex Z cut on MC collisions"};
    Configurable<bool> useEventWeight{"useEventWeight", true, "fill with the MC collision weight"};
  } cfgVertexSplitting;

  // categories are NOT exclusive
  enum SplitResult { splitResultAll = 0,            // all MC collisions within z-vertex and passing subgenerator ID filter
                     splitResultAtLeastOneReco,     // >= 1 associated reco collision
                     splitResultAtLeastTwoReco,     // >= 2 associated reco collisions
                     splitResultExactlyOneSelected, // exactly 1 selected reco collision
                     splitResultAtLeastTwoSelected, // >= 2 selected reco collisions (split vertex)
                     NSplitResults };

  // New efficiency task configurables
  struct cfgEffGapQa : ConfigurableGroup {
    std::string prefix = "cfgEffGapQa";

    Configurable<int> ptHardMin{"ptHardMin", -1, "minimum pThard for MC collisions; set to negative value to remove this check"};
    Configurable<bool> requireSingleSelectedColl{"requireSingleSelectedColl", false, "only look at MC collisions with exactly one selected reco collision"};
    Configurable<float> trackEtaRange{"trackEtaRange", 0.9, "eta acceptance for tracks"};
    Configurable<float> trackPtMin{"trackPtMin", 0.15, "minimum track pT"};
    Configurable<float> trackPtMax{"trackPtMax", 100.0, "maximum track pT"};
    Configurable<bool> doWrtIr{"doWrtIr", false, "measure tracking performance as a function of IR"};
    Configurable<bool> doWrtPtHard{"doWrtPtHard", false, "measure tracking performance as a function of pThard"};
    Configurable<bool> doWrtEtaPhi{"doWrtEtaPhi", false, "measure tracking performance as a function of eta and phi"};
    ConfigurableAxis ptBinning{"ptBinning", {200, 0.15, 10.}, "pT axis binning in GeV/c"};
    ConfigurableAxis irBinning{"irBinning", {50, 0., 1000.0}, "Track IR axis binning in kHz"};
    ConfigurableAxis ptHardBinning{"ptHardBinning", {60, 0., 300.0}, "pThard axis binning in GeV/c"};
    ConfigurableAxis etaBinning{"etaBinning", {60, -0.9, 0.9}, "eta axis binning"};
    ConfigurableAxis phiBinning{"phiBinning", {60, 0, o2::constants::math::TwoPI}, "phi axis binning"};
  } cfgEffGapQa;
  // should check if this actually works this way or not
  Filter mcCollisionCuts = (nabs(aod::jmccollision::posZ) <= vertexZCut &&
                            ((skipMBGapEvents.node() == false) || (aod::jmccollision::getSubGeneratorId != static_cast<int>(jetderiveddatautilities::JCollisionSubGeneratorId::mbGap))));

  // systematics variation - Run 2 guidelines: https://twiki.cern.ch/twiki/bin/view/ALICE/AliDPGtoolsTrackSystematicUncertainty
  TrackSelection customTrackSelection;
  Configurable<bool> useCustomTrackSelection{"useCustomTrackSelection", false, "whether to use the custom cuts (used for cut variation for tracking efficiency systematics)"};
  Configurable<int> effSystMinNCrossedRowsTPC{"effSystMinNCrossedRowsTPC", 70, "min number of crossed rows TPC"};
  Configurable<bool> effSystMinNCrossedRowsTPCUseAlternateCut{"effSystMinNCrossedRowsTPCUseAlternateCut", false, "min number of crossed rows TPC - alternate cut of 120 - 5./pt"};
  Configurable<float> effSystMinNCrossedRowsOverFindableClustersTPC{"effSystMinNCrossedRowsOverFindableClustersTPC", 0.8, "min ratio of crossed rows over findable clusters TPC"};
  Configurable<float> effSystMaxChi2PerClusterTPC{"effSystMaxChi2PerClusterTPC", 4.0, "max chi2 per cluster TPC"};
  Configurable<float> effSystMaxChi2PerClusterITS{"effSystMaxChi2PerClusterITS", 36.0, "max chi2 per cluster ITS"};
  // Configurable<float> effSystMaxDcaXY{"effSystMaxDcaXY", 0.0105 * 0.035 / pT^1.1 ????, "max DCA to vertex xy"}; not including this for now as it's a function with 3 parameters
  Configurable<float> effSystMaxDcaZ{"effSystMaxDcaZ", 2.0, "max DCA to vertex z"};
  Configurable<int> effSystMinNrequiredHits{"effSystMinNrequiredHits", 1, "minimum number of hits among the 3 innermost layers of the ITS"};

  std::vector<int> eventSelectionBits;
  int trackSelection = -1;
  float pTHatSettingSentinelValue = 999.0;

  enum AcceptSplitCollisionsOptions {
    NonSplitOnly = 0,
    SplitOkCheckAnyAssocColl,      // 1
    SplitOkCheckFirstAssocCollOnly // 2
  };

  enum class TrackSample {
    Data,
    MCDetLevel
  };

  template <typename TJetTrack>
  bool isAcceptedTrack(TJetTrack const& jetTrack)
  {
    if (!useCustomTrackSelection) {
      if (jetderiveddatautilities::selectTrack(jetTrack, trackSelection) && jetderiveddatautilities::selectTrackDcaZ(jetTrack, trackDcaZmax)) { // if track selection is uniformTrack, dcaZ cuts need to be added as they aren't in the selection so that they can be studied here
        return true;
      }
    } else {
      const auto& aodTrack = jetTrack.template track_as<soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA>>();
      if (effSystMinNCrossedRowsTPCUseAlternateCut && (aodTrack.tpcNClsCrossedRows() < 120 - 5. / aodTrack.pt())) { // o2-linter: disable=magic-number (TPC nCrossedRows calculation)
        return false;
      }
      if (customTrackSelection.IsSelected(aodTrack)) {
        return true;
      }
    }
    return false;
  }

  bool isChargedParticle(int code)
  {
    const float chargeUnit = 3.;
    auto p = pdg->GetParticle(code);
    auto charge = 0.;
    if (p != nullptr) {
      charge = p->Charge();
    }
    return std::abs(charge) >= chargeUnit;
  }

  template <TrackSample sample, typename TCollision, typename TJetTracks>
  void fillTrackHistograms(TCollision const& collision, TJetTracks const& jetTracks, float weight = 1.0)
  {
    const float meanFT0A = sample == TrackSample::Data ? ft0a.mean.value : ft0a.meanMCDetLevel.value;
    const float meanFT0C = sample == TrackSample::Data ? ft0c.mean.value : ft0c.meanMCDetLevel.value;
    const auto ft0Metrics = getFT0Metrics(collision, meanFT0A, meanFT0C);
    const auto scaledFT0C = ft0Metrics.scaledFT0C;
    const auto scaledFT0M = ft0Metrics.scaledFT0M;

    for (auto const& track : jetTracks) {
      if (!isAcceptedTrack(track)) {
        continue;
      }

      float pTHat = simPtRef / (std::pow(weight, 1.0 / pTHatExponent));
      if (track.pt() > pTHatMaxFractionMCD * pTHat) {
        continue;
      }

      float centrality = checkCentFT0M ? collision.centFT0M() : collision.centFT0C();

      registry.fill(HIST("h_track_pt"), track.pt(), weight);
      registry.fill(HIST("h_track_eta"), track.eta(), weight);
      registry.fill(HIST("h_track_phi"), track.phi(), weight);
      registry.fill(HIST("h_track_energy"), track.energy(), weight);
      registry.fill(HIST("h2_centrality_track_pt"), centrality, track.pt(), weight);
      registry.fill(HIST("h2_centrality_track_eta"), centrality, track.eta(), weight);
      registry.fill(HIST("h2_centrality_track_phi"), centrality, track.phi(), weight);
      registry.fill(HIST("h2_centrality_track_energy"), centrality, track.energy(), weight);
      registry.fill(HIST("h2_track_pt_track_sigma1overpt"), track.pt(), track.sigma1Pt(), weight);
      registry.fill(HIST("h2_track_pt_track_sigmapt"), track.pt(), track.sigma1Pt() * track.pt(), weight);
      registry.fill(HIST("h2_track_pt_high_track_sigma1overpt"), track.pt(), track.sigma1Pt(), weight);
      registry.fill(HIST("h2_track_pt_high_track_sigmapt"), track.pt(), track.sigma1Pt() * track.pt(), weight);
      registry.fill(HIST("h3_intrate_centrality_track_pt"), collision.hadronicRate(), centrality, track.pt(), weight);
      registry.fill(HIST("h3_track_pt_track_eta_track_phi"), track.pt(), track.eta(), track.phi(), weight);

      if constexpr (sample == TrackSample::Data) {
        registry.fill(HIST("hScaledFT0CTrackPt"), scaledFT0C, track.pt(), weight);
        registry.fill(HIST("hScaledFT0MTrackPt"), scaledFT0M, track.pt(), weight);
      } else {
        registry.fill(HIST("hScaledFT0CTrackPt_MCDetLevel"), scaledFT0C, track.pt(), weight);
        registry.fill(HIST("hScaledFT0MTrackPt_MCDetLevel"), scaledFT0M, track.pt(), weight);
      }
    }
  }

  template <typename TMCCollision, typename TCollisions, typename TParticles, typename TTracks>
  void fillParticlesHistograms(TMCCollision const& /*mcCollision*/, TCollisions const& collisions, TParticles const& mcparticles, const TTracks& tracks, float weight = 1.0)
  {
    // float centrality = checkCentFT0M ? mcCollision.centFT0M() : mcCollision.centFT0C(); mcCollision.centFT0C() isn't filled at the moment; can be added back when it is
    float centrality = checkCentFT0M ? collisions.begin().centFT0M() : collisions.begin().centFT0C();

    for (auto const& mcparticle : mcparticles) {
      float pTHat = simPtRef / (std::pow(weight, 1.0 / pTHatExponent));
      if (mcparticle.pt() > pTHatMaxFractionMCP * pTHat) {
        continue;
      }
      if (checkPrimaryPart && !mcparticle.isPhysicalPrimary()) { // usually only interested in primary particles for jets
        continue;
      }
      if (!isChargedParticle(mcparticle.pdgCode())) { // not interested in neutral particles;
        continue;
      }

      registry.fill(HIST("h_particle_pt"), mcparticle.pt(), weight);
      registry.fill(HIST("h_particle_eta"), mcparticle.eta(), weight);
      registry.fill(HIST("h_particle_phi"), mcparticle.phi(), weight);
      registry.fill(HIST("h_particle_energy"), mcparticle.energy(), weight);
      registry.fill(HIST("h2_centrality_particle_pt"), centrality, mcparticle.pt(), weight);
      registry.fill(HIST("h2_centrality_particle_eta"), centrality, mcparticle.eta(), weight);
      registry.fill(HIST("h2_centrality_particle_phi"), centrality, mcparticle.phi(), weight);
      registry.fill(HIST("h2_centrality_particle_energy"), centrality, mcparticle.energy(), weight);
      registry.fill(HIST("h3_intrate_centrality_particle_pt"), collisions.begin().hadronicRate(), centrality, mcparticle.pt(), weight);
      auto partTracks = tracks.sliceBy(tracksPerJParticles, mcparticle.globalIndex());
      for (auto const& track : partTracks) {
        registry.fill(HIST("h2_particle_pt_track_pt_deltapt"), mcparticle.pt(), mcparticle.pt() - track.pt(), weight);
        registry.fill(HIST("h2_particle_pt_track_pt_deltaptoverparticlept"), mcparticle.pt(), (mcparticle.pt() - track.pt()) / mcparticle.pt(), weight);
      }
    }
  }

  void init(o2::framework::InitContext&)
  {
    if (!(acceptSplitCollisions == NonSplitOnly || acceptSplitCollisions == SplitOkCheckAnyAssocColl || acceptSplitCollisions == SplitOkCheckFirstAssocCollOnly)) {
      LOGP(fatal, "Configurable acceptSplitCollisions has wrong input value; stopping workflow");
    }

    constexpr float minFT0Mean = std::numeric_limits<float>::epsilon();
    if (std::fabs(ft0a.mean.value) <= minFT0Mean || std::fabs(ft0c.mean.value) <= minFT0Mean ||
        std::fabs(ft0a.meanMCDetLevel.value) <= minFT0Mean || std::fabs(ft0c.meanMCDetLevel.value) <= minFT0Mean) {
      LOGP(fatal, "FT0A and FT0C means must have magnitude greater than {} to avoid near-zero denominators; stopping workflow", minFT0Mean);
    }

    eventSelectionBits = jetderiveddatautilities::initialiseEventSelectionBits(eventSelections);
    trackSelection = jetderiveddatautilities::initialiseTrackSelection(trackSelections);

    if (useCustomTrackSelection) {
      // Custom track cuts
      LOGP(info, "Using custom track selection from values:");
      LOGP(info, "\tminNCrossedRowsTPC= %f", effSystMinNCrossedRowsTPC.value);
      LOGP(info, "\tminNCrossedRowsOverFindableClustersTPC= %f", effSystMinNCrossedRowsOverFindableClustersTPC.value);
      LOGP(info, "\tmaxChi2PerClusterTPC= %f", effSystMaxChi2PerClusterTPC.value);
      LOGP(info, "\tmaxChi2PerClusterITS= %f", effSystMaxChi2PerClusterITS.value);
      // LOGP(info, "\tmaxDcaXY= %f", effSystMaxDcaXY.value);
      LOGP(info, "\tmaxDcaZ= %f", effSystMaxDcaZ.value);
      LOGP(info, "\tRequireHitsInITSLayers= %i", effSystMinNrequiredHits.value);

      LOGP(info, "\trequireITS= true");
      LOGP(info, "\trequireTPC= true");

      LOGP(info, "Customizing track selection:");
      int dcaSetup = 0;                                                                                                               // default dca setup
      customTrackSelection = getGlobalTrackSelectionRun3ITSMatch(TrackSelection::GlobalTrackRun3ITSMatching::Run3ITSibAny, dcaSetup); // takes global tracks configuration, then some of the cuts are edited in the lines below
      customTrackSelection.SetEtaRange(-999, 999);
      customTrackSelection.SetPtRange(0, 1e10f);

      if (effSystMinNCrossedRowsTPCUseAlternateCut) {
        customTrackSelection.SetMinNCrossedRowsTPC(0.);
      } else {
        customTrackSelection.SetMinNCrossedRowsTPC(effSystMinNCrossedRowsTPC.value);
      }
      customTrackSelection.SetMinNCrossedRowsOverFindableClustersTPC(effSystMinNCrossedRowsOverFindableClustersTPC.value);
      customTrackSelection.SetMaxChi2PerClusterTPC(effSystMaxChi2PerClusterTPC.value);
      customTrackSelection.SetMaxChi2PerClusterITS(effSystMaxChi2PerClusterITS.value);
      // customTrackSelection.SetMaxDcaXY(effSystMaxDcaXY.value);
      customTrackSelection.SetMaxDcaZ(effSystMaxDcaZ.value);
      customTrackSelection.SetRequireHitsInITSLayers(effSystMinNrequiredHits.value, {0, 1, 2}); // one hit in any SPD layer (#hits, {layer0, layer1,...})

      // customTrackSelection.SetRequireITSRefit(true); already set by default
      // customTrackSelection.SetRequireTPCRefit(true); already set by default
      // customTrackSelection.SetRequireGoldenChi2(requireGoldenChi2.value); already set by default

      customTrackSelection.print();
    } else {
      LOGP(info, "Using standard track selection: %s", trackSelections.value);
    }

    AxisSpec ptAxisEff = {ptLowEffBinning, "#it{p}_{T} (GeV/#it{c})"};
    AxisSpec ptAxisHighEff = {ptHighEffNBins, ptAxisEff.binEdges.back(), ptHighEffMax, "#it{p}_{T} (GeV/#it{c})"};
    AxisSpec etaAxisEff{etaEffBinning, "#eta"};
    AxisSpec phiAxisEff{phiEffBinning, "#phi"};
    AxisSpec centAxis = {centralityBinning, "centrality (%)"};
    AxisSpec scaledFT0C{hist.multFT0CThresh, "FT0C / #LT FT0C #GT"};
    AxisSpec scaledFT0M{hist.multFT0MThresh, "FT0M^{*}"};
    AxisSpec scaledFT0CMCDetLevel{hist.multFT0CThreshMCDetLevel, "FT0C / #LT FT0C #GT"};
    AxisSpec scaledFT0MMCDetLevel{hist.multFT0MThreshMCDetLevel, "FT0M^{*}"};
    AxisSpec intRateAxis = {intRateBinning, "int. rate (kHz)"};
    AxisSpec occupancyAxis = {140, -0.5, 13999.5, "occupancy"};
    AxisSpec nTracksAxis = {16001, -1., 16000, "n tracks"};
    AxisSpec dcaxyAxis = {1000, -1.0, 1.0, "dca_{xy}"};
    AxisSpec dcazAxis = {4000, -4.0, 4.0, "dca_{z}"};

    if (doprocessEfficiencyPurity || doprocessEfficiencyPurityWeighted || doprocessQcCheck) {

      registry.add("hMcCollCutsCounts", "McColl cuts count checks", {HistType::kTH1F, {{10, 0., 10.}}});
      registry.get<TH1>(HIST("hMcCollCutsCounts"))->GetXaxis()->SetBinLabel(1, "allMcColl");
      registry.get<TH1>(HIST("hMcCollCutsCounts"))->GetXaxis()->SetBinLabel(2, "vertexZ");
      registry.get<TH1>(HIST("hMcCollCutsCounts"))->GetXaxis()->SetBinLabel(3, "noRecoColl");
      registry.get<TH1>(HIST("hMcCollCutsCounts"))->GetXaxis()->SetBinLabel(4, "splitColl");
      registry.get<TH1>(HIST("hMcCollCutsCounts"))->GetXaxis()->SetBinLabel(5, "recoCollEvtSel");
      registry.get<TH1>(HIST("hMcCollCutsCounts"))->GetXaxis()->SetBinLabel(6, "centralityCut");
      registry.get<TH1>(HIST("hMcCollCutsCounts"))->GetXaxis()->SetBinLabel(7, "ptHatCut");
      if (checkOccupancy) {
        registry.get<TH1>(HIST("hMcCollCutsCounts"))->GetXaxis()->SetBinLabel(8, "occupancyCut");
      }

      registry.add("hMcPartCutsCounts", "McPart cuts count checks", {HistType::kTH1F, {{10, 0., 10.}}});
      registry.get<TH1>(HIST("hMcPartCutsCounts"))->GetXaxis()->SetBinLabel(1, "allPartsInSelMcColl");
      registry.get<TH1>(HIST("hMcPartCutsCounts"))->GetXaxis()->SetBinLabel(2, "isCharged");
      registry.get<TH1>(HIST("hMcPartCutsCounts"))->GetXaxis()->SetBinLabel(3, "isPrimary");
      registry.get<TH1>(HIST("hMcPartCutsCounts"))->GetXaxis()->SetBinLabel(4, "etaAccept"); // not actually applied here but it will give an idea of what will be done in the post processing

      registry.add("hTrackCutsCounts", "Track cuts count checks", {HistType::kTH1F, {{10, 0., 10.}}});
      registry.get<TH1>(HIST("hTrackCutsCounts"))->GetXaxis()->SetBinLabel(1, "allTracksInSelColl");
      registry.get<TH1>(HIST("hTrackCutsCounts"))->GetXaxis()->SetBinLabel(2, "trackSel");
      registry.get<TH1>(HIST("hTrackCutsCounts"))->GetXaxis()->SetBinLabel(3, "hasMcParticle");

      if (doprocessEfficiencyPurity || doprocessQcCheck) {
        registry.get<TH1>(HIST("hTrackCutsCounts"))->GetXaxis()->SetBinLabel(4, "mcPartIsPrimary");
        registry.get<TH1>(HIST("hTrackCutsCounts"))->GetXaxis()->SetBinLabel(5, "etaAcc"); // not actually applied here but it will give an idea of what will be done in the post processing
      }
      if (doprocessEfficiencyPurityWeighted) {
        registry.get<TH1>(HIST("hTrackCutsCounts"))->GetXaxis()->SetBinLabel(4, "ptHatMaxFraction");
        registry.get<TH1>(HIST("hTrackCutsCounts"))->GetXaxis()->SetBinLabel(5, "mcPartIsPrimary");
        registry.get<TH1>(HIST("hTrackCutsCounts"))->GetXaxis()->SetBinLabel(6, "etaAcc"); // not actually applied here but it will give an idea of what will be done in the post processing
      }
      if (doprocessQcCheck) {
        registry.add("h_ntrack_nonassociatedtrack", "Non-associated tracks;N_{tracks};counts", {HistType::kTH1I, {nTracksAxis}});
        registry.add("h_ntrack_associatedtrack_primary", "Associated tracks, primary;N_{tracks};counts", {HistType::kTH1I, {nTracksAxis}});
        registry.add("h_ntrack_associatedtrack_nonprimary", "Associated tracks, non-primary;N_{tracks};counts", {HistType::kTH1I, {nTracksAxis}});
        registry.add("h_ntrack_associatedtrack_split_primary", "Associated split tracks, primary;N_{tracks};counts", {HistType::kTH1I, {nTracksAxis}});
        registry.add("h_ntrack_associatedtrack_split_nonprimary", "Associated split tracks, non-primary;N_{tracks};counts", {HistType::kTH1I, {nTracksAxis}});
      }
      // ptAxisLow
      registry.add("h3_particle_pt_particle_eta_particle_phi_mcpartofinterest", "#it{p}_{T, mcpart} (GeV/#it{c}); #eta_{mcpart}; #phi_{mcpart}", {HistType::kTH3F, {ptAxisEff, etaAxisEff, phiAxisEff}});
      registry.add("h3_particle_pt_particle_eta_particle_phi_mcpart_nonprimary", "#it{p}_{T, mcpart} (GeV/#it{c}); #eta_{mcpart}; #phi_{mcpart}", {HistType::kTH3F, {ptAxisEff, etaAxisEff, phiAxisEff}});

      registry.add("h3_track_pt_track_eta_track_phi_nonassociatedtrack", "#it{p}_{T, track} (GeV/#it{c}); #eta_{track}; #phi_{track}", {HistType::kTH3F, {ptAxisEff, etaAxisEff, phiAxisEff}});
      registry.add("h3_track_pt_track_eta_track_phi_associatedtrack_primary", "#it{p}_{T, track} (GeV/#it{c}); #eta_{track}; #phi_{track}", {HistType::kTH3F, {ptAxisEff, etaAxisEff, phiAxisEff}});
      registry.add("h3_track_pt_track_eta_track_phi_associatedtrack_nonprimary", "#it{p}_{T, track} (GeV/#it{c}); #eta_{track}; #phi_{track}", {HistType::kTH3F, {ptAxisEff, etaAxisEff, phiAxisEff}});
      registry.add("h3_track_pt_track_eta_track_phi_associatedtrack_split_primary", "#it{p}_{T, track} (GeV/#it{c}); #eta_{track}; #phi_{track}", {HistType::kTH3F, {ptAxisEff, etaAxisEff, phiAxisEff}});
      registry.add("h3_track_pt_track_eta_track_phi_associatedtrack_split_nonprimary", "#it{p}_{T, track} (GeV/#it{c}); #eta_{track}; #phi_{track}", {HistType::kTH3F, {ptAxisEff, etaAxisEff, phiAxisEff}});

      registry.add("h3_particle_pt_particle_eta_particle_phi_associatedtrack_primary", "#it{p}_{T, mcpart} (GeV/#it{c}); #eta_{mcpart}; #phi_{mcpart}", {HistType::kTH3F, {ptAxisEff, etaAxisEff, phiAxisEff}});
      registry.add("h3_particle_pt_particle_eta_particle_phi_associatedtrack_nonprimary", "#it{p}_{T, mcpart} (GeV/#it{c}); #eta_{mcpart}; #phi_{mcpart}", {HistType::kTH3F, {ptAxisEff, etaAxisEff, phiAxisEff}});
      registry.add("h3_particle_pt_particle_eta_particle_phi_associatedtrack_split_primary", "#it{p}_{T, mcpart} (GeV/#it{c}); #eta_{mcpart}; #phi_{mcpart}", {HistType::kTH3F, {ptAxisEff, etaAxisEff, phiAxisEff}});
      registry.add("h3_particle_pt_particle_eta_particle_phi_associatedtrack_split_nonprimary", "#it{p}_{T, mcpart} (GeV/#it{c}); #eta_{mcpart}; #phi_{mcpart}", {HistType::kTH3F, {ptAxisEff, etaAxisEff, phiAxisEff}});

      registry.add("h2_particle_pt_track_pt_residual_associatedtrack_primary", "(#it{p}_{T, mcpart} - #it{p}_{T, track}) / #it{p}_{T, mcpart}; #it{p}_{T, mcpart} (GeV/#it{c})", {HistType::kTH2F, {ptAxisEff, {200, -1., 1.}}});

      // ptAxisHigh
      registry.add("h3_particle_pt_high_particle_eta_particle_phi_mcpartofinterest", "#it{p}_{T, mcpart} (GeV/#it{c}); #eta_{mcpart}; #phi_{mcpart}", {HistType::kTH3F, {ptAxisHighEff, etaAxisEff, phiAxisEff}});

      registry.add("h3_track_pt_high_track_eta_track_phi_nonassociatedtrack", "#it{p}_{T, track} (GeV/#it{c}); #eta_{track}; #phi_{track}", {HistType::kTH3F, {ptAxisHighEff, etaAxisEff, phiAxisEff}});
      registry.add("h3_track_pt_high_track_eta_track_phi_associatedtrack_primary", "#it{p}_{T, track} (GeV/#it{c}); #eta_{track}; #phi_{track}", {HistType::kTH3F, {ptAxisHighEff, etaAxisEff, phiAxisEff}});
      registry.add("h3_track_pt_high_track_eta_track_phi_associatedtrack_nonprimary", "#it{p}_{T, track} (GeV/#it{c}); #eta_{track}; #phi_{track}", {HistType::kTH3F, {ptAxisHighEff, etaAxisEff, phiAxisEff}});
      registry.add("h3_track_pt_high_track_eta_track_phi_associatedtrack_split_primary", "#it{p}_{T, track} (GeV/#it{c}); #eta_{track}; #phi_{track}", {HistType::kTH3F, {ptAxisHighEff, etaAxisEff, phiAxisEff}});
      registry.add("h3_track_pt_high_track_eta_track_phi_associatedtrack_split_nonprimary", "#it{p}_{T, track} (GeV/#it{c}); #eta_{track}; #phi_{track}", {HistType::kTH3F, {ptAxisHighEff, etaAxisEff, phiAxisEff}});

      registry.add("h3_particle_pt_high_particle_eta_particle_phi_associatedtrack_primary", "#it{p}_{T, mcpart} (GeV/#it{c}); #eta_{mcpart}; #phi_{mcpart}", {HistType::kTH3F, {ptAxisHighEff, etaAxisEff, phiAxisEff}});
      registry.add("h3_particle_pt_high_particle_eta_particle_phi_associatedtrack_nonprimary", "#it{p}_{T, mcpart} (GeV/#it{c}); #eta_{mcpart}; #phi_{mcpart}", {HistType::kTH3F, {ptAxisHighEff, etaAxisEff, phiAxisEff}});
      registry.add("h3_particle_pt_high_particle_eta_particle_phi_associatedtrack_split_primary", "#it{p}_{T, mcpart} (GeV/#it{c}); #eta_{mcpart}; #phi_{mcpart}", {HistType::kTH3F, {ptAxisHighEff, etaAxisEff, phiAxisEff}});
      registry.add("h3_particle_pt_high_particle_eta_particle_phi_associatedtrack_split_nonprimary", "#it{p}_{T, mcpart} (GeV/#it{c}); #eta_{mcpart}; #phi_{mcpart}", {HistType::kTH3F, {ptAxisHighEff, etaAxisEff, phiAxisEff}});

      registry.add("h2_particle_pt_high_track_pt_high_residual_associatedtrack_primary", "(#it{p}_{T, mcpart} - #it{p}_{T, track}) / #it{p}_{T, mcpart}; #it{p}_{T, mcpart} (GeV/#it{c})", {HistType::kTH2F, {ptAxisHighEff, {200, -1., 1.}}});
    }

    if (doprocessTracksFromData || doprocessTracksFromMc || doprocessTracksFromMcWeighted || doprocessTracksEAFromMcWeighted || doprocessTracksFromMcOnTheFly) {
      registry.add("h_track_pt", " track pT; #it{p}_{T,track} (GeV/#it{c})", {HistType::kTH1F, {{200, 0., 200.}}});
      registry.add("h_track_eta", " track #eta; #eta_{track}", {HistType::kTH1F, {{100, -1.0, 1.0}}});
      registry.add("h_track_phi", " track #varphi; #varphi_{track}", {HistType::kTH1F, {{160, -1.0, 7.}}});
      registry.add("h_track_energy", " track energy; Energy GeV", {HistType::kTH1F, {{100, 0.0, 100.0}}});
      registry.add("h3_track_pt_track_eta_track_phi", "track pT vs track #eta vs track #varphi; #it{p}_{T,track} (GeV/#it{c}); #eta_{track}; #varphi_{track}", {HistType::kTH3F, {{200, 0., 200.}, {100, -1.0, 1.0}, {160, -1.0, 7.}}});

      if (!doprocessTracksFromMcOnTheFly) {
        registry.add("h2_centrality_track_pt", "centrality vs track pT; centrality; #it{p}_{T,track} (GeV/#it{c})", {HistType::kTH2F, {centAxis, {200, 0., 200.}}});
        registry.add("h2_centrality_track_eta", "centrality vs track #eta; centrality; #eta_{track}", {HistType::kTH2F, {centAxis, {100, -1.0, 1.0}}});
        registry.add("h2_centrality_track_phi", "centrality vs track #varphi; centrality; #varphi_{track}", {HistType::kTH2F, {centAxis, {160, -1.0, 7.}}});
        registry.add("h2_centrality_track_energy", "centrality vs track energy; centrality; Energy GeV", {HistType::kTH2F, {centAxis, {100, 0.0, 100.0}}});
        registry.add("h2_track_pt_track_sigmapt", "#sigma(#it{p}_{T})/#it{p}_{T}; #it{p}_{T,track} (GeV/#it{c})", {HistType::kTH2F, {{100, 0., 10.}, {100000, 0.0, 10.0}}});
        registry.add("h2_track_pt_high_track_sigmapt", "#sigma(#it{p}_{T})/#it{p}_{T}; #it{p}_{T,track} (GeV/#it{c})", {HistType::kTH2F, {{90, 10., 100.}, {100000, 0.0, 10.0}}});
        registry.add("h2_track_pt_track_sigma1overpt", "#sigma(1/#it{p}_{T}); #it{p}_{T,track} (GeV/#it{c})", {HistType::kTH2F, {{100, 0., 10.}, {10000, 0.0, 1.0}}});
        registry.add("h2_track_pt_high_track_sigma1overpt", "#sigma(1/#it{p}_{T}); #it{p}_{T,track} (GeV/#it{c})", {HistType::kTH2F, {{90, 10., 100.}, {10000, 0.0, 1.0}}});
        registry.add("h3_intrate_centrality_track_pt", "interaction rate vs centrality vs track pT; int. rate; centrality; #it{p}_{T,track} (GeV/#it{c})", {HistType::kTH3F, {intRateAxis, centAxis, {200, 0., 200.}}});

        // EA analysis
        registry.add("hScaledFT0CTrackPt", "scaled FT0C vs track pT; FT0C / #LT FT0C #GT; #it{p}_{T,track} (GeV/#it{c})", {HistType::kTH2F, {scaledFT0C, {200, 0., 200.}}});
        registry.add("hScaledFT0MTrackPt", "scaled FT0M vs track pT; FT0M^{*}; #it{p}_{T,track} (GeV/#it{c})", {HistType::kTH2F, {scaledFT0M, {200, 0., 200.}}});
        registry.add("hScaledFT0CTrackPt_MCDetLevel", "MC detector-level scaled FT0C vs track pT; FT0C / #LT FT0C #GT; #it{p}_{T,track} (GeV/#it{c})", {HistType::kTH2F, {scaledFT0CMCDetLevel, {200, 0., 200.}}});
        registry.add("hScaledFT0MTrackPt_MCDetLevel", "MC detector-level scaled FT0M vs track pT; FT0M^{*}; #it{p}_{T,track} (GeV/#it{c})", {HistType::kTH2F, {scaledFT0MMCDetLevel, {200, 0., 200.}}});
      }
    }

    if (doprocessParticles || doprocessParticlesWeighted || doprocessParticlesFromMcOnTheFly) {
      registry.add("h_particle_pt", " particle pT; #it{p}_{T,part} (GeV/#it{c})", {HistType::kTH1F, {{200, 0., 200.}}});
      registry.add("h_particle_eta", " particle #eta; #eta_{part}", {HistType::kTH1F, {{100, -1.0, 1.0}}});
      registry.add("h_particle_phi", " particle #varphi; #varphi_{part}", {HistType::kTH1F, {{160, -1.0, 7.}}});
      registry.add("h_particle_energy", " particle energy; Energy GeV", {HistType::kTH1F, {{100, 0.0, 100.0}}});

      if (!doprocessParticlesFromMcOnTheFly) {
        registry.add("h2_centrality_particle_pt", "centrality vs particle pT; centrality; #it{p}_{T,part} (GeV/#it{c})", {HistType::kTH2F, {centAxis, {200, 0., 200.}}});
        registry.add("h2_centrality_particle_eta", "centrality vs particle #eta; centrality; #eta_{part}", {HistType::kTH2F, {centAxis, {100, -1.0, 1.0}}});
        registry.add("h2_centrality_particle_phi", "centrality vs particle #varphi; centrality; #varphi_{part}", {HistType::kTH2F, {centAxis, {160, -1.0, 7.}}});
        registry.add("h2_centrality_particle_energy", "centrality vs particle energy; centrality; Energy GeV", {HistType::kTH2F, {centAxis, {100, 0.0, 100.0}}});
        registry.add("h3_intrate_centrality_particle_pt", "interaction rate vs centrality vs particle pT; int. rate; centrality; #it{p}_{T,part} (GeV/#it{c})", {HistType::kTH3F, {intRateAxis, centAxis, {200, 0., 200.}}});

        registry.add("h2_particle_pt_track_pt_deltapt", "track pt vs delta pT; pT; #it{p}_{T, part} - #it{p}_{T,track} (GeV/#it{c})", {HistType::kTH2F, {{200, 0., 200.}, {200, -1., 1.}}});
        registry.add("h2_particle_pt_track_pt_deltaptoverparticlept", "track vs delta pT / MC pT ; pT; #frac{#it{p}_{T, part} - #it{p}_{T,track}}{#it{p}_{T,part}}", {HistType::kTH2F, {{200, 0., 200.}, {200, -1., 1.}}});
      }
    }

    if (doprocessCollisionsFromData || doprocessCollisionsFromMc || doprocessCollisionsFromMcWeighted) {
      registry.add("h_collisions", "event status;event status;entries", {HistType::kTH1F, {{5, 0.0, 5.0}}});
      registry.add("h2_centrality_collisions", "centrality vs collisions; centrality; collisions", {HistType::kTH2F, {centAxis, {5, 0.0, 5.0}}});
      registry.add("h2_intrate_collisions", "Interaction rate;interaction rate (kHz);collisions", {HistType::kTH2F, {intRateAxis, {5, 0.0, 5.0}}});
    }
    if (doprocessMcCollisions || doprocessMcCollisionsWeighted) {
      registry.add("h_mccollisions", "event status;event status;entries", {HistType::kTH1F, {{4, 0.0, 4.0}}});
      registry.add("h2_centrality_mccollisions", "centrality vs mccollisions; centrality; collisions", {HistType::kTH2F, {centAxis, {4, 0.0, 4.0}}});
      registry.add("h2_mccollision_pthardfromweight_pthardfromhepmcxsection", "ptHard from weight vs ptHard from HepMCXSections; ptHard_weight; ptHard_hepmcxsections", {HistType::kTH2F, {{200, 0.0, 200.0}, {200, 0.0, 200.0}}});
    }

    if (doprocessCollisionsFromMc || doprocessCollisionsFromMcWeighted) {
      registry.add("h_fakecollisions", "event status;event status;entries", {HistType::kTH1F, {{4, 0.0, 4.0}}});
    }
    if (doprocessCollisionsFromMcWeighted) {
      registry.add("h_collisions_weighted", "event status;event status;entries", {HistType::kTH1F, {{5, 0.0, 5.0}}});
      registry.add("h2_centrality_collisions_weighted", "centrality vs mccollisions; centrality; collisions", {HistType::kTH2F, {centAxis, {5, 0.0, 5.0}}});
      registry.add("h2_intrate_collisions_weighted", "Interaction rate;interaction rate (kHz);collisions", {HistType::kTH2F, {intRateAxis, {5, 0.0, 5.0}}});
    }
    if (doprocessMcCollisionsWeighted) {
      registry.add("h_mccollisions_weighted", "event status;event status;entries", {HistType::kTH1F, {{4, 0.0, 4.0}}});
      registry.add("h2_centrality_mccollisions_weighted", "centrality vs mccollisions; centrality; collisions", {HistType::kTH2F, {centAxis, {4, 0.0, 4.0}}});
      registry.add("h2_mccollision_pthardfromweight_pthardfromhepmcxsection_weighted", "ptHard from weight vs ptHard from HepMCXSections; ptHard_weight; ptHard_hepmcxsections", {HistType::kTH2F, {{200, 0.0, 200.0}, {200, 0.0, 200.0}}});
    }

    if (doprocessTrackSelectionHistograms) {
      registry.add("h_trackselplot_tpccrossedrows", "track selection variable: number of tpc crossed rows", {HistType::kTH1F, {{165, -0.5, 164.5}}});
      registry.add("h_trackselplot_tpccrossedrowsoverfindable", "track selection variable: ratio of of tpc crossed rows over number of findable clusters", {HistType::kTH1F, {{120, 0.0, 1.2}}});
      registry.add("h_trackselplot_chi2ncls_tpc", "track selection variable: Chi2 / cluster for the TPC track segment", {HistType::kTH1F, {{100, 0.0, 10.0}}});
      registry.add("h_trackselplot_chi2ncls_its", "track selection variable: Chi2 / cluster for the ITS track segment", {HistType::kTH1F, {{200, 0.0, 40.0}}});
      registry.add("h_trackselplot_dcaxy", "track selection variable: dca XY", {HistType::kTH1F, {dcaxyAxis}});
      registry.add("h_trackselplot_dcaz", "track selection variable: dca Z", {HistType::kTH1F, {dcazAxis}});

      registry.add("h2_trackselplot_pt_tpccrossedrows", "track selection variable: pt vs number of tpc crossed rows", {HistType::kTH2F, {{200, 0., 200.}, {165, -0.5, 164.5}}});
      registry.add("h2_trackselplot_pt_tpccrossedrowsoverfindable", "track selection variable: pt vs ratio of of tpc crossed rows over number of findable clusters", {HistType::kTH2F, {{200, 0., 200.}, {120, 0.0, 1.2}}});
      registry.add("h2_trackselplot_pt_chi2ncls_tpc", "track selection variable: pt vs Chi2 / cluster for the TPC track segment", {HistType::kTH2F, {{200, 0., 200.}, {100, 0.0, 10.0}}});
      registry.add("h2_trackselplot_pt_chi2ncls_its", "track selection variable: pt vs Chi2 / cluster for the ITS track segment", {HistType::kTH2F, {{200, 0., 200.}, {200, 0.0, 40.0}}});
      registry.add("h2_trackselplot_pt_dcaxy", "track selection variable: pt vs dca XY", {HistType::kTH2F, {{200, 0., 200.}, dcaxyAxis}});
      registry.add("h2_trackselplot_pt_dcaz", "track selection variable: pt vs dca Z", {HistType::kTH2F, {{200, 0., 200.}, dcazAxis}});
    }

    if (doprocessOccupancyQA) {
      registry.add("h2_occupancy_ntracksall_presel", "occupancy vs N_{tracks}; occupancy; N_{tracks}", {HistType::kTH2I, {occupancyAxis, nTracksAxis}});
      registry.add("h2_occupancy_ntracksall_postsel", "occupancy vs N_{tracks}; occupancy; N_{tracks}", {HistType::kTH2I, {occupancyAxis, nTracksAxis}});
      registry.add("h2_occupancy_ntrackssel_presel", "occupancy vs N_{tracks}; occupancy; N_{tracks}", {HistType::kTH2I, {occupancyAxis, nTracksAxis}});
      registry.add("h2_occupancy_ntrackssel_postsel", "occupancy vs N_{tracks}; occupancy; N_{tracks}", {HistType::kTH2I, {occupancyAxis, nTracksAxis}});
      registry.add("h2_occupancy_ntracksselptetacuts_presel", "occupancy vs N_{tracks}; occupancy; N_{tracks}", {HistType::kTH2I, {occupancyAxis, nTracksAxis}});
      registry.add("h2_occupancy_ntracksselptetacuts_postsel", "occupancy vs N_{tracks}; occupancy; N_{tracks}", {HistType::kTH2I, {occupancyAxis, nTracksAxis}});
    }

    if (doprocessItsTpcMatchingData) {
      registry.add("h2_track_pt_track_eta_datainclusive_ITS", "#it{p}_{T, track} (GeV/#it{c}); #eta_{track}", {HistType::kTH2F, {ptAxisEff, etaAxisEff}});
      registry.add("h2_track_pt_track_eta_datainclusive_TPC", "#it{p}_{T, track} (GeV/#it{c}); #eta_{track}", {HistType::kTH2F, {ptAxisEff, etaAxisEff}});
      registry.add("h2_track_pt_track_eta_datainclusive_ITSTPC", "#it{p}_{T, track} (GeV/#it{c}); #eta_{track}", {HistType::kTH2F, {ptAxisEff, etaAxisEff}});
      registry.add("h2_track_pt_high_track_eta_datainclusive_ITS", "#it{p}_{T, track} (GeV/#it{c}); #eta_{track}", {HistType::kTH2F, {ptAxisHighEff, etaAxisEff}});
      registry.add("h2_track_pt_high_track_eta_datainclusive_TPC", "#it{p}_{T, track} (GeV/#it{c}); #eta_{track}", {HistType::kTH2F, {ptAxisHighEff, etaAxisEff}});
      registry.add("h2_track_pt_high_track_eta_datainclusive_ITSTPC", "#it{p}_{T, track} (GeV/#it{c}); #eta_{track}", {HistType::kTH2F, {ptAxisHighEff, etaAxisEff}});

      registry.add("h_track_pt_track_dcaxy_datainclusive", "#it{p}_{T, track} (GeV/#it{c}); dca_{xy}", {HistType::kTH2F, {ptAxisEff, dcaxyAxis}});
      registry.add("h_track_pt_track_dcaz_datainclusive", "#it{p}_{T, track} (GeV/#it{c}); dca_{z}", {HistType::kTH2F, {ptAxisEff, dcazAxis}});
      registry.add("h_track_pt_high_track_dcaxy_datainclusive", "#it{p}_{T, track} (GeV/#it{c}); dca_{xy}", {HistType::kTH2F, {ptAxisHighEff, dcaxyAxis}});
      registry.add("h_track_pt_high_track_dcaz_datainclusive", "#it{p}_{T, track} (GeV/#it{c}); dca_{z}", {HistType::kTH2F, {ptAxisHighEff, dcazAxis}});
    }
    if (doprocessItsTpcMatchingMC) {
      registry.add("h2_track_pt_track_eta_mcprimary_ITS", "#it{p}_{T, track} (GeV/#it{c}); #eta_{track}", {HistType::kTH2F, {ptAxisEff, etaAxisEff}});
      registry.add("h2_track_pt_track_eta_mcprimary_TPC", "#it{p}_{T, track} (GeV/#it{c}); #eta_{track}", {HistType::kTH2F, {ptAxisEff, etaAxisEff}});
      registry.add("h2_track_pt_track_eta_mcprimary_ITSTPC", "#it{p}_{T, track} (GeV/#it{c}); #eta_{track}", {HistType::kTH2F, {ptAxisEff, etaAxisEff}});
      registry.add("h2_track_pt_high_track_eta_mcprimary_ITS", "#it{p}_{T, track} (GeV/#it{c}); #eta_{track}", {HistType::kTH2F, {ptAxisHighEff, etaAxisEff}});
      registry.add("h2_track_pt_high_track_eta_mcprimary_TPC", "#it{p}_{T, track} (GeV/#it{c}); #eta_{track}", {HistType::kTH2F, {ptAxisHighEff, etaAxisEff}});
      registry.add("h2_track_pt_high_track_eta_mcprimary_ITSTPC", "#it{p}_{T, track} (GeV/#it{c}); #eta_{track}", {HistType::kTH2F, {ptAxisHighEff, etaAxisEff}});

      registry.add("h2_track_pt_track_eta_mcsecondary_ITS", "#it{p}_{T, track} (GeV/#it{c}); #eta_{track}", {HistType::kTH2F, {ptAxisEff, etaAxisEff}});
      registry.add("h2_track_pt_track_eta_mcsecondary_TPC", "#it{p}_{T, track} (GeV/#it{c}); #eta_{track}", {HistType::kTH2F, {ptAxisEff, etaAxisEff}});
      registry.add("h2_track_pt_track_eta_mcsecondary_ITSTPC", "#it{p}_{T, track} (GeV/#it{c}); #eta_{track}", {HistType::kTH2F, {ptAxisEff, etaAxisEff}});
      registry.add("h2_track_pt_high_track_eta_mcsecondary_ITS", "#it{p}_{T, track} (GeV/#it{c}); #eta_{track}", {HistType::kTH2F, {ptAxisHighEff, etaAxisEff}});
      registry.add("h2_track_pt_high_track_eta_mcsecondary_TPC", "#it{p}_{T, track} (GeV/#it{c}); #eta_{track}", {HistType::kTH2F, {ptAxisHighEff, etaAxisEff}});
      registry.add("h2_track_pt_high_track_eta_mcsecondary_ITSTPC", "#it{p}_{T, track} (GeV/#it{c}); #eta_{track}", {HistType::kTH2F, {ptAxisHighEff, etaAxisEff}});

      registry.add("h_track_pt_track_dcaxy_mcprimary", "#it{p}_{T, track} (GeV/#it{c}); primaries dca_{xy}", {HistType::kTH2F, {ptAxisEff, dcaxyAxis}});
      registry.add("h_track_pt_track_dcaz_mcprimary", "#it{p}_{T, track} (GeV/#it{c}); primaries dca_{z}", {HistType::kTH2F, {ptAxisEff, dcazAxis}});
      registry.add("h_track_pt_track_dcaxy_mcsecondarydecay", "#it{p}_{T, track} (GeV/#it{c}); secondaries dca_{xy}", {HistType::kTH2F, {ptAxisEff, dcaxyAxis}});
      registry.add("h_track_pt_track_dcaz_mcsecondarydecay", "#it{p}_{T, track} (GeV/#it{c}); secondaries dca_{z}", {HistType::kTH2F, {ptAxisEff, dcazAxis}});
      registry.add("h_track_pt_track_dcaxy_mcsecondarymat", "#it{p}_{T, track} (GeV/#it{c}); secondaries dca_{xy}", {HistType::kTH2F, {ptAxisEff, dcaxyAxis}});
      registry.add("h_track_pt_track_dcaz_mcsecondarymat", "#it{p}_{T, track} (GeV/#it{c}); secondaries dca_{z}", {HistType::kTH2F, {ptAxisEff, dcazAxis}});

      registry.add("h_track_pt_high_track_dcaxy_mcprimary", "#it{p}_{T, track} (GeV/#it{c}); primaries dca_{xy}", {HistType::kTH2F, {ptAxisHighEff, dcaxyAxis}});
      registry.add("h_track_pt_high_track_dcaz_mcprimary", "#it{p}_{T, track} (GeV/#it{c}); primaries dca_{z}", {HistType::kTH2F, {ptAxisHighEff, dcazAxis}});
      registry.add("h_track_pt_high_track_dcaxy_mcsecondarydecay", "#it{p}_{T, track} (GeV/#it{c}); secondaries dca_{xy}", {HistType::kTH2F, {ptAxisHighEff, dcaxyAxis}});
      registry.add("h_track_pt_high_track_dcaz_mcsecondarydecay", "#it{p}_{T, track} (GeV/#it{c}); secondaries dca_{z}", {HistType::kTH2F, {ptAxisHighEff, dcazAxis}});
      registry.add("h_track_pt_high_track_dcaxy_mcsecondarymat", "#it{p}_{T, track} (GeV/#it{c}); secondaries dca_{xy}", {HistType::kTH2F, {ptAxisHighEff, dcaxyAxis}});
      registry.add("h_track_pt_high_track_dcaz_mcsecondarymat", "#it{p}_{T, track} (GeV/#it{c}); secondaries dca_{z}", {HistType::kTH2F, {ptAxisHighEff, dcazAxis}});
    }

    if (doprocessEfficiencyGapQa) {
      if ((static_cast<int>(cfgEffGapQa.doWrtIr.value) + static_cast<int>(cfgEffGapQa.doWrtPtHard.value) + static_cast<int>(cfgEffGapQa.doWrtEtaPhi.value)) > 1) {
        LOGP(fatal, "Cannot do efficiency over multiple secondary variables; make sure only one of doWrtIr ({}), doWrtPatHat ({}), and doWrtEtaPhi ({}) is set to true!", cfgEffGapQa.doWrtIr.value, cfgEffGapQa.doWrtPtHard.value, cfgEffGapQa.doWrtEtaPhi.value);
      }

      AxisSpec ptAxis = {cfgEffGapQa.ptBinning, "#it{p}_{T,gen} (GeV/#it{c})"};
      AxisSpec irAxis = {cfgEffGapQa.irBinning, "interaction rate (kHz)"};
      AxisSpec ptHardAxis = {cfgEffGapQa.ptHardBinning, "#hat{#it{p}}_{T} (GeV/#it{c})"};
      AxisSpec etaAxis = {cfgEffGapQa.etaBinning, "#eta"};
      AxisSpec phiAxis = {cfgEffGapQa.phiBinning, "#phi"};

      for (const auto& [name, title] : {
             std::pair<std::string, std::string>{"pt_mcp", "Particle #it{p}_{T} spectrum"},
             {"pt_mcp_reco", "Associated particle #it{p}_{T} spectrum"},
             {"pt_mcp_reco_sel", "Associated particle #it{p}_{T} spectrum (collision selected)"},
             {"pt_mcp_reco_rej", "Associated particle #it{p}_{T} spectrum (collision rejected)"},
             {"pt_mcp_reco_mig", "Associated particle #it{p}_{T} spectrum (wrong/no collision)"}}) {
        if (cfgEffGapQa.doWrtIr) {
          registry.add(name.c_str(), title.c_str(), HistType::kTH2F, {ptAxis, irAxis}, true);
        } else if (cfgEffGapQa.doWrtPtHard) {
          registry.add(name.c_str(), title.c_str(), HistType::kTH2F, {ptAxis, ptHardAxis}, true);
        } else if (cfgEffGapQa.doWrtEtaPhi) {
          registry.add(name.c_str(), title.c_str(), HistType::kTH3F, {ptAxis, etaAxis, phiAxis}, true);
        } else {
          registry.add(name.c_str(), title.c_str(), HistType::kTH1F, {ptAxis}, true);
        }
      }
    }
    if (doprocessVertexSplitting) {
      AxisSpec ptHatAxis = {cfgVertexSplitting.ptHardBinning, "#it{#hat{p}}_{T} (GeV/#it{c})"};
      AxisSpec countAxis = {NSplitResults, -0.5, static_cast<double>(NSplitResults) - 0.5};
      registry.add("h2_mccollision_split", "MC collisions by number of (selected) reco collisions;", {HistType::kTH2D, {ptHatAxis, countAxis}}, true);
      auto splitHist = registry.get<TH2>(HIST("h2_mccollision_split"));
      const std::array<const char*, NSplitResults> axisLabels{"all", "#geq 1 reco", "#geq 2 reco", "= 1 selected", "#geq 2 selected"};
      for (int i = 0; i < NSplitResults; i++) {
        splitHist->GetYaxis()->SetBinLabel(i + 1, axisLabels[i]);
      }
    }
  }

  Preslice<aod::JetTracksMCD> tracksPerJCollision = o2::aod::jtrack::collisionId;
  PresliceUnsorted<aod::JetTracksMCD> tracksPerJParticles = o2::aod::jmctracklb::mcParticleId;

  // filters for processTracks QA functions only:
  Filter trackCuts = (aod::jtrack::pt >= trackQAPtMin && aod::jtrack::pt < trackQAPtMax && aod::jtrack::eta > trackQAEtaMin && aod::jtrack::eta < trackQAEtaMax);
  Filter particleCuts = (aod::jmcparticle::pt >= trackQAPtMin && aod::jmcparticle::pt < trackQAPtMax && aod::jmcparticle::eta > trackQAEtaMin && aod::jmcparticle::eta < trackQAEtaMax);
  Filter eventCuts = (nabs(aod::jcollision::posZ) < vertexZCut);

  void processEfficiencyPurity(aod::JetMcCollisions::iterator const& mcCollision,
                               soa::SmallGroups<aod::JetCollisionsMCD> const& collisions, // smallgroups gives only the collisions associated to the current mccollision, thanks to the mccollisionlabel pre-integrated in jetcollisionsmcd
                               soa::Join<aod::JetTracksMCD, aod::JTrackExtras, aod::JTrackPIs> const& jetTracks,
                               soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA> const&,
                               JetParticlesWithOriginal const& jMcParticles)
  {
    // missing:
    //   * constexpr auto hasCentrality = CollisionMCRecTableCentFT0C::template contains<aod::CentFT0Cs>();
    //           if constexpr (hasCentrality) {
    // At the moment, are only counted mc particles from mc collisions that have at least one reconstructed collision that passes the chosen event selection. Thus, the reconstruction efficiency of mccollision is not counted in this tracking efficiency.

    registry.fill(HIST("hMcCollCutsCounts"), 0.5); // all mcCollisions

    if (!(std::abs(mcCollision.posZ()) < vertexZCut)) {
      return;
    }
    registry.fill(HIST("hMcCollCutsCounts"), 1.5); // mcCollision.posZ() condition

    if (collisions.size() < 1) {
      return;
    }
    registry.fill(HIST("hMcCollCutsCounts"), 2.5); // mcCollisions with at least one reconstructed collision

    if (acceptSplitCollisions == NonSplitOnly && collisions.size() > 1) {
      return;
    }
    registry.fill(HIST("hMcCollCutsCounts"), 3.5); // split mcCollisions condition

    float centrality = -1;
    bool hasSel8Coll = false;
    bool centralityCheck = false;
    bool occupancyCheck = false;
    if (acceptSplitCollisions == SplitOkCheckFirstAssocCollOnly || acceptSplitCollisions == NonSplitOnly) {                                                                                          // check only that the first reconstructed collision passes the check (for the NonSplitOnly case, there's only one associated collision)
      if (jetderiveddatautilities::selectCollision(collisions.begin(), eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection) && std::abs(collisions.begin().posZ()) < vertexZCut) { // Skipping MC events that have their first associated collision not reconstructed
        hasSel8Coll = true;
      }
      if (!checkOccupancy || ((trackOccupancyInTimeRangeMin < collisions.begin().trackOccupancyInTimeRange()) && (collisions.begin().trackOccupancyInTimeRange() < trackOccupancyInTimeRangeMax))) { // check occupancy only in GP Pb-Pb MC
        occupancyCheck = true;
      }
      centrality = checkCentFT0M ? collisions.begin().centFT0M() : collisions.begin().centFT0C();
      if (!cutCentrality || ((centralityMin < centrality) && (centrality < centralityMax))) { // mcCollision.centFT0C() isn't filled at the moment; can use it instead when it is added to O2Physics
        centralityCheck = true;
      }
    } else if (acceptSplitCollisions == SplitOkCheckAnyAssocColl) { // check that at least one of the reconstructed collisions passes the checks
      for (auto const& collision : collisions) {
        if (jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection) && std::abs(collision.posZ()) < vertexZCut) { // Skipping MC events that have not a single selected reconstructed collision ; effect unclear if mcColl is split
          hasSel8Coll = true;
        }
        if (!checkOccupancy || ((trackOccupancyInTimeRangeMin < collision.trackOccupancyInTimeRange()) && (collision.trackOccupancyInTimeRange() < trackOccupancyInTimeRangeMax))) { // check occupancy only in GP Pb-Pb MC
          occupancyCheck = true;
        }
        centrality = checkCentFT0M ? collision.centFT0M() : collision.centFT0C();
        if (!cutCentrality || ((centralityMin < centrality) && (centrality < centralityMax))) { // effect unclear if mcColl is split
          centralityCheck = true;
        }
      }
    }
    if (!hasSel8Coll) {
      return;
    }
    registry.fill(HIST("hMcCollCutsCounts"), 4.5); // at least one of the reconstructed collisions associated with this mcCollision is selected

    // float centrality = checkCentFT0M ? mcCollision.centFT0M() : mcCollision.centFT0C(); mcCollision.centFT0C() isn't filled at the moment; can be added back when it is
    // if (cutCentrality && (centrality < centralityMin || centralityMax < centrality)) {
    //   return;
    // }
    if (!centralityCheck) {
      return;
    }
    registry.fill(HIST("hMcCollCutsCounts"), 5.5); // at least one of the reconstructed collisions associated with this mcCollision is selected with regard to centrality

    float pTHat = mcCollision.ptHard() < pTHatSettingSentinelValue ? mcCollision.ptHard() : simPtRef / (std::pow(mcCollision.weight(), 1.0 / pTHatExponent));
    if (pTHat < ptHatMin || pTHat > ptHatMax) { // only allows mcCollisions with weight in between min and max
      return;
    }
    registry.fill(HIST("hMcCollCutsCounts"), 6.5); // ptHat condition

    if (checkOccupancy) {
      if (!occupancyCheck) {
        return;
      }
      registry.fill(HIST("hMcCollCutsCounts"), 7.5);
    }

    for (auto const& jMcParticle : jMcParticles) {
      registry.fill(HIST("hMcPartCutsCounts"), 0.5); // allPartsInSelMcColl

      if (!isChargedParticle(jMcParticle.pdgCode())) {
        continue;
      }
      registry.fill(HIST("hMcPartCutsCounts"), 1.5); // isCharged

      registry.fill(HIST("h3_particle_pt_particle_eta_particle_phi_mcpart_nonprimary"), jMcParticle.pt(), jMcParticle.eta(), jMcParticle.phi());

      if (checkPrimaryPart && !jMcParticle.isPhysicalPrimary()) { // global tracks should be mostly primaries
        continue;
      }
      registry.fill(HIST("hMcPartCutsCounts"), 2.5); // isPrimary

      registry.fill(HIST("h3_particle_pt_particle_eta_particle_phi_mcpartofinterest"), jMcParticle.pt(), jMcParticle.eta(), jMcParticle.phi());

      registry.fill(HIST("h3_particle_pt_high_particle_eta_particle_phi_mcpartofinterest"), jMcParticle.pt(), jMcParticle.eta(), jMcParticle.phi());

      if ((std::abs(jMcParticle.eta()) < trackEtaAcceptanceCountQA)) { // removed from actual cuts for now because all the histograms have an eta axis
        registry.fill(HIST("hMcPartCutsCounts"), 3.5);                 // etaAccept // not actually applied here but it will give an idea of what will be done in the post processing
      }
    }

    std::vector<int> seenMcParticlesVector; // is reset every mc collision

    int splitCollCounter = 0;
    for (auto const& collision : collisions) {
      splitCollCounter++;
      if (acceptSplitCollisions == SplitOkCheckFirstAssocCollOnly && splitCollCounter > 1) {
        return;
      }

      if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection) || !(std::abs(collision.posZ()) < vertexZCut)) {
        continue;
      }

      auto collTracks = jetTracks.sliceBy(tracksPerJCollision, collision.globalIndex());
      for (auto const& track : collTracks) {
        registry.fill(HIST("hTrackCutsCounts"), 0.5);

        if (!isAcceptedTrack(track) || track.pt() < pTmin || track.eta() < etaMin || track.eta() > etaMax) {
          continue;
        }
        registry.fill(HIST("hTrackCutsCounts"), 1.5);

        if (!track.has_mcParticle()) {
          registry.fill(HIST("h3_track_pt_track_eta_track_phi_nonassociatedtrack"), track.pt(), track.eta(), track.phi());
          registry.fill(HIST("h3_track_pt_high_track_eta_track_phi_nonassociatedtrack"), track.pt(), track.eta(), track.phi());
          continue;
        }
        registry.fill(HIST("hTrackCutsCounts"), 2.5);

        auto jMcParticleFromTrack = track.mcParticle_as<JetParticlesWithOriginal>();
        if (jMcParticleFromTrack.mcCollisionId() != mcCollision.globalIndex()) {
          // count tracks that are matched to particles not in this MC collision as inefficient
          // since these tracks appear in the numerator but not in the denominator
          continue;
        }
        if (!jMcParticleFromTrack.isPhysicalPrimary()) {
          registry.fill(HIST("h3_track_pt_track_eta_track_phi_associatedtrack_nonprimary"), track.pt(), track.eta(), track.phi());
          registry.fill(HIST("h3_particle_pt_particle_eta_particle_phi_associatedtrack_nonprimary"), jMcParticleFromTrack.pt(), jMcParticleFromTrack.eta(), jMcParticleFromTrack.phi());

          registry.fill(HIST("h3_track_pt_high_track_eta_track_phi_associatedtrack_nonprimary"), track.pt(), track.eta(), track.phi());
          registry.fill(HIST("h3_particle_pt_high_particle_eta_particle_phi_associatedtrack_nonprimary"), jMcParticleFromTrack.pt(), jMcParticleFromTrack.eta(), jMcParticleFromTrack.phi());

          if (std::find(seenMcParticlesVector.begin(), seenMcParticlesVector.end(), jMcParticleFromTrack.globalIndex()) != seenMcParticlesVector.end()) {
            // occasionally, one particle can match to two reconstructed tracks
            // since this particle will appear again in this loop over tracks, these histograms keep track of the extra entries from this duplication
            registry.fill(HIST("h3_track_pt_track_eta_track_phi_associatedtrack_split_nonprimary"), track.pt(), track.eta(), track.phi());
            registry.fill(HIST("h3_particle_pt_particle_eta_particle_phi_associatedtrack_split_nonprimary"), jMcParticleFromTrack.pt(), jMcParticleFromTrack.eta(), jMcParticleFromTrack.phi());

            registry.fill(HIST("h3_track_pt_high_track_eta_track_phi_associatedtrack_split_nonprimary"), track.pt(), track.eta(), track.phi());
            registry.fill(HIST("h3_particle_pt_high_particle_eta_particle_phi_associatedtrack_split_nonprimary"), jMcParticleFromTrack.pt(), jMcParticleFromTrack.eta(), jMcParticleFromTrack.phi());
          } else {
            seenMcParticlesVector.push_back(jMcParticleFromTrack.globalIndex());
          }

          continue;
        }

        registry.fill(HIST("hTrackCutsCounts"), 3.5);

        registry.fill(HIST("h3_track_pt_track_eta_track_phi_associatedtrack_primary"), track.pt(), track.eta(), track.phi());
        registry.fill(HIST("h3_particle_pt_particle_eta_particle_phi_associatedtrack_primary"), jMcParticleFromTrack.pt(), jMcParticleFromTrack.eta(), jMcParticleFromTrack.phi());
        registry.fill(HIST("h2_particle_pt_track_pt_residual_associatedtrack_primary"), jMcParticleFromTrack.pt(), (jMcParticleFromTrack.pt() - track.pt()) / jMcParticleFromTrack.pt());

        registry.fill(HIST("h3_track_pt_high_track_eta_track_phi_associatedtrack_primary"), track.pt(), track.eta(), track.phi());
        registry.fill(HIST("h3_particle_pt_high_particle_eta_particle_phi_associatedtrack_primary"), jMcParticleFromTrack.pt(), jMcParticleFromTrack.eta(), jMcParticleFromTrack.phi());
        registry.fill(HIST("h2_particle_pt_high_track_pt_high_residual_associatedtrack_primary"), jMcParticleFromTrack.pt(), (jMcParticleFromTrack.pt() - track.pt()) / jMcParticleFromTrack.pt());

        if (std::find(seenMcParticlesVector.begin(), seenMcParticlesVector.end(), jMcParticleFromTrack.globalIndex()) != seenMcParticlesVector.end()) {
          // same as above, but doesn't overlap with the previous std::find call since we looked at non-physical primaries before and now we are only looking at physical primaries
          // to get a histogram corrected for the duplication (e.g. for efficiency/resolution studies), you should subtract these histograms below from the corresponding histograms right before this if block
          registry.fill(HIST("h3_track_pt_track_eta_track_phi_associatedtrack_split_primary"), track.pt(), track.eta(), track.phi());
          registry.fill(HIST("h3_particle_pt_particle_eta_particle_phi_associatedtrack_split_primary"), jMcParticleFromTrack.pt(), jMcParticleFromTrack.eta(), jMcParticleFromTrack.phi());

          registry.fill(HIST("h3_track_pt_high_track_eta_track_phi_associatedtrack_split_primary"), track.pt(), track.eta(), track.phi());
          registry.fill(HIST("h3_particle_pt_high_particle_eta_particle_phi_associatedtrack_split_primary"), jMcParticleFromTrack.pt(), jMcParticleFromTrack.eta(), jMcParticleFromTrack.phi());
        } else {
          seenMcParticlesVector.push_back(jMcParticleFromTrack.globalIndex());
        }

        if (std::abs(jMcParticleFromTrack.eta()) < trackEtaAcceptanceCountQA) { // not actually applied here but it will give an idea of what will be done in the post processing
          registry.fill(HIST("hTrackCutsCounts"), 4.5);
        }
      }
    }
  }
  PROCESS_SWITCH(TrackEfficiency, processEfficiencyPurity, "Histograms for efficiency and purity quantities", true);

  void processEfficiencyPurityWeighted(aod::JetMcCollisions::iterator const& mcCollision,
                                       soa::SmallGroups<aod::JetCollisionsMCD> const& collisions, // smallgroups gives only the collisions associated to the current mccollision, thanks to the mccollisionlabel pre-integrated in jetcollisionsmcd
                                       soa::Join<aod::JetTracksMCD, aod::JTrackExtras, aod::JTrackPIs> const& jetTracks,
                                       soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA> const&,
                                       JetParticlesWithOriginal const& jMcParticles)
  {
    // missing:
    //   * constexpr auto hasCentrality = CollisionMCRecTableCentFT0C::template contains<aod::CentFT0Cs>();
    //           if constexpr (hasCentrality) {
    // At the moment, are only counted mc particles from mc collisions that have at least one reconstructed collision that passes the chosen event selection. Thus, the reconstruction efficiency of mccollision is not counted in this tracking efficiency.

    registry.fill(HIST("hMcCollCutsCounts"), 0.5, mcCollision.weight()); // all mcCollisions

    if (!(std::abs(mcCollision.posZ()) < vertexZCut)) {
      return;
    }
    registry.fill(HIST("hMcCollCutsCounts"), 1.5, mcCollision.weight()); // mcCollision.posZ() condition

    if (collisions.size() < 1) {
      return;
    }
    registry.fill(HIST("hMcCollCutsCounts"), 2.5, mcCollision.weight()); // mcCollisions with at least one reconstructed collision

    if (acceptSplitCollisions == NonSplitOnly && collisions.size() > 1) {
      return;
    }
    registry.fill(HIST("hMcCollCutsCounts"), 3.5, mcCollision.weight()); // split mcCollisions condition

    float centrality = -1;
    bool hasSel8Coll = false;
    bool centralityCheck = false;
    if (acceptSplitCollisions == SplitOkCheckFirstAssocCollOnly || acceptSplitCollisions == NonSplitOnly) {                                                                                          // check only that the first reconstructed collision passes the check (for the NonSplitOnly case, there's only one associated collision)
      if (jetderiveddatautilities::selectCollision(collisions.begin(), eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection) && std::abs(collisions.begin().posZ()) < vertexZCut) { // Skipping MC events that have their first associated collision not reconstructed
        hasSel8Coll = true;
      }
      centrality = checkCentFT0M ? collisions.begin().centFT0M() : collisions.begin().centFT0C();
      if (!cutCentrality || ((centralityMin < centrality) && (centrality < centralityMax))) { // mcCollision.centFT0C() isn't filled at the moment; can use it instead when it is added to O2Physics
        centralityCheck = true;
      }
    } else if (acceptSplitCollisions == SplitOkCheckAnyAssocColl) { // check that at least one of the reconstructed collisions passes the checks
      for (auto const& collision : collisions) {
        if (jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection) && std::abs(collision.posZ()) < vertexZCut) { // Skipping MC events that have not a single selected reconstructed collision ; effect unclear if mcColl is split
          hasSel8Coll = true;
        }
        centrality = checkCentFT0M ? collision.centFT0M() : collision.centFT0C();
        if (!cutCentrality || ((centralityMin < centrality) && (centrality < centralityMax))) { // mcCollision.centFT0C() isn't filled at the moment; can use it instead when it is added to O2Physics
          centralityCheck = true;
        }
      }
    }
    if (!hasSel8Coll) {
      return;
    }
    registry.fill(HIST("hMcCollCutsCounts"), 4.5, mcCollision.weight()); // at least one of the reconstructed collisions associated with this mcCollision is selected

    // float centrality = checkCentFT0M ? mcCollision.centFT0M() : mcCollision.centFT0C();  mcCollision.centFT0C() isn't filled at the moment; can be added back when it is
    // if (cutCentrality && (centrality < centralityMin || centralityMax < centrality)) {
    //   return;
    // }
    if (!centralityCheck) {
      return;
    }
    registry.fill(HIST("hMcCollCutsCounts"), 5.5, mcCollision.weight()); // centrality condition

    float mcCollEventWeight = mcCollision.weight();
    float pTHat = simPtRef / (std::pow(mcCollEventWeight, 1.0 / pTHatExponent));
    if (pTHat < ptHatMin || pTHat > ptHatMax) { // only allows mcCollisions with weight in between min and max
      return;
    }
    registry.fill(HIST("hMcCollCutsCounts"), 6.5, mcCollision.weight()); // ptHat condition

    for (auto const& jMcParticle : jMcParticles) {
      if (jMcParticle.pt() > pTHatMaxFractionMCP * pTHat) {
        continue;
      }
      registry.fill(HIST("hMcPartCutsCounts"), 0.5, mcCollision.weight()); // allPartsInSelMcColl

      if (!isChargedParticle(jMcParticle.pdgCode())) {
        continue;
      }
      registry.fill(HIST("hMcPartCutsCounts"), 1.5, mcCollision.weight()); // isCharged

      registry.fill(HIST("h3_particle_pt_particle_eta_particle_phi_mcpart_nonprimary"), jMcParticle.pt(), jMcParticle.eta(), jMcParticle.phi(), mcCollEventWeight);

      if (checkPrimaryPart && !jMcParticle.isPhysicalPrimary()) { // global tracks should be mostly primaries
        continue;
      }
      registry.fill(HIST("hMcPartCutsCounts"), 2.5, mcCollision.weight()); // isPrimary

      registry.fill(HIST("h3_particle_pt_particle_eta_particle_phi_mcpartofinterest"), jMcParticle.pt(), jMcParticle.eta(), jMcParticle.phi(), mcCollEventWeight);

      registry.fill(HIST("h3_particle_pt_high_particle_eta_particle_phi_mcpartofinterest"), jMcParticle.pt(), jMcParticle.eta(), jMcParticle.phi(), mcCollEventWeight);

      if ((std::abs(jMcParticle.eta()) < trackEtaAcceptanceCountQA)) {       // removed from actual cuts for now because all the histograms have an eta axis
        registry.fill(HIST("hMcPartCutsCounts"), 3.5, mcCollision.weight()); // etaAccept // not actually applied here but it will give an idea of what will be done in the post processing
      }
    }

    std::vector<int> seenMcParticlesVector; // is reset every mc collision

    int splitCollCounter = 0;
    for (auto const& collision : collisions) {
      splitCollCounter++;
      if (acceptSplitCollisions == SplitOkCheckFirstAssocCollOnly && splitCollCounter > 1) {
        return;
      }

      if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection) || !(std::abs(collision.posZ()) < vertexZCut)) {
        continue;
      }

      auto collTracks = jetTracks.sliceBy(tracksPerJCollision, collision.globalIndex());
      for (auto const& track : collTracks) {
        registry.fill(HIST("hTrackCutsCounts"), 0.5, mcCollision.weight());

        if (!isAcceptedTrack(track) || track.pt() < pTmin || track.eta() < etaMin || track.eta() > etaMax) {
          continue;
        }
        registry.fill(HIST("hTrackCutsCounts"), 1.5, mcCollision.weight());

        if (!track.has_mcParticle()) {
          registry.fill(HIST("h3_track_pt_track_eta_track_phi_nonassociatedtrack"), track.pt(), track.eta(), track.phi(), mcCollEventWeight); // weight attribution here not trivial; I use the one of the current mcCollision, but track belongs to no collision; what should be its weight? could be a moot point but algo has complained about invalid index for mcParticle if I put th etrueTrackCollEventWeight before this cut

          registry.fill(HIST("h3_track_pt_high_track_eta_track_phi_nonassociatedtrack"), track.pt(), track.eta(), track.phi(), mcCollEventWeight);
          continue;
        }
        registry.fill(HIST("hTrackCutsCounts"), 2.5, mcCollision.weight());

        if (track.pt() > pTHatMaxFractionMCD * pTHat) {
          continue;
        }
        registry.fill(HIST("hTrackCutsCounts"), 3.5, mcCollision.weight());

        auto mcParticle = track.mcParticle_as<JetParticlesWithOriginal>();
        auto trueTrackMcCollision = mcParticle.mcCollision_as<aod::JetMcCollisions>();
        float trueTrackCollEventWeight = useTrueTrackWeight ? trueTrackMcCollision.weight() : mcCollEventWeight;

        auto jMcParticleFromTrack = track.mcParticle_as<JetParticlesWithOriginal>();
        if (jMcParticleFromTrack.pt() > pTHatMaxFractionMCP * pTHat) {
          continue;
        }
        if (jMcParticleFromTrack.mcCollisionId() != mcCollision.globalIndex()) {
          // count tracks that are matched to particles not in this MC collision as inefficient
          // since these tracks would contribute to the numerator but not the denominator
          continue;
        }
        if (!jMcParticleFromTrack.isPhysicalPrimary()) {
          registry.fill(HIST("h3_track_pt_track_eta_track_phi_associatedtrack_nonprimary"), track.pt(), track.eta(), track.phi(), trueTrackCollEventWeight);
          registry.fill(HIST("h3_particle_pt_particle_eta_particle_phi_associatedtrack_nonprimary"), jMcParticleFromTrack.pt(), jMcParticleFromTrack.eta(), jMcParticleFromTrack.phi(), trueTrackCollEventWeight);

          registry.fill(HIST("h3_track_pt_high_track_eta_track_phi_associatedtrack_nonprimary"), track.pt(), track.eta(), track.phi(), trueTrackCollEventWeight);
          registry.fill(HIST("h3_particle_pt_high_particle_eta_particle_phi_associatedtrack_nonprimary"), jMcParticleFromTrack.pt(), jMcParticleFromTrack.eta(), jMcParticleFromTrack.phi(), trueTrackCollEventWeight);

          if (std::find(seenMcParticlesVector.begin(), seenMcParticlesVector.end(), jMcParticleFromTrack.globalIndex()) != seenMcParticlesVector.end()) {
            registry.fill(HIST("h3_track_pt_track_eta_track_phi_associatedtrack_split_nonprimary"), track.pt(), track.eta(), track.phi(), trueTrackCollEventWeight);
            registry.fill(HIST("h3_particle_pt_particle_eta_particle_phi_associatedtrack_split_nonprimary"), jMcParticleFromTrack.pt(), jMcParticleFromTrack.eta(), jMcParticleFromTrack.phi(), trueTrackCollEventWeight);

            registry.fill(HIST("h3_track_pt_high_track_eta_track_phi_associatedtrack_split_nonprimary"), track.pt(), track.eta(), track.phi(), trueTrackCollEventWeight);
            registry.fill(HIST("h3_particle_pt_high_particle_eta_particle_phi_associatedtrack_split_nonprimary"), jMcParticleFromTrack.pt(), jMcParticleFromTrack.eta(), jMcParticleFromTrack.phi(), trueTrackCollEventWeight);
          } else {
            seenMcParticlesVector.push_back(jMcParticleFromTrack.globalIndex());
          }

          continue;
        }

        registry.fill(HIST("hTrackCutsCounts"), 4.5, mcCollision.weight());

        registry.fill(HIST("h3_track_pt_track_eta_track_phi_associatedtrack_primary"), track.pt(), track.eta(), track.phi(), trueTrackCollEventWeight);
        registry.fill(HIST("h3_particle_pt_particle_eta_particle_phi_associatedtrack_primary"), jMcParticleFromTrack.pt(), jMcParticleFromTrack.eta(), jMcParticleFromTrack.phi(), trueTrackCollEventWeight);
        registry.fill(HIST("h2_particle_pt_track_pt_residual_associatedtrack_primary"), jMcParticleFromTrack.pt(), (jMcParticleFromTrack.pt() - track.pt()) / jMcParticleFromTrack.pt(), trueTrackCollEventWeight);

        registry.fill(HIST("h3_track_pt_high_track_eta_track_phi_associatedtrack_primary"), track.pt(), track.eta(), track.phi(), trueTrackCollEventWeight);
        registry.fill(HIST("h3_particle_pt_high_particle_eta_particle_phi_associatedtrack_primary"), jMcParticleFromTrack.pt(), jMcParticleFromTrack.eta(), jMcParticleFromTrack.phi(), trueTrackCollEventWeight);
        registry.fill(HIST("h2_particle_pt_high_track_pt_high_residual_associatedtrack_primary"), jMcParticleFromTrack.pt(), (jMcParticleFromTrack.pt() - track.pt()) / jMcParticleFromTrack.pt(), trueTrackCollEventWeight);

        if (std::find(seenMcParticlesVector.begin(), seenMcParticlesVector.end(), jMcParticleFromTrack.globalIndex()) != seenMcParticlesVector.end()) {
          registry.fill(HIST("h3_track_pt_track_eta_track_phi_associatedtrack_split_primary"), track.pt(), track.eta(), track.phi(), trueTrackCollEventWeight);
          registry.fill(HIST("h3_particle_pt_particle_eta_particle_phi_associatedtrack_split_primary"), jMcParticleFromTrack.pt(), jMcParticleFromTrack.eta(), jMcParticleFromTrack.phi(), trueTrackCollEventWeight);

          registry.fill(HIST("h3_track_pt_high_track_eta_track_phi_associatedtrack_split_primary"), track.pt(), track.eta(), track.phi(), trueTrackCollEventWeight);
          registry.fill(HIST("h3_particle_pt_high_particle_eta_particle_phi_associatedtrack_split_primary"), jMcParticleFromTrack.pt(), jMcParticleFromTrack.eta(), jMcParticleFromTrack.phi(), trueTrackCollEventWeight);
        } else {
          seenMcParticlesVector.push_back(jMcParticleFromTrack.globalIndex());
        }

        if (std::abs(jMcParticleFromTrack.eta()) < trackEtaAcceptanceCountQA) { // not actually applied here but it will give an idea of what will be done in the post processing
          registry.fill(HIST("hTrackCutsCounts"), 5.5, mcCollision.weight());
        }
      }
    }
  }
  PROCESS_SWITCH(TrackEfficiency, processEfficiencyPurityWeighted, "Histograms for efficiency and purity quantities for weighted simulations", false);

  template <auto hist, soa::is_iterator Particle>
  void fillTrackingHistograms(const Particle& particle, const float weight, const float ir, const float ptHard)
  {
    if (cfgEffGapQa.doWrtIr) {
      registry.fill(hist, particle.pt(), ir, weight);
    } else if (cfgEffGapQa.doWrtPtHard) {
      registry.fill(hist, particle.pt(), ptHard, weight);
    } else if (cfgEffGapQa.doWrtEtaPhi) {
      registry.fill(hist, particle.pt(), particle.eta(), particle.phi(), weight);
    } else {
      registry.fill(hist, particle.pt(), weight);
    }
  }

  template <soa::is_iterator Particle>
  bool selectParticle(const Particle& particle)
  {
    if (!particle.isPhysicalPrimary()) {
      return false;
    }
    if (!isChargedParticle(particle.pdgCode())) {
      return false;
    }
    if (particle.pt() < cfgEffGapQa.trackPtMin) {
      return false;
    }
    if (std::fabs(particle.eta()) > cfgEffGapQa.trackEtaRange) {
      return false;
    }
    return true;
  }

  template <soa::is_iterator McCollision, soa::is_table RecoCollisions>
  bool selectMcCollision(McCollision const& col, RecoCollisions const& recoCols)
  {
    if (col.ptHard() < cfgEffGapQa.ptHardMin) {
      return false;
    }
    if (recoCols.size() < 1) {
      return false;
    }
    // Filter on MC collision already applies MB gap removal and vertex Z cut, so no need to check them here
    return true;
  }

  static bool containsId(std::vector<int64_t> const& ids, int64_t id)
  {
    return std::find(ids.begin(), ids.end(), id) != ids.end();
  }

  void processEfficiencyGapQa(soa::Filtered<aod::JetMcCollisions>::iterator const& mcCollision,
                              soa::SmallGroups<aod::JetCollisionsMCD> const& collisions,
                              aod::JetParticles const& particles,
                              aod::JetTracksMCD const& tracks)
  {
    // Filter on MC collision already applies MB gap removal and vertex Z cut, so no need to check them here
    if (!selectMcCollision(mcCollision, collisions)) {
      return;
    }

    // reco collisions of this MC collision: all of them, and the subset passing event selection
    std::vector<int64_t> ownCollisionIds, selectedCollisionIds;
    for (auto const& collision : collisions) {
      ownCollisionIds.push_back(collision.globalIndex());
      // if RCT would remove all MC collisions, this would happen here and MC collision would be correctly skipped
      if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection)) {
        continue;
      }
      if (std::abs(collision.posZ()) > vertexZCut) {
        continue;
      }
      selectedCollisionIds.push_back(collision.globalIndex());
    }
    // decouple event selection: only MC collisions with at least one selected reco collision
    if (selectedCollisionIds.empty()) {
      return;
    }
    // optionally drop MC collisions with more than one selected reco collision (split vertices)
    if (cfgEffGapQa.requireSingleSelectedColl && selectedCollisionIds.size() != 1) {
      return;
    }

    const float w = mcCollision.weight();
    const float ir = mcCollision.hadronicRate();
    const float ptHard = mcCollision.ptHard();

    for (auto const& particle : particles) {
      if (!selectParticle(particle)) {
        continue;
      }
      fillTrackingHistograms<HIST("pt_mcp")>(particle, w, ir, ptHard);

      bool isReco = false, isRecoSelectedColl = false, isRecoRejectedColl = false;
      for (auto const& track : tracks.sliceBy(tracksPerJParticles, particle.globalIndex())) {
        if (!jetderiveddatautilities::selectTrack(track, trackSelection) || track.pt() < cfgEffGapQa.trackPtMin || std::abs(track.eta()) > cfgEffGapQa.trackEtaRange) {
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
        fillTrackingHistograms<HIST("pt_mcp_reco")>(particle, w, ir, ptHard);
      }
      // all exclusive outcomes: isRecoSelectedColl, isRecoRejectedColl, migrated;
      // to get particles not reconstructed at all, do pt_mcp - pt_mcp_reco
      if (isRecoSelectedColl) {
        fillTrackingHistograms<HIST("pt_mcp_reco_sel")>(particle, w, ir, ptHard);
      } else if (isRecoRejectedColl) {
        fillTrackingHistograms<HIST("pt_mcp_reco_rej")>(particle, w, ir, ptHard);
      } else if (isReco) {
        // couldn't find a track in any of the reco collisions associated to this MC collision, so it must have migrated
        fillTrackingHistograms<HIST("pt_mcp_reco_mig")>(particle, w, ir, ptHard);
      }
    }
  }
  PROCESS_SWITCH(TrackEfficiency, processEfficiencyGapQa, "Measure efficiency (TEST ONLY)", false);

  // splitting probability of MC collisions vs pT-hat
  void processVertexSplitting(aod::JetMcCollisions::iterator const& mcCollision,
                              soa::SmallGroups<aod::JetCollisionsMCD> const& collisions)
  {
    if (skipMBGapEvents && mcCollision.getSubGeneratorId() == jetderiveddatautilities::JCollisionSubGeneratorId::mbGap) {
      return;
    }
    if (cfgVertexSplitting.applyMcVertexZCut && !(std::abs(mcCollision.posZ()) < vertexZCut)) {
      return;
    }

    int nReco = 0;
    int nSelected = 0;
    for (auto const& collision : collisions) {
      nReco++;
      if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection)) {
        continue;
      }
      if (!(std::abs(collision.posZ()) < vertexZCut)) {
        continue;
      }
      nSelected++;
    }

    const std::array<bool, NSplitResults> passed{true, nReco >= 1, nReco >= 2, nSelected == 1, nSelected >= 2}; // o2-linter: disable=magic-number (collision counts)
    const float weight = cfgVertexSplitting.useEventWeight ? mcCollision.weight() : 1.f;
    for (int count = 0; count < NSplitResults; count++) {
      if (passed[count]) {
        registry.fill(HIST("h2_mccollision_split"), mcCollision.ptHard(), count, weight);
      }
    }
  }
  PROCESS_SWITCH(TrackEfficiency, processVertexSplitting, "splitting probability of MC collisions vs pT-hat", false);

  void processTracksFromData(soa::Filtered<aod::JetCollisions>::iterator const& collision,
                             soa::Filtered<soa::Join<aod::JetTracks, aod::JTrackExtras, aod::JTrackPIs>> const& jetTracks,
                             soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA> const&)
  {
    if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection)) {
      return;
    }
    float centrality = checkCentFT0M ? collision.centFT0M() : collision.centFT0C();
    if (cutCentrality && (centrality < centralityMin || centralityMax < centrality)) {
      return;
    }
    if (collision.trackOccupancyInTimeRange() < trackOccupancyInTimeRangeMin || trackOccupancyInTimeRangeMax < collision.trackOccupancyInTimeRange()) {
      return;
    }

    fillTrackHistograms<TrackSample::Data>(collision, jetTracks);
  }
  PROCESS_SWITCH(TrackEfficiency, processTracksFromData, "QA for charged tracks in data", false);

  void processTracksFromMc(soa::Filtered<soa::Join<aod::JetCollisions, aod::JMcCollisionLbs>>::iterator const& collision,
                           aod::JetMcCollisions const&,
                           soa::Filtered<soa::Join<aod::JetTracksMCD, aod::JTrackExtras, aod::JTrackPIs>> const& jetTracks,
                           soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA> const&)
  {
    if (!collision.has_mcCollision()) { // the collision is fake and has no associated mc coll; skip as .mccollision() cannot be called
      return;
    }
    if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection)) {
      return;
    }
    float centrality = checkCentFT0M ? collision.centFT0M() : collision.centFT0C();
    if (cutCentrality && (centrality < centralityMin || centralityMax < centrality)) {
      return;
    }
    if (collision.trackOccupancyInTimeRange() < trackOccupancyInTimeRangeMin || trackOccupancyInTimeRangeMax < collision.trackOccupancyInTimeRange()) {
      return;
    }

    float pTHat = collision.mcCollision().ptHard() < pTHatSettingSentinelValue ? collision.mcCollision().ptHard() : simPtRef / (std::pow(collision.mcCollision().weight(), 1.0 / pTHatExponent));
    if (pTHat < ptHatMin || pTHat > ptHatMax) { // only allows mcCollisions with weight in between min and max
      return;
    }

    fillTrackHistograms<TrackSample::MCDetLevel>(collision, jetTracks);
  }
  PROCESS_SWITCH(TrackEfficiency, processTracksFromMc, "QA for charged tracks in MC without weights", false);

  void processTracksFromMcWeighted(soa::Filtered<soa::Join<aod::JetCollisions, aod::JMcCollisionLbs>>::iterator const& collision,
                                   aod::JetMcCollisions const&,
                                   soa::Filtered<soa::Join<aod::JetTracksMCD, aod::JTrackExtras, aod::JTrackPIs>> const& jetTracks,
                                   soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA> const&)
  {
    if (!collision.has_mcCollision()) { // the collision is fake and has no associated mc coll; skip as .mccollision() cannot be called
      return;
    }
    float eventWeight = collision.mcCollision().weight();
    if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection)) {
      return;
    }

    float centrality = checkCentFT0M ? collision.centFT0M() : collision.centFT0C();
    if (cutCentrality && (centrality < centralityMin || centralityMax < centrality)) {
      return;
    }
    if (collision.trackOccupancyInTimeRange() < trackOccupancyInTimeRangeMin || trackOccupancyInTimeRangeMax < collision.trackOccupancyInTimeRange()) {
      return;
    }

    float pTHat = collision.mcCollision().ptHard() < pTHatSettingSentinelValue ? collision.mcCollision().ptHard() : simPtRef / (std::pow(eventWeight, 1.0 / pTHatExponent));
    if (pTHat < ptHatMin || pTHat > ptHatMax) { // only allows mcCollisions with weight in between min and max
      return;
    }
    fillTrackHistograms<TrackSample::MCDetLevel>(collision, jetTracks, eventWeight);
  }
  PROCESS_SWITCH(TrackEfficiency, processTracksFromMcWeighted, "QA for charged tracks in weighted MC", false);

  void processTracksEAFromMcWeighted(soa::Filtered<soa::Join<aod::JetCollisions, aod::JMcCollisionLbs, aod::JCollisionOutliers>>::iterator const& collision,
                                     aod::JetMcCollisions const&,
                                     soa::Filtered<soa::Join<aod::JetTracksMCD, aod::JTrackExtras, aod::JTrackPIs>> const& jetTracks,
                                     soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA> const&)
  {
    // Difference with "processTracksFromMcWeighted" is the Outlier removal wagon selection
    if (!collision.has_mcCollision()) {
      return;
    }
    if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection)) {
      return;
    }

    if (collision.isOutlier()) {
      return;
    }

    float eventWeight = collision.mcCollision().weight();
    fillTrackHistograms<TrackSample::MCDetLevel>(collision, jetTracks, eventWeight);
  }
  PROCESS_SWITCH(TrackEfficiency, processTracksEAFromMcWeighted, "QA for charged tracks in weighted MC", false);

  void processTracksFromMcOnTheFly(soa::Filtered<aod::JetTracks>::iterator const& track)
  {
    registry.fill(HIST("h_track_pt"), track.pt());
    registry.fill(HIST("h_track_eta"), track.eta());
    registry.fill(HIST("h_track_phi"), track.phi());
    registry.fill(HIST("h_track_energy"), track.energy());
    registry.fill(HIST("h3_track_pt_track_eta_track_phi"), track.pt(), track.eta(), track.phi());
  }
  PROCESS_SWITCH(TrackEfficiency, processTracksFromMcOnTheFly, "QA of charged tracks for mcd-level analysis of on-the-fly simulations", false);

  void processParticles(aod::JetMcCollisions::iterator const& mcCollision,
                        soa::SmallGroups<aod::JetCollisionsMCD> const& collisions,
                        soa::Filtered<aod::JetParticles> const& mcparticles,
                        soa::Filtered<aod::JetTracksMCD> const& tracks)
  {

    if (!(std::abs(mcCollision.posZ()) < vertexZCut)) {
      return;
    }
    if (collisions.size() < 1) {
      return;
    }
    if (acceptSplitCollisions == NonSplitOnly && collisions.size() > 1) {
      return;
    }

    float pTHat = mcCollision.ptHard() < pTHatSettingSentinelValue ? mcCollision.ptHard() : simPtRef / (std::pow(mcCollision.weight(), 1.0 / pTHatExponent));
    if (pTHat < ptHatMin || pTHat > ptHatMax) { // only allows mcCollisions with weight in between min and max
      return;
    }

    float centrality = -1;
    bool hasSel8Coll = false;
    bool centralityCheck = false;
    if (acceptSplitCollisions == SplitOkCheckFirstAssocCollOnly || acceptSplitCollisions == NonSplitOnly) {                                      // check only that the first reconstructed collision passes the check (for the NonSplitOnly case, there's only one associated collision)
      if (jetderiveddatautilities::selectCollision(collisions.begin(), eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection)) { // Skipping MC events that have their first associated collision not reconstructed
        hasSel8Coll = true;
      }
      centrality = checkCentFT0M ? collisions.begin().centFT0M() : collisions.begin().centFT0C();
      if (!cutCentrality || ((centralityMin < centrality) && (centrality < centralityMax))) { // mcCollision.centFT0C() isn't filled at the moment; can use it instead when it is added to O2Physics
        centralityCheck = true;
      }
    } else if (acceptSplitCollisions == SplitOkCheckAnyAssocColl) { // check that at least one of the reconstructed collisions passes the checks
      for (auto const& collision : collisions) {
        if (jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection)) { // Skipping MC events that have not a single selected reconstructed collision ; effect unclear if mcColl is split
          hasSel8Coll = true;
        }
        centrality = checkCentFT0M ? collision.centFT0M() : collision.centFT0C();
        if (!cutCentrality || ((centralityMin < centrality) && (centrality < centralityMax))) { // mcCollision.centFT0C() isn't filled at the moment; can use it instead when it is added to O2Physics
          centralityCheck = true;
        }
      }
    }
    if (!hasSel8Coll) {
      return;
    }
    // float centrality = checkCentFT0M ? mcCollision.centFT0M() : mcCollision.centFT0C();  mcCollision.centFT0C() isn't filled at the moment; can be added back when it is
    // if (cutCentrality && (centrality < centralityMin || centralityMax < centrality)) {
    //   return;
    // }
    if (!centralityCheck) {
      return;
    }

    fillParticlesHistograms(mcCollision, collisions, mcparticles, tracks);
  }
  PROCESS_SWITCH(TrackEfficiency, processParticles, "QA for charged particles", false);

  void processParticlesWeighted(aod::JetMcCollisions::iterator const& mcCollision,
                                soa::SmallGroups<aod::JetCollisionsMCD> const& collisions,
                                soa::Filtered<aod::JetParticles> const& mcparticles,
                                soa::Filtered<aod::JetTracksMCD> const& tracks)
  {
    if (skipMBGapEvents && mcCollision.getSubGeneratorId() == jetderiveddatautilities::JCollisionSubGeneratorId::mbGap) {
      return;
    }

    float eventWeight = mcCollision.weight();

    if (!(std::abs(mcCollision.posZ()) < vertexZCut)) {
      return;
    }
    if (collisions.size() < 1) {
      return;
    }
    if (acceptSplitCollisions == NonSplitOnly && collisions.size() > 1) {
      return;
    }

    float pTHat = mcCollision.ptHard() < pTHatSettingSentinelValue ? mcCollision.ptHard() : simPtRef / (std::pow(eventWeight, 1.0 / pTHatExponent));
    if (pTHat < ptHatMin || pTHat > ptHatMax) { // only allows mcCollisions with weight in between min and max
      return;
    }

    float centrality = -1;
    bool hasSel8Coll = false;
    bool centralityCheck = false;
    if (acceptSplitCollisions == SplitOkCheckFirstAssocCollOnly || acceptSplitCollisions == NonSplitOnly) {                                      // check only that the first reconstructed collision passes the check (for the NonSplitOnly case, there's only one associated collision)
      if (jetderiveddatautilities::selectCollision(collisions.begin(), eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection)) { // Skipping MC events that have their first associated collision not reconstructed
        hasSel8Coll = true;
      }
      centrality = checkCentFT0M ? collisions.begin().centFT0M() : collisions.begin().centFT0C();
      if (!cutCentrality || ((centralityMin < centrality) && (centrality < centralityMax))) { // mcCollision.centFT0C() isn't filled at the moment; can use it instead when it is added to O2Physics
        centralityCheck = true;
      }
    } else if (acceptSplitCollisions == SplitOkCheckAnyAssocColl) { // check that at least one of the reconstructed collisions passes the checks
      for (auto const& collision : collisions) {
        if (jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection)) { // Skipping MC events that have not a single selected reconstructed collision ; effect unclear if mcColl is split
          hasSel8Coll = true;
        }
        centrality = checkCentFT0M ? collision.centFT0M() : collision.centFT0C();
        if (!cutCentrality || ((centralityMin < centrality) && (centrality < centralityMax))) { // mcCollision.centFT0C() isn't filled at the moment; can use it instead when it is added to O2Physics
          centralityCheck = true;
        }
      }
    }
    if (!hasSel8Coll) {
      return;
    }

    // float centrality = checkCentFT0M ? mcCollision.centFT0M() : mcCollision.centFT0C();  mcCollision.centFT0C() isn't filled at the moment; can be added back when it is
    // if (cutCentrality && (centrality < centralityMin || centralityMax < centrality)) {
    //   return;
    // }
    if (!centralityCheck) {
      return;
    }

    fillParticlesHistograms(mcCollision, collisions, mcparticles, tracks, eventWeight);
  }
  PROCESS_SWITCH(TrackEfficiency, processParticlesWeighted, "QA for charged particles weighted", false);

  void processParticlesFromMcOnTheFly(soa::Filtered<aod::JetParticles>::iterator const& mcparticle)
  {
    if (isChargedParticle(mcparticle.pdgCode())) {
      registry.fill(HIST("h_particle_pt"), mcparticle.pt());
      registry.fill(HIST("h_particle_eta"), mcparticle.eta());
      registry.fill(HIST("h_particle_phi"), mcparticle.phi());
      registry.fill(HIST("h_particle_energy"), mcparticle.energy());
    }
  }
  PROCESS_SWITCH(TrackEfficiency, processParticlesFromMcOnTheFly, "QA of charged particles for on-the-fly simulations", false);

  void processCollisionsFromData(soa::Filtered<aod::JetCollisions>::iterator const& collision)
  {
    float centrality = checkCentFT0M ? collision.centFT0M() : collision.centFT0C();

    registry.fill(HIST("h_collisions"), 0.5);
    registry.fill(HIST("h2_centrality_collisions"), centrality, 0.5);
    registry.fill(HIST("h2_intrate_collisions"), collision.hadronicRate(), 0.5);
    if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection)) {
      return;
    }
    registry.fill(HIST("h_collisions"), 1.5);
    registry.fill(HIST("h2_centrality_collisions"), centrality, 1.5);
    registry.fill(HIST("h2_intrate_collisions"), collision.hadronicRate(), 1.5);
    if (cutCentrality && (centrality < centralityMin || centralityMax < centrality)) {
      return;
    }
    registry.fill(HIST("h_collisions"), 2.5);
    registry.fill(HIST("h2_centrality_collisions"), centrality, 2.5);
    registry.fill(HIST("h2_intrate_collisions"), collision.hadronicRate(), 2.5);
    if (collision.trackOccupancyInTimeRange() < trackOccupancyInTimeRangeMin || trackOccupancyInTimeRangeMax < collision.trackOccupancyInTimeRange()) {
      return;
    }
    registry.fill(HIST("h_collisions"), 3.5);
    registry.fill(HIST("h2_centrality_collisions"), centrality, 3.5);
    registry.fill(HIST("h2_intrate_collisions"), collision.hadronicRate(), 3.5);
  }
  PROCESS_SWITCH(TrackEfficiency, processCollisionsFromData, "QA for reconstructed collisions in data", false);

  void processCollisionsFromMc(soa::Filtered<soa::Join<aod::JetCollisions, aod::JMcCollisionLbs>>::iterator const& collision,
                               aod::JetMcCollisions const&)
  {
    float centrality = checkCentFT0M ? collision.centFT0M() : collision.centFT0C();

    if (!collision.has_mcCollision()) { // the collision is fake and has no associated mc coll; skip as .mccollision() cannot be called
      registry.fill(HIST("h_fakecollisions"), 0.5);
      return;
    }
    registry.fill(HIST("h_collisions"), 0.5);
    registry.fill(HIST("h2_centrality_collisions"), centrality, 0.5);
    registry.fill(HIST("h2_intrate_collisions"), collision.hadronicRate(), 0.5);
    if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection)) {
      return;
    }
    registry.fill(HIST("h_collisions"), 1.5);
    registry.fill(HIST("h2_centrality_collisions"), centrality, 1.5);
    registry.fill(HIST("h2_intrate_collisions"), collision.hadronicRate(), 1.5);
    if (cutCentrality && (centrality < centralityMin || centralityMax < centrality)) {
      return;
    }
    registry.fill(HIST("h_collisions"), 2.5);
    registry.fill(HIST("h2_centrality_collisions"), centrality, 2.5);
    registry.fill(HIST("h2_intrate_collisions"), collision.hadronicRate(), 2.5);
    if (collision.trackOccupancyInTimeRange() < trackOccupancyInTimeRangeMin || trackOccupancyInTimeRangeMax < collision.trackOccupancyInTimeRange()) {
      return;
    }
    registry.fill(HIST("h_collisions"), 3.5);
    registry.fill(HIST("h2_centrality_collisions"), centrality, 3.5);
    registry.fill(HIST("h2_intrate_collisions"), collision.hadronicRate(), 3.5);

    float pTHat = collision.mcCollision().ptHard() < pTHatSettingSentinelValue ? collision.mcCollision().ptHard() : simPtRef / (std::pow(collision.mcCollision().weight(), 1.0 / pTHatExponent));
    if (pTHat < ptHatMin || pTHat > ptHatMax) { // only allows mcCollisions with weight in between min and max
      return;
    }
    registry.fill(HIST("h_collisions"), 4.5);
    registry.fill(HIST("h2_centrality_collisions"), centrality, 4.5);
    registry.fill(HIST("h2_intrate_collisions"), collision.hadronicRate(), 4.5);
  }
  PROCESS_SWITCH(TrackEfficiency, processCollisionsFromMc, "QA for reconstructed collisions in MC without weights", false);

  void processCollisionsFromMcWeighted(soa::Filtered<soa::Join<aod::JetCollisions, aod::JMcCollisionLbs>>::iterator const& collision,
                                       aod::JetMcCollisions const&)
  {
    float centrality = checkCentFT0M ? collision.centFT0M() : collision.centFT0C();

    if (!collision.has_mcCollision()) { // the collision is fake and has no associated mc coll; skip as .mccollision() cannot be called
      registry.fill(HIST("h_fakecollisions"), 0.5);
      return;
    }
    float eventWeight = collision.mcCollision().weight();
    registry.fill(HIST("h_collisions"), 0.5);
    registry.fill(HIST("h_collisions_weighted"), 0.5, eventWeight);
    registry.fill(HIST("h2_intrate_collisions"), collision.hadronicRate(), 0.5);
    registry.fill(HIST("h2_intrate_collisions_weighted"), collision.hadronicRate(), 0.5, eventWeight);
    if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection)) {
      return;
    }
    registry.fill(HIST("h_collisions"), 1.5);
    registry.fill(HIST("h_collisions_weighted"), 1.5, eventWeight);
    registry.fill(HIST("h2_intrate_collisions"), collision.hadronicRate(), 1.5);
    registry.fill(HIST("h2_intrate_collisions_weighted"), collision.hadronicRate(), 1.5, eventWeight);
    if (cutCentrality && (centrality < centralityMin || centralityMax < centrality)) {
      return;
    }
    registry.fill(HIST("h_collisions"), 2.5);
    registry.fill(HIST("h_collisions_weighted"), 2.5, eventWeight);
    registry.fill(HIST("h2_intrate_collisions"), collision.hadronicRate(), 2.5);
    registry.fill(HIST("h2_intrate_collisions_weighted"), collision.hadronicRate(), 2.5, eventWeight);
    if (collision.trackOccupancyInTimeRange() < trackOccupancyInTimeRangeMin || trackOccupancyInTimeRangeMax < collision.trackOccupancyInTimeRange()) {
      return;
    }
    registry.fill(HIST("h_collisions"), 3.5);
    registry.fill(HIST("h_collisions_weighted"), 3.5, eventWeight);
    registry.fill(HIST("h2_intrate_collisions"), collision.hadronicRate(), 3.5);
    registry.fill(HIST("h2_intrate_collisions_weighted"), collision.hadronicRate(), 3.5, eventWeight);

    float pTHat = collision.mcCollision().ptHard() < pTHatSettingSentinelValue ? collision.mcCollision().ptHard() : simPtRef / (std::pow(eventWeight, 1.0 / pTHatExponent));
    if (pTHat < ptHatMin || pTHat > ptHatMax) { // only allows mcCollisions with weight in between min and max
      return;
    }
    registry.fill(HIST("h_collisions"), 4.5);
    registry.fill(HIST("h_collisions_weighted"), 4.5, eventWeight);
    registry.fill(HIST("h2_intrate_collisions"), collision.hadronicRate(), 4.5);
    registry.fill(HIST("h2_intrate_collisions_weighted"), collision.hadronicRate(), 4.5, eventWeight);
  }
  PROCESS_SWITCH(TrackEfficiency, processCollisionsFromMcWeighted, "QA for reconstructed collisions in weighted MC", false);

  void processMcCollisions(aod::JetMcCollisions::iterator const& mcCollision,
                           soa::SmallGroups<aod::JetCollisionsMCD> const& collisions)
  {
    // float centrality = checkCentFT0M ? mcCollision.centFT0M() : mcCollision.centFT0C(); mcCollision.centFT0C() isn't filled at the moment; can be added back when it is

    float eventWeight = mcCollision.weight();
    float pTHat = mcCollision.ptHard() < pTHatSettingSentinelValue ? mcCollision.ptHard() : simPtRef / (std::pow(eventWeight, 1.0 / pTHatExponent));
    registry.fill(HIST("h2_mccollision_pthardfromweight_pthardfromhepmcxsection"), simPtRef / (std::pow(eventWeight, 1.0 / pTHatExponent)), mcCollision.ptHard());

    float centrality = -1;
    bool hasSel8Coll = false;
    bool centralityCheck = false;
    if (collisions.size() > 1) {                                                                                                                   // remove and move the if block below under if (collisions.size() < 1) { when mccoll.centFt0C has been fixed
      if (acceptSplitCollisions == SplitOkCheckFirstAssocCollOnly || acceptSplitCollisions == NonSplitOnly) {                                      // check only that the first reconstructed collision passes the check (for the NonSplitOnly case, there's only one associated collision)
        if (jetderiveddatautilities::selectCollision(collisions.begin(), eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection)) { // Skipping MC events that have their first associated collision not reconstructed
          hasSel8Coll = true;
        }
        centrality = checkCentFT0M ? collisions.begin().centFT0M() : collisions.begin().centFT0C();
        if (!cutCentrality || ((centralityMin < centrality) && (centrality < centralityMax))) { // mcCollision.centFT0C() isn't filled at the moment; can use it instead when it is added to O2Physics
          centralityCheck = true;
        }
      } else if (acceptSplitCollisions == SplitOkCheckAnyAssocColl) { // check that at least one of the reconstructed collisions passes the checks
        for (auto const& collision : collisions) {
          if (jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection)) { // Skipping MC events that have not a single selected reconstructed collision ; effect unclear if mcColl is split
            hasSel8Coll = true;
          }
          centrality = checkCentFT0M ? collision.centFT0M() : collision.centFT0C();
          if (!cutCentrality || ((centralityMin < centrality) && (centrality < centralityMax))) { // mcCollision.centFT0C() isn't filled at the moment; can use it instead when it is added to O2Physics
            centralityCheck = true;
          }
        }
      }
    }

    registry.fill(HIST("h_mccollisions"), 0.5);
    registry.fill(HIST("h2_centrality_mccollisions"), centrality, 0.5);

    if (!(std::abs(mcCollision.posZ()) < vertexZCut)) {
      return;
    }
    if (collisions.size() < 1) {
      return;
    }
    if (acceptSplitCollisions == NonSplitOnly && collisions.size() > 1) {
      return;
    }

    if (pTHat < ptHatMin || pTHat > ptHatMax) { // only allows mcCollisions with weight in between min and max
      return;
    }
    registry.fill(HIST("h_mccollisions"), 1.5);
    registry.fill(HIST("h2_centrality_mccollisions"), centrality, 1.5);

    if (!hasSel8Coll) {
      return;
    }
    // if (cutCentrality && (centrality < centralityMin || centralityMax < centrality)) { mcCollision.centFT0C() isn't filled at the moment; can be added back when it is
    //   return;
    // }
    if (!centralityCheck) {
      return;
    }

    registry.fill(HIST("h_mccollisions"), 2.5);
    registry.fill(HIST("h2_centrality_mccollisions"), centrality, 2.5);
  }
  PROCESS_SWITCH(TrackEfficiency, processMcCollisions, "QA for McCollisions in MC without weights", false);

  void processMcCollisionsWeighted(aod::JetMcCollisions::iterator const& mcCollision,
                                   soa::SmallGroups<aod::JetCollisionsMCD> const& collisions)
  {
    if (skipMBGapEvents && mcCollision.getSubGeneratorId() == jetderiveddatautilities::JCollisionSubGeneratorId::mbGap) {
      return;
    }

    // float centrality = checkCentFT0M ? mcCollision.centFT0M() : mcCollision.centFT0C();  mcCollision.centFT0C() isn't filled at the moment; can be added back when it is

    float eventWeight = mcCollision.weight();
    float pTHat = mcCollision.ptHard() < pTHatSettingSentinelValue ? mcCollision.ptHard() : simPtRef / (std::pow(eventWeight, 1.0 / pTHatExponent));
    registry.fill(HIST("h2_mccollision_pthardfromweight_pthardfromhepmcxsection"), simPtRef / (std::pow(eventWeight, 1.0 / pTHatExponent)), mcCollision.ptHard());
    registry.fill(HIST("h2_mccollision_pthardfromweight_pthardfromhepmcxsection_weighted"), simPtRef / (std::pow(eventWeight, 1.0 / pTHatExponent)), mcCollision.ptHard(), eventWeight);

    float centrality = -1;
    bool hasSel8Coll = false;
    bool centralityCheck = false;
    if (collisions.size() > 1) {                                                                                                                   // remove and move the if block below under if (collisions.size() < 1) { when mccoll.centFt0C has been fixed
      if (acceptSplitCollisions == SplitOkCheckFirstAssocCollOnly || acceptSplitCollisions == NonSplitOnly) {                                      // check only that the first reconstructed collision passes the check (for the NonSplitOnly case, there's only one associated collision)
        if (jetderiveddatautilities::selectCollision(collisions.begin(), eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection)) { // Skipping MC events that have their first associated collision not reconstructed
          hasSel8Coll = true;
        }
        centrality = checkCentFT0M ? collisions.begin().centFT0M() : collisions.begin().centFT0C();
        if (!cutCentrality || ((centralityMin < centrality) && (centrality < centralityMax))) { // mcCollision.centFT0C() isn't filled at the moment; can use it instead when it is added to O2Physics
          centralityCheck = true;
        }
      } else if (acceptSplitCollisions == SplitOkCheckAnyAssocColl) { // check that at least one of the reconstructed collisions passes the checks
        for (auto const& collision : collisions) {
          if (jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection)) { // Skipping MC events that have not a single selected reconstructed collision ; effect unclear if mcColl is split
            hasSel8Coll = true;
          }
          centrality = checkCentFT0M ? collision.centFT0M() : collision.centFT0C();
          if (!cutCentrality || ((centralityMin < centrality) && (centrality < centralityMax))) { // mcCollision.centFT0C() isn't filled at the moment; can use it instead when it is added to O2Physics
            centralityCheck = true;
          }
        }
      }
    }

    registry.fill(HIST("h_mccollisions"), 0.5);
    registry.fill(HIST("h_mccollisions_weighted"), 0.5, eventWeight);
    registry.fill(HIST("h2_centrality_mccollisions"), centrality, 0.5);
    registry.fill(HIST("h2_centrality_mccollisions_weighted"), centrality, 0.5, eventWeight);

    if (!(std::abs(mcCollision.posZ()) < vertexZCut)) {
      return;
    }
    if (collisions.size() < 1) {
      return;
    }
    if (acceptSplitCollisions == NonSplitOnly && collisions.size() > 1) {
      return;
    }

    if (pTHat < ptHatMin || pTHat > ptHatMax) { // only allows mcCollisions with weight in between min and max
      return;
    }
    registry.fill(HIST("h_mccollisions"), 1.5);
    registry.fill(HIST("h_mccollisions_weighted"), 1.5, eventWeight);
    registry.fill(HIST("h2_centrality_mccollisions"), centrality, 1.5);
    registry.fill(HIST("h2_centrality_mccollisions_weighted"), centrality, 1.5, eventWeight);

    if (!hasSel8Coll) {
      return;
    }
    // if (cutCentrality && (centrality < centralityMin || centralityMax < centrality)) { mcCollision.centFT0C() isn't filled at the moment; can be added back when it is
    //   return;
    // }
    if (!centralityCheck) {
      return;
    }
    registry.fill(HIST("h_mccollisions"), 2.5);
    registry.fill(HIST("h_mccollisions_weighted"), 2.5, eventWeight);
    registry.fill(HIST("h2_centrality_mccollisions"), centrality, 2.5);
    registry.fill(HIST("h2_centrality_mccollisions_weighted"), centrality, 2.5, eventWeight);
  }
  PROCESS_SWITCH(TrackEfficiency, processMcCollisionsWeighted, "QA for McCollisions in weighted MC", false);

  void processTrackSelectionHistograms(soa::Filtered<aod::JetCollisions>::iterator const& collision, soa::Join<aod::JetTracks, aod::JTrackPIs> const& jetTracks, soa::Join<aod::Tracks, aod::TracksExtra, o2::aod::TracksDCA> const&)
  {
    if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection)) {
      return;
    }
    float centrality = checkCentFT0M ? collision.centFT0M() : collision.centFT0C();
    if (cutCentrality && (centrality < centralityMin || centralityMax < centrality)) {
      return;
    }
    if (collision.trackOccupancyInTimeRange() < trackOccupancyInTimeRangeMin || trackOccupancyInTimeRangeMax < collision.trackOccupancyInTimeRange()) {
      return;
    }

    for (auto const& jetTrack : jetTracks) {
      const auto& aodTrack = jetTrack.track_as<soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA>>();

      registry.fill(HIST("h_trackselplot_tpccrossedrows"), aodTrack.tpcNClsCrossedRows());
      registry.fill(HIST("h_trackselplot_tpccrossedrowsoverfindable"), aodTrack.tpcCrossedRowsOverFindableCls());
      registry.fill(HIST("h_trackselplot_chi2ncls_tpc"), aodTrack.tpcChi2NCl());
      registry.fill(HIST("h_trackselplot_chi2ncls_its"), aodTrack.itsChi2NCl());
      registry.fill(HIST("h_trackselplot_dcaxy"), aodTrack.dcaXY());
      registry.fill(HIST("h_trackselplot_dcaz"), aodTrack.dcaZ());

      registry.fill(HIST("h2_trackselplot_pt_tpccrossedrows"), aodTrack.pt(), aodTrack.tpcNClsCrossedRows());
      registry.fill(HIST("h2_trackselplot_pt_tpccrossedrowsoverfindable"), aodTrack.pt(), aodTrack.tpcCrossedRowsOverFindableCls());
      registry.fill(HIST("h2_trackselplot_pt_chi2ncls_tpc"), aodTrack.pt(), aodTrack.tpcChi2NCl());
      registry.fill(HIST("h2_trackselplot_pt_chi2ncls_its"), aodTrack.pt(), aodTrack.itsChi2NCl());
      registry.fill(HIST("h2_trackselplot_pt_dcaxy"), aodTrack.pt(), aodTrack.dcaXY());
      registry.fill(HIST("h2_trackselplot_pt_dcaz"), aodTrack.pt(), aodTrack.dcaZ());
    }
  }
  PROCESS_SWITCH(TrackEfficiency, processTrackSelectionHistograms, "plots distributions of variables that are cut on during track selection", false);

  void processOccupancyQA(soa::Filtered<aod::JetCollisions>::iterator const& collision, aod::JetTracks const& tracks)
  {
    float centrality = checkCentFT0M ? collision.centFT0M() : collision.centFT0C();
    if (cutCentrality && (centrality < centralityMin || centralityMax < centrality)) {
      return;
    }

    int occupancy = collision.trackOccupancyInTimeRange();
    int nTracksAll = tracks.size();
    int nTracksAllAcceptanceAndSelected = 0;
    int nTracksInAcceptanceAndSelected = 0;
    for (auto const& track : tracks) {
      if (jetderiveddatautilities::selectTrack(track, trackSelection)) {
        nTracksAllAcceptanceAndSelected += 1;
        if (track.pt() >= trackQAPtMin && track.pt() < trackQAPtMax && track.eta() > trackQAEtaMin && track.eta() < trackQAEtaMax) {
          nTracksInAcceptanceAndSelected += 1;
        }
      }
    }

    registry.fill(HIST("h2_occupancy_ntracksall_presel"), occupancy, nTracksAll);
    registry.fill(HIST("h2_occupancy_ntrackssel_presel"), occupancy, nTracksAllAcceptanceAndSelected);
    registry.fill(HIST("h2_occupancy_ntracksselptetacuts_presel"), occupancy, nTracksInAcceptanceAndSelected);
    if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection)) {
      return;
    }
    registry.fill(HIST("h2_occupancy_ntracksall_postsel"), occupancy, nTracksAll);
    registry.fill(HIST("h2_occupancy_ntrackssel_postsel"), occupancy, nTracksAllAcceptanceAndSelected);
    registry.fill(HIST("h2_occupancy_ntracksselptetacuts_postsel"), occupancy, nTracksInAcceptanceAndSelected);
  }
  PROCESS_SWITCH(TrackEfficiency, processOccupancyQA, "occupancy QA on jet derived data", false);

  void processItsTpcMatchingData(soa::Filtered<aod::JetCollisions>::iterator const& collision, soa::Join<aod::JetTracks, aod::JTrackPIs> const& jetTracks, soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection, aod::TrackSelectionExtension> const&)
  {
    if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection)) {
      return;
    }
    float centrality = checkCentFT0M ? collision.centFT0M() : collision.centFT0C();
    if (cutCentrality && (centrality < centralityMin || centralityMax < centrality)) {
      return;
    }
    if (collision.trackOccupancyInTimeRange() < trackOccupancyInTimeRangeMin || trackOccupancyInTimeRangeMax < collision.trackOccupancyInTimeRange()) {
      return;
    }
    for (auto const& jetTrack : jetTracks) {
      const auto& aodTrack = jetTrack.track_as<soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection, aod::TrackSelectionExtension>>(); // remove , aod::TrackSelectionExtension after debug

      double minPtTrack = 0.15;
      if (aodTrack.pt() < minPtTrack) {
        continue;
      }

      if (aodTrack.hasITS() && aodTrack.passedITSHits()) {
        registry.fill(HIST("h2_track_pt_track_eta_datainclusive_ITS"), aodTrack.pt(), aodTrack.eta());
        registry.fill(HIST("h2_track_pt_high_track_eta_datainclusive_ITS"), aodTrack.pt(), aodTrack.eta());
      }

      if (aodTrack.hasTPC() && aodTrack.passedTPCCrossedRowsOverNCls()) {
        registry.fill(HIST("h2_track_pt_track_eta_datainclusive_TPC"), aodTrack.pt(), aodTrack.eta());
        registry.fill(HIST("h2_track_pt_high_track_eta_datainclusive_TPC"), aodTrack.pt(), aodTrack.eta());
      }

      if (aodTrack.hasITS() && aodTrack.passedITSHits() && aodTrack.hasTPC() && aodTrack.passedTPCCrossedRowsOverNCls()) {
        registry.fill(HIST("h2_track_pt_track_eta_datainclusive_ITSTPC"), aodTrack.pt(), aodTrack.eta());
        registry.fill(HIST("h2_track_pt_high_track_eta_datainclusive_ITSTPC"), aodTrack.pt(), aodTrack.eta());
      }
    }

    // dca distribution in data for fit with MC templates
    for (auto const& jetTrack : jetTracks) {
      const auto& aodTrack = jetTrack.track_as<soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection, aod::TrackSelectionExtension>>();

      if (aodTrack.eta() < trackQAEtaMin || trackQAEtaMax < aodTrack.eta()) {
        continue;
      }
      if (!(aodTrack.hasITS() && aodTrack.passedITSHits())) { // run 2 asks for spd:kAny hit
        continue;
      }

      registry.fill(HIST("h_track_pt_track_dcaxy_datainclusive"), aodTrack.pt(), aodTrack.dcaXY());
      registry.fill(HIST("h_track_pt_track_dcaz_datainclusive"), aodTrack.pt(), aodTrack.dcaZ());
      registry.fill(HIST("h_track_pt_high_track_dcaxy_datainclusive"), aodTrack.pt(), aodTrack.dcaXY());
      registry.fill(HIST("h_track_pt_high_track_dcaz_datainclusive"), aodTrack.pt(), aodTrack.dcaZ());
    }
  }
  PROCESS_SWITCH(TrackEfficiency, processItsTpcMatchingData, "fills histograms for ITS-TPC matching analysis - data study, true primary and true secondary not distinguished", false);

  void processItsTpcMatchingMC(soa::Filtered<aod::JetCollisions>::iterator const& collision, soa::Join<aod::JetTracks, aod::JTrackPIs> const& jetTracks, soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection, aod::McTrackLabels, aod::TrackSelectionExtension> const&, aod::McParticles const&)
  {
    // could be added in future: pions+kaons vs protons distinction; easy in MC but what is the procedure for data?
    if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection)) {
      return;
    }
    float centrality = checkCentFT0M ? collision.centFT0M() : collision.centFT0C();
    if (cutCentrality && (centrality < centralityMin || centralityMax < centrality)) {
      return;
    }
    if (collision.trackOccupancyInTimeRange() < trackOccupancyInTimeRangeMin || trackOccupancyInTimeRangeMax < collision.trackOccupancyInTimeRange()) {
      return;
    }

    for (auto const& jetTrack : jetTracks) {
      const auto& aodTrack = jetTrack.track_as<soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection, aod::McTrackLabels, aod::TrackSelectionExtension>>();
      if (!aodTrack.has_mcParticle()) {
        continue;
      }
      auto aodMcParticleFromTrack = aodTrack.mcParticle_as<aod::McParticles>();

      double minPtTrack = 0.15;
      if (aodTrack.pt() < minPtTrack) {
        continue;
      }

      if (aodMcParticleFromTrack.isPhysicalPrimary()) {
        if (aodTrack.hasITS() && aodTrack.passedITSHits()) {
          registry.fill(HIST("h2_track_pt_track_eta_mcprimary_ITS"), aodTrack.pt(), aodTrack.eta());
          registry.fill(HIST("h2_track_pt_high_track_eta_mcprimary_ITS"), aodTrack.pt(), aodTrack.eta());
        }

        if (aodTrack.hasTPC() && aodTrack.passedTPCCrossedRowsOverNCls()) {
          registry.fill(HIST("h2_track_pt_track_eta_mcprimary_TPC"), aodTrack.pt(), aodTrack.eta());
          registry.fill(HIST("h2_track_pt_high_track_eta_mcprimary_TPC"), aodTrack.pt(), aodTrack.eta());
        }

        if (aodTrack.hasITS() && aodTrack.passedITSHits() && aodTrack.hasTPC() && aodTrack.passedTPCCrossedRowsOverNCls()) {
          registry.fill(HIST("h2_track_pt_track_eta_mcprimary_ITSTPC"), aodTrack.pt(), aodTrack.eta());
          registry.fill(HIST("h2_track_pt_high_track_eta_mcprimary_ITSTPC"), aodTrack.pt(), aodTrack.eta());
        }
      }

      if (!aodMcParticleFromTrack.isPhysicalPrimary()) {
        if (aodTrack.hasITS() && aodTrack.passedITSHits()) {
          registry.fill(HIST("h2_track_pt_track_eta_mcsecondary_ITS"), aodTrack.pt(), aodTrack.eta());
          registry.fill(HIST("h2_track_pt_high_track_eta_mcsecondary_ITS"), aodTrack.pt(), aodTrack.eta());
        }

        if (aodTrack.hasTPC() && aodTrack.passedTPCCrossedRowsOverNCls()) {
          registry.fill(HIST("h2_track_pt_track_eta_mcsecondary_TPC"), aodTrack.pt(), aodTrack.eta());
          registry.fill(HIST("h2_track_pt_high_track_eta_mcsecondary_TPC"), aodTrack.pt(), aodTrack.eta());
        }

        if (aodTrack.hasITS() && aodTrack.passedITSHits() && aodTrack.hasTPC() && aodTrack.passedTPCCrossedRowsOverNCls()) {
          registry.fill(HIST("h2_track_pt_track_eta_mcsecondary_ITSTPC"), aodTrack.pt(), aodTrack.eta());
          registry.fill(HIST("h2_track_pt_high_track_eta_mcsecondary_ITSTPC"), aodTrack.pt(), aodTrack.eta());
        }
      }
    }

    // dca distribution in MC for template fit to Data
    for (auto const& jetTrack : jetTracks) {
      const auto& aodTrack = jetTrack.track_as<soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection, aod::McTrackLabels, aod::TrackSelectionExtension>>();
      if (!aodTrack.has_mcParticle()) {
        continue;
      }
      auto aodMcParticleFromTrack = aodTrack.mcParticle_as<aod::McParticles>();

      if (!aodTrack.isPrimaryTrack()) { // dcaXY and dcaZ cuts
        continue;
      }
      if (aodTrack.eta() < trackQAEtaMin || trackQAEtaMax < aodTrack.eta()) {
        continue;
      }
      if (!(aodTrack.hasITS() && aodTrack.passedITSHits())) { // run 2 asks for spd:kAny hit
        continue;
      }

      if (aodMcParticleFromTrack.isPhysicalPrimary()) {
        registry.fill(HIST("h_track_pt_track_dcaxy_mcprimary"), aodTrack.pt(), aodTrack.dcaXY());
        registry.fill(HIST("h_track_pt_track_dcaz_mcprimary"), aodTrack.pt(), aodTrack.dcaZ());
        registry.fill(HIST("h_track_pt_high_track_dcaxy_mcprimary"), aodTrack.pt(), aodTrack.dcaXY());
        registry.fill(HIST("h_track_pt_high_track_dcaz_mcprimary"), aodTrack.pt(), aodTrack.dcaZ());
      }

      if (!aodMcParticleFromTrack.isPhysicalPrimary()) {      // Secondaries (weak decays and material)
        if (aodMcParticleFromTrack.getProcess() == kPDecay) { // Particles from decay
          registry.fill(HIST("h_track_pt_track_dcaxy_mcsecondarydecay"), aodTrack.pt(), aodTrack.dcaXY());
          registry.fill(HIST("h_track_pt_track_dcaz_mcsecondarydecay"), aodTrack.pt(), aodTrack.dcaZ());
          registry.fill(HIST("h_track_pt_high_track_dcaxy_mcsecondarydecay"), aodTrack.pt(), aodTrack.dcaXY());
          registry.fill(HIST("h_track_pt_high_track_dcaz_mcsecondarydecay"), aodTrack.pt(), aodTrack.dcaZ());
        } else { // Particles from the material
          registry.fill(HIST("h_track_pt_track_dcaxy_mcsecondarymat"), aodTrack.pt(), aodTrack.dcaXY());
          registry.fill(HIST("h_track_pt_track_dcaz_mcsecondarymat"), aodTrack.pt(), aodTrack.dcaZ());
          registry.fill(HIST("h_track_pt_high_track_dcaxy_mcsecondarymat"), aodTrack.pt(), aodTrack.dcaXY());
          registry.fill(HIST("h_track_pt_high_track_dcaz_mcsecondarymat"), aodTrack.pt(), aodTrack.dcaZ());
        }
      }
    }
  }
  PROCESS_SWITCH(TrackEfficiency, processItsTpcMatchingMC, "fills histograms for ITS-TPC matching analysis - MC study, true primary and true secondary separated", false);

  void processQcCheck(aod::JetMcCollisions::iterator const& mcCollision,
                      soa::SmallGroups<aod::JetCollisionsMCD> const& collisions, // smallgroups gives only the collisions associated to the current mccollision, thanks to the mccollisionlabel pre-integrated in jetcollisionsmcd
                      soa::Filtered<soa::Join<aod::JetTracksMCD, aod::JTrackExtras, aod::JTrackPIs>> const& jetTracks,
                      soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA> const&,
                      JetParticlesWithOriginal const& jMcParticles)
  {
    registry.fill(HIST("hMcCollCutsCounts"), 0.5); // all mcCollisions

    if (!(std::abs(mcCollision.posZ()) < vertexZCut)) {
      return;
    }
    registry.fill(HIST("hMcCollCutsCounts"), 1.5); // mcCollision.posZ() condition

    if (collisions.size() < 1) {
      return;
    }
    registry.fill(HIST("hMcCollCutsCounts"), 2.5); // mcCollisions with at least one reconstructed collision

    if (acceptSplitCollisions == NonSplitOnly && collisions.size() > 1) {
      return;
    }
    registry.fill(HIST("hMcCollCutsCounts"), 3.5); // split mcCollisions condition

    float centrality = -1;
    bool hasSel8Coll = false;
    bool centralityCheck = false;
    bool occupancyCheck = false;
    if (acceptSplitCollisions == SplitOkCheckFirstAssocCollOnly || acceptSplitCollisions == NonSplitOnly) {                                      // check only that the first reconstructed collision passes the check (for the NonSplitOnly case, there's only one associated collision)
      if (jetderiveddatautilities::selectCollision(collisions.begin(), eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection)) { // Skipping MC events that have their first associated collision not reconstructed
        hasSel8Coll = true;
      }
      if (!checkOccupancy || ((trackOccupancyInTimeRangeMin < collisions.begin().trackOccupancyInTimeRange()) && (collisions.begin().trackOccupancyInTimeRange() < trackOccupancyInTimeRangeMax))) { // check occupancy only in GP Pb-Pb MC
        occupancyCheck = true;
      }
      centrality = checkCentFT0M ? collisions.begin().centFT0M() : collisions.begin().centFT0C();
      if (!cutCentrality || ((centralityMin < centrality) && (centrality < centralityMax))) { // mcCollision.centFT0C() isn't filled at the moment; can use it instead when it is added to O2Physics
        centralityCheck = true;
      }
    } else if (acceptSplitCollisions == SplitOkCheckAnyAssocColl) { // check that at least one of the reconstructed collisions passes the checks
      for (auto const& collision : collisions) {
        if (jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection)) { // Skipping MC events that have not a single selected reconstructed collision ; effect unclear if mcColl is split
          hasSel8Coll = true;
        }
        if (!checkOccupancy || ((trackOccupancyInTimeRangeMin < collision.trackOccupancyInTimeRange()) && (collision.trackOccupancyInTimeRange() < trackOccupancyInTimeRangeMax))) { // check occupancy only in GP Pb-Pb MC
          occupancyCheck = true;
        }
        centrality = checkCentFT0M ? collision.centFT0M() : collision.centFT0C();
        if (!cutCentrality || ((centralityMin < centrality) && (centrality < centralityMax))) { // effect unclear if mcColl is split
          centralityCheck = true;
        }
      }
    }
    if (!hasSel8Coll) {
      return;
    }
    registry.fill(HIST("hMcCollCutsCounts"), 4.5); // at least one of the reconstructed collisions associated with this mcCollision is selected

    // float centrality = checkCentFT0M ? mcCollision.centFT0M() : mcCollision.centFT0C(); mcCollision.centFT0C() isn't filled at the moment; can be added back when it is
    // if (cutCentrality && (centrality < centralityMin || centralityMax < centrality)) {
    //   return;
    // }
    if (!centralityCheck) {
      return;
    }
    registry.fill(HIST("hMcCollCutsCounts"), 5.5); // at least one of the reconstructed collisions associated with this mcCollision is selected with regard to centrality

    float pTHat = mcCollision.ptHard() < pTHatSettingSentinelValue ? mcCollision.ptHard() : simPtRef / (std::pow(mcCollision.weight(), 1.0 / pTHatExponent));
    if (pTHat < ptHatMin || pTHat > ptHatMax) { // only allows mcCollisions with weight in between min and max
      return;
    }
    registry.fill(HIST("hMcCollCutsCounts"), 6.5); // ptHat condition

    if (checkOccupancy) {
      if (!occupancyCheck) {
        return;
      }
      registry.fill(HIST("hMcCollCutsCounts"), 7.5);
    }

    for (auto const& jMcParticle : jMcParticles) {
      registry.fill(HIST("hMcPartCutsCounts"), 0.5); // allPartsInSelMcColl

      if (!isChargedParticle(jMcParticle.pdgCode())) {
        continue;
      }
      registry.fill(HIST("hMcPartCutsCounts"), 1.5); // isCharged

      registry.fill(HIST("h3_particle_pt_particle_eta_particle_phi_mcpart_nonprimary"), jMcParticle.pt(), jMcParticle.eta(), jMcParticle.phi());

      if (checkPrimaryPart && !jMcParticle.isPhysicalPrimary()) { // global tracks should be mostly primaries
        continue;
      }
      registry.fill(HIST("hMcPartCutsCounts"), 2.5); // isPrimary

      registry.fill(HIST("h3_particle_pt_particle_eta_particle_phi_mcpartofinterest"), jMcParticle.pt(), jMcParticle.eta(), jMcParticle.phi());

      registry.fill(HIST("h3_particle_pt_high_particle_eta_particle_phi_mcpartofinterest"), jMcParticle.pt(), jMcParticle.eta(), jMcParticle.phi());

      if ((std::abs(jMcParticle.eta()) < trackEtaAcceptanceCountQA)) { // removed from actual cuts for now because all the histograms have an eta axis
        registry.fill(HIST("hMcPartCutsCounts"), 3.5);                 // etaAccept // not actually applied here but it will give an idea of what will be done in the post processing
      }
    }

    std::vector<int> seenMcParticlesVector; // is reset every mc collision

    int splitCollCounter = 0;
    for (auto const& collision : collisions) {
      splitCollCounter++;
      if (acceptSplitCollisions == SplitOkCheckFirstAssocCollOnly && splitCollCounter > 1) {
        return;
      }

      if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, applyRCTSelections, rctSelection) || !(std::abs(collision.posZ()) < vertexZCut)) {
        continue;
      }

      auto collTracks = jetTracks.sliceBy(tracksPerJCollision, collision.globalIndex());
      int nTrackNonassociatedTrack = 0;
      int nTrackAssociatedTrackNonprimary = 0;
      int nTrackAssociatedTrackPrimary = 0;
      int nTrackAssociatedTrackSplitNonprimary = 0;
      int nTrackAssociatedTrackSplitPrimary = 0;
      for (auto const& track : collTracks) {
        registry.fill(HIST("hTrackCutsCounts"), 0.5);

        if (!isAcceptedTrack(track)) {
          continue;
        }
        registry.fill(HIST("hTrackCutsCounts"), 1.5);

        if (!track.has_mcParticle()) {
          nTrackNonassociatedTrack += 1;

          registry.fill(HIST("h3_track_pt_track_eta_track_phi_nonassociatedtrack"), track.pt(), track.eta(), track.phi());

          registry.fill(HIST("h3_track_pt_high_track_eta_track_phi_nonassociatedtrack"), track.pt(), track.eta(), track.phi());
          continue;
        }
        registry.fill(HIST("hTrackCutsCounts"), 2.5);

        auto jMcParticleFromTrack = track.mcParticle_as<JetParticlesWithOriginal>();
        if (!jMcParticleFromTrack.isPhysicalPrimary()) {
          nTrackAssociatedTrackNonprimary += 1;

          registry.fill(HIST("h3_track_pt_track_eta_track_phi_associatedtrack_nonprimary"), track.pt(), track.eta(), track.phi());
          registry.fill(HIST("h3_particle_pt_particle_eta_particle_phi_associatedtrack_nonprimary"), jMcParticleFromTrack.pt(), jMcParticleFromTrack.eta(), jMcParticleFromTrack.phi());

          registry.fill(HIST("h3_track_pt_high_track_eta_track_phi_associatedtrack_nonprimary"), track.pt(), track.eta(), track.phi());
          registry.fill(HIST("h3_particle_pt_high_particle_eta_particle_phi_associatedtrack_nonprimary"), jMcParticleFromTrack.pt(), jMcParticleFromTrack.eta(), jMcParticleFromTrack.phi());

          if (std::find(seenMcParticlesVector.begin(), seenMcParticlesVector.end(), jMcParticleFromTrack.globalIndex()) != seenMcParticlesVector.end()) {
            nTrackAssociatedTrackSplitNonprimary += 1;

            registry.fill(HIST("h3_track_pt_track_eta_track_phi_associatedtrack_split_nonprimary"), track.pt(), track.eta(), track.phi());
            registry.fill(HIST("h3_particle_pt_particle_eta_particle_phi_associatedtrack_split_nonprimary"), jMcParticleFromTrack.pt(), jMcParticleFromTrack.eta(), jMcParticleFromTrack.phi());

            registry.fill(HIST("h3_track_pt_high_track_eta_track_phi_associatedtrack_split_nonprimary"), track.pt(), track.eta(), track.phi());
            registry.fill(HIST("h3_particle_pt_high_particle_eta_particle_phi_associatedtrack_split_nonprimary"), jMcParticleFromTrack.pt(), jMcParticleFromTrack.eta(), jMcParticleFromTrack.phi());
          } else {
            seenMcParticlesVector.push_back(jMcParticleFromTrack.globalIndex());
          }

          continue;
        }

        registry.fill(HIST("hTrackCutsCounts"), 3.5);

        nTrackAssociatedTrackPrimary += 1;
        registry.fill(HIST("h3_track_pt_track_eta_track_phi_associatedtrack_primary"), track.pt(), track.eta(), track.phi());
        registry.fill(HIST("h3_particle_pt_particle_eta_particle_phi_associatedtrack_primary"), jMcParticleFromTrack.pt(), jMcParticleFromTrack.eta(), jMcParticleFromTrack.phi());
        registry.fill(HIST("h2_particle_pt_track_pt_residual_associatedtrack_primary"), jMcParticleFromTrack.pt(), (jMcParticleFromTrack.pt() - track.pt()) / jMcParticleFromTrack.pt());

        registry.fill(HIST("h3_track_pt_high_track_eta_track_phi_associatedtrack_primary"), track.pt(), track.eta(), track.phi());
        registry.fill(HIST("h3_particle_pt_high_particle_eta_particle_phi_associatedtrack_primary"), jMcParticleFromTrack.pt(), jMcParticleFromTrack.eta(), jMcParticleFromTrack.phi());
        registry.fill(HIST("h2_particle_pt_high_track_pt_high_residual_associatedtrack_primary"), jMcParticleFromTrack.pt(), (jMcParticleFromTrack.pt() - track.pt()) / jMcParticleFromTrack.pt());

        if (std::find(seenMcParticlesVector.begin(), seenMcParticlesVector.end(), jMcParticleFromTrack.globalIndex()) != seenMcParticlesVector.end()) {
          nTrackAssociatedTrackSplitPrimary += 1;
          registry.fill(HIST("h3_track_pt_track_eta_track_phi_associatedtrack_split_primary"), track.pt(), track.eta(), track.phi());
          registry.fill(HIST("h3_particle_pt_particle_eta_particle_phi_associatedtrack_split_primary"), jMcParticleFromTrack.pt(), jMcParticleFromTrack.eta(), jMcParticleFromTrack.phi());

          registry.fill(HIST("h3_track_pt_high_track_eta_track_phi_associatedtrack_split_primary"), track.pt(), track.eta(), track.phi());
          registry.fill(HIST("h3_particle_pt_high_particle_eta_particle_phi_associatedtrack_split_primary"), jMcParticleFromTrack.pt(), jMcParticleFromTrack.eta(), jMcParticleFromTrack.phi());
        } else {
          seenMcParticlesVector.push_back(jMcParticleFromTrack.globalIndex());
        }

        if (std::abs(jMcParticleFromTrack.eta()) < trackEtaAcceptanceCountQA) { // not actually applied here but it will give an idea of what will be done in the post processing
          registry.fill(HIST("hTrackCutsCounts"), 4.5);
        }
      }
      registry.fill(HIST("h_ntrack_nonassociatedtrack"), nTrackNonassociatedTrack);
      registry.fill(HIST("h_ntrack_associatedtrack_nonprimary"), nTrackAssociatedTrackNonprimary);
      registry.fill(HIST("h_ntrack_associatedtrack_split_nonprimary"), nTrackAssociatedTrackSplitNonprimary);
      registry.fill(HIST("h_ntrack_associatedtrack_primary"), nTrackAssociatedTrackPrimary);
      registry.fill(HIST("h_ntrack_associatedtrack_split_primary"), nTrackAssociatedTrackSplitPrimary);
    }
  }
  PROCESS_SWITCH(TrackEfficiency, processQcCheck, "Histograms for QC checks", false);

  // FT0 event activity helpers
  struct FT0Metrics {
    float multFT0A = 0.f;
    float multFT0C = 0.f;
    float multFT0M = 0.f;
    float scaledFT0A = 0.f;
    float scaledFT0C = 0.f;
    float scaledFT0M = 0.f;
  };

  float getScaledFT0(const float& multFT0, const float& meanFT0)
  {
    return multFT0 / meanFT0;
  }

  float getScaledFT0M(const float& scaledMultFT0A, const float& scaledMultFT0C)
  {
    return 0.5 * (scaledMultFT0A + scaledMultFT0C);
  }

  FT0Metrics makeFT0Metrics(float multFT0A, float multFT0C, float meanFT0A, float meanFT0C)
  {
    FT0Metrics values;
    values.multFT0A = multFT0A;
    values.multFT0C = multFT0C;
    values.multFT0M = multFT0A + multFT0C;
    values.scaledFT0A = getScaledFT0(values.multFT0A, meanFT0A);
    values.scaledFT0C = getScaledFT0(values.multFT0C, meanFT0C);
    values.scaledFT0M = getScaledFT0M(values.scaledFT0A, values.scaledFT0C);
    return values;
  }

  template <typename Collision>
  FT0Metrics getFT0Metrics(const Collision& collision, float meanFT0A, float meanFT0C)
  {
    return makeFT0Metrics(collision.multFT0A(), collision.multFT0C(), meanFT0A, meanFT0C);
  }
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<TrackEfficiency>(cfgc)};
}
