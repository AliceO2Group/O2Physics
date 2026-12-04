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

/// \file taskPtFlucCharmHadrons.cxx
/// \brief Analysis task for charm hadron pt fluctuation
///
/// \author Prottay Das, prottay.das@cern.ch
/// \author Wu Chuntai, UNIPD, CCNU, and INFN Padova
/// \author Andrea Rossi, INFN Padova

#include "PWGHF/Core/CentralityEstimation.h"
#include "PWGHF/Core/HfHelper.h"
#include "PWGHF/DataModel/AliasTables.h"
#include "PWGHF/DataModel/CandidateReconstructionTables.h"
#include "PWGHF/DataModel/CandidateSelectionTables.h"
#include "PWGHF/Utils/utilsEvSelHf.h"

#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/Expressions.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <TH1.h>
#include <TH2.h>
#include <TParticlePDG.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::aod;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::hf_centrality;
using namespace o2::hf_evsel;

enum DecayChannel { DplusToPiKPi = 0,
                    D0ToPiK,
                    D0ToKPi };

enum CandD0Type { PureD0 = 0,
                  PureD0bar,
                  ReflectedD0,
                  ReflectedD0bar
};

namespace o2::aod
{
namespace cand_info
{
DECLARE_SOA_COLUMN(Pt, pt, float);                   //! D candidate pT (GeV/c)
DECLARE_SOA_COLUMN(Mass, mass, float);               //! D invariant mass (GeV/c^2)
DECLARE_SOA_COLUMN(Eta, eta, float);                 //! D candidate eta
DECLARE_SOA_COLUMN(BdtScoreBkg, bdtScoreBkg, float); //! BDT background score = ML prob @ classMl[0]
DECLARE_SOA_COLUMN(BdtScoreNp, bdtScoreNp, float);   //! BDT non-prompt score = ML prob @ classMl[1]
} // namespace cand_info

DECLARE_SOA_TABLE(HfCandInfo, "AOD", "HFCANDINFO",
                  cand_info::Pt,
                  cand_info::Mass,
                  cand_info::Eta,
                  cand_info::BdtScoreBkg,
                  cand_info::BdtScoreNp);
} // namespace o2::aod

struct HfTaskPtFlucCharmHadrons {
  Produces<o2::aod::HfCandInfo> rowCandInfo;

  Configurable<int> centEstimator{"centEstimator", 2, "Centrality estimation (FT0A: 1, FT0C: 2, FT0M: 3, FV0A: 4)"};
  Configurable<int> selectionFlag{"selectionFlag", 1, "Selection Flag for hadron (e.g. 1 for skimming, 3 for topo. and kine., 7 for PID)"};
  Configurable<float> centralityMin{"centralityMin", 0.f, "Minimum centrality accepted (additional local cut)"};
  Configurable<float> centralityMax{"centralityMax", 100.f, "Maximum centrality accepted (additional local cut)"};
  Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "url of the ccdb repository"};
  Configurable<std::vector<int>> classMl{"classMl", {0, 2}, "Indices of BDT scores to be stored. Two indexes max."};
  Configurable<bool> saveCharmBulkCorrelations{"saveCharmBulkCorrelations", false, "Flag to save charm-bulk correlations in THnSparse"};

  // Run 3 globalTrack (isGlobalTrackWoDCA) with pT-dependent DCAxy and flat DCAz
  Configurable<bool> usePtDepDcaXY{"usePtDepDcaXY", true, "Use pT-dependent DCAxy cut"};
  Configurable<float> dcaXYParamA{"dcaXYParamA", 0.0105f, "pT-dependent DCAxy cut parameter A (cm); maxDcaXY = A + B / pT^C (globalTrack default)"};
  Configurable<float> dcaXYParamB{"dcaXYParamB", 0.035f, "pT-dependent DCAxy cut parameter B (cm)"};
  Configurable<float> dcaXYParamC{"dcaXYParamC", 1.1f, "pT-dependent DCAxy cut exponent C"};
  Configurable<float> maxDcaZ{"maxDcaZ", 2.0f, "Maximum |DCAz| (cm)"};

  Configurable<bool> applyTrackEffCorrection{"applyTrackEffCorrection", false, "Enable the weight map w(pT,eta) for the <pT> computation"};
  Configurable<std::string> ccdbPathEffBase{"ccdbPathEffBase", "Users/c/chuntai/TrackEff/", "CCDB path to the TH2F track-weight map"};
  Configurable<std::string> trackEffName{"trackEffName", "LHC25a5", "Anchored MC appended to the CCDB weight path"};
  Configurable<int64_t> ccdbNoLaterThanEff{"ccdbNoLaterThanEff", std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count(), "latest acceptable creation timestamp for the weight object"};

  // Candidate info tree
  Configurable<bool> fillCandInfoTree{"fillCandInfoTree", false, "Fill the per-candidate info table (pT, mass, eta, BDT bkg, BDT non-prompt)"};

  // Mean-pT (charged hadrons) definition: subevents with eta gap
  Configurable<float> etaTrkAMin{"etaTrkAMin", -0.8f, "A: negative track eta min"};
  Configurable<float> etaTrkAMax{"etaTrkAMax", -0.2f, "A: negative track eta max"};
  Configurable<float> etaTrkBMin{"etaTrkBMin", 0.2f, "B: positive track eta min"};
  Configurable<float> etaTrkBMax{"etaTrkBMax", 0.8f, "B: positive track eta max"};
  Configurable<float> etaTrkMax{"etaTrkMax", 0.8f, "Track eta max"};
  Configurable<float> etaCandMax{"etaCandMax", 0.8f, "Candidate eta max"};

  Configurable<float> ptTrkMin{"ptTrkMin", 0.2f, "Track pT min for <pT> (charged hadrons)"};
  Configurable<float> ptTrkMax{"ptTrkMax", 5.0f, "Track pT max for <pT> (charged hadrons)"};
  Configurable<float> ptCandMin{"ptCandMin", 0.f, "Min pT for D candidates"};
  Configurable<float> ptCandMax{"ptCandMax", 12.0f, "Max pT for D candidates"};
  Configurable<int> minNTrk{"minNTrk", 5, "Min charged tracks in each subevent to compute <pT>"};

  // ML window (takes 2 ML outputs: classMl[0], classMl[1])
  Configurable<bool> applyMlCut{"applyMlCut", true, "Apply ML window for candidate selection"};
  Configurable<float> mlOneMin{"mlOneMin", 0.f, "ML1 min"};
  Configurable<float> mlOneMax{"mlOneMax", 1.f, "ML1 max"};
  Configurable<float> mlTwoMin{"mlTwoMin", 0.f, "ML2 min"};
  Configurable<float> mlTwoMax{"mlTwoMax", 1.f, "ML2 max"};

  SliceCache cache;
  HfEventSelection hfEvSel; // event selection and monitoring
  o2::framework::Service<o2::ccdb::BasicCCDBManager> ccdb{};
  o2::framework::Service<o2::framework::O2DatabasePDG> pdg{};

  // Cached track-weight map
  TH2F* hTrackWeights{nullptr};
  int64_t mLastRunNumber{-1};
  std::string mCcdbPathWeights;

  using CandDplusDataWMl = soa::Filtered<soa::Join<aod::HfCand3Prong, aod::HfSelDplusToPiKPi, aod::HfMlDplusToPiKPi>>;
  using CandD0DataWMl = soa::Filtered<soa::Join<aod::HfCand2Prong, aod::HfSelD0, aod::HfMlD0>>;
  using Colls = soa::Join<aod::Collisions, aod::EvSels, aod::PVMults, aod::CentFV0As, aod::CentFT0Ms, aod::CentFT0As, aod::CentFT0Cs>;
  using TracksWithExtra = soa::Join<aod::TracksWDcaExtra, aod::TrackSelection>;

  // MC tables for track-weight map inputs
  using McRecCollisions = soa::Join<aod::Collisions, aod::EvSels, aod::PVMults, aod::CentFV0As, aod::CentFT0Ms, aod::CentFT0As, aod::CentFT0Cs, aod::McCollisionLabels>;
  using McRecTracks = soa::Join<aod::TracksWDcaExtra, aod::TrackSelection, aod::McTrackLabels>;

  Filter filterSelectDplusCandidates = aod::hf_sel_candidate_dplus::isSelDplusToPiKPi >= selectionFlag;
  Filter filterSelectD0Candidates = aod::hf_sel_candidate_d0::isSelD0 >= selectionFlag || aod::hf_sel_candidate_d0::isSelD0bar >= selectionFlag;
  Filter filterSelectTracks = (nabs(aod::track::eta) < etaTrkMax) && (aod::track::pt > ptTrkMin) && (aod::track::pt < ptTrkMax);
  Preslice<McRecTracks> perMcRecCollision = aod::track::collisionId;
  Partition<CandD0DataWMl> selectedD0ToPiKWMl = aod::hf_sel_candidate_d0::isSelD0 >= selectionFlag;
  Partition<CandD0DataWMl> selectedD0ToKPiWMl = aod::hf_sel_candidate_d0::isSelD0bar >= selectionFlag;

  // Per-track contribution stored for all selected bulk tracks
  struct HfBulkTrack {
    int64_t globalIndex{0}; // global index of bulk track
    double w{0.};           // efficiency/purity weight of bulk track
    double wPt{0.};         // weighted pT (w * pT) of bulk track
  };

  // Per-collision bulk summary
  struct HfEventBulk {
    float cent{0.f};
    double sumWA{0.};
    double sumPtA{0.};
    double sumWB{0.};
    double sumPtB{0.};
    int nTrkA{0};
    int nTrkB{0};
    std::vector<HfBulkTrack> bulkTrksA;
    std::vector<HfBulkTrack> bulkTrksB;
  };

  // -------------------------
  // Axes / histograms
  // -------------------------
  ConfigurableAxis axisInvMass{"axisInvMass", {500, 1.65, 2.15}, "Inv mass axis"};
  ConfigurableAxis axisPt{"axisPt", {VARIABLE_WIDTH, 0., 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.5, 8.0, 10.0, 12.0}, "Candidate pT axis"};
  ConfigurableAxis axisCent{"axisCent", {VARIABLE_WIDTH, 0.0, 10.0, 20.0, 30.0, 40.0, 50.0, 80.0}, "Centrality axis"};
  ConfigurableAxis axisSign{"axisSign", {5, -1.5, 3.5}, "Sign axis (integer centers -1, 0, 1, 2, 3)"};
  ConfigurableAxis axisMlOne{"axisMlOne", {1000, 0., 1.}, "ML score 1 axis"};
  ConfigurableAxis axisMlTwo{"axisMlTwo", {100, 0., 1.}, "ML score 2 axis"};
  ConfigurableAxis axisCandEta{"axisCandEta", {16, -0.8, 0.8}, "Candidate eta axis"};
  ConfigurableAxis axisMPtTrkA{"axisMPtTrkA", {200, 0., 2.0}, "Mean pT of tracks in subevent A"};
  ConfigurableAxis axisMPtTrkB{"axisMPtTrkB", {200, 0., 2.0}, "Mean pT of tracks in subevent B"};
  ConfigurableAxis axisNTrkA{"axisNTrkA", {2000, 0., 2000.}, "N_{tracks} in subevent A"};
  ConfigurableAxis axisNTrkB{"axisNTrkB", {2000, 0., 2000.}, "N_{tracks} in subevent B"};
  // 0.01 GeV/c and 0.01 steps.
  ConfigurableAxis axisEffPt{"axisEffPt", {600, 0., 6.0}, "Track pT axis for the weight maps (0.01 GeV/c steps, must cover [ptTrkMin, ptTrkMax])"};
  ConfigurableAxis axisEffEta{"axisEffEta", {160, -0.8, 0.8}, "Track eta axis for the weight maps (0.01 steps, must cover |eta| < etaTrkMax)"};

  HistogramRegistry registry{"registry", {}, OutputObjHandlingPolicy::AnalysisObject};

  void init(InitContext&)
  {
    const std::array<bool, 3> processes = {doprocessDplusMl, doprocessD0Ml, doprocessMc};
    const auto nProcesses = std::count(processes.begin(), processes.end(), true);
    if (nProcesses != 1) {
      LOGP(fatal, "Exactly one process function should be enabled at a time, please check your configuration");
    }

    const AxisSpec aInvMass{axisInvMass, "Inv. mass (GeV/#it{c}^{2})"};
    const AxisSpec aPt{axisPt, "#it{p}_{T} (GeV/#it{c})"};
    const AxisSpec aCent{axisCent, "Centrality"};
    const AxisSpec aSign{axisSign, "Sign"};
    const AxisSpec aMlOne{axisMlOne, "Bkg score"};
    const AxisSpec aMlTwo{axisMlTwo, "FD score"};
    const AxisSpec aCandEta{axisCandEta, "Eta"};
    const AxisSpec aMPtTrkA{axisMPtTrkA, "Mean #it{p}_{T} of tracks in subevent A (GeV/#it{c})"};
    const AxisSpec aMPtTrkB{axisMPtTrkB, "Mean #it{p}_{T} of tracks in subevent B (GeV/#it{c})"};
    const AxisSpec aNTrkA{axisNTrkA, "N_{trks} in subevent A"};
    const AxisSpec aNTrkB{axisNTrkB, "N_{trks} in subevent B"};
    const AxisSpec aEffPt{axisEffPt, "#it{p}_{T} (GeV/#it{c})"};
    const AxisSpec aEffEta{axisEffEta, "#eta"};

    // Event-level accumulators (charged hadrons only)
    registry.add("hEvents", "events vs cent", HistType::kTH1F, {aCent}, true);
    registry.add("pMeanPtA", "<[pT]_A> vs cent (charged hadrons)", HistType::kTProfile, {aCent}, true);
    registry.add("pMeanPtB", "<[pT]_B> vs cent (charged hadrons)", HistType::kTProfile, {aCent}, true);
    registry.add("pMeanPtAmeanPtB", "<[pT]_A*[pT]_B> vs cent (charged hadrons)", HistType::kTProfile, {aCent}, true);

    // QA: multiplicities in A/B
    registry.add("pNA", "<N_A> vs cent (charged hadrons)", HistType::kTProfile, {aCent}, true);
    registry.add("pNB", "<N_B> vs cent (charged hadrons)", HistType::kTProfile, {aCent}, true);

    // Charm-bulk correlations
    if (saveCharmBulkCorrelations) {
      registry.add("hCharmBulkCorrelations", "Charm-bulk correlations", HistType::kTHnSparseF, {aInvMass, aCent, aPt, aSign, aMlOne, aMlTwo, aCandEta, aMPtTrkA, aMPtTrkB, aNTrkA, aNTrkB}, true);
      registry.add("hMeanPtTrkAllColls", "Mean pT of charged hadrons for all collisions", HistType::kTHnSparseF, {aCent, aMPtTrkA, aMPtTrkB, aNTrkA, aNTrkB}, true);
    }

    // QA: tracks falling outside the weight map or on invalid cells (skipped from <pT>)
    registry.add("hTrkWeightOutOfRange", "tracks outside the weight-map range (QA)", HistType::kTH2F, {aEffPt, aEffEta}, true);
    registry.add("hTrkWeightInvalid", "tracks on invalid weight-map cells (QA)", HistType::kTH2F, {aEffPt, aEffEta}, true);

    // MC track-weight map inputs
    if (doprocessMc) {
      registry.add("MC/hEffGenPrim", "Generated charged primaries", HistType::kTH2D, {aEffPt, aEffEta}, true);
      registry.add("MC/hEffGenPrimNoSelRec", "Generated charged primaries (in centrality, no selected reco collision)", HistType::kTH2D, {aEffPt, aEffEta}, true);
      registry.add("MC/hEffRecAll", "All selected reconstructed tracks", HistType::kTH2D, {aEffPt, aEffEta}, true);
      registry.add("MC/hEffRecPrim", "Matched reconstructed primaries", HistType::kTH2D, {aEffPt, aEffEta}, true);
      registry.add("MC/hEffRecSec", "Matched reconstructed secondaries", HistType::kTH2D, {aEffPt, aEffEta}, true);
      registry.add("MC/hEffRecOtherColl", "Tracks matched to a different MC collision", HistType::kTH2D, {aEffPt, aEffEta}, true);
      registry.add("MC/hEffRecFake", "Tracks without an MC particle label", HistType::kTH2D, {aEffPt, aEffEta}, true);
      registry.add("MC/hEffRecPrimGenPt", "MC truth of matched reconstructed primaries", HistType::kTH2D, {aEffPt, aEffEta}, true);
      registry.add("MC/hMcEventStatus", "MC event status (in centrality and z_{gen} window)", HistType::kTH1D, {{2, -0.5, 1.5}});
      registry.get<TH1>(HIST("MC/hMcEventStatus"))->GetXaxis()->SetBinLabel(1, "NoSelectedReco");
      registry.get<TH1>(HIST("MC/hMcEventStatus"))->GetXaxis()->SetBinLabel(2, "SelectedReco");
    }

    hfEvSel.init(registry); // collision monitoring

    ccdb->setURL(ccdbUrl);
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    ccdb->setCreatedNotAfter(ccdbNoLaterThanEff);

    mCcdbPathWeights = ccdbPathEffBase.value + trackEffName.value;
    if (applyTrackEffCorrection) {
      LOGP(info, "Track-weight map (Method 1): CCDB path {}", mCcdbPathWeights);
    }
  } // end init

  // ---------------------------------------------------------------------------
  // Helper functions
  // ---------------------------------------------------------------------------

  /// Check HF event selections for a collision, fill monitoring histograms, and compute centrality
  template <typename Coll>
  bool isSelectedHfCollision(Coll const& collision, float& cent)
  {
    o2::hf_evsel::HfCollisionRejectionMask collRejMask{};
    if (centEstimator == CentralityEstimator::FT0A) {
      collRejMask = hfEvSel.getHfCollisionRejectionMask<true, CentralityEstimator::FT0A, aod::BCsWithTimestamps>(collision, cent, ccdb, registry);
    } else if (centEstimator == CentralityEstimator::FT0C) {
      collRejMask = hfEvSel.getHfCollisionRejectionMask<true, CentralityEstimator::FT0C, aod::BCsWithTimestamps>(collision, cent, ccdb, registry);
    } else if (centEstimator == CentralityEstimator::FT0M) {
      collRejMask = hfEvSel.getHfCollisionRejectionMask<true, CentralityEstimator::FT0M, aod::BCsWithTimestamps>(collision, cent, ccdb, registry);
    } else if (centEstimator == CentralityEstimator::FV0A) {
      collRejMask = hfEvSel.getHfCollisionRejectionMask<true, CentralityEstimator::FV0A, aod::BCsWithTimestamps>(collision, cent, ccdb, registry);
    } else {
      LOG(fatal) << "Centrality estimator not recognized for collision selection";
    }
    hfEvSel.fillHistograms(collision, collRejMask, cent);
    return collRejMask == 0 && cent >= centralityMin.value && cent < centralityMax.value;
  }

  /// Get candidate invariant mass and sign/type
  template <DecayChannel Channel, typename Trk, typename CandT>
  std::pair<float, float> getCandMassAndSign(const CandT& cand)
  {
    if constexpr (Channel == DecayChannel::DplusToPiKPi) {
      return {HfHelper::invMassDplusToPiKPi(cand), cand.template prong0_as<Trk>().sign()};
    } else if constexpr (Channel == DecayChannel::D0ToPiK) {
      return {HfHelper::invMassD0ToPiK(cand), cand.isSelD0bar() >= selectionFlag.value ? CandD0Type::ReflectedD0bar : CandD0Type::PureD0};
    } else if constexpr (Channel == DecayChannel::D0ToKPi) {
      return {HfHelper::invMassD0barToKPi(cand), cand.isSelD0() >= selectionFlag.value ? CandD0Type::ReflectedD0 : CandD0Type::PureD0bar};
    } else {
      LOG(fatal) << "Unsupported decay channel in getCandMassAndSign";
      return {0.f, 0.f}; // unreachable
    }
  }

  /// PWGHF-standard track selection (isGlobalTrackWoDCA) with optional pT-dependent DCAxy and flat DCAz
  template <typename T>
  bool selectionTrack(const T& track) const
  {
    if (!track.isGlobalTrackWoDCA()) {
      return false;
    }
    if (usePtDepDcaXY.value) {
      const float maxDcaXY = dcaXYParamA.value + dcaXYParamB.value / std::pow(track.pt(), dcaXYParamC.value);
      if (std::abs(track.dcaXY()) >= maxDcaXY) {
        return false;
      }
    }
    if (std::abs(track.dcaZ()) >= maxDcaZ.value) {
      return false;
    }
    return true;
  }

  /// Load the TH2F track-weight map once per run
  template <typename Coll>
  void loadTrackWeights(Coll const& collision)
  {
    if (!applyTrackEffCorrection) {
      return;
    }
    const auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
    if (bc.runNumber() == mLastRunNumber && hTrackWeights != nullptr) {
      return;
    }
    hTrackWeights = ccdb->getForTimeStamp<TH2F>(mCcdbPathWeights, bc.timestamp());
    if (hTrackWeights == nullptr) {
      LOGF(fatal, "Track-weight map '%s' not found in CCDB for run %i", mCcdbPathWeights.data(), bc.runNumber());
    }
    mLastRunNumber = bc.runNumber();
  }

  /// Read up to 2 ML scores specified by classMl
  template <DecayChannel Channel, typename Cand>
  std::array<float, 2> getMlScores(const Cand& cand) const
  {
    std::array<float, 2> scores{-999.f, -999.f};
    const auto nScores = std::min(classMl->size(), scores.size());
    if constexpr (Channel == DecayChannel::DplusToPiKPi) {
      const auto& probs = cand.mlProbDplusToPiKPi();
      for (std::size_t i = 0; i < nScores; ++i) {
        const auto idx = static_cast<std::size_t>(classMl->at(i));
        scores[i] = (idx < probs.size()) ? probs[idx] : -999.f;
      }
    } else if constexpr (Channel == DecayChannel::D0ToPiK) {
      const auto& probs = cand.mlProbD0();
      for (std::size_t i = 0; i < nScores; ++i) {
        const auto idx = static_cast<std::size_t>(classMl->at(i));
        scores[i] = (idx < probs.size()) ? probs[idx] : -999.f;
      }
    } else if constexpr (Channel == DecayChannel::D0ToKPi) {
      const auto& probs = cand.mlProbD0bar();
      for (std::size_t i = 0; i < nScores; ++i) {
        const auto idx = static_cast<std::size_t>(classMl->at(i));
        scores[i] = (idx < probs.size()) ? probs[idx] : -999.f;
      }
    } else {
      LOG(fatal) << "Unsupported decay channel in getMlScores";
    }
    return scores;
  }

  // ---------------------------------------------------------------------------
  // Event-wise bulk <pT> and charm-bulk correlation
  // ---------------------------------------------------------------------------

  /// Run event selection, centrality and the bulk-track loop once per collision
  /// \return true if the collision is selected and both subevents pass minNTrk
  template <typename Coll, typename Trk>
  bool fillBulkEvent(Coll const& collision, Trk const& tracks, HfEventBulk& bulk)
  {
    if (!isSelectedHfCollision(collision, bulk.cent)) {
      return false;
    }
    loadTrackWeights(collision);

    bulk.bulkTrksA.reserve(tracks.size() / 2);
    bulk.bulkTrksB.reserve(tracks.size() / 2);
    for (const auto& trk : tracks) {
      if (!selectionTrack(trk)) {
        continue;
      }
      const float eta = trk.eta();
      const bool isSideA = (eta > etaTrkAMin.value && eta < etaTrkAMax.value);
      const bool isSideB = (eta > etaTrkBMin.value && eta < etaTrkBMax.value);
      if (!isSideA && !isSideB) {
        continue;
      }

      const float pt = trk.pt();
      double w = 1.;
      if (applyTrackEffCorrection.value && hTrackWeights != nullptr) {
        const int bPt = hTrackWeights->GetXaxis()->FindFixBin(pt);
        const int bEta = hTrackWeights->GetYaxis()->FindFixBin(eta);
        if (bPt < 1 || bPt > hTrackWeights->GetNbinsX() ||
            bEta < 1 || bEta > hTrackWeights->GetNbinsY()) {
          registry.fill(HIST("hTrkWeightOutOfRange"), pt, eta);
          continue;
        }
        w = hTrackWeights->GetBinContent(bPt, bEta);
        const double err = hTrackWeights->GetBinError(bPt, bEta);
        if (!std::isfinite(w) || w <= 0. || !std::isfinite(err) || err <= 0.) {
          registry.fill(HIST("hTrkWeightInvalid"), pt, eta);
          continue;
        }
      }

      const double wPt = w * static_cast<double>(pt);
      if (isSideA) {
        bulk.sumWA += w;
        bulk.sumPtA += wPt;
        ++bulk.nTrkA;
        bulk.bulkTrksA.push_back({trk.globalIndex(), w, wPt});
      } else {
        bulk.sumWB += w;
        bulk.sumPtB += wPt;
        ++bulk.nTrkB;
        bulk.bulkTrksB.push_back({trk.globalIndex(), w, wPt});
      }
    }

    registry.fill(HIST("pNA"), bulk.cent, static_cast<float>(bulk.nTrkA));
    registry.fill(HIST("pNB"), bulk.cent, static_cast<float>(bulk.nTrkB));
    if (bulk.sumWA <= 0. || bulk.sumWB <= 0. || bulk.nTrkA < minNTrk.value || bulk.nTrkB < minNTrk.value) {
      return false;
    }

    auto byGlobalIndex = [](const HfBulkTrack& a, const HfBulkTrack& b) { return a.globalIndex < b.globalIndex; };
    std::sort(bulk.bulkTrksA.begin(), bulk.bulkTrksA.end(), byGlobalIndex);
    std::sort(bulk.bulkTrksB.begin(), bulk.bulkTrksB.end(), byGlobalIndex);

    const auto meanPtA = static_cast<float>(bulk.sumPtA / bulk.sumWA);
    const auto meanPtB = static_cast<float>(bulk.sumPtB / bulk.sumWB);
    registry.fill(HIST("hEvents"), bulk.cent, 1.f);
    registry.fill(HIST("pMeanPtA"), bulk.cent, meanPtA);
    registry.fill(HIST("pMeanPtB"), bulk.cent, meanPtB);
    registry.fill(HIST("pMeanPtAmeanPtB"), bulk.cent, meanPtA * meanPtB);
    if (saveCharmBulkCorrelations) {
      registry.fill(HIST("hMeanPtTrkAllColls"), bulk.cent, meanPtA, meanPtB, bulk.nTrkA, bulk.nTrkB);
    }
    return true;
  }

  /// Subtract a candidate's decay daughters from both subevent A and B bulk sums
  /// Uses binary search (std::lower_bound) for (w, wPt)
  template <DecayChannel Channel, typename CandT>
  static void subtractCandidateDaughters(const CandT& cand, HfEventBulk const& bulk,
                                         double& sumWA, double& sumPtA, int& nA,
                                         double& sumWB, double& sumPtB, int& nB)
  {
    std::array<int64_t, 3> prongIds{};
    std::size_t nProngs = 0;
    if constexpr (Channel == DecayChannel::DplusToPiKPi) {
      prongIds[0] = cand.prong0Id();
      prongIds[1] = cand.prong1Id();
      prongIds[2] = cand.prong2Id();
      nProngs = 3;
    } else if constexpr (Channel == DecayChannel::D0ToPiK || Channel == DecayChannel::D0ToKPi) {
      prongIds[0] = cand.prong0Id();
      prongIds[1] = cand.prong1Id();
      nProngs = 2;
    } else {
      LOG(fatal) << "Unsupported decay channel in subtractCandidateDaughters";
    }

    auto byId = [](const HfBulkTrack& entry, int64_t id) { return entry.globalIndex < id; };
    for (std::size_t i = 0; i < nProngs; ++i) {
      const int64_t prongId = prongIds[i];

      // iterator in bulkTrksA
      auto itA = std::lower_bound(bulk.bulkTrksA.begin(), bulk.bulkTrksA.end(), prongId, byId);
      if (itA != bulk.bulkTrksA.end() && itA->globalIndex == prongId) {
        sumWA -= itA->w;
        sumPtA -= itA->wPt;
        --nA;
      }

      // iterator in bulkTrksB
      auto itB = std::lower_bound(bulk.bulkTrksB.begin(), bulk.bulkTrksB.end(), prongId, byId);
      if (itB != bulk.bulkTrksB.end() && itB->globalIndex == prongId) {
        sumWB -= itB->w;
        sumPtB -= itB->wPt;
        --nB;
      }
    }
  }

  /// Correlate candidates with the per-event bulk result and optionally fill the candidate info tree
  template <DecayChannel Channel, typename Trk, typename TCands>
  void runCharmBulkCorrelation(TCands const& candidates, HfEventBulk const& bulk)
  {
    if (!saveCharmBulkCorrelations.value && !fillCandInfoTree.value) {
      return;
    }

    for (const auto& cand : candidates) {
      const auto [ml1, ml2] = getMlScores<Channel>(cand);
      if (applyMlCut.value &&
          !(ml1 >= mlOneMin.value && ml1 < mlOneMax.value &&
            ml2 >= mlTwoMin.value && ml2 < mlTwoMax.value)) {
        continue;
      }
      const float eta = cand.eta();
      const float pt = cand.pt();
      if (std::abs(eta) >= etaCandMax.value || pt < ptCandMin.value || pt >= ptCandMax.value) {
        continue;
      }
      const auto [invMass, sign] = getCandMassAndSign<Channel, Trk>(cand);

      if (fillCandInfoTree.value) {
        rowCandInfo(pt, invMass, eta, ml1, ml2);
      }

      if (saveCharmBulkCorrelations.value) {
        double sumWA = bulk.sumWA;
        double sumPtA = bulk.sumPtA;
        int nA = bulk.nTrkA;
        double sumWB = bulk.sumWB;
        double sumPtB = bulk.sumPtB;
        int nB = bulk.nTrkB;

        subtractCandidateDaughters<Channel>(cand, bulk, sumWA, sumPtA, nA, sumWB, sumPtB, nB);

        if (sumWA <= 0. || sumWB <= 0. || nA < minNTrk.value || nB < minNTrk.value) {
          continue;
        }
        const auto meanPtA = static_cast<float>(sumPtA / sumWA);
        const auto meanPtB = static_cast<float>(sumPtB / sumWB);
        registry.fill(HIST("hCharmBulkCorrelations"), invMass, bulk.cent, pt, sign, ml1, ml2, eta, meanPtA, meanPtB, nA, nB);
      }
    }
  }

  // D0 with ML
  void processD0Ml(Colls::iterator const& collision,
                   CandD0DataWMl const& /*candidatesD0*/,
                   soa::Filtered<TracksWithExtra> const& tracks,
                   aod::BCsWithTimestamps const&)
  {
    HfEventBulk bulk{};
    if (!fillBulkEvent(collision, tracks, bulk)) {
      return;
    }
    auto candsD0ToPiKWMl = selectedD0ToPiKWMl->sliceByCached(aod::hf_cand::collisionId, collision.globalIndex(), cache);
    auto candsD0ToKPiWMl = selectedD0ToKPiWMl->sliceByCached(aod::hf_cand::collisionId, collision.globalIndex(), cache);
    runCharmBulkCorrelation<DecayChannel::D0ToPiK, TracksWithExtra>(candsD0ToPiKWMl, bulk);
    runCharmBulkCorrelation<DecayChannel::D0ToKPi, TracksWithExtra>(candsD0ToKPiWMl, bulk);
  }
  PROCESS_SWITCH(HfTaskPtFlucCharmHadrons, processD0Ml, "Process D0 candidates with ML", false);

  // Dplus with ML
  void processDplusMl(Colls::iterator const& collision,
                      CandDplusDataWMl const& candidatesDplus,
                      soa::Filtered<TracksWithExtra> const& tracks,
                      aod::BCsWithTimestamps const&)
  {
    HfEventBulk bulk{};
    if (!fillBulkEvent(collision, tracks, bulk)) {
      return;
    }
    runCharmBulkCorrelation<DecayChannel::DplusToPiKPi, TracksWithExtra>(candidatesDplus, bulk);
  }
  PROCESS_SWITCH(HfTaskPtFlucCharmHadrons, processDplusMl, "Process Dplus candidates with ML", true);

  // Single MC process: every selected reconstructed collision fills the Rec maps (matching Data process)
  // If at least one reconstructed collision passes selection (SelectedReco), 
  //      ==> Gen is filled once into MC/hEffGenPrim
  // If no reconstructed collision passes selection (NoSelectedReco) but in the same centrality and z_gen window, 
  //      ==> Gen is filled once into MC/hEffGenPrimNoSelRec
  void processMc(aod::McCollisions::iterator const& mcCollision,
                 soa::SmallGroups<McRecCollisions> const& collisions,
                 McRecTracks const& tracks,
                 aod::McParticles const& mcParticles,
                 aod::BCsWithTimestamps const&)
  {
    bool hasSelectedRec = false;
    int bestNumContrib = -1;
    float bestCent = -1.f;
    for (const auto& collision : collisions) {
      float cent{0.f};
      const bool isSelected = isSelectedHfCollision(collision, cent);
      if (static_cast<int>(collision.numContrib()) > bestNumContrib) {
        bestNumContrib = static_cast<int>(collision.numContrib());
        bestCent = cent;
      }
      if (!isSelected) {
        continue;
      }
      hasSelectedRec = true;

      const auto tracksThisCollision = tracks.sliceBy(perMcRecCollision, collision.globalIndex());
      for (const auto& track : tracksThisCollision) {
        const float pt = track.pt();
        const float eta = track.eta();
        if (pt <= ptTrkMin.value || pt >= ptTrkMax.value || std::abs(eta) >= etaTrkMax.value || !selectionTrack(track)) {
          continue;
        }
        registry.fill(HIST("MC/hEffRecAll"), pt, eta);
        if (!track.has_mcParticle()) {
          registry.fill(HIST("MC/hEffRecFake"), pt, eta);
          continue;
        }
        const auto particle = track.mcParticle();
        if (!particle.has_mcCollision() || particle.mcCollisionId() != mcCollision.globalIndex()) {
          registry.fill(HIST("MC/hEffRecOtherColl"), pt, eta);
          continue;
        }
        if (particle.isPhysicalPrimary()) {
          registry.fill(HIST("MC/hEffRecPrim"), pt, eta);
          registry.fill(HIST("MC/hEffRecPrimGenPt"), particle.pt(), particle.eta());
        } else {
          registry.fill(HIST("MC/hEffRecSec"), pt, eta);
        }
      }
    }

    if (!hasSelectedRec) {
      const bool inCent = bestNumContrib >= 0 &&
                          bestCent >= centralityMin.value && bestCent < centralityMax.value &&
                          bestCent >= hfEvSel.centralityMin.value && bestCent <= hfEvSel.centralityMax.value;
      const bool inPosZGen = mcCollision.posZ() >= hfEvSel.zPvPosMin.value &&
                             mcCollision.posZ() <= hfEvSel.zPvPosMax.value;
      if (!inCent || !inPosZGen) {
        return;
      }
    }

    registry.fill(HIST("MC/hMcEventStatus"), hasSelectedRec ? 1. : 0.);

    // Fill McParticles under mcCollisionId
    for (const auto& particle : mcParticles) {
      if (!particle.isPhysicalPrimary()) {
        continue;
      }
      const float pt = particle.pt();
      const float eta = particle.eta();
      if (pt <= ptTrkMin.value || pt >= ptTrkMax.value || std::abs(eta) >= etaTrkMax.value) {
        continue;
      }
      const auto* species = pdg->GetParticle(particle.pdgCode());
      if (!species || species->Charge() == 0.) {
        continue;
      }
      if (hasSelectedRec) {
        registry.fill(HIST("MC/hEffGenPrim"), pt, eta);
      } else {
        registry.fill(HIST("MC/hEffGenPrimNoSelRec"), pt, eta);
      }
    }
  }
  PROCESS_SWITCH(HfTaskPtFlucCharmHadrons, processMc, "Build MC track weight-map inputs (rec and gen)", false);

}; // End struct HfTaskPtFlucCharmHadrons

WorkflowSpec defineDataProcessing(ConfigContext const& context)
{
  return WorkflowSpec{adaptAnalysisTask<HfTaskPtFlucCharmHadrons>(context)};
}
