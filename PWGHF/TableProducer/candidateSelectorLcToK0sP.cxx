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

/// \file candidateSelectorLcToK0sP.cxx
/// \brief Lc --> K0s+p selection task.
/// \note based on candidateSelectorD0.cxx
///
/// \author Chiara Zampolli <Chiara.Zampolli@cern.ch>, CERN
///         Daniel Samitz, <daniel.samitz@cern.ch>, Vienna
///         Elisa Meninno, <elisa.meninno@cern.ch>, Vienna

#include "PWGHF/Core/HfHelper.h"
#include "PWGHF/Core/HfMlResponseLcToK0sP.h"
#include "PWGHF/Core/SelectorCuts.h"
#include "PWGHF/DataModel/AliasTables.h"
#include "PWGHF/DataModel/CandidateReconstructionTables.h"
#include "PWGHF/DataModel/CandidateSelectionTables.h"

#include "Common/Core/TrackSelectorPID.h"
#include "Common/DataModel/PIDResponseCombined.h"
#include "Common/DataModel/PIDResponseITS.h"
#include "Common/DataModel/PIDResponseTPC.h"

#include <CCDB/CcdbApi.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Array2D.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/runDataProcessing.h>

#include <TH1.h>
#include <TH2.h>
#include <TString.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

using namespace o2;
using namespace o2::analysis;
using namespace o2::framework;

struct HfCandidateSelectorLcToK0sP {
  Produces<aod::HfSelLcToK0sP> hfSelLcToK0sPCandidate;
  Produces<aod::HfMlLcToK0sP> hfMlLcToK0sPCandidate;

  Configurable<double> ptCandMin{"ptCandMin", 0., "Lower bound of candidate pT"};
  Configurable<double> ptCandMax{"ptCandMax", 50., "Upper bound of candidate pT"};

  // PID
  Configurable<double> pPidThreshold{"pPidThreshold", 1.0, "Threshold to switch between low and high p TrackSelectors"};
  // TPC
  Configurable<double> nSigmaTpcMaxLowP{"nSigmaTpcMaxLowP", 2.0, "Max nSigma in TPC for bachelor at low p"};
  Configurable<double> nSigmaTpcCombinedMaxLowP{"nSigmaTpcCombinedMaxLowP", 2.0, "Max nSigma in TPC combined with TOF for bachelor at low p"};
  Configurable<double> nSigmaTpcMaxHighP{"nSigmaTpcMaxHighP", 0., "Max nSigma in TPC for bachelor at high p"};
  Configurable<double> nSigmaTpcCombinedMaxHighP{"nSigmaTpcCombinedMaxHighP", 9999., "Max nSigma in TPC combined with TOF for bachelor at high p"};
  Configurable<double> nSigmaTpcMaxV0Daughters{"nSigmaTpcMaxV0Daughters", 4., "Maximum absolute TPC pion n-sigma for each K0S daughter"};
  // TOF
  Configurable<double> nSigmaTofMaxLowP{"nSigmaTofMaxLowP", 0., "Max nSigma in TOF for bachelor at low p"};
  Configurable<double> nSigmaTofCombinedMaxLowP{"nSigmaTofCombinedMaxLowP", 9999., "Max nSigma in TOF combined with TPC for bachelor at low p"};
  Configurable<double> nSigmaTofMaxHighP{"nSigmaTofMaxHighP", 3.0, "Max nSigma in TOF for bachelor at high p"};
  Configurable<double> nSigmaTofCombinedMaxHighP{"nSigmaTofCombinedMaxHighP", 3.0, "Max nSigma in TOF combined with TPC for bachelor at high p"};
  // Bayesian
  Configurable<double> probBayesMinLowP{"probBayesMinLowP", 0.8, "min. Bayes probability for bachelor at low p [%]"};
  Configurable<double> probBayesMinHighP{"probBayesMinHighP", 0.8, "min. Bayes probability for bachelor at high p [%]"};
  // topological cuts
  Configurable<std::vector<double>> binsPt{"binsPt", std::vector<double>{hf_cuts_lc_to_k0s_p::vecBinsPt}, "pT bin limits"};
  Configurable<LabeledArray<double>> cuts{"cuts", {hf_cuts_lc_to_k0s_p::Cuts[0], hf_cuts_lc_to_k0s_p::NBinsPt, hf_cuts_lc_to_k0s_p::NCutVars, hf_cuts_lc_to_k0s_p::labelsPt, hf_cuts_lc_to_k0s_p::labelsCutVar}, "Lc candidate selection per pT bin"};
  // ML inference
  Configurable<bool> applyMl{"applyMl", false, "Flag to apply ML selections"};
  Configurable<bool> isMcForItsPid{"isMcForItsPid", false, "Use MC ITS-response parameters when the ML model requests proton ITS PID"};
  Configurable<std::vector<double>> binsPtMl{"binsPtMl", std::vector<double>{hf_cuts_ml::vecBinsPt}, "pT bin limits for ML application"};
  Configurable<std::vector<int>> cutDirMl{"cutDirMl", std::vector<int>{hf_cuts_ml::vecCutDir}, "Whether to reject score values greater or smaller than the threshold"};
  Configurable<LabeledArray<double>> cutsMl{"cutsMl", {hf_cuts_ml::Cuts[0], hf_cuts_ml::NBinsPt, hf_cuts_ml::NCutScores, hf_cuts_ml::labelsPt, hf_cuts_ml::labelsCutScore}, "ML selections per pT bin"};
  Configurable<int> nClassesMl{"nClassesMl", static_cast<int>(hf_cuts_ml::NCutScores), "Number of classes in ML model"};
  Configurable<std::vector<std::string>> namesInputFeatures{"namesInputFeatures", std::vector<std::string>{"feature1", "feature2"}, "Names of ML model input features"};
  // CCDB configuration
  Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "url of the ccdb repository"};
  Configurable<std::vector<std::string>> modelPathsCCDB{"modelPathsCCDB", std::vector<std::string>{"EventFiltering/PWGHF/BDTLc"}, "Paths of models on CCDB"};
  Configurable<std::vector<std::string>> onnxFileNames{"onnxFileNames", std::vector<std::string>{"ModelHandler_onnx_LcToPK0S.onnx"}, "ONNX file names for each pT bin (if not from CCDB full path)"};
  Configurable<int64_t> timestampCCDB{"timestampCCDB", -1, "timestamp of the ONNX file for ML model used to query in CCDB"};
  Configurable<bool> loadModelsFromCCDB{"loadModelsFromCCDB", false, "Flag to enable or disable the loading of models from CCDB"};

  TrackSelectorPr selectorProtonLowP;
  TrackSelectorPr selectorProtonHighP;

  o2::analysis::HfMlResponseLcToK0sP<float> hfMlResponse;
  std::vector<float> outputMl;

  o2::ccdb::CcdbApi ccdbApi;

  std::vector<std::shared_ptr<TH1>> hModelScore;
  std::vector<std::shared_ptr<TH2>> hModelScoreVsPtCand;

  using TracksSel = soa::Join<aod::TracksWExtra, aod::TracksPidPr, aod::PidTpcTofFullPr>;
  using TracksSelBayes = soa::Join<TracksSel, aod::pidBayesPr>;
  using TracksSelWithPionPid = soa::Join<TracksSel, aod::pidTPCFullPi>;
  using TracksSelBayesWithPionPid = soa::Join<TracksSelBayes, aod::pidTPCFullPi>;

  HistogramRegistry registry{"registry", {}};

  void init(InitContext& initContext)
  {

    int const nEnabledProcesses =
      (doprocessWithStandardPID ? 1 : 0) +
      (doprocessWithBayesPID ? 1 : 0) +
      (doprocessWithStandardPIDAndPionTPC ? 1 : 0) +
      (doprocessWithBayesPIDAndPionTPC ? 1 : 0);

    if (nEnabledProcesses != 1) {
      LOGF(fatal, "Enable exactly one LcToK0sP PID process.");
    }

    if (doprocessWithStandardPIDAndPionTPC ||
        doprocessWithBayesPIDAndPionTPC) {

      double const maxNSigma = nSigmaTpcMaxV0Daughters;

      if (!std::isfinite(maxNSigma) || maxNSigma <= 0.) {
        LOGF(fatal,
             "nSigmaTpcMaxV0Daughters must be finite and positive.");
      }
    }

    selectorProtonLowP.setRangeNSigmaTpc(-nSigmaTpcMaxLowP, nSigmaTpcMaxLowP);
    selectorProtonLowP.setRangeNSigmaTof(-nSigmaTofMaxLowP, nSigmaTofMaxLowP);
    selectorProtonLowP.setRangeNSigmaTpcCondTof(-nSigmaTpcCombinedMaxLowP, nSigmaTpcCombinedMaxLowP);
    selectorProtonLowP.setRangeNSigmaTofCondTpc(-nSigmaTofCombinedMaxLowP, nSigmaTofCombinedMaxLowP);
    selectorProtonLowP.setProbBayesMin(probBayesMinLowP);

    selectorProtonHighP.setRangeNSigmaTpc(-nSigmaTpcMaxHighP, nSigmaTpcMaxHighP);
    selectorProtonHighP.setRangeNSigmaTof(-nSigmaTofMaxHighP, nSigmaTofMaxHighP);
    selectorProtonHighP.setRangeNSigmaTpcCondTof(-nSigmaTpcCombinedMaxHighP, nSigmaTpcCombinedMaxHighP);
    selectorProtonHighP.setRangeNSigmaTofCondTpc(-nSigmaTofCombinedMaxHighP, nSigmaTofCombinedMaxHighP);
    selectorProtonHighP.setProbBayesMin(probBayesMinHighP);

    if (applyMl) {
      auto const& featureNames = namesInputFeatures.value;

      if (std::find(featureNames.begin(),
                    featureNames.end(),
                    "nSigmaItsPr0") != featureNames.end()) {

        aod::ITSResponse::setParameters(
          initContext, isMcForItsPid);
      }
      hfMlResponse.configure(binsPtMl, cutsMl, cutDirMl, nClassesMl);
      if (loadModelsFromCCDB) {
        ccdbApi.init(ccdbUrl);
        hfMlResponse.setModelPathsCCDB(onnxFileNames, ccdbApi, modelPathsCCDB, timestampCCDB);
      } else {
        hfMlResponse.setModelPathsLocal(onnxFileNames);
      }
      hfMlResponse.cacheInputFeaturesIndices(namesInputFeatures);
      hfMlResponse.init();

      // load histograms for ML score
      AxisSpec const axisScore = {100, 0, 1, "score"};
      AxisSpec const axisBinsPt = {binsPtMl, "#it{p}_{T} (GeV/#it{c})"};
      for (int classMl = 0; classMl < nClassesMl; classMl++) {
        hModelScore.push_back(registry.add<TH1>(Form("hMlScoreClass%d", classMl), "Model score distribution for Lc;Model score;counts", HistType::kTH1F, {axisScore}));
        hModelScoreVsPtCand.push_back(registry.add<TH2>(Form("hMlScoreClass%dVsPtCand", classMl), "Model score distribution for Lc;Model score;counts", HistType::kTH2F, {axisScore, axisBinsPt}));
      }
    }
  }

  /// Conjugate independent topological cuts
  /// \param hfCandCascade is candidate
  /// \return true if candidate passes all cuts
  template <typename T>
  bool selectionTopol(const T& hfCandCascade)
  {
    auto candPt = hfCandCascade.pt();
    int const ptBin = findBin(binsPt, candPt);
    if (ptBin == -1) {
      return false;
    }

    if (candPt < ptCandMin || candPt >= ptCandMax) {
      return false; // check that the candidate pT is within the analysis range
    }

    if (std::abs(HfHelper::invMassLcToK0sP(hfCandCascade) - o2::constants::physics::MassLambdaCPlus) > cuts->get(ptBin, "mLc")) {
      return false; // mass of the Lambda c
    }

    if (std::abs(hfCandCascade.mK0Short() - o2::constants::physics::MassK0Short) > cuts->get(ptBin, "mK0s")) {
      return false; // mass of the K0s
    }

    if ((std::abs(hfCandCascade.mLambda() - o2::constants::physics::MassLambda0) < cuts->get(ptBin, "mLambda")) || (std::abs(hfCandCascade.mAntiLambda() - o2::constants::physics::MassLambda0) < cuts->get(ptBin, "mLambda"))) {
      return false; // mass of the Lambda
    }

    if (std::abs(hfCandCascade.mGamma() - o2::constants::physics::MassGamma) < cuts->get(ptBin, "mGamma")) {
      return false; // mass of the Gamma
    }

    if (hfCandCascade.ptProng0() < cuts->get(ptBin, "ptBach")) {
      return false; // pt of the p
    }

    if (hfCandCascade.ptV0Pos() < cuts->get(ptBin, "ptV0Dau")) {
      return false; // pt of the pos K0 daughter
    }

    if (hfCandCascade.ptV0Neg() < cuts->get(ptBin, "ptV0Dau")) {
      return false; // pt of the neg K0 daughter
    }

    if (hfCandCascade.ptProng1() < cuts->get(ptBin, "ptV0")) {
      return false; // pt of the K0
    }

    if (std::abs(hfCandCascade.impactParameter0()) > cuts->get(ptBin, "d0Bach")) {
      return false; // d0 of the bachelor
    }

    /*
    if ((std::abs(hfCandCascade.dcapostopv()) > d0K0Cut[ptBin]) || (std::abs(hfCandCascade.dcanegtopv()) > d0K0Cut[ptBin])) {
      LOG(debug) << "v0 daugh cut failed, positive v0 daugh --> " << hfCandCascade.dcapostopv() << ", negative v0 daugh --> " << hfCandCascade.dcanegtopv() << " , cut --> " << d0K0Cut[ptBin];
      return false; // d0 of the K0s daughters
    }
    */

    if (std::abs(hfCandCascade.impactParameter1()) > cuts->get(ptBin, "d0V0")) {
      return false; // d0 of the v0
    }

    return true;
  }

  template <typename T>
  bool selectionStandardPID(const T& track)
  {
    if (track.p() < pPidThreshold) {
      return selectorProtonLowP.statusTpcAndTof(track) == TrackSelectorPID::Accepted;
    }
    return selectorProtonHighP.statusTpcAndTof(track) == TrackSelectorPID::Accepted;
  }

  template <typename T>
  bool selectionBayesPID(const T& track)
  {
    if (!selectionStandardPID(track)) { // possibility to add some pre-selection before using Bayesian PID
      return false;
    }

    if (track.p() < pPidThreshold) {
      return selectorProtonLowP.statusBayesProb(track) == TrackSelectorPID::Accepted;
    }
    return selectorProtonHighP.statusBayesProb(track) == TrackSelectorPID::Accepted;
  }

  template <typename TTrack>
  bool selectionV0DaughterPionTPC(const TTrack& track)
  {
    if (!track.hasTPC()) {
      return false;
    }

    double const nSigma = track.tpcNSigmaPi();

    return std::isfinite(nSigma) &&
           std::abs(nSigma) <= nSigmaTpcMaxV0Daughters;
  }

  template <typename T, typename U>
  bool selectionMl(const T& hfCandCascade, const U& bach, std::vector<float>& outputMl)
  {

    auto ptCand = hfCandCascade.pt();
    std::vector<float> inputFeatures = hfMlResponse.getInputFeatures(hfCandCascade, bach);

    bool const isSelectedMl = hfMlResponse.isSelectedMl(inputFeatures, ptCand, outputMl);

    for (int classMl = 0; classMl < nClassesMl; classMl++) {
      hModelScore[classMl]->Fill(outputMl[classMl]);
      hModelScoreVsPtCand[classMl]->Fill(outputMl[classMl], ptCand);
    }

    return isSelectedMl;
  }

  void processWithStandardPID(aod::HfCandCascade const& candidates,
                              TracksSel const&)
  {
    int statusLc = 0; // final selection flag : 0-rejected  1-accepted

    for (const auto& candidate : candidates) {             // looping over cascade candidates
      const auto& bach = candidate.prong0_as<TracksSel>(); // bachelor track

      statusLc = 0;
      outputMl.clear();

      // implement filter bit 4 cut - should be done before this task at the track selection level
      // need to add special cuts (additional cuts on decay length and d0 norm)
      if (!selectionTopol(candidate)) {
        hfSelLcToK0sPCandidate(statusLc);
        if (applyMl) {
          hfMlLcToK0sPCandidate(outputMl);
        }
        continue;
      }

      if (!selectionStandardPID(bach)) {
        hfSelLcToK0sPCandidate(statusLc);
        if (applyMl) {
          hfMlLcToK0sPCandidate(outputMl);
        }
        continue;
      }

      if (applyMl) {
        bool const isSelectedMlLcToK0sP = selectionMl(candidate, bach, outputMl);
        hfMlLcToK0sPCandidate(outputMl);

        if (!isSelectedMlLcToK0sP) {
          hfSelLcToK0sPCandidate(statusLc);
          continue;
        }
      }

      statusLc = 1;
      hfSelLcToK0sPCandidate(statusLc);
    }
  }
  PROCESS_SWITCH(HfCandidateSelectorLcToK0sP, processWithStandardPID, "Use standard PID for bachelor track", true);

  void processWithBayesPID(aod::HfCandCascade const& candidates,
                           TracksSelBayes const&)
  {
    int statusLc = 0; // final selection flag : 0-rejected  1-accepted

    for (const auto& candidate : candidates) {                  // looping over cascade candidates
      const auto& bach = candidate.prong0_as<TracksSelBayes>(); // bachelor track

      statusLc = 0;
      outputMl.clear();

      if (!selectionTopol(candidate)) {
        hfSelLcToK0sPCandidate(statusLc);
        if (applyMl) {
          hfMlLcToK0sPCandidate(outputMl);
        }
        continue;
      }

      if (!selectionBayesPID(bach)) {
        hfSelLcToK0sPCandidate(statusLc);
        if (applyMl) {
          hfMlLcToK0sPCandidate(outputMl);
        }
        continue;
      }

      if (applyMl) {
        bool const isSelectedMlLcToK0sP = selectionMl(candidate, bach, outputMl);
        hfMlLcToK0sPCandidate(outputMl);

        if (!isSelectedMlLcToK0sP) {
          hfSelLcToK0sPCandidate(statusLc);
          continue;
        }
      }

      statusLc = 1;
      hfSelLcToK0sPCandidate(statusLc);
    }
  }
  PROCESS_SWITCH(HfCandidateSelectorLcToK0sP, processWithBayesPID, "Use Bayesian PID for bachelor track", false);

  template <bool useBayesPID, typename TTracks>
  void runSelectionWithPionTPC(
    aod::HfCandCascade const& candidates,
    TTracks const&)
  {
    for (const auto& candidate : candidates) {

      const auto& bach =
        candidate.template prong0_as<TTracks>();

      outputMl.clear();

      // Apply the existing topological selections
      bool isSelected = selectionTopol(candidate);

      // Apply the existing bachelor proton PID
      if (isSelected) {
        if constexpr (useBayesPID) {
          isSelected = selectionBayesPID(bach);
        } else {
          isSelected = selectionStandardPID(bach);
        }
      }

      // Apply TPC pion PID to both K0S daughters
      if (isSelected) {

        const auto& pos =
          candidate.template posTrack_as<TTracks>();

        const auto& neg =
          candidate.template negTrack_as<TTracks>();

        isSelected =
          selectionV0DaughterPionTPC(pos) &&
          selectionV0DaughterPionTPC(neg);
      }

      // Apply the existing ML selection, if enabled
      if (isSelected && applyMl) {
        isSelected = selectionMl(candidate, bach, outputMl);
      }

      // Fill exactly one selection row per candidate
      hfSelLcToK0sPCandidate(isSelected ? 1 : 0);

      // Preserve ML table alignment
      if (applyMl) {
        hfMlLcToK0sPCandidate(outputMl);
      }
    }
  }

  void processWithStandardPIDAndPionTPC(
    aod::HfCandCascade const& candidates,
    TracksSelWithPionPid const& tracks)
  {
    runSelectionWithPionTPC<false>(candidates, tracks);
  }

  PROCESS_SWITCH(
    HfCandidateSelectorLcToK0sP,
    processWithStandardPIDAndPionTPC,
    "Use standard bachelor PID and TPC pion PID for K0S daughters",
    false);

  void processWithBayesPIDAndPionTPC(
    aod::HfCandCascade const& candidates,
    TracksSelBayesWithPionPid const& tracks)
  {
    runSelectionWithPionTPC<true>(candidates, tracks);
  }

  PROCESS_SWITCH(
    HfCandidateSelectorLcToK0sP,
    processWithBayesPIDAndPionTPC,
    "Use Bayesian bachelor PID and TPC pion PID for K0S daughters",
    false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<HfCandidateSelectorLcToK0sP>(cfgc)};
}
