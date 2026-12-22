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

/// \file taskCorrelationDstarHadrons.cxx
/// \author Deependra Sharma <deependra.sharma@cern.ch>, IITB
/// \author Fabrizio Grosa <fabrizio.grosa@cern.ch>, CERN
/// \author Shyam Kumar <shyam.kumar@cern.ch>

/// \brief Task for correlation analysis of D* mesons with hadrons

#include "PWGHF/Core/SelectorCuts.h"
#include "PWGHF/HFC/DataModel/CorrelationTables.h"
#include "PWGHF/Utils/utilsAnalysis.h"

#include "Common/Core/RecoDecay.h"

#include <CCDB/CcdbApi.h>
#include <CommonConstants/MathConstants.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <TFile.h>
#include <TH1.h>
#include <TString.h>

#include <array>
#include <cstdint>
#include <map>
#include <numeric>
#include <string>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;

// string definitions, used for histogram axis labels
const TString stringPtD = "#it{p}_{T}^{D} (GeV/#it{c});";
const TString stringPtHadron = "#it{p}_{T}^{Hadron} (GeV/#it{c});";
const TString stringDeltaEta = "#it{#eta}^{Hadron}-#it{#eta}^{D};";
const TString stringDeltaPhi = "#it{#varphi}^{Hadron}-#it{#varphi}^{D} (rad);";
const TString stringDHadron = "D,Hadron candidates ";
const TString stringSignal = "signal region;";
const TString stringSideband = "sidebands;";
const TString stringPoolBin = "Pool Bin Number;";

const int nBinsPtCorrelation = 8;

const std::array<double, nBinsPtCorrelation + 1> binsPtCorrelationsDefault = {0., 2., 4., 6., 8., 12., 16., 24., 100.};
const auto vecBinsPtCorrelationsDefault = std::vector<double>{binsPtCorrelationsDefault.begin(), binsPtCorrelationsDefault.end()};

const std::array<double, nBinsPtCorrelation> signalRegionLefBoundDefault = {0.144, 0.144, 0.144, 0.144, 0.144, 0.144, 0.144, 0.144};
const auto vecSignalRegionLefBoundDefault = std::vector<double>{signalRegionLefBoundDefault.begin(), signalRegionLefBoundDefault.end()};

const std::array<double, nBinsPtCorrelation> signalRegionRightBoundDefault = {0.146, 0.146, 0.146, 0.146, 0.146, 0.146, 0.146, 0.146};
const auto vecSignalRegionRightBoundDefault = std::vector<double>{signalRegionRightBoundDefault.begin(), signalRegionRightBoundDefault.end()};

// const std::array<double, nBinsPtCorrelation> sidebandLeftOuterDefault = {1.7690, 1.7690, 1.7690, 1.7690, 1.7690, 1.7690, 1.7690, 1.7690};
// const auto vecSidebandLeftOuterDefault = std::vector<double>{sidebandLeftOuterDefault.begin(), sidebandLeftOuterDefault.end()};

// const std::array<double, nBinsPtCorrelation> sidebandLeftInnerDefault = {1.8250, 1.8250, 1.8250, 1.8250, 1.8250, 1.8250, 1.8250, 1.8250};
// const auto vecSidebandLeftInnerDefault = std::vector<double>{sidebandLeftInnerDefault.begin(), sidebandLeftInnerDefault.end()};

const std::array<double, nBinsPtCorrelation> sidebandRightInnerDefault = {0.147, 0.147, 0.147, 0.147, 0.147, 0.147, 0.147, 0.147};
const auto vecSidebandRightInnerDefault = std::vector<double>{sidebandRightInnerDefault.begin(), sidebandRightInnerDefault.end()};

const std::array<double, nBinsPtCorrelation> sidebandRightOuterDefault = {0.154, 0.154, 0.154, 0.154, 0.154, 0.154, 0.154, 0.154};
const auto vecSidebandRightOuterDefault = std::vector<double>{sidebandRightOuterDefault.begin(), sidebandRightOuterDefault.end()};

const int npTBinsEfficiency = o2::analysis::hf_cuts_dstar_to_d0_pi::NBinsPt;
const std::vector<double> vecEfficiencyDstarDefault(npTBinsEfficiency); // line # 76 in taskCorrelationDstarHadron.cxx; why (npTBinsEfficiency+1) ?

const int nPtBinsTrackEfficiency = o2::analysis::hf_cuts_single_track::NBinsPtTrack;
const std::vector<double> vecEfficiencyTracksDefault(nPtBinsTrackEfficiency);

// Dstar-Hadron correlation pair
struct HfTaskCorrelationDstarHadrons {

  Configurable<bool> applyEfficiency{"applyEfficiency", true, "Flag for applying efficiency weights"};
  Configurable<bool> useCcdbEfficiency{"useCcdbEfficiency", false, "Flag for using efficiency values from CCDB (if false, efficiency values must be provided via json files)"};
  Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "url of the ccdb repository"};
  Configurable<std::string> ccdbPathEfficiencyDstar{"ccdbPathEfficiencyDstar", "Users/d/desharma/HFC/Efficiency/Dstar", "path in ccdb for Dstar efficiency values"};
  Configurable<std::string> ccdbPathEfficiencyTracks{"ccdbPathEfficiencyTracks", "Users/d/desharma/HFC/Efficiency/Track", "path in ccdb for track efficiency values"};
  Configurable<int64_t> ccdbTimestamp{"ccdbTimestamp", -1, "timestamp for retrieving efficiency values from CCDB"};
  Configurable<std::string> efficiencyDstarFileName{"efficiencyDstarFileName", "efficiencyHFCDstar.root", "name of the efficiency file for Dstar"};
  Configurable<std::string> efficiencyTracksFileName{"efficiencyTracksFileName", "efficiencyHFCTrack.root", "name of the efficiency file for tracks"};
  Configurable<int> nEfficiencyHist{"nEfficiencyHist", 1, "if MB nEfficiencyHist = 1, if Centrality classes nEfficiencyHist = number of centrality classes (i.e. 10)"};

  // pT ranges for correlation plots: the default values are those embedded in hf_cuts_dplus_to_pi_k_pi (i.e. the mass pT bins), but can be redefined via json files
  Configurable<std::vector<double>> binsPtCorrelations{"binsPtCorrelations", std::vector<double>{vecBinsPtCorrelationsDefault}, "pT bin limits for correlation plots"};

  // efficiency configurables for candidate Dstar
  Configurable<std::vector<double>> binsPtEfficiency{"binsPtEfficiency", std::vector<double>{o2::analysis::hf_cuts_dstar_to_d0_pi::vecBinsPt}, "pT bin limits for efficiency"};
  Configurable<std::vector<double>> efficiencyDstar{"efficiencyDstar", std::vector<double>{vecEfficiencyDstarDefault}, "efficiency values for Dstar vs pT bin"};

  // efficiency configurables for associated tracks
  Configurable<std::vector<double>> binsPtEfficiencyTracks{"binsPtEfficiencyTracks", std::vector<double>{o2::analysis::hf_cuts_single_track::vecBinsPtTrack}, "pT bin limits for track efficiency"};
  Configurable<std::vector<double>> efficiencyTracks{"efficiencyTracks", std::vector<double>{vecEfficiencyTracksDefault}, "efficiency values for tracks vs pT bin"};

  Configurable<std::vector<double>> signalRegionLefBound{"signalRegionLefBound", std::vector<double>{vecSignalRegionLefBoundDefault}, "left boundary of signal region vs pT"};
  Configurable<std::vector<double>> signalRegionRightBound{"signalRegionRightBound", std::vector<double>{vecSignalRegionRightBoundDefault}, "right boundary of signal region vs pT"};
  // Configurable<std::vector<double>> leftSidebandOuterBoundary{"leftSidebandOuterBoundary", std::vector<double>{vecSidebandLeftOuterDefault}, "left sideband outer boundary vs pT"};
  // Configurable<std::vector<double>> leftSidebandInnerBoundary{"leftSidebandInnerBoundary", std::vector<double>{vecSidebandLeftInnerDefault}, "left sideband inner boundary vs pT"};
  Configurable<std::vector<double>> rightSidebandOuterBoundary{"rightSidebandOuterBoundary", std::vector<double>{vecSidebandRightOuterDefault}, "right sideband outer baoundary vs pT"};
  Configurable<std::vector<double>> rightSidebandInnerBoundary{"rightSidebandInnerBoundary", std::vector<double>{vecSidebandRightInnerDefault}, "right sideband inner boundary"};
  Configurable<int> nBinsDeltaPhi{"nBinsDeltaPhi", 64, "number of bins in delta phi axis"};

  o2::ccdb::CcdbApi ccdbApi;
  std::vector<TH1*> vecHistEfficiencyDstar;
  std::vector<TH1*> vecHistEfficiencyTracks;

  using DstarHadronPairWMcRec = soa::Join<aod::DstarHadronPair, aod::DstarHadronPairMcRec>;

  ConfigurableAxis deltaEtaBinEdges{"deltaEtaBinEdges", {40, -2., 2.}, " Delta Eta Bins of equal width"};
  ConfigurableAxis ptHadronBinsEdges{"ptHadronBinsEdges", {11, 0., 11.}, "pT Bins of equal width for Hadrons"};

  HistogramRegistry registry{"registry", {}, OutputObjHandlingPolicy::AnalysisObject, true, true};

  void init(InitContext&)
  {
    if (doprocessData && doprocessMcRec) {
      LOGP(fatal, "Both data and MC Rec processing cannot be enabled simultaneously.");
    }
    std::array<bool, 2> processes = {doprocessData, doprocessMcRec};
    if (std::accumulate(processes.begin(), processes.end(), 0) != 1) {
      LOGP(fatal, "One and only one process function must be enabled at a time.");
    }

    auto axisPtDstar = std::vector<double>(binsPtEfficiency);
    AxisSpec const axisSpecPtDstar = {axisPtDstar};
    AxisSpec const axisSpecDeltaPhi = {nBinsDeltaPhi, -o2::constants::math::PIHalf, 3. * o2::constants::math::PIHalf};
    AxisSpec const axisSpecDeltaEta = {deltaEtaBinEdges};
    AxisSpec const axisSpecPtHadron = {ptHadronBinsEdges};
    AxisSpec const axisSpecPoolBin = {9, 0., 9.};

    const std::string hCorrel2DVsPtSignalRegion = "hCorrel2DVsPtSignalRegion";
    const std::string hCorrel2DPtIntSignalRegion = "hCorrel2DPtIntSignalRegion";
    const std::string hDeltaEtaPtIntSignalRegion = "hDeltaEtaPtIntSignalRegion";
    const std::string hDeltaPhiPtIntSignalRegion = "hDeltaPhiPtIntSignalRegion";
    const std::string hCorrel2DVsPtSidebands = "hCorrel2DVsPtSidebands";
    const std::string hCorrel2DPtIntSidebands = "hCorrel2DPtIntSidebands";
    const std::string hDeltaEtaPtIntSidebands = "hDeltaEtaPtIntSidebands";
    const std::string hDeltaPhiPtIntSidebands = "hDeltaPhiPtIntSidebands";

    auto addCorrelationHistograms = [&](std::string const& prefix) {
      registry.add(prefix + hCorrel2DVsPtSignalRegion, (stringDHadron + stringSignal + stringDeltaPhi + stringDeltaEta + stringPtD + stringPtHadron + stringPoolBin + "entries").Data(), HistType::kTHnSparseD, {axisSpecDeltaPhi, axisSpecDeltaEta, axisSpecPtDstar, axisSpecPtHadron, axisSpecPoolBin}, true);
      registry.add(prefix + hCorrel2DPtIntSignalRegion, (stringDHadron + stringSignal + stringDeltaPhi + stringDeltaEta + "entries").Data(), HistType::kTH2D, {axisSpecDeltaPhi, axisSpecDeltaEta}, true);
      registry.add(prefix + hDeltaEtaPtIntSignalRegion, (stringDHadron + stringSignal + stringDeltaEta + "entries").Data(), HistType::kTH1D, {axisSpecDeltaEta}, true);
      registry.add(prefix + hDeltaPhiPtIntSignalRegion, (stringDHadron + stringSignal + stringDeltaPhi + "entries").Data(), HistType::kTH1D, {axisSpecDeltaPhi}, true);
      registry.add(prefix + hCorrel2DVsPtSidebands, (stringDHadron + stringSideband + stringDeltaPhi + stringDeltaEta + stringPtD + stringPtHadron + stringPoolBin + "entries").Data(), HistType::kTHnSparseD, {axisSpecDeltaPhi, axisSpecDeltaEta, axisSpecPtDstar, axisSpecPtHadron, axisSpecPoolBin}, true);
      registry.add(prefix + hCorrel2DPtIntSidebands, (stringDHadron + stringSideband + stringDeltaPhi + stringDeltaEta + "entries").Data(), HistType::kTH2D, {axisSpecDeltaPhi, axisSpecDeltaEta}, true);
      registry.add(prefix + hDeltaEtaPtIntSidebands, (stringDHadron + stringSideband + stringDeltaEta + "entries").Data(), HistType::kTH1D, {axisSpecDeltaEta}, true);
      registry.add(prefix + hDeltaPhiPtIntSidebands, (stringDHadron + stringSideband + stringDeltaPhi + "entries").Data(), HistType::kTH1D, {axisSpecDeltaPhi}, true);
    };

    addCorrelationHistograms("");

    if (doprocessMcRec) {
      const std::string promptPrefix = "MC/Prompt/";
      const std::string nonPromptPrefix = "MC/NonPrompt/";

      addCorrelationHistograms(promptPrefix);
      addCorrelationHistograms(nonPromptPrefix);
    }

    if (applyEfficiency && useCcdbEfficiency) {
      ccdbApi.init(ccdbUrl);
      std::map<std::string, std::string> const metadata;
      bool const isEfficiencyDstarfileAvailable = ccdbApi.retrieveBlob(ccdbPathEfficiencyDstar, ".", metadata, ccdbTimestamp, false, efficiencyDstarFileName);
      if (!isEfficiencyDstarfileAvailable) {
        LOGF(fatal, "Failed to retrieve efficiency file for Dstar from CCDB");
      }
      bool const isEfficiencyTracksfileAvailable = ccdbApi.retrieveBlob(ccdbPathEfficiencyTracks, ".", metadata, ccdbTimestamp, false, efficiencyTracksFileName);
      if (!isEfficiencyTracksfileAvailable) {
        LOGF(fatal, "Failed to retrieve efficiency file for tracks from CCDB");
      }

      TFile* efficiencyDstarRootFile = TFile::Open(efficiencyDstarFileName.value.c_str(), "READ");
      if (!efficiencyDstarRootFile || efficiencyDstarRootFile->IsZombie()) {
        LOGF(fatal, "Failed to open efficiency file for Dstar");
      }

      TFile* efficiencyTracksRootFile = TFile::Open(efficiencyTracksFileName.value.c_str(), "READ");
      if (!efficiencyTracksRootFile || efficiencyTracksRootFile->IsZombie()) {
        LOGF(fatal, "Failed to open efficiency file for tracks");
      }

      vecHistEfficiencyDstar.resize(nEfficiencyHist);
      vecHistEfficiencyTracks.resize(nEfficiencyHist);

      for (int iHist = 0; iHist < nEfficiencyHist; iHist++) {
        vecHistEfficiencyDstar[iHist] = dynamic_cast<TH1*>(efficiencyDstarRootFile->Get(Form("hEfficiencyDstar_%d", iHist)));
        if (!vecHistEfficiencyDstar[iHist]) {
          LOGF(fatal, "Failed to retrieve Dstar efficiency histogram hEfficiencyDstar_%d from file", iHist);
        }

        vecHistEfficiencyTracks[iHist] = dynamic_cast<TH1*>(efficiencyTracksRootFile->Get(Form("hEfficiencyTracks_%d", iHist)));
        if (!vecHistEfficiencyTracks[iHist]) {
          LOGF(fatal, "Failed to retrieve track efficiency histogram hEfficiencyTracks_%d from file", iHist);
        }
        vecHistEfficiencyDstar[iHist]->SetDirectory(nullptr);
        vecHistEfficiencyTracks[iHist]->SetDirectory(nullptr);
      }

      efficiencyDstarRootFile->Close();
      efficiencyTracksRootFile->Close();
      delete efficiencyDstarRootFile;
      delete efficiencyTracksRootFile;
    }
  }

  template <bool isMC, typename pairTableType>
  void runPairTask(pairTableType const& dstarHPairs)
  {
    for (const auto& dstarHPair : dstarHPairs) {
      float const deltaPhi = dstarHPair.deltaPhi();
      float const deltaEta = dstarHPair.deltaEta();
      float const ptDstar = dstarHPair.ptDstar();
      float const ptTrack = dstarHPair.ptTrack();
      int const poolBin = dstarHPair.poolBin();
      float const deltaM = dstarHPair.deltaM();

      int const effBinPtDstar = o2::analysis::findBin(binsPtEfficiency, ptDstar);
      // LOG(info) << "efficiency index " << effBinPtDstar;
      int const corrBinPtDstar = o2::analysis::findBin(binsPtCorrelations, ptDstar);
      // LOG(info) << "correlation index " << corrBinPtDstar;

      int const effBinPtTrack = o2::analysis::findBin(binsPtEfficiencyTracks, ptTrack);
      // LOG(info) << "track efficiency index " << effBinPtTrack;

      // reject candidate if outside pT ranges of interst
      if (corrBinPtDstar < 0 || effBinPtDstar < 0) {
        continue;
      }
      // Why the follwing condition in Dplus task?
      // if (ptTrack > 10.0) {
      //   ptTrack = 10.5;
      // }
      float netEfficiencyWeight = 1.0, efficiencyWeightDstar = 1.0, efficiencyWeightTracks = 1.0;

      if (applyEfficiency && !useCcdbEfficiency) {
        efficiencyWeightDstar = efficiencyDstar->at(effBinPtDstar);
        efficiencyWeightTracks = efficiencyTracks->at(effBinPtTrack);
        netEfficiencyWeight = 1.0 / (efficiencyWeightDstar * efficiencyWeightTracks);
      } else if (applyEfficiency && useCcdbEfficiency && nEfficiencyHist == 1) {
        float const ptEffLowEdgeDstar = vecHistEfficiencyDstar[0]->GetXaxis()->GetBinLowEdge(1);
        if (ptDstar <= ptEffLowEdgeDstar) { // pT of current dstar candidate is lower than the lower edge of the pT axis
          efficiencyWeightDstar = vecHistEfficiencyDstar[0]->GetBinContent(1);
        } else {
          efficiencyWeightDstar = vecHistEfficiencyDstar[0]->GetBinContent(vecHistEfficiencyDstar[0]->GetXaxis()->FindBin(ptDstar));
          if (efficiencyWeightDstar == 0.f) {
            LOGF(fatal, "Dstar efficiency weight can't be zero.");
          }
        }
        float const ptEffLowEdgeTrack = vecHistEfficiencyTracks[0]->GetBinLowEdge(1);
        if (ptTrack <= ptEffLowEdgeTrack) { // pT of current track is lower than the lower edge of the pT axis
          efficiencyWeightTracks = vecHistEfficiencyTracks[0]->GetBinContent(1);
        } else {
          efficiencyWeightTracks = vecHistEfficiencyTracks[0]->GetBinContent(vecHistEfficiencyTracks[0]->GetXaxis()->FindBin(ptTrack));
          if (efficiencyWeightTracks == 0.f) {
            LOGF(fatal, "track efficiency weight can't be zero");
          }
        }
        netEfficiencyWeight = 1.0 / (efficiencyWeightDstar * efficiencyWeightTracks);
      } else if (applyEfficiency && useCcdbEfficiency && nEfficiencyHist > 1) {
        // to do
        LOGF(fatal, "Using CCDB efficiency with more than 1 histogram is not implemented yet");
      }

      // check if correlation entry belongs to signal region, sidebands or is outside both, and fill correlation plots
      if (deltaM > signalRegionLefBound->at(corrBinPtDstar) && deltaM < signalRegionRightBound->at(corrBinPtDstar)) {
        // in signal region
        registry.fill(HIST("hCorrel2DVsPtSignalRegion"), deltaPhi, deltaEta, ptDstar, ptTrack, poolBin, netEfficiencyWeight);
        registry.fill(HIST("hCorrel2DPtIntSignalRegion"), deltaPhi, deltaEta, netEfficiencyWeight);
        registry.fill(HIST("hDeltaEtaPtIntSignalRegion"), deltaEta, netEfficiencyWeight);
        registry.fill(HIST("hDeltaPhiPtIntSignalRegion"), deltaPhi, netEfficiencyWeight);
      } else if (/*(deltaM > leftSidebandOuterBoundary->at(corrBinPtDstar) && deltaM < leftSidebandInnerBoundary->at(corrBinPtDstar)) ||*/ (deltaM > rightSidebandInnerBoundary->at(corrBinPtDstar) && deltaM < rightSidebandOuterBoundary->at(corrBinPtDstar))) {
        registry.fill(HIST("hCorrel2DVsPtSidebands"), deltaPhi, deltaEta, ptDstar, ptTrack, poolBin, netEfficiencyWeight);
        registry.fill(HIST("hCorrel2DPtIntSidebands"), deltaPhi, deltaEta, netEfficiencyWeight);
        registry.fill(HIST("hDeltaEtaPtIntSidebands"), deltaEta, netEfficiencyWeight);
        registry.fill(HIST("hDeltaPhiPtIntSidebands"), deltaPhi, netEfficiencyWeight);
      }

      if constexpr (isMC) {
        // Implement MC-specific correlation plots here

        // Check if the D* candidate is prompt in MC reconstruction
        if (dstarHPair.originMcRec() == RecoDecay::OriginType::Prompt) {
          if (deltaM > signalRegionLefBound->at(corrBinPtDstar) && deltaM < signalRegionRightBound->at(corrBinPtDstar)) {
            // in signal region
            registry.fill(HIST("MC/Prompt/hCorrel2DVsPtSignalRegion"), deltaPhi, deltaEta, ptDstar, ptTrack, poolBin, netEfficiencyWeight);
            registry.fill(HIST("MC/Prompt/hCorrel2DPtIntSignalRegion"), deltaPhi, deltaEta, netEfficiencyWeight);
            registry.fill(HIST("MC/Prompt/hDeltaEtaPtIntSignalRegion"), deltaEta, netEfficiencyWeight);
            registry.fill(HIST("MC/Prompt/hDeltaPhiPtIntSignalRegion"), deltaPhi, netEfficiencyWeight);
          } else if (/*(deltaM > leftSidebandOuterBoundary->at(corrBinPtDstar) && deltaM < leftSidebandInnerBoundary->at(corrBinPtDstar)) ||*/ (deltaM > rightSidebandInnerBoundary->at(corrBinPtDstar) && deltaM < rightSidebandOuterBoundary->at(corrBinPtDstar))) {
            registry.fill(HIST("MC/Prompt/hCorrel2DVsPtSidebands"), deltaPhi, deltaEta, ptDstar, ptTrack, poolBin, netEfficiencyWeight);
            registry.fill(HIST("MC/Prompt/hCorrel2DPtIntSidebands"), deltaPhi, deltaEta, netEfficiencyWeight);
            registry.fill(HIST("MC/Prompt/hDeltaEtaPtIntSidebands"), deltaEta, netEfficiencyWeight);
            registry.fill(HIST("MC/Prompt/hDeltaPhiPtIntSidebands"), deltaPhi, netEfficiencyWeight);
          }
        } else if (dstarHPair.originMcRec() == RecoDecay::OriginType::NonPrompt) {
          if (deltaM > signalRegionLefBound->at(corrBinPtDstar) && deltaM < signalRegionRightBound->at(corrBinPtDstar)) {
            // in signal region
            registry.fill(HIST("MC/NonPrompt/hCorrel2DVsPtSignalRegion"), deltaPhi, deltaEta, ptDstar, ptTrack, poolBin, netEfficiencyWeight);
            registry.fill(HIST("MC/NonPrompt/hCorrel2DPtIntSignalRegion"), deltaPhi, deltaEta, netEfficiencyWeight);
            registry.fill(HIST("MC/NonPrompt/hDeltaEtaPtIntSignalRegion"), deltaEta, netEfficiencyWeight);
            registry.fill(HIST("MC/NonPrompt/hDeltaPhiPtIntSignalRegion"), deltaPhi, netEfficiencyWeight);
          } else if (/*(deltaM > leftSidebandOuterBoundary->at(corrBinPtDstar) && deltaM < leftSidebandInnerBoundary->at(corrBinPtDstar)) ||*/ (deltaM > rightSidebandInnerBoundary->at(corrBinPtDstar) && deltaM < rightSidebandOuterBoundary->at(corrBinPtDstar))) {
            registry.fill(HIST("MC/NonPrompt/hCorrel2DVsPtSidebands"), deltaPhi, deltaEta, ptDstar, ptTrack, poolBin, netEfficiencyWeight);
            registry.fill(HIST("MC/NonPrompt/hCorrel2DPtIntSidebands"), deltaPhi, deltaEta, netEfficiencyWeight);
            registry.fill(HIST("MC/NonPrompt/hDeltaEtaPtIntSidebands"), deltaEta, netEfficiencyWeight);
            registry.fill(HIST("MC/NonPrompt/hDeltaPhiPtIntSidebands"), deltaPhi, netEfficiencyWeight);
          }
        }
      } // end of isMC

    } // end of loop over DstarHadron pairs
  } // end of runPairTask function

  void processData(aod::DstarHadronPair const& dstarHPairs)
  {
    // Implement the processing of DstarHadronPair data here
    runPairTask<false>(dstarHPairs);
  }
  PROCESS_SWITCH(HfTaskCorrelationDstarHadrons, processData, " process data only", true);

  void processMcRec(DstarHadronPairWMcRec const& dstarHadronPairsWMcRec)
  {
    // Implement the processing of DstarHadronPair with MC Rec information here
    runPairTask<true>(dstarHadronPairsWMcRec);
  }
  PROCESS_SWITCH(HfTaskCorrelationDstarHadrons, processMcRec, " process MC Rec only", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& context)
{
  return WorkflowSpec{adaptAnalysisTask<HfTaskCorrelationDstarHadrons>(context)};
}
