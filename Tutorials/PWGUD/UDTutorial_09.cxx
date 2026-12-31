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

/// \file UDTutorial_09.cxx
/// \brief Plot coherent pion-pair candidates and check vetoes with UDBCs.
///
/// \author Evgeny Kryshen (JINR)

#include "PWGUD/DataModel/UDLumi.h"
#include "PWGUD/DataModel/UDTables.h"

#include "Common/CCDB/RCTSelectionFlags.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/LHCConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <CommonDataFormat/TimeStamp.h>
#include <DataFormatsParameters/AggregatedRunInfo.h>
#include <DataFormatsParameters/GRPLHCIFData.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/runDataProcessing.h>
#include <ReconstructionDataFormats/Vertex.h>

#include <Math/Vector4D.h>
#include <TH1.h>
#include <TH3.h>
#include <TNamed.h>

#include <algorithm>
#include <array>
#include <bitset>
#include <cmath>
#include <cstdint>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

using namespace o2;
using namespace o2::framework;

struct UDTutorial09 { // o2-linter: disable=name/workflow-file (numbered tutorial filename convention)
  using Collisions = soa::Join<aod::UDCollisions, aod::SGCollisions, aod::UDCollisionSelExtras>;
  using Tracks = soa::Join<aod::UDTracks, aod::UDTracksPID, aod::UDTracksFlags, aod::UDTracksExtra>;
  Preslice<Tracks> tracksPerCollision = aod::udtrack::udCollisionId;
  Preslice<aod::UDBCs> bcsPerTFRow = aod::udbc::udTFId;

  Configurable<int> vetoRangeFV0A{"vetoRangeFV0A", -1, "FV0A symmetric veto half-window in BCs, negative disables"};
  Configurable<int> vetoRangeFT0A{"vetoRangeFT0A", 0, "FT0A symmetric veto half-window in BCs, negative disables"};
  Configurable<int> vetoRangeFT0C{"vetoRangeFT0C", 0, "FT0C symmetric veto half-window in BCs, negative disables"};
  Configurable<float> minAmpFV0A{"minAmpFV0A", 150.f, "Minimum in-time FV0A amplitude for the veto"};
  Configurable<float> minAmpFT0A{"minAmpFT0A", 150.f, "Minimum in-time FT0A amplitude for the veto"};
  Configurable<float> minAmpFT0C{"minAmpFT0C", 50.f, "Minimum in-time FT0C amplitude for the veto"};
  Configurable<float> maxOccupancy{"maxOccupancy", 1000.f, "Maximum collision occupancy, negative disables"};
  Configurable<std::string> rctList{"rctList", "CBT_hadronPID", "Named RCT selection, for example CBT_hadronPID. Empty disables list selection"};
  Configurable<bool> requireGoodZDC{"requireGoodZDC", false, "Reject TFs flagged with bad ZDC quality in the RCT"};
  Configurable<bool> requireNoTimeFrameBorder{"requireNoTimeFrameBorder", true, "Require the collision TF border selection flag"};
  Configurable<bool> requireNoITSROFrameBorder{"requireNoITSROFrameBorder", true, "Require the collision ITS ROF border selection flag"};
  Configurable<bool> requireNoCollInRofStrict{"requireNoCollInRofStrict", true, "Include the strict flag in the collision ROF pileup flag check"};
  Configurable<bool> requireNoCollInRofStandard{"requireNoCollInRofStandard", false, "Include the standard flag in the collision ROF pileup flag check"};
  Configurable<bool> requireGoodITSLayer3{"requireGoodITSLayer3", false, "Require good ITS layer 3 for selected collisions"};
  Configurable<bool> requireGoodITSLayer0123{"requireGoodITSLayer0123", false, "Require good ITS layers 0-3 for selected collisions"};
  Configurable<bool> requireGoodITSLayersAll{"requireGoodITSLayersAll", false, "Require all ITS layers to be good for selected collisions"};
  Configurable<bool> requireTOF{"requireTOF", true, "Require at least one TOF-matched vertex contributor"};
  Configurable<int> nPVContributors{"nPVContributors", 2, "Required number of primary vertex contributors"};
  Configurable<float> maxTPCNSigmaPi{"maxTPCNSigmaPi", 3.f, "Maximum absolute TPC pion n-sigma"};
  Configurable<float> maxITSChi2NCl{"maxITSChi2NCl", 36.f, "Maximum ITS chi-squared per cluster"};
  Configurable<float> maxTPCChi2NCl{"maxTPCChi2NCl", 4.f, "Maximum TPC chi-squared per cluster"};
  Configurable<int> minTPCNClsFound{"minTPCNClsFound", 70, "Minimum number of found TPC clusters"};
  Configurable<int> minTPCNClsCrossedRows{"minTPCNClsCrossedRows", 80, "Minimum number of crossed TPC rows"};
  Configurable<double> maxPairPt{"maxPairPt", 0.1, "Maximum pion-pair transverse momentum (GeV/c)"};
  Configurable<float> minMass{"minMass", 0.4f, "Minimum pion-pair invariant mass for yield histograms (GeV/c^2)"};
  Configurable<float> maxMass{"maxMass", 4.0f, "Maximum pion-pair invariant mass for yield histograms (GeV/c^2)"};
  Configurable<int> nBinsTF{"nBinsTF", 130, "Number of TF bins"};
  Configurable<int> maxTF{"maxTF", 13000000, "Upper TF axis edge relative to the start of each run"};
  HistogramRegistry registry{"registry", {}};
  Service<ccdb::BasicCCDBManager> ccdb{};
  int cachedRun = -1;
  uint64_t bcSOR = 0;
  uint64_t bcsPerTF = 0;
  double runCoordinate = 0.;
  static constexpr int NBCsPerOrbit = o2::constants::lhc::LHCMaxBunches;
  uint32_t rctRejectionMask = 0;
  std::bitset<NBCsPerOrbit> collidingBCs;

  void init(InitContext&)
  {
    if (!rctList.value.empty()) {
      const aod::rctsel::RCTFlagsChecker checker{rctList.value};
      if (!checker.any()) {
        throw std::invalid_argument("Unknown RCT list: " + rctList.value);
      }
      rctRejectionMask = static_cast<uint32_t>(checker.value());
    }

    if (requireGoodZDC) {
      const aod::rctsel::RCTFlagsChecker zdcChecker{aod::rctsel::kZDCBad};
      rctRejectionMask |= static_cast<uint32_t>(zdcChecker.value());
    }

    const AxisSpec runAxis{1, 0., 1., "Run number"};
    const AxisSpec tfAxis{nBinsTF, 0., static_cast<double>(maxTF.value), "TF since start of run"};
    const AxisSpec bcAxis{NBCsPerOrbit, -0.5, NBCsPerOrbit - 0.5, "BC in orbit"};
    const AxisSpec massAxis{200, 0., 4., "m_{#pi^{+}#pi^{-}} (GeV/#it{c}^{2})"};

    registry.add<TH3>("hStdYieldPassedRCT", "Pion pairs in standard ROFs after RCT, good-ITS and border selections", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hStdYieldPassedROFpileup", "Pion pairs in standard ROFs after ROF pileup", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hStdYieldPassedOccupancy", "Pion pairs in standard ROFs after ROF pileup and occupancy", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hStdYieldPassedFITvetoes", "Pion pairs in standard ROFs after ROF pileup, occupancy and FIT vetoes", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);

    registry.add<TH1>("hStdMPassedRCT", "Pion pairs in standard ROFs after RCT, good-ITS and border selections;;Counts", HistType::kTH1F, {massAxis});
    registry.add<TH1>("hStdMPassedROFpileup", "Pion pairs in standard ROFs after ROF pileup;;Counts", HistType::kTH1F, {massAxis});
    registry.add<TH1>("hStdMPassedOccupancy", "Pion pairs in standard ROFs after ROF pileup and occupancy;;Counts", HistType::kTH1F, {massAxis});
    registry.add<TH1>("hStdMPassedFITvetoes", "Pion pairs in standard ROFs after ROF pileup, occupancy and FIT vetoes;;Counts", HistType::kTH1F, {massAxis});

    registry.add<TH3>("hUpcYieldPassedRCT", "Pion pairs in UPC-mode ROFs after RCT, good-ITS and border selections", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hUpcYieldPassedROFpileup", "Pion pairs in UPC-mode ROFs after ROF pileup", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hUpcYieldPassedOccupancy", "Pion pairs in UPC-mode ROFs after ROF pileup and occupancy", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hUpcYieldPassedFITvetoes", "Pion pairs in UPC-mode ROFs after ROF pileup, occupancy and FIT vetoes", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);

    registry.add<TH1>("hUpcMPassedRCT", "Pion pairs in UPC-mode ROFs after RCT, good-ITS and border selections;;Counts", HistType::kTH1F, {massAxis});
    registry.add<TH1>("hUpcMPassedROFpileup", "Pion pairs in UPC-mode ROFs after ROF pileup;;Counts", HistType::kTH1F, {massAxis});
    registry.add<TH1>("hUpcMPassedOccupancy", "Pion pairs in UPC-mode ROFs after ROF pileup and occupancy;;Counts", HistType::kTH1F, {massAxis});
    registry.add<TH1>("hUpcMPassedFITvetoes", "Pion pairs in UPC-mode ROFs after ROF pileup, occupancy and FIT vetoes;;Counts", HistType::kTH1F, {massAxis});
  }

  void process(Collisions const& collisions, Tracks const& tracks, aod::UDTFs const& tfs, aod::UDBCs const& bcs)
  {
    LOGP(info, "Starting new DF. Total number of TFs = {}", tfs.size());

    if (collisions.size() == 0) {
      return;
    }

    LOGP(debug, "Update run info");
    const auto run = collisions.begin().runNumber();
    if (run != cachedRun) {
      const auto info = parameters::AggregatedRunInfo::buildAggregatedRunInfo(ccdb->instance(), run);
      bcSOR = static_cast<uint64_t>(info.orbitSOR) * NBCsPerOrbit;
      bcsPerTF = static_cast<uint64_t>(info.orbitsPerTF) * NBCsPerOrbit;
      collidingBCs = info.grpLHC->getBunchFilling().getBCPattern();
      auto* runAxis = registry.get<TH3>(HIST("hStdYieldPassedRCT"))->GetXaxis();
      const auto runLabel = std::to_string(run);
      runCoordinate = runAxis->GetBinCenter(runAxis->FindBin(runLabel.c_str()));
      registry.apply([&runLabel](const HistogramRegistry&, TNamed* object) {
        if (auto* histogram = dynamic_cast<TH3*>(object)) {
          histogram->GetXaxis()->FindBin(runLabel.c_str());
        }
      });
      cachedRun = run;
    }

    LOGP(debug, "Build map from TF ids to TF indices in tfs table");
    std::map<uint64_t, int64_t> mapTFs;
    for (const auto& tf : tfs) {
      if (tf.runNumber() == run) {
        mapTFs.emplace(tf.tfId(), tf.globalIndex());
      }
    }

    const std::array hModeYieldPassedRCT{registry.get<TH3>(HIST("hStdYieldPassedRCT")), registry.get<TH3>(HIST("hUpcYieldPassedRCT"))};
    const std::array hModeYieldPassedROFpileup{registry.get<TH3>(HIST("hStdYieldPassedROFpileup")), registry.get<TH3>(HIST("hUpcYieldPassedROFpileup"))};
    const std::array hModeYieldPassedOccupancy{registry.get<TH3>(HIST("hStdYieldPassedOccupancy")), registry.get<TH3>(HIST("hUpcYieldPassedOccupancy"))};
    const std::array hModeYieldPassedFITvetoes{registry.get<TH3>(HIST("hStdYieldPassedFITvetoes")), registry.get<TH3>(HIST("hUpcYieldPassedFITvetoes"))};

    const std::array hModeMPassedRCT{registry.get<TH1>(HIST("hStdMPassedRCT")), registry.get<TH1>(HIST("hUpcMPassedRCT"))};
    const std::array hModeMPassedROFpileup{registry.get<TH1>(HIST("hStdMPassedROFpileup")), registry.get<TH1>(HIST("hUpcMPassedROFpileup"))};
    const std::array hModeMPassedOccupancy{registry.get<TH1>(HIST("hStdMPassedOccupancy")), registry.get<TH1>(HIST("hUpcMPassedOccupancy"))};
    const std::array hModeMPassedFITvetoes{registry.get<TH1>(HIST("hStdMPassedFITvetoes")), registry.get<TH1>(HIST("hUpcMPassedFITvetoes"))};

    const auto maxVetoRange = std::max({vetoRangeFV0A.value, vetoRangeFT0A.value, vetoRangeFT0C.value});

    LOGP(debug, "Loop over double gap UD collisions");
    for (const auto& collision : collisions) {
      LOGP(debug, "Applying RCT, TF border, ROF border and good ITS layer selections");
      bool passesRCT = true;
      passesRCT &= (collision.rct_raw() & rctRejectionMask) == 0;
      passesRCT &= !requireGoodITSLayer3 || collision.selFlags_bit(aod::evsel::kIsGoodITSLayer3);
      passesRCT &= !requireGoodITSLayer0123 || collision.selFlags_bit(aod::evsel::kIsGoodITSLayer0123);
      passesRCT &= !requireGoodITSLayersAll || collision.selFlags_bit(aod::evsel::kIsGoodITSLayersAll);
      passesRCT &= !requireNoTimeFrameBorder || collision.selFlags_bit(aod::evsel::kNoTimeFrameBorder);
      passesRCT &= !requireNoITSROFrameBorder || collision.selFlags_bit(aod::evsel::kNoITSROFrameBorder);
      if (!passesRCT) {
        continue;
      }

      LOGP(debug, "Selecting double gap collisions with the required number of contributors");
      constexpr int DoubleGap = 2; // Gap-side convention in UDTables.h.
      if (!(collision.gapSide() == DoubleGap &&
            collision.numContrib() == nPVContributors &&
            (!requireTOF || collision.selFlags_bit(aod::evsel::kIsVertexTOFmatched)))) {
        continue;
      }

      LOGP(debug, "Loop over tracks");
      std::vector<ROOT::Math::PxPyPzMVector> pions;
      int chargeSum = 0;
      for (const auto& track : tracks.sliceBy(tracksPerCollision, collision.globalIndex())) {
        LOGP(debug, "Select tracks");
        if (!(track.isPVContributor() &&
              std::abs(track.tpcNSigmaPi()) < maxTPCNSigmaPi &&
              track.sign() != 0 &&
              track.itsChi2NCl() < maxITSChi2NCl &&
              track.tpcChi2NCl() < maxTPCChi2NCl &&
              track.tpcNClsFound() >= minTPCNClsFound &&
              track.tpcNClsCrossedRows() >= minTPCNClsCrossedRows)) {
          continue;
        }
        pions.emplace_back(track.px(), track.py(), track.pz(), o2::constants::physics::MassPionCharged);
        chargeSum += track.sign();
      }

      LOGP(debug, "Select unlike-sign pairs");
      if (pions.size() != 2 || chargeSum != 0) { // o2-linter: disable=magic-number (two pions)
        continue;
      }

      LOGP(debug, "Select coherent candidates");
      const auto pair = pions[0] + pions[1];
      if (!(pair.Pt() < maxPairPt)) {
        continue;
      }

      const double m = pair.M();
      const bool passesYieldMass = m >= minMass && m < maxMass;
      const auto globalBC = collision.globalBC();
      if (globalBC < bcSOR || bcsPerTF == 0) {
        LOGP(fatal, "Wrong globalBC");
        continue;
      }
      const auto bcInRun = globalBC - bcSOR;
      const auto tfId = bcInRun / bcsPerTF;
      const auto bcInOrbit = globalBC % NBCsPerOrbit;
      const auto bcInTF = bcInRun % bcsPerTF;
      const auto match = mapTFs.find(tfId);
      const bool upcMode = collision.flags() != 0u;

      if (passesYieldMass) {
        hModeYieldPassedRCT[upcMode]->Fill(runCoordinate, tfId, bcInOrbit);
      }
      hModeMPassedRCT[upcMode]->Fill(m);

      LOGP(debug, "Selecting collisions without ROF pileup");
      const bool passesROFpileup = (!requireNoCollInRofStrict || collision.selFlags_bit(aod::evsel::kNoCollInRofStrict)) &&
                                   (!requireNoCollInRofStandard || collision.selFlags_bit(aod::evsel::kNoCollInRofStandard));
      if (!passesROFpileup) {
        continue;
      }
      if (passesYieldMass) {
        hModeYieldPassedROFpileup[upcMode]->Fill(runCoordinate, tfId, bcInOrbit);
      }
      hModeMPassedROFpileup[upcMode]->Fill(m);

      LOGP(debug, "Rejecting collisions taken at high-occupancy");
      if (maxOccupancy >= 0.f && collision.occupancyInTime() > maxOccupancy) {
        continue;
      }
      if (passesYieldMass) {
        hModeYieldPassedOccupancy[upcMode]->Fill(runCoordinate, tfId, bcInOrbit);
      }
      hModeMPassedOccupancy[upcMode]->Fill(m);

      LOGP(debug, "Search for compatible UDTF");
      if (match == mapTFs.end()) {
        continue;
      }

      const auto bcrange = bcs.sliceBy(bcsPerTFRow, match->second);

      LOGP(debug, "Apply detector-specific FIT vetoes around globalBC");
      bool vetoed = false;
      for (const auto& bc : bcrange) {
        const auto deltaBC = static_cast<int64_t>(bc.bcInTF()) - static_cast<int64_t>(bcInTF);
        if (deltaBC < -static_cast<int64_t>(maxVetoRange)) {
          continue;
        }
        if (deltaBC > maxVetoRange) {
          break;
        }
        const auto distance = std::abs(deltaBC);
        const bool vetoFV0A = distance <= vetoRangeFV0A && bc.sumAmpFV0A() >= minAmpFV0A;
        const bool vetoFT0A = distance <= vetoRangeFT0A && bc.sumAmpFT0A() >= minAmpFT0A;
        const bool vetoFT0C = distance <= vetoRangeFT0C && bc.sumAmpFT0C() >= minAmpFT0C;
        vetoed = vetoFV0A || vetoFT0A || vetoFT0C;
        if (vetoed) {
          break;
        }
      }
      if (vetoed) {
        continue;
      }

      if (passesYieldMass) {
        hModeYieldPassedFITvetoes[upcMode]->Fill(runCoordinate, tfId, bcInOrbit);
      }
      hModeMPassedFITvetoes[upcMode]->Fill(m);
    }
  }
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<UDTutorial09>(cfgc, TaskName{"udtutorial09"})}; // o2-linter: disable=name/o2-task (preserve the device name used by existing configs)
}
