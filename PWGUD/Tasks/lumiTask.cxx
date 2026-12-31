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

/// \file lumiTask.cxx
/// \brief Counts TVX, TCE, VCH, ZNC and ZED in colliding BCs before and after
///        RCT, ITS layer quality and border selections, separately for
///        standard and UPC-mode ITS readout frames.
///        Uses colliding BCs that pass those selections as unbiased trials
///        and records cumulative pass counts after ROF pileup, occupancy
///        and FIT vetoes with configurable BC windows.
/// \author Evgeny Kryshen (JINR)

#include "PWGUD/DataModel/UDLumi.h"

#include "Common/CCDB/RCTSelectionFlags.h"
#include "Common/Tools/EventSelectionModule.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/LHCConstants.h>
#include <DataFormatsParameters/AggregatedRunInfo.h>
#include <DataFormatsParameters/GRPLHCIFData.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/runDataProcessing.h>

#include <TH1.h>
#include <TH3.h>
#include <TNamed.h>

#include <Rtypes.h>

#include <algorithm>
#include <array>
#include <bitset>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

using namespace o2;
using namespace o2::framework;

struct LumiTask {
  static constexpr int BCsPerOrbit = constants::lhc::LHCMaxBunches;
  static constexpr int OccupancyPastBCs = 1600;   // 40 us
  static constexpr int OccupancyFutureBCs = 4000; // 100 us

  Configurable<int> vetoRangeFV0A{"vetoRangeFV0A", -1, "FV0A symmetric veto half-window in BCs, negative disables"};
  Configurable<int> vetoRangeFT0A{"vetoRangeFT0A", 0, "FT0A symmetric veto half-window in BCs, negative disables"};
  Configurable<int> vetoRangeFT0C{"vetoRangeFT0C", 0, "FT0C symmetric veto half-window in BCs, negative disables"};
  Configurable<float> minAmpFV0A{"minAmpFV0A", 150.f, "Minimum in-time FV0A amplitude for the veto"};
  Configurable<float> minAmpFT0A{"minAmpFT0A", 150.f, "Minimum in-time FT0A amplitude for the veto"};
  Configurable<float> minAmpFT0C{"minAmpFT0C", 50.f, "Minimum in-time FT0C amplitude for the veto"};
  Configurable<float> maxOccupancy{"maxOccupancy", 1000.f, "Maximum weighted proxy-track occupancy for veto trials, negative disables"};
  Configurable<std::string> rctList{"rctList", "CBT_hadronPID", "Named RCT selection, for example CBT_hadronPID. Empty disables list selection"};
  Configurable<bool> requireGoodZDC{"requireGoodZDC", true, "Reject TFs flagged with bad ZDC quality in the RCT"};
  Configurable<bool> requireNoTimeFrameBorder{"requireNoTimeFrameBorder", true, "Apply the configured TF border margins"};
  Configurable<bool> requireNoITSROFrameBorder{"requireNoITSROFrameBorder", true, "Apply the configured ITS ROF border margins"};
  Configurable<int> maxContribInROF{"maxContribInROF", 2, "Alternative ROF pileup pass based on the sum of proxy tracks, negative disables"};
  Configurable<bool> requireNoCollInRofStrict{"requireNoCollInRofStrict", false, "Include the strict flag in the unbiased ROF pileup flag check"};
  Configurable<bool> requireNoCollInRofStandard{"requireNoCollInRofStandard", false, "Include the standard flag in the unbiased ROF pileup flag check"};
  Configurable<bool> requireGoodITSLayer3{"requireGoodITSLayer3", false, "Require good ITS layer 3 for luminosity counts and veto trials"};
  Configurable<bool> requireGoodITSLayer0123{"requireGoodITSLayer0123", false, "Require good ITS layers 0-3 for luminosity counts and veto trials"};
  Configurable<bool> requireGoodITSLayersAll{"requireGoodITSLayersAll", false, "Require all ITS layers to be good for luminosity counts and veto trials"};
  Configurable<int> tfStartBorderMargin{"tfStartBorderMargin", 300, "TF start margin in BCs, negative disables"};
  Configurable<int> tfEndBorderMargin{"tfEndBorderMargin", 4000, "TF end margin in BCs, negative disables"};
  Configurable<int> itsRofStartBorderMargin{"itsRofStartBorderMargin", 10, "ITS ROF start margin in BCs, negative disables"};
  Configurable<int> itsRofEndBorderMargin{"itsRofEndBorderMargin", 20, "ITS ROF end margin in BCs, negative disables"};
  Configurable<int> nBinsTF{"nBinsTF", 130, "Number of TF bins"};
  Configurable<int> maxTF{"maxTF", 13000000, "Upper TF axis edge relative to the start of each run"};

  Service<o2::ccdb::BasicCCDBManager> ccdb{};
  HistogramRegistry registry{"registry", {}};

  Preslice<aod::UDBCs> bcsPerUDTF = aod::udbc::udTFId;

  int cachedRun = -1;
  uint32_t rctRejectionMask = 0;
  double runCoordinate = 0.;
  std::bitset<BCsPerOrbit> collidingBCs;
  int32_t bcsPerTF = 0;
  std::array<float, OccupancyPastBCs + OccupancyFutureBCs + 1> occupancyWeights{};

  void init(InitContext const&)
  {
    ccdb->setLocalObjectValidityChecking();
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
    const AxisSpec bcAxis{BCsPerOrbit, -0.5, BCsPerOrbit - 0.5, "BC in orbit"};
    registry.add<TH3>("hStdTVX", "TVX counts in standard ROFs at colliding BCs", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hStdTCE", "TCE counts in standard ROFs at colliding BCs", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hStdVCH", "VCH counts in standard ROFs at colliding BCs", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hStdZNC", "ZNC counts in standard ROFs at colliding BCs", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hStdZED", "ZED counts in standard ROFs at colliding BCs", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hUpcTVX", "TVX counts in UPC-mode ROFs at colliding BCs", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hUpcTCE", "TCE counts in UPC-mode ROFs at colliding BCs", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hUpcVCH", "VCH counts in UPC-mode ROFs at colliding BCs", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hUpcZNC", "ZNC counts in UPC-mode ROFs at colliding BCs", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hUpcZED", "ZED counts in UPC-mode ROFs at colliding BCs", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hStdTVXRCT", "TVX counts in standard ROFs after RCT, good-ITS and border selections", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hStdTCERCT", "TCE counts in standard ROFs after RCT, good-ITS and border selections", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hStdVCHRCT", "VCH counts in standard ROFs after RCT, good-ITS and border selections", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hStdZNCRCT", "ZNC counts in standard ROFs after RCT, good-ITS and border selections", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hStdZEDRCT", "ZED counts in standard ROFs after RCT, good-ITS and border selections", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hUpcTVXRCT", "TVX counts in UPC-mode ROFs after RCT, good-ITS and border selections", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hUpcTCERCT", "TCE counts in UPC-mode ROFs after RCT, good-ITS and border selections", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hUpcVCHRCT", "VCH counts in UPC-mode ROFs after RCT, good-ITS and border selections", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hUpcZNCRCT", "ZNC counts in UPC-mode ROFs after RCT, good-ITS and border selections", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hUpcZEDRCT", "ZED counts in UPC-mode ROFs after RCT, good-ITS and border selections", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hStdBCs", "Colliding BCs in standard ROFs", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hUpcBCs", "Colliding BCs in UPC-mode ROFs", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hStdBCsPassedRCT", "Colliding BCs in standard ROFs after RCT, good-ITS and border selections", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hUpcBCsPassedRCT", "Colliding BCs in UPC-mode ROFs after RCT, good-ITS and border selections", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hStdBCsPassedROFpileup", "Colliding BCs in standard ROFs passing the ROF pileup stage", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hStdBCsPassedOccupancy", "Colliding BCs in standard ROFs passing the ROF pileup and occupancy stages", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hStdBCsPassedFITvetoes", "Colliding BCs in standard ROFs passing the ROF pileup, occupancy and FIT veto stages", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hUpcBCsPassedROFpileup", "Colliding BCs in UPC-mode ROFs passing the ROF pileup stage", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hUpcBCsPassedOccupancy", "Colliding BCs in UPC-mode ROFs passing the ROF pileup and occupancy stages", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);
    registry.add<TH3>("hUpcBCsPassedFITvetoes", "Colliding BCs in UPC-mode ROFs passing the ROF pileup, occupancy and FIT veto stages", HistType::kTH3D, {runAxis, tfAxis, bcAxis})->SetCanExtend(TH1::kXaxis);

    if (maxOccupancy >= 0.f) {
      for (int delta = -OccupancyPastBCs; delta <= OccupancyFutureBCs; ++delta) {
        occupancyWeights[delta + OccupancyPastBCs] = common::eventselection::OccupancyCalculator::calcWeightForOccupancy(delta * constants::lhc::LHCBunchSpacingMUS);
      }
    }
  }

  void updateRun(int run)
  {
    if (cachedRun == run) {
      return;
    }
    const auto info = parameters::AggregatedRunInfo::buildAggregatedRunInfo(ccdb->instance(), run);
    const auto nOrbits = info.orbitsPerTF;
    collidingBCs = info.grpLHC->getBunchFilling().getBCPattern();
    bcsPerTF = nOrbits * BCsPerOrbit;

    const auto runLabel = std::to_string(run);
    auto* runAxis = registry.get<TH3>(HIST("hStdTVX"))->GetXaxis();
    runCoordinate = runAxis->GetBinCenter(runAxis->FindBin(runLabel.c_str()));
    registry.apply([&runLabel](const HistogramRegistry&, TNamed* object) {
      if (auto* histogram = dynamic_cast<TH3*>(object)) {
        histogram->GetXaxis()->FindBin(runLabel.c_str());
      }
    });
    cachedRun = run;
  }

  void process(aod::UDBCs const& udbcs, aod::UDTFs const& udtfs)
  {
    if (udtfs.size() == 0) {
      return;
    }
    updateRun(udtfs.begin().runNumber());

    const std::array hModeBCs{registry.get<TH3>(HIST("hStdBCs")), registry.get<TH3>(HIST("hUpcBCs"))};
    const std::array hModeTVX{registry.get<TH3>(HIST("hStdTVX")), registry.get<TH3>(HIST("hUpcTVX"))};
    const std::array hModeTCE{registry.get<TH3>(HIST("hStdTCE")), registry.get<TH3>(HIST("hUpcTCE"))};
    const std::array hModeVCH{registry.get<TH3>(HIST("hStdVCH")), registry.get<TH3>(HIST("hUpcVCH"))};
    const std::array hModeZNC{registry.get<TH3>(HIST("hStdZNC")), registry.get<TH3>(HIST("hUpcZNC"))};
    const std::array hModeZED{registry.get<TH3>(HIST("hStdZED")), registry.get<TH3>(HIST("hUpcZED"))};
    const std::array hModeTVXRCT{registry.get<TH3>(HIST("hStdTVXRCT")), registry.get<TH3>(HIST("hUpcTVXRCT"))};
    const std::array hModeTCERCT{registry.get<TH3>(HIST("hStdTCERCT")), registry.get<TH3>(HIST("hUpcTCERCT"))};
    const std::array hModeVCHRCT{registry.get<TH3>(HIST("hStdVCHRCT")), registry.get<TH3>(HIST("hUpcVCHRCT"))};
    const std::array hModeZNCRCT{registry.get<TH3>(HIST("hStdZNCRCT")), registry.get<TH3>(HIST("hUpcZNCRCT"))};
    const std::array hModeZEDRCT{registry.get<TH3>(HIST("hStdZEDRCT")), registry.get<TH3>(HIST("hUpcZEDRCT"))};
    const std::array hModeBCsPassedRCT{registry.get<TH3>(HIST("hStdBCsPassedRCT")), registry.get<TH3>(HIST("hUpcBCsPassedRCT"))};
    const std::array hModeBCsPassedROFpileup{registry.get<TH3>(HIST("hStdBCsPassedROFpileup")), registry.get<TH3>(HIST("hUpcBCsPassedROFpileup"))};
    const std::array hModeBCsPassedOccupancy{registry.get<TH3>(HIST("hStdBCsPassedOccupancy")), registry.get<TH3>(HIST("hUpcBCsPassedOccupancy"))};
    const std::array hModeBCsPassedFITvetoes{registry.get<TH3>(HIST("hStdBCsPassedFITvetoes")), registry.get<TH3>(HIST("hUpcBCsPassedFITvetoes"))};

    LOGP(debug, "Build the mask of good BCs in TF after TF border and ITS ROF border cuts");
    const auto rofLength = udtfs.begin().rofLength();
    const auto rofOffset = udtfs.begin().rofOffset();
    const auto getRofId = [rofLength, rofOffset](int64_t bcInTF) {
      return (bcInTF + rofLength - rofOffset) / rofLength;
    };
    std::vector<bool> vNoBorders(bcsPerTF);
    for (int64_t bcInTF = 0; bcInTF < bcsPerTF; ++bcInTF) {
      const auto bcInROF = (bcInTF + rofLength - rofOffset) % rofLength;
      const bool passesTFBorder = !requireNoTimeFrameBorder || (bcInTF > tfStartBorderMargin && bcInTF < bcsPerTF - tfEndBorderMargin);
      const bool passesROFBorder = !requireNoITSROFrameBorder || (bcInROF > itsRofStartBorderMargin && bcInROF < rofLength - itsRofEndBorderMargin);
      vNoBorders[bcInTF] = passesTFBorder && passesROFBorder;
    }

    const auto nRofsPerTF = getRofId(bcsPerTF - 1) + 1;
    std::vector<bool> vGoodITS(nRofsPerTF);
    std::vector<bool> vUpcMode(nRofsPerTF);
    std::vector<bool> vNoROFpileup(nRofsPerTF);
    std::vector<int64_t> vNContribInROF(nRofsPerTF);
    std::vector<float> vOccupancy(bcsPerTF);
    struct DetectorVeto {
      int64_t range = -1;
      float threshold = 0.f;
      std::vector<uint32_t> hits{};
      std::size_t next = 0;

      void reset()
      {
        hits.clear();
        next = 0;
      }

      void addHit(uint32_t bcInTF, float amplitude)
      {
        if (range >= 0 && amplitude >= threshold) {
          hits.push_back(bcInTF);
        }
      }

      void sortHits()
      {
        if (!std::is_sorted(hits.begin(), hits.end())) {
          std::sort(hits.begin(), hits.end());
        }
      }

      bool vetoes(int64_t bcInTF)
      {
        while (next < hits.size() && hits[next] + range < bcInTF) {
          ++next;
        }
        return next < hits.size() && hits[next] <= bcInTF + range;
      }
    };

    DetectorVeto fv0aVeto{vetoRangeFV0A.value, minAmpFV0A.value};
    DetectorVeto ft0aVeto{vetoRangeFT0A.value, minAmpFT0A.value};
    DetectorVeto ft0cVeto{vetoRangeFT0C.value, minAmpFT0C.value};

    LOGP(debug, "Loop over TFs");
    for (const auto& tf : udtfs) {
      const bool goodRCT = (tf.rctMask() & rctRejectionMask) == 0;
      const auto tfId = tf.tfId();
      const auto firstBC = tf.firstBC();
      const auto tfBCs = udbcs.sliceBy(bcsPerUDTF, tf.globalIndex());
      fv0aVeto.reset();
      ft0aVeto.reset();
      ft0cVeto.reset();

      vGoodITS.assign(nRofsPerTF, true);
      vUpcMode.assign(nRofsPerTF, true);
      vNoROFpileup.assign(nRofsPerTF, requireNoCollInRofStrict || requireNoCollInRofStandard || maxContribInROF < 0);
      std::fill(vNContribInROF.begin(), vNContribInROF.end(), 0);
      for (const auto& bc : tfBCs) {
        const auto rofId = getRofId(bc.bcInTF());
        const auto selFlags = bc.selFlags();
        vNContribInROF[rofId] += bc.nProxyTracks();
        vUpcMode[rofId] = vUpcMode[rofId] && TESTBIT(selFlags, aod::udbc::UPCMode);
        vNoROFpileup[rofId] = vNoROFpileup[rofId] && (!requireNoCollInRofStrict || TESTBIT(selFlags, aod::udbc::NoCollInRofStrict));
        vNoROFpileup[rofId] = vNoROFpileup[rofId] && (!requireNoCollInRofStandard || TESTBIT(selFlags, aod::udbc::NoCollInRofStandard));
        vGoodITS[rofId] = vGoodITS[rofId] && (!requireGoodITSLayer3 || TESTBIT(selFlags, aod::udbc::IsGoodITSLayer3));
        vGoodITS[rofId] = vGoodITS[rofId] && (!requireGoodITSLayer0123 || TESTBIT(selFlags, aod::udbc::IsGoodITSLayer0123));
        vGoodITS[rofId] = vGoodITS[rofId] && (!requireGoodITSLayersAll || TESTBIT(selFlags, aod::udbc::IsGoodITSLayersAll));
      }

      // Also accept ROFs whose summed proxy-track count is at or below the threshold.
      if (maxContribInROF >= 0) {
        for (int64_t rofId = 0; rofId < nRofsPerTF; ++rofId) {
          vNoROFpileup[rofId] = vNoROFpileup[rofId] || vNContribInROF[rofId] <= maxContribInROF;
        }
      }
      if (maxOccupancy >= 0.f) {
        vOccupancy.assign(bcsPerTF, 0.f);
      }

      for (const auto& bc : tfBCs) {
        const auto bcInTF = static_cast<int>(bc.bcInTF());
        const auto rofId = getRofId(bcInTF);
        const auto upcMode = static_cast<int32_t>(vUpcMode[rofId]);
        const auto bcInOrbit = (firstBC + bcInTF) % BCsPerOrbit;
        const auto flags = bc.triggerFlags();
        const bool collidingBC = collidingBCs[bcInOrbit];
        const bool tvx = collidingBC && TESTBIT(flags, aod::udbc::TVX);
        const bool tce = collidingBC && TESTBIT(flags, aod::udbc::TVX) && TESTBIT(flags, aod::udbc::TCE);
        const bool vch = collidingBC && TESTBIT(flags, aod::udbc::TVX) && TESTBIT(flags, aod::udbc::VCH);
        const bool znc = collidingBC && TESTBIT(flags, aod::udbc::ZNC);
        const bool zed = collidingBC && (TESTBIT(flags, aod::udbc::ZNA) || TESTBIT(flags, aod::udbc::ZNC));

        LOGP(debug, "Filling reference trigger counts before selections");
        if (tvx) {
          hModeTVX[upcMode]->Fill(runCoordinate, tfId, bcInOrbit);
        }
        if (tce) {
          hModeTCE[upcMode]->Fill(runCoordinate, tfId, bcInOrbit);
        }
        if (vch) {
          hModeVCH[upcMode]->Fill(runCoordinate, tfId, bcInOrbit);
        }
        if (znc) {
          hModeZNC[upcMode]->Fill(runCoordinate, tfId, bcInOrbit);
        }
        if (zed) {
          hModeZED[upcMode]->Fill(runCoordinate, tfId, bcInOrbit);
        }

        if (!goodRCT) {
          continue;
        }

        LOGP(debug, "Filling reference trigger counts after selections");
        if (vNoBorders[bcInTF] && vGoodITS[rofId]) {
          if (tvx) {
            hModeTVXRCT[upcMode]->Fill(runCoordinate, tfId, bcInOrbit);
          }
          if (tce) {
            hModeTCERCT[upcMode]->Fill(runCoordinate, tfId, bcInOrbit);
          }
          if (vch) {
            hModeVCHRCT[upcMode]->Fill(runCoordinate, tfId, bcInOrbit);
          }
          if (znc) {
            hModeZNCRCT[upcMode]->Fill(runCoordinate, tfId, bcInOrbit);
          }
          if (zed) {
            hModeZEDRCT[upcMode]->Fill(runCoordinate, tfId, bcInOrbit);
          }
        }

        LOGP(debug, "Filling FIT hits above configured thresholds");
        fv0aVeto.addHit(bcInTF, bc.sumAmpFV0A());
        ft0aVeto.addHit(bcInTF, bc.sumAmpFT0A());
        ft0cVeto.addHit(bcInTF, bc.sumAmpFT0C());

        LOGP(debug, "Filling occupancy for each bc in TF");
        const auto nProxyTracks = bc.nProxyTracks();
        if (!vOccupancy.empty() && nProxyTracks > 0) {
          const auto minBC = std::max(0, bcInTF - OccupancyFutureBCs);
          const auto maxBC = std::min(bcsPerTF - 1, bcInTF + OccupancyPastBCs);
          for (int offset = minBC; offset <= maxBC; ++offset) {
            vOccupancy[offset] += nProxyTracks * occupancyWeights[bcInTF - offset + OccupancyPastBCs];
          }
        }
      }

      LOGP(debug, "Sorting FIT hits above configured thresholds"); // TODO check if this sorting is needed
      fv0aVeto.sortHits();
      ft0aVeto.sortHits();
      ft0cVeto.sortHits();

      LOGP(debug, "Counting colliding BCs after various selections");
      for (int64_t bcInTF = 0; bcInTF < bcsPerTF; ++bcInTF) {
        const auto rofId = getRofId(bcInTF);
        const auto upcMode = static_cast<int32_t>(vUpcMode[rofId]);
        const auto bcInOrbit = (firstBC + bcInTF) % BCsPerOrbit;

        LOGP(debug, "Count unbiased colliding BCs");
        if (!collidingBCs[bcInOrbit]) {
          continue;
        }
        hModeBCs[upcMode]->Fill(runCoordinate, tfId, bcInOrbit);

        LOGP(debug, "Count unbiased BCs after RCT, Good-ITS and TF&ROF border selections");
        if (!goodRCT || !vNoBorders[bcInTF] || !vGoodITS[rofId]) {
          continue;
        }
        hModeBCsPassedRCT[upcMode]->Fill(runCoordinate, tfId, bcInOrbit);

        LOGP(debug, "Count unbiased BCs after ROF-pileup cut");
        if (!vNoROFpileup[rofId]) {
          continue;
        }
        hModeBCsPassedROFpileup[upcMode]->Fill(runCoordinate, tfId, bcInOrbit);

        LOGP(debug, "Count unbiased BCs after occupancy cut");
        if (!vOccupancy.empty() && vOccupancy[bcInTF] > maxOccupancy) {
          continue;
        }
        hModeBCsPassedOccupancy[upcMode]->Fill(runCoordinate, tfId, bcInOrbit);

        LOGP(debug, "Count unbiased BCs after FIT-veto cuts");
        bool passesVeto = true;
        passesVeto &= !fv0aVeto.vetoes(bcInTF);
        passesVeto &= !ft0aVeto.vetoes(bcInTF);
        passesVeto &= !ft0cVeto.vetoes(bcInTF);
        if (passesVeto) {
          hModeBCsPassedFITvetoes[upcMode]->Fill(runCoordinate, tfId, bcInOrbit);
        }
      }
    }
  }
};

WorkflowSpec defineDataProcessing(ConfigContext const& context)
{
  return WorkflowSpec{adaptAnalysisTask<LumiTask>(context)};
}
