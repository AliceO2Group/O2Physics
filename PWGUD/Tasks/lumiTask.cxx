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
  Configurable<int> maxContribInROF{"maxContribInROF", 2, "Alternative unbiased ROF pileup pass based on the maximum number of PV contributors, negative disables"};
  Configurable<std::string> rctList{"rctList", "CBT_hadronPID", "Named RCT selection, for example CBT_hadronPID. Empty disables list selection"};
  Configurable<bool> requireGoodZDC{"requireGoodZDC", false, "Reject TFs flagged with bad ZDC quality in the RCT"};
  Configurable<bool> requireNoTimeFrameBorder{"requireNoTimeFrameBorder", true, "Apply the configured TF border margins"};
  Configurable<bool> requireNoITSROFrameBorder{"requireNoITSROFrameBorder", true, "Apply the configured ITS ROF border margins"};
  Configurable<bool> requireNoCollInRofStrict{"requireNoCollInRofStrict", true, "Include the strict flag in the unbiased ROF pileup flag check"};
  Configurable<bool> requireNoCollInRofStandard{"requireNoCollInRofStandard", true, "Include the standard flag in the unbiased ROF pileup flag check"};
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

  Preslice<aod::UDROFs> rofsPerTF = aod::udrof::udTFId;
  Preslice<aod::UDBCs> bcsPerROF = aod::udbc::udROFId;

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

  void process(aod::UDBCs const& udbcs, aod::UDROFs const& udrofs, aod::UDTFs const& udtfs)
  {
    if (udtfs.size() == 0) {
      return;
    }
    updateRun(udtfs.begin().runNumber());

    const std::array<int, 3> ranges{vetoRangeFV0A, vetoRangeFT0A, vetoRangeFT0C};
    const std::array<float, 3> thresholds{minAmpFV0A, minAmpFT0A, minAmpFT0C};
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

    constexpr int rofOffset = 64;
    const int rofLength = udtfs.begin().rofLength();

    LOGP(debug, "Build the mask of good BCs in TF after TF border and ITS ROF border cuts");
    std::vector<bool> vNoBordersMask(bcsPerTF);
    for (int64_t bcInTF = 0; bcInTF < bcsPerTF; ++bcInTF) {
      const auto bcInROF = (bcInTF + rofLength - rofOffset) % rofLength;
      const bool passesTFBorder = !requireNoTimeFrameBorder ||
                                  (bcInTF > tfStartBorderMargin && bcInTF < bcsPerTF - tfEndBorderMargin);
      const bool passesROFBorder = !requireNoITSROFrameBorder ||
                                   (bcInROF > itsRofStartBorderMargin && bcInROF < rofLength - itsRofEndBorderMargin);
      vNoBordersMask[bcInTF] = passesTFBorder && passesROFBorder;
    }

    std::vector<bool> vSelectedBCs;
    std::vector<bool> vUpcMode;
    std::vector<bool> vNoROFpileup;
    std::vector<float> vOccupancy;
    std::array<std::vector<uint32_t>, 3> vetoHits;

    LOGP(debug, "Loop over TFs");
    for (const auto& tf : udtfs) {
      const bool goodRCT = (tf.rctMask() & rctRejectionMask) == 0;
      const auto tfId = tf.tfId();
      const auto firstBC = tf.firstBC();
      const auto tfROFs = udrofs.sliceBy(rofsPerTF, tf.globalIndex());
      for (auto& hits : vetoHits) {
        hits.clear();
      }

      vSelectedBCs = vNoBordersMask;
      vUpcMode.assign(bcsPerTF, false);
      vNoROFpileup.assign(bcsPerTF, false);
      if (maxOccupancy >= 0.f) {
        vOccupancy.assign(bcsPerTF, 0.f);
      }

      LOGP(debug, "Loop over ROFs in TF");
      for (const auto& rof : tfROFs) {
        const auto bcsInROF = udbcs.sliceBy(bcsPerROF, rof.globalIndex());
        const auto firstBcInTF = rof.firstBcInTF();
        const auto firstRofBcInTF = std::max<int64_t>(0, firstBcInTF);
        const auto lastRofBcInTF = std::min<int64_t>(bcsPerTF, static_cast<int64_t>(firstBcInTF) + tf.rofLength());

        LOGP(debug, "Check ROF pileup");
        const auto noROFpileup = [&](uint8_t flags, uint16_t nContribInROF) {
          const bool checkFlags = requireNoCollInRofStrict || requireNoCollInRofStandard;
          const bool passesFlags = (!requireNoCollInRofStrict || (flags & aod::udrof::NoCollInRofStrict) != 0u) &&
                                   (!requireNoCollInRofStandard || (flags & aod::udrof::NoCollInRofStandard) != 0u);
          const bool checkContrib = maxContribInROF >= 0;
          return (!checkFlags && !checkContrib) ||
                 (checkFlags && passesFlags) ||
                 (checkContrib && nContribInROF <= maxContribInROF);
        };
        if (noROFpileup(rof.flags(), rof.nContribInROF())) {
          std::fill(vNoROFpileup.begin() + firstRofBcInTF, vNoROFpileup.begin() + lastRofBcInTF, true);
        }

        LOGP(debug, "Check for good ITS layer checks");
        const auto passesGoodITSLayerChecks = [&](const auto& flags) {
          return (!requireGoodITSLayer3 || (flags & aod::udrof::IsGoodITSLayer3) != 0u) &&
                 (!requireGoodITSLayer0123 || (flags & aod::udrof::IsGoodITSLayer0123) != 0u) &&
                 (!requireGoodITSLayersAll || (flags & aod::udrof::IsGoodITSLayersAll) != 0u);
        };

        if (!goodRCT || !passesGoodITSLayerChecks(rof.flags())) {
          std::fill(vSelectedBCs.begin() + firstRofBcInTF, vSelectedBCs.begin() + lastRofBcInTF, false);
        }

        LOGP(debug, "Check UPC mode");
        const auto upcMode = static_cast<int32_t>((rof.flags() & aod::udrof::UPCMode) != 0u);
        if (upcMode != 0) {
          std::fill(vUpcMode.begin() + firstRofBcInTF, vUpcMode.begin() + lastRofBcInTF, true);
        }

        for (const auto& bc : bcsInROF) {
          const auto bcInROF = bc.bcInROF();
          const auto bcInTF = firstBcInTF + bcInROF;
          const auto bcInOrbit = (firstBC + bcInTF) % BCsPerOrbit;
          const auto flags = bc.flags();
          const bool collidingBC = collidingBCs[bcInOrbit];
          const bool tvx = collidingBC && ((flags & aod::udbc::TVX) != 0u);
          const bool tce = collidingBC && ((flags & aod::udbc::TVX) != 0u) && ((flags & aod::udbc::TCE) != 0u);
          const bool vch = collidingBC && ((flags & aod::udbc::TVX) != 0u) && ((flags & aod::udbc::VCH) != 0u);
          const bool znc = collidingBC && ((flags & aod::udbc::ZNC) != 0u);
          const bool zed = collidingBC && ((flags & aod::udbc::ZNA) != 0u) && ((flags & aod::udbc::ZNC) != 0u);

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
          if (vSelectedBCs[bcInTF]) {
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

          LOGP(debug, "Filling FIT hits above configurated thresholds");
          const std::array<float, 3> amplitudes{bc.sumAmpFV0A(), bc.sumAmpFT0A(), bc.sumAmpFT0C()};
          for (std::size_t detector = 0; detector < ranges.size(); ++detector) {
            if (ranges[detector] >= 0 && amplitudes[detector] >= thresholds[detector]) {
              vetoHits[detector].push_back(bcInTF);
            }
          }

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
      }

      LOGP(debug, "Sorting FIT hits above configured thresholds"); // TODO check if this sorting is needed
      for (auto& hits : vetoHits) {
        if (!std::is_sorted(hits.begin(), hits.end())) {
          std::sort(hits.begin(), hits.end());
        }
      }
      std::array<std::size_t, 3> nextHit{};

      LOGP(debug, "Counting colliding BCs after various selections");
      for (int64_t bcInTF = 0; bcInTF < bcsPerTF; ++bcInTF) {
        const auto upcMode = static_cast<int32_t>(vUpcMode[bcInTF]);
        const auto bcInOrbit = (firstBC + bcInTF) % BCsPerOrbit;

        LOGP(debug, "Count unbiased colliding BCs");
        if (!collidingBCs[bcInOrbit]) {
          continue;
        }
        hModeBCs[upcMode]->Fill(runCoordinate, tfId, bcInOrbit);

        LOGP(debug, "Count unbiased BCs after RCT, Good-ITS and TF&ROF border selections");
        if (!goodRCT || !vSelectedBCs[bcInTF]) {
          continue;
        }
        hModeBCsPassedRCT[upcMode]->Fill(runCoordinate, tfId, bcInOrbit);

        LOGP(debug, "Count unbiased BCs after ROF-pileup cut");
        if (!vNoROFpileup[bcInTF]) {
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
        for (std::size_t detector = 0; detector < ranges.size(); ++detector) {
          const auto& hits = vetoHits[detector];
          auto& next = nextHit[detector];
          const auto range = static_cast<int64_t>(std::max(0, ranges[detector]));
          while (next < hits.size() && hits[next] + range < bcInTF) {
            ++next;
          }
          if (next < hits.size() && hits[next] <= bcInTF + range) {
            passesVeto = false;
            break;
          }
        }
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
