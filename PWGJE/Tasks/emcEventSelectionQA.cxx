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

/// \file emcEventSelectionQA.cxx
/// \brief Monitoring task for EMCAL event selection
/// \author Markus Fasel <markus.fasel@cern.ch>, Oak Ridge National Laoratory; Marvin Hemmer <marvin.hemmer@cern.ch>, Goethe Univeristy Frankfurt

#include "PWGJE/Core/utilsBcSelEMC.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/CCDB/TriggerAliases.h"
#include "Common/DataModel/EventSelection.h"

#include <DataFormatsCTP/Configuration.h>
#include <DetectorsCommonDataFormats/DetID.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/runDataProcessing.h>

#include <TAxis.h>
#include <TBufferFile.h> // IWYU pragma: keep (needed by DECLARE_SOA_CCDB_COLUMN...)
#include <TClass.h>      // IWYU pragma: keep (needed by DECLARE_SOA_CCDB_COLUMN...)
#include <TH1.h>
#include <TH2.h>

#include <algorithm>
#include <array>
#include <bit>
#include <cctype>
#include <cstdint>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::emc_evsel;

namespace o2::aod
{
namespace emceventselectionqa
{
/// CTP configuration of the run, queried with the run number as metadata (run-dependence mode 1),
/// as CTP/Config/Config requires it to handle concurrent runs
DECLARE_SOA_CCDB_COLUMN_FULL(CTPConfiguration, "fCTPConfiguration", ctpConfiguration, o2::ctp::CTPConfiguration, "CTP/Config/Config", 1, //!
                             [](o2::ctp::CTPConfiguration* ctpConfig) { return ctpConfig; });
/// Trigger aliases as uploaded by Common/CCDB/macros/upload_trigger_aliases_run3.C
DECLARE_SOA_CCDB_COLUMN(EvSelTriggerAliases, evSelTriggerAliases, ::TriggerAliases, "EventSelection/TriggerAliases"); //!
} // namespace emceventselectionqa

/// Uniform in the run number: both objects are uploaded once per run, so the fetcher queries once per run.
DECLARE_SOA_UNIFORM_TABLE(EmcEventSelectionQACCDBObjects, aod::Timestamps, o2::aod::timestamp::Timestamp,
                          aod::BCs, o2::aod::bc::RunNumber, 1, "EMCEVSELQACCDB", //!
                          emceventselectionqa::CTPConfiguration, emceventselectionqa::EvSelTriggerAliases);
} // namespace o2::aod

using BCEvSels = o2::soa::Join<o2::aod::BCs, o2::aod::BcSels>;
using BCEvSelsCTP = o2::soa::Join<o2::aod::BCsWithTimestamps, o2::aod::BcSels, o2::aod::EmcEventSelectionQACCDBObjects>;
using CollEventSels = o2::soa::Join<o2::aod::Collisions, o2::aod::EvSels>;
using FilteredCells = o2::soa::Filtered<aod::Calos>;

namespace
{
/// EMCal triggers compared between trigger alias, CTP trigger class and CTP input
struct EMCTriggerDefinition {
  int alias;                  ///< trigger alias (Common/CCDB/TriggerAliases.h)
  const char* label;          ///< label used for histogram bins
  const char* input;          ///< CTP input name without level prefix
  uint32_t defaultInputIndex; ///< CTP input index (1-48) from o2::ctp::CTPInputsConfiguration::CTPInputsDefault, used if the input is not in the run's CTP config
  bool isL0;                  ///< L0 trigger: classes must not require any EMCal L1 input
};
constexpr int NEMCTriggers = 11;
constexpr int TriggerMB = 0;
constexpr std::array<EMCTriggerDefinition, NEMCTriggers> EMCTriggers{{{.alias = kTVXinEMC, .label = "TVXinEMC", .input = "TVX", .defaultInputIndex = 3, .isL0 = true},
                                                                      {.alias = kEMC7, .label = "EMC7", .input = "EMC", .defaultInputIndex = 21, .isL0 = true},
                                                                      {.alias = kDMC7, .label = "DMC7", .input = "DMC", .defaultInputIndex = 14, .isL0 = true},
                                                                      {.alias = kEG1, .label = "EG1", .input = "EG1", .defaultInputIndex = 38, .isL0 = false},
                                                                      {.alias = kEG2, .label = "EG2", .input = "EG2", .defaultInputIndex = 40, .isL0 = false},
                                                                      {.alias = kEJ1, .label = "EJ1", .input = "EJ1", .defaultInputIndex = 37, .isL0 = false},
                                                                      {.alias = kEJ2, .label = "EJ2", .input = "EJ2", .defaultInputIndex = 39, .isL0 = false},
                                                                      {.alias = kDG1, .label = "DG1", .input = "DG1", .defaultInputIndex = 42, .isL0 = false},
                                                                      {.alias = kDG2, .label = "DG2", .input = "DG2", .defaultInputIndex = 44, .isL0 = false},
                                                                      {.alias = kDJ1, .label = "DJ1", .input = "DJ1", .defaultInputIndex = 41, .isL0 = false},
                                                                      {.alias = kDJ2, .label = "DJ2", .input = "DJ2", .defaultInputIndex = 43, .isL0 = false}}};
/// Status of the trigger alias in the CCDB with respect to the classes found in the CTP configuration
enum AliasCCDBStatus {
  kAliasNotInRun = 1, ///< no class in CTP config and no alias defined
  kAliasNotDefined,   ///< classes in CTP config, but no alias defined in CCDB
  kAliasEqual,        ///< alias class mask equal to CTP class mask
  kAliasDifferent,    ///< alias class mask different from CTP class mask
  kAliasClassAbove50  ///< alias contains classes at position >= 50, not considered for Run 3 alias bits
};
} // namespace

struct EmcEventSelectionQA {

  EMCEventSelection emcEvSel; // event selection and monitoring
  o2::framework::HistogramRegistry mHistManager{"EMCALEventSelectionQAHistograms"};

  // Require EMCAL cells (CALO type 1)
  Filter emccellfilter = aod::calo::caloType == 1;

  static constexpr int mRun3MinNumber = 300000;

  // per-run cache for the comparison of trigger alias, CTP class and CTP input
  int mLastRun = -1;
  int mRunBin = -1;
  std::array<uint64_t, NEMCTriggers> mClassMask{};
  std::array<uint64_t, NEMCTriggers> mInputMask{};

  void init(o2::framework::InitContext const&)
  {
    using O2HistType = o2::framework::HistType;
    using O2Axis = o2::framework::AxisSpec;

    O2Axis matchingAxis{3, -0.5, 2.5, "Matching Status (0, 1, 2+ collisions)", "Matching status"}, // 0, no vertex,1 vertex found , 2 multiple vertices found
      bcAxis{4001, -0.5, 4000.5, "bcid", "BC ID"},
      amplitudeAxisLarge{1000, 0., 100., "amplitudeLarge", "Amplitude (GeV)"},
      timeAxisLarge{1500, -600, 900, "celltime", "#it{t}_{cell} (ns)"};

    mHistManager.add("hCollisionMatching", "Collision Status", O2HistType::kTH1F, {matchingAxis});
    mHistManager.add("hCollisionMatchingReadout", "Collision Status EMCAL Readout", O2HistType::kTH1F, {matchingAxis});
    mHistManager.add("hCollisionMatchingMB", "Collision Status EMCAL MB", O2HistType::kTH1F, {matchingAxis});
    mHistManager.add("hCollisionMatching0EMC", "Collision Status EMCAL L0 trigger", O2HistType::kTH1F, {matchingAxis});
    mHistManager.add("hCollisionMatching0DMC", "Collision Status DCAL L0 tr", O2HistType::kTH1F, {matchingAxis});
    mHistManager.add("hCollisionMatchingEG1", "Collision Status EG1 trigger", O2HistType::kTH1F, {matchingAxis});
    mHistManager.add("hCollisionMatchingDG1", "Collision Status DG1 trigger", O2HistType::kTH1F, {matchingAxis});
    mHistManager.add("hCollisionMatchingEG2", "Collision Status EG2 trigger", O2HistType::kTH1F, {matchingAxis});
    mHistManager.add("hCollisionMatchingDG2", "Collision Status DG2 trigger", O2HistType::kTH1F, {matchingAxis});
    mHistManager.add("hCollisionMatchingEJ1", "Collision Status EJ1 trigger", O2HistType::kTH1F, {matchingAxis});
    mHistManager.add("hCollisionMatchingDJ1", "Collision Status DJ1 trigger", O2HistType::kTH1F, {matchingAxis});
    mHistManager.add("hCollisionMatchingEJ2", "Collision Status EJ2 trigger", O2HistType::kTH1F, {matchingAxis});
    mHistManager.add("hCollisionMatchingDJ2", "Collision Status DJ2 trigger", O2HistType::kTH1F, {matchingAxis});
    mHistManager.add("hBCCollisions", "Bunch crossings of found collisions", O2HistType::kTH1F, {bcAxis});
    mHistManager.add("hBCEmcalReadout", "Bunch crossings with EMCAL trigger from CTP", O2HistType::kTH1F, {bcAxis});
    mHistManager.add("hBCEmcalMB", "Bunch crossings with EMCAL MB from CTP", O2HistType::kTH1F, {bcAxis});
    mHistManager.add("hBCEmcal0EMC", "Bunch crossings with EMCAL L0 from CTP", O2HistType::kTH1F, {bcAxis});
    mHistManager.add("hBCEmcal0DMC", "Bunch crossings with DCAL L0 from CTP", O2HistType::kTH1F, {bcAxis});
    mHistManager.add("hBCEmcalEG1", "Bunch crossings with EG1 trigger from CTP", O2HistType::kTH1F, {bcAxis});
    mHistManager.add("hBCEmcalDG1", "Bunch crossings with DG1 trigger from CTP", O2HistType::kTH1F, {bcAxis});
    mHistManager.add("hBCEmcalEG2", "Bunch crossings with EG1 trigger from CTP", O2HistType::kTH1F, {bcAxis});
    mHistManager.add("hBCEmcalDG2", "Bunch crossings with DG2 trigger from CTP", O2HistType::kTH1F, {bcAxis});
    mHistManager.add("hBCEmcalEJ1", "Bunch crossings with EJ1 trigger from CTP", O2HistType::kTH1F, {bcAxis});
    mHistManager.add("hBCEmcalDJ1", "Bunch crossings with DJ1 trigger from CTP", O2HistType::kTH1F, {bcAxis});
    mHistManager.add("hBCEmcalEJ2", "Bunch crossings with EJ2 trigger from CTP", O2HistType::kTH1F, {bcAxis});
    mHistManager.add("hBCEmcalDJ2", "Bunch crossings with DJ2 trigger from CTP", O2HistType::kTH1F, {bcAxis});
    mHistManager.add("hBCTVX", "Bunch crossings with FIT TVX trigger from CTP", O2HistType::kTH1F, {bcAxis});
    mHistManager.add("hBCNoTVXEmcalReadout", "Bunch crossings with no FIT TVX trigger from CTP but with EMCal im readout", O2HistType::kTH1F, {bcAxis});
    mHistManager.add("hBCEmcalCellContent", "Bunch crossings with non-0 EMCAL cell content", O2HistType::kTH1F, {bcAxis});
    mHistManager.add("hBCCollisionCounter_TVX", "Number of BCs with a certain number of rec. colls", O2HistType::kTH2F, {bcAxis, matchingAxis});
    mHistManager.add("hBCEMCalReadoutAndEmcalCellContent", "Bunch crossings with EMCAL trigger from CTP and non-0 EMCAL cell content", O2HistType::kTH1F, {bcAxis});
    mHistManager.add("hBCNotEMCalReadoutButEmcalCellContent", "Bunch crossings without EMCAL trigger from CTP but with non-0 EMCAL cell content", O2HistType::kTH1F, {bcAxis});
    mHistManager.add("hBCNotAcceptedButEMCalReadout", "Bunch crossings with EMCAL trigger from CTP but not accpeted due to BC selection", O2HistType::kTH1F, {bcAxis});
    mHistManager.add("hBCNotAcceptedButEmcalCellContent", "Bunch crossings with non-0 EMCAL cell content but not accpeted due to BC selection", O2HistType::kTH1F, {bcAxis});
    mHistManager.add("hAmplitudevsCellTimeNoReadout", "Amplitude vs cell time for bunch crossings without EMCAL trigger from CTP but with non-0 EMCAL cell content", O2HistType::kTH2D, {timeAxisLarge, amplitudeAxisLarge});

    initCollisionHistogram(mHistManager.get<TH1>(HIST("hCollisionMatching")).get());
    initCollisionHistogram(mHistManager.get<TH1>(HIST("hCollisionMatchingReadout")).get());
    initCollisionHistogram(mHistManager.get<TH1>(HIST("hCollisionMatchingMB")).get());
    initCollisionHistogram(mHistManager.get<TH1>(HIST("hCollisionMatching0EMC")).get());
    initCollisionHistogram(mHistManager.get<TH1>(HIST("hCollisionMatching0DMC")).get());
    initCollisionHistogram(mHistManager.get<TH1>(HIST("hCollisionMatchingEG1")).get());
    initCollisionHistogram(mHistManager.get<TH1>(HIST("hCollisionMatchingDG1")).get());
    initCollisionHistogram(mHistManager.get<TH1>(HIST("hCollisionMatchingEG2")).get());
    initCollisionHistogram(mHistManager.get<TH1>(HIST("hCollisionMatchingDG2")).get());
    initCollisionHistogram(mHistManager.get<TH1>(HIST("hCollisionMatchingEJ1")).get());
    initCollisionHistogram(mHistManager.get<TH1>(HIST("hCollisionMatchingDJ1")).get());
    initCollisionHistogram(mHistManager.get<TH1>(HIST("hCollisionMatchingEJ2")).get());
    initCollisionHistogram(mHistManager.get<TH1>(HIST("hCollisionMatchingDJ2")).get());

    emcEvSel.addHistograms(mHistManager); // collision monitoring

    if (doprocessCTPComparison) {
      O2Axis triggerAxis{NEMCTriggers, -0.5, NEMCTriggers - 0.5, "trigger", "EMCal trigger"},
        comparisonAxis{4, -0.5, 3.5, "comparison", "Comparison"},
        runAxis{1, 0., 1., "run", "Run"}; // alphanumeric, extended with one bin per run
      mHistManager.add("hTrgAliasVsClass", "Trigger alias vs. CTP trigger class", O2HistType::kTH2F, {triggerAxis, comparisonAxis});
      mHistManager.add("hTrgClassVsInput", "CTP trigger class vs. CTP input", O2HistType::kTH2F, {triggerAxis, comparisonAxis});
      mHistManager.add("hTrgAliasVsInput", "Trigger alias vs. CTP input", O2HistType::kTH2F, {triggerAxis, comparisonAxis});
      mHistManager.add("hBCTrgInput", "Bunch crossings with EMCal CTP input", O2HistType::kTH2F, {bcAxis, triggerAxis});
      mHistManager.add("hBCTrgClass", "Bunch crossings with EMCal CTP trigger class", O2HistType::kTH2F, {bcAxis, triggerAxis});
      mHistManager.add("hBCTrgAliasClassMismatch", "Bunch crossings with trigger alias != CTP trigger class", O2HistType::kTH2F, {bcAxis, triggerAxis});
      mHistManager.add("hTrgAliasClassMismatchPerRun", "Number of BCs with trigger alias != CTP trigger class", O2HistType::kTH2F, {runAxis, triggerAxis});
      mHistManager.add("hAliasCCDBStatusPerRun", "Trigger alias in CCDB vs. classes in CTP config (1: not in run, 2: alias not defined, 3: equal, 4: different, 5: class position >= 50)", O2HistType::kTH2F, {runAxis, triggerAxis});

      initComparisonHistogram(mHistManager.get<TH2>(HIST("hTrgAliasVsClass")).get(), "alias only", "class only");
      initComparisonHistogram(mHistManager.get<TH2>(HIST("hTrgClassVsInput")).get(), "class only", "input only");
      initComparisonHistogram(mHistManager.get<TH2>(HIST("hTrgAliasVsInput")).get(), "alias only", "input only");
      setTriggerLabels(mHistManager.get<TH2>(HIST("hBCTrgInput")).get()->GetYaxis());
      setTriggerLabels(mHistManager.get<TH2>(HIST("hBCTrgClass")).get()->GetYaxis());
      setTriggerLabels(mHistManager.get<TH2>(HIST("hBCTrgAliasClassMismatch")).get()->GetYaxis());
      setTriggerLabels(mHistManager.get<TH2>(HIST("hTrgAliasClassMismatchPerRun")).get()->GetYaxis());
      setTriggerLabels(mHistManager.get<TH2>(HIST("hAliasCCDBStatusPerRun")).get()->GetYaxis());
    }
  }

  void setTriggerLabels(TAxis* axis)
  {
    for (int itrg = 0; itrg < NEMCTriggers; itrg++) {
      axis->SetBinLabel(itrg + 1, EMCTriggers[itrg].label);
    }
  }

  /// x: trigger, y: 0 = neither, 1 = only first, 2 = only second, 3 = both
  void initComparisonHistogram(TH2* hist, const char* onlyFirst, const char* onlySecond)
  {
    setTriggerLabels(hist->GetXaxis());
    hist->GetYaxis()->SetBinLabel(1, "neither");
    hist->GetYaxis()->SetBinLabel(2, onlyFirst);
    hist->GetYaxis()->SetBinLabel(3, onlySecond);
    hist->GetYaxis()->SetBinLabel(4, "both");
  }

  static bool equalsIgnoreCase(std::string_view lhs, std::string_view rhs)
  {
    const auto toUpper = [](unsigned char c) { return std::toupper(c); };
    return std::ranges::equal(lhs, rhs, {}, toUpper, toUpper);
  }

  /// Bunch type of a CTP class name <trigger>-<bunch>-<past-future>-<cluster>, e.g. "B" for "CTVXEMC-B-NOPF-EMC".
  /// Names without '-' (e.g. "minbias_TVX_L0" in early configurations) are treated as "B".
  static std::string_view bunchType(std::string_view className)
  {
    const auto first = className.find('-');
    if (first == std::string_view::npos) {
      return "B";
    }
    const auto second = className.find('-', first + 1);
    return className.substr(first + 1, second == std::string_view::npos ? std::string_view::npos : second - first - 1);
  }

  /// Find the CTP input mask for an input name in the run's CTP config, trying the level prefixes M/0/1.
  /// Fall back to the default input index if the input is not part of the config (returned as second).
  static std::pair<uint64_t, bool> findInputMask(o2::ctp::CTPConfiguration const& cfg, const EMCTriggerDefinition& trg)
  {
    for (const char* level : {"M", "0", "1"}) {
      const std::string name = std::string(level) + trg.input;
      const auto mask = cfg.getInputMask(name);
      if (mask != 0) {
        LOGP(debug, "  {}: CTP input {} found in CTP config, bit {}", trg.label, name, std::countr_zero(mask));
        return {mask, false};
      }
    }
    LOGP(debug, "  {}: CTP input {} not in CTP config, using default index {} (bit {})", trg.label, trg.input, trg.defaultInputIndex, trg.defaultInputIndex - 1);
    return {uint64_t{1} << (trg.defaultInputIndex - 1), true};
  }

  static const char* statusName(int status)
  {
    switch (status) {
      case kAliasNotInRun:
        return "not in run";
      case kAliasNotDefined:
        return "alias not defined";
      case kAliasEqual:
        return "equal";
      case kAliasDifferent:
        return "different classes";
      case kAliasClassAbove50:
        return "class position >= 50";
      default:
        return "unknown";
    }
  }

  /// Build per-run class and input masks from the CTP configuration and compare them with the uploaded trigger aliases
  void updateCTPConfig(BCEvSelsCTP::iterator const& bc)
  {
    if (bc.runNumber() == mLastRun) {
      return;
    }
    mLastRun = bc.runNumber();
    mClassMask.fill(0);
    mInputMask.fill(0);
    const std::string runLabel = std::to_string(mLastRun);
    mRunBin = mHistManager.get<TH2>(HIST("hTrgAliasClassMismatchPerRun")).get()->GetXaxis()->FindBin(runLabel.c_str());

    // read the CCDB objects only here, on run change: the references are not valid across rows of a different run
    auto const& cfg = bc.ctpConfiguration();

    LOGP(debug, "Run {}: EMCal CTP inputs", mLastRun);
    uint64_t emcL1InputMask = 0;
    std::string defaultInputs; // triggers for which the input is not in the CTP config
    for (int itrg = 0; itrg < NEMCTriggers; itrg++) {
      const auto [inputMask, isDefault] = findInputMask(cfg, EMCTriggers[itrg]);
      mInputMask[itrg] = inputMask;
      if (isDefault) {
        defaultInputs += std::string(defaultInputs.empty() ? "" : ", ") + EMCTriggers[itrg].label;
      }
      if (!EMCTriggers[itrg].isL0) {
        emcL1InputMask |= mInputMask[itrg];
      }
    }

    // assign EMCal classes (cluster EMC) to the triggers based on the inputs of their descriptor
    std::array<std::string, NEMCTriggers> classNames;
    for (const auto& cls : cfg.getCTPClasses()) {
      if (!cls.cluster || !cls.descriptor || !equalsIgnoreCase(cls.cluster->name, "EMC")) {
        continue;
      }
      if (!equalsIgnoreCase(bunchType(cls.name), "B")) {
        continue; // only classes for colliding bunches
      }
      const uint64_t classInputs = cls.descriptor->getInputsMask();
      const bool hasEMCInput = std::ranges::any_of(cls.descriptor->inputs, [](const auto* inp) { return inp && inp->detID == o2::detectors::DetID::EMC; });
      for (int itrg = 0; itrg < NEMCTriggers; itrg++) {
        bool matches = false;
        if (itrg == TriggerMB) {
          matches = (classInputs & mInputMask[itrg]) != 0 && !hasEMCInput;
        } else {
          matches = (classInputs & mInputMask[itrg]) != 0 && (!EMCTriggers[itrg].isL0 || (classInputs & emcL1InputMask) == 0);
        }
        if (matches) {
          mClassMask[itrg] |= cls.classMask;
          classNames[itrg] += (classNames[itrg].empty() ? "" : ", ") + cls.name + " (pos " + std::to_string(cls.getIndex()) + ")";
        }
      }
    }

    // compare with the uploaded trigger aliases
    auto const& aliases = bc.evSelTriggerAliases();
    auto* hStatus = mHistManager.get<TH2>(HIST("hAliasCCDBStatusPerRun")).get();
    const int statusRunBin = hStatus->GetXaxis()->FindBin(runLabel.c_str());
    LOGP(debug, "Run {}: EMCal trigger classes and trigger aliases", mLastRun);
    std::string mismatches; // triggers whose alias does not match the CTP configuration
    for (int itrg = 0; itrg < NEMCTriggers; itrg++) {
      const auto& trg = EMCTriggers[itrg];
      uint64_t aliasMask = 0;
      bool aliasDefined = false;
      bool aliasAbove50 = false;
      const auto& maskMap = aliases.GetAliasToTriggerMaskMap();
      if (auto it = maskMap.find(trg.alias); it != maskMap.end()) {
        aliasMask = it->second;
        aliasDefined = true;
      }
      const auto& maskMapNext50 = aliases.GetAliasToTriggerMaskNext50Map();
      if (auto it = maskMapNext50.find(trg.alias); it != maskMapNext50.end() && it->second != 0) {
        aliasDefined = true;
        aliasAbove50 = true;
      }
      int status = kAliasEqual;
      if (aliasAbove50) {
        status = kAliasClassAbove50;
      } else if (!aliasDefined) {
        status = mClassMask[itrg] == 0 ? kAliasNotInRun : kAliasNotDefined;
      } else if (aliasMask != mClassMask[itrg]) {
        status = kAliasDifferent;
      }
      hStatus->SetBinContent(statusRunBin, itrg + 1, status);
      LOGP(debug, "  {}: {}, CTP classes [{}], class mask CTP {:#018x}, alias mask CCDB {:#018x}, missing class bits {:#018x}, extra class bits {:#018x}", trg.label, statusName(status), classNames[itrg],
           mClassMask[itrg], aliasMask, mClassMask[itrg] & ~aliasMask, aliasMask & ~mClassMask[itrg]);
      if (status == kAliasNotDefined || status == kAliasDifferent || status == kAliasClassAbove50) {
        mismatches += std::string(mismatches.empty() ? "" : ", ") + trg.label + " (" + statusName(status) + ")";
      }
    }

    // one summary line per run, details with --severity debug
    if (mismatches.empty()) {
      LOGP(info, "Run {}: EMCal trigger aliases match the CTP configuration{}", mLastRun, defaultInputs.empty() ? "" : " (default CTP input index used for " + defaultInputs + ")");
    } else {
      LOGP(warn, "Run {}: EMCal trigger aliases not matching the CTP configuration: {}{}. See hAliasCCDBStatusPerRun, details with --severity debug", mLastRun, mismatches,
           defaultInputs.empty() ? "" : " (default CTP input index used for " + defaultInputs + ")");
    }
  }

  /// Bin of the comparison histograms: 0 = neither, 1 = only first, 2 = only second, 3 = both
  static int comparisonBin(bool first, bool second)
  {
    return (first ? 1 : 0) + (second ? 2 : 0);
  }

  /// Compare trigger alias, CTP class and CTP input for all EMCal triggers in a BC
  void compareTriggers(BCEvSelsCTP::iterator const& bc, uint64_t bcID)
  {
    updateCTPConfig(bc);
    const uint64_t triggerMask = bc.triggerMask();
    const uint64_t inputMask = bc.inputMask();
    for (int itrg = 0; itrg < NEMCTriggers; itrg++) {
      const bool isAlias = bc.alias_bit(EMCTriggers[itrg].alias);
      const bool isClass = (triggerMask & mClassMask[itrg]) != 0;
      const bool isInput = (inputMask & mInputMask[itrg]) != 0;
      mHistManager.fill(HIST("hTrgAliasVsClass"), itrg, comparisonBin(isAlias, isClass));
      mHistManager.fill(HIST("hTrgClassVsInput"), itrg, comparisonBin(isClass, isInput));
      mHistManager.fill(HIST("hTrgAliasVsInput"), itrg, comparisonBin(isAlias, isInput));
      if (isInput) {
        mHistManager.fill(HIST("hBCTrgInput"), bcID, itrg);
      }
      if (isClass) {
        mHistManager.fill(HIST("hBCTrgClass"), bcID, itrg);
      }
      if (isAlias != isClass) {
        mHistManager.fill(HIST("hBCTrgAliasClassMismatch"), bcID, itrg);
        auto* hRun = mHistManager.get<TH2>(HIST("hTrgAliasClassMismatchPerRun")).get();
        hRun->Fill(hRun->GetXaxis()->GetBinCenter(mRunBin), itrg);
      }
    }
  }

  PresliceUnsorted<CollEventSels> perFoundBC = aod::evsel::foundBCId;
  Preslice<FilteredCells> cellsPerFoundBC = aod::calo::bcId;

  void process(BCEvSels const& bcs, CollEventSels const& collisions, soa::Filtered<aod::Calos> const& cells)
  {
    std::unordered_map<uint64_t, int> cellGlobalBCs;
    // Build map of number of cells for corrected BCs using global BCs
    // used later in the determination whether a BC has EMC cell content (for speed reason)
    for (const auto& cell : cells) {
      auto globalbcid = cell.bc_as<BCEvSels>().globalBC();
      auto found = cellGlobalBCs.find(globalbcid);
      if (found != cellGlobalBCs.end()) {
        found->second++;
      } else {
        cellGlobalBCs.insert(std::pair<uint64_t, int>(globalbcid, 1));
      }
    }

    for (const auto& bc : bcs) {
      bool isEMCALreadout = false;
      auto bcID = bc.globalBC() % 3564;

      // get bitmask with bc selection info
      const auto rejectionMask = emcEvSel.getEMCCollisionRejectionMask<true, BCEvSels::iterator>(bc);
      // monitor the satisfied event selections
      emcEvSel.fillHistograms(rejectionMask);

      if (bc.runNumber() > mRun3MinNumber) {
        // in case of run3 not all BCs contain EMCAL data, require trigger selection also for min. bias
        // in addition select also L0/L1 triggers as triggers with EMCAL in reaodut
        if (bc.alias_bit(kTVXinEMC) || bc.alias_bit(kEMC7) || bc.alias_bit(kDMC7) || bc.alias_bit(kEG1) || bc.alias_bit(kEG2) || bc.alias_bit(kDG1) || bc.alias_bit(kDG2) || bc.alias_bit(kEJ1) || bc.alias_bit(kEJ2) || bc.alias_bit(kDJ1) || bc.alias_bit(kDJ2)) {
          isEMCALreadout = true;
        }
      } else {
        // run1/2: rely on trigger cluster, runlist must contain only runs with EMCAL in readout
        // Select min. bias trigger and EMCAL L0/L1 triggers
        if (bc.alias_bit(kINT7) || bc.alias_bit(kEMC7) || bc.alias_bit(kEG1) || bc.alias_bit(kEG2) || bc.alias_bit(kEJ1) || bc.alias_bit(kEJ2)) {
          isEMCALreadout = true;
        }
      }

      // lookup number of cells for global BC of this BC
      // avoid iteration over cell table for speed reason
      auto found = cellGlobalBCs.find(bc.globalBC());

      if (rejectionMask != 0) {
        // at least one event selection not satisfied --> reject the candidate
        continue;
      }
      if (isEMCALreadout) {
        mHistManager.fill(HIST("hBCNotAcceptedButEMCalReadout"), bcID);
      }
      if (found != cellGlobalBCs.end()) {
        // require at least 1 cell for global BC
        if (found->second > 0) {
          mHistManager.fill(HIST("hBCNotAcceptedButEmcalCellContent"), bcID);
        }
      }

      // Monitoring BCs with EMCAL trigger / readout / FIT trigger
      if (isEMCALreadout) {
        mHistManager.fill(HIST("hBCEmcalReadout"), bcID);
        // various triggers
        if (bc.alias_bit(kTVXinEMC)) {
          mHistManager.fill(HIST("hBCEmcalMB"), bcID);
        }
        if (bc.alias_bit(kEMC7)) {
          mHistManager.fill(HIST("hBCEmcal0EMC"), bcID);
        }
        if (bc.alias_bit(kDMC7)) {
          mHistManager.fill(HIST("hBCEmcal0DMC"), bcID);
        }
        if (bc.alias_bit(kEG1)) {
          mHistManager.fill(HIST("hBCEmcalEG1"), bcID);
        }
        if (bc.alias_bit(kDG1)) {
          mHistManager.fill(HIST("hBCEmcalDG1"), bcID);
        }
        if (bc.alias_bit(kEG2)) {
          mHistManager.fill(HIST("hBCEmcalEG2"), bcID);
        }
        if (bc.alias_bit(kDG2)) {
          mHistManager.fill(HIST("hBCEmcalDG2"), bcID);
        }
        if (bc.alias_bit(kEJ1)) {
          mHistManager.fill(HIST("hBCEmcalEJ1"), bcID);
        }
        if (bc.alias_bit(kDJ1)) {
          mHistManager.fill(HIST("hBCEmcalDJ1"), bcID);
        }
        if (bc.alias_bit(kEJ2)) {
          mHistManager.fill(HIST("hBCEmcalEJ2"), bcID);
        }
        if (bc.alias_bit(kDJ2)) {
          mHistManager.fill(HIST("hBCEmcalDJ2"), bcID);
        }
      }

      // lookup number of cells for global BC of this BC
      // avoid iteration over cell table for speed reason
      if (found != cellGlobalBCs.end()) {
        // require at least 1 cell for global BC
        if (found->second > 0) {
          mHistManager.fill(HIST("hBCEmcalCellContent"), bcID);
          if (isEMCALreadout) {
            mHistManager.fill(HIST("hBCEMCalReadoutAndEmcalCellContent"), bcID);
          } else {
            mHistManager.fill(HIST("hBCNotEMCalReadoutButEmcalCellContent"), bcID);
            auto cellsInBC = cells.sliceBy(cellsPerFoundBC, bc.globalIndex());
            for (const auto& cell : cellsInBC) {
              mHistManager.fill(HIST("hAmplitudevsCellTimeNoReadout"), cell.time(), cell.amplitude());
            }
          }
        }
      }

      auto collisionsGrouped = collisions.sliceBy(perFoundBC, bc.globalIndex());
      int collisionStatus = -1;
      if (collisionsGrouped.size() == 0) {
        collisionStatus = 0;
      } else if (collisionsGrouped.size() == 1) {
        collisionStatus = 1;
      } else {
        collisionStatus = 2;
      }

      if (bc.selection_bit(aod::evsel::kIsTriggerTVX)) {
        mHistManager.fill(HIST("hBCTVX"), bcID);
        mHistManager.fill(HIST("hBCCollisionCounter_TVX"), bcID, collisionStatus);
      }

      if (collisionStatus >= 0) {
        mHistManager.fill(HIST("hCollisionMatching"), collisionStatus);
        if (isEMCALreadout) {
          mHistManager.fill(HIST("hCollisionMatchingReadout"), collisionStatus);
          if (!bc.selection_bit(aod::evsel::kIsTriggerTVX)) {
            mHistManager.fill(HIST("hBCNoTVXEmcalReadout"), bcID);
          }
          // various triggers
          if (bc.alias_bit(kTVXinEMC)) {
            mHistManager.fill(HIST("hCollisionMatchingMB"), collisionStatus);
          }
          if (bc.alias_bit(kEMC7)) {
            mHistManager.fill(HIST("hCollisionMatching0EMC"), collisionStatus);
          }
          if (bc.alias_bit(kDMC7)) {
            mHistManager.fill(HIST("hCollisionMatching0DMC"), collisionStatus);
          }
          if (bc.alias_bit(kEG1)) {
            mHistManager.fill(HIST("hCollisionMatchingEG1"), collisionStatus);
          }
          if (bc.alias_bit(kDG1)) {
            mHistManager.fill(HIST("hCollisionMatchingDG1"), collisionStatus);
          }
          if (bc.alias_bit(kEG2)) {
            mHistManager.fill(HIST("hCollisionMatchingEG2"), collisionStatus);
          }
          if (bc.alias_bit(kDG2)) {
            mHistManager.fill(HIST("hCollisionMatchingDG2"), collisionStatus);
          }
          if (bc.alias_bit(kEJ1)) {
            mHistManager.fill(HIST("hCollisionMatchingEJ1"), collisionStatus);
          }
          if (bc.alias_bit(kDJ1)) {
            mHistManager.fill(HIST("hCollisionMatchingDJ1"), collisionStatus);
          }
          if (bc.alias_bit(kEJ2)) {
            mHistManager.fill(HIST("hCollisionMatchingEJ2"), collisionStatus);
          }
          if (bc.alias_bit(kDJ2)) {
            mHistManager.fill(HIST("hCollisionMatchingDJ2"), collisionStatus);
          }
        }
      }
      if (collisionStatus > 0) {
        mHistManager.fill(HIST("hBCCollisions"), bcID);
      }
    }
  }

  /// Run 3 only: compare EMCal trigger aliases with CTP trigger classes and CTP inputs for all BCs, independent of the BC selection.
  /// Requires the CTP configuration and the trigger aliases in CCDB for every run, a missing object is fatal.
  void processCTPComparison(BCEvSelsCTP const& bcs)
  {
    for (const auto& bc : bcs) {
      compareTriggers(bc, bc.globalBC() % 3564);
    }
  }
  PROCESS_SWITCH(EmcEventSelectionQA, processCTPComparison, "Run 3 only: compare EMCal trigger aliases with CTP trigger classes and CTP inputs", false);

  void initCollisionHistogram(TH1* hist)
  {
    // Beautify collision type lables
    hist->GetXaxis()->SetTitle("Collision status");
    hist->GetXaxis()->SetBinLabel(1, "No vertex");
    hist->GetXaxis()->SetBinLabel(2, "1 vertex");
    hist->GetXaxis()->SetBinLabel(3, "Pileup");
    hist->GetYaxis()->SetTitle("Number of BCs");
  }
};

o2::framework::WorkflowSpec defineDataProcessing(o2::framework::ConfigContext const& context)
{
  return o2::framework::WorkflowSpec{
    o2::framework::adaptAnalysisTask<EmcEventSelectionQA>(context)};
}
