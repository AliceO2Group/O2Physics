// Copyright 2019-2022 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

/// \file collisionBuilder.h
/// \brief collision builder
/// \author Anton Riedel, TU München, anton.riedel@cern.ch

#ifndef PWGCF_FEMTO_CORE_COLLISIONBUILDER_H_
#define PWGCF_FEMTO_CORE_COLLISIONBUILDER_H_

#include "PWGCF/Femto/Core/baseSelection.h"
#include "PWGCF/Femto/Core/dataTypes.h"
#include "PWGCF/Femto/Core/femtoUtils.h"
#include "PWGCF/Femto/Core/modes.h"
#include "PWGCF/Femto/Core/selectionContainer.h"
#include "PWGCF/Femto/DataModel/FemtoTables.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/CCDB/RCTSelectionFlags.h"
#include "Common/Core/RecoDecay.h"
#include "Common/Core/Zorro.h"

#include <DataFormatsParameters/GRPMagField.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/Logger.h>

#include <TH1.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <random>
#include <string>
#include <unordered_map>
#include <vector>

namespace o2::analysis::femto::collisionbuilder
{
// configurables for collision selection
struct ConfCollisionFilters : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("CollisionFilter");
  o2::framework::Configurable<float> vtxZMin{"vtxZMin", -10.f, "Minimum vertex Z position (cm)"};
  o2::framework::Configurable<float> vtxZMax{"vtxZMax", 10.f, "Maximum vertex Z position (cm)"};
  o2::framework::Configurable<float> multMin{"multMin", 0.f, "Minimum multiplicity"};
  o2::framework::Configurable<float> multMax{"multMax", 5000.f, "Maximum multiplicity"};
  o2::framework::Configurable<float> centMin{"centMin", 0.f, "Minimum centrality (multiplicity percentile)"};
  o2::framework::Configurable<float> centMax{"centMax", 100.f, "Maximum centrality (multiplicity percentile)"};
  o2::framework::Configurable<float> sphericityMin{"sphericityMin", 0.f, "Minimum sphericity"};
  o2::framework::Configurable<float> sphericityMax{"sphericityMax", 1.f, "Maximum sphericity"};
  o2::framework::Configurable<int> magFieldMin{"magFieldMin", -5, "Minimum magnetic field strength (kG)"};
  o2::framework::Configurable<int> magFieldMax{"magFieldMax", 5, "Maximum magnetic field strength (kG)"};
  o2::framework::Configurable<int> subGeneratorId{"subGeneratorId", -1, "MC ONLY: Sub-generator ID to keep (0 = MB). Only applied if >= 0; set to -1 (default) to disable and keep all sub-generators"};
};

struct ConfCollisionBits : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("CollisionBits");
  o2::framework::Configurable<bool> passThrough{"passThrough", false, "If true, all collisions are passed through. Bits for all enabled (non-zero) selection flags are stored, disabled flags (0) are not."};
  o2::framework::Configurable<int> sel8{"sel8", 1, "Use sel8 (-1: stored in bitmask; 0 off; 1 on)"};
  o2::framework::Configurable<int> rctFlags{"rctFlags", 1, "RCT flags ok, checker configured via CollisionRctFlags (-1: stored in bitmask; 0 off; 1 on)"};
  o2::framework::Configurable<int> noSameBunchPileup{"noSameBunchPileup", 0, "Reject collisions in case of pileup with another collision in the same foundBC (-1: stored in bitmask; 0 off; 1 on)"};
  o2::framework::Configurable<int> isVertexItsTpc{"isVertexItsTpc", 0, "At least one ITS-TPC track found for the vertex (-1: stored in bitmask; 0 off; 1 on)"};
  o2::framework::Configurable<int> isGoodZvtxFt0VsPv{"isGoodZvtxFt0VsPv", 0, "small difference between z-vertex from PV and from FT0 (-1: stored in bitmask; 0 off; 1 on)"};
  o2::framework::Configurable<int> noCollInTimeRangeNarrow{"noCollInTimeRangeNarrow", 0, "no other collisions in specified time range (narrower than Strict)(-1: stored in bitmask; 0 off; 1 on)"};
  o2::framework::Configurable<int> noCollInTimeRangeStrict{"noCollInTimeRangeStrict", 0, "no other collisions in specified time range strict (-1: stored in bitmask; 0 off; 1 on)"};
  o2::framework::Configurable<int> noCollInTimeRangeStandard{"noCollInTimeRangeStandard", 0, "no other collisions in specified time range with per-collision multiplicity above threshold (-1: stored in bitmask; 0 off; 1 on)"};
  o2::framework::Configurable<int> noCollInRofStrict{"noCollInRofStrict", 0, "no other collisions in this Readout Frame strict (-1: stored in bitmask; 0 off; 1 on)"};
  o2::framework::Configurable<int> noCollInRofStandard{"noCollInRofStandard", 0, "no other collisions in this Readout Frame with per-collision multiplicity above threshold (-1: stored in bitmask; 0 off; 1 on)"};
  o2::framework::Configurable<int> noHighMultCollInPrevRof{"noHighMultCollInPrevRof", 0, "veto an event if FT0C amplitude in previous ITS ROF is above threshold (-1: stored in bitmask; 0 off; 1 on)"};
  o2::framework::Configurable<int> isGoodItsLayer3{"isGoodItsLayer3", 0, "number of inactive chips on ITS layer 3 is below maximum allowed value (-1: stored in bitmask; 0 off; 1 on)"};
  o2::framework::Configurable<int> isGoodItsLayer0123{"isGoodItsLayer0123", 0, "numbers of inactive chips on ITS layers 0-3 are below maximum allowed values (-1: stored in bitmask; 0 off; 1 on)"};
  o2::framework::Configurable<int> isGoodItsLayerAll{"isGoodItsLayerAll", 0, "numbers of inactive chips on all ITS layers are below maximum allowed values (-1: stored in bitmask; 0 off; 1 on)"};
  o2::framework::Configurable<int> qvecCalibrated{"qvecCalibrated", 0, "Q-vector calibrated and FT0 amplitude > 0. Usually redundant with a calibration and centrality 0-100% (-1: stored in bitmask; 0 off; 1 on)"};
  o2::framework::Configurable<std::vector<float>> occupancyMin{"occupancyMin", {}, "Minimum occupancy"};
  o2::framework::Configurable<std::vector<float>> occupancyMax{"occupancyMax", {}, "Maximum occupancy"};
  o2::framework::Configurable<std::vector<float>> sphericityMin{"sphericityMin", {}, "Minimum sphericity"};
  o2::framework::Configurable<std::vector<float>> sphericityMax{"sphericityMax", {}, "Maximum sphericity"};
  o2::framework::Configurable<std::vector<std::string>> triggers{"triggers", {}, "List of all triggers to be used"};
  o2::framework::Configurable<int> triggerBcTolerance{"triggerBcTolerance", 100, "Tolerance for +-(bc range) around triggered collisions"};
  o2::framework::Configurable<int> eventPlaneAngleDetector{"eventPlaneAngleDetector", 0, "Detector used to estimate the event plane angle: 0 -> FT0C, 1 -> FT0A"};
  o2::framework::Configurable<int> qvecDetector{"qvecDetector", 0, "Detector used to estimate the Q-vector: 0 -> FT0C, 1 -> FT0A"};
  o2::framework::Configurable<int> qvecHarmonic{"qvecHarmonic", 2, "Harmonic n of the Q-vector and event plane angle Psi_n: 2 -> elliptic, 3 -> triangular"};
};

struct ConfCcdb : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("ConfCcdb");
  o2::framework::Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "URL to ccdb"};
  o2::framework::Configurable<std::string> grpPath{"grpPath", "GLO/Config/GRPMagField", "Path to GRP object (Run3 -> GLO/Config/GRPMagField, Run2 -> GLO/GRP/GRP)"};
  o2::framework::Configurable<std::string> triggerPath{"triggerPath", "EventFiltering/Zorro/", "CCDB path for trigger information"};
  o2::framework::Configurable<int> magFieldForced{"magFieldForced", 0, "Force value for magnetic field (kG). This will skip calls to the ccdb. Deactivate by setting value to 0"};
};

struct ConfCollisionRctFlags : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("CollisionRctFlags");
  o2::framework::Configurable<std::string> label{"label", std::string("CBT_hadronPID"), "Which RCT flag to check"};
  o2::framework::Configurable<bool> useZdc{"useZdc", false, "Whether to use ZDC (only use for PbPb)"};
  o2::framework::Configurable<bool> treatLimitedAcceptanceAsBad{"treatLimitedAcceptanceAsBad", false, "Whether to treat limited acceptance as bad or not"};
};

// configurables for collision selection
struct ConfCollisionSelection : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("CollisionSelection");
  o2::framework::Configurable<float> vtxZMin{"vtxZMin", -10.f, "Minimum vertex Z position (cm)"};
  o2::framework::Configurable<float> vtxZMax{"vtxZMax", 10.f, "Maximum vertex Z position (cm)"};
  o2::framework::Configurable<float> multMin{"multMin", 0.f, "Minimum multiplicity"};
  o2::framework::Configurable<float> multMax{"multMax", 5000.f, "Maximum multiplicity"};
  o2::framework::Configurable<float> centMin{"centMin", 0.f, "Minimum centrality (multiplicity percentile)"};
  o2::framework::Configurable<float> centMax{"centMax", 100.f, "Maximum centrality (multiplicity percentile)"};
  o2::framework::Configurable<int> magFieldMin{"magFieldMin", -5, "Minimum magnetic field strength (kG)"};
  o2::framework::Configurable<int> magFieldMax{"magFieldMax", 5, "Maximum magnetic field strength (kG)"};
  o2::framework::Configurable<datatypes::CollisionMaskType> collisionMask{"collisionMask", 0x0, "Bitmask for collision"};
};

/// enum for all collision selections
enum CollisionSels {
  // collision selection flags
  kSel8,                      ///< Sel8
  kRctFlags,                  ///< RCT flags ok
  kNoSameBunchPileUp,         ///< Reject collisions in case of pileup with another collision in the same foundBC
  kIsVertexItsTpc,            ///< At least one ITS-TPC track found for the vertex
  kIsGoodZvtxFt0VsPv,         ///< small difference between z-vertex from PV and from FT0
  kNoCollInTimeRangeNarrow,   ///< no other collisions in specified time range (narrower than Strict)
  kNoCollInTimeRangeStrict,   ///< no other collisions in specified time range strict
  kNoCollInTimeRangeStandard, ///< no other collisions in specified time range
  kNoCollInRofStrict,         ///< no other collisions in this Readout Frame strict
  kNoCollInRofStandard,       ///< no other collisions in this Readout Frame
  kNoHighMultCollInPrevRof,   ///< veto an event if FT0C amplitude in previous ITS ROF is above threshold
  kIsGoodItsLayer3,           ///< number of inactive chips on ITS layer 3 is below maximum allowed value
  kIsGoodItsLayer0123,        ///< numbers of inactive chips on ITS layers 0-3 are below maximum allowed values
  kIsGoodItsLayerAll,         ///< numbers of inactive chips on all ITS layers are below maximum allowed values
  kOccupancyMin,              ///< Min. occupancy
  kOccupancyMax,              ///< Max. occupancy
  kSphericityMin,             ///< Min. sphericity
  kSphericityMax,             ///< Max. sphericity
  kQvecCalibrated,            ///< Q-vector calibrated and with non-zero amplitude in the detectors used for q and Psi

  kTriggers,

  kCollisionSelsMax
};

inline constexpr char ColSelHistName[] = "hCollisionSelection";
inline constexpr char GenCollisionSelHistName[] = "hGenCollisionSelection";
const char colSelsName[] = "Collision Selection Object";
const std::unordered_map<CollisionSels, std::string> collisionSelectionNames = {
  {kSel8, "Sel8"},
  {kRctFlags, "RCT flags ok"},
  {kNoSameBunchPileUp, "No same bunch pileup"},
  {kIsVertexItsTpc, "Is vertex ITS TPC"},
  {kIsGoodZvtxFt0VsPv, "Is good zvtx FT0 vs PV"},
  {kNoCollInTimeRangeNarrow, "No collision in time range narrow"},
  {kNoCollInTimeRangeStrict, "No collision in time range strict"},
  {kNoCollInTimeRangeStandard, "No collision in time range standard"},
  {kNoCollInRofStrict, "No collision in ROF strict"},
  {kNoCollInRofStandard, "No collision in ROF standard"},
  {kNoHighMultCollInPrevRof, "No high mult collisions in previous ROF"},
  {kIsGoodItsLayer3, "Is good ITS layer 3"},
  {kIsGoodItsLayer0123, "Is good ITS layer 0-3"},
  {kIsGoodItsLayerAll, "Is good ITS layer all"},
  {kOccupancyMin, "Minimum Occupancy"},
  {kOccupancyMax, "Maximum Occupancy"},
  {kSphericityMin, "Minimum Sphericity"},
  {kSphericityMax, "Maximum Sphericity"},
  {kQvecCalibrated, "Q-vector calibrated"},
  {kTriggers, "Triggers"}};

/// enum for all collision pre-filters (evaluated in checkFilters, before the selection bitmask)
enum CollisionFilters {
  kFilterVtxZMin,
  kFilterVtxZMax,
  kFilterMultMin,
  kFilterMultMax,
  kFilterCentMin,
  kFilterCentMax,
  kFilterMagFieldMin,
  kFilterMagFieldMax,
  kFilterSphericityMin,
  kFilterSphericityMax,
  kFilterCollisionFiltersMax
};

inline constexpr char CollisionFilterHistName[] = "hCollisionFilters";
const std::unordered_map<CollisionFilters, std::string> collisionFilterNames = {
  {kFilterVtxZMin, "vtxZMin"},
  {kFilterVtxZMax, "vtxZMax"},
  {kFilterMultMin, "multMin"},
  {kFilterMultMax, "multMax"},
  {kFilterCentMin, "centMin"},
  {kFilterCentMax, "centMax"},
  {kFilterMagFieldMin, "magFieldMin"},
  {kFilterMagFieldMax, "magFieldMax"},
  {kFilterSphericityMin, "sphericityMin"},
  {kFilterSphericityMax, "sphericityMax"}};

template <auto& SelectionHistName, auto& FilterHistName>
class CollisionSelection : public baseselection::BaseSelection<float, o2::analysis::femto::datatypes::CollisionMaskType, kCollisionSelsMax>
{
 public:
  CollisionSelection() = default;
  ~CollisionSelection() override = default;

  /// \brief Configure the collision selection: kinematic/quality filters, RCT flag checker,
  ///        trigger (Zorro) setup, and the selection bitmask.
  /// \param registry Histogram registry.
  /// \param filter ConfCollisionFilters (kinematic/quality pre-filter bounds).
  /// \param config ConfCollisionBits (selection bits + trigger list + event shape settings).
  /// \param confRct ConfCollisionRctFlags (RCT flag checker configuration, used if CollisionBits.rctFlags != 0).
  /// \param confCcdb ConfCcdb (needed for the trigger CCDB path).
  template <typename T1, typename T2, typename T3, typename T4>
  void configure(o2::framework::HistogramRegistry* registry, T1 const& filter, T2 const& config, T3 const& confRct, T4 const& confCcdb)
  {
    this->init(config.passThrough.value);

    // filters
    mVtxZMin = filter.vtxZMin.value;
    mVtxZMax = filter.vtxZMax.value;
    mMagFieldMin = filter.magFieldMin.value;
    mMagFieldMax = filter.magFieldMax.value;
    mMultMin = filter.multMin.value;
    mMultMax = filter.multMax.value;
    mCentMin = filter.centMin.value;
    mCentMax = filter.centMax.value;
    mSphericityMin = filter.sphericityMin.value;
    mSphericityMax = filter.sphericityMax.value;

    // RCT flag checker, only needed if the rct selection is enabled
    mUseRctFlags = config.rctFlags.value != 0;
    if (mUseRctFlags) {
      LOG(info) << "Init RCT flag checker with label: " << confRct.label.value << "; use ZDC: " << confRct.useZdc.value << "; Limited acceptance is bad: " << confRct.treatLimitedAcceptanceAsBad.value;
      mRctFlagsChecker.init(confRct.label.value, confRct.useZdc.value, confRct.treatLimitedAcceptanceAsBad.value);
    }

    // trigger (Zorro) setup
    if (!config.triggers.value.empty()) {
      mUseTrigger = true;
      mTriggerBcTolerance = config.triggerBcTolerance.value;
      for (size_t i = 0; i < config.triggers.value.size(); ++i) {
        mTriggerNames += config.triggers.value[i];
        if (i != config.triggers.value.size() - 1) {
          mTriggerNames += ",";
        }
      }
      mZorro.setBaseCCDBPath(confCcdb.triggerPath.value);
    }

    // event shape
    mEventPlaneAngleDetector = static_cast<modes::EventShapeDetector>(config.eventPlaneAngleDetector.value);
    if (mEventPlaneAngleDetector >= modes::EventShapeDetector::kEventShapeDetectorLast) {
      LOG(fatal) << "Detector " << static_cast<int>(mEventPlaneAngleDetector) << " for event plane angle is not supported";
    }

    mQvecDetector = static_cast<modes::EventShapeDetector>(config.qvecDetector.value);
    if (mQvecDetector >= modes::EventShapeDetector::kEventShapeDetectorLast) {
      LOG(fatal) << "Detector " << static_cast<int>(mQvecDetector) << " for q-vector is not supported";
    }

    mQvecHarmonic = static_cast<modes::QvecHarmonic>(config.qvecHarmonic.value);
    if (mQvecHarmonic < modes::QvecHarmonic::kN2 || mQvecHarmonic >= modes::QvecHarmonic::kQvecHarmonicLast) {
      LOG(fatal) << "Harmonic " << static_cast<int>(mQvecHarmonic) << " is not supported";
    }

    this->addSelection(kSel8, collisionSelectionNames.at(kSel8), config.sel8.value);
    this->addSelection(kRctFlags, collisionSelectionNames.at(kRctFlags), config.rctFlags.value);
    this->addComments(kRctFlags, "label = " + confRct.label.value + "; useZdc = " + std::to_string(confRct.useZdc.value) + "; treatLimitedAcceptanceAsBad = " + std::to_string(confRct.treatLimitedAcceptanceAsBad.value));
    this->addSelection(kNoSameBunchPileUp, collisionSelectionNames.at(kNoSameBunchPileUp), config.noSameBunchPileup.value);
    this->addSelection(kIsVertexItsTpc, collisionSelectionNames.at(kIsVertexItsTpc), config.isVertexItsTpc.value);
    this->addSelection(kIsGoodZvtxFt0VsPv, collisionSelectionNames.at(kIsGoodZvtxFt0VsPv), config.isGoodZvtxFt0VsPv.value);
    this->addSelection(kNoCollInTimeRangeNarrow, collisionSelectionNames.at(kNoCollInTimeRangeNarrow), config.noCollInTimeRangeNarrow.value);
    this->addSelection(kNoCollInTimeRangeStrict, collisionSelectionNames.at(kNoCollInTimeRangeStrict), config.noCollInTimeRangeStrict.value);
    this->addSelection(kNoCollInTimeRangeStandard, collisionSelectionNames.at(kNoCollInTimeRangeStandard), config.noCollInTimeRangeStandard.value);
    this->addSelection(kNoCollInRofStrict, collisionSelectionNames.at(kNoCollInRofStrict), config.noCollInRofStrict.value);
    this->addSelection(kNoCollInRofStandard, collisionSelectionNames.at(kNoCollInRofStandard), config.noCollInRofStandard.value);
    this->addSelection(kNoHighMultCollInPrevRof, collisionSelectionNames.at(kNoHighMultCollInPrevRof), config.noHighMultCollInPrevRof.value);
    this->addSelection(kIsGoodItsLayer3, collisionSelectionNames.at(kIsGoodItsLayer3), config.isGoodItsLayer3.value);
    this->addSelection(kIsGoodItsLayer0123, collisionSelectionNames.at(kIsGoodItsLayer0123), config.isGoodItsLayer0123.value);
    this->addSelection(kIsGoodItsLayerAll, collisionSelectionNames.at(kIsGoodItsLayerAll), config.isGoodItsLayerAll.value);
    this->addSelection(kOccupancyMin, collisionSelectionNames.at(kOccupancyMin), config.occupancyMin.value, limits::kLowerLimit, true, true, false);
    this->addSelection(kOccupancyMax, collisionSelectionNames.at(kOccupancyMax), config.occupancyMax.value, limits::kUpperLimit, true, true, false);
    this->addSelection(kSphericityMin, collisionSelectionNames.at(kSphericityMin), config.sphericityMin.value, limits::kLowerLimit, true, true, false);
    this->addSelection(kSphericityMax, collisionSelectionNames.at(kSphericityMax), config.sphericityMax.value, limits::kUpperLimit, true, true, false);
    this->addSelection(kQvecCalibrated, collisionSelectionNames.at(kQvecCalibrated), config.qvecCalibrated.value);

    std::vector<float> triggerValues(config.triggers.value.size(), 1.f);
    this->addSelection(kTriggers, collisionSelectionNames.at(kTriggers), triggerValues, limits::kEqualArray, false, false, true);
    this->addComments(kTriggers, config.triggers.value);

    this->setupSelectionHistogram<SelectionHistName>(registry);
    this->template setupFilterHistogram<FilterHistName>(
      registry,
      {
        {collisionFilterNames.at(kFilterVtxZMin), mVtxZMin},
        {collisionFilterNames.at(kFilterVtxZMax), mVtxZMax},
        {collisionFilterNames.at(kFilterMultMin), mMultMin},
        {collisionFilterNames.at(kFilterMultMax), mMultMax},
        {collisionFilterNames.at(kFilterCentMin), mCentMin},
        {collisionFilterNames.at(kFilterCentMax), mCentMax},
        {collisionFilterNames.at(kFilterMagFieldMin), mMagFieldMin},
        {collisionFilterNames.at(kFilterMagFieldMax), mMagFieldMax},
        {collisionFilterNames.at(kFilterSphericityMin), mSphericityMin},
        {collisionFilterNames.at(kFilterSphericityMax), mSphericityMax},
      });
  }

  /// \brief Initialize the Zorro trigger machinery for a new run. No-op if no triggers configured.
  template <typename T1, typename T2>
  void initTrigger(int runNumber, uint64_t timestamp, T1& ccdb, T2& histRegistry)
  {
    if (!mUseTrigger) {
      return;
    }
    LOG(info) << "Init Zorro with Run Number: " << runNumber << "; timestamp: " << timestamp << "; Trigger Names: " << mTriggerNames;
    mZorro.initCCDB(ccdb.service, runNumber, timestamp, mTriggerNames, mTriggerBcTolerance);
    mZorro.populateHistRegistry(histRegistry, runNumber);
  }

  /// \brief Fetch trigger-of-interest decisions for the given global BC. Empty if no triggers configured.
  template <typename T>
  std::vector<bool> getTriggerDecisions(T globalBC)
  {
    if (!mUseTrigger) {
      return {};
    }
    return mZorro.getTriggerOfInterestResults(globalBC, mTriggerBcTolerance);
  }

  void setMagneticField(int MagField)
  {
    mMagField = MagField;
  }

  [[nodiscard]] int getMagneticField()
  {
    return mMagField;
  }

  template <typename T>
  void setSphericity(T const& tracks)
  {
    mSphericity = computeSphericity(tracks);
  }

  [[nodiscard]] float getSphericity() const { return mSphericity; }

  template <modes::System system, typename T>
  void setCentrality(const T& col)
  {
    if constexpr (modes::isFlagSet(system, modes::System::kPP)) {
      mCentrality = col.centFT0M();
    }
    if constexpr (modes::isFlagSet(system, modes::System::kPbPb)) {
      mCentrality = col.centFT0C();
    }
  }
  [[nodiscard]] float getCentrality() const { return mCentrality; }

  template <modes::System system, typename T>
  void setMultiplicity(const T& col)
  {
    if constexpr (modes::isFlagSet(system, modes::System::kPP)) {
      mMultiplicity = col.multNTracksPV();
    }
    if constexpr (modes::isFlagSet(system, modes::System::kPbPb)) {
      // change multiplicity estimator for PbPb?
      mMultiplicity = col.multNTracksPV();
    }
  }
  [[nodiscard]] float getMultiplicity() const { return mMultiplicity; }

  /// \brief Reduced flow vector |q_n| = |Q_n| * sqrt(M) for the configured detector and harmonic
  template <modes::System system, typename T>
  void setQvector(T const& col)
  {
    // the Q-vector producer stores raw Q-vectors without any correction for collisions outside its calibrated centrality
    // range (isCalibrated = false) and -999 for the components if the amplitude of a detector is (almost) zero. Such
    // collisions can still contain good particles, so they are only flagged by kQvecCalibrated, which is either stored as a
    // bit (-1) or used as a filter (1)
    auto hasAmplitude = [&col](modes::EventShapeDetector detector) {
      return (detector == modes::EventShapeDetector::kFT0C ? col.sumAmplFT0C() : col.sumAmplFT0A()) > QvecMinAmplitude;
    };
    mQvecCalibrated = col.isCalibrated() && hasAmplitude(mQvecDetector) && hasAmplitude(mEventPlaneAngleDetector);
    const auto index = static_cast<std::size_t>(static_cast<int>(mQvecHarmonic) - 2); // n=2 -> 0, n=3 -> 1
    switch (mQvecDetector) {
      case modes::EventShapeDetector::kFT0C:
        mQvec = computeReducedQvec(col.qvecFT0CReVec(), col.qvecFT0CImVec(), col.sumAmplFT0C(), index);
        break;
      case modes::EventShapeDetector::kFT0A:
        mQvec = computeReducedQvec(col.qvecFT0AReVec(), col.qvecFT0AImVec(), col.sumAmplFT0A(), index);
        break;
      default:
        LOG(fatal) << "Invalid detector for q-vector";
        break;
    }
  }
  [[nodiscard]] float getQvector() const { return mQvec; }
  void resetQvecCalibrated() { mQvecCalibrated = false; }

  /// \brief Event plane angle Psi_n in [0, 2pi/n) for the configured detector and harmonic
  template <modes::System system, typename T>
  void setEventPlane(T const& col)
  {
    const int harmonic = static_cast<int>(mQvecHarmonic);
    const auto index = static_cast<std::size_t>(harmonic - 2); // n=2 -> 0, n=3 -> 1
    switch (mEventPlaneAngleDetector) {
      case modes::EventShapeDetector::kFT0C:
        mEventPlane = computeEventPlane(col.qvecFT0CReVec(), col.qvecFT0CImVec(), index, harmonic);
        break;
      case modes::EventShapeDetector::kFT0A:
        mEventPlane = computeEventPlane(col.qvecFT0AReVec(), col.qvecFT0AImVec(), index, harmonic);
        break;
      default:
        LOG(fatal) << "Invalid detector for event plane angle";
        break;
    }
  }
  [[nodiscard]] float getEventPlane() const { return mEventPlane; }

  /// \brief Evaluate all pre-filters (kinematics, quality, RCT flags) for a collision candidate,
  ///        filling one filter-histogram bin per bound plus the "All analyzed"/"All passed" summary bins.
  template <typename T>
  bool checkFilters(T const& col) const
  {
    bool pass = true;
    bool p = false;

    p = col.posZ() >= mVtxZMin;
    this->template fillFilter<FilterHistName>(kFilterVtxZMin, p);
    pass &= p;

    p = col.posZ() <= mVtxZMax;
    this->template fillFilter<FilterHistName>(kFilterVtxZMax, p);
    pass &= p;

    p = mMultiplicity >= mMultMin;
    this->template fillFilter<FilterHistName>(kFilterMultMin, p);
    pass &= p;

    p = mMultiplicity <= mMultMax;
    this->template fillFilter<FilterHistName>(kFilterMultMax, p);
    pass &= p;

    p = mCentrality >= mCentMin;
    this->template fillFilter<FilterHistName>(kFilterCentMin, p);
    pass &= p;

    p = mCentrality <= mCentMax;
    this->template fillFilter<FilterHistName>(kFilterCentMax, p);
    pass &= p;

    p = mMagField >= mMagFieldMin;
    this->template fillFilter<FilterHistName>(kFilterMagFieldMin, p);
    pass &= p;

    p = mMagField <= mMagFieldMax;
    this->template fillFilter<FilterHistName>(kFilterMagFieldMax, p);
    pass &= p;

    p = mSphericity >= mSphericityMin;
    this->template fillFilter<FilterHistName>(kFilterSphericityMin, p);
    pass &= p;

    p = mSphericity <= mSphericityMax;
    this->template fillFilter<FilterHistName>(kFilterSphericityMax, p);
    pass &= p;

    this->template fillFilterSummary<FilterHistName>(pass);

    return this->isPassThrough() || pass;
  }

  template <typename T>
  void applySelections(T const& col, std::vector<bool> const& triggerDecisions)
  {
    this->reset();

    // casting bool to float guarantees false -> 0 and true -> 1
    // and we check for equality to 1, so evaluation succeeds if the selection bit is true
    this->evaluateObservable(kSel8, static_cast<float>(col.sel8()));
    this->evaluateObservable(kNoSameBunchPileUp, static_cast<float>(col.selection_bit(o2::aod::evsel::kNoSameBunchPileup)));
    this->evaluateObservable(kIsVertexItsTpc, static_cast<float>(col.selection_bit(o2::aod::evsel::kIsVertexITSTPC)));
    this->evaluateObservable(kIsGoodZvtxFt0VsPv, static_cast<float>(col.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV)));
    this->evaluateObservable(kNoCollInTimeRangeNarrow, static_cast<float>(col.selection_bit(o2::aod::evsel::kNoCollInTimeRangeNarrow)));
    this->evaluateObservable(kNoCollInTimeRangeStrict, static_cast<float>(col.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStrict)));
    this->evaluateObservable(kNoCollInTimeRangeStandard, static_cast<float>(col.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStandard)));
    this->evaluateObservable(kNoCollInRofStrict, static_cast<float>(col.selection_bit(o2::aod::evsel::kNoCollInRofStrict)));
    this->evaluateObservable(kNoCollInRofStandard, static_cast<float>(col.selection_bit(o2::aod::evsel::kNoCollInRofStandard)));
    this->evaluateObservable(kNoHighMultCollInPrevRof, static_cast<float>(col.selection_bit(o2::aod::evsel::kNoHighMultCollInPrevRof)));
    this->evaluateObservable(kIsGoodItsLayer3, static_cast<float>(col.selection_bit(o2::aod::evsel::kIsGoodITSLayer3)));
    this->evaluateObservable(kIsGoodItsLayer0123, static_cast<float>(col.selection_bit(o2::aod::evsel::kIsGoodITSLayer0123)));
    this->evaluateObservable(kIsGoodItsLayerAll, static_cast<float>(col.selection_bit(o2::aod::evsel::kIsGoodITSLayersAll)));
    // checker is only initialized if the rct selection is enabled
    if (mUseRctFlags) {
      this->evaluateObservable(kRctFlags, static_cast<float>(mRctFlagsChecker(col)));
    }

    this->evaluateObservable(kOccupancyMin, col.trackOccupancyInTimeRange());
    this->evaluateObservable(kOccupancyMax, col.trackOccupancyInTimeRange());
    this->evaluateObservable(kSphericityMin, mSphericity);
    this->evaluateObservable(kSphericityMax, mSphericity);
    this->evaluateObservable(kQvecCalibrated, static_cast<float>(mQvecCalibrated));

    // for the trigger we need to pass an vector of 0 (false) and 1 (true) for all configured trigger selections
    if (!triggerDecisions.empty()) {
      std::vector<float> trigger(triggerDecisions.size());
      std::transform(triggerDecisions.begin(), triggerDecisions.end(), trigger.begin(), [](bool b) { return b ? 1.0f : 0.0f; });
      this->evaluateObservable(kTriggers, trigger);
    }

    this->assembleBitmask<SelectionHistName>();
  }

 protected:
  template <typename T>
  float computeSphericity(T const& tracks)
  {
    const int64_t minNumberTracks = 2;
    const double maxSphericity = 2.f;
    if (tracks.size() <= minNumberTracks) {
      return maxSphericity;
    }
    // Initialize the transverse momentum tensor components
    double sxx = 0.;
    double syy = 0.;
    double sxy = 0.;
    double sumPt = 0.;
    // Loop over the tracks to compute the tensor components
    for (const auto& track : tracks) {
      sxx += (track.px() * track.px()) / track.pt();
      syy += (track.py() * track.py()) / track.pt();
      sxy += (track.px() * track.py()) / track.pt();
      sumPt += track.pt();
    }
    sxx /= sumPt;
    syy /= sumPt;
    sxy /= sumPt;
    // Compute the eigenvalues (real values)
    double lambda1 = ((sxx + syy) + std::sqrt((sxx + syy) * (sxx + syy) - 4. * (sxx * syy - sxy * sxy))) / 2.;
    double lambda2 = ((sxx + syy) - std::sqrt((sxx + syy) * (sxx + syy) - 4. * (sxx * syy - sxy * sxy))) / 2.;
    if (lambda1 <= 0. || lambda2 <= 0.) {
      return maxSphericity;
    }
    // Compute sphericity
    return static_cast<float>(2. * lambda2 / (lambda1 + lambda2));
  }

  /// \brief |q_n| = |Q_n| * sqrt(M); returns 0 for non-positive amplitude sum to avoid NaN
  template <typename TRe, typename TIm>
  static float computeReducedQvec(TRe const& re, TIm const& im, float sumAmpl, std::size_t index)
  {
    if (index >= re.size() || index >= im.size()) {
      LOG(fatal) << "Requested Q-vector harmonic index " << index << " but only " << re.size() << " harmonics are stored";
    }
    if (!(sumAmpl > 0.f)) {
      return 0.f;
    }
    return static_cast<float>(std::hypot(re[index], im[index]) * std::sqrt(sumAmpl));
  }

  /// \brief Psi_n = atan2(Im Q_n, Re Q_n) / n, constrained to [0, 2pi/n)
  template <typename TRe, typename TIm>
  static float computeEventPlane(TRe const& re, TIm const& im, std::size_t index, int harmonic)
  {
    if (index >= re.size() || index >= im.size()) {
      LOG(fatal) << "Requested Q-vector harmonic index " << index << " but only " << re.size() << " harmonics are stored";
    }
    const double psi = std::atan2(static_cast<double>(im[index]), static_cast<double>(re[index])) / static_cast<double>(harmonic);
    return static_cast<float>(RecoDecay::constrainAngle(psi, 0., static_cast<unsigned int>(harmonic)));
  }

  // filter cuts
  float mVtxZMin = -12.f;
  float mVtxZMax = 12.f;
  float mSphericityMin = 0.f;
  float mSphericityMax = 1.f;
  float mMagFieldMin = -5.f;
  float mMagFieldMax = 5.f;
  float mMultMin = 0.f;
  float mMultMax = 5000.f;
  float mCentMin = 0.f;
  float mCentMax = 100.f;

  int mMagField = 0;
  float mSphericity = 0.f;
  float mCentrality = 0.f;
  float mMultiplicity = 0.f;
  // minimum detector amplitude for a valid Q-vector, the same as in the Q-vector producer (Common/TableProducer/qVectorsTable.cxx)
  static constexpr float QvecMinAmplitude = 1.0e-8f;
  bool mQvecCalibrated = false;
  float mQvec = 0.f;
  float mEventPlane = 0.f;

  // event shape
  modes::EventShapeDetector mEventPlaneAngleDetector = modes::EventShapeDetector::kFT0C;
  modes::EventShapeDetector mQvecDetector = modes::EventShapeDetector::kFT0C;
  modes::QvecHarmonic mQvecHarmonic = modes::QvecHarmonic::kN2;

  // RCT flags
  mutable aod::rctsel::RCTFlagsChecker mRctFlagsChecker;
  bool mUseRctFlags = false; // true if CollisionBits.rctFlags != 0

  // trigger (Zorro)
  Zorro mZorro;
  bool mUseTrigger = false;
  int mTriggerBcTolerance = 100;
  std::string mTriggerNames = std::string("");
};

struct CollisionBuilderProducts : o2::framework::ProducesGroup {
  o2::framework::Produces<o2::aod::FCols> producedCollision;
  o2::framework::Produces<o2::aod::FLiteCols> producedLiteCollision;
  o2::framework::Produces<o2::aod::FColMasks> producedCollisionMask;
  o2::framework::Produces<o2::aod::FColPos> producedPositions;
  o2::framework::Produces<o2::aod::FColSphericities> producedSphericities;
  o2::framework::Produces<o2::aod::FColMults> producedMultiplicityEstimators;
  o2::framework::Produces<o2::aod::FColCents> producedCentralityEstimators;
  o2::framework::Produces<o2::aod::FColShapes> producedShapes;
  o2::framework::Produces<o2::aod::FLiteColShapes> producedLiteShapes;
};

struct ConfCollisionTables : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("CollisionTables");
  o2::framework::Configurable<int> produceCollisions{"produceCollisions", -1, "Produce Collisions (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceLiteCollisions{"produceLiteCollisions", -1, "Produce Lite Collisions (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceCollisionMasks{"produceCollisionMasks", -1, "Produce Collision Masks (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> producePositions{"producePositions", -1, "Produce Positions (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceSphericities{"produceSphericities", -1, "Produce Sphericity (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceMults{"produceMults", -1, "Produce Multiplicities (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceCents{"produceCents", -1, "Produce Centralities (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceShapes{"produceShapes", -1, "Produce Event shape variables (-1: auto; 0 off; 1 on)"};
  o2::framework::Configurable<int> produceLiteShapes{"produceLiteShapes", -1, "Produce Lite Event shape variables (-1: auto; 0 off; 1 on)"};
};

template <auto& SelectionHistName, auto& FilterHistName>
class CollisionBuilder
{
 public:
  CollisionBuilder() = default;
  ~CollisionBuilder() = default;

  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename T6>
  void init(o2::framework::HistogramRegistry* registry, T1& confFilter, T2& confBits, T3& confRct, T4& confCcdb, T5& confTable, T6& initContext)
  {
    LOG(info) << "Initialize femto collision builder...";

    mMagFieldForced = confCcdb.magFieldForced.value;
    mGrpPath = confCcdb.grpPath.value;
    mSubGeneratorId = confFilter.subGeneratorId.value;

    if (mSubGeneratorId >= 0) {
      LOG(warn) << "CollisionFilter.subGeneratorId = " << mSubGeneratorId << " is active: only collisions "
                << "whose generated collision has this exact sub-generator ID (0 = MB, >0 = injected signal) "
                << "are kept. This only makes sense for productions with an injected signal, where "
                << "sub-generator IDs distinguish the injected signal from the underlying event. General-"
                << "purpose MC never sets a sub-generator ID, so this filter silently discards the entire "
                << "sample -- with no trace in hCollisionSelection, since that histogram is filled earlier, "
                << "independent of this check. Check hGenCollisionSelection, and only use this filter on "
                << "injected-signal productions.";

      mHistRegistry = registry;
      mHistRegistry->add(static_cast<char const*>(GenCollisionSelHistName), "; ; Entries", o2::framework::HistType::kTH1F, {{2, -0.5, 1.5}});
      mHistRegistry->get<TH1>(HIST(GenCollisionSelHistName))->GetXaxis()->SetBinLabel(1, "All analyzed");
      mHistRegistry->get<TH1>(HIST(GenCollisionSelHistName))->GetXaxis()->SetBinLabel(2, "Passed sub-generator ID filter");
    }

    mProducedCollisions = utils::enableTable("FCols_001", confTable.produceCollisions.value, initContext);
    mProducedLiteCollisions = utils::enableTable("FLiteCols_001", confTable.produceLiteCollisions.value, initContext);
    mProducedCollisionMasks = utils::enableTable("FColMasks_001", confTable.produceCollisionMasks.value, initContext);
    mProducedPositions = utils::enableTable("FColPos_001", confTable.producePositions.value, initContext);
    mProducedSphericities = utils::enableTable("FColSphericities_001", confTable.produceSphericities.value, initContext);
    mProducedMultiplicities = utils::enableTable("FColMults_001", confTable.produceMults.value, initContext);
    mProducedCentralities = utils::enableTable("FColCents_001", confTable.produceCents.value, initContext);
    mProducedShapes = utils::enableTable("FColShapes_001", confTable.produceShapes.value, initContext);
    mProducedLiteShapes = utils::enableTable("FLiteColShapes_001", confTable.produceLiteShapes.value, initContext);

    if (mProducedCollisions && mProducedLiteCollisions) {
      LOG(fatal) << "FCols and FLiteCols are mutually exclusive -- enable only one. "
                 << "FLiteCols is meant to only replace FCols at the producer stage (for better compression in derived data); "
                 << "use the dedicated converter task to reconstruct FCols from FLiteCols downstream.";
    }
    if (mProducedShapes && mProducedLiteShapes) {
      LOG(fatal) << "FColShapes and FLiteColShapes are mutually exclusive -- enable only one. "
                 << "FLiteColShapes is meant to only replace FColShapes at the producer stage (for better compression in derived data); "
                 << "use the dedicated converter task to reconstruct FColShapes from FLiteColShapes downstream.";
    }

    if (mProducedCollisions || mProducedLiteCollisions || mProducedCollisionMasks ||
        mProducedPositions || mProducedSphericities || mProducedMultiplicities ||
        mProducedCentralities || mProducedShapes || mProducedLiteShapes) {
      mFillAnyTable = true;
    } else {
      LOG(info) << "No tables configured, Selection object will not be configured...";
      LOG(info) << "Initialization done...";
      return;
    }

    mCollisionSelection.configure(registry, confFilter, confBits, confRct, confCcdb);
    mCollisionSelection.printSelections(static_cast<const char*>(colSelsName));
    LOG(info) << "Initialization done...";
  }

  template <modes::System system, typename T1, typename T2, typename T3, typename T4, typename T5>
  void initCollision(T1 const& bc, T2 const& col, T3 const& tracks, T4& ccdb, T5& histRegistry)
  {
    if (!mFillAnyTable) {
      return; // selection object was never configured (no collision table requested), applying selections would use an unset registry
    }
    if (mRunNumber != bc.runNumber()) {
      mRunNumber = bc.runNumber();
      if (mMagFieldForced == 0) {
        o2::parameters::GRPMagField* grpo = ccdb->template getForRun<o2::parameters::GRPMagField>(mGrpPath, mRunNumber);
        LOG(info) << "Get magnetic field with Path: " << mGrpPath << "; Run number: " << mRunNumber;
        if (grpo == nullptr) {
          LOG(fatal) << "GRP object not found for Run " << mRunNumber;
        }
        mMagField = static_cast<int>(grpo->getNominalL3Field()); // get magnetic field in kG
      } else {
        LOG(info) << "Force magnetic field to " << mMagFieldForced << "kG";
        mMagField = mMagFieldForced;
      }

      mCollisionSelection.initTrigger(mRunNumber, bc.timestamp(), ccdb, histRegistry);
    }

    mCollisionSelection.setMagneticField(mMagField);
    mCollisionSelection.setSphericity(tracks);
    mCollisionSelection.template setMultiplicity<system>(col);
    mCollisionSelection.template setCentrality<system>(col);

    mCollisionSelection.resetQvecCalibrated();
    if constexpr (utils::HasQvectors<T2>) {
      mCollisionSelection.template setQvector<system>(col);
      mCollisionSelection.template setEventPlane<system>(col);
    }

    std::vector<bool> triggerDecisions = mCollisionSelection.getTriggerDecisions(bc.globalBC());

    mCollisionSelection.applySelections(col, triggerDecisions);
  }

  template <typename T1>
  bool checkCollision(T1 const& col)
  {
    if (!mFillAnyTable) {
      return false; // selection object was never configured, nothing to check or fill
    }
    return mCollisionSelection.checkFilters(col) &&
           mCollisionSelection.passesAllRequiredSelections();
  }

  template <typename T1, typename T2>
  bool checkCollision(T1 const& col, T2 const& /*mcCols*/)
  {
    if (!mFillAnyTable) {
      return false; // selection object was never configured, nothing to check or fill
    }
    // check sub generator id of associated generated collision
    if (mSubGeneratorId >= 0) {
      if (col.has_mcCollision()) {
        auto mcCol = col.template mcCollision_as<T2>();
        mHistRegistry->fill(HIST(GenCollisionSelHistName), 0);
        if (mcCol.getSubGeneratorId() != mSubGeneratorId) {
          return false;
        }
        mHistRegistry->fill(HIST(GenCollisionSelHistName), 1);
      }
    }

    return mCollisionSelection.checkFilters(col) &&
           mCollisionSelection.passesAllRequiredSelections();
  }

  template <modes::System system, typename T1, typename T2>
  void fillCollision(T1& collisionProducts, T2 const& col)
  {
    if (!mFillAnyTable) {
      return;
    }
    if (mCollisionAlreadyFilled) {
      return;
    }
    if (mProducedCollisions) {
      collisionProducts.producedCollision(col.posZ(),
                                          col.multNTracksPV(),
                                          mCollisionSelection.getCentrality(),
                                          static_cast<int8_t>(mCollisionSelection.getMagneticField()));

      mCurrentCollisionIndex = collisionProducts.producedCollision.lastIndex();
    }
    if (mProducedLiteCollisions) {
      collisionProducts.producedLiteCollision(o2::aod::femtocollisions::lite::binPosZ(col.posZ()),
                                              o2::aod::femtocollisions::lite::binMult(col.multNTracksPV()),
                                              o2::aod::femtocollisions::lite::binCent(mCollisionSelection.getCentrality()),
                                              static_cast<int8_t>(mCollisionSelection.getMagneticField()));
      mCurrentCollisionIndex = collisionProducts.producedLiteCollision.lastIndex();
    }

    if (mProducedCollisionMasks) {
      collisionProducts.producedCollisionMask(mCollisionSelection.getBitmask());
    }
    if (mProducedPositions) {
      collisionProducts.producedPositions(col.posX(),
                                          col.posY());
    }
    if (mProducedSphericities) {
      collisionProducts.producedSphericities(mCollisionSelection.getSphericity());
    }
    if (mProducedMultiplicities) {
      collisionProducts.producedMultiplicityEstimators(
        col.multFT0A(),
        col.multFT0C(),
        col.numContrib(),
        col.multNTracksPVeta1(),
        col.multNTracksPVetaHalf(),
        col.trackOccupancyInTimeRange(),
        col.ft0cOccupancyInTimeRange());
    }

    if (mProducedCentralities) {
      collisionProducts.producedCentralityEstimators(
        col.centFT0A(),
        col.centFT0C(),
        col.centFT0M());
    }

    if (mProducedShapes) {
      collisionProducts.producedShapes(
        mCollisionSelection.getQvector(),
        mCollisionSelection.getEventPlane());
    }

    if (mProducedLiteShapes) {
      collisionProducts.producedLiteShapes(
        o2::aod::femtocollisions::lite::binQvec(mCollisionSelection.getQvector()),
        o2::aod::femtocollisions::lite::binEventPlaneAngle(mCollisionSelection.getEventPlane()));
    }

    mCollisionAlreadyFilled = true;
  }

  template <modes::System system, typename T1, typename T2, typename T3, typename T4, typename T5>
  void fillMcCollision(T1& collisionProducts, T2 const& col, T3 const& mcCols, T4& mcProducts, T5& mcBuilder)
  {
    if (mCollisionAlreadyFilled) {
      return;
    }
    this->template fillCollision<system>(collisionProducts, col);
    mcBuilder.template fillMcCollisionWithLabel<system>(col, mcCols, mcProducts);
  }

  [[nodiscard]] int64_t collisionIndex() const { return mCurrentCollisionIndex; }
  [[nodiscard]] float magneticField() const { return mMagField; } // nominal L3 field of the current run (kG)
  void reset()
  {
    mCollisionAlreadyFilled = false;
    mCurrentCollisionIndex = -1;
  }

  [[nodiscard]] bool fillAnyTable() const { return mFillAnyTable; }
  [[nodiscard]] bool isPassThrough() const { return mCollisionSelection.isPassThrough(); }
  [[nodiscard]] int subGeneratorId() const { return mSubGeneratorId; }
  [[nodiscard]] bool producingCollisions() const { return mProducedCollisions; }
  [[nodiscard]] bool producingLiteCollisions() const { return mProducedLiteCollisions; }
  [[nodiscard]] bool producingShapes() const { return mProducedShapes; }
  [[nodiscard]] bool producingLiteShapes() const { return mProducedLiteShapes; }

 private:
  CollisionSelection<SelectionHistName, FilterHistName> mCollisionSelection;
  o2::framework::HistogramRegistry* mHistRegistry = nullptr;
  bool mCollisionAlreadyFilled = false;
  int64_t mCurrentCollisionIndex = -1;
  int mRunNumber = -1;
  std::string mGrpPath = std::string("");
  int mMagFieldForced = 0;
  int mMagField = 0;
  int mSubGeneratorId = -1;
  bool mFillAnyTable = false;
  bool mProducedCollisions = false;
  bool mProducedLiteCollisions = false;
  bool mProducedCollisionMasks = false;
  bool mProducedPositions = false;
  bool mProducedSphericities = false;
  bool mProducedMultiplicities = false;
  bool mProducedCentralities = false;
  bool mProducedShapes = false;
  bool mProducedLiteShapes = false;
};

struct CollisionBuilderDerivedToDerivedProducts : o2::framework::ProducesGroup {
  o2::framework::Produces<o2::aod::StoredFCols> producedCollision;
  o2::framework::Produces<o2::aod::StoredFColMasks> producedCollisionMask;
  // event shape (Qvec/EventPlaneAngle), copied through if the input collision type has it joined
  // (same compile-time-detected, opt-in-by-type pattern as trackBuilder's producedTrackMass)
  o2::framework::Produces<o2::aod::StoredFColShapes> producedShapes;
};

// configurable for uniform collision downsampling
struct ConfCollisionDownsampling : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("CollisionDownsampling");
  o2::framework::Configurable<float> fraction{"fraction", 1.f, "Fraction of collisions (that already passed all other selections) to keep via uniform random downsampling. 1 = keep all (default, no-op), 0 = keep none."};
  o2::framework::Configurable<int64_t> seed{"seed", 0, "Seed for the downsampling RNG. Set to 0 to generate a unique seed from the current time, or to a fixed positive value for reproducible downsampling."};
};

class CollisionBuilderDerivedToDerived
{
 public:
  CollisionBuilderDerivedToDerived() = default;
  ~CollisionBuilderDerivedToDerived() = default;

  void init(ConfCollisionDownsampling const& confDownsampling)
  {
    mFraction = confDownsampling.fraction.value;
    uint64_t randomSeed = confDownsampling.seed.value == 0
                            ? static_cast<uint64_t>(std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count())
                            : static_cast<uint64_t>(confDownsampling.seed.value);
    mRng = std::mt19937(randomSeed);
  }

  /// \return true if this collision is randomly rejected by the configured downsampling fraction
  bool collisionFailsDownsampling()
  {
    if (mFraction >= 1.f) {
      return false;
    }
    return mDist(mRng) >= mFraction;
  }

  template <typename T1, typename T2>
  void processCollision(T1& col, T2& newCollisionTable)
  {
    newCollisionTable.producedCollision(col.posZ(),
                                        col.mult(),
                                        col.cent(),
                                        col.magField());
    newCollisionTable.producedCollisionMask(col.mask());
    if constexpr (utils::HasEventShape<T1>) {
      newCollisionTable.producedShapes(col.qvec(), col.eventPlaneAngle());
    }
  }

 private:
  float mFraction = 1.f;
  std::mt19937 mRng;
  std::uniform_real_distribution<float> mDist{0.f, 1.f};
};

} // namespace o2::analysis::femto::collisionbuilder
#endif // PWGCF_FEMTO_CORE_COLLISIONBUILDER_H_
