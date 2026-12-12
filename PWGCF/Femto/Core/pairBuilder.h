// Copyright 2019-2025 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

/// \file pairBuilder.h
/// \brief histogram manager for pair tasks
/// \author anton.riedel@tum.de, TU München, anton.riedel@tum.de

#ifndef PWGCF_FEMTO_CORE_PAIRBUILDER_H_
#define PWGCF_FEMTO_CORE_PAIRBUILDER_H_

#include "PWGCF/Femto/Core/cascadeHistManager.h"
#include "PWGCF/Femto/Core/charmHadronHistManager.h"
#include "PWGCF/Femto/Core/closePairRejection.h"
#include "PWGCF/Femto/Core/collisionHistManager.h"
#include "PWGCF/Femto/Core/femtoUtils.h"
#include "PWGCF/Femto/Core/kinkHistManager.h"
#include "PWGCF/Femto/Core/mcParticleHistManager.h"
#include "PWGCF/Femto/Core/modes.h"
#include "PWGCF/Femto/Core/pairCleaner.h"
#include "PWGCF/Femto/Core/pairHistManager.h"
#include "PWGCF/Femto/Core/pairProcessHelpers.h"
#include "PWGCF/Femto/Core/particleCleaner.h"
#include "PWGCF/Femto/Core/sigma0HistManager.h"
#include "PWGCF/Femto/Core/trackHistManager.h"
#include "PWGCF/Femto/Core/twoPhotonResonanceHistManager.h"
#include "PWGCF/Femto/Core/twoTrackResonanceHistManager.h"
#include "PWGCF/Femto/Core/twoTrackTwoPhotonResonanceHistManager.h"
#include "PWGCF/Femto/Core/v0HistManager.h"
#include "PWGCF/Femto/DataModel/FemtoTables.h"

#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/Logger.h>

#include <TH1.h>
#include <TPDGCode.h>

#include <chrono>
#include <cstdint>
#include <map>
#include <memory>
#include <random>
#include <tuple>
#include <utility>
#include <vector>

namespace o2::analysis::femto::pairbuilder
{
const int64_t nLimitPartitionIdenticalParticles = 2;
const int64_t nLimitPartitionParticles = 1;

template <auto& prefixTrack1, auto& prefixTrack2, auto& prefixTrack1Me, auto& prefixTrack2Me, auto& prefixSe, auto& prefixMe, auto& prefixCprSe, auto& prefixCprMe>
class PairTrackTrackBuilder
{
 public:
  PairTrackTrackBuilder() = default;
  ~PairTrackTrackBuilder() = default;

  template <modes::Mode modeSe,
            modes::Mode modeMe,
            typename T1,
            typename T2,
            typename T3,
            typename T4,
            typename T5,
            typename T6,
            typename T7,
            typename T8,
            typename T9,
            typename T10,
            typename T11,
            typename T12,
            typename T13,
            typename T14,
            typename T15>
  void init(o2::framework::HistogramRegistry* registry,
            T1 const& confCollisionBinning,
            T2 const& confTrackSelection1,
            T3 const& confTrackSelection2,
            T4 const& confTrackCleaner1,
            T5 const& confTrackCleaner2,
            T6 const& confCpr,
            T7 const& confMixing,
            T8 const& confPairBinning,
            T9 const& confPairCuts,
            std::map<T10, std::vector<o2::framework::AxisSpec>> const& colHistSpec,
            std::map<T11, std::vector<o2::framework::AxisSpec>> const& trackHistSpec1,
            std::map<T12, std::vector<o2::framework::AxisSpec>> const& trackHistSpec2,
            std::map<T13, std::vector<o2::framework::AxisSpec>> const& pairHistSpec,
            std::map<T14, std::vector<o2::framework::AxisSpec>> const& cprHistSpec,
            std::map<T15, std::vector<o2::framework::AxisSpec>> const& pairCleanerHistSpec)
  {

    // check if correlate the same tracks or not
    mSameSpecies = confMixing.sameSpecies.value;

    mColHistManagerSe.template init<modeSe>(registry, colHistSpec, confCollisionBinning);
    mColHistManagerMe.template init<modeMe>(registry, colHistSpec, confCollisionBinning);
    mPairHistManagerSe.template init<modeSe>(registry, pairHistSpec, confPairBinning, confPairCuts, confMixing);
    mPairHistManagerMe.template init<modeMe>(registry, pairHistSpec, confPairBinning, confPairCuts, confMixing);
    mPcSe.template init<modeSe>(registry, pairCleanerHistSpec, confPairCuts);
    mPcMe.template init<modeMe>(registry, pairCleanerHistSpec, confPairCuts);

    if (mSameSpecies) {
      mTrackCleaner1.init(confTrackCleaner1);

      mTrackHistManagerSe1.template init<modeSe>(registry, trackHistSpec1, confTrackSelection1);
      mTrackHistManagerMe1.template init<modeMe>(registry, trackHistSpec1, confTrackSelection1);

      mPairHistManagerSe.setMass(confTrackSelection1.pdgCodeAbs.value, confTrackSelection1.pdgCodeAbs.value);
      mPairHistManagerSe.setCharge(confTrackSelection1.chargeAbs.value, confTrackSelection1.chargeAbs.value);
      mCprSe.init(registry, cprHistSpec, confCpr, confTrackSelection1.chargeAbs.value, confTrackSelection1.chargeAbs.value);

      mPairHistManagerMe.setMass(confTrackSelection1.pdgCodeAbs.value, confTrackSelection1.pdgCodeAbs.value);
      mPairHistManagerMe.setCharge(confTrackSelection1.chargeAbs.value, confTrackSelection1.chargeAbs.value);
      mCprMe.init(registry, cprHistSpec, confCpr, confTrackSelection1.chargeAbs.value, confTrackSelection1.chargeAbs.value);
    } else {
      mTrackCleaner1.init(confTrackCleaner1);
      mTrackCleaner2.init(confTrackCleaner2);
      mTrackHistManagerSe1.template init<modeSe>(registry, trackHistSpec1, confTrackSelection1);
      mTrackHistManagerSe2.template init<modeSe>(registry, trackHistSpec2, confTrackSelection2);
      mTrackHistManagerMe1.template init<modeMe>(registry, trackHistSpec1, confTrackSelection1);
      mTrackHistManagerMe2.template init<modeMe>(registry, trackHistSpec2, confTrackSelection2);

      mPairHistManagerSe.setMass(confTrackSelection1.pdgCodeAbs.value, confTrackSelection2.pdgCodeAbs.value);
      mPairHistManagerSe.setCharge(confTrackSelection1.chargeAbs.value, confTrackSelection2.chargeAbs.value);
      mCprSe.init(registry, cprHistSpec, confCpr, confTrackSelection1.chargeAbs.value, confTrackSelection2.chargeAbs.value);

      mPairHistManagerMe.setMass(confTrackSelection1.pdgCodeAbs.value, confTrackSelection2.pdgCodeAbs.value);
      mPairHistManagerMe.setCharge(confTrackSelection1.chargeAbs.value, confTrackSelection2.chargeAbs.value);
      mCprMe.init(registry, cprHistSpec, confCpr, confTrackSelection1.chargeAbs.value, confTrackSelection2.chargeAbs.value);
    }

    // setup mixing
    mMixingPolicy = static_cast<pairhistmanager::MixingPolicy>(confMixing.policy.value);
    mMixingDepth = confMixing.depth.value;
    mEventStride = confMixing.eventStride.value;

    // setup rng if necessary
    if (confMixing.seed.value >= 0) {
      uint64_t randomSeed = 0;
      mMixIdenticalParticles = true;
      if (confMixing.seed.value == 0) {
        randomSeed = static_cast<uint64_t>(std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count());
      } else {
        randomSeed = static_cast<uint64_t>(confMixing.seed.value);
      }
      mRng = std::mt19937(randomSeed);
      mDist = std::uniform_int_distribution(static_cast<int>(pairprocesshelpers::kOrder12), static_cast<int>(pairprocesshelpers::kOrder21));
    }
  }

  // data
  /// \return true if at least one pair passed all pair selections (usable as pair trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4>
  bool processSameEvent(T1 const& col, T2& partition1, T3& partition2, T4& cache)
  {
    if (mSameSpecies) {
      auto trackSlice1 = partition1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
      if (trackSlice1.size() < nLimitPartitionIdenticalParticles) {
        return false;
      }
      mCprSe.setMagField(col.magField());
      pairprocesshelpers::PairOrder pairOrder = pairprocesshelpers::kOrder12;
      if (mMixIdenticalParticles) {
        pairOrder = static_cast<pairprocesshelpers::PairOrder>(mDist(mRng));
      }
      return pairprocesshelpers::processSameEvent<mode>(trackSlice1, col, mTrackHistManagerSe1, mPairHistManagerSe, mCprSe, mPcSe, pairOrder, mColHistManagerSe);
    }

    auto trackSlice1 = partition1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto trackSlice2 = partition2->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (trackSlice1.size() < nLimitPartitionParticles || trackSlice2.size() < nLimitPartitionParticles) {
      return false;
    }
    mCprSe.setMagField(col.magField());
    return pairprocesshelpers::processSameEvent<mode>(trackSlice1, trackSlice2, col, mTrackHistManagerSe1, mTrackHistManagerSe2, mPairHistManagerSe, mCprSe, mPcSe, mColHistManagerSe);
  }

  // mc
  /// \return true if at least one pair passed all pair selections (usable as pair trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8>
  bool processSameEvent(T1 const& col, T2 const& mcCols, T3& partition1, T4& partition2, T5 const& mcParticles, T6 const& mcMothers, T7 const& mcPartonicMothers, T8& cache)
  {
    if (mSameSpecies) {
      auto trackSlice1 = partition1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
      if (trackSlice1.size() < nLimitPartitionIdenticalParticles) {
        return false;
      }
      mCprSe.setMagField(col.magField());
      pairprocesshelpers::PairOrder pairOrder = pairprocesshelpers::kOrder12;
      if (mMixIdenticalParticles) {
        pairOrder = static_cast<pairprocesshelpers::PairOrder>(mDist(mRng));
      }
      return pairprocesshelpers::processSameEvent<mode>(trackSlice1, mcParticles, mcMothers, mcPartonicMothers, col, mcCols, mTrackHistManagerSe1, mPairHistManagerSe, mTrackCleaner1, mCprSe, mPcSe, pairOrder, mColHistManagerSe);
    }

    auto trackSlice1 = partition1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto trackSlice2 = partition2->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (trackSlice1.size() < nLimitPartitionParticles || trackSlice2.size() < nLimitPartitionParticles) {
      return false;
    }
    mCprSe.setMagField(col.magField());
    return pairprocesshelpers::processSameEvent<mode>(trackSlice1, trackSlice2, mcParticles, mcMothers, mcPartonicMothers, col, mcCols, mTrackHistManagerSe1, mTrackHistManagerSe2, mPairHistManagerSe, mTrackCleaner1, mTrackCleaner2, mCprSe, mPcSe, mColHistManagerSe);
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8>
  void processMixedEvent(T1 const& cols, T2& partition1, T3& partition2, T4& cache, T5& binsVtxMult, T6& binsVtxCent, T7& binsVtxMultCent, T8& binsVtxCentEventPlaneAngle)
  {

    if (mSameSpecies) {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          pairprocesshelpers::processMixedEvent<mode>(cols, partition1, partition1, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mColHistManagerMe);
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          pairprocesshelpers::processMixedEvent<mode>(cols, partition1, partition1, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mColHistManagerMe);
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          pairprocesshelpers::processMixedEvent<mode>(cols, partition1, partition1, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mColHistManagerMe);
          break;
        case static_cast<int>(pairhistmanager::kVtxCentEventPlaneAngle):
          if constexpr (utils::HasEventShape<T1>) {
            pairprocesshelpers::processMixedEvent<mode>(cols, partition1, partition1, cache, binsVtxCentEventPlaneAngle, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mColHistManagerMe);
          } else {
            LOG(fatal) << "Mixing policy kVtxCentEventPlaneAngle requires a collision table with event-shape columns. Breaking...";
          }
          break;
        default:
          LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
      }
    } else {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          pairprocesshelpers::processMixedEvent<mode>(cols, partition1, partition2, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe2, mColHistManagerMe);
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          pairprocesshelpers::processMixedEvent<mode>(cols, partition1, partition2, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe2, mColHistManagerMe);
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          pairprocesshelpers::processMixedEvent<mode>(cols, partition1, partition2, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe2, mColHistManagerMe);
          break;
        case static_cast<int>(pairhistmanager::kVtxCentEventPlaneAngle):
          if constexpr (utils::HasEventShape<T1>) {
            pairprocesshelpers::processMixedEvent<mode>(cols, partition1, partition2, cache, binsVtxCentEventPlaneAngle, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe2, mColHistManagerMe);
          } else {
            LOG(fatal) << "Mixing policy kVtxCentEventPlaneAngle requires a collision table with event-shape columns. Breaking...";
          }
          break;
        default:
          LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
      }
    }
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11, typename T12>
  void processMixedEvent(T1 const& cols, T2 const& mcCols, T3& partition1, T4& partition2, T5 const& mcParticles, T6 const& mcMothers, T7 const& mcPartonicMothers, T8& cache, T9& binsVtxMult, T10& binsVtxCent, T11& binsVtxMultCent, T12& binsVtxCentEventPlaneAngle)
  {
    if (mSameSpecies) {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition1, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mTrackCleaner1, mTrackCleaner1, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mColHistManagerMe);
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition1, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mTrackCleaner1, mTrackCleaner1, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mColHistManagerMe);
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition1, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mTrackCleaner1, mTrackCleaner1, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mColHistManagerMe);
          break;
        case static_cast<int>(pairhistmanager::kVtxCentEventPlaneAngle):
          if constexpr (utils::HasEventShape<T1>) {
            pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition1, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCentEventPlaneAngle, mMixingDepth, mPairHistManagerMe, mTrackCleaner1, mTrackCleaner1, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mColHistManagerMe);
          } else {
            LOG(fatal) << "Mixing policy kVtxCentEventPlaneAngle requires a collision table with event-shape columns. Breaking...";
          }
          break;
        default:
          LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
      }
    } else {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition2, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mTrackCleaner1, mTrackCleaner2, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe2, mColHistManagerMe);
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition2, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mTrackCleaner1, mTrackCleaner2, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe2, mColHistManagerMe);
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition2, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mTrackCleaner1, mTrackCleaner2, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe2, mColHistManagerMe);
          break;
        case static_cast<int>(pairhistmanager::kVtxCentEventPlaneAngle):
          if constexpr (utils::HasEventShape<T1>) {
            pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition2, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCentEventPlaneAngle, mMixingDepth, mPairHistManagerMe, mTrackCleaner1, mTrackCleaner2, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe2, mColHistManagerMe);
          } else {
            LOG(fatal) << "Mixing policy kVtxCentEventPlaneAngle requires a collision table with event-shape columns. Breaking...";
          }
          break;
        default:
          LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
      }
    }
  }

  /// minimum kstar among pairs accepted in the last processSameEvent() call, or -1 if none were
  /// accepted -- used as the dN/deta trigger kinematic (see dndetaBuilder.h)
  [[nodiscard]] float getMinimumAcceptedKstar() const { return mPairHistManagerSe.getMinimumAcceptedKstar(); }

  /// whether the task needs to set up CCDB and load efficiency histograms for the angular
  /// weight at all -- mPairHistManagerSe/Me are init()'d from the same ConfPairBinning, so either
  /// one reports the same answer
  [[nodiscard]] bool angularUseWeight() const { return mPairHistManagerSe.angularUseWeight(); }
  /// called by the task once (e.g. in its own init()), after loading the per-species efficiency
  /// histograms from CCDB -- hands the same two histograms to both the same-event and
  /// mixed-event hist managers (shared ownership, see PairAngularHistManager)
  void setAngularEfficiencyHistograms(std::shared_ptr<TH1> const& effHist1, std::shared_ptr<TH1> const& effHist2)
  {
    mPairHistManagerSe.setAngularEfficiencyHistograms(effHist1, effHist2);
    mPairHistManagerMe.setAngularEfficiencyHistograms(effHist1, effHist2);
  }

 private:
  colhistmanager::CollisionHistManager<colhistmanager::PrefixSe> mColHistManagerSe;
  colhistmanager::CollisionHistManager<colhistmanager::PrefixMe> mColHistManagerMe;
  trackhistmanager::TrackHistManager<prefixTrack1> mTrackHistManagerSe1;
  trackhistmanager::TrackHistManager<prefixTrack2> mTrackHistManagerSe2;
  // single-particle histograms for particles that end up in mixed-event pairs -- same config
  // objects as the same-event managers above, just a different histogram directory
  trackhistmanager::TrackHistManager<prefixTrack1Me> mTrackHistManagerMe1;
  trackhistmanager::TrackHistManager<prefixTrack2Me> mTrackHistManagerMe2;
  pairhistmanager::PairHistManager<prefixSe, modes::Particle::kTrack, modes::Particle::kTrack> mPairHistManagerSe;
  pairhistmanager::PairHistManager<prefixMe, modes::Particle::kTrack, modes::Particle::kTrack> mPairHistManagerMe;
  closepairrejection::ClosePairRejectionTrackTrack<prefixCprSe> mCprSe;
  closepairrejection::ClosePairRejectionTrackTrack<prefixCprMe> mCprMe;
  paircleaner::TrackTrackPairCleaner<paircleaner::PrefixPairCleanerTrackTrackSe> mPcSe;
  paircleaner::TrackTrackPairCleaner<paircleaner::PrefixPairCleanerTrackTrackMe> mPcMe;
  particlecleaner::ParticleCleaner mTrackCleaner1;
  particlecleaner::ParticleCleaner mTrackCleaner2;
  pairhistmanager::MixingPolicy mMixingPolicy = pairhistmanager::MixingPolicy::kVtxMult;
  int mMixingDepth = 5;
  int mEventStride = 1;
  bool mSameSpecies = false;
  bool mMixIdenticalParticles = false;
  std::mt19937 mRng;
  std::uniform_int_distribution<> mDist;
};

template <auto& prefixV01,
          auto& prefixPosDau1,
          auto& prefixNegDau1,
          auto& prefixV02,
          auto& prefixPosDau2,
          auto& prefixNegDau2,
          auto& prefixV01Me,
          auto& prefixPosDau1Me,
          auto& prefixNegDau1Me,
          auto& prefixV02Me,
          auto& prefixPosDau2Me,
          auto& prefixNegDau2Me,
          auto& prefixSe,
          auto& prefixMe,
          auto& prefixCprPosSe,
          auto& prefixCprNegSe,
          auto& prefixCprPosMe,
          auto& prefixCprNegMe,
          modes::V0 v0Type1,
          modes::V0 v0Type2>
class PairV0V0Builder
{
 public:
  PairV0V0Builder() = default;
  ~PairV0V0Builder() = default;

  template <modes::Mode modeSe,
            modes::Mode modeMe,
            typename T1,
            typename T2,
            typename T3,
            typename T4,
            typename T5,
            typename T6,
            typename T7,
            typename T8,
            typename T9,
            typename T10,
            typename T11,
            typename T12,
            typename T13,
            typename T14,
            typename T15,
            typename T16,
            typename T17,
            typename T18,
            typename T19,
            typename T20,
            typename T21>
  void init(o2::framework::HistogramRegistry* registry,
            T1 const& confCollisionBinning,
            T2 const& confV0Selection1,
            T3 const& confV0Selection2,
            T4 const& confV0Cleaner1,
            T5 const& confV0Cleaner2,
            T6 const& confCprPos,
            T7 const& confCprNeg,
            T8 const& confMixing,
            T9 const& confPairBinning,
            T10 const& confPairCuts,
            std::map<T11, std::vector<o2::framework::AxisSpec>> const& colHistSpec,
            std::map<T12, std::vector<o2::framework::AxisSpec>> const& V0HistSpec1,
            std::map<T13, std::vector<o2::framework::AxisSpec>> const& V0HistSpec2,
            std::map<T14, std::vector<o2::framework::AxisSpec>> const& PosDauHistSpec1,
            std::map<T15, std::vector<o2::framework::AxisSpec>> const& NegDauHistSpec1,
            std::map<T16, std::vector<o2::framework::AxisSpec>> const& PosDauHistSpec2,
            std::map<T17, std::vector<o2::framework::AxisSpec>> const& NegDauHistSpec2,
            std::map<T18, std::vector<o2::framework::AxisSpec>> const& pairHistSpec,
            std::map<T19, std::vector<o2::framework::AxisSpec>> const& cprHistSpecPos,
            std::map<T20, std::vector<o2::framework::AxisSpec>> const& cprHistSpecNeg,
            std::map<T21, std::vector<o2::framework::AxisSpec>> const& pairCleanerHistSpec)
  {
    mSameSpecies = confMixing.sameSpecies.value;

    if constexpr (v0Type1 != v0Type2) {
      // two different v0 species can never be identical particles
      if (mSameSpecies) {
        LOG(warn) << "sameSpecies=true is impossible for different v0 species (v0Type1="
                  << static_cast<int>(v0Type1) << ", v0Type2=" << static_cast<int>(v0Type2)
                  << "). Overriding sameSpecies to false.";
        mSameSpecies = false;
      }
    }

    mColHistManagerSe.template init<modeSe>(registry, colHistSpec, confCollisionBinning);
    mColHistManagerMe.template init<modeMe>(registry, colHistSpec, confCollisionBinning);
    mPairHistManagerSe.template init<modeSe>(registry, pairHistSpec, confPairBinning, confPairCuts, confMixing);
    mPairHistManagerMe.template init<modeMe>(registry, pairHistSpec, confPairBinning, confPairCuts, confMixing);
    mPcSe.template init<modeSe>(registry, pairCleanerHistSpec, confPairCuts);
    mPcMe.template init<modeMe>(registry, pairCleanerHistSpec, confPairCuts);

    mV0Cleaner1.init(confV0Cleaner1);
    mV0Cleaner2.init(confV0Cleaner2);

    // the first v0 (and its daughters) is always present
    mV0HistManagerSe1.template init<modeSe>(registry, V0HistSpec1, confV0Selection1, PosDauHistSpec1, NegDauHistSpec1);
    mV0HistManagerMe1.template init<modeMe>(registry, V0HistSpec1, confV0Selection1, PosDauHistSpec1, NegDauHistSpec1);

    if (mSameSpecies) {
      mPairHistManagerSe.setMass(confV0Selection1.pdgCodeAbs.value, confV0Selection1.pdgCodeAbs.value);
      mPairHistManagerSe.setCharge(1, 1);
      mCprSe.init(registry, cprHistSpecPos, cprHistSpecNeg, confCprPos, confCprNeg);

      mPairHistManagerMe.setMass(confV0Selection1.pdgCodeAbs.value, confV0Selection1.pdgCodeAbs.value);
      mPairHistManagerMe.setCharge(1, 1);
      mCprMe.init(registry, cprHistSpecPos, cprHistSpecNeg, confCprPos, confCprNeg);
    } else {
      mV0HistManagerSe2.template init<modeSe>(registry, V0HistSpec2, confV0Selection2, PosDauHistSpec2, NegDauHistSpec2);
      mV0HistManagerMe2.template init<modeMe>(registry, V0HistSpec2, confV0Selection2, PosDauHistSpec2, NegDauHistSpec2);

      mPairHistManagerSe.setMass(confV0Selection1.pdgCodeAbs.value, confV0Selection2.pdgCodeAbs.value);
      mPairHistManagerSe.setCharge(1, 1);
      mCprSe.init(registry, cprHistSpecPos, cprHistSpecNeg, confCprPos, confCprNeg);

      mPairHistManagerMe.setMass(confV0Selection1.pdgCodeAbs.value, confV0Selection2.pdgCodeAbs.value);
      mPairHistManagerMe.setCharge(1, 1);
      mCprMe.init(registry, cprHistSpecPos, cprHistSpecNeg, confCprPos, confCprNeg);
    }

    // setup mixing
    mMixingPolicy = static_cast<pairhistmanager::MixingPolicy>(confMixing.policy.value);
    mMixingDepth = confMixing.depth.value;
    mEventStride = confMixing.eventStride.value;

    // setup rng if necessary
    // mDist is bounded at declaration, so it stays valid even if this branch is not taken
    if (confMixing.seed.value >= 0) {
      uint64_t randomSeed = 0;
      mMixIdenticalParticles = true;
      if (confMixing.seed.value == 0) {
        randomSeed = static_cast<uint64_t>(std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count());
      } else {
        randomSeed = static_cast<uint64_t>(confMixing.seed.value);
      }
      mRng = std::mt19937(randomSeed);
    }
  }

  /// \return true if at least one pair passed all pair selections (usable as pair trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7>
  bool processSameEvent(T1 const& col, T2 const& trackTable, T3 const& daughterTable, T4& /*v0table*/, T5& partition1, T6& partition2, T7& cache)
  {
    if (mSameSpecies) {
      auto v0Slice1 = partition1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
      if (v0Slice1.size() < nLimitPartitionIdenticalParticles) {
        return false;
      }
      mCprSe.setMagField(col.magField());
      pairprocesshelpers::PairOrder pairOrder = pairprocesshelpers::kOrder12;
      if (mMixIdenticalParticles) {
        pairOrder = static_cast<pairprocesshelpers::PairOrder>(mDist(mRng));
      }
      return pairprocesshelpers::processSameEvent<mode>(v0Slice1, col, mV0HistManagerSe1, mPairHistManagerSe, mCprSe, mPcSe, pairOrder, mColHistManagerSe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable));
    }

    auto v0Slice1 = partition1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto v0Slice2 = partition2->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (v0Slice1.size() < nLimitPartitionParticles || v0Slice2.size() < nLimitPartitionParticles) {
      return false;
    }
    mCprSe.setMagField(col.magField());
    return pairprocesshelpers::processSameEvent<mode>(v0Slice1, v0Slice2, col, mV0HistManagerSe1, mV0HistManagerSe2, mPairHistManagerSe, mCprSe, mPcSe, mColHistManagerSe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable), std::tie(daughterTable));
  }

  // mc
  /// \return true if at least one pair passed all pair selections (usable as pair trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11>
  bool processSameEvent(T1 const& col, T2 const& mcCols, T3 const& trackTable, T4 const& daughterTable, T5 const& /*v0table*/, T6& partition1, T7& partition2, T8 const& mcParticles, T9 const& mcMothers, T10 const& mcPartonicMothers, T11& cache)
  {
    if (mSameSpecies) {
      auto v0Slice1 = partition1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
      if (v0Slice1.size() < nLimitPartitionIdenticalParticles) {
        return false;
      }
      mCprSe.setMagField(col.magField());
      pairprocesshelpers::PairOrder pairOrder = pairprocesshelpers::kOrder12;
      if (mMixIdenticalParticles) {
        pairOrder = static_cast<pairprocesshelpers::PairOrder>(mDist(mRng));
      }
      return pairprocesshelpers::processSameEvent<mode>(v0Slice1, mcParticles, mcMothers, mcPartonicMothers, col, mcCols, mV0HistManagerSe1, mPairHistManagerSe, mV0Cleaner1, mCprSe, mPcSe, pairOrder, mColHistManagerSe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable));
    }

    auto v0Slice1 = partition1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto v0Slice2 = partition2->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (v0Slice1.size() < nLimitPartitionParticles || v0Slice2.size() < nLimitPartitionParticles) {
      return false;
    }
    mCprSe.setMagField(col.magField());
    return pairprocesshelpers::processSameEvent<mode>(v0Slice1, v0Slice2, mcParticles, mcMothers, mcPartonicMothers, col, mcCols, mV0HistManagerSe1, mV0HistManagerSe2, mPairHistManagerSe, mV0Cleaner1, mV0Cleaner2, mCprSe, mPcSe, mColHistManagerSe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable), std::tie(daughterTable));
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9>
  void processMixedEvent(T1 const& cols, T2 const& trackTable, T3 const& daughterTable, T4& partition1, T5& partition2, T6& cache, T7& binsVtxMult, T8& binsVtxCent, T9& binsVtxMultCent)
  {

    if (mSameSpecies) {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          pairprocesshelpers::processMixedEvent<mode>(cols, partition1, partition1, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mV0HistManagerMe1, mV0HistManagerMe1, mColHistManagerMe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable), std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          pairprocesshelpers::processMixedEvent<mode>(cols, partition1, partition1, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mV0HistManagerMe1, mV0HistManagerMe1, mColHistManagerMe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable), std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          pairprocesshelpers::processMixedEvent<mode>(cols, partition1, partition1, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mV0HistManagerMe1, mV0HistManagerMe1, mColHistManagerMe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable), std::tie(daughterTable));
          break;
        default:
          LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
      }
    } else {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          pairprocesshelpers::processMixedEvent<mode>(cols, partition1, partition2, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mV0HistManagerMe1, mV0HistManagerMe2, mColHistManagerMe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable), std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          pairprocesshelpers::processMixedEvent<mode>(cols, partition1, partition2, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mV0HistManagerMe1, mV0HistManagerMe2, mColHistManagerMe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable), std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          pairprocesshelpers::processMixedEvent<mode>(cols, partition1, partition2, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mV0HistManagerMe1, mV0HistManagerMe2, mColHistManagerMe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable), std::tie(daughterTable));
          break;
        default:
          LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
      }
    }
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11, typename T12, typename T13>
  void processMixedEvent(T1 const& cols, T2 const& mcCols, T3& trackTable, T4 const& daughterTable, T5& partition1, T6& partition2, T7 const& mcParticles, T8 const& mcMothers, T9 const& mcPartonicMothers, T10& cache, T11& binsVtxMult, T12& binsVtxCent, T13& binsVtxMultCent)
  {
    if (mSameSpecies) {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition1, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mV0Cleaner1, mV0Cleaner1, mCprMe, mPcMe, mEventStride, mV0HistManagerMe1, mV0HistManagerMe1, mColHistManagerMe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable), std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition1, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mV0Cleaner1, mV0Cleaner1, mCprMe, mPcMe, mEventStride, mV0HistManagerMe1, mV0HistManagerMe1, mColHistManagerMe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable), std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition1, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mV0Cleaner1, mV0Cleaner1, mCprMe, mPcMe, mEventStride, mV0HistManagerMe1, mV0HistManagerMe1, mColHistManagerMe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable), std::tie(daughterTable));
          break;
        default:
          LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
      }
    } else {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition2, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mV0Cleaner1, mV0Cleaner2, mCprMe, mPcMe, mEventStride, mV0HistManagerMe1, mV0HistManagerMe2, mColHistManagerMe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable), std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition2, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mV0Cleaner1, mV0Cleaner2, mCprMe, mPcMe, mEventStride, mV0HistManagerMe1, mV0HistManagerMe2, mColHistManagerMe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable), std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition2, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mV0Cleaner1, mV0Cleaner2, mCprMe, mPcMe, mEventStride, mV0HistManagerMe1, mV0HistManagerMe2, mColHistManagerMe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable), std::tie(daughterTable));
          break;
        default:
          LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
      }
    }
  }

 private:
  colhistmanager::CollisionHistManager<colhistmanager::PrefixSe> mColHistManagerSe;
  colhistmanager::CollisionHistManager<colhistmanager::PrefixMe> mColHistManagerMe;
  v0histmanager::V0HistManager<prefixV01, prefixPosDau1, prefixNegDau1, v0Type1> mV0HistManagerSe1;
  v0histmanager::V0HistManager<prefixV02, prefixPosDau2, prefixNegDau2, v0Type2> mV0HistManagerSe2;
  v0histmanager::V0HistManager<prefixV01Me, prefixPosDau1Me, prefixNegDau1Me, v0Type1> mV0HistManagerMe1;
  v0histmanager::V0HistManager<prefixV02Me, prefixPosDau2Me, prefixNegDau2Me, v0Type2> mV0HistManagerMe2;
  particlecleaner::ParticleCleaner mV0Cleaner1;
  particlecleaner::ParticleCleaner mV0Cleaner2;
  pairhistmanager::PairHistManager<prefixSe, modes::Particle::kV0, modes::Particle::kV0> mPairHistManagerSe;
  pairhistmanager::PairHistManager<prefixMe, modes::Particle::kV0, modes::Particle::kV0> mPairHistManagerMe;
  closepairrejection::ClosePairRejectionV0V0<prefixCprPosSe, prefixCprNegSe> mCprSe;
  closepairrejection::ClosePairRejectionV0V0<prefixCprPosMe, prefixCprNegMe> mCprMe;
  paircleaner::V0V0PairCleaner<paircleaner::PrefixPairCleanerV0V0Se> mPcSe;
  paircleaner::V0V0PairCleaner<paircleaner::PrefixPairCleanerV0V0Me> mPcMe;
  pairhistmanager::MixingPolicy mMixingPolicy = pairhistmanager::MixingPolicy::kVtxMult;
  bool mSameSpecies = false;
  int mMixingDepth = 5;
  int mEventStride = 1;
  bool mMixIdenticalParticles = false;
  std::mt19937 mRng;
  std::uniform_int_distribution<> mDist{static_cast<int>(pairprocesshelpers::kOrder12),
                                        static_cast<int>(pairprocesshelpers::kOrder21)};
};

template <auto& prefixD01,
          auto& prefixPosDau1,
          auto& prefixNegDau1,
          auto& prefixD02,
          auto& prefixPosDau2,
          auto& prefixNegDau2,
          auto& prefixD01Me,
          auto& prefixPosDau1Me,
          auto& prefixNegDau1Me,
          auto& prefixD02Me,
          auto& prefixPosDau2Me,
          auto& prefixNegDau2Me,
          auto& prefixSe,
          auto& prefixMe,
          auto& prefixCprPosSe,
          auto& prefixCprNegSe,
          auto& prefixCprPosMe,
          auto& prefixCprNegMe,
          modes::CharmHadron charmHadronType1,
          modes::CharmHadron charmHadronType2>
class PairD0D0Builder
{
 public:
  PairD0D0Builder() = default;
  ~PairD0D0Builder() = default;

  template <modes::Mode modeSe,
            modes::Mode modeMe,
            typename T1,
            typename T2,
            typename T3,
            typename T4,
            typename T5,
            typename T6,
            typename T7,
            typename T8,
            typename T9,
            typename T10,
            typename T11,
            typename T12,
            typename T13,
            typename T14,
            typename T15,
            typename T16,
            typename T17,
            typename T18,
            typename T19,
            typename T20,
            typename T21>
  void init(o2::framework::HistogramRegistry* registry,
            T1 const& confCollisionBinning,
            T2 const& confD0Selection1,
            T3 const& confD0Selection2,
            T4 const& confD0Cleaner1,
            T5 const& confD0Cleaner2,
            T6 const& confCprPos,
            T7 const& confCprNeg,
            T8 const& confMixing,
            T9 const& confPairBinning,
            T10 const& confPairCuts,
            std::map<T11, std::vector<o2::framework::AxisSpec>> const& colHistSpec,
            std::map<T12, std::vector<o2::framework::AxisSpec>> const& D0HistSpec1,
            std::map<T13, std::vector<o2::framework::AxisSpec>> const& D0HistSpec2,
            std::map<T14, std::vector<o2::framework::AxisSpec>> const& PosDauHistSpec1,
            std::map<T15, std::vector<o2::framework::AxisSpec>> const& NegDauHistSpec1,
            std::map<T16, std::vector<o2::framework::AxisSpec>> const& PosDauHistSpec2,
            std::map<T17, std::vector<o2::framework::AxisSpec>> const& NegDauHistSpec2,
            std::map<T18, std::vector<o2::framework::AxisSpec>> const& pairHistSpec,
            std::map<T19, std::vector<o2::framework::AxisSpec>> const& cprHistSpecPos,
            std::map<T20, std::vector<o2::framework::AxisSpec>> const& cprHistSpecNeg,
            std::map<T21, std::vector<o2::framework::AxisSpec>> const& pairCleanerHistSpec)
  {
    mSameSpecies = confMixing.sameSpecies.value;

    if (mSameSpecies && confD0Selection1.sign.value != confD0Selection2.sign.value) {
      LOG(warn) << "sameSpecies=true, but the two selections have different signs ("
                << confD0Selection1.sign.value << " vs " << confD0Selection2.sign.value
                << "). D0 and D0bar are not identical particles. Overriding sameSpecies to false.";
      mSameSpecies = false;
    }
    if (!mSameSpecies && confD0Selection1.sign.value == confD0Selection2.sign.value) {
      LOG(warn) << "sameSpecies=false for identical selections with identical sign ("
                << confD0Selection1.sign.value << "). If both selections match the same "
                << "candidates, this produces self-pairs and double counting.";
    }
    if (confD0Selection1.sign.value == 0 || confD0Selection2.sign.value == 0) {
      LOG(warn) << "sign=0 accepts both the D0 and the D0bar hypothesis of the same candidate. "
                << "Set an explicit sign (+1: D0, -1: D0bar) for both slots in a D0-D0 analysis.";
    }
    mColHistManagerSe.template init<modeSe>(registry, colHistSpec, confCollisionBinning);
    mColHistManagerMe.template init<modeMe>(registry, colHistSpec, confCollisionBinning);
    mPairHistManagerSe.template init<modeSe>(registry, pairHistSpec, confPairBinning, confPairCuts, confMixing);
    mPairHistManagerMe.template init<modeMe>(registry, pairHistSpec, confPairBinning, confPairCuts, confMixing);
    mPcSe.template init<modeSe>(registry, pairCleanerHistSpec, confPairCuts);
    mPcMe.template init<modeMe>(registry, pairCleanerHistSpec, confPairCuts);

    mD0Cleaner1.init(confD0Cleaner1);
    mD0Cleaner2.init(confD0Cleaner2);

    mD0HistManagerSe1.template init<modeSe>(registry, D0HistSpec1, confD0Selection1, PosDauHistSpec1, NegDauHistSpec1);
    mD0HistManagerMe1.template init<modeMe>(registry, D0HistSpec1, confD0Selection1, PosDauHistSpec1, NegDauHistSpec1);

    auto prongPdgCodes = [](int sign) -> std::pair<int, int> {
      if (sign > 0) {
        return {PDG_t::kPiPlus, PDG_t::kKMinus};
      }
      return {PDG_t::kKPlus, PDG_t::kPiMinus};
    };
    auto [posDauPdg1, negDauPdg1] = prongPdgCodes(confD0Selection1.sign.value);

    if (mSameSpecies) {
      mPairHistManagerSe.setMass(confD0Selection1.pdgCodeAbs.value, posDauPdg1, negDauPdg1, confD0Selection1.pdgCodeAbs.value, posDauPdg1, negDauPdg1);
      mPairHistManagerSe.setCharge(1, 1);
      mCprSe.init(registry, cprHistSpecPos, cprHistSpecNeg, confCprPos, confCprNeg);

      mPairHistManagerMe.setMass(confD0Selection1.pdgCodeAbs.value, posDauPdg1, negDauPdg1, confD0Selection1.pdgCodeAbs.value, posDauPdg1, negDauPdg1);
      mPairHistManagerMe.setCharge(1, 1);
      mCprMe.init(registry, cprHistSpecPos, cprHistSpecNeg, confCprPos, confCprNeg);
    } else {
      mD0HistManagerSe2.template init<modeSe>(registry, D0HistSpec2, confD0Selection2, PosDauHistSpec2, NegDauHistSpec2);
      mD0HistManagerMe2.template init<modeMe>(registry, D0HistSpec2, confD0Selection2, PosDauHistSpec2, NegDauHistSpec2);
      auto [posDauPdg2, negDauPdg2] = prongPdgCodes(confD0Selection2.sign.value);

      mPairHistManagerSe.setMass(confD0Selection1.pdgCodeAbs.value, posDauPdg1, negDauPdg1, confD0Selection2.pdgCodeAbs.value, posDauPdg2, negDauPdg2);
      mPairHistManagerSe.setCharge(1, 1);
      mCprSe.init(registry, cprHistSpecPos, cprHistSpecNeg, confCprPos, confCprNeg);

      mPairHistManagerMe.setMass(confD0Selection1.pdgCodeAbs.value, posDauPdg1, negDauPdg1, confD0Selection2.pdgCodeAbs.value, posDauPdg2, negDauPdg2);
      mPairHistManagerMe.setCharge(1, 1);
      mCprMe.init(registry, cprHistSpecPos, cprHistSpecNeg, confCprPos, confCprNeg);
    }

    // setup mixing
    mMixingPolicy = static_cast<pairhistmanager::MixingPolicy>(confMixing.policy.value);
    mMixingDepth = confMixing.depth.value;
    mEventStride = confMixing.eventStride.value;
    // setup rng if necessary
    // mDist is bounded at declaration, so it stays valid even if this branch is not taken
    if (confMixing.seed.value >= 0) {
      uint64_t randomSeed = 0;
      mMixIdenticalParticles = true;
      if (confMixing.seed.value == 0) {
        randomSeed = static_cast<uint64_t>(std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count());
      } else {
        randomSeed = static_cast<uint64_t>(confMixing.seed.value);
      }
      mRng = std::mt19937(randomSeed);
    }
  }

  /// \return true if at least one pair passed all pair selections (usable as pair trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename TDaughters>
  bool processSameEvent(T1 const& col, T2 const& trackTable, TDaughters const& daughterTable, T3& /*d0table*/, T4& partition1, T5& partition2, T6& cache)
  {
    if (mSameSpecies) {
      auto d0Slice1 = partition1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
      if (d0Slice1.size() < nLimitPartitionIdenticalParticles) {
        return false;
      }
      mCprSe.setMagField(col.magField());
      pairprocesshelpers::PairOrder pairOrder = pairprocesshelpers::kOrder12;
      if (mMixIdenticalParticles) {
        pairOrder = static_cast<pairprocesshelpers::PairOrder>(mDist(mRng));
      }
      return pairprocesshelpers::processSameEvent<mode>(d0Slice1, col, mD0HistManagerSe1, mPairHistManagerSe, mCprSe, mPcSe, pairOrder, mColHistManagerSe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable));
    }

    auto d0Slice1 = partition1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto d0Slice2 = partition2->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (d0Slice1.size() < nLimitPartitionParticles || d0Slice2.size() < nLimitPartitionParticles) {
      return false;
    }
    mCprSe.setMagField(col.magField());
    return pairprocesshelpers::processSameEvent<mode>(d0Slice1, d0Slice2, col, mD0HistManagerSe1, mD0HistManagerSe2, mPairHistManagerSe, mCprSe, mPcSe, mColHistManagerSe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable), std::tie(daughterTable));
  }

  // mc
  /// \return true if at least one pair passed all pair selections (usable as pair trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename TDaughters>
  bool processSameEvent(T1 const& col, T2 const& mcCols, T3 const& trackTable, TDaughters const& daughterTable, T4 const& /*d0table*/, T5& partition1, T6& partition2, T7 const& mcParticles, T8 const& mcMothers, T9 const& mcPartonicMothers, T10& cache)
  {
    if (mSameSpecies) {
      auto d0Slice1 = partition1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
      if (d0Slice1.size() < nLimitPartitionIdenticalParticles) {
        return false;
      }
      mCprSe.setMagField(col.magField());
      pairprocesshelpers::PairOrder pairOrder = pairprocesshelpers::kOrder12;
      if (mMixIdenticalParticles) {
        pairOrder = static_cast<pairprocesshelpers::PairOrder>(mDist(mRng));
      }
      return pairprocesshelpers::processSameEvent<mode>(d0Slice1, mcParticles, mcMothers, mcPartonicMothers, col, mcCols, mD0HistManagerSe1, mPairHistManagerSe, mD0Cleaner1, mCprSe, mPcSe, pairOrder, mColHistManagerSe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable));
    }
    auto d0Slice1 = partition1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto d0Slice2 = partition2->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (d0Slice1.size() < nLimitPartitionParticles || d0Slice2.size() < nLimitPartitionParticles) {
      return false;
    }
    mCprSe.setMagField(col.magField());
    return pairprocesshelpers::processSameEvent<mode>(d0Slice1, d0Slice2, mcParticles, mcMothers, mcPartonicMothers, col, mcCols, mD0HistManagerSe1, mD0HistManagerSe2, mPairHistManagerSe, mD0Cleaner1, mD0Cleaner2, mCprSe, mPcSe, mColHistManagerSe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable), std::tie(daughterTable));
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename TDaughters>
  void processMixedEvent(T1 const& cols, T2 const& trackTable, TDaughters const& daughterTable, T3& partition1, T4& partition2, T5& cache, T6& binsVtxMult, T7& binsVtxCent, T8& binsVtxMultCent)
  {
    if (mSameSpecies) {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          pairprocesshelpers::processMixedEvent<mode>(cols, partition1, partition1, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mD0HistManagerMe1, mD0HistManagerMe1, mColHistManagerMe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable), std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          pairprocesshelpers::processMixedEvent<mode>(cols, partition1, partition1, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mD0HistManagerMe1, mD0HistManagerMe1, mColHistManagerMe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable), std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          pairprocesshelpers::processMixedEvent<mode>(cols, partition1, partition1, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mD0HistManagerMe1, mD0HistManagerMe1, mColHistManagerMe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable), std::tie(daughterTable));
          break;
        default:
          LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
      }
    } else {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          pairprocesshelpers::processMixedEvent<mode>(cols, partition1, partition2, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mD0HistManagerMe1, mD0HistManagerMe2, mColHistManagerMe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable), std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          pairprocesshelpers::processMixedEvent<mode>(cols, partition1, partition2, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mD0HistManagerMe1, mD0HistManagerMe2, mColHistManagerMe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable), std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          pairprocesshelpers::processMixedEvent<mode>(cols, partition1, partition2, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mD0HistManagerMe1, mD0HistManagerMe2, mColHistManagerMe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable), std::tie(daughterTable));
          break;
        default:
          LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
      }
    }
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11, typename T12, typename TDaughters>
  void processMixedEvent(T1 const& cols, T2 const& mcCols, T3& trackTable, TDaughters const& daughterTable, T4& partition1, T5& partition2, T6 const& mcParticles, T7 const& mcMothers, T8 const& mcPartonicMothers, T9& cache, T10& binsVtxMult, T11& binsVtxCent, T12& binsVtxMultCent)
  {
    if (mSameSpecies) {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition1, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mD0Cleaner1, mD0Cleaner1, mCprMe, mPcMe, mEventStride, mD0HistManagerMe1, mD0HistManagerMe1, mColHistManagerMe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable), std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition1, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mD0Cleaner1, mD0Cleaner1, mCprMe, mPcMe, mEventStride, mD0HistManagerMe1, mD0HistManagerMe1, mColHistManagerMe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable), std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition1, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mD0Cleaner1, mD0Cleaner1, mCprMe, mPcMe, mEventStride, mD0HistManagerMe1, mD0HistManagerMe1, mColHistManagerMe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable), std::tie(daughterTable));
          break;
        default:
          LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
      }
    } else {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition2, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mD0Cleaner1, mD0Cleaner2, mCprMe, mPcMe, mEventStride, mD0HistManagerMe1, mD0HistManagerMe2, mColHistManagerMe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable), std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition2, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mD0Cleaner1, mD0Cleaner2, mCprMe, mPcMe, mEventStride, mD0HistManagerMe1, mD0HistManagerMe2, mColHistManagerMe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable), std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition2, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mD0Cleaner1, mD0Cleaner2, mCprMe, mPcMe, mEventStride, mD0HistManagerMe1, mD0HistManagerMe2, mColHistManagerMe, std::tuple<>{}, std::tie(trackTable), std::tie(trackTable), std::tie(daughterTable), std::tie(daughterTable));
          break;
        default:
          LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
      }
    }
  }

 private:
  colhistmanager::CollisionHistManager<colhistmanager::PrefixSe> mColHistManagerSe;
  colhistmanager::CollisionHistManager<colhistmanager::PrefixMe> mColHistManagerMe;
  charmhadronhistmanager::CharmHadronHistManager<prefixD01, prefixPosDau1, prefixNegDau1, prefixNegDau1, charmHadronType1> mD0HistManagerSe1;         // the third prong prefix is unused for 2-prong candidates
  charmhadronhistmanager::CharmHadronHistManager<prefixD02, prefixPosDau2, prefixNegDau2, prefixNegDau2, charmHadronType2> mD0HistManagerSe2;         // the third prong prefix is unused for 2-prong candidates
  charmhadronhistmanager::CharmHadronHistManager<prefixD01Me, prefixPosDau1Me, prefixNegDau1Me, prefixNegDau1Me, charmHadronType1> mD0HistManagerMe1; // the third prong prefix is unused for 2-prong candidates
  charmhadronhistmanager::CharmHadronHistManager<prefixD02Me, prefixPosDau2Me, prefixNegDau2Me, prefixNegDau2Me, charmHadronType2> mD0HistManagerMe2; // the third prong prefix is unused for 2-prong candidates
  particlecleaner::ParticleCleaner mD0Cleaner1;
  particlecleaner::ParticleCleaner mD0Cleaner2;
  pairhistmanager::PairHistManager<prefixSe, modes::Particle::kCharmHadron, modes::Particle::kCharmHadron> mPairHistManagerSe;
  pairhistmanager::PairHistManager<prefixMe, modes::Particle::kCharmHadron, modes::Particle::kCharmHadron> mPairHistManagerMe;
  closepairrejection::ClosePairRejectionV0V0<prefixCprPosSe, prefixCprNegSe> mCprSe;
  closepairrejection::ClosePairRejectionV0V0<prefixCprPosMe, prefixCprNegMe> mCprMe;
  paircleaner::V0V0PairCleaner<paircleaner::PrefixPairCleanerD0D0Se> mPcSe;
  paircleaner::V0V0PairCleaner<paircleaner::PrefixPairCleanerD0D0Me> mPcMe;
  pairhistmanager::MixingPolicy mMixingPolicy = pairhistmanager::MixingPolicy::kVtxMult;
  bool mSameSpecies = false;
  int mMixingDepth = 5;
  int mEventStride = 1;
  bool mMixIdenticalParticles = false;
  std::mt19937 mRng;
  std::uniform_int_distribution<> mDist{static_cast<int>(pairprocesshelpers::kOrder12),
                                        static_cast<int>(pairprocesshelpers::kOrder21)};
};

template <auto& prefixTrack,
          auto& prefixD0,
          auto& prefixPosDau,
          auto& prefixNegDau,
          auto& prefixTrackMe,
          auto& prefixD0Me,
          auto& prefixPosDauMe,
          auto& prefixNegDauMe,
          auto& prefixSe,
          auto& prefixMe,
          auto& prefixCprSe,
          auto& prefixCprMe,
          modes::CharmHadron charmHadronType>
class PairTrackD0Builder
{
 public:
  PairTrackD0Builder() = default;
  ~PairTrackD0Builder() = default;

  template <modes::Mode modeSe,
            modes::Mode modeMe,
            typename T1,
            typename T2,
            typename T3,
            typename T4,
            typename T5,
            typename T6,
            typename T7,
            typename T8,
            typename T9,
            typename T10,
            typename T11,
            typename T12,
            typename T13,
            typename T14,
            typename T15,
            typename T16,
            typename T17>
  void init(o2::framework::HistogramRegistry* registry,
            T1 const& confCollisionBinning,
            T2 const& confTrackSelection,
            T3 const& confTrackCleaner,
            T4 const& confD0Selection,
            T5 const& confD0Cleaner,
            T6 const& confCpr,
            T7 const& confMixing,
            T8 const& confPairBinning,
            T9 const& confPairCuts,
            std::map<T10, std::vector<o2::framework::AxisSpec>>& colHistSpec,
            std::map<T11, std::vector<o2::framework::AxisSpec>>& trackHistSpec,
            std::map<T12, std::vector<o2::framework::AxisSpec>>& d0HistSpec,
            std::map<T13, std::vector<o2::framework::AxisSpec>>& posDauHistSpec,
            std::map<T14, std::vector<o2::framework::AxisSpec>>& negDauHistSpec,
            std::map<T15, std::vector<o2::framework::AxisSpec>>& pairHistSpec,
            std::map<T16, std::vector<o2::framework::AxisSpec>>& cprHistSpec,
            std::map<T17, std::vector<o2::framework::AxisSpec>>& pairCleanerHistSpec)
  {
    mColHistManagerSe.template init<modeSe>(registry, colHistSpec, confCollisionBinning);
    mColHistManagerMe.template init<modeMe>(registry, colHistSpec, confCollisionBinning);

    mTrackHistManagerSe.template init<modeSe>(registry, trackHistSpec, confTrackSelection);
    mD0HistManagerSe.template init<modeSe>(registry, d0HistSpec, confD0Selection, posDauHistSpec, negDauHistSpec);
    mTrackHistManagerMe.template init<modeMe>(registry, trackHistSpec, confTrackSelection);
    mD0HistManagerMe.template init<modeMe>(registry, d0HistSpec, confD0Selection, posDauHistSpec, negDauHistSpec);

    mTrackCleaner.init(confTrackCleaner);
    mD0Cleaner.init(confD0Cleaner);

    // pdg codes of the D0 prongs depend on the hypothesis:
    //   D0    -> pi+ K-  => PosDau = pion, NegDau = kaon
    //   D0bar -> K+ pi-  => PosDau = kaon, NegDau = pion
    int posDauPdg = 0;
    int negDauPdg = 0;
    if (confD0Selection.sign.value > 0) {
      posDauPdg = PDG_t::kPiPlus;
      negDauPdg = PDG_t::kKMinus;
    } else {
      posDauPdg = PDG_t::kKPlus;
      negDauPdg = PDG_t::kPiMinus;
    }

    mPairHistManagerSe.template init<modeSe>(registry, pairHistSpec, confPairBinning, confPairCuts, confMixing);
    mPairHistManagerSe.setMass(confTrackSelection.pdgCodeAbs.value, 0, 0, confD0Selection.pdgCodeAbs.value, posDauPdg, negDauPdg);
    mPairHistManagerSe.setCharge(confTrackSelection.chargeAbs.value, 1);
    mCprSe.init(registry, cprHistSpec, confCpr, confTrackSelection.chargeAbs.value);

    mPairHistManagerMe.template init<modeMe>(registry, pairHistSpec, confPairBinning, confPairCuts, confMixing);
    mPairHistManagerMe.setMass(confTrackSelection.pdgCodeAbs.value, 0, 0, confD0Selection.pdgCodeAbs.value, posDauPdg, negDauPdg);
    mPairHistManagerMe.setCharge(confTrackSelection.chargeAbs.value, 1);
    mCprMe.init(registry, cprHistSpec, confCpr, confTrackSelection.chargeAbs.value);
    mPcSe.template init<modeSe>(registry, pairCleanerHistSpec, confPairCuts);
    mPcMe.template init<modeMe>(registry, pairCleanerHistSpec, confPairCuts);

    // setup mixing
    mMixingPolicy = static_cast<pairhistmanager::MixingPolicy>(confMixing.policy.value);
    mMixingDepth = confMixing.depth.value;
    mEventStride = confMixing.eventStride.value;
  }

  /// \return true if at least one pair passed all pair selections (usable as pair trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename TDaughters>
  bool processSameEvent(T1 const& col, T2& trackTable, TDaughters const& daughterTable, T3& trackPartition, T4& /*d0table*/, T5& d0Partition, T6& cache)
  {
    auto trackSlice = trackPartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto d0Slice = d0Partition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (trackSlice.size() < nLimitPartitionParticles || d0Slice.size() < nLimitPartitionParticles) {
      return false;
    }
    mCprSe.setMagField(col.magField());
    return pairprocesshelpers::processSameEvent<mode>(trackSlice, d0Slice, col, mTrackHistManagerSe, mD0HistManagerSe, mPairHistManagerSe, mCprSe, mPcSe, mColHistManagerSe, std::tie(trackTable), std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename TDaughters>
  void processMixedEvent(T1 const& cols, T2& trackTable, TDaughters const& daughterTable, T3& trackPartition, T4& d0Partition, T5& cache, T6& binsVtxMult, T7& binsVtxCent, T8& binsVtxMultCent)
  {
    switch (mMixingPolicy) {
      case static_cast<int>(pairhistmanager::kVtxMult):
        pairprocesshelpers::processMixedEvent<mode>(cols, trackPartition, d0Partition, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mD0HistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, trackPartition, d0Partition, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mD0HistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxMultCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, trackPartition, d0Partition, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mD0HistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
        break;
      default:
        LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
    }
  }

  /// \return true if at least one pair passed all pair selections (usable as pair trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename TDaughters>
  bool processSameEvent(T1 const& col, T2 const& mcCols, T3 const& trackTable, TDaughters const& daughterTable, T4& trackPartition, T5 const& /*d0table*/, T6& d0Partition, T7 const& mcParticles, T8 const& mcMothers, T9 const& mcPartonicMothers, T10& cache)
  {
    auto trackSlice = trackPartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto d0Slice = d0Partition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (trackSlice.size() < nLimitPartitionParticles || d0Slice.size() < nLimitPartitionParticles) {
      return false;
    }
    mCprSe.setMagField(col.magField());
    return pairprocesshelpers::processSameEvent<mode>(trackSlice, d0Slice, mcParticles, mcMothers, mcPartonicMothers, col, mcCols, mTrackHistManagerSe, mD0HistManagerSe, mPairHistManagerSe, mTrackCleaner, mD0Cleaner, mCprSe, mPcSe, mColHistManagerSe, std::tie(trackTable), std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11, typename T12, typename TDaughters>
  void processMixedEvent(T1 const& cols, T2 const& mcCols, T3& trackTable, TDaughters const& daughterTable, T4& trackPartition, T5& d0Partition, T6 const& mcParticles, T7 const& mcMothers, T8 const& mcPartonicMothers, T9& cache, T10& binsVtxMult, T11& binsVtxCent, T12& binsVtxMultCent)
  {
    switch (mMixingPolicy) {
      case static_cast<int>(pairhistmanager::kVtxMult):
        pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, trackPartition, d0Partition, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mTrackCleaner, mD0Cleaner, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mD0HistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, trackPartition, d0Partition, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mTrackCleaner, mD0Cleaner, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mD0HistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxMultCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, trackPartition, d0Partition, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mTrackCleaner, mD0Cleaner, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mD0HistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
        break;
      default:
        LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
    }
  }

 private:
  colhistmanager::CollisionHistManager<colhistmanager::PrefixSe> mColHistManagerSe;
  colhistmanager::CollisionHistManager<colhistmanager::PrefixMe> mColHistManagerMe;
  trackhistmanager::TrackHistManager<prefixTrack> mTrackHistManagerSe;
  charmhadronhistmanager::CharmHadronHistManager<prefixD0, prefixPosDau, prefixNegDau, prefixNegDau, charmHadronType> mD0HistManagerSe; // the third prong prefix is unused for 2-prong candidates
  trackhistmanager::TrackHistManager<prefixTrackMe> mTrackHistManagerMe;
  charmhadronhistmanager::CharmHadronHistManager<prefixD0Me, prefixPosDauMe, prefixNegDauMe, prefixNegDauMe, charmHadronType> mD0HistManagerMe; // the third prong prefix is unused for 2-prong candidates
  particlecleaner::ParticleCleaner mTrackCleaner;
  particlecleaner::ParticleCleaner mD0Cleaner;
  pairhistmanager::PairHistManager<prefixSe, modes::Particle::kTrack, modes::Particle::kCharmHadron> mPairHistManagerSe;
  pairhistmanager::PairHistManager<prefixMe, modes::Particle::kTrack, modes::Particle::kCharmHadron> mPairHistManagerMe;
  closepairrejection::ClosePairRejectionTrackV0<prefixCprSe> mCprSe;
  closepairrejection::ClosePairRejectionTrackV0<prefixCprMe> mCprMe;
  paircleaner::TrackV0PairCleaner<paircleaner::PrefixPairCleanerTrackD0Se> mPcSe;
  paircleaner::TrackV0PairCleaner<paircleaner::PrefixPairCleanerTrackD0Me> mPcMe;
  pairhistmanager::MixingPolicy mMixingPolicy = pairhistmanager::MixingPolicy::kVtxMult;
  int mMixingDepth = 5;
  int mEventStride = 1;
};

template <auto& prefixTrack,
          auto& prefixLc,
          auto& prefixProtonDau,
          auto& prefixKaonDau,
          auto& prefixPionDau,
          auto& prefixTrackMe,
          auto& prefixLcMe,
          auto& prefixProtonDauMe,
          auto& prefixKaonDauMe,
          auto& prefixPionDauMe,
          auto& prefixSe,
          auto& prefixMe,
          auto& prefixCprProtonSe,
          auto& prefixCprKaonSe,
          auto& prefixCprPionSe,
          auto& prefixCprProtonMe,
          auto& prefixCprKaonMe,
          auto& prefixCprPionMe,
          modes::CharmHadron charmHadronType>
class PairTrackLcBuilder
{
 public:
  PairTrackLcBuilder() = default;
  ~PairTrackLcBuilder() = default;

  template <modes::Mode modeSe,
            modes::Mode modeMe,
            typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7,
            typename T8, typename T9, typename T10, typename T11, typename T12, typename T13, typename T14,
            typename T15, typename T16, typename T17, typename T18, typename T19, typename T20>
  void init(o2::framework::HistogramRegistry* registry,
            T1 const& confCollisionBinning,
            T2 const& confTrackSelection,
            T3 const& confTrackCleaner,
            T4 const& confLcSelection,
            T5 const& confLcCleaner,
            T6 const& confCprProton,
            T7 const& confCprKaon,
            T8 const& confCprPion,
            T9 const& confMixing,
            T10 const& confPairBinning,
            T11 const& confPairCuts,
            std::map<T12, std::vector<o2::framework::AxisSpec>>& colHistSpec,
            std::map<T13, std::vector<o2::framework::AxisSpec>>& trackHistSpec,
            std::map<T14, std::vector<o2::framework::AxisSpec>>& lcHistSpec,
            std::map<T15, std::vector<o2::framework::AxisSpec>>& protonDauHistSpec,
            std::map<T16, std::vector<o2::framework::AxisSpec>>& kaonDauHistSpec,
            std::map<T17, std::vector<o2::framework::AxisSpec>>& pionDauHistSpec,
            std::map<T18, std::vector<o2::framework::AxisSpec>>& pairHistSpec,
            std::map<T19, std::vector<o2::framework::AxisSpec>>& cprHistSpec,
            std::map<T20, std::vector<o2::framework::AxisSpec>>& pairCleanerHistSpec)
  {
    mColHistManagerSe.template init<modeSe>(registry, colHistSpec, confCollisionBinning);
    mColHistManagerMe.template init<modeMe>(registry, colHistSpec, confCollisionBinning);

    mTrackHistManagerSe.template init<modeSe>(registry, trackHistSpec, confTrackSelection);
    mLcHistManagerSe.template init<modeSe>(registry, lcHistSpec, confLcSelection, protonDauHistSpec, kaonDauHistSpec, pionDauHistSpec);
    mTrackHistManagerMe.template init<modeMe>(registry, trackHistSpec, confTrackSelection);
    mLcHistManagerMe.template init<modeMe>(registry, lcHistSpec, confLcSelection, protonDauHistSpec, kaonDauHistSpec, pionDauHistSpec);

    mTrackCleaner.init(confTrackCleaner);
    mLcCleaner.init(confLcCleaner);

    // prongs are stored remapped onto the accepted hypothesis, so the roles are fixed:
    //   Lc    -> p+ K- pi+
    //   Lcbar -> p- K+ pi-
    const int protonDauPdg = (confLcSelection.sign.value > 0) ? PDG_t::kProton : -PDG_t::kProton;
    const int kaonDauPdg = (confLcSelection.sign.value > 0) ? PDG_t::kKMinus : PDG_t::kKPlus;

    mPairHistManagerSe.template init<modeSe>(registry, pairHistSpec, confPairBinning, confPairCuts, confMixing);
    mPairHistManagerSe.setMass(confTrackSelection.pdgCodeAbs.value, 0, 0, confLcSelection.pdgCodeAbs.value, protonDauPdg, kaonDauPdg);
    mPairHistManagerSe.setCharge(confTrackSelection.chargeAbs.value, 1);
    mCprSe.init(registry, cprHistSpec, cprHistSpec, cprHistSpec, confCprProton, confCprKaon, confCprPion, confTrackSelection.chargeAbs.value);

    mPairHistManagerMe.template init<modeMe>(registry, pairHistSpec, confPairBinning, confPairCuts, confMixing);
    mPairHistManagerMe.setMass(confTrackSelection.pdgCodeAbs.value, 0, 0, confLcSelection.pdgCodeAbs.value, protonDauPdg, kaonDauPdg);
    mPairHistManagerMe.setCharge(confTrackSelection.chargeAbs.value, 1);
    mCprMe.init(registry, cprHistSpec, cprHistSpec, cprHistSpec, confCprProton, confCprKaon, confCprPion, confTrackSelection.chargeAbs.value);
    mPcSe.template init<modeSe>(registry, pairCleanerHistSpec, confPairCuts);
    mPcMe.template init<modeMe>(registry, pairCleanerHistSpec, confPairCuts);

    // setup mixing
    mMixingPolicy = static_cast<pairhistmanager::MixingPolicy>(confMixing.policy.value);
    mMixingDepth = confMixing.depth.value;
    mEventStride = confMixing.eventStride.value;
  }

  /// \return true if at least one pair passed all pair selections (usable as pair trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename TDaughters>
  bool processSameEvent(T1 const& col, T2& trackTable, TDaughters const& daughterTable, T3& trackPartition, T4& /*lcTable*/, T5& lcPartition, T6& cache)
  {
    auto trackSlice = trackPartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto lcSlice = lcPartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (trackSlice.size() < nLimitPartitionParticles || lcSlice.size() < nLimitPartitionParticles) {
      return false;
    }
    mCprSe.setMagField(col.magField());
    return pairprocesshelpers::processSameEvent<mode>(trackSlice, lcSlice, col, mTrackHistManagerSe, mLcHistManagerSe, mPairHistManagerSe, mCprSe, mPcSe, mColHistManagerSe, std::tie(trackTable), std::tie(daughterTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename TDaughters>
  void processMixedEvent(T1 const& cols, T2& trackTable, TDaughters const& daughterTable, T3& trackPartition, T4& lcPartition, T5& cache, T6& binsVtxMult, T7& binsVtxCent, T8& binsVtxMultCent)
  {
    switch (mMixingPolicy) {
      case static_cast<int>(pairhistmanager::kVtxMult):
        pairprocesshelpers::processMixedEvent<mode>(cols, trackPartition, lcPartition, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mLcHistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(daughterTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, trackPartition, lcPartition, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mLcHistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(daughterTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxMultCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, trackPartition, lcPartition, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mLcHistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(daughterTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
        break;
      default:
        LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
    }
  }

  /// \return true if at least one pair passed all pair selections (usable as pair trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename TDaughters>
  bool processSameEvent(T1 const& col, T2 const& mcCols, T3 const& trackTable, TDaughters const& daughterTable, T4& trackPartition, T5 const& /*lcTable*/, T6& lcPartition, T7 const& mcParticles, T8 const& mcMothers, T9 const& mcPartonicMothers, T10& cache)
  {
    auto trackSlice = trackPartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto lcSlice = lcPartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (trackSlice.size() < nLimitPartitionParticles || lcSlice.size() < nLimitPartitionParticles) {
      return false;
    }
    mCprSe.setMagField(col.magField());
    return pairprocesshelpers::processSameEvent<mode>(trackSlice, lcSlice, mcParticles, mcMothers, mcPartonicMothers, col, mcCols, mTrackHistManagerSe, mLcHistManagerSe, mPairHistManagerSe, mTrackCleaner, mLcCleaner, mCprSe, mPcSe, mColHistManagerSe, std::tie(trackTable), std::tie(daughterTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11, typename T12, typename TDaughters>
  void processMixedEvent(T1 const& cols, T2 const& mcCols, T3& trackTable, TDaughters const& daughterTable, T4& trackPartition, T5& lcPartition, T6 const& mcParticles, T7 const& mcMothers, T8 const& mcPartonicMothers, T9& cache, T10& binsVtxMult, T11& binsVtxCent, T12& binsVtxMultCent)
  {
    switch (mMixingPolicy) {
      case static_cast<int>(pairhistmanager::kVtxMult):
        pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, trackPartition, lcPartition, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mTrackCleaner, mLcCleaner, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mLcHistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(daughterTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, trackPartition, lcPartition, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mTrackCleaner, mLcCleaner, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mLcHistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(daughterTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxMultCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, trackPartition, lcPartition, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mTrackCleaner, mLcCleaner, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mLcHistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(daughterTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
        break;
      default:
        LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
    }
  }

 private:
  colhistmanager::CollisionHistManager<colhistmanager::PrefixSe> mColHistManagerSe;
  colhistmanager::CollisionHistManager<colhistmanager::PrefixMe> mColHistManagerMe;
  trackhistmanager::TrackHistManager<prefixTrack> mTrackHistManagerSe;
  charmhadronhistmanager::CharmHadronHistManager<prefixLc, prefixProtonDau, prefixKaonDau, prefixPionDau, charmHadronType> mLcHistManagerSe;
  trackhistmanager::TrackHistManager<prefixTrackMe> mTrackHistManagerMe;
  charmhadronhistmanager::CharmHadronHistManager<prefixLcMe, prefixProtonDauMe, prefixKaonDauMe, prefixPionDauMe, charmHadronType> mLcHistManagerMe;
  particlecleaner::ParticleCleaner mTrackCleaner;
  particlecleaner::ParticleCleaner mLcCleaner;
  pairhistmanager::PairHistManager<prefixSe, modes::Particle::kTrack, modes::Particle::kCharmHadron> mPairHistManagerSe;
  pairhistmanager::PairHistManager<prefixMe, modes::Particle::kTrack, modes::Particle::kCharmHadron> mPairHistManagerMe;
  closepairrejection::ClosePairRejectionTrackLc<prefixCprProtonSe, prefixCprKaonSe, prefixCprPionSe> mCprSe;
  closepairrejection::ClosePairRejectionTrackLc<prefixCprProtonMe, prefixCprKaonMe, prefixCprPionMe> mCprMe;
  paircleaner::TrackLcPairCleaner<paircleaner::PrefixPairCleanerTrackLcSe> mPcSe;
  paircleaner::TrackLcPairCleaner<paircleaner::PrefixPairCleanerTrackLcMe> mPcMe;
  pairhistmanager::MixingPolicy mMixingPolicy = pairhistmanager::MixingPolicy::kVtxMult;
  int mMixingDepth = 5;
  int mEventStride = 1;
};

template <auto& prefixTrack,
          auto& prefixV0,
          auto& prefixPosDau,
          auto& prefixNegDau,
          auto& prefixTrackMe,
          auto& prefixV0Me,
          auto& prefixPosDauMe,
          auto& prefixNegDauMe,
          auto& prefixSe,
          auto& prefixMe,
          auto& prefixCprSe,
          auto& prefixCprMe,
          modes::V0 v0Type>
class PairTrackV0Builder
{
 public:
  PairTrackV0Builder() = default;
  ~PairTrackV0Builder() = default;

  template <modes::Mode modeSe,
            modes::Mode modeMe,
            typename T1,
            typename T2,
            typename T3,
            typename T4,
            typename T5,
            typename T6,
            typename T7,
            typename T8,
            typename T9,
            typename T10,
            typename T11,
            typename T12,
            typename T13,
            typename T14,
            typename T15,
            typename T16,
            typename T17>
  void init(o2::framework::HistogramRegistry* registry,
            T1 const& confCollisionBinning,
            T2 const& confTrackSelection,
            T3 const& confTrackCleaner,
            T4 const& confV0Selection,
            T5 const& confV0Cleaner,
            T6 const& confCpr,
            T7 const& confMixing,
            T8 const& confPairBinning,
            T9 const& confPairCuts,
            std::map<T10, std::vector<o2::framework::AxisSpec>>& colHistSpec,
            std::map<T11, std::vector<o2::framework::AxisSpec>>& trackHistSpec,
            std::map<T12, std::vector<o2::framework::AxisSpec>>& v0HistSpec,
            std::map<T13, std::vector<o2::framework::AxisSpec>>& posDauHistSpec,
            std::map<T14, std::vector<o2::framework::AxisSpec>>& negDauHistSpec,
            std::map<T15, std::vector<o2::framework::AxisSpec>>& pairHistSpec,
            std::map<T16, std::vector<o2::framework::AxisSpec>>& cprHistSpec,
            std::map<T17, std::vector<o2::framework::AxisSpec>>& pairCleanerHistSpec)
  {
    mColHistManagerSe.template init<modeSe>(registry, colHistSpec, confCollisionBinning);
    mColHistManagerMe.template init<modeMe>(registry, colHistSpec, confCollisionBinning);

    mTrackHistManagerSe.template init<modeSe>(registry, trackHistSpec, confTrackSelection);
    mV0HistManagerSe.template init<modeSe>(registry, v0HistSpec, confV0Selection, posDauHistSpec, negDauHistSpec);
    mTrackHistManagerMe.template init<modeMe>(registry, trackHistSpec, confTrackSelection);
    mV0HistManagerMe.template init<modeMe>(registry, v0HistSpec, confV0Selection, posDauHistSpec, negDauHistSpec);

    mTrackCleaner.init(confTrackCleaner);
    mV0Cleaner.init(confV0Cleaner);

    int pdgCodePosDau = 0;
    int pdgCodeNegDau = 0;
    if (modes::isEqual(v0Type, modes::V0::kK0short)) {
      pdgCodePosDau = kPiPlus;
      pdgCodeNegDau = kPiMinus;
    } else if (modes::isEqual(v0Type, modes::V0::kLambda) || modes::isEqual(v0Type, modes::V0::kAntiLambda)) {
      if (confV0Selection.sign.value > 0) {
        pdgCodePosDau = kProton;
        pdgCodeNegDau = kPiMinus;
      } else {
        pdgCodePosDau = kPiPlus;
        pdgCodeNegDau = kProtonBar;
      }
    }

    mPairHistManagerSe.template init<modeSe>(registry, pairHistSpec, confPairBinning, confPairCuts, confMixing);
    mPairHistManagerSe.setMass(confTrackSelection.pdgCodeAbs.value, 0, 0, confV0Selection.pdgCodeAbs.value, pdgCodePosDau, pdgCodeNegDau);
    mPairHistManagerSe.setCharge(confTrackSelection.chargeAbs.value, 1);
    mCprSe.init(registry, cprHistSpec, confCpr, confTrackSelection.chargeAbs.value);

    mPairHistManagerMe.template init<modeMe>(registry, pairHistSpec, confPairBinning, confPairCuts, confMixing);
    mPairHistManagerMe.setMass(confTrackSelection.pdgCodeAbs.value, 0, 0, confV0Selection.pdgCodeAbs.value, pdgCodePosDau, pdgCodeNegDau);
    mPairHistManagerMe.setCharge(confTrackSelection.chargeAbs.value, 1);
    mCprMe.init(registry, cprHistSpec, confCpr, confTrackSelection.chargeAbs.value);
    mPcSe.template init<modeSe>(registry, pairCleanerHistSpec, confPairCuts);
    mPcMe.template init<modeMe>(registry, pairCleanerHistSpec, confPairCuts);

    // setup mixing
    mMixingPolicy = static_cast<pairhistmanager::MixingPolicy>(confMixing.policy.value);
    mMixingDepth = confMixing.depth.value;
    mEventStride = confMixing.eventStride.value;
  }

  /// \return true if at least one pair passed all pair selections (usable as pair trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7>
  bool processSameEvent(T1 const& col, T2& trackTable, T3 const& daughterTable, T4& trackPartition, T5& /*v0table*/, T6& v0Partition, T7& cache)
  {
    auto trackSlice = trackPartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto v0Slice = v0Partition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (trackSlice.size() < nLimitPartitionParticles || v0Slice.size() < nLimitPartitionParticles) {
      return false;
    }
    mCprSe.setMagField(col.magField());
    return pairprocesshelpers::processSameEvent<mode>(trackSlice, v0Slice, col, mTrackHistManagerSe, mV0HistManagerSe, mPairHistManagerSe, mCprSe, mPcSe, mColHistManagerSe, std::tie(trackTable), std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
  }

  /// \return true if at least one pair passed all pair selections (usable as pair trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11>
  bool processSameEvent(T1 const& col, T2 const& mcCols, T3 const& trackTable, T4 const& daughterTable, T5& trackPartition, T6 const& /*v0table*/, T7& v0Partition, T8 const& mcParticles, T9 const& mcMothers, T10 const& mcPartonicMothers, T11& cache)
  {
    auto trackSlice = trackPartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto v0Slice = v0Partition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (trackSlice.size() < nLimitPartitionParticles || v0Slice.size() < nLimitPartitionParticles) {
      return false;
    }
    mCprSe.setMagField(col.magField());
    return pairprocesshelpers::processSameEvent<mode>(trackSlice, v0Slice, mcParticles, mcMothers, mcPartonicMothers, col, mcCols, mTrackHistManagerSe, mV0HistManagerSe, mPairHistManagerSe, mTrackCleaner, mV0Cleaner, mCprSe, mPcSe, mColHistManagerSe, std::tie(trackTable), std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9>
  void processMixedEvent(T1 const& cols, T2& trackTable, T3 const& daughterTable, T4& trackPartition, T5& v0Partition, T6& cache, T7& binsVtxMult, T8& binsVtxCent, T9& binsVtxMultCent)
  {
    switch (mMixingPolicy) {
      case static_cast<int>(pairhistmanager::kVtxMult):
        pairprocesshelpers::processMixedEvent<mode>(cols, trackPartition, v0Partition, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mV0HistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, trackPartition, v0Partition, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mV0HistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxMultCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, trackPartition, v0Partition, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mV0HistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
        break;
      default:
        LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
    }
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11, typename T12, typename T13>
  void processMixedEvent(T1 const& cols, T2 const& mcCols, T3& trackTable, T4 const& daughterTable, T5& trackPartition, T6& v0Partition, T7 const& mcParticles, T8 const& mcMothers, T9 const& mcPartonicMothers, T10& cache, T11& binsVtxMult, T12& binsVtxCent, T13& binsVtxMultCent)
  {
    switch (mMixingPolicy) {
      case static_cast<int>(pairhistmanager::kVtxMult):
        pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, trackPartition, v0Partition, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mTrackCleaner, mV0Cleaner, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mV0HistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, trackPartition, v0Partition, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mTrackCleaner, mV0Cleaner, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mV0HistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxMultCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, trackPartition, v0Partition, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mTrackCleaner, mV0Cleaner, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mV0HistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
        break;
      default:
        LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
    }
  }

  /// minimum kstar among pairs accepted in the last processSameEvent() call, or -1 if none were
  /// accepted -- used as the dN/deta trigger kinematic (see dndetaBuilder.h)
  [[nodiscard]] float getMinimumAcceptedKstar() const { return mPairHistManagerSe.getMinimumAcceptedKstar(); }

  /// whether the task needs to set up CCDB and load efficiency histograms for the angular
  /// weight at all -- mPairHistManagerSe/Me are init()'d from the same ConfPairBinning, so either
  /// one reports the same answer
  [[nodiscard]] bool angularUseWeight() const { return mPairHistManagerSe.angularUseWeight(); }
  /// called by the task once (e.g. in its own init()), after loading the per-species efficiency
  /// histograms from CCDB -- hands the same two histograms to both the same-event and
  /// mixed-event hist managers (shared ownership, see PairAngularHistManager)
  void setAngularEfficiencyHistograms(std::shared_ptr<TH1> const& effHist1, std::shared_ptr<TH1> const& effHist2)
  {
    mPairHistManagerSe.setAngularEfficiencyHistograms(effHist1, effHist2);
    mPairHistManagerMe.setAngularEfficiencyHistograms(effHist1, effHist2);
  }

 private:
  colhistmanager::CollisionHistManager<colhistmanager::PrefixSe> mColHistManagerSe;
  colhistmanager::CollisionHistManager<colhistmanager::PrefixMe> mColHistManagerMe;
  trackhistmanager::TrackHistManager<prefixTrack> mTrackHistManagerSe;
  v0histmanager::V0HistManager<prefixV0, prefixPosDau, prefixNegDau, v0Type> mV0HistManagerSe;
  trackhistmanager::TrackHistManager<prefixTrackMe> mTrackHistManagerMe;
  v0histmanager::V0HistManager<prefixV0Me, prefixPosDauMe, prefixNegDauMe, v0Type> mV0HistManagerMe;
  particlecleaner::ParticleCleaner mTrackCleaner;
  particlecleaner::ParticleCleaner mV0Cleaner;
  pairhistmanager::PairHistManager<prefixSe, modes::Particle::kTrack, modes::Particle::kV0> mPairHistManagerSe;
  pairhistmanager::PairHistManager<prefixMe, modes::Particle::kTrack, modes::Particle::kV0> mPairHistManagerMe;
  closepairrejection::ClosePairRejectionTrackV0<prefixCprSe> mCprSe;
  closepairrejection::ClosePairRejectionTrackV0<prefixCprMe> mCprMe;
  paircleaner::TrackV0PairCleaner<paircleaner::PrefixPairCleanerTrackV0Se> mPcSe;
  paircleaner::TrackV0PairCleaner<paircleaner::PrefixPairCleanerTrackV0Me> mPcMe;
  pairhistmanager::MixingPolicy mMixingPolicy = pairhistmanager::MixingPolicy::kVtxMult;
  int mMixingDepth = 5;
  int mEventStride = 1;
};

// Track-Sigma0 pair builder.
// The Sigma0 stores the track indices of its Lambda daughters, so close pair rejection and pair cleaning
// work as for Track-V0 pairs; the photon legs are TPC-only tracks that are not in the track table and
// are not checked. The photon table is only needed to histogram the photon daughter.
template <auto& prefixTrack,
          auto& prefixSigma0,
          auto& prefixPosDau,
          auto& prefixNegDau,
          auto& prefixPhoton,
          auto& prefixTrackMe,
          auto& prefixSigma0Me,
          auto& prefixPosDauMe,
          auto& prefixNegDauMe,
          auto& prefixPhotonMe,
          auto& prefixSe,
          auto& prefixMe,
          auto& prefixCprSe,
          auto& prefixCprMe>
class PairTrackSigma0Builder
{
 public:
  PairTrackSigma0Builder() = default;
  ~PairTrackSigma0Builder() = default;

  template <modes::Mode modeSe,
            modes::Mode modeMe,
            typename T1,
            typename T2,
            typename T3,
            typename T4,
            typename T5,
            typename T6,
            typename T7,
            typename T8,
            typename T9,
            typename T10,
            typename T11,
            typename T12,
            typename T13,
            typename T14,
            typename T15,
            typename T16,
            typename T17,
            typename T18>
  void init(o2::framework::HistogramRegistry* registry,
            T1 const& confCollisionBinning,
            T2 const& confTrackSelection,
            T3 const& confTrackCleaner,
            T4 const& confSigma0Selection,
            T5 const& confSigma0Cleaner,
            T6 const& confCpr,
            T7 const& confMixing,
            T8 const& confPairBinning,
            T9 const& confPairCuts,
            std::map<T10, std::vector<o2::framework::AxisSpec>>& colHistSpec,
            std::map<T11, std::vector<o2::framework::AxisSpec>>& trackHistSpec,
            std::map<T12, std::vector<o2::framework::AxisSpec>>& sigma0HistSpec,
            std::map<T13, std::vector<o2::framework::AxisSpec>>& posDauHistSpec,
            std::map<T14, std::vector<o2::framework::AxisSpec>>& negDauHistSpec,
            std::map<T15, std::vector<o2::framework::AxisSpec>>& photonHistSpec,
            std::map<T16, std::vector<o2::framework::AxisSpec>>& pairHistSpec,
            std::map<T17, std::vector<o2::framework::AxisSpec>>& cprHistSpec,
            std::map<T18, std::vector<o2::framework::AxisSpec>>& pairCleanerHistSpec)
  {
    mColHistManagerSe.template init<modeSe>(registry, colHistSpec, confCollisionBinning);
    mColHistManagerMe.template init<modeMe>(registry, colHistSpec, confCollisionBinning);

    mTrackHistManagerSe.template init<modeSe>(registry, trackHistSpec, confTrackSelection);
    mSigma0HistManagerSe.template init<modeSe>(registry, sigma0HistSpec, confSigma0Selection, posDauHistSpec, negDauHistSpec, photonHistSpec);
    mTrackHistManagerMe.template init<modeMe>(registry, trackHistSpec, confTrackSelection);
    mSigma0HistManagerMe.template init<modeMe>(registry, sigma0HistSpec, confSigma0Selection, posDauHistSpec, negDauHistSpec, photonHistSpec);

    mTrackCleaner.init(confTrackCleaner);
    mSigma0Cleaner.init(confSigma0Cleaner);

    // Sigma0 -> Lambda (p pi-) gamma, AntiSigma0 -> AntiLambda (pbar pi+) gamma; only the Lambda daughters are in the track table
    int pdgCodePosDau = kPiPlus;
    int pdgCodeNegDau = kProtonBar;
    if (confSigma0Selection.sign.value > 0) {
      pdgCodePosDau = kProton;
      pdgCodeNegDau = kPiMinus;
    }

    mPairHistManagerSe.template init<modeSe>(registry, pairHistSpec, confPairBinning, confPairCuts, confMixing);
    mPairHistManagerSe.setMass(confTrackSelection.pdgCodeAbs.value, 0, 0, confSigma0Selection.pdgCodeAbs.value, pdgCodePosDau, pdgCodeNegDau);
    mPairHistManagerSe.setCharge(confTrackSelection.chargeAbs.value, 1);
    mCprSe.init(registry, cprHistSpec, confCpr, confTrackSelection.chargeAbs.value);

    mPairHistManagerMe.template init<modeMe>(registry, pairHistSpec, confPairBinning, confPairCuts, confMixing);
    mPairHistManagerMe.setMass(confTrackSelection.pdgCodeAbs.value, 0, 0, confSigma0Selection.pdgCodeAbs.value, pdgCodePosDau, pdgCodeNegDau);
    mPairHistManagerMe.setCharge(confTrackSelection.chargeAbs.value, 1);
    mCprMe.init(registry, cprHistSpec, confCpr, confTrackSelection.chargeAbs.value);
    mPcSe.template init<modeSe>(registry, pairCleanerHistSpec, confPairCuts);
    mPcMe.template init<modeMe>(registry, pairCleanerHistSpec, confPairCuts);

    // setup mixing
    mMixingPolicy = static_cast<pairhistmanager::MixingPolicy>(confMixing.policy.value);
    mMixingDepth = confMixing.depth.value;
    mEventStride = confMixing.eventStride.value;
  }

  /// \return true if at least one pair passed all pair selections (usable as pair trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9>
  bool processSameEvent(T1 const& col, T2& trackTable, T3 const& lambdaTable, T4 const& daughterTable, T5& trackPartition, T6& /*sigma0Table*/, T7& sigma0Partition, T8 const& photonTable, T9& cache)
  {
    auto trackSlice = trackPartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto sigma0Slice = sigma0Partition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (trackSlice.size() < nLimitPartitionParticles || sigma0Slice.size() < nLimitPartitionParticles) {
      return false;
    }
    mCprSe.setMagField(col.magField());
    return pairprocesshelpers::processSameEvent<mode>(trackSlice, sigma0Slice, col, mTrackHistManagerSe, mSigma0HistManagerSe, mPairHistManagerSe, mCprSe, mPcSe, mColHistManagerSe, std::tie(trackTable), std::tie(lambdaTable, daughterTable), std::tie(lambdaTable, trackTable), std::tuple<>{}, std::tie(lambdaTable, daughterTable, photonTable));
  }

  /// \return true if at least one pair passed all pair selections (usable as pair trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11, typename T12, typename T13>
  bool processSameEvent(T1 const& col, T2 const& mcCols, T3 const& trackTable, T4 const& lambdaTable, T5 const& daughterTable, T6& trackPartition, T7 const& /*sigma0Table*/, T8& sigma0Partition, T9 const& photonTable, T10 const& mcParticles, T11 const& mcMothers, T12 const& mcPartonicMothers, T13& cache)
  {
    auto trackSlice = trackPartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto sigma0Slice = sigma0Partition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (trackSlice.size() < nLimitPartitionParticles || sigma0Slice.size() < nLimitPartitionParticles) {
      return false;
    }
    mCprSe.setMagField(col.magField());
    return pairprocesshelpers::processSameEvent<mode>(trackSlice, sigma0Slice, mcParticles, mcMothers, mcPartonicMothers, col, mcCols, mTrackHistManagerSe, mSigma0HistManagerSe, mPairHistManagerSe, mTrackCleaner, mSigma0Cleaner, mCprSe, mPcSe, mColHistManagerSe, std::tie(trackTable), std::tie(lambdaTable, daughterTable), std::tie(lambdaTable, trackTable), std::tuple<>{}, std::tie(lambdaTable, daughterTable, photonTable));
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11>
  void processMixedEvent(T1 const& cols, T2& trackTable, T3 const& lambdaTable, T4 const& daughterTable, T5& trackPartition, T6& sigma0Partition, T7 const& photonTable, T8& cache, T9& binsVtxMult, T10& binsVtxCent, T11& binsVtxMultCent)
  {
    switch (mMixingPolicy) {
      case static_cast<int>(pairhistmanager::kVtxMult):
        pairprocesshelpers::processMixedEvent<mode>(cols, trackPartition, sigma0Partition, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mSigma0HistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(lambdaTable, daughterTable), std::tie(lambdaTable, trackTable), std::tuple<>{}, std::tie(lambdaTable, daughterTable, photonTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, trackPartition, sigma0Partition, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mSigma0HistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(lambdaTable, daughterTable), std::tie(lambdaTable, trackTable), std::tuple<>{}, std::tie(lambdaTable, daughterTable, photonTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxMultCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, trackPartition, sigma0Partition, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mSigma0HistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(lambdaTable, daughterTable), std::tie(lambdaTable, trackTable), std::tuple<>{}, std::tie(lambdaTable, daughterTable, photonTable));
        break;
      default:
        LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
    }
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11, typename T12, typename T13, typename T14, typename T15>
  void processMixedEvent(T1 const& cols, T2 const& mcCols, T3& trackTable, T4 const& lambdaTable, T5 const& daughterTable, T6& trackPartition, T7& sigma0Partition, T8 const& photonTable, T9 const& mcParticles, T10 const& mcMothers, T11 const& mcPartonicMothers, T12& cache, T13& binsVtxMult, T14& binsVtxCent, T15& binsVtxMultCent)
  {
    switch (mMixingPolicy) {
      case static_cast<int>(pairhistmanager::kVtxMult):
        pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, trackPartition, sigma0Partition, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mTrackCleaner, mSigma0Cleaner, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mSigma0HistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(lambdaTable, daughterTable), std::tie(lambdaTable, trackTable), std::tuple<>{}, std::tie(lambdaTable, daughterTable, photonTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, trackPartition, sigma0Partition, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mTrackCleaner, mSigma0Cleaner, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mSigma0HistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(lambdaTable, daughterTable), std::tie(lambdaTable, trackTable), std::tuple<>{}, std::tie(lambdaTable, daughterTable, photonTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxMultCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, trackPartition, sigma0Partition, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mTrackCleaner, mSigma0Cleaner, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mSigma0HistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(lambdaTable, daughterTable), std::tie(lambdaTable, trackTable), std::tuple<>{}, std::tie(lambdaTable, daughterTable, photonTable));
        break;
      default:
        LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
    }
  }

  /// minimum kstar among pairs accepted in the last processSameEvent() call, or -1 if none were
  /// accepted -- used as the dN/deta trigger kinematic (see dndetaBuilder.h)
  [[nodiscard]] float getMinimumAcceptedKstar() const { return mPairHistManagerSe.getMinimumAcceptedKstar(); }

 private:
  colhistmanager::CollisionHistManager<colhistmanager::PrefixSe> mColHistManagerSe;
  colhistmanager::CollisionHistManager<colhistmanager::PrefixMe> mColHistManagerMe;
  trackhistmanager::TrackHistManager<prefixTrack> mTrackHistManagerSe;
  sigma0histmanager::Sigma0HistManager<prefixSigma0, prefixPosDau, prefixNegDau, prefixPhoton> mSigma0HistManagerSe;
  trackhistmanager::TrackHistManager<prefixTrackMe> mTrackHistManagerMe;
  sigma0histmanager::Sigma0HistManager<prefixSigma0Me, prefixPosDauMe, prefixNegDauMe, prefixPhotonMe> mSigma0HistManagerMe;
  particlecleaner::ParticleCleaner mTrackCleaner;
  particlecleaner::ParticleCleaner mSigma0Cleaner;
  pairhistmanager::PairHistManager<prefixSe, modes::Particle::kTrack, modes::Particle::kSigma0> mPairHistManagerSe;
  pairhistmanager::PairHistManager<prefixMe, modes::Particle::kTrack, modes::Particle::kSigma0> mPairHistManagerMe;
  closepairrejection::ClosePairRejectionTrackSigma0<prefixCprSe> mCprSe;
  closepairrejection::ClosePairRejectionTrackSigma0<prefixCprMe> mCprMe;
  paircleaner::TrackSigma0PairCleaner<paircleaner::PrefixPairCleanerTrackSigma0Se> mPcSe;
  paircleaner::TrackSigma0PairCleaner<paircleaner::PrefixPairCleanerTrackSigma0Me> mPcMe;
  pairhistmanager::MixingPolicy mMixingPolicy = pairhistmanager::MixingPolicy::kVtxMult;
  int mMixingDepth = 5;
  int mEventStride = 1;
};

// Track-TwoPhotonResonance pair builder.
// Note: close pair rejection is a no-op (ClosePairRejectionTrackTwoPhotonResonance) and pair cleaning
// reuses the plain TrackTrackPairCleaner (globalIndex-only), since photon daughters are, for
// now, not indexed into FTracks: they are TPC-only tracks, so they cannot be confused for a
// global track the way two V0 daughters or a track and a V0 daughter can.
template <auto& prefixTrack,
          auto& prefixResonance,
          auto& prefixDau1,
          auto& prefixDau2,
          auto& prefixTrackMe,
          auto& prefixResonanceMe,
          auto& prefixDau1Me,
          auto& prefixDau2Me,
          auto& prefixSe,
          auto& prefixMe,
          auto& prefixCprSe,
          auto& prefixCprMe,
          modes::TwoPhotonResonance resonanceType>
class PairTrackTwoPhotonResonanceBuilder
{
 public:
  PairTrackTwoPhotonResonanceBuilder() = default;
  ~PairTrackTwoPhotonResonanceBuilder() = default;

  template <modes::Mode modeSe,
            modes::Mode modeMe,
            typename T1,
            typename T2,
            typename T3,
            typename T4,
            typename T5,
            typename T6,
            typename T7,
            typename T8,
            typename T9,
            typename T10,
            typename T11,
            typename T12,
            typename T13,
            typename T14,
            typename T15,
            typename T16,
            typename T17>
  void init(o2::framework::HistogramRegistry* registry,
            T1 const& confCollisionBinning,
            T2 const& confTrackSelection,
            T3 const& confTrackCleaner,
            T4 const& confResonanceSelection,
            T5 const& confResonanceCleaner,
            T6 const& confCpr,
            T7 const& confMixing,
            T8 const& confPairBinning,
            T9 const& confPairCuts,
            T10 const& confDauQaBinning,
            std::map<T11, std::vector<o2::framework::AxisSpec>> const& colHistSpec,
            std::map<T12, std::vector<o2::framework::AxisSpec>> const& trackHistSpec,
            std::map<T13, std::vector<o2::framework::AxisSpec>> const& resonanceHistSpec,
            std::map<T14, std::vector<o2::framework::AxisSpec>> const& dauHistSpec,
            std::map<T15, std::vector<o2::framework::AxisSpec>> const& pairHistSpec,
            std::map<T16, std::vector<o2::framework::AxisSpec>> const& cprHistSpec,
            std::map<T17, std::vector<o2::framework::AxisSpec>> const& pairCleanerHistSpec)
  {
    mTrackCleaner.init(confTrackCleaner);
    mResonanceCleaner.init(confResonanceCleaner);
    mColHistManagerSe.template init<modeSe>(registry, colHistSpec, confCollisionBinning);
    mColHistManagerMe.template init<modeMe>(registry, colHistSpec, confCollisionBinning);

    mTrackHistManagerSe.template init<modeSe>(registry, trackHistSpec, confTrackSelection);
    mResonanceHistManagerSe.template init<modeSe>(registry, resonanceHistSpec, dauHistSpec, confDauQaBinning);
    mTrackHistManagerMe.template init<modeMe>(registry, trackHistSpec, confTrackSelection);
    mResonanceHistManagerMe.template init<modeMe>(registry, resonanceHistSpec, dauHistSpec, confDauQaBinning);

    mPairHistManagerSe.template init<modeSe>(registry, pairHistSpec, confPairBinning, confPairCuts, confMixing);
    mPairHistManagerSe.setMass(confTrackSelection.pdgCodeAbs.value, confResonanceSelection.pdgCodeAbs.value);
    mPairHistManagerSe.setCharge(confTrackSelection.chargeAbs.value, 1);
    mCprSe.init(registry, cprHistSpec, confCpr, confTrackSelection.chargeAbs.value);

    mPairHistManagerMe.template init<modeMe>(registry, pairHistSpec, confPairBinning, confPairCuts, confMixing);
    mPairHistManagerMe.setMass(confTrackSelection.pdgCodeAbs.value, confResonanceSelection.pdgCodeAbs.value);
    mPairHistManagerMe.setCharge(confTrackSelection.chargeAbs.value, 1);
    mCprMe.init(registry, cprHistSpec, confCpr, confTrackSelection.chargeAbs.value);

    mPcSe.template init<modeSe>(registry, pairCleanerHistSpec, confPairCuts);
    mPcMe.template init<modeMe>(registry, pairCleanerHistSpec, confPairCuts);

    // setup mixing
    mMixingPolicy = static_cast<pairhistmanager::MixingPolicy>(confMixing.policy.value);
    mMixingDepth = confMixing.depth.value;
    mEventStride = confMixing.eventStride.value;
  }

  /// \return true if at least one pair passed all pair selections (usable as pair trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5>
  bool processSameEvent(T1 const& col, T2& trackPartition, T3& resonancePartition, T4& photonTable, T5& cache)
  {
    auto trackSlice = trackPartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto resonanceSlice = resonancePartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (trackSlice.size() < nLimitPartitionParticles || resonanceSlice.size() < nLimitPartitionParticles) {
      return false;
    }
    mCprSe.setMagField(col.magField());
    return pairprocesshelpers::processSameEvent<mode>(trackSlice, resonanceSlice, col, mTrackHistManagerSe, mResonanceHistManagerSe, mPairHistManagerSe, mCprSe, mPcSe, mColHistManagerSe, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tie(photonTable));
  }

  /// mc: the resonances are joined with their label table, the photons with FPhotonLabels
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9>
  bool processSameEvent(T1 const& col, T2 const& mcCols, T3& trackPartition, T4& resonancePartition, T5& photonTable, T6 const& mcParticles, T7 const& mcMothers, T8 const& mcPartonicMothers, T9& cache)
  {
    auto trackSlice = trackPartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto resonanceSlice = resonancePartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (trackSlice.size() < nLimitPartitionParticles || resonanceSlice.size() < nLimitPartitionParticles) {
      return false;
    }
    mCprSe.setMagField(col.magField());
    return pairprocesshelpers::processSameEvent<mode>(trackSlice, resonanceSlice, mcParticles, mcMothers, mcPartonicMothers, col, mcCols, mTrackHistManagerSe, mResonanceHistManagerSe, mPairHistManagerSe, mTrackCleaner, mResonanceCleaner, mCprSe, mPcSe, mColHistManagerSe, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tie(photonTable));
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11, typename T12>
  void processMixedEvent(T1 const& cols, T2 const& mcCols, T3& trackPartition, T4& resonancePartition, T5& photonTable, T6 const& mcParticles, T7 const& mcMothers, T8 const& mcPartonicMothers, T9& cache, T10& binsVtxMult, T11& binsVtxCent, T12& binsVtxMultCent)
  {
    switch (mMixingPolicy) {
      case static_cast<int>(pairhistmanager::kVtxMult):
        pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, trackPartition, resonancePartition, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mTrackCleaner, mResonanceCleaner, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mResonanceHistManagerMe, mColHistManagerMe, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tie(photonTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, trackPartition, resonancePartition, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mTrackCleaner, mResonanceCleaner, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mResonanceHistManagerMe, mColHistManagerMe, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tie(photonTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxMultCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, trackPartition, resonancePartition, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mTrackCleaner, mResonanceCleaner, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mResonanceHistManagerMe, mColHistManagerMe, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tie(photonTable));
        break;
      default:
        LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
    }
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8>
  void processMixedEvent(T1 const& cols, T2& trackPartition, T3& resonancePartition, T4& photonTable, T5& cache, T6& binsVtxMult, T7& binsVtxCent, T8& binsVtxMultCent)
  {
    switch (mMixingPolicy) {
      case static_cast<int>(pairhistmanager::kVtxMult):
        pairprocesshelpers::processMixedEvent<mode>(cols, trackPartition, resonancePartition, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mResonanceHistManagerMe, mColHistManagerMe, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tie(photonTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, trackPartition, resonancePartition, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mResonanceHistManagerMe, mColHistManagerMe, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tie(photonTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxMultCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, trackPartition, resonancePartition, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mResonanceHistManagerMe, mColHistManagerMe, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tie(photonTable));
        break;
      default:
        LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
    }
  }

 private:
  colhistmanager::CollisionHistManager<colhistmanager::PrefixSe> mColHistManagerSe;
  colhistmanager::CollisionHistManager<colhistmanager::PrefixMe> mColHistManagerMe;
  trackhistmanager::TrackHistManager<prefixTrack> mTrackHistManagerSe;
  twophotonresonancehistmanager::TwoPhotonResonanceHistManager<prefixResonance, prefixDau1, prefixDau2, resonanceType> mResonanceHistManagerSe;
  trackhistmanager::TrackHistManager<prefixTrackMe> mTrackHistManagerMe;
  twophotonresonancehistmanager::TwoPhotonResonanceHistManager<prefixResonanceMe, prefixDau1Me, prefixDau2Me, resonanceType> mResonanceHistManagerMe;
  pairhistmanager::PairHistManager<prefixSe, modes::Particle::kTrack, modes::Particle::kTwoPhotonResonance> mPairHistManagerSe;
  pairhistmanager::PairHistManager<prefixMe, modes::Particle::kTrack, modes::Particle::kTwoPhotonResonance> mPairHistManagerMe;
  closepairrejection::ClosePairRejectionTrackTwoPhotonResonance<prefixCprSe> mCprSe;
  closepairrejection::ClosePairRejectionTrackTwoPhotonResonance<prefixCprMe> mCprMe;
  particlecleaner::ParticleCleaner mTrackCleaner;
  particlecleaner::ParticleCleaner mResonanceCleaner;
  paircleaner::TrackTrackPairCleaner<paircleaner::PrefixPairCleanerTrackTwoPhotonResonanceSe> mPcSe;
  paircleaner::TrackTrackPairCleaner<paircleaner::PrefixPairCleanerTrackTwoPhotonResonanceMe> mPcMe;
  pairhistmanager::MixingPolicy mMixingPolicy = pairhistmanager::MixingPolicy::kVtxMult;
  int mMixingDepth = 5;
  int mEventStride = 1;
};

template <auto& prefixTrack,
          auto& prefixResonance,
          auto& prefixDau1,
          auto& prefixDau2,
          auto& prefixNeutralDau,
          auto& prefixPhotonDau1,
          auto& prefixPhotonDau2,
          auto& prefixTrackMe,
          auto& prefixResonanceMe,
          auto& prefixDau1Me,
          auto& prefixDau2Me,
          auto& prefixNeutralDauMe,
          auto& prefixPhotonDau1Me,
          auto& prefixPhotonDau2Me,
          auto& prefixSe,
          auto& prefixMe,
          auto& prefixCprSe,
          auto& prefixCprMe,
          modes::TwoTrackTwoPhotonResonance resonanceType,
          modes::TwoPhotonResonance neutralDauType>
class PairTrackTwoTrackTwoPhotonResonanceBuilder
{
 public:
  PairTrackTwoTrackTwoPhotonResonanceBuilder() = default;
  ~PairTrackTwoTrackTwoPhotonResonanceBuilder() = default;

  template <modes::Mode modeSe,
            modes::Mode modeMe,
            typename T1,
            typename T2,
            typename T3,
            typename T4,
            typename T5,
            typename T6,
            typename T7,
            typename T8,
            typename T9,
            typename T10,
            typename T11,
            typename T12,
            typename T13,
            typename T14,
            typename T15,
            typename T16,
            typename T17,
            typename T18,
            typename T19,
            typename T20>
  void init(o2::framework::HistogramRegistry* registry,
            T1 const& confCollisionBinning,
            T2 const& confTrackSelection,
            T3 const& confResonanceSelection,
            T4 const& confCpr,
            T5 const& confMixing,
            T6 const& confPairBinning,
            T7 const& confPairCuts,
            T8 const& confNeutralDauPhotonQaBinning,
            T9 const& confPosDauQaBinning,
            T10 const& confNegDauQaBinning,
            std::map<T11, std::vector<o2::framework::AxisSpec>> const& posDauHistSpec,
            std::map<T12, std::vector<o2::framework::AxisSpec>> const& negDauHistSpec,
            std::map<T13, std::vector<o2::framework::AxisSpec>> const& photonHistSpec,
            std::map<T14, std::vector<o2::framework::AxisSpec>> const& neutralDauHistSpec,
            std::map<T15, std::vector<o2::framework::AxisSpec>> const& colHistSpec,
            std::map<T16, std::vector<o2::framework::AxisSpec>> const& trackHistSpec,
            std::map<T17, std::vector<o2::framework::AxisSpec>> const& resonanceHistSpec,
            std::map<T18, std::vector<o2::framework::AxisSpec>> const& pairHistSpec,
            std::map<T19, std::vector<o2::framework::AxisSpec>> const& cprHistSpec,
            std::map<T20, std::vector<o2::framework::AxisSpec>> const& pairCleanerHistSpec)
  {
    mColHistManagerSe.template init<modeSe>(registry, colHistSpec, confCollisionBinning);
    mColHistManagerMe.template init<modeMe>(registry, colHistSpec, confCollisionBinning);

    // track cleaner?

    mTrackHistManagerSe.template init<modeSe>(registry, trackHistSpec, confTrackSelection);
    mResonanceHistManagerSe.template init<modeSe>(registry, resonanceHistSpec, posDauHistSpec, negDauHistSpec, neutralDauHistSpec, photonHistSpec, confPosDauQaBinning, confNegDauQaBinning, confNeutralDauPhotonQaBinning);
    mTrackHistManagerMe.template init<modeMe>(registry, trackHistSpec, confTrackSelection);
    mResonanceHistManagerMe.template init<modeMe>(registry, resonanceHistSpec, posDauHistSpec, negDauHistSpec, neutralDauHistSpec, photonHistSpec, confPosDauQaBinning, confNegDauQaBinning, confNeutralDauPhotonQaBinning);
    mPairHistManagerSe.template init<modeSe>(registry, pairHistSpec, confPairBinning, confPairCuts, confMixing);
    mPairHistManagerSe.setMass(confTrackSelection.pdgCodeAbs.value, confResonanceSelection.pdgCodeAbs.value);
    mPairHistManagerSe.setCharge(confTrackSelection.chargeAbs.value, 1);
    mCprSe.init(registry, cprHistSpec, confCpr, confTrackSelection.chargeAbs.value);

    mPairHistManagerMe.template init<modeMe>(registry, pairHistSpec, confPairBinning, confPairCuts, confMixing);
    mPairHistManagerMe.setMass(confTrackSelection.pdgCodeAbs.value, confResonanceSelection.pdgCodeAbs.value);
    mPairHistManagerMe.setCharge(confTrackSelection.chargeAbs.value, 1);
    mCprMe.init(registry, cprHistSpec, confCpr, confTrackSelection.chargeAbs.value);

    mPcSe.template init<modeSe>(registry, pairCleanerHistSpec, confPairCuts);
    mPcMe.template init<modeMe>(registry, pairCleanerHistSpec, confPairCuts);

    // setup mixing
    mMixingPolicy = static_cast<pairhistmanager::MixingPolicy>(confMixing.policy.value);
    mMixingDepth = confMixing.depth.value;
    mEventStride = confMixing.eventStride.value;
  }

  /// \return true if at least one pair passed all pair selections (usable as pair trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7>
  bool processSameEvent(T1 const& col, T2& trackPartition, T3& resonancePartition, T4& trackTable, T5& neutralDauTable, T6& photonTable, T7& cache)
  {
    auto trackSlice = trackPartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto resonanceSlice = resonancePartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (trackSlice.size() < nLimitPartitionParticles || resonanceSlice.size() < nLimitPartitionParticles) {
      return false;
    }
    mCprSe.setMagField(col.magField());
    return pairprocesshelpers::processSameEvent<mode>(trackSlice, resonanceSlice, col, mTrackHistManagerSe, mResonanceHistManagerSe, mPairHistManagerSe, mCprSe, mPcSe, mColHistManagerSe, std::tie(trackTable), std::tie(trackTable), std::tie(trackTable), std::tuple<>{}, std::tie(trackTable, neutralDauTable, photonTable));
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10>
  void processMixedEvent(T1 const& cols, T2& trackTable, T3& trackPartition, T4& resonancePartition, T5& neutralDauTable, T6& photonTable, T7& cache, T8& binsVtxMult, T9& binsVtxCent, T10& binsVtxMultCent)
  {
    switch (mMixingPolicy) {
      case static_cast<int>(pairhistmanager::kVtxMult):
        pairprocesshelpers::processMixedEvent<mode>(cols, trackPartition, resonancePartition, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mResonanceHistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(trackTable), std::tie(trackTable), std::tuple<>{}, std::tie(trackTable, neutralDauTable, photonTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, trackPartition, resonancePartition, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mResonanceHistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(trackTable), std::tie(trackTable), std::tuple<>{}, std::tie(trackTable, neutralDauTable, photonTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxMultCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, trackPartition, resonancePartition, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mResonanceHistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(trackTable), std::tie(trackTable), std::tuple<>{}, std::tie(trackTable, neutralDauTable, photonTable));
        break;
      default:
        LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
    }
  }

 private:
  colhistmanager::CollisionHistManager<colhistmanager::PrefixSe> mColHistManagerSe;
  colhistmanager::CollisionHistManager<colhistmanager::PrefixMe> mColHistManagerMe;
  trackhistmanager::TrackHistManager<prefixTrack> mTrackHistManagerSe;
  twotracktwophotonresonancehistmanager::TwoTrackTwoPhotonResonanceHistManager<prefixResonance, prefixDau1, prefixDau2, prefixNeutralDau, prefixPhotonDau1, prefixPhotonDau2, resonanceType, neutralDauType> mResonanceHistManagerSe;
  trackhistmanager::TrackHistManager<prefixTrackMe> mTrackHistManagerMe;
  twotracktwophotonresonancehistmanager::TwoTrackTwoPhotonResonanceHistManager<prefixResonanceMe, prefixDau1Me, prefixDau2Me, prefixNeutralDauMe, prefixPhotonDau1Me, prefixPhotonDau2Me, resonanceType, neutralDauType> mResonanceHistManagerMe;
  pairhistmanager::PairHistManager<prefixSe, modes::Particle::kTrack, modes::Particle::kTwoTrackTwoPhotonResonance> mPairHistManagerSe;
  pairhistmanager::PairHistManager<prefixMe, modes::Particle::kTrack, modes::Particle::kTwoTrackTwoPhotonResonance> mPairHistManagerMe;
  closepairrejection::ClosePairRejectionTrackV0<prefixCprSe> mCprSe;                                      // cpr for twotracktwophotonresonances and v0 work the same way
  closepairrejection::ClosePairRejectionTrackV0<prefixCprMe> mCprMe;                                      // cpr for twotracktwophotonresonances and v0 work the same way
  paircleaner::TrackV0PairCleaner<paircleaner::PrefixPairCleanerTrackTwoTrackTwoPhotonResonanceSe> mPcSe; // pc for twotracktwophotonresonances and v0 work the same way
  paircleaner::TrackV0PairCleaner<paircleaner::PrefixPairCleanerTrackTwoTrackTwoPhotonResonanceMe> mPcMe; // pc for twotracktwophotonresonances and v0 work the same way
  pairhistmanager::MixingPolicy mMixingPolicy = pairhistmanager::MixingPolicy::kVtxMult;
  int mMixingDepth = 5;
  int mEventStride = 1;
};

template <auto& prefixTrack,
          auto& prefixResonance,
          auto& prefixPosDau,
          auto& prefixNegDau,
          auto& prefixTrackMe,
          auto& prefixResonanceMe,
          auto& prefixPosDauMe,
          auto& prefixNegDauMe,
          auto& prefixSe,
          auto& prefixMe,
          auto& prefixCprSe,
          auto& prefixCprMe,
          modes::TwoTrackResonance resonanceType>
class PairTrackTwoTrackResonanceBuilder
{
 public:
  PairTrackTwoTrackResonanceBuilder() = default;
  ~PairTrackTwoTrackResonanceBuilder() = default;

  template <modes::Mode modeSe,
            modes::Mode modeMe,
            typename T1,
            typename T2,
            typename T3,
            typename T4,
            typename T5,
            typename T6,
            typename T7,
            typename T8,
            typename T9,
            typename T10,
            typename T11,
            typename T12,
            typename T13,
            typename T14,
            typename T15,
            typename T16,
            typename T17>
  void init(o2::framework::HistogramRegistry* registry,
            T1 const& confCollisionBinning,
            T2 const& confTrackSelection,
            T3 const& confTrackCleaner,
            T4 const& confResonanceSelection,
            T5 const& confResonanceCleaner,
            T6 const& confCpr,
            T7 const& confMixing,
            T8 const& confPairBinning,
            T9 const& confPairCuts,
            std::map<T10, std::vector<o2::framework::AxisSpec>> const& colHistSpec,
            std::map<T11, std::vector<o2::framework::AxisSpec>> const& trackHistSpec,
            std::map<T12, std::vector<o2::framework::AxisSpec>> const& resonanceHistSpec,
            std::map<T13, std::vector<o2::framework::AxisSpec>> const& posDauHistSpec,
            std::map<T14, std::vector<o2::framework::AxisSpec>> const& negDauHistSpec,
            std::map<T15, std::vector<o2::framework::AxisSpec>> const& pairHistSpec,
            std::map<T16, std::vector<o2::framework::AxisSpec>> const& cprHistSpec,
            std::map<T17, std::vector<o2::framework::AxisSpec>> const& pairCleanerHistSpec)
  {
    mTrackCleaner.init(confTrackCleaner);
    mResonanceCleaner.init(confResonanceCleaner);
    mColHistManagerSe.template init<modeSe>(registry, colHistSpec, confCollisionBinning);
    mColHistManagerMe.template init<modeMe>(registry, colHistSpec, confCollisionBinning);

    mTrackHistManagerSe.template init<modeSe>(registry, trackHistSpec, confTrackSelection);
    mResonanceHistManagerSe.template init<modeSe>(registry, resonanceHistSpec, confResonanceSelection, posDauHistSpec, negDauHistSpec);
    mTrackHistManagerMe.template init<modeMe>(registry, trackHistSpec, confTrackSelection);
    mResonanceHistManagerMe.template init<modeMe>(registry, resonanceHistSpec, confResonanceSelection, posDauHistSpec, negDauHistSpec);

    mPairHistManagerSe.template init<modeSe>(registry, pairHistSpec, confPairBinning, confPairCuts, confMixing);
    mPairHistManagerSe.setMass(confTrackSelection.pdgCodeAbs.value, confResonanceSelection.pdgCodeAbs.value);
    mPairHistManagerSe.setCharge(confTrackSelection.chargeAbs.value, 1);
    mCprSe.init(registry, cprHistSpec, confCpr, confTrackSelection.chargeAbs.value);

    mPairHistManagerMe.template init<modeMe>(registry, pairHistSpec, confPairBinning, confPairCuts, confMixing);
    mPairHistManagerMe.setMass(confTrackSelection.pdgCodeAbs.value, confResonanceSelection.pdgCodeAbs.value);
    mPairHistManagerMe.setCharge(confTrackSelection.chargeAbs.value, 1);
    mCprMe.init(registry, cprHistSpec, confCpr, confTrackSelection.chargeAbs.value);
    mPcSe.template init<modeSe>(registry, pairCleanerHistSpec, confPairCuts);
    mPcMe.template init<modeMe>(registry, pairCleanerHistSpec, confPairCuts);

    // setup mixing
    mMixingPolicy = static_cast<pairhistmanager::MixingPolicy>(confMixing.policy.value);
    mMixingDepth = confMixing.depth.value;
    mEventStride = confMixing.eventStride.value;
  }

  /// \return true if at least one pair passed all pair selections (usable as pair trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6>
  bool processSameEvent(T1 const& col, T2& trackTable, T3& trackPartition, T4& /*resonanceTable*/, T5& resonancePartition, T6& cache)
  {
    auto trackSlice = trackPartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto resonanaceSlice = resonancePartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (trackSlice.size() < nLimitPartitionParticles || resonanaceSlice.size() < nLimitPartitionParticles) {
      return false;
    }
    mCprSe.setMagField(col.magField());
    return pairprocesshelpers::processSameEvent<mode>(trackSlice, resonanaceSlice, col, mTrackHistManagerSe, mResonanceHistManagerSe, mPairHistManagerSe, mCprSe, mPcSe, mColHistManagerSe, std::tie(trackTable), std::tie(trackTable), std::tie(trackTable), std::tuple<>{}, std::tie(trackTable));
  }

  /// mc: the tracks (also the resonance daughters) are joined with FTrackLabels, the resonances with their label table
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9>
  bool processSameEvent(T1 const& col, T2 const& mcCols, T3& trackTable, T4& trackPartition, T5& resonancePartition, T6 const& mcParticles, T7 const& mcMothers, T8 const& mcPartonicMothers, T9& cache)
  {
    auto trackSlice = trackPartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto resonanceSlice = resonancePartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (trackSlice.size() < nLimitPartitionParticles || resonanceSlice.size() < nLimitPartitionParticles) {
      return false;
    }
    mCprSe.setMagField(col.magField());
    return pairprocesshelpers::processSameEvent<mode>(trackSlice, resonanceSlice, mcParticles, mcMothers, mcPartonicMothers, col, mcCols, mTrackHistManagerSe, mResonanceHistManagerSe, mPairHistManagerSe, mTrackCleaner, mResonanceCleaner, mCprSe, mPcSe, mColHistManagerSe, std::tie(trackTable), std::tie(trackTable), std::tie(trackTable), std::tuple<>{}, std::tie(trackTable));
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11, typename T12>
  void processMixedEvent(T1 const& cols, T2 const& mcCols, T3& trackTable, T4& trackPartition, T5& resonancePartition, T6 const& mcParticles, T7 const& mcMothers, T8 const& mcPartonicMothers, T9& cache, T10& binsVtxMult, T11& binsVtxCent, T12& binsVtxMultCent)
  {
    switch (mMixingPolicy) {
      case static_cast<int>(pairhistmanager::kVtxMult):
        pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, trackPartition, resonancePartition, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mTrackCleaner, mResonanceCleaner, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mResonanceHistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(trackTable), std::tie(trackTable), std::tuple<>{}, std::tie(trackTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, trackPartition, resonancePartition, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mTrackCleaner, mResonanceCleaner, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mResonanceHistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(trackTable), std::tie(trackTable), std::tuple<>{}, std::tie(trackTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxMultCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, trackPartition, resonancePartition, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mTrackCleaner, mResonanceCleaner, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mResonanceHistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(trackTable), std::tie(trackTable), std::tuple<>{}, std::tie(trackTable));
        break;
      default:
        LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
    }
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8>
  void processMixedEvent(T1 const& cols, T2& trackTable, T3& trackPartition, T4& resonancePartition, T5& cache, T6& binsVtxMult, T7& binsVtxCent, T8& binsVtxMultCent)
  {
    switch (mMixingPolicy) {
      case static_cast<int>(pairhistmanager::kVtxMult):
        pairprocesshelpers::processMixedEvent<mode>(cols, trackPartition, resonancePartition, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mResonanceHistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(trackTable), std::tie(trackTable), std::tuple<>{}, std::tie(trackTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, trackPartition, resonancePartition, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mResonanceHistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(trackTable), std::tie(trackTable), std::tuple<>{}, std::tie(trackTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxMultCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, trackPartition, resonancePartition, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mResonanceHistManagerMe, mColHistManagerMe, std::tie(trackTable), std::tie(trackTable), std::tie(trackTable), std::tuple<>{}, std::tie(trackTable));
        break;
      default:
        LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
    }
  }

 private:
  colhistmanager::CollisionHistManager<colhistmanager::PrefixSe> mColHistManagerSe;
  colhistmanager::CollisionHistManager<colhistmanager::PrefixMe> mColHistManagerMe;
  trackhistmanager::TrackHistManager<prefixTrack> mTrackHistManagerSe;
  twotrackresonancehistmanager::TwoTrackResonanceHistManager<prefixResonance, prefixPosDau, prefixNegDau, resonanceType> mResonanceHistManagerSe;
  trackhistmanager::TrackHistManager<prefixTrackMe> mTrackHistManagerMe;
  twotrackresonancehistmanager::TwoTrackResonanceHistManager<prefixResonanceMe, prefixPosDauMe, prefixNegDauMe, resonanceType> mResonanceHistManagerMe;
  pairhistmanager::PairHistManager<prefixSe, modes::Particle::kTrack, modes::Particle::kTwoTrackResonance> mPairHistManagerSe;
  pairhistmanager::PairHistManager<prefixMe, modes::Particle::kTrack, modes::Particle::kTwoTrackResonance> mPairHistManagerMe;
  closepairrejection::ClosePairRejectionTrackV0<prefixCprSe> mCprSe; // cpr for twotrackresonances and v0 work the same way
  closepairrejection::ClosePairRejectionTrackV0<prefixCprMe> mCprMe; // cpr for twotrackresonances and v0 work the same way
  particlecleaner::ParticleCleaner mTrackCleaner;
  particlecleaner::ParticleCleaner mResonanceCleaner;
  paircleaner::TrackV0PairCleaner<paircleaner::PrefixPairCleanerTrackResonanceSe> mPcSe; // pc for twotrackresonances and v0 work the same way
  paircleaner::TrackV0PairCleaner<paircleaner::PrefixPairCleanerTrackResonanceMe> mPcMe; // pc for twotrackresonances and v0 work the same way
  pairhistmanager::MixingPolicy mMixingPolicy = pairhistmanager::MixingPolicy::kVtxMult;
  int mMixingDepth = 5;
  int mEventStride = 1;
};

template <auto& prefixV0,
          auto& prefixV0PosDau,
          auto& prefixV0NegDau,
          auto& prefixResonance,
          auto& prefixResonancePosDau,
          auto& prefixResonanceNegDau,
          auto& prefixV0Me,
          auto& prefixV0PosDauMe,
          auto& prefixV0NegDauMe,
          auto& prefixResonanceMe,
          auto& prefixResonancePosDauMe,
          auto& prefixResonanceNegDauMe,
          auto& prefixSe,
          auto& prefixMe,
          auto& prefixCprPosSe,
          auto& prefixCprNegSe,
          auto& prefixCprPosMe,
          auto& prefixCprNegMe,
          modes::V0 v0Type,
          modes::TwoTrackResonance resonanceType>
class PairV0TwoTrackResonanceBuilder
{
 public:
  PairV0TwoTrackResonanceBuilder() = default;
  ~PairV0TwoTrackResonanceBuilder() = default;

  template <modes::Mode modeSe,
            modes::Mode modeMe,
            typename T1,
            typename T2,
            typename T3,
            typename T4,
            typename T5,
            typename T6,
            typename T7,
            typename T8,
            typename T9,
            typename T10,
            typename T11,
            typename T12,
            typename T13,
            typename T14,
            typename T15,
            typename T16,
            typename T17,
            typename T18,
            typename T19,
            typename T20,
            typename T21>
  void init(o2::framework::HistogramRegistry* registry,
            T1 const& confCollisionBinning,
            T2 const& confV0Selection,
            T3 const& confV0Cleaner,
            T4 const& confResonanceSelection,
            T5 const& confResonanceCleaner,
            T6 const& confCprPos,
            T7 const& confCprNeg,
            T8 const& confMixing,
            T9 const& confPairBinning,
            T10 const& confPairCuts,
            std::map<T11, std::vector<o2::framework::AxisSpec>> const& colHistSpec,
            std::map<T12, std::vector<o2::framework::AxisSpec>> const& v0HistSpec,
            std::map<T13, std::vector<o2::framework::AxisSpec>> const& V0posDauHistSpec,
            std::map<T14, std::vector<o2::framework::AxisSpec>> const& V0negDauHistSpec,
            std::map<T15, std::vector<o2::framework::AxisSpec>> const& resonanceHistSpec,
            std::map<T16, std::vector<o2::framework::AxisSpec>> const& ResonancePosDauHistSpec,
            std::map<T17, std::vector<o2::framework::AxisSpec>> const& ResonanceNegDauHistSpec,
            std::map<T18, std::vector<o2::framework::AxisSpec>> const& pairHistSpec,
            std::map<T19, std::vector<o2::framework::AxisSpec>> const& cprHistSpecPos,
            std::map<T20, std::vector<o2::framework::AxisSpec>> const& cprHistSpecNeg,
            std::map<T21, std::vector<o2::framework::AxisSpec>> const& pairCleanerHistSpec)
  {
    mV0Cleaner.init(confV0Cleaner);
    mResonanceCleaner.init(confResonanceCleaner);
    mColHistManagerSe.template init<modeSe>(registry, colHistSpec, confCollisionBinning);
    mColHistManagerMe.template init<modeMe>(registry, colHistSpec, confCollisionBinning);

    mV0HistManagerSe.template init<modeSe>(registry, v0HistSpec, confV0Selection, V0posDauHistSpec, V0negDauHistSpec);
    mResonanceHistManagerSe.template init<modeSe>(registry, resonanceHistSpec, confResonanceSelection, ResonancePosDauHistSpec, ResonanceNegDauHistSpec);
    mV0HistManagerMe.template init<modeMe>(registry, v0HistSpec, confV0Selection, V0posDauHistSpec, V0negDauHistSpec);
    mResonanceHistManagerMe.template init<modeMe>(registry, resonanceHistSpec, confResonanceSelection, ResonancePosDauHistSpec, ResonanceNegDauHistSpec);

    mPairHistManagerSe.template init<modeSe>(registry, pairHistSpec, confPairBinning, confPairCuts, confMixing);
    mPairHistManagerSe.setMass(confV0Selection.pdgCodeAbs.value, confResonanceSelection.pdgCodeAbs.value);
    mPairHistManagerSe.setCharge(1, 1); // set charge to 1
    mCprSe.init(registry, cprHistSpecPos, cprHistSpecNeg, confCprPos, confCprNeg);

    mPairHistManagerMe.template init<modeMe>(registry, pairHistSpec, confPairBinning, confPairCuts, confMixing);
    mPairHistManagerMe.setMass(confV0Selection.pdgCodeAbs.value, confResonanceSelection.pdgCodeAbs.value);
    mPairHistManagerMe.setCharge(1, 1); // set charge to 1
    mCprMe.init(registry, cprHistSpecPos, cprHistSpecNeg, confCprPos, confCprNeg);
    mPcSe.template init<modeSe>(registry, pairCleanerHistSpec, confPairCuts);
    mPcMe.template init<modeMe>(registry, pairCleanerHistSpec, confPairCuts);

    // setup mixing
    mMixingPolicy = static_cast<pairhistmanager::MixingPolicy>(confMixing.policy.value);
    mMixingDepth = confMixing.depth.value;
    mEventStride = confMixing.eventStride.value;
  }

  /// \return true if at least one pair passed all pair selections (usable as pair trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6>
  bool processSameEvent(T1 const& col, T2& trackTable, T3 const& daughterTable, T4& v0Partition, T5& resonancePartition, T6& cache)
  {
    auto v0Slice = v0Partition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto resonanaceSlice = resonancePartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (v0Slice.size() < nLimitPartitionParticles || resonanaceSlice.size() < nLimitPartitionParticles) {
      return false;
    }
    mCprSe.setMagField(col.magField());
    return pairprocesshelpers::processSameEvent<mode>(v0Slice, resonanaceSlice, col, mV0HistManagerSe, mResonanceHistManagerSe, mPairHistManagerSe, mCprSe, mPcSe, mColHistManagerSe, std::tuple<>{}, std::tie(daughterTable), std::tie(trackTable), std::tie(daughterTable), std::tie(trackTable));
  }

  /// mc: the daughters are joined with FDaughterLabels, the tracks (resonance daughters) with FTrackLabels, the v0s
  /// and the resonances with their label tables
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10>
  bool processSameEvent(T1 const& col, T2 const& mcCols, T3& trackTable, T4 const& daughterTable, T5& v0Partition, T6& resonancePartition, T7 const& mcParticles, T8 const& mcMothers, T9 const& mcPartonicMothers, T10& cache)
  {
    auto v0Slice = v0Partition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto resonanceSlice = resonancePartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (v0Slice.size() < nLimitPartitionParticles || resonanceSlice.size() < nLimitPartitionParticles) {
      return false;
    }
    mCprSe.setMagField(col.magField());
    return pairprocesshelpers::processSameEvent<mode>(v0Slice, resonanceSlice, mcParticles, mcMothers, mcPartonicMothers, col, mcCols, mV0HistManagerSe, mResonanceHistManagerSe, mPairHistManagerSe, mV0Cleaner, mResonanceCleaner, mCprSe, mPcSe, mColHistManagerSe, std::tuple<>{}, std::tie(daughterTable), std::tie(trackTable), std::tie(daughterTable), std::tie(trackTable));
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11, typename T12, typename T13>
  void processMixedEvent(T1 const& cols, T2 const& mcCols, T3& trackTable, T4 const& daughterTable, T5& v0Partition, T6& resonancePartition, T7 const& mcParticles, T8 const& mcMothers, T9 const& mcPartonicMothers, T10& cache, T11& binsVtxMult, T12& binsVtxCent, T13& binsVtxMultCent)
  {
    switch (mMixingPolicy) {
      case static_cast<int>(pairhistmanager::kVtxMult):
        pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, v0Partition, resonancePartition, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mV0Cleaner, mResonanceCleaner, mCprMe, mPcMe, mEventStride, mV0HistManagerMe, mResonanceHistManagerMe, mColHistManagerMe, std::tuple<>{}, std::tie(daughterTable), std::tie(trackTable), std::tie(daughterTable), std::tie(trackTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, v0Partition, resonancePartition, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mV0Cleaner, mResonanceCleaner, mCprMe, mPcMe, mEventStride, mV0HistManagerMe, mResonanceHistManagerMe, mColHistManagerMe, std::tuple<>{}, std::tie(daughterTable), std::tie(trackTable), std::tie(daughterTable), std::tie(trackTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxMultCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, v0Partition, resonancePartition, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mV0Cleaner, mResonanceCleaner, mCprMe, mPcMe, mEventStride, mV0HistManagerMe, mResonanceHistManagerMe, mColHistManagerMe, std::tuple<>{}, std::tie(daughterTable), std::tie(trackTable), std::tie(daughterTable), std::tie(trackTable));
        break;
      default:
        LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
    }
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9>
  void processMixedEvent(T1 const& cols, T2& trackTable, T3 const& daughterTable, T4& v0Partition, T5& resonancePartition, T6& cache, T7& binsVtxMult, T8& binsVtxCent, T9& binsVtxMultCent)
  {
    switch (mMixingPolicy) {
      case static_cast<int>(pairhistmanager::kVtxMult):
        pairprocesshelpers::processMixedEvent<mode>(cols, v0Partition, resonancePartition, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mV0HistManagerMe, mResonanceHistManagerMe, mColHistManagerMe, std::tuple<>{}, std::tie(daughterTable), std::tie(trackTable), std::tie(daughterTable), std::tie(trackTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, v0Partition, resonancePartition, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mV0HistManagerMe, mResonanceHistManagerMe, mColHistManagerMe, std::tuple<>{}, std::tie(daughterTable), std::tie(trackTable), std::tie(daughterTable), std::tie(trackTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxMultCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, v0Partition, resonancePartition, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mV0HistManagerMe, mResonanceHistManagerMe, mColHistManagerMe, std::tuple<>{}, std::tie(daughterTable), std::tie(trackTable), std::tie(daughterTable), std::tie(trackTable));
        break;
      default:
        LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
    }
  }

 private:
  colhistmanager::CollisionHistManager<colhistmanager::PrefixSe> mColHistManagerSe;
  colhistmanager::CollisionHistManager<colhistmanager::PrefixMe> mColHistManagerMe;
  v0histmanager::V0HistManager<prefixV0, prefixV0PosDau, prefixV0NegDau, v0Type> mV0HistManagerSe;
  twotrackresonancehistmanager::TwoTrackResonanceHistManager<prefixResonance, prefixResonancePosDau, prefixResonanceNegDau, resonanceType> mResonanceHistManagerSe;
  v0histmanager::V0HistManager<prefixV0Me, prefixV0PosDauMe, prefixV0NegDauMe, v0Type> mV0HistManagerMe;
  twotrackresonancehistmanager::TwoTrackResonanceHistManager<prefixResonanceMe, prefixResonancePosDauMe, prefixResonanceNegDauMe, resonanceType> mResonanceHistManagerMe;
  pairhistmanager::PairHistManager<prefixSe, modes::Particle::kV0, modes::Particle::kTwoTrackResonance> mPairHistManagerSe;
  pairhistmanager::PairHistManager<prefixMe, modes::Particle::kV0, modes::Particle::kTwoTrackResonance> mPairHistManagerMe;
  closepairrejection::ClosePairRejectionV0V0<prefixCprPosSe, prefixCprNegSe> mCprSe; // cpr for twotrackresonances and v0 work the same way
  closepairrejection::ClosePairRejectionV0V0<prefixCprPosMe, prefixCprNegMe> mCprMe; // cpr for twotrackresonances and v0 work the same way
  particlecleaner::ParticleCleaner mV0Cleaner;
  particlecleaner::ParticleCleaner mResonanceCleaner;
  paircleaner::V0V0PairCleaner<paircleaner::PrefixPairCleanerV0ResonanceSe> mPcSe; // pc for twotrackresonances and v0 work the same way
  paircleaner::V0V0PairCleaner<paircleaner::PrefixPairCleanerV0ResonanceMe> mPcMe; // pc for twotrackresonances and v0 work the same way
  pairhistmanager::MixingPolicy mMixingPolicy = pairhistmanager::MixingPolicy::kVtxMult;
  int mMixingDepth = 5;
  int mEventStride = 1;
};

template <auto& prefixTrack,
          auto& prefixKink,
          auto& prefixChaDau,
          auto& prefixTrackMe,
          auto& prefixKinkMe,
          auto& prefixChaDauMe,
          auto& prefixSe,
          auto& prefixMe,
          auto& prefixCprSe,
          auto& prefixCprMe,
          modes::Kink kinkType>
class PairTrackKinkBuilder
{
 public:
  PairTrackKinkBuilder() = default;
  ~PairTrackKinkBuilder() = default;

  template <modes::Mode modeSe,
            modes::Mode modeMe,
            typename T1,
            typename T2,
            typename T3,
            typename T4,
            typename T5,
            typename T6,
            typename T7,
            typename T8,
            typename T9,
            typename T10,
            typename T11,
            typename T12,
            typename T13,
            typename T14,
            typename T15,
            typename T16>
  void init(o2::framework::HistogramRegistry* registry,
            T1 const& confCollisionBinning,
            T2 const& confTrackSelection,
            T3 const& confTrackCleaner,
            T4 const& confKinkSelection,
            T5 const& confKinkCleaner,
            T6 const& confCpr,
            T7 const& confMixing,
            T8 const& confPairBinning,
            T9 const& confPairCuts,
            std::map<T10, std::vector<o2::framework::AxisSpec>> const& colHistSpec,
            std::map<T11, std::vector<o2::framework::AxisSpec>> const& trackHistSpec,
            std::map<T12, std::vector<o2::framework::AxisSpec>> const& kinkHistSpec,
            std::map<T13, std::vector<o2::framework::AxisSpec>> const& chaDauHistSpec,
            std::map<T14, std::vector<o2::framework::AxisSpec>> const& pairHistSpec,
            std::map<T15, std::vector<o2::framework::AxisSpec>> const& cprHistSpec,
            std::map<T16, std::vector<o2::framework::AxisSpec>> const& pairCleanerHistSpec)
  {
    mColHistManagerSe.template init<modeSe>(registry, colHistSpec, confCollisionBinning);
    mColHistManagerMe.template init<modeMe>(registry, colHistSpec, confCollisionBinning);

    mTrackHistManagerSe.template init<modeSe>(registry, trackHistSpec, confTrackSelection);
    mKinkHistManagerSe.template init<modeSe>(registry, kinkHistSpec, confKinkSelection, chaDauHistSpec);
    mTrackHistManagerMe.template init<modeMe>(registry, trackHistSpec, confTrackSelection);
    mKinkHistManagerMe.template init<modeMe>(registry, kinkHistSpec, confKinkSelection, chaDauHistSpec);

    mTrackCleaner.init(confTrackCleaner);
    mKinkCleaner.init(confKinkCleaner);

    mPairHistManagerSe.template init<modeSe>(registry, pairHistSpec, confPairBinning, confPairCuts, confMixing);
    mPairHistManagerSe.setMass(confTrackSelection.pdgCodeAbs.value, confKinkSelection.pdgCodeAbs.value);
    mPairHistManagerSe.setCharge(confTrackSelection.chargeAbs.value, 1); // abs charge of kink daughter is always 1
    mCprSe.init(registry, cprHistSpec, confCpr, confTrackSelection.chargeAbs.value);

    mPairHistManagerMe.template init<modeMe>(registry, pairHistSpec, confPairBinning, confPairCuts, confMixing);
    mPairHistManagerMe.setMass(confTrackSelection.pdgCodeAbs.value, confKinkSelection.pdgCodeAbs.value);
    mPairHistManagerMe.setCharge(confTrackSelection.chargeAbs.value, 1); // abs charge of kink daughter is always 1
    mCprMe.init(registry, cprHistSpec, confCpr, confTrackSelection.chargeAbs.value);
    mPcSe.template init<modeSe>(registry, pairCleanerHistSpec, confPairCuts);
    mPcMe.template init<modeMe>(registry, pairCleanerHistSpec, confPairCuts);

    // setup mixing
    mMixingPolicy = static_cast<pairhistmanager::MixingPolicy>(confMixing.policy.value);
    mMixingDepth = confMixing.depth.value;
    mEventStride = confMixing.eventStride.value;
  }

  /// \return true if at least one pair passed all pair selections (usable as pair trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7>
  bool processSameEvent(T1 const& col, T2& trackTable, T3 const& daughterTable, T4& trackPartition, T5& /*kinktable*/, T6& kinkPartition, T7& cache)
  {
    auto trackSlice = trackPartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto kinkSlice = kinkPartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (trackSlice.size() < nLimitPartitionParticles || kinkSlice.size() < nLimitPartitionParticles) {
      return false;
    }
    mCprSe.setMagField(col.magField());
    return pairprocesshelpers::processSameEvent<mode>(trackSlice, kinkSlice, col, mTrackHistManagerSe, mKinkHistManagerSe, mPairHistManagerSe, mCprSe, mPcSe, mColHistManagerSe, std::tuple<>{}, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
  }

  /// \return true if at least one pair passed all pair selections (usable as pair trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11>
  bool processSameEvent(T1 const& col, T2 const& mcCols, T3& trackTable, T4 const& daughterTable, T5& trackPartition, T6& /*kinktable*/, T7& kinkPartition, T8 const& mcParticles, T9 const& mcMothers, T10 const& mcPartonicMothers, T11& cache)
  {
    auto trackSlice = trackPartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto kinkSlice = kinkPartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (trackSlice.size() < nLimitPartitionParticles || kinkSlice.size() < nLimitPartitionParticles) {
      return false;
    }
    mCprSe.setMagField(col.magField());
    return pairprocesshelpers::processSameEvent<mode>(trackSlice, kinkSlice, mcParticles, mcMothers, mcPartonicMothers, col, mcCols, mTrackHistManagerSe, mKinkHistManagerSe, mPairHistManagerSe, mTrackCleaner, mKinkCleaner, mCprSe, mPcSe, mColHistManagerSe, std::tuple<>{}, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9>
  void processMixedEvent(T1 const& cols, T2& trackTable, T3 const& daughterTable, T4& trackPartition, T5& kinkPartition, T6& cache, T7& binsVtxMult, T8& binsVtxCent, T9& binsVtxMultCent)
  {
    switch (mMixingPolicy) {
      case static_cast<int>(pairhistmanager::kVtxMult):
        pairprocesshelpers::processMixedEvent<mode>(cols, trackPartition, kinkPartition, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mKinkHistManagerMe, mColHistManagerMe, std::tuple<>{}, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, trackPartition, kinkPartition, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mKinkHistManagerMe, mColHistManagerMe, std::tuple<>{}, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxMultCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, trackPartition, kinkPartition, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mKinkHistManagerMe, mColHistManagerMe, std::tuple<>{}, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
        break;
      default:
        LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
    }
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11, typename T12, typename T13>
  void processMixedEvent(T1 const& cols, T2 const& mcCols, T3& trackTable, T4 const& daughterTable, T5& trackPartition, T6& kinkPartition, T7 const& mcParticles, T8 const& mcMothers, T9 const& mcPartonicMothers, T10& cache, T11& binsVtxMult, T12& binsVtxCent, T13& binsVtxMultCent)
  {
    switch (mMixingPolicy) {
      case static_cast<int>(pairhistmanager::kVtxMult):
        pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, trackPartition, kinkPartition, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mTrackCleaner, mKinkCleaner, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mKinkHistManagerMe, mColHistManagerMe, std::tuple<>{}, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, trackPartition, kinkPartition, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mTrackCleaner, mKinkCleaner, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mKinkHistManagerMe, mColHistManagerMe, std::tuple<>{}, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxMultCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, trackPartition, kinkPartition, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mTrackCleaner, mKinkCleaner, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mKinkHistManagerMe, mColHistManagerMe, std::tuple<>{}, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
        break;
      default:
        LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
    }
  }

 private:
  colhistmanager::CollisionHistManager<colhistmanager::PrefixSe> mColHistManagerSe;
  colhistmanager::CollisionHistManager<colhistmanager::PrefixMe> mColHistManagerMe;
  trackhistmanager::TrackHistManager<prefixTrack> mTrackHistManagerSe;
  kinkhistmanager::KinkHistManager<prefixKink, prefixChaDau, kinkType> mKinkHistManagerSe;
  trackhistmanager::TrackHistManager<prefixTrackMe> mTrackHistManagerMe;
  kinkhistmanager::KinkHistManager<prefixKinkMe, prefixChaDauMe, kinkType> mKinkHistManagerMe;
  particlecleaner::ParticleCleaner mTrackCleaner;
  particlecleaner::ParticleCleaner mKinkCleaner;
  pairhistmanager::PairHistManager<prefixSe, modes::Particle::kTrack, modes::Particle::kKink> mPairHistManagerSe;
  pairhistmanager::PairHistManager<prefixMe, modes::Particle::kTrack, modes::Particle::kKink> mPairHistManagerMe;
  closepairrejection::ClosePairRejectionTrackKink<prefixCprSe, kinkType> mCprSe;
  closepairrejection::ClosePairRejectionTrackKink<prefixCprMe, kinkType> mCprMe;
  paircleaner::TrackKinkPairCleaner<paircleaner::PrefixPairCleanerTrackKinkSe> mPcSe;
  paircleaner::TrackKinkPairCleaner<paircleaner::PrefixPairCleanerTrackKinkMe> mPcMe;
  pairhistmanager::MixingPolicy mMixingPolicy = pairhistmanager::MixingPolicy::kVtxMult;
  int mMixingDepth = 5;
  int mEventStride = 1;
};

template <auto& prefixTrack,
          auto& prefixCascade,
          auto& prefixBachelor,
          auto& prefixPosDau,
          auto& prefixNegDau,
          auto& prefixTrackMe,
          auto& prefixCascadeMe,
          auto& prefixBachelorMe,
          auto& prefixPosDauMe,
          auto& prefixNegDauMe,
          auto& prefixSe,
          auto& prefixMe,
          auto& prefixCprBachelorSe,
          auto& prefixCprV0DaughterSe,
          auto& prefixCprBachelorMe,
          auto& prefixCprV0DaughterMe,
          modes::Cascade cascadeType>
class PairTrackCascadeBuilder
{
 public:
  PairTrackCascadeBuilder() = default;
  ~PairTrackCascadeBuilder() = default;

  template <modes::Mode modeSe,
            modes::Mode modeMe,
            typename T1,
            typename T2,
            typename T3,
            typename T4,
            typename T5,
            typename T6,
            typename T7,
            typename T8,
            typename T9,
            typename T10,
            typename T11,
            typename T12,
            typename T13,
            typename T14,
            typename T15,
            typename T16,
            typename T17,
            typename T18,
            typename T19,
            typename T20>
  void init(o2::framework::HistogramRegistry* registry,
            T1 const& confCollisionBinning,
            T2 const& confTrackSelection,
            T3 const& confTrackCleaner,
            T4 const& confCascadeSelection,
            T5 const& confCascadeCleaner,
            T6 const& confCprBachelor,
            T7 const& confCprV0Daughter,
            T8 const& confMixing,
            T9 const& confPairBinning,
            T10 const& confPairCuts,
            std::map<T11, std::vector<o2::framework::AxisSpec>> const& colHistSpec,
            std::map<T12, std::vector<o2::framework::AxisSpec>> const& trackHistSpec,
            std::map<T13, std::vector<o2::framework::AxisSpec>> const& cascadeHistSpec,
            std::map<T14, std::vector<o2::framework::AxisSpec>> const& bachelorHistSpec,
            std::map<T15, std::vector<o2::framework::AxisSpec>> const& posDauHistSpec,
            std::map<T16, std::vector<o2::framework::AxisSpec>> const& negDauHistSpec,
            std::map<T17, std::vector<o2::framework::AxisSpec>> const& pairHistSpec,
            std::map<T18, std::vector<o2::framework::AxisSpec>> const& cprHistSpecBachelor,
            std::map<T19, std::vector<o2::framework::AxisSpec>> const& cprHistSpecV0Daughter,
            std::map<T20, std::vector<o2::framework::AxisSpec>> const& pairCleanerHistSpec)
  {
    mColHistManagerSe.template init<modeSe>(registry, colHistSpec, confCollisionBinning);
    mColHistManagerMe.template init<modeMe>(registry, colHistSpec, confCollisionBinning);

    mTrackHistManagerSe.template init<modeSe>(registry, trackHistSpec, confTrackSelection);
    mCascadeHistManagerSe.template init<modeSe>(registry, cascadeHistSpec, confCascadeSelection, bachelorHistSpec, posDauHistSpec, negDauHistSpec);
    mTrackHistManagerMe.template init<modeMe>(registry, trackHistSpec, confTrackSelection);
    mCascadeHistManagerMe.template init<modeMe>(registry, cascadeHistSpec, confCascadeSelection, bachelorHistSpec, posDauHistSpec, negDauHistSpec);

    mTrackCleaner.init(confTrackCleaner);
    mCascadeCleaner.init(confCascadeCleaner);

    mPairHistManagerSe.template init<modeSe>(registry, pairHistSpec, confPairBinning, confPairCuts, confMixing);
    mPairHistManagerSe.setMass(confTrackSelection.pdgCodeAbs.value, confCascadeSelection.pdgCodeAbs.value);
    mPairHistManagerSe.setCharge(confTrackSelection.chargeAbs.value, 1);
    mCprSe.init(registry, cprHistSpecBachelor, cprHistSpecV0Daughter, confCprBachelor, confCprV0Daughter, confTrackSelection.chargeAbs.value);

    mPairHistManagerMe.template init<modeMe>(registry, pairHistSpec, confPairBinning, confPairCuts, confMixing);
    mPairHistManagerMe.setMass(confTrackSelection.pdgCodeAbs.value, confCascadeSelection.pdgCodeAbs.value);
    mPairHistManagerMe.setCharge(confTrackSelection.chargeAbs.value, 1);
    mCprMe.init(registry, cprHistSpecBachelor, cprHistSpecV0Daughter, confCprBachelor, confCprV0Daughter, confTrackSelection.chargeAbs.value);
    mPcSe.template init<modeSe>(registry, pairCleanerHistSpec, confPairCuts);
    mPcMe.template init<modeMe>(registry, pairCleanerHistSpec, confPairCuts);

    // setup mixing
    mMixingPolicy = static_cast<pairhistmanager::MixingPolicy>(confMixing.policy.value);
    mMixingDepth = confMixing.depth.value;
    mEventStride = confMixing.eventStride.value;
  }

  /// \return true if at least one pair passed all pair selections (usable as pair trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7>
  bool processSameEvent(T1 const& col, T2& trackTable, T3 const& daughterTable, T4& trackPartition, T5& /*cascadeTable*/, T6& cascadePartition, T7& cache)
  {
    auto trackSlice = trackPartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto cascadeSlice = cascadePartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (trackSlice.size() < nLimitPartitionParticles || cascadeSlice.size() < nLimitPartitionParticles) {
      return false;
    }
    mCprSe.setMagField(col.magField());
    return pairprocesshelpers::processSameEvent<mode>(trackSlice, cascadeSlice, col, mTrackHistManagerSe, mCascadeHistManagerSe, mPairHistManagerSe, mCprSe, mPcSe, mColHistManagerSe, std::tuple<>{}, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
  }

  /// \return true if at least one pair passed all pair selections (usable as pair trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11>
  bool processSameEvent(T1 const& col, T2 const& mcCols, T3 const& trackTable, T4 const& daughterTable, T5& trackPartition, T6 const& /*cascadeTabel*/, T7& cascadePartition, T8 const& mcParticles, T9 const& mcMothers, T10 const& mcPartonicMothers, T11& cache)
  {
    auto trackSlice = trackPartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto cascadeSlice = cascadePartition->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (trackSlice.size() < nLimitPartitionParticles || cascadeSlice.size() < nLimitPartitionParticles) {
      return false;
    }
    mCprSe.setMagField(col.magField());
    return pairprocesshelpers::processSameEvent<mode>(trackSlice, cascadeSlice, mcParticles, mcMothers, mcPartonicMothers, col, mcCols, mTrackHistManagerSe, mCascadeHistManagerSe, mPairHistManagerSe, mTrackCleaner, mCascadeCleaner, mCprSe, mPcSe, mColHistManagerSe, std::tuple<>{}, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9>
  void processMixedEvent(T1 const& cols, T2& trackTable, T3 const& daughterTable, T4& trackPartition, T5& cascadePartition, T6& cache, T7& binsVtxMult, T8& binsVtxCent, T9& binsVtxMultCent)
  {
    switch (mMixingPolicy) {
      case static_cast<int>(pairhistmanager::kVtxMult):
        pairprocesshelpers::processMixedEvent<mode>(cols, trackPartition, cascadePartition, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mCascadeHistManagerMe, mColHistManagerMe, std::tuple<>{}, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, trackPartition, cascadePartition, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mCascadeHistManagerMe, mColHistManagerMe, std::tuple<>{}, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxMultCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, trackPartition, cascadePartition, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mCascadeHistManagerMe, mColHistManagerMe, std::tuple<>{}, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
        break;
      default:
        LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
    }
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11, typename T12, typename T13>
  void processMixedEvent(T1 const& cols, T2 const& mcCols, T3& trackTable, T4 const& daughterTable, T5& trackPartition, T6& cascadePartition, T7 const& mcParticles, T8 const& mcMothers, T9 const& mcPartonicMothers, T10& cache, T11& binsVtxMult, T12& binsVtxCent, T13& binsVtxMultCent)
  {
    switch (mMixingPolicy) {
      case static_cast<int>(pairhistmanager::kVtxMult):
        pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, trackPartition, cascadePartition, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mTrackCleaner, mCascadeCleaner, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mCascadeHistManagerMe, mColHistManagerMe, std::tuple<>{}, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, trackPartition, cascadePartition, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mTrackCleaner, mCascadeCleaner, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mCascadeHistManagerMe, mColHistManagerMe, std::tuple<>{}, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
        break;
      case static_cast<int>(pairhistmanager::kVtxMultCent):
        pairprocesshelpers::processMixedEvent<mode>(cols, mcCols, trackPartition, cascadePartition, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mTrackCleaner, mCascadeCleaner, mCprMe, mPcMe, mEventStride, mTrackHistManagerMe, mCascadeHistManagerMe, mColHistManagerMe, std::tuple<>{}, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
        break;
      default:
        LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
    }
  }

  /// whether the task needs to set up CCDB and load efficiency histograms for the angular
  /// weight at all -- mPairHistManagerSe/Me are init()'d from the same ConfPairBinning, so either
  /// one reports the same answer
  [[nodiscard]] bool angularUseWeight() const { return mPairHistManagerSe.angularUseWeight(); }
  /// called by the task once (e.g. in its own init()), after loading the per-species efficiency
  /// histograms from CCDB -- hands the same two histograms to both the same-event and
  /// mixed-event hist managers (shared ownership, see PairAngularHistManager)
  void setAngularEfficiencyHistograms(std::shared_ptr<TH1> const& effHist1, std::shared_ptr<TH1> const& effHist2)
  {
    mPairHistManagerSe.setAngularEfficiencyHistograms(effHist1, effHist2);
    mPairHistManagerMe.setAngularEfficiencyHistograms(effHist1, effHist2);
  }

 private:
  colhistmanager::CollisionHistManager<colhistmanager::PrefixSe> mColHistManagerSe;
  colhistmanager::CollisionHistManager<colhistmanager::PrefixMe> mColHistManagerMe;
  trackhistmanager::TrackHistManager<prefixTrack> mTrackHistManagerSe;
  cascadehistmanager::CascadeHistManager<prefixCascade, prefixBachelor, prefixPosDau, prefixNegDau, cascadeType> mCascadeHistManagerSe;
  trackhistmanager::TrackHistManager<prefixTrackMe> mTrackHistManagerMe;
  cascadehistmanager::CascadeHistManager<prefixCascadeMe, prefixBachelorMe, prefixPosDauMe, prefixNegDauMe, cascadeType> mCascadeHistManagerMe;
  particlecleaner::ParticleCleaner mTrackCleaner;
  particlecleaner::ParticleCleaner mCascadeCleaner;
  pairhistmanager::PairHistManager<prefixSe, modes::Particle::kTrack, modes::Particle::kCascade> mPairHistManagerSe;
  pairhistmanager::PairHistManager<prefixMe, modes::Particle::kTrack, modes::Particle::kCascade> mPairHistManagerMe;
  closepairrejection::ClosePairRejectionTrackCascade<prefixCprBachelorSe, prefixCprV0DaughterSe, cascadeType> mCprSe;
  closepairrejection::ClosePairRejectionTrackCascade<prefixCprBachelorMe, prefixCprV0DaughterMe, cascadeType> mCprMe;
  paircleaner::TrackCascadePairCleaner<paircleaner::PrefixPairCleanerTrackCascadeSe> mPcSe;
  paircleaner::TrackCascadePairCleaner<paircleaner::PrefixPairCleanerTrackCascadeMe> mPcMe;
  pairhistmanager::MixingPolicy mMixingPolicy = pairhistmanager::MixingPolicy::kVtxMult;
  int mMixingDepth = 5;
  int mEventStride = 1;
};

template <auto& prefixMcParticle1, auto& prefixMcParticle2, auto& prefixMcParticle1Me, auto& prefixMcParticle2Me, auto& prefixSe, auto& prefixMe, auto& prefixCprSe, auto& prefixCprMe>
class PairMcParticleMcParticleBuilder
{
 public:
  PairMcParticleMcParticleBuilder() = default;
  ~PairMcParticleMcParticleBuilder() = default;

  template <modes::Mode modeSe,
            modes::Mode modeMe,
            typename T1,
            typename T2,
            typename T3,
            typename T4,
            typename T5,
            typename T6,
            typename T7,
            typename T8,
            typename T9,
            typename T10,
            typename T11,
            typename T12,
            typename T13,
            typename T14,
            typename T15,
            typename T16,
            typename T17>
  void init(o2::framework::HistogramRegistry* registry,
            T1 const& confCollisionBinning,
            T2 const& confMcParticleSelection1,
            T3 const& confMcParticleSelection2,
            T4 const& confMcParticleBinning1,
            T5 const& confMcParticleBinning2,
            T6 const& confMcParticleCleaner1,
            T7 const& confMcParticleCleaner2,
            T8 const& confCpr,
            T9 const& confMixing,
            T10 const& confPairBinning,
            T11 const& confPairCuts,
            std::map<T12, std::vector<o2::framework::AxisSpec>> const& colHistSpec,
            std::map<T13, std::vector<o2::framework::AxisSpec>> const& mcParticleHistSpec1,
            std::map<T14, std::vector<o2::framework::AxisSpec>> const& mcParticleHistSpec2,
            std::map<T15, std::vector<o2::framework::AxisSpec>> const& pairHistSpec,
            std::map<T16, std::vector<o2::framework::AxisSpec>> const& cprHistSpec,
            std::map<T17, std::vector<o2::framework::AxisSpec>> const& pairCleanerHistSpec)
  {

    // check if correlate the same tracks or not
    mSameSpecies = confMixing.sameSpecies.value;

    mColHistManagerSe.template init<modeSe>(registry, colHistSpec, confCollisionBinning);
    mColHistManagerMe.template init<modeMe>(registry, colHistSpec, confCollisionBinning);
    mPairHistManagerSe.template init<modeSe>(registry, pairHistSpec, confPairBinning, confPairCuts, confMixing);
    mPairHistManagerMe.template init<modeMe>(registry, pairHistSpec, confPairBinning, confPairCuts, confMixing);
    mPcSe.template init<modeSe>(registry, pairCleanerHistSpec, confPairCuts);
    mPcMe.template init<modeMe>(registry, pairCleanerHistSpec, confPairCuts);

    if (mSameSpecies) {
      mMcParticleCleaner1.init(confMcParticleCleaner1);

      mMcParticleHistManagerSe1.init(registry, mcParticleHistSpec1, confMcParticleBinning1);
      mMcParticleHistManagerMe1.init(registry, mcParticleHistSpec1, confMcParticleBinning1);

      mPairHistManagerSe.setMass(confMcParticleSelection1.pdgCodeAbs.value, confMcParticleSelection1.pdgCodeAbs.value);
      mPairHistManagerSe.setCharge(1, 1);
      mCprSe.init(registry, cprHistSpec, confCpr);

      mPairHistManagerMe.setMass(confMcParticleSelection1.pdgCodeAbs.value, confMcParticleSelection1.pdgCodeAbs.value);
      mPairHistManagerMe.setCharge(1, 1);
      mCprMe.init(registry, cprHistSpec, confCpr);
    } else {
      mMcParticleCleaner1.init(confMcParticleCleaner1);
      mMcParticleCleaner2.init(confMcParticleCleaner2);
      mMcParticleHistManagerSe1.init(registry, mcParticleHistSpec1, confMcParticleBinning1);
      mMcParticleHistManagerSe2.init(registry, mcParticleHistSpec2, confMcParticleBinning2);
      mMcParticleHistManagerMe1.init(registry, mcParticleHistSpec1, confMcParticleBinning1);
      mMcParticleHistManagerMe2.init(registry, mcParticleHistSpec2, confMcParticleBinning2);

      mPairHistManagerSe.setMass(confMcParticleSelection1.pdgCodeAbs.value, confMcParticleSelection2.pdgCodeAbs.value);
      mPairHistManagerSe.setCharge(1, 1);
      mCprSe.init(registry, cprHistSpec, confCpr);

      mPairHistManagerMe.setMass(confMcParticleSelection1.pdgCodeAbs.value, confMcParticleSelection2.pdgCodeAbs.value);
      mPairHistManagerMe.setCharge(1, 1);
      mCprMe.init(registry, cprHistSpec, confCpr);
    }

    // setup mixing
    mMixingPolicy = static_cast<pairhistmanager::MixingPolicy>(confMixing.policy.value);
    mMixingDepth = confMixing.depth.value;
    mEventStride = confMixing.eventStride.value;

    // setup rng if necessary
    if (confMixing.seed.value >= 0) {
      uint64_t randomSeed = 0;
      mMixIdenticalParticles = true;
      if (confMixing.seed.value == 0) {
        randomSeed = static_cast<uint64_t>(std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count());
      } else {
        randomSeed = static_cast<uint64_t>(confMixing.seed.value);
      }
      mRng = std::mt19937(randomSeed);
      mDist = std::uniform_int_distribution(static_cast<int>(pairprocesshelpers::kOrder12), static_cast<int>(pairprocesshelpers::kOrder21));
    }
  }

  // only mc
  /// \return true if at least one pair passed all pair selections (usable as pair trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7>
  bool processSameEvent(T1 const& col, T2 const& mcParticles, T3 const& mcMothers, T4 const& mcPartonicMothers, T5& partition1, T6& partition2, T7& cache)
  {
    if (mSameSpecies) {
      auto mcParticleSlice = partition1->sliceByCachedUnsorted(o2::aod::femtomcparticle::fMcColId, col.globalIndex(), cache);

      if (mcParticleSlice.size() < nLimitPartitionIdenticalParticles) {
        return false;
      }
      pairprocesshelpers::PairOrder pairOrder = pairprocesshelpers::kOrder12;
      if (mMixIdenticalParticles) {
        pairOrder = static_cast<pairprocesshelpers::PairOrder>(mDist(mRng));
      }
      return pairprocesshelpers::processSameEvent<mode>(mcParticleSlice, mcParticles, mcMothers, mcPartonicMothers, col, mMcParticleHistManagerSe1, mPairHistManagerSe, mMcParticleCleaner1, mCprSe, mPcSe, pairOrder, mColHistManagerSe);
    }

    auto mcParticleSlice1 = partition1->sliceByCachedUnsorted(o2::aod::femtomcparticle::fMcColId, col.globalIndex(), cache);
    auto mcParticleSlice2 = partition2->sliceByCachedUnsorted(o2::aod::femtomcparticle::fMcColId, col.globalIndex(), cache);
    if (mcParticleSlice1.size() < nLimitPartitionParticles || mcParticleSlice2.size() < nLimitPartitionParticles) {
      return false;
    }
    return pairprocesshelpers::processSameEvent<mode>(mcParticleSlice1, mcParticleSlice2, mcParticles, mcMothers, mcPartonicMothers, col, mMcParticleHistManagerSe1, mMcParticleHistManagerSe2, mPairHistManagerSe, mMcParticleCleaner1, mMcParticleCleaner2, mCprSe, mPcSe, mColHistManagerSe);
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10>
  void processMixedEvent(T1 const& cols, T2 const& mcParticles, T3 const& mcMothers, T4 const& mcPartonicMothers, T5& partition1, T6& partition2, T7& cache, T8& binsVtxMult, T9& binsVtxCent, T10& binsVtxMultCent)
  {
    if (mSameSpecies) {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          pairprocesshelpers::processMixedEvent<mode>(cols, partition1, partition1, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mMcParticleCleaner1, mMcParticleCleaner1, mCprMe, mPcMe, mEventStride, mMcParticleHistManagerMe1, mMcParticleHistManagerMe1, mColHistManagerMe);
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          pairprocesshelpers::processMixedEvent<mode>(cols, partition1, partition1, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mMcParticleCleaner1, mMcParticleCleaner1, mCprMe, mPcMe, mEventStride, mMcParticleHistManagerMe1, mMcParticleHistManagerMe1, mColHistManagerMe);
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          pairprocesshelpers::processMixedEvent<mode>(cols, partition1, partition1, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mMcParticleCleaner1, mMcParticleCleaner1, mCprMe, mPcMe, mEventStride, mMcParticleHistManagerMe1, mMcParticleHistManagerMe1, mColHistManagerMe);
          break;
        default:
          LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
      }
    } else {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          pairprocesshelpers::processMixedEvent<mode>(cols, partition1, partition2, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMult, mMixingDepth, mPairHistManagerMe, mMcParticleCleaner1, mMcParticleCleaner2, mCprMe, mPcMe, mEventStride, mMcParticleHistManagerMe1, mMcParticleHistManagerMe2, mColHistManagerMe);
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          pairprocesshelpers::processMixedEvent<mode>(cols, partition1, partition2, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCent, mMixingDepth, mPairHistManagerMe, mMcParticleCleaner1, mMcParticleCleaner2, mCprMe, mPcMe, mEventStride, mMcParticleHistManagerMe1, mMcParticleHistManagerMe2, mColHistManagerMe);
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          pairprocesshelpers::processMixedEvent<mode>(cols, partition1, partition2, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMultCent, mMixingDepth, mPairHistManagerMe, mMcParticleCleaner1, mMcParticleCleaner2, mCprMe, mPcMe, mEventStride, mMcParticleHistManagerMe1, mMcParticleHistManagerMe2, mColHistManagerMe);
          break;
        default:
          LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
      }
    }
  }

  /// minimum kstar among pairs accepted in the last processSameEvent() call, or -1 if none were
  /// accepted -- used as the dN/deta trigger kinematic (see dndetaBuilder.h)
  [[nodiscard]] float getMinimumAcceptedKstar() const { return mPairHistManagerSe.getMinimumAcceptedKstar(); }

 private:
  colhistmanager::CollisionHistManager<colhistmanager::PrefixSe> mColHistManagerSe;
  colhistmanager::CollisionHistManager<colhistmanager::PrefixMe> mColHistManagerMe;
  mcparticlehistmanager::McParticleHistManager<prefixMcParticle1> mMcParticleHistManagerSe1;
  mcparticlehistmanager::McParticleHistManager<prefixMcParticle2> mMcParticleHistManagerSe2;
  mcparticlehistmanager::McParticleHistManager<prefixMcParticle1Me> mMcParticleHistManagerMe1;
  mcparticlehistmanager::McParticleHistManager<prefixMcParticle2Me> mMcParticleHistManagerMe2;
  pairhistmanager::PairHistManager<prefixSe, modes::Particle::kTrack, modes::Particle::kTrack> mPairHistManagerSe;
  pairhistmanager::PairHistManager<prefixMe, modes::Particle::kTrack, modes::Particle::kTrack> mPairHistManagerMe;
  closepairrejection::ClosePairRejectionMcParticleMcParticle<prefixCprSe> mCprSe;
  closepairrejection::ClosePairRejectionMcParticleMcParticle<prefixCprMe> mCprMe;
  paircleaner::McParticleMcParticlePairCleaner<paircleaner::PrefixPairCleanerMcParticleMcParticleSe> mPcSe;
  paircleaner::McParticleMcParticlePairCleaner<paircleaner::PrefixPairCleanerMcParticleMcParticleMe> mPcMe;
  particlecleaner::ParticleCleaner mMcParticleCleaner1;
  particlecleaner::ParticleCleaner mMcParticleCleaner2;
  pairhistmanager::MixingPolicy mMixingPolicy = pairhistmanager::MixingPolicy::kVtxMult;
  int mMixingDepth = 5;
  int mEventStride = 1;
  bool mSameSpecies = false;
  bool mMixIdenticalParticles = false;
  std::mt19937 mRng;
  std::uniform_int_distribution<> mDist;
};

} // namespace o2::analysis::femto::pairbuilder

#endif // PWGCF_FEMTO_CORE_PAIRBUILDER_H_
