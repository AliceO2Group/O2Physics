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

/// \file tripletBuilder.h
/// \brief histogram manager for triplet tasks
/// \author anton.riedel@tum.de, TU München, anton.riedel@tum.de

#ifndef PWGCF_FEMTO_CORE_TRIPLETBUILDER_H_
#define PWGCF_FEMTO_CORE_TRIPLETBUILDER_H_

#include "PWGCF/Femto/Core/cascadeHistManager.h"
#include "PWGCF/Femto/Core/closeTripletRejection.h"
#include "PWGCF/Femto/Core/collisionHistManager.h"
#include "PWGCF/Femto/Core/mcParticleHistManager.h"
#include "PWGCF/Femto/Core/modes.h"
#include "PWGCF/Femto/Core/pairHistManager.h"
#include "PWGCF/Femto/Core/particleCleaner.h"
#include "PWGCF/Femto/Core/photonHistManager.h"
#include "PWGCF/Femto/Core/sigma0HistManager.h"
#include "PWGCF/Femto/Core/trackHistManager.h"
#include "PWGCF/Femto/Core/tripletCleaner.h"
#include "PWGCF/Femto/Core/tripletHistManager.h"
#include "PWGCF/Femto/Core/tripletProcessHelpers.h"
#include "PWGCF/Femto/Core/v0HistManager.h"
#include "PWGCF/Femto/DataModel/FemtoTables.h"

#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/Logger.h>

#include <chrono>
#include <cstdint>
#include <map>
#include <random>
#include <tuple>
#include <vector>

namespace o2::analysis::femto::tripletbuilder
{
const int64_t nLimitPartitionIdenticalParticles123 = 3;
const int64_t nLimitPartitionIdenticalParticles12 = 2;
const int64_t nLimitPartitionParticles = 1;

template <auto& prefixTrack1,
          auto& prefixTrack2,
          auto& prefixTrack3,
          auto& prefixTrack1Me,
          auto& prefixTrack2Me,
          auto& prefixTrack3Me,
          auto& prefixSe,
          auto& prefixMe,
          auto& prefixCtrSeTrack1Track2,
          auto& prefixCtrSeTrack2Track3,
          auto& prefixCtrSeTrack1Track3,
          auto& prefixCtrMeTrack1Track2,
          auto& prefixCtrMeTrack2Track3,
          auto& prefixCtrMeTrack1Track3>
class TripletTrackTrackTrackBuilder
{
 public:
  TripletTrackTrackTrackBuilder() = default;
  ~TripletTrackTrackTrackBuilder() = default;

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
            T2 const& confTrackSelection1,
            T3 const& confTrackSelection2,
            T4 const& confTrackSelection3,
            T5 const& confCleaner1,
            T6 const& confCleaner2,
            T7 const& confCleaner3,
            T8 const& confCtr,
            T9 const& confMixing,
            T10 const& confTripletBinning,
            T11 const& confTripletCuts,
            std::map<T12, std::vector<o2::framework::AxisSpec>> const& colHistSpec,
            std::map<T13, std::vector<o2::framework::AxisSpec>> const& trackHistSpec1,
            std::map<T14, std::vector<o2::framework::AxisSpec>> const& trackHistSpec2,
            std::map<T15, std::vector<o2::framework::AxisSpec>> const& trackHistSpec3,
            std::map<T16, std::vector<o2::framework::AxisSpec>> const& pairHistSpec,
            std::map<T17, std::vector<o2::framework::AxisSpec>> const& cprHistSpec,
            std::map<T18, std::vector<o2::framework::AxisSpec>> const& tripletCleanerHistSpec)
  {
    // check if correlate the same tracks or not
    mTrack1Track2Track3AreSameSpecies = confMixing.particle123AreSameSpecies.value;
    mTrack1Track2AreSameSpecies = confMixing.particle12AreSameSpecies.value;

    if (mTrack1Track2Track3AreSameSpecies && mTrack1Track2AreSameSpecies) {
      LOG(fatal) << "Option Track 1&2 are identical and Option Track 1&2&3 are identical are activated. Breaking...";
    }

    mColHistManagerSe.template init<modeSe>(registry, colHistSpec, confCollisionBinning);
    mColHistManagerMe.template init<modeMe>(registry, colHistSpec, confCollisionBinning);
    mTripletHistManagerSe.template init<modeSe>(registry, pairHistSpec, confTripletBinning, confTripletCuts, confMixing);
    mTripletHistManagerMe.template init<modeMe>(registry, pairHistSpec, confTripletBinning, confTripletCuts, confMixing);

    mTcSe.template init<modeSe>(registry, tripletCleanerHistSpec, confTripletCuts);
    mTcMe.template init<modeMe>(registry, tripletCleanerHistSpec, confTripletCuts);

    if (mTrack1Track2Track3AreSameSpecies) {
      // Track1 & Track2 & Track3 are the same particle species
      mCleaner1.init(confCleaner1);
      mTrackHistManagerSe1.template init<modeSe>(registry, trackHistSpec1, confTrackSelection1);
      mTrackHistManagerMe1.template init<modeMe>(registry, trackHistSpec1, confTrackSelection1);

      mTripletHistManagerSe.setMass(confTrackSelection1.pdgCodeAbs.value, confTrackSelection1.pdgCodeAbs.value, confTrackSelection1.pdgCodeAbs.value);
      mTripletHistManagerSe.setCharge(confTrackSelection1.chargeAbs.value, confTrackSelection1.chargeAbs.value, confTrackSelection1.chargeAbs.value);
      mCtrSe.init(registry, cprHistSpec, confCtr, confTrackSelection1.chargeAbs.value, confTrackSelection1.chargeAbs.value, confTrackSelection1.chargeAbs.value);

      mTripletHistManagerMe.setMass(confTrackSelection1.pdgCodeAbs.value, confTrackSelection1.pdgCodeAbs.value, confTrackSelection1.pdgCodeAbs.value);
      mTripletHistManagerMe.setCharge(confTrackSelection1.chargeAbs.value, confTrackSelection1.chargeAbs.value, confTrackSelection1.chargeAbs.value);
      mCtrMe.init(registry, cprHistSpec, confCtr, confTrackSelection1.chargeAbs.value, confTrackSelection1.chargeAbs.value, confTrackSelection1.chargeAbs.value);
    } else if (mTrack1Track2AreSameSpecies) {
      // Track1 & Track2 & are the same particle species and track 3 is something else
      mCleaner1.init(confCleaner1);
      mCleaner3.init(confCleaner3);
      mTrackHistManagerSe1.template init<modeSe>(registry, trackHistSpec1, confTrackSelection1);
      mTrackHistManagerSe3.template init<modeSe>(registry, trackHistSpec3, confTrackSelection3);
      mTrackHistManagerMe1.template init<modeMe>(registry, trackHistSpec1, confTrackSelection1);
      mTrackHistManagerMe3.template init<modeMe>(registry, trackHistSpec3, confTrackSelection3);

      mTripletHistManagerSe.setMass(confTrackSelection1.pdgCodeAbs.value, confTrackSelection1.pdgCodeAbs.value, confTrackSelection3.pdgCodeAbs.value);
      mTripletHistManagerSe.setCharge(confTrackSelection1.chargeAbs.value, confTrackSelection1.chargeAbs.value, confTrackSelection3.chargeAbs.value);
      mCtrSe.init(registry, cprHistSpec, confCtr, confTrackSelection1.chargeAbs.value, confTrackSelection1.chargeAbs.value, confTrackSelection3.chargeAbs.value);

      mTripletHistManagerMe.setMass(confTrackSelection1.pdgCodeAbs.value, confTrackSelection1.pdgCodeAbs.value, confTrackSelection3.pdgCodeAbs.value);
      mTripletHistManagerMe.setCharge(confTrackSelection1.chargeAbs.value, confTrackSelection1.chargeAbs.value, confTrackSelection3.chargeAbs.value);
      mCtrMe.init(registry, cprHistSpec, confCtr, confTrackSelection1.chargeAbs.value, confTrackSelection1.chargeAbs.value, confTrackSelection3.chargeAbs.value);
    } else {
      // all three tracks are different
      mCleaner1.init(confCleaner1);
      mCleaner2.init(confCleaner2);
      mCleaner3.init(confCleaner3);
      mTrackHistManagerSe1.template init<modeSe>(registry, trackHistSpec1, confTrackSelection1);
      mTrackHistManagerSe2.template init<modeSe>(registry, trackHistSpec2, confTrackSelection2);
      mTrackHistManagerSe3.template init<modeSe>(registry, trackHistSpec3, confTrackSelection3);
      mTrackHistManagerMe1.template init<modeMe>(registry, trackHistSpec1, confTrackSelection1);
      mTrackHistManagerMe2.template init<modeMe>(registry, trackHistSpec2, confTrackSelection2);
      mTrackHistManagerMe3.template init<modeMe>(registry, trackHistSpec3, confTrackSelection3);

      mTripletHistManagerSe.setMass(confTrackSelection1.pdgCodeAbs.value, confTrackSelection2.pdgCodeAbs.value, confTrackSelection3.pdgCodeAbs.value);
      mTripletHistManagerSe.setCharge(confTrackSelection1.chargeAbs.value, confTrackSelection2.chargeAbs.value, confTrackSelection3.chargeAbs.value);
      mCtrSe.init(registry, cprHistSpec, confCtr, confTrackSelection1.chargeAbs.value, confTrackSelection2.chargeAbs.value, confTrackSelection3.chargeAbs.value);

      mTripletHistManagerMe.setMass(confTrackSelection1.pdgCodeAbs.value, confTrackSelection2.pdgCodeAbs.value, confTrackSelection3.pdgCodeAbs.value);
      mTripletHistManagerMe.setCharge(confTrackSelection1.chargeAbs.value, confTrackSelection2.chargeAbs.value, confTrackSelection3.chargeAbs.value);
      mCtrMe.init(registry, cprHistSpec, confCtr, confTrackSelection1.chargeAbs.value, confTrackSelection2.chargeAbs.value, confTrackSelection3.chargeAbs.value);
    }

    // setup mixing
    mMixingPolicy = static_cast<triplethistmanager::MixingPolicy>(confMixing.policy.value);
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
      if (mTrack1Track2Track3AreSameSpecies) {
        mDist = std::uniform_int_distribution<>(tripletprocesshelpers::kOrder123, tripletprocesshelpers::kOrder321);
      }
      if (mTrack1Track2AreSameSpecies) {
        mDist = std::uniform_int_distribution<>(tripletprocesshelpers::kOrder123, tripletprocesshelpers::kOrder213);
      }
    }
  }

  // data
  /// \return true if at least one triplet passed all triplet selections (usable as triplet trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5>
  bool processSameEvent(T1 const& col, T2& partition1, T3& partition2, T4& partition3, T5& cache)
  {
    tripletprocesshelpers::TripletOrder tripletOrder = tripletprocesshelpers::kOrder123;
    if (mTrack1Track2Track3AreSameSpecies) {
      auto trackSlice1 = partition1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
      if (trackSlice1.size() < nLimitPartitionIdenticalParticles123) {
        return false;
      }
      mCtrSe.setMagField(col.magField());
      if (mMixIdenticalParticles) {
        tripletOrder = static_cast<tripletprocesshelpers::TripletOrder>(mDist(mRng));
      }
      return tripletprocesshelpers::processSameEvent<mode>(trackSlice1, col, mTrackHistManagerSe1, mTripletHistManagerSe, mCtrSe, mTcSe, tripletOrder, mColHistManagerSe);
    }

    if (mTrack1Track2AreSameSpecies) {
      auto trackSlice1 = partition1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
      auto trackSlice3 = partition3->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
      if (trackSlice1.size() < nLimitPartitionIdenticalParticles12 || trackSlice3.size() < nLimitPartitionParticles) {
        return false;
      }
      mCtrSe.setMagField(col.magField());
      if (mMixIdenticalParticles) {
        tripletOrder = static_cast<tripletprocesshelpers::TripletOrder>(mDist(mRng));
      }
      return tripletprocesshelpers::processSameEvent<mode>(trackSlice1, trackSlice3, col, mTrackHistManagerSe1, mTrackHistManagerSe3, mTripletHistManagerSe, mCtrSe, mTcSe, tripletOrder, mColHistManagerSe, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{});
    }

    auto trackSlice1 = partition1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto trackSlice2 = partition2->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto trackSlice3 = partition3->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (trackSlice1.size() < nLimitPartitionParticles || trackSlice2.size() < nLimitPartitionParticles || trackSlice3.size() < nLimitPartitionParticles) {
      return false;
    }
    mCtrSe.setMagField(col.magField());
    return tripletprocesshelpers::processSameEvent<mode>(trackSlice1, trackSlice2, trackSlice3, col, mTrackHistManagerSe1, mTrackHistManagerSe2, mTrackHistManagerSe3, mTripletHistManagerSe, mCtrSe, mTcSe, mColHistManagerSe, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{});
  }

  // mc
  /// \return true if at least one triplet passed all triplet selections (usable as triplet trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9>
  bool processSameEvent(T1 const& col, T2 const& mcCols, T3& partition1, T4& partition2, T5& partition3, T6 const& mcParticles, T7 const& mcMothers, T8 const& mcPartonicMothers, T9& cache)
  {
    tripletprocesshelpers::TripletOrder tripletOrder = tripletprocesshelpers::kOrder123;
    if (mTrack1Track2Track3AreSameSpecies) {
      auto trackSlice1 = partition1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
      if (trackSlice1.size() < nLimitPartitionIdenticalParticles123) {
        return false;
      }
      mCtrSe.setMagField(col.magField());
      if (mMixIdenticalParticles) {
        tripletOrder = static_cast<tripletprocesshelpers::TripletOrder>(mDist(mRng));
      }
      return tripletprocesshelpers::processSameEvent<mode>(trackSlice1, mcParticles, mcMothers, mcPartonicMothers, col, mcCols, mTrackHistManagerSe1, mTripletHistManagerSe, mCleaner1, mCtrSe, mTcSe, tripletOrder, mColHistManagerSe);
    }
    if (mTrack1Track2AreSameSpecies) {
      auto trackSlice1 = partition1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
      auto trackSlice3 = partition3->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
      if (trackSlice1.size() < nLimitPartitionIdenticalParticles12 || trackSlice3.size() < nLimitPartitionParticles) {
        return false;
      }
      mCtrSe.setMagField(col.magField());
      if (mMixIdenticalParticles) {
        tripletOrder = static_cast<tripletprocesshelpers::TripletOrder>(mDist(mRng));
      }
      return tripletprocesshelpers::processSameEvent<mode>(trackSlice1, trackSlice3, mcParticles, mcMothers, mcPartonicMothers, col, mcCols, mTrackHistManagerSe1, mTrackHistManagerSe3, mTripletHistManagerSe, mCleaner1, mCleaner3, mCtrSe, mTcSe, tripletOrder, mColHistManagerSe, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{});
    }

    auto trackSlice1 = partition1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto trackSlice2 = partition2->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto trackSlice3 = partition3->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (trackSlice1.size() < nLimitPartitionParticles || trackSlice2.size() < nLimitPartitionParticles || trackSlice3.size() < nLimitPartitionParticles) {
      return false;
    }
    mCtrSe.setMagField(col.magField());
    return tripletprocesshelpers::processSameEvent<mode>(trackSlice1, trackSlice2, trackSlice3, mcParticles, mcMothers, mcPartonicMothers, col, mcCols, mTrackHistManagerSe1, mTrackHistManagerSe2, mTrackHistManagerSe3, mTripletHistManagerSe, mCleaner1, mCleaner2, mCleaner3, mCtrSe, mTcSe, mColHistManagerSe, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{});
  }

  // data
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8>
  void processMixedEvent(T1 const& cols, T2& partition1, T3& partition2, T4& partition3, T5& cache, T6& binsVtxMult, T7& binsVtxCent, T8& binsVtxMultCent)
  {
    if (mTrack1Track2Track3AreSameSpecies) {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          tripletprocesshelpers::processMixedEvent<mode>(cols, partition1, partition1, partition1, cache, binsVtxMult, mMixingDepth, mTripletHistManagerMe, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mTrackHistManagerMe1, mColHistManagerMe, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{});
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, partition1, partition1, partition1, cache, binsVtxCent, mMixingDepth, mTripletHistManagerMe, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mTrackHistManagerMe1, mColHistManagerMe, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{});
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, partition1, partition1, partition1, cache, binsVtxMultCent, mMixingDepth, mTripletHistManagerMe, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mTrackHistManagerMe1, mColHistManagerMe, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{});
          break;
        default:
          LOG(fatal) << "Invalid binning policy specifed. Breaking...";
      }
    } else if (mTrack1Track2AreSameSpecies) {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          tripletprocesshelpers::processMixedEvent<mode>(cols, partition1, partition1, partition3, cache, binsVtxMult, mMixingDepth, mTripletHistManagerMe, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mTrackHistManagerMe3, mColHistManagerMe, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{});
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, partition1, partition1, partition3, cache, binsVtxCent, mMixingDepth, mTripletHistManagerMe, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mTrackHistManagerMe3, mColHistManagerMe, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{});
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, partition1, partition1, partition3, cache, binsVtxMultCent, mMixingDepth, mTripletHistManagerMe, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mTrackHistManagerMe3, mColHistManagerMe, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{});
          break;
        default:
          LOG(fatal) << "Invalid binning policy specifed. Breaking...";
      }
    } else {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          tripletprocesshelpers::processMixedEvent<mode>(cols, partition1, partition2, partition3, cache, binsVtxMult, mMixingDepth, mTripletHistManagerMe, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe2, mTrackHistManagerMe3, mColHistManagerMe, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{});
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, partition1, partition2, partition3, cache, binsVtxCent, mMixingDepth, mTripletHistManagerMe, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe2, mTrackHistManagerMe3, mColHistManagerMe, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{});
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, partition1, partition2, partition3, cache, binsVtxMultCent, mMixingDepth, mTripletHistManagerMe, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe2, mTrackHistManagerMe3, mColHistManagerMe, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{});
          break;
        default:
          LOG(fatal) << "Invalid binning policy specifed. Breaking...";
      }
    }
  }

  // mc — NOTE: now takes mcMothers, mcPartonicMothers (required by the fixed tripletprocesshelpers mc overload)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11, typename T12>
  void processMixedEvent(T1 const& cols, T2 const& mcCols, T3& partition1, T4& partition2, T5& partition3, T6 const& mcParticles, T7 const& mcMothers, T8 const& mcPartonicMothers, T9& cache, T10& binsVtxMult, T11& binsVtxCent, T12& binsVtxMultCent)
  {
    if (mTrack1Track2Track3AreSameSpecies) {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          tripletprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition1, partition1, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMult, mMixingDepth, mTripletHistManagerMe, mCleaner1, mCleaner1, mCleaner1, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mTrackHistManagerMe1, mColHistManagerMe, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{});
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition1, partition1, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCent, mMixingDepth, mTripletHistManagerMe, mCleaner1, mCleaner1, mCleaner1, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mTrackHistManagerMe1, mColHistManagerMe, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{});
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition1, partition1, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMultCent, mMixingDepth, mTripletHistManagerMe, mCleaner1, mCleaner1, mCleaner1, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mTrackHistManagerMe1, mColHistManagerMe, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{});
          break;
        default:
          LOG(fatal) << "Invalid binning policy specifed. Breaking...";
      }
    } else if (mTrack1Track2AreSameSpecies) {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          tripletprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition1, partition3, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMult, mMixingDepth, mTripletHistManagerMe, mCleaner1, mCleaner1, mCleaner3, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mTrackHistManagerMe3, mColHistManagerMe, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{});
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition1, partition3, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCent, mMixingDepth, mTripletHistManagerMe, mCleaner1, mCleaner1, mCleaner3, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mTrackHistManagerMe3, mColHistManagerMe, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{});
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition1, partition3, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMultCent, mMixingDepth, mTripletHistManagerMe, mCleaner1, mCleaner1, mCleaner3, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mTrackHistManagerMe3, mColHistManagerMe, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{});
          break;
        default:
          LOG(fatal) << "Invalid binning policy specifed. Breaking...";
      }
    } else {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          tripletprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition2, partition3, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMult, mMixingDepth, mTripletHistManagerMe, mCleaner1, mCleaner2, mCleaner3, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe2, mTrackHistManagerMe3, mColHistManagerMe, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{});
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition2, partition3, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCent, mMixingDepth, mTripletHistManagerMe, mCleaner1, mCleaner2, mCleaner3, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe2, mTrackHistManagerMe3, mColHistManagerMe, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{});
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition2, partition3, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMultCent, mMixingDepth, mTripletHistManagerMe, mCleaner1, mCleaner2, mCleaner3, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe2, mTrackHistManagerMe3, mColHistManagerMe, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{}, std::tuple<>{});
          break;
        default:
          LOG(fatal) << "Invalid binning policy specifed. Breaking...";
      }
    }
  }

  /// minimum Q3 among triplets accepted in the last processSameEvent() call, or -1 if none were
  /// accepted -- used as the dN/deta trigger kinematic (see dndetaBuilder.h)
  [[nodiscard]] float getMinimumAcceptedQ3() const { return mTripletHistManagerSe.getMinimumAcceptedQ3(); }

 private:
  colhistmanager::CollisionHistManager<colhistmanager::PrefixSe> mColHistManagerSe;
  colhistmanager::CollisionHistManager<colhistmanager::PrefixMe> mColHistManagerMe;
  trackhistmanager::TrackHistManager<prefixTrack1> mTrackHistManagerSe1;
  trackhistmanager::TrackHistManager<prefixTrack2> mTrackHistManagerSe2;
  trackhistmanager::TrackHistManager<prefixTrack3> mTrackHistManagerSe3;
  trackhistmanager::TrackHistManager<prefixTrack1Me> mTrackHistManagerMe1;
  trackhistmanager::TrackHistManager<prefixTrack2Me> mTrackHistManagerMe2;
  trackhistmanager::TrackHistManager<prefixTrack3Me> mTrackHistManagerMe3;
  particlecleaner::ParticleCleaner mCleaner1;
  particlecleaner::ParticleCleaner mCleaner2;
  particlecleaner::ParticleCleaner mCleaner3;
  triplethistmanager::TripletHistManager<prefixSe, modes::Particle::kTrack, modes::Particle::kTrack, modes::Particle::kTrack> mTripletHistManagerSe;
  triplethistmanager::TripletHistManager<prefixMe, modes::Particle::kTrack, modes::Particle::kTrack, modes::Particle::kTrack> mTripletHistManagerMe;

  closetripletrejection::CloseTripletRejectionTrackTrackTrack<prefixCtrSeTrack1Track2, prefixCtrSeTrack2Track3, prefixCtrSeTrack1Track3> mCtrSe;
  closetripletrejection::CloseTripletRejectionTrackTrackTrack<prefixCtrMeTrack1Track2, prefixCtrMeTrack2Track3, prefixCtrMeTrack1Track3> mCtrMe;
  tripletcleaner::TrackTrackTrackTripletCleaner<tripletcleaner::PrefixTripletCleanerTrackTrackTrackSe> mTcSe;
  tripletcleaner::TrackTrackTrackTripletCleaner<tripletcleaner::PrefixTripletCleanerTrackTrackTrackMe> mTcMe;
  triplethistmanager::MixingPolicy mMixingPolicy = triplethistmanager::MixingPolicy::kVtxMult;
  bool mTrack1Track2Track3AreSameSpecies = false;
  bool mTrack1Track2AreSameSpecies = false;
  int mMixingDepth = 5;
  int mEventStride = 1;
  bool mMixIdenticalParticles = false;
  std::mt19937 mRng;
  std::uniform_int_distribution<> mDist;
};

template <modes::V0 v0Type,
          auto& prefixTrack1,
          auto& prefixTrack2,
          auto& prefixV0,
          auto& prefixPosDau,
          auto& prefixNegDau,
          auto& prefixTrack1Me,
          auto& prefixTrack2Me,
          auto& prefixV0Me,
          auto& prefixPosDauMe,
          auto& prefixNegDauMe,
          auto& prefixSe,
          auto& prefixMe,
          auto& prefixCtrSeTrack1Track2,
          auto& prefixCtrSeTrack1V0,
          auto& prefixCtrSeTrack2V0,
          auto& prefixCtrMeTrack1Track2,
          auto& prefixCtrMeTrack1V0,
          auto& prefixCtrMeTrack2V0>
class TripletTrackTrackV0Builder
{
 public:
  TripletTrackTrackV0Builder() = default;
  ~TripletTrackTrackV0Builder() = default;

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
            T2 const& confTrackSelection1,
            T3 const& confTrackSelection2,
            T4 const& confV0Selection,
            T5 const& confCleaner1,
            T6 const& confCleaner2,
            T7 const& confV0Cleaner,
            T8 const& confCtr,
            T9 const& confMixing,
            T10 const& confTripletBinning,
            T11 const& confTripletCuts,
            std::map<T12, std::vector<o2::framework::AxisSpec>> const& colHistSpec,
            std::map<T13, std::vector<o2::framework::AxisSpec>> const& trackHistSpec1,
            std::map<T14, std::vector<o2::framework::AxisSpec>> const& trackHistSpec2,
            std::map<T15, std::vector<o2::framework::AxisSpec>> const& v0histSpec,
            std::map<T16, std::vector<o2::framework::AxisSpec>> const& posDauhistSpec,
            std::map<T17, std::vector<o2::framework::AxisSpec>> const& negDauhistSpec,
            std::map<T18, std::vector<o2::framework::AxisSpec>> const& tripletHistSpec,
            std::map<T19, std::vector<o2::framework::AxisSpec>> const& ctrHistSpec,
            std::map<T20, std::vector<o2::framework::AxisSpec>> const& tripletCleanerHistSpec)
  {
    // check if correlate the same tracks or not
    mTrack1Track2AreSameSpecies = confMixing.particle12AreSameSpecies.value;

    mColHistManagerSe.template init<modeSe>(registry, colHistSpec, confCollisionBinning);
    mColHistManagerMe.template init<modeMe>(registry, colHistSpec, confCollisionBinning);
    mTripletHistManagerSe.template init<modeSe>(registry, tripletHistSpec, confTripletBinning, confTripletCuts, confMixing);
    mTripletHistManagerMe.template init<modeMe>(registry, tripletHistSpec, confTripletBinning, confTripletCuts, confMixing);

    mTcSe.template init<modeSe>(registry, tripletCleanerHistSpec, confTripletCuts);
    mTcMe.template init<modeMe>(registry, tripletCleanerHistSpec, confTripletCuts);

    mV0Cleaner.init(confV0Cleaner);

    if (mTrack1Track2AreSameSpecies) {
      // Track1 & Track2 & are the same particle species and track 3 is something else
      mCleaner1.init(confCleaner1);
      mTrackHistManagerSe1.template init<modeSe>(registry, trackHistSpec1, confTrackSelection1);
      mV0HistManagerSe.template init<modeSe>(registry, v0histSpec, confV0Selection, posDauhistSpec, negDauhistSpec);
      mTrackHistManagerMe1.template init<modeMe>(registry, trackHistSpec1, confTrackSelection1);
      mV0HistManagerMe.template init<modeMe>(registry, v0histSpec, confV0Selection, posDauhistSpec, negDauhistSpec);

      mTripletHistManagerSe.setMass(confTrackSelection1.pdgCodeAbs.value, confTrackSelection1.pdgCodeAbs.value, confV0Selection.pdgCodeAbs.value);
      mTripletHistManagerSe.setCharge(confTrackSelection1.chargeAbs.value, confTrackSelection1.chargeAbs.value, 1);
      mCtrSe.init(registry, ctrHistSpec, confCtr, confTrackSelection1.chargeAbs.value, confTrackSelection1.chargeAbs.value);

      mTripletHistManagerMe.setMass(confTrackSelection1.pdgCodeAbs.value, confTrackSelection1.pdgCodeAbs.value, confV0Selection.pdgCodeAbs.value);
      mTripletHistManagerMe.setCharge(confTrackSelection1.chargeAbs.value, confTrackSelection1.chargeAbs.value, 1);
      mCtrMe.init(registry, ctrHistSpec, confCtr, confTrackSelection1.chargeAbs.value, confTrackSelection1.chargeAbs.value);
    } else {
      // all three tracks are different
      mCleaner1.init(confCleaner1);
      mCleaner2.init(confCleaner2);
      mTrackHistManagerSe1.template init<modeSe>(registry, trackHistSpec1, confTrackSelection1);
      mTrackHistManagerSe2.template init<modeSe>(registry, trackHistSpec2, confTrackSelection2);
      mV0HistManagerSe.template init<modeSe>(registry, v0histSpec, confV0Selection, posDauhistSpec, negDauhistSpec);
      mTrackHistManagerMe1.template init<modeMe>(registry, trackHistSpec1, confTrackSelection1);
      mTrackHistManagerMe2.template init<modeMe>(registry, trackHistSpec2, confTrackSelection2);
      mV0HistManagerMe.template init<modeMe>(registry, v0histSpec, confV0Selection, posDauhistSpec, negDauhistSpec);

      mTripletHistManagerSe.setMass(confTrackSelection1.pdgCodeAbs.value, confTrackSelection2.pdgCodeAbs.value, confV0Selection.pdgCodeAbs.value);
      mTripletHistManagerSe.setCharge(confTrackSelection1.chargeAbs.value, confTrackSelection2.chargeAbs.value, 1);
      mCtrSe.init(registry, ctrHistSpec, confCtr, confTrackSelection1.chargeAbs.value, confTrackSelection2.chargeAbs.value);

      mTripletHistManagerMe.setMass(confTrackSelection1.pdgCodeAbs.value, confTrackSelection2.pdgCodeAbs.value, confV0Selection.pdgCodeAbs.value);
      mTripletHistManagerMe.setCharge(confTrackSelection1.chargeAbs.value, confTrackSelection2.chargeAbs.value, 1);
      mCtrMe.init(registry, ctrHistSpec, confCtr, confTrackSelection1.chargeAbs.value, confTrackSelection2.chargeAbs.value);
    }

    // setup mixing
    mMixingPolicy = static_cast<triplethistmanager::MixingPolicy>(confMixing.policy.value);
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
      mDist = std::uniform_int_distribution<>(tripletprocesshelpers::kOrder123, tripletprocesshelpers::kOrder213);
    }
  }

  // data
  /// \return true if at least one triplet passed all triplet selections (usable as triplet trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7>
  bool processSameEvent(T1 const& col, T2& trackTable, T3 const& daughterTable, T4& partition1, T5& partition2, T6& partition3, T7& cache)
  {
    tripletprocesshelpers::TripletOrder tripletOrder = tripletprocesshelpers::kOrder123;
    if (mTrack1Track2AreSameSpecies) {
      auto trackSlice1 = partition1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
      auto v0Slice = partition3->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
      if (trackSlice1.size() < nLimitPartitionIdenticalParticles12 || v0Slice.size() < nLimitPartitionParticles) {
        return false;
      }
      mCtrSe.setMagField(col.magField());
      if (mMixIdenticalParticles) {
        tripletOrder = static_cast<tripletprocesshelpers::TripletOrder>(mDist(mRng));
      }
      return tripletprocesshelpers::processSameEvent<mode>(trackSlice1, v0Slice, col, mTrackHistManagerSe1, mV0HistManagerSe, mTripletHistManagerSe, mCtrSe, mTcSe, tripletOrder, mColHistManagerSe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
    }

    auto trackSlice1 = partition1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto trackSlice2 = partition2->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto v0Slice = partition3->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (trackSlice1.size() < nLimitPartitionParticles || trackSlice2.size() < nLimitPartitionParticles || v0Slice.size() < nLimitPartitionParticles) {
      return false;
    }
    mCtrSe.setMagField(col.magField());
    return tripletprocesshelpers::processSameEvent<mode>(trackSlice1, trackSlice2, v0Slice, col, mTrackHistManagerSe1, mTrackHistManagerSe2, mV0HistManagerSe, mTripletHistManagerSe, mCtrSe, mTcSe, mColHistManagerSe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
  }

  // mc
  /// \return true if at least one triplet passed all triplet selections (usable as triplet trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11>
  bool processSameEvent(T1 const& col, T2 const& mcCols, T3& trackTable, T4 const& daughterTable, T5& partition1, T6& partition2, T7& partition3, T8 const& mcParticles, T9 const& mcMothers, T10 const& mcPartonicMothers, T11& cache)
  {
    tripletprocesshelpers::TripletOrder tripletOrder = tripletprocesshelpers::kOrder123;
    if (mTrack1Track2AreSameSpecies) {
      auto trackSlice1 = partition1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
      auto v0Slice = partition3->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
      if (trackSlice1.size() < nLimitPartitionIdenticalParticles12 || v0Slice.size() < nLimitPartitionParticles) {
        return false;
      }
      mCtrSe.setMagField(col.magField());
      if (mMixIdenticalParticles) {
        tripletOrder = static_cast<tripletprocesshelpers::TripletOrder>(mDist(mRng));
      }
      return tripletprocesshelpers::processSameEvent<mode>(trackSlice1, v0Slice, mcParticles, mcMothers, mcPartonicMothers, col, mcCols, mTrackHistManagerSe1, mV0HistManagerSe, mTripletHistManagerSe, mCleaner1, mV0Cleaner, mCtrSe, mTcSe, tripletOrder, mColHistManagerSe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
    }

    auto trackSlice1 = partition1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto trackSlice2 = partition2->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto v0Slice = partition3->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (trackSlice1.size() < nLimitPartitionParticles || trackSlice2.size() < nLimitPartitionParticles || v0Slice.size() < nLimitPartitionParticles) {
      return false;
    }
    mCtrSe.setMagField(col.magField());
    return tripletprocesshelpers::processSameEvent<mode>(trackSlice1, trackSlice2, v0Slice, mcParticles, mcMothers, mcPartonicMothers, col, mcCols, mTrackHistManagerSe1, mTrackHistManagerSe2, mV0HistManagerSe, mTripletHistManagerSe, mCleaner1, mCleaner2, mV0Cleaner, mCtrSe, mTcSe, mColHistManagerSe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
  }

  // data
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10>
  void processMixedEvent(T1 const& cols, T2& trackTable, T3 const& daughterTable, T4& partition1, T5& partition2, T6& partition3, T7& cache, T8& binsVtxMult, T9& binsVtxCent, T10& binsVtxMultCent)
  {
    if (mTrack1Track2AreSameSpecies) {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          tripletprocesshelpers::processMixedEvent<mode>(cols, partition1, partition1, partition3, cache, binsVtxMult, mMixingDepth, mTripletHistManagerMe, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mV0HistManagerMe, mColHistManagerMe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, partition1, partition1, partition3, cache, binsVtxCent, mMixingDepth, mTripletHistManagerMe, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mV0HistManagerMe, mColHistManagerMe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, partition1, partition1, partition3, cache, binsVtxMultCent, mMixingDepth, mTripletHistManagerMe, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mV0HistManagerMe, mColHistManagerMe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
          break;
        default:
          LOG(fatal) << "Invalid binning policy specifed. Breaking...";
      }
    } else {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          tripletprocesshelpers::processMixedEvent<mode>(cols, partition1, partition2, partition3, cache, binsVtxMult, mMixingDepth, mTripletHistManagerMe, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe2, mV0HistManagerMe, mColHistManagerMe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, partition1, partition2, partition3, cache, binsVtxCent, mMixingDepth, mTripletHistManagerMe, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe2, mV0HistManagerMe, mColHistManagerMe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, partition1, partition2, partition3, cache, binsVtxMultCent, mMixingDepth, mTripletHistManagerMe, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe2, mV0HistManagerMe, mColHistManagerMe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
          break;
        default:
          LOG(fatal) << "Invalid binning policy specifed. Breaking...";
      }
    }
  }

  // mc — NOTE: now takes mcMothers, mcPartonicMothers (required by the fixed tripletprocesshelpers mc overload)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11, typename T12, typename T13, typename T14>
  void processMixedEvent(T1 const& cols, T2 const& mcCols, T3& trackTable, T4 const& daughterTable, T5& partition1, T6& partition2, T7& partition3, T8 const& mcParticles, T9 const& mcMothers, T10 const& mcPartonicMothers, T11& cache, T12& binsVtxMult, T13& binsVtxCent, T14& binsVtxMultCent)
  {
    if (mTrack1Track2AreSameSpecies) {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          tripletprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition1, partition3, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMult, mMixingDepth, mTripletHistManagerMe, mCleaner1, mCleaner1, mV0Cleaner, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mV0HistManagerMe, mColHistManagerMe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition1, partition3, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCent, mMixingDepth, mTripletHistManagerMe, mCleaner1, mCleaner1, mV0Cleaner, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mV0HistManagerMe, mColHistManagerMe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition1, partition3, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMultCent, mMixingDepth, mTripletHistManagerMe, mCleaner1, mCleaner1, mV0Cleaner, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mV0HistManagerMe, mColHistManagerMe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
          break;
        default:
          LOG(fatal) << "Invalid binning policy specifed. Breaking...";
      }
    } else {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          tripletprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition2, partition3, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMult, mMixingDepth, mTripletHistManagerMe, mCleaner1, mCleaner2, mV0Cleaner, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe2, mV0HistManagerMe, mColHistManagerMe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition2, partition3, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCent, mMixingDepth, mTripletHistManagerMe, mCleaner1, mCleaner2, mV0Cleaner, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe2, mV0HistManagerMe, mColHistManagerMe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition2, partition3, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMultCent, mMixingDepth, mTripletHistManagerMe, mCleaner1, mCleaner2, mV0Cleaner, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe2, mV0HistManagerMe, mColHistManagerMe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
          break;
        default:
          LOG(fatal) << "Invalid binning policy specifed. Breaking...";
      }
    }
  }

  /// minimum Q3 among triplets accepted in the last processSameEvent() call, or -1 if none were
  /// accepted -- used as the dN/deta trigger kinematic (see dndetaBuilder.h)
  [[nodiscard]] float getMinimumAcceptedQ3() const { return mTripletHistManagerSe.getMinimumAcceptedQ3(); }

 private:
  colhistmanager::CollisionHistManager<colhistmanager::PrefixSe> mColHistManagerSe;
  colhistmanager::CollisionHistManager<colhistmanager::PrefixMe> mColHistManagerMe;
  trackhistmanager::TrackHistManager<prefixTrack1> mTrackHistManagerSe1;
  trackhistmanager::TrackHistManager<prefixTrack2> mTrackHistManagerSe2;
  v0histmanager::V0HistManager<prefixV0, prefixPosDau, prefixNegDau, v0Type> mV0HistManagerSe;
  trackhistmanager::TrackHistManager<prefixTrack1Me> mTrackHistManagerMe1;
  trackhistmanager::TrackHistManager<prefixTrack2Me> mTrackHistManagerMe2;
  v0histmanager::V0HistManager<prefixV0Me, prefixPosDauMe, prefixNegDauMe, v0Type> mV0HistManagerMe;
  particlecleaner::ParticleCleaner mCleaner1;
  particlecleaner::ParticleCleaner mCleaner2;
  particlecleaner::ParticleCleaner mV0Cleaner;
  triplethistmanager::TripletHistManager<prefixSe, modes::Particle::kTrack, modes::Particle::kTrack, modes::Particle::kV0> mTripletHistManagerSe;
  triplethistmanager::TripletHistManager<prefixMe, modes::Particle::kTrack, modes::Particle::kTrack, modes::Particle::kV0> mTripletHistManagerMe;

  closetripletrejection::CloseTripletRejectionTrackTrackV0<prefixCtrSeTrack1Track2, prefixCtrSeTrack1V0, prefixCtrSeTrack2V0> mCtrSe;
  closetripletrejection::CloseTripletRejectionTrackTrackV0<prefixCtrMeTrack1Track2, prefixCtrMeTrack1V0, prefixCtrMeTrack2V0> mCtrMe;
  tripletcleaner::TrackTrackV0TripletCleaner<tripletcleaner::PrefixTripletCleanerTrackTrackV0Se> mTcSe;
  tripletcleaner::TrackTrackV0TripletCleaner<tripletcleaner::PrefixTripletCleanerTrackTrackV0Me> mTcMe;
  triplethistmanager::MixingPolicy mMixingPolicy = triplethistmanager::MixingPolicy::kVtxMult;
  bool mTrack1Track2AreSameSpecies = false;
  int mMixingDepth = 5;
  int mEventStride = 1;
  bool mMixIdenticalParticles = false;
  std::mt19937 mRng;
  std::uniform_int_distribution<> mDist;
};

template <modes::Cascade cascadeType,
          auto& prefixTrack1,
          auto& prefixTrack2,
          auto& prefixCascade,
          auto& prefixBachelor,
          auto& prefixPosDau,
          auto& prefixNegDau,
          auto& prefixTrack1Me,
          auto& prefixTrack2Me,
          auto& prefixCascadeMe,
          auto& prefixBachelorMe,
          auto& prefixPosDauMe,
          auto& prefixNegDauMe,
          auto& prefixSe,
          auto& prefixMe,
          auto& prefixCtrTrack1Track2Se,
          auto& prefixCprBachelorTrack1Se,
          auto& prefixCprBachelorTrack2Se,
          auto& prefixCprV0DaughterTrack1Se,
          auto& prefixCprV0DaughterTrack2Se,
          auto& prefixCtrTrack1Track2Me,
          auto& prefixCprBachelorTrack1Me,
          auto& prefixCprBachelorTrack2Me,
          auto& prefixCprV0DaughterTrack1Me,
          auto& prefixCprV0DaughterTrack2Me>
class TripletTrackTrackCascadeBuilder
{
 public:
  TripletTrackTrackCascadeBuilder() = default;
  ~TripletTrackTrackCascadeBuilder() = default;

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
            typename T21,
            typename T22,
            typename T23,
            typename T24,
            typename T25>

  void init(o2::framework::HistogramRegistry* registry,
            T1 const& confCollisionBinning,
            T2 const& confTrackSelection1,
            T3 const& confTrackSelection2,
            T4 const& confTrackCleaner1,
            T5 const& confTrackCleaner2,
            T6 const& confCtr,
            T7 const& confCascadeSelection,
            T8 const& confCascadeCleaner,
            T9 const& confCprBachelor,
            T10 const& confCprV0Daughter,
            T11 const& confMixing,
            T12 const& confTripletBinning,
            T13 const& confTripletCuts,
            std::map<T14, std::vector<o2::framework::AxisSpec>> const& colHistSpec,
            std::map<T15, std::vector<o2::framework::AxisSpec>> const& trackHistSpec1,
            std::map<T16, std::vector<o2::framework::AxisSpec>> const& trackHistSpec2,
            std::map<T17, std::vector<o2::framework::AxisSpec>> const& cascadeHistSpec,
            std::map<T18, std::vector<o2::framework::AxisSpec>> const& bachelorHistSpec,
            std::map<T19, std::vector<o2::framework::AxisSpec>> const& posDauHistSpec,
            std::map<T20, std::vector<o2::framework::AxisSpec>> const& negDauHistSpec,
            std::map<T21, std::vector<o2::framework::AxisSpec>> const& tripletHistSpec,
            std::map<T22, std::vector<o2::framework::AxisSpec>> const& cprHistSpecBachelor,
            std::map<T23, std::vector<o2::framework::AxisSpec>> const& cprHistSpecV0Daughter,
            std::map<T24, std::vector<o2::framework::AxisSpec>> const& ctrHistSpec,
            std::map<T25, std::vector<o2::framework::AxisSpec>> const& tripletCleanerHistSpec)
  {
    // check if correlate the same tracks or not
    mTrack1Track2AreSameSpecies = confMixing.particle12AreSameSpecies.value;
    mColHistManagerSe.template init<modeSe>(registry, colHistSpec, confCollisionBinning);
    mColHistManagerMe.template init<modeMe>(registry, colHistSpec, confCollisionBinning);
    mTripletHistManagerSe.template init<modeSe>(registry, tripletHistSpec, confTripletBinning, confTripletCuts, confMixing);
    mTripletHistManagerMe.template init<modeMe>(registry, tripletHistSpec, confTripletBinning, confTripletCuts, confMixing);

    mTcSe.template init<modeSe>(registry, tripletCleanerHistSpec, confTripletCuts);
    mTcMe.template init<modeMe>(registry, tripletCleanerHistSpec, confTripletCuts);

    mCascadeCleaner.init(confCascadeCleaner);
    if (mTrack1Track2AreSameSpecies) {
      // Track1 & Track2 & are the same particle species and track 3 is something else
      mTrackCleaner1.init(confTrackCleaner1);
      mTrackHistManagerSe1.template init<modeSe>(registry, trackHistSpec1, confTrackSelection1);
      mCascadeHistManagerSe.template init<modeSe>(registry, cascadeHistSpec, confCascadeSelection, bachelorHistSpec, posDauHistSpec, negDauHistSpec);
      mTrackHistManagerMe1.template init<modeMe>(registry, trackHistSpec1, confTrackSelection1);
      mCascadeHistManagerMe.template init<modeMe>(registry, cascadeHistSpec, confCascadeSelection, bachelorHistSpec, posDauHistSpec, negDauHistSpec);
      mTripletHistManagerSe.setMass(confTrackSelection1.pdgCodeAbs.value, confTrackSelection1.pdgCodeAbs.value, confCascadeSelection.pdgCodeAbs.value);
      mTripletHistManagerSe.setCharge(confTrackSelection1.chargeAbs.value, confTrackSelection1.chargeAbs.value, 1);
      mCtrSe.init(registry, ctrHistSpec, cprHistSpecBachelor, cprHistSpecV0Daughter, confCtr, confCprBachelor, confCprV0Daughter, confTrackSelection1.chargeAbs.value, confTrackSelection1.chargeAbs.value);
      mTripletHistManagerMe.setMass(confTrackSelection1.pdgCodeAbs.value, confTrackSelection1.pdgCodeAbs.value, confCascadeSelection.pdgCodeAbs.value);
      mTripletHistManagerMe.setCharge(confTrackSelection1.chargeAbs.value, confTrackSelection1.chargeAbs.value, 1);
      mCtrMe.init(registry, ctrHistSpec, cprHistSpecBachelor, cprHistSpecV0Daughter, confCtr, confCprBachelor, confCprV0Daughter, confTrackSelection1.chargeAbs.value, confTrackSelection1.chargeAbs.value);
    } else {
      // all three tracks are different
      mTrackCleaner1.init(confTrackCleaner1);
      mTrackCleaner2.init(confTrackCleaner2);
      mTrackHistManagerSe1.template init<modeSe>(registry, trackHistSpec1, confTrackSelection1);
      mTrackHistManagerSe2.template init<modeSe>(registry, trackHistSpec2, confTrackSelection2);
      mCascadeHistManagerSe.template init<modeSe>(registry, cascadeHistSpec, confCascadeSelection, bachelorHistSpec, posDauHistSpec, negDauHistSpec);
      mTrackHistManagerMe1.template init<modeMe>(registry, trackHistSpec1, confTrackSelection1);
      mTrackHistManagerMe2.template init<modeMe>(registry, trackHistSpec2, confTrackSelection2);
      mCascadeHistManagerMe.template init<modeMe>(registry, cascadeHistSpec, confCascadeSelection, bachelorHistSpec, posDauHistSpec, negDauHistSpec);

      mTripletHistManagerSe.setMass(confTrackSelection1.pdgCodeAbs.value, confTrackSelection2.pdgCodeAbs.value, confCascadeSelection.pdgCodeAbs.value);
      mTripletHistManagerSe.setCharge(confTrackSelection1.chargeAbs.value, confTrackSelection2.chargeAbs.value, 1);
      mCtrSe.init(registry, ctrHistSpec, cprHistSpecBachelor, cprHistSpecV0Daughter, confCtr, confCprBachelor, confCprV0Daughter, confTrackSelection1.chargeAbs.value, confTrackSelection2.chargeAbs.value);

      mTripletHistManagerMe.setMass(confTrackSelection1.pdgCodeAbs.value, confTrackSelection2.pdgCodeAbs.value, confCascadeSelection.pdgCodeAbs.value);
      mTripletHistManagerMe.setCharge(confTrackSelection1.chargeAbs.value, confTrackSelection2.chargeAbs.value, 1);
      mCtrMe.init(registry, ctrHistSpec, cprHistSpecBachelor, cprHistSpecV0Daughter, confCtr, confCprBachelor, confCprV0Daughter, confTrackSelection1.chargeAbs.value, confTrackSelection2.chargeAbs.value);
    }

    // setup mixing
    mMixingPolicy = static_cast<triplethistmanager::MixingPolicy>(confMixing.policy.value);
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
      mDist = std::uniform_int_distribution<>(tripletprocesshelpers::kOrder123, tripletprocesshelpers::kOrder213);
    }
  }

  // data
  /// \return true if at least one triplet passed all triplet selections (usable as triplet trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7>
  bool processSameEvent(T1 const& col, T2& trackTable, T3 const& daughterTable, T4& partition1, T5& partition2, T6& partition3, T7& cache)
  {
    tripletprocesshelpers::TripletOrder tripletOrder = tripletprocesshelpers::kOrder123;
    if (mTrack1Track2AreSameSpecies) {
      auto trackSlice1 = partition1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
      auto cascadeSlice = partition3->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
      if (trackSlice1.size() < nLimitPartitionIdenticalParticles12 || cascadeSlice.size() < nLimitPartitionParticles) {
        return false;
      }
      mCtrSe.setMagField(col.magField());
      if (mMixIdenticalParticles) {
        tripletOrder = static_cast<tripletprocesshelpers::TripletOrder>(mDist(mRng));
      }
      return tripletprocesshelpers::processSameEvent<mode>(trackSlice1, cascadeSlice, col, mTrackHistManagerSe1, mCascadeHistManagerSe, mTripletHistManagerSe, mCtrSe, mTcSe, tripletOrder, mColHistManagerSe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
    }

    auto trackSlice1 = partition1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto trackSlice2 = partition2->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto cascadeSlice = partition3->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (trackSlice1.size() < nLimitPartitionParticles || trackSlice2.size() < nLimitPartitionParticles || cascadeSlice.size() < nLimitPartitionParticles) {
      return false;
    }
    mCtrSe.setMagField(col.magField());
    return tripletprocesshelpers::processSameEvent<mode>(trackSlice1, trackSlice2, cascadeSlice, col, mTrackHistManagerSe1, mTrackHistManagerSe2, mCascadeHistManagerSe, mTripletHistManagerSe, mCtrSe, mTcSe, mColHistManagerSe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
  }

  // mc
  /// \return true if at least one triplet passed all triplet selections (usable as triplet trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11>
  bool processSameEvent(T1 const& col, T2 const& mcCols, T3& trackTable, T4 const& daughterTable, T5& partition1, T6& partition2, T7& partition3, T8 const& mcParticles, T9 const& mcMothers, T10 const& mcPartonicMothers, T11& cache)
  {
    tripletprocesshelpers::TripletOrder tripletOrder = tripletprocesshelpers::kOrder123;
    if (mTrack1Track2AreSameSpecies) {
      auto trackSlice1 = partition1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
      auto cascadeSlice = partition3->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
      if (trackSlice1.size() < nLimitPartitionIdenticalParticles12 || cascadeSlice.size() < nLimitPartitionParticles) {
        return false;
      }
      mCtrSe.setMagField(col.magField());
      if (mMixIdenticalParticles) {
        tripletOrder = static_cast<tripletprocesshelpers::TripletOrder>(mDist(mRng));
      }
      return tripletprocesshelpers::processSameEvent<mode>(trackSlice1, cascadeSlice, mcParticles, mcMothers, mcPartonicMothers, col, mcCols, mTrackHistManagerSe1, mCascadeHistManagerSe, mTripletHistManagerSe, mTrackCleaner1, mCascadeCleaner, mCtrSe, mTcSe, tripletOrder, mColHistManagerSe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tie(daughterTable));
    }

    auto trackSlice1 = partition1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto trackSlice2 = partition2->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto cascadeSlice = partition3->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (trackSlice1.size() < nLimitPartitionParticles || trackSlice2.size() < nLimitPartitionParticles || cascadeSlice.size() < nLimitPartitionParticles) {
      return false;
    }
    mCtrSe.setMagField(col.magField());
    return tripletprocesshelpers::processSameEvent<mode>(trackSlice1, trackSlice2, cascadeSlice, mcParticles, mcMothers, mcPartonicMothers, col, mcCols, mTrackHistManagerSe1, mTrackHistManagerSe2, mCascadeHistManagerSe, mTripletHistManagerSe, mTrackCleaner1, mTrackCleaner2, mCascadeCleaner, mCtrSe, mTcSe, mColHistManagerSe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
  }

  // data
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10>
  void processMixedEvent(T1 const& cols, T2& trackTable, T3 const& daughterTable, T4& partition1, T5& partition2, T6& partition3, T7& cache, T8& binsVtxMult, T9& binsVtxCent, T10& binsVtxMultCent)
  {
    if (mTrack1Track2AreSameSpecies) {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          tripletprocesshelpers::processMixedEvent<mode>(cols, partition1, partition1, partition3, cache, binsVtxMult, mMixingDepth, mTripletHistManagerMe, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mCascadeHistManagerMe, mColHistManagerMe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, partition1, partition1, partition3, cache, binsVtxCent, mMixingDepth, mTripletHistManagerMe, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mCascadeHistManagerMe, mColHistManagerMe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, partition1, partition1, partition3, cache, binsVtxMultCent, mMixingDepth, mTripletHistManagerMe, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mCascadeHistManagerMe, mColHistManagerMe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
          break;
        default:
          LOG(fatal) << "Invalid binning policy specifed. Breaking...";
      }
    } else {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          tripletprocesshelpers::processMixedEvent<mode>(cols, partition1, partition2, partition3, cache, binsVtxMult, mMixingDepth, mTripletHistManagerMe, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe2, mCascadeHistManagerMe, mColHistManagerMe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, partition1, partition2, partition3, cache, binsVtxCent, mMixingDepth, mTripletHistManagerMe, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe2, mCascadeHistManagerMe, mColHistManagerMe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, partition1, partition2, partition3, cache, binsVtxMultCent, mMixingDepth, mTripletHistManagerMe, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe2, mCascadeHistManagerMe, mColHistManagerMe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
          break;
        default:
          LOG(fatal) << "Invalid binning policy specifed. Breaking...";
      }
    }
  }

  // mc — NOTE: now takes mcMothers, mcPartonicMothers (required by the fixed tripletprocesshelpers mc overload)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11, typename T12, typename T13, typename T14>
  void processMixedEvent(T1 const& cols, T2 const& mcCols, T3& trackTable, T4 const& daughterTable, T5& partition1, T6& partition2, T7& partition3, T8 const& mcParticles, T9 const& mcMothers, T10 const& mcPartonicMothers, T11& cache, T12& binsVtxMult, T13& binsVtxCent, T14& binsVtxMultCent)
  {
    if (mTrack1Track2AreSameSpecies) {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          tripletprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition1, partition3, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMult, mMixingDepth, mTripletHistManagerMe, mTrackCleaner1, mTrackCleaner1, mCascadeCleaner, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mCascadeHistManagerMe, mColHistManagerMe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition1, partition3, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCent, mMixingDepth, mTripletHistManagerMe, mTrackCleaner1, mTrackCleaner1, mCascadeCleaner, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mCascadeHistManagerMe, mColHistManagerMe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition1, partition3, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMultCent, mMixingDepth, mTripletHistManagerMe, mTrackCleaner1, mTrackCleaner1, mCascadeCleaner, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe1, mCascadeHistManagerMe, mColHistManagerMe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
          break;
        default:
          LOG(fatal) << "Invalid binning policy specifed. Breaking...";
      }
    } else {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          tripletprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition2, partition3, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMult, mMixingDepth, mTripletHistManagerMe, mTrackCleaner1, mTrackCleaner2, mCascadeCleaner, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe2, mCascadeHistManagerMe, mColHistManagerMe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition2, partition3, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCent, mMixingDepth, mTripletHistManagerMe, mTrackCleaner1, mTrackCleaner2, mCascadeCleaner, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe2, mCascadeHistManagerMe, mColHistManagerMe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition2, partition3, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMultCent, mMixingDepth, mTripletHistManagerMe, mTrackCleaner1, mTrackCleaner2, mCascadeCleaner, mCtrMe, mTcMe, mEventStride, mTrackHistManagerMe1, mTrackHistManagerMe2, mCascadeHistManagerMe, mColHistManagerMe, std::tie(daughterTable), std::tie(trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(daughterTable));
          break;
        default:
          LOG(fatal) << "Invalid binning policy specifed. Breaking...";
      }
    }
  }

 private:
  colhistmanager::CollisionHistManager<colhistmanager::PrefixSe> mColHistManagerSe;
  colhistmanager::CollisionHistManager<colhistmanager::PrefixMe> mColHistManagerMe;
  trackhistmanager::TrackHistManager<prefixTrack1> mTrackHistManagerSe1;
  trackhistmanager::TrackHistManager<prefixTrack2> mTrackHistManagerSe2;
  cascadehistmanager::CascadeHistManager<prefixCascade, prefixBachelor, prefixPosDau, prefixNegDau, cascadeType> mCascadeHistManagerSe;
  trackhistmanager::TrackHistManager<prefixTrack1Me> mTrackHistManagerMe1;
  trackhistmanager::TrackHistManager<prefixTrack2Me> mTrackHistManagerMe2;
  cascadehistmanager::CascadeHistManager<prefixCascadeMe, prefixBachelorMe, prefixPosDauMe, prefixNegDauMe, cascadeType> mCascadeHistManagerMe;
  particlecleaner::ParticleCleaner mTrackCleaner1;
  particlecleaner::ParticleCleaner mTrackCleaner2;
  particlecleaner::ParticleCleaner mCascadeCleaner;
  triplethistmanager::TripletHistManager<prefixSe, modes::Particle::kTrack, modes::Particle::kTrack, modes::Particle::kCascade> mTripletHistManagerSe;
  triplethistmanager::TripletHistManager<prefixMe, modes::Particle::kTrack, modes::Particle::kTrack, modes::Particle::kCascade> mTripletHistManagerMe;

  closetripletrejection::CloseTripletRejectionTrackTrackCascade<prefixCtrTrack1Track2Se, prefixCprBachelorTrack1Se, prefixCprV0DaughterTrack1Se, prefixCprBachelorTrack2Se, prefixCprV0DaughterTrack2Se, cascadeType> mCtrSe;
  closetripletrejection::CloseTripletRejectionTrackTrackCascade<prefixCtrTrack1Track2Me, prefixCprBachelorTrack1Me, prefixCprV0DaughterTrack1Me, prefixCprBachelorTrack2Me, prefixCprV0DaughterTrack2Me, cascadeType> mCtrMe;
  tripletcleaner::TrackTrackCascadeTripletCleaner<tripletcleaner::PrefixTripletCleanerTrackTrackCascadeSe> mTcSe;
  tripletcleaner::TrackTrackCascadeTripletCleaner<tripletcleaner::PrefixTripletCleanerTrackTrackCascadeMe> mTcMe;
  triplethistmanager::MixingPolicy mMixingPolicy = triplethistmanager::MixingPolicy::kVtxMult;
  bool mTrack1Track2AreSameSpecies = false;
  int mMixingDepth = 5;
  int mEventStride = 1;
  bool mMixIdenticalParticles = false;
  std::mt19937 mRng;
  std::uniform_int_distribution<> mDist;
};

class TripletTrackTrackSigma0Builder
{
 public:
  TripletTrackTrackSigma0Builder() = default;
  ~TripletTrackTrackSigma0Builder() = default;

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
            T2 const& confTrackSelection1,
            T3 const& confTrackSelection2,
            T4 const& confSigma0Selection,
            T5 const& confCleaner1,
            T6 const& confCleaner2,
            T7 const& confSigma0Cleaner,
            T8 const& confCtr,
            T9 const& confMixing,
            T10 const& confTripletBinning,
            T11 const& confTripletCuts,
            std::map<T12, std::vector<o2::framework::AxisSpec>> const& colHistSpec,
            std::map<T13, std::vector<o2::framework::AxisSpec>> const& trackHistSpec1,
            std::map<T14, std::vector<o2::framework::AxisSpec>> const& trackHistSpec2,
            std::map<T15, std::vector<o2::framework::AxisSpec>> const& sigma0histSpec,
            std::map<T16, std::vector<o2::framework::AxisSpec>> const& posDauHistSpec,
            std::map<T17, std::vector<o2::framework::AxisSpec>> const& negDauHistSpec,
            std::map<T18, std::vector<o2::framework::AxisSpec>> const& photonHistSpec,
            std::map<T19, std::vector<o2::framework::AxisSpec>> const& tripletHistSpec,
            std::map<T20, std::vector<o2::framework::AxisSpec>> const& ctrHistSpec,
            std::map<T21, std::vector<o2::framework::AxisSpec>> const& tripletCleanerHistSpec)
  {
    // check if correlating the same track species/selections or not
    mTrack1Track2AreSameSpecies = confMixing.particle12AreSameSpecies.value;

    mColHistManagerSe.template init<modeSe>(registry, colHistSpec, confCollisionBinning);
    mTripletHistManagerSe.template init<modeSe>(registry, tripletHistSpec, confTripletBinning, confTripletCuts, confMixing);
    mColHistManagerMe.template init<modeMe>(registry, colHistSpec, confCollisionBinning);
    mTripletHistManagerMe.template init<modeMe>(registry, tripletHistSpec, confTripletBinning, confTripletCuts, confMixing);

    mTcSe.template init<modeSe>(registry, tripletCleanerHistSpec, confTripletCuts);
    mTcMe.template init<modeMe>(registry, tripletCleanerHistSpec, confTripletCuts);

    mSigma0Cleaner.init(confSigma0Cleaner);

    if (mTrack1Track2AreSameSpecies) {
      // Track1 & Track2 are the same species and track 3 is Sigma0
      mCleaner1.init(confCleaner1);
      mTrackHistManager1Se.template init<modeSe>(registry, trackHistSpec1, confTrackSelection1);
      mSigma0HistManagerSe.template init<modeSe>(registry, sigma0histSpec, confSigma0Selection, posDauHistSpec, negDauHistSpec, photonHistSpec);

      mTripletHistManagerSe.setMass(confTrackSelection1.pdgCodeAbs.value, confTrackSelection1.pdgCodeAbs.value, confSigma0Selection.pdgCodeAbs.value);
      mTripletHistManagerSe.setCharge(confTrackSelection1.chargeAbs.value, confTrackSelection1.chargeAbs.value, 1);
      mCtrSe.init(registry, ctrHistSpec, confCtr, confTrackSelection1.chargeAbs.value, confTrackSelection1.chargeAbs.value);

      mTrackHistManager1Me.template init<modeMe>(registry, trackHistSpec1, confTrackSelection1);
      mSigma0HistManagerMe.template init<modeMe>(registry, sigma0histSpec, confSigma0Selection, posDauHistSpec, negDauHistSpec, photonHistSpec);

      mTripletHistManagerMe.setMass(confTrackSelection1.pdgCodeAbs.value, confTrackSelection1.pdgCodeAbs.value, confSigma0Selection.pdgCodeAbs.value);
      mTripletHistManagerMe.setCharge(confTrackSelection1.chargeAbs.value, confTrackSelection1.chargeAbs.value, 1);
      mCtrMe.init(registry, ctrHistSpec, confCtr, confTrackSelection1.chargeAbs.value, confTrackSelection1.chargeAbs.value);
    } else {
      // all three tracks are different
      mCleaner1.init(confCleaner1);
      mCleaner2.init(confCleaner2);
      mTrackHistManager1Se.template init<modeSe>(registry, trackHistSpec1, confTrackSelection1);
      mTrackHistManager2Se.template init<modeSe>(registry, trackHistSpec2, confTrackSelection2);
      mSigma0HistManagerSe.template init<modeSe>(registry, sigma0histSpec, confSigma0Selection, posDauHistSpec, negDauHistSpec, photonHistSpec);

      mTripletHistManagerSe.setMass(confTrackSelection1.pdgCodeAbs.value, confTrackSelection2.pdgCodeAbs.value, confSigma0Selection.pdgCodeAbs.value);
      mTripletHistManagerSe.setCharge(confTrackSelection1.chargeAbs.value, confTrackSelection2.chargeAbs.value, 1);
      mCtrSe.init(registry, ctrHistSpec, confCtr, confTrackSelection1.chargeAbs.value, confTrackSelection2.chargeAbs.value);

      mTrackHistManager1Me.template init<modeMe>(registry, trackHistSpec1, confTrackSelection1);
      mSigma0HistManagerMe.template init<modeMe>(registry, sigma0histSpec, confSigma0Selection, posDauHistSpec, negDauHistSpec, photonHistSpec);
      mTrackHistManager2Me.template init<modeMe>(registry, trackHistSpec2, confTrackSelection2);

      mTripletHistManagerMe.setMass(confTrackSelection1.pdgCodeAbs.value, confTrackSelection2.pdgCodeAbs.value, confSigma0Selection.pdgCodeAbs.value);
      mTripletHistManagerMe.setCharge(confTrackSelection1.chargeAbs.value, confTrackSelection2.chargeAbs.value, 1);
      mCtrMe.init(registry, ctrHistSpec, confCtr, confTrackSelection1.chargeAbs.value, confTrackSelection2.chargeAbs.value);
    }

    // setup mixing
    mMixingPolicy = static_cast<triplethistmanager::MixingPolicy>(confMixing.policy.value);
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
      mDist = std::uniform_int_distribution<>(tripletprocesshelpers::kOrder123, tripletprocesshelpers::kOrder213);
    }
  }

  // data
  /// \return true if at least one triplet passed all triplet selections (usable as triplet trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9>
  bool processSameEvent(T1 const& col, T2& trackTable, T3 const& lambdaTable, T4 const& daughterTable, T5& partition1, T6& partition2, T7& partition3, T8 const& photonTable, T9& cache)
  {
    tripletprocesshelpers::TripletOrder tripletOrder = tripletprocesshelpers::kOrder123;
    if (mTrack1Track2AreSameSpecies) {
      auto trackSlice1 = partition1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
      auto sigma0Slice = partition3->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
      if (trackSlice1.size() < nLimitPartitionIdenticalParticles12 || sigma0Slice.size() < nLimitPartitionParticles) {
        return false;
      }
      mCtrSe.setMagField(col.magField());
      if (mMixIdenticalParticles) {
        tripletOrder = static_cast<tripletprocesshelpers::TripletOrder>(mDist(mRng));
      }
      return tripletprocesshelpers::processSameEvent<mode>(trackSlice1, sigma0Slice, col, mTrackHistManager1Se, mSigma0HistManagerSe, mTripletHistManagerSe, mCtrSe, mTcSe, tripletOrder, mColHistManagerSe, std::tie(lambdaTable, daughterTable), std::tie(lambdaTable, trackTable), std::tuple<>{}, std::tie(lambdaTable, daughterTable, photonTable));
    }

    auto trackSlice1 = partition1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto trackSlice2 = partition2->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto sigma0Slice = partition3->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (trackSlice1.size() < nLimitPartitionParticles || trackSlice2.size() < nLimitPartitionParticles || sigma0Slice.size() < nLimitPartitionParticles) {
      return false;
    }
    mCtrSe.setMagField(col.magField());
    return tripletprocesshelpers::processSameEvent<mode>(trackSlice1, trackSlice2, sigma0Slice, col, mTrackHistManager1Se, mTrackHistManager2Se, mSigma0HistManagerSe, mTripletHistManagerSe, mCtrSe, mTcSe, mColHistManagerSe, std::tie(lambdaTable, daughterTable), std::tie(lambdaTable, trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(lambdaTable, daughterTable, photonTable));
  }

  // mc
  /// \return true if at least one triplet passed all triplet selections (usable as triplet trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11, typename T12, typename T13>
  bool processSameEvent(T1 const& col, T2 const& mcCols, T3& trackTable, T4 const& lambdaTable, T5 const& daughterTable, T6& partition1, T7& partition2, T8& partition3, T9 const& photonTable, T10 const& mcParticles, T11 const& mcMothers, T12 const& mcPartonicMothers, T13& cache)
  {
    tripletprocesshelpers::TripletOrder tripletOrder = tripletprocesshelpers::kOrder123;
    if (mTrack1Track2AreSameSpecies) {
      auto trackSlice1 = partition1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
      auto sigma0Slice = partition3->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
      if (trackSlice1.size() < nLimitPartitionIdenticalParticles12 || sigma0Slice.size() < nLimitPartitionParticles) {
        return false;
      }
      mCtrSe.setMagField(col.magField());
      if (mMixIdenticalParticles) {
        tripletOrder = static_cast<tripletprocesshelpers::TripletOrder>(mDist(mRng));
      }
      return tripletprocesshelpers::processSameEvent<mode>(trackSlice1, sigma0Slice, mcParticles, mcMothers, mcPartonicMothers, col, mcCols, mTrackHistManager1Se, mSigma0HistManagerSe, mTripletHistManagerSe, mCleaner1, mSigma0Cleaner, mCtrSe, mTcSe, tripletOrder, mColHistManagerSe, std::tie(lambdaTable, daughterTable), std::tie(lambdaTable, trackTable), std::tuple<>{}, std::tie(lambdaTable, daughterTable, photonTable));
    }

    auto trackSlice1 = partition1->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto trackSlice2 = partition2->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    auto sigma0Slice = partition3->sliceByCached(o2::aod::femtobase::stored::fColId, col.globalIndex(), cache);
    if (trackSlice1.size() < nLimitPartitionParticles || trackSlice2.size() < nLimitPartitionParticles || sigma0Slice.size() < nLimitPartitionParticles) {
      return false;
    }
    mCtrSe.setMagField(col.magField());
    return tripletprocesshelpers::processSameEvent<mode>(trackSlice1, trackSlice2, sigma0Slice, mcParticles, mcMothers, mcPartonicMothers, col, mcCols, mTrackHistManager1Se, mTrackHistManager2Se, mSigma0HistManagerSe, mTripletHistManagerSe, mCleaner1, mCleaner2, mSigma0Cleaner, mCtrSe, mTcSe, mColHistManagerSe, std::tie(lambdaTable, daughterTable), std::tie(lambdaTable, trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(lambdaTable, daughterTable, photonTable));
  }

  // data
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11, typename T12>
  void processMixedEvent(T1 const& cols, T2& trackTable, T3 const& lambdaTable, T4 const& daughterTable, T5& partition1, T6& partition2, T7& partition3, T8 const& photonTable, T9& cache, T10& binsVtxMult, T11& binsVtxCent, T12& binsVtxMultCent)
  {
    if (mTrack1Track2AreSameSpecies) {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          tripletprocesshelpers::processMixedEvent<mode>(cols, partition1, partition1, partition3, cache, binsVtxMult, mMixingDepth, mTripletHistManagerMe, mCtrMe, mTcMe, mEventStride, mTrackHistManager1Me, mTrackHistManager1Me, mSigma0HistManagerMe, mColHistManagerMe, std::tie(lambdaTable, daughterTable), std::tie(lambdaTable, trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(lambdaTable, daughterTable, photonTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, partition1, partition1, partition3, cache, binsVtxCent, mMixingDepth, mTripletHistManagerMe, mCtrMe, mTcMe, mEventStride, mTrackHistManager1Me, mTrackHistManager1Me, mSigma0HistManagerMe, mColHistManagerMe, std::tie(lambdaTable, daughterTable), std::tie(lambdaTable, trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(lambdaTable, daughterTable, photonTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, partition1, partition1, partition3, cache, binsVtxMultCent, mMixingDepth, mTripletHistManagerMe, mCtrMe, mTcMe, mEventStride, mTrackHistManager1Me, mTrackHistManager1Me, mSigma0HistManagerMe, mColHistManagerMe, std::tie(lambdaTable, daughterTable), std::tie(lambdaTable, trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(lambdaTable, daughterTable, photonTable));
          break;
        default:
          LOG(fatal) << "Invalid binning policy specifed. Breaking...";
      }
    } else {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          tripletprocesshelpers::processMixedEvent<mode>(cols, partition1, partition2, partition3, cache, binsVtxMult, mMixingDepth, mTripletHistManagerMe, mCtrMe, mTcMe, mEventStride, mTrackHistManager1Me, mTrackHistManager2Me, mSigma0HistManagerMe, mColHistManagerMe, std::tie(lambdaTable, daughterTable), std::tie(lambdaTable, trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(lambdaTable, daughterTable, photonTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, partition1, partition2, partition3, cache, binsVtxCent, mMixingDepth, mTripletHistManagerMe, mCtrMe, mTcMe, mEventStride, mTrackHistManager1Me, mTrackHistManager2Me, mSigma0HistManagerMe, mColHistManagerMe, std::tie(lambdaTable, daughterTable), std::tie(lambdaTable, trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(lambdaTable, daughterTable, photonTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, partition1, partition2, partition3, cache, binsVtxMultCent, mMixingDepth, mTripletHistManagerMe, mCtrMe, mTcMe, mEventStride, mTrackHistManager1Me, mTrackHistManager2Me, mSigma0HistManagerMe, mColHistManagerMe, std::tie(lambdaTable, daughterTable), std::tie(lambdaTable, trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(lambdaTable, daughterTable, photonTable));
          break;
        default:
          LOG(fatal) << "Invalid binning policy specifed. Breaking...";
      }
    }
  }

  // mc — NOTE: now takes mcMothers, mcPartonicMothers (required by the fixed tripletprocesshelpers mc overload)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11, typename T12, typename T13, typename T14, typename T15, typename T16>
  void processMixedEvent(T1 const& cols, T2 const& mcCols, T3& trackTable, T4 const& lambdaTable, T5 const& daughterTable, T6& partition1, T7& partition2, T8& partition3, T9 const& photonTable, T10 const& mcParticles, T11 const& mcMothers, T12 const& mcPartonicMothers, T13& cache, T14& binsVtxMult, T15& binsVtxCent, T16& binsVtxMultCent)
  {
    if (mTrack1Track2AreSameSpecies) {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          tripletprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition1, partition3, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMult, mMixingDepth, mTripletHistManagerMe, mCleaner1, mCleaner1, mSigma0Cleaner, mCtrMe, mTcMe, mEventStride, mTrackHistManager1Me, mTrackHistManager1Me, mSigma0HistManagerMe, mColHistManagerMe, std::tie(lambdaTable, daughterTable), std::tie(lambdaTable, trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(lambdaTable, daughterTable, photonTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition1, partition3, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCent, mMixingDepth, mTripletHistManagerMe, mCleaner1, mCleaner1, mSigma0Cleaner, mCtrMe, mTcMe, mEventStride, mTrackHistManager1Me, mTrackHistManager1Me, mSigma0HistManagerMe, mColHistManagerMe, std::tie(lambdaTable, daughterTable), std::tie(lambdaTable, trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(lambdaTable, daughterTable, photonTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition1, partition3, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMultCent, mMixingDepth, mTripletHistManagerMe, mCleaner1, mCleaner1, mSigma0Cleaner, mCtrMe, mTcMe, mEventStride, mTrackHistManager1Me, mTrackHistManager1Me, mSigma0HistManagerMe, mColHistManagerMe, std::tie(lambdaTable, daughterTable), std::tie(lambdaTable, trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(lambdaTable, daughterTable, photonTable));
          break;
        default:
          LOG(fatal) << "Invalid binning policy specifed. Breaking...";
      }
    } else {
      switch (mMixingPolicy) {
        case static_cast<int>(pairhistmanager::kVtxMult):
          tripletprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition2, partition3, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMult, mMixingDepth, mTripletHistManagerMe, mCleaner1, mCleaner2, mSigma0Cleaner, mCtrMe, mTcMe, mEventStride, mTrackHistManager1Me, mTrackHistManager2Me, mSigma0HistManagerMe, mColHistManagerMe, std::tie(lambdaTable, daughterTable), std::tie(lambdaTable, trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(lambdaTable, daughterTable, photonTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition2, partition3, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCent, mMixingDepth, mTripletHistManagerMe, mCleaner1, mCleaner2, mSigma0Cleaner, mCtrMe, mTcMe, mEventStride, mTrackHistManager1Me, mTrackHistManager2Me, mSigma0HistManagerMe, mColHistManagerMe, std::tie(lambdaTable, daughterTable), std::tie(lambdaTable, trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(lambdaTable, daughterTable, photonTable));
          break;
        case static_cast<int>(pairhistmanager::kVtxMultCent):
          tripletprocesshelpers::processMixedEvent<mode>(cols, mcCols, partition1, partition2, partition3, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMultCent, mMixingDepth, mTripletHistManagerMe, mCleaner1, mCleaner2, mSigma0Cleaner, mCtrMe, mTcMe, mEventStride, mTrackHistManager1Me, mTrackHistManager2Me, mSigma0HistManagerMe, mColHistManagerMe, std::tie(lambdaTable, daughterTable), std::tie(lambdaTable, trackTable), std::tuple<>{}, std::tuple<>{}, std::tie(lambdaTable, daughterTable, photonTable));
          break;
        default:
          LOG(fatal) << "Invalid binning policy specifed. Breaking...";
      }
    }
  }

 private:
  // SE triplets
  colhistmanager::CollisionHistManager<colhistmanager::PrefixSe> mColHistManagerSe;
  trackhistmanager::TrackHistManager<trackhistmanager::PrefixTrack1Se> mTrackHistManager1Se;
  trackhistmanager::TrackHistManager<trackhistmanager::PrefixTrack2Se> mTrackHistManager2Se;
  sigma0histmanager::Sigma0HistManager<sigma0histmanager::PrefixSigma0Se, trackhistmanager::PrefixSigma0PosDaughterSe, trackhistmanager::PrefixSigma0NegDaughterSe, photonhistmanager::PrefixSigma0PhotonDauSe> mSigma0HistManagerSe;
  // ME triplets
  colhistmanager::CollisionHistManager<colhistmanager::PrefixMe> mColHistManagerMe;
  trackhistmanager::TrackHistManager<trackhistmanager::PrefixTrack1Me> mTrackHistManager1Me;
  trackhistmanager::TrackHistManager<trackhistmanager::PrefixTrack2Me> mTrackHistManager2Me;
  sigma0histmanager::Sigma0HistManager<sigma0histmanager::PrefixSigma0Me, trackhistmanager::PrefixSigma0PosDaughterMe, trackhistmanager::PrefixSigma0NegDaughterMe, photonhistmanager::PrefixSigma0PhotonDauMe> mSigma0HistManagerMe;
  particlecleaner::ParticleCleaner mCleaner1;
  particlecleaner::ParticleCleaner mCleaner2;
  particlecleaner::ParticleCleaner mSigma0Cleaner;
  triplethistmanager::TripletHistManager<triplethistmanager::PrefixTrackTrackSigma0Se, modes::Particle::kTrack, modes::Particle::kTrack, modes::Particle::kSigma0> mTripletHistManagerSe;
  triplethistmanager::TripletHistManager<triplethistmanager::PrefixTrackTrackSigma0Me, modes::Particle::kTrack, modes::Particle::kTrack, modes::Particle::kSigma0> mTripletHistManagerMe;

  closetripletrejection::CloseTripletRejectionTrackTrackSigma0<closetripletrejection::PrefixTrack1Track2Se, closetripletrejection::PrefixTrack1Sigma0Se, closetripletrejection::PrefixTrack2Sigma0Se> mCtrSe;
  closetripletrejection::CloseTripletRejectionTrackTrackSigma0<closetripletrejection::PrefixTrack1Track2Me, closetripletrejection::PrefixTrack1Sigma0Me, closetripletrejection::PrefixTrack2Sigma0Me> mCtrMe;
  tripletcleaner::TrackTrackSigma0TripletCleaner<tripletcleaner::PrefixTripletCleanerTrackTrackSigma0Se> mTcSe;
  tripletcleaner::TrackTrackSigma0TripletCleaner<tripletcleaner::PrefixTripletCleanerTrackTrackSigma0Me> mTcMe;
  triplethistmanager::MixingPolicy mMixingPolicy = triplethistmanager::MixingPolicy::kVtxMult;
  bool mTrack1Track2AreSameSpecies = false;
  int mEventStride = 1;
  int mMixingDepth = 5;
  bool mMixIdenticalParticles = false;
  std::mt19937 mRng;
  std::uniform_int_distribution<> mDist;
};

// builder for triplets of generated particles (mc truth only, kMc without kReco)
// covers all triplet types, since e.g. a lambda is just another mc particle
template <auto& prefixMcParticle1,
          auto& prefixMcParticle2,
          auto& prefixMcParticle3,
          auto& prefixMcParticle1Me,
          auto& prefixMcParticle2Me,
          auto& prefixMcParticle3Me,
          auto& prefixSe,
          auto& prefixMe,
          auto& prefixCtr1Ctr2Se,
          auto& prefixCtr2Ctr3Se,
          auto& prefixCtr1Ctr3Se,
          auto& prefixCtr1Ctr2Me,
          auto& prefixCtr2Ctr3Me,
          auto& prefixCtr1Ctr3Me>
class TripletMcParticleMcParticleMcParticleBuilder
{
 public:
  TripletMcParticleMcParticleMcParticleBuilder() = default;
  ~TripletMcParticleMcParticleMcParticleBuilder() = default;

  template <modes::Mode modeSe,
            modes::Mode modeMe,
            typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9,
            typename T10, typename T11, typename T12, typename T13, typename T14, typename T15, typename T16, typename T17, typename T18, typename T19, typename T20, typename T21>
  void init(o2::framework::HistogramRegistry* registry,
            T1 const& confCollisionBinning,
            T2 const& confMcParticleSelection1,
            T3 const& confMcParticleSelection2,
            T4 const& confMcParticleSelection3,
            T5 const& confMcParticleBinning1,
            T6 const& confMcParticleBinning2,
            T7 const& confMcParticleBinning3,
            T8 const& confMcParticleCleaner1,
            T9 const& confMcParticleCleaner2,
            T10 const& confMcParticleCleaner3,
            T11 const& confCtr,
            T12 const& confMixing,
            T13 const& confTripletBinning,
            T14 const& confTripletCuts,
            std::map<T15, std::vector<o2::framework::AxisSpec>> const& colHistSpec,
            std::map<T16, std::vector<o2::framework::AxisSpec>> const& mcParticleHistSpec1,
            std::map<T17, std::vector<o2::framework::AxisSpec>> const& mcParticleHistSpec2,
            std::map<T18, std::vector<o2::framework::AxisSpec>> const& mcParticleHistSpec3,
            std::map<T19, std::vector<o2::framework::AxisSpec>> const& tripletHistSpec,
            std::map<T20, std::vector<o2::framework::AxisSpec>> const& ctrHistSpec,
            std::map<T21, std::vector<o2::framework::AxisSpec>> const& tripletCleanerHistSpec)
  {
    mParticle1Particle2Particle3AreSameSpecies = confMixing.particle123AreSameSpecies.value;
    mParticle1Particle2AreSameSpecies = confMixing.particle12AreSameSpecies.value;
    if (mParticle1Particle2Particle3AreSameSpecies && mParticle1Particle2AreSameSpecies) {
      LOG(fatal) << "Option Particle 1&2 are identical and Option Particle 1&2&3 are identical are activated. Breaking...";
    }

    mColHistManagerSe.template init<modeSe>(registry, colHistSpec, confCollisionBinning);
    mColHistManagerMe.template init<modeMe>(registry, colHistSpec, confCollisionBinning);
    mTripletHistManagerSe.template init<modeSe>(registry, tripletHistSpec, confTripletBinning, confTripletCuts, confMixing);
    mTripletHistManagerMe.template init<modeMe>(registry, tripletHistSpec, confTripletBinning, confTripletCuts, confMixing);

    mTcSe.template init<modeSe>(registry, tripletCleanerHistSpec, confTripletCuts);
    mTcMe.template init<modeMe>(registry, tripletCleanerHistSpec, confTripletCuts);

    mCtrSe.init(registry, ctrHistSpec, confCtr);
    mCtrMe.init(registry, ctrHistSpec, confCtr);

    // generated particles carry the true pt, so the charge is always 1 here
    if (mParticle1Particle2Particle3AreSameSpecies) {
      mMcParticleCleaner1.init(confMcParticleCleaner1);
      mMcParticleHistManagerSe1.init(registry, mcParticleHistSpec1, confMcParticleBinning1);
      mMcParticleHistManagerMe1.init(registry, mcParticleHistSpec1, confMcParticleBinning1);
      mTripletHistManagerSe.setMass(confMcParticleSelection1.pdgCodeAbs.value, confMcParticleSelection1.pdgCodeAbs.value, confMcParticleSelection1.pdgCodeAbs.value);
      mTripletHistManagerMe.setMass(confMcParticleSelection1.pdgCodeAbs.value, confMcParticleSelection1.pdgCodeAbs.value, confMcParticleSelection1.pdgCodeAbs.value);
    } else if (mParticle1Particle2AreSameSpecies) {
      mMcParticleCleaner1.init(confMcParticleCleaner1);
      mMcParticleCleaner3.init(confMcParticleCleaner3);
      mMcParticleHistManagerSe1.init(registry, mcParticleHistSpec1, confMcParticleBinning1);
      mMcParticleHistManagerSe3.init(registry, mcParticleHistSpec3, confMcParticleBinning3);
      mMcParticleHistManagerMe1.init(registry, mcParticleHistSpec1, confMcParticleBinning1);
      mMcParticleHistManagerMe3.init(registry, mcParticleHistSpec3, confMcParticleBinning3);
      mTripletHistManagerSe.setMass(confMcParticleSelection1.pdgCodeAbs.value, confMcParticleSelection1.pdgCodeAbs.value, confMcParticleSelection3.pdgCodeAbs.value);
      mTripletHistManagerMe.setMass(confMcParticleSelection1.pdgCodeAbs.value, confMcParticleSelection1.pdgCodeAbs.value, confMcParticleSelection3.pdgCodeAbs.value);
    } else {
      mMcParticleCleaner1.init(confMcParticleCleaner1);
      mMcParticleCleaner2.init(confMcParticleCleaner2);
      mMcParticleCleaner3.init(confMcParticleCleaner3);
      mMcParticleHistManagerSe1.init(registry, mcParticleHistSpec1, confMcParticleBinning1);
      mMcParticleHistManagerSe2.init(registry, mcParticleHistSpec2, confMcParticleBinning2);
      mMcParticleHistManagerSe3.init(registry, mcParticleHistSpec3, confMcParticleBinning3);
      mMcParticleHistManagerMe1.init(registry, mcParticleHistSpec1, confMcParticleBinning1);
      mMcParticleHistManagerMe2.init(registry, mcParticleHistSpec2, confMcParticleBinning2);
      mMcParticleHistManagerMe3.init(registry, mcParticleHistSpec3, confMcParticleBinning3);
      mTripletHistManagerSe.setMass(confMcParticleSelection1.pdgCodeAbs.value, confMcParticleSelection2.pdgCodeAbs.value, confMcParticleSelection3.pdgCodeAbs.value);
      mTripletHistManagerMe.setMass(confMcParticleSelection1.pdgCodeAbs.value, confMcParticleSelection2.pdgCodeAbs.value, confMcParticleSelection3.pdgCodeAbs.value);
    }
    mTripletHistManagerSe.setCharge(1, 1, 1);
    mTripletHistManagerMe.setCharge(1, 1, 1);

    // setup mixing
    mMixingPolicy = static_cast<triplethistmanager::MixingPolicy>(confMixing.policy.value);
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
      mDist = std::uniform_int_distribution(static_cast<int>(tripletprocesshelpers::kOrder123), static_cast<int>(tripletprocesshelpers::kOrder321));
    }
  }

  /// \return true if at least one triplet passed all triplet selections (usable as triplet trigger)
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8>
  bool processSameEvent(T1 const& mcCol, T2 const& mcParticles, T3 const& mcMothers, T4 const& mcPartonicMothers, T5& partition1, T6& partition2, T7& partition3, T8& cache)
  {
    tripletprocesshelpers::TripletOrder tripletOrder = tripletprocesshelpers::kOrder123;

    if (mParticle1Particle2Particle3AreSameSpecies) {
      auto mcParticleSlice1 = partition1->sliceByCachedUnsorted(o2::aod::femtomcparticle::fMcColId, mcCol.globalIndex(), cache);
      if (mcParticleSlice1.size() < nLimitPartitionIdenticalParticles123) {
        return false;
      }
      if (mMixIdenticalParticles) {
        tripletOrder = static_cast<tripletprocesshelpers::TripletOrder>(mDist(mRng));
      }
      return tripletprocesshelpers::processSameEventMcTruth<mode>(mcParticleSlice1, mcParticles, mcMothers, mcPartonicMothers, mcCol, mMcParticleHistManagerSe1, mTripletHistManagerSe, mMcParticleCleaner1, mCtrSe, mTcSe, tripletOrder, mColHistManagerSe);
    }

    if (mParticle1Particle2AreSameSpecies) {
      auto mcParticleSlice1 = partition1->sliceByCachedUnsorted(o2::aod::femtomcparticle::fMcColId, mcCol.globalIndex(), cache);
      auto mcParticleSlice3 = partition3->sliceByCachedUnsorted(o2::aod::femtomcparticle::fMcColId, mcCol.globalIndex(), cache);
      if (mcParticleSlice1.size() < nLimitPartitionIdenticalParticles12 || mcParticleSlice3.size() < nLimitPartitionParticles) {
        return false;
      }
      if (mMixIdenticalParticles) {
        tripletOrder = static_cast<tripletprocesshelpers::TripletOrder>(mDist(mRng));
      }
      return tripletprocesshelpers::processSameEventMcTruth<mode>(mcParticleSlice1, mcParticleSlice3, mcParticles, mcMothers, mcPartonicMothers, mcCol, mMcParticleHistManagerSe1, mMcParticleHistManagerSe3, mTripletHistManagerSe, mMcParticleCleaner1, mMcParticleCleaner3, mCtrSe, mTcSe, tripletOrder, mColHistManagerSe);
    }

    auto mcParticleSlice1 = partition1->sliceByCachedUnsorted(o2::aod::femtomcparticle::fMcColId, mcCol.globalIndex(), cache);
    auto mcParticleSlice2 = partition2->sliceByCachedUnsorted(o2::aod::femtomcparticle::fMcColId, mcCol.globalIndex(), cache);
    auto mcParticleSlice3 = partition3->sliceByCachedUnsorted(o2::aod::femtomcparticle::fMcColId, mcCol.globalIndex(), cache);
    if (mcParticleSlice1.size() < nLimitPartitionParticles || mcParticleSlice2.size() < nLimitPartitionParticles || mcParticleSlice3.size() < nLimitPartitionParticles) {
      return false;
    }
    return tripletprocesshelpers::processSameEventMcTruth<mode>(mcParticleSlice1, mcParticleSlice2, mcParticleSlice3, mcParticles, mcMothers, mcPartonicMothers, mcCol, mMcParticleHistManagerSe1, mMcParticleHistManagerSe2, mMcParticleHistManagerSe3, mTripletHistManagerSe, mMcParticleCleaner1, mMcParticleCleaner2, mMcParticleCleaner3, mCtrSe, mTcSe, mColHistManagerSe);
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8, typename T9, typename T10, typename T11>
  void processMixedEvent(T1 const& mcCols, T2 const& mcParticles, T3 const& mcMothers, T4 const& mcPartonicMothers, T5& partition1, T6& partition2, T7& partition3, T8& cache, T9& binsVtxMult, T10& binsVtxCent, T11& binsVtxMultCent)
  {
    // mMcParticleHistManagerMeN are distinct types (templated on a per-slot prefix), so -- unlike
    // the partitions/cleaners above, which share a single concrete type and can be selected via a
    // ternary reference -- the histogram managers must be selected via explicit branching instead
    if (mParticle1Particle2Particle3AreSameSpecies) {
      switch (mMixingPolicy) {
        case triplethistmanager::MixingPolicy::kVtxMult:
          tripletprocesshelpers::processMixedEventMcTruth<mode>(mcCols, partition1, partition1, partition1, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMult, mMixingDepth, mTripletHistManagerMe, mMcParticleCleaner1, mMcParticleCleaner1, mMcParticleCleaner1, mCtrMe, mTcMe, mEventStride, mMcParticleHistManagerMe1, mMcParticleHistManagerMe1, mMcParticleHistManagerMe1, mColHistManagerMe);
          break;
        case triplethistmanager::MixingPolicy::kVtxCent:
          tripletprocesshelpers::processMixedEventMcTruth<mode>(mcCols, partition1, partition1, partition1, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCent, mMixingDepth, mTripletHistManagerMe, mMcParticleCleaner1, mMcParticleCleaner1, mMcParticleCleaner1, mCtrMe, mTcMe, mEventStride, mMcParticleHistManagerMe1, mMcParticleHistManagerMe1, mMcParticleHistManagerMe1, mColHistManagerMe);
          break;
        case triplethistmanager::MixingPolicy::kVtxMultCent:
          tripletprocesshelpers::processMixedEventMcTruth<mode>(mcCols, partition1, partition1, partition1, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMultCent, mMixingDepth, mTripletHistManagerMe, mMcParticleCleaner1, mMcParticleCleaner1, mMcParticleCleaner1, mCtrMe, mTcMe, mEventStride, mMcParticleHistManagerMe1, mMcParticleHistManagerMe1, mMcParticleHistManagerMe1, mColHistManagerMe);
          break;
        default:
          LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
      }
    } else if (mParticle1Particle2AreSameSpecies) {
      switch (mMixingPolicy) {
        case triplethistmanager::MixingPolicy::kVtxMult:
          tripletprocesshelpers::processMixedEventMcTruth<mode>(mcCols, partition1, partition1, partition3, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMult, mMixingDepth, mTripletHistManagerMe, mMcParticleCleaner1, mMcParticleCleaner1, mMcParticleCleaner3, mCtrMe, mTcMe, mEventStride, mMcParticleHistManagerMe1, mMcParticleHistManagerMe1, mMcParticleHistManagerMe3, mColHistManagerMe);
          break;
        case triplethistmanager::MixingPolicy::kVtxCent:
          tripletprocesshelpers::processMixedEventMcTruth<mode>(mcCols, partition1, partition1, partition3, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCent, mMixingDepth, mTripletHistManagerMe, mMcParticleCleaner1, mMcParticleCleaner1, mMcParticleCleaner3, mCtrMe, mTcMe, mEventStride, mMcParticleHistManagerMe1, mMcParticleHistManagerMe1, mMcParticleHistManagerMe3, mColHistManagerMe);
          break;
        case triplethistmanager::MixingPolicy::kVtxMultCent:
          tripletprocesshelpers::processMixedEventMcTruth<mode>(mcCols, partition1, partition1, partition3, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMultCent, mMixingDepth, mTripletHistManagerMe, mMcParticleCleaner1, mMcParticleCleaner1, mMcParticleCleaner3, mCtrMe, mTcMe, mEventStride, mMcParticleHistManagerMe1, mMcParticleHistManagerMe1, mMcParticleHistManagerMe3, mColHistManagerMe);
          break;
        default:
          LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
      }
    } else {
      switch (mMixingPolicy) {
        case triplethistmanager::MixingPolicy::kVtxMult:
          tripletprocesshelpers::processMixedEventMcTruth<mode>(mcCols, partition1, partition2, partition3, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMult, mMixingDepth, mTripletHistManagerMe, mMcParticleCleaner1, mMcParticleCleaner2, mMcParticleCleaner3, mCtrMe, mTcMe, mEventStride, mMcParticleHistManagerMe1, mMcParticleHistManagerMe2, mMcParticleHistManagerMe3, mColHistManagerMe);
          break;
        case triplethistmanager::MixingPolicy::kVtxCent:
          tripletprocesshelpers::processMixedEventMcTruth<mode>(mcCols, partition1, partition2, partition3, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxCent, mMixingDepth, mTripletHistManagerMe, mMcParticleCleaner1, mMcParticleCleaner2, mMcParticleCleaner3, mCtrMe, mTcMe, mEventStride, mMcParticleHistManagerMe1, mMcParticleHistManagerMe2, mMcParticleHistManagerMe3, mColHistManagerMe);
          break;
        case triplethistmanager::MixingPolicy::kVtxMultCent:
          tripletprocesshelpers::processMixedEventMcTruth<mode>(mcCols, partition1, partition2, partition3, mcParticles, mcMothers, mcPartonicMothers, cache, binsVtxMultCent, mMixingDepth, mTripletHistManagerMe, mMcParticleCleaner1, mMcParticleCleaner2, mMcParticleCleaner3, mCtrMe, mTcMe, mEventStride, mMcParticleHistManagerMe1, mMcParticleHistManagerMe2, mMcParticleHistManagerMe3, mColHistManagerMe);
          break;
        default:
          LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
      }
    }
  }

  /// minimum Q3 among triplets accepted in the last processSameEvent() call, or -1 if none were
  /// accepted -- used as the dN/deta trigger kinematic (see dndetaBuilder.h)
  [[nodiscard]] float getMinimumAcceptedQ3() const { return mTripletHistManagerSe.getMinimumAcceptedQ3(); }

 private:
  colhistmanager::CollisionHistManager<colhistmanager::PrefixSe> mColHistManagerSe;
  colhistmanager::CollisionHistManager<colhistmanager::PrefixMe> mColHistManagerMe;
  mcparticlehistmanager::McParticleHistManager<prefixMcParticle1> mMcParticleHistManagerSe1;
  mcparticlehistmanager::McParticleHistManager<prefixMcParticle2> mMcParticleHistManagerSe2;
  mcparticlehistmanager::McParticleHistManager<prefixMcParticle3> mMcParticleHistManagerSe3;
  mcparticlehistmanager::McParticleHistManager<prefixMcParticle1Me> mMcParticleHistManagerMe1;
  mcparticlehistmanager::McParticleHistManager<prefixMcParticle2Me> mMcParticleHistManagerMe2;
  mcparticlehistmanager::McParticleHistManager<prefixMcParticle3Me> mMcParticleHistManagerMe3;
  triplethistmanager::TripletHistManager<prefixSe, modes::Particle::kTrack, modes::Particle::kTrack, modes::Particle::kTrack> mTripletHistManagerSe;
  triplethistmanager::TripletHistManager<prefixMe, modes::Particle::kTrack, modes::Particle::kTrack, modes::Particle::kTrack> mTripletHistManagerMe;
  closetripletrejection::CloseTripletRejectionMcParticleMcParticleMcParticle<prefixCtr1Ctr2Se, prefixCtr2Ctr3Se, prefixCtr1Ctr3Se> mCtrSe;
  closetripletrejection::CloseTripletRejectionMcParticleMcParticleMcParticle<prefixCtr1Ctr2Me, prefixCtr2Ctr3Me, prefixCtr1Ctr3Me> mCtrMe;
  tripletcleaner::McParticleMcParticleMcParticleTripletCleaner<tripletcleaner::PrefixTripletCleanerMcParticleMcParticleMcParticleSe> mTcSe;
  tripletcleaner::McParticleMcParticleMcParticleTripletCleaner<tripletcleaner::PrefixTripletCleanerMcParticleMcParticleMcParticleMe> mTcMe;
  particlecleaner::ParticleCleaner mMcParticleCleaner1;
  particlecleaner::ParticleCleaner mMcParticleCleaner2;
  particlecleaner::ParticleCleaner mMcParticleCleaner3;
  triplethistmanager::MixingPolicy mMixingPolicy = triplethistmanager::MixingPolicy::kVtxMult;
  int mMixingDepth = 5;
  int mEventStride = 1;
  bool mParticle1Particle2Particle3AreSameSpecies = false;
  bool mParticle1Particle2AreSameSpecies = false;
  bool mMixIdenticalParticles = false;
  std::mt19937 mRng;
  std::uniform_int_distribution<> mDist;
};

} // namespace o2::analysis::femto::tripletbuilder

#endif // PWGCF_FEMTO_CORE_TRIPLETBUILDER_H_
