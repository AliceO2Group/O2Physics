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

/// \file tripletCleaner.h
/// \brief triplet cleaner class
/// \author anton.riedel@tum.de, TU München, anton.riedel@tum.de

#ifndef PWGCF_FEMTO_CORE_TRIPLETCLEANER_H_
#define PWGCF_FEMTO_CORE_TRIPLETCLEANER_H_

#include "PWGCF/Femto/Core/pairCleaner.h"
namespace o2::analysis::femto::tripletcleaner
{

constexpr char PrefixTripletCleanerTrackTrackTrackSe[] = "TrackTrackTrackCleaner/SE/";
constexpr char PrefixTripletCleanerTrackTrackTrackMe[] = "TrackTrackTrackCleaner/ME/";
constexpr char PrefixTripletCleanerTrackTrackV0Se[] = "TrackTrackV0Cleaner/SE/";
constexpr char PrefixTripletCleanerTrackTrackV0Me[] = "TrackTrackV0Cleaner/ME/";
constexpr char PrefixTripletCleanerTrackTrackCascadeSe[] = "TrackTrackCascadeCleaner/SE/";
constexpr char PrefixTripletCleanerTrackTrackCascadeMe[] = "TrackTrackCascadeCleaner/ME/";
constexpr char PrefixTripletCleanerTrackTrackSigma0Se[] = "TrackTrackSigma0Cleaner/SE/";
constexpr char PrefixTripletCleanerTrackTrackSigma0Me[] = "TrackTrackSigma0Cleaner/ME/";
constexpr char PrefixTripletCleanerMcParticleMcParticleMcParticleSe[] = "McParticleMcParticleMcParticleCleaner/SE/";
constexpr char PrefixTripletCleanerMcParticleMcParticleMcParticleMe[] = "McParticleMcParticleMcParticleCleaner/ME/";

template <auto& prefix>
class TrackTrackTrackTripletCleaner : public paircleaner::BasePairCleaner<prefix>
{
 public:
  TrackTrackTrackTripletCleaner() = default;
  ~TrackTrackTrackTripletCleaner() override = default;

  template <typename T1, typename T2, typename T3, typename T4>
  bool isCleanTriplet(T1 const& track1, T2 const& track2, T3 const& track3, T4 const& tripletHistManager) const
  {
    this->fillAll();
    bool isClean = this->isCleanParticlePair(track1, track2) &&
                   this->isCleanParticlePair(track2, track3) &&
                   this->isCleanParticlePair(track1, track3);
    if (!isClean) {
      this->fillBlocked(tripletHistManager.getKinematic(this->mKinematicVariable));
    }
    return isClean;
  }

  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename T6>
  bool isCleanTriplet(T1 const& track1, T2 const& track2, T3 const& track3, T4 const& mcParticles, T5 const& partonicMothers, T6 const& tripletHistManager) const
  {
    if (!this->isCleanTriplet(track1, track2, track3, tripletHistManager)) {
      return false;
    }
    // pair is clean
    // no check if we require common or non-common ancestry
    if (this->mMixPairsWithCommonAncestor) {
      return this->pairHasCommonAncestor(track1, track2, mcParticles, partonicMothers) &&
             this->pairHasCommonAncestor(track2, track3, mcParticles, partonicMothers) &&
             this->pairHasCommonAncestor(track1, track3, mcParticles, partonicMothers);
    }
    if (this->mMixPairsWithNonCommonAncestor) {
      return this->pairHasNonCommonAncestor(track1, track2, mcParticles, partonicMothers) &&
             this->pairHasNonCommonAncestor(track2, track3, mcParticles, partonicMothers) &&
             this->pairHasNonCommonAncestor(track1, track3, mcParticles, partonicMothers);
    }
    return true;
  }
};

template <auto& prefix>
class TrackTrackV0TripletCleaner : public paircleaner::BasePairCleaner<prefix>
{
 public:
  TrackTrackV0TripletCleaner() = default;
  ~TrackTrackV0TripletCleaner() override = default;

  template <typename T1, typename T2, typename T3, typename T4, typename T5>
  bool isCleanTriplet(T1 const& track1, T2 const& track2, T3 const& v0, T4 const& table, T5 const& tripletHistManager) const
  {
    this->fillAll();
    if constexpr (requires { v0.posDaughterId(); }) {
      // table is the daughter table
      bool isClean = this->isCleanParticlePair(track1, track2) &&
                     this->isCleanTrackDaughter(track1, v0.posDaughterId(), table) &&
                     this->isCleanTrackDaughter(track1, v0.negDaughterId(), table) &&
                     this->isCleanTrackDaughter(track2, v0.posDaughterId(), table) &&
                     this->isCleanTrackDaughter(track2, v0.negDaughterId(), table);
      if (!isClean) {
        this->fillBlocked(tripletHistManager.getKinematic(this->mKinematicVariable));
      }
      return isClean;
    } else {
      auto const& trackTable = table;
      auto posDaughter = trackTable.rawIteratorAt(v0.posDauId() - trackTable.offset());
      auto negDaughter = trackTable.rawIteratorAt(v0.negDauId() - trackTable.offset());
      bool isClean = this->isCleanParticlePair(track1, track2) &&
                     this->isCleanParticlePair(track1, posDaughter) &&
                     this->isCleanParticlePair(track1, negDaughter) &&
                     this->isCleanParticlePair(track2, posDaughter) &&
                     this->isCleanParticlePair(track2, negDaughter);
      if (!isClean) {
        this->fillBlocked(tripletHistManager.getKinematic(this->mKinematicVariable));
      }
      return isClean;
    }
  }

  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7>
  bool isCleanTriplet(T1 const& track1, T2 const& track2, T3 const& v0, T4 const& trackTable, T5 const& mcParticles, T6 const& partonicMothers, T7 const& tripletHistManager) const
  {
    if (!this->isCleanTriplet(track1, track2, v0, trackTable, tripletHistManager)) {
      return false;
    }
    // pair is clean
    // no check if we require common or non-common ancestry
    if (this->mMixPairsWithCommonAncestor) {
      return this->pairHasCommonAncestor(track1, track2, mcParticles, partonicMothers) &&
             this->pairHasCommonAncestor(track1, v0, mcParticles, partonicMothers) &&
             this->pairHasCommonAncestor(track2, v0, mcParticles, partonicMothers);
    }
    if (this->mMixPairsWithNonCommonAncestor) {
      return this->pairHasNonCommonAncestor(track1, track2, mcParticles, partonicMothers) &&
             this->pairHasNonCommonAncestor(track1, v0, mcParticles, partonicMothers) &&
             this->pairHasNonCommonAncestor(track2, v0, mcParticles, partonicMothers);
    }
    return true;
  }
};

template <auto& prefix>
class TrackTrackCascadeTripletCleaner : public paircleaner::BasePairCleaner<prefix>
{
 public:
  TrackTrackCascadeTripletCleaner() = default;
  ~TrackTrackCascadeTripletCleaner() override = default;

  template <typename T1, typename T2, typename T3, typename T4, typename T5>
  bool isCleanTriplet(T1 const& track1, T2 const& track2, T3 const& cascade, T4 const& table, T5 const& tripletHistManager) const
  {
    this->fillAll();
    if constexpr (requires { cascade.bachelorDaughterId(); }) {
      // table is the daughter table
      bool isClean = this->isCleanParticlePair(track1, track2);
      for (const auto& daughterId : {cascade.bachelorDaughterId(), cascade.posDaughterId(), cascade.negDaughterId()}) {
        isClean = isClean && this->isCleanTrackDaughter(track1, daughterId, table) && this->isCleanTrackDaughter(track2, daughterId, table);
      }
      if (!isClean) {
        this->fillBlocked(tripletHistManager.getKinematic(this->mKinematicVariable));
      }
      return isClean;
    } else {
      auto const& trackTable = table;
      auto bachelor = trackTable.rawIteratorAt(cascade.bachelorId() - trackTable.offset());
      auto posDaughter = trackTable.rawIteratorAt(cascade.posDauId() - trackTable.offset());
      auto negDaughter = trackTable.rawIteratorAt(cascade.negDauId() - trackTable.offset());
      bool isClean = this->isCleanParticlePair(track1, track2) &&
                     this->isCleanParticlePair(track1, posDaughter) &&
                     this->isCleanParticlePair(track1, negDaughter) &&
                     this->isCleanParticlePair(track1, bachelor) &&
                     this->isCleanParticlePair(track2, posDaughter) &&
                     this->isCleanParticlePair(track2, negDaughter) &&
                     this->isCleanParticlePair(track2, bachelor);
      if (!isClean) {
        this->fillBlocked(tripletHistManager.getKinematic(this->mKinematicVariable));
      }
      return isClean;
    }
  }

  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7>
  bool isCleanTriplet(T1 const& track1, T2 const& track2, T3 const& cascade, T4 const& trackTable, T5 const& mcParticles, T6 const& partonicMothers, T7 const& tripletHistManager) const
  {
    if (!this->isCleanTriplet(track1, track2, cascade, trackTable, tripletHistManager)) {
      return false;
    }
    // pair is clean
    // no check if we require common or non-common ancestry
    if (this->mMixPairsWithCommonAncestor) {
      return this->pairHasCommonAncestor(track1, track2, mcParticles, partonicMothers) &&
             this->pairHasCommonAncestor(track1, cascade, mcParticles, partonicMothers) &&
             this->pairHasCommonAncestor(track2, cascade, mcParticles, partonicMothers);
    }
    if (this->mMixPairsWithNonCommonAncestor) {
      return this->pairHasNonCommonAncestor(track1, track2, mcParticles, partonicMothers) &&
             this->pairHasNonCommonAncestor(track1, cascade, mcParticles, partonicMothers) &&
             this->pairHasNonCommonAncestor(track2, cascade, mcParticles, partonicMothers);
    }
    return true;
  }
};

template <auto& prefix>
class TrackTrackSigma0TripletCleaner : public paircleaner::BasePairCleaner<prefix>
{
 public:
  TrackTrackSigma0TripletCleaner() = default;
  ~TrackTrackSigma0TripletCleaner() override = default;

  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename T6>
  bool isCleanTriplet(T1 const& track1, T2 const& track2, T3 const& sigma0, T4 const& lambdaTable, T5 const& table, T6 const& tripletHistManager) const
  {
    this->fillAll();
    // the Lambda daughters are reached through the Lambda row of the Sigma0
    auto lambda = lambdaTable.rawIteratorAt(sigma0.lambdaId() - lambdaTable.offset());
    if constexpr (requires { lambda.posDaughterId(); }) {
      // table is the daughter table
      bool isClean = this->isCleanParticlePair(track1, track2) &&
                     this->isCleanTrackDaughter(track1, lambda.posDaughterId(), table) &&
                     this->isCleanTrackDaughter(track1, lambda.negDaughterId(), table) &&
                     this->isCleanTrackDaughter(track2, lambda.posDaughterId(), table) &&
                     this->isCleanTrackDaughter(track2, lambda.negDaughterId(), table);
      if (!isClean) {
        this->fillBlocked(tripletHistManager.getKinematic(this->mKinematicVariable));
      }
      return isClean;
    } else {
      auto const& trackTable = table;
      auto posDaughter = trackTable.rawIteratorAt(lambda.posDauId() - trackTable.offset());
      auto negDaughter = trackTable.rawIteratorAt(lambda.negDauId() - trackTable.offset());
      bool isClean = this->isCleanParticlePair(track1, track2) &&
                     this->isCleanParticlePair(track1, posDaughter) &&
                     this->isCleanParticlePair(track1, negDaughter) &&
                     this->isCleanParticlePair(track2, posDaughter) &&
                     this->isCleanParticlePair(track2, negDaughter);
      if (!isClean) {
        this->fillBlocked(tripletHistManager.getKinematic(this->mKinematicVariable));
      }
      return isClean;
    }
  }

  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8>
  bool isCleanTriplet(T1 const& track1, T2 const& track2, T3 const& sigma0, T4 const& lambdaTable, T5 const& trackTable, T6 const& mcParticles, T7 const& partonicMothers, T8 const& tripletHistManager) const
  {
    if (!this->isCleanTriplet(track1, track2, sigma0, lambdaTable, trackTable, tripletHistManager)) {
      return false;
    }
    // pair is clean
    // no check if we require common or non-common ancestry
    auto lambda = lambdaTable.rawIteratorAt(sigma0.lambdaId() - lambdaTable.offset());
    if constexpr (requires { lambda.posDaughterId(); }) {
      // daughters from the daughter table carry no mc labels: ancestry with the label of the Sigma0 itself
      if (this->mMixPairsWithCommonAncestor) {
        return this->pairHasCommonAncestor(track1, track2, mcParticles, partonicMothers) &&
               this->pairHasCommonAncestor(track1, sigma0, mcParticles, partonicMothers) &&
               this->pairHasCommonAncestor(track2, sigma0, mcParticles, partonicMothers);
      }
      if (this->mMixPairsWithNonCommonAncestor) {
        return this->pairHasNonCommonAncestor(track1, track2, mcParticles, partonicMothers) &&
               this->pairHasNonCommonAncestor(track1, sigma0, mcParticles, partonicMothers) &&
               this->pairHasNonCommonAncestor(track2, sigma0, mcParticles, partonicMothers);
      }
      return true;
    } else {
      auto posDaughter = trackTable.rawIteratorAt(lambda.posDauId() - trackTable.offset());
      auto negDaughter = trackTable.rawIteratorAt(lambda.negDauId() - trackTable.offset());
      if (this->mMixPairsWithCommonAncestor) {
        return this->pairHasCommonAncestor(track1, track2, mcParticles, partonicMothers) &&
               this->pairHasCommonAncestor(track1, posDaughter, mcParticles, partonicMothers) &&
               this->pairHasCommonAncestor(track1, negDaughter, mcParticles, partonicMothers) &&
               this->pairHasCommonAncestor(track2, posDaughter, mcParticles, partonicMothers) &&
               this->pairHasCommonAncestor(track2, negDaughter, mcParticles, partonicMothers);
      }
      if (this->mMixPairsWithNonCommonAncestor) {
        return this->pairHasNonCommonAncestor(track1, track2, mcParticles, partonicMothers) &&
               this->pairHasNonCommonAncestor(track1, posDaughter, mcParticles, partonicMothers) &&
               this->pairHasNonCommonAncestor(track1, negDaughter, mcParticles, partonicMothers) &&
               this->pairHasNonCommonAncestor(track2, posDaughter, mcParticles, partonicMothers) &&
               this->pairHasNonCommonAncestor(track2, negDaughter, mcParticles, partonicMothers);
      }
      return true;
    }
  }
};

// triplet of generated particles; there are no daughters to share, so only the
// (non-)common ancestry requirement can reject a triplet
template <auto& prefix>
class McParticleMcParticleMcParticleTripletCleaner : public paircleaner::BasePairCleaner<prefix>
{
 public:
  McParticleMcParticleMcParticleTripletCleaner() = default;
  ~McParticleMcParticleMcParticleTripletCleaner() override = default;

  template <typename T1, typename T2, typename T3, typename T4>
  bool isCleanTriplet(T1 const& particle1, T2 const& particle2, T3 const& particle3, T4 const& tripletHistManager) const
  {
    this->fillAll();
    bool isClean = this->isCleanParticlePair(particle1, particle2) &&
                   this->isCleanParticlePair(particle2, particle3) &&
                   this->isCleanParticlePair(particle1, particle3);
    if (!isClean) {
      this->fillBlocked(tripletHistManager.getKinematic(this->mKinematicVariable));
    }
    return isClean;
  }

  template <typename T1, typename T2, typename T3, typename T4, typename T5>
  bool isCleanTriplet(T1 const& particle1, T2 const& particle2, T3 const& particle3, T4 const& partonicMothers, T5 const& tripletHistManager) const
  {
    if (!this->isCleanTriplet(particle1, particle2, particle3, tripletHistManager)) {
      return false;
    }
    // triplet is clean
    // no check if we require common or non-common ancestry
    if (this->mMixPairsWithCommonAncestor) {
      return this->mcPairHasCommonAncestor(particle1, particle2, partonicMothers) &&
             this->mcPairHasCommonAncestor(particle2, particle3, partonicMothers) &&
             this->mcPairHasCommonAncestor(particle1, particle3, partonicMothers);
    }
    if (this->mMixPairsWithNonCommonAncestor) {
      return this->mcPairHasNonCommonAncestor(particle1, particle2, partonicMothers) &&
             this->mcPairHasNonCommonAncestor(particle2, particle3, partonicMothers) &&
             this->mcPairHasNonCommonAncestor(particle1, particle3, partonicMothers);
    }
    return true;
  }
};

} // namespace o2::analysis::femto::tripletcleaner

#endif // PWGCF_FEMTO_CORE_TRIPLETCLEANER_H_
