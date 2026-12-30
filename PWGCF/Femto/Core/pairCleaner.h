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

/// \file pairCleaner.h
/// \brief pair cleaner class
/// \author anton.riedel@tum.de, TU München, anton.riedel@tum.de

#ifndef PWGCF_FEMTO_CORE_PAIRCLEANER_H_
#define PWGCF_FEMTO_CORE_PAIRCLEANER_H_

#include "PWGCF/Femto/Core/histManager.h"
#include "PWGCF/Femto/Core/modes.h"

#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/Logger.h>

#include <TH1.h>

#include <array>
#include <cstdint>
#include <map>
#include <string>
#include <type_traits>
#include <vector>

namespace o2::analysis::femto::paircleaner
{

// enum for pair cleaner histograms
enum PairCleanerHist {
  // standard 1D
  kStats,
  kKinematic, // kinematic variable of the pair/triplet
  kPairCleanerHistLast
};

// bin indices (0-based fill values) for the kStats histogram
enum PairCleanerStatsBin {
  kAllAnalyzed = 0,
  kAllBlocked = 1,
  kPairCleanerStatsBinLast = 2,
};

struct ConfPairCleanerBinning : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("PairCleanerBinning");
  o2::framework::ConfigurableAxis kinematic{"kinematic", {{100, 0.f, 1.f}}, "kinematic"};
};

constexpr std::array<histmanager::HistInfo<PairCleanerHist>, kPairCleanerHistLast>
  HistTable = {
    {
      // 1D
      {kStats, o2::framework::HistType::kTH1F, "hStats", "Stats; ; Entries"},
      {kKinematic, o2::framework::HistType::kTH1F, "hKinematic", "Kinematic of blocked pairs; Kinematic variable (GeV/#it{c}); Entries"},
    }};

template <typename T>
auto makePairCleanerHistSpecMap(const T& confPairCleaner)
{
  return std::map<PairCleanerHist, std::vector<o2::framework::AxisSpec>>{
    {kKinematic, {confPairCleaner.kinematic}},
  };
};

inline constexpr char PrefixPairCleanerTrackTrackSe[] = "TrackTrackCleaner/SE/";
inline constexpr char PrefixPairCleanerTrackTrackMe[] = "TrackTrackCleaner/ME/";
inline constexpr char PrefixPairCleanerV0V0Se[] = "V0V0Cleaner/SE/";
inline constexpr char PrefixPairCleanerV0V0Me[] = "V0V0Cleaner/ME/";
inline constexpr char PrefixPairCleanerD0D0Se[] = "D0D0Cleaner/SE/";
inline constexpr char PrefixPairCleanerD0D0Me[] = "D0D0Cleaner/ME/";
inline constexpr char PrefixPairCleanerTrackV0Se[] = "TrackV0Cleaner/SE/";
inline constexpr char PrefixPairCleanerTrackV0Me[] = "TrackV0Cleaner/ME/";
inline constexpr char PrefixPairCleanerTrackSigma0Se[] = "TrackSigma0Cleaner/SE/";
inline constexpr char PrefixPairCleanerTrackSigma0Me[] = "TrackSigma0Cleaner/ME/";
inline constexpr char PrefixPairCleanerTrackD0Se[] = "TrackD0Cleaner/SE/";
inline constexpr char PrefixPairCleanerTrackD0Me[] = "TrackD0Cleaner/ME/";
inline constexpr char PrefixPairCleanerTrackLcSe[] = "TrackLcCleaner/SE/";
inline constexpr char PrefixPairCleanerTrackLcMe[] = "TrackLcCleaner/ME/";
inline constexpr char PrefixPairCleanerTrackResonanceSe[] = "TrackResonanceCleaner/SE/";
inline constexpr char PrefixPairCleanerTrackResonanceMe[] = "TrackResonanceCleaner/ME/";
inline constexpr char PrefixPairCleanerTrackTwoPhotonResonanceSe[] = "TrackTwoPhotonResonanceCleaner/SE/";
inline constexpr char PrefixPairCleanerTrackTwoPhotonResonanceMe[] = "TrackTwoPhotonResonanceCleaner/ME/";
inline constexpr char PrefixPairCleanerV0ResonanceSe[] = "V0ResonanceCleaner/SE/";
inline constexpr char PrefixPairCleanerV0ResonanceMe[] = "V0ResonanceCleaner/ME/";
inline constexpr char PrefixPairCleanerTrackKinkSe[] = "TrackKinkCleaner/SE/";
inline constexpr char PrefixPairCleanerTrackKinkMe[] = "TrackKinkCleaner/ME/";
inline constexpr char PrefixPairCleanerTrackCascadeSe[] = "TrackCascadeCleaner/SE/";
inline constexpr char PrefixPairCleanerTrackCascadeMe[] = "TrackCascadeCleaner/ME/";
inline constexpr char PrefixPairCleanerMcParticleMcParticleSe[] = "McParticleMcParticleCleaner/SE/";
inline constexpr char PrefixPairCleanerMcParticleMcParticleMe[] = "McParticleMcParticleCleaner/ME/";
inline constexpr char PrefixPairCleanerTrackTwoTrackTwoPhotonResonanceSe[] = "TrackTwoTrackTwoPhotonResonanceCleaner/SE/";
inline constexpr char PrefixPairCleanerTrackTwoTrackTwoPhotonResonanceMe[] = "TrackTwoTrackTwoPhotonResonanceCleaner/ME/";

template <auto& prefix>
class BasePairCleaner
{
 public:
  BasePairCleaner() = default;
  virtual ~BasePairCleaner() = default;

  // pairCuts is the pair/triplet histogram manager's own ConfPairCuts/ConfTripletCuts group, which
  // carries this cleaner's own kinematicVariable Configurable (independent from CPR's and from
  // whatever the pair/triplet histogram manager itself may be plotting elsewhere).
  template <modes::Mode mode, typename T1, typename T2>
  void init(o2::framework::HistogramRegistry* registry,
            T1 const& specs,
            T2 const& pairCuts) // pair cuts configurable is defined in pairHistManager.h
  {
    if constexpr (modes::isFlagSet(mode, modes::Mode::kMc)) {
      mMixPairsWithCommonAncestor = pairCuts.mixOnlyCommonAncestor.value;
      mMixPairsWithNonCommonAncestor = pairCuts.mixOnlyNonCommonAncestor.value;
      mUseMotherAsAncestor = pairCuts.useMotherAsAncestor.value;
      if (mMixPairsWithCommonAncestor && mMixPairsWithNonCommonAncestor) {
        LOG(fatal) << "Both mixing with common and non-common ancestor is activated. Breaking...";
      }
    }

    mHistogramRegistry = registry;
    int nStatBins = static_cast<int>(kPairCleanerStatsBinLast);
    const o2::framework::AxisSpec axisStats = {nStatBins, -0.5, nStatBins - 0.5};
    mHistogramRegistry->add(std::string(prefix) + getHistNameV2(kStats, HistTable), getHistDesc(kStats, HistTable), getHistType(kStats, HistTable), {axisStats});
    mHistogramRegistry->get<TH1>(HIST(prefix) + HIST(histmanager::getHistName(kStats, HistTable)))->GetXaxis()->SetBinLabel(1, "All analyzed reco pairs");
    mHistogramRegistry->get<TH1>(HIST(prefix) + HIST(histmanager::getHistName(kStats, HistTable)))->GetXaxis()->SetBinLabel(2, "All blocked reco pairs");
    mKinematicVariable = static_cast<modes::KinematicVariable>(pairCuts.kinematicVariable.value);
    std::string kinematicDesc = histmanager::replaceFirstAxisTitle(getHistDesc(kKinematic, HistTable), modes::kinematicVariableToAxisTitle(mKinematicVariable));
    mHistogramRegistry->add(std::string(prefix) + getHistNameV2(kKinematic, HistTable), kinematicDesc.c_str(), getHistType(kKinematic, HistTable), {specs.at(kKinematic)});
  }

 protected:
  template <typename T1, typename T2>
  bool isCleanParticlePair(T1 const& particle1, T2 const& particle2) const
  {
    return particle1.globalIndex() != particle2.globalIndex();
  }

  /// index in the track table of the track behind a daughter row (FDaughters), -1 if the daughter is not stored as a
  /// primary track
  template <typename T>
  static int64_t trackIdOfDaughter(int64_t daughterId, T const& daughterTable)
  {
    return daughterTable.rawIteratorAt(daughterId - daughterTable.offset()).trackId();
  }

  /// a primary track and a daughter of a composite particle are the same track if the daughter row points to the track
  template <typename T1, typename T2>
  bool isCleanTrackDaughter(T1 const& track, int64_t daughterId, T2 const& daughterTable) const
  {
    return trackIdOfDaughter(daughterId, daughterTable) != track.globalIndex();
  };

  // const: only mutates *mHistogramRegistry through the stored pointer, not the pointer itself,
  // so it can be called from the const isCleanPair() overloads below.
  void fillAll() const
  {
    mHistogramRegistry->fill(HIST(prefix) + HIST(getHistName(kStats, HistTable)), kAllAnalyzed);
  }

  void fillBlocked(float kinematic) const
  {
    mHistogramRegistry->fill(HIST(prefix) + HIST(getHistName(kStats, HistTable)), kAllBlocked);
    mHistogramRegistry->fill(HIST(prefix) + HIST(getHistName(kKinematic, HistTable)), kinematic);
  }

  // mc only
  // ancestry is checked either with the partonic mother or with the first ancestor (i.e. the direct mother), depending on mUseMotherAsAncestor
  template <typename T1, typename T2, typename T3>
  bool mcPairHasCommonAncestor(T1 const& particle1, T2 const& particle2, T3 const& mcParticles) const
  {
    if (mUseMotherAsAncestor) {
      return this->mcPairHasCommonMother(particle1, particle2);
    }
    return this->mcPairHasCommonPartonicMother(particle1, particle2, mcParticles);
  };

  template <typename T1, typename T2, typename T3>
  bool mcPairHasNonCommonAncestor(T1 const& particle1, T2 const& particle2, T3 const& mcParticles) const
  {
    if (mUseMotherAsAncestor) {
      // if one of the two particles has no associated mother, we cannot know if they have a common ancestor, so we break out with false
      if (!particle1.has_fMcMother() || !particle2.has_fMcMother()) {
        return false;
      }
      return !this->mcPairHasCommonMother(particle1, particle2);
    }
    // if one of the two particles has no associated partonic mother, we cannot know if they have a common ancestor, so we break out with false
    if (!particle1.has_fMcPartMoth() || !particle2.has_fMcPartMoth()) {
      return false;
    }
    return !this->mcPairHasCommonPartonicMother(particle1, particle2, mcParticles);
  };

  // reco + mc
  template <typename T1, typename T2, typename T3>
  bool pairHasCommonAncestor(T1 const& particle1, T2 const& particle2, T3 const& mcParticles) const
  {
    // if one of the two particles has no associated mc particle, we cannot know if they have a common ancestor, so we break out with false
    if (!particle1.has_fMcParticle() || !particle2.has_fMcParticle()) {
      return false;
    }
    auto mcParticle1 = particle1.template fMcParticle_as<T3>();
    auto mcParticle2 = particle2.template fMcParticle_as<T3>();
    return this->mcPairHasCommonAncestor(mcParticle1, mcParticle2, mcParticles);
  };

  template <typename T1, typename T2, typename T3>
  bool pairHasNonCommonAncestor(T1 const& particle1, T2 const& particle2, T3 const& mcParticles) const
  {
    // if one of the two particles has no associated mc particle, we cannot know if they have a common ancestor, so we break out with false
    if (!particle1.has_fMcParticle() || !particle2.has_fMcParticle()) {
      return false;
    }
    auto mcParticle1 = particle1.template fMcParticle_as<T3>();
    auto mcParticle2 = particle2.template fMcParticle_as<T3>();
    return this->mcPairHasNonCommonAncestor(mcParticle1, mcParticle2, mcParticles);
  };

  bool mMixPairsWithCommonAncestor = false;
  bool mMixPairsWithNonCommonAncestor = false;
  modes::KinematicVariable mKinematicVariable = modes::KinematicVariable::kKstar;

 private:
  // require both particles to originate from the same partonic mother
  template <typename T1, typename T2, typename T3>
  bool mcPairHasCommonPartonicMother(T1 const& particle1, T2 const& particle2, T3 const& /*mcParticles*/) const
  {
    // if one of the two particles has no associated partonic mother, we cannot know if they have a common ancestor, so we break out with false
    if (!particle1.has_fMcPartMoth() || !particle2.has_fMcPartMoth()) {
      return false;
    }

    // get partonic mothers
    auto partonicMother1 = particle1.template fMcPartMoth_as<T3>();
    auto partonicMother2 = particle2.template fMcPartMoth_as<T3>();

    return partonicMother1.globalIndex() == partonicMother2.globalIndex();
  };

  // require both particles to have the same first ancestor, i.e. the same direct mother
  // the mother is a row of FMcParticles and there is exactly one row per generated particle, so comparing the indices is sufficient
  template <typename T1, typename T2>
  bool mcPairHasCommonMother(T1 const& particle1, T2 const& particle2) const
  {
    // if one of the two particles has no associated mother, we cannot know if they have a common ancestor, so we break out with false
    if (!particle1.has_fMcMother() || !particle2.has_fMcMother()) {
      return false;
    }

    return particle1.fMcMotherId() == particle2.fMcMotherId();
  };

  o2::framework::HistogramRegistry* mHistogramRegistry = nullptr;
  bool mUseMotherAsAncestor = false;
};

template <auto& prefix>
class TrackTrackPairCleaner : public BasePairCleaner<prefix>
{
 public:
  TrackTrackPairCleaner() = default;

  // plain tracks have no daughters to resolve, so no track table is needed here (unlike
  // V0V0/TrackV0/TrackKink/TrackCascade/TrackLc below, which do resolve daughters from one)
  template <typename T1, typename T2, typename T3>
  bool isCleanPair(T1 const& track1, T2 const& track2, T3 const& pairHistManager) const
  {
    this->fillAll();
    bool isClean = this->isCleanParticlePair(track1, track2);
    if (!isClean) {
      this->fillBlocked(pairHistManager.getKinematic(this->mKinematicVariable));
    }
    return isClean;
  }

  template <typename T1, typename T2, typename T3, typename T4>
  bool isCleanPair(T1 const& track1, T2 const& track2, T3 const& mcParticles, T4 const& pairHistManager) const
  {
    if (!this->isCleanPair(track1, track2, pairHistManager)) {
      return false;
    }
    // pair is clean
    // no check if we require common or non-common ancestry
    if (this->mMixPairsWithCommonAncestor) {
      return this->pairHasCommonAncestor(track1, track2, mcParticles);
    }
    if (this->mMixPairsWithNonCommonAncestor) {
      return this->pairHasNonCommonAncestor(track1, track2, mcParticles);
    }
    return true;
  }
};

template <auto& prefix>
class V0V0PairCleaner : public BasePairCleaner<prefix> // also works for particles decaying into a positive and negative daughter, like resonances
{
 public:
  V0V0PairCleaner() = default;

  template <typename T1, typename T2, typename T3, typename T4>
  bool isCleanPair(T1 const& v01, T2 const& v02, T3 const& table, T4 const& pairHistManager) const
  {
    this->fillAll();
    if constexpr (requires { v01.posDaughterId(); v02.posDaughterId(); }) {
      // daughters from the daughter table: each track has a single row, so the same row means the same track
      bool isClean = false;
      if constexpr (std::is_same_v<std::decay_t<T1>, std::decay_t<T2>>) {
        isClean = this->isCleanPairOneTable(v01, v02);
      } else {
        isClean = this->isCleanPairTwoTables(v01, v02);
      }
      if (!isClean) {
        this->fillBlocked(pairHistManager.getKinematic(this->mKinematicVariable));
      }
      return isClean;
    } else if constexpr (requires { v01.posDaughterId(); v02.posDauId(); }) {
      // V0 (daughters in the daughter table, table) and a particle decaying at the primary vertex (daughters in the track
      // table): compare the track index of the V0 daughters (-1 if not stored as track) with the daughter tracks
      const int64_t posTrack1 = this->trackIdOfDaughter(v01.posDaughterId(), table);
      const int64_t negTrack1 = this->trackIdOfDaughter(v01.negDaughterId(), table);
      bool isClean = posTrack1 != v02.posDauId() && posTrack1 != v02.negDauId() &&
                     negTrack1 != v02.posDauId() && negTrack1 != v02.negDauId();
      if (!isClean) {
        this->fillBlocked(pairHistManager.getKinematic(this->mKinematicVariable));
      }
      return isClean;
    } else {
      auto const& trackTable = table;
      auto posDaughter1 = trackTable.rawIteratorAt(v01.posDauId() - trackTable.offset());
      auto negDaughter1 = trackTable.rawIteratorAt(v01.negDauId() - trackTable.offset());
      auto posDaughter2 = trackTable.rawIteratorAt(v02.posDauId() - trackTable.offset());
      auto negDaughter2 = trackTable.rawIteratorAt(v02.negDauId() - trackTable.offset());
      // both candidates from one table (e.g. rho0-rho0) are also compared by row, candidates from two tables only by their daughters
      bool isClean = this->isCleanParticlePair(posDaughter1, posDaughter2) && this->isCleanParticlePair(negDaughter1, negDaughter2) &&
                     this->isCleanParticlePair(posDaughter1, negDaughter2) && this->isCleanParticlePair(negDaughter1, posDaughter2);
      if constexpr (std::is_same_v<std::decay_t<T1>, std::decay_t<T2>>) {
        isClean = isClean && this->isCleanParticlePair(v01, v02);
      }
      if (!isClean) {
        this->fillBlocked(pairHistManager.getKinematic(this->mKinematicVariable));
      }
      return isClean;
    }
  }

  template <typename T1, typename T2, typename T3, typename T4, typename T5>
  bool isCleanPair(T1 const& v01, T2 const& v02, T3 const& trackTable, T4 const& mcParticles, T5 const& pairHistManager) const
  {
    if (!this->isCleanPair(v01, v02, trackTable, pairHistManager)) {
      return false;
    }
    // pair is clean
    // no check if we require common or non-common ancestry
    if (this->mMixPairsWithCommonAncestor) {
      return this->pairHasCommonAncestor(v01, v02, mcParticles);
    }
    if (this->mMixPairsWithNonCommonAncestor) {
      return this->pairHasNonCommonAncestor(v01, v02, mcParticles);
    }
    return true;
  }

 private:
  /// both candidates are rows of one table (Lambda-Lambda, K0short-K0short): the same row is the same candidate, and
  /// two candidates sharing a daughter row share the track
  template <typename T>
  bool isCleanPairOneTable(T const& v01, T const& v02) const
  {
    return this->isCleanParticlePair(v01, v02) && haveNoCommonDaughter(v01, v02);
  }

  /// the candidates are rows of two tables (Lambda-K0short): their rows can not be compared, only their daughter rows
  template <typename T1, typename T2>
  bool isCleanPairTwoTables(T1 const& v01, T2 const& v02) const
  {
    return haveNoCommonDaughter(v01, v02);
  }

  template <typename T1, typename T2>
  static bool haveNoCommonDaughter(T1 const& v01, T2 const& v02)
  {
    return v01.posDaughterId() != v02.posDaughterId() && v01.negDaughterId() != v02.negDaughterId() &&
           v01.posDaughterId() != v02.negDaughterId() && v01.negDaughterId() != v02.posDaughterId();
  }
};

template <auto& prefix>
class TrackV0PairCleaner : public BasePairCleaner<prefix> // also works for particles decaying into a positive and negative daughter, like resonances
{
 public:
  TrackV0PairCleaner() = default;

  template <typename T1, typename T2, typename T3, typename T4>
  bool isCleanPair(T1 const& track, T2 const& v0, T3 const& table, T4 const& pairHistManager) const
  {
    this->fillAll();
    if constexpr (requires { v0.posDaughterId(); }) {
      // table is the daughter table
      bool isClean = this->isCleanTrackDaughter(track, v0.posDaughterId(), table) && this->isCleanTrackDaughter(track, v0.negDaughterId(), table);
      if (!isClean) {
        this->fillBlocked(pairHistManager.getKinematic(this->mKinematicVariable));
      }
      return isClean;
    } else {
      auto const& trackTable = table;
      auto posDaughter = trackTable.rawIteratorAt(v0.posDauId() - trackTable.offset());
      auto negDaughter = trackTable.rawIteratorAt(v0.negDauId() - trackTable.offset());
      bool isClean = this->isCleanParticlePair(posDaughter, track) && this->isCleanParticlePair(negDaughter, track);
      if (!isClean) {
        this->fillBlocked(pairHistManager.getKinematic(this->mKinematicVariable));
      }
      return isClean;
    }
  }

  template <typename T1, typename T2, typename T3, typename T4, typename T5>
  bool isCleanPair(T1 const& track1, T2 const& v0, T3 const& trackTable, T4 const& mcParticles, T5 const& pairHistManager) const
  {
    if (!this->isCleanPair(track1, v0, trackTable, pairHistManager)) {
      return false;
    }
    // pair is clean
    // now check if we require common or non-common ancestry
    if (this->mMixPairsWithCommonAncestor) {
      return this->pairHasCommonAncestor(track1, v0, mcParticles);
    }
    if (this->mMixPairsWithNonCommonAncestor) {
      return this->pairHasNonCommonAncestor(track1, v0, mcParticles);
    }
    return true;
  }
};

/// Sigma0 -> Lambda gamma: the Lambda daughters are reached through the Lambda row of the Sigma0
template <auto& prefix>
class TrackSigma0PairCleaner : public TrackV0PairCleaner<prefix>
{
 public:
  TrackSigma0PairCleaner() = default;

  template <typename T1, typename T2, typename T3, typename T4, typename T5>
  bool isCleanPair(T1 const& track, T2 const& sigma0, T3 const& lambdaTable, T4 const& table, T5 const& pairHistManager) const
  {
    // table: daughter table if the Lambdas are joined with their decay table, track table otherwise
    auto lambda = lambdaTable.rawIteratorAt(sigma0.lambdaId() - lambdaTable.offset());
    return TrackV0PairCleaner<prefix>::isCleanPair(track, lambda, table, pairHistManager);
  }

  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename T6>
  bool isCleanPair(T1 const& track, T2 const& sigma0, T3 const& lambdaTable, T4 const& trackTable, T5 const& mcParticles, T6 const& pairHistManager) const
  {
    if (!this->isCleanPair(track, sigma0, lambdaTable, trackTable, pairHistManager)) {
      return false;
    }
    // ancestry with the label of the Sigma0 itself
    if (this->mMixPairsWithCommonAncestor) {
      return this->pairHasCommonAncestor(track, sigma0, mcParticles);
    }
    if (this->mMixPairsWithNonCommonAncestor) {
      return this->pairHasNonCommonAncestor(track, sigma0, mcParticles);
    }
    return true;
  }
};

template <auto& prefix>
class TrackKinkPairCleaner : public BasePairCleaner<prefix>
{
 public:
  TrackKinkPairCleaner() = default;

  template <typename T1, typename T2, typename T3, typename T4>
  bool isCleanPair(T1 const& track, T2 const& kink, T3 const& table, T4 const& pairHistManager) const
  {
    this->fillAll();
    if constexpr (requires { kink.chaDaughterId(); }) {
      // table is the daughter table
      bool isClean = this->isCleanTrackDaughter(track, kink.chaDaughterId(), table);
      if (!isClean) {
        this->fillBlocked(pairHistManager.getKinematic(this->mKinematicVariable));
      }
      return isClean;
    } else {
      auto const& trackTable = table;
      auto chaDaughter = trackTable.rawIteratorAt(kink.chaDauId() - trackTable.offset());
      bool isClean = this->isCleanParticlePair(chaDaughter, track);
      if (!isClean) {
        this->fillBlocked(pairHistManager.getKinematic(this->mKinematicVariable));
      }
      return isClean;
    }
  }

  template <typename T1, typename T2, typename T3, typename T4, typename T5>
  bool isCleanPair(T1 const& track1, T2 const& kink, T3 const& trackTable, T4 const& mcParticles, T5 const& pairHistManager) const
  {
    if (!this->isCleanPair(track1, kink, trackTable, pairHistManager)) {
      return false;
    }
    // pair is clean
    // now check if we require common or non-common ancestry
    if (this->mMixPairsWithCommonAncestor) {
      return this->pairHasCommonAncestor(track1, kink, mcParticles);
    }
    if (this->mMixPairsWithNonCommonAncestor) {
      return this->pairHasNonCommonAncestor(track1, kink, mcParticles);
    }
    return true;
  }
};

template <auto& prefix>
class TrackCascadePairCleaner : public BasePairCleaner<prefix>
{
 public:
  TrackCascadePairCleaner() = default;

  template <typename T1, typename T2, typename T3, typename T4>
  bool isCleanPair(T1 const& track, T2 const& cascade, T3 const& table, T4 const& pairHistManager) const
  {
    this->fillAll();
    if constexpr (requires { cascade.bachelorDaughterId(); }) {
      // table is the daughter table
      bool isClean = this->isCleanTrackDaughter(track, cascade.bachelorDaughterId(), table) &&
                     this->isCleanTrackDaughter(track, cascade.posDaughterId(), table) &&
                     this->isCleanTrackDaughter(track, cascade.negDaughterId(), table);
      if (!isClean) {
        this->fillBlocked(pairHistManager.getKinematic(this->mKinematicVariable));
      }
      return isClean;
    } else {
      auto const& trackTable = table;
      auto bachelor = trackTable.rawIteratorAt(cascade.bachelorId() - trackTable.offset());
      auto posDaughter = trackTable.rawIteratorAt(cascade.posDauId() - trackTable.offset());
      auto negDaughter = trackTable.rawIteratorAt(cascade.negDauId() - trackTable.offset());
      bool isClean = this->isCleanParticlePair(bachelor, track) && this->isCleanParticlePair(posDaughter, track) && this->isCleanParticlePair(negDaughter, track);
      if (!isClean) {
        this->fillBlocked(pairHistManager.getKinematic(this->mKinematicVariable));
      }
      return isClean;
    }
  }

  template <typename T1, typename T2, typename T3, typename T4, typename T5>
  bool isCleanPair(T1 const& track1, T2 const& cascade, T3 const& trackTable, T4 const& mcParticles, T5 const& pairHistManager) const
  {
    if (!this->isCleanPair(track1, cascade, trackTable, pairHistManager)) {
      return false;
    }
    // pair is clean
    // now check if we require common or non-common ancestry
    if (this->mMixPairsWithCommonAncestor) {
      return this->pairHasCommonAncestor(track1, cascade, mcParticles);
    }
    if (this->mMixPairsWithNonCommonAncestor) {
      return this->pairHasNonCommonAncestor(track1, cascade, mcParticles);
    }
    return true;
  }
};

template <auto& prefix>
class TrackLcPairCleaner : public BasePairCleaner<prefix>
{
 public:
  TrackLcPairCleaner() = default;

  /// daughterTable: FDaughters, the Lc decay table points to the rows of its prongs
  template <typename T1, typename T2, typename T3, typename T4>
  bool isCleanPair(T1 const& track, T2 const& lc, T3 const& daughterTable, T4 const& pairHistManager) const
  {
    this->fillAll();
    bool isClean = this->isCleanTrackDaughter(track, lc.protonDaughterId(), daughterTable) &&
                   this->isCleanTrackDaughter(track, lc.kaonDaughterId(), daughterTable) &&
                   this->isCleanTrackDaughter(track, lc.pionDaughterId(), daughterTable);
    if (!isClean) {
      this->fillBlocked(pairHistManager.getKinematic(this->mKinematicVariable));
    }
    return isClean;
  }

  template <typename T1, typename T2, typename T3, typename T4, typename T5>
  bool isCleanPair(T1 const& track1, T2 const& lc, T3 const& daughterTable, T4 const& mcParticles, T5 const& pairHistManager) const
  {
    if (!this->isCleanPair(track1, lc, daughterTable, pairHistManager)) {
      return false;
    }
    // pair is clean
    // now check if we require common or non-common ancestry
    if (this->mMixPairsWithCommonAncestor) {
      return this->pairHasCommonAncestor(track1, lc, mcParticles);
    }
    if (this->mMixPairsWithNonCommonAncestor) {
      return this->pairHasNonCommonAncestor(track1, lc, mcParticles);
    }
    return true;
  }
};

template <auto& prefix>
class McParticleMcParticlePairCleaner : public BasePairCleaner<prefix>
{
 public:
  McParticleMcParticlePairCleaner() = default;

  template <typename T1, typename T2, typename T3>
  bool isCleanPair(T1 const& particle1, T2 const& particle2, T3 const& pairHistManager) const
  {
    this->fillAll();
    bool isClean = this->isCleanParticlePair(particle1, particle2);
    if (!isClean) {
      this->fillBlocked(pairHistManager.getKinematic(this->mKinematicVariable));
    }
    return isClean;
  }

  template <typename T1, typename T2, typename T3, typename T4>
  bool isCleanPair(T1 const& particle1, T2 const& particle2, T3 const& mcParticles, T4 const& pairHistManager) const
  {
    if (!this->isCleanPair(particle1, particle2, pairHistManager)) {
      return false;
    }
    // pair is clean
    // no check if we require common or non-common ancestry
    if (this->mMixPairsWithCommonAncestor) {
      return this->mcPairHasCommonAncestor(particle1, particle2, mcParticles);
    }
    if (this->mMixPairsWithNonCommonAncestor) {
      return this->mcPairHasNonCommonAncestor(particle1, particle2, mcParticles);
    }
    return true;
  }
};

} // namespace o2::analysis::femto::paircleaner

#endif // PWGCF_FEMTO_CORE_PAIRCLEANER_H_
