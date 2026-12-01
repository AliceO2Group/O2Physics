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

/// \file pairProcessHelpers.h
/// \brief process functions used in pair tasks
/// \author anton.riedel@tum.de, TU München, anton.riedel@tum.de

#ifndef PWGCF_FEMTO_CORE_PAIRPROCESSHELPERS_H_
#define PWGCF_FEMTO_CORE_PAIRPROCESSHELPERS_H_

#include "PWGCF/Femto/Core/femtoUtils.h"
#include "PWGCF/Femto/Core/modes.h"
#include "PWGCF/Femto/DataModel/FemtoTables.h"

#include <Framework/ASoAHelpers.h>
#include <Framework/Logger.h>

#include <cstdint>
#include <optional>
#include <tuple>

namespace o2::analysis::femto::pairprocesshelpers
{
// NOTE: all processSameEvent helpers return true if at least one pair in the event passed
//       the pair cleaner, the close pair rejection and the pair cuts (e.g. kstarMax).
//       This allows to use them as a pair trigger.
//

enum PairOrder : uint8_t {
  kOrder12,
  kOrder21
};

// process same event for identical particles
template <modes::Mode mode,
          typename T1,
          typename T3,
          typename T4,
          typename T5,
          typename T6,
          typename T7,
          typename T8,
          typename TPairExtra = std::tuple<>,
          typename TCleanerExtra = std::tuple<>,
          typename TCprExtra = std::tuple<>,
          typename TFillExtra = std::tuple<>>
bool processSameEvent(T1 const& SliceParticle,
                      T3 const& Collision,
                      T4& ParticleHistManager,
                      T5& PairHistManager,
                      T6& CprManager,
                      T7& PcManager,
                      PairOrder pairOrder,
                      T8& ColHistManager,
                      TPairExtra const& pairExtras = {},
                      TCleanerExtra const& cleanerExtras = {},
                      TCprExtra const& cprExtras = {},
                      TFillExtra const& fillExtras = {}) // extra tables for filling daughter particles usually
{
  PairHistManager.resetTrackedParticlesPerEvent();
  bool foundPair = false;
  for (auto const& [p1, p2] : o2::soa::combinations(o2::soa::CombinationsStrictlyUpperIndexPolicy(SliceParticle, SliceParticle))) {
    // Randomize pair order if enabled, then compute the kinematic (kstar) for this pair
    switch (pairOrder) {
      case kOrder12:
        std::apply([&](auto const&... extra) { PairHistManager.setPair(p1, p2, extra..., Collision); }, pairExtras);
        break;
      case kOrder21:
        std::apply([&](auto const&... extra) { PairHistManager.setPair(p2, p1, extra..., Collision); }, pairExtras);
        break;
      default:
        std::apply([&](auto const&... extra) { PairHistManager.setPair(p1, p2, extra..., Collision); }, pairExtras);
    }
    // check if pair is clean
    if (!std::apply([&](auto const&... extra) { return PcManager.isCleanPair(p1, p2, extra..., PairHistManager); }, cleanerExtras)) {
      continue;
    }
    // check if pair is close; fills deta-dphi/kinematic histograms internally
    if (std::apply([&](auto const&... extra) { return CprManager.isClosePair(p1, p2, extra..., PairHistManager); }, cprExtras)) {
      continue;
    }
    // if pair cuts are configured check them before filling
    if (PairHistManager.checkPairCuts()) {
      PairHistManager.template fill<mode>();
      PairHistManager.trackParticlesPerEvent(p1, p2);
      foundPair = true;
    }
  }
  // Single-particle and collision histograms only get filled for events that actually contributed
  // at least one accepted pair -- same acceptance as the mixed-event side
  if (foundPair) {
    ColHistManager.template fill<mode>(Collision);
    for (auto const& part : SliceParticle) {
      utils::fillParticleHist<mode>(ParticleHistManager, part, fillExtras);
    }
  }
  PairHistManager.fillMixingQaSe();
  return foundPair;
}

// process same event for identical particles with mc information
template <modes::Mode mode,
          typename T1,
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
          typename TPairExtra = std::tuple<>,
          typename TCleanerExtra = std::tuple<>,
          typename TCprExtra = std::tuple<>,
          typename TFillExtra = std::tuple<>>
bool processSameEvent(T1 const& SliceParticle,
                      T3 const& mcParticles,
                      T4 const& mcMothers,
                      T5 const& mcPartonicMothers,
                      T6 const& Collision,
                      T7 const& mcCollisions,
                      T8& ParticleHistManager,
                      T9& PairHistManager,
                      T10& ParticleCleaner,
                      T11& CprManager,
                      T12& PcManager,
                      PairOrder pairOrder,
                      T13& ColHistManager,
                      TPairExtra const& pairExtras = {},
                      TCleanerExtra const& cleanerExtras = {},
                      TCprExtra const& cprExtras = {},
                      TFillExtra const& fillExtras = {})
{
  PairHistManager.resetTrackedParticlesPerEvent();
  bool foundPair = false;
  for (auto const& [p1, p2] : o2::soa::combinations(o2::soa::CombinationsStrictlyUpperIndexPolicy(SliceParticle, SliceParticle))) {
    // check if particles are clean
    if (!ParticleCleaner.isClean(p1, mcParticles, mcMothers, mcPartonicMothers) ||
        !ParticleCleaner.isClean(p2, mcParticles, mcMothers, mcPartonicMothers)) {
      continue;
    }
    // Randomize pair order if enabled, then compute the kinematic (kstar) for this pair
    switch (pairOrder) {
      case kOrder12:
        std::apply([&](auto const&... extra) { PairHistManager.setPairMc(p1, p2, extra..., mcParticles, Collision, mcCollisions); }, pairExtras);
        break;
      case kOrder21:
        std::apply([&](auto const&... extra) { PairHistManager.setPairMc(p2, p1, extra..., mcParticles, Collision, mcCollisions); }, pairExtras);
        break;
      default:
        std::apply([&](auto const&... extra) { PairHistManager.setPairMc(p1, p2, extra..., mcParticles, Collision, mcCollisions); }, pairExtras);
    }
    // check if pair is clean
    if (!std::apply([&](auto const&... extra) { return PcManager.isCleanPair(p1, p2, extra..., mcParticles, mcPartonicMothers, PairHistManager); }, cleanerExtras)) {
      continue;
    }
    // check if pair is close; fills deta-dphi/kinematic histograms internally
    if (std::apply([&](auto const&... extra) { return CprManager.isClosePair(p1, p2, extra..., PairHistManager); }, cprExtras)) {
      continue;
    }
    // if pair cuts are configured check them before filling
    if (PairHistManager.checkPairCuts()) {
      PairHistManager.template fill<mode>();
      PairHistManager.trackParticlesPerEvent(p1, p2);
      foundPair = true;
    }
  }
  // Single-particle and collision histograms only get filled for events that actually contributed
  // at least one accepted pair
  if (foundPair) {
    ColHistManager.template fill<mode>(Collision, mcCollisions);
    for (auto const& part : SliceParticle) {
      if (!ParticleCleaner.isClean(part, mcParticles, mcMothers, mcPartonicMothers)) {
        continue;
      }
      utils::fillParticleHist<mode>(ParticleHistManager, part, std::tuple_cat(fillExtras, std::tie(Collision, mcParticles, mcMothers, mcPartonicMothers)));
    }
  }
  PairHistManager.fillMixingQaSe();
  return foundPair;
}

// process same event for non-identical particles
template <modes::Mode mode,
          typename T1,
          typename T2,
          typename T4,
          typename T5,
          typename T6,
          typename T7,
          typename T8,
          typename T9,
          typename T10,
          typename TPairExtra = std::tuple<>,
          typename TCleanerExtra = std::tuple<>,
          typename TCprExtra = std::tuple<>,
          typename TFillExtra1 = std::tuple<>,
          typename TFillExtra2 = std::tuple<>>
bool processSameEvent(T1 const& SliceParticle1,
                      T2 const& SliceParticle2,
                      T4 const& Collision,
                      T5& ParticleHistManager1,
                      T6& ParticleHistManager2,
                      T7& PairHistManager,
                      T8& CprManager,
                      T9& PcManager,
                      T10& ColHistManager,
                      TPairExtra const& pairExtras = {},
                      TCleanerExtra const& cleanerExtras = {},
                      TCprExtra const& cprExtras = {},
                      TFillExtra1 const& fillExtras1 = {},
                      TFillExtra2 const& fillExtras2 = {})
{
  PairHistManager.resetTrackedParticlesPerEvent();
  bool foundPair = false;
  for (auto const& [p1, p2] : o2::soa::combinations(o2::soa::CombinationsFullIndexPolicy(SliceParticle1, SliceParticle2))) {
    // compute the kinematic (kstar) for this pair
    std::apply([&](auto const&... extra) { PairHistManager.setPair(p1, p2, extra..., Collision); }, pairExtras);
    // pair cleaning
    if (!std::apply([&](auto const&... extra) { return PcManager.isCleanPair(p1, p2, extra..., PairHistManager); }, cleanerExtras)) {
      continue;
    }
    // Close pair rejection; fills deta-dphi/kinematic histograms internally
    if (std::apply([&](auto const&... extra) { return CprManager.isClosePair(p1, p2, extra..., PairHistManager); }, cprExtras)) {
      continue;
    }
    if (PairHistManager.checkPairCuts()) {
      PairHistManager.template fill<mode>();
      PairHistManager.trackParticlesPerEvent(p1, p2);
      foundPair = true;
    }
  }
  // Single-particle and collision histograms only get filled for events that actually contributed
  // at least one accepted pair -- same acceptance as the mixed-event side
  if (foundPair) {
    ColHistManager.template fill<mode>(Collision);
    for (auto const& part : SliceParticle1) {
      utils::fillParticleHist<mode>(ParticleHistManager1, part, fillExtras1);
    }
    for (auto const& part : SliceParticle2) {
      utils::fillParticleHist<mode>(ParticleHistManager2, part, fillExtras2);
    }
  }
  PairHistManager.fillMixingQaSe();
  return foundPair;
}

// process same event for non-identical particles with mc information
template <modes::Mode mode,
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
          typename TPairExtra = std::tuple<>,
          typename TCleanerExtra = std::tuple<>,
          typename TCprExtra = std::tuple<>,
          typename TFillExtra1 = std::tuple<>,
          typename TFillExtra2 = std::tuple<>>
bool processSameEvent(T1 const& SliceParticle1,
                      T2 const& SliceParticle2,
                      T3 const& mcParticles,
                      T4 const& mcMothers,
                      T5 const& mcPartonicMothers,
                      T6 const& Collision,
                      T7 const& mcCollisions,
                      T8& ParticleHistManager1,
                      T9& ParticleHistManager2,
                      T10& PairHistManager,
                      T11& ParticleCleaner1,
                      T12& ParticleCleaner2,
                      T13& CprManager,
                      T14& PcManager,
                      T15& ColHistManager,
                      TPairExtra const& pairExtras = {},
                      TCleanerExtra const& cleanerExtras = {},
                      TCprExtra const& cprExtras = {},
                      TFillExtra1 const& fillExtras1 = {},
                      TFillExtra2 const& fillExtras2 = {})
{
  PairHistManager.resetTrackedParticlesPerEvent();
  bool foundPair = false;
  for (auto const& [p1, p2] : o2::soa::combinations(o2::soa::CombinationsFullIndexPolicy(SliceParticle1, SliceParticle2))) {
    // check if particles are clean
    if (!ParticleCleaner1.isClean(p1, mcParticles, mcMothers, mcPartonicMothers) ||
        !ParticleCleaner2.isClean(p2, mcParticles, mcMothers, mcPartonicMothers)) {
      continue;
    }
    // compute the kinematic (kstar) for this pair
    std::apply([&](auto const&... extra) { PairHistManager.setPairMc(p1, p2, extra..., mcParticles, Collision, mcCollisions); }, pairExtras);
    // pair cleaning
    if (!std::apply([&](auto const&... extra) { return PcManager.isCleanPair(p1, p2, extra..., mcParticles, mcPartonicMothers, PairHistManager); }, cleanerExtras)) {
      continue;
    }
    // Close pair rejection; fills deta-dphi/kinematic histograms internally
    if (std::apply([&](auto const&... extra) { return CprManager.isClosePair(p1, p2, extra..., PairHistManager); }, cprExtras)) {
      continue;
    }
    if (PairHistManager.checkPairCuts()) {
      PairHistManager.template fill<mode>();
      PairHistManager.trackParticlesPerEvent(p1, p2);
      foundPair = true;
    }
  }
  // Single-particle and collision histograms only get filled for events that actually contributed
  // at least one accepted pair -- same acceptance as the mixed-event side
  if (foundPair) {
    ColHistManager.template fill<mode>(Collision, mcCollisions);
    for (auto const& part : SliceParticle1) {
      if (!ParticleCleaner1.isClean(part, mcParticles, mcMothers, mcPartonicMothers)) {
        continue;
      }
      utils::fillParticleHist<mode>(ParticleHistManager1, part, std::tuple_cat(fillExtras1, std::tie(Collision, mcParticles, mcMothers, mcPartonicMothers)));
    }
    for (auto const& part : SliceParticle2) {
      if (!ParticleCleaner2.isClean(part, mcParticles, mcMothers, mcPartonicMothers)) {
        continue;
      }
      utils::fillParticleHist<mode>(ParticleHistManager2, part, std::tuple_cat(fillExtras2, std::tie(Collision, mcParticles, mcMothers, mcPartonicMothers)));
    }
  }
  PairHistManager.fillMixingQaSe();
  return foundPair;
}

// process same event for identical particles, mc truth only (no track table, no reco collisions)
template <modes::Mode mode,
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
          typename T11>
bool processSameEvent(T1 const& SliceParticle,
                      T2 const& /*mcParticles*/,
                      T3 const& mcMothers,
                      T4 const& mcPartonicMothers,
                      T5 const& Collision,
                      T6& ParticleHistManager,
                      T7& PairHistManager,
                      T8& ParticleCleaner,
                      T9& CprManager,
                      T10& PcManager,
                      PairOrder pairOrder,
                      T11& ColHistManager)
{
  PairHistManager.resetTrackedParticlesPerEvent();
  bool foundPair = false;
  for (auto const& [p1, p2] : o2::soa::combinations(o2::soa::CombinationsStrictlyUpperIndexPolicy(SliceParticle, SliceParticle))) {
    if (!ParticleCleaner.isClean(p1, mcMothers, mcPartonicMothers) ||
        !ParticleCleaner.isClean(p2, mcMothers, mcPartonicMothers)) {
      continue;
    }
    // Randomize pair order if enabled, then compute the kinematic (kstar) for this pair
    switch (pairOrder) {
      case kOrder12:
        PairHistManager.setPairMcTruth(p1, p2, Collision);
        break;
      case kOrder21:
        PairHistManager.setPairMcTruth(p2, p1, Collision);
        break;
      default:
        PairHistManager.setPairMcTruth(p1, p2, Collision);
    }
    if (!PcManager.isCleanPair(p1, p2, mcPartonicMothers, PairHistManager)) {
      continue;
    }
    // Close pair rejection; fills deta-dphi/kinematic histograms internally
    if (CprManager.isClosePair(p1, p2, PairHistManager)) {
      continue;
    }
    if (PairHistManager.checkPairCutsMcTruth()) {
      PairHistManager.template fill<mode>();
      PairHistManager.trackParticlesPerEvent(p1, p2);
      foundPair = true;
    }
  }
  // Single-particle and collision histograms only get filled for events that actually contributed
  // at least one accepted pair -- same acceptance as the mixed-event side
  if (foundPair) {
    ColHistManager.template fill<mode>(Collision);
    for (auto const& part : SliceParticle) {
      if (!ParticleCleaner.isClean(part, mcMothers, mcPartonicMothers)) {
        continue;
      }
      ParticleHistManager.fill(part, mcMothers, mcPartonicMothers);
    }
  }
  PairHistManager.fillMixingQaSe();
  return foundPair;
}

// process same event for non-identical particles, mc truth only
template <modes::Mode mode,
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
          typename T14>
bool processSameEvent(T1 const& SliceParticle1,
                      T2 const& SliceParticle2,
                      T3 const& /*mcParticles*/,
                      T4 const& mcMothers,
                      T5 const& mcPartonicMothers,
                      T6 const& Collision,
                      T7& ParticleHistManager1,
                      T8& ParticleHistManager2,
                      T9& PairHistManager,
                      T10& ParticleCleaner1,
                      T11& ParticleCleaner2,
                      T12& CprManager,
                      T13& PcManager,
                      T14& ColHistManager)
{
  PairHistManager.resetTrackedParticlesPerEvent();
  bool foundPair = false;
  for (auto const& [p1, p2] : o2::soa::combinations(o2::soa::CombinationsFullIndexPolicy(SliceParticle1, SliceParticle2))) {
    if (!ParticleCleaner1.isClean(p1, mcMothers, mcPartonicMothers) ||
        !ParticleCleaner2.isClean(p2, mcMothers, mcPartonicMothers)) {
      continue;
    }
    // compute the kinematic (kstar) for this pair
    PairHistManager.setPairMcTruth(p1, p2, Collision);
    if (!PcManager.isCleanPair(p1, p2, mcPartonicMothers, PairHistManager)) {
      continue;
    }
    // Close pair rejection; fills deta-dphi/kinematic histograms internally
    if (CprManager.isClosePair(p1, p2, PairHistManager)) {
      continue;
    }
    if (PairHistManager.checkPairCutsMcTruth()) {
      PairHistManager.template fill<mode>();
      PairHistManager.trackParticlesPerEvent(p1, p2);
      foundPair = true;
    }
  }
  // Single-particle and collision histograms only get filled for events that actually contributed
  // at least one accepted pair -- same acceptance as the mixed-event side
  if (foundPair) {
    ColHistManager.template fill<mode>(Collision);
    for (auto const& part : SliceParticle1) {
      if (!ParticleCleaner1.isClean(part, mcMothers, mcPartonicMothers)) {
        continue;
      }
      ParticleHistManager1.fill(part, mcMothers, mcPartonicMothers);
    }
    for (auto const& part : SliceParticle2) {
      if (!ParticleCleaner2.isClean(part, mcMothers, mcPartonicMothers)) {
        continue;
      }
      ParticleHistManager2.fill(part, mcMothers, mcPartonicMothers);
    }
  }
  PairHistManager.fillMixingQaSe();
  return foundPair;
}

// mixed event in data
// See the note at the top of the file for pairExtras/cleanerExtras/cprExtras/fillExtras1/2.
template <modes::Mode mode,
          typename T1,
          typename T2,
          typename T3,
          typename T5,
          typename T6,
          typename T7,
          typename T8,
          typename T9,
          typename T10,
          typename T11,
          typename T12,
          typename T13,
          typename TPairExtra = std::tuple<>,
          typename TCleanerExtra = std::tuple<>,
          typename TCprExtra = std::tuple<>,
          typename TFillExtra1 = std::tuple<>,
          typename TFillExtra2 = std::tuple<>>
void processMixedEvent(T1 const& Collisions,
                       T2& Partition1,
                       T3& Partition2,
                       T5& cache,
                       T6 const& policy,
                       T7 const& depth,
                       T8& PairHistManager,
                       T9& CprManager,
                       T10& PcManager,
                       int eventStride,
                       T11& ParticleHistManagerMe1,
                       T12& ParticleHistManagerMe2,
                       T13& ColHistManager,
                       TPairExtra const& pairExtras = {},
                       TCleanerExtra const& cleanerExtras = {},
                       TCprExtra const& cprExtras = {},
                       TFillExtra1 const& fillExtras1 = {},
                       TFillExtra2 const& fillExtras2 = {})
{
  int64_t lastCollisionIndex = -1;
  int windowSizeRaw = 0;
  int windowSizeEffective = 0;
  // counts actual anchor windows encountered (not raw collision IDs, which may have gaps from
  // upstream event selection) so "every Nth anchor" is evenly spaced regardless of such gaps
  int64_t windowCounter = -1;
  bool skipThisWindow = false;

  // collision1 is fixed across each mixing window, so its track slice is
  // materialized once per window and reused for every mixing partner, instead
  // of being re-sliced (a fresh arrow Slice + selection copy, the dominant cost
  // on the heaviest femto trains) on every (collision1, collision2) pair.
  std::optional<decltype(Partition1->sliceByCached(o2::aod::femtobase::stored::fColId, 0, cache))> sliceParticle1;

  for (auto const& [collision1, collision2] : o2::soa::selfCombinations(policy, depth, -1, Collisions, Collisions)) {

    // --- new window ---
    if (collision1.globalIndex() != lastCollisionIndex) {
      if (lastCollisionIndex != -1 && !skipThisWindow) {
        PairHistManager.fillMixingQaMePerMixingBin(windowSizeRaw, windowSizeEffective);
      }
      windowSizeRaw = 0;
      windowSizeEffective = 0;
      lastCollisionIndex = collision1.globalIndex();
      ++windowCounter;
      // skip entire anchor windows to reduce mixed-event combinatorics without truncating any
      // single event's particle content -- every anchor that IS processed still gets its full
      // `depth` worth of mixing partners
      skipThisWindow = eventStride > 1 && windowCounter % eventStride != 0;
      if (!skipThisWindow) {
        sliceParticle1.emplace(Partition1->sliceByCached(o2::aod::femtobase::stored::fColId, collision1.globalIndex(), cache));
      }
    }

    if (skipThisWindow) {
      continue;
    }

    ++windowSizeRaw;

    if (collision1.magField() != collision2.magField()) {
      LOG(warn) << "Tried mixing events with different magnetic field.";
      continue;
    }

    CprManager.setMagField(collision1.magField());

    auto sliceParticle2 = Partition2->sliceByCached(o2::aod::femtobase::stored::fColId, collision2.globalIndex(), cache);

    PairHistManager.resetTrackedParticlesPerEvent();

    if (sliceParticle1->size() == 0 || sliceParticle2.size() == 0) {
      PairHistManager.fillMixingQaMePerEvent();
      continue;
    }

    bool hasValidPair = false;
    PairHistManager.fillMixingQaMe(collision1, collision2);
    for (auto const& [p1, p2] : o2::soa::combinations(o2::soa::CombinationsFullIndexPolicy(*sliceParticle1, sliceParticle2))) {

      // compute the kinematic (kstar) for this pair
      std::apply([&](auto const&... extra) { PairHistManager.setPair(p1, p2, extra..., collision1, collision2); }, pairExtras);

      if (!std::apply([&](auto const&... extra) { return PcManager.isCleanPair(p1, p2, extra..., PairHistManager); }, cleanerExtras)) {
        continue;
      }

      // Close pair rejection; fills deta-dphi/kinematic histograms internally
      if (std::apply([&](auto const&... extra) { return CprManager.isClosePair(p1, p2, extra..., PairHistManager); }, cprExtras)) {
        continue;
      }

      if (PairHistManager.checkPairCuts()) {
        hasValidPair = true;
        PairHistManager.trackParticlesPerEvent(p1, p2);
        PairHistManager.template fill<mode>();
        // single-particle histograms for particles that make it into an accepted mixed-event
        // pair -- filled once per accepted pair (not deduplicated), so a particle contributes
        // here exactly as often as it actually contributes to the mixed-event pair sample.
        utils::fillParticleHist<mode>(ParticleHistManagerMe1, p1, fillExtras1);
        utils::fillParticleHist<mode>(ParticleHistManagerMe2, p2, fillExtras2);
      }
    }

    if (hasValidPair) {
      ++windowSizeEffective;
      // collision histograms only get filled for collisions that actually contributed at least
      // one accepted mixed-event pair -- both real collisions go into the same manager used by
      // the same-event side, so its multiplicity/centrality/vertex histograms reflect every
      // collision that contributed a pair, regardless of whether it came from SE or ME
      ColHistManager.template fill<mode>(collision1);
      ColHistManager.template fill<mode>(collision2);
    }

    PairHistManager.fillMixingQaMePerEvent();
  }

  // --- final window ---
  if (windowSizeRaw > 0) {
    PairHistManager.fillMixingQaMePerMixingBin(windowSizeRaw, windowSizeEffective);
  }
}

// process mixed event in mc
template <modes::Mode mode,
          typename T1,
          typename T2,
          typename T3,
          typename T4,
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
          typename TPairExtra = std::tuple<>,
          typename TCleanerExtra = std::tuple<>,
          typename TCprExtra = std::tuple<>,
          typename TFillExtra1 = std::tuple<>,
          typename TFillExtra2 = std::tuple<>>
void processMixedEvent(T1 const& Collisions,
                       T2 const& mcCollisions,
                       T3& Partition1,
                       T4& Partition2,
                       T6 const& mcParticles,
                       T7 const& mcMothers,
                       T8 const& mcPartonicMothers,
                       T9& cache,
                       T10 const& policy,
                       T11 const& depth,
                       T12& PairHistManager,
                       T13& ParticleCleaner1,
                       T14& ParticleCleaner2,
                       T15& CprManager,
                       T16& PcManager,
                       int eventStride,
                       T17& ParticleHistManagerMe1,
                       T18& ParticleHistManagerMe2,
                       T19& ColHistManager,
                       TPairExtra const& pairExtras = {},
                       TCleanerExtra const& cleanerExtras = {},
                       TCprExtra const& cprExtras = {},
                       TFillExtra1 const& fillExtras1 = {},
                       TFillExtra2 const& fillExtras2 = {})
{
  int64_t lastCollisionIndex = -1;
  int windowSizeRaw = 0;
  int windowSizeEffective = 0;
  // counts actual anchor windows encountered (not raw collision IDs, which may have gaps from
  // upstream event selection) so "every Nth anchor" is evenly spaced regardless of such gaps
  int64_t windowCounter = -1;
  bool skipThisWindow = false;

  // collision1 is fixed across each mixing window, so its track slice is
  // materialized once per window and reused for every mixing partner, instead
  // of being re-sliced (a fresh arrow Slice + selection copy, the dominant cost
  // on the heaviest femto trains) on every (collision1, collision2) pair.
  std::optional<decltype(Partition1->sliceByCached(o2::aod::femtobase::stored::fColId, 0, cache))> sliceParticle1;

  for (auto const& [collision1, collision2] : o2::soa::selfCombinations(policy, depth, -1, Collisions, Collisions)) {
    if (collision1.globalIndex() != lastCollisionIndex) {
      if (lastCollisionIndex != -1 && !skipThisWindow) {
        PairHistManager.fillMixingQaMePerMixingBin(windowSizeRaw, windowSizeEffective);
      }
      windowSizeRaw = 0;
      windowSizeEffective = 0;
      lastCollisionIndex = collision1.globalIndex();
      ++windowCounter;
      // skip entire anchor windows to reduce mixed-event combinatorics without truncating any
      // single event's particle content -- every anchor that IS processed still gets its full
      // `depth` worth of mixing partners
      skipThisWindow = eventStride > 1 && windowCounter % eventStride != 0;
      if (!skipThisWindow) {
        sliceParticle1.emplace(Partition1->sliceByCached(o2::aod::femtobase::stored::fColId, collision1.globalIndex(), cache));
      }
    }

    if (skipThisWindow) {
      continue;
    }

    ++windowSizeRaw;

    if (collision1.magField() != collision2.magField()) {
      LOG(warn) << "Tried mixing events with different magnetic field.";
      continue;
    }

    CprManager.setMagField(collision1.magField());

    auto sliceParticle2 = Partition2->sliceByCached(o2::aod::femtobase::stored::fColId, collision2.globalIndex(), cache);

    PairHistManager.resetTrackedParticlesPerEvent();

    if (sliceParticle1->size() == 0 || sliceParticle2.size() == 0) {
      PairHistManager.fillMixingQaMePerEvent();
      continue;
    }

    bool hasValidPair = false;
    PairHistManager.fillMixingQaMe(collision1, collision2);

    for (auto const& [p1, p2] : o2::soa::combinations(o2::soa::CombinationsFullIndexPolicy(*sliceParticle1, sliceParticle2))) {

      if (!ParticleCleaner1.isClean(p1, mcParticles, mcMothers, mcPartonicMothers) ||
          !ParticleCleaner2.isClean(p2, mcParticles, mcMothers, mcPartonicMothers)) {
        continue;
      }

      // compute the kinematic (kstar) for this pair
      std::apply([&](auto const&... extra) { PairHistManager.setPairMc(p1, p2, extra..., mcParticles, collision1, collision2, mcCollisions); }, pairExtras);

      if (!std::apply([&](auto const&... extra) { return PcManager.isCleanPair(p1, p2, extra..., PairHistManager); }, cleanerExtras)) {
        continue;
      }

      // Close pair rejection; fills deta-dphi/kinematic histograms internally
      if (std::apply([&](auto const&... extra) { return CprManager.isClosePair(p1, p2, extra..., PairHistManager); }, cprExtras)) {
        continue;
      }

      if (PairHistManager.checkPairCuts()) {
        hasValidPair = true;
        PairHistManager.trackParticlesPerEvent(p1, p2);
        PairHistManager.template fill<mode>();
        // single-particle histograms for particles that make it into an accepted mixed-event pair
        utils::fillParticleHist<mode>(ParticleHistManagerMe1, p1, std::tuple_cat(fillExtras1, std::tie(collision1, mcParticles, mcMothers, mcPartonicMothers)));
        utils::fillParticleHist<mode>(ParticleHistManagerMe2, p2, std::tuple_cat(fillExtras2, std::tie(collision2, mcParticles, mcMothers, mcPartonicMothers)));
      }
    }

    if (hasValidPair) {
      ++windowSizeEffective;
      // collision histograms only get filled for collisions that actually contributed at least
      // one accepted mixed-event pair -- both real collisions go into the same manager used by
      // the same-event side
      ColHistManager.template fill<mode>(collision1, mcCollisions);
      ColHistManager.template fill<mode>(collision2, mcCollisions);
    }

    PairHistManager.fillMixingQaMePerEvent();
  }

  if (windowSizeRaw > 0) {
    PairHistManager.fillMixingQaMePerMixingBin(windowSizeRaw, windowSizeEffective);
  }
}
// process mixed event, mc truth only (no track table, collisions already mc truth so no separate mcCollisions)
template <modes::Mode mode,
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
void processMixedEvent(T1 const& Collisions,
                       T2& Partition1,
                       T3& Partition2,
                       T4 const& /*mcParticles*/,
                       T5 const& mcMothers,
                       T6 const& mcPartonicMothers,
                       T7& cache,
                       T8 const& policy,
                       T9 const& depth,
                       T10& PairHistManager,
                       T11& ParticleCleaner1,
                       T12& ParticleCleaner2,
                       T13& CprManager,
                       T14& PcManager,
                       int eventStride,
                       T15& ParticleHistManagerMe1,
                       T16& ParticleHistManagerMe2,
                       T17& ColHistManager)
{
  int64_t lastCollisionIndex = -1;
  int windowSizeRaw = 0;
  int windowSizeEffective = 0;
  // counts actual anchor windows encountered (not raw collision IDs, which may have gaps from
  // upstream event selection) so "every Nth anchor" is evenly spaced regardless of such gaps
  int64_t windowCounter = -1;
  bool skipThisWindow = false;

  std::optional<decltype(Partition1->sliceByCachedUnsorted(o2::aod::femtomcparticle::fMcColId, 0, cache))> sliceParticle1;

  for (auto const& [collision1, collision2] : o2::soa::selfCombinations(policy, depth, -1, Collisions, Collisions)) {

    if (collision1.globalIndex() != lastCollisionIndex) {
      if (lastCollisionIndex != -1 && !skipThisWindow) {
        PairHistManager.fillMixingQaMePerMixingBin(windowSizeRaw, windowSizeEffective);
      }
      windowSizeRaw = 0;
      windowSizeEffective = 0;
      lastCollisionIndex = collision1.globalIndex();
      ++windowCounter;
      // skip entire anchor windows to reduce mixed-event combinatorics without truncating any
      // single event's particle content -- every anchor that IS processed still gets its full
      // `depth` worth of mixing partners
      skipThisWindow = eventStride > 1 && windowCounter % eventStride != 0;
      if (!skipThisWindow) {
        sliceParticle1.emplace(Partition1->sliceByCachedUnsorted(o2::aod::femtomcparticle::fMcColId, collision1.globalIndex(), cache));
      }
    }

    if (skipThisWindow) {
      continue;
    }

    ++windowSizeRaw;

    auto sliceParticle2 = Partition2->sliceByCachedUnsorted(o2::aod::femtomcparticle::fMcColId, collision2.globalIndex(), cache);

    PairHistManager.resetTrackedParticlesPerEvent();

    if (sliceParticle1->size() == 0 || sliceParticle2.size() == 0) {
      PairHistManager.fillMixingQaMePerEvent();
      continue;
    }

    bool hasValidPair = false;
    PairHistManager.fillMixingQaMe(collision1, collision2);

    for (auto const& [p1, p2] : o2::soa::combinations(o2::soa::CombinationsFullIndexPolicy(*sliceParticle1, sliceParticle2))) {

      if (!ParticleCleaner1.isClean(p1, mcMothers, mcPartonicMothers) ||
          !ParticleCleaner2.isClean(p2, mcMothers, mcPartonicMothers)) {
        continue;
      }

      // compute the kinematic (kstar) for this pair
      PairHistManager.setPairMcTruth(p1, p2, collision1, collision2);

      if (!PcManager.isCleanPair(p1, p2, mcPartonicMothers, PairHistManager)) {
        continue;
      }

      // Close pair rejection; fills deta-dphi/kinematic histograms internally
      if (CprManager.isClosePair(p1, p2, PairHistManager)) {
        continue;
      }

      if (PairHistManager.checkPairCutsMcTruth()) {
        hasValidPair = true;
        PairHistManager.trackParticlesPerEvent(p1, p2);
        PairHistManager.template fill<mode>();
        // single-particle histograms for particles that make it into an accepted mixed-event pair
        ParticleHistManagerMe1.fill(p1, mcMothers, mcPartonicMothers);
        ParticleHistManagerMe2.fill(p2, mcMothers, mcPartonicMothers);
      }
    }

    if (hasValidPair) {
      ++windowSizeEffective;
      // collision histograms only get filled for collisions that actually contributed at least
      // one accepted mixed-event pair -- both real collisions go into the same manager used by
      // the same-event side
      ColHistManager.template fill<mode>(collision1);
      ColHistManager.template fill<mode>(collision2);
    }

    PairHistManager.fillMixingQaMePerEvent();
  }

  if (windowSizeRaw > 0) {
    PairHistManager.fillMixingQaMePerMixingBin(windowSizeRaw, windowSizeEffective);
  }
}

} // namespace o2::analysis::femto::pairprocesshelpers

#endif // PWGCF_FEMTO_CORE_PAIRPROCESSHELPERS_H_
