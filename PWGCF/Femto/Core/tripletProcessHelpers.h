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

/// \file tripletProcessHelpers.h
/// \brief process functions used in triplet tasks
/// \author anton.riedel@tum.de, TU München, anton.riedel@tum.de

#ifndef PWGCF_FEMTO_CORE_TRIPLETPROCESSHELPERS_H_
#define PWGCF_FEMTO_CORE_TRIPLETPROCESSHELPERS_H_

#include "PWGCF/Femto/Core/femtoUtils.h"
#include "PWGCF/Femto/Core/modes.h"
#include "PWGCF/Femto/DataModel/FemtoTables.h"

#include <Framework/ASoAHelpers.h>
#include <Framework/Logger.h>

#include <cstdint>
#include <optional>
#include <tuple>

namespace o2::analysis::femto::tripletprocesshelpers
{
// NOTE: all processSameEvent helpers return true if at least one triplet in the event passed
//       the triplet cleaner, the close triplet rejection and the triplet cuts.
//       This allows to use them as a triplet trigger.
//

enum TripletOrder : uint8_t {
  kOrder123, // no swap
  kOrder213, // swap 1&2: for the case that particle 1 & 2 are the same species, particle 3 is something else
  kOrder132, // swap 2&3
  kOrder231, // swap 1&2 & 1&3
  kOrder312, // swap 2&3 & 1&3
  kOrder321, // swap 1&3
};

// process same event for identical 3 particles
// See the note at the top of the file for cleanerExtras/cprExtras/fillExtras.
template <modes::Mode mode,
          typename T1,
          typename T3,
          typename T4,
          typename T5,
          typename T6,
          typename T7,
          typename T8,
          typename TCleanerExtra = std::tuple<>,
          typename TCprExtra = std::tuple<>,
          typename TFillExtra = std::tuple<>>
bool processSameEvent(T1 const& SliceParticle,
                      T3 const& Collision,
                      T4& ParticleHistManager,
                      T5& TripletHistManager,
                      T6& CtrManager,
                      T7& TcManager,
                      TripletOrder tripletOrder,
                      T8& ColHistManager,
                      TCleanerExtra const& cleanerExtras = {},
                      TCprExtra const& cprExtras = {},
                      TFillExtra const& fillExtras = {})
{
  TripletHistManager.resetTrackedParticlesPerEvent();
  bool foundTriplet = false;

  for (auto const& [p1, p2, p3] : o2::soa::combinations(o2::soa::CombinationsStrictlyUpperIndexPolicy(SliceParticle, SliceParticle, SliceParticle))) {

    // Randomize triplet order if enabled, then compute the kinematic (Q3) for this triplet
    switch (tripletOrder) {
      case kOrder123:
        TripletHistManager.setTriplet(p1, p2, p3, Collision);
        break;
      case kOrder213:
        TripletHistManager.setTriplet(p2, p1, p3, Collision);
        break;
      case kOrder132:
        TripletHistManager.setTriplet(p1, p3, p2, Collision);
        break;
      case kOrder231:
        TripletHistManager.setTriplet(p2, p3, p1, Collision);
        break;
      case kOrder312:
        TripletHistManager.setTriplet(p3, p1, p2, Collision);
        break;
      case kOrder321:
        TripletHistManager.setTriplet(p3, p2, p1, Collision);
        break;
      default:
        TripletHistManager.setTriplet(p1, p2, p3, Collision);
        break;
    }

    // check if triplet is clean
    if (!std::apply([&](auto const&... extra) { return TcManager.isCleanTriplet(p1, p2, p3, extra..., TripletHistManager); }, cleanerExtras)) {
      continue;
    }

    // check if triplet is close; fills deta-dphi/kinematic histograms internally
    if (std::apply([&](auto const&... extra) { return CtrManager.isCloseTriplet(p1, p2, p3, extra..., TripletHistManager); }, cprExtras)) {
      continue;
    }

    // if triplet cuts are configured check them before filling
    if (TripletHistManager.checkTripletCuts()) {
      TripletHistManager.template fill<mode>();
      TripletHistManager.trackParticlesPerEvent(p1, p2, p3);
      foundTriplet = true;
    }
  }

  // Single-particle and collision histograms only get filled for events that actually contributed
  // at least one accepted triplet -- same acceptance as the mixed-event side
  if (foundTriplet) {
    ColHistManager.template fill<mode>(Collision);
    for (auto const& part : SliceParticle) {
      utils::fillParticleHist<mode>(ParticleHistManager, part, fillExtras);
    }
  }

  TripletHistManager.fillMixingQaSe();
  return foundTriplet;
}

// process same event for identical 2 particles and 1 other particle
// See the note at the top of the file for cleanerExtras/cprExtras/fillExtras1/2.
template <modes::Mode mode,
          typename T1, typename T2, typename T4,
          typename T5, typename T6, typename T7, typename T8, typename T9, typename T10,
          typename TCleanerExtra = std::tuple<>,
          typename TCprExtra = std::tuple<>,
          typename TFillExtra1 = std::tuple<>,
          typename TFillExtra3 = std::tuple<>>
bool processSameEvent(T1 const& SliceParticle1, // 1&2 have same species
                      T2 const& SliceParticle3,
                      T4 const& Collision,
                      T5& ParticleHistManager1,
                      T6& ParticleHistManager3,
                      T7& TripletHistManager,
                      T8& CtrManager,
                      T9& TcManager,
                      TripletOrder tripletOrder,
                      T10& ColHistManager,
                      TCleanerExtra const& cleanerExtras = {},
                      TCprExtra const& cprExtras = {},
                      TFillExtra1 const& fillExtras1 = {},
                      TFillExtra3 const& fillExtras3 = {})
{
  TripletHistManager.resetTrackedParticlesPerEvent();
  bool foundTriplet = false;

  for (auto const& p3 : SliceParticle3) {
    for (auto const& [p1, p2] : o2::soa::combinations(o2::soa::CombinationsStrictlyUpperIndexPolicy(SliceParticle1, SliceParticle1))) {

      // Randomize triplet order if enabled, then compute the kinematic (Q3) for this triplet
      // only kOrder123 and kOrder213 are meaningful here since particle 1 & 2 are the same species
      switch (tripletOrder) {
        case kOrder213:
          TripletHistManager.setTriplet(p2, p1, p3, Collision);
          break;
        case kOrder123:
        default:
          TripletHistManager.setTriplet(p1, p2, p3, Collision);
          break;
      }

      // check if triplet is clean
      if (!std::apply([&](auto const&... extra) { return TcManager.isCleanTriplet(p1, p2, p3, extra..., TripletHistManager); }, cleanerExtras)) {
        continue;
      }

      // check if triplet is close; fills deta-dphi/kinematic histograms internally
      if (std::apply([&](auto const&... extra) { return CtrManager.isCloseTriplet(p1, p2, p3, extra..., TripletHistManager); }, cprExtras)) {
        continue;
      }

      // if triplet cuts are configured check them before filling
      if (TripletHistManager.checkTripletCuts()) {
        TripletHistManager.template fill<mode>();
        TripletHistManager.trackParticlesPerEvent(p1, p2, p3);
        foundTriplet = true;
      }
    }
  }

  // Single-particle and collision histograms only get filled for events that actually contributed
  // at least one accepted triplet -- same acceptance as the mixed-event side
  if (foundTriplet) {
    ColHistManager.template fill<mode>(Collision);
    for (auto const& part : SliceParticle1) {
      utils::fillParticleHist<mode>(ParticleHistManager1, part, fillExtras1);
    }
    for (auto const& part : SliceParticle3) {
      utils::fillParticleHist<mode>(ParticleHistManager3, part, fillExtras3);
    }
  }

  TripletHistManager.fillMixingQaSe();
  return foundTriplet;
}

// process same event for 3 different particles
// See the note at the top of the file for cleanerExtras/cprExtras/fillExtras1/2/3.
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
          typename TCleanerExtra = std::tuple<>,
          typename TCprExtra = std::tuple<>,
          typename TFillExtra1 = std::tuple<>,
          typename TFillExtra2 = std::tuple<>,
          typename TFillExtra3 = std::tuple<>>
bool processSameEvent(T1 const& SliceParticle1,
                      T2 const& SliceParticle2,
                      T3 const& SliceParticle3,
                      T5 const& Collision,
                      T6& ParticleHistManager1,
                      T7& ParticleHistManager2,
                      T8& ParticleHistManager3,
                      T9& TripletHistManager,
                      T10& CtrManager,
                      T11& TcManager,
                      T12& ColHistManager,
                      TCleanerExtra const& cleanerExtras = {},
                      TCprExtra const& cprExtras = {},
                      TFillExtra1 const& fillExtras1 = {},
                      TFillExtra2 const& fillExtras2 = {},
                      TFillExtra3 const& fillExtras3 = {})
{
  TripletHistManager.resetTrackedParticlesPerEvent();
  bool foundTriplet = false;

  for (auto const& [p1, p2, p3] : o2::soa::combinations(o2::soa::CombinationsFullIndexPolicy(SliceParticle1, SliceParticle2, SliceParticle3))) {

    // compute the kinematic (Q3) for this triplet
    TripletHistManager.setTriplet(p1, p2, p3, Collision);

    // check if triplet is clean
    if (!std::apply([&](auto const&... extra) { return TcManager.isCleanTriplet(p1, p2, p3, extra..., TripletHistManager); }, cleanerExtras)) {
      continue;
    }

    // check if triplet is close; fills deta-dphi/kinematic histograms internally
    if (std::apply([&](auto const&... extra) { return CtrManager.isCloseTriplet(p1, p2, p3, extra..., TripletHistManager); }, cprExtras)) {
      continue;
    }

    // if triplet cuts are configured check them before filling
    if (TripletHistManager.checkTripletCuts()) {
      TripletHistManager.template fill<mode>();
      TripletHistManager.trackParticlesPerEvent(p1, p2, p3);
      foundTriplet = true;
    }
  }

  // Single-particle and collision histograms only get filled for events that actually contributed
  // at least one accepted triplet -- same acceptance as the mixed-event side
  if (foundTriplet) {
    ColHistManager.template fill<mode>(Collision);
    for (auto const& part : SliceParticle1) {
      utils::fillParticleHist<mode>(ParticleHistManager1, part, fillExtras1);
    }
    for (auto const& part : SliceParticle2) {
      utils::fillParticleHist<mode>(ParticleHistManager2, part, fillExtras2);
    }
    for (auto const& part : SliceParticle3) {
      utils::fillParticleHist<mode>(ParticleHistManager3, part, fillExtras3);
    }
  }

  TripletHistManager.fillMixingQaSe();
  return foundTriplet;
}

// process same event for 3 identical particles with mc information
// no track table here -- used only for plain Track-Track-Track triplets, which never need one.
// See the note at the top of the file for cleanerExtras/cprExtras/fillExtras.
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
                      T9& TripletHistManager,
                      T10& Cleaner,
                      T11& CtrManager,
                      T12& TcManager,
                      TripletOrder tripletOrder,
                      T13& ColHistManager,
                      TCleanerExtra const& cleanerExtras = {},
                      TCprExtra const& cprExtras = {},
                      TFillExtra const& fillExtras = {})
{
  TripletHistManager.resetTrackedParticlesPerEvent();
  bool foundTriplet = false;

  for (auto const& [p1, p2, p3] : o2::soa::combinations(o2::soa::CombinationsStrictlyUpperIndexPolicy(SliceParticle, SliceParticle, SliceParticle))) {
    // check if all three particles are clean
    if (!Cleaner.isClean(p1, mcParticles, mcMothers, mcPartonicMothers) ||
        !Cleaner.isClean(p2, mcParticles, mcMothers, mcPartonicMothers) ||
        !Cleaner.isClean(p3, mcParticles, mcMothers, mcPartonicMothers)) {
      continue;
    }

    // Randomize triplet order if enabled, then compute the kinematic (Q3) for this triplet
    switch (tripletOrder) {
      case kOrder123:
        TripletHistManager.setTripletMc(p1, p2, p3, mcParticles, Collision, mcCollisions);
        break;
      case kOrder213:
        TripletHistManager.setTripletMc(p2, p1, p3, mcParticles, Collision, mcCollisions);
        break;
      case kOrder132:
        TripletHistManager.setTripletMc(p1, p3, p2, mcParticles, Collision, mcCollisions);
        break;
      case kOrder231:
        TripletHistManager.setTripletMc(p2, p3, p1, mcParticles, Collision, mcCollisions);
        break;
      case kOrder312:
        TripletHistManager.setTripletMc(p3, p1, p2, mcParticles, Collision, mcCollisions);
        break;
      case kOrder321:
        TripletHistManager.setTripletMc(p3, p2, p1, mcParticles, Collision, mcCollisions);
        break;
      default:
        TripletHistManager.setTripletMc(p1, p2, p3, mcParticles, Collision, mcCollisions);
        break;
    }

    // check if triplet is clean
    if (!std::apply([&](auto const&... extra) { return TcManager.isCleanTriplet(p1, p2, p3, extra..., mcParticles, mcPartonicMothers, TripletHistManager); }, cleanerExtras)) {
      continue;
    }

    // check if triplet is close; fills deta-dphi/kinematic histograms internally
    if (std::apply([&](auto const&... extra) { return CtrManager.isCloseTriplet(p1, p2, p3, extra..., TripletHistManager); }, cprExtras)) {
      continue;
    }

    // if triplet cuts are configured check them before filling
    if (TripletHistManager.checkTripletCuts()) {
      TripletHistManager.template fill<mode>();
      TripletHistManager.trackParticlesPerEvent(p1, p2, p3);
      foundTriplet = true;
    }
  }

  // Single-particle and collision histograms only get filled for events that actually contributed
  // at least one accepted triplet -- same acceptance as the mixed-event side
  if (foundTriplet) {
    ColHistManager.template fill<mode>(Collision, mcCollisions);
    for (auto const& part : SliceParticle) {
      if (!Cleaner.isClean(part, mcParticles, mcMothers, mcPartonicMothers)) {
        continue;
      }
      utils::fillParticleHist<mode>(ParticleHistManager, part, std::tuple_cat(fillExtras, std::tie(Collision, mcParticles, mcMothers, mcPartonicMothers)));
    }
  }

  TripletHistManager.fillMixingQaSe();
  return foundTriplet;
}

// process same event for 2 identical particles and one other with mc information
// See the note at the top of the file for cleanerExtras/cprExtras/fillExtras1/3.
template <modes::Mode mode,
          typename T1, typename T2, typename T4, typename T5, typename T6,
          typename T7, typename T8, typename T9, typename T10, typename T11, typename T12, typename T13, typename T14, typename T15, typename T16,
          typename TCleanerExtra = std::tuple<>,
          typename TCprExtra = std::tuple<>,
          typename TFillExtra1 = std::tuple<>,
          typename TFillExtra3 = std::tuple<>>
bool processSameEvent(T1 const& SliceParticle1,
                      T2 const& SliceParticle3,
                      T4 const& mcParticles,
                      T5 const& mcMothers,
                      T6 const& mcPartonicMothers,
                      T7 const& Collision,
                      T8 const& mcCollisions,
                      T9& ParticleHistManager1,
                      T10& ParticleHistManager3,
                      T11& TripletHistManager,
                      T12& Cleaner1,
                      T13& Cleaner3,
                      T14& CtrManager,
                      T15& TcManager,
                      TripletOrder tripletOrder,
                      T16& ColHistManager,
                      TCleanerExtra const& cleanerExtras = {},
                      TCprExtra const& cprExtras = {},
                      TFillExtra1 const& fillExtras1 = {},
                      TFillExtra3 const& fillExtras3 = {})
{
  TripletHistManager.resetTrackedParticlesPerEvent();
  bool foundTriplet = false;

  for (auto const& p3 : SliceParticle3) {
    for (auto const& [p1, p2] : o2::soa::combinations(o2::soa::CombinationsStrictlyUpperIndexPolicy(SliceParticle1, SliceParticle1))) {
      // check if all three particles are clean
      if (!Cleaner1.isClean(p1, mcParticles, mcMothers, mcPartonicMothers) ||
          !Cleaner1.isClean(p2, mcParticles, mcMothers, mcPartonicMothers) ||
          !Cleaner3.isClean(p3, mcParticles, mcMothers, mcPartonicMothers)) {
        continue;
      }

      // Randomize triplet order if enabled, then compute the kinematic (Q3) for this triplet
      // only kOrder123 and kOrder213 are meaningful here since particle 1 & 2 are the same species
      switch (tripletOrder) {
        case kOrder213:
          TripletHistManager.setTripletMc(p2, p1, p3, mcParticles, Collision, mcCollisions);
          break;
        case kOrder123:
        default:
          TripletHistManager.setTripletMc(p1, p2, p3, mcParticles, Collision, mcCollisions);
          break;
      }

      // check if triplet is clean
      if (!std::apply([&](auto const&... extra) { return TcManager.isCleanTriplet(p1, p2, p3, extra..., mcParticles, mcPartonicMothers, TripletHistManager); }, cleanerExtras)) {
        continue;
      }

      // check if triplet is close; fills deta-dphi/kinematic histograms internally
      if (std::apply([&](auto const&... extra) { return CtrManager.isCloseTriplet(p1, p2, p3, extra..., TripletHistManager); }, cprExtras)) {
        continue;
      }

      // if triplet cuts are configured check them before filling
      if (TripletHistManager.checkTripletCuts()) {
        TripletHistManager.template fill<mode>();
        TripletHistManager.trackParticlesPerEvent(p1, p2, p3);
        foundTriplet = true;
      }
    }
  }

  // Single-particle and collision histograms only get filled for events that actually contributed
  // at least one accepted triplet -- same acceptance as the mixed-event side
  if (foundTriplet) {
    ColHistManager.template fill<mode>(Collision, mcCollisions);
    for (auto const& part : SliceParticle1) {
      if (!Cleaner1.isClean(part, mcParticles, mcMothers, mcPartonicMothers)) {
        continue;
      }
      utils::fillParticleHist<mode>(ParticleHistManager1, part, std::tuple_cat(fillExtras1, std::tie(Collision, mcParticles, mcMothers, mcPartonicMothers)));
    }
    for (auto const& part : SliceParticle3) {
      if (!Cleaner3.isClean(part, mcParticles, mcMothers, mcPartonicMothers)) {
        continue;
      }
      utils::fillParticleHist<mode>(ParticleHistManager3, part, std::tuple_cat(fillExtras3, std::tie(Collision, mcParticles, mcMothers, mcPartonicMothers)));
    }
  }

  TripletHistManager.fillMixingQaSe();
  return foundTriplet;
}

// process same event for 3 different particles with mc information
// See the note at the top of the file for cleanerExtras/cprExtras/fillExtras1/2/3.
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
          typename T14,
          typename T15,
          typename T16,
          typename T17,
          typename T18,
          typename T19,
          typename TCleanerExtra = std::tuple<>,
          typename TCprExtra = std::tuple<>,
          typename TFillExtra1 = std::tuple<>,
          typename TFillExtra2 = std::tuple<>,
          typename TFillExtra3 = std::tuple<>>
bool processSameEvent(T1 const& SliceParticle1,
                      T2 const& SliceParticle2,
                      T3 const& SliceParticle3,
                      T5 const& mcParticles,
                      T6 const& mcMothers,
                      T7 const& mcPartonicMothers,
                      T8 const& Collision,
                      T9 const& mcCollisions,
                      T10& ParticleHistManager1,
                      T11& ParticleHistManager2,
                      T12& ParticleHistManager3,
                      T13& TripletHistManager,
                      T14& Cleaner1,
                      T15& Cleaner2,
                      T16& Cleaner3,
                      T17& CtrManager,
                      T18& TcManager,
                      T19& ColHistManager,
                      TCleanerExtra const& cleanerExtras = {},
                      TCprExtra const& cprExtras = {},
                      TFillExtra1 const& fillExtras1 = {},
                      TFillExtra2 const& fillExtras2 = {},
                      TFillExtra3 const& fillExtras3 = {})
{
  TripletHistManager.resetTrackedParticlesPerEvent();
  bool foundTriplet = false;

  for (auto const& [p1, p2, p3] : o2::soa::combinations(o2::soa::CombinationsFullIndexPolicy(SliceParticle1, SliceParticle2, SliceParticle3))) {
    // check if all three particles are clean
    if (!Cleaner1.isClean(p1, mcParticles, mcMothers, mcPartonicMothers) ||
        !Cleaner2.isClean(p2, mcParticles, mcMothers, mcPartonicMothers) ||
        !Cleaner3.isClean(p3, mcParticles, mcMothers, mcPartonicMothers)) {
      continue;
    }

    // compute the kinematic (Q3) for this triplet
    TripletHistManager.setTripletMc(p1, p2, p3, mcParticles, Collision, mcCollisions);

    // check if triplet is clean
    if (!std::apply([&](auto const&... extra) { return TcManager.isCleanTriplet(p1, p2, p3, extra..., mcParticles, mcPartonicMothers, TripletHistManager); }, cleanerExtras)) {
      continue;
    }

    // check if triplet is close; fills deta-dphi/kinematic histograms internally
    if (std::apply([&](auto const&... extra) { return CtrManager.isCloseTriplet(p1, p2, p3, extra..., TripletHistManager); }, cprExtras)) {
      continue;
    }

    // if triplet cuts are configured check them before filling
    if (TripletHistManager.checkTripletCuts()) {
      TripletHistManager.template fill<mode>();
      TripletHistManager.trackParticlesPerEvent(p1, p2, p3);
      foundTriplet = true;
    }
  }

  // Single-particle and collision histograms only get filled for events that actually contributed
  // at least one accepted triplet -- same acceptance as the mixed-event side
  if (foundTriplet) {
    ColHistManager.template fill<mode>(Collision, mcCollisions);
    for (auto const& part : SliceParticle1) {
      if (!Cleaner1.isClean(part, mcParticles, mcMothers, mcPartonicMothers)) {
        continue;
      }
      utils::fillParticleHist<mode>(ParticleHistManager1, part, std::tuple_cat(fillExtras1, std::tie(Collision, mcParticles, mcMothers, mcPartonicMothers)));
    }
    for (auto const& part : SliceParticle2) {
      if (!Cleaner2.isClean(part, mcParticles, mcMothers, mcPartonicMothers)) {
        continue;
      }
      utils::fillParticleHist<mode>(ParticleHistManager2, part, std::tuple_cat(fillExtras2, std::tie(Collision, mcParticles, mcMothers, mcPartonicMothers)));
    }
    for (auto const& part : SliceParticle3) {
      if (!Cleaner3.isClean(part, mcParticles, mcMothers, mcPartonicMothers)) {
        continue;
      }
      utils::fillParticleHist<mode>(ParticleHistManager3, part, std::tuple_cat(fillExtras3, std::tie(Collision, mcParticles, mcMothers, mcPartonicMothers)));
    }
  }

  TripletHistManager.fillMixingQaSe();
  return foundTriplet;
}

// --- mc truth only (kMc without kReco): triplets of generated particles ---------------------------
// process same event for identical 3 mc particles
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
bool processSameEventMcTruth(T1 const& SliceParticle,
                             T2 const& /*mcParticles*/,
                             T3 const& mcMothers,
                             T4 const& mcPartonicMothers,
                             T5 const& Collision,
                             T6& ParticleHistManager,
                             T7& TripletHistManager,
                             T8& ParticleCleaner,
                             T9& CtrManager,
                             T10& TcManager,
                             TripletOrder tripletOrder,
                             T11& ColHistManager)
{
  TripletHistManager.resetTrackedParticlesPerEvent();
  bool foundTriplet = false;

  for (auto const& [p1, p2, p3] : o2::soa::combinations(o2::soa::CombinationsStrictlyUpperIndexPolicy(SliceParticle, SliceParticle, SliceParticle))) {
    if (!ParticleCleaner.isClean(p1, mcMothers, mcPartonicMothers) ||
        !ParticleCleaner.isClean(p2, mcMothers, mcPartonicMothers) ||
        !ParticleCleaner.isClean(p3, mcMothers, mcPartonicMothers)) {
      continue;
    }

    // Randomize triplet order if enabled, then compute the kinematic (Q3) for this triplet
    switch (tripletOrder) {
      case kOrder123:
        TripletHistManager.setTripletMcTruth(p1, p2, p3, Collision);
        break;
      case kOrder213:
        TripletHistManager.setTripletMcTruth(p2, p1, p3, Collision);
        break;
      case kOrder132:
        TripletHistManager.setTripletMcTruth(p1, p3, p2, Collision);
        break;
      case kOrder231:
        TripletHistManager.setTripletMcTruth(p2, p3, p1, Collision);
        break;
      case kOrder312:
        TripletHistManager.setTripletMcTruth(p3, p1, p2, Collision);
        break;
      case kOrder321:
        TripletHistManager.setTripletMcTruth(p3, p2, p1, Collision);
        break;
      default:
        TripletHistManager.setTripletMcTruth(p1, p2, p3, Collision);
        break;
    }

    if (!TcManager.isCleanTriplet(p1, p2, p3, mcPartonicMothers, TripletHistManager)) {
      continue;
    }

    if (CtrManager.isCloseTriplet(p1, p2, p3, TripletHistManager)) {
      continue;
    }

    if (TripletHistManager.checkTripletCutsMcTruth()) {
      TripletHistManager.template fill<mode>();
      TripletHistManager.trackParticlesPerEvent(p1, p2, p3);
      foundTriplet = true;
    }
  }

  // Single-particle and collision histograms only get filled for events that actually contributed
  // at least one accepted triplet -- same acceptance as the mixed-event side
  if (foundTriplet) {
    ColHistManager.template fill<mode>(Collision);
    for (auto const& part : SliceParticle) {
      if (!ParticleCleaner.isClean(part, mcMothers, mcPartonicMothers)) {
        continue;
      }
      ParticleHistManager.fill(part, mcMothers, mcPartonicMothers);
    }
  }

  TripletHistManager.fillMixingQaSe();
  return foundTriplet;
}

// process same event for 2 identical mc particles and 1 other mc particle
template <modes::Mode mode,
          typename T1, typename T2, typename T3, typename T4, typename T5, typename T6,
          typename T7, typename T8, typename T9, typename T10, typename T11, typename T12, typename T13, typename T14>
bool processSameEventMcTruth(T1 const& SliceParticle1, // 1&2 have same species
                             T2 const& SliceParticle3,
                             T3 const& /*mcParticles*/,
                             T4 const& mcMothers,
                             T5 const& mcPartonicMothers,
                             T6 const& Collision,
                             T7& ParticleHistManager1,
                             T8& ParticleHistManager3,
                             T9& TripletHistManager,
                             T10& ParticleCleaner1,
                             T11& ParticleCleaner3,
                             T12& CtrManager,
                             T13& TcManager,
                             TripletOrder tripletOrder,
                             T14& ColHistManager)
{
  TripletHistManager.resetTrackedParticlesPerEvent();
  bool foundTriplet = false;

  for (auto const& p3 : SliceParticle3) {
    if (!ParticleCleaner3.isClean(p3, mcMothers, mcPartonicMothers)) {
      continue;
    }
    for (auto const& [p1, p2] : o2::soa::combinations(o2::soa::CombinationsStrictlyUpperIndexPolicy(SliceParticle1, SliceParticle1))) {
      if (!ParticleCleaner1.isClean(p1, mcMothers, mcPartonicMothers) ||
          !ParticleCleaner1.isClean(p2, mcMothers, mcPartonicMothers)) {
        continue;
      }

      switch (tripletOrder) {
        case kOrder213:
          TripletHistManager.setTripletMcTruth(p2, p1, p3, Collision);
          break;
        case kOrder123:
        default:
          TripletHistManager.setTripletMcTruth(p1, p2, p3, Collision);
          break;
      }

      if (!TcManager.isCleanTriplet(p1, p2, p3, mcPartonicMothers, TripletHistManager)) {
        continue;
      }

      if (CtrManager.isCloseTriplet(p1, p2, p3, TripletHistManager)) {
        continue;
      }

      if (TripletHistManager.checkTripletCutsMcTruth()) {
        TripletHistManager.template fill<mode>();
        TripletHistManager.trackParticlesPerEvent(p1, p2, p3);
        foundTriplet = true;
      }
    }
  }

  // Single-particle and collision histograms only get filled for events that actually contributed
  // at least one accepted triplet -- same acceptance as the mixed-event side
  if (foundTriplet) {
    ColHistManager.template fill<mode>(Collision);
    for (auto const& part : SliceParticle1) {
      if (!ParticleCleaner1.isClean(part, mcMothers, mcPartonicMothers)) {
        continue;
      }
      ParticleHistManager1.fill(part, mcMothers, mcPartonicMothers);
    }
    for (auto const& part : SliceParticle3) {
      if (!ParticleCleaner3.isClean(part, mcMothers, mcPartonicMothers)) {
        continue;
      }
      ParticleHistManager3.fill(part, mcMothers, mcPartonicMothers);
    }
  }

  TripletHistManager.fillMixingQaSe();
  return foundTriplet;
}

// process same event for 3 different mc particles
template <modes::Mode mode,
          typename T1, typename T2, typename T3, typename T4, typename T5, typename T6,
          typename T7, typename T8, typename T9, typename T10, typename T11, typename T12, typename T13, typename T14, typename T15, typename T16, typename T17>
bool processSameEventMcTruth(T1 const& SliceParticle1,
                             T2 const& SliceParticle2,
                             T3 const& SliceParticle3,
                             T4 const& /*mcParticles*/,
                             T5 const& mcMothers,
                             T6 const& mcPartonicMothers,
                             T7 const& Collision,
                             T8& ParticleHistManager1,
                             T9& ParticleHistManager2,
                             T10& ParticleHistManager3,
                             T11& TripletHistManager,
                             T12& ParticleCleaner1,
                             T13& ParticleCleaner2,
                             T14& ParticleCleaner3,
                             T15& CtrManager,
                             T16& TcManager,
                             T17& ColHistManager)
{
  TripletHistManager.resetTrackedParticlesPerEvent();
  bool foundTriplet = false;

  for (auto const& [p1, p2, p3] : o2::soa::combinations(o2::soa::CombinationsFullIndexPolicy(SliceParticle1, SliceParticle2, SliceParticle3))) {
    if (!ParticleCleaner1.isClean(p1, mcMothers, mcPartonicMothers) ||
        !ParticleCleaner2.isClean(p2, mcMothers, mcPartonicMothers) ||
        !ParticleCleaner3.isClean(p3, mcMothers, mcPartonicMothers)) {
      continue;
    }

    TripletHistManager.setTripletMcTruth(p1, p2, p3, Collision);

    if (!TcManager.isCleanTriplet(p1, p2, p3, mcPartonicMothers, TripletHistManager)) {
      continue;
    }

    if (CtrManager.isCloseTriplet(p1, p2, p3, TripletHistManager)) {
      continue;
    }

    if (TripletHistManager.checkTripletCutsMcTruth()) {
      TripletHistManager.template fill<mode>();
      TripletHistManager.trackParticlesPerEvent(p1, p2, p3);
      foundTriplet = true;
    }
  }

  // Single-particle and collision histograms only get filled for events that actually contributed
  // at least one accepted triplet -- same acceptance as the mixed-event side
  if (foundTriplet) {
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
    for (auto const& part : SliceParticle3) {
      if (!ParticleCleaner3.isClean(part, mcMothers, mcPartonicMothers)) {
        continue;
      }
      ParticleHistManager3.fill(part, mcMothers, mcPartonicMothers);
    }
  }

  TripletHistManager.fillMixingQaSe();
  return foundTriplet;
}

// process mixed event
// See the note at the top of the file for cleanerExtras/cprExtras/fillExtras1/2/3.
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
          typename TCleanerExtra = std::tuple<>,
          typename TCprExtra = std::tuple<>,
          typename TFillExtra1 = std::tuple<>,
          typename TFillExtra2 = std::tuple<>,
          typename TFillExtra3 = std::tuple<>>
void processMixedEvent(T1 const& Collisions,
                       T2& Partition1,
                       T3& Partition2,
                       T4& Partition3,
                       T6& cache,
                       T7 const& policy,
                       T8 const& depth,
                       T9& TripletHistManager,
                       T10& CtrManager,
                       T11& TcManager,
                       int eventStride,
                       T12& ParticleHistManagerMe1,
                       T13& ParticleHistManagerMe2,
                       T14& ParticleHistManagerMe3,
                       T15& ColHistManager,
                       TCleanerExtra const& cleanerExtras = {},
                       TCprExtra const& cprExtras = {},
                       TFillExtra1 const& fillExtras1 = {},
                       TFillExtra2 const& fillExtras2 = {},
                       TFillExtra3 const& fillExtras3 = {})
{
  int64_t lastCollisionIndex1 = -1;
  int64_t lastCollisionIndex2 = -1;
  int windowSizeRaw = 0;
  int windowSizeEffective = 0;
  // counts actual outer-anchor windows encountered (not raw collision IDs, which may have gaps
  // from upstream event selection) so "every Nth anchor" is evenly spaced regardless of such gaps
  int64_t windowCounter = -1;
  bool skipThisWindow = false;

  // collision1 stays fixed across the outer mixing window, and collision2 stays fixed across each inner sub-window (it only advances once collision3 wraps
  // back to its start Both slices are therefore materialized once per window/sub-window and reused, instead of being re-sliced, i.e. a fresh arrow Slice + selection copy
  std::optional<decltype(Partition1->sliceByCached(o2::aod::femtobase::stored::fColId, 0, cache))> sliceParticle1;
  std::optional<decltype(Partition2->sliceByCached(o2::aod::femtobase::stored::fColId, 0, cache))> sliceParticle2;

  for (auto const& [collision1, collision2, collision3] : o2::soa::selfCombinations(policy, depth, -1, Collisions, Collisions, Collisions)) {

    // outer window
    if (collision1.globalIndex() != lastCollisionIndex1) {
      if (lastCollisionIndex1 != -1 && !skipThisWindow) {
        TripletHistManager.fillMixingQaMePerMixingBin(windowSizeRaw, windowSizeEffective);
      }
      windowSizeRaw = 0;
      windowSizeEffective = 0;
      lastCollisionIndex1 = collision1.globalIndex();
      lastCollisionIndex2 = -1; // force sliceParticle2 to refresh below
      ++windowCounter;
      // skip entire outer-anchor windows to reduce mixed-event combinatorics without truncating
      // any single event's particle content -- every anchor that IS processed still gets its
      // full `depth` worth of mixing partners
      skipThisWindow = eventStride > 1 && windowCounter % eventStride != 0;
      if (!skipThisWindow) {
        sliceParticle1.emplace(Partition1->sliceByCached(o2::aod::femtobase::stored::fColId, collision1.globalIndex(), cache));
      }
    }

    if (skipThisWindow) {
      continue;
    }

    // inner sub-window
    if (collision2.globalIndex() != lastCollisionIndex2) {
      lastCollisionIndex2 = collision2.globalIndex();
      sliceParticle2.emplace(Partition2->sliceByCached(o2::aod::femtobase::stored::fColId, collision2.globalIndex(), cache));
    }

    ++windowSizeRaw;

    if (collision1.magField() != collision2.magField() ||
        collision2.magField() != collision3.magField() ||
        collision1.magField() != collision3.magField()) {
      LOG(warn) << "Tried mixing events with different magnetic field.";
      continue;
    }

    CtrManager.setMagField(collision1.magField());

    auto sliceParticle3 = Partition3->sliceByCached(o2::aod::femtobase::stored::fColId, collision3.globalIndex(), cache);

    TripletHistManager.resetTrackedParticlesPerEvent();

    if (sliceParticle1->size() == 0 || sliceParticle2->size() == 0 || sliceParticle3.size() == 0) {
      TripletHistManager.fillMixingQaMePerEvent();
      continue;
    }

    bool hasValidTriplet = false;
    TripletHistManager.fillMixingQaMe(collision1, collision2, collision3);

    for (auto const& [p1, p2, p3] : o2::soa::combinations(o2::soa::CombinationsFullIndexPolicy(*sliceParticle1, *sliceParticle2, sliceParticle3))) {

      // compute the kinematic (Q3) for this triplet
      TripletHistManager.setTriplet(p1, p2, p3, collision1, collision2, collision3);

      // triplet cleaning
      if (!std::apply([&](auto const&... extra) { return TcManager.isCleanTriplet(p1, p2, p3, extra..., TripletHistManager); }, cleanerExtras)) {
        continue;
      }

      // Close triplet rejection; fills deta-dphi/kinematic histograms internally
      if (std::apply([&](auto const&... extra) { return CtrManager.isCloseTriplet(p1, p2, p3, extra..., TripletHistManager); }, cprExtras)) {
        continue;
      }

      if (TripletHistManager.checkTripletCuts()) {
        hasValidTriplet = true;
        TripletHistManager.trackParticlesPerEvent(p1, p2, p3);
        TripletHistManager.template fill<mode>();
        // single-particle histograms for particles that make it into an accepted mixed-event triplet
        utils::fillParticleHist<mode>(ParticleHistManagerMe1, p1, fillExtras1);
        utils::fillParticleHist<mode>(ParticleHistManagerMe2, p2, fillExtras2);
        utils::fillParticleHist<mode>(ParticleHistManagerMe3, p3, fillExtras3);
      }
    }

    if (hasValidTriplet) {
      ++windowSizeEffective;
      // collision histograms only get filled for collisions that actually contributed at least
      // one accepted mixed-event triplet -- all three real collisions go into the same manager
      // used by the same-event side
      ColHistManager.template fill<mode>(collision1);
      ColHistManager.template fill<mode>(collision2);
      ColHistManager.template fill<mode>(collision3);
    }

    TripletHistManager.fillMixingQaMePerEvent();
  }

  // final window
  if (windowSizeRaw > 0) {
    TripletHistManager.fillMixingQaMePerMixingBin(windowSizeRaw, windowSizeEffective);
  }
}

// process mixed event in mc
// See the note at the top of the file for cleanerExtras/cprExtras/fillExtras1/2/3.
template <modes::Mode mode,
          typename T1,
          typename T2,
          typename T3,
          typename T4,
          typename T5,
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
          typename TCleanerExtra = std::tuple<>,
          typename TCprExtra = std::tuple<>,
          typename TFillExtra1 = std::tuple<>,
          typename TFillExtra2 = std::tuple<>,
          typename TFillExtra3 = std::tuple<>>
void processMixedEvent(T1 const& Collisions,
                       T2 const& mcCollisions,
                       T3& Partition1,
                       T4& Partition2,
                       T5& Partition3,
                       T7 const& mcParticles,
                       T8 const& mcMothers,
                       T9 const& mcPartonicMothers,
                       T10& cache,
                       T11 const& policy,
                       T12 const& depth,
                       T13& TripletHistManager,
                       T14& Cleaner1,
                       T15& Cleaner2,
                       T16& Cleaner3,
                       T17& CtrManager,
                       T18& TcManager,
                       int eventStride,
                       T19& ParticleHistManagerMe1,
                       T20& ParticleHistManagerMe2,
                       T21& ParticleHistManagerMe3,
                       T22& ColHistManager,
                       TCleanerExtra const& cleanerExtras = {},
                       TCprExtra const& cprExtras = {},
                       TFillExtra1 const& fillExtras1 = {},
                       TFillExtra2 const& fillExtras2 = {},
                       TFillExtra3 const& fillExtras3 = {})
{
  int64_t lastCollisionIndex1 = -1;
  int64_t lastCollisionIndex2 = -1;
  int windowSizeRaw = 0;
  int windowSizeEffective = 0;
  // counts actual outer-anchor windows encountered (not raw collision IDs, which may have gaps
  // from upstream event selection) so "every Nth anchor" is evenly spaced regardless of such gaps
  int64_t windowCounter = -1;
  bool skipThisWindow = false;

  // collision1 stays fixed across the outer mixing window, and collision2 stays fixed across each inner sub-window (it only advances once collision3 wraps
  // back to its start Both slices are therefore materialized once per window/sub-window and reused, instead of being re-sliced, i.e. a fresh arrow Slice + selection copy
  std::optional<decltype(Partition1->sliceByCached(o2::aod::femtobase::stored::fColId, 0, cache))> sliceParticle1;
  std::optional<decltype(Partition2->sliceByCached(o2::aod::femtobase::stored::fColId, 0, cache))> sliceParticle2;

  for (auto const& [collision1, collision2, collision3] : o2::soa::selfCombinations(policy, depth, -1, Collisions, Collisions, Collisions)) {

    // outer window
    if (collision1.globalIndex() != lastCollisionIndex1) {
      if (lastCollisionIndex1 != -1 && !skipThisWindow) {
        TripletHistManager.fillMixingQaMePerMixingBin(windowSizeRaw, windowSizeEffective);
      }
      windowSizeRaw = 0;
      windowSizeEffective = 0;
      lastCollisionIndex1 = collision1.globalIndex();
      lastCollisionIndex2 = -1; // force sliceParticle2 to refresh below
      ++windowCounter;
      // skip entire outer-anchor windows to reduce mixed-event combinatorics without truncating
      // any single event's particle content -- every anchor that IS processed still gets its
      // full `depth` worth of mixing partners
      skipThisWindow = eventStride > 1 && windowCounter % eventStride != 0;
      if (!skipThisWindow) {
        sliceParticle1.emplace(Partition1->sliceByCached(o2::aod::femtobase::stored::fColId, collision1.globalIndex(), cache));
      }
    }

    if (skipThisWindow) {
      continue;
    }

    // inner sub-window
    if (collision2.globalIndex() != lastCollisionIndex2) {
      lastCollisionIndex2 = collision2.globalIndex();
      sliceParticle2.emplace(Partition2->sliceByCached(o2::aod::femtobase::stored::fColId, collision2.globalIndex(), cache));
    }

    ++windowSizeRaw;

    if (collision1.magField() != collision2.magField() ||
        collision2.magField() != collision3.magField() ||
        collision1.magField() != collision3.magField()) {
      LOG(warn) << "Tried mixing events with different magnetic field.";
      continue;
    }

    CtrManager.setMagField(collision1.magField());

    auto sliceParticle3 = Partition3->sliceByCached(o2::aod::femtobase::stored::fColId, collision3.globalIndex(), cache);

    TripletHistManager.resetTrackedParticlesPerEvent();

    if (sliceParticle1->size() == 0 || sliceParticle2->size() == 0 || sliceParticle3.size() == 0) {
      TripletHistManager.fillMixingQaMePerEvent();
      continue;
    }

    bool hasValidTriplet = false;
    TripletHistManager.fillMixingQaMe(collision1, collision2, collision3);

    for (auto const& [p1, p2, p3] : o2::soa::combinations(o2::soa::CombinationsFullIndexPolicy(*sliceParticle1, *sliceParticle2, sliceParticle3))) {

      // particle cleaning
      if (!Cleaner1.isClean(p1, mcParticles, mcMothers, mcPartonicMothers) ||
          !Cleaner2.isClean(p2, mcParticles, mcMothers, mcPartonicMothers) ||
          !Cleaner3.isClean(p3, mcParticles, mcMothers, mcPartonicMothers)) {
        continue;
      }

      // compute the kinematic (Q3) for this triplet
      TripletHistManager.setTripletMc(p1, p2, p3, mcParticles, collision1, collision2, collision3, mcCollisions);

      // triplet cleaning
      if (!std::apply([&](auto const&... extra) { return TcManager.isCleanTriplet(p1, p2, p3, extra..., mcParticles, mcPartonicMothers, TripletHistManager); }, cleanerExtras)) {
        continue;
      }

      // Close triplet rejection; fills deta-dphi/kinematic histograms internally
      if (std::apply([&](auto const&... extra) { return CtrManager.isCloseTriplet(p1, p2, p3, extra..., TripletHistManager); }, cprExtras)) {
        continue;
      }

      if (TripletHistManager.checkTripletCuts()) {
        hasValidTriplet = true;
        TripletHistManager.trackParticlesPerEvent(p1, p2, p3);
        TripletHistManager.template fill<mode>();
        // single-particle histograms for particles that make it into an accepted mixed-event triplet
        utils::fillParticleHist<mode>(ParticleHistManagerMe1, p1, std::tuple_cat(fillExtras1, std::tie(collision1, mcParticles, mcMothers, mcPartonicMothers)));
        utils::fillParticleHist<mode>(ParticleHistManagerMe2, p2, std::tuple_cat(fillExtras2, std::tie(collision2, mcParticles, mcMothers, mcPartonicMothers)));
        utils::fillParticleHist<mode>(ParticleHistManagerMe3, p3, std::tuple_cat(fillExtras3, std::tie(collision3, mcParticles, mcMothers, mcPartonicMothers)));
      }
    }

    if (hasValidTriplet) {
      ++windowSizeEffective;
      // collision histograms only get filled for collisions that actually contributed at least
      // one accepted mixed-event triplet
      ColHistManager.template fill<mode>(collision1, mcCollisions);
      ColHistManager.template fill<mode>(collision2, mcCollisions);
      ColHistManager.template fill<mode>(collision3, mcCollisions);
    }

    TripletHistManager.fillMixingQaMePerEvent();
  }

  // --- final window ---
  if (windowSizeRaw > 0) {
    TripletHistManager.fillMixingQaMePerMixingBin(windowSizeRaw, windowSizeEffective);
  }
}

// process mixed event for triplets of generated particles (mc truth only)
// mc collisions carry no magnetic field, so there is no magnetic field check here
template <modes::Mode mode,
          typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename T7, typename T8,
          typename T9, typename T10, typename T11, typename T12, typename T13, typename T14, typename T15, typename T16,
          typename T17, typename T18, typename T19, typename T20>
void processMixedEventMcTruth(T1 const& McCollisions,
                              T2& Partition1,
                              T3& Partition2,
                              T4& Partition3,
                              T5 const& /*mcParticles*/,
                              T6 const& mcMothers,
                              T7 const& mcPartonicMothers,
                              T8& cache,
                              T9 const& policy,
                              T10 const& depth,
                              T11& TripletHistManager,
                              T12& ParticleCleaner1,
                              T13& ParticleCleaner2,
                              T14& ParticleCleaner3,
                              T15& CtrManager,
                              T16& TcManager,
                              int eventStride,
                              T17& ParticleHistManagerMe1,
                              T18& ParticleHistManagerMe2,
                              T19& ParticleHistManagerMe3,
                              T20& ColHistManager)
{
  int64_t lastCollisionIndex1 = -1;
  int64_t lastCollisionIndex2 = -1;
  int windowSizeRaw = 0;
  int windowSizeEffective = 0;
  // counts actual outer-anchor windows encountered (not raw collision IDs, which may have gaps
  // from upstream event selection) so "every Nth anchor" is evenly spaced regardless of such gaps
  int64_t windowCounter = -1;
  bool skipThisWindow = false;

  std::optional<decltype(Partition1->sliceByCachedUnsorted(o2::aod::femtomcparticle::fMcColId, 0, cache))> sliceParticle1;
  std::optional<decltype(Partition2->sliceByCachedUnsorted(o2::aod::femtomcparticle::fMcColId, 0, cache))> sliceParticle2;

  for (auto const& [collision1, collision2, collision3] : o2::soa::selfCombinations(policy, depth, -1, McCollisions, McCollisions, McCollisions)) {

    // outer window
    if (collision1.globalIndex() != lastCollisionIndex1) {
      if (lastCollisionIndex1 != -1 && !skipThisWindow) {
        TripletHistManager.fillMixingQaMePerMixingBin(windowSizeRaw, windowSizeEffective);
      }
      windowSizeRaw = 0;
      windowSizeEffective = 0;
      lastCollisionIndex1 = collision1.globalIndex();
      lastCollisionIndex2 = -1; // force sliceParticle2 to refresh below
      ++windowCounter;
      // skip entire outer-anchor windows to reduce mixed-event combinatorics without truncating
      // any single event's particle content -- every anchor that IS processed still gets its
      // full `depth` worth of mixing partners
      skipThisWindow = eventStride > 1 && windowCounter % eventStride != 0;
      if (!skipThisWindow) {
        sliceParticle1.emplace(Partition1->sliceByCachedUnsorted(o2::aod::femtomcparticle::fMcColId, collision1.globalIndex(), cache));
      }
    }

    if (skipThisWindow) {
      continue;
    }

    // inner sub-window
    if (collision2.globalIndex() != lastCollisionIndex2) {
      lastCollisionIndex2 = collision2.globalIndex();
      sliceParticle2.emplace(Partition2->sliceByCachedUnsorted(o2::aod::femtomcparticle::fMcColId, collision2.globalIndex(), cache));
    }

    ++windowSizeRaw;

    auto sliceParticle3 = Partition3->sliceByCachedUnsorted(o2::aod::femtomcparticle::fMcColId, collision3.globalIndex(), cache);

    TripletHistManager.resetTrackedParticlesPerEvent();

    if (sliceParticle1->size() == 0 || sliceParticle2->size() == 0 || sliceParticle3.size() == 0) {
      TripletHistManager.fillMixingQaMePerEvent();
      continue;
    }

    bool hasValidTriplet = false;
    TripletHistManager.fillMixingQaMe(collision1, collision2, collision3);

    for (auto const& [p1, p2, p3] : o2::soa::combinations(o2::soa::CombinationsFullIndexPolicy(*sliceParticle1, *sliceParticle2, sliceParticle3))) {

      if (!ParticleCleaner1.isClean(p1, mcMothers, mcPartonicMothers) ||
          !ParticleCleaner2.isClean(p2, mcMothers, mcPartonicMothers) ||
          !ParticleCleaner3.isClean(p3, mcMothers, mcPartonicMothers)) {
        continue;
      }

      // compute the kinematic (Q3) for this triplet
      TripletHistManager.setTripletMcTruth(p1, p2, p3, collision1, collision2, collision3);

      if (!TcManager.isCleanTriplet(p1, p2, p3, mcPartonicMothers, TripletHistManager)) {
        continue;
      }

      // Close triplet rejection; fills deta-dphi/kinematic histograms internally
      if (CtrManager.isCloseTriplet(p1, p2, p3, TripletHistManager)) {
        continue;
      }

      if (TripletHistManager.checkTripletCutsMcTruth()) {
        hasValidTriplet = true;
        TripletHistManager.trackParticlesPerEvent(p1, p2, p3);
        TripletHistManager.template fill<mode>();
        // single-particle histograms for particles that make it into an accepted mixed-event triplet
        ParticleHistManagerMe1.fill(p1, mcMothers, mcPartonicMothers);
        ParticleHistManagerMe2.fill(p2, mcMothers, mcPartonicMothers);
        ParticleHistManagerMe3.fill(p3, mcMothers, mcPartonicMothers);
      }
    }

    if (hasValidTriplet) {
      ++windowSizeEffective;
      // collision histograms only get filled for collisions that actually contributed at least
      // one accepted mixed-event triplet
      ColHistManager.template fill<mode>(collision1);
      ColHistManager.template fill<mode>(collision2);
      ColHistManager.template fill<mode>(collision3);
    }

    TripletHistManager.fillMixingQaMePerEvent();
  }

  // final window
  if (windowSizeRaw > 0) {
    TripletHistManager.fillMixingQaMePerMixingBin(windowSizeRaw, windowSizeEffective);
  }
}

} // namespace o2::analysis::femto::tripletprocesshelpers

#endif // PWGCF_FEMTO_CORE_TRIPLETPROCESSHELPERS_H_
