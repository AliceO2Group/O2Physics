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

/// \file pairAngularHistManager.h
/// \brief histogram manager for angular-correlation pair histograms (currently Delta-eta vs
///        Delta-phi; more angular-correlation observables are expected to join this manager)
/// \author Anton Riedel, TU München, anton.riedel@tum.de
///
/// NOTE: this header relies on AnalysisDir/McDir declared earlier in pairHistManager.h; it is
/// only ever included from there (after that shared section), never on its own.

#ifndef PWGCF_FEMTO_CORE_PAIRANGULARHISTMANAGER_H_
#define PWGCF_FEMTO_CORE_PAIRANGULARHISTMANAGER_H_

#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>

#include <TH1.h>

#include <array>
#include <memory>
#include <string>
#include <utility>

namespace o2::analysis::femto::pairhistmanager
{

// enum for angular-correlation pair histograms
enum AngularHist {
  kDeltaEtaDeltaPhi,
  kTrueDeltaEtaDeltaPhi,
  kAngularHistogramLast
};

// the enum gives the correct index in the array
constexpr std::array<histmanager::HistInfo<AngularHist>, kAngularHistogramLast>
  AngularHistTable = {
    {{kDeltaEtaDeltaPhi, o2::framework::HistType::kTH2F, "hDeltaEtaDeltaPhi", "#Delta#phi vs #Delta#eta; #Delta#phi; #Delta#eta"},
     {kTrueDeltaEtaDeltaPhi, o2::framework::HistType::kTH2F, "hTrueDeltaEtaDeltaPhi", "#Delta#phi vs #Delta#eta (mc-truth pair); #Delta#phi_{True}; #Delta#eta_{True}"}}};

/// Angular-correlation pair histograms: currently Delta-eta vs Delta-phi; this is the place for
/// future angular-correlation observables (e.g. same/mixed-event Delta-eta-Delta-phi correlation
/// functions).
///
/// All kinematics (Delta-eta/Delta-phi) are computed by the parent PairHistManager and passed
/// into fill()/fillMcTruth() -- this manager only owns its activation flag and its histograms.
///
/// Optional per-pair correction weight (e.g. a CCDB-sourced single-particle efficiency): this
/// manager never touches CCDB itself -- a o2::framework::Service<> can only be injected into a
/// direct member of the task struct, never into a plain helper class like this one. It only
/// exposes useWeight() so the task knows whether to set up that infrastructure at all (where to
/// load from is purely a loading-mechanics detail that belongs with the loading code, i.e. a
/// task-level Configurable -- not here), and setEfficiencyHistograms() for the task to hand down
/// the already CCDB-loaded histograms once (e.g. in its own init()). Shared (not unique) ownership: a single
/// pair task typically owns more than one PairHistManager under the hood (at least one for
/// same-event, one for mixed-event), all reading off the very same two histograms, so the task
/// loads each one once and hands the same shared_ptr to every consumer. From there,
/// setWeight(particle1, particle2) looks the per-pair weight up internally -- called
/// automatically by the parent PairHistManager::setPairKinematicsCommon(), so no per-pair
/// involvement from the builder/task is needed. Defaults to 1 (no-op) whenever useWeight() is
/// false or no histograms were set.
template <auto& prefix>
class PairAngularHistManager
{
 public:
  PairAngularHistManager() = default;
  ~PairAngularHistManager() = default;

  // ConfPairBinning supplies the shared binningDeltaEta/binningDeltaPhi axes; ConfActivation
  // supplies this submanager's own activation flag (plotDeltaEtaDeltaPhi) and weight setting
  // (useWeight).
  template <typename T1, typename T2>
  void init(o2::framework::HistogramRegistry* registry, T1 const& ConfPairBinning, T2 const& ConfActivation)
  {
    mHistogramRegistry = registry;

    mPlotDeltaEtaDeltaPhi = ConfActivation.plotDeltaEtaDeltaPhi.value;
    mUseWeight = ConfActivation.useWeight.value;

    if (mPlotDeltaEtaDeltaPhi) {
      std::string analysisDir = std::string(prefix) + std::string(AnalysisDir);
      mHistogramRegistry->add(analysisDir + getHistNameV2(kDeltaEtaDeltaPhi, AngularHistTable), getHistDesc(kDeltaEtaDeltaPhi, AngularHistTable), getHistType(kDeltaEtaDeltaPhi, AngularHistTable), {ConfPairBinning.binningDeltaPhi, ConfPairBinning.binningDeltaEta});
    }
  }

  // pure mc-truth pair (no reco counterpart, kMc without kReco) -- reuses mPlotDeltaEtaDeltaPhi
  template <typename T1>
  void initMcTruth(T1 const& ConfPairBinning)
  {
    if (!mPlotDeltaEtaDeltaPhi) {
      return;
    }
    std::string mcDir = std::string(prefix) + std::string(McDir);
    mHistogramRegistry->add(mcDir + getHistNameV2(kTrueDeltaEtaDeltaPhi, AngularHistTable), getHistDesc(kTrueDeltaEtaDeltaPhi, AngularHistTable), getHistType(kTrueDeltaEtaDeltaPhi, AngularHistTable), {ConfPairBinning.binningDeltaPhi, ConfPairBinning.binningDeltaEta});
  }

  /// whether the parent needs to compute Delta-eta/Delta-phi for this pair
  [[nodiscard]] bool plotDeltaEtaDeltaPhi() const { return mPlotDeltaEtaDeltaPhi; }

  /// whether the builder/task needs to set up CCDB and load efficiency histograms at all
  [[nodiscard]] bool useWeight() const { return mUseWeight; }

  /// called by the task once (e.g. in its own init()), after it has loaded the per-species
  /// efficiency histograms from CCDB (or a local file) -- only meaningful if useWeight() is
  /// true. Shared ownership (see class comment above); pass nullptr for either (or both) to
  /// disable the per-pair lookup.
  void setEfficiencyHistograms(std::shared_ptr<TH1> effHist1, std::shared_ptr<TH1> effHist2)
  {
    mEffHist1 = std::move(effHist1);
    mEffHist2 = std::move(effHist2);
  }

  /// looks up and caches the per-pair weight (inverse of the product of each particle's
  /// single-particle efficiency, read off the histograms set via setEfficiencyHistograms() --
  /// the standard correction-factor convention: a candidate lost to inefficiency gets
  /// up-weighted to correct the measured spectrum back towards the true one) -- a no-op (stays
  /// at 1) if useWeight() is false or no histograms were ever set, or if either single-particle
  /// efficiency is non-positive (guards against dividing by zero/negative content). Called
  /// automatically by the parent PairHistManager::setPairKinematicsCommon().
  template <typename T1, typename T2>
  void setWeight(T1 const& particle1, T2 const& particle2)
  {
    // reset first -- otherwise a pair that falls through one of the guards below (weight
    // disabled, histograms unset, or a non-positive efficiency lookup) would silently keep
    // whatever weight was last computed for a previous pair
    mWeight = 1.f;
    if (!mUseWeight || !mEffHist1 || !mEffHist2) {
      return;
    }
    float eff1 = mEffHist1->GetBinContent(mEffHist1->FindBin(particle1.pt(), particle1.eta()));
    float eff2 = mEffHist2->GetBinContent(mEffHist2->FindBin(particle2.pt(), particle2.eta()));
    if (eff1 <= 0.f || eff2 <= 0.f) {
      return;
    }
    mWeight = 1.f / (eff1 * eff2);
  }

  // deltaPhi, deltaEta: common pair-level scalars, owned and computed by the parent PairHistManager
  void fill(float deltaPhi, float deltaEta) const
  {
    if (mPlotDeltaEtaDeltaPhi) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kDeltaEtaDeltaPhi, AngularHistTable)), deltaPhi, deltaEta, mWeight);
    }
  }

  // pure mc-truth pair fill (kMc without kReco) -- note: there is no reco-vs-truth (fillMc)
  // counterpart for this histogram today, matching the original behaviour.
  void fillMcTruth(float trueDeltaPhi, float trueDeltaEta) const
  {
    if (mPlotDeltaEtaDeltaPhi) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueDeltaEtaDeltaPhi, AngularHistTable)), trueDeltaPhi, trueDeltaEta, mWeight);
    }
  }

 private:
  o2::framework::HistogramRegistry* mHistogramRegistry = nullptr;

  bool mPlotDeltaEtaDeltaPhi = false;
  bool mUseWeight = false;
  std::shared_ptr<TH1> mEffHist1;
  std::shared_ptr<TH1> mEffHist2;
  float mWeight = 1.f;
};

} // namespace o2::analysis::femto::pairhistmanager
#endif // PWGCF_FEMTO_CORE_PAIRANGULARHISTMANAGER_H_
