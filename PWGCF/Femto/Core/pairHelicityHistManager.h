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

/// \file pairHelicityHistManager.h
/// \brief histogram manager for helicity-angle-resolved femtoscopy pair histograms (e.g. the
///        Lambda -> p + pi- decay's polarization-sensitive helicity angle)
/// \author Anton Riedel, TU München, anton.riedel@tum.de

#ifndef PWGCF_FEMTO_CORE_PAIRHELICITYHISTMANAGER_H_
#define PWGCF_FEMTO_CORE_PAIRHELICITYHISTMANAGER_H_

#include "PWGCF/Femto/Core/histManager.h"
#include "PWGCF/Femto/Core/pairHistManagerDirs.h"

#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>

#include <array>
#include <string>

namespace o2::analysis::femto::pairhistmanager
{

// enum for helicity-angle-resolved pair histograms -- cos(helicity angle) is a real axis on
// each one, not a discrete split into separate histogram sets. The basic 2D ones are gated by a
// single plotHelicity flag; the n-D ones each get their own flag (same convention as
// ConfKstarActivation's plotKstarVsMtVs... entries).
enum HelicityHist {
  // 2D
  kHelicityVsKstar,
  kHelicityVsKt,
  kHelicityVsMt,
  kHelicityVsMinv,
  kP2VsHelicity,
  // n-D
  kHelicityVsKstarVsMultVsCent,
  kHelicityVsKstarVsPt1VsPt2,
  kHelicityVsKstarVsMass1VsMass2,
  kHelicityVsMtVsMultVsCent,
  // mc: reco vs truth (true decays only)
  kTrueCosThetaVsCosTheta,
  kTrueHelicityVsTrueKstar,
  kHelicityHistogramLast
};

// the enum gives the correct index in the array
constexpr std::array<histmanager::HistInfo<HelicityHist>, kHelicityHistogramLast>
  HelicityHistTable = {
    {{kHelicityVsKstar, o2::framework::HistType::kTH2F, "hHelicityVsKstar", "cos(helicity angle) vs k*; cos(#theta*); k* (GeV/#it{c})"},
     {kHelicityVsKt, o2::framework::HistType::kTH2F, "hHelicityVsKt", "cos(helicity angle) vs k_{T}; cos(#theta*); k_{T} (GeV/#it{c})"},
     {kHelicityVsMt, o2::framework::HistType::kTH2F, "hHelicityVsMt", "cos(helicity angle) vs m_{T}; cos(#theta*); m_{T} (GeV/#it{c}^{2})"},
     {kHelicityVsMinv, o2::framework::HistType::kTH2F, "hHelicityVsMinv", "cos(helicity angle) vs invariant mass; cos(#theta*); m_{Inv} (GeV/#it{c}^{2})"},
     {kP2VsHelicity, o2::framework::HistType::kTH2F, "hP2VsHelicity", "p_{2} vs. cos(helicity angle); p_{2} (GeV/#it{c}); cos(#theta*)"},
     {kHelicityVsKstarVsMultVsCent, o2::framework::HistType::kCompactTHnSparseF, "hHelicityVsKstarVsMultVsCent", "cos(helicity angle) vs k* vs multiplicity vs centrality; cos(#theta*); k* (GeV/#it{c}); Multiplicity; Centrality (%);"},
     {kHelicityVsKstarVsPt1VsPt2, o2::framework::HistType::kCompactTHnSparseF, "hHelicityVsKstarVsPt1VsPt2", "cos(helicity angle) vs k* vs p_{T,1} vs p_{T,2}; cos(#theta*); k* (GeV/#it{c}); p_{T,1} (GeV/#it{c}); p_{T,2} (GeV/#it{c});"},
     {kHelicityVsKstarVsMass1VsMass2, o2::framework::HistType::kCompactTHnSparseF, "hHelicityVsKstarVsMass1VsMass2", "cos(helicity angle) vs k* vs mass_{1} vs mass_{2}; cos(#theta*); k* (GeV/#it{c}); mass_{1} (GeV/#it{c}^{2}); mass_{2} (GeV/#it{c}^{2});"},
     {kHelicityVsMtVsMultVsCent, o2::framework::HistType::kCompactTHnSparseF, "hHelicityVsMtVsMultVsCent", "cos(helicity angle) vs m_{T} vs multiplicity vs centrality; cos(#theta*); m_{T} (GeV/#it{c}^{2}); Multiplicity; Centrality (%);"},
     {kTrueCosThetaVsCosTheta, o2::framework::HistType::kTH2F, "hTrueCosThetaVsCosTheta", "true vs reconstructed cos(helicity angle); cos(#theta*)_{true}; cos(#theta*)_{reco}"},
     {kTrueHelicityVsTrueKstar, o2::framework::HistType::kTH2F, "hTrueHelicityVsTrueKstar", "true cos(helicity angle) vs true k*; cos(#theta*)_{true}; k*_{true} (GeV/#it{c})"}}};

/// Helicity-angle-resolved pair histograms: cos(helicity angle) is handed to fill() (computed by
/// the parent PairHistManager, see femtomath::boostDaughterToRestFrame()) and used directly as an
/// axis -- via ConfPairBinning::cosThetaBins -- on a small set of histograms, rather than
/// duplicating the whole kstar/kt/mt/... correlation family once per discrete window.
template <auto& prefix>
class PairHelicityHistManager
{
 public:
  PairHelicityHistManager() = default;
  ~PairHelicityHistManager() = default;

  // ConfPairBinning supplies the shared kstar/kt/mt/massInv/.../cosThetaBins axes (reusing the
  // same ones as PairKstarHistManager); ConfActivation is always passed (like
  // ConfPairCuts/ConfMixing) -- it simply stays inert wherever helicity analysis doesn't apply
  // (e.g. Track-K0short), no nullable special-casing needed
  template <typename T1, typename T2>
  void init(o2::framework::HistogramRegistry* registry, T1 const& ConfPairBinning, T2 const& ConfActivation)
  {
    mHistogramRegistry = registry;

    mPlotHelicity = ConfActivation.plotHelicity.value;
    mPlotHelicityVsKstarVsMultVsCent = ConfActivation.plotHelicityVsKstarVsMultVsCent.value;
    mPlotHelicityVsKstarVsPt1VsPt2 = ConfActivation.plotHelicityVsKstarVsPt1VsPt2.value;
    mPlotHelicityVsKstarVsMass1VsMass2 = ConfActivation.plotHelicityVsKstarVsMass1VsMass2.value;
    mPlotHelicityVsMtVsMultVsCent = ConfActivation.plotHelicityVsMtVsMultVsCent.value;

    if (!needsCosTheta()) {
      return;
    }

    std::string analysisDir = std::string(prefix) + std::string(AnalysisDir);
    o2::framework::AxisSpec cosThetaAxis = {ConfPairBinning.cosThetaBins};
    o2::framework::AxisSpec cosThetaAxisCont = {ConfPairBinning.cosThetaBinsCont};

    if (mPlotHelicity) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kHelicityVsKstar, HelicityHistTable), getHistDesc(kHelicityVsKstar, HelicityHistTable), getHistType(kHelicityVsKstar, HelicityHistTable), {cosThetaAxis, ConfPairBinning.kstar});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kHelicityVsKt, HelicityHistTable), getHistDesc(kHelicityVsKt, HelicityHistTable), getHistType(kHelicityVsKt, HelicityHistTable), {cosThetaAxis, ConfPairBinning.kt});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kHelicityVsMt, HelicityHistTable), getHistDesc(kHelicityVsMt, HelicityHistTable), getHistType(kHelicityVsMt, HelicityHistTable), {cosThetaAxis, ConfPairBinning.mt});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kHelicityVsMinv, HelicityHistTable), getHistDesc(kHelicityVsMinv, HelicityHistTable), getHistType(kHelicityVsMinv, HelicityHistTable), {cosThetaAxis, ConfPairBinning.massInv});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kP2VsHelicity, HelicityHistTable), getHistDesc(kP2VsHelicity, HelicityHistTable), getHistType(kP2VsHelicity, HelicityHistTable), {ConfPairBinning.p2, cosThetaAxisCont});
    }
    if (mPlotHelicityVsKstarVsMultVsCent) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kHelicityVsKstarVsMultVsCent, HelicityHistTable), getHistDesc(kHelicityVsKstarVsMultVsCent, HelicityHistTable), getHistType(kHelicityVsKstarVsMultVsCent, HelicityHistTable), {cosThetaAxis, ConfPairBinning.kstar, ConfPairBinning.multiplicity, ConfPairBinning.centrality});
    }
    if (mPlotHelicityVsKstarVsPt1VsPt2) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kHelicityVsKstarVsPt1VsPt2, HelicityHistTable), getHistDesc(kHelicityVsKstarVsPt1VsPt2, HelicityHistTable), getHistType(kHelicityVsKstarVsPt1VsPt2, HelicityHistTable), {cosThetaAxis, ConfPairBinning.kstar, ConfPairBinning.pt1, ConfPairBinning.pt2});
    }
    if (mPlotHelicityVsKstarVsMass1VsMass2) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kHelicityVsKstarVsMass1VsMass2, HelicityHistTable), getHistDesc(kHelicityVsKstarVsMass1VsMass2, HelicityHistTable), getHistType(kHelicityVsKstarVsMass1VsMass2, HelicityHistTable), {cosThetaAxis, ConfPairBinning.kstar, ConfPairBinning.mass1, ConfPairBinning.mass2});
    }
    if (mPlotHelicityVsMtVsMultVsCent) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kHelicityVsMtVsMultVsCent, HelicityHistTable), getHistDesc(kHelicityVsMtVsMultVsCent, HelicityHistTable), getHistType(kHelicityVsMtVsMultVsCent, HelicityHistTable), {cosThetaAxis, ConfPairBinning.mt, ConfPairBinning.multiplicity, ConfPairBinning.centrality});
    }
  }

  // reco-vs-truth (kReco and kMc both set), booked whenever any helicity histogram is enabled
  template <typename T1>
  void initMc(T1 const& ConfPairBinning)
  {
    if (!needsCosTheta()) {
      return;
    }
    std::string mcDir = std::string(prefix) + std::string(McDir);
    o2::framework::AxisSpec cosThetaAxis = {ConfPairBinning.cosThetaBins};
    o2::framework::AxisSpec cosThetaAxisCont = {ConfPairBinning.cosThetaBinsCont};
    mHistogramRegistry->add(mcDir + getHistNameV2(kTrueCosThetaVsCosTheta, HelicityHistTable), getHistDesc(kTrueCosThetaVsCosTheta, HelicityHistTable), getHistType(kTrueCosThetaVsCosTheta, HelicityHistTable), {cosThetaAxisCont, cosThetaAxisCont});
    mHistogramRegistry->add(mcDir + getHistNameV2(kTrueHelicityVsTrueKstar, HelicityHistTable), getHistDesc(kTrueHelicityVsTrueKstar, HelicityHistTable), getHistType(kTrueHelicityVsTrueKstar, HelicityHistTable), {cosThetaAxis, ConfPairBinning.kstar});
    mPlotMc = true;
  }

  /// whether the parent needs to compute cos(helicity angle) for this pair at all
  [[nodiscard]] bool needsCosTheta() const
  {
    return mPlotHelicity || mPlotHelicityVsKstarVsMultVsCent || mPlotHelicityVsKstarVsPt1VsPt2 || mPlotHelicityVsKstarVsMass1VsMass2 || mPlotHelicityVsMtVsMultVsCent;
  }

  // cosTheta, kstar/kt/mt/minv, mult/cent, pt1/pt2, mass1/mass2: common pair-level scalars, owned
  // and computed by the parent PairHistManager
  void fill(double cosTheta, float kstar, float kt, float mt, float minv, float mult, float cent, float pt1, float pt2, float p2, float mass1, float mass2) const
  {
    if (mPlotHelicity) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kHelicityVsKstar, HelicityHistTable)), cosTheta, kstar);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kHelicityVsKt, HelicityHistTable)), cosTheta, kt);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kHelicityVsMt, HelicityHistTable)), cosTheta, mt);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kHelicityVsMinv, HelicityHistTable)), cosTheta, minv);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kP2VsHelicity, HelicityHistTable)), p2, cosTheta);
    }
    if (mPlotHelicityVsKstarVsMultVsCent) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kHelicityVsKstarVsMultVsCent, HelicityHistTable)), cosTheta, kstar, mult, cent);
    }
    if (mPlotHelicityVsKstarVsPt1VsPt2) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kHelicityVsKstarVsPt1VsPt2, HelicityHistTable)), cosTheta, kstar, pt1, pt2);
    }
    if (mPlotHelicityVsKstarVsMass1VsMass2) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kHelicityVsKstarVsMass1VsMass2, HelicityHistTable)), cosTheta, kstar, mass1, mass2);
    }
    if (mPlotHelicityVsMtVsMultVsCent) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kHelicityVsMtVsMultVsCent, HelicityHistTable)), cosTheta, mt, mult, cent);
    }
  }

  // reco-vs-truth fill: hasTrueCosTheta is only set for true decays with labelled daughters
  void fillMc(bool hasTrueCosTheta, double trueCosTheta, double cosTheta, float trueKstar) const
  {
    if (!mPlotMc || !hasTrueCosTheta) {
      return;
    }
    mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueCosThetaVsCosTheta, HelicityHistTable)), trueCosTheta, cosTheta);
    mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueHelicityVsTrueKstar, HelicityHistTable)), trueCosTheta, trueKstar);
  }

 private:
  o2::framework::HistogramRegistry* mHistogramRegistry = nullptr;
  bool mPlotMc = false;
  bool mPlotHelicity = false;
  bool mPlotHelicityVsKstarVsMultVsCent = false;
  bool mPlotHelicityVsKstarVsPt1VsPt2 = false;
  bool mPlotHelicityVsKstarVsMass1VsMass2 = false;
  bool mPlotHelicityVsMtVsMultVsCent = false;
};

} // namespace o2::analysis::femto::pairhistmanager
#endif // PWGCF_FEMTO_CORE_PAIRHELICITYHISTMANAGER_H_
