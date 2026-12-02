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

/// \file pairResonanceHistManager.h
/// \brief histogram manager for the properties of a reconstructed resonance formed by the pair:
///        invariant mass, the mother's own (pair) Pt/Eta/Phi, and the Dalitz plot. Per-particle
///        reconstructed mass (mass1/mass2) lives in PairKstarHistManager instead, since it is a
///        per-daughter property rather than a resonance-specific one.
/// \author Anton Riedel, TU München, anton.riedel@tum.de
///
/// NOTE: this header relies on AnalysisDir/McDir declared earlier in pairHistManager.h; it is
/// only ever included from there (after that shared section), never on its own.

#ifndef PWGCF_FEMTO_CORE_PAIRRESONANCEHISTMANAGER_H_
#define PWGCF_FEMTO_CORE_PAIRRESONANCEHISTMANAGER_H_

#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>

#include <array>
#include <string>

namespace o2::analysis::femto::pairhistmanager
{

// enum for resonance-property pair histograms
enum ResonanceHist {
  kMinv,
  // 2D with invariant mass
  kKstarVsMinv,
  kPt1VsMinv,
  kPt2VsMinv,
  // higher dimensions with pt and invariant mass
  kKstarVsMtVsMinvVsPt1VsPt2,
  kKstarVsMtVsMinvVsPt1VsPt2VsMultVsCent,
  // higher dimensions with the mother's own Pt, invariant mass and daughter pt --
  // multiplicity-only variants (no centrality dimension) were dropped wherever a VsMultVsCent
  // sibling exists; set the centrality axis to 1 bin to recover the old behaviour
  kKstarVsMinvVsPairPtVsMult,
  kKstarVsMtVsMinvVsPairPtVsMult,
  kKstarVsMtVsMinvVsPairPtVsPt1VsPt2VsMultVsCent,
  // mother (pair) kinematics: kstar/Minv differential in the reconstructed resonance's own
  // Pt/Eta/Phi, not the two daughters' individually
  kKstarVsMinvVsPairPtVsPairEtaVsPairPhi,
  // dalitz plots
  kDalitz, // between a track and pos/neg daughter of another particle
  // reco-vs-mc-truth correlation (requires BOTH a reco pair and matched mc info)
  kTrueMinvVsMinv,
  // pure mc-truth pair (no reco counterpart, kMc without kReco)
  kTrueMinv1D,

  kResonanceHistogramLast
};

// the enum gives the correct index in the array
constexpr std::array<histmanager::HistInfo<ResonanceHist>, kResonanceHistogramLast>
  ResonanceHistTable = {
    {{kMinv, o2::framework::HistType::kTH1F, "hMinv", "invariant mass; m_{Inv} (GeV/#it{c}^{2}); Entries"},
     {kKstarVsMinv, o2::framework::HistType::kTH2F, "hKstarVsMinv", "k* vs m_{Inv}; k* (GeV/#it{c}); m_{Inv} (GeV/#it{c}^{2})"},
     {kPt1VsMinv, o2::framework::HistType::kTH2F, "hPt1VsMinv", "p_{T,1} vs m_{Inv}; p_{T,1} (GeV/#it{c}); m_{Inv} (GeV/#it{c}^{2})"},
     {kPt2VsMinv, o2::framework::HistType::kTH2F, "hPt2VsMinv", "p_{T,2} vs m_{Inv}; p_{T,2} (GeV/#it{c}); m_{Inv} (GeV/#it{c}^{2})"},
     {kKstarVsMtVsMinvVsPt1VsPt2, o2::framework::HistType::kCompactTHnSparseF, "hKstarVsMtVsMinvVsPt1VsPt2", "k* vs m_{T} vs m_{Inv} vs p_{T,1} vs p_{T,2}; k* (GeV/#it{c}); m_{T} (GeV/#it{c}^{2}); m_{Inv} (GeV/#it{c}^{2}); p_{T,1} (GeV/#it{c}); p_{T,2} (GeV/#it{c});"},
     {kKstarVsMtVsMinvVsPt1VsPt2VsMultVsCent, o2::framework::HistType::kCompactTHnSparseF, "hKstarVsMtVsMinvVsPt1VsPt2VsMultVsCent", "k* vs m_{T} vs m_{Inv} vs p_{T,1} vs p_{T,2} vs multiplicity vs centrality; k* (GeV/#it{c}); m_{T} (GeV/#it{c}^{2}); m_{Inv} (GeV/#it{c}^{2}); p_{T,1} (GeV/#it{c}); p_{T,2} (GeV/#it{c}); Multiplicity; Centrality (%);"},
     {kKstarVsMinvVsPairPtVsMult, o2::framework::HistType::kCompactTHnSparseF, "hKstarVsMinvVsPairPtVsMult", "k* vs m_{Inv} vs mother p_{T} vs multiplicity; k* (GeV/#it{c}); m_{Inv} (GeV/#it{c}^{2}); p_{T}^{mother} (GeV/#it{c}); Multiplicity;"},
     {kKstarVsMtVsMinvVsPairPtVsMult, o2::framework::HistType::kCompactTHnSparseF, "hKstarVsMtVsMinvVsPairPtVsMult", "k* vs m_{T} vs m_{Inv} vs mother p_{T} vs multiplicity; k* (GeV/#it{c}); m_{T} (GeV/#it{c}^{2}); m_{Inv} (GeV/#it{c}^{2}); p_{T}^{mother} (GeV/#it{c}); Multiplicity;"},
     {kKstarVsMtVsMinvVsPairPtVsPt1VsPt2VsMultVsCent, o2::framework::HistType::kCompactTHnSparseF, "hKstarVsMtVsMinvVsPairPtVsPt1VsPt2VsMultVsCent", "k* vs m_{T} vs m_{Inv} vs mother p_{T} vs p_{T,1} vs p_{T,2} vs multiplicity vs centrality; k* (GeV/#it{c}); m_{T} (GeV/#it{c}^{2}); m_{Inv} (GeV/#it{c}^{2}); p_{T}^{mother} (GeV/#it{c}); p_{T,1} (GeV/#it{c}); p_{T,2} (GeV/#it{c}); Multiplicity; Centrality (%);"},
     {kKstarVsMinvVsPairPtVsPairEtaVsPairPhi, o2::framework::HistType::kCompactTHnSparseF, "hKstarVsMinvVsPairPtVsPairEtaVsPairPhi", "k* vs m_{Inv} vs mother p_{T} vs mother #eta vs mother #varphi; k* (GeV/#it{c}); m_{Inv} (GeV/#it{c}^{2}); p_{T}^{mother} (GeV/#it{c}); #eta^{mother}; #varphi^{mother};"},
     {kDalitz, o2::framework::HistType::kCompactTHnSparseF, "hDalitz", "Dalitz plot; k* (GeV/#it{c}); m^{2}_{123} (GeV/#it{c}^{2})^{2}; m^{2}_{12} (GeV/#it{c}^{2})^{2}; m^{2}_{13} (GeV/#it{c}^{2})^{2};"},
     {kTrueMinvVsMinv, o2::framework::HistType::kTH2F, "hTrueMinvVsMinv", "m_{Inv,True} vs m_{Inv}; m_{Inv,True} (GeV/#it{c}^{2}); m_{Inv} (GeV/#it{c}^{2})"},
     {kTrueMinv1D, o2::framework::HistType::kTH1F, "hTrueMinv", "invariant mass (mc-truth pair); m_{Inv,True} (GeV/#it{c}^{2}); Entries"}}};

/// Properties of the (possible) resonance reconstructed from the pair: invariant mass and its
/// correlation with k*/m_T/p_T/multiplicity/centrality, the mother's own (pair) Pt/Eta/Phi
/// (differential in k*/m_{Inv}, standing in for a kt-differential view -- the mother's own Pt is
/// the more natural variable here, as opposed to kt which is a pair-relative-momentum concept),
/// and the Dalitz plot (track + V0/two-track-resonance/charm-hadron daughter pairs).
template <auto& prefix>
class PairResonanceHistManager
{
 public:
  PairResonanceHistManager() = default;
  ~PairResonanceHistManager() = default;

  template <typename T1, typename T2>
  void init(o2::framework::HistogramRegistry* registry, T1 const& ConfPairBinning, T2 const& ConfActivation)
  {
    mHistogramRegistry = registry;

    mPlot1d = ConfActivation.plot1D.value;
    mPlot2d = ConfActivation.plot2D.value;

    mPlotKstarVsMtVsMinvVsPt1VsPt2 = ConfActivation.plotKstarVsMtVsMinv1VsPt1VsPt2.value;
    mPlotKstarVsMtVsMinvVsPt1VsPt2VsMultVsCent = ConfActivation.plotKstarVsMtVsMinv1VsPt1VsPt2VsMultVsCent.value;

    mPlotKstarVsMinvVsPairPtVsMult = ConfActivation.plotKstarVsMinvVsPairPtVsMult.value;
    mPlotKstarVsMtVsMinvVsPairPtVsMult = ConfActivation.plotKstarVsMtVsMinvVsPairPtVsMult.value;
    mPlotKstarVsMtVsMinvVsPairPtVsPt1VsPt2VsMultVsCent = ConfActivation.plotKstarVsMtVsMinvVsPairPtVsPt1VsPt2VsMultVsCent.value;

    mPlotKstarVsMinvVsPairPtVsPairEtaVsPairPhi = ConfActivation.plotKstarVsMinvVsPairPtVsPairEtaVsPairPhi.value;

    mPlotDalitz = ConfActivation.plotDalitz.value;

    std::string analysisDir = std::string(prefix) + std::string(AnalysisDir);
    if (mPlot1d) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kMinv, ResonanceHistTable), getHistDesc(kMinv, ResonanceHistTable), getHistType(kMinv, ResonanceHistTable), {ConfPairBinning.massInv});
    }
    if (mPlot2d) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstarVsMinv, ResonanceHistTable), getHistDesc(kKstarVsMinv, ResonanceHistTable), getHistType(kKstarVsMinv, ResonanceHistTable), {ConfPairBinning.kstar, ConfPairBinning.massInv});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kPt1VsMinv, ResonanceHistTable), getHistDesc(kPt1VsMinv, ResonanceHistTable), getHistType(kPt1VsMinv, ResonanceHistTable), {ConfPairBinning.pt1, ConfPairBinning.massInv});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kPt2VsMinv, ResonanceHistTable), getHistDesc(kPt2VsMinv, ResonanceHistTable), getHistType(kPt2VsMinv, ResonanceHistTable), {ConfPairBinning.pt2, ConfPairBinning.massInv});
    }

    // higher dimensional histograms -- multiplicity-only variants were dropped wherever a
    // VsMultVsCent sibling exists; set the centrality axis to 1 bin to recover that behaviour
    if (mPlotKstarVsMtVsMinvVsPt1VsPt2) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstarVsMtVsMinvVsPt1VsPt2, ResonanceHistTable), getHistDesc(kKstarVsMtVsMinvVsPt1VsPt2, ResonanceHistTable), getHistType(kKstarVsMtVsMinvVsPt1VsPt2, ResonanceHistTable), {ConfPairBinning.kstar, ConfPairBinning.mt, ConfPairBinning.massInv, ConfPairBinning.pt1, ConfPairBinning.pt2});
    }
    if (mPlotKstarVsMtVsMinvVsPt1VsPt2VsMultVsCent) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstarVsMtVsMinvVsPt1VsPt2VsMultVsCent, ResonanceHistTable), getHistDesc(kKstarVsMtVsMinvVsPt1VsPt2VsMultVsCent, ResonanceHistTable), getHistType(kKstarVsMtVsMinvVsPt1VsPt2VsMultVsCent, ResonanceHistTable), {ConfPairBinning.kstar, ConfPairBinning.mt, ConfPairBinning.massInv, ConfPairBinning.pt1, ConfPairBinning.pt2, ConfPairBinning.multiplicity, ConfPairBinning.centrality});
    }

    if (mPlotKstarVsMinvVsPairPtVsMult) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstarVsMinvVsPairPtVsMult, ResonanceHistTable), getHistDesc(kKstarVsMinvVsPairPtVsMult, ResonanceHistTable), getHistType(kKstarVsMinvVsPairPtVsMult, ResonanceHistTable), {ConfPairBinning.kstar, ConfPairBinning.massInv, ConfPairBinning.pairPt, ConfPairBinning.multiplicity});
    }
    if (mPlotKstarVsMtVsMinvVsPairPtVsMult) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstarVsMtVsMinvVsPairPtVsMult, ResonanceHistTable), getHistDesc(kKstarVsMtVsMinvVsPairPtVsMult, ResonanceHistTable), getHistType(kKstarVsMtVsMinvVsPairPtVsMult, ResonanceHistTable), {ConfPairBinning.kstar, ConfPairBinning.mt, ConfPairBinning.massInv, ConfPairBinning.pairPt, ConfPairBinning.multiplicity});
    }
    if (mPlotKstarVsMtVsMinvVsPairPtVsPt1VsPt2VsMultVsCent) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstarVsMtVsMinvVsPairPtVsPt1VsPt2VsMultVsCent, ResonanceHistTable), getHistDesc(kKstarVsMtVsMinvVsPairPtVsPt1VsPt2VsMultVsCent, ResonanceHistTable), getHistType(kKstarVsMtVsMinvVsPairPtVsPt1VsPt2VsMultVsCent, ResonanceHistTable), {ConfPairBinning.kstar, ConfPairBinning.mt, ConfPairBinning.massInv, ConfPairBinning.pairPt, ConfPairBinning.pt1, ConfPairBinning.pt2, ConfPairBinning.multiplicity, ConfPairBinning.centrality});
    }

    if (mPlotKstarVsMinvVsPairPtVsPairEtaVsPairPhi) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstarVsMinvVsPairPtVsPairEtaVsPairPhi, ResonanceHistTable), getHistDesc(kKstarVsMinvVsPairPtVsPairEtaVsPairPhi, ResonanceHistTable), getHistType(kKstarVsMinvVsPairPtVsPairEtaVsPairPhi, ResonanceHistTable), {ConfPairBinning.kstar, ConfPairBinning.massInv, ConfPairBinning.pairPt, ConfPairBinning.pairEta, ConfPairBinning.pairPhi});
    }

    if (mPlotDalitz) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kDalitz, ResonanceHistTable), getHistDesc(kDalitz, ResonanceHistTable), getHistType(kDalitz, ResonanceHistTable), {ConfPairBinning.kstar, ConfPairBinning.dalitzMtot, ConfPairBinning.dalitzM12, ConfPairBinning.dalitzM13});
    }
  }

  // reco-vs-truth correlation (kReco and kMc both set)
  template <typename T1>
  void initMc(T1 const& ConfPairBinning)
  {
    std::string mcDir = std::string(prefix) + std::string(McDir);
    mHistogramRegistry->add(mcDir + getHistNameV2(kTrueMinvVsMinv, ResonanceHistTable), getHistDesc(kTrueMinvVsMinv, ResonanceHistTable), getHistType(kTrueMinvVsMinv, ResonanceHistTable), {ConfPairBinning.massInv, ConfPairBinning.massInv});
  }

  // pure mc-truth pair (no reco counterpart, kMc without kReco) -- reuses mPlot1d
  template <typename T1>
  void initMcTruth(T1 const& ConfPairBinning)
  {
    if (!mPlot1d) {
      return;
    }
    std::string mcDir = std::string(prefix) + std::string(McDir);
    mHistogramRegistry->add(mcDir + getHistNameV2(kTrueMinv1D, ResonanceHistTable), getHistDesc(kTrueMinv1D, ResonanceHistTable), getHistType(kTrueMinv1D, ResonanceHistTable), {ConfPairBinning.massInv});
  }

  /// whether the parent needs to compute the Dalitz-plot (daughter-based) kinematics for this pair
  [[nodiscard]] bool plotDalitz() const { return mPlotDalitz; }

  // kstar, mt, mult, cent, pt1, pt2, massInv, pairPt/pairEta/pairPhi: common pair-level scalars,
  // owned and computed by the parent PairHistManager (unconditionally -- cheap to compute, so
  // not worth gating on whether something currently needs them). mass12/mass13/massTot2 are
  // only meaningful (and only read here) if plotDalitz() is true -- the parent alone has the
  // daughter-track access and the compile-time particle-type information needed for that part.
  void fill(float kstar, float mt, float mult, float cent, float pt1, float pt2, float massInv,
            double mass12 = 0., double mass13 = 0., double massTot2 = 0.,
            float pairPt = 0.f, float pairEta = 0.f, float pairPhi = 0.f) const
  {
    if (mPlot1d) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kMinv, ResonanceHistTable)), massInv);
    }
    if (mPlot2d) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstarVsMinv, ResonanceHistTable)), kstar, massInv);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kPt1VsMinv, ResonanceHistTable)), pt1, massInv);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kPt2VsMinv, ResonanceHistTable)), pt2, massInv);
    }

    if (mPlotKstarVsMtVsMinvVsPt1VsPt2) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstarVsMtVsMinvVsPt1VsPt2, ResonanceHistTable)), kstar, mt, massInv, pt1, pt2);
    }
    if (mPlotKstarVsMtVsMinvVsPt1VsPt2VsMultVsCent) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstarVsMtVsMinvVsPt1VsPt2VsMultVsCent, ResonanceHistTable)), kstar, mt, massInv, pt1, pt2, mult, cent);
    }
    if (mPlotKstarVsMinvVsPairPtVsMult) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstarVsMinvVsPairPtVsMult, ResonanceHistTable)), kstar, massInv, pairPt, mult);
    }
    if (mPlotKstarVsMtVsMinvVsPairPtVsMult) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstarVsMtVsMinvVsPairPtVsMult, ResonanceHistTable)), kstar, mt, massInv, pairPt, mult);
    }
    if (mPlotKstarVsMtVsMinvVsPairPtVsPt1VsPt2VsMultVsCent) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstarVsMtVsMinvVsPairPtVsPt1VsPt2VsMultVsCent, ResonanceHistTable)), kstar, mt, massInv, pairPt, pt1, pt2, mult, cent);
    }
    if (mPlotKstarVsMinvVsPairPtVsPairEtaVsPairPhi) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstarVsMinvVsPairPtVsPairEtaVsPairPhi, ResonanceHistTable)), kstar, massInv, pairPt, pairEta, pairPhi);
    }
    if (mPlotDalitz) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kDalitz, ResonanceHistTable)), kstar, massTot2, mass12, mass13);
    }
  }

  // reco-vs-truth correlation fill (kReco and kMc both set)
  void fillMc(bool hasMcPair, float trueMinv, float massInv) const
  {
    if (hasMcPair) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueMinvVsMinv, ResonanceHistTable)), trueMinv, massInv);
    }
  }

  // pure mc-truth pair fill (kMc without kReco)
  void fillMcTruth(float trueMinv) const
  {
    if (mPlot1d) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueMinv1D, ResonanceHistTable)), trueMinv);
    }
  }

 private:
  o2::framework::HistogramRegistry* mHistogramRegistry = nullptr;

  bool mPlot1d = true;
  bool mPlot2d = true;

  bool mPlotKstarVsMtVsMinvVsPt1VsPt2 = false;
  bool mPlotKstarVsMtVsMinvVsPt1VsPt2VsMultVsCent = false;

  bool mPlotKstarVsMinvVsPairPtVsMult = false;
  bool mPlotKstarVsMtVsMinvVsPairPtVsMult = false;
  bool mPlotKstarVsMtVsMinvVsPairPtVsPt1VsPt2VsMultVsCent = false;

  bool mPlotKstarVsMinvVsPairPtVsPairEtaVsPairPhi = false;

  bool mPlotDalitz = false;
};

} // namespace o2::analysis::femto::pairhistmanager
#endif // PWGCF_FEMTO_CORE_PAIRRESONANCEHISTMANAGER_H_
