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

/// \file pairKstarHistManager.h
/// \brief histogram manager for the standard k*-based femtoscopy pair histograms
///        (k*, k_T, m_T, p_T correlations, per-particle reconstructed mass, alpha/beta_lab angles)
/// \author Anton Riedel, TU München, anton.riedel@tum.de
///
/// NOTE: this header relies on AnalysisDir/McDir declared earlier in pairHistManager.h; it is
/// only ever included from there (after that shared section), never on its own.

#ifndef PWGCF_FEMTO_CORE_PAIRKSTARHISTMANAGER_H_
#define PWGCF_FEMTO_CORE_PAIRKSTARHISTMANAGER_H_

#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>

#include <array>
#include <string>

namespace o2::analysis::femto::pairhistmanager
{

// enum for k*-based pair histograms
enum KstarHist {
  // standard 1D
  kKstar,
  kKt,
  kMt,
  // standard 2D
  kPt1VsPt2,
  kPt1VsKstar,
  kPt2VsKstar,
  kPt1VsKt,
  kPt2VsKt,
  kPt1VsMt,
  kPt2VsMt,
  kKstarVsKt,
  kKstarVsMt,
  kKstarVsMult,
  kKstarVsCent,
  // 2D with mass
  kKstarVsMass1,
  kKstarVsMass2,
  kMass1VsMass2,
  // 3D: k* vs kT vs centrality
  kKstarVsKtVsCent,
  // higher dimensions -- multiplicity-only variants (no centrality dimension) were dropped
  // wherever a VsMultVsCent sibling exists; set the centrality axis to 1 bin to recover the
  // old behaviour
  kKstarVsMtVsMultVsCent,
  // higher dimensions with pt
  kKstarVsMtVsPt1VsPt2,
  kKstarVsMtVsPt1VsPt2VsMultVsCent,
  // higher dimensions with mass
  kKstarVsMtVsMass1VsMass2,
  kKstarVsMtVsMass1VsMass2VsMultVsCent,
  // higher dimension with pt and mass
  kKstarVsMtVsMass1VsMass2VsPt1VsPt2,
  kKstarVsMtVsMass1VsMass2VsPt1VsPt2VsMultVsCent,
  // angles
  kAlpha, // angle between pT1 and pT2 of the paritcles in the lab frame
  kAlphaVsKstar,
  kAlphaVsKt,
  kAlphaVsMt,
  kBetaLab, // angle between kT and kstar in lab frame
  kBetaLabVsKstar,
  kBetaLabVsKt,
  kBetaLabVsMt,
  kKstarVsAlphaVsMtVsMultVsCent,
  kKstarVsAlphaVsMtVsPt1VsPt2VsMultVsCent,
  kKstarVsBetaLabVsMtVsMultVsCent,
  kKstarVsBetaLabVsMtVsPt1VsPt2VsMultVsCent,
  // reco-vs-mc-truth correlation (requires BOTH a reco pair and matched mc info)
  kTrueKstarVsKstar,
  kTrueKtVsKt,
  kTrueMtVsMt,
  kTrueMultVsMult,
  kTrueCentVsCent,
  // pure mc-truth pair (no reco counterpart, kMc without kReco)
  kTrueKstar,
  kTrueKt,
  kTrueMt,
  kTruePt1VsPt2,
  kTruePt1VsKstar,
  kTruePt2VsKstar,
  kTruePt1VsKt,
  kTruePt2VsKt,
  kTruePt1VsMt,
  kTruePt2VsMt,
  kTrueKstarVsKt,
  kTrueKstarVsMt,
  kTrueKstarVsMult,
  kTrueKstarVsCent,
  kTrueKstarVsMtVsMultVsCent,
  kTrueKstarVsMtVsPt1VsPt2,
  kTrueKstarVsMtVsPt1VsPt2VsMultVsCent,

  kKstarHistogramLast
};

// the enum gives the correct index in the array
constexpr std::array<histmanager::HistInfo<KstarHist>, kKstarHistogramLast>
  KstarHistTable = {
    {// 1D
     {kKstar, o2::framework::HistType::kTH1F, "hKstar", "k*; k* (GeV/#it{c}); Entries"},
     {kKt, o2::framework::HistType::kTH1F, "hKt", "transverse momentum; k_{T} (GeV/#it{c}); Entries"},
     {kMt, o2::framework::HistType::kTH1F, "hMt", "transverse mass; m_{T} (GeV/#it{c}^{2}); Entries"},
     // 2D
     {kPt1VsPt2, o2::framework::HistType::kTH2F, "hPt1VsPt2", " p_{T,1} vs p_{T,2}; p_{T,1} (GeV/#it{c}); p_{T,2} (GeV/#it{c})"},
     {kPt1VsKstar, o2::framework::HistType::kTH2F, "hPt1VsKstar", "p_{T,1} vs k*; p_{T,1} (GeV/#it{c}); k* (GeV/#it{c})"},
     {kPt2VsKstar, o2::framework::HistType::kTH2F, "hPt2VsKstar", "p_{T,2} vs k*; p_{T,2} (GeV/#it{c}); k* (GeV/#it{c})"},
     {kPt1VsKt, o2::framework::HistType::kTH2F, "hPt1VsKt", "p_{T,1} vs k_{T}; p_{T,1} (GeV/#it{c}); k_{T} (GeV/#it{c})"},
     {kPt2VsKt, o2::framework::HistType::kTH2F, "hPt2VsKt", "p_{T,2} vs k_{T}; p_{T,2} (GeV/#it{c}); k_{T} (GeV/#it{c})"},
     {kPt1VsMt, o2::framework::HistType::kTH2F, "hPt1VsMt", "p_{T,1} vs m_{T}; p_{T,1} (GeV/#it{c}); m_{T} (GeV/#it{c}^{2})"},
     {kPt2VsMt, o2::framework::HistType::kTH2F, "hPt2VsMt", "p_{T,2} vs m_{T}; p_{T,2} (GeV/#it{c}); m_{T} (GeV/#it{c}^{2})"},
     {kKstarVsKt, o2::framework::HistType::kTH2F, "hKstarVsKt", "k* vs k_{T}; k* (GeV/#it{c}); k_{T} (GeV/#it{c})"},
     {kKstarVsMt, o2::framework::HistType::kTH2F, "hKstarVsMt", "k* vs m_{T}; k* (GeV/#it{c}); m_{T} (GeV/#it{c}^{2})"},
     {kKstarVsMult, o2::framework::HistType::kTH2F, "hKstarVsMult", "k* vs Multiplicity; k* (GeV/#it{c}); Multiplicity"},
     {kKstarVsCent, o2::framework::HistType::kTH2F, "hKstarVsCent", "k* vs Centrality (Mult. Percentile); k* (GeV/#it{c}); Centrality (%)"},
     // 2D with mass
     {kKstarVsMass1, o2::framework::HistType::kTH2F, "hKstarVsMass1", "k* vs m_{1}; k* (GeV/#it{c}); m_{1} (GeV/#it{c}^{2})"},
     {kKstarVsMass2, o2::framework::HistType::kTH2F, "hKstarVsMass2", "k* vs m_{2}; k* (GeV/#it{c}); m_{2} (GeV/#it{c}^{2})"},
     {kMass1VsMass2, o2::framework::HistType::kTH2F, "hMass1VsMass2", "m_{1} vs m_{2}; m_{1} (GeV/#it{c}^{2}); m_{2} (GeV/#it{c}^{2})"},
     // n-D
     {kKstarVsKtVsCent, o2::framework::HistType::kCompactTHnSparseF, "hKstarVsKtVsCent", "k* vs k_{T} vs centrality; k* (GeV/#it{c}); k_{T} (GeV/#it{c}); Centrality (%);"},
     {kKstarVsMtVsMultVsCent, o2::framework::HistType::kCompactTHnSparseF, "hKstarVsMtVsMultVsCent", "k* vs m_{T} vs multiplicity vs centrality; k* (GeV/#it{c}); m_{T} (GeV/#it{c}^{2}); Multiplicity; Centrality (%);"},
     // n-D with pt
     {kKstarVsMtVsPt1VsPt2, o2::framework::HistType::kCompactTHnSparseF, "hKstarVsMtVsPt1VsPt2", "k* vs m_{T} vs p_{T,1} vs p_{T,2}; k* (GeV/#it{c}); m_{T} (GeV/#it{c}^{2}); p_{T,1} (GeV/#it{c}); p_{T,2} (GeV/#it{c});"},
     {kKstarVsMtVsPt1VsPt2VsMultVsCent, o2::framework::HistType::kCompactTHnSparseF, "hKstarVsMtVsPt1VsPt2VsMultVsCent", "k* vs m_{T} vs p_{T,1} vs p_{T,2} vs multiplicity vs centrality; k* (GeV/#it{c}); m_{T} (GeV/#it{c}^{2}); p_{T,1} (GeV/#it{c}); p_{T,2} (GeV/#it{c}); Multiplicity; Centrality;"},
     // n-D with mass
     {kKstarVsMtVsMass1VsMass2, o2::framework::HistType::kCompactTHnSparseF, "hKstarVsMtVsMass1VsMass2", "k* vs m_{T} vs m_{1} vs m_{2}; k* (GeV/#it{c}); m_{T} (GeV/#it{c}^{2}); m_{1} (GeV/#it{c}^{2}); m_{2} (GeV/#it{c}^{2});"},
     {kKstarVsMtVsMass1VsMass2VsMultVsCent, o2::framework::HistType::kCompactTHnSparseF, "hKstarVsMtVsMass1VsMass2VsMultVsCent", "k* vs m_{T} vs m_{1} vs m_{2} vs multiplicity vs centrality; k* (GeV/#it{c}); m_{T} (GeV/#it{c}^{2}); m_{1} (GeV/#it{c}^{2}); m_{2} (GeV/#it{c}^{2}); Multiplicity; Centrality (%);"},
     // n-D with pt and mass
     {kKstarVsMtVsMass1VsMass2VsPt1VsPt2, o2::framework::HistType::kCompactTHnSparseF, "hKstarVsMtVsMass1VsMass2VsPt1VsPt2", "k* vs m_{T} vs m_{1} vs m_{2} vs p_{T,1} vs p_{T,2}; k* (GeV/#it{c}); m_{T} (GeV/#it{c}^{2}); m_{1} (GeV/#it{c}^{2}); m_{2} (GeV/#it{c}^{2}); p_{T,1} (GeV/#it{c}); p_{T,2} (GeV/#it{c});"},
     {kKstarVsMtVsMass1VsMass2VsPt1VsPt2VsMultVsCent, o2::framework::HistType::kCompactTHnSparseF, "hKstarVsMtVsMass1VsMass2VsPt1VsPt2VsMultVsCent", "k* vs m_{T} vs m_{1} vs m_{2} vs p_{T,1} vs p_{T,2} vs multiplicity vs centrality; k* (GeV/#it{c}); m_{T} (GeV/#it{c}^{2}); m_{1} (GeV/#it{c}^{2}); m_{2} (GeV/#it{c}^{2}); p_{T,1} (GeV/#it{c}); p_{T,2} (GeV/#it{c}); Multiplicity; Centrality (%);"},
     // angles
     {kAlpha, o2::framework::HistType::kTH1F, "hAlpha", "angle between p_{T,1} and p_{T,2}; #alpha; Entries"},
     {kAlphaVsKstar, o2::framework::HistType::kTH2F, "hAlphaVsKstar", "#alpha vs k*; #alpha; k* (GeV/#it{c})"},
     {kAlphaVsKt, o2::framework::HistType::kTH2F, "hAlphaVsKt", "#alpha vs k_{T}; #alpha; k_{T} (GeV/#it{c})"},
     {kAlphaVsMt, o2::framework::HistType::kTH2F, "hAlphaVsMt", "#alpha vs m_{T}; #alpha; m_{T} (GeV/#it{c}^{2})"},
     {kBetaLab, o2::framework::HistType::kTH1F, "hBetaLab", "angle between k_{T} and k* (lab frame); #beta_{lab}; Entries"},
     {kBetaLabVsKstar, o2::framework::HistType::kTH2F, "hBetaLabVsKstar", "#beta_{lab} vs k*; #beta_{lab}; k* (GeV/#it{c})"},
     {kBetaLabVsKt, o2::framework::HistType::kTH2F, "hBetaLabVsKt", "#beta_{lab} vs k_{T}; #beta_{lab}; k_{T} (GeV/#it{c})"},
     {kBetaLabVsMt, o2::framework::HistType::kTH2F, "hBetaLabVsMt", "#beta_{lab} vs m_{T}; #beta_{lab}; m_{T} (GeV/#it{c}^{2})"},
     {kKstarVsAlphaVsMtVsMultVsCent, o2::framework::HistType::kCompactTHnSparseF, "hKstarVsAlphaVsMtVsMultVsCent", "k* vs #alpha vs m_{T} vs multiplicity vs centrality; k* (GeV/#it{c}); #alpha; m_{T} (GeV/#it{c}^{2}); Multiplicity; Centrality (%);"},
     {kKstarVsAlphaVsMtVsPt1VsPt2VsMultVsCent, o2::framework::HistType::kCompactTHnSparseF, "hKstarVsAlphaVsMtVsPt1VsPt2VsMultVsCent", "k* vs #alpha vs m_{T} vs p_{T,1} vs p_{T,2} vs multiplicity vs centrality; k* (GeV/#it{c}); #alpha; m_{T} (GeV/#it{c}^{2}); p_{T,1} (GeV/#it{c}); p_{T,2} (GeV/#it{c}); Multiplicity; Centrality (%);"},
     {kKstarVsBetaLabVsMtVsMultVsCent, o2::framework::HistType::kCompactTHnSparseF, "hKstarVsBetaLabVsMtVsMultVsCent", "k* vs #beta_{lab} vs m_{T} vs multiplicity vs centrality; k* (GeV/#it{c}); #beta_{lab}; m_{T} (GeV/#it{c}^{2}); Multiplicity; Centrality (%);"},
     {kKstarVsBetaLabVsMtVsPt1VsPt2VsMultVsCent, o2::framework::HistType::kCompactTHnSparseF, "hKstarVsBetaLabVsMtVsPt1VsPt2VsMultVsCent", "k* vs #beta_{lab} vs m_{T} vs p_{T,1} vs p_{T,2} vs multiplicity vs centrality; k* (GeV/#it{c}); #beta_{lab}; m_{T} (GeV/#it{c}^{2}); p_{T,1} (GeV/#it{c}); p_{T,2} (GeV/#it{c}); Multiplicity; Centrality (%);"},
     // reco-vs-mc-truth correlation
     {kTrueKstarVsKstar, o2::framework::HistType::kTH2F, "hTrueKstarVsKstar", "k*_{True} vs k*; k*_{True} (GeV/#it{c});  k* (GeV/#it{c})"},
     {kTrueKtVsKt, o2::framework::HistType::kTH2F, "hTrueKtVsKt", "k_{T,True} vs k_{T}; k_{T,True} (GeV/#it{c});  k_{T} (GeV/#it{c})"},
     {kTrueMtVsMt, o2::framework::HistType::kTH2F, "hTrueMtVsMt", "m_{T,True} vs m_{T}; m_{T,True} (GeV/#it{c}^{2}); m_{T} (GeV/#it{c}^{2})"},
     {kTrueMultVsMult, o2::framework::HistType::kTH2F, "hTrueMultVsMult", "Multiplicity_{True} vs Multiplicity; Multiplicity_{True} ;  Multiplicity"},
     {kTrueCentVsCent, o2::framework::HistType::kTH2F, "hTrueCentVsCent", "Centrality_{True} vs Centrality; Centrality_{True} (%); Centrality (%)"},
     // pure mc-truth pair (no reco counterpart)
     {kTrueKstar, o2::framework::HistType::kTH1F, "hTrueKstar", "k* (mc-truth pair); k*_{True} (GeV/#it{c}); Entries"},
     {kTrueKt, o2::framework::HistType::kTH1F, "hTrueKt", "transverse momentum (mc-truth pair); k_{T,True} (GeV/#it{c}); Entries"},
     {kTrueMt, o2::framework::HistType::kTH1F, "hTrueMt", "transverse mass (mc-truth pair); m_{T,True} (GeV/#it{c}^{2}); Entries"},
     {kTruePt1VsPt2, o2::framework::HistType::kTH2F, "hTruePt1VsPt2", "p_{T,1} vs p_{T,2} (mc-truth pair); p_{T,1,True} (GeV/#it{c}); p_{T,2,True} (GeV/#it{c})"},
     {kTruePt1VsKstar, o2::framework::HistType::kTH2F, "hTruePt1VsKstar", "p_{T,1} vs k* (mc-truth pair); p_{T,1,True} (GeV/#it{c}); k*_{True} (GeV/#it{c})"},
     {kTruePt2VsKstar, o2::framework::HistType::kTH2F, "hTruePt2VsKstar", "p_{T,2} vs k* (mc-truth pair); p_{T,2,True} (GeV/#it{c}); k*_{True} (GeV/#it{c})"},
     {kTruePt1VsKt, o2::framework::HistType::kTH2F, "hTruePt1VsKt", "p_{T,1} vs k_{T} (mc-truth pair); p_{T,1,True} (GeV/#it{c}); k_{T,True} (GeV/#it{c})"},
     {kTruePt2VsKt, o2::framework::HistType::kTH2F, "hTruePt2VsKt", "p_{T,2} vs k_{T} (mc-truth pair); p_{T,2,True} (GeV/#it{c}); k_{T,True} (GeV/#it{c})"},
     {kTruePt1VsMt, o2::framework::HistType::kTH2F, "hTruePt1VsMt", "p_{T,1} vs m_{T} (mc-truth pair); p_{T,1,True} (GeV/#it{c}); m_{T,True} (GeV/#it{c}^{2})"},
     {kTruePt2VsMt, o2::framework::HistType::kTH2F, "hTruePt2VsMt", "p_{T,2} vs m_{T} (mc-truth pair); p_{T,2,True} (GeV/#it{c}); m_{T,True} (GeV/#it{c}^{2})"},
     {kTrueKstarVsKt, o2::framework::HistType::kTH2F, "hTrueKstarVsKt", "k* vs k_{T} (mc-truth pair); k*_{True} (GeV/#it{c}); k_{T,True} (GeV/#it{c})"},
     {kTrueKstarVsMt, o2::framework::HistType::kTH2F, "hTrueKstarVsMt", "k* vs m_{T} (mc-truth pair); k*_{True} (GeV/#it{c}); m_{T,True} (GeV/#it{c}^{2})"},
     {kTrueKstarVsMult, o2::framework::HistType::kTH2F, "hTrueKstarVsMult", "k* vs Multiplicity (mc-truth pair); k*_{True} (GeV/#it{c}); Multiplicity_{True}"},
     {kTrueKstarVsCent, o2::framework::HistType::kTH2F, "hTrueKstarVsCent", "k* vs Centrality (mc-truth pair); k*_{True} (GeV/#it{c}); Centrality_{True} (%)"},
     {kTrueKstarVsMtVsMultVsCent, o2::framework::HistType::kCompactTHnSparseF, "hTrueKstarVsMtVsMultVsCent", "k* vs m_{T} vs multiplicity vs centrality (mc-truth pair); k*_{True} (GeV/#it{c}); m_{T,True} (GeV/#it{c}^{2}); Multiplicity_{True}; Centrality_{True} (%);"},
     {kTrueKstarVsMtVsPt1VsPt2, o2::framework::HistType::kCompactTHnSparseF, "hTrueKstarVsMtVsPt1VsPt2", "k* vs m_{T} vs p_{T,1} vs p_{T,2} (mc-truth pair); k*_{True} (GeV/#it{c}); m_{T,True} (GeV/#it{c}^{2}); p_{T,1,True} (GeV/#it{c}); p_{T,2,True} (GeV/#it{c});"},
     {kTrueKstarVsMtVsPt1VsPt2VsMultVsCent, o2::framework::HistType::kCompactTHnSparseF, "hTrueKstarVsMtVsPt1VsPt2VsMultVsCent", "k* vs m_{T} vs p_{T,1} vs p_{T,2} vs multiplicity vs centrality (mc-truth pair); k*_{True} (GeV/#it{c}); m_{T,True} (GeV/#it{c}^{2}); p_{T,1,True} (GeV/#it{c}); p_{T,2,True} (GeV/#it{c}); Multiplicity_{True}; Centrality_{True} (%);"}}};

/// Standard k*-based pair histograms: k*, k_T, m_T, p_T correlations, the per-particle
/// reconstructed mass (mass1/mass2) and the alpha/beta_lab angles -- the "normal femtoscopy"
/// part of a pair analysis. Delta-eta/Delta-phi angular correlations live in their own
/// PairAngularHistManager (see pairAngularHistManager.h); the reconstructed-resonance
/// properties (invariant mass, Dalitz plot) live in PairResonanceHistManager (see
/// pairResonanceHistManager.h).
///
/// All kinematics (alpha, beta_lab) are computed by the parent PairHistManager and passed into
/// fill() -- this manager only owns its activation flags, its enum/histogram table and its
/// histograms.
template <auto& prefix>
class PairKstarHistManager
{
 public:
  PairKstarHistManager() = default;
  ~PairKstarHistManager() = default;

  // ConfPairBinning supplies the shared axis binnings; ConfActivation supplies this submanager's
  // own activation flags.
  template <typename T1, typename T2>
  void init(o2::framework::HistogramRegistry* registry, T1 const& ConfPairBinning, T2 const& ConfActivation)
  {
    mHistogramRegistry = registry;

    mPlot1d = ConfActivation.plot1D.value;
    mPlot2d = ConfActivation.plot2D.value;
    mPlotKstarVsKtVsCent = ConfActivation.plotKstarVsKtVsCent.value;
    mPlotKstarVsMtVsMultVsCent = ConfActivation.plotKstarVsMtVsMultVsCent.value;

    mPlotKstarVsMtVsPt1VsPt2 = ConfActivation.plotKstarVsMtVsPt1VsPt2.value;
    mPlotKstarVsMtVsPt1VsPt2VsMultVsCent = ConfActivation.plotKstarVsMtVsPt1VsPt2VsMultVsCent.value;

    mPlotKstarVsMtVsMass1VsMass2 = ConfActivation.plotKstarVsMtVsMass1VsMass2.value;
    mPlotKstarVsMtVsMass1VsMass2VsMultVsCent = ConfActivation.plotKstarVsMtVsMass1VsMass2VsMultVsCent.value;
    mPlotKstarVsMtVsMass1VsMass2VsPt1VsPt2 = ConfActivation.plotKstarVsMtVsMass1VsMass2VsPt1VsPt2.value;
    mPlotKstarVsMtVsMass1VsMass2VsPt1VsPt2VsMultVsCent = ConfActivation.plotKstarVsMtVsMass1VsMass2VsPt1VsPt2VsMultVsCent.value;

    mPlotAlpha = ConfActivation.plotAlpha.value;
    mPlotKstarVsAlphaVsMtVsMultVsCent = ConfActivation.plotKstarVsAlphaVsMtVsMultVsCent.value;
    mPlotKstarVsAlphaVsMtVsPt1VsPt2VsMultVsCent = ConfActivation.plotKstarVsAlphaVsMtVsPt1VsPt2VsMultVsCent.value;
    mPlotBetaLab = ConfActivation.plotBetaLab.value;
    mPlotKstarVsBetaLabVsMtVsMultVsCent = ConfActivation.plotKstarVsBetaLabVsMtVsMultVsCent.value;
    mPlotKstarVsBetaLabVsMtVsPt1VsPt2VsMultVsCent = ConfActivation.plotKstarVsBetaLabVsMtVsPt1VsPt2VsMultVsCent.value;

    std::string analysisDir = std::string(prefix) + std::string(AnalysisDir);
    if (mPlot1d) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstar, KstarHistTable), getHistDesc(kKstar, KstarHistTable), getHistType(kKstar, KstarHistTable), {ConfPairBinning.kstar});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKt, KstarHistTable), getHistDesc(kKt, KstarHistTable), getHistType(kKt, KstarHistTable), {ConfPairBinning.kt});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kMt, KstarHistTable), getHistDesc(kMt, KstarHistTable), getHistType(kMt, KstarHistTable), {ConfPairBinning.mt});
    }
    if (mPlot2d) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kPt1VsPt2, KstarHistTable), getHistDesc(kPt1VsPt2, KstarHistTable), getHistType(kPt1VsPt2, KstarHistTable), {ConfPairBinning.pt1, ConfPairBinning.pt2});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kPt1VsKstar, KstarHistTable), getHistDesc(kPt1VsKstar, KstarHistTable), getHistType(kPt1VsKstar, KstarHistTable), {ConfPairBinning.pt1, ConfPairBinning.kstar});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kPt2VsKstar, KstarHistTable), getHistDesc(kPt2VsKstar, KstarHistTable), getHistType(kPt2VsKstar, KstarHistTable), {ConfPairBinning.pt2, ConfPairBinning.kstar});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kPt1VsKt, KstarHistTable), getHistDesc(kPt1VsKt, KstarHistTable), getHistType(kPt1VsKt, KstarHistTable), {ConfPairBinning.pt1, ConfPairBinning.kt});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kPt2VsKt, KstarHistTable), getHistDesc(kPt2VsKt, KstarHistTable), getHistType(kPt2VsKt, KstarHistTable), {ConfPairBinning.pt2, ConfPairBinning.kt});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kPt1VsMt, KstarHistTable), getHistDesc(kPt1VsMt, KstarHistTable), getHistType(kPt1VsMt, KstarHistTable), {ConfPairBinning.pt1, ConfPairBinning.mt});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kPt2VsMt, KstarHistTable), getHistDesc(kPt2VsMt, KstarHistTable), getHistType(kPt2VsMt, KstarHistTable), {ConfPairBinning.pt2, ConfPairBinning.mt});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstarVsKt, KstarHistTable), getHistDesc(kKstarVsKt, KstarHistTable), getHistType(kKstarVsKt, KstarHistTable), {ConfPairBinning.kstar, ConfPairBinning.kt});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstarVsMt, KstarHistTable), getHistDesc(kKstarVsMt, KstarHistTable), getHistType(kKstarVsMt, KstarHistTable), {ConfPairBinning.kstar, ConfPairBinning.mt});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstarVsMult, KstarHistTable), getHistDesc(kKstarVsMult, KstarHistTable), getHistType(kKstarVsMult, KstarHistTable), {ConfPairBinning.kstar, ConfPairBinning.multiplicity});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstarVsCent, KstarHistTable), getHistDesc(kKstarVsCent, KstarHistTable), getHistType(kKstarVsCent, KstarHistTable), {ConfPairBinning.kstar, ConfPairBinning.centrality});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstarVsMass1, KstarHistTable), getHistDesc(kKstarVsMass1, KstarHistTable), getHistType(kKstarVsMass1, KstarHistTable), {ConfPairBinning.kstar, ConfPairBinning.mass1});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstarVsMass2, KstarHistTable), getHistDesc(kKstarVsMass2, KstarHistTable), getHistType(kKstarVsMass2, KstarHistTable), {ConfPairBinning.kstar, ConfPairBinning.mass2});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kMass1VsMass2, KstarHistTable), getHistDesc(kMass1VsMass2, KstarHistTable), getHistType(kMass1VsMass2, KstarHistTable), {ConfPairBinning.mass1, ConfPairBinning.mass2});
    }

    // higher dimensional histograms -- multiplicity-only variants were dropped wherever a
    // VsMultVsCent sibling exists; set the centrality axis to 1 bin to recover that behaviour
    if (mPlotKstarVsKtVsCent) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstarVsKtVsCent, KstarHistTable), getHistDesc(kKstarVsKtVsCent, KstarHistTable), getHistType(kKstarVsKtVsCent, KstarHistTable), {ConfPairBinning.kstar, ConfPairBinning.kt, ConfPairBinning.centrality});
    }
    if (mPlotKstarVsMtVsMultVsCent) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstarVsMtVsMultVsCent, KstarHistTable), getHistDesc(kKstarVsMtVsMultVsCent, KstarHistTable), getHistType(kKstarVsMtVsMultVsCent, KstarHistTable), {ConfPairBinning.kstar, ConfPairBinning.mt, ConfPairBinning.multiplicity, ConfPairBinning.centrality});
    }
    if (mPlotKstarVsMtVsPt1VsPt2) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstarVsMtVsPt1VsPt2, KstarHistTable), getHistDesc(kKstarVsMtVsPt1VsPt2, KstarHistTable), getHistType(kKstarVsMtVsPt1VsPt2, KstarHistTable), {ConfPairBinning.kstar, ConfPairBinning.mt, ConfPairBinning.pt1, ConfPairBinning.pt2});
    }
    if (mPlotKstarVsMtVsPt1VsPt2VsMultVsCent) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstarVsMtVsPt1VsPt2VsMultVsCent, KstarHistTable), getHistDesc(kKstarVsMtVsPt1VsPt2VsMultVsCent, KstarHistTable), getHistType(kKstarVsMtVsPt1VsPt2VsMultVsCent, KstarHistTable), {ConfPairBinning.kstar, ConfPairBinning.mt, ConfPairBinning.pt1, ConfPairBinning.pt2, ConfPairBinning.multiplicity, ConfPairBinning.centrality});
    }
    if (mPlotKstarVsMtVsMass1VsMass2) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstarVsMtVsMass1VsMass2, KstarHistTable), getHistDesc(kKstarVsMtVsMass1VsMass2, KstarHistTable), getHistType(kKstarVsMtVsMass1VsMass2, KstarHistTable), {ConfPairBinning.kstar, ConfPairBinning.mt, ConfPairBinning.mass1, ConfPairBinning.mass2});
    }
    if (mPlotKstarVsMtVsMass1VsMass2VsMultVsCent) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstarVsMtVsMass1VsMass2VsMultVsCent, KstarHistTable), getHistDesc(kKstarVsMtVsMass1VsMass2VsMultVsCent, KstarHistTable), getHistType(kKstarVsMtVsMass1VsMass2VsMultVsCent, KstarHistTable), {ConfPairBinning.kstar, ConfPairBinning.mt, ConfPairBinning.mass1, ConfPairBinning.mass2, ConfPairBinning.multiplicity, ConfPairBinning.centrality});
    }
    if (mPlotKstarVsMtVsMass1VsMass2VsPt1VsPt2) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstarVsMtVsMass1VsMass2VsPt1VsPt2, KstarHistTable), getHistDesc(kKstarVsMtVsMass1VsMass2VsPt1VsPt2, KstarHistTable), getHistType(kKstarVsMtVsMass1VsMass2VsPt1VsPt2, KstarHistTable), {ConfPairBinning.kstar, ConfPairBinning.mt, ConfPairBinning.mass1, ConfPairBinning.mass2, ConfPairBinning.pt1, ConfPairBinning.pt2});
    }
    if (mPlotKstarVsMtVsMass1VsMass2VsPt1VsPt2VsMultVsCent) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstarVsMtVsMass1VsMass2VsPt1VsPt2VsMultVsCent, KstarHistTable), getHistDesc(kKstarVsMtVsMass1VsMass2VsPt1VsPt2VsMultVsCent, KstarHistTable), getHistType(kKstarVsMtVsMass1VsMass2VsPt1VsPt2VsMultVsCent, KstarHistTable), {ConfPairBinning.kstar, ConfPairBinning.mt, ConfPairBinning.mass1, ConfPairBinning.mass2, ConfPairBinning.pt1, ConfPairBinning.pt2, ConfPairBinning.multiplicity, ConfPairBinning.centrality});
    }

    if (mPlotAlpha) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kAlpha, KstarHistTable), getHistDesc(kAlpha, KstarHistTable), getHistType(kAlpha, KstarHistTable), {ConfPairBinning.alpha});
      if (mPlot2d) {
        mHistogramRegistry->add(analysisDir + getHistNameV2(kAlphaVsKstar, KstarHistTable), getHistDesc(kAlphaVsKstar, KstarHistTable), getHistType(kAlphaVsKstar, KstarHistTable), {ConfPairBinning.alpha, ConfPairBinning.kstar});
        mHistogramRegistry->add(analysisDir + getHistNameV2(kAlphaVsKt, KstarHistTable), getHistDesc(kAlphaVsKt, KstarHistTable), getHistType(kAlphaVsKt, KstarHistTable), {ConfPairBinning.alpha, ConfPairBinning.kt});
        mHistogramRegistry->add(analysisDir + getHistNameV2(kAlphaVsMt, KstarHistTable), getHistDesc(kAlphaVsMt, KstarHistTable), getHistType(kAlphaVsMt, KstarHistTable), {ConfPairBinning.alpha, ConfPairBinning.mt});
      }
    }
    if (mPlotKstarVsAlphaVsMtVsMultVsCent) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstarVsAlphaVsMtVsMultVsCent, KstarHistTable), getHistDesc(kKstarVsAlphaVsMtVsMultVsCent, KstarHistTable), getHistType(kKstarVsAlphaVsMtVsMultVsCent, KstarHistTable), {ConfPairBinning.kstar, ConfPairBinning.alpha, ConfPairBinning.mt, ConfPairBinning.multiplicity, ConfPairBinning.centrality});
    }
    if (mPlotKstarVsAlphaVsMtVsPt1VsPt2VsMultVsCent) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstarVsAlphaVsMtVsPt1VsPt2VsMultVsCent, KstarHistTable), getHistDesc(kKstarVsAlphaVsMtVsPt1VsPt2VsMultVsCent, KstarHistTable), getHistType(kKstarVsAlphaVsMtVsPt1VsPt2VsMultVsCent, KstarHistTable), {ConfPairBinning.kstar, ConfPairBinning.alpha, ConfPairBinning.mt, ConfPairBinning.pt1, ConfPairBinning.pt2, ConfPairBinning.multiplicity, ConfPairBinning.centrality});
    }
    if (mPlotBetaLab) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kBetaLab, KstarHistTable), getHistDesc(kBetaLab, KstarHistTable), getHistType(kBetaLab, KstarHistTable), {ConfPairBinning.betaLab});
      if (mPlot2d) {
        mHistogramRegistry->add(analysisDir + getHistNameV2(kBetaLabVsKstar, KstarHistTable), getHistDesc(kBetaLabVsKstar, KstarHistTable), getHistType(kBetaLabVsKstar, KstarHistTable), {ConfPairBinning.betaLab, ConfPairBinning.kstar});
        mHistogramRegistry->add(analysisDir + getHistNameV2(kBetaLabVsKt, KstarHistTable), getHistDesc(kBetaLabVsKt, KstarHistTable), getHistType(kBetaLabVsKt, KstarHistTable), {ConfPairBinning.betaLab, ConfPairBinning.kt});
        mHistogramRegistry->add(analysisDir + getHistNameV2(kBetaLabVsMt, KstarHistTable), getHistDesc(kBetaLabVsMt, KstarHistTable), getHistType(kBetaLabVsMt, KstarHistTable), {ConfPairBinning.betaLab, ConfPairBinning.mt});
      }
    }
    if (mPlotKstarVsBetaLabVsMtVsMultVsCent) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstarVsBetaLabVsMtVsMultVsCent, KstarHistTable), getHistDesc(kKstarVsBetaLabVsMtVsMultVsCent, KstarHistTable), getHistType(kKstarVsBetaLabVsMtVsMultVsCent, KstarHistTable), {ConfPairBinning.kstar, ConfPairBinning.betaLab, ConfPairBinning.mt, ConfPairBinning.multiplicity, ConfPairBinning.centrality});
    }
    if (mPlotKstarVsBetaLabVsMtVsPt1VsPt2VsMultVsCent) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstarVsBetaLabVsMtVsPt1VsPt2VsMultVsCent, KstarHistTable), getHistDesc(kKstarVsBetaLabVsMtVsPt1VsPt2VsMultVsCent, KstarHistTable), getHistType(kKstarVsBetaLabVsMtVsPt1VsPt2VsMultVsCent, KstarHistTable), {ConfPairBinning.kstar, ConfPairBinning.betaLab, ConfPairBinning.mt, ConfPairBinning.pt1, ConfPairBinning.pt2, ConfPairBinning.multiplicity, ConfPairBinning.centrality});
    }
  }

  // reco-vs-truth correlation (kReco and kMc both set)
  template <typename T1>
  void initMc(T1 const& ConfPairBinning)
  {
    std::string mcDir = std::string(prefix) + std::string(McDir);
    mHistogramRegistry->add(mcDir + getHistNameV2(kTrueKstarVsKstar, KstarHistTable), getHistDesc(kTrueKstarVsKstar, KstarHistTable), getHistType(kTrueKstarVsKstar, KstarHistTable), {ConfPairBinning.kstar, ConfPairBinning.kstar});
    mHistogramRegistry->add(mcDir + getHistNameV2(kTrueKtVsKt, KstarHistTable), getHistDesc(kTrueKtVsKt, KstarHistTable), getHistType(kTrueKtVsKt, KstarHistTable), {ConfPairBinning.kt, ConfPairBinning.kt});
    mHistogramRegistry->add(mcDir + getHistNameV2(kTrueMtVsMt, KstarHistTable), getHistDesc(kTrueMtVsMt, KstarHistTable), getHistType(kTrueMtVsMt, KstarHistTable), {ConfPairBinning.mt, ConfPairBinning.mt});
    mHistogramRegistry->add(mcDir + getHistNameV2(kTrueMultVsMult, KstarHistTable), getHistDesc(kTrueMultVsMult, KstarHistTable), getHistType(kTrueMultVsMult, KstarHistTable), {ConfPairBinning.multiplicity, ConfPairBinning.multiplicity});
    mHistogramRegistry->add(mcDir + getHistNameV2(kTrueCentVsCent, KstarHistTable), getHistDesc(kTrueCentVsCent, KstarHistTable), getHistType(kTrueCentVsCent, KstarHistTable), {ConfPairBinning.centrality, ConfPairBinning.centrality});
  }

  // pure mc-truth pair (no reco counterpart, kMc without kReco) -- reuses the same
  // mPlot1d/mPlot2d flags as the reco analysis path, since these are histogram-content
  // flags, not mode flags
  template <typename T1>
  void initMcTruth(T1 const& ConfPairBinning)
  {
    std::string mcDir = std::string(prefix) + std::string(McDir);
    if (mPlot1d) {
      mHistogramRegistry->add(mcDir + getHistNameV2(kTrueKstar, KstarHistTable), getHistDesc(kTrueKstar, KstarHistTable), getHistType(kTrueKstar, KstarHistTable), {ConfPairBinning.kstar});
      mHistogramRegistry->add(mcDir + getHistNameV2(kTrueKt, KstarHistTable), getHistDesc(kTrueKt, KstarHistTable), getHistType(kTrueKt, KstarHistTable), {ConfPairBinning.kt});
      mHistogramRegistry->add(mcDir + getHistNameV2(kTrueMt, KstarHistTable), getHistDesc(kTrueMt, KstarHistTable), getHistType(kTrueMt, KstarHistTable), {ConfPairBinning.mt});
    }
    if (mPlot2d) {
      mHistogramRegistry->add(mcDir + getHistNameV2(kTruePt1VsPt2, KstarHistTable), getHistDesc(kTruePt1VsPt2, KstarHistTable), getHistType(kTruePt1VsPt2, KstarHistTable), {ConfPairBinning.pt1, ConfPairBinning.pt2});
      mHistogramRegistry->add(mcDir + getHistNameV2(kTruePt1VsKstar, KstarHistTable), getHistDesc(kTruePt1VsKstar, KstarHistTable), getHistType(kTruePt1VsKstar, KstarHistTable), {ConfPairBinning.pt1, ConfPairBinning.kstar});
      mHistogramRegistry->add(mcDir + getHistNameV2(kTruePt2VsKstar, KstarHistTable), getHistDesc(kTruePt2VsKstar, KstarHistTable), getHistType(kTruePt2VsKstar, KstarHistTable), {ConfPairBinning.pt2, ConfPairBinning.kstar});
      mHistogramRegistry->add(mcDir + getHistNameV2(kTruePt1VsKt, KstarHistTable), getHistDesc(kTruePt1VsKt, KstarHistTable), getHistType(kTruePt1VsKt, KstarHistTable), {ConfPairBinning.pt1, ConfPairBinning.kt});
      mHistogramRegistry->add(mcDir + getHistNameV2(kTruePt2VsKt, KstarHistTable), getHistDesc(kTruePt2VsKt, KstarHistTable), getHistType(kTruePt2VsKt, KstarHistTable), {ConfPairBinning.pt2, ConfPairBinning.kt});
      mHistogramRegistry->add(mcDir + getHistNameV2(kTruePt1VsMt, KstarHistTable), getHistDesc(kTruePt1VsMt, KstarHistTable), getHistType(kTruePt1VsMt, KstarHistTable), {ConfPairBinning.pt1, ConfPairBinning.mt});
      mHistogramRegistry->add(mcDir + getHistNameV2(kTruePt2VsMt, KstarHistTable), getHistDesc(kTruePt2VsMt, KstarHistTable), getHistType(kTruePt2VsMt, KstarHistTable), {ConfPairBinning.pt2, ConfPairBinning.mt});
      mHistogramRegistry->add(mcDir + getHistNameV2(kTrueKstarVsKt, KstarHistTable), getHistDesc(kTrueKstarVsKt, KstarHistTable), getHistType(kTrueKstarVsKt, KstarHistTable), {ConfPairBinning.kstar, ConfPairBinning.kt});
      mHistogramRegistry->add(mcDir + getHistNameV2(kTrueKstarVsMt, KstarHistTable), getHistDesc(kTrueKstarVsMt, KstarHistTable), getHistType(kTrueKstarVsMt, KstarHistTable), {ConfPairBinning.kstar, ConfPairBinning.mt});
      mHistogramRegistry->add(mcDir + getHistNameV2(kTrueKstarVsMult, KstarHistTable), getHistDesc(kTrueKstarVsMult, KstarHistTable), getHistType(kTrueKstarVsMult, KstarHistTable), {ConfPairBinning.kstar, ConfPairBinning.multiplicity});
      mHistogramRegistry->add(mcDir + getHistNameV2(kTrueKstarVsCent, KstarHistTable), getHistDesc(kTrueKstarVsCent, KstarHistTable), getHistType(kTrueKstarVsCent, KstarHistTable), {ConfPairBinning.kstar, ConfPairBinning.centrality});
    }
    if (mPlotKstarVsMtVsMultVsCent) {
      mHistogramRegistry->add(mcDir + getHistNameV2(kTrueKstarVsMtVsMultVsCent, KstarHistTable), getHistDesc(kTrueKstarVsMtVsMultVsCent, KstarHistTable), getHistType(kTrueKstarVsMtVsMultVsCent, KstarHistTable), {ConfPairBinning.kstar, ConfPairBinning.mt, ConfPairBinning.multiplicity, ConfPairBinning.centrality});
    }
    if (mPlotKstarVsMtVsPt1VsPt2) {
      mHistogramRegistry->add(mcDir + getHistNameV2(kTrueKstarVsMtVsPt1VsPt2, KstarHistTable), getHistDesc(kTrueKstarVsMtVsPt1VsPt2, KstarHistTable), getHistType(kTrueKstarVsMtVsPt1VsPt2, KstarHistTable), {ConfPairBinning.kstar, ConfPairBinning.mt, ConfPairBinning.pt1, ConfPairBinning.pt2});
    }
    if (mPlotKstarVsMtVsPt1VsPt2VsMultVsCent) {
      mHistogramRegistry->add(mcDir + getHistNameV2(kTrueKstarVsMtVsPt1VsPt2VsMultVsCent, KstarHistTable), getHistDesc(kTrueKstarVsMtVsPt1VsPt2VsMultVsCent, KstarHistTable), getHistType(kTrueKstarVsMtVsPt1VsPt2VsMultVsCent, KstarHistTable), {ConfPairBinning.kstar, ConfPairBinning.mt, ConfPairBinning.pt1, ConfPairBinning.pt2, ConfPairBinning.multiplicity, ConfPairBinning.centrality});
    }
  }

  /// whether the parent needs to compute the alpha angle for this pair
  [[nodiscard]] bool needsAlpha() const { return mPlotAlpha || mPlotKstarVsAlphaVsMtVsMultVsCent || mPlotKstarVsAlphaVsMtVsPt1VsPt2VsMultVsCent; }
  /// whether the parent needs to compute the beta_lab angle for this pair
  [[nodiscard]] bool needsBetaLab() const { return mPlotBetaLab || mPlotKstarVsBetaLabVsMtVsMultVsCent || mPlotKstarVsBetaLabVsMtVsPt1VsPt2VsMultVsCent; }

  // kstar, kt, mt, mult, cent, pt1, pt2, recoMass1, recoMass2: common pair-level scalars;
  // alpha/betaLab: computed by the parent PairHistManager (only meaningful if
  // needsAlpha()/needsBetaLab() is true)
  void fill(float kstar, float kt, float mt, float mult, float cent, float pt1, float pt2, float recoMass1, float recoMass2, float alpha, float betaLab) const
  {
    if (mPlot1d) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstar, KstarHistTable)), kstar);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kMt, KstarHistTable)), mt);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKt, KstarHistTable)), kt);
    }
    if (mPlot2d) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kPt1VsPt2, KstarHistTable)), pt1, pt2);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kPt1VsKstar, KstarHistTable)), pt1, kstar);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kPt1VsMt, KstarHistTable)), pt1, mt);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kPt1VsKt, KstarHistTable)), pt1, kt);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kPt2VsKstar, KstarHistTable)), pt2, kstar);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kPt2VsMt, KstarHistTable)), pt2, mt);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kPt2VsKt, KstarHistTable)), pt2, kt);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstarVsKt, KstarHistTable)), kstar, kt);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstarVsMt, KstarHistTable)), kstar, mt);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstarVsMult, KstarHistTable)), kstar, mult);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstarVsCent, KstarHistTable)), kstar, cent);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstarVsMass1, KstarHistTable)), kstar, recoMass1);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstarVsMass2, KstarHistTable)), kstar, recoMass2);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kMass1VsMass2, KstarHistTable)), recoMass1, recoMass2);
    }

    if (mPlotKstarVsKtVsCent) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstarVsKtVsCent, KstarHistTable)), kstar, kt, cent);
    }
    if (mPlotKstarVsMtVsMultVsCent) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstarVsMtVsMultVsCent, KstarHistTable)), kstar, mt, mult, cent);
    }
    if (mPlotKstarVsMtVsPt1VsPt2) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstarVsMtVsPt1VsPt2, KstarHistTable)), kstar, mt, pt1, pt2);
    }
    if (mPlotKstarVsMtVsPt1VsPt2VsMultVsCent) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstarVsMtVsPt1VsPt2VsMultVsCent, KstarHistTable)), kstar, mt, pt1, pt2, mult, cent);
    }
    if (mPlotKstarVsMtVsMass1VsMass2) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstarVsMtVsMass1VsMass2, KstarHistTable)), kstar, mt, recoMass1, recoMass2);
    }
    if (mPlotKstarVsMtVsMass1VsMass2VsMultVsCent) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstarVsMtVsMass1VsMass2VsMultVsCent, KstarHistTable)), kstar, mt, recoMass1, recoMass2, mult, cent);
    }
    if (mPlotKstarVsMtVsMass1VsMass2VsPt1VsPt2) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstarVsMtVsMass1VsMass2VsPt1VsPt2, KstarHistTable)), kstar, mt, recoMass1, recoMass2, pt1, pt2);
    }
    if (mPlotKstarVsMtVsMass1VsMass2VsPt1VsPt2VsMultVsCent) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstarVsMtVsMass1VsMass2VsPt1VsPt2VsMultVsCent, KstarHistTable)), kstar, mt, recoMass1, recoMass2, pt1, pt2, mult, cent);
    }

    if (mPlotAlpha) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kAlpha, KstarHistTable)), alpha);
      if (mPlot2d) {
        mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kAlphaVsKstar, KstarHistTable)), alpha, kstar);
        mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kAlphaVsKt, KstarHistTable)), alpha, kt);
        mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kAlphaVsMt, KstarHistTable)), alpha, mt);
      }
    }
    if (mPlotKstarVsAlphaVsMtVsMultVsCent) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstarVsAlphaVsMtVsMultVsCent, KstarHistTable)), kstar, alpha, mt, mult, cent);
    }
    if (mPlotKstarVsAlphaVsMtVsPt1VsPt2VsMultVsCent) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstarVsAlphaVsMtVsPt1VsPt2VsMultVsCent, KstarHistTable)), kstar, alpha, mt, pt1, pt2, mult, cent);
    }
    if (mPlotBetaLab) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kBetaLab, KstarHistTable)), betaLab);
      if (mPlot2d) {
        mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kBetaLabVsKstar, KstarHistTable)), betaLab, kstar);
        mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kBetaLabVsKt, KstarHistTable)), betaLab, kt);
        mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kBetaLabVsMt, KstarHistTable)), betaLab, mt);
      }
    }
    if (mPlotKstarVsBetaLabVsMtVsMultVsCent) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstarVsBetaLabVsMtVsMultVsCent, KstarHistTable)), kstar, betaLab, mt, mult, cent);
    }
    if (mPlotKstarVsBetaLabVsMtVsPt1VsPt2VsMultVsCent) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstarVsBetaLabVsMtVsPt1VsPt2VsMultVsCent, KstarHistTable)), kstar, betaLab, mt, pt1, pt2, mult, cent);
    }
  }

  // reco-vs-truth correlation fill (kReco and kMc both set); all values owned by the parent
  void fillMc(bool hasMcPair, bool hasMcCol, float trueKstar, float kstar, float trueKt, float kt, float trueMt, float mt,
              float trueMult, float mult, float trueCent, float cent) const
  {
    if (hasMcPair) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueKstarVsKstar, KstarHistTable)), trueKstar, kstar);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueKtVsKt, KstarHistTable)), trueKt, kt);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueMtVsMt, KstarHistTable)), trueMt, mt);
    }
    if (hasMcCol) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueMultVsMult, KstarHistTable)), trueMult, mult);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueCentVsCent, KstarHistTable)), trueCent, cent);
    }
  }

  // pure mc-truth pair fill (kMc without kReco); all values owned by the parent
  void fillMcTruth(float trueKstar, float trueKt, float trueMt, float truePt1, float truePt2, float trueMult, float trueCent) const
  {
    if (mPlot1d) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueKstar, KstarHistTable)), trueKstar);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueKt, KstarHistTable)), trueKt);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueMt, KstarHistTable)), trueMt);
    }
    if (mPlot2d) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTruePt1VsPt2, KstarHistTable)), truePt1, truePt2);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTruePt1VsKstar, KstarHistTable)), truePt1, trueKstar);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTruePt2VsKstar, KstarHistTable)), truePt2, trueKstar);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTruePt1VsKt, KstarHistTable)), truePt1, trueKt);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTruePt2VsKt, KstarHistTable)), truePt2, trueKt);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTruePt1VsMt, KstarHistTable)), truePt1, trueMt);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTruePt2VsMt, KstarHistTable)), truePt2, trueMt);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueKstarVsKt, KstarHistTable)), trueKstar, trueKt);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueKstarVsMt, KstarHistTable)), trueKstar, trueMt);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueKstarVsMult, KstarHistTable)), trueKstar, trueMult);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueKstarVsCent, KstarHistTable)), trueKstar, trueCent);
    }
    if (mPlotKstarVsMtVsMultVsCent) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueKstarVsMtVsMultVsCent, KstarHistTable)), trueKstar, trueMt, trueMult, trueCent);
    }
    if (mPlotKstarVsMtVsPt1VsPt2) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueKstarVsMtVsPt1VsPt2, KstarHistTable)), trueKstar, trueMt, truePt1, truePt2);
    }
    if (mPlotKstarVsMtVsPt1VsPt2VsMultVsCent) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueKstarVsMtVsPt1VsPt2VsMultVsCent, KstarHistTable)), trueKstar, trueMt, truePt1, truePt2, trueMult, trueCent);
    }
  }

 private:
  o2::framework::HistogramRegistry* mHistogramRegistry = nullptr;

  bool mPlot1d = true;
  bool mPlot2d = true;

  bool mPlotKstarVsKtVsCent = false;
  bool mPlotKstarVsMtVsMultVsCent = false;

  bool mPlotKstarVsMtVsPt1VsPt2 = false;
  bool mPlotKstarVsMtVsPt1VsPt2VsMultVsCent = false;

  bool mPlotKstarVsMtVsMass1VsMass2 = false;
  bool mPlotKstarVsMtVsMass1VsMass2VsMultVsCent = false;
  bool mPlotKstarVsMtVsMass1VsMass2VsPt1VsPt2 = false;
  bool mPlotKstarVsMtVsMass1VsMass2VsPt1VsPt2VsMultVsCent = false;

  bool mPlotAlpha = false;
  bool mPlotKstarVsAlphaVsMtVsMultVsCent = false;
  bool mPlotKstarVsAlphaVsMtVsPt1VsPt2VsMultVsCent = false;
  bool mPlotBetaLab = false;
  bool mPlotKstarVsBetaLabVsMtVsMultVsCent = false;
  bool mPlotKstarVsBetaLabVsMtVsPt1VsPt2VsMultVsCent = false;
};

} // namespace o2::analysis::femto::pairhistmanager
#endif // PWGCF_FEMTO_CORE_PAIRKSTARHISTMANAGER_H_
