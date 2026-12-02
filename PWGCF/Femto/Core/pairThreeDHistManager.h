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

/// \file pairThreeDHistManager.h
/// \brief histogram manager for the 3D (Bertsch-Pratt q_out/q_side/q_long in LCMS) femtoscopy
///        pair histograms, including the event-shape-engineering extensions
/// \author Anton Riedel, TU München, anton.riedel@tum.de
///
/// NOTE: this header relies on AnalysisDir/McDir declared earlier in pairHistManager.h; it is
/// only ever included from there (after that shared section), never on its own.

#ifndef PWGCF_FEMTO_CORE_PAIRTHREEDHISTMANAGER_H_
#define PWGCF_FEMTO_CORE_PAIRTHREEDHISTMANAGER_H_

#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>

#include <array>
#include <string>

namespace o2::analysis::femto::pairhistmanager
{

// enum for the Bertsch-Pratt 3D (q_out/q_side/q_long) pair histograms
enum ThreeDHist {
  // Bertsch-Pratt 3D decomposition in LCMS
  kQout,
  kQside,
  kQlong,
  kQoutVsQsideVsQlong,
  // event shape enginerring
  kQoutVsQsideVsQlongVsMtVsCentVsEventPlaneAngleVsQvector,
  // q in the event-plane frame (see femtomath::rotateToEventPlane):
  // q_x along Psi_EP (in-plane), q_y perpendicular to Psi_EP (out-of-plane), q_z = q_long (beam)
  kQxVsQyVsQzVsMtVsCentVsEventPlaneAngle,
  // reco-vs-mc-truth correlation (requires BOTH a reco pair and matched mc info)
  kTrueQoutVsQout,
  kTrueQsideVsQside,
  kTrueQlongVsQlong,
  // pure mc-truth pair (no reco counterpart, kMc without kReco)
  kTrueQout,
  kTrueQside,
  kTrueQlong,
  kTrueQoutQsideQlong,

  kThreeDHistogramLast
};

// the enum gives the correct index in the array
constexpr std::array<histmanager::HistInfo<ThreeDHist>, kThreeDHistogramLast>
  ThreeDHistTable = {
    {{kQout, o2::framework::HistType::kTH1F, "hQout", "q_{out} in LCMS; q_{out} (GeV/#it{c}); Entries"},
     {kQside, o2::framework::HistType::kTH1F, "hQside", "q_{side} in LCMS; q_{side} (GeV/#it{c}); Entries"},
     {kQlong, o2::framework::HistType::kTH1F, "hQlong", "q_{long} in LCMS; q_{long} (GeV/#it{c}); Entries"},
     {kQoutVsQsideVsQlong, o2::framework::HistType::kCompactTHnSparseF, "hQoutQsideQlong", "Bertsch-Pratt 3D; q_{out} (GeV/#it{c}); q_{side} (GeV/#it{c}); q_{long} (GeV/#it{c})"},
     {kQoutVsQsideVsQlongVsMtVsCentVsEventPlaneAngleVsQvector, o2::framework::HistType::kCompactTHnSparseF, "hQoutVsQsideVsQlongVsMtVsCentVsEventPlaneAngleVsQvector", "Event shape enginering; q_{out} (GeV/#it{c}); q_{side} (GeV/#it{c}); q_{long} (GeV/#it{c}); m_{T} (GeV/#it{c}^{2}); centrality (%); #varphi_{pair} - #Psi_{EP}; q-vector;"},
     {kQxVsQyVsQzVsMtVsCentVsEventPlaneAngle, o2::framework::HistType::kCompactTHnSparseF, "hQxVsQyVsQzVsMtVsCentVsEventPlaneAngle", "Event shape enginering, q in the event-plane frame; q_{x}^{EP} (in-plane) (GeV/#it{c}); q_{y}^{EP} (out-of-plane) (GeV/#it{c}); q_{z} = q_{long} (GeV/#it{c}); m_{T} (GeV/#it{c}^{2}); centrality (%); #varphi_{pair} - #Psi_{EP};"},
     {kTrueQoutVsQout, o2::framework::HistType::kTH2F, "hTrueQoutVsQout", "q_{out,True} vs q_{out}; q_{out,True} (GeV/#it{c}); q_{out} (GeV/#it{c})"},
     {kTrueQsideVsQside, o2::framework::HistType::kTH2F, "hTrueQsideVsQside", "q_{side,True} vs q_{side}; q_{side,True} (GeV/#it{c}); q_{side} (GeV/#it{c})"},
     {kTrueQlongVsQlong, o2::framework::HistType::kTH2F, "hTrueQlongVsQlong", "q_{long,True} vs q_{long}; q_{long,True} (GeV/#it{c}); q_{long} (GeV/#it{c})"},
     {kTrueQout, o2::framework::HistType::kTH1F, "hTrueQout", "q_{out} in LCMS (mc-truth pair); q_{out,True} (GeV/#it{c}); Entries"},
     {kTrueQside, o2::framework::HistType::kTH1F, "hTrueQside", "q_{side} in LCMS (mc-truth pair); q_{side,True} (GeV/#it{c}); Entries"},
     {kTrueQlong, o2::framework::HistType::kTH1F, "hTrueQlong", "q_{long} in LCMS (mc-truth pair); q_{long,True} (GeV/#it{c}); Entries"},
     {kTrueQoutQsideQlong, o2::framework::HistType::kCompactTHnSparseF, "hTrueQoutQsideQlong", "Bertsch-Pratt 3D (mc-truth pair); q_{out,True} (GeV/#it{c}); q_{side,True} (GeV/#it{c}); q_{long,True} (GeV/#it{c})"}}};

/// Bertsch-Pratt 3D decomposition (q_out, q_side, q_long) in LCMS, and the event-shape-engineering
/// extensions built on top of it (vs m_T, centrality, event-plane angle, q-vector).
///
/// All kinematics (q_out/q_side/q_long, event-shape variables) are computed by the parent
/// PairHistManager and passed into fill()/fillMc()/fillMcTruth() -- this manager only owns its
/// activation flags, its enum/histogram table and its histograms.
template <auto& prefix>
class PairThreeDHistManager
{
 public:
  PairThreeDHistManager() = default;
  ~PairThreeDHistManager() = default;

  template <typename T1, typename T2>
  void init(o2::framework::HistogramRegistry* registry, T1 const& ConfPairBinning, T2 const& ConfActivation)
  {
    mHistogramRegistry = registry;

    mPlotBertschPratt = ConfActivation.plotBertschPratt.value;
    mPlotEventShape = ConfActivation.plotEventShape.value;
    mPlotEventShapeEpRotated = ConfActivation.plotEventShapeEpRotated.value;

    std::string analysisDir = std::string(prefix) + std::string(AnalysisDir);
    if (mPlotBertschPratt) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kQout, ThreeDHistTable), getHistDesc(kQout, ThreeDHistTable), getHistType(kQout, ThreeDHistTable), {ConfPairBinning.qout});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kQside, ThreeDHistTable), getHistDesc(kQside, ThreeDHistTable), getHistType(kQside, ThreeDHistTable), {ConfPairBinning.qside});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kQlong, ThreeDHistTable), getHistDesc(kQlong, ThreeDHistTable), getHistType(kQlong, ThreeDHistTable), {ConfPairBinning.qlong});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kQoutVsQsideVsQlong, ThreeDHistTable), getHistDesc(kQoutVsQsideVsQlong, ThreeDHistTable), getHistType(kQoutVsQsideVsQlong, ThreeDHistTable), {ConfPairBinning.qout, ConfPairBinning.qside, ConfPairBinning.qlong});
    }
    if (mPlotEventShape) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kQoutVsQsideVsQlongVsMtVsCentVsEventPlaneAngleVsQvector, ThreeDHistTable), getHistDesc(kQoutVsQsideVsQlongVsMtVsCentVsEventPlaneAngleVsQvector, ThreeDHistTable), getHistType(kQoutVsQsideVsQlongVsMtVsCentVsEventPlaneAngleVsQvector, ThreeDHistTable), {ConfPairBinning.qout, ConfPairBinning.qside, ConfPairBinning.qlong, ConfPairBinning.mt, ConfPairBinning.centrality, ConfPairBinning.eventPlaneAngle, ConfPairBinning.qvector});
    }
    if (mPlotEventShapeEpRotated) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kQxVsQyVsQzVsMtVsCentVsEventPlaneAngle, ThreeDHistTable), getHistDesc(kQxVsQyVsQzVsMtVsCentVsEventPlaneAngle, ThreeDHistTable), getHistType(kQxVsQyVsQzVsMtVsCentVsEventPlaneAngle, ThreeDHistTable), {ConfPairBinning.qout, ConfPairBinning.qside, ConfPairBinning.qlong, ConfPairBinning.mt, ConfPairBinning.centrality, ConfPairBinning.eventPlaneAngle});
    }
  }

  // reco-vs-truth correlation (kReco and kMc both set)
  template <typename T1>
  void initMc(T1 const& ConfPairBinning)
  {
    if (!mPlotBertschPratt) {
      return;
    }
    std::string mcDir = std::string(prefix) + std::string(McDir);
    mHistogramRegistry->add(mcDir + getHistNameV2(kTrueQoutVsQout, ThreeDHistTable), getHistDesc(kTrueQoutVsQout, ThreeDHistTable), getHistType(kTrueQoutVsQout, ThreeDHistTable), {ConfPairBinning.qout, ConfPairBinning.qout});
    mHistogramRegistry->add(mcDir + getHistNameV2(kTrueQsideVsQside, ThreeDHistTable), getHistDesc(kTrueQsideVsQside, ThreeDHistTable), getHistType(kTrueQsideVsQside, ThreeDHistTable), {ConfPairBinning.qside, ConfPairBinning.qside});
    mHistogramRegistry->add(mcDir + getHistNameV2(kTrueQlongVsQlong, ThreeDHistTable), getHistDesc(kTrueQlongVsQlong, ThreeDHistTable), getHistType(kTrueQlongVsQlong, ThreeDHistTable), {ConfPairBinning.qlong, ConfPairBinning.qlong});
  }

  // pure mc-truth pair (no reco counterpart, kMc without kReco) -- reuses mPlotBertschPratt
  template <typename T1>
  void initMcTruth(T1 const& ConfPairBinning)
  {
    if (!mPlotBertschPratt) {
      return;
    }
    std::string mcDir = std::string(prefix) + std::string(McDir);
    mHistogramRegistry->add(mcDir + getHistNameV2(kTrueQout, ThreeDHistTable), getHistDesc(kTrueQout, ThreeDHistTable), getHistType(kTrueQout, ThreeDHistTable), {ConfPairBinning.qout});
    mHistogramRegistry->add(mcDir + getHistNameV2(kTrueQside, ThreeDHistTable), getHistDesc(kTrueQside, ThreeDHistTable), getHistType(kTrueQside, ThreeDHistTable), {ConfPairBinning.qside});
    mHistogramRegistry->add(mcDir + getHistNameV2(kTrueQlong, ThreeDHistTable), getHistDesc(kTrueQlong, ThreeDHistTable), getHistType(kTrueQlong, ThreeDHistTable), {ConfPairBinning.qlong});
    mHistogramRegistry->add(mcDir + getHistNameV2(kTrueQoutQsideQlong, ThreeDHistTable), getHistDesc(kTrueQoutQsideQlong, ThreeDHistTable), getHistType(kTrueQoutQsideQlong, ThreeDHistTable), {ConfPairBinning.qout, ConfPairBinning.qside, ConfPairBinning.qlong});
  }

  [[nodiscard]] bool plotBertschPratt() const { return mPlotBertschPratt; }
  [[nodiscard]] bool plotEventShape() const { return mPlotEventShape; }
  [[nodiscard]] bool plotEventShapeEpRotated() const { return mPlotEventShapeEpRotated; }

  // mt, cent: common pair-level scalars; qOut/qSide/qLong/qxEp/qyEp/qvector/pairPhiFromEventPlaneAngle:
  // computed by the parent PairHistManager (only meaningful if the corresponding plot*() flag is set)
  void fill(float mt, float cent, float qOut, float qSide, float qLong, float qxEp, float qyEp, float qvector, float pairPhiFromEventPlaneAngle) const
  {
    if (mPlotBertschPratt) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kQout, ThreeDHistTable)), qOut);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kQside, ThreeDHistTable)), qSide);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kQlong, ThreeDHistTable)), qLong);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kQoutVsQsideVsQlong, ThreeDHistTable)), qOut, qSide, qLong);
    }
    if (mPlotEventShape) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kQoutVsQsideVsQlongVsMtVsCentVsEventPlaneAngleVsQvector, ThreeDHistTable)), qOut, qSide, qLong, mt, cent, pairPhiFromEventPlaneAngle, qvector);
    }
    if (mPlotEventShapeEpRotated) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kQxVsQyVsQzVsMtVsCentVsEventPlaneAngle, ThreeDHistTable)), qxEp, qyEp, qLong, mt, cent, pairPhiFromEventPlaneAngle);
    }
  }

  // reco-vs-truth correlation fill (kReco and kMc both set); all values owned by the parent
  void fillMc(bool hasMcPair, float trueQout, float qout, float trueQside, float qside, float trueQlong, float qlong) const
  {
    if (hasMcPair && mPlotBertschPratt) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueQoutVsQout, ThreeDHistTable)), trueQout, qout);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueQsideVsQside, ThreeDHistTable)), trueQside, qside);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueQlongVsQlong, ThreeDHistTable)), trueQlong, qlong);
    }
  }

  // pure mc-truth pair fill (kMc without kReco); all values owned by the parent
  void fillMcTruth(float trueQout, float trueQside, float trueQlong) const
  {
    if (mPlotBertschPratt) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueQout, ThreeDHistTable)), trueQout);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueQside, ThreeDHistTable)), trueQside);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueQlong, ThreeDHistTable)), trueQlong);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueQoutQsideQlong, ThreeDHistTable)), trueQout, trueQside, trueQlong);
    }
  }

 private:
  o2::framework::HistogramRegistry* mHistogramRegistry = nullptr;

  bool mPlotBertschPratt = false;
  bool mPlotEventShape = false;
  bool mPlotEventShapeEpRotated = false;
};

} // namespace o2::analysis::femto::pairhistmanager
#endif // PWGCF_FEMTO_CORE_PAIRTHREEDHISTMANAGER_H_
