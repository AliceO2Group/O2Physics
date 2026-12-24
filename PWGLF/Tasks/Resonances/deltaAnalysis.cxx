// Copyright 2019-2020 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

/// \file deltaAnalysis.cxx
/// \brief  Delta(1232) resonance analysis via proton-pion invariant mass reconstruction with advance PID and background rejection cuts also add efficiency correction and acceptance correction
/// \author Durgesh Bhatt <durgesh.bhatt@cern.ch>

#include "PWGLF/DataModel/mcCentrality.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/Core/RecoDecay.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/ASoAHelpers.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/BinningPolicy.h>
#include <Framework/Configurable.h>
#include <Framework/GroupedCombinations.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <TH1.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <tuple>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::constants::physics;

namespace
{
constexpr float MassProton = o2::constants::physics::MassProton;
constexpr float MassPion = o2::constants::physics::MassPionCharged;
constexpr float MinAbsCharge = 1e-3f;
const std::array<float, 2> kProtonPionMasses{MassProton, MassPion};
constexpr float MinPairMomentum = 1e-6f; // [GeV/c] the pair axis is undefined below this

// Rotation of the vector v by +90 deg about the UNIT vector n (Rodrigues formula, theta = pi/2):
//   v' = v cos(theta) + (n x v) sin(theta) + n (n.v) (1 - cos(theta))   ->   v' = n x v + n (n.v)
// |v'| and the component of v along n are preserved.
inline std::array<float, 3> rotateAboutAxis90(std::array<float, 3> const& v, std::array<float, 3> const& n)
{
  const float nDotV = n[0] * v[0] + n[1] * v[1] + n[2] * v[2];
  return {n[1] * v[2] - n[2] * v[1] + n[0] * nDotV,
          n[2] * v[0] - n[0] * v[2] + n[1] * nDotV,
          n[0] * v[1] - n[1] * v[0] + n[2] * nDotV};
}

// Opening angle between two 3-momenta whose magnitudes are already known.
inline float openingAngle(std::array<float, 3> const& a, float magA, std::array<float, 3> const& b, float magB)
{
  const float cosAngle = std::clamp((a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) / (magA * magB), -1.f, 1.f);
  return std::acos(cosAngle);
}
} // namespace
namespace delta_analysis
{
static constexpr int PdgProton{2212};
static constexpr int PdgPion{211};
static constexpr int PdgDeltaPlusPlus{2224};
static constexpr int PdgDeltaZero{2114};

enum CentEstimator : int {
  kFT0M = 0,
  kFT0A = 1,
  kFT0C = 2,
  kFV0A = 3,
  kNTPV = 4
};
} // namespace delta_analysis

struct DeltaAnalysis {

  SliceCache cache;
  HistogramRegistry histos{"histos", {}, OutputObjHandlingPolicy::AnalysisObject};
  // PDG service used only for truth-level charged-particle identification
  // (see isChargedPrimaryMC() below).
  Service<o2::framework::O2DatabasePDG> pdgDB{};

  struct : ConfigurableGroup {
    Configurable<float> cfgCutVertex{"cfgCutVertex", 10.0f, "Accepted |z-vertex| range [cm]"};
    Configurable<bool> cfgRequireRecoINELgt0{"cfgRequireRecoINELgt0", true, "Require reconstructed INEL>0 event class (at least one PV track in |eta|<1)"};
    Configurable<bool> cfgUseNoSameBunchPileupCut{"cfgUseNoSameBunchPileupCut", false, "Apply kNoSameBunchPileup event selection"};
    Configurable<bool> cfgUseGoodZvtxFT0vsPVCut{"cfgUseGoodZvtxFT0vsPVCut", false, "Apply kIsGoodZvtxFT0vsPV event selection"};
    Configurable<bool> cfgUseGoodITSLayersAll{"cfgUseGoodITSLayersAll", false, "Apply kIsGoodITSLayersAll event selection"};
    Configurable<bool> applyOccupancyInTimeRangeCut{"applyOccupancyInTimeRangeCut", false, "Apply occupancy-in-time-range cut"};
    Configurable<int> cfgOccupancyMin{"cfgOccupancyMin", 0, "Minimum track occupancy in time range"};
    Configurable<int> cfgOccupancyMax{"cfgOccupancyMax", 9999, "Maximum track occupancy in time range"};
    Configurable<int> cfgCentralityEstimator{"cfgCentralityEstimator", 0, "Centrality estimator: 0=FT0M 1=FT0A 2=FT0C 3=FV0A 4=NTPV"};
    Configurable<float> cfgCentMin{"cfgCentMin", 0.f, "Minimum centrality percentile"};
    Configurable<float> cfgCentMax{"cfgCentMax", 100.f, "Maximum centrality percentile"};
    Configurable<bool> cfgUseMCTruthCentrality{"cfgUseMCTruthCentrality", false, "Use MC truth centrality for generated Delta histograms"};
    Configurable<bool> cfgApplyMCTruthINELgt0{"cfgApplyMCTruthINELgt0", true, "Apply truth-level INEL>0 selection to MC generated events"};
  } evSel;

  struct : ConfigurableGroup {
    Configurable<float> cfgCutPt{"cfgCutPt", 0.2f, "Minimum pT of daughter track [GeV/c]"};
    Configurable<float> cfgCutEta{"cfgCutEta", 0.8f, "Maximum |eta| of daughter track"};
    Configurable<float> cfgMinY{"cfgMinY", -0.5f, "Minimum rapidity of reconstructed Delta"};
    Configurable<float> cfgMaxY{"cfgMaxY", 0.5f, "Maximum rapidity of reconstructed Delta"};
    Configurable<int> cfgMinITSClusters{"cfgMinITSClusters", 5, "Minimum ITS clusters"};
    Configurable<int> cfgMinTPCClusters{"cfgMinTPCClusters", 70, "Minimum TPC clusters found"};
    Configurable<int> cfgMinTPCCrossedRows{"cfgMinTPCCrossedRows", 70, "Minimum TPC crossed pad rows"};
    Configurable<float> cfgMinCrossedRowsOverFindable{"cfgMinCrossedRowsOverFindable", 0.8f, "Minimum ratio crossedRows/findableClusters"};
    Configurable<int> cfgMaxTPCSharedClusters{"cfgMaxTPCSharedClusters", 0, "Maximum TPC shared clusters"};
    Configurable<float> cfgMaxTPCChi2NCl{"cfgMaxTPCChi2NCl", 4.0f, "Maximum TPC chi2/NCl"};
    Configurable<float> cfgMaxITSChi2NCl{"cfgMaxITSChi2NCl", 36.0f, "Maximum ITS chi2/NCl"};
    // ── Per-cut ON/OFF switches for the first 7 basic track-quality cuts (all default true) ──
    Configurable<bool> applyITSClusterCut{"applyITSClusterCut", true, "Enable/disable minimum ITS clusters cut"};
    Configurable<bool> applyTPCSharedClusterCut{"applyTPCSharedClusterCut", true, "Enable/disable maximum TPC shared clusters cut"};
    Configurable<bool> applyTPCFoundClusterCut{"applyTPCFoundClusterCut", true, "Enable/disable minimum TPC clusters found cut"};
    Configurable<bool> applyTPCCrossedRowsCut{"applyTPCCrossedRowsCut", true, "Enable/disable minimum TPC crossed rows cut"};
    Configurable<bool> applyTPCCrossedRowsOverFindableCut{"applyTPCCrossedRowsOverFindableCut", true, "Enable/disable minimum TPC crossed rows / findable clusters cut"};
    Configurable<bool> applyTPCChi2NClCut{"applyTPCChi2NClCut", true, "Enable/disable maximum TPC chi2/NCl cut"};
    Configurable<bool> applyITSChi2NClCut{"applyITSChi2NClCut", true, "Enable/disable maximum ITS chi2/NCl cut"};
    Configurable<bool> requirePrimaryTrack{"requirePrimaryTrack", true, "Require isPrimaryTrack flag"};
    Configurable<bool> requireGlobalTrack{"requireGlobalTrack", true, "Require global track (includes the DCA cuts of the standard global-track selection)"};
    Configurable<bool> requireGlobalTrackWoDCA{"requireGlobalTrackWoDCA", false, "Require global track without DCA cuts (isGlobalTrackWoDCA). Mutually exclusive with requireGlobalTrack"};
    Configurable<bool> requirePVContributor{"requirePVContributor", true, "Require PV-contributor flag"};
  } trackCuts;

  struct : ConfigurableGroup {
    Configurable<float> cfgCutDCAz{"cfgCutDCAz", 0.1f, "Maximum |DCAz| for all tracks [cm]"};
    Configurable<std::vector<float>> protonDCAPtBinEdges{"protonDCAPtBinEdges", {0.0f, 0.5f, 1.0f, 2.0f, 1000.f}, "Proton pT bin edges for DCAxy cut [GeV/c]"};
    Configurable<std::vector<float>> protonMaxDCAxyPerPtBin{"protonMaxDCAxyPerPtBin", {0.10f, 0.08f, 0.05f, 0.05f}, "Max |DCAxy| for proton per pT bin [cm]"};
    Configurable<std::vector<float>> pionDCAPtBinEdges{"pionDCAPtBinEdges", {0.0f, 0.5f, 1.0f, 2.0f, 1000.f}, "Pion pT bin edges for DCAxy cut [GeV/c]"};
    Configurable<std::vector<float>> pionMaxDCAxyPerPtBin{"pionMaxDCAxyPerPtBin", {0.20f, 0.15f, 0.10f, 0.08f}, "Max |DCAxy| for pion per pT bin [cm]"};
    Configurable<bool> isApplyPtDepDCAxyCut{"isApplyPtDepDCAxyCut", false, "Use continuous pT-dependent DCAxy cut"};
    Configurable<float> dcaXYConst{"dcaXYConst", 0.0105f, "Constant term of pT-dependent DCAxy cut [cm]"};
    Configurable<float> dcaXYPtCoeff{"dcaXYPtCoeff", 0.035f, "pT-dependent coefficient of DCAxy cut [cm]"};
    Configurable<float> dcaXYPtExponent{"dcaXYPtExponent", 1.1f, "pT exponent of DCAxy cut"};
  } dcaCuts;

  struct : ConfigurableGroup {
    Configurable<bool> useTPCOnlyPID{"useTPCOnlyPID", false, "Use TPC-only PID (ignore TOF even if present)"};
    Configurable<float> tpcNSigmaVetoThreshold{"tpcNSigmaVetoThreshold", 3.0f, "Reject track if TPC nSigma of a competing species is below this value"};
    Configurable<float> tofNSigmaVetoThreshold{"tofNSigmaVetoThreshold", 3.0f, "Reject track if TOF nSigma of a competing species is below this value"};
  } pidShared;

  struct : ConfigurableGroup {
    Configurable<bool> requireTOFForProton{"requireTOFForProton", false, "Require TOF signal for proton candidates"};
    Configurable<float> minProtonMomentum{"minProtonMomentum", 0.f, "Minimum proton momentum for TOF PID [GeV/c]"};
    Configurable<float> minTPCNSigmaProton{"minTPCNSigmaProton", -6.0f, "Minimum (lower bound) TPC nSigma for proton"};
    Configurable<float> minTOFNSigmaProton{"minTOFNSigmaProton", -6.0f, "Minimum (lower bound) TOF nSigma for proton"};
    Configurable<float> minCombinedNSigmaProton{"minCombinedNSigmaProton", -6.0f, "Minimum combined nSigma for proton (asymmetric mode)"};
    Configurable<double> maxTPCNSigmaProton{"maxTPCNSigmaProton", 3.0, "Maximum |TPC nSigma| for proton"};
    Configurable<double> combinedNSigmaCutProton{"combinedNSigmaCutProton", 3.0, "Circular TPC+TOF combined nSigma cut for proton. Negative = asymmetric mode."};
    Configurable<std::vector<float>> protonTPCPIDMomentumBins{"protonTPCPIDMomentumBins", {0.f, 0.5f, 0.7f, 0.8f}, "Proton TPC PID momentum bin edges [GeV/c]"};
    Configurable<std::vector<float>> protonTPCNSigmaCutPerBin{"protonTPCNSigmaCutPerBin", {5.f, 3.5f, 2.5f}, "Maximum TPC nSigma for proton per momentum bin"};
    Configurable<std::vector<float>> protonTOFPIDMomentumBins{"protonTOFPIDMomentumBins", {0.f, 999.f}, "Proton TOF PID momentum bin edges [GeV/c]"};
    Configurable<std::vector<float>> protonTOFNSigmaCutPerBin{"protonTOFNSigmaCutPerBin", {3.0f}, "Maximum TOF nSigma for proton per momentum bin"};
    Configurable<float> shiftInNsigmaTOFProton{"shiftInNsigmaTOFProton", 0.0f, "Shift applied to proton TOF nSigma"};
  } protonPID;

  struct : ConfigurableGroup {
    Configurable<bool> requireTOFForPion{"requireTOFForPion", false, "Require TOF signal for pion candidates"};
    Configurable<float> minPionMomentum{"minPionMomentum", 0.f, "Minimum pion momentum for TOF PID [GeV/c]"};
    Configurable<float> minTPCNSigmaPion{"minTPCNSigmaPion", -6.0f, "Minimum (lower bound) TPC nSigma for pion"};
    Configurable<float> minTOFNSigmaPion{"minTOFNSigmaPion", -6.0f, "Minimum (lower bound) TOF nSigma for pion"};
    Configurable<float> minCombinedNSigmaPion{"minCombinedNSigmaPion", -6.0f, "Minimum combined nSigma for pion (asymmetric mode)"};
    Configurable<double> maxTPCNSigmaPion{"maxTPCNSigmaPion", 3.0, "Maximum |TPC nSigma| for pion"};
    Configurable<double> combinedNSigmaCutPion{"combinedNSigmaCutPion", 3.0, "Circular TPC+TOF combined nSigma cut for pion. Negative = asymmetric mode."};
    Configurable<std::vector<float>> pionTPCPIDMomentumBins{"pionTPCPIDMomentumBins", {0.f, 0.25f, 0.4f, 0.5f}, "Pion TPC PID momentum bin edges [GeV/c]"};
    Configurable<std::vector<float>> pionTPCNSigmaCutPerBin{"pionTPCNSigmaCutPerBin", {5.f, 3.5f, 2.5f}, "Maximum TPC nSigma for pion per momentum bin"};
    Configurable<std::vector<float>> pionTOFPIDMomentumBins{"pionTOFPIDMomentumBins", {0.f, 999.f}, "Pion TOF PID momentum bin edges [GeV/c]"};
    Configurable<std::vector<float>> pionTOFNSigmaCutPerBin{"pionTOFNSigmaCutPerBin", {3.0f}, "Maximum TOF nSigma for pion per momentum bin"};
    Configurable<float> shiftInNsigmaTOFPion{"shiftInNsigmaTOFPion", 0.0f, "Shift applied to pion TOF nSigma"};
  } pionPID;

  struct : ConfigurableGroup {
    Configurable<bool> applyDeepAngleCut{"applyDeepAngleCut", false, "Apply minimum opening-angle cut (removes split-track background)"};
    Configurable<double> deepAngleCutValue{"deepAngleCutValue", 0.04, "Minimum opening angle between proton and pion [rad]"};
  } pairCuts;

  struct : ConfigurableGroup {
    Configurable<int> cfgNoMixedEvents{"cfgNoMixedEvents", 5, "Number of mixed events per signal event"};
    Configurable<bool> enableMCEventMixing{"enableMCEventMixing", false, "Enable event mixing for reconstructed MC (independent of the DATA event-mixing switch)"};
  } mixingCfg;

  struct : ConfigurableGroup {
    Configurable<bool> enableRotationalBackground{"enableRotationalBackground", true, "Compute rotational background by rotating pion phi near PI"};
    Configurable<int> numberOfRotations{"numberOfRotations", 5, "Number of pion-phi rotations for background"};
    Configurable<float> rotationAngleWindow{"rotationAngleWindow", 1.f, "Pion rotated by angles within PI +/- PI/rotationAngleWindow"};
    Configurable<bool> applyRotationWeight{"applyRotationWeight", false, "Weight rotated pairs by 1/numberOfRotations"};
    // Momentum-axis rotational background (independent of the pion-phi rotation above).
    Configurable<bool> enableMomentumAxisRotation{"enableMomentumAxisRotation", false, "Compute momentum-axis rotational background: both daughters are rotated by 90 deg about the pair momentum and each is paired with a third same-event track of the same charge as the daughter it replaces"};
    Configurable<bool> applyMomentumRotationWeight{"applyMomentumRotationWeight", false, "Weight momentum-axis rotated pairs by 1/(number of third tracks used for that real pair), so every real pair contributes a total weight of 1"};
  } rotBkg;

  struct : ConfigurableGroup {
    // Fixed-width {nBins, min, max} or variable-width {VARIABLE_WIDTH, edge0, edge1, ...}; both can be set from the JSON config.
    ConfigurableAxis cfgPtAxis{"cfgPtAxis", {50, 0.0, 12.0}, "p_{T} (GeV/c)"};
    ConfigurableAxis cfgMassAxis{"cfgMassAxis", {120, 1.0, 6.0}, "M_{inv} (GeV/#it{c}^{2})"};
    ConfigurableAxis cfgMomentumAxis{"cfgMomentumAxis", {50, 0.0, 12.0}, "p (GeV/#it{c})"};
    ConfigurableAxis cfgCentAxis{"cfgCentAxis", {VARIABLE_WIDTH, 0.f, 10.f, 20.f, 30.f, 40.f, 50.f, 60.f, 70.f, 80.f, 90.f, 100.f}, "Centrality (%)"};
    ConfigurableAxis cfgCentAxisMixing{"cfgCentAxisMixing", {VARIABLE_WIDTH, 0.f, 10.f, 20.f, 30.f, 40.f, 50.f, 60.f, 70.f, 80.f, 90.f, 100.f}, "Centrality for mixing (%)"};
    ConfigurableAxis cfgVtxAxis{"cfgVtxAxis", {VARIABLE_WIDTH, -12.f, -10.f, -9.f, -8.f, -7.f, -6.f, -5.f, -4.f, -3.f, -2.f, -1.f, 0.f, 1.f, 2.f, 3.f, 4.f, 5.f, 6.f, 7.f, 8.f, 9.f, 10.f, 12.f}, "Vertex z [cm]"};
    ConfigurableAxis cfgRapAxis{"cfgRapAxis", {20, -1.0, 1.0}, "Rapidity y"};
  } axes;

  std::vector<float> mProtonTPCMomBins;
  std::vector<float> mProtonTPCNSigCuts;
  std::vector<float> mProtonTOFMomBins;
  std::vector<float> mProtonTOFNSigCuts;
  std::vector<float> mPionTPCMomBins;
  std::vector<float> mPionTPCNSigCuts;
  std::vector<float> mPionTOFMomBins;
  std::vector<float> mPionTOFNSigCuts;
  std::vector<float> mProtonDCAPtEdges;
  std::vector<float> mProtonMaxDCAxy;
  std::vector<float> mPionDCAPtEdges;
  std::vector<float> mPionMaxDCAxy;

  void init(InitContext const&)
  {
    auto chkSz = [](auto const& cuts, auto const& bins, const char* label) {
      const auto& cutsVec = cuts.value;
      const auto& binsVec = bins.value;
      if (cutsVec.size() != binsVec.size() - 1) {
        LOG(fatal) << "PID/DCA bin-size mismatch for: " << label
                   << " (cuts=" << cutsVec.size()
                   << ", bins=" << binsVec.size() << ")";
      }
    };
    if (trackCuts.requireGlobalTrack && trackCuts.requireGlobalTrackWoDCA) {
      LOG(fatal) << "requireGlobalTrack and requireGlobalTrackWoDCA are mutually exclusive: "
                 << "enable only one of them (or neither).";
    }

    chkSz(protonPID.protonTPCNSigmaCutPerBin, protonPID.protonTPCPIDMomentumBins, "proton TPC PID");
    chkSz(protonPID.protonTOFNSigmaCutPerBin, protonPID.protonTOFPIDMomentumBins, "proton TOF PID");
    chkSz(pionPID.pionTPCNSigmaCutPerBin, pionPID.pionTPCPIDMomentumBins, "pion TPC PID");
    chkSz(pionPID.pionTOFNSigmaCutPerBin, pionPID.pionTOFPIDMomentumBins, "pion TOF PID");
    chkSz(dcaCuts.protonMaxDCAxyPerPtBin, dcaCuts.protonDCAPtBinEdges, "proton DCA");
    chkSz(dcaCuts.pionMaxDCAxyPerPtBin, dcaCuts.pionDCAPtBinEdges, "pion DCA");

    mProtonTPCMomBins = protonPID.protonTPCPIDMomentumBins.value;
    mProtonTPCNSigCuts = protonPID.protonTPCNSigmaCutPerBin.value;
    mProtonTOFMomBins = protonPID.protonTOFPIDMomentumBins.value;
    mProtonTOFNSigCuts = protonPID.protonTOFNSigmaCutPerBin.value;
    mPionTPCMomBins = pionPID.pionTPCPIDMomentumBins.value;
    mPionTPCNSigCuts = pionPID.pionTPCNSigmaCutPerBin.value;
    mPionTOFMomBins = pionPID.pionTOFPIDMomentumBins.value;
    mPionTOFNSigCuts = pionPID.pionTOFNSigmaCutPerBin.value;
    mProtonDCAPtEdges = dcaCuts.protonDCAPtBinEdges.value;
    mProtonMaxDCAxy = dcaCuts.protonMaxDCAxyPerPtBin.value;
    mPionDCAPtEdges = dcaCuts.pionDCAPtBinEdges.value;
    mPionMaxDCAxy = dcaCuts.pionMaxDCAxyPerPtBin.value;

    const AxisSpec ptAxis{axes.cfgPtAxis, "p_{T} (GeV/c)"};
    const AxisSpec massAxis{axes.cfgMassAxis, "M_{inv} (GeV/#it{c}^{2})"};
    const AxisSpec centAxis{axes.cfgCentAxis, "Centrality (%)"};
    const AxisSpec vtxAxis{axes.cfgVtxAxis, "Vertex z [cm]"};
    const AxisSpec rapAxis{axes.cfgRapAxis, "Rapidity y"};
    const AxisSpec nSigmaTPCaxis{100, -5., 5., "n#sigma^{TPC}"};
    const AxisSpec nSigmaTOFaxis{100, -5., 5., "n#sigma^{TOF}"};
    const AxisSpec momentumAxis{axes.cfgMomentumAxis, "p (GeV/#it{c})"};
    const AxisSpec ptForPIDAxis{axes.cfgPtAxis, "p_{T} (GeV/#it{c})"};
    const AxisSpec dcaXYaxis{200, -0.2f, 0.2f, "DCA_{xy} (cm)"};
    const AxisSpec dcaZaxis{200, -1.2f, 1.2f, "DCA_{z} (cm)"};
    const AxisSpec tpcClusAxis{200, 0, 200, "N_{clusters}^{TPC}"};
    const AxisSpec tpcRowsAxis{200, 0, 200, "Crossed rows^{TPC}"};
    const AxisSpec occupancyAxis{200, 0, 10000, "Track occupancy [-40, 100] ns"};
    const AxisSpec etaAxis{100, -1.0, 1.0, "#eta"};
    const AxisSpec openAngleAxis{100, 0., o2::constants::math::PI, "Opening angle (rad)"};

    histos.add("Event/hVtxZ", "Vertex z; z (cm)", kTH1F, {{400, -20., 20.}});
    histos.add("Event/hNcontributor", "PV contributors; N", kTH1F, {{2001, -0.5f, 2000.5f}});
    histos.add("Event/hCentrality", "Centrality", kTH1F, {centAxis});
    histos.add("Event/hOccupancy", "Occupancy in time range", kTH1F, {occupancyAxis});
    histos.add("Event/centralitydistribution", "Centrality distribution (Data);vCentFT0M;Entries", kTH1F, {centAxis});

    histos.add("CentQA/hCentralityVsVtxZ", "Centrality vs vertex z", kTH2F, {vtxAxis, centAxis});
    histos.add("CentQA/hCentralityVsOccupancy", "Centrality vs occupancy", kTH2F, {occupancyAxis, centAxis});
    histos.add("CentQA/hEventCountVsCentrality", "Event count vs centrality", kTH1F, {centAxis});

    histos.add("OccupancyQA/hOccupancyVsCentralityBefore", "Occupancy vs centrality (before cut)", kTH2F, {centAxis, occupancyAxis});
    histos.add("OccupancyQA/hOccupancyVsVtxZBefore", "Occupancy vs vertex z (before cut)", kTH2F, {vtxAxis, occupancyAxis});
    histos.add("OccupancyQA/hOccupancyVsCentralityAfter", "Occupancy vs centrality (after cut)", kTH2F, {centAxis, occupancyAxis});
    histos.add("OccupancyQA/hOccupancyVsVtxZAfter", "Occupancy vs vertex z (after cut)", kTH2F, {vtxAxis, occupancyAxis});

    histos.add("QAbefore/Proton/tpcNSigmaVsMomentum", "TPC n#sigma proton vs p (before cuts)", kTH2F, {momentumAxis, nSigmaTPCaxis});
    histos.add("QAbefore/Proton/tofNSigmaVsMomentum", "TOF n#sigma proton vs p (before cuts)", kTH2F, {momentumAxis, nSigmaTOFaxis});
    histos.add("QAbefore/Proton/tofNSigmaVsTPCNSigma", "TOF vs TPC n#sigma proton (before cuts)", kTH2F, {nSigmaTPCaxis, nSigmaTOFaxis});
    histos.add("QAbefore/Pion/tpcNSigmaVsMomentum", "TPC n#sigma pion vs p (before cuts)", kTH2F, {momentumAxis, nSigmaTPCaxis});
    histos.add("QAbefore/Pion/tofNSigmaVsMomentum", "TOF n#sigma pion vs p (before cuts)", kTH2F, {momentumAxis, nSigmaTOFaxis});
    histos.add("QAbefore/Pion/tofNSigmaVsTPCNSigma", "TOF vs TPC n#sigma pion (before cuts)", kTH2F, {nSigmaTPCaxis, nSigmaTOFaxis});

    // ── Reconstructed-track kinematic QA (Data, before track-quality/PID/DCA cuts) ──────────
    histos.add("QAbefore/hEta_rec", "Reco dN/d#eta; #eta; dN/d#eta", kTH1F, {{50, -1.0, 1.0}});
    histos.add("QAbefore/hPt_rec", "Reco pT; p_{T} (GeV/c); Tracks", kTH1F, {ptForPIDAxis});
    histos.add("QAbefore/hPhi_rec", "Reco #varphi; #varphi (rad); Tracks", kTH1F, {{72, 0, 6.2832}});
    histos.add("QAbefore/hEtaPhi_rec", "Reco #eta vs #varphi; #eta; #varphi", kTH2F, {etaAxis, {72, 0, 6.2832}});

    histos.add("QAafter/Proton/dcaXYvsPt", "Proton DCA_{xy} vs p_{T} (after cuts)", kTH2F, {ptForPIDAxis, dcaXYaxis});
    histos.add("QAafter/Proton/dcaZvsPt", "Proton DCA_{z} vs p_{T} (after cuts)", kTH2F, {ptForPIDAxis, dcaZaxis});
    histos.add("QAafter/Proton/tpcNSigmaVsMomentum", "Proton TPC n#sigma vs p (after cuts)", kTH2F, {momentumAxis, nSigmaTPCaxis});
    histos.add("QAafter/Proton/tpcNSigmaVsPt", "Proton TPC n#sigma vs p_{T} (after cuts)", kTH2F, {ptForPIDAxis, nSigmaTPCaxis});
    histos.add("QAafter/Proton/tpcNSigmaVsCentrality", "Proton TPC n#sigma vs centrality", kTH2F, {centAxis, nSigmaTPCaxis});
    histos.add("QAafter/Proton/tofNSigmaVsMomentum", "Proton TOF n#sigma vs p (after cuts)", kTH2F, {momentumAxis, nSigmaTOFaxis});
    histos.add("QAafter/Proton/tofNSigmaVsPt", "Proton TOF n#sigma vs p_{T} (after cuts)", kTH2F, {ptForPIDAxis, nSigmaTOFaxis});
    histos.add("QAafter/Proton/tofNSigmaVsCentrality", "Proton TOF n#sigma vs centrality", kTH2F, {centAxis, nSigmaTOFaxis});
    histos.add("QAafter/Proton/tofNSigmaVsTPCNSigma", "Proton TOF vs TPC n#sigma (after cuts)", kTH2F, {nSigmaTPCaxis, nSigmaTOFaxis});
    histos.add("QAafter/Proton/tpcNSigmaPionContamVsPt", "Proton track: TPC n#sigma pion contamination", kTH2F, {ptForPIDAxis, nSigmaTPCaxis});
    histos.add("QAafter/Proton/tpcNSigmaKaonContamVsPt", "Proton track: TPC n#sigma kaon contamination", kTH2F, {ptForPIDAxis, nSigmaTPCaxis});
    histos.add("QAafter/Proton/tofNSigmaPionContamVsMomentum", "Proton track: TOF n#sigma pion contamination", kTH2F, {momentumAxis, nSigmaTOFaxis});
    histos.add("QAafter/Proton/tpcCrossedRowsVsPt", "Proton TPC crossed rows vs p_{T}", kTH2F, {ptForPIDAxis, tpcRowsAxis});
    histos.add("QAafter/Proton/tpcClustersFoundVsPt", "Proton TPC clusters found vs p_{T}", kTH2F, {ptForPIDAxis, tpcClusAxis});
    histos.add("QAafter/Proton/dcaXYdist", "Proton DCA_{xy} distribution (fine bins)", kTH1F, {dcaXYaxis});
    histos.add("QAafter/Proton/dcaZdist", "Proton DCA_{z} distribution (fine bins)", kTH1F, {dcaZaxis});

    histos.add("QAafter/Pion/dcaXYvsPt", "Pion DCA_{xy} vs p_{T} (after cuts)", kTH2F, {ptForPIDAxis, dcaXYaxis});
    histos.add("QAafter/Pion/dcaZvsPt", "Pion DCA_{z} vs p_{T} (after cuts)", kTH2F, {ptForPIDAxis, dcaZaxis});
    histos.add("QAafter/Pion/tpcNSigmaVsMomentum", "Pion TPC n#sigma vs p (after cuts)", kTH2F, {momentumAxis, nSigmaTPCaxis});
    histos.add("QAafter/Pion/tpcNSigmaVsPt", "Pion TPC n#sigma vs p_{T} (after cuts)", kTH2F, {ptForPIDAxis, nSigmaTPCaxis});
    histos.add("QAafter/Pion/tpcNSigmaVsCentrality", "Pion TPC n#sigma vs centrality", kTH2F, {centAxis, nSigmaTPCaxis});
    histos.add("QAafter/Pion/tofNSigmaVsMomentum", "Pion TOF n#sigma vs p (after cuts)", kTH2F, {momentumAxis, nSigmaTOFaxis});
    histos.add("QAafter/Pion/tofNSigmaVsPt", "Pion TOF n#sigma vs p_{T} (after cuts)", kTH2F, {ptForPIDAxis, nSigmaTOFaxis});
    histos.add("QAafter/Pion/tofNSigmaVsCentrality", "Pion TOF n#sigma vs centrality", kTH2F, {centAxis, nSigmaTOFaxis});
    histos.add("QAafter/Pion/tofNSigmaVsTPCNSigma", "Pion TOF vs TPC n#sigma (after cuts)", kTH2F, {nSigmaTPCaxis, nSigmaTOFaxis});
    histos.add("QAafter/Pion/tpcNSigmaProtonContamVsPt", "Pion track: TPC n#sigma proton contamination", kTH2F, {ptForPIDAxis, nSigmaTPCaxis});
    histos.add("QAafter/Pion/tpcNSigmaKaonContamVsPt", "Pion track: TPC n#sigma kaon contamination", kTH2F, {ptForPIDAxis, nSigmaTPCaxis});
    histos.add("QAafter/Pion/tofNSigmaProtonContamVsMomentum", "Pion track: TOF n#sigma proton contamination", kTH2F, {momentumAxis, nSigmaTOFaxis});
    histos.add("QAafter/Pion/tpcCrossedRowsVsPt", "Pion TPC crossed rows vs p_{T}", kTH2F, {ptForPIDAxis, tpcRowsAxis});
    histos.add("QAafter/Pion/tpcClustersFoundVsPt", "Pion TPC clusters found vs p_{T}", kTH2F, {ptForPIDAxis, tpcClusAxis});
    histos.add("QAafter/Pion/dcaXYdist", "Pion DCA_{xy} distribution (fine bins)", kTH1F, {dcaXYaxis});
    histos.add("QAafter/Pion/dcaZdist", "Pion DCA_{z} distribution (fine bins)", kTH1F, {dcaZaxis});

    histos.add("QAChecks/Pair/hOpeningAngleBefore", "Opening angle (before cuts)", kTH1F, {openAngleAxis});
    histos.add("QAChecks/Pair/hOpeningAngleAfter", "Opening angle (after cuts)", kTH1F, {openAngleAxis});

    histos.add("Analysis/hDeltaPlusPlusInvMass", "#Delta^{++} (#rightarrow p + #pi^{+}) invariant mass", kTH2F, {ptAxis, massAxis});
    histos.add("Analysis/hAntiDeltaPlusPlusInvMass", "#bar{#Delta}^{++} (#rightarrow #bar{p} + #pi^{-}) invariant mass", kTH2F, {ptAxis, massAxis});
    histos.add("Analysis/hDeltaZeroInvMass", "#Delta^{0} (#rightarrow p + #pi^{-}) invariant mass", kTH2F, {ptAxis, massAxis});
    histos.add("Analysis/hAntiDeltaZeroInvMass", "#bar{#Delta}^{0} (#rightarrow #bar{p} + #pi^{+}) invariant mass", kTH2F, {ptAxis, massAxis});

    if (rotBkg.enableRotationalBackground) {
      histos.add("Analysis/hDeltaPlusPlusInvMassRot", "#Delta^{++} invariant mass - rotational background", kTH2F, {ptAxis, massAxis});
      histos.add("Analysis/hAntiDeltaPlusPlusInvMassRot", "#bar{#Delta}^{++} invariant mass - rotational background", kTH2F, {ptAxis, massAxis});
      histos.add("Analysis/hDeltaZeroInvMassRot", "#Delta^{0} invariant mass - rotational background", kTH2F, {ptAxis, massAxis});
      histos.add("Analysis/hAntiDeltaZeroInvMassRot", "#bar{#Delta}^{0} invariant mass - rotational background", kTH2F, {ptAxis, massAxis});
    }

    if (doprocessMixedEvent) {
      histos.add("Analysis/hDeltaPlusPlusInvMassEM", "#Delta^{++} invariant mass - event mixing", kTH2F, {ptAxis, massAxis});
      histos.add("Analysis/hAntiDeltaPlusPlusInvMassEM", "#bar{#Delta}^{++} invariant mass - event mixing", kTH2F, {ptAxis, massAxis});
      histos.add("Analysis/hDeltaZeroInvMassEM", "#Delta^{0} invariant mass - event mixing", kTH2F, {ptAxis, massAxis});
      histos.add("Analysis/hAntiDeltaZeroInvMassEM", "#bar{#Delta}^{0} invariant mass - event mixing", kTH2F, {ptAxis, massAxis});
    }

    histos.add("THnSparse/hDeltaPlusPlus", "THnSparse #Delta^{++} same-event", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
    histos.add("THnSparse/hAntiDeltaPlusPlus", "THnSparse #bar{#Delta}^{++} same-event", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
    histos.add("THnSparse/hDeltaZero", "THnSparse #Delta^{0} same-event", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
    histos.add("THnSparse/hAntiDeltaZero", "THnSparse #bar{#Delta}^{0} same-event", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});

    if (rotBkg.enableRotationalBackground) {
      histos.add("THnSparse/hDeltaPlusPlusRot", "THnSparse #Delta^{++} rotational background", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
      histos.add("THnSparse/hAntiDeltaPlusPlusRot", "THnSparse #bar{#Delta}^{++} rotational background", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
      histos.add("THnSparse/hDeltaZeroRot", "THnSparse #Delta^{0} rotational background", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
      histos.add("THnSparse/hAntiDeltaZeroRot", "THnSparse #bar{#Delta}^{0} rotational background", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
    }

    // Momentum-axis rotational background (DATA): kept in its own histograms, separate from the pion-phi rotation.
    if (rotBkg.enableMomentumAxisRotation) {
      histos.add("Analysis/hDeltaPlusPlusInvMassRotMom", "#Delta^{++} invariant mass - momentum-axis rotational background", kTH2F, {ptAxis, massAxis});
      histos.add("Analysis/hAntiDeltaPlusPlusInvMassRotMom", "#bar{#Delta}^{++} invariant mass - momentum-axis rotational background", kTH2F, {ptAxis, massAxis});
      histos.add("Analysis/hDeltaZeroInvMassRotMom", "#Delta^{0} invariant mass - momentum-axis rotational background", kTH2F, {ptAxis, massAxis});
      histos.add("Analysis/hAntiDeltaZeroInvMassRotMom", "#bar{#Delta}^{0} invariant mass - momentum-axis rotational background", kTH2F, {ptAxis, massAxis});

      histos.add("THnSparse/hDeltaPlusPlusRotMom", "THnSparse #Delta^{++} momentum-axis rotational background", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
      histos.add("THnSparse/hAntiDeltaPlusPlusRotMom", "THnSparse #bar{#Delta}^{++} momentum-axis rotational background", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
      histos.add("THnSparse/hDeltaZeroRotMom", "THnSparse #Delta^{0} momentum-axis rotational background", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
      histos.add("THnSparse/hAntiDeltaZeroRotMom", "THnSparse #bar{#Delta}^{0} momentum-axis rotational background", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
    }

    if (doprocessMixedEvent) {
      histos.add("THnSparse/hDeltaPlusPlusEM", "THnSparse #Delta^{++} event mixing", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
      histos.add("THnSparse/hAntiDeltaPlusPlusEM", "THnSparse #bar{#Delta}^{++} event mixing", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
      histos.add("THnSparse/hDeltaZeroEM", "THnSparse #Delta^{0} event mixing", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
      histos.add("THnSparse/hAntiDeltaZeroEM", "THnSparse #bar{#Delta}^{0} event mixing", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
    }

    if (doprocessMC) {
      histos.add("THnSparse/hDeltaPlusPlusMC", "THnSparse #Delta^{++} MC reconstructed", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
      histos.add("THnSparse/hAntiDeltaPlusPlusMC", "THnSparse #bar{#Delta}^{++} MC reconstructed", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
      histos.add("THnSparse/hDeltaZeroMC", "THnSparse #Delta^{0} MC reconstructed", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
      histos.add("THnSparse/hAntiDeltaZeroMC", "THnSparse #bar{#Delta}^{0} MC reconstructed", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});

      histos.add("Analysis/hDeltaPlusPlusInvMassMC", "#Delta^{++} invariant mass (MC truth-matched)", kTH2F, {ptAxis, massAxis});
      histos.add("Analysis/hAntiDeltaPlusPlusInvMassMC", "#bar{#Delta}^{++} invariant mass (MC truth-matched)", kTH2F, {ptAxis, massAxis});
      histos.add("Analysis/hDeltaZeroInvMassMC", "#Delta^{0} invariant mass (MC truth-matched)", kTH2F, {ptAxis, massAxis});
      histos.add("Analysis/hAntiDeltaZeroInvMassMC", "#bar{#Delta}^{0} invariant mass (MC truth-matched)", kTH2F, {ptAxis, massAxis});

      histos.add("QAChecks/hRecProtonDeltaPlusPlus", "Rec proton from #Delta^{++}", kTH1F, {ptAxis});
      histos.add("QAChecks/hRecProtonAntiDeltaPlusPlus", "Rec proton from #bar{#Delta}^{++}", kTH1F, {ptAxis});
      histos.add("QAChecks/hRecProtonDeltaZero", "Rec proton from #Delta^{0}", kTH1F, {ptAxis});
      histos.add("QAChecks/hRecProtonAntiDeltaZero", "Rec proton from #bar{#Delta}^{0}", kTH1F, {ptAxis});
      histos.add("QAChecks/hRecPionDeltaPlusPlus", "Rec pion from #Delta^{++}", kTH1F, {ptAxis});
      histos.add("QAChecks/hRecPionAntiDeltaPlusPlus", "Rec pion from #bar{#Delta}^{++}", kTH1F, {ptAxis});
      histos.add("QAChecks/hRecPionDeltaZero", "Rec pion from #Delta^{0}", kTH1F, {ptAxis});
      histos.add("QAChecks/hRecPionAntiDeltaZero", "Rec pion from #bar{#Delta}^{0}", kTH1F, {ptAxis});

      histos.add("AnalysisMCReco/hDeltaPlusPlusInvMassReco", "#Delta^{++} invariant mass - MC reconstructed (pre-truth-matching)", kTH2F, {ptAxis, massAxis});
      histos.add("AnalysisMCReco/hAntiDeltaPlusPlusInvMassReco", "#bar{#Delta}^{++} invariant mass - MC reconstructed (pre-truth-matching)", kTH2F, {ptAxis, massAxis});
      histos.add("AnalysisMCReco/hDeltaZeroInvMassReco", "#Delta^{0} invariant mass - MC reconstructed (pre-truth-matching)", kTH2F, {ptAxis, massAxis});
      histos.add("AnalysisMCReco/hAntiDeltaZeroInvMassReco", "#bar{#Delta}^{0} invariant mass - MC reconstructed (pre-truth-matching)", kTH2F, {ptAxis, massAxis});

      histos.add("THnSparseMCReco/hDeltaPlusPlusReco", "THnSparse #Delta^{++} MC reconstructed (pre-truth-matching)", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
      histos.add("THnSparseMCReco/hAntiDeltaPlusPlusReco", "THnSparse #bar{#Delta}^{++} MC reconstructed (pre-truth-matching)", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
      histos.add("THnSparseMCReco/hDeltaZeroReco", "THnSparse #Delta^{0} MC reconstructed (pre-truth-matching)", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
      histos.add("THnSparseMCReco/hAntiDeltaZeroReco", "THnSparse #bar{#Delta}^{0} MC reconstructed (pre-truth-matching)", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});

      // Rotational background for MC reconstructed pairs (pre-truth-matching), same recipe as DATA.
      if (rotBkg.enableRotationalBackground) {
        histos.add("AnalysisMCReco/hDeltaPlusPlusInvMassRot", "#Delta^{++} invariant mass - MC reconstructed rotational background", kTH2F, {ptAxis, massAxis});
        histos.add("AnalysisMCReco/hAntiDeltaPlusPlusInvMassRot", "#bar{#Delta}^{++} invariant mass - MC reconstructed rotational background", kTH2F, {ptAxis, massAxis});
        histos.add("AnalysisMCReco/hDeltaZeroInvMassRot", "#Delta^{0} invariant mass - MC reconstructed rotational background", kTH2F, {ptAxis, massAxis});
        histos.add("AnalysisMCReco/hAntiDeltaZeroInvMassRot", "#bar{#Delta}^{0} invariant mass - MC reconstructed rotational background", kTH2F, {ptAxis, massAxis});

        histos.add("THnSparseMCReco/hDeltaPlusPlusRot", "THnSparse #Delta^{++} MC reconstructed rotational background", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
        histos.add("THnSparseMCReco/hAntiDeltaPlusPlusRot", "THnSparse #bar{#Delta}^{++} MC reconstructed rotational background", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
        histos.add("THnSparseMCReco/hDeltaZeroRot", "THnSparse #Delta^{0} MC reconstructed rotational background", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
        histos.add("THnSparseMCReco/hAntiDeltaZeroRot", "THnSparse #bar{#Delta}^{0} MC reconstructed rotational background", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
      }

      // Momentum-axis rotational background for MC reconstructed pairs (pre-truth-matching), same recipe as DATA.
      if (rotBkg.enableMomentumAxisRotation) {
        histos.add("AnalysisMCReco/hDeltaPlusPlusInvMassRotMom", "#Delta^{++} invariant mass - MC reconstructed momentum-axis rotational background", kTH2F, {ptAxis, massAxis});
        histos.add("AnalysisMCReco/hAntiDeltaPlusPlusInvMassRotMom", "#bar{#Delta}^{++} invariant mass - MC reconstructed momentum-axis rotational background", kTH2F, {ptAxis, massAxis});
        histos.add("AnalysisMCReco/hDeltaZeroInvMassRotMom", "#Delta^{0} invariant mass - MC reconstructed momentum-axis rotational background", kTH2F, {ptAxis, massAxis});
        histos.add("AnalysisMCReco/hAntiDeltaZeroInvMassRotMom", "#bar{#Delta}^{0} invariant mass - MC reconstructed momentum-axis rotational background", kTH2F, {ptAxis, massAxis});

        histos.add("THnSparseMCReco/hDeltaPlusPlusRotMom", "THnSparse #Delta^{++} MC reconstructed momentum-axis rotational background", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
        histos.add("THnSparseMCReco/hAntiDeltaPlusPlusRotMom", "THnSparse #bar{#Delta}^{++} MC reconstructed momentum-axis rotational background", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
        histos.add("THnSparseMCReco/hDeltaZeroRotMom", "THnSparse #Delta^{0} MC reconstructed momentum-axis rotational background", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
        histos.add("THnSparseMCReco/hAntiDeltaZeroRotMom", "THnSparse #bar{#Delta}^{0} MC reconstructed momentum-axis rotational background", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
      }

      histos.add("QAMC/Proton/dcaXYvsPt", "Proton DCA_{xy} vs p_{T} (MC reco, after cuts)", kTH2F, {ptForPIDAxis, dcaXYaxis});
      histos.add("QAMC/Proton/dcaZvsPt", "Proton DCA_{z} vs p_{T} (MC reco, after cuts)", kTH2F, {ptForPIDAxis, dcaZaxis});
      histos.add("QAMC/Proton/tpcNSigmaVsMomentum", "Proton TPC n#sigma vs p (MC reco, after cuts)", kTH2F, {momentumAxis, nSigmaTPCaxis});
      histos.add("QAMC/Proton/tpcNSigmaVsPt", "Proton TPC n#sigma vs p_{T} (MC reco, after cuts)", kTH2F, {ptForPIDAxis, nSigmaTPCaxis});
      histos.add("QAMC/Proton/tpcNSigmaVsCentrality", "Proton TPC n#sigma vs centrality (MC reco)", kTH2F, {centAxis, nSigmaTPCaxis});
      histos.add("QAMC/Proton/tofNSigmaVsMomentum", "Proton TOF n#sigma vs p (MC reco, after cuts)", kTH2F, {momentumAxis, nSigmaTOFaxis});
      histos.add("QAMC/Proton/tofNSigmaVsPt", "Proton TOF n#sigma vs p_{T} (MC reco, after cuts)", kTH2F, {ptForPIDAxis, nSigmaTOFaxis});
      histos.add("QAMC/Proton/tofNSigmaVsCentrality", "Proton TOF n#sigma vs centrality (MC reco)", kTH2F, {centAxis, nSigmaTOFaxis});
      histos.add("QAMC/Proton/tofNSigmaVsTPCNSigma", "Proton TOF vs TPC n#sigma (MC reco, after cuts)", kTH2F, {nSigmaTPCaxis, nSigmaTOFaxis});
      histos.add("QAMC/Proton/tpcNSigmaPionContamVsPt", "Proton track: TPC n#sigma pion contamination (MC reco)", kTH2F, {ptForPIDAxis, nSigmaTPCaxis});
      histos.add("QAMC/Proton/tpcNSigmaKaonContamVsPt", "Proton track: TPC n#sigma kaon contamination (MC reco)", kTH2F, {ptForPIDAxis, nSigmaTPCaxis});
      histos.add("QAMC/Proton/tofNSigmaPionContamVsMomentum", "Proton track: TOF n#sigma pion contamination (MC reco)", kTH2F, {momentumAxis, nSigmaTOFaxis});
      histos.add("QAMC/Proton/tpcCrossedRowsVsPt", "Proton TPC crossed rows vs p_{T} (MC reco)", kTH2F, {ptForPIDAxis, tpcRowsAxis});
      histos.add("QAMC/Proton/tpcClustersFoundVsPt", "Proton TPC clusters found vs p_{T} (MC reco)", kTH2F, {ptForPIDAxis, tpcClusAxis});
      histos.add("QAMC/Proton/dcaXYdist", "Proton DCA_{xy} distribution (MC reco, fine bins)", kTH1F, {dcaXYaxis});
      histos.add("QAMC/Proton/dcaZdist", "Proton DCA_{z} distribution (MC reco, fine bins)", kTH1F, {dcaZaxis});

      histos.add("QAMC/Pion/dcaXYvsPt", "Pion DCA_{xy} vs p_{T} (MC reco, after cuts)", kTH2F, {ptForPIDAxis, dcaXYaxis});
      histos.add("QAMC/Pion/dcaZvsPt", "Pion DCA_{z} vs p_{T} (MC reco, after cuts)", kTH2F, {ptForPIDAxis, dcaZaxis});
      histos.add("QAMC/Pion/tpcNSigmaVsMomentum", "Pion TPC n#sigma vs p (MC reco, after cuts)", kTH2F, {momentumAxis, nSigmaTPCaxis});
      histos.add("QAMC/Pion/tpcNSigmaVsPt", "Pion TPC n#sigma vs p_{T} (MC reco, after cuts)", kTH2F, {ptForPIDAxis, nSigmaTPCaxis});
      histos.add("QAMC/Pion/tpcNSigmaVsCentrality", "Pion TPC n#sigma vs centrality (MC reco)", kTH2F, {centAxis, nSigmaTPCaxis});
      histos.add("QAMC/Pion/tofNSigmaVsMomentum", "Pion TOF n#sigma vs p (MC reco, after cuts)", kTH2F, {momentumAxis, nSigmaTOFaxis});
      histos.add("QAMC/Pion/tofNSigmaVsPt", "Pion TOF n#sigma vs p_{T} (MC reco, after cuts)", kTH2F, {ptForPIDAxis, nSigmaTOFaxis});
      histos.add("QAMC/Pion/tofNSigmaVsCentrality", "Pion TOF n#sigma vs centrality (MC reco)", kTH2F, {centAxis, nSigmaTOFaxis});
      histos.add("QAMC/Pion/tofNSigmaVsTPCNSigma", "Pion TOF vs TPC n#sigma (MC reco, after cuts)", kTH2F, {nSigmaTPCaxis, nSigmaTOFaxis});
      histos.add("QAMC/Pion/tpcNSigmaProtonContamVsPt", "Pion track: TPC n#sigma proton contamination (MC reco)", kTH2F, {ptForPIDAxis, nSigmaTPCaxis});
      histos.add("QAMC/Pion/tpcNSigmaKaonContamVsPt", "Pion track: TPC n#sigma kaon contamination (MC reco)", kTH2F, {ptForPIDAxis, nSigmaTPCaxis});
      histos.add("QAMC/Pion/tofNSigmaProtonContamVsMomentum", "Pion track: TOF n#sigma proton contamination (MC reco)", kTH2F, {momentumAxis, nSigmaTOFaxis});
      histos.add("QAMC/Pion/tpcCrossedRowsVsPt", "Pion TPC crossed rows vs p_{T} (MC reco)", kTH2F, {ptForPIDAxis, tpcRowsAxis});
      histos.add("QAMC/Pion/tpcClustersFoundVsPt", "Pion TPC clusters found vs p_{T} (MC reco)", kTH2F, {ptForPIDAxis, tpcClusAxis});
      histos.add("QAMC/Pion/dcaXYdist", "Pion DCA_{xy} distribution (MC reco, fine bins)", kTH1F, {dcaXYaxis});
      histos.add("QAMC/Pion/dcaZdist", "Pion DCA_{z} distribution (MC reco, fine bins)", kTH1F, {dcaZaxis});

      // ── Reconstructed-track kinematic QA (MC reco, before track-quality/PID/DCA cuts) ────
      histos.add("QAMC/hEta_rec", "MC Reco dN/d#eta; #eta; dN/d#eta", kTH1F, {{50, -1.0, 1.0}});
      histos.add("QAMC/hPt_rec", "MC Reco pT; p_{T} (GeV/c); Tracks", kTH1F, {ptForPIDAxis});
      histos.add("QAMC/hPhi_rec", "MC Reco #varphi; #varphi (rad); Tracks", kTH1F, {{72, 0, 6.2832}});
      histos.add("QAMC/hEtaPhi_rec", "MC Reco #eta vs #varphi; #eta; #varphi", kTH2F, {etaAxis, {72, 0, 6.2832}});

      histos.add("MCRecoEvent/hRecoEvents", "Reconstructed INEL>0 events (Nrec, MC reco)", kTH1F, {centAxis});
      histos.add("MCRecoEvent/centralitydistribution", "Centrality distribution (MC);vCentFT0M;Entries", kTH1F, {centAxis});
    }

    // ── MC reconstructed event mixing: histograms (gated by the dedicated MC mixing switch)
    if (mixingCfg.enableMCEventMixing) {
      histos.add("AnalysisMCReco/hDeltaPlusPlusInvMassEM", "#Delta^{++} invariant mass - MC reconstructed event mixing", kTH2F, {ptAxis, massAxis});
      histos.add("AnalysisMCReco/hAntiDeltaPlusPlusInvMassEM", "#bar{#Delta}^{++} invariant mass - MC reconstructed event mixing", kTH2F, {ptAxis, massAxis});
      histos.add("AnalysisMCReco/hDeltaZeroInvMassEM", "#Delta^{0} invariant mass - MC reconstructed event mixing", kTH2F, {ptAxis, massAxis});
      histos.add("AnalysisMCReco/hAntiDeltaZeroInvMassEM", "#bar{#Delta}^{0} invariant mass - MC reconstructed event mixing", kTH2F, {ptAxis, massAxis});

      histos.add("THnSparseMCReco/hDeltaPlusPlusEM", "THnSparse #Delta^{++} MC reconstructed event mixing", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
      histos.add("THnSparseMCReco/hAntiDeltaPlusPlusEM", "THnSparse #bar{#Delta}^{++} MC reconstructed event mixing", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
      histos.add("THnSparseMCReco/hDeltaZeroEM", "THnSparse #Delta^{0} MC reconstructed event mixing", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
      histos.add("THnSparseMCReco/hAntiDeltaZeroEM", "THnSparse #bar{#Delta}^{0} MC reconstructed event mixing", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});

      histos.add("QAMC/EventMixing/hMixedEventPairs", "Number of MC mixed-event collision pairs processed", kTH1F, {{1, 0.5f, 1.5f}});
      histos.add("QAMC/EventMixing/hMixedEventPairsByCentrality", "MC mixed-event collision pairs vs centrality", kTH1F, {centAxis});
    }

    // ── processMCGen(): generated-level Delta spectra + QA ─────────────────────────────────
    if (doprocessMCGen) {
      histos.add("MCGen/hDeltaPlusPlusGenSparse", "THnSparse #Delta^{++} generated", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
      histos.add("MCGen/hAntiDeltaPlusPlusGenSparse", "THnSparse #bar{#Delta}^{++} generated", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
      histos.add("MCGen/hDeltaZeroGenSparse", "THnSparse #Delta^{0} generated", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
      histos.add("MCGen/hAntiDeltaZeroGenSparse", "THnSparse #bar{#Delta}^{0} generated", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});

      histos.add("MCGen/hDeltaPlusPlusInvMassGen", "#Delta^{++} invariant mass - generated", kTH2F, {ptAxis, massAxis});
      histos.add("MCGen/hAntiDeltaPlusPlusInvMassGen", "#bar{#Delta}^{++} invariant mass - generated", kTH2F, {ptAxis, massAxis});
      histos.add("MCGen/hDeltaZeroInvMassGen", "#Delta^{0} invariant mass - generated", kTH2F, {ptAxis, massAxis});
      histos.add("MCGen/hAntiDeltaZeroInvMassGen", "#bar{#Delta}^{0} invariant mass - generated", kTH2F, {ptAxis, massAxis});

      histos.add("MCGenQA/hGenProtonDeltaPlusPlus", "Gen proton from #Delta^{++}", kTH1F, {ptAxis});
      histos.add("MCGenQA/hGenProtonAntiDeltaPlusPlus", "Gen proton from #bar{#Delta}^{++}", kTH1F, {ptAxis});
      histos.add("MCGenQA/hGenProtonDeltaZero", "Gen proton from #Delta^{0}", kTH1F, {ptAxis});
      histos.add("MCGenQA/hGenProtonAntiDeltaZero", "Gen proton from #bar{#Delta}^{0}", kTH1F, {ptAxis});
      histos.add("MCGenQA/hGenPionDeltaPlusPlus", "Gen pion from #Delta^{++}", kTH1F, {ptAxis});
      histos.add("MCGenQA/hGenPionAntiDeltaPlusPlus", "Gen pion from #bar{#Delta}^{++}", kTH1F, {ptAxis});
      histos.add("MCGenQA/hGenPionDeltaZero", "Gen pion from #Delta^{0}", kTH1F, {ptAxis});
      histos.add("MCGenQA/hGenPionAntiDeltaZero", "Gen pion from #bar{#Delta}^{0}", kTH1F, {ptAxis});
      histos.add("MCGenQA/hGenDeltaCutFlow", "Generated #Delta cut flow", kTH1F, {{8, -0.5f, 7.5f}});

      histos.add("MCGen/GeneratedDelta_EventAccepted/hDeltaPlusPlusInvMass", "#Delta^{++} generated, event-accepted", kTH2F, {ptAxis, massAxis});
      histos.add("MCGen/GeneratedDelta_EventAccepted/hAntiDeltaPlusPlusInvMass", "#bar{#Delta}^{++} generated, event-accepted", kTH2F, {ptAxis, massAxis});
      histos.add("MCGen/GeneratedDelta_EventAccepted/hDeltaZeroInvMass", "#Delta^{0} generated, event-accepted", kTH2F, {ptAxis, massAxis});
      histos.add("MCGen/GeneratedDelta_EventAccepted/hAntiDeltaZeroInvMass", "#bar{#Delta}^{0} generated, event-accepted", kTH2F, {ptAxis, massAxis});
      histos.add("MCGen/GeneratedDelta_EventAccepted/hDeltaPlusPlusSparse", "THnSparse #Delta^{++} generated, event-accepted", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
      histos.add("MCGen/GeneratedDelta_EventAccepted/hAntiDeltaPlusPlusSparse", "THnSparse #bar{#Delta}^{++} generated, event-accepted", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
      histos.add("MCGen/GeneratedDelta_EventAccepted/hDeltaZeroSparse", "THnSparse #Delta^{0} generated, event-accepted", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
      histos.add("MCGen/GeneratedDelta_EventAccepted/hAntiDeltaZeroSparse", "THnSparse #bar{#Delta}^{0} generated, event-accepted", kTHnSparseF, {massAxis, ptAxis, centAxis, rapAxis});
    }

    // ── processEventFactor(): event-level corrections only (Event Loss / Event Splitting) ──
    if (doprocessEventFactor) {
      histos.add("EventFactor/hRecoEvents", "Reconstructed INEL>0 events (Nrec)", kTH1F, {centAxis});
      histos.add("EventFactor/hEventsGenAll", "Generated events passing truth |Zvtx| + truth INEL>0 cuts", kTH1F, {centAxis});
      histos.add("EventFactor/hEventsGenAccepted", "Generated events with >=1 accepted reconstructed collision (truth centrality)", kTH1F, {centAxis});
      histos.add("EventFactor/hEventsGenAcceptedReco", "Generated events with >=1 accepted reconstructed collision (reconstructed centrality)", kTH1F, {centAxis});
      histos.add("EventFactor/hNRecoCollisionsPerMcCollision", "Number of reconstructed collisions per generated collision", kTH1F, {{21, -0.5f, 20.5f}});
    }

    // ── Event-level cut-flow (QA-only) histograms ───────────────────────────────────────────
    {
      histos.add("CutFlow/Data/hEventCutFlow", "Data event cut flow", kTH1F, {{9, -0.5f, 8.5f}});
      auto hDataCutFlow = histos.get<TH1>(HIST("CutFlow/Data/hEventCutFlow"));
      hDataCutFlow->GetXaxis()->SetBinLabel(1, "All");
      hDataCutFlow->GetXaxis()->SetBinLabel(2, "sel8");
      hDataCutFlow->GetXaxis()->SetBinLabel(3, "INEL>0");
      hDataCutFlow->GetXaxis()->SetBinLabel(4, "Vz");
      hDataCutFlow->GetXaxis()->SetBinLabel(5, "Occupancy");
      hDataCutFlow->GetXaxis()->SetBinLabel(6, "Centrality");
      hDataCutFlow->GetXaxis()->SetBinLabel(7, "Pileup");
      hDataCutFlow->GetXaxis()->SetBinLabel(8, "GoodZvtx");
      hDataCutFlow->GetXaxis()->SetBinLabel(9, "Accepted");
    }

    if (doprocessMC) {
      histos.add("CutFlow/MCReco/hEventCutFlow", "MC reconstructed event cut flow", kTH1F, {{9, -0.5f, 8.5f}});
      auto hMcRecoCutFlow = histos.get<TH1>(HIST("CutFlow/MCReco/hEventCutFlow"));
      hMcRecoCutFlow->GetXaxis()->SetBinLabel(1, "All");
      hMcRecoCutFlow->GetXaxis()->SetBinLabel(2, "sel8");
      hMcRecoCutFlow->GetXaxis()->SetBinLabel(3, "INEL>0");
      hMcRecoCutFlow->GetXaxis()->SetBinLabel(4, "Vz");
      hMcRecoCutFlow->GetXaxis()->SetBinLabel(5, "Occupancy");
      hMcRecoCutFlow->GetXaxis()->SetBinLabel(6, "Centrality");
      hMcRecoCutFlow->GetXaxis()->SetBinLabel(7, "Pileup");
      hMcRecoCutFlow->GetXaxis()->SetBinLabel(8, "GoodZvtx");
      hMcRecoCutFlow->GetXaxis()->SetBinLabel(9, "Accepted");
    }

    if (doprocessMCGen) {
      histos.add("CutFlow/MCGen/hEventCutFlow", "MC generated event cut flow", kTH1F, {{5, -0.5f, 4.5f}});
      auto hMcGenCutFlow = histos.get<TH1>(HIST("CutFlow/MCGen/hEventCutFlow"));
      hMcGenCutFlow->GetXaxis()->SetBinLabel(1, "All");
      hMcGenCutFlow->GetXaxis()->SetBinLabel(2, "Vz");
      hMcGenCutFlow->GetXaxis()->SetBinLabel(3, "INEL>0");
      hMcGenCutFlow->GetXaxis()->SetBinLabel(4, "Centrality");
      hMcGenCutFlow->GetXaxis()->SetBinLabel(5, "Accepted");
    }

    if (doprocessEventFactor) {
      histos.add("CutFlow/EventFactor/hEventAcceptedCutFlow", "Event Loss / Event Splitting: generated-event cut flow", kTH1F, {{6, -0.5f, 5.5f}});
      auto hEventFactorCutFlow = histos.get<TH1>(HIST("CutFlow/EventFactor/hEventAcceptedCutFlow"));
      hEventFactorCutFlow->GetXaxis()->SetBinLabel(1, "All");
      hEventFactorCutFlow->GetXaxis()->SetBinLabel(2, "Vz");
      hEventFactorCutFlow->GetXaxis()->SetBinLabel(3, "INEL>0");
      hEventFactorCutFlow->GetXaxis()->SetBinLabel(4, "HasRecoColl");
      hEventFactorCutFlow->GetXaxis()->SetBinLabel(5, "RecoCollAccepted");
      hEventFactorCutFlow->GetXaxis()->SetBinLabel(6, "EventAccepted");
    }

    if (doprocessMCGen) {
      histos.add("EfficiencyQA/hGeneratedEventCutFlow", "Generated-event cut flow (efficiency QA)", kTH1F, {{5, -0.5f, 4.5f}});
      auto hGenEventCutFlow = histos.get<TH1>(HIST("EfficiencyQA/hGeneratedEventCutFlow"));
      hGenEventCutFlow->GetXaxis()->SetBinLabel(1, "All generated events");
      hGenEventCutFlow->GetXaxis()->SetBinLabel(2, "|Vz| accepted");
      hGenEventCutFlow->GetXaxis()->SetBinLabel(3, "Truth INEL>0");
      hGenEventCutFlow->GetXaxis()->SetBinLabel(4, "Final generated event");
      hGenEventCutFlow->GetXaxis()->SetBinLabel(5, "Associated reconstructed event accepted");
    }

    if (doprocessMC) {
      histos.add("EfficiencyQA/hDeltaRecoCutFlow", "Generated-to-reconstructed #Delta cut flow (efficiency QA)", kTH1F, {{21, -0.5f, 20.5f}});
      auto hDeltaRecoCutFlow = histos.get<TH1>(HIST("EfficiencyQA/hDeltaRecoCutFlow"));
      hDeltaRecoCutFlow->GetXaxis()->SetBinLabel(1, "Generated Delta (event accepted)");
      hDeltaRecoCutFlow->GetXaxis()->SetBinLabel(2, "Delta -> p + pi");
      hDeltaRecoCutFlow->GetXaxis()->SetBinLabel(3, "Delta rapidity accepted");
      hDeltaRecoCutFlow->GetXaxis()->SetBinLabel(4, "Proton acceptance");
      hDeltaRecoCutFlow->GetXaxis()->SetBinLabel(5, "Pion acceptance");
      hDeltaRecoCutFlow->GetXaxis()->SetBinLabel(6, "Both daughters acceptance");
      hDeltaRecoCutFlow->GetXaxis()->SetBinLabel(7, "Proton reconstructed");
      hDeltaRecoCutFlow->GetXaxis()->SetBinLabel(8, "Pion reconstructed");
      hDeltaRecoCutFlow->GetXaxis()->SetBinLabel(9, "Both daughters reconstructed");
      hDeltaRecoCutFlow->GetXaxis()->SetBinLabel(10, "Proton track quality");
      hDeltaRecoCutFlow->GetXaxis()->SetBinLabel(11, "Pion track quality");
      hDeltaRecoCutFlow->GetXaxis()->SetBinLabel(12, "Both track quality");
      hDeltaRecoCutFlow->GetXaxis()->SetBinLabel(13, "Proton PID");
      hDeltaRecoCutFlow->GetXaxis()->SetBinLabel(14, "Pion PID");
      hDeltaRecoCutFlow->GetXaxis()->SetBinLabel(15, "Both PID");
      hDeltaRecoCutFlow->GetXaxis()->SetBinLabel(16, "Proton DCA");
      hDeltaRecoCutFlow->GetXaxis()->SetBinLabel(17, "Pion DCA");
      hDeltaRecoCutFlow->GetXaxis()->SetBinLabel(18, "Both DCA");
      hDeltaRecoCutFlow->GetXaxis()->SetBinLabel(19, "Common MC mother");
      hDeltaRecoCutFlow->GetXaxis()->SetBinLabel(20, "Common Delta mother");
      hDeltaRecoCutFlow->GetXaxis()->SetBinLabel(21, "Final reconstructed Delta");

      histos.add("EfficiencyQA/hTruthMatchCutFlow", "MC truth-matching cut flow (efficiency QA)", kTH1F, {{7, -0.5f, 6.5f}});
      auto hTruthMatchCutFlow = histos.get<TH1>(HIST("EfficiencyQA/hTruthMatchCutFlow"));
      hTruthMatchCutFlow->GetXaxis()->SetBinLabel(1, "Reco pair");
      hTruthMatchCutFlow->GetXaxis()->SetBinLabel(2, "Proton has MC label");
      hTruthMatchCutFlow->GetXaxis()->SetBinLabel(3, "Pion has MC label");
      hTruthMatchCutFlow->GetXaxis()->SetBinLabel(4, "Proton is proton");
      hTruthMatchCutFlow->GetXaxis()->SetBinLabel(5, "Pion is pion");
      hTruthMatchCutFlow->GetXaxis()->SetBinLabel(6, "Common MC mother");
      hTruthMatchCutFlow->GetXaxis()->SetBinLabel(7, "Mother is Delta");
    }
  } // end init()

  template <typename CollisionType>
  float getCentrality(CollisionType const& collision)
  {
    switch (evSel.cfgCentralityEstimator) {
      case delta_analysis::kFT0M:
        return collision.centFT0M();
      case delta_analysis::kFT0A:
        return collision.centFT0A();
      case delta_analysis::kFT0C:
        return collision.centFT0C();
      case delta_analysis::kFV0A:
        return collision.centFV0A();
      case delta_analysis::kNTPV:
        return collision.centNTPV();
      default:
        return collision.centFT0M();
    }
  }

  // INEL>0 (reconstructed): at least one PV-associated track within |eta| < 1.
  template <typename CollisionType>
  bool isRecoInelGt0(CollisionType const& collision)
  {
    return collision.multNTracksPVeta1() > 0;
  }

  template <typename McParticleType>
  bool isChargedPrimaryMC(McParticleType const& mcPart)
  {
    if (!mcPart.isPhysicalPrimary()) {
      return false;
    }
    auto* pdgParticle = pdgDB->GetParticle(mcPart.pdgCode());
    if (!pdgParticle) {
      return false;
    }
    return std::abs(pdgParticle->Charge()) > MinAbsCharge;
  }

  template <typename McParticleTableType>
  bool isTruthInelGt0(McParticleTableType const& mcParticlesInCollision)
  {
    for (auto const& mcPart : mcParticlesInCollision) {
      if (std::abs(mcPart.eta()) < 1.f && isChargedPrimaryMC(mcPart)) {
        return true;
      }
    }
    return false;
  }

  struct NoCutFlowTag {
  };
  struct DataCutFlowTag {
  };
  struct McRecoCutFlowTag {
  };

  template <typename Tag>
  void fillEventCutFlowBin(float bin)
  {
    if constexpr (std::is_same_v<Tag, DataCutFlowTag>) {
      histos.fill(HIST("CutFlow/Data/hEventCutFlow"), bin);
    } else if constexpr (std::is_same_v<Tag, McRecoCutFlowTag>) {
      histos.fill(HIST("CutFlow/MCReco/hEventCutFlow"), bin);
    }
    // NoCutFlowTag: intentionally does nothing.
  }

  template <typename Tag, typename CollisionType>
  bool passesEventSelectionImpl(CollisionType const& collision)
  {
    fillEventCutFlowBin<Tag>(0.f); // All collisions

    if (!collision.sel8()) {
      return false;
    }
    fillEventCutFlowBin<Tag>(1.f); // sel8

    if (evSel.cfgRequireRecoINELgt0 && !isRecoInelGt0(collision)) {
      return false;
    }
    fillEventCutFlowBin<Tag>(2.f); // Reconstructed INEL>0

    if (std::abs(collision.posZ()) > evSel.cfgCutVertex) {
      return false;
    }
    fillEventCutFlowBin<Tag>(3.f); // |Vz| < cfgCutVertex

    if (evSel.applyOccupancyInTimeRangeCut) {
      const int occ = collision.trackOccupancyInTimeRange();
      if (occ < evSel.cfgOccupancyMin || occ > evSel.cfgOccupancyMax) {
        return false;
      }
    }
    fillEventCutFlowBin<Tag>(4.f); // Occupancy cut

    fillEventCutFlowBin<Tag>(5.f); // Centrality range (bin retained for cut-flow numbering; no longer a cut)

    if (evSel.cfgUseNoSameBunchPileupCut &&
        !collision.selection_bit(o2::aod::evsel::kNoSameBunchPileup)) {
      return false;
    }
    fillEventCutFlowBin<Tag>(6.f); // NoSameBunchPileup

    if (evSel.cfgUseGoodZvtxFT0vsPVCut &&
        !collision.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV)) {
      return false;
    }
    fillEventCutFlowBin<Tag>(7.f); // GoodZvtxFT0vsPV

    if (evSel.cfgUseGoodITSLayersAll &&
        !collision.selection_bit(o2::aod::evsel::kIsGoodITSLayersAll)) {
      return false;
    }

    fillEventCutFlowBin<Tag>(8.f); // Final accepted event
    return true;
  }

  // passesEventSelection with optional EventSelection cuts
  template <typename CollisionType>
  bool passesEventSelection(CollisionType const& collision)
  {
    return passesEventSelectionImpl<NoCutFlowTag>(collision);
  }

  template <typename TrackType>
  bool passesBasicTrackSelection(TrackType const& track)
  {
    if (trackCuts.applyITSClusterCut &&
        track.itsNCls() < trackCuts.cfgMinITSClusters) {
      return false;
    }
    if (trackCuts.applyTPCSharedClusterCut &&
        track.tpcNClsShared() > trackCuts.cfgMaxTPCSharedClusters) {
      return false;
    }
    if (trackCuts.applyTPCFoundClusterCut &&
        track.tpcNClsFound() < trackCuts.cfgMinTPCClusters) {
      return false;
    }
    if (trackCuts.applyTPCCrossedRowsCut &&
        track.tpcNClsCrossedRows() < trackCuts.cfgMinTPCCrossedRows) {
      return false;
    }
    if (trackCuts.applyTPCCrossedRowsOverFindableCut &&
        track.tpcNClsCrossedRows() < trackCuts.cfgMinCrossedRowsOverFindable * track.tpcNClsFindable()) {
      return false;
    }
    if (trackCuts.applyTPCChi2NClCut &&
        track.tpcChi2NCl() > trackCuts.cfgMaxTPCChi2NCl) {
      return false;
    }
    if (trackCuts.applyITSChi2NClCut &&
        track.itsChi2NCl() > trackCuts.cfgMaxITSChi2NCl) {
      return false;
    }
    if (trackCuts.requirePrimaryTrack && !track.isPrimaryTrack()) {
      return false;
    }
    if (trackCuts.requireGlobalTrack && !track.isGlobalTrack()) {
      return false;
    }
    if (trackCuts.requireGlobalTrackWoDCA && !track.isGlobalTrackWoDCA()) {
      return false;
    }
    if (trackCuts.requirePVContributor && !track.isPVContributor()) {
      return false;
    }
    return true;
  }

  template <typename TrackType>
  bool passesProtonDCASelection(TrackType const& track)
  {
    if (dcaCuts.isApplyPtDepDCAxyCut) {
      const float dcaConst = dcaCuts.dcaXYConst;
      const float dcaCoeff = dcaCuts.dcaXYPtCoeff;
      const float dcaExp = dcaCuts.dcaXYPtExponent;
      const float maxDCAxy = dcaConst + dcaCoeff / std::pow(track.pt(), dcaExp);
      return (std::abs(track.dcaXY()) < maxDCAxy) && (std::abs(track.dcaZ()) < dcaCuts.cfgCutDCAz);
    }

    const int nBins = static_cast<int>(mProtonDCAPtEdges.size()) - 1;
    const float pt = track.pt();
    bool passed = false;
    for (int i = 0; i < nBins; ++i) {
      if (pt >= mProtonDCAPtEdges[i] && pt < mProtonDCAPtEdges[i + 1] &&
          std::abs(track.dcaXY()) < mProtonMaxDCAxy[i]) {
        passed = true;
        break;
      }
    }
    return passed && (std::abs(track.dcaZ()) < dcaCuts.cfgCutDCAz);
  }

  template <typename TrackType>
  bool passesPionDCASelection(TrackType const& track)
  {
    if (dcaCuts.isApplyPtDepDCAxyCut) {
      const float dcaConst = dcaCuts.dcaXYConst;
      const float dcaCoeff = dcaCuts.dcaXYPtCoeff;
      const float dcaExp = dcaCuts.dcaXYPtExponent;
      const float maxDCAxy = dcaConst + dcaCoeff / std::pow(track.pt(), dcaExp);
      return (std::abs(track.dcaXY()) < maxDCAxy) && (std::abs(track.dcaZ()) < dcaCuts.cfgCutDCAz);
    }

    const int nBins = static_cast<int>(mPionDCAPtEdges.size()) - 1;
    const float pt = track.pt();
    bool passed = false;
    for (int i = 0; i < nBins; ++i) {
      if (pt >= mPionDCAPtEdges[i] && pt < mPionDCAPtEdges[i + 1] &&
          std::abs(track.dcaXY()) < mPionMaxDCAxy[i]) {
        passed = true;
        break;
      }
    }
    return passed && (std::abs(track.dcaZ()) < dcaCuts.cfgCutDCAz);
  }

  // ── PID decision flow ────────────────────────────────────────────────────────────────────────────
  template <typename TrackType>
  bool passesProtonPID(TrackType const& track, float totalMomentum)
  {
    const float tpcNSigPi = std::abs(track.tpcNSigmaPi());
    const float tpcNSigPr = std::abs(track.tpcNSigmaPr());
    const float tofNSigPi = std::abs(track.tofNSigmaPi());
    const float tofNSigPr = std::abs(track.tofNSigmaPr());

    const bool useTOF = !pidShared.useTPCOnlyPID && track.hasTOF();

    if (useTOF) {
      // Combined TPC+TOF PID - used whenever TOF is available, regardless of momentum.
      if (protonPID.combinedNSigmaCutProton < 0) {
        // Asymmetric mode: independent TPC and TOF nSigma windows.
        if (track.tofNSigmaPr() < protonPID.minTOFNSigmaProton) {
          return false;
        }
        bool tofPassed = false;
        const int nTOFBins = static_cast<int>(mProtonTOFMomBins.size());
        for (int i = 0; i < nTOFBins - 1; ++i) {
          if (totalMomentum >= mProtonTOFMomBins[i] && totalMomentum < mProtonTOFMomBins[i + 1] &&
              tofNSigPr < mProtonTOFNSigCuts[i] && tofNSigPi > pidShared.tofNSigmaVetoThreshold) {
            tofPassed = true;
            break;
          }
        }
        if (track.tpcNSigmaPr() < protonPID.minCombinedNSigmaProton) {
          return false;
        }
        const bool tpcPassed = tpcNSigPr < static_cast<float>(protonPID.maxTPCNSigmaProton) && tpcNSigPi > pidShared.tpcNSigmaVetoThreshold;
        return tofPassed && tpcPassed;
      }

      // Circular mode: joint TPC+TOF nSigma radius.
      const float shiftedTofNSigPr = track.tofNSigmaPr() - static_cast<float>(protonPID.shiftInNsigmaTOFProton);
      const float combinedNSigPr = tpcNSigPr * tpcNSigPr + shiftedTofNSigPr * shiftedTofNSigPr;
      const float combinedNSigPi = tpcNSigPi * tpcNSigPi + tofNSigPi * tofNSigPi;
      const auto circularCutSq = static_cast<float>(protonPID.combinedNSigmaCutProton * protonPID.combinedNSigmaCutProton);
      const float circularVetoCutSq = pidShared.tpcNSigmaVetoThreshold * pidShared.tpcNSigmaVetoThreshold +
                                      pidShared.tofNSigmaVetoThreshold * pidShared.tofNSigmaVetoThreshold;
      return combinedNSigPr < circularCutSq && combinedNSigPi > circularVetoCutSq;
    }

    // No usable TOF: above the momentum threshold, TOF is mandatory -> reject.
    if (totalMomentum >= protonPID.minProtonMomentum) {
      return false;
    }

    // TPC-only PID below the momentum threshold, using the momentum-binned TPC cuts.
    const int nTPCBins = static_cast<int>(mProtonTPCMomBins.size());
    for (int i = 0; i < nTPCBins - 1; ++i) {
      if (totalMomentum >= mProtonTPCMomBins[i] && totalMomentum < mProtonTPCMomBins[i + 1]) {
        return tpcNSigPr < mProtonTPCNSigCuts[i] && tpcNSigPi > pidShared.tpcNSigmaVetoThreshold;
      }
    }
    return false;
  }

  template <typename TrackType>
  bool passesPionPID(TrackType const& track, float totalMomentum)
  {
    const float tpcNSigPi = std::abs(track.tpcNSigmaPi());
    const float tpcNSigPr = std::abs(track.tpcNSigmaPr());
    const float tofNSigPi = std::abs(track.tofNSigmaPi());
    const float tofNSigPr = std::abs(track.tofNSigmaPr());

    const bool useTOF = !pidShared.useTPCOnlyPID && track.hasTOF();

    if (useTOF) {
      // Combined TPC+TOF PID - used whenever TOF is available, regardless of momentum.
      if (pionPID.combinedNSigmaCutPion < 0) {
        // Asymmetric mode: independent TPC and TOF nSigma windows.
        if (track.tofNSigmaPi() < pionPID.minTOFNSigmaPion) {
          return false;
        }
        bool tofPassed = false;
        const int nTOFBins = static_cast<int>(mPionTOFMomBins.size());
        for (int i = 0; i < nTOFBins - 1; ++i) {
          if (totalMomentum >= mPionTOFMomBins[i] && totalMomentum < mPionTOFMomBins[i + 1] &&
              tofNSigPi < mPionTOFNSigCuts[i] && tofNSigPr > pidShared.tofNSigmaVetoThreshold) {
            tofPassed = true;
            break;
          }
        }
        if (track.tpcNSigmaPi() < pionPID.minCombinedNSigmaPion) {
          return false;
        }
        const bool tpcPassed = tpcNSigPi < static_cast<float>(pionPID.maxTPCNSigmaPion) && tpcNSigPr > pidShared.tpcNSigmaVetoThreshold;
        return tofPassed && tpcPassed;
      }

      // Circular mode: joint TPC+TOF nSigma radius.
      const float shiftedTofNSigPi = track.tofNSigmaPi() - static_cast<float>(pionPID.shiftInNsigmaTOFPion);
      const float combinedNSigPi = tpcNSigPi * tpcNSigPi + shiftedTofNSigPi * shiftedTofNSigPi;
      const float combinedNSigPr = tpcNSigPr * tpcNSigPr + tofNSigPr * tofNSigPr;
      const auto circularCutSq = static_cast<float>(pionPID.combinedNSigmaCutPion * pionPID.combinedNSigmaCutPion);
      const float circularVetoCutSq = pidShared.tpcNSigmaVetoThreshold * pidShared.tpcNSigmaVetoThreshold +
                                      pidShared.tofNSigmaVetoThreshold * pidShared.tofNSigmaVetoThreshold;
      return combinedNSigPi < circularCutSq && combinedNSigPr > circularVetoCutSq;
    }

    // No usable TOF: above the momentum threshold, TOF is mandatory -> reject.
    if (totalMomentum >= pionPID.minPionMomentum) {
      return false;
    }

    // TPC-only PID below the momentum threshold, using the momentum-binned TPC cuts.
    const int nTPCBins = static_cast<int>(mPionTPCMomBins.size());
    for (int i = 0; i < nTPCBins - 1; ++i) {
      if (totalMomentum >= mPionTPCMomBins[i] && totalMomentum < mPionTPCMomBins[i + 1]) {
        return tpcNSigPi < mPionTPCNSigCuts[i] && tpcNSigPr > pidShared.tpcNSigmaVetoThreshold;
      }
    }
    return false;
  }

  template <typename TrackType>
  void fillQAProton(TrackType const& track, float totalMomentum, float centralityPercent)
  {
    const float pt = track.pt();
    const float tpcNSigPr = track.tpcNSigmaPr();
    histos.fill(HIST("QAafter/Proton/dcaXYvsPt"), pt, track.dcaXY());
    histos.fill(HIST("QAafter/Proton/dcaZvsPt"), pt, track.dcaZ());
    histos.fill(HIST("QAafter/Proton/dcaXYdist"), track.dcaXY());
    histos.fill(HIST("QAafter/Proton/dcaZdist"), track.dcaZ());
    histos.fill(HIST("QAafter/Proton/tpcNSigmaVsMomentum"), totalMomentum, tpcNSigPr);
    histos.fill(HIST("QAafter/Proton/tpcNSigmaVsPt"), pt, tpcNSigPr);
    histos.fill(HIST("QAafter/Proton/tpcNSigmaVsCentrality"), centralityPercent, tpcNSigPr);
    histos.fill(HIST("QAafter/Proton/tpcNSigmaPionContamVsPt"), pt, track.tpcNSigmaPi());
    histos.fill(HIST("QAafter/Proton/tpcNSigmaKaonContamVsPt"), pt, track.tpcNSigmaKa());
    histos.fill(HIST("QAafter/Proton/tpcCrossedRowsVsPt"), pt, track.tpcNClsCrossedRows());
    histos.fill(HIST("QAafter/Proton/tpcClustersFoundVsPt"), pt, track.tpcNClsFound());
    if (!pidShared.useTPCOnlyPID && track.hasTOF()) {
      const float tofNSigPr = track.tofNSigmaPr() - static_cast<float>(protonPID.shiftInNsigmaTOFProton);
      histos.fill(HIST("QAafter/Proton/tofNSigmaVsMomentum"), totalMomentum, tofNSigPr);
      histos.fill(HIST("QAafter/Proton/tofNSigmaVsPt"), pt, tofNSigPr);
      histos.fill(HIST("QAafter/Proton/tofNSigmaVsCentrality"), centralityPercent, tofNSigPr);
      histos.fill(HIST("QAafter/Proton/tofNSigmaVsTPCNSigma"), tpcNSigPr, tofNSigPr);
      histos.fill(HIST("QAafter/Proton/tofNSigmaPionContamVsMomentum"), totalMomentum, track.tofNSigmaPi());
    }
  }

  template <typename TrackType>
  void fillQAPion(TrackType const& track, float totalMomentum, float centralityPercent)
  {
    const float pt = track.pt();
    const float tpcNSigPi = track.tpcNSigmaPi();
    histos.fill(HIST("QAafter/Pion/dcaXYvsPt"), pt, track.dcaXY());
    histos.fill(HIST("QAafter/Pion/dcaZvsPt"), pt, track.dcaZ());
    histos.fill(HIST("QAafter/Pion/dcaXYdist"), track.dcaXY());
    histos.fill(HIST("QAafter/Pion/dcaZdist"), track.dcaZ());
    histos.fill(HIST("QAafter/Pion/tpcNSigmaVsMomentum"), totalMomentum, tpcNSigPi);
    histos.fill(HIST("QAafter/Pion/tpcNSigmaVsPt"), pt, tpcNSigPi);
    histos.fill(HIST("QAafter/Pion/tpcNSigmaVsCentrality"), centralityPercent, tpcNSigPi);
    histos.fill(HIST("QAafter/Pion/tpcNSigmaProtonContamVsPt"), pt, track.tpcNSigmaPr());
    histos.fill(HIST("QAafter/Pion/tpcNSigmaKaonContamVsPt"), pt, track.tpcNSigmaKa());
    histos.fill(HIST("QAafter/Pion/tpcCrossedRowsVsPt"), pt, track.tpcNClsCrossedRows());
    histos.fill(HIST("QAafter/Pion/tpcClustersFoundVsPt"), pt, track.tpcNClsFound());
    if (!pidShared.useTPCOnlyPID && track.hasTOF()) {
      const float tofNSigPi = track.tofNSigmaPi() - static_cast<float>(pionPID.shiftInNsigmaTOFPion);
      histos.fill(HIST("QAafter/Pion/tofNSigmaVsMomentum"), totalMomentum, tofNSigPi);
      histos.fill(HIST("QAafter/Pion/tofNSigmaVsPt"), pt, tofNSigPi);
      histos.fill(HIST("QAafter/Pion/tofNSigmaVsCentrality"), centralityPercent, tofNSigPi);
      histos.fill(HIST("QAafter/Pion/tofNSigmaVsTPCNSigma"), tpcNSigPi, tofNSigPi);
      histos.fill(HIST("QAafter/Pion/tofNSigmaProtonContamVsMomentum"), totalMomentum, track.tofNSigmaPr());
    }
  }

  template <typename TrackType>
  void fillQAMCProton(TrackType const& track, float totalMomentum, float centralityPercent)
  {
    const float pt = track.pt();
    const float tpcNSigPr = track.tpcNSigmaPr();
    histos.fill(HIST("QAMC/Proton/dcaXYvsPt"), pt, track.dcaXY());
    histos.fill(HIST("QAMC/Proton/dcaZvsPt"), pt, track.dcaZ());
    histos.fill(HIST("QAMC/Proton/dcaXYdist"), track.dcaXY());
    histos.fill(HIST("QAMC/Proton/dcaZdist"), track.dcaZ());
    histos.fill(HIST("QAMC/Proton/tpcNSigmaVsMomentum"), totalMomentum, tpcNSigPr);
    histos.fill(HIST("QAMC/Proton/tpcNSigmaVsPt"), pt, tpcNSigPr);
    histos.fill(HIST("QAMC/Proton/tpcNSigmaVsCentrality"), centralityPercent, tpcNSigPr);
    histos.fill(HIST("QAMC/Proton/tpcNSigmaPionContamVsPt"), pt, track.tpcNSigmaPi());
    histos.fill(HIST("QAMC/Proton/tpcNSigmaKaonContamVsPt"), pt, track.tpcNSigmaKa());
    histos.fill(HIST("QAMC/Proton/tpcCrossedRowsVsPt"), pt, track.tpcNClsCrossedRows());
    histos.fill(HIST("QAMC/Proton/tpcClustersFoundVsPt"), pt, track.tpcNClsFound());
    if (!pidShared.useTPCOnlyPID && track.hasTOF()) {
      const float tofNSigPr = track.tofNSigmaPr() - static_cast<float>(protonPID.shiftInNsigmaTOFProton);
      histos.fill(HIST("QAMC/Proton/tofNSigmaVsMomentum"), totalMomentum, tofNSigPr);
      histos.fill(HIST("QAMC/Proton/tofNSigmaVsPt"), pt, tofNSigPr);
      histos.fill(HIST("QAMC/Proton/tofNSigmaVsCentrality"), centralityPercent, tofNSigPr);
      histos.fill(HIST("QAMC/Proton/tofNSigmaVsTPCNSigma"), tpcNSigPr, tofNSigPr);
      histos.fill(HIST("QAMC/Proton/tofNSigmaPionContamVsMomentum"), totalMomentum, track.tofNSigmaPi());
    }
  }

  template <typename TrackType>
  void fillQAMCPion(TrackType const& track, float totalMomentum, float centralityPercent)
  {
    const float pt = track.pt();
    const float tpcNSigPi = track.tpcNSigmaPi();
    histos.fill(HIST("QAMC/Pion/dcaXYvsPt"), pt, track.dcaXY());
    histos.fill(HIST("QAMC/Pion/dcaZvsPt"), pt, track.dcaZ());
    histos.fill(HIST("QAMC/Pion/dcaXYdist"), track.dcaXY());
    histos.fill(HIST("QAMC/Pion/dcaZdist"), track.dcaZ());
    histos.fill(HIST("QAMC/Pion/tpcNSigmaVsMomentum"), totalMomentum, tpcNSigPi);
    histos.fill(HIST("QAMC/Pion/tpcNSigmaVsPt"), pt, tpcNSigPi);
    histos.fill(HIST("QAMC/Pion/tpcNSigmaVsCentrality"), centralityPercent, tpcNSigPi);
    histos.fill(HIST("QAMC/Pion/tpcNSigmaProtonContamVsPt"), pt, track.tpcNSigmaPr());
    histos.fill(HIST("QAMC/Pion/tpcNSigmaKaonContamVsPt"), pt, track.tpcNSigmaKa());
    histos.fill(HIST("QAMC/Pion/tpcCrossedRowsVsPt"), pt, track.tpcNClsCrossedRows());
    histos.fill(HIST("QAMC/Pion/tpcClustersFoundVsPt"), pt, track.tpcNClsFound());
    if (!pidShared.useTPCOnlyPID && track.hasTOF()) {
      const float tofNSigPi = track.tofNSigmaPi() - static_cast<float>(pionPID.shiftInNsigmaTOFPion);
      histos.fill(HIST("QAMC/Pion/tofNSigmaVsMomentum"), totalMomentum, tofNSigPi);
      histos.fill(HIST("QAMC/Pion/tofNSigmaVsPt"), pt, tofNSigPi);
      histos.fill(HIST("QAMC/Pion/tofNSigmaVsCentrality"), centralityPercent, tofNSigPi);
      histos.fill(HIST("QAMC/Pion/tofNSigmaVsTPCNSigma"), tpcNSigPi, tofNSigPi);
      histos.fill(HIST("QAMC/Pion/tofNSigmaProtonContamVsMomentum"), totalMomentum, track.tofNSigmaPr());
    }
  }

  void fillDeltaHistogramSameEvent(int protonSign, int pionSign, float pairPt, float pairMass, float centrality, float rapidity)
  {
    if (protonSign > 0) {
      if (pionSign > 0) {
        histos.fill(HIST("Analysis/hDeltaPlusPlusInvMass"), pairPt, pairMass);
        histos.fill(HIST("THnSparse/hDeltaPlusPlus"), pairMass, pairPt, centrality, rapidity);
      } else {
        histos.fill(HIST("Analysis/hDeltaZeroInvMass"), pairPt, pairMass);
        histos.fill(HIST("THnSparse/hDeltaZero"), pairMass, pairPt, centrality, rapidity);
      }
    } else {
      if (pionSign < 0) {
        histos.fill(HIST("Analysis/hAntiDeltaPlusPlusInvMass"), pairPt, pairMass);
        histos.fill(HIST("THnSparse/hAntiDeltaPlusPlus"), pairMass, pairPt, centrality, rapidity);
      } else {
        histos.fill(HIST("Analysis/hAntiDeltaZeroInvMass"), pairPt, pairMass);
        histos.fill(HIST("THnSparse/hAntiDeltaZero"), pairMass, pairPt, centrality, rapidity);
      }
    }
  }

  void fillDeltaHistogramMixedEvent(int protonSign, int pionSign, float pairPt, float pairMass, float centrality, float rapidity)
  {
    if (protonSign > 0) {
      if (pionSign > 0) {
        histos.fill(HIST("Analysis/hDeltaPlusPlusInvMassEM"), pairPt, pairMass);
        histos.fill(HIST("THnSparse/hDeltaPlusPlusEM"), pairMass, pairPt, centrality, rapidity);
      } else {
        histos.fill(HIST("Analysis/hDeltaZeroInvMassEM"), pairPt, pairMass);
        histos.fill(HIST("THnSparse/hDeltaZeroEM"), pairMass, pairPt, centrality, rapidity);
      }
    } else {
      if (pionSign < 0) {
        histos.fill(HIST("Analysis/hAntiDeltaPlusPlusInvMassEM"), pairPt, pairMass);
        histos.fill(HIST("THnSparse/hAntiDeltaPlusPlusEM"), pairMass, pairPt, centrality, rapidity);
      } else {
        histos.fill(HIST("Analysis/hAntiDeltaZeroInvMassEM"), pairPt, pairMass);
        histos.fill(HIST("THnSparse/hAntiDeltaZeroEM"), pairMass, pairPt, centrality, rapidity);
      }
    }
  }

  void fillDeltaHistogramMC(int protonSign, int pionSign, float pairPt, float pairMass, float centrality, float rapidity)
  {
    if (protonSign > 0) {
      if (pionSign > 0) {
        histos.fill(HIST("Analysis/hDeltaPlusPlusInvMassMC"), pairPt, pairMass);
        histos.fill(HIST("THnSparse/hDeltaPlusPlusMC"), pairMass, pairPt, centrality, rapidity);
      } else {
        histos.fill(HIST("Analysis/hDeltaZeroInvMassMC"), pairPt, pairMass);
        histos.fill(HIST("THnSparse/hDeltaZeroMC"), pairMass, pairPt, centrality, rapidity);
      }
    } else {
      if (pionSign < 0) {
        histos.fill(HIST("Analysis/hAntiDeltaPlusPlusInvMassMC"), pairPt, pairMass);
        histos.fill(HIST("THnSparse/hAntiDeltaPlusPlusMC"), pairMass, pairPt, centrality, rapidity);
      } else {
        histos.fill(HIST("Analysis/hAntiDeltaZeroInvMassMC"), pairPt, pairMass);
        histos.fill(HIST("THnSparse/hAntiDeltaZeroMC"), pairMass, pairPt, centrality, rapidity);
      }
    }
  }

  void fillDeltaHistogramMCReco(int protonSign, int pionSign, float pairPt, float pairMass, float centrality, float rapidity)
  {
    if (protonSign > 0) {
      if (pionSign > 0) {
        histos.fill(HIST("AnalysisMCReco/hDeltaPlusPlusInvMassReco"), pairPt, pairMass);
        histos.fill(HIST("THnSparseMCReco/hDeltaPlusPlusReco"), pairMass, pairPt, centrality, rapidity);
      } else {
        histos.fill(HIST("AnalysisMCReco/hDeltaZeroInvMassReco"), pairPt, pairMass);
        histos.fill(HIST("THnSparseMCReco/hDeltaZeroReco"), pairMass, pairPt, centrality, rapidity);
      }
    } else {
      if (pionSign < 0) {
        histos.fill(HIST("AnalysisMCReco/hAntiDeltaPlusPlusInvMassReco"), pairPt, pairMass);
        histos.fill(HIST("THnSparseMCReco/hAntiDeltaPlusPlusReco"), pairMass, pairPt, centrality, rapidity);
      } else {
        histos.fill(HIST("AnalysisMCReco/hAntiDeltaZeroInvMassReco"), pairPt, pairMass);
        histos.fill(HIST("THnSparseMCReco/hAntiDeltaZeroReco"), pairMass, pairPt, centrality, rapidity);
      }
    }
  }

  // MCReco EVENT MIXING ONLY - fills the dedicated MCReco-EM histograms. Never called with
  // truth-matching information: mixed-event daughters come from two different MC collisions,
  // so a common Delta mother is not physically meaningful (see fillInvariantMassHistogramsMCMixedFromPools()).
  void fillDeltaHistogramMCRecoMixedEvent(int protonSign, int pionSign, float pairPt, float pairMass, float centrality, float rapidity)
  {
    if (protonSign > 0) {
      if (pionSign > 0) {
        histos.fill(HIST("AnalysisMCReco/hDeltaPlusPlusInvMassEM"), pairPt, pairMass);
        histos.fill(HIST("THnSparseMCReco/hDeltaPlusPlusEM"), pairMass, pairPt, centrality, rapidity);
      } else {
        histos.fill(HIST("AnalysisMCReco/hDeltaZeroInvMassEM"), pairPt, pairMass);
        histos.fill(HIST("THnSparseMCReco/hDeltaZeroEM"), pairMass, pairPt, centrality, rapidity);
      }
    } else {
      if (pionSign < 0) {
        histos.fill(HIST("AnalysisMCReco/hAntiDeltaPlusPlusInvMassEM"), pairPt, pairMass);
        histos.fill(HIST("THnSparseMCReco/hAntiDeltaPlusPlusEM"), pairMass, pairPt, centrality, rapidity);
      } else {
        histos.fill(HIST("AnalysisMCReco/hAntiDeltaZeroInvMassEM"), pairPt, pairMass);
        histos.fill(HIST("THnSparseMCReco/hAntiDeltaZeroEM"), pairMass, pairPt, centrality, rapidity);
      }
    }
  }

  // Fills ONE rotated pair into the rotational-background histograms.
  //   isMCReco = false -> DATA histograms        (Analysis/..Rot,        THnSparse/..Rot)
  //   isMCReco = true  -> MC-reco histograms     (AnalysisMCReco/..Rot,  THnSparseMCReco/..Rot)
  template <bool isMCReco>
  void fillDeltaHistogramRotated(int protonSign, int pionSign, float pairPt, float pairMass, float centrality, float rapidity, float weight)
  {
    if constexpr (isMCReco) {
      if (protonSign > 0) {
        if (pionSign > 0) {
          histos.fill(HIST("AnalysisMCReco/hDeltaPlusPlusInvMassRot"), pairPt, pairMass, weight);
          histos.fill(HIST("THnSparseMCReco/hDeltaPlusPlusRot"), pairMass, pairPt, centrality, rapidity, weight);
        } else {
          histos.fill(HIST("AnalysisMCReco/hDeltaZeroInvMassRot"), pairPt, pairMass, weight);
          histos.fill(HIST("THnSparseMCReco/hDeltaZeroRot"), pairMass, pairPt, centrality, rapidity, weight);
        }
      } else {
        if (pionSign < 0) {
          histos.fill(HIST("AnalysisMCReco/hAntiDeltaPlusPlusInvMassRot"), pairPt, pairMass, weight);
          histos.fill(HIST("THnSparseMCReco/hAntiDeltaPlusPlusRot"), pairMass, pairPt, centrality, rapidity, weight);
        } else {
          histos.fill(HIST("AnalysisMCReco/hAntiDeltaZeroInvMassRot"), pairPt, pairMass, weight);
          histos.fill(HIST("THnSparseMCReco/hAntiDeltaZeroRot"), pairMass, pairPt, centrality, rapidity, weight);
        }
      }
    } else {
      if (protonSign > 0) {
        if (pionSign > 0) {
          histos.fill(HIST("Analysis/hDeltaPlusPlusInvMassRot"), pairPt, pairMass, weight);
          histos.fill(HIST("THnSparse/hDeltaPlusPlusRot"), pairMass, pairPt, centrality, rapidity, weight);
        } else {
          histos.fill(HIST("Analysis/hDeltaZeroInvMassRot"), pairPt, pairMass, weight);
          histos.fill(HIST("THnSparse/hDeltaZeroRot"), pairMass, pairPt, centrality, rapidity, weight);
        }
      } else {
        if (pionSign < 0) {
          histos.fill(HIST("Analysis/hAntiDeltaPlusPlusInvMassRot"), pairPt, pairMass, weight);
          histos.fill(HIST("THnSparse/hAntiDeltaPlusPlusRot"), pairMass, pairPt, centrality, rapidity, weight);
        } else {
          histos.fill(HIST("Analysis/hAntiDeltaZeroInvMassRot"), pairPt, pairMass, weight);
          histos.fill(HIST("THnSparse/hAntiDeltaZeroRot"), pairMass, pairPt, centrality, rapidity, weight);
        }
      }
    }
  }

  // Rotational background: rotate the pion phi by PI +/- PI/rotationAngleWindow (numberOfRotations
  template <bool isMCReco = false>
  void fillRotationalBackground(int protonSign, int pionSign, float pxProton, float pyProton, float pzProton, float pionPhi, float pionPt, float pzPion, float centrality)
  {
    if (rotBkg.numberOfRotations <= 0) {
      return;
    }
    const float weight = rotBkg.applyRotationWeight ? 1.f / static_cast<float>(rotBkg.numberOfRotations) : 1.f;
    const float rotWindowHalf = o2::constants::math::PI / static_cast<float>(rotBkg.rotationAngleWindow);

    for (int iRot = 0; iRot < rotBkg.numberOfRotations; ++iRot) {
      float rotAngle = 0.f;
      if (rotBkg.numberOfRotations == 1) {
        rotAngle = o2::constants::math::PI;
      } else {
        rotAngle = (o2::constants::math::PI - rotWindowHalf) +
                   static_cast<float>(iRot + 1) * (2.f * rotWindowHalf / static_cast<float>(rotBkg.numberOfRotations + 1));
      }
      const float newPhi = RecoDecay::constrainAngle(pionPhi + rotAngle, 0.f);
      const float pxPionRot = pionPt * std::cos(newPhi);
      const float pyPionRot = pionPt * std::sin(newPhi);
      const std::array<std::array<float, 3>, 2> rotMomenta = {
        std::array<float, 3>{pxProton, pyProton, pzProton},
        std::array<float, 3>{pxPionRot, pyPionRot, pzPion}};
      const float rotMass = RecoDecay::m(rotMomenta, kProtonPionMasses);
      const float rotPt = RecoDecay::pt(std::array{pxProton + pxPionRot, pyProton + pyPionRot});
      const float rotY = RecoDecay::y(
        std::array{pxProton + pxPionRot, pyProton + pyPionRot, pzProton + pzPion}, rotMass);
      if (rotY < trackCuts.cfgMinY || rotY > trackCuts.cfgMaxY) {
        continue;
      }

      fillDeltaHistogramRotated<isMCReco>(protonSign, pionSign, rotPt, rotMass, centrality, rotY, weight);
    }
  }

  void fillPairQABefore(float pxPr, float pyPr, float pzPr, float pxPi, float pyPi, float pzPi, float momPr, float momPi)
  {
    const float cosAngle = std::clamp((pxPr * pxPi + pyPr * pyPi + pzPr * pzPi) / (momPr * momPi), -1.f, 1.f);
    histos.fill(HIST("QAChecks/Pair/hOpeningAngleBefore"), std::acos(cosAngle));
  }

  void fillPairQAAfter(float pxPr, float pyPr, float pzPr, float pxPi, float pyPi, float pzPi, float momPr, float momPi)
  {
    const float cosAngle = std::clamp((pxPr * pxPi + pyPr * pyPi + pzPr * pzPi) / (momPr * momPi), -1.f, 1.f);
    histos.fill(HIST("QAChecks/Pair/hOpeningAngleAfter"), std::acos(cosAngle));
  }

  // ── EfficiencyQA-only helpers (used exclusively to fill EfficiencyQA/hDeltaRecoCutFlow) ────
  // These do not feed into, and are not called by, any existing selection or histogram fill.
  // They exist solely so the diagnostic cut flow can reuse the existing selection functions
  // verbatim instead of re-implementing any cut.
  struct EfficiencyQADaughterMatch {
    bool found = false;        // a reconstructed track carrying this MC daughter's label was found
    bool trackQuality = false; // that track passes the existing passesBasicTrackSelection()
    bool pid = false;          // that track passes the existing passesProtonPID()/passesPionPID()
    bool dca = false;          // that track passes the existing passesProtonDCASelection()/passesPionDCASelection()
  };

  template <typename TracksSlice, typename McPart>
  EfficiencyQADaughterMatch matchDaughterForEfficiencyQA(TracksSlice const& tracksSlice, McPart const& mcDaughter, bool isProton)
  {
    EfficiencyQADaughterMatch result;
    for (auto const& trk : tracksSlice) {
      if (!trk.has_mcParticle() || trk.mcParticle().globalIndex() != mcDaughter.globalIndex()) {
        continue;
      }
      result.found = true;
      result.trackQuality = passesBasicTrackSelection(trk);
      const float mom = RecoDecay::p(trk.px(), trk.py(), trk.pz());
      if (isProton) {
        result.pid = passesProtonPID(trk, mom);
        result.dca = passesProtonDCASelection(trk);
      } else {
        result.pid = passesPionPID(trk, mom);
        result.dca = passesPionDCASelection(trk);
      }
      break;
    }
    return result;
  }

  template <typename McPart>
  std::pair<bool, bool> checkCommonMotherForEfficiencyQA(McPart const& mcA, McPart const& mcB)
  {
    bool anyCommon = false;
    bool motherIsDelta = false;
    for (const auto& motherA : mcA.template mothers_as<aod::McParticles>()) {
      for (const auto& motherB : mcB.template mothers_as<aod::McParticles>()) {
        if (motherA != motherB) {
          continue;
        }
        anyCommon = true;
        if (std::abs(motherA.pdgCode()) == delta_analysis::PdgDeltaPlusPlus ||
            std::abs(motherA.pdgCode()) == delta_analysis::PdgDeltaZero) {
          motherIsDelta = true;
        }
        break;
      }
      if (motherIsDelta) {
        break;
      }
    }
    return {anyCommon, motherIsDelta};
  }

  struct TrackCandidate {
    float px, py, pz, pt, eta, phi, dcaXY, dcaZ;
    float mom;
    int sign;
    bool hasTOF;
    float tpcNSigmaPr, tpcNSigmaPi;
    uint64_t globalIndex;
  };

  // Copies the quantities needed downstream from a track into a TrackCandidate (mom = |p| is passed in
  // so it is not recomputed).
  template <typename TrackType>
  TrackCandidate makeTrackCandidate(TrackType const& track, float mom)
  {
    TrackCandidate cand{};
    cand.px = track.px();
    cand.py = track.py();
    cand.pz = track.pz();
    cand.pt = track.pt();
    cand.eta = track.eta();
    cand.phi = track.phi();
    cand.dcaXY = track.dcaXY();
    cand.dcaZ = track.dcaZ();
    cand.mom = mom;
    cand.sign = track.sign();
    cand.hasTOF = track.hasTOF();
    cand.tpcNSigmaPr = track.tpcNSigmaPr();
    cand.tpcNSigmaPi = track.tpcNSigmaPi();
    cand.globalIndex = track.globalIndex();
    return cand;
  }

  template <typename TrackType>
  bool isProtonCandidate(TrackType const& track, float mom)
  {
    return passesProtonPID(track, mom) && passesProtonDCASelection(track) &&
           !(protonPID.requireTOFForProton && !track.hasTOF());
  }

  template <typename TrackType>
  bool isPionCandidate(TrackType const& track, float mom)
  {
    return passesPionPID(track, mom) && passesPionDCASelection(track) &&
           !(pionPID.requireTOFForPion && !track.hasTOF());
  }

  template <typename TrackCollection>
  void buildCandidatePools(TrackCollection const& tracks, std::vector<TrackCandidate>& protons, std::vector<TrackCandidate>& pions)
  {
    protons.clear();
    pions.clear();
    for (auto const& track : tracks) {
      if (!passesBasicTrackSelection(track)) {
        continue;
      }
      const float mom = RecoDecay::p(track.px(), track.py(), track.pz());
      const bool isProton = isProtonCandidate(track, mom);
      const bool isPion = isPionCandidate(track, mom);
      if (!isProton && !isPion) {
        continue;
      }
      const TrackCandidate cand = makeTrackCandidate(track, mom);
      if (isProton) {
        protons.push_back(cand);
      }
      if (isPion) {
        pions.push_back(cand);
      }
    }
  }

  // Fills ONE momentum-axis rotated pair into the dedicated RotMom histograms.
  //   isMCReco = false -> DATA histograms        (Analysis/..RotMom,        THnSparse/..RotMom)
  //   isMCReco = true  -> MC-reco histograms     (AnalysisMCReco/..RotMom,  THnSparseMCReco/..RotMom)
  template <bool isMCReco>
  void fillDeltaHistogramMomRot(int protonSign, int pionSign, float pairPt, float pairMass, float centrality, float rapidity, float weight)
  {
    if constexpr (isMCReco) {
      if (protonSign > 0) {
        if (pionSign > 0) {
          histos.fill(HIST("AnalysisMCReco/hDeltaPlusPlusInvMassRotMom"), pairPt, pairMass, weight);
          histos.fill(HIST("THnSparseMCReco/hDeltaPlusPlusRotMom"), pairMass, pairPt, centrality, rapidity, weight);
        } else {
          histos.fill(HIST("AnalysisMCReco/hDeltaZeroInvMassRotMom"), pairPt, pairMass, weight);
          histos.fill(HIST("THnSparseMCReco/hDeltaZeroRotMom"), pairMass, pairPt, centrality, rapidity, weight);
        }
      } else {
        if (pionSign < 0) {
          histos.fill(HIST("AnalysisMCReco/hAntiDeltaPlusPlusInvMassRotMom"), pairPt, pairMass, weight);
          histos.fill(HIST("THnSparseMCReco/hAntiDeltaPlusPlusRotMom"), pairMass, pairPt, centrality, rapidity, weight);
        } else {
          histos.fill(HIST("AnalysisMCReco/hAntiDeltaZeroInvMassRotMom"), pairPt, pairMass, weight);
          histos.fill(HIST("THnSparseMCReco/hAntiDeltaZeroRotMom"), pairMass, pairPt, centrality, rapidity, weight);
        }
      }
    } else {
      if (protonSign > 0) {
        if (pionSign > 0) {
          histos.fill(HIST("Analysis/hDeltaPlusPlusInvMassRotMom"), pairPt, pairMass, weight);
          histos.fill(HIST("THnSparse/hDeltaPlusPlusRotMom"), pairMass, pairPt, centrality, rapidity, weight);
        } else {
          histos.fill(HIST("Analysis/hDeltaZeroInvMassRotMom"), pairPt, pairMass, weight);
          histos.fill(HIST("THnSparse/hDeltaZeroRotMom"), pairMass, pairPt, centrality, rapidity, weight);
        }
      } else {
        if (pionSign < 0) {
          histos.fill(HIST("Analysis/hAntiDeltaPlusPlusInvMassRotMom"), pairPt, pairMass, weight);
          histos.fill(HIST("THnSparse/hAntiDeltaPlusPlusRotMom"), pairMass, pairPt, centrality, rapidity, weight);
        } else {
          histos.fill(HIST("Analysis/hAntiDeltaZeroInvMassRotMom"), pairPt, pairMass, weight);
          histos.fill(HIST("THnSparse/hAntiDeltaZeroRotMom"), pairMass, pairPt, centrality, rapidity, weight);
        }
      }
    }
  }

  template <bool isMCReco>
  void fillMomentumRotatedPair(int protonSign, int pionSign,
                               std::array<float, 3> const& pProton, float magProton,
                               std::array<float, 3> const& pPion, float magPion,
                               float centrality, float weight)
  {
    if (pairCuts.applyDeepAngleCut &&
        openingAngle(pProton, magProton, pPion, magPion) < static_cast<float>(pairCuts.deepAngleCutValue)) {
      return;
    }

    const std::array<std::array<float, 3>, 2> momenta = {pProton, pPion};
    const float pairMass = RecoDecay::m(momenta, kProtonPionMasses);
    const float pairPt = RecoDecay::pt(std::array{pProton[0] + pPion[0], pProton[1] + pPion[1]});
    const float pairY = RecoDecay::y(std::array{pProton[0] + pPion[0], pProton[1] + pPion[1], pProton[2] + pPion[2]}, pairMass);
    if (pairY < trackCuts.cfgMinY || pairY > trackCuts.cfgMaxY) {
      return;
    }

    fillDeltaHistogramMomRot<isMCReco>(protonSign, pionSign, pairPt, pairMass, centrality, pairY, weight);
  }

  template <bool isMCReco>
  void fillMomentumAxisRotation(TrackCandidate const& proton, TrackCandidate const& pion,
                                std::vector<TrackCandidate> const& protonPool,
                                std::vector<TrackCandidate> const& pionPool,
                                float centrality)
  {
    const std::array<float, 3> pairMomentum{proton.px + pion.px, proton.py + pion.py, proton.pz + pion.pz};
    const float pairMag = std::sqrt(pairMomentum[0] * pairMomentum[0] + pairMomentum[1] * pairMomentum[1] + pairMomentum[2] * pairMomentum[2]);
    if (pairMag < MinPairMomentum) {
      return;
    }
    const std::array<float, 3> axis{pairMomentum[0] / pairMag, pairMomentum[1] / pairMag, pairMomentum[2] / pairMag};

    const std::array<float, 3> protonRot = rotateAboutAxis90({proton.px, proton.py, proton.pz}, axis);
    const std::array<float, 3> pionRot = rotateAboutAxis90({pion.px, pion.py, pion.pz}, axis);

    // A valid third track: different physical track than both real daughters, same charge as the
    // daughter it replaces.
    auto isValidThird = [&](TrackCandidate const& third, int replacedSign) {
      return third.globalIndex != proton.globalIndex && third.globalIndex != pion.globalIndex && third.sign == replacedSign;
    };

    float weight = 1.f;
    if (rotBkg.applyMomentumRotationWeight) {
      int nThird = 0;
      for (auto const& third : pionPool) {
        if (isValidThird(third, pion.sign)) {
          ++nThird;
        }
      }
      for (auto const& third : protonPool) {
        if (isValidThird(third, proton.sign)) {
          ++nThird;
        }
      }
      if (nThird == 0) {
        return;
      }
      weight = 1.f / static_cast<float>(nThird);
    }

    // (a) rotated proton + third pion
    for (auto const& third : pionPool) {
      if (!isValidThird(third, pion.sign)) {
        continue;
      }
      fillMomentumRotatedPair<isMCReco>(proton.sign, third.sign,
                                        protonRot, proton.mom,
                                        {third.px, third.py, third.pz}, third.mom,
                                        centrality, weight);
    }

    // (b) third proton + rotated pion
    for (auto const& third : protonPool) {
      if (!isValidThird(third, proton.sign)) {
        continue;
      }
      fillMomentumRotatedPair<isMCReco>(third.sign, pion.sign,
                                        {third.px, third.py, third.pz}, third.mom,
                                        pionRot, pion.mom,
                                        centrality, weight);
    }
  }

  template <bool isMixed>
  void fillInvariantMassHistogramsFromPools(
    std::vector<TrackCandidate> const& protonPool,
    std::vector<TrackCandidate> const& pionPool,
    float centrality,
    bool fillPairQA = false)
  {
    for (auto const& protonCand : protonPool) {
      for (auto const& pionCand : pionPool) {

        if constexpr (!isMixed) {
          if (protonCand.globalIndex == pionCand.globalIndex) {
            continue;
          }
        }

        const float pxPr = protonCand.px, pyPr = protonCand.py, pzPr = protonCand.pz;
        const float pxPi = pionCand.px, pyPi = pionCand.py, pzPi = pionCand.pz;

        if constexpr (!isMixed) {
          if (fillPairQA) {
            fillPairQABefore(pxPr, pyPr, pzPr, pxPi, pyPi, pzPi, protonCand.mom, pionCand.mom);
          }
        }

        if (pairCuts.applyDeepAngleCut) {
          const float cosAngle = std::clamp(
            (pxPr * pxPi + pyPr * pyPi + pzPr * pzPi) / (protonCand.mom * pionCand.mom), -1.f, 1.f);
          if (std::acos(cosAngle) < static_cast<float>(pairCuts.deepAngleCutValue)) {
            continue;
          }
        }

        const std::array<std::array<float, 3>, 2> bothMomenta = {
          std::array<float, 3>{pxPr, pyPr, pzPr},
          std::array<float, 3>{pxPi, pyPi, pzPi}};
        const float pairMass = RecoDecay::m(bothMomenta, kProtonPionMasses);
        const float pairPt = RecoDecay::pt(std::array{pxPr + pxPi, pyPr + pyPi});
        const float pairY = RecoDecay::y(std::array{pxPr + pxPi, pyPr + pyPi, pzPr + pzPi}, pairMass);

        if (pairY < trackCuts.cfgMinY || pairY > trackCuts.cfgMaxY) {
          continue;
        }

        if constexpr (!isMixed) {
          if (fillPairQA) {
            fillPairQAAfter(pxPr, pyPr, pzPr, pxPi, pyPi, pzPi, protonCand.mom, pionCand.mom);
          }
        }

        if constexpr (isMixed) {
          fillDeltaHistogramMixedEvent(protonCand.sign, pionCand.sign, pairPt, pairMass, centrality, pairY);
        } else {
          fillDeltaHistogramSameEvent(protonCand.sign, pionCand.sign, pairPt, pairMass, centrality, pairY);
          if (rotBkg.enableRotationalBackground) {
            fillRotationalBackground(protonCand.sign, pionCand.sign,
                                     pxPr, pyPr, pzPr, pionCand.phi, pionCand.pt, pzPi, centrality);
          }
          // Momentum-axis rotational background: the real pair has passed the opening-angle and rapidity
          // cuts above; the third tracks come from the same-event proton / pion pools.
          if (rotBkg.enableMomentumAxisRotation) {
            fillMomentumAxisRotation<false>(protonCand, pionCand, protonPool, pionPool, centrality);
          }
        }
      }
    }
  }

  // MCReco EVENT-MIXING pool-pairing.
  void fillInvariantMassHistogramsMCMixedFromPools(
    std::vector<TrackCandidate> const& protonPool,
    std::vector<TrackCandidate> const& pionPool,
    float centrality)
  {
    for (auto const& protonCand : protonPool) {
      for (auto const& pionCand : pionPool) {
        const float pxPr = protonCand.px, pyPr = protonCand.py, pzPr = protonCand.pz;
        const float pxPi = pionCand.px, pyPi = pionCand.py, pzPi = pionCand.pz;

        if (pairCuts.applyDeepAngleCut) {
          const float cosAngle = std::clamp(
            (pxPr * pxPi + pyPr * pyPi + pzPr * pzPi) / (protonCand.mom * pionCand.mom), -1.f, 1.f);
          if (std::acos(cosAngle) < static_cast<float>(pairCuts.deepAngleCutValue)) {
            continue;
          }
        }

        const std::array<std::array<float, 3>, 2> bothMomenta = {
          std::array<float, 3>{pxPr, pyPr, pzPr},
          std::array<float, 3>{pxPi, pyPi, pzPi}};
        const float pairMass = RecoDecay::m(bothMomenta, kProtonPionMasses);
        const float pairPt = RecoDecay::pt(std::array{pxPr + pxPi, pyPr + pyPi});
        const float pairY = RecoDecay::y(std::array{pxPr + pxPi, pyPr + pyPi, pzPr + pzPi}, pairMass);

        if (pairY < trackCuts.cfgMinY || pairY > trackCuts.cfgMaxY) {
          continue;
        }

        // NOTE: intentionally no truth-matching call here - see function docstring above.
        fillDeltaHistogramMCRecoMixedEvent(protonCand.sign, pionCand.sign, pairPt, pairMass, centrality, pairY);
      }
    }
  }

  Filter collisionFilter = nabs(aod::collision::posZ) < evSel.cfgCutVertex;
  Filter acceptanceFilter = (nabs(aod::track::eta) < trackCuts.cfgCutEta && nabs(aod::track::pt) > trackCuts.cfgCutPt);

  using EventCandidates = soa::Filtered<soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Ms, aod::CentFT0As, aod::CentFT0Cs, aod::CentFV0As, aod::CentNTPVs, aod::PVMults>>;
  using TrackCandidates = soa::Filtered<soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection, aod::pidTPCFullPi, aod::pidTOFFullPi, aod::pidTPCFullKa, aod::pidTPCFullPr, aod::pidTOFFullPr>>;
  using TrackCandidatesMC = soa::Filtered<soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection, aod::pidTPCFullPi, aod::pidTOFFullPi, aod::pidTPCFullKa, aod::pidTPCFullPr, aod::pidTOFFullPr, aod::McTrackLabels>>;
  using EventCandidatesMC = soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Ms, aod::CentFT0As, aod::CentFT0Cs, aod::CentFV0As, aod::CentNTPVs, aod::PVMults, aod::McCollisionLabels>;
  using McCollisionsCent = soa::Join<aod::McCollisions, aod::McCentFT0Ms>;

  Preslice<TrackCandidates> perCol = aod::track::collisionId;
  Preslice<TrackCandidatesMC> perColMC = aod::track::collisionId;
  Preslice<aod::McParticles> perMcCollisionDelta = aod::mcparticle::mcCollisionId;

  // ── Event-mixing binning policies (one per centrality estimator) ────────────
  using BinningTypeFT0M = ColumnBinningPolicy<aod::collision::PosZ, aod::cent::CentFT0M>;
  using BinningTypeFT0A = ColumnBinningPolicy<aod::collision::PosZ, aod::cent::CentFT0A>;
  using BinningTypeFT0C = ColumnBinningPolicy<aod::collision::PosZ, aod::cent::CentFT0C>;
  using BinningTypeFV0A = ColumnBinningPolicy<aod::collision::PosZ, aod::cent::CentFV0A>;
  using BinningTypeNTPV = ColumnBinningPolicy<aod::collision::PosZ, aod::cent::CentNTPV>;

  std::vector<TrackCandidate> mProtonPool;
  std::vector<TrackCandidate> mPionPool;
  // Same-event pools used as third tracks by the MC-reco momentum-axis rotation (processMC).
  std::vector<TrackCandidate> mMcProtonPool;
  std::vector<TrackCandidate> mMcPionPool;

  void processSameEvent(EventCandidates const& collisions,
                        TrackCandidates const& tracks,
                        aod::BCs const&)
  {
    for (auto const& collision : collisions) {
      if (!passesEventSelectionImpl<DataCutFlowTag>(collision)) {
        continue;
      }
      const float centrality = getCentrality(collision);
      const int occupancy = collision.trackOccupancyInTimeRange();

      histos.fill(HIST("OccupancyQA/hOccupancyVsCentralityBefore"), centrality, occupancy);
      histos.fill(HIST("OccupancyQA/hOccupancyVsVtxZBefore"), collision.posZ(), occupancy);
      histos.fill(HIST("Event/hNcontributor"), collision.numContrib());
      histos.fill(HIST("Event/hVtxZ"), collision.posZ());
      histos.fill(HIST("Event/hCentrality"), centrality);
      histos.fill(HIST("Event/hOccupancy"), occupancy);
      histos.fill(HIST("Event/centralitydistribution"), collision.centFT0M());
      histos.fill(HIST("CentQA/hCentralityVsVtxZ"), collision.posZ(), centrality);
      histos.fill(HIST("CentQA/hCentralityVsOccupancy"), occupancy, centrality);
      histos.fill(HIST("CentQA/hEventCountVsCentrality"), centrality);
      histos.fill(HIST("OccupancyQA/hOccupancyVsCentralityAfter"), centrality, occupancy);
      histos.fill(HIST("OccupancyQA/hOccupancyVsVtxZAfter"), collision.posZ(), occupancy);

      const uint64_t collIdx = collision.globalIndex();
      auto perColTracks = tracks.sliceBy(perCol, collIdx);
      perColTracks.bindExternalIndices(&tracks);

      for (auto const& track : perColTracks) {
        const float mom = RecoDecay::p(track.px(), track.py(), track.pz());
        histos.fill(HIST("QAbefore/Proton/tpcNSigmaVsMomentum"), mom, track.tpcNSigmaPr());
        if (track.hasTOF()) {
          histos.fill(HIST("QAbefore/Proton/tofNSigmaVsMomentum"), mom, track.tofNSigmaPr());
          histos.fill(HIST("QAbefore/Proton/tofNSigmaVsTPCNSigma"), track.tpcNSigmaPr(), track.tofNSigmaPr());
        }
        histos.fill(HIST("QAbefore/Pion/tpcNSigmaVsMomentum"), mom, track.tpcNSigmaPi());
        if (track.hasTOF()) {
          histos.fill(HIST("QAbefore/Pion/tofNSigmaVsMomentum"), mom, track.tofNSigmaPi());
          histos.fill(HIST("QAbefore/Pion/tofNSigmaVsTPCNSigma"), track.tpcNSigmaPi(), track.tofNSigmaPi());
        }

        // ── Reconstructed-track kinematic QA (Data), filled for all reconstructed tracks
        // before any track-quality/PID/DCA selection is applied. ─────────────────────────
        histos.fill(HIST("QAbefore/hEta_rec"), track.eta());
        histos.fill(HIST("QAbefore/hPt_rec"), track.pt());
        histos.fill(HIST("QAbefore/hPhi_rec"), track.phi());
        histos.fill(HIST("QAbefore/hEtaPhi_rec"), track.eta(), track.phi());

        if (!passesBasicTrackSelection(track)) {
          continue;
        }
        if (passesProtonPID(track, mom) && passesProtonDCASelection(track)) {
          fillQAProton(track, mom, centrality);
        }
        if (passesPionPID(track, mom) && passesPionDCASelection(track)) {
          fillQAPion(track, mom, centrality);
        }
      }
      buildCandidatePools(perColTracks, mProtonPool, mPionPool);
      fillInvariantMassHistogramsFromPools<false>(mProtonPool, mPionPool, centrality, true);
    }
  }
  PROCESS_SWITCH(DeltaAnalysis, processSameEvent, "Process same event", true);

  template <typename PairType>
  void runMixedEvent(PairType& mixingPair)
  {
    for (auto const& [c1, tracks1, c2, tracks2] : mixingPair) {
      if (!passesEventSelection(c1) || !passesEventSelection(c2)) {
        continue;
      }
      const float centrality = getCentrality(c1);
      std::vector<TrackCandidate> protonPool1, pionPool1, protonPool2, pionPool2;
      buildCandidatePools(tracks1, protonPool1, pionPool1);
      buildCandidatePools(tracks2, protonPool2, pionPool2);
      fillInvariantMassHistogramsFromPools<true>(protonPool1, pionPool2, centrality);
      fillInvariantMassHistogramsFromPools<true>(protonPool2, pionPool1, centrality);
    }
  }

  // ── MC reconstructed event mixing ────────────────────────────────────────────────────────
  // Mirrors runMixedEvent()/processMixedEvent() above exactly (same event-selection call, same
  // "protons1+pions2" / "protons2+pions1" combinatorics, same centrality-estimator dispatch),
  // but:
  //   * fills the dedicated MCReco-EM histograms instead of the DATA EM histograms
  template <typename PairType>
  void runMixedEventMC(PairType& mixingPair)
  {
    for (auto const& [c1, tracks1, c2, tracks2] : mixingPair) {
      if (!passesEventSelection(c1) || !passesEventSelection(c2)) {
        continue;
      }
      const float centrality = getCentrality(c1);

      histos.fill(HIST("QAMC/EventMixing/hMixedEventPairs"), 1.f);
      histos.fill(HIST("QAMC/EventMixing/hMixedEventPairsByCentrality"), centrality);

      std::vector<TrackCandidate> protonPool1, pionPool1, protonPool2, pionPool2;
      buildCandidatePools(tracks1, protonPool1, pionPool1);
      buildCandidatePools(tracks2, protonPool2, pionPool2);
      fillInvariantMassHistogramsMCMixedFromPools(protonPool1, pionPool2, centrality);
      fillInvariantMassHistogramsMCMixedFromPools(protonPool2, pionPool1, centrality);
    }
  }

  template <typename BinningType>
  void runMixingWithBinning(EventCandidates const& collisions, TrackCandidates const& tracks, bool isMC)
  {
    BinningType binning{{axes.cfgVtxAxis, axes.cfgCentAxisMixing}, true};
    const int nMixedEvents = mixingCfg.cfgNoMixedEvents;
    auto tracksTuple = std::make_tuple(tracks);
    SameKindPair<EventCandidates, TrackCandidates, BinningType> mixingPair{binning, nMixedEvents, -1, collisions, tracksTuple, &cache};
    if (isMC) {
      runMixedEventMC(mixingPair);
    } else {
      runMixedEvent(mixingPair);
    }
  }

  void dispatchMixing(EventCandidates const& collisions, TrackCandidates const& tracks, bool isMC)
  {
    switch (evSel.cfgCentralityEstimator) {
      case delta_analysis::kFT0M:
        runMixingWithBinning<BinningTypeFT0M>(collisions, tracks, isMC);
        break;
      case delta_analysis::kFT0A:
        runMixingWithBinning<BinningTypeFT0A>(collisions, tracks, isMC);
        break;
      case delta_analysis::kFT0C:
        runMixingWithBinning<BinningTypeFT0C>(collisions, tracks, isMC);
        break;
      case delta_analysis::kFV0A:
        runMixingWithBinning<BinningTypeFV0A>(collisions, tracks, isMC);
        break;
      case delta_analysis::kNTPV:
        runMixingWithBinning<BinningTypeNTPV>(collisions, tracks, isMC);
        break;
      default:
        runMixingWithBinning<BinningTypeFT0M>(collisions, tracks, isMC);
        break;
    }
  }

  void processMixedEvent(EventCandidates const& collisions, TrackCandidates const& tracks)
  {
    dispatchMixing(collisions, tracks, false);
  }
  PROCESS_SWITCH(DeltaAnalysis, processMixedEvent, "Process mixed event", true);

  void processMCEventMixing(EventCandidates const& collisions, TrackCandidates const& tracks)
  {
    if (!mixingCfg.enableMCEventMixing) {
      return;
    }
    dispatchMixing(collisions, tracks, true);
  }
  PROCESS_SWITCH(DeltaAnalysis, processMCEventMixing, "Process MC reconstructed event mixing (reuses DATA mixing pairs; no truth matching)", false);

  // =====================================================================================
  // processMC(): RECONSTRUCTED-ONLY. Reconstructs Delta candidates, performs truth matching,
  // fills reconstructed QA, fills reconstructed Delta histograms (RecoDelta - the A x eps numerator).
  // =====================================================================================
  void processMC(EventCandidatesMC const& collisions, aod::BCs const&, TrackCandidatesMC const& tracks, aod::McParticles const& mcParticles)
  {
    for (auto const& collision : collisions) {
      if (!passesEventSelectionImpl<McRecoCutFlowTag>(collision)) {
        continue;
      }

      const float centrality = getCentrality(collision);

      // Nrec - "the total number of selected reconstructed INEL>0 events".
      histos.fill(HIST("MCRecoEvent/hRecoEvents"), centrality);
      histos.fill(HIST("MCRecoEvent/centralitydistribution"), collision.centFT0M());

      histos.fill(HIST("Event/hNcontributor"), collision.numContrib());
      histos.fill(HIST("Event/hVtxZ"), collision.posZ());

      const uint64_t collIdx = collision.globalIndex();
      auto perColTracks = tracks.sliceBy(perColMC, collIdx);
      perColTracks.bindExternalIndices(&tracks);
      perColTracks.bindExternalIndices(&mcParticles);

      if (collision.has_mcCollision()) {
        auto qaGenDeltas = mcParticles.sliceBy(perMcCollisionDelta, collision.mcCollisionId());
        for (auto const& qaGenDelta : qaGenDeltas) {
          if (!qaGenDelta.producedByGenerator()) {
            continue;
          }
          const int qaGenPdg = qaGenDelta.pdgCode();
          if (std::abs(qaGenPdg) != delta_analysis::PdgDeltaPlusPlus &&
              std::abs(qaGenPdg) != delta_analysis::PdgDeltaZero) {
            continue;
          }

          const auto qaDaughters = qaGenDelta.daughters_as<aod::McParticles>();
          bool qaHasPr = false, qaHasPi = false;
          auto qaMcProton = qaGenDelta; // placeholder, overwritten below when qaHasPr is true
          auto qaMcPion = qaGenDelta;   // placeholder, overwritten below when qaHasPi is true
          for (const auto& d : qaDaughters) {
            if (std::abs(d.pdgCode()) == delta_analysis::PdgProton) {
              qaHasPr = true;
              qaMcProton = d;
            } else if (std::abs(d.pdgCode()) == delta_analysis::PdgPion) {
              qaHasPi = true;
              qaMcPion = d;
            }
          }
          if (!qaHasPr || !qaHasPi) {
            continue;
          }

          if (qaGenDelta.y() < trackCuts.cfgMinY || qaGenDelta.y() > trackCuts.cfgMaxY) {
            continue;
          }

          const bool qaProtonAcc = std::abs(qaMcProton.eta()) < trackCuts.cfgCutEta && qaMcProton.pt() > trackCuts.cfgCutPt;
          const bool qaPionAcc = std::abs(qaMcPion.eta()) < trackCuts.cfgCutEta && qaMcPion.pt() > trackCuts.cfgCutPt;
          if (qaProtonAcc) {
            histos.fill(HIST("EfficiencyQA/hDeltaRecoCutFlow"), 3.f); // Proton acceptance
          }
          if (qaPionAcc) {
            histos.fill(HIST("EfficiencyQA/hDeltaRecoCutFlow"), 4.f); // Pion acceptance
          }
          if (!qaProtonAcc || !qaPionAcc) {
            continue;
          }
          histos.fill(HIST("EfficiencyQA/hDeltaRecoCutFlow"), 5.f); // Both daughters acceptance

          const auto qaProtonMatch = matchDaughterForEfficiencyQA(perColTracks, qaMcProton, true);
          const auto qaPionMatch = matchDaughterForEfficiencyQA(perColTracks, qaMcPion, false);
          if (qaProtonMatch.found) {
            histos.fill(HIST("EfficiencyQA/hDeltaRecoCutFlow"), 6.f); // Proton reconstructed
          }
          if (qaPionMatch.found) {
            histos.fill(HIST("EfficiencyQA/hDeltaRecoCutFlow"), 7.f); // Pion reconstructed
          }
          if (!qaProtonMatch.found || !qaPionMatch.found) {
            continue;
          }
          histos.fill(HIST("EfficiencyQA/hDeltaRecoCutFlow"), 8.f); // Both daughters reconstructed

          if (qaProtonMatch.trackQuality) {
            histos.fill(HIST("EfficiencyQA/hDeltaRecoCutFlow"), 9.f); // Proton track quality
          }
          if (qaPionMatch.trackQuality) {
            histos.fill(HIST("EfficiencyQA/hDeltaRecoCutFlow"), 10.f); // Pion track quality
          }
          if (!qaProtonMatch.trackQuality || !qaPionMatch.trackQuality) {
            continue;
          }
          histos.fill(HIST("EfficiencyQA/hDeltaRecoCutFlow"), 11.f); // Both track quality

          if (qaProtonMatch.pid) {
            histos.fill(HIST("EfficiencyQA/hDeltaRecoCutFlow"), 12.f); // Proton PID
          }
          if (qaPionMatch.pid) {
            histos.fill(HIST("EfficiencyQA/hDeltaRecoCutFlow"), 13.f); // Pion PID
          }
          if (!qaProtonMatch.pid || !qaPionMatch.pid) {
            continue;
          }
          histos.fill(HIST("EfficiencyQA/hDeltaRecoCutFlow"), 14.f); // Both PID

          if (qaProtonMatch.dca) {
            histos.fill(HIST("EfficiencyQA/hDeltaRecoCutFlow"), 15.f); // Proton DCA
          }
          if (qaPionMatch.dca) {
            histos.fill(HIST("EfficiencyQA/hDeltaRecoCutFlow"), 16.f); // Pion DCA
          }
          if (!qaProtonMatch.dca || !qaPionMatch.dca) {
            continue;
          }
          histos.fill(HIST("EfficiencyQA/hDeltaRecoCutFlow"), 17.f); // Both DCA

          const auto [qaAnyCommonMother, qaMotherIsDelta] = checkCommonMotherForEfficiencyQA(qaMcProton, qaMcPion);
          if (qaAnyCommonMother) {
            histos.fill(HIST("EfficiencyQA/hDeltaRecoCutFlow"), 18.f); // Common MC mother
          }
          if (qaMotherIsDelta) {
            histos.fill(HIST("EfficiencyQA/hDeltaRecoCutFlow"), 19.f); // Common Delta mother
            histos.fill(HIST("EfficiencyQA/hDeltaRecoCutFlow"), 20.f); // Final reconstructed Delta
          }
        }
      }

      for (auto const& t0 : perColTracks) {
        if (!passesBasicTrackSelection(t0) || !t0.has_mcParticle()) {
          continue;
        }
        const auto mcTrack = t0.mcParticle();
        const float mom = RecoDecay::p(t0.px(), t0.py(), t0.pz());
        if (std::abs(mcTrack.pdgCode()) == delta_analysis::PdgProton && passesProtonPID(t0, mom)) {
          for (const auto& mother : mcTrack.mothers_as<aod::McParticles>()) {
            if (std::abs(mother.pdgCode()) == delta_analysis::PdgDeltaPlusPlus) {
              if (t0.sign() < 0) {
                histos.fill(HIST("QAChecks/hRecProtonAntiDeltaPlusPlus"), t0.pt());
              } else {
                histos.fill(HIST("QAChecks/hRecProtonDeltaPlusPlus"), t0.pt());
              }
            } else if (std::abs(mother.pdgCode()) == delta_analysis::PdgDeltaZero) {
              if (t0.sign() < 0) {
                histos.fill(HIST("QAChecks/hRecProtonAntiDeltaZero"), t0.pt());
              } else {
                histos.fill(HIST("QAChecks/hRecProtonDeltaZero"), t0.pt());
              }
            }
          }
        }
        if (std::abs(mcTrack.pdgCode()) == delta_analysis::PdgPion && passesPionPID(t0, mom)) {
          for (const auto& mother : mcTrack.mothers_as<aod::McParticles>()) {
            if (std::abs(mother.pdgCode()) == delta_analysis::PdgDeltaPlusPlus) {
              if (t0.sign() < 0) {
                histos.fill(HIST("QAChecks/hRecPionAntiDeltaPlusPlus"), t0.pt());
              } else {
                histos.fill(HIST("QAChecks/hRecPionDeltaPlusPlus"), t0.pt());
              }
            } else if (std::abs(mother.pdgCode()) == delta_analysis::PdgDeltaZero) {
              if (t0.sign() < 0) {
                histos.fill(HIST("QAChecks/hRecPionAntiDeltaZero"), t0.pt());
              } else {
                histos.fill(HIST("QAChecks/hRecPionDeltaZero"), t0.pt());
              }
            }
          }
        }
      }

      for (auto const& trackForQAMC : perColTracks) {
        const float momQAMC = RecoDecay::p(trackForQAMC.px(), trackForQAMC.py(), trackForQAMC.pz());

        // ── Reconstructed-track kinematic QA (MC reco), filled for all reconstructed tracks
        // before any track-quality/PID/DCA selection is applied. ─────────────────────────
        histos.fill(HIST("QAMC/hEta_rec"), trackForQAMC.eta());
        histos.fill(HIST("QAMC/hPt_rec"), trackForQAMC.pt());
        histos.fill(HIST("QAMC/hPhi_rec"), trackForQAMC.phi());
        histos.fill(HIST("QAMC/hEtaPhi_rec"), trackForQAMC.eta(), trackForQAMC.phi());

        if (!passesBasicTrackSelection(trackForQAMC)) {
          continue;
        }
        if (passesProtonPID(trackForQAMC, momQAMC) && passesProtonDCASelection(trackForQAMC)) {
          fillQAMCProton(trackForQAMC, momQAMC, centrality);
        }
        if (passesPionPID(trackForQAMC, momQAMC) && passesPionDCASelection(trackForQAMC)) {
          fillQAMCPion(trackForQAMC, momQAMC, centrality);
        }
      }

      // Same-event proton / pion pools = third tracks for the momentum-axis rotation. Built with the same
      // helpers (isProtonCandidate / isPionCandidate) as the real pairs below and as in DATA.
      if (rotBkg.enableMomentumAxisRotation) {
        buildCandidatePools(perColTracks, mMcProtonPool, mMcPionPool);
      }

      for (auto const& [t0, t1] : o2::soa::combinations(o2::soa::CombinationsFullIndexPolicy(perColTracks, perColTracks))) {
        if (t0.globalIndex() == t1.globalIndex()) {
          continue;
        }
        if (!passesBasicTrackSelection(t0) || !passesBasicTrackSelection(t1)) {
          continue;
        }
        const float momT0 = RecoDecay::p(t0.px(), t0.py(), t0.pz());
        const float momT1 = RecoDecay::p(t1.px(), t1.py(), t1.pz());
        // Same single-track candidate selection as in DATA (PID + DCA + optional TOF requirement).
        if (!isProtonCandidate(t0, momT0) || !isPionCandidate(t1, momT1)) {
          continue;
        }
        // Same pair-level opening-angle cut as in DATA (fillInvariantMassHistogramsFromPools). No effect
        // unless applyDeepAngleCut is enabled.
        if (pairCuts.applyDeepAngleCut &&
            openingAngle({t0.px(), t0.py(), t0.pz()}, momT0, {t1.px(), t1.py(), t1.pz()}, momT1) < static_cast<float>(pairCuts.deepAngleCutValue)) {
          continue;
        }

        {
          const std::array<std::array<float, 3>, 2> momentaReco = {
            std::array<float, 3>{t0.px(), t0.py(), t0.pz()},
            std::array<float, 3>{t1.px(), t1.py(), t1.pz()}};
          const float pairMassReco = RecoDecay::m(momentaReco, kProtonPionMasses);
          const float pairPtReco = RecoDecay::pt(std::array{t0.px() + t1.px(), t0.py() + t1.py()});
          const float pairYReco = RecoDecay::y(std::array{t0.px() + t1.px(), t0.py() + t1.py(), t0.pz() + t1.pz()}, pairMassReco);
          if (pairYReco >= trackCuts.cfgMinY && pairYReco <= trackCuts.cfgMaxY) {
            fillDeltaHistogramMCReco(t0.sign(), t1.sign(), pairPtReco, pairMassReco, centrality, pairYReco);
            // Rotational background built from the SAME pre-truth-matching pair (t0 = proton, t1 = pion),
            // exactly as in DATA. Deliberately placed BEFORE truth matching: the background must be made
            // from all pairs, not only true Delta daughters.
            if (rotBkg.enableRotationalBackground) {
              fillRotationalBackground<true>(t0.sign(), t1.sign(),
                                             t0.px(), t0.py(), t0.pz(),
                                             t1.phi(), t1.pt(), t1.pz(), centrality);
            }
            // Momentum-axis rotational background from the same pre-truth-matching pair, same recipe as
            // DATA, again BEFORE truth matching so that it is built from all pairs.
            if (rotBkg.enableMomentumAxisRotation) {
              fillMomentumAxisRotation<true>(makeTrackCandidate(t0, momT0), makeTrackCandidate(t1, momT1),
                                             mMcProtonPool, mMcPionPool, centrality);
            }
          }
        }

        histos.fill(HIST("EfficiencyQA/hTruthMatchCutFlow"), 0.f); // Reco pair
        const bool qaProtonHasLabel = t0.has_mcParticle();
        if (qaProtonHasLabel) {
          histos.fill(HIST("EfficiencyQA/hTruthMatchCutFlow"), 1.f); // Proton has MC label
        }
        const bool qaPionHasLabel = t1.has_mcParticle();
        if (qaProtonHasLabel && qaPionHasLabel) {
          histos.fill(HIST("EfficiencyQA/hTruthMatchCutFlow"), 2.f); // Pion has MC label
        }
        if (!qaProtonHasLabel || !qaPionHasLabel) {
          continue;
        }
        const auto mcProton = t0.mcParticle();
        const auto mcPion = t1.mcParticle();
        const bool qaProtonIsProton = std::abs(mcProton.pdgCode()) == delta_analysis::PdgProton;
        if (qaProtonIsProton) {
          histos.fill(HIST("EfficiencyQA/hTruthMatchCutFlow"), 3.f); // Proton is proton
        }
        if (!qaProtonIsProton) {
          continue;
        }
        const bool qaPionIsPion = std::abs(mcPion.pdgCode()) == delta_analysis::PdgPion;
        if (qaPionIsPion) {
          histos.fill(HIST("EfficiencyQA/hTruthMatchCutFlow"), 4.f); // Pion is pion
        }
        if (!qaPionIsPion) {
          continue;
        }
        bool foundMother = false;
        bool qaAnyCommonMother = false; // EfficiencyQA-only: any shared mother, regardless of PDG
        for (const auto& motherPr : mcProton.mothers_as<aod::McParticles>()) {
          for (const auto& motherPi : mcPion.mothers_as<aod::McParticles>()) {
            if (motherPr != motherPi) {
              continue;
            }
            qaAnyCommonMother = true;
            if (std::abs(motherPr.pdgCode()) != delta_analysis::PdgDeltaPlusPlus &&
                std::abs(motherPr.pdgCode()) != delta_analysis::PdgDeltaZero) {
              continue;
            }
            foundMother = true;
            break;
          }
          if (foundMother) {
            break;
          }
        }
        if (qaAnyCommonMother) {
          histos.fill(HIST("EfficiencyQA/hTruthMatchCutFlow"), 5.f); // Common MC mother
        }
        if (foundMother) {
          histos.fill(HIST("EfficiencyQA/hTruthMatchCutFlow"), 6.f); // Mother is Delta
        }
        if (!foundMother) {
          continue;
        }
        const std::array<std::array<float, 3>, 2> momenta = {
          std::array<float, 3>{t0.px(), t0.py(), t0.pz()},
          std::array<float, 3>{t1.px(), t1.py(), t1.pz()}};
        const float pairMass = RecoDecay::m(momenta, kProtonPionMasses);
        const float pairPt = RecoDecay::pt(std::array{t0.px() + t1.px(), t0.py() + t1.py()});
        const float pairY = RecoDecay::y(std::array{t0.px() + t1.px(), t0.py() + t1.py(), t0.pz() + t1.pz()}, pairMass);
        if (pairY < trackCuts.cfgMinY || pairY > trackCuts.cfgMaxY) {
          continue;
        }
        fillDeltaHistogramMC(t0.sign(), t1.sign(), pairPt, pairMass, centrality, pairY);
      }
    }
  }
  PROCESS_SWITCH(DeltaAnalysis, processMC, "Process MC", false);

  void processMCGen(McCollisionsCent::iterator const& mcCollision,
                    aod::McParticles const& mcParticles,
                    soa::SmallGroups<EventCandidatesMC> const& collisions)
  {
    histos.fill(HIST("CutFlow/MCGen/hEventCutFlow"), 0.f);         // All MC collisions
    histos.fill(HIST("EfficiencyQA/hGeneratedEventCutFlow"), 0.f); // All generated events

    if (std::abs(mcCollision.posZ()) > evSel.cfgCutVertex) {
      return;
    }
    histos.fill(HIST("CutFlow/MCGen/hEventCutFlow"), 1.f);         // |Vz| < cfgCutVertex
    histos.fill(HIST("EfficiencyQA/hGeneratedEventCutFlow"), 1.f); // |Vz| accepted

    const bool truthInelGt0 = isTruthInelGt0(mcParticles);
    if (evSel.cfgApplyMCTruthINELgt0 && !truthInelGt0) {
      return;
    }
    histos.fill(HIST("CutFlow/MCGen/hEventCutFlow"), 2.f);         // Truth INEL>0
    histos.fill(HIST("EfficiencyQA/hGeneratedEventCutFlow"), 2.f); // Truth INEL>0
    histos.fill(HIST("CutFlow/MCGen/hEventCutFlow"), 3.f);         // Centrality (no cut currently applied)
    histos.fill(HIST("CutFlow/MCGen/hEventCutFlow"), 4.f);         // Final generated event
    histos.fill(HIST("EfficiencyQA/hGeneratedEventCutFlow"), 3.f); // Final generated event

    bool hasAcceptedReco = false;
    float genCentrality = mcCollision.centFT0M();

    for (auto const& collision : collisions) {
      if (passesEventSelection(collision)) {
        hasAcceptedReco = true;

        if (!evSel.cfgUseMCTruthCentrality) {
          genCentrality = getCentrality(collision);
        }

        break;
      }
    }

    if (hasAcceptedReco) {
      histos.fill(HIST("EfficiencyQA/hGeneratedEventCutFlow"), 4.f); // Associated reconstructed event accepted
    }

    for (auto const& mcParticle : mcParticles) {
      histos.fill(HIST("MCGenQA/hGenDeltaCutFlow"), 0.f); // bin0: all generated particles

      if (!mcParticle.producedByGenerator()) {
        continue;
      }
      histos.fill(HIST("MCGenQA/hGenDeltaCutFlow"), 1.f); // bin1: producedByGenerator
      histos.fill(HIST("MCGenQA/hGenDeltaCutFlow"), 2.f); // bin2: truth vertex-z (event-level, already enforced above)
      histos.fill(HIST("MCGenQA/hGenDeltaCutFlow"), 3.f); // bin3: truth INEL>0 (event-level, already enforced above)

      const int pdg = mcParticle.pdgCode();
      if (std::abs(pdg) != delta_analysis::PdgDeltaPlusPlus &&
          std::abs(pdg) != delta_analysis::PdgDeltaZero) {
        continue;
      }
      histos.fill(HIST("MCGenQA/hGenDeltaCutFlow"), 4.f); // bin4: PDG

      if (hasAcceptedReco) {
        histos.fill(HIST("EfficiencyQA/hDeltaRecoCutFlow"), 0.f); // Generated Delta (event accepted)

        const auto qaDaughtersGD = mcParticle.daughters_as<aod::McParticles>();
        bool qaHasPrGD = false, qaHasPiGD = false;
        for (const auto& d : qaDaughtersGD) {
          if (std::abs(d.pdgCode()) == delta_analysis::PdgProton) {
            qaHasPrGD = true;
          } else if (std::abs(d.pdgCode()) == delta_analysis::PdgPion) {
            qaHasPiGD = true;
          }
        }
        if (qaHasPrGD && qaHasPiGD) {
          histos.fill(HIST("EfficiencyQA/hDeltaRecoCutFlow"), 1.f); // Delta -> p + pi
          if (mcParticle.y() >= trackCuts.cfgMinY && mcParticle.y() <= trackCuts.cfgMaxY) {
            histos.fill(HIST("EfficiencyQA/hDeltaRecoCutFlow"), 2.f); // Delta rapidity accepted
          }
        }
      }

      if (mcParticle.y() < trackCuts.cfgMinY || mcParticle.y() > trackCuts.cfgMaxY) {
        continue;
      }
      histos.fill(HIST("MCGenQA/hGenDeltaCutFlow"), 5.f); // bin5: rapidity

      const auto daughters = mcParticle.daughters_as<aod::McParticles>();
      bool hasPr = false, hasPi = false;
      float ptPr = -999.f, ptPi = -999.f;
      for (const auto& d : daughters) {
        if (std::abs(d.pdgCode()) == delta_analysis::PdgProton) {
          hasPr = true;
          ptPr = d.pt();
        } else if (std::abs(d.pdgCode()) == delta_analysis::PdgPion) {
          hasPi = true;
          ptPi = d.pt();
        }
      }
      if (!hasPr || !hasPi) {
        continue;
      }
      histos.fill(HIST("MCGenQA/hGenDeltaCutFlow"), 6.f); // bin6: decay channel
      histos.fill(HIST("MCGenQA/hGenDeltaCutFlow"), 7.f); // bin7: final generated histogram

      const float eMother = mcParticle.e();
      const float pxMother = mcParticle.px();
      const float pyMother = mcParticle.py();
      const float pzMother = mcParticle.pz();
      const float mass2 = eMother * eMother - pxMother * pxMother - pyMother * pyMother - pzMother * pzMother;
      const float genMass = std::sqrt(std::max(0.f, mass2));
      const float genPt = mcParticle.pt();
      const float genY = mcParticle.y();

      // GeneratedDelta_All
      if (pdg == delta_analysis::PdgDeltaPlusPlus) {
        histos.fill(HIST("MCGen/hDeltaPlusPlusInvMassGen"), genPt, genMass);
        histos.fill(HIST("MCGen/hDeltaPlusPlusGenSparse"), genMass, genPt, genCentrality, genY);
        histos.fill(HIST("MCGenQA/hGenProtonDeltaPlusPlus"), ptPr);
        histos.fill(HIST("MCGenQA/hGenPionDeltaPlusPlus"), ptPi);
      } else if (pdg == -delta_analysis::PdgDeltaPlusPlus) {
        histos.fill(HIST("MCGen/hAntiDeltaPlusPlusInvMassGen"), genPt, genMass);
        histos.fill(HIST("MCGen/hAntiDeltaPlusPlusGenSparse"), genMass, genPt, genCentrality, genY);
        histos.fill(HIST("MCGenQA/hGenProtonAntiDeltaPlusPlus"), ptPr);
        histos.fill(HIST("MCGenQA/hGenPionAntiDeltaPlusPlus"), ptPi);
      } else if (pdg == delta_analysis::PdgDeltaZero) {
        histos.fill(HIST("MCGen/hDeltaZeroInvMassGen"), genPt, genMass);
        histos.fill(HIST("MCGen/hDeltaZeroGenSparse"), genMass, genPt, genCentrality, genY);
        histos.fill(HIST("MCGenQA/hGenProtonDeltaZero"), ptPr);
        histos.fill(HIST("MCGenQA/hGenPionDeltaZero"), ptPi);
      } else if (pdg == -delta_analysis::PdgDeltaZero) {
        histos.fill(HIST("MCGen/hAntiDeltaZeroInvMassGen"), genPt, genMass);
        histos.fill(HIST("MCGen/hAntiDeltaZeroGenSparse"), genMass, genPt, genCentrality, genY);
        histos.fill(HIST("MCGenQA/hGenProtonAntiDeltaZero"), ptPr);
        histos.fill(HIST("MCGenQA/hGenPionAntiDeltaZero"), ptPi);
      }

      // GeneratedDelta_EventAccepted (A x eps denominator)
      if (hasAcceptedReco) {
        if (pdg == delta_analysis::PdgDeltaPlusPlus) {
          histos.fill(HIST("MCGen/GeneratedDelta_EventAccepted/hDeltaPlusPlusInvMass"), genPt, genMass);
          histos.fill(HIST("MCGen/GeneratedDelta_EventAccepted/hDeltaPlusPlusSparse"), genMass, genPt, genCentrality, genY);
        } else if (pdg == -delta_analysis::PdgDeltaPlusPlus) {
          histos.fill(HIST("MCGen/GeneratedDelta_EventAccepted/hAntiDeltaPlusPlusInvMass"), genPt, genMass);
          histos.fill(HIST("MCGen/GeneratedDelta_EventAccepted/hAntiDeltaPlusPlusSparse"), genMass, genPt, genCentrality, genY);
        } else if (pdg == delta_analysis::PdgDeltaZero) {
          histos.fill(HIST("MCGen/GeneratedDelta_EventAccepted/hDeltaZeroInvMass"), genPt, genMass);
          histos.fill(HIST("MCGen/GeneratedDelta_EventAccepted/hDeltaZeroSparse"), genMass, genPt, genCentrality, genY);
        } else if (pdg == -delta_analysis::PdgDeltaZero) {
          histos.fill(HIST("MCGen/GeneratedDelta_EventAccepted/hAntiDeltaZeroInvMass"), genPt, genMass);
          histos.fill(HIST("MCGen/GeneratedDelta_EventAccepted/hAntiDeltaZeroSparse"), genMass, genPt, genCentrality, genY);
        }
      }
    }
  }
  PROCESS_SWITCH(DeltaAnalysis, processMCGen, "Process MC truth: generated-level Delta spectra and QA", false);

  void processEventFactor(EventCandidatesMC const& collisions,
                          McCollisionsCent const& mcCollisions,
                          aod::McParticles const& mcParticles)
  {
    // ── Loop A: reconstructed collisions ──────────────────────────────────────────────────
    std::unordered_map<int64_t, int> nRecoCollisionsPerMc;
    std::unordered_map<int64_t, float> acceptedMcCollisionRecoCent;
    for (auto const& collision : collisions) {
      if (collision.has_mcCollision()) {
        ++nRecoCollisionsPerMc[collision.mcCollisionId()];
      }
      if (!passesEventSelection(collision)) {
        continue;
      }
      const float centrality = getCentrality(collision);
      histos.fill(HIST("EventFactor/hRecoEvents"), centrality);
      if (collision.has_mcCollision()) {
        acceptedMcCollisionRecoCent.emplace(collision.mcCollisionId(), centrality);
      }
    }

    // ── Loop B: generated MC collisions ───────────────────────────────────────────────────
    for (auto const& mcCollision : mcCollisions) {
      histos.fill(HIST("CutFlow/EventFactor/hEventAcceptedCutFlow"), 0.f); // All generated MC collisions

      if (std::abs(mcCollision.posZ()) > evSel.cfgCutVertex) {
        continue;
      }
      histos.fill(HIST("CutFlow/EventFactor/hEventAcceptedCutFlow"), 1.f); // |Vz| < cfgCutVertex

      auto mcPartsThisColl = mcParticles.sliceBy(perMcCollisionDelta, mcCollision.globalIndex());
      if (evSel.cfgApplyMCTruthINELgt0 && !isTruthInelGt0(mcPartsThisColl)) {
        continue;
      }
      histos.fill(HIST("CutFlow/EventFactor/hEventAcceptedCutFlow"), 2.f); // Truth INEL>0

      const float truthCentrality = mcCollision.centFT0M(); // MC-truth centrality proxy (see note above)
      histos.fill(HIST("EventFactor/hEventsGenAll"), truthCentrality);

      const auto itCount = nRecoCollisionsPerMc.find(mcCollision.globalIndex());
      const int nRecoTotal = (itCount != nRecoCollisionsPerMc.end()) ? itCount->second : 0;
      histos.fill(HIST("EventFactor/hNRecoCollisionsPerMcCollision"), nRecoTotal);

      if (nRecoTotal > 0) {
        histos.fill(HIST("CutFlow/EventFactor/hEventAcceptedCutFlow"), 3.f); // Has associated reconstructed collision
      }

      const auto itCent = acceptedMcCollisionRecoCent.find(mcCollision.globalIndex());
      const bool hasAcceptedReco = (itCent != acceptedMcCollisionRecoCent.end());
      if (hasAcceptedReco) {
        histos.fill(HIST("CutFlow/EventFactor/hEventAcceptedCutFlow"), 4.f); // Associated reco collision passes event selection
        histos.fill(HIST("CutFlow/EventFactor/hEventAcceptedCutFlow"), 5.f); // Final EventAccepted
        histos.fill(HIST("EventFactor/hEventsGenAccepted"), truthCentrality);
        histos.fill(HIST("EventFactor/hEventsGenAcceptedReco"), itCent->second);
      }
    }
  }
  PROCESS_SWITCH(DeltaAnalysis, processEventFactor, "Process Event Loss / Event Splitting factors", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& context)
{
  return WorkflowSpec{adaptAnalysisTask<DeltaAnalysis>(context)};
}
