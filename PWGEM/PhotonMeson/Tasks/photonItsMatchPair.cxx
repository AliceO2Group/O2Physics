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

/// \file photonItsMatchPair.cxx
/// \brief This tasks checks firsts the ITS-TPC matching resolution and checks how often ITS-TPC matching goes wrong.
///  The background of unrelated pairs is taken from pairs with the negative leg rotated around the beam axis.
/// \author Stefanie Mrozinski, stefanie.mrozinski@cern.ch

#include "PWGEM/PhotonMeson/DataModel/EventTables.h"
#include "PWGEM/PhotonMeson/Utils/ItsMatchPairGeometry.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"

#include <CommonConstants/LHCConstants.h>
#include <CommonConstants/MathConstants.h>
#include <DataFormatsParameters/GRPMagField.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <TPDGCode.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <limits>
#include <map>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::pwgem::photonmeson;

using MyBCs = soa::Join<aod::BCsWithTimestamps, aod::PcmObjects>;
using MyCollisions = soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Cs>;
using MyCollisionsMC = soa::Join<MyCollisions, aod::McCollisionLabels>;
using MyTracks = soa::Join<aod::StoredTracksIU, aod::TracksExtra>;
using MyTracksMC = soa::Join<MyTracks, aod::McTrackLabels>;

struct PhotonItsMatchPair {
  static constexpr int NPinBins = 6;
  static constexpr std::array<float, NPinBins + 1> PinEdges = {0.2f, 0.3f, 0.45f, 0.7f, 1.0f, 1.5f, 100.f}; // TPC-only momentum bins of the electron band (GeV/c)
  static constexpr float DefaultBandMean = 80.f, DefaultBandWidth = 8.f;                                    // used until a bin has legs
  static constexpr int BandIterations = 8, BandMinLegs = 20;
  static constexpr float BandWindow = 2.5f, BandWidthCorr = 1.06f; // truncated width -> width
  static constexpr float CalibMaxTouch = 1.f, CalibMaxPointing = 0.03f, CalibMaxDTgl = 0.02f, CalibMinR = 42.f, CalibMaxR = 80.f;
  static constexpr float NoTime = -1.e30f;
  static constexpr float NsPerUs = 1000.f;
  static constexpr int NInnerBarrelBits = 0xFFF;          // cluster sizes of the three inner-barrel layers
  static constexpr int NQaParams = 5;                     // Y, Z, snp, tgl, q/pT
  static constexpr float QaUnit = 0.2f;                   // one stored step of the track QA differences, in expected widths
  static constexpr uint16_t MaskItsTpcMismatch = 1 << 13; // McTrackLabels::mcMask

  HistogramRegistry registry{"output", {}, OutputObjHandlingPolicy::AnalysisObject, false, false};

  struct : ConfigurableGroup {
    std::string prefix = "eventcut";
    Configurable<float> cfgZvtxMax{"cfgZvtxMax", 10.f, "max |z| of the collision (cm)"};
    Configurable<bool> cfgRequireSel8{"cfgRequireSel8", true, "require sel8"};
    Configurable<bool> cfgRequireNoSameBunchPileup{"cfgRequireNoSameBunchPileup", false, "require no same-bunch pileup"};
    Configurable<bool> cfgRequireGoodZvtxFT0vsPV{"cfgRequireGoodZvtxFT0vsPV", false, "require good z vertex FT0 vs PV"};
    Configurable<float> cfgFT0COccupancyMin{"cfgFT0COccupancyMin", -2.f, "min FT0C occupancy"};
    Configurable<float> cfgFT0COccupancyMax{"cfgFT0COccupancyMax", 12000.f, "max FT0C occupancy"};
  } eventcuts;

  struct : ConfigurableGroup {
    std::string prefix = "legcut";
    Configurable<int> cfgMinNClsTPC{"cfgMinNClsTPC", 70, "TPC clusters found above this"};
    Configurable<int> cfgMinNCrossedRows{"cfgMinNCrossedRows", 70, "TPC crossed rows above this"};
    Configurable<float> cfgMaxSharedFraction{"cfgMaxSharedFraction", 0.4f, "shared TPC clusters / found below this"};
    Configurable<float> cfgMaxTgl{"cfgMaxTgl", 0.95f, "max |tan(lambda)|"};
    Configurable<float> cfgMinP{"cfgMinP", 0.2f, "min TPC-only momentum tpcInnerParam (GeV/c)"};
    Configurable<float> cfgMinPt{"cfgMinPt", 0.2f, "min pT from the TPC-only momentum (GeV/c)"};
    Configurable<float> cfgRefRadius{"cfgRefRadius", 120.f, "radius at which position and direction of a leg are taken (cm)"};
    Configurable<float> cfgMinNSigmaEl{"cfgMinNSigmaEl", -2.5f, "lower edge of the electron band (widths of the calibrated band)"};
    Configurable<float> cfgMaxNSigmaEl{"cfgMaxNSigmaEl", 3.f, "upper edge of the electron band"};
    Configurable<int> cfgBandBufferSize{"cfgBandBufferSize", 5000, "legs of clean stored V0s kept per momentum bin for the electron band"};
  } legcuts;

  struct : ConfigurableGroup {
    std::string prefix = "paircut";
    Configurable<float> cfgMaxDt{"cfgMaxDt", 8000.f, "max |time difference| of the two legs (ns)"};
    Configurable<float> cfgMaxTouch{"cfgMaxTouch", 2.5f, "max |distance of the two circles| (cm)"};
    Configurable<float> cfgMaxPointing{"cfgMaxPointing", 0.06f, "max |angle between pair direction and position vector| (rad)"};
    Configurable<float> cfgMaxDTgl{"cfgMaxDTgl", 0.15f, "max |difference of tan(lambda)|"};
    Configurable<float> cfgMinR{"cfgMinR", 42.f, "min conversion radius (cm)"};
    Configurable<float> cfgMaxR{"cfgMaxR", 90.f, "max conversion radius (cm)"};
    Configurable<std::vector<float>> cfgRotationAngles{"cfgRotationAngles", {40.f, 100.f, 160.f, 200.f, 260.f, 320.f}, "rotations of the negative leg for the background (degrees)"};
  } paircuts;

  struct : ConfigurableGroup {
    std::string prefix = "collision";
    Configurable<float> cfgMaxDtCollision{"cfgMaxDtCollision", 8000.f, "collisions within this time of the photon are tried (ns)"};
    Configurable<float> cfgDriftVelocity{"cfgDriftVelocity", 2.58f, "TPC drift velocity (cm/us): a track stored with a time off by dt is shifted by v dt in z"};
    Configurable<float> cfgMaxResidual{"cfgMaxResidual", 3.f, "max |z of the photon at the beam line - z of the collision|, corrected for the drift shift (cm)"};
  } collisioncuts;

  struct : ConfigurableGroup {
    std::string prefix = "resolution";
    Configurable<float> cfgMaxEta{"cfgMaxEta", 0.9f, "max |eta| of the tracks in the matching histograms"};
  } rescuts;

  struct : ConfigurableGroup {
    std::string prefix = "photonpair";
    Configurable<bool> cfgDoPairs{"cfgDoPairs", true, "pair the photon candidates, same and mixed event"};
    Configurable<int> cfgNQBins{"cfgNQBins", 30, "bins of Q_inv and of |q_out| (one binning for both)"};
    Configurable<float> cfgMaxQ{"cfgMaxQ", 0.3f, "upper edge of Q_inv and of |q_out| (GeV/c)"};
    Configurable<float> cfgMinLegSeparation{"cfgMinLegSeparation", 1.f, "reject pairs whose same-sign legs come closer than this in the TPC (cm), as cfgDPairCut of photonhbt"};
    Configurable<float> cfgMinPhotonPt{"cfgMinPhotonPt", 0.1f, "min pT of a photon in pairs (GeV/c)"};
    Configurable<float> cfgMaxPhotonEta{"cfgMaxPhotonEta", 0.8f, "max |eta| of a photon in pairs"};
    Configurable<float> cfgZoneRadius{"cfgZoneRadius", 58.f, "conversion radius that separates the two radius zones (cm)"};
    Configurable<int> cfgMixingDepth{"cfgMixingDepth", 10, "collisions kept per mixing class"};
    Configurable<std::vector<float>> cfgKtEdges{"cfgKtEdges", {0.f, 0.6f, 1.f, 3.f}, "edges of the k_T bins (GeV/c)"};
    Configurable<std::vector<float>> cfgMixCentEdges{"cfgMixCentEdges", {0.f, 5.f, 10.f, 15.f, 20.f, 25.f, 30.f, 35.f, 40.f, 45.f, 50.f, 55.f, 60.f, 65.f, 70.f, 75.f, 80.f}, "edges of the mixing classes in centrality (%)"};
    Configurable<std::vector<float>> cfgMixZEdges{"cfgMixZEdges", {-10.f, -6.f, -2.f, 2.f, 6.f, 10.f}, "edges of the mixing classes in vertex z (cm)"};
    Configurable<bool> cfgOneCandidatePerLeg{"cfgOneCandidatePerLeg", true, "photons in pairs: a leg belongs to one candidate only, the one with the best geometry. Removes candidates made of the electrons of two close photons"};
    Configurable<float> cfgShareMinR{"cfgShareMinR", 5.f, "candidates from this conversion radius on compete for a leg (cm)"};
    Configurable<float> cfgShareMaxR{"cfgShareMaxR", 180.f, "candidates up to this conversion radius compete for a leg (cm)"};
    Configurable<float> cfgWidthTouch{"cfgWidthTouch", 0.4f, "width of the distance of the two circles for true photons (cm), for the quality of a candidate"};
    Configurable<float> cfgWidthPointing{"cfgWidthPointing", 0.01f, "width of the pointing angle for true photons (rad), for the quality of a candidate"};
    Configurable<float> cfgWidthDTgl{"cfgWidthDTgl", 0.0125f, "width of the difference of tan(lambda) for true photons, for the quality of a candidate"};
  } photonpairs;

  ConfigurableAxis cfgCentBins{"cfgCentBins", {VARIABLE_WIDTH, 0., 10., 20., 40., 80.}, "centrality FT0C (%)"};
  ConfigurableAxis cfgNPvBins{"cfgNPvBins", {VARIABLE_WIDTH, 0., 250., 500., 1000., 1500., 2000., 3000., 6000.}, "contributors to the primary vertex"};
  ConfigurableAxis cfgPtBins{"cfgPtBins", {VARIABLE_WIDTH, 0.1, 0.2, 0.3, 0.5, 1., 2., 4., 10.}, "track pT in the matching histograms (GeV/c)"};
  ConfigurableAxis cfgPhotonPtBins{"cfgPhotonPtBins", {VARIABLE_WIDTH, 0., 0.4, 0.6, 0.8, 1., 1.5, 2.5, 10.}, "photon pT from the TPC-only momenta of the legs (GeV/c)"};

  // collision of the data frame, sorted by time
  struct Col {
    float time = 0.f; // ns since the first bunch crossing of the frame
    float z = 0.f;
    int32_t id = -1;
  };
  // leg without a collision: its time comes from the ambiguous-track table
  struct Pending {
    bool positive = false;
    uint32_t index = 0;
  };

  // photon candidates of one collision, kept for the mixed event
  struct PoolEvent {
    uint64_t frame = 0;
    std::vector<itsmatch::Photon> photons;
  };
  static constexpr int NPairSamples = 3; // real-real, real-rotated, rotated-rotated
  static constexpr int NPairTruths = 4;  // two true photons, one true photon twice, electrons of two photons involved, other
  static constexpr int NZones = 3;       // both inside the zone radius, one each, both beyond

  int mRunNumber = -1;
  float mBz = 0.f;
  std::array<std::vector<float>, NPinBins> mBandLegs;
  std::array<size_t, NPinBins> mBandNext{};
  std::array<float, NPinBins> mBandMean{}, mBandWidth{};
  std::vector<itsmatch::Leg> mPos, mNeg;
  std::unordered_map<int32_t, Pending> mPending;
  std::unordered_set<uint64_t> mV0Keys;
  std::vector<Col> mCols;
  std::vector<float> mColBcTime, mColCent, mColNPv, mColZ;
  std::vector<itsmatch::Photon> mFramePhotons;
  std::vector<itsmatch::LegClaim> mClaims;
  std::map<int, std::deque<PoolEvent>> mPool;
  uint64_t mFrameCounter = 0;
  int mNKt = 0;
  std::vector<int32_t> mColMcId;
  std::vector<uint8_t> mColSelected;

  void init(InitContext const&)
  {
    const AxisSpec axCent{cfgCentBins, "centrality FT0C (%)"};
    const AxisSpec axNPv{cfgNPvBins, "contributors to the primary vertex"};
    const AxisSpec axPt{cfgPtBins, "#it{p}_{T} (GeV/#it{c})"};
    const AxisSpec axPhotonPt{cfgPhotonPtBins, "photon #it{p}_{T} from the TPC-only momenta (GeV/#it{c})"};
    const AxisSpec axClass{itsmatch::NPhotonClasses, -0.5f, itsmatch::NPhotonClasses - 0.5f, "ITS content: 0 none, 1 afterburner, 2 ITS track without inner barrel, 3 ITS track with inner barrel, 4 both legs"};
    const AxisSpec axSample{2, -0.5f, 1.5f, "0 real pair, 1 negative leg rotated"};
    const AxisSpec axV0{2, -0.5f, 1.5f, "stored V0 with these two tracks"};
    const AxisSpec axKept{2, -0.5f, 1.5f, "0 a better candidate has one of the legs, 1 kept"};
    const AxisSpec axR{48, 42.f, 90.f, "conversion radius (cm)"};

    if (doprocessData || doprocessMC) {
      registry.add("Event/hFrames", "data frames: 0 seen, 1 with tracks and field", kTH1F, {{2, -0.5f, 1.5f}});
      registry.add("Event/hCollisionCounter", "collisions: 0 all, 1 selected", kTH1F, {{2, -0.5f, 1.5f}});
      registry.add("Event/hCentrality", "selected collisions", kTH1F, {{100, 0.f, 100.f, "centrality FT0C (%)"}});
      registry.add("QA/hTpcOnlyShare", "per data frame: TPC tracks passing the leg cuts (before dE/dx) without ITS hits / all", kTH1F, {{100, 0.f, 1.f}});
      registry.add("QA/hBandMean", "electron band per data frame", kTH2F, {{NPinBins, -0.5f, NPinBins - 0.5f, "TPC-only momentum bin"}, {120, 50.f, 110.f, "mean dE/dx"}});
      registry.add("QA/hBandWidth", "electron band per data frame", kTH2F, {{NPinBins, -0.5f, NPinBins - 0.5f, "TPC-only momentum bin"}, {100, 0.f, 20.f, "width of dE/dx"}});
      registry.add("QA/hBandLegs", "legs in the buffer of the electron band, per data frame", kTH2F, {{NPinBins, -0.5f, NPinBins - 0.5f, "TPC-only momentum bin"}, {100, 0.f, 5000.f, "legs"}});
      registry.add("QA/hNSigmaEl", "legs of accepted pairs", kTH3F, {{55, -2.5f, 3.f, "dE/dx - mean of the band (widths)"}, {2, -0.5f, 1.5f, "leg has ITS hits"}, axSample});
      registry.add("QA/hTouch", "all other pair cuts applied", kTH3F, {{100, -5.f, 5.f, "distance of the two circles (cm)"}, axClass, axSample});
      registry.add("QA/hPointing", "all other pair cuts applied", kTH3F, {{96, -0.12f, 0.12f, "pair direction - position vector (rad)"}, axClass, axSample});
      registry.add("QA/hDTgl", "all other pair cuts applied", kTH3F, {{120, -0.3f, 0.3f, "tan#lambda(+) - tan#lambda(-)"}, axClass, axSample});
      registry.add("QA/hDt", "accepted pairs", kTH3F, {{80, -8.f, 8.f, "t(+) - t(-) (#mus)"}, axClass, axSample});
      registry.add("QA/hDzLegs", "accepted pairs", kTH3F, {{120, -30.f, 30.f, "z(+) - z(-) at the conversion point (cm)"}, axClass, axSample});
      registry.add("QA/hCollisionDzDt", "real pairs without ITS leg, every collision in the time window: a band along the drift velocity marks the right collision", kTH2F, {{100, -10.f, 10.f, "side #times (t_{photon} - t_{collision}) (#mus)"}, {160, -40.f, 40.f, "z of the photon at the beam line - z of the collision (cm)"}});
      registry.add("QA/hCollisionResidual", "accepted pairs, best collision in the time window", kTH3F, {{120, -30.f, 30.f, "z residual after the drift correction (cm)"}, axClass, axSample});
      registry.add("Single/hNoCollision", "accepted pairs: 0 no collision found, 1 collision not selected, 2 kept", kTH3F, {{3, -0.5f, 2.5f}, axClass, axSample});
      registry.add("Single/hSingle", "photon candidates. Wrong-match rate beyond the ITS = (ITS content 1-3) / (ITS content 0), rotated sample subtracted", kTHnF, {axR, axClass, axV0, axCent, axNPv, axSample, axPhotonPt});
    }
    if ((doprocessData || doprocessMC) && photonpairs.cfgDoPairs.value) {
      mNKt = std::max(0, static_cast<int>(photonpairs.cfgKtEdges.value.size()) - 1);
      const int nQ = photonpairs.cfgNQBins.value;
      const float maxQ = photonpairs.cfgMaxQ.value;
      const AxisSpec axQinv{nQ, 0.f, maxQ, "#it{Q}_{inv} (GeV/#it{c})"};
      const AxisSpec axQout{nQ, 0.f, maxQ, "|#it{q}_{out}| (GeV/#it{c})"};
      const AxisSpec axPairSample{itsmatch::NPairKindCombinations * NPairSamples, -0.5f, itsmatch::NPairKindCombinations * NPairSamples - 0.5f, "kinds of the pair (0-9) + 10 #times sample: 0 real-real, 1 real-rotated, 2 rotated-rotated"};
      const AxisSpec axKtZone{mNKt * NZones, -0.5f, mNKt * NZones - 0.5f, "#it{k}_{T} bin + (number of #it{k}_{T} bins) #times radius zone: 0 both inside, 1 one each, 2 both beyond"};
      const AxisSpec axSamplePair{NPairSamples, -0.5f, NPairSamples - 0.5f, "0 real-real, 1 real-rotated, 2 rotated-rotated"};
      // kinds of a photon: 0 no ITS leg with stored V0, 1 no ITS leg without, 2 afterburner leg, 3 ITS-track leg; pair index (0,0) (0,1) (0,2) (0,3) (1,1) (1,2) (1,3) (2,2) (2,3) (3,3)
      registry.add("Pair/hSame", "photon pairs of one collision", kTHnF, {axQinv, axQout, axPairSample, axCent, axKtZone});
      registry.add("Pair/hMixed", "photon pairs of two collisions of one mixing class", kTHnF, {axQinv, axQout, axPairSample, axCent, axKtZone});
      registry.add("Pair/hSeparation", "pairs inside the Q range, before the separation cut", kTH3F, {{100, 0.f, 25.f, "smallest distance of the same-sign legs in the TPC (cm)"}, axSamplePair, {2, -0.5f, 1.5f, "0 same event, 1 mixed event"}});
      registry.add("Pair/hKt", "same event, real-real, after all cuts", kTH1F, {{120, 0.f, 3.f, "#it{k}_{T} (GeV/#it{c})"}});
      registry.add("Pair/hCandidates", "collisions that enter the pairing", kTH2F, {{150, 0.f, 1500.f, "photon candidates, real and rotated"}, {20, 0.f, 100.f, "centrality FT0C (%)"}});
      if (photonpairs.cfgOneCandidatePerLeg.value) {
        if (paircuts.cfgRotationAngles.value.size() >= std::numeric_limits<uint8_t>::max()) {
          LOGF(fatal, "paircut.cfgRotationAngles: at most 254 rotations");
        }
        registry.add("Pair/hLegShare", "photon candidates of selected collisions: kept for the pairs if no better candidate has one of the legs", kTHnF, {axClass, axKept, axCent, axSample});
        if (doprocessMC) {
          registry.add("Pair/hLegShareMC", "real photon candidates of selected collisions", kTHnF, {axClass, axKept, axCent, {3, -0.5f, 2.5f, "0 other, 1 true photon, 2 electrons of two photons"}});
        }
      }
      registry.add("Pair/hPool", "collisions in the pool when it is used", kTH2F, {{20, 0.f, 100.f, "centrality FT0C (%)"}, {photonpairs.cfgMixingDepth.value + 1, -0.5f, photonpairs.cfgMixingDepth.value + 0.5f, "collisions"}});
      if (doprocessMC) {
        const AxisSpec axPairTruth{itsmatch::NPairKindCombinations * NPairTruths, -0.5f, itsmatch::NPairKindCombinations * NPairTruths - 0.5f, "kinds of the pair (0-9) + 10 #times truth: 0 two true photons, 1 one true photon twice, 2 electrons of two photons involved, 3 other"};
        registry.add("Pair/hSameTruth", "real-real pairs of one collision", kTHnF, {axQinv, axQout, axPairTruth, axCent, axKtZone});
        registry.add("Pair/hMixedTruth", "real-real pairs of two collisions", kTHnF, {axQinv, axQout, axPairTruth, axCent, axKtZone});
        registry.add("Pair/hQinvResponse", "pairs of two true photons, same event", kTH2F, {{2 * nQ, 0.f, maxQ, "#it{Q}_{inv} from the TPC-only momenta (GeV/#it{c})"}, {2 * nQ, 0.f, maxQ, "true #it{Q}_{inv} (GeV/#it{c})"}});
        registry.add("Pair/hQoutResponse", "pairs of two true photons, same event", kTH2F, {{2 * nQ, 0.f, maxQ, "|#it{q}_{out}| from the TPC-only momenta (GeV/#it{c})"}, {2 * nQ, 0.f, maxQ, "true |#it{q}_{out}| (GeV/#it{c})"}});
      }
    }
    if (doprocessMC) {
      const AxisSpec axTruth{3, -0.5f, 2.5f, "0 other, 1 true photon, 2 electrons of two photons"};
      registry.add("Single/hSingleMC", "photon candidates, real pairs", kTHnF, {axR, axClass, axV0, axCent, axTruth, axPhotonPt});
      registry.add("QA/hCollisionRight", "true photons: 0 other collision, 1 the true collision, 2 no collision found", kTH2F, {{3, -0.5f, 2.5f}, axClass});
    }
    if (doprocessResolution || doprocessResolutionMC) {
      const AxisSpec axParam{NQaParams, -0.5f, NQaParams - 0.5f, "ITS - TPC at the reference radius: 0 y, 1 z, 2 sin#phi, 3 tan#lambda, 4 q/#it{p}_{T}"};
      const AxisSpec axDelta{255, -25.5f, 25.5f, "difference (expected widths)"};
      const AxisSpec axCentNoCol{{-10., 0., 10., 20., 40., 80.}, "centrality FT0C (%), below 0: track without collision"};
      registry.add("Res/hCentrality", "selected collisions seen by the matching histograms", kTH1F, {{100, 0.f, 100.f, "centrality FT0C (%)"}});
      registry.add("Res/hMatchRes", "tracks with track QA row (matched to an ITS track)", kTHnF, {axParam, axDelta, axPt, axCent, axNPv});
      registry.add("Res/hMatchKind", "TPC tracks: 0 no ITS, 1 afterburner, 2 ITS track", kTHnF, {{3, -0.5f, 2.5f}, axPt, axCentNoCol, axNPv});
      if (doprocessResolutionMC) {
        registry.add("Res/hMatchResRight", "as hMatchRes, right ITS-TPC matches only", kTHnF, {axParam, axDelta, axPt, axCent, axNPv});
      }
    }
  }

  static int pinBin(const float p)
  {
    for (int i = 0; i < NPinBins; ++i) {
      if (p >= PinEdges[i] && p < PinEdges[i + 1]) {
        return i;
      }
    }
    return -1;
  }

  static uint64_t v0Key(const int32_t pos, const int32_t neg)
  {
    return (static_cast<uint64_t>(static_cast<uint32_t>(pos)) << 32) | static_cast<uint32_t>(neg); // o2-linter: disable=magic-number (two 32-bit indices in one key)
  }

  template <typename TCollision>
  bool isSelected(TCollision const& collision) const
  {
    if (eventcuts.cfgRequireSel8.value && !collision.sel8()) {
      return false;
    }
    if (std::fabs(collision.posZ()) > eventcuts.cfgZvtxMax.value) {
      return false;
    }
    if (collision.ft0cOccupancyInTimeRange() < eventcuts.cfgFT0COccupancyMin.value || collision.ft0cOccupancyInTimeRange() >= eventcuts.cfgFT0COccupancyMax.value) {
      return false;
    }
    if (eventcuts.cfgRequireNoSameBunchPileup.value && !collision.selection_bit(o2::aod::evsel::kNoSameBunchPileup)) {
      return false;
    }
    if (eventcuts.cfgRequireGoodZvtxFT0vsPV.value && !collision.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV)) {
      return false;
    }
    return true;
  }

  template <typename TBC>
  void initField(TBC const& bc)
  {
    if (bc.runNumber() == mRunNumber) {
      return;
    }
    mRunNumber = bc.runNumber();
    const auto& grpStored = bc.grpMagField();
    o2::parameters::GRPMagField grp = grpStored; // copy: getNominalL3Field is not const
    mBz = grp.getNominalL3Field();
    for (int i = 0; i < NPinBins; ++i) {
      mBandLegs[i].clear();
      mBandNext[i] = 0;
    }
    LOGF(info, "photonItsMatchPair: run %d, field %.1f kG", mRunNumber, mBz);
  }

  template <typename TTrack>
  bool passesLegCuts(TTrack const& track) const
  {
    if (track.tpcNClsFindable() == 0) {
      return false;
    }
    const int nCls = track.tpcNClsFound();
    return nCls > legcuts.cfgMinNClsTPC.value && track.tpcNClsCrossedRows() > legcuts.cfgMinNCrossedRows.value && track.tpcNClsShared() < legcuts.cfgMaxSharedFraction.value * nCls &&
           std::fabs(track.tgl()) < legcuts.cfgMaxTgl.value && track.tpcInnerParam() >= legcuts.cfgMinP.value;
  }

  template <typename TTrack>
  bool makeLeg(TTrack const& track, itsmatch::Leg& leg) const
  {
    return itsmatch::makeLeg(track.x(), track.alpha(), track.y(), track.z(), track.snp(), track.tgl(), track.signed1Pt(), track.tpcInnerParam(), mBz, legcuts.cfgRefRadius.value, leg) && leg.pt >= legcuts.cfgMinPt.value;
  }

  template <typename TTrack>
  void addToBand(TTrack const& pos, TTrack const& neg)
  {
    if (pos.itsClusterSizes() != 0 || neg.itsClusterSizes() != 0 || !passesLegCuts(pos) || !passesLegCuts(neg)) {
      return;
    }
    itsmatch::Leg legPos, legNeg;
    if (!makeLeg(pos, legPos) || !makeLeg(neg, legNeg)) {
      return;
    }
    const auto geo = itsmatch::pairGeo(legPos, legNeg);
    if (std::fabs(geo.touch) > CalibMaxTouch || std::fabs(geo.pointing) > CalibMaxPointing || std::fabs(pos.tgl() - neg.tgl()) > CalibMaxDTgl || geo.radius < CalibMinR || geo.radius > CalibMaxR) {
      return;
    }
    const size_t cap = static_cast<size_t>(std::max(1, legcuts.cfgBandBufferSize.value));
    for (const auto& [p, signal] : {std::pair<float, float>{pos.tpcInnerParam(), pos.tpcSignal()}, std::pair<float, float>{neg.tpcInnerParam(), neg.tpcSignal()}}) {
      const int i = pinBin(p);
      if (i < 0) {
        continue;
      }
      if (mBandLegs[i].size() < cap) {
        mBandLegs[i].push_back(signal);
      } else {
        mBandLegs[i][mBandNext[i]++ % cap] = signal;
      }
    }
  }

  /// Mean and width of the electron band per momentum bin: median, then a truncated mean and width (as the macro of the study)
  void updateBand()
  {
    for (int i = 0; i < NPinBins; ++i) {
      std::vector<float> v = mBandLegs[i];
      double mean = DefaultBandMean, width = DefaultBandWidth;
      if (!v.empty()) {
        std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
        mean = v[v.size() / 2];
        for (int it = 0; it < BandIterations; ++it) {
          double sum = 0., sum2 = 0.;
          int n = 0;
          for (const float x : v) {
            if (std::fabs(x - mean) < BandWindow * width) {
              sum += x;
              sum2 += static_cast<double>(x) * x;
              ++n;
            }
          }
          if (n < BandMinLegs) {
            break;
          }
          mean = sum / n;
          width = std::sqrt(std::max(0., sum2 / n - mean * mean)) * BandWidthCorr;
        }
      }
      mBandMean[i] = static_cast<float>(mean);
      mBandWidth[i] = static_cast<float>(std::max(width, 1.e-3));
      registry.fill(HIST("QA/hBandMean"), i, mBandMean[i]);
      registry.fill(HIST("QA/hBandWidth"), i, mBandWidth[i]);
      registry.fill(HIST("QA/hBandLegs"), i, static_cast<float>(mBandLegs[i].size()));
    }
  }

  /// 0 other, 1 both legs from the same photon, 2 conversion electrons of two photons
  template <typename TMcParticles>
  int truthCode(itsmatch::Leg const& a, itsmatch::Leg const& b, TMcParticles const& mcParticles, int32_t& photon) const
  {
    photon = -1;
    if (a.mcLabel < 0 || b.mcLabel < 0 || a.mcLabel >= mcParticles.size() || b.mcLabel >= mcParticles.size()) {
      return 0;
    }
    const auto pa = mcParticles.rawIteratorAt(a.mcLabel), pb = mcParticles.rawIteratorAt(b.mcLabel);
    if (std::abs(pa.pdgCode()) != kElectron || std::abs(pb.pdgCode()) != kElectron) {
      return 0;
    }
    const auto ma = pa.mothersIds(), mb = pb.mothersIds();
    if (ma.size() == 0 || mb.size() == 0 || ma[0] < 0 || mb[0] < 0) {
      return 0;
    }
    if (mcParticles.rawIteratorAt(ma[0]).pdgCode() != kGamma || mcParticles.rawIteratorAt(mb[0]).pdgCode() != kGamma) {
      return 0;
    }
    if (ma[0] != mb[0]) {
      return 2; // o2-linter: disable=magic-number (truth code)
    }
    photon = ma[0];
    return 1;
  }

  /// Collision of a photon. A track stored with a time that is off by dt is shifted along z by (side) v_drift dt, so for
  /// the right collision z(photon at the beam line) - z(collision) - (side) v_drift (t(leg) - t(collision)) vanishes for
  /// legs with and without ITS hits. Returns the index into mCols or -1; residual is the value of the best collision.
  int findCollision(itsmatch::Photon const& ph, const bool fillQa, float& residual)
  {
    residual = std::numeric_limits<float>::max();
    const float pt = std::hypot(ph.px, ph.py);
    if (pt <= 0.f) {
      return -1;
    }
    const float zBeam = ph.z - ph.pz / pt * ph.radius;
    const float sidePos = ph.pos.z >= 0.f ? 1.f : -1.f, sideNeg = ph.neg.z >= 0.f ? 1.f : -1.f;
    const float vDrift = collisioncuts.cfgDriftVelocity.value / NsPerUs; // cm/ns
    const float window = collisioncuts.cfgMaxDtCollision.value;
    int best = -1;
    auto it = std::lower_bound(mCols.begin(), mCols.end(), ph.time - window, [](Col const& c, const float t) { return c.time < t; });
    for (; it != mCols.end() && it->time < ph.time + window; ++it) {
      const float sideDt = 0.5f * (sidePos * (ph.pos.time - it->time) + sideNeg * (ph.neg.time - it->time));
      const float res = zBeam - it->z - vDrift * sideDt;
      if (fillQa) {
        registry.fill(HIST("QA/hCollisionDzDt"), sideDt / NsPerUs, zBeam - it->z);
      }
      if (std::fabs(res) < std::fabs(residual)) {
        residual = res;
        best = static_cast<int>(it - mCols.begin());
      }
    }
    return best;
  }

  static int binOf(std::vector<float> const& edges, const float x)
  {
    if (edges.size() < 2 || x < edges.front() || x >= edges.back()) { // o2-linter: disable=magic-number (two edges make one bin)
      return -1;
    }
    return static_cast<int>(std::upper_bound(edges.begin(), edges.end(), x) - edges.begin()) - 1;
  }

  /// One pair of photon candidates: cuts, then (Q_inv, |q_out|) with the kinds of the two photons
  template <bool IsMC, typename TMcParticles>
  void fillPair(const bool same, itsmatch::Photon const& a, itsmatch::Photon const& b, const float cent, const bool sameFrame, TMcParticles const& mcParticles)
  {
    if (sameFrame && itsmatch::shareLeg(a, b)) {
      return;
    }
    const auto kin = itsmatch::pairKin(a, b);
    const float maxQ = photonpairs.cfgMaxQ.value;
    if (kin.qinv >= maxQ || kin.qoutAbs >= maxQ) {
      return;
    }
    const int iKt = binOf(photonpairs.cfgKtEdges.value, kin.kt);
    if (iKt < 0) {
      return;
    }
    const int nRotated = (a.isRotated ? 1 : 0) + (b.isRotated ? 1 : 0);
    const float separation = itsmatch::legSeparation(a, b);
    registry.fill(HIST("Pair/hSeparation"), separation, nRotated, same ? 0.f : 1.f);
    if (separation < photonpairs.cfgMinLegSeparation.value) {
      return;
    }
    const float zoneRadius = photonpairs.cfgZoneRadius.value;
    const int zone = (a.radius >= zoneRadius ? 1 : 0) + (b.radius >= zoneRadius ? 1 : 0);
    const int kinds = itsmatch::pairKindIndex(itsmatch::pairKind(a), itsmatch::pairKind(b));
    const float ktZone = iKt + mNKt * zone;
    if (same) {
      registry.fill(HIST("Pair/hSame"), kin.qinv, kin.qoutAbs, kinds + itsmatch::NPairKindCombinations * nRotated, cent, ktZone);
      if (nRotated == 0) {
        registry.fill(HIST("Pair/hKt"), kin.kt);
      }
    } else {
      registry.fill(HIST("Pair/hMixed"), kin.qinv, kin.qoutAbs, kinds + itsmatch::NPairKindCombinations * nRotated, cent, ktZone);
    }
    if constexpr (IsMC) {
      if (nRotated != 0) {
        return;
      }
      int truth = 3; // o2-linter: disable=magic-number (bin of the histogram)
      if (a.truth == 1 && b.truth == 1) {
        truth = (sameFrame && a.mcPhoton == b.mcPhoton) ? 1 : 0;
      } else if (a.truth == 2 || b.truth == 2) { // o2-linter: disable=magic-number (truth code)
        truth = 2;                               // o2-linter: disable=magic-number (bin of the histogram)
      }
      if (same) {
        registry.fill(HIST("Pair/hSameTruth"), kin.qinv, kin.qoutAbs, kinds + itsmatch::NPairKindCombinations * truth, cent, ktZone);
        if (truth == 0 && a.mcPhoton >= 0 && b.mcPhoton >= 0 && a.mcPhoton < mcParticles.size() && b.mcPhoton < mcParticles.size()) {
          const auto ga = mcParticles.rawIteratorAt(a.mcPhoton), gb = mcParticles.rawIteratorAt(b.mcPhoton);
          itsmatch::Photon ta, tb;
          ta.px = ga.px();
          ta.py = ga.py();
          ta.pz = ga.pz();
          tb.px = gb.px();
          tb.py = gb.py();
          tb.pz = gb.pz();
          const auto kinTrue = itsmatch::pairKin(ta, tb);
          registry.fill(HIST("Pair/hQinvResponse"), kin.qinv, kinTrue.qinv);
          registry.fill(HIST("Pair/hQoutResponse"), kin.qoutAbs, kinTrue.qoutAbs);
        }
      } else {
        registry.fill(HIST("Pair/hMixedTruth"), kin.qinv, kin.qoutAbs, kinds + itsmatch::NPairKindCombinations * truth, cent, ktZone);
      }
    }
  }

  /// Pairs of the photon candidates of this data frame: same collision, and with the collisions of the pool
  template <bool IsMC, typename TMcParticles>
  void pairFrame(TMcParticles const& mcParticles)
  {
    ++mFrameCounter;
    std::stable_sort(mFramePhotons.begin(), mFramePhotons.end(), [](itsmatch::Photon const& a, itsmatch::Photon const& b) { return a.collisionId < b.collisionId; });
    const size_t n = mFramePhotons.size();
    const size_t depth = static_cast<size_t>(std::max(1, photonpairs.cfgMixingDepth.value));
    const int nZ = std::max(1, static_cast<int>(photonpairs.cfgMixZEdges.value.size()) - 1);
    size_t first = 0;
    while (first < n) {
      size_t last = first;
      const int32_t iCol = mFramePhotons[first].collisionId;
      while (last < n && mFramePhotons[last].collisionId == iCol) {
        ++last;
      }
      const float cent = mColCent[iCol];
      const int iCent = binOf(photonpairs.cfgMixCentEdges.value, cent), iZ = binOf(photonpairs.cfgMixZEdges.value, mColZ[iCol]);
      if (iCent >= 0 && iZ >= 0) {
        registry.fill(HIST("Pair/hCandidates"), static_cast<float>(last - first), cent);
        for (size_t i = first; i < last; ++i) {
          for (size_t j = i + 1; j < last; ++j) {
            fillPair<IsMC>(true, mFramePhotons[i], mFramePhotons[j], cent, true, mcParticles);
          }
        }
        auto& pool = mPool[iCent * nZ + iZ];
        registry.fill(HIST("Pair/hPool"), cent, static_cast<float>(pool.size()));
        for (const auto& event : pool) {
          const bool sameFrame = event.frame == mFrameCounter;
          for (size_t i = first; i < last; ++i) {
            for (const auto& other : event.photons) {
              fillPair<IsMC>(false, mFramePhotons[i], other, cent, sameFrame, mcParticles);
            }
          }
        }
        pool.push_back({.frame = mFrameCounter, .photons = std::vector<itsmatch::Photon>(mFramePhotons.begin() + first, mFramePhotons.begin() + last)});
        if (pool.size() > depth) {
          pool.pop_front();
        }
      }
      first = last;
    }
    mFramePhotons.clear();
  }

  template <bool IsMC, typename TCollisions, typename TTracks, typename TMcParticles>
  void runFrame(TCollisions const& collisions, MyBCs const& bcs, TTracks const& tracks, aod::AmbiguousTracks const& ambTracks, aod::V0s const& v0s, TMcParticles const& mcParticles)
  {
    registry.fill(HIST("Event/hFrames"), 0.f);
    if (bcs.size() == 0 || tracks.size() == 0) {
      return;
    }
    const auto bcFirst = bcs.begin();
    initField(bcFirst);
    if (mBz == 0.f) {
      return;
    }
    registry.fill(HIST("Event/hFrames"), 1.f);
    const auto bcRef = static_cast<int64_t>(bcFirst.globalBC());
    const auto bcTime = [bcRef](const uint64_t globalBC) { return static_cast<float>(static_cast<double>(static_cast<int64_t>(globalBC) - bcRef) * o2::constants::lhc::LHCBunchSpacingNS); };

    // collisions: time, selection, centrality
    const size_t nCol = collisions.size();
    mCols.clear();
    mColBcTime.assign(nCol, 0.f);
    mColCent.assign(nCol, -1.f);
    mColNPv.assign(nCol, 0.f);
    mColSelected.assign(nCol, 0);
    mColMcId.assign(nCol, -1);
    mColZ.assign(nCol, 0.f);
    mFramePhotons.clear();
    for (const auto& collision : collisions) {
      const auto i = collision.globalIndex();
      const auto bc = collision.template bc_as<MyBCs>();
      mColBcTime[i] = bcTime(bc.globalBC());
      mCols.push_back({mColBcTime[i] + collision.collisionTime(), collision.posZ(), static_cast<int32_t>(i)});
      mColCent[i] = collision.centFT0C();
      mColNPv[i] = collision.numContrib();
      mColZ[i] = collision.posZ();
      if constexpr (IsMC) {
        mColMcId[i] = collision.mcCollisionId();
      }
      registry.fill(HIST("Event/hCollisionCounter"), 0.f);
      if (isSelected(collision)) {
        mColSelected[i] = 1;
        registry.fill(HIST("Event/hCollisionCounter"), 1.f);
        registry.fill(HIST("Event/hCentrality"), mColCent[i]);
      }
    }
    std::sort(mCols.begin(), mCols.end(), [](Col const& a, Col const& b) { return a.time < b.time; });

    // stored V0s: key of the two tracks, and the electron band from the clean ones
    const int64_t nTracks = tracks.size();
    mV0Keys.clear();
    for (const auto& v0 : v0s) {
      const int32_t ip = v0.posTrackId(), in = v0.negTrackId();
      if (ip < 0 || in < 0 || ip >= nTracks || in >= nTracks) {
        continue;
      }
      mV0Keys.insert(v0Key(ip, in));
      addToBand(tracks.rawIteratorAt(ip), tracks.rawIteratorAt(in));
    }
    updateBand();

    // electron candidates
    mPos.clear();
    mNeg.clear();
    mPending.clear();
    int nTpc = 0, nTpcOnly = 0;
    for (const auto& track : tracks) {
      if (!passesLegCuts(track)) {
        continue;
      }
      const int iPin = pinBin(track.tpcInnerParam());
      itsmatch::Leg leg;
      if (iPin < 0 || !makeLeg(track, leg)) {
        continue;
      }
      const bool hasIts = track.itsClusterSizes() != 0;
      ++nTpc;
      nTpcOnly += hasIts ? 0 : 1;
      leg.nSigmaEl = (track.tpcSignal() - mBandMean[iPin]) / mBandWidth[iPin];
      if (leg.nSigmaEl < legcuts.cfgMinNSigmaEl.value || leg.nSigmaEl > legcuts.cfgMaxNSigmaEl.value) {
        continue;
      }
      leg.trackId = static_cast<int32_t>(track.globalIndex());
      leg.collisionId = track.collisionId();
      if (!hasIts) {
        leg.itsKind = itsmatch::NoIts;
      } else if (track.itsChi2NCl() < 0.f) {
        leg.itsKind = itsmatch::Afterburner;
      } else {
        leg.itsKind = (track.itsClusterSizes() & NInnerBarrelBits) != 0 ? itsmatch::StandardInner : itsmatch::StandardOuter;
      }
      if constexpr (IsMC) {
        leg.mcLabel = track.mcParticleId();
      }
      auto& legs = leg.sign > 0 ? mPos : mNeg;
      if (leg.collisionId >= 0 && leg.collisionId < static_cast<int32_t>(nCol)) {
        leg.time = mColBcTime[leg.collisionId] + track.trackTime();
      } else {
        leg.collisionId = -1;
        leg.time = track.trackTime(); // relative to the first bunch crossing of its ambiguous-track row, added below
        mPending[leg.trackId] = {.positive = leg.sign > 0, .index = static_cast<uint32_t>(legs.size())};
      }
      legs.push_back(leg);
    }
    if (nTpc > 0) {
      registry.fill(HIST("QA/hTpcOnlyShare"), static_cast<float>(nTpcOnly) / nTpc);
    }
    // time of the legs without collision
    if (!mPending.empty()) {
      for (const auto& ambTrack : ambTracks) {
        const auto found = mPending.find(ambTrack.trackId());
        if (found == mPending.end()) {
          continue;
        }
        const int iBc = ambTrack.bcIds()[0];
        if (iBc >= 0 && iBc < bcs.size()) {
          auto& leg = (found->second.positive ? mPos : mNeg)[found->second.index];
          leg.time += bcTime(bcs.rawIteratorAt(iBc).globalBC());
          found->second.index = std::numeric_limits<uint32_t>::max(); // done
        }
      }
      for (const auto& [trackId, pending] : mPending) {
        if (pending.index != std::numeric_limits<uint32_t>::max()) {
          (pending.positive ? mPos : mNeg)[pending.index].time = NoTime;
        }
      }
      std::erase_if(mPos, [](itsmatch::Leg const& l) { return l.time <= NoTime; });
      std::erase_if(mNeg, [](itsmatch::Leg const& l) { return l.time <= NoTime; });
    }
    std::sort(mNeg.begin(), mNeg.end(), [](itsmatch::Leg const& a, itsmatch::Leg const& b) { return a.time < b.time; });

    // pairs: real, then with the negative leg rotated
    const auto& angles = paircuts.cfgRotationAngles.value;
    const float window = paircuts.cfgMaxDt.value;
    // a leg in one candidate only (photons in pairs): the loop runs twice, first all candidates are listed, then the kept ones are known
    const bool share = photonpairs.cfgDoPairs.value && photonpairs.cfgOneCandidatePerLeg.value;
    const size_t nSamples = angles.size() + 1;
    size_t iClaim = 0;
    mClaims.clear();
    for (size_t iStep = share ? 0 : nSamples; iStep < 2 * nSamples; ++iStep) {
      const bool listing = iStep < nSamples;
      const size_t iRot = iStep % nSamples;
      if (share && iStep == nSamples) {
        itsmatch::oneCandidatePerLeg(mClaims, mPos.size(), mNeg.size());
      }
      const bool rotated = iRot > 0;
      const float sample = rotated ? 1.f : 0.f;
      const double angle = rotated ? angles[iRot - 1] * o2::constants::math::Deg2Rad : 0.;
      for (const auto& a : mPos) {
        auto it = std::lower_bound(mNeg.begin(), mNeg.end(), a.time - window, [](itsmatch::Leg const& l, const float t) { return l.time < t; });
        for (; it != mNeg.end() && it->time < a.time + window; ++it) {
          const float dTgl = a.tgl - it->tgl;
          if (std::fabs(dTgl) > 2.f * paircuts.cfgMaxDTgl.value) {
            continue;
          }
          itsmatch::Leg b = *it;
          if (rotated) {
            itsmatch::rotateLeg(b, angle);
          }
          const auto geo = itsmatch::pairGeo(a, b);
          if (std::fabs(geo.touch) > 2.f * paircuts.cfgMaxTouch.value || std::fabs(geo.pointing) > 2.f * paircuts.cfgMaxPointing.value) {
            continue;
          }
          const bool okTouch = std::fabs(geo.touch) < paircuts.cfgMaxTouch.value, okPointing = std::fabs(geo.pointing) < paircuts.cfgMaxPointing.value;
          const bool okDTgl = std::fabs(dTgl) < paircuts.cfgMaxDTgl.value, okR = geo.radius >= paircuts.cfgMinR.value && geo.radius < paircuts.cfgMaxR.value;
          bool kept = true;
          if (share && okTouch && okPointing && okDTgl && (okR || (geo.radius >= photonpairs.cfgShareMinR.value && geo.radius < photonpairs.cfgShareMaxR.value))) {
            if (listing) {
              const float quality = itsmatch::candidateQuality(geo.touch, geo.pointing, dTgl, photonpairs.cfgWidthTouch.value, photonpairs.cfgWidthPointing.value, photonpairs.cfgWidthDTgl.value);
              mClaims.push_back({.pos = static_cast<uint32_t>(&a - mPos.data()), .neg = static_cast<uint32_t>(it - mNeg.begin()), .quality = quality, .sample = static_cast<uint8_t>(iRot)});
            } else {
              kept = mClaims[iClaim++].kept;
            }
          }
          if (listing || !okR) {
            continue;
          }
          const float cls = itsmatch::photonClass(a, b);
          if (okPointing && okDTgl) {
            registry.fill(HIST("QA/hTouch"), geo.touch, cls, sample);
          }
          if (okTouch && okDTgl) {
            registry.fill(HIST("QA/hPointing"), geo.pointing, cls, sample);
          }
          if (okTouch && okPointing) {
            registry.fill(HIST("QA/hDTgl"), dTgl, cls, sample);
          }
          if (!okTouch || !okPointing || !okDTgl) {
            continue;
          }
          auto photon = itsmatch::makePhoton(a, b, geo);
          photon.isRotated = rotated;
          photon.hasV0 = !rotated && mV0Keys.contains(v0Key(a.trackId, b.trackId));
          registry.fill(HIST("QA/hDt"), (a.time - b.time) / NsPerUs, cls, sample);
          registry.fill(HIST("QA/hDzLegs"), geo.dz, cls, sample);
          registry.fill(HIST("QA/hNSigmaEl"), a.nSigmaEl, a.itsKind != itsmatch::NoIts ? 1.f : 0.f, sample);
          registry.fill(HIST("QA/hNSigmaEl"), b.nSigmaEl, b.itsKind != itsmatch::NoIts ? 1.f : 0.f, sample);

          float residual = 0.f;
          const int iCol = findCollision(photon, !rotated && photon.kind == itsmatch::NoIts, residual);
          bool hasCollision = false;
          photon.collisionId = -1;
          if (iCol >= 0) {
            registry.fill(HIST("QA/hCollisionResidual"), residual, cls, sample);
            hasCollision = std::fabs(residual) < collisioncuts.cfgMaxResidual.value;
            if (hasCollision) {
              photon.collisionId = mCols[iCol].id;
            }
          }
          if constexpr (IsMC) {
            if (!rotated) {
              photon.truth = static_cast<int8_t>(truthCode(a, b, mcParticles, photon.mcPhoton));
              if (photon.truth == 1) {
                const int32_t mcCol = mcParticles.rawIteratorAt(a.mcLabel).mcCollisionId();
                registry.fill(HIST("QA/hCollisionRight"), !hasCollision ? 2.f : (mColMcId[photon.collisionId] == mcCol ? 1.f : 0.f), cls); // o2-linter: disable=magic-number (bin of the histogram)
              }
            }
          }
          if (!hasCollision) {
            registry.fill(HIST("Single/hNoCollision"), 0.f, cls, sample);
            continue;
          }
          if (mColSelected[photon.collisionId] == 0) {
            registry.fill(HIST("Single/hNoCollision"), 1.f, cls, sample);
            continue;
          }
          registry.fill(HIST("Single/hNoCollision"), 2.f, cls, sample); // o2-linter: disable=magic-number (bin of the histogram)
          const float cent = mColCent[photon.collisionId], nPv = mColNPv[photon.collisionId];
          const float ptPhoton = std::hypot(photon.px, photon.py);
          registry.fill(HIST("Single/hSingle"), photon.radius, cls, photon.hasV0 ? 1.f : 0.f, cent, nPv, sample, ptPhoton);
          if constexpr (IsMC) {
            if (!rotated) {
              registry.fill(HIST("Single/hSingleMC"), photon.radius, cls, photon.hasV0 ? 1.f : 0.f, cent, static_cast<float>(photon.truth), ptPhoton);
            }
          }
          if (share) {
            registry.fill(HIST("Pair/hLegShare"), cls, kept ? 1.f : 0.f, cent, sample);
            if constexpr (IsMC) {
              if (!rotated) {
                registry.fill(HIST("Pair/hLegShareMC"), cls, kept ? 1.f : 0.f, cent, static_cast<float>(photon.truth));
              }
            }
          }
          if (photonpairs.cfgDoPairs.value && kept && itsmatch::pairKind(photon) != itsmatch::NoPairKind) {
            if (ptPhoton >= photonpairs.cfgMinPhotonPt.value && std::fabs(std::asinh(photon.pz / ptPhoton)) < photonpairs.cfgMaxPhotonEta.value) {
              mFramePhotons.push_back(photon);
            }
          }
        }
      }
    }
    if (share && iClaim != mClaims.size()) {
      LOGF(fatal, "candidates listed %zu, read back %zu", mClaims.size(), iClaim);
    }
    if (photonpairs.cfgDoPairs.value) {
      pairFrame<IsMC>(mcParticles);
    }
  }

  /// ITS-TPC matching: stored differences of the track QA table, and the kind of match of all TPC tracks
  template <bool IsMC, typename TCollisions, typename TTracks>
  void runResolution(TCollisions const& collisions, TTracks const& tracks, aod::TracksQAVersion const& tracksQA)
  {
    const size_t nCol = collisions.size();
    mColCent.assign(nCol, -1.f);
    mColNPv.assign(nCol, 0.f);
    mColSelected.assign(nCol, 0);
    for (const auto& collision : collisions) {
      const auto i = collision.globalIndex();
      mColCent[i] = collision.centFT0C();
      mColNPv[i] = collision.numContrib();
      if (isSelected(collision)) {
        mColSelected[i] = 1;
        registry.fill(HIST("Res/hCentrality"), mColCent[i]);
      }
    }
    const auto passes = [this](auto const& track) {
      return track.tpcNClsFindable() > 0 && track.tpcNClsFound() > legcuts.cfgMinNClsTPC.value && std::fabs(std::asinh(track.tgl())) < rescuts.cfgMaxEta.value && track.signed1Pt() != 0.f;
    };
    constexpr float NoCollisionCent = -5.f;
    for (const auto& track : tracks) {
      if (!passes(track)) {
        continue;
      }
      const int32_t iCol = track.collisionId();
      const bool hasCol = iCol >= 0 && iCol < static_cast<int32_t>(nCol);
      if (hasCol && mColSelected[iCol] == 0) {
        continue;
      }
      const float kind = track.itsClusterSizes() == 0 ? 0.f : (track.itsChi2NCl() < 0.f ? 1.f : 2.f); // o2-linter: disable=magic-number (bin of the histogram)
      registry.fill(HIST("Res/hMatchKind"), kind, 1.f / std::fabs(track.signed1Pt()), hasCol ? mColCent[iCol] : NoCollisionCent, hasCol ? mColNPv[iCol] : 0.f);
    }
    const int64_t nTracks = tracks.size();
    for (const auto& qa : tracksQA) {
      const int64_t iTrack = qa.trackId();
      if (iTrack < 0 || iTrack >= nTracks || qa.deltaRefContParamY() == std::numeric_limits<int8_t>::min()) {
        continue;
      }
      const auto track = tracks.rawIteratorAt(iTrack);
      const int32_t iCol = track.collisionId();
      if (!passes(track) || track.itsClusterSizes() == 0 || iCol < 0 || iCol >= static_cast<int32_t>(nCol) || mColSelected[iCol] == 0) {
        continue;
      }
      const float pt = 1.f / std::fabs(track.signed1Pt());
      const std::array<int8_t, NQaParams> delta = {qa.deltaRefContParamY(), qa.deltaRefITSParamZ(), qa.deltaRefContParamSnp(), qa.deltaRefContParamTgl(), qa.deltaRefContParamQ2Pt()};
      for (int i = 0; i < NQaParams; ++i) {
        registry.fill(HIST("Res/hMatchRes"), i, delta[i] * QaUnit, pt, mColCent[iCol], mColNPv[iCol]);
      }
      if constexpr (IsMC) {
        if ((track.mcMask() & MaskItsTpcMismatch) == 0) {
          for (int i = 0; i < NQaParams; ++i) {
            registry.fill(HIST("Res/hMatchResRight"), i, delta[i] * QaUnit, pt, mColCent[iCol], mColNPv[iCol]);
          }
        }
      }
    }
  }

  void processData(MyCollisions const& collisions, MyBCs const& bcs, MyTracks const& tracks, aod::AmbiguousTracks const& ambTracks, aod::V0s const& v0s)
  {
    runFrame<false>(collisions, bcs, tracks, ambTracks, v0s, 0);
  }
  PROCESS_SWITCH(PhotonItsMatchPair, processData, "photon candidates from tracks, data", true);

  void processMC(MyCollisionsMC const& collisions, MyBCs const& bcs, MyTracksMC const& tracks, aod::AmbiguousTracks const& ambTracks, aod::V0s const& v0s, aod::McParticles const& mcParticles)
  {
    runFrame<true>(collisions, bcs, tracks, ambTracks, v0s, mcParticles);
  }
  PROCESS_SWITCH(PhotonItsMatchPair, processMC, "photon candidates from tracks, MC with truth", false);

  void processResolution(MyCollisions const& collisions, MyTracks const& tracks, aod::TracksQAVersion const& tracksQA)
  {
    runResolution<false>(collisions, tracks, tracksQA);
  }
  PROCESS_SWITCH(PhotonItsMatchPair, processResolution, "ITS-TPC matching resolution from the track QA table, data", false);

  void processResolutionMC(MyCollisions const& collisions, MyTracksMC const& tracks, aod::TracksQAVersion const& tracksQA)
  {
    runResolution<true>(collisions, tracks, tracksQA);
  }
  PROCESS_SWITCH(PhotonItsMatchPair, processResolutionMC, "ITS-TPC matching resolution from the track QA table, MC", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<PhotonItsMatchPair>(cfgc)};
}
