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

/// \file radialFlowDecorr.cxx
/// \brief Analysis task for event-by-event radial-flow decorrelation measurement.
/// \author Somadutta Bhatta

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/MathConstants.h>
#include <DetectorsCommonDataFormats/AlignParam.h>
#include <FT0Base/Geometry.h>
#include <FV0Base/Geometry.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <TArrayD.h>
#include <TAxis.h>
#include <TH1.h>
#include <TH2.h>
#include <TH3.h>
#include <THnSparse.h>
#include <TList.h>
#include <TProfile.h>
#include <TProfile2D.h>
#include <TProfile3D.h>
#include <TRandom3.h>
#include <TString.h>

#include <Rtypes.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace constants::math;

struct RadialFlowDecorr {

  // --- fixed constants ---------------------------------------------------------
  static constexpr int KIntM = 4; // pT-moment order used in the sums (need m up to 3 for c3)
  static constexpr int KIntK = 4; // weight-power order used in the sums (need k up to 3 for c3)

  static constexpr int KNEtaHalfBinsMax = 10;               // cap on the narrow observable bins per side (|eta| < cfgCutEta)
  static constexpr int KNEtaMax = 2 * KNEtaHalfBinsMax + 1; // + index-0 full-range reference bin
  // Observable pT ranges (GeV/c), all filled in the same mean and fluctuation passes with every variation:
  // 0 = nominal (0.2, 3], 1 = (0.5, 3] (suffix _pt1), 2 = (0.2, 5] (suffix _pt2). Tracks and MC particles are
  // selected in the map range [KPtMin, KPtMax] in every pass; each range is applied by ptRangeMask.
  // Every range edge is an edge of the efficiency-map pT axis (KPtMapEdges) and of the flattening pT axis (pTAxis).
  static constexpr int KNPtMax = 3;
  static constexpr int KNFlatAxes = 6;            // flattening weight maps: (centrality, v_z, sign, pT, eta, phi); raw maps add the weight-type axis
  static constexpr std::size_t KMinEdges = 2;     // a binning needs at least two edges
  static constexpr std::size_t KNAlignHalves = 2; // FT0 / FV0 alignment: one entry per detector half
  static constexpr float KFwdTruthEtaMin = 1.5f;  // forward truth signal: charged primaries with |eta| >= this
  static constexpr std::array<std::array<float, 2>, KNPtMax> KPtRanges = {{{0.2f, 3.f}, {0.5f, 3.f}, {0.2f, 5.f}}};

  // Bootstrap: at most KMaxBoot replicas on one x axis per job (cfgBootstrapAxis); all pT ranges of a replica in the
  // same registry, consecutive replicas filling histosBoot, histosBoot2, histosBoot3 (KNBootRegistries) of at most
  // KMaxRegistryObjects objects each. init() stops the job if cfgNBootstrap replicas do not fit.
  static constexpr int KMaxBoot = 60;
  static constexpr int KMaxRegistryObjects = 512;
  static constexpr int KNBootRegistries = 3;
  static constexpr int KNHarmBoot = 7;                             // bootstrap replicas: momentum-weighted c_n for n = 1 ... KNHarmBoot
  static constexpr uint32_t KBootDnMask = (1u << KNHarmBoot) - 1u; // bootstrap replicas: pair-density harmonics d_1 ... d_KNHarmBoot (bit n - 1)
  static constexpr int KNDnBoot = KNHarmBoot;                      // number of bits in KBootDnMask

  static constexpr float KFloatEpsilon = 1e-6f;
  static constexpr float KEtaEdgeTolerance = 1e-3f; // slack for cfgCutEta being an integer multiple of the bin width
  static constexpr float KBinOffset = 0.5f;
  static constexpr float KPhiMin = 0.f;
  static constexpr int KNbinsZvtx = 240;
  static constexpr float KZvtxMin = -12.f;
  static constexpr float KZvtxMax = 12.f;
  static constexpr int KNbinsPt = 200;
  static constexpr float KPtMin = 0.15f;
  static constexpr float KPtMax = 10.f;
  static constexpr float KEtaMin = -1.2f;
  static constexpr float KEtaMax = 1.2f;
  static constexpr int KNbinsPhi = 64;
  static constexpr int KNbinsPhiFlat = 32;        // flattening maps: 0.196 rad; edges 6 and 8 (1.178, 1.571 rad) bracket the inner-ITS hole
  static constexpr int KNbinsCentFlat = 9;        // flattening maps: centrality in 10% bins over 0-90%
  static constexpr float KFlatCentMax = 89.99f;   // flattening maps: centrality above 90% (cfgCentMax > 90) is put into the last bin
  static constexpr float KFlatVzBinWidth = 1.f;   // flattening maps: v_z bins over the loosest v_z cut (Vz12)
  static constexpr float KFlatEtaBinWidth = 0.1f; // flattening maps: eta bins over |eta| < cfgCutEta
  static constexpr int KMinTracks = 2;            // an event is used with at least this many selected tracks
  // azimuthal harmonics n = 1 ... KNHarm (index ih = n - 1) of the pair maps. C_TA = (C_T + 2 C_A)/3 = c_0 + sum_n beta_n c_n
  // uses n = 1, 5, 7 (beta_n = 0 for every n divisible by 2 or 3); the others are kept for the region-ratio cross-check
  static constexpr int KNHarm = 7;
  static constexpr int KNHarmComp = 4;      // per harmonic: {Re, Im} of sum w pT e^{in phi} and of sum w e^{in phi}
  static constexpr int KNQMeanNchBins = 40; // coarse N_ch axis of the recentering offsets (acceptance effects, weakly N_ch dependent)
  static constexpr int KNbinsEtaRes = 100;
  static constexpr int KNbinsEtaFine = 20;
  static constexpr float KEtaFineMax = 1.f;
  // occupancy QA axis
  static constexpr int KNbinsOccQA = 150;
  static constexpr float KOccQAMax = 15000.f;

  // Forward detectors: FT0 channels 0-95 are A side, 96-207 C side; FV0-A has 48 cells.
  static constexpr int KNChFT0A = 96;
  static constexpr int KNChFT0 = 208;
  static constexpr int KNChFV0 = 48;
  static constexpr int KNFwdMax = 32; // detector totals + eta sub-bins

  enum ECentralityEstimator {
    kCentFT0C = 1,
    kCentFT0M = 2,
    kCentFDDM = 3,
    kCentFV0A = 4
  };
  enum SystemType {
    kPbPb = 1,
    kNeNe = 2,
    kOO = 3,
    kpp = 4
  };
  enum EITSLayerCut {
    kITSLayerAuto = -1, // nominal: pp kIsGoodITSLayer0123, other systems kIsGoodITSLayersAll
    kITSLayerNone = 0,
    kITSLayer3 = 1,
    kITSLayer0123 = 2,
    kITSLayersAll = 3
  };
  enum EFwdDet {
    kFT0A = 0,
    kFT0C,
    kFV0A,
    kNFwdDet
  };
  // Histogram level: DATA uses level 0 only; MC fills truth, reco and efficiency-corrected reco.
  enum ELevel {
    kGen = 0,
    kReco,
    kRecoEffCorr,
    kNLevels
  };
  // Last axis of the multi-dimensional objects.
  enum EMeanObs { // Prof_Mean_Nch_etabin_obs
    kMeanPt = 0,
    kMeanN,
    kNMeanObs
  };
  enum EFlucObs { // Prof_Obs_Nch_etabin_obs
    kObsN = 0,    // N(eta), efficiency-corrected
    kObsMeanPt,   // [pT](eta)
    kObsC2,       // c2 within the bin
    kObsC3,       // c3 within the bin
    kObsC2Sub,    // <d[pT]_A d[pT]_C>, mirror pair, at the A bin
    kObsC3Sub,    // c2_A <d[pT]>_C at A (AAB) and c2_C <d[pT]>_A at C (ABB), mirror pair
    kNFlucObs
  };
  enum EEffCat {         // efficiency maps h3_* (centrality, pT, eta)
    kEffAllPrim = 0,     // charged primaries of the MC collision
    kEffRecoMatchedPrim, // reco tracks of primaries of the same MC collision, at the MC pT and eta
    kEffAllReco,
    kEffRecoSec,       // secondaries of the same MC collision
    kEffRecoOtherColl, // particles of another MC collision (pile-up, wrong association)
    kEffRecoFake,      // reco tracks without MC label
    kNEffCat
  };
  inline static const std::array<std::string, kNEffCat> effMapName = {
    "h3_AllPrimary", "h3_RecoMatchedToPrimary", "h3_AllReco", "h3_RecoUnMatchedToPrimary_Secondary",
    "h3_RecoUnMatchedToPrimary_OtherCollision", "h3_RecoUnMatchedToPrimary_Fake"};
  enum ETrackOrigin { // MCQA/Hist3D_Nch_pT_origin
    kOriginPrimary = 0,
    kOriginSecondary,
    kOriginOtherColl,
    kOriginNoLabel,
    kNOrigin
  };
  enum EFlatType { // hFlatMaps
    kFlatRaw = 0,  // flattening passes: filled with cfgEff off
    kFlatEffWtd,   // (1 - fake) / eff (Base, QA of the mean and fluctuation passes)
    kFlatWtd,      // all weights of the pass (flattening passes: filled with cfgEff on)
    kNFlatType
  };
  // Event cut flow (hEvtCount, x axis); the last two bins count selected events only
  enum EEvtCut {
    kEvAll = 0,
    kEvSel8,
    kEvVtxZ, // |z_vtx| below the loosest cut of the active variations
    kEvGoodZvtx,
    kEvTFBorder,
    kEvITSROFBorder,
    kEvVertexITSTPC,
    kEvVtxZVar, // |z_vtx| cut of the variation
    kEvSameBunch,
    kEvTimeRange,
    kEvITSLayer,
    kEvAddPileup,
    kEvVariationCut,
    kEvCent,           // valid centrality, 0 <= cent < cfgCentMax (estimator of the variation)
    kEvMinTracks,      // at least KMinTracks selected tracks
    kEvInfoPrevRof,    // selected events passing kNoHighMultCollInPrevRof
    kEvInfoOccUnknown, // selected events with occupancy < 0 (time-frame border)
    kNEvCut
  };
  // Track cut flow (hTrkCount, x axis)
  enum ETrkCut {
    kTrkAll = 0,
    kTrkSign,
    kTrkHasColl,
    kTrkPVContrib,
    kTrkPtEta,
    kTrkGlobal, // global-track flags other than the varied cuts (KTrkFlagsFixed)
    kTrkITS,
    kTrkITSChi2,
    kTrkCrossedRows,
    kTrkCrossedRowsFindable,
    kTrkTPC,
    kTrkTPCChi2,
    kTrkDCAxy,
    kTrkDCAz,
    kTrkVariationCut,
    kTrkWeight,           // valid efficiency (and flattening) weight: used
    kTrkInfoGlobalDiffer, // Base: explicit nominal selection of the varied global-track cuts != isGlobalTrack() (must stay 0)
    kNTrkCut
  };

  // Cut QA (processCutQA): each quantity the Base selection cuts on, before and after it.
  enum ECutQAStage {
    kQABefore = 0, // events: all collisions; tracks: all tracks of the selected events
    kQAAfter,      // Base-selected events / tracks
    kNQAStage
  };
  enum ECutQAEvt1D {
    kQAVtxZ = 0,
    kQACent,
    kQAOccupancy,
    kNQAEvt1D
  };
  enum ECutQAEvt2D {
    kQANchNPV = 0,
    kQANchCent,
    kNQAEvt2D
  };
  enum ECutQATrk1D {
    kQAPt = 0,
    kQAEta,
    kQAItsNCls,
    kQAItsChi2,
    kQATpcNClsFound,
    kQATpcCrossedRows,
    kQATpcCrossedRowsOverFindable,
    kQATpcChi2,
    kNQATrk1D
  };
  enum ECutQATrk2D {
    kQADcaXYPt = 0,
    kQADcaZPt,
    kNQATrk2D
  };

  // Systematic variations (nominal: tighter | looser), each booked on the 1% centrality axis only. Base is the
  // nominal measurement. The cut values are the K* constants below; only the occupancy limits are configurable.
  // Tracks: the filter keeps the global-track flags (track-selection itsMatching = 1, dcaSetup = 0) except those of
  // the varied global-track cuts (KTrkFlagsFixed); these are applied per variation, with the global-track values in
  // the nominal: crossed rows >= 70, crossed rows / findable >= 0.8, itsChi2NCl <= 36, tpcChi2NCl <= 4,
  // |DCAxy| <= 0.0105 + 0.0350 / pT^1.1 cm (7 sigma), |DCAz| <= 2 cm. The nominal selection is therefore the global
  // track of before, plus the cuts of this task (kTrkInfoGlobalDiffer counts Base tracks where it is not).
  // Track-cut variations (own efficiency and flattening maps):
  //   Chi2TPC2 | Chi2TPC          : tpcChi2NCl < 2 | < 3 (nominal cfgCutTpcChi2NCl = 2.5)
  //   NCrossed80, NCrossed90 | NCrossed60 : tpcNClsCrossedRows >= 80, >= 90 | >= 60 (nominal 70)
  //   NTPC | NTPC60               : tpcNClsFound >= 80 | >= 60 (nominal cfgTPCcluster = 70)
  //   CrFind09 | CrFind07         : crossed rows / findable >= 0.9 | >= 0.7 (nominal 0.8)
  //   DCAz1 | DCAz3               : |DCAz| < 1 | < 3 cm (nominal 2 cm)
  //   DCAxy5 | DCAxy10            : |DCAxy| <= 5/7 | 10/7 of the 7 sigma cut (5 sigma | 10 sigma)
  //   ITSChi2Max25 | ITSChi2Max49 : itsChi2NCl <= 25 | <= 49 (nominal 36)
  //   NITS6 | NITS                : itsNCls >= 6 | >= 4 (nominal cfgITScluster = 5)
  // Event-level and weight variations:
  //   Cent      : FT0M instead of the nominal estimator (cfgCentralityChoice, FT0C); Base efficiency, own flattening
  //               map (binned in FT0M)
  //   ITSLayer  : ITS good-layer requirement one step looser (All -> 0123, 0123 -> Layer3); own maps
  //   Pileup | Pileup6 : n-sigma pile-up bands 4 sigma plus kNoCollInRofStandard | 6 sigma (nominal 5 sigma; the
  //               bands apply in the mean and fluctuation passes); Pileup own maps, Pileup6 the Base maps (no band
  //               in the map passes, so its maps would equal the Base ones)
  //   Vz | Vz12 : |z_vtx| < 8 | < 12 cm (nominal cfgVtxZCut = 10 cm); Base efficiency; Vz the Base flattening map,
  //               Vz12 its own (the map v_z axis covers +-12 cm)
  //   Occupancy : 0 <= trackOccupancyInTimeRange < cfgSystOccMax* of the system (tighter side only); own maps
  //   EffpTDep | EffpTDepUp : efficiency scaled by -10% | +10% at 0.2 GeV/c (KEffVarPtAnchor), linearly to 0 at
  //               10 GeV/c; Base maps
  //   Flat      : no flattening weights (DATA and MC): the Base selection with the efficiency weights only
  // Every variation keeps events with a valid centrality 0 <= cent < cfgCentMax in its own estimator (Cent: FT0M).
  enum ESystType {
    kSystBase = 0,
    kSystCent,
    kSystChi2TPC2,
    kSystChi2TPC,
    kSystNCrossed80,
    kSystNCrossed90,
    kSystNCrossed60,
    kSystNTPC,
    kSystNTPC60,
    kSystCrFind09,
    kSystCrFind07,
    kSystDCAz1,
    kSystDCAz3,
    kSystDCAxy5,
    kSystDCAxy10,
    kSystITSChi2Max25,
    kSystITSChi2Max49,
    kSystNITS6,
    kSystNITS,
    kSystITSLayer,
    kSystPileup,
    kSystPileup6,
    kSystVz,
    kSystVz12,
    kSystOccupancy,
    kSystEffPtDep,
    kSystEffPtDepUp,
    kSystFlat,
    kNSyst
  };
  inline static const std::array<std::string, kNSyst> systName = {
    "Base", "systCent", "systChi2TPC2", "systChi2TPC", "systNCrossed80", "systNCrossed90",
    "systNCrossed60", "systNTPC", "systNTPC60", "systCrFind09", "systCrFind07", "systDCAz1",
    "systDCAz3", "systDCAxy5", "systDCAxy10", "systITSChi2Max25", "systITSChi2Max49", "systNITS6",
    "systNITS", "systITSLayer", "systPileup", "systPileup6", "systVz", "systVz12",
    "systOccupancy", "systEffpTDep", "systEffpTDepUp", "systFlat"};
  static constexpr uint32_t KAllSystMask = (1u << kNSyst) - 1; // 28 bits: fits the int cfgSystMask
  static constexpr int KNSystPerRegistry = 6;                  // variations 1..27 over 5 registries (1-6, 7-12, 13-18, 19-24, 25-27)
  // Global-track flags kept by the track filter: all but those of the global-track cuts applied per variation
  static constexpr o2::aod::track::TrackSelectionFlags::flagtype KTrkFlagsFixed =
    o2::aod::track::TrackSelectionFlags::kGlobalTrack &
    ~(o2::aod::track::TrackSelectionFlags::kTPCCrossedRows | o2::aod::track::TrackSelectionFlags::kTPCCrossedRowsOverNCls |
      o2::aod::track::TrackSelectionFlags::kTPCChi2NDF | o2::aod::track::TrackSelectionFlags::kITSChi2NDF |
      o2::aod::track::TrackSelectionFlags::kDCAxy | o2::aod::track::TrackSelectionFlags::kDCAz);
  // Global-track values of the varied cuts (Common/Core/TrackSelectionDefaults.cxx, Run 3, dcaSetup = 0)
  static constexpr int KGlobalCrossedRows = 70;
  static constexpr float KGlobalCrossedRowsFindable = 0.8f;
  static constexpr float KGlobalTpcChi2 = 4.f;
  static constexpr float KGlobalItsChi2 = 36.f;
  static constexpr float KDcaXyP0 = 0.0105f; // |DCAxy| <= KDcaXyP0 + KDcaXyP1 / pT^KDcaXyPow (cm), 7 sigma
  static constexpr float KDcaXyP1 = 0.0350f;
  static constexpr float KDcaXyPow = 1.1f;
  static constexpr float KGlobalDcaZ = 2.f;
  // Cut of each variation (fixed; the occupancy limits are configurables, cfgSystOccMax*).
  static constexpr int KSystCentralityChoice = 2;           // Cent: FT0M
  static constexpr float KSystChi2TPC2 = 2.f;               // Chi2TPC2: tpcChi2NCl < 2 (nominal 2.5)
  static constexpr float KSystChi2TPC = 3.f;                // Chi2TPC: tpcChi2NCl < 3
  static constexpr int KSystCrossedRows80 = 80;             // NCrossed80: tpcNClsCrossedRows >= 80 (nominal 70)
  static constexpr int KSystCrossedRows90 = 90;             // NCrossed90: >= 90
  static constexpr int KSystCrossedRows60 = 60;             // NCrossed60: >= 60
  static constexpr int KSystTPCcluster = 80;                // NTPC: tpcNClsFound >= 80 (nominal 70)
  static constexpr int KSystTPCcluster60 = 60;              // NTPC60: >= 60
  static constexpr float KSystCrossedRowsFindable09 = 0.9f; // CrFind09: crossed rows / findable >= 0.9 (nominal 0.8)
  static constexpr float KSystCrossedRowsFindable07 = 0.7f; // CrFind07: >= 0.7
  static constexpr float KSystDcaZ1 = 1.f;                  // DCAz1: |DCAz| < 1 cm (nominal 2 cm)
  static constexpr float KSystDcaZ3 = 3.f;                  // DCAz3: |DCAz| < 3 cm
  static constexpr float KSystDcaXyScale5 = 5.f / 7.f;      // DCAxy5: 5 sigma instead of the global-track 7 sigma
  static constexpr float KSystDcaXyScale10 = 10.f / 7.f;    // DCAxy10: 10 sigma
  static constexpr float KSystITSChi2Max25 = 25.f;          // ITSChi2Max25: itsChi2NCl <= 25 (nominal 36)
  static constexpr float KSystITSChi2Max49 = 49.f;          // ITSChi2Max49: itsChi2NCl <= 49
  static constexpr int KSystITScluster6 = 6;                // NITS6: itsNCls >= 6 (nominal 5)
  static constexpr int KSystITScluster4 = 4;                // NITS: itsNCls >= 4
  static constexpr float KEffVarPercent = 10.f;             // EffpTDep | EffpTDepUp: efficiency scaled by -/+ 10% at KEffVarPtAnchor
  static constexpr float KEffVarPtAnchor = 0.2f;            // full variation at 0.2 GeV/c (lowest observable range edge)
  static constexpr float KEffVarPtZero = 10.f;              // variation falls linearly to 0 at 10 GeV/c
  static constexpr float KSystVtxZCut = 8.f;                // Vz: |z_vtx| < 8 cm (nominal 10 cm)
  static constexpr float KSystVtxZCutLoose = 12.f;          // Vz12: |z_vtx| < 12 cm
  static constexpr float KSystPupnSigStep = 1.f;            // Pileup | Pileup6: n-sigma bands narrower | wider by 1
  static constexpr double KMinBandEntries = 50.;            // n-sigma band bins with fewer flattening-pass events apply no band cut

  // Output folder of a variation (Base keeps the top level).
  static std::string systPrefix(int v) { return v == kSystBase ? std::string{} : systName[v] + "/"; }
  // Suffix appended to every CCDB object path of a variation.
  static std::string systSuffix(int v) { return v == kSystBase ? std::string{} : "_" + systName[v]; }
  // Variation whose efficiency map v uses: the Base map for Cent, Pileup6, Vz, Vz12, EffpTDep, EffpTDepUp (scaled
  // when applied) and Flat; its own for the others (track cuts, ITSLayer, Pileup, Occupancy).
  static constexpr int effSource(int v)
  {
    const bool base = v == kSystCent || v == kSystPileup6 || v == kSystVz || v == kSystVz12 || v == kSystEffPtDep || v == kSystEffPtDepUp || v == kSystFlat;
    return base ? static_cast<int>(kSystBase) : v;
  }
  // Variation whose flattening map v uses: none (-1) for Flat, the Base map for Pileup6, Vz, EffpTDep and
  // EffpTDepUp, its own for the others (Cent: binned in its own estimator; Vz12: events outside the Base v_z range).
  static constexpr int flatSource(int v)
  {
    if (v == kSystFlat) {
      return -1;
    }
    const bool base = v == kSystPileup6 || v == kSystVz || v == kSystEffPtDep || v == kSystEffPtDepUp;
    return base ? static_cast<int>(kSystBase) : v;
  }

  static constexpr float KinvalidCentrality = -1.0f;

  // Observable eta binning, filled at init(): index 0 = full-range reference bin.
  std::vector<float> etaLw;
  std::vector<float> etaUp;
  int nEta = 9; // active eta-bin count (set in init())
  // Observable pT ranges (set in init()). Profiles with an eta-bin index axis carry the range as
  // blocks of that axis, index ipt * (nEta + 1) + ieta (etaIdx); the (eta, eta) maps of
  // range ipt > 0 are separate profiles with the suffix _pt<ipt>.
  struct {
    int n = 1; // number of ranges
    std::array<float, KNPtMax> lo{};
    std::array<float, KNPtMax> hi{};
  } ptRange;
  int etaIdx(int ipt, int ieta) const { return ipt * (nEta + 1) + ieta; }
  uint32_t ptRangeMask(float pt) const
  {
    uint32_t m = 0;
    for (int ipt = 0; ipt < ptRange.n; ++ipt) {
      if (pt > ptRange.lo[ipt] && pt <= ptRange.hi[ipt]) {
        SETBIT(m, ipt);
      }
    }
    return m;
  }
  static std::string ptSuffix(int ipt) { return ipt == 0 ? std::string{} : "_pt" + std::to_string(ipt); }
  struct {
    int n = 0;       // active bootstrap samples (set in init())
    bool on = false; // bootstrap active for this run (base data fluc only)
    int axis = 0;    // EXAxis of the replicas
    int perReg = 1;  // replicas per registry (set in init())
  } bootstrap;

  // Variations filled by each pass (set in init()): maskEff in the MC efficiency pass,
  // maskFlat in the flattening passes, maskAll in the mean and fluctuation passes.
  uint32_t maskAll = 1;
  uint32_t maskEff = 1;
  uint32_t maskFlat = 1;
  int itsLayerNom = kITSLayersAll;
  int itsLayerVar = kITSLayer0123;
  int occupancyMax = 0;     // Occupancy variation cut of this system
  float pupNSigma = 5.f;    // width of the n-sigma pile-up bands of this system
  float vzMaxActive = 10.f; // loosest |z_vtx| cut of the active variations (set in init())
  int nchWidth = 10;        // N_ch bin width of the observables of this system

  // Forward bins: 0-2 detector totals (FT0A, FT0C, FV0A), then the eta sub-bins of each detector.
  int nFwd = kNFwdDet;
  std::array<std::vector<float>, kNFwdDet> fwdEdges;
  std::array<int, kNFwdDet> fwdOffset{};
  std::vector<std::string> fwdLabels;

  // --- configurables -----------------------------------------------------------
  // Event selection (nominal)
  struct : ConfigurableGroup {
    Configurable<float> cfgVtxZCut{"cfgVtxZCut", 10.f, "|z_{vtx}| acceptance (cm)"};
    Configurable<int> cfgCentralityChoice{"cfgCentralityChoice", 1, "Which centrality estimator? 1-->FT0C, 2-->FT0M, 3-->FDDM, 4-->FV0A"};
    Configurable<float> cfgCentMax{"cfgCentMax", 90.f, "Events with centrality below this value (%) are kept, in the estimator of each variation (Cent: FT0M)"};
    Configurable<bool> cfgIsGoodZvtxFT0VsPV{"cfgIsGoodZvtxFT0VsPV", true, "Good Vertexing cut"};
    Configurable<bool> cfgEvSelNoTimeFrameBorder{"cfgEvSelNoTimeFrameBorder", true, "kNoTimeFrameBorder"};
    Configurable<bool> cfgEvSelNoITSROFrameBorder{"cfgEvSelNoITSROFrameBorder", true, "kNoITSROFrameBorder"};
    Configurable<bool> cfgEvSelIsVertexITSTPC{"cfgEvSelIsVertexITSTPC", true, "kIsVertexITSTPC"};
    Configurable<bool> cfgEvSelNoSameBunchPileup{"cfgEvSelNoSameBunchPileup", true, "Pileup removal: kNoSameBunchPileup"};
    Configurable<bool> cfgEvSelNoCollInTimeRangeStd{"cfgEvSelNoCollInTimeRangeStd", true, "Pileup removal: kNoCollInTimeRangeStandard"};
    Configurable<int> cfgITSLayerCut{"cfgITSLayerCut", -1, "ITS good-layer cut: -1 auto (pp 0123, else All), 0 none, 1 Layer3, 2 Layer0123, 3 LayersAll"};
  } cfgEvSel;

  // Pile-up cuts on the correlations of N_ch (global tracks) with N_PV and centrality.
  // The flattening passes (MC and DATA) fill Hist2D_globalTracks_cent and Hist2D_globalTracks_PVTracks;
  // the mean +- n sigma bands of N_ch from these maps are then applied in the mean and fluctuation passes.
  struct : ConfigurableGroup {
    Configurable<float> cfgPupnSigPbPb{"cfgPupnSigPbPb", 5.f, "Width of the n-sigma bands (number of RMS), PbPb"};
    Configurable<float> cfgPupnSigOO{"cfgPupnSigOO", 5.f, "Width of the n-sigma bands (number of RMS), OO and NeNe"};
    Configurable<float> cfgPupnSigPP{"cfgPupnSigPP", 5.f, "Width of the n-sigma bands (number of RMS), pp"};
    Configurable<bool> cfgApplySigPupCut{"cfgApplySigPupCut", true, "Mean/Fluc: n-sigma band of N_ch versus centrality"};
    Configurable<bool> cfgApplySigPupCutPV{"cfgApplySigPupCutPV", true, "Mean/Fluc: n-sigma band of N_ch versus N_PV"};
  } cfgPileup;

  // Track selection (nominal), on top of the global-track cuts (see the variation comment block)
  Configurable<float> cfgCutEta{"cfgCutEta", 0.8f, "|eta| cut of the reco tracks and of the observable eta bins (MC: all levels); the efficiency-pass truth particles are kept to |eta| < 1, the edge of the efficiency maps"};
  Configurable<float> cfgEtaBinWidth{"cfgEtaBinWidth", 0.1f, "Width of each narrow observable eta bin (eta units), MC and DATA, over |eta| < cfgCutEta; the width must divide cfgCutEta. Use the same value in the mean and fluctuation passes."};
  Configurable<float> cfgCutTracKDcaMaxZ{"cfgCutTracKDcaMaxZ", 2.0f, "Maximum |DCAz| (cm)"};
  Configurable<int> cfgITScluster{"cfgITScluster", 5, "Nominal: itsNCls >= value"};
  Configurable<int> cfgTPCcluster{"cfgTPCcluster", 70, "Nominal: tpcNClsFound >= value"};
  Configurable<float> cfgCutTpcChi2NCl{"cfgCutTpcChi2NCl", 2.5f, "Nominal: tpcChi2NCl < value"};
  Configurable<int> cfgTPCnCrossedRows{"cfgTPCnCrossedRows", 70, "Minimum Number of TPC crossed-rows"};

  // Systematic variations (names stay flat in the JSON)
  struct : ConfigurableGroup {
    Configurable<int> cfgSystMask{"cfgSystMask", static_cast<int>(KAllSystMask), "Bitmask of active variations, bit i = ESystType i: 0 Base (always on in the efficiency and flattening passes; may be off in mean/fluctuation split groups, the bootstrap needs it), 1 Cent, 2 Chi2TPC2, 3 Chi2TPC, 4 NCrossed80, 5 NCrossed90, 6 NCrossed60, 7 NTPC, 8 NTPC60, 9 CrFind09, 10 CrFind07, 11 DCAz1, 12 DCAz3, 13 DCAxy5, 14 DCAxy10, 15 ITSChi2Max25, 16 ITSChi2Max49, 17 NITS6, 18 NITS, 19 ITSLayer, 20 Pileup, 21 Pileup6, 22 Vz, 23 Vz12, 24 Occupancy, 25 EffpTDep, 26 EffpTDepUp, 27 Flat"};
    Configurable<bool> cfgSystHarm{"cfgSystHarm", false, "Fluc: c_n (n = 2-7) and d_n (n = 1-7) maps for every active variation and every pT range (else Base only); detector systematics of c_2, c_3 (the bootstrap replicas have c_1-c_7, d_1-d_7)"};
    Configurable<int> cfgSystOccMaxPbPb{"cfgSystOccMaxPbPb", 2000, "Occupancy: maximum trackOccupancyInTimeRange, PbPb"};
    Configurable<int> cfgSystOccMaxOO{"cfgSystOccMaxOO", 1000, "Occupancy: maximum trackOccupancyInTimeRange, OO and NeNe"};
    Configurable<int> cfgSystOccMaxPP{"cfgSystOccMaxPP", 500, "Occupancy: maximum trackOccupancyInTimeRange, pp"};
  } cfgSyst;

  // N_ch axes. Largest N_ch (global tracks) seen: PbPb 3809.5 (data, 817150) and 3619.5 (MC), OO 389.5, pp 72
  struct : ConfigurableGroup {
    Configurable<int> cfgNchPbMax{"cfgNchPbMax", 4000, "Max N_ch (global tracks) and N_PV of the axes, PbPb"};
    Configurable<int> cfgNchOMax{"cfgNchOMax", 400, "Max N_ch (global tracks) and N_PV of the axes, OO and NeNe"};
    Configurable<int> cfgNchPPMax{"cfgNchPPMax", 100, "Max N_ch (global tracks) and N_PV of the axes, pp"};
    Configurable<int> cfgNchBinWidthPbPb{"cfgNchBinWidthPbPb", 2, "N_ch bin width (tracks) of the observables, PbPb; Mean and Fluc passes must use the same value"};
    Configurable<int> cfgNchBinWidthOO{"cfgNchBinWidthOO", 1, "N_ch bin width (tracks) of the observables, OO and NeNe"};
    Configurable<int> cfgNchBinWidthPP{"cfgNchBinWidthPP", 1, "N_ch bin width (tracks) of the observables, pp"};
    Configurable<int> cfgBootNchBinWidthPbPb{"cfgBootNchBinWidthPbPb", 40, "N_ch bin width of the N_ch-axis bootstrap replicas, PbPb: an integer multiple of cfgNchBinWidthPbPb"};
    Configurable<int> cfgBootNchBinWidthOO{"cfgBootNchBinWidthOO", 5, "N_ch bin width of the N_ch-axis bootstrap replicas, OO and NeNe: an integer multiple of cfgNchBinWidthOO"};
    Configurable<int> cfgBootNchBinWidthPP{"cfgBootNchBinWidthPP", 1, "N_ch bin width of the N_ch-axis bootstrap replicas, pp: an integer multiple of cfgNchBinWidthPP"};
  } cfgNch;

  Configurable<int> cfgSys{"cfgSys", 1, "Which collision system? 1-->PbPb, 2-->NeNe, 3-->OO, 4-->pp"};
  Configurable<int> cfgNBootstrap{"cfgNBootstrap", 20, "Number of Poisson bootstrap samples (Base, DataFluc only); at most 24 with three pT ranges, cfgAziTA and cfgFwd (59 profiles per replica, 8 per registry)"};
  Configurable<int> cfgBootstrapAxis{"cfgBootstrapAxis", 2, "x axis of the bootstrap replicas: 0 none, 1 N_ch (mean of the same N_ch bin), 2 centrality in 1% bins (mean of the same centrality bin)"};
  Configurable<int> cfgBootstrapFirst{"cfgBootstrapFirst", 0, "Index of the first replica in the object names (_sample<cfgBootstrapFirst + s>), so that replica jobs merge without name clashes; with a fixed cfgBootstrapSeed the Poisson stream is seeded with cfgBootstrapSeed + cfgBootstrapFirst, so wagons with different values are independent"};
  Configurable<bool> cfgReplicasOnly{"cfgReplicasOnly", false, "DataFluc: Base selection and the bootstrap replicas only (no Base or variation profiles, no QA maps; the counters are kept)"};
  Configurable<bool> cfgCentAxis{"cfgCentAxis", true, "Fluc: Base observables also versus centrality (1% bins), with the mean of the same centrality bin (the variations are on the centrality axis only; the mean pass books the centrality means always)"};
  Configurable<int> cfgBootstrapSeed{"cfgBootstrapSeed", 0, "TRandom3 seed for bootstrap (0 = machine-random per job)"};

  Configurable<bool> cfgFlat{"cfgFlat", false, "Whether to use flattening weights"};
  Configurable<bool> cfgEff{"cfgEff", false, "Whether to use Efficiency weights"};
  Configurable<bool> cfgAziTA{"cfgAziTA", true, "Mean: recentering offsets <q_n>, <o_n>; Fluc: C_TA map (transverse + away-side azimuthal regions, momentum-weighted harmonics n = 1, 5, 7) and dipole map c_1; Base: c_n and pair-density d_n maps, n = 1-7"};

  // Forward multiplicity (FT0A, FT0C, FV0A amplitudes) correlated with mid-rapidity [pT] and N
  struct : ConfigurableGroup {
    Configurable<bool> cfgFwd{"cfgFwd", true, "Mean/Fluc: forward amplitudes and their covariance with [pT](eta) and N(eta)"};
    Configurable<bool> cfgFwdGainEq{"cfgFwdGainEq", true, "DATA: apply the FT0/FV0 gain equalisation from cfgGainEqPath"};
    Configurable<std::string> cfgGainEqPath{"cfgGainEqPath", "Analysis/EventPlane/GainEq", "CCDB path of the FT0/FV0 gain equalisation (+ /FT0, /FV0); central objects per run for LHC23zzh Pb-Pb and 2025 O-O/Ne-Ne"};
    Configurable<bool> cfgFwdVzCorr{"cfgFwdVzCorr", true, "Channel eta relative to the primary vertex (else to z = 0)"};
    Configurable<std::vector<float>> cfgFwdEtaEdgesFT0A{"cfgFwdEtaEdgesFT0A", {3.5f, 4.2f, 4.9f}, "FT0A eta sub-bin edges"};
    Configurable<std::vector<float>> cfgFwdEtaEdgesFT0C{"cfgFwdEtaEdgesFT0C", {-3.3f, -2.7f, -2.1f}, "FT0C eta sub-bin edges"};
    Configurable<std::vector<float>> cfgFwdEtaEdgesFV0A{"cfgFwdEtaEdgesFV0A", {2.2f, 2.7f, 3.2f, 3.9f, 4.5f, 5.1f}, "FV0A eta sub-bin edges"};
  } cfgFwdOpt;

  Configurable<std::string> cfgCCDBurl{"cfgCCDBurl", "https://alice-ccdb.cern.ch", "ccdb url"};
  Configurable<std::string> cfgCCDBUserPath{"cfgCCDBUserPath", "/Users/s/somadutt", "Base CCDB path"};

  // --- axes --------------------------------------------------------------------
  AxisSpec centAxis1Per{100, 0.0, 100.0, "Centrality (%)"};                                            // also the centrality x axis of the means and observables
  AxisSpec multQAAxis{1, 0., 1., "Nch", "Nch"};                                                        // QA (N_PV correlations)
  AxisSpec nchAxisQMean{1, 0., 1., "N_{ch}"};                                                          // recentering offsets, KNQMeanNchBins over the N_ch range
  AxisSpec nchAxisObs{1, 0., 1., "N_{ch}"};                                                            // every observable (bins of nchWidth)
  AxisSpec nchAxisBoot{1, 0., 1., "N_{ch}"};                                                           // N_ch-axis bootstrap replicas (cfgBootNchBinWidth*)
  AxisSpec centAxisEff{{0., 5., 10., 20., 30., 40., 50., 60., 70., 80., 90., 100.}, "Centrality (%)"}; // efficiency maps

  // Flattening maps: (centrality, v_z, sign, pT, eta, phi); v_z and eta are built in init() from cfgVtxZCut and cfgCutEta
  AxisSpec centAxisFlat{KNbinsCentFlat, 0., 90., "centrality (%)"};
  AxisSpec vzFlatAxis{1, 0., 1., "v_{z} (cm)"};
  AxisSpec chgAxis{2, -2., 2.}; // flattening maps: charge -1, +1
  // One fixed pT axis for every weight map (efficiency, fake, secondary, other-collision, flattening) and the
  // pT weight QA. The map passes fill [KPtMin, KPtMax], so the 0-0.15 bin stays empty by construction.
  static constexpr std::array<double, 22> KPtMapEdges = {0., 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1., 1.2, 1.4, 1.6, 1.8, 2., 2.5, 3., 3.5, 4., 5., 7., 10.};
  static std::vector<double> effPtEdges() { return {KPtMapEdges.begin(), KPtMapEdges.end()}; }
  // flattening maps: a coarser pT axis whose edges are a subset of KPtMapEdges (the phi acceptance varies slowly with pT);
  // the first bin holds 0.15-0.2 GeV/c (the map range starts at KPtMin)
  AxisSpec pTAxis{{0., 0.2, 0.5, 1., 3., 5., 10.}, "p_{T} (GeV/c)"};
  AxisSpec phiAxis{KNbinsPhiFlat, KPhiMin, TwoPI, "#phi"}; // flattening maps

  // flattening maps: KFlatEtaBinWidth bins over |eta| < cfgCutEta (only reco tracks enter; the efficiency maps have
  // their own axis to |eta| = 1 for the truth-reco migration)
  AxisSpec etaFlatAxis{1, 0., 1., "#eta"};

  // etaAxis (physical) and etaBinAxis (integer index) follow the observable
  // binning and are rebuilt in init(). Placeholders here.
  AxisSpec etaAxis{9, -0.9, 0.9, "#eta"};
  AxisSpec etaBinAxis{10, -0.5, 9.5, "#eta bin Number"};
  AxisSpec fwdAxis{kNFwdDet, -0.5, static_cast<double>(kNFwdDet) - 0.5, "forward bin"};

  // --- process switches --------------------------------------------------------
  Configurable<bool> cfgRunGetEff{"cfgRunGetEff", false, "Run MC pass to build efficiency/fake maps"};
  Configurable<bool> cfgRunGetMCFlat{"cfgRunGetMCFlat", false, "Run MC to get flattening weights"};
  Configurable<bool> cfgRunMCMean{"cfgRunMCMean", false, "Run MC mean(pT)"};
  Configurable<bool> cfgRunMCFluc{"cfgRunMCFluc", false, "Run MC fluctuations (C2, subevent)"};

  Configurable<bool> cfgRunGetDataFlat{"cfgRunGetDataFlat", false, "Run data get flattening weights"};
  Configurable<bool> cfgRunDataMean{"cfgRunDataMean", false, "Run DATA mean(pT)"};
  Configurable<bool> cfgRunDataFluc{"cfgRunDataFluc", false, "Run DATA fluctuations (C2, subevent)"};

  Service<ccdb::BasicCCDBManager> ccdb{};
  Service<o2::framework::O2DatabasePDG> pdg{};

  // histos: Base and QA; histosBoot: bootstrap replicas; histosSystA-E: the variations,
  // KNSystPerRegistry per registry (a registry holds at most 512 objects).
  HistogramRegistry histos{"Histos", {}, OutputObjHandlingPolicy::AnalysisObject};
  HistogramRegistry histosBoot{"HistosBoot", {}, OutputObjHandlingPolicy::AnalysisObject};
  HistogramRegistry histosBoot2{"HistosBoot2", {}, OutputObjHandlingPolicy::AnalysisObject};
  HistogramRegistry histosBoot3{"HistosBoot3", {}, OutputObjHandlingPolicy::AnalysisObject};
  HistogramRegistry histosSystA{"HistosSystA", {}, OutputObjHandlingPolicy::AnalysisObject};
  HistogramRegistry histosSystB{"HistosSystB", {}, OutputObjHandlingPolicy::AnalysisObject};
  HistogramRegistry histosSystC{"HistosSystC", {}, OutputObjHandlingPolicy::AnalysisObject};
  HistogramRegistry histosSystD{"HistosSystD", {}, OutputObjHandlingPolicy::AnalysisObject};
  HistogramRegistry histosSystE{"HistosSystE", {}, OutputObjHandlingPolicy::AnalysisObject};

  // registry of bootstrap replica s (bootstrap.perReg replicas each)
  HistogramRegistry& bootReg(int s)
  {
    switch (s / bootstrap.perReg) {
      case 0:
        return histosBoot;
      case 1:
        return histosBoot2;
      default:
        return histosBoot3;
    }
  }

  HistogramRegistry& reg(int v)
  {
    if (v == kSystBase) {
      return histos;
    }
    switch ((v - 1) / KNSystPerRegistry) {
      case 0:
        return histosSystA;
      case 1:
        return histosSystB;
      case 2:
        return histosSystC;
      case 3:
        return histosSystD;
      default:
        return histosSystE;
    }
  }

  TRandom3 rng; // bootstrap Poisson weights

  // x axes of the means and observables: N_ch (bins of nchWidth) and centrality (1% bins). On each axis
  // [pT] - <[pT]>, N - <N> and a - <a> use the mean of the same bin of that axis.
  enum EXAxis {
    kXNch = 0,
    kXCent,
    kNXAxes
  };
  // name or title of a profile on x axis ax: the N_ch one with "_Nch_" -> "_Cent_" and ";N_{ch};" -> ";centrality (%);"
  static std::string onXAxis(std::string str, int ax)
  {
    if (ax != kXCent) {
      return str;
    }
    for (const auto& [from, to] : {std::pair<std::string, std::string>{"_Nch_", "_Cent_"}, {";N_{ch};", ";centrality (%);"}}) {
      const auto pos = str.find(from);
      if (pos != std::string::npos) {
        str.replace(pos, from.size(), to);
      }
    }
    return str;
  }

  // Flattening weights w_phi on the axes of the maps, without under- and overflow cells (a THnF of the same axes
  // would hold 3.4 times as many); cell index ((b_0 n_1 + b_1) n_2 + ...) n_5 + b_5 of the 0-based bins b_i.
  struct FlatWeights {
    std::array<TAxis, KNFlatAxes> axes;
    std::vector<float> w;
    // weight at x, 0 outside the axes (the upper edge itself belongs to the last bin)
    [[nodiscard]] float get(const std::array<double, KNFlatAxes>& x) const
    {
      std::size_t idx = 0;
      for (int i = 0; i < KNFlatAxes; ++i) {
        const int n = axes[i].GetNbins();
        int b = axes[i].FindFixBin(x[i]);
        if (b == n + 1 && x[i] <= axes[i].GetXmax()) {
          b = n;
        }
        if (b < 1 || b > n) {
          return 0.f;
        }
        idx = idx * n + static_cast<std::size_t>(b - 1);
      }
      return w[idx];
    }
  };

  // --- per-variation inputs ----------------------------------------------------
  struct SystInputs {
    // efficiency and fake rate versus (centrality, pT, eta), and integrated over centrality (one
    // centrality bin: used where the cell is empty or not a valid efficiency)
    TH3* hEff = nullptr;
    TH3* hFake = nullptr;
    TH3* hEffPtEta = nullptr;
    TH3* hFakePtEta = nullptr;
    std::shared_ptr<const FlatWeights> hFlat; // flattening weights (shared by the variations with the same map)
    // mean pass, per x axis (EXAxis) and level: <[pT]> and <N> vs (x, eta bin), <a> vs (x, forward bin)
    std::array<std::array<TProfile3D*, kNLevels>, kNXAxes> pmean{};
    std::array<std::array<TProfile2D*, kNLevels>, kNXAxes> pmeanFwd{};
    std::array<TProfile3D*, kNLevels> pqmean{}; // recentering offsets <q_n>, <o_n> vs N_ch on both axes (nullptr: no recentering)
  };
  std::array<SystInputs, kNSyst> inputs{};

  // mean +- n sigma of N_ch per bin of x (centrality or N_PV), from the flattening pass
  struct NSigmaBand {
    std::vector<std::pair<float, float>> meanRms; // per bin of x; rms < 0 for an empty bin
    float xMin = 0.f, xMax = 0.f;
    bool applied = false;
  };
  enum EPileupBand {
    kBandCent = 0,
    kBandPV,
    kNBands
  };
  std::array<NSigmaBand, kNBands> pileupBands{};

  // --- per-variation histograms, filled through pointers (HIST() needs names known at compile time) ---
  struct EffHists {
    std::array<std::shared_ptr<TH3>, kNEffCat> maps{}; // (centrality, pT, eta), one per EEffCat
  };
  struct FlatHists {
    std::shared_ptr<THnSparse> maps; // flattening passes: (centrality, v_z, sign, pT, eta, phi, EFlatType)
    std::shared_ptr<THnSparse> qa;   // Base, mean and fluctuation passes: (sign, pT, eta, phi, EFlatType)
  };
  struct MeanHists {
    std::array<std::shared_ptr<TProfile3D>, kNXAxes> mean{};    // per EXAxis: (x, eta bin, EMeanObs)
    std::array<std::shared_ptr<TProfile2D>, kNXAxes> fwdMean{}; // per EXAxis: (x, forward bin): <a>
    std::shared_ptr<TProfile3D> qMean;                          // (N_ch, eta bin, 4 (n - 1) + {Re q_n, Im q_n, Re o_n, Im o_n}): recentering offsets
  };
  struct FlucHists {
    std::shared_ptr<TProfile3D> obs;                        // (N_ch, eta bin, EFlucObs)
    std::shared_ptr<TProfile3D> c2Sub2D;                    // (N_ch, eta_A, eta_C)
    std::shared_ptr<TProfile3D> cNN2D;                      // (N_ch, eta_A, eta_C): <dN_A dN_C>, diagonal without the self-pair term
    std::shared_ptr<TProfile3D> c2TA2D;                     // (N_ch, eta_A, eta_C): C_TA = c_0 + sum_n beta_n c_n, n = 1, 5, 7
    std::shared_ptr<TProfile3D> c1Sub2D;                    // (N_ch, eta_A, eta_C): momentum-weighted dipole c_1
    std::shared_ptr<TProfile3D> c3Sub2D;                    // (N_ch, eta_A pair, eta_C single)
    std::array<std::shared_ptr<TProfile3D>, KNHarm> cn2D{}; // Base (all with cfgSystHarm; n <= KNHarmBoot in the replicas), n >= 2: momentum-weighted c_n (n = 1 is c1Sub2D)
    std::array<std::shared_ptr<TProfile3D>, KNHarm> dn2D{}; // Base (all with cfgSystHarm; all in the replicas): pair-density harmonics d_n = <cos n dphi> of the pairs
    std::shared_ptr<TProfile2D> fwdVar;                     // (N_ch, forward bin): <da^2>
    std::shared_ptr<TProfile3D> covFwdPt;                   // (N_ch, eta bin, forward bin): <d[pT] da>
    std::shared_ptr<TProfile3D> covFwdN;                    // (N_ch, eta bin, forward bin): <dN da>
    std::shared_ptr<TProfile3D> covFwdFwd;                  // (N_ch, forward bin i, forward bin j): <da_i da_j>
  };
  struct {
    std::shared_ptr<TH2> evtCount;                         // (EEvtCut, variation)
    std::shared_ptr<TH2> trkCount;                         // (ETrkCut, variation)
    std::array<std::shared_ptr<TH1>, kNSyst> evtCount1D{}; // EEvtCut, one per variation
    std::array<std::shared_ptr<TH1>, kNSyst> trkCount1D{}; // ETrkCut, one per variation
    std::array<std::array<std::shared_ptr<TH1>, kNQAStage>, kNQAEvt1D> qaEvt1D{};
    std::array<std::array<std::shared_ptr<TH2>, kNQAStage>, kNQAEvt2D> qaEvt2D{};
    std::array<std::array<std::shared_ptr<TH1>, kNQAStage>, kNQATrk1D> qaTrk1D{};
    std::array<std::array<std::shared_ptr<TH2>, kNQAStage>, kNQATrk2D> qaTrk2D{};
    std::array<std::shared_ptr<TH2>, kNSyst> nchCent{}; // (centrality, N_ch) per variation
    std::array<EffHists, kNSyst> eff{};
    std::array<FlatHists, kNSyst> flat{};
    std::array<std::array<MeanHists, kNLevels>, kNSyst> mean{}; // all pT ranges (eta-bin index axis)
    // per pT range: the index-axis profiles are shared with range 0, the maps are separate
    // and per EXAxis (the profiles above show N_ch as x; on the centrality axis it is the centrality)
    std::array<std::array<std::array<std::array<FlucHists, KNPtMax>, kNLevels>, kNSyst>, kNXAxes> fluc{};
    std::array<std::array<FlucHists, KNPtMax>, KMaxBoot> boot{};
    std::shared_ptr<TProfile> fwdEta;   // amplitude-weighted eta per forward bin
    std::shared_ptr<TH3> mcTrackOrigin; // (N_ch, pT, ETrackOrigin) of the Base tracks
  } hists;

  // --- forward detector calibration (per run) ----------------------------------
  struct {
    o2::ft0::Geometry ft0Det;
    o2::fv0::Geometry* fv0Det = nullptr;
    int run = -1;
    std::array<std::array<float, 3>, KNChFT0> posFT0{};
    std::array<std::array<float, 3>, KNChFV0> posFV0{};
    std::array<float, KNChFT0> gainFT0{};
    std::array<float, KNChFV0> gainFV0{};
  } fwdCalib;

  // --- per-event work arrays ---------------------------------------------------
  // Power sums S_{m,k} = sum w^k pT^m per eta bin.
  struct PowerSums {
    std::array<std::array<std::array<double, KIntK>, KIntM>, KNEtaMax> pmwk{};
    std::array<std::array<double, KIntK>, KNEtaMax> wk{};
    // per eta bin and harmonic n = ih + 1: {sum w pT cos(n phi), sum w pT sin(n phi), sum w cos(n phi), sum w sin(n phi)}
    std::array<std::array<std::array<double, KNHarmComp>, KNHarm>, KNEtaMax> harm{};
    void reset()
    {
      harm = {};
      pmwk = {};
      wk = {};
    }
    void add(int ieta, double pt, double w)
    {
      double wPow = 1.;
      for (int k = 0; k < KIntK; ++k) {
        double ptPow = 1.;
        for (int m = 0; m < KIntM; ++m) {
          pmwk[ieta][m][k] += wPow * ptPow;
          ptPow *= pt;
        }
        wk[ieta][k] += wPow;
        wPow *= w;
      }
    }
    // cs = {cos(phi), sin(phi), cos(2 phi), sin(2 phi), ...}
    void addHarm(int ieta, double pt, double w, const std::array<double, 2 * KNHarm>& cs)
    {
      for (int ih = 0; ih < KNHarm; ++ih) {
        auto& q = harm[ieta][ih];
        q[0] += w * pt * cs[2 * ih];
        q[1] += w * pt * cs[2 * ih + 1];
        q[2] += w * cs[2 * ih];
        q[3] += w * cs[2 * ih + 1];
      }
    }
  };
  // beta_n = 2/3 [<cos n dphi>_T + 2 <cos n dphi>_A], <cos n dphi>_T = 3 [sin(2n pi/3) - sin(n pi/3)]/(n pi),
  // <cos n dphi>_A = 3 [sin(n pi) - sin(2n pi/3)]/(n pi): beta_1 = -2 sqrt(3)/pi, beta_5 = +0.221, beta_7 = -0.158, 0 for n = 2, 3, 4, 6
  std::array<double, KNHarm> betaTA = [] {
    std::array<double, KNHarm> b{};
    for (int ih = 0; ih < KNHarm; ++ih) {
      // double-precision pi (o2::constants::math::PI is a float): beta_n for n = 2, 3, 4, 6 then comes out of the formula at
      // ~1e-16. Whether these harmonics cancel in data (pair density not flat in dphi) is checked with the c_n and d_n maps.
      const double pi = std::acos(-1.);
      const double n = ih + 1;
      const double cT = 3. * (std::sin(2. * n * pi / 3.) - std::sin(n * pi / 3.)) / (n * pi);
      const double cA = 3. * (std::sin(n * pi) - std::sin(2. * n * pi / 3.)) / (n * pi);
      b[ih] = 2. / 3. * (cT + 2. * cA);
    }
    return b;
  }();
  // recentering offsets: per event and eta bin, q_n = sum w e^{in phi} / W and o_n = sum w pT e^{in phi} / W,
  // filled at the eta-bin index y = etaIdx(ipt, ieta)
  static void fillQMean(const std::shared_ptr<TProfile3D>& h, const PowerSums& s, int ieta, int y, float nCh)
  {
    const double wSum = s.wk[ieta][1];
    if (!h || wSum <= KFloatEpsilon) {
      return;
    }
    for (int ih = 0; ih < KNHarm; ++ih) {
      const auto& q = s.harm[ieta][ih];
      h->Fill(nCh, y, KNHarmComp * ih, q[2] / wSum);
      h->Fill(nCh, y, KNHarmComp * ih + 1, q[3] / wSum);
      h->Fill(nCh, y, KNHarmComp * ih + 2, q[0] / wSum);
      h->Fill(nCh, y, KNHarmComp * ih + 3, q[1] / wSum);
    }
  }
  static std::array<double, 2 * KNHarm> harmTerms(float phi)
  {
    std::array<double, 2 * KNHarm> cs{};
    for (int ih = 0; ih < KNHarm; ++ih) {
      cs[2 * ih] = std::cos((ih + 1) * phi);
      cs[2 * ih + 1] = std::sin((ih + 1) * phi);
    }
    return cs;
  }
  // power sums per (variation, level, pT range)
  using PtSums = std::array<PowerSums, KNPtMax>;
  std::array<std::array<PtSums, kNLevels>, kNSyst> sums{};
  void resetSums(int v)
  {
    for (int l = 0; l < kNLevels; ++l) {
      for (int ipt = 0; ipt < ptRange.n; ++ipt) {
        sums[v][l][ipt].reset();
      }
    }
  }
  // one track (or particle) into the sums of every pT range in ptMask
  void addTrack(PtSums& s, uint32_t ptMask, int ieta, double pt, double w, const std::array<double, 2 * KNHarm>& cs)
  {
    for (int ipt = 0; ipt < ptRange.n; ++ipt) {
      if (TESTBIT(ptMask, ipt)) {
        s[ipt].add(ieta, pt, w);
        if (cfgAziTA) {
          s[ipt].addHarm(ieta, pt, w, cs);
        }
      }
    }
  }
  // track cut flow of the current event, added to hTrkCount once per event
  std::array<std::array<double, kNTrkCut>, kNSyst> trkCounts{};

  struct FwdSignal {
    std::array<double, KNFwdMax> ampl{}; // amplitude (data, MC reco) or number of particles (MC truth)
    std::array<bool, KNFwdMax> valid{};  // detector read out in this event
  };

  struct EventSelection {
    uint32_t mask = 0;
    std::array<float, kNSyst> cent{};
    int occupancy = -1;
  };

  // Per-event observables of one (variation, level).
  struct EventObs {
    float nCh = 0.f;
    std::array<double, KNEtaMax> nW{}, nW2{}, mean{}, c2{}, c3{}, p1kBar{}, dN{};
    // per eta bin and harmonic, recentred and weighted back to the full vectors: momentum-weighted
    // Q_n = W [(o_n - <o_n>) - <[pT]> (q_n - <q_n>)] and unweighted B_n = W (q_n - <q_n>), with q_n = sum w e^{in phi} / W,
    // o_n = sum w pT e^{in phi} / W, W = sum w; selfTA = sum_i w_i^2 (pT_i - <[pT]>)^2. Valid only when <[pT]> exists.
    std::array<std::array<std::array<double, 2>, KNHarm>, KNEtaMax> qTA{};
    std::array<std::array<std::array<double, 2>, KNHarm>, KNEtaMax> bTA{};
    std::array<double, KNEtaMax> selfTA{};
    std::array<bool, KNEtaMax> qTAValid{};
    std::array<double, KNFwdMax> fwd{}, dFwd{};
    std::array<bool, KNFwdMax> fwdValid{};
  };

  // ===========================================================================
  // Selection helpers
  // ===========================================================================
  template <typename T>
  static bool passItsLayerCut(int cut, const T& col)
  {
    switch (cut) {
      case kITSLayer3:
        return col.selection_bit(o2::aod::evsel::kIsGoodITSLayer3);
      case kITSLayer0123:
        return col.selection_bit(o2::aod::evsel::kIsGoodITSLayer0123);
      case kITSLayersAll:
        return col.selection_bit(o2::aod::evsel::kIsGoodITSLayersAll);
      default:
        return true;
    }
  }

  // N_ch within mean +- nSigma RMS at x (events outside the x range of the band are rejected,
  // empty bins of the band accept every event).
  static bool insideBand(const NSigmaBand& band, float x, float nCh, float nSigma)
  {
    const auto& mr = band.meanRms;
    int bin = 1 + static_cast<int>((x - band.xMin) / (band.xMax - band.xMin) * (mr.size() - 2));
    if (bin < 1 || bin >= static_cast<int>(mr.size() - 1)) {
      return false;
    }
    if (mr[bin].second < 0.f) {
      return true;
    }
    return std::abs(nCh - mr[bin].first) <= nSigma * mr[bin].second;
  }

  // n-sigma bands of width nSigma.
  bool isPassAddPileup(float multPV, int trksize, float cent, float nSigma)
  {
    if (pileupBands[kBandCent].applied && !insideBand(pileupBands[kBandCent], cent, trksize, nSigma)) {
      return false;
    }
    if (pileupBands[kBandPV].applied && !insideBand(pileupBands[kBandPV], multPV, trksize, nSigma)) {
      return false;
    }
    return true;
  }

  // One event at cut-flow stage s of variation v: hEvtCountSyst and that variation's hEvtCount.
  void countEvent(int s, int v)
  {
    hists.evtCount->Fill(s, v);
    if (hists.evtCount1D[v]) {
      hists.evtCount1D[v]->Fill(s);
    }
  }

  // N_ch: the global tracks of the event (the track filter also keeps tracks that pass only the loose variations)
  template <typename TT>
  static int countGlobalTracks(const TT& tracks)
  {
    int n = 0;
    for (const auto& trk : tracks) {
      if (trk.isGlobalTrack()) {
        ++n;
      }
    }
    return n;
  }

  // Event selection of all active variations: returns the variations the event passes and its
  // centrality for each of them. The cuts common to all variations come first. The event cut
  // flow of every active variation is filled unless count is false (cut QA).
  template <typename T, typename TT>
  EventSelection isEventSelected(const T& col, const TT& tracks, int nCh, uint32_t active, bool count = true)
  {
    EventSelection ev;
    auto countAll = [&](int s) {
      for (int v = 0; v < kNSyst && count; ++v) {
        if (TESTBIT(active, v)) {
          countEvent(s, v);
        }
      }
    };
    countAll(kEvAll);
    if (!col.sel8()) {
      return ev;
    }
    countAll(kEvSel8);
    if (!(std::abs(col.posZ()) < vzMaxActive)) {
      return ev;
    }
    countAll(kEvVtxZ);
    if (cfgEvSel.cfgIsGoodZvtxFT0VsPV && !col.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV)) {
      return ev;
    }
    countAll(kEvGoodZvtx);
    if (cfgEvSel.cfgEvSelNoTimeFrameBorder && !col.selection_bit(o2::aod::evsel::kNoTimeFrameBorder)) {
      return ev;
    }
    countAll(kEvTFBorder);
    if (cfgEvSel.cfgEvSelNoITSROFrameBorder && !col.selection_bit(o2::aod::evsel::kNoITSROFrameBorder)) {
      return ev;
    }
    countAll(kEvITSROFBorder);
    if (cfgEvSel.cfgEvSelIsVertexITSTPC && !col.selection_bit(o2::aod::evsel::kIsVertexITSTPC)) {
      return ev;
    }
    countAll(kEvVertexITSTPC);

    const float centBase = getCentrality(col, cfgEvSel.cfgCentralityChoice);
    ev.cent[kSystBase] = centBase; // the track weights use the Base centrality, also when Base itself is off
    const float multPV = col.multNTracksPV();
    ev.occupancy = col.trackOccupancyInTimeRange();
    const bool passAddPileup = isPassAddPileup(multPV, nCh, centBase, pupNSigma);
    const bool passAddPileupTight = isPassAddPileup(multPV, nCh, centBase, pupNSigma - KSystPupnSigStep);
    const bool passAddPileupLoose = isPassAddPileup(multPV, nCh, centBase, pupNSigma + KSystPupnSigStep);
    // selected tracks of every variation (|eta| <= cfgCutEta, KPtMin <= pT <= KPtMax and the track cuts of the
    // variation): the event is used with at least KMinTracks. The counting stops once every variation has them.
    std::array<int, kNSyst> nTrk{};
    uint32_t pending = active;
    for (const auto& trk : tracks) {
      if (pending == 0) {
        break;
      }
      const uint32_t m = isTrackSelected(trk, pending, false);
      for (int v = 0; v < kNSyst; ++v) {
        if (TESTBIT(m, v) && ++nTrk[v] >= KMinTracks) {
          CLRBIT(pending, v);
        }
      }
    }

    for (int v = 0; v < kNSyst; ++v) {
      if (!TESTBIT(active, v)) {
        continue;
      }
      auto countOne = [&](int s) {
        if (count) {
          countEvent(s, v);
        }
      };
      const float cent = (v == kSystCent) ? getCentrality(col, KSystCentralityChoice) : centBase;
      ev.cent[v] = cent;
      float vzMax = cfgEvSel.cfgVtxZCut.value;
      if (v == kSystVz) {
        vzMax = KSystVtxZCut;
      } else if (v == kSystVz12) {
        vzMax = KSystVtxZCutLoose;
      }
      if (!(std::abs(col.posZ()) < vzMax)) {
        continue;
      }
      countOne(kEvVtxZVar);
      if (cfgEvSel.cfgEvSelNoSameBunchPileup && !col.selection_bit(o2::aod::evsel::kNoSameBunchPileup)) {
        continue;
      }
      countOne(kEvSameBunch);
      if (cfgEvSel.cfgEvSelNoCollInTimeRangeStd && !col.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStandard)) {
        continue;
      }
      countOne(kEvTimeRange);
      if (!passItsLayerCut(v == kSystITSLayer ? itsLayerVar : itsLayerNom, col)) {
        continue;
      }
      countOne(kEvITSLayer);
      bool passPileupBand = passAddPileup;
      if (v == kSystPileup) {
        passPileupBand = passAddPileupTight;
      } else if (v == kSystPileup6) {
        passPileupBand = passAddPileupLoose;
      }
      if (!passPileupBand) {
        continue;
      }
      countOne(kEvAddPileup);
      // the cut of the event-selection variations
      if (v == kSystPileup && !col.selection_bit(o2::aod::evsel::kNoCollInRofStandard)) {
        continue;
      }
      if (v == kSystOccupancy && (ev.occupancy < 0 || ev.occupancy >= occupancyMax)) {
        continue;
      }
      countOne(kEvVariationCut);
      if (!std::isfinite(cent) || cent < 0.f || cent >= cfgEvSel.cfgCentMax) { // also rejects an invalid centrality (not finite or < 0)
        continue;
      }
      countOne(kEvCent);
      if (nTrk[v] < KMinTracks) {
        continue;
      }
      countOne(kEvMinTracks);
      SETBIT(ev.mask, v);
      if (col.selection_bit(o2::aod::evsel::kNoHighMultCollInPrevRof)) {
        countOne(kEvInfoPrevRof);
      }
      if (ev.occupancy < 0) {
        countOne(kEvInfoOccUnknown);
      }
    }
    return ev;
  }

  // Track selection of all variations the event passed (evMask): returns the variations the
  // track passes. The cuts common to all variations come first. The cut flow is collected in
  // trkCounts (unless count is false: cut QA) and added to the track counters by flushTrackCounts().
  template <typename T>
  uint32_t isTrackSelected(const T& trk, uint32_t evMask, bool count = true)
  {
    const double inc = count ? 1. : 0.;
    auto countAll = [&](int s) {
      for (int v = 0; v < kNSyst; ++v) {
        if (TESTBIT(evMask, v)) {
          trkCounts[v][s] += inc;
        }
      }
    };
    countAll(kTrkAll);
    if (trk.sign() == 0) {
      return 0;
    }
    countAll(kTrkSign);
    if (!trk.has_collision()) {
      return 0;
    }
    countAll(kTrkHasColl);
    if (!trk.isPVContributor()) {
      return 0;
    }
    countAll(kTrkPVContrib);
    if (trk.pt() < KPtMin || trk.pt() > KPtMax || std::abs(trk.eta()) > cfgCutEta) {
      return 0;
    }
    countAll(kTrkPtEta);
    if (!o2::aod::track::TrackSelectionFlags::checkFlag(trk.trackCutFlag(), KTrkFlagsFixed)) {
      return 0;
    }
    countAll(kTrkGlobal);
    const float absDcaXY = std::abs(trk.dcaXY());
    const float absDcaZ = std::abs(trk.dcaZ());
    const float maxDcaXY = KDcaXyP0 + KDcaXyP1 / std::pow(trk.pt(), KDcaXyPow); // global track, 7 sigma
    // Base: the explicit nominal values of the varied global-track cuts must reproduce isGlobalTrack()
    if (TESTBIT(evMask, kSystBase)) {
      const bool explicitGlobal = trk.tpcNClsCrossedRows() >= KGlobalCrossedRows && trk.tpcCrossedRowsOverFindableCls() >= KGlobalCrossedRowsFindable &&
                                  trk.tpcChi2NCl() <= KGlobalTpcChi2 && trk.itsChi2NCl() <= KGlobalItsChi2 && absDcaXY <= maxDcaXY && absDcaZ <= KGlobalDcaZ;
      if (explicitGlobal != trk.isGlobalTrack()) {
        trkCounts[kSystBase][kTrkInfoGlobalDiffer] += inc;
      }
    }

    uint32_t mask = 0;
    for (int v = 0; v < kNSyst; ++v) {
      if (!TESTBIT(evMask, v)) {
        continue;
      }
      int minItsCls = cfgITScluster.value;
      if (v == kSystNITS6) {
        minItsCls = KSystITScluster6;
      } else if (v == kSystNITS) {
        minItsCls = KSystITScluster4;
      }
      if (!(trk.itsNCls() >= minItsCls)) {
        continue;
      }
      trkCounts[v][kTrkITS] += inc;
      float maxItsChi2 = KGlobalItsChi2;
      if (v == kSystITSChi2Max25) {
        maxItsChi2 = KSystITSChi2Max25;
      } else if (v == kSystITSChi2Max49) {
        maxItsChi2 = KSystITSChi2Max49;
      }
      if (!(trk.itsChi2NCl() <= maxItsChi2)) {
        continue;
      }
      trkCounts[v][kTrkITSChi2] += inc;
      int minCrossedRows = std::max(KGlobalCrossedRows, cfgTPCnCrossedRows.value);
      if (v == kSystNCrossed80) {
        minCrossedRows = KSystCrossedRows80;
      } else if (v == kSystNCrossed90) {
        minCrossedRows = KSystCrossedRows90;
      } else if (v == kSystNCrossed60) {
        minCrossedRows = KSystCrossedRows60;
      }
      if (!(trk.tpcNClsCrossedRows() >= minCrossedRows)) {
        continue;
      }
      trkCounts[v][kTrkCrossedRows] += inc;
      float minFindable = KGlobalCrossedRowsFindable;
      if (v == kSystCrFind09) {
        minFindable = KSystCrossedRowsFindable09;
      } else if (v == kSystCrFind07) {
        minFindable = KSystCrossedRowsFindable07;
      }
      if (!(trk.tpcCrossedRowsOverFindableCls() >= minFindable)) {
        continue;
      }
      trkCounts[v][kTrkCrossedRowsFindable] += inc;
      int minTpcCls = cfgTPCcluster.value;
      if (v == kSystNTPC60) {
        minTpcCls = KSystTPCcluster60;
      } else if (v == kSystNTPC) {
        minTpcCls = KSystTPCcluster;
      }
      if (!(trk.tpcNClsFound() >= minTpcCls)) {
        continue;
      }
      trkCounts[v][kTrkTPC] += inc;
      float maxTpcChi2 = cfgCutTpcChi2NCl.value;
      if (v == kSystChi2TPC2) {
        maxTpcChi2 = KSystChi2TPC2;
      } else if (v == kSystChi2TPC) {
        maxTpcChi2 = KSystChi2TPC;
      }
      if (!(trk.tpcChi2NCl() <= KGlobalTpcChi2 && trk.tpcChi2NCl() < maxTpcChi2)) {
        continue;
      }
      trkCounts[v][kTrkTPCChi2] += inc;
      float dcaXYLimit = maxDcaXY;
      if (v == kSystDCAxy5) {
        dcaXYLimit = KSystDcaXyScale5 * maxDcaXY;
      } else if (v == kSystDCAxy10) {
        dcaXYLimit = KSystDcaXyScale10 * maxDcaXY;
      }
      if (!(absDcaXY <= dcaXYLimit)) {
        continue;
      }
      trkCounts[v][kTrkDCAxy] += inc;
      bool passDcaZ = absDcaZ <= KGlobalDcaZ && absDcaZ < cfgCutTracKDcaMaxZ.value;
      if (v == kSystDCAz1) {
        passDcaZ = absDcaZ < KSystDcaZ1;
      } else if (v == kSystDCAz3) {
        passDcaZ = absDcaZ < KSystDcaZ3;
      }
      if (!passDcaZ) {
        continue;
      }
      trkCounts[v][kTrkDCAz] += inc;
      trkCounts[v][kTrkVariationCut] += inc;
      SETBIT(mask, v);
    }
    return mask;
  }

  // Adds the track cut flow of the event to hTrkCountSyst and hTrkCount.
  void flushTrackCounts()
  {
    for (int v = 0; v < kNSyst; ++v) {
      for (int s = 0; s < kNTrkCut; ++s) {
        if (trkCounts[v][s] > 0.) {
          hists.trkCount->Fill(s, v, trkCounts[v][s]);
          if (hists.trkCount1D[v]) {
            hists.trkCount1D[v]->Fill(s, trkCounts[v][s]);
          }
          trkCounts[v][s] = 0.;
        }
      }
    }
  }

  // Charged primary in the observable acceptance (event vertex cuts are applied to the reco collision).
  template <typename T>
  bool isParticleSelected(const T& particle)
  {
    auto* pd = pdg->GetParticle(particle.pdgCode());
    if (!pd) {
      return false;
    }
    if (std::abs(pd->Charge()) == 0) {
      return false;
    }
    // truth particles out to the edge of the efficiency maps (|eta| < KEtaFineMax = 1), so that tracks migrating
    // across |eta| = cfgCutEta between truth and reco stay inside them; the observable bins end at cfgCutEta
    if (particle.pt() < KPtMin || particle.pt() > KPtMax || std::abs(particle.eta()) >= KEtaFineMax) {
      return false;
    }
    return true;
  }

  // Origin of a reco MC track (ETrackOrigin) with respect to the MC collision of coll.
  template <typename T, typename C>
  int trackOrigin(const T& track, const C& coll) const
  {
    if (!track.has_mcParticle()) {
      return kOriginNoLabel;
    }
    const auto& particle = track.mcParticle();
    if (particle.mcCollisionId() != coll.mcCollisionId()) {
      return kOriginOtherColl;
    }
    return particle.isPhysicalPrimary() ? kOriginPrimary : kOriginSecondary;
  }

  float getCentrality(const auto& col, int choice) const
  {
    if (choice == kCentFT0C) {
      return col.centFT0C();
    }
    if (choice == kCentFT0M) {
      return col.centFT0M();
    }
    if (choice == kCentFDDM) {
      return col.centFDDM();
    }
    if (choice == kCentFV0A) {
      return col.centFV0A();
    }
    return KinvalidCentrality;
  }

  // Observable eta bins containing eta: the full-range bin 0 and one narrow bin.
  int etaBinsOf(float eta, std::array<int, 2>& bins) const
  {
    int n = 0;
    for (int ieta = 0; ieta < nEta && n < static_cast<int>(bins.size()); ++ieta) {
      if (eta > etaLw[ieta] && eta <= etaUp[ieta]) {
        bins[n++] = ieta;
      }
    }
    return n;
  }

  // ===========================================================================
  // Corrections
  // ===========================================================================
  // Inclusive efficiency/fake lookup (no species dependence).
  static float getEfficiency(const TH3* h, float cent, float pt, float eta, bool isEff)
  {
    const float invalid = std::numeric_limits<float>::quiet_NaN();
    if (!h || !std::isfinite(cent) || !std::isfinite(pt) || !std::isfinite(eta)) {
      return invalid;
    }
    int ibx = h->GetXaxis()->FindFixBin(cent);
    // Reject centrality underflow, clamp overflow.
    if (ibx < 1) {
      return invalid;
    }
    ibx = std::min(ibx, h->GetNbinsX());
    int iby = h->GetYaxis()->FindFixBin(pt);
    int ibz = h->GetZaxis()->FindFixBin(eta);
    // Do not extrapolate in pT or eta.
    if (iby < 1 || iby > h->GetNbinsY() || ibz < 1 || ibz > h->GetNbinsZ()) {
      return invalid;
    }
    const double val = h->GetBinContent(ibx, iby, ibz);
    const double err = h->GetBinError(ibx, iby, ibz);
    // A bin without a positive error is not a valid measurement, except a fake rate of 0
    // (no fake track in the bin), which has no error.
    if (!std::isfinite(val) || !std::isfinite(err) || (err <= 0.0 && (isEff || val != 0.0))) {
      return invalid;
    }
    // Physical-domain checks.
    if (val < 0.0 || val > 1.0 || (isEff && val == 0.0)) {
      return invalid;
    }
    return static_cast<float>(val);
  }

  // Nominal efficiency and fake rate of the map of variation v (no variation factor).
  bool getValidEffFake(int v, float cent, float pt, float eta, float& eff, float& fake)
  {
    if (!cfgEff) {
      eff = 1.f;
      fake = 0.f;
      return true;
    }
    const auto& in = inputs[v];
    auto valid = [&]() { return std::isfinite(eff) && std::isfinite(fake) && eff > KFloatEpsilon && eff <= 1.f && fake >= 0.f && fake < 1.f; };
    eff = getEfficiency(in.hEff, cent, pt, eta, true);
    fake = getEfficiency(in.hFake, cent, pt, eta, false);
    if (valid()) {
      return true;
    }
    // empty or statistically invalid cell, or no valid centrality: the map integrated over centrality
    const float centAll = in.hEffPtEta ? in.hEffPtEta->GetXaxis()->GetBinCenter(1) : 0.f;
    eff = getEfficiency(in.hEffPtEta, centAll, pt, eta, true);
    fake = getEfficiency(in.hFakePtEta, centAll, pt, eta, false);
    return valid();
  }

  float efficiencyVariationFactor(int v, float pt)
  {
    if (v == kSystEffPtDep || v == kSystEffPtDepUp) {
      // Linear in pT: full variation at KEffVarPtAnchor, none at KEffVarPtZero; EffpTDep lowers, EffpTDepUp raises it.
      const float shape = std::clamp((KEffVarPtZero - pt) / (KEffVarPtZero - KEffVarPtAnchor), 0.f, 1.f);
      const float sign = v == kSystEffPtDep ? -1.f : 1.f;
      return 1.f + 0.01f * sign * KEffVarPercent * shape;
    }
    return 1.f;
  }

  // Flattening weight of a track; cent is the centrality of the map's variation. Above 90% it is put into the last
  // centrality bin (as for the efficiency); without a valid centrality (not finite or < 0) the track gets no
  // flattening weight (1).
  static float getFlatteningWeight(const FlatWeights* h, float cent, float vz, float chg, float pt, float eta, float phi)
  {
    if (!h) {
      return 0.f;
    }
    if (!(cent >= 0.f)) {
      return 1.f;
    }
    return h->get({std::min(cent, KFlatCentMax), vz, chg, pt, eta, phi});
  }

  // Weight w = w_flat (1 - fake) / eff of the track for every variation in mask; a map shared
  // by several variations is looked up once. Returns the variations with a usable weight and
  // the Base efficiency, fake rate and flattening weight for the QA profiles.
  // cent: the centrality of every variation; the efficiency uses the Base one, each flattening map that of its variation.
  uint32_t getTrackWeights(uint32_t mask, const std::array<float, kNSyst>& cent, float vz, float sign, float pt, float eta, float phi, bool useFlat,
                           std::array<float, kNSyst>& weights, float& effBase, float& fakeBase, float& flatBase)
  {
    std::array<int8_t, kNSyst> effDone{};
    std::array<float, kNSyst> effS{}, fakeS{}, flatS{};
    std::array<bool, kNSyst> flatDone{};
    uint32_t weightMask = 0;
    effBase = std::numeric_limits<float>::quiet_NaN();
    fakeBase = std::numeric_limits<float>::quiet_NaN();
    flatBase = 1.f;
    for (int v = 0; v < kNSyst; ++v) {
      if (!TESTBIT(mask, v)) {
        continue;
      }
      const int es = effSource(v);
      if (effDone[es] == 0) {
        effDone[es] = getValidEffFake(es, cent[kSystBase], pt, eta, effS[es], fakeS[es]) ? 1 : -1;
      }
      if (effDone[es] < 0) {
        continue;
      }
      const float eff = effS[es] * efficiencyVariationFactor(v, pt);
      if (!(eff > KFloatEpsilon)) {
        continue;
      }
      float flat = 1.f;
      const int fs = flatSource(v);
      if (useFlat && cfgFlat && fs >= 0) {
        if (!flatDone[fs]) {
          flatS[fs] = getFlatteningWeight(inputs[fs].hFlat.get(), cent[fs], vz, sign, pt, eta, phi);
          flatDone[fs] = true;
        }
        flat = flatS[fs];
      }
      const float weight = flat * (1.0f - fakeS[es]) / eff;
      if (!std::isfinite(weight) || weight <= 0.f) {
        continue;
      }
      weights[v] = weight;
      SETBIT(weightMask, v);
      trkCounts[v][kTrkWeight] += 1.;
      if (v == kSystBase) {
        effBase = eff;
        fakeBase = fakeS[es];
        flatBase = flat;
      }
    }
    return weightMask;
  }

  // Per-event two- and three-particle pT correlators (standard method) from the
  // power sums, following arXiv:2112.03397, Eqs. 2-3.
  struct C2C3Result {
    double c2 = std::numeric_limits<double>::quiet_NaN();
    double c3 = std::numeric_limits<double>::quiet_NaN();
  };

  template <int M, int K>
  C2C3Result calculateC2C3FromSums(const std::array<std::array<double, K>, M>& sumpmwk, const std::array<double, K>& sumwk, float referenceMeanPt) const
  {
    C2C3Result r;
    const double s1 = sumwk[1];
    if (s1 <= 0.) {
      return r;
    }
    const double refpt = referenceMeanPt;
    const double p11 = sumpmwk[1][1] / s1;
    const double p1Bar1 = p11 - refpt;

    // --- c2: needs >=2 particles (D2 = 1 - tau1 > eps) ---
    const double tau1 = sumwk[2] / (s1 * s1);
    const double denom2 = 1. - tau1;
    if (denom2 > KFloatEpsilon) {
      const double p12 = sumpmwk[1][2] / sumwk[2];
      const double p22 = sumpmwk[2][2] / sumwk[2];
      const double p2Bar2 = p22 - 2.0 * p12 * refpt + refpt * refpt;
      r.c2 = (p1Bar1 * p1Bar1 - tau1 * p2Bar2) / denom2;
    }

    // --- c3: needs >=3 particles (D3 = 1 - 3 tau1 + 2 tau2 > eps) ---
    const double tau2 = sumwk[3] / (s1 * s1 * s1);
    const double denom3 = 1. - 3.0 * tau1 + 2.0 * tau2;
    if (denom3 > KFloatEpsilon) {
      const double p12 = sumpmwk[1][2] / sumwk[2];
      const double p22 = sumpmwk[2][2] / sumwk[2];
      const double p13 = sumpmwk[1][3] / sumwk[3];
      const double p23 = sumpmwk[2][3] / sumwk[3];
      const double p33 = sumpmwk[3][3] / sumwk[3];
      const double p2Bar2 = p22 - 2.0 * p12 * refpt + refpt * refpt;
      const double p3Bar3 = p33 - 3.0 * p23 * refpt + 3.0 * p13 * refpt * refpt - refpt * refpt * refpt;
      r.c3 = (p1Bar1 * p1Bar1 * p1Bar1 - 3.0 * tau1 * p2Bar2 * p1Bar1 + 2.0 * tau2 * p3Bar3) / denom3;
    }
    return r;
  }

  // ===========================================================================
  // Forward detectors
  // ===========================================================================
  // Eta sub-bin of detector det containing eta, -1 outside its edges.
  int fwdSubBin(int det, float eta) const
  {
    const auto& e = fwdEdges[det];
    if (e.size() < KMinEdges || eta < e.front() || eta >= e.back()) {
      return -1;
    }
    const int i = static_cast<int>(std::upper_bound(e.begin(), e.end(), eta) - e.begin()) - 1;
    return fwdOffset[det] + i;
  }

  void addFwd(int det, float eta, float ampl, FwdSignal& fwd)
  {
    fwd.ampl[det] += ampl;
    const int sub = fwdSubBin(det, eta);
    if (sub >= 0) {
      fwd.ampl[sub] += ampl;
    }
    if (hists.fwdEta) {
      hists.fwdEta->Fill(det, eta, ampl);
      if (sub >= 0) {
        hists.fwdEta->Fill(sub, eta, ampl);
      }
    }
  }

  void markFwdValid(int det, FwdSignal& fwd) const
  {
    fwd.valid[det] = true;
    for (int i = 0; i + 1 < static_cast<int>(fwdEdges[det].size()); ++i) {
      fwd.valid[fwdOffset[det] + i] = true;
    }
  }

  float channelEta(const std::array<float, 3>& p, float vz)
  {
    const float r = std::hypot(p[0], p[1]);
    const float dz = p[2] - (cfgFwdOpt.cfgFwdVzCorr ? vz : 0.f);
    return r > 0.f ? std::asinh(dz / r) : std::numeric_limits<float>::quiet_NaN();
  }

  // Channel positions with the FT0/FV0 alignment (as in PWGCF/flowDecorrelation) and the
  // gain equalisation, loaded at each new run.
  template <typename B>
  void loadFwdCalib(const B& bc, bool applyGain)
  {
    if (bc.runNumber() == fwdCalib.run) {
      return;
    }
    fwdCalib.run = bc.runNumber();
    const uint64_t ts = bc.timestamp();

    auto* alFT0 = ccdb->getForTimeStamp<std::vector<o2::detectors::AlignParam>>("FT0/Calib/Align", ts);
    auto* alFV0 = ccdb->getForTimeStamp<std::vector<o2::detectors::AlignParam>>("FV0/Calib/Align", ts);
    if (!alFT0 || alFT0->size() < KNAlignHalves || !alFV0 || alFV0->size() < KNAlignHalves) {
      LOGF(fatal, "Could not load FT0/FV0 alignment (FT0/Calib/Align, FV0/Calib/Align) for timestamp %llu", ts);
      return;
    }

    // offsetFT0[0]: FT0A, offsetFT0[1]: FT0C
    fwdCalib.ft0Det.calculateChannelCenter();
    for (int ch = 0; ch < KNChFT0; ++ch) {
      const int side = ch < KNChFT0A ? 0 : 1;
      const auto c = fwdCalib.ft0Det.getChannelCenter(ch);
      float z = c.Z() + (*alFT0)[side].getZ();
      if (ch >= KNChFT0A) {
        z = -z;
      }
      fwdCalib.posFT0[ch] = {static_cast<float>(c.X() + (*alFT0)[side].getX()), static_cast<float>(c.Y() + (*alFT0)[side].getY()), z};
    }
    // offsetFV0[0]: left half, offsetFV0[1]: right half
    static constexpr std::array<int, 24> KCellsInLeft = {0, 1, 2, 3, 8, 9, 10, 11, 16, 17, 18, 19, 24, 25, 26, 27, 32, 40, 33, 41, 34, 42, 35, 43};
    for (int ch = 0; ch < KNChFV0; ++ch) {
      const bool left = std::find(KCellsInLeft.begin(), KCellsInLeft.end(), ch) != KCellsInLeft.end();
      const auto& off = (*alFV0)[left ? 0 : 1];
      const auto c = fwdCalib.fv0Det->getReadoutCenter(ch);
      fwdCalib.posFV0[ch] = {static_cast<float>(c.x + off.getX()), static_cast<float>(c.y + off.getY()), static_cast<float>(c.z + off.getZ())};
    }

    fwdCalib.gainFT0.fill(1.f);
    fwdCalib.gainFV0.fill(1.f);
    if (applyGain && cfgFwdOpt.cfgFwdGainEq) {
      auto* gFT0 = ccdb->getForTimeStamp<std::vector<float>>(cfgFwdOpt.cfgGainEqPath.value + "/FT0", ts);
      auto* gFV0 = ccdb->getForTimeStamp<std::vector<float>>(cfgFwdOpt.cfgGainEqPath.value + "/FV0", ts);
      if (gFT0 && gFT0->size() >= static_cast<size_t>(KNChFT0)) {
        std::copy_n(gFT0->begin(), KNChFT0, fwdCalib.gainFT0.begin());
      } else {
        LOGF(warning, "No FT0 gain equalisation at %s/FT0 for run %d: unit gains", cfgFwdOpt.cfgGainEqPath.value.c_str(), fwdCalib.run);
      }
      if (gFV0 && gFV0->size() >= static_cast<size_t>(KNChFV0)) {
        std::copy_n(gFV0->begin(), KNChFV0, fwdCalib.gainFV0.begin());
      } else {
        LOGF(warning, "No FV0 gain equalisation at %s/FV0 for run %d: unit gains", cfgFwdOpt.cfgGainEqPath.value.c_str(), fwdCalib.run);
      }
    }
    LOGF(info, "Forward-detector calibration loaded for run %d", fwdCalib.run);
  }

  // Gain-equalised amplitudes of FT0A, FT0C and FV0A, totals and eta sub-bins.
  template <typename C>
  void computeFwdReco(const C& col, float vz, FwdSignal& fwd)
  {
    fwd = {};
    auto corr = [](float a, float g) { return g > 0.f ? a / g : a; };
    if (col.has_foundFT0()) {
      const auto& ft0 = col.foundFT0();
      markFwdValid(kFT0A, fwd);
      markFwdValid(kFT0C, fwd);
      for (std::size_t i = 0; i < ft0.channelA().size(); ++i) {
        const int id = ft0.channelA()[i];
        if (id < 0 || id >= KNChFT0A) {
          continue;
        }
        const float a = corr(ft0.amplitudeA()[i], fwdCalib.gainFT0[id]);
        const float eta = channelEta(fwdCalib.posFT0[id], vz);
        addFwd(kFT0A, eta, a, fwd);
      }
      for (std::size_t i = 0; i < ft0.channelC().size(); ++i) {
        const int id = ft0.channelC()[i] + KNChFT0A;
        if (id < KNChFT0A || id >= KNChFT0) {
          continue;
        }
        const float a = corr(ft0.amplitudeC()[i], fwdCalib.gainFT0[id]);
        const float eta = channelEta(fwdCalib.posFT0[id], vz);
        addFwd(kFT0C, eta, a, fwd);
      }
    }
    if (col.has_foundFV0()) {
      const auto& fv0 = col.foundFV0();
      markFwdValid(kFV0A, fwd);
      for (std::size_t i = 0; i < fv0.channel().size(); ++i) {
        const int id = fv0.channel()[i];
        if (id < 0 || id >= KNChFV0) {
          continue;
        }
        const float a = corr(fv0.amplitude()[i], fwdCalib.gainFV0[id]);
        const float eta = channelEta(fwdCalib.posFV0[id], vz);
        addFwd(kFV0A, eta, a, fwd);
      }
    }
  }

  // Number of charged primaries in the acceptance of each forward detector (MC truth).
  template <typename P>
  void computeFwdTruth(const P& particles, FwdSignal& fwd)
  {
    fwd = {};
    for (int det = 0; det < kNFwdDet; ++det) {
      markFwdValid(det, fwd);
    }
    for (const auto& particle : particles) {
      if (!particle.isPhysicalPrimary()) {
        continue;
      }
      const float eta = particle.eta();
      if (std::abs(eta) < KFwdTruthEtaMin) {
        continue;
      }
      auto* pd = pdg->GetParticle(particle.pdgCode());
      if (!pd || std::abs(pd->Charge()) == 0) {
        continue;
      }
      for (int det = 0; det < kNFwdDet; ++det) {
        const int sub = fwdSubBin(det, eta);
        if (sub >= 0) {
          fwd.ampl[det] += 1.;
          fwd.ampl[sub] += 1.;
        }
      }
    }
  }

  // ===========================================================================
  // Observables
  // ===========================================================================
  // Bin content of p at (x, ybin[, zbin]), NaN for an empty bin.
  static double profileValue(const TProfile2D* p, double x, int ybin)
  {
    if (!p) {
      return std::numeric_limits<double>::quiet_NaN();
    }
    const int gb = p->GetBin(p->GetXaxis()->FindBin(x), ybin);
    if (p->GetBinEntries(gb) <= 0.) {
      return std::numeric_limits<double>::quiet_NaN();
    }
    return p->GetBinContent(gb);
  }
  static double profileValue(const TProfile3D* p, double x, int ybin, int zbin)
  {
    if (!p) {
      return std::numeric_limits<double>::quiet_NaN();
    }
    const int gb = p->GetBin(p->GetXaxis()->FindBin(x), ybin, zbin);
    if (p->GetBinEntries(gb) <= 0.) {
      return std::numeric_limits<double>::quiet_NaN();
    }
    return p->GetBinContent(gb);
  }

  // Observables of pT range ipt on x axis xAx (EXAxis): the mean-pass references are read at x = xMean of that axis
  // and the eta-bin index etaIdx(ipt, ieta); the recentering offsets at N_ch.
  void computeEventObs(const PowerSums& s, int v, int level, const FwdSignal* fwd, float nCh, int xAx, float xMean, EventObs& evObs, int ipt)
  {
    const auto& input = inputs[v];
    const TProfile3D* pmean = input.pmean[xAx][level];
    const TProfile2D* pmeanFwd = input.pmeanFwd[xAx][level];
    const double nan = std::numeric_limits<double>::quiet_NaN();
    evObs.nCh = nCh;
    for (int ieta = 0; ieta < nEta; ++ieta) {
      evObs.nW[ieta] = s.wk[ieta][1];
      evObs.nW2[ieta] = s.wk[ieta][2];
      evObs.mean[ieta] = (s.wk[ieta][1] > KFloatEpsilon) ? (s.pmwk[ieta][1][1] / s.wk[ieta][1]) : nan;
      evObs.c2[ieta] = nan;
      evObs.c3[ieta] = nan;
      evObs.p1kBar[ieta] = nan;
      evObs.qTAValid[ieta] = false;
      // c2 (>=2 tracks), c3 (>=3 tracks) and the pT deviation need a usable reference
      const int ybin = etaIdx(ipt, ieta) + 1;
      const double mmpt = profileValue(pmean, xMean, ybin, kMeanPt + 1);
      if (std::isfinite(mmpt) && mmpt != 0) {
        const auto corr = calculateC2C3FromSums<KIntM, KIntK>(s.pmwk[ieta], s.wk[ieta], mmpt);
        evObs.c2[ieta] = corr.c2;
        evObs.c3[ieta] = corr.c3;
        if (std::isfinite(evObs.mean[ieta])) {
          evObs.p1kBar[ieta] = evObs.mean[ieta] - mmpt;
        }
        const double wSum = s.wk[ieta][1];
        if (cfgAziTA && wSum > KFloatEpsilon) {
          const auto* pq = input.pqmean[level];
          for (int ih = 0; ih < KNHarm; ++ih) {
            const auto& q = s.harm[ieta][ih];
            // per-particle vectors, recentred by their event averages at this N_ch and eta bin (offsets 0 without the input)
            std::array<double, KNHarmComp> off{};
            if (pq) {
              for (int c = 0; c < KNHarmComp; ++c) {
                const double o = profileValue(pq, nCh, ybin, KNHarmComp * ih + c + 1);
                off[c] = std::isfinite(o) ? o : 0.;
              }
            }
            const double oRe = q[0] / wSum - off[2], oIm = q[1] / wSum - off[3];
            const double qRe = q[2] / wSum - off[0], qIm = q[3] / wSum - off[1];
            evObs.qTA[ieta][ih] = {wSum * (oRe - mmpt * qRe), wSum * (oIm - mmpt * qIm)};
            evObs.bTA[ieta][ih] = {wSum * qRe, wSum * qIm};
          }
          evObs.selfTA[ieta] = s.pmwk[ieta][2][2] - 2. * mmpt * s.pmwk[ieta][1][2] + mmpt * mmpt * s.wk[ieta][2];
          evObs.qTAValid[ieta] = true;
        }
      }
      evObs.dN[ieta] = evObs.nW[ieta] - profileValue(pmean, xMean, ybin, kMeanN + 1);
    }
    evObs.fwdValid.fill(false);
    if (!fwd || !pmeanFwd) {
      return;
    }
    for (int k = 0; k < nFwd; ++k) {
      if (!fwd->valid[k]) {
        continue;
      }
      const double m = profileValue(pmeanFwd, xMean, k + 1);
      if (!std::isfinite(m)) {
        continue;
      }
      evObs.fwd[k] = fwd->ampl[k];
      evObs.dFwd[k] = fwd->ampl[k] - m;
      evObs.fwdValid[k] = true;
    }
  }

  // Fill the fluctuation profiles of one (variation, level, pT range ipt), or of one bootstrap replica with
  // weight w, at x (N_ch or centrality). The eta-bin index axes are filled at etaIdx(ipt, ieta).
  void fillFluc(const FlucHists& h, const EventObs& evObs, double w, float x, int ipt)
  {
    auto fill = [w](const std::shared_ptr<TProfile3D>& p, double a, double b, double c, double val) {
      if (p) {
        p->Fill(a, b, c, val, w);
      }
    };

    // multiplicity, meanpT, C2, C3 vs eta bin
    for (int ieta = 0; ieta < nEta; ++ieta) {
      const int y = etaIdx(ipt, ieta);
      fill(h.obs, x, y, kObsN, evObs.nW[ieta]);
      if (std::isfinite(evObs.mean[ieta])) {
        fill(h.obs, x, y, kObsMeanPt, evObs.mean[ieta]);
      }
      if (std::isfinite(evObs.c2[ieta])) {
        fill(h.obs, x, y, kObsC2, evObs.c2[ieta]);
      }
      if (std::isfinite(evObs.c3[ieta])) {
        fill(h.obs, x, y, kObsC3, evObs.c3[ieta]);
      }
    }

    // mirror-pair subevent (C2Sub, C3Sub) vs eta bin
    for (int ietaA = 1; ietaA <= (nEta - 1) / 2; ++ietaA) {
      int ietaC = nEta - ietaA;
      float c2Sub = evObs.p1kBar[ietaA] * evObs.p1kBar[ietaC];
      // Mirror pairs (A, C = -A): both orderings are filled, each at the bin of its pair,
      // so bins A < 0 hold AAB and bins C > 0 hold ABB of the same mirror pair.  For a
      // symmetric collision system the two agree in expectation: eta -> -eta maps
      // AAB(a, -a) onto AAB(-a, a) = ABB(a, -a).  Comparing bin A with bin nEta - A is
      // therefore a forward/backward check, not two independent observables.
      float c3SubA = evObs.c2[ietaA] * evObs.p1kBar[ietaC]; // AAB: 2 particles from A, 1 from C
      float c3SubC = evObs.c2[ietaC] * evObs.p1kBar[ietaA]; // ABB: 2 particles from C, 1 from A

      if (std::isfinite(c2Sub)) {
        fill(h.obs, x, etaIdx(ipt, ietaA), kObsC2Sub, c2Sub);
      }
      if (std::isfinite(c3SubA)) {
        fill(h.obs, x, etaIdx(ipt, ietaA), kObsC3Sub, c3SubA);
      }
      if (std::isfinite(c3SubC)) {
        fill(h.obs, x, etaIdx(ipt, ietaC), kObsC3Sub, c3SubC);
      }
    }

    // full 2D subevent maps in (eta_A, eta_C)
    for (int ietaA = 1; ietaA < nEta; ++ietaA) {
      for (int ietaC = 1; ietaC < nEta; ++ietaC) {
        float etaValA = (etaLw[ietaA] + etaUp[ietaA]) / 2.0f;
        float etaValB = (etaLw[ietaC] + etaUp[ietaC]) / 2.0f;

        float c2Sub = (ietaA == ietaC) ? static_cast<float>(evObs.c2[ietaA]) : evObs.p1kBar[ietaA] * evObs.p1kBar[ietaC];
        // C3 sub-event map, ORDERED: cell (A,C) = c2[A] p1kBar[C] = <dpT dpT>_A <dpT>_C,
        // two particles from A and one from C ("AAB").  The same pair of bins read the
        // other way round, cell (C,A) = c2[C] p1kBar[A], is "ABB" (one from A, two from C).
        // Both are filled, so the map carries AAB and ABB of every bin pair: the row at
        // eta_A = eta_ref is AAB with the pair at eta_ref, the column is ABB.  Unlike C2,
        // this map is NOT symmetric under A <-> C, and the two triangles must not be
        // averaged or treated as duplicates.  Diagonal: the within-bin c3 ("AAA").
        float c3Sub2D = (ietaA == ietaC) ? static_cast<float>(evObs.c3[ietaA]) : evObs.c2[ietaA] * evObs.p1kBar[ietaC];

        // multiplicity map <dN_A dN_C>, dN = N - <N> at N_ch from the mean pass (efficiency-weighted counts).
        // Diagonal: dN^2 - sum w^2, i.e. the variance without the self-pair (Poisson) term, as c2 for [pT].
        const double cNN = (ietaA == ietaC) ? evObs.dN[ietaA] * evObs.dN[ietaA] - evObs.nW2[ietaA] : evObs.dN[ietaA] * evObs.dN[ietaC];
        if (std::isfinite(cNN)) {
          fill(h.cNN2D, x, etaValA, etaValB, cNN);
        }
        if (std::isfinite(c2Sub)) {
          fill(h.c2Sub2D, x, etaValA, etaValB, c2Sub);
        }
        // C_TA = (C_T + 2 C_A)/3 = c_0 + sum_n beta_n c_n: the pair covariance averaged over the transverse
        // (pi/3 <= |dphi| < 2pi/3) and away-side (|dphi| >= 2pi/3) regions with weights 1/3 and 2/3. It contains no
        // near-side pairs and no harmonic divisible by 2 or 3. c_n = Re(Q_n,A Q*_n,C) / (W_A W_C) is the
        // momentum-weighted pair average of cos(n dphi), the same normalisation as c_0 = C2Sub; on the diagonal the
        // self pairs are removed as for c2. Valid for a pair density flat in dphi (flattening weights applied).
        if (h.c2TA2D && std::isfinite(c2Sub) && evObs.qTAValid[ietaA] && evObs.qTAValid[ietaC]) {
          const bool diag = (ietaA == ietaC);
          const double den = diag ? evObs.nW[ietaA] * evObs.nW[ietaA] - evObs.nW2[ietaA] : evObs.nW[ietaA] * evObs.nW[ietaC];
          if (den > KFloatEpsilon) {
            double cTA = c2Sub;
            for (int ih = 0; ih < KNHarm; ++ih) {
              const auto& qa = evObs.qTA[ietaA][ih];
              const auto& qc = evObs.qTA[ietaC][ih];
              const double cn = (qa[0] * qc[0] + qa[1] * qc[1] - (diag ? evObs.selfTA[ietaA] : 0.)) / den;
              cTA += betaTA[ih] * cn;
              if (ih == 0) {
                fill(h.c1Sub2D, x, etaValA, etaValB, cn);
              } else {
                fill(h.cn2D[ih], x, etaValA, etaValB, cn);
              }
              // pair-density harmonic of the same pairs (booked: Base, or all with cfgSystHarm); the self pairs
              // contribute sum w^2 on the diagonal
              if (h.dn2D[ih]) {
                const auto& ba = evObs.bTA[ietaA][ih];
                const auto& bc = evObs.bTA[ietaC][ih];
                fill(h.dn2D[ih], x, etaValA, etaValB, (ba[0] * bc[0] + ba[1] * bc[1] - (diag ? evObs.nW2[ietaA] : 0.)) / den);
              }
            }
            fill(h.c2TA2D, x, etaValA, etaValB, cTA);
          }
        }
        if (std::isfinite(c3Sub2D)) {
          fill(h.c3Sub2D, x, etaValA, etaValB, c3Sub2D);
        }
      }
    }

    // forward amplitude a_k: <da^2>, <d[pT](eta) da> and <dN(eta) da>, with
    // da = a - <a>, d[pT] = [pT] - <[pT]>, dN = N - <N>, the means at x from the mean pass
    for (int k = 0; k < nFwd; ++k) {
      if (!evObs.fwdValid[k]) {
        continue;
      }
      const double da = evObs.dFwd[k];
      if (h.fwdVar) {
        h.fwdVar->Fill(x, k, da * da, w);
      }
      for (int ieta = 0; ieta < nEta; ++ieta) {
        if (std::isfinite(evObs.p1kBar[ieta])) {
          fill(h.covFwdPt, x, etaIdx(ipt, ieta), k, evObs.p1kBar[ieta] * da);
        }
        if (std::isfinite(evObs.dN[ieta])) {
          fill(h.covFwdN, x, etaIdx(ipt, ieta), k, evObs.dN[ieta] * da);
        }
      }
      // tag-tag covariances <da_k da_j> (all pairs; the diagonal repeats Prof_FwdAmpVar): forward subevents, e.g. A +- C
      for (int j = 0; j < nFwd; ++j) {
        if (evObs.fwdValid[j]) {
          fill(h.covFwdFwd, x, k, j, da * evObs.dFwd[j]);
        }
      }
    }
  }

  // ===========================================================================
  // Table joins
  // ===========================================================================
  using GeneralCollisions = soa::Join<aod::Collisions, aod::EvSels, aod::Mults,
                                      aod::CentFT0Cs, aod::CentFT0Ms, aod::CentFDDMs, aod::CentFV0As,
                                      aod::CentNTPVs>;

  // |z_vtx| below the loosest cut (Vz12); each variation applies its own in isEventSelected
  Filter collisionFilter = nabs(aod::collision::posZ) < cfgEvSel.cfgVtxZCut || nabs(aod::collision::posZ) < KSystVtxZCutLoose;
  using AodCollisionsSel = soa::Filtered<GeneralCollisions>;

  using UnfilteredTracks = soa::Join<
    aod::Tracks, aod::TracksExtra, aod::TrackSelection, aod::TracksDCA>;
  // global-track flags except the varied global-track cuts (KTrkFlagsFixed), applied per variation in isTrackSelected
  Filter trackFilter = aod::track::pt > KPtMin&& aod::track::pt < KPtMax && (aod::track::trackCutFlag & KTrkFlagsFixed) == KTrkFlagsFixed;
  using AodTracksSel = soa::Filtered<UnfilteredTracks>;
  using TCs = soa::Join<UnfilteredTracks, aod::McTrackLabels>;
  using FilteredTCs = soa::Filtered<TCs>;

  using MyRun3MCCollisions = soa::Join<
    aod::Collisions, aod::EvSels, aod::Mults, aod::MultsExtra,
    aod::CentFT0Cs, aod::CentFT0Ms, aod::CentFDDMs, aod::CentFV0As,
    aod::CentNGlobals, aod::McCollisionLabels>;
  // reconstructed collisions of one MC collision
  using McRecoCollisions = soa::SmallGroups<MyRun3MCCollisions>;

  Preslice<FilteredTCs> tracksPerCollision = aod::track::collisionId;

  // ===========================================================================
  // Histogram declarations
  // ===========================================================================
  // Bin labels only on TH1/TH2 and THnSparse axes: ROOT merges labelled axes by label, which for
  // profiles and TH3 extends the axis and sums all bins into a new one, or drops the entries of
  // bins with zero content. Their bins are named in the axis title instead.
  static void labelAxis(TAxis* ax, const std::vector<const char*>& labels)
  {
    for (std::size_t i = 0; i < labels.size() && static_cast<int>(i) < ax->GetNbins(); ++i) {
      ax->SetBinLabel(i + 1, labels[i]);
    }
  }

  void labelSystAxis(TAxis* ax) const
  {
    for (int v = 0; v < kNSyst && v < ax->GetNbins(); ++v) {
      ax->SetBinLabel(v + 1, systName[v].c_str());
    }
  }

  void declareCommonQA()
  {
    histos.add("hVtxZ_after_sel", ";z_{vtx} (cm)", kTH1F, {{KNbinsZvtx, KZvtxMin, KZvtxMax}});
    histos.add("hVtxZ", ";z_{vtx} (cm)", kTH1F, {{KNbinsZvtx, KZvtxMin, KZvtxMax}});
    histos.add("hCentrality", ";centrality (%)", kTH1F, {{centAxis1Per}});
    histos.add("Hist2D_globalTracks_PVTracks", ";N_{PV};N_{ch} (global tracks)", kTH2F, {{multQAAxis}, {multQAAxis}});
    histos.add("Hist2D_PVTracks_cent", "cent (%);N_{PV}", kTH2F, {{centAxis1Per}, {multQAAxis}});

    histos.add("hPt", ";p_{T} (GeV/c)", kTH1F, {{KNbinsPt, KPtMin, KPtMax}});
    histos.add("hEta", ";#eta", kTH1F, {{KNbinsEtaFine, KEtaMin, KEtaMax}});
    histos.add("hPhi", ";#phi", kTH1F, {{KNbinsPhi, KPhiMin, TwoPI}});

    // cut flows of every variation (y bin 1 = Base); 1D copies per variation in declareCounts()
    hists.evtCount = histos.add<TH2>("hEvtCountSyst", "Number of events;;variation", kTH2D, {{kNEvCut, -0.5, static_cast<double>(kNEvCut) - 0.5}, {kNSyst, -0.5, static_cast<double>(kNSyst) - 0.5}});
    labelAxis(hists.evtCount->GetXaxis(), evtCutLabels());
    labelSystAxis(hists.evtCount->GetYaxis());

    hists.trkCount = histos.add<TH2>("hTrkCountSyst", "Number of tracks;;variation", kTH2D, {{kNTrkCut, -0.5, static_cast<double>(kNTrkCut) - 0.5}, {kNSyst, -0.5, static_cast<double>(kNSyst) - 0.5}});
    labelAxis(hists.trkCount->GetXaxis(), trkCutLabels());
    labelSystAxis(hists.trkCount->GetYaxis());
  }

  static std::vector<const char*> evtCutLabels()
  {
    return {"all", "sel8", "|z_{vtx}| (loosest)", "kIsGoodZvtxFT0vsPV", "kNoTimeFrameBorder", "kNoITSROFrameBorder", "kIsVertexITSTPC",
            "|z_{vtx}| (variation)", "kNoSameBunchPileup", "kNoCollInTimeRangeStandard",
            "ITS good layers", "n#sigma pile-up", "variation cut", "0 #leq cent < cfgCentMax", "N_{trk} #geq 2 (selected)",
            "selected: kNoHighMultCollInPrevRof", "selected: occupancy < 0"};
  }
  static std::vector<const char*> trkCutLabels()
  {
    return {"all", "sign#neq0", "has_collision", "isPVContributor", "p_{T}, #eta", "global-track flags (fixed cuts)",
            "itsNCls", "itsChi2NCl", "tpcNClsCrossedRows", "crossed rows / findable", "tpcNClsFound", "tpcChi2NCl", "DCAxy", "DCAz",
            "variation cut (selected)", "valid weight (used)", "Base: explicit #neq isGlobalTrack (must be 0)"};
  }

  // hEvtCount and hTrkCount of each variation of this pass (Base at the top level, the others
  // in their folder), so that every variation's output carries its own cut flow.
  void declareCounts(uint32_t mask)
  {
    for (int v = 0; v < kNSyst; ++v) {
      if (!TESTBIT(mask, v)) {
        continue;
      }
      auto& r = reg(v);
      hists.evtCount1D[v] = r.add<TH1>((systPrefix(v) + "hEvtCount").c_str(), ("Number of events, " + systName[v]).c_str(), kTH1D, {{kNEvCut, -0.5, static_cast<double>(kNEvCut) - 0.5}});
      labelAxis(hists.evtCount1D[v]->GetXaxis(), evtCutLabels());
      hists.trkCount1D[v] = r.add<TH1>((systPrefix(v) + "hTrkCount").c_str(), ("Number of tracks, " + systName[v]).c_str(), kTH1D, {{kNTrkCut, -0.5, static_cast<double>(kNTrkCut) - 0.5}});
      labelAxis(hists.trkCount1D[v]->GetXaxis(), trkCutLabels());
    }
  }

  void declareCutQA()
  {
    const AxisSpec ptAxis{100, 0., 10., "p_{T} (GeV/c)"};
    for (int st = 0; st < kNQAStage; ++st) {
      const std::string d = st == kQABefore ? "CutQA/before/" : "CutQA/after/";
      auto h1 = [&](const char* name, const char* title, const AxisSpec& ax) { return histos.add<TH1>((d + name).c_str(), title, kTH1F, {ax}); };
      auto h2 = [&](const char* name, const char* title, const AxisSpec& ax, const AxisSpec& ay) { return histos.add<TH2>((d + name).c_str(), title, kTH2F, {ax, ay}); };
      hists.qaEvt1D[kQAVtxZ][st] = h1("hVtxZ", ";z_{vtx} (cm)", {200, -20., 20.});
      hists.qaEvt1D[kQACent][st] = h1("hCent", ";centrality (%)", {centAxis1Per});
      hists.qaEvt1D[kQAOccupancy][st] = h1("hOccupancy", ";trackOccupancyInTimeRange", {KNbinsOccQA, 0., KOccQAMax});
      hists.qaEvt2D[kQANchNPV][st] = h2("hNch_NPV", ";N_{PV};N_{ch} (global tracks)", multQAAxis, multQAAxis);
      hists.qaEvt2D[kQANchCent][st] = h2("hNch_cent", ";centrality (%);N_{ch} (global tracks)", centAxis1Per, multQAAxis);
      hists.qaTrk1D[kQAPt][st] = h1("hTrkPt", "", ptAxis);
      hists.qaTrk1D[kQAEta][st] = h1("hTrkEta", ";#eta", {60, -1.5, 1.5});
      hists.qaTrk1D[kQAItsNCls][st] = h1("hTrkItsNCls", ";ITS clusters", {8, -0.5, 7.5});
      hists.qaTrk1D[kQAItsChi2][st] = h1("hTrkItsChi2NCl", ";ITS #chi^{2}/cluster", {80, 0., 40.});
      hists.qaTrk1D[kQATpcNClsFound][st] = h1("hTrkTpcNClsFound", ";TPC found clusters", {161, -0.5, 160.5});
      hists.qaTrk1D[kQATpcCrossedRows][st] = h1("hTrkTpcCrossedRows", ";TPC crossed rows", {161, -0.5, 160.5});
      hists.qaTrk1D[kQATpcCrossedRowsOverFindable][st] = h1("hTrkTpcCrossedRowsOverFindable", ";TPC crossed rows / findable clusters", {75, 0., 1.5});
      hists.qaTrk1D[kQATpcChi2][st] = h1("hTrkTpcChi2NCl", ";TPC #chi^{2}/cluster", {100, 0., 10.});
      hists.qaTrk2D[kQADcaXYPt][st] = h2("hTrkDcaXY_pt", ";p_{T} (GeV/c);DCA_{xy} (cm)", ptAxis, {400, -1., 1.});
      hists.qaTrk2D[kQADcaZPt][st] = h2("hTrkDcaZ_pt", ";p_{T} (GeV/c);DCA_{z} (cm)", ptAxis, {300, -3., 3.});
    }
  }

  template <typename C>
  void fillCutQAEvent(int st, const C& col, int nCh, float cent)
  {
    hists.qaEvt1D[kQAVtxZ][st]->Fill(col.posZ());
    hists.qaEvt1D[kQACent][st]->Fill(cent);
    hists.qaEvt1D[kQAOccupancy][st]->Fill(col.trackOccupancyInTimeRange());
    hists.qaEvt2D[kQANchNPV][st]->Fill(col.multNTracksPV(), nCh);
    hists.qaEvt2D[kQANchCent][st]->Fill(cent, nCh);
  }

  template <typename T>
  void fillCutQATrack(int st, const T& trk)
  {
    hists.qaTrk1D[kQAPt][st]->Fill(trk.pt());
    hists.qaTrk1D[kQAEta][st]->Fill(trk.eta());
    hists.qaTrk1D[kQAItsNCls][st]->Fill(trk.itsNCls());
    hists.qaTrk1D[kQAItsChi2][st]->Fill(trk.itsChi2NCl());
    hists.qaTrk1D[kQATpcNClsFound][st]->Fill(trk.tpcNClsFound());
    hists.qaTrk1D[kQATpcCrossedRows][st]->Fill(trk.tpcNClsCrossedRows());
    hists.qaTrk1D[kQATpcCrossedRowsOverFindable][st]->Fill(trk.tpcCrossedRowsOverFindableCls());
    hists.qaTrk1D[kQATpcChi2][st]->Fill(trk.tpcChi2NCl());
    hists.qaTrk2D[kQADcaXYPt][st]->Fill(trk.pt(), trk.dcaXY());
    hists.qaTrk2D[kQADcaZPt][st]->Fill(trk.pt(), trk.dcaZ());
  }

  // (centrality, N_ch) of the selected events of every variation: its event count and the
  // centrality of each N_ch bin with the estimator of the variation.
  void declareNchCent(uint32_t mask)
  {
    for (int v = 0; v < kNSyst; ++v) {
      if (!TESTBIT(mask, v) || hists.nchCent[v]) {
        continue;
      }
      hists.nchCent[v] = reg(v).add<TH2>((systPrefix(v) + "Hist2D_globalTracks_cent").c_str(), "cent (%);N_{ch} (global tracks)", kTH2F, {{centAxis1Per}, {nchAxisObs}});
    }
  }

  void declareFwdQA()
  {
    if (hists.fwdEta) {
      return;
    }
    hists.fwdEta = histos.add<TProfile>("FwdQA/Prof_Eta_fwdbin", ";forward bin;amplitude-weighted #LT#eta#GT", kTProfile, {fwdAxis});
  }

  void declareEff(uint32_t mask)
  {
    for (int v = 0; v < kNSyst; ++v) {
      if (!TESTBIT(mask, v)) {
        continue;
      }
      for (int c = 0; c < kNEffCat; ++c) {
        hists.eff[v].maps[c] = reg(v).add<TH3>((systPrefix(v) + effMapName[c]).c_str(), ";centrality (%);p_{T} (GeV/c);#eta", kTH3F,
                                               {{centAxisEff}, {effPtEdges(), "p_{T} (GeV/c)"}, {KNbinsEtaFine, -KEtaFineMax, KEtaFineMax}});
      }
    }
  }

  void declareMCQA()
  {
    histos.add("etaTruthReco", ";#eta^{MC};#eta^{reco}", kTH2F, {{KNbinsEtaRes, -KEtaFineMax, KEtaFineMax}, {KNbinsEtaRes, -KEtaFineMax, KEtaFineMax}});
    hists.mcTrackOrigin = histos.add<TH3>("MCQA/Hist3D_Nch_pT_origin", ";N_{ch};p_{T} (GeV/c);origin (0 primary, 1 secondary, 2 other MC collision, 3 no label)", kTH3F, {{nchAxisObs}, {effPtEdges(), "p_{T} (GeV/c)"}, {kNOrigin, -0.5, static_cast<double>(kNOrigin) - 0.5}});
  }

  // Flattening passes: (centrality, v_z, sign, pT, eta, phi) maps, unweighted (cfgEff off) or with the efficiency
  // weights (cfgEff on); dir = "" (DATA) or "MCReco/".
  std::shared_ptr<THnSparse> bookFlatMap(int v, const std::string& name)
  {
    auto h = reg(v).add<THnSparse>((systPrefix(v) + name).c_str(), ";centrality (%);v_{z} (cm);sign;p_{T} (GeV/c);#eta;#phi;weight", kTHnSparseF,
                                   {{centAxisFlat}, {vzFlatAxis}, {chgAxis}, {pTAxis}, {etaFlatAxis}, {phiAxis}, {kNFlatType, -0.5, static_cast<double>(kNFlatType) - 0.5}});
    labelAxis(h->GetAxis(KNFlatAxes), {"raw", "(1-fake)/eff", "all weights"});
    return h;
  }
  // Mean and fluctuation passes: (sign, pT, eta, phi) of the Base tracks, raw, efficiency-weighted and with all
  // weights, as QA of the flattening (the full map would not fit next to the observables)
  void declareFlatQA(const std::string& dir)
  {
    auto& h = hists.flat[kSystBase].qa;
    h = histos.add<THnSparse>((dir + "hFlatQA").c_str(), ";sign;p_{T} (GeV/c);#eta;#phi;weight", kTHnSparseF,
                              {{chgAxis}, {pTAxis}, {etaFlatAxis}, {phiAxis}, {kNFlatType, -0.5, static_cast<double>(kNFlatType) - 0.5}});
    labelAxis(h->GetAxis(4), {"raw", "(1-fake)/eff", "all weights"});
  }
  void declareFlat(uint32_t mask, const std::string& dir)
  {
    for (int v = 0; v < kNSyst; ++v) {
      if (!TESTBIT(mask, v) || hists.flat[v].maps) {
        continue;
      }
      hists.flat[v].maps = bookFlatMap(v, dir + "hFlatMaps");
    }
  }

  // Mean-pass profiles; MC: in MCGen/, MCReco/, MCRecoEffCorr/.
  void declareMean(uint32_t mask, bool isMC)
  {
    static const std::array<std::string, kNLevels> mcDir = {"MCGen/", "MCReco/", "MCRecoEffCorr/"};
    const int nLev = isMC ? kNLevels : 1;
    for (int v = 0; v < kNSyst; ++v) {
      if (!TESTBIT(mask, v)) {
        continue;
      }
      auto& r = reg(v);
      for (int l = 0; l < nLev; ++l) {
        const std::string p = systPrefix(v) + (isMC ? mcDir[l] : std::string{});
        auto& h = hists.mean[v][l];
        // Base: both x axes; variations: the centrality axis, and in DATA with cfgFwd also the narrow N_ch axis (the
        // means of the forward predictor at fixed N_ch)
        for (int ax = 0; ax < kNXAxes; ++ax) {
          if (v != kSystBase && ax == kXNch && (isMC || !cfgFwdOpt.cfgFwd)) {
            continue;
          }
          const AxisSpec& xa = ax == kXNch ? nchAxisObs : centAxis1Per;
          h.mean[ax] = r.add<TProfile3D>(onXAxis(p + "Prof_Mean_Nch_etabin_obs", ax).c_str(), onXAxis(";N_{ch};#eta-bin;observable (0 #LT[p_{T}]#GT, 1 #LT N#GT)", ax).c_str(), kTProfile3D, {{xa}, {etaBinAxis}, {kNMeanObs, -0.5, static_cast<double>(kNMeanObs) - 0.5}});
          if (cfgFwdOpt.cfgFwd) {
            h.fwdMean[ax] = r.add<TProfile2D>(onXAxis(p + "Prof_FwdAmpMean_Nch_fwdbin", ax).c_str(), onXAxis(";N_{ch};forward bin;#LT a#GT", ax).c_str(), kTProfile2D, {{xa}, {fwdAxis}});
          }
          dropBinSumw2(h.mean[ax]);
          dropBinSumw2(h.fwdMean[ax]);
        }
        if (cfgAziTA) {
          h.qMean = r.add<TProfile3D>((p + "Prof_QMean_Nch_etabin_comp").c_str(), ";N_{ch};#eta-bin;4(n-1) + {Re q_{n}, Im q_{n}, Re o_{n}, Im o_{n}}", kTProfile3D, {{nchAxisQMean}, {etaBinAxis}, {KNHarmComp * KNHarm, -0.5, KNHarmComp * KNHarm - 0.5}});
        }
        dropBinSumw2(h.qMean);
      }
    }
  }

  // Fluctuation-pass profiles named prefix + name + suffix, with x axis ax.
  // nCnMax: momentum-weighted c_n maps for 2 <= n <= nCnMax (KNHarm: Base, or every variation with cfgSystHarm;
  // KNHarmBoot: the bootstrap replicas). dnMask: the d_n maps booked (bit n - 1; all: Base, or every variation with
  // cfgSystHarm; KBootDnMask: the replicas). fwdOnly: only the forward objects (variations on the coarse N_ch axis).
  // pT range ipt > 0: the eta-bin index profiles are those of range 0 (h0), the maps get the suffix _pt<ipt>,
  // and the forward-only profiles (no pT dependence) are not booked again.
  FlucHists declareFluc(HistogramRegistry& r, const std::string& p, const std::string& s, int xAx, const AxisSpec& ax, int nCnMax, uint32_t dnMask, int ipt, const FlucHists* h0, bool fwdOnly = false)
  {
    FlucHists h;
    auto n = [&](const char* name) { return onXAxis(p + name + s + ptSuffix(ipt), xAx); };
    auto t = [&](const char* title) { return onXAxis(title, xAx); };
    if (fwdOnly) {
      declareFwd(h, r, n, t, ax);
      return h;
    }
    if (ipt > 0) {
      h.obs = h0->obs;
      h.covFwdPt = h0->covFwdPt;
      h.covFwdN = h0->covFwdN;
    } else {
      h.obs = r.add<TProfile3D>(n("Prof_Obs_Nch_etabin_obs").c_str(), t(";N_{ch};#eta-bin;observable (0 N, 1 [p_{T}], 2 c_{2}, 3 c_{3}, 4 C_{2}^{sub} mirror, 5 C_{3}^{sub} mirror)").c_str(), kTProfile3D, {{ax}, {etaBinAxis}, {kNFlucObs, -0.5, static_cast<double>(kNFlucObs) - 0.5}});
    }
    h.c2Sub2D = r.add<TProfile3D>(n("Prof_C2Sub2D_Nch_etaA_etaC").c_str(), t(";N_{ch};#eta_{A};#eta_{C}").c_str(), kTProfile3D, {{ax}, {etaAxis}, {etaAxis}});
    h.cNN2D = r.add<TProfile3D>(n("Prof_CNN2D_Nch_etaA_etaC").c_str(), t(";N_{ch};#eta_{A};#eta_{C};#LT #delta N_{A} #delta N_{C}#GT").c_str(), kTProfile3D, {{ax}, {etaAxis}, {etaAxis}});
    h.c3Sub2D = r.add<TProfile3D>(n("Prof_C3Sub2D_Nch_etaA_etaC").c_str(), t(";N_{ch};#eta_{A} (pair);#eta_{C} (single)").c_str(), kTProfile3D, {{ax}, {etaAxis}, {etaAxis}});
    if (cfgAziTA) {
      h.c2TA2D = r.add<TProfile3D>(n("Prof_C2SubTA2D_Nch_etaA_etaC").c_str(), t(";N_{ch};#eta_{A};#eta_{C};C_{TA} = (C_{T} + 2C_{A})/3").c_str(), kTProfile3D, {{ax}, {etaAxis}, {etaAxis}});
      h.c1Sub2D = r.add<TProfile3D>(n("Prof_C2SubCos1_2D_Nch_etaA_etaC").c_str(), t(";N_{ch};#eta_{A};#eta_{C};c_{1}").c_str(), kTProfile3D, {{ax}, {etaAxis}, {etaAxis}});
      for (int ih = 1; ih < std::min(nCnMax, KNHarm); ++ih) {
        h.cn2D[ih] = r.add<TProfile3D>(n(Form("Prof_C2SubCos%d_2D_Nch_etaA_etaC", ih + 1)).c_str(), t(Form(";N_{ch};#eta_{A};#eta_{C};c_{%d}", ih + 1)).c_str(), kTProfile3D, {{ax}, {etaAxis}, {etaAxis}});
      }
      for (int ih = 0; ih < KNHarm; ++ih) {
        if (!TESTBIT(dnMask, ih)) {
          continue;
        }
        h.dn2D[ih] = r.add<TProfile3D>(n(Form("Prof_PairCos%d_2D_Nch_etaA_etaC", ih + 1)).c_str(), t(Form(";N_{ch};#eta_{A};#eta_{C};d_{%d}", ih + 1)).c_str(), kTProfile3D, {{ax}, {etaAxis}, {etaAxis}});
      }
    }
    if (cfgFwdOpt.cfgFwd && ipt == 0) {
      declareFwd(h, r, n, t, ax);
    }
    return h;
  }
  // forward objects of declareFluc (pT range 0): <da^2>, <d[pT] da>, <dN da>, <da_i da_j>
  template <typename N, typename T>
  void declareFwd(FlucHists& h, HistogramRegistry& r, const N& n, const T& t, const AxisSpec& ax)
  {
    h.fwdVar = r.add<TProfile2D>(n("Prof_FwdAmpVar_Nch_fwdbin").c_str(), t(";N_{ch};forward bin;#LT #delta a^{2}#GT").c_str(), kTProfile2D, {{ax}, {fwdAxis}});
    h.covFwdPt = r.add<TProfile3D>(n("Prof_CovFwdAmpMeanpT_Nch_etabin_fwdbin").c_str(), t(";N_{ch};#eta-bin;forward bin;#LT #delta[p_{T}] #delta a#GT").c_str(), kTProfile3D, {{ax}, {etaBinAxis}, {fwdAxis}});
    h.covFwdN = r.add<TProfile3D>(n("Prof_CovFwdAmpNch_Nch_etabin_fwdbin").c_str(), t(";N_{ch};#eta-bin;forward bin;#LT #delta N #delta a#GT").c_str(), kTProfile3D, {{ax}, {etaBinAxis}, {fwdAxis}});
    h.covFwdFwd = r.add<TProfile3D>(n("Prof_CovFwdAmpFwdAmp_Nch_fwdbin_fwdbin").c_str(), t(";N_{ch};forward bin i;forward bin j;#LT #delta a_{i} #delta a_{j}#GT").c_str(), kTProfile3D, {{ax}, {fwdAxis}, {fwdAxis}});
  }

  // Profiles filled with unit weights only (everything but the bootstrap replicas) do not need the per-bin
  // sum of squared weights: it equals the bin entries. Dropping it saves a quarter of their memory.
  template <typename P>
  static void dropBinSumw2(const std::shared_ptr<P>& p)
  {
    if (p) {
      p->Sumw2(false);
    }
  }
  static void dropBinSumw2(const FlucHists& h)
  {
    for (const auto& p : {h.obs, h.c2Sub2D, h.cNN2D, h.c2TA2D, h.c1Sub2D, h.c3Sub2D, h.covFwdPt, h.covFwdN, h.covFwdFwd}) {
      dropBinSumw2(p);
    }
    for (const auto& p : h.cn2D) {
      dropBinSumw2(p);
    }
    for (const auto& p : h.dn2D) {
      dropBinSumw2(p);
    }
    dropBinSumw2(h.fwdVar);
  }

  // Fluctuation profiles of every variation, level and pT range: Base on the N_ch axis and (cfgCentAxis) the
  // centrality axis, every variation on the centrality axis; in DATA with cfgFwd every variation also has the forward
  // objects (pT range 0) on the coarse N_ch axis of the replicas (nchAxisBoot), with the deviations from the mean of
  // the narrow N_ch bin as for the replicas.
  void declareFlucAll(uint32_t mask, bool isMC)
  {
    static const std::array<std::string, kNLevels> mcDir = {"MCGen/", "MCReco/", "MCRecoEffCorr/"};
    const int nLev = isMC ? kNLevels : 1;
    for (int v = 0; v < kNSyst; ++v) {
      if (!TESTBIT(mask, v)) {
        continue;
      }
      for (int l = 0; l < nLev; ++l) {
        for (int ax = 0; ax < kNXAxes; ++ax) {
          auto& hv = hists.fluc[ax][v][l];
          if (v != kSystBase && ax == kXNch) {
            if (!isMC && cfgFwdOpt.cfgFwd) {
              hv[0] = declareFluc(reg(v), systPrefix(v), "", ax, nchAxisBoot, 1, 0u, 0, nullptr, true);
              dropBinSumw2(hv[0]);
            }
            continue;
          }
          if (v == kSystBase && ax == kXCent && !cfgCentAxis) {
            continue;
          }
          for (int ipt = 0; ipt < ptRange.n; ++ipt) {
            const bool allHarm = v == kSystBase || cfgSyst.cfgSystHarm;
            hv[ipt] = declareFluc(reg(v), systPrefix(v) + (isMC ? mcDir[l] : std::string{}), "", ax, ax == kXNch ? nchAxisObs : centAxis1Per, allHarm ? KNHarm : 1, allHarm ? (1u << KNHarm) - 1 : 0u, ipt, &hv[0]);
            dropBinSumw2(hv[ipt]);
          }
        }
      }
    }
  }

  // Poisson-bootstrap replicas of all fluctuation profiles (Base, DataFluc only), with c_1 ... c_KNHarmBoot
  // and d_1 ... d_7, on the x axis cfgBootstrapAxis, named _sample<cfgBootstrapFirst + s>: 1% centrality (deviations from
  // the mean of the same centrality bin) or N_ch in bins of cfgBootNchBinWidth* (deviations from the mean of the
  // narrow nominal N_ch bin, so that a replica bin is exactly the events-weighted combination of its nominal bins).
  void declareBootstrapHists()
  {
    for (int s = 0; s < bootstrap.n; ++s) {
      for (int ipt = 0; ipt < ptRange.n; ++ipt) {
        hists.boot[s][ipt] = declareFluc(bootReg(s), "Bootstrap/", Form("_sample%d", cfgBootstrapFirst + s), bootstrap.axis, bootstrap.axis == kXNch ? nchAxisBoot : centAxis1Per, KNHarmBoot, KBootDnMask, ipt, &hists.boot[s][0]);
      }
    }
  }

  // Histograms of each pass, booked after the inputs so that switched-off variations get none.
  void declareMCGetEffHists()
  {
    declareNchCent(maskEff);
    declareEff(maskEff);
    declareMCQA();
  }

  void declareMCGetFlatHists()
  {
    declareNchCent(maskFlat);
    declareFlat(maskFlat, "MCReco/");
  }

  void declareMCMeanHists()
  {
    declareNchCent(maskAll);
    declareFlatQA("MCReco/");
    if (cfgFwdOpt.cfgFwd) {
      declareFwdQA();
    }
    declareMean(maskAll, true);
    histos.add("Prof_Weights_pT_type", ";p_{T};weight (0 eff, 1 fake, 2 w)", kTProfile2D, {{effPtEdges(), "p_{T} (GeV/c)"}, {3, -0.5, 2.5}});
  }

  void declareMCFlucHists()
  {
    declareNchCent(maskAll);
    declareFlatQA("MCReco/");
    if (cfgFwdOpt.cfgFwd) {
      declareFwdQA();
    }
    declareFlucAll(maskAll, true);
  }

  void declareDataGetFlatHists()
  {
    declareNchCent(maskFlat);
    declareFlat(maskFlat, "");
  }

  void declareDataMeanHists()
  {
    declareNchCent(maskAll);
    declareFlatQA("");
    if (cfgFwdOpt.cfgFwd) {
      declareFwdQA();
    }
    declareMean(maskAll, false);
    histos.add("Prof_Weights_pt_eta_type", ";p_{T} (GeV/c);#eta;weight (0 eff, 1 fake, 2 w_{#phi})", kTProfile3D, {{effPtEdges(), "p_{T} (GeV/c)"}, {KNbinsEtaFine, -KEtaFineMax, KEtaFineMax}, {3, -0.5, 2.5}});
  }

  void declareDataFlucHists()
  {
    if (cfgReplicasOnly) {
      declareBootstrapHists();
      return;
    }
    declareNchCent(maskAll);
    declareFlatQA("");
    if (cfgFwdOpt.cfgFwd) {
      declareFwdQA();
    }
    declareFlucAll(maskAll, false);
    if (bootstrap.on) {
      declareBootstrapHists();
    }
  }

  // ===========================================================================
  // CCDB helpers
  // ===========================================================================
  static void copyAxis(TAxis* dst, const TAxis* src)
  {
    const TArrayD* xb = src->GetXbins();
    if (xb->GetSize() > 0) {
      dst->Set(src->GetNbins(), xb->GetArray());
    } else {
      dst->Set(src->GetNbins(), src->GetXmin(), src->GetXmax());
    }
  }

  // Flattening weights w_phi = <N_phi> / N_phi per (centrality, v_z, sign, pT, eta) cell from bin `type` of the
  // weight-type axis of hFlatMaps (phi is the last map axis). <N_phi> is the average over the filled phi bins of the
  // row only, so that sum_phi N_phi w_phi equals sum_phi N_phi in every row (averaging over all bins, empty ones
  // included, under-weighted sparse rows: high pT, peripheral). Empty bins (no tracks) and empty rows keep 1; no
  // minimum count, sparse rows keep their weights.
  std::shared_ptr<FlatWeights> buildWeightMapFromRaw(const THnSparse* hRaw, int type, const char* mapName)
  {
    auto map = std::make_shared<FlatWeights>();
    std::size_t nCells = 1;
    for (int i = 0; i < KNFlatAxes; ++i) {
      copyAxis(&map->axes[i], hRaw->GetAxis(i));
      nCells *= static_cast<std::size_t>(hRaw->GetAxis(i)->GetNbins());
    }
    // counts of the requested type, from the filled bins of the sparse map
    map->w.assign(nCells, 0.f);
    std::array<int, KNFlatAxes + 1> c{};
    int64_t nFilled = 0;
    for (int64_t i = 0; i < hRaw->GetNbins(); ++i) {
      const double content = hRaw->GetBinContent(i, c.data());
      if (c[KNFlatAxes] != type + 1) {
        continue;
      }
      ++nFilled;
      std::size_t idx = 0;
      bool inside = true;
      for (int a = 0; a < KNFlatAxes && inside; ++a) {
        const int n = map->axes[a].GetNbins();
        inside = c[a] >= 1 && c[a] <= n;
        if (inside) {
          idx = idx * n + static_cast<std::size_t>(c[a] - 1);
        }
      }
      if (inside) {
        map->w[idx] = static_cast<float>(content);
      }
    }
    if (nFilled == 0) {
      LOGF(fatal, "Flattening map '%s' has no entries of weight type %d: the flattening pass ran with another cfgEff (rerun it with cfgEff = %d)", mapName, type, static_cast<int>(type == kFlatWtd));
    }
    const int nPhi = map->axes[KNFlatAxes - 1].GetNbins();
    for (std::size_t row = 0; row < nCells; row += nPhi) {
      double sum = 0.;
      int nFilledPhi = 0;
      for (int ip = 0; ip < nPhi; ++ip) {
        if (map->w[row + ip] > 0.f) {
          sum += map->w[row + ip];
          ++nFilledPhi;
        }
      }
      const double avg = nFilledPhi > 0 ? sum / nFilledPhi : 0.;
      for (int ip = 0; ip < nPhi; ++ip) {
        float& x = map->w[row + ip];
        x = (avg > 0. && x > 0.f) ? static_cast<float>(avg / x) : 1.f;
      }
    }
    LOGF(info, "Flattening weight map '%s' built (%zu cells).", mapName, nCells);
    return map;
  }

  template <typename TP>
  void loadProfileFromList(TList* src, const char* name, TP*& target)
  {
    if (!src) {
      return;
    }
    auto* obj = src->FindObject(name);
    if (!obj) {
      LOGF(error, "Profile %s missing in CCDB TList", name);
      return;
    }
    auto* tp = dynamic_cast<TP*>(obj);
    if (!tp) {
      LOGF(error, "%s is not the expected profile type (it is %s)", name, obj->ClassName());
      return;
    }
    target = dynamic_cast<TP*>(tp->Clone());
    target->SetDirectory(nullptr);
    LOGF(info, "Loaded %s from list", name);
  }

  // Switch variation v off because an input is missing; a missing Base input is fatal.
  void dropSyst(int v, const std::string& why)
  {
    if (v == kSystBase) {
      LOGF(fatal, "Base input missing: %s", why.c_str());
      return;
    }
    LOGF(error, "Variation %s disabled: %s", systName[v].c_str(), why.c_str());
    CLRBIT(maskAll, v);
    CLRBIT(maskEff, v);
    CLRBIT(maskFlat, v);
  }

  // Efficiency and fake-rate maps of variation s versus (centrality, pT, eta):
  // eff = matched primaries / primaries, fake = (secondaries + other collision + no label) / all reco.
  // Frees a downloaded CCDB list (and the objects in it) once the inputs built from it are in memory: the CCDB
  // manager caches every object until the end of the job, and nothing reads these lists again.
  void releaseCcdbList(TList* lst, const std::string& path)
  {
    lst->SetOwner(true);
    ccdb->clearCache(path); // deletes the cached list, and with it its objects
  }

  bool loadEffMaps(int s, const std::string& path, int64_t now)
  {
    auto* lst = ccdb->getForTimeStamp<TList>(path, now);
    if (!lst) {
      return false;
    }
    std::array<TH3*, kNEffCat> h{};
    for (int c = 0; c < kNEffCat; ++c) {
      h[c] = dynamic_cast<TH3*>(lst->FindObject(effMapName[c].c_str()));
      if (!h[c]) {
        LOGF(error, "Missing efficiency map %s in %s", effMapName[c].c_str(), path.c_str());
        releaseCcdbList(lst, path);
        return false;
      }
    }
    auto* eff = dynamic_cast<TH3*>(h[kEffRecoMatchedPrim]->Clone(Form("hEff_%d", s)));
    auto* fake = dynamic_cast<TH3*>(h[kEffRecoSec]->Clone(Form("hFake_%d", s)));
    eff->SetDirectory(nullptr);
    fake->SetDirectory(nullptr);
    fake->Add(h[kEffRecoOtherColl]);
    fake->Add(h[kEffRecoFake]);
    // integrated over centrality (one centrality bin), for empty or invalid cells
    const int nCent = eff->GetNbinsX();
    auto ratio = [&](TH3* num, TH3* den, const char* name) {
      auto* r = num->RebinX(nCent, name);
      std::unique_ptr<TH3> d(den->RebinX(nCent, Form("%s_den", name)));
      r->SetDirectory(nullptr);
      r->Divide(d.get());
      return r;
    };
    inputs[s].hEffPtEta = ratio(eff, h[kEffAllPrim], Form("hEff_%d_ptEta", s));
    inputs[s].hFakePtEta = ratio(fake, h[kEffAllReco], Form("hFake_%d_ptEta", s));
    eff->Divide(h[kEffAllPrim]);
    fake->Divide(h[kEffAllReco]);
    inputs[s].hEff = eff;
    inputs[s].hFake = fake;
    releaseCcdbList(lst, path); // eff, fake and the centrality-integrated ratios are independent copies
    return true;
  }

  std::shared_ptr<FlatWeights> loadFlatMap(int s, const std::string& path, const std::string& dir, int64_t now)
  {
    auto* lst = ccdb->getForTimeStamp<TList>(path, now);
    if (!lst) {
      return nullptr;
    }
    lst->SetOwner(true); // freed below (Base: after the n-sigma pile-up bands, which read the same list)
    const std::string hName = dir + "hFlatMaps";
    const auto* hRaw = dynamic_cast<const THnSparse*>(lst->FindObject(hName.c_str()));
    if (!hRaw) {
      LOGF(error, "Flattening map '%s' not found in %s", hName.c_str(), path.c_str());
      return nullptr;
    }
    // The map must have the layout of this job: 7 axes, each with the binning of this job (the v_z and eta ranges
    // follow cfgVtxZCut and cfgCutEta; the variable pT axis is compared edge by edge). Maps of another layout stop
    // the job: rerun the flattening pass.
    const std::array<const AxisSpec*, KNFlatAxes> ax = {&centAxisFlat, &vzFlatAxis, &chgAxis, &pTAxis, &etaFlatAxis, &phiAxis};
    bool sameLayout = hRaw->GetNdimensions() == KNFlatAxes + 1;
    for (int i = 0; sameLayout && i < KNFlatAxes; ++i) {
      const TAxis* a = hRaw->GetAxis(i);
      sameLayout = a->GetNbins() == ax[i]->getNbins() && std::abs(a->GetXmin() - ax[i]->binEdges.front()) < KEtaEdgeTolerance &&
                   std::abs(a->GetXmax() - ax[i]->binEdges.back()) < KEtaEdgeTolerance;
      if (sameLayout && ax[i]->binEdges.size() == static_cast<std::size_t>(a->GetNbins()) + 1) {
        for (int b = 1; sameLayout && b <= a->GetNbins(); ++b) {
          sameLayout = std::abs(a->GetBinLowEdge(b) - ax[i]->binEdges[b - 1]) < KEtaEdgeTolerance;
        }
      }
    }
    if (!sameLayout) {
      LOGF(fatal, "Flattening map %s in %s has %d axes (axis 0: %d bins, %s); this job needs (centrality, v_z, sign, pT, eta, phi, type) with %d, %d, 2, %d, %d, %d bins: rerun the flattening pass",
           hName.c_str(), path.c_str(), hRaw->GetNdimensions(), hRaw->GetAxis(0)->GetNbins(), hRaw->GetAxis(0)->GetTitle(), centAxisFlat.getNbins(),
           vzFlatAxis.getNbins(), pTAxis.getNbins(), etaFlatAxis.getNbins(), phiAxis.getNbins());
      return nullptr;
    }
    auto weights = buildWeightMapFromRaw(hRaw, cfgEff ? kFlatWtd : kFlatRaw, Form("hFlatWeight_%d", s));
    if (s != kSystBase) {
      releaseCcdbList(lst, path);
    }
    return weights;
  }

  // Mean-pass objects of variation v for the fluctuation pass.
  void loadMeans(int v, const std::string& path, bool isMC, int64_t now)
  {
    static const std::array<std::string, kNLevels> mcDir = {"MCGen/", "MCReco/", "MCRecoEffCorr/"};
    auto* lst = ccdb->getForTimeStamp<TList>(path, now);
    if (!lst) {
      dropSyst(v, "no mean-pT list at " + path);
      return;
    }
    const int nLev = isMC ? kNLevels : 1;
    // x axes whose means this job reads. Base: N_ch for its profiles (not with cfgReplicasOnly) and the N_ch replicas,
    // centrality for its profiles with cfgCentAxis and the centrality replicas. Variations: centrality, and in DATA with
    // cfgFwd the narrow N_ch axis (forward objects at fixed N_ch).
    const bool isBase = v == kSystBase;
    const bool replicasOfV = isBase && bootstrap.on;
    const bool fwdNchOfVar = !isBase && !isMC && cfgFwdOpt.cfgFwd;
    const std::array<bool, kNXAxes> needAx = {(isBase && (!cfgReplicasOnly || (replicasOfV && bootstrap.axis == kXNch))) || fwdNchOfVar,
                                              !isBase || (cfgCentAxis && !cfgReplicasOnly) || (replicasOfV && bootstrap.axis == kXCent)};
    for (int l = 0; l < nLev; ++l) {
      const std::string d = isMC ? mcDir[l] : std::string{};
      for (int ax = 0; ax < kNXAxes; ++ax) {
        if (!needAx[ax]) {
          continue;
        }
        const std::string meanName = onXAxis(d + "Prof_Mean_Nch_etabin_obs", ax);
        loadProfileFromList(lst, meanName.c_str(), inputs[v].pmean[ax][l]);
        if (!inputs[v].pmean[ax][l]) {
          std::string why = meanName;
          why += " missing in ";
          why += path;
          if (ax == kXCent) {
            why += " (rerun the mean pass with cfgCentAxis)";
          }
          dropSyst(v, why);
          return;
        }
        // The fluctuation pass reads its reference at (x bin, eta bin), so the binning of the
        // mean pass has to be the same.
        const auto* p = inputs[v].pmean[ax][l];
        const AxisSpec& xa = ax == kXNch ? nchAxisObs : centAxis1Per;
        const double xWidth = ax == kXNch ? static_cast<double>(nchWidth) : (centAxis1Per.binEdges[1] - centAxis1Per.binEdges[0]) / centAxis1Per.getNbins();
        if (p->GetYaxis()->GetNbins() != ptRange.n * (nEta + 1) ||
            p->GetXaxis()->GetNbins() != xa.getNbins() ||
            std::abs(p->GetXaxis()->GetBinWidth(1) - xWidth) > KFloatEpsilon ||
            std::abs(p->GetXaxis()->GetXmin() - xa.binEdges[0]) > KFloatEpsilon) {
          LOGF(fatal,
               "Mean pass %s: %s has %d x bins of width %.2f from %.1f and %d (pT range, eta) bins; this job uses %d bins "
               "of width %.2f from %.1f and %d = %d pT range(s) x %d eta bins. Rerun the mean pass with the same binning "
               "(cfgNchBinWidth*, cfgEtaBinWidth).",
               path.c_str(), meanName.c_str(), p->GetXaxis()->GetNbins(), p->GetXaxis()->GetBinWidth(1), p->GetXaxis()->GetXmin(),
               p->GetYaxis()->GetNbins(), xa.getNbins(), xWidth, xa.binEdges[0], ptRange.n * (nEta + 1), ptRange.n, nEta + 1);
        }
        if (cfgFwdOpt.cfgFwd) {
          const std::string fwdName = onXAxis(d + "Prof_FwdAmpMean_Nch_fwdbin", ax);
          loadProfileFromList(lst, fwdName.c_str(), inputs[v].pmeanFwd[ax][l]);
          auto*& pf = inputs[v].pmeanFwd[ax][l];
          if (pf && (pf->GetYaxis()->GetNbins() != nFwd || pf->GetXaxis()->GetNbins() != xa.getNbins())) {
            LOGF(error, "%s: %s has %d x and %d forward bins, this job %d and %d; forward covariances not filled",
                 path.c_str(), fwdName.c_str(), pf->GetXaxis()->GetNbins(), pf->GetYaxis()->GetNbins(), xa.getNbins(), nFwd);
            pf = nullptr;
          }
        }
      }
      if (cfgAziTA) {
        loadProfileFromList(lst, (d + "Prof_QMean_Nch_etabin_comp").c_str(), inputs[v].pqmean[l]);
        if (!inputs[v].pqmean[l] || inputs[v].pqmean[l]->GetZaxis()->GetNbins() != KNHarmComp * KNHarm ||
            inputs[v].pqmean[l]->GetYaxis()->GetNbins() != ptRange.n * (nEta + 1)) {
          LOGF(warning, "%s: no recentering offsets Prof_QMean_Nch_etabin_comp (rerun the mean pass with cfgAziTA); flow vectors not recentred", path.c_str());
          inputs[v].pqmean[l] = nullptr;
        }
      }
    }
  }

  // ===========================================================================
  // init
  // ===========================================================================
  void init(InitContext&)
  {
    TH1::SetDefaultSumw2(true);
    // Multiplicity axes: multQAAxis for the QA, nchAxisObs for the observables.
    const int nMax = (cfgSys == kPbPb) ? cfgNch.cfgNchPbMax.value : (cfgSys == kpp ? cfgNch.cfgNchPPMax.value : cfgNch.cfgNchOMax.value);
    if (cfgSys == kPbPb) {
      multQAAxis = {nMax / 2, KBinOffset, nMax + KBinOffset, "Nch", "PV-contributor track multiplicity"};
    } else {
      multQAAxis = {nMax, KBinOffset, nMax + KBinOffset, "Nch", "PV-contributor track multiplicity"};
    }
    {
      // bin k holds k*width ... (k+1)*width - 1 tracks
      auto makeNchAxis = [&](int width) {
        if (width < 1) {
          LOGF(fatal, "N_ch bin width must be >= 1 (got %d)", width);
        }
        const int nb = (nMax + width - 1) / width;
        return AxisSpec{nb, -KBinOffset, nb * width - KBinOffset, "N_{ch}"};
      };
      const bool pp = (cfgSys == kpp);
      nchWidth = (cfgSys == kPbPb) ? cfgNch.cfgNchBinWidthPbPb.value : (pp ? cfgNch.cfgNchBinWidthPP.value : cfgNch.cfgNchBinWidthOO.value);
      nchAxisObs = makeNchAxis(nchWidth);
      // N_ch-axis replicas: coarse bins made of whole nominal bins. Both axes start at -0.5 and must end at the same
      // edge, so that each replica bin is exactly a set of nominal bins.
      const int bootWidth = (cfgSys == kPbPb) ? cfgNch.cfgBootNchBinWidthPbPb.value : (pp ? cfgNch.cfgBootNchBinWidthPP.value : cfgNch.cfgBootNchBinWidthOO.value);
      const int nchEnd = nchAxisObs.getNbins() * nchWidth;
      if (bootWidth < nchWidth || bootWidth % nchWidth != 0 || nchEnd % bootWidth != 0) {
        LOGF(fatal, "cfgBootNchBinWidth* = %d must be an integer multiple of the N_ch bin width %d and divide the axis length %d (edges aligned at -0.5)",
             bootWidth, nchWidth, nchEnd);
      }
      nchAxisBoot = makeNchAxis(bootWidth);
      nchAxisQMean = AxisSpec{KNQMeanNchBins, -KBinOffset, nMax - KBinOffset, "N_{ch}"};
    }
    // flattening-map axes: v_z in KFlatVzBinWidth bins over the loosest cut of all variations (Vz12: +-12 cm),
    // whatever the variations of this job, so that every pass has the same layout; eta in KFlatEtaBinWidth bins over |eta| < cfgCutEta
    {
      const float vzMax = std::max(cfgEvSel.cfgVtxZCut.value, KSystVtxZCutLoose);
      const float etaMax = cfgCutEta.value;
      const int nVz = static_cast<int>(std::lround(2.f * vzMax / KFlatVzBinWidth));
      const int nEtaFlat = static_cast<int>(std::lround(2.f * etaMax / KFlatEtaBinWidth));
      if (nVz < 1 || std::abs(nVz * KFlatVzBinWidth - 2.f * vzMax) > KEtaEdgeTolerance || nEtaFlat < 1 ||
          std::abs(nEtaFlat * KFlatEtaBinWidth - 2.f * etaMax) > KEtaEdgeTolerance) {
        LOGF(fatal, "flattening maps: the v_z range %.2f cm must be a multiple of %.2f cm and cfgCutEta = %.2f of %.2f", vzMax, KFlatVzBinWidth / 2.f, etaMax, KFlatEtaBinWidth / 2.f);
      }
      vzFlatAxis = AxisSpec{nVz, -vzMax, vzMax, "v_{z} (cm)"};
      etaFlatAxis = AxisSpec{nEtaFlat, -etaMax, etaMax, "#eta"};
    }

    // ---- run type ----
    // cfgEtaBinWidth sets the observable eta bins for MC and DATA alike. The efficiency and
    // flattening maps have their own fixed eta axes and do not depend on it. The MC mean and
    // fluctuation passes must use the same width, since the fluctuation pass reads the mean
    // pass output per eta bin.
    const bool isMcRun = (cfgRunGetEff || cfgRunGetMCFlat || cfgRunMCMean || cfgRunMCFluc);
    const bool isDataRun = (cfgRunGetDataFlat || cfgRunDataMean || cfgRunDataFluc);
    if (isMcRun && isDataRun) {
      LOGF(fatal,
           "MC and DATA process switches are both enabled in one job: they read and write "
           "different CCDB objects. Run them as separate jobs.");
    }
    const float effEtaBinWidth = static_cast<float>(cfgEtaBinWidth);

    // ---- observable pT ranges: fixed, all filled in the mean and fluctuation passes ----
    ptRange.n = KNPtMax;
    for (int k = 0; k < KNPtMax; ++k) {
      ptRange.lo[k] = KPtRanges[k][0];
      ptRange.hi[k] = KPtRanges[k][1];
    }
    if (cfgRunGetEff || cfgRunGetMCFlat || cfgRunGetDataFlat) {
      LOGF(info, "Efficiency/flattening pass: maps filled over the pT range [%.2f, %.2f] GeV/c", KPtMin, KPtMax);
    }
    if (cfgRunMCMean || cfgRunMCFluc || cfgRunDataMean || cfgRunDataFluc) {
      std::string ranges;
      for (int k = 0; k < ptRange.n; ++k) {
        ranges += Form("%s(%.2f, %.2f]%s", k > 0 ? ", " : "", ptRange.lo[k], ptRange.hi[k], ptSuffix(k).c_str());
      }
      LOGF(info, "Mean/fluctuation pass: tracks in [%.2f, %.2f] GeV/c, observable pT ranges %s GeV/c", KPtMin, KPtMax, ranges.c_str());
    }

    // ---- observable eta binning (width = effEtaBinWidth) --------------------------
    {
      // narrow bins over |eta| < cfgCutEta in MC (all three levels: truth particles beyond it enter no bin) and DATA
      // alike; the reference bin (index 0) is |eta| < cfgCutEta
      const float halfEta = cfgCutEta;
      const float width = effEtaBinWidth;
      if (width <= 0.f) {
        LOGF(fatal, "eta bin width must be > 0 (got %.3f)", width);
      }
      const int nHalf = static_cast<int>(std::lround(halfEta / width));
      const int nHalfCut = static_cast<int>(std::lround(cfgCutEta / width));
      if (nHalf < 1 || std::abs(nHalf * width - halfEta) > KEtaEdgeTolerance || nHalfCut < 1 ||
          std::abs(nHalfCut * width - cfgCutEta) > KEtaEdgeTolerance || cfgCutEta > halfEta + KEtaEdgeTolerance) {
        LOGF(fatal,
             "the eta bin width %.3f must divide both cfgCutEta = %.3f and the axis edge %.1f (cfgCutEta <= %.1f); "
             "eta = 0 and |eta| = cfgCutEta must be bin edges.",
             width, cfgCutEta.value, halfEta, halfEta);
      }
      const int nbins = 2 * nHalf; // even -> symmetric about eta = 0
      const float lo = -halfEta;

      etaLw.clear();
      etaUp.clear();
      etaLw.push_back(-cfgCutEta); // index 0: reference bin |eta| < cfgCutEta
      etaUp.push_back(cfgCutEta);
      for (int i = 0; i < nbins; ++i) {
        etaLw.push_back(lo + i * width);
        etaUp.push_back(lo + (i + 1) * width);
      }
      nEta = nbins + 1;
      if (nEta > KNEtaMax) {
        LOGF(fatal, "nEta=%d exceeds KNEtaMax=%d (raise the cap or widen the eta bin width)", nEta, KNEtaMax);
      }

      std::vector<double> obsEdges;
      obsEdges.reserve(nEta);
      obsEdges.push_back(etaLw[1]);
      for (int i = 1; i < nEta; ++i) {
        obsEdges.push_back(etaUp[i]);
      }
      etaAxis = AxisSpec{obsEdges, "#eta"};
      // index axis: pT range ipt, eta bin ieta at etaIdx(ipt, ieta) = ipt * (nEta + 1) + ieta
      const int nIdx = ptRange.n * (nEta + 1);
      etaBinAxis = AxisSpec{nIdx, -0.5, static_cast<double>(nIdx) - 0.5, ptRange.n > 1 ? "p_{T} range #times (n_{#eta} + 1) + #eta bin" : "#eta bin Number"};
    }

    // ---- forward bins: detector totals, then the eta sub-bins of each detector ----
    {
      static const std::array<const char*, kNFwdDet> detName = {"FT0A", "FT0C", "FV0A"};
      fwdEdges = {cfgFwdOpt.cfgFwdEtaEdgesFT0A.value, cfgFwdOpt.cfgFwdEtaEdgesFT0C.value, cfgFwdOpt.cfgFwdEtaEdgesFV0A.value};
      fwdLabels.assign(detName.begin(), detName.end());
      nFwd = kNFwdDet;
      for (int det = 0; det < kNFwdDet; ++det) {
        auto& e = fwdEdges[det];
        if (e.size() < KMinEdges || !std::is_sorted(e.begin(), e.end())) {
          LOGF(fatal, "%s eta edges must be >= 2 increasing values", detName[det]);
        }
        fwdOffset[det] = nFwd;
        for (std::size_t i = 0; i + 1 < e.size(); ++i) {
          fwdLabels.push_back(Form("%s %.1f<#eta<%.1f", detName[det], e[i], e[i + 1]));
          ++nFwd;
        }
      }
      if (nFwd > KNFwdMax) {
        LOGF(fatal, "%d forward bins exceed KNFwdMax=%d", nFwd, KNFwdMax);
      }
      fwdAxis = AxisSpec{nFwd, -0.5, nFwd - 0.5, "forward bin"};
      std::string list;
      for (int k = 0; k < nFwd; ++k) {
        list += Form("%s%d %s", k > 0 ? ", " : "", k, fwdLabels[k].c_str());
      }
      LOGF(info, "RadialFlowDecorr forward bins: %s", list.c_str());
    }

    // ---- variations ----
    // Base is always on in the efficiency and flattening passes (other variations borrow its maps); a
    // mean/fluctuation job may leave it out, so that split groups of variations do not all repeat Base.
    const bool mapPassMask = cfgRunGetEff || cfgRunGetMCFlat || cfgRunGetDataFlat;
    // cfgReplicasOnly: Base only (the replicas are Base)
    const uint32_t active = cfgReplicasOnly ? 1u : (static_cast<uint32_t>(cfgSyst.cfgSystMask.value) | (mapPassMask ? 1u : 0u)) & KAllSystMask;
    if (active == 0) {
      LOGF(fatal, "cfgSystMask = %d selects no variation", cfgSyst.cfgSystMask.value);
    }
    if (!TESTBIT(active, kSystBase)) {
      LOGF(info, "Base is off in this job (cfgSystMask = %d): split group of variations only", cfgSyst.cfgSystMask.value);
    }
    maskAll = maskEff = maskFlat = 0;
    for (int v = 0; v < kNSyst; ++v) {
      if (!TESTBIT(active, v)) {
        continue;
      }
      SETBIT(maskAll, v);
      if (effSource(v) == v) {
        SETBIT(maskEff, v);
      }
      if (flatSource(v) == v) {
        SETBIT(maskFlat, v);
      }
    }
    const bool isPP = (cfgSys == kpp);
    itsLayerNom = cfgEvSel.cfgITSLayerCut >= 0 ? cfgEvSel.cfgITSLayerCut.value : (isPP ? kITSLayer0123 : kITSLayersAll);
    if (itsLayerNom == kITSLayersAll) {
      itsLayerVar = kITSLayer0123;
    } else if (itsLayerNom == kITSLayer0123) {
      itsLayerVar = kITSLayer3;
    } else {
      itsLayerVar = kITSLayersAll;
    }
    occupancyMax = (cfgSys == kPbPb) ? cfgSyst.cfgSystOccMaxPbPb.value : (isPP ? cfgSyst.cfgSystOccMaxPP.value : cfgSyst.cfgSystOccMaxOO.value);
    pupNSigma = (cfgSys == kPbPb) ? cfgPileup.cfgPupnSigPbPb.value : (isPP ? cfgPileup.cfgPupnSigPP.value : cfgPileup.cfgPupnSigOO.value);
    vzMaxActive = TESTBIT(maskAll, kSystVz12) ? std::max(cfgEvSel.cfgVtxZCut.value, KSystVtxZCutLoose) : cfgEvSel.cfgVtxZCut.value;
    if (cfgEvSel.cfgCentralityChoice == KSystCentralityChoice && TESTBIT(maskAll, kSystCent)) {
      LOGF(warning, "systCent uses the same centrality estimator as Base (%d).", cfgEvSel.cfgCentralityChoice.value);
    }

    // bootstrap: Base data fluctuation pass only
    if (cfgBootstrapAxis < 0 || cfgBootstrapAxis > kNXAxes || cfgBootstrapFirst < 0) {
      LOGF(fatal, "cfgBootstrapAxis = %d (0 none, 1 N_ch, 2 centrality), cfgBootstrapFirst = %d (>= 0)", cfgBootstrapAxis.value, cfgBootstrapFirst.value);
    }
    bootstrap.on = cfgRunDataFluc && (cfgNBootstrap > 0) && (cfgBootstrapAxis > 0) && TESTBIT(maskAll, kSystBase); // replicas of Base only
    bootstrap.axis = cfgBootstrapAxis > 0 ? cfgBootstrapAxis - 1 : kXNch;
    if (cfgReplicasOnly && !bootstrap.on) {
      LOGF(fatal, "cfgReplicasOnly needs the DataFluc pass with replicas (cfgNBootstrap > 0, cfgBootstrapAxis > 0)");
    }
    bootstrap.n = bootstrap.on ? cfgNBootstrap.value : 0;
    if (bootstrap.on && cfgNBootstrap > KMaxBoot) {
      LOGF(fatal, "cfgNBootstrap=%d exceeds the maximum of %d replicas", cfgNBootstrap.value, KMaxBoot);
    }
    {
      // objects per replica, as booked in declareFluc (C2Sub, CNN, C3Sub, C_TA, c1 ... c_KNHarmBoot, d_1 ... d_7; Obs
      // and forward in range 0 only), all pT ranges in one registry: 23 + 2 x 18 = 59, so 8 per registry and 24 in all
      const int nTA = cfgAziTA ? 1 + KNHarmBoot + KNDnBoot : 0;
      const int nFwdObj = cfgFwdOpt.cfgFwd ? 4 : 0;
      const int perReplica = 4 + nTA + nFwdObj + (ptRange.n - 1) * (3 + nTA);
      bootstrap.perReg = KMaxRegistryObjects / perReplica;
      const int nFit = std::min(KMaxBoot, KNBootRegistries * bootstrap.perReg);
      if (bootstrap.on && bootstrap.n > nFit) {
        LOGF(fatal, "%d bootstrap replicas (%d profiles each) exceed the %d registries of %d objects: at most %d fit", bootstrap.n, perReplica, KNBootRegistries, KMaxRegistryObjects, nFit);
      }
    }
    if (cfgRunMCFluc || cfgRunDataFluc) {
      // fluctuation objects of one variation in histosSystA-E, as booked in declareFlucAll (centrality axis; DATA: the
      // forward objects on the coarse N_ch axis) and declareCounts (+ the (centrality, N_ch) map): 66 (DATA with
      // cfgSystHarm) and 63 (MC without), so that KNSystPerRegistry = 6 fit; MC with cfgSystHarm (180 each) must be
      // split with cfgSystMask
      const int nLev = cfgRunMCFluc ? kNLevels : 1;
      const int perRange = 3 + (cfgAziTA ? 2 + (cfgSyst.cfgSystHarm ? 2 * KNHarm - 1 : 0) : 0);
      const int fwdNch = (!cfgRunMCFluc && cfgFwdOpt.cfgFwd) ? 4 : 0;
      const int perVar = nLev * (1 + (cfgFwdOpt.cfgFwd ? 4 : 0) + ptRange.n * perRange) + fwdNch + 3;
      std::array<int, kNSyst> nInReg{};
      for (int v = 1; v < kNSyst; ++v) {
        if (TESTBIT(maskAll, v)) {
          ++nInReg[(v - 1) / KNSystPerRegistry];
        }
      }
      const int nVarMax = *std::max_element(nInReg.begin(), nInReg.end());
      if (nVarMax * perVar > KMaxRegistryObjects) {
        LOGF(fatal, "%d variations of %d objects each exceed the %d objects of a variation registry: split the variations over several jobs with cfgSystMask",
             nVarMax, perVar, KMaxRegistryObjects);
      }
    }
    // fixed seed: offset by the first replica index, so that replica wagons with different cfgBootstrapFirst draw
    // independent Poisson weights; 0: machine-random per job (unchanged)
    rng.SetSeed(cfgBootstrapSeed == 0 ? 0 : cfgBootstrapSeed + cfgBootstrapFirst);

    // ---- CCDB ----
    ccdb->setURL(cfgCCDBurl.value);
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    int64_t now = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
    ccdb->setCreatedNotAfter(now);
    // a missing object returns nullptr: every lookup is checked (a missing variation input switches
    // the variation off, a missing Base input or alignment is fatal, a missing gain gives unit gains)
    ccdb->setFatalWhenNull(false);
    fwdCalib.fv0Det = o2::fv0::Geometry::instance(o2::fv0::Geometry::eUninitialized);

    std::string sysDir;
    switch (cfgSys) {
      case kPbPb:
        sysDir = "PbPbTest";
        break;
      case kNeNe:
        sysDir = "NeNeTest";
        break;
      case kOO:
        sysDir = "OOTest";
        break;
      case kpp:
        sysDir = "ppTest";
        break;
      default:
        LOGF(fatal, "Invalid cfgSys value: %d", cfgSys.value);
    }
    const std::string pathEff = cfgCCDBUserPath.value + "/" + sysDir + "/Job1_EffMaps";
    const std::string pathMCFlat = cfgCCDBUserPath.value + "/" + sysDir + "/Job1_MCFlatMaps";
    const std::string pathMCMean = cfgCCDBUserPath.value + "/" + sysDir + "/Job2_MCMean";
    const std::string pathDataFlat = cfgCCDBUserPath.value + "/" + sysDir + "/Job1_DataFlatMaps";
    const std::string pathDataMean = cfgCCDBUserPath.value + "/" + sysDir + "/Job2_DataMean";

    // ---- inputs of each variation; a variation without its inputs is switched off ----
    // variations used by the enabled passes
    uint32_t used = 0;
    if (cfgRunGetEff) {
      used |= maskEff;
    }
    if (cfgRunGetMCFlat || cfgRunGetDataFlat) {
      used |= maskFlat;
    }
    if (cfgRunMCMean || cfgRunMCFluc || cfgRunDataMean || cfgRunDataFluc) {
      used |= maskAll;
    }

    // efficiency/fake maps
    if (cfgEff && (cfgRunGetMCFlat || cfgRunMCMean || cfgRunMCFluc || isDataRun)) {
      std::array<int8_t, kNSyst> loaded{};
      for (int v = 0; v < kNSyst; ++v) {
        if (!TESTBIT(used, v)) {
          continue;
        }
        const int s = effSource(v);
        if (loaded[s] == 0) {
          loaded[s] = loadEffMaps(s, pathEff + systSuffix(s), now) ? 1 : -1;
        }
        if (loaded[s] < 0) {
          dropSyst(v, "no efficiency maps at " + pathEff + systSuffix(s));
          continue;
        }
        inputs[v].hEff = inputs[s].hEff;
        inputs[v].hFake = inputs[s].hFake;
        inputs[v].hEffPtEta = inputs[s].hEffPtEta;
        inputs[v].hFakePtEta = inputs[s].hFakePtEta;
      }
    }

    // flattening maps
    if (cfgFlat && (cfgRunMCMean || cfgRunMCFluc || cfgRunDataMean || cfgRunDataFluc)) {
      const bool mc = cfgRunMCMean || cfgRunMCFluc;
      const std::string& path = mc ? pathMCFlat : pathDataFlat;
      const std::string dir = mc ? "MCReco/" : "";
      std::array<int8_t, kNSyst> loaded{};
      for (int v = 0; v < kNSyst; ++v) {
        const int s = flatSource(v);
        if (!TESTBIT(maskAll, v) || s < 0) {
          continue;
        }
        if (loaded[s] == 0) {
          inputs[s].hFlat = loadFlatMap(s, path + systSuffix(s), dir, now);
          loaded[s] = inputs[s].hFlat ? 1 : -1;
        }
        if (loaded[s] < 0) {
          dropSyst(v, "no flattening map at " + path + systSuffix(s));
          continue;
        }
        inputs[v].hFlat = inputs[s].hFlat;
      }
    }

    // ---- n-sigma pile-up bands, from the Base flattening output of the same production ----
    // The flattening and efficiency passes apply no band: their maps define the bands.
    {
      const bool meanOrFluc = cfgRunMCMean || cfgRunMCFluc || cfgRunDataMean || cfgRunDataFluc;
      const bool wantCent = cfgPileup.cfgApplySigPupCut && meanOrFluc;
      const bool wantPV = cfgPileup.cfgApplySigPupCutPV && meanOrFluc;
      if ((wantCent || wantPV) && (cfgRunGetEff || cfgRunGetMCFlat || cfgRunGetDataFlat)) {
        LOGF(fatal, "The n-sigma pile-up bands come from the flattening pass: run it in a separate job before the mean/fluctuation passes.");
      }
      if (wantCent || wantPV) {
        const std::string& bandPath = isMcRun ? pathMCFlat : pathDataFlat;
        auto* bandList = ccdb->getForTimeStamp<TList>(bandPath, now);
        if (!bandList) {
          LOGF(fatal, "n-sigma pile-up bands requested but no flattening output at %s", bandPath.c_str());
        }
        auto makeBand = [&](const char* name, NSigmaBand& band) {
          auto* h2 = dynamic_cast<TH2*>(bandList->FindObject(name));
          if (!h2) {
            LOGF(fatal, "n-sigma pile-up band: %s missing in %s", name, bandPath.c_str());
            return;
          }
          std::unique_ptr<TProfile> prof(h2->ProfileX(Form("%s_band", name), 1, -1, "S"));
          const int nBins = prof->GetNbinsX();
          band.xMin = prof->GetXaxis()->GetXmin();
          band.xMax = prof->GetXaxis()->GetXmax();
          band.meanRms.assign(nBins + 2, {0.f, -1.f});
          for (int i = 1; i <= nBins; ++i) {
            // a sparse bin (high-N_PV tail, peripheral edge) gets no band: its RMS is not measured
            if (prof->GetBinEntries(i) >= KMinBandEntries) {
              band.meanRms[i] = {static_cast<float>(prof->GetBinContent(i)), static_cast<float>(prof->GetBinError(i))};
            }
          }
          band.applied = true;
          LOGF(info, "n-sigma pile-up band (%.1f sigma, Pileup %.1f, Pileup6 %.1f) from %s in %s", pupNSigma,
               pupNSigma - KSystPupnSigStep, pupNSigma + KSystPupnSigStep, name, bandPath.c_str());
        };
        if (wantCent) {
          makeBand("Hist2D_globalTracks_cent", pileupBands[kBandCent]);
        }
        if (wantPV) {
          makeBand("Hist2D_globalTracks_PVTracks", pileupBands[kBandPV]);
        }
        bandList->SetOwner(true);
      }
      // the Base flattening list (bands and Base flattening weights) is not read again. Every way it enters the cache
      // makes it the owner of its objects (loadFlatMap, bandList above), so clearing it frees them; a path that was
      // never fetched has no entry
      ccdb->clearCache(pathMCFlat);
      ccdb->clearCache(pathDataFlat);
    }

    // ---- mean profiles for the fluctuation passes (one per variation) ----
    if (cfgRunMCFluc || cfgRunDataFluc) {
      const std::string& path = cfgRunMCFluc ? pathMCMean : pathDataMean;
      for (int v = 0; v < kNSyst; ++v) {
        if (TESTBIT(maskAll, v)) {
          LOGF(info, "Loading mean profiles of %s from %s", systName[v].c_str(), (path + systSuffix(v)).c_str());
          loadMeans(v, path + systSuffix(v), cfgRunMCFluc, now);
        }
      }
    }

    // ---- declarations ----
    declareCommonQA();
    declareCounts(cfgRunGetEff ? maskEff : ((cfgRunGetMCFlat || cfgRunGetDataFlat) ? maskFlat : maskAll));
    if (doprocessCutQA) {
      declareCutQA();
    }
    if (cfgRunGetEff) {
      declareMCGetEffHists();
    }
    if (cfgRunGetMCFlat) {
      declareMCGetFlatHists();
    }
    if (cfgRunMCMean) {
      declareMCMeanHists();
    }
    if (cfgRunMCFluc) {
      declareMCFlucHists();
    }
    if (cfgRunGetDataFlat) {
      declareDataGetFlatHists();
    }
    if (cfgRunDataMean) {
      declareDataMeanHists();
    }
    if (cfgRunDataFluc) {
      declareDataFlucHists();
    }

    std::string list;
    for (int v = 0; v < kNSyst; ++v) {
      if (TESTBIT(used & maskAll, v) || (cfgRunGetEff && TESTBIT(maskEff, v)) || ((cfgRunGetMCFlat || cfgRunGetDataFlat) && TESTBIT(maskFlat, v))) {
        list += " " + systName[v];
      }
    }
    LOGF(info, "RadialFlowDecorr variations in this job:%s (ITS layer cut nominal %d, variation %d; N_ch bins of %d; occupancy cut %d)",
         list.c_str(), itsLayerNom, itsLayerVar, nchWidth, occupancyMax);
    LOGF(info, "CCDB initialization complete for RadialFlowDecorr.");
  }

  // ===========================================================================
  // Helpers of the process functions
  // ===========================================================================
  // Flattening passes: a track into the map h of its variation, only in the weight type the mean and fluctuation
  // passes read: unweighted with cfgEff off, with the efficiency weight w with cfgEff on. cent is the centrality of
  // the map's variation; without a valid one (not finite or < 0) the track enters no map, above 90% the last bin.
  void fillFlatMap(const std::shared_ptr<THnSparse>& h, float cent, float vz, float sign, float pt, float eta, float phi, float w)
  {
    if (!h || !(cent >= 0.f)) {
      return;
    }
    const std::array<double, KNFlatAxes + 1> x = {std::min(cent, KFlatCentMax), vz, sign, pt, eta, phi, static_cast<double>(cfgEff ? kFlatWtd : kFlatRaw)};
    h->Fill(x.data(), cfgEff ? w : 1.);
  }
  // Mean and fluctuation passes: a Base track into the (sign, pT, eta, phi) QA map, raw, with the efficiency weight
  // wEff and with all weights w.
  void fillFlatQA(float sign, float pt, float eta, float phi, float w, float wEff)
  {
    const auto& h = hists.flat[kSystBase].qa;
    if (!h) {
      return;
    }
    std::array<double, 5> x = {sign, pt, eta, phi, static_cast<double>(kFlatRaw)};
    h->Fill(x.data(), 1.);
    x[4] = kFlatWtd;
    h->Fill(x.data(), w);
    x[4] = kFlatEffWtd;
    h->Fill(x.data(), wEff);
  }

  // The reco collision with the most PV contributors; with split vertices the others are
  // skipped, so the truth of an MC collision enters once.
  template <typename R>
  int64_t bestRecoCollision(const R& recoCollisions)
  {
    int64_t best = -1;
    int maxContrib = -1;
    for (const auto& rc : recoCollisions) {
      if (rc.numContrib() > maxContrib) {
        maxContrib = rc.numContrib();
        best = rc.globalIndex();
      }
    }
    return best;
  }

  // ===========================================================================
  // MC: build efficiency / fake maps (inclusive)
  // ===========================================================================
  void processGetEffHists(aod::McCollisions::iterator const&, McRecoCollisions const& recoCollisions,
                          FilteredTCs const& mcTracks, aod::McParticles const& mcParticles)
  {
    const int64_t best = bestRecoCollision(recoCollisions);
    for (const auto& coll : recoCollisions) {
      if (coll.globalIndex() != best) {
        continue;
      }
      const auto tracks = mcTracks.sliceBy(tracksPerCollision, coll.globalIndex());
      histos.fill(HIST("hVtxZ"), coll.posZ());
      const int nGlobal = countGlobalTracks(tracks);
      const auto ev = isEventSelected(coll, tracks, nGlobal, maskEff);
      if (ev.mask == 0) {
        return;
      }
      const float nCh = nGlobal;
      const float multPV = coll.multNTracksPV();
      const float vz = coll.posZ();
      const float cent = ev.cent[kSystBase];

      if (TESTBIT(ev.mask, kSystBase)) {
        histos.fill(HIST("hVtxZ_after_sel"), vz);
        histos.fill(HIST("hCentrality"), ev.cent[kSystBase]);
        histos.fill(HIST("Hist2D_globalTracks_PVTracks"), multPV, nCh);
        histos.fill(HIST("Hist2D_PVTracks_cent"), ev.cent[kSystBase], multPV);
      }
      for (int v = 0; v < kNSyst; ++v) {
        if (TESTBIT(ev.mask, v) && hists.nchCent[v]) {
          hists.nchCent[v]->Fill(ev.cent[v], nCh);
        }
      }

      // one entry in the efficiency map of category cat of every variation in mask
      auto fillEffMaps = [&](uint32_t mask, float pt, float eta, int cat) {
        for (int v = 0; v < kNSyst; ++v) {
          if (TESTBIT(mask, v)) {
            hists.eff[v].maps[cat]->Fill(cent, pt, eta);
          }
        }
      };

      // --- truth: charged primaries of the MC collision ---
      for (const auto& particle : mcParticles) {
        if (!isParticleSelected(particle) || !particle.isPhysicalPrimary()) {
          continue;
        }
        fillEffMaps(ev.mask, particle.pt(), particle.eta(), kEffAllPrim);
      }

      // --- reco ---
      for (const auto& track : tracks) {
        const uint32_t trackMask = isTrackSelected(track, ev.mask);
        if (trackMask == 0) {
          continue;
        }
        float pt = track.pt(), eta = track.eta();
        const bool isBase = TESTBIT(trackMask, kSystBase);
        const int origin = trackOrigin(track, coll);
        if (isBase) {
          histos.fill(HIST("hPt"), pt);
          histos.fill(HIST("hEta"), eta);
          histos.fill(HIST("hPhi"), track.phi());
          hists.mcTrackOrigin->Fill(nCh, pt, origin);
        }
        fillEffMaps(trackMask, pt, eta, kEffAllReco);
        if (origin == kOriginPrimary) {
          const auto& mcP = track.mcParticle();
          if (isBase) {
            histos.fill(HIST("etaTruthReco"), mcP.eta(), eta);
          }
          fillEffMaps(trackMask, mcP.pt(), mcP.eta(), kEffRecoMatchedPrim);
        } else if (origin == kOriginSecondary) {
          fillEffMaps(trackMask, pt, eta, kEffRecoSec);
        } else if (origin == kOriginOtherColl) {
          fillEffMaps(trackMask, pt, eta, kEffRecoOtherColl);
        } else {
          fillEffMaps(trackMask, pt, eta, kEffRecoFake);
        }
      }
      flushTrackCounts();
    }
  }
  PROCESS_SWITCH(RadialFlowDecorr, processGetEffHists, "process MC to calculate EffWeights", cfgRunGetEff);

  // ===========================================================================
  // MC: build flattening maps (inclusive)
  // ===========================================================================
  void processMCFlat(aod::McCollisions::iterator const&, McRecoCollisions const& recoCollisions, FilteredTCs const& mcTracks)
  {
    const int64_t best = bestRecoCollision(recoCollisions);
    for (const auto& coll : recoCollisions) {
      if (coll.globalIndex() != best) {
        continue;
      }
      const auto tracks = mcTracks.sliceBy(tracksPerCollision, coll.globalIndex());
      histos.fill(HIST("hVtxZ"), coll.posZ());
      const int nGlobal = countGlobalTracks(tracks);
      const auto ev = isEventSelected(coll, tracks, nGlobal, maskFlat);
      if (ev.mask == 0) {
        return;
      }
      const float nCh = nGlobal;
      const float multPV = coll.multNTracksPV();
      const float vz = coll.posZ();

      if (TESTBIT(ev.mask, kSystBase)) {
        histos.fill(HIST("hVtxZ_after_sel"), vz);
        histos.fill(HIST("hCentrality"), ev.cent[kSystBase]);
        histos.fill(HIST("Hist2D_globalTracks_PVTracks"), multPV, nCh);
        histos.fill(HIST("Hist2D_PVTracks_cent"), ev.cent[kSystBase], multPV);
      }
      for (int v = 0; v < kNSyst; ++v) {
        if (TESTBIT(ev.mask, v) && hists.nchCent[v]) {
          hists.nchCent[v]->Fill(ev.cent[v], nCh);
        }
      }

      std::array<float, kNSyst> w{};
      for (const auto& track : tracks) {
        const uint32_t trackMask = isTrackSelected(track, ev.mask);
        if (trackMask == 0) {
          continue;
        }
        float pt = track.pt();
        if (pt <= KPtMin || pt > KPtMax) { // map range
          continue;
        }
        float eta = track.eta(), phi = track.phi();
        float sign = track.sign();
        if (TESTBIT(trackMask, kSystBase)) {
          histos.fill(HIST("hPt"), pt);
          histos.fill(HIST("hEta"), eta);
          histos.fill(HIST("hPhi"), phi);
        }

        // efficiency weights only: the flattening map is what this pass measures
        float eff = 1.f, fake = 0.f, flatWeight = 1.f;
        const uint32_t weightMask = getTrackWeights(trackMask, ev.cent, vz, sign, pt, eta, phi, false, w, eff, fake, flatWeight);
        for (int v = 0; v < kNSyst; ++v) {
          if (TESTBIT(weightMask, v)) {
            fillFlatMap(hists.flat[v].maps, ev.cent[v], vz, sign, pt, eta, phi, w[v]);
          }
        }
      }
      flushTrackCounts();
    }
  }
  PROCESS_SWITCH(RadialFlowDecorr, processMCFlat, "process MC to calculate FlatWeights", cfgRunGetMCFlat);

  // ===========================================================================
  // MC: mean pT (truth / reco / reco-eff-corrected)
  // ===========================================================================
  void processMCMean(aod::McCollisions::iterator const&, McRecoCollisions const& recoCollisions,
                     aod::BCsWithTimestamps const&, aod::FT0s const&, aod::FV0As const&,
                     FilteredTCs const& mcTracks, aod::McParticles const& mcParticles)
  {
    const int64_t best = bestRecoCollision(recoCollisions);
    for (const auto& coll : recoCollisions) {
      if (coll.globalIndex() != best) {
        continue;
      }
      const auto tracks = mcTracks.sliceBy(tracksPerCollision, coll.globalIndex());
      histos.fill(HIST("hVtxZ"), coll.posZ());
      const int nGlobal = countGlobalTracks(tracks);
      const auto ev = isEventSelected(coll, tracks, nGlobal, maskAll);
      if (ev.mask == 0) {
        return;
      }
      const float nCh = nGlobal;
      const float multPV = coll.multNTracksPV();
      const float vz = coll.posZ();

      if (TESTBIT(ev.mask, kSystBase)) {
        histos.fill(HIST("hVtxZ_after_sel"), vz);
        histos.fill(HIST("hCentrality"), ev.cent[kSystBase]);
        histos.fill(HIST("Hist2D_globalTracks_PVTracks"), multPV, nCh);
        histos.fill(HIST("Hist2D_PVTracks_cent"), ev.cent[kSystBase], multPV);
      }
      for (int v = 0; v < kNSyst; ++v) {
        if (TESTBIT(ev.mask, v) && hists.nchCent[v]) {
          hists.nchCent[v]->Fill(ev.cent[v], nCh);
        }
      }

      for (int v = 0; v < kNSyst; ++v) {
        if (TESTBIT(ev.mask, v)) {
          resetSums(v);
        }
      }

      // --- truth: independent of the track cuts, copied to every selected variation ---
      PtSums& sumsTru = sums[kSystBase][kGen];
      if (!TESTBIT(ev.mask, kSystBase)) {
        for (int ipt = 0; ipt < ptRange.n; ++ipt) {
          sumsTru[ipt].reset();
        }
      }
      for (const auto& particle : mcParticles) {
        if (!isParticleSelected(particle) || !particle.isPhysicalPrimary()) {
          continue;
        }
        float pt = particle.pt(), eta = particle.eta();
        const uint32_t ptMask = ptRangeMask(pt);
        if (ptMask == 0) {
          continue;
        }
        const auto csTru = harmTerms(particle.phi());
        for (int ieta = 0; ieta < nEta; ++ieta) {
          if (eta <= etaLw[ieta] || eta > etaUp[ieta]) {
            continue;
          }
          addTrack(sumsTru, ptMask, ieta, pt, 1., csTru);
        }
      }
      for (int v = 1; v < kNSyst; ++v) {
        if (TESTBIT(ev.mask, v)) {
          for (int ipt = 0; ipt < ptRange.n; ++ipt) {
            sums[v][kGen][ipt] = sumsTru[ipt];
          }
        }
      }

      // --- reco ---
      std::array<float, kNSyst> w{};
      for (const auto& track : tracks) {
        const uint32_t trackMask = isTrackSelected(track, ev.mask);
        if (trackMask == 0) {
          continue;
        }
        float pt = track.pt();
        const uint32_t ptMask = ptRangeMask(pt);
        if (ptMask == 0) {
          continue;
        }
        const bool inPt0 = TESTBIT(ptMask, 0); // QA of range 0 only
        float eta = track.eta(), phi = track.phi();
        float sign = track.sign();
        if (TESTBIT(trackMask, kSystBase) && inPt0) {
          histos.fill(HIST("hPt"), pt);
          histos.fill(HIST("hEta"), eta);
          histos.fill(HIST("hPhi"), phi);
        }

        // reco level: every selected track, independent of the corrections
        const auto cs = harmTerms(phi);
        for (int ieta = 0; ieta < nEta; ++ieta) {
          if (eta <= etaLw[ieta] || eta > etaUp[ieta]) {
            continue;
          }
          for (int v = 0; v < kNSyst; ++v) {
            if (TESTBIT(trackMask, v)) {
              addTrack(sums[v][kReco], ptMask, ieta, pt, 1., cs);
            }
          }
        }

        float eff = 1.f, fake = 0.f, flatWeight = 1.f;
        const uint32_t weightMask = getTrackWeights(trackMask, ev.cent, vz, sign, pt, eta, phi, true, w, eff, fake, flatWeight);
        if (weightMask == 0) {
          continue;
        }
        if (TESTBIT(weightMask, kSystBase) && inPt0) {
          histos.fill(HIST("Prof_Weights_pT_type"), pt, 0, eff);
          histos.fill(HIST("Prof_Weights_pT_type"), pt, 1, fake);
          histos.fill(HIST("Prof_Weights_pT_type"), pt, 2, w[kSystBase]);
          fillFlatQA(sign, pt, eta, phi, w[kSystBase], (1.f - fake) / eff);
        }

        // reco, efficiency-corrected
        for (int ieta = 0; ieta < nEta; ++ieta) {
          if (eta <= etaLw[ieta] || eta > etaUp[ieta]) {
            continue;
          }
          for (int v = 0; v < kNSyst; ++v) {
            if (TESTBIT(weightMask, v)) {
              addTrack(sums[v][kRecoEffCorr], ptMask, ieta, pt, w[v], cs);
            }
          }
        }
      }
      flushTrackCounts();

      // --- forward detectors: charged primaries (truth) and amplitudes (reco) ---
      FwdSignal fwdTru, fwdReco;
      if (cfgFwdOpt.cfgFwd) {
        loadFwdCalib(coll.template bc_as<aod::BCsWithTimestamps>(), false);
        computeFwdTruth(mcParticles, fwdTru);
        computeFwdReco(coll, vz, fwdReco);
      }

      // --- <[pT]> and <N> per eta bin, <a> per forward bin ---
      for (int v = 0; v < kNSyst; ++v) {
        if (!TESTBIT(ev.mask, v)) {
          continue;
        }
        // x of every level: the reco N_ch and the reco centrality of the variation (also at generator level)
        // x on each axis; no centrality-axis fill without a valid centrality (not finite or < 0)
        const std::array<float, kNXAxes> xv = {nCh, ev.cent[v]};
        for (int l = 0; l < kNLevels; ++l) {
          const auto& h = hists.mean[v][l];
          for (int ipt = 0; ipt < ptRange.n; ++ipt) {
            const auto& s = sums[v][l][ipt];
            for (int ieta = 0; ieta < nEta; ++ieta) {
              const int y = etaIdx(ipt, ieta);
              const double n = s.wk[ieta][1];
              fillQMean(h.qMean, s, ieta, y, nCh);
              const double mpt = n > KFloatEpsilon ? s.pmwk[ieta][1][1] / n : std::numeric_limits<double>::quiet_NaN();
              for (int ax = 0; ax < kNXAxes; ++ax) {
                if (!h.mean[ax] || !(xv[ax] >= 0.f)) {
                  continue;
                }
                h.mean[ax]->Fill(xv[ax], y, kMeanN, n);
                if (std::isfinite(mpt)) {
                  h.mean[ax]->Fill(xv[ax], y, kMeanPt, mpt);
                }
              }
            }
          }
          const FwdSignal& fwd = (l == kGen) ? fwdTru : fwdReco;
          for (int ax = 0; ax < kNXAxes && cfgFwdOpt.cfgFwd; ++ax) {
            if (!h.fwdMean[ax] || !(xv[ax] >= 0.f)) {
              continue;
            }
            for (int k = 0; k < nFwd; ++k) {
              if (fwd.valid[k]) {
                h.fwdMean[ax]->Fill(xv[ax], k, fwd.ampl[k]);
              }
            }
          }
        }
      }
    }
  }
  PROCESS_SWITCH(RadialFlowDecorr, processMCMean, "process MC to calculate mean pt", cfgRunMCMean);

  // ===========================================================================
  // MC: fluctuations (C2, subevent, forward covariances) at three levels
  // ===========================================================================
  void processMCFluc(aod::McCollisions::iterator const&, McRecoCollisions const& recoCollisions,
                     aod::BCsWithTimestamps const&, aod::FT0s const&, aod::FV0As const&,
                     FilteredTCs const& mcTracks, aod::McParticles const& mcParticles)
  {
    const int64_t best = bestRecoCollision(recoCollisions);
    for (const auto& coll : recoCollisions) {
      if (coll.globalIndex() != best) {
        continue;
      }
      const auto tracks = mcTracks.sliceBy(tracksPerCollision, coll.globalIndex());
      histos.fill(HIST("hVtxZ"), coll.posZ());
      const int nGlobal = countGlobalTracks(tracks);
      const auto ev = isEventSelected(coll, tracks, nGlobal, maskAll);
      if (ev.mask == 0) {
        return;
      }
      const float nCh = nGlobal;
      const float multPV = coll.multNTracksPV();
      const float vz = coll.posZ();

      if (TESTBIT(ev.mask, kSystBase)) {
        histos.fill(HIST("hVtxZ_after_sel"), vz);
        histos.fill(HIST("hCentrality"), ev.cent[kSystBase]);
        histos.fill(HIST("Hist2D_globalTracks_PVTracks"), multPV, nCh);
        histos.fill(HIST("Hist2D_PVTracks_cent"), ev.cent[kSystBase], multPV);
      }
      for (int v = 0; v < kNSyst; ++v) {
        if (TESTBIT(ev.mask, v) && hists.nchCent[v]) {
          hists.nchCent[v]->Fill(ev.cent[v], nCh);
        }
      }

      for (int v = 0; v < kNSyst; ++v) {
        if (TESTBIT(ev.mask, v)) {
          resetSums(v);
        }
      }

      // --- truth sums: independent of the track cuts, copied to every selected variation ---
      PtSums& sumsTru = sums[kSystBase][kGen];
      if (!TESTBIT(ev.mask, kSystBase)) {
        for (int ipt = 0; ipt < ptRange.n; ++ipt) {
          sumsTru[ipt].reset();
        }
      }
      for (const auto& particle : mcParticles) {
        if (!isParticleSelected(particle) || !particle.isPhysicalPrimary()) {
          continue;
        }
        float pt = particle.pt(), eta = particle.eta();
        const uint32_t ptMask = ptRangeMask(pt);
        if (ptMask == 0) {
          continue;
        }
        const auto csTru = harmTerms(particle.phi());
        for (int ieta = 0; ieta < nEta; ++ieta) {
          if (eta <= etaLw[ieta] || eta > etaUp[ieta]) {
            continue;
          }
          addTrack(sumsTru, ptMask, ieta, pt, 1., csTru);
        }
      }
      for (int v = 1; v < kNSyst; ++v) {
        if (TESTBIT(ev.mask, v)) {
          for (int ipt = 0; ipt < ptRange.n; ++ipt) {
            sums[v][kGen][ipt] = sumsTru[ipt];
          }
        }
      }

      // --- reco sums ---
      std::array<float, kNSyst> w{};
      for (const auto& track : tracks) {
        const uint32_t trackMask = isTrackSelected(track, ev.mask);
        if (trackMask == 0) {
          continue;
        }
        float pt = track.pt();
        const uint32_t ptMask = ptRangeMask(pt);
        if (ptMask == 0) {
          continue;
        }
        const bool inPt0 = TESTBIT(ptMask, 0); // QA of range 0 only
        float eta = track.eta(), phi = track.phi();
        float sign = track.sign();
        if (TESTBIT(trackMask, kSystBase) && inPt0) {
          histos.fill(HIST("hPt"), pt);
          histos.fill(HIST("hEta"), eta);
          histos.fill(HIST("hPhi"), phi);
        }

        // reco level: every selected track, independent of the corrections
        const auto cs = harmTerms(phi);
        for (int ieta = 0; ieta < nEta; ++ieta) {
          if (eta <= etaLw[ieta] || eta > etaUp[ieta]) {
            continue;
          }
          for (int v = 0; v < kNSyst; ++v) {
            if (TESTBIT(trackMask, v)) {
              addTrack(sums[v][kReco], ptMask, ieta, pt, 1., cs);
            }
          }
        }

        float eff = 1.f, fake = 0.f, flatWeight = 1.f;
        const uint32_t weightMask = getTrackWeights(trackMask, ev.cent, vz, sign, pt, eta, phi, true, w, eff, fake, flatWeight);
        if (weightMask == 0) {
          continue;
        }
        if (TESTBIT(weightMask, kSystBase) && inPt0) {
          fillFlatQA(sign, pt, eta, phi, w[kSystBase], (1.f - fake) / eff);
        }

        // reco, efficiency-corrected
        for (int ieta = 0; ieta < nEta; ++ieta) {
          if (eta <= etaLw[ieta] || eta > etaUp[ieta]) {
            continue;
          }
          for (int v = 0; v < kNSyst; ++v) {
            if (TESTBIT(weightMask, v)) {
              addTrack(sums[v][kRecoEffCorr], ptMask, ieta, pt, w[v], cs);
            }
          }
        }
      }
      flushTrackCounts();

      // --- forward detectors: charged primaries (truth) and amplitudes (reco) ---
      FwdSignal fwdTru, fwdReco;
      if (cfgFwdOpt.cfgFwd) {
        loadFwdCalib(coll.template bc_as<aod::BCsWithTimestamps>(), false);
        computeFwdTruth(mcParticles, fwdTru);
        computeFwdReco(coll, vz, fwdReco);
      }

      // --- c2, c3, subevent correlators and forward covariances of every variation and level ---
      EventObs evObs;
      for (int v = 0; v < kNSyst; ++v) {
        if (!TESTBIT(ev.mask, v)) {
          continue;
        }
        // x of every level: the reco N_ch and the reco centrality of the variation (also at generator level)
        // x on each axis; no centrality-axis fill without a valid centrality (not finite or < 0)
        const std::array<float, kNXAxes> xv = {nCh, ev.cent[v]};
        for (int l = 0; l < kNLevels; ++l) {
          const FwdSignal* fwd = cfgFwdOpt.cfgFwd ? (l == kGen ? &fwdTru : &fwdReco) : nullptr;
          for (int ipt = 0; ipt < ptRange.n; ++ipt) {
            for (int ax = 0; ax < kNXAxes; ++ax) {
              const auto& h = hists.fluc[ax][v][l][ipt];
              if (!h.c2Sub2D || !(xv[ax] >= 0.f)) {
                continue; // axis not booked, or no valid centrality
              }
              computeEventObs(sums[v][l][ipt], v, l, fwd, nCh, ax, xv[ax], evObs, ipt);
              fillFluc(h, evObs, 1., xv[ax], ipt);
            }
          }
        }
      }
    }
  }
  PROCESS_SWITCH(RadialFlowDecorr, processMCFluc, "process MC to calculate pt fluc", cfgRunMCFluc);

  // ===========================================================================
  // DATA: build flattening maps (inclusive)
  // ===========================================================================
  void processGetDataFlat(AodCollisionsSel::iterator const& coll, aod::BCs const&, AodTracksSel const& tracks)
  {
    histos.fill(HIST("hVtxZ"), coll.posZ());
    const int nGlobal = countGlobalTracks(tracks);
    const auto ev = isEventSelected(coll, tracks, nGlobal, maskFlat);
    if (ev.mask == 0) {
      return;
    }
    const float nCh = nGlobal;
    const float multPV = coll.multNTracksPV();
    const float vz = coll.posZ();

    if (TESTBIT(ev.mask, kSystBase)) {
      histos.fill(HIST("hVtxZ_after_sel"), vz);
      histos.fill(HIST("hCentrality"), ev.cent[kSystBase]);
      histos.fill(HIST("Hist2D_globalTracks_PVTracks"), multPV, nCh);
      histos.fill(HIST("Hist2D_PVTracks_cent"), ev.cent[kSystBase], multPV);
    }
    for (int v = 0; v < kNSyst; ++v) {
      if (TESTBIT(ev.mask, v) && hists.nchCent[v]) {
        hists.nchCent[v]->Fill(ev.cent[v], nCh);
      }
    }

    std::array<float, kNSyst> w{};
    for (const auto& track : tracks) {
      const uint32_t trackMask = isTrackSelected(track, ev.mask);
      if (trackMask == 0) {
        continue;
      }
      float pt = track.pt();
      if (pt <= KPtMin || pt > KPtMax) { // map range
        continue;
      }
      float eta = track.eta(), phi = track.phi();
      float sign = track.sign();
      if (TESTBIT(trackMask, kSystBase)) {
        histos.fill(HIST("hPt"), pt);
        histos.fill(HIST("hEta"), eta);
        histos.fill(HIST("hPhi"), phi);
      }

      // efficiency weights only: the flattening map is what this pass measures
      float eff = 1.f, fake = 0.f, flatWeight = 1.f;
      const uint32_t weightMask = getTrackWeights(trackMask, ev.cent, vz, sign, pt, eta, phi, false, w, eff, fake, flatWeight);
      for (int v = 0; v < kNSyst; ++v) {
        if (TESTBIT(weightMask, v)) {
          fillFlatMap(hists.flat[v].maps, ev.cent[v], vz, sign, pt, eta, phi, w[v]);
        }
      }
    }
    flushTrackCounts();
  }
  PROCESS_SWITCH(RadialFlowDecorr, processGetDataFlat, "process data to calculate Flattening maps", cfgRunGetDataFlat);

  // ===========================================================================
  // DATA: mean pT
  // ===========================================================================
  void processDataMean(AodCollisionsSel::iterator const& coll, aod::BCsWithTimestamps const&, aod::FT0s const&, aod::FV0As const&, AodTracksSel const& tracks)
  {
    const int nGlobal = countGlobalTracks(tracks);
    const auto ev = isEventSelected(coll, tracks, nGlobal, maskAll);
    if (ev.mask == 0) {
      return;
    }
    const float nCh = nGlobal;
    const float multPV = coll.multNTracksPV();
    const float vz = coll.posZ();

    if (TESTBIT(ev.mask, kSystBase)) {
      histos.fill(HIST("hVtxZ_after_sel"), vz);
      histos.fill(HIST("hCentrality"), ev.cent[kSystBase]);
      histos.fill(HIST("Hist2D_globalTracks_PVTracks"), multPV, nCh);
      histos.fill(HIST("Hist2D_PVTracks_cent"), ev.cent[kSystBase], multPV);
    }
    for (int v = 0; v < kNSyst; ++v) {
      if (TESTBIT(ev.mask, v) && hists.nchCent[v]) {
        hists.nchCent[v]->Fill(ev.cent[v], nCh);
      }
    }

    for (int v = 0; v < kNSyst; ++v) {
      if (TESTBIT(ev.mask, v)) {
        resetSums(v);
      }
    }
    std::array<float, kNSyst> w{};
    for (const auto& track : tracks) {
      const uint32_t trackMask = isTrackSelected(track, ev.mask);
      if (trackMask == 0) {
        continue;
      }
      float p = track.p();
      float pt = track.pt();
      if (p < KFloatEpsilon) {
        continue;
      }
      const uint32_t ptMask = ptRangeMask(pt);
      if (ptMask == 0) {
        continue;
      }
      const bool inPt0 = TESTBIT(ptMask, 0); // QA of range 0 only
      float eta = track.eta(), phi = track.phi();
      float sign = track.sign();
      if (TESTBIT(trackMask, kSystBase) && inPt0) {
        histos.fill(HIST("hPt"), pt);
        histos.fill(HIST("hEta"), eta);
        histos.fill(HIST("hPhi"), phi);
      }

      float eff = 1.f, fake = 0.f, flatWeight = 1.f;
      const uint32_t weightMask = getTrackWeights(trackMask, ev.cent, vz, sign, pt, eta, phi, true, w, eff, fake, flatWeight);
      if (weightMask == 0) {
        continue;
      }
      if (TESTBIT(weightMask, kSystBase) && inPt0) {
        histos.fill(HIST("Prof_Weights_pt_eta_type"), pt, eta, 0, eff);
        histos.fill(HIST("Prof_Weights_pt_eta_type"), pt, eta, 1, fake);
        histos.fill(HIST("Prof_Weights_pt_eta_type"), pt, eta, 2, flatWeight);
        fillFlatQA(sign, pt, eta, phi, w[kSystBase], (1.f - fake) / eff);
      }

      const auto cs = harmTerms(phi);
      for (int ieta = 0; ieta < nEta; ++ieta) {
        if (eta <= etaLw[ieta] || eta > etaUp[ieta]) {
          continue;
        }
        for (int v = 0; v < kNSyst; ++v) {
          if (TESTBIT(weightMask, v)) {
            addTrack(sums[v][0], ptMask, ieta, pt, w[v], cs);
          }
        }
      }
    }
    flushTrackCounts();

    // --- forward detectors: gain-equalised amplitudes ---
    FwdSignal fwd;
    if (cfgFwdOpt.cfgFwd) {
      loadFwdCalib(coll.template bc_as<aod::BCsWithTimestamps>(), true);
      computeFwdReco(coll, vz, fwd);
    }

    // --- <[pT]> and <N> per eta bin, <a> per forward bin ---
    for (int v = 0; v < kNSyst; ++v) {
      if (!TESTBIT(ev.mask, v)) {
        continue;
      }
      const auto& h = hists.mean[v][0];
      // x on each axis; no centrality-axis fill without a valid centrality (not finite or < 0)
      const std::array<float, kNXAxes> xv = {nCh, ev.cent[v]};
      for (int ipt = 0; ipt < ptRange.n; ++ipt) {
        const auto& s = sums[v][0][ipt];
        for (int ieta = 0; ieta < nEta; ++ieta) {
          const int y = etaIdx(ipt, ieta);
          const double n = s.wk[ieta][1];
          fillQMean(h.qMean, s, ieta, y, nCh);
          const double mpt = n > KFloatEpsilon ? s.pmwk[ieta][1][1] / n : std::numeric_limits<double>::quiet_NaN();
          for (int ax = 0; ax < kNXAxes; ++ax) {
            if (!h.mean[ax] || !(xv[ax] >= 0.f)) {
              continue;
            }
            h.mean[ax]->Fill(xv[ax], y, kMeanN, n);
            if (std::isfinite(mpt)) {
              h.mean[ax]->Fill(xv[ax], y, kMeanPt, mpt);
            }
          }
        }
      }
      for (int ax = 0; ax < kNXAxes && cfgFwdOpt.cfgFwd; ++ax) {
        if (!h.fwdMean[ax] || !(xv[ax] >= 0.f)) {
          continue;
        }
        for (int k = 0; k < nFwd; ++k) {
          if (fwd.valid[k]) {
            h.fwdMean[ax]->Fill(xv[ax], k, fwd.ampl[k]);
          }
        }
      }
    }
  }
  PROCESS_SWITCH(RadialFlowDecorr, processDataMean, "process data to calculate mean pT", cfgRunDataMean);

  // ===========================================================================
  // DATA: fluctuations (C2, subevent, forward covariances) + Poisson bootstrap for Base
  // ===========================================================================
  void processDataFluc(AodCollisionsSel::iterator const& coll, aod::BCsWithTimestamps const&, aod::FT0s const&, aod::FV0As const&, AodTracksSel const& tracks)
  {
    const int nGlobal = countGlobalTracks(tracks);
    const auto ev = isEventSelected(coll, tracks, nGlobal, maskAll);
    if (ev.mask == 0) {
      return;
    }
    const float nCh = nGlobal;
    const float multPV = coll.multNTracksPV();
    const float vz = coll.posZ();

    if (TESTBIT(ev.mask, kSystBase)) {
      histos.fill(HIST("hVtxZ_after_sel"), vz);
      histos.fill(HIST("hCentrality"), ev.cent[kSystBase]);
      histos.fill(HIST("Hist2D_globalTracks_PVTracks"), multPV, nCh);
      histos.fill(HIST("Hist2D_PVTracks_cent"), ev.cent[kSystBase], multPV);
    }
    for (int v = 0; v < kNSyst; ++v) {
      if (TESTBIT(ev.mask, v) && hists.nchCent[v]) {
        hists.nchCent[v]->Fill(ev.cent[v], nCh);
      }
    }

    for (int v = 0; v < kNSyst; ++v) {
      if (TESTBIT(ev.mask, v)) {
        resetSums(v);
      }
    }
    std::array<float, kNSyst> w{};
    for (const auto& track : tracks) {
      const uint32_t trackMask = isTrackSelected(track, ev.mask);
      if (trackMask == 0) {
        continue;
      }
      float p = track.p();
      float pt = track.pt();
      if (p < KFloatEpsilon) {
        continue;
      }
      const uint32_t ptMask = ptRangeMask(pt);
      if (ptMask == 0) {
        continue;
      }
      const bool inPt0 = TESTBIT(ptMask, 0); // QA of range 0 only
      float eta = track.eta(), phi = track.phi();
      float sign = track.sign();
      if (TESTBIT(trackMask, kSystBase) && inPt0) {
        histos.fill(HIST("hPt"), pt);
        histos.fill(HIST("hEta"), eta);
        histos.fill(HIST("hPhi"), phi);
      }

      float eff = 1.f, fake = 0.f, flatWeight = 1.f;
      const uint32_t weightMask = getTrackWeights(trackMask, ev.cent, vz, sign, pt, eta, phi, true, w, eff, fake, flatWeight);
      if (weightMask == 0) {
        continue;
      }
      if (TESTBIT(weightMask, kSystBase) && inPt0) {
        fillFlatQA(sign, pt, eta, phi, w[kSystBase], (1.f - fake) / eff);
      }

      const auto cs = harmTerms(phi);
      for (int ieta = 0; ieta < nEta; ++ieta) {
        if (eta <= etaLw[ieta] || eta > etaUp[ieta]) {
          continue;
        }
        for (int v = 0; v < kNSyst; ++v) {
          if (TESTBIT(weightMask, v)) {
            addTrack(sums[v][0], ptMask, ieta, pt, w[v], cs);
          }
        }
      }
    }
    flushTrackCounts();

    // --- forward detectors: gain-equalised amplitudes ---
    FwdSignal fwd;
    if (cfgFwdOpt.cfgFwd) {
      loadFwdCalib(coll.template bc_as<aod::BCsWithTimestamps>(), true);
      computeFwdReco(coll, vz, fwd);
    }

    // --- Poisson bootstrap: one weight per sample per event ---
    std::array<double, KMaxBoot> poisW{};
    if (bootstrap.on) {
      for (int s = 0; s < bootstrap.n; ++s) {
        poisW[s] = rng.Poisson(1.0);
      }
    }

    // --- c2, c3, subevent correlators and forward covariances of every variation ---
    EventObs evObs;
    for (int v = 0; v < kNSyst; ++v) {
      if (!TESTBIT(ev.mask, v)) {
        continue;
      }
      // x on each axis; no centrality-axis fill without a valid centrality (not finite or < 0)
      const std::array<float, kNXAxes> xv = {nCh, ev.cent[v]};
      for (int ipt = 0; ipt < ptRange.n; ++ipt) {
        for (int ax = 0; ax < kNXAxes; ++ax) {
          const auto& h = hists.fluc[ax][v][0][ipt];
          const bool fillMain = h.c2Sub2D || h.fwdVar;                                  // axis booked (not with cfgReplicasOnly)
          const bool fillBoot = v == kSystBase && bootstrap.on && ax == bootstrap.axis; // bootstrap replicas of Base
          if ((!fillMain && !fillBoot) || !(xv[ax] >= 0.f)) {
            continue;
          }
          computeEventObs(sums[v][0][ipt], v, 0, cfgFwdOpt.cfgFwd ? &fwd : nullptr, nCh, ax, xv[ax], evObs, ipt);
          if (fillMain) {
            fillFluc(h, evObs, 1., xv[ax], ipt);
          }
          // N_ch replicas: filled at the coarse bin of N_ch with the deviations from the narrow-bin mean computed above
          for (int s = 0; s < bootstrap.n && fillBoot; ++s) {
            if (poisW[s] > 0.) {
              fillFluc(hists.boot[s][ipt], evObs, poisW[s], xv[ax], ipt);
            }
          }
        }
      }
    }
  }
  PROCESS_SWITCH(RadialFlowDecorr, processDataFluc, "process data to calculate fluc pT", cfgRunDataFluc);

  // ===========================================================================
  // Cut QA
  // ===========================================================================
  // On the unfiltered collisions and tracks (the analysis passes see only the filtered ones):
  // every quantity the Base selection cuts on, before and after it. The counters are not
  // filled here. N_ch is the number of tracks of the analysis track filter.
  void processCutQA(GeneralCollisions::iterator const& col, UnfilteredTracks const& tracks)
  {
    int nCh = 0;
    for (const auto& trk : tracks) {
      if (trk.isGlobalTrack() && trk.pt() > KPtMin && trk.pt() < KPtMax) {
        ++nCh;
      }
    }
    const float cent = getCentrality(col, cfgEvSel.cfgCentralityChoice);
    fillCutQAEvent(kQABefore, col, nCh, cent);
    const auto ev = isEventSelected(col, tracks, nCh, 1 << kSystBase, false);
    if (!TESTBIT(ev.mask, kSystBase)) {
      return;
    }
    fillCutQAEvent(kQAAfter, col, nCh, cent);
    for (const auto& trk : tracks) {
      fillCutQATrack(kQABefore, trk);
      if (TESTBIT(isTrackSelected(trk, 1 << kSystBase, false), kSystBase)) {
        fillCutQATrack(kQAAfter, trk);
      }
    }
  }
  PROCESS_SWITCH(RadialFlowDecorr, processCutQA, "QA of the event and track cut quantities before and after the Base selection", true);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  WorkflowSpec workflow{adaptAnalysisTask<RadialFlowDecorr>(cfgc)};
  return workflow;
}
