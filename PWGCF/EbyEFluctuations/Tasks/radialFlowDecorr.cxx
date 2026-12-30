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
#include <TProfile3D.h>
#include <TRandom3.h>
#include <TString.h>

#include <Rtypes.h>

#include <algorithm>
#include <array>
#include <bit>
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
  static constexpr int IntM = 4; // pT-moment order used in the sums (need m up to 3 for c3)
  static constexpr int IntK = 4; // weight-power order used in the sums (need k up to 3 for c3)

  static constexpr int NEtaHalfBinsMax = 10;              // cap on the narrow observable bins per side (|eta| < cfgCutEta)
  static constexpr int NEtaMax = 2 * NEtaHalfBinsMax + 1; // + index-0 full-range reference bin
  // Observable pT ranges (GeV/c), all filled in the same mean and fluctuation passes with every variation:
  // 0 = nominal (0.2, 3] (no suffix), 1 = (0.2, 5] (suffix _pt2, PtSuffix: its name from when a (0.5, 3] range
  // was _pt1, so that a name means the same range in old and new productions), 2 = (0.2, 10] (suffix _pt3). Tracks and MC particles are
  // selected in the map range [PtMin, PtMax] in every pass; each range is applied by ptRangeMask.
  // Every range edge is an edge of the efficiency-map pT axis (PtMapEdges) and of the flattening pT axis (pTAxis).
  static constexpr int NPtMax = 3;
  static constexpr int NFlatAxes = 6; // flattening weight maps: (centrality, v_z, sign, pT, eta, phi); raw maps add the weight-type axis
  static constexpr std::array<std::array<float, 2>, NPtMax> PtRanges = {{{0.2f, 3.f}, {0.2f, 5.f}, {0.2f, 10.f}}};
  static constexpr std::array<const char*, NPtMax> PtSuffix = {"", "_pt2", "_pt3"}; // object-name suffix of each pT range

  // Bootstrap: at most MaxBoot replicas on one x axis per job (cfgBootstrapAxis); all pT ranges of a replica in the
  // same registry, consecutive replicas filling histosBoot, histosBoot2, histosBoot3, histosBoot4 (NBootRegistries) of at most
  // MaxRegistryObjects objects each. init() stops the job if cfgNBootstrap replicas do not fit.
  static constexpr int MaxBoot = 60;
  static constexpr int MaxRegistryObjects = 512;
  static constexpr int NBootRegistries = 4;
  static constexpr int NHarmBoot = 7;                                                   // bootstrap replicas: momentum-weighted c_n for n = 1 ... NHarmBoot
  static constexpr uint32_t BootDnMask = (1u << static_cast<uint32_t>(NHarmBoot)) - 1u; // bootstrap replicas: pair-density harmonics d_1 ... d_KNHarmBoot (bit n - 1)
  static constexpr int NDnBoot = NHarmBoot;                                             // number of bits in BootDnMask
  // azimuthal-region pair maps (cfgPairRegions): near (|dphi| < pi/3), transverse (pi/3 <= |dphi| < 2pi/3), away
  static constexpr int NPhiRegMax = 72; // azimuthal bins of the region sums (cfgPairRegions: a multiple of 6, at most this)
  static constexpr int NPhiRegMult = 6; // so that pi/3 and 2pi/3 are whole bin distances
  static constexpr int NHarmPWMax = 12; // cfgPairRegions with cfgAziTA: pair-weighted c_1 ... c_cfgNHarmPW (Base, N_ch axis), at most this
  static constexpr int NHarmPWBoot = 3; // pair-weighted c_1 ... c_3 in the bootstrap replicas
  static constexpr int NHarmPWVar = 1;  // pair-weighted c_1 in the DATA variations and in Base on the centrality axis
  enum EPairRegion { RegNear = 0,
                     RegTrans,
                     RegAway,
                     NPairRegions };

  static constexpr float FloatEpsilon = 1e-6f;
  static constexpr float EtaEdgeTolerance = 1e-3f; // slack for cfgCutEta being an integer multiple of the bin width
  static constexpr float BinOffset = 0.5f;
  static constexpr float PhiMin = 0.f;
  static constexpr int NbinsZvtx = 240;
  static constexpr float ZvtxMin = -12.f;
  static constexpr float ZvtxMax = 12.f;
  static constexpr int NbinsPt = 200;
  static constexpr float PtMin = 0.15f;
  static constexpr float PtMax = 10.f;
  static constexpr float EtaMin = -1.2f;
  static constexpr float EtaMax = 1.2f;
  static constexpr int NbinsPhi = 64;
  static constexpr int NbinsPhiFlat = 32;        // flattening maps: 0.196 rad; edges 6 and 8 (1.178, 1.571 rad) bracket the inner-ITS hole
  static constexpr float FlatCentMax = 89.99f;   // flattening maps: centrality above 90% (cfgCentMax > 90) is put into the last bin
  static constexpr float FlatVzBinWidth = 2.f;   // flattening maps: v_z bins over the loosest v_z cut (Vz12); the v_z cuts are bin edges
  static constexpr float FlatEtaBinWidth = 0.1f; // flattening maps: eta bins over |eta| < cfgCutEta
  static constexpr int MinTracks = 2;            // an event is used with at least this many selected tracks
  // azimuthal harmonics n = 1 ... NHarm (index ih = n - 1) of the pair maps. C_TA = (C_T + 2 C_A)/3 = c_0 + sum_n beta_n c_n
  // uses n = 1, 5, 7 (beta_n = 0 for every n divisible by 2 or 3); the others are kept for the region-ratio cross-check
  static constexpr int NHarm = 7;
  static constexpr int NHarmComp = 4;      // per harmonic: {Re, Im} of sum w pT e^{in phi} and of sum w e^{in phi}
  static constexpr int NQMeanNchBins = 40; // coarse N_ch axis of the recentering offsets (acceptance effects, weakly N_ch dependent)
  static constexpr int NbinsEtaRes = 100;
  static constexpr int NbinsEtaFine = 20;
  static constexpr float EtaFineMax = 1.f;
  // occupancy QA axis
  static constexpr int NbinsOccQA = 150;
  static constexpr float OccQAMax = 15000.f;

  enum ECentralityEstimator {
    CentFT0C = 1,
    CentFT0M = 2,
    CentFDDM = 3,
    CentFV0A = 4
  };
  enum SystemType {
    PbPb = 1,
    NeNe = 2,
    OO = 3,
    kpp = 4
  };
  enum EITSLayerCut {
    ITSLayerAuto = -1, // nominal: pp kIsGoodITSLayer0123, other systems kIsGoodITSLayersAll
    ITSLayerNone = 0,
    ITSLayer3 = 1,
    ITSLayer0123 = 2,
    ITSLayersAll = 3
  };
  // Histogram level: DATA uses level 0 only; MC fills truth, reco and efficiency-corrected reco.
  enum ELevel {
    Gen = 0,
    Reco,
    RecoEffCorr,
    NLevels
  };
  // Last axis of the multi-dimensional objects.
  enum EMeanObs { // Prof_Mean_Nch_etabin_obs
    MeanPt = 0,   // <[pT]>: event average of sum w pT / sum w (the reference of the fluctuation pass)
    MeanN,        // <N> = <sum w>
    MeanSumPt,    // <sum w pT>: with MeanN the track-weighted mean <sum w pT> / <sum w> (not used by the fluctuation pass)
    NMeanObs
  };
  enum EFlucObs {   // Prof_Obs_Nch_etabin_obs
    ObsN = 0,       // N(eta), efficiency-corrected
    ObsMeanPt,      // [pT](eta)
    ObsC2,          // c2 within the bin
    ObsC3,          // c3 within the bin
    ObsC2Sub,       // <d[pT]_A d[pT]_C>, mirror pair, at the A bin
    ObsC3SubUnused, // not filled (three-particle mirror correlator removed; the bin is kept so that the layout is unchanged)
    ObsNPairs,      // W^2 - sum w^2: (efficiency-weighted) number of distinct pairs N(N - 1) in the bin
    NFlucObs
  };
  enum EEffCat {        // efficiency maps h3_* (centrality, pT, eta)
    EffAllPrim = 0,     // charged primaries of the MC collision
    EffRecoMatchedPrim, // reco tracks of primaries of the same MC collision, at the MC pT and eta
    EffAllReco,
    EffRecoSec,       // secondaries of the same MC collision
    EffRecoOtherColl, // particles of another MC collision (pile-up, wrong association)
    EffRecoFake,      // reco tracks without MC label
    NEffCat
  };
  inline static const std::array<std::string, NEffCat> effMapName = {
    "h3_AllPrimary", "h3_RecoMatchedToPrimary", "h3_AllReco", "h3_RecoUnMatchedToPrimary_Secondary",
    "h3_RecoUnMatchedToPrimary_OtherCollision", "h3_RecoUnMatchedToPrimary_Fake"};
  enum ETrackOrigin { // MCQA/Hist3D_Nch_pT_origin
    OriginPrimary = 0,
    OriginSecondary,
    OriginOtherColl,
    OriginNoLabel,
    NOrigin
  };
  enum EFlatType { // hFlatMaps
    FlatRaw = 0,   // flattening passes: filled with cfgEff off
    FlatEffWtd,    // (1 - fake) / eff (Base, QA of the mean and fluctuation passes)
    FlatWtd,       // all weights of the pass (flattening passes: filled with cfgEff on)
    NFlatType
  };
  // Event cut flow (hEvtCount, x axis); the last two bins count selected events only
  enum EEvtCut {
    EvAll = 0,
    EvSel8,
    EvVtxZ, // |z_vtx| below the loosest cut of the active variations
    EvGoodZvtx,
    EvTFBorder,
    EvITSROFBorder,
    EvVertexITSTPC,
    EvVtxZVar, // |z_vtx| cut of the variation
    EvSameBunch,
    EvTimeRange,
    EvITSLayer,
    EvAddPileup,
    EvVariationCut,
    EvCent,           // valid centrality, 0 <= cent < cfgCentMax (estimator of the variation)
    EvMinTracks,      // at least MinTracks selected tracks
    EvInfoPrevRof,    // selected events passing kNoHighMultCollInPrevRof
    EvInfoOccUnknown, // selected events with occupancy < 0 (time-frame border)
    NEvCut
  };
  // Track cut flow (hTrkCount, x axis)
  enum ETrkCut {
    TrkAll = 0,
    TrkSign,
    TrkHasColl,
    TrkPVContrib,
    TrkPtEta,
    TrkGlobal, // global-track flags other than the varied cuts (TrkFlagsFixed)
    TrkITS,
    TrkITSChi2,
    TrkCrossedRows,
    TrkCrossedRowsFindable,
    TrkTPC,
    TrkTPCChi2,
    TrkDCAxy,
    TrkDCAz,
    TrkVariationCut,
    TrkWeight,           // valid efficiency (and flattening) weight: used
    TrkInfoGlobalDiffer, // Base: explicit nominal selection of the varied global-track cuts != isGlobalTrack() (must stay 0)
    NTrkCut
  };

  // Cut QA (processCutQA): each quantity the Base selection cuts on, before and after it.
  enum ECutQAStage {
    QABefore = 0, // events: all collisions; tracks: all tracks of the selected events
    QAAfter,      // Base-selected events / tracks
    NQAStage
  };
  enum ECutQAEvt1D {
    QAVtxZ = 0,
    QACent,
    QAOccupancy,
    NQAEvt1D
  };
  enum ECutQAEvt2D {
    QANchNPV = 0,
    QANchCent,
    NQAEvt2D
  };
  enum ECutQATrk1D {
    QAPt = 0,
    QAEta,
    QAItsNCls,
    QAItsChi2,
    QATpcNClsFound,
    QATpcCrossedRows,
    QATpcCrossedRowsOverFindable,
    QATpcChi2,
    NQATrk1D
  };
  enum ECutQATrk2D {
    QADcaXYPt = 0,
    QADcaZPt,
    NQATrk2D
  };

  // Systematic variations (nominal: tighter | looser), each booked on the 1% centrality axis only. Base is the
  // nominal measurement. The cut values are the K* constants below; only the occupancy limits are configurable.
  // Tracks: the filter keeps the global-track flags (track-selection itsMatching = 1, dcaSetup = 0) except those of
  // the varied global-track cuts (TrkFlagsFixed); these are applied per variation, with the global-track values in
  // the nominal: crossed rows >= 70, crossed rows / findable >= 0.8, itsChi2NCl <= 36, tpcChi2NCl <= 4,
  // |DCAxy| <= 0.0105 + 0.0350 / pT^1.1 cm (7 sigma), |DCAz| <= 2 cm. The nominal selection is therefore the global
  // track of before, plus the cuts of this task (TrkInfoGlobalDiffer counts Base tracks where it is not).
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
  //   EffpTDep | EffpTDepUp : efficiency scaled by -10% | +10% at 0.2 GeV/c (EffVarPtAnchor), linearly to 0 at
  //               10 GeV/c; Base maps
  //   Flat      : no flattening weights (DATA and MC): the Base selection with the efficiency weights only
  // Every variation keeps events with a valid centrality 0 <= cent < cfgCentMax in its own estimator (Cent: FT0M).
  enum ESystType {
    SystBase = 0,
    SystCent,
    SystChi2TPC2,
    SystChi2TPC,
    SystNCrossed80,
    SystNCrossed90,
    SystNCrossed60,
    SystNTPC,
    SystNTPC60,
    SystCrFind09,
    SystCrFind07,
    SystDCAz1,
    SystDCAz3,
    SystDCAxy5,
    SystDCAxy10,
    SystITSChi2Max25,
    SystITSChi2Max49,
    SystNITS6,
    SystNITS,
    SystITSLayer,
    SystPileup,
    SystPileup6,
    SystVz,
    SystVz12,
    SystOccupancy,
    SystEffPtDep,
    SystEffPtDepUp,
    SystFlat,
    NSyst
  };
  inline static const std::array<std::string, NSyst> systName = {
    "Base", "systCent", "systChi2TPC2", "systChi2TPC", "systNCrossed80", "systNCrossed90",
    "systNCrossed60", "systNTPC", "systNTPC60", "systCrFind09", "systCrFind07", "systDCAz1",
    "systDCAz3", "systDCAxy5", "systDCAxy10", "systITSChi2Max25", "systITSChi2Max49", "systNITS6",
    "systNITS", "systITSLayer", "systPileup", "systPileup6", "systVz", "systVz12",
    "systOccupancy", "systEffpTDep", "systEffpTDepUp", "systFlat"};
  static constexpr uint32_t AllSystMask = (1u << NSyst) - 1; // 28 bits: fits the int cfgSystMask
  static constexpr int NSystPerRegistry = 6;                 // variations 1..27 over 5 registries (1-6, 7-12, 13-18, 19-24, 25-27)
  // Global-track flags kept by the track filter: all but those of the global-track cuts applied per variation
  // flagtype (uint16_t) is promoted to int in bitwise expressions: the bits are combined as uint32_t
  static constexpr o2::aod::track::TrackSelectionFlags::flagtype TrkFlagsFixed = static_cast<o2::aod::track::TrackSelectionFlags::flagtype>(
    static_cast<uint32_t>(o2::aod::track::TrackSelectionFlags::kGlobalTrack) &
    ~(static_cast<uint32_t>(o2::aod::track::TrackSelectionFlags::kTPCCrossedRows) | static_cast<uint32_t>(o2::aod::track::TrackSelectionFlags::kTPCCrossedRowsOverNCls) |
      static_cast<uint32_t>(o2::aod::track::TrackSelectionFlags::kTPCChi2NDF) | static_cast<uint32_t>(o2::aod::track::TrackSelectionFlags::kITSChi2NDF) |
      static_cast<uint32_t>(o2::aod::track::TrackSelectionFlags::kDCAxy) | static_cast<uint32_t>(o2::aod::track::TrackSelectionFlags::kDCAz)));
  // Global-track values of the varied cuts (Common/Core/TrackSelectionDefaults.cxx, Run 3, dcaSetup = 0)
  static constexpr int GlobalCrossedRows = 70;
  static constexpr float GlobalCrossedRowsFindable = 0.8f;
  static constexpr float GlobalTpcChi2 = 4.f;
  static constexpr float GlobalItsChi2 = 36.f;
  static constexpr float DcaXyP0 = 0.0105f; // |DCAxy| <= DcaXyP0 + DcaXyP1 / pT^DcaXyPow (cm), 7 sigma
  static constexpr float DcaXyP1 = 0.0350f;
  static constexpr float DcaXyPow = 1.1f;
  static constexpr float GlobalDcaZ = 2.f;
  // Cut of each variation (fixed; the occupancy limits are configurables, cfgSystOccMax*).
  static constexpr int SystCentralityChoice = 2;           // Cent: FT0M
  static constexpr float SystChi2TPC2Cut = 2.f;            // Chi2TPC2: tpcChi2NCl < 2 (nominal 2.5)
  static constexpr float SystChi2TPCCut = 3.f;             // Chi2TPC: tpcChi2NCl < 3
  static constexpr int SystCrossedRows80 = 80;             // NCrossed80: tpcNClsCrossedRows >= 80 (nominal 70)
  static constexpr int SystCrossedRows90 = 90;             // NCrossed90: >= 90
  static constexpr int SystCrossedRows60 = 60;             // NCrossed60: >= 60
  static constexpr int SystTPCcluster = 80;                // NTPC: tpcNClsFound >= 80 (nominal 70)
  static constexpr int SystTPCcluster60 = 60;              // NTPC60: >= 60
  static constexpr float SystCrossedRowsFindable09 = 0.9f; // CrFind09: crossed rows / findable >= 0.9 (nominal 0.8)
  static constexpr float SystCrossedRowsFindable07 = 0.7f; // CrFind07: >= 0.7
  static constexpr float SystDcaZ1 = 1.f;                  // DCAz1: |DCAz| < 1 cm (nominal 2 cm)
  static constexpr float SystDcaZ3 = 3.f;                  // DCAz3: |DCAz| < 3 cm
  static constexpr float SystDcaXyScale5 = 5.f / 7.f;      // DCAxy5: 5 sigma instead of the global-track 7 sigma
  static constexpr float SystDcaXyScale10 = 10.f / 7.f;    // DCAxy10: 10 sigma
  static constexpr float SystITSChi2Max25Cut = 25.f;       // ITSChi2Max25: itsChi2NCl <= 25 (nominal 36)
  static constexpr float SystITSChi2Max49Cut = 49.f;       // ITSChi2Max49: itsChi2NCl <= 49
  static constexpr int SystITScluster6 = 6;                // NITS6: itsNCls >= 6 (nominal 5)
  static constexpr int SystITScluster4 = 4;                // NITS: itsNCls >= 4
  static constexpr float EffVarPercent = 10.f;             // EffpTDep | EffpTDepUp: efficiency scaled by -/+ 10% at EffVarPtAnchor
  static constexpr float EffVarPtAnchor = 0.2f;            // full variation at 0.2 GeV/c (lowest observable range edge)
  static constexpr float EffVarPtZero = 10.f;              // variation falls linearly to 0 at 10 GeV/c
  static constexpr float SystVtxZCut = 8.f;                // Vz: |z_vtx| < 8 cm (nominal 10 cm)
  static constexpr float SystVtxZCutLoose = 12.f;          // Vz12: |z_vtx| < 12 cm
  static constexpr float SystPupnSigStep = 1.f;            // Pileup | Pileup6: n-sigma bands narrower | wider by 1
  static constexpr double MinBandEntries = 50.;            // n-sigma band bins with fewer flattening-pass events apply no band cut

  // Output folder of a variation (Base keeps the top level).
  static std::string systPrefix(int v) { return v == SystBase ? std::string{} : systName[v] + "/"; }
  // Suffix appended to every CCDB object path of a variation.
  static std::string systSuffix(int v) { return v == SystBase ? std::string{} : "_" + systName[v]; }
  // Variation whose efficiency map v uses: the Base map for Cent, Pileup6, Vz, Vz12, EffpTDep, EffpTDepUp (scaled
  // when applied) and Flat; its own for the others (track cuts, ITSLayer, Pileup, Occupancy).
  static constexpr int effSource(int v)
  {
    const bool base = v == SystCent || v == SystPileup6 || v == SystVz || v == SystVz12 || v == SystEffPtDep || v == SystEffPtDepUp || v == SystFlat;
    return base ? static_cast<int>(SystBase) : v;
  }
  // Variation whose flattening map v uses: none (-1) for Flat, the Base map for Pileup6, Vz, EffpTDep and
  // EffpTDepUp, its own for the others (Cent: binned in its own estimator; Vz12: events outside the Base v_z range).
  static constexpr int flatSource(int v)
  {
    if (v == SystFlat) {
      return -1;
    }
    const bool base = v == SystPileup6 || v == SystVz || v == SystEffPtDep || v == SystEffPtDepUp;
    return base ? static_cast<int>(SystBase) : v;
  }

  static constexpr float InvalidCentrality = -1.0f;

  // Observable eta binning, filled at init(): index 0 = full-range reference bin.
  std::vector<float> etaLw;
  std::vector<float> etaUp;
  int nEta = 9; // active eta-bin count (set in init())
  // Observable pT ranges (set in init()). Profiles with an eta-bin index axis carry the range as
  // blocks of that axis, index ipt * (nEta + 1) + ieta (etaIdx); the (eta, eta) maps of
  // range ipt > 0 are separate profiles with the suffix _pt<ipt>.
  struct {
    int n = 1;         // number of ranges
    uint32_t mask = 1; // fluctuation pass: ranges booked and filled (cfgPtRangeMask)
    std::array<float, NPtMax> lo{};
    std::array<float, NPtMax> hi{};
  } ptRange;
  int etaIdx(int ipt, int ieta) const { return ipt * (nEta + 1) + ieta; }
  bool ptRangeOn(int ipt) const { return TESTBIT(ptRange.mask, ipt); }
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
  static std::string ptSuffix(int ipt) { return PtSuffix[ipt]; }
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
  int itsLayerNom = ITSLayersAll;
  int itsLayerVar = ITSLayer0123;
  int occupancyMax = 0;     // Occupancy variation cut of this system
  float pupNSigma = 5.f;    // width of the n-sigma pile-up bands of this system
  float vzMaxActive = 10.f; // loosest |z_vtx| cut of the active variations (set in init())
  int nchWidth = 10;        // N_ch bin width of the observables of this system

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
    Configurable<int> cfgSystMask{"cfgSystMask", static_cast<int>(AllSystMask), "Bitmask of active variations, bit i = ESystType i: 0 Base (always on in the efficiency and flattening passes; may be off in mean/fluctuation split groups, the bootstrap needs it), 1 Cent, 2 Chi2TPC2, 3 Chi2TPC, 4 NCrossed80, 5 NCrossed90, 6 NCrossed60, 7 NTPC, 8 NTPC60, 9 CrFind09, 10 CrFind07, 11 DCAz1, 12 DCAz3, 13 DCAxy5, 14 DCAxy10, 15 ITSChi2Max25, 16 ITSChi2Max49, 17 NITS6, 18 NITS, 19 ITSLayer, 20 Pileup, 21 Pileup6, 22 Vz, 23 Vz12, 24 Occupancy, 25 EffpTDep, 26 EffpTDepUp, 27 Flat"};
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
    Configurable<int> cfgNchBinWidthPbPb{"cfgNchBinWidthPbPb", 10, "N_ch bin width (tracks) of the observables, PbPb; Mean and Fluc passes must use the same value"};
    Configurable<int> cfgNchBinWidthOO{"cfgNchBinWidthOO", 1, "N_ch bin width (tracks) of the observables, OO and NeNe"};
    Configurable<int> cfgNchBinWidthPP{"cfgNchBinWidthPP", 1, "N_ch bin width (tracks) of the observables, pp"};
    Configurable<int> cfgBootNchBinWidthPbPb{"cfgBootNchBinWidthPbPb", 40, "N_ch bin width of the N_ch-axis bootstrap replicas, PbPb: an integer multiple of cfgNchBinWidthPbPb"};
    Configurable<int> cfgBootNchBinWidthOO{"cfgBootNchBinWidthOO", 5, "N_ch bin width of the N_ch-axis bootstrap replicas, OO and NeNe: an integer multiple of cfgNchBinWidthOO"};
    Configurable<std::string> cfgMeanTag{"cfgMeanTag", "", "Fluc: tag of the mean-pass objects read, Job2_DataMean_<tag> / Job2_MCMean_<tag> (empty: Job2_DataMean / Job2_MCMean), e.g. for a cross-check with another N_ch binning; the efficiency and flattening maps stay those of cfgCCDBUserPath"};
    Configurable<int> cfgBootNchBinWidthPP{"cfgBootNchBinWidthPP", 1, "N_ch bin width of the N_ch-axis bootstrap replicas, pp: an integer multiple of cfgNchBinWidthPP"};
  } cfgNch;

  Configurable<int> cfgSys{"cfgSys", 1, "Which collision system? 1-->PbPb, 2-->NeNe, 3-->OO, 4-->pp"};
  Configurable<int> cfgNBootstrap{"cfgNBootstrap", 20, "Number of Poisson bootstrap samples (Base, DataFluc only); at most 36 with the three pT ranges and cfgAziTA (52 profiles per replica, 9 per registry, 4 registries), 28 with cfgPairRegions (73 per replica, 7 per registry); more with fewer ranges in cfgPtRangeMask"};
  Configurable<int> cfgBootstrapAxis{"cfgBootstrapAxis", 2, "x axis of the bootstrap replicas: 0 none, 1 N_ch (mean of the same N_ch bin), 2 centrality in 1% bins (mean of the same centrality bin)"};
  Configurable<int> cfgBootstrapFirst{"cfgBootstrapFirst", 0, "Index of the first replica in the object names (_sample<cfgBootstrapFirst + s>), so that replica jobs merge without name clashes; with a fixed cfgBootstrapSeed the Poisson stream is seeded with cfgBootstrapSeed + cfgBootstrapFirst, so wagons with different values are independent"};
  Configurable<bool> cfgReplicasOnly{"cfgReplicasOnly", false, "DataFluc: Base selection and the bootstrap replicas only (no Base or variation profiles, no QA maps; the counters are kept)"};
  Configurable<bool> cfgCentAxis{"cfgCentAxis", true, "Fluc: Base observables also versus centrality (1% bins), with the mean of the same centrality bin (the variations are on the centrality axis only; the mean pass books the centrality means always)"};
  Configurable<int> cfgBootstrapSeed{"cfgBootstrapSeed", 0, "TRandom3 seed for bootstrap (0 = machine-random per job)"};

  Configurable<bool> cfgFlat{"cfgFlat", false, "Whether to use flattening weights"};
  Configurable<bool> cfgFlatPerRun{"cfgFlatPerRun", false, "Mean/fluctuation passes: flattening weights of each run, from <Job1_DataFlatMaps|Job1_MCFlatMaps>_run<run number><variation suffix> (MC: the anchor run). The run-integrated map is still read at init (variation check, n-sigma pile-up bands) and is used, with a warning, for a run without a usable map of its own"};
  Configurable<float> cfgFlatWeightMax{"cfgFlatWeightMax", 10.f, "Largest flattening weight: weights above it are set to it (nearly empty phi bins of a filled row); <= 0: no limit"};
  Configurable<bool> cfgEff{"cfgEff", false, "Whether to use Efficiency weights"};
  // observables: azimuthal filters, pair-weighted region maps and the pT ranges of the fluctuation pass
  struct : ConfigurableGroup {
    Configurable<bool> cfgAziTA{"cfgAziTA", true, "Mean: recentering offsets <q_n>, <o_n>; Fluc: C_TA map (transverse + away-side azimuthal regions, momentum-weighted harmonics n = 1, 5, 7) and dipole map c_1; Base: c_n and pair-density d_n maps, n = 1-7"};
    Configurable<int> cfgPtRangeMask{"cfgPtRangeMask", 7, "Fluc: pT ranges booked and filled, bit i = range i (1: (0.2, 3], 2: (0.2, 5], 4: (0.2, 10]; 7 = all). Jobs with disjoint masks (each range in exactly one) merge to the full output. The mean pass always fills all ranges"};
    Configurable<int> cfgPairRegions{"cfgPairRegions", 0, "Fluc: number of azimuthal bins (a multiple of 6, at most 72; 0 = off) of the pair sums in the near, transverse and away regions, booked with the pair-weighted C2Sub and c_n maps (c_n with cfgAziTA, from the raw, not recentred, vectors): Base on N_ch with c_1 ... c_cfgNHarmPW, Base and the DATA variations on centrality with c_1, the bootstrap replicas with c_1 ... c_3"};
    Configurable<int> cfgNHarmPW{"cfgNHarmPW", 12, "Fluc with cfgPairRegions and cfgAziTA: pair-weighted c_n of Base on the N_ch axis for n = 1 ... cfgNHarmPW (1 to 12; each harmonic is one map per pT range)"};
  } cfgObs;

  Configurable<std::string> cfgCCDBurl{"cfgCCDBurl", "https://alice-ccdb.cern.ch", "ccdb url"};
  Configurable<std::string> cfgCCDBUserPath{"cfgCCDBUserPath", "/Users/s/somadutt", "Base CCDB path"};

  // --- axes --------------------------------------------------------------------
  AxisSpec centAxis1Per{100, 0.0, 100.0, "Centrality (%)"};                                            // also the centrality x axis of the means and observables
  AxisSpec multQAAxis{1, 0., 1., "Nch", "Nch"};                                                        // QA (N_PV correlations)
  AxisSpec nchAxisQMean{1, 0., 1., "N_{ch}"};                                                          // recentering offsets, NQMeanNchBins over the N_ch range
  AxisSpec nchAxisObs{1, 0., 1., "N_{ch}"};                                                            // every observable (bins of nchWidth)
  AxisSpec nchAxisBoot{1, 0., 1., "N_{ch}"};                                                           // N_ch-axis bootstrap replicas (cfgBootNchBinWidth*)
  AxisSpec centAxisEff{{0., 5., 10., 20., 30., 40., 50., 60., 70., 80., 90., 100.}, "Centrality (%)"}; // efficiency maps

  // Flattening maps: (centrality, v_z, sign, pT, eta, phi); v_z and eta are built in init() from cfgVtxZCut and cfgCutEta
  AxisSpec centAxisFlat{{0., 20., 40., 60., 80., 90.}, "centrality (%)"}; // 20% bins to 80%, then 80-90% (the phi acceptance varies slowly with centrality)
  AxisSpec vzFlatAxis{1, 0., 1., "v_{z} (cm)"};
  AxisSpec chgAxis{2, -2., 2.}; // flattening maps: charge -1, +1
  // One fixed pT axis for every weight map (efficiency, fake, secondary, other-collision, flattening) and the
  // pT weight QA. The map passes fill [PtMin, PtMax], so the 0-0.15 bin stays empty by construction.
  static constexpr std::array<double, 22> PtMapEdges = {0., 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1., 1.2, 1.4, 1.6, 1.8, 2., 2.5, 3., 3.5, 4., 5., 7., 10.};
  static std::vector<double> effPtEdges() { return {PtMapEdges.begin(), PtMapEdges.end()}; }
  // flattening maps: a coarser pT axis whose edges are a subset of PtMapEdges (the phi acceptance varies slowly with pT);
  // the first bin holds 0.15-0.2 GeV/c (the map range starts at PtMin)
  AxisSpec pTAxis{{0., 0.2, 0.5, 1., 3., 5., 10.}, "p_{T} (GeV/c)"};
  AxisSpec phiAxis{NbinsPhiFlat, PhiMin, TwoPI, "#phi"}; // flattening maps

  // flattening maps: FlatEtaBinWidth bins over |eta| < cfgCutEta (only reco tracks enter; the efficiency maps have
  // their own axis to |eta| = 1 for the truth-reco migration)
  AxisSpec etaFlatAxis{1, 0., 1., "#eta"};

  // etaAxis (physical) and etaBinAxis (integer index) follow the observable
  // binning and are rebuilt in init(). Placeholders here.
  AxisSpec etaAxis{9, -0.9, 0.9, "#eta"};
  AxisSpec etaBinAxis{10, -0.5, 9.5, "#eta bin Number"};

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

  // histos: Base and QA; histosPair: the Base pair-weighted maps; histosBoot: bootstrap replicas; histosSystA-E: the variations,
  // NSystPerRegistry per registry (a registry holds at most 512 objects).
  HistogramRegistry histos{"Histos", {}, OutputObjHandlingPolicy::AnalysisObject};
  HistogramRegistry histosBoot{"HistosBoot", {}, OutputObjHandlingPolicy::AnalysisObject};
  HistogramRegistry histosBoot2{"HistosBoot2", {}, OutputObjHandlingPolicy::AnalysisObject};
  HistogramRegistry histosBoot3{"HistosBoot3", {}, OutputObjHandlingPolicy::AnalysisObject};
  HistogramRegistry histosBoot4{"HistosBoot4", {}, OutputObjHandlingPolicy::AnalysisObject};
  HistogramRegistry histosPair{"HistosPair", {}, OutputObjHandlingPolicy::AnalysisObject}; // Base pair-weighted maps (cfgPairRegions)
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
      case 2:
        return histosBoot3;
      default:
        return histosBoot4;
    }
  }

  HistogramRegistry& reg(int v)
  {
    if (v == SystBase) {
      return histos;
    }
    switch ((v - 1) / NSystPerRegistry) {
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
    XNch = 0,
    XCent,
    NXAxes
  };
  // name or title of a profile on x axis ax: the N_ch one with "_Nch_" -> "_Cent_" and ";N_{ch};" -> ";centrality (%);"
  static std::string onXAxis(std::string str, int ax)
  {
    if (ax != XCent) {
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
    std::array<TAxis, NFlatAxes> axes;
    std::vector<float> w;
    // weight at x, 0 outside the axes (the upper edge itself belongs to the last bin)
    [[nodiscard]] float get(const std::array<double, NFlatAxes>& x) const
    {
      std::size_t idx = 0;
      for (int i = 0; i < NFlatAxes; ++i) {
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
    // mean pass, per x axis (EXAxis) and level: <[pT]> and <N> vs (x, eta bin)
    std::array<std::array<TProfile3D*, NLevels>, NXAxes> pmean{};
    std::array<TProfile3D*, NLevels> pqmean{}; // recentering offsets <q_n>, <o_n> vs N_ch on both axes (nullptr: no recentering)
  };
  std::array<SystInputs, NSyst> inputs{};
  // cfgFlatPerRun: path (without the run and variation suffixes) and directory of the flattening maps of the mean or
  // fluctuation pass, the variations whose own map was loaded at init, and the run of the maps in inputs[].hFlat
  // (-1: the run-integrated maps of init); flatInteg keeps the run-integrated maps for runs without their own
  std::string flatPath, flatDir;
  uint32_t flatSources = 0;
  int flatRun = -1;
  std::array<std::shared_ptr<const FlatWeights>, NSyst> flatInteg{};

  // mean +- n sigma of N_ch per bin of x (centrality or N_PV), from the flattening pass
  struct NSigmaBand {
    std::vector<std::pair<float, float>> meanRms; // per bin of x; rms < 0 for an empty bin
    float xMin = 0.f, xMax = 0.f;
    bool applied = false;
  };
  enum EPileupBand {
    BandCent = 0,
    BandPV,
    NBands
  };
  std::array<NSigmaBand, NBands> pileupBands{};

  // --- per-variation histograms, filled through pointers (HIST() needs names known at compile time) ---
  struct EffHists {
    std::array<std::shared_ptr<TH3>, NEffCat> maps{}; // (centrality, pT, eta), one per EEffCat
  };
  struct FlatHists {
    std::shared_ptr<THnSparse> maps; // flattening passes: (centrality, v_z, sign, pT, eta, phi, EFlatType)
    std::shared_ptr<THnSparse> qa;   // Base, mean and fluctuation passes: (sign, pT, eta, phi, EFlatType)
  };
  struct MeanHists {
    std::array<std::shared_ptr<TProfile3D>, NXAxes> mean{}; // per EXAxis: (x, eta bin, EMeanObs)
    std::shared_ptr<TProfile3D> qMean;                      // (N_ch, eta bin, 4 (n - 1) + {Re q_n, Im q_n, Re o_n, Im o_n}): recentering offsets
  };
  struct FlucHists {
    std::shared_ptr<TProfile3D> obs;     // (N_ch, eta bin, EFlucObs)
    std::shared_ptr<TProfile3D> c2Sub2D; // (N_ch, eta_A, eta_C)
    std::shared_ptr<TProfile3D> cNN2D;   // (N_ch, eta_A, eta_C): <dN_A dN_C>, diagonal without the self-pair term
    std::shared_ptr<TProfile3D> c2TA2D;  // (N_ch, eta_A, eta_C): C_TA = c_0 + sum_n beta_n c_n, n = 1, 5, 7
    std::shared_ptr<TProfile3D> c1Sub2D; // (N_ch, eta_A, eta_C): momentum-weighted dipole c_1
    // cfgPairRegions (Base and replicas): filled with the event weight times the number of pairs P, so that a cell holds
    // the pair sum (GetBinContent x GetBinEntries) and the pair count (GetBinEntries) separately: mean = sum W / sum P
    std::shared_ptr<TProfile3D> c2Sub2DPW;                       // C2Sub, pair-weighted
    std::array<std::shared_ptr<TProfile3D>, NHarmPWMax> cnPW{};  // c_n, n = ih + 1, pair-weighted, raw vectors (cfgAziTA)
    std::array<std::shared_ptr<TProfile3D>, NPairRegions> reg{}; // pairs in the near, transverse and away regions, pair-weighted
    std::array<std::shared_ptr<TProfile3D>, NHarm> cn2D{};       // Base (all with cfgSystHarm; n <= NHarmBoot in the replicas), n >= 2: momentum-weighted c_n (n = 1 is c1Sub2D)
    std::array<std::shared_ptr<TProfile3D>, NHarm> dn2D{};       // Base (all with cfgSystHarm; all in the replicas): pair-density harmonics d_n = <cos n dphi> of the pairs
  };
  struct {
    std::shared_ptr<TH2> evtCount;                        // (EEvtCut, variation)
    std::shared_ptr<TH2> trkCount;                        // (ETrkCut, variation)
    std::array<std::shared_ptr<TH1>, NSyst> evtCount1D{}; // EEvtCut, one per variation
    std::array<std::shared_ptr<TH1>, NSyst> trkCount1D{}; // ETrkCut, one per variation
    std::array<std::array<std::shared_ptr<TH1>, NQAStage>, NQAEvt1D> qaEvt1D{};
    std::array<std::array<std::shared_ptr<TH2>, NQAStage>, NQAEvt2D> qaEvt2D{};
    std::array<std::array<std::shared_ptr<TH1>, NQAStage>, NQATrk1D> qaTrk1D{};
    std::array<std::array<std::shared_ptr<TH2>, NQAStage>, NQATrk2D> qaTrk2D{};
    std::array<std::shared_ptr<TH2>, NSyst> nchCent{}; // (centrality, N_ch) per variation
    std::array<EffHists, NSyst> eff{};
    std::array<FlatHists, NSyst> flat{};
    std::array<std::array<MeanHists, NLevels>, NSyst> mean{}; // all pT ranges (eta-bin index axis)
    // per pT range: the index-axis profiles are shared with range 0, the maps are separate
    // and per EXAxis (the profiles above show N_ch as x; on the centrality axis it is the centrality)
    std::array<std::array<std::array<std::array<FlucHists, NPtMax>, NLevels>, NSyst>, NXAxes> fluc{};
    std::array<std::array<FlucHists, NPtMax>, MaxBoot> boot{};
    std::shared_ptr<TH3> mcTrackOrigin; // (N_ch, pT, ETrackOrigin) of the Base tracks
  } hists;

  // --- per-event work arrays ---------------------------------------------------
  // Power sums S_{m,k} = sum w^k pT^m per eta bin.
  struct PowerSums {
    std::array<std::array<std::array<double, IntK>, IntM>, NEtaMax> pmwk{};
    std::array<std::array<double, IntK>, NEtaMax> wk{};
    // per eta bin and harmonic n = ih + 1: {sum w pT cos(n phi), sum w pT sin(n phi), sum w cos(n phi), sum w sin(n phi)};
    // n <= NHarm, and for Base with pair-weighted c_n up to cfgNHarmPW
    std::array<std::array<std::array<double, NHarmComp>, NHarmPWMax>, NEtaMax> harm{};
    void reset()
    {
      harm = {};
      pmwk = {};
      wk = {};
    }
    void add(int ieta, double pt, double w)
    {
      double wPow = 1.;
      for (int k = 0; k < IntK; ++k) {
        double ptPow = 1.;
        for (int m = 0; m < IntM; ++m) {
          pmwk[ieta][m][k] += wPow * ptPow;
          ptPow *= pt;
        }
        wk[ieta][k] += wPow;
        wPow *= w;
      }
    }
    // cs = {cos(phi), sin(phi), cos(2 phi), sin(2 phi), ...}
    void addHarm(int ieta, double pt, double w, const std::array<double, 2 * NHarmPWMax>& cs, int nh)
    {
      for (int ih = 0; ih < nh; ++ih) {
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
  std::array<double, NHarm> betaTA = [] {
    std::array<double, NHarm> b{};
    for (int ih = 0; ih < NHarm; ++ih) {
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
    if (!h || wSum <= FloatEpsilon) {
      return;
    }
    for (int ih = 0; ih < NHarm; ++ih) {
      const auto& q = s.harm[ieta][ih];
      h->Fill(nCh, y, NHarmComp * ih, q[2] / wSum);
      h->Fill(nCh, y, NHarmComp * ih + 1, q[3] / wSum);
      h->Fill(nCh, y, NHarmComp * ih + 2, q[0] / wSum);
      h->Fill(nCh, y, NHarmComp * ih + 3, q[1] / wSum);
    }
  }
  // harmonics summed per track: NHarm, and up to cfgNHarmPW when Base has pair-weighted c_n
  int nHarmSums() const
  {
    return (cfgObs.cfgPairRegions.value > 0 && cfgObs.cfgAziTA.value) ? std::max(NHarm, cfgObs.cfgNHarmPW.value) : NHarm;
  }
  std::array<double, 2 * NHarmPWMax> harmTerms(float phi) const
  {
    std::array<double, 2 * NHarmPWMax> cs{};
    for (int ih = 0; ih < nHarmSums(); ++ih) {
      cs[2 * ih] = std::cos((ih + 1) * phi);
      cs[2 * ih + 1] = std::sin((ih + 1) * phi);
    }
    return cs;
  }
  // cfgPairRegions (Base; DATA: also the variations): per eta bin and azimuthal bin, {sum w pT, sum w} (the pair sums
  // of the regions), per (variation, level, pT range)
  struct PhiSums {
    std::array<std::array<std::array<double, 2>, NPhiRegMax>, NEtaMax> s{};
  };
  std::array<std::array<std::array<PhiSums, NPtMax>, NLevels>, NSyst> phiSums{};
  // region sums from the discrete Fourier transform of the azimuthal-bin sums: sum_d K_r(d) g(d) of the circular
  // correlation g(d) = sum_i S_A,i S_C,i+d equals sum_m Khat_r(m) Re(Shat_A(m)* Shat_C(m)), m = 0 ... n/2, with Khat the
  // cosine transform of the bin-distance weights K_r (a bin pair at distance d has |dphi| spread over (d - 1, d + 1)
  // bin widths, so the pairs at d = n/6 (n/3) are half near, half transverse (half transverse, half away)), times
  // 1/n for m = 0, n/2 and 2/n otherwise
  struct {
    std::array<double, NPhiRegMax> cosT{}, sinT{}; // cos, sin(2 pi k / n)
    std::array<std::array<double, NPhiRegMax / 2 + 1>, NPairRegions> kernelHat{};
  } dft;
  int phiBin(float phi) const
  {
    const double twoPi = 2. * std::acos(-1.);
    double p = std::fmod(static_cast<double>(phi), twoPi);
    if (p < 0.) {
      p += twoPi;
    }
    return std::min(static_cast<int>(p / twoPi * cfgObs.cfgPairRegions.value), cfgObs.cfgPairRegions.value - 1);
  }
  void resetPhiSums(int v, int nLev)
  {
    for (int l = 0; l < nLev; ++l) {
      for (int ipt = 0; ipt < ptRange.n; ++ipt) {
        for (int ieta = 0; ieta < nEta; ++ieta) {
          std::fill_n(phiSums[v][l][ipt].s[ieta].begin(), cfgObs.cfgPairRegions.value, std::array<double, 2>{0., 0.});
        }
      }
    }
  }
  // the azimuthal-bin sums of variation v at level l are needed (region maps booked, or the Base replicas)
  bool phiNeeded(int v, int l) const
  {
    if (cfgObs.cfgPairRegions.value <= 0) {
      return false;
    }
    if (v == SystBase && bootstrap.on) {
      return true;
    }
    for (int ax = 0; ax < NXAxes; ++ax) {
      for (int ipt = 0; ipt < ptRange.n; ++ipt) {
        if (hists.fluc[ax][v][l][ipt].reg[RegNear]) {
          return true;
        }
      }
    }
    return false;
  }
  void addPhi(int v, int level, uint32_t ptMask, int ieta, double pt, double w, int iphi)
  {
    for (int ipt = 0; ipt < ptRange.n; ++ipt) {
      if (TESTBIT(ptMask, ipt)) {
        auto& b = phiSums[v][level][ipt].s[ieta][iphi];
        b[0] += w * pt;
        b[1] += w;
      }
    }
  }
  // power sums per (variation, level, pT range)
  using PtSums = std::array<PowerSums, NPtMax>;
  std::array<std::array<PtSums, NLevels>, NSyst> sums{};
  void resetSums(int v)
  {
    for (int l = 0; l < NLevels; ++l) {
      for (int ipt = 0; ipt < ptRange.n; ++ipt) {
        sums[v][l][ipt].reset();
      }
    }
  }
  // one track (or particle) into the sums of every pT range in ptMask
  // nh: harmonics summed (NHarm; Base with pair-weighted c_n: nHarmSums())
  void addTrack(PtSums& s, uint32_t ptMask, int ieta, double pt, double w, const std::array<double, 2 * NHarmPWMax>& cs, int nh = NHarm)
  {
    for (int ipt = 0; ipt < ptRange.n; ++ipt) {
      if (TESTBIT(ptMask, ipt)) {
        s[ipt].add(ieta, pt, w);
        if (cfgObs.cfgAziTA) {
          s[ipt].addHarm(ieta, pt, w, cs, nh);
        }
      }
    }
  }
  // track cut flow of the current event, added to hTrkCount once per event
  std::array<std::array<double, NTrkCut>, NSyst> trkCounts{};

  struct EventSelection {
    uint32_t mask = 0;
    std::array<float, NSyst> cent{};
    int occupancy = -1;
  };

  // Per-event observables of one (variation, level).
  struct EventObs {
    float nCh = 0.f;
    std::array<double, NEtaMax> nW{}, nW2{}, mean{}, c2{}, c3{}, p1kBar{}, dN{};
    // per eta bin and harmonic, recentred and weighted back to the full vectors: momentum-weighted
    // Q_n = W [(o_n - <o_n>) - <[pT]> (q_n - <q_n>)] and unweighted B_n = W (q_n - <q_n>), with q_n = sum w e^{in phi} / W,
    // o_n = sum w pT e^{in phi} / W, W = sum w; selfTA = sum_i w_i^2 (pT_i - <[pT]>)^2. Valid only when <[pT]> exists.
    std::array<std::array<std::array<double, 2>, NHarm>, NEtaMax> qTA{};
    std::array<std::array<std::array<double, 2>, NHarm>, NEtaMax> bTA{};
    std::array<double, NEtaMax> selfTA{};
    std::array<bool, NEtaMax> qTAValid{};
    // pair-weighted c_n: the raw (not recentred) vectors Q_n = sum w (pT - <[pT]>) e^{in phi}, n <= nHarmSums()
    std::array<std::array<std::array<double, 2>, NHarmPWMax>, NEtaMax> qPW{};
    // cfgPairRegions: per (eta_A, eta_C) and region, the pair sum sum_{i != j} w_i w_j (pT_i - <[pT]>_A)(pT_j - <[pT]>_C)
    // and the pair count sum_{i != j} w_i w_j (self pairs, all near-side, removed on the diagonal)
    bool regValid = false;
    std::array<std::array<std::array<double, NPairRegions>, NEtaMax>, NEtaMax> regSum{}, regCnt{};
  };

  // ===========================================================================
  // Selection helpers
  // ===========================================================================
  template <typename T>
  static bool passItsLayerCut(int cut, const T& col)
  {
    switch (cut) {
      case ITSLayer3:
        return col.selection_bit(o2::aod::evsel::kIsGoodITSLayer3);
      case ITSLayer0123:
        return col.selection_bit(o2::aod::evsel::kIsGoodITSLayer0123);
      case ITSLayersAll:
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
    if (pileupBands[BandCent].applied && !insideBand(pileupBands[BandCent], cent, trksize, nSigma)) {
      return false;
    }
    if (pileupBands[BandPV].applied && !insideBand(pileupBands[BandPV], multPV, trksize, nSigma)) {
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
      for (int v = 0; v < NSyst && count; ++v) {
        if (TESTBIT(active, v)) {
          countEvent(s, v);
        }
      }
    };
    countAll(EvAll);
    if (!col.sel8()) {
      return ev;
    }
    countAll(EvSel8);
    if (!(std::abs(col.posZ()) < vzMaxActive)) {
      return ev;
    }
    countAll(EvVtxZ);
    if (cfgEvSel.cfgIsGoodZvtxFT0VsPV && !col.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV)) {
      return ev;
    }
    countAll(EvGoodZvtx);
    if (cfgEvSel.cfgEvSelNoTimeFrameBorder && !col.selection_bit(o2::aod::evsel::kNoTimeFrameBorder)) {
      return ev;
    }
    countAll(EvTFBorder);
    if (cfgEvSel.cfgEvSelNoITSROFrameBorder && !col.selection_bit(o2::aod::evsel::kNoITSROFrameBorder)) {
      return ev;
    }
    countAll(EvITSROFBorder);
    if (cfgEvSel.cfgEvSelIsVertexITSTPC && !col.selection_bit(o2::aod::evsel::kIsVertexITSTPC)) {
      return ev;
    }
    countAll(EvVertexITSTPC);

    const float centBase = getCentrality(col, cfgEvSel.cfgCentralityChoice);
    ev.cent[SystBase] = centBase; // the track weights use the Base centrality, also when Base itself is off
    const float multPV = col.multNTracksPV();
    ev.occupancy = col.trackOccupancyInTimeRange();
    const bool passAddPileup = isPassAddPileup(multPV, nCh, centBase, pupNSigma);
    const bool passAddPileupTight = isPassAddPileup(multPV, nCh, centBase, pupNSigma - SystPupnSigStep);
    const bool passAddPileupLoose = isPassAddPileup(multPV, nCh, centBase, pupNSigma + SystPupnSigStep);
    // selected tracks of every variation (|eta| <= cfgCutEta, PtMin <= pT <= PtMax and the track cuts of the
    // variation): the event is used with at least MinTracks. The counting stops once every variation has them.
    std::array<int, NSyst> nTrk{};
    uint32_t pending = active;
    for (const auto& trk : tracks) {
      if (pending == 0) {
        break;
      }
      const uint32_t m = isTrackSelected(trk, pending, false);
      for (int v = 0; v < NSyst; ++v) {
        if (TESTBIT(m, v) && ++nTrk[v] >= MinTracks) {
          CLRBIT(pending, v);
        }
      }
    }

    for (int v = 0; v < NSyst; ++v) {
      if (!TESTBIT(active, v)) {
        continue;
      }
      auto countOne = [&](int s) {
        if (count) {
          countEvent(s, v);
        }
      };
      const float cent = (v == SystCent) ? getCentrality(col, SystCentralityChoice) : centBase;
      ev.cent[v] = cent;
      float vzMax = cfgEvSel.cfgVtxZCut.value;
      if (v == SystVz) {
        vzMax = SystVtxZCut;
      } else if (v == SystVz12) {
        vzMax = SystVtxZCutLoose;
      }
      if (!(std::abs(col.posZ()) < vzMax)) {
        continue;
      }
      countOne(EvVtxZVar);
      if (cfgEvSel.cfgEvSelNoSameBunchPileup && !col.selection_bit(o2::aod::evsel::kNoSameBunchPileup)) {
        continue;
      }
      countOne(EvSameBunch);
      if (cfgEvSel.cfgEvSelNoCollInTimeRangeStd && !col.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStandard)) {
        continue;
      }
      countOne(EvTimeRange);
      if (!passItsLayerCut(v == SystITSLayer ? itsLayerVar : itsLayerNom, col)) {
        continue;
      }
      countOne(EvITSLayer);
      bool passPileupBand = passAddPileup;
      if (v == SystPileup) {
        passPileupBand = passAddPileupTight;
      } else if (v == SystPileup6) {
        passPileupBand = passAddPileupLoose;
      }
      if (!passPileupBand) {
        continue;
      }
      countOne(EvAddPileup);
      // the cut of the event-selection variations
      if (v == SystPileup && !col.selection_bit(o2::aod::evsel::kNoCollInRofStandard)) {
        continue;
      }
      if (v == SystOccupancy && (ev.occupancy < 0 || ev.occupancy >= occupancyMax)) {
        continue;
      }
      countOne(EvVariationCut);
      if (!std::isfinite(cent) || cent < 0.f || cent >= cfgEvSel.cfgCentMax) { // also rejects an invalid centrality (not finite or < 0)
        continue;
      }
      countOne(EvCent);
      if (nTrk[v] < MinTracks) {
        continue;
      }
      countOne(EvMinTracks);
      SETBIT(ev.mask, v);
      if (col.selection_bit(o2::aod::evsel::kNoHighMultCollInPrevRof)) {
        countOne(EvInfoPrevRof);
      }
      if (ev.occupancy < 0) {
        countOne(EvInfoOccUnknown);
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
      for (int v = 0; v < NSyst; ++v) {
        if (TESTBIT(evMask, v)) {
          trkCounts[v][s] += inc;
        }
      }
    };
    countAll(TrkAll);
    if (trk.sign() == 0) {
      return 0;
    }
    countAll(TrkSign);
    if (!trk.has_collision()) {
      return 0;
    }
    countAll(TrkHasColl);
    if (!trk.isPVContributor()) {
      return 0;
    }
    countAll(TrkPVContrib);
    if (trk.pt() < PtMin || trk.pt() > PtMax || std::abs(trk.eta()) > cfgCutEta) {
      return 0;
    }
    countAll(TrkPtEta);
    if (!o2::aod::track::TrackSelectionFlags::checkFlag(trk.trackCutFlag(), TrkFlagsFixed)) {
      return 0;
    }
    countAll(TrkGlobal);
    const float absDcaXY = std::abs(trk.dcaXY());
    const float absDcaZ = std::abs(trk.dcaZ());
    const float maxDcaXY = DcaXyP0 + DcaXyP1 / std::pow(trk.pt(), DcaXyPow); // global track, 7 sigma
    // Base: the explicit nominal values of the varied global-track cuts must reproduce isGlobalTrack()
    if (TESTBIT(evMask, SystBase)) {
      const bool explicitGlobal = trk.tpcNClsCrossedRows() >= GlobalCrossedRows && trk.tpcCrossedRowsOverFindableCls() >= GlobalCrossedRowsFindable &&
                                  trk.tpcChi2NCl() <= GlobalTpcChi2 && trk.itsChi2NCl() <= GlobalItsChi2 && absDcaXY <= maxDcaXY && absDcaZ <= GlobalDcaZ;
      if (explicitGlobal != trk.isGlobalTrack()) {
        trkCounts[SystBase][TrkInfoGlobalDiffer] += inc;
      }
    }

    uint32_t mask = 0;
    for (int v = 0; v < NSyst; ++v) {
      if (!TESTBIT(evMask, v)) {
        continue;
      }
      int minItsCls = cfgITScluster.value;
      if (v == SystNITS6) {
        minItsCls = SystITScluster6;
      } else if (v == SystNITS) {
        minItsCls = SystITScluster4;
      }
      if (!(trk.itsNCls() >= minItsCls)) {
        continue;
      }
      trkCounts[v][TrkITS] += inc;
      float maxItsChi2 = GlobalItsChi2;
      if (v == SystITSChi2Max25) {
        maxItsChi2 = SystITSChi2Max25Cut;
      } else if (v == SystITSChi2Max49) {
        maxItsChi2 = SystITSChi2Max49Cut;
      }
      if (!(trk.itsChi2NCl() <= maxItsChi2)) {
        continue;
      }
      trkCounts[v][TrkITSChi2] += inc;
      int minCrossedRows = std::max(GlobalCrossedRows, cfgTPCnCrossedRows.value);
      if (v == SystNCrossed80) {
        minCrossedRows = SystCrossedRows80;
      } else if (v == SystNCrossed90) {
        minCrossedRows = SystCrossedRows90;
      } else if (v == SystNCrossed60) {
        minCrossedRows = SystCrossedRows60;
      }
      if (!(trk.tpcNClsCrossedRows() >= minCrossedRows)) {
        continue;
      }
      trkCounts[v][TrkCrossedRows] += inc;
      float minFindable = GlobalCrossedRowsFindable;
      if (v == SystCrFind09) {
        minFindable = SystCrossedRowsFindable09;
      } else if (v == SystCrFind07) {
        minFindable = SystCrossedRowsFindable07;
      }
      if (!(trk.tpcCrossedRowsOverFindableCls() >= minFindable)) {
        continue;
      }
      trkCounts[v][TrkCrossedRowsFindable] += inc;
      int minTpcCls = cfgTPCcluster.value;
      if (v == SystNTPC60) {
        minTpcCls = SystTPCcluster60;
      } else if (v == SystNTPC) {
        minTpcCls = SystTPCcluster;
      }
      if (!(trk.tpcNClsFound() >= minTpcCls)) {
        continue;
      }
      trkCounts[v][TrkTPC] += inc;
      float maxTpcChi2 = cfgCutTpcChi2NCl.value;
      if (v == SystChi2TPC2) {
        maxTpcChi2 = SystChi2TPC2Cut;
      } else if (v == SystChi2TPC) {
        maxTpcChi2 = SystChi2TPCCut;
      }
      if (!(trk.tpcChi2NCl() <= GlobalTpcChi2 && trk.tpcChi2NCl() < maxTpcChi2)) {
        continue;
      }
      trkCounts[v][TrkTPCChi2] += inc;
      float dcaXYLimit = maxDcaXY;
      if (v == SystDCAxy5) {
        dcaXYLimit = SystDcaXyScale5 * maxDcaXY;
      } else if (v == SystDCAxy10) {
        dcaXYLimit = SystDcaXyScale10 * maxDcaXY;
      }
      if (!(absDcaXY <= dcaXYLimit)) {
        continue;
      }
      trkCounts[v][TrkDCAxy] += inc;
      bool passDcaZ = absDcaZ <= GlobalDcaZ && absDcaZ < cfgCutTracKDcaMaxZ.value;
      if (v == SystDCAz1) {
        passDcaZ = absDcaZ < SystDcaZ1;
      } else if (v == SystDCAz3) {
        passDcaZ = absDcaZ < SystDcaZ3;
      }
      if (!passDcaZ) {
        continue;
      }
      trkCounts[v][TrkDCAz] += inc;
      trkCounts[v][TrkVariationCut] += inc;
      SETBIT(mask, v);
    }
    return mask;
  }

  // Adds the track cut flow of the event to hTrkCountSyst and hTrkCount.
  void flushTrackCounts()
  {
    for (int v = 0; v < NSyst; ++v) {
      for (int s = 0; s < NTrkCut; ++s) {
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
    // truth particles out to the edge of the efficiency maps (|eta| < EtaFineMax = 1), so that tracks migrating
    // across |eta| = cfgCutEta between truth and reco stay inside them; the observable bins end at cfgCutEta
    if (particle.pt() < PtMin || particle.pt() > PtMax || std::abs(particle.eta()) >= EtaFineMax) {
      return false;
    }
    return true;
  }

  // Origin of a reco MC track (ETrackOrigin) with respect to the MC collision of coll.
  template <typename T, typename C>
  int trackOrigin(const T& track, const C& coll) const
  {
    if (!track.has_mcParticle()) {
      return OriginNoLabel;
    }
    const auto& particle = track.mcParticle();
    if (particle.mcCollisionId() != coll.mcCollisionId()) {
      return OriginOtherColl;
    }
    return particle.isPhysicalPrimary() ? OriginPrimary : OriginSecondary;
  }

  float getCentrality(const auto& col, int choice) const
  {
    if (choice == CentFT0C) {
      return col.centFT0C();
    }
    if (choice == CentFT0M) {
      return col.centFT0M();
    }
    if (choice == CentFDDM) {
      return col.centFDDM();
    }
    if (choice == CentFV0A) {
      return col.centFV0A();
    }
    return InvalidCentrality;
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
    auto valid = [&]() { return std::isfinite(eff) && std::isfinite(fake) && eff > FloatEpsilon && eff <= 1.f && fake >= 0.f && fake < 1.f; };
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
    if (v == SystEffPtDep || v == SystEffPtDepUp) {
      // Linear in pT: full variation at EffVarPtAnchor, none at EffVarPtZero; EffpTDep lowers, EffpTDepUp raises it.
      const float shape = std::clamp((EffVarPtZero - pt) / (EffVarPtZero - EffVarPtAnchor), 0.f, 1.f);
      const float sign = v == SystEffPtDep ? -1.f : 1.f;
      return 1.f + 0.01f * sign * EffVarPercent * shape;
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
    return h->get({std::min(cent, FlatCentMax), vz, chg, pt, eta, phi});
  }

  // Weight w = w_flat (1 - fake) / eff of the track for every variation in mask; a map shared
  // by several variations is looked up once. Returns the variations with a usable weight and
  // the Base efficiency, fake rate and flattening weight for the QA profiles.
  // cent: the centrality of every variation; the efficiency uses the Base one, each flattening map that of its variation.
  uint32_t getTrackWeights(uint32_t mask, const std::array<float, NSyst>& cent, float vz, float sign, float pt, float eta, float phi, bool useFlat,
                           std::array<float, NSyst>& weights, float& effBase, float& fakeBase, float& flatBase)
  {
    std::array<int8_t, NSyst> effDone{};
    std::array<float, NSyst> effS{}, fakeS{}, flatS{};
    std::array<bool, NSyst> flatDone{};
    uint32_t weightMask = 0;
    effBase = std::numeric_limits<float>::quiet_NaN();
    fakeBase = std::numeric_limits<float>::quiet_NaN();
    flatBase = 1.f;
    for (int v = 0; v < NSyst; ++v) {
      if (!TESTBIT(mask, v)) {
        continue;
      }
      const int es = effSource(v);
      if (effDone[es] == 0) {
        effDone[es] = getValidEffFake(es, cent[SystBase], pt, eta, effS[es], fakeS[es]) ? 1 : -1;
      }
      if (effDone[es] < 0) {
        continue;
      }
      const float eff = effS[es] * efficiencyVariationFactor(v, pt);
      if (!(eff > FloatEpsilon)) {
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
      trkCounts[v][TrkWeight] += 1.;
      if (v == SystBase) {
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
  C2C3Result calculateC2C3FromSums(const std::array<std::array<double, K>, M>& sumpmwk, const std::array<double, K>& sumwk, double referenceMeanPt) const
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
    if (denom2 > FloatEpsilon) {
      const double p12 = sumpmwk[1][2] / sumwk[2];
      const double p22 = sumpmwk[2][2] / sumwk[2];
      const double p2Bar2 = p22 - 2.0 * p12 * refpt + refpt * refpt;
      r.c2 = (p1Bar1 * p1Bar1 - tau1 * p2Bar2) / denom2;
    }

    // --- c3: needs >=3 particles (D3 = 1 - 3 tau1 + 2 tau2 > eps) ---
    const double tau2 = sumwk[3] / (s1 * s1 * s1);
    const double denom3 = 1. - 3.0 * tau1 + 2.0 * tau2;
    if (denom3 > FloatEpsilon) {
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
  // Observables
  // ===========================================================================
  // Bin content of p at (x, ybin, zbin), NaN for an empty bin.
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
  void computeEventObs(const PowerSums& s, int v, int level, float nCh, int xAx, float xMean, EventObs& evObs, int ipt, const PhiSums* ph = nullptr)
  {
    const auto& input = inputs[v];
    const TProfile3D* pmean = input.pmean[xAx][level];
    const double nan = std::numeric_limits<double>::quiet_NaN();
    evObs.nCh = nCh;
    for (int ieta = 0; ieta < nEta; ++ieta) {
      evObs.nW[ieta] = s.wk[ieta][1];
      evObs.nW2[ieta] = s.wk[ieta][2];
      evObs.mean[ieta] = (s.wk[ieta][1] > FloatEpsilon) ? (s.pmwk[ieta][1][1] / s.wk[ieta][1]) : nan;
      evObs.c2[ieta] = nan;
      evObs.c3[ieta] = nan;
      evObs.p1kBar[ieta] = nan;
      evObs.qTAValid[ieta] = false;
      // c2 (>=2 tracks), c3 (>=3 tracks) and the pT deviation need a usable reference
      const int ybin = etaIdx(ipt, ieta) + 1;
      const double mmpt = profileValue(pmean, xMean, ybin, MeanPt + 1);
      if (std::isfinite(mmpt) && mmpt != 0) {
        const auto corr = calculateC2C3FromSums<IntM, IntK>(s.pmwk[ieta], s.wk[ieta], mmpt);
        evObs.c2[ieta] = corr.c2;
        evObs.c3[ieta] = corr.c3;
        if (std::isfinite(evObs.mean[ieta])) {
          evObs.p1kBar[ieta] = evObs.mean[ieta] - mmpt;
        }
        const double wSum = s.wk[ieta][1];
        if (cfgObs.cfgAziTA && wSum > FloatEpsilon) {
          const auto* pq = input.pqmean[level];
          for (int ih = 0; ih < NHarm; ++ih) {
            const auto& q = s.harm[ieta][ih];
            // per-particle vectors, recentred by their event averages at this N_ch and eta bin (offsets 0 without the input)
            std::array<double, NHarmComp> off{};
            if (pq) {
              for (int c = 0; c < NHarmComp; ++c) {
                const double o = profileValue(pq, nCh, ybin, NHarmComp * ih + c + 1);
                off[c] = std::isfinite(o) ? o : 0.;
              }
            }
            const double oRe = q[0] / wSum - off[2], oIm = q[1] / wSum - off[3];
            const double qRe = q[2] / wSum - off[0], qIm = q[3] / wSum - off[1];
            evObs.qTA[ieta][ih] = {wSum * (oRe - mmpt * qRe), wSum * (oIm - mmpt * qIm)};
            evObs.bTA[ieta][ih] = {wSum * qRe, wSum * qIm};
          }
          for (int ih = 0; ih < nHarmSums(); ++ih) {
            const auto& q = s.harm[ieta][ih];
            evObs.qPW[ieta][ih] = {q[0] - mmpt * q[2], q[1] - mmpt * q[3]};
          }
          evObs.selfTA[ieta] = s.pmwk[ieta][2][2] - 2. * mmpt * s.pmwk[ieta][1][2] + mmpt * mmpt * s.wk[ieta][2];
          evObs.qTAValid[ieta] = true;
        }
      }
      evObs.dN[ieta] = evObs.nW[ieta] - profileValue(pmean, xMean, ybin, MeanN + 1);
    }
    computeRegions(s, ph, pmean, xMean, evObs, ipt);
  }

  // Pair sums and counts of the near, transverse and away regions for every eta-bin pair of the maps (A <= C; the
  // kernel is symmetric in dphi, so (C, A) is the same). S_i = sum w pT - <[pT]> sum w per azimuthal bin; the region
  // sums of the circular correlation are taken from the Fourier transforms of S and of the bin weights (struct dft).
  void computeRegions(const PowerSums& s, const PhiSums* ph, const TProfile3D* pmean, float xMean, EventObs& evObs, int ipt)
  {
    evObs.regValid = false;
    if (!ph || cfgObs.cfgPairRegions <= 0) {
      return;
    }
    const int nPhi = cfgObs.cfgPairRegions;
    const int nHalf = nPhi / 2;
    std::array<double, NEtaMax> mm{};
    std::array<bool, NEtaMax> ok{};
    // per eta bin and m = 0 ... n/2: {Re, Im} of the transforms of S and of sum w
    std::array<std::array<std::array<double, 4>, NPhiRegMax / 2 + 1>, NEtaMax> f{};
    for (int ieta = 1; ieta < nEta; ++ieta) {
      mm[ieta] = profileValue(pmean, xMean, etaIdx(ipt, ieta) + 1, MeanPt + 1);
      ok[ieta] = std::isfinite(mm[ieta]) && mm[ieta] != 0 && s.wk[ieta][1] > FloatEpsilon;
      if (!ok[ieta]) {
        continue;
      }
      const auto& b = ph->s[ieta];
      for (int m = 0; m <= nHalf; ++m) {
        double sRe = 0., sIm = 0., nRe = 0., nIm = 0.;
        for (int i = 0; i < nPhi; ++i) {
          const int k = (m * i) % nPhi;
          const double dpi = b[i][0] - mm[ieta] * b[i][1];
          sRe += dpi * dft.cosT[k];
          sIm -= dpi * dft.sinT[k];
          nRe += b[i][1] * dft.cosT[k];
          nIm -= b[i][1] * dft.sinT[k];
        }
        f[ieta][m] = {sRe, sIm, nRe, nIm};
      }
    }
    for (int ietaA = 1; ietaA < nEta; ++ietaA) {
      for (int ietaC = ietaA; ietaC < nEta; ++ietaC) {
        auto& sum = evObs.regSum[ietaA][ietaC];
        auto& cnt = evObs.regCnt[ietaA][ietaC];
        sum.fill(std::numeric_limits<double>::quiet_NaN());
        cnt.fill(0.);
        if (!ok[ietaA] || !ok[ietaC]) {
          evObs.regSum[ietaC][ietaA] = sum;
          evObs.regCnt[ietaC][ietaA] = cnt;
          continue;
        }
        sum.fill(0.);
        for (int m = 0; m <= nHalf; ++m) {
          const auto& fa = f[ietaA][m];
          const auto& fc = f[ietaC][m];
          const double gS = fa[0] * fc[0] + fa[1] * fc[1];
          const double gN = fa[2] * fc[2] + fa[3] * fc[3];
          for (int r = 0; r < NPairRegions; ++r) {
            sum[r] += dft.kernelHat[r][m] * gS;
            cnt[r] += dft.kernelHat[r][m] * gN;
          }
        }
        if (ietaA == ietaC) { // self pairs: distance 0, near side
          const double m = mm[ietaA];
          sum[RegNear] -= s.pmwk[ietaA][2][2] - 2. * m * s.pmwk[ietaA][1][2] + m * m * s.wk[ietaA][2];
          cnt[RegNear] -= s.wk[ietaA][2];
        }
        evObs.regSum[ietaC][ietaA] = sum;
        evObs.regCnt[ietaC][ietaA] = cnt;
      }
    }
    evObs.regValid = true;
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
    // pair-weighted: event weight times the number of pairs
    auto fillPW = [w](const std::shared_ptr<TProfile3D>& p, double a, double b, double c, double val, double nPairs) {
      if (p && nPairs > FloatEpsilon) {
        p->Fill(a, b, c, val, w * nPairs);
      }
    };

    // multiplicity, meanpT, C2, C3 vs eta bin
    for (int ieta = 0; ieta < nEta; ++ieta) {
      const int y = etaIdx(ipt, ieta);
      fill(h.obs, x, y, ObsN, evObs.nW[ieta]);
      if (std::isfinite(evObs.mean[ieta])) {
        fill(h.obs, x, y, ObsMeanPt, evObs.mean[ieta]);
      }
      if (std::isfinite(evObs.c2[ieta])) {
        fill(h.obs, x, y, ObsC2, evObs.c2[ieta]);
      }
      if (std::isfinite(evObs.c3[ieta])) {
        fill(h.obs, x, y, ObsC3, evObs.c3[ieta]);
      }
      fill(h.obs, x, y, ObsNPairs, evObs.nW[ieta] * evObs.nW[ieta] - evObs.nW2[ieta]);
    }

    // mirror-pair subevent C2Sub vs eta bin
    for (int ietaA = 1; ietaA <= (nEta - 1) / 2; ++ietaA) {
      int ietaC = nEta - ietaA;
      float c2Sub = evObs.p1kBar[ietaA] * evObs.p1kBar[ietaC];
      if (std::isfinite(c2Sub)) {
        fill(h.obs, x, etaIdx(ipt, ietaA), ObsC2Sub, c2Sub);
      }
    }

    // full 2D subevent maps in (eta_A, eta_C)
    for (int ietaA = 1; ietaA < nEta; ++ietaA) {
      for (int ietaC = 1; ietaC < nEta; ++ietaC) {
        float etaValA = (etaLw[ietaA] + etaUp[ietaA]) / 2.0f;
        float etaValB = (etaLw[ietaC] + etaUp[ietaC]) / 2.0f;

        const double c2Sub = (ietaA == ietaC) ? evObs.c2[ietaA] : evObs.p1kBar[ietaA] * evObs.p1kBar[ietaC];
        // multiplicity map <dN_A dN_C>, dN = N - <N> at N_ch from the mean pass (efficiency-weighted counts).
        // Diagonal: dN^2 - sum w^2, i.e. the variance without the self-pair (Poisson) term, as c2 for [pT].
        const double cNN = (ietaA == ietaC) ? evObs.dN[ietaA] * evObs.dN[ietaA] - evObs.nW2[ietaA] : evObs.dN[ietaA] * evObs.dN[ietaC];
        if (std::isfinite(cNN)) {
          fill(h.cNN2D, x, etaValA, etaValB, cNN);
        }
        if (std::isfinite(c2Sub)) {
          fill(h.c2Sub2D, x, etaValA, etaValB, c2Sub);
          // number of distinct pairs: W_A W_C, or W^2 - sum w^2 on the diagonal (the denominator of c2)
          fillPW(h.c2Sub2DPW, x, etaValA, etaValB, c2Sub, (ietaA == ietaC) ? evObs.nW[ietaA] * evObs.nW[ietaA] - evObs.nW2[ietaA] : evObs.nW[ietaA] * evObs.nW[ietaC]);
        }
        if (h.reg[RegNear] && evObs.regValid) {
          for (int r = 0; r < NPairRegions; ++r) {
            const double cnt = evObs.regCnt[ietaA][ietaC][r];
            const double sum = evObs.regSum[ietaA][ietaC][r];
            if (cnt > FloatEpsilon && std::isfinite(sum)) {
              fillPW(h.reg[r], x, etaValA, etaValB, sum / cnt, cnt);
            }
          }
        }
        // pair-weighted c_n = sum_{i != j} w_i w_j dpT_i dpT_j cos(n dphi_ij) / sum_{i != j} w_i w_j, from the raw vectors
        // (as C2Sub and the regions, so that the exact relations between them hold); self pairs removed on the diagonal
        if (h.cnPW[0] && evObs.qTAValid[ietaA] && evObs.qTAValid[ietaC]) {
          const bool diag = (ietaA == ietaC);
          const double den = diag ? evObs.nW[ietaA] * evObs.nW[ietaA] - evObs.nW2[ietaA] : evObs.nW[ietaA] * evObs.nW[ietaC];
          for (int ih = 0; ih < NHarmPWMax && h.cnPW[ih] && den > FloatEpsilon; ++ih) {
            const auto& qa = evObs.qPW[ietaA][ih];
            const auto& qc = evObs.qPW[ietaC][ih];
            fillPW(h.cnPW[ih], x, etaValA, etaValB, (qa[0] * qc[0] + qa[1] * qc[1] - (diag ? evObs.selfTA[ietaA] : 0.)) / den, den);
          }
        }
        // C_TA = (C_T + 2 C_A)/3 = c_0 + sum_n beta_n c_n: the pair covariance averaged over the transverse
        // (pi/3 <= |dphi| < 2pi/3) and away-side (|dphi| >= 2pi/3) regions with weights 1/3 and 2/3. It contains no
        // near-side pairs and no harmonic divisible by 2 or 3. c_n = Re(Q_n,A Q*_n,C) / (W_A W_C) is the
        // momentum-weighted pair average of cos(n dphi), the same normalisation as c_0 = C2Sub; on the diagonal the
        // self pairs are removed as for c2. Valid for a pair density flat in dphi (flattening weights applied).
        if (h.c2TA2D && std::isfinite(c2Sub) && evObs.qTAValid[ietaA] && evObs.qTAValid[ietaC]) {
          const bool diag = (ietaA == ietaC);
          const double den = diag ? evObs.nW[ietaA] * evObs.nW[ietaA] - evObs.nW2[ietaA] : evObs.nW[ietaA] * evObs.nW[ietaC];
          if (den > FloatEpsilon) {
            double cTA = c2Sub;
            for (int ih = 0; ih < NHarm; ++ih) {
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
  Filter collisionFilter = nabs(aod::collision::posZ) < cfgEvSel.cfgVtxZCut || nabs(aod::collision::posZ) < SystVtxZCutLoose;
  using AodCollisionsSel = soa::Filtered<GeneralCollisions>;

  using UnfilteredTracks = soa::Join<
    aod::Tracks, aod::TracksExtra, aod::TrackSelection, aod::TracksDCA>;
  // global-track flags except the varied global-track cuts (TrkFlagsFixed), applied per variation in isTrackSelected
  Filter trackFilter = aod::track::pt > PtMin&& aod::track::pt < PtMax && (aod::track::trackCutFlag & TrkFlagsFixed) == TrkFlagsFixed;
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
    for (int v = 0; v < NSyst && v < ax->GetNbins(); ++v) {
      ax->SetBinLabel(v + 1, systName[v].c_str());
    }
  }

  void declareCommonQA()
  {
    histos.add("hVtxZ_after_sel", ";z_{vtx} (cm)", kTH1F, {{NbinsZvtx, ZvtxMin, ZvtxMax}});
    histos.add("hVtxZ", ";z_{vtx} (cm)", kTH1F, {{NbinsZvtx, ZvtxMin, ZvtxMax}});
    histos.add("hCentrality", ";centrality (%)", kTH1F, {{centAxis1Per}});
    histos.add("Hist2D_globalTracks_PVTracks", ";N_{PV};N_{ch} (global tracks)", kTH2F, {{multQAAxis}, {multQAAxis}});
    histos.add("Hist2D_PVTracks_cent", "cent (%);N_{PV}", kTH2F, {{centAxis1Per}, {multQAAxis}});

    histos.add("hPt", ";p_{T} (GeV/c)", kTH1F, {{NbinsPt, PtMin, PtMax}});
    histos.add("hEta", ";#eta", kTH1F, {{NbinsEtaFine, EtaMin, EtaMax}});
    histos.add("hPhi", ";#phi", kTH1F, {{NbinsPhi, PhiMin, TwoPI}});

    // cut flows of every variation (y bin 1 = Base); 1D copies per variation in declareCounts()
    hists.evtCount = histos.add<TH2>("hEvtCountSyst", "Number of events;;variation", kTH2D, {{NEvCut, -0.5, static_cast<double>(NEvCut) - 0.5}, {NSyst, -0.5, static_cast<double>(NSyst) - 0.5}});
    labelAxis(hists.evtCount->GetXaxis(), evtCutLabels());
    labelSystAxis(hists.evtCount->GetYaxis());

    hists.trkCount = histos.add<TH2>("hTrkCountSyst", "Number of tracks;;variation", kTH2D, {{NTrkCut, -0.5, static_cast<double>(NTrkCut) - 0.5}, {NSyst, -0.5, static_cast<double>(NSyst) - 0.5}});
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
    for (int v = 0; v < NSyst; ++v) {
      if (!TESTBIT(mask, v)) {
        continue;
      }
      auto& r = reg(v);
      hists.evtCount1D[v] = r.add<TH1>((systPrefix(v) + "hEvtCount").c_str(), ("Number of events, " + systName[v]).c_str(), kTH1D, {{NEvCut, -0.5, static_cast<double>(NEvCut) - 0.5}});
      labelAxis(hists.evtCount1D[v]->GetXaxis(), evtCutLabels());
      hists.trkCount1D[v] = r.add<TH1>((systPrefix(v) + "hTrkCount").c_str(), ("Number of tracks, " + systName[v]).c_str(), kTH1D, {{NTrkCut, -0.5, static_cast<double>(NTrkCut) - 0.5}});
      labelAxis(hists.trkCount1D[v]->GetXaxis(), trkCutLabels());
    }
  }

  void declareCutQA()
  {
    const AxisSpec ptAxis{100, 0., 10., "p_{T} (GeV/c)"};
    for (int st = 0; st < NQAStage; ++st) {
      const std::string d = st == QABefore ? "CutQA/before/" : "CutQA/after/";
      auto h1 = [&](const char* name, const char* title, const AxisSpec& ax) { return histos.add<TH1>((d + name).c_str(), title, kTH1F, {ax}); };
      auto h2 = [&](const char* name, const char* title, const AxisSpec& ax, const AxisSpec& ay) { return histos.add<TH2>((d + name).c_str(), title, kTH2F, {ax, ay}); };
      // track histograms in double: their bins pass 2^24 entries per job in Pb-Pb (float stops counting there)
      auto t1 = [&](const char* name, const char* title, const AxisSpec& ax) { return histos.add<TH1>((d + name).c_str(), title, kTH1D, {ax}); };
      auto t2 = [&](const char* name, const char* title, const AxisSpec& ax, const AxisSpec& ay) { return histos.add<TH2>((d + name).c_str(), title, kTH2D, {ax, ay}); };
      hists.qaEvt1D[QAVtxZ][st] = h1("hVtxZ", ";z_{vtx} (cm)", {200, -20., 20.});
      hists.qaEvt1D[QACent][st] = h1("hCent", ";centrality (%)", {centAxis1Per});
      hists.qaEvt1D[QAOccupancy][st] = h1("hOccupancy", ";trackOccupancyInTimeRange", {NbinsOccQA, 0., OccQAMax});
      hists.qaEvt2D[QANchNPV][st] = h2("hNch_NPV", ";N_{PV};N_{ch} (global tracks)", multQAAxis, multQAAxis);
      hists.qaEvt2D[QANchCent][st] = h2("hNch_cent", ";centrality (%);N_{ch} (global tracks)", centAxis1Per, multQAAxis);
      hists.qaTrk1D[QAPt][st] = t1("hTrkPt", "", ptAxis);
      hists.qaTrk1D[QAEta][st] = t1("hTrkEta", ";#eta", {60, -1.5, 1.5});
      hists.qaTrk1D[QAItsNCls][st] = t1("hTrkItsNCls", ";ITS clusters", {8, -0.5, 7.5});
      hists.qaTrk1D[QAItsChi2][st] = t1("hTrkItsChi2NCl", ";ITS #chi^{2}/cluster", {80, 0., 40.});
      hists.qaTrk1D[QATpcNClsFound][st] = t1("hTrkTpcNClsFound", ";TPC found clusters", {161, -0.5, 160.5});
      hists.qaTrk1D[QATpcCrossedRows][st] = t1("hTrkTpcCrossedRows", ";TPC crossed rows", {161, -0.5, 160.5});
      hists.qaTrk1D[QATpcCrossedRowsOverFindable][st] = t1("hTrkTpcCrossedRowsOverFindable", ";TPC crossed rows / findable clusters", {75, 0., 1.5});
      hists.qaTrk1D[QATpcChi2][st] = t1("hTrkTpcChi2NCl", ";TPC #chi^{2}/cluster", {100, 0., 10.});
      hists.qaTrk2D[QADcaXYPt][st] = t2("hTrkDcaXY_pt", ";p_{T} (GeV/c);DCA_{xy} (cm)", ptAxis, {400, -1., 1.});
      hists.qaTrk2D[QADcaZPt][st] = t2("hTrkDcaZ_pt", ";p_{T} (GeV/c);DCA_{z} (cm)", ptAxis, {300, -3., 3.});
    }
  }

  template <typename C>
  void fillCutQAEvent(int st, const C& col, int nCh, float cent)
  {
    hists.qaEvt1D[QAVtxZ][st]->Fill(col.posZ());
    hists.qaEvt1D[QACent][st]->Fill(cent);
    hists.qaEvt1D[QAOccupancy][st]->Fill(col.trackOccupancyInTimeRange());
    hists.qaEvt2D[QANchNPV][st]->Fill(col.multNTracksPV(), nCh);
    hists.qaEvt2D[QANchCent][st]->Fill(cent, nCh);
  }

  template <typename T>
  void fillCutQATrack(int st, const T& trk)
  {
    hists.qaTrk1D[QAPt][st]->Fill(trk.pt());
    hists.qaTrk1D[QAEta][st]->Fill(trk.eta());
    hists.qaTrk1D[QAItsNCls][st]->Fill(trk.itsNCls());
    hists.qaTrk1D[QAItsChi2][st]->Fill(trk.itsChi2NCl());
    hists.qaTrk1D[QATpcNClsFound][st]->Fill(trk.tpcNClsFound());
    hists.qaTrk1D[QATpcCrossedRows][st]->Fill(trk.tpcNClsCrossedRows());
    hists.qaTrk1D[QATpcCrossedRowsOverFindable][st]->Fill(trk.tpcCrossedRowsOverFindableCls());
    hists.qaTrk1D[QATpcChi2][st]->Fill(trk.tpcChi2NCl());
    hists.qaTrk2D[QADcaXYPt][st]->Fill(trk.pt(), trk.dcaXY());
    hists.qaTrk2D[QADcaZPt][st]->Fill(trk.pt(), trk.dcaZ());
  }

  // (centrality, N_ch) of the selected events of every variation: its event count and the
  // centrality of each N_ch bin with the estimator of the variation.
  void declareNchCent(uint32_t mask)
  {
    for (int v = 0; v < NSyst; ++v) {
      if (!TESTBIT(mask, v) || hists.nchCent[v]) {
        continue;
      }
      hists.nchCent[v] = reg(v).add<TH2>((systPrefix(v) + "Hist2D_globalTracks_cent").c_str(), "cent (%);N_{ch} (global tracks)", kTH2F, {{centAxis1Per}, {nchAxisObs}});
    }
  }

  void declareEff(uint32_t mask)
  {
    for (int v = 0; v < NSyst; ++v) {
      if (!TESTBIT(mask, v)) {
        continue;
      }
      for (int c = 0; c < NEffCat; ++c) {
        hists.eff[v].maps[c] = reg(v).add<TH3>((systPrefix(v) + effMapName[c]).c_str(), ";centrality (%);p_{T} (GeV/c);#eta", kTH3F,
                                               {{centAxisEff}, {effPtEdges(), "p_{T} (GeV/c)"}, {NbinsEtaFine, -EtaFineMax, EtaFineMax}});
      }
    }
  }

  void declareMCQA()
  {
    histos.add("etaTruthReco", ";#eta^{MC};#eta^{reco}", kTH2F, {{NbinsEtaRes, -EtaFineMax, EtaFineMax}, {NbinsEtaRes, -EtaFineMax, EtaFineMax}});
    hists.mcTrackOrigin = histos.add<TH3>("MCQA/Hist3D_Nch_pT_origin", ";N_{ch};p_{T} (GeV/c);origin (0 primary, 1 secondary, 2 other MC collision, 3 no label)", kTH3F, {{nchAxisObs}, {effPtEdges(), "p_{T} (GeV/c)"}, {NOrigin, -0.5, static_cast<double>(NOrigin) - 0.5}});
  }

  // Flattening passes: (centrality, v_z, sign, pT, eta, phi) maps, unweighted (cfgEff off) or with the efficiency
  // weights (cfgEff on); dir = "" (DATA) or "MCReco/".
  std::shared_ptr<THnSparse> bookFlatMap(int v, const std::string& name)
  {
    auto h = reg(v).add<THnSparse>((systPrefix(v) + name).c_str(), ";centrality (%);v_{z} (cm);sign;p_{T} (GeV/c);#eta;#phi;weight", kTHnSparseF,
                                   {{centAxisFlat}, {vzFlatAxis}, {chgAxis}, {pTAxis}, {etaFlatAxis}, {phiAxis}, {NFlatType, -0.5, static_cast<double>(NFlatType) - 0.5}});
    labelAxis(h->GetAxis(NFlatAxes), {"raw", "(1-fake)/eff", "all weights"});
    return h;
  }
  // Mean and fluctuation passes: (sign, pT, eta, phi) of the Base tracks, raw, efficiency-weighted and with all
  // weights, as QA of the flattening (the full map would not fit next to the observables)
  void declareFlatQA(const std::string& dir)
  {
    auto& h = hists.flat[SystBase].qa;
    h = histos.add<THnSparse>((dir + "hFlatQA").c_str(), ";sign;p_{T} (GeV/c);#eta;#phi;weight", kTHnSparseF,
                              {{chgAxis}, {pTAxis}, {etaFlatAxis}, {phiAxis}, {NFlatType, -0.5, static_cast<double>(NFlatType) - 0.5}});
    labelAxis(h->GetAxis(4), {"raw", "(1-fake)/eff", "all weights"});
  }
  void declareFlat(uint32_t mask, const std::string& dir)
  {
    for (int v = 0; v < NSyst; ++v) {
      if (!TESTBIT(mask, v) || hists.flat[v].maps) {
        continue;
      }
      hists.flat[v].maps = bookFlatMap(v, dir + "hFlatMaps");
    }
  }

  // Mean-pass profiles; MC: in MCGen/, MCReco/, MCRecoEffCorr/.
  void declareMean(uint32_t mask, bool isMC)
  {
    static const std::array<std::string, NLevels> mcDir = {"MCGen/", "MCReco/", "MCRecoEffCorr/"};
    const int nLev = isMC ? NLevels : 1;
    for (int v = 0; v < NSyst; ++v) {
      if (!TESTBIT(mask, v)) {
        continue;
      }
      auto& r = reg(v);
      for (int l = 0; l < nLev; ++l) {
        const std::string p = systPrefix(v) + (isMC ? mcDir[l] : std::string{});
        auto& h = hists.mean[v][l];
        // Base: both x axes; variations: the centrality axis
        for (int ax = 0; ax < NXAxes; ++ax) {
          if (v != SystBase && ax == XNch) {
            continue;
          }
          const AxisSpec& xa = ax == XNch ? nchAxisObs : centAxis1Per;
          h.mean[ax] = r.add<TProfile3D>(onXAxis(p + "Prof_Mean_Nch_etabin_obs", ax).c_str(), onXAxis(";N_{ch};#eta-bin;observable (0 #LT[p_{T}]#GT, 1 #LT N#GT, 2 #LT#Sigma p_{T}#GT)", ax).c_str(), kTProfile3D, {{xa}, {etaBinAxis}, {NMeanObs, -0.5, static_cast<double>(NMeanObs) - 0.5}});
          dropBinSumw2(h.mean[ax]);
        }
        if (cfgObs.cfgAziTA) {
          h.qMean = r.add<TProfile3D>((p + "Prof_QMean_Nch_etabin_comp").c_str(), ";N_{ch};#eta-bin;4(n-1) + {Re q_{n}, Im q_{n}, Re o_{n}, Im o_{n}}", kTProfile3D, {{nchAxisQMean}, {etaBinAxis}, {NHarmComp * NHarm, -0.5, NHarmComp * NHarm - 0.5}});
        }
        dropBinSumw2(h.qMean);
      }
    }
  }

  // Fluctuation-pass profiles named prefix + name + suffix, with x axis ax.
  // nCnMax: momentum-weighted c_n maps for 2 <= n <= nCnMax (NHarm: Base, or every variation with cfgSystHarm;
  // NHarmBoot: the bootstrap replicas). dnMask: the d_n maps booked (bit n - 1; all: Base, or every variation with
  // cfgSystHarm; BootDnMask: the replicas).
  // pT range ipt > 0: the eta-bin index profile is that of range 0 (h0), the maps get the suffix ptSuffix(ipt).
  // pairReg: registry of the pair-weighted maps of cfgPairRegions (Base: histosPair, replicas: their own; nullptr: none;
  // the replicas keep the sum of squared weights, see dropBinSumw2PW). Ranges off in cfgPtRangeMask get only the shared eta-bin index profile.
  FlucHists declareFluc(HistogramRegistry& r, const std::string& p, const std::string& s, int xAx, const AxisSpec& ax, int nCnMax, uint32_t dnMask, int ipt, const FlucHists* h0, HistogramRegistry* pairReg = nullptr, int nPW = 0)
  {
    FlucHists h;
    auto n = [&](const char* name) { return onXAxis(p + name + s + ptSuffix(ipt), xAx); };
    auto t = [&](const char* title) { return onXAxis(title, xAx); };
    if (ipt > 0) {
      h.obs = h0->obs;
    } else {
      h.obs = r.add<TProfile3D>(n("Prof_Obs_Nch_etabin_obs").c_str(), t(";N_{ch};#eta-bin;observable (0 N, 1 [p_{T}], 2 c_{2}, 3 c_{3}, 4 C_{2}^{sub} mirror, 5 unused, 6 N(N-1))").c_str(), kTProfile3D, {{ax}, {etaBinAxis}, {NFlucObs, -0.5, static_cast<double>(NFlucObs) - 0.5}});
    }
    if (!ptRangeOn(ipt)) {
      return h; // range off (cfgPtRangeMask): only the eta-bin index profile, shared by the ranges
    }
    h.c2Sub2D = r.add<TProfile3D>(n("Prof_C2Sub2D_Nch_etaA_etaC").c_str(), t(";N_{ch};#eta_{A};#eta_{C}").c_str(), kTProfile3D, {{ax}, {etaAxis}, {etaAxis}});
    h.cNN2D = r.add<TProfile3D>(n("Prof_CNN2D_Nch_etaA_etaC").c_str(), t(";N_{ch};#eta_{A};#eta_{C};#LT #delta N_{A} #delta N_{C}#GT").c_str(), kTProfile3D, {{ax}, {etaAxis}, {etaAxis}});
    if (cfgObs.cfgAziTA) {
      h.c2TA2D = r.add<TProfile3D>(n("Prof_C2SubTA2D_Nch_etaA_etaC").c_str(), t(";N_{ch};#eta_{A};#eta_{C};C_{TA} = (C_{T} + 2C_{A})/3").c_str(), kTProfile3D, {{ax}, {etaAxis}, {etaAxis}});
      h.c1Sub2D = r.add<TProfile3D>(n("Prof_C2SubCos1_2D_Nch_etaA_etaC").c_str(), t(";N_{ch};#eta_{A};#eta_{C};c_{1}").c_str(), kTProfile3D, {{ax}, {etaAxis}, {etaAxis}});
      for (int ih = 1; ih < std::min(nCnMax, NHarm); ++ih) {
        h.cn2D[ih] = r.add<TProfile3D>(n(Form("Prof_C2SubCos%d_2D_Nch_etaA_etaC", ih + 1)).c_str(), t(Form(";N_{ch};#eta_{A};#eta_{C};c_{%d}", ih + 1)).c_str(), kTProfile3D, {{ax}, {etaAxis}, {etaAxis}});
      }
      for (int ih = 0; ih < NHarm; ++ih) {
        if (!TESTBIT(dnMask, ih)) {
          continue;
        }
        h.dn2D[ih] = r.add<TProfile3D>(n(Form("Prof_PairCos%d_2D_Nch_etaA_etaC", ih + 1)).c_str(), t(Form(";N_{ch};#eta_{A};#eta_{C};d_{%d}", ih + 1)).c_str(), kTProfile3D, {{ax}, {etaAxis}, {etaAxis}});
      }
    }
    if (pairReg && cfgObs.cfgPairRegions > 0) {
      static const std::array<const char*, NPairRegions> regName = {"Near", "Trans", "Away"};
      auto& rp = *pairReg;
      h.c2Sub2DPW = rp.add<TProfile3D>(n("Prof_C2SubPW2D_Nch_etaA_etaC").c_str(), t(";N_{ch};#eta_{A};#eta_{C};C_{2}^{sub}, pair-weighted").c_str(), kTProfile3D, {{ax}, {etaAxis}, {etaAxis}});
      if (cfgObs.cfgAziTA) {
        for (int ih = 0; ih < std::min(nPW, NHarmPWMax); ++ih) {
          h.cnPW[ih] = rp.add<TProfile3D>(n(Form("Prof_C2SubCos%dPW_2D_Nch_etaA_etaC", ih + 1)).c_str(), t(Form(";N_{ch};#eta_{A};#eta_{C};c_{%d}, pair-weighted", ih + 1)).c_str(), kTProfile3D, {{ax}, {etaAxis}, {etaAxis}});
        }
      }
      for (int rg = 0; rg < NPairRegions; ++rg) {
        h.reg[rg] = rp.add<TProfile3D>(n(Form("Prof_C2SubReg%sPW2D_Nch_etaA_etaC", regName[rg])).c_str(), t(Form(";N_{ch};#eta_{A};#eta_{C};C_{%s}, pair-weighted", regName[rg])).c_str(), kTProfile3D, {{ax}, {etaAxis}, {etaAxis}});
      }
    }
    return h;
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
    for (const auto& p : {h.obs, h.c2Sub2D, h.cNN2D, h.c2TA2D, h.c1Sub2D}) {
      dropBinSumw2(p);
    }
    for (const auto& p : h.cn2D) {
      dropBinSumw2(p);
    }
    for (const auto& p : h.dn2D) {
      dropBinSumw2(p);
    }
  }

  // Pair-weighted maps outside the replicas: the per-bin sum of squared weights only serves the profile's own error
  // (the uncertainties come from the replicas), so it is dropped: a quarter of their memory. Values are unchanged.
  static void dropBinSumw2PW(const FlucHists& h)
  {
    dropBinSumw2(h.c2Sub2DPW);
    for (const auto& p : h.cnPW) {
      dropBinSumw2(p);
    }
    for (const auto& p : h.reg) {
      dropBinSumw2(p);
    }
  }

  // Fluctuation profiles of every variation, level and pT range: Base on the N_ch axis and (cfgCentAxis) the
  // centrality axis, every variation on the centrality axis.
  void declareFlucAll(uint32_t mask, bool isMC)
  {
    static const std::array<std::string, NLevels> mcDir = {"MCGen/", "MCReco/", "MCRecoEffCorr/"};
    const int nLev = isMC ? NLevels : 1;
    for (int v = 0; v < NSyst; ++v) {
      if (!TESTBIT(mask, v)) {
        continue;
      }
      for (int l = 0; l < nLev; ++l) {
        for (int ax = 0; ax < NXAxes; ++ax) {
          auto& hv = hists.fluc[ax][v][l];
          if (v != SystBase && ax == XNch) {
            continue;
          }
          if (v == SystBase && ax == XCent && !cfgCentAxis) {
            continue;
          }
          for (int ipt = 0; ipt < ptRange.n; ++ipt) {
            const bool allHarm = v == SystBase || cfgSyst.cfgSystHarm;
            // pair-weighted maps (cfgPairRegions): Base on N_ch with c_1 ... c_cfgNHarmPW (histosPair); Base and the DATA
            // variations on centrality with c_1 (the variation shifts of the pair-weighted results)
            HistogramRegistry* pairReg = nullptr;
            int nPW = 0;
            if (cfgObs.cfgPairRegions > 0) {
              if (v == SystBase) {
                pairReg = &histosPair;
                nPW = ax == XNch ? cfgObs.cfgNHarmPW.value : NHarmPWVar;
              } else if (!isMC && ax == XCent) {
                pairReg = &reg(v);
                nPW = NHarmPWVar;
              }
            }
            hv[ipt] = declareFluc(reg(v), systPrefix(v) + (isMC ? mcDir[l] : std::string{}), "", ax, ax == XNch ? nchAxisObs : centAxis1Per, allHarm ? NHarm : 1, allHarm ? (1u << static_cast<uint32_t>(NHarm)) - 1u : 0u, ipt, hv.data(), pairReg, nPW);
            dropBinSumw2(hv[ipt]);
            dropBinSumw2PW(hv[ipt]);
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
        hists.boot[s][ipt] = declareFluc(bootReg(s), "Bootstrap/", Form("_sample%d", cfgBootstrapFirst + s), bootstrap.axis, bootstrap.axis == XNch ? nchAxisBoot : centAxis1Per, NHarmBoot, BootDnMask, ipt, hists.boot[s].data(), &bootReg(s), std::min(NHarmPWBoot, cfgObs.cfgNHarmPW.value));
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
    declareMean(maskAll, true);
    histos.add("Prof_Weights_pT_type", ";p_{T};weight (0 eff, 1 fake, 2 w)", kTProfile2D, {{effPtEdges(), "p_{T} (GeV/c)"}, {3, -0.5, 2.5}});
  }

  void declareMCFlucHists()
  {
    declareNchCent(maskAll);
    declareFlatQA("MCReco/");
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
    declareMean(maskAll, false);
    histos.add("Prof_Weights_pt_eta_type", ";p_{T} (GeV/c);#eta;weight (0 eff, 1 fake, 2 w_{#phi})", kTProfile3D, {{effPtEdges(), "p_{T} (GeV/c)"}, {NbinsEtaFine, -EtaFineMax, EtaFineMax}, {3, -0.5, 2.5}});
  }

  void declareDataFlucHists()
  {
    if (cfgReplicasOnly) {
      declareBootstrapHists();
      return;
    }
    declareNchCent(maskAll);
    declareFlatQA("");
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
  // minimum count, sparse rows keep their weights. Weights above cfgFlatWeightMax (> 0) are set to it: a nearly empty
  // bin of a filled row (a dead region of one run) would otherwise give a few tracks weights of 10^2 - 10^4.
  std::shared_ptr<FlatWeights> buildWeightMapFromRaw(const THnSparse* hRaw, int type, const char* mapName)
  {
    auto map = std::make_shared<FlatWeights>();
    std::size_t nCells = 1;
    for (int i = 0; i < NFlatAxes; ++i) {
      copyAxis(&map->axes[i], hRaw->GetAxis(i));
      nCells *= static_cast<std::size_t>(hRaw->GetAxis(i)->GetNbins());
    }
    // counts of the requested type, from the filled bins of the sparse map
    map->w.assign(nCells, 0.f);
    std::array<int, NFlatAxes + 1> c{};
    int64_t nFilled = 0;
    for (int64_t i = 0; i < hRaw->GetNbins(); ++i) {
      const double content = hRaw->GetBinContent(i, c.data());
      if (c[NFlatAxes] != type + 1) {
        continue;
      }
      ++nFilled;
      std::size_t idx = 0;
      bool inside = true;
      for (int a = 0; a < NFlatAxes && inside; ++a) {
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
      LOGF(fatal, "Flattening map '%s' has no entries of weight type %d: the flattening pass ran with another cfgEff (rerun it with cfgEff = %d)", mapName, type, static_cast<int>(type == FlatWtd));
    }
    const int nPhi = map->axes[NFlatAxes - 1].GetNbins();
    const float wMax = cfgFlatWeightMax;
    int nCapped = 0;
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
        if (wMax > 0.f && x > wMax) {
          x = wMax;
          ++nCapped;
        }
      }
    }
    LOGF(info, "Flattening weight map '%s' built (%zu cells, %d set to cfgFlatWeightMax = %g).", mapName, nCells, nCapped, wMax);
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
    if (v == SystBase) {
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
    std::array<TH3*, NEffCat> h{};
    for (int c = 0; c < NEffCat; ++c) {
      h[c] = dynamic_cast<TH3*>(lst->FindObject(effMapName[c].c_str()));
      if (!h[c]) {
        LOGF(error, "Missing efficiency map %s in %s", effMapName[c].c_str(), path.c_str());
        releaseCcdbList(lst, path);
        return false;
      }
    }
    auto* eff = dynamic_cast<TH3*>(h[EffRecoMatchedPrim]->Clone(Form("hEff_%d", s)));
    auto* fake = dynamic_cast<TH3*>(h[EffRecoSec]->Clone(Form("hFake_%d", s)));
    eff->SetDirectory(nullptr);
    fake->SetDirectory(nullptr);
    fake->Add(h[EffRecoOtherColl]);
    fake->Add(h[EffRecoFake]);
    // integrated over centrality (one centrality bin), for empty or invalid cells
    const int nCent = eff->GetNbinsX();
    auto ratio = [&](TH3* num, TH3* den, const char* name) {
      auto* r = num->RebinX(nCent, name);
      std::unique_ptr<TH3> d(den->RebinX(nCent, Form("%s_den", name)));
      r->SetDirectory(nullptr);
      r->Divide(d.get());
      return r;
    };
    inputs[s].hEffPtEta = ratio(eff, h[EffAllPrim], Form("hEff_%d_ptEta", s));
    inputs[s].hFakePtEta = ratio(fake, h[EffAllReco], Form("hFake_%d_ptEta", s));
    eff->Divide(h[EffAllPrim]);
    fake->Divide(h[EffAllReco]);
    inputs[s].hEff = eff;
    inputs[s].hFake = fake;
    releaseCcdbList(lst, path); // eff, fake and the centrality-integrated ratios are independent copies
    return true;
  }

  std::shared_ptr<FlatWeights> loadFlatMap(int s, const std::string& path, const std::string& dir, int64_t now, bool keepList)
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
    const std::array<const AxisSpec*, NFlatAxes> ax = {&centAxisFlat, &vzFlatAxis, &chgAxis, &pTAxis, &etaFlatAxis, &phiAxis};
    bool sameLayout = hRaw->GetNdimensions() == NFlatAxes + 1;
    for (int i = 0; sameLayout && i < NFlatAxes; ++i) {
      const TAxis* a = hRaw->GetAxis(i);
      sameLayout = a->GetNbins() == ax[i]->getNbins() && std::abs(a->GetXmin() - ax[i]->binEdges.front()) < EtaEdgeTolerance &&
                   std::abs(a->GetXmax() - ax[i]->binEdges.back()) < EtaEdgeTolerance;
      if (sameLayout && ax[i]->binEdges.size() == static_cast<std::size_t>(a->GetNbins()) + 1) {
        for (int b = 1; sameLayout && b <= a->GetNbins(); ++b) {
          sameLayout = std::abs(a->GetBinLowEdge(b) - ax[i]->binEdges[b - 1]) < EtaEdgeTolerance;
        }
      }
    }
    if (!sameLayout) {
      LOGF(fatal, "Flattening map %s in %s has %d axes (axis 0: %d bins, %s); this job needs (centrality, v_z, sign, pT, eta, phi, type) with %d, %d, 2, %d, %d, %d bins: rerun the flattening pass",
           hName.c_str(), path.c_str(), hRaw->GetNdimensions(), hRaw->GetAxis(0)->GetNbins(), hRaw->GetAxis(0)->GetTitle(), centAxisFlat.getNbins(),
           vzFlatAxis.getNbins(), pTAxis.getNbins(), etaFlatAxis.getNbins(), phiAxis.getNbins());
      return nullptr;
    }
    if (!(hRaw->GetEntries() > 0.)) {
      LOGF(warning, "Flattening map '%s' in %s is empty", hName.c_str(), path.c_str());
      if (!keepList) {
        releaseCcdbList(lst, path);
      }
      return nullptr;
    }
    auto weights = buildWeightMapFromRaw(hRaw, cfgEff ? FlatWtd : FlatRaw, Form("hFlatWeight_%d", s));
    if (!keepList) {
      releaseCcdbList(lst, path);
    }
    return weights;
  }

  // cfgFlatPerRun: the flattening maps of run replace those in use (once per run: a Hyperloop job reads one run).
  // A variation without a usable map for the run keeps its run-integrated map (warning); the variations sharing a map follow it.
  void updateFlatMaps(int run)
  {
    if (!cfgFlatPerRun || !cfgFlat || run == flatRun) {
      return;
    }
    const int64_t now = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
    for (int s = 0; s < NSyst; ++s) {
      if (!TESTBIT(flatSources, s)) {
        continue;
      }
      const std::string path = flatPath + "_run" + std::to_string(run) + systSuffix(s);
      auto map = loadFlatMap(s, path, flatDir, now, false);
      if (map) {
        inputs[s].hFlat = map;
        LOGF(info, "Run %d: flattening map of %s from %s", run, systName[s].c_str(), path.c_str());
      } else {
        inputs[s].hFlat = flatInteg[s];
        LOGF(warning, "cfgFlatPerRun: no usable flattening map of %s for run %d at %s; the run-integrated map is used", systName[s].c_str(), run, path.c_str());
      }
    }
    for (int v = 0; v < NSyst; ++v) {
      const int s = flatSource(v);
      if (s >= 0 && TESTBIT(flatSources, s)) {
        inputs[v].hFlat = inputs[s].hFlat;
      }
    }
    flatRun = run;
  }

  // Mean-pass objects of variation v for the fluctuation pass.
  void loadMeans(int v, const std::string& path, bool isMC, int64_t now)
  {
    static const std::array<std::string, NLevels> mcDir = {"MCGen/", "MCReco/", "MCRecoEffCorr/"};
    auto* lst = ccdb->getForTimeStamp<TList>(path, now);
    if (!lst) {
      dropSyst(v, "no mean-pT list at " + path);
      return;
    }
    const int nLev = isMC ? NLevels : 1;
    // x axes whose means this job reads. Base: N_ch for its profiles (not with cfgReplicasOnly) and the N_ch replicas,
    // centrality for its profiles with cfgCentAxis and the centrality replicas. Variations: centrality.
    const bool isBase = v == SystBase;
    const bool replicasOfV = isBase && bootstrap.on;
    const std::array<bool, NXAxes> needAx = {isBase && (!cfgReplicasOnly || (replicasOfV && bootstrap.axis == XNch)),
                                             !isBase || (cfgCentAxis && !cfgReplicasOnly) || (replicasOfV && bootstrap.axis == XCent)};
    for (int l = 0; l < nLev; ++l) {
      const std::string d = isMC ? mcDir[l] : std::string{};
      for (int ax = 0; ax < NXAxes; ++ax) {
        if (!needAx[ax]) {
          continue;
        }
        const std::string meanName = onXAxis(d + "Prof_Mean_Nch_etabin_obs", ax);
        loadProfileFromList(lst, meanName.c_str(), inputs[v].pmean[ax][l]);
        if (!inputs[v].pmean[ax][l]) {
          std::string why = meanName;
          why += " missing in ";
          why += path;
          if (ax == XCent) {
            why += " (rerun the mean pass with cfgCentAxis)";
          }
          dropSyst(v, why);
          return;
        }
        // The fluctuation pass reads its reference at (x bin, eta bin), so the binning of the
        // mean pass has to be the same.
        const auto* p = inputs[v].pmean[ax][l];
        const AxisSpec& xa = ax == XNch ? nchAxisObs : centAxis1Per;
        const double xWidth = ax == XNch ? static_cast<double>(nchWidth) : (centAxis1Per.binEdges[1] - centAxis1Per.binEdges[0]) / centAxis1Per.getNbins();
        if (p->GetYaxis()->GetNbins() != ptRange.n * (nEta + 1) ||
            p->GetXaxis()->GetNbins() != xa.getNbins() ||
            std::abs(p->GetXaxis()->GetBinWidth(1) - xWidth) > FloatEpsilon ||
            std::abs(p->GetXaxis()->GetXmin() - xa.binEdges[0]) > FloatEpsilon) {
          LOGF(fatal,
               "Mean pass %s: %s has %d x bins of width %.2f from %.1f and %d (pT range, eta) bins; this job uses %d bins "
               "of width %.2f from %.1f and %d = %d pT range(s) x %d eta bins. Rerun the mean pass with the same binning "
               "(cfgNchBinWidth*, cfgEtaBinWidth).",
               path.c_str(), meanName.c_str(), p->GetXaxis()->GetNbins(), p->GetXaxis()->GetBinWidth(1), p->GetXaxis()->GetXmin(),
               p->GetYaxis()->GetNbins(), xa.getNbins(), xWidth, xa.binEdges[0], ptRange.n * (nEta + 1), ptRange.n, nEta + 1);
        }
      }
      if (cfgObs.cfgAziTA) {
        loadProfileFromList(lst, (d + "Prof_QMean_Nch_etabin_comp").c_str(), inputs[v].pqmean[l]);
        if (!inputs[v].pqmean[l] || inputs[v].pqmean[l]->GetZaxis()->GetNbins() != NHarmComp * NHarm ||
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
    const int nMax = (cfgSys == PbPb) ? cfgNch.cfgNchPbMax.value : (cfgSys == kpp ? cfgNch.cfgNchPPMax.value : cfgNch.cfgNchOMax.value);
    if (cfgSys == PbPb) {
      multQAAxis = {nMax / 2, BinOffset, nMax + BinOffset, "Nch", "PV-contributor track multiplicity"};
    } else {
      multQAAxis = {nMax, BinOffset, nMax + BinOffset, "Nch", "PV-contributor track multiplicity"};
    }
    {
      // bin k holds k*width ... (k+1)*width - 1 tracks
      auto makeNchAxis = [&](int width) {
        if (width < 1) {
          LOGF(fatal, "N_ch bin width must be >= 1 (got %d)", width);
        }
        const int nb = (nMax + width - 1) / width;
        return AxisSpec{nb, -BinOffset, nb * width - BinOffset, "N_{ch}"};
      };
      const bool pp = (cfgSys == kpp);
      nchWidth = (cfgSys == PbPb) ? cfgNch.cfgNchBinWidthPbPb.value : (pp ? cfgNch.cfgNchBinWidthPP.value : cfgNch.cfgNchBinWidthOO.value);
      nchAxisObs = makeNchAxis(nchWidth);
      // N_ch-axis replicas: coarse bins made of whole nominal bins. Both axes start at -0.5 and must end at the same
      // edge, so that each replica bin is exactly a set of nominal bins.
      const int bootWidth = (cfgSys == PbPb) ? cfgNch.cfgBootNchBinWidthPbPb.value : (pp ? cfgNch.cfgBootNchBinWidthPP.value : cfgNch.cfgBootNchBinWidthOO.value);
      const int nchEnd = nchAxisObs.getNbins() * nchWidth;
      if (bootWidth < nchWidth || bootWidth % nchWidth != 0 || nchEnd % bootWidth != 0) {
        LOGF(fatal, "cfgBootNchBinWidth* = %d must be an integer multiple of the N_ch bin width %d and divide the axis length %d (edges aligned at -0.5)",
             bootWidth, nchWidth, nchEnd);
      }
      nchAxisBoot = makeNchAxis(bootWidth);
      nchAxisQMean = AxisSpec{NQMeanNchBins, -BinOffset, nMax - BinOffset, "N_{ch}"};
    }
    // flattening-map axes: v_z in FlatVzBinWidth bins over the loosest cut of all variations (Vz12: +-12 cm),
    // whatever the variations of this job, so that every pass has the same layout, with every v_z cut (Base, Vz, Vz12)
    // on a bin edge; eta in FlatEtaBinWidth bins over |eta| < cfgCutEta
    {
      const float vzMax = std::max(cfgEvSel.cfgVtxZCut.value, SystVtxZCutLoose);
      const float etaMax = cfgCutEta.value;
      const int nVz = static_cast<int>(std::lround(2.f * vzMax / FlatVzBinWidth));
      const int nEtaFlat = static_cast<int>(std::lround(2.f * etaMax / FlatEtaBinWidth));
      auto onVzEdge = [&](float cut) {
        const float k = (cut + vzMax) / FlatVzBinWidth;
        return std::abs(k - std::round(k)) * FlatVzBinWidth < EtaEdgeTolerance;
      };
      if (!onVzEdge(cfgEvSel.cfgVtxZCut.value) || !onVzEdge(SystVtxZCut)) {
        LOGF(fatal, "flattening maps: the v_z cuts %.2f cm (Base) and %.2f cm (Vz) must be edges of the %.2f cm v_z bins over +-%.2f cm",
             cfgEvSel.cfgVtxZCut.value, SystVtxZCut, FlatVzBinWidth, vzMax);
      }
      if (nVz < 1 || std::abs(nVz * FlatVzBinWidth - 2.f * vzMax) > EtaEdgeTolerance || nEtaFlat < 1 ||
          std::abs(nEtaFlat * FlatEtaBinWidth - 2.f * etaMax) > EtaEdgeTolerance) {
        LOGF(fatal, "flattening maps: the v_z range 2 x %.2f cm must be a multiple of %.2f cm and cfgCutEta = %.2f of %.2f", vzMax, FlatVzBinWidth, etaMax, FlatEtaBinWidth / 2.f);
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
    const auto effEtaBinWidth = static_cast<float>(cfgEtaBinWidth);

    // ---- observable pT ranges: fixed, all filled in the mean and fluctuation passes ----
    ptRange.n = NPtMax;
    for (int k = 0; k < NPtMax; ++k) {
      ptRange.lo[k] = PtRanges[k][0];
      ptRange.hi[k] = PtRanges[k][1];
    }
    {
      constexpr uint32_t AllPt = (1u << static_cast<uint32_t>(NPtMax)) - 1u;
      if (cfgObs.cfgPtRangeMask.value <= 0 || (static_cast<uint32_t>(cfgObs.cfgPtRangeMask.value) & ~AllPt) != 0u) {
        LOGF(fatal, "cfgPtRangeMask = %d: a nonzero combination of bits 0 to %d", cfgObs.cfgPtRangeMask.value, NPtMax - 1);
      }
      ptRange.mask = static_cast<uint32_t>(cfgObs.cfgPtRangeMask.value);
    }
    if (cfgRunGetEff || cfgRunGetMCFlat || cfgRunGetDataFlat) {
      LOGF(info, "Efficiency/flattening pass: maps filled over the pT range [%.2f, %.2f] GeV/c", PtMin, PtMax);
    }
    if (cfgRunMCMean || cfgRunMCFluc || cfgRunDataMean || cfgRunDataFluc) {
      std::string ranges;
      for (int k = 0; k < ptRange.n; ++k) {
        ranges += Form("%s(%.2f, %.2f]%s", k > 0 ? ", " : "", ptRange.lo[k], ptRange.hi[k], ptSuffix(k).c_str());
      }
      LOGF(info, "Mean/fluctuation pass: tracks in [%.2f, %.2f] GeV/c, observable pT ranges %s GeV/c; fluctuation pass: cfgPtRangeMask = %u", PtMin, PtMax, ranges.c_str(), ptRange.mask);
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
      if (nHalf < 1 || std::abs(nHalf * width - halfEta) > EtaEdgeTolerance || nHalfCut < 1 ||
          std::abs(nHalfCut * width - cfgCutEta) > EtaEdgeTolerance || cfgCutEta > halfEta + EtaEdgeTolerance) {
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
      if (nEta > NEtaMax) {
        LOGF(fatal, "nEta=%d exceeds NEtaMax=%d (raise the cap or widen the eta bin width)", nEta, NEtaMax);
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

    // ---- variations ----
    // Base is always on in the efficiency and flattening passes (other variations borrow its maps); a
    // mean/fluctuation job may leave it out, so that split groups of variations do not all repeat Base.
    const bool mapPassMask = cfgRunGetEff || cfgRunGetMCFlat || cfgRunGetDataFlat;
    // cfgReplicasOnly: Base only (the replicas are Base)
    const uint32_t active = cfgReplicasOnly ? 1u : (static_cast<uint32_t>(cfgSyst.cfgSystMask.value) | (mapPassMask ? 1u : 0u)) & AllSystMask;
    if (active == 0) {
      LOGF(fatal, "cfgSystMask = %d selects no variation", cfgSyst.cfgSystMask.value);
    }
    if (!TESTBIT(active, SystBase)) {
      LOGF(info, "Base is off in this job (cfgSystMask = %d): split group of variations only", cfgSyst.cfgSystMask.value);
    }
    maskAll = maskEff = maskFlat = 0;
    for (int v = 0; v < NSyst; ++v) {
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
    itsLayerNom = cfgEvSel.cfgITSLayerCut >= 0 ? cfgEvSel.cfgITSLayerCut.value : (isPP ? ITSLayer0123 : ITSLayersAll);
    if (itsLayerNom == ITSLayersAll) {
      itsLayerVar = ITSLayer0123;
    } else if (itsLayerNom == ITSLayer0123) {
      itsLayerVar = ITSLayer3;
    } else {
      itsLayerVar = ITSLayersAll;
    }
    occupancyMax = (cfgSys == PbPb) ? cfgSyst.cfgSystOccMaxPbPb.value : (isPP ? cfgSyst.cfgSystOccMaxPP.value : cfgSyst.cfgSystOccMaxOO.value);
    pupNSigma = (cfgSys == PbPb) ? cfgPileup.cfgPupnSigPbPb.value : (isPP ? cfgPileup.cfgPupnSigPP.value : cfgPileup.cfgPupnSigOO.value);
    vzMaxActive = TESTBIT(maskAll, SystVz12) ? std::max(cfgEvSel.cfgVtxZCut.value, SystVtxZCutLoose) : cfgEvSel.cfgVtxZCut.value;
    if (cfgEvSel.cfgCentralityChoice == SystCentralityChoice && TESTBIT(maskAll, SystCent)) {
      LOGF(warning, "systCent uses the same centrality estimator as Base (%d).", cfgEvSel.cfgCentralityChoice.value);
    }

    // bootstrap: Base data fluctuation pass only
    if (cfgBootstrapAxis < 0 || cfgBootstrapAxis > NXAxes || cfgBootstrapFirst < 0) {
      LOGF(fatal, "cfgBootstrapAxis = %d (0 none, 1 N_ch, 2 centrality), cfgBootstrapFirst = %d (>= 0)", cfgBootstrapAxis.value, cfgBootstrapFirst.value);
    }
    bootstrap.on = cfgRunDataFluc && (cfgNBootstrap > 0) && (cfgBootstrapAxis > 0) && TESTBIT(maskAll, SystBase); // replicas of Base only
    bootstrap.axis = cfgBootstrapAxis > 0 ? cfgBootstrapAxis - 1 : XNch;
    if (cfgReplicasOnly && !bootstrap.on) {
      LOGF(fatal, "cfgReplicasOnly needs the DataFluc pass with replicas (cfgNBootstrap > 0, cfgBootstrapAxis > 0)");
    }
    bootstrap.n = bootstrap.on ? cfgNBootstrap.value : 0;
    if (cfgObs.cfgPairRegions < 0 || cfgObs.cfgPairRegions > NPhiRegMax || cfgObs.cfgPairRegions % NPhiRegMult != 0) {
      LOGF(fatal, "cfgPairRegions = %d: 0 (off) or a multiple of %d up to %d", cfgObs.cfgPairRegions.value, NPhiRegMult, NPhiRegMax);
    }
    if (cfgObs.cfgNHarmPW < 1 || cfgObs.cfgNHarmPW > NHarmPWMax) {
      LOGF(fatal, "cfgNHarmPW = %d: 1 to %d", cfgObs.cfgNHarmPW.value, NHarmPWMax);
    }
    if (cfgObs.cfgPairRegions > 0) {
      const int nPhi = cfgObs.cfgPairRegions;
      const int n6 = nPhi / NPhiRegMult, n3 = 2 * n6;
      const double twoPi = 2. * std::acos(-1.);
      for (int k = 0; k < nPhi; ++k) {
        dft.cosT[k] = std::cos(twoPi * k / nPhi);
        dft.sinT[k] = std::sin(twoPi * k / nPhi);
      }
      for (int m = 0; m <= nPhi / 2; ++m) {
        const double norm = (m == 0 || 2 * m == nPhi) ? 1. / nPhi : 2. / nPhi;
        for (int r = 0; r < NPairRegions; ++r) {
          double kh = 0.;
          for (int d = 0; d < nPhi; ++d) {
            const int dist = std::min(d, nPhi - d);
            double kr = 0.;
            if (r == RegNear) {
              kr = dist < n6 ? 1. : (dist == n6 ? 0.5 : 0.);
            } else if (r == RegTrans) {
              kr = (dist > n6 && dist < n3) ? 1. : ((dist == n6 || dist == n3) ? 0.5 : 0.);
            } else {
              kr = dist > n3 ? 1. : (dist == n3 ? 0.5 : 0.);
            }
            kh += kr * dft.cosT[(m * d) % nPhi];
          }
          dft.kernelHat[r][m] = norm * kh;
        }
      }
    }
    if (bootstrap.on && cfgNBootstrap > MaxBoot) {
      LOGF(fatal, "cfgNBootstrap=%d exceeds the maximum of %d replicas", cfgNBootstrap.value, MaxBoot);
    }
    {
      // objects per replica, as booked in declareFluc (per pT range of cfgPtRangeMask: C2Sub, CNN, C_TA,
      // c1 ... c_KNHarmBoot, d_1 ... d_7; once: Obs), all pT ranges in one registry: with the three ranges
      // 1 + 3 x 17 = 52, so 9 per registry and 36 in all; cfgPairRegions adds C2Sub, c_1 ... c_3 (NHarmPWBoot)
      // pair-weighted and the three regions per pT range: 73, 7 per registry, 28 in all
      const int nTA = cfgObs.cfgAziTA ? 1 + NHarmBoot + NDnBoot : 0;
      const int nReg = cfgObs.cfgPairRegions > 0 ? 1 + (cfgObs.cfgAziTA ? std::min(NHarmPWBoot, cfgObs.cfgNHarmPW.value) : 0) + NPairRegions : 0;
      const int nPtOn = std::popcount(ptRange.mask);
      const int perReplica = 1 + nPtOn * (2 + nTA + nReg);
      bootstrap.perReg = MaxRegistryObjects / perReplica;
      const int nFit = std::min(MaxBoot, NBootRegistries * bootstrap.perReg);
      if (bootstrap.on && bootstrap.n > nFit) {
        LOGF(fatal, "%d bootstrap replicas (%d profiles each) exceed the %d registries of %d objects: at most %d fit", bootstrap.n, perReplica, NBootRegistries, MaxRegistryObjects, nFit);
      }
    }
    if (cfgRunMCFluc || cfgRunDataFluc) {
      // fluctuation objects of one variation in histosSystA-E, as booked in declareFlucAll (centrality axis) and
      // declareCounts (+ the (centrality, N_ch) map), with the three pT ranges: 55 (DATA with cfgSystHarm; 70 with the
      // pair-weighted C2Sub, c_1 and regions of cfgPairRegions) and 42 (MC without), so that NSystPerRegistry = 6 fit; MC
      // with cfgSystHarm (159 each) must be split with cfgSystMask
      const int nLev = cfgRunMCFluc ? NLevels : 1;
      const int perRange = 2 + (cfgObs.cfgAziTA ? 2 + (cfgSyst.cfgSystHarm ? 2 * NHarm - 1 : 0) : 0);
      const int perPairVar = (!cfgRunMCFluc && cfgObs.cfgPairRegions > 0) ? 1 + (cfgObs.cfgAziTA ? NHarmPWVar : 0) + NPairRegions : 0;
      const int perVar = nLev * (1 + std::popcount(ptRange.mask) * perRange) + std::popcount(ptRange.mask) * perPairVar + 3;
      std::array<int, NSyst> nInReg{};
      for (int v = 1; v < NSyst; ++v) {
        if (TESTBIT(maskAll, v)) {
          ++nInReg[(v - 1) / NSystPerRegistry];
        }
      }
      const int nVarMax = *std::max_element(nInReg.begin(), nInReg.end());
      if (nVarMax * perVar > MaxRegistryObjects) {
        LOGF(fatal, "%d variations of %d objects each exceed the %d objects of a variation registry: split the variations over several jobs with cfgSystMask",
             nVarMax, perVar, MaxRegistryObjects);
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
    // the variation off, a missing Base input is fatal)
    ccdb->setFatalWhenNull(false);

    std::string sysDir;
    switch (cfgSys) {
      case PbPb:
        sysDir = "PbPbTest";
        break;
      case NeNe:
        sysDir = "NeNeTest";
        break;
      case OO:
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
    const std::string meanTag = cfgNch.cfgMeanTag.value.empty() ? std::string{} : "_" + cfgNch.cfgMeanTag.value;
    const std::string pathMCMean = cfgCCDBUserPath.value + "/" + sysDir + "/Job2_MCMean" + meanTag;
    const std::string pathDataFlat = cfgCCDBUserPath.value + "/" + sysDir + "/Job1_DataFlatMaps";
    const std::string pathDataMean = cfgCCDBUserPath.value + "/" + sysDir + "/Job2_DataMean" + meanTag;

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
      std::array<int8_t, NSyst> loaded{};
      for (int v = 0; v < NSyst; ++v) {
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
      flatPath = path;
      flatDir = dir;
      std::array<int8_t, NSyst> loaded{};
      for (int v = 0; v < NSyst; ++v) {
        const int s = flatSource(v);
        if (!TESTBIT(maskAll, v) || s < 0) {
          continue;
        }
        if (loaded[s] == 0) {
          inputs[s].hFlat = loadFlatMap(s, path + systSuffix(s), dir, now, s == SystBase);
          loaded[s] = inputs[s].hFlat ? 1 : -1;
          if (inputs[s].hFlat) {
            SETBIT(flatSources, s);
            flatInteg[s] = inputs[s].hFlat;
          }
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
            if (prof->GetBinEntries(i) >= MinBandEntries) {
              band.meanRms[i] = {static_cast<float>(prof->GetBinContent(i)), static_cast<float>(prof->GetBinError(i))};
            }
          }
          band.applied = true;
          LOGF(info, "n-sigma pile-up band (%.1f sigma, Pileup %.1f, Pileup6 %.1f) from %s in %s", pupNSigma,
               pupNSigma - SystPupnSigStep, pupNSigma + SystPupnSigStep, name, bandPath.c_str());
        };
        if (wantCent) {
          makeBand("Hist2D_globalTracks_cent", pileupBands[BandCent]);
        }
        if (wantPV) {
          makeBand("Hist2D_globalTracks_PVTracks", pileupBands[BandPV]);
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
      for (int v = 0; v < NSyst; ++v) {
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
    for (int v = 0; v < NSyst; ++v) {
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
    const std::array<double, NFlatAxes + 1> x = {std::min(cent, FlatCentMax), vz, sign, pt, eta, phi, static_cast<double>(cfgEff ? FlatWtd : FlatRaw)};
    h->Fill(x.data(), cfgEff ? w : 1.);
  }
  // Mean and fluctuation passes: a Base track into the (sign, pT, eta, phi) QA map, raw, with the efficiency weight
  // wEff and with all weights w.
  void fillFlatQA(float sign, float pt, float eta, float phi, float w, float wEff)
  {
    const auto& h = hists.flat[SystBase].qa;
    if (!h) {
      return;
    }
    std::array<double, 5> x = {sign, pt, eta, phi, static_cast<double>(FlatRaw)};
    h->Fill(x.data(), 1.);
    x[4] = FlatWtd;
    h->Fill(x.data(), w);
    x[4] = FlatEffWtd;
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
      const float cent = ev.cent[SystBase];

      if (TESTBIT(ev.mask, SystBase)) {
        histos.fill(HIST("hVtxZ_after_sel"), vz);
        histos.fill(HIST("hCentrality"), ev.cent[SystBase]);
        histos.fill(HIST("Hist2D_globalTracks_PVTracks"), multPV, nCh);
        histos.fill(HIST("Hist2D_PVTracks_cent"), ev.cent[SystBase], multPV);
      }
      for (int v = 0; v < NSyst; ++v) {
        if (TESTBIT(ev.mask, v) && hists.nchCent[v]) {
          hists.nchCent[v]->Fill(ev.cent[v], nCh);
        }
      }

      // one entry in the efficiency map of category cat of every variation in mask
      auto fillEffMaps = [&](uint32_t mask, float pt, float eta, int cat) {
        for (int v = 0; v < NSyst; ++v) {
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
        fillEffMaps(ev.mask, particle.pt(), particle.eta(), EffAllPrim);
      }

      // --- reco ---
      for (const auto& track : tracks) {
        const uint32_t trackMask = isTrackSelected(track, ev.mask);
        if (trackMask == 0) {
          continue;
        }
        float pt = track.pt(), eta = track.eta();
        const bool isBase = TESTBIT(trackMask, SystBase);
        const int origin = trackOrigin(track, coll);
        if (isBase) {
          histos.fill(HIST("hPt"), pt);
          histos.fill(HIST("hEta"), eta);
          histos.fill(HIST("hPhi"), track.phi());
          hists.mcTrackOrigin->Fill(nCh, pt, origin);
        }
        fillEffMaps(trackMask, pt, eta, EffAllReco);
        if (origin == OriginPrimary) {
          const auto& mcP = track.mcParticle();
          if (isBase) {
            histos.fill(HIST("etaTruthReco"), mcP.eta(), eta);
          }
          fillEffMaps(trackMask, mcP.pt(), mcP.eta(), EffRecoMatchedPrim);
        } else if (origin == OriginSecondary) {
          fillEffMaps(trackMask, pt, eta, EffRecoSec);
        } else if (origin == OriginOtherColl) {
          fillEffMaps(trackMask, pt, eta, EffRecoOtherColl);
        } else {
          fillEffMaps(trackMask, pt, eta, EffRecoFake);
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

      if (TESTBIT(ev.mask, SystBase)) {
        histos.fill(HIST("hVtxZ_after_sel"), vz);
        histos.fill(HIST("hCentrality"), ev.cent[SystBase]);
        histos.fill(HIST("Hist2D_globalTracks_PVTracks"), multPV, nCh);
        histos.fill(HIST("Hist2D_PVTracks_cent"), ev.cent[SystBase], multPV);
      }
      for (int v = 0; v < NSyst; ++v) {
        if (TESTBIT(ev.mask, v) && hists.nchCent[v]) {
          hists.nchCent[v]->Fill(ev.cent[v], nCh);
        }
      }

      std::array<float, NSyst> w{};
      for (const auto& track : tracks) {
        const uint32_t trackMask = isTrackSelected(track, ev.mask);
        if (trackMask == 0) {
          continue;
        }
        float pt = track.pt();
        if (pt <= PtMin || pt > PtMax) { // map range
          continue;
        }
        float eta = track.eta(), phi = track.phi();
        float sign = track.sign();
        if (TESTBIT(trackMask, SystBase)) {
          histos.fill(HIST("hPt"), pt);
          histos.fill(HIST("hEta"), eta);
          histos.fill(HIST("hPhi"), phi);
        }

        // efficiency weights only: the flattening map is what this pass measures
        float eff = 1.f, fake = 0.f, flatWeight = 1.f;
        const uint32_t weightMask = getTrackWeights(trackMask, ev.cent, vz, sign, pt, eta, phi, false, w, eff, fake, flatWeight);
        for (int v = 0; v < NSyst; ++v) {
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
                     FilteredTCs const& mcTracks, aod::McParticles const& mcParticles, aod::BCs const&)
  {
    const int64_t best = bestRecoCollision(recoCollisions);
    for (const auto& coll : recoCollisions) {
      if (coll.globalIndex() != best) {
        continue;
      }
      updateFlatMaps(coll.bc().runNumber()); // MC: the anchor run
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

      if (TESTBIT(ev.mask, SystBase)) {
        histos.fill(HIST("hVtxZ_after_sel"), vz);
        histos.fill(HIST("hCentrality"), ev.cent[SystBase]);
        histos.fill(HIST("Hist2D_globalTracks_PVTracks"), multPV, nCh);
        histos.fill(HIST("Hist2D_PVTracks_cent"), ev.cent[SystBase], multPV);
      }
      for (int v = 0; v < NSyst; ++v) {
        if (TESTBIT(ev.mask, v) && hists.nchCent[v]) {
          hists.nchCent[v]->Fill(ev.cent[v], nCh);
        }
      }

      for (int v = 0; v < NSyst; ++v) {
        if (TESTBIT(ev.mask, v)) {
          resetSums(v);
        }
      }

      // --- truth: independent of the track cuts, copied to every selected variation ---
      PtSums& sumsTru = sums[SystBase][Gen];
      if (!TESTBIT(ev.mask, SystBase)) {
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
      for (int v = 1; v < NSyst; ++v) {
        if (TESTBIT(ev.mask, v)) {
          for (int ipt = 0; ipt < ptRange.n; ++ipt) {
            sums[v][Gen][ipt] = sumsTru[ipt];
          }
        }
      }

      // --- reco ---
      std::array<float, NSyst> w{};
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
        if (TESTBIT(trackMask, SystBase) && inPt0) {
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
          for (int v = 0; v < NSyst; ++v) {
            if (TESTBIT(trackMask, v)) {
              addTrack(sums[v][Reco], ptMask, ieta, pt, 1., cs);
            }
          }
        }

        float eff = 1.f, fake = 0.f, flatWeight = 1.f;
        const uint32_t weightMask = getTrackWeights(trackMask, ev.cent, vz, sign, pt, eta, phi, true, w, eff, fake, flatWeight);
        if (weightMask == 0) {
          continue;
        }
        if (TESTBIT(weightMask, SystBase) && inPt0) {
          histos.fill(HIST("Prof_Weights_pT_type"), pt, 0, eff);
          histos.fill(HIST("Prof_Weights_pT_type"), pt, 1, fake);
          histos.fill(HIST("Prof_Weights_pT_type"), pt, 2, w[SystBase]);
          fillFlatQA(sign, pt, eta, phi, w[SystBase], (1.f - fake) / eff);
        }

        // reco, efficiency-corrected
        for (int ieta = 0; ieta < nEta; ++ieta) {
          if (eta <= etaLw[ieta] || eta > etaUp[ieta]) {
            continue;
          }
          for (int v = 0; v < NSyst; ++v) {
            if (TESTBIT(weightMask, v)) {
              addTrack(sums[v][RecoEffCorr], ptMask, ieta, pt, w[v], cs);
            }
          }
        }
      }
      flushTrackCounts();

      // --- <[pT]> and <N> per eta bin ---
      for (int v = 0; v < NSyst; ++v) {
        if (!TESTBIT(ev.mask, v)) {
          continue;
        }
        // x of every level: the reco N_ch and the reco centrality of the variation (also at generator level)
        // x on each axis; no centrality-axis fill without a valid centrality (not finite or < 0)
        const std::array<float, NXAxes> xv = {nCh, ev.cent[v]};
        for (int l = 0; l < NLevels; ++l) {
          const auto& h = hists.mean[v][l];
          for (int ipt = 0; ipt < ptRange.n; ++ipt) {
            const auto& s = sums[v][l][ipt];
            for (int ieta = 0; ieta < nEta; ++ieta) {
              const int y = etaIdx(ipt, ieta);
              const double n = s.wk[ieta][1];
              fillQMean(h.qMean, s, ieta, y, nCh);
              const double mpt = n > FloatEpsilon ? s.pmwk[ieta][1][1] / n : std::numeric_limits<double>::quiet_NaN();
              for (int ax = 0; ax < NXAxes; ++ax) {
                if (!h.mean[ax] || !(xv[ax] >= 0.f)) {
                  continue;
                }
                h.mean[ax]->Fill(xv[ax], y, MeanN, n);
                h.mean[ax]->Fill(xv[ax], y, MeanSumPt, s.pmwk[ieta][1][1]);
                if (std::isfinite(mpt)) {
                  h.mean[ax]->Fill(xv[ax], y, MeanPt, mpt);
                }
              }
            }
          }
        }
      }
    }
  }
  PROCESS_SWITCH(RadialFlowDecorr, processMCMean, "process MC to calculate mean pt", cfgRunMCMean);

  // ===========================================================================
  // MC: fluctuations (C2, subevent) at three levels
  // ===========================================================================
  void processMCFluc(aod::McCollisions::iterator const&, McRecoCollisions const& recoCollisions,
                     FilteredTCs const& mcTracks, aod::McParticles const& mcParticles, aod::BCs const&)
  {
    const int64_t best = bestRecoCollision(recoCollisions);
    for (const auto& coll : recoCollisions) {
      if (coll.globalIndex() != best) {
        continue;
      }
      updateFlatMaps(coll.bc().runNumber()); // MC: the anchor run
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

      if (TESTBIT(ev.mask, SystBase)) {
        histos.fill(HIST("hVtxZ_after_sel"), vz);
        histos.fill(HIST("hCentrality"), ev.cent[SystBase]);
        histos.fill(HIST("Hist2D_globalTracks_PVTracks"), multPV, nCh);
        histos.fill(HIST("Hist2D_PVTracks_cent"), ev.cent[SystBase], multPV);
      }
      for (int v = 0; v < NSyst; ++v) {
        if (TESTBIT(ev.mask, v) && hists.nchCent[v]) {
          hists.nchCent[v]->Fill(ev.cent[v], nCh);
        }
      }

      for (int v = 0; v < NSyst; ++v) {
        if (TESTBIT(ev.mask, v)) {
          resetSums(v);
        }
      }

      // MC: pair-weighted maps of Base only
      const bool phiOn = TESTBIT(ev.mask, SystBase) && phiNeeded(SystBase, Reco);
      if (phiOn) {
        resetPhiSums(SystBase, NLevels);
      }

      // --- truth sums: independent of the track cuts, copied to every selected variation ---
      PtSums& sumsTru = sums[SystBase][Gen];
      if (!TESTBIT(ev.mask, SystBase)) {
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
        const int iphiTru = phiOn ? phiBin(particle.phi()) : 0;
        for (int ieta = 0; ieta < nEta; ++ieta) {
          if (eta <= etaLw[ieta] || eta > etaUp[ieta]) {
            continue;
          }
          addTrack(sumsTru, ptMask, ieta, pt, 1., csTru, nHarmSums());
          if (phiOn) {
            addPhi(SystBase, Gen, ptMask, ieta, pt, 1., iphiTru);
          }
        }
      }
      for (int v = 1; v < NSyst; ++v) {
        if (TESTBIT(ev.mask, v)) {
          for (int ipt = 0; ipt < ptRange.n; ++ipt) {
            sums[v][Gen][ipt] = sumsTru[ipt];
          }
        }
      }

      // --- reco sums ---
      std::array<float, NSyst> w{};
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
        if (TESTBIT(trackMask, SystBase) && inPt0) {
          histos.fill(HIST("hPt"), pt);
          histos.fill(HIST("hEta"), eta);
          histos.fill(HIST("hPhi"), phi);
        }

        // reco level: every selected track, independent of the corrections
        const auto cs = harmTerms(phi);
        const int iphi = phiOn ? phiBin(phi) : 0;
        for (int ieta = 0; ieta < nEta; ++ieta) {
          if (eta <= etaLw[ieta] || eta > etaUp[ieta]) {
            continue;
          }
          for (int v = 0; v < NSyst; ++v) {
            if (TESTBIT(trackMask, v)) {
              addTrack(sums[v][Reco], ptMask, ieta, pt, 1., cs, v == SystBase ? nHarmSums() : NHarm);
            }
          }
          if (phiOn && TESTBIT(trackMask, SystBase)) {
            addPhi(SystBase, Reco, ptMask, ieta, pt, 1., iphi);
          }
        }

        float eff = 1.f, fake = 0.f, flatWeight = 1.f;
        const uint32_t weightMask = getTrackWeights(trackMask, ev.cent, vz, sign, pt, eta, phi, true, w, eff, fake, flatWeight);
        if (weightMask == 0) {
          continue;
        }
        if (TESTBIT(weightMask, SystBase) && inPt0) {
          fillFlatQA(sign, pt, eta, phi, w[SystBase], (1.f - fake) / eff);
        }

        // reco, efficiency-corrected
        for (int ieta = 0; ieta < nEta; ++ieta) {
          if (eta <= etaLw[ieta] || eta > etaUp[ieta]) {
            continue;
          }
          for (int v = 0; v < NSyst; ++v) {
            if (TESTBIT(weightMask, v)) {
              addTrack(sums[v][RecoEffCorr], ptMask, ieta, pt, w[v], cs, v == SystBase ? nHarmSums() : NHarm);
            }
          }
          if (phiOn && TESTBIT(weightMask, SystBase)) {
            addPhi(SystBase, RecoEffCorr, ptMask, ieta, pt, w[SystBase], iphi);
          }
        }
      }
      flushTrackCounts();

      // --- c2, c3 and subevent correlators of every variation and level ---
      EventObs evObs;
      for (int v = 0; v < NSyst; ++v) {
        if (!TESTBIT(ev.mask, v)) {
          continue;
        }
        // x of every level: the reco N_ch and the reco centrality of the variation (also at generator level)
        // x on each axis; no centrality-axis fill without a valid centrality (not finite or < 0)
        const std::array<float, NXAxes> xv = {nCh, ev.cent[v]};
        for (int l = 0; l < NLevels; ++l) {
          for (int ipt = 0; ipt < ptRange.n; ++ipt) {
            if (!ptRangeOn(ipt)) {
              continue;
            }
            for (int ax = 0; ax < NXAxes; ++ax) {
              const auto& h = hists.fluc[ax][v][l][ipt];
              if (!h.c2Sub2D || !(xv[ax] >= 0.f)) {
                continue; // axis not booked, or no valid centrality
              }
              computeEventObs(sums[v][l][ipt], v, l, nCh, ax, xv[ax], evObs, ipt, (phiOn && v == SystBase) ? &phiSums[SystBase][l][ipt] : nullptr);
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

    if (TESTBIT(ev.mask, SystBase)) {
      histos.fill(HIST("hVtxZ_after_sel"), vz);
      histos.fill(HIST("hCentrality"), ev.cent[SystBase]);
      histos.fill(HIST("Hist2D_globalTracks_PVTracks"), multPV, nCh);
      histos.fill(HIST("Hist2D_PVTracks_cent"), ev.cent[SystBase], multPV);
    }
    for (int v = 0; v < NSyst; ++v) {
      if (TESTBIT(ev.mask, v) && hists.nchCent[v]) {
        hists.nchCent[v]->Fill(ev.cent[v], nCh);
      }
    }

    std::array<float, NSyst> w{};
    for (const auto& track : tracks) {
      const uint32_t trackMask = isTrackSelected(track, ev.mask);
      if (trackMask == 0) {
        continue;
      }
      float pt = track.pt();
      if (pt <= PtMin || pt > PtMax) { // map range
        continue;
      }
      float eta = track.eta(), phi = track.phi();
      float sign = track.sign();
      if (TESTBIT(trackMask, SystBase)) {
        histos.fill(HIST("hPt"), pt);
        histos.fill(HIST("hEta"), eta);
        histos.fill(HIST("hPhi"), phi);
      }

      // efficiency weights only: the flattening map is what this pass measures
      float eff = 1.f, fake = 0.f, flatWeight = 1.f;
      const uint32_t weightMask = getTrackWeights(trackMask, ev.cent, vz, sign, pt, eta, phi, false, w, eff, fake, flatWeight);
      for (int v = 0; v < NSyst; ++v) {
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
  void processDataMean(AodCollisionsSel::iterator const& coll, aod::BCs const&, AodTracksSel const& tracks)
  {
    updateFlatMaps(coll.bc().runNumber());
    const int nGlobal = countGlobalTracks(tracks);
    const auto ev = isEventSelected(coll, tracks, nGlobal, maskAll);
    if (ev.mask == 0) {
      return;
    }
    const float nCh = nGlobal;
    const float multPV = coll.multNTracksPV();
    const float vz = coll.posZ();

    if (TESTBIT(ev.mask, SystBase)) {
      histos.fill(HIST("hVtxZ_after_sel"), vz);
      histos.fill(HIST("hCentrality"), ev.cent[SystBase]);
      histos.fill(HIST("Hist2D_globalTracks_PVTracks"), multPV, nCh);
      histos.fill(HIST("Hist2D_PVTracks_cent"), ev.cent[SystBase], multPV);
    }
    for (int v = 0; v < NSyst; ++v) {
      if (TESTBIT(ev.mask, v) && hists.nchCent[v]) {
        hists.nchCent[v]->Fill(ev.cent[v], nCh);
      }
    }

    for (int v = 0; v < NSyst; ++v) {
      if (TESTBIT(ev.mask, v)) {
        resetSums(v);
      }
    }
    std::array<float, NSyst> w{};
    for (const auto& track : tracks) {
      const uint32_t trackMask = isTrackSelected(track, ev.mask);
      if (trackMask == 0) {
        continue;
      }
      float p = track.p();
      float pt = track.pt();
      if (p < FloatEpsilon) {
        continue;
      }
      const uint32_t ptMask = ptRangeMask(pt);
      if (ptMask == 0) {
        continue;
      }
      const bool inPt0 = TESTBIT(ptMask, 0); // QA of range 0 only
      float eta = track.eta(), phi = track.phi();
      float sign = track.sign();
      if (TESTBIT(trackMask, SystBase) && inPt0) {
        histos.fill(HIST("hPt"), pt);
        histos.fill(HIST("hEta"), eta);
        histos.fill(HIST("hPhi"), phi);
      }

      float eff = 1.f, fake = 0.f, flatWeight = 1.f;
      const uint32_t weightMask = getTrackWeights(trackMask, ev.cent, vz, sign, pt, eta, phi, true, w, eff, fake, flatWeight);
      if (weightMask == 0) {
        continue;
      }
      if (TESTBIT(weightMask, SystBase) && inPt0) {
        histos.fill(HIST("Prof_Weights_pt_eta_type"), pt, eta, 0, eff);
        histos.fill(HIST("Prof_Weights_pt_eta_type"), pt, eta, 1, fake);
        histos.fill(HIST("Prof_Weights_pt_eta_type"), pt, eta, 2, flatWeight);
        fillFlatQA(sign, pt, eta, phi, w[SystBase], (1.f - fake) / eff);
      }

      const auto cs = harmTerms(phi);
      for (int ieta = 0; ieta < nEta; ++ieta) {
        if (eta <= etaLw[ieta] || eta > etaUp[ieta]) {
          continue;
        }
        for (int v = 0; v < NSyst; ++v) {
          if (TESTBIT(weightMask, v)) {
            addTrack(sums[v][0], ptMask, ieta, pt, w[v], cs);
          }
        }
      }
    }
    flushTrackCounts();

    // --- <[pT]> and <N> per eta bin ---
    for (int v = 0; v < NSyst; ++v) {
      if (!TESTBIT(ev.mask, v)) {
        continue;
      }
      const auto& h = hists.mean[v][0];
      // x on each axis; no centrality-axis fill without a valid centrality (not finite or < 0)
      const std::array<float, NXAxes> xv = {nCh, ev.cent[v]};
      for (int ipt = 0; ipt < ptRange.n; ++ipt) {
        const auto& s = sums[v][0][ipt];
        for (int ieta = 0; ieta < nEta; ++ieta) {
          const int y = etaIdx(ipt, ieta);
          const double n = s.wk[ieta][1];
          fillQMean(h.qMean, s, ieta, y, nCh);
          const double mpt = n > FloatEpsilon ? s.pmwk[ieta][1][1] / n : std::numeric_limits<double>::quiet_NaN();
          for (int ax = 0; ax < NXAxes; ++ax) {
            if (!h.mean[ax] || !(xv[ax] >= 0.f)) {
              continue;
            }
            h.mean[ax]->Fill(xv[ax], y, MeanN, n);
            h.mean[ax]->Fill(xv[ax], y, MeanSumPt, s.pmwk[ieta][1][1]);
            if (std::isfinite(mpt)) {
              h.mean[ax]->Fill(xv[ax], y, MeanPt, mpt);
            }
          }
        }
      }
    }
  }
  PROCESS_SWITCH(RadialFlowDecorr, processDataMean, "process data to calculate mean pT", cfgRunDataMean);

  // ===========================================================================
  // DATA: fluctuations (C2, subevent) + Poisson bootstrap for Base
  // ===========================================================================
  void processDataFluc(AodCollisionsSel::iterator const& coll, aod::BCs const&, AodTracksSel const& tracks)
  {
    updateFlatMaps(coll.bc().runNumber());
    const int nGlobal = countGlobalTracks(tracks);
    const auto ev = isEventSelected(coll, tracks, nGlobal, maskAll);
    if (ev.mask == 0) {
      return;
    }
    const float nCh = nGlobal;
    const float multPV = coll.multNTracksPV();
    const float vz = coll.posZ();

    if (TESTBIT(ev.mask, SystBase)) {
      histos.fill(HIST("hVtxZ_after_sel"), vz);
      histos.fill(HIST("hCentrality"), ev.cent[SystBase]);
      histos.fill(HIST("Hist2D_globalTracks_PVTracks"), multPV, nCh);
      histos.fill(HIST("Hist2D_PVTracks_cent"), ev.cent[SystBase], multPV);
    }
    for (int v = 0; v < NSyst; ++v) {
      if (TESTBIT(ev.mask, v) && hists.nchCent[v]) {
        hists.nchCent[v]->Fill(ev.cent[v], nCh);
      }
    }

    for (int v = 0; v < NSyst; ++v) {
      if (TESTBIT(ev.mask, v)) {
        resetSums(v);
      }
    }
    // azimuthal-bin sums of Base and of the variations with pair-weighted maps
    std::array<bool, NSyst> phiOn{};
    bool anyPhi = false;
    for (int v = 0; v < NSyst; ++v) {
      phiOn[v] = TESTBIT(ev.mask, v) && phiNeeded(v, 0);
      if (phiOn[v]) {
        resetPhiSums(v, 1);
        anyPhi = true;
      }
    }
    std::array<float, NSyst> w{};
    for (const auto& track : tracks) {
      const uint32_t trackMask = isTrackSelected(track, ev.mask);
      if (trackMask == 0) {
        continue;
      }
      float p = track.p();
      float pt = track.pt();
      if (p < FloatEpsilon) {
        continue;
      }
      const uint32_t ptMask = ptRangeMask(pt);
      if (ptMask == 0) {
        continue;
      }
      const bool inPt0 = TESTBIT(ptMask, 0); // QA of range 0 only
      float eta = track.eta(), phi = track.phi();
      float sign = track.sign();
      if (TESTBIT(trackMask, SystBase) && inPt0) {
        histos.fill(HIST("hPt"), pt);
        histos.fill(HIST("hEta"), eta);
        histos.fill(HIST("hPhi"), phi);
      }

      float eff = 1.f, fake = 0.f, flatWeight = 1.f;
      const uint32_t weightMask = getTrackWeights(trackMask, ev.cent, vz, sign, pt, eta, phi, true, w, eff, fake, flatWeight);
      if (weightMask == 0) {
        continue;
      }
      if (TESTBIT(weightMask, SystBase) && inPt0) {
        fillFlatQA(sign, pt, eta, phi, w[SystBase], (1.f - fake) / eff);
      }

      const auto cs = harmTerms(phi);
      const int iphi = anyPhi ? phiBin(phi) : 0;
      for (int ieta = 0; ieta < nEta; ++ieta) {
        if (eta <= etaLw[ieta] || eta > etaUp[ieta]) {
          continue;
        }
        for (int v = 0; v < NSyst; ++v) {
          if (TESTBIT(weightMask, v)) {
            addTrack(sums[v][0], ptMask, ieta, pt, w[v], cs, v == SystBase ? nHarmSums() : NHarm);
            if (phiOn[v]) {
              addPhi(v, 0, ptMask, ieta, pt, w[v], iphi);
            }
          }
        }
      }
    }
    flushTrackCounts();

    // --- Poisson bootstrap: one weight per sample per event ---
    std::array<double, MaxBoot> poisW{};
    if (bootstrap.on) {
      for (int s = 0; s < bootstrap.n; ++s) {
        poisW[s] = rng.Poisson(1.0);
      }
    }

    // --- c2, c3 and subevent correlators of every variation ---
    EventObs evObs;
    for (int v = 0; v < NSyst; ++v) {
      if (!TESTBIT(ev.mask, v)) {
        continue;
      }
      // x on each axis; no centrality-axis fill without a valid centrality (not finite or < 0)
      const std::array<float, NXAxes> xv = {nCh, ev.cent[v]};
      for (int ipt = 0; ipt < ptRange.n; ++ipt) {
        if (!ptRangeOn(ipt)) {
          continue;
        }
        for (int ax = 0; ax < NXAxes; ++ax) {
          const auto& h = hists.fluc[ax][v][0][ipt];
          const bool fillMain = h.c2Sub2D != nullptr;                                  // axis booked (not with cfgReplicasOnly)
          const bool fillBoot = v == SystBase && bootstrap.on && ax == bootstrap.axis; // bootstrap replicas of Base
          if ((!fillMain && !fillBoot) || !(xv[ax] >= 0.f)) {
            continue;
          }
          computeEventObs(sums[v][0][ipt], v, 0, nCh, ax, xv[ax], evObs, ipt, phiOn[v] ? &phiSums[v][0][ipt] : nullptr);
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
      if (trk.isGlobalTrack() && trk.pt() > PtMin && trk.pt() < PtMax) {
        ++nCh;
      }
    }
    const float cent = getCentrality(col, cfgEvSel.cfgCentralityChoice);
    fillCutQAEvent(QABefore, col, nCh, cent);
    const auto ev = isEventSelected(col, tracks, nCh, 1u << static_cast<uint32_t>(SystBase), false);
    if (!TESTBIT(ev.mask, SystBase)) {
      return;
    }
    fillCutQAEvent(QAAfter, col, nCh, cent);
    for (const auto& trk : tracks) {
      fillCutQATrack(QABefore, trk);
      if (TESTBIT(isTrackSelected(trk, 1u << static_cast<uint32_t>(SystBase), false), SystBase)) {
        fillCutQATrack(QAAfter, trk);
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
