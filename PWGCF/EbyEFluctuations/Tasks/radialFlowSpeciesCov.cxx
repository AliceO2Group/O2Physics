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

/// \file radialFlowSpeciesCov.cxx
/// \brief Analysis task for radial-flow fluctuations between species of identified hadrons: v0(pT) and factorization breaking of pions, kaons and protons.
/// \author Somadutta Bhatta, Anne Dijkstra

// How the analysis runs
// ---------------------
// Each event is split into two subevents, A (eta < -gap/2) and B (eta > gap/2), within |eta| < 0.8, for the gaps
// 0 and 0.4. In each subevent we count the particles of every species in pT bins, n(pT) = N(pT) / N (the spectrum
// normalised to one), and the mean transverse momentum [pT] of the charged particles with 0.2 < pT < 3 GeV/c.
// A species takes part in an event only if it has at least two particles in the subevent.
//
//  1. processDataMean / processMcMean: event averages in 1% centrality bins, <[pT]_A>, <[pT]_B> and <n(pT)> of every
//     species, plus the response of n(pT) to a common rescaling and to a boost of all momenta (used offline).
//     Every mean is taken over the events that enter the corresponding fluctuation: <n(pT)> and the [pT] of the
//     other subevent over the events with the species present, the <n(pT)> of a pair over the events with both.
//     The output is stored as the calibration of the fluctuation pass.
//  2. processDataFluc / processMcFluc: per event, deviations from these 1% means, d[pT] = [pT] - <[pT]> and
//     dn(pT) = n(pT) - <n(pT)>, and their products, averaged in 10% centrality classes:
//        Fluc/<level>/gap<g>/ptAptB                       <d[pT]_A d[pT]_B>                   (variance of [pT])
//        Fluc/<level>/gap<g>/<species>/nA, nB             <n(pT)> in A, in B
//        Fluc/<level>/gap<g>/<species>/covNAPtB, covNBPtA <dn_A(pT) d[pT]_B>, <dn_B(pT) d[pT]_A>   (v0(pT))
//        Fluc/<level>/gap<g>/<a>_<c>/covAB, covBA         <dn^a_A(pT_1) dn^c_B(pT_2)>, <dn^a_B(pT_1) dn^c_A(pT_2)>
//     for the pairs of h+-, pi, K and p (10 pairs, the same-species ones included). v0(pT) = cov / (<n> sigma).
//     The bootstrap replicas (Poisson weights, seeded per event) are in Bootstrap/... with the same names and
//     one more leading axis, the replica number.
//  3. processMcEff: efficiency and purity maps of the selected hadrons (weights (1 - fake) / efficiency).
//  4. processCutQA, processBeforeSelection: event, track and PID QA, the PID scheme study and PID calibration samples.
// <level> is "reco" (data, or reconstructed MC) or "gen" (MC generator level, true species).

#include "PWGLF/DataModel/LFStrangenessTables.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/PIDResponseITS.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/PhysicsConstants.h>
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
#include <ReconstructionDataFormats/PID.h>

#include <TFile.h>
#include <TH1.h>
#include <TH3.h>
#include <THn.h>
#include <TList.h>
#include <TObject.h>
#include <TPDGCode.h>
#include <TParticlePDG.h>
#include <TProfile.h>
#include <TProfile2D.h>
#include <TProfile3D.h>
#include <TRandom3.h>
#include <TString.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;

namespace
{
// ===========================================================================
// Species, pT bins, subevents, centrality
// ===========================================================================
// The first four species enter the species-pair covariance; the last three are cross-checks of the protons.
enum Species : int {
  Bulk = 0, // all charged hadrons (h+-)
  Pion,
  Kaon,
  Proton,
  AntiProton,    // the antiprotons alone
  ProtonDcaCore, // protons with pT < cfgDcaSpPtMax inside the nominal DCAxy cut
  ProtonDcaTail, // protons with pT < cfgDcaSpPtMax in the DCAxy tail (secondaries)
  NSpecies
};
constexpr std::array<const char*, NSpecies> SpName = {"bulk", "pion", "kaon", "proton", "antiproton", "protonDcaCore", "protonDcaTail"};

// pairs of the covariance maps <dn^a dn^c>: every pair of h+-, pi, K, p, the same-species ones included
constexpr int NPairs = 10;
constexpr std::array<std::array<int, 2>, NPairs> Pairs = {{{Bulk, Bulk}, {Bulk, Pion}, {Bulk, Kaon}, {Bulk, Proton}, {Pion, Pion}, {Pion, Kaon}, {Pion, Proton}, {Kaon, Kaon}, {Kaon, Proton}, {Proton, Proton}}};
// subevent order of a pair (a, c): AB = a in A and c in B, BA = a in B and c in A (only for a != c)
constexpr int NOrders = 2;
constexpr int OrderAB = 0;
constexpr int OrderBA = 1;
constexpr std::array<const char*, NOrders> OrderName = {"AB", "BA"};

constexpr int NPt = 8;
constexpr std::array<double, NPt + 1> PtEdges = {0.2, 0.4, 0.8, 1.2, 1.8, 2.4, 3.0, 5.0, 10.0};
int ptBin(double pt)
{
  if (pt < PtEdges[0] || pt >= PtEdges[NPt]) {
    return -1;
  }
  for (int i = 0; i < NPt; ++i) {
    if (pt < PtEdges[i + 1]) {
      return i;
    }
  }
  return -1;
}

constexpr int NSides = 2; // subevents A (eta < 0) and B (eta > 0)
constexpr int SideA = 0;
constexpr int SideB = 1;
/// species of pair p in subevents A and B for the order (OrderAB, OrderBA)
std::array<int, NSides> pairSpecies(int p, int order)
{
  return order == OrderAB ? std::array<int, NSides>{Pairs[p][0], Pairs[p][1]} : std::array<int, NSides>{Pairs[p][1], Pairs[p][0]};
}
constexpr int NGap = 2;
constexpr std::array<double, NGap> EtaGap = {0.0, 0.4}; // A = [-0.8, -gap/2], B = [gap/2, 0.8]
constexpr double PoiEtaMax = 0.8;
constexpr double RefPtLo = 0.2; // [pT] of the charged particles with RefPtLo <= pT < RefPtHi
constexpr double RefPtHi = 3.0;
constexpr int MinNspec = 2; // a species (or the [pT] of a subevent) needs at least two particles

constexpr int NBin1 = 80;    // 1% centrality bins of the mean pass, 0-80%
constexpr int NCls = 8;      // 10% centrality classes of the fluctuation pass, 0-80%
constexpr int ClsWidth = 10; // width of a class in %
constexpr int NRep = 30;     // bootstrap replicas
constexpr int NLevels = 2;   // reco (data or reconstructed MC), gen (MC generator level)
constexpr int LevelReco = 0;
constexpr int LevelGen = 1;
constexpr std::array<const char*, NLevels> LevelName = {"reco", "gen"};

// rescaling and boost of all momenta for the response of n(pT) in the mean pass
constexpr int NKinShift = 5; // spectrum, rescaled up / down, boosted up / down
constexpr double KinEps = 0.03;
constexpr double BstEps = 0.02;

// ===========================================================================
// PID
// ===========================================================================
enum PidHyp : int { HypPi = 0,
                    HypKa,
                    HypPr,
                    NHyp };
constexpr std::array<int, NHyp> HypSpecies = {Pion, Kaon, Proton};
constexpr float ItsNSig = 3.0f; // ITS cluster-size veto of the protons (netprotcumulants.cxx)

// PID scheme study (histograms pid/*): the nominal identification and alternatives used in other O2Physics tasks
enum PidScheme : int {
  SchNom = 0,  // identifyHadron, cfgNSig, no ITS veto
  SchTpcTof3,  // TPC |n sigma| < 3, TPC+TOF |n sigma| < 3 above 0.3 GeV/c, ambiguous rejected
  SchComb,     // v0ptHadPiKaProt.cxx: TPC (and TOF if matched) |n sigma| < 2 below 0.6 GeV/c, above TOF required,
               // combined n sigma < 2, smallest combined n sigma, at most one hypothesis below 3
  SchNomIts,   // SchNom and the ITS veto for all hypotheses
  SchCombIts,  // SchComb and the ITS veto
  SchNom2Its,  // identifyHadron with |n sigma| < 2 and the ITS veto
  SchNom3,     // identifyHadron with |n sigma| < 3
  SchNom3Its,  // SchNom3 and the ITS veto
  SchNomItsPr, // the nominal identification of the analysis: SchNom and the ITS veto for protons only
  NSch
};
constexpr float SchNSigTight = 2.0f;
constexpr float SchNSig3 = 3.0f;
constexpr float TpcTof3PtMin = 0.3f;  // SchTpcTof3: pT above which TOF is required
constexpr float CombNSig = 2.0f;      // v0ptHadPiKaProt.cxx cfgnSigmaCutTPC, cfgnSigmaCutTOF, cfgnSigmaCutCombTPCTOF
constexpr float CombNSigOther = 3.0f; // v0ptHadPiKaProt.cxx cfgnSigmaOtherParticles
constexpr float CombTpcPtMax = 0.6f;  // v0ptHadPiKaProt.cxx cfgCutPtUpperTPC

// PID calibration samples (pidCal/nSig): clean pions and protons from V0 decays, kaons tagged by one detector
enum CalSample : int { CalPiK0s = 0,
                       CalPrLam,
                       CalKaTofTag, // kaons tagged by TOF: TPC n sigma measured
                       CalKaTpcTag, // kaons tagged by TPC: TOF n sigma measured
                       NCalSample };
constexpr float CalTagNSig = 2.0f;
constexpr float CalTagNSigOther = 3.0f;
constexpr float LamCleanMin = 1.111f; // clean Lambda protons: mass window
constexpr float LamCleanMax = 1.121f;
enum CandQa : int { CandK0sClean = 0,
                    CandLamClean,
                    NCandQa };

constexpr float ItsOnlyRecoPtMin = 0.1f; // ITS-only tracks: minimum reco pT before the proton pT correction (GeV/c)

// ===========================================================================
// Event cut flow, MC truth categories
// ===========================================================================
enum EvCut : int { EvAll = 0,
                   EvSel8,
                   EvVtxZ,
                   EvGoodZvtx,
                   EvSameBunch,
                   EvTimeRange,
                   EvItsLayers,
                   EvCent,
                   EvNoCalib,
                   EvRefOK,
                   NEvCut };

constexpr int ProcDecay = 4; // MC process code of a decay (TMCProcess kPDecay)

// origin of a reco track with respect to the MC collision of its reco collision
enum TrackOrigin : int { OriginPrimary = 0,
                         OriginSecondary,
                         OriginOtherColl,
                         OriginNoLabel,
                         NOrigin };
// split vertices: one MC collision with several reco collisions
enum VtxQa : int { VtxSingle = 0, // the only reco collision of the MC collision
                   VtxSplitBest,  // the one used among several
                   VtxSplitOther, // the others (skipped)
                   NVtxQa };
// reco categories of the efficiency and purity maps (eff/<category>_<species>); the generator level is
// eff/gen_<species>. Efficiency = reco / gen, purity = reco / recoAll, fake = 1 - purity.
enum EffCat : int { CatRecoAll = 0,   // all selected tracks identified as the species
                    CatRecoPrim,      // true species, physical primary of the same MC collision (MC kinematics)
                    CatRecoMisId,     // physical primary of the same MC collision, other species
                    CatRecoSec,       // secondary of the same MC collision
                    CatRecoOtherColl, // particle of another MC collision
                    CatRecoNoLabel,   // no MC label
                    NCat };
constexpr std::array<const char*, NCat> CatName = {"recoAll", "reco", "recoMisId", "recoSec", "recoOtherColl", "recoNoLabel"};
// truth of an identified track in the PID scheme study (pid/mc, pid/itsNSig)
enum PidTruth : int { TruthPrim = 0,
                      TruthWeakDecay,
                      TruthMaterial,
                      TruthWrong,
                      NPidTruth };

constexpr double MassPi = o2::constants::physics::MassPiPlus;
constexpr double MassKa = o2::constants::physics::MassKPlus;
constexpr double MassPr = o2::constants::physics::MassProton;
constexpr double MassLam = o2::constants::physics::MassLambda0;
constexpr double MassK0s = o2::constants::physics::MassK0Short;
constexpr std::array<double, NHyp> HypMass = {MassPi, MassKa, MassPr};

// ===========================================================================
// One event: the normalised spectra and [pT] of the two subevents, for both gaps
// ===========================================================================
using Spectrum = std::array<double, NPt>;              // one species, pT bins
using SpeciesSpectra = std::array<Spectrum, NSpecies>; // all species
template <typename T>
using PerGapSide = std::array<std::array<T, NSides>, NGap>; // [gap][subevent]

struct EventSpectra {
  PerGapSide<SpeciesSpectra> n{};                                // weighted counts, then normalised to one (n(pT) = N(pT) / N)
  PerGapSide<std::array<double, NSpecies>> count{};              // particles (unweighted), for the presence condition
  PerGapSide<std::array<bool, NSpecies>> present{};              // count >= MinNspec
  PerGapSide<double> sumPt{};                                    // sum of w pT of the [pT] particles
  PerGapSide<double> sumW{};                                     // sum of w
  PerGapSide<double> nRef{};                                     // number of [pT] particles
  std::array<bool, NGap> refOK{};                                // both subevents have at least MinNspec [pT] particles
  std::array<std::array<SpeciesSpectra, NKinShift>, NGap> kin{}; // A+B counts with all momenta rescaled or boosted (mean pass)
};

/// adds one particle of species sp to the subevents of every gap it belongs to
void addParticle(EventSpectra& ev, int sp, float pt, float eta, float w, double mass)
{
  if (std::abs(eta) >= PoiEtaMax) {
    return;
  }
  const int side = eta < 0.f ? SideA : SideB;
  const int ib = ptBin(pt);
  const double mT = std::sqrt(static_cast<double>(pt) * pt + mass * mass);
  const std::array<int, NKinShift> kinBin = {ib, ptBin(pt * (1. + KinEps)), ptBin(pt * (1. - KinEps)), ptBin(pt + mT * BstEps), ptBin(pt - mT * BstEps)};
  for (int g = 0; g < NGap; ++g) {
    if (std::abs(eta) < EtaGap[g] / 2.) {
      continue;
    }
    for (int k = 0; k < NKinShift; ++k) {
      if (kinBin[k] >= 0) {
        ev.kin[g][k][sp][kinBin[k]] += w;
      }
    }
    if (ib < 0) {
      continue;
    }
    ev.n[g][side][sp][ib] += w;
    ev.count[g][side][sp] += 1.;
    if (sp == Bulk && pt >= RefPtLo && pt < RefPtHi) {
      ev.sumPt[g][side] += w * pt;
      ev.sumW[g][side] += w;
      ev.nRef[g][side] += 1.;
    }
  }
}

/// presence of every species, normalisation of the spectra to one, presence of the [pT] of both subevents
void finishSpectra(EventSpectra& ev)
{
  for (int g = 0; g < NGap; ++g) {
    for (int side = 0; side < NSides; ++side) {
      for (int sp = 0; sp < NSpecies; ++sp) {
        double sum = 0.;
        for (int i = 0; i < NPt; ++i) {
          sum += ev.n[g][side][sp][i];
        }
        ev.present[g][side][sp] = ev.count[g][side][sp] >= MinNspec;
        for (int i = 0; i < NPt; ++i) {
          ev.n[g][side][sp][i] = ev.present[g][side][sp] ? ev.n[g][side][sp][i] / sum : 0.;
        }
      }
    }
    ev.refOK[g] = ev.nRef[g][SideA] >= MinNspec && ev.nRef[g][SideB] >= MinNspec;
  }
}
} // namespace

struct RadialFlowSpeciesCov {
  enum ECentralityEstimator {
    CentFT0C = 1,
    CentFT0M = 2
  };
  enum NoCollMode : int { NoCollOff = 0,
                          NoCollNarrow,
                          NoCollStandard };
  enum PidRecMode : int { PidRecOff = 0,
                          PidRecFactorised,
                          PidRecMultiDim };
  // efficiency maps (cent, pT, eta) of the bulk and of the identified hadrons
  enum EffSp : int { EffBulk = 0,
                     EffPi,
                     EffKa,
                     EffPr,
                     NEff };
  static constexpr std::array<const char*, NEff> EffName = {"bulk", "pion", "kaon", "proton"};
  static constexpr std::array<int, NHyp> HypEff = {EffPi, EffKa, EffPr};
  // stages of the ITS-only true-proton QA (eff/itsOnlyTrueProton)
  enum ItsOnlyStage : int { ItsStageAll = 0,
                            ItsStageQuality,
                            ItsStageNCls,
                            ItsStageDca };
  static constexpr float DcaTemplPtMax = 1.5f; // upper pT of the proton DCAxy templates
  // PID recentring (cfgPidRec): mu and sigma of the n sigma of the true species, [detector TPC, TOF][hypothesis],
  // in the event variables (centrality, z_vtx, multNTracksPV, occupancy) and x = |eta| (TPC) or p (TOF)
  static constexpr int NDet = 2;
  enum PidRecVar { RecCent = 0,
                   RecZ,
                   RecNPv,
                   RecOcc,
                   RecX,
                   NRecVar };
  static constexpr std::array<const char*, NRecVar> RecVarName = {"cent", "z", "npv", "occ", "x"};
  static constexpr std::array<const char*, NDet> RecDetName = {"tpc", "tof"};
  static constexpr std::array<const char*, NHyp> RecHypName = {"pi", "ka", "pr"};

  // ===========================================================================
  // Configurables
  // ===========================================================================
  struct : ConfigurableGroup {
    Configurable<float> cfgVtxZCut{"cfgVtxZCut", 10.f, "|z_{vtx}| acceptance (cm)"};
    Configurable<bool> cfgIsGoodZvtxFT0VsPV{"cfgIsGoodZvtxFT0VsPV", true, "kIsGoodZvtxFT0vsPV"};
    Configurable<bool> cfgNoSameBunchPileup{"cfgNoSameBunchPileup", true, "kNoSameBunchPileup"};
    Configurable<int> cfgNoCollInTimeRange{"cfgNoCollInTimeRange", 2, "0 none, 1 kNoCollInTimeRangeNarrow, 2 kNoCollInTimeRangeStandard"};
    Configurable<bool> cfgIsGoodITSLayersAll{"cfgIsGoodITSLayersAll", true, "kIsGoodITSLayersAll"};
    Configurable<int> cfgOccupancyMax{"cfgOccupancyMax", -1, "Maximum trackOccupancyInTimeRange (-1: no cut)"};
    Configurable<int> cfgCentralityChoice{"cfgCentralityChoice", 1, "Centrality estimator: 1=FT0C, 2=FT0M"};
  } cfgEvSel;

  struct : ConfigurableGroup {
    Configurable<float> cfgCutEta{"cfgCutEta", 0.8f, "|eta| of the tracks"};
    Configurable<float> cfgPtMin{"cfgPtMin", 0.2f, "Minimum pT of tracks (spectra and reference)"};
    Configurable<float> cfgPtMax{"cfgPtMax", 10.f, "Maximum pT of tracks"};
    Configurable<float> cfgEffPtMin{"cfgEffPtMin", 0.15f, "MC efficiency / purity maps: minimum pT"};
    Configurable<float> cfgEffPtMax{"cfgEffPtMax", 15.f, "MC efficiency / purity maps: maximum pT (beyond the analysis range)"};
    Configurable<float> cfgDcaZMax{"cfgDcaZMax", 2.f, "Maximum |DCAz| (cm)"};
    Configurable<float> cfgDcaXyP0{"cfgDcaXyP0", 0.0105f, "DCAxy cut p0 + p1 / pT^p2"};
    Configurable<float> cfgDcaXyP1{"cfgDcaXyP1", 0.035f, "DCAxy cut p1"};
    Configurable<float> cfgDcaXyP2{"cfgDcaXyP2", 1.1f, "DCAxy cut p2"};
    Configurable<float> cfgTpcChi2NCl{"cfgTpcChi2NCl", 2.5f, "tpcChi2NCl < value"};
    Configurable<int> cfgItsNCls{"cfgItsNCls", 5, "itsNCls >= value"};
    Configurable<int> cfgTpcNCls{"cfgTpcNCls", 70, "tpcNClsFound >= value"};
    Configurable<int> cfgTpcCrossedRows{"cfgTpcCrossedRows", 70, "tpcNClsCrossedRows >= value"};
  } cfgTrk;

  struct : ConfigurableGroup {
    Configurable<float> cfgNSig{"cfgNSig", 3.0f, "|n sigma| box (TPC, and TOF above the thresholds), with exclusion"};
    Configurable<bool> cfgItsVetoPr{"cfgItsVetoPr", true, "Protons: reject |n sigma_ITS(p)| >= 3 (netprotcumulants.cxx)"};
    Configurable<float> cfgTofPtPi{"cfgTofPtPi", 0.6f, "pions: TPC only below, TPC+TOF above (GeV/c)"};
    Configurable<float> cfgTofPtKa{"cfgTofPtKa", 0.5f, "kaons: TPC only below, TPC+TOF above (GeV/c)"};
    Configurable<float> cfgTofPtPr{"cfgTofPtPr", 0.8f, "protons: TPC only below, TPC+TOF above (GeV/c)"};
    Configurable<float> cfgDcaSpPtMax{"cfgDcaSpPtMax", 1.0f, "protons below this pT also enter the DCA core / tail species"};
    Configurable<float> cfgDcaTailMin{"cfgDcaTailMin", 0.1f, "proton DCA-tail species: minimum |DCAxy| (cm)"};
    Configurable<float> cfgDcaTailMax{"cfgDcaTailMax", 1.0f, "proton DCA-tail species: maximum |DCAxy| (cm)"};
    Configurable<std::vector<float>> cfgItsOnlyPtMax{"cfgItsOnlyPtMax", {0.f, 0.f, 0.f}, "ITS-only tracks identified by ITS cluster size below this (corrected) pT, per hypothesis {pi, K, p} (GeV/c); 0: none. Protons need the pT-shift map of the calibration list"};
    Configurable<int> cfgItsOnlyNCls{"cfgItsOnlyNCls", 4, "ITS-only tracks: itsNCls >= value"};
    Configurable<int> cfgPidRec{"cfgPidRec", 0, "TPC and TOF n sigma recentring (n sigma - mu)/sigma: 0 off, 1 factorised 1D maps, 2 multi-dimensional maps"};
    Configurable<std::string> cfgPidRecFile{"cfgPidRecFile", "", "Recentring maps: local ROOT file (*.root, TList 'pidRec') or CCDB path"};
    Configurable<bool> cfgPidStudy{"cfgPidStudy", true, "Fill the PID scheme study pid/* (data: CutQA pass; MC: McEff pass)"};
  } cfgPid;

  // clean V0 daughters of the PID calibration samples (K0S pions, Lambda protons; QA pass only)
  struct : ConfigurableGroup {
    Configurable<int> cfgV0Type{"cfgV0Type", 1, "v0Type (1: standard)"};
    Configurable<float> cfgV0CosPA{"cfgV0CosPA", 0.995f, "Lambda: minimum v0cosPA"};
    Configurable<float> cfgV0RadiusMin{"cfgV0RadiusMin", 0.5f, "Lambda: minimum decay radius (cm)"};
    Configurable<float> cfgV0RadiusMax{"cfgV0RadiusMax", 100.f, "Lambda: maximum decay radius (cm)"};
    Configurable<float> cfgV0DcaDau{"cfgV0DcaDau", 1.0f, "Lambda: maximum DCA between daughters"};
    Configurable<float> cfgV0DcaDauToPV{"cfgV0DcaDauToPV", 0.05f, "Lambda: minimum |DCA| of each daughter to the PV (cm)"};
    Configurable<float> cfgV0CTauMax{"cfgV0CTauMax", 30.f, "Lambda: maximum proper decay length (cm)"};
    Configurable<float> cfgV0K0sRej{"cfgV0K0sRej", 0.01f, "Lambda: K0S competing-mass rejection (GeV/c^2)"};
    Configurable<float> cfgV0DauNSig{"cfgV0DauNSig", 4.f, "Lambda daughters: |TPC n sigma|"};
    Configurable<float> cfgDauPtMin{"cfgDauPtMin", 0.1f, "V0 daughters: minimum pT"};
    Configurable<int> cfgDauTpcCrossedRows{"cfgDauTpcCrossedRows", 70, "V0 daughters: tpcNClsCrossedRows >= value"};
    Configurable<float> cfgK0sWindow{"cfgK0sWindow", 0.01f, "clean pions: |m - m_K0S| window of the K0S"};
  } cfgV0;

  Configurable<bool> cfgEff{"cfgEff", false, "Weight tracks by (1 - fake)/efficiency (maps from the calibration list)"};
  Configurable<std::string> cfgCCDBurl{"cfgCCDBurl", "https://alice-ccdb.cern.ch", "CCDB url"};
  Configurable<std::string> cfgCalibPath{"cfgCalibPath", "Users/s/somadutt/RadialFlowSpeciesCov/Calib", "CCDB path of the calibration TList (mean pass, efficiency maps)"};
  Configurable<std::string> cfgCalibPathMc{"cfgCalibPathMc", "Users/s/somadutt/RadialFlowSpeciesCov/CalibMC", "CCDB path of the MC calibration TList (mean pass of reco and generator level)"};
  Configurable<std::string> cfgLocalCalibFile{"cfgLocalCalibFile", "", "Local ROOT file with the calibration TList 'calib' / 'calibMC' (overrides CCDB)"};

  Configurable<bool> cfgRunBeforeSelection{"cfgRunBeforeSelection", false, "QA before and after the event and track selections (needs the TOF beta table)"};
  Configurable<bool> cfgRunMcEff{"cfgRunMcEff", false, "MC: efficiency and purity maps, DCA and PID templates"};
  Configurable<bool> cfgRunDataMean{"cfgRunDataMean", false, "DATA: mean pass"};
  Configurable<bool> cfgRunMcMean{"cfgRunMcMean", false, "MC: mean pass (reco and generator level)"};
  Configurable<bool> cfgRunDataFluc{"cfgRunDataFluc", false, "DATA: fluctuation pass"};
  Configurable<bool> cfgRunMcFluc{"cfgRunMcFluc", false, "MC: fluctuation pass (reco and generator level)"};

  Service<ccdb::BasicCCDBManager> ccdb{};
  Service<o2::framework::O2DatabasePDG> pdg{};

  // ===========================================================================
  // Histograms
  // ===========================================================================
  HistogramRegistry qa{"qa", {}, OutputObjHandlingPolicy::AnalysisObject};         // QA, MC efficiency, PID study
  HistogramRegistry histos{"histos", {}, OutputObjHandlingPolicy::AnalysisObject}; // processBeforeSelection
  HistogramRegistry means{"means", {}, OutputObjHandlingPolicy::AnalysisObject};   // Mean/...
  HistogramRegistry fluc{"fluc", {}, OutputObjHandlingPolicy::AnalysisObject};     // Fluc/...
  HistogramRegistry boot{"boot", {}, OutputObjHandlingPolicy::AnalysisObject};     // Bootstrap/...

  // mean pass, in 1% centrality bins: [level][gap]...
  template <typename T>
  using PerSideSpecies = std::array<std::array<T, NSpecies>, NSides>; // [subevent][species]
  struct MeanHists {
    std::array<std::shared_ptr<TProfile>, NSides> pt{};             // <[pT]_A>, <[pT]_B>
    PerSideSpecies<std::shared_ptr<TProfile2D>> n{};                // <n(pT)> in A, B (events with the species present)
    PerSideSpecies<std::shared_ptr<TProfile>> ptOther{};            // <[pT]_B> in events with the species present in A, and A <-> B
    std::array<std::shared_ptr<TProfile2D>, NSpecies> kinShape{};   // <n(pT)> of A+B
    std::array<std::shared_ptr<TProfile2D>, NSpecies> kinRescale{}; // d n(pT) / d eps for pT -> pT (1 + eps)
    std::array<std::shared_ptr<TProfile2D>, NSpecies> kinBoost{};   // d n(pT) / d b for pT -> pT + b mT
    // <n(pT)> of the species in A and in B, in the events of a pair (both species present): [order][pair][subevent]
    std::array<std::array<std::array<std::shared_ptr<TProfile2D>, NSides>, NPairs>, NOrders> pairN{};
  };
  // fluctuation pass, in 10% centrality classes; the replicas have the replica number as the first axis
  struct FlucHists {
    std::shared_ptr<TH1> ptAptB;                      // TProfile (class) / TProfile2D (replica, class)
    PerSideSpecies<std::shared_ptr<TH1>> n{};         // TProfile2D (class, pT) / TProfile3D (replica, class, pT)
    PerSideSpecies<std::shared_ptr<TH1>> covNPt{};    // <dn_side(pT) d[pT]_other side>
    std::array<std::shared_ptr<TH1>, NPairs> covAB{}; // TProfile3D (class, pT_a, pT_c) / (replica, class, pT_a x pT_c)
    std::array<std::shared_ptr<TH1>, NPairs> covBA{}; // a in B, c in A (different species only)
  };
  std::array<std::array<MeanHists, NGap>, NLevels> meanHists{};
  std::array<std::array<FlucHists, NGap>, NLevels> flucHists{};
  std::array<std::array<FlucHists, NGap>, NLevels> bootHists{};

  // MC efficiency: generator level and reco categories
  std::array<std::shared_ptr<TH3>, NEff> effGen{};
  std::array<std::array<std::shared_ptr<TH3>, NEff>, NCat> effReco{};

  // ===========================================================================
  // Calibration: mean pass, efficiency and fake maps, ITS-only pT shift, PID recentring
  // ===========================================================================
  struct MeanCalib {
    std::array<TProfile*, NSides> pt{};
    PerSideSpecies<TProfile2D*> n{};
    PerSideSpecies<TProfile*> ptOther{};
    std::array<std::array<std::array<TProfile2D*, NSides>, NPairs>, NOrders> pairN{};
  };
  std::array<std::array<MeanCalib, NGap>, NLevels> meanCalib{};
  bool calibLoaded = false;
  std::array<TH3*, NEff> effMap{};
  std::array<TH3*, NEff> fakeMap{};
  TProfile* itsPtShiftPr = nullptr;
  std::array<std::array<THnF*, NHyp>, NDet> pidRecMu{};
  std::array<std::array<THnF*, NHyp>, NDet> pidRecSig{};
  std::array<std::array<std::array<TH1*, NRecVar + 1>, NHyp>, NDet> pidRecMu1{};
  std::array<std::array<std::array<TH1*, NRecVar + 1>, NHyp>, NDet> pidRecSig1{};
  std::array<float, NRecVar> pidEv{}; // event variables of the current collision for the recentring

  // ===========================================================================
  // Tables
  // ===========================================================================
  using Colls = soa::Join<aod::Collisions, aod::EvSels, aod::Mults, aod::CentFT0Cs, aod::CentFT0Ms>;
  Filter collisionFilter = nabs(aod::collision::posZ) < cfgEvSel.cfgVtxZCut.node();
  using CollsSel = soa::Filtered<Colls>;
  using CollsMc = soa::Join<Colls, aod::McCollisionLabels>;
  using McRecoColls = soa::SmallGroups<CollsMc>; // the reco collisions of one MC collision
  using TracksFull = soa::Join<aod::Tracks, aod::TracksExtra, aod::TrackSelection, aod::TracksDCA,
                               aod::pidTPCFullPi, aod::pidTPCFullKa, aod::pidTPCFullPr,
                               aod::pidTOFFullPi, aod::pidTOFFullKa, aod::pidTOFFullPr>;
  using TracksQa = soa::Join<TracksFull, aod::pidTOFbeta>;
  using TracksMc = soa::Join<TracksFull, aod::McTrackLabels>;
  Preslice<TracksMc> tracksPerColl = aod::track::collisionId;

  // ===========================================================================
  // Event and track selection
  // ===========================================================================
  template <typename C>
  float getCentrality(const C& col) const
  {
    if (cfgEvSel.cfgCentralityChoice.value == CentFT0C) {
      return col.centFT0C();
    }
    if (cfgEvSel.cfgCentralityChoice.value == CentFT0M) {
      return col.centFT0M();
    }
    return -1.f;
  }

  /// event selection, cut by cut; returns the 1% centrality bin (0-79) or -1. count: fill the cut flow
  template <typename C>
  int isEventSelected(const C& col, bool count)
  {
    auto pass = [&](int cut) {
      if (count) {
        qa.fill(HIST("hEvCutFlow"), cut);
      }
    };
    pass(EvAll);
    if (!col.sel8()) {
      return -1;
    }
    pass(EvSel8);
    if (std::abs(col.posZ()) >= cfgEvSel.cfgVtxZCut) {
      return -1;
    }
    pass(EvVtxZ);
    if (cfgEvSel.cfgIsGoodZvtxFT0VsPV && !col.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV)) {
      return -1;
    }
    pass(EvGoodZvtx);
    if (cfgEvSel.cfgNoSameBunchPileup && !col.selection_bit(o2::aod::evsel::kNoSameBunchPileup)) {
      return -1;
    }
    pass(EvSameBunch);
    if (cfgEvSel.cfgNoCollInTimeRange == NoCollNarrow && !col.selection_bit(o2::aod::evsel::kNoCollInTimeRangeNarrow)) {
      return -1;
    }
    if (cfgEvSel.cfgNoCollInTimeRange == NoCollStandard && !col.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStandard)) {
      return -1;
    }
    if (cfgEvSel.cfgOccupancyMax >= 0 && col.trackOccupancyInTimeRange() > cfgEvSel.cfgOccupancyMax) {
      return -1;
    }
    pass(EvTimeRange);
    if (cfgEvSel.cfgIsGoodITSLayersAll && !col.selection_bit(o2::aod::evsel::kIsGoodITSLayersAll)) {
      return -1;
    }
    pass(EvItsLayers);
    const float cent = getCentrality(col);
    if (!std::isfinite(cent) || cent < 0.f || cent >= static_cast<float>(NBin1)) {
      return -1;
    }
    pass(EvCent);
    return static_cast<int>(cent);
  }

  float dcaXyMax(float pt)
  {
    return cfgTrk.cfgDcaXyP0 + cfgTrk.cfgDcaXyP1 / std::pow(pt, cfgTrk.cfgDcaXyP2.value);
  }

  /// global-track cuts except DCAxy (checked separately with dcaXyMax); pT range cfgPtMin-cfgPtMax unless given
  template <typename T>
  bool isTrackSelected(const T& trk, float ptMin = -1.f, float ptMax = -1.f)
  {
    if (!trk.isGlobalTrackWoDCA()) {
      return false;
    }
    const float lo = ptMin < 0.f ? cfgTrk.cfgPtMin.value : ptMin;
    const float hi = ptMax < 0.f ? cfgTrk.cfgPtMax.value : ptMax;
    if (std::abs(trk.eta()) >= cfgTrk.cfgCutEta || trk.pt() < lo || trk.pt() >= hi) {
      return false;
    }
    if (std::abs(trk.dcaZ()) >= cfgTrk.cfgDcaZMax) {
      return false;
    }
    if (trk.tpcChi2NCl() >= cfgTrk.cfgTpcChi2NCl) {
      return false;
    }
    if (trk.itsNCls() < cfgTrk.cfgItsNCls) {
      return false;
    }
    if (trk.tpcNClsFound() < cfgTrk.cfgTpcNCls || trk.tpcNClsCrossedRows() < cfgTrk.cfgTpcCrossedRows) {
      return false;
    }
    return true;
  }

  /// highest pT of the ITS-only identification (cfgItsOnlyPtMax); 0 if none
  float itsOnlyPtMax()
  {
    const auto& m = cfgPid.cfgItsOnlyPtMax.value;
    if (m.size() < static_cast<size_t>(NHyp)) {
      return 0.f;
    }
    return *std::max_element(m.begin(), m.begin() + NHyp);
  }

  /// ITS-only tracks (no TPC): isQualityTrackITS, |eta| and |DCAz| as the global tracks, itsNCls >= cfgItsOnlyNCls
  template <typename T>
  bool isItsOnlySelected(const T& trk)
  {
    if (trk.hasTPC() || !trk.isQualityTrackITS() || itsOnlyPtMax() <= 0.f) {
      return false;
    }
    if (std::abs(trk.eta()) >= cfgTrk.cfgCutEta || trk.pt() < ItsOnlyRecoPtMin) {
      return false;
    }
    if (std::abs(trk.dcaZ()) >= cfgTrk.cfgDcaZMax) {
      return false;
    }
    return trk.itsNCls() >= cfgPid.cfgItsOnlyNCls.value;
  }

  template <typename T>
  bool isDaughterSelected(const T& dau)
  {
    return dau.pt() >= cfgV0.cfgDauPtMin && std::abs(dau.eta()) < cfgTrk.cfgCutEta && dau.tpcNClsCrossedRows() >= cfgV0.cfgDauTpcCrossedRows;
  }

  /// origin of a labelled reco track with respect to the MC collision of col
  template <typename T, typename C>
  static int labelOrigin(const T& trk, const C& col)
  {
    if (!trk.has_mcParticle()) {
      return OriginNoLabel;
    }
    const auto& mcp = trk.mcParticle();
    if (mcp.mcCollisionId() != col.mcCollisionId()) {
      return OriginOtherColl;
    }
    return mcp.isPhysicalPrimary() ? OriginPrimary : OriginSecondary;
  }

  // ===========================================================================
  // PID: n sigma (raw and recentred) and identification
  // ===========================================================================
  template <typename T>
  static std::array<float, NHyp> nSigTpcRaw(const T& trk)
  {
    return {trk.tpcNSigmaPi(), trk.tpcNSigmaKa(), trk.tpcNSigmaPr()};
  }

  template <typename T>
  static std::array<float, NHyp> nSigTofRaw(const T& trk)
  {
    return {trk.tofNSigmaPi(), trk.tofNSigmaKa(), trk.tofNSigmaPr()};
  }

  template <typename T>
  static std::array<float, NHyp> nSigIts(const T& trk)
  {
    return {o2::aod::ITSResponse::nSigmaITS<o2::track::PID::Pion>(trk), o2::aod::ITSResponse::nSigmaITS<o2::track::PID::Kaon>(trk),
            o2::aod::ITSResponse::nSigmaITS<o2::track::PID::Proton>(trk)};
  }

  /// event variables of the recentring maps; set after the event selection of every pass
  template <typename C>
  void setPidEvent(const C& col)
  {
    pidEv[RecCent] = getCentrality(col);
    pidEv[RecZ] = col.posZ();
    pidEv[RecNPv] = static_cast<float>(col.multNTracksPV());
    pidEv[RecOcc] = static_cast<float>(col.trackOccupancyInTimeRange());
  }

  /// recentred n sigma (raw - mu)/sigma of detector det (0 TPC, 1 TOF) and hypothesis h; NaN in an empty map cell
  float recentre(int det, int h, float raw, float x) const
  {
    if (cfgPid.cfgPidRec.value == PidRecOff) {
      return raw;
    }
    std::array<double, NRecVar> c = {pidEv[RecCent], pidEv[RecZ], pidEv[RecNPv], pidEv[RecOcc], x};
    double mu = 0.;
    double sig = 0.;
    if (cfgPid.cfgPidRec.value == PidRecMultiDim) {
      const int64_t b = pidRecSig[det][h]->GetBin(c.data());
      sig = pidRecSig[det][h]->GetBinContent(b);
      mu = pidRecMu[det][h]->GetBinContent(b);
    } else {
      // factorised: mu = mu_all + sum_k (mu_k - mu_all), sigma = sigma_all * prod_k (sigma_k / sigma_all)
      const double mu0 = pidRecMu1[det][h][NRecVar]->GetBinContent(1);
      const double sig0 = pidRecSig1[det][h][NRecVar]->GetBinContent(1);
      mu = mu0;
      sig = sig0;
      for (int k = 0; k < NRecVar && sig > 0.; ++k) {
        const int b = pidRecSig1[det][h][k]->FindFixBin(c[k]);
        const double sk = pidRecSig1[det][h][k]->GetBinContent(b);
        mu += pidRecMu1[det][h][k]->GetBinContent(b) - mu0;
        sig = sk > 0. && sig0 > 0. ? sig * sk / sig0 : 0.;
      }
    }
    if (!(sig > 0.)) {
      return std::numeric_limits<float>::quiet_NaN();
    }
    return static_cast<float>((raw - mu) / sig);
  }

  template <typename T>
  std::array<float, NHyp> nSigTpc(const T& trk) const
  {
    const auto r = nSigTpcRaw(trk);
    const float x = std::abs(trk.eta());
    return {recentre(0, HypPi, r[HypPi], x), recentre(0, HypKa, r[HypKa], x), recentre(0, HypPr, r[HypPr], x)};
  }

  template <typename T>
  std::array<float, NHyp> nSigTof(const T& trk) const
  {
    const auto r = nSigTofRaw(trk);
    const float x = trk.p();
    return {recentre(1, HypPi, r[HypPi], x), recentre(1, HypKa, r[HypKa], x), recentre(1, HypPr, r[HypPr], x)};
  }

  static bool allFinite(const std::array<float, NHyp>& a)
  {
    return std::isfinite(a[0]) && std::isfinite(a[1]) && std::isfinite(a[2]);
  }

  /// box identification with exclusion: TPC only below the TOF threshold of the hypothesis, TPC and TOF above.
  /// Returns HypPi, HypKa, HypPr, or -1 (no hypothesis, more than one, or an empty recentring cell).
  template <typename T>
  int identifyHadron(const T& trk, float nSig)
  {
    const std::array<float, NHyp> tofPt = {cfgPid.cfgTofPtPi, cfgPid.cfgTofPtKa, cfgPid.cfgTofPtPr};
    const auto tpc = nSigTpc(trk);
    const auto tof = nSigTof(trk);
    const bool tofUsed = trk.hasTOF() && trk.pt() >= std::min({tofPt[0], tofPt[1], tofPt[2]});
    if (!allFinite(tpc) || (tofUsed && !allFinite(tof))) {
      return -1;
    }
    int found = -1;
    for (int h = 0; h < NHyp; ++h) {
      bool pass = false;
      if (trk.pt() < tofPt[h]) {
        pass = std::abs(tpc[h]) < nSig;
      } else {
        pass = trk.hasTOF() && std::abs(tpc[h]) < nSig && std::abs(tof[h]) < nSig;
      }
      if (!pass) {
        continue;
      }
      if (found >= 0) {
        return -1; // exclusion: two hypotheses in their boxes
      }
      found = h;
    }
    return found;
  }

  /// the identification of the analysis: identifyHadron with cfgNSig, and the ITS cluster-size veto for protons,
  /// which removes the low-pT non-proton background
  template <typename T>
  int selectHadron(const T& trk)
  {
    const int h = identifyHadron(trk, cfgPid.cfgNSig);
    if (h == HypPr && cfgPid.cfgItsVetoPr && std::abs(nSigIts(trk)[HypPr]) >= ItsNSig) {
      return -1;
    }
    return h;
  }

  /// PID scheme SchTpcTof3: TPC box for all pT, TOF match and TOF box above TpcTof3PtMin, ambiguous tracks rejected
  template <typename T>
  static int identifyTpcTof3(const T& trk)
  {
    bool isPion = std::abs(trk.tpcNSigmaPi()) < SchNSig3;
    bool isKaon = std::abs(trk.tpcNSigmaKa()) < SchNSig3;
    bool isProton = std::abs(trk.tpcNSigmaPr()) < SchNSig3;
    if (trk.pt() > TpcTof3PtMin) {
      if (!trk.hasTOF()) {
        return -1;
      }
      isPion = isPion && std::abs(trk.tofNSigmaPi()) < SchNSig3;
      isKaon = isKaon && std::abs(trk.tofNSigmaKa()) < SchNSig3;
      isProton = isProton && std::abs(trk.tofNSigmaPr()) < SchNSig3;
    }
    if (static_cast<int>(isPion) + static_cast<int>(isKaon) + static_cast<int>(isProton) != 1) {
      return -1;
    }
    return isPion ? HypPi : (isKaon ? HypKa : HypPr);
  }

  /// PID scheme SchComb: combined TPC+TOF identification of v0ptHadPiKaProt.cxx
  template <typename T>
  int identifyCombined(const T& trk)
  {
    const auto tpc = nSigTpc(trk);
    const auto tof = nSigTof(trk);
    if (!allFinite(tpc) || (trk.hasTOF() && !allFinite(tof))) {
      return -1;
    }
    if (trk.pt() <= CombTpcPtMax) {
      int found = -1;
      for (int h = 0; h < NHyp; ++h) {
        const bool pass = std::abs(tpc[h]) < CombNSig && (!trk.hasTOF() || std::abs(tof[h]) < CombNSig);
        if (!pass) {
          continue;
        }
        if (found >= 0) {
          return -1;
        }
        found = h;
      }
      return found;
    }
    if (!trk.hasTOF()) {
      return -1;
    }
    std::array<float, NHyp> comb{};
    int nOther = 0;
    int best = 0;
    for (int h = 0; h < NHyp; ++h) {
      comb[h] = std::hypot(tpc[h], tof[h]);
      if (comb[h] < CombNSigOther) {
        ++nOther;
      }
      if (comb[h] < comb[best]) {
        best = h;
      }
    }
    if (nOther > 1 || comb[best] >= CombNSig) {
      return -1;
    }
    return best;
  }

  /// hadron of PID scheme s (PidScheme): HypPi, HypKa, HypPr or -1
  template <typename T>
  int identifyScheme(const T& trk, int s)
  {
    int h = -1;
    if (s == SchNomItsPr) {
      return selectHadron(trk);
    }
    if (s == SchNom || s == SchNomIts) {
      h = identifyHadron(trk, cfgPid.cfgNSig);
    } else if (s == SchNom2Its) {
      h = identifyHadron(trk, SchNSigTight);
    } else if (s == SchNom3 || s == SchNom3Its) {
      h = identifyHadron(trk, SchNSig3);
    } else if (s == SchTpcTof3) {
      h = identifyTpcTof3(trk);
    } else {
      h = identifyCombined(trk);
    }
    const bool withIts = s == SchNomIts || s == SchCombIts || s == SchNom2Its || s == SchNom3Its;
    if (h >= 0 && withIts && std::abs(nSigIts(trk)[h]) >= ItsNSig) {
      return -1;
    }
    return h;
  }

  // ---- ITS-only tracks, identified by the ITS cluster size (off by default) ----
  /// pT of an ITS-only track under hypothesis h: protons corrected with the MC pT-shift map (-1 without the map)
  template <typename T>
  float itsOnlyPt(const T& trk, int h)
  {
    if (h != HypPr) {
      return trk.pt();
    }
    if (!itsPtShiftPr) {
      return -1.f;
    }
    const int b = std::clamp(itsPtShiftPr->GetXaxis()->FindFixBin(trk.pt()), 1, itsPtShiftPr->GetNbinsX());
    return trk.pt() + static_cast<float>(itsPtShiftPr->GetBinContent(b));
  }

  /// n sigma_ITS of an ITS-only track, each hypothesis at its own pT
  template <typename T>
  std::array<float, NHyp> nSigItsOnly(const T& trk)
  {
    auto its = nSigIts(trk);
    const float ptPr = itsOnlyPt(trk, HypPr);
    its[HypPr] = ptPr > 0.f ? o2::aod::ITSResponse::nSigmaITS<o2::track::PID::Proton>(trk.itsClusterSizes(), ptPr * std::cosh(trk.eta()), trk.eta()) : -999.f;
    return its;
  }

  /// ITS-only identification: |n sigma_ITS| < cfgNSig with exclusion, ptMin <= pT < cfgItsOnlyPtMax of the
  /// hypothesis. Returns HypPi, HypKa, HypPr or -1, and the pT of the hypothesis in pt.
  template <typename T>
  int identifyItsOnly(const T& trk, float& pt, float ptMin = -1.f)
  {
    const auto& ptMax = cfgPid.cfgItsOnlyPtMax.value;
    pt = trk.pt();
    if (ptMax.size() < static_cast<size_t>(NHyp)) {
      return -1;
    }
    const auto its = nSigItsOnly(trk);
    int found = -1;
    for (int h = 0; h < NHyp; ++h) {
      if (std::abs(its[h]) >= cfgPid.cfgNSig) {
        continue;
      }
      if (found >= 0) {
        return -1;
      }
      found = h;
    }
    if (found < 0) {
      return -1;
    }
    pt = itsOnlyPt(trk, found);
    const float lo = ptMin < 0.f ? cfgTrk.cfgPtMin.value : ptMin;
    if (pt < lo || pt >= ptMax[found]) {
      return -1;
    }
    return found;
  }

  // ===========================================================================
  // Efficiency and fake corrections
  // ===========================================================================
  static double mapValue(const TH3* h, float cent, float pt, float eta)
  {
    const int bx = std::clamp(h->GetXaxis()->FindFixBin(cent), 1, h->GetNbinsX());
    const int by = std::clamp(h->GetYaxis()->FindFixBin(pt), 1, h->GetNbinsY());
    const int bz = std::clamp(h->GetZaxis()->FindFixBin(eta), 1, h->GetNbinsZ());
    return h->GetBinContent(bx, by, bz);
  }

  /// weight (1 - fake) / efficiency of a track of map effSp; 1 without cfgEff; -1 if there is no usable efficiency
  float weightOf(int effSp, float cent, float pt, float eta)
  {
    if (!cfgEff) {
      return 1.f;
    }
    if (!effMap[effSp]) {
      return -1.f;
    }
    const double eff = mapValue(effMap[effSp], cent, pt, eta);
    if (!(eff > 0.) || !std::isfinite(eff)) {
      return -1.f;
    }
    const double fake = fakeMap[effSp] ? std::clamp(mapValue(fakeMap[effSp], cent, pt, eta), 0., 1.) : 0.;
    const double w = (1. - fake) / eff;
    if (!(w > 0.) || !std::isfinite(w)) {
      return -1.f;
    }
    return static_cast<float>(w);
  }

  /// efficiency-map species of |PDG code|: pion, kaon, proton, else -1
  static int effSpeciesOfPdg(int a)
  {
    switch (a) {
      case PDG_t::kPiPlus:
        return EffPi;
      case PDG_t::kKPlus:
        return EffKa;
      case PDG_t::kProton:
        return EffPr;
      default:
        return -1;
    }
  }

  /// PID hypothesis of |PDG code|: HypPi, HypKa, HypPr, else -1
  static int hypOfPdg(int a)
  {
    switch (a) {
      case PDG_t::kPiPlus:
        return HypPi;
      case PDG_t::kKPlus:
        return HypKa;
      case PDG_t::kProton:
        return HypPr;
      default:
        return -1;
    }
  }

  // ===========================================================================
  // PID calibration samples (QA pass): clean K0S pions, clean Lambda protons, tagged kaons
  // ===========================================================================
  /// Lambda selection of the clean-proton sample: +1 Lambda, -1 anti-Lambda, 0 rejected; mass of the accepted hypothesis
  template <typename TTracks, typename V, typename C>
  int selectLambda(const V& v0, const C& col, float& mass)
  {
    if (v0.v0Type() != cfgV0.cfgV0Type) {
      return 0;
    }
    if (v0.v0cosPA() < cfgV0.cfgV0CosPA || v0.v0radius() < cfgV0.cfgV0RadiusMin || v0.v0radius() > cfgV0.cfgV0RadiusMax) {
      return 0;
    }
    if (v0.dcaV0daughters() > cfgV0.cfgV0DcaDau || std::abs(v0.dcapostopv()) < cfgV0.cfgV0DcaDauToPV || std::abs(v0.dcanegtopv()) < cfgV0.cfgV0DcaDauToPV) {
      return 0;
    }
    if (v0.distovertotmom(col.posX(), col.posY(), col.posZ()) * MassLam > cfgV0.cfgV0CTauMax) {
      return 0;
    }
    if (std::abs(v0.mK0Short() - MassK0s) < cfgV0.cfgV0K0sRej) {
      return 0;
    }
    const auto pos = v0.template posTrack_as<TTracks>();
    const auto neg = v0.template negTrack_as<TTracks>();
    if (!isDaughterSelected(pos) || !isDaughterSelected(neg)) {
      return 0;
    }
    const bool isLam = std::abs(nSigTpc(pos)[HypPr]) < cfgV0.cfgV0DauNSig && std::abs(nSigTpc(neg)[HypPi]) < cfgV0.cfgV0DauNSig;
    const bool isALam = std::abs(nSigTpc(neg)[HypPr]) < cfgV0.cfgV0DauNSig && std::abs(nSigTpc(pos)[HypPi]) < cfgV0.cfgV0DauNSig;
    if (isLam && isALam) {
      const bool lamCloser = std::abs(v0.mLambda() - MassLam) <= std::abs(v0.mAntiLambda() - MassLam);
      mass = lamCloser ? v0.mLambda() : v0.mAntiLambda();
      return lamCloser ? 1 : -1;
    }
    if (isLam) {
      mass = v0.mLambda();
      return 1;
    }
    if (isALam) {
      mass = v0.mAntiLambda();
      return -1;
    }
    return 0;
  }

  /// pidCal/nSig: n sigma of the true species h of a tagged track vs the event variables of the recentring maps,
  /// the momentum and |eta|. sample: CalSample
  template <typename T, typename C>
  void fillNSigCal(const T& trk, const C& col, int sample, int h)
  {
    const float aEta = std::abs(trk.eta());
    const float cent = getCentrality(col);
    const auto occ = static_cast<float>(col.trackOccupancyInTimeRange());
    const auto nPv = static_cast<float>(col.multNTracksPV());
    if (trk.hasTPC() && sample != CalKaTpcTag) {
      qa.fill(HIST("pidCal/nSig"), sample, 0, trk.tpcInnerParam(), aEta, cent, col.posZ(), nPv, occ, nSigTpcRaw(trk)[h]);
    }
    if (trk.hasTOF() && sample != CalKaTofTag) {
      qa.fill(HIST("pidCal/nSig"), sample, 1, trk.p(), aEta, cent, col.posZ(), nPv, occ, nSigTofRaw(trk)[h]);
    }
  }

  /// kaons tagged by one detector: |n sigma(K)| < CalTagNSig and the pion and proton n sigma >= CalTagNSigOther
  template <typename T, typename C>
  void fillKaonCal(const T& trk, const C& col)
  {
    const auto tpc = nSigTpcRaw(trk);
    if (std::abs(tpc[HypKa]) < CalTagNSig && std::abs(tpc[HypPi]) >= CalTagNSigOther && std::abs(tpc[HypPr]) >= CalTagNSigOther) {
      fillNSigCal(trk, col, CalKaTpcTag, HypKa);
    }
    if (!trk.hasTOF()) {
      return;
    }
    const auto tof = nSigTofRaw(trk);
    if (std::abs(tof[HypKa]) < CalTagNSig && std::abs(tof[HypPi]) >= CalTagNSigOther && std::abs(tof[HypPr]) >= CalTagNSigOther) {
      fillNSigCal(trk, col, CalKaTofTag, HypKa);
    }
  }

  /// clean pions from K0S and clean protons from Lambda: 2D PID templates (hPid2D samples 1 and 2) and pidCal/nSig
  template <typename TTracks, typename V, typename C>
  void fillCleanV0Daughters(const V& v0, const C& col, float cent)
  {
    if (v0.v0Type() != cfgV0.cfgV0Type || v0.v0cosPA() < cfgV0.cfgV0CosPA || v0.v0radius() < cfgV0.cfgV0RadiusMin) {
      return;
    }
    const auto pos = v0.template posTrack_as<TTracks>();
    const auto neg = v0.template negTrack_as<TTracks>();
    auto fillDau = [&](const auto& d, int sample, int h) {
      const auto tof = nSigTof(d);
      qa.fill(HIST("hPid2D"), sample, h, d.pt(), d.hasTOF() ? tof[h] : -999.f, d.tpcSignal(), cent);
      if (cfgPid.cfgPidStudy) {
        qa.fill(HIST("pid/itsNSig"), h, d.pt(), nSigIts(d)[h], static_cast<int>(NPidTruth) + 1, cent);
      }
    };
    const float dmK0s = std::abs(v0.mK0Short() - MassK0s);
    const float dmLam = std::abs(v0.mLambda() - MassLam);
    const float dmALam = std::abs(v0.mAntiLambda() - MassLam);
    const bool isK0s = dmK0s < cfgV0.cfgK0sWindow && dmLam > cfgV0.cfgV0K0sRej && dmALam > cfgV0.cfgV0K0sRej;
    if (isK0s) {
      qa.fill(HIST("hCandQa"), CandK0sClean);
      fillDau(pos, 1, HypPi);
      fillDau(neg, 1, HypPi);
      for (const auto& d : {pos, neg}) {
        if (isTrackSelected(d)) {
          fillNSigCal(d, col, CalPiK0s, HypPi);
        }
      }
    }
    float m = 0.f;
    const int sgn = selectLambda<TTracks>(v0, col, m);
    if (sgn != 0 && m >= LamCleanMin && m < LamCleanMax) {
      qa.fill(HIST("hCandQa"), CandLamClean);
      const auto& pr = sgn > 0 ? pos : neg;
      fillDau(pr, 2, HypPr);
      if (isTrackSelected(pr)) {
        fillNSigCal(pr, col, CalPrLam, HypPr);
      }
    }
  }

  // ===========================================================================
  // The spectra of one event: reconstructed tracks and generated particles
  // ===========================================================================
  /// reconstructed tracks -> spectra. Global tracks give the bulk ([pT]) and the identified hadrons, ITS-only
  /// tracks identified hadrons only. With fillQa (CutQA pass) the track and PID QA is filled as well.
  template <typename TTracks, typename C>
  void fillRecoSpectra(const C& col, int bin1, const TTracks& tracks, EventSpectra& ev, bool fillQa)
  {
    const float cent = static_cast<float>(bin1) + 0.5f;
    for (const auto& trk : tracks) {
      // 1. track selection and identification
      const bool hasTpc = trk.hasTPC();
      int hyp = -1;
      float pt = trk.pt();
      if (hasTpc) {
        if (!isTrackSelected(trk)) {
          continue;
        }
        hyp = selectHadron(trk);
      } else {
        if (!isItsOnlySelected(trk)) {
          continue;
        }
        hyp = identifyItsOnly(trk, pt);
        if (fillQa) {
          const auto its = nSigItsOnly(trk);
          for (int h = 0; h < NHyp; ++h) {
            qa.fill(HIST("hItsOnlyNSig"), h, itsOnlyPt(trk, h), its[h], cent);
          }
        }
        if (hyp < 0) {
          continue;
        }
      }
      const float eta = trk.eta();
      const bool passDca = std::abs(trk.dcaXY()) < dcaXyMax(pt);

      // 2. QA of the selected tracks
      if (fillQa && !hasTpc) {
        qa.fill(HIST("hItsOnlyDcaXy"), hyp, pt, trk.dcaXY(), trk.sign() > 0 ? 0 : 1);
      }
      if (fillQa && hasTpc) {
        if (hyp == HypPr && pt < cfgPid.cfgDcaSpPtMax + 0.5f) {
          if (trk.sign() > 0) {
            qa.fill(HIST("hDcaXyProton"), pt, trk.dcaXY(), cent);
          } else {
            qa.fill(HIST("hDcaXyAntiProton"), pt, trk.dcaXY(), cent);
          }
        }
        if (passDca) {
          qa.fill(HIST("hTrkPtEta"), pt, eta);
          fillKaonCal(trk, col);
          const auto tof = nSigTof(trk);
          for (int h = 0; h < NHyp; ++h) {
            qa.fill(HIST("hPid2D"), 0, h, pt, trk.hasTOF() ? tof[h] : -999.f, trk.tpcSignal(), cent);
          }
          if (cfgPid.cfgPidStudy) {
            for (int s = 0; s < NSch; ++s) {
              const int hs = identifyScheme(trk, s);
              if (hs >= 0) {
                qa.fill(HIST("pid/data"), s, hs, pt, cent);
              }
            }
            const int h3 = identifyScheme(trk, SchNom3);
            if (h3 >= 0) {
              qa.fill(HIST("pid/itsNSig"), h3, pt, nSigIts(trk)[h3], static_cast<int>(NPidTruth), cent);
            }
          }
        }
      }

      // 3. the particle in the spectra, with its weight (1 - fake) / efficiency
      if (passDca) {
        if (hasTpc) {
          const float wBulk = weightOf(EffBulk, cent, pt, eta);
          if (wBulk > 0.f) {
            addParticle(ev, Bulk, pt, eta, wBulk, MassPi);
          }
        }
        if (hyp >= 0) {
          const float w = weightOf(HypEff[hyp], cent, pt, eta);
          if (w > 0.f) {
            addParticle(ev, HypSpecies[hyp], pt, eta, w, HypMass[hyp]);
            if (hyp == HypPr && trk.sign() < 0) {
              addParticle(ev, AntiProton, pt, eta, w, MassPr);
            }
            if (hyp == HypPr && pt < cfgPid.cfgDcaSpPtMax) {
              addParticle(ev, ProtonDcaCore, pt, eta, w, MassPr);
            }
          }
        }
      } else if (hyp == HypPr && pt < cfgPid.cfgDcaSpPtMax && std::abs(trk.dcaXY()) >= cfgPid.cfgDcaTailMin && std::abs(trk.dcaXY()) < cfgPid.cfgDcaTailMax) {
        const float w = weightOf(EffPr, cent, pt, eta);
        if (w > 0.f) {
          addParticle(ev, ProtonDcaTail, pt, eta, w, MassPr);
        }
      }
    }
    finishSpectra(ev);
  }

  /// generated particles -> spectra: charged physical primaries (bulk, [pT]) and true pions, kaons and protons
  template <typename TParts>
  void fillGenSpectra(const TParts& parts, EventSpectra& ev)
  {
    for (const auto& p : parts) {
      if (!p.isPhysicalPrimary() || std::abs(p.eta()) >= cfgTrk.cfgCutEta) {
        continue;
      }
      const int code = p.pdgCode();
      const float pt = p.pt();
      const float eta = p.eta();
      const auto* info = pdg->GetParticle(code);
      const bool charged = info && std::abs(info->Charge()) > 0.;
      if (charged && pt >= cfgTrk.cfgPtMin && pt < cfgTrk.cfgPtMax) {
        addParticle(ev, Bulk, pt, eta, 1.f, MassPi);
      }
      const int hyp = hypOfPdg(std::abs(code));
      if (hyp < 0) {
        continue;
      }
      addParticle(ev, HypSpecies[hyp], pt, eta, 1.f, HypMass[hyp]);
      if (hyp == HypPr && code < 0) {
        addParticle(ev, AntiProton, pt, eta, 1.f, MassPr);
      }
      if (hyp == HypPr && pt < cfgPid.cfgDcaSpPtMax) {
        addParticle(ev, ProtonDcaCore, pt, eta, 1.f, MassPr);
      }
    }
    finishSpectra(ev);
  }

  // ===========================================================================
  // Mean pass: event averages in 1% centrality bins
  // ===========================================================================
  void fillMeanHists(int level, const EventSpectra& ev, int bin1)
  {
    const double cent = static_cast<double>(bin1) + 0.5;
    for (int g = 0; g < NGap; ++g) {
      if (!ev.refOK[g]) {
        continue;
      }
      MeanHists& m = meanHists[level][g];
      const std::array<double, NSides> pt = {ev.sumPt[g][SideA] / ev.sumW[g][SideA], ev.sumPt[g][SideB] / ev.sumW[g][SideB]};
      for (int side = 0; side < NSides; ++side) {
        m.pt[side]->Fill(cent, pt[side]);
      }
      // <n(pT)> of both species in the events of every pair (the means of the pair covariances)
      for (int p = 0; p < NPairs; ++p) {
        for (int o = 0; o < NOrders; ++o) {
          const auto sp = pairSpecies(p, o);
          if ((o == OrderBA && sp[SideA] == sp[SideB]) || !ev.present[g][SideA][sp[SideA]] || !ev.present[g][SideB][sp[SideB]]) {
            continue;
          }
          for (int side = 0; side < NSides; ++side) {
            for (int i = 0; i < NPt; ++i) {
              m.pairN[o][p][side]->Fill(cent, i, ev.n[g][side][sp[side]][i]);
            }
          }
        }
      }
      for (int sp = 0; sp < NSpecies; ++sp) {
        // <n(pT)> and the [pT] of the other subevent, in the events with the species present
        for (int side = 0; side < NSides; ++side) {
          if (!ev.present[g][side][sp]) {
            continue;
          }
          for (int i = 0; i < NPt; ++i) {
            m.n[side][sp]->Fill(cent, i, ev.n[g][side][sp][i]);
          }
          m.ptOther[side][sp]->Fill(cent, pt[1 - side]);
        }
        // response of n(pT) of A+B to a common rescaling and to a boost of all momenta
        std::array<double, NKinShift> sum{};
        for (int k = 0; k < NKinShift; ++k) {
          for (int i = 0; i < NPt; ++i) {
            sum[k] += ev.kin[g][k][sp][i];
          }
        }
        const bool enough = ev.count[g][SideA][sp] + ev.count[g][SideB][sp] >= MinNspec;
        if (!enough || !(sum[0] > 0.) || !(sum[1] > 0.) || !(sum[2] > 0.)) {
          continue;
        }
        for (int i = 0; i < NPt; ++i) {
          const auto& c = ev.kin[g];
          m.kinShape[sp]->Fill(cent, i, c[0][sp][i] / sum[0]);
          m.kinRescale[sp]->Fill(cent, i, (c[1][sp][i] / sum[1] - c[2][sp][i] / sum[2]) / (2. * KinEps));
          if (sum[3] > 0. && sum[4] > 0.) {
            m.kinBoost[sp]->Fill(cent, i, (c[3][sp][i] / sum[3] - c[4][sp][i] / sum[4]) / (2. * BstEps));
          }
        }
      }
    }
  }

  // ===========================================================================
  // Fluctuation pass: products of the deviations from the 1% means, in 10% classes, with bootstrap replicas
  // ===========================================================================
  /// event seed of the Poisson bootstrap: run number and global BC, so that reco and generator level, and every
  /// rerun, give the same replica weights to the same event
  template <typename C>
  static uint64_t eventSeed(const C& col)
  {
    const auto bc = col.template bc_as<aod::BCsWithTimestamps>();
    const auto run = static_cast<uint64_t>(bc.runNumber());
    const uint64_t gbc = bc.globalBC();
    uint64_t h = run * 0x9E3779B97F4A7C15ULL ^ (gbc + 0x632BE59BD9B4E019ULL + (run << 6) + (run >> 2));
    h ^= h >> 33; // NOLINT(readability-magic-numbers)
    h *= 0xFF51AFD7ED558CCDULL;
    h ^= h >> 33; // NOLINT(readability-magic-numbers)
    return h;
  }

  /// Poisson(1) weight of the event in every replica
  static std::array<int, NRep> replicaWeights(uint64_t seed)
  {
    TRandom3 rng(static_cast<uint32_t>(seed & 0xFFFFFFFFu) | 1u);
    std::array<int, NRep> w{};
    for (int r = 0; r < NRep; ++r) {
      w[r] = rng.Poisson(1.);
    }
    return w;
  }

  /// fills one fluctuation observable: the nominal profile, and the replica profile with the Poisson weights
  static void fillProfile1(const std::shared_ptr<TH1>& nom, const std::shared_ptr<TH1>& rep, const std::array<int, NRep>& w, double cent, double val)
  {
    dynamic_cast<TProfile*>(nom.get())->Fill(cent, val);
    auto* r = dynamic_cast<TProfile2D*>(rep.get());
    for (int k = 0; k < NRep; ++k) {
      if (w[k] > 0) {
        r->Fill(k + 0.5, cent, val, w[k]);
      }
    }
  }
  static void fillProfile2(const std::shared_ptr<TH1>& nom, const std::shared_ptr<TH1>& rep, const std::array<int, NRep>& w, double cent, double x, double val)
  {
    dynamic_cast<TProfile2D*>(nom.get())->Fill(cent, x, val);
    auto* r = dynamic_cast<TProfile3D*>(rep.get());
    for (int k = 0; k < NRep; ++k) {
      if (w[k] > 0) {
        r->Fill(k + 0.5, cent, x, val, w[k]);
      }
    }
  }
  static void fillProfilePair(const std::shared_ptr<TH1>& nom, const std::shared_ptr<TH1>& rep, const std::array<int, NRep>& w, double cent, int i, int j, double val)
  {
    dynamic_cast<TProfile3D*>(nom.get())->Fill(cent, i, j, val);
    auto* r = dynamic_cast<TProfile3D*>(rep.get());
    for (int k = 0; k < NRep; ++k) {
      if (w[k] > 0) {
        r->Fill(k + 0.5, cent, i * NPt + j, val, w[k]);
      }
    }
  }

  void fillFlucHists(int level, const EventSpectra& ev, int bin1, uint64_t seed)
  {
    const double cent = static_cast<double>(bin1) + 0.5;
    const auto w = replicaWeights(seed);
    for (int g = 0; g < NGap; ++g) {
      if (!ev.refOK[g]) {
        continue;
      }
      const MeanCalib& mc = meanCalib[level][g];
      const FlucHists& f = flucHists[level][g];
      const FlucHists& b = bootHists[level][g];

      // [pT] of A and B and their deviations from the 1% means
      std::array<double, NSides> pt{};
      std::array<double, NSides> dPt{};
      for (int side = 0; side < NSides; ++side) {
        pt[side] = ev.sumPt[g][side] / ev.sumW[g][side];
        dPt[side] = pt[side] - mc.pt[side]->GetBinContent(mc.pt[side]->FindBin(cent));
      }
      fillProfile1(f.ptAptB, b.ptAptB, w, cent, dPt[SideA] * dPt[SideB]);

      // deviations of the spectra from their 1% means (in the events with the species present)
      std::array<SpeciesSpectra, NSides> dn{};
      for (int side = 0; side < NSides; ++side) {
        for (int sp = 0; sp < NSpecies; ++sp) {
          if (!ev.present[g][side][sp]) {
            continue;
          }
          TProfile2D* mean = mc.n[side][sp];
          for (int i = 0; i < NPt; ++i) {
            dn[side][sp][i] = ev.n[g][side][sp][i] - mean->GetBinContent(mean->FindBin(cent, i));
          }
        }
      }

      // one species: <n(pT)> and <dn(pT) d[pT]>, the [pT] of the other subevent centred in the events with
      // the species present (then sum_pT <n> v0 = 0 holds as without the presence condition)
      for (int sp = 0; sp < NSpecies; ++sp) {
        for (int side = 0; side < NSides; ++side) {
          if (!ev.present[g][side][sp]) {
            continue;
          }
          const int other = 1 - side;
          TProfile* ptOther = mc.ptOther[side][sp];
          const double dPtOther = pt[other] - ptOther->GetBinContent(ptOther->FindBin(cent));
          for (int i = 0; i < NPt; ++i) {
            fillProfile2(f.n[side][sp], b.n[side][sp], w, cent, i, ev.n[g][side][sp][i]);
            fillProfile2(f.covNPt[side][sp], b.covNPt[side][sp], w, cent, i, dn[side][sp][i] * dPtOther);
          }
        }
      }

      // species pairs (a, c): <dn^a_A(pT_1) dn^c_B(pT_2)> (covAB) and, for a != c, <dn^a_B(pT_1) dn^c_A(pT_2)>
      // (covBA), the deviations from the means over the events of the pair (both species present)
      for (int p = 0; p < NPairs; ++p) {
        for (int o = 0; o < NOrders; ++o) {
          const auto sp = pairSpecies(p, o);
          if ((o == OrderBA && sp[SideA] == sp[SideB]) || !ev.present[g][SideA][sp[SideA]] || !ev.present[g][SideB][sp[SideB]]) {
            continue;
          }
          std::array<Spectrum, NSides> d{}; // deviations of the species in A and in B
          for (int side = 0; side < NSides; ++side) {
            TProfile2D* mean = mc.pairN[o][p][side];
            for (int i = 0; i < NPt; ++i) {
              d[side][i] = ev.n[g][side][sp[side]][i] - mean->GetBinContent(mean->FindBin(cent, i));
            }
          }
          const Spectrum& da = d[o == OrderAB ? SideA : SideB]; // species a
          const Spectrum& dc = d[o == OrderAB ? SideB : SideA]; // species c
          const auto& nom = o == OrderAB ? f.covAB[p] : f.covBA[p];
          const auto& rep = o == OrderAB ? b.covAB[p] : b.covBA[p];
          for (int i = 0; i < NPt; ++i) {
            for (int j = 0; j < NPt; ++j) {
              fillProfilePair(nom, rep, w, cent, i, j, da[i] * dc[j]);
            }
          }
        }
      }
    }
  }

  // ===========================================================================
  // Histogram declarations
  // ===========================================================================
  static std::vector<double> pidStudyPtEdges()
  {
    return {0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0, 15.0};
  }

  void declareQaHists()
  {
    const AxisSpec clsAx{NCls, 0., static_cast<double>(NCls * ClsWidth), "centrality (%)"};
    qa.add("hEvCutFlow", ";cut;events", kTH1D, {{static_cast<int>(NEvCut), -0.5, static_cast<double>(NEvCut) - 0.5}});
    qa.add("hCandQa", ";;clean V0s", kTH1D, {{static_cast<int>(NCandQa), -0.5, static_cast<double>(NCandQa) - 0.5}});
    qa.add("hCent", ";centrality (%);events", kTH1D, {{100, 0., 100.}});
    qa.add("hVtxZ", ";z_{vtx} (cm);events", kTH1D, {{100, -12.5, 12.5}});
    qa.add("hOccupancy", ";trackOccupancyInTimeRange;events", kTH1D, {{100, 0., 10000.}});
    qa.add("hVtxSplit", ";z_{vtx}^{reco} - z_{vtx}^{MC} (cm);type (single, split best, split other)", kTH2F, {{100, -0.5, 0.5}, {NVtxQa, -0.5, static_cast<double>(NVtxQa) - 0.5}});
    qa.add("hTrkPtEta", ";p_{T} (GeV/c);#eta", kTH2D, {{100, 0., 10.}, {16, -0.8, 0.8}});
    qa.add("hNsp", ";species;subevents with the species present (gap 0)", kTH1D, {{NSpecies, -0.5, static_cast<double>(NSpecies) - 0.5}});
    qa.add("hNspOne", ";species;subevents with exactly one particle of the species (gap 0)", kTH1D, {{NSpecies, -0.5, static_cast<double>(NSpecies) - 0.5}});
    qa.add("hPid2D", ";sample (all, K0S #pi, #Lambda p, MC K);hypothesis (#pi, K, p);p_{T} (GeV/c);n#sigma_{TOF};TPC dE/dx;centrality (%)", kTHnSparseF,
           {{4, -0.5, 3.5}, {3, -0.5, 2.5}, {30, 0.2, 5.0}, {100, -10., 10.}, {140, 20., 160.}, clsAx});
    if (cfgPid.cfgPidStudy) {
      const AxisSpec schAx{NSch, -0.5, static_cast<double>(NSch) - 0.5, "PID scheme (box, TPC+TOF 3#sigma, comb, box+ITS, comb+ITS, 2#sigma+ITS, 3#sigma, 3#sigma+ITS, nominal)"};
      const AxisSpec ptPidAx{pidStudyPtEdges(), "p_{T} (GeV/c)"};
      qa.add("pid/data", ";scheme;hypothesis (#pi, K, p);p_{T};centrality (%)", kTHnSparseF, {schAx, {NHyp, -0.5, static_cast<double>(NHyp) - 0.5}, ptPidAx, clsAx});
      // n sigma_ITS of the SchNom3 hypothesis: MC truth 0-3 as pid/mc, 4 data; 5 clean K0S pions and Lambda protons
      qa.add("pid/itsNSig", ";hypothesis (#pi, K, p);p_{T};n#sigma_{ITS};truth (prim, weak decay, material, wrong, data, clean V0 daughter);centrality (%)", kTHnSparseF,
             {{NHyp, -0.5, static_cast<double>(NHyp) - 0.5}, ptPidAx, {100, -10., 10.}, {NPidTruth + 2, -0.5, static_cast<double>(NPidTruth) + 1.5}, clsAx});
    }
    qa.add("pidCal/nSig", ";sample (K0S #pi, #Lambda p, TOF-tagged K, TPC-tagged K);detector (TPC, TOF);p (GeV/c; TPC: inner param);|#eta|;centrality (%);z_{vtx} (cm);N_{PV tracks};occupancy;n#sigma", kTHnSparseF,
           {{NCalSample, -0.5, static_cast<double>(NCalSample) - 0.5}, {2, -0.5, 1.5}, {{0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1.0, 1.2, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0}, "p"}, {4, 0., 0.8}, {{0., 5., 10., 20., 30., 40., 50., 60., 70., 80.}, "cent"}, {8, -10., 10.}, {{0., 250., 500., 1000., 1500., 2000., 2500., 3000., 4000., 6000.}, "nPV"}, {{0., 500., 1000., 2000., 4000., 8000., 15000., 100000.}, "occ"}, {240, -6., 6.}});
    qa.add("hDcaXyProton", ";p_{T} (GeV/c);DCA_{xy} (cm);centrality (%)", kTH3F, {{13, 0.2, 1.5}, {200, -1., 1.}, clsAx});
    qa.add("hDcaXyAntiProton", ";p_{T} (GeV/c);DCA_{xy} (cm);centrality (%)", kTH3F, {{13, 0.2, 1.5}, {200, -1., 1.}, clsAx});
    qa.add("hItsOnlyNSig", ";hypothesis (#pi, K, p);p_{T} (GeV/c);n#sigma_{ITS};centrality (%)", kTHnSparseF,
           {{NHyp, -0.5, static_cast<double>(NHyp) - 0.5}, {16, 0.1, 0.9}, {100, -10., 10.}, clsAx});
    qa.add("hItsOnlyDcaXy", ";hypothesis (#pi, K, p);p_{T} (GeV/c);DCA_{xy} (cm);charge (+, -)", kTHnSparseF,
           {{NHyp, -0.5, static_cast<double>(NHyp) - 0.5}, {16, 0.1, 0.9}, {200, -1., 1.}, {2, -0.5, 1.5}});
    auto* hEv = qa.get<TH1>(HIST("hEvCutFlow")).get();
    const std::array<const char*, NEvCut> evLab = {"all", "sel8", "vtxZ", "goodZvtx", "sameBunch", "timeRange", "itsLayers", "cent<80", "noCalib", "refOK(gap 0)"};
    for (int c = 0; c < NEvCut; ++c) {
      hEv->GetXaxis()->SetBinLabel(c + 1, evLab[c]);
    }
    auto* hCand = qa.get<TH1>(HIST("hCandQa")).get();
    hCand->GetXaxis()->SetBinLabel(1, "clean K0S");
    hCand->GetXaxis()->SetBinLabel(2, "clean #Lambda");
  }

  void declareMcEffHists()
  {
    std::vector<double> ptEff = {0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.2, 1.5, 1.8, 2.1, 2.4, 3.0, 4.0, 5.0, 7.0, 10.0, 12.0, 15.0};
    ptEff.front() = std::min(ptEff.front(), static_cast<double>(cfgTrk.cfgEffPtMin.value));
    ptEff.back() = std::max(ptEff.back(), static_cast<double>(cfgTrk.cfgEffPtMax.value));
    const AxisSpec centAx{{0., 10., 20., 30., 40., 50., 60., 70., 80.}, "centrality (%)"};
    const AxisSpec ptAx{ptEff, "p_{T} (GeV/c)"};
    const AxisSpec etaAx{16, -0.8, 0.8, "#eta"};
    const AxisSpec clsAx{NCls, 0., static_cast<double>(NCls * ClsWidth), "centrality (%)"};
    for (int s = 0; s < NEff; ++s) {
      effGen[s] = qa.add<TH3>(Form("eff/gen_%s", EffName[s]), ";centrality;p_{T};#eta", kTH3F, {centAx, ptAx, etaAx});
      for (int c = 0; c < NCat; ++c) {
        effReco[c][s] = qa.add<TH3>(Form("eff/%s_%s", CatName[c], EffName[s]), ";centrality;p_{T};#eta", kTH3F, {centAx, ptAx, etaAx});
      }
    }
    qa.add("eff/hTrackOrigin", ";p_{T} (GeV/c);origin (primary, secondary, other coll., no label)", kTH2F, {ptAx, {NOrigin, -0.5, static_cast<double>(NOrigin) - 0.5}});
    qa.add("eff/dcaXyProtonOrigin", ";p_{T};DCA_{xy} (cm);origin (0 primary, 1 weak decay, 2 material)", kTH3F, {{13, 0.2, 1.5}, {200, -1., 1.}, {3, -0.5, 2.5}});
    qa.add("eff/dcaXyAntiProtonOrigin", ";p_{T};DCA_{xy} (cm);origin (0 primary, 1 weak decay, 2 material)", kTH3F, {{13, 0.2, 1.5}, {200, -1., 1.}, {3, -0.5, 2.5}});
    qa.add("eff/itsOnlyTrueProton", ";p_{T}^{MC};p_{T}^{reco};n#sigma_{ITS}(p);n#sigma_{ITS}(K);n#sigma_{ITS}(p) at corrected p_{T};stage (all, quality, itsNCls, DCA)", kTHnSparseF,
           {{16, 0.1, 0.9}, {34, 0.05, 0.9}, {80, -10., 10.}, {80, -10., 10.}, {80, -10., 10.}, {4, -0.5, 3.5}});
    qa.add("eff/itsOnlyPtShiftPr", ";p_{T}^{reco} (GeV/c);p_{T}^{MC} - p_{T}^{reco} (GeV/c)", kTProfile, {{36, 0.1, 1.0}});
    qa.add("eff/itsOnlyDcaXyOrigin", ";hypothesis (#pi, K, p);p_{T};DCA_{xy} (cm);origin;charge (+, -)", kTHnSparseF,
           {{NHyp, -0.5, static_cast<double>(NHyp) - 0.5}, {16, 0.1, 0.9}, {200, -1., 1.}, {4, -0.5, 3.5}, {2, -0.5, 1.5}});
    if (cfgPid.cfgPidStudy) {
      const AxisSpec schAx{NSch, -0.5, static_cast<double>(NSch) - 0.5, "PID scheme (box, TPC+TOF 3#sigma, comb, box+ITS, comb+ITS, 2#sigma+ITS, 3#sigma, 3#sigma+ITS, nominal)"};
      const AxisSpec ptPidAx{pidStudyPtEdges(), "p_{T} (GeV/c)"};
      qa.add("pid/mc", ";scheme;hypothesis (#pi, K, p);p_{T};truth;centrality (%)", kTHnSparseF,
             {schAx, {NHyp, -0.5, static_cast<double>(NHyp) - 0.5}, ptPidAx, {NPidTruth, -0.5, static_cast<double>(NPidTruth) - 0.5}, clsAx});
      qa.add("pid/mcGen", ";species (#pi, K, p);p_{T};centrality (%)", kTH3F, {{NHyp, -0.5, static_cast<double>(NHyp) - 0.5}, ptPidAx, clsAx});
    }
  }

  /// name of a mean-pass histogram; the calibration list uses the same path with "/" replaced by "_"
  static std::string meanName(int level, int g, const std::string& what)
  {
    return std::string("Mean/") + LevelName[level] + "/gap" + std::to_string(g) + "/" + what;
  }
  static std::string calibKey(const std::string& path)
  {
    std::string k = path;
    std::replace(k.begin(), k.end(), '/', '_');
    return k;
  }

  void declareMeanHists(int level)
  {
    const AxisSpec centAx{NBin1, 0., static_cast<double>(NBin1), "centrality (%)"};
    const AxisSpec ptAx{NPt, 0., static_cast<double>(NPt), "p_{T} bin"};
    for (int g = 0; g < NGap; ++g) {
      MeanHists& m = meanHists[level][g];
      m.pt[SideA] = means.add<TProfile>(meanName(level, g, "ptA"), ";centrality (%);<[p_{T}]_{A}> (GeV/c)", kTProfile, {centAx});
      m.pt[SideB] = means.add<TProfile>(meanName(level, g, "ptB"), ";centrality (%);<[p_{T}]_{B}> (GeV/c)", kTProfile, {centAx});
      for (int sp = 0; sp < NSpecies; ++sp) {
        const std::string s = SpName[sp];
        m.n[SideA][sp] = means.add<TProfile2D>(meanName(level, g, s + "/nA"), ";centrality (%);p_{T} bin;<n_{A}(p_{T})>", kTProfile2D, {centAx, ptAx});
        m.n[SideB][sp] = means.add<TProfile2D>(meanName(level, g, s + "/nB"), ";centrality (%);p_{T} bin;<n_{B}(p_{T})>", kTProfile2D, {centAx, ptAx});
        m.ptOther[SideA][sp] = means.add<TProfile>(meanName(level, g, s + "/ptBGivenA"), ";centrality (%);<[p_{T}]_{B}> (species present in A)", kTProfile, {centAx});
        m.ptOther[SideB][sp] = means.add<TProfile>(meanName(level, g, s + "/ptAGivenB"), ";centrality (%);<[p_{T}]_{A}> (species present in B)", kTProfile, {centAx});
        m.kinShape[sp] = means.add<TProfile2D>(meanName(level, g, s + "/kinShape"), ";centrality (%);p_{T} bin;<n_{A+B}(p_{T})>", kTProfile2D, {centAx, ptAx});
        m.kinRescale[sp] = means.add<TProfile2D>(meanName(level, g, s + "/kinRescale"), ";centrality (%);p_{T} bin;<dn/d#epsilon>, p_{T} #rightarrow p_{T}(1+#epsilon)", kTProfile2D, {centAx, ptAx});
        m.kinBoost[sp] = means.add<TProfile2D>(meanName(level, g, s + "/kinBoost"), ";centrality (%);p_{T} bin;<dn/db>, p_{T} #rightarrow p_{T}+b m_{T}", kTProfile2D, {centAx, ptAx});
      }
      for (int p = 0; p < NPairs; ++p) {
        for (int o = 0; o < NOrders; ++o) {
          const auto sp = pairSpecies(p, o);
          if (o == OrderBA && sp[SideA] == sp[SideB]) {
            continue;
          }
          const std::string dir = std::string(SpName[Pairs[p][0]]) + "_" + SpName[Pairs[p][1]] + "/" + OrderName[o];
          const std::string evs = std::string(" (") + SpName[sp[SideA]] + " in A, " + SpName[sp[SideB]] + " in B)";
          m.pairN[o][p][SideA] = means.add<TProfile2D>(meanName(level, g, dir + "_nA"), (";centrality (%);p_{T} bin;<n_{A}(p_{T})> of " + std::string(SpName[sp[SideA]]) + evs).c_str(), kTProfile2D, {centAx, ptAx});
          m.pairN[o][p][SideB] = means.add<TProfile2D>(meanName(level, g, dir + "_nB"), (";centrality (%);p_{T} bin;<n_{B}(p_{T})> of " + std::string(SpName[sp[SideB]]) + evs).c_str(), kTProfile2D, {centAx, ptAx});
        }
      }
    }
  }

  void declareFlucHists(int level)
  {
    const AxisSpec clsAx{NCls, 0., static_cast<double>(NCls * ClsWidth), "centrality (%)"};
    const AxisSpec repAx{NRep, 0., static_cast<double>(NRep), "replica"};
    const AxisSpec ptAx{NPt, 0., static_cast<double>(NPt), "p_{T} bin"};
    const AxisSpec ptPairAx{NPt * NPt, 0., static_cast<double>(NPt * NPt), "p_{T} bin 1 #times 8 + p_{T} bin 2"};
    for (int g = 0; g < NGap; ++g) {
      const std::string dir = std::string(LevelName[level]) + "/gap" + std::to_string(g) + "/";
      FlucHists& f = flucHists[level][g];
      FlucHists& b = bootHists[level][g];
      f.ptAptB = fluc.add<TProfile>("Fluc/" + dir + "ptAptB", ";centrality (%);<#delta[p_{T}]_{A} #delta[p_{T}]_{B}>", kTProfile, {clsAx});
      b.ptAptB = boot.add<TProfile2D>("Bootstrap/" + dir + "ptAptB", ";replica;centrality (%);<#delta[p_{T}]_{A} #delta[p_{T}]_{B}>", kTProfile2D, {repAx, clsAx});
      for (int sp = 0; sp < NSpecies; ++sp) {
        const std::string s = dir + SpName[sp] + "/";
        f.n[SideA][sp] = fluc.add<TProfile2D>("Fluc/" + s + "nA", ";centrality (%);p_{T} bin;<n_{A}(p_{T})>", kTProfile2D, {clsAx, ptAx});
        f.n[SideB][sp] = fluc.add<TProfile2D>("Fluc/" + s + "nB", ";centrality (%);p_{T} bin;<n_{B}(p_{T})>", kTProfile2D, {clsAx, ptAx});
        f.covNPt[SideA][sp] = fluc.add<TProfile2D>("Fluc/" + s + "covNAPtB", ";centrality (%);p_{T} bin;<#deltan_{A}(p_{T}) #delta[p_{T}]_{B}>", kTProfile2D, {clsAx, ptAx});
        f.covNPt[SideB][sp] = fluc.add<TProfile2D>("Fluc/" + s + "covNBPtA", ";centrality (%);p_{T} bin;<#deltan_{B}(p_{T}) #delta[p_{T}]_{A}>", kTProfile2D, {clsAx, ptAx});
        b.n[SideA][sp] = boot.add<TProfile3D>("Bootstrap/" + s + "nA", ";replica;centrality (%);p_{T} bin", kTProfile3D, {repAx, clsAx, ptAx});
        b.n[SideB][sp] = boot.add<TProfile3D>("Bootstrap/" + s + "nB", ";replica;centrality (%);p_{T} bin", kTProfile3D, {repAx, clsAx, ptAx});
        b.covNPt[SideA][sp] = boot.add<TProfile3D>("Bootstrap/" + s + "covNAPtB", ";replica;centrality (%);p_{T} bin", kTProfile3D, {repAx, clsAx, ptAx});
        b.covNPt[SideB][sp] = boot.add<TProfile3D>("Bootstrap/" + s + "covNBPtA", ";replica;centrality (%);p_{T} bin", kTProfile3D, {repAx, clsAx, ptAx});
      }
      for (int p = 0; p < NPairs; ++p) {
        const int a = Pairs[p][0];
        const int c = Pairs[p][1];
        const std::string s = dir + SpName[a] + "_" + SpName[c] + "/";
        const std::string axes = std::string(";centrality (%);p_{T} bin of ") + SpName[a] + ";p_{T} bin of " + SpName[c];
        f.covAB[p] = fluc.add<TProfile3D>("Fluc/" + s + "covAB", (axes + " (" + SpName[a] + " in A, " + SpName[c] + " in B)").c_str(), kTProfile3D, {clsAx, ptAx, ptAx});
        b.covAB[p] = boot.add<TProfile3D>("Bootstrap/" + s + "covAB", ";replica;centrality (%);p_{T} bin 1 #times 8 + p_{T} bin 2", kTProfile3D, {repAx, clsAx, ptPairAx});
        if (a != c) {
          f.covBA[p] = fluc.add<TProfile3D>("Fluc/" + s + "covBA", (axes + " (" + SpName[a] + " in B, " + SpName[c] + " in A)").c_str(), kTProfile3D, {clsAx, ptAx, ptAx});
          b.covBA[p] = boot.add<TProfile3D>("Bootstrap/" + s + "covBA", ";replica;centrality (%);p_{T} bin 1 #times 8 + p_{T} bin 2", kTProfile3D, {repAx, clsAx, ptPairAx});
        }
      }
    }
  }

  void declareBeforeSelectionHists()
  {
    histos.add("BeforeEventSelection/vertexZ", "Vertex Z;z_{vtx} (cm);Number of collisions", kTH1F, {{200, -20., 20.}});
    histos.add("BeforeEventSelection/centrality", "Centrality;Centrality (%);Number of collisions", kTH1F, {{101, -0.5, 100.5}});
    histos.add("BeforeEventSelection/tracksize", "Track multiplicity;N_{tracks};Number of collisions", kTH1F, {{4000, 0., 4000.}});
    histos.add("BeforeEventSelection/vertexZ_tracksize", "Vertex Z vs multiplicity;z_{vtx} (cm);N_{tracks}", kTH2F, {{200, -20., 20.}, {4000, 0., 4000.}});
    histos.add("BeforeSelection/vertexZ", "Vertex Z after event selection;z_{vtx} (cm);Number of collisions", kTH1F, {{200, -20., 20.}});
    histos.add("BeforeSelection/eta", "eta", kTH1F, {{100, -2., 2.}});
    histos.add("BeforeSelection/pt", "Transverse momentum;p_{T} (GeV/c);Number of tracks", kTH1F, {{200, 0., 20.}});
    histos.add("BeforeSelection/phi", "Azimuthal angle;#varphi (rad);Number of tracks", kTH1F, {{100, 0., 6.283185}});
    histos.add("BeforeSelection/centrality", "Centrality;Centrality (%);Number of collisions", kTH1F, {{101, -0.5, 100.5}});
    histos.add("BeforeSelection/tracksize", "tracksize;tracksize;entries", kTH1F, {{4000, 0., 4000.}});
    histos.add("BeforeSelection/multNtrackPV", "Ntrackpv;Ntrackpv;entries", kTH1F, {{4000, 0., 4000.}});
    histos.add("BeforeSelection/tracksize_PVtracks", "PV tracks vs tracksize; NtrackPV;tracksize", kTH2F, {{4000, 0., 4000.}, {4000, 0., 4000.}});
    histos.add("BeforeSelection/tracksize_centrality", "N_{tracks} vs centrality;Centrality (%);N_{tracks}", kTH2F, {{101, -0.5, 100.5}, {4000, 0., 4000.}});
    histos.add("AfterSelection/tracksize", "tracksize;tracksize;entries", kTH1F, {{4000, 0., 4000.}});
    histos.add("AfterSelection/multNtrackPV", "Ntrackpv;Ntrackpv;entries", kTH1F, {{4000, 0., 4000.}});
    histos.add("AfterSelection/tracksize_PVtracks", "PV tracks vs tracksize; NtrackPV;tracksize", kTH2F, {{4000, 0., 4000.}, {4000, 0., 4000.}});
    histos.add("AfterSelection/tracksize_centrality", "N_{tracks} vs centrality;Centrality (%);N_{tracks}", kTH2F, {{101, -0.5, 100.5}, {4000, 0., 4000.}});
    histos.add("AfterSelection/pt", "Transverse momentum;p_{T} (GeV/c);Number of tracks", kTH1F, {{200, 0., 20.}});
    histos.add("AfterSelection/phi", "Azimuthal angle;#varphi (rad);Number of tracks", kTH1F, {{100, 0., 6.283185}});
    histos.add("AfterSelection/eta", "eta", kTH1F, {{100, -2., 2.}});
    histos.add("tracktime", "tracktime", kTH1F, {{200, -50., 50.}});
    for (const auto& stage : {"BeforeSelection", "AfterSelection"}) {
      const std::string d = stage;
      histos.add(d + "/tpcsignal", "tpcsignal", kTH1F, {{200, 0., 10.}});
      histos.add(d + "/tpcSignalVsP", "TPC signal vs momentum;p (GeV/c);TPC dE/dx", kTH2F, {{200, 0., 10.}, {200, 0., 1000.}});
      histos.add(d + "/betaVsP", "TOF #beta vs momentum;p (GeV/c);#beta", kTH2F, {{200, 0., 5.}, {200, 0., 1.2}});
      histos.add(d + "/nSigmaVsPitpc", "nsigmaPitpc;p (GeV/c);nsigmaPi", kTH2F, {{200, 0., 5.}, {200, -10, 10.}});
      histos.add(d + "/nSigmaVsPrtpc", "nsigmaPrtpc;p (GeV/c);nsigmaPr", kTH2F, {{200, 0., 5.}, {200, -10, 10.}});
      histos.add(d + "/nSigmaVsKatpc", "nsigmaKatpc;p (GeV/c);nsigmaKa", kTH2F, {{200, 0., 5.}, {200, -10, 10.}});
      histos.add(d + "/nSigmaVsKatof", "nsigmaKatof;p (GeV/c);nsigmaKa", kTH2F, {{200, 0., 5.}, {200, -10, 10.}});
      histos.add(d + "/nSigmaVsPitof", "nsigmaPitof;p (GeV/c);nsigmaPi", kTH2F, {{200, 0., 5.}, {200, -10, 10.}});
      histos.add(d + "/nSigmaVsPrtof", "nsigmaPrtof;p (GeV/c);nsigmaPr", kTH2F, {{200, 0., 5.}, {200, -10, 10.}});
      histos.add(d + "/nSigmatofvstpcPi", "nSigmatofvstpcPi; nSigmatpc;nSigmatof", kTH2F, {{500, -10., 10.}, {200, -10, 10.}});
      histos.add(d + "/nSigmatofvstpcKa", "nSigmatofvstpcKa; nSigmatpc;nSigmatof", kTH2F, {{500, -10., 10.}, {200, -10, 10.}});
      histos.add(d + "/nSigmatofvstpcPr", "nSigmatofvstpcPr; nSigmatpc;nSigmatof", kTH2F, {{500, -10., 10.}, {200, -10, 10.}});
    }
    histos.add("ptPi", "Pions;p_{T} (GeV/c); entries", kTH1F, {{100, 0., 10.}});
    histos.add("etaPi", "Pions;#eta;Counts", kTH1F, {{100, -1., 1.}});
    histos.add("phiPi", "Pions;#varphi (rad);entries", kTH1F, {{100, 0., 6.2832}});
    histos.add("ptKa", "Kaons;p_{T} (GeV/c);entries", kTH1F, {{100, 0., 10.}});
    histos.add("etaKa", "Kaons;#eta;Counts", kTH1F, {{100, -1., 1.}});
    histos.add("phiKa", "Kaons;#varphi (rad);entries", kTH1F, {{100, 0., 6.2832}});
    histos.add("ptPr", "Protons;p_{T} (GeV/c);entries", kTH1F, {{100, 0., 10.}});
    histos.add("etaPr", "Protons;#eta;entries", kTH1F, {{100, -1., 1.}});
    histos.add("phiPr", "Protons;#varphi (rad);entries", kTH1F, {{100, 0., 6.2832}});
    histos.add("centPi", "Pions;Centrality (%);entries", kTH1F, {{90, 0., 90.}});
    histos.add("centKa", "Kaons;Centrality (%);entries", kTH1F, {{90, 0., 90.}});
    histos.add("centPr", "Protons;Centrality (%);entries", kTH1F, {{90, 0., 90.}});
    histos.add("NtracksPV_MeanpT", "Mean p_{T} vs NtracksPV;N_{tracks,PV};[p_{T}] (GeV/c)", kTH2F, {{400, 0., 4000.}, {100, 0., 2.}});
  }

  // ===========================================================================
  // Calibration loading
  // ===========================================================================
  /// the calibration TList: from the local file cfgLocalCalibFile ("calib" or "calibMC"), else from CCDB
  TList* fetchCalib(const std::string& path, int64_t now)
  {
    if (cfgLocalCalibFile.value.empty()) {
      return ccdb->getForTimeStamp<TList>(path, now);
    }
    std::unique_ptr<TFile> f(TFile::Open(cfgLocalCalibFile.value.c_str(), "READ"));
    if (!f || f->IsZombie()) {
      LOGF(warning, "radialFlowSpeciesCov: cannot open the local calibration file %s", cfgLocalCalibFile.value);
      return nullptr;
    }
    auto* l = dynamic_cast<TList*>(f->Get(path == cfgCalibPathMc.value ? "calibMC" : "calib"));
    if (l) {
      l->SetOwner(true);
      for (const auto& o : *l) {
        if (auto* h = dynamic_cast<TH1*>(o)) {
          h->SetDirectory(nullptr);
        }
      }
    }
    return l;
  }

  /// mean pass of the levels 0..maxLevel (needed by the fluctuation pass) and the efficiency and fake maps (cfgEff)
  void loadCalib(const std::string& path, int maxLevel, int64_t now)
  {
    TList* l = fetchCalib(path, now);
    if (!l) {
      LOGF(warning, "radialFlowSpeciesCov: no calibration list at %s; the fluctuation pass skips all events (cut-flow bin noCalib)", path);
      return;
    }
    bool ok = true;
    auto find = [&](const std::string& name) {
      TObject* o = l->FindObject(calibKey(name).c_str());
      if (!o) {
        LOGF(warning, "radialFlowSpeciesCov: %s missing in the calibration list", calibKey(name));
        ok = false;
      }
      return o;
    };
    for (int level = 0; level <= maxLevel; ++level) {
      for (int g = 0; g < NGap; ++g) {
        MeanCalib& mc = meanCalib[level][g];
        mc.pt[SideA] = dynamic_cast<TProfile*>(find(meanName(level, g, "ptA")));
        mc.pt[SideB] = dynamic_cast<TProfile*>(find(meanName(level, g, "ptB")));
        for (int sp = 0; sp < NSpecies; ++sp) {
          const std::string s = SpName[sp];
          mc.n[SideA][sp] = dynamic_cast<TProfile2D*>(find(meanName(level, g, s + "/nA")));
          mc.n[SideB][sp] = dynamic_cast<TProfile2D*>(find(meanName(level, g, s + "/nB")));
          mc.ptOther[SideA][sp] = dynamic_cast<TProfile*>(find(meanName(level, g, s + "/ptBGivenA")));
          mc.ptOther[SideB][sp] = dynamic_cast<TProfile*>(find(meanName(level, g, s + "/ptAGivenB")));
        }
        for (int p = 0; p < NPairs; ++p) {
          for (int o = 0; o < NOrders; ++o) {
            if (o == OrderBA && Pairs[p][0] == Pairs[p][1]) {
              continue;
            }
            const std::string dir = std::string(SpName[Pairs[p][0]]) + "_" + SpName[Pairs[p][1]] + "/" + OrderName[o];
            mc.pairN[o][p][SideA] = dynamic_cast<TProfile2D*>(find(meanName(level, g, dir + "_nA")));
            mc.pairN[o][p][SideB] = dynamic_cast<TProfile2D*>(find(meanName(level, g, dir + "_nB")));
          }
        }
      }
    }
    loadEffMaps(l);
    calibLoaded = ok;
  }

  void loadEffMaps(TList* l)
  {
    if (!cfgEff) {
      return;
    }
    for (int s = 0; s < NEff; ++s) {
      effMap[s] = dynamic_cast<TH3*>(l->FindObject(Form("hEff_%s", EffName[s])));
      fakeMap[s] = dynamic_cast<TH3*>(l->FindObject(Form("hFake_%s", EffName[s])));
      if (!effMap[s]) {
        LOGF(warning, "radialFlowSpeciesCov: efficiency map hEff_%s missing; such particles are skipped", EffName[s]);
      }
      if (!fakeMap[s]) {
        LOGF(warning, "radialFlowSpeciesCov: fake map hFake_%s missing; weights use the efficiency only", EffName[s]);
      }
    }
  }

  /// pT-shift map of the ITS-only protons; without it no ITS-only proton is identified
  void loadItsPtShift(const std::string& path, int64_t now)
  {
    TList* l = fetchCalib(path, now);
    auto* p = l ? dynamic_cast<TProfile*>(l->FindObject("hItsOnlyPtShift_proton")) : nullptr;
    if (!p) {
      LOGF(warning, "radialFlowSpeciesCov: no hItsOnlyPtShift_proton at %s; ITS-only protons are not identified", path);
      return;
    }
    itsPtShiftPr = dynamic_cast<TProfile*>(p->Clone("itsPtShiftPr"));
    itsPtShiftPr->SetDirectory(nullptr);
  }

  /// recentring maps (cfgPidRec 1: pidRecMu1_ / pidRecSig1_<det>_<hyp>_<var|all> TH1; 2: pidRecMu_ / pidRecSig_<det>_<hyp> THnF)
  void loadPidRec(int64_t now)
  {
    const std::string& path = cfgPid.cfgPidRecFile.value;
    TList* l = nullptr;
    if (path.ends_with(".root")) {
      std::unique_ptr<TFile> f(TFile::Open(path.c_str(), "READ"));
      l = f && !f->IsZombie() ? dynamic_cast<TList*>(f->Get("pidRec")) : nullptr;
      if (l) {
        l->SetOwner(true);
        for (const auto& o : *l) {
          if (auto* h = dynamic_cast<TH1*>(o)) {
            h->SetDirectory(nullptr);
          }
        }
      }
    } else {
      l = ccdb->getForTimeStamp<TList>(path, now);
    }
    if (!l) {
      LOGF(fatal, "radialFlowSpeciesCov: cfgPidRec = %d but no TList 'pidRec' at %s", cfgPid.cfgPidRec.value, path);
      return;
    }
    for (int d = 0; d < NDet; ++d) {
      for (int h = 0; h < NHyp; ++h) {
        const std::string tag = std::string(RecDetName[d]) + "_" + RecHypName[h];
        if (cfgPid.cfgPidRec.value == PidRecMultiDim) {
          pidRecMu[d][h] = dynamic_cast<THnF*>(l->FindObject(("pidRecMu_" + tag).c_str()));
          pidRecSig[d][h] = dynamic_cast<THnF*>(l->FindObject(("pidRecSig_" + tag).c_str()));
          if (!pidRecMu[d][h] || !pidRecSig[d][h]) {
            LOGF(fatal, "radialFlowSpeciesCov: recentring map %s missing", tag);
          }
          continue;
        }
        for (int k = 0; k <= NRecVar; ++k) {
          const std::string tagV = tag + "_" + (k < NRecVar ? RecVarName[k] : "all");
          pidRecMu1[d][h][k] = dynamic_cast<TH1*>(l->FindObject(("pidRecMu1_" + tagV).c_str()));
          pidRecSig1[d][h][k] = dynamic_cast<TH1*>(l->FindObject(("pidRecSig1_" + tagV).c_str()));
          if (!pidRecMu1[d][h][k] || !pidRecSig1[d][h][k]) {
            LOGF(fatal, "radialFlowSpeciesCov: factorised recentring map %s missing", tagV);
          }
        }
      }
    }
  }

  void init(InitContext&)
  {
    ccdb->setURL(cfgCCDBurl.value);
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    ccdb->setFatalWhenNull(false);
    const int64_t now = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
    ccdb->setCreatedNotAfter(now);
    if (doprocessMcEff || doprocessMcMean || doprocessMcFluc) {
      o2::aod::ITSResponse::setMCDefaultParameters(); // ITS cluster-size response of the MC
    }

    declareQaHists();
    if (doprocessBeforeSelection) {
      declareBeforeSelectionHists();
    }
    if (doprocessMcEff) {
      declareMcEffHists();
    }
    if (doprocessDataMean || doprocessMcMean) {
      declareMeanHists(LevelReco);
      if (doprocessMcMean) {
        declareMeanHists(LevelGen);
      }
    }
    if (doprocessDataFluc || doprocessMcFluc) {
      declareFlucHists(LevelReco);
      if (doprocessMcFluc) {
        declareFlucHists(LevelGen);
      }
    }

    // calibration: the mean pass for the fluctuation pass; the efficiency maps for every pass with cfgEff
    const std::string& calibPath = doprocessMcFluc || doprocessMcMean ? cfgCalibPathMc.value : cfgCalibPath.value;
    if (doprocessDataFluc || doprocessMcFluc) {
      loadCalib(calibPath, doprocessMcFluc ? LevelGen : LevelReco, now);
    } else if (cfgEff) {
      TList* l = fetchCalib(calibPath, now);
      if (l) {
        loadEffMaps(l);
      }
    }
    if (cfgPid.cfgPidRec.value != PidRecOff) {
      loadPidRec(now);
    }
    if (cfgPid.cfgItsOnlyPtMax.value.size() >= static_cast<size_t>(NHyp) && cfgPid.cfgItsOnlyPtMax.value[HypPr] > 0.f) {
      loadItsPtShift(calibPath, now);
    }
  }

  // ===========================================================================
  // MC helpers
  // ===========================================================================
  /// the reco collision with the most PV contributors; the other reco collisions of a split vertex are skipped,
  /// so that the generator level of an MC collision enters once
  template <typename R>
  int64_t bestRecoCollision(const R& recoCols, float mcVz)
  {
    int64_t best = -1;
    int maxContrib = -1;
    int nReco = 0;
    for (const auto& rc : recoCols) {
      ++nReco;
      if (rc.numContrib() > maxContrib) {
        maxContrib = rc.numContrib();
        best = rc.globalIndex();
      }
    }
    for (const auto& rc : recoCols) {
      const int type = nReco == 1 ? VtxSingle : (rc.globalIndex() == best ? VtxSplitBest : VtxSplitOther);
      qa.fill(HIST("hVtxSplit"), rc.posZ() - mcVz, type);
    }
    return best;
  }

  /// generator level of the efficiency maps, cfgEffPtMin <= pT < cfgEffPtMax
  template <typename TParts>
  void fillGenEff(const TParts& parts, float cent)
  {
    for (const auto& p : parts) {
      if (!p.isPhysicalPrimary() || std::abs(p.eta()) >= cfgTrk.cfgCutEta) {
        continue;
      }
      const float pt = p.pt();
      if (pt < cfgTrk.cfgEffPtMin || pt >= cfgTrk.cfgEffPtMax) {
        continue;
      }
      const auto* info = pdg->GetParticle(p.pdgCode());
      if (info && std::abs(info->Charge()) > 0.) {
        effGen[EffBulk]->Fill(cent, pt, p.eta());
      }
      const int s = effSpeciesOfPdg(std::abs(p.pdgCode()));
      if (s >= 0) {
        effGen[s]->Fill(cent, pt, p.eta());
      }
    }
  }

  /// one selected track in the reco categories of map s (matched true primaries at MC kinematics)
  template <typename T, typename C>
  void fillRecoCats(const T& trk, const C& col, int s, float cent, float pt, float eta, bool trueSpecies)
  {
    effReco[CatRecoAll][s]->Fill(cent, pt, eta);
    const int origin = labelOrigin(trk, col);
    if (origin == OriginPrimary && trueSpecies) {
      effReco[CatRecoPrim][s]->Fill(cent, trk.mcParticle().pt(), trk.mcParticle().eta());
    } else if (origin == OriginPrimary) {
      effReco[CatRecoMisId][s]->Fill(cent, pt, eta);
    } else if (origin == OriginSecondary) {
      effReco[CatRecoSec][s]->Fill(cent, pt, eta);
    } else if (origin == OriginOtherColl) {
      effReco[CatRecoOtherColl][s]->Fill(cent, pt, eta);
    } else {
      effReco[CatRecoNoLabel][s]->Fill(cent, pt, eta);
    }
  }

  /// PID scheme study, MC: truth of the identified track for every scheme
  template <typename T, typename C>
  void fillPidStudyMc(const T& trk, const C& col, float cent)
  {
    const std::array<int, NHyp> hypPdg = {PDG_t::kPiPlus, PDG_t::kKPlus, PDG_t::kProton};
    for (int s = 0; s < NSch; ++s) {
      const int h = identifyScheme(trk, s);
      if (h < 0) {
        continue;
      }
      int truth = TruthWrong;
      const int origin = labelOrigin(trk, col);
      if ((origin == OriginPrimary || origin == OriginSecondary) && std::abs(trk.mcParticle().pdgCode()) == hypPdg[h]) {
        truth = origin == OriginPrimary ? TruthPrim : (trk.mcParticle().getProcess() == ProcDecay ? TruthWeakDecay : TruthMaterial);
      }
      qa.fill(HIST("pid/mc"), s, h, trk.pt(), truth, cent);
      if (s == SchNom3) {
        qa.fill(HIST("pid/itsNSig"), h, trk.pt(), nSigIts(trk)[h], truth, cent);
      }
    }
  }

  void fillPidStudyMcGen(aod::McParticles const& mcParticles, float cent)
  {
    for (const auto& p : mcParticles) {
      if (!p.isPhysicalPrimary() || std::abs(p.eta()) >= cfgTrk.cfgCutEta) {
        continue;
      }
      const int hyp = hypOfPdg(std::abs(p.pdgCode()));
      if (hyp >= 0) {
        qa.fill(HIST("pid/mcGen"), hyp, p.pt(), cent);
      }
    }
  }

  /// ITS-only true primary protons: selection stage, n sigma_ITS and pT shift (for the ITS-only identification)
  template <typename T>
  void fillItsOnlyTruthQa(const T& trk)
  {
    if (trk.hasTPC() || !trk.has_mcParticle() || !trk.mcParticle().isPhysicalPrimary() || std::abs(trk.mcParticle().pdgCode()) != PDG_t::kProton ||
        std::abs(trk.eta()) >= cfgTrk.cfgCutEta) {
      return;
    }
    int stage = ItsStageAll;
    if (trk.isQualityTrackITS()) {
      stage = ItsStageQuality;
      if (trk.itsNCls() >= cfgPid.cfgItsOnlyNCls) {
        stage = ItsStageNCls;
        if (std::abs(trk.dcaZ()) < cfgTrk.cfgDcaZMax && std::abs(trk.dcaXY()) < dcaXyMax(trk.pt())) {
          stage = ItsStageDca;
        }
      }
    }
    const auto its = nSigIts(trk);
    const auto itsCorr = nSigItsOnly(trk);
    qa.fill(HIST("eff/itsOnlyTrueProton"), trk.mcParticle().pt(), trk.pt(), its[HypPr], its[HypKa], itsCorr[HypPr], stage);
    if (stage >= ItsStageNCls) {
      qa.fill(HIST("eff/itsOnlyPtShiftPr"), trk.pt(), trk.mcParticle().pt() - trk.pt());
    }
  }

  /// efficiency and purity of one reconstructed track (bulk and identified hadrons, to cfgEffPtMax), DCA templates
  template <typename T, typename C>
  void fillMcEffTrack(const T& trk, const C& col, float cent)
  {
    const bool hasTpc = trk.hasTPC();
    float pt = trk.pt();
    int hyp = -1;
    if (hasTpc) {
      if (!isTrackSelected(trk, cfgTrk.cfgEffPtMin, cfgTrk.cfgEffPtMax)) {
        return;
      }
      hyp = selectHadron(trk);
    } else {
      if (!isItsOnlySelected(trk)) {
        return;
      }
      hyp = identifyItsOnly(trk, pt, cfgTrk.cfgEffPtMin);
    }
    const float eta = trk.eta();
    const bool passDca = std::abs(trk.dcaXY()) < dcaXyMax(pt);
    const int pdgAbs = trk.has_mcParticle() ? std::abs(trk.mcParticle().pdgCode()) : 0;
    const bool trueHadron = hyp >= 0 && effSpeciesOfPdg(pdgAbs) == HypEff[hyp];

    // ITS-only identified hadrons: DCA origin templates and efficiency / purity
    if (!hasTpc) {
      if (hyp < 0) {
        return;
      }
      const int origin = labelOrigin(trk, col);
      int o = 3; // 0 primary, 1 weak decay, 2 material, 3 other species or no label
      if ((origin == OriginPrimary || origin == OriginSecondary) && trueHadron) {
        o = origin == OriginPrimary ? 0 : (trk.mcParticle().getProcess() == ProcDecay ? 1 : 2);
      }
      qa.fill(HIST("eff/itsOnlyDcaXyOrigin"), hyp, pt, trk.dcaXY(), o, trk.sign() > 0 ? 0 : 1);
      if (passDca) {
        fillRecoCats(trk, col, HypEff[hyp], cent, pt, eta, trueHadron);
      }
      return;
    }

    // global tracks: proton DCA origin templates (before the DCA cut)
    if (hyp == HypPr && pdgAbs == PDG_t::kProton && pt < DcaTemplPtMax) {
      const auto mcp = trk.mcParticle();
      const int origin = mcp.isPhysicalPrimary() ? 0 : (mcp.getProcess() == ProcDecay ? 1 : 2);
      if (trk.sign() > 0) {
        qa.fill(HIST("eff/dcaXyProtonOrigin"), pt, trk.dcaXY(), origin);
      } else {
        qa.fill(HIST("eff/dcaXyAntiProtonOrigin"), pt, trk.dcaXY(), origin);
      }
    }
    if (!passDca) {
      return;
    }
    if (cfgPid.cfgPidStudy) {
      fillPidStudyMc(trk, col, cent);
    }
    qa.fill(HIST("eff/hTrackOrigin"), pt, labelOrigin(trk, col));
    fillRecoCats(trk, col, EffBulk, cent, pt, eta, true); // every charged primary is a true bulk particle
    if (pdgAbs == PDG_t::kKPlus && labelOrigin(trk, col) == OriginPrimary) {
      const auto tof = nSigTof(trk);
      qa.fill(HIST("hPid2D"), 3, HypKa, pt, trk.hasTOF() ? tof[HypKa] : -999.f, trk.tpcSignal(), cent);
    }
    if (hyp >= 0) {
      fillRecoCats(trk, col, HypEff[hyp], cent, pt, eta, trueHadron);
    }
  }

  void fillPresenceQa(const EventSpectra& ev)
  {
    for (int sp = 0; sp < NSpecies; ++sp) {
      for (int side = 0; side < NSides; ++side) {
        if (ev.present[0][side][sp]) {
          qa.fill(HIST("hNsp"), sp);
        } else if (ev.count[0][side][sp] == 1.) {
          qa.fill(HIST("hNspOne"), sp);
        }
      }
    }
  }

  // ===========================================================================
  // Process functions
  // ===========================================================================
  // ---- DATA: mean pass ----
  void processDataMean(CollsSel::iterator const& col, aod::BCsWithTimestamps const&, TracksFull const& tracks)
  {
    const int bin1 = isEventSelected(col, false);
    if (bin1 < 0) {
      return;
    }
    setPidEvent(col);
    EventSpectra ev;
    fillRecoSpectra(col, bin1, tracks, ev, false);
    fillMeanHists(LevelReco, ev, bin1);
  }
  PROCESS_SWITCH(RadialFlowSpeciesCov, processDataMean, "DATA: mean pass", cfgRunDataMean);

  // ---- DATA: fluctuation pass ----
  void processDataFluc(CollsSel::iterator const& col, aod::BCsWithTimestamps const&, TracksFull const& tracks)
  {
    const int bin1 = isEventSelected(col, false);
    if (bin1 < 0) {
      return;
    }
    if (!calibLoaded) {
      qa.fill(HIST("hEvCutFlow"), EvNoCalib);
      return;
    }
    setPidEvent(col);
    EventSpectra ev;
    fillRecoSpectra(col, bin1, tracks, ev, false);
    fillPresenceQa(ev);
    if (ev.refOK[0]) {
      qa.fill(HIST("hEvCutFlow"), EvRefOK);
    }
    fillFlucHists(LevelReco, ev, bin1, eventSeed(col));
  }
  PROCESS_SWITCH(RadialFlowSpeciesCov, processDataFluc, "DATA: fluctuation pass", cfgRunDataFluc);

  // ---- MC passes: one MC collision with its reco collisions; only the reco collision with the most PV
  //      contributors is used, its event selection and centrality apply to the generator level as well ----
  void processMcEff(aod::McCollisions::iterator const& mcCol, McRecoColls const& recoCols, aod::BCsWithTimestamps const&,
                    TracksMc const& allTracks, aod::McParticles const& mcParticles)
  {
    const int64_t best = bestRecoCollision(recoCols, mcCol.posZ());
    for (const auto& col : recoCols) {
      if (col.globalIndex() != best) {
        continue;
      }
      const int bin1 = isEventSelected(col, false);
      if (bin1 < 0) {
        return;
      }
      setPidEvent(col);
      const float cent = static_cast<float>(bin1) + 0.5f;
      fillGenEff(mcParticles, cent);
      if (cfgPid.cfgPidStudy) {
        fillPidStudyMcGen(mcParticles, cent);
      }
      const auto tracks = allTracks.sliceBy(tracksPerColl, col.globalIndex());
      for (const auto& trk : tracks) {
        fillItsOnlyTruthQa(trk);
        fillMcEffTrack(trk, col, cent);
      }
    }
  }
  PROCESS_SWITCH(RadialFlowSpeciesCov, processMcEff, "MC: efficiency and purity maps, DCA and PID templates", cfgRunMcEff);

  void processMcMean(aod::McCollisions::iterator const& mcCol, McRecoColls const& recoCols, aod::BCsWithTimestamps const&,
                     TracksMc const& allTracks, aod::McParticles const& mcParticles)
  {
    const int64_t best = bestRecoCollision(recoCols, mcCol.posZ());
    for (const auto& col : recoCols) {
      if (col.globalIndex() != best) {
        continue;
      }
      const int bin1 = isEventSelected(col, false);
      if (bin1 < 0) {
        return;
      }
      setPidEvent(col);
      const auto tracks = allTracks.sliceBy(tracksPerColl, col.globalIndex());
      EventSpectra reco;
      fillRecoSpectra(col, bin1, tracks, reco, false);
      fillMeanHists(LevelReco, reco, bin1);
      EventSpectra gen;
      fillGenSpectra(mcParticles, gen);
      fillMeanHists(LevelGen, gen, bin1);
    }
  }
  PROCESS_SWITCH(RadialFlowSpeciesCov, processMcMean, "MC: mean pass (reco and generator level)", cfgRunMcMean);

  void processMcFluc(aod::McCollisions::iterator const& mcCol, McRecoColls const& recoCols, aod::BCsWithTimestamps const&,
                     TracksMc const& allTracks, aod::McParticles const& mcParticles)
  {
    const int64_t best = bestRecoCollision(recoCols, mcCol.posZ());
    for (const auto& col : recoCols) {
      if (col.globalIndex() != best) {
        continue;
      }
      const int bin1 = isEventSelected(col, false);
      if (bin1 < 0) {
        return;
      }
      if (!calibLoaded) {
        qa.fill(HIST("hEvCutFlow"), EvNoCalib);
        return;
      }
      setPidEvent(col);
      const uint64_t seed = eventSeed(col); // the same replica weights at both levels
      const auto tracks = allTracks.sliceBy(tracksPerColl, col.globalIndex());
      EventSpectra reco;
      fillRecoSpectra(col, bin1, tracks, reco, false);
      fillFlucHists(LevelReco, reco, bin1, seed);
      EventSpectra gen;
      fillGenSpectra(mcParticles, gen);
      fillFlucHists(LevelGen, gen, bin1, seed);
    }
  }
  PROCESS_SWITCH(RadialFlowSpeciesCov, processMcFluc, "MC: fluctuation pass (reco and generator level)", cfgRunMcFluc);

  // ---- QA: event and track QA, 2D PID templates, PID scheme study and calibration samples (data and MC) ----
  void processCutQA(CollsSel::iterator const& col, aod::BCsWithTimestamps const&, TracksFull const& tracks, aod::V0Datas const& v0s)
  {
    const int bin1 = isEventSelected(col, true);
    if (bin1 < 0) {
      return;
    }
    setPidEvent(col);
    qa.fill(HIST("hCent"), getCentrality(col));
    qa.fill(HIST("hVtxZ"), col.posZ());
    qa.fill(HIST("hOccupancy"), col.trackOccupancyInTimeRange());
    EventSpectra ev;
    fillRecoSpectra(col, bin1, tracks, ev, true);
    fillPresenceQa(ev);
    for (const auto& v0 : v0s) {
      fillCleanV0Daughters<TracksFull>(v0, col, static_cast<float>(bin1) + 0.5f);
    }
  }
  PROCESS_SWITCH(RadialFlowSpeciesCov, processCutQA, "Event, track and PID QA, PID scheme study and calibration samples", true);

  // ---- QA before the event selection, after the event selection and after the track selection ----
  template <int Stage, typename T>
  void fillPidQa(const T& track)
  {
    static constexpr std::array<std::string_view, 2> Dir = {"BeforeSelection/", "AfterSelection/"};
    const float p = track.p();
    if (track.hasTPC()) {
      histos.fill(HIST(Dir[Stage]) + HIST("tpcsignal"), track.tpcSignal());
      histos.fill(HIST(Dir[Stage]) + HIST("tpcSignalVsP"), p, track.tpcSignal());
      histos.fill(HIST(Dir[Stage]) + HIST("nSigmaVsPitpc"), p, track.tpcNSigmaPi());
      histos.fill(HIST(Dir[Stage]) + HIST("nSigmaVsKatpc"), p, track.tpcNSigmaKa());
      histos.fill(HIST(Dir[Stage]) + HIST("nSigmaVsPrtpc"), p, track.tpcNSigmaPr());
    }
    if (track.hasTOF()) {
      histos.fill(HIST(Dir[Stage]) + HIST("betaVsP"), p, track.beta());
      histos.fill(HIST(Dir[Stage]) + HIST("nSigmaVsPitof"), p, track.tofNSigmaPi());
      histos.fill(HIST(Dir[Stage]) + HIST("nSigmaVsKatof"), p, track.tofNSigmaKa());
      histos.fill(HIST(Dir[Stage]) + HIST("nSigmaVsPrtof"), p, track.tofNSigmaPr());
      if (track.hasTPC()) {
        histos.fill(HIST(Dir[Stage]) + HIST("nSigmatofvstpcPi"), track.tofNSigmaPi(), track.tpcNSigmaPi());
        histos.fill(HIST(Dir[Stage]) + HIST("nSigmatofvstpcKa"), track.tofNSigmaKa(), track.tpcNSigmaKa());
        histos.fill(HIST(Dir[Stage]) + HIST("nSigmatofvstpcPr"), track.tofNSigmaPr(), track.tpcNSigmaPr());
      }
    }
  }

  void processBeforeSelection(Colls::iterator const& coll, TracksQa const& tracks)
  {
    const float cent = getCentrality(coll);
    histos.fill(HIST("BeforeEventSelection/vertexZ"), coll.posZ());
    histos.fill(HIST("BeforeEventSelection/centrality"), cent);
    histos.fill(HIST("BeforeEventSelection/tracksize"), tracks.size());
    histos.fill(HIST("BeforeEventSelection/vertexZ_tracksize"), coll.posZ(), tracks.size());
    if (isEventSelected(coll, false) < 0) {
      return;
    }
    setPidEvent(coll);
    histos.fill(HIST("BeforeSelection/vertexZ"), coll.posZ());
    histos.fill(HIST("BeforeSelection/centrality"), cent);
    histos.fill(HIST("BeforeSelection/tracksize"), tracks.size());
    histos.fill(HIST("BeforeSelection/multNtrackPV"), coll.multNTracksPV());
    histos.fill(HIST("BeforeSelection/tracksize_PVtracks"), coll.multNTracksPV(), tracks.size());
    histos.fill(HIST("BeforeSelection/tracksize_centrality"), cent, tracks.size());
    int nSel = 0;
    double sumPt = 0.;
    for (const auto& track : tracks) {
      histos.fill(HIST("BeforeSelection/eta"), track.eta());
      histos.fill(HIST("BeforeSelection/pt"), track.pt());
      histos.fill(HIST("BeforeSelection/phi"), track.phi());
      fillPidQa<0>(track);
      if (!isTrackSelected(track) || std::abs(track.dcaXY()) >= dcaXyMax(track.pt())) {
        continue;
      }
      ++nSel;
      sumPt += track.pt();
      histos.fill(HIST("tracktime"), track.trackTime());
      histos.fill(HIST("AfterSelection/eta"), track.eta());
      histos.fill(HIST("AfterSelection/pt"), track.pt());
      histos.fill(HIST("AfterSelection/phi"), track.phi());
      fillPidQa<1>(track);
      const int hyp = selectHadron(track);
      if (hyp == HypPi) {
        histos.fill(HIST("ptPi"), track.pt());
        histos.fill(HIST("etaPi"), track.eta());
        histos.fill(HIST("phiPi"), track.phi());
        histos.fill(HIST("centPi"), cent);
      } else if (hyp == HypKa) {
        histos.fill(HIST("ptKa"), track.pt());
        histos.fill(HIST("etaKa"), track.eta());
        histos.fill(HIST("phiKa"), track.phi());
        histos.fill(HIST("centKa"), cent);
      } else if (hyp == HypPr) {
        histos.fill(HIST("ptPr"), track.pt());
        histos.fill(HIST("etaPr"), track.eta());
        histos.fill(HIST("phiPr"), track.phi());
        histos.fill(HIST("centPr"), cent);
      }
    }
    histos.fill(HIST("AfterSelection/tracksize"), nSel);
    histos.fill(HIST("AfterSelection/multNtrackPV"), coll.multNTracksPV());
    histos.fill(HIST("AfterSelection/tracksize_PVtracks"), coll.multNTracksPV(), nSel);
    histos.fill(HIST("AfterSelection/tracksize_centrality"), cent, nSel);
    if (nSel > 0) {
      histos.fill(HIST("NtracksPV_MeanpT"), coll.multNTracksPV(), sumPt / nSel);
    }
  }
  PROCESS_SWITCH(RadialFlowSpeciesCov, processBeforeSelection, "QA before and after the event and track selections", cfgRunBeforeSelection);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<RadialFlowSpeciesCov>(cfgc)};
}
