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
/// \brief Radial-flow fluctuations of identified hadrons: v0(pT) of pions, kaons and protons against one
///        charged [pT] reference, and the species-pair covariance, with the unit-normalised spectra and
///        Poisson bootstrap of the model analysis (the four-point V0V0 of the model analysis is not measured).
///        Species: charged hadrons (bulk), pions, kaons, protons, and the proton cross-checks antiproton and
///        proton DCA_xy core / tail. (Lambda, Xi and Omega were removed on 6 Dec 2026, to be added back later.)
///        Subevents A = [-0.8, -gap/2] and B = [gap/2, 0.8] with gaps 0 and 0.4; both orderings
///        are stored: spectrum in A with reference B ("ab": MA, GA) and spectrum in B with
///        reference A ("ba": MB, GB); the species-pair covariance NN holds every (A, B) species
///        pair, so ab and ba of a pair are its two transposed blocks.
///        Structure and MC conventions follow radialFlowDecorr.cxx (MC collision with its best reco collision,
///        track origin, efficiency and fake maps).
///        Parts marked "[myPIDTask]" are kept from myPIDTask.cxx by A. Dijkstra
///        (github.com/AnneDijkstra88/Thesis): centrality-estimator choice, the before/after
///        selection QA, and the TPC+TOF 3-sigma PID (here a selection variation; its 3-sigma box is
///        also the nominal box). Nominal PID: TPC only below the species thresholds (pi 0.6, K 0.5, p 0.8 GeV/c), TPC+TOF above,
///        |n sigma| < 3 with exclusion, and for protons the ITS cluster-size veto |n sigma_ITS| < 3 of
///        netprotcumulants.cxx (chosen with the pid/* scheme study: statistics and purity, MC truth,
///        clean Lambda protons in data). TPC and TOF n sigma can be recentred with maps (cfgPidRec), measured
///        in the QA pass from clean K0S pions, clean Lambda protons and tagged kaons (the only use of the V0 table).
///        Low-pT protons: ITS-only tracks (no TPC) with isQualityTrackITS of the trackselection task and the
///        DCA cuts of the global tracks, identified by ITS cluster size (|n sigma_ITS| < 3 with exclusion),
///        below cfgItsOnlyPtMax (off by default); they enter the identified species only, never the bulk or the
///        reference. ITS-only tracks are fitted with the pion mass, so the proton pT is corrected with the MC map
///        hItsOnlyPtShift_proton of the calibration list; without the map no ITS-only track is identified.
/// \author Somadutta Bhatta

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
#include <TPDGCode.h>
#include <TParticlePDG.h>
#include <TProfile.h>
#include <TProfile2D.h>
#include <TRandom3.h>
#include <TString.h>

#include <Rtypes.h>
#include <RtypesCore.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;

// ---- layout of the flat bootstrap arrays: species stacks, pT grid, classes, flat indices; the offline
// macros keep a copy and check layoutString() (histogram qa/layout) against it
namespace o2::analysis::rfsc
{

// ---- species ------------------------------------------------------------------
// 2D stack (first KNSp2D species): charged hadrons and the identified hadrons; they enter the
// two-dimensional sums NN (species-pair covariance). The 1D stack adds the proton cross-checks:
// antiprotons, and protons in the DCA_xy core and tail (low pT).
// (Lambda, Xi and Omega were removed on 6 Dec 2026, to be added back later.)
enum Species : int {
  kBulk = 0,
  kPion,
  kKaon,
  kProton,
  kAntiProton, // first species of the 1D-only part
  kProtonDcaCore,
  kProtonDcaTail,
  kNSpecies
};
constexpr int KNSp2D = kAntiProton; // = 4
constexpr int KNSp1D = kNSpecies;   // = 7

constexpr std::array<const char*, KNSp1D> KSpName = {"bulk", "pion", "kaon", "proton", "antiproton", "protonDcaCore", "protonDcaTail"};

// ---- pT grid (Rule.h of TrajV0V0) ----------------------------------------------
constexpr int KNPt = 8;
constexpr std::array<double, KNPt + 1> KPtEdges = {0.2, 0.4, 0.8, 1.2, 1.8, 2.4, 3.0, 5.0, 10.0};
inline int ptBin(double pt)
{
  if (pt < KPtEdges[0] || pt >= KPtEdges[KNPt]) {
    return -1;
  }
  for (int i = 0; i < KNPt; ++i) {
    if (pt < KPtEdges[i + 1]) {
      return i;
    }
  }
  return -1;
}

constexpr int KDim2D = KNSp2D * KNPt; // 32
constexpr int KDim1D = KNSp1D * KNPt; // 56
constexpr int idx(int a, int i) { return a * KNPt + i; }

// ---- subevents, classes, bootstrap ----------------------------------------------
constexpr int KNGap = 2;
constexpr std::array<double, KNGap> KEtaGap = {0.0, 0.4}; // full gaps; A = [-0.8, -gap/2], B = [gap/2, 0.8]; 0.4 as in the PRL and the published ALICE v0(pT)
constexpr double KPoiEtaMax = 0.8;
constexpr double KRefPtLo = 0.2;
constexpr double KRefPtHi = 3.0;
constexpr int KMinNspec = 2; // a species (or reference half) is present with >= 2 particles

constexpr int KNRep = 30;
constexpr int KNSlot = KNRep + 1; // slot 0 = nominal
constexpr int KNCls = 3;
constexpr std::array<double, KNCls + 1> KClsEdges = {0., 20., 40., 80.};
constexpr int KNBin1 = 80; // 1% centrality bins of the per-bin subtraction, 0-80%
inline int classOfBin(int bin1)
{
  for (int c = 0; c < KNCls; ++c) {
    if (bin1 < KClsEdges[c + 1]) {
      return c;
    }
  }
  return -1;
}

// flat indices (TH1D bin = index + 1)
inline int64_t bsNN(int b, int c, int i, int j) { return ((static_cast<int64_t>(b) * KNCls + c) * KDim2D + i) * KDim2D + j; }
inline int64_t bs1(int b, int c, int i) { return (static_cast<int64_t>(b) * KNCls + c) * KDim1D + i; }
inline int64_t bsSp(int b, int c, int a) { return (static_cast<int64_t>(b) * KNCls + c) * KNSp1D + a; }
inline int64_t bsPr(int b, int c, int a, int d) { return ((static_cast<int64_t>(b) * KNCls + c) * KNSp2D + a) * KNSp2D + d; }
inline int64_t bsSc(int b, int c) { return static_cast<int64_t>(b) * KNCls + c; }
inline int64_t bsZ1(int b, int z, int i) { return (static_cast<int64_t>(b) * KNBin1 + z) * KDim1D + i; }
inline int64_t bsZSp(int b, int z, int a) { return (static_cast<int64_t>(b) * KNBin1 + z) * KNSp1D + a; }
inline int64_t bsZPr(int b, int z, int a, int d) { return ((static_cast<int64_t>(b) * KNBin1 + z) * KNSp2D + a) * KNSp2D + d; }

constexpr int64_t KLenNN = static_cast<int64_t>(KNSlot) * KNCls * KDim2D * KDim2D;
constexpr int64_t KLen1 = static_cast<int64_t>(KNSlot) * KNCls * KDim1D;
constexpr int64_t KLenSp = static_cast<int64_t>(KNSlot) * KNCls * KNSp1D;
constexpr int64_t KLenPr = static_cast<int64_t>(KNSlot) * KNCls * KNSp2D * KNSp2D;
constexpr int64_t KLenSc = static_cast<int64_t>(KNSlot) * KNCls;
constexpr int64_t KLenZ1 = static_cast<int64_t>(KNSlot) * KNBin1 * KDim1D;
constexpr int64_t KLenZSp = static_cast<int64_t>(KNSlot) * KNBin1 * KNSp1D;
constexpr int64_t KLenZPr = static_cast<int64_t>(KNSlot) * KNBin1 * KNSp2D * KNSp2D;

/// layout fingerprint written next to the sums; the offline macros check it
inline std::string layoutString()
{
  std::string s = "rfsc-v4 sp2D=" + std::to_string(KNSp2D) + " sp1D=" + std::to_string(KNSp1D) + " npt=" + std::to_string(KNPt) +
                  " slots=" + std::to_string(KNSlot) + " cls=" + std::to_string(KNCls) + " bins=" + std::to_string(KNBin1) + " gaps=" + std::to_string(KNGap) + " gap1=" + std::to_string(KEtaGap[1]) + " sp:";
  for (const auto& n : KSpName) {
    s += std::string(" ") + n;
  }
  return s;
}

} // namespace o2::analysis::rfsc

namespace rfsc = o2::analysis::rfsc;

namespace
{
// ---- selection variations (bit v of cfgVarMask). Nominal fills every sum, the others
//      the one-dimensional sums only (spec section 5).
enum VarType : int {
  kVarNominal = 0,
  kVarPidTight,   // |n sigma| < 2.0 boxes (and the proton ITS veto)
  kVarPidNoIts,   // nominal boxes without the proton ITS veto
  kVarDcaXyTight, // DCAxy < 0.004 + 0.013/pT
  kVarChi2Tight,  // tpcChi2NCl < 2.0
  kVarNItsTight,  // itsNCls >= 6
  kVarVtxZ,       // |z_vtx| < 8 cm
  kVarPidAnne,    // [myPIDTask] getNsigmaPID: TPC |n sigma| < 3, TPC+TOF |n sigma| < 3 above 0.3 GeV/c, ambiguous rejected
  kNVar
};
constexpr std::array<const char*, kNVar> KVarName = {"nom", "pidTight", "pidNoIts", "dcaXyTight", "chi2Tight", "nItsTight", "vtxZ", "pidAnne"};
constexpr float KAnneNSig = 3.0f;  // [myPIDTask] n sigma of getNsigmaPID
constexpr float KAnneTofPt = 0.3f; // [myPIDTask] ptCutTOF of getNsigmaPID
constexpr float KVarNSigTight = 2.0f;
constexpr std::array<float, 3> KVarDcaXyTight = {0.004f, 0.013f, 1.0f};
constexpr float KVarChi2Tight = 2.0f;
constexpr int KVarNItsTight = 6;
constexpr float KVarVtxZ = 8.0f;

// ---- PID scheme study (histograms pid/*): the nominal box and alternatives of existing O2Physics tasks
enum PidScheme : int {
  kSchNom = 0,  // identifyHadron, cfgPid.cfgNSig (nominal boxes, no ITS veto: the nominal PID is kSchNomItsPr)
  kSchAnne,     // [myPIDTask] getNsigmaPID
  kSchComb,     // v0ptHadPiKaProt.cxx: TPC (and TOF if matched) |n sigma| < 2 below 0.6 GeV/c, above TOF required,
                // combined n sigma < 2, smallest combined n sigma, at most one hypothesis below 3
  kSchNomIts,   // kSchNom and the ITS cluster-size veto |n sigma_ITS| < 3 (netprotcumulants.cxx)
  kSchCombIts,  // kSchComb and the ITS veto
  kSchNom2Its,  // identifyHadron with |n sigma| < KVarNSigTight (2) and the ITS veto
  kSchNom3,     // identifyHadron with |n sigma| < KAnneNSig (3)
  kSchNom3Its,  // kSchNom3 and the ITS veto
  kSchNomItsPr, // the nominal PID: kSchNom and the ITS veto for protons only (hadronOfVariation, kVarNominal)
  kNSch
};
constexpr float KCombNSig = 2.0f;      // v0ptHadPiKaProt.cxx cfgnSigmaCutTPC, cfgnSigmaCutTOF, cfgnSigmaCutCombTPCTOF
constexpr float KCombNSigOther = 3.0f; // v0ptHadPiKaProt.cxx cfgnSigmaOtherParticles
constexpr float KCombTpcPtMax = 0.6f;  // v0ptHadPiKaProt.cxx cfgCutPtUpperTPC
constexpr float KItsNSig = 3.0f;       // netprotcumulants.cxx ITS n sigma veto; flowGfwOmegaXi.cxx daughters
// PID calibration check (pidCal/nSig): samples and kaon tag cuts (measurement samples only, not analysis cuts)
enum CalSample : int { kCalPiK0s = 0,
                       kCalPrLam,
                       kCalKaTofTag, // kaons tagged by TOF: TPC n sigma measured
                       kCalKaTpcTag, // kaons tagged by TPC: TOF n sigma measured
                       kNCalSample };
constexpr float KCalTagNSig = 2.0f;
constexpr float KCalTagNSigOther = 3.0f;
constexpr float KItsOnlyRecoPtMin = 0.1f; // ITS-only tracks: minimum reco pT before the proton pT correction (GeV/c)

// ---- PID hypotheses of the hadron species
enum PidHyp : int { kHypPi = 0,
                    kHypKa,
                    kHypPr,
                    kNHyp };

// ---- cut-flow bins
enum EvCut : int { kEvAll = 0,
                   kEvSel8,
                   kEvVtxZ,
                   kEvGoodZvtx,
                   kEvSameBunch,
                   kEvTimeRange,
                   kEvItsLayers,
                   kEvCent,
                   kEvNoCalib,
                   kEvRefOK,
                   kNEvCut };
// clean V0 daughters of the PID calibration samples
enum CandQa : int { kCandK0sClean = 0,
                    kCandLamClean,
                    kNCandQa };
constexpr float KLamCleanMin = 1.111f; // clean Lambda protons: mass window (the former narrow signal region)
constexpr float KLamCleanMax = 1.121f;

// ---- rescaling and boost responses of the binned unit-normalised spectra (Phase1_mean.C)
constexpr double KKinEps = 0.03;
constexpr double KBstEps = 0.02;

// ---- MC process code of a decay (TMCProcess kPDecay)
constexpr int KProcDecay = 4;

// ---- MC conventions of radialFlowDecorr.cxx: origin of a reco track or candidate with
//      respect to the MC collision of its reco collision, and the split-vertex QA
enum TrackOrigin : int { kOriginPrimary = 0,
                         kOriginSecondary,
                         kOriginOtherColl,
                         kOriginNoLabel,
                         kNOrigin };
enum VtxQa : int { kVtxSingle = 0, // the only reco collision of the MC collision
                   kVtxSplitBest,  // the one used among several
                   kVtxSplitOther, // the others (skipped)
                   kNVtxQa };
// reco categories of the efficiency / purity maps (eff/<category>_<species>); the generator
// level is eff/gen_<species>. Purity = recoPrim / recoAll, fake = 1 - purity.
enum EffCat : int { kCatRecoAll = 0,   // all selected tracks identified as the species
                    kCatRecoPrim,      // true species, physical primary of the same MC collision (MC kinematics)
                    kCatRecoMisId,     // physical primary of the same MC collision, other species
                    kCatRecoSec,       // secondary of the same MC collision (true species or not)
                    kCatRecoOtherColl, // particle of another MC collision
                    kCatRecoNoLabel,   // no MC label
                    kNCat };
constexpr std::array<const char*, kNCat> KCatName = {"recoAll", "reco", "recoMisId", "recoSec", "recoOtherColl", "recoNoLabel"};

// ---- masses of the stack species (boost response) and of the V0s of the PID calibration samples
constexpr double KMassPi = o2::constants::physics::MassPiPlus;
constexpr double KMassKa = o2::constants::physics::MassKPlus;
constexpr double KMassPr = o2::constants::physics::MassProton;
constexpr double KMassLam = o2::constants::physics::MassLambda0;
constexpr double KMassK0s = o2::constants::physics::MassK0Short;

// one particle of the event: stack species, kinematics, weight, mass
struct SpEntry {
  int sp;
  float pt;
  float eta;
  float w;
  float mass;
};
SpEntry makeEntry(int sp, float pt, float eta, float w, float mass)
{
  SpEntry e{};
  e.sp = sp;
  e.pt = pt;
  e.eta = eta;
  e.w = w;
  e.mass = mass;
  return e;
}

// unit-normalised spectra of one event and one selection variation
struct EventSpectra {
  std::array<std::array<std::array<double, rfsc::KDim1D>, 2>, rfsc::KNGap> n{};   // n_I per gap and subevent (A=0, B=1)
  std::array<std::array<std::array<double, rfsc::KNSp1D>, 2>, rfsc::KNGap> cnt{}; // raw counts per species
  std::array<std::array<std::array<bool, rfsc::KNSp1D>, 2>, rfsc::KNGap> pres{};
  std::array<std::array<double, 2>, rfsc::KNGap> sumPt{};
  std::array<std::array<double, 2>, rfsc::KNGap> sumW{};
  std::array<std::array<double, 2>, rfsc::KNGap> nRef{};
  std::array<bool, rfsc::KNGap> refOK{};
};

// pointers into the flat bootstrap histograms of one gap
struct SumSet {
  bool has2D = false;
  double* nn = nullptr;
  double* ma = nullptr;
  double* mb = nullptr;
  double* ga = nullptr;
  double* gb = nullptr;
  double* pa = nullptr;
  double* pb = nullptr;
  double* cn = nullptr;
  double* sg = nullptr;
  double* sc = nullptr;
  double* cnz = nullptr;
  double* gaz = nullptr;
  double* gbz = nullptr;
  double* paz = nullptr;
  double* pbz = nullptr;
  std::vector<std::shared_ptr<TH1>> owners;
};

// mean-pass profiles of one gap and variation
struct MeanSet {
  std::shared_ptr<TProfile> refA, refB;
  std::shared_ptr<TProfile2D> meanA, meanB, kin0, kinD, bstD;
};
} // namespace

struct RadialFlowSpeciesCov {
  // --- fixed constants ---------------------------------------------------------
  // modes of cfgPidRec and cfgNoCollInTimeRange
  enum PidRecMode : int { kPidRecOff = 0,
                          kPidRecFactorised,
                          kPidRecMultiDim };
  enum NoCollMode : int { kNoCollOff = 0,
                          kNoCollNarrow,
                          kNoCollStandard };
  // stages of the ITS-only true-proton QA (eff/itsOnlyTrueProton)
  enum ItsOnlyStage : int { kItsStageAll = 0,
                            kItsStageQuality,   // isQualityTrackITS
                            kItsStageNCls,      // and itsNCls
                            kItsStageDca };     // and DCAz, DCAxy
  static constexpr int KNSides = 2;             // subevents A (eta < 0) and B (eta > 0)
  static constexpr int KNDet = 2;               // PID detectors of the recentring: TPC, TOF
  static constexpr int KNKinShift = 5;          // spectrum, rescaled up / down, boosted up / down (fillMean)
  static constexpr float KDcaTemplPtMax = 1.5f; // upper pT of the proton DCAxy templates (axis of hDcaXyProton)
  // [myPIDTask] centrality estimator choice (ECentralityEstimator of myPIDTask.cxx)
  enum ECentralityEstimator {
    kCentFT0C = 1,
    kCentFT0M = 2
  };
  // efficiency maps (cent, pT, eta): bulk, pion, kaon, proton
  enum EffSp : int { kEffBulk = 0,
                     kEffPi,
                     kEffKa,
                     kEffPr,
                     kNEff };
  static constexpr std::array<const char*, kNEff> KEffName = {"bulk", "pion", "kaon", "proton"};
  // truth of an identified track in the PID scheme study (pid/mc, pid/itsNSig)
  enum PidTruth : int { kTruthPrim = 0,
                        kTruthWeakDecay,
                        kTruthMaterial,
                        kTruthWrong,
                        kNPidTruth };
  // PID recentring (cfgPidRec): mu and sigma of the n sigma of the true species, [detector TPC, TOF][hypothesis],
  // in the event variables (centrality, z_vtx, multNTracksPV, occupancy) and x = |eta| (TPC) or p (TOF);
  // an empty cell (sigma <= 0) rejects the track (author, 4 Dec 2026)
  enum PidRecVar { kRecCent = 0,
                   kRecZ,
                   kRecNPv,
                   kRecOcc,
                   kRecX,
                   kNRecVar };
  static constexpr std::array<const char*, kNRecVar> KRecVarName = {"cent", "z", "npv", "occ", "x"};
  static constexpr std::array<const char*, 2> KRecDetName = {"tpc", "tof"};
  static constexpr std::array<const char*, 3> KRecHypName = {"pi", "ka", "pr"};

  // --- configurables -----------------------------------------------------------
  struct : ConfigurableGroup {
    Configurable<float> cfgVtxZCut{"cfgVtxZCut", 10.f, "|z_{vtx}| acceptance (cm)"};
    Configurable<bool> cfgIsGoodZvtxFT0VsPV{"cfgIsGoodZvtxFT0VsPV", true, "kIsGoodZvtxFT0vsPV"};
    Configurable<bool> cfgNoSameBunchPileup{"cfgNoSameBunchPileup", true, "kNoSameBunchPileup"};
    Configurable<int> cfgNoCollInTimeRange{"cfgNoCollInTimeRange", 2, "0 none, 1 kNoCollInTimeRangeNarrow, 2 kNoCollInTimeRangeStandard"};
    Configurable<bool> cfgIsGoodITSLayersAll{"cfgIsGoodITSLayersAll", true, "kIsGoodITSLayersAll"};
    Configurable<int> cfgOccupancyMax{"cfgOccupancyMax", -1, "Maximum trackOccupancyInTimeRange (-1: no cut)"};
    Configurable<int> cfgCentralityChoice{"cfgCentralityChoice", 1, "[myPIDTask] Centrality estimator: 1=FT0C, 2=FT0M"};
  } cfgEvSel;

  struct : ConfigurableGroup {
    Configurable<float> cfgCutEta{"cfgCutEta", 0.8f, "|eta| of particles, candidates and daughters"};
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
    Configurable<float> cfgNSig{"cfgNSig", 3.0f, "Nominal |n sigma| box (TPC, and TOF above the thresholds), with exclusion"};
    Configurable<bool> cfgItsVetoPr{"cfgItsVetoPr", true, "Protons: reject |n sigma_ITS(p)| >= 3 (netprotcumulants.cxx)"};
    Configurable<float> cfgTofPtPi{"cfgTofPtPi", 0.6f, "pions: TPC only below, TPC+TOF above (GeV/c); 0.6 as cfgCutPtUpperTPC of v0ptHadPiKaProt.cxx"};
    Configurable<float> cfgTofPtKa{"cfgTofPtKa", 0.5f, "kaons: TPC only below, TPC+TOF above (GeV/c)"};
    Configurable<float> cfgTofPtPr{"cfgTofPtPr", 0.8f, "protons: TPC only below, TPC+TOF above (GeV/c)"};
    Configurable<float> cfgDcaSpPtMax{"cfgDcaSpPtMax", 1.0f, "protons below this pT also enter the DCA core / tail species"};
    Configurable<float> cfgDcaTailMin{"cfgDcaTailMin", 0.1f, "proton DCA-tail species: minimum |DCAxy| (cm)"};
    Configurable<float> cfgDcaTailMax{"cfgDcaTailMax", 1.0f, "proton DCA-tail species: maximum |DCAxy| (cm)"};
    Configurable<std::vector<float>> cfgItsOnlyPtMax{"cfgItsOnlyPtMax", {0.f, 0.f, 0.f}, "ITS-only tracks identified by ITS cluster size below this (corrected) pT, per hypothesis {pi, K, p} (GeV/c); 0: none. Protons need the pT-shift map of the calibration list. Off: the mean pT shift cannot be inverted below ~0.35 GeV/c (MC test 4 Dec 2026)"};
    Configurable<int> cfgItsOnlyNCls{"cfgItsOnlyNCls", 4, "ITS-only tracks: itsNCls >= value (4: the ITS tracker minimum; nItsTight variation: value + 1)"};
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

  Configurable<int> cfgVarMask{"cfgVarMask", (1 << kNVar) - 1, "Bit v enables variation v: 0 nominal (always on), 1 pidTight, 2 pidNoIts, 3 dcaXyTight, 4 chi2Tight, 5 nItsTight, 6 vtxZ, 7 pidAnne"};
  Configurable<bool> cfgPidStudy{"cfgPidStudy", true, "Fill the PID scheme study pid/* (data: CutQA pass; MC: McEff pass)"};
  Configurable<bool> cfgEff{"cfgEff", false, "Weight tracks by (1 - fake)/efficiency (maps from the calibration list)"};
  Configurable<float> cfg2DFraction{"cfg2DFraction", 1.f, "Fraction of events (by seed) entering the 2D sums NN, Cn, CnZ"};
  Configurable<int> cfgPidRec{"cfgPidRec", 0, "TPC and TOF n sigma recentring (n sigma - mu)/sigma: 0 off (measurement pass), 1 factorised 1D maps (local check), 2 multi-dimensional maps"};
  Configurable<std::string> cfgPidRecFile{"cfgPidRecFile", "", "Recentring maps: local ROOT file (*.root, TList 'pidRec') or CCDB path"};

  // --- CCDB and calibration --------------------------------------------------
  Configurable<std::string> cfgCCDBurl{"cfgCCDBurl", "https://alice-ccdb.cern.ch", "CCDB url"};
  Configurable<std::string> cfgCalibPath{"cfgCalibPath", "Users/s/somadutt/RadialFlowSpeciesCov/Calib", "CCDB path of the calibration TList (mean [pT] maps, efficiency maps)"};
  Configurable<std::string> cfgCalibPathMc{"cfgCalibPathMc", "Users/s/somadutt/RadialFlowSpeciesCov/CalibMC", "CCDB path of the MC calibration TList (reco and generator mean [pT] maps)"};
  Configurable<std::string> cfgLocalCalibFile{"cfgLocalCalibFile", "", "Local ROOT file with the calibration TList 'calib' (overrides CCDB; local tests)"};

  // --- process switches --------------------------------------------------------
  Configurable<bool> cfgRunBeforeSelection{"cfgRunBeforeSelection", false, "[myPIDTask] QA before and after the event and track selections (needs the TOF beta table)"};
  Configurable<bool> cfgRunMcEff{"cfgRunMcEff", false, "MC: efficiency and purity maps (to cfgEffPtMax), feed-down, DCA and PID templates"};
  Configurable<bool> cfgRunDataMean{"cfgRunDataMean", false, "DATA: mean pass"};
  Configurable<bool> cfgRunMcMean{"cfgRunMcMean", false, "MC: mean pass (reco and generator level)"};
  Configurable<bool> cfgRunDataFluc{"cfgRunDataFluc", false, "DATA: fluctuation pass (bootstrap sums)"};
  Configurable<bool> cfgRunMcFluc{"cfgRunMcFluc", false, "MC: fluctuation pass (reco and generator level)"};

  Service<ccdb::BasicCCDBManager> ccdb{};
  Service<o2::framework::O2DatabasePDG> pdg{};

  // --- histogram registries ----------------------------------------------------
  HistogramRegistry qa{"qa", {}, OutputObjHandlingPolicy::AnalysisObject};
  HistogramRegistry sumsNom{"sumsNom", {}, OutputObjHandlingPolicy::AnalysisObject};
  HistogramRegistry sumsVar{"sumsVar", {}, OutputObjHandlingPolicy::AnalysisObject};
  HistogramRegistry means{"means", {}, OutputObjHandlingPolicy::AnalysisObject};
  HistogramRegistry histos{"histos", {}, OutputObjHandlingPolicy::AnalysisObject}; // [myPIDTask] processBeforeSelection

  // --- sums, mean maps and calibration -----------------------------------------
  // sums: [level 0 reco/data, 1 generator][variation][gap]
  std::array<std::array<std::array<SumSet, rfsc::KNGap>, kNVar>, 2> sums{};
  std::array<std::array<std::array<MeanSet, rfsc::KNGap>, kNVar>, 2> meanSets{};
  // calibration: mean [pT] of A and B per 1% bin, [level][variation][gap]
  std::array<std::array<std::array<TProfile*, rfsc::KNGap>, kNVar>, 2> calRefA{};
  std::array<std::array<std::array<TProfile*, rfsc::KNGap>, kNVar>, 2> calRefB{};
  std::array<TH3*, kNEff> effMap{};
  std::array<TH3*, kNEff> fakeMap{}; // 1 - purity of the selected tracks (optional)
  bool calibLoaded = false;
  TProfile* itsPtShiftPr = nullptr;               // <pT_MC - pT_reco> of ITS-only true primary protons vs reco pT (calibration list)
  std::array<std::array<THnF*, 3>, 2> pidRecMu{}; // recentring maps, mode 2
  std::array<std::array<THnF*, 3>, 2> pidRecSig{};
  std::array<std::array<std::array<TH1*, kNRecVar + 1>, 3>, 2> pidRecMu1{}; // mode 1: per variable, [kNRecVar] = all tracks (1 bin)
  std::array<std::array<std::array<TH1*, kNRecVar + 1>, 3>, 2> pidRecSig1{};
  uint32_t varMask = 1;
  // MC efficiency / purity histograms: generator level and reco categories (EffCat)
  std::array<std::shared_ptr<TH3>, kNEff> effGen{};
  std::array<std::array<std::shared_ptr<TH3>, kNEff>, kNCat> effReco{};

  // --- per-event work arrays ---------------------------------------------------
  std::array<float, kNRecVar> pidEv{};               // event variables of the current collision (setPidEvent)
  std::array<std::vector<SpEntry>, kNVar> entries{}; // reco particles of every active variation
  std::vector<SpEntry> genEntries;                   // generator-level particles (MC)
  EventSpectra spectra{};

  // ===========================================================================
  // Selection helpers
  // ===========================================================================
  template <typename TCollision>
  float getCentrality(const TCollision& col) const
  {
    if (cfgEvSel.cfgCentralityChoice.value == kCentFT0C) {
      return col.centFT0C();
    }
    if (cfgEvSel.cfgCentralityChoice.value == kCentFT0M) {
      return col.centFT0M();
    }
    return -1.f;
  }

  /// nominal event selection; returns the 1% centrality bin (0-79) or -1
  template <typename C>
  int isEventSelected(const C& col, bool count)
  {
    auto fill = [&](int b) {
      if (count) {
        qa.fill(HIST("hEvCutFlow"), b);
      }
    };
    fill(kEvAll);
    if (!col.sel8()) {
      return -1;
    }
    fill(kEvSel8);
    if (std::abs(col.posZ()) >= cfgEvSel.cfgVtxZCut) {
      return -1;
    }
    fill(kEvVtxZ);
    if (cfgEvSel.cfgIsGoodZvtxFT0VsPV && !col.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV)) {
      return -1;
    }
    fill(kEvGoodZvtx);
    if (cfgEvSel.cfgNoSameBunchPileup && !col.selection_bit(o2::aod::evsel::kNoSameBunchPileup)) {
      return -1;
    }
    fill(kEvSameBunch);
    if (cfgEvSel.cfgNoCollInTimeRange == kNoCollNarrow && !col.selection_bit(o2::aod::evsel::kNoCollInTimeRangeNarrow)) {
      return -1;
    }
    if (cfgEvSel.cfgNoCollInTimeRange == kNoCollStandard && !col.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStandard)) {
      return -1;
    }
    if (cfgEvSel.cfgOccupancyMax >= 0 && col.trackOccupancyInTimeRange() > cfgEvSel.cfgOccupancyMax) {
      return -1;
    }
    fill(kEvTimeRange);
    if (cfgEvSel.cfgIsGoodITSLayersAll && !col.selection_bit(o2::aod::evsel::kIsGoodITSLayersAll)) {
      return -1;
    }
    fill(kEvItsLayers);
    const float cent = getCentrality(col);
    if (cent < 0.f || cent >= static_cast<float>(rfsc::KNBin1) || !std::isfinite(cent)) {
      return -1;
    }
    fill(kEvCent);
    return static_cast<int>(cent);
  }

  float dcaXyMax(float pt, int v)
  {
    if (v == kVarDcaXyTight) {
      return KVarDcaXyTight[0] + KVarDcaXyTight[1] / std::pow(pt, KVarDcaXyTight[2]);
    }
    return cfgTrk.cfgDcaXyP0 + cfgTrk.cfgDcaXyP1 / std::pow(pt, cfgTrk.cfgDcaXyP2.value);
  }

  /// track cuts of variation v except DCAxy; ptMin/ptMax < 0: the analysis range cfgPtMin-cfgPtMax
  template <typename T>
  bool isTrackSelected(const T& trk, int v, float ptMin = -1.f, float ptMax = -1.f)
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
    if (trk.tpcChi2NCl() >= (v == kVarChi2Tight ? KVarChi2Tight : cfgTrk.cfgTpcChi2NCl.value)) {
      return false;
    }
    if (trk.itsNCls() < (v == kVarNItsTight ? KVarNItsTight : cfgTrk.cfgItsNCls.value)) {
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
    if (m.size() < static_cast<size_t>(kNHyp)) {
      return 0.f;
    }
    return *std::max_element(m.begin(), m.begin() + kNHyp);
  }

  /// ITS-only track cuts of variation v except DCAxy and the pT range: no TPC, isQualityTrackITS (trackselection
  /// task: ITS refit, inner-barrel hit, ITS chi2/cluster < 36), |eta| and |DCAz| as the global tracks, itsNCls >=
  /// cfgItsOnlyNCls (+1 for nItsTight), reco pT >= KItsOnlyRecoPtMin (the pT range applies to the corrected pT)
  template <typename T>
  bool isItsOnlySelected(const T& trk, int v)
  {
    if (trk.hasTPC() || !trk.isQualityTrackITS() || itsOnlyPtMax() <= 0.f) {
      return false;
    }
    if (std::abs(trk.eta()) >= cfgTrk.cfgCutEta || trk.pt() < KItsOnlyRecoPtMin) {
      return false;
    }
    if (std::abs(trk.dcaZ()) >= cfgTrk.cfgDcaZMax) {
      return false;
    }
    return trk.itsNCls() >= cfgPid.cfgItsOnlyNCls.value + (v == kVarNItsTight ? 1 : 0);
  }

  template <typename T>
  bool isDaughterSelected(const T& dau)
  {
    return dau.pt() >= cfgV0.cfgDauPtMin && std::abs(dau.eta()) < cfgTrk.cfgCutEta && dau.tpcNClsCrossedRows() >= cfgV0.cfgDauTpcCrossedRows;
  }

  /// origin of a labelled reco object (track or candidate) with respect to the MC collision of col
  template <typename T, typename C>
  static int labelOrigin(const T& obj, const C& col)
  {
    if (!obj.has_mcParticle()) {
      return kOriginNoLabel;
    }
    const auto& mcp = obj.mcParticle();
    if (mcp.mcCollisionId() != col.mcCollisionId()) {
      return kOriginOtherColl;
    }
    return mcp.isPhysicalPrimary() ? kOriginPrimary : kOriginSecondary;
  }

  // ===========================================================================
  // PID: n sigma (raw and recentred), identification schemes
  // ===========================================================================
  template <typename T>
  static std::array<float, kNHyp> nSigTpcRaw(const T& trk)
  {
    return {trk.tpcNSigmaPi(), trk.tpcNSigmaKa(), trk.tpcNSigmaPr()};
  }

  template <typename T>
  static std::array<float, kNHyp> nSigTofRaw(const T& trk)
  {
    return {trk.tofNSigmaPi(), trk.tofNSigmaKa(), trk.tofNSigmaPr()};
  }

  /// event variables of the recentring maps; set after the event selection of every pass
  template <typename C>
  void setPidEvent(const C& col)
  {
    pidEv[kRecCent] = getCentrality(col);
    pidEv[kRecZ] = col.posZ();
    pidEv[kRecNPv] = static_cast<float>(col.multNTracksPV());
    pidEv[kRecOcc] = static_cast<float>(col.trackOccupancyInTimeRange());
  }

  /// recentred n sigma (raw - mu)/sigma of detector det (0 TPC, 1 TOF) and hypothesis h; NaN in an empty map cell
  float recentre(int det, int h, float raw, float x) const
  {
    if (cfgPidRec.value == kPidRecOff) {
      return raw;
    }
    std::array<double, kNRecVar> c = {pidEv[kRecCent], pidEv[kRecZ], pidEv[kRecNPv], pidEv[kRecOcc], x};
    double mu = 0.;
    double sig = 0.;
    if (cfgPidRec.value == kPidRecMultiDim) {
      const int64_t b = pidRecSig[det][h]->GetBin(c.data());
      sig = pidRecSig[det][h]->GetBinContent(b);
      mu = pidRecMu[det][h]->GetBinContent(b);
    } else {
      // factorised: mu = mu_all + sum_k (mu_k - mu_all), sigma = sigma_all * prod_k (sigma_k / sigma_all)
      const double mu0 = pidRecMu1[det][h][kNRecVar]->GetBinContent(1);
      const double sig0 = pidRecSig1[det][h][kNRecVar]->GetBinContent(1);
      mu = mu0;
      sig = sig0;
      for (int k = 0; k < kNRecVar && sig > 0.; ++k) {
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
  std::array<float, kNHyp> nSigTpc(const T& trk) const
  {
    const auto r = nSigTpcRaw(trk);
    const float x = std::abs(trk.eta());
    return {recentre(0, kHypPi, r[kHypPi], x), recentre(0, kHypKa, r[kHypKa], x), recentre(0, kHypPr, r[kHypPr], x)};
  }

  template <typename T>
  std::array<float, kNHyp> nSigTof(const T& trk) const
  {
    const auto r = nSigTofRaw(trk);
    const float x = trk.p();
    return {recentre(1, kHypPi, r[kHypPi], x), recentre(1, kHypKa, r[kHypKa], x), recentre(1, kHypPr, r[kHypPr], x)};
  }

  /// a track with an empty recentring cell in a detector it is identified with is rejected
  template <typename T>
  static bool allFinite(const std::array<float, kNHyp>& a)
  {
    return std::isfinite(a[0]) && std::isfinite(a[1]) && std::isfinite(a[2]);
  }

  template <typename T>
  static std::array<float, kNHyp> nSigIts(const T& trk)
  {
    return {o2::aod::ITSResponse::nSigmaITS<o2::track::PID::Pion>(trk), o2::aod::ITSResponse::nSigmaITS<o2::track::PID::Kaon>(trk),
            o2::aod::ITSResponse::nSigmaITS<o2::track::PID::Proton>(trk)};
  }

  /// pT of an ITS-only track under hypothesis h: protons corrected with the MC pT-shift map, -1 without the map;
  /// pions and kaons as reconstructed (pion-mass fit)
  template <typename T>
  float itsOnlyPt(const T& trk, int h)
  {
    if (h != kHypPr) {
      return trk.pt();
    }
    if (!itsPtShiftPr) {
      return -1.f;
    }
    const int b = std::clamp(itsPtShiftPr->GetXaxis()->FindFixBin(trk.pt()), 1, itsPtShiftPr->GetNbinsX());
    return trk.pt() + static_cast<float>(itsPtShiftPr->GetBinContent(b));
  }

  /// n sigma_ITS of an ITS-only track for every hypothesis, each at the momentum of its itsOnlyPt
  template <typename T>
  std::array<float, kNHyp> nSigItsOnly(const T& trk)
  {
    auto its = nSigIts(trk);
    const float ptPr = itsOnlyPt(trk, kHypPr);
    its[kHypPr] = ptPr > 0.f ? o2::aod::ITSResponse::nSigmaITS<o2::track::PID::Proton>(trk.itsClusterSizes(), ptPr * std::cosh(trk.eta()), trk.eta()) : -999.f;
    return its;
  }

  /// ITS-only identification of variation v: ITS cluster-size box |n sigma_ITS| < cfgNSig (KVarNSigTight
  /// for pidTight) with exclusion (n sigma of each hypothesis at its own pT, nSigItsOnly), accepted for
  /// ptMin (< 0: cfgPtMin) <= pT < cfgItsOnlyPtMax of the hypothesis; none for pidAnne (TPC-based scheme of
  /// myPIDTask.cxx). Returns kHypPi, kHypKa, kHypPr or -1, and the pT of the hypothesis in pt.
  template <typename T>
  int itsOnlyHadron(const T& trk, int v, float& pt, float ptMin = -1.f)
  {
    const auto& ptMax = cfgPid.cfgItsOnlyPtMax.value;
    pt = trk.pt();
    if (v == kVarPidAnne || ptMax.size() < static_cast<size_t>(kNHyp)) {
      return -1;
    }
    const float nSig = v == kVarPidTight ? KVarNSigTight : cfgPid.cfgNSig.value;
    const auto its = nSigItsOnly(trk);
    int found = -1;
    for (int h = 0; h < kNHyp; ++h) {
      if (std::abs(its[h]) >= nSig) {
        continue;
      }
      if (found >= 0) {
        return -1; // exclusion: two hypotheses in their boxes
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

  /// PID with exclusion: TPC only below the species threshold, TPC+TOF box above.
  /// Returns kHypPi, kHypKa, kHypPr or -1 (none or more than one hypothesis).
  template <typename T>
  int identifyHadron(const T& trk, float nSig)
  {
    const std::array<float, kNHyp> tofPt = {cfgPid.cfgTofPtPi, cfgPid.cfgTofPtKa, cfgPid.cfgTofPtPr};
    const auto tpc = nSigTpc(trk);
    const auto tof = nSigTof(trk);
    const bool tofUsed = trk.hasTOF() && trk.pt() >= std::min({tofPt[0], tofPt[1], tofPt[2]});
    if (!allFinite<T>(tpc) || (tofUsed && !allFinite<T>(tof))) {
      return -1; // empty recentring cell
    }
    int found = -1;
    for (int h = 0; h < kNHyp; ++h) {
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

  /// [myPIDTask] getNsigmaPID of myPIDTask.cxx (cut values KAnneNSig, KAnneTofPt): TPC box for all
  /// pT, TOF match and TOF box required above 0.3 GeV/c, ambiguous tracks rejected.
  /// Returns 1 pion, 2 kaon, 3 proton, 0 none (as in myPIDTask.cxx).
  template <typename TTrack>
  int getNsigmaPID(const TTrack& track)
  {
    // TPC PID selection
    bool isPion = std::abs(track.tpcNSigmaPi()) < KAnneNSig;
    bool isKaon = std::abs(track.tpcNSigmaKa()) < KAnneNSig;
    bool isProton = std::abs(track.tpcNSigmaPr()) < KAnneNSig;
    if (track.pt() > KAnneTofPt) {
      // Above threshold, require a TOF match
      if (!track.hasTOF()) {
        return 0;
      }
      // Require both TPC and TOF PID
      isPion = isPion && std::abs(track.tofNSigmaPi()) < KAnneNSig;
      isKaon = isKaon && std::abs(track.tofNSigmaKa()) < KAnneNSig;
      isProton = isProton && std::abs(track.tofNSigmaPr()) < KAnneNSig;
    }
    // Reject ambiguous tracks
    if ((isPion && isKaon) || (isPion && isProton) || (isKaon && isProton)) {
      return 0;
    }
    if (isPion) {
      return 1;
    }
    if (isKaon) {
      return 2;
    }
    if (isProton) {
      return 3;
    }
    return 0;
  }

  /// hadron hypothesis of variation v: kHypPi, kHypKa, kHypPr or -1
  template <typename T>
  int hadronOfVariation(const T& trk, int v)
  {
    if (v == kVarPidAnne) {
      return getNsigmaPID(trk) - 1; // 1, 2, 3 -> kHypPi, kHypKa, kHypPr; 0 -> -1
    }
    const float nSig = v == kVarPidTight ? KVarNSigTight : cfgPid.cfgNSig.value;
    const int h = identifyHadron(trk, nSig);
    if (h == kHypPr && cfgPid.cfgItsVetoPr && v != kVarPidNoIts && std::abs(nSigIts(trk)[kHypPr]) >= KItsNSig) {
      return -1; // ITS cluster-size veto (netprotcumulants.cxx): removes the low-pT non-proton background
    }
    return h;
  }

  /// combined TPC+TOF identification of v0ptHadPiKaProt.cxx (cut values KComb*), with the exclusion of
  /// identifyHadron below KCombTpcPtMax. Returns kHypPi, kHypKa, kHypPr or -1.
  template <typename T>
  int identifyCombined(const T& trk)
  {
    const auto tpc = nSigTpc(trk);
    const auto tof = nSigTof(trk);
    if (!allFinite<T>(tpc) || (trk.hasTOF() && !allFinite<T>(tof))) {
      return -1; // empty recentring cell
    }
    if (trk.pt() <= KCombTpcPtMax) {
      int found = -1;
      for (int h = 0; h < kNHyp; ++h) {
        const bool pass = std::abs(tpc[h]) < KCombNSig && (!trk.hasTOF() || std::abs(tof[h]) < KCombNSig);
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
    std::array<float, kNHyp> comb{};
    int nOther = 0;
    int best = 0;
    for (int h = 0; h < kNHyp; ++h) {
      comb[h] = std::hypot(tpc[h], tof[h]);
      if (comb[h] < KCombNSigOther) {
        ++nOther;
      }
      if (comb[h] < comb[best]) {
        best = h;
      }
    }
    if (nOther > 1 || comb[best] >= KCombNSig) {
      return -1;
    }
    return best;
  }

  /// hadron hypothesis of PID scheme s (PidScheme): kHypPi, kHypKa, kHypPr or -1
  template <typename T>
  int identifyScheme(const T& trk, int s)
  {
    int h = -1;
    if (s == kSchNom || s == kSchNomIts) {
      h = identifyHadron(trk, cfgPid.cfgNSig);
    } else if (s == kSchNom2Its) {
      h = identifyHadron(trk, KVarNSigTight);
    } else if (s == kSchNom3 || s == kSchNom3Its) {
      h = identifyHadron(trk, KAnneNSig);
    } else if (s == kSchNomItsPr) {
      return hadronOfVariation(trk, kVarNominal);
    } else if (s == kSchAnne) {
      h = getNsigmaPID(trk) - 1;
    } else {
      h = identifyCombined(trk);
    }
    if (h >= 0 && (s == kSchNomIts || s == kSchCombIts || s == kSchNom2Its || s == kSchNom3Its) && std::abs(nSigIts(trk)[h]) >= KItsNSig) {
      return -1;
    }
    return h;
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
    if (v0.distovertotmom(col.posX(), col.posY(), col.posZ()) * KMassLam > cfgV0.cfgV0CTauMax) {
      return 0;
    }
    if (std::abs(v0.mK0Short() - KMassK0s) < cfgV0.cfgV0K0sRej) {
      return 0;
    }
    const auto pos = v0.template posTrack_as<TTracks>();
    const auto neg = v0.template negTrack_as<TTracks>();
    if (!isDaughterSelected(pos) || !isDaughterSelected(neg)) {
      return 0;
    }
    const bool isLam = std::abs(nSigTpc(pos)[kHypPr]) < cfgV0.cfgV0DauNSig && std::abs(nSigTpc(neg)[kHypPi]) < cfgV0.cfgV0DauNSig;
    const bool isALam = std::abs(nSigTpc(neg)[kHypPr]) < cfgV0.cfgV0DauNSig && std::abs(nSigTpc(pos)[kHypPi]) < cfgV0.cfgV0DauNSig;
    if (isLam && isALam) {
      const bool lamCloser = std::abs(v0.mLambda() - KMassLam) <= std::abs(v0.mAntiLambda() - KMassLam);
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

  /// PID calibration measurement (pidCal/nSig): n sigma of the true species h of a tagged track vs the event
  /// variables of the recentring maps (centrality, z_vtx, multNTracksPV, occupancy) and, to verify that maps
  /// in event variables alone suffice, momentum (TPC: inner param) and |eta|.
  /// sample: 0 K0S pion, 1 Lambda proton, 2 TOF-tagged kaon, 3 TPC-tagged kaon
  template <typename T, typename C>
  void fillNSigCal(const T& trk, const C& col, int sample, int h)
  {
    const float aEta = std::abs(trk.eta());
    const float cent = getCentrality(col);
    const auto occ = static_cast<float>(col.trackOccupancyInTimeRange());
    const auto nPv = static_cast<float>(col.multNTracksPV());
    if (trk.hasTPC() && sample != kCalKaTpcTag) {
      qa.fill(HIST("pidCal/nSig"), sample, 0, trk.tpcInnerParam(), aEta, cent, col.posZ(), nPv, occ, nSigTpcRaw(trk)[h]);
    }
    if (trk.hasTOF() && sample != kCalKaTofTag) {
      qa.fill(HIST("pidCal/nSig"), sample, 1, trk.p(), aEta, cent, col.posZ(), nPv, occ, nSigTofRaw(trk)[h]);
    }
  }

  /// kaon tags for the calibration check: the other detector alone, |n sigma(K)| < KCalTagNSig and
  /// |n sigma(pi)|, |n sigma(p)| >= KCalTagNSigOther
  template <typename T, typename C>
  void fillKaonCal(const T& trk, const C& col)
  {
    const auto tpc = nSigTpcRaw(trk);
    if (std::abs(tpc[kHypKa]) < KCalTagNSig && std::abs(tpc[kHypPi]) >= KCalTagNSigOther && std::abs(tpc[kHypPr]) >= KCalTagNSigOther) {
      fillNSigCal(trk, col, kCalKaTpcTag, kHypKa);
    }
    if (!trk.hasTOF()) {
      return;
    }
    const auto tof = nSigTofRaw(trk);
    if (std::abs(tof[kHypKa]) < KCalTagNSig && std::abs(tof[kHypPi]) >= KCalTagNSigOther && std::abs(tof[kHypPr]) >= KCalTagNSigOther) {
      fillNSigCal(trk, col, kCalKaTofTag, kHypKa);
    }
  }

  /// clean pions from K0S and clean protons from Lambda: 2D PID templates (samples 1 and 2)
  template <typename TTracks, typename V, typename C>
  void fillCleanTemplates(const V& v0, const C& col, int cls)
  {
    if (v0.v0Type() != cfgV0.cfgV0Type || v0.v0cosPA() < cfgV0.cfgV0CosPA || v0.v0radius() < cfgV0.cfgV0RadiusMin) {
      return;
    }
    const auto pos = v0.template posTrack_as<TTracks>();
    const auto neg = v0.template negTrack_as<TTracks>();
    auto fillDau = [&](const auto& d, int sample, int h) {
      const auto tof = nSigTof(d);
      qa.fill(HIST("hPid2D"), sample, h, d.pt(), d.hasTOF() ? tof[h] : -999.f, d.tpcSignal(), cls);
      if (cfgPidStudy) {
        qa.fill(HIST("pid/itsNSig"), h, d.pt(), nSigIts(d)[h], static_cast<int>(kNPidTruth) + 1, cls);
      }
    };
    if (std::abs(v0.mK0Short() - KMassK0s) < cfgV0.cfgK0sWindow && std::abs(v0.mLambda() - KMassLam) > cfgV0.cfgV0K0sRej &&
        std::abs(v0.mAntiLambda() - KMassLam) > cfgV0.cfgV0K0sRej) {
      qa.fill(HIST("hCandQa"), kCandK0sClean);
      fillDau(pos, 1, kHypPi);
      fillDau(neg, 1, kHypPi);
      for (const auto& d : {pos, neg}) {
        if (isTrackSelected(d, kVarNominal)) {
          fillNSigCal(d, col, kCalPiK0s, kHypPi);
        }
      }
    }
    float m = 0.f;
    const int sgn = selectLambda<TTracks>(v0, col, m);
    if (sgn != 0 && m >= KLamCleanMin && m < KLamCleanMax) {
      qa.fill(HIST("hCandQa"), kCandLamClean);
      fillDau(sgn > 0 ? pos : neg, 2, kHypPr);
      const auto& pr = sgn > 0 ? pos : neg;
      if (isTrackSelected(pr, kVarNominal)) {
        fillNSigCal(pr, col, kCalPrLam, kHypPr);
      }
    }
  }

  // ===========================================================================
  // Corrections: efficiency and fake maps
  // ===========================================================================
  static double mapValue(const TH3* h, float cent, float pt, float eta)
  {
    const int bx = std::clamp(h->GetXaxis()->FindFixBin(cent), 1, h->GetNbinsX());
    const int by = std::clamp(h->GetYaxis()->FindFixBin(pt), 1, h->GetNbinsY());
    const int bz = std::clamp(h->GetZaxis()->FindFixBin(eta), 1, h->GetNbinsZ());
    return h->GetBinContent(bx, by, bz);
  }

  /// weight w = (1 - fake) / eff (radialFlowDecorr.cxx); fake only if its map is in the calibration list;
  /// -1 if no usable efficiency
  float weightOf(int effSp, float cent, float pt, float eta)
  {
    if (!cfgEff) {
      return 1.f;
    }
    const TH3* h = effMap[effSp];
    if (!h) {
      return -1.f;
    }
    const double e = mapValue(h, cent, pt, eta);
    if (!(e > 0.) || !std::isfinite(e)) {
      return -1.f;
    }
    double fake = 0.;
    if (fakeMap[effSp]) {
      fake = std::clamp(mapValue(fakeMap[effSp], cent, pt, eta), 0., 1.);
    }
    const double w = (1. - fake) / e;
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
        return kEffPi;
      case PDG_t::kKPlus:
        return kEffKa;
      case PDG_t::kProton:
        return kEffPr;
      default:
        return -1;
    }
  }

  // ===========================================================================
  // Observables: spectra, mean pass and bootstrap sums
  // ===========================================================================
  /// unit-normalised spectra and reference [pT] per gap and subevent (Phase1_evt.C Fill_Evt)
  static void buildSpectra(const std::vector<SpEntry>& entries, EventSpectra& s)
  {
    s = EventSpectra{};
    std::array<std::array<std::array<double, rfsc::KNSp1D>, 2>, rfsc::KNGap> sw{};
    for (const auto& e : entries) {
      const int ib = rfsc::ptBin(e.pt);
      if (ib < 0 || std::abs(e.eta) >= rfsc::KPoiEtaMax) {
        continue;
      }
      const int h = e.eta < 0.f ? 0 : 1;
      for (int g = 0; g < rfsc::KNGap; ++g) {
        if (std::abs(e.eta) < rfsc::KEtaGap[g] / 2.) {
          continue;
        }
        if (e.sp == rfsc::kBulk && e.pt >= rfsc::KRefPtLo && e.pt < rfsc::KRefPtHi) {
          s.sumPt[g][h] += e.w * e.pt;
          s.sumW[g][h] += e.w;
          s.nRef[g][h] += 1.;
        }
        s.n[g][h][rfsc::idx(e.sp, ib)] += e.w;
        s.cnt[g][h][e.sp] += 1.;
        sw[g][h][e.sp] += e.w;
      }
    }
    for (int g = 0; g < rfsc::KNGap; ++g) {
      for (int h = 0; h < KNSides; ++h) {
        for (int a = 0; a < rfsc::KNSp1D; ++a) {
          s.pres[g][h][a] = s.cnt[g][h][a] >= rfsc::KMinNspec;
          for (int i = 0; i < rfsc::KNPt; ++i) {
            auto& n = s.n[g][h][rfsc::idx(a, i)];
            n = s.pres[g][h][a] ? n / sw[g][h][a] : 0.;
          }
        }
      }
      s.refOK[g] = s.nRef[g][0] >= rfsc::KMinNspec && s.nRef[g][1] >= rfsc::KMinNspec;
    }
  }

  /// mean pass of one event (Phase1_mean.C): <n_I>, <[pT]>, rescaling and boost responses
  static void fillMean(const std::vector<SpEntry>& entries, const EventSpectra& s, int bin1, std::array<MeanSet, rfsc::KNGap>& m)
  {
    const double y = static_cast<double>(bin1) + 0.5;
    // rescaled spectra (A+B), the pT window applied to the scaled pT
    std::array<std::array<std::array<double, rfsc::KDim1D>, KNKinShift>, rfsc::KNGap> c{};
    for (const auto& e : entries) {
      if (std::abs(e.eta) >= rfsc::KPoiEtaMax) {
        continue;
      }
      const double pt = e.pt;
      const double mT = std::sqrt(pt * pt + static_cast<double>(e.mass) * e.mass);
      const std::array<int, KNKinShift> b = {rfsc::ptBin(pt), rfsc::ptBin(pt * (1. + KKinEps)), rfsc::ptBin(pt * (1. - KKinEps)),
                                             rfsc::ptBin(pt + mT * KBstEps), rfsc::ptBin(pt - mT * KBstEps)};
      for (int g = 0; g < rfsc::KNGap; ++g) {
        if (std::abs(e.eta) < rfsc::KEtaGap[g] / 2.) {
          continue;
        }
        for (int k = 0; k < KNKinShift; ++k) {
          if (b[k] >= 0) {
            c[g][k][rfsc::idx(e.sp, b[k])] += e.w;
          }
        }
      }
    }
    for (int g = 0; g < rfsc::KNGap; ++g) {
      if (!s.refOK[g]) {
        continue;
      }
      m[g].refA->Fill(y, s.sumPt[g][0] / s.sumW[g][0]);
      m[g].refB->Fill(y, s.sumPt[g][1] / s.sumW[g][1]);
      for (int a = 0; a < rfsc::KNSp1D; ++a) {
        std::array<double, KNKinShift> sum{};
        for (int k = 0; k < KNKinShift; ++k) {
          for (int i = 0; i < rfsc::KNPt; ++i) {
            sum[k] += c[g][k][rfsc::idx(a, i)];
          }
        }
        if (s.cnt[g][0][a] + s.cnt[g][1][a] >= rfsc::KMinNspec && sum[1] > 0. && sum[2] > 0. && sum[0] > 0.) {
          for (int i = 0; i < rfsc::KNPt; ++i) {
            const int idx = rfsc::idx(a, i);
            m[g].kin0->Fill(idx + 0.5, y, c[g][0][idx] / sum[0]);
            m[g].kinD->Fill(idx + 0.5, y, (c[g][1][idx] / sum[1] - c[g][2][idx] / sum[2]) / (2. * KKinEps));
            if (sum[3] > 0. && sum[4] > 0.) {
              m[g].bstD->Fill(idx + 0.5, y, (c[g][3][idx] / sum[3] - c[g][4][idx] / sum[4]) / (2. * KBstEps));
            }
          }
        }
        for (int i = 0; i < rfsc::KNPt; ++i) {
          const int idx = rfsc::idx(a, i);
          if (s.pres[g][0][a]) {
            m[g].meanA->Fill(idx + 0.5, y, s.n[g][0][idx]);
          }
          if (s.pres[g][1][a]) {
            m[g].meanB->Fill(idx + 0.5, y, s.n[g][1][idx]);
          }
        }
      }
    }
  }

  /// Poisson multiplicities of the slots, seeded per event: slot 0 = 1
  static void slotMultiplicities(uint64_t seed, std::array<int, rfsc::KNSlot>& mult)
  {
    TRandom3 rng(static_cast<UInt_t>(seed & 0xFFFFFFFFu) | 1u); // o2-linter: disable=root/entity (Poisson replicas of the bootstrap, as in the model analysis)
    mult[0] = 1;
    for (int b = 1; b < rfsc::KNSlot; ++b) {
      mult[b] = rng.Poisson(1.);
    }
  }

  /// bootstrap sums of one event (Phase1_corr.C Fill_corr), class index from the 1% bin
  static void fillBootstrap(const EventSpectra& s, int bin1, const std::array<int, rfsc::KNSlot>& mult,
                            const std::array<TProfile*, rfsc::KNGap>& refA, const std::array<TProfile*, rfsc::KNGap>& refB,
                            std::array<SumSet, rfsc::KNGap>& set, bool fill2D)
  {
    const int cls = rfsc::classOfBin(bin1);
    const int z = bin1;
    if (cls < 0) {
      return;
    }
    std::vector<int> pairI;
    std::vector<int> pairJ;
    std::vector<double> pairNN;
    std::vector<int> presAa;
    std::vector<int> presAc;
    for (int g = 0; g < rfsc::KNGap; ++g) {
      if (!s.refOK[g] || !refA[g] || !refB[g]) {
        continue;
      }
      SumSet& sumSet = set[g];
      const double y = static_cast<double>(bin1) + 0.5;
      const double dA = s.sumPt[g][0] / s.sumW[g][0] - refA[g]->GetBinContent(refA[g]->FindBin(y));
      const double dB = s.sumPt[g][1] / s.sumW[g][1] - refB[g]->GetBinContent(refB[g]->FindBin(y));
      const double dd = dA * dB;
      const auto& nA = s.n[g][0];
      const auto& nB = s.n[g][1];
      const auto& pA = s.pres[g][0];
      const auto& pB = s.pres[g][1];
      const bool do2D = fill2D && sumSet.has2D;
      pairI.clear();
      pairJ.clear();
      pairNN.clear();
      presAa.clear();
      presAc.clear();
      if (do2D) {
        for (int a = 0; a < rfsc::KNSp2D; ++a) {
          if (!pA[a]) {
            continue;
          }
          for (int c = 0; c < rfsc::KNSp2D; ++c) {
            if (pB[c]) {
              presAa.push_back(a);
              presAc.push_back(c);
            }
          }
          for (int i = 0; i < rfsc::KNPt; ++i) {
            const int idxI = rfsc::idx(a, i);
            if (nA[idxI] == 0) {
              continue;
            }
            for (int c = 0; c < rfsc::KNSp2D; ++c) {
              if (!pB[c]) {
                continue;
              }
              for (int j = 0; j < rfsc::KNPt; ++j) {
                const int idxJ = rfsc::idx(c, j);
                if (nB[idxJ] == 0) {
                  continue;
                }
                pairI.push_back(idxI);
                pairJ.push_back(idxJ);
                pairNN.push_back(nA[idxI] * nB[idxJ]);
              }
            }
          }
        }
      }
      for (int b = 0; b < rfsc::KNSlot; ++b) {
        if (mult[b] == 0) {
          continue;
        }
        const double k = mult[b];
        sumSet.sg[rfsc::bsSc(b, cls)] += k * dd;
        sumSet.sc[rfsc::bsSc(b, cls)] += k;
        for (int a = 0; a < rfsc::KNSp1D; ++a) {
          if (pA[a]) {
            sumSet.pa[rfsc::bsSp(b, cls, a)] += k;
            sumSet.paz[rfsc::bsZSp(b, z, a)] += k;
            for (int i = 0; i < rfsc::KNPt; ++i) {
              const int idxI = rfsc::idx(a, i);
              const double n = nA[idxI];
              if (n == 0) {
                continue;
              }
              sumSet.ma[rfsc::bs1(b, cls, idxI)] += k * n;
              sumSet.ga[rfsc::bs1(b, cls, idxI)] += k * n * dB;
              sumSet.gaz[rfsc::bsZ1(b, z, idxI)] += k * n * dB;
            }
          }
          if (pB[a]) {
            sumSet.pb[rfsc::bsSp(b, cls, a)] += k;
            sumSet.pbz[rfsc::bsZSp(b, z, a)] += k;
            for (int i = 0; i < rfsc::KNPt; ++i) {
              const int idxI = rfsc::idx(a, i);
              const double n = nB[idxI];
              if (n == 0) {
                continue;
              }
              sumSet.mb[rfsc::bs1(b, cls, idxI)] += k * n;
              sumSet.gb[rfsc::bs1(b, cls, idxI)] += k * n * dA;
              sumSet.gbz[rfsc::bsZ1(b, z, idxI)] += k * n * dA;
            }
          }
        }
        if (!do2D) {
          continue;
        }
        for (size_t p = 0; p < presAa.size(); ++p) {
          sumSet.cn[rfsc::bsPr(b, cls, presAa[p], presAc[p])] += k;
          sumSet.cnz[rfsc::bsZPr(b, z, presAa[p], presAc[p])] += k;
        }
        for (size_t p = 0; p < pairNN.size(); ++p) {
          sumSet.nn[rfsc::bsNN(b, cls, pairI[p], pairJ[p])] += k * pairNN[p];
        }
      }
      for (const auto& h : sumSet.owners) {
        h->SetEntries(h->GetEntries() + 1.);
      }
    }
  }

  template <typename C>
  /// event seed of the Poisson bootstrap: run number and global BC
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

  /// mean pass of one event at level 0 (reco, entries) or 1 (generator, genEntries), every active variation
  void runMean(int level, int bin1)
  {
    for (int v = 0; v < kNVar; ++v) {
      if (!TESTBIT(varMask, v) || (level == 1 && v != kVarNominal)) {
        continue;
      }
      const auto& e = level == 0 ? entries[v] : genEntries;
      if (level == 0 && v == kVarVtxZ && e.empty()) {
        continue;
      }
      buildSpectra(e, spectra);
      fillMean(e, spectra, bin1, meanSets[level][v]);
    }
  }

  /// fluctuation pass of one event at level 0 (reco) or 1 (generator), every active variation
  void runFluc(int level, int bin1, uint64_t seed)
  {
    std::array<int, rfsc::KNSlot> mult{};
    slotMultiplicities(seed, mult);
    const bool fill2D = cfg2DFraction >= 1.f || static_cast<float>((seed >> 40) & 0xFFFFFF) / static_cast<float>(0x1000000) < cfg2DFraction; // NOLINT(readability-magic-numbers)
    for (int v = 0; v < kNVar; ++v) {
      if (!TESTBIT(varMask, v) || (level == 1 && v != kVarNominal)) {
        continue;
      }
      const auto& e = level == 0 ? entries[v] : genEntries;
      if (level == 0 && v == kVarVtxZ && e.empty()) {
        continue;
      }
      buildSpectra(e, spectra);
      if (level == 0 && v == kVarNominal) {
        fillPresenceQa(spectra);
        if (spectra.refOK[0]) {
          qa.fill(HIST("hEvCutFlow"), kEvRefOK);
        }
      }
      fillBootstrap(spectra, bin1, mult, calRefA[level][v], calRefB[level][v], sums[level][v], fill2D);
    }
  }

  // ===========================================================================
  // Table joins
  // ===========================================================================
  // [myPIDTask] centrality tables of the estimators of cfgCentralityChoice (FT0C, FT0M)
  using Colls = soa::Join<aod::Collisions, aod::EvSels, aod::Mults, aod::CentFT0Cs, aod::CentFT0Ms>;
  Filter collisionFilter = nabs(aod::collision::posZ) < cfgEvSel.cfgVtxZCut.node();
  using CollsSel = soa::Filtered<Colls>;
  // MC (radialFlowDecorr.cxx): the reco collisions of one MC collision
  using CollsMc = soa::Join<Colls, aod::McCollisionLabels>;
  using McRecoColls = soa::SmallGroups<CollsMc>;
  using TracksFull = soa::Join<aod::Tracks, aod::TracksExtra, aod::TrackSelection, aod::TracksDCA,
                               aod::pidTPCFullPi, aod::pidTPCFullKa, aod::pidTPCFullPr,
                               aod::pidTOFFullPi, aod::pidTOFFullKa, aod::pidTOFFullPr>;
  using TracksQa = soa::Join<TracksFull, aod::pidTOFbeta>; // [myPIDTask] beta for the QA
  using TracksMc = soa::Join<TracksFull, aod::McTrackLabels>;

  Preslice<TracksMc> tracksPerColl = aod::track::collisionId;

  // ===========================================================================
  // Histogram declarations
  // ===========================================================================
  /// pT edges of the PID scheme study (fine at low pT, where the schemes differ)
  static std::vector<double> pidStudyPtEdges()
  {
    return {0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0, 15.0};
  }

  void declareQaHists()
  {
    qa.add("hEvCutFlow", ";cut;events", kTH1D, {{static_cast<int>(kNEvCut), -0.5, static_cast<double>(kNEvCut) - 0.5}});
    qa.add("hCandQa", ";;clean V0s", kTH1D, {{static_cast<int>(kNCandQa), -0.5, static_cast<double>(kNCandQa) - 0.5}});
    qa.add("hCent", ";FT0C centrality (%);events", kTH1D, {{100, 0., 100.}});
    qa.add("hVtxZ", ";z_{vtx} (cm);events", kTH1D, {{100, -12.5, 12.5}});
    qa.add("hOccupancy", ";trackOccupancyInTimeRange;events", kTH1D, {{100, 0., 10000.}});
    qa.add("hVtxSplit", ";z_{vtx}^{reco} - z_{vtx}^{MC} (cm);type (single, split best, split other)", kTH2F, {{100, -0.5, 0.5}, {kNVtxQa, -0.5, static_cast<double>(kNVtxQa) - 0.5}});
    qa.add("hTrkPtEta", ";p_{T} (GeV/c);#eta", kTH2D, {{100, 0., 10.}, {16, -0.8, 0.8}});
    qa.add("hNsp", ";species;subevents with the species present (nominal, gap 0)", kTH1D, {{rfsc::KNSp1D, -0.5, rfsc::KNSp1D - 0.5}});
    qa.add("hNspOne", ";species;subevents with exactly one (not present)", kTH1D, {{rfsc::KNSp1D, -0.5, rfsc::KNSp1D - 0.5}});
    qa.add("hPid2D", ";sample (incl, K0S #pi, #Lambda p, MC K);hypothesis (#pi, K, p);p_{T} (GeV/c);n#sigma_{TOF};TPC dE/dx;class", kTHnSparseF,
           {{4, -0.5, 3.5}, {3, -0.5, 2.5}, {30, 0.2, 5.0}, {100, -10., 10.}, {140, 20., 160.}, {rfsc::KNCls, -0.5, rfsc::KNCls - 0.5}});
    if (cfgPidStudy) {
      const AxisSpec schAx{kNSch, -0.5, static_cast<double>(kNSch) - 0.5, "PID scheme (box, Anne, comb, box+ITS, comb+ITS, 2#sigma+ITS, 3#sigma, 3#sigma+ITS, nominal)"};
      const AxisSpec ptPidAx{pidStudyPtEdges(), "p_{T} (GeV/c)"};
      const AxisSpec clsAx{rfsc::KNCls, -0.5, rfsc::KNCls - 0.5, "class"};
      qa.add("pid/data", ";scheme;hypothesis (#pi, K, p);p_{T};class", kTHnSparseF, {schAx, {kNHyp, -0.5, static_cast<double>(kNHyp) - 0.5}, ptPidAx, clsAx});
      // n sigma_ITS of the hypothesis of kSchNom3 (no ITS cut): MC truth 0-3 as pid/mc, 4 data; 5 clean K0S pions
      // and Lambda protons (fillCleanTemplates, data and MC)
      qa.add("pid/itsNSig", ";hypothesis (#pi, K, p);p_{T};n#sigma_{ITS};truth (prim, weak decay, material, wrong, data, clean V0 daughter);class", kTHnSparseF,
             {{kNHyp, -0.5, static_cast<double>(kNHyp) - 0.5}, ptPidAx, {100, -10., 10.}, {kNPidTruth + 2, -0.5, static_cast<double>(kNPidTruth) + 1.5}, clsAx});
    }
    // PID calibration check: n sigma of the true species for clean / tagged samples (mean and width from fits offline)
    qa.add("pidCal/nSig", ";sample (K0S #pi, #Lambda p, TOF-tagged K, TPC-tagged K);detector (TPC, TOF);p (GeV/c; TPC: inner param);|#eta|;centrality (%);z_{vtx} (cm);N_{PV tracks};occupancy;n#sigma", kTHnSparseF,
           {{kNCalSample, -0.5, static_cast<double>(kNCalSample) - 0.5}, {2, -0.5, 1.5}, {{0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1.0, 1.2, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0}, "p"}, {4, 0., 0.8}, {{0., 5., 10., 20., 30., 40., 50., 60., 70., 80.}, "cent"}, {8, -10., 10.}, {{0., 250., 500., 1000., 1500., 2000., 2500., 3000., 4000., 6000.}, "nPV"}, {{0., 500., 1000., 2000., 4000., 8000., 15000., 100000.}, "occ"}, {240, -6., 6.}});
    qa.add("hDcaXyProton", ";p_{T} (GeV/c);DCA_{xy} (cm);class", kTH3F, {{13, 0.2, 1.5}, {200, -1., 1.}, {rfsc::KNCls, -0.5, rfsc::KNCls - 0.5}});
    qa.add("hDcaXyAntiProton", ";p_{T} (GeV/c);DCA_{xy} (cm);class", kTH3F, {{13, 0.2, 1.5}, {200, -1., 1.}, {rfsc::KNCls, -0.5, rfsc::KNCls - 0.5}});
    // ITS-only tracks: n sigma_ITS of every hypothesis before the identification, DCAxy of the identified ones
    qa.add("hItsOnlyNSig", ";hypothesis (#pi, K, p);p_{T} (GeV/c);n#sigma_{ITS};class", kTHnSparseF,
           {{kNHyp, -0.5, static_cast<double>(kNHyp) - 0.5}, {16, 0.1, 0.9}, {100, -10., 10.}, {rfsc::KNCls, -0.5, rfsc::KNCls - 0.5}});
    qa.add("hItsOnlyDcaXy", ";hypothesis (#pi, K, p);p_{T} (GeV/c);DCA_{xy} (cm);charge (+, -)", kTHnSparseF,
           {{kNHyp, -0.5, static_cast<double>(kNHyp) - 0.5}, {16, 0.1, 0.9}, {200, -1., 1.}, {2, -0.5, 1.5}});
    auto* hEv = qa.get<TH1>(HIST("hEvCutFlow")).get();
    const std::array<const char*, kNEvCut> evLab = {"all", "sel8", "vtxZ", "goodZvtx", "sameBunch", "timeRange", "itsLayers", "cent<80", "noCalib", "refOK(g0)"};
    for (int b = 0; b < kNEvCut; ++b) {
      hEv->GetXaxis()->SetBinLabel(b + 1, evLab[b]);
    }
    auto* hC = qa.get<TH1>(HIST("hCandQa")).get();
    const std::array<const char*, kNCandQa> cLab = {"clean K0S", "clean #Lambda"};
    for (int b = 0; b < kNCandQa; ++b) {
      hC->GetXaxis()->SetBinLabel(b + 1, cLab[b]);
    }
  }

  void declareMcEffHists()
  {
    // pT axis to cfgEffPtMax (15 GeV/c), beyond the 10 GeV/c of the analysis
    std::vector<double> ptEff = {0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.2, 1.5, 1.8, 2.1, 2.4, 3.0, 4.0, 5.0, 7.0, 10.0, 12.0, 15.0};
    ptEff.front() = std::min(ptEff.front(), static_cast<double>(cfgTrk.cfgEffPtMin.value));
    ptEff.back() = std::max(ptEff.back(), static_cast<double>(cfgTrk.cfgEffPtMax.value));
    const AxisSpec centAx{{0., 10., 20., 30., 40., 50., 60., 70., 80.}, "centrality (%)"};
    const AxisSpec ptAx{ptEff, "p_{T} (GeV/c)"};
    const AxisSpec etaAx{16, -0.8, 0.8, "#eta"};
    for (int s = 0; s < kNEff; ++s) {
      effGen[s] = qa.add<TH3>(Form("eff/gen_%s", KEffName[s]), ";centrality;p_{T};#eta", kTH3F, {centAx, ptAx, etaAx});
      for (int c = 0; c < kNCat; ++c) {
        // reco (matched true primaries) at MC pT and eta; the other categories at reco pT and eta
        effReco[c][s] = qa.add<TH3>(Form("eff/%s_%s", KCatName[c], KEffName[s]), ";centrality;p_{T};#eta", kTH3F, {centAx, ptAx, etaAx});
      }
    }
    qa.add("eff/hTrackOrigin", ";p_{T} (GeV/c);origin (primary, secondary, other coll., no label)", kTH2F, {ptAx, {kNOrigin, -0.5, static_cast<double>(kNOrigin) - 0.5}});
    qa.add("eff/dcaXyProtonOrigin", ";p_{T};DCA_{xy} (cm);origin (0 primary, 1 weak decay, 2 material)", kTH3F, {{13, 0.2, 1.5}, {200, -1., 1.}, {3, -0.5, 2.5}});
    qa.add("eff/dcaXyAntiProtonOrigin", ";p_{T};DCA_{xy} (cm);origin (0 primary, 1 weak decay, 2 material)", kTH3F, {{13, 0.2, 1.5}, {200, -1., 1.}, {3, -0.5, 2.5}});
    // ITS-only true primary protons before the identification: MC pT, reco pT, n sigma_ITS(p), n sigma_ITS(K), cut stage
    qa.add("eff/itsOnlyTrueProton", ";p_{T}^{MC};p_{T}^{reco};n#sigma_{ITS}(p);n#sigma_{ITS}(K);n#sigma_{ITS}(p) at corrected p_{T};stage (all, quality, itsNCls, DCA)", kTHnSparseF,
           {{16, 0.1, 0.9}, {34, 0.05, 0.9}, {80, -10., 10.}, {80, -10., 10.}, {80, -10., 10.}, {4, -0.5, 3.5}});
    // pT-shift map of the ITS-only protons (makeCalib: hItsOnlyPtShift_proton)
    qa.add("eff/itsOnlyPtShiftPr", ";p_{T}^{reco} (GeV/c);p_{T}^{MC} - p_{T}^{reco} (GeV/c)", kTProfile, {{36, 0.1, 1.0}});
    // ITS-only identified tracks: DCAxy by origin (0 primary, 1 weak decay, 2 material, 3 other species, other collision or no label)
    qa.add("eff/itsOnlyDcaXyOrigin", ";hypothesis (#pi, K, p);p_{T};DCA_{xy} (cm);origin;charge (+, -)", kTHnSparseF,
           {{kNHyp, -0.5, static_cast<double>(kNHyp) - 0.5}, {16, 0.1, 0.9}, {200, -1., 1.}, {4, -0.5, 3.5}, {2, -0.5, 1.5}});
    if (cfgPidStudy) {
      const AxisSpec schAx{kNSch, -0.5, static_cast<double>(kNSch) - 0.5, "PID scheme (box, Anne, comb, box+ITS, comb+ITS, 2#sigma+ITS, 3#sigma, 3#sigma+ITS, nominal)"};
      const AxisSpec ptPidAx{pidStudyPtEdges(), "p_{T} (GeV/c)"};
      const AxisSpec clsAx{rfsc::KNCls, -0.5, rfsc::KNCls - 0.5, "class"};
      // truth of an identified track: 0 true species primary, 1 true species from weak decay, 2 true species from
      // material, 3 other species or other collision or no label
      qa.add("pid/mc", ";scheme;hypothesis (#pi, K, p);p_{T};truth;class", kTHnSparseF,
             {schAx, {kNHyp, -0.5, static_cast<double>(kNHyp) - 0.5}, ptPidAx, {kNPidTruth, -0.5, static_cast<double>(kNPidTruth) - 0.5}, clsAx});
      qa.add("pid/mcGen", ";species (#pi, K, p);p_{T};class", kTH3F, {{kNHyp, -0.5, static_cast<double>(kNHyp) - 0.5}, ptPidAx, clsAx});
    }
  }

  void declareMeanHists(int level)
  {
    const char* lv = level == 0 ? "reco" : "gen";
    for (int v = 0; v < kNVar; ++v) {
      if (!TESTBIT(varMask, v)) {
        continue;
      }
      for (int g = 0; g < rfsc::KNGap; ++g) {
        MeanSet& m = meanSets[level][v][g];
        const std::string sfx = Form("_%s_v%d_g%d", lv, v, g);
        const AxisSpec yAx{rfsc::KNBin1, 0., static_cast<double>(rfsc::KNBin1), "centrality bin (%)"};
        const AxisSpec iAx{rfsc::KDim1D, 0., static_cast<double>(rfsc::KDim1D), "I = (species, p_{T})"};
        m.refA = means.add<TProfile>("pRefA" + sfx, ";centrality;<[p_{T}]_{A}>", kTProfile, {yAx});
        m.refB = means.add<TProfile>("pRefB" + sfx, ";centrality;<[p_{T}]_{B}>", kTProfile, {yAx});
        m.meanA = means.add<TProfile2D>("pMeanA" + sfx, ";I;centrality", kTProfile2D, {iAx, yAx});
        m.meanB = means.add<TProfile2D>("pMeanB" + sfx, ";I;centrality", kTProfile2D, {iAx, yAx});
        m.kin0 = means.add<TProfile2D>("pRescaleShapeAB" + sfx, ";I;centrality", kTProfile2D, {iAx, yAx});
        m.kinD = means.add<TProfile2D>("pRescaleResp" + sfx, ";I;centrality", kTProfile2D, {iAx, yAx});
        m.bstD = means.add<TProfile2D>("pBoostResp" + sfx, ";I;centrality", kTProfile2D, {iAx, yAx});
      }
    }
  }

  double* addSum(HistogramRegistry& reg, SumSet& s, const std::string& name, int64_t len)
  {
    auto h = reg.add<TH1>(name, name.c_str(), kTH1D, {{static_cast<int>(len), 0., static_cast<double>(len)}});
    s.owners.push_back(h);
    auto* hd = dynamic_cast<TH1D*>(h.get());
    if (!hd) {
      LOGF(fatal, "radialFlowSpeciesCov: %s is not a TH1D", name);
    }
    return hd->GetArray() + 1; // index + 1 = bin
  }

  void declareSums(int level)
  {
    const char* lv = level == 0 ? "reco" : "gen";
    for (int v = 0; v < kNVar; ++v) {
      if (!TESTBIT(varMask, v) || (level == 1 && v != kVarNominal)) {
        continue;
      }
      HistogramRegistry& reg = v == kVarNominal ? sumsNom : sumsVar;
      for (int g = 0; g < rfsc::KNGap; ++g) {
        SumSet& s = sums[level][v][g];
        const std::string sfx = Form("_%s_v%d_g%d", lv, v, g);
        s.has2D = v == kVarNominal;
        if (s.has2D) {
          s.nn = addSum(reg, s, "bsNN" + sfx, rfsc::KLenNN);
          s.cn = addSum(reg, s, "bsCn" + sfx, rfsc::KLenPr);
          s.cnz = addSum(reg, s, "bsCnZ" + sfx, rfsc::KLenZPr);
        }
        s.ma = addSum(reg, s, "bsMA" + sfx, rfsc::KLen1);
        s.mb = addSum(reg, s, "bsMB" + sfx, rfsc::KLen1);
        s.ga = addSum(reg, s, "bsGA" + sfx, rfsc::KLen1);
        s.gb = addSum(reg, s, "bsGB" + sfx, rfsc::KLen1);
        s.pa = addSum(reg, s, "bsPA" + sfx, rfsc::KLenSp);
        s.pb = addSum(reg, s, "bsPB" + sfx, rfsc::KLenSp);
        s.sg = addSum(reg, s, "bsSg" + sfx, rfsc::KLenSc);
        s.sc = addSum(reg, s, "bsSc" + sfx, rfsc::KLenSc);
        s.gaz = addSum(reg, s, "bsGAz" + sfx, rfsc::KLenZ1);
        s.gbz = addSum(reg, s, "bsGBz" + sfx, rfsc::KLenZ1);
        s.paz = addSum(reg, s, "bsPAz" + sfx, rfsc::KLenZSp);
        s.pbz = addSum(reg, s, "bsPBz" + sfx, rfsc::KLenZSp);
      }
    }
  }

  // [myPIDTask] histograms of processBeforeSelection (names of myPIDTask.cxx)
  void declareBeforeSelectionHists()
  {
    // BEFORE EVENT SELECTIONS
    histos.add("BeforeEventSelection/vertexZ", "Vertex Z;z_{vtx} (cm);Number of collisions", kTH1F, {{200, -20., 20.}});
    histos.add("BeforeEventSelection/centrality", "Centrality;Centrality (%);Number of collisions", kTH1F, {{101, -0.5, 100.5}});
    histos.add("BeforeEventSelection/tracksize", "Track multiplicity;N_{tracks};Number of collisions", kTH1F, {{4000, 0., 4000.}});
    histos.add("BeforeEventSelection/vertexZ_tracksize", "Vertex Z vs multiplicity;z_{vtx} (cm);N_{tracks}", kTH2F, {{200, -20., 20.}, {4000, 0., 4000.}});
    // BEFORE TRACK SELECTIONS AFTER EVENT SELECTION
    histos.add("BeforeSelection/vertexZ", "Vertex Z after event selection;z_{vtx} (cm);Number of collisions", kTH1F, {{200, -20., 20.}});
    histos.add("BeforeSelection/eta", "eta", kTH1F, {{100, -2., 2.}});
    histos.add("BeforeSelection/pt", "Transverse momentum;p_{T} (GeV/c);Number of tracks", kTH1F, {{200, 0., 20.}});
    histos.add("BeforeSelection/phi", "Azimuthal angle;#varphi (rad);Number of tracks", kTH1F, {{100, 0., 6.283185}});
    histos.add("BeforeSelection/centrality", "Centrality;Centrality (%);Number of collisions", kTH1F, {{101, -0.5, 100.5}});
    histos.add("BeforeSelection/tracksize", "tracksize;tracksize;entries", kTH1F, {{4000, 0., 4000.}});
    histos.add("BeforeSelection/multNtrackPV", "Ntrackpv;Ntrackpv;entries", kTH1F, {{4000, 0., 4000.}});
    histos.add("BeforeSelection/tracksize_PVtracks", "PV tracks vs tracksize; NtrackPV;tracksize", kTH2F, {{4000, 0., 4000.}, {4000, 0., 4000.}});
    histos.add("BeforeSelection/tracksize_centrality", "N_{tracks} vs centrality;Centrality (%);N_{tracks}", kTH2F, {{101, -0.5, 100.5}, {4000, 0., 4000.}});
    // AFTER TRACK SELECTION
    histos.add("AfterSelection/tracksize", "tracksize;tracksize;entries", kTH1F, {{4000, 0., 4000.}});
    histos.add("AfterSelection/multNtrackPV", "Ntrackpv;Ntrackpv;entries", kTH1F, {{4000, 0., 4000.}});
    histos.add("AfterSelection/tracksize_PVtracks", "PV tracks vs tracksize; NtrackPV;tracksize", kTH2F, {{4000, 0., 4000.}, {4000, 0., 4000.}});
    histos.add("AfterSelection/tracksize_centrality", "N_{tracks} vs centrality;Centrality (%);N_{tracks}", kTH2F, {{101, -0.5, 100.5}, {4000, 0., 4000.}});
    histos.add("AfterSelection/pt", "Transverse momentum;p_{T} (GeV/c);Number of tracks", kTH1F, {{200, 0., 20.}});
    histos.add("AfterSelection/phi", "Azimuthal angle;#varphi (rad);Number of tracks", kTH1F, {{100, 0., 6.283185}});
    histos.add("AfterSelection/eta", "eta", kTH1F, {{100, -2., 2.}});
    histos.add("tracktime", "tracktime", kTH1F, {{200, -50., 50.}});
    // PID QA before and after the track selection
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
    // identified particles after the selection (nominal PID of this task)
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
  // CCDB helpers: calibration list, ITS-only pT shift, PID recentring maps
  // ===========================================================================
  TList* fetchCalib(const std::string& path, int64_t now)
  {
    if (!cfgLocalCalibFile.value.empty()) {
      std::unique_ptr<TFile> f(TFile::Open(cfgLocalCalibFile.value.c_str(), "READ"));
      if (!f || f->IsZombie()) {
        LOGF(warning, "radialFlowSpeciesCov: cannot open local calibration file %s", cfgLocalCalibFile.value);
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
    return ccdb->getForTimeStamp<TList>(path, now);
  }

  /// pT-shift map of the ITS-only protons from the calibration list; without it no ITS-only proton is identified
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

  /// recentring maps (cfgPidRec 1: pidRecMu1_/pidRecSig1_<det>_<hyp>_<var|all> TH1; 2: pidRecMu_/pidRecSig_<det>_<hyp> THnF)
  void loadPidRec(int64_t now)
  {
    const std::string& path = cfgPidRecFile.value;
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
      ccdb->setURL(cfgCCDBurl.value);
      ccdb->setFatalWhenNull(false);
      l = ccdb->getForTimeStamp<TList>(path, now);
    }
    if (!l) {
      LOGF(fatal, "radialFlowSpeciesCov: cfgPidRec = %d but no TList 'pidRec' at %s", cfgPidRec.value, path);
      return;
    }
    for (int d = 0; d < KNDet; ++d) {
      for (int h = 0; h < kNHyp; ++h) {
        const std::string tag = std::string(KRecDetName[d]) + "_" + KRecHypName[h];
        if (cfgPidRec.value == kPidRecMultiDim) {
          pidRecMu[d][h] = dynamic_cast<THnF*>(l->FindObject(("pidRecMu_" + tag).c_str()));
          pidRecSig[d][h] = dynamic_cast<THnF*>(l->FindObject(("pidRecSig_" + tag).c_str()));
          if (!pidRecMu[d][h] || !pidRecSig[d][h]) {
            LOGF(fatal, "radialFlowSpeciesCov: recentring map %s missing", tag);
          }
          continue;
        }
        for (int k = 0; k <= kNRecVar; ++k) {
          const std::string v = k < kNRecVar ? KRecVarName[k] : "all";
          std::string tagV = tag;
          tagV += "_";
          tagV += v;
          pidRecMu1[d][h][k] = dynamic_cast<TH1*>(l->FindObject(("pidRecMu1_" + tagV).c_str()));
          pidRecSig1[d][h][k] = dynamic_cast<TH1*>(l->FindObject(("pidRecSig1_" + tagV).c_str()));
          if (!pidRecMu1[d][h][k] || !pidRecSig1[d][h][k]) {
            LOGF(fatal, "radialFlowSpeciesCov: factorised recentring map %s_%s missing", tag, v);
          }
        }
      }
    }
  }

  void loadCalib(const std::string& path, int level, int64_t now)
  {
    TList* l = fetchCalib(path, now);
    if (!l) {
      LOGF(warning, "radialFlowSpeciesCov: no calibration list at %s; the fluctuation pass skips all events (QA bin noCalib)", path);
      return;
    }
    const std::array<const char*, 2> lv = {"reco", "gen"};
    bool ok = true;
    for (int lev = 0; lev <= level; ++lev) {
      for (int v = 0; v < kNVar; ++v) {
        if (!TESTBIT(varMask, v) || (lev == 1 && v != kVarNominal)) {
          continue;
        }
        for (int g = 0; g < rfsc::KNGap; ++g) {
          calRefA[lev][v][g] = dynamic_cast<TProfile*>(l->FindObject(Form("pRefA_%s_v%d_g%d", lv[lev], v, g)));
          calRefB[lev][v][g] = dynamic_cast<TProfile*>(l->FindObject(Form("pRefB_%s_v%d_g%d", lv[lev], v, g)));
          if (!calRefA[lev][v][g] || !calRefB[lev][v][g]) {
            LOGF(warning, "radialFlowSpeciesCov: mean [pT] map of level %s, variation %s, gap %d missing", lv[lev], KVarName[v], g);
            ok = ok && v != kVarNominal;
          }
        }
      }
    }
    if (cfgEff) {
      for (int s = 0; s < kNEff; ++s) {
        effMap[s] = dynamic_cast<TH3*>(l->FindObject(Form("hEff_%s", KEffName[s])));
        if (!effMap[s]) {
          LOGF(warning, "radialFlowSpeciesCov: efficiency map hEff_%s missing; such particles are skipped", KEffName[s]);
        }
        fakeMap[s] = dynamic_cast<TH3*>(l->FindObject(Form("hFake_%s", KEffName[s])));
        if (!fakeMap[s]) {
          LOGF(warning, "radialFlowSpeciesCov: fake map hFake_%s missing; weights use the efficiency only", KEffName[s]);
        }
      }
    }
    calibLoaded = ok;
  }

  // ===========================================================================
  // Initialisation
  // ===========================================================================
  void init(InitContext&)
  {
    varMask = static_cast<uint32_t>(cfgVarMask.value) | 1u;
    const bool runCutQA = doprocessCutQA;
    const bool runMcEff = doprocessMcEff;
    const bool runDataMean = doprocessDataMean;
    const bool runMcMean = doprocessMcMean;
    const bool runDataFluc = doprocessDataFluc;
    const bool runMcFluc = doprocessMcFluc;
    if (runMcEff || runMcMean || runMcFluc) {
      o2::aod::ITSResponse::setMCDefaultParameters(); // ITS cluster-size response of the MC (pidITS.cxx)
    }
    const bool fluc = runDataFluc || runMcFluc;
    const bool mean = runDataMean || runMcMean;
    if (fluc || runMcEff) {
      ccdb->setURL(cfgCCDBurl.value);
      ccdb->setCaching(true);
      ccdb->setLocalObjectValidityChecking();
      ccdb->setFatalWhenNull(false);
    }
    const int64_t now = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
    ccdb->setCreatedNotAfter(now);
    declareQaHists();
    if (cfgPidRec.value != 0) {
      loadPidRec(now);
    }
    if (cfgPid.cfgItsOnlyPtMax.value.size() >= static_cast<size_t>(kNHyp) && cfgPid.cfgItsOnlyPtMax.value[kHypPr] > 0.f) {
      if (cfgLocalCalibFile.value.empty()) {
        ccdb->setURL(cfgCCDBurl.value);
        ccdb->setFatalWhenNull(false);
      }
      loadItsPtShift(runMcFluc ? cfgCalibPathMc.value : cfgCalibPath.value, now);
    }
    if (doprocessBeforeSelection) {
      declareBeforeSelectionHists();
    }
    if (runMcEff) {
      declareMcEffHists();
    }
    if (mean) {
      declareMeanHists(0);
      if (runMcMean) {
        declareMeanHists(1);
      }
    }
    if (fluc) {
      declareSums(0);
      if (runMcFluc) {
        declareSums(1);
      }
      loadCalib(runMcFluc ? cfgCalibPathMc.value : cfgCalibPath.value, runMcFluc ? 1 : 0, now);
      qa.add("layout", "layout", kTH1D, {{1, 0., 1.}});
      qa.get<TH1>(HIST("layout"))->SetTitle(rfsc::layoutString().c_str());
    } else if (cfgEff && (mean || runCutQA)) {
      ccdb->setURL(cfgCCDBurl.value);
      ccdb->setFatalWhenNull(false);
      loadCalib(cfgCalibPath.value, 0, now);
    }
  }

  // ===========================================================================
  // Helpers of the process functions
  // ===========================================================================
  /// reco particles of every active variation: global tracks (bulk, reference, identified hadrons, proton
  /// cross-checks) and ITS-only tracks (identified hadrons only); FillQa: track QA of the QA pass
  template <bool FillQa, typename TTracks, typename C>
  void collectEntries(const C& col, int bin1, const TTracks& tracks, std::array<std::vector<SpEntry>, kNVar>& out)
  {
    for (size_t v = 0; v < out.size(); ++v) {
      out[v].clear();
    }
    const float cent = static_cast<float>(bin1) + 0.5f;
    const int cls = rfsc::classOfBin(bin1);
    const std::array<float, kNHyp> hypMass = {static_cast<float>(KMassPi), static_cast<float>(KMassKa), static_cast<float>(KMassPr)};
    const std::array<int, kNHyp> hypSp = {rfsc::kPion, rfsc::kKaon, rfsc::kProton};
    const std::array<int, kNHyp> hypEff = {kEffPi, kEffKa, kEffPr};

    // ---- charged tracks: global tracks (bulk, reference, identified) and ITS-only tracks (identified only)
    for (const auto& trk : tracks) {
      const bool hasTpc = trk.hasTPC();
      for (int v = 0; v < kNVar; ++v) {
        if (!TESTBIT(varMask, v)) {
          continue;
        }
        if (v == kVarVtxZ && std::abs(col.posZ()) >= KVarVtxZ) {
          continue;
        }
        int hyp = -1;
        float pt = trk.pt(); // ITS-only: pT of the identified hypothesis (protons corrected)
        if (hasTpc) {
          if (!isTrackSelected(trk, v)) {
            continue;
          }
          hyp = hadronOfVariation(trk, v);
        } else {
          if (!isItsOnlySelected(trk, v)) {
            continue;
          }
          hyp = itsOnlyHadron(trk, v, pt);
          if (FillQa && v == kVarNominal) {
            const auto its = nSigItsOnly(trk);
            for (int h = 0; h < kNHyp; ++h) {
              qa.fill(HIST("hItsOnlyNSig"), h, itsOnlyPt(trk, h), its[h], cls);
            }
          }
          if (hyp < 0) {
            continue;
          }
        }
        const float eta = trk.eta();
        const bool passDca = std::abs(trk.dcaXY()) < dcaXyMax(pt, v);
        if (FillQa && v == kVarNominal && !hasTpc) {
          qa.fill(HIST("hItsOnlyDcaXy"), hyp, pt, trk.dcaXY(), trk.sign() > 0 ? 0 : 1);
        }
        if (FillQa && v == kVarNominal && hasTpc) {
          if (passDca) {
            qa.fill(HIST("hTrkPtEta"), pt, eta);
            fillKaonCal(trk, col);
          }
          if (hyp == kHypPr && pt < cfgPid.cfgDcaSpPtMax + 0.5f) {
            if (trk.sign() > 0) {
              qa.fill(HIST("hDcaXyProton"), pt, trk.dcaXY(), cls);
            } else {
              qa.fill(HIST("hDcaXyAntiProton"), pt, trk.dcaXY(), cls);
            }
          }
          if (passDca) {
            const auto tof = nSigTof(trk);
            for (int h = 0; h < kNHyp; ++h) {
              qa.fill(HIST("hPid2D"), 0, h, pt, trk.hasTOF() ? tof[h] : -999.f, trk.tpcSignal(), cls);
            }
            if (cfgPidStudy) {
              for (int s = 0; s < kNSch; ++s) {
                const int hs = identifyScheme(trk, s);
                if (hs >= 0) {
                  qa.fill(HIST("pid/data"), s, hs, pt, cls);
                }
              }
              const int h3 = identifyScheme(trk, kSchNom3);
              if (h3 >= 0) {
                qa.fill(HIST("pid/itsNSig"), h3, pt, nSigIts(trk)[h3], static_cast<int>(kNPidTruth), cls);
              }
            }
          }
        }
        if (passDca) {
          const float wb = hasTpc ? weightOf(kEffBulk, cent, pt, eta) : 0.f;
          if (wb > 0.f) {
            out[v].push_back(makeEntry(rfsc::kBulk, pt, eta, wb, static_cast<float>(KMassPi)));
          }
          if (hyp >= 0) {
            const float w = weightOf(hypEff[hyp], cent, pt, eta);
            if (w > 0.f) {
              SpEntry e = makeEntry(hypSp[hyp], pt, eta, w, hypMass[hyp]);
              out[v].push_back(e);
              if (hyp == kHypPr && trk.sign() < 0) {
                e.sp = rfsc::kAntiProton;
                out[v].push_back(e);
              }
              if (hyp == kHypPr && pt < cfgPid.cfgDcaSpPtMax) {
                e.sp = rfsc::kProtonDcaCore;
                out[v].push_back(e);
              }
            }
          }
        } else if (hyp == kHypPr && pt < cfgPid.cfgDcaSpPtMax && std::abs(trk.dcaXY()) >= cfgPid.cfgDcaTailMin && std::abs(trk.dcaXY()) < cfgPid.cfgDcaTailMax) {
          const float w = weightOf(kEffPr, cent, pt, eta);
          if (w > 0.f) {
            out[v].push_back(makeEntry(rfsc::kProtonDcaTail, pt, eta, w, hypMass[hyp]));
          }
        }
      }
    }
  }

  /// generator-level entries of the analysis: charged physical primaries (bulk and reference),
  /// pions, kaons, protons and the proton cross-checks
  template <typename TParts>
  void collectGenEntries(const TParts& parts, std::vector<SpEntry>& e)
  {
    e.clear();
    for (const auto& p : parts) {
      if (!p.isPhysicalPrimary() || std::abs(p.eta()) >= cfgTrk.cfgCutEta) {
        continue;
      }
      const int code = p.pdgCode();
      const int a = std::abs(code);
      const float pt = p.pt();
      const float eta = p.eta();
      const auto* info = pdg->GetParticle(code);
      const bool charged = info && std::abs(info->Charge()) > 0.;
      const bool isBulk = charged && pt >= cfgTrk.cfgPtMin && pt < cfgTrk.cfgPtMax;
      if (isBulk) {
        e.push_back(makeEntry(rfsc::kBulk, pt, eta, 1.f, static_cast<float>(KMassPi)));
      }
      if (a == PDG_t::kPiPlus || a == PDG_t::kKPlus || a == PDG_t::kProton) {
        const int sp = a == PDG_t::kPiPlus ? rfsc::kPion : (a == PDG_t::kKPlus ? rfsc::kKaon : rfsc::kProton);
        const float m = a == PDG_t::kPiPlus ? KMassPi : (a == PDG_t::kKPlus ? KMassKa : KMassPr);
        SpEntry h = makeEntry(sp, pt, eta, 1.f, m);
        e.push_back(h);
        if (sp == rfsc::kProton && code < 0) {
          h.sp = rfsc::kAntiProton;
          e.push_back(h);
        }
        if (sp == rfsc::kProton && pt < cfgPid.cfgDcaSpPtMax) {
          h.sp = rfsc::kProtonDcaCore;
          e.push_back(h);
        }
      }
    }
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
      const float eta = p.eta();
      if (pt < cfgTrk.cfgEffPtMin || pt >= cfgTrk.cfgEffPtMax) {
        continue;
      }
      const int code = p.pdgCode();
      const int a = std::abs(code);
      const auto* info = pdg->GetParticle(code);
      if (info && std::abs(info->Charge()) > 0.) {
        effGen[kEffBulk]->Fill(cent, pt, eta);
      }
      const int s = effSpeciesOfPdg(a);
      if (s < 0 || s == kEffBulk) {
        continue;
      }
      effGen[s]->Fill(cent, pt, eta);
    }
  }

  template <typename C>
  void fillEventQa(const C& col)
  {
    qa.fill(HIST("hCent"), getCentrality(col));
    qa.fill(HIST("hVtxZ"), col.posZ());
    qa.fill(HIST("hOccupancy"), col.trackOccupancyInTimeRange());
  }

  void fillPresenceQa(const EventSpectra& s)
  {
    for (int a = 0; a < rfsc::KNSp1D; ++a) {
      for (int h = 0; h < KNSides; ++h) {
        if (s.pres[0][h][a]) {
          qa.fill(HIST("hNsp"), a);
        } else if (s.cnt[0][h][a] == 1.) {
          qa.fill(HIST("hNspOne"), a);
        }
      }
    }
  }

  /// the reco collision with the most PV contributors; with split vertices the others are skipped,
  /// so the truth of an MC collision enters once. Fills the split-vertex QA.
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
      const int type = nReco == 1 ? kVtxSingle : (rc.globalIndex() == best ? kVtxSplitBest : kVtxSplitOther);
      qa.fill(HIST("hVtxSplit"), rc.posZ() - mcVz, type);
    }
    return best;
  }

  /// one selected reco object of efficiency species s in its category; matched true primaries of
  /// species s at MC kinematics (efficiency numerator), every object also in recoAll (purity denominator)
  template <typename T, typename C>
  void fillRecoCats(const T& obj, const C& col, int s, float cent, float pt, float eta, bool trueSpecies)
  {
    effReco[kCatRecoAll][s]->Fill(cent, pt, eta);
    const int origin = labelOrigin(obj, col);
    if (origin == kOriginPrimary) {
      if (trueSpecies) {
        const auto& mcp = obj.mcParticle();
        effReco[kCatRecoPrim][s]->Fill(cent, mcp.pt(), mcp.eta());
      } else {
        effReco[kCatRecoMisId][s]->Fill(cent, pt, eta);
      }
    } else if (origin == kOriginSecondary) {
      effReco[kCatRecoSec][s]->Fill(cent, pt, eta);
    } else if (origin == kOriginOtherColl) {
      effReco[kCatRecoOtherColl][s]->Fill(cent, pt, eta);
    } else {
      effReco[kCatRecoNoLabel][s]->Fill(cent, pt, eta);
    }
  }

  /// PID scheme study, MC: truth of the identified track for every scheme (pid/mc)
  template <typename T, typename C>
  void fillPidStudyMc(const T& trk, const C& col, int cls)
  {
    const std::array<int, kNHyp> hypPdg = {PDG_t::kPiPlus, PDG_t::kKPlus, PDG_t::kProton};
    for (int s = 0; s < kNSch; ++s) {
      const int h = identifyScheme(trk, s);
      if (h < 0) {
        continue;
      }
      int truth = kTruthWrong;
      const int origin = labelOrigin(trk, col);
      if ((origin == kOriginPrimary || origin == kOriginSecondary) && std::abs(trk.mcParticle().pdgCode()) == hypPdg[h]) {
        truth = origin == kOriginPrimary ? kTruthPrim : (trk.mcParticle().getProcess() == KProcDecay ? kTruthWeakDecay : kTruthMaterial);
      }
      qa.fill(HIST("pid/mc"), s, h, trk.pt(), truth, cls);
      if (s == kSchNom3) {
        qa.fill(HIST("pid/itsNSig"), h, trk.pt(), nSigIts(trk)[h], truth, cls);
      }
    }
  }

  /// PID study (MC): generated primary pions, kaons and protons in the acceptance
  void fillPidStudyMcGen(aod::McParticles const& mcParticles, int cls)
  {
    for (const auto& p : mcParticles) {
      if (!p.isPhysicalPrimary() || std::abs(p.eta()) >= cfgTrk.cfgCutEta) {
        continue;
      }
      const int s = effSpeciesOfPdg(std::abs(p.pdgCode()));
      if (s == kEffPi || s == kEffKa || s == kEffPr) {
        qa.fill(HIST("pid/mcGen"), s - kEffPi, p.pt(), cls);
      }
    }
  }

  /// ITS-only true primary protons: selection stage, ITS n sigma and pT shift (for the ITS-only class)
  template <typename T>
  void fillItsOnlyTruthQa(const T& trk)
  {
    if (trk.hasTPC() || !trk.has_mcParticle() || !trk.mcParticle().isPhysicalPrimary() || std::abs(trk.mcParticle().pdgCode()) != PDG_t::kProton ||
        std::abs(trk.eta()) >= cfgTrk.cfgCutEta) {
      return;
    }
    int stage = kItsStageAll;
    if (trk.isQualityTrackITS()) {
      stage = kItsStageQuality;
      if (trk.itsNCls() >= cfgPid.cfgItsOnlyNCls) {
        stage = kItsStageNCls;
        if (std::abs(trk.dcaZ()) < cfgTrk.cfgDcaZMax && std::abs(trk.dcaXY()) < dcaXyMax(trk.pt(), kVarNominal)) {
          stage = kItsStageDca;
        }
      }
    }
    const auto its = nSigIts(trk);
    const auto itsCorr = nSigItsOnly(trk);
    qa.fill(HIST("eff/itsOnlyTrueProton"), trk.mcParticle().pt(), trk.pt(), its[kHypPr], its[kHypKa], itsCorr[kHypPr], stage);
    if (stage >= kItsStageNCls) { // the pT-shift map: selected ITS-only tracks before DCAxy and PID
      qa.fill(HIST("eff/itsOnlyPtShiftPr"), trk.pt(), trk.mcParticle().pt() - trk.pt());
    }
  }

  /// efficiency and purity of one track: the bulk and the identified hadrons, to cfgEffPtMax.
  /// ITS-only tracks enter the identified hadrons only.
  template <typename T, typename C>
  void fillMcEffTrack(const T& trk, const C& col, float cent, int cls)
  {
    const std::array<int, kNHyp> hypEff = {kEffPi, kEffKa, kEffPr};
    const bool hasTpc = trk.hasTPC();
    float pt = trk.pt();
    int hyp = -1;
    if (hasTpc) {
      if (!isTrackSelected(trk, kVarNominal, cfgTrk.cfgEffPtMin, cfgTrk.cfgEffPtMax)) {
        return;
      }
      hyp = hadronOfVariation(trk, kVarNominal);
    } else {
      if (!isItsOnlySelected(trk, kVarNominal)) {
        return;
      }
      hyp = itsOnlyHadron(trk, kVarNominal, pt, cfgTrk.cfgEffPtMin);
    }
    const float eta = trk.eta();
    const bool passDca = std::abs(trk.dcaXY()) < dcaXyMax(pt, kVarNominal);
    const int a = trk.has_mcParticle() ? std::abs(trk.mcParticle().pdgCode()) : 0;
    const bool trueHadron = hyp >= 0 && effSpeciesOfPdg(a) == hypEff[hyp];

    // ITS-only identified hadrons: DCA origin templates and efficiency / purity
    if (!hasTpc) {
      if (hyp < 0) {
        return;
      }
      const int origin = labelOrigin(trk, col);
      int o = 3; // 0 primary, 1 weak decay, 2 material, 3 other species or no label
      if ((origin == kOriginPrimary || origin == kOriginSecondary) && trueHadron) {
        o = origin == kOriginPrimary ? 0 : (trk.mcParticle().getProcess() == KProcDecay ? 1 : 2);
      }
      qa.fill(HIST("eff/itsOnlyDcaXyOrigin"), hyp, pt, trk.dcaXY(), o, trk.sign() > 0 ? 0 : 1);
      if (passDca) {
        fillRecoCats(trk, col, hypEff[hyp], cent, pt, eta, trueHadron);
      }
      return;
    }

    // global tracks: proton DCA origin templates (before the DCA cut)
    if (hyp == kHypPr && a == PDG_t::kProton && pt < KDcaTemplPtMax) {
      const auto mcp = trk.mcParticle();
      const int origin = mcp.isPhysicalPrimary() ? 0 : (mcp.getProcess() == KProcDecay ? 1 : 2);
      if (trk.sign() > 0) {
        qa.fill(HIST("eff/dcaXyProtonOrigin"), pt, trk.dcaXY(), origin);
      } else {
        qa.fill(HIST("eff/dcaXyAntiProtonOrigin"), pt, trk.dcaXY(), origin);
      }
    }
    if (!passDca) {
      return;
    }
    if (cfgPidStudy) {
      fillPidStudyMc(trk, col, cls);
    }
    qa.fill(HIST("eff/hTrackOrigin"), pt, labelOrigin(trk, col));
    fillRecoCats(trk, col, kEffBulk, cent, pt, eta, true); // every charged primary is a true bulk particle
    if (a == PDG_t::kKPlus && labelOrigin(trk, col) == kOriginPrimary) {
      const auto tof = nSigTof(trk);
      qa.fill(HIST("hPid2D"), 3, kHypKa, pt, trk.hasTOF() ? tof[kHypKa] : -999.f, trk.tpcSignal(), cls);
    }
    if (hyp >= 0) {
      fillRecoCats(trk, col, hypEff[hyp], cent, pt, eta, trueHadron);
    }
  }

  // [myPIDTask] PID QA of processBeforeSelection
  template <int Stage, typename T>
  void fillPidQa(const T& track)
  {
    static constexpr std::array<std::string_view, 2> KDir = {"BeforeSelection/", "AfterSelection/"};
    const float p = track.p();
    if (track.hasTPC()) {
      histos.fill(HIST(KDir[Stage]) + HIST("tpcsignal"), track.tpcSignal());
      histos.fill(HIST(KDir[Stage]) + HIST("tpcSignalVsP"), p, track.tpcSignal());
      histos.fill(HIST(KDir[Stage]) + HIST("nSigmaVsPitpc"), p, track.tpcNSigmaPi());
      histos.fill(HIST(KDir[Stage]) + HIST("nSigmaVsKatpc"), p, track.tpcNSigmaKa());
      histos.fill(HIST(KDir[Stage]) + HIST("nSigmaVsPrtpc"), p, track.tpcNSigmaPr());
    }
    if (track.hasTOF()) {
      histos.fill(HIST(KDir[Stage]) + HIST("betaVsP"), p, track.beta());
      histos.fill(HIST(KDir[Stage]) + HIST("nSigmaVsPitof"), p, track.tofNSigmaPi());
      histos.fill(HIST(KDir[Stage]) + HIST("nSigmaVsKatof"), p, track.tofNSigmaKa());
      histos.fill(HIST(KDir[Stage]) + HIST("nSigmaVsPrtof"), p, track.tofNSigmaPr());
      if (track.hasTPC()) {
        histos.fill(HIST(KDir[Stage]) + HIST("nSigmatofvstpcPi"), track.tofNSigmaPi(), track.tpcNSigmaPi());
        histos.fill(HIST(KDir[Stage]) + HIST("nSigmatofvstpcKa"), track.tofNSigmaKa(), track.tpcNSigmaKa());
        histos.fill(HIST(KDir[Stage]) + HIST("nSigmatofvstpcPr"), track.tofNSigmaPr(), track.tpcNSigmaPr());
      }
    }
  }

  // ===========================================================================
  // MC: efficiency and purity maps, DCA and PID templates
  // ===========================================================================
  // MC process functions (radialFlowDecorr.cxx): one MC collision with its reco collisions. Only the reco
  // collision with the most PV contributors is used (split vertices); the event selection and centrality
  // are those of that reco collision, and the generator level is the MC collision.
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
      const int cls = rfsc::classOfBin(bin1);
      fillGenEff(mcParticles, cent);
      if (cfgPidStudy) {
        fillPidStudyMcGen(mcParticles, cls);
      }
      const auto tracks = allTracks.sliceBy(tracksPerColl, col.globalIndex());
      for (const auto& trk : tracks) {
        fillItsOnlyTruthQa(trk);
        fillMcEffTrack(trk, col, cent, cls);
      }
    }
  }
  PROCESS_SWITCH(RadialFlowSpeciesCov, processMcEff, "MC: efficiency and purity maps (to cfgEffPtMax), DCA and PID templates", cfgRunMcEff);

  // ===========================================================================
  // MC: mean pass (reco and generator level)
  // ===========================================================================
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
      collectEntries<false, TracksMc>(col, bin1, tracks, entries);
      collectGenEntries(mcParticles, genEntries);
      runMean(0, bin1);
      runMean(1, bin1);
    }
  }
  PROCESS_SWITCH(RadialFlowSpeciesCov, processMcMean, "MC: mean pass (reco and generator level)", cfgRunMcMean);

  // ===========================================================================
  // MC: fluctuation pass (reco and generator level)
  // ===========================================================================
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
      setPidEvent(col);
      if (!calibLoaded) {
        qa.fill(HIST("hEvCutFlow"), kEvNoCalib);
        return;
      }
      const auto tracks = allTracks.sliceBy(tracksPerColl, col.globalIndex());
      collectEntries<false, TracksMc>(col, bin1, tracks, entries);
      collectGenEntries(mcParticles, genEntries);
      const uint64_t seed = eventSeed(col);
      runFluc(0, bin1, seed);
      runFluc(1, bin1, seed);
    }
  }
  PROCESS_SWITCH(RadialFlowSpeciesCov, processMcFluc, "MC: fluctuation pass (reco and generator level)", cfgRunMcFluc);

  // ===========================================================================
  // DATA: mean pass
  // ===========================================================================
  void processDataMean(CollsSel::iterator const& col, aod::BCsWithTimestamps const&, TracksFull const& tracks)
  {
    const int bin1 = isEventSelected(col, false);
    if (bin1 < 0) {
      return;
    }
    setPidEvent(col);
    collectEntries<false, TracksFull>(col, bin1, tracks, entries);
    runMean(0, bin1);
  }
  PROCESS_SWITCH(RadialFlowSpeciesCov, processDataMean, "DATA: mean pass", cfgRunDataMean);

  // ===========================================================================
  // DATA: fluctuation pass (bootstrap sums)
  // ===========================================================================
  void processDataFluc(CollsSel::iterator const& col, aod::BCsWithTimestamps const&, TracksFull const& tracks)
  {
    const int bin1 = isEventSelected(col, false);
    if (bin1 < 0) {
      return;
    }
    setPidEvent(col);
    if (!calibLoaded) {
      qa.fill(HIST("hEvCutFlow"), kEvNoCalib);
      return;
    }
    collectEntries<false, TracksFull>(col, bin1, tracks, entries);
    runFluc(0, bin1, eventSeed(col));
  }
  PROCESS_SWITCH(RadialFlowSpeciesCov, processDataFluc, "DATA: fluctuation pass (bootstrap sums)", cfgRunDataFluc);

  // ===========================================================================
  // Cut QA: event and track QA, 2D PID templates, PID calibration samples (data and MC)
  // ===========================================================================
  // The V0 table is used only here, for the clean K0S pions and Lambda protons of the PID calibration.
  void processCutQA(CollsSel::iterator const& col, aod::BCsWithTimestamps const&, TracksFull const& tracks, aod::V0Datas const& v0s)
  {
    const int bin1 = isEventSelected(col, true);
    if (bin1 < 0) {
      return;
    }
    setPidEvent(col);
    fillEventQa(col);
    collectEntries<true, TracksFull>(col, bin1, tracks, entries);
    const int cls = rfsc::classOfBin(bin1);
    for (const auto& v0 : v0s) {
      fillCleanTemplates<TracksFull>(v0, col, cls);
    }
    buildSpectra(entries[kVarNominal], spectra);
    fillPresenceQa(spectra);
  }
  PROCESS_SWITCH(RadialFlowSpeciesCov, processCutQA, "Event and track QA, 2D PID templates, PID calibration samples", true);

  // ===========================================================================
  // [myPIDTask] QA before and after the event and track selections
  // ===========================================================================
  // processBeforeSelection of myPIDTask.cxx: QA before the event selection, after the event selection
  // (before the track selection) and after the track selection. The histograms keep the names of
  // myPIDTask.cxx; the event selection is the nominal one of this task (was |z_vtx| < 10 cm only) and
  // "AfterSelection" uses the nominal track selection and PID.
  void processBeforeSelection(Colls::iterator const& coll, TracksQa const& tracks)
  {
    // before event selection
    const float cent = getCentrality(coll);
    histos.fill(HIST("BeforeEventSelection/vertexZ"), coll.posZ());
    histos.fill(HIST("BeforeEventSelection/centrality"), cent);
    histos.fill(HIST("BeforeEventSelection/tracksize"), tracks.size());
    histos.fill(HIST("BeforeEventSelection/vertexZ_tracksize"), coll.posZ(), tracks.size());
    if (isEventSelected(coll, false) < 0) {
      return;
    }
    // before track selections, after the event selection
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
      if (!isTrackSelected(track, kVarNominal) || std::abs(track.dcaXY()) >= dcaXyMax(track.pt(), kVarNominal)) {
        continue;
      }
      ++nSel;
      sumPt += track.pt();
      histos.fill(HIST("tracktime"), track.trackTime());
      histos.fill(HIST("AfterSelection/eta"), track.eta());
      histos.fill(HIST("AfterSelection/pt"), track.pt());
      histos.fill(HIST("AfterSelection/phi"), track.phi());
      fillPidQa<1>(track);
      const int hyp = hadronOfVariation(track, kVarNominal);
      if (hyp == kHypPi) {
        histos.fill(HIST("ptPi"), track.pt());
        histos.fill(HIST("etaPi"), track.eta());
        histos.fill(HIST("phiPi"), track.phi());
        histos.fill(HIST("centPi"), cent);
      } else if (hyp == kHypKa) {
        histos.fill(HIST("ptKa"), track.pt());
        histos.fill(HIST("etaKa"), track.eta());
        histos.fill(HIST("phiKa"), track.phi());
        histos.fill(HIST("centKa"), cent);
      } else if (hyp == kHypPr) {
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
  PROCESS_SWITCH(RadialFlowSpeciesCov, processBeforeSelection, "[myPIDTask] QA before and after the event and track selections", cfgRunBeforeSelection);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<RadialFlowSpeciesCov>(cfgc)};
}
