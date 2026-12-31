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

/// \file pairHistManager.h
/// \brief histogram manager for pair tasks
/// \author Anton Riedel, TU München, anton.riedel@tum.de

#ifndef PWGCF_FEMTO_CORE_PAIRHISTMANAGER_H_
#define PWGCF_FEMTO_CORE_PAIRHISTMANAGER_H_

#include "PWGCF/Femto/Core/decayKinematics.h"
#include "PWGCF/Femto/Core/decayTrajectories.h"
#include "PWGCF/Femto/Core/femtoMath.h"
#include "PWGCF/Femto/Core/femtoUtils.h"
#include "PWGCF/Femto/Core/histManager.h"
#include "PWGCF/Femto/Core/modes.h"
#include "PWGCF/Femto/Core/pairHistManagerDirs.h"

#include "Common/Core/RecoDecay.h"

#include <CommonConstants/MathConstants.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/Logger.h>

#include <Math/Vector4D.h> // IWYU pragma: keep (do not replace with Math/Vector4Dfwd.h)
#include <Math/Vector4Dfwd.h>
#include <TH1.h>

#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <memory>
#include <string>
#include <tuple>
#include <unordered_set>
#include <utility>
#include <vector>

namespace o2::analysis::femto::pairhistmanager
{
// enum for pair histograms owned by the orchestrator itself (event-mixing QA); every
// physics-topic histogram now lives in its own submanager (see pairKstarHistManager.h,
// pairAngularHistManager.h, pairThreeDHistManager.h, pairShHistManager.h,
// pairResonanceHistManager.h), each with its own local enum/HistTable.
enum PairHist {
  // mixing qa
  kSeNpart1VsNpart2,                         // number of unique particles 1 vs unique number of particles 2 in each same event
  kMeMixingWindowRaw,                        // mixing window size
  kMeMixingWindowEffective,                  // mixing window size, counting event pairs with particle pairs
  kMeNpart1VsNpart2,                         // number of unique particles 1 vs number of unique particles 2 in each mixed event
  kMeVtz1VsMult1VsCent1VsVtz2VsMult2VsCent2, // correlation of event properties in each mixing bin

  kPairHistogramLast
};

enum MixingPolicy {
  kVtxMult,
  kVtxCent,
  kVtxMultCent,
  kVtxCentEventPlaneAngle,
  kMixingPolicyLast
};

// Mixing configurables
struct ConfMixing : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("Mixing");
  o2::framework::ConfigurableAxis multBins{"multBins", {o2::framework::VARIABLE_WIDTH, 0.0f, 4.0f, 8.0f, 12.0f, 16.0f, 20.0f, 24.0f, 28.0f, 32.0f, 36.0f, 40.0f, 44.0f, 48.0f, 52.0f, 56.0f, 60.0f, 64.0f, 68.0f, 72.0f, 76.0f, 80.0f, 84.0f, 88.0f, 92.0f, 96.0f, 100.0f, 200.0f}, "Mixing bins - multiplicity"};
  o2::framework::ConfigurableAxis centBins{"centBins", {o2::framework::VARIABLE_WIDTH, 0.0f, 10.0f, 20.0f, 30.0f, 40.0f, 50.0f, 60.0f, 70.0f, 80.0f, 90.0f, 100.0f}, "Mixing bins - centrality"};
  o2::framework::ConfigurableAxis vtxBins{"vtxBins", {o2::framework::VARIABLE_WIDTH, -10.0f, -8.f, -6.f, -4.f, -2.f, 0.f, 2.f, 4.f, 6.f, 8.f, 10.f}, "Mixing bins - z-vertex"};
  o2::framework::ConfigurableAxis eventPlaneAngle{"eventPlaneAngle", {10, 0.f, 1.f * o2::constants::math::TwoPI}, "Mixing bins - event plane angle"};
  o2::framework::Configurable<int> depth{"depth", 5, "Number of events for mixing"};
  o2::framework::Configurable<int> policy{"policy", 0, "Binning policy for mixing (alywas in combination with z-vertex) -> 0: multiplicity, -> 1: centrality, -> 2: multiplicity and centrality, -> 3: centrality and event plane angle"};
  o2::framework::Configurable<int> eventStride{"eventStride", 1, "Only use every Nth collision as a mixing anchor (1 = use every collision). Reduces mixed-event combinatorics roughly 1/eventStride."};
  o2::framework::Configurable<bool> sameSpecies{"sameSpecies", false, "Enable if particle 1 and particle 2 are the same"};
  o2::framework::Configurable<int> seed{"seed", -1, "Seed to randomize particle 1 and particle 2 (if they are identical). Set to negative value to deactivate. Set to 0 to generate unique seed in time."};
  o2::framework::Configurable<bool> enablePairCorrelationQa{"enablePairCorrelationQa", true, "Enable pair-level correlation QA (same-event + mixed-event)"};
  o2::framework::Configurable<bool> enableEventMixingQa{"enableEventMixingQa", false, "Enable QA of event properties used in event mixing (vtx, multiplicity, centrality)"};
  o2::framework::ConfigurableAxis particleBinning{"particleBinning", {50, -0.5f, 49.5f}, "Binning for particle number correlation in pairs"};
};

// Dedicated activation configs, one per histogram-group submanager (see pairKstarHistManager.h
// etc.) -- nested as members of ConfPairBinning below. Each keeps its own prefix, so e.g.
// ConfPairBinning.kstarActivation.plot1D is exposed to the user as "KstarPlots.plot1D",
// independent of ConfPairBinning.resonanceActivation.plot1D ("ResonancePlots.plot1D"), even
// though both ultimately gate a 1D/2D histogram block. Axis binnings stay unified in
// ConfPairBinning itself, since several of them (k*, k_T, m_T, multiplicity, centrality, p_T)
// are shared across multiple submanagers.
struct ConfKstarActivation : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("KstarPlots");
  o2::framework::Configurable<bool> plot1D{"plot1D", true, "(Reco/Mc) Enable 1D histograms"};
  o2::framework::Configurable<bool> plot2D{"plot2D", true, "(Reco/Mc) Enable 2D histograms"};
  o2::framework::Configurable<bool> plotKstarVsKtVsCent{"plotKstarVsKtVsCent", false, "(Reco/Mc) Enable 3D histogram (Kstar Vs Kt Vs Cent)"};
  // multiplicity-only variants (no centrality dimension) were dropped wherever a VsMultVsCent
  // sibling exists; set the centrality axis to 1 bin to recover that behaviour
  o2::framework::Configurable<bool> plotKstarVsMtVsMultVsCent{"plotKstarVsMtVsMultVsCent", false, "(Reco/Mc) Enable 4D histogram (Kstar Vs Mt Vs Mult Vs Cent)"};
  o2::framework::Configurable<bool> plotKstarVsMtVsPt1VsPt2{"plotKstarVsMtVsPt1VsPt2", false, "(Reco/Mc) Enable 4D histogram (Kstar Vs Mt Vs Pt1 Vs Pt2)"};
  o2::framework::Configurable<bool> plotKstarVsMtVsPt1VsPt2VsMultVsCent{"plotKstarVsMtVsPt1VsPt2VsMultVsCent", false, "(Reco/Mc) Enable 6D histogram (Kstar Vs Mt Vs Pt1 Vs Pt2 Vs Mult Vs Cent)"};
  o2::framework::Configurable<bool> plotKstarVsMtVsMass1VsMass2{"plotKstarVsMtVsMass1VsMass2", false, "(Reco) Enable 4D histogram (Kstar Vs Mt Vs Mass1 Vs Mass2)"};
  o2::framework::Configurable<bool> plotKstarVsMtVsMass1VsMass2VsMultVsCent{"plotKstarVsMtVsMass1VsMass2VsMultVsCent", false, "(Reco) Enable 6D histogram (Kstar Vs Mt Vs Mass1 Vs Mass2 Vs Mult Vs Cent)"};
  o2::framework::Configurable<bool> plotKstarVsMtVsMass1VsMass2VsPt1VsPt2{"plotKstarVsMtVsMass1VsMass2VsPt1VsPt2", false, "(Reco) Enable 6D histogram (Kstar Vs Mt Vs Pt1 Vs Pt2 Vs Mass1 Vs Mass2)"};
  o2::framework::Configurable<bool> plotKstarVsMtVsMass1VsMass2VsPt1VsPt2VsMultVsCent{"plotKstarVsMtVsMass1VsMass2VsPt1VsPt2VsMultVsCent", false, "(Reco) Enable 8D histogram (Kstar Vs Mt Vs Pt1 Vs Pt2 Vs Mass1 Vs Mass2 Vs Mult Vs Cent)"};
  o2::framework::Configurable<bool> plotAlpha{"plotAlpha", false, "(Reco/Mc) Plot alpha (angle between pT1 and pT2) 1D distribution, and (if plot2D) vs kstar/kT/mT"};
  o2::framework::Configurable<bool> plotKstarVsAlphaVsMtVsMultVsCent{"plotKstarVsAlphaVsMtVsMultVsCent", false, "(Reco/Mc) Enable 5D histogram (Kstar Vs Alpha Vs Mt Vs Mult Vs Cent)"};
  o2::framework::Configurable<bool> plotKstarVsAlphaVsMtVsPt1VsPt2VsMultVsCent{"plotKstarVsAlphaVsMtVsPt1VsPt2VsMultVsCent", false, "(Reco/Mc) Enable 7D histogram (Kstar Vs Alpha Vs Mt Vs Pt1 Vs Pt2 Vs Mult Vs Cent)"};
  o2::framework::Configurable<bool> plotBetaLab{"plotBetaLab", false, "(Reco/Mc) Plot betaLab (angle between kT and k* in lab frame) 1D distribution, and (if plot2D) vs kstar/kT/mT"};
  o2::framework::Configurable<bool> plotKstarVsBetaLabVsMtVsMultVsCent{"plotKstarVsBetaLabVsMtVsMultVsCent", false, "(Reco/Mc) Enable 5D histogram (Kstar Vs BetaLab Vs Mt Vs Mult Vs Cent)"};
  o2::framework::Configurable<bool> plotKstarVsBetaLabVsMtVsPt1VsPt2VsMultVsCent{"plotKstarVsBetaLabVsMtVsPt1VsPt2VsMultVsCent", false, "(Reco/Mc) Enable 7D histogram (Kstar Vs BetaLab Vs Mt Vs Pt1 Vs Pt2 Vs Mult Vs Cent)"};
};

struct ConfAngularActivation : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("AngularPlots");
  o2::framework::Configurable<bool> plotDeltaEtaDeltaPhi{"plotDeltaEtaDeltaPhi", false, "(Reco/Mc) Plot #Delta#phi vs #Delta#eta"};
  // whether to apply a per-pair correction weight (e.g. single-particle efficiency) to the
  // Delta-eta-Delta-phi histogram -- the task is responsible for actually connecting to CCDB
  // (including where to load from, which is a task-level Configurable, not here -- this manager
  // only decides whether that infrastructure is needed at all) and computing the weight (see
  // PairAngularHistManager::setWeight()).
  o2::framework::Configurable<bool> useWeight{"useWeight", false, "(Reco) Apply a per-pair correction weight (e.g. CCDB-sourced efficiency) to the #Delta#phi vs #Delta#eta histogram"};
};

// opt-in, only needed if ConfAngularActivation.useWeight is enabled. Where to load the two
// single-particle efficiency histograms (TH2, Pt vs Eta) from -- the task itself owns the
// Service<ccdb::BasicCCDBManager> and does the actual loading (see e.g. femtoPairTrackTrack.cxx
// init()); this struct only says where to look. Shared across pair types -- effHistPath1 is
// always the track, effHistPath2 is whichever second particle the task is actually configured
// to pair it with (the other track for Track-Track, or whichever single V0/cascade species is
// enabled for Track-V0/Track-Cascade -- those tasks only ever run one species at a time, so one
// non-templated instance of this group is enough per task).
struct ConfAngularWeightCcdb : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("AngularWeightCcdb");
  o2::framework::Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "URL to CCDB"};
  o2::framework::Configurable<std::string> effHistPath1{"effHistPath1", "", "CCDB path to particle 1's single-particle efficiency histogram (TH2, Pt vs Eta)"};
  o2::framework::Configurable<std::string> effHistPath2{"effHistPath2", "", "CCDB path to particle 2's single-particle efficiency histogram (TH2, Pt vs Eta)"};
};

struct ConfThreeDActivation : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("ThreeDPlots");
  o2::framework::Configurable<bool> plotBertschPratt{"plotBertschPratt", false, "(Reco/Mc) Enable 1D projections and 3D (q_out, q_side, q_long) Bertsch-Pratt histograms in LCMS"};
  o2::framework::Configurable<bool> plotEventShape{"plotEventShape", false, "(Reco/Mc) Enable 7D (q_out, q_side, q_long, mt, centrality event plane angle, qvector) histogram"};
  o2::framework::Configurable<bool> plotEventShapeEpRotated{"plotEventShapeEpRotated", false, "(Reco/Mc) Enable 6D (q_x, q_y, q_z, mt, centrality, event plane angle) histogram with (q_out, q_side) rotated to the event-plane frame (q_x in-plane, q_y out-of-plane)"};
};

struct ConfShActivation : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("ShPlots");
  o2::framework::Configurable<bool> plotSH{"plotSH", false, "(Reco) Enable spherical-harmonics decomposition of the pair momentum-difference vector"};
  o2::framework::Configurable<int> shLMax{"shLMax", 2, "Maximum l for SH decomposition (0..5). FemtoUniverse hard-codes 1."};
  o2::framework::Configurable<int> shFrame{"shFrame", 1, "SH reference frame/variable: 0=LCMS non-identical (k*), 1=LCMS identical (qinv, FemtoUniverse default), 2=PRF (q_PRF, matches FemtoUniverse isIdenPRF=true)"};
  o2::framework::Configurable<bool> shUseCent{"shUseCent", false, "SH: bin by centrality instead of multiplicity"};
  o2::framework::Configurable<bool> shPlot1D{"shPlot1D", false, "(SH) Also fill the 1D qinv/k* distribution (h1D) and the bin occupancy (BinCount) per (mult,kT) bin"};
};

struct ConfResonanceActivation : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("ResonancePlots");
  o2::framework::Configurable<bool> plot1D{"plot1D", true, "(Reco/Mc) Enable 1D histograms"};
  o2::framework::Configurable<bool> plot2D{"plot2D", true, "(Reco/Mc) Enable 2D histograms"};
  // multiplicity-only variants (no centrality dimension) were dropped wherever a VsMultVsCent
  // sibling exists; set the centrality axis to 1 bin to recover that behaviour
  o2::framework::Configurable<bool> plotKstarVsMtVsMinv1VsPt1VsPt2{"plotKstarVsMtVsMinv1VsPt1VsPt2", false, "(Reco) Enable 5D histogram (Kstar Vs Mt Vs Minv Vs Pt1 Vs Pt2)"};
  o2::framework::Configurable<bool> plotKstarVsMtVsMinv1VsPt1VsPt2VsMultVsCent{"plotKstarVsMtVsMinv1VsPt1VsPt2VsMultVsCent", false, "(Reco) Enable 7D histogram (Kstar Vs Mt Vs Minv Vs Pt1 Vs Pt2 Vs Mult Vs Cent)"};
  o2::framework::Configurable<bool> plotKstarVsMinvVsPairPtVsMult{"plotKstarVsMinvVsPairPtVsMult", false, "(Reco) Enable 4D histogram (Kstar Vs Minv Vs mother Pt Vs Mult)"};
  o2::framework::Configurable<bool> plotKstarVsMtVsMinvVsPairPtVsMult{"plotKstarVsMtVsMinvVsPairPtVsMult", false, "(Reco) Enable 5D histogram (Kstar Vs Mt Vs Minv Vs mother Pt Vs Mult)"};
  o2::framework::Configurable<bool> plotKstarVsMtVsMinvVsPairPtVsPt1VsPt2VsMultVsCent{"plotKstarVsMtVsMinvVsPairPtVsPt1VsPt2VsMultVsCent", false, "(Reco) Enable 8D histogram (Kstar Vs Mt Vs Minv Vs mother Pt Vs Pt1 Vs Pt2 Vs Mult Vs Cent)"};
  o2::framework::Configurable<bool> plotKstarVsMinvVsPairPtVsPairEtaVsPairPhi{"plotKstarVsMinvVsPairPtVsPairEtaVsPairPhi", false, "(Reco) Enable 5D histogram (Kstar Vs Minv Vs mother Pt Vs mother Eta Vs mother Phi)"};
  o2::framework::Configurable<bool> plotDalitz{"plotDalitz", false, "(Reco) Enable dalitz plot. Not supported for pure mc-truth pairs (no trackTable/daughter structure)"};
};

// Helicity-angle analysis -- only ever physically meaningful for one species per task (e.g.
// Lambda, never K0short), but nested into ConfPairBinning (below) exactly like the other
// per-submanager activation configs: it simply stays inert (plotHelicity false) wherever it
// doesn't apply, so no nullable/optional special-casing is needed anywhere downstream.
struct ConfHelicityActivation : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("HelicityPlots");
  o2::framework::Configurable<bool> useHeavierDaughter{"useHeavierDaughter", true, "cos(helicity angle) of the heavier daughter (e.g. the (anti)proton in a Lambda/AntiLambda decay). If false, use the lighter daughter. Equal masses: positive daughter"};
  o2::framework::Configurable<bool> plotHelicity{"plotHelicity", false, "(Reco) Plot cos(helicity angle) vs kstar/kt/mt/minv/p2"};
  // n-D: each gets its own flag, same convention as ConfKstarActivation's plotKstarVsMtVs...
  o2::framework::Configurable<bool> plotHelicityVsKstarVsMultVsCent{"plotHelicityVsKstarVsMultVsCent", false, "(Reco) Enable 4D histogram (cos(helicity angle) Vs Kstar Vs Mult Vs Cent)"};
  o2::framework::Configurable<bool> plotHelicityVsKstarVsPt1VsPt2{"plotHelicityVsKstarVsPt1VsPt2", false, "(Reco) Enable 4D histogram (cos(helicity angle) Vs Kstar Vs Pt1 Vs Pt2)"};
  o2::framework::Configurable<bool> plotHelicityVsKstarVsMass1VsMass2{"plotHelicityVsKstarVsMass1VsMass2", false, "(Reco) Enable 4D histogram (cos(helicity angle) Vs Kstar Vs Mass1 Vs Mass2)"};
  o2::framework::Configurable<bool> plotHelicityVsMtVsMultVsCent{"plotHelicityVsMtVsMultVsCent", false, "(Reco) Enable 4D histogram (cos(helicity angle) Vs Mt Vs Mult Vs Cent)"};
};

struct ConfPairBinning : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("PairBinning");
  o2::framework::Configurable<bool> usePdgMass{"usePdgMass", true, "(Reco) Use PDF masses for 4-vectors. If false, use reconstructed mass (if available). Not consulted for pure mc-truth pairs, which always use PDG mass"};
  o2::framework::ConfigurableAxis alpha{"alpha", {{180, -o2::constants::math::PI, o2::constants::math::PI}}, "alpha (angle between pT1 and pT2)"};
  o2::framework::ConfigurableAxis betaLab{"betaLab", {{90, 0.f, o2::constants::math::PI}}, "betaLab (angle between kT and k* in lab frame)"};
  o2::framework::ConfigurableAxis kstar{"kstar", {{600, 0, 6}}, "kstar"};
  o2::framework::ConfigurableAxis cosThetaBins{"cosThetaBins", {o2::framework::VARIABLE_WIDTH, -1.0, -0.5, 0.0, 0.5, 1.0}, "cos(helicity angle) window edges (variable-width; N edges -> N-1 windows)"};
  o2::framework::ConfigurableAxis cosThetaBinsCont{"cosThetaBinsCont", {100, -1.0, 1.0}, "cos(helicity angle) binning for continuous distributions"};
  o2::framework::ConfigurableAxis kt{"kt", {{600, 0, 6}}, "kt"};
  o2::framework::ConfigurableAxis mt{"mt", {{500, 0.8, 5.8}}, "mt"};
  o2::framework::ConfigurableAxis multiplicity{"multiplicity", {{50, 0, 200}}, "multiplicity"};
  o2::framework::ConfigurableAxis centrality{"centrality", {{10, 0, 100}}, "centrality (mult. percentile)"};
  o2::framework::ConfigurableAxis pt1{"pt1", {{100, 0, 6}}, "Pt binning for particle 1"};
  o2::framework::ConfigurableAxis pt2{"pt2", {{100, 0, 6}}, "Pt binning for particle 2"};
  o2::framework::ConfigurableAxis p1{"p1", {{100, 0, 6}}, "Momentum binning for particle 1"};
  o2::framework::ConfigurableAxis p2{"p2", {{100, 0, 6}}, "Momentum binning for particle 2"};
  o2::framework::ConfigurableAxis mass1{"mass1", {{100, 0, 2}}, "Mass binning for particle 1 (if particle has mass getter, otherwise PDG mass)"};
  o2::framework::ConfigurableAxis mass2{"mass2", {{100, 0, 2}}, "Mass binning for particle 2 (if particle has mass getter, otherwise PDG mass)"};
  o2::framework::ConfigurableAxis massInv{"massInv", {{100, 0, 5}}, "Invariant Mass binning"};
  o2::framework::ConfigurableAxis pairPt{"pairPt", {{100, 0, 10}}, "Pt binning for the mother (pair) 4-vector"};
  o2::framework::ConfigurableAxis pairEta{"pairEta", {{40, -1.f, 1.f}}, "Eta binning for the mother (pair) 4-vector"};
  o2::framework::ConfigurableAxis pairPhi{"pairPhi", {{64, 0.f, 1.f * o2::constants::math::TwoPI}}, "Phi binning for the mother (pair) 4-vector"};
  o2::framework::ConfigurableAxis dalitzMtot{"dalitzMtot", {{100, 0, 10}}, "Total invariant mass squared binning in darlitz plot"};
  o2::framework::ConfigurableAxis dalitzM12{"dalitzM12", {{100, 0, 10}}, "Mass12 binning of darlitz plot"};
  o2::framework::ConfigurableAxis dalitzM13{"dalitzM13", {{100, 0, 10}}, "Mass13 binning of darlitz plot"};
  o2::framework::Configurable<int> transverseMassType{"transverseMassType", static_cast<int>(modes::TransverseMassType::kAveragePdgMass), "Type of transverse mass (0-> Average Pdg Mass, 1-> Reduced Pdg Mass, 2-> Mt from combined 4 vector)"};
  o2::framework::ConfigurableAxis binningDeltaEta{"binningDeltaEta", {{35, -1.6, 1.6}}, "Delta eta"};
  o2::framework::ConfigurableAxis binningDeltaPhi{"binningDeltaPhi", {{35, -o2::constants::math::PIHalf, 3 * o2::constants::math::PIHalf}}, "Delta phi"};
  o2::framework::ConfigurableAxis qout{"qout", {{300, -1.5f, 1.5f}}, "q_{out} (GeV/c) in LCMS"};
  o2::framework::ConfigurableAxis qside{"qside", {{300, -1.5f, 1.5f}}, "q_{side} (GeV/c) in LCMS"};
  o2::framework::ConfigurableAxis qlong{"qlong", {{300, -1.5f, 1.5f}}, "q_{long} (GeV/c) in LCMS"};
  o2::framework::ConfigurableAxis eventPlaneAngle{"eventPlaneAngle", {{10, 0.f, 1.f * o2::constants::math::TwoPI}}, "event plane angle"};
  o2::framework::ConfigurableAxis qvector{"qvector", {{o2::framework::VARIABLE_WIDTH, 0.50f, 68.50f, 100.50f, 126.50f, 151.50f, 176.50f, 203.50f, 232.50f, 269.50f, 322.50f, 833.50f}}, "qvector"};
  o2::framework::ConfigurableAxis shKstar{"shKstar", {{60, 0.0f, 0.3f}}, "k*/qinv binning for SH histograms"};
  o2::framework::ConfigurableAxis shCentBins{"shCentBins", {o2::framework::VARIABLE_WIDTH, 0.0f, 200.0f}, "SH: multiplicity/centrality bin edges (like FemtoUniverse confMultKstarBins)"};
  o2::framework::ConfigurableAxis shKtBins{"shKtBins", {o2::framework::VARIABLE_WIDTH, 0.1f, 0.2f, 0.3f, 0.4f}, "SH: kT bin edges (like FemtoUniverse confKtKstarBins)"};

  // dedicated per-submanager activation configs, each with its own prefix (see comment above)
  ConfKstarActivation kstarActivation;
  ConfAngularActivation angularActivation;
  ConfThreeDActivation threeDActivation;
  ConfShActivation shActivation;
  ConfResonanceActivation resonanceActivation;
  ConfHelicityActivation helicityActivation;
};

struct ConfPairCuts : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("PairCuts");
  o2::framework::Configurable<float> kstarMax{"kstarMax", -1, "Maximal kstar (set to -1 to deactivate)"};
  o2::framework::Configurable<float> kstarMin{"kstarMin", -1, "Minimal kstar (set to -1 to deactivate)"};
  o2::framework::Configurable<float> ktMax{"ktMax", -1, "Maximal kt (set to -1 to deactivate)"};
  o2::framework::Configurable<float> ktMin{"ktMin", -1, "Minimal kt (set to -1 to deactivate)"};
  o2::framework::Configurable<float> mtMax{"mtMax", -1, "Maximal mt (set to -1 to deactivate)"};
  o2::framework::Configurable<float> mtMin{"mtMin", -1, "Minimal mt (set to -1 to deactivate)"};
  o2::framework::Configurable<float> massInvMin{"massInvMin", -1, "Minimal invariant mass (set to -1 to deactivate)"};
  o2::framework::Configurable<float> massInvMax{"massInvMax", -1, "Maximal invariant mass (set to -1 to deactivate)"};
  // mother (pair) kinematic cuts. pairPt is always non-negative, so it keeps the same -1-to-
  // deactivate convention as kstar/kt/mt/massInv above; pairEta/pairPhi/pairRapidity can be
  // legitimately negative, so they instead default to a window wide enough to never reject
  // anything (same convention as motherEtaMin/Max, motherPhiMin/Max in particleCleaner.h) and are
  // checked unconditionally rather than via a sentinel.
  o2::framework::Configurable<float> pairPtMin{"pairPtMin", -1, "Minimal pair Pt (set to -1 to deactivate)"};
  o2::framework::Configurable<float> pairPtMax{"pairPtMax", -1, "Maximal pair Pt (set to -1 to deactivate)"};
  o2::framework::Configurable<float> pairEtaMin{"pairEtaMin", -1e6f, "Minimal pair eta"};
  o2::framework::Configurable<float> pairEtaMax{"pairEtaMax", 1e6f, "Maximal pair eta"};
  o2::framework::Configurable<float> pairPhiMin{"pairPhiMin", 0.f, "Minimal pair phi"};
  o2::framework::Configurable<float> pairPhiMax{"pairPhiMax", 1.f * o2::constants::math::TwoPI, "Maximal pair phi"};
  o2::framework::Configurable<float> pairRapidityMin{"pairRapidityMin", -1e6f, "Minimal pair rapidity"};
  o2::framework::Configurable<float> pairRapidityMax{"pairRapidityMax", 1e6f, "Maximal pair rapidity"};
  o2::framework::Configurable<bool> mixOnlyCommonAncestor{"mixOnlyCommonAncestor", false, "Require pair to have common ancestor (in the same event)"};
  o2::framework::Configurable<bool> mixOnlyNonCommonAncestor{"mixOnlyNonCommonAncestor", false, "Require pair to have non-common ancestor (in the same event)"};
  o2::framework::Configurable<bool> useMotherAsAncestor{"useMotherAsAncestor", false, "Use the first ancestor (i.e. the direct mother) instead of the partonic mother when requiring (non-)common ancestry"};
  o2::framework::Configurable<int> kinematicVariable{"kinematicVariable", static_cast<int>(modes::KinematicVariable::kKstar), "Type of kinematic variable (0->kstar, 1->kT, 2->mT) reported by the pair-cleaner kinematic plot"};
};

// the enum gives the correct index in the array
constexpr std::array<histmanager::HistInfo<PairHist>, kPairHistogramLast>
  HistTable = {
    {
      // mixing qa
      {kSeNpart1VsNpart2, o2::framework::HistType::kTH2F, "hSeNpart1VsNpart2", "# unique particle 1 vs # unique particle 2 in each same event; # particle 1; # particle 2"},
      {kMeMixingWindowRaw, o2::framework::HistType::kTH1F, "hMeMixingWindowRaw", "Raw Mixing Window; Raw Mixing Window; Entries"},
      {kMeMixingWindowEffective, o2::framework::HistType::kTH1F, "hMeMixingWindowEffective", "Effective Mixing Window; Effective Mixing Window; Entries"},
      {kMeNpart1VsNpart2, o2::framework::HistType::kTH2F, "hMeNpart1VsNpart2", "# unique particle 1 vs # unique particle 2 in each mixing bin; # particle 1; # particle 2"},
      {kMeVtz1VsMult1VsCent1VsVtz2VsMult2VsCent2, o2::framework::HistType::kCompactTHnSparseF, "hVtz1VsMult1VsCent1VsVtz2VsMult2VsCent2", "Mixing bins; V_{z,1} (cm); multiplicity_{1}; centrality_{1} (%); V_{z,2} (cm); multiplicity_{2}; centrality_{2} (%);"},
    }};

// mixing-qa entries are independent of reco vs mc-truth status — both the reco
// analysis path and the pure mc-truth path need them whenever kSe/kMe is set
// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define PAIR_HIST_MIXING_QA_MAP(confMixing)                                            \
  {kSeNpart1VsNpart2, {(confMixing).particleBinning, (confMixing).particleBinning}},   \
    {kMeMixingWindowRaw, {(confMixing).particleBinning}},                              \
    {kMeMixingWindowEffective, {(confMixing).particleBinning}},                        \
    {kMeNpart1VsNpart2, {(confMixing).particleBinning, (confMixing).particleBinning}}, \
    {kMeVtz1VsMult1VsCent1VsVtz2VsMult2VsCent2, {(confMixing).vtxBins, (confMixing).multBins, (confMixing).centBins, (confMixing).vtxBins, (confMixing).multBins, (confMixing).centBins}},

// confPairBinning is unused now that every physics-topic histogram has moved into its own
// submanager (each building its own axis specs directly from ConfPairBinning) -- kept in the
// signature so the many Task-file call sites (makePairHistSpecMap(confPairBinning, confMixing))
// do not need to change.
template <typename T1, typename T2>
auto makePairHistSpecMap(T1 const& /*confPairBinning*/, T2 const& confMixing)
{
  return std::map<PairHist, std::vector<o2::framework::AxisSpec>>{
    PAIR_HIST_MIXING_QA_MAP(confMixing)};
};

template <typename T1, typename T2>
auto makePairMcHistSpecMap(T1 const& /*confPairBinning*/, T2 const& confMixing)
{
  return std::map<PairHist, std::vector<o2::framework::AxisSpec>>{
    PAIR_HIST_MIXING_QA_MAP(confMixing)};
};

// for the pure mc-truth-only pair builder (kMc without kReco): needs the mixing-qa entries
// (kSe/kMe histograms are filled for this path too, via initSeMixingQa/initMeMixingQa being
// gated on kSe/kMe alone, independent of kReco/kMc).
template <typename T1, typename T2>
auto makePairMcTruthHistSpecMap(T1 const& /*confPairBinning*/, T2 const& confMixing)
{
  return std::map<PairHist, std::vector<o2::framework::AxisSpec>>{
    PAIR_HIST_MIXING_QA_MAP(confMixing)};
};

#undef PAIR_HIST_MIXING_QA_MAP

inline constexpr char PrefixTrackTrackSe[] = "TrackTrack/SE/";
inline constexpr char PrefixTrackTrackMe[] = "TrackTrack/ME/";

inline constexpr char PrefixTrackV0Se[] = "TrackV0/SE/";
inline constexpr char PrefixTrackV0Me[] = "TrackV0/ME/";
inline constexpr char PrefixTrackSigma0Se[] = "TrackSigma0/SE/";
inline constexpr char PrefixTrackSigma0Me[] = "TrackSigma0/ME/";

inline constexpr char PrefixTrackD0Se[] = "TrackD0/SE/";
inline constexpr char PrefixTrackD0Me[] = "TrackD0/ME/";
inline constexpr char PrefixTrackLcSe[] = "TrackLc/SE/";
inline constexpr char PrefixTrackLcMe[] = "TrackLc/ME/";
inline constexpr char PrefixD0D0Se[] = "D0D0/SE/";
inline constexpr char PrefixD0D0Me[] = "D0D0/ME/";

inline constexpr char PrefixV0V0Se[] = "V0V0/SE/";
inline constexpr char PrefixV0V0Me[] = "V0V0/ME/";

inline constexpr char PrefixTrackResonanceSe[] = "TrackResonance/SE/";
inline constexpr char PrefixTrackResonanceMe[] = "TrackResonance/ME/";

inline constexpr char PrefixTrackPi0Se[] = "TrackPi0/SE/";
inline constexpr char PrefixTrackPi0Me[] = "TrackPi0/ME/";
inline constexpr char PrefixTrackEtaSe[] = "TrackEta/SE/";
inline constexpr char PrefixTrackEtaMe[] = "TrackEta/ME/";

inline constexpr char PrefixV0ResonanceSe[] = "V0Resonance/SE/";
inline constexpr char PrefixV0ResonanceMe[] = "V0Resonance/ME/";

inline constexpr char PrefixTrackCascadeSe[] = "TrackCascade/SE/";
inline constexpr char PrefixTrackCascadeMe[] = "TrackCascade/ME/";

inline constexpr char PrefixTrackKinkSe[] = "TrackKink/SE/";
inline constexpr char PrefixTrackKinkMe[] = "TrackKink/ME/";

inline constexpr char PrefixMcParticleMcParticleSe[] = "McParticleMcParticle/SE/";
inline constexpr char PrefixMcParticleMcParticleMe[] = "McParticleMcParticle/ME/";

inline constexpr char PrefixTrackOmegaMesonSe[] = "TrackOmegaMeson/SE/";
inline constexpr char PrefixTrackOmegaMesonMe[] = "TrackOmegaMeson/ME/";

} // namespace o2::analysis::femto::pairhistmanager

// These sub-managers each (re)open the o2::analysis::femto::pairhistmanager namespace
// themselves -- they must be included here, after the shared declarations above but outside
// of this header's own namespace block, so that "o2::framework::..." inside them resolves to
// the global ::o2::framework namespace rather than being looked up as a (nonexistent) nested
// "pairhistmanager::o2" namespace.
#include "PWGCF/Femto/Core/pairAngularHistManager.h"
#include "PWGCF/Femto/Core/pairHelicityHistManager.h"
#include "PWGCF/Femto/Core/pairKstarHistManager.h"
#include "PWGCF/Femto/Core/pairResonanceHistManager.h"
#include "PWGCF/Femto/Core/pairShHistManager.h"
#include "PWGCF/Femto/Core/pairThreeDHistManager.h"

namespace o2::analysis::femto::pairhistmanager
{
// Orchestrator: owns the pair-level state shared across all histogram groups (the particle
// 4-vectors, k*/k_T/m_T/invariant mass/multiplicity/centrality, the pair cuts and the
// event-mixing QA), and delegates the actual histogram bookkeeping to one dedicated manager per
// physics topic:
//  - PairKstarHistManager:    the "normal femtoscopy" k*/k_T/m_T/p_T correlations and the
//                             alpha/beta_lab angles
//  - PairAngularHistManager:  Delta-eta/Delta-phi angular correlations
//  - PairThreeDHistManager:   the Bertsch-Pratt 3D (q_out/q_side/q_long) decomposition and its
//                             event-shape-engineering extension
//  - PairShHistManager:       the spherical-harmonics (SHM) decomposition
//  - PairResonanceHistManager: properties of the reconstructed resonance (invariant mass,
//                             per-particle mass, Dalitz plot)
// Each sub-manager caches only the derived kinematics unique to its own topic (set once per pair
// in setPairKinematics()/setPairMc()/setPairMcTruth()); the common pair-level scalars stay here
// and are passed into fill()/fillMc()/fillMcTruth() of each sub-manager.
template <auto& prefix,
          modes::Particle particleType1,
          modes::Particle particleType2>
class PairHistManager
{
 public:
  PairHistManager() = default;
  ~PairHistManager() = default;

  template <modes::Mode mode, typename T1, typename T2, typename T3>
  void init(o2::framework::HistogramRegistry* registry,
            std::map<PairHist, std::vector<o2::framework::AxisSpec>> const& Specs,
            T1 const& ConfPairBinning,
            T2 const& ConfPairCuts,
            T3 const& ConfMixing)
  {
    mHistogramRegistry = registry;

    mUsePdgMass = ConfPairBinning.usePdgMass.value;

    // transverse mass type
    mMtType = static_cast<modes::TransverseMassType>(ConfPairBinning.transverseMassType.value);

    // values for cuts
    mKstarMin = ConfPairCuts.kstarMin.value;
    mKstarMax = ConfPairCuts.kstarMax.value;
    mKtMin = ConfPairCuts.ktMin.value;
    mKtMax = ConfPairCuts.ktMax.value;
    mMtMin = ConfPairCuts.mtMin.value;
    mMtMax = ConfPairCuts.mtMax.value;
    mMassInvMin = ConfPairCuts.massInvMin.value;
    mMassInvMax = ConfPairCuts.massInvMax.value;
    mPairPtMin = ConfPairCuts.pairPtMin.value;
    mPairPtMax = ConfPairCuts.pairPtMax.value;
    mPairEtaMin = ConfPairCuts.pairEtaMin.value;
    mPairEtaMax = ConfPairCuts.pairEtaMax.value;
    mPairPhiMin = ConfPairCuts.pairPhiMin.value;
    mPairPhiMax = ConfPairCuts.pairPhiMax.value;
    mPairRapidityMin = ConfPairCuts.pairRapidityMin.value;
    mPairRapidityMax = ConfPairCuts.pairRapidityMax.value;

    mPairCorrelationQa = ConfMixing.enablePairCorrelationQa.value;
    mEventMixingQa = ConfMixing.enableEventMixingQa.value;

    if constexpr (isFlagSet(mode, modes::Mode::kReco)) {
      mKstarHistManager.init(registry, ConfPairBinning, ConfPairBinning.kstarActivation);
      mAngularHistManager.init(registry, ConfPairBinning, ConfPairBinning.angularActivation);
      mThreeDHistManager.init(registry, ConfPairBinning, ConfPairBinning.threeDActivation);
      mShHistManager.init(registry, ConfPairBinning, ConfPairBinning.shActivation);
      mResonanceHistManager.init(registry, ConfPairBinning, ConfPairBinning.resonanceActivation);
      mHelicityHistManager.init(registry, ConfPairBinning, ConfPairBinning.helicityActivation);
      mUseHeavierHelicityDaughter = ConfPairBinning.helicityActivation.useHeavierDaughter.value;
      // cos(helicity angle) is only computed for track + two-body particle pairs (see
      // setPairKinematics()); fail early instead of silently filling a constant value
      if constexpr (!IsTrackTwoBody) {
        if (mHelicityHistManager.needsCosTheta()) {
          LOG(fatal) << "Helicity histograms are enabled, but cos(helicity angle) is only supported for track + V0/two-track resonance/D0 pairs. Breaking...";
        }
      }
    }

    // reco-vs-truth correlation: requires BOTH a reco pair and matched mc info
    if constexpr (isFlagSet(mode, modes::Mode::kReco) && isFlagSet(mode, modes::Mode::kMc)) {
      mKstarHistManager.initMc(ConfPairBinning);
      mThreeDHistManager.initMc(ConfPairBinning);
      mResonanceHistManager.initMc(ConfPairBinning);
      mHelicityHistManager.initMc(ConfPairBinning);
    }

    // pure mc-truth pair: requires mc info WITHOUT a reco pair
    if constexpr (isFlagSet(mode, modes::Mode::kMc) && !isFlagSet(mode, modes::Mode::kReco)) {
      mKstarHistManager.initMcTruth(ConfPairBinning);
      mAngularHistManager.initMcTruth(ConfPairBinning);
      mThreeDHistManager.initMcTruth(ConfPairBinning);
      mResonanceHistManager.initMcTruth(ConfPairBinning);
    }

    if constexpr (isFlagSet(mode, modes::Mode::kSe)) {
      initSeMixingQa(Specs);
    }

    if constexpr (isFlagSet(mode, modes::Mode::kMe)) {
      initMeMixingQa(Specs);
    }
  }

  void setMass(int PdgParticle1, int PdgParticle2)
  {
    mPdgMass1 = utils::getPdgMass(PdgParticle1);
    mPdgMass2 = utils::getPdgMass(PdgParticle2);
  }

  void setMass(int PdgParticle1, int PdgPosDauParticle1, int PdgNegDauParticle1, int PdgParticle2, int PdgPosDauParticle2, int PdgNegDauParticle2)
  {
    mPdgMass1 = utils::getPdgMass(PdgParticle1);
    mPdgMassPosDau1 = utils::getPdgMass(PdgPosDauParticle1);
    mPdgMassNegDau1 = utils::getPdgMass(PdgNegDauParticle1);
    mPdgMass2 = utils::getPdgMass(PdgParticle2);
    mPdgMassPosDau2 = utils::getPdgMass(PdgPosDauParticle2);
    mPdgMassNegDau2 = utils::getPdgMass(PdgNegDauParticle2);
  }
  void setCharge(int chargeAbsParticle1, int chargeAbsParticle2)
  {
    // the pt stored is actually as pt/z for tracks, so in case of particles with z > 1, we have to rescale the pt (this is so far only for He3 the case)
    mAbsCharge1 = std::abs(chargeAbsParticle1);
    mAbsCharge2 = std::abs(chargeAbsParticle2);
  }

  // tableExtra: empty for pairs whose particle 2 has no daughters to resolve (e.g. Track-Kink,
  // Track-Cascade, Track-TwoPhotonResonance), or std::tie(table) with the table the daughter
  // indices of particle 2 point into: the daughter table for Track-V0, the track table for
  // Track-TwoTrackResonance -- see setPairKinematics() above. Naming
  // same-event/mixed-event explicitly (rather than overloading on collision count) means there
  // is never a same-arity collision to disambiguate between the two.
  template <typename T1, typename T2, typename T3, typename TTableExtra = std::tuple<>>
  void setPairSameEvent(T1 const& particle1, T2 const& particle2, T3 const& col, TTableExtra const& tableExtra = {})
  {
    std::apply([&](auto const&... table) { setPairKinematics(particle1, particle2, table..., col); }, tableExtra);
    mMult = col.mult();
    mCent = col.cent();
  }

  // see setPairSameEvent() above for tableExtra
  template <typename T1, typename T2, typename T3, typename T4, typename TTableExtra = std::tuple<>>
  void setPairMixedEvent(T1 const& particle1, T2 const& particle2, T3 const& col1, T4 const& col2, TTableExtra const& tableExtra = {})
  {
    std::apply([&](auto const&... table) { setPairKinematics(particle1, particle2, table..., col1); }, tableExtra);
    mMult = 0.5f * (col1.mult() + col2.mult()); // if mixing with multiplicity, should be in the same mixing bin
    mCent = 0.5f * (col1.cent() + col2.cent()); // if mixing with centrality, should be in the same mixing bin
  }

  template <typename T1, typename T2, typename T3>
  void setPairMc(T1 const& particle1, T2 const& particle2, T3 const& /*mcParticles*/)
  {
    if (!particle1.has_fMcParticle() || !particle2.has_fMcParticle()) {
      mHasMcPair = false;
      return;
    }
    mHasMcPair = true;

    auto mcParticle1 = particle1.template fMcParticle_as<T3>();
    auto mcParticle2 = particle2.template fMcParticle_as<T3>();

    mTrueParticle1 = ROOT::Math::PtEtaPhiMVector(mcParticle1.pt(), mcParticle1.eta(), mcParticle1.phi(), mPdgMass1);
    mTrueParticle2 = ROOT::Math::PtEtaPhiMVector(mcParticle2.pt(), mcParticle2.eta(), mcParticle2.phi(), mPdgMass2);

    // compute true kinematics
    mTrueKt = femtomath::getKt(mTrueParticle1, mTrueParticle2);
    mTrueMt = femtomath::getMt(mTrueParticle1, mTrueParticle2, mMtType);
    mTrueMinv = femtomath::getMinv(mTrueParticle1, mTrueParticle2);
    mTrueKstar = femtomath::getKstar(mTrueParticle1, mTrueParticle2);

    if (mThreeDHistManager.plotBertschPratt()) {
      std::tie(mTrueQout, mTrueQside, mTrueQlong) = femtomath::computeBertschPrattLCMS(mTrueParticle1, mTrueParticle2);
    }
  }

  // tableExtra: forwarded to setPairSameEvent() -- see there for details. Naming same-event/
  // mixed-event explicitly (rather than overloading on collision count) means there is never a
  // same-arity collision to disambiguate between the two.
  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename TTableExtra = std::tuple<>>
  void setPairMcSameEvent(T1 const& particle1, T2 const& particle2, T3 const& mcParticles, T4 const& col, T5 const& /*mcCols*/, TTableExtra const& tableExtra = {})
  {
    setPairSameEvent(particle1, particle2, col, tableExtra);
    setPairMc(particle1, particle2, mcParticles);
    std::apply([&](auto const&... table) { setPairMcHelicity(particle2, mcParticles, table...); }, tableExtra);
    if (!col.has_fMcCol()) {
      mHasMcCol = false;
      return;
    }
    mHasMcCol = true;
    auto mcCol = col.template fMcCol_as<T5>();
    mTrueMult = mcCol.mult();
    mTrueCent = mcCol.cent();
  }

  // tableExtra: forwarded to setPairMixedEvent() -- see setPairSameEvent() above for details
  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename T6, typename TTableExtra = std::tuple<>>
  void setPairMcMixedEvent(T1 const& particle1, T2 const& particle2, T3 const& mcParticles, T4 const& col1, T5 const& col2, T6 const& /*mcCols*/, TTableExtra const& tableExtra = {})
  {
    setPairMixedEvent(particle1, particle2, col1, col2, tableExtra);
    setPairMc(particle1, particle2, mcParticles);
    std::apply([&](auto const&... table) { setPairMcHelicity(particle2, mcParticles, table...); }, tableExtra);
    if (!col1.has_fMcCol() || !col2.has_fMcCol()) {
      mHasMcCol = false;
      return;
    }
    mHasMcCol = true;
    auto mcCol1 = col1.template fMcCol_as<T6>();
    auto mcCol2 = col2.template fMcCol_as<T6>();
    mTrueMult = 0.5f * (mcCol1.mult() + mcCol2.mult());
    mTrueCent = 0.5f * (mcCol1.cent() + mcCol2.cent());
  }

  // true cos(helicity angle) for the reco-vs-truth comparison, same definition and daughter
  // choice as the reco value (see setPairKinematics()), computed from the generated momenta of the
  // two daughters. daughterTable is the table the daughter indices of particle 2 point into (the
  // daughter table for V0s, the track table for two-track resonances), joined with its mc labels.
  // Only true decays get a value: both daughters must be generated daughters of the mc particle
  // particle 2 is matched to, otherwise (combinatorial background, missing labels) there is no
  // true helicity angle and the pair is not filled into the reco-vs-truth histograms.
  template <typename T1, typename T2, typename T3>
  void setPairMcHelicity(T1 const& particle2, T2 const& /*mcParticles*/, T3 const& daughterTable)
  {
    mHasTrueCosTheta = false;
    if (!mHelicityHistManager.needsCosTheta() || !mHasMcPair) {
      return;
    }
    if constexpr (IsTrackTwoBody && (utils::HasTwoBodyDecay<T1> || utils::HasDaughterTracks<T1>)) {
      using DaughterRow = typename T3::iterator;
      if constexpr (utils::HasMcLabel<DaughterRow>) {
        const auto [posDaughter, negDaughter] = utils::twoBodyDaughters(particle2, daughterTable);
        if (!posDaughter.has_fMcParticle() || !negDaughter.has_fMcParticle()) {
          return;
        }
        auto mcPos = posDaughter.template fMcParticle_as<T2>();
        auto mcNeg = negDaughter.template fMcParticle_as<T2>();
        if (mcPos.fMcMotherId() != particle2.fMcParticleId() || mcNeg.fMcMotherId() != particle2.fMcParticleId()) {
          return;
        }
        // generated daughters; the generated mother momentum is their sum
        const ROOT::Math::PtEtaPhiMVector posDau4v(mcPos.pt(), mcPos.eta(), mcPos.phi(), mPdgMassPosDau2);
        const ROOT::Math::PtEtaPhiMVector negDau4v(mcNeg.pt(), mcNeg.eta(), mcNeg.phi(), mPdgMassNegDau2);
        if (const auto cosTheta = femtomath::getCosHelicityAngle(posDau4v, negDau4v)) {
          mTrueCosTheta = helicityFlipSign() ? -*cosTheta : *cosTheta;
          mHasTrueCosTheta = true;
        }
      } else {
        LOG(fatal) << "Helicity histograms in mc processing need the daughter table of particle 2 joined with its mc labels. Breaking...";
      }
    }
  }

  // no daughter table forwarded: no true helicity angle (setPairKinematics() already stops the
  // task if helicity histograms are enabled for such a pair)
  template <typename T1, typename T2>
  void setPairMcHelicity(T1 const& /*particle2*/, T2 const& /*mcParticles*/)
  {
    mHasTrueCosTheta = false;
  }

  // the reco and true helicity angle use the same daughter: the positive one, or the negative one
  // (back to back in the rest frame, so cos flips sign) if ConfHelicityActivation.useHeavierDaughter
  // asks for the heavier/lighter daughter and that is the negative one. Equal masses: positive.
  [[nodiscard]] bool helicityFlipSign() const
  {
    return mUseHeavierHelicityDaughter ? (mPdgMassNegDau2 > mPdgMassPosDau2) : (mPdgMassPosDau2 > mPdgMassNegDau2);
  }

  // pure mc-truth pair: particles ARE the truth, no reco track/trackTable exists.
  // Mass is always the PDG mass here — there is no "reconstructed mass" concept
  // for a truth particle, so mUsePdgMass is not consulted in this path.
  // NOTE: Dalitz plots are not supported here — there is no trackTable/daughter
  // structure for a pure mc-truth particle-particle pair.
  template <typename T1, typename T2>
  void setPairMcTruth(T1 const& particle1, T2 const& particle2)
  {
    mTrueParticle1 = ROOT::Math::PtEtaPhiMVector(particle1.pt(), particle1.eta(), particle1.phi(), mPdgMass1);
    mTrueParticle2 = ROOT::Math::PtEtaPhiMVector(particle2.pt(), particle2.eta(), particle2.phi(), mPdgMass2);

    mTrueKt = femtomath::getKt(mTrueParticle1, mTrueParticle2);
    mTrueMt = femtomath::getMt(mTrueParticle1, mTrueParticle2, mMtType);
    mTrueMinv = femtomath::getMinv(mTrueParticle1, mTrueParticle2);
    mTrueKstar = femtomath::getKstar(mTrueParticle1, mTrueParticle2);

    // in the pure mc-truth path there is no reco counterpart, so the generated values are also
    // stored in the reco members; they are used by getKinematic(), i.e. by the kinematic histograms
    // of the pair cleaner and of the close pair rejection
    mKt = mTrueKt;
    mMt = mTrueMt;
    mMassInv = mTrueMinv;
    mKstar = mTrueKstar;

    if (mThreeDHistManager.plotBertschPratt()) {
      std::tie(mTrueQout, mTrueQside, mTrueQlong) = femtomath::computeBertschPrattLCMS(mTrueParticle1, mTrueParticle2);
    }
    if (mAngularHistManager.plotDeltaEtaDeltaPhi()) {
      mTrueDeltaEta = mTrueParticle1.Eta() - mTrueParticle2.Eta();
      mTrueDeltaPhi = RecoDecay::constrainAngle(mTrueParticle1.Phi() - mTrueParticle2.Phi(), -o2::constants::math::PIHalf);
    }
    // always computed, unconditionally -- cheap (a 4-vector sum plus Pt/Eta/Phi/Rapidity
    // getters), and gating it behind whether anything currently needs it is exactly the kind of
    // coupling that let checkPairCutsMcTruth() silently compare against a stale default (see its
    // own comment)
    ROOT::Math::PtEtaPhiMVector truePairVector = mTrueParticle1 + mTrueParticle2;
    mTruePairPt = truePairVector.Pt();
    mTruePairEta = truePairVector.Eta();
    mTruePairPhi = RecoDecay::constrainAngle(truePairVector.Phi());
    mTruePairRapidity = truePairVector.Rapidity();
  }

  // same-event: single (truth) collision for true mult/cent
  template <typename T1, typename T2, typename T3>
  void setPairMcTruth(T1 const& particle1, T2 const& particle2, T3 const& col)
  {
    setPairMcTruth(particle1, particle2);
    mTrueMult = col.mult();
    mTrueCent = col.cent();
  }

  // mixed-event: two (truth) collisions, averaged mult/cent — same convention as setPair
  template <typename T1, typename T2, typename T3, typename T4>
  void setPairMcTruth(T1 const& particle1, T2 const& particle2, T3 const& col1, T4 const& col2)
  {
    setPairMcTruth(particle1, particle2);
    mTrueMult = 0.5f * (col1.mult() + col2.mult());
    mTrueCent = 0.5f * (col1.cent() + col2.cent());
  }

  /// pair cuts on the mc-truth values, for the pure mc-truth path (kMc without kReco),
  /// where the reco values are never set
  bool checkPairCutsMcTruth() const
  {
    return (!(mKstarMin > 0.f) || mTrueKstar > mKstarMin) &&
           (!(mKstarMax > 0.f) || mTrueKstar < mKstarMax) &&
           (!(mKtMin > 0.f) || mTrueKt > mKtMin) &&
           (!(mKtMax > 0.f) || mTrueKt < mKtMax) &&
           (!(mMtMin > 0.f) || mTrueMt > mMtMin) &&
           (!(mMtMax > 0.f) || mTrueMt < mMtMax) &&
           (!(mMassInvMin > 0.f) || mTrueMinv > mMassInvMin) &&
           (!(mMassInvMax > 0.f) || mTrueMinv < mMassInvMax) &&
           (!(mPairPtMin > 0.f) || mTruePairPt > mPairPtMin) &&
           (!(mPairPtMax > 0.f) || mTruePairPt < mPairPtMax) &&
           mTruePairEta > mPairEtaMin && mTruePairEta < mPairEtaMax &&
           mTruePairPhi > mPairPhiMin && mTruePairPhi < mPairPhiMax &&
           mTruePairRapidity > mPairRapidityMin && mTruePairRapidity < mPairRapidityMax;
  }

  bool checkPairCuts() const
  {
    return (!(mKstarMin > 0.f) || mKstar > mKstarMin) &&
           (!(mKstarMax > 0.f) || mKstar < mKstarMax) &&
           (!(mKtMin > 0.f) || mKt > mKtMin) &&
           (!(mKtMax > 0.f) || mKt < mKtMax) &&
           (!(mMtMin > 0.f) || mMt > mMtMin) &&
           (!(mMtMax > 0.f) || mMt < mMtMax) &&
           (!(mMassInvMin > 0.f) || mMassInv > mMassInvMin) &&
           (!(mMassInvMax > 0.f) || mMassInv < mMassInvMax) &&
           (!(mPairPtMin > 0.f) || mPairPt > mPairPtMin) &&
           (!(mPairPtMax > 0.f) || mPairPt < mPairPtMax) &&
           mPairEta > mPairEtaMin && mPairEta < mPairEtaMax &&
           mPairPhi > mPairPhiMin && mPairPhi < mPairPhiMax &&
           mPairRapidity > mPairRapidityMin && mPairRapidity < mPairRapidityMax

      ;
  }

  template <modes::Mode mode>
  void fill()
  {
    // track the closest (minimum) kstar among accepted pairs this event -- used by the dN/deta
    // trigger (see dndetaBuilder.h) to tag its per-track entries with the triggering kinematic,
    // independent of which mode (data/mc/mc-truth) accepted this particular pair
    if (mMinimumAcceptedKstar < 0.f || mKstar < mMinimumAcceptedKstar) {
      mMinimumAcceptedKstar = mKstar;
    }
    if constexpr (isFlagSet(mode, modes::Mode::kReco)) {
      fillAnalysis();
    }
    if constexpr (isFlagSet(mode, modes::Mode::kReco) && isFlagSet(mode, modes::Mode::kMc)) {
      fillMc();
    }
    if constexpr (isFlagSet(mode, modes::Mode::kMc) && !isFlagSet(mode, modes::Mode::kReco)) {
      fillMcTruth();
    }
  }

  /// minimum kstar among pairs accepted since the last resetTrackedParticlesPerEvent() call, or -1
  /// if no pair was accepted this event -- used by the dN/deta trigger (see dndetaBuilder.h)
  [[nodiscard]] float getMinimumAcceptedKstar() const { return mMinimumAcceptedKstar; }

  /// whether the task needs to set up CCDB and load efficiency histograms for the
  /// Delta-eta-Delta-phi weight at all -- check once at init() before bothering
  [[nodiscard]] bool angularUseWeight() const { return mAngularHistManager.useWeight(); }
  /// called by the task once (e.g. in its own init()), after loading the per-species efficiency
  /// histograms from CCDB -- only meaningful if angularUseWeight() is true. The per-pair lookup
  /// itself happens automatically in setPairKinematicsCommon(), no further calls needed.
  void setAngularEfficiencyHistograms(std::shared_ptr<TH1> effHist1, std::shared_ptr<TH1> effHist2) { mAngularHistManager.setEfficiencyHistograms(std::move(effHist1), std::move(effHist2)); }

  template <typename T1, typename T2>
  void trackParticlesPerEvent(T1 const& particle1, T2 const& particle2)
  {
    if (!mPairCorrelationQa) {
      return;
    }
    mParticles1PerEvent.insert(particle1.globalIndex());
    mParticles2PerEvent.insert(particle2.globalIndex());
  }

  template <typename T1, typename T2>
  void fillMixingQaMe(T1 const& col1, T2 const& col2)
  {
    if (mEventMixingQa) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(MixingQaDir) + HIST(getHistName(kMeVtz1VsMult1VsCent1VsVtz2VsMult2VsCent2, HistTable)), col1.posZ(), col1.mult(), col1.cent(), col2.posZ(), col2.mult(), col2.cent());
    }
  }

  void resetTrackedParticlesPerEvent()
  {
    mParticles1PerEvent.clear();
    mParticles1PerEvent.reserve(100);
    mParticles2PerEvent.clear();
    mParticles2PerEvent.reserve(100);
    mMinimumAcceptedKstar = -1.f;
  }

  void fillMixingQaSe()
  {
    if (mPairCorrelationQa) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(MixingQaDir) + HIST(getHistName(kSeNpart1VsNpart2, HistTable)), mParticles1PerEvent.size(), mParticles2PerEvent.size());
    }
  }

  void fillMixingQaMePerEvent()
  {
    if (mPairCorrelationQa) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(MixingQaDir) + HIST(getHistName(kMeNpart1VsNpart2, HistTable)), mParticles1PerEvent.size(), mParticles2PerEvent.size());
    }
  }

  void fillMixingQaMePerMixingBin(int windowSizeRaw, int windowSizeEffective)
  {
    if (mPairCorrelationQa) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(MixingQaDir) + HIST(getHistName(kMeMixingWindowRaw, HistTable)), windowSizeRaw);
      mHistogramRegistry->fill(HIST(prefix) + HIST(MixingQaDir) + HIST(getHistName(kMeMixingWindowEffective, HistTable)), windowSizeEffective);
    }
  }

  // kinematicVariable is supplied by the caller (CPR/pair cleaner), each of which carries its own
  // Configurable for it -- this manager has no opinion of its own on which variable to report
  float getKinematic(modes::KinematicVariable kinematicVariable) const
  {
    switch (kinematicVariable) {
      case modes::KinematicVariable::kKstar:
        return mKstar;
        break;
      case modes::KinematicVariable::kKt:
        return mKt;
        break;
      case modes::KinematicVariable::kMt:
        return mMt;
        break;
      default:
        LOG(fatal) << "Invalid kinematic Variable, breaking...";
    }
    return mKstar;
  }

 private:
  void initSeMixingQa(std::map<PairHist, std::vector<o2::framework::AxisSpec>> const& Specs)
  {
    std::string dir = std::string(prefix) + std::string(MixingQaDir);
    if (mPairCorrelationQa) {
      mHistogramRegistry->add(dir + getHistNameV2(kSeNpart1VsNpart2, HistTable), getHistDesc(kSeNpart1VsNpart2, HistTable), getHistType(kSeNpart1VsNpart2, HistTable), {Specs.at(kSeNpart1VsNpart2)});
    }
  }

  void initMeMixingQa(std::map<PairHist, std::vector<o2::framework::AxisSpec>> const& Specs)
  {
    std::string dir = std::string(prefix) + std::string(MixingQaDir);
    if (mPairCorrelationQa) {
      mHistogramRegistry->add(dir + getHistNameV2(kMeMixingWindowRaw, HistTable), getHistDesc(kMeMixingWindowRaw, HistTable), getHistType(kMeMixingWindowRaw, HistTable), {Specs.at(kMeMixingWindowRaw)});
      mHistogramRegistry->add(dir + getHistNameV2(kMeMixingWindowEffective, HistTable), getHistDesc(kMeMixingWindowEffective, HistTable), getHistType(kMeMixingWindowEffective, HistTable), {Specs.at(kMeMixingWindowEffective)});
      mHistogramRegistry->add(dir + getHistNameV2(kMeNpart1VsNpart2, HistTable), getHistDesc(kMeNpart1VsNpart2, HistTable), getHistType(kMeNpart1VsNpart2, HistTable), {Specs.at(kMeNpart1VsNpart2)});
    }
    if (mEventMixingQa) {
      mHistogramRegistry->add(dir + getHistNameV2(kMeVtz1VsMult1VsCent1VsVtz2VsMult2VsCent2, HistTable), getHistDesc(kMeVtz1VsMult1VsCent1VsVtz2VsMult2VsCent2, HistTable), getHistType(kMeVtz1VsMult1VsCent1VsVtz2VsMult2VsCent2, HistTable), {Specs.at(kMeVtz1VsMult1VsCent1VsVtz2VsMult2VsCent2)});
    }
  }

  // Dalitz-eligible pairs (particle1 a track, particle2 a V0/two-track-resonance/charm-hadron)
  // need the track table to resolve particle2's daughters; everyone else does not -- see the
  // no-table overload below, used whenever particleType1/particleType2 rule that out at compile
  // time (so callers that genuinely have no track table, like Track-Kink/Track-Cascade/
  // Track-TwoPhotonResonance pairs, are not forced to supply one).
  template <typename T1, typename T2, typename T3, typename T4>
  void setPairKinematics(T1 const& particle1, T2 const& particle2, T3 const& daughterTable, T4 const& col)
  {
    setPairKinematicsCommon(particle1, particle2, col);

    // particle2 with a two-body decay table (V0s, D0s: daughters at the decay vertex) or with
    // daughter tracks (two-track resonances: decays at the primary vertex), see femtoUtils.h
    constexpr bool HasDecayTable = utils::HasTwoBodyDecay<T2>;
    constexpr bool HasDaughterTracks = utils::HasDaughterTracks<T2>;

    if (mResonanceHistManager.plotDalitz()) {
      if constexpr (IsTrackTwoBody && HasDecayTable) {
        // V0/D0 daughters from the decay table (momenta at the decay vertex)
        const auto masses = decaytrajectories::twoBodyDaughterMasses(particle2);
        const auto momenta = decaykinematics::reconstructDaughters(particle2.pt(), particle2.eta(), particle2.phi(), particle2.mass(), masses[0], masses[1], particle2.thetaStar(), particle2.psiStar());
        const auto pos = decaykinematics::toPtEtaPhi(momenta.first);
        const auto neg = decaykinematics::toPtEtaPhi(momenta.second);
        ROOT::Math::PtEtaPhiMVector posDau4v(pos.pt, pos.eta, pos.phi, mPdgMassPosDau2);
        ROOT::Math::PtEtaPhiMVector negDau4v(neg.pt, neg.eta, neg.phi, mPdgMassNegDau2);
        mMassTot2 = (mParticle1 + posDau4v + negDau4v).M2();
        mMass12 = (mParticle1 + posDau4v).M2();
        mMass13 = (mParticle1 + negDau4v).M2();
      } else if constexpr (IsTrackTwoBody && HasDaughterTracks) {
        // particles decaying (close to) the primary vertex: the daughters are tracks
        const auto [posDaughter, negDaughter] = utils::twoBodyDaughters(particle2, daughterTable);
        ROOT::Math::PtEtaPhiMVector posDau4v = ROOT::Math::PtEtaPhiMVector(posDaughter.pt(), posDaughter.eta(), posDaughter.phi(), mPdgMassPosDau2);
        ROOT::Math::PtEtaPhiMVector negDau4v = ROOT::Math::PtEtaPhiMVector(negDaughter.pt(), negDaughter.eta(), negDaughter.phi(), mPdgMassNegDau2);
        mMassTot2 = (mParticle1 + posDau4v + negDau4v).M2();
        mMass12 = (mParticle1 + posDau4v).M2();
        mMass13 = (mParticle1 + negDau4v).M2();
      }
    }

    if (mHelicityHistManager.needsCosTheta()) {
      // reset per pair, so a pair where the angle cannot be computed never reuses the previous
      // pair's value (lands in the underflow bin instead)
      mCosTheta = CosThetaInvalid;
      // Definition (same as FemtoUniverse, femtoUniversePairTaskTrackV0Helicity): cos of the angle
      // between a daughter, boosted into the rest frame of the daughter pair (pos + neg, PDG
      // daughter masses), and the mother momentum in the lab frame.
      // ConfHelicityActivation.useHeavierDaughter (default true) uses the heavier daughter (e.g.
      // the (anti)proton for a Lambda/AntiLambda); if false, the lighter one (e.g. the pion).
      // Daughters of equal mass (K0short, phi, rho) always use the positive daughter. In the rest
      // frame the daughters are back to back, so using the negative daughter only flips the sign.
      const bool flipSign = helicityFlipSign();
      if constexpr (IsTrackTwoBody && HasDecayTable) {
        // the decay table stores the rest frame polar angle of the positive daughter w.r.t. the
        // direction of the daughter pair, i.e. exactly the angle defined above
        mCosTheta = flipSign ? -std::cos(particle2.thetaStar()) : std::cos(particle2.thetaStar());
      } else if constexpr (IsTrackTwoBody && HasDaughterTracks) {
        const auto [posDaughter, negDaughter] = utils::twoBodyDaughters(particle2, daughterTable);
        const ROOT::Math::PtEtaPhiMVector posDau4v(posDaughter.pt(), posDaughter.eta(), posDaughter.phi(), mPdgMassPosDau2);
        const ROOT::Math::PtEtaPhiMVector negDau4v(negDaughter.pt(), negDaughter.eta(), negDaughter.phi(), mPdgMassNegDau2);
        // projected onto the reconstructed mother momentum
        if (const auto cosTheta = femtomath::getCosHelicityAngle(posDau4v, negDau4v, mParticle2)) {
          mCosTheta = flipSign ? -*cosTheta : *cosTheta;
        }
      } else {
        // e.g. Lc (three-body decay table, no positive/negative daughter)
        LOG(fatal) << "Helicity histograms are enabled, but particle 2 has neither a two-body decay table nor daughter tracks. Breaking...";
      }
    }
  }

  // no-table overload: for pairs where particle2 has no daughters resolvable from a track table
  // (or no Dalitz plot is structurally possible for this particleType1/particleType2 combo), so
  // there is nothing for a track table to do here -- Dalitz is simply unavailable on this path.
  template <typename T1, typename T2, typename T3>
  void setPairKinematics(T1 const& particle1, T2 const& particle2, T3 const& col)
  {
    setPairKinematicsCommon(particle1, particle2, col);
    if (mHelicityHistManager.needsCosTheta()) {
      LOG(fatal) << "Helicity histograms are enabled, but no track table was passed to resolve the daughters of particle 2. Breaking...";
    }
  }

  template <typename T1, typename T2, typename T3>
  void setPairKinematicsCommon(T1 const& particle1, T2 const& particle2, T3 const& col)
  {
    // if one of the particles has a mass getter (like lambda), we cache the value for the filling later
    // otherwise set it to the pdg mass
    if constexpr (utils::HasMass<T1>) {
      mRecoMass1 = particle1.mass();
    } else {
      mRecoMass1 = mPdgMass1;
    }
    if constexpr (utils::HasMass<T2>) {
      mRecoMass2 = particle2.mass();
    } else {
      mRecoMass2 = mPdgMass2;
    }

    // get mass for 4-vectors
    double mass1 = 0.f;
    double mass2 = 0.f;
    if (mUsePdgMass) {
      mass1 = mPdgMass1;
      mass2 = mPdgMass2;
    } else {
      mass1 = mRecoMass1;
      mass2 = mRecoMass2;
    }

    // pt in track table is calculated from 1/signedPt from the original track table
    // in case of He with Z=2, we have to rescale the pt with the absolute charge
    mParticle1 = ROOT::Math::PtEtaPhiMVector(mAbsCharge1 * particle1.pt(), particle1.eta(), particle1.phi(), mass1);
    mParticle2 = ROOT::Math::PtEtaPhiMVector(mAbsCharge2 * particle2.pt(), particle2.eta(), particle2.phi(), mass2);

    // set kT
    mKt = femtomath::getKt(mParticle1, mParticle2);

    // set mT
    mMt = femtomath::getMt(mParticle1, mParticle2, mMtType);

    // set Minv
    mMassInv = femtomath::getMinv(mParticle1, mParticle2);

    // set kstar
    mKstar = femtomath::getKstar(mParticle1, mParticle2);

    // derived kinematics specific to each histogram group -- computed here (not in the
    // submanagers themselves) so every submanager is a pure histogram-bookkeeping class with
    // no physics math of its own; each plot*()/needs*() getter below is read from the
    // submanager's own activation flags, so the math is only done when actually needed.
    if (mKstarHistManager.needsAlpha()) {
      mAlpha = femtomath::getAlpha(mParticle1, mParticle2);
    }
    if (mKstarHistManager.needsBetaLab()) {
      mBetaLab = femtomath::getBetaLab(mParticle1, mParticle2);
    }

    if (mAngularHistManager.plotDeltaEtaDeltaPhi()) {
      mDeltaEta = mParticle1.Eta() - mParticle2.Eta();
      mDeltaPhi = RecoDecay::constrainAngle(mParticle1.Phi() - mParticle2.Phi(), -o2::constants::math::PIHalf);
    }
    if (mAngularHistManager.useWeight()) {
      // raw particle1/particle2 (not mParticle1/mParticle2), matching the pt/eta binning
      // convention of the efficiency histograms set via setAngularEfficiencyHistograms()
      mAngularHistManager.setWeight(particle1, particle2);
    }

    // always computed, unconditionally -- cheap, and gating it behind whether anything
    // currently needs it is exactly the kind of coupling that let checkPairCuts() silently
    // compare against a stale default (see its own comment). The pair's own invariant mass is
    // already known exactly (it's what we reconstruct it to be, from the two daughters' own
    // 4-vectors) -- no PDG mass assumption needed for the mother's rapidity, unlike e.g. a
    // daughter's reco-vs-PDG mass choice
    ROOT::Math::PtEtaPhiMVector pairVector = mParticle1 + mParticle2;
    mPairPt = pairVector.Pt();
    mPairEta = pairVector.Eta();
    mPairPhi = RecoDecay::constrainAngle(pairVector.Phi());
    mPairRapidity = pairVector.Rapidity();

    if (mThreeDHistManager.plotBertschPratt()) {
      std::tie(mQout, mQside, mQlong) = femtomath::computeBertschPrattLCMS(mParticle1, mParticle2);
    }
    if (mThreeDHistManager.plotEventShape() || mThreeDHistManager.plotEventShapeEpRotated()) {
      if (!mThreeDHistManager.plotBertschPratt()) {
        std::tie(mQout, mQside, mQlong) = femtomath::computeBertschPrattLCMS(mParticle1, mParticle2);
      }
      if constexpr (utils::HasEventShape<T3>) {
        mPairPhiFromEventPlaneAngle = femtomath::getPairPhiFromEventPlaneAngle(mParticle1, mParticle2, col);
        mQvector = col.qvec();
        if (mThreeDHistManager.plotEventShapeEpRotated()) {
          std::tie(mQxEp, mQyEp) = femtomath::rotateToEventPlane(mQout, mQside, mPairPhiFromEventPlaneAngle);
        }
      } else {
        LOG(fatal) << "plotEventShape or plotEventShapeEpRotated is enabled but the collision table has no event-shape columns. Breaking...";
      }
    }

    if (mShHistManager.plotSH()) {
      std::tie(mShKv, mShOut, mShSide, mShLong) = femtomath::computeShKinematics(mParticle1, mParticle2, mShHistManager.shFrame());
    }
  }

  void fillAnalysis()
  {
    mKstarHistManager.fill(mKstar, mKt, mMt, mMult, mCent, mParticle1.Pt(), mParticle2.Pt(), mRecoMass1, mRecoMass2, mAlpha, mBetaLab);
    mAngularHistManager.fill(mDeltaPhi, mDeltaEta);
    mThreeDHistManager.fill(mMt, mCent, mQout, mQside, mQlong, mQxEp, mQyEp, mQvector, mPairPhiFromEventPlaneAngle);
    mShHistManager.fill(mKstar, mKt, mMult, mCent, mShKv, mShOut, mShSide, mShLong);
    mResonanceHistManager.fill(mKstar, mMt, mMult, mCent, mParticle1.Pt(), mParticle2.Pt(), mMassInv, mMass12, mMass13, mMassTot2, mPairPt, mPairEta, mPairPhi);
    mHelicityHistManager.fill(mCosTheta, mKstar, mKt, mMt, mMassInv, mMult, mCent, mParticle1.Pt(), mParticle2.Pt(), mParticle2.P(), mRecoMass1, mRecoMass2);
  }

  // reco-vs-truth correlation fill (kReco and kMc both set)
  void fillMc()
  {
    mKstarHistManager.fillMc(mHasMcPair, mHasMcCol, mTrueKstar, mKstar, mTrueKt, mKt, mTrueMt, mMt, mTrueMult, mMult, mTrueCent, mCent);
    mThreeDHistManager.fillMc(mHasMcPair, mTrueQout, mQout, mTrueQside, mQside, mTrueQlong, mQlong);
    mResonanceHistManager.fillMc(mHasMcPair, mTrueMinv, mMassInv);
    mHelicityHistManager.fillMc(mHasTrueCosTheta, mTrueCosTheta, mCosTheta, mTrueKstar);
  }

  // pure mc-truth pair fill (kMc without kReco) — uses the same mTrue* members
  // that setPairMcTruth() populated; no mHasMcPair/mHasMcCol gating needed since
  // there is no missing-link case here (the particles ARE the truth particles)
  void fillMcTruth()
  {
    mKstarHistManager.fillMcTruth(mTrueKstar, mTrueKt, mTrueMt, mTrueParticle1.Pt(), mTrueParticle2.Pt(), mTrueMult, mTrueCent);
    mAngularHistManager.fillMcTruth(mTrueDeltaPhi, mTrueDeltaEta);
    mThreeDHistManager.fillMcTruth(mTrueQout, mTrueQside, mTrueQlong);
    mResonanceHistManager.fillMcTruth(mTrueMinv);
  }

  o2::framework::HistogramRegistry* mHistogramRegistry = nullptr;
  bool mUsePdgMass = true;
  double mPdgMass1 = 0.;
  double mPdgMassPosDau1 = 0;
  double mPdgMassNegDau1 = 0;
  double mPdgMass2 = 0.;
  double mPdgMassPosDau2 = 0;
  double mPdgMassNegDau2 = 0;

  modes::TransverseMassType mMtType = modes::TransverseMassType::kAveragePdgMass;

  int mAbsCharge1 = 1;
  int mAbsCharge2 = 1;
  ROOT::Math::PtEtaPhiMVector mParticle1;
  ROOT::Math::PtEtaPhiMVector mParticle2;
  float mRecoMass1 = 0.f;
  float mRecoMass2 = 0.f;
  float mKstar = 0.f;
  float mMinimumAcceptedKstar = -1.f; ///< minimum kstar among pairs accepted this event, see getMinimumAcceptedKstar()
  float mKt = 0.f;
  float mMt = 0.f;
  float mMassInv = 0.f;
  float mMult = 0.f;
  float mCent = 0.f;

  // Dalitz-plot kinematics (track + V0/two-track-resonance/charm-hadron daughter pairs),
  // computed here (needs daughter-track access and the compile-time particle types), filled by
  // mResonanceHistManager; gated by mResonanceHistManager.plotDalitz()
  double mMass12 = 0.;
  double mMass13 = 0.;
  double mMassTot2 = 0.;

  // cos(helicity angle); gated by mHelicityHistManager; see setPairKinematics() above
  // only track + two-body particle pairs can resolve the daughters needed for it
  static constexpr bool IsTrackTwoBody = modes::isEqual(particleType1, modes::Particle::kTrack) && (modes::isEqual(particleType2, modes::Particle::kV0) || modes::isEqual(particleType2, modes::Particle::kTwoTrackResonance) || modes::isEqual(particleType2, modes::Particle::kCharmHadron));
  static constexpr double CosThetaInvalid = -999.; // outside [-1, 1] -> underflow bin
  double mCosTheta = CosThetaInvalid;
  double mTrueCosTheta = CosThetaInvalid;
  bool mHasTrueCosTheta = false; // true helicity angle available (true decay with labelled daughters)
  bool mUseHeavierHelicityDaughter = true;

  // derived kinematics specific to each histogram group, computed in setPairKinematicsCommon()
  // and passed into the respective submanager's fill() (see PairKstarHistManager::needsAlpha()/
  // needsBetaLab())
  float mAlpha = 0.f;
  float mBetaLab = 0.f;
  // see PairAngularHistManager::plotDeltaEtaDeltaPhi()
  float mDeltaEta = 0.f;
  float mDeltaPhi = 0.f;
  // mother (pair) 4-vector kinematics: needed by PairResonanceHistManager's own mother-
  // kinematics histogram, and/or by the mother-level pair cuts below (checkPairCuts())
  float mPairPt = 0.f;
  float mPairEta = 0.f;
  float mPairPhi = 0.f;
  float mPairRapidity = 0.f;
  // see PairThreeDHistManager::plotBertschPratt()/plotEventShape()/plotEventShapeEpRotated()
  float mQout = 0.f;
  float mQside = 0.f;
  float mQlong = 0.f;
  float mQxEp = 0.f;
  float mQyEp = 0.f;
  float mQvector = 0.f;
  float mPairPhiFromEventPlaneAngle = 0.f;
  // see PairShHistManager::plotSH()
  float mShKv = 0.f;
  float mShOut = 0.f;
  float mShSide = 0.f;
  float mShLong = 0.f;

  // mc (used for both reco-vs-truth correlation AND pure mc-truth-only pairs —
  // for the latter, these are simply the primary/only kinematic values, not a
  // "true" comparison against anything)
  ROOT::Math::PtEtaPhiMVector mTrueParticle1;
  ROOT::Math::PtEtaPhiMVector mTrueParticle2;
  float mTrueKstar = 0.f;
  float mTrueKt = 0.f;
  float mTrueMt = 0.f;
  float mTrueMinv = 0.f;
  float mTrueMult = 0.f;
  float mTrueCent = 0.f;
  // see PairThreeDHistManager::plotBertschPratt()
  float mTrueQout = 0.f;
  float mTrueQside = 0.f;
  float mTrueQlong = 0.f;
  // see PairAngularHistManager::plotDeltaEtaDeltaPhi()
  float mTrueDeltaEta = 0.f;
  float mTrueDeltaPhi = 0.f;
  // mother (pair) 4-vector kinematics, pure mc-truth path -- always computed unconditionally,
  // see setPairMcTruth()
  float mTruePairPt = 0.f;
  float mTruePairEta = 0.f;
  float mTruePairPhi = 0.f;
  float mTruePairRapidity = 0.f;

  // cuts
  bool mHasMcPair = false;
  bool mHasMcCol = false;
  float mKstarMin = -1.f;
  float mKstarMax = -1.f;
  float mKtMin = -1.f;
  float mKtMax = -1.f;
  float mMtMin = -1.f;
  float mMtMax = -1.f;
  float mMassInvMin = -1;
  float mMassInvMax = -1;
  float mPairPtMin = -1.f;
  float mPairPtMax = -1.f;
  float mPairEtaMin = -1e6f;
  float mPairEtaMax = 1e6f;
  float mPairPhiMin = 0.f;
  float mPairPhiMax = 1.f * o2::constants::math::TwoPI;
  float mPairRapidityMin = -1e6f;
  float mPairRapidityMax = 1e6f;

  // per-topic histogram managers
  PairKstarHistManager<prefix> mKstarHistManager;
  PairAngularHistManager<prefix> mAngularHistManager;
  PairThreeDHistManager<prefix> mThreeDHistManager;
  PairShHistManager<prefix> mShHistManager;
  PairResonanceHistManager<prefix> mResonanceHistManager;
  PairHelicityHistManager<prefix> mHelicityHistManager;

  // qa
  bool mPairCorrelationQa = false;
  bool mEventMixingQa = false;

  std::unordered_set<int64_t> mParticles1PerEvent;
  std::unordered_set<int64_t> mParticles2PerEvent;
};
} // namespace o2::analysis::femto::pairhistmanager
#endif // PWGCF_FEMTO_CORE_PAIRHISTMANAGER_H_
