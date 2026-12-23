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

/// \file tripletHistManager.h
/// \brief histogram manager for triplet tasks
/// \author Anton Riedel, TU München, anton.riedel@tum.de

#ifndef PWGCF_FEMTO_CORE_TRIPLETHISTMANAGER_H_
#define PWGCF_FEMTO_CORE_TRIPLETHISTMANAGER_H_

#include "PWGCF/Femto/Core/femtoMath.h"
#include "PWGCF/Femto/Core/femtoUtils.h"
#include "PWGCF/Femto/Core/histManager.h"
#include "PWGCF/Femto/Core/modes.h"

#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/Logger.h>

#include <Math/Vector4D.h> // IWYU pragma: keep (do not replace with Math/Vector4Dfwd.h)
#include <Math/Vector4Dfwd.h>

#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <string>
#include <string_view>
#include <unordered_set>
#include <vector>

namespace o2::analysis::femto::triplethistmanager
{
// enum for pair histograms
enum TripletHist {
  // standard 1D
  kQ3,
  kMt,      // average mt of all pairs in the triplet
  kKstar12, // kstar between single particles, always computed
  kKstar13,
  kKstar23,
  // standard 2D
  kPt1VsQ3,
  kPt2VsQ3,
  kPt3VsQ3,
  kM1VsQ3,
  kM2VsQ3,
  kM3VsQ3,
  kQ3VsMt,
  kQ3VsMult,
  kQ3VsCent,
  kKstar12VsMult, // kstar of each pair in the triplet vs multiplicity (multiplicity reweighting of ME)
  kKstar13VsMult,
  kKstar23VsMult,
  // 2D with mass
  // kQ3VsMass1,
  // kQ3VsMass2,
  // kQ3VsMass3,
  // higher dimensions
  kPt1VsPt2VsPt3,
  kQ3VsPt1VsPt2VsPt3,
  kQ3VsMtVsMult,
  kQ3VsMtVsMultVsCent,
  kQ3VsMtVsPt1VsPt2VsPt3VsMult,
  kQ3VsMtVsPt1VsPt2VsPt3VsMultVsCent,
  kQ3VsKstar12VsKstar13VsKstar23VsPt1VsPt2VsPt3,
  // higher dimensions with mass
  // mc
  kTrueQ3VsQ3,
  kTrueMtVsMt,
  kTrueMultVsMult,
  kTrueCentVsCent,
  // mc truth (kMc without kReco), i.e. triplets of generated particles
  kTrueQ3,
  kTrueMt,
  kTrueKstar12,
  kTrueKstar13,
  kTrueKstar23,
  kTruePt1VsTrueQ3,
  kTruePt2VsTrueQ3,
  kTruePt3VsTrueQ3,
  kTrueQ3VsTrueMt,
  kTrueQ3VsTrueMult,
  kTrueQ3VsTrueCent,
  kTrueKstar12VsTrueMult,
  kTrueKstar13VsTrueMult,
  kTrueKstar23VsTrueMult,

  // mixing qa
  kSeNpart1VsNpart2VsNpart3,                                     // unique particles 1,2,3 in each same event
  kMeMixingWindowRaw,                                            // mixing window size
  kMeMixingWindowEffective,                                      // mixing window size, counting event triplets with particle triplets
  kMeNpart1VsNpart2VsNpart3,                                     // unique particles 1,2,3 in each mixed event
  kMeVtz1VsMult1VsCent1VsVtz2VsMult2VsCent2VsVtz3VsMult3VsCent3, // correlation of event properties in each mixing bin (super heavy! use with caution)

  kTripletHistogramLast
};

enum MixingPolicy {
  kVtxMult,
  kVtxCent,
  kVtxMultCent,
  kMixingPolicyLast
};

// Mixing configurables
struct ConfMixing : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("Mixing");
  o2::framework::ConfigurableAxis multBins{"multBins", {o2::framework::VARIABLE_WIDTH, 0.0f, 4.0f, 8.0f, 12.0f, 16.0f, 20.0f, 24.0f, 28.0f, 32.0f, 36.0f, 40.0f, 44.0f, 48.0f, 52.0f, 56.0f, 60.0f, 64.0f, 68.0f, 72.0f, 76.0f, 80.0f, 84.0f, 88.0f, 92.0f, 96.0f, 100.0f, 200.0f}, "Mixing bins - multiplicity"};
  o2::framework::ConfigurableAxis centBins{"centBins", {o2::framework::VARIABLE_WIDTH, 0.0f, 10.0f, 20.0f, 30.0f, 40.0f, 50.0f, 60.0f, 70.0f, 80.0f, 90.0f, 100.0f}, "Mixing bins - centrality"};
  o2::framework::ConfigurableAxis vtxBins{"vtxBins", {o2::framework::VARIABLE_WIDTH, -10.0f, -8.f, -6.f, -4.f, -2.f, 0.f, 2.f, 4.f, 6.f, 8.f, 10.f}, "Mixing bins - z-vertex"};
  o2::framework::Configurable<int> depth{"depth", 5, "Number of events for mixing"};
  o2::framework::Configurable<int> policy{"policy", 0, "Binning policy for mixing (alywas in combination with z-vertex) -> 0: multiplicity, -> 1: centrality, -> 2: both"};
  o2::framework::Configurable<int> eventStride{"eventStride", 1, "Only use every Nth collision as a mixing anchor (1 = use every collision). Reduces mixed-event combinatorics roughly 1/eventStride."};
  o2::framework::Configurable<int> seed{"seed", -1, "Seed to randomize particle 1/2/3 (if they are identical). Set to negative value to deactivate. Set to 0 to generate unique seed in time."};
  o2::framework::Configurable<bool> particle123AreSameSpecies{"particle123AreSameSpecies", false, "Particle 1,2 and 3 are of the same species"};
  o2::framework::Configurable<bool> particle12AreSameSpecies{"particle12AreSameSpecies", false, "Particle 1 and 2 are of the same species"};
  o2::framework::Configurable<bool> enablePairCorrelationQa{"enablePairCorrelationQa", true, "Enable triplet-level correlation QA (same-event + mixed-event)"};
  o2::framework::Configurable<bool> enableEventMixingQa{"enableEventMixingQa", false, "Enable QA of event properties used in event mixing (vtx, multiplicity, centrality)"};
  o2::framework::ConfigurableAxis particleBinning{"particleBinning", {20, -0.5f, 19.5f}, "Binning for particle number correlation in triplets"};
};

struct ConfTripletBinning : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("TripletBinning");
  o2::framework::Configurable<bool> plot1D{"plot1D", true, "Enable 1D histograms"};
  o2::framework::Configurable<bool> plot2D{"plot2D", true, "Enable 2D histograms"};
  o2::framework::Configurable<bool> plotPt1VsPt2VsPt3{"plotPt1VsPt2VsPt3", false, "Enable 3D histogram (Pt1 vs Pt2 vs Pt3)"};
  o2::framework::Configurable<bool> plotQ3VsPt1VsPt2VsPt3{"plotQ3VsPt1VsPt2VsPt3", false, "Enable 4D histogram (Q3 vs Pt1 vs Pt2 vs Pt3)"};
  o2::framework::Configurable<bool> plotQ3VsMtVsMult{"plotQ3VsMtVsMult", false, "Enable 3D histogram (Q3 vs Mt vs Mult)"};
  o2::framework::Configurable<bool> plotQ3VsMtVsMultVsCent{"plotQ3VsMtVsMultVsCent", false, "Enable 4D histogram (Q3 vs Mt vs Mult Vs Cent)"};
  o2::framework::Configurable<bool> plotQ3VsMtVsPt1VsPt2VsPt3VsMult{"plotQ3VsMtVsPt1VsPt2VsPt3VsMult", false, "Enable 6D histogram (Q3 vs Mt Vs Pt1 vs Pt2 vs Pt3 vs Mult)"};
  o2::framework::Configurable<bool> plotQ3VsMtVsPt1VsPt2VsPt3VsMultVsCent{"plotQ3VsMtVsPt1VsPt2VsPt3VsMultVsCent", false, "Enable 7D histogram (Q3 vs Mt Vs Pt1 vs Pt2 vs Pt3 vs Mult vs Cent)"};
  o2::framework::Configurable<bool> plotQ3VsKstar12VsKstar13VsKstar23VsPt1VsPt2VsPt3{"plotQ3VsKstar12VsKstar13VsKstar23VsPt1VsPt2VsPt3", false, "Enable 7D histogram (Q3 vs kstar12 vs kstar13 vs kstar23 vs Pt1 vs Pt2 vs Pt3)"};
  o2::framework::ConfigurableAxis q3{"q3", {{600, 0, 6}}, "q3"};
  o2::framework::ConfigurableAxis kstar{"kstar", {{600, 0, 6}}, "kstar (between pairs of particles)"};
  o2::framework::ConfigurableAxis mt{"mt", {{500, 0.8, 5.8}}, "mt"};
  o2::framework::ConfigurableAxis multiplicity{"multiplicity", {{50, 0, 200}}, "multiplicity"};
  o2::framework::ConfigurableAxis centrality{"centrality", {{10, 0, 100}}, "centrality (mult. percentile)"};
  o2::framework::ConfigurableAxis pt1{"pt1", {{100, 0, 6}}, "Pt binning for particle 1"};
  o2::framework::ConfigurableAxis pt2{"pt2", {{100, 0, 6}}, "Pt binning for particle 2"};
  o2::framework::ConfigurableAxis pt3{"pt3", {{100, 0, 6}}, "Pt binning for particle 3"};
  o2::framework::ConfigurableAxis mass1{"mass1", {{100, 0, 2}}, "Mass binning for particle 1 (if particle has mass getter, otherwise PDG mass)"};
  o2::framework::ConfigurableAxis mass2{"mass2", {{100, 0, 2}}, "Mass binning for particle 2 (if particle has mass getter, otherwise PDG mass)"};
  o2::framework::ConfigurableAxis mass3{"mass3", {{100, 0, 2}}, "Mass binning for particle 3 (if particle has mass getter, otherwise PDG mass)"};
  o2::framework::Configurable<int> transverseMassType{"transverseMassType", static_cast<int>(modes::TransverseMassType::kAveragePdgMass), "Type of transverse mass (0-> Average Pdg Mass, 1-> Reduced Pdg Mass, 2-> Mt from combined 4 vector)"};
};

struct ConfTripletCuts : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("TripletCuts");
  o2::framework::Configurable<float> q3Max{"q3Max", -1, "Maximal Q3 (set to -1 to deactivate)"};
  o2::framework::Configurable<float> q3Min{"q3Min", -1, "Minimal Q3 (set to -1 to deactivate)"};
  o2::framework::Configurable<float> mtMax{"mtMax", -1, "Maximal mt (set to -1 to deactivate)"};
  o2::framework::Configurable<float> mtMin{"mtMin", -1, "Minimal mt (set to -1 to deactivate)"};
  o2::framework::Configurable<float> kstar12Min{"kstar12Min", -1, "Minimal k* between particle 1 and particle 2 (set to -1 to deactivate)"};
  o2::framework::Configurable<float> kstar12Max{"kstar12Max", -1, "Maximal k* between particle 1 and particle 2 (set to -1 to deactivate)"};
  o2::framework::Configurable<float> kstar13Min{"kstar13Min", -1, "Minimal k* between particle 1 and particle 3 (set to -1 to deactivate)"};
  o2::framework::Configurable<float> kstar13Max{"kstar13Max", -1, "Maximal k* between particle 1 and particle 3 (set to -1 to deactivate)"};
  o2::framework::Configurable<float> kstar23Min{"kstar23Min", -1, "Minimal k* between particle 2 and particle 3 (set to -1 to deactivate)"};
  o2::framework::Configurable<float> kstar23Max{"kstar23Max", -1, "Maximal k* between particle 2 and particle 3 (set to -1 to deactivate)"};
  o2::framework::Configurable<bool> mixOnlyCommonAncestor{"mixOnlyCommonAncestor", false, "Require pair to have common ancestor (in the same event)"};
  o2::framework::Configurable<bool> mixOnlyNonCommonAncestor{"mixOnlyNonCommonAncestor", false, "Require pair to have non-common ancestor (in the same event)"};
  o2::framework::Configurable<bool> useMotherAsAncestor{"useMotherAsAncestor", false, "Use the first ancestor (i.e. the direct mother) instead of the partonic mother when requiring (non-)common ancestry"};
  o2::framework::Configurable<int> kinematicVariable{"kinematicVariable", static_cast<int>(modes::KinematicVariable::kQ3), "Type of kinematic variable (2->mT, 3->Q3) reported by the triplet-cleaner kinematic plot"};
};

// the enum gives the correct index in the array
constexpr std::array<histmanager::HistInfo<TripletHist>, kTripletHistogramLast>
  HistTable = {
    {
      // 1D
      {kQ3, o2::framework::HistType::kTH1F, "hQ3", "Q_{3}; Q_{3} (GeV/#it{c}); Entries"},
      {kMt, o2::framework::HistType::kTH1F, "hMt", "transverse mass; m_{T} (GeV/#it{c}^{2}); Entries"},
      {kKstar12, o2::framework::HistType::kTH1F, "hKstar12", "k* between particle 1 and particle 2; k* (GeV/#it{c}); Entries"},
      {kKstar13, o2::framework::HistType::kTH1F, "hKstar13", "k* between particle 1 and particle 3; k* (GeV/#it{c}); Entries"},
      {kKstar23, o2::framework::HistType::kTH1F, "hKstar23", "k* between particle 2 and particle 3; k* (GeV/#it{c}); Entries"},
      // 2D
      {kPt1VsQ3, o2::framework::HistType::kTH2F, "hPt1VsQ3", "p_{T,1} vs Q_{3}; p_{T,1} (GeV/#it{c}); Q_{3} (GeV/#it{c})"},
      {kPt2VsQ3, o2::framework::HistType::kTH2F, "hPt2VsQ3", "p_{T,2} vs Q_{3}; p_{T,2} (GeV/#it{c}); Q_{3} (GeV/#it{c})"},
      {kPt3VsQ3, o2::framework::HistType::kTH2F, "hPt3VsQ3", "p_{T,3} vs Q_{3}; p_{T,3} (GeV/#it{c}); Q_{3} (GeV/#it{c})"},
      {kM1VsQ3, o2::framework::HistType::kTH2F, "hM1VsQ3", "mass_{1} vs Q_{3}; m_{1} (GeV/#it{c}^{2}); Q_{3} (GeV/#it{c})"},
      {kM2VsQ3, o2::framework::HistType::kTH2F, "hM2VsQ3", "mass_{2} vs Q_{3}; m_{2} (GeV/#it{c}^{2}); Q_{3} (GeV/#it{c})"},
      {kM3VsQ3, o2::framework::HistType::kTH2F, "hM3VsQ3", "mass_{3} vs Q_{3}; m_{3} (GeV/#it{c}^{2}); Q_{3} (GeV/#it{c})"},
      {kQ3VsMt, o2::framework::HistType::kTH2F, "hQ3VsMt", "Q_{3} vs m_{T}; Q_{3} (GeV/#it{c}); m_{T} (GeV/#it{c}^{2})"},
      {kQ3VsMult, o2::framework::HistType::kTH2F, "hQ3VsMult", "Q_{3} vs Multiplicity; Q_{3} (GeV/#it{c}); Multiplicity"},
      {kQ3VsCent, o2::framework::HistType::kTH2F, "hQ3VsCent", "Q_{3} vs Centrality; Q_{3} (GeV/#it{c}); Centrality"},
      {kKstar12VsMult, o2::framework::HistType::kTH2F, "hKstar12VsMult", "k*_{12} vs Multiplicity; k*_{12} (GeV/#it{c}); Multiplicity"},
      {kKstar13VsMult, o2::framework::HistType::kTH2F, "hKstar13VsMult", "k*_{13} vs Multiplicity; k*_{13} (GeV/#it{c}); Multiplicity"},
      {kKstar23VsMult, o2::framework::HistType::kTH2F, "hKstar23VsMult", "k*_{23} vs Multiplicity; k*_{23} (GeV/#it{c}); Multiplicity"},
      // n-D
      {kPt1VsPt2VsPt3, o2::framework::HistType::kCompactTHnSparseF, "hPt1VsPt2VsPt3", "p_{T,1} vs p_{T,2} vs p_{T,3}; p_{T,1} (GeV/#it{c});p_{T,2} (GeV/#it{c});p_{T,3} (GeV/#it{c});"},
      {kQ3VsPt1VsPt2VsPt3, o2::framework::HistType::kCompactTHnSparseF, "hQ3VsPt1VsPt2VsPt3", "Q_{3} vs p_{T,1} vs p_{T,2} vs p_{T,3}; Q_{3} (GeV/#it{c}); p_{T,1} (GeV/#it{c}); p_{T,2} (GeV/#it{c}); p_{T,3} (GeV/#it{c});"},
      {kQ3VsMtVsMult, o2::framework::HistType::kCompactTHnSparseF, "hQ3VsMtVsMult", "Q_{3} vs m_{T} vs multiplicity; Q_{3} (GeV/#it{c}); m_{T} (GeV/#it{c}^{2}); Multiplicity;"},
      {kQ3VsMtVsMultVsCent, o2::framework::HistType::kCompactTHnSparseF, "hQ3VsMtVsMultVsCent", "Q_{3} vs m_{T} vs multiplicity vs centrality; Q_{3} (GeV/#it{c}); m_{T} (GeV/#it{c}^{2}); Multiplicity; Centrality (%);"},
      // n-D with mass
      {kQ3VsMtVsPt1VsPt2VsPt3VsMult, o2::framework::HistType::kCompactTHnSparseF, "hQ3VsMtVsPt1VsPt2VsPt3VsMult", "Q_{3} vs m_{T} vs p_{T,1} vs p_{T,2} vs p_{T,3} vs multiplicity; Q_{3} (GeV/#it{c}); m_{T} (GeV/#it{c}^{2}); p_{T,1} (GeV/#it{c}) ; p_{T,2} (GeV/#it{c}); p_{T,3} (GeV/#it{c}); Multiplicity;"},
      {kQ3VsMtVsPt1VsPt2VsPt3VsMultVsCent, o2::framework::HistType::kCompactTHnSparseF, "hQ3VsMtVsPt1VsPt2VsPt3VsMultVsCent", "Q_{3} vs m_{T} vs p_{T,1} vs p_{T,2} vs p_{T,3} vs multiplicity vs centrality; Q_{3} (GeV/#it{c}); m_{T} (GeV/#it{c}^{2}); p_{T,1} (GeV/#it{c}) ; p_{T,2} (GeV/#it{c}); p_{T,3} (GeV/#it{c}); Multiplicity; Centrality (%);"},
      {kQ3VsKstar12VsKstar13VsKstar23VsPt1VsPt2VsPt3, o2::framework::HistType::kCompactTHnSparseF, "hQ3VsKstar12VsKstar13VsKstar23VsPt1VsPt2VsPt3", "Q_{3} vs k*_{12} vs k*_{13} vs k*_{23} vs p_{T,1} vs p_{T,2} vs p_{T,3}; Q_{3} (GeV/#it{c}); k*_{12} (GeV/#it{c}); k*_{13} (GeV/#it{c}); k*_{23} (GeV/#it{c}); p_{T,1} (GeV/#it{c}); p_{T,2} (GeV/#it{c}); p_{T,3} (GeV/#it{c});"},
      {kTrueQ3VsQ3, o2::framework::HistType::kTH2F, "hTrueQ3VsQ3", "Q_{3,True} vs Q_{3}; Q_{3,true} (GeV/#it{c});  Q_{3} (GeV/#it{c})"},
      {kTrueMtVsMt, o2::framework::HistType::kTH2F, "hTrueMtVsMt", "m_{T,True} vs m_{T}; m_{T,True} (GeV/#it{c}^{2}); m_{T} (GeV/#it{c}^{2})"},
      {kTrueMultVsMult, o2::framework::HistType::kTH2F, "hTrueMultVsMult", "Multiplicity_{True} vs Multiplicity; Multiplicity_{True} ;  Multiplicity"},
      {kTrueCentVsCent, o2::framework::HistType::kTH2F, "hTrueCentVsCent", "Centrality_{True} vs Centrality; Centrality_{True} (%); Centrality (%)"},
      // mc truth
      {kTrueQ3, o2::framework::HistType::kTH1F, "hTrueQ3", "Q_{3,True}; Q_{3,True} (GeV/#it{c}); Entries"},
      {kTrueMt, o2::framework::HistType::kTH1F, "hTrueMt", "true transverse mass; m_{T,True} (GeV/#it{c}^{2}); Entries"},
      {kTrueKstar12, o2::framework::HistType::kTH1F, "hTrueKstar12", "true k* between particle 1 and particle 2; k*_{True} (GeV/#it{c}); Entries"},
      {kTrueKstar13, o2::framework::HistType::kTH1F, "hTrueKstar13", "true k* between particle 1 and particle 3; k*_{True} (GeV/#it{c}); Entries"},
      {kTrueKstar23, o2::framework::HistType::kTH1F, "hTrueKstar23", "true k* between particle 2 and particle 3; k*_{True} (GeV/#it{c}); Entries"},
      {kTruePt1VsTrueQ3, o2::framework::HistType::kTH2F, "hTruePt1VsTrueQ3", "p_{T,1,True} vs Q_{3,True}; p_{T,1,True} (GeV/#it{c}); Q_{3,True} (GeV/#it{c})"},
      {kTruePt2VsTrueQ3, o2::framework::HistType::kTH2F, "hTruePt2VsTrueQ3", "p_{T,2,True} vs Q_{3,True}; p_{T,2,True} (GeV/#it{c}); Q_{3,True} (GeV/#it{c})"},
      {kTruePt3VsTrueQ3, o2::framework::HistType::kTH2F, "hTruePt3VsTrueQ3", "p_{T,3,True} vs Q_{3,True}; p_{T,3,True} (GeV/#it{c}); Q_{3,True} (GeV/#it{c})"},
      {kTrueQ3VsTrueMt, o2::framework::HistType::kTH2F, "hTrueQ3VsTrueMt", "Q_{3,True} vs m_{T,True}; Q_{3,True} (GeV/#it{c}); m_{T,True} (GeV/#it{c}^{2})"},
      {kTrueQ3VsTrueMult, o2::framework::HistType::kTH2F, "hTrueQ3VsTrueMult", "Q_{3,True} vs Multiplicity_{True}; Q_{3,True} (GeV/#it{c}); Multiplicity_{True}"},
      {kTrueQ3VsTrueCent, o2::framework::HistType::kTH2F, "hTrueQ3VsTrueCent", "Q_{3,True} vs Centrality_{True}; Q_{3,True} (GeV/#it{c}); Centrality_{True} (%)"},
      {kTrueKstar12VsTrueMult, o2::framework::HistType::kTH2F, "hTrueKstar12VsTrueMult", "k*_{12,True} vs Multiplicity_{True}; k*_{12,True} (GeV/#it{c}); Multiplicity_{True}"},
      {kTrueKstar13VsTrueMult, o2::framework::HistType::kTH2F, "hTrueKstar13VsTrueMult", "k*_{13,True} vs Multiplicity_{True}; k*_{13,True} (GeV/#it{c}); Multiplicity_{True}"},
      {kTrueKstar23VsTrueMult, o2::framework::HistType::kTH2F, "hTrueKstar23VsTrueMult", "k*_{23,True} vs Multiplicity_{True}; k*_{23,True} (GeV/#it{c}); Multiplicity_{True}"},
      // mixing qa
      {kSeNpart1VsNpart2VsNpart3, o2::framework::HistType::kCompactTHnSparseF, "hSeNpart1VsNpart2VsNpart3", "# unique particle 1 vs # unique particle 2 vs # unique particle 3 in each same event; # particle 1; # particle 2; # particle 3;"},
      {kMeMixingWindowRaw, o2::framework::HistType::kTH1F, "hMeMixingWindowRaw", "Raw Mixing Window; Raw Mixing Window; Entries"},
      {kMeMixingWindowEffective, o2::framework::HistType::kTH1F, "hMeMixingWindowEffective", "Effective Mixing Window; Effective Mixing Window; Entries"},
      {kMeNpart1VsNpart2VsNpart3, o2::framework::HistType::kCompactTHnSparseF, "hMeNpart1VsNpart2VsNpart3", "# unique particle 1 vs # unique particle 2 vs # unique particle 3 in each mixing bin; # particle 1; # particle 2; # particle 3;"},
      {kMeVtz1VsMult1VsCent1VsVtz2VsMult2VsCent2VsVtz3VsMult3VsCent3, o2::framework::HistType::kCompactTHnSparseF, "hVtz1VsMult1VsCent1VsVtz2VsMult2VsCent2VsVtz3VsMult3VsCent3", "Mixing bins; V_{z,1} (cm); mult_{1}; cent_{1} (%); V_{z,2} (cm); mult_{2}; cent_{2} (%); V_{z,3} (cm); mult_{3}; cent_{3} (%);"},
    }};

// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define TRIPLET_HIST_ANALYSIS_MAP(conf, confMixing)                                                                                           \
  {kQ3, {(conf).q3}},                                                                                                                         \
    {kMt, {(conf).mt}},                                                                                                                       \
    {kKstar12, {(conf).kstar}},                                                                                                               \
    {kKstar13, {(conf).kstar}},                                                                                                               \
    {kKstar23, {(conf).kstar}},                                                                                                               \
    {kPt1VsQ3, {(conf).pt1, (conf).q3}},                                                                                                      \
    {kPt2VsQ3, {(conf).pt2, (conf).q3}},                                                                                                      \
    {kPt3VsQ3, {(conf).pt3, (conf).q3}},                                                                                                      \
    {kM1VsQ3, {(conf).mass1, (conf).q3}},                                                                                                     \
    {kM2VsQ3, {(conf).mass2, (conf).q3}},                                                                                                     \
    {kM3VsQ3, {(conf).mass3, (conf).q3}},                                                                                                     \
    {kQ3VsMt, {(conf).q3, (conf).mt}},                                                                                                        \
    {kQ3VsMult, {(conf).q3, (conf).multiplicity}},                                                                                            \
    {kQ3VsCent, {(conf).q3, (conf).centrality}},                                                                                              \
    {kKstar12VsMult, {(conf).kstar, (conf).multiplicity}},                                                                                    \
    {kKstar13VsMult, {(conf).kstar, (conf).multiplicity}},                                                                                    \
    {kKstar23VsMult, {(conf).kstar, (conf).multiplicity}},                                                                                    \
    {kPt1VsPt2VsPt3, {(conf).pt1, (conf).pt2, (conf).pt3}},                                                                                   \
    {kQ3VsPt1VsPt2VsPt3, {(conf).q3, (conf).pt1, (conf).pt2, (conf).pt3}},                                                                    \
    {kQ3VsMtVsMult, {(conf).q3, (conf).mt, (conf).multiplicity}},                                                                             \
    {kQ3VsMtVsMultVsCent, {(conf).q3, (conf).mt, (conf).multiplicity, (conf).centrality}},                                                    \
    {kQ3VsMtVsPt1VsPt2VsPt3VsMult, {(conf).q3, (conf).mt, (conf).pt1, (conf).pt2, (conf).pt3, (conf).multiplicity}},                          \
    {kQ3VsMtVsPt1VsPt2VsPt3VsMultVsCent, {(conf).q3, (conf).mt, (conf).pt1, (conf).pt2, (conf).pt3, (conf).multiplicity, (conf).centrality}}, \
    {kQ3VsKstar12VsKstar13VsKstar23VsPt1VsPt2VsPt3, {(conf).q3, (conf).kstar, (conf).kstar, (conf).kstar, (conf).pt1, (conf).pt2, (conf).pt3}},

// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define TRIPLET_HIST_MIXING_QA_MAP(confMixing)                                                                               \
  {kSeNpart1VsNpart2VsNpart3, {(confMixing).particleBinning, (confMixing).particleBinning, (confMixing).particleBinning}},   \
    {kMeMixingWindowRaw, {(confMixing).particleBinning}},                                                                    \
    {kMeMixingWindowEffective, {(confMixing).particleBinning}},                                                              \
    {kMeNpart1VsNpart2VsNpart3, {(confMixing).particleBinning, (confMixing).particleBinning, (confMixing).particleBinning}}, \
    {kMeVtz1VsMult1VsCent1VsVtz2VsMult2VsCent2VsVtz3VsMult3VsCent3, {(confMixing).vtxBins, (confMixing).multBins, (confMixing).centBins, (confMixing).vtxBins, (confMixing).multBins, (confMixing).centBins, (confMixing).vtxBins, (confMixing).multBins, (confMixing).centBins}},

// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define TRIPLET_HIST_MC_TRUTH_MAP(conf)                            \
  {kTrueQ3, {(conf).q3}},                                          \
    {kTrueMt, {(conf).mt}},                                        \
    {kTrueKstar12, {(conf).kstar}},                                \
    {kTrueKstar13, {(conf).kstar}},                                \
    {kTrueKstar23, {(conf).kstar}},                                \
    {kTruePt1VsTrueQ3, {(conf).pt1, (conf).q3}},                   \
    {kTruePt2VsTrueQ3, {(conf).pt2, (conf).q3}},                   \
    {kTruePt3VsTrueQ3, {(conf).pt3, (conf).q3}},                   \
    {kTrueQ3VsTrueMt, {(conf).q3, (conf).mt}},                     \
    {kTrueQ3VsTrueMult, {(conf).q3, (conf).multiplicity}},         \
    {kTrueQ3VsTrueCent, {(conf).q3, (conf).centrality}},           \
    {kTrueKstar12VsTrueMult, {(conf).kstar, (conf).multiplicity}}, \
    {kTrueKstar13VsTrueMult, {(conf).kstar, (conf).multiplicity}}, \
    {kTrueKstar23VsTrueMult, {(conf).kstar, (conf).multiplicity}},

// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define TRIPLET_HIST_MC_MAP(conf)                                  \
  {kTrueQ3VsQ3, {(conf).q3, (conf).q3}},                           \
    {kTrueMtVsMt, {(conf).mt, (conf).mt}},                         \
    {kTrueMultVsMult, {(conf).multiplicity, (conf).multiplicity}}, \
    {kTrueCentVsCent, {(conf).centrality, (conf).centrality}},

template <typename T1, typename T2>
auto makeTripletHistSpecMap(T1 const& confPairBinning, T2 const& confMixing)
{
  return std::map<TripletHist, std::vector<o2::framework::AxisSpec>>{
    TRIPLET_HIST_ANALYSIS_MAP(confPairBinning, confMixing)
      TRIPLET_HIST_MIXING_QA_MAP(confMixing)};
};

template <typename T1, typename T2>
auto makeTripletMcHistSpecMap(T1 const& confPairBinning, T2 const& confMixing)
{
  return std::map<TripletHist, std::vector<o2::framework::AxisSpec>>{
    TRIPLET_HIST_ANALYSIS_MAP(confPairBinning, confMixing)
      TRIPLET_HIST_MIXING_QA_MAP(confMixing)
        TRIPLET_HIST_MC_MAP(confPairBinning)};
};

/// triplets of generated particles only (kMc without kReco)
template <typename T1, typename T2>
auto makeTripletMcTruthHistSpecMap(T1 const& confPairBinning, T2 const& confMixing)
{
  return std::map<TripletHist, std::vector<o2::framework::AxisSpec>>{
    TRIPLET_HIST_MC_TRUTH_MAP(confPairBinning)
      TRIPLET_HIST_MIXING_QA_MAP(confMixing)};
};

#undef TRIPLET_HIST_ANALYSIS_MAP
#undef TRIPLET_HIST_MIXING_QA_MAP
#undef TRIPLET_HIST_MC_MAP
#undef TRIPLET_HIST_MC_TRUTH_MAP

inline constexpr char PrefixTrackTrackTrackSe[] = "TrackTrackTrack/SE/";
inline constexpr char PrefixTrackTrackTrackMe[] = "TrackTrackTrack/ME/";

inline constexpr char PrefixTrackTrackLambdaSe[] = "TrackTrackLambda/SE/";
inline constexpr char PrefixTrackTrackLambdaMe[] = "TrackTrackLambda/ME/";

inline constexpr char PrefixMcParticleMcParticleMcParticleSe[] = "McParticleMcParticleMcParticle/SE/";
inline constexpr char PrefixMcParticleMcParticleMcParticleMe[] = "McParticleMcParticleMcParticle/ME/";

inline constexpr char PrefixTrackTrackCascadeSe[] = "TrackTrackCascade/SE/";
inline constexpr char PrefixTrackTrackCascadeMe[] = "TrackTrackCascade/ME/";

inline constexpr char PrefixTrackTrackSigma0Se[] = "TrackTrackSigma0/SE/";
inline constexpr char PrefixTrackTrackSigma0Me[] = "TrackTrackSigma0/ME/";

constexpr std::string_view AnalysisDir = "Analysis/";
constexpr std::string_view QaDir = "QA/";
constexpr std::string_view McDir = "MC/";

template <auto& prefix,
          modes::Particle particleType1,
          modes::Particle particleType2,
          modes::Particle particleType3>
class TripletHistManager
{
 public:
  TripletHistManager() = default;
  ~TripletHistManager() = default;

  template <modes::Mode mode, typename T1, typename T2, typename T3>
  void init(o2::framework::HistogramRegistry* registry,
            std::map<TripletHist, std::vector<o2::framework::AxisSpec>> const& Specs,
            T1 const& ConfTripletBinning,
            T2 const& ConfTripletCuts,
            T3 const& ConfMixing)
  {
    mHistogramRegistry = registry;

    // flags for histograms
    mPlot1d = ConfTripletBinning.plot1D.value;
    mPlot2d = ConfTripletBinning.plot2D.value;

    // transverse mass type
    mMtType = static_cast<modes::TransverseMassType>(ConfTripletBinning.transverseMassType.value);

    // values for cuts
    mQ3Min = ConfTripletCuts.q3Min.value;
    mQ3Max = ConfTripletCuts.q3Max.value;
    mMtMin = ConfTripletCuts.mtMin.value;
    mMtMax = ConfTripletCuts.mtMax.value;
    mKstar12Min = ConfTripletCuts.kstar12Min.value;
    mKstar12Max = ConfTripletCuts.kstar12Max.value;
    mKstar13Min = ConfTripletCuts.kstar13Min.value;
    mKstar13Max = ConfTripletCuts.kstar13Max.value;
    mKstar23Min = ConfTripletCuts.kstar23Min.value;
    mKstar23Max = ConfTripletCuts.kstar23Max.value;

    mPlotPt1VsPt2VsPt3 = ConfTripletBinning.plotPt1VsPt2VsPt3.value;
    mPlotQ3VsPt1VsPt2VsPt3 = ConfTripletBinning.plotQ3VsPt1VsPt2VsPt3.value;
    mPlotQ3VsMtVsMult = ConfTripletBinning.plotQ3VsMtVsMult.value;
    mPlotQ3VsMtVsMultVsCent = ConfTripletBinning.plotQ3VsMtVsMultVsCent.value;
    mPlotQ3VsMtVsPt1VsPt2VsPt3VsMult = ConfTripletBinning.plotQ3VsMtVsPt1VsPt2VsPt3VsMult.value;
    mPlotQ3VsMtVsPt1VsPt2VsPt3VsMultVsCent = ConfTripletBinning.plotQ3VsMtVsPt1VsPt2VsPt3VsMultVsCent.value;
    mPlotQ3VsKstar12VsKstar13VsKstar23VsPt1VsPt2VsPt3 = ConfTripletBinning.plotQ3VsKstar12VsKstar13VsKstar23VsPt1VsPt2VsPt3.value;

    mPairCorrelationQa = ConfMixing.enablePairCorrelationQa.value;
    mEventMixingQa = ConfMixing.enableEventMixingQa.value;

    if constexpr (isFlagSet(mode, modes::Mode::kReco)) {
      initAnalysis(Specs);
    }

    if constexpr (isFlagSet(mode, modes::Mode::kReco) && isFlagSet(mode, modes::Mode::kMc)) {
      initMc(Specs);
    }
    if constexpr (isFlagSet(mode, modes::Mode::kMc) && !isFlagSet(mode, modes::Mode::kReco)) {
      initMcTruth(Specs);
    }
    if constexpr (isFlagSet(mode, modes::Mode::kSe)) {
      initSeMixingQa(Specs);
    }
    if constexpr (isFlagSet(mode, modes::Mode::kMe)) {
      initMeMixingQa(Specs);
    }
  }

  void setMass(int PdgParticle1, int PdgParticle2, int PdgParticle3)
  {
    mPdgMass1 = utils::getPdgMass(PdgParticle1);
    mPdgMass2 = utils::getPdgMass(PdgParticle2);
    mPdgMass3 = utils::getPdgMass(PdgParticle3);
  }
  void setCharge(int chargeAbsParticle1, int chargeAbsParticle2, int chargeAbsParticle3)
  {
    // the pt stored is actually as pt/z for tracks, so in case of particles with z > 1, we have to rescale the pt (this is so far only for He3 the case)
    mAbsCharge1 = std::abs(chargeAbsParticle1);
    mAbsCharge2 = std::abs(chargeAbsParticle2);
    mAbsCharge3 = std::abs(chargeAbsParticle3);
  }

  template <typename T1, typename T2, typename T3>
  void setTriplet(const T1& particle1, const T2& particle2, const T3& particle3)
  {
    // pt in track table is calculated from 1/signedPt from the original track table
    // in case of He with Z=2, we have to rescale the pt with the absolute charge
    mParticle1 = ROOT::Math::PtEtaPhiMVector(mAbsCharge1 * particle1.pt(), particle1.eta(), particle1.phi(), mPdgMass1);
    mParticle2 = ROOT::Math::PtEtaPhiMVector(mAbsCharge2 * particle2.pt(), particle2.eta(), particle2.phi(), mPdgMass2);
    mParticle3 = ROOT::Math::PtEtaPhiMVector(mAbsCharge3 * particle3.pt(), particle3.eta(), particle3.phi(), mPdgMass3);

    // set mT
    mMt = getMt(mParticle1, mParticle2, mParticle3);
    // set Q3
    mQ3 = femtomath::getQ3(mParticle1, mParticle2, mParticle3);

    mKstar12 = femtomath::getKstar(mParticle1, mParticle2);
    mKstar13 = femtomath::getKstar(mParticle1, mParticle3);
    mKstar23 = femtomath::getKstar(mParticle2, mParticle3);

    // if one of the particles has a mass getter, we cache the value for the filling later
    if constexpr (utils::HasMass<T1>) {
      mMass1 = particle1.mass();
    }
    if constexpr (utils::HasMass<T2>) {
      mMass2 = particle2.mass();
    }
    if constexpr (utils::HasMass<T3>) {
      mMass3 = particle3.mass();
    }
  }

  template <typename T1, typename T2, typename T3, typename T4>
  void setTriplet(T1 const& particle1, T2 const& particle2, T3 const& particle3, T4 const& col)
  {
    setTriplet(particle1, particle2, particle3);
    mMult = col.mult();
    mCent = col.cent();
  }

  template <typename T1, typename T2, typename T3, typename T4>
  void setTriplet(T1 const& particle1, T2 const& particle2, T3 const& particle3, T4 const& col1, T4 const& col2, T4 const& col3)
  {
    setTriplet(particle1, particle2, particle3);
    mMult = (col1.mult() + col2.mult() + col3.mult()) / 3.f; // if mixing with multiplicity, should be in the same mixing bin
    mCent = (col1.cent() + col2.cent() + col3.cent()) / 3.f; // if mixing with centrality, should be in the same mixing bin
  }

  // pure mc-truth triplet: the particles ARE the truth, there is no reco counterpart.
  // The mass is always the PDG mass here, and the pt needs no charge rescaling,
  // since generated particles store the true pt.
  template <typename T1, typename T2, typename T3>
  void setTripletMcTruth(T1 const& particle1, T2 const& particle2, T3 const& particle3)
  {
    mTrueParticle1 = ROOT::Math::PtEtaPhiMVector(particle1.pt(), particle1.eta(), particle1.phi(), mPdgMass1);
    mTrueParticle2 = ROOT::Math::PtEtaPhiMVector(particle2.pt(), particle2.eta(), particle2.phi(), mPdgMass2);
    mTrueParticle3 = ROOT::Math::PtEtaPhiMVector(particle3.pt(), particle3.eta(), particle3.phi(), mPdgMass3);

    mTrueMt = getMt(mTrueParticle1, mTrueParticle2, mTrueParticle3);
    mTrueQ3 = femtomath::getQ3(mTrueParticle1, mTrueParticle2, mTrueParticle3);

    // in the pure mc-truth path there is no reco counterpart, so the generated values are also
    // stored in the reco members; they are used by getKinematic(), i.e. by the kinematic histograms
    // of the triplet cleaner and of the close triplet rejection
    mMt = mTrueMt;
    mQ3 = mTrueQ3;

    mTrueKstar12 = femtomath::getKstar(mTrueParticle1, mTrueParticle2);
    mTrueKstar13 = femtomath::getKstar(mTrueParticle1, mTrueParticle3);
    mTrueKstar23 = femtomath::getKstar(mTrueParticle2, mTrueParticle3);
    mKstar12 = mTrueKstar12;
    mKstar13 = mTrueKstar13;
    mKstar23 = mTrueKstar23;
  }

  // same event: one (truth) collision for true mult/cent
  template <typename T1, typename T2, typename T3, typename T4>
  void setTripletMcTruth(T1 const& particle1, T2 const& particle2, T3 const& particle3, T4 const& col)
  {
    setTripletMcTruth(particle1, particle2, particle3);
    mTrueMult = col.mult();
    mTrueCent = col.cent();
  }

  // mixed event: three (truth) collisions, averaged mult/cent (same convention as setTriplet)
  template <typename T1, typename T2, typename T3, typename T4>
  void setTripletMcTruth(T1 const& particle1, T2 const& particle2, T3 const& particle3, T4 const& col1, T4 const& col2, T4 const& col3)
  {
    setTripletMcTruth(particle1, particle2, particle3);
    mTrueMult = (col1.mult() + col2.mult() + col3.mult()) / 3.f;
    mTrueCent = (col1.cent() + col2.cent() + col3.cent()) / 3.f;
  }

  template <typename T1, typename T2, typename T3, typename T4>
  void setTripletMc(T1 const& particle1, T2 const& particle2, T3 const& particle3, const T4& /*mcParticles*/)
  {
    if (!particle1.has_fMcParticle() || !particle2.has_fMcParticle() || !particle3.has_fMcParticle()) {
      mHasMcTriplet = false;
      return;
    }
    mHasMcTriplet = true;

    auto mcParticle1 = particle1.template fMcParticle_as<T4>();
    auto mcParticle2 = particle2.template fMcParticle_as<T4>();
    auto mcParticle3 = particle3.template fMcParticle_as<T4>();

    mTrueParticle1 = ROOT::Math::PtEtaPhiMVector(mcParticle1.pt(), mcParticle1.eta(), mcParticle1.phi(), mPdgMass1);
    mTrueParticle2 = ROOT::Math::PtEtaPhiMVector(mcParticle2.pt(), mcParticle2.eta(), mcParticle2.phi(), mPdgMass2);
    mTrueParticle3 = ROOT::Math::PtEtaPhiMVector(mcParticle3.pt(), mcParticle3.eta(), mcParticle3.phi(), mPdgMass3);

    // set true mT
    mTrueMt = getMt(mTrueParticle1, mTrueParticle2, mTrueParticle3);
    // set true Q3
    mTrueQ3 = femtomath::getQ3(mTrueParticle1, mTrueParticle2, mTrueParticle3);
  }

  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename T6>
  void setTripletMc(T1 const& particle1, T2 const& particle2, T3 const& particle3, T4 const& mcParticles, T5 const& col, const T6& /*mcCols*/)
  {
    setTriplet(particle1, particle2, particle3, col);
    setTripletMc(particle1, particle2, particle3, mcParticles);
    if (!col.has_fMcCol()) {
      mHasMcCol = false;
      return;
    }
    mHasMcCol = true;
    auto mcCol = col.template fMcCol_as<T6>();
    mTrueMult = mcCol.mult();
    mTrueCent = mcCol.cent();
  }

  template <typename T1, typename T2, typename T3, typename T4, typename T5, typename T6>
  void setTripletMc(T1 const& particle1, T2 const& particle2, T3 const& particle3, T4 const& mcParticles, T5 const& col1, T5 const& col2, T5 const& col3, const T6& /*mcCols*/)
  {
    setTriplet(particle1, particle2, particle3, col1, col2, col3);
    setTripletMc(particle1, particle2, particle3, mcParticles);
    if (!col1.has_fMcCol() || !col2.has_fMcCol() || !col3.has_fMcCol()) {
      mHasMcCol = false;
      return;
    }
    mHasMcCol = true;
    auto mcCol1 = col1.template fMcCol_as<T6>();
    auto mcCol2 = col2.template fMcCol_as<T6>();
    auto mcCol3 = col3.template fMcCol_as<T6>();
    mTrueMult = (mcCol1.mult() + mcCol2.mult() + mcCol3.mult()) / 3.f;
    mTrueCent = (mcCol1.cent() + mcCol2.cent() + mcCol3.cent()) / 3.f;
  }

  /// triplet cuts on the mc-truth values, for the pure mc-truth path (kMc without kReco),
  /// where the reco values are never set
  bool checkTripletCutsMcTruth() const
  {
    return (!(mQ3Min > 0.f) || mTrueQ3 > mQ3Min) &&
           (!(mQ3Max > 0.f) || mTrueQ3 < mQ3Max) &&
           (!(mMtMin > 0.f) || mTrueMt > mMtMin) &&
           (!(mMtMax > 0.f) || mTrueMt < mMtMax) &&
           (!(mKstar12Min > 0.f) || mTrueKstar12 > mKstar12Min) &&
           (!(mKstar12Max > 0.f) || mTrueKstar12 < mKstar12Max) &&
           (!(mKstar13Min > 0.f) || mTrueKstar13 > mKstar13Min) &&
           (!(mKstar13Max > 0.f) || mTrueKstar13 < mKstar13Max) &&
           (!(mKstar23Min > 0.f) || mTrueKstar23 > mKstar23Min) &&
           (!(mKstar23Max > 0.f) || mTrueKstar23 < mKstar23Max);
  }

  bool checkTripletCuts() const
  {
    return (!(mQ3Min > 0.f) || mQ3 > mQ3Min) &&
           (!(mQ3Max > 0.f) || mQ3 < mQ3Max) &&
           (!(mMtMin > 0.f) || mMt > mMtMin) &&
           (!(mMtMax > 0.f) || mMt < mMtMax) &&
           (!(mKstar12Min > 0.f) || mKstar12 > mKstar12Min) &&
           (!(mKstar12Max > 0.f) || mKstar12 < mKstar12Max) &&
           (!(mKstar13Min > 0.f) || mKstar13 > mKstar13Min) &&
           (!(mKstar13Max > 0.f) || mKstar13 < mKstar13Max) &&
           (!(mKstar23Min > 0.f) || mKstar23 > mKstar23Min) &&
           (!(mKstar23Max > 0.f) || mKstar23 < mKstar23Max);
  }

  template <modes::Mode mode>
  void fill()
  {
    // track the closest (minimum) Q3 among accepted triplets this event -- used by the dN/deta
    // trigger (see dndetaBuilder.h) to tag its per-track entries with the triggering kinematic,
    // independent of which mode (data/mc/mc-truth) accepted this particular triplet
    if (mMinimumAcceptedQ3 < 0.f || mQ3 < mMinimumAcceptedQ3) {
      mMinimumAcceptedQ3 = mQ3;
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

  /// minimum Q3 among triplets accepted since the last resetTrackedParticlesPerEvent() call, or -1
  /// if no triplet was accepted this event -- used by the dN/deta trigger (see dndetaBuilder.h)
  [[nodiscard]] float getMinimumAcceptedQ3() const { return mMinimumAcceptedQ3; }

  // kinematicVariable is supplied by the caller (CPR/triplet cleaner), each of which carries its
  // own Configurable for it -- this manager has no opinion of its own on which variable to report.
  // kstar has no single value for a triplet, so kKstar reports the average of the three pair kstars.
  float getKinematic(modes::KinematicVariable kinematicVariable) const
  {
    switch (kinematicVariable) {
      case modes::KinematicVariable::kKstar:
        return (mKstar12 + mKstar13 + mKstar23) / 3.f;
        break;
      case modes::KinematicVariable::kMt:
        return mMt;
        break;
      case modes::KinematicVariable::kQ3:
        return mQ3;
        break;
      default:
        LOG(fatal) << "Invalid kinematic Variable, breaking...";
    }
    return mQ3;
  }

  template <typename T1, typename T2, typename T3>
  void trackParticlesPerEvent(T1 const& particle1, T2 const& particle2, T3 const& particle3)
  {
    if (!mPairCorrelationQa) {
      return;
    }
    mParticles1PerEvent.insert(particle1.globalIndex());
    mParticles2PerEvent.insert(particle2.globalIndex());
    mParticles3PerEvent.insert(particle3.globalIndex());
  }

  template <typename T1, typename T2, typename T3>
  void fillMixingQaMe(T1 const& col1, T2 const& col2, T3 const& col3)
  {
    if (mEventMixingQa) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kMeVtz1VsMult1VsCent1VsVtz2VsMult2VsCent2VsVtz3VsMult3VsCent3, HistTable)),
                               col1.posZ(), col1.mult(), col1.cent(),
                               col2.posZ(), col2.mult(), col2.cent(),
                               col3.posZ(), col3.mult(), col3.cent());
    }
  }

  void resetTrackedParticlesPerEvent()
  {
    mParticles1PerEvent.clear();
    mParticles1PerEvent.reserve(100);
    mParticles2PerEvent.clear();
    mParticles2PerEvent.reserve(100);
    mParticles3PerEvent.clear();
    mParticles3PerEvent.reserve(100);
    mMinimumAcceptedQ3 = -1.f;
  }

  void fillMixingQaSe()
  {
    if (mPairCorrelationQa) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kSeNpart1VsNpart2VsNpart3, HistTable)), mParticles1PerEvent.size(), mParticles2PerEvent.size(), mParticles3PerEvent.size());
    }
  }

  void fillMixingQaMePerEvent()
  {
    if (mPairCorrelationQa) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kMeNpart1VsNpart2VsNpart3, HistTable)), mParticles1PerEvent.size(), mParticles2PerEvent.size(), mParticles3PerEvent.size());
    }
  }

  void fillMixingQaMePerMixingBin(int windowSizeRaw, int windowSizeEffective)
  {
    if (mPairCorrelationQa) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kMeMixingWindowRaw, HistTable)), windowSizeRaw);
      mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kMeMixingWindowEffective, HistTable)), windowSizeEffective);
    }
  }

 private:
  void initAnalysis(std::map<TripletHist, std::vector<o2::framework::AxisSpec>> const& Specs)
  {
    std::string analysisDir = std::string(prefix) + std::string(AnalysisDir);
    if (mPlot1d) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kQ3, HistTable), getHistDesc(kQ3, HistTable), getHistType(kQ3, HistTable), {Specs.at(kQ3)});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kMt, HistTable), getHistDesc(kMt, HistTable), getHistType(kMt, HistTable), {Specs.at(kMt)});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstar12, HistTable), getHistDesc(kKstar12, HistTable), getHistType(kKstar12, HistTable), {Specs.at(kKstar12)});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstar13, HistTable), getHistDesc(kKstar13, HistTable), getHistType(kKstar13, HistTable), {Specs.at(kKstar13)});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstar23, HistTable), getHistDesc(kKstar23, HistTable), getHistType(kKstar23, HistTable), {Specs.at(kKstar23)});
    }
    if (mPlot2d) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kPt1VsQ3, HistTable), getHistDesc(kPt1VsQ3, HistTable), getHistType(kPt1VsQ3, HistTable), {Specs.at(kPt1VsQ3)});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kPt2VsQ3, HistTable), getHistDesc(kPt2VsQ3, HistTable), getHistType(kPt2VsQ3, HistTable), {Specs.at(kPt2VsQ3)});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kPt3VsQ3, HistTable), getHistDesc(kPt3VsQ3, HistTable), getHistType(kPt3VsQ3, HistTable), {Specs.at(kPt3VsQ3)});
      if (mPlotMass1VsQ3) {
        mHistogramRegistry->add(analysisDir + getHistNameV2(kM1VsQ3, HistTable), getHistDesc(kM1VsQ3, HistTable), getHistType(kM1VsQ3, HistTable), {Specs.at(kM1VsQ3)});
      }
      if (mPlotMass2VsQ3) {
        mHistogramRegistry->add(analysisDir + getHistNameV2(kM2VsQ3, HistTable), getHistDesc(kM2VsQ3, HistTable), getHistType(kM2VsQ3, HistTable), {Specs.at(kM2VsQ3)});
      }
      if (mPlotMass3VsQ3) {
        mHistogramRegistry->add(analysisDir + getHistNameV2(kM3VsQ3, HistTable), getHistDesc(kM3VsQ3, HistTable), getHistType(kM3VsQ3, HistTable), {Specs.at(kM3VsQ3)});
      }
      mHistogramRegistry->add(analysisDir + getHistNameV2(kQ3VsMt, HistTable), getHistDesc(kQ3VsMt, HistTable), getHistType(kQ3VsMt, HistTable), {Specs.at(kQ3VsMt)});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kQ3VsMult, HistTable), getHistDesc(kQ3VsMult, HistTable), getHistType(kQ3VsMult, HistTable), {Specs.at(kQ3VsMult)});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kQ3VsCent, HistTable), getHistDesc(kQ3VsCent, HistTable), getHistType(kQ3VsCent, HistTable), {Specs.at(kQ3VsCent)});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstar12VsMult, HistTable), getHistDesc(kKstar12VsMult, HistTable), getHistType(kKstar12VsMult, HistTable), {Specs.at(kKstar12VsMult)});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstar13VsMult, HistTable), getHistDesc(kKstar13VsMult, HistTable), getHistType(kKstar13VsMult, HistTable), {Specs.at(kKstar13VsMult)});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kKstar23VsMult, HistTable), getHistDesc(kKstar23VsMult, HistTable), getHistType(kKstar23VsMult, HistTable), {Specs.at(kKstar23VsMult)});
      // TODO: implement histograms differential im mass of the particles
    }

    if (mPlotPt1VsPt2VsPt3) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kPt1VsPt2VsPt3, HistTable), getHistDesc(kPt1VsPt2VsPt3, HistTable), getHistType(kPt1VsPt2VsPt3, HistTable), {Specs.at(kPt1VsPt2VsPt3)});
    }
    if (mPlotQ3VsPt1VsPt2VsPt3) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kQ3VsPt1VsPt2VsPt3, HistTable), getHistDesc(kQ3VsPt1VsPt2VsPt3, HistTable), getHistType(kQ3VsPt1VsPt2VsPt3, HistTable), {Specs.at(kQ3VsPt1VsPt2VsPt3)});
    }
    if (mPlotQ3VsMtVsMult) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kQ3VsMtVsMult, HistTable), getHistDesc(kQ3VsMtVsMult, HistTable), getHistType(kQ3VsMtVsMult, HistTable), {Specs.at(kQ3VsMtVsMult)});
    }
    if (mPlotQ3VsMtVsMultVsCent) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kQ3VsMtVsMultVsCent, HistTable), getHistDesc(kQ3VsMtVsMultVsCent, HistTable), getHistType(kQ3VsMtVsMultVsCent, HistTable), {Specs.at(kQ3VsMtVsMultVsCent)});
    }
    if (mPlotQ3VsMtVsPt1VsPt2VsPt3VsMult) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kQ3VsMtVsPt1VsPt2VsPt3VsMult, HistTable), getHistDesc(kQ3VsMtVsPt1VsPt2VsPt3VsMult, HistTable), getHistType(kQ3VsMtVsPt1VsPt2VsPt3VsMult, HistTable), {Specs.at(kQ3VsMtVsPt1VsPt2VsPt3VsMult)});
    }
    if (mPlotQ3VsMtVsPt1VsPt2VsPt3VsMultVsCent) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kQ3VsMtVsPt1VsPt2VsPt3VsMultVsCent, HistTable), getHistDesc(kQ3VsMtVsPt1VsPt2VsPt3VsMultVsCent, HistTable), getHistType(kQ3VsMtVsPt1VsPt2VsPt3VsMultVsCent, HistTable), {Specs.at(kQ3VsMtVsPt1VsPt2VsPt3VsMultVsCent)});
    }
    if (mPlotQ3VsKstar12VsKstar13VsKstar23VsPt1VsPt2VsPt3) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kQ3VsKstar12VsKstar13VsKstar23VsPt1VsPt2VsPt3, HistTable), getHistDesc(kQ3VsKstar12VsKstar13VsKstar23VsPt1VsPt2VsPt3, HistTable), getHistType(kQ3VsKstar12VsKstar13VsKstar23VsPt1VsPt2VsPt3, HistTable), {Specs.at(kQ3VsKstar12VsKstar13VsKstar23VsPt1VsPt2VsPt3)});
    }
  }

  void initMc(std::map<TripletHist, std::vector<o2::framework::AxisSpec>> const& Specs)
  {
    std::string mcDir = std::string(prefix) + std::string(McDir);
    mHistogramRegistry->add(mcDir + getHistNameV2(kTrueQ3VsQ3, HistTable), getHistDesc(kTrueQ3VsQ3, HistTable), getHistType(kTrueQ3VsQ3, HistTable), {Specs.at(kTrueQ3VsQ3)});
    mHistogramRegistry->add(mcDir + getHistNameV2(kTrueMtVsMt, HistTable), getHistDesc(kTrueMtVsMt, HistTable), getHistType(kTrueMtVsMt, HistTable), {Specs.at(kTrueMtVsMt)});
    mHistogramRegistry->add(mcDir + getHistNameV2(kTrueMultVsMult, HistTable), getHistDesc(kTrueMultVsMult, HistTable), getHistType(kTrueMultVsMult, HistTable), {Specs.at(kTrueMultVsMult)});
    mHistogramRegistry->add(mcDir + getHistNameV2(kTrueCentVsCent, HistTable), getHistDesc(kTrueCentVsCent, HistTable), getHistType(kTrueCentVsCent, HistTable), {Specs.at(kTrueCentVsCent)});
  }

  void initSeMixingQa(std::map<TripletHist, std::vector<o2::framework::AxisSpec>> const& Specs)
  {
    std::string dir = std::string(prefix) + std::string(QaDir);
    if (mPairCorrelationQa) {
      mHistogramRegistry->add(dir + getHistNameV2(kSeNpart1VsNpart2VsNpart3, HistTable), getHistDesc(kSeNpart1VsNpart2VsNpart3, HistTable), getHistType(kSeNpart1VsNpart2VsNpart3, HistTable), {Specs.at(kSeNpart1VsNpart2VsNpart3)});
    }
  }

  void initMeMixingQa(std::map<TripletHist, std::vector<o2::framework::AxisSpec>> const& Specs)
  {
    std::string dir = std::string(prefix) + std::string(QaDir);
    if (mPairCorrelationQa) {
      mHistogramRegistry->add(dir + getHistNameV2(kMeMixingWindowRaw, HistTable), getHistDesc(kMeMixingWindowRaw, HistTable), getHistType(kMeMixingWindowRaw, HistTable), {Specs.at(kMeMixingWindowRaw)});
      mHistogramRegistry->add(dir + getHistNameV2(kMeMixingWindowEffective, HistTable), getHistDesc(kMeMixingWindowEffective, HistTable), getHistType(kMeMixingWindowEffective, HistTable), {Specs.at(kMeMixingWindowEffective)});
      mHistogramRegistry->add(dir + getHistNameV2(kMeNpart1VsNpart2VsNpart3, HistTable), getHistDesc(kMeNpart1VsNpart2VsNpart3, HistTable), getHistType(kMeNpart1VsNpart2VsNpart3, HistTable), {Specs.at(kMeNpart1VsNpart2VsNpart3)});
    }
    if (mEventMixingQa) {
      mHistogramRegistry->add(dir + getHistNameV2(kMeVtz1VsMult1VsCent1VsVtz2VsMult2VsCent2VsVtz3VsMult3VsCent3, HistTable), getHistDesc(kMeVtz1VsMult1VsCent1VsVtz2VsMult2VsCent2VsVtz3VsMult3VsCent3, HistTable), getHistType(kMeVtz1VsMult1VsCent1VsVtz2VsMult2VsCent2VsVtz3VsMult3VsCent3, HistTable), {Specs.at(kMeVtz1VsMult1VsCent1VsVtz2VsMult2VsCent2VsVtz3VsMult3VsCent3)});
    }
  }

  // pure mc-truth triplet (kMc without kReco) — reuses the mPlot1d/mPlot2d flags,
  // since these are histogram-content flags, not mode flags
  void initMcTruth(std::map<TripletHist, std::vector<o2::framework::AxisSpec>> const& Specs)
  {
    std::string mcDir = std::string(prefix) + std::string(McDir);
    if (mPlot1d) {
      mHistogramRegistry->add(mcDir + getHistNameV2(kTrueQ3, HistTable), getHistDesc(kTrueQ3, HistTable), getHistType(kTrueQ3, HistTable), {Specs.at(kTrueQ3)});
      mHistogramRegistry->add(mcDir + getHistNameV2(kTrueMt, HistTable), getHistDesc(kTrueMt, HistTable), getHistType(kTrueMt, HistTable), {Specs.at(kTrueMt)});
      mHistogramRegistry->add(mcDir + getHistNameV2(kTrueKstar12, HistTable), getHistDesc(kTrueKstar12, HistTable), getHistType(kTrueKstar12, HistTable), {Specs.at(kTrueKstar12)});
      mHistogramRegistry->add(mcDir + getHistNameV2(kTrueKstar13, HistTable), getHistDesc(kTrueKstar13, HistTable), getHistType(kTrueKstar13, HistTable), {Specs.at(kTrueKstar13)});
      mHistogramRegistry->add(mcDir + getHistNameV2(kTrueKstar23, HistTable), getHistDesc(kTrueKstar23, HistTable), getHistType(kTrueKstar23, HistTable), {Specs.at(kTrueKstar23)});
    }
    if (mPlot2d) {
      mHistogramRegistry->add(mcDir + getHistNameV2(kTruePt1VsTrueQ3, HistTable), getHistDesc(kTruePt1VsTrueQ3, HistTable), getHistType(kTruePt1VsTrueQ3, HistTable), {Specs.at(kTruePt1VsTrueQ3)});
      mHistogramRegistry->add(mcDir + getHistNameV2(kTruePt2VsTrueQ3, HistTable), getHistDesc(kTruePt2VsTrueQ3, HistTable), getHistType(kTruePt2VsTrueQ3, HistTable), {Specs.at(kTruePt2VsTrueQ3)});
      mHistogramRegistry->add(mcDir + getHistNameV2(kTruePt3VsTrueQ3, HistTable), getHistDesc(kTruePt3VsTrueQ3, HistTable), getHistType(kTruePt3VsTrueQ3, HistTable), {Specs.at(kTruePt3VsTrueQ3)});
      mHistogramRegistry->add(mcDir + getHistNameV2(kTrueQ3VsTrueMt, HistTable), getHistDesc(kTrueQ3VsTrueMt, HistTable), getHistType(kTrueQ3VsTrueMt, HistTable), {Specs.at(kTrueQ3VsTrueMt)});
      mHistogramRegistry->add(mcDir + getHistNameV2(kTrueQ3VsTrueMult, HistTable), getHistDesc(kTrueQ3VsTrueMult, HistTable), getHistType(kTrueQ3VsTrueMult, HistTable), {Specs.at(kTrueQ3VsTrueMult)});
      mHistogramRegistry->add(mcDir + getHistNameV2(kTrueQ3VsTrueCent, HistTable), getHistDesc(kTrueQ3VsTrueCent, HistTable), getHistType(kTrueQ3VsTrueCent, HistTable), {Specs.at(kTrueQ3VsTrueCent)});
      mHistogramRegistry->add(mcDir + getHistNameV2(kTrueKstar12VsTrueMult, HistTable), getHistDesc(kTrueKstar12VsTrueMult, HistTable), getHistType(kTrueKstar12VsTrueMult, HistTable), {Specs.at(kTrueKstar12VsTrueMult)});
      mHistogramRegistry->add(mcDir + getHistNameV2(kTrueKstar13VsTrueMult, HistTable), getHistDesc(kTrueKstar13VsTrueMult, HistTable), getHistType(kTrueKstar13VsTrueMult, HistTable), {Specs.at(kTrueKstar13VsTrueMult)});
      mHistogramRegistry->add(mcDir + getHistNameV2(kTrueKstar23VsTrueMult, HistTable), getHistDesc(kTrueKstar23VsTrueMult, HistTable), getHistType(kTrueKstar23VsTrueMult, HistTable), {Specs.at(kTrueKstar23VsTrueMult)});
    }
  }

  void fillMcTruth()
  {
    if (mPlot1d) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueQ3, HistTable)), mTrueQ3);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueMt, HistTable)), mTrueMt);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueKstar12, HistTable)), mTrueKstar12);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueKstar13, HistTable)), mTrueKstar13);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueKstar23, HistTable)), mTrueKstar23);
    }
    if (mPlot2d) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTruePt1VsTrueQ3, HistTable)), mTrueParticle1.Pt(), mTrueQ3);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTruePt2VsTrueQ3, HistTable)), mTrueParticle2.Pt(), mTrueQ3);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTruePt3VsTrueQ3, HistTable)), mTrueParticle3.Pt(), mTrueQ3);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueQ3VsTrueMt, HistTable)), mTrueQ3, mTrueMt);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueQ3VsTrueMult, HistTable)), mTrueQ3, mTrueMult);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueQ3VsTrueCent, HistTable)), mTrueQ3, mTrueCent);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueKstar12VsTrueMult, HistTable)), mTrueKstar12, mTrueMult);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueKstar13VsTrueMult, HistTable)), mTrueKstar13, mTrueMult);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueKstar23VsTrueMult, HistTable)), mTrueKstar23, mTrueMult);
    }
  }

  void fillAnalysis()
  {
    if (mPlot1d) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kQ3, HistTable)), mQ3);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kMt, HistTable)), mMt);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstar12, HistTable)), mKstar12);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstar13, HistTable)), mKstar13);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstar23, HistTable)), mKstar23);
    }
    if (mPlot2d) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kPt1VsQ3, HistTable)), mParticle1.Pt(), mQ3);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kPt2VsQ3, HistTable)), mParticle2.Pt(), mQ3);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kPt3VsQ3, HistTable)), mParticle3.Pt(), mQ3);
      if (mPlotMass1VsQ3) {
        mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kM1VsQ3, HistTable)), mMass1, mQ3);
      }
      if (mPlotMass2VsQ3) {
        mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kM2VsQ3, HistTable)), mMass2, mQ3);
      }
      if (mPlotMass3VsQ3) {
        mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kM3VsQ3, HistTable)), mMass3, mQ3);
      }
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kQ3VsMt, HistTable)), mQ3, mMt);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kQ3VsMult, HistTable)), mQ3, mMult);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kQ3VsCent, HistTable)), mQ3, mCent);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstar12VsMult, HistTable)), mKstar12, mMult);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstar13VsMult, HistTable)), mKstar13, mMult);
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kKstar23VsMult, HistTable)), mKstar23, mMult);
    }

    if (mPlotPt1VsPt2VsPt3) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kPt1VsPt2VsPt3, HistTable)), mParticle1.Pt(), mParticle2.Pt(), mParticle3.Pt());
    }
    if (mPlotQ3VsPt1VsPt2VsPt3) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kQ3VsPt1VsPt2VsPt3, HistTable)), mQ3, mParticle1.Pt(), mParticle2.Pt(), mParticle3.Pt());
    }
    if (mPlotQ3VsMtVsMult) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kQ3VsMtVsMult, HistTable)), mQ3, mMt, mMult);
    }
    if (mPlotQ3VsMtVsMultVsCent) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kQ3VsMtVsMultVsCent, HistTable)), mQ3, mMt, mMult, mCent);
    }
    if (mPlotQ3VsMtVsPt1VsPt2VsPt3VsMult) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kQ3VsMtVsPt1VsPt2VsPt3VsMult, HistTable)), mQ3, mMt, mParticle1.Pt(), mParticle2.Pt(), mParticle3.Pt(), mMult);
    }
    if (mPlotQ3VsMtVsPt1VsPt2VsPt3VsMultVsCent) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kQ3VsMtVsPt1VsPt2VsPt3VsMultVsCent, HistTable)), mQ3, mMt, mParticle1.Pt(), mParticle2.Pt(), mParticle3.Pt(), mMult, mCent);
    }
    if (mPlotQ3VsKstar12VsKstar13VsKstar23VsPt1VsPt2VsPt3) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kQ3VsKstar12VsKstar13VsKstar23VsPt1VsPt2VsPt3, HistTable)), mQ3, mKstar12, mKstar13, mKstar23, mParticle1.Pt(), mParticle2.Pt(), mParticle3.Pt());
    }
  }

  void fillMc()
  {
    if (mHasMcTriplet) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueQ3VsQ3, HistTable)), mTrueQ3, mQ3);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueMtVsMt, HistTable)), mTrueMt, mMt);
    }
    if (mHasMcCol) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueMultVsMult, HistTable)), mTrueMult, mMult);
      mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueCentVsCent, HistTable)), mTrueCent, mCent);
    }
  }

  float getMt(ROOT::Math::PtEtaPhiMVector const& part1, ROOT::Math::PtEtaPhiMVector const& part2, ROOT::Math::PtEtaPhiMVector const& part3)
  {
    // all three pairwise combinations are intentional, not a mixed-up argument order
    // NOLINTNEXTLINE(readability-suspicious-call-argument)
    return (femtomath::getMt(part1, part2, mMtType) + femtomath::getMt(part2, part3, mMtType) + femtomath::getMt(part1, part3, mMtType)) / 3.f;
  }

  o2::framework::HistogramRegistry* mHistogramRegistry = nullptr;
  double mPdgMass1 = 0.;
  double mPdgMass2 = 0.;
  double mPdgMass3 = 0.;

  modes::TransverseMassType mMtType = modes::TransverseMassType::kAveragePdgMass;

  int mAbsCharge1 = 1;
  int mAbsCharge2 = 1;
  int mAbsCharge3 = 1;
  ROOT::Math::PtEtaPhiMVector mParticle1;
  ROOT::Math::PtEtaPhiMVector mParticle2;
  ROOT::Math::PtEtaPhiMVector mParticle3;
  float mMass1 = 0.f;
  float mMass2 = 0.f;
  float mMass3 = 0.f;
  float mQ3 = 0.f;
  float mMinimumAcceptedQ3 = -1.f; ///< minimum Q3 among triplets accepted this event, see getMinimumAcceptedQ3()
  float mMt = 0.f;
  float mMult = 0.f;
  float mCent = 0.f;
  float mKstar12 = 0.f;
  float mKstar13 = 0.f;
  float mKstar23 = 0.f;

  // mc
  ROOT::Math::PtEtaPhiMVector mTrueParticle1;
  ROOT::Math::PtEtaPhiMVector mTrueParticle2;
  ROOT::Math::PtEtaPhiMVector mTrueParticle3;
  float mTrueQ3 = 0.f;
  float mTrueMt = 0.f;
  float mTrueKstar12 = 0.f;
  float mTrueKstar13 = 0.f;
  float mTrueKstar23 = 0.f;
  float mTrueMult = 0.f;
  float mTrueCent = 0.f;

  // cuts
  bool mHasMcTriplet = false;
  bool mHasMcCol = false;
  float mQ3Min = -1.f;
  float mQ3Max = -1.f;
  float mMtMin = -1.f;
  float mMtMax = -1.f;
  float mKstar12Min = -1.f;
  float mKstar12Max = -1.f;
  float mKstar13Min = -1.f;
  float mKstar13Max = -1.f;
  float mKstar23Min = -1.f;
  float mKstar23Max = -1.f;

  // flags
  bool mPlot1d = true;
  bool mPlot2d = true;

  // initialize mass vs Q3 histograms only if table has mass column
  static constexpr bool hasMassColumn(modes::Particle p)
  {
    return p == modes::Particle::kSigma0 || p == modes::Particle::kCascade;
  }
  bool mPlotMass1VsQ3 = hasMassColumn(particleType1);
  bool mPlotMass2VsQ3 = hasMassColumn(particleType2);
  bool mPlotMass3VsQ3 = hasMassColumn(particleType3);

  bool mPlotPt1VsPt2VsPt3 = false;
  bool mPlotQ3VsPt1VsPt2VsPt3 = false;
  bool mPlotQ3VsMtVsMult = false;
  bool mPlotQ3VsMtVsMultVsCent = false;
  bool mPlotQ3VsMtVsPt1VsPt2VsPt3VsMult = false;
  bool mPlotQ3VsMtVsPt1VsPt2VsPt3VsMultVsCent = false;
  bool mPlotQ3VsKstar12VsKstar13VsKstar23VsPt1VsPt2VsPt3 = false;

  // mixing qa
  bool mPairCorrelationQa = false;
  bool mEventMixingQa = false;

  std::unordered_set<int64_t> mParticles1PerEvent;
  std::unordered_set<int64_t> mParticles2PerEvent;
  std::unordered_set<int64_t> mParticles3PerEvent;
};
} // namespace o2::analysis::femto::triplethistmanager
#endif // PWGCF_FEMTO_CORE_TRIPLETHISTMANAGER_H_
