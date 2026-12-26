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

/// \file spinAlignmentClosure.cxx
/// \brief Truth-matched K*0 and phi spin-alignment closure using the generator reaction plane.
/// \author Sourav Kundu <sourav.kundu@cern.ch>

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CommonConstants/PhysicsConstants.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <Math/GenVector/Boost.h>
#include <Math/Vector3Dfwd.h>
#include <Math/Vector4D.h> // IWYU pragma: keep (do not replace with Math/Vector4Dfwd.h)
#include <Math/Vector4Dfwd.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

using namespace o2;
using namespace o2::framework;

struct SpinAlignmentClosure {
  using CollisionsMC = soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Cs, aod::McCollisionLabels>;
  using TracksMC = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA,
                             aod::pidTPCFullKa, aod::pidTOFFullKa,
                             aod::pidTPCFullPi, aod::pidTOFFullPi, aod::McTrackLabels>;
  Preslice<TracksMC> tracksPerCollision = aod::track::collisionId;

  Configurable<bool> cfgPbPbBinning{"cfgPbPbBinning", false, "Use PbPb rather than OO/NeNe analysis pT bins"};
  Configurable<std::vector<double>> cfgPtBinsPhi{"cfgPtBinsPhi", std::vector<double>{}, "Override phi pT edges"};
  Configurable<std::vector<double>> cfgPtBinsKstar{"cfgPtBinsKstar", std::vector<double>{}, "Override Kstar pT edges"};
  Configurable<float> cfgCentMin{"cfgCentMin", 10.f, "Minimum FT0C centrality"};
  Configurable<float> cfgCentMax{"cfgCentMax", 50.f, "Maximum FT0C centrality"};
  Configurable<float> cfgVertexZ{"cfgVertexZ", 10.f, "Maximum absolute z vertex"};
  Configurable<bool> cfgSel8{"cfgSel8", true, "Require sel8"};
  Configurable<bool> cfgPileupCuts{"cfgPileupCuts", true, "Require no same-bunch pileup and good FT0/PV z"};
  Configurable<float> cfgTrackPtMin{"cfgTrackPtMin", 0.2f, "Minimum daughter pT"};
  Configurable<float> cfgTrackEtaMax{"cfgTrackEtaMax", 0.8f, "Maximum absolute daughter eta"};
  Configurable<float> cfgDCAxyMax{"cfgDCAxyMax", 0.1f, "Maximum absolute DCAxy (cm)"};
  Configurable<float> cfgDCAzMax{"cfgDCAzMax", 0.1f, "Maximum absolute DCAz (cm)"};
  Configurable<int> cfgTPCCrossedRowsMin{"cfgTPCCrossedRowsMin", 70, "Require strictly more TPC crossed rows"};
  Configurable<int> cfgITSClustersMin{"cfgITSClustersMin", 5, "Require strictly more ITS clusters"};
  Configurable<float> cfgPhiPID{"cfgPhiPID", 3.f, "Phi kaon TPC or combined TPC+TOF n-sigma radius"};
  Configurable<float> cfgKstarPID{"cfgKstarPID", 2.f, "Kstar daughter TPC or combined TPC+TOF n-sigma radius"};
  Configurable<float> cfgYMax{"cfgYMax", 0.5f, "Maximum absolute pair rapidity"};
  Configurable<std::vector<double>> cfgRhoValues{"cfgRhoValues", {1. / 3., 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.50}, "Injected spin alignment values"};
  Configurable<std::vector<double>> cfgV2Targets{"cfgV2Targets", {0., 0.05, 0.10, 0.15, 0.20}, "Absolute target v2 scan"};
  Configurable<std::vector<double>> cfgNativeV2Phi{"cfgNativeV2Phi", std::vector<double>{}, "Measured native EPOS v2: one value, or underflow + analysis bins + overflow"};
  Configurable<std::vector<double>> cfgNativeV2Kstar{"cfgNativeV2Kstar", std::vector<double>{}, "Measured native EPOS v2: one value, or underflow + analysis bins + overflow"};
  Configurable<std::vector<double>> cfgDataV2Phi{"cfgDataV2Phi", std::vector<double>{}, "Optional extra data-like v2 trial: one value or underflow + analysis bins + overflow"};
  Configurable<std::vector<double>> cfgDataV2Kstar{"cfgDataV2Kstar", std::vector<double>{}, "Optional extra data-like v2 trial: one value or underflow + analysis bins + overflow"};

  HistogramRegistry histos{"histos", {}, OutputObjHandlingPolicy::AnalysisObject};
  static constexpr int kPhi = 0;
  static constexpr int kKstar = 1;
  static constexpr int kNSpecies = 2;
  static constexpr double kMassK = o2::constants::physics::MassKPlus;
  static constexpr double kMassPi = o2::constants::physics::MassPiPlus;
  static constexpr double kPi = 3.14159265358979323846;
  static constexpr double kNoFlowTarget = -999.;
  using Id = std::int64_t;

  using LorentzVector = ROOT::Math::PxPyPzMVector;

  struct Angles {
    double pt{}, rapidity{}, x{}, v2{};
    bool valid{};
  };

  struct SelectedTrack {
    LorentzVector p4;
    int rows{};
    Id index{};
  };
  using TrackMap = std::map<Id, SelectedTrack>;

  struct Trial {
    double rho{};
    double v2{kNoFlowTarget};
    bool dataLike{};
  };

  enum HistStage { kEffGen,
                   kEffRec,
                   kClosureGen,
                   kClosureRec,
                   kMatchedGenOnRec };

  std::array<std::vector<double>, kNSpecies> ptBins;
  std::array<std::vector<double>, kNSpecies> nativeV2;
  std::array<std::vector<double>, kNSpecies> dataV2;
  std::vector<Trial> spinTrials;
  std::vector<Trial> spinFlowTrials;

  static bool validEdges(const std::vector<double>& edges)
  {
    if (edges.size() < 2 || !std::isfinite(edges.front()) || edges.front() < 0.) {
      return false;
    }
    for (std::size_t i = 1; i < edges.size(); ++i) {
      if (!std::isfinite(edges[i]) || edges[i] <= edges[i - 1]) {
        return false;
      }
    }
    return true;
  }

  static bool validV2(double v) { return std::isfinite(v) && std::abs(v) < 0.5; }

  void validateV2(const std::vector<double>& values, int species, const char* name) const
  {
    if (values.size() != 1 && values.size() != ptBins[species].size() + 1) {
      throw std::invalid_argument(std::string(name) + ": supply one value or nPtBins+2 (underflow, normal bins, overflow)");
    }
    for (double value : values) {
      if (!validV2(value)) {
        throw std::invalid_argument(std::string(name) + ": each value must be finite with |v2|<0.5");
      }
    }
  }

  static std::size_t ptSlot(const std::vector<double>& edges, double pt)
  {
    return static_cast<std::size_t>(std::upper_bound(edges.begin(), edges.end(), pt) - edges.begin());
  }

  double lookupV2(const std::vector<double>& values, int sp, double pt) const
  {
    return values.size() == 1 ? values.front() : values.at(ptSlot(ptBins[sp], pt));
  }

  void addAngularHistograms(const std::string& prefix, const AxisSpec& pt, const AxisSpec& trial)
  {
    const AxisSpec angle{5, 0., 1., "|cos#theta*|"};
    histos.add((prefix + "/hAngular").c_str(), "Weighted angular counts;p_{T};|cos#theta*|;trial", kTH3D, {pt, angle, trial}, true);
    histos.add((prefix + "/pCos2").c_str(), "Weighted mean cos^{2}#theta*;p_{T};trial", kTProfile2D, {pt, trial}, true);
    histos.add((prefix + "/pAbsCos").c_str(), "Weighted mean |cos#theta*|;p_{T};trial", kTProfile2D, {pt, trial}, true);
    histos.add((prefix + "/pV2").c_str(), "Weighted mean cos2(#varphi-#Psi_{true});p_{T};trial", kTProfile2D, {pt, trial}, true);
  }

  template <bool WithFlow>
  void initHistograms()
  {
    const std::string prefix = WithFlow ? "SpinFlow" : "SpinOnly";
    auto& trials = WithFlow ? spinFlowTrials : spinTrials;
    for (double rho : cfgRhoValues.value) {
      if constexpr (WithFlow) {
        for (double v2 : cfgV2Targets.value) {
          trials.push_back({.rho = rho, .v2 = v2, .dataLike = false});
        }
        if (!dataV2[kPhi].empty()) {
          trials.push_back({.rho = rho, .v2 = kNoFlowTarget, .dataLike = true});
        }
      } else {
        trials.push_back({.rho = rho, .v2 = kNoFlowTarget, .dataLike = false});
      }
    }
    if (trials.empty()) {
      throw std::invalid_argument("No injection trials configured");
    }
    const AxisSpec trial{static_cast<int>(trials.size()), -0.5, static_cast<double>(trials.size()) - 0.5, "trial ID"};
    const AxisSpec nominal{1, -0.5, 0.5, "native"};
    histos.add((prefix + "/hEvents").c_str(), "Selected MC event folds;fold (0 efficiency, 1 closure);events", kTH1D, {{2, -0.5, 1.5}});
    histos.add((prefix + "/hPsiTrue").c_str(), "Generator event plane modulo 2pi;#Psi_{true};events", kTH1D, {{72, -kPi, kPi}});
    histos.add((prefix + "/pTrialRho").c_str(), "Requested rho00;trial", kTProfile, {trial});
    histos.add((prefix + "/pTrialV2").c_str(), "Requested fixed v2 (-999 native or data-like);trial", kTProfile, {trial});
    histos.add((prefix + "/pTrialDataLike").c_str(), "1=data-like pT-dependent target;trial", kTProfile, {trial});
    for (std::size_t t = 0; t < trials.size(); ++t) {
      if constexpr (WithFlow) {
        histos.fill(HIST("SpinFlow/pTrialRho"), t, trials[t].rho);
        histos.fill(HIST("SpinFlow/pTrialV2"), t, trials[t].v2);
        histos.fill(HIST("SpinFlow/pTrialDataLike"), t, trials[t].dataLike ? 1. : 0.);
      } else {
        histos.fill(HIST("SpinOnly/pTrialRho"), t, trials[t].rho);
        histos.fill(HIST("SpinOnly/pTrialV2"), t, trials[t].v2);
        histos.fill(HIST("SpinOnly/pTrialDataLike"), t, trials[t].dataLike ? 1. : 0.);
      }
    }
    for (int sp = 0; sp < kNSpecies; ++sp) {
      const std::string name = prefix + (sp == kPhi ? "/Phi" : "/Kstar");
      const AxisSpec pt{ptBins[sp], "p_{T} (GeV/c)"};
      addAngularHistograms(name + "/EffGen", pt, nominal);
      addAngularHistograms(name + "/EffRec", pt, nominal);
      addAngularHistograms(name + "/ClosureGen", pt, trial);
      addAngularHistograms(name + "/ClosureRec", pt, trial);
      addAngularHistograms(name + "/MatchedGenOnRec", pt, trial);
      histos.add((name + "/hPtMigration").c_str(), "Native efficiency-fold migration;p_{T}^{gen};p_{T}^{rec}", kTH2D, {pt, pt});
      histos.add((name + "/hCosMigration").c_str(), "Native efficiency-fold migration;|cos#theta^{*}_{gen}|;|cos#theta^{*}_{rec}|", kTH2D, {{50, 0., 1.}, {50, 0., 1.}});
      if constexpr (WithFlow) {
        const AxisSpec slot{static_cast<int>(ptBins[sp].size() + 1), -0.5, static_cast<double>(ptBins[sp].size()) + 0.5, "pT slot incl. under/overflow"};
        histos.add((name + "/pTargetV2").c_str(), "Actual target v2 by generated pT slot;slot;trial", kTProfile2D, {slot, trial});
        histos.add((name + "/pNativeV2").c_str(), "Supplied EPOS v2 by generated pT slot;slot;trial", kTProfile2D, {slot, trial});
        for (std::size_t q = 0; q <= ptBins[sp].size(); ++q) {
          const double vn = nativeV2[sp].size() == 1 ? nativeV2[sp][0] : nativeV2[sp][q];
          for (std::size_t t = 0; t < trials.size(); ++t) {
            const auto& tr = trials[t];
            const double vt = tr.dataLike ? (dataV2[sp].size() == 1 ? dataV2[sp][0] : dataV2[sp][q]) : tr.v2;
            if (sp == kPhi) {
              histos.fill(HIST("SpinFlow/Phi/pTargetV2"), q, t, vt);
              histos.fill(HIST("SpinFlow/Phi/pNativeV2"), q, t, vn);
            } else {
              histos.fill(HIST("SpinFlow/Kstar/pTargetV2"), q, t, vt);
              histos.fill(HIST("SpinFlow/Kstar/pNativeV2"), q, t, vn);
            }
          }
        }
      }
    }
  }

  void init(InitContext const&)
  {
    const std::vector<double> light{0.4, 0.8, 1.2, 1.6, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0};
    ptBins[kPhi] = cfgPbPbBinning.value ? std::vector<double>{0.5, 0.7, 0.9, 1.2, 1.5, 1.8, 2.2, 3., 4., 5.5} : light;
    ptBins[kKstar] = cfgPbPbBinning.value ? std::vector<double>{0.8, 1.2, 1.6, 2., 2.5, 3., 4., 5.} : light;
    if (!cfgPtBinsPhi.value.empty()) {
      ptBins[kPhi] = cfgPtBinsPhi.value;
    }
    if (!cfgPtBinsKstar.value.empty()) {
      ptBins[kKstar] = cfgPtBinsKstar.value;
    }
    if (!validEdges(ptBins[kPhi]) || !validEdges(ptBins[kKstar]) || cfgCentMin.value >= cfgCentMax.value) {
      throw std::invalid_argument("Invalid pT/centrality binning");
    }
    if (cfgRhoValues.value.empty()) {
      throw std::invalid_argument("At least one rho00 trial required");
    }
    for (double rho : cfgRhoValues.value) {
      if (!std::isfinite(rho) || rho < 0. || rho > 1.) {
        throw std::invalid_argument("rho00 must be in [0,1]");
      }
    }
    if (doprocessSpinClosure) {
      initHistograms<false>();
    }
    if (doprocessSpinFlowClosure) {
      nativeV2 = {cfgNativeV2Phi.value, cfgNativeV2Kstar.value};
      dataV2 = {cfgDataV2Phi.value, cfgDataV2Kstar.value};
      validateV2(nativeV2[kPhi], kPhi, "cfgNativeV2Phi");
      validateV2(nativeV2[kKstar], kKstar, "cfgNativeV2Kstar");
      if (dataV2[kPhi].empty() != dataV2[kKstar].empty()) {
        throw std::invalid_argument("Supply both or neither data-like v2 vectors");
      }
      if (!dataV2[kPhi].empty()) {
        validateV2(dataV2[kPhi], kPhi, "cfgDataV2Phi");
        validateV2(dataV2[kKstar], kKstar, "cfgDataV2Kstar");
      }
      for (double v : cfgV2Targets.value) {
        if (!validV2(v)) {
          throw std::invalid_argument("Invalid target v2");
        }
      }
      initHistograms<true>();
    }
  }

  template <typename C>
  bool selectEvent(const C& c) const
  {
    return (!cfgSel8.value || c.sel8()) && std::abs(c.posZ()) < cfgVertexZ.value &&
           c.centFT0C() >= cfgCentMin.value && c.centFT0C() < cfgCentMax.value &&
           (!cfgPileupCuts.value || (c.selection_bit(aod::evsel::kNoSameBunchPileup) &&
                                     c.selection_bit(aod::evsel::kIsGoodZvtxFT0vsPV)));
  }

  template <typename T>
  bool selectTrack(const T& t) const
  {
    return t.pt() > cfgTrackPtMin.value && std::abs(t.eta()) < cfgTrackEtaMax.value &&
           std::abs(t.dcaXY()) < cfgDCAxyMax.value && std::abs(t.dcaZ()) < cfgDCAzMax.value &&
           t.tpcNClsCrossedRows() > cfgTPCCrossedRowsMin.value && t.itsNCls() > cfgITSClustersMin.value;
  }

  template <typename T>
  static bool selectPID(const T& t, bool kaon, double cut)
  {
    const double tpc = kaon ? t.tpcNSigmaKa() : t.tpcNSigmaPi();
    if (!t.hasTOF()) {
      return std::abs(tpc) < cut;
    }
    const double tof = kaon ? t.tofNSigmaKa() : t.tofNSigmaPi();
    return tpc * tpc + tof * tof < cut * cut;
  }

  template <typename T>
  static LorentzVector makeP4(const T& t, double mass)
  {
    return {t.px(), t.py(), t.pz(), mass};
  }

  static Angles angles(const LorentzVector& kaon, const LorentzVector& other, double psi)
  {
    const auto mother = kaon + other;
    if (!(mother.M2() > 0.) || !(mother.Pt() > 0.) || !std::isfinite(mother.Rapidity())) {
      return {};
    }
    const ROOT::Math::Boost boost{mother.BoostToCM()};
    const auto kaonCM = boost(kaon);
    if (!(kaonCM.P() > 0.)) {
      return {};
    }
    const ROOT::Math::XYZVector epAxis{std::sin(psi), -std::cos(psi), 0.};
    const double cosTheta = std::clamp(kaonCM.Vect().Unit().Dot(epAxis), -1., 1.);
    return {.pt = mother.Pt(), .rapidity = mother.Rapidity(), .x = cosTheta, .v2 = std::cos(2. * (mother.Phi() - psi)), .valid = true};
  }

  static double spinWeight(double rho, double x)
  {
    return 1.5 * ((1. - rho) + (3. * rho - 1.) * x * x);
  }

  template <bool WithFlow>
  double trialWeight(const Trial& tr, const Angles& gen, int sp) const
  {
    double w = spinWeight(tr.rho, gen.x);
    if constexpr (WithFlow) {
      const double vn = lookupV2(nativeV2[sp], sp, gen.pt);
      const double vt = tr.dataLike ? lookupV2(dataV2[sp], sp, gen.pt) : tr.v2;
      w *= (1. + 2. * vt * gen.v2) / (1. + 2. * vn * gen.v2);
    }
    return w;
  }

  template <typename T>
  static void addTrack(TrackMap& map, const T& t, Id id, double mass)
  {
    const SelectedTrack candidate{.p4 = makeP4(t, mass), .rows = static_cast<int>(t.tpcNClsCrossedRows()), .index = t.globalIndex()};
    auto it = map.find(id);
    if (it == map.end()) {
      map.emplace(id, candidate);
    } else if (candidate.rows > it->second.rows ||
               (candidate.rows == it->second.rows && candidate.index < it->second.index)) {
      it->second = candidate;
    }
  }

  template <bool WithFlow>
  void fillAngularHistograms(int sp, HistStage stage, const Angles& a, int trial, double weight)
  {
    if (!a.valid || weight <= 0.) {
      return;
    }
    const double x = std::min(std::abs(a.x), std::nextafter(1., 0.));
    if constexpr (WithFlow) {
      if (sp == kPhi) {
        switch (stage) {
          case kEffGen:
            histos.fill(HIST("SpinFlow/Phi/EffGen/hAngular"), a.pt, x, trial, weight);
            histos.fill(HIST("SpinFlow/Phi/EffGen/pCos2"), a.pt, trial, a.x * a.x, weight);
            histos.fill(HIST("SpinFlow/Phi/EffGen/pAbsCos"), a.pt, trial, std::abs(a.x), weight);
            histos.fill(HIST("SpinFlow/Phi/EffGen/pV2"), a.pt, trial, a.v2, weight);
            break;
          case kEffRec:
            histos.fill(HIST("SpinFlow/Phi/EffRec/hAngular"), a.pt, x, trial, weight);
            histos.fill(HIST("SpinFlow/Phi/EffRec/pCos2"), a.pt, trial, a.x * a.x, weight);
            histos.fill(HIST("SpinFlow/Phi/EffRec/pAbsCos"), a.pt, trial, std::abs(a.x), weight);
            histos.fill(HIST("SpinFlow/Phi/EffRec/pV2"), a.pt, trial, a.v2, weight);
            break;
          case kClosureGen:
            histos.fill(HIST("SpinFlow/Phi/ClosureGen/hAngular"), a.pt, x, trial, weight);
            histos.fill(HIST("SpinFlow/Phi/ClosureGen/pCos2"), a.pt, trial, a.x * a.x, weight);
            histos.fill(HIST("SpinFlow/Phi/ClosureGen/pAbsCos"), a.pt, trial, std::abs(a.x), weight);
            histos.fill(HIST("SpinFlow/Phi/ClosureGen/pV2"), a.pt, trial, a.v2, weight);
            break;
          case kClosureRec:
            histos.fill(HIST("SpinFlow/Phi/ClosureRec/hAngular"), a.pt, x, trial, weight);
            histos.fill(HIST("SpinFlow/Phi/ClosureRec/pCos2"), a.pt, trial, a.x * a.x, weight);
            histos.fill(HIST("SpinFlow/Phi/ClosureRec/pAbsCos"), a.pt, trial, std::abs(a.x), weight);
            histos.fill(HIST("SpinFlow/Phi/ClosureRec/pV2"), a.pt, trial, a.v2, weight);
            break;
          case kMatchedGenOnRec:
            histos.fill(HIST("SpinFlow/Phi/MatchedGenOnRec/hAngular"), a.pt, x, trial, weight);
            histos.fill(HIST("SpinFlow/Phi/MatchedGenOnRec/pCos2"), a.pt, trial, a.x * a.x, weight);
            histos.fill(HIST("SpinFlow/Phi/MatchedGenOnRec/pAbsCos"), a.pt, trial, std::abs(a.x), weight);
            histos.fill(HIST("SpinFlow/Phi/MatchedGenOnRec/pV2"), a.pt, trial, a.v2, weight);
            break;
        }
      } else {
        switch (stage) {
          case kEffGen:
            histos.fill(HIST("SpinFlow/Kstar/EffGen/hAngular"), a.pt, x, trial, weight);
            histos.fill(HIST("SpinFlow/Kstar/EffGen/pCos2"), a.pt, trial, a.x * a.x, weight);
            histos.fill(HIST("SpinFlow/Kstar/EffGen/pAbsCos"), a.pt, trial, std::abs(a.x), weight);
            histos.fill(HIST("SpinFlow/Kstar/EffGen/pV2"), a.pt, trial, a.v2, weight);
            break;
          case kEffRec:
            histos.fill(HIST("SpinFlow/Kstar/EffRec/hAngular"), a.pt, x, trial, weight);
            histos.fill(HIST("SpinFlow/Kstar/EffRec/pCos2"), a.pt, trial, a.x * a.x, weight);
            histos.fill(HIST("SpinFlow/Kstar/EffRec/pAbsCos"), a.pt, trial, std::abs(a.x), weight);
            histos.fill(HIST("SpinFlow/Kstar/EffRec/pV2"), a.pt, trial, a.v2, weight);
            break;
          case kClosureGen:
            histos.fill(HIST("SpinFlow/Kstar/ClosureGen/hAngular"), a.pt, x, trial, weight);
            histos.fill(HIST("SpinFlow/Kstar/ClosureGen/pCos2"), a.pt, trial, a.x * a.x, weight);
            histos.fill(HIST("SpinFlow/Kstar/ClosureGen/pAbsCos"), a.pt, trial, std::abs(a.x), weight);
            histos.fill(HIST("SpinFlow/Kstar/ClosureGen/pV2"), a.pt, trial, a.v2, weight);
            break;
          case kClosureRec:
            histos.fill(HIST("SpinFlow/Kstar/ClosureRec/hAngular"), a.pt, x, trial, weight);
            histos.fill(HIST("SpinFlow/Kstar/ClosureRec/pCos2"), a.pt, trial, a.x * a.x, weight);
            histos.fill(HIST("SpinFlow/Kstar/ClosureRec/pAbsCos"), a.pt, trial, std::abs(a.x), weight);
            histos.fill(HIST("SpinFlow/Kstar/ClosureRec/pV2"), a.pt, trial, a.v2, weight);
            break;
          case kMatchedGenOnRec:
            histos.fill(HIST("SpinFlow/Kstar/MatchedGenOnRec/hAngular"), a.pt, x, trial, weight);
            histos.fill(HIST("SpinFlow/Kstar/MatchedGenOnRec/pCos2"), a.pt, trial, a.x * a.x, weight);
            histos.fill(HIST("SpinFlow/Kstar/MatchedGenOnRec/pAbsCos"), a.pt, trial, std::abs(a.x), weight);
            histos.fill(HIST("SpinFlow/Kstar/MatchedGenOnRec/pV2"), a.pt, trial, a.v2, weight);
            break;
        }
      }
    } else {
      if (sp == kPhi) {
        switch (stage) {
          case kEffGen:
            histos.fill(HIST("SpinOnly/Phi/EffGen/hAngular"), a.pt, x, trial, weight);
            histos.fill(HIST("SpinOnly/Phi/EffGen/pCos2"), a.pt, trial, a.x * a.x, weight);
            histos.fill(HIST("SpinOnly/Phi/EffGen/pAbsCos"), a.pt, trial, std::abs(a.x), weight);
            histos.fill(HIST("SpinOnly/Phi/EffGen/pV2"), a.pt, trial, a.v2, weight);
            break;
          case kEffRec:
            histos.fill(HIST("SpinOnly/Phi/EffRec/hAngular"), a.pt, x, trial, weight);
            histos.fill(HIST("SpinOnly/Phi/EffRec/pCos2"), a.pt, trial, a.x * a.x, weight);
            histos.fill(HIST("SpinOnly/Phi/EffRec/pAbsCos"), a.pt, trial, std::abs(a.x), weight);
            histos.fill(HIST("SpinOnly/Phi/EffRec/pV2"), a.pt, trial, a.v2, weight);
            break;
          case kClosureGen:
            histos.fill(HIST("SpinOnly/Phi/ClosureGen/hAngular"), a.pt, x, trial, weight);
            histos.fill(HIST("SpinOnly/Phi/ClosureGen/pCos2"), a.pt, trial, a.x * a.x, weight);
            histos.fill(HIST("SpinOnly/Phi/ClosureGen/pAbsCos"), a.pt, trial, std::abs(a.x), weight);
            histos.fill(HIST("SpinOnly/Phi/ClosureGen/pV2"), a.pt, trial, a.v2, weight);
            break;
          case kClosureRec:
            histos.fill(HIST("SpinOnly/Phi/ClosureRec/hAngular"), a.pt, x, trial, weight);
            histos.fill(HIST("SpinOnly/Phi/ClosureRec/pCos2"), a.pt, trial, a.x * a.x, weight);
            histos.fill(HIST("SpinOnly/Phi/ClosureRec/pAbsCos"), a.pt, trial, std::abs(a.x), weight);
            histos.fill(HIST("SpinOnly/Phi/ClosureRec/pV2"), a.pt, trial, a.v2, weight);
            break;
          case kMatchedGenOnRec:
            histos.fill(HIST("SpinOnly/Phi/MatchedGenOnRec/hAngular"), a.pt, x, trial, weight);
            histos.fill(HIST("SpinOnly/Phi/MatchedGenOnRec/pCos2"), a.pt, trial, a.x * a.x, weight);
            histos.fill(HIST("SpinOnly/Phi/MatchedGenOnRec/pAbsCos"), a.pt, trial, std::abs(a.x), weight);
            histos.fill(HIST("SpinOnly/Phi/MatchedGenOnRec/pV2"), a.pt, trial, a.v2, weight);
            break;
        }
      } else {
        switch (stage) {
          case kEffGen:
            histos.fill(HIST("SpinOnly/Kstar/EffGen/hAngular"), a.pt, x, trial, weight);
            histos.fill(HIST("SpinOnly/Kstar/EffGen/pCos2"), a.pt, trial, a.x * a.x, weight);
            histos.fill(HIST("SpinOnly/Kstar/EffGen/pAbsCos"), a.pt, trial, std::abs(a.x), weight);
            histos.fill(HIST("SpinOnly/Kstar/EffGen/pV2"), a.pt, trial, a.v2, weight);
            break;
          case kEffRec:
            histos.fill(HIST("SpinOnly/Kstar/EffRec/hAngular"), a.pt, x, trial, weight);
            histos.fill(HIST("SpinOnly/Kstar/EffRec/pCos2"), a.pt, trial, a.x * a.x, weight);
            histos.fill(HIST("SpinOnly/Kstar/EffRec/pAbsCos"), a.pt, trial, std::abs(a.x), weight);
            histos.fill(HIST("SpinOnly/Kstar/EffRec/pV2"), a.pt, trial, a.v2, weight);
            break;
          case kClosureGen:
            histos.fill(HIST("SpinOnly/Kstar/ClosureGen/hAngular"), a.pt, x, trial, weight);
            histos.fill(HIST("SpinOnly/Kstar/ClosureGen/pCos2"), a.pt, trial, a.x * a.x, weight);
            histos.fill(HIST("SpinOnly/Kstar/ClosureGen/pAbsCos"), a.pt, trial, std::abs(a.x), weight);
            histos.fill(HIST("SpinOnly/Kstar/ClosureGen/pV2"), a.pt, trial, a.v2, weight);
            break;
          case kClosureRec:
            histos.fill(HIST("SpinOnly/Kstar/ClosureRec/hAngular"), a.pt, x, trial, weight);
            histos.fill(HIST("SpinOnly/Kstar/ClosureRec/pCos2"), a.pt, trial, a.x * a.x, weight);
            histos.fill(HIST("SpinOnly/Kstar/ClosureRec/pAbsCos"), a.pt, trial, std::abs(a.x), weight);
            histos.fill(HIST("SpinOnly/Kstar/ClosureRec/pV2"), a.pt, trial, a.v2, weight);
            break;
          case kMatchedGenOnRec:
            histos.fill(HIST("SpinOnly/Kstar/MatchedGenOnRec/hAngular"), a.pt, x, trial, weight);
            histos.fill(HIST("SpinOnly/Kstar/MatchedGenOnRec/pCos2"), a.pt, trial, a.x * a.x, weight);
            histos.fill(HIST("SpinOnly/Kstar/MatchedGenOnRec/pAbsCos"), a.pt, trial, std::abs(a.x), weight);
            histos.fill(HIST("SpinOnly/Kstar/MatchedGenOnRec/pV2"), a.pt, trial, a.v2, weight);
            break;
        }
      }
    }
  }

  template <bool WithFlow>
  void fillCandidate(int sp, bool foldA, const Angles& gen, const Angles& rec)
  {
    if (!gen.valid) {
      return;
    }
    const bool genY = std::abs(gen.rapidity) < cfgYMax.value;
    const bool recY = rec.valid && std::abs(rec.rapidity) < cfgYMax.value;
    if (!genY && !recY) {
      return;
    }
    if (foldA) {
      if (genY) {
        fillAngularHistograms<WithFlow>(sp, kEffGen, gen, 0, 1.);
      }
      if (recY) {
        fillAngularHistograms<WithFlow>(sp, kEffRec, rec, 0, 1.);
        const double genCos = std::min(std::abs(gen.x), std::nextafter(1., 0.));
        const double recCos = std::min(std::abs(rec.x), std::nextafter(1., 0.));
        if constexpr (WithFlow) {
          if (sp == kPhi) {
            histos.fill(HIST("SpinFlow/Phi/hPtMigration"), gen.pt, rec.pt);
            histos.fill(HIST("SpinFlow/Phi/hCosMigration"), genCos, recCos);
          } else {
            histos.fill(HIST("SpinFlow/Kstar/hPtMigration"), gen.pt, rec.pt);
            histos.fill(HIST("SpinFlow/Kstar/hCosMigration"), genCos, recCos);
          }
        } else {
          if (sp == kPhi) {
            histos.fill(HIST("SpinOnly/Phi/hPtMigration"), gen.pt, rec.pt);
            histos.fill(HIST("SpinOnly/Phi/hCosMigration"), genCos, recCos);
          } else {
            histos.fill(HIST("SpinOnly/Kstar/hPtMigration"), gen.pt, rec.pt);
            histos.fill(HIST("SpinOnly/Kstar/hCosMigration"), genCos, recCos);
          }
        }
      }
      return;
    }
    const auto& trials = WithFlow ? spinFlowTrials : spinTrials;
    for (std::size_t t = 0; t < trials.size(); ++t) {
      const double w = trialWeight<WithFlow>(trials[t], gen, sp);
      if (genY) {
        fillAngularHistograms<WithFlow>(sp, kClosureGen, gen, static_cast<int>(t), w);
      }
      if (recY) {
        fillAngularHistograms<WithFlow>(sp, kClosureRec, rec, static_cast<int>(t), w);
        Angles matchedGen = gen;
        matchedGen.pt = rec.pt; // isolate angular selection from angular reconstruction
        fillAngularHistograms<WithFlow>(sp, kMatchedGenOnRec, matchedGen, static_cast<int>(t), w);
      }
    }
  }

  template <bool WithFlow>
  void analyse(aod::McCollisions::iterator const& mcCollision,
               soa::SmallGroups<CollisionsMC> const& collisions,
               aod::McParticles const& particles, TracksMC const& tracks)
  {
    // Match processMCClosureRecoEP and processMCClosureRecoEPPhi in kstarpbpb:
    // exactly one reconstructed collision must be associated with the MC event.
    if (collisions.size() != 1) {
      return;
    }
    const auto collision = collisions.begin();
    if (!collision.has_mcCollision() || collision.mcCollisionId() != mcCollision.globalIndex() ||
        !selectEvent(collision)) {
      return;
    }
    const Id selected = collision.globalIndex();
    // Same true-plane getter as kstarpbpb (MC efficiency psiSource = 2).
    const double psi = mcCollision.eventPlaneAngle();
    // Reject invalid/sentinel plane values, not a legitimate fixed plane at zero.
    if (!std::isfinite(psi) || std::abs(psi) > 2. * kPi) {
      return;
    }
    const bool foldA = (mcCollision.globalIndex() % 2 == 0);
    if constexpr (WithFlow) {
      histos.fill(HIST("SpinFlow/hEvents"), foldA ? 0. : 1.);
      histos.fill(HIST("SpinFlow/hPsiTrue"), std::remainder(psi, 2. * kPi));
    } else {
      histos.fill(HIST("SpinOnly/hEvents"), foldA ? 0. : 1.);
      histos.fill(HIST("SpinOnly/hPsiTrue"), std::remainder(psi, 2. * kPi));
    }

    std::array<TrackMap, kNSpecies> selectedTracks;
    const auto sliced = tracks.sliceBy(tracksPerCollision, selected);
    for (const auto& t : sliced) {
      if (!t.has_mcParticle() || !selectTrack(t) || t.sign() == 0) {
        continue;
      }
      const auto label = t.mcParticle();
      if (label.mcCollisionId() != mcCollision.globalIndex()) {
        continue;
      }
      const int pdg = label.pdgCode();
      const bool kaon = std::abs(pdg) == 321;
      const bool pion = std::abs(pdg) == 211;
      if ((!kaon && !pion) || (pdg > 0) != (t.sign() > 0)) {
        continue;
      }
      if (kaon && selectPID(t, true, cfgPhiPID.value)) {
        addTrack(selectedTracks[kPhi], t, label.globalIndex(), kMassK);
      }
      if (selectPID(t, kaon, cfgKstarPID.value)) {
        addTrack(selectedTracks[kKstar], t, label.globalIndex(), kaon ? kMassK : kMassPi);
      }
    }

    for (const auto& mother : particles) {
      const int pdg = mother.pdgCode();
      const int sp = pdg == 333 ? kPhi : (std::abs(pdg) == 313 ? kKstar : -1);
      if (sp < 0 || mother.mcCollisionId() != mcCollision.globalIndex() || !mother.has_daughters()) {
        continue;
      }
      const auto daughters = mother.daughters_as<aod::McParticles>();
      if (daughters.size() != 2) {
        continue;
      }
      const int kaonPdg = sp == kPhi ? 321 : (pdg > 0 ? 321 : -321);
      const int otherPdg = sp == kPhi ? -321 : (pdg > 0 ? -211 : 211);
      const double otherMass = sp == kPhi ? kMassK : kMassPi;
      Id kaonId = -1, otherId = -1;
      LorentzVector kaon, other;
      for (const auto& d : daughters) {
        if (d.mcCollisionId() != mcCollision.globalIndex()) {
          continue;
        }
        if (d.pdgCode() == kaonPdg) {
          kaonId = d.globalIndex();
          kaon = makeP4(d, kMassK);
        } else if (d.pdgCode() == otherPdg) {
          otherId = d.globalIndex();
          other = makeP4(d, otherMass);
        }
      }
      if (kaonId < 0 || otherId < 0 || kaonId == otherId) {
        continue;
      }
      const Angles gen = angles(kaon, other, psi);
      Angles rec{};
      const auto& map = selectedTracks[sp];
      const auto k = map.find(kaonId);
      const auto d = map.find(otherId);
      if (k != map.end() && d != map.end() && k->second.index != d->second.index) {
        rec = angles(k->second.p4, d->second.p4, psi);
      }
      fillCandidate<WithFlow>(sp, foldA, gen, rec);
    }
  }

  void processSpinClosure(aod::McCollisions::iterator const& mcCollision, aod::McParticles const& particles,
                          soa::SmallGroups<CollisionsMC> const& collisions, TracksMC const& tracks)
  {
    analyse<false>(mcCollision, collisions, particles, tracks);
  }
  PROCESS_SWITCH(SpinAlignmentClosure, processSpinClosure, "Inject rho00 only, retain native EPOS flow", true);

  void processSpinFlowClosure(aod::McCollisions::iterator const& mcCollision, aod::McParticles const& particles,
                              soa::SmallGroups<CollisionsMC> const& collisions, TracksMC const& tracks)
  {
    analyse<true>(mcCollision, collisions, particles, tracks);
  }
  PROCESS_SWITCH(SpinAlignmentClosure, processSpinFlowClosure, "Inject rho00 and target v2, with native v2 supplied", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<SpinAlignmentClosure>(cfgc)};
}
