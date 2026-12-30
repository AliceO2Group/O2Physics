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
//
/// \brief Lambda pairs and Lambda pion Xi candidates in derived data.

#include "PWGLF/DataModel/LFHyperonPairs.h"
#include "PWGLF/DataModel/LFStrangenessTables.h"

#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"

#include <CommonConstants/PhysicsConstants.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/runDataProcessing.h>

#include <Math/Vector4D.h> // IWYU pragma: keep (complete LorentzVector type)
#include <Math/Vector4Dfwd.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::constants::physics;

struct DerivedHyperonPairs {
  Configurable<bool> requireSel8{"requireSel8", false, "Require sel8 on inputs carrying event flags"};
  Configurable<bool> includeOppositeSign{"includeOppositeSign", false, "Also fill opposite-sign control spectra"};
  Configurable<float> lambdaWindow{"lambdaWindow", 0.0035f, "Lambda mass half width (GeV)"};
  Configurable<float> xiWindow{"xiWindow", 0.006f, "Xi tag mass half width (GeV)"};
  Configurable<float> maxY{"maxY", 0.5f, "Maximum absolute pair rapidity"};
  Configurable<float> maxZ{"maxZ", 10.f, "Maximum absolute PV z (cm)"};

  HistogramRegistry hist{"hist", {
                                   {"lambdaMass", "V0 hypotheses;M_{p#pi} (GeV);p_{T} (GeV);baryon sign", {HistType::kTH3F, {{160, 1.075, 1.155}, {100, 0., 10.}, {2, -2., 2.}}}},
                                   {"cascadeMass", "Cascades after Lambda cut;M_{#Lambda#pi} (GeV);p_{T} (GeV);baryon sign", {HistType::kTH3F, {{400, 1.25, 1.45}, {100, 0., 10.}, {2, -2., 2.}}}},
                                   {"lambdaLambda", "Lambda Lambda;M (GeV);p_{T} (GeV);baryon sign", {HistType::kTH3F, {{400, 2.22, 2.42}, {100, 0., 10.}, {2, -2., 2.}}}},
                                   {"lambdaPiXi", "Lambda pion Xi;M (GeV);p_{T} (GeV);baryon sign", {HistType::kTH3F, {{500, 2.55, 2.80}, {100, 0., 10.}, {2, -2., 2.}}}},
                                   {"proxyMass", "Proxy leg;M (GeV);M_{#Lambda#pi} (GeV)", {HistType::kTH2F, {{500, 2.55, 2.80}, {200, 1.25, 1.45}}}},
                                 }};

  using V0s = soa::Join<aod::V0CollRefs, aod::V0Cores, aod::V0Extras>;
  using Cascades = soa::Join<aod::CascCollRefs, aod::CascCores, aod::CascExtras>;
  using Vector = ROOT::Math::PxPyPzMVector;

  struct Candidate {
    Vector p;
    std::array<int, 3> ids{-1, -1, -1};
    int sign = 0;
  };

  // Charge class is +1 for matter, -1 for antimatter and 0 for opposite signs.
  template <bool IsCascade>
  void fillPair(Vector const& first, Vector const& second, int charge, float cent)
  {
    auto pair = first + second;
    if (std::abs(pair.Rapidity()) >= maxY) {
      return;
    }
    // Rotating the second leg by pi preserves energy, pz and pair rapidity.
    auto rotated = first + Vector(-second.Px(), -second.Py(), second.Pz(), second.M());
    if constexpr (IsCascade) {
      hist.fill(HIST("lambdaPiXiCent"), pair.M(), pair.Pt(), cent, charge, second.M());
      hist.fill(HIST("lambdaPiXiRotated"), rotated.M(), rotated.Pt(), cent, charge, second.M());
      if (charge == 0) {
        hist.fill(HIST("lambdaPiXiOS"), pair.M(), pair.Pt());
        hist.fill(HIST("proxyMassOS"), pair.M(), second.M());
      } else {
        hist.fill(HIST("lambdaPiXi"), pair.M(), pair.Pt(), charge);
        hist.fill(HIST("proxyMass"), pair.M(), second.M());
      }
    } else {
      hist.fill(HIST("lambdaLambdaCent"), pair.M(), pair.Pt(), cent, charge);
      hist.fill(HIST("lambdaLambdaRotated"), rotated.M(), rotated.Pt(), cent, charge);
      if (charge == 0) {
        hist.fill(HIST("lambdaLambdaOS"), pair.M(), pair.Pt());
      } else {
        hist.fill(HIST("lambdaLambda"), pair.M(), pair.Pt(), charge);
      }
    }
  }

  template <bool IsCascade>
  void pairCandidates(std::vector<Candidate> const& candidates, float cent)
  {
    for (std::size_t i = 0; i < candidates.size(); ++i) {
      auto const& [a, ids, sign] = candidates[i];
      for (std::size_t j = i + 1; j < candidates.size(); ++j) {
        auto const& other = candidates[j];
        bool opposite = other.sign != sign;
        if (opposite && !includeOppositeSign) {
          continue;
        }
        if (std::any_of(ids.begin(), ids.end(), [&](int id) {
              return id >= 0 && std::find(other.ids.begin(), other.ids.end(), id) != other.ids.end();
            })) {
          continue;
        }
        if constexpr (IsCascade) {
          // Use the better Xi tag once, leaving the other Lambda-pion mass free.
          auto tag = a;
          auto proxy = other.p;
          if (std::abs(proxy.M() - MassXiMinus) < std::abs(tag.M() - MassXiMinus)) {
            std::swap(tag, proxy);
          }
          if (std::abs(tag.M() - MassXiMinus) > xiWindow) {
            continue;
          }
          tag.SetM(MassXiMinus);
          fillPair<true>(tag, proxy, opposite ? 0 : sign, cent);
        } else {
          fillPair<false>(a, other.p, opposite ? 0 : sign, cent);
        }
      }
    }
  }

  bool accepted(float z, int sel) const
  {
    return std::abs(z) <= maxZ.value && (!requireSel8.value || sel == 1);
  }

  void select(std::vector<Candidate>& selected, Vector const& p, std::array<int, 3> ids, int sign, float mass)
  {
    if (ids[0] < 0 || ids[1] < 0) {
      return;
    }
    if (ids[2] < 0) {
      hist.fill(HIST("lambdaMass"), mass, p.Pt(), sign);
    }
    if (std::abs(mass - MassLambda) >= lambdaWindow) {
      return;
    }
    if (ids[2] >= 0) {
      hist.fill(HIST("cascadeMass"), p.M(), p.Pt(), sign);
    }
    selected.push_back({.p = p, .ids = ids, .sign = sign});
  }

  template <bool Train, typename Vs, typename Cs>
  void analyze(float z, float cent, int sel, Vs const& vs, Cs const& cs)
  {
    hist.fill(HIST("events"), cent, z, sel);
    if (!accepted(z, sel)) {
      return;
    }
    hist.fill(HIST("selectedEvents"), cent);
    auto keys = [](auto const& c, int bach) {
      if constexpr (Train) {
        return std::array<int, 3>{c.posTrackId(), c.negTrackId(), bach};
      } else {
        return std::array<int, 3>{c.posTrackExtraId(), c.negTrackExtraId(), bach};
      }
    };
    std::vector<Candidate> selected;
    for (auto const& v : vs) {
      for (int sign : {-1, 1}) {
        select(selected, Vector(v.px(), v.py(), v.pz(), MassLambda), keys(v, -1), sign, sign > 0 ? v.mLambda() : v.mAntiLambda());
      }
    }
    pairCandidates<false>(selected, cent);
    selected.clear();
    for (auto const& c : cs) {
      int bach = -1;
      if constexpr (Train) {
        bach = c.bachelorId();
      } else {
        bach = c.bachTrackExtraId();
      }
      if (bach >= 0) {
        select(selected, Vector(c.px(), c.py(), c.pz(), c.mXi()), keys(c, bach), -c.sign(), c.mLambda());
      }
    }
    pairCandidates<true>(selected, cent);
  }

  void processTrain(soa::Join<aod::Collisions, aod::CentFT0Cs, aod::EvSels>::iterator const& col, soa::Join<aod::V0Indices, aod::V0Cores> const& vs, soa::Join<aod::CascIndices, aod::CascCores> const& cs)
  {
    analyze<true>(col.posZ(), col.centFT0C(), static_cast<int>(col.sel8()), vs, cs);
  }
  PROCESS_SWITCH(DerivedHyperonPairs, processTrain, "Run alongside strangenessbuilder", false);

  void processFull(soa::Join<aod::StraCollisions, aod::StraCents, aod::StraEvSels>::iterator const& col, V0s const& vs, Cascades const& cs)
  {
    analyze<false>(col.posZ(), col.centFT0C(), static_cast<int>(col.sel8()), vs, cs);
  }
  PROCESS_SWITCH(DerivedHyperonPairs, processFull, "Derived with FT0C and sel8", false);

  void processDerived(aod::StraCollisions::iterator const& col, V0s const& vs, Cascades const& cs)
  {
    analyze<false>(col.posZ(), -1.f, -1, vs, cs);
  }
  PROCESS_SWITCH(DerivedHyperonPairs, processDerived, "Standard strangeness derived tables", true);

  void processSkim(aod::HypCandidates const& rows)
  {
    std::vector<Candidate> lambdas, cascades;
    float cent = -1.f;
    auto finishEvent = [&]() {
      pairCandidates<false>(lambdas, cent);
      pairCandidates<true>(cascades, cent);
      lambdas.clear();
      cascades.clear();
    };
    for (auto const& row : rows) {
      // Consume boundaries before any cuts, including cuts on the first row.
      if (row.firstInEvent() != 0) {
        finishEvent();
        cent = row.centrality();
      }
      if (!accepted(row.posZ(), row.sel8Flag())) {
        continue;
      }
      bool casc = row.bachKey() >= 0;
      select(casc ? cascades : lambdas, Vector(row.px(), row.py(), row.pz(), casc ? row.lambdaPiMass() : MassLambda),
             {row.posKey(), row.negKey(), row.bachKey()}, row.baryonSign(), row.lambdaMass());
    }
    finishEvent();
  }
  PROCESS_SWITCH(DerivedHyperonPairs, processSkim, "Compact hyperon skim", false);

  void init(InitContext const&)
  {
    if (includeOppositeSign) {
      hist.add("lambdaLambdaOS", "Lambda anti-Lambda;M (GeV);p_{T} (GeV)", HistType::kTH2F, {{400, 2.22, 2.42}, {100, 0., 10.}});
      hist.add("lambdaPiXiOS", "Opposite-sign Lambda pion Xi;M (GeV);p_{T} (GeV)", HistType::kTH2F, {{500, 2.55, 2.80}, {100, 0., 10.}});
      hist.add("proxyMassOS", "Opposite-sign proxy;M (GeV);M_{#Lambda#pi} (GeV)", HistType::kTH2F, {{500, 2.55, 2.80}, {200, 1.25, 1.45}});
    }
    AxisSpec cent{21, -5., 100., "FT0C (%)"};
    AxisSpec pt{100, 0., 10., "Pair p_{T} (GeV)"};
    AxisSpec charge{3, -1.5, 1.5, "Charge class"};
    if (!doprocessSkim) {
      hist.add("events", "Input collisions;FT0C (%);PV z (cm);sel8", HistType::kTH3D, {{102, -1., 101.}, {80, -20., 20.}, {3, -1.5, 1.5}});
      hist.add("selectedEvents", "Selected collisions", HistType::kTH1D, {cent});
    }
    std::vector<AxisSpec> ll{{400, 2.22, 2.42, "M (GeV)"}, pt, cent, charge};
    std::vector<AxisSpec> lx{{500, 2.55, 2.80, "M (GeV)"}, pt, cent, charge, {200, 1.25, 1.45, "M_{#Lambda#pi} (GeV)"}};
    hist.add("lambdaLambdaCent", "Lambda Lambda", HistType::kTHnSparseF, ll);
    hist.add("lambdaLambdaRotated", "Rotated Lambda Lambda", HistType::kTHnSparseF, ll);
    hist.add("lambdaPiXiCent", "Lambda pion Xi", HistType::kTHnSparseF, lx);
    hist.add("lambdaPiXiRotated", "Rotated Lambda pion Xi", HistType::kTHnSparseF, lx);
    if (requireSel8 && doprocessDerived) {
      LOGF(fatal, "Use processFull for derived input with sel8");
    }
    const std::array modes{doprocessDerived.value, doprocessFull.value, doprocessTrain.value, doprocessSkim.value};
    if (std::count(modes.begin(), modes.end(), true) != 1) {
      LOGF(fatal, "Enable exactly one hyperon pair input mode");
    }
  }
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<DerivedHyperonPairs>(cfgc)};
}
