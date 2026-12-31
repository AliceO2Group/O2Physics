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
/// \brief Compact candidate skim for local Lambda Lambda and Lambda pion Xi analysis.
#include "PWGLF/DataModel/LFHyperonPairs.h"
#include "PWGLF/DataModel/LFStrangenessTables.h"

#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"

#include <CommonConstants/PhysicsConstants.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/runDataProcessing.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

using namespace o2;
using namespace o2::framework;

struct HyperonPairSkim {
  HistogramRegistry hist{"hist", {
                                   {"events", "Input collisions;FT0C (%);PV z (cm);sel8", {HistType::kTH3D, {{102, -1., 101.}, {80, -20., 20.}, {3, -1.5, 1.5}}}},
                                 }};
  Produces<aod::HypCandidates> candidates;
  Configurable<float> skimWindow{"skimWindow", 0.015f, "Lambda mass half width (GeV)"};

  Configurable<bool> pairsOnly{"pairsOnly", false, "Keep only candidates with a disjoint partner of either sign"};
  Configurable<float> maxLambdaPairMass{"maxLambdaPairMass", 2.30f, "Upper Lambda pair mass for same event or pi rotation (GeV)"};
  Configurable<float> maxLambdaPairY{"maxLambdaPairY", 0.55f, "Maximum absolute Lambda pair rapidity"};

  struct Row {
    std::array<int, 3> keys{-1, -1, -1};
    int sign = 0;
    float mass = 0.f;
    float proxy = 0.f;
    float px = 0.f;
    float py = 0.f;
    float pz = 0.f;
    float radius = 0.f;
    float cosine = 0.f;
    float v0Dca = 0.f;
    float cascDca = 0.f;
    bool keep = false;

    double energy() const
    {
      return std::hypot(std::hypot(static_cast<double>(px), py), std::hypot(static_cast<double>(pz), constants::physics::MassLambda));
    }
  };

  bool acceptPair(Row const& a, Row const& b) const
  {
    if ((a.keys[2] < 0) != (b.keys[2] < 0)) {
      return false;
    }
    for (int key : a.keys) {
      if (key >= 0 && std::find(b.keys.begin(), b.keys.end(), key) != b.keys.end()) {
        return false;
      }
    }
    if (a.keys[2] >= 0) {
      return true; // Do not constrain the Lambda-pion proxy or the Xi tag.
    }
    const double energy = a.energy() + b.energy();
    const double pz = static_cast<double>(a.pz) + b.pz;
    if (std::abs(pz) >= energy * std::tanh(maxLambdaPairY.value)) {
      return false;
    }
    // pi rotation changes only the sign of the transverse dot product.
    const double ax = a.px;
    const double ay = a.py;
    const double bx = b.px;
    const double by = b.py;
    const double maxPt2 = ax * ax + ay * ay + bx * bx + by * by + 2. * std::abs(ax * bx + ay * by);
    return energy * energy - pz * pz - maxPt2 < static_cast<double>(maxLambdaPairMass.value) * maxLambdaPairMass.value;
  }

  void init(InitContext const&)
  {
    const std::array modes{doprocessDerived.value, doprocessTrain.value, doprocessMinimal.value};
    if (std::count(modes.begin(), modes.end(), true) != 1) {
      LOGF(fatal, "Enable exactly one hyperon skim input mode");
    }
  }

  template <bool Derived, typename Collision, typename V0s, typename Cascades>
  void skim(Collision const& col, V0s const& v0s, Cascades const& cascades, float cent, int sel)
  {
    hist.fill(HIST("events"), cent, col.posZ(), sel);
    std::vector<Row> rows;
    bool first = true;
    auto write = [&](Row const& r) {
      candidates(first, col.posZ(), cent, sel, r.sign, r.mass, r.proxy, r.px, r.py, r.pz,
                 r.keys[0], r.keys[1], r.keys[2], r.radius, r.cosine, r.v0Dca, r.cascDca);
      first = false;
    };
    auto store = [&](auto const& c, int sign, float mass, float proxy, int bach, float cosine, float dca) {
      if (std::abs(mass - constants::physics::MassLambda) >= skimWindow) {
        return;
      }
      int pos = -1;
      int neg = -1;
      if constexpr (Derived) {
        pos = c.posTrackExtraId();
        neg = c.negTrackExtraId();
      } else {
        pos = c.posTrackId();
        neg = c.negTrackId();
      }
      if (pos >= 0 && neg >= 0) {
        Row row{.keys = {pos, neg, bach}, .sign = sign, .mass = mass, .proxy = proxy, .px = c.px(), .py = c.py(), .pz = c.pz(), .radius = std::hypot(c.x(), c.y()), .cosine = cosine, .v0Dca = c.dcaV0daughters(), .cascDca = dca};
        if (!pairsOnly) {
          write(row);
          return;
        }
        for (auto& previous : rows) {
          if (acceptPair(previous, row)) {
            previous.keep = true;
            row.keep = true;
          }
        }
        rows.push_back(row);
      }
    };
    for (auto const& v : v0s) {
      store(v, 1, v.mLambda(), 0.f, -1, v.v0cosPA(), -1.f);
      store(v, -1, v.mAntiLambda(), 0.f, -1, v.v0cosPA(), -1.f);
    }
    for (auto const& c : cascades) {
      int bach = -1;
      if constexpr (Derived) {
        bach = c.bachTrackExtraId();
      } else {
        bach = c.bachelorId();
      }
      if (bach >= 0) {
        store(c, -c.sign(), c.mLambda(), c.mXi(), bach, c.casccosPA(col.posX(), col.posY(), col.posZ()), c.dcacascdaughters());
      }
    }
    for (auto const& row : rows) {
      if (row.keep) {
        write(row);
      }
    }
  }

  using V0s = soa::Join<aod::V0CollRefs, aod::V0Cores, aod::V0Extras>;
  using Cascades = soa::Join<aod::CascCollRefs, aod::CascCores, aod::CascExtras>;

  void processDerived(soa::Join<aod::StraCollisions, aod::StraCents, aod::StraEvSels>::iterator const& col, V0s const& vs, Cascades const& cs)
  {
    skim<true>(col, vs, cs, col.centFT0C(), static_cast<int>(col.sel8()));
  }
  PROCESS_SWITCH(HyperonPairSkim, processDerived, "Strangeness derived Run 3", true);

  void processMinimal(aod::StraCollisions::iterator const& col, V0s const& vs, Cascades const& cs)
  {
    skim<true>(col, vs, cs, -1.f, -1);
  }
  PROCESS_SWITCH(HyperonPairSkim, processMinimal, "Derived without centrality or event flags", false);

  void processTrain(soa::Join<aod::Collisions, aod::CentFT0Cs, aod::EvSels>::iterator const& col, soa::Join<aod::V0Indices, aod::V0Cores> const& vs, soa::Join<aod::CascIndices, aod::CascCores> const& cs)
  {
    skim<false>(col, vs, cs, col.centFT0C(), static_cast<int>(col.sel8()));
  }
  PROCESS_SWITCH(HyperonPairSkim, processTrain, "Run 3 alongside strangenessbuilder", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<HyperonPairSkim>(cfgc)};
}
