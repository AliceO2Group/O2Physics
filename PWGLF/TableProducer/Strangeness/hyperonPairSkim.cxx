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

using namespace o2;
using namespace o2::framework;

struct HyperonPairSkim {
  HistogramRegistry hist{"hist", {
                                   {"events", "Input collisions;FT0C (%);PV z (cm);sel8", {HistType::kTH3D, {{102, -1., 101.}, {80, -20., 20.}, {3, -1.5, 1.5}}}},
                                 }};
  Produces<aod::HypCandidates> candidates;
  Configurable<float> skimWindow{"skimWindow", 0.015f, "Lambda mass half width (GeV)"};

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
    bool first = true;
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
        candidates(first, col.posZ(), cent, sel, sign, mass, proxy, c.px(), c.py(), c.pz(), pos, neg, bach,
                   std::hypot(c.x(), c.y()), cosine, c.dcaV0daughters(), dca);
        first = false;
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
