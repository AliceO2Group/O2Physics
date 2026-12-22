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
///
/// \file alice3Efficiency.cxx
///
/// \brief This task produces the efficiency
///
/// \author Nicolò Jacazio, Universita del Piemonte Orientale (IT)
/// \since  May 27, 2025
///

#include "ALICE3/DataModel/tracksAlice3.h"

#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/InitContext.h>
#include <Framework/runDataProcessing.h>

#include <TEfficiency.h>
#include <THashList.h>
#include <TString.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <string>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;

using Alice3Tracks = soa::Join<aod::Tracks, o2::aod::McTrackLabels, aod::TracksExtraA3>;

struct alice3Efficiency {
  Configurable<std::vector<int>> pdgCodes{"pdgCodes", {211}, "List of PDG codes to consider for efficiency calculation"};
  OutputObj<THashList> outList{"output"};
  struct : ConfigurableGroup {
    std::string prefix = "selections"; // JSON group name
    Configurable<std::pair<float, float>> etaRange{"etaRange", {-5.f, 5.f}, "Eta range for efficiency calculation"};
    Configurable<bool> requirePhysicalPrimary{"requirePhysicalPrimary", true, "Require physical primary for efficiency calculation"};
    Configurable<std::pair<float, float>> radiusRange{"radiusRange", {0.f, 1000.f}, "radius range for efficiency calculation (mm)"};
    Configurable<int> minHits{"minHits", 0, "Minimum number of hits for efficiency calculation"};
  } cfgSelections;

  struct : ConfigurableGroup {
    std::string prefix = "binning"; // JSON group name
    Configurable<std::array<float, 3>> pt{"pt", {500, 0, 100}, "pT binning (GeV/c)"};
    Configurable<std::array<float, 3>> eta{"eta", {100, -5, 5}, "eta binning"};
    Configurable<std::array<float, 3>> radius{"radius", {100, 0, 200}, "radius binning (mm)"};
  } cfgBinning;

  std::map<int, TEfficiency*> effVsPt;
  std::map<int, TEfficiency*> effVsEta;
  std::map<int, TEfficiency*> effVsRadius;
  void init(o2::framework::InitContext&)
  {
    outList.setObject(new THashList);
    auto createEff = [&](const char* baseName, const char* axisTitle, int pdg, float nBins, float min, float max) {
      auto eff = new TEfficiency(Form("%s_pdg%d", baseName, pdg),
                                 Form("Efficiency for PDG %d; %s; Efficiency", pdg, axisTitle),
                                 static_cast<int>(nBins), min, max);
      outList->Add(eff);
      return eff;
    };
    for (auto pdg : pdgCodes.value) {
      effVsPt[pdg] = createEff("efficiency", "p_{T} (GeV/c)", pdg, cfgBinning.pt.value[0], cfgBinning.pt.value[1], cfgBinning.pt.value[2]);
      effVsEta[pdg] = createEff("efficiency_eta", "#eta", pdg, cfgBinning.eta.value[0], cfgBinning.eta.value[1], cfgBinning.eta.value[2]);
      effVsRadius[pdg] = createEff("efficiency_radius", "radius (mm)", pdg, cfgBinning.radius.value[0], cfgBinning.radius.value[1], cfgBinning.radius.value[2]);
    }
  }

  void process(Alice3Tracks const& tracks,
               aod::McParticles const& mcParticles)
  {
    std::map<int, std::vector<int64_t>> pdgIndices;

    static constexpr float cmToMm = 10.f;
    // Lambda function to select particles after all cuts
    auto isParticleSelected = [&](const o2::aod::McParticle& p) {
      if (cfgSelections.requirePhysicalPrimary.value) {
        if (!p.isPhysicalPrimary()) {
          return false;
        }
      } else {
        if (p.isPhysicalPrimary()) {
          return false;
        }
      }
      if (p.eta() < cfgSelections.etaRange.value.first) {
        return false;
      }
      if (p.eta() > cfgSelections.etaRange.value.second) {
        return false;
      }
      if (std::hypot(p.vx(), p.vy()) * cmToMm < cfgSelections.radiusRange.value.first) {
        return false;
      }
      if (std::hypot(p.vx(), p.vy()) * cmToMm > cfgSelections.radiusRange.value.second) {
        return false;
      }
      if (std::find(pdgCodes.value.begin(), pdgCodes.value.end(), p.pdgCode()) == pdgCodes.value.end()) {
        return false;
      }
      return true;
    };
    for (const auto& track : tracks) {
      if (track.nSiliconHits() < cfgSelections.minHits.value) {
        continue;
      }
      if (!track.has_mcParticle()) {
        continue;
      }
      const auto& mcParticle = track.mcParticle();
      if (!isParticleSelected(mcParticle)) {
        continue;
      }
      pdgIndices[mcParticle.pdgCode()].push_back(mcParticle.globalIndex());
    }

    for (auto& mc : mcParticles) {
      if (!effVsPt.contains(mc.pdgCode())) {
        continue;
      }
      if (!isParticleSelected(mc)) {
        continue;
      }
      std::vector<int64_t>& indices = pdgIndices[mc.pdgCode()];
      // Fill efficiency histogram
      const bool found = std::find(indices.begin(), indices.end(), mc.globalIndex()) != indices.end();
      effVsPt[mc.pdgCode()]->Fill(found, mc.pt());
      effVsEta[mc.pdgCode()]->Fill(found, mc.eta());
      static constexpr float ptThr = 0.02f;
      if (mc.pt() > ptThr) {
        effVsRadius[mc.pdgCode()]->Fill(found, std::hypot(mc.vx(), mc.vy()) * cmToMm);
      }
    }
  }
};

WorkflowSpec defineDataProcessing(ConfigContext const& ctx)
{
  return WorkflowSpec{adaptAnalysisTask<alice3Efficiency>(ctx)};
}
