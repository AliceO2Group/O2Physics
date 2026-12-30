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
// Convert reduced MC events from version 001 to version 002.

#include "PWGDQ/DataModel/ReducedInfoTables.h"

#include <Framework/AnalysisTask.h>
#include <Framework/runDataProcessing.h>

#include <cstdint>

using namespace o2;
using namespace o2::framework;

struct ReducedMCEventConverter001To002 {
  Produces<aod::ReducedMCEvents_002> events002;

  void process(aod::ReducedMCEvents_001 const& events)
  {
    for (const auto& event : events) {
      events002(event.generatorsID(), event.mcPosX(), event.mcPosY(), event.mcPosZ(),
                event.t(), event.weight(), event.impactParameter(), event.centFT0C(),
                event.multMCNParticlesEta05(), event.multMCNParticlesEta08(), event.multMCNParticlesEta10(), uint64_t{0});
    }
  }
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<ReducedMCEventConverter001To002>(cfgc)};
}
