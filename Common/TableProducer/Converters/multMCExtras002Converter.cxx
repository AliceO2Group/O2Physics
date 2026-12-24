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

#include "Common/DataModel/Multiplicity.h"

#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/runDataProcessing.h>

using namespace o2;
using namespace o2::framework;

struct MultMCExtras002Converter {
  Produces<aod::MultMCExtras_002> multMCExtras_002;
  void process(aod::MultMCExtras_001 const& multMCExtras_001)
  {
    multMCExtras_002.reserve(multMCExtras_001.size());
    for (const auto& r : multMCExtras_001) {
      multMCExtras_002(r.multMCFT0A(), r.multMCFT0C(), r.multMCFV0A(), r.multMCFDDA(), r.multMCFDDC(),
                       r.multMCNParticlesEta05(),
                       r.multMCNParticlesEta08(),
                       r.multMCNParticlesEta10(),
                       r.multMCPVz(),
                       0,  // multMCMFT not available in MultMCExtras_001
                       0); // multMCFT0AOuter not available in MultMCExtras_001;
    }
  }
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{
    adaptAnalysisTask<MultMCExtras002Converter>(cfgc)};
}
