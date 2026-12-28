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
#include "PWGLF/DataModel/LFStrangenessTables.h"

#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/runDataProcessing.h>

using namespace o2;
using namespace o2::framework;

// Converts V0 version 002 to 003
struct stramccollmultconverter3 {
  Produces<aod::StraMCCollMults_003> straMCCollMults_003;

  void process(aod::StraMCCollMults_002 const& straMCcolls)
  {
    straMCCollMults_003.reserve(straMCcolls.size());
    for (auto& straMCcoll : straMCcolls) {
      straMCCollMults_003(straMCcoll.multMCFT0A(),
                          straMCcoll.multMCFT0C(),
                          -1., // dummy value multMCFT0AOuter
                          straMCcoll.multMCFV0A(),
                          straMCcoll.multMCFDDA(),
                          straMCcoll.multMCFDDC(),
                          straMCcoll.multMCNParticlesEta05(),
                          straMCcoll.multMCNParticlesEta08(),
                          straMCcoll.multMCNParticlesEta10(),
                          -1., // dummy value multMCMFT
                          straMCcoll.totalMultMCParticles());
    }
  }
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{
    adaptAnalysisTask<stramccollmultconverter3>(cfgc)};
}
