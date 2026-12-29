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

// Converts Stra Cents from 002 to 003
struct stracentconverter3 {
  Produces<aod::StraCents_003> straCents_003;

  void process(aod::StraCents_002 const& straCents_002)
  {
    straCents_003.reserve(straCents_002.size());
    for (auto& values : straCents_002) {
      straCents_003(values.centFT0M(),
                    -999.0, /*dummy FT0MOuterA */
                    values.centFT0A(),
                    values.centFT0C(),
                    values.centFV0A(),
                    values.centFT0CVariant1(),
                    values.centFT0CVariant2(),
                    values.centMFT(),
                    values.centNGlobal(),
                    values.centNTPV());
    }
  }
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{
    adaptAnalysisTask<stracentconverter3>(cfgc)};
}
