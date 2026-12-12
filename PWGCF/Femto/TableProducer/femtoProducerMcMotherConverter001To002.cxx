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

/// \file femtoProducerMcMotherConverter001To002.cxx
/// \brief Task that converts FMcMothers_001 to FMcMothers_002
/// FMcMothers_002 additionally stores the pdg code of the mother of the mother, which is not available in old
/// derived data: it is filled with 0 (the value used for "no grandmother"), so analyses relying on it are not
/// meaningful for converted data.
/// \author Anton Riedel, TU München, anton.riedel@cern.ch

#include "PWGCF/Femto/DataModel/FemtoTables.h"

#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/runDataProcessing.h>

struct FemtoProducerMcMotherConverter001To002 {

  o2::framework::Produces<o2::aod::FMcMothers_002> producedMothers;

  static constexpr int UnknownGrandMotherPdgCode = 0;

  void process(o2::aod::FMcMothers_001::iterator const& motherOld)
  {
    producedMothers(motherOld.origin(),
                    motherOld.pdgCode(),
                    motherOld.signedPt(),
                    motherOld.eta(),
                    motherOld.phi(),
                    UnknownGrandMotherPdgCode);
  }
};

o2::framework::WorkflowSpec defineDataProcessing(o2::framework::ConfigContext const& context)
{
  o2::framework::WorkflowSpec workflow{o2::framework::adaptAnalysisTask<FemtoProducerMcMotherConverter001To002>(context)};
  return workflow;
}
