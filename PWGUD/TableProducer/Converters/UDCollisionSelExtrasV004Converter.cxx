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

/// \file UDCollisionSelExtrasV004Converter.cxx
/// \brief Converts UDCollisionSelExtras table from version 000 to 004, 001 to 004, 002 to 004 and 003 to 004
/// \author Adam Matyja <adam.tomasz.matyja@cern.ch>

#include "PWGUD/DataModel/UDTables.h"

#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/InitContext.h>
#include <Framework/runDataProcessing.h>

using namespace o2;
using namespace o2::framework;

// Converts UDCollisions for version 000 to 004 and 001 to 004 and 002 to 004 and 003 to 004
struct UDCollisionSelExtrasV004Converter {
  Produces<o2::aod::UDCollisionSelExtras_004> udCollisionSelExtras_004;

  void init(InitContext const&)
  {
    if (!doprocessV000ToV004 && !doprocessV001ToV004 && !doprocessV002ToV004 && !doprocessV003ToV004) {
      LOGF(fatal, "Neither processV000ToV004 nor processV001ToV004 nor processV002ToV004 nor processV003ToV004 is enabled. Please choose one!");
    }
    if (static_cast<int>(doprocessV000ToV004) + static_cast<int>(doprocessV001ToV004) + static_cast<int>(doprocessV002ToV004) + static_cast<int>(doprocessV003ToV004) > 1) {
      LOGF(fatal, "More than one among processV000ToV004, processV001ToV004, processV002ToV004, processV003ToV004 is enabled. Please choose only one!");
    }
  }

  void processV000ToV004(o2::aod::UDCollisionSelExtras_000 const& collisions)
  {
    udCollisionSelExtras_004.reserve(collisions.size());

    for (const auto& collision : collisions) {

      udCollisionSelExtras_004(collision.chFT0A(),
                               collision.chFT0C(),
                               collision.chFDDA(),
                               collision.chFDDC(),
                               collision.chFV0A(),
                               0,    // dummy occupancy
                               0.0f, // dummy rate
                               0,    // dummy trs
                               0,    // dummy trofs
                               0,    // dummy hmpr
                               0,    // dummy tfb
                               0,    // dummy itsROFb
                               0,    // dummy sbp
                               0,    // dummy zVtxFT0vPV
                               0,    // dummy vtxITSTPC
                               0,    // dummy rct
                               0);   // dummy reco flags
    }
  }
  PROCESS_SWITCH(UDCollisionSelExtrasV004Converter, processV000ToV004, "process v000-to-v004 conversion", false);

  void processV001ToV004(o2::aod::UDCollisionSelExtras_001 const& collisions)
  {
    udCollisionSelExtras_004.reserve(collisions.size());

    for (const auto& collision : collisions) {

      udCollisionSelExtras_004(collision.chFT0A(),
                               collision.chFT0C(),
                               collision.chFDDA(),
                               collision.chFDDC(),
                               collision.chFV0A(),
                               collision.occupancyInTime(),
                               collision.hadronicRate(),
                               collision.trs(),
                               collision.trofs(),
                               collision.hmpr(),
                               0,  // dummy tfb
                               0,  // dummy itsROFb
                               0,  // dummy sbp
                               0,  // dummy zVtxFT0vPV
                               0,  // dummy vtxITSTPC
                               0,  // dummy rct
                               0); // dummy reco flags
    }
  }
  PROCESS_SWITCH(UDCollisionSelExtrasV004Converter, processV001ToV004, "process v001-to-v004 conversion", false);

  void processV002ToV004(o2::aod::UDCollisionSelExtras_002 const& collisions)
  {
    udCollisionSelExtras_004.reserve(collisions.size());

    for (const auto& collision : collisions) {

      udCollisionSelExtras_004(collision.chFT0A(),
                               collision.chFT0C(),
                               collision.chFDDA(),
                               collision.chFDDC(),
                               collision.chFV0A(),
                               collision.occupancyInTime(),
                               collision.hadronicRate(),
                               collision.trs(),
                               collision.trofs(),
                               collision.hmpr(),
                               collision.tfb(),
                               collision.itsROFb(),
                               collision.sbp(),
                               collision.zVtxFT0vPV(),
                               collision.vtxITSTPC(),
                               0,  // dummy rct
                               0); // dummy reco flags
    }
  }
  PROCESS_SWITCH(UDCollisionSelExtrasV004Converter, processV002ToV004, "process v002-to-v004 conversion", false);

  void processV003ToV004(o2::aod::UDCollisionSelExtras_003 const& collisions)
  {
    udCollisionSelExtras_004.reserve(collisions.size());

    for (const auto& collision : collisions) {

      udCollisionSelExtras_004(collision.chFT0A(),
                               collision.chFT0C(),
                               collision.chFDDA(),
                               collision.chFDDC(),
                               collision.chFV0A(),
                               collision.occupancyInTime(),
                               collision.hadronicRate(),
                               collision.trs(),
                               collision.trofs(),
                               collision.hmpr(),
                               collision.tfb(),
                               collision.itsROFb(),
                               collision.sbp(),
                               collision.zVtxFT0vPV(),
                               collision.vtxITSTPC(),
                               collision.rct_raw(),
                               0); // dummy reco flags
    }
  }
  PROCESS_SWITCH(UDCollisionSelExtrasV004Converter, processV003ToV004, "process v003-to-v004 conversion", true);
};

/// Spawn the extended table for UDCollisionSelExtras004 to avoid the call to the internal spawner and a consequent circular dependency
// struct UDCollisionSelExtrasSpawner {
//   Spawns<aod::UDCollisionSelExtras_004> udCollisionSelExtras_004;
// };

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{
    adaptAnalysisTask<UDCollisionSelExtrasV004Converter>(cfgc),
    //    adaptAnalysisTask<UDCollisionSelExtrasSpawner>(cfgc),
  };
}
