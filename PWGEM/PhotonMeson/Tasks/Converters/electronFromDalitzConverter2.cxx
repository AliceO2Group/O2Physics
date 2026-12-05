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

#include "PWGEM/PhotonMeson/DataModel/gammaTables.h"

#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/runDataProcessing.h>

using namespace o2;
using namespace o2::aod;
using namespace o2::framework;

struct electronFromDalitzConverter2 {
  Produces<aod::EMPrimaryElectronsFromDalitz_002> electron_002;

  void process(aod::EMPrimaryElectronsFromDalitz_001 const& tracks)
  {
    constexpr float missingTPCNsigma = -999.f;
    electron_002.reserve(tracks.size());
    for (const auto& track : tracks) {
      // Version 1 did not store kaon or proton PID responses.
      electron_002(track.collisionId(),
                   track.trackId(),
                   track.sign(),
                   track.pt(),
                   track.eta(),
                   track.phi(),
                   track.dcaXY(),
                   track.dcaZ(),
                   track.cYY(),
                   track.cZY(),
                   track.cZZ(),
                   track.tpcNClsFindable(),
                   track.tpcNClsFindableMinusFound(),
                   track.tpcNClsFindableMinusCrossedRows(),
                   track.tpcNClsShared(),
                   track.tpcChi2NCl(),
                   track.tpcInnerParam(),
                   track.tpcSignal(),
                   track.tpcNSigmaEl(),
                   track.tpcNSigmaPi(),
                   missingTPCNsigma,
                   missingTPCNsigma,
                   track.beta(),
                   track.tofNSigmaEl(),
                   track.itsClusterSizes(),
                   track.itsChi2NCl(),
                   track.tofChi2(),
                   track.detectorMap());
    }
  }
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<electronFromDalitzConverter2>(cfgc, TaskName{"electronFromDalitz-converter2"})};
}
