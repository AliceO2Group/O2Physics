// Copyright 2019-2026 CERN and copyright holders of ALICE O2.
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
/// \file dqPhotonSkimmer.cxx
/// \brief Writes the PCM photons of the PWG-EM photon-conversion-builder into the DQ skimmed data model.
/// \author Isabel Kantak, Ana Marin a.marin@gsi.de
///
/// Runs in the same workflow as table-maker-with-assoc (or table-maker). It reads ReducedEventsInfo, which the
/// DQ table-maker writes for every skimmed event (one row per ReducedEvents row, holding the AO2D collision
/// index), rebuilds the AO2D -> ReducedEvents index map from it, and writes one ReducedPhotons row for each
/// photon whose collision was kept by DQ. Photons therefore share the DQ event selection and normalisation.
///
/// This is the only DQ workflow that depends on PWG-EM headers; the DQ table-maker is not modified.
///
/// Workflow (data):
///   o2-analysis-em-event-selection        (DEFAULT configuration = no cuts, see the guard below)
/// | o2-analysis-em-photon-conversion-builder
/// | o2-analysis-dq-table-maker-with-assoc
/// | o2-analysis-dq-photon-skimmer
/// plus the usual helper tasks. Add REDUCEDPHOTON and REDPHOTONLEG to the AOD writer configuration.

#include "PWGDQ/DataModel/ReducedInfoTables.h"
#include "PWGEM/PhotonMeson/DataModel/EventTables.h" // PMEvSels
#include "PWGEM/PhotonMeson/DataModel/gammaTables.h" // V0PhotonsKF, V0Legs, V0PhotonsPhiVPsi

#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/runDataProcessing.h>

#include <cstdint>
#include <unordered_map>

using namespace o2;
using namespace o2::framework;
using namespace o2::aod;

struct DqPhotonSkimmer {
  Produces<ReducedPhotons> photonTable;
  Produces<ReducedPhotonLegs> photonLegTable;

  Configurable<float> fConfigPhotonMinPt{"cfgPhotonMinPt", 0.f, "min photon pT for skimming (0: keep everything the EM builder accepted)"};
  Configurable<bool> fConfigFatalIfEMEventCut{"cfgFatalIfEMEventCut", true, "fatal if an event kept by DQ was rejected by em-event-selection (photons would be missing in that event)"};

  HistogramRegistry registry{"registry"};

  std::unordered_map<int64_t, int64_t> fCollIndexMap; // key: AO2D collision index, value: ReducedEvents row

  void init(InitContext&)
  {
    registry.add("hCounter", "photon skimming;;counts", HistType::kTH1D, {{5, 0.5, 5.5}});
    auto h = registry.get<TH1>(HIST("hCounter"));
    h->GetXaxis()->SetBinLabel(1, "DQ events");
    h->GetXaxis()->SetBinLabel(2, "DQ events rejected by EM ev. sel.");
    h->GetXaxis()->SetBinLabel(3, "EM photons");
    h->GetXaxis()->SetBinLabel(4, "photons in DQ events");
    h->GetXaxis()->SetBinLabel(5, "photons written");
  }

  void process(ReducedEventsInfo const& eventInfos,
               soa::Join<aod::Collisions, aod::PMEvSels> const& collisions,
               soa::Join<aod::V0PhotonsKF, aod::V0PhotonsPhiVPsi> const& pcmPhotons,
               aod::V0Legs const& /*v0legs*/)
  {
    // AO2D collision -> ReducedEvents row. ReducedEventsInfo is written row by row with ReducedEvents,
    // so its row index is the ReducedEvents index of the same data frame.
    fCollIndexMap.clear();
    fCollIndexMap.reserve(eventInfos.size());
    int64_t infoIdx = 0;
    for (auto const& info : eventInfos) {
      fCollIndexMap[info.collisionId()] = infoIdx++;
      registry.fill(HIST("hCounter"), 1.);

      // Guard: the EM builder only builds photons in events with PMEvSels::isSelected() == true.
      // em-event-selection with its default configuration selects every event. If EM event cuts were
      // switched on, some DQ events would silently have no photons and the per-event yield would be biased.
      auto const col = collisions.rawIteratorAt(info.collisionId());
      if (!col.isSelected()) {
        registry.fill(HIST("hCounter"), 2.);
        if (fConfigFatalIfEMEventCut) {
          LOG(fatal) << "Collision " << info.collisionId() << " is kept by the DQ skimming but rejected by em-event-selection: run em-event-selection with its default (pass-through) cuts";
        }
      }
    }
    if (fCollIndexMap.empty()) {
      return;
    }

    photonTable.reserve(pcmPhotons.size());
    photonLegTable.reserve(pcmPhotons.size());
    for (auto const& g : pcmPhotons) {
      registry.fill(HIST("hCounter"), 3.);
      auto const it = fCollIndexMap.find(g.collisionId()); // V0PhotonsKF::collisionId() is the AO2D collision index
      if (it == fCollIndexMap.end()) {
        continue; // event not kept by DQ
      }
      registry.fill(HIST("hCounter"), 4.);
      if (g.pt() < fConfigPhotonMinPt) {
        continue;
      }
      auto const pos = g.posTrack_as<aod::V0Legs>();
      auto const ele = g.negTrack_as<aod::V0Legs>();
      photonTable(it->second, g.px(), g.py(), g.pz(), g.vx(), g.vy(), g.vz(),
                  g.mGamma(), g.dcaXYtopv(), g.dcaZtopv(), g.cospa(), g.cospaXY(), g.cospaRZ(), g.pca(),
                  g.alpha(), g.qtarm(), g.chiSquareNDF(), g.phiv(), g.psipair());
      photonLegTable(pos.px(), pos.py(), pos.pz(), ele.px(), ele.py(), ele.pz(),
                     pos.tpcNSigmaEl(), ele.tpcNSigmaEl(), pos.detectorMap(), ele.detectorMap(),
                     pos.trackId(), ele.trackId(),
                     pos.dcaXY(), pos.dcaZ(),
                     pos.tpcNClsFindable(), pos.tpcNClsFindableMinusFound(), pos.tpcNClsFindableMinusCrossedRows(), pos.tpcNClsShared(),
                     pos.tpcChi2NCl(), pos.tpcInnerParam(), pos.tpcSignal(), pos.tpcNSigmaPi(),
                     pos.itsClusterSizes(), pos.itsChi2NCl(),
                     ele.dcaXY(), ele.dcaZ(),
                     ele.tpcNClsFindable(), ele.tpcNClsFindableMinusFound(), ele.tpcNClsFindableMinusCrossedRows(), ele.tpcNClsShared(),
                     ele.tpcChi2NCl(), ele.tpcInnerParam(), ele.tpcSignal(), ele.tpcNSigmaPi(),
                     ele.itsClusterSizes(), ele.itsChi2NCl());
      registry.fill(HIST("hCounter"), 5.);
    }
  }
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<DqPhotonSkimmer>(cfgc, TaskName{"dq-photon-skimmer"})};
}
