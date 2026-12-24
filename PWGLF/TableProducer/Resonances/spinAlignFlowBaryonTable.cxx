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

/// \file spinAlignFlowBaryonTable.cxx
/// \brief Derived-data producer for baryon spin studies, one process switch and one set of tables per species:
///        Lambda(1520) -> p K-, Delta(1232) -> p pi, Xi(1530)0 -> Xi- pi+, Xi(1820)- -> Lambda K-,
///        Sigma(1385)+- -> Lambda pi+-, Lambda(1115) -> p pi-
///        (and charge conjugates). Candidates are built in the analysis. An event is written only if it has the
///        species' trigger particle (proton, Xi or Lambda), to limit the derived-data size.
/// \author dukhishyam Mallick, dukhishyam.mallick@cern.ch

#include "PWGLF/DataModel/EPCalibrationTables.h"
#include "PWGLF/DataModel/LFSpinAlignFlowBaryonTables.h"
#include "PWGLF/DataModel/LFStrangenessTables.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/CCDB/RCTSelectionFlags.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CommonConstants/PhysicsConstants.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <cmath>
#include <cstdint>
#include <initializer_list>
#include <string>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::aod::rctsel;

struct SpinAlignFlowBaryonTable {

  Produces<aod::L1520Events> l1520Events;
  Produces<aod::L1520Tracks> l1520Tracks;
  Produces<aod::DeltaEvents> deltaEvents;
  Produces<aod::DeltaTracks> deltaTracks;
  Produces<aod::X1530Events> x1530Events;
  Produces<aod::X1530Pions> x1530Pions;
  Produces<aod::X1530Xis> x1530Xis;
  Produces<aod::X1820Events> x1820Events;
  Produces<aod::X1820Kaons> x1820Kaons;
  Produces<aod::X1820Lambdas> x1820Lambdas;
  Produces<aod::S1385Events> s1385Events;
  Produces<aod::S1385Pions> s1385Pions;
  Produces<aod::S1385Lambdas> s1385Lambdas;
  Produces<aod::LamEvents> lamEvents;
  Produces<aod::LamV0s> lamV0s;

  Configurable<float> cfgCutVertex{"cfgCutVertex", 10.0f, "Maximum |Vz| (cm)"};
  Configurable<float> cfgCentMin{"cfgCentMin", 0.0f, "Minimum FT0C centrality (%)"};
  Configurable<float> cfgCentMax{"cfgCentMax", 80.0f, "Maximum FT0C centrality (%)"};
  Configurable<int> cfgCutOccupancy{"cfgCutOccupancy", 2000, "Maximum track occupancy"};
  Configurable<bool> cfgUseRCT{"cfgUseRCT", true, "Apply RCT flag checker"};
  Configurable<std::string> cfgRCTLabel{"cfgRCTLabel", "CBT_hadronPID", "RCT flag checker label"};

  Configurable<float> cfgCutPt{"cfgCutPt", 0.15f, "Minimum track pT (GeV/c)"};
  Configurable<float> cfgCutEta{"cfgCutEta", 0.8f, "Maximum track |eta|"};
  Configurable<float> cfgCutDCAxy{"cfgCutDCAxy", 0.1f, "Maximum |DCAxy| (cm)"};
  Configurable<float> cfgCutDCAz{"cfgCutDCAz", 0.1f, "Maximum |DCAz| (cm)"};
  Configurable<int> cfgMinTPCCrossedRows{"cfgMinTPCCrossedRows", 70, "Minimum TPC crossed rows"};
  Configurable<int> cfgMinITSCls{"cfgMinITSCls", 5, "Minimum ITS clusters"};

  Configurable<float> cfgNSigmaTPCPr{"cfgNSigmaTPCPr", 3.0f, "Proton: maximum |n-sigma TPC|"};
  Configurable<float> cfgNSigmaTOFPr{"cfgNSigmaTOFPr", 3.0f, "Proton: maximum |n-sigma TOF|"};
  Configurable<float> cfgNSigmaTPCKa{"cfgNSigmaTPCKa", 3.0f, "Kaon: maximum |n-sigma TPC|"};
  Configurable<float> cfgNSigmaTOFKa{"cfgNSigmaTOFKa", 3.0f, "Kaon: maximum |n-sigma TOF|"};
  Configurable<float> cfgNSigmaTPCPi{"cfgNSigmaTPCPi", 3.0f, "Pion: maximum |n-sigma TPC|"};
  Configurable<float> cfgNSigmaTOFPi{"cfgNSigmaTOFPi", 3.0f, "Pion: maximum |n-sigma TOF|"};
  Configurable<float> cfgCutPtPr{"cfgCutPtPr", 0.3f, "Proton: minimum pT (GeV/c), suppresses protons knocked out of material"};
  Configurable<bool> cfgRequireTOF{"cfgRequireTOF", false, "Require a TOF hit above the species pT threshold"};
  Configurable<float> cfgPtTOFRequiredPr{"cfgPtTOFRequiredPr", 1.0f, "Proton: pT (GeV/c) above which TOF is required"};
  Configurable<float> cfgPtTOFRequiredKa{"cfgPtTOFRequiredKa", 0.5f, "Kaon: pT (GeV/c) above which TOF is required"};
  Configurable<float> cfgPtTOFRequiredPi{"cfgPtTOFRequiredPi", 0.5f, "Pion: pT (GeV/c) above which TOF is required"};
  Configurable<float> cfgV0CosPA{"cfgV0CosPA", 0.995f, "V0: minimum cosine of pointing angle"};
  Configurable<float> cfgV0Radius{"cfgV0Radius", 0.5f, "V0: minimum decay radius (cm)"};
  Configurable<float> cfgV0DCADaughters{"cfgV0DCADaughters", 1.0f, "V0: maximum DCA between daughters (sigma)"};
  Configurable<float> cfgV0DCAToPV{"cfgV0DCAToPV", 0.05f, "V0: minimum |DCA| of daughters to the PV (cm)"};
  Configurable<float> cfgV0CTau{"cfgV0CTau", 30.0f, "V0: maximum proper lifetime (cm)"};
  Configurable<float> cfgV0MassWindow{"cfgV0MassWindow", 0.03f, "V0: |M - M_Lambda| (GeV/c2), wide enough for sidebands"};
  Configurable<float> cfgV0K0sRejection{"cfgV0K0sRejection", 0.01f, "V0: reject |M(pi pi) - M_K0s| below this (GeV/c2)"};

  Configurable<float> cfgCascCosPA{"cfgCascCosPA", 0.97f, "Xi: minimum cosine of pointing angle (cascade and its V0)"};
  Configurable<float> cfgCascRadius{"cfgCascRadius", 0.5f, "Xi: minimum cascade decay radius (cm)"};
  Configurable<float> cfgCascV0Radius{"cfgCascV0Radius", 1.2f, "Xi: minimum V0 decay radius (cm)"};
  Configurable<float> cfgCascDCADaughters{"cfgCascDCADaughters", 1.0f, "Xi: maximum DCA between daughters (cascade and V0)"};
  Configurable<float> cfgCascDCAToPV{"cfgCascDCAToPV", 0.05f, "Xi: minimum |DCA| to PV of daughters and V0 (cm)"};
  Configurable<float> cfgCascLambdaWindow{"cfgCascLambdaWindow", 0.01f, "Xi: |M_V0 - M_Lambda| (GeV/c2)"};
  Configurable<float> cfgXiMassWindow{"cfgXiMassWindow", 0.03f, "Xi: |M - M_Xi| (GeV/c2), wide enough for sidebands"};

  // particle-by-particle output, to reduce the derived-data size (the event selection does not change)
  Configurable<bool> cfgFillL1520Proton{"cfgFillL1520Proton", true, "Lambda(1520): store protons"};
  Configurable<bool> cfgFillL1520Kaon{"cfgFillL1520Kaon", true, "Lambda(1520): store kaons"};
  Configurable<bool> cfgFillDeltaProton{"cfgFillDeltaProton", true, "Delta(1232): store protons"};
  Configurable<bool> cfgFillDeltaPion{"cfgFillDeltaPion", true, "Delta(1232): store pions"};
  Configurable<bool> cfgFillX1530Xi{"cfgFillX1530Xi", true, "Xi(1530): store Xi candidates"};
  Configurable<bool> cfgFillX1530Pion{"cfgFillX1530Pion", true, "Xi(1530): store pions"};
  Configurable<bool> cfgFillX1820Lambda{"cfgFillX1820Lambda", true, "Xi(1820): store Lambda candidates"};
  Configurable<bool> cfgFillX1820Kaon{"cfgFillX1820Kaon", true, "Xi(1820): store kaons"};

  Configurable<bool> cfgFillS1385Lambda{"cfgFillS1385Lambda", true, "Sigma(1385): store Lambda candidates"};
  Configurable<bool> cfgFillS1385Pion{"cfgFillS1385Pion", true, "Sigma(1385): store pions"};

  HistogramRegistry histos{"histos", {}, OutputObjHandlingPolicy::AnalysisObject};
  RCTFlagsChecker rctChecker;

  void init(InitContext&)
  {
    rctChecker.init(cfgRCTLabel.value, false, true);
    // species: 0 L(1520), 1 Delta, 2 Xi(1530), 3 Xi(1820), 4 Lambda, 5 Sigma(1385)
    histos.add("hEvents", "Events;stage (all, selected, stored);species", kTH2F, {{3, -0.5f, 2.5f}, {6, -0.5f, 5.5f}});
    histos.add("hCent", "Selected events;FT0C centrality (%);species", kTH2F, {{100, 0.0f, 100.0f}, {6, -0.5f, 5.5f}});
  }

  Filter vertexFilter = nabs(aod::collision::posZ) < cfgCutVertex;
  Filter centFilter = aod::cent::centFT0C >= cfgCentMin && aod::cent::centFT0C < cfgCentMax;

  using EventCandidates = soa::Filtered<soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Ms, aod::CentFT0Cs, aod::EPCalibrationTables>>;
  using TrackCandidates = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection,
                                    aod::pidTPCFullPr, aod::pidTPCFullKa, aod::pidTPCFullPi,
                                    aod::pidTOFFullPr, aod::pidTOFFullKa, aod::pidTOFFullPi>;

  template <typename T>
  bool isGoodEvent(T const& collision)
  {
    if (!collision.sel8()) {
      return false;
    }
    if (!collision.selection_bit(aod::evsel::kNoSameBunchPileup)) {
      return false;
    }
    if (!collision.selection_bit(aod::evsel::kIsGoodZvtxFT0vsPV)) {
      return false;
    }
    if (!collision.selection_bit(aod::evsel::kNoTimeFrameBorder)) {
      return false;
    }
    if (!collision.selection_bit(aod::evsel::kNoITSROFrameBorder)) {
      return false;
    }
    if (collision.trackOccupancyInTimeRange() >= cfgCutOccupancy) {
      return false;
    }
    if (cfgUseRCT && !rctChecker(collision)) {
      return false;
    }
    if (!collision.triggereventep()) {
      return false;
    }
    return true;
  }

  template <typename T>
  bool isGoodTrack(T const& track)
  {
    if (std::abs(track.eta()) >= cfgCutEta || track.pt() <= cfgCutPt) {
      return false;
    }
    if (std::abs(track.dcaXY()) >= cfgCutDCAxy || std::abs(track.dcaZ()) >= cfgCutDCAz) {
      return false;
    }
    if (!track.isGlobalTrack()) {
      return false;
    }
    if (!track.isPVContributor()) {
      return false;
    }
    if (track.tpcNClsCrossedRows() < cfgMinTPCCrossedRows) {
      return false;
    }
    if (track.itsNCls() < cfgMinITSCls) {
      return false;
    }
    return true;
  }

  template <typename T>
  bool isProton(T const& track)
  {
    if (track.pt() < cfgCutPtPr) {
      return false;
    }
    if (std::abs(track.tpcNSigmaPr()) > cfgNSigmaTPCPr) {
      return false;
    }
    if (cfgRequireTOF && track.pt() > cfgPtTOFRequiredPr && !track.hasTOF()) {
      return false;
    }
    if (track.hasTOF() && std::abs(track.tofNSigmaPr()) > cfgNSigmaTOFPr) {
      return false;
    }
    return true;
  }

  template <typename T>
  bool isKaon(T const& track)
  {
    if (std::abs(track.tpcNSigmaKa()) > cfgNSigmaTPCKa) {
      return false;
    }
    if (cfgRequireTOF && track.pt() > cfgPtTOFRequiredKa && !track.hasTOF()) {
      return false;
    }
    if (track.hasTOF() && std::abs(track.tofNSigmaKa()) > cfgNSigmaTOFKa) {
      return false;
    }
    return true;
  }

  template <typename T>
  bool isPion(T const& track)
  {
    if (std::abs(track.tpcNSigmaPi()) > cfgNSigmaTPCPi) {
      return false;
    }
    if (cfgRequireTOF && track.pt() > cfgPtTOFRequiredPi && !track.hasTOF()) {
      return false;
    }
    if (track.hasTOF() && std::abs(track.tofNSigmaPi()) > cfgNSigmaTOFPi) {
      return false;
    }
    return true;
  }

  // species index on the y axis of the event histograms
  enum Species { kL1520,
                 kDelta,
                 kX1530,
                 kX1820,
                 kLam,
                 kS1385 };

  template <typename C>
  bool selectEvent(C const& collision, int species)
  {
    histos.fill(HIST("hEvents"), 0., species);
    if (!isGoodEvent(collision)) {
      return false;
    }
    histos.fill(HIST("hEvents"), 1., species);
    histos.fill(HIST("hCent"), collision.centFT0C(), species);
    return true;
  }

  template <typename T, typename C>
  int fillEvent(T& table, C const& collision, int species)
  {
    histos.fill(HIST("hEvents"), 2., species);
    auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
    table(bc.runNumber(), collision.posZ(), collision.centFT0M(), collision.centFT0C(),
          collision.psiFT0C(), collision.psiFT0A(), collision.psiTPC(),
          collision.qFT0C(), collision.qFT0A(), collision.qTPC());
    return table.lastIndex();
  }

  template <typename T>
  bool hasProton(T const& tracks)
  {
    for (const auto& track : tracks) {
      if (isGoodTrack(track) && isProton(track)) {
        return true;
      }
    }
    return false;
  }

  static float truncP(float value) { return aod::sabr::truncateMomentum(value); }
  static int8_t packNSig(float value) { return aod::sabr::packNSigma(value); }

  // calls fill(v0, isLambda, isAntiLambda) for every selected V0
  template <typename C, typename V, typename F>
  void loopLambdas(C const& collision, V const& v0s, F&& fill)
  {
    for (const auto& v0 : v0s) {
      auto pos = v0.template posTrack_as<TrackCandidates>();
      auto neg = v0.template negTrack_as<TrackCandidates>();
      if (pos.sign() <= 0 || neg.sign() >= 0) {
        continue;
      }
      if (std::abs(pos.eta()) >= cfgCutEta || std::abs(neg.eta()) >= cfgCutEta ||
          pos.tpcNClsCrossedRows() < cfgMinTPCCrossedRows || neg.tpcNClsCrossedRows() < cfgMinTPCCrossedRows) {
        continue;
      }
      if (v0.v0cosPA() < cfgV0CosPA || v0.v0radius() < cfgV0Radius || v0.dcaV0daughters() > cfgV0DCADaughters ||
          std::abs(v0.dcapostopv()) < cfgV0DCAToPV || std::abs(v0.dcanegtopv()) < cfgV0DCAToPV) {
        continue;
      }
      if (v0.distovertotmom(collision.posX(), collision.posY(), collision.posZ()) * o2::constants::physics::MassLambda0 > cfgV0CTau) {
        continue;
      }
      if (std::abs(v0.mK0Short() - o2::constants::physics::MassK0Short) < cfgV0K0sRejection) {
        continue;
      }
      const bool lambda = std::abs(v0.mLambda() - o2::constants::physics::MassLambda0) < cfgV0MassWindow &&
                          std::abs(pos.tpcNSigmaPr()) <= cfgNSigmaTPCPr && std::abs(neg.tpcNSigmaPi()) <= cfgNSigmaTPCPi;
      const bool antiLambda = std::abs(v0.mAntiLambda() - o2::constants::physics::MassLambda0) < cfgV0MassWindow &&
                              std::abs(neg.tpcNSigmaPr()) <= cfgNSigmaTPCPr && std::abs(pos.tpcNSigmaPi()) <= cfgNSigmaTPCPi;
      if (!lambda && !antiLambda) {
        continue;
      }
      fill(v0, lambda, antiLambda);
    }
  }

  template <typename C, typename V>
  bool isGoodXi(C const& collision, V const& casc)
  {
    auto pos = casc.template posTrack_as<TrackCandidates>();
    auto neg = casc.template negTrack_as<TrackCandidates>();
    auto bach = casc.template bachelor_as<TrackCandidates>();
    for (const auto& daughter : {pos, neg, bach}) {
      if (std::abs(daughter.eta()) >= cfgCutEta || daughter.tpcNClsCrossedRows() < cfgMinTPCCrossedRows) {
        return false;
      }
    }
    const bool xiMinus = casc.sign() < 0;
    const float nSigmaPr = xiMinus ? pos.tpcNSigmaPr() : neg.tpcNSigmaPr();
    const float nSigmaPi = xiMinus ? neg.tpcNSigmaPi() : pos.tpcNSigmaPi();
    if (std::abs(nSigmaPr) > cfgNSigmaTPCPr || std::abs(nSigmaPi) > cfgNSigmaTPCPi || std::abs(bach.tpcNSigmaPi()) > cfgNSigmaTPCPi) {
      return false;
    }
    const float x = collision.posX(), y = collision.posY(), z = collision.posZ();
    if (casc.casccosPA(x, y, z) < cfgCascCosPA || casc.v0cosPA(x, y, z) < cfgCascCosPA ||
        casc.cascradius() < cfgCascRadius || casc.v0radius() < cfgCascV0Radius ||
        casc.dcacascdaughters() > cfgCascDCADaughters || casc.dcaV0daughters() > cfgCascDCADaughters) {
      return false;
    }
    if (std::abs(casc.dcapostopv()) < cfgCascDCAToPV || std::abs(casc.dcanegtopv()) < cfgCascDCAToPV ||
        std::abs(casc.dcabachtopv()) < cfgCascDCAToPV || std::abs(casc.dcav0topv(x, y, z)) < cfgCascDCAToPV) {
      return false;
    }
    return std::abs(casc.mLambda() - o2::constants::physics::MassLambda0) < cfgCascLambdaWindow &&
           std::abs(casc.mXi() - o2::constants::physics::MassXiMinus) < cfgXiMassWindow;
  }

  void processL1520(EventCandidates::iterator const& collision, TrackCandidates const& tracks, aod::BCsWithTimestamps const&)
  {
    if (!selectEvent(collision, kL1520) || !hasProton(tracks)) {
      return;
    }
    const int eventIndex = fillEvent(l1520Events, collision, kL1520);
    for (const auto& track : tracks) {
      if (!isGoodTrack(track)) {
        continue;
      }
      const bool proton = cfgFillL1520Proton && isProton(track);
      const bool kaon = cfgFillL1520Kaon && isKaon(track);
      if (proton || kaon) {
        l1520Tracks(eventIndex, truncP(track.px()), truncP(track.py()), truncP(track.pz()), track.sign(), track.hasTOF(), proton, kaon,
                    packNSig(track.tpcNSigmaPr()), packNSig(track.tofNSigmaPr()), packNSig(track.tpcNSigmaKa()), packNSig(track.tofNSigmaKa()));
      }
    }
  }
  PROCESS_SWITCH(SpinAlignFlowBaryonTable, processL1520, "Lambda(1520): protons and kaons", true);

  void processDelta(EventCandidates::iterator const& collision, TrackCandidates const& tracks, aod::BCsWithTimestamps const&)
  {
    if (!selectEvent(collision, kDelta) || !hasProton(tracks)) {
      return;
    }
    const int eventIndex = fillEvent(deltaEvents, collision, kDelta);
    for (const auto& track : tracks) {
      if (!isGoodTrack(track)) {
        continue;
      }
      const bool proton = cfgFillDeltaProton && isProton(track);
      const bool pion = cfgFillDeltaPion && isPion(track);
      if (proton || pion) {
        deltaTracks(eventIndex, truncP(track.px()), truncP(track.py()), truncP(track.pz()), track.sign(), track.hasTOF(), proton, pion,
                    packNSig(track.tpcNSigmaPr()), packNSig(track.tofNSigmaPr()), packNSig(track.tpcNSigmaPi()), packNSig(track.tofNSigmaPi()));
      }
    }
  }
  PROCESS_SWITCH(SpinAlignFlowBaryonTable, processDelta, "Delta(1232): protons and pions", false);

  void processXi1530(EventCandidates::iterator const& collision, TrackCandidates const& tracks, aod::CascDatas const& cascades, aod::BCsWithTimestamps const&)
  {
    if (!selectEvent(collision, kX1530)) {
      return;
    }
    int eventIndex = -1;
    for (const auto& casc : cascades) {
      if (!isGoodXi(collision, casc)) {
        continue;
      }
      if (eventIndex < 0) {
        eventIndex = fillEvent(x1530Events, collision, kX1530);
      }
      if (cfgFillX1530Xi) {
        x1530Xis(eventIndex, truncP(casc.px()), truncP(casc.py()), truncP(casc.pz()), casc.sign(), casc.mXi(),
                 casc.posTrackId(), casc.negTrackId(), casc.bachelorId());
      }
    }
    if (eventIndex < 0 || !cfgFillX1530Pion) {
      return;
    }
    for (const auto& track : tracks) {
      if (isGoodTrack(track) && isPion(track)) {
        x1530Pions(eventIndex, truncP(track.px()), truncP(track.py()), truncP(track.pz()), track.sign(), track.hasTOF(), track.globalIndex(),
                   packNSig(track.tpcNSigmaPi()), packNSig(track.tofNSigmaPi()));
      }
    }
  }
  PROCESS_SWITCH(SpinAlignFlowBaryonTable, processXi1530, "Xi(1530): Xi and pions", false);

  void processXi1820(EventCandidates::iterator const& collision, TrackCandidates const& tracks, aod::V0Datas const& v0s, aod::BCsWithTimestamps const&)
  {
    if (!selectEvent(collision, kX1820)) {
      return;
    }
    int eventIndex = -1;
    loopLambdas(collision, v0s, [&](auto const& v0, bool lambda, bool antiLambda) {
      if (eventIndex < 0) {
        eventIndex = fillEvent(x1820Events, collision, kX1820);
      }
      if (cfgFillX1820Lambda) {
        x1820Lambdas(eventIndex, truncP(v0.px()), truncP(v0.py()), truncP(v0.pz()), v0.mLambda(), v0.mAntiLambda(),
                     lambda, antiLambda, v0.posTrackId(), v0.negTrackId());
      }
    });
    if (eventIndex < 0 || !cfgFillX1820Kaon) {
      return;
    }
    for (const auto& track : tracks) {
      if (isGoodTrack(track) && isKaon(track)) {
        x1820Kaons(eventIndex, truncP(track.px()), truncP(track.py()), truncP(track.pz()), track.sign(), track.hasTOF(), track.globalIndex(),
                   packNSig(track.tpcNSigmaKa()), packNSig(track.tofNSigmaKa()));
      }
    }
  }
  PROCESS_SWITCH(SpinAlignFlowBaryonTable, processXi1820, "Xi(1820): Lambda and kaons", false);

  void processSigma1385(EventCandidates::iterator const& collision, TrackCandidates const& tracks, aod::V0Datas const& v0s, aod::BCsWithTimestamps const&)
  {
    if (!selectEvent(collision, kS1385)) {
      return;
    }
    int eventIndex = -1;
    loopLambdas(collision, v0s, [&](auto const& v0, bool lambda, bool antiLambda) {
      if (eventIndex < 0) {
        eventIndex = fillEvent(s1385Events, collision, kS1385);
      }
      if (cfgFillS1385Lambda) {
        s1385Lambdas(eventIndex, truncP(v0.px()), truncP(v0.py()), truncP(v0.pz()), v0.mLambda(), v0.mAntiLambda(),
                     lambda, antiLambda, v0.posTrackId(), v0.negTrackId());
      }
    });
    if (eventIndex < 0 || !cfgFillS1385Pion) {
      return;
    }
    for (const auto& track : tracks) {
      if (isGoodTrack(track) && isPion(track)) {
        s1385Pions(eventIndex, truncP(track.px()), truncP(track.py()), truncP(track.pz()), track.sign(), track.hasTOF(), track.globalIndex(),
                   packNSig(track.tpcNSigmaPi()), packNSig(track.tofNSigmaPi()));
      }
    }
  }
  PROCESS_SWITCH(SpinAlignFlowBaryonTable, processSigma1385, "Sigma(1385): Lambda and pions", false);

  void processLambda(EventCandidates::iterator const& collision, TrackCandidates const&, aod::V0Datas const& v0s, aod::BCsWithTimestamps const&)
  {
    if (!selectEvent(collision, kLam)) {
      return;
    }
    int eventIndex = -1;
    loopLambdas(collision, v0s, [&](auto const& v0, bool lambda, bool antiLambda) {
      if (eventIndex < 0) {
        eventIndex = fillEvent(lamEvents, collision, kLam);
      }
      lamV0s(eventIndex, truncP(v0.pxpos()), truncP(v0.pypos()), truncP(v0.pzpos()),
             truncP(v0.pxneg()), truncP(v0.pyneg()), truncP(v0.pzneg()),
             v0.mLambda(), v0.mAntiLambda(), lambda, antiLambda);
    });
  }
  PROCESS_SWITCH(SpinAlignFlowBaryonTable, processLambda, "Lambda(1115) candidates", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<SpinAlignFlowBaryonTable>(cfgc)};
}
