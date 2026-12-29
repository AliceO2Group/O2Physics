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

/// \file   flowZdcTask.cxx
/// \author Sabrina Hernandez
/// \since  10/01/2024
/// \brief  task to evaluate flow and neutron skin with information from ZDC

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/CCDB/RCTSelectionFlags.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/Expressions.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/SliceCache.h>
#include <Framework/runDataProcessing.h>

#include <TF1.h>
#include <TH1.h>

#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::aod::mult;
using namespace o2::constants::math;
using namespace o2::aod::evsel;

struct FlowZdcTask {
  SliceCache cache;
  Configurable<bool> useFT0M{"useFT0M", true, "FT0M for centrality"};
  Configurable<bool> useFT0C{"useFT0C", false, "FT0C for centrality"};
  Configurable<bool> useGlbTracks{"useGlbTracks", false, "GlbTracks for centrality"};
  Configurable<float> cfgCutVertex{"cfgCutVertex", 10.0, "Accepted z-vertex range"};
  Configurable<float> maxZem{"maxZem", 3099.5, "Max ZEM signal"};
  // for ZDC info and analysis
  Configurable<float> maxZn{"maxZn", 125.5, "Max ZN signal"};
  Configurable<float> maxZp{"maxZp", 125.5, "Max ZP signal"};
  // configs for process QA
  Configurable<int> nBinsNch{"nBinsNch", 3501, "N bins Nch (|eta|<0.8)"};
  Configurable<int> nBinsAmpFT0{"nBinsAmpFT0", 100, "N bins FT0 amp"};
  Configurable<float> maxAmpFT0{"maxAmpFT0", 2500, "Max FT0 amp"};
  Configurable<float> maxAmpFT0M{"maxAmpFT0M", 2500, "Max FT0M amp"};
  Configurable<int> nBinsAmpFT0M{"nBinsAmpFT0M", 100, "N bins FT0M amp"};
  Configurable<int> nBinsAmpFT0C{"nBinsAmpFT0C", 100, "N bins FT0C amp"};
  Configurable<int> nBinsGlbTracks{"nBinsGlbTracks", 100, "N bins global tracks"};
  Configurable<int> nBinsZDC{"nBinsZDC", 400, "nBinsZDC"};
  Configurable<int> nBinsZP{"nBinsZP", 50, "nBinsZP"};
  Configurable<int> nBinsZN{"nBinsZN", 50, "nBinsZN"};
  Configurable<float> minNch{"minNch", 0, "Min Nch (|eta|<0.8)"};
  Configurable<float> maxNch{"maxNch", 2500, "Max Nch (|eta|<0.8)"};
  Configurable<int> nBinsTDC{"nBinsTDC", 150, "nbinsTDC"};
  Configurable<int> nBinsCent{"nBinsCent", 10, "nBinsCent"};
  Configurable<float> minTdcZn{"minTdcZn", -2.0, "minimum TDC for ZN"};
  Configurable<float> maxTdcZn{"maxTdcZn", 2.0, "maximum TDC for ZN"};
  Configurable<float> minTdcZp{"minTdcZp", -2.0, "minimum TDC for ZP"};
  Configurable<float> maxTdcZp{"maxTdcZp", 2.0, "maximum TDC for ZP"};
  Configurable<float> posZcut{"posZcut", +10.0, "z-vertex position cut"};
  Configurable<float> posYcut{"posYcut", +10.0, "y-vertex position cut"};
  Configurable<float> posXcut{"posXcut", +10.0, "x-vertex position cut"};
  Configurable<float> minEta{"minEta", -0.8, "minimum eta"};
  Configurable<float> maxEta{"maxEta", +0.8, "maximum eta"};
  Configurable<float> minT0CcentCut{"minT0CcentCut", 0.0, "Min T0C Cent. cut"};
  Configurable<float> maxT0CcentCut{"maxT0CcentCut", 90.0, "Max T0C Cent. cut"};
  Configurable<float> maxCent{"maxCent", 90.0, "Max T0C cent"};
  // event selection
  Configurable<bool> isNoCollInTimeRangeStrict{"isNoCollInTimeRangeStrict", true, "isNoCollInTimeRangeStrict?"};
  Configurable<bool> isNoCollInTimeRangeStandard{"isNoCollInTimeRangeStandard", false, "isNoCollInTimeRangeStandard?"};
  Configurable<bool> isNoSameBunchPileup{"isNoSameBunchPileup", true, "isNoSameBunchPileup?"};
  Configurable<bool> isNoCollInRofStrict{"isNoCollInRofStrict", true, "isNoCollInRofStrict?"};
  Configurable<bool> isNoCollInRofStandard{"isNoCollInRofStandard", false, "isNoCollInRofStandard?"};
  Configurable<bool> isNoHighMultCollInPrevRof{"isNoHighMultCollInPrevRof", true, "isNoHighMultCollInPrevRof?"};
  Configurable<bool> isNoCollInTimeRangeNarrow{"isNoCollInTimeRangeNarrow", false, "isNoCollInTimeRangeNarrow?"};
  Configurable<bool> isOccupancyCut{"isOccupancyCut", false, "Occupancy cut?"};
  Configurable<bool> isApplyFT0CbasedOccupancy{"isApplyFT0CbasedOccupancy", false, "T0C Occu cut?"};
  Configurable<bool> isTDCcut{"isTDCcut", false, "Use TDC cut?"};
  Configurable<bool> isApplyRadialCut{"isApplyRadialCut", false, "Use cut on X and Y?"};
  Configurable<bool> useMidRapNchSel{"useMidRapNchSel", false, "Use mid-rapidity Nch selection"};

  Configurable<float> nSigmaNchCut{"nSigmaNchCut", 1., "nSigma Nch selection"};
  Configurable<double> minNchSel{"minNchSel", 5., "min Nch Selection"};
  Configurable<float> tdcCut{"tdcCut", 1., "TDC cut"};
  Configurable<float> minOccCut{"minOccCut", 0, "min Occu cut"};
  Configurable<float> maxOccCut{"maxOccCut", 500, "max Occu cut"};
  Configurable<float> minPt{"minPt", 0.1, "minimum pt of the tracks"};
  Configurable<float> maxPt{"maxPt", 3., "maximum pt of the tracks"};
  Configurable<float> maxPtSpectra{"maxPtSpectra", 50., "maximum pt of the tracks"};
  Configurable<float> zemCut{"zemCut", 100., "ZEM cut"};
  Configurable<bool> doSpectatorMoments{"doSpectatorMoments", false, "Fill ZN/ZP first and second moments vs centrality estimator"};
  Configurable<int> nBinsMomFT0{"nBinsMomFT0", 2500, "N bins of FT0 amplitude for the moment profiles"};
  Configurable<bool> doZNasymQA{"doZNasymQA", false, "ZNA vs ZNC asymmetry QA"};
  Configurable<bool> isRctZdcCut{"isRctZdcCut", false, "Reject events flagged ZDC bad in the RCT?"};
  // axis configs
  ConfigurableAxis axisCent{"axisCent", {10, 0, 100}, "axisCent"};
  ConfigurableAxis binsPt{"binsPt", {VARIABLE_WIDTH, 0.0, 0.1, 0.12}, "pT binning"};

  using ColEvents = soa::Join<aod::Collisions, aod::EvSels>;
  Filter collisionFilter = nabs(aod::collision::posZ) < cfgCutVertex;
  Filter trackFilter = ((aod::track::eta > minEta) && (aod::track::eta < maxEta));
  using ColEvSels = soa::Join<aod::Collisions, aod::EvSels, o2::aod::CentFT0Cs, aod::TPCMults, o2::aod::BarrelMults, aod::FT0MultZeqs>;
  using AodCollisions = soa::Filtered<soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Cs, aod::Mults>>;
  using AodTracks = soa::Filtered<soa::Join<aod::Tracks, aod::TrackSelection, aod::TracksExtra, aod::TracksDCA>>;
  Partition<AodTracks> tracksIUWithTPC = (aod::track::tpcNClsFindable > static_cast<uint8_t>(0));
  using BCsRun3 = soa::Join<aod::BCs, aod::Timestamps, aod::BcSels, aod::Run3MatchedToBCSparse>;
  using TracksSel = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksCovIU, aod::TrackSelection, aod::TracksDCA>;
  using CollisionDataTable = soa::Join<aod::Collisions, aod::EvSels, aod::Mults, aod::CentFT0Cs, aod::CentFT0CVariant1s, aod::CentFT0Ms>;
  using TrackDataTable = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection>;
  using FilTrackDataTable = soa::Filtered<TrackDataTable>;
  using TheFilteredTracks = soa::Filtered<TracksSel>;

  // CCDB paths
  Configurable<std::string> paTH{"paTH", "Users/s/sahernan/test", "base path to the ccdb object"};
  Configurable<std::string> paTHmeanNch{"paTHmeanNch", "Users/s/shernan/test", "base path to the ccdb object"};
  Configurable<std::string> paTHsigmaNch{"paTHsigmaNch", "Users/s/shernan/testSigma", "base path to the ccdb object"};
  Configurable<std::string> paTHEff{"paTHEff", "Users/s/shernan/TrackingEff", "base path to the ccdb object"};
  Configurable<int64_t> ccdbNoLaterThan{"ccdbNoLaterThan", std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count(), "latest acceptable timestamp of creation for the object"};

  enum EvCutLabel {
    All = 1,
    SelEigth,
    NoSameBunchPileup,
    IsGoodZvtxFT0vsPV,
    NoCollInTimeRangeStrict,
    NoCollInTimeRangeStandard,
    NoCollInRofStrict,
    NoCollInRofStandard,
    NoHighMultCollInPrevRof,
    NoCollInTimeRangeNarrow,
    OccuCut,
    Centrality,
    VtxZ,
    Zdc,
    TZero,
    Tdc,
    Zem
  };
  enum ZdcMoment {
    MZNA = 0,
    MZNC,
    MZPA,
    MZPC,
    MZNA2,
    MZNC2,
    MZPA2,
    MZPC2,
    MZNAxZNC,
    MZPAxZPC,
    MZNAxZPA,
    MZNCxZPC,
    MZNAxZPC,
    MZNCxZPA,
    NZdcMoments
  };
  static constexpr int NTowers = 4;
  // Begin Histogram Registry

  HistogramRegistry histos{"histos", {}, OutputObjHandlingPolicy::AnalysisObject};
  Service<ccdb::BasicCCDBManager> ccdb{};
  o2::aod::rctsel::RCTFlagsChecker rctChecker;

  void init(InitContext const&)
  {
    rctChecker.init({o2::aod::rctsel::kZDCBad});
    // define axes
    const AxisSpec axisEvent{18, 0.5, 18.5, ""};
    const AxisSpec axisZpos{48, -12., 12., "Vtx_{z} (cm)"};
    const AxisSpec axisEta{40, -1., +1., "#eta"};
    const AxisSpec axisPt{binsPt, "#it{p}_{T} (GeV/#it{c})"};

    // create histograms
    histos.add("hEventCounter", "Event counter", kTH1F, {axisEvent});
    histos.add("zPos", ";;Entries;", kTH1F, {axisZpos});
    histos.add("hNchvsNPV", ";NPVTracks (|#eta|<1);N_{ch} (|#eta|<0.8);",
               kTH2F,
               {{{nBinsNch, -0.5, maxNch}, {nBinsNch, -0.5, maxNch}}});
    histos.add("T0Ccent", ";;Entries", kTH1F, {axisCent});
    histos.add("ExcludedEvtVsNch", ";#it{N}_{ch} (|#eta|<0.8);Entries;", kTH1F, {{300, 0, 3000}});
    histos.add("Nch", ";#it{N}_{ch} (|#eta| < 0.8, Corrected);", kTH1F, {{nBinsNch, minNch, maxNch}});
    histos.add("EtaVsPhi", ";#eta;#varphi", kTH2F, {{{axisEta}, {100, -0.1 * PI, +2.1 * PI}}});
    histos.add("ZposVsEta", "", kTProfile, {axisZpos});
    histos.add("dcaXYvspT", ";DCA_{xy} (cm);;", kTH2F, {{{50, -1., 1.}, {axisPt}}});

    // event selection steps
    histos.add("eventSelectionSteps", "eventSelectionSteps", kTH1D, {axisEvent});
    auto hstat = histos.get<TH1>(HIST("eventSelectionSteps"));
    auto* xAxis = hstat->GetXaxis();
    xAxis->SetBinLabel(1, "All events");
    xAxis->SetBinLabel(2, "SelEigth");
    xAxis->SetBinLabel(3, "NoSameBunchPileup"); // reject collisions in case of pileup with another collision in the same foundBC
    xAxis->SetBinLabel(4, "GoodZvtxFT0vsPV");   // small difference between z-vertex from PV and from FT0
    xAxis->SetBinLabel(5, "NoCollInTimeRangeStrict");
    xAxis->SetBinLabel(6, "NoCollInTimeRangeStandard");
    xAxis->SetBinLabel(7, "NoCollInRofStrict");
    xAxis->SetBinLabel(8, "NoCollInRofStandard");
    xAxis->SetBinLabel(9, "NoHighMultCollInPrevRof");
    xAxis->SetBinLabel(10, "NoCollInTimeRangeNarrow");
    xAxis->SetBinLabel(11, "Occupancy Cut");
    xAxis->SetBinLabel(12, "Cent. Sel.");
    xAxis->SetBinLabel(13, "VtxZ cut");
    xAxis->SetBinLabel(14, "has ZDC?");
    xAxis->SetBinLabel(15, "has T0?");
    xAxis->SetBinLabel(16, "Within TDC cut?");

    if (doprocessQA) {
      if (useFT0M) {
        histos.add("ZPAZNAVsFT0M", ";T0A+T0C (#times 1/100);ZPA Amplitude;ZNA Amplitude;", kTH3F, {{{nBinsAmpFT0M, 0., maxAmpFT0M}, {nBinsZP, -0.5, maxZp}, {nBinsZN, -0.5, maxZn}}});
        histos.add("ZPCZNCVsFT0M", ";T0A+T0C (#times 1/100);ZPC Amplitude;ZNC Amplitude;", kTH3F, {{{nBinsAmpFT0M, 0., maxAmpFT0M}, {nBinsZP, -0.5, maxZp}, {nBinsZN, -0.5, maxZn}}});
      }
      if (useFT0C) {
        histos.add("ZPAZNAVsFT0C", ";T0C (#times 1/100);ZPA Amplitude;ZNA Amplitude;", kTH3F, {{{nBinsAmpFT0C, 0., maxAmpFT0}, {nBinsZP, -0.5, maxZp}, {nBinsZN, -0.5, maxZn}}});
        histos.add("ZPCZNCVsFT0C", ";T0C (#times 1/100);ZPC Amplitude;ZNC Amplitude;", kTH3F, {{{nBinsAmpFT0C, 0., maxAmpFT0}, {nBinsZP, -0.5, maxZp}, {nBinsZN, -0.5, maxZn}}});
      }
      if (useGlbTracks) {
        histos.add("ZPAZNAVsGlbTracks", ";N_{global tracks} (|#eta|<0.8);ZPA Amplitude;ZNA Amplitude;", kTH3F, {{{nBinsGlbTracks, minNch, maxNch}, {nBinsZP, -0.5, maxZp}, {nBinsZN, -0.5, maxZn}}});
        histos.add("ZPCZNCVsGlbTracks", ";N_{global tracks} (|#eta|<0.8);ZPC Amplitude;ZNC Amplitude;", kTH3F, {{{nBinsGlbTracks, minNch, maxNch}, {nBinsZP, -0.5, maxZp}, {nBinsZN, -0.5, maxZn}}});
      }
      histos.add("ZNAVsFT0C", ";T0C (#times 1/100);ZNA Amplitude;", kTH2F, {{{nBinsAmpFT0, 0., maxAmpFT0}, {nBinsZDC, -0.5, maxZn}}});
      histos.add("ZNAVsFT0M", ";T0A+T0C (#times 1/100);ZNA Amplitude;", kTH2F, {{{nBinsAmpFT0, 0., maxAmpFT0M}, {nBinsZDC, -0.5, maxZn}}});
      histos.add("ZNCVsFT0C", ";T0C (#times 1/100);ZNC Amplitude;", kTH2F, {{{nBinsAmpFT0, 0., maxAmpFT0}, {nBinsZDC, -0.5, maxZn}}});
      histos.add("ZNCVsFT0M", ";T0A+T0C (#times 1/100);ZNC Amplitude;", kTH2F, {{{nBinsAmpFT0, 0., maxAmpFT0M}, {nBinsZDC, -0.5, maxZn}}});
      histos.add("ZPAVsFT0C", ";T0C (#times 1/100);ZPA Amplitude;", kTH2F, {{{nBinsAmpFT0, 0., maxAmpFT0}, {nBinsZDC, -0.5, maxZp}}});
      histos.add("ZPAVsFT0M", ";T0A+T0C (#times 1/100);ZPA Amplitude;", kTH2F, {{{nBinsAmpFT0, 0., maxAmpFT0M}, {nBinsZDC, -0.5, maxZp}}});
      histos.add("ZPCVsFT0C", ";T0C (#times 1/100);ZPC Amplitude;", kTH2F, {{{nBinsAmpFT0, 0., maxAmpFT0}, {nBinsZDC, -0.5, maxZp}}});
      histos.add("ZPCVsFT0M", ";T0A+T0C (#times 1/100);ZPC Amplitude;", kTH2F, {{{nBinsAmpFT0, 0., maxAmpFT0M}, {nBinsZDC, -0.5, maxZp}}});
      histos.add("ZN", ";ZNA+ZNC;Entries;", kTH1F, {{nBinsZDC, -0.5, maxZn}});
      histos.add("ZNA", ";ZNA Amplitude;Entries;", kTH1F, {{nBinsZDC, -0.5, maxZn}});
      histos.add("ZPA", ";ZPA Amplitude;Entries;", kTH1F, {{nBinsZDC, -0.5, maxZp}});
      histos.add("ZNC", ";ZNC Amplitude;Entries;", kTH1F, {{nBinsZDC, -0.5, maxZn}});
      histos.add("ZPC", ";ZPC Amplitude;Entries;", kTH1F, {{nBinsZDC, -0.5, maxZp}});
      histos.add("ZNACommon", ";ZNA Common Energy;Entries;", kTH1F, {{nBinsZDC, -0.5, maxZn}});
      histos.add("ZPACommon", ";ZPA Common Energy;Entries;", kTH1F, {{nBinsZDC, -0.5, maxZp}});
      histos.add("ZNCCommon", ";ZNC Common Energy;Entries;", kTH1F, {{nBinsZDC, -0.5, maxZn}});
      histos.add("ZPCCommon", ";ZPC Common Energy;Entries;", kTH1F, {{nBinsZDC, -0.5, maxZp}});
      histos.add("ZNAVsZNC", ";ZNC;ZNA", kTH2F, {{{nBinsZDC, -0.5, maxZn}, {nBinsZDC, -0.5, maxZn}}});
      histos.add("ZPAVsZPC", ";ZPC;ZPA;", kTH2F, {{{nBinsZDC, -0.5, maxZp}, {nBinsZDC, -0.5, maxZp}}});
      histos.add("ZNAVsZPA", ";ZPA;ZNA;", kTH2F, {{{nBinsZDC, -0.5, maxZp}, {nBinsZDC, -0.5, maxZn}}});
      histos.add("ZNCVsZPC", ";ZPC;ZNC;", kTH2F, {{{nBinsZDC, -0.5, maxZp}, {nBinsZDC, -0.5, maxZn}}});
      histos.add("CommonZNAVsZNC", ";Common ZNC;Common ZNA", kTH2F, {{{nBinsZDC, -0.5, maxZn}, {nBinsZDC, -0.5, maxZn}}});
      histos.add("CommonZPAVsZPC", ";Common ZPC;Common ZPA;", kTH2F, {{{nBinsZDC, -0.5, maxZp}, {nBinsZDC, -0.5, maxZp}}});
      histos.add("CommonZNAVsZPA", ";Common ZPA;Common ZNA;", kTH2F, {{{nBinsZDC, -0.5, maxZp}, {nBinsZDC, -0.5, maxZn}}});
      histos.add("CommonZNCVsZPC", ";Common ZPC;Common ZNC;", kTH2F, {{{nBinsZDC, -0.5, maxZp}, {nBinsZDC, -0.5, maxZn}}});
      histos.add("ZNCcvsZNCsum", ";ZNC common;ZNC sum towers;", kTH2F, {{{30, -0.5, maxZn}, {30, -0.5, maxZn}}});
      histos.add("ZNAcvsZNAsum", ";ZNA common;ZNA sum towers;", kTH2F, {{{30, -0.5, maxZn}, {30, -0.5, maxZn}}});
      histos.add("ZPCcvsZPCsum", ";ZPC common;ZPC sum towers;", kTH2F, {{{30, -0.5, maxZp}, {30, -0.5, maxZp}}});
      histos.add("ZPAcvsZPAsum", ";ZPA common;ZPA sum towers;", kTH2F, {{{30, -0.5, maxZp}, {30, -0.5, maxZp}}});
      histos.add("ZNVsZEM", ";ZEM;ZNA+ZNC;", kTH2F, {{{60, -0.5, maxZem}, {60, -0.5, maxZn}}});
      histos.add("ZNCVstdccoll", ";t_{ZNC};ZNC;", kTH2F, {{{nBinsTDC, -13.5, 11.45}, {nBinsZDC, -0.5, maxZn}}});
      histos.add("ZNAVstdccoll", ";t_{ZNA};ZNA;", kTH2F, {{{nBinsTDC, -13.5, 11.45}, {nBinsZDC, -0.5, maxZn}}});
      histos.add("ZPCVstdccoll", ";t_{ZPC};ZPC;", kTH2F, {{{nBinsTDC, -13.5, 11.45}, {nBinsZDC, -0.5, maxZp}}});
      histos.add("ZPAVstdccoll", ";t_{ZPA};ZPA;", kTH2F, {{{nBinsTDC, -13.5, 11.45}, {nBinsZDC, -0.5, maxZp}}});
      histos.add("ZEM1", ";ZEM1 Amplitude;Entries;", kTH1F, {{nBinsZDC, -0.5, maxZem}});
      histos.add("ZEM2", ";ZEM2 Amplitude;Entries;", kTH1F, {{nBinsZDC, -0.5, maxZem}});
      histos.add("ZEM1Vstdc", ";t_{ZEM1};ZEM1;", kTH2F, {{{480, -13.5, 11.45}, {30, -0.5, 2000.5}}});
      histos.add("ZEM2Vstdc", ";t_{ZEM2};ZEM2;", kTH2F, {{{480, -13.5, 11.45}, {30, -0.5, 2000.5}}});
      histos.add("debunch", ";t_{ZNA}-t_{ZNC} (ns);t_{ZNA}+t_{ZNC} (ns)", kTH2F, {{{240, -15., 15.}, {400, -25., 25.}}});
      histos.add("GlbTracks", "Nch", kTH1F, {{nBinsNch, minNch, maxNch}});
      histos.add("ampFT0C", ";T0C (#times 1/100);", kTH1F, {{nBinsAmpFT0, 0., maxAmpFT0}});
      histos.add("ampFT0M", ";T0A+T0C (#times 1/100);", kTH1F, {{nBinsAmpFT0, 0., maxAmpFT0M}});
      histos.add("NchVsFT0C", ";T0C (#times 1/100, -3.3 < #eta < -2.1);#it{N}_{ch} (|#eta|<0.8);", kTH2F, {{{nBinsAmpFT0, 0., 950.}, {nBinsNch, minNch, maxNch}}});
      histos.add("NchVsFT0M", ";T0A+T0C (#times 1/100, -3.3 < #eta < -2.1 and 3.5 < #eta < 4.9);#it{N}_{ch} (|#eta|<0.8);", kTH2F, {{{nBinsAmpFT0, 0., maxAmpFT0M}, {nBinsNch, minNch, maxNch}}});
      histos.add("NchVsEt", ";#it{E}_{T} (|#eta|<0.8);#LTITS+TPC tracks#GT (|#eta|<0.8);", kTH2F, {{{nBinsNch, minNch, maxNch}, {nBinsNch, minNch, maxNch}}});
      histos.add("NchVsMeanPt", ";#it{N}_{ch} (|#eta|<0.8);#LT[#it{p}_{T}]#GT (|#eta|<0.8);", kTProfile, {{nBinsNch, minNch, maxNch}});
      histos.add("NchVsNPV", ";#it{N}_{PV} (|#eta|<1);ITS+TPC tracks (|#eta|<0.8);", kTH2F, {{{300, -0.5, 5999.5}, {nBinsNch, minNch, maxNch}}});
      histos.add("NchVsITStracks", ";ITS tracks nCls >= 5;TITS+TPC tracks (|#eta|<0.8);", kTH2F, {{{300, -0.5, 5999.5}, {nBinsNch, minNch, maxNch}}});
      histos.add("ZNCVsNch", ";#it{N}_{ch} (|#eta|<0.8);ZNC;", kTH2F, {{{nBinsNch, minNch, maxNch}, {nBinsZDC, minNch, maxZn}}});
      histos.add("ZNAVsNch", ";#it{N}_{ch} (|#eta|<0.8);ZNA;", kTH2F, {{{nBinsNch, minNch, maxNch}, {nBinsZDC, minNch, maxZn}}});
      histos.add("ZPAVsNch", ";#it{N}_{ch} (|#eta|<0.8);ZPA;", kTH2F, {{{nBinsNch, minNch, maxNch}, {nBinsZDC, minNch, maxZp}}});
      histos.add("ZPCVsNch", ";#it{N}_{ch} (|#eta|<0.8);ZPC;", kTH2F, {{{nBinsNch, minNch, maxNch}, {nBinsZDC, minNch, maxZp}}});
      if (doSpectatorMoments) {
        const AxisSpec axMom{NZdcMoments, -0.5, static_cast<double>(NZdcMoments) - 0.5, "moment index (see ZdcMoment enum)"};
        histos.add("ZNSumVsFT0M", ";T0A+T0C (#times 1/100);ZNA+ZNC;", kTH2F, {{nBinsAmpFT0, 0., maxAmpFT0M}, {nBinsZDC, -0.5, 2. * maxZn}});
        histos.add("ZPSumVsFT0M", ";T0A+T0C (#times 1/100);ZPA+ZPC;", kTH2F, {{nBinsAmpFT0, 0., maxAmpFT0M}, {nBinsZDC, -0.5, 2. * maxZp}});
        if (useFT0M) {
          histos.add("ZdcMomentsVsFT0M", ";T0A+T0C (#times 1/100);moment;", kTProfile2D, {{nBinsMomFT0, 0., maxAmpFT0M}, axMom});
        }
        if (useFT0C) {
          histos.add("ZdcMomentsVsFT0C", ";T0C (#times 1/100);moment;", kTProfile2D, {{nBinsMomFT0, 0., maxAmpFT0}, axMom});
        }
        if (useGlbTracks) {
          histos.add("ZdcMomentsVsGlbTracks", ";N_{global tracks} (|#eta|<0.8);moment;", kTProfile2D, {{nBinsNch, minNch, maxNch}, axMom});
        }
      }
      if (doZNasymQA) {
        const AxisSpec axFT0M{110, 0., maxAmpFT0M, "T0A+T0C (#times 1/100)"};
        const AxisSpec axE{300, -0.5, maxZn, "energy"};
        const AxisSpec axTower{NTowers, -0.5, NTowers - 0.5, "tower"};
        histos.add("ZNATowerVsFT0M", ";T0A+T0C (#times 1/100);tower;ZNA tower energy", kTH3F, {axFT0M, axTower, axE});
        histos.add("ZNCTowerVsFT0M", ";T0A+T0C (#times 1/100);tower;ZNC tower energy", kTH3F, {axFT0M, axTower, axE});
        histos.add("ZNACentroidXVsFT0M", ";T0A+T0C (#times 1/100);ZNA x (cm)", kTH2F, {axFT0M, {120, -3., 3.}});
        histos.add("ZNACentroidYVsFT0M", ";T0A+T0C (#times 1/100);ZNA y (cm)", kTH2F, {axFT0M, {120, -3., 3.}});
        histos.add("ZNCCentroidXVsFT0M", ";T0A+T0C (#times 1/100);ZNC x (cm)", kTH2F, {axFT0M, {120, -3., 3.}});
        histos.add("ZNCCentroidYVsFT0M", ";T0A+T0C (#times 1/100);ZNC y (cm)", kTH2F, {axFT0M, {120, -3., 3.}});
        histos.add("ZNCminusZNAVsFT0M", ";T0A+T0C (#times 1/100);ZNC-ZNA", kTH2F, {axFT0M, {400, -0.5 * maxZn, 0.5 * maxZn}});
      }
    }
    if (doprocessZdc) {
      histos.add("ampZna", ";ZNA Amplitude;Entries;", kTH1F, {{nBinsZDC, -0.5, maxZn}});
      histos.add("ampZpa", ";ZPA Amplitude;Entries;", kTH1F, {{nBinsZDC, -0.5, maxZp}});
      histos.add("ampZnc", ";ZNC Amplitude;Entries;", kTH1F, {{nBinsZDC, -0.5, maxZn}});
      histos.add("ampZpc", ";ZPC Amplitude;Entries;", kTH1F, {{nBinsZDC, -0.5, maxZp}});
      histos.add("commonZna", ";ZNA Common;Entries;", kTH1F, {{nBinsZDC, -0.5, maxZn}});
      histos.add("commonZpa", ";ZPA Common;Entries;", kTH1F, {{nBinsZDC, -0.5, maxZp}});
      histos.add("commonZnc", ";ZNC Common;Entries;", kTH1F, {{nBinsZDC, -0.5, maxZn}});
      histos.add("commonZpc", ";ZPC Common;Entries;", kTH1F, {{nBinsZDC, -0.5, maxZp}});
      histos.add("ampZEM1", ";ZEM1 Amplitude;Entries;", kTH1F, {{nBinsZDC, -0.5, maxZem}});
      histos.add("ampZEM2", ";ZEM2 Amplitude;Entries;", kTH1F, {{nBinsZDC, -0.5, maxZem}});
      histos.add("ZnVsZem", "ZnVsZEM; ZEM; ZNA + ZNC", kTH2F, {{{nBinsZDC, -0.5, maxZem}, {nBinsZDC, -0.5, maxZn}}});
      histos.add("ZnaVsZnc", "ZNAvsZNC; ZNC; ZNA;", kTH2F, {{{nBinsZDC, -0.5, maxZn}, {nBinsZDC, -0.5, maxZn}}});
      histos.add("ZpaVsZpc", "ZPAvsZPC; ZPC; ZPA;", kTH2F, {{{nBinsZDC, -0.5, maxZp}, {nBinsZDC, -0.5, maxZp}}});
      histos.add("ZnaVsZpa", "ZNAvsZPA; ZNA; ZPA;", kTH2F, {{{nBinsZDC, -0.5, maxZn}, {nBinsZDC, -0.5, maxZp}}});
      histos.add("ZncVsZpc", "ZNCvsZPC; ZNC; ZPC;", kTH2F, {{{nBinsZDC, -0.5, maxZn}, {nBinsZDC, -0.5, maxZp}}});
      histos.add("ZncVsTdc", "ZNCvsTDC; ZNC Amp; ZNC TDC", kTH2F, {{{480, -13.5, 11.45}, {nBinsZDC, -0.5, maxZn}}});
      histos.add("ZnaVsTdc", "ZNAvsTDC; ZNA Amp; ZNA TDC", kTH2F, {{{480, -13.5, 11.45}, {nBinsZDC, -0.5, maxZn}}});
      histos.add("ZpcVsTdc", "ZPCvsTDC; ZPC Amp; ZPC TDC", kTH2F, {{{480, -13.5, 11.45}, {nBinsZDC, -0.5, maxZp}}});
      histos.add("ZpaVsTdc", "ZPAvsTDC; ZPA Amp; ZPA TDC", kTH2F, {{{480, -13.5, 11.45}, {nBinsZDC, -0.5, maxZp}}});
      histos.add("Zem1VsTdc", "ZEM1vsTDC; ZEM1 Amp; ZEM1 TDC", kTH2F, {{{480, -13.5, 11.45}, {nBinsZDC, -0.5, maxZem}}});
      histos.add("Zem2VsTdc", "ZEM2vsTDC; ZEM2 Amp; ZEM2 TDC", kTH2F, {{{480, -13.5, 11.45}, {nBinsZDC, -0.5, maxZem}}});
    }

    ccdb->setURL("http://alice-ccdb.cern.ch");
    // Enabling object caching, otherwise each call goes to the CCDB server
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    ccdb->setFatalWhenNull(false);
    // Not later than now, will be replaced by the value of the train creation
    // This avoids that users can replace objects **while** a train is running
    ccdb->setCreatedNotAfter(ccdbNoLaterThan.value);
  }
  template <typename EventCuts>
  bool isEventSelected(EventCuts const& col)
  {
    histos.fill(HIST("hEventCounter"), EvCutLabel::All);
    if (!col.sel8()) {
      return false;
    }
    histos.fill(HIST("hEventCounter"), EvCutLabel::SelEigth);

    if (isNoSameBunchPileup) {
      if (!col.selection_bit(o2::aod::evsel::kNoSameBunchPileup)) {
        return false;
      }
      histos.fill(HIST("hEventCounter"), EvCutLabel::NoSameBunchPileup);
    }

    if (!col.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV)) {
      return false;
    }
    histos.fill(HIST("hEventCounter"), EvCutLabel::IsGoodZvtxFT0vsPV);

    if (isNoCollInTimeRangeStrict) {
      if (!col.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStrict)) {
        return false;
      }
      histos.fill(HIST("hEventCounter"), EvCutLabel::NoCollInTimeRangeStrict);
    }

    if (isNoCollInTimeRangeStandard) {
      if (!col.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStandard)) {
        return false;
      }
      histos.fill(HIST("hEventCounter"), EvCutLabel::NoCollInTimeRangeStandard);
    }

    if (isNoCollInRofStrict) {
      if (!col.selection_bit(o2::aod::evsel::kNoCollInRofStrict)) {
        return false;
      }
      histos.fill(HIST("hEventCounter"), EvCutLabel::NoCollInRofStrict);
    }

    if (isNoCollInRofStandard) {
      if (!col.selection_bit(o2::aod::evsel::kNoCollInRofStandard)) {
        return false;
      }
      histos.fill(HIST("hEventCounter"), EvCutLabel::NoCollInRofStandard);
    }

    if (isNoHighMultCollInPrevRof) {
      if (!col.selection_bit(o2::aod::evsel::kNoHighMultCollInPrevRof)) {
        return false;
      }
      histos.fill(HIST("hEventCounter"), EvCutLabel::NoHighMultCollInPrevRof);
    }

    // To be used in combination with FT0C-based occupancy
    if (isNoCollInTimeRangeNarrow) {
      if (!col.selection_bit(o2::aod::evsel::kNoCollInTimeRangeNarrow)) {
        return false;
      }
      histos.fill(HIST("hEventCounter"), EvCutLabel::NoCollInTimeRangeNarrow);
    }

    if (isOccupancyCut) {
      auto occuValue{isApplyFT0CbasedOccupancy ? col.ft0cOccupancyInTimeRange() : col.trackOccupancyInTimeRange()};
      if (occuValue < minOccCut || occuValue > maxOccCut) {
        return false;
      }
    }
    histos.fill(HIST("hEventCounter"), EvCutLabel::OccuCut);

    if (col.centFT0C() < minT0CcentCut || col.centFT0C() > maxT0CcentCut) {
      return false;
    }
    histos.fill(HIST("hEventCounter"), EvCutLabel::Centrality);

    // Z-vertex position cut
    if (std::fabs(col.posZ()) > posZcut) {
      return false;
    }
    histos.fill(HIST("hEventCounter"), EvCutLabel::VtxZ);
    if (isApplyRadialCut) {
      if (std::fabs(col.posX()) > posXcut || std::fabs(col.posY()) > posYcut) {
        return false;
      }
    }

    return true;
  }

  void processQA(ColEvSels::iterator const& collision, BCsRun3 const& /*bcs*/, aod::Zdcs const& /*zdcsData*/, aod::FT0s const& /*ft0s*/, TheFilteredTracks const& tracks)
  {
    const auto& foundBC = collision.foundBC_as<BCsRun3>();
    if (!isEventSelected(collision)) {
      return;
    }
    if (isRctZdcCut && !rctChecker(collision)) {
      return;
    }
    if (!foundBC.has_zdc()) {
      return;
    }
    histos.fill(HIST("hEventCounter"), EvCutLabel::Zdc);
    auto zdc = foundBC.zdc();

    float aT0A = 0., aT0C = 0.;
    if (foundBC.has_ft0()) {
      for (const auto& amplitude : foundBC.ft0().amplitudeA()) {
        aT0A += amplitude;
      }
      for (const auto& amplitude : foundBC.ft0().amplitudeC()) {
        aT0C += amplitude;
      }
    }
    histos.fill(HIST("hEventCounter"), EvCutLabel::TZero);
    const double normT0M{(aT0A + aT0C) / 100.};
    float et = 0., meanpt = 0.;
    int itsTracks = 0, glbTracks = 0;
    for (const auto& track : tracks) {
      if (track.hasITS() && ((track.eta() > minEta) && (track.eta() < maxEta))) {
        itsTracks++;
      }
      // Track Selection
      if (!track.isGlobalTrack()) {
        continue;
      }
      if ((track.pt() < minPt) || (track.pt() > maxPt)) {
        continue;
      }
      if ((track.eta() < minEta) || (track.eta() > maxEta)) {
        continue;
      }
      glbTracks++;
    }
    bool skipEvent{false};
    if (useMidRapNchSel) {
      auto hMeanNch = ccdb->getForTimeStamp<TH1F>(paTHmeanNch.value, foundBC.timestamp());
      auto hSigmaNch = ccdb->getForTimeStamp<TH1F>(paTHsigmaNch.value, foundBC.timestamp());
      if (!hMeanNch) {
        LOGF(info, "hMeanNch NOT LOADED!");
        return;
      }
      if (!hSigmaNch) {
        LOGF(info, "hSigmaNch NOT LOADED!");
        return;
      }

      const int binT0M{hMeanNch->FindBin(normT0M)};
      const double meanNch{hMeanNch->GetBinContent(binT0M)};
      const double sigmaNch{hSigmaNch->GetBinContent(binT0M)};
      const double nSigmaSelection{nSigmaNchCut * sigmaNch};
      const double diffMeanNch{meanNch - glbTracks};

      if (!(std::abs(diffMeanNch) < nSigmaSelection)) {
        histos.fill(HIST("ExcludedEvtVsNch"), glbTracks);
      } else {
        skipEvent = true;
      }
    } else {
      skipEvent = true;
    }
    if (!skipEvent) {
      return;
    }

    for (const auto& track : tracks) {
      // Track Selection
      if (!track.isGlobalTrack()) {
        continue;
      }
      if ((track.pt() < minPt) || (track.pt() > maxPtSpectra)) {
        continue;
      }
      if ((track.eta() < minEta) || (track.eta() > maxEta)) {
        continue;
      }
      histos.fill(HIST("ZposVsEta"), collision.posZ(), track.eta());
      histos.fill(HIST("EtaVsPhi"), track.eta(), track.phi());
      histos.fill(HIST("dcaXYvspT"), track.dcaXY(), track.pt());
      et += std::sqrt(std::pow(track.pt(), 2.) + std::pow(o2::constants::physics::MassPionCharged, 2.));
      meanpt += track.pt();
    }
    histos.fill(HIST("zPos"), collision.posZ());
    histos.fill(HIST("T0Ccent"), collision.centFT0C());
    histos.fill(HIST("GlbTracks"), glbTracks);
    histos.fill(HIST("ampFT0C"), aT0C / 100.);
    histos.fill(HIST("ampFT0M"), (aT0A + aT0C) / 100.);
    // charged particle correlations
    histos.fill(HIST("NchVsFT0C"), aT0C / 100., glbTracks);
    histos.fill(HIST("NchVsFT0M"), (aT0A + aT0C) / 100., glbTracks);
    histos.fill(HIST("hNchvsNPV"), collision.multNTracksPVeta1(), tracks.size());
    histos.fill(HIST("NchVsEt"), et, glbTracks);
    histos.fill(HIST("NchVsITStracks"), itsTracks, glbTracks);
    if (glbTracks >= minNchSel) {
      histos.fill(HIST("NchVsMeanPt"), glbTracks, meanpt / glbTracks);
    }
    float tZNA{zdc.timeZNA()};
    float tZNC{zdc.timeZNC()};
    float tZPA{zdc.timeZPA()};
    float tZPC{zdc.timeZPC()};
    float znA = zdc.amplitudeZNA();
    float znC = zdc.amplitudeZNC();
    float zpA = zdc.amplitudeZPA();
    float zpC = zdc.amplitudeZPC();
    float commonSumZnc = zdc.energyCommonZNC();
    float commonSumZna = zdc.energyCommonZNA();
    float commonSumZpc = zdc.energyCommonZPC();
    float commonSumZpa = zdc.energyCommonZPA();
    float aZEM1{zdc.amplitudeZEM1()};
    float aZEM2{zdc.amplitudeZEM2()};
    float sumZEMs{aZEM1 + aZEM2};
    float tZEM1{zdc.timeZEM1()};
    float tZEM2{zdc.timeZEM2()};
    float sumZNs{znA + znC};

    if (sumZEMs > zemCut) {
      if (isTDCcut) {
        if ((tZNA >= minTdcZn) && (tZNA <= maxTdcZn)) {
          histos.fill(HIST("ZNA"), znA);
          histos.fill(HIST("ZNACommon"), commonSumZna);
          histos.fill(HIST("ZNAVsFT0C"), aT0C / 100., znA);
          histos.fill(HIST("ZNAVsFT0M"), (aT0A + aT0C) / 100., znA);
          histos.fill(HIST("ZNAVsNch"), glbTracks, znA);
        }
        if ((tZNC >= minTdcZn) && (tZNC <= maxTdcZn)) {
          histos.fill(HIST("ZNC"), znC);
          histos.fill(HIST("ZNCCommon"), commonSumZnc);
          histos.fill(HIST("ZNCVsFT0C"), aT0C / 100., znC);
          histos.fill(HIST("ZNCVsFT0M"), (aT0A + aT0C) / 100., znC);
          histos.fill(HIST("ZNCVsNch"), glbTracks, znC);
        }
        if ((tZPA >= minTdcZp) && (tZPA <= maxTdcZp)) {
          histos.fill(HIST("ZPA"), zpA);
          histos.fill(HIST("ZPACommon"), commonSumZpa);
          histos.fill(HIST("ZPAVsFT0C"), aT0C / 100., zpA);
          histos.fill(HIST("ZPAVsFT0M"), (aT0A + aT0C) / 100., zpA);
          histos.fill(HIST("ZPAVsNch"), glbTracks, zpA);
        }
        if ((tZPC >= minTdcZp) && (tZPC <= maxTdcZp)) {
          histos.fill(HIST("ZPC"), zpC);
          histos.fill(HIST("ZPCCommon"), commonSumZpc);
          histos.fill(HIST("ZPCVsFT0C"), aT0C / 100., zpC);
          histos.fill(HIST("ZPCVsFT0M"), (aT0A + aT0C) / 100., zpC);
          histos.fill(HIST("ZPCVsNch"), glbTracks, zpC);
        }
        if (((tZNA >= minTdcZn) && (tZNA <= maxTdcZn)) && ((tZNC >= minTdcZn) && (tZNC <= maxTdcZn))) {
          histos.fill(HIST("ZNVsZEM"), sumZEMs, sumZNs);
        }
        if (((tZNA >= minTdcZn) && (tZNA <= maxTdcZn)) && ((tZNC >= minTdcZn) && (tZNC <= maxTdcZn))) {
          histos.fill(HIST("ZNAVsZNC"), znC, znA);
          histos.fill(HIST("CommonZNAVsZNC"), commonSumZnc, commonSumZna);
          histos.fill(HIST("ZN"), znA + znC);
        }
        if (((tZPA >= minTdcZp) && (tZPA <= maxTdcZp)) && ((tZPC >= minTdcZp) && (tZPC <= maxTdcZp))) {
          histos.fill(HIST("ZPAVsZPC"), zpC, zpA);
          histos.fill(HIST("CommonZPAVsZPC"), commonSumZpc, commonSumZpa);
        }
        if (((tZNA >= minTdcZn) && (tZNA <= maxTdcZn)) && ((tZPA >= minTdcZp) && (tZPA <= maxTdcZp))) {
          histos.fill(HIST("ZNAVsZPA"), zpA, znA);
          histos.fill(HIST("CommonZNAVsZPA"), commonSumZpa, commonSumZna);
          if (useFT0M) {
            histos.fill(HIST("ZPAZNAVsFT0M"), (aT0A + aT0C) / 100., zpA, znA);
          }
          if (useFT0C) {
            histos.fill(HIST("ZPAZNAVsFT0C"), aT0C / 100., zpA, znA);
          }
          if (useGlbTracks) {
            histos.fill(HIST("ZPAZNAVsGlbTracks"), glbTracks, zpA, znA);
          }
        }
        if (((tZNC >= minTdcZn) && (tZNC <= maxTdcZn)) && ((tZPC >= minTdcZp) && (tZPC <= maxTdcZp))) {
          histos.fill(HIST("ZNCVsZPC"), zpC, znC);
          histos.fill(HIST("CommonZNCVsZPC"), commonSumZpc, commonSumZnc);
          if (useFT0M) {
            histos.fill(HIST("ZPCZNCVsFT0M"), (aT0A + aT0C) / 100., zpC, znC);
          }
          if (useFT0C) {
            histos.fill(HIST("ZPCZNCVsFT0C"), aT0C / 100., zpC, znC);
          }
          if (useGlbTracks) {
            histos.fill(HIST("ZPCZNCVsGlbTracks"), glbTracks, zpC, znC);
          }
        }
      } else {
        histos.fill(HIST("ZNA"), znA);
        histos.fill(HIST("ZNC"), znC);
        histos.fill(HIST("ZPA"), zpA);
        histos.fill(HIST("ZPC"), zpC);
        histos.fill(HIST("ZNVsZEM"), sumZEMs, sumZNs);
        histos.fill(HIST("ZNAVsZNC"), znC, znA);
        histos.fill(HIST("ZNAVsZPA"), zpA, znA);
        histos.fill(HIST("ZNCVsZPC"), zpC, znC);
        histos.fill(HIST("ZPAVsZPC"), zpC, zpA);
        histos.fill(HIST("CommonZPAVsZPC"), commonSumZpc, commonSumZpa);
        histos.fill(HIST("CommonZNAVsZNC"), commonSumZnc, commonSumZna);
        histos.fill(HIST("CommonZNAVsZPA"), commonSumZpa, commonSumZna);
        histos.fill(HIST("CommonZNCVsZPC"), commonSumZpc, commonSumZnc);
        histos.fill(HIST("ZNACommon"), commonSumZna);
        histos.fill(HIST("ZNCCommon"), commonSumZnc);
        histos.fill(HIST("ZPACommon"), commonSumZpa);
        histos.fill(HIST("ZPCCommon"), commonSumZpc);
        histos.fill(HIST("ZN"), znA + znC);
        histos.fill(HIST("ZPAVsFT0C"), aT0C / 100., zpA);
        histos.fill(HIST("ZPAVsFT0M"), (aT0A + aT0C) / 100., zpA);
        histos.fill(HIST("ZPCVsFT0C"), aT0C / 100., zpC);
        histos.fill(HIST("ZPCVsFT0M"), (aT0A + aT0C) / 100., zpC);
        histos.fill(HIST("ZNCVsFT0C"), aT0C / 100., znC);
        histos.fill(HIST("ZNCVsFT0M"), (aT0A + aT0C) / 100., znC);
        histos.fill(HIST("ZNAVsFT0C"), aT0C / 100., znA);
        histos.fill(HIST("ZNAVsFT0M"), (aT0A + aT0C) / 100., znA);
        histos.fill(HIST("ZPAVsNch"), glbTracks, zpA);
        histos.fill(HIST("ZPCVsNch"), glbTracks, zpC);
        histos.fill(HIST("ZNCVsNch"), glbTracks, znC);
        histos.fill(HIST("ZNAVsNch"), glbTracks, znA);
        if (useFT0M) {
          histos.fill(HIST("ZPAZNAVsFT0M"), (aT0A + aT0C) / 100., zpA, znA);
          histos.fill(HIST("ZPCZNCVsFT0M"), (aT0A + aT0C) / 100., zpC, znC);
        }
        if (useFT0C) {
          histos.fill(HIST("ZPAZNAVsFT0C"), aT0C / 100., zpA, znA);
          histos.fill(HIST("ZPCZNCVsFT0C"), aT0C / 100., zpC, znC);
        }
        if (useGlbTracks) {
          histos.fill(HIST("ZPAZNAVsGlbTracks"), glbTracks, zpA, znA);
          histos.fill(HIST("ZPCZNCVsGlbTracks"), glbTracks, zpC, znC);
        }
      }
      const bool hitZNA{!isTDCcut || ((tZNA >= minTdcZn) && (tZNA <= maxTdcZn))};
      const bool hitZNC{!isTDCcut || ((tZNC >= minTdcZn) && (tZNC <= maxTdcZn))};
      const bool hitZPA{!isTDCcut || ((tZPA >= minTdcZp) && (tZPA <= maxTdcZp))};
      const bool hitZPC{!isTDCcut || ((tZPC >= minTdcZp) && (tZPC <= maxTdcZp))};
      const float normT0C{aT0C / 100.f};
      const auto& eZNA = zdc.energySectorZNA();
      const auto& eZNC = zdc.energySectorZNC();
      const auto& eZPA = zdc.energySectorZPA();
      const auto& eZPC = zdc.energySectorZPC();
      float sumTowZNA{0.f}, sumTowZNC{0.f}, sumTowZPA{0.f}, sumTowZPC{0.f};
      for (int i = 0; i < NTowers; i++) {
        sumTowZNA += eZNA[i];
        sumTowZNC += eZNC[i];
        sumTowZPA += eZPA[i];
        sumTowZPC += eZPC[i];
      }
      if (hitZNA) {
        histos.fill(HIST("ZNAcvsZNAsum"), commonSumZna, sumTowZNA);
      }
      if (hitZNC) {
        histos.fill(HIST("ZNCcvsZNCsum"), commonSumZnc, sumTowZNC);
      }
      if (hitZPA) {
        histos.fill(HIST("ZPAcvsZPAsum"), commonSumZpa, sumTowZPA);
      }
      if (hitZPC) {
        histos.fill(HIST("ZPCcvsZPCsum"), commonSumZpc, sumTowZPC);
      }
      if (doSpectatorMoments) {
        std::array<double, NZdcMoments> mom{};
        const double vZNA{hitZNA ? znA : 0.}, vZNC{hitZNC ? znC : 0.}, vZPA{hitZPA ? zpA : 0.}, vZPC{hitZPC ? zpC : 0.};
        histos.fill(HIST("ZNSumVsFT0M"), normT0M, vZNA + vZNC);
        histos.fill(HIST("ZPSumVsFT0M"), normT0M, vZPA + vZPC);
        mom[MZNA] = vZNA;
        mom[MZNC] = vZNC;
        mom[MZPA] = vZPA;
        mom[MZPC] = vZPC;
        mom[MZNA2] = vZNA * vZNA;
        mom[MZNC2] = vZNC * vZNC;
        mom[MZPA2] = vZPA * vZPA;
        mom[MZPC2] = vZPC * vZPC;
        mom[MZNAxZNC] = vZNA * vZNC;
        mom[MZPAxZPC] = vZPA * vZPC;
        mom[MZNAxZPA] = vZNA * vZPA;
        mom[MZNCxZPC] = vZNC * vZPC;
        mom[MZNAxZPC] = vZNA * vZPC;
        mom[MZNCxZPA] = vZNC * vZPA;
        for (int m = 0; m < NZdcMoments; m++) {
          if (useFT0M) {
            histos.fill(HIST("ZdcMomentsVsFT0M"), normT0M, m, mom[m]);
          }
          if (useFT0C) {
            histos.fill(HIST("ZdcMomentsVsFT0C"), normT0C, m, mom[m]);
          }
          if (useGlbTracks) {
            histos.fill(HIST("ZdcMomentsVsGlbTracks"), glbTracks, m, mom[m]);
          }
        }
      }
      if (doZNasymQA && hitZNA && hitZNC) {
        constexpr std::array<float, NTowers> TowerX = {-1.75, 1.75, -1.75, 1.75};
        constexpr std::array<float, NTowers> TowerY = {-1.75, -1.75, 1.75, 1.75};
        constexpr float AlphaCentroid = 0.395;
        float numXA{0.f}, numYA{0.f}, denA{0.f}, numXC{0.f}, numYC{0.f}, denC{0.f};
        for (int i = 0; i < NTowers; i++) {
          histos.fill(HIST("ZNATowerVsFT0M"), normT0M, i, eZNA[i]);
          histos.fill(HIST("ZNCTowerVsFT0M"), normT0M, i, eZNC[i]);
          if (eZNA[i] > 0.f) {
            const float w = std::pow(eZNA[i], AlphaCentroid);
            numXA += TowerX[i] * w;
            numYA += TowerY[i] * w;
            denA += w;
          }
          if (eZNC[i] > 0.f) {
            const float w = std::pow(eZNC[i], AlphaCentroid);
            numXC -= TowerX[i] * w;
            numYC += TowerY[i] * w;
            denC += w;
          }
        }
        if (denA > 0.f) {
          histos.fill(HIST("ZNACentroidXVsFT0M"), normT0M, numXA / denA);
          histos.fill(HIST("ZNACentroidYVsFT0M"), normT0M, numYA / denA);
        }
        if (denC > 0.f) {
          histos.fill(HIST("ZNCCentroidXVsFT0M"), normT0M, numXC / denC);
          histos.fill(HIST("ZNCCentroidYVsFT0M"), normT0M, numYC / denC);
        }
        histos.fill(HIST("ZNCminusZNAVsFT0M"), normT0M, znC - znA);
      }
      histos.fill(HIST("ZEM1"), aZEM1);
      histos.fill(HIST("ZEM2"), aZEM2);
      histos.fill(HIST("ZNCVstdccoll"), tZNC, znC);
      histos.fill(HIST("ZNAVstdccoll"), tZNA, znA);
      histos.fill(HIST("ZPCVstdccoll"), tZPC, zpC);
      histos.fill(HIST("ZPAVstdccoll"), tZPA, zpA);
      histos.fill(HIST("ZEM1Vstdc"), tZEM1, aZEM1);
      histos.fill(HIST("ZEM2Vstdc"), tZEM2, aZEM2);
      histos.fill(HIST("debunch"), tZNA - tZNC, tZNA + tZNC);
    }
  }

  void processZdc(
    ColEvents const& cols,
    BCsRun3 const& /*bcs*/,
    aod::Zdcs const& /*zdcs*/)
  {
    for (const auto& collision : cols) {
      const auto& foundBC = collision.foundBC_as<BCsRun3>();
      if (foundBC.has_zdc()) {
        const auto& zdc = foundBC.zdc();
        auto znA = zdc.amplitudeZNA();
        auto znC = zdc.amplitudeZNC();
        auto zpA = zdc.amplitudeZPA();
        auto zpC = zdc.amplitudeZPC();
        float commonSumZnc = zdc.energyCommonZNC();
        float commonSumZna = zdc.energyCommonZNA();
        float commonSumZpc = zdc.energyCommonZPC();
        float commonSumZpa = zdc.energyCommonZPA();
        float aZEM1 = zdc.amplitudeZEM1();
        float aZEM2 = zdc.amplitudeZEM2();
        float sumZEMs = aZEM1 + aZEM2;
        auto tZNA = zdc.timeZNA();
        auto tZNC = zdc.timeZNC();
        auto tZPA = zdc.timeZPA();
        auto tZPC = zdc.timeZPC();
        if (isTDCcut) {
          if ((tZNA >= minTdcZn) && (tZNA <= maxTdcZn)) {
            histos.fill(HIST("ampZna"), znA);
            histos.fill(HIST("commonZna"), commonSumZna);
          }
          if ((tZNC >= minTdcZn) && (tZNC <= maxTdcZn)) {
            histos.fill(HIST("ampZnc"), znC);
            histos.fill(HIST("commonZnc"), commonSumZnc);
          }
          if ((tZPA >= minTdcZp) && (tZPA <= maxTdcZp)) {
            histos.fill(HIST("ampZpa"), zpA);
            histos.fill(HIST("commonZpa"), commonSumZpa);
          }
          if ((tZPC >= minTdcZp) && (tZPC <= maxTdcZp)) {
            histos.fill(HIST("ampZpc"), zpC);
            histos.fill(HIST("commonZpc"), commonSumZpc);
          }
          if (((tZNC >= minTdcZn) && (tZNC <= maxTdcZn)) && ((tZNA >= minTdcZn) && (tZNA <= maxTdcZn))) {
            histos.fill(HIST("ZnVsZem"), sumZEMs, znC + znA);
          }
          if (((tZNC >= minTdcZn) && (tZNC <= maxTdcZn)) && ((tZNA >= minTdcZn) && (tZNA <= maxTdcZn))) {
            histos.fill(HIST("ZnaVsZnc"), znA, znC);
          }
          if (((tZPC >= minTdcZp) && (tZPC <= maxTdcZp)) && ((tZPA >= minTdcZp) && (tZPA <= maxTdcZp))) {
            histos.fill(HIST("ZpaVsZpc"), zpA, zpC);
          }
          if ((tZNA >= minTdcZn) && (tZNA <= maxTdcZn) && ((tZPA >= minTdcZp) && (tZPA <= maxTdcZp))) {
            histos.fill(HIST("ZnaVsZpa"), znA, zpA);
          }
          if ((tZNC >= minTdcZn) && (tZNC <= maxTdcZn) && ((tZPC >= minTdcZp) && (tZPC <= maxTdcZp))) {
            histos.fill(HIST("ZncVsZpc"), znC, zpC);
          }
        } else {
          histos.fill(HIST("ampZna"), znA);
          histos.fill(HIST("ampZnc"), znC);
          histos.fill(HIST("ampZpa"), zpA);
          histos.fill(HIST("ampZpc"), zpC);
          histos.fill(HIST("commonZna"), commonSumZna);
          histos.fill(HIST("commonZnc"), commonSumZnc);
          histos.fill(HIST("commonZpa"), commonSumZpa);
          histos.fill(HIST("commonZpc"), commonSumZpc);
          histos.fill(HIST("ZnVsZem"), sumZEMs, znC + znA);
          histos.fill(HIST("ZnaVsZnc"), znA, znC);
          histos.fill(HIST("ZpaVsZpc"), zpA, zpC);
          histos.fill(HIST("ZnaVsZpa"), znA, zpA);
          histos.fill(HIST("ZncVsZpc"), znC, zpC);
        }
        histos.fill(HIST("ampZEM1"), aZEM1);
        histos.fill(HIST("ampZEM2"), aZEM2);
        histos.fill(HIST("ZncVsTdc"), zdc.timeZNC(), znC);
        histos.fill(HIST("ZnaVsTdc"), zdc.timeZNA(), znA);
        histos.fill(HIST("ZpcVsTdc"), zdc.timeZPC(), zpC);
        histos.fill(HIST("ZpaVsTdc"), zdc.timeZPA(), zpA);
        histos.fill(HIST("Zem1VsTdc"), zdc.timeZEM1(), aZEM1);
        histos.fill(HIST("Zem2VsTdc"), zdc.timeZEM2(), aZEM2);
      }
    }
  }

  PROCESS_SWITCH(FlowZdcTask, processQA, "Process QA", true);
  PROCESS_SWITCH(FlowZdcTask, processZdc, "Process ZDC without corrections or associations", true);

}; // end of struct function

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{
    adaptAnalysisTask<FlowZdcTask>(cfgc)};
}
