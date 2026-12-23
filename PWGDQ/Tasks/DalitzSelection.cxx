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
//
/// \file   DalitzSelection.cxx
/// \author Gauthier Legras, glegras@uni-muenster.de, gauthier.legras@cern.ch
/// \brief  Task to select electrons from dalitz decay
/// It can produce track and pair histograms for selected tracks
/// It creates a bitmap with selections to be stored during skimming
//
#include "PWGDQ/Core/AnalysisCompositeCut.h"
#include "PWGDQ/Core/AnalysisCut.h"
#include "PWGDQ/Core/CutsLibrary.h"
#include "PWGDQ/Core/HistogramManager.h"
#include "PWGDQ/Core/HistogramsLibrary.h"
#include "PWGDQ/Core/MixingHandler.h"
#include "PWGDQ/Core/MixingLibrary.h"
#include "PWGDQ/Core/VarManager.h"
#include "PWGDQ/DataModel/ReducedInfoTables.h"

#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/CollisionAssociationTables.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/LHCConstants.h>
#include <DataFormatsParameters/GRPMagField.h>
#include <DataFormatsTPC/VDriftCorrFact.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/DataSpecUtils.h>
#include <Framework/DeviceSpec.h>
#include <Framework/InitContext.h>
#include <Framework/RunningWorkflowInfo.h>
#include <Framework/runDataProcessing.h>

#include <TH1.h>
#include <THashList.h>
#include <TList.h>
#include <TObjArray.h>
#include <TString.h>

#include <RtypesCore.h>

#include <chrono>
#include <cstdint>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::aod;
using namespace o2::soa;

// using MyEvents = soa::Join<aod::Collisions, aod::EvSels>
using MyEventsWithCent = soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Cs, aod::CentFT0As, aod::CentFT0Ms>;

using MyBarrelTracks = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA,
                                 aod::pidTPCFullEl, aod::pidTPCFullPi, aod::pidTPCFullMu,
                                 aod::pidTPCFullKa, aod::pidTPCFullPr,
                                 aod::pidTOFFullEl, aod::pidTOFFullPi, aod::pidTOFFullMu,
                                 aod::pidTOFFullKa, aod::pidTOFFullPr, aod::pidTOFbeta>;

using MyBarrelTracksNoTOF = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA,
                                      aod::pidTPCFullEl, aod::pidTPCFullPi, aod::pidTPCFullMu,
                                      aod::pidTPCFullKa, aod::pidTPCFullPr>;

// constexpr static uint32_t EventFillMap = VarManager::ObjTypes::Collision;
constexpr static uint32_t EventFillMapWithCent = VarManager::ObjTypes::Collision | VarManager::ObjTypes::CollisionCent;
constexpr static uint32_t TrackFillMap = VarManager::ObjTypes::Track | VarManager::ObjTypes::TrackExtra | VarManager::ObjTypes::TrackDCA | VarManager::ObjTypes::TrackPID;
constexpr static uint32_t TrackFillMapNoTOF = VarManager::ObjTypes::Track | VarManager::ObjTypes::TrackExtra | VarManager::ObjTypes::TrackDCA | VarManager::ObjTypes::TrackTPCPID;

// table with basic information from tag and probe method (track quality variables only for the probe to limit data size)
namespace o2::aod
{
namespace dqdalitzelectrons
{
DECLARE_SOA_COLUMN(FilterMap, filterMap, uint8_t);
DECLARE_SOA_COLUMN(Pt1, pt1, float); // pt*sign
DECLARE_SOA_COLUMN(Eta1, eta1, float);
DECLARE_SOA_COLUMN(Phi1, phi1, float);
DECLARE_SOA_COLUMN(Pt2, pt2, float); // pt*sign
DECLARE_SOA_COLUMN(Eta2, eta2, float);
DECLARE_SOA_COLUMN(Phi2, phi2, float);
DECLARE_SOA_COLUMN(TPCNClsFound, tpcNClsFound, int16_t);
} // namespace dqdalitzelectrons
DECLARE_SOA_TABLE(DalitzElectrons, "AOD", "DQDALITZSEL", dqdalitzelectrons::FilterMap,
                  dqdalitzelectrons::Pt1, dqdalitzelectrons::Eta1, dqdalitzelectrons::Phi1,
                  dqdalitzelectrons::Pt2, dqdalitzelectrons::Eta2, dqdalitzelectrons::Phi2,
                  o2::aod::track::ITSClusterMap, o2::aod::track::TPCChi2NCl, dqdalitzelectrons::TPCNClsFound,
                  o2::aod::track::DcaXY, o2::aod::track::DcaZ,
                  cent::CentFT0C, evsel::NumTracksInTimeRange, evsel::SumAmpFT0CInTimeRange);
} // namespace o2::aod

struct DalitzSelection {
  Produces<o2::aod::DalitzBits> dalitzbits;
  Produces<o2::aod::DalitzElectrons> dalitzInfo;
  Preslice<MyBarrelTracks> perCollision = aod::track::collisionId;
  Preslice<aod::TrackAssoc> trackIndicesPerCollision = aod::track_association::collisionId;

  // Configurables
  // cuts
  struct : ConfigurableGroup {
    Configurable<std::string> fConfigEventCuts{"cfgEventCuts", "eventStandardNoINT7", "Event selection"};
    Configurable<std::string> fConfigDalitzTrackCuts{"cfgDalitzTrackCuts", "", "Dalitz track selection cuts for tag, separated by a comma"};
    Configurable<std::string> fConfigDalitzTrackCutsProbe{"cfgDalitzTrackCutsProbe", "", "Dalitz track selection cuts for probe, separated by a comma (if empty, use same selections as the tag)"};
    Configurable<std::string> fConfigDalitzPairCuts{"cfgDalitzPairCuts", "", "Dalitz pair selection cuts"};
    Configurable<std::string> fConfigTrackCutsJSON{"cfgTrackCutsJSON", "", "Additional list of barrel track cuts in JSON format"};
    Configurable<std::string> fConfigTrackCutsProbeJSON{"cfgTrackCutsProbeJSON", "", "Additional list of barrel track cuts for the probe in JSON format"};
    Configurable<std::string> fConfigPairCutsJSON{"cfgPairCutsJSON", "", "Additional list of barrel track cuts in JSON format"};
    Configurable<float> fTableMassLow{"cfgTableMassLow", 0.0, "low mass cut in table output"};
    Configurable<float> fTableMassHigh{"cfgTableMassHigh", 0.02, "high mass cut in table output"};
  } fConfigCuts;

  // histograms
  struct : ConfigurableGroup {
    Configurable<std::string> fConfigAddTrackHistogram{"cfgAddTrackHistogram", "", "Comma separated list of histograms"};
    Configurable<std::string> fConfigAddPairHistogram{"cfgAddPairHistogram", "", "Comma separated list of histograms"};
    Configurable<std::string> fConfigAddJSONHistograms{"cfgAddJSONHistograms", "", "Histograms in JSON format for tracks"};
  } fConfigHistograms;

  // additional options
  struct : ConfigurableGroup {
    Configurable<bool> fConfigEnableLikeSign{"cfgEnableLikeSign", false, "Whether or not also add like-sign pairs (for studying combinatorial background which might contain misID or non-primary electrons)"};
    Configurable<bool> fQA{"cfgQA", true, "QA histograms"};
    Configurable<bool> fRemoveDoubleCounting{"cfgRemoveDoubleCounting", true, "If a track/pair is selected for several collisions, we still count it only once"};
    // Configurables for TPC post-calibration maps
    Configurable<bool> fRunEventMixing{"cfgRunEventMixing", false, "Whether or not run event mixing (across TFs)"};
    Configurable<int> fConfigMixingDepth{"cfgMixingDepth", 100, "Number of Events stored for event mixing"};
    Configurable<std::string> fConfigMixingVariables{"cfgMixingVars", "", "Mixing configs separated by a comma, default no mixing"};
    Configurable<std::string> fConfigMixingVariablesJson{"cfgMixingVarsJSON", "", "Mixing configs in JSON format"};
    Configurable<std::string> fConfigCcdbUrl{"ccdb-url", "http://alice-ccdb.cern.ch", "url of the ccdb repository"};
    Configurable<std::string> fConfigCcdbPathTPC{"ccdb-path-tpc", "Users/i/iarsene/Calib/TPCpostCalib", "base path to the ccdb object"};
    Configurable<int64_t> fConfigNoLaterThan{"ccdb-no-later-than", std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count(), "latest acceptable timestamp of creation for the object"};
    Configurable<bool> fConfigComputeTPCpostCalib{"cfgTPCpostCalib", false, "If true, compute TPC post-calibrated n-sigmas"};
    Configurable<bool> fConfigShiftTPConly{"cfgShiftTPConly", true, "If true, shift the TPC only tracks in z for DCAz"};
    Configurable<bool> fUseRemoteField{"cfgUseRemoteField", true, "Chose whether to fetch the magnetic field from ccdb or set it manually"};
    Configurable<float> fConfigMagField{"cfgMagField", 5.0f, "Manually set magnetic field"};
    Configurable<std::string> grpmagPath{"grpmagPath", "GLO/Config/GRPMagField", "CCDB path of the GRPMagField object"};
    Configurable<int> fConfigBitsToPropagate{"cfgBitsToPropagate", 0, "bits to propagate for further analysis (e.g. MC true analysis): 0 = only probe bits (checking selected signals), 1 = tag and probe bits (checking pairs), 2 = tag and probe bits selected from like-sign (checking LS pairs)"};
  } fConfigOptions;

  Service<o2::ccdb::BasicCCDBManager> fCCDB{};
  o2::parameters::GRPMagField* grpmag = nullptr;
  int fCurrentRun = -1; // needed to detect if the run changed and trigger update of calibrations etc.

  OutputObj<THashList> fOutputList{"output"}; //! the histogram manager output list
  OutputObj<TList> fStatsList{"Statistics"};  //! skimming statistics

  std::map<int, uint8_t> fTrackmap;       // whether it is selected with symmetric or tag cut
  std::map<int, uint8_t> fTrackmapProbe;  // whether it is selected with probe cut
  std::map<int, uint8_t> fDalitzmap;      // whether it is selected as dalitz decay daughter with symmetric or tag cut
  std::map<int, uint8_t> fDalitzmapProbe; // whether it is selected as dalitz decay daughter with probe cut
  std::map<int, uint8_t> fDalitzmapLS;    // whether it is selected as decay daughter of a LS pair

  // maps to remove ambiguities
  std::map<int, uint8_t> fDalitzmapAmbiguity;
  std::map<int, uint8_t> fDalitzmapProbeAmbiguity;
  std::map<std::pair<int, int>, uint8_t> fAmbiguousPairs;

  AnalysisCompositeCut* fEventCut = nullptr;
  std::vector<AnalysisCompositeCut> fTrackCuts;
  std::vector<AnalysisCompositeCut> fTrackCutsProbe;
  std::vector<AnalysisCompositeCut> fPairCuts;

  bool fIsTagAndProbe = false; // whether we are doing tag and probe, or just symmetric cuts
  bool fIsOutputRequested = false;
  bool fSkipEvent = false; // speed up by skipping next step of event if no track/pair is selected

  MixingHandler fMixingHandler;
  MixingHandler::MixingEvent* fMixingEvent = nullptr;

  HistogramManager* fHistMan = nullptr;

  float fVdrift = -1.;    // TPC drift velocity
  int64_t fFirstTime = 0; // validity time for the v drift, granularity is smaller than one run
  int64_t fLastTime = 0;

  void init(o2::framework::InitContext& context)
  {
    fIsTagAndProbe = false;
    VarManager::SetDefaultVarNames();

    // Event cuts
    fEventCut = new AnalysisCompositeCut(true);
    TString eventCutStr = fConfigCuts.fConfigEventCuts.value;
    fEventCut->addCut(dqcuts::getAnalysisCut(eventCutStr.Data()));

    // Barrel track cuts
    // Tag cuts or symmetric cuts
    TString cutNamesStr = fConfigCuts.fConfigDalitzTrackCuts.value;
    if (!cutNamesStr.IsNull()) {
      std::unique_ptr<TObjArray> objArray(cutNamesStr.Tokenize(","));
      for (int icut = 0; icut < objArray->GetEntries(); ++icut) {
        fTrackCuts.push_back(*dqcuts::getCompositeCut(objArray->At(icut)->GetName()));
      }
    }
    // extra cuts via JSON
    TString addTrackCutsStr = fConfigCuts.fConfigTrackCutsJSON.value;
    if (addTrackCutsStr != "") {
      std::vector<AnalysisCut*> addTrackCuts = dqcuts::getCutsFromJSON(addTrackCutsStr.Data());
      for (const auto& t : addTrackCuts) {
        fTrackCuts.push_back(*dynamic_cast<AnalysisCompositeCut*>(t));
      }
    }

    // Probe cuts
    TString cutNamesProbeStr = fConfigCuts.fConfigDalitzTrackCutsProbe.value;
    TString addTrackCutsProbeStr = fConfigCuts.fConfigTrackCutsProbeJSON.value;
    if (!cutNamesProbeStr.IsNull() && (cutNamesProbeStr.CompareTo(cutNamesStr) != 0 || addTrackCutsProbeStr.CompareTo(addTrackCutsStr) != 0)) {
      std::unique_ptr<TObjArray> objArray(cutNamesProbeStr.Tokenize(","));
      for (int icut = 0; icut < objArray->GetEntries(); ++icut) {
        fTrackCutsProbe.push_back(*dqcuts::getCompositeCut(objArray->At(icut)->GetName()));
      }
      fIsTagAndProbe = true;
    }
    // extra cuts via JSON
    if (addTrackCutsProbeStr != "" && (cutNamesProbeStr.CompareTo(cutNamesStr) != 0 || addTrackCutsProbeStr.CompareTo(addTrackCutsStr) != 0)) {
      std::vector<AnalysisCut*> addTrackCuts = dqcuts::getCutsFromJSON(addTrackCutsProbeStr.Data());
      for (const auto& t : addTrackCuts) {
        fTrackCutsProbe.push_back(*dynamic_cast<AnalysisCompositeCut*>(t));
      }
      fIsTagAndProbe = true;
    }

    // Pair cuts
    TString cutNamesPairStr = fConfigCuts.fConfigDalitzPairCuts.value;
    if (!cutNamesPairStr.IsNull()) {
      std::unique_ptr<TObjArray> objArray(cutNamesPairStr.Tokenize(","));
      for (int icut = 0; icut < objArray->GetEntries(); ++icut) {
        fPairCuts.push_back(*dqcuts::getCompositeCut(objArray->At(icut)->GetName()));
      }
    }
    // extra cuts via JSON
    TString addPairCutsStr = fConfigCuts.fConfigPairCutsJSON.value;
    if (addPairCutsStr != "") {
      std::vector<AnalysisCut*> addPairCuts = dqcuts::getCutsFromJSON(addPairCutsStr.Data());
      for (const auto& t : addPairCuts) {
        fPairCuts.push_back(*dynamic_cast<AnalysisCompositeCut*>(t));
      }
    }

    if (fTrackCuts.size() != fPairCuts.size() || (fTrackCuts.size() != fTrackCutsProbe.size() && fIsTagAndProbe)) {
      LOGF(fatal, "YOU SHOULD PROVIDE THE SAME NUMBER OF TRACK AND PAIR CUTS");
    }

    // CCDB configuration
    if (fConfigOptions.fConfigComputeTPCpostCalib || fConfigOptions.fUseRemoteField || fConfigOptions.fConfigShiftTPConly) {
      fCCDB->setURL(fConfigOptions.fConfigCcdbUrl.value);
      fCCDB->setCaching(true);
      fCCDB->setLocalObjectValidityChecking();
      // Not later than now objects
      fCCDB->setCreatedNotAfter(fConfigOptions.fConfigNoLaterThan.value);
    }

    VarManager::SetUseVars(AnalysisCut::fgUsedVars); // provide the list of required variables so that VarManager knows what to fill

    fHistMan = new HistogramManager("analysisHistos", "aa", VarManager::kNVars);
    fHistMan->SetUseDefaultVariableNames(kTRUE);
    fHistMan->SetDefaultVarNames(static_cast<TString*>(VarManager::fgVariableNames), static_cast<TString*>(VarManager::fgVariableUnits));

    // Create the histogram class names to be added to the histogram manager
    TString histClasses = "";

    if (fConfigOptions.fQA) {
      auto trackCut = fTrackCuts.begin();
      int iCut = 0;
      for (auto pairCut = fPairCuts.begin(); pairCut != fPairCuts.end(); pairCut++, trackCut++, iCut++) {
        if (fIsTagAndProbe) {
          histClasses += Form("TrackBarrelTag_%s_%s_%s;", (*trackCut).GetName(), fTrackCutsProbe.at(iCut).GetName(), (*pairCut).GetName());
          histClasses += Form("TrackBarrelProbe_%s_%s_%s;", (*trackCut).GetName(), fTrackCutsProbe.at(iCut).GetName(), (*pairCut).GetName());
          histClasses += Form("Pair_%s_%s_%s;", (*trackCut).GetName(), fTrackCutsProbe.at(iCut).GetName(), (*pairCut).GetName());
          if (fConfigOptions.fConfigEnableLikeSign) {
            histClasses += Form("PairLS_%s_%s_%s;", (*trackCut).GetName(), fTrackCutsProbe.at(iCut).GetName(), (*pairCut).GetName());
          }
          if (fConfigOptions.fRunEventMixing) {
            histClasses += Form("PairME_%s_%s_%s;", (*trackCut).GetName(), fTrackCutsProbe.at(iCut).GetName(), (*pairCut).GetName());
            histClasses += Form("PairMELS_%s_%s_%s;", (*trackCut).GetName(), fTrackCutsProbe.at(iCut).GetName(), (*pairCut).GetName());
          }
        } else {
          histClasses += Form("TrackBarrel_%s_%s;", (*trackCut).GetName(), (*pairCut).GetName());
          histClasses += Form("Pair_%s_%s;", (*trackCut).GetName(), (*pairCut).GetName());
          if (fConfigOptions.fConfigEnableLikeSign) {
            histClasses += Form("PairLS_%s_%s;", (*trackCut).GetName(), (*pairCut).GetName());
          }
          if (fConfigOptions.fRunEventMixing) {
            histClasses += Form("PairME_%s_%s;", (*trackCut).GetName(), (*pairCut).GetName());
            histClasses += Form("PairMELS_%s_%s;", (*trackCut).GetName(), (*pairCut).GetName());
          }
        }
      }
    }

    // Define histograms

    std::unique_ptr<TObjArray> histArray(histClasses.Tokenize(";"));
    for (Int_t iclass = 0; iclass < histArray->GetEntries(); ++iclass) {
      TString classStr = histArray->At(iclass)->GetName();
      fHistMan->AddHistClass(classStr.Data());

      if (classStr.Contains("Event")) {
        dqhistograms::DefineHistograms(fHistMan, histArray->At(iclass)->GetName(), "event", "");
      }

      TString histTrackName = fConfigHistograms.fConfigAddTrackHistogram.value;
      if (classStr.Contains("Track")) {
        dqhistograms::DefineHistograms(fHistMan, histArray->At(iclass)->GetName(), "track", histTrackName);
        dqhistograms::DefineHistograms(fHistMan, histArray->At(iclass)->GetName(), "software-trigger", histTrackName);
      }

      TString histPairName = fConfigHistograms.fConfigAddPairHistogram.value;
      if (classStr.Contains("Pair")) {
        dqhistograms::DefineHistograms(fHistMan, histArray->At(iclass)->GetName(), "pair", histPairName);
      }
    }

    // Additional histogram via the JSON configurable
    TString addHistsStr = fConfigHistograms.fConfigAddJSONHistograms.value;
    if (addHistsStr != "") {
      dqhistograms::AddHistogramsFromJSON(fHistMan, addHistsStr.Data());
    }

    fStatsList.setObject(new TList());
    fStatsList->SetOwner(kTRUE);

    // Dalitz selection statistics: one bin for each (track,pair) selection
    TH1I* histTracks = new TH1I("TrackStats", "Dalitz selection statistics", fPairCuts.size() * (1 + static_cast<int>(fIsTagAndProbe)) + 1, -0.5, fPairCuts.size() * (1 + static_cast<int>(fIsTagAndProbe)) + 0.5);
    histTracks->GetXaxis()->SetBinLabel(1, "Events selected");
    auto trackCut = fTrackCuts.begin();
    int icut = 1;
    for (auto pairCut = fPairCuts.begin(); pairCut != fPairCuts.end(); pairCut++, trackCut++, icut++) {
      if (fIsTagAndProbe) {
        histTracks->GetXaxis()->SetBinLabel(2 * icut, Form("%s_%s_%s tag", (*trackCut).GetName(), fTrackCutsProbe.at(icut - 1).GetName(), (*pairCut).GetName()));
        histTracks->GetXaxis()->SetBinLabel(2 * icut + 1, Form("%s_%s_%s probe", (*trackCut).GetName(), fTrackCutsProbe.at(icut - 1).GetName(), (*pairCut).GetName()));
      } else {
        histTracks->GetXaxis()->SetBinLabel(icut + 1, Form("%s_%s", (*trackCut).GetName(), (*pairCut).GetName()));
      }
    }
    if (fConfigOptions.fQA) {
      fStatsList->Add(histTracks);
    }

    VarManager::SetUseVars(fHistMan->GetUsedVars()); // provide the list of required variables so that VarManager knows what to fill
    fOutputList.setObject(fHistMan->GetMainHistogramList());

    // autodetect whether the dalitz bits are requested
    fIsOutputRequested = false;
    const auto& workflows = context.services().template get<o2::framework::RunningWorkflowInfo const>();
    // autodetect this table in other devices
    for (o2::framework::DeviceSpec const& device : workflows.devices) {
      // Check if this device subscribed to the dalitz table
      for (auto const& input : device.inputs) {
        if (o2::framework::DataSpecUtils::partialMatch(input.matcher, o2::header::DataOrigin("AOD"))) {
          std::string tableName = "DalitzBits";
          if (input.matcher.binding == tableName) {
            LOGF(info, "Device %s has subscribed to %s", device.name, "DalitzBits");
            fIsOutputRequested = true;
          }
        }
      }
    }

    // setup mixing handler
    if (fConfigOptions.fRunEventMixing) {
      TString mixVarsString = fConfigOptions.fConfigMixingVariables.value;
      TString mixVarsJsonString = fConfigOptions.fConfigMixingVariablesJson.value;
      std::unique_ptr<TObjArray> objArray(mixVarsString.Tokenize(","));
      if (objArray->GetEntries() > 0 || mixVarsJsonString != "") {
        if (objArray->GetEntries() > 0) {
          for (int iVar = 0; iVar < objArray->GetEntries(); ++iVar) {
            dqmixing::SetUpMixing(&fMixingHandler, objArray->At(iVar)->GetName());
          }
        }
      }
      if (mixVarsJsonString != "") {
        dqmixing::SetUpMixingFromJSON(&fMixingHandler, mixVarsJsonString.Data());
      }
      fMixingHandler.SetPoolDepth(fConfigOptions.fConfigMixingDepth);
      fMixingHandler.Init();
    }
  }

  template <bool isReassoc, uint32_t TTrackFillMap, typename TFullTracks, typename TTracks, typename TEvent>
  void runTrackSelection(TTracks const& tracksBarrel, TEvent const& collision)
  {
    fSkipEvent = true;
    for (const auto& track1 : tracksBarrel) {
      auto filterMap = static_cast<uint8_t>(0);
      auto filterMapProbe = static_cast<uint8_t>(0);
      int fullTrackIdx = 0;
      if constexpr (isReassoc) {
        auto const& fullTrack = track1.template track_as<TFullTracks>();
        VarManager::FillTrack<TTrackFillMap>(fullTrack);
        VarManager::FillTrackCollision<TTrackFillMap>(fullTrack, collision);
        // if the track is TPC only, we shift it in z to be compatible with vertex time
        shiftDCAz(fullTrack, collision);
        fullTrackIdx = fullTrack.globalIndex();
      } else {
        VarManager::FillTrack<TTrackFillMap>(track1);
        fullTrackIdx = track1.globalIndex();
      }
      int i = 0;
      for (auto cut = fTrackCuts.begin(); cut != fTrackCuts.end(); ++cut, ++i) {
        if ((*cut).isSelected(static_cast<float*>(VarManager::fgValues))) {
          filterMap |= (static_cast<uint8_t>(1) << i);
          fSkipEvent = false;
        }
      }
      if (fIsTagAndProbe) {
        i = 0;
        for (auto cut = fTrackCutsProbe.begin(); cut != fTrackCutsProbe.end(); ++cut, ++i) {
          if ((*cut).isSelected(static_cast<float*>(VarManager::fgValues))) {
            filterMapProbe |= (static_cast<uint8_t>(1) << i);
          }
        }
      }
      if (filterMap) {
        fTrackmap[fullTrackIdx] = filterMap;
      }
      if (filterMapProbe) {
        fTrackmapProbe[fullTrackIdx] = filterMapProbe;
      }

      if (fConfigOptions.fRunEventMixing && (filterMap || filterMapProbe)) {
        // add the track to event mixing, the track1 array is used for the tag and the track2 array is used for the probe
        if constexpr (isReassoc) {
          auto const& fullTrack = track1.template track_as<TFullTracks>();
          if (filterMap) {
            // we use the 8th bit to keep track of the track sign
            MixingHandler::MixingTrack mixingTrack(fullTrack.pt(), fullTrack.eta(), fullTrack.phi(), fullTrack.sign() > 0 ? (static_cast<uint32_t>(filterMap) | (static_cast<uint32_t>(1) << 8)) : static_cast<uint32_t>(filterMap));
            fMixingEvent->AddTrack1(mixingTrack);
          }
          if (filterMapProbe) {
            // we use the 8th bit to keep track of the track sign
            MixingHandler::MixingTrack mixingTrack(fullTrack.pt(), fullTrack.eta(), fullTrack.phi(), fullTrack.sign() > 0 ? (static_cast<uint32_t>(filterMapProbe) | (static_cast<uint32_t>(1) << 8)) : static_cast<uint32_t>(filterMapProbe));
            fMixingEvent->AddTrack2(mixingTrack);
          }
        } else {
          if (filterMap) {
            // we use the 8th bit to keep track of the track sign
            MixingHandler::MixingTrack mixingTrack(track1.pt(), track1.eta(), track1.phi(), track1.sign() > 0 ? (static_cast<uint32_t>(filterMap) | (static_cast<uint32_t>(1) << 8)) : static_cast<uint32_t>(filterMap));
            fMixingEvent->AddTrack1(mixingTrack);
          }
          if (filterMapProbe) {
            // we use the 8th bit to keep track of the track sign
            MixingHandler::MixingTrack mixingTrack(track1.pt(), track1.eta(), track1.phi(), track1.sign() > 0 ? (static_cast<uint32_t>(filterMapProbe) | (static_cast<uint32_t>(1) << 8)) : static_cast<uint32_t>(filterMapProbe));
            fMixingEvent->AddTrack2(mixingTrack);
          }
        }
      }
    } // end loop over tracks
  }

  template <bool isReassoc, int TPairType, uint32_t TTrackFillMap, typename TFullTracks, typename TTracks, typename TEvent>
  void runDalitzPairing(TTracks const& tracks1, TTracks const& tracks2, TEvent const& collision)
  {
    if (isReassoc & fConfigOptions.fRemoveDoubleCounting) {
      fDalitzmapAmbiguity.clear();
      fDalitzmapProbeAmbiguity.clear();
    }
    fSkipEvent = true;

    for (const auto& track1 : tracks1) {
      int trackIdx1 = 0;
      bool isTrack1P = false;

      if constexpr (isReassoc) {
        auto const& fullTrack1 = track1.template track_as<TFullTracks>();
        trackIdx1 = fullTrack1.globalIndex();
        isTrack1P = fullTrack1.sign() > 0;
      } else {
        trackIdx1 = track1.globalIndex();
        isTrack1P = track1.sign() > 0;
      }

      if (!fTrackmap[trackIdx1]) {
        continue;
      }

      for (const auto& track2 : tracks2) {
        int trackIdx2 = 0;
        bool isLikeSign = false;
        if constexpr (isReassoc) {
          auto const& fullTrack2 = track2.template track_as<TFullTracks>();
          trackIdx2 = fullTrack2.globalIndex();
          isLikeSign = (isTrack1P && (fullTrack2.sign() > 0)) || (!isTrack1P && (fullTrack2.sign() < 0));
        } else {
          trackIdx2 = track2.globalIndex();
          isLikeSign = (isTrack1P && (track2.sign() > 0)) || (!isTrack1P && (track2.sign() < 0));
        }

        if (trackIdx1 == trackIdx2) {
          continue;
        }
        if (!fIsTagAndProbe && trackIdx1 >= trackIdx2) {
          continue;
        }
        if (!fConfigOptions.fConfigEnableLikeSign && isLikeSign) {
          continue;
        }

        uint8_t twoTracksFilterMap = fTrackmap[trackIdx1] & (fIsTagAndProbe ? fTrackmapProbe[trackIdx2] : fTrackmap[trackIdx2]);
        if (!twoTracksFilterMap) {
          continue;
        }

        // pairing
        if constexpr (isReassoc) {
          auto const& fullTrack1 = track1.template track_as<TFullTracks>();
          auto const& fullTrack2 = track2.template track_as<TFullTracks>();
          VarManager::FillPair<TPairType, TTrackFillMap>(fullTrack1, fullTrack2);
        } else {
          VarManager::FillPair<TPairType, TTrackFillMap>(track1, track2);
        }

        // Fill pair selection map and fill pair histogram
        int icut = 0;
        auto trackCut = fTrackCuts.begin();
        uint8_t pairFilterMap = static_cast<uint8_t>(0);
        for (auto pairCut = fPairCuts.begin(); pairCut != fPairCuts.end(); pairCut++, trackCut++, icut++) {
          if (!(twoTracksFilterMap & (static_cast<uint8_t>(1) << icut))) {
            continue;
          }
          if ((*pairCut).isSelected(static_cast<float*>(VarManager::fgValues))) {
            fSkipEvent = false;
            bool isPairAlreadySelected = false;
            if (isReassoc & fConfigOptions.fRemoveDoubleCounting) {
              // if we remove double counting and the pair is already selected, we don't fill the histograms
              std::pair<int, int> iPair(trackIdx1, trackIdx2);
              if (fAmbiguousPairs.contains(iPair)) {
                if (fAmbiguousPairs[iPair] & (static_cast<uint8_t>(1) << icut)) { // if this pair is already stored with this cut
                  isPairAlreadySelected = true;
                } else {
                  fAmbiguousPairs[iPair] |= static_cast<uint8_t>(1) << icut;
                }
              } else {
                fAmbiguousPairs[iPair] = static_cast<uint8_t>(1) << icut;
              }
            }
            if (!isPairAlreadySelected) {
              pairFilterMap |= (static_cast<uint8_t>(1) << icut);
            }
            if (!isLikeSign) {
              if (isReassoc & fConfigOptions.fRemoveDoubleCounting) {
                // if we want to remove double-counting, we fill separately the map for this event and for previous ones, in order to check if it was previously selected
                fDalitzmapAmbiguity[trackIdx1] |= (static_cast<uint8_t>(1) << icut);
              } else {
                fDalitzmap[trackIdx1] |= (static_cast<uint8_t>(1) << icut);
              }
              if (fIsTagAndProbe) {
                if (isReassoc & fConfigOptions.fRemoveDoubleCounting) {
                  fDalitzmapProbeAmbiguity[trackIdx2] |= (static_cast<uint8_t>(1) << icut);
                } else {
                  fDalitzmapProbe[trackIdx2] |= (static_cast<uint8_t>(1) << icut);
                }
                if (fConfigOptions.fQA && !isPairAlreadySelected) {
                  fHistMan->FillHistClass(Form("Pair_%s_%s_%s", (*trackCut).GetName(), fTrackCutsProbe.at(icut).GetName(), (*pairCut).GetName()), static_cast<float*>(VarManager::fgValues));
                }
              } else {
                if (isReassoc & fConfigOptions.fRemoveDoubleCounting) {
                  fDalitzmapAmbiguity[trackIdx2] |= (static_cast<uint8_t>(1) << icut);
                } else {
                  fDalitzmap[trackIdx2] |= (static_cast<uint8_t>(1) << icut);
                }
                if (fConfigOptions.fQA && !isPairAlreadySelected) {
                  fHistMan->FillHistClass(Form("Pair_%s_%s", (*trackCut).GetName(), (*pairCut).GetName()), static_cast<float*>(VarManager::fgValues));
                }
              }
            } else {
              if (fConfigOptions.fQA && !isPairAlreadySelected) {
                fHistMan->FillHistClass(fIsTagAndProbe ? Form("PairLS_%s_%s_%s", (*trackCut).GetName(), fTrackCutsProbe.at(icut).GetName(), (*pairCut).GetName()) : Form("PairLS_%s_%s", (*trackCut).GetName(), (*pairCut).GetName()), static_cast<float*>(VarManager::fgValues));
                if (fConfigOptions.fConfigBitsToPropagate == 2) {
                  fDalitzmapLS[trackIdx1] |= (static_cast<uint8_t>(1) << icut);
                  fDalitzmapLS[trackIdx2] |= (static_cast<uint8_t>(1) << icut);
                }
              }
            } // end if like-sign
          } // end if isSelected
        } // end cut loop

        if (pairFilterMap && VarManager::fgValues[VarManager::kMass] > fConfigCuts.fTableMassLow && VarManager::fgValues[VarManager::kMass] < fConfigCuts.fTableMassHigh) {
          // cut on mass, in particular allows for different mass cuts in trees and histograms
          if constexpr (isReassoc) {
            auto const& fullTrack1 = track1.template track_as<TFullTracks>();
            auto const& fullTrack2 = track2.template track_as<TFullTracks>();
            VarManager::FillTrackCollision<TTrackFillMap>(fullTrack2, collision);
            shiftDCAz(fullTrack2, collision);
            dalitzInfo(pairFilterMap, fullTrack1.pt() * fullTrack1.sign(), fullTrack1.eta(), fullTrack1.phi(),
                       fullTrack2.pt() * fullTrack2.sign(), fullTrack2.eta(), fullTrack2.phi(),
                       fullTrack2.itsClusterMap(), fullTrack2.tpcChi2NCl(), fullTrack2.tpcNClsFound() == 256 ? 0 : fullTrack2.tpcNClsFound(),
                       VarManager::fgValues[VarManager::kTrackDCAxy], VarManager::fgValues[VarManager::kTrackDCAz],
                       collision.centFT0C(), collision.trackOccupancyInTimeRange(), collision.ft0cOccupancyInTimeRange());
          } else {
            dalitzInfo(pairFilterMap, track1.pt() * track1.sign(), track1.eta(), track1.phi(), track2.pt() * track2.sign(), track2.eta(), track2.phi(),
                       track2.itsClusterMap(), track2.tpcChi2NCl(), track2.tpcNClsFound() == 256 ? 0 : track2.tpcNClsFound(),
                       track2.dcaXY(), track2.dcaZ(),
                       collision.centFT0C(), collision.trackOccupancyInTimeRange(), collision.ft0cOccupancyInTimeRange());
          }
        }
      }
    } // end of tracksP,N loop

    // Fill Hists
    if (fConfigOptions.fQA && !fSkipEvent) {
      for (const auto& track : tracks1) {
        auto filterMap = static_cast<uint8_t>(0);
        auto filterMapProbe = static_cast<uint8_t>(0);
        if constexpr (isReassoc) {
          auto const& fullTrack = track.template track_as<TFullTracks>();
          filterMap = fDalitzmap[fullTrack.globalIndex()];           // cppcheck-suppress redundantInitialization
          filterMapProbe = fDalitzmapProbe[fullTrack.globalIndex()]; // cppcheck-suppress redundantInitialization
          if (fConfigOptions.fRemoveDoubleCounting) {
            // we remove track selections which were already selected before
            uint8_t currentFilterMap = fDalitzmapAmbiguity[fullTrack.globalIndex()];
            uint8_t currentFilterMapProbe = fDalitzmapProbeAmbiguity[fullTrack.globalIndex()];
            filterMap = currentFilterMap & ~filterMap;
            filterMapProbe = currentFilterMapProbe & ~filterMapProbe;
            // Then only we can fill the final map
            fDalitzmap[fullTrack.globalIndex()] |= fDalitzmapAmbiguity[fullTrack.globalIndex()];
            fDalitzmapProbe[fullTrack.globalIndex()] |= fDalitzmapProbeAmbiguity[fullTrack.globalIndex()];
          }

          if (!filterMap && !filterMapProbe) {
            continue;
          }

          VarManager::FillTrack<TTrackFillMap>(fullTrack);
          // The caveat here is that we only fill the DCA to the first selected collision
          VarManager::FillTrackCollision<TTrackFillMap>(fullTrack, collision);
          // if the track is TPC only, we shift it in z to be compatible with vertex time
          shiftDCAz(fullTrack, collision);
        } else {
          filterMap = fDalitzmap[track.globalIndex()];
          filterMapProbe = fDalitzmapProbe[track.globalIndex()];

          if (!filterMap && !filterMapProbe) {
            continue;
          }

          VarManager::FillTrack<TTrackFillMap>(track);
        }

        int icut = 0;
        auto trackCut = fTrackCuts.begin();
        for (auto pairCut = fPairCuts.begin(); pairCut != fPairCuts.end(); pairCut++, trackCut++, icut++) {
          if (filterMap & (static_cast<uint8_t>(1) << icut)) {
            dynamic_cast<TH1I*>(fStatsList->At(0))->Fill(fIsTagAndProbe ? 2 * icut + 1 : icut + 1);
            fHistMan->FillHistClass(fIsTagAndProbe ? Form("TrackBarrelTag_%s_%s_%s", (*trackCut).GetName(), fTrackCutsProbe.at(icut).GetName(), (*pairCut).GetName()) : Form("TrackBarrel_%s_%s", (*trackCut).GetName(), (*pairCut).GetName()), static_cast<float*>(VarManager::fgValues));
          }
          if (filterMapProbe & (static_cast<uint8_t>(1) << icut)) {
            dynamic_cast<TH1I*>(fStatsList->At(0))->Fill(2 * icut + 2);
            fHistMan->FillHistClass(Form("TrackBarrelProbe_%s_%s_%s", (*trackCut).GetName(), fTrackCutsProbe.at(icut).GetName(), (*pairCut).GetName()), static_cast<float*>(VarManager::fgValues));
          }
        }
      }
    }
  }

  template <typename TTracks, typename TEvent>
  void shiftDCAz(TTracks const& track, TEvent const& collision)
  {
    // shift track DCAz from the var manager if track is a TPC only track
    if (!track.hasITS() && !track.hasTOF() && !track.hasTRD() && fVdrift > 0. && fConfigOptions.fConfigShiftTPConly) {
      float tTB = 0.;
      if (collision.collisionTimeRes() < 0.f || track.collisionId() < 0) { // use track data
        tTB = track.trackTime();
      } else {
        // The TPC track can be associated to a different BC than the one the collision under assumption is;
        // we need to calculate the difference and subtract this from the trackTime()
        const auto trackBC = track.template collision_as<MyEventsWithCent>().template bc_as<aod::BCsWithTimestamps>().globalBC();
        const auto colBC = collision.template foundBC_as<aod::BCsWithTimestamps>().globalBC();
        float sign{1.f};
        uint64_t diffBC{0};
        if (colBC < trackBC) {
          sign = -1.f;
          diffBC = (trackBC - colBC);
        } else {
          diffBC = (colBC - trackBC);
        }
        float diffBCNS = sign * static_cast<float>(diffBC) * static_cast<float>(o2::constants::lhc::LHCBunchSpacingNS);
        tTB = collision.collisionTime() + diffBCNS;
      }
      float dTime = tTB - track.trackTime();
      float dDrift = dTime * fVdrift;
      VarManager::fgValues[VarManager::kTrackDCAz] += ((track.tgl() < 0.) ? -dDrift : dDrift);
    }
  }

  void runMixing()
  {
    // run the mixing with the events in the pool corresponding to this event
    auto& pool = fMixingHandler.GetPool(fMixingHandler.FindEventCategory(static_cast<float*>(VarManager::fgValues)));

    // Bit 8 is a special bit in this case (keeping track sign), so we don't want it to be erased, except when everything else is empty
    uint32_t bitMask = (static_cast<uint32_t>(1) << 8);
    fMixingEvent->ClearFilteringMask(bitMask);

    for (auto& poolEvent : pool.events) { // o2-linter: disable=const-ref-in-for-loop (false positive, it cannot be made const since it is modified within the loop)
      if ((poolEvent.filteringMask & static_cast<uint32_t>(255)) == 0) {
        // all other bits have been erased, so we can also mark bit 8 for deletion
        poolEvent.filteringMask |= bitMask;
        poolEvent.counters[8] = fMixingHandler.GetPoolDepth();
      }
      for (auto const& t1 : fMixingEvent->tracks1) {
        // tag from event 1 and probe from event 2. If not tag and probe method, all tracks are in tracks1 array
        for (auto const& t2 : (fIsTagAndProbe ? poolEvent.tracks2 : poolEvent.tracks1)) {
          // check the two-track filter for the mixed pair
          auto mixedTwoTrackFilter = static_cast<uint8_t>(t1.filteringFlags & t2.filteringFlags & static_cast<uint32_t>(255)); // we keep only first 8 bits
          if (mixedTwoTrackFilter == 0) {
            continue;
          }
          VarManager::FillPairMEAcrossTFs(t1, t2);
          if (fIsTagAndProbe) {
            // if we run with tag-and-probe method, we often want quantities as a function of kinematics of the probe, so they need to be filled
            // (They are not filled by default in the FillPairMEAcrossTFs) to keep it light
            VarManager::fgValues[VarManager::kPt2] = t2.pt;
            VarManager::fgValues[VarManager::kEta2] = t2.eta;
            VarManager::fgValues[VarManager::kPhi2] = t2.phi;
          }
          bool isLS = (t1.filteringFlags & (static_cast<uint32_t>(1) << 8)) == (t2.filteringFlags & (static_cast<uint32_t>(1) << 8));
          for (uint32_t icut = 0; icut < fPairCuts.size(); icut++) {
            if (((mixedTwoTrackFilter & (static_cast<uint8_t>(1) << icut)) != 0) && fPairCuts.at(icut).isSelected(static_cast<float*>(VarManager::fgValues))) {
              if (fIsTagAndProbe) {
                if (!isLS) {
                  fHistMan->FillHistClass(Form("PairME_%s_%s_%s", fTrackCuts.at(icut).GetName(), fTrackCutsProbe.at(icut).GetName(), fPairCuts.at(icut).GetName()), static_cast<float*>(VarManager::fgValues));
                } else {
                  fHistMan->FillHistClass(Form("PairMELS_%s_%s_%s", fTrackCuts.at(icut).GetName(), fTrackCutsProbe.at(icut).GetName(), fPairCuts.at(icut).GetName()), static_cast<float*>(VarManager::fgValues));
                }
              } else {
                if (!isLS) {
                  fHistMan->FillHistClass(Form("PairME_%s_%s", fTrackCuts.at(icut).GetName(), fPairCuts.at(icut).GetName()), static_cast<float*>(VarManager::fgValues));
                } else {
                  fHistMan->FillHistClass(Form("PairMELS_%s_%s", fTrackCuts.at(icut).GetName(), fPairCuts.at(icut).GetName()), static_cast<float*>(VarManager::fgValues));
                }
              }
            }
          }
        }
      }
      if (fIsTagAndProbe) {
        for (auto const& t2 : fMixingEvent->tracks2) {
          // tag from event 2 and probe from event 1
          for (auto const& t1 : poolEvent.tracks1) {
            auto mixedTwoTrackFilter = static_cast<uint8_t>(t1.filteringFlags & t2.filteringFlags & static_cast<uint32_t>(255)); // we keep only first 8 bits
            if (mixedTwoTrackFilter == 0) {
              continue;
            }
            VarManager::FillPairMEAcrossTFs(t1, t2);
            if (fIsTagAndProbe) {
              // if we run with tag-and-probe method, we often want quantities as a function of kinematics of the probe, so they need to be filled
              // (They are not filled by default in the FillPairMEAcrossTFs to keep it light)
              VarManager::fgValues[VarManager::kPt2] = t2.pt;
              VarManager::fgValues[VarManager::kEta2] = t2.eta;
              VarManager::fgValues[VarManager::kPhi2] = t2.phi;
              VarManager::fgValues[VarManager::kDeltaEtaPair2] = t1.eta - t2.eta;
              VarManager::fgValues[VarManager::kDeltaPhiPair] = t1.phi - t2.phi;
            }
            bool isLS = (t1.filteringFlags & (static_cast<uint32_t>(1) << 8)) == (t2.filteringFlags & (static_cast<uint32_t>(1) << 8));
            for (uint32_t icut = 0; icut < fPairCuts.size(); icut++) {
              if (((mixedTwoTrackFilter & (static_cast<uint8_t>(1) << icut)) != 0) && fPairCuts.at(icut).isSelected(static_cast<float*>(VarManager::fgValues))) {
                if (!isLS) {
                  fHistMan->FillHistClass(Form("PairME_%s_%s_%s", fTrackCuts.at(icut).GetName(), fTrackCutsProbe.at(icut).GetName(), fPairCuts.at(icut).GetName()), static_cast<float*>(VarManager::fgValues));
                } else {
                  fHistMan->FillHistClass(Form("PairMELS_%s_%s_%s", fTrackCuts.at(icut).GetName(), fTrackCutsProbe.at(icut).GetName(), fPairCuts.at(icut).GetName()), static_cast<float*>(VarManager::fgValues));
                }
              }
            }
          } // end loop on tracks of event 1
        } // end loop on tracks of event 2
      } // end if tag and probe
    } // end loop on events from the pool
    // add the current event to the pool
    pool.UpdatePool(*fMixingEvent, fMixingHandler.GetPoolDepth());
  }

  void initNewRun(int64_t timestamp)
  {

    VarManager::ResetValues(0, VarManager::kNRunWiseVariables);

    // We setup the magnetic field, because the conversion rejection cut might depend on it
    float magField = 0.;
    if (fConfigOptions.fUseRemoteField.value) {
      grpmag = fCCDB->getForTimeStamp<o2::parameters::GRPMagField>(fConfigOptions.grpmagPath, timestamp);
      if (grpmag != nullptr) {
        magField = grpmag->getNominalL3Field();
      } else {
        LOGF(fatal, "GRP object is not available in CCDB at timestamp=%llu", timestamp);
      }
    } else {
      magField = fConfigOptions.fConfigMagField.value;
    }
    LOGF(info, "setting mag field to %f", magField);
    if (magField == 0.) {
      LOGF(fatal, "magnetic field not set correctly, please check");
    }
    VarManager::SetMagneticField(magField);

    if (fConfigOptions.fConfigComputeTPCpostCalib) {
      auto calibList = fCCDB->getForTimeStamp<TList>(fConfigOptions.fConfigCcdbPathTPC.value, timestamp);
      VarManager::SetCalibrationObject(VarManager::kTPCElectronMean, calibList->FindObject("mean_map_electron"));
      VarManager::SetCalibrationObject(VarManager::kTPCElectronSigma, calibList->FindObject("sigma_map_electron"));
      VarManager::SetCalibrationObject(VarManager::kTPCPionMean, calibList->FindObject("mean_map_pion"));
      VarManager::SetCalibrationObject(VarManager::kTPCPionSigma, calibList->FindObject("sigma_map_pion"));
      VarManager::SetCalibrationObject(VarManager::kTPCProtonMean, calibList->FindObject("mean_map_proton"));
      VarManager::SetCalibrationObject(VarManager::kTPCProtonSigma, calibList->FindObject("sigma_map_proton"));
    }
  }

  void initNewDF(int64_t timestamp)
  {
    if (fConfigOptions.fConfigShiftTPConly && (timestamp < fFirstTime || timestamp > fLastTime)) {
      std::map<std::string, std::string> headers;
      const auto& vd = fCCDB->getForTimeStamp<o2::tpc::VDriftCorrFact>("TPC/Calib/VDriftTgl", timestamp, &headers);
      fVdrift = vd->refVDrift * vd->corrFact * 1e-3;
      fFirstTime = stol(headers["Valid-From"]);
      fLastTime = stol(headers["Valid-Until"]);
      headers.clear();
      LOGF(info, "updated v drift with %f cm/ns, valid from %d to %d, current timestamp: %d", fVdrift, fFirstTime, fLastTime, timestamp);
    }
  }

  void processFullTracks(MyEventsWithCent const& collisions, aod::BCsWithTimestamps const&, soa::Filtered<MyBarrelTracks> const& filteredTracks, MyBarrelTracks const& tracks)
  {
    const int pairType = VarManager::kDecayToEE;
    fDalitzmap.clear();
    fDalitzmapProbe.clear();
    fDalitzmapLS.clear();

    bool initDFDone = false; // some quantities might need to be updated for each dataframe

    for (const auto& collision : collisions) {
      fTrackmap.clear();
      fTrackmapProbe.clear();
      VarManager::ResetValues(VarManager::kNRunWiseVariables, VarManager::kNBarrelTrackVariables);
      VarManager::FillEvent<EventFillMapWithCent>(collision);
      bool isEventSelected = fEventCut->isSelected(static_cast<float*>(VarManager::fgValues));

      if (isEventSelected) {
        dynamic_cast<TH1I*>(fStatsList->At(0))->Fill(0);

        auto bc = collision.template bc_as<aod::BCsWithTimestamps>();

        if (fCurrentRun != bc.runNumber()) {
          initNewRun(bc.timestamp());
          fCurrentRun = bc.runNumber();
        }

        if (!initDFDone) {
          initNewDF(bc.timestamp());
          initDFDone = true;
        }

        if (fConfigOptions.fRunEventMixing) {
          fMixingEvent = new MixingHandler::MixingEvent();
        }

        auto groupedFilteredTracks = filteredTracks.sliceBy(perCollision, collision.globalIndex());
        runTrackSelection<false, TrackFillMap, MyBarrelTracks>(groupedFilteredTracks, nullptr);
        if (!fSkipEvent) {
          runDalitzPairing<false, pairType, TrackFillMap, MyBarrelTracks>(groupedFilteredTracks, groupedFilteredTracks, collision);
        }

        if (fConfigOptions.fRunEventMixing) {
          if (!fMixingEvent->tracks1.empty()) {
            // we require that there is at least one tag track in the event to avoid having the pool full of events with only probe tracks which become useless for mixing
            runMixing();
          }
          delete fMixingEvent;
        }
      }
    }

    if (fIsOutputRequested) {
      if (fConfigOptions.fConfigBitsToPropagate == 0) {
        for (const auto& track : tracks) { // Fill dalitz bits
          dalitzbits(fIsTagAndProbe ? fDalitzmapProbe[track.globalIndex()] : fDalitzmap[track.globalIndex()]);
        }
      }
      if (fConfigOptions.fConfigBitsToPropagate == 1) {
        for (const auto& track : tracks) { // Fill dalitz bits
          dalitzbits(fDalitzmapProbe[track.globalIndex()] | fDalitzmap[track.globalIndex()]);
        }
      }
      if (fConfigOptions.fConfigBitsToPropagate == 2) {
        for (const auto& track : tracks) { // Fill dalitz bits
          dalitzbits(fDalitzmapLS[track.globalIndex()]);
        }
      }
    }
  }

  void processFullTracksWithAssoc(MyEventsWithCent const& collisions, aod::BCsWithTimestamps const&, MyBarrelTracks const& tracks, TrackAssoc const& trackAssocs)
  {

    const int pairType = VarManager::kDecayToEE;
    fDalitzmap.clear();
    fDalitzmapProbe.clear();
    fDalitzmapLS.clear();
    fDalitzmapAmbiguity.clear();
    fDalitzmapProbeAmbiguity.clear();
    fAmbiguousPairs.clear();

    bool initDFDone = false; // some quantities might need to be updated for each dataframe

    for (const auto& collision : collisions) {
      fTrackmap.clear();
      fTrackmapProbe.clear();
      VarManager::ResetValues(VarManager::kNRunWiseVariables, VarManager::kNBarrelTrackVariables);
      VarManager::FillEvent<EventFillMapWithCent>(collision);
      bool isEventSelected = fEventCut->isSelected(static_cast<float*>(VarManager::fgValues));

      if (isEventSelected) {

        dynamic_cast<TH1I*>(fStatsList->At(0))->Fill(0);

        auto bc = collision.template bc_as<aod::BCsWithTimestamps>();

        if (fCurrentRun != bc.runNumber()) {
          initNewRun(bc.timestamp());
          fCurrentRun = bc.runNumber();
        }

        if (!initDFDone) {
          initNewDF(bc.timestamp());
          initDFDone = true;
        }

        if (fConfigOptions.fRunEventMixing) {
          fMixingEvent = new MixingHandler::MixingEvent();
        }

        auto groupedTracksAssoc = trackAssocs.sliceBy(trackIndicesPerCollision, collision.globalIndex());
        runTrackSelection<true, TrackFillMap, MyBarrelTracks>(groupedTracksAssoc, collision);
        if (!fSkipEvent) {
          runDalitzPairing<true, pairType, TrackFillMap, MyBarrelTracks>(groupedTracksAssoc, groupedTracksAssoc, collision);
        }
        if (fConfigOptions.fRunEventMixing) {
          if (!fMixingEvent->tracks1.empty()) {
            // we require that there is at least one tag track in the event to avoid having the pool full of events with only probe tracks which are then useless
            // In addition, this allows to avoid mixing events which are too close in time, which could contain tracks from the same event due to track-to-collision reassociation
            runMixing();
          }
          delete fMixingEvent;
        }
      }
    }

    if (fIsOutputRequested) {
      if (fConfigOptions.fConfigBitsToPropagate == 0) {
        for (const auto& track : tracks) { // Fill dalitz bits
          dalitzbits(fIsTagAndProbe ? fDalitzmapProbe[track.globalIndex()] : fDalitzmap[track.globalIndex()]);
        }
      }
      if (fConfigOptions.fConfigBitsToPropagate == 1) {
        for (const auto& track : tracks) { // Fill dalitz bits
          dalitzbits(fDalitzmapProbe[track.globalIndex()] | fDalitzmap[track.globalIndex()]);
        }
      }
      if (fConfigOptions.fConfigBitsToPropagate == 2) {
        for (const auto& track : tracks) { // Fill dalitz bits
          dalitzbits(fDalitzmapLS[track.globalIndex()]);
        }
      }
    }
  }

  void processFullTracksWithAssocNoTOF(MyEventsWithCent const& collisions, aod::BCsWithTimestamps const&, MyBarrelTracksNoTOF const& tracks, TrackAssoc const& trackAssocs)
  {

    const int pairType = VarManager::kDecayToEE;
    fDalitzmap.clear();
    fDalitzmapProbe.clear();
    fDalitzmapLS.clear();
    fDalitzmapAmbiguity.clear();
    fDalitzmapProbeAmbiguity.clear();
    fAmbiguousPairs.clear();

    bool initDFDone = false; // some quantities might need to be updated for each dataframe

    for (const auto& collision : collisions) {
      fTrackmap.clear();
      fTrackmapProbe.clear();
      VarManager::ResetValues(VarManager::kNRunWiseVariables, VarManager::kNBarrelTrackVariables);
      VarManager::FillEvent<EventFillMapWithCent>(collision);
      bool isEventSelected = fEventCut->isSelected(static_cast<float*>(VarManager::fgValues));

      if (isEventSelected) {

        dynamic_cast<TH1I*>(fStatsList->At(0))->Fill(0);

        auto bc = collision.template bc_as<aod::BCsWithTimestamps>();

        if (fCurrentRun != bc.runNumber()) {
          initNewRun(bc.timestamp());
          fCurrentRun = bc.runNumber();
        }

        if (!initDFDone) {
          initNewDF(bc.timestamp());
          initDFDone = true;
        }

        if (fConfigOptions.fRunEventMixing) {
          fMixingEvent = new MixingHandler::MixingEvent();
        }

        auto groupedTracksAssoc = trackAssocs.sliceBy(trackIndicesPerCollision, collision.globalIndex());
        runTrackSelection<true, TrackFillMapNoTOF, MyBarrelTracksNoTOF>(groupedTracksAssoc, collision);
        if (!fSkipEvent) {
          runDalitzPairing<true, pairType, TrackFillMapNoTOF, MyBarrelTracksNoTOF>(groupedTracksAssoc, groupedTracksAssoc, collision);
        }
        if (fConfigOptions.fRunEventMixing) {
          if (!fMixingEvent->tracks1.empty()) {
            // we require that there is at least one tag track in the event to avoid having the pool full of events with only probe tracks which are then useless
            // In addition, this allows to avoid mixing events which are too close in time, which could contain tracks from the same event due to track-to-collision reassociation
            runMixing();
          }
          delete fMixingEvent;
        }
      }
    }

    if (fIsOutputRequested) {
      if (fConfigOptions.fConfigBitsToPropagate == 0) {
        for (const auto& track : tracks) { // Fill dalitz bits
          dalitzbits(fIsTagAndProbe ? fDalitzmapProbe[track.globalIndex()] : fDalitzmap[track.globalIndex()]);
        }
      }
      if (fConfigOptions.fConfigBitsToPropagate == 1) {
        for (const auto& track : tracks) { // Fill dalitz bits
          dalitzbits(fDalitzmapProbe[track.globalIndex()] | fDalitzmap[track.globalIndex()]);
        }
      }
      if (fConfigOptions.fConfigBitsToPropagate == 2) {
        for (const auto& track : tracks) { // Fill dalitz bits
          dalitzbits(fDalitzmapLS[track.globalIndex()]);
        }
      }
    }
  }

  void processDummy(MyEventsWithCent const&)
  {
  }

  PROCESS_SWITCH(DalitzSelection, processFullTracksWithAssocNoTOF, "Run Dalitz selection on AO2D tables with reassociation and without TOF PID", false);
  PROCESS_SWITCH(DalitzSelection, processFullTracksWithAssoc, "Run Dalitz selection on AO2D tables with reassociation", false);
  PROCESS_SWITCH(DalitzSelection, processFullTracks, "Run Dalitz selection on AO2D tables", false);
  PROCESS_SWITCH(DalitzSelection, processDummy, "Do nothing", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{
    adaptAnalysisTask<DalitzSelection>(cfgc)};
}
