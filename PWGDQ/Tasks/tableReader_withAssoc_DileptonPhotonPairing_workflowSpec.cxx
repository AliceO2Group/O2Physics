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
/// \file tableReader_withAssoc_DileptonPhotonPairing_workflowSpec.cxx
/// \brief Dilepton - photon pairing on DQ skimmed data, e.g. chi_c -> J/psi gamma -> e+e- gamma
///
/// Inputs (all produced on the DQ skims, so everything shares ONE event selection):
///   - ReducedEvents + EventCuts (+ MixingHashes for mixing)   : analysis-event-selection
///   - Dielectrons(+Extra,+All)                               : analysis-same-event-pairing
///   - ReducedPhotons + ReducedPhotonLegs                     : dq-photon-skimmer (PWGDQ/TableProducer/dqPhotonSkimmer.cxx)
///     (PCM photons of the PWG-EM photon-conversion-builder, re-indexed to ReducedEvents at skimming time)
///   This workflow itself has no dependency on PWG-EM code.
///
/// Differences with respect to the 2024 prototype (ikantak/O2Physics, branch chic240205, AnalysisDileptonPhoton):
///   - photons are sliced by the DQ ReducedEvents index. The prototype sliced by the EM reduced-event index and
///     compared it with the DQ event index and the AO2D collision index: three index spaces that only agree if both
///     skims kept exactly the same events in the same order (the origin of the event-counting problem)
///   - the dilepton legs are taken with rawIteratorAt(index), without the hard-coded index offset of the prototype
///   - photon selection is applied (the prototype parsed cfgPhotonCuts but never used them)
///   - photons sharing an AO2D track with a J/psi leg are rejected
///   - histograms per dilepton leg cut, photon QA before/after selection, event counter for normalisation
///   - mixed-event pairing (dilepton of one event x photons of another, both orders)
///   - optional candidate table for unbinned fits / ML
///
/// Author: (proposal based on the 2024 prototype by I. Kantak)

#include "PWGDQ/Tasks/tableReader_withAssoc.h"

#include <Framework/AnalysisTask.h>
#include <Framework/runDataProcessing.h>

#include <TH1D.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

// ---------------------------------------------------------------------------------------------
// Output candidate table (optional)
namespace o2::aod
{
namespace dileptonphoton
{
DECLARE_SOA_INDEX_COLUMN(ReducedEvent, reducedevent); //! event of the dilepton
DECLARE_SOA_COLUMN(Mass, mass, float);                //! m(l+l- gamma) (GeV/c2)
DECLARE_SOA_COLUMN(DeltaMass, deltaMass, float);      //! m(l+l- gamma) - m(l+l-) (GeV/c2)
DECLARE_SOA_COLUMN(Pt, pt, float);                    //! pT of the triplet (GeV/c)
DECLARE_SOA_COLUMN(Rap, rap, float);                  //! rapidity of the triplet
DECLARE_SOA_COLUMN(MassLL, massLL, float);            //! dilepton mass (GeV/c2)
DECLARE_SOA_COLUMN(PtLL, ptLL, float);                //! dilepton pT (GeV/c)
DECLARE_SOA_COLUMN(PtGamma, ptGamma, float);          //! photon pT (GeV/c)
DECLARE_SOA_COLUMN(EtaGamma, etaGamma, float);        //! photon eta
DECLARE_SOA_COLUMN(RGamma, rGamma, float);            //! photon conversion radius (cm)
DECLARE_SOA_COLUMN(LegCutMap, legCutMap, uint32_t);   //! dilepton leg cuts passed (bits as in analysis-track-selection)
DECLARE_SOA_COLUMN(InAcceptance, inAcceptance, bool); //! legs, photon and triplet inside the acceptance cuts
DECLARE_SOA_COLUMN(IsMixedEvent, isMixedEvent, bool); //! false: same event, true: mixed event
} // namespace dileptonphoton
DECLARE_SOA_TABLE(DileptonPhotonCands, "AOD", "DQLLGAMMACAND", //!
                  dileptonphoton::ReducedEventId, dileptonphoton::Mass, dileptonphoton::DeltaMass, dileptonphoton::Pt, dileptonphoton::Rap,
                  dileptonphoton::MassLL, dileptonphoton::PtLL, dileptonphoton::PtGamma, dileptonphoton::EtaGamma, dileptonphoton::RGamma,
                  dileptonphoton::LegCutMap, dileptonphoton::InAcceptance, dileptonphoton::IsMixedEvent);
} // namespace o2::aod

using MyPhotons = o2::soa::Join<o2::aod::ReducedPhotons, o2::aod::ReducedPhotonLegs>;
using MyBarrelTracksWithInfo = o2::soa::Join<o2::aod::ReducedTracks, o2::aod::ReducedTracksBarrel, o2::aod::ReducedTracksBarrelPID, o2::aod::ReducedTracksBarrelInfo>;

// ---------------------------------------------------------------------------------------------
struct AnalysisDileptonPhoton {
  o2::framework::Produces<o2::aod::DileptonPhotonCands> candidatesTable;
  o2::framework::OutputObj<THashList> fOutputList{"output"};
  o2::framework::OutputObj<TH1D> fEventCounter{TH1D("EventCounter", "Events analysed (same-event pairing);;events", 4, 0.5, 4.5)};

  // dilepton selection (applied on top of the leg cuts used to build the dileptons)
  o2::framework::Configurable<float> fConfigDileptonLowMass{"cfgDileptonLowMass", 2.5, "Low mass cut for the dileptons"};
  o2::framework::Configurable<float> fConfigDileptonHighMass{"cfgDileptonHighMass", 3.3, "High mass cut for the dileptons"};
  o2::framework::Configurable<float> fConfigDileptonLowPt{"cfgDileptonLowPt", 0.0, "Low pT cut for the dileptons"};
  o2::framework::Configurable<float> fConfigDileptonHighPt{"cfgDileptonHighPt", 1e5, "High pT cut for the dileptons"};
  o2::framework::Configurable<float> fConfigDileptonRapAbs{"cfgDileptonRapAbs", 0.9, "Max |y| of the dileptons"};
  o2::framework::Configurable<std::string> fConfigLegCuts{"cfgLegCuts", "", "Comma separated subset of the same-event-pairing leg cuts to use (empty: all of them)"};

  // photon selection (on top of the PWG-EM builder selection)
  struct : o2::framework::ConfigurableGroup {
    std::string prefix = "photonCuts";
    o2::framework::Configurable<float> minPt{"minPt", 0.1, "min photon pT (GeV/c)"};
    o2::framework::Configurable<float> maxEta{"maxEta", 0.9, "max photon |eta|"};
    o2::framework::Configurable<float> minCosPA{"minCosPA", 0.99, "min photon cos(PA)"};
    o2::framework::Configurable<float> maxPCA{"maxPCA", 1.5, "max distance between the legs (cm)"};
    o2::framework::Configurable<float> maxChi2NDF{"maxChi2NDF", 30., "max KF chi2/ndf"};
    o2::framework::Configurable<float> maxQtAP{"maxQtAP", 0.05, "Armenteros ellipse: max qT (GeV/c)"};
    o2::framework::Configurable<float> maxAlphaAP{"maxAlphaAP", 0.95, "Armenteros ellipse: max |alpha|"};
    o2::framework::Configurable<float> minRxy{"minRxy", 0., "min conversion radius (cm)"};
    o2::framework::Configurable<float> maxRxy{"maxRxy", 90., "max conversion radius (cm)"};
    o2::framework::Configurable<float> maxMGamma{"maxMGamma", 0.1, "max e+e- mass at the conversion point (GeV/c2)"};
    o2::framework::Configurable<float> maxAbsPsiPair{"maxAbsPsiPair", 999., "max |psi_pair| (999: off)"};
    o2::framework::Configurable<float> maxAbsDcaXY{"maxAbsDcaXY", 999., "max |DCAxy| of the photon to the PV (cm)"};
    o2::framework::Configurable<float> minLegTPCNSigmaEl{"minLegTPCNSigmaEl", -999., "min TPC n sigma_el of both legs"};
    o2::framework::Configurable<float> maxLegTPCNSigmaEl{"maxLegTPCNSigmaEl", 999., "max TPC n sigma_el of both legs"};
    o2::framework::Configurable<int> requireITSLegs{"requireITSLegs", 0, "number of legs with ITS hits required (0, 1 or 2)"};
  } fConfigPhoton;

  o2::framework::Configurable<bool> fConfigRejectSharedTracks{"cfgRejectSharedTracks", true, "reject photons sharing an AO2D track with a dilepton leg"};
  o2::framework::Configurable<bool> fConfigAcceptanceCut{"cfgAcceptanceCut", true, "also fill the 'Acc' histogram classes: |eta| of legs and photon and |y| of the triplet below cfgAcceptanceEta"};
  o2::framework::Configurable<float> fConfigAcceptanceEta{"cfgAcceptanceEta", 0.9, "acceptance cut value"};
  o2::framework::Configurable<int> fConfigMixingDepth{"cfgMixingDepth", 5, "Event mixing pool depth"};
  o2::framework::Configurable<bool> fConfigFillTable{"cfgFillCandidateTable", false, "write the DileptonPhotonCands table"};
  o2::framework::Configurable<float> fConfigTableMaxDeltaMass{"cfgTableMaxDeltaMass", 1.0, "write only candidates with m(llg)-m(ll) below this (GeV/c2)"};

  // NOTE: as in the other DQ reader tasks, filter expressions only see the default value of the configurables;
  //       the dilepton cuts are therefore applied again in the loop with the configured values
  o2::framework::expressions::Filter eventFilter = o2::aod::dqanalysisflags::isEventSelected > static_cast<uint8_t>(0);
  o2::framework::expressions::Filter dileptonFilter = o2::aod::reducedpair::sign == 0;

  constexpr static uint32_t fgDileptonFillMap = VarManager::ObjTypes::ReducedTrack | VarManager::ObjTypes::Pair;
  constexpr static uint32_t fgPhotonFillMap = VarManager::ObjTypes::ReducedTrack;

  float* fValuesDilepton = nullptr;
  float* fValuesPhoton = nullptr;
  float* fValuesTriplet = nullptr;
  HistogramManager* fHistMan = nullptr;

  // dilepton leg cuts: bit in the dilepton filterMap (= position in analysis-track-selection) and name
  std::vector<int> fLegCutBits;
  std::vector<TString> fLegCutNames;
  uint32_t fLegCutMask = 0;
  // pre-computed histogram class names, one per leg cut
  std::vector<TString> fHistDilepton, fHistSE, fHistSEAcc, fHistME, fHistMEAcc;

  o2::framework::NoBinningPolicy<o2::aod::dqanalysisflags::MixingHash> fHashBin;

  void addHistClass(const char* histClass, const char* group)
  {
    fHistMan->AddHistClass(histClass);
    o2::aod::dqhistograms::DefineHistograms(fHistMan, histClass, group);
  }

  void init(o2::framework::InitContext& context)
  {
    if (context.mOptions.get<bool>("processDummy")) {
      if (context.mOptions.get<bool>("processSkimmed") || context.mOptions.get<bool>("processMixedEvent")) {
        LOG(fatal) << "processDummy is enabled together with another process function";
      }
      return;
    }
    const bool isSE = context.mOptions.get<bool>("processSkimmed");
    const bool isME = context.mOptions.get<bool>("processMixedEvent");

    fValuesDilepton = new float[VarManager::kNVars];
    fValuesPhoton = new float[VarManager::kNVars];
    fValuesTriplet = new float[VarManager::kNVars];
    VarManager::SetDefaultVarNames();
    fHistMan = new HistogramManager("analysisHistos", "aa", VarManager::kNVars);
    fHistMan->SetUseDefaultVariableNames(true);
    fHistMan->SetDefaultVarNames(dqtablereader_helpers::varNames(), dqtablereader_helpers::varUnits());

    // ---- dilepton leg cuts: names and filterMap bits, from the upstream tasks
    std::string trackSelCuts;
    std::string trackSelCutsJSON;
    std::string pairingCuts;
    o2::common::core::getTaskOptionValue<std::string>(context, "analysis-track-selection", "cfgTrackCuts", trackSelCuts, false);
    o2::common::core::getTaskOptionValue<std::string>(context, "analysis-track-selection", "cfgBarrelTrackCutsJSON", trackSelCutsJSON, false);
    o2::common::core::getTaskOptionValue<std::string>(context, "analysis-same-event-pairing", "cfgTrackCuts", pairingCuts, false);

    std::vector<TString> trackCutNames;
    if (!trackSelCuts.empty()) {
      std::unique_ptr<TObjArray> arr(TString(trackSelCuts).Tokenize(","));
      for (int i = 0; i < arr->GetEntries(); i++) {
        trackCutNames.emplace_back(arr->At(i)->GetName());
      }
    }
    if (!trackSelCutsJSON.empty()) {
      for (auto const* cut : o2::aod::dqcuts::getCutsFromJSON(trackSelCutsJSON.data())) {
        trackCutNames.emplace_back(cut->GetName());
      }
    }
    if (trackCutNames.empty()) {
      LOG(fatal) << "No barrel track cuts found in analysis-track-selection";
    }
    if (pairingCuts.empty()) {
      LOG(fatal) << "No track cuts found in analysis-same-event-pairing: dileptons cannot be matched to leg cuts";
    }
    std::unique_ptr<TObjArray> pairingArr(TString(pairingCuts).Tokenize(","));
    std::unique_ptr<TObjArray> requestedArr(TString(fConfigLegCuts.value).Tokenize(","));
    for (size_t icut = 0; icut < trackCutNames.size(); icut++) {
      if (!pairingArr->FindObject(trackCutNames[icut].Data())) {
        continue; // not used to build dileptons
      }
      if (requestedArr->GetEntries() > 0 && !requestedArr->FindObject(trackCutNames[icut].Data())) {
        continue; // not requested here
      }
      if (icut >= 28) { // bits 28-31 of the filterMap hold the ambiguity flags
        LOG(fatal) << "Leg cut index " << icut << " >= 28 cannot be used";
      }
      fLegCutBits.push_back(static_cast<int>(icut));
      fLegCutNames.push_back(trackCutNames[icut]);
      fLegCutMask |= (static_cast<uint32_t>(1) << icut);
    }
    if (fLegCutBits.empty()) {
      LOG(fatal) << "None of the requested leg cuts (" << fConfigLegCuts.value << ") is used in analysis-same-event-pairing (" << pairingCuts << ")";
    }

    // ---- histograms
    if (isSE) {
      addHistClass("Photons_All", "photon");
      addHistClass("Photons_Selected", "photon");
    }
    for (auto const& name : fLegCutNames) {
      fHistDilepton.emplace_back(Form("DileptonsSelected_%s", name.Data()));
      fHistSE.emplace_back(Form("DileptonPhoton_%s", name.Data()));
      fHistSEAcc.emplace_back(Form("DileptonPhotonAcc_%s", name.Data()));
      fHistME.emplace_back(Form("DileptonPhotonME_%s", name.Data()));
      fHistMEAcc.emplace_back(Form("DileptonPhotonMEAcc_%s", name.Data()));
      if (isSE) {
        DefineHistograms(fHistMan, fHistDilepton.back(), ""); // standard DQ pair histograms ("DileptonsSelected" classes)
        addHistClass(fHistSE.back().Data(), "dilepton-photon-mass");
        if (fConfigAcceptanceCut) {
          addHistClass(fHistSEAcc.back().Data(), "dilepton-photon-mass");
        }
      }
      if (isME) {
        addHistClass(fHistME.back().Data(), "dilepton-photon-mass");
        if (fConfigAcceptanceCut) {
          addHistClass(fHistMEAcc.back().Data(), "dilepton-photon-mass");
        }
      }
    }

    auto* h = fEventCounter.object.get();
    h->GetXaxis()->SetBinLabel(1, "selected events");
    h->GetXaxis()->SetBinLabel(2, "with dilepton in window");
    h->GetXaxis()->SetBinLabel(3, "with selected photon");
    h->GetXaxis()->SetBinLabel(4, "with both");

    VarManager::SetUseVars(fHistMan->GetUsedVars());
    // FillDileptonPhoton only computes the triplet if one of these is used; the candidate table needs them in any case
    VarManager::SetUseVars(std::vector<int>{VarManager::kPairMass, VarManager::kPairPt, VarManager::kPairEta, VarManager::kPairPhi});
    fOutputList.setObject(fHistMan->GetMainHistogramList());
  }

  template <typename TPhoton>
  bool isPhotonSelected(TPhoton const& g) const
  {
    if (g.pt() < fConfigPhoton.minPt.value || std::fabs(g.eta()) > fConfigPhoton.maxEta.value) {
      return false;
    }
    if (g.cospa() < fConfigPhoton.minCosPA.value || g.pca() > fConfigPhoton.maxPCA.value || g.chiSquareNDF() > fConfigPhoton.maxChi2NDF.value) {
      return false;
    }
    const float ap = std::pow(g.alpha() / fConfigPhoton.maxAlphaAP.value, 2) + std::pow(g.qtarm() / fConfigPhoton.maxQtAP.value, 2);
    if (ap >= 1.f) {
      return false;
    }
    if (g.v0radius() < fConfigPhoton.minRxy.value || g.v0radius() > fConfigPhoton.maxRxy.value) {
      return false;
    }
    if (g.mGamma() > fConfigPhoton.maxMGamma.value || std::fabs(g.psipair()) > fConfigPhoton.maxAbsPsiPair.value || std::fabs(g.dcaXYtopv()) > fConfigPhoton.maxAbsDcaXY.value) {
      return false;
    }
    if (g.posTPCNSigmaEl() < fConfigPhoton.minLegTPCNSigmaEl.value || g.posTPCNSigmaEl() > fConfigPhoton.maxLegTPCNSigmaEl.value ||
        g.negTPCNSigmaEl() < fConfigPhoton.minLegTPCNSigmaEl.value || g.negTPCNSigmaEl() > fConfigPhoton.maxLegTPCNSigmaEl.value) {
      return false;
    }
    const int nITS = ((g.posDetMap() & o2::aod::track::ITS) ? 1 : 0) + ((g.negDetMap() & o2::aod::track::ITS) ? 1 : 0);
    return nITS >= fConfigPhoton.requireITSLegs.value;
  }

  template <typename TDilepton>
  bool isDileptonSelected(TDilepton const& dilepton) const
  {
    return dilepton.sign() == 0 &&
           dilepton.mass() > fConfigDileptonLowMass.value && dilepton.mass() < fConfigDileptonHighMass.value &&
           dilepton.pt() > fConfigDileptonLowPt.value && dilepton.pt() < fConfigDileptonHighPt.value &&
           std::fabs(dilepton.rap()) < fConfigDileptonRapAbs.value &&
           (dilepton.filterMap_raw() & fLegCutMask) != 0;
  }

  // dileptons of one event x photons of the same (TMixed = false) or of another event (TMixed = true)
  template <bool TMixed, typename TDileptons, typename TPhotons, typename TTracks>
  void pairDileptonsPhotons(TDileptons const& dileptons, TPhotons const& photons, std::vector<bool> const& photonSelected, TTracks const& tracks)
  {
    for (auto const& dilepton : dileptons) {
      if (!isDileptonSelected(dilepton)) {
        continue;
      }
      const uint32_t legMap = dilepton.filterMap_raw() & fLegCutMask;
      auto const lepton1 = tracks.rawIteratorAt(dilepton.index0Id());
      auto const lepton2 = tracks.rawIteratorAt(dilepton.index1Id());
      const bool legsInAcc = std::fabs(lepton1.eta()) < fConfigAcceptanceEta && std::fabs(lepton2.eta()) < fConfigAcceptanceEta;

      if constexpr (!TMixed) {
        VarManager::FillTrack<fgDileptonFillMap>(dilepton, fValuesDilepton);
        for (size_t i = 0; i < fLegCutBits.size(); i++) {
          if (legMap & (static_cast<uint32_t>(1) << fLegCutBits[i])) {
            fHistMan->FillHistClass(fHistDilepton[i].Data(), fValuesDilepton);
          }
        }
      }

      int iPhoton = -1;
      for (auto const& photon : photons) {
        iPhoton++;
        if (!photonSelected[iPhoton]) {
          continue;
        }
        if (fConfigRejectSharedTracks) {
          const int id1 = lepton1.trackId();
          const int id2 = lepton2.trackId();
          if (photon.posTrackId() == id1 || photon.posTrackId() == id2 || photon.negTrackId() == id1 || photon.negTrackId() == id2) {
            continue;
          }
        }
        VarManager::FillDileptonPhoton(dilepton, photon, fValuesTriplet);
        const bool inAcc = legsInAcc && std::fabs(photon.eta()) < fConfigAcceptanceEta && std::fabs(fValuesTriplet[VarManager::kRap]) < fConfigAcceptanceEta;

        for (size_t i = 0; i < fLegCutBits.size(); i++) {
          if (!(legMap & (static_cast<uint32_t>(1) << fLegCutBits[i]))) {
            continue;
          }
          fHistMan->FillHistClass(TMixed ? fHistME[i].Data() : fHistSE[i].Data(), fValuesTriplet);
          if (fConfigAcceptanceCut && inAcc) {
            fHistMan->FillHistClass(TMixed ? fHistMEAcc[i].Data() : fHistSEAcc[i].Data(), fValuesTriplet);
          }
        }

        if (fConfigFillTable && fValuesTriplet[VarManager::kDeltaMass] < fConfigTableMaxDeltaMass) {
          candidatesTable(dilepton.reducedeventId(), fValuesTriplet[VarManager::kPairMass], fValuesTriplet[VarManager::kDeltaMass],
                          fValuesTriplet[VarManager::kPairPt], fValuesTriplet[VarManager::kRap],
                          dilepton.mass(), dilepton.pt(), photon.pt(), photon.eta(), photon.v0radius(),
                          legMap, inAcc, TMixed);
        }
      }
    }
  }

  template <typename TPhotons>
  std::vector<bool> selectPhotons(TPhotons const& photons, bool fillQA)
  {
    std::vector<bool> selected;
    selected.reserve(photons.size());
    for (auto const& photon : photons) {
      const bool sel = isPhotonSelected(photon);
      selected.push_back(sel);
      if (fillQA) {
        VarManager::FillPhoton<fgPhotonFillMap>(photon, fValuesPhoton);
        fHistMan->FillHistClass("Photons_All", fValuesPhoton);
        if (sel) {
          fHistMan->FillHistClass("Photons_Selected", fValuesPhoton);
        }
      }
    }
    return selected;
  }

  o2::framework::Preslice<MyDielectronCandidates> dielectronsPerEvent = o2::aod::reducedpair::reducedeventId;
  o2::framework::Preslice<MyPhotons> photonsPerEvent = o2::aod::reducedphoton::reducedeventId;

  void processSkimmed(o2::soa::Filtered<MyEventsVtxCovSelected> const& events, MyPhotons const& photons,
                      MyBarrelTracksWithInfo const& tracks, o2::soa::Filtered<MyDielectronCandidates> const& dileptons)
  {
    for (auto const& event : events) {
      fEventCounter->Fill(1.);
      VarManager::ResetValues(0, VarManager::kNVars, fValuesDilepton);
      VarManager::ResetValues(0, VarManager::kNVars, fValuesPhoton);
      VarManager::ResetValues(0, VarManager::kNVars, fValuesTriplet);
      VarManager::FillEvent<gkEventFillMapWithCov>(event, fValuesDilepton);
      VarManager::FillEvent<gkEventFillMapWithCov>(event, fValuesPhoton);
      VarManager::FillEvent<gkEventFillMapWithCov>(event, fValuesTriplet);

      auto evPhotons = photons.sliceBy(photonsPerEvent, event.globalIndex());
      auto evDileptons = dileptons.sliceBy(dielectronsPerEvent, event.globalIndex());
      const auto photonSelected = selectPhotons(evPhotons, true);

      bool hasDilepton = false;
      for (auto const& d : evDileptons) {
        if (isDileptonSelected(d)) {
          hasDilepton = true;
          break;
        }
      }
      const bool hasPhoton = std::find(photonSelected.begin(), photonSelected.end(), true) != photonSelected.end();
      if (hasDilepton) {
        fEventCounter->Fill(2.);
      }
      if (hasPhoton) {
        fEventCounter->Fill(3.);
      }
      if (hasDilepton && hasPhoton) {
        fEventCounter->Fill(4.);
      }
      if (!hasDilepton) {
        continue;
      }
      pairDileptonsPhotons<false>(evDileptons, evPhotons, photonSelected, tracks);
    }
  }

  // requires analysis-event-selection to produce MixingHashes (set its cfgMixingVars)
  void processMixedEvent(o2::soa::Filtered<MyEventsHashSelected>& events, // o2-linter: disable=const-ref-in-process
                         MyPhotons const& photons, MyBarrelTracksWithInfo const& tracks, o2::soa::Filtered<MyDielectronCandidates> const& dileptons)
  {
    if (events.size() == 0) {
      return;
    }
    events.bindExternalIndices(&dileptons);
    events.bindExternalIndices(&photons);

    for (auto const& [event1, event2] : selfCombinations(fHashBin, fConfigMixingDepth.value, -1, events, events)) {
      auto dil1 = dileptons.sliceBy(dielectronsPerEvent, event1.globalIndex());
      auto dil2 = dileptons.sliceBy(dielectronsPerEvent, event2.globalIndex());
      auto pho1 = photons.sliceBy(photonsPerEvent, event1.globalIndex());
      auto pho2 = photons.sliceBy(photonsPerEvent, event2.globalIndex());
      const auto sel1 = selectPhotons(pho1, false);
      const auto sel2 = selectPhotons(pho2, false);

      // dileptons of event 1 x photons of event 2
      VarManager::ResetValues(0, VarManager::kNVars, fValuesTriplet);
      VarManager::FillEvent<gkEventFillMap>(event1, fValuesTriplet);
      pairDileptonsPhotons<true>(dil1, pho2, sel2, tracks);
      // dileptons of event 2 x photons of event 1
      VarManager::ResetValues(0, VarManager::kNVars, fValuesTriplet);
      VarManager::FillEvent<gkEventFillMap>(event2, fValuesTriplet);
      pairDileptonsPhotons<true>(dil2, pho1, sel1, tracks);
    }
  }

  void processDummy(MyEventsBasic const&)
  {
    // do nothing
  }

  PROCESS_SWITCH(AnalysisDileptonPhoton, processSkimmed, "Dilepton-photon pairing, same event", false);
  PROCESS_SWITCH(AnalysisDileptonPhoton, processMixedEvent, "Dilepton-photon pairing, mixed event", false);
  PROCESS_SWITCH(AnalysisDileptonPhoton, processDummy, "Dummy function", true);
};

o2::framework::WorkflowSpec defineDataProcessing(o2::framework::ConfigContext const& cfgc)
{
  return o2::framework::WorkflowSpec{
    o2::framework::adaptAnalysisTask<AnalysisEventSelection>(cfgc),
    o2::framework::adaptAnalysisTask<AnalysisTrackSelection>(cfgc),
    o2::framework::adaptAnalysisTask<AnalysisMuonSelection>(cfgc),
    o2::framework::adaptAnalysisTask<AnalysisPrefilterSelection>(cfgc),
    o2::framework::adaptAnalysisTask<AnalysisSameEventPairing>(cfgc),
    o2::framework::adaptAnalysisTask<AnalysisDileptonPhoton>(cfgc)};
}
