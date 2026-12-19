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
/// \file dielptonEffi.cxx
/// \brief calculating dilepton efficiency for dalitz analyses
/// \author Laura Gans-Bartl, laura.gans-bartl@cern.ch

#include "PWGEM/Dilepton/DataModel/dileptonTables.h"
#include "PWGEM/Dilepton/Utils/MCUtilities.h"
#include "PWGEM/PhotonMeson/DataModel/EventTables.h"
#include "PWGEM/PhotonMeson/DataModel/gammaTables.h"

#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CommonConstants/PhysicsConstants.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <Math/Vector4D.h> // IWYU pragma: keep (do not replace with Math/Vector4Dfwd.h)
#include <Math/Vector4Dfwd.h>
#include <TH1.h>
#include <TH3.h>
#include <TPDGCode.h>

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::soa;
using namespace o2::framework;

using MyEMPrimaryElectrons = soa::Join<aod::EMPrimaryElectronsFromDalitz, o2::aod::EMPrimaryElectronMCLabels, aod::EMPrimaryElectronDaEMEventIds_001>;
using MyEMPrimaryElectron = MyEMPrimaryElectrons::iterator;

using MyTracks = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::TracksCov,
                           aod::pidTPCFullEl, aod::pidTPCFullPi, aod::pidTPCFullKa, aod::pidTPCFullPr,
                           aod::pidTOFFullEl, aod::pidTOFFullPi, aod::pidTOFFullKa, aod::pidTOFFullPr,
                           aod::pidTOFbeta, aod::TOFSignal, aod::TOFEvTime>;
using MyTrack = MyTracks::iterator;
using MyTracksMC = soa::Join<MyTracks, aod::McTrackLabels, aod::mcTPCTuneOnData>;
using MyTrackMC = MyTracksMC::iterator;

using MyMCV0Legs = soa::Join<aod::V0Legs, aod::V0LegMCLabels>;
using MyMCV0Leg = MyMCV0Legs::iterator;

using MyV0Photons = soa::Join<aod::V0PhotonsKF, aod::V0KFEMEventIds>;
using MyV0Photon = MyV0Photons::iterator;

using MyCollisionsMC = soa::Join<aod::PMEvents, aod::EMEventsAlias, aod::EMEventsMult_000, aod::EMEventsCent_000, aod::EMMCEventLabels, o2::aod::EmMagFields>;
using MyCollisionMC = MyCollisionsMC::iterator;

struct DileptonEffiForDalitzSkimmer {
  SliceCache cache;
  PresliceOptional<MyEMPrimaryElectrons> perCollision = aod::emprimaryelectronda::pmeventId;
  PresliceOptional<MyTracksMC> perTracksCollision = aod::track::collisionId;
  PresliceOptional<aod::McParticles> perDileptonMcCollision = aod::mcparticle::mcCollisionId;
  Preslice<MyV0Photons> perCollisionV0 = aod::v0photonkf::pmeventId;

  HistogramRegistry fRegistry{"output", {}, OutputObjHandlingPolicy::AnalysisObject, false, false};
  std::vector<double> generatedElectronPtBins;
  std::vector<double> generatedElectronAbsYBins;
  static constexpr double MaxAbsRapidity = 0.8;

  bool isAmbiguousTrack(const auto& track, const aod::AmbiguousTracks& ambiguousTracks)
  {
    for (const auto& ambiguousTrack : ambiguousTracks) {
      if (ambiguousTrack.trackId() == track.globalIndex()) {
        return true;
      }
    }
    return false;
  }

  void init(o2::framework::InitContext&)
  {
    generatedElectronPtBins = o2::aod::emmcbinnedgen::generatedPtBins();
    generatedElectronAbsYBins = o2::aod::emmcbinnedgen::generatedAbsYBins();

    fRegistry.add("hPtSglEpEMPrimTrue", "pT;p_{T} (GeV/c)", kTH1F, {{1000, 0.0f, 10}}, false);
    fRegistry.add("hPtSglEmEMPrimTrue", "pT;p_{T} (GeV/c)", kTH1F, {{1000, 0.0f, 10}}, false);
    const AxisSpec generatedElectronPtAxis{generatedElectronPtBins, "p_{T} (GeV/c)"};
    fRegistry.add("hPtSglEpMCPartBinned", "generated primary positrons;p_{T} (GeV/c)", kTH1F, {generatedElectronPtAxis}, false);
    fRegistry.add("hPtSglEmMCPartBinned", "generated primary electrons;p_{T} (GeV/c)", kTH1F, {generatedElectronPtAxis}, false);
    fRegistry.add("hPtSglEpTrackEMPrimTrueBinned", "reconstructed primary positrons;p_{T}^{MC} (GeV/c)", kTH1F, {generatedElectronPtAxis}, false);
    fRegistry.add("hPtSglEmTrackEMPrimTrueBinned", "reconstructed primary electrons;p_{T}^{MC} (GeV/c)", kTH1F, {generatedElectronPtAxis}, false);
    fRegistry.add("hPtSglEpEMPrimTruePtRec", "pT;p_{T} (GeV/c)", kTH1F, {{1000, 0.0f, 10}}, false);
    fRegistry.add("hPtSglEmEMPrimTruePtRec", "pT;p_{T} (GeV/c)", kTH1F, {{1000, 0.0f, 10}}, false);

    fRegistry.add("hPtSglPipEMPrimTrue", "pT;p_{T} (GeV/c)", kTH1F, {{1000, 0.0f, 10}}, false);
    fRegistry.add("hPtSglPimEMPrimTrue", "pT;p_{T} (GeV/c)", kTH1F, {{1000, 0.0f, 10}}, false);

    fRegistry.add("hPtSglEpMCPart", "pT;p_{T} (GeV/c)", kTH1F, {{1000, 0.0f, 10}}, false);
    fRegistry.add("hPtSglEmMCPart", "pT;p_{T} (GeV/c)", kTH1F, {{1000, 0.0f, 10}}, false);

    fRegistry.add("hPtSgltpcNSigmaEl", "pT;p_{T} (GeV/c); tpcNSigmaEl", kTH2F, {{1000, 0.0f, 10}, {200, -5.f, 5}}, false);
    fRegistry.add("hPtSgltpcNSigmaPi", "pT;p_{T} (GeV/c); tpcNSigmaPi", kTH2F, {{1000, 0.0f, 10}, {200, -5.f, 5}}, false);
    fRegistry.add("hPtSgltofNSigmaEl", "pT;p_{T} (GeV/c); tofNSigmaEl", kTH2F, {{1000, 0.0f, 10}, {200, -5.f, 5}}, false);

    fRegistry.add("hPtSglTracktpcNSigmaEl", "pT;p_{T} (GeV/c); tpcNSigmaEl", kTH2F, {{1000, 0.0f, 10}, {200, -5.f, 5}}, false);
    fRegistry.add("hPtSglTracktpcNSigmaPi", "pT;p_{T} (GeV/c); tpcNSigmaPi", kTH2F, {{1000, 0.0f, 10}, {200, -5.f, 5}}, false);
    fRegistry.add("hPtSglTracktofNSigmaEl", "pT;p_{T} (GeV/c); tofNSigmaEl", kTH2F, {{1000, 0.0f, 10}, {200, -5.f, 5}}, false);

    fRegistry.add("hPtMcEtaGeneral", "pT;p_{T} (GeV/c)", kTH1F, {{1000, 0.0f, 10}}, false);
    fRegistry.add("hPtMcEtaDalitz", "pT;p_{T} (GeV/c)", kTH1F, {{1000, 0.0f, 10}}, false);

    fRegistry.add("hPtEPrimMulti", ";p_{T} (GeV/c)", kTH1F, {{1000, 0.0f, 10}}, false);
    fRegistry.add("hEPrimNumOccurence", ";p_{T} (GeV/c)", kTH1F, {{11, -0.5f, 10.5}}, false);

    fRegistry.add("hPtTrackMulti", ";p_{T} (GeV/c)", kTH1F, {{1000, 0.0f, 10}}, false);
    fRegistry.add("hTrackNumOccurence", ";p_{T} (GeV/c)", kTH1F, {{11, -0.5f, 10.5}}, false);

    fRegistry.add("hPtSglEpTrackEMPrimTrue", "pT;p_{T} (GeV/c)", kTH1F, {{1000, 0.0f, 10}}, false);
    fRegistry.add("hPtSglEmTrackEMPrimTrue", "pT;p_{T} (GeV/c)", kTH1F, {{1000, 0.0f, 10}}, false);

    fRegistry.add("hPtSglEmFromTrueEtaGen", "pT;p_{T} (GeV/c)", kTH1F, {{1000, 0.0f, 10}}, false);
    fRegistry.add("hPtGammaFromTrueEtaGen", "pT;p_{T} (GeV/c)", kTH1F, {{1000, 0.0f, 10}}, false);

    fRegistry.add("hPtSglEmFromTrueEtaRecoRecoPt", "pT;p_{T} (GeV/c)", kTH1F, {{1000, 0.0f, 10}}, false);
    fRegistry.add("hPtSglEmFromTrueEtaRecoGenPt", "pT;p_{T} (GeV/c)", kTH1F, {{1000, 0.0f, 10}}, false);
    fRegistry.add("hPtGammaFromTrueEtaReco", "pT;p_{T} (GeV/c)", kTH1F, {{1000, 0.0f, 10}}, false);

    // generated primary e-/e+ in MC collisions that match a reconstructed collision
    fRegistry.add("hPtSglEmMCPartMatchedColl", "pT;p_{T} (GeV/c)", kTH1F, {{1000, 0.0f, 10}}, false);
    fRegistry.add("hPtSglEpMCPartMatchedColl", "pT;p_{T} (GeV/c)", kTH1F, {{1000, 0.0f, 10}}, false);
    fRegistry.add("hPtSglEmFromPi0MCPartMatchedColl", "pT;p_{T} (GeV/c)", kTH1F, {{1000, 0.0f, 10}}, false);
    fRegistry.add("hPtSglEpFromPi0MCPartMatchedColl", "pT;p_{T} (GeV/c)", kTH1F, {{1000, 0.0f, 10}}, false);
    fRegistry.add("hPtSglEmFromEtaMCPartMatchedColl", "pT;p_{T} (GeV/c)", kTH1F, {{1000, 0.0f, 10}}, false);
    fRegistry.add("hPtSglEpFromEtaMCPartMatchedColl", "pT;p_{T} (GeV/c)", kTH1F, {{1000, 0.0f, 10}}, false);

    fRegistry.add("hPtSglPipTrackEMPrimTrue", "pT;p_{T} (GeV/c)", kTH1F, {{1000, 0.0f, 10}}, false);
    fRegistry.add("hPtSglPimTrackEMPrimTrue", "pT;p_{T} (GeV/c)", kTH1F, {{1000, 0.0f, 10}}, false);

    fRegistry.add("hMcPartsPerColl", " ;N_{tracks}/collision; N", kTH1F, {{400, -0.5, 400.5}}, false);

    fRegistry.add("hCheckAsso", "pT;p_{T} (GeV/c)", kTH1F, {{2, -0.5f, 1.5}}, false);

    fRegistry.add("hDalitzMesonStage", "Dalitz reconstruction stages;p_{T,meson} (GeV/c);meson;stage", kTH3F,
                  {{100, 0.f, 10.f}, {2, -0.5f, 1.5f}, {7, -0.5f, 6.5f}}, false);
    auto hDalitzMesonStage = fRegistry.get<TH3>(HIST("hDalitzMesonStage"));
    hDalitzMesonStage->GetYaxis()->SetBinLabel(1, "pi0");
    hDalitzMesonStage->GetYaxis()->SetBinLabel(2, "eta");
    hDalitzMesonStage->GetZaxis()->SetBinLabel(1, "generated");
    hDalitzMesonStage->GetZaxis()->SetBinLabel(2, "both e tracks");
    hDalitzMesonStage->GetZaxis()->SetBinLabel(3, "at least one e candidate");
    hDalitzMesonStage->GetZaxis()->SetBinLabel(4, "both e candidates");
    hDalitzMesonStage->GetZaxis()->SetBinLabel(5, "both conversion legs");
    hDalitzMesonStage->GetZaxis()->SetBinLabel(6, "PCM photon");
    hDalitzMesonStage->GetZaxis()->SetBinLabel(7, "full candidate");

    const AxisSpec pairMassAxis{150, 0., 0.75, "m_{ee} (GeV/c^{2})"};
    const AxisSpec pairPtAxis{100, 0., 10., "p_{T,ee} (GeV/c)"};
    const AxisSpec candidatePtAxis{100, 0., 10., "p_{T,ee#gamma} (GeV/c)"};
    const AxisSpec candidateMassAxis{200, 0., 1., "m_{ee#gamma} (GeV/c^{2})"};
    fRegistry.add("hPairMassPi0", "True #pi^{0} Dalitz pairs", kTH2F, {pairMassAxis, pairPtAxis});
    fRegistry.add("hPairMassEta", "True #eta Dalitz pairs", kTH2F, {pairMassAxis, pairPtAxis});
    fRegistry.add("hPairMassCombinatorial", "Other unlike-sign pairs", kTH2F, {pairMassAxis, pairPtAxis});
    fRegistry.add("hDalitzMassPi0", "True #pi^{0} Dalitz candidates", kTH3F, {candidatePtAxis, pairMassAxis, candidateMassAxis});
    fRegistry.add("hDalitzMassEta", "True #eta Dalitz candidates", kTH3F, {candidatePtAxis, pairMassAxis, candidateMassAxis});
    fRegistry.add("hDalitzMassCombinatorial", "Other ee#gamma candidates", kTH3F, {candidatePtAxis, pairMassAxis, candidateMassAxis});
  }

  template <typename TCounts>
  void fillPrimaryElectronPtBinned(TH1* histogram, TCounts const& counts)
  {
    const std::size_t nPtBins = generatedElectronPtBins.size() - 1;
    const std::size_t nYBins = generatedElectronAbsYBins.size() - 1;
    const std::size_t expectedSize = (nPtBins + 2) * (nYBins + 2);
    if (counts.size() != expectedSize) {
      LOGF(warning, "Unexpected binned-electron vector size: got %zu, expected %zu", counts.size(), expectedSize);
      return;
    }

    const std::size_t firstRapidityBinOffset = nPtBins + 2;
    for (std::size_t ptBin = 1; ptBin <= nPtBins; ++ptBin) {
      const auto count = counts[firstRapidityBinOffset + ptBin];
      if (count == 0) {
        continue;
      }
      const double ptCenter = (generatedElectronPtBins[ptBin - 1] + generatedElectronPtBins[ptBin]) * 0.5;
      histogram->Fill(ptCenter, count);
    }
  }

  void processBinnedGen(aod::BinnedGenElectrons const& generatedElectrons)
  {
    auto hGeneratedPositrons = fRegistry.get<TH1>(HIST("hPtSglEpMCPartBinned"));
    auto hGeneratedElectrons = fRegistry.get<TH1>(HIST("hPtSglEmMCPartBinned"));
    for (const auto& mcCollision : generatedElectrons) {
      fillPrimaryElectronPtBinned(hGeneratedPositrons.get(), mcCollision.generatedPositron());
      fillPrimaryElectronPtBinned(hGeneratedElectrons.get(), mcCollision.generatedElectron());
    }
  }
  PROCESS_SWITCH(DileptonEffiForDalitzSkimmer, processBinnedGen, "process binned generated primary electron spectra", true);

  template <typename MCParticle, typename MCParticles>
  bool isDalitzMeson(const MCParticle& particle, const MCParticles& mcParticles)
  {
    if (particle.daughtersIds().size() > 2) { // o2-linter: disable=magic-number (debug check on daughter range)
      LOG(info) << "particle.daughtersIds().size() " << particle.daughtersIds().size();
    }
    if ((particle.pdgCode() != PDG_t::kPi0 && particle.pdgCode() != o2::constants::physics::Pdg::kEta) || !particle.has_daughters()) {
      return false;
    }

    bool hasPositron = false;
    bool hasElectron = false;
    bool hasPhoton = false;
    auto checkDaughter = [&](int daughterId) {
      if (daughterId < 0 || daughterId >= mcParticles.size()) {
        return;
      }
      auto daughter = mcParticles.iteratorAt(daughterId);
      hasPositron |= daughter.pdgCode() == PDG_t::kPositron;
      hasElectron |= daughter.pdgCode() == PDG_t::kElectron;
      hasPhoton |= daughter.pdgCode() == PDG_t::kGamma;
    };
    if constexpr (std::is_same_v<MCParticles, aod::McParticles>) {
      if (particle.daughtersIds().size() != 2) { // o2-linter: disable=magic-number (first and last daughter index)
        return false;
      }
      for (int daughterId = particle.daughtersIds()[0]; daughterId <= particle.daughtersIds()[1]; ++daughterId) {
        checkDaughter(daughterId);
      }
    } else {
      for (const auto daughterId : particle.daughtersIds()) {
        checkDaughter(daughterId);
      }
    }
    return hasPositron && hasElectron && hasPhoton;
  }

  template <typename MCParticle, typename MCParticles>
  int findDalitzMesonId(const MCParticle& particle, const MCParticles& mcParticles)
  {
    if (!particle.has_mothers()) {
      return -1;
    }
    const auto motherId = particle.mothersIds()[0];
    if (motherId < 0 || motherId >= mcParticles.size()) {
      return -1;
    }
    auto mother = mcParticles.iteratorAt(motherId);
    return isDalitzMeson(mother, mcParticles) ? motherId : -1;
  }

  void fillDalitzMesonStage(float pt, int pdgCode, int stage)
  {
    const int species = pdgCode == PDG_t::kPi0 ? 0 : (pdgCode == o2::constants::physics::Pdg::kEta ? 1 : -1);
    if (species >= 0 && std::isfinite(pt)) {
      fRegistry.fill(HIST("hDalitzMesonStage"), pt, species, stage);
    }
  }

  void processReco(aod::PMEvents const& collisions, MyEMPrimaryElectrons const& emprimaryelectrons, aod::EMMCParticles_001 const& emmcparticle) // aod::EMEvents_005, aod::EMMCParticles_001
  {
    LOG(info) << "started process";
    if (emprimaryelectrons.size() <= 0 || emmcparticle.size() <= 0) {
      return;
    }
    LOG(info) << "size emprimaryelectrons: " << emprimaryelectrons.size();

    const int pdgEp = PDG_t::kPositron;
    const int pdgEm = PDG_t::kElectron;
    const int pdgPip = PDG_t::kPiPlus;
    const int pdgPim = PDG_t::kPiMinus;
    auto iterMC = emmcparticle.begin();
    std::unordered_map<uint64_t, uint32_t> mapMultCount;

    //**Single electrons and positrons**/
    for (auto const& collision : collisions) {
      auto slicedParticles = emprimaryelectrons.sliceBy(perCollision, collision.globalIndex());

      for (const auto& ePrimary : slicedParticles) {
        if (!std::isfinite(ePrimary.pt())) { // || std::abs(ePrimary.eta()) > 0.8
          continue;
        }

        fRegistry.fill(HIST("hPtSgltpcNSigmaEl"), ePrimary.pt(), ePrimary.tpcNSigmaEl());
        fRegistry.fill(HIST("hPtSgltpcNSigmaPi"), ePrimary.pt(), ePrimary.tpcNSigmaPi());
        fRegistry.fill(HIST("hPtSgltofNSigmaEl"), ePrimary.pt(), ePrimary.tofNSigmaEl());

        const auto mcId = ePrimary.emmcparticleId();

        if (mcId < 0 || mcId >= emmcparticle.size()) {
          continue;
        }
        iterMC.setCursor(mcId);
        mapMultCount[static_cast<uint64_t>(iterMC.globalIndex())]++;

        if (!iterMC.isPhysicalPrimary() || fabs(iterMC.y()) > MaxAbsRapidity) {
          continue;
        }

        if (iterMC.pdgCode() == pdgEp) {
          fRegistry.fill(HIST("hPtSglEpEMPrimTrue"), iterMC.pt());
          fRegistry.fill(HIST("hPtSglEpEMPrimTruePtRec"), ePrimary.pt());
        }
        if (iterMC.pdgCode() == pdgEm) {
          fRegistry.fill(HIST("hPtSglEmEMPrimTrue"), iterMC.pt());
          fRegistry.fill(HIST("hPtSglEmEMPrimTruePtRec"), ePrimary.pt());
        }
        if (iterMC.pdgCode() == pdgPip) {
          fRegistry.fill(HIST("hPtSglPipEMPrimTrue"), iterMC.pt());
        }
        if (iterMC.pdgCode() == pdgPim) {
          fRegistry.fill(HIST("hPtSglPimEMPrimTrue"), iterMC.pt());
        }
      }
    }
  }
  PROCESS_SWITCH(DileptonEffiForDalitzSkimmer, processReco, "process for reco table emprimary", false);

  void processTracks(aod::Collisions const& collisions, aod::McParticles const& mcParticles, MyTracksMC const& tracks)
  {
    if (tracks.size() <= 0 || mcParticles.size() <= 0) {
      return;
    }
    LOG(info) << "size tracks: " << tracks.size();

    ////**Analysing tracks **/
    const int pdgEp = PDG_t::kPositron;
    const int pdgEm = PDG_t::kElectron;
    const int pdgPip = PDG_t::kPiPlus;
    const int pdgPim = PDG_t::kPiMinus;
    auto iterMCTrack = mcParticles.begin();

    std::unordered_map<uint64_t, uint32_t> mapMultCount;
    struct DalitzTrackCount {
      float pt = 0.f;
      int pdgCode = 0;
      bool hasPositron = false;
      bool hasElectron = false;
      bool hasConversionPositron = false;
      bool hasConversionElectron = false;
    };
    std::unordered_map<int64_t, DalitzTrackCount> dalitzTrackCounts;
    ////******Tracks before process function******////
    for (auto const& collision : collisions) {
      auto slicedTracks = tracks.sliceBy(perTracksCollision, collision.globalIndex());
      for (const auto& track : slicedTracks) {
        if (!track.has_mcParticle() || !std::isfinite(track.pt())) { //|| std::abs(track.eta()) > 0.8
          continue;
        }

        fRegistry.fill(HIST("hPtSglTracktpcNSigmaEl"), track.pt(), track.tpcNSigmaEl());
        fRegistry.fill(HIST("hPtSglTracktpcNSigmaPi"), track.pt(), track.tpcNSigmaPi());
        fRegistry.fill(HIST("hPtSglTracktofNSigmaEl"), track.pt(), track.tofNSigmaEl());

        const auto mcId = track.mcParticleId();

        if (mcId < 0 || mcId >= mcParticles.size()) {
          continue;
        }

        iterMCTrack.setCursor(mcId);
        if (iterMCTrack.pdgCode() == PDG_t::kPositron || iterMCTrack.pdgCode() == PDG_t::kElectron) {
          const auto mesonId = findDalitzMesonId(iterMCTrack, mcParticles);
          if (mesonId >= 0) {
            auto meson = mcParticles.iteratorAt(mesonId);
            auto& count = dalitzTrackCounts[mesonId];
            count.pt = meson.pt();
            count.pdgCode = meson.pdgCode();
            count.hasPositron |= iterMCTrack.pdgCode() == PDG_t::kPositron;
            count.hasElectron |= iterMCTrack.pdgCode() == PDG_t::kElectron;
          }
          if (iterMCTrack.has_mothers()) {
            const auto motherId = iterMCTrack.mothersIds()[0];
            if (motherId >= 0 && motherId < mcParticles.size()) {
              auto mother = mcParticles.iteratorAt(motherId);
              if (mother.pdgCode() == PDG_t::kGamma) {
                const auto conversionMesonId = findDalitzMesonId(mother, mcParticles);
                if (conversionMesonId >= 0) {
                  auto meson = mcParticles.iteratorAt(conversionMesonId);
                  auto& conversionCount = dalitzTrackCounts[conversionMesonId];
                  conversionCount.pt = meson.pt();
                  conversionCount.pdgCode = meson.pdgCode();
                  conversionCount.hasConversionPositron |= iterMCTrack.pdgCode() == PDG_t::kPositron;
                  conversionCount.hasConversionElectron |= iterMCTrack.pdgCode() == PDG_t::kElectron;
                }
              }
            }
          }
        }
        mapMultCount[static_cast<uint64_t>(iterMCTrack.globalIndex())]++;

        if (!iterMCTrack.isPhysicalPrimary() || fabs(iterMCTrack.y()) > MaxAbsRapidity) {
          continue;
        }

        if (iterMCTrack.pdgCode() == pdgEp) {
          fRegistry.fill(HIST("hPtSglEpTrackEMPrimTrue"), iterMCTrack.pt());
          if (std::fabs(iterMCTrack.y()) < generatedElectronAbsYBins[1] && iterMCTrack.pt() < generatedElectronPtBins.back()) {
            fRegistry.fill(HIST("hPtSglEpTrackEMPrimTrueBinned"), iterMCTrack.pt());
          }
        }

        if (iterMCTrack.pdgCode() == pdgEm) {
          fRegistry.fill(HIST("hPtSglEmTrackEMPrimTrue"), iterMCTrack.pt());
          if (std::fabs(iterMCTrack.y()) < generatedElectronAbsYBins[1] && iterMCTrack.pt() < generatedElectronPtBins.back()) {
            fRegistry.fill(HIST("hPtSglEmTrackEMPrimTrueBinned"), iterMCTrack.pt());
          }
        }
        if (iterMCTrack.pdgCode() == pdgPip) {
          fRegistry.fill(HIST("hPtSglPipTrackEMPrimTrue"), iterMCTrack.pt());
        }
        if (iterMCTrack.pdgCode() == pdgPim) {
          fRegistry.fill(HIST("hPtSglPimTrackEMPrimTrue"), iterMCTrack.pt());
        }
      }
    }
    for (const auto& [mesonId, count] : dalitzTrackCounts) {
      if (count.hasPositron && count.hasElectron) {
        fillDalitzMesonStage(count.pt, count.pdgCode, 1);
      }
      if (count.hasConversionPositron && count.hasConversionElectron) {
        fillDalitzMesonStage(count.pt, count.pdgCode, 4);
      }
    }
  }
  PROCESS_SWITCH(DileptonEffiForDalitzSkimmer, processTracks, "process for reco MyTracks", true);

  using FilteredMyCollisionsMC = soa::Filtered<MyCollisionsMC>;
  void processGens(aod::McCollisions const& mcCollisions, aod::McParticles const& mcParticles, soa::Join<aod::PMEvents, aod::EMMCEventLabels> const& pmcollisions, aod::EMMCEvents const& emmcevents)
  {
    LOG(info) << "started process MC";
    if (mcParticles.size() <= 0) {
      return;
    }
    LOG(info) << " size mcParticles: " << mcParticles.size();
    auto iterChild = mcParticles.begin();
    auto iterMom = mcParticles.begin();

    const int pdgEp = PDG_t::kPositron;
    const int pdgEm = PDG_t::kElectron;
    const int pdgEta = o2::constants::physics::Pdg::kEta;
    const int pdgPi0 = PDG_t::kPi0;
    const int pdgGamma = PDG_t::kGamma;

    ////******generated Dileptons******////
    std::vector<int64_t> vecEpMCParticles;
    vecEpMCParticles.reserve(1e5);
    std::vector<int64_t> vecEmMCParticles;
    vecEpMCParticles.reserve(1e5);

    std::vector<float> vecEmMCPartPt;
    vecEmMCPartPt.reserve(1e5);

    //**Single electrons and positrons**//
    for (auto const& mcCollision : mcCollisions) {
      auto slicedMcParticles = mcParticles.sliceBy(perDileptonMcCollision, mcCollision.globalIndex());
      fRegistry.fill(HIST("hMcPartsPerColl"), slicedMcParticles.size());
      for (const auto& mcParticle : slicedMcParticles) {
        if (!mcParticle.isPhysicalPrimary() || fabs(mcParticle.y()) > MaxAbsRapidity) {
          continue;
        }
        vecEmMCPartPt.push_back(mcParticle.pt());

        // const float dx = mcParticle.vx();  //- mcCollision.posX()
        // const float dy = mcParticle.vy();
        // const float dz = mcParticle.vz();

        // const float prodDist = sqrt(dx * dx + dy * dy);     //+ dz * dz

        if (mcParticle.pdgCode() == pdgEp) {
          if (!std::isfinite(mcParticle.pt())) {
            continue;
          }
          fRegistry.fill(HIST("hPtSglEpMCPart"), mcParticle.pt());
          vecEpMCParticles.push_back(mcParticle.globalIndex());
        }
        if (mcParticle.pdgCode() == pdgEm) {
          if (!std::isfinite(mcParticle.pt())) {
            continue;
          }
          fRegistry.fill(HIST("hPtSglEmMCPart"), mcParticle.pt());
          vecEmMCParticles.push_back(mcParticle.globalIndex());
        }

        ////******Investigating Eta Daltz Decay******////
        if (!mcParticle.has_mothers()) {
          continue;
        }
        if (mcParticle.mothersIds()[0] < 0 || mcParticle.mothersIds()[0] >= mcParticles.size()) {
          continue;
        }
        iterMom.setCursor(mcParticle.mothersIds()[0]);
        if (iterMom.pdgCode() != pdgEta) {
          continue;
        }
        fRegistry.fill(HIST("hPtMcEtaGeneral"), iterMom.pt());

        if (!iterMom.has_daughters()) {
          continue;
        }
        bool childEp = false, childEm = false, childG = false;
        double ptEmFromDalitzEta = -1;
        double ptGammaFromDalitzEta = -1;
        for (int childId = iterMom.daughtersIds()[0]; childId <= iterMom.daughtersIds()[1]; ++childId) {
          iterChild.setCursor(childId);
          if (iterChild.pdgCode() == pdgEp) {
            childEp = true;
          }
          if (iterChild.pdgCode() == pdgEm) {
            childEm = true;
            ptEmFromDalitzEta = iterChild.pt();
          }
          if (iterChild.pdgCode() == pdgGamma) {
            childG = true;
            ptGammaFromDalitzEta = iterChild.pt();
          }
        }
        if (childEp && childEm && childG) {
          fRegistry.fill(HIST("hPtMcEtaDalitz"), iterMom.pt());
          fRegistry.fill(HIST("hPtSglEmFromTrueEtaGen"), ptEmFromDalitzEta);
          fRegistry.fill(HIST("hPtGammaFromTrueEtaGen"), ptGammaFromDalitzEta);
        }
      }
      if (vecEpMCParticles.empty() || vecEmMCParticles.empty()) {
        continue;
      }
    }

    std::unordered_set<int64_t> matchedMcCollisions; // each MC collision counted once
    for (auto const& pmcollision : pmcollisions) {
      if (!pmcollision.has_emmcevent() || pmcollision.emmceventId() >= emmcevents.size()) {
        continue;
      }
      const int mcCollisionId = emmcevents.iteratorAt(pmcollision.emmceventId()).mcCollisionId();
      if (mcCollisionId < 0 || !matchedMcCollisions.insert(mcCollisionId).second) {
        continue;
      }

      auto matchedMcParticles = mcParticles.sliceBy(perDileptonMcCollision, mcCollisionId);
      for (const auto& mcParticle : matchedMcParticles) {
        if (!mcParticle.isPhysicalPrimary() || fabs(mcParticle.y()) > MaxAbsRapidity || !std::isfinite(mcParticle.pt())) {
          continue;
        }
        const bool isEm = mcParticle.pdgCode() == pdgEm;
        const bool isEp = mcParticle.pdgCode() == pdgEp;
        if (!isEm && !isEp) {
          continue;
        }

        int motherPdg = 0;
        if (mcParticle.has_mothers()) {
          const auto motherId = mcParticle.mothersIds()[0];
          if (motherId >= 0 && motherId < mcParticles.size()) {
            iterMom.setCursor(motherId);
            motherPdg = iterMom.pdgCode();
          }
        }
        const bool fromPi0 = motherPdg == pdgPi0;
        const bool fromEta = motherPdg == pdgEta;

        if (isEm) {
          fRegistry.fill(HIST("hPtSglEmMCPartMatchedColl"), mcParticle.pt());
          if (fromPi0) {
            fRegistry.fill(HIST("hPtSglEmFromPi0MCPartMatchedColl"), mcParticle.pt());
          }
          if (fromEta) {
            fRegistry.fill(HIST("hPtSglEmFromEtaMCPartMatchedColl"), mcParticle.pt());
          }
        } else {
          fRegistry.fill(HIST("hPtSglEpMCPartMatchedColl"), mcParticle.pt());
          if (fromPi0) {
            fRegistry.fill(HIST("hPtSglEpFromPi0MCPartMatchedColl"), mcParticle.pt());
          }
          if (fromEta) {
            fRegistry.fill(HIST("hPtSglEpFromEtaMCPartMatchedColl"), mcParticle.pt());
          }
        }
      }
    }
  }
  PROCESS_SWITCH(DileptonEffiForDalitzSkimmer, processGens, "process for generated (MCParticles)", false);

  void processDalitzMassQA(aod::PMEvents const& collisions, MyEMPrimaryElectrons const& electrons,
                           MyV0Photons const& photons, MyMCV0Legs const&, aod::EMMCParticles_001 const& mcParticles)
  {
    struct PhotonCandidate {
      ROOT::Math::PtEtaPhiMVector momentum;
      int positiveTrackId = -1;
      int negativeTrackId = -1;
      int mesonId = -1;
    };

    auto dalitzMotherId = [&](const auto& electron, int pdgCode) {
      if (!electron.has_emmcparticle() || electron.emmcparticleId() < 0 || electron.emmcparticleId() >= mcParticles.size()) {
        return -1;
      }
      auto mcElectron = mcParticles.iteratorAt(electron.emmcparticleId());
      return mcElectron.pdgCode() == pdgCode ? findDalitzMesonId(mcElectron, mcParticles) : -1;
    };

    for (const auto& collision : collisions) {
      const auto slicedElectrons = electrons.sliceBy(perCollision, collision.globalIndex());
      const auto slicedPhotons = photons.sliceBy(perCollisionV0, collision.globalIndex());
      std::vector<PhotonCandidate> photonCandidates;
      for (const auto& photon : slicedPhotons) {
        if (!std::isfinite(photon.pt()) || !std::isfinite(photon.eta()) || !std::isfinite(photon.phi())) {
          continue;
        }
        auto positiveLeg = photon.posTrack_as<MyMCV0Legs>();
        auto negativeLeg = photon.negTrack_as<MyMCV0Legs>();
        int mesonId = -1;
        if (positiveLeg.has_emmcparticle() && negativeLeg.has_emmcparticle()) {
          const auto positiveId = positiveLeg.emmcparticleId();
          const auto negativeId = negativeLeg.emmcparticleId();
          if (positiveId >= 0 && positiveId < mcParticles.size() && negativeId >= 0 && negativeId < mcParticles.size()) {
            auto positiveMC = mcParticles.iteratorAt(positiveId);
            auto negativeMC = mcParticles.iteratorAt(negativeId);
            int photonId = o2::aod::pwgem::dilepton::utils::mcutil::FindCommonMotherFrom2Prongs(positiveMC, negativeMC, PDG_t::kPositron, PDG_t::kElectron, PDG_t::kGamma, mcParticles);
            if (photonId < 0) {
              photonId = o2::aod::pwgem::dilepton::utils::mcutil::FindCommonMotherFrom2Prongs(positiveMC, negativeMC, PDG_t::kElectron, PDG_t::kPositron, PDG_t::kGamma, mcParticles);
            }
            if (photonId >= 0 && photonId < mcParticles.size()) {
              auto mcPhoton = mcParticles.iteratorAt(photonId);
              mesonId = findDalitzMesonId(mcPhoton, mcParticles);
            }
          }
        }
        photonCandidates.push_back({{photon.pt(), photon.eta(), photon.phi(), 0.}, positiveLeg.trackId(), negativeLeg.trackId(), mesonId});
      }

      for (const auto& positron : slicedElectrons) {
        if (positron.sign() <= 0 || !std::isfinite(positron.pt()) || !std::isfinite(positron.eta()) || !std::isfinite(positron.phi())) {
          continue;
        }
        const int positronMotherId = dalitzMotherId(positron, PDG_t::kPositron);
        const ROOT::Math::PtEtaPhiMVector positronMomentum(positron.pt(), positron.eta(), positron.phi(), o2::constants::physics::MassElectron);
        for (const auto& electron : slicedElectrons) {
          if (electron.sign() >= 0 || electron.trackId() == positron.trackId() || !std::isfinite(electron.pt()) || !std::isfinite(electron.eta()) || !std::isfinite(electron.phi())) {
            continue;
          }
          const int electronMotherId = dalitzMotherId(electron, PDG_t::kElectron);
          const bool truePair = positronMotherId >= 0 && positronMotherId == electronMotherId;
          const int mesonPdg = truePair ? mcParticles.iteratorAt(positronMotherId).pdgCode() : 0;
          const ROOT::Math::PtEtaPhiMVector electronMomentum(electron.pt(), electron.eta(), electron.phi(), o2::constants::physics::MassElectron);
          const ROOT::Math::PtEtaPhiMVector pair = positronMomentum + electronMomentum;
          if (mesonPdg == PDG_t::kPi0) {
            fRegistry.fill(HIST("hPairMassPi0"), pair.M(), pair.Pt());
          } else if (mesonPdg == o2::constants::physics::Pdg::kEta) {
            fRegistry.fill(HIST("hPairMassEta"), pair.M(), pair.Pt());
          } else {
            fRegistry.fill(HIST("hPairMassCombinatorial"), pair.M(), pair.Pt());
          }

          for (const auto& photon : photonCandidates) {
            if (positron.trackId() == photon.positiveTrackId || positron.trackId() == photon.negativeTrackId ||
                electron.trackId() == photon.positiveTrackId || electron.trackId() == photon.negativeTrackId) {
              continue;
            }
            const ROOT::Math::PtEtaPhiMVector candidate = pair + photon.momentum;
            if (truePair && photon.mesonId == positronMotherId && mesonPdg == PDG_t::kPi0) {
              fRegistry.fill(HIST("hDalitzMassPi0"), candidate.Pt(), pair.M(), candidate.M());
            } else if (truePair && photon.mesonId == positronMotherId && mesonPdg == o2::constants::physics::Pdg::kEta) {
              fRegistry.fill(HIST("hDalitzMassEta"), candidate.Pt(), pair.M(), candidate.M());
            } else {
              fRegistry.fill(HIST("hDalitzMassCombinatorial"), candidate.Pt(), pair.M(), candidate.M());
            }
          }
        }
      }
    }
  }
  PROCESS_SWITCH(DileptonEffiForDalitzSkimmer, processDalitzMassQA, "process Dalitz mass QA", true);

  void processDalitzQA(aod::McParticles const& mcParticles, aod::PMEvents const& collisions,
                       MyEMPrimaryElectrons const& emprimaryelectrons, MyV0Photons const& photons,
                       MyMCV0Legs const&, aod::EMMCParticles_001 const& emmcparticle)
  {
    for (const auto& particle : mcParticles) {
      if (isDalitzMeson(particle, mcParticles)) {
        fillDalitzMesonStage(particle.pt(), particle.pdgCode(), 0);
      }
    }

    struct DalitzRecoCandidates {
      float pt = 0.f;
      int pdgCode = 0;
      std::vector<int> positronTrackIds;
      std::vector<int> electronTrackIds;
      std::vector<std::pair<int, int>> photonLegTrackIds;
    };
    std::unordered_map<int64_t, DalitzRecoCandidates> recoByMeson;
    std::unordered_set<int64_t> atLeastOneElectronCandidate;
    std::unordered_set<int64_t> bothElectronCandidates;
    std::unordered_set<int64_t> reconstructedPhotons;
    std::unordered_set<int64_t> fullCandidates;

    for (const auto& collision : collisions) {
      const auto slicedElectrons = emprimaryelectrons.sliceBy(perCollision, collision.globalIndex());
      const auto slicedPhotons = photons.sliceBy(perCollisionV0, collision.globalIndex());
      std::unordered_map<int64_t, DalitzRecoCandidates> collisionRecoByMeson;

      for (const auto& electron : slicedElectrons) {
        if (!electron.has_emmcparticle()) {
          continue;
        }
        const auto mcId = electron.emmcparticleId();
        if (mcId < 0 || mcId >= emmcparticle.size()) {
          continue;
        }
        auto mcElectron = emmcparticle.iteratorAt(mcId);
        if (mcElectron.pdgCode() != PDG_t::kPositron && mcElectron.pdgCode() != PDG_t::kElectron) {
          continue;
        }
        const auto mesonId = findDalitzMesonId(mcElectron, emmcparticle);
        if (mesonId < 0) {
          continue;
        }
        auto meson = emmcparticle.iteratorAt(mesonId);
        auto& candidates = collisionRecoByMeson[mesonId];
        candidates.pt = meson.pt();
        candidates.pdgCode = meson.pdgCode();
        auto& trackIds = mcElectron.pdgCode() == PDG_t::kPositron ? candidates.positronTrackIds : candidates.electronTrackIds;
        trackIds.push_back(electron.trackId());
      }

      for (const auto& photon : slicedPhotons) {
        auto posLeg = photon.posTrack_as<MyMCV0Legs>();
        auto negLeg = photon.negTrack_as<MyMCV0Legs>();
        if (!posLeg.has_emmcparticle() || !negLeg.has_emmcparticle()) {
          continue;
        }
        const auto posMcId = posLeg.emmcparticleId();
        const auto negMcId = negLeg.emmcparticleId();
        if (posMcId < 0 || posMcId >= emmcparticle.size() || negMcId < 0 || negMcId >= emmcparticle.size()) {
          continue;
        }
        auto posMc = emmcparticle.iteratorAt(posMcId);
        auto negMc = emmcparticle.iteratorAt(negMcId);
        int photonMcId = o2::aod::pwgem::dilepton::utils::mcutil::FindCommonMotherFrom2Prongs(posMc, negMc, PDG_t::kPositron, PDG_t::kElectron, PDG_t::kGamma, emmcparticle);
        if (photonMcId < 0) {
          photonMcId = o2::aod::pwgem::dilepton::utils::mcutil::FindCommonMotherFrom2Prongs(posMc, negMc, PDG_t::kElectron, PDG_t::kPositron, PDG_t::kGamma, emmcparticle);
        }
        if (photonMcId < 0 || photonMcId >= emmcparticle.size()) {
          continue;
        }
        auto mcPhoton = emmcparticle.iteratorAt(photonMcId);
        const auto mesonId = findDalitzMesonId(mcPhoton, emmcparticle);
        if (mesonId < 0) {
          continue;
        }
        auto meson = emmcparticle.iteratorAt(mesonId);
        auto& candidates = collisionRecoByMeson[mesonId];
        candidates.pt = meson.pt();
        candidates.pdgCode = meson.pdgCode();
        candidates.photonLegTrackIds.emplace_back(posLeg.trackId(), negLeg.trackId());
      }

      for (auto& [mesonId, candidates] : collisionRecoByMeson) {
        auto& mesonInfo = recoByMeson[mesonId];
        mesonInfo.pt = candidates.pt;
        mesonInfo.pdgCode = candidates.pdgCode;
        if (!candidates.positronTrackIds.empty() || !candidates.electronTrackIds.empty()) {
          atLeastOneElectronCandidate.insert(mesonId);
        }
        if (!candidates.positronTrackIds.empty() && !candidates.electronTrackIds.empty()) {
          bothElectronCandidates.insert(mesonId);
        }
        if (!candidates.photonLegTrackIds.empty()) {
          reconstructedPhotons.insert(mesonId);
        }
        for (const auto& photonLegs : candidates.photonLegTrackIds) {
          for (const auto positronTrackId : candidates.positronTrackIds) {
            for (const auto electronTrackId : candidates.electronTrackIds) {
              if (positronTrackId == photonLegs.first || positronTrackId == photonLegs.second ||
                  electronTrackId == photonLegs.first || electronTrackId == photonLegs.second) {
                continue;
              }
              fullCandidates.insert(mesonId);
            }
          }
        }
      }
    }

    for (const auto mesonId : atLeastOneElectronCandidate) {
      const auto& candidates = recoByMeson.at(mesonId);
      fillDalitzMesonStage(candidates.pt, candidates.pdgCode, 2);
    }
    for (const auto mesonId : bothElectronCandidates) {
      const auto& candidates = recoByMeson.at(mesonId);
      fillDalitzMesonStage(candidates.pt, candidates.pdgCode, 3);
    }
    for (const auto mesonId : reconstructedPhotons) {
      const auto& candidates = recoByMeson.at(mesonId);
      fillDalitzMesonStage(candidates.pt, candidates.pdgCode, 5);
    }
    for (const auto mesonId : fullCandidates) {
      const auto& candidates = recoByMeson.at(mesonId);
      fillDalitzMesonStage(candidates.pt, candidates.pdgCode, 6);
    }
  }
  PROCESS_SWITCH(DileptonEffiForDalitzSkimmer, processDalitzQA, "process full Dalitz reconstruction QA", true);

  void processCheckAssociation(MyEMPrimaryElectrons const& emprimaryelectrons, MyTracksMC const& tracks)
  {
    auto iterTrack = tracks.begin();
    LOG(info) << "start process Association";
    for (const auto& ePrimary : emprimaryelectrons) {
      int idEm = ePrimary.emmcparticleId();
      iterTrack.setCursor(ePrimary.trackId());
      int idTrack = iterTrack.mcParticleId();

      if (idEm == idTrack) {
        fRegistry.fill(HIST("hCheckAsso"), 1);
      } else {
        fRegistry.fill(HIST("hCheckAsso"), 0);
      }
    }
  }
  PROCESS_SWITCH(DileptonEffiForDalitzSkimmer, processCheckAssociation, "checks if McParticle association is valid", false);
};

WorkflowSpec defineDataProcessing(o2::framework::ConfigContext const& context)
{
  return WorkflowSpec{adaptAnalysisTask<DileptonEffiForDalitzSkimmer>(context, TaskName{"dilepton-effi-for-dalitz-skimmer"})};
}
