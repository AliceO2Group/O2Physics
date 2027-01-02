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
///   The only PWG-EM dependency is the header-only PCM ML response (EmMlResponsePCM), used for the optional BDT photon selection.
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
/// \author Isabel Kantak, Ana Marin a.marin@gsi.de (based on the 2024 prototype by I. Kantak)

#include "PWGDQ/Core/CutsLibrary.h"
#include "PWGDQ/Core/HistogramManager.h"
#include "PWGDQ/Core/HistogramsLibrary.h"
#include "PWGDQ/Core/MCSignal.h"
#include "PWGDQ/Core/MCSignalLibrary.h"
#include "PWGDQ/Core/VarManager.h"
#include "PWGDQ/DataModel/ReducedInfoTables.h"
#include "PWGDQ/Tasks/tableReader_withAssoc.h"
#include "PWGEM/PhotonMeson/Core/EmMlResponsePCM.h"

#include "Common/Core/TableHelper.h"
#include "Tools/ML/MlResponse.h"

#include <CCDB/CcdbApi.h>
#include <Framework/ASoA.h>
#include <Framework/ASoAHelpers.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Array2D.h>
#include <Framework/BinningPolicy.h>
#include <Framework/Configurable.h>
#include <Framework/DataTypes.h>
#include <Framework/Expressions.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/runDataProcessing.h>

#include <TH1.h>
#include <TH2.h>
#include <THashList.h>
#include <TObjArray.h>
#include <TPDGCode.h>
#include <TString.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

// ---------------------------------------------------------------------------------------------
// Output candidate table (optional)
namespace o2::aod
{
namespace dileptonphoton
{
DECLARE_SOA_INDEX_COLUMN(ReducedEvent, reducedEvent); //! event of the dilepton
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

// ---------------------------------------------------------------------------------------------
// Optional BDT photon selection with the PWG-EM PCM ML response (PWGEM/PhotonMeson/Core/EmMlResponsePCM.h).
// EmMlResponsePCM fills the input features from the getters of the EM V0PhotonCandidate and of the legs; the adapters
// below expose those getters for one ReducedPhotons + ReducedPhotonLegs row, so the feature definitions (names and
// order) are the EM ones and PCM models trained on PWG-EM derived data can be used as they are.
namespace dqphotonml
{
struct LegAdapter {
  float nSigmaEl;
  float nSigmaPi;
  [[nodiscard]] float tpcNSigmaEl() const { return nSigmaEl; }
  [[nodiscard]] float tpcNSigmaPi() const { return nSigmaPi; }
};

template <typename TPhoton>
struct PhotonCandidateAdapter {
  TPhoton const* g; // pointer, not reference (cppcoreguidelines-avoid-const-or-ref-data-members)
  // photon
  [[nodiscard]] float getConversionPointX() const { return g->vx(); }
  [[nodiscard]] float getConversionPointY() const { return g->vy(); }
  [[nodiscard]] float getConversionPointZ() const { return g->vz(); }
  [[nodiscard]] float getDcaXYToPV() const { return g->dcaXYtopv(); }
  [[nodiscard]] float getDcaZToPV() const { return g->dcaZtopv(); }
  [[nodiscard]] float getPCA() const { return g->pca(); }
  [[nodiscard]] float getAlpha() const { return g->alpha(); }
  [[nodiscard]] float getQt() const { return g->qtarm(); }
  [[nodiscard]] float getChi2NDF() const { return g->chiSquareNDF(); }
  [[nodiscard]] float getCosPARZ() const { return g->cospaRZ(); }
  [[nodiscard]] float getCosPAXY() const { return g->cospaXY(); }
  [[nodiscard]] float getCosPA() const { return g->cospa(); }
  [[nodiscard]] float getPsiPair() const { return g->psipair(); }
  [[nodiscard]] float getPhiV() const { return g->phiv(); }
  // e+ leg
  [[nodiscard]] float getPosDcaXY() const { return g->posDcaXY(); }
  [[nodiscard]] float getPosDcaZ() const { return g->posDcaZ(); }
  [[nodiscard]] float getPosEta() const { return std::asinh(g->posPz() / std::hypot(g->posPx(), g->posPy())); }
  [[nodiscard]] float getPosTPCNClsShared() const { return g->posTPCNClsShared(); }
  [[nodiscard]] float getPosTPCNClsFindable() const { return g->posTPCNClsFindable(); }
  [[nodiscard]] float getPosTPCNClsFindableMinusShared() const { return g->posTPCNClsFindableMinusFound(); } // EM name, holds findable - found
  [[nodiscard]] float getPosTPCNClsFindableMinusCrossedRows() const { return g->posTPCNClsFindableMinusCrossedRows(); }
  [[nodiscard]] float getPosTPCChi2NCl() const { return g->posTPCChi2NCl(); }
  [[nodiscard]] float getPosTPCSignal() const { return g->posTPCSignal(); }
  [[nodiscard]] float getPosITSClusterSizes() const { return static_cast<float>(g->posITSClusterSizes()); }
  // e- leg
  [[nodiscard]] float getEleDcaXY() const { return g->negDcaXY(); }
  [[nodiscard]] float getEleDcaZ() const { return g->negDcaZ(); }
  [[nodiscard]] float getEleEta() const { return std::asinh(g->negPz() / std::hypot(g->negPx(), g->negPy())); }
  [[nodiscard]] float getEleTPCNClsShared() const { return g->negTPCNClsShared(); }
  [[nodiscard]] float getEleTPCNClsFindable() const { return g->negTPCNClsFindable(); }
  [[nodiscard]] float getEleTPCNClsFindableMinusShared() const { return g->negTPCNClsFindableMinusFound(); } // EM name, holds findable - found
  [[nodiscard]] float getEleTPCNClsFindableMinusCrossedRows() const { return g->negTPCNClsFindableMinusCrossedRows(); }
  [[nodiscard]] float getEleTPCChi2NCl() const { return g->negTPCChi2NCl(); }
  [[nodiscard]] float getEleTPCSignal() const { return g->negTPCSignal(); }
  [[nodiscard]] float getEleITSClusterSizes() const { return static_cast<float>(g->negITSClusterSizes()); }
};
} // namespace dqphotonml

using MyPhotons = o2::soa::Join<o2::aod::ReducedPhotons, o2::aod::ReducedPhotonLegs>;
using MyBarrelTracksWithInfo = o2::soa::Join<o2::aod::ReducedTracks, o2::aod::ReducedTracksBarrel, o2::aod::ReducedTracksBarrelPID, o2::aod::ReducedTracksBarrelInfo>;
// MC skims (table-maker-mc + dq-photon-skimmer processMC)
using MyPhotonsMC = o2::soa::Join<o2::aod::ReducedPhotons, o2::aod::ReducedPhotonLegs, o2::aod::ReducedPhotonsMCLabels>;
using MyBarrelTracksWithInfoMC = o2::soa::Join<o2::aod::ReducedTracks, o2::aod::ReducedTracksBarrel, o2::aod::ReducedTracksBarrelPID, o2::aod::ReducedTracksBarrelInfo, o2::aod::ReducedTracksBarrelLabels>;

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

  // optional BDT photon selection, applied after the rectangular cuts above (same configurables as the PWG-EM builder)
  struct : o2::framework::ConfigurableGroup {
    std::string prefix = "photonMl";
    o2::framework::Configurable<bool> applyMl{"applyMl", false, "apply the BDT photon selection"};
    o2::framework::Configurable<bool> loadModelsFromCCDB{"loadModelsFromCCDB", false, "load the ONNX models from CCDB (otherwise local files)"};
    o2::framework::Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "CCDB url for the models"};
    o2::framework::Configurable<int64_t> timestampCCDB{"timestampCCDB", -1, "timestamp of the ONNX files in CCDB"};
    o2::framework::Configurable<std::vector<std::string>> modelPathsCCDB{"modelPathsCCDB", std::vector<std::string>{"path_ccdb/BDT_PCM/"}, "CCDB paths of the models, one per pT bin"};
    o2::framework::Configurable<std::vector<std::string>> onnxFileNames{"onnxFileNames", std::vector<std::string>{"ModelHandler_onnx_PCM.onnx"}, "ONNX file names, one per pT bin"};
    o2::framework::Configurable<std::vector<std::string>> namesInputFeatures{"namesInputFeatures", std::vector<std::string>{"v0PhotonCandidatefDCAxyToPV", "v0PhotonCandidatefCosPA"}, "input feature names, in the order used in the training (as in PWG-EM EmMlResponsePCM)"};
    o2::framework::Configurable<std::vector<double>> binsPt{"binsPt", std::vector<double>{0.0, 1e10}, "pT bin limits, one model per bin"};
    o2::framework::Configurable<int> nClasses{"nClasses", 2, "number of output classes of the model"};
    o2::framework::Configurable<std::vector<int>> cutDir{"cutDir", std::vector<int>{o2::cuts_ml::CutDirection::CutGreater, o2::cuts_ml::CutDirection::CutNot}, "per class: 0 = reject score above the cut, 1 = reject score below, 2 = no cut"};
    o2::framework::Configurable<std::vector<double>> cutsFlat{"cutsFlat", std::vector<double>{0.5, 0.5}, "score cuts, flattened [bin0_class0, bin0_class1, ..., binN_classM]"};
    o2::framework::Configurable<int> scoreForQA{"scoreForQA", 0, "class whose score is filled in the QA histograms (0: background for a 2-class model)"};
  } fConfigPhotonMl;

  o2::analysis::EmMlResponsePCM<float> fPhotonMlResponse;
  o2::ccdb::CcdbApi fCcdbApi;
  std::vector<float> fPhotonMlOutput;
  o2::framework::OutputObj<TH2F> fPhotonScoreBefore{TH2F("PhotonBdtScoreBeforeCut", "BDT score before the cut;#it{p}_{T}^{#gamma} (GeV/#it{c});score", 200, 0., 20., 1000, 0., 1.)};
  o2::framework::OutputObj<TH2F> fPhotonScoreAfter{TH2F("PhotonBdtScoreAfterCut", "BDT score after the cut;#it{p}_{T}^{#gamma} (GeV/#it{c});score", 200, 0., 20., 1000, 0., 1.)};

  o2::framework::Configurable<bool> fConfigRejectSharedTracks{"cfgRejectSharedTracks", true, "reject photons sharing an AO2D track with a dilepton leg"};
  o2::framework::Configurable<bool> fConfigAcceptanceCut{"cfgAcceptanceCut", true, "also fill the 'Acc' histogram classes: |eta| of legs and photon and |y| of the triplet below cfgAcceptanceEta"};
  o2::framework::Configurable<float> fConfigAcceptanceEta{"cfgAcceptanceEta", 0.9, "acceptance cut value"};
  o2::framework::Configurable<int> fConfigMixingDepth{"cfgMixingDepth", 5, "Event mixing pool depth"};
  o2::framework::Configurable<bool> fConfigFillTable{"cfgFillCandidateTable", false, "write the DileptonPhotonCands table"};
  o2::framework::Configurable<float> fConfigTableMaxDeltaMass{"cfgTableMaxDeltaMass", 1.0, "write only candidates with m(llg)-m(ll) below this (GeV/c2)"};

  // MC (processSkimmedMC, processMCGen)
  o2::framework::Configurable<std::string> fConfigMCRecSignals{"cfgMCRecSignals", "", "MC signals for reconstructed candidates, comma separated: 1-prong -> photons, 2-prong -> dileptons, 3-prong -> dilepton-photon triplets (e.g. PhotonFromChic012,eeFromJpsiFromChic012,eePhotonFromChic12)"};
  o2::framework::Configurable<std::string> fConfigMCGenSignals{"cfgMCGenSignals", "", "MC signals at generator level, comma separated: 1-prong -> particles, 3-prong -> e+e-gamma triplets (e.g. Chic012,PhotonFromChic012,eePhotonFromChic12)"};
  o2::framework::Configurable<float> fConfigMCGenLegPtMin{"cfgMCGenLegPtMin", 1.0, "generator level acceptance: min pT of the electrons"};
  o2::framework::Configurable<float> fConfigMCGenPhotonPtMin{"cfgMCGenPhotonPtMin", 0.0, "generator level acceptance: min pT of the photon"};
  o2::framework::Configurable<float> fConfigMCGenEtaAbs{"cfgMCGenEtaAbs", 0.9, "generator level acceptance: max |eta| of electrons and photon"};

  // NOTE: as in the other DQ reader tasks, filter expressions only see the default value of the configurables;
  //       the dilepton cuts are therefore applied again in the loop with the configured values
  o2::framework::expressions::Filter eventFilter = o2::aod::dqanalysisflags::isEventSelected > static_cast<uint32_t>(0);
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
  // MC signals, split by number of prongs
  std::vector<MCSignal*> fRecSignalsPhoton, fRecSignalsDilepton, fRecSignalsTriplet;
  std::vector<MCSignal*> fGenSignals1, fGenSignals3;
  // MC histogram classes: [leg cut][signal]
  std::vector<std::vector<TString>> fHistDileptonMC, fHistSEMC, fHistSEAccMC;
  std::vector<TString> fHistPhotonMC, fHistGen1, fHistGen3, fHistGen3Acc;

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
    const bool isMC = context.mOptions.get<bool>("processSkimmedMC");
    const bool isGen = context.mOptions.get<bool>("processMCGen");
    if (context.mOptions.get<bool>("processDummy")) {
      if (context.mOptions.get<bool>("processSkimmed") || context.mOptions.get<bool>("processMixedEvent") || isMC || isGen) {
        LOG(fatal) << "processDummy is enabled together with another process function";
      }
      return;
    }
    if (isMC && context.mOptions.get<bool>("processSkimmed")) {
      LOG(fatal) << "processSkimmed and processSkimmedMC both enabled: use processSkimmedMC alone on MC skims";
    }
    const bool isSE = context.mOptions.get<bool>("processSkimmed") || isMC;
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

    // ---- BDT photon selection
    if (fConfigPhotonMl.applyMl) {
      const int nBins = static_cast<int>(fConfigPhotonMl.binsPt->size()) - 1;
      const int nCl = fConfigPhotonMl.nClasses;
      if (nBins < 1) {
        LOG(fatal) << "photonMl.binsPt needs at least two limits";
      }
      if (static_cast<int>(fConfigPhotonMl.cutDir->size()) != nCl) {
        LOG(fatal) << "photonMl.cutDir has " << fConfigPhotonMl.cutDir->size() << " entries, nClasses is " << nCl;
      }
      if (static_cast<int>(fConfigPhotonMl.cutsFlat->size()) != nBins * nCl) {
        LOG(fatal) << "photonMl.cutsFlat has " << fConfigPhotonMl.cutsFlat->size() << " entries, expected nBins x nClasses = " << nBins * nCl;
      }
      if (static_cast<int>(fConfigPhotonMl.onnxFileNames->size()) != nBins) {
        LOG(fatal) << "photonMl.onnxFileNames has " << fConfigPhotonMl.onnxFileNames->size() << " entries, expected one per pT bin (" << nBins << ")";
      }
      if (fConfigPhotonMl.scoreForQA < 0 || fConfigPhotonMl.scoreForQA >= nCl) {
        LOG(fatal) << "photonMl.scoreForQA must be between 0 and nClasses-1";
      }
      std::vector<std::string> labelsBins;
      labelsBins.reserve(nBins);
      for (int i = 0; i < nBins; i++) {
        labelsBins.emplace_back(Form("pt bin %d", i));
      }
      std::vector<std::string> labelsClasses;
      labelsClasses.reserve(nCl);
      for (int i = 0; i < nCl; i++) {
        labelsClasses.emplace_back(Form("score class %d", i));
      }
      o2::framework::LabeledArray<double> cuts(fConfigPhotonMl.cutsFlat->data(), nBins, nCl, labelsBins, labelsClasses);
      fPhotonMlResponse.configure(fConfigPhotonMl.binsPt.value, cuts, fConfigPhotonMl.cutDir.value, nCl);
      if (fConfigPhotonMl.loadModelsFromCCDB) {
        fCcdbApi.init(fConfigPhotonMl.ccdbUrl.value);
        fPhotonMlResponse.setModelPathsCCDB(fConfigPhotonMl.onnxFileNames.value, fCcdbApi, fConfigPhotonMl.modelPathsCCDB.value, fConfigPhotonMl.timestampCCDB.value);
      } else {
        fPhotonMlResponse.setModelPathsLocal(fConfigPhotonMl.onnxFileNames.value);
      }
      fPhotonMlResponse.cacheInputFeaturesIndices(fConfigPhotonMl.namesInputFeatures.value); // EM feature names; fatal if unknown
      fPhotonMlResponse.init();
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

    // ---- MC signals and histogram classes
    if (isMC) {
      std::unique_ptr<TObjArray> arr(TString(fConfigMCRecSignals.value).Tokenize(","));
      for (int i = 0; i < arr->GetEntries(); i++) {
        MCSignal* sig = o2::aod::dqmcsignals::GetMCSignal(arr->At(i)->GetName());
        if (sig == nullptr) {
          LOG(fatal) << "Unknown MC signal " << arr->At(i)->GetName();
        }
        switch (sig->GetNProngs()) {
          case 1:
            fRecSignalsPhoton.push_back(sig);
            fHistPhotonMC.emplace_back(Form("Photons_Selected_matchedMC_%s", sig->GetName()));
            addHistClass(fHistPhotonMC.back().Data(), "photon");
            break;
          case 2:
            fRecSignalsDilepton.push_back(sig);
            break;
          case 3:
            fRecSignalsTriplet.push_back(sig);
            break;
          default:
            LOG(fatal) << "MC signal " << sig->GetName() << " has " << sig->GetNProngs() << " prongs, only 1, 2 or 3 are supported";
        }
      }
      for (auto const& name : fLegCutNames) {
        fHistDileptonMC.emplace_back();
        fHistSEMC.emplace_back();
        fHistSEAccMC.emplace_back();
        for (auto const* sig : fRecSignalsDilepton) {
          fHistDileptonMC.back().emplace_back(Form("DileptonsSelected_%s_matchedMC_%s", name.Data(), sig->GetName()));
          DefineHistograms(fHistMan, fHistDileptonMC.back().back(), "");
        }
        for (auto const* sig : fRecSignalsTriplet) {
          fHistSEMC.back().emplace_back(Form("DileptonPhoton_%s_matchedMC_%s", name.Data(), sig->GetName()));
          addHistClass(fHistSEMC.back().back().Data(), "dilepton-photon-mass");
          fHistSEAccMC.back().emplace_back(Form("DileptonPhotonAcc_%s_matchedMC_%s", name.Data(), sig->GetName()));
          if (fConfigAcceptanceCut) {
            addHistClass(fHistSEAccMC.back().back().Data(), "dilepton-photon-mass");
          }
        }
      }
    }
    if (isGen) {
      std::unique_ptr<TObjArray> arr(TString(fConfigMCGenSignals.value).Tokenize(","));
      for (int i = 0; i < arr->GetEntries(); i++) {
        MCSignal* sig = o2::aod::dqmcsignals::GetMCSignal(arr->At(i)->GetName());
        if (sig == nullptr) {
          LOG(fatal) << "Unknown MC signal " << arr->At(i)->GetName();
        }
        if (sig->GetNProngs() == 1) {
          fGenSignals1.push_back(sig);
          fHistGen1.emplace_back(Form("MCTruthGen_%s", sig->GetName()));
          addHistClass(fHistGen1.back().Data(), "mctruth_track");
        } else if (sig->GetNProngs() == 3) {
          fGenSignals3.push_back(sig);
          fHistGen3.emplace_back(Form("MCTruthGenTriple_%s", sig->GetName()));
          addHistClass(fHistGen3.back().Data(), "mctruth_triple");
          fHistGen3Acc.emplace_back(Form("MCTruthGenTripleAcc_%s", sig->GetName()));
          addHistClass(fHistGen3Acc.back().Data(), "mctruth_triple");
        } else {
          LOG(fatal) << "Generator-level MC signal " << sig->GetName() << " must have 1 or 3 prongs";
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
  template <bool TMixed, bool TMC = false, typename TDileptons, typename TPhotons, typename TTracks, typename TMCTracks = std::nullptr_t>
  void pairDileptonsPhotons(TDileptons const& dileptons, TPhotons const& photons, std::vector<bool> const& photonSelected, TTracks const& tracks,
                            TMCTracks const& mcTracks = nullptr)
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

      // MC truth of the legs (ReducedMCTracks rows), -1 if not labelled
      [[maybe_unused]] int mcLep1 = -1;
      [[maybe_unused]] int mcLep2 = -1;
      if constexpr (TMC) {
        mcLep1 = lepton1.reducedMCTrackId();
        mcLep2 = lepton2.reducedMCTrackId();
        if (mcLep1 >= 0 && mcLep2 >= 0) {
          auto const mc1 = mcTracks.rawIteratorAt(mcLep1);
          auto const mc2 = mcTracks.rawIteratorAt(mcLep2);
          for (size_t isig = 0; isig < fRecSignalsDilepton.size(); isig++) {
            if (!fRecSignalsDilepton[isig]->CheckSignal(false, mc1, mc2)) {
              continue;
            }
            for (size_t i = 0; i < fLegCutBits.size(); i++) {
              if (legMap & (static_cast<uint32_t>(1) << fLegCutBits[i])) {
                fHistMan->FillHistClass(fHistDileptonMC[i][isig].Data(), fValuesDilepton);
              }
            }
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

        // MC truth of the triplet: both legs and the photon must be labelled
        if constexpr (TMC && !TMixed) {
          if (mcLep1 >= 0 && mcLep2 >= 0 && photon.reducedMCTrackId() >= 0) {
            auto const mc1 = mcTracks.rawIteratorAt(mcLep1);
            auto const mc2 = mcTracks.rawIteratorAt(mcLep2);
            auto const mcg = mcTracks.rawIteratorAt(photon.reducedMCTrackId());
            for (size_t isig = 0; isig < fRecSignalsTriplet.size(); isig++) {
              if (!fRecSignalsTriplet[isig]->CheckSignal(false, mc1, mc2, mcg)) {
                continue;
              }
              for (size_t i = 0; i < fLegCutBits.size(); i++) {
                if (!(legMap & (static_cast<uint32_t>(1) << fLegCutBits[i]))) {
                  continue;
                }
                fHistMan->FillHistClass(fHistSEMC[i][isig].Data(), fValuesTriplet);
                if (fConfigAcceptanceCut && inAcc) {
                  fHistMan->FillHistClass(fHistSEAccMC[i][isig].Data(), fValuesTriplet);
                }
              }
            }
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

  template <typename TPhoton>
  bool isPhotonSelectedMl(TPhoton const& g, bool fillQA)
  {
    const dqphotonml::PhotonCandidateAdapter<TPhoton> candidate{&g};
    const dqphotonml::LegAdapter posLeg{g.posTPCNSigmaEl(), g.posTPCNSigmaPi()};
    const dqphotonml::LegAdapter negLeg{g.negTPCNSigmaEl(), g.negTPCNSigmaPi()};
    auto features = fPhotonMlResponse.getInputFeatures(candidate, posLeg, negLeg);
    const bool sel = fPhotonMlResponse.isSelectedMl(features, g.pt(), fPhotonMlOutput);
    if (fillQA && !fPhotonMlOutput.empty()) {
      const float score = fPhotonMlOutput[fConfigPhotonMl.scoreForQA];
      fPhotonScoreBefore->Fill(g.pt(), score);
      if (sel) {
        fPhotonScoreAfter->Fill(g.pt(), score);
      }
    }
    return sel;
  }

  template <bool TMC = false, typename TPhotons, typename TMCTracks = std::nullptr_t>
  std::vector<bool> selectPhotons(TPhotons const& photons, bool fillQA, TMCTracks const& mcTracks = nullptr)
  {
    std::vector<bool> selected;
    selected.reserve(photons.size());
    for (auto const& photon : photons) {
      bool sel = isPhotonSelected(photon);
      if (sel && fConfigPhotonMl.applyMl) {
        sel = isPhotonSelectedMl(photon, fillQA);
      }
      selected.push_back(sel);
      if (fillQA) {
        VarManager::FillPhoton<fgPhotonFillMap>(photon, fValuesPhoton);
        fHistMan->FillHistClass("Photons_All", fValuesPhoton);
        if (sel) {
          fHistMan->FillHistClass("Photons_Selected", fValuesPhoton);
          if constexpr (TMC) {
            if (photon.reducedMCTrackId() >= 0) {
              auto const mcg = mcTracks.rawIteratorAt(photon.reducedMCTrackId());
              for (size_t isig = 0; isig < fRecSignalsPhoton.size(); isig++) {
                if (fRecSignalsPhoton[isig]->CheckSignal(false, mcg)) {
                  fHistMan->FillHistClass(fHistPhotonMC[isig].Data(), fValuesPhoton);
                }
              }
            }
          }
        }
      }
    }
    return selected;
  }

  o2::framework::Preslice<MyDielectronCandidates> dielectronsPerEvent = o2::aod::reducedpair::reducedeventId;
  o2::framework::Preslice<MyPhotons> photonsPerEvent = o2::aod::reducedphoton::reducedeventId;

  template <bool TMC, typename TEvents, typename TPhotons, typename TTracks, typename TDileptons, typename TMCTracks>
  void runSameEvent(TEvents const& events, TPhotons const& photons, TTracks const& tracks, TDileptons const& dileptons, TMCTracks const& mcTracks)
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
      const auto photonSelected = selectPhotons<TMC>(evPhotons, true, mcTracks);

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
      pairDileptonsPhotons<false, TMC>(evDileptons, evPhotons, photonSelected, tracks, mcTracks);
    }
  }

  void processSkimmed(o2::soa::Filtered<MyEventsVtxCovSelected> const& events, MyPhotons const& photons,
                      MyBarrelTracksWithInfo const& tracks, o2::soa::Filtered<MyDielectronCandidates> const& dileptons)
  {
    runSameEvent<false>(events, photons, tracks, dileptons, nullptr);
  }

  // MC skims: same as processSkimmed, plus MC matching of photons, dileptons and triplets (cfgMCRecSignals)
  void processSkimmedMC(o2::soa::Filtered<MyEventsVtxCovSelected> const& events, MyPhotonsMC const& photons,
                        MyBarrelTracksWithInfoMC const& tracks, o2::soa::Filtered<MyDielectronCandidates> const& dileptons,
                        o2::aod::ReducedMCTracks const& mcTracks)
  {
    runSameEvent<true>(events, photons, tracks, dileptons, mcTracks);
  }

  // generator level: 1-prong signals for single particles, 3-prong signals for e+ e- gamma triplets (cfgMCGenSignals)
  void processMCGen(o2::aod::ReducedMCTracks const& mcTracks)
  {
    // candidates for the triplets, grouped by MC event: electrons/positrons and photons
    std::unordered_map<int, std::vector<int64_t>> electrons, gammas;
    for (auto const& mctrack : mcTracks) {
      VarManager::FillTrackMC(mcTracks, mctrack, fValuesPhoton);
      for (size_t isig = 0; isig < fGenSignals1.size(); isig++) {
        if (fGenSignals1[isig]->CheckSignal(true, mctrack)) {
          fHistMan->FillHistClass(fHistGen1[isig].Data(), fValuesPhoton);
        }
      }
      if (fGenSignals3.empty()) {
        continue;
      }
      if (std::abs(mctrack.pdgCode()) == PDG_t::kElectron) {
        electrons[mctrack.reducedMCeventId()].push_back(mctrack.globalIndex());
      } else if (mctrack.pdgCode() == PDG_t::kGamma) {
        gammas[mctrack.reducedMCeventId()].push_back(mctrack.globalIndex());
      }
    }
    for (auto const& [mcEvent, eles] : electrons) {
      auto const itg = gammas.find(mcEvent);
      if (itg == gammas.end()) {
        continue;
      }
      for (size_t i1 = 0; i1 < eles.size(); i1++) {
        auto const t1 = mcTracks.rawIteratorAt(eles[i1]);
        for (size_t i2 = i1 + 1; i2 < eles.size(); i2++) {
          auto const t2 = mcTracks.rawIteratorAt(eles[i2]);
          if (t1.pdgCode() * t2.pdgCode() > 0) {
            continue; // e+ e- only
          }
          for (auto const& ig : itg->second) {
            auto const t3 = mcTracks.rawIteratorAt(ig);
            for (size_t isig = 0; isig < fGenSignals3.size(); isig++) {
              if (!fGenSignals3[isig]->CheckSignal(true, t1, t2, t3) && !fGenSignals3[isig]->CheckSignal(true, t2, t1, t3)) {
                continue;
              }
              VarManager::FillTripleMC<VarManager::kTripleCandidateToEEPhoton>(t1, t2, t3, fValuesTriplet);
              fHistMan->FillHistClass(fHistGen3[isig].Data(), fValuesTriplet);
              const bool acc = t1.pt() > fConfigMCGenLegPtMin && std::fabs(t1.eta()) < fConfigMCGenEtaAbs &&
                               t2.pt() > fConfigMCGenLegPtMin && std::fabs(t2.eta()) < fConfigMCGenEtaAbs &&
                               t3.pt() > fConfigMCGenPhotonPtMin && std::fabs(t3.eta()) < fConfigMCGenEtaAbs;
              if (acc) {
                fHistMan->FillHistClass(fHistGen3Acc[isig].Data(), fValuesTriplet);
              }
            }
          }
        }
      }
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
  PROCESS_SWITCH(AnalysisDileptonPhoton, processSkimmedMC, "Dilepton-photon pairing, same event, with MC matching (MC skims)", false);
  PROCESS_SWITCH(AnalysisDileptonPhoton, processMCGen, "Generator-level histograms for MC signals", false);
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
